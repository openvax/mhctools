# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

"""Wrapper for NetCleave (https://github.com/BSC-CNS-EAPM/NetCleave).

NetCleave predicts **C-terminal antigen processing** for both the MHC-I
(proteasomal) and MHC-II (endolysosomal) pathways. It scores the cleavage
site (4 residues of the peptide C-terminus + 3 downstream residues) using a
neural network over QSAR descriptors, and emits **one score per peptide**
(unlike NetChop/pepsickle, which emit a per-position profile).

Because the output granularity is per-peptide rather than per-position, this
wrapper does not subclass :class:`ProcessingPredictor`; it shells out to
NetCleave's ``NetCleave.py --predict`` CLI (the NetChop-style subprocess
model) and parses the resulting CSV. The class-I and class-II models emit
different kinds:

* class I -> :attr:`~mhctools.pred.Kind.proteasome_cleavage`
* class II -> :attr:`~mhctools.pred.Kind.endolysosomal_cleavage`

NetCleave ships its pretrained weights (small Keras ``.h5`` files) directly
in its git repository, so only a ``git clone`` is required — no separate
download. Its ``--predict`` path needs Python (tensorflow/keras, scikit-learn,
biopython, pandas, numpy); the R dependency in NetCleave's README is only for
its training-data generation and is **not** used for prediction.

.. warning::
    NetCleave's own paper reports class-II C-terminal cleavage is a much
    weaker signal than class I (AUC ~0.66 vs ~0.91): the class-II peptide
    C-terminus lies outside the binding groove and cathepsin specificity is
    diffuse. Treat ``endolysosomal_cleavage`` scores accordingly.
"""

import logging
import os
import shutil
import subprocess
import tempfile
import uuid
from collections import defaultdict

import pandas as pd

from ._validation import validate_flank_length
from .process_helpers import resolve_sidecar_python
from .artifacts import resolve_artifact_path
from .base_predictor import (
    DEFAULT_CLASS_I_PEPTIDE_LENGTHS,
    _check_flank_inputs,
    _normalize_sequence_dict,
    _peptide_contexts,
)
from .pred import Kind, PeptideResult, Prediction, peptide_results_dataframe
from .unsupported_residue import UnsupportedResidueError

logger = logging.getLogger(__name__)

NETCLEAVE_TIMEOUT_SECONDS = 600

# NetCleave needs 3 residues downstream of the peptide C-terminus to build
# the 4+3 cleavage site; without them it cannot score the site.
_C_FLANK_REQUIRED = 3

# Upstream predict_csv.py encodes only the 20 canonical amino acids and
# silently substitutes "YYYYYYY" for any unknown character.
_VALID_AMINO_ACIDS = frozenset("ACDEFGHIKLMNPQRSTVWY")


class NetCleave:
    """Wrapper for NetCleave C-terminal cleavage predictions.

    Parameters
    ----------
    mhc_class : str
        ``"I"`` (proteasomal) or ``"II"`` (endolysosomal). Selects the
        default model and the emitted :class:`~mhctools.pred.Kind`.
    mhc_allele : str
        Allele label used to pick the pretrained model directory
        (``data/models/{class}_mass-spectrometry_{allele}``). Default
        ``"HLA"`` (the pan-allele model for the class).
    netcleave_path : str, optional
        Path to the cloned NetCleave repository. When omitted, resolved from
        ``NETCLEAVE_DIR``, then ``~/NetCleave`` and ``~/code/NetCleave``, then
        the pinned snapshot installed by ``mhctools fetch netcleave``.
    model_path : str, optional
        Full path to a specific model directory, overriding
        ``mhc_class`` / ``mhc_allele`` selection.
    python_executable : str, optional
        Interpreter used to run ``NetCleave.py``. Resolved from this argument,
        then ``NETCLEAVE_PYTHON``, then the current interpreter. This keeps
        TensorFlow and NetCleave's other dependencies in a separate environment.
    subprocess_timeout : int
        Timeout (seconds) for a single NetCleave invocation.

    Notes
    -----
    The pinned upstream NetCleave snapshot has no published software license.
    This wrapper runs a separately installed copy and vendors none of it;
    see ``docs/testing.md`` for the fetch authorization requirements.

    A ``NetCleave`` instance is not safe to call from multiple threads
    concurrently (each call shells out via a per-call temp file); use one
    instance per thread.
    """

    VALID_CLASSES = ("I", "II")

    @classmethod
    def fetch(cls, version=None, data_dir=None, accept_license=False):
        """Fetch the pinned NetCleave snapshot.

        Upstream publishes no license, so ``accept_license`` records that the
        caller confirmed their own use is authorized; it cannot grant rights
        mhctools does not have.
        """
        from .artifacts import fetch
        return fetch(
            "netcleave",
            version=version,
            data_dir=data_dir,
            accept_license=accept_license)

    def __init__(self, mhc_class="I", mhc_allele="HLA", netcleave_path=None,
                 model_path=None, python_executable=None,
                 subprocess_timeout=NETCLEAVE_TIMEOUT_SECONDS):
        if mhc_class not in self.VALID_CLASSES:
            raise ValueError(
                "mhc_class must be one of %s, got %r"
                % (self.VALID_CLASSES, mhc_class))
        self.mhc_class = mhc_class
        self.default_peptide_lengths = (
            list(DEFAULT_CLASS_I_PEPTIDE_LENGTHS) if mhc_class == "I" else [15])
        self.mhc_allele = mhc_allele
        self.netcleave_dir = str(resolve_artifact_path("netcleave", netcleave_path))
        self.python_executable = resolve_sidecar_python(
            python_executable, "NETCLEAVE_PYTHON")
        self.subprocess_timeout = subprocess_timeout

        self._script = os.path.join(self.netcleave_dir, "NetCleave.py")
        if not os.path.isfile(self._script):
            raise FileNotFoundError(
                "NetCleave.py not found in %s" % self.netcleave_dir)

        if model_path is None:
            model_path = os.path.join(
                self.netcleave_dir, "data", "models",
                "%s_mass-spectrometry_%s" % (mhc_class, mhc_allele))
        model_path = os.path.normpath(model_path)
        self.model_path = model_path
        weights = os.path.join(
            model_path, "%s_model.h5" % os.path.basename(model_path))
        if not os.path.isfile(weights):
            raise FileNotFoundError(
                "NetCleave model weights not found: %s. Use --mhc_options to "
                "list available models, or pass model_path=." % weights)

        self._call_counter = 0

    def __str__(self):
        return "NetCleave(mhc_class=%s, model=%s)" % (
            self.mhc_class, os.path.basename(self.model_path))

    def __repr__(self):
        return str(self)

    def _predictor_name(self):
        return "netcleave"

    def _pred_kind(self):
        return (Kind.proteasome_cleavage if self.mhc_class == "I"
                else Kind.endolysosomal_cleavage)

    def kind_support(self):
        return {
            self._pred_kind(): {
                # Cleavage is MHC-independent (no allele in the prediction).
                "mhc_dependence": "none",
                "mhc_class": self.mhc_class,
            }
        }

    @property
    def supported_kinds(self):
        return tuple(self.kind_support())

    # ------------------------------------------------------------------
    # Subprocess
    # ------------------------------------------------------------------

    def _run_netcleave(self, requests):
        """Run NetCleave (pred_input 3) on a list of scoring requests.

        Each request is ``(epitope, protein_seq, expected_site)``: the
        peptide, the sequence to search it in, and the expected 7-residue
        cleavage site (the peptide's C-terminal 4 residues + 3 downstream).

        NetCleave emits **one output row per regex occurrence** of the
        epitope in ``protein_seq`` (and drops occurrences without 3
        downstream residues), so results are matched back to requests by
        input-row id and cleavage site — never by row position.

        Returns a list of scores (float or None) aligned to *requests*;
        None means no matching valid cleavage site was produced.
        """
        if not requests:
            return []
        self._call_counter += 1
        # NetCleave derives the output filename via ``basename.split('.')[0]``.
        # Run in a private writable directory: managed model snapshots and
        # user checkouts may be read-only.
        basename = "mhctools_netcleave_%d_%s" % (os.getpid(), uuid.uuid4().hex)
        tmp_dir = tempfile.mkdtemp(prefix="mhctools_netcleave_")
        input_csv = os.path.join(tmp_dir, basename + ".csv")
        output_csv = os.path.join(
            tmp_dir, "output", basename + "_NetCleave.csv")

        pd.DataFrame({
            "epitope": [r[0].upper() for r in requests],
            "protein_seq": [r[1].upper() for r in requests],
            "protein_name": [str(i) for i in range(len(requests))],
        }).to_csv(input_csv, index=False)

        try:
            try:
                result = subprocess.run(
                    [self.python_executable, self._script,
                     "--predict", input_csv, "--pred_input", "3",
                     "--model_path", self.model_path,
                     "--mhc_class", self.mhc_class],
                    cwd=tmp_dir,
                    capture_output=True,
                    timeout=self.subprocess_timeout,
                )
            except subprocess.TimeoutExpired as e:
                raise RuntimeError(
                    "NetCleave timed out after %d seconds on %d epitopes"
                    % (self.subprocess_timeout, len(requests))) from e
            except OSError as e:
                raise RuntimeError(
                    "Could not run NetCleave with %r: %s"
                    % (self.python_executable, e)) from e

            stderr_text = result.stderr.decode("utf-8", errors="replace").strip()
            if result.returncode != 0:
                raise RuntimeError(
                    "NetCleave exited with code %d.\nstdout: %s\nstderr: %s"
                    % (result.returncode,
                       result.stdout.decode("utf-8", errors="replace").strip(),
                       stderr_text))
            if not os.path.isfile(output_csv):
                raise RuntimeError(
                    "NetCleave produced no output file at %s.\nstderr: %s"
                    % (output_csv, stderr_text))

            out = pd.read_csv(output_csv)
            # Map input-row id -> {cleavage_site (upper): score}. NetCleave
            # carries our per-row protein_name through as ``uniprot_id`` and
            # the 4+3 site as ``cleavage_site``; invalid sites read as NaN.
            by_row = defaultdict(dict)
            row_epitope = {}
            for rid, epi, site, value in zip(
                    out["uniprot_id"], out["epitope"],
                    out["cleavage_site"], out["prediction"]):
                try:
                    score = float(value)
                except (TypeError, ValueError):
                    score = None
                if score is not None and score != score:  # NaN
                    score = None
                by_row[str(rid)][str(site).upper()] = score
                row_epitope.setdefault(str(rid), str(epi).upper())

            scores = []
            for i, (epitope, _protein_seq, expected_site) in enumerate(requests):
                key = str(i)
                # Guard against a NetCleave contract change silently
                # misaligning rows: rows for this id must be our epitope.
                seen = row_epitope.get(key)
                if seen is not None and seen != epitope.upper():
                    raise RuntimeError(
                        "NetCleave row %s epitope %r does not match the "
                        "requested peptide %r" % (key, seen, epitope))
                score = by_row.get(key, {}).get(expected_site.upper())
                if score is None:
                    raise ValueError(
                        "NetCleave output missing valid prediction for requested "
                        "peptide %r (cleavage site %r)" % (epitope, expected_site))
                scores.append(score)
            return scores
        finally:
            shutil.rmtree(tmp_dir, ignore_errors=True)

    @staticmethod
    def _expected_site(peptide, c_flank):
        """The 7-residue cleavage site NetCleave scores: peptide C-terminal
        4 residues + 3 downstream. Empty if there isn't enough context."""
        if len(peptide) < 4 or len(c_flank) < _C_FLANK_REQUIRED:
            return ""
        return (peptide[-4:] + c_flank[:_C_FLANK_REQUIRED]).upper()

    def _check_cleavage_residues(self, peptide, c_flank, *, index=None):
        """Reject non-canonical residues before upstream silently maps them to YYYYYYY."""
        invalid_pep = set(peptide.upper()) - _VALID_AMINO_ACIDS
        if invalid_pep:
            raise UnsupportedResidueError(
                "Peptide %r contains characters NetCleave cannot encode: %s"
                % (peptide, "".join(sorted(invalid_pep))),
                peptides=(peptide,),
                residues=invalid_pep,
                input_indices=() if index is None else (index,),
                field="peptide",
                predictor_name=self.__class__.__name__,
            )
        downstream = c_flank[:_C_FLANK_REQUIRED]
        invalid_flank = set(downstream.upper()) - _VALID_AMINO_ACIDS
        if invalid_flank:
            raise UnsupportedResidueError(
                "c_flank %r for peptide %r contains characters NetCleave cannot encode: %s"
                % (c_flank, peptide, "".join(sorted(invalid_flank))),
                peptides=(c_flank,),
                residues=invalid_flank,
                input_indices=() if index is None else (index,),
                field="c_flank",
                predictor_name=self.__class__.__name__,
            )

    # ------------------------------------------------------------------
    # Public API
    # ------------------------------------------------------------------

    def predict(self, peptides, n_flanks=None, c_flanks=None):
        """Predict C-terminal cleavage scores for peptides.

        NetCleave needs the residues **downstream** of the peptide to build
        the cleavage site, so ``c_flanks`` (>= 3 residues each) is required.
        ``n_flanks`` is accepted for interface parity and recorded on each
        :class:`Prediction`, but does not affect the C-terminal score.

        Parameters
        ----------
        peptides : list of str
        n_flanks : list of str, optional
        c_flanks : list of str
            C-terminal flanks (>= 3 residues) — one per peptide.

        Returns
        -------
        list of PeptideResult
            One per peptide; empty (no preds) for peptides whose cleavage
            site could not be built.
        """
        peptide_list, n_flank_list, c_flank_list = _check_flank_inputs(
            peptides, n_flanks, c_flanks)
        if not peptide_list:
            return []
        if c_flank_list is None:
            raise ValueError(
                "NetCleave.predict requires c_flanks (>= %d residues per "
                "peptide) to build the C-terminal cleavage site. To score "
                "peptides in a protein context, use predict_proteins()."
                % _C_FLANK_REQUIRED)

        requests, meta = [], []
        site_to_req_idx = {}
        for i, peptide in enumerate(peptide_list):
            n_flank = n_flank_list[i] if n_flank_list is not None else ""
            c_flank = c_flank_list[i]
            expected_site = self._expected_site(peptide, c_flank)
            if not expected_site:
                logger.warning(
                    "NetCleave: peptide %r has c_flank %r shorter than %d "
                    "residues; cannot score its cleavage site",
                    peptide, c_flank, _C_FLANK_REQUIRED)
                meta.append((peptide, n_flank, c_flank, None))
                continue
            self._check_cleavage_residues(peptide, c_flank, index=i)
            # NetCleave scores only the 7-residue C-terminal cleavage site
            # (4 peptide C-terminal residues + 3 downstream residues); deduplicate
            # identical sites while scoring each unique site in its own surrogate
            # protein so repeats never confuse regex matching.
            req_idx = site_to_req_idx.get(expected_site)
            if req_idx is None:
                req_idx = len(requests)
                site_to_req_idx[expected_site] = req_idx
                requests.append((peptide, peptide + c_flank, expected_site))
            meta.append((peptide, n_flank, c_flank, req_idx))

        scores = self._run_netcleave(requests)

        results = []
        for peptide, n_flank, c_flank, req_idx in meta:
            score = None if req_idx is None else scores[req_idx]
            results.append(self._make_result(
                peptide, score, n_flank=n_flank, c_flank=c_flank))
        return results

    uses_flanking_sequences = True

    def protein_input_flank_lengths(self):
        """Return the context required to build the cleavage site.

        Returns
        -------
        tuple of int
            Only the downstream residues contribute to the input site.
            The scanner can record additional flanks on its predictions.
        """
        return (0, _C_FLANK_REQUIRED)

    def predict_proteins(self, sequence_dict, peptide_lengths=None,
                         flank_length=3):
        """Score peptides scanned from full protein sequences.

        Each peptide is scored in its real protein context, so NetCleave sees
        the true downstream residues. This is the preferred entry-point.

        Parameters
        ----------
        sequence_dict : dict or str
        peptide_lengths : list of int, optional
            Default: ``[8, 9, 10, 11, 12]`` for class I, ``[15]`` for class II.
        flank_length : int
            Residues of flank recorded on each Prediction (default 3).

        Returns
        -------
        dict mapping sequence_name -> list of PeptideResult
        """
        sequence_dict = _normalize_sequence_dict(sequence_dict)
        flank_length = validate_flank_length(flank_length)
        if peptide_lengths is None:
            peptide_lengths = self.default_peptide_lengths
        elif isinstance(peptide_lengths, int):
            peptide_lengths = [peptide_lengths]
        else:
            peptide_lengths = list(peptide_lengths)

        # Ensure at least 3 downstream residues are captured for the cleavage
        # site, even if the caller asks for a shorter recorded flank.
        contexts = _peptide_contexts(
            sequence_dict, peptide_lengths, flank_length,
            n_flank_length=flank_length,
            c_flank_length=max(flank_length, _C_FLANK_REQUIRED))

        # Score each unique 7-residue C-terminal cleavage site once in a
        # surrogate protein (peptide + downstream flank). Peptides of different
        # lengths ending at the same C-terminal bond share the exact same site.
        requests, meta = [], []
        site_to_req_idx = {}
        for context in contexts:
            expected_site = self._expected_site(context.peptide, context.c_flank)
            if not expected_site:
                meta.append((context, None))
                continue
            self._check_cleavage_residues(context.peptide, context.c_flank)
            req_idx = site_to_req_idx.get(expected_site)
            if req_idx is None:
                req_idx = len(requests)
                site_to_req_idx[expected_site] = req_idx
                requests.append((
                    context.peptide,
                    context.peptide + context.c_flank,
                    expected_site))
            meta.append((context, req_idx))

        scores = self._run_netcleave(requests)

        results = defaultdict(list)
        for context, req_idx in meta:
            score = None if req_idx is None else scores[req_idx]
            recorded_n = context.n_flank[-flank_length:] if flank_length else ""
            recorded_c = context.c_flank[:flank_length] if flank_length else ""
            results[context.source_sequence_name].append(self._make_result(
                context.peptide, score,
                n_flank=recorded_n, c_flank=recorded_c,
                source_sequence_name=context.source_sequence_name,
                offset=context.offset))
        return dict(results)

    def _make_result(self, peptide, score, n_flank="", c_flank="",
                     source_sequence_name=None, offset=0):
        if score is None:
            return PeptideResult(preds=())
        return PeptideResult(preds=(Prediction(
            kind=self._pred_kind(),
            score=score,
            peptide=peptide,
            n_flank=n_flank,
            c_flank=c_flank,
            source_sequence_name=source_sequence_name,
            offset=offset,
            predictor_name=self._predictor_name(),
        ),))

    def predict_dataframe(self, peptides, sample_name="", *, n_flanks=None,
                          c_flanks=None):
        """``predict()`` flattened to a DataFrame."""
        if not isinstance(sample_name, str):
            raise TypeError(
                f"sample_name must be str, got {type(sample_name).__name__}")
        return peptide_results_dataframe(
            self.predict(peptides, n_flanks=n_flanks, c_flanks=c_flanks),
            sample_name)

    def predict_proteins_dataframe(self, sequence_dict, peptide_lengths=None,
                                   flank_length=3, sample_name=""):
        """``predict_proteins()`` flattened to a DataFrame."""
        results = self.predict_proteins(
            sequence_dict, peptide_lengths, flank_length)
        return peptide_results_dataframe(results, sample_name)


class NetCleave_I(NetCleave):
    """NetCleave for the MHC-I (proteasomal) pathway."""
    def __init__(self, mhc_allele="HLA", *, netcleave_path=None, model_path=None,
                 python_executable=None, subprocess_timeout=NETCLEAVE_TIMEOUT_SECONDS):
        super().__init__(
            mhc_class="I", mhc_allele=mhc_allele, netcleave_path=netcleave_path,
            model_path=model_path, python_executable=python_executable,
            subprocess_timeout=subprocess_timeout)


class NetCleave_II(NetCleave):
    """NetCleave for the MHC-II (endolysosomal) pathway."""
    def __init__(self, mhc_allele="HLA", *, netcleave_path=None, model_path=None,
                 python_executable=None, subprocess_timeout=NETCLEAVE_TIMEOUT_SECONDS):
        super().__init__(
            mhc_class="II", mhc_allele=mhc_allele, netcleave_path=netcleave_path,
            model_path=model_path, python_executable=python_executable,
            subprocess_timeout=subprocess_timeout)
