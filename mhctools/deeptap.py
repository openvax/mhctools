# Copyright (c) 2016. Mount Sinai School of Medicine
#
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

"""Wrapper for DeepTAP — a BiGRU predictor of TAP transport / binding.

TAP (transporter associated with antigen processing) shuttles cytosolic
peptides into the ER for MHC-I loading, and is a distinct step of the
processing pathway from proteasomal cleavage (NetChop / NetCleave / Pepsickle).
mhctools otherwise has no TAP predictor; DeepTAP fills that gap and emits
``Kind.tap_transport``.

Like the cleavage predictors, DeepTAP is allele-independent: it scores each
peptide once, so ``predict()`` returns one prediction per peptide (with an empty
``allele``). When ``n_flanks`` are provided (or via :meth:`predict_proteins`),
DeepTAP evaluates N-terminally extended precursor substrates
``n_flank[-k:] + peptide`` across ``precursor_overhangs`` (default ``0..4`` aa,
matching cytosolic pre-ERAP1 substrates up to DeepTAP's 17-aa limit) and
aggregates across valid precursors per trimmed mature epitope.

DeepTAP ships its pretrained weights in-repo (Apache-2.0) but pins an old stack
(pytorch-lightning==1.9.2, torch). To keep that out of the mhctools environment,
this wrapper shells out to DeepTAP's own ``deeptap.py`` CLI in an upstream
checkout (fetched with ``mhctools fetch deeptap`` or set by ``DEEPTAP_HOME``),
run by a user-provided interpreter
(``DEEPTAP_PYTHON``, default the current one); the checkpoints also load under
modern Lightning.

Upstream: https://github.com/zjupgx/DeepTAP
Cite: Chen et al., Comput. Biol. Med. 2023 — "DeepTAP: An RNN-based method of
TAP-binding peptide prediction in the selection of tumor neoantigens".
"""

from collections import defaultdict
from dataclasses import replace
from os.path import exists, join
from tempfile import mkdtemp

import pandas as pd

from ._validation import scan_lengths, validate_flank_length
from .artifacts import resolve_artifact_path
from .base_predictor import (
    DEFAULT_CLASS_I_PEPTIDE_LENGTHS,
    _check_flank_inputs,
    _normalize_sequence_dict,
    _peptide_contexts,
)
from .cleanup_context import CleanupFiles
from .hardware import GIB, PredictorCapabilities
from .optional_backend import ModelIdentity
from .pred import Kind, PeptideResult, Prediction, peptide_results_dataframe
from .process_helpers import python_import_error, resolve_sidecar_python, run_command
from .unsupported_residue import UnsupportedResidueError
from .wrapper_base import AlleleFreePredictor

# DeepTAP one-hot encodes the 20 standard amino acids plus "X" (unknown /
# padding) and pads every peptide to a fixed width of 17; longer peptides
# overflow its input tensor, so 17 is a hard model limit.
DEEPTAP_REVISION = "d2dad5bdea146ecc245304f509e97ae8137f94fd"
DEEPTAP_MAX_PEPTIDE_LENGTH = 17
DEFAULT_DEEPTAP_PRECURSOR_OVERHANGS = (0, 1, 2, 3, 4)
_VALID_AMINO_ACIDS = frozenset("ACDEFGHIKLMNPQRSTVWYX")

_TASK_TYPES = ("cla", "reg")
_AGGREGATIONS = ("max", "mean")


# Third-party modules DeepTAP's own CLI imports. Everything else it needs is
# in the checkout, so these decide whether the sidecar can run at all.
DEEPTAP_SIDECAR_MODULES = ("torch", "pytorch_lightning", "numpy", "pandas")


def deeptap_runtime_available(deeptap_python=None, timeout=120):
    """Whether that interpreter can run DeepTAP.

    Locating the checkout is not enough: the default interpreter is whichever
    one is running mhctools, and DeepTAP pins an old ``pytorch-lightning`` that
    it need not have at all.
    """
    return deeptap_runtime_error(deeptap_python, timeout) is None


def deeptap_runtime_error(deeptap_python=None, timeout=120):
    """Explain a failed DeepTAP dependency check, or return None on success."""
    return python_import_error(
        resolve_sidecar_python(deeptap_python, "DEEPTAP_PYTHON"), DEEPTAP_SIDECAR_MODULES,
        timeout=timeout)


def normalize_precursor_overhangs(overhangs, *, min_overhang=0):
    """Validate and deduplicate N-terminal precursor overhang lengths.

    Parameters
    ----------
    overhangs : int or iterable of int
        Non-negative N-terminal overhang lengths (residues upstream of P1).
    min_overhang : int
        Minimum permitted overhang value (0 for DeepTAP, 1 for ERAMER).

    Returns
    -------
    tuple of int
        Deduplicated overhang lengths preserving input order.
    """
    if isinstance(overhangs, bool):
        raise ValueError("precursor_overhangs must be integers, not bool")
    if isinstance(overhangs, int):
        raw = [overhangs]
    else:
        raw = list(overhangs)
    if not raw:
        raise ValueError("precursor_overhangs must be non-empty")
    cleaned = []
    seen = set()
    for item in raw:
        if isinstance(item, bool) or not isinstance(item, int):
            raise ValueError(
                "precursor_overhangs entries must be int, got %r" % (item,))
        if item < min_overhang:
            raise ValueError(
                "precursor_overhangs entries must be >= %d, got %d"
                % (min_overhang, item))
        if item not in seen:
            seen.add(item)
            cleaned.append(item)
    return tuple(cleaned)


def expand_tap_precursors(
        peptide,
        n_flank="",
        overhangs=DEFAULT_DEEPTAP_PRECURSOR_OVERHANGS,
        max_peptide_length=DEEPTAP_MAX_PEPTIDE_LENGTH):
    """Build valid N-terminally extended TAP precursor substrates for one epitope.

    Parameters
    ----------
    peptide : str
        Trimmed mature epitope sequence.
    n_flank : str
        Upstream N-terminal flanking sequence (immediately preceding P1).
    overhangs : iterable of int
        N-terminal overhang lengths ``k`` to evaluate (``k = 0`` yields the
        mature epitope itself).
    max_peptide_length : int
        Upper length bound supported by DeepTAP (at most 17).

    Returns
    -------
    list of str
        Deduplicated valid precursor sequences of length ``<= max_peptide_length``.
    """
    peptide = peptide.strip().upper()
    n_flank = n_flank.strip().upper() if n_flank else ""
    precursors = []
    seen = set()
    for k in overhangs:
        if k == 0:
            candidate = peptide
        else:
            if len(n_flank) < k:
                continue
            candidate = n_flank[-k:] + peptide
        if len(candidate) > max_peptide_length:
            continue
        if candidate not in seen:
            seen.add(candidate)
            precursors.append(candidate)
    return precursors


class DeepTAP(AlleleFreePredictor):
    """Wrapper for the DeepTAP TAP-transport predictor.

    Parameters
    ----------
    task_type : str
        ``"cla"`` (classification; ``score`` in 0-1, higher = stronger TAP
        binding) or ``"reg"`` (regression; also fills ``value`` with the
        predicted affinity in nM, lower = stronger). Default ``"cla"``.
    deeptap_home : str, optional
        Path to a DeepTAP checkout. Resolved from the argument, then
        ``$DEEPTAP_HOME``, then ``~/DeepTAP``.
    deeptap_python : str, optional
        Interpreter that can run DeepTAP (has torch + pytorch-lightning).
        Resolved from the argument, then ``$DEEPTAP_PYTHON``, then the current
        interpreter (``sys.executable``).
    max_peptide_length : int
        Peptides longer than this are rejected. Capped at DeepTAP's hard limit
        of 17. Default 17.
    precursor_overhangs : tuple of int
        N-terminal overhang lengths ``k`` evaluated as ``n_flank[-k:] + peptide``
        when ``n_flanks`` are supplied (or in :meth:`predict_proteins`).
        Default ``(0, 1, 2, 3, 4)``.
    aggregation : str
        How to aggregate across valid precursors when ``n_flanks`` are supplied:
        ``"max"`` (default; takes max ``score`` and min affinity ``value``) or
        ``"mean"``.
    """

    @classmethod
    def capabilities(cls) -> PredictorCapabilities:
        """Return DeepTAP's hardware capabilities (upstream CLI runs on CPU)."""
        return PredictorCapabilities(
            supported_backends=("cpu",),
            host_ram_per_worker_bytes=1 * GIB,
        )

    @classmethod
    def fetch(cls, version=None, data_dir=None):
        """Fetch the pinned DeepTAP code and weights."""
        from .artifacts import fetch
        return fetch("deeptap", version=version, data_dir=data_dir)

    mhc_class = "I"
    uses_flanking_sequences = True
    default_peptide_lengths = DEFAULT_CLASS_I_PEPTIDE_LENGTHS
    predictor_version = DEEPTAP_REVISION

    def __init__(
            self,
            task_type="cla",
            deeptap_home=None,
            deeptap_python=None,
            max_peptide_length=DEEPTAP_MAX_PEPTIDE_LENGTH,
            precursor_overhangs=DEFAULT_DEEPTAP_PRECURSOR_OVERHANGS,
            aggregation="max"):
        if task_type not in _TASK_TYPES:
            raise ValueError(
                "task_type must be one of %s, got %r"
                % (_TASK_TYPES, task_type))
        if max_peptide_length > DEEPTAP_MAX_PEPTIDE_LENGTH:
            raise ValueError(
                "DeepTAP pads peptides to %d residues; max_peptide_length "
                "cannot exceed that (got %d)"
                % (DEEPTAP_MAX_PEPTIDE_LENGTH, max_peptide_length))
        if aggregation not in _AGGREGATIONS:
            raise ValueError(
                "aggregation must be one of %s, got %r"
                % (_AGGREGATIONS, aggregation))
        self.task_type = task_type
        self.deeptap_home = str(resolve_artifact_path("deeptap", deeptap_home))
        self.deeptap_python = resolve_sidecar_python(deeptap_python, "DEEPTAP_PYTHON")
        self.max_peptide_length = max_peptide_length
        self.precursor_overhangs = normalize_precursor_overhangs(
            precursor_overhangs, min_overhang=0)
        self.aggregation = aggregation

    def __str__(self):
        return (
            "DeepTAP(task_type=%r, precursor_overhangs=%r, aggregation=%r, "
            "deeptap_home=%r)"
            % (self.task_type, self.precursor_overhangs, self.aggregation,
               self.deeptap_home)
        )

    def _default_pred_kind(self):
        return Kind.tap_transport

    def protein_input_flank_lengths(self):
        """Return upstream/downstream flank residues needed for protein scanning."""
        return (max(self.precursor_overhangs), 0)

    def _check_peptides(self, peptides, *, enforce_length=True):
        for index, peptide in enumerate(peptides):
            if not peptide:
                raise ValueError("Empty peptide is not allowed")
            if enforce_length and len(peptide) > self.max_peptide_length:
                raise ValueError(
                    "DeepTAP supports peptides up to %d residues; got %r "
                    "(length %d)"
                    % (self.max_peptide_length, peptide, len(peptide)))
            invalid = set(peptide) - _VALID_AMINO_ACIDS
            if invalid:
                raise UnsupportedResidueError(
                    "Peptide %r contains characters DeepTAP cannot encode: %s"
                    % (peptide, "".join(sorted(invalid))),
                    peptides=(peptide,),
                    residues=invalid,
                    input_indices=(index,),
                    field="peptide",
                    predictor_name=self.__class__.__name__,
                )

    def _run_deeptap_batch(self, unique_peptides):
        """Execute upstream ``deeptap.py`` once on a deduplicated sequence list."""
        if not unique_peptides:
            return {}
        temp_dir = mkdtemp(prefix="mhctools", suffix="deeptap")
        # DeepTAP derives the output basename from the input filename up to the
        # first ".", so keep the stem dot-free.
        input_file_path = join(temp_dir, "deeptap_input.csv")
        output_file_path = join(
            temp_dir, "deeptap_input_DeepTAP_%s_predresult.csv" % self.task_type)
        rank_file_path = join(
            temp_dir,
            "deeptap_input_DeepTAP_%s_predresult_rank.csv" % self.task_type)
        pd.DataFrame({"peptide": unique_peptides}).to_csv(
            input_file_path, index=False)

        args = [
            self.deeptap_python,
            join(self.deeptap_home, "deeptap.py"),
            "-t", self.task_type,
            "-f", input_file_path,
            "-o", temp_dir,
        ]

        with CleanupFiles(
                filenames=[input_file_path, output_file_path, rank_file_path],
                directories=[temp_dir]):
            run_command(args, suppress_stderr=False)
            if not exists(output_file_path):
                raise ValueError(
                    "DeepTAP produced no output file %r" % output_file_path)
            preds_by_peptide = parse_deeptap_results(
                output_file_path, self.task_type)

        missing = [
            peptide for peptide in unique_peptides
            if peptide not in preds_by_peptide
        ]
        if missing:
            raise ValueError(
                "DeepTAP output missing %d requested peptide(s): %s"
                % (len(missing), ", ".join(repr(p) for p in missing[:5])))
        return preds_by_peptide

    def precursor_sequences(self, peptide, n_flank):
        """List eligible substrates in the configured overhang order.

        Parameters
        ----------
        peptide, n_flank : str
            Mature peptide and observed upstream sequence in N to C order.

        Returns
        -------
        list of str
            Substrates within the model's length limits.
        """
        return expand_tap_precursors(
            peptide, n_flank, self.precursor_overhangs, self.max_peptide_length)

    def predict_precursors(self, peptides, n_flanks) -> list[dict[int, Prediction]]:
        """Score individual substrates before aggregation.

        Parameters
        ----------
        peptides, n_flanks : str or iterable of str
            Mature peptides and aligned upstream sequences. Use an empty
            string for a known protein N terminus.

        Returns
        -------
        list of dict of int to Prediction
            One mapping per occurrence, keyed by extension length. Each
            prediction names the actual substrate. An empty mapping means
            that no configured extension fits.
        """
        raw, upstream, _ = _check_flank_inputs(peptides, n_flanks)
        if upstream is None:
            raise ValueError("predict_precursors requires explicit n_flanks")
        peptide_list = [p.strip().upper() for p in raw]
        n_flank_list = [n.strip().upper() for n in upstream]
        self._check_peptides(peptide_list, enforce_length=False)
        substrates = []
        for index, (peptide, n_flank) in enumerate(zip(peptide_list, n_flank_list)):
            row_seqs = self.precursor_sequences(peptide, n_flank)
            used_k = max((len(seq) - len(peptide) for seq in row_seqs), default=0)
            if used_k > 0 and n_flank:
                used_flank = n_flank[-used_k:]
                invalid = set(used_flank) - _VALID_AMINO_ACIDS
                if invalid:
                    raise UnsupportedResidueError(
                        "N-flank %r for peptide %r contains characters DeepTAP "
                        "cannot encode: %s"
                        % (n_flank, peptide, "".join(sorted(invalid))),
                        peptides=(peptide,),
                        residues=invalid,
                        input_indices=(index,),
                        field="n_flank",
                        predictor_name=self.__class__.__name__,
                    )
            substrates.append(row_seqs)

        unique = dict.fromkeys(seq for row in substrates for seq in row)
        predictions = self._run_deeptap_batch(list(unique))
        return [
            {len(seq) - len(peptide): predictions[seq][0] for seq in row}
            for peptide, row in zip(peptide_list, substrates, strict=True)
        ]

    def predict(self, peptides, n_flanks=None, c_flanks=None):
        """Predict TAP transport for a list of peptides.

        Parameters
        ----------
        peptides : str or iterable of str
            Candidate epitope sequences.
        n_flanks : str or iterable of str, optional
            Upstream N-terminal flanking sequences, one per peptide. When
            supplied, DeepTAP evaluates N-extended precursors
            ``n_flank[-k:] + peptide`` across ``self.precursor_overhangs`` and
            aggregates scores back onto the trimmed mature peptide.
        c_flanks : str or iterable of str, optional
            Downstream C-terminal flanking sequences, accepted for interface
            parity with flank-aware predictors and recorded on each
            :class:`Prediction`.

        Returns
        -------
        list of PeptideResult
            One entry per input peptide, each holding a single
            ``Kind.tap_transport`` prediction on the mature peptide. When no
            requested precursor overhang fits within ``max_peptide_length`` or
            the supplied N-flank, the prediction has ``score=None`` and
            ``measurement_context.status == "missing"`` so DataFrame outputs
            preserve 1:1 row alignment.
        """
        raw_peptides, raw_n_flanks, raw_c_flanks = _check_flank_inputs(
            peptides, n_flanks, c_flanks)
        peptide_list = [p.strip().upper() for p in raw_peptides]
        if not peptide_list:
            return []

        if raw_n_flanks is None:
            self._check_peptides(peptide_list)
            unique_peps = list(dict.fromkeys(peptide_list))
            preds_by_peptide = self._run_deeptap_batch(unique_peps)
            return [
                PeptideResult(preds=tuple(
                    replace(pred, c_flank=raw_c_flanks[i].strip().upper())
                    if raw_c_flanks is not None else pred
                    for pred in preds_by_peptide[peptide]))
                for i, peptide in enumerate(peptide_list)
            ]

        n_flank_list = [f.strip().upper() for f in raw_n_flanks]
        c_flank_list = (
            [f.strip().upper() for f in raw_c_flanks]
            if raw_c_flanks is not None else [""] * len(peptide_list)
        )

        per_item_precursors = self.predict_precursors(peptide_list, n_flank_list)
        predictor_name = "deeptap_%s" % self.task_type
        identity = ModelIdentity(
            software_version=DEEPTAP_REVISION,
            model_name=predictor_name,
        ).identity_fields()
        results = []
        for peptide, n_flank, c_flank, precs in zip(
                peptide_list, n_flank_list, c_flank_list, per_item_precursors):
            if not precs:
                results.append(PeptideResult(preds=(Prediction(
                    kind=Kind.tap_transport,
                    score=None,
                    value=None,
                    peptide=peptide,
                    n_flank=n_flank,
                    c_flank=c_flank,
                    predictor_name=predictor_name,
                    predictor_version=DEEPTAP_REVISION,
                    **identity,
                ),)))
                continue
            prec_preds = precs.values()
            scores = [float(pr.score) for pr in prec_preds if pr.score is not None]
            agg_score = (
                max(scores) if self.aggregation == "max"
                else sum(scores) / len(scores)
            )
            agg_value = None
            if self.task_type == "reg":
                vals = [float(pr.value) for pr in prec_preds if pr.value is not None]
                if vals:
                    agg_value = (
                        min(vals) if self.aggregation == "max"
                        else sum(vals) / len(vals)
                    )
            results.append(PeptideResult(preds=(Prediction(
                kind=Kind.tap_transport,
                score=float(agg_score),
                value=agg_value,
                peptide=peptide,
                n_flank=n_flank,
                c_flank=c_flank,
                predictor_name=predictor_name,
                predictor_version=DEEPTAP_REVISION,
                **identity,
            ),)))
        return results

    def predict_proteins(
            self,
            sequence_dict,
            peptide_lengths=None,
            flank_length=None):
        """Predict TAP transport across peptides scanned from full protein sequences.

        Parameters
        ----------
        sequence_dict : dict or str
            Mapping of sequence names to protein amino-acid sequences (or one
            raw sequence string).
        peptide_lengths : iterable of int, optional
            Mature epitope lengths to scan. Default ``(8, 9, 10, 11, 12)``.
        flank_length : int, optional
            Residues of flanking context to record on each returned
            :class:`Prediction`. Defaults to ``max(self.precursor_overhangs)``.

        Returns
        -------
        dict mapping str -> list of PeptideResult
        """
        sequence_dict = _normalize_sequence_dict(sequence_dict)
        lengths = scan_lengths(
            self.default_peptide_lengths
            if peptide_lengths is None else peptide_lengths
        )

        max_k = max(self.precursor_overhangs)
        record_flank = max_k if flank_length is None else validate_flank_length(flank_length)
        n_flank_len = max(record_flank, max_k)
        contexts = _peptide_contexts(
            sequence_dict,
            lengths,
            n_flank_length=n_flank_len,
            c_flank_length=record_flank,
        )
        if not contexts:
            return {name: [] for name in sequence_dict}

        batch_results = self.predict(
            [ctx.peptide for ctx in contexts],
            n_flanks=[ctx.n_flank for ctx in contexts],
            c_flanks=[ctx.c_flank for ctx in contexts],
        )
        by_source = defaultdict(list)
        for name in sequence_dict:
            by_source[name] = []
        for ctx, result in zip(contexts, batch_results):
            recorded_n = ctx.n_flank[-record_flank:] if record_flank else ""
            recorded_c = ctx.c_flank[:record_flank] if record_flank else ""
            updated_preds = tuple(
                replace(
                    pred,
                    n_flank=recorded_n,
                    c_flank=recorded_c,
                    source_sequence_name=ctx.source_sequence_name,
                    offset=ctx.offset,
                )
                for pred in result.preds
            )
            by_source[ctx.source_sequence_name].append(
                PeptideResult(preds=updated_preds))
        return dict(by_source)

    def predict_proteins_dataframe(
            self,
            sequence_dict,
            peptide_lengths=None,
            flank_length=None,
            sample_name=""):
        """``predict_proteins()`` flattened to a DataFrame."""
        results = self.predict_proteins(
            sequence_dict,
            peptide_lengths=peptide_lengths,
            flank_length=flank_length,
        )
        return peptide_results_dataframe(results, sample_name)


def parse_deeptap_results(filename, task_type="cla"):
    """Parse a DeepTAP prediction CSV into ``{peptide: [Prediction]}``.

    DeepTAP's ``cla`` output has columns ``peptide,pred_score,pred_label`` and
    its ``reg`` output ``peptide,pred_score,pred_affinity,pred_label``. In both,
    ``pred_score`` is in 0-1 with higher = stronger TAP binding; in ``reg`` mode
    the predicted affinity (nM, lower = stronger) is also surfaced as ``value``.

    Parameters
    ----------
    filename : str
    task_type : str
        ``"cla"`` or ``"reg"`` — selects whether ``pred_affinity`` is expected.

    Returns
    -------
    dict mapping peptide -> list with a single Prediction
    """
    df = pd.read_csv(filename, keep_default_na=False)
    columns = list(df.columns)
    required = ["peptide", "pred_score"]
    if task_type == "reg":
        required.append("pred_affinity")
    missing = [c for c in required if c not in columns]
    if missing:
        raise ValueError(
            "DeepTAP output missing column(s) %s; got %s"
            % (missing, columns))

    predictor_name = "deeptap_%s" % task_type
    identity = ModelIdentity(
        software_version=DEEPTAP_REVISION,
        model_name=predictor_name,
    ).identity_fields()
    results = {}
    for row in df.itertuples(index=False):
        peptide = str(getattr(row, "peptide")).strip().upper()
        value = None
        if task_type == "reg":
            value = float(getattr(row, "pred_affinity"))
        results[peptide] = [Prediction(
            kind=Kind.tap_transport,
            score=float(getattr(row, "pred_score")),
            peptide=peptide,
            value=value,
            predictor_name=predictor_name,
            predictor_version=DEEPTAP_REVISION,
            **identity)]
    return results
