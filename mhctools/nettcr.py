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

"""Wrapper for NetTCR-2.2 (https://github.com/mnielLab/NetTCR-2.2).

NetTCR-2.2 predicts pMHC:TCR binding — whether a paired αβ T-cell receptor
(given by its six CDR loops) recognises a given (class-I) peptide. This is a
different modality from the MHC-ligand predictors in the rest of mhctools:
the input is ``(peptide, TCR)`` rather than ``(peptide, allele)``, and the
output kind is :attr:`~mhctools.pred.Kind.pMHC_TCR_binding`.

Unlike the DTU ``netMHC*`` tools, NetTCR ships its pretrained weights
directly in its git repository as small TFLite models (the pan ensemble is
20 models of ~0.4 MB each). This wrapper runs them **in-process** through
mhctools's built-in pure-NumPy TFLite evaluator — it needs neither NetTCR's
conda environment nor TensorFlow/LiteRT. We only require the model snapshot
(``mhctools fetch nettcr --accept-license``).

The BLOSUM50 encoding, per-feature padding lengths, and name-based input
tensor assignment here reproduce ``src/predict.py`` from NetTCR-2.2. Scores are
the mean over the pan cross-validation ensemble, matching the published usage.
"""

from __future__ import annotations

import glob
import os

import numpy as np
import pandas as pd

from ._tflite_numpy import NumpyTFLiteInterpreter
from ._validation import deduplicate_batch
from .artifacts import resolve_artifact_path
from .optional_backend import ModelIdentity
from .unsupported_residue import UnsupportedResidueError
from .pred import Kind, PeptideResult, Prediction, peptide_results_dataframe
from .tcr import TCR

NETTCR_REVISION = "7cead3fe6dcb539ff8e2d9121586dafca1e059c2"


# BLOSUM50, restricted to the 20 standard amino acids, in NetTCR's column
# order (A R N D C Q E G H I L K M F P S T W Y V). Copied verbatim from
# NetTCR-2.2 `src/keras_utils.py` (`blosum50_20aa`).
_BLOSUM50_20AA = {
    'A': (5, -2, -1, -2, -1, -1, -1, 0, -2, -1, -2, -1, -1, -3, -1, 1, 0, -3, -2, 0),
    'R': (-2, 7, -1, -2, -4, 1, 0, -3, 0, -4, -3, 3, -2, -3, -3, -1, -1, -3, -1, -3),
    'N': (-1, -1, 7, 2, -2, 0, 0, 0, 1, -3, -4, 0, -2, -4, -2, 1, 0, -4, -2, -3),
    'D': (-2, -2, 2, 8, -4, 0, 2, -1, -1, -4, -4, -1, -4, -5, -1, 0, -1, -5, -3, -4),
    'C': (-1, -4, -2, -4, 13, -3, -3, -3, -3, -2, -2, -3, -2, -2, -4, -1, -1, -5, -3, -1),
    'Q': (-1, 1, 0, 0, -3, 7, 2, -2, 1, -3, -2, 2, 0, -4, -1, 0, -1, -1, -1, -3),
    'E': (-1, 0, 0, 2, -3, 2, 6, -3, 0, -4, -3, 1, -2, -3, -1, -1, -1, -3, -2, -3),
    'G': (0, -3, 0, -1, -3, -2, -3, 8, -2, -4, -4, -2, -3, -4, -2, 0, -2, -3, -3, -4),
    'H': (-2, 0, 1, -1, -3, 1, 0, -2, 10, -4, -3, 0, -1, -1, -2, -1, -2, -3, 2, -4),
    'I': (-1, -4, -3, -4, -2, -3, -4, -4, -4, 5, 2, -3, 2, 0, -3, -3, -1, -3, -1, 4),
    'L': (-2, -3, -4, -4, -2, -2, -3, -4, -3, 2, 5, -3, 3, 1, -4, -3, -1, -2, -1, 1),
    'K': (-1, 3, 0, -1, -3, 2, 1, -2, 0, -3, -3, 6, -2, -4, -1, 0, -1, -3, -2, -3),
    'M': (-1, -2, -2, -4, -2, 0, -2, -3, -1, 2, 3, -2, 7, 0, -3, -2, -1, -1, 0, 1),
    'F': (-3, -3, -4, -5, -2, -4, -3, -4, -1, 0, 1, -4, 0, 8, -4, -3, -2, 1, 4, -1),
    'P': (-1, -3, -2, -1, -4, -1, -1, -2, -2, -3, -4, -1, -3, -4, 10, -1, -1, -4, -3, -3),
    'S': (1, -1, 1, 0, -1, 0, -1, 0, -1, -3, -3, 0, -2, -3, -1, 5, 2, -4, -2, -2),
    'T': (0, -1, 0, -1, -1, -1, -1, -2, -2, -1, -1, -1, -1, -2, -1, 2, 5, -3, -2, 0),
    'W': (-3, -3, -4, -5, -5, -1, -3, -3, -3, -3, -2, -3, -1, 1, -4, -4, -3, 15, 2, -3),
    'Y': (-2, -1, -2, -3, -3, -1, -2, -3, 2, -1, -1, -2, 0, 4, -3, -2, -2, 2, 8, -1),
    'V': (0, -3, -3, -4, -1, -3, -3, -4, -4, 4, 1, -3, 1, -1, -3, -2, 0, -3, -1, 5),
}
_BLOSUM50 = {aa: np.array(vec, dtype=np.float32) for aa, vec in _BLOSUM50_20AA.items()}

# NetTCR encodes residues as BLOSUM50 rows, pads missing positions with a
# constant, then divides the whole array by this factor. Residues become
# BLOSUM50/5 and padded positions become -1 (= -5 / 5).
_PAD_VALUE = -5.0
_NORM_FACTOR = 5.0
_BLOSUM50_SCALED = {
    aa: (vec / np.float32(_NORM_FACTOR)).astype(np.float32)
    for aa, vec in _BLOSUM50.items()
}
_PAD_ROW_SCALED = np.full(20, _PAD_VALUE / _NORM_FACTOR, dtype=np.float32)
_ASCII_TO_ROW = np.full(128, -1, dtype=np.int16)
_SCALED_TABLE = np.vstack([
    _BLOSUM50_SCALED[aa] for aa in _BLOSUM50_20AA
] + [_PAD_ROW_SCALED]).astype(np.float32)
_PAD_TABLE_INDEX = len(_BLOSUM50_20AA)
for _row_i, _aa in enumerate(_BLOSUM50_20AA):
    _ASCII_TO_ROW[ord(_aa)] = _row_i
_VALID_AAS = frozenset(_BLOSUM50_20AA)

# Per-feature maximum sequence lengths (from NetTCR-2.2 `src/predict.py`).
_FEATURE_MAX_LEN = {
    "pep": 12,
    "a1": 7,
    "a2": 8,
    "a3": 22,
    "b1": 6,
    "b2": 7,
    "b3": 23,
}


def _load_interpreter(model_path):
    """Load a NetTCR TFLite model using the built-in pure-NumPy evaluator."""
    return NumpyTFLiteInterpreter(model_path=model_path)


def _clean_feature_seq(seq, feature, index):
    if seq is None or (isinstance(seq, float) and np.isnan(seq)):
        if feature == "pep":
            raise ValueError("NetTCR peptide at index %d cannot be empty or NaN" % index)
        return ""
    if not isinstance(seq, str):
        raise TypeError(
            "NetTCR feature %r expected str at index %d, got %s"
            % (feature, index, type(seq).__name__))
    cleaned = seq.strip().upper()
    if feature == "pep" and not cleaned:
        raise ValueError("NetTCR peptide at index %d cannot be empty" % index)
    return cleaned


def _encode_feature(sequences, feature):
    """BLOSUM50-encode a list of sequences for one NetTCR feature.

    Returns a ``float32`` array of shape ``(n, max_len, 20)`` where residues
    are BLOSUM50/5 and padded positions are -1, matching NetTCR's
    ``enc_list_bl_max_len(...) / 5``.
    """
    max_len = _FEATURE_MAX_LEN[feature]
    n = len(sequences)
    if n == 0:
        return np.empty((0, max_len, 20), dtype=np.float32)
    idx_matrix = np.full((n, max_len), _PAD_TABLE_INDEX, dtype=np.int16)
    for i, raw_seq in enumerate(sequences):
        seq = _clean_feature_seq(raw_seq, feature, i)
        if len(seq) > max_len:
            raise ValueError(
                "NetTCR feature %r max length is %d, got %d-mer %r"
                % (feature, max_len, len(seq), seq))
        if not seq:
            continue
        raw_bytes = seq.encode("latin-1", errors="replace")
        codes = np.frombuffer(raw_bytes, dtype=np.uint8)
        if int(np.max(codes)) >= 128:
            invalid = sorted(set(seq) - _VALID_AAS)
            bad_aa = invalid[0]
            raise UnsupportedResidueError(
                "Unknown amino acid %r in NetTCR feature %r sequence %r"
                % (bad_aa, feature, seq),
                peptides=(seq,),
                residues=invalid,
                input_indices=(i,),
                field=feature,
                predictor_name="NetTCR",
            )
        rows = _ASCII_TO_ROW[codes]
        if (rows < 0).any():
            bad_pos = int(np.flatnonzero(rows < 0)[0])
            bad_aa = seq[bad_pos]
            invalid = sorted(set(seq) - _VALID_AAS)
            raise UnsupportedResidueError(
                "Unknown amino acid %r in NetTCR feature %r sequence %r"
                % (bad_aa, feature, seq),
                peptides=(seq,),
                residues=invalid,
                input_indices=(i,),
                field=feature,
                predictor_name="NetTCR",
            )
        idx_matrix[i, : len(seq)] = rows
    return _SCALED_TABLE[idx_matrix]


class NetTCR:
    """Wrapper for NetTCR-2.2 pMHC:TCR binding predictions.

    Runs NetTCR-2.2's pan cross-validation ensemble in-process via a TFLite
    interpreter; the reported score is the mean over the ensemble. Models are
    loaded lazily on the first :meth:`predict` call and kept in memory.

    Parameters
    ----------
    nettcr_path : str, optional
        Path to the cloned NetTCR-2.2 repository root. If omitted, resolved
        from ``NETTCR_DIR`` or ``~/NetTCR-2.2`` / ``~/code/NetTCR-2.2``.
    checkpoint_dir : str, optional
        Directory of ``*.tflite`` ensemble models. Defaults to the pan model
        (``models/nettcr_2_2_pan/checkpoint``). Only the pan model
        generalises across arbitrary peptides; the peptide-specific and
        pretrained models are out of scope for this wrapper.

    Notes
    -----
    NetTCR-2.2 is distributed under an academic software license; this
    wrapper only *runs* an upstream installation and vendors none of it.

    Inference uses mhctools's pure-NumPy TFLite evaluator with stateless
    forward passes, so no TensorFlow or LiteRT dependency is required.
    """

    @classmethod
    def fetch(cls, version=None, data_dir=None, accept_license=False):
        """Fetch the pinned NetTCR pan-ensemble weights."""
        from .artifacts import fetch
        return fetch(
            "nettcr",
            version=version,
            data_dir=data_dir,
            accept_license=accept_license)

    def __init__(self, nettcr_path=None, checkpoint_dir=None):
        self.nettcr_dir = str(resolve_artifact_path("nettcr", nettcr_path))
        if checkpoint_dir is None:
            checkpoint_dir = os.path.join(
                self.nettcr_dir, "models", "nettcr_2_2_pan", "checkpoint")
        self.checkpoint_dir = checkpoint_dir
        self._model_paths = sorted(glob.glob(
            os.path.join(self.checkpoint_dir, "*.tflite")))
        if not self._model_paths:
            raise FileNotFoundError(
                "No NetTCR *.tflite models found in %s" % self.checkpoint_dir)
        # Lazy-loaded ensemble of pure-NumPy TFLite interpreters.
        self._interpreters = None

    def __str__(self):
        loaded = "loaded" if self._interpreters is not None else "not loaded"
        return "NetTCR(models=%d, %s)" % (len(self._model_paths), loaded)

    def __repr__(self):
        return str(self)

    def _predictor_name(self):
        return "nettcr"

    def kind_support(self):
        return {
            Kind.pMHC_TCR_binding: {
                # NetTCR takes no MHC allele as input; the peptide is
                # implicitly class-I-restricted.
                "mhc_dependence": "none",
                "mhc_class": "I",
            }
        }

    @property
    def supported_kinds(self):
        return tuple(self.kind_support())

    # ------------------------------------------------------------------
    # Model loading (lazy, cached)
    # ------------------------------------------------------------------

    def _ensure_loaded(self):
        if self._interpreters is None:
            self._interpreters = [
                _load_interpreter(path) for path in self._model_paths]

    # ------------------------------------------------------------------
    # Core prediction (in-process, batched over the ensemble)
    # ------------------------------------------------------------------

    def _predict_raw(self, peptides, tcrs):
        """Score parallel lists of peptides and :class:`TCR` objects.

        Deduplicates identical ``(peptide, cdr1a..cdr3b)`` feature tuples
        before running the 20-model TFLite ensemble and expands back to caller
        order. Returns a 1-D numpy array of ensemble-mean scores.
        """
        n = len(peptides)
        if n == 0:
            return np.zeros(0, dtype=np.float32)
        self._ensure_loaded()
        interpreters = self._interpreters
        assert interpreters is not None

        cleaned_peps = [_clean_feature_seq(p, "pep", i) for i, p in enumerate(peptides)]
        cdr_keys = ("a1", "a2", "a3", "b1", "b2", "b3")
        cleaned_cdrs = []
        for i, t in enumerate(tcrs):
            d = t.cdr_dict()
            cleaned_cdrs.append(tuple(
                _clean_feature_seq(d[k], k, i) for k in cdr_keys
            ))

        pair_keys = list(zip(cleaned_peps, cleaned_cdrs, strict=True))

        def _score_unique(unique_items):
            u_n = len(unique_items)
            encoded = {"pep": _encode_feature([item[0] for item in unique_items], "pep")}
            for pos, key in enumerate(cdr_keys):
                encoded[key] = _encode_feature(
                    [item[1][pos] for item in unique_items], key)
            total = np.zeros(u_n, dtype=np.float64)
            for interpreter in interpreters:
                inputs = interpreter.get_input_details()
                output = interpreter.get_output_details()[0]
                feed = {}
                for det in inputs:
                    # NetTCR names inputs "serving_default_<feature>:0"; match by
                    # the trailing feature token rather than by tensor order.
                    key = det["name"].split(":")[0].split("_")[-1]
                    try:
                        tensor = encoded[key]
                    except KeyError:
                        raise ValueError(
                            "NetTCR model has an unexpected input tensor %r "
                            "(parsed feature %r); expected one of %s"
                            % (det["name"], key, sorted(encoded))) from None
                    feed[det["index"]] = tensor
                out = interpreter.run(feed)[output["index"]]
                total += out.reshape(u_n)
            return (total / len(interpreters)).astype(np.float32).tolist()

        # Run full validation on all input indices even when duplicates exist,
        # so UnsupportedResidueError reports the exact failing input index.
        _encode_feature(cleaned_peps, "pep")
        for pos, key in enumerate(cdr_keys):
            _encode_feature([row[pos] for row in cleaned_cdrs], key)

        scores = deduplicate_batch(pair_keys, _score_unique)
        return np.asarray(scores, dtype=np.float32)

    # ------------------------------------------------------------------
    # Public API
    # ------------------------------------------------------------------

    @staticmethod
    def _tcrs_from_dataframe(df, cdr_cols=None):
        default_cols = {
            "cdr1a": "cdr1a",
            "cdr2a": "cdr2a",
            "cdr3a": "cdr3a",
            "cdr1b": "cdr1b",
            "cdr2b": "cdr2b",
            "cdr3b": "cdr3b",
        }
        if cdr_cols is None:
            cdr_cols = default_cols
        else:
            unknown = sorted(set(cdr_cols) - set(default_cols))
            if unknown:
                raise ValueError(
                    "Unknown NetTCR CDR field(s): %s"
                    % ", ".join(unknown))
            cdr_cols = {**default_cols, **cdr_cols}

        missing = [
            column for column in cdr_cols.values()
            if column not in df.columns
        ]
        if missing:
            raise ValueError(
                "NetTCR dataframe missing CDR column(s): %s"
                % ", ".join(sorted(missing)))

        # Read directly by column name so hyphens, spaces, dots, and Python
        # keywords never break pandas itertuples() attribute renaming.
        cdr_items = list(cdr_cols.items())
        col_lists = [df[column].tolist() for _, column in cdr_items]
        tcrs = []
        for row_vals in zip(*col_lists):
            cleaned = {}
            for (cdr, _), value in zip(cdr_items, row_vals):
                if value is None or pd.isna(value):
                    cleaned[cdr] = ""
                else:
                    cleaned[cdr] = str(value).strip().upper()
            tcrs.append(TCR.from_dict(cleaned))
        return tcrs

    def predict_pairs(self, pairs):
        """Score explicit ``(peptide, TCR)`` pairs.

        Parameters
        ----------
        pairs : iterable of (str, TCR)

        Returns
        -------
        list of PeptideResult
            One :class:`PeptideResult` per input pair (in order), each
            holding a single :class:`Prediction`.
        """
        pairs = list(pairs)
        peptides = [
            _clean_feature_seq(pep, "pep", i)
            for i, (pep, _) in enumerate(pairs)
        ]
        tcrs = [tcr for _, tcr in pairs]
        for tcr in tcrs:
            if not isinstance(tcr, TCR):
                raise TypeError(
                    "Expected mhctools.TCR instances, got %r" % type(tcr))
        scores = self._predict_raw(peptides, tcrs)
        name = self._predictor_name()
        version = getattr(self, "predictor_version", NETTCR_REVISION)
        identity = ModelIdentity(
            software_version=version,
            model_name="nettcr_2_2_pan",
        ).identity_fields()
        results = []
        for pep, tcr, score in zip(peptides, tcrs, scores):
            results.append(PeptideResult(preds=(Prediction(
                kind=Kind.pMHC_TCR_binding,
                score=float(score),
                peptide=pep,
                tcr=tcr.identifier,
                predictor_name=name,
                predictor_version=version,
                **identity,
            ),)))
        return results

    def predict(self, peptides, tcrs):
        """Score every ``peptide × TCR`` combination.

        Parameters
        ----------
        peptides : str or list of str
        tcrs : TCR or list of TCR

        Returns
        -------
        list of PeptideResult
            One :class:`PeptideResult` per peptide; each holds one
            :class:`Prediction` per TCR.
        """
        if isinstance(peptides, str):
            peptides = [peptides]
        else:
            peptides = list(peptides)
        if isinstance(tcrs, TCR):
            tcrs = [tcrs]
        tcrs = list(tcrs)

        flat_peptides = []
        flat_tcrs = []
        for pep in peptides:
            for tcr in tcrs:
                flat_peptides.append(pep)
                flat_tcrs.append(tcr)

        flat_results = self.predict_pairs(zip(flat_peptides, flat_tcrs))

        results = []
        idx = 0
        for _ in peptides:
            preds = []
            for _ in tcrs:
                preds.extend(flat_results[idx].preds)
                idx += 1
            results.append(PeptideResult(preds=tuple(preds)))
        return results

    def predict_dataframe(
            self,
            peptides,
            tcrs=None,
            sample_name="",
            peptide_col="peptide",
            cdr_cols=None):
        """Predict flattened to a DataFrame.

        Existing peptide-list calls still use ``predict(peptides, tcrs)``.
        When *peptides* is a DataFrame, each row is treated as one
        ``(peptide, TCR)`` pair and TCRs are built from CDR columns.
        """
        if isinstance(peptides, pd.DataFrame):
            if tcrs is not None:
                raise ValueError(
                    "tcrs must be omitted when peptides is a DataFrame")
            if peptide_col not in peptides.columns:
                raise ValueError(
                    "NetTCR dataframe missing peptide column %r"
                    % peptide_col)
            peptide_list = peptides[peptide_col].tolist()
            row_tcrs = self._tcrs_from_dataframe(peptides, cdr_cols=cdr_cols)
            results = self.predict_pairs(zip(peptide_list, row_tcrs))
        else:
            if tcrs is None:
                raise ValueError(
                    "tcrs is required unless peptides is a DataFrame")
            results = self.predict(peptides, tcrs)
        return peptide_results_dataframe(results, sample_name)
