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

"""Wrapper for DeepImmuno — a CNN predictor of class-I CD8 immunogenicity.

DeepImmuno scores whether a presented class-I peptide is immunogenic (elicits a
CD8+ T-cell response), from the peptide sequence and its HLA-A/B/C allele. It
joins the other immunogenicity predictors mhctools wraps (Calis, PRIME,
BigMHC_IM), emitting ``Kind.immunogenicity`` per (peptide, allele).

DeepImmuno ships its trained CNN weights in-repo (MIT-licensed, fetched with
``mhctools fetch deepimmuno`` or set by ``DEEPIMMUNO_HOME``). By default,
mhctools reads the upstream TensorFlow checkpoint directly and runs the
6-layer CNN **in-process in pure NumPy**, requiring no TensorFlow or Keras-2
sidecar environment. Passing ``deepimmuno_python`` explicitly still runs the
upstream ``deepimmuno-cnn.py`` subprocess for legacy compatibility or
numerical cross-checking.

Upstream: https://github.com/frankligy/DeepImmuno
Cite: Li et al., Briefings in Bioinformatics 2021 — "DeepImmuno: deep
learning-empowered prediction and generation of immunogenic peptides for T-cell
immunity".

Like every current CD8 immunogenicity predictor, DeepImmuno ranks better than
it generalizes to novel neoepitopes (independent benchmarks put the field near
AUC 0.5-0.65) — a prioritization aid, not ground truth.
"""

from functools import lru_cache
from os.path import exists, join
from pathlib import Path
from tempfile import mkdtemp

import numpy as np
import pandas as pd

from ._tf_checkpoint import load_tf_checkpoint
from ._validation import split_allele_inputs, validate_timeout
from .artifacts import resolve_artifact_path
from .allele_formats import deepimmuno_allele_name, format_allele
from .allele_normalization import AlleleParseError, normalize_allele_name
from .cleanup_context import CleanupFiles
from .optional_backend import ModelIdentity
from .pred import Kind, PeptideResult, Prediction
from .process_helpers import (
    legacy_keras_environment, legacy_keras_runtime_available, resolve_sidecar_python, run_command,
)
from .unsupported_allele import UnsupportedAllele
from .unsupported_residue import UnsupportedResidueError
from .wrapper_base import NewModelPredictorMixin

# DeepImmuno's peptide encoder only handles 9- and 10-mers: a 9mer is padded to
# 10 with a gap inserted after position 5, and any other length leaves the
# encoding undefined. So 9 and 10 are the only lengths it can score.
DEEPIMMUNO_REVISION = "df42ac5b6bddfe531268335e2dcb496559cd488b"
DEEPIMMUNO_PEPTIDE_LENGTHS = (9, 10)

# Amino acid order matching upstream data/after_pca.txt rows.
_AMINO_ALPHABET = "ARNDCQEGHILKMFPSTWYV-"
_AMINO_INDEX = {aa: idx for idx, aa in enumerate(_AMINO_ALPHABET)}
_PSEUDOSEQUENCE_LENGTH = 46
_BN_EPSILON = np.float32(1e-3)

# Expected checkpoint tensors and shapes for upstream seperateCNN()
# (models/cnn_model_331_3_7). Layer numbers follow Keras's topological BFS
# order over the dual-branch model:
#   lw-0: MHC Conv2D #1 (15, 12, 1, 16)
#   lw-1: Peptide Conv2D #1 (2, 12, 1, 16)
#   lw-2: MHC BatchNorm #1 (16,)
#   lw-3: Peptide BatchNorm #1 (16,)
#   lw-4: Peptide Conv2D #2 (2, 1, 16, 32)
#   lw-5: MHC Conv2D #2 (9, 1, 16, 32)
#   lw-6: Peptide BatchNorm #2 (32,)
#   lw-7: MHC BatchNorm #2 (32,)
#   lw-8: Dense #1 (256, 128)
#   lw-9: Dense #2 (128, 1)
_REQUIRED_TENSOR_SHAPES = {
    "layer_with_weights-0/kernel/.ATTRIBUTES/VARIABLE_VALUE": (15, 12, 1, 16),
    "layer_with_weights-0/bias/.ATTRIBUTES/VARIABLE_VALUE": (16,),
    "layer_with_weights-1/kernel/.ATTRIBUTES/VARIABLE_VALUE": (2, 12, 1, 16),
    "layer_with_weights-1/bias/.ATTRIBUTES/VARIABLE_VALUE": (16,),
    "layer_with_weights-2/gamma/.ATTRIBUTES/VARIABLE_VALUE": (16,),
    "layer_with_weights-2/beta/.ATTRIBUTES/VARIABLE_VALUE": (16,),
    "layer_with_weights-2/moving_mean/.ATTRIBUTES/VARIABLE_VALUE": (16,),
    "layer_with_weights-2/moving_variance/.ATTRIBUTES/VARIABLE_VALUE": (16,),
    "layer_with_weights-3/gamma/.ATTRIBUTES/VARIABLE_VALUE": (16,),
    "layer_with_weights-3/beta/.ATTRIBUTES/VARIABLE_VALUE": (16,),
    "layer_with_weights-3/moving_mean/.ATTRIBUTES/VARIABLE_VALUE": (16,),
    "layer_with_weights-3/moving_variance/.ATTRIBUTES/VARIABLE_VALUE": (16,),
    "layer_with_weights-4/kernel/.ATTRIBUTES/VARIABLE_VALUE": (2, 1, 16, 32),
    "layer_with_weights-4/bias/.ATTRIBUTES/VARIABLE_VALUE": (32,),
    "layer_with_weights-5/kernel/.ATTRIBUTES/VARIABLE_VALUE": (9, 1, 16, 32),
    "layer_with_weights-5/bias/.ATTRIBUTES/VARIABLE_VALUE": (32,),
    "layer_with_weights-6/gamma/.ATTRIBUTES/VARIABLE_VALUE": (32,),
    "layer_with_weights-6/beta/.ATTRIBUTES/VARIABLE_VALUE": (32,),
    "layer_with_weights-6/moving_mean/.ATTRIBUTES/VARIABLE_VALUE": (32,),
    "layer_with_weights-6/moving_variance/.ATTRIBUTES/VARIABLE_VALUE": (32,),
    "layer_with_weights-7/gamma/.ATTRIBUTES/VARIABLE_VALUE": (32,),
    "layer_with_weights-7/beta/.ATTRIBUTES/VARIABLE_VALUE": (32,),
    "layer_with_weights-7/moving_mean/.ATTRIBUTES/VARIABLE_VALUE": (32,),
    "layer_with_weights-7/moving_variance/.ATTRIBUTES/VARIABLE_VALUE": (32,),
    "layer_with_weights-8/kernel/.ATTRIBUTES/VARIABLE_VALUE": (256, 128),
    "layer_with_weights-8/bias/.ATTRIBUTES/VARIABLE_VALUE": (128,),
    "layer_with_weights-9/kernel/.ATTRIBUTES/VARIABLE_VALUE": (128, 1),
    "layer_with_weights-9/bias/.ATTRIBUTES/VARIABLE_VALUE": (1,),
}


def _deepimmuno_allele(allele):
    """Format an allele the way DeepImmuno keys its paratope table (HLA-A*0201).

    mhctools canonicalizes to ``HLA-A*02:01``; DeepImmuno's keys drop the colon.
    DeepImmuno itself snaps an unknown allele to the nearest one it knows
    (``rescue_unknown_hla``), so only the punctuation has to match.
    """
    return format_allele(allele, deepimmuno_allele_name)


def deepimmuno_runtime_available(deepimmuno_python=None, timeout=120):
    """Whether DeepImmuno inference can run.

    Native pure-NumPy inference is built into mhctools and always available
    when ``deepimmuno_python`` is omitted. Passing an explicit
    ``deepimmuno_python`` interpreter probes that interpreter for the legacy
    TensorFlow / Keras 2 runtime instead.
    """
    if deepimmuno_python is None:
        return True
    return legacy_keras_runtime_available(
        resolve_sidecar_python(deepimmuno_python, "DEEPIMMUNO_PYTHON"),
        timeout=timeout)


def _conv2d_valid(x: np.ndarray, kernel: np.ndarray, bias: np.ndarray) -> np.ndarray:
    """NHWC valid 2D convolution matching Keras Conv2D with stride (1, 1)."""
    batch_size, height, width, _ = x.shape
    kh, kw, _, out_channels = kernel.shape
    out_h = height - kh + 1
    out_w = width - kw + 1
    # sliding_window_view produces (N, out_h, out_w, C_in, kh, kw).
    windows = np.lib.stride_tricks.sliding_window_view(x, (kh, kw), axis=(1, 2))
    patches = np.ascontiguousarray(
        windows.transpose(0, 1, 2, 4, 5, 3)).reshape(
            batch_size * out_h * out_w, -1)
    k_mat = kernel.reshape(-1, out_channels)
    out = (patches @ k_mat).reshape(batch_size, out_h, out_w, out_channels)
    return (out + bias).astype(np.float32, copy=False)


def _batch_norm_relu(
        x: np.ndarray,
        gamma: np.ndarray,
        beta: np.ndarray,
        mean: np.ndarray,
        variance: np.ndarray) -> np.ndarray:
    """Inference-mode Keras BatchNormalization (epsilon=1e-3) followed by ReLU."""
    scale = gamma / np.sqrt(variance + _BN_EPSILON)
    return np.maximum((x - mean) * scale + beta, np.float32(0.0))


def _maxpool2x1(x: np.ndarray) -> np.ndarray:
    """NHWC MaxPool2D with pool_size=(2, 1) and strides=(2, 1)."""
    batch_size, height, width, channels = x.shape
    return x.reshape(batch_size, height // 2, 2, width, channels).max(axis=2)


def _build_allele_inventory(hla_keys):
    inventory: dict[str, dict[str, list[str]]] = {"A": {}, "B": {}, "C": {}}
    for hla in hla_keys:
        locus = hla[4]
        first2 = hla[6:8]
        last2 = hla[8:]
        inventory[locus].setdefault(first2, []).append(last2)
    return inventory


def _rescue_unknown_hla(hla: str, inventory: dict[str, dict[str, list[str]]]) -> str:
    """Reproduce upstream ``rescue_unknown_hla`` nearest-number allele snapping."""
    if not (len(hla) >= 10 and hla.startswith("HLA-") and hla[5] == "*"):
        raise UnsupportedAllele(
            "DeepImmuno supports classical human HLA-A/B/C alleles only, got %r" % (hla,))
    locus = hla[4]
    big_category = inventory.get(locus)
    if not big_category:
        raise UnsupportedAllele(
            "DeepImmuno supports classical human HLA-A/B/C alleles only, got %r" % (hla,))
    digits = hla[6:]
    if len(digits) < 4 or not digits.isdigit():
        raise UnsupportedAllele(
            "DeepImmuno requires 2-field HLA-A/B/C alleles, got %r" % (hla,))
    first2 = digits[:2]
    last2 = digits[2:4]
    small_category = big_category.get(first2)
    if small_category is not None:
        optimal = min(small_category, key=lambda item: abs(int(last2) - int(item)))
        return "HLA-%s*%s%s" % (locus, first2, optimal)
    groups = list(big_category.keys())
    optimal_group = min(groups, key=lambda item: abs(int(first2) - int(item)))
    return "HLA-%s*%s%s" % (locus, optimal_group, big_category[optimal_group][0])


class _DeepImmunoNativeModel:
    """Pure-NumPy executor for upstream DeepImmuno-CNN (``seperateCNN``)."""

    def __init__(self, after_pca: np.ndarray, hla_pseudo: dict[str, str], weights: dict[str, np.ndarray]):
        if after_pca.shape != (len(_AMINO_ALPHABET), 12):
            raise ValueError(
                "Expected DeepImmuno after_pca.txt shape (%d, 12), got %s"
                % (len(_AMINO_ALPHABET), after_pca.shape))
        self.after_pca = np.asarray(after_pca, dtype=np.float32)
        self.hla_pseudo = dict(hla_pseudo)
        self.allele_inventory = _build_allele_inventory(self.hla_pseudo.keys())

        for key, expected_shape in _REQUIRED_TENSOR_SHAPES.items():
            if key not in weights:
                raise ValueError(
                    "DeepImmuno checkpoint is missing required tensor %r" % key)
            if weights[key].shape != expected_shape:
                raise ValueError(
                    "DeepImmuno tensor %r has shape %s, expected %s"
                    % (key, weights[key].shape, expected_shape))
        self.weights = {
            key: np.asarray(weights[key], dtype=np.float32)
            for key in _REQUIRED_TENSOR_SHAPES
        }

    def _layer(self, index: int, param: str) -> np.ndarray:
        return self.weights[
            "layer_with_weights-%d/%s/.ATTRIBUTES/VARIABLE_VALUE" % (index, param)]

    def _encode_sequence(self, sequence: str, *, original_peptide: str | None = None, input_index: int | None = None) -> np.ndarray:
        indices = []
        bad = set()
        for ch in sequence.upper():
            mapped = "-" if ch == "X" else ch
            idx = _AMINO_INDEX.get(mapped)
            if idx is None:
                bad.add(ch)
            else:
                indices.append(idx)
        if bad:
            reported = original_peptide if original_peptide is not None else sequence
            raise UnsupportedResidueError(
                "DeepImmuno does not support residue(s) %s in sequence %r"
                % ("".join(sorted(bad)), reported),
                peptides=(reported,),
                residues=bad,
                input_indices=() if input_index is None else (input_index,),
                field="peptide" if original_peptide is not None else "sequence",
                predictor_name="DeepImmuno",
            )
        return self.after_pca[indices]

    def encode_peptide(self, peptide: str, *, input_index: int | None = None) -> np.ndarray:
        if len(peptide) == 9:
            padded = peptide[:5] + "-" + peptide[5:]
        elif len(peptide) == 10:
            padded = peptide
        else:
            raise ValueError(
                "DeepImmuno only scores 9- and 10-mers; got %r (length %d)"
                % (peptide, len(peptide)))
        return self._encode_sequence(
            padded, original_peptide=peptide, input_index=input_index)[:, :, np.newaxis]

    def resolve_hla_pseudosequence(self, hla_key: str) -> str:
        seq = self.hla_pseudo.get(hla_key)
        if seq is None:
            rescued = _rescue_unknown_hla(hla_key, self.allele_inventory)
            seq = self.hla_pseudo[rescued]
        return seq

    def encode_hla(self, hla_key: str) -> np.ndarray:
        seq = self.resolve_hla_pseudosequence(hla_key)
        if len(seq) != _PSEUDOSEQUENCE_LENGTH:
            raise ValueError(
                "DeepImmuno pseudosequence for %r has length %d, expected %d"
                % (hla_key, len(seq), _PSEUDOSEQUENCE_LENGTH))
        return self._encode_sequence(seq)[:, :, np.newaxis]

    def _peptide_features(self, peptide_batch: np.ndarray) -> np.ndarray:
        x = _conv2d_valid(peptide_batch, self._layer(1, "kernel"), self._layer(1, "bias"))
        x = _batch_norm_relu(
            x,
            self._layer(3, "gamma"),
            self._layer(3, "beta"),
            self._layer(3, "moving_mean"),
            self._layer(3, "moving_variance"),
        )
        x = _conv2d_valid(x, self._layer(4, "kernel"), self._layer(4, "bias"))
        x = _batch_norm_relu(
            x,
            self._layer(6, "gamma"),
            self._layer(6, "beta"),
            self._layer(6, "moving_mean"),
            self._layer(6, "moving_variance"),
        )
        x = _maxpool2x1(x)
        return x.reshape(peptide_batch.shape[0], -1)

    def _mhc_features(self, hla_batch: np.ndarray) -> np.ndarray:
        y = _conv2d_valid(hla_batch, self._layer(0, "kernel"), self._layer(0, "bias"))
        y = _batch_norm_relu(
            y,
            self._layer(2, "gamma"),
            self._layer(2, "beta"),
            self._layer(2, "moving_mean"),
            self._layer(2, "moving_variance"),
        )
        y = _maxpool2x1(y)
        y = _conv2d_valid(y, self._layer(5, "kernel"), self._layer(5, "bias"))
        y = _batch_norm_relu(
            y,
            self._layer(7, "gamma"),
            self._layer(7, "beta"),
            self._layer(7, "moving_mean"),
            self._layer(7, "moving_variance"),
        )
        y = _maxpool2x1(y)
        return y.reshape(hla_batch.shape[0], -1)

    def predict_grid(self, peptides: list[str], hla_keys: list[str]) -> list[float]:
        """Score every ``(peptide, allele)`` pair in nested peptide-major order."""
        if not peptides or not hla_keys:
            return []
        unique_peps = list(dict.fromkeys(peptides))
        unique_hlas = list(dict.fromkeys(hla_keys))
        pep_index = {p: i for i, p in enumerate(unique_peps)}
        hla_index = {h: i for i, h in enumerate(unique_hlas)}

        pep_batch = np.stack([self.encode_peptide(p) for p in unique_peps], axis=0)
        hla_batch = np.stack([self.encode_hla(h) for h in unique_hlas], axis=0)

        # Evaluate each CNN branch and its slice of Dense #1 once per unique
        # peptide/allele, then fuse by broadcasting (P, 1, 128) + (1, A, 128).
        pep_feat = self._peptide_features(pep_batch)  # (U_p, 128)
        hla_feat = self._mhc_features(hla_batch)      # (U_a, 128)

        w8 = self._layer(8, "kernel")  # (256, 128)
        b8 = self._layer(8, "bias")    # (128,)
        pep_proj = pep_feat @ w8[:128, :] + b8        # (U_p, 128)
        hla_proj = hla_feat @ w8[128:, :]             # (U_a, 128)

        pre_act = pep_proj[:, np.newaxis, :] + hla_proj[np.newaxis, :, :]
        hidden = np.maximum(pre_act, np.float32(0.0))
        logits = (hidden @ self._layer(9, "kernel") + self._layer(9, "bias")).reshape(
            len(unique_peps), len(unique_hlas))
        probs = 1.0 / (1.0 + np.exp(-logits.astype(np.float64)))

        return [
            float(probs[pep_index[p], hla_index[h]])
            for p in peptides
            for h in hla_keys
        ]


@lru_cache(maxsize=8)
def _load_native_model(deepimmuno_home: str) -> _DeepImmunoNativeModel:
    root = Path(deepimmuno_home)
    pca_path = root / "data" / "after_pca.txt"
    hla_path = root / "data" / "hla2paratopeTable_aligned.txt"
    ckpt_dir = root / "models" / "cnn_model_331_3_7"
    if not pca_path.is_file():
        raise FileNotFoundError(
            "DeepImmuno AAIndex PCA table not found: %s" % pca_path)
    if not hla_path.is_file():
        raise FileNotFoundError(
            "DeepImmuno HLA pseudosequence table not found: %s" % hla_path)
    after_pca = np.loadtxt(pca_path, dtype=np.float32)
    hla_df = pd.read_csv(hla_path, sep="\t")
    if "HLA" not in hla_df.columns or "pseudo" not in hla_df.columns:
        raise ValueError(
            "DeepImmuno HLA table %s missing required 'HLA'/'pseudo' columns"
            % hla_path)
    hla_pseudo = {
        str(row_hla).strip(): str(row_pseudo).strip()
        for row_hla, row_pseudo in zip(hla_df["HLA"], hla_df["pseudo"])
    }
    weights = load_tf_checkpoint(ckpt_dir, keys=_REQUIRED_TENSOR_SHAPES.keys())
    return _DeepImmunoNativeModel(after_pca, hla_pseudo, weights)


class DeepImmuno(NewModelPredictorMixin):
    """Wrapper for the DeepImmuno-CNN immunogenicity predictor.

    Parameters
    ----------
    alleles : list of str
        Class-I HLA-A/B/C alleles (e.g. ``["HLA-A*02:01", "HLA-B*07:02"]``).
        DeepImmuno supports a fixed set of ~62 alleles and snaps anything else
        to the nearest one it knows.
    deepimmuno_home : str, optional
        Path to a DeepImmuno checkout. Resolved from the argument, then
        ``$DEEPIMMUNO_HOME``, then ``~/DeepImmuno`` / fetched artifact cache.
    deepimmuno_python : str, optional
        Optional legacy TensorFlow / Keras-2 Python interpreter. When omitted
        (the default), inference runs natively in-process in pure NumPy with no
        TensorFlow dependency. When explicitly supplied, ``predict()`` shells
        out to upstream ``deepimmuno-cnn.py`` in that interpreter.
    """

    mhc_class = "I"
    mhc_dependence = "single_allele"
    uses_flanking_sequences = False
    default_peptide_lengths = DEEPIMMUNO_PEPTIDE_LENGTHS
    predictor_version = DEEPIMMUNO_REVISION

    @classmethod
    def class_kind_support(cls):
        return {
            Kind.immunogenicity: {
                "mhc_dependence": "single_allele",
                "mhc_class": "I",
            },
        }

    @classmethod
    def fetch(cls, version=None, data_dir=None):
        """Fetch the pinned DeepImmuno code and weights."""
        from .artifacts import fetch
        return fetch("deepimmuno", version=version, data_dir=data_dir)

    def __init__(self, alleles, deepimmuno_home=None, deepimmuno_python=None, timeout=None):
        alleles = split_allele_inputs(alleles)
        if not alleles:
            raise ValueError("DeepImmuno requires at least one allele")
        normalized = []
        for a in alleles:
            canonical = normalize_allele_name(a)
            try:
                _deepimmuno_allele(canonical)
            except AlleleParseError as exc:
                raise UnsupportedAllele(str(exc)) from exc
            normalized.append(canonical)
        self.alleles = list(dict.fromkeys(normalized))
        self.deepimmuno_home = str(resolve_artifact_path("deepimmuno", deepimmuno_home))
        self.deepimmuno_python = (
            resolve_sidecar_python(deepimmuno_python, "DEEPIMMUNO_PYTHON")
            if deepimmuno_python is not None
            else None
        )
        self.timeout = validate_timeout(timeout, allow_none=True)
        self.model_identity = ModelIdentity(
            software_version=DEEPIMMUNO_REVISION,
            model_name="deepimmuno",
        )

    def __str__(self):
        return "DeepImmuno(alleles=%s, deepimmuno_home=%r)" % (
            self.alleles, self.deepimmuno_home)

    def _default_pred_kind(self):
        return Kind.immunogenicity

    def kind_support(self):
        return {
            Kind.immunogenicity: {
                "mhc_dependence": "single_allele",
                "mhc_class": "I",
            },
        }

    def _check_peptides(self, peptides):
        valid_chars = set(_AMINO_ALPHABET) | {"X"}
        for index, peptide in enumerate(peptides):
            if len(peptide) not in DEEPIMMUNO_PEPTIDE_LENGTHS:
                raise ValueError(
                    "DeepImmuno only scores 9- and 10-mers; got %r (length %d)"
                    % (peptide, len(peptide)))
            invalid = set(peptide) - valid_chars
            if invalid:
                raise UnsupportedResidueError(
                    "DeepImmuno does not support residue(s) %s in sequence %r"
                    % ("".join(sorted(invalid)), peptide),
                    peptides=(peptide,),
                    residues=invalid,
                    input_indices=(index,),
                    field="peptide",
                    predictor_name="DeepImmuno",
                )

    def _predict_subprocess(self, peptide_list, hla_keys):
        rows = [
            (peptide, hla_key)
            for peptide in peptide_list
            for hla_key in hla_keys
        ]
        temp_dir = mkdtemp(prefix="mhctools", suffix="deepimmuno")
        input_file_path = join(temp_dir, "deepimmuno_input.csv")
        # deepimmuno-cnn.py writes a fixed basename into --outdir.
        output_file_path = join(temp_dir, "deepimmuno-cnn-result.txt")
        # DeepImmuno reads a header-less CSV of peptide,HLA.
        pd.DataFrame(rows).to_csv(input_file_path, index=False, header=False)

        args = [
            self.deepimmuno_python,
            join(self.deepimmuno_home, "deepimmuno-cnn.py"),
            "--mode", "multiple",
            "--intdir", input_file_path,
            "--outdir", temp_dir,
        ]

        with CleanupFiles(
                filenames=[input_file_path, output_file_path],
                directories=[temp_dir]):
            # DeepImmuno hardcodes ./data and ./models, so run in its own dir.
            run_command(
                args,
                suppress_stderr=False,
                cwd=self.deepimmuno_home,
                env=legacy_keras_environment(),
                timeout=self.timeout)
            if not exists(output_file_path):
                raise ValueError(
                    "DeepImmuno produced no output file %r" % output_file_path)
            scores = parse_deepimmuno_results(output_file_path)

        if len(scores) != len(rows):
            raise ValueError(
                "DeepImmuno returned %d rows for %d (peptide, allele) pairs"
                % (len(scores), len(rows)))
        return scores

    def predict(self, peptides, n_flanks=None, c_flanks=None):
        """Predict immunogenicity for a list of peptides.

        Flanks are accepted for a uniform API but ignored (DeepImmuno does not
        use flanking context).

        Returns
        -------
        list of PeptideResult
            One entry per input peptide; each holds one ``Kind.immunogenicity``
            prediction per allele (``score`` in 0-1, higher = more immunogenic).
        """
        peptide_list = self._normalize_peptides(peptides)
        self._check_peptides(peptide_list)
        if not peptide_list:
            return []

        hla_keys = [_deepimmuno_allele(allele) for allele in self.alleles]
        if self.deepimmuno_python is not None:
            scores = self._predict_subprocess(peptide_list, hla_keys)
        else:
            model = _load_native_model(self.deepimmuno_home)
            scores = model.predict_grid(peptide_list, hla_keys)

        identity = self.model_identity.identity_fields()
        # Consume scores in the same nested (peptide, allele) order.
        idx = 0
        results = []
        for peptide in peptide_list:
            preds = []
            for allele in self.alleles:
                preds.append(Prediction(
                    kind=Kind.immunogenicity,
                    score=scores[idx],
                    peptide=peptide,
                    allele=allele,
                    predictor_name="deepimmuno",
                    predictor_version=self.predictor_version,
                    **identity))
                idx += 1
            results.append(PeptideResult(preds=tuple(preds)))
        return results


def parse_deepimmuno_results(filename):
    """Parse a DeepImmuno result file into an ordered list of float scores.

    ``deepimmuno-cnn.py`` writes a tab-separated file with columns
    ``peptide``, ``HLA``, ``immunogenicity`` (0-1, higher = more immunogenic),
    one row per input pair in input order.

    Returns
    -------
    list of float
        Immunogenicity scores, in file order.
    """
    df = pd.read_csv(filename, sep="\t")
    if "immunogenicity" not in df.columns:
        raise ValueError(
            "DeepImmuno output missing 'immunogenicity' column; got %s"
            % list(df.columns))
    return [float(v) for v in df["immunogenicity"]]
