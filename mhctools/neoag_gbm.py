# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#       http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

"""Smith et al. 2019 (CIR) NeoAg GBM SNV neoantigen immunogenicity predictor.

Pure Python/NumPy implementation of the 7-feature gradient-boosted tree model
from Smith et al., *Cancer Immunology Research* 2019 ("Machine-Learning
Prediction of Tumor Antigen Immunogenicity in the Selection of Therapeutic
Epitopes"), converted to JSON from the Apache-2.0 R ``caret``/``gbm``
artifact ``Final_gbm_model.rds`` (``pirl-unc/neoag``).

Inputs are MHC-I single-nucleotide-variant (SNV) neoantigen peptide pairs
``(mut_peptide, ref_peptide)`` of length 8–11 residues (with optional explicit
1-based ``variant_position``). The model outputs raw Gaussian GBM scores
(higher = more immunogenic). Reference tests compare with R
``predict(Final_model, type="raw")`` within floating-point tolerance.
"""

from __future__ import annotations

from collections.abc import Iterable
from functools import lru_cache
from numbers import Integral
from types import MappingProxyType

import numpy as np

from ._resources import load_json_resource
from .pred import Kind, MeasurementContext, PeptideResult, Prediction
from .unsupported_residue import UnsupportedResidueError
from .wrapper_base import AlleleFreePredictor

MODEL_SHA256 = "d53d192388e313dedb634e8738e1fbd9002b72dc93f16f6f920d1d57217a8f51"
MODEL_VERSION = "smith2019-gbm@" + MODEL_SHA256[:12]

MIN_PEPTIDE_LENGTH = 8
MAX_PEPTIDE_LENGTH = 11

CANONICAL_AMINO_ACIDS = frozenset("ACDEFGHIKLMNPQRSTVWY")

# Amino-acid classes matching EMBOSS pepstats / R Peptides::aaComp v2.4:
#   index 2 ("Small"): A, B, C, D, G, N, P, S, T, V (canonical subset below)
#   index 8 ("Basic"): H, K, R
SMALL_AMINO_ACIDS = frozenset("ACDGNPSTV")
BASIC_AMINO_ACIDS = frozenset("HKR")

NEOAG_GBM_FEATURE_NAMES = (
    "Absolute_position_1_V",
    "Last_position_V",
    "Last_position_Small",
    "Reference_AA_at_mutated_position_Basic",
    "Mutated_position_change_of_Small_feature",
    "Relative_site_1_K",
    "First_three_AA_V",
)

_MEASUREMENT_CONTEXT = MeasurementContext(
    estimate_type="ml_predicted",
    score_semantics="smith2019-gbm-raw-immunogenicity",
    detail=(
        "Smith et al. 2019 (CIR) 7-feature Gaussian GBM on MHC-I SNV "
        "(mut_peptide, ref_peptide, variant_position) pairs; higher score "
        "indicates greater predicted immunogenicity."
    ),
)


@lru_cache(maxsize=1)
def load_neoag_gbm_model():
    """Load and checksum-verify the bundled Smith et al. 2019 GBM ensemble.

    Returns
    -------
    Mapping
        Immutable dictionary containing ``init_f``, ``n_trees``,
        ``feature_names``, and pre-packed NumPy tree arrays.
    """
    data = load_json_resource(
        "neoag_gbm_model.json",
        expected_sha256=MODEL_SHA256,
        error_message="NeoAg GBM bundled model data checksum mismatch",
    )
    trees = tuple(
        (
            np.asarray(tree["split_var"], dtype=np.int64),
            np.asarray(tree["split_code_pred"], dtype=np.float64),
            np.asarray(tree["left_node"], dtype=np.int64),
            np.asarray(tree["right_node"], dtype=np.int64),
            np.asarray(tree["missing_node"], dtype=np.int64),
        )
        for tree in data["trees"]
    )
    return MappingProxyType({
        "init_f": float(data["init_f"]),
        "n_trees": int(data["n_trees"]),
        "interaction_depth": int(data["interaction_depth"]),
        "shrinkage": float(data["shrinkage"]),
        "feature_names": tuple(data["feature_names"]),
        "trees": trees,
    })


def _validate_peptide(peptide, field_name, index=0):
    if not isinstance(peptide, str):
        raise ValueError(
            f"{field_name} must be a string, got {type(peptide).__name__}")
    cleaned = peptide.strip().upper()
    length = len(cleaned)
    if length < MIN_PEPTIDE_LENGTH or length > MAX_PEPTIDE_LENGTH:
        raise ValueError(
            f"NeoAgGBM supports peptides of length "
            f"{MIN_PEPTIDE_LENGTH}-{MAX_PEPTIDE_LENGTH}; "
            f"got {field_name}={peptide!r} (length {length})")
    invalid = set(cleaned) - CANONICAL_AMINO_ACIDS
    if invalid:
        raise UnsupportedResidueError(
            f"{field_name} {cleaned!r} contains non-standard amino acid(s): "
            f"{''.join(sorted(invalid))}",
            peptides=(cleaned,),
            residues=invalid,
            input_indices=(index,),
            field=field_name,
            predictor_name="NeoAgGBM",
        )
    return cleaned


def derive_snv_variant_position(mut_peptide, ref_peptide):
    """Return the 1-based position of the single SNV difference between peptides.

    Parameters
    ----------
    mut_peptide : str
        Mutant peptide sequence (8–11 canonical amino acids).
    ref_peptide : str
        Wildtype reference peptide sequence of equal length.

    Returns
    -------
    int
        1-based index of the single substituted residue.
    """
    mut = _validate_peptide(mut_peptide, "mut_peptide")
    ref = _validate_peptide(ref_peptide, "ref_peptide")
    return substitution_position(mut, ref)


def substitution_position(mut, ref):
    """Locate the one difference between two already validated sequences."""
    if len(mut) != len(ref):
        raise ValueError(
            f"mut_peptide ({mut!r}, length {len(mut)}) and ref_peptide "
            f"({ref!r}, length {len(ref)}) must have the same length")
    diffs = [i + 1 for i, (a, b) in enumerate(zip(mut, ref)) if a != b]
    if len(diffs) != 1:
        raise ValueError(
            f"Expected exactly 1 substituted residue between mut_peptide "
            f"{mut!r} and ref_peptide {ref!r}, found {len(diffs)} "
            f"at 1-based positions {diffs}")
    return diffs[0]


def extract_neoag_gbm_features(mut_peptide, ref_peptide, variant_position=None):
    """Extract the 7 Smith et al. 2019 biochemical features for one SNV pair.

    Parameters
    ----------
    mut_peptide : str
        Mutant MHC-I peptide sequence (length 8–11).
    ref_peptide : str
        Matching wildtype reference peptide sequence of equal length.
    variant_position : int, optional
        1-based position of the mutated residue. If omitted, inferred from the
        single substituted residue via :func:`derive_snv_variant_position`.

    Returns
    -------
    numpy.ndarray
        Float64 array of shape ``(7,)`` ordered as
        :data:`NEOAG_GBM_FEATURE_NAMES`.
    """
    mut = _validate_peptide(mut_peptide, "mut_peptide")
    ref = _validate_peptide(ref_peptide, "ref_peptide")
    length = len(mut)
    pos = substitution_position(mut, ref)
    if variant_position is not None:
        if isinstance(variant_position, bool) or not isinstance(
                variant_position, Integral):
            raise ValueError(
                f"variant_position must be an integer, got {variant_position!r}")
        if variant_position != pos:
            raise ValueError(
                f"variant_position {variant_position} does not match the substitution "
                f"at position {pos} for peptide {mut!r} and reference {ref!r}")

    mut_res = mut[pos - 1]
    ref_res = ref[pos - 1]
    last_res = mut[-1]
    rel_site_1_slice = mut[: length - 7]

    return np.array(
        [
            1.0 if mut[0] == "V" else 0.0,
            1.0 if last_res == "V" else 0.0,
            1.0 if last_res in SMALL_AMINO_ACIDS else 0.0,
            1.0 if ref_res in BASIC_AMINO_ACIDS else 0.0,
            (1.0 if mut_res in SMALL_AMINO_ACIDS else 0.0)
            - (1.0 if ref_res in SMALL_AMINO_ACIDS else 0.0),
            1.0 if "K" in rel_site_1_slice else 0.0,
            1.0 if "V" in mut[:3] else 0.0,
        ],
        dtype=np.float64,
    )


def score_neoag_gbm_matrix(feature_matrix):
    """Evaluate the Smith et al. 2019 150-tree GBM on an ``(N, 7)`` matrix.

    Parameters
    ----------
    feature_matrix : array-like of shape ``(N, 7)``
        Feature matrix ordered as :data:`NEOAG_GBM_FEATURE_NAMES`.

    Returns
    -------
    numpy.ndarray
        Float64 vector of shape ``(N,)`` matching R ``gbm`` predictions.
    """
    matrix = np.asarray(feature_matrix, dtype=np.float64)
    if matrix.ndim != 2 or matrix.shape[1] != len(NEOAG_GBM_FEATURE_NAMES):
        raise ValueError(
            f"feature_matrix must have shape (N, {len(NEOAG_GBM_FEATURE_NAMES)}), "
            f"got {matrix.shape}")
    n_rows = matrix.shape[0]
    if n_rows == 0:
        return np.empty(0, dtype=np.float64)

    model = load_neoag_gbm_model()
    scores = np.full(n_rows, model["init_f"], dtype=np.float64)
    row_indices = np.arange(n_rows)

    for split_var, split_code_pred, left_node, right_node, missing_node in model["trees"]:
        nodes = np.zeros(n_rows, dtype=np.int64)
        while True:
            var_idx = split_var[nodes]
            active = var_idx != -1
            if not np.any(active):
                break
            active_rows = row_indices[active]
            active_nodes = nodes[active]
            values = matrix[active_rows, var_idx[active]]
            thresholds = split_code_pred[active_nodes]
            is_missing = np.isnan(values)
            go_left = values < thresholds
            next_nodes = np.where(
                is_missing,
                missing_node[active_nodes],
                np.where(
                    go_left,
                    left_node[active_nodes],
                    right_node[active_nodes],
                ),
            )
            nodes[active] = next_nodes
        scores += split_code_pred[nodes]

    return scores


def neoag_gbm_score(mut_peptide, ref_peptide, variant_position=None):
    """Compute the Smith et al. 2019 NeoAg GBM immunogenicity score for one SNV.

    Parameters
    ----------
    mut_peptide : str
        Mutant MHC-I peptide sequence (length 8–11).
    ref_peptide : str
        Wildtype reference peptide sequence of equal length.
    variant_position : int, optional
        1-based position of the mutated residue (inferred when omitted).

    Returns
    -------
    float
        Raw Gaussian GBM immunogenicity score (higher = more immunogenic).
    """
    features = extract_neoag_gbm_features(
        mut_peptide, ref_peptide, variant_position=variant_position)
    return float(score_neoag_gbm_matrix(features.reshape(1, -1))[0])


class NeoAgGBM(AlleleFreePredictor):
    """Smith et al. 2019 (CIR) NeoAg GBM SNV neoantigen immunogenicity predictor.

    Pure Python/NumPy implementation with bundled Apache-2.0 GBM tree weights
    (no R dependency). Allele-independent: emits one ``Kind.immunogenicity``
    prediction per ``(mut_peptide, ref_peptide)`` input with empty ``allele``.
    """

    mhc_class = "I"
    prediction_method_name = "neoag_gbm"
    predictor_version = MODEL_VERSION

    def __init__(self):
        from . import __version__
        load_neoag_gbm_model()
        self.software_version = __version__
        self.min_peptide_length = MIN_PEPTIDE_LENGTH
        self.max_peptide_length = MAX_PEPTIDE_LENGTH

    def __str__(self):
        return f"NeoAgGBM({self.predictor_version})"

    def _default_pred_kind(self):
        return Kind.immunogenicity

    @staticmethod
    def _coerce_variant_positions(variant_positions, n_items: int):
        if variant_positions is None:
            return [None] * n_items
        if isinstance(variant_positions, bool):
            raise ValueError(
                f"variant_positions must be an integer or sequence of integers, got {variant_positions!r}")
        if isinstance(variant_positions, Integral):
            return [int(variant_positions)] * n_items
        return list(variant_positions)

    def _coerce_inputs(self, peptides, reference_peptides=None, variant_positions=None):
        if isinstance(peptides, str):
            if reference_peptides is None:
                raise ValueError(
                    "NeoAgGBM requires reference_peptides alongside mutant "
                    "peptides, or (mut_peptide, ref_peptide[, variant_position]) tuples.")
            mut_list = [peptides]
            if isinstance(reference_peptides, str):
                ref_list = [reference_peptides]
            else:
                ref_list = list(reference_peptides)
            pos_list = self._coerce_variant_positions(variant_positions, len(mut_list))
        else:
            items = list(peptides)
            if not items:
                if reference_peptides is not None:
                    ref_items = (
                        [reference_peptides]
                        if isinstance(reference_peptides, str)
                        else list(reference_peptides)
                    )
                    if len(ref_items) != 0:
                        raise ValueError(
                            "reference_peptides length must match peptides length")
                if variant_positions is not None:
                    if isinstance(variant_positions, bool):
                        raise ValueError(
                            f"variant_positions must be an integer or sequence of integers, got {variant_positions!r}")
                    pos_items = (
                        [int(variant_positions)]
                        if isinstance(variant_positions, Integral)
                        else list(variant_positions)
                    )
                    if len(pos_items) != 0:
                        raise ValueError(
                            "variant_positions length must match peptides length")
                return []
            if reference_peptides is None:
                # Expect tuples of (mut_peptide, ref_peptide) or
                # (mut_peptide, ref_peptide, variant_position).
                records = []
                explicit_pos = (
                    self._coerce_variant_positions(variant_positions, len(items))
                    if variant_positions is not None else None)
                if explicit_pos is not None and len(explicit_pos) != len(items):
                    raise ValueError(
                        "variant_positions length must match peptides length")
                for idx, item in enumerate(items):
                    if isinstance(item, str) or not isinstance(item, Iterable):
                        raise ValueError(
                            "NeoAgGBM requires reference_peptides or "
                            "(mut_peptide, ref_peptide[, variant_position]) tuples; "
                            f"got {item!r} at index {idx}")
                    pair = tuple(item)
                    if len(pair) == 2:
                        mut, ref = pair
                        pos = explicit_pos[idx] if explicit_pos is not None else None
                    elif len(pair) == 3:
                        mut, ref, pos = pair
                        if explicit_pos is not None and explicit_pos[idx] is not None:
                            raise ValueError(
                                "Do not pass variant_positions both inside tuples "
                                "and as a separate argument")
                    else:
                        raise ValueError(
                            f"Expected 2- or 3-tuple at index {idx}, got length {len(pair)}")
                    records.append((mut, ref, pos))
                return records
            mut_list = items
            ref_list = (
                [reference_peptides]
                if isinstance(reference_peptides, str)
                else list(reference_peptides)
            )
            pos_list = self._coerce_variant_positions(variant_positions, len(mut_list))

        if len(mut_list) != len(ref_list):
            raise ValueError(
                f"reference_peptides length ({len(ref_list)}) must match "
                f"peptides length ({len(mut_list)})")
        if len(mut_list) != len(pos_list):
            raise ValueError(
                f"variant_positions length ({len(pos_list)}) must match "
                f"peptides length ({len(mut_list)})")
        return list(zip(mut_list, ref_list, pos_list))

    def predict(self, peptides, reference_peptides=None, variant_positions=None):
        """Predict immunogenicity scores for SNV neoantigen peptide pairs.

        Parameters
        ----------
        peptides : str or iterable
            Either mutant peptide sequence(s) paired with ``reference_peptides``,
            or an iterable of ``(mut_peptide, ref_peptide)`` /
            ``(mut_peptide, ref_peptide, variant_position)`` tuples.
        reference_peptides : str or iterable of str, optional
            Wildtype reference peptides corresponding to ``peptides``.
        variant_positions : int or iterable of int or None, optional
            Optional 1-based mutated residue positions. Inferred automatically
            from the single substituted residue when omitted.

        Returns
        -------
        list of PeptideResult
            One allele-free ``Kind.immunogenicity`` prediction per input pair.
        """
        records = self._coerce_inputs(
            peptides,
            reference_peptides=reference_peptides,
            variant_positions=variant_positions,
        )
        if not records:
            return []

        cleaned_muts = []
        features = np.empty(
            (len(records), len(NEOAG_GBM_FEATURE_NAMES)), dtype=np.float64)
        for idx, (mut, ref, pos) in enumerate(records):
            cleaned_mut = _validate_peptide(mut, "mut_peptide", index=idx)
            cleaned_ref = _validate_peptide(ref, "ref_peptide", index=idx)
            cleaned_muts.append(cleaned_mut)
            features[idx] = extract_neoag_gbm_features(
                cleaned_mut, cleaned_ref, variant_position=pos)

        scores = score_neoag_gbm_matrix(features)
        return [
            PeptideResult(preds=(Prediction(
                kind=Kind.immunogenicity,
                score=float(score),
                peptide=mut_peptide,
                predictor_name=self.prediction_method_name,
                predictor_version=self.predictor_version,
                software_version=self.software_version,
                model_name="smith2019-gbm",
                weights_sha256=MODEL_SHA256,
                measurement_context=_MEASUREMENT_CONTEXT,
            ),))
            for mut_peptide, score in zip(cleaned_muts, scores)
        ]
