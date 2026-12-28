# Copyright (c) 2016. Mount Sinai School of Medicine
#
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

"""Combined allele-free MHC-I antigen-processing predictor and calibration.

Combines flank-aware processing models on trimmed mature MHC-I epitopes using
fixed human-proteome reference standardization (batch-invariant across single
peptides and large proteomes):

* ``mode="default"``: ``0.6 * z_ref(mhcflurry_processing) + 0.4 * z_ref(deeptap_precursor)``
  (allele-free; combines MHCflurry's 15-aa-flank neural processing predictor
  with DeepTAP's N-extended TAP precursor score).
* ``mode="mechanistic"``: ``0.5 * z_ref(pepsickle_human_cterm) + 0.5 * z_ref(deeptap_precursor)``
  (zero-MHCflurry mechanistic pathway composite for pairing orthogonally with
  NetMHCpan, MixMHCpred, or BigMHC).

Every returned :class:`~mhctools.PeptideResult` carries both the composite
``Kind.antigen_processing`` prediction (``predictor_name="class1_processing"``)
and all active individual component predictions (e.g. ``mhcflurry_processing``,
``deeptap_cla``, and optional ``pepsickle`` / ``eramer``) aligned on the
trimmed mature epitope.
"""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import replace
from functools import lru_cache
import inspect
import math
from numbers import Real
from typing import Any

from ._resources import load_json_resource
from ._validation import scan_lengths, validate_flank_length
from .base_predictor import (
    DEFAULT_CLASS_I_PEPTIDE_LENGTHS,
    _check_flank_inputs,
    _normalize_sequence_dict,
    _peptide_contexts,
)
from .deeptap import (
    DEFAULT_DEEPTAP_PRECURSOR_OVERHANGS,
    DEEPTAP_MAX_PEPTIDE_LENGTH,
    DeepTAP,
    expand_tap_precursors,
    normalize_precursor_overhangs,
)
from .eramer import DEFAULT_ERAMER_PRECURSOR_OVERHANGS, ERAMER
from .optional_backend import ModelIdentity
from .pred import Kind, PeptideResult, Prediction, aligned_peptide_results, peptide_results_dataframe
from .processing_predictor import ProcessingPredictor
from .wrapper_base import NewModelPredictorMixin

CALIBRATION_RESOURCE_FILENAME = "class1_processing_calibration.json"

CLASS1_PROCESSING_MODES = ("default", "mechanistic")

DEFAULT_CLASS1_PROCESSING_WEIGHTS: dict[str, float] = {
    "mhcflurry_processing": 0.6,
    "deeptap": 0.4,
}

MECHANISTIC_CLASS1_PROCESSING_WEIGHTS: dict[str, float] = {
    "pepsickle": 0.5,
    "deeptap": 0.5,
}

_SUPPORTED_WEIGHT_COMPONENTS = frozenset((
    "mhcflurry_processing",
    "deeptap",
    "pepsickle",
))


@lru_cache(maxsize=1)
def load_processing_calibration() -> dict[str, Any]:
    """Load the bundled human-proteome reference calibration statistics."""
    return load_json_resource(CALIBRATION_RESOURCE_FILENAME)


def standardize_processing_score(
        score: float,
        reference_key: str,
        calibration: Mapping[str, Any] | None = None) -> float:
    """Convert a raw component score into a fixed human-proteome z-score.

    Parameters
    ----------
    score : float
        Raw finite prediction score from one processing component.
    reference_key : str
        Component key in ``class1_processing_calibration.json`` (for example
        ``"mhcflurry_processing_with_flanks"``, ``"deeptap_cla_max_k0_4"``, or
        ``"pepsickle_human_cterm"``).
    calibration : mapping, optional
        Calibration dictionary; defaults to :func:`load_processing_calibration`.

    Returns
    -------
    float
        Standardized score ``(score - mean_ref) / std_ref``.
    """
    cal = load_processing_calibration() if calibration is None else calibration
    components = cal["components"]
    if reference_key not in components:
        raise KeyError(
            "Unknown processing calibration component %r; choose from %s"
            % (reference_key, sorted(components)))
    stats = components[reference_key]
    mean = float(stats["mean"])
    std = float(stats["std"])
    if std <= 0.0:
        raise ValueError(
            "Invalid non-positive reference std for %r: %r"
            % (reference_key, std))
    return (float(score) - mean) / std


def processing_score_from_z(z_score: float) -> float:
    """Map a standardized processing z-score monotonically to ``(0, 1)``."""
    clamped = max(-30.0, min(30.0, float(z_score)))
    return 1.0 / (1.0 + math.exp(-clamped))


def processing_percentile_rank(
        score: float,
        reference_key: str,
        calibration: Mapping[str, Any] | None = None) -> float:
    """Estimate empirical human-proteome percentile rank (lower = better).

    Returns a value in ``[0.0, 100.0]`` where ``1.0`` means the score exceeds
    99% of random human-proteome 8-12mers.
    """
    cal = load_processing_calibration() if calibration is None else calibration
    components = cal["components"]
    if reference_key not in components:
        raise KeyError(
            "Unknown processing calibration component %r; choose from %s"
            % (reference_key, sorted(components)))
    quantiles = components[reference_key].get("quantiles_0_to_100")
    if not quantiles or len(quantiles) != 101:
        z = standardize_processing_score(score, reference_key, cal)
        return 100.0 * 0.5 * math.erfc(z / math.sqrt(2.0))

    val = float(score)
    if val <= quantiles[0]:
        return 100.0
    if val >= quantiles[-1]:
        return 0.0
    # Find upper/lower bracket in monotonic 101-point CDF (indices 0..100).
    lo, hi = 0, 100
    while lo + 1 < hi:
        mid = (lo + hi) // 2
        if quantiles[mid] <= val:
            lo = mid
        else:
            hi = mid
    q_lo, q_hi = float(quantiles[lo]), float(quantiles[hi])
    if q_hi <= q_lo:
        cdf_pct = float(hi)
    else:
        frac = (val - q_lo) / (q_hi - q_lo)
        cdf_pct = lo + frac
    return max(0.0, min(100.0, 100.0 - cdf_pct))


def combine_processing_scores(
        component_scores: Mapping[str, float],
        weights: Mapping[str, float],
        reference_keys: Mapping[str, str],
        calibration: Mapping[str, Any] | None = None) -> tuple[float, float, float]:
    """Combine raw component scores via fixed human-proteome z-score weighting.

    Parameters
    ----------
    component_scores : mapping of str -> float
        Observed component scores for one trimmed peptide.
    weights : mapping of str -> float
        Non-negative component weights.
    reference_keys : mapping of str -> str
        Mapping from component name to its calibration key.
    calibration : mapping, optional
        Calibration dictionary; defaults to :func:`load_processing_calibration`.

    Returns
    -------
    tuple of (score, z_score, percentile_rank)
        ``score`` in ``(0, 1)`` (higher = better processing), combined
        standardized ``z_score``, and estimated ``percentile_rank`` in
        ``[0, 100]`` (lower = better).
    """
    cal = load_processing_calibration() if calibration is None else calibration
    weighted_sum = 0.0
    weight_total = 0.0
    for name, weight in weights.items():
        if weight <= 0.0:
            continue
        raw = component_scores.get(name)
        if raw is None or not math.isfinite(float(raw)):
            continue
        z = standardize_processing_score(float(raw), reference_keys[name], cal)
        weighted_sum += weight * z
        weight_total += weight
    if weight_total <= 0.0:
        raise ValueError("No finite weighted component scores available to combine")
    z_combined = weighted_sum / weight_total
    score = processing_score_from_z(z_combined)
    pct_rank = 100.0 * 0.5 * math.erfc(z_combined / math.sqrt(2.0))
    return score, z_combined, max(0.0, min(100.0, pct_rank))


def normalize_component_weights(
        mode: str,
        weights: Mapping[str, float] | None) -> dict[str, float]:
    """Validate and normalize component weights for :class:`Class1ProcessingPredictor`."""
    if mode not in CLASS1_PROCESSING_MODES:
        raise ValueError(
            "mode must be one of %s, got %r" % (CLASS1_PROCESSING_MODES, mode))
    if weights is None:
        base = (
            DEFAULT_CLASS1_PROCESSING_WEIGHTS
            if mode == "default"
            else MECHANISTIC_CLASS1_PROCESSING_WEIGHTS
        )
        return dict(base)
    if not isinstance(weights, Mapping) or not weights:
        raise ValueError("weights must be a non-empty mapping of component -> float")
    unknown = set(weights) - _SUPPORTED_WEIGHT_COMPONENTS
    if unknown:
        raise ValueError(
            "Unsupported component(s) in weights: %s (choose from %s)"
            % (sorted(unknown), sorted(_SUPPORTED_WEIGHT_COMPONENTS)))
    cleaned: dict[str, float] = {}
    for key, val in weights.items():
        if isinstance(val, bool) or not isinstance(val, Real):
            raise ValueError(
                "Weight for %r must be a finite non-negative number, got %r"
                % (key, val))
        num = float(val)
        if not math.isfinite(num) or num < 0.0:
            raise ValueError(
                "Weight for %r must be a finite non-negative number, got %r"
                % (key, val))
        if num > 0.0:
            cleaned[key] = num
    total = sum(cleaned.values())
    if total <= 0.0:
        raise ValueError("At least one component weight must be strictly positive")
    return {k: v / total for k, v in cleaned.items()}


def _call_component_predictor(
        predictor: Any,
        peptides: list[str],
        n_flanks: list[str] | None,
        c_flanks: list[str] | None) -> list[PeptideResult]:
    """Invoke a component predictor forwarding flanks only when accepted.

    Deduplicates identical ``(peptide, n_flank, c_flank)`` contexts for
    unbound predictors while passing Panel cache views straight through so
    whole-protein window caches keep exact positional alignment.
    """
    sig = inspect.signature(predictor.predict)
    params = sig.parameters
    accepts_var_kw = any(
        p.kind == inspect.Parameter.VAR_KEYWORD for p in params.values())
    send_n = n_flanks is not None and (accepts_var_kw or "n_flanks" in params)
    send_c = c_flanks is not None and (accepts_var_kw or "c_flanks" in params)
    if getattr(predictor, "_is_panel_cache", False) or len(peptides) <= 1:
        kwargs: dict[str, Any] = {}
        if send_n:
            kwargs["n_flanks"] = n_flanks
        if send_c:
            kwargs["c_flanks"] = c_flanks
        return list(predictor.predict(peptides, **kwargs))

    keys = [
        (
            peptides[i],
            n_flanks[i] if send_n and n_flanks is not None else None,
            c_flanks[i] if send_c and c_flanks is not None else None,
        )
        for i in range(len(peptides))
    ]
    unique_keys = list(dict.fromkeys(keys))
    if len(unique_keys) == len(keys):
        kwargs = {}
        if send_n:
            kwargs["n_flanks"] = n_flanks
        if send_c:
            kwargs["c_flanks"] = c_flanks
        return list(predictor.predict(peptides, **kwargs))

    unique_peptides = [key[0] for key in unique_keys]
    kwargs = {}
    if send_n:
        kwargs["n_flanks"] = [key[1] for key in unique_keys]
    if send_c:
        kwargs["c_flanks"] = [key[2] for key in unique_keys]
    unique_results = list(predictor.predict(unique_peptides, **kwargs))
    if len(unique_results) != len(unique_keys):
        raise ValueError(
            "%s.predict returned %d result(s) for %d unique input(s)"
            % (predictor.__class__.__name__, len(unique_results), len(unique_keys)))
    by_key = dict(zip(unique_keys, unique_results, strict=True))
    return [by_key[key] for key in keys]


def _extract_kind_prediction(
        result: PeptideResult,
        kind: str,
        preferred_predictor_name: str | None = None) -> Prediction | None:
    """Select one component prediction of ``kind`` from a :class:`PeptideResult`."""
    matches = [p for p in result.preds if p.kind == kind]
    if not matches:
        return None
    if preferred_predictor_name is not None:
        named = [p for p in matches if p.predictor_name == preferred_predictor_name]
        if named:
            return named[0]
    return matches[0]


class Class1ProcessingPredictor(NewModelPredictorMixin):
    """Combined flank-aware MHC-I antigen-processing predictor.

    Accepts the same ``predict(peptides, n_flanks=None, c_flanks=None)`` and
    ``predict_proteins(sequence_dict, ...)`` API as :class:`~mhctools.MHCflurry`
    and :class:`~mhctools.ProcessingPredictor`. Each returned
    :class:`~mhctools.PeptideResult` is keyed on the **trimmed mature epitope**
    and includes:

    1. The calibrated composite prediction
       ``Prediction(kind=Kind.antigen_processing, predictor_name="class1_processing", ...)``
       with ``score`` in ``(0, 1)`` (higher = better processing) and
       ``percentile_rank`` in ``[0, 100]`` (lower = better).
    2. All active component predictions (e.g. ``mhcflurry_processing``,
       ``deeptap_cla``, and optionally ``pepsickle`` and/or ``eramer``) aligned
       on the same trimmed peptide and flanks.

    Parameters
    ----------
    mode : str
        ``"default"`` (``0.6 * mhcflurry_processing + 0.4 * deeptap``) or
        ``"mechanistic"`` (``0.5 * pepsickle + 0.5 * deeptap``).
    weights : mapping of str -> float, optional
        Custom positive weights over ``{"mhcflurry_processing", "deeptap",
        "pepsickle"}``. Normalized to sum to 1.0.
    mhcflurry_predictor : predictor or str, optional
        Explicit :class:`~mhctools.MHCflurry_Processing` /
        :class:`~mhctools.MHCflurry` instance (or upstream :class:`~mhctools.Panel`
        step name).
    deeptap_predictor : predictor or str, optional
        Explicit :class:`~mhctools.DeepTAP` instance (or Panel step name).
    pepsickle_predictor : predictor or str, optional
        Explicit :class:`~mhctools.Pepsickle` instance (or Panel step name).
    eramer_predictor : predictor or str, optional
        Explicit :class:`~mhctools.ERAMER` instance (or Panel step name).
    include_pepsickle : bool
        Include Pepsickle ``Kind.proteasome_cleavage`` in each result even in
        ``mode="default"`` (always enabled when ``pepsickle`` has positive
        weight or ``pepsickle_predictor`` is provided).
    include_eramer : bool
        Include ERAMER ``Kind.erap_trimming`` in each result as a component
        part (excluded from the allele-free composite score because raw ERAMER
        requires within-allele normalization downstream).
    precursor_overhangs : tuple of int
        N-terminal overhang lengths passed to auto-instantiated ``DeepTAP``
        (default ``(0, 1, 2, 3, 4)``).
    deeptap_aggregation : str
        Precursor aggregation mode for auto-instantiated ``DeepTAP``:
        ``"max"`` (default) or ``"mean"``.
    eramer_overhangs : tuple of int
        N-terminal overhang lengths passed to auto-instantiated ``ERAMER``
        (default ``(3, 4)``).
    eramer_aggregation : str
        Precursor aggregation mode for auto-instantiated ``ERAMER``:
        ``"mean"`` (default) or ``"max"``.
    flank_length : int
        Default flanking residues recorded by :meth:`predict_proteins`
        (default ``15``).
    calibration : mapping, optional
        Optional custom reference calibration mapping overriding the bundled
        human-proteome calibration resource.
    """

    mhc_class = "I"
    mhc_dependence = "none"
    uses_flanking_sequences = True
    default_peptide_lengths = DEFAULT_CLASS_I_PEPTIDE_LENGTHS

    @classmethod
    def class_kind_support(cls):
        return {
            Kind.antigen_processing: {
                "mhc_dependence": "none",
                "mhc_class": "I",
            },
            Kind.tap_transport: {
                "mhc_dependence": "none",
                "mhc_class": "I",
            },
        }

    def __init__(
            self,
            mode: str = "default",
            weights: Mapping[str, float] | None = None,
            mhcflurry_predictor: Any = None,
            deeptap_predictor: Any = None,
            pepsickle_predictor: Any = None,
            eramer_predictor: Any = None,
            include_pepsickle: bool = False,
            include_eramer: bool = False,
            precursor_overhangs: tuple[int, ...] = DEFAULT_DEEPTAP_PRECURSOR_OVERHANGS,
            deeptap_aggregation: str = "max",
            eramer_overhangs: tuple[int, ...] = DEFAULT_ERAMER_PRECURSOR_OVERHANGS,
            eramer_aggregation: str = "mean",
            flank_length: int = 15,
            calibration: Mapping[str, Any] | None = None) -> None:
        self.mode = mode
        self.weights = normalize_component_weights(mode, weights)
        self.mhcflurry_predictor = mhcflurry_predictor
        self.deeptap_predictor = deeptap_predictor
        self.pepsickle_predictor = pepsickle_predictor
        self.eramer_predictor = eramer_predictor
        self.include_pepsickle = bool(include_pepsickle)
        self.include_eramer = bool(include_eramer)
        self.precursor_overhangs = normalize_precursor_overhangs(
            precursor_overhangs, min_overhang=0)
        if deeptap_aggregation not in ("max", "mean"):
            raise ValueError(
                "deeptap_aggregation must be 'max' or 'mean', got %r"
                % (deeptap_aggregation,))
        self.deeptap_aggregation = deeptap_aggregation
        self.eramer_overhangs = normalize_precursor_overhangs(
            eramer_overhangs, min_overhang=1)
        if eramer_aggregation not in ("max", "mean"):
            raise ValueError(
                "eramer_aggregation must be 'max' or 'mean', got %r"
                % (eramer_aggregation,))
        self.eramer_aggregation = eramer_aggregation
        self.flank_length = validate_flank_length(flank_length)
        self._calibration = calibration

        self._resolved_mhcflurry: Any = None
        self._resolved_deeptap: Any = None
        self._resolved_pepsickle: Any = None
        self._resolved_eramer: Any = None

        if "deeptap" in self.weights and self._calibration is None and not isinstance(
                self.deeptap_predictor, str):
            tap_src = getattr(self.deeptap_predictor, "_source", self.deeptap_predictor)
            self._deeptap_reference_key(
                has_n_flanks=True,
                tap_overhangs=getattr(tap_src, "precursor_overhangs", self.precursor_overhangs),
                tap_agg=getattr(tap_src, "aggregation", self.deeptap_aggregation),
            )

    @property
    def uses_mhcflurry(self) -> bool:
        return (
            "mhcflurry_processing" in self.weights
            or self.mhcflurry_predictor is not None
        )

    @property
    def uses_deeptap(self) -> bool:
        return "deeptap" in self.weights or self.deeptap_predictor is not None

    @property
    def uses_pepsickle(self) -> bool:
        return (
            "pepsickle" in self.weights
            or self.include_pepsickle
            or self.pepsickle_predictor is not None
        )

    @property
    def uses_eramer(self) -> bool:
        return self.include_eramer or self.eramer_predictor is not None

    def __str__(self) -> str:
        return "Class1ProcessingPredictor(mode=%r, weights=%r)" % (
            self.mode, self.weights)

    def kind_support(self) -> dict[str, dict[str, str]]:
        support: dict[str, dict[str, str]] = {
            Kind.antigen_processing: {
                "mhc_dependence": "none",
                "mhc_class": "I",
            },
        }
        if self.uses_deeptap:
            support[Kind.tap_transport] = {
                "mhc_dependence": "none",
                "mhc_class": "I",
            }
        if self.uses_pepsickle:
            support[Kind.proteasome_cleavage] = {
                "mhc_dependence": "none",
                "mhc_class": "I",
            }
        if self.uses_eramer:
            support[Kind.erap_trimming] = {
                "mhc_dependence": "none",
                "mhc_class": "I",
            }
        return support

    def protein_input_flank_lengths(self) -> tuple[int, int]:
        """Return upstream/downstream flank lengths required by active components."""
        need_n = 0
        need_c = 0
        if self.uses_mhcflurry:
            mf_obj = self._resolved_mhcflurry or self.mhcflurry_predictor
            mf_src = getattr(mf_obj, "_source", mf_obj)
            mf_resolver = getattr(mf_src, "protein_input_flank_lengths", None)
            if callable(mf_resolver):
                mf_n, mf_c = mf_resolver()
                need_n = max(need_n, int(mf_n))
                need_c = max(need_c, int(mf_c))
            else:
                need_n = max(need_n, 15)
                need_c = max(need_c, 15)
        if self.uses_pepsickle:
            need_n = max(need_n, 15)
            need_c = max(need_c, 15)
        if self.uses_deeptap:
            tap_obj = self._resolved_deeptap or self.deeptap_predictor
            tap_src = getattr(tap_obj, "_source", tap_obj)
            tap_overhangs = getattr(tap_src, "precursor_overhangs", self.precursor_overhangs)
            need_n = max(need_n, max(tap_overhangs))
        if self.uses_eramer:
            er_obj = self._resolved_eramer or self.eramer_predictor
            er_src = getattr(er_obj, "_source", er_obj)
            er_overhangs = getattr(er_src, "precursor_overhangs", self.eramer_overhangs)
            need_n = max(need_n, max(er_overhangs))
        return (need_n, need_c)

    def _get_mhcflurry(self) -> Any:
        if self._resolved_mhcflurry is not None:
            return self._resolved_mhcflurry
        if isinstance(self.mhcflurry_predictor, str):
            raise ValueError(
                "mhcflurry_predictor=%r is a Panel step name; run inside a "
                "Panel or pass a predictor instance directly."
                % (self.mhcflurry_predictor,))
        if self.mhcflurry_predictor is not None:
            self._resolved_mhcflurry = self.mhcflurry_predictor
        else:
            from .mhcflurry import MHCflurry_Processing
            self._resolved_mhcflurry = MHCflurry_Processing(use_flanks=True)
        return self._resolved_mhcflurry

    def _get_deeptap(self) -> Any:
        if self._resolved_deeptap is not None:
            return self._resolved_deeptap
        if isinstance(self.deeptap_predictor, str):
            raise ValueError(
                "deeptap_predictor=%r is a Panel step name; run inside a "
                "Panel or pass a predictor instance directly."
                % (self.deeptap_predictor,))
        if self.deeptap_predictor is not None:
            self._resolved_deeptap = self.deeptap_predictor
        else:
            self._resolved_deeptap = DeepTAP(
                task_type="cla",
                precursor_overhangs=self.precursor_overhangs,
                aggregation=self.deeptap_aggregation,
            )
        return self._resolved_deeptap

    def _get_pepsickle(self) -> Any:
        if self._resolved_pepsickle is not None:
            return self._resolved_pepsickle
        if isinstance(self.pepsickle_predictor, str):
            raise ValueError(
                "pepsickle_predictor=%r is a Panel step name; run inside a "
                "Panel or pass a predictor instance directly."
                % (self.pepsickle_predictor,))
        if self.pepsickle_predictor is not None:
            self._resolved_pepsickle = self.pepsickle_predictor
        else:
            from .pepsickle import Pepsickle
            self._resolved_pepsickle = Pepsickle(
                model_type="epitope",
                human_only=True,
                scoring="cterm",
            )
        return self._resolved_pepsickle

    def _get_eramer(self) -> Any:
        if self._resolved_eramer is not None:
            return self._resolved_eramer
        if isinstance(self.eramer_predictor, str):
            raise ValueError(
                "eramer_predictor=%r is a Panel step name; run inside a "
                "Panel or pass a predictor instance directly."
                % (self.eramer_predictor,))
        if self.eramer_predictor is not None:
            self._resolved_eramer = self.eramer_predictor
        else:
            self._resolved_eramer = ERAMER(
                precursor_overhangs=self.eramer_overhangs,
                aggregation=self.eramer_aggregation,
            )
        return self._resolved_eramer

    def _deeptap_reference_key(
            self,
            *,
            has_n_flanks: bool,
            tap_overhangs: Any,
            tap_agg: str) -> str:
        overhangs = tuple(sorted(set(tap_overhangs)))
        if not has_n_flanks or overhangs == (0,):
            return "deeptap_cla_k0"
        if tap_agg == "mean" and overhangs == (3, 4):
            return "deeptap_cla_mean_k3_4"
        if tap_agg == "max" and overhangs == (0, 1, 2, 3, 4):
            return "deeptap_cla_max_k0_4"
        if self._calibration is not None:
            return "deeptap_cla_max_k0_4"
        raise ValueError(
            "No bundled human-proteome calibration exists for DeepTAP "
            "aggregation=%r with precursor_overhangs=%r. Use "
            "aggregation='max' with (0, 1, 2, 3, 4), aggregation='mean' with "
            "(3, 4), precursor_overhangs=(0,), or supply a custom calibration."
            % (tap_agg, tuple(tap_overhangs)))

    def _reference_keys(self, *, has_n_flanks: bool, has_flanks: bool) -> dict[str, str]:
        mf_key = (
            "mhcflurry_processing_with_flanks"
            if has_flanks else "mhcflurry_processing_without_flanks"
        )
        tap_src = getattr(self._resolved_deeptap, "_source", self._resolved_deeptap)
        tap_overhangs = getattr(tap_src, "precursor_overhangs", self.precursor_overhangs)
        tap_agg = getattr(tap_src, "aggregation", self.deeptap_aggregation)
        keys: dict[str, str] = {
            "mhcflurry_processing": mf_key,
        }
        if "deeptap" in self.weights:
            keys["deeptap"] = self._deeptap_reference_key(
                has_n_flanks=has_n_flanks,
                tap_overhangs=tap_overhangs,
                tap_agg=tap_agg,
            )

        pep_src = getattr(self._resolved_pepsickle, "_source", self._resolved_pepsickle)
        pep_scoring = getattr(pep_src, "scoring", None)
        keys["pepsickle"] = (
            "pepsickle_human_nterm_cterm"
            if getattr(pep_scoring, "__name__", None) == "score_nterm_cterm"
            else "pepsickle_human_cterm"
        )
        return keys

    def predict(
            self,
            peptides: Any,
            n_flanks: Any = None,
            c_flanks: Any = None) -> list[PeptideResult]:
        """Predict combined and per-component class I antigen processing.

        Parameters
        ----------
        peptides : str or iterable of str
            Trimmed mature epitope sequences (8-15mers).
        n_flanks : str or iterable of str, optional
            Upstream N-terminal flanking sequences, one per peptide.
        c_flanks : str or iterable of str, optional
            Downstream C-terminal flanking sequences, one per peptide.

        Returns
        -------
        list of PeptideResult
            One :class:`~mhctools.PeptideResult` per trimmed mature peptide
            containing the composite ``class1_processing`` prediction plus all
            individual component predictions.
        """
        return self.predict_components(peptides, n_flanks, c_flanks)

    def predict_components(self, peptides, n_flanks, c_flanks, *, cleavage=None):
        """Combine aligned component results, preserving native protein cleavage when supplied."""
        raw_peptides, raw_n_flanks, raw_c_flanks = _check_flank_inputs(
            peptides, n_flanks, c_flanks)
        peptide_list = [p.strip().upper() for p in raw_peptides]
        if not peptide_list:
            return []

        n_flank_list = (
            [f.strip().upper() for f in raw_n_flanks]
            if raw_n_flanks is not None else None
        )
        c_flank_list = (
            [f.strip().upper() for f in raw_c_flanks]
            if raw_c_flanks is not None else None
        )
        recorded_n = n_flank_list if n_flank_list is not None else [""] * len(peptide_list)
        recorded_c = c_flank_list if c_flank_list is not None else [""] * len(peptide_list)

        mf_pred = self._get_mhcflurry() if self.uses_mhcflurry else None
        tap_pred = self._get_deeptap() if self.uses_deeptap else None
        pep_pred = self._get_pepsickle() if self.uses_pepsickle else None
        # Without upstream sequence ERAMER would interpret the mature target
        # itself as a precursor for a different, shorter epitope.
        er_pred = self._get_eramer() if self.uses_eramer and any(recorded_n) else None

        mf_results = (
            _call_component_predictor(
                mf_pred, peptide_list, n_flank_list, c_flank_list)
            if mf_pred is not None else None
        )
        tap_results = (
            _call_component_predictor(
                tap_pred, peptide_list, n_flank_list, c_flank_list)
            if tap_pred is not None else None
        )
        pep_results = list(aligned_peptide_results(peptide_list, cleavage)) if cleavage is not None else (
            _call_component_predictor(
                pep_pred, peptide_list, n_flank_list, c_flank_list)
            if pep_pred is not None else None
        )
        er_results = (
            _call_component_predictor(
                er_pred, peptide_list, n_flank_list, c_flank_list)
            if er_pred is not None else None
        )

        emit_mf = not getattr(mf_pred, "_is_panel_cache", False)
        emit_tap = not getattr(tap_pred, "_is_panel_cache", False)
        emit_pep = not getattr(pep_pred, "_is_panel_cache", False)
        emit_er = not getattr(er_pred, "_is_panel_cache", False)

        cal = load_processing_calibration() if self._calibration is None else self._calibration
        # MHCflurry selects its flanked model even at an explicitly supplied
        # empty protein boundary. DeepTAP needs an actual extension per peptide.
        mf_source = getattr(mf_pred, "_source", mf_pred)
        flanked = (n_flank_list is not None or c_flank_list is not None) and getattr(
            mf_source, "use_flanks", True)
        references = {
            extended: self._reference_keys(has_n_flanks=extended, has_flanks=flanked)
            for extended in (False, True)}
        tap_source = getattr(tap_pred, "_source", tap_pred)
        extensions = tuple(k for k in getattr(
            tap_source, "precursor_overhangs", self.precursor_overhangs) if k > 0)
        tap_max_length = getattr(
            tap_source, "max_peptide_length", DEEPTAP_MAX_PEPTIDE_LENGTH)

        from . import __version__ as mhctools_version

        cal_version = str(cal.get("version") or mhctools_version)
        comp_identity = ModelIdentity(
            software_version=mhctools_version,
            model_name=f"class1_processing_{self.mode}",
            weights_version=cal_version,
        ).identity_fields()
        results: list[PeptideResult] = []
        for idx, (pep, nf, cf) in enumerate(zip(peptide_list, recorded_n, recorded_c)):
            component_preds: list[Prediction] = []
            component_scores: dict[str, float] = {}

            if mf_results is not None:
                pred = _extract_kind_prediction(
                    mf_results[idx], Kind.antigen_processing)
                if pred is not None:
                    norm_pred = replace(pred, peptide=pep, n_flank=nf, c_flank=cf)
                    if emit_mf:
                        component_preds.append(norm_pred)
                    if norm_pred.score is not None:
                        component_scores["mhcflurry_processing"] = float(norm_pred.score)

            if tap_results is not None:
                pred = _extract_kind_prediction(
                    tap_results[idx], Kind.tap_transport)
                if pred is not None:
                    norm_pred = replace(pred, peptide=pep, n_flank=nf, c_flank=cf)
                    if emit_tap:
                        component_preds.append(norm_pred)
                    if norm_pred.score is not None:
                        component_scores["deeptap"] = float(norm_pred.score)

            if pep_results is not None:
                pred = _extract_kind_prediction(
                    pep_results[idx], Kind.proteasome_cleavage)
                if pred is not None:
                    norm_pred = replace(pred, peptide=pep, n_flank=nf, c_flank=cf)
                    if emit_pep:
                        component_preds.append(norm_pred)
                    if norm_pred.score is not None:
                        component_scores["pepsickle"] = float(norm_pred.score)

            if er_results is not None:
                pred = _extract_kind_prediction(
                    er_results[idx], Kind.erap_trimming)
                if pred is not None and emit_er:
                    norm_pred = replace(pred, peptide=pep, n_flank=nf, c_flank=cf)
                    component_preds.append(norm_pred)
            elif self.uses_eramer and not getattr(self.eramer_predictor, "_is_panel_cache", False):
                component_preds.append(Prediction(
                    kind=Kind.erap_trimming,
                    score=None,
                    peptide=pep,
                    n_flank=nf,
                    c_flank=cf,
                    predictor_name="eramer",
                ))

            all_preds: list[Prediction] = []
            has_weighted = any(
                name in component_scores for name in self.weights)
            if has_weighted:
                extended = bool(
                    nf and expand_tap_precursors(
                        pep, nf, extensions, max_peptide_length=tap_max_length))
                comp_score, _z_val, comp_pct = combine_processing_scores(
                    component_scores, self.weights, references[extended], cal)
                all_preds.append(Prediction(
                    kind=Kind.antigen_processing,
                    score=comp_score,
                    percentile_rank=comp_pct,
                    peptide=pep,
                    allele="",
                    n_flank=nf,
                    c_flank=cf,
                    predictor_name="class1_processing",
                    predictor_version=cal_version,
                    **comp_identity,
                ))
            else:
                all_preds.append(Prediction(
                    kind=Kind.antigen_processing,
                    score=None,
                    percentile_rank=None,
                    peptide=pep,
                    allele="",
                    n_flank=nf,
                    c_flank=cf,
                    predictor_name="class1_processing",
                    predictor_version=cal_version,
                    **comp_identity,
                ))
            all_preds.extend(component_preds)
            results.append(PeptideResult(preds=tuple(all_preds)))
        return results

    def predict_with_flanks(self, peptides, n_flanks, c_flanks):
        """Score mature epitopes with aligned upstream and downstream sequences."""
        return self.predict(peptides, n_flanks=n_flanks, c_flanks=c_flanks)

    def predict_proteins(
            self,
            sequence_dict: Any,
            peptide_lengths: Any = None,
            flank_length: int | None = None) -> dict[str, list[PeptideResult]]:
        """Predict combined and per-component processing across protein sequences."""
        sequence_dict = _normalize_sequence_dict(sequence_dict)
        lengths = scan_lengths(
            self.default_peptide_lengths if peptide_lengths is None else peptide_lengths)
        record_flank = (
            self.flank_length
            if flank_length is None else validate_flank_length(flank_length)
        )
        need_n, need_c = self.protein_input_flank_lengths()
        n_flank_len = max(record_flank, need_n)
        c_flank_len = max(record_flank, need_c)
        contexts = _peptide_contexts(
            sequence_dict,
            lengths,
            n_flank_length=n_flank_len,
            c_flank_length=c_flank_len,
        )
        if not contexts:
            return {name: [] for name in sequence_dict}

        cleavage = None
        if self.uses_pepsickle:
            scanner = self._get_pepsickle()
            if isinstance(scanner, ProcessingPredictor):
                cleavage = scanner.predict_protein_windows(sequence_dict, (
                    (ctx.source_sequence_name, ctx.offset, len(ctx.peptide)) for ctx in contexts))
        batch_results = self.predict_components(
            [ctx.peptide for ctx in contexts],
            cleavage=cleavage,
            n_flanks=[ctx.n_flank for ctx in contexts],
            c_flanks=[ctx.c_flank for ctx in contexts],
        )
        by_source: dict[str, list[PeptideResult]] = {
            name: [] for name in sequence_dict}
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
        return by_source

    def predict_proteins_dataframe(
            self,
            sequence_dict: Any,
            peptide_lengths: Any = None,
            flank_length: int | None = None,
            sample_name: str = ""):
        """``predict_proteins()`` flattened to a DataFrame."""
        results = self.predict_proteins(
            sequence_dict,
            peptide_lengths=peptide_lengths,
            flank_length=flank_length,
        )
        return peptide_results_dataframe(results, sample_name)


# Both names denote the same panel-compatible predictor introduced in 4.40.
Class1Processing = Class1ProcessingPredictor
