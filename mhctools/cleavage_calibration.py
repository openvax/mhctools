"""Assay-matched bond-level cleavage fraction calibration and applicability checks.

Motif rules (``required``, ``preferred``, ``permissive``) are qualitative
recognition flags and are never mapped to cleavage probabilities. This module
calibrates numerical native scores from ``quantitative_model`` cleavage
predictors against source-linked, single-assay bond outcomes that include both
observed cuts and observed non-cuts, validates on held-out substrate families,
and abstains outside the measured assay and score domain.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass
import math
from typing import Iterable, Optional, Tuple

import numpy as np

from .cleavage import CleavageResult, coerce_peptide


FORBIDDEN_WHOLE_PEPTIDE_OR_INVIVO_ENDPOINTS = frozenset((
    "substrate_depletion",
    "parent_peptide_loss_fraction",
    "serum_half_life",
    "plasma_half_life",
    "whole_blood_half_life",
    "systemic_half_life",
    "antigen_presentation",
))

LINEAR_CHEMISTRY_TERMINI = {
    "linear_L_free": ("free", "free"),
    "linear_L_amidated": ("free", "amidated"),
    "linear_L_C_amidated": ("free", "amidated"),
    "linear_L_acetylated": ("acetylated", "free"),
    "linear_L_N_acetylated": ("acetylated", "free"),
    "linear_L_acetylated_amidated": ("acetylated", "amidated"),
    "linear_L_N_acetylated_C_amidated": ("acetylated", "amidated"),
}
_VALID_CHEMISTRY = LINEAR_CHEMISTRY_TERMINI


def _finite_real(value, name):
    if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value):
        raise ValueError("%s must be a finite real number" % name)
    return float(value)


def _nonempty_str(value, name):
    if not isinstance(value, str) or not value.strip():
        raise ValueError("%s must be a non-empty string" % name)
    return value.strip()


@dataclass(frozen=True)
class BondAssayDomain:
    """Exact experimental domain for one bond-level cleavage endpoint.

    Every observation in a calibration fit must share the exact same
    ``BondAssayDomain``; pooling different enzymes, matrices, pH values,
    concentrations, exposure times, or chemistries is rejected.
    """

    endpoint: str
    enzyme: str
    species: str
    enzyme_state: str
    enzyme_concentration_um: float
    matrix: str
    ph: float
    temperature_c: float
    exposure_minutes: float
    chemistry: str
    detection_limit_fraction: float
    assay: str

    def __post_init__(self):
        endpoint = _nonempty_str(self.endpoint, "endpoint")
        if endpoint in FORBIDDEN_WHOLE_PEPTIDE_OR_INVIVO_ENDPOINTS:
            raise ValueError(
                "Bond cleavage calibration endpoint %r conflates site cleavage "
                "with whole-peptide depletion or in-vivo presentation" % endpoint)
        object.__setattr__(self, "endpoint", endpoint)
        object.__setattr__(self, "enzyme", _nonempty_str(self.enzyme, "enzyme"))
        object.__setattr__(self, "species", _nonempty_str(self.species, "species"))
        state = _nonempty_str(self.enzyme_state, "enzyme_state")
        if state != "active":
            raise ValueError(
                "Bond cleavage calibration requires explicitly active enzyme "
                "(enzyme_state='active'), got %r" % state)
        object.__setattr__(self, "enzyme_state", state)
        conc = _finite_real(self.enzyme_concentration_um, "enzyme_concentration_um")
        if conc <= 0:
            raise ValueError("enzyme_concentration_um must be positive")
        object.__setattr__(self, "enzyme_concentration_um", conc)
        object.__setattr__(self, "matrix", _nonempty_str(self.matrix, "matrix"))
        ph = _finite_real(self.ph, "ph")
        if not 0.0 < ph < 14.0:
            raise ValueError("ph must be between 0 and 14")
        object.__setattr__(self, "ph", ph)
        object.__setattr__(self, "temperature_c", _finite_real(self.temperature_c, "temperature_c"))
        minutes = _finite_real(self.exposure_minutes, "exposure_minutes")
        if minutes <= 0:
            raise ValueError("exposure_minutes must be positive")
        object.__setattr__(self, "exposure_minutes", minutes)
        chemistry = _nonempty_str(self.chemistry, "chemistry")
        if chemistry not in _VALID_CHEMISTRY:
            raise ValueError(
                "Unknown chemistry %r; supported: %s"
                % (chemistry, ", ".join(sorted(_VALID_CHEMISTRY))))
        object.__setattr__(self, "chemistry", chemistry)
        lod = _finite_real(self.detection_limit_fraction, "detection_limit_fraction")
        if not 0.0 <= lod < 1.0:
            raise ValueError("detection_limit_fraction must be in [0, 1)")
        object.__setattr__(self, "detection_limit_fraction", lod)
        object.__setattr__(self, "assay", _nonempty_str(self.assay, "assay"))

    def terminal_chemistry(self) -> Tuple[str, str]:
        """Return the ``(n_term, c_term)`` pair corresponding to ``chemistry``."""
        return _VALID_CHEMISTRY[self.chemistry]

    def to_dict(self) -> dict:
        """Return a JSON-serializable dictionary representation."""
        return asdict(self)

    @classmethod
    def from_dict(cls, value: dict) -> BondAssayDomain:
        """Restore a :class:`BondAssayDomain` from :meth:`to_dict`."""
        if not isinstance(value, dict):
            raise TypeError("Expected a dict for BondAssayDomain")
        return cls(**value)


@dataclass(frozen=True)
class BondCleavageObservation:
    """One source-linked peptide-bond measurement with explicit cut or non-cut outcome."""

    observation_id: str
    source: str
    study: str
    substrate_family: str
    sequence: str
    bond: int
    observed_fraction: float
    is_cleaved: bool
    predictor_score: float
    domain: BondAssayDomain

    def __post_init__(self):
        object.__setattr__(self, "observation_id", _nonempty_str(self.observation_id, "observation_id"))
        source = _nonempty_str(self.source, "source")
        if not source.startswith(("https://", "http://")):
            raise ValueError("source must be a URL")
        object.__setattr__(self, "source", source)
        object.__setattr__(self, "study", _nonempty_str(self.study, "study"))
        object.__setattr__(self, "substrate_family", _nonempty_str(self.substrate_family, "substrate_family"))
        peptide = coerce_peptide(self.sequence)
        object.__setattr__(self, "sequence", peptide.sequence)
        if isinstance(self.bond, bool) or not isinstance(self.bond, int):
            raise ValueError("bond must be an integer")
        if not 1 <= self.bond < len(peptide.sequence):
            raise ValueError("bond must be an internal peptide bond in 1..%d" % (len(peptide.sequence) - 1))
        frac = _finite_real(self.observed_fraction, "observed_fraction")
        if not 0.0 <= frac <= 1.0:
            raise ValueError("observed_fraction must be in [0, 1]")
        object.__setattr__(self, "observed_fraction", frac)
        if not isinstance(self.is_cleaved, bool):
            raise ValueError("is_cleaved must be a bool")
        object.__setattr__(self, "predictor_score", _finite_real(self.predictor_score, "predictor_score"))
        if not isinstance(self.domain, BondAssayDomain):
            raise TypeError("domain must be a BondAssayDomain")
        if self.is_cleaved and frac < self.domain.detection_limit_fraction:
            raise ValueError(
                "Observed cut %r has observed_fraction=%.4g below detection_limit_fraction=%.4g"
                % (self.observation_id, frac, self.domain.detection_limit_fraction))
        if not self.is_cleaved and frac > self.domain.detection_limit_fraction:
            raise ValueError(
                "Observed non-cut %r has observed_fraction=%.4g above detection_limit_fraction=%.4g"
                % (self.observation_id, frac, self.domain.detection_limit_fraction))


def _sigmoid(z):
    z = np.clip(z, -40.0, 40.0)
    return 1.0 / (1.0 + np.exp(-z))


def _fit_logistic_fraction(scores, targets, l2=1e-3, max_iter=100, tol=1e-9):
    """Fit ``p(x) = sigmoid(intercept + slope * x)`` by regularized Newton-Raphson.

    Accepts continuous cleavage fractions ``targets`` in ``[0, 1]`` as well as
    binary cut/non-cut indicators via fractional-logit (quasi-binomial) MLE.
    """
    x = np.asarray(scores, dtype=float)
    y = np.asarray(targets, dtype=float)
    design = np.column_stack([np.ones_like(x), x])
    beta = np.array([0.0, 0.0], dtype=float)
    penalty = np.diag([0.0, l2])
    for _ in range(max_iter):
        p = _sigmoid(design @ beta)
        w = np.clip(p * (1.0 - p), 1e-9, None)
        grad = design.T @ (p - y) + penalty @ beta
        hess = (design.T * w) @ design + penalty + np.eye(2) * 1e-9
        step = np.linalg.solve(hess, grad)
        beta -= step
        if float(np.max(np.abs(step))) < tol:
            break
    return float(beta[0]), float(beta[1])


def _expected_calibration_error(predictions, targets, n_bins=5):
    preds = np.asarray(predictions, dtype=float)
    obs = np.asarray(targets, dtype=float)
    edges = np.linspace(0.0, 1.0, n_bins + 1)
    total = len(preds)
    ece = 0.0
    for idx in range(n_bins):
        low, high = edges[idx], edges[idx + 1]
        if idx == n_bins - 1:
            mask = (preds >= low) & (preds <= high)
        else:
            mask = (preds >= low) & (preds < high)
        count = int(np.sum(mask))
        if count:
            ece += (count / total) * abs(float(np.mean(preds[mask])) - float(np.mean(obs[mask])))
    return float(ece)


@dataclass(frozen=True)
class BondCleavageCalibration:
    """Calibrated single-assay bond-level cleavage fraction model with strict abstention."""

    model_name: str
    domain: BondAssayDomain
    intercept: float
    slope: float
    min_score: float
    max_score: float
    min_length: int
    max_length: int
    n_observations: int
    n_cuts: int
    n_non_cuts: int
    n_families: int
    sources: Tuple[str, ...]
    studies: Tuple[str, ...]
    held_out_brier_score: float
    held_out_mae: float
    held_out_ece: float

    def to_dict(self) -> dict:
        """Return a JSON-serializable dictionary representation."""
        payload = asdict(self)
        payload["sources"] = list(self.sources)
        payload["studies"] = list(self.studies)
        return payload

    @classmethod
    def from_dict(cls, value: dict) -> BondCleavageCalibration:
        """Restore a :class:`BondCleavageCalibration` from :meth:`to_dict`."""
        if not isinstance(value, dict):
            raise TypeError("Expected a dict for BondCleavageCalibration")
        data = dict(value)
        domain = data["domain"]
        if isinstance(domain, dict):
            data["domain"] = BondAssayDomain.from_dict(domain)
        data["sources"] = tuple(data["sources"])
        data["studies"] = tuple(data["studies"])
        return cls(**data)

    def predict_bond_fraction(
            self,
            peptide,
            bond: int,
            score: float,
            *,
            domain: Optional[BondAssayDomain] = None,
    ) -> dict:
        """Estimate bond-level cleavage fraction inside the measured assay domain.

        Parameters
        ----------
        peptide : str or PeptideInput
            Candidate peptide sequence and terminal chemistry.
        bond : int
            One-based internal peptide bond index (``1..len(sequence)-1``).
        score : float
            Native numerical score from ``self.model_name`` for ``bond``.
        domain : BondAssayDomain, optional
            Requested target assay domain. If supplied and different from
            ``self.domain``, returns ``status='unassessed'`` rather than
            extrapolating across assays, matrices, pH, or exposure times.

        Returns
        -------
        dict
            Calibrated bond-level cleavage estimate and held-out validation
            summary, or ``status='unassessed'`` with an explicit ``reason``.
        """
        peptide = coerce_peptide(peptide)
        output = {
            "status": "unassessed",
            "model": self.model_name,
            "endpoint": self.domain.endpoint,
            "enzyme": self.domain.enzyme,
            "bond": bond,
            "domain": asdict(self.domain),
            "cleaved_fraction": None,
            "above_detection_limit": None,
            "scope_note": (
                "Assay-matched bond cleavage fraction only; distinct from "
                "whole-peptide depletion, serum half-life, and in-vivo epitope presentation."
            ),
        }
        if domain is not None and domain != self.domain:
            output["reason"] = (
                "Requested assay domain does not match calibrated domain "
                "(enzyme/matrix/pH/temperature/concentration/time/chemistry must match exactly)"
            )
            return output
        expected_n, expected_c = self.domain.terminal_chemistry()
        if peptide.n_term != expected_n or peptide.c_term != expected_c:
            output["reason"] = (
                "Peptide terminal chemistry (%s, %s) is outside calibrated chemistry %s"
                % (peptide.n_term, peptide.c_term, self.domain.chemistry)
            )
            return output
        if peptide.modifications or peptide.unlocalized_modifications:
            output["reason"] = (
                "Residue modifications are outside calibrated chemistry %s"
                % (self.domain.chemistry,)
            )
            return output
        if isinstance(bond, bool) or not isinstance(bond, int) or not 1 <= bond < len(peptide.sequence):
            output["reason"] = "Bond %r is not an internal peptide bond" % (bond,)
            return output
        if not self.min_length <= len(peptide.sequence) <= self.max_length:
            output["reason"] = (
                "Peptide length %d is outside calibrated length range %d-%d"
                % (len(peptide.sequence), self.min_length, self.max_length)
            )
            return output
        if isinstance(score, bool) or not isinstance(score, (int, float)) or not math.isfinite(score):
            output["reason"] = "Native predictor score is missing or non-finite"
            return output
        score = float(score)
        if not self.min_score <= score <= self.max_score:
            output["reason"] = (
                "Native score %.4g is outside calibrated score range [%.4g, %.4g]"
                % (score, self.min_score, self.max_score)
            )
            return output

        fraction = float(_sigmoid(self.intercept + self.slope * score))
        output.update(
            status="calibrated_assay_estimate",
            native_score=score,
            cleaved_fraction=fraction,
            above_detection_limit=fraction >= self.domain.detection_limit_fraction,
            validation={
                "strategy": "leave_one_substrate_family_out",
                "n_observations": self.n_observations,
                "n_cuts": self.n_cuts,
                "n_non_cuts": self.n_non_cuts,
                "n_families": self.n_families,
                "held_out_brier_score": self.held_out_brier_score,
                "held_out_mae": self.held_out_mae,
                "held_out_ece": self.held_out_ece,
            },
            sources=list(self.sources),
        )
        return output

    def predict_cleavage_result(
            self,
            result: CleavageResult,
            *,
            domain: Optional[BondAssayDomain] = None,
    ) -> Tuple[dict, ...]:
        """Calibrate every scored site in a ``CleavageResult``.

        Rejects ``motif_rule`` and ``substrate_reference`` results so
        qualitative strictness labels (``required``, ``preferred``,
        ``permissive``) can never be mapped to cleavage fractions.
        """
        if not isinstance(result, CleavageResult):
            raise TypeError("Expected CleavageResult")
        if result.model.evidence != "quantitative_model":
            raise ValueError(
                "Cannot calibrate %r evidence (%s): motif strictness labels "
                "(required/preferred/permissive) and source lookups are not "
                "numerical cleavage scores"
                % (result.model.evidence, result.model.name)
            )
        if result.model.name != self.model_name:
            raise ValueError(
                "CleavageResult is from model %r, but calibration was fit for %r"
                % (result.model.name, self.model_name)
            )
        if result.unsupported_reason:
            return ({
                "status": "unassessed",
                "model": self.model_name,
                "endpoint": self.domain.endpoint,
                "enzyme": self.domain.enzyme,
                "bond": None,
                "domain": asdict(self.domain),
                "cleaved_fraction": None,
                "above_detection_limit": None,
                "scope_note": (
                    "Assay-matched bond cleavage fraction only; distinct from "
                    "whole-peptide depletion, serum half-life, and in-vivo epitope presentation."
                ),
                "reason": result.unsupported_reason,
            },)
        return tuple(
            self.predict_bond_fraction(
                result.peptide,
                site.bond,
                site.score,
                domain=domain,
            )
            for site in result.sites
            if site.status == "scored" and site.score is not None
        )


def fit_bond_cleavage_calibration(
        observations: Iterable[BondCleavageObservation],
        *,
        model_name: str,
        evidence_type: str = "quantitative_model",
        l2: float = 1e-3,
) -> BondCleavageCalibration:
    """Fit and leave-one-family-out validate a bond-level cleavage fraction model.

    Parameters
    ----------
    observations : iterable of BondCleavageObservation
        Source-linked bond outcomes sharing one exact :class:`BondAssayDomain`,
        including both observed cuts and observed non-cuts across at least two
        distinct substrate families.
    model_name : str
        Exact quantitative cleavage model name whose native scores are calibrated.
    evidence_type : str
        Must be ``"quantitative_model"``; ``"motif_rule"`` is rejected so
        qualitative strictness grades are never converted into probabilities.
    l2 : float
        Nonnegative L2 regularization on the logistic slope (default ``1e-3``).

    Returns
    -------
    BondCleavageCalibration
        Fitted calibration model with held-out cross-validation metrics and
        strict applicability bounds.
    """
    model_name = _nonempty_str(model_name, "model_name")
    if evidence_type != "quantitative_model":
        raise ValueError(
            "Bond cleavage calibration requires quantitative_model native scores; "
            "motif_rule strictness grades (required/preferred/permissive) must "
            "never be mapped to numerical cleavage fractions"
        )
    l2 = _finite_real(l2, "l2")
    if l2 < 0:
        raise ValueError("l2 must be nonnegative")

    obs = tuple(observations)
    if not obs:
        raise ValueError("At least one BondCleavageObservation is required")
    for item in obs:
        if not isinstance(item, BondCleavageObservation):
            raise TypeError("Every observation must be a BondCleavageObservation")

    domains = {item.domain for item in obs}
    if len(domains) != 1:
        raise ValueError(
            "All observations must share one exact BondAssayDomain; do not pool "
            "different enzymes, matrices, pH values, concentrations, or exposure times"
        )
    domain = next(iter(domains))

    obs_ids = [item.observation_id for item in obs]
    if len(obs_ids) != len(set(obs_ids)):
        raise ValueError("Duplicate observation_id in calibration dataset")

    n_cuts = sum(1 for item in obs if item.is_cleaved)
    n_non_cuts = len(obs) - n_cuts
    if n_cuts == 0 or n_non_cuts == 0:
        raise ValueError(
            "Calibration requires both observed cuts and observed non-cuts "
            "(got %d cuts, %d non-cuts)" % (n_cuts, n_non_cuts)
        )

    families = sorted({item.substrate_family for item in obs})
    if len(families) < 2:
        raise ValueError(
            "Held-out validation requires at least 2 distinct substrate families"
        )

    scores = np.array([item.predictor_score for item in obs], dtype=float)
    targets = np.array([item.observed_fraction for item in obs], dtype=float)
    if float(np.max(scores) - np.min(scores)) == 0.0:
        raise ValueError("Predictor scores are constant across observations; cannot calibrate")

    intercept, slope = _fit_logistic_fraction(scores, targets, l2=l2)

    held_out_preds = []
    held_out_targets = []
    for family in families:
        train_items = [item for item in obs if item.substrate_family != family]
        test_items = [item for item in obs if item.substrate_family == family]
        train_scores = [item.predictor_score for item in train_items]
        train_targets = [item.observed_fraction for item in train_items]
        f_intercept, f_slope = _fit_logistic_fraction(train_scores, train_targets, l2=l2)
        for item in test_items:
            held_out_preds.append(float(_sigmoid(f_intercept + f_slope * item.predictor_score)))
            held_out_targets.append(item.observed_fraction)

    preds_arr = np.asarray(held_out_preds, dtype=float)
    targets_arr = np.asarray(held_out_targets, dtype=float)
    brier = float(np.mean((preds_arr - targets_arr) ** 2))
    mae = float(np.mean(np.abs(preds_arr - targets_arr)))
    ece = _expected_calibration_error(preds_arr, targets_arr)

    lengths = [len(item.sequence) for item in obs]
    return BondCleavageCalibration(
        model_name=model_name,
        domain=domain,
        intercept=intercept,
        slope=slope,
        min_score=float(np.min(scores)),
        max_score=float(np.max(scores)),
        min_length=min(lengths),
        max_length=max(lengths),
        n_observations=len(obs),
        n_cuts=n_cuts,
        n_non_cuts=n_non_cuts,
        n_families=len(families),
        sources=tuple(sorted({item.source for item in obs})),
        studies=tuple(sorted({item.study for item in obs})),
        held_out_brier_score=brier,
        held_out_mae=mae,
        held_out_ece=ece,
    )
