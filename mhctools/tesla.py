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

"""TESLA (Wells et al. 2020, Cell) rule-based neoepitope classifier.

Implements the Tumor Neoantigen Selection Alliance (TESLA) consortium
presentation + recognition rules (Wells et al., *Cell* 2020):

- **Presented:** ``binding_affinity < 34 nM`` AND ``binding_stability > 1.4 h``
  AND ``abundance > 33 TPM``.
- **Recognized:** ``agretopicity (BA_mut / BA_WT) < 0.1`` OR
  ``foreignness R(s) > 1e-16``.
- **Immunogenic:** ``presented AND recognized``.

Both pure feature-level functions (for direct composition in ``topiary``) and a
composable :class:`TESLAClassifier` accepting ``mhctools`` binding, stability,
and :class:`~mhctools.IEDBForeignness` predictors are provided.
"""

from __future__ import annotations

from dataclasses import dataclass
import logging
import math
from numbers import Real
from typing import Iterable

import numpy as np
import pandas as pd

from .allele_normalization import normalize_allele_name_or_raw
from .foreignness import IEDBForeignness
from .pred import Kind, MeasurementContext, PeptideResult, Prediction
from .wrapper_base import NewModelPredictorMixin

logger = logging.getLogger(__name__)

TESLA_AFFINITY_THRESHOLD = 34.0
TESLA_STABILITY_THRESHOLD = 1.4
TESLA_ABUNDANCE_THRESHOLD = 33.0
TESLA_AGRETOPICITY_THRESHOLD = 0.1
TESLA_FOREIGNNESS_THRESHOLD = 1e-16


def _validate_nonneg_float(value, name, *, allow_none=False, min_exclusive=False, max_value=None):
    if value is None:
        if allow_none:
            return None
        raise ValueError(f"{name} is required and cannot be None")
    if isinstance(value, (bool, np.bool_)) or not isinstance(value, Real):
        raise ValueError(f"{name} must be a finite real number, got {value!r}")
    numeric = float(value)
    if not math.isfinite(numeric):
        raise ValueError(f"{name} must be finite, got {value!r}")
    if min_exclusive and numeric <= 0.0:
        raise ValueError(f"{name} must be > 0, got {numeric!r}")
    if not min_exclusive and numeric < 0.0:
        raise ValueError(f"{name} must be >= 0, got {numeric!r}")
    if max_value is not None and numeric > max_value:
        raise ValueError(f"{name} must be <= {max_value}, got {numeric!r}")
    return numeric


def tesla_agretopicity(mut_affinity: float, wt_affinity: float) -> float:
    """Compute TESLA agretopicity ratio ``BA_mut / BA_WT``.

    Lower agretopicity means stronger mutant MHC binding relative to wildtype
    (reciprocal of Antigen.Garnish's ``DAI = BA_WT / BA_mut``).
    """
    mut = _validate_nonneg_float(mut_affinity, "mut_affinity")
    wt = _validate_nonneg_float(wt_affinity, "wt_affinity", min_exclusive=True)
    assert mut is not None and wt is not None
    return float(mut / wt)


def tesla_is_presented(
        affinity: float,
        stability: float,
        abundance: float,
        *,
        affinity_threshold: float = TESLA_AFFINITY_THRESHOLD,
        stability_threshold: float = TESLA_STABILITY_THRESHOLD,
        abundance_threshold: float = TESLA_ABUNDANCE_THRESHOLD) -> bool:
    """Evaluate the TESLA presentation rule (strict inequalities).

    Returns ``True`` when ``affinity < 34 nM`` AND ``stability > 1.4 h`` AND
    ``abundance > 33 TPM``.
    """
    aff = _validate_nonneg_float(affinity, "affinity")
    stab = _validate_nonneg_float(stability, "stability")
    ab = _validate_nonneg_float(abundance, "abundance")
    t_aff = _validate_nonneg_float(affinity_threshold, "affinity_threshold")
    t_stab = _validate_nonneg_float(stability_threshold, "stability_threshold")
    t_ab = _validate_nonneg_float(abundance_threshold, "abundance_threshold")
    assert aff is not None and stab is not None and ab is not None
    assert t_aff is not None and t_stab is not None and t_ab is not None
    return bool(aff < t_aff and stab > t_stab and ab > t_ab)


def tesla_is_recognized(
        agretopicity: float | None = None,
        foreignness: float | None = None,
        *,
        agretopicity_threshold: float = TESLA_AGRETOPICITY_THRESHOLD,
        foreignness_threshold: float = TESLA_FOREIGNNESS_THRESHOLD) -> bool:
    """Evaluate the TESLA T-cell recognition rule (strict inequalities).

    Returns ``True`` when ``agretopicity < 0.1`` OR ``foreignness > 1e-16``.
    At least one of ``agretopicity`` or ``foreignness`` must be provided.
    """
    agr = _validate_nonneg_float(agretopicity, "agretopicity", allow_none=True)
    for_val = _validate_nonneg_float(
        foreignness, "foreignness", allow_none=True, max_value=1.0)
    if agr is None and for_val is None:
        raise ValueError(
            "At least one of agretopicity or foreignness must be provided")
    t_agr = _validate_nonneg_float(
        agretopicity_threshold, "agretopicity_threshold")
    t_for = _validate_nonneg_float(
        foreignness_threshold, "foreignness_threshold", max_value=1.0)
    assert t_agr is not None and t_for is not None
    return bool(
        (agr is not None and agr < t_agr)
        or (for_val is not None and for_val > t_for)
    )


@dataclass(frozen=True)
class TESLAResult:
    """Structured TESLA classification and underlying features for one candidate."""

    presented: bool
    recognized: bool
    immunogenic: bool
    affinity: float
    stability: float
    abundance: float
    agretopicity: float | None
    foreignness: float | None


def tesla_score(
        affinity: float,
        stability: float,
        abundance: float,
        agretopicity: float | None = None,
        foreignness: float | None = None,
        *,
        affinity_threshold: float = TESLA_AFFINITY_THRESHOLD,
        stability_threshold: float = TESLA_STABILITY_THRESHOLD,
        abundance_threshold: float = TESLA_ABUNDANCE_THRESHOLD,
        agretopicity_threshold: float = TESLA_AGRETOPICITY_THRESHOLD,
        foreignness_threshold: float = TESLA_FOREIGNNESS_THRESHOLD) -> TESLAResult:
    """Evaluate the full Wells et al. 2020 TESLA presentation + recognition rule."""
    aff = _validate_nonneg_float(affinity, "affinity")
    stab = _validate_nonneg_float(stability, "stability")
    ab = _validate_nonneg_float(abundance, "abundance")
    agr = _validate_nonneg_float(agretopicity, "agretopicity", allow_none=True)
    for_val = _validate_nonneg_float(
        foreignness, "foreignness", allow_none=True, max_value=1.0)
    assert aff is not None and stab is not None and ab is not None

    presented = tesla_is_presented(
        aff,
        stab,
        ab,
        affinity_threshold=affinity_threshold,
        stability_threshold=stability_threshold,
        abundance_threshold=abundance_threshold,
    )
    recognized = tesla_is_recognized(
        agr,
        for_val,
        agretopicity_threshold=agretopicity_threshold,
        foreignness_threshold=foreignness_threshold,
    )
    return TESLAResult(
        presented=presented,
        recognized=recognized,
        immunogenic=bool(presented and recognized),
        affinity=aff,
        stability=stab,
        abundance=ab,
        agretopicity=agr,
        foreignness=for_val,
    )


def _infer_mhc_class(predictor, default: str = "I") -> str:
    if predictor is None or not hasattr(predictor, "kind_support"):
        return default
    support = predictor.kind_support()
    info = support.get(Kind.pMHC_affinity)
    if info and info.get("mhc_class") in ("I", "II", "both"):
        return str(info["mhc_class"])
    return default


def _canonical_allele_key(allele: str | None) -> str:
    if not allele:
        return ""
    return normalize_allele_name_or_raw(str(allele))


def extract_allele_values(
        predictor,
        peptides: list[str],
        kind_name: str,
) -> dict[str, dict[str, float]]:
    """Extract per-peptide, per-allele values from an ``mhctools`` predictor.

    Parameters
    ----------
    predictor : object
        Predictor implementing ``predict()`` or legacy ``predict_peptides()``.
    peptides : list of str
        Candidate peptides to evaluate.
    kind_name : {"affinity", "stability"}
        Which prediction kind to extract.

    Returns
    -------
    dict of str -> dict of str -> float
        Mapping ``peptide -> {canonical_allele: value}``, preserving per-allele
        pairing so downstream composite scores never mix values across alleles.
    """
    if kind_name not in ("affinity", "stability"):
        raise ValueError(
            f"kind_name must be 'affinity' or 'stability', got {kind_name!r}")
    unique = list(dict.fromkeys(peptides))
    reducer = min if kind_name == "affinity" else max
    if hasattr(predictor, "predict"):
        results = predictor.predict(unique)
        values: dict[str, dict[str, float]] = {}
        for pep, res in zip(unique, results, strict=True):
            by_allele: dict[str, list[float]] = {}
            if kind_name == "affinity":
                for pred in res.preds:
                    if pred.kind == Kind.pMHC_affinity and pred.value is not None:
                        key = _canonical_allele_key(pred.allele)
                        by_allele.setdefault(key, []).append(float(pred.value))
            else:
                for pred in res.preds:
                    if pred.kind == Kind.pMHC_stability:
                        val = pred.value if pred.value is not None else pred.score
                        if val is not None:
                            key = _canonical_allele_key(pred.allele)
                            by_allele.setdefault(key, []).append(float(val))
            if not by_allele:
                raise ValueError(
                    f"Predictor did not return {kind_name} for {pep!r}")
            values[pep] = {
                allele: reducer(vals) for allele, vals in by_allele.items()
            }
        return values

    preds = predictor.predict_peptides(unique)
    by_pep_allele: dict[str, dict[str, list[float]]] = {}
    for pred in preds:
        val = float(pred.affinity) if kind_name == "affinity" else float(pred.score)
        key = _canonical_allele_key(getattr(pred, "allele", ""))
        by_pep_allele.setdefault(pred.peptide, {}).setdefault(key, []).append(val)
    missing = [pep for pep in unique if pep not in by_pep_allele]
    if missing:
        raise ValueError(
            f"Predictor did not return {kind_name} for {missing[:5]}")
    return {
        pep: {allele: reducer(vals) for allele, vals in by_pep_allele[pep].items()}
        for pep in unique
    }


class TESLAClassifier(NewModelPredictorMixin):
    """Composable Wells et al. 2020 TESLA presentation + recognition classifier.

    Can be used purely on precomputed feature tables (:meth:`score_features`,
    :meth:`score_dataframe`) or wired directly to ``mhctools`` binding,
    stability, and :class:`~mhctools.IEDBForeignness` predictors via
    :meth:`predict`, :meth:`predict_dataframe`, or :meth:`predict_pairs`.

    When multi-allele binding and stability predictors are supplied, mutant
    affinity, wildtype affinity, and mutant stability are matched **per allele**
    and one ``Kind.immunogenicity`` :class:`~mhctools.Prediction` is emitted
    for each shared allele.

    Notes
    -----
    The ``abundance`` / ``abundances`` parameter follows Wells et al. 2020 and
    represents **mRNA transcript expression in linear TPM** (aligned with
    ``peptide_tpm`` / ``tpm`` across OpenVax / PIRL-UNC, and distinct from
    steady-state mass-spectrometry ``protein_abundance`` and turnover-free
    ``protein_synthesis_rate``).
    """

    prediction_method_name = "tesla"

    def __init__(
            self,
            affinity_predictor=None,
            stability_predictor=None,
            foreignness_predictor: IEDBForeignness | str | None = None,
            *,
            affinity_threshold: float = TESLA_AFFINITY_THRESHOLD,
            stability_threshold: float = TESLA_STABILITY_THRESHOLD,
            abundance_threshold: float = TESLA_ABUNDANCE_THRESHOLD,
            agretopicity_threshold: float = TESLA_AGRETOPICITY_THRESHOLD,
            foreignness_threshold: float = TESLA_FOREIGNNESS_THRESHOLD):
        self.affinity_predictor = affinity_predictor
        self.stability_predictor = stability_predictor
        self.foreignness_predictor = foreignness_predictor
        self.affinity_threshold = _validate_nonneg_float(
            affinity_threshold, "affinity_threshold")
        self.stability_threshold = _validate_nonneg_float(
            stability_threshold, "stability_threshold")
        self.abundance_threshold = _validate_nonneg_float(
            abundance_threshold, "abundance_threshold")
        self.agretopicity_threshold = _validate_nonneg_float(
            agretopicity_threshold, "agretopicity_threshold")
        self.foreignness_threshold = _validate_nonneg_float(
            foreignness_threshold, "foreignness_threshold", max_value=1.0)

    @property
    def predictor_version(self) -> str:
        """Parameter-versioned identifier reflecting any custom thresholds."""
        if (
            self.affinity_threshold == TESLA_AFFINITY_THRESHOLD
            and self.stability_threshold == TESLA_STABILITY_THRESHOLD
            and self.abundance_threshold == TESLA_ABUNDANCE_THRESHOLD
            and self.agretopicity_threshold == TESLA_AGRETOPICITY_THRESHOLD
            and self.foreignness_threshold == TESLA_FOREIGNNESS_THRESHOLD
        ):
            return "wells2020-tesla-v1"
        return (
            f"wells2020-tesla-v1:"
            f"aff={self.affinity_threshold:g}:"
            f"stab={self.stability_threshold:g}:"
            f"ab={self.abundance_threshold:g}:"
            f"agr={self.agretopicity_threshold:g}:"
            f"for={self.foreignness_threshold:g}"
        )

    def __str__(self) -> str:
        return (
            f"TESLAClassifier(affinity_predictor={self.affinity_predictor!r}, "
            f"stability_predictor={self.stability_predictor!r}, "
            f"foreignness_predictor={self.foreignness_predictor!r})"
        )

    def kind_support(self) -> dict[str, dict[str, str]]:
        """Return supported prediction kind metadata."""
        return {
            Kind.immunogenicity: {
                "mhc_dependence": "single_allele",
                "mhc_class": _infer_mhc_class(self.affinity_predictor),
            },
        }

    def score_features(
            self,
            affinity: float,
            stability: float,
            abundance: float,
            agretopicity: float | None = None,
            foreignness: float | None = None) -> TESLAResult:
        """Classify one candidate from precomputed presentation/recognition features."""
        assert self.affinity_threshold is not None
        assert self.stability_threshold is not None
        assert self.abundance_threshold is not None
        assert self.agretopicity_threshold is not None
        assert self.foreignness_threshold is not None
        return tesla_score(
            affinity=affinity,
            stability=stability,
            abundance=abundance,
            agretopicity=agretopicity,
            foreignness=foreignness,
            affinity_threshold=self.affinity_threshold,
            stability_threshold=self.stability_threshold,
            abundance_threshold=self.abundance_threshold,
            agretopicity_threshold=self.agretopicity_threshold,
            foreignness_threshold=self.foreignness_threshold,
        )

    def score_dataframe(
            self,
            frame: pd.DataFrame,
            *,
            affinity_column: str = "affinity",
            stability_column: str = "stability",
            abundance_column: str = "abundance",
            agretopicity_column: str | None = "agretopicity",
            foreignness_column: str | None = "foreignness") -> pd.DataFrame:
        """Annotate a DataFrame with ``tesla_presented``, ``tesla_recognized``, ``tesla_immunogenic``."""
        required = [affinity_column, stability_column, abundance_column]
        missing = [col for col in required if col not in frame.columns]
        if missing:
            raise ValueError(f"Missing required column(s): {missing}")
        has_agr = agretopicity_column is not None and agretopicity_column in frame.columns
        has_for = foreignness_column is not None and foreignness_column in frame.columns
        if not has_agr and not has_for:
            raise ValueError(
                "DataFrame must include at least one recognition column "
                f"({agretopicity_column!r} or {foreignness_column!r})")

        presented_list = []
        recognized_list = []
        immunogenic_list = []
        aff_vals = frame[affinity_column].tolist()
        stab_vals = frame[stability_column].tolist()
        ab_vals = frame[abundance_column].tolist()
        agr_vals = (
            frame[agretopicity_column].tolist()
            if has_agr else [None] * len(frame))
        for_vals = (
            frame[foreignness_column].tolist()
            if has_for else [None] * len(frame))
        def _optional_feature(raw):
            if raw is None or (not isinstance(raw, (bool, np.bool_)) and pd.isna(raw)):
                return None
            return raw

        for raw_aff, raw_stab, raw_ab, raw_agr, raw_for in zip(
                aff_vals, stab_vals, ab_vals, agr_vals, for_vals):
            res = self.score_features(
                affinity=raw_aff,
                stability=raw_stab,
                abundance=raw_ab,
                agretopicity=_optional_feature(raw_agr),
                foreignness=_optional_feature(raw_for),
            )
            presented_list.append(res.presented)
            recognized_list.append(res.recognized)
            immunogenic_list.append(res.immunogenic)

        out = frame.copy()
        out["tesla_presented"] = presented_list
        out["tesla_recognized"] = recognized_list
        out["tesla_immunogenic"] = immunogenic_list
        return out

    @staticmethod
    def _coerce_predict_inputs(peptides, reference_peptides=None, abundances=None):
        if isinstance(peptides, str):
            if reference_peptides is None or abundances is None:
                raise ValueError(
                    "TESLAClassifier.predict() requires reference_peptides and "
                    "abundances alongside mutant peptides, or "
                    "(mut_peptide, ref_peptide, abundance) tuples.")
            muts = [peptides]
            refs = (
                [reference_peptides]
                if isinstance(reference_peptides, str)
                else list(reference_peptides)
            )
            ab_raw = (
                [abundances]
                if isinstance(abundances, (Real, bool))
                else list(abundances)
            )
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
                if abundances is not None:
                    ab_items = (
                        [abundances]
                        if isinstance(abundances, (Real, bool, np.bool_))
                        else list(abundances)
                    )
                    if len(ab_items) != 0:
                        raise ValueError(
                            "abundances length must match peptides length")
                return [], [], []
            if reference_peptides is None and abundances is None:
                muts, refs, ab_raw = [], [], []
                for idx, item in enumerate(items):
                    if isinstance(item, str) or not isinstance(item, Iterable):
                        raise ValueError(
                            "TESLAClassifier.predict() requires reference_peptides "
                            "and abundances, or (mut_peptide, ref_peptide, abundance) "
                            f"tuples; got {item!r} at index {idx}")
                    triple = tuple(item)
                    if len(triple) != 3:
                        raise ValueError(
                            f"Expected (mut_peptide, ref_peptide, abundance) 3-tuple "
                            f"at index {idx}, got length {len(triple)}")
                    muts.append(triple[0])
                    refs.append(triple[1])
                    ab_raw.append(triple[2])
            elif reference_peptides is None or abundances is None:
                raise ValueError(
                    "TESLAClassifier.predict() requires both reference_peptides "
                    "and abundances when peptides are passed as sequences.")
            else:
                muts = items
                refs = (
                    [reference_peptides]
                    if isinstance(reference_peptides, str)
                    else list(reference_peptides)
                )
                ab_raw = (
                    [abundances]
                    if isinstance(abundances, (Real, bool))
                    else list(abundances)
                )

        from ._validation import normalize_peptides

        muts = normalize_peptides(muts, name="peptides")
        refs = normalize_peptides(refs, name="reference_peptides")
        ab_list: list[float] = []
        for idx, raw_ab in enumerate(ab_raw):
            validated = _validate_nonneg_float(raw_ab, f"abundances[{idx}]")
            assert validated is not None
            ab_list.append(validated)
        if not (len(muts) == len(refs) == len(ab_list)):
            raise ValueError(
                "mut_peptides, ref_peptides, and abundances must have equal length")
        return muts, refs, ab_list

    def predict(
            self,
            peptides,
            reference_peptides=None,
            abundances=None) -> list[PeptideResult]:
        """Run end-to-end per-allele TESLA classification using wired predictors.

        Parameters
        ----------
        peptides : str or iterable
            Either mutant peptide sequence(s) paired with ``reference_peptides``
            and ``abundances``, or an iterable of
            ``(mut_peptide, ref_peptide, abundance)`` tuples.
        reference_peptides : str or iterable of str, optional
            Wildtype reference peptide(s) corresponding to ``peptides``.
        abundances : float or iterable of float, optional
            Transcript abundance(s) in TPM corresponding to ``peptides``.

        Returns
        -------
        list of PeptideResult
            One :class:`PeptideResult` per input peptide, carrying one
            ``Kind.immunogenicity`` :class:`Prediction` per shared allele.
        """
        muts, refs, ab_list = self._coerce_predict_inputs(
            peptides,
            reference_peptides=reference_peptides,
            abundances=abundances,
        )
        if not muts:
            return []
        if self.affinity_predictor is None or self.stability_predictor is None:
            raise ValueError(
                "TESLAClassifier requires affinity_predictor and stability_predictor "
                "for predict(); use score_features() for precomputed values or "
                "run inside a Panel with upstream affinity and stability steps")
        if isinstance(self.affinity_predictor, str):
            raise ValueError(
                f"affinity_predictor={self.affinity_predictor!r} is a Panel "
                "step name; run inside a Panel or pass a predictor instance directly")
        if isinstance(self.stability_predictor, str):
            raise ValueError(
                f"stability_predictor={self.stability_predictor!r} is a Panel "
                "step name; run inside a Panel or pass a predictor instance directly")
        if isinstance(self.foreignness_predictor, str):
            raise ValueError(
                f"foreignness_predictor={self.foreignness_predictor!r} is a Panel "
                "step name; run inside a Panel or pass a predictor instance directly")

        aff_map = extract_allele_values(
            self.affinity_predictor, muts + refs, "affinity")
        stab_map = extract_allele_values(
            self.stability_predictor, muts, "stability")
        foreignness_vals: list[float | None]
        if self.foreignness_predictor is not None:
            f_results = self.foreignness_predictor.predict(muts)
            foreignness_vals = []
            for mut, r in zip(muts, f_results, strict=True):
                f_preds = [
                    pred for pred in r.preds
                    if pred.kind == Kind.foreignness and pred.score is not None
                ]
                if not f_preds:
                    raise ValueError(
                        f"foreignness_predictor did not return a Kind.foreignness score for {mut!r}")
                foreignness_vals.append(float(f_preds[0].score))
        else:
            foreignness_vals = [None] * len(muts)

        results = []
        for mut, ref, ab, for_val in zip(muts, refs, ab_list, foreignness_vals, strict=True):
            mut_aff_by_allele = aff_map[mut]
            ref_aff_by_allele = aff_map[ref]
            stab_by_allele = stab_map[mut]
            shared_alleles = [
                allele for allele in mut_aff_by_allele
                if allele in ref_aff_by_allele and allele in stab_by_allele
            ]
            if not shared_alleles:
                raise ValueError(
                    f"No shared alleles between affinity_predictor "
                    f"({sorted(mut_aff_by_allele)}) and stability_predictor "
                    f"({sorted(stab_by_allele)}) for peptide pair ({mut!r}, {ref!r})")
            all_alleles = set(mut_aff_by_allele) | set(ref_aff_by_allele) | set(stab_by_allele)
            dropped = sorted(all_alleles - set(shared_alleles))
            if dropped:
                logger.warning(
                    "TESLAClassifier dropped non-overlapping allele(s) %s for "
                    "peptide pair (%r, %r); keeping shared allele(s) %s",
                    dropped, mut, ref, shared_alleles)
            preds = []
            for allele in shared_alleles:
                agr = tesla_agretopicity(
                    mut_aff_by_allele[allele], ref_aff_by_allele[allele])
                tesla_res = self.score_features(
                    affinity=mut_aff_by_allele[allele],
                    stability=stab_by_allele[allele],
                    abundance=ab,
                    agretopicity=agr,
                    foreignness=for_val,
                )
                context = MeasurementContext(
                    estimate_type="fitted",
                    score_semantics="wells2020-tesla-rule",
                    class_label="immunogenic" if tesla_res.immunogenic else "non_immunogenic",
                    detail=(
                        f"TESLA rule: presented={tesla_res.presented}, "
                        f"recognized={tesla_res.recognized}"
                    ),
                )
                preds.append(Prediction(
                    kind=Kind.immunogenicity,
                    score=1.0 if tesla_res.immunogenic else 0.0,
                    peptide=mut,
                    allele=allele,
                    predictor_name=self.prediction_method_name,
                    predictor_version=self.predictor_version,
                    measurement_context=context,
                ))
            results.append(PeptideResult(preds=tuple(preds)))
        return results

    def predict_pairs(
            self,
            mut_peptides: Iterable[str],
            ref_peptides: Iterable[str],
            abundances: Iterable[float]) -> list[PeptideResult]:
        """Alias for :meth:`predict` accepting explicit mutant/reference/abundance sequences."""
        return self.predict(
            mut_peptides,
            reference_peptides=ref_peptides,
            abundances=abundances,
        )
