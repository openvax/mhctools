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
import math
from numbers import Real
from typing import Iterable

import pandas as pd

from .foreignness import IEDBForeignness
from .pred import Kind, MeasurementContext, PeptideResult, Prediction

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
    if isinstance(value, bool) or not isinstance(value, Real):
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


class TESLAClassifier:
    """Composable Wells et al. 2020 TESLA presentation + recognition classifier.

    Can be used purely on precomputed feature tables (:meth:`score_features`,
    :meth:`score_dataframe`) or wired directly to ``mhctools`` binding,
    stability, and :class:`~mhctools.IEDBForeignness` predictors via
    :meth:`predict_pairs`.
    """

    predictor_version = "wells2020-tesla-v1"

    def __init__(
            self,
            affinity_predictor=None,
            stability_predictor=None,
            foreignness_predictor: IEDBForeignness | None = None,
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
        for raw_aff, raw_stab, raw_ab, raw_agr, raw_for in zip(
                aff_vals, stab_vals, ab_vals, agr_vals, for_vals):
            agr = None if raw_agr is None or pd.isna(raw_agr) else float(raw_agr)
            for_val = None if raw_for is None or pd.isna(raw_for) else float(raw_for)
            res = self.score_features(
                affinity=float(raw_aff),
                stability=float(raw_stab),
                abundance=float(raw_ab),
                agretopicity=agr,
                foreignness=for_val,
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
    def _extract_value_map(predictor, peptides, kind_name):
        unique = list(dict.fromkeys(peptides))
        if hasattr(predictor, "predict"):
            results = predictor.predict(unique)
            values = {}
            for pep, res in zip(unique, results):
                if kind_name == "affinity":
                    best = getattr(res, "best_affinity", None)
                    if callable(best):
                        best = best()
                    if best is not None and best.value is not None:
                        values[pep] = float(best.value)
                        continue
                else:
                    matching = [p for p in res.preds if p.kind == Kind.pMHC_stability]
                    if matching:
                        best_stab = max(
                            matching,
                            key=lambda p: p.value if p.value is not None else p.score,
                        )
                        values[pep] = float(
                            best_stab.value if best_stab.value is not None else best_stab.score)
                        continue
                raise ValueError(
                    f"Predictor did not return {kind_name} for {pep!r}")
            return values
        preds = predictor.predict_peptides(unique)
        by_pep: dict[str, list[float]] = {}
        for pred in preds:
            val = float(pred.affinity) if kind_name == "affinity" else float(pred.score)
            by_pep.setdefault(pred.peptide, []).append(val)
        reducer = min if kind_name == "affinity" else max
        return {pep: reducer(by_pep[pep]) for pep in unique}

    def predict_pairs(
            self,
            mut_peptides: Iterable[str],
            ref_peptides: Iterable[str],
            abundances: Iterable[float]) -> list[PeptideResult]:
        """Run end-to-end TESLA classification using wired ``mhctools`` predictors."""
        muts = [str(p).strip().upper() for p in mut_peptides]
        refs = [str(p).strip().upper() for p in ref_peptides]
        ab_list: list[float] = []
        for idx, raw_ab in enumerate(abundances):
            validated = _validate_nonneg_float(raw_ab, f"abundances[{idx}]")
            assert validated is not None
            ab_list.append(validated)
        if not (len(muts) == len(refs) == len(ab_list)):
            raise ValueError(
                "mut_peptides, ref_peptides, and abundances must have equal length")
        if not muts:
            return []
        if self.affinity_predictor is None or self.stability_predictor is None:
            raise ValueError(
                "TESLAClassifier requires affinity_predictor and stability_predictor "
                "for predict_pairs(); use score_features() for precomputed values")

        aff_map = self._extract_value_map(
            self.affinity_predictor, muts + refs, "affinity")
        stab_map = self._extract_value_map(
            self.stability_predictor, muts, "stability")
        foreignness_vals: list[float | None]
        if self.foreignness_predictor is not None:
            f_results = self.foreignness_predictor.predict(muts)
            foreignness_vals = [float(r.preds[0].score) for r in f_results]
        else:
            foreignness_vals = [None] * len(muts)

        results = []
        for mut, ref, ab, for_val in zip(muts, refs, ab_list, foreignness_vals):
            agr = tesla_agretopicity(aff_map[mut], aff_map[ref])
            tesla_res = self.score_features(
                affinity=aff_map[mut],
                stability=stab_map[mut],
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
            results.append(PeptideResult(preds=(Prediction(
                kind=Kind.immunogenicity,
                score=1.0 if tesla_res.immunogenic else 0.0,
                peptide=mut,
                predictor_name="tesla",
                predictor_version=self.predictor_version,
                measurement_context=context,
            ),)))
        return results
