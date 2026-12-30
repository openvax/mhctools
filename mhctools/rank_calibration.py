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

"""Reference-proteome ``%Rank`` calibration via the Probability Integral Transform.

Eluted-ligand probability models such as :class:`~mhctools.BigMHC_EL` and
:class:`~mhctools.CapHLA_EL` emit raw scores with allele-specific baseline
shifts and overconfident logits, while custom-sequence ``-hlaseq`` runs and
global-rank models lack per-allele percentile ranks.

This module maps raw higher-is-better scores onto a uniform ``[0, 100]``
per-allele percentile-rank scale (lower = stronger presentation, matching
NetMHCpan, MHCflurry, MHCPrime, and MixMHCpred) using empirical quantile knots
computed on random unlabeled human reference-proteome peptides (GRCh38).
"""

from __future__ import annotations

from bisect import bisect_left, bisect_right
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass, field
from functools import lru_cache
import json
import math
from pathlib import Path
from typing import Any

from datacache import fetch_file
import numpy as np

from ._resources import load_json_resource
from .allele_normalization import normalize_allele_name_or_raw

EL_CALIBRATION_RESOURCE_FILENAME = "el_rank_calibration.json"

DEFAULT_RANK_GRID: tuple[float, ...] = (
    0.0, 0.01, 0.02, 0.03, 0.05, 0.075, 0.1, 0.15, 0.2, 0.25,
    0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0,
    1.2, 1.4, 1.6, 1.8, 2.0, 2.5, 3.0, 3.5, 4.0, 4.5, 5.0,
    6.0, 7.0, 8.0, 9.0, 10.0, 12.0, 14.0, 16.0, 18.0, 20.0,
    25.0, 30.0, 35.0, 40.0, 45.0, 50.0, 60.0, 70.0, 80.0, 90.0,
    95.0, 99.0, 100.0,
)


@dataclass(frozen=True)
class AlleleRankTable:
    """Monotone score-to-percentile-rank lookup curve for one allele or pool.

    Parameters
    ----------
    rank_grid : tuple of float
        Strictly increasing percentile ranks in ``[0.0, 100.0]``.
    score_knots : tuple of float
        Non-increasing score thresholds corresponding to ``rank_grid``
        (``score_knots[0]`` is the strongest / 0% threshold; ``score_knots[-1]``
        is the weakest / 100% threshold).
    """

    rank_grid: tuple[float, ...]
    score_knots: tuple[float, ...]
    _asc_scores: tuple[float, ...] = ()
    _asc_ranks: tuple[float, ...] = ()

    def __post_init__(self):
        ranks = tuple(float(r) for r in self.rank_grid)
        knots = tuple(float(k) for k in self.score_knots)
        if len(ranks) < 2 or len(ranks) != len(knots):
            raise ValueError(
                "rank_grid and score_knots must have identical length >= 2")
        if any(not math.isfinite(r) or r < 0.0 or r > 100.0 for r in ranks):
            raise ValueError("rank_grid values must be finite numbers in [0, 100]")
        if any(ranks[i] >= ranks[i + 1] for i in range(len(ranks) - 1)):
            raise ValueError("rank_grid must be strictly increasing")
        if any(not math.isfinite(k) for k in knots):
            raise ValueError("score_knots must contain only finite numbers")
        if any(knots[i] < knots[i + 1] for i in range(len(knots) - 1)):
            raise ValueError("score_knots must be non-increasing (higher score = lower rank)")
        object.__setattr__(self, "rank_grid", ranks)
        object.__setattr__(self, "score_knots", knots)
        object.__setattr__(self, "_asc_scores", knots[::-1])
        object.__setattr__(self, "_asc_ranks", ranks[::-1])

    def score_to_percentile_rank(self, score: float) -> float:
        """Map one higher-is-better raw score to a percentile rank in ``[0, 100]``."""
        val = float(score)
        if not math.isfinite(val):
            raise ValueError(f"Expected finite score, got {score!r}")
        if val >= self.score_knots[0]:
            return self.rank_grid[0]
        if val <= self.score_knots[-1]:
            return self.rank_grid[-1]

        lo = bisect_left(self._asc_scores, val)
        hi = bisect_right(self._asc_scores, val)
        if lo < hi:
            # Exact match or flat plateau: return deterministic mid-rank.
            return 0.5 * (self._asc_ranks[lo] + self._asc_ranks[hi - 1])

        s_low = self._asc_scores[lo - 1]
        s_high = self._asc_scores[lo]
        r_low = self._asc_ranks[lo - 1]
        r_high = self._asc_ranks[lo]
        frac = (val - s_low) / (s_high - s_low)
        rank = r_low + frac * (r_high - r_low)
        return min(100.0, max(0.0, rank))


def build_allele_rank_table(
        scores: Sequence[float] | np.ndarray,
        *,
        rank_grid: Sequence[float] = DEFAULT_RANK_GRID) -> AlleleRankTable:
    """Compute an :class:`AlleleRankTable` from a reference-proteome score sample.

    Parameters
    ----------
    scores : sequence of float or ndarray
        Higher-is-better raw scores evaluated on random background peptides.
    rank_grid : sequence of float, optional
        Strictly increasing percentile ranks in ``[0, 100]``.

    Returns
    -------
    AlleleRankTable
    """
    arr = np.asarray(scores, dtype=np.float64).reshape(-1)
    arr = arr[np.isfinite(arr)]
    if arr.size == 0:
        raise ValueError("Cannot build rank table from empty or non-finite scores")
    grid = tuple(float(r) for r in rank_grid)
    probs = [(100.0 - r) / 100.0 for r in grid]
    knots = tuple(float(x) for x in np.quantile(arr, probs, method="linear"))
    return AlleleRankTable(rank_grid=grid, score_knots=knots)


@dataclass(frozen=True)
class RankCalibrator:
    """Per-allele reference-proteome ``%Rank`` calibrator for one predictor.

    Parameters
    ----------
    model_name : str
        Predictor identifier (e.g. ``"bigmhc_el"``, ``"caphla_el"``, ``"hlapollo"``).
    rank_grid : tuple of float
        Shared strictly increasing rank grid in ``[0, 100]``.
    alleles : mapping of str to AlleleRankTable
        Canonical normalized allele name -> :class:`AlleleRankTable`.
    pooled_fallback : AlleleRankTable, optional
        Fallback pan-allele table used when an allele is absent from ``alleles``.
    pooled_fallback_by_class : mapping of str to AlleleRankTable, optional
        Optional MHC-class-specific pooled fallbacks (e.g. ``{"I": ..., "II": ...}``).
    source : str, optional
        Human-readable provenance string describing the reference proteome sample.
    weights_version : str, optional
        Upstream predictor weights/revision identifier used to build this table.
    n_peptides_per_allele : int, optional
        Number of random reference peptides scored per allele.
    seed : int, optional
        Random seed used to sample the reference peptides.
    """

    model_name: str
    rank_grid: tuple[float, ...]
    alleles: Mapping[str, AlleleRankTable]
    pooled_fallback: AlleleRankTable | None = None
    pooled_fallback_by_class: Mapping[str, AlleleRankTable] = field(default_factory=dict)
    source: str = ""
    weights_version: str = ""
    n_peptides_per_allele: int | None = None
    seed: int | None = None

    def __post_init__(self):
        object.__setattr__(self, "rank_grid", tuple(float(r) for r in self.rank_grid))
        object.__setattr__(self, "alleles", dict(self.alleles))
        by_class = (
            dict(self.pooled_fallback_by_class)
            if isinstance(self.pooled_fallback_by_class, Mapping)
            else {}
        )
        object.__setattr__(self, "pooled_fallback_by_class", by_class)
        self.validate_rank_grid()

    def validate_rank_grid(self) -> None:
        """Require one shared grid because the file stores only the score knots per table."""
        for group, tables in (("alleles", self.alleles),
                              ("pooled_fallback_by_class", self.pooled_fallback_by_class)):
            for name, table in tables.items():
                if table.rank_grid != self.rank_grid:
                    raise ValueError(f"{group}[{name!r}] must use the calibrator's rank_grid")
        if self.pooled_fallback is not None and self.pooled_fallback.rank_grid != self.rank_grid:
            raise ValueError("pooled_fallback must use the calibrator's rank_grid")

    def table_for_allele(
            self,
            allele: str = "",
            *,
            mhc_class: str | None = None,
            strict_allele: bool = False) -> AlleleRankTable | None:
        """Look up the calibration curve for *allele*, falling back to pooled curves."""
        if allele:
            direct = self.alleles.get(allele)
            if direct is not None:
                return direct
            canonical = normalize_allele_name_or_raw(allele)
            if canonical != allele:
                normalized_hit = self.alleles.get(canonical)
                if normalized_hit is not None:
                    return normalized_hit
        if strict_allele:
            return None
        if mhc_class and mhc_class in self.pooled_fallback_by_class:
            return self.pooled_fallback_by_class[mhc_class]
        return self.pooled_fallback

    def percentile_rank(
            self,
            score: float | None,
            allele: str = "",
            *,
            mhc_class: str | None = None,
            strict_allele: bool = False) -> float | None:
        """Convert one raw score into a calibrated ``%Rank`` in ``[0, 100]``.

        Returns ``None`` when *score* is ``None``/non-finite or when no
        matching calibration curve is available.
        """
        if score is None:
            return None
        val = float(score)
        if not math.isfinite(val):
            return None
        table = self.table_for_allele(
            allele, mhc_class=mhc_class, strict_allele=strict_allele)
        if table is None:
            return None
        return table.score_to_percentile_rank(val)

    def to_dict(self) -> dict[str, Any]:
        """Serialize to a JSON-compatible dictionary."""
        # The table mappings can still be edited after construction.
        self.validate_rank_grid()
        model_entry: dict[str, Any] = {
            "weights_version": self.weights_version,
            "alleles": {
                allele: list(table.score_knots)
                for allele, table in self.alleles.items()
            },
        }
        if self.pooled_fallback is not None:
            model_entry["pooled_fallback"] = list(self.pooled_fallback.score_knots)
        if self.pooled_fallback_by_class:
            model_entry["pooled_fallback_by_class"] = {
                cls_key: list(table.score_knots)
                for cls_key, table in self.pooled_fallback_by_class.items()
            }
        return {
            "schema_version": 1,
            "source": self.source,
            "n_peptides_per_allele": self.n_peptides_per_allele,
            "seed": self.seed,
            "rank_grid": list(self.rank_grid),
            "models": {self.model_name: model_entry},
        }

    @classmethod
    def from_dict(
            cls,
            data: Mapping[str, Any],
            *,
            model_name: str | None = None) -> RankCalibrator:
        """Load one :class:`RankCalibrator` from a serialized calibration mapping."""
        rank_grid = tuple(float(r) for r in data["rank_grid"])
        models = data.get("models")
        if isinstance(models, Mapping):
            if model_name is None:
                if len(models) != 1:
                    raise ValueError(
                        "Calibration mapping contains multiple models %s; "
                        "pass model_name explicitly" % sorted(models))
                resolved_model_name = str(next(iter(models)))
            else:
                resolved_model_name = str(model_name)
            if resolved_model_name not in models:
                raise KeyError(
                    "Model %r not found in rank calibration; available: %s"
                    % (resolved_model_name, sorted(models)))
            entry = models[resolved_model_name]
        else:
            entry = data
            resolved_model_name = str(model_name or data.get("model_name", "custom"))

        alleles = {
            str(allele): AlleleRankTable(rank_grid=rank_grid, score_knots=knots)
            for allele, knots in entry.get("alleles", {}).items()
        }
        pooled = (
            AlleleRankTable(rank_grid=rank_grid, score_knots=entry["pooled_fallback"])
            if entry.get("pooled_fallback") is not None
            else None
        )
        pooled_by_class = {
            str(cls_key): AlleleRankTable(rank_grid=rank_grid, score_knots=knots)
            for cls_key, knots in entry.get("pooled_fallback_by_class", {}).items()
        }
        return cls(
            model_name=resolved_model_name,
            rank_grid=rank_grid,
            alleles=alleles,
            pooled_fallback=pooled,
            pooled_fallback_by_class=pooled_by_class,
            source=str(data.get("source", "")),
            weights_version=str(entry.get("weights_version", "")),
            n_peptides_per_allele=data.get("n_peptides_per_allele"),
            seed=data.get("seed"),
        )

    @classmethod
    def fit_from_scores(
            cls,
            scores_by_allele: Mapping[str, Sequence[float] | np.ndarray],
            *,
            model_name: str = "custom",
            rank_grid: Sequence[float] = DEFAULT_RANK_GRID,
            source: str = "",
            weights_version: str = "",
            seed: int | None = None,
            mhc_class_by_allele: Mapping[str, str] | None = None,
            include_pooled_fallback: bool = True) -> RankCalibrator:
        """Fit a :class:`RankCalibrator` directly from per-allele background scores.

        Parameters
        ----------
        scores_by_allele : mapping of str to sequence of float or ndarray
            Higher-is-better raw scores per allele evaluated on random
            reference-proteome peptides (e.g. ``BigMHC_EL``, ``CapHLA_EL``,
            ``HLApollo``, or ``NetMHCpan -hlaseq`` scores for unlisted human or
            non-human alleles).
        model_name : str, default "custom"
            Model label stored on the calibrator.
        rank_grid : sequence of float, default DEFAULT_RANK_GRID
            Strictly increasing percentile ranks in ``[0, 100]``.
        source : str, optional
            Provenance description of the reference background sample.
        weights_version : str, optional
            Upstream predictor weights/revision identifier.
        seed : int, optional
            Random seed used to sample the background peptides.
        mhc_class_by_allele : mapping of str to str, optional
            Optional mapping from allele name to MHC class (``"I"`` or ``"II"``)
            used to construct ``pooled_fallback_by_class``.
        include_pooled_fallback : bool, default True
            Whether to build a pooled pan-allele fallback table across all
            supplied scores.

        Returns
        -------
        RankCalibrator
        """
        if not scores_by_allele:
            raise ValueError("scores_by_allele must be non-empty")
        grid = tuple(float(r) for r in rank_grid)

        grouped: dict[str, list[np.ndarray]] = {}
        class_by_canonical: dict[str, str] = {}
        if mhc_class_by_allele is not None:
            for raw_allele, cls_label in mhc_class_by_allele.items():
                canonical = normalize_allele_name_or_raw(str(raw_allele))
                class_by_canonical[canonical] = str(cls_label)

        for raw_allele, raw_scores in scores_by_allele.items():
            canonical = normalize_allele_name_or_raw(str(raw_allele))
            arr = np.asarray(raw_scores, dtype=np.float64).reshape(-1)
            arr = arr[np.isfinite(arr)]
            if arr.size == 0:
                raise ValueError(
                    f"No finite scores provided for allele {raw_allele!r}"
                )
            grouped.setdefault(canonical, []).append(arr)

        merged_arrays = {
            allele: (chunks[0] if len(chunks) == 1 else np.concatenate(chunks))
            for allele, chunks in grouped.items()
        }
        tables = {
            allele: build_allele_rank_table(arr, rank_grid=grid)
            for allele, arr in merged_arrays.items()
        }
        pooled = (
            build_allele_rank_table(
                np.concatenate(list(merged_arrays.values())), rank_grid=grid
            )
            if include_pooled_fallback
            else None
        )
        by_class_arrays: dict[str, list[np.ndarray]] = {}
        for allele, arr in merged_arrays.items():
            cls_label = class_by_canonical.get(allele)
            if cls_label:
                by_class_arrays.setdefault(cls_label, []).append(arr)
        pooled_by_class = {
            cls_label: build_allele_rank_table(
                np.concatenate(chunks), rank_grid=grid
            )
            for cls_label, chunks in by_class_arrays.items()
        }
        counts = {int(arr.size) for arr in merged_arrays.values()}
        n_per_allele = next(iter(counts)) if len(counts) == 1 else None
        return cls(
            model_name=str(model_name),
            rank_grid=grid,
            alleles=tables,
            pooled_fallback=pooled,
            pooled_fallback_by_class=pooled_by_class,
            source=str(source),
            weights_version=str(weights_version),
            n_peptides_per_allele=n_per_allele,
            seed=seed,
        )


@lru_cache(maxsize=1)
def _load_bundled_el_calibration() -> dict[str, RankCalibrator]:
    payload = load_json_resource(EL_CALIBRATION_RESOURCE_FILENAME)
    return {
        model_name: RankCalibrator.from_dict(payload, model_name=model_name)
        for model_name in payload.get("models", {})
    }


def load_el_rank_calibration(
        path_or_url: str | Path | None = None) -> dict[str, RankCalibrator]:
    """Load bundled or external reference-proteome ``%Rank`` calibration tables.

    Parameters
    ----------
    path_or_url : str or Path, optional
        Local JSON file path or HTTP(S) URL (cached via ``datacache``). When
        omitted, loads mhctools' bundled GRCh38 calibration tables for
        ``bigmhc_el`` and ``caphla_el``.

    Returns
    -------
    dict of str to RankCalibrator
        Mapping from model name to :class:`RankCalibrator`.
    """
    if path_or_url is None:
        return dict(_load_bundled_el_calibration())

    raw = str(path_or_url)
    if raw.startswith(("http://", "https://")):
        local_path = Path(fetch_file(raw))
    else:
        local_path = Path(raw).expanduser()
    payload = json.loads(local_path.read_text(encoding="utf-8"))
    return {
        model_name: RankCalibrator.from_dict(payload, model_name=model_name)
        for model_name in payload.get("models", {})
    }


def resolve_rank_calibrator(
        model_name: str,
        rank_calibrator: RankCalibrator | Mapping[str, Any] | str | Path | bool | None = None,
) -> RankCalibrator | None:
    """Resolve a predictor's ``rank_calibrator`` argument into a :class:`RankCalibrator`.

    * ``None`` -> load the bundled calibrator for *model_name* (if present).
    * ``False`` -> disable rank calibration (returns ``None``).
    * ``True`` -> require and load the bundled calibrator for *model_name*.
    * :class:`RankCalibrator` -> return verbatim.
    * ``Mapping`` -> parse via :meth:`RankCalibrator.from_dict`.
    * ``str`` / :class:`Path` -> load JSON file or URL via :func:`load_el_rank_calibration`.
    """
    if rank_calibrator is False:
        return None
    if rank_calibrator is None or rank_calibrator is True:
        bundled = _load_bundled_el_calibration().get(model_name)
        if bundled is None and rank_calibrator is True:
            raise KeyError(f"No bundled rank calibrator registered for {model_name!r}")
        return bundled
    if isinstance(rank_calibrator, RankCalibrator):
        return rank_calibrator
    if isinstance(rank_calibrator, Mapping):
        return RankCalibrator.from_dict(rank_calibrator, model_name=model_name)
    if isinstance(rank_calibrator, (str, Path)):
        calibrators = load_el_rank_calibration(rank_calibrator)
        if model_name in calibrators:
            return calibrators[model_name]
        if len(calibrators) == 1:
            return next(iter(calibrators.values()))
        raise KeyError(
            f"Calibration file {rank_calibrator!r} lacks model {model_name!r}; "
            f"available: {sorted(calibrators)}")
    raise TypeError(
        "rank_calibrator must be None, bool, RankCalibrator, mapping, or path; "
        f"got {type(rank_calibrator).__name__}")


def calibrate_predictor_ranks(
        predictor: Any,
        reference_peptides: Iterable[str],
        *,
        kind: str | None = None,
        model_name: str = "",
        rank_grid: Sequence[float] = DEFAULT_RANK_GRID,
        source: str = "",
) -> RankCalibrator:
    """Build a :class:`RankCalibrator` by scoring *predictor* on random reference peptides.

    Useful for calibrating novel ``-hlaseq`` alleles, rare HLA alleles outside
    the bundled table, or external models such as HLApollo against a custom or
    species-specific proteome background.

    Parameters
    ----------
    predictor : object
        Any mhctools predictor implementing ``predict(peptides)`` returning
        :class:`~mhctools.PeptideResult` entries.
    reference_peptides : iterable of str
        Random background peptides drawn from the target reference proteome.
    kind : str, optional
        Prediction ``Kind`` to calibrate when the predictor emits multiple
        kinds (defaults to the first finite kind observed, preferring
        ``pMHC_presentation`` when present).
    model_name : str, optional
        Model name recorded on the returned calibrator.
    rank_grid : sequence of float, optional
        Strictly increasing percentile ranks in ``[0, 100]``.
    source : str, optional
        Provenance string describing *reference_peptides*.

    Returns
    -------
    RankCalibrator
    """
    peptides = list(reference_peptides)
    if not peptides:
        raise ValueError("reference_peptides must be non-empty")
    results = predictor.predict(peptides)

    scores_by_allele: dict[str, list[float]] = {}
    chosen_kind = kind
    if chosen_kind is None:
        observed_kinds = [
            pred.kind
            for result in results
            for pred in result.preds
            if pred.score is not None and math.isfinite(pred.score)
        ]
        if "pMHC_presentation" in observed_kinds:
            chosen_kind = "pMHC_presentation"
        elif observed_kinds:
            chosen_kind = observed_kinds[0]

    for result in results:
        for pred in result.preds:
            if chosen_kind is not None and pred.kind != chosen_kind:
                continue
            if pred.score is None or not math.isfinite(pred.score):
                continue
            scores_by_allele.setdefault(pred.allele, []).append(float(pred.score))

    if not scores_by_allele:
        raise ValueError(
            f"Predictor emitted no finite scores for calibration (kind={chosen_kind!r})")

    tables = {
        allele: build_allele_rank_table(vals, rank_grid=rank_grid)
        for allele, vals in scores_by_allele.items()
    }
    pooled_scores = [val for vals in scores_by_allele.values() for val in vals]
    pooled_table = build_allele_rank_table(pooled_scores, rank_grid=rank_grid)

    resolved_name = model_name or getattr(predictor, "__class__", type(predictor)).__name__.lower()
    return RankCalibrator(
        model_name=resolved_name,
        rank_grid=tuple(float(r) for r in rank_grid),
        alleles=tables,
        pooled_fallback=pooled_table,
        source=source or f"Calibrated on {len(peptides)} reference peptides",
        weights_version=str(getattr(predictor, "predictor_version", "") or ""),
        n_peptides_per_allele=len(peptides),
    )
