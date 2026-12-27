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

"""Aggregate per-bond ``CleavageResult`` models into peptide-level predictions.

Bridges per-bond quantitative cleavage predictors (such as :class:`PhageScout`,
:class:`ITCellCleavage`, :class:`DPP4qPISA`, or any calibrated
:class:`BondCleavageCalibration`) onto the uniform peptide-level
:class:`PeptideResult` / :func:`annotate_table` API.

Scientific guardrails
---------------------
- Probability formulas such as ``p(C) * (1 - max(internal))`` or
  ``p(N) * p(C) * (1 - max(internal))`` require calibrated bond probabilities
  (via :class:`BondCleavageCalibration` or a cleavage model whose native units
  are probabilities). Requesting a probability formula on uncalibrated log2
  enrichment or depletion scores raises ``ValueError``.
- Uncalibrated quantitative models support explicit native-scale aggregations
  (``"cterm"``, ``"nterm"``, ``"max_internal"``, ``"mean_internal"``,
  ``"cterm_minus_max_internal"``, ``"nterm_cterm_minus_max_internal"``).
- Motif rules (``required`` / ``preferred`` / ``permissive``) and whole-substrate
  reference lookups are rejected; they never produce numerical peptide scores.
- Unassessed or out-of-domain bonds are never silently replaced with ``0.0``;
  when a required bond cannot be evaluated, an explicit abstained
  :class:`Prediction` (``score=None``, ``status="out_of_domain"`` or
  ``"unsupported"``) is emitted.
"""

from __future__ import annotations

from collections import defaultdict
from typing import Callable, Optional

from .base_predictor import (
    DEFAULT_CLASS_I_PEPTIDE_LENGTHS,
    _check_flank_inputs,
    _normalize_sequence_dict,
    _peptide_contexts,
)
from .cleavage import CleavageResult
from .cleavage_calibration import BondAssayDomain, BondCleavageCalibration
from .pred import (
    Kind,
    MeasurementContext,
    PeptideResult,
    Prediction,
    canonical_kind,
    peptide_results_dataframe,
)
from .processing_predictor import SCORING_MODES
from .wrapper_base import NewModelPredictorMixin


def native_score_cterm(c_term, n_term, internal):
    """Native cleavage score at the C-terminal boundary bond."""
    return c_term


def native_score_nterm(c_term, n_term, internal):
    """Native cleavage score at the N-terminal boundary bond."""
    return n_term


def native_score_max_internal(c_term, n_term, internal):
    """Maximum native cleavage score across internal peptide bonds."""
    return max(internal)


def native_score_mean_internal(c_term, n_term, internal):
    """Mean native cleavage score across internal peptide bonds."""
    return sum(internal) / len(internal)


def native_score_cterm_minus_max_internal(c_term, n_term, internal):
    """Log-ratio contrast ``score(C-term) - max(score(internal))``."""
    return c_term - max(internal)


def native_score_nterm_cterm_minus_max_internal(c_term, n_term, internal):
    """Boundary contrast ``mean(N-term, C-term) - max(score(internal))``.

    Reduces to ``score(C-term) - max(score(internal))`` when ``n_term`` is
    ``None`` (peptide starts at position 0).
    """
    boundary = c_term if n_term is None else 0.5 * (n_term + c_term)
    return boundary - max(internal)


NATIVE_CLEAVAGE_SCORING_MODES: dict[str, Callable] = {
    "cterm": native_score_cterm,
    "nterm": native_score_nterm,
    "max_internal": native_score_max_internal,
    "mean_internal": native_score_mean_internal,
    "cterm_minus_max_internal": native_score_cterm_minus_max_internal,
    "nterm_cterm_minus_max_internal": native_score_nterm_cterm_minus_max_internal,
}

# Which bond roles each named scoring mode requires:
# (requires_c_term, requires_n_term_always, uses_n_term_when_flanked, requires_internal)
_MODE_REQUIREMENTS: dict[str, tuple[bool, bool, bool, bool]] = {
    "cterm": (True, False, False, False),
    "nterm": (False, True, True, False),
    "nterm_cterm": (True, False, True, False),
    "cterm_max_internal": (True, False, False, True),
    "cterm_mean_internal": (True, False, False, True),
    "nterm_cterm_max_internal": (True, False, True, True),
    "nterm_cterm_mean_internal": (True, False, True, True),
    "nterm_cterm_product_max_internal": (True, False, True, True),
    "internal_survival": (False, False, False, True),
    "max_internal": (False, False, False, True),
    "mean_internal": (False, False, False, True),
    "cterm_minus_max_internal": (True, False, False, True),
    "nterm_cterm_minus_max_internal": (True, False, True, True),
}

_PROBABILITY_ONLY_MODES = frozenset(SCORING_MODES) - {"cterm"}
_PROBABILITY_UNIT_KEYWORDS = ("probability", "cleavage_fraction", "cleaved_fraction")


def is_probability_cleavage_model(model) -> bool:
    """Return True if a ``CleavageModel`` declares native [0, 1] probability units."""
    units = getattr(model, "score_units", None)
    if not units:
        return False
    lowered = str(units).lower()
    return any(keyword in lowered for keyword in _PROBABILITY_UNIT_KEYWORDS)


def infer_cleavage_kind(model) -> str:
    """Infer the canonical ``Kind`` for a per-bond ``CleavageModel``."""
    compartments = {str(c).lower() for c in getattr(model, "compartments", ())}
    if compartments & {"endolysosome", "lysosome", "endosome"}:
        return Kind.endolysosomal_cleavage
    enzyme = str(getattr(model, "enzyme", "")).lower()
    name = str(getattr(model, "name", "")).lower()
    if "proteasome" in enzyme or "proteasome" in name:
        return Kind.proteasome_cleavage
    return Kind.antigen_processing


def _resolve_mode(scoring, *, calibrated_or_prob: bool):
    if scoring is None:
        mode_name = (
            "cterm_max_internal"
            if calibrated_or_prob else "cterm_minus_max_internal"
        )
        fn = (
            SCORING_MODES[mode_name]
            if calibrated_or_prob else NATIVE_CLEAVAGE_SCORING_MODES[mode_name]
        )
        return mode_name, fn
    if callable(scoring):
        return getattr(scoring, "__name__", "custom"), scoring
    if not isinstance(scoring, str):
        raise TypeError(
            f"scoring must be a string mode, callable, or None; got {type(scoring).__name__}")
    if calibrated_or_prob:
        if scoring in SCORING_MODES:
            return scoring, SCORING_MODES[scoring]
        if scoring in NATIVE_CLEAVAGE_SCORING_MODES:
            return scoring, NATIVE_CLEAVAGE_SCORING_MODES[scoring]
        raise ValueError(
            f"Unknown cleavage scoring mode {scoring!r}; choose from "
            f"{sorted(set(SCORING_MODES) | set(NATIVE_CLEAVAGE_SCORING_MODES))}")
    if scoring in _PROBABILITY_ONLY_MODES:
        raise ValueError(
            f"Scoring mode {scoring!r} requires calibrated [0, 1] bond cleavage "
            f"probabilities (supply calibration=BondCleavageCalibration(...)); "
            f"uncalibrated native scores support "
            f"{sorted(NATIVE_CLEAVAGE_SCORING_MODES)}")
    if scoring in NATIVE_CLEAVAGE_SCORING_MODES:
        return scoring, NATIVE_CLEAVAGE_SCORING_MODES[scoring]
    raise ValueError(
        f"Unknown native cleavage scoring mode {scoring!r}; choose from "
        f"{sorted(NATIVE_CLEAVAGE_SCORING_MODES)}")


def aggregate_bond_cleavage(
        result: CleavageResult,
        peptide_start: int,
        peptide_length: int,
        *,
        scoring=None,
        calibration: Optional[BondCleavageCalibration] = None,
        domain: Optional[BondAssayDomain] = None,
        kind: Optional[str] = None,
        source_sequence_name: Optional[str] = None,
        offset: int = 0,
        n_flank: Optional[str] = None,
        c_flank: Optional[str] = None,
        _site_scores: Optional[dict[int, float]] = None,
) -> Prediction:
    """Aggregate one per-bond :class:`CleavageResult` into a peptide-level :class:`Prediction`.

    Given a cleavage result computed over ``full_sequence`` (for example
    ``n_flank + peptide + c_flank`` or a full protein), extracts:

    - **N-terminal boundary bond** ``bond = peptide_start`` (when ``peptide_start > 0``)
    - **Internal bonds** ``bonds = peptide_start + 1 .. peptide_start + peptide_length - 1``
    - **C-terminal boundary bond** ``bond = peptide_start + peptide_length``
      (when ``peptide_start + peptide_length < len(full_sequence)``)

    and aggregates them according to ``scoring`` (and optional ``calibration``).

    Parameters
    ----------
    result : CleavageResult
        Per-bond cleavage evidence for the enclosing sequence.
    peptide_start : int
        0-based start index of the target peptide inside ``result.peptide.sequence``.
    peptide_length : int
        Length of the target peptide (must be ``>= 2``).
    scoring : str or callable, optional
        Named scoring mode or callable ``(c_term, n_term, internal) -> float``.
        Defaults to ``"cterm_max_internal"`` when calibrated or native-probability,
        and ``"cterm_minus_max_internal"`` for uncalibrated native scores.
    calibration : BondCleavageCalibration, optional
        Optional assay-matched calibration converting native bond scores into
        ``[0, 1]`` cleavage fractions with strict out-of-domain abstention.
    domain : BondAssayDomain, optional
        Optional requested assay domain verified against ``calibration.domain``.
    kind : str, optional
        Override the emitted :class:`Kind` (defaults to inferred kind from
        ``result.model``).
    source_sequence_name : str, optional
        Optional source protein name recorded on the emitted :class:`Prediction`.
    offset : int
        0-based peptide offset in the source sequence (default ``0``).
    n_flank, c_flank : str, optional
        Optional flanking strings recorded on the emitted :class:`Prediction`.
        If omitted, derived from ``result.peptide.sequence``.

    Returns
    -------
    Prediction
        Peptide-level prediction carrying an explicit :class:`MeasurementContext`
        (and ``score=None`` with ``status="out_of_domain"`` or ``"unsupported"``
        whenever a required bond cannot be honestly assessed).
    """
    if not isinstance(result, CleavageResult):
        raise TypeError(f"Expected CleavageResult, got {type(result).__name__}")
    if result.model.evidence != "quantitative_model":
        raise ValueError(
            f"Cannot aggregate {result.model.evidence!r} evidence "
            f"({result.model.name}): motif rules and substrate references "
            f"are not numerical bond cleavage scores")
    full_seq = result.peptide.sequence
    if peptide_start < 0 or peptide_length < 2 or peptide_start + peptide_length > len(full_seq):
        raise ValueError(
            f"Invalid peptide slice start={peptide_start}, length={peptide_length} "
            f"for sequence of length {len(full_seq)}")

    calibrated_or_prob = (
        calibration is not None or is_probability_cleavage_model(result.model)
    )
    mode_name, score_fn = _resolve_mode(scoring, calibrated_or_prob=calibrated_or_prob)

    peptide_seq = full_seq[peptide_start:peptide_start + peptide_length]
    rec_n_flank = full_seq[:peptide_start] if n_flank is None else n_flank
    rec_c_flank = full_seq[peptide_start + peptide_length:] if c_flank is None else c_flank
    pred_kind = canonical_kind(kind) if kind is not None else infer_cleavage_kind(result.model)
    estimate_type = "fitted" if calibration is not None else "ml_predicted"
    semantics_prefix = "calibrated-bond-cleavage" if calibration is not None else "native-bond-cleavage"
    score_semantics = f"{semantics_prefix}:{mode_name}"
    predictor_version = result.model.version
    if calibration is not None:
        predictor_version = f"{result.model.version}+cal:{calibration.domain.endpoint}"

    def _abstain(status: str, reason: str) -> Prediction:
        return Prediction(
            kind=pred_kind,
            score=None,
            peptide=peptide_seq,
            n_flank=rec_n_flank,
            c_flank=rec_c_flank,
            source_sequence_name=source_sequence_name,
            offset=offset,
            predictor_name=result.model.name,
            predictor_version=predictor_version,
            **result.model.model_identity().identity_fields(),
            measurement_context=MeasurementContext(
                estimate_type=estimate_type,
                status=status,
                matrix=calibration.domain.matrix if calibration is not None else None,
                score_semantics=score_semantics,
                detail=reason,
            ),
        )

    if result.unsupported_reason:
        return _abstain("unsupported", result.unsupported_reason)

    if calibration is not None and result.model.name != calibration.model_name:
        raise ValueError(
            f"CleavageResult is from model {result.model.name!r}, but "
            f"calibration was fit for {calibration.model_name!r}")

    site_scores = (
        _site_scores
        if _site_scores is not None else {
            site.bond: float(site.score)
            for site in result.sites
            if site.status == "scored" and site.score is not None
        }
    )

    n_bond = peptide_start if peptide_start > 0 else None
    c_bond = (
        peptide_start + peptide_length
        if peptide_start + peptide_length < len(full_seq) else None
    )
    internal_bonds = list(range(peptide_start + 1, peptide_start + peptide_length))

    def _eval_bond(bond: int) -> tuple[Optional[float], Optional[str], str]:
        """Return ``(value, reason, status)`` for one bond."""
        if bond not in site_scores:
            return (
                None,
                f"Model {result.model.name!r} did not score bond {bond}",
                "unsupported",
            )
        raw = site_scores[bond]
        if calibration is None:
            return raw, None, "available"
        cal_out = calibration.predict_bond_fraction(
            result.peptide, bond, raw, domain=domain)
        if cal_out["status"] != "calibrated_assay_estimate":
            return None, cal_out.get("reason", "Outside calibration domain"), "out_of_domain"
        return float(cal_out["cleaved_fraction"]), None, "available"

    req_c, req_n_always, uses_n_when_flanked, req_internal = _MODE_REQUIREMENTS.get(
        mode_name, (False, False, False, False))

    # Evaluate C-terminal boundary bond
    c_val: Optional[float] = None
    if c_bond is not None:
        c_val, c_reason, c_status = _eval_bond(c_bond)
        if c_val is None and req_c:
            return _abstain(c_status, f"C-terminal boundary bond {c_bond}: {c_reason}")
    elif req_c:
        return _abstain(
            "unsupported",
            f"Scoring mode {mode_name!r} requires a C-terminal flanking sequence "
            f"to evaluate the C-terminal boundary bond",
        )

    # Evaluate N-terminal boundary bond
    n_val: Optional[float] = None
    if n_bond is not None:
        n_val, n_reason, n_status = _eval_bond(n_bond)
        if n_val is None and (req_n_always or uses_n_when_flanked):
            return _abstain(n_status, f"N-terminal boundary bond {n_bond}: {n_reason}")
    elif req_n_always:
        return _abstain(
            "unsupported",
            f"Scoring mode {mode_name!r} requires an N-terminal flanking sequence "
            f"to evaluate the N-terminal boundary bond",
        )

    # Evaluate internal bonds
    internal_vals: list[float] = []
    for bond in internal_bonds:
        val, reason, status = _eval_bond(bond)
        if val is None:
            if calibration is not None and req_internal and status == "out_of_domain":
                return _abstain(
                    "out_of_domain",
                    f"Internal bond {bond}: {reason}",
                )
            continue
        internal_vals.append(val)

    if req_internal and not internal_vals:
        return _abstain(
            "unsupported",
            f"Model {result.model.name!r} assessed no internal bonds inside {peptide_seq!r}",
        )

    aggregated = score_fn(c_val, n_val, internal_vals)
    if aggregated is None:
        return _abstain(
            "unsupported",
            f"Scoring callable {mode_name!r} abstained for {peptide_seq!r}",
        )

    return Prediction(
        kind=pred_kind,
        score=float(aggregated),
        peptide=peptide_seq,
        n_flank=rec_n_flank,
        c_flank=rec_c_flank,
        source_sequence_name=source_sequence_name,
        offset=offset,
        predictor_name=result.model.name,
        predictor_version=predictor_version,
        **result.model.model_identity().identity_fields(),
        measurement_context=MeasurementContext(
            estimate_type=estimate_type,
            status="available",
            matrix=calibration.domain.matrix if calibration is not None else None,
            score_semantics=score_semantics,
            detail=(
                f"Aggregated {result.model.name} per-bond cleavage "
                f"(mode={mode_name}, n_internal_assessed={len(internal_vals)}/{len(internal_bonds)})"
            ),
        ),
    )


class CleavagePeptidePredictor(NewModelPredictorMixin):
    """Wrap any per-bond quantitative cleavage model as a peptide-level predictor.

    Turns a singular per-bond cleavage predictor (returning :class:`CleavageResult`,
    such as :class:`PhageScout`, :class:`ITCellCleavage`, or :class:`DPP4qPISA`),
    optionally paired with a :class:`BondCleavageCalibration`, into a standard
    ``mhctools`` peptide-level predictor supporting ``predict()``,
    ``predict_dataframe()``, ``predict_proteins()``, ``kind_support()``, and
    direct use inside :func:`annotate_table` or :func:`merge_peptide_results`.

    Parameters
    ----------
    cleavage_model : object
        Per-bond predictor with a ``predict(sequence) -> CleavageResult`` method
        and ``model.evidence == "quantitative_model"``.
    scoring : str or callable, optional
        Aggregation mode combining ``(c_term, n_term, internal)`` into one
        peptide-level score. Calibrated or native-probability models support all
        :data:`mhctools.processing_predictor.SCORING_MODES` (default
        ``"cterm_max_internal"`` = ``p(C) * (1 - max(internal))``) plus
        ``"nterm_cterm_product_max_internal"`` and ``"internal_survival"``.
        Uncalibrated native models support :data:`NATIVE_CLEAVAGE_SCORING_MODES`
        (default ``"cterm_minus_max_internal"``).
    calibration : BondCleavageCalibration, optional
        Optional assay-matched bond calibration mapping native scores into
        ``[0, 1]`` cleavage fractions with strict out-of-domain abstention.
    domain : BondAssayDomain, optional
        Optional requested assay domain passed to ``calibration``.
    kind : str, optional
        Override emitted :class:`Kind` (defaults to inferred kind from the
        wrapped model's compartment/enzyme metadata).
    default_peptide_lengths : list of int or int, optional
        Default peptide lengths for :meth:`predict_proteins` (default ``[8, 9, 10, 11, 12]``).
    """

    uses_flanking_sequences = True

    def __init__(
            self,
            cleavage_model,
            *,
            scoring=None,
            calibration: Optional[BondCleavageCalibration] = None,
            domain: Optional[BondAssayDomain] = None,
            kind: Optional[str] = None,
            default_peptide_lengths=None):
        if not callable(getattr(cleavage_model, "predict", None)):
            raise TypeError(
                "cleavage_model must implement predict(sequence) -> CleavageResult")
        model_meta = getattr(cleavage_model, "model", None)
        if model_meta is not None and getattr(model_meta, "evidence", None) != "quantitative_model":
            raise ValueError(
                f"CleavagePeptidePredictor requires a quantitative_model; "
                f"got evidence={model_meta.evidence!r} ({model_meta.name})")
        if calibration is not None and not isinstance(calibration, BondCleavageCalibration):
            raise TypeError("calibration must be a BondCleavageCalibration or None")
        if (calibration is not None and model_meta is not None
                and model_meta.name != calibration.model_name):
            raise ValueError(
                f"cleavage_model {model_meta.name!r} does not match calibration "
                f"model_name {calibration.model_name!r}")

        calibrated_or_prob = (
            calibration is not None
            or (model_meta is not None and is_probability_cleavage_model(model_meta))
        )
        mode_name, _ = _resolve_mode(scoring, calibrated_or_prob=calibrated_or_prob)

        if default_peptide_lengths is None:
            default_peptide_lengths = list(DEFAULT_CLASS_I_PEPTIDE_LENGTHS)
        elif isinstance(default_peptide_lengths, int):
            default_peptide_lengths = [default_peptide_lengths]

        self.cleavage_model = cleavage_model
        self.scoring = scoring
        self.scoring_mode_name = mode_name
        self.calibration = calibration
        self.domain = domain
        self.default_peptide_lengths = list(default_peptide_lengths)
        if kind is not None:
            self.kind = canonical_kind(kind)
        elif model_meta is not None:
            self.kind = infer_cleavage_kind(model_meta)
        else:
            self.kind = Kind.antigen_processing

    @property
    def prediction_method_name(self) -> str:
        """Stable predictor identifier derived from the wrapped cleavage model."""
        model_meta = getattr(self.cleavage_model, "model", None)
        if model_meta is not None and getattr(model_meta, "name", None):
            return str(model_meta.name)
        return self.cleavage_model.__class__.__name__.lower()

    def __str__(self) -> str:
        model_name = getattr(
            getattr(self.cleavage_model, "model", None),
            "name",
            self.cleavage_model.__class__.__name__,
        )
        return (
            f"CleavagePeptidePredictor(model={model_name!r}, "
            f"scoring={self.scoring_mode_name!r}, "
            f"calibrated={self.calibration is not None})"
        )

    def kind_support(self) -> dict[str, dict[str, str]]:
        """Return supported prediction kind metadata."""
        return {
            self.kind: {
                "mhc_dependence": "none",
                "mhc_class": "none",
            },
        }

    def predict(self, peptides, n_flanks=None, c_flanks=None) -> list[PeptideResult]:
        """Predict aggregated peptide-level cleavage scores.

        Parameters
        ----------
        peptides : str or iterable of str
            Target peptide sequences.
        n_flanks, c_flanks : str or iterable of str, optional
            Optional N-terminal and C-terminal flanking sequences aligned with
            ``peptides``. Supplying ``c_flanks`` is required for modes that
            evaluate the C-terminal boundary bond.

        Returns
        -------
        list of PeptideResult
            One :class:`PeptideResult` per input peptide.
        """
        peptide_list, n_flank_list, c_flank_list = _check_flank_inputs(
            peptides, n_flanks, c_flanks)
        if not peptide_list:
            return []

        full_seqs = []
        for idx, peptide in enumerate(peptide_list):
            nf = n_flank_list[idx] if n_flank_list is not None else ""
            cf = c_flank_list[idx] if c_flank_list is not None else ""
            full_seqs.append((nf, peptide, cf, nf + peptide + cf))

        unique_seqs = list(dict.fromkeys(item[3] for item in full_seqs))
        batch_fn = getattr(self.cleavage_model, "predict_many", None)
        if callable(batch_fn):
            batch_res = list(batch_fn(unique_seqs))
            cache = dict(zip(unique_seqs, batch_res, strict=True))
        else:
            cache = {seq: self.cleavage_model.predict(seq) for seq in unique_seqs}
        scores_by_seq = {
            seq: {
                site.bond: float(site.score)
                for site in res.sites
                if site.status == "scored" and site.score is not None
            }
            for seq, res in cache.items()
        }

        results: list[PeptideResult] = []
        for nf, peptide, cf, full_seq in full_seqs:
            pred = aggregate_bond_cleavage(
                cache[full_seq],
                peptide_start=len(nf),
                peptide_length=len(peptide),
                scoring=self.scoring,
                calibration=self.calibration,
                domain=self.domain,
                kind=self.kind,
                n_flank=nf,
                c_flank=cf,
                _site_scores=scores_by_seq[full_seq],
            )
            results.append(PeptideResult(preds=(pred,)))
        return results

    def predict_proteins(
            self,
            sequence_dict,
            peptide_lengths=None,
            flank_length: int = 0) -> dict[str, list[PeptideResult]]:
        """Evaluate full proteins once per sequence and aggregate every peptide window.

        Parameters
        ----------
        sequence_dict : dict or str
            Mapping of sequence name -> protein sequence (or a single string).
        peptide_lengths : int or list of int, optional
            Peptide lengths to scan (defaults to ``self.default_peptide_lengths``).
        flank_length : int
            Number of flanking residues to record on each emitted :class:`Prediction`
            (default ``0``). The underlying cleavage model always sees the full
            protein sequence.

        Returns
        -------
        dict of str -> list of PeptideResult
            Per-protein list of peptide cleavage results in window order.
        """
        sequence_dict = _normalize_sequence_dict(sequence_dict)
        if peptide_lengths is None:
            peptide_lengths = self.default_peptide_lengths
        elif isinstance(peptide_lengths, int):
            peptide_lengths = [peptide_lengths]
        if not peptide_lengths:
            raise ValueError("peptide_lengths must be a non-empty list of ints")

        unique_seqs = list(dict.fromkeys(sequence_dict.values()))
        batch_fn = getattr(self.cleavage_model, "predict_many", None)
        if callable(batch_fn):
            cleavage_by_seq = dict(zip(unique_seqs, batch_fn(unique_seqs), strict=True))
        else:
            cleavage_by_seq = {seq: self.cleavage_model.predict(seq) for seq in unique_seqs}
        site_scores_by_seq = {
            seq: {
                site.bond: float(site.score)
                for site in res.sites
                if site.status == "scored" and site.score is not None
            }
            for seq, res in cleavage_by_seq.items()
        }

        results: dict[str, list[PeptideResult]] = defaultdict(list)
        for context in _peptide_contexts(sequence_dict, peptide_lengths, flank_length):
            full_seq = sequence_dict[context.source_sequence_name]
            pred = aggregate_bond_cleavage(
                cleavage_by_seq[full_seq],
                peptide_start=context.offset,
                peptide_length=len(context.peptide),
                scoring=self.scoring,
                calibration=self.calibration,
                domain=self.domain,
                kind=self.kind,
                source_sequence_name=context.source_sequence_name,
                offset=context.offset,
                n_flank=context.n_flank,
                c_flank=context.c_flank,
                _site_scores=site_scores_by_seq[full_seq],
            )
            results[context.source_sequence_name].append(
                PeptideResult(preds=(pred,)))
        return dict(results)

    def predict_proteins_dataframe(
            self,
            sequence_dict,
            peptide_lengths=None,
            flank_length: int = 0,
            sample_name: str = ""):
        """``predict_proteins()`` flattened to a DataFrame."""
        results = self.predict_proteins(
            sequence_dict, peptide_lengths, flank_length)
        return peptide_results_dataframe(results, sample_name)
