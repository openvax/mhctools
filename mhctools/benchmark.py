"""Assay-aware measurement evaluation and explicit provenance audits.

No unit conversion, homolog clustering, unreported-negative construction or
model training is performed. User-supplied family assignments are retained.
"""

from collections import Counter, defaultdict
from dataclasses import asdict, dataclass
from functools import lru_cache
import math
from typing import Optional, Tuple

from ._resources import load_json_resource
from .cleavage_calibration import LINEAR_CHEMISTRY_TERMINI


ENDPOINTS = frozenset((
    "site_cleavage", "substrate_depletion", "serum_half_life", "plasma_half_life",
    "whole_blood_half_life", "systemic_half_life", "systemic_clearance",
    "distribution_volume", "fluorescence_uptake", "cpp_classification",
    "cytosolic_delivery", "antigen_presentation"))


def _finite(value):
    return isinstance(value, (int, float)) and not isinstance(value, bool) and math.isfinite(value)


@dataclass(frozen=True)
class AssayMeasurement:
    """One source measurement; repetitions keep distinct measurement IDs.

    Chemistry is an exact descriptive identifier, independent of sequence.
    Unknown conditions must be explicit, rather than assumed physiological.
    """

    measurement_id: str
    source_measurement_id: str
    source: str
    dataset: str
    study: str
    assay: str
    sequence: str
    chemistry: str
    endpoint: str
    units: str
    species: str
    matrix: str
    value: Optional[float]
    split: str = "test"
    family: Optional[str] = None
    cell_type: Optional[str] = None
    enzyme: Optional[str] = None
    bond: Optional[int] = None
    censoring: str = "none"
    conditions: Tuple[Tuple[str, str], ...] = ()

    def __post_init__(self):
        for key in ("measurement_id", "source_measurement_id", "source", "dataset", "study",
                    "assay", "sequence", "chemistry", "units", "species", "matrix"):
            if not isinstance(getattr(self, key), str) or not getattr(self, key).strip():
                raise ValueError("Measurement requires explicit %s" % key)
        if not self.source.startswith(("https://", "http://")):
            raise ValueError("Measurement source must be a source URL")
        if self.endpoint not in ENDPOINTS:
            raise ValueError("Unknown measurement endpoint %r" % self.endpoint)
        if self.split not in ("train", "test", "reference"):
            raise ValueError("split must be train, test or reference")
        if self.censoring not in ("none", "less_than", "greater_than", "unknown"):
            raise ValueError("Unknown censoring status")
        if self.value is not None and not _finite(self.value):
            raise ValueError("Measurement value must be finite or None")
        if self.units == "binary" and self.value not in (0, 1, None):
            raise ValueError("Binary observations must be 0, 1 or None")
        if self.endpoint == "site_cleavage":
            if self.value not in (0, 1, None) or self.units != "binary":
                raise ValueError("Site cleavage requires binary observations or unknown")
            if (not isinstance(self.bond, int) or isinstance(self.bond, bool) or
                    not 1 <= self.bond < len(self.sequence) or not self.enzyme):
                raise ValueError("Site cleavage requires enzyme and an internal peptide bond")
        conditions = self.conditions.items() if isinstance(self.conditions, dict) else self.conditions
        conditions = tuple(sorted(tuple(pair) for pair in conditions))
        if any(len(p) != 2 or not all(isinstance(v, str) for v in p) for p in conditions):
            raise ValueError("Conditions must be string key/value pairs")
        if len(dict(conditions)) != len(conditions):
            raise ValueError("Duplicate condition keys")
        object.__setattr__(self, "conditions", conditions)


@dataclass(frozen=True)
class BenchmarkPrediction:
    """A prediction keyed to one exact measurement, with explicit output scale."""

    measurement_id: str
    model: str
    endpoint: str
    units: str
    value: Optional[float] = None
    status: str = "scored"
    scale: str = "native"
    reason: Optional[str] = None
    interval: Optional[Tuple[float, float]] = None
    interval_level: Optional[float] = None
    interval_target: Optional[str] = None

    def __post_init__(self):
        if not self.measurement_id or not self.model or self.endpoint not in ENDPOINTS:
            raise ValueError("Prediction requires measurement, model and known endpoint")
        if self.status not in ("scored", "unsupported", "failed", "not_assessed"):
            raise ValueError("Unknown prediction status")
        if self.scale not in ("native", "probability", "decision"):
            raise ValueError("Unknown prediction scale")
        if self.status == "scored":
            if self.value is None or not _finite(self.value):
                raise ValueError("Scored predictions require finite values")
            if self.scale == "probability" and not 0 <= self.value <= 1:
                raise ValueError("Probability must be within 0..1")
            if self.scale == "decision" and self.value not in (0, 1):
                raise ValueError("Decision must be 0 or 1")
        elif self.value is not None or not self.reason:
            raise ValueError("Unscored predictions require a reason and no value")
        if self.interval is not None:
            interval = tuple(self.interval)
            if (self.status != "scored" or len(interval) != 2 or
                    not all(_finite(v) for v in interval) or interval[0] > interval[1] or
                    self.interval_level is None or not _finite(self.interval_level) or
                    not 0 < self.interval_level < 1 or
                    self.interval_target != "individual_measurement"):
                raise ValueError("Intervals require ordered bounds, level and individual_measurement target")
            object.__setattr__(self, "interval", interval)
        elif self.interval_level is not None or self.interval_target is not None:
            raise ValueError("Interval metadata requires bounds")


@dataclass(frozen=True)
class ModelLineage:
    """Declared model training provenance; complete must be justified by source.

    Empty collections with unknown/partial provenance never establish absence
    of overlap. Families are externally curated, not guessed by this module.
    """

    model: str
    source: str
    provenance: str = "unknown"
    datasets: Tuple[str, ...] = ()
    studies: Tuple[str, ...] = ()
    assays: Tuple[str, ...] = ()
    sequences: Tuple[str, ...] = ()
    chemical_forms: Tuple[Tuple[str, str], ...] = ()
    families: Tuple[str, ...] = ()
    cell_types: Tuple[str, ...] = ()
    notes: str = ""

    def __post_init__(self):
        if self.provenance not in ("unknown", "partial", "complete"):
            raise ValueError("Unknown training provenance state")
        if not self.model or not self.source:
            raise ValueError("Lineage requires model and source")
        if self.provenance == "complete" and not (self.sequences and self.studies and self.families):
            raise ValueError("Complete lineage requires sequence, study and family inventories")
        for key in ("datasets", "studies", "assays", "sequences", "families", "cell_types"):
            object.__setattr__(self, key, tuple(getattr(self, key)))
        object.__setattr__(self, "chemical_forms", tuple(tuple(x) for x in self.chemical_forms))


def sequence_substring_overlap(
    sequence,
    reference_sequences,
    *,
    min_substring_length=7,
    window_size=8,
):
    """Return True if ``sequence`` shares substring or k-mer context with any distinct reference.

    Exact sequence identity is tracked separately under ``"sequence"`` overlap.
    This check catches partial containment (for example a 9-mer FRET substrate
    nested inside a 10-mer training sequence or a peptide nested inside a
    training protein, requiring the shorter sequence to have at least
    ``min_substring_length`` residues) and shared contiguous ``window_size``
    windows (matching P4-P4' cleavage octamers).

    Parameters
    ----------
    sequence : str
        Candidate peptide sequence.
    reference_sequences : Iterable of str
        Training or partition sequences to screen against.
    min_substring_length : int, optional
        Minimum length of the shorter sequence to trigger substring containment
        overlap (default ``7``).
    window_size : int, optional
        Contiguous k-mer length for shared window overlap (default ``8``).

    Returns
    -------
    bool
        ``True`` if any distinct reference sequence overlaps by containment or
        a shared ``window_size``-mer window.
    """
    if not sequence:
        return False
    seq_windows = (
        {sequence[i:i + window_size] for i in range(len(sequence) - window_size + 1)}
        if len(sequence) >= window_size
        else set()
    )
    for ref in reference_sequences:
        if not ref or ref == sequence:
            continue
        shorter = min(len(sequence), len(ref))
        if shorter >= min_substring_length and (sequence in ref or ref in sequence):
            return True
        if seq_windows and len(ref) >= window_size:
            for i in range(len(ref) - window_size + 1):
                if ref[i:i + window_size] in seq_windows:
                    return True
    return False


def binary_rank_metrics(truth, scores):
    """Compute tie-aware AUROC and non-interpolated average precision for binary labels.

    Parameters
    ----------
    truth : Iterable of int
        Binary ground-truth labels (``0`` or ``1``).
    scores : Iterable of float
        Finite native scores where higher values rank first.

    Returns
    -------
    dict or None
        Dictionary with ``auroc``, ``average_precision``, ``positive_count``,
        ``negative_count``, and ``scored_count``, or ``None`` if fewer than one
        positive or one negative observation is present.
    """
    groups = defaultdict(Counter)
    total = 0
    for label, score in zip(truth, scores, strict=True):
        if label not in (0, 1) or not _finite(score):
            raise ValueError("Ranking metrics require binary 0/1 labels and finite scores")
        groups[float(score)][bool(label)] += 1
        total += 1
    positives = sum(group[True] for group in groups.values())
    negatives = sum(group[False] for group in groups.values())
    if not positives or not negatives:
        return None
    tp = fp = 0
    wins = precision_sum = 0.0
    for score in sorted(groups, reverse=True):
        pos, neg = groups[score][True], groups[score][False]
        wins += neg * (tp + 0.5 * pos)
        tp += pos
        fp += neg
        precision_sum += pos * tp / (tp + fp)
    return {
        "auroc": wins / (positives * negatives),
        "average_precision": precision_sum / positives,
        "positive_count": positives,
        "negative_count": negatives,
        "scored_count": total,
    }


class _LineageIndex:
    """Pre-indexed overlap sets for one ModelLineage."""

    def __init__(self, lineage, min_substring_length=7, window_size=8):
        self.lineage = lineage
        self.datasets = frozenset(lineage.datasets)
        self.studies = frozenset(lineage.studies)
        self.assays = frozenset(lineage.assays)
        self.sequences = frozenset(s for s in lineage.sequences if s)
        self.families = frozenset(lineage.families)
        self.cell_types = frozenset(lineage.cell_types)
        self.chemical_forms = frozenset(lineage.chemical_forms)
        self.min_substring_length = min_substring_length
        self.window_size = window_size
        windows_by_kmer = {}
        short_refs = []
        long_refs = []
        for ref in self.sequences:
            n = len(ref)
            if min_substring_length <= n < window_size:
                short_refs.append(ref)
            elif n >= window_size:
                long_refs.append(ref)
                for i in range(n - window_size + 1):
                    kmer = ref[i:i + window_size]
                    owners = windows_by_kmer.get(kmer)
                    if owners is None:
                        windows_by_kmer[kmer] = (ref,)
                    elif len(owners) == 1 and owners[0] != ref:
                        windows_by_kmer[kmer] = (owners[0], ref)
        self._windows_by_kmer = windows_by_kmer
        self._short_refs = tuple(short_refs)
        self._all_min_refs = tuple(short_refs + long_refs)

    def has_substring_overlap(self, sequence):
        if not sequence or not self.sequences:
            return False
        w = self.window_size
        if len(sequence) >= w:
            if self._windows_by_kmer:
                for i in range(len(sequence) - w + 1):
                    owners = self._windows_by_kmer.get(sequence[i:i + w])
                    if owners is not None and (len(owners) > 1 or owners[0] != sequence):
                        return True
            for ref in self._short_refs:
                if ref in sequence:
                    return True
            return False
        if len(sequence) < self.min_substring_length:
            return False
        for ref in self._all_min_refs:
            if ref != sequence and (sequence in ref or ref in sequence):
                return True
        return False


def _overlaps(row, lineage):
    index = lineage if isinstance(lineage, _LineageIndex) else _LineageIndex(lineage)
    flags = []
    for attr, values in (("dataset", index.datasets), ("study", index.studies),
                         ("assay", index.assays), ("sequence", index.sequences),
                         ("family", index.families), ("cell_type", index.cell_types)):
        if getattr(row, attr) is not None and getattr(row, attr) in values:
            flags.append(attr)
    if index.sequences and index.has_substring_overlap(row.sequence):
        flags.append("sequence_substring")
    if (row.sequence, row.chemistry) in index.chemical_forms:
        flags.append("chemical_form")
    return flags


def _metrics(pairs, scale):
    if not pairs:
        return None
    truth = [m.value for m, p in pairs]
    predicted = [p.value for m, p in pairs]
    if pairs[0][0].units == "binary":
        if any(v not in (0, 1) for v in truth):
            return None
        if scale == "decision":
            return {"tp": sum(t == 1 and p == 1 for t, p in zip(truth, predicted)),
                    "tn": sum(t == 0 and p == 0 for t, p in zip(truth, predicted)),
                    "fp": sum(t == 0 and p == 1 for t, p in zip(truth, predicted)),
                    "fn": sum(t == 1 and p == 0 for t, p in zip(truth, predicted))}
        if scale == "probability":
            return {"brier": sum((t - p) ** 2 for t, p in zip(truth, predicted)) / len(pairs)}
        return None
    errors = [p - t for t, p in zip(truth, predicted)]
    return {"mae": sum(abs(e) for e in errors) / len(errors),
            "rmse": math.sqrt(sum(e * e for e in errors) / len(errors)),
            "bias": sum(errors) / len(errors)}


_ALLOWED_DOMAIN_KEYS = frozenset({
    "name",
    "endpoint",
    "species",
    "matrix",
    "cell_type",
    "min_length",
    "max_length",
})
_DOMAIN_MATCH_FIELDS = ("endpoint", "species", "matrix", "cell_type")
_CLEAVAGE_CHEMISTRY = LINEAR_CHEMISTRY_TERMINI
_DSA_GLP1_SEQUENCE = "HAEGTFTSDVSSYLEGQAAKEFIAWLVKGRG"
_DSA_GLP1_MODIFICATIONS = ((2, "Aib"), (12, "D-Ser"), (19, "D-Ala"))


def resolve_cleavage_peptide(sequence, chemistry):
    """Build an exact ``PeptideInput`` for a supported benchmark chemistry string.

    Supports canonical linear chemistry identifiers, explicitly mapped modified
    peptidoform identifiers (``linear_L_4Hyp_free`` and
    ``linear_Aib8_D_Ser18_D_Ala25_free``), and generic ``proforma:<ProForma>``
    strings. Returns ``None`` for unrepresented chemistry identifiers so callers
    emit an explicit ``unsupported`` record rather than stripping modifications.
    """
    from .peptide_input import PeptideInput

    if chemistry in _CLEAVAGE_CHEMISTRY:
        n_term, c_term = _CLEAVAGE_CHEMISTRY[chemistry]
        return PeptideInput(sequence, n_term, c_term)
    if chemistry == "linear_L_4Hyp_free":
        mods = tuple(
            (pos, "Hydroxyl") for pos, aa in enumerate(sequence, start=1) if aa == "P"
        )
        if not mods:
            return None
        return PeptideInput(sequence, "free", "free", modifications=mods)
    if chemistry == "linear_Aib8_D_Ser18_D_Ala25_free":
        if sequence != _DSA_GLP1_SEQUENCE:
            return None
        return PeptideInput(
            sequence, "free", "free", modifications=_DSA_GLP1_MODIFICATIONS
        )
    if chemistry.startswith("proforma:"):
        proforma_text = chemistry[len("proforma:"):]
        peptide = PeptideInput.from_proforma(proforma_text)
        if peptide.sequence != sequence:
            raise ValueError(
                "Measurement chemistry %r backbone sequence %r contradicts measurement sequence %r"
                % (chemistry, peptide.sequence, sequence)
            )
        return peptide
    return None


def _validate_benchmark_inputs(measurements, predictions, lineages, evaluation):
    if evaluation not in ("external_validation", "reproduction"):
        raise ValueError("Unknown evaluation purpose")
    measurements = tuple(measurements)
    by_id = {m.measurement_id: m for m in measurements}
    if len(by_id) != len(measurements):
        raise ValueError("Duplicate measurement IDs")
    lineages = tuple(lineages)
    lineage_map = {x.model: x for x in lineages}
    if len(lineage_map) != len(lineages):
        raise ValueError("Duplicate model lineage")
    predictions = tuple(predictions)
    prediction_map = {(p.measurement_id, p.model): p for p in predictions}
    if len(prediction_map) != len(predictions):
        raise ValueError("Duplicate measurement/model predictions")
    if any(p.measurement_id not in by_id for p in predictions):
        raise ValueError("Prediction references an unknown measurement")
    models = sorted({p.model for p in predictions} | set(lineage_map))
    if not models:
        raise ValueError("At least one prediction model or lineage is required")
    return measurements, lineages, lineage_map, prediction_map, models


def _build_partition_lineage(measurements):
    training = [m for m in measurements if m.split == "train"]
    return ModelLineage(
        "partition",
        "supplied benchmark train partition",
        "partial",
        studies=tuple(m.study for m in training),
        assays=tuple(m.assay for m in training),
        sequences=tuple(m.sequence for m in training),
        families=tuple(m.family for m in training if m.family),
        chemical_forms=tuple((m.sequence, m.chemistry) for m in training),
        cell_types=tuple(m.cell_type for m in training if m.cell_type),
    )


def _classify_exclusion(measurement, prediction, evaluation):
    if prediction is None:
        return "missing_prediction"
    if prediction.status != "scored":
        return prediction.status
    if measurement.value is None or measurement.censoring != "none":
        return "unknown_or_censored_observation"
    if evaluation == "external_validation" and measurement.split != "test":
        return "reference_record"
    if prediction.endpoint != measurement.endpoint or prediction.units != measurement.units:
        return "incompatible_endpoint_or_units"
    if measurement.units == "binary" and prediction.scale not in ("decision", "probability"):
        return "native_score_has_no_binary_calibration"
    if measurement.units != "binary" and prediction.scale != "native":
        return "incompatible_output_scale"
    return None


def _evaluate_record(measurement, model, prediction, lineage_index, partition_index, evaluation):
    lineage = lineage_index.lineage if isinstance(lineage_index, _LineageIndex) else lineage_index
    flags = _overlaps(measurement, lineage_index)
    partition_flags = _overlaps(measurement, partition_index) if measurement.split == "test" else []
    independent = (
        lineage.provenance == "complete"
        and measurement.family is not None
        and not flags
        and not partition_flags
        and measurement.split == "test"
    )
    reason = _classify_exclusion(measurement, prediction, evaluation)
    row = {
        "measurement": asdict(measurement),
        "model": model,
        "prediction": asdict(prediction) if prediction else None,
        "exclusion": reason,
        "training_overlap": flags,
        "partition_overlap": partition_flags,
        "training_provenance": lineage.provenance,
        "family_audit": "available" if measurement.family is not None else "unknown",
        "independence_established": independent,
    }
    key = (
        model,
        measurement.endpoint,
        measurement.units,
        measurement.species,
        measurement.matrix,
        measurement.cell_type,
        measurement.assay,
        measurement.conditions,
        measurement.enzyme,
        prediction.scale if prediction else "unknown",
        measurement.study,
    )
    return row, key


def _native_ranking_metrics(values, evaluation):
    """Compute threshold-free rank metrics for native scores on binary labels."""
    pairs = [
        (m, p)
        for m, p, _ in values
        if (
            p is not None
            and p.status == "scored"
            and p.scale == "native"
            and p.endpoint == m.endpoint
            and m.units == "binary"
            and m.value in (0, 1)
            and m.censoring == "none"
            and (evaluation == "reproduction" or m.split == "test")
        )
    ]
    if not pairs:
        return None
    metrics = binary_rank_metrics(
        [m.value for m, _ in pairs],
        [p.value for _, p in pairs],
    )
    if metrics is None:
        return None
    units = sorted({p.units for _, p in pairs})
    return {
        **metrics,
        "score_units": units[0] if len(units) == 1 else units,
        "note": "Threshold-free rank discrimination of native scores; not calibrated cleavage probabilities.",
    }


def _summarize_group(key, values, evaluation):
    comparable = [(m, p) for m, p, r in values if r["exclusion"] is None]
    independent_count = sum(r["independence_established"] for m, p, r in values)
    intervals = defaultdict(list)
    for m, p in comparable:
        if p.interval is not None:
            intervals[p.interval_level].append(p.interval[0] <= m.value <= p.interval[1])
    claim = (
        "reproduction" if evaluation == "reproduction"
        else "audited_external" if independent_count == len(values)
        else "unverified_external"
    )
    return {
        "model": key[0],
        "endpoint": key[1],
        "units": key[2],
        "species": key[3],
        "matrix": key[4],
        "cell_type": key[5],
        "assay": key[6],
        "conditions": dict(key[7]),
        "enzyme": key[8],
        "scale": key[9],
        "study": key[10],
        "measurement_count": len(values),
        "comparable_count": len(comparable),
        "unique_sequences": len({m.sequence for m, p, r in values}),
        "unique_source_measurements": len({(m.source, m.source_measurement_id) for m, p, r in values}),
        "unique_chemical_forms": len({(m.sequence, m.chemistry) for m, p, r in values}),
        "length_counts": dict(sorted(Counter(len(m.sequence) for m, p, r in values).items())),
        "exclusions": dict(Counter(r["exclusion"] for m, p, r in values if r["exclusion"])),
        "independent_measurement_count": independent_count,
        "claim": claim,
        "descriptive_metrics": _metrics(comparable, key[9]),
        "ranking_metrics": _native_ranking_metrics(values, evaluation),
        "prediction_interval_coverage": [
            {"nominal_level": level, "n": len(hits), "coverage": sum(hits) / len(hits)}
            for level, hits in sorted(intervals.items())
        ],
    }


def _domain_matches(measurement, domain):
    min_length = domain.get("min_length", 1)
    max_length = domain.get("max_length", float("inf"))
    if not (min_length <= len(measurement.sequence) <= max_length):
        return False
    return all(
        getattr(measurement, key) == value
        for key, value in domain.items()
        if key in _DOMAIN_MATCH_FIELDS
    )


def _evaluate_domain(domain, measurements, rows):
    if not domain.get("name") or set(domain) - _ALLOWED_DOMAIN_KEYS:
        raise ValueError("Requested domains require a name and recognized constraints")
    for bound in ("min_length", "max_length"):
        if bound not in domain:
            continue
        value = domain[bound]
        if not isinstance(value, int) or isinstance(value, bool) or value < 1:
            raise ValueError("Domain length bounds must be positive integers")
    if domain.get("min_length", 1) > domain.get("max_length", float("inf")):
        raise ValueError("Inverted domain length bounds")
    domain_rows = [
        m for m in measurements
        if m.split != "train" and _domain_matches(m, domain)
    ]
    domain_ids = {m.measurement_id for m in domain_rows}
    comparable_count = sum(
        r["exclusion"] is None and r["measurement"]["measurement_id"] in domain_ids
        for r in rows
    )
    return {
        "requested": dict(domain),
        "measurement_count": len(domain_rows),
        "unique_sequences": len({m.sequence for m in domain_rows}),
        "comparable_prediction_count": comparable_count,
        "evidence": "records_available" if domain_rows else "no_evidence_in_supplied_data",
    }


def evaluate_benchmark(measurements, predictions, lineages=(), evaluation="external_validation", requested_domains=()):
    """Evaluate comparable records, report overlap and retain every failure.

    Metrics are descriptive within exact assay/domain/output-scale strata.
    They never certify independence where training or family data are absent.
    """
    measurements, lineages, lineage_map, prediction_map, models = _validate_benchmark_inputs(
        measurements, predictions, lineages, evaluation
    )
    partition_index = _LineageIndex(_build_partition_lineage(measurements))
    eval_measurements = [m for m in measurements if m.split != "train"]
    rows = []
    groups = defaultdict(list)
    for model in models:
        lineage = lineage_map.get(model, ModelLineage(model, "unknown"))
        lineage_index = _LineageIndex(lineage)
        for m in eval_measurements:
            p = prediction_map.get((m.measurement_id, model))
            row, key = _evaluate_record(m, model, p, lineage_index, partition_index, evaluation)
            rows.append(row)
            groups[key].append((m, p, row))
    summaries = [_summarize_group(key, values, evaluation) for key, values in groups.items()]
    domains = [_evaluate_domain(domain, measurements, rows) for domain in requested_domains]
    return {
        "schema_version": 1,
        "evaluation": evaluation,
        "requested_domains": domains,
        "groups": summaries,
        "records": rows,
        "lineages": [asdict(x) for x in lineages],
        "limitations": (
            "Repeated measurements are not independent peptides. Missing family/training "
            "data cannot establish external validation. No serum or delivery calibration "
            "is inferred from motif rules."
        ),
    }


@lru_cache(maxsize=1)
def _cached_model_lineage_inventory():
    return load_json_resource("model_lineage.json")


def model_lineage_inventory():
    """Read the curated model/data relationships and unresolved provenance."""
    from copy import deepcopy
    return deepcopy(_cached_model_lineage_inventory())


def _load_cleavage_predictor(name):
    from .peptidases import get_cleavage_model

    try:
        return get_cleavage_model(name), None
    except Exception as error:
        # Deliberately broad: resolving one named model can load an
        # external asset (e.g. eramer-step's PWM workbook), and one bad
        # model must never abort predictions for every other model in
        # the batch, regardless of what exception type that asset's own
        # loader raises.
        return None, str(error)


def _site_absent_reason(result, is_reference):
    if result.unsupported_reason:
        return result.unsupported_reason
    if is_reference and result.substrate_observation == "no_cleavage_detected":
        return "Source reported no cleavage for this exact sequence"
    if is_reference:
        return "Source reported an outcome for this exact sequence without pinning a bond here"
    return "Bond outside model topology"


def _predict_substrate_depletion(kwargs, result):
    if result.substrate_observation is None:
        return BenchmarkPrediction(
            **kwargs,
            status="not_assessed",
            reason=result.unsupported_reason or "No whole-substrate observation",
        )
    return BenchmarkPrediction(
        **kwargs,
        value=int(result.substrate_observation == "cleavage_reported"),
        scale="decision",
        reason="Source observation lookup for reproduction; binary detection label, not fractional depletion",
    )


def _predict_site_cleavage(kwargs, measurement, name, result, is_reference):
    site = next((s for s in result.sites if s.bond == measurement.bond), None)
    if site is None:
        return BenchmarkPrediction(
            **kwargs,
            status="not_assessed",
            reason=_site_absent_reason(result, is_reference),
        )
    if site.status == "scored":
        return BenchmarkPrediction(
            measurement.measurement_id,
            name,
            result.model.scored_endpoint,
            result.model.score_units,
            site.score,
        )
    return BenchmarkPrediction(
        **kwargs,
        value=int(site.status in ("matched", "reported")),
        scale="decision",
        reason="Source observation lookup for reproduction" if is_reference else None,
    )


def _predict_cleavage_measurement(
    measurement,
    name,
    predictor,
    failure,
    is_reference,
    endpoints,
    *,
    state_predictors=None,
    result_cache=None,
):
    kwargs = dict(
        measurement_id=measurement.measurement_id,
        model=name,
        endpoint=measurement.endpoint,
        units=measurement.units,
    )
    if predictor is None:
        return BenchmarkPrediction(**kwargs, status="failed", reason=failure)
    if measurement.endpoint not in endpoints:
        return BenchmarkPrediction(**kwargs, status="not_assessed", reason="Different endpoint or enzyme")
    if measurement.enzyme != predictor.model.enzyme:
        reason = (
            "Measurement has no enzyme label to match against a model"
            if measurement.enzyme is None
            else "Different endpoint or enzyme"
        )
        return BenchmarkPrediction(**kwargs, status="not_assessed", reason=reason)
    if is_reference and (measurement.split != "reference" or measurement.units != "binary"):
        return BenchmarkPrediction(
            **kwargs,
            status="not_assessed",
            reason="Source observations support binary reproduction checks only, not external prediction",
        )
    try:
        from .peptidases import get_cleavage_model

        peptide = resolve_cleavage_peptide(measurement.sequence, measurement.chemistry)
        if peptide is None:
            return BenchmarkPrediction(**kwargs, status="unsupported", reason="Unrepresented chemistry")
        enzyme_state = (
            dict(measurement.conditions).get("enzyme_state")
            if getattr(predictor, "requires_activation", False)
            else None
        )
        if getattr(predictor, "requires_activation", False):
            if state_predictors is not None:
                if enzyme_state not in state_predictors:
                    state_predictors[enzyme_state] = get_cleavage_model(
                        name, enzyme_state=enzyme_state)
                selected = state_predictors[enzyme_state]
            else:
                selected = get_cleavage_model(name, enzyme_state=enzyme_state)
        else:
            selected = predictor
        cache_key = (enzyme_state, peptide)
        if result_cache is not None and cache_key in result_cache:
            result = result_cache[cache_key]
        else:
            result = selected.predict(peptide)
            if result_cache is not None:
                result_cache[cache_key] = result
        if is_reference and measurement.endpoint == "substrate_depletion":
            return _predict_substrate_depletion(kwargs, result)
        if not is_reference and measurement.endpoint == "substrate_depletion":
            if measurement.bond is not None:
                return _predict_site_cleavage(kwargs, measurement, name, result, is_reference)
            scored_sites = [s for s in result.sites if s.status == "scored" and s.score is not None]
            if len(scored_sites) == 1:
                return BenchmarkPrediction(
                    measurement.measurement_id,
                    name,
                    result.model.scored_endpoint,
                    result.model.score_units,
                    scored_sites[0].score,
                )
            return BenchmarkPrediction(
                **kwargs,
                status="not_assessed",
                reason=_site_absent_reason(result, is_reference),
            )
        return _predict_site_cleavage(kwargs, measurement, name, result, is_reference)
    except Exception as error:
        # Same reasoning as above: a per-bond predict() call can also
        # touch an external asset, and one bad measurement/model
        # pairing must not abort the batch.
        return BenchmarkPrediction(**kwargs, status="failed", reason=str(error))


def predict_cleavage_measurements(measurements, models):
    """Run site models against explicit measurements; unassessed bonds abstain.

    Supported canonical chemistry identifiers, mapped modified peptidoforms,
    and ``proforma:<ProForma>`` strings are resolved into exact
    ``PeptideInput`` records; unrepresented chemistry strings remain
    explicit ``unsupported`` records.
    """
    measurements = list(measurements)
    predictions = []
    for name in models:
        predictor, failure = _load_cleavage_predictor(name)
        is_reference = predictor is not None and predictor.model.evidence == "substrate_reference"
        if is_reference:
            endpoints = ("site_cleavage", "substrate_depletion")
        elif predictor is not None and predictor.model.scored_endpoint:
            endpoints = tuple(dict.fromkeys(("site_cleavage", predictor.model.scored_endpoint)))
        else:
            endpoints = ("site_cleavage",)
        state_predictors = {}
        result_cache = {}
        for m in measurements:
            predictions.append(
                _predict_cleavage_measurement(
                    m,
                    name,
                    predictor,
                    failure,
                    is_reference,
                    endpoints,
                    state_predictors=state_predictors,
                    result_cache=result_cache,
                )
            )
    return tuple(predictions)
