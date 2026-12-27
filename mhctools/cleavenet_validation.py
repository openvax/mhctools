"""Leakage-audited native-endpoint validation for CleaveNet MMP substrate models.

Curates the pinned experimental CleaveNet datasets (CDLA-Permissive-2.0) from
``microsoft/cleavenet@4dac67defc99ca35d967ddc76eca0fe8b74afdad``:

- ``bhatia_fret_zscore``: 71 Bhatia-lab FRET substrates (lengths 7-10, centered
  padding) across 7 purified human MMPs, reported as dimensionless cleavage
  Z-scores (70 zero-overlap external substrates + 1 substring overlap with
  Kukreja ``X_train``: ``bhatia_23`` ``GGLVPRGSG`` in ``GGLVPRGSGG``).
- ``cleavenet_in_vitro_fret_fold_change``: 95 10-mer fluorogenic FRET
  substrates (``5FAM-G-[10mer]-G-K(CPQ2)-PEG2-G-NH2``) measured in duplicate
  across 12 purified human MMPs as fluorescence cleavage fold changes (11 exact
  ``X_train`` overlaps, 4 exact ``X_test`` overlaps, 64 zero-overlap
  model-selected prospective substrates, and 16 zero-overlap baseline
  substrates).

Native endpoints and assay units are never pooled or converted to cleavage
probabilities. Missing biological domains (unmodified free linear peptides,
activated plasma/serum/TIF with TIMPs, and long 20-35 aa vaccine constructs)
remain explicit zero-measurement gaps in every validation report.
"""

from collections import Counter
from collections.abc import Iterable, Mapping
from functools import lru_cache
import math

import numpy as np

from ._resources import load_json_resource
from .cleavenet import CleaveNetResult, ENZYMES


DATA_SHA256 = "6767463aed5d84029805c2f930033fda5cf1902503415c98977869225fbe291a"
VALIDATION_COHORTS = ("bhatia_fret_zscore", "cleavenet_in_vitro_fret_fold_change")
ZERO_OVERLAP_STRATA = frozenset({
    "zero_overlap_external",
    "prospective_model_selected",
    "prospective_baseline",
})


@lru_cache(maxsize=1)
def load_cleavenet_validation_reference():
    """Load and checksum-verify the bundled CDLA-Permissive-2.0 CleaveNet data.

    Returns
    -------
    dict
        Parsed JSON payload from ``mhctools/data/cleavenet_validation_reference.json``.

    Raises
    ------
    ValueError
        If the bundled JSON fails SHA-256 verification.
    """
    return load_json_resource(
        "cleavenet_validation_reference.json",
        expected_sha256=DATA_SHA256,
        error_message="CleaveNet validation reference checksum mismatch",
    )


def cleavenet_validation_sequences(cohorts=None, *, include_overlapping=True):
    """Return ordered unique canonical sequences for the selected validation cohorts.

    Parameters
    ----------
    cohorts : Iterable of str, optional
        Cohort names from ``VALIDATION_COHORTS``. Defaults to all bundled cohorts.
    include_overlapping : bool, optional
        When ``False``, excludes substrates with exact or substring overlap
        against Kukreja ``X_train`` / ``X_test``. Defaults to ``True``.

    Returns
    -------
    tuple[str, ...]
        Deduplicated canonical peptide sequences in deterministic cohort order.
    """
    data = load_cleavenet_validation_reference()
    selected = resolve_validation_cohorts(cohorts)
    seen: set[str] = set()
    ordered: list[str] = []
    for name in selected:
        for substrate in data["cohorts"][name]["substrates"]:
            if not include_overlapping and substrate["leakage_stratum"] not in ZERO_OVERLAP_STRATA:
                continue
            seq = substrate["sequence"]
            if seq not in seen:
                seen.add(seq)
                ordered.append(seq)
    return tuple(ordered)


def resolve_validation_cohorts(cohorts=None):
    """Validate and normalize requested CleaveNet validation cohort names.

    Parameters
    ----------
    cohorts : str or Iterable of str or None, optional
        Cohort name(s) to evaluate. Defaults to all bundled cohorts.

    Returns
    -------
    tuple[str, ...]
        Validated cohort names without duplicates.
    """
    if cohorts is None:
        return VALIDATION_COHORTS
    if isinstance(cohorts, str):
        selected = (cohorts,)
    else:
        selected = tuple(dict.fromkeys(cohorts))
    if not selected:
        raise ValueError("At least one validation cohort must be selected")
    unknown = [name for name in selected if name not in VALIDATION_COHORTS]
    if unknown:
        raise ValueError(
            "Unknown CleaveNet validation cohort(s) %s; choices: %s"
            % (", ".join(repr(n) for n in unknown), ", ".join(VALIDATION_COHORTS))
        )
    return selected


def audit_cleavenet_overlap(sequences, *, training_sequences, test_sequences=()):
    """Audit candidate sequences for exact and substring overlap against split pools.

    Parameters
    ----------
    sequences : Iterable of str
        Candidate substrate sequences (unpadded or ``-``-padded).
    training_sequences : Iterable of str
        Reference training sequences (e.g. ``splits/kukreja/X_train.csv``).
    test_sequences : Iterable of str, optional
        Optional held-out test split sequences (e.g. ``splits/kukreja/X_test.csv``).

    Returns
    -------
    list[dict]
        One overlap audit record per input sequence preserving exact and
        substring matches against both training and test pools.
    """
    train_raw = {str(s).strip() for s in training_sequences if str(s).strip()}
    test_raw = {str(s).strip() for s in test_sequences if str(s).strip()}
    train_unpad_set = {s.replace("-", "") for s in train_raw}
    test_unpad_set = {s.replace("-", "") for s in test_raw}
    train_unpad = sorted(train_unpad_set)
    test_unpad = sorted(test_unpad_set)

    records = []
    for raw in sequences:
        raw_str = str(raw).strip()
        unpad = raw_str.replace("-", "")
        if not unpad:
            raise ValueError("Sequence cannot be empty")
        in_train_exact = raw_str in train_raw or unpad in train_unpad_set
        in_test_exact = raw_str in test_raw or unpad in test_unpad_set
        sub_train = [k for k in train_unpad if k != unpad and (unpad in k or k in unpad)]
        sub_test = [k for k in test_unpad if k != unpad and (unpad in k or k in unpad)]
        has_overlap = bool(in_train_exact or in_test_exact or sub_train or sub_test)
        records.append({
            "sequence": raw_str,
            "unpadded_sequence": unpad,
            "in_training_exact": in_train_exact,
            "in_test_exact": in_test_exact,
            "substring_in_training": sub_train,
            "substring_in_test": sub_test,
            "has_overlap": has_overlap,
        })
    return records


def average_ranks(values):
    """Compute 1-based average ranks with tie handling for Spearman correlation."""
    arr = np.asarray(values, dtype=float)
    n = arr.size
    if n == 0:
        return np.array([], dtype=float)
    order = np.argsort(arr, kind="mergesort")
    sorted_vals = arr[order]
    ranks = np.empty(n, dtype=float)
    i = 0
    while i < n:
        j = i + 1
        while j < n and sorted_vals[j] == sorted_vals[i]:
            j += 1
        avg_rank = 0.5 * (i + 1 + j)
        ranks[order[i:j]] = avg_rank
        i = j
    return ranks


def pearson_correlation(x, y):
    """Return finite Pearson correlation or ``None`` when undefined."""
    a = np.asarray(x, dtype=float)
    b = np.asarray(y, dtype=float)
    if a.size < 2 or a.size != b.size:
        return None
    a_centered = a - np.mean(a)
    b_centered = b - np.mean(b)
    denom = float(np.sqrt(np.sum(a_centered * a_centered) * np.sum(b_centered * b_centered)))
    if not math.isfinite(denom) or denom == 0.0:
        return None
    corr = float(np.sum(a_centered * b_centered) / denom)
    return max(-1.0, min(1.0, corr)) if math.isfinite(corr) else None


def spearman_correlation(x, y):
    """Return finite Spearman rank correlation or ``None`` when undefined."""
    return pearson_correlation(average_ranks(x), average_ranks(y))


def index_cleavenet_predictions(results):
    """Normalize ``CleaveNetResult`` instances, serialized dicts, or mappings by sequence.

    Parameters
    ----------
    results : Iterable of CleaveNetResult or dict, or Mapping
        Either ``CleaveNetResult`` instances, ``CleaveNetResult.to_dict()``
        mappings, or a dict mapping ``sequence -> {enzyme: z_score}`` or
        ``sequence -> {enzyme: (z_score, ensemble_sd)}``.

    Returns
    -------
    dict[str, dict[str, tuple[float, float | None]]]
        Mapping ``sequence -> {enzyme: (z_score, ensemble_sd)}``.

    Raises
    ------
    ValueError
        If scores are nonfinite, unknown enzymes appear, or duplicate entries
        for the same sequence disagree.
    """
    indexed: dict[str, dict[str, tuple[float, float | None]]] = {}

    def record(sequence, scores_map):
        seq = str(sequence).strip().replace("-", "")
        if not seq:
            raise ValueError("Predicted sequence cannot be empty")
        cleaned: dict[str, tuple[float, float | None]] = {}
        for enzyme, raw_val in scores_map.items():
            if enzyme not in ENZYMES:
                raise ValueError(f"Unknown CleaveNet enzyme {enzyme!r}")
            if isinstance(raw_val, (tuple, list)) and len(raw_val) == 2:
                z_raw, sd_raw = raw_val
            elif isinstance(raw_val, Mapping):
                z_raw = raw_val["z_score"]
                sd_raw = raw_val.get("ensemble_sd")
            else:
                z_raw, sd_raw = raw_val, None
            if isinstance(z_raw, bool) or not isinstance(z_raw, (int, float)) or not math.isfinite(z_raw):
                raise ValueError(f"Nonfinite z_score for {seq!r} / {enzyme!r}")
            sd_val: float | None
            if sd_raw is None:
                sd_val = None
            else:
                if isinstance(sd_raw, bool) or not isinstance(sd_raw, (int, float)) or not math.isfinite(sd_raw) or sd_raw < 0.0:
                    raise ValueError(f"Invalid ensemble_sd for {seq!r} / {enzyme!r}")
                sd_val = float(sd_raw)
            cleaned[enzyme] = (float(z_raw), sd_val)
        if seq in indexed and indexed[seq] != cleaned:
            raise ValueError(f"Conflicting CleaveNet predictions supplied for sequence {seq!r}")
        indexed[seq] = cleaned

    if isinstance(results, Mapping):
        for seq, scores_map in results.items():
            record(seq, scores_map)
        return indexed

    if not isinstance(results, Iterable):
        raise TypeError("Expected an iterable of CleaveNetResult objects or a sequence mapping")

    for item in results:
        if isinstance(item, CleaveNetResult):
            record(
                item.peptide_input.sequence,
                {s.enzyme: (s.z_score, s.ensemble_sd) for s in item.scores},
            )
        elif isinstance(item, Mapping):
            seq = item["peptide_input"]["sequence"]
            scores_map = {
                row["enzyme"]: (row["z_score"], row.get("ensemble_sd"))
                for row in item["scores"]
            }
            record(seq, scores_map)
        else:
            raise TypeError(f"Unsupported CleaveNet prediction record type: {type(item).__name__}")
    return indexed


def summarize_cleavenet_stratum(substrates, predictions_by_seq, cohort):
    """Compute native-endpoint per-enzyme metrics for one leakage stratum.

    Parameters
    ----------
    substrates : Sequence of dict
        Substrate entries from one cohort in :func:`load_cleavenet_validation_reference`.
    predictions_by_seq : Mapping
        Indexed predictions from :func:`index_cleavenet_predictions`.
    cohort : Mapping
        Parent cohort metadata dict.

    Returns
    -------
    dict
        Native metrics per MMP plus missing-sequence accounting and summary means.
    """
    same_units = bool(cohort["same_units_as_prediction"])
    is_replicated = cohort["name"] == "cleavenet_in_vitro_fret_fold_change"
    matched = [s for s in substrates if s["sequence"] in predictions_by_seq]
    missing = [s["sequence"] for s in substrates if s["sequence"] not in predictions_by_seq]

    by_enzyme = {}
    spearman_values = []
    pearson_values = []
    for enzyme in cohort["enzymes"]:
        y_pred = []
        y_sd = []
        y_truth = []
        y_pearson_target = []
        rep1_vals = []
        rep2_vals = []
        for sub in matched:
            scores_map = predictions_by_seq[sub["sequence"]]
            if enzyme not in scores_map:
                continue
            z_score, sd_val = scores_map[enzyme]
            y_pred.append(z_score)
            if sd_val is not None:
                y_sd.append(sd_val)
            if is_replicated:
                r1, r2 = sub["replicates"][enzyme]
                mean_fc = 0.5 * (r1 + r2)
                y_truth.append(mean_fc)
                y_pearson_target.append(math.log2(max(mean_fc, 1e-6)))
                rep1_vals.append(r1)
                rep2_vals.append(r2)
            else:
                val = float(sub["values"][enzyme])
                y_truth.append(val)
                y_pearson_target.append(val)

        n = len(y_pred)
        rho = spearman_correlation(y_truth, y_pred)
        pr = pearson_correlation(y_pearson_target, y_pred)
        if rho is not None:
            spearman_values.append(rho)
        if pr is not None:
            pearson_values.append(pr)

        if same_units and n > 0:
            diffs = [p - t for p, t in zip(y_pred, y_truth)]
            rmse: float | None = math.sqrt(sum(d * d for d in diffs) / n)
            mae: float | None = sum(abs(d) for d in diffs) / n
        else:
            rmse = None
            mae = None

        entry = {
            "n": n,
            "spearman_rho": rho,
            "pearson_r": pr,
            "pearson_target": "z_score" if same_units else "log2_mean_fold_change",
            "rmse": rmse,
            "mae": mae,
            "mean_ensemble_sd": (sum(y_sd) / len(y_sd)) if y_sd else None,
        }
        if is_replicated:
            entry["replicate_pearson_r"] = pearson_correlation(rep1_vals, rep2_vals)
        by_enzyme[enzyme] = entry

    return {
        "substrate_count": len(substrates),
        "evaluated_count": len(matched),
        "missing_count": len(missing),
        "missing_sequences": missing,
        "mean_spearman_rho": (
            sum(spearman_values) / len(spearman_values) if spearman_values else None
        ),
        "mean_pearson_r": (
            sum(pearson_values) / len(pearson_values) if pearson_values else None
        ),
        "by_enzyme": by_enzyme,
    }


def evaluate_cleavenet_validation(results, *, cohorts=None, include_overlapping=True):
    """Evaluate CleaveNet predictions against leakage-audited experimental cohorts.

    Keeps Bhatia FRET Z-scores and CleaveNet in vitro fluorogenic fold changes
    strictly separate on their native scales, segregates Kukreja training/test
    overlaps and model-selected prospective cohorts from baseline subsets, and
    retains absent biological domains explicitly.

    Parameters
    ----------
    results : Iterable of CleaveNetResult or dict, or Mapping
        CleaveNet predictions keyed by sequence or ``CleaveNetResult`` records.
    cohorts : str or Iterable of str, optional
        Cohorts to evaluate from ``VALIDATION_COHORTS``. Defaults to all cohorts.
    include_overlapping : bool, optional
        When ``True`` (default), reports both overlapping and zero-overlap
        strata explicitly; when ``False``, evaluates zero-overlap strata only.

    Returns
    -------
    dict
        JSON-serializable validation report with per-cohort, per-stratum, and
        per-MMP native metrics, training-split audit metadata, and absent
        biological domain records.
    """
    data = load_cleavenet_validation_reference()
    selected = resolve_validation_cohorts(cohorts)
    predictions_by_seq = index_cleavenet_predictions(results)

    cohort_reports = {}
    for name in selected:
        cohort = data["cohorts"][name]
        all_subs = cohort["substrates"]
        stratum_counts = dict(Counter(s["leakage_stratum"] for s in all_subs))
        zero_overlap_subs = [
            s for s in all_subs if s["leakage_stratum"] in ZERO_OVERLAP_STRATA
        ]

        strata_summary = {}
        if include_overlapping:
            strata_summary["all_substrates"] = summarize_cleavenet_stratum(
                all_subs, predictions_by_seq, cohort
            )
        strata_summary["zero_overlap"] = summarize_cleavenet_stratum(
            zero_overlap_subs, predictions_by_seq, cohort
        )
        for stratum_name in sorted(stratum_counts):
            if not include_overlapping and stratum_name not in ZERO_OVERLAP_STRATA:
                continue
            subset = [s for s in all_subs if s["leakage_stratum"] == stratum_name]
            strata_summary[stratum_name] = summarize_cleavenet_stratum(
                subset, predictions_by_seq, cohort
            )

        cohort_reports[name] = {
            "description": cohort["description"],
            "endpoint": cohort["endpoint"],
            "units": cohort["units"],
            "same_units_as_prediction": cohort["same_units_as_prediction"],
            "chemistry": cohort["chemistry"],
            "species": cohort["species"],
            "matrix": cohort["matrix"],
            "enzymes": list(cohort["enzymes"]),
            "stratum_counts": stratum_counts,
            "caveats": cohort["caveats"],
            "strata": strata_summary,
        }

    return {
        "schema_version": 1,
        "bundled_data_sha256": DATA_SHA256,
        "license": data["license"],
        "upstream_repository": data["upstream_repository"],
        "upstream_revision": data["upstream_revision"],
        "reference": data["reference"],
        "training_audit": data["training_audit"],
        "source_files": data["source_files"],
        "requested_domains": data["requested_domains"],
        "cohorts": cohort_reports,
        "limitations": (
            "Native whole-substrate cleavage Z-scores and FRET fluorescence fold "
            "changes are evaluated strictly within assay and leakage strata. "
            "No conversion to cleavage probabilities, per-bond cut locations, "
            "or serum/in-vivo peptide survival is performed."
        ),
    }
