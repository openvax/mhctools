"""Compare native checkpoint scores on identical, source-linked observations."""

from collections import Counter, defaultdict
import csv
import gzip
import math

from ._resources import load_json_resource
from .checkpoint_audit import checkpoint_benchmark_path
from .checkpoint_models import HLAIIPred, MHCPrime, PREpiBind
from .pred import Kind

# Only compare models with the same experimental endpoint and MHC class.
COHORTS = {
    "human-i-ms": ("mhcprime",),
    "human-ii-ms": ("hlaiipred", "prepibind-ms"),
    "human-binding": ("prepibind",),
    "human-ic50-1000": ("prepibind-ic50-1000",),
    "prepibind-ic50-500": ("prepibind-ic50-500",),
    "prepibind-ic50-1000": ("prepibind-ic50-1000",),
}


def rank_metrics(outcomes, scores):
    """Compute tie-aware ROC area and non-interpolated average precision."""
    groups = defaultdict(Counter)
    for outcome, score in zip(outcomes, scores, strict=True):
        if outcome not in ("positive", "negative", "decoy") or not math.isfinite(score):
            raise ValueError("Ranking requires explicit outcomes and finite scores")
        groups[score][outcome == "positive"] += 1
    positives = sum(group[True] for group in groups.values())
    negatives = sum(group[False] for group in groups.values())
    if not positives or not negatives:
        raise ValueError("A one-class cohort cannot establish discrimination")
    tp = fp = 0
    wins = precision_sum = 0.0
    for score in sorted(groups, reverse=True):
        pos, neg = groups[score][True], groups[score][False]
        wins += neg * (tp + 0.5 * pos)
        tp += pos
        fp += neg
        precision_sum += pos * tp / (tp + fp)
    return {"auroc": wins / (positives * negatives), "average_precision": precision_sum / positives}


def comparison_rows(cohort, path):
    """Require one observation per pair and a complete, correctly matched control design."""
    with gzip.open(path, "rt", newline="") as stream:
        rows = [r for r in csv.DictReader(stream) if r["cohort"] == cohort]
    if not rows:
        raise ValueError(f"No records for {cohort}")
    ids = {row["record"] for row in rows}
    pairs = {(row["peptide"], row["allele"]) for row in rows}
    if len(ids) != len(rows) or len(pairs) != len(rows) or "" in ids:
        raise ValueError("Expected distinct record IDs and peptide–allele pairs")
    outcomes = {row["outcome"] for row in rows}
    matched = cohort.endswith("-ms")
    if outcomes != {"positive", "decoy" if matched else "negative"}:
        raise ValueError(f"Incorrect outcome types for {cohort}: {sorted(outcomes)}")
    if matched:
        cases = {r["record"]: r for r in rows if r["outcome"] == "positive"}
        controls = Counter(r["match"] for r in rows if r["outcome"] == "decoy")
        if controls != Counter(cases.keys()):
            raise ValueError("Each observed ligand must have exactly one background control")
        for row in rows:
            case = cases.get(row["match"])
            if (not case or row["allele"] != case["allele"] or not row["protein"]
                    or row["protein"] != case["protein"] or len(row["peptide"]) != len(case["peptide"])
                    or (row["outcome"] == "positive" and row["record"] != row["match"])):
                raise ValueError(f"Invalid matched control for {row['record']}")
    return rows


def compare_checkpoint_rows(rows, predictors, *, presentation):
    """Run one ordered batch per model. Never compare different subsets after a failure."""
    pairs = [(row["peptide"], row["allele"]) for row in rows]
    outcomes = [row["outcome"] for row in rows]
    reports = {}
    for name, predictor in predictors.items():
        results = predictor.predict_pairs(pairs)
        expected_kind = Kind.pMHC_presentation if presentation else Kind.pMHC_affinity
        scores, versions = {}, set()
        for row, pair, result in zip(rows, pairs, results, strict=True):
            (prediction,) = result.preds
            if ((prediction.peptide, prediction.allele) != pair or prediction.kind != expected_kind
                    or prediction.predictor_name != name or prediction.score is None):
                raise ValueError(f"{name} returned an incompatible prediction for {row['record']}")
            versions.add((prediction.model_name, prediction.software_version,
                          prediction.weights_version, prediction.weights_sha256))
            scores[row["record"]] = prediction.score
        if len(versions) != 1 or not all(next(iter(versions))):
            raise ValueError(f"Missing or inconsistent model provenance for {name}")
        metrics = rank_metrics(outcomes, scores.values())
        if presentation:
            differences = [scores[r["match"]] - scores[r["record"]] for r in rows if r["outcome"] == "decoy"]
            metrics["matched_concordance"] = sum(1 if d > 0 else 0.5 if d == 0 else 0
                                                  for d in differences) / len(differences)
        model, software, weights, digest = versions.pop()
        reports[name] = {
            "model": model, "software_version": software, "weights_version": weights,
            "weights_sha256": digest, "count": len(scores), "metrics": metrics, "scores_by_record": scores,
        }
    return reports


def evaluate_checkpoint_benchmark(cohort, models=None, data_dir=None):
    """Compare all compatible models on one frozen checkpoint benchmark cohort.

    Parameters
    ----------
    cohort : str
        One of human-i-ms, human-ii-ms, human-binding, human-ic50-1000,
        prepibind-ic50-500 or prepibind-ic50-1000.
    models : iterable of str, optional
        Exact predictor names. Defaults to every eligible predictor.
    data_dir : path-like, optional
        Root containing both the benchmark release and the model runtimes.

    Returns
    -------
    dict
        Outcome counts, model identities, scores indexed by the same source
        record IDs and rank metrics. Background controls are labeled decoys.
        No cohort establishes full training independence.
    """
    if cohort == "human-ic50-500":
        raise ValueError("All 13 eligible MLH1 measurements exceed 500 nM. Use human-ic50-1000 "
                         "for two classes or prepibind-ic50-500 for the published 500 nM test subset.")
    if cohort not in COHORTS:
        raise ValueError(f"Unknown cohort {cohort!r}. Choose from {sorted(COHORTS)}")
    allowed = COHORTS[cohort]
    names = list(allowed if models is None else [models] if isinstance(models, str) else models)
    if not names or len(names) != len(set(names)) or not set(names).issubset(allowed):
        raise ValueError(f"Choose distinct, assay-compatible models for {cohort} from {allowed}")
    path = checkpoint_benchmark_path(data_dir) / "cohorts.csv.gz"
    rows = comparison_rows(cohort, path)
    alleles = sorted({r["allele"] for r in rows})
    predictors = {}
    for name in names:
        if name in ("mhcprime", "hlaiipred"):
            cls = MHCPrime if name == "mhcprime" else HLAIIPred
            predictors[name] = cls(alleles, data_dir=data_dir)
        else:
            mode = "qualitative" if name == "prepibind" else name.removeprefix("prepibind-").replace("-", "_")
            predictors[name] = PREpiBind(alleles, mode=mode, data_dir=data_dir)
    spec = load_json_resource("checkpoint_release.json")
    presentation = cohort.endswith("-ms")
    return {
        "cohort": cohort, "release": spec["version"], "sha256": spec["assets"][path.name]["sha256"],
        "evaluation": "published_test_subset" if cohort.startswith("prepibind-") else "sequence_screened",
        "independence_established": False,
        "control_type": "same_protein_background" if presentation else "measured_binding",
        "outcomes": dict(Counter(r["outcome"] for r in rows)),
        "unique_peptides": len({r["peptide"] for r in rows}), "alleles": alleles,
        "models": compare_checkpoint_rows(rows, predictors, presentation=presentation),
    }
