"""Matched score comparisons use identical rows and distinguish decoys from assays."""

import json
from types import SimpleNamespace

import pytest

from mhctools import evaluate_checkpoint_benchmark
from mhctools import checkpoint_benchmark as benchmark
from mhctools.checkpoint_audit import COLUMNS, write_table
from mhctools.cli.script import main
from mhctools.pred import Kind


# The same two human CLIP sequences used in the CPU conformance checks.
# The contrast here is solely a test of row matching and metric direction.
ROWS = [
    ("human-ii-ms", "one", "PVSKMRMATPLLMQA", "HLA-DRB1*01:01", "P04233", "positive", "one"),
    ("human-ii-ms", "two", "MRMATPLLMQALPMG", "HLA-DRB1*01:01", "P04233", "decoy", "one"),
]


def test_roc_ties_average_precision_and_single_class_guard():
    scores = benchmark.rank_metrics(["positive", "negative", "positive", "negative"], [2, 2, 1, 0])
    assert scores["auroc"] == pytest.approx(0.625)
    assert scores["average_precision"] == pytest.approx((0.5 + 2 / 3) / 2)
    with pytest.raises(ValueError, match="one-class"):
        benchmark.rank_metrics(["positive"], [0.7])
    with pytest.raises(ValueError, match="finite"):
        benchmark.rank_metrics(["positive", "decoy"], [0.4, float("nan")])


def test_human_ms_rejects_duplicate_missing_and_unmatched_controls(tmp_path):
    path = tmp_path / "cohorts.csv.gz"
    for bad, error in [(ROWS[:1], "outcome"), (ROWS + ROWS[:1], "distinct"),
                       ([ROWS[0], (*ROWS[1][:4], "other", "decoy", "one")], "matched control"),
                       ([ROWS[0], (*ROWS[1][:5], "negative", "one")], "outcome")]:
        write_table(path, COLUMNS, bad)
        with pytest.raises(ValueError, match=error):
            benchmark.comparison_rows("human-ii-ms", path)


def test_same_allele_and_record_set_for_both_predictors(monkeypatch, tmp_path, capsys, hlaiipred_catalog):
    write_table(tmp_path / "cohorts.csv.gz", COLUMNS, ROWS)
    monkeypatch.setattr(benchmark, "checkpoint_benchmark_path", lambda root: tmp_path)
    def installed(name, data_dir):
        return SimpleNamespace(name=name, model_name=name, software_version="v2",
                               weights_version="v1", weights_sha256="a" * 64)

    monkeypatch.setattr("mhctools.checkpoint_models.artifact_status", installed)
    calls = []

    def recorded_scores(status, pairs, checkpoint, **kwargs):
        calls.append((status.name, pairs))
        if status.name == "hlaiipred":
            return [(0.27182943, None), (0.10031638, None)]
        assert checkpoint == "prepibind_ms_s128_f3.pt"
        return [(0.99767968, None), (0.99919002, None)]

    monkeypatch.setattr("mhctools.checkpoint_models.run_checkpoint", recorded_scores)
    main(["benchmark", "--checkpoint-cohort", "human-ii-ms"])
    result = json.loads(capsys.readouterr().out)
    assert len(calls) == 2
    assert [p for p, _ in calls[0][1]] == [p for p, _ in calls[1][1]]
    assert not result["independence_established"]
    assert result["control_type"] == "same_protein_background"
    left, right = result["models"]["hlaiipred"], result["models"]["prepibind-ms"]
    assert left["scores_by_record"].keys() == right["scores_by_record"].keys() == {"one", "two"}
    assert left["software_version"] == "v2" and left["weights_version"] == "v1"
    assert right["model"] == "prepibind_ms_s128_f3.pt"
    assert left["metrics"]["matched_concordance"] == 1
    assert right["metrics"]["matched_concordance"] == 0


def test_comparison_refuses_reordered_or_truncated_scores():
    def incorrect(pairs):
        return [SimpleNamespace(preds=(SimpleNamespace(peptide=p, allele=a, kind=Kind.pMHC_presentation,
                                                      score=0.5, predictor_version="test",
                                                      predictor_name="one"),)) for p, a in reversed(pairs)]

    with pytest.raises(ValueError, match="incompatible prediction"):
        benchmark.compare_checkpoint_rows([dict(zip(COLUMNS, r)) for r in ROWS],
                                          {"one": SimpleNamespace(predict_pairs=incorrect)}, presentation=True)
    with pytest.raises(ValueError, match="shorter"):
        benchmark.compare_checkpoint_rows([dict(zip(COLUMNS, r)) for r in ROWS],
                                          {"one": SimpleNamespace(predict_pairs=lambda pairs: [])}, presentation=True)


def test_incompatible_endpoints_fail_before_model_access():
    for names in [[], ["hlaiipred"] * 2, ["prepibind"], ["mhcprime"]]:
        with pytest.raises(ValueError, match="assay-compatible"):
            evaluate_checkpoint_benchmark("human-ii-ms", names)
    with pytest.raises(ValueError, match="assay-compatible"):
        evaluate_checkpoint_benchmark("prepibind-ic50-500", ["prepibind-ic50-1000"])
    with pytest.raises(ValueError, match="assay-compatible"):
        evaluate_checkpoint_benchmark("human-ic50-1000", ["prepibind-ic50-500"])
    with pytest.raises(ValueError, match="exceed 500 nM"):
        evaluate_checkpoint_benchmark("human-ic50-500")
    with pytest.raises(SystemExit):
        main(["benchmark", "--checkpoint-cohort", "human-binding", "--evaluation", "external_validation"])
