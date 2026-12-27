"""Regression tests for CLI data-loss, error-boundary, and startup fixes (#892, #902, #903)."""

import json
import subprocess
import sys

import pandas as pd
import pytest

from mhctools import AnnotationSpec, RandomBindingPredictor, annotate_table
from mhctools.artifacts import ArtifactStatus
from mhctools.cli import args as cli_args
from mhctools.cli import script as cli_script
from mhctools.cli.annotate_table import main as predict_table_main
from mhctools.cli.artifacts import ls_main
from mhctools.cli.benchmark import main as benchmark_main
from mhctools.cli.cleavage import main as cleavage_main
from mhctools.cli.cleavenet import main as cleavenet_main
from mhctools.cli.errors import predictor_error_message
from mhctools.cli.mixtcrpred import main as mixtcrpred_main
from mhctools.cli.vaccine_compare import main as vaccine_compare_main
from mhctools.cli.vaccine_report import main as vaccine_report_main
from mhctools.cli.vaccine_trajectory import main as vaccine_trajectory_main
from mhctools.cli.vaccine_windows import main as vaccine_windows_main
from mhctools.pred import Kind, PeptideResult, Prediction


def test_class1_processing_bare_cli_preserves_distinct_method_names(monkeypatch):
    class _StubClass1Processing:
        def predict(self, peptides):
            return [
                PeptideResult(preds=(
                    Prediction(
                        kind=Kind.antigen_processing, score=0.8, peptide=p,
                        predictor_name="class1_processing",
                    ),
                    Prediction(
                        kind=Kind.antigen_processing, score=0.6, peptide=p,
                        predictor_name="mhcflurry_processing",
                    ),
                    Prediction(
                        kind=Kind.tap_transport, score=0.7, peptide=p,
                        predictor_name="deeptap_cla",
                    ),
                ))
                for p in peptides
            ]

    monkeypatch.setattr(
        cli_script, "predictors_from_args", lambda args: [_StubClass1Processing()]
    )
    args = cli_script.parse_args(["--predictor", "class1-processing", "--sequence", "SIINFEKLA"])
    rows = cli_script.run_predictor(args)
    names = [row.prediction_method_name for row in rows]
    assert len(names) == 3
    assert len(set(names)) == 3
    assert "class1-processing:class1_processing:antigen_processing" in names
    assert "class1-processing:mhcflurry_processing:antigen_processing" in names
    assert "class1-processing:tap_transport" in names


def test_repeated_value_flags_extend_instead_of_overwriting():
    parsed = cli_script.parse_args([
        "--predictor", "class1-presentation",
        "--mhc-alleles", "HLA-A*02:01",
        "--sequence", "SIINFEKLA", "GILGFVFTL",
        "--alt-tpm", "1.5", "--alt-tpm", "25.0",
    ])
    assert parsed.alt_tpm == [1.5, 25.0]

    from mhctools.cli.cleavenet import make_parser as cn_parser
    cn_args = cn_parser().parse_args([
        "--peptides", "AAAAAAAAAA", "--peptides", "CCCCCCCCCC",
    ])
    assert cn_args.peptides == ["AAAAAAAAAA", "CCCCCCCCCC"]

    from mhctools.cli.vaccine_compare import make_parser as vc_parser
    vc_args = vc_parser().parse_args([
        "--input", "a.json", "--input", "b.json",
        "--output", "out.json", "--report", "out.md",
    ])
    assert vc_args.input == ["a.json", "b.json"]


def test_empty_output_paths_fail_before_inference(tmp_path, capsys, monkeypatch):
    source = tmp_path / "in.csv"
    source.write_text("peptide\nSIINFEKL\n")
    called = False

    def fail_if_called(*args, **kwargs):
        nonlocal called
        called = True
        raise AssertionError("inference should not run")

    monkeypatch.setattr(cli_script, "run_predictor", fail_if_called)

    with pytest.raises(SystemExit) as exc:
        cli_script.main(["--predictor", "calis", "--sequence", "SIINFEKL", "--output-csv", ""])
    assert exc.value.code == 2
    assert "non-empty" in capsys.readouterr().err
    assert not called

    with pytest.raises(SystemExit) as exc:
        predict_table_main(["--input", str(source), "--out", "", "--predictor", "calis"])
    assert exc.value.code == 2
    assert "non-empty" in capsys.readouterr().err


def test_cleavenet_validates_out_before_init_and_batches_windows(tmp_path, capsys, monkeypatch):
    init_calls = 0
    predict_batches = []

    class _StubCleaveNet:
        def __init__(self, **kwargs):
            nonlocal init_calls
            init_calls += 1

        def predict(self, items):
            predict_batches.append(list(items))

            class _Result:
                def __init__(self, item):
                    self._item = item

                def to_dict(self):
                    return {"peptide": self._item.sequence, "source_start": self._item.source_start}

            return [_Result(item) for item in items]

    monkeypatch.setattr("mhctools.cleavenet.CleaveNet", _StubCleaveNet)

    missing_out = tmp_path / "missing_dir" / "out.json"
    with pytest.raises(SystemExit) as exc:
        cleavenet_main(["--peptides", "AAAAAAAAAA", "--out", str(missing_out)])
    assert exc.value.code == 2
    assert "Missing output directory" in capsys.readouterr().err
    assert init_calls == 0

    out = tmp_path / "windows.json"
    assert cleavenet_main([
        "--peptides", "ACDEFGHIKLM", "--peptides", "NPQRSTVWYAC",
        "--windows", "--out", str(out),
    ]) == 0
    assert len(predict_batches) == 1
    assert [item.sequence for item in predict_batches[0]] == [
        "ACDEFGHIKL", "CDEFGHIKLM", "NPQRSTVWYA", "PQRSTVWYAC",
    ]
    payload = json.loads(out.read_text())
    assert len(payload["results"]) == 4


def test_mixtcrpred_cli_preserves_string_ids_and_protects_columns_and_input(
        tmp_path, capsys, monkeypatch):
    source = tmp_path / "tcrs.csv"
    source.write_text("id,cdr3a,cdr3b\n001,CAVS,CASS\n")

    class _StubMixTCRpred:
        def __init__(self, **kwargs):
            pass

        def annotate_dataframe(self, df):
            out = df.copy()
            out["mixtcrpred_score"] = [0.75] * len(df)
            return out

    monkeypatch.setattr("mhctools.mixtcrpred.MixTCRpred", _StubMixTCRpred)

    # Cannot overwrite --input.
    with pytest.raises(SystemExit) as exc:
        mixtcrpred_main(["--model", "A0201_GILGFVFTL", "--input", str(source), "--out", str(source)])
    assert exc.value.code == 2
    assert "different file from --input" in capsys.readouterr().err

    out = tmp_path / "annotated.csv"
    assert mixtcrpred_main(["--model", "A0201_GILGFVFTL", "--input", str(source), "--out", str(out)]) == 0
    text = out.read_text()
    assert "001,CAVS,CASS,0.75" in text

    # Refuses to clobber existing mixtcrpred_* column without --overwrite.
    out2 = tmp_path / "annotated2.csv"
    with pytest.raises(SystemExit) as exc:
        mixtcrpred_main(["--model", "A0201_GILGFVFTL", "--input", str(out), "--out", str(out2)])
    assert exc.value.code == 2
    assert "pass --overwrite" in capsys.readouterr().err
    assert not out2.exists()

    # Succeeds with --overwrite.
    assert mixtcrpred_main([
        "--model", "A0201_GILGFVFTL", "--input", str(out), "--out", str(out2), "--overwrite"
    ]) == 0
    assert out2.exists()


def test_broken_pipe_exits_zero_in_cleavage_and_benchmark(monkeypatch, capsys):
    def raise_pipe(*args, **kwargs):
        raise BrokenPipeError()

    monkeypatch.setattr("builtins.print", raise_pipe)
    monkeypatch.setattr("mhctools.cli.errors.silence_closed_stdout", lambda: None)
    assert cleavage_main(["--list-models"]) == 0
    assert benchmark_main(["--lineage-inventory"]) == 0
    assert capsys.readouterr().err == ""


@pytest.mark.parametrize("payload", ["[]", "null"])
def test_non_object_json_exits_cleanly_across_subcommands(tmp_path, capsys, payload):
    bad = tmp_path / "bad.json"
    bad.write_text(payload)
    out = tmp_path / "out.json"
    rep = tmp_path / "rep.md"
    tab = tmp_path / "tab.csv"

    invocations = [
        (cleavage_main, ["--input", str(bad)]),
        (benchmark_main, ["--input", str(bad)]),
        (vaccine_report_main, ["--input", str(bad), "--output-dir", str(tmp_path / "r")]),
        (vaccine_trajectory_main, ["--input", str(bad), "--output", str(out)]),
        (vaccine_windows_main, ["--input", str(bad), "--output", str(out), "--table", str(tab), "--report", str(rep)]),
        (vaccine_compare_main, ["--input", str(bad), str(bad), "--output", str(out), "--report", str(rep)]),
    ]
    for fn, argv in invocations:
        with pytest.raises(SystemExit) as exc:
            fn(argv)
        assert exc.value.code == 2
        stderr = capsys.readouterr().err
        assert "Traceback" not in stderr
        assert "JSON object" in stderr


def test_vaccine_compare_and_trajectory_validate_report_parent_before_writing(tmp_path, capsys):
    dummy = tmp_path / "in.json"
    dummy.write_text("{}")
    out = tmp_path / "out.json"
    bad_report = tmp_path / "no_such_dir" / "rep.md"

    with pytest.raises(SystemExit) as exc:
        vaccine_compare_main([
            "--input", str(dummy), str(dummy),
            "--output", str(out), "--report", str(bad_report),
        ])
    assert exc.value.code == 2
    assert "Missing output directory" in capsys.readouterr().err
    assert not out.exists()

    with pytest.raises(SystemExit) as exc:
        vaccine_trajectory_main([
            "--input", str(dummy),
            "--output", str(out), "--report", str(bad_report),
        ])
    assert exc.value.code == 2
    assert "Missing output directory" in capsys.readouterr().err
    assert not out.exists()


def test_benchmark_rejects_evaluation_with_lineage_inventory_and_input_out_collision(tmp_path, capsys):
    with pytest.raises(SystemExit) as exc:
        benchmark_main(["--lineage-inventory", "--evaluation", "reproduction"])
    assert exc.value.code == 2
    assert "--evaluation" in capsys.readouterr().err

    in_path = tmp_path / "bench.json"
    in_path.write_text("{}")
    with pytest.raises(SystemExit) as exc:
        benchmark_main(["--input", str(in_path), "--out", str(in_path)])
    assert exc.value.code == 2
    assert "different file from --input" in capsys.readouterr().err


def test_predictor_error_message_matches_module_name_and_variants(monkeypatch):
    def fake_status(name):
        return ArtifactStatus(
            name=name, status="missing", manager="test",
            version=None, path=None, fetchable=True,
            detail=f"Install {name} assets",
        )

    monkeypatch.setattr("mhctools.artifacts.artifact_status", fake_status)

    # Unrelated ModuleNotFoundError must NOT be masked by an unready predictor.
    unrelated = ModuleNotFoundError("No module named 'totally_unrelated'", name="totally_unrelated")
    assert predictor_error_message(unrelated, ["bigmhc-el"]) == "No module named 'totally_unrelated'"

    # Variant CLI name matches its underlying backend dependency.
    torch_missing = ModuleNotFoundError("No module named 'torch'", name="torch")
    assert predictor_error_message(torch_missing, ["bigmhc-el"]) == "Install bigmhc assets"


def test_tab_separated_alleles_and_mixed_case_ls_models(monkeypatch, capsys):
    args = cli_args.make_mhc_arg_parser().parse_args([
        "--predictor", "random",
        "--mhc-alleles", "HLA-A*02:01\tHLA-B*07:02",
    ])
    assert cli_args.mhc_alleles_from_args(args) == ["HLA-A*02:01", "HLA-B*07:02"]

    called = []
    monkeypatch.setattr(
        "mhctools.cli.artifacts.print_model_catalog",
        lambda **kwargs: called.append(kwargs),
    )
    ls_main(["MixTCRpred", "--models"])
    assert len(called) == 1


def test_completion_omits_subcommands_after_top_level_option(tmp_path):
    from tests.test_cli_completion import complete

    choices = complete(tmp_path, "mhctools --predictor random ")
    assert "ls" not in choices
    assert "benchmark" not in choices
    assert "--sequence" in choices


def test_single_predictor_resolution_stays_lazy():
    source = """
import sys
from mhctools.cli.args import make_mhc_arg_parser, predictors_from_args
args = make_mhc_arg_parser().parse_args(['--predictor', 'calis'])
preds = predictors_from_args(args)
assert len(preds) == 1
assert not {'pandas', 'mhcgnomes', 'mhctools.netmhc_pan', 'mhctools.repitope', 'mhctools.mixtcrpred'} & sys.modules.keys()
"""
    result = subprocess.run([sys.executable, "-c", source], capture_output=True, text=True)
    assert result.returncode == 0, result.stderr


def test_cleavage_cli_batches_sequences_in_one_model_instance(monkeypatch):
    calls = []

    class _FakeBatchModel:
        from mhctools.cleavage import CleavageModel
        model = CleavageModel(
            name="fake-batch", version="1", enzyme="DPP4", uniprot="P27487",
            species="Homo sapiens", compartments=("serum",), evidence="quantitative_model",
            references=("https://example.org",), assay="stub", limitations="stub",
            score_name="s", score_units="u", scored_endpoint="site_cleavage",
        )

        def predict_many(self, peptides):
            from mhctools.cleavage import CleavageResult, CleavageSite
            calls.append([p.sequence for p in peptides])
            return [
                CleavageResult(p, self.model, (CleavageSite(1, "scored", "stub", 0.5),))
                for p in peptides
            ]

    fake = _FakeBatchModel()
    monkeypatch.setattr("mhctools.peptidases.get_cleavage_model", lambda name, enzyme_state=None: fake)
    assert cleavage_main([
        "--sequence", "SIINFEKL", "--sequence", "GILGFVFTL",
        "--model", "dpp4-qpisa",
    ]) == 0
    assert calls == [["SIINFEKL", "GILGFVFTL"]]


def test_annotate_table_deduplicates_cli_specs_but_not_distinct_instances(monkeypatch):
    init_count = 0
    predict_count = 0

    class _CountingRandom(RandomBindingPredictor):
        def __init__(self, alleles=None):
            nonlocal init_count
            init_count += 1
            super().__init__(alleles=alleles)

        def predict(self, peptides, n_flanks=None, c_flanks=None):
            nonlocal predict_count
            predict_count += 1
            return super().predict(peptides, n_flanks=n_flanks, c_flanks=c_flanks)

    monkeypatch.setitem(cli_args.mhc_predictors, "random", _CountingRandom)
    df = pd.DataFrame({"peptide": ["SIINFEKL"], "allele": ["HLA-A*02:01"]})
    out = annotate_table(
        df,
        ["random:aff:affinity", "random:rank:percentile_rank"],
        allele_column="allele",
    )
    assert init_count == 1
    assert predict_count == 1
    assert {"aff", "rank"} <= set(out.columns)

    # Distinct caller-constructed instances are NOT collapsed.
    p1 = _CountingRandom(alleles=["HLA-A*02:01"])
    p2 = _CountingRandom(alleles=["HLA-A*02:01"])
    predict_count = 0
    annotate_table(
        df,
        [
            AnnotationSpec(p1, "p1_aff", field="affinity"),
            AnnotationSpec(p2, "p2_aff", field="affinity"),
        ],
        allele_column="allele",
    )
    assert predict_count == 2
