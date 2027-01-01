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

import tempfile
from argparse import ArgumentParser
from os import remove

import pandas as pd
import pytest

import mhctools.cli.script as cli_script
from mhctools import BindingPrediction, BindingPredictionCollection

from mhctools.cli.script import (
    add_output_args,
    format_predictions,
    main,
    parse_args,
    run_predictor,
    write_predictions,
)
from .common import eq_


def test_main_prints_prediction_table(capsys):
    """Without --output-csv the predictions must reach stdout (not a logger)."""
    main([
        "--mhc-predictor", "random",
        "--sequence", "SIINFEKL",
        "--mhc-alleles", "HLA-A*02:01"])
    stdout = capsys.readouterr().out
    assert "SIINFEKL" in stdout
    assert "peptide" in stdout
    assert "allele" in stdout


def test_main_with_output_csv_reports_the_file(capsys, tmp_path):
    output_csv = tmp_path / "predictions.csv"
    main([
        "--mhc-predictor", "random",
        "--sequence", "SIINFEKL",
        "--mhc-alleles", "HLA-A*02:01",
        "--output-csv", str(output_csv)])
    assert "Wrote: %s" % output_csv in capsys.readouterr().out
    assert list(pd.read_csv(output_csv).peptide) == ["SIINFEKL"]


def test_output_csv_uses_six_significant_digits(monkeypatch, tmp_path):
    output_csv = tmp_path / "predictions.csv"
    prediction = BindingPrediction(
        peptide="SIINFEKL",
        allele="HLA-A*02:01",
        score=0.1324615620076658,
        affinity=11927.161441410432,
        percentile_rank=6.296000000000002)
    monkeypatch.setattr(
        cli_script,
        "run_predictor",
        lambda args: BindingPredictionCollection([prediction]))
    main([
        "--mhc-predictor", "random",
        "--sequence", "SIINFEKL",
        "--mhc-alleles", "HLA-A*02:01",
        "--output-csv", str(output_csv)])
    text = output_csv.read_text()
    assert "0.132462" in text
    assert "11927.2" in text
    assert "6.296" in text
    assert "0.1324615620076658" not in text


def test_format_predictions_has_no_index_column_and_short_floats():
    df = pd.DataFrame({
        "peptide": ["SIINFEKL"],
        "affinity": [11927.161441410432],
    })
    lines = format_predictions(df).splitlines()
    assert lines[0].split("\t") == ["peptide", "affinity"]
    assert lines[1].split("\t") == ["SIINFEKL", "11927.2"]


def test_stdout_tsv_preserves_empty_source_name_as_a_real_field():
    df = pd.DataFrame({
        "source_sequence_name": [""],
        "peptide": ["SIINFEKL"],
        "offset": [0],
    })
    rendered = format_predictions(df).splitlines()
    assert rendered[0] == "source_sequence_name\tpeptide\toffset"
    assert rendered[1] == "\tSIINFEKL\t0"
    assert len(rendered[0].split("\t")) == len(rendered[1].split("\t")) == 3


def test_write_predictions_streams_rows_without_dataframe_to_string(monkeypatch):
    class Sink:
        def __init__(self):
            self.writes = []

        def write(self, value):
            self.writes.append(value)

    df = pd.DataFrame({"peptide": ["A", "B"], "score": [0.1, 0.2]})
    monkeypatch.setattr(
        pd.DataFrame,
        "to_string",
        lambda *args, **kwargs: (_ for _ in ()).throw(AssertionError("buffered")),
    )
    sink = Sink()
    write_predictions(df, sink)
    assert "".join(sink.writes).splitlines() == [
        "peptide\tscore", "A\t0.1", "B\t0.2"
    ]


def test_main_treats_closed_pipe_as_success(monkeypatch):
    monkeypatch.setattr(
        cli_script,
        "write_predictions",
        lambda dataframe, stream: (_ for _ in ()).throw(BrokenPipeError()),
    )
    monkeypatch.setattr(cli_script, "_silence_closed_stdout", lambda: None)
    assert main([
        "--mhc-predictor", "random",
        "--sequence", "SIINFEKL",
        "--mhc-alleles", "HLA-A*02:01",
    ]) == 0


def test_format_predictions_when_empty():
    # The notice belongs on stderr, so the data stream stays empty: a caller
    # doing `| awk 'NR > 1'` must not receive an English sentence as a row.
    assert format_predictions(pd.DataFrame({"peptide": []})) == ""


def test_empty_result_notice_goes_to_stderr(capsys):
    # A sequence shorter than the requested window yields no peptides at all,
    # which is a legitimate empty result rather than a usage error.
    main([
        "--mhc-predictor", "random",
        "--mhc-alleles", "HLA-A*02:01",
        "--sequence", "AAAA",
        "--extract-subsequences",
        "--mhc-peptide-lengths", "9",
    ])
    captured = capsys.readouterr()
    assert captured.out == ""
    assert "No predictions." in captured.err


@pytest.mark.parametrize("error", [
    ValueError("bad input"),
    OSError("bad file"),
    ImportError("bad optional dependency"),
])
def test_main_formats_expected_user_errors(monkeypatch, capsys, error):
    monkeypatch.setattr(cli_script, "run_predictor", lambda args: (_ for _ in ()).throw(error))
    with pytest.raises(SystemExit) as raised:
        main([
            "--mhc-predictor", "random",
            "--sequence", "SIINFEKL",
            "--mhc-alleles", "HLA-A*02:01"])
    assert raised.value.code == 2
    stderr = capsys.readouterr().err
    assert str(error) in stderr
    assert "Traceback" not in stderr


def test_main_missing_input_file_has_no_traceback(capsys, tmp_path):
    missing = tmp_path / "missing.txt"
    with pytest.raises(SystemExit) as raised:
        main([
            "--mhc-predictor", "random",
            "--input-peptides-file", str(missing),
            "--mhc-alleles", "HLA-A*02:01"])
    assert raised.value.code == 2
    stderr = capsys.readouterr().err
    assert str(missing) in stderr
    assert "Traceback" not in stderr


def test_repeated_sequence_options_accumulate():
    args = parse_args([
        "--mhc-predictor", "random",
        "--sequence", "SIINFEKL",
        "--sequence", "GILGFVFTL", "AAAAAAAAA",
        "--mhc-alleles", "HLA-A*02:01"])
    assert args.sequence == ["SIINFEKL", "GILGFVFTL", "AAAAAAAAA"]
    assert [prediction.peptide for prediction in run_predictor(args)] == [
        "SIINFEKL", "GILGFVFTL", "AAAAAAAAA"]


def test_plain_peptide_coordinates_and_method_name_are_normalized(monkeypatch):
    class FixturePredictor:
        def predict_peptides(self, peptides):
            return [BindingPrediction(
                peptide=peptide,
                allele="HLA-A*02:01",
                source_sequence_name="PEPLIST",
                offset=-1,
                prediction_method_name="netMHCpan") for peptide in peptides]

    monkeypatch.setattr(
        cli_script, "predictors_from_args", lambda args: [FixturePredictor()])
    args = parse_args([
        "--mhc-predictor", "netmhcpan42-ba",
        "--sequence", "SIINFEKL",
        "--mhc-alleles", "HLA-A*02:01"])
    prediction = run_predictor(args)[0]
    assert prediction.source_sequence_name == ""
    assert prediction.offset == 0
    assert prediction.prediction_method_name == "netmhcpan42-ba"


def test_source_predictions_are_sorted_by_source_and_offset(monkeypatch):
    class FixturePredictor:
        def predict_peptides(self, peptides):
            raise AssertionError("extract mode must call predict_subsequences")

        def predict_subsequences(self, sequences):
            return [
                BindingPrediction(
                    peptide="BBBBBBBBB", allele="HLA-A*02:01",
                    source_sequence_name="protein-b", offset=2),
                BindingPrediction(
                    peptide="AAAAAAAAA", allele="HLA-A*02:01",
                    source_sequence_name="protein-a", offset=4),
                BindingPrediction(
                    peptide="CCCCCCCCC", allele="HLA-A*02:01",
                    source_sequence_name="protein-a", offset=1),
            ]

    monkeypatch.setattr(
        cli_script, "predictors_from_args", lambda args: [FixturePredictor()])
    args = parse_args([
        "--mhc-predictor", "netmhcpan42-ba",
        "--sequence", "AAAAAAAAAA",
        "--extract-subsequences",
        "--mhc-alleles", "HLA-A*02:01"])
    predictions = run_predictor(args)
    assert [
        (prediction.source_sequence_name, prediction.offset)
        for prediction in predictions
    ] == [("protein-a", 1), ("protein-a", 4), ("protein-b", 2)]
    assert all(
        prediction.prediction_method_name == "netmhcpan42-ba"
        for prediction in predictions)


@pytest.mark.parametrize("second_source", [
    ["--input-peptides-file", "peptides.txt"],
    ["--input-fasta-file", "proteins.fasta"],
])
def test_sequence_rejects_competing_input_source(second_source):
    with pytest.raises(SystemExit) as error:
        parse_args([
            "--mhc-predictor", "random",
            "--sequence", "SIINFEKL",
            *second_source,
            "--mhc-alleles", "HLA-A*02:01"])
    assert error.value.code == 2


def test_sequence_requires_at_least_one_value():
    with pytest.raises(SystemExit) as error:
        parse_args([
            "--mhc-predictor", "random",
            "--sequence",
            "--mhc-alleles", "HLA-A*02:01"])
    assert error.value.code == 2


def test_add_output_args_uses_supplied_parser():
    parser = ArgumentParser()
    add_output_args(parser)
    assert parser.parse_args(["--output-csv", "out.csv"]).output_csv == "out.csv"

def test_peptides_without_subsequences():
    peptide = "SIINFEKLQY"
    args = parse_args([
        "--mhc-predictor", "random",
        "--mhc-peptide-lengths", "9",
        "--sequence", peptide,
        "--mhc-alleles", "H-2-Kb"])
    binding_predictions = run_predictor(args)
    eq_(len(binding_predictions), 1, binding_predictions)
    eq_(binding_predictions[0].peptide, peptide)

def test_peptides_with_subsequences():
    peptide = "SIINFEKLQY"
    args = parse_args([
        "--mhc-predictor", "random",
        "--mhc-peptide-lengths", "9",
        "--sequence", peptide,
        "--extract-subsequences",
        "--mhc-alleles", "H-2-Kb"])
    binding_predictions = sorted(run_predictor(args), key=lambda bp: bp.offset)
    eq_(len(binding_predictions), 2, binding_predictions)
    eq_(binding_predictions[0].peptide, peptide[:9])
    eq_(binding_predictions[1].peptide, peptide[1:10])

def test_peptides_file_without_subsequences():
    peptide = "SIINFEKLQY"
    with tempfile.NamedTemporaryFile(mode="w", delete=False) as f:
        f.write("%s\n" % peptide)

    args = parse_args([
        "--mhc-predictor", "random",
        "--mhc-peptide-lengths", "9",
        "--input-peptides-file", f.name,
        "--mhc-alleles", "H-2-Kb"])
    binding_predictions = run_predictor(args)
    eq_(len(binding_predictions), 1, binding_predictions)
    eq_(binding_predictions[0].peptide, peptide)
    remove(f.name)


def test_peptides_file_ignores_blank_and_whitespace_only_lines(tmp_path):
    path = tmp_path / "peptides.txt"
    path.write_text("SIINFEKL\n\n   \nGILGFVFTL\n")
    args = parse_args([
        "--mhc-predictor", "random",
        "--input-peptides-file", str(path),
        "--mhc-alleles", "HLA-A*02:01"])
    binding_predictions = run_predictor(args)
    assert [prediction.peptide for prediction in binding_predictions] == [
        "SIINFEKL", "GILGFVFTL"]


def test_peptides_file_rejects_no_sequences(tmp_path):
    path = tmp_path / "peptides.txt"
    path.write_text("\n   \n")
    args = parse_args([
        "--mhc-predictor", "random",
        "--input-peptides-file", str(path),
        "--mhc-alleles", "HLA-A*02:01"])
    with pytest.raises(ValueError, match="No peptide sequences found"):
        run_predictor(args)

def test_peptides_file_with_subsequences():
    peptide = "SIINFEKLQY"
    with tempfile.NamedTemporaryFile(mode="w", delete=False) as f:
        f.write("%s\n" % peptide)

    args = parse_args([
        "--mhc-predictor", "random",
        "--mhc-peptide-lengths", "9",
        "--input-peptides-file", f.name,
        "--extract-subsequences",
        "--mhc-alleles", "H-2-Kb"])
    binding_predictions = sorted(run_predictor(args), key=lambda bp: bp.offset)
    eq_(len(binding_predictions), 2, binding_predictions)
    eq_(binding_predictions[0].peptide, peptide[:9])
    eq_(binding_predictions[1].peptide, peptide[1:10])
    remove(f.name)


@pytest.mark.parametrize("compressed", [False, True])
def test_fasta_preserves_pipe_ids_and_rejects_collisions(tmp_path, compressed):
    import gzip
    from mhctools._fasta import parse_fasta_dictionary

    path = tmp_path / ("in.fa.gz" if compressed else "in.fa")
    opener = gzip.open if compressed else open
    with opener(path, "wt") as f:
        f.write(">sp|P00001|A desc\nSIINFEKLA\n>sp|P00002|B desc\nGILGFVFTL\n"
                ">ENSP00000352673.3|ENST00000367770.8|ENSG00000188976.11\nNLVPMVATV\n")
    rows = run_predictor(parse_args([
        "--input-fasta-file", str(path), "--predictor", "random",
        "--mhc-alleles", "A0201", "--mhc-peptide-lengths", "9"]))
    assert {(r.source_sequence_name, r.peptide) for r in rows} == {
        ("sp|P00001|A", "SIINFEKLA"), ("sp|P00002|B", "GILGFVFTL"),
        ("ENSP00000352673.3", "NLVPMVATV")}
    with opener(path, "wt") as f:
        f.write(">dup one\nSIINFEKLA\n>dup two\nGILGFVFTL\n")
    with pytest.raises(ValueError, match="dup one.*dup two"):
        parse_fasta_dictionary(path)


@pytest.mark.parametrize("text", [
    "SIINFEKLA\n>one\nGILGFVFTL\n", ">one\n>two\nSIINFEKLA\n", ">\nSIINFEKLA\n"])
def test_fasta_rejects_incomplete_records(tmp_path, text):
    from mhctools._fasta import parse_fasta_dictionary

    path = tmp_path / "in.fa"
    path.write_text(text)
    with pytest.raises(ValueError, match="FASTA"):
        parse_fasta_dictionary(path)


@pytest.mark.parametrize("option,content", [
    ("--input-fasta-file", ">one\nSIINFEKLA\n"),
    ("--input-peptides-file", "SIINFEKLA\n"),
    ("--alleles-file", "A0201\n"),
    ("--mhc-alleles-file", "A0201\n")])
@pytest.mark.parametrize("alias", ["direct", "symlink", "hardlink"])
def test_prediction_output_cannot_replace_input(tmp_path, capsys, option, content, alias):
    source = tmp_path / "source"
    source.write_text(content)
    target = tmp_path / "out"
    if alias == "symlink":
        target.symlink_to(source)
    elif alias == "hardlink":
        target.hardlink_to(source)
    else:
        target = source
    canonical = option.replace("--mhc-", "--")
    other = ["--sequence", "SIINFEKLA"] if canonical == "--alleles-file" else ["--alleles", "A0201"]
    with pytest.raises(SystemExit):
        main(["--predictor", "random", option, str(source), *other, "--output-csv", str(target)])
    assert "different file from " + canonical in capsys.readouterr().err
    assert source.read_text() == target.read_text() == content


@pytest.mark.parametrize("source", ["sequence", "peptides", "fasta"])
def test_mixed_scan_uses_one_id_per_occurrence(tmp_path, source):
    args = ["--predictor", "random,calis", "--mhc-alleles", "A0201",
            "--mhc-peptide-lengths", "9", "--extract-subsequences"]
    names = ["seq_0", "seq_1"]
    if source == "sequence":
        args.extend(["--sequence", "siinfekla", "--sequence", "SIINFEKLA"])
    elif source == "peptides":
        path = tmp_path / "peptides.txt"
        path.write_text("siinfekla\nSIINFEKLA\n")
        args.extend(["--input-peptides-file", str(path)])
    else:
        path = tmp_path / "in.fa"
        path.write_text(">first\nsiinfekla\n>second\nSIINFEKLA\n")
        args.extend(["--input-fasta-file", str(path)])
        names = ["first", "second"]
    rows = run_predictor(parse_args(args))
    assert [(r.source_sequence_name, r.offset, r.peptide, r.prediction_method_name)
            for r in rows] == [(name, 0, "SIINFEKLA", method)
                               for name in names for method in ("random", "calis")]


@pytest.mark.parametrize("scan", [False, True])
@pytest.mark.parametrize("model,alleles,peptide,scores", [
    ("prime", ["A0201", "B0702"], "GILGFVFTL", [0.236432, 0.013242]),
    ("mixmhc2pred", ["DRB1*15:01", "HLA-DQA1*01:02-DQB1*06:02"],
     "GELIGTLNAAKVPAD", [0.408, 0.166])])
def test_modern_cli_dispatch_with_captured_outputs(monkeypatch, scan, model, alleles, peptide, scores):
    from pathlib import Path
    from .test_prime import _PRIME_OUTPUT
    from .test_mixmhc2pred2 import _MM2_CONTEXT, _MM2_OUTPUT

    def run(command, **kwargs):
        if model == "mixmhc2pred":
            assert ("--no_context" in command) == (not scan)
        output = _PRIME_OUTPUT if model == "prime" else (_MM2_CONTEXT if scan else _MM2_OUTPUT)
        Path(command[command.index("-o") + 1]).write_text(output)

    for env_var in (
        "MIXMHCPRED_PYTHON",
        "MIXMHCPRED_PATH",
        "PRIME_EXECUTABLE",
        "MIXMHC2PRED_EXECUTABLE",
    ):
        monkeypatch.delenv(env_var, raising=False)
    monkeypatch.setattr(f"mhctools.{model}.run_command", run)
    if model == "prime":
        monkeypatch.setattr("mhctools.prime.PRIME._validate_mixmhcpred",
                            lambda self: ("MixMHCpred", "3.0"))
    args = ["--predictor", model, "--mhc-alleles", *alleles, "--sequence", peptide]
    if scan:
        args.extend(["--extract-subsequences", "--mhc-peptide-lengths", str(len(peptide))])
    rows = run_predictor(parse_args(args))
    if model == "mixmhc2pred" and scan:
        scores = [0.909, 0.796]
    assert [p.score for p in rows] == scores
    assert all(p.prediction_method_name == model and p.peptide == peptide for p in rows)
    assert {p.source_sequence_name for p in rows} == ({"seq_0"} if scan else {""})


@pytest.mark.parametrize("scan", [False, True])
@pytest.mark.parametrize("configured_python", ["/nonexistent/mixmhcpred/python", "host_python"])
def test_prime_captured_cli_dispatch_ignores_unavailable_mixmhcpred_python(
    monkeypatch, scan, configured_python
):
    import sys

    python_path = sys.executable if configured_python == "host_python" else configured_python
    monkeypatch.setenv("MIXMHCPRED_PYTHON", python_path)
    monkeypatch.setattr(
        "mhctools.mixmhcpred_runtime.subprocess.run",
        lambda *args, **kwargs: pytest.fail(
            "Captured-output PRIME CLI test must not probe MIXMHCPRED_PYTHON"
        ),
    )
    test_modern_cli_dispatch_with_captured_outputs(
        monkeypatch, scan, "prime", ["A0201", "B0702"], "GILGFVFTL", [0.236432, 0.013242]
    )


@pytest.mark.parametrize("scan", [False, True])
@pytest.mark.parametrize("fault", ["reverse", "extra", "short", None])
def test_cli_checks_iterator_results_before_expansion(scan, fault):
    from mhctools import Prediction, PeptideResult, Kind

    class IteratorPredictor:
        def predict(self, peptides):
            order = {None: [0, 1], "reverse": [1, 0], "extra": [0, 1, 1], "short": [0]}
            for i in order[fault]:
                yield PeptideResult(preds=(Prediction(
                    peptide=peptides[i], kind=Kind.immunogenicity, score=i),))

    tokens = ["--sequence", "SIINFEKLAA", "--extract-subsequences"] if scan else [
        "--sequence", "SIINFEKLA", "IINFEKLAA"]
    args = parse_args(["--predictor", "calis", "--mhc-peptide-lengths", "9", *tokens])
    if fault:
        with pytest.raises(ValueError):
            cli_script._run_single_predictor(IteratorPredictor(), args)
    else:
        rows = cli_script._run_single_predictor(IteratorPredictor(), args)
        assert [(p.peptide, p.offset, p.score) for p in rows] == [
            ("SIINFEKLA", 0, 0), ("IINFEKLAA", int(scan), 1)]


def test_cli_rejects_swapped_flanks_for_repeated_peptides():
    from mhctools import Prediction, PeptideResult, Kind

    class FlankPredictor:
        def predict(self, peptides, n_flanks, c_flanks):
            return [PeptideResult(preds=(Prediction(
                peptide=p, n_flank=n, c_flank=c, kind=Kind.immunogenicity, score=1),))
                for p, n, c in zip(peptides, reversed(n_flanks), reversed(c_flanks), strict=True)]

    args = parse_args(["--predictor", "calis", "--mhc-peptide-lengths", "9",
                       "--sequence", "AAAAAAAAAA", "--extract-subsequences"])
    with pytest.raises(ValueError, match="flank"):
        cli_script._run_single_predictor(FlankPredictor(), args)


def test_cli_processing_uses_full_protein_once():
    from .test_processing_predictor import BatchStubPredictor, StubPredictor

    sequence = "ACDEFGHIKLMNPQRSTVWY" * 5
    args = parse_args(["--predictor", "calis", "--sequence", sequence,
                       "--extract-subsequences", "--mhc-peptide-lengths", "9"])
    batch = BatchStubPredictor()
    rows = cli_script._run_single_predictor(batch, args)
    assert batch.batches == [[sequence]]
    assert [(p.offset, p.peptide) for p in rows] == [(i, sequence[i:i + 9]) for i in range(92)]
    model = StubPredictor({sequence: [0.2] * len(sequence)}, scoring="cterm")
    assert {p.score for p in cli_script._run_single_predictor(model, args)} == {0.2}


@pytest.mark.parametrize("flag", ["--min-score", "--max-affinity", "--max-percentile-rank"])
@pytest.mark.parametrize("threshold", ["nan", "inf", "-inf"])
def test_invalid_cli_thresholds_rejected(flag, threshold, capsys):
    with pytest.raises(SystemExit):
        parse_args(["--predictor", "calis", "--sequence", "SIINFEKLA", f"{flag}={threshold}"])
    assert "threshold must be finite" in capsys.readouterr().err


def test_cli_missing_filter_field_is_exempt_but_other_cutoffs_still_apply():
    args = parse_args(["--predictor", "calis", "--sequence", "SIINFEKLA", "--max-affinity", "1"])
    df = run_predictor(args).to_dataframe()
    assert len(cli_script.apply_filters(df, args)) == 1
    args.min_score = 1.0
    assert cli_script.apply_filters(df, args).empty


@pytest.mark.parametrize("fault", ["reversed", "missing", "unexpected"])
def test_cli_validates_native_protein_scan_results(fault):
    from .test_processing_predictor import BatchStubPredictor

    class DamagedScan(BatchStubPredictor):
        def predict_proteins(self, sequence_dict, peptide_lengths=None):
            results = super().predict_proteins(sequence_dict, peptide_lengths)
            if fault == "unexpected":
                results["unknown"] = []
            elif fault == "missing":
                results["seq_0"].pop()
            else:
                results["seq_0"].reverse()
            return results

    args = parse_args(["--predictor", "calis", "--sequence", "SIINFEKLAA",
                       "--extract-subsequences", "--mhc-peptide-lengths", "9"])
    with pytest.raises(ValueError):
        cli_script._run_single_predictor(DamagedScan(), args)
