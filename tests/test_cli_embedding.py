"""Embedding the shared options in cached-report and fresh-prediction workflows."""

import csv
from argparse import ArgumentParser

import pytest

from mhctools.cli import (
    add_mhc_args,
    make_mhc_arg_parser,
    mhc_alleles_from_args,
    mhc_binding_predictor_from_args,
    predictors_from_args,
)
from mhctools.cli.args import _LazyPredictor
from mhctools.cli.script import main


def _optional_parser():
    parser = ArgumentParser()
    add_mhc_args(parser, predictor_required=False)
    return parser


@pytest.mark.parametrize("tokens, expected", [
    (["HLA-A*02:01", "HLA-B*07:02"], ["HLA-A*02:01", "HLA-B*07:02"]),
    (["HLA-A*02:01,HLA-B*07:02"], ["HLA-A*02:01", "HLA-B*07:02"]),
    (["HLA-A*02:01 HLA-B*07:02"], ["HLA-A*02:01", "HLA-B*07:02"]),
    (["HLA-A*02:01,HLA-B*07:02", "HLA-C*07:02"],
     ["HLA-A*02:01", "HLA-B*07:02", "HLA-C*07:02"]),
    (["H2-Kb", "H2-Db"], ["H2-K*b", "H2-D*b"]),
])
def test_allele_arguments_preserve_the_string_contract(tokens, expected):
    args = _optional_parser().parse_args(["--mhc-alleles", *tokens])
    assert isinstance(args.mhc_alleles, str)
    assert mhc_alleles_from_args(args) == expected


def test_multiple_allele_arguments_combine_with_file_and_predict(tmp_path):
    allele_file = tmp_path / "alleles.txt"
    allele_file.write_text("HLA-C*07:02\n")
    args = _optional_parser().parse_args([
        "--mhc-alleles", "HLA-A*02:01", "HLA-B*07:02",
        "--mhc-alleles-file", str(allele_file), "--mhc-predictor", "random",
        "--mhc-peptide-lengths", "8",
    ])
    predictor, = predictors_from_args(args)
    predictions = predictor.predict(["SIINFEKL"])
    assert {entry.allele for peptide in predictions for entry in peptide.preds} == {
        "HLA-A*02:01", "HLA-B*07:02", "HLA-C*07:02"}


def test_repeated_allele_option_keeps_the_last_occurrence(caplog):
    args = _optional_parser().parse_args([
        "--mhc-alleles", "HLA-A*02:01", "HLA-B*07:02",
        "--mhc-alleles", "HLA-C*07:02",
    ])
    assert mhc_alleles_from_args(args) == ["HLA-C*07:02"]
    assert "Repeated --mhc-alleles replaces earlier values" in caplog.text


def test_allele_option_requires_a_value():
    with pytest.raises(SystemExit) as exc:
        _optional_parser().parse_args(["--mhc-alleles", "--mhc-predictor", "random"])
    assert exc.value.code == 2


@pytest.mark.parametrize("option", ["--peptide-lengths", "--mhc-peptide-lengths"])
def test_repeated_length_groups_reach_the_predictor_in_order(option):
    parser = _optional_parser()
    args = parser.parse_args([
        "--predictor", "random", "--mhc-alleles", "A0201", option, "10-11", option, "8,9"])
    predictor, = predictors_from_args(args)
    assert predictor.default_peptide_lengths == [10, 11, 8, 9]
    assert parser.parse_args([]).mhc_peptide_lengths is None


@pytest.mark.parametrize("option", ["--peptide-lengths", "--mhc-peptide-lengths"])
def test_overlapping_length_groups_are_rejected(option, capsys):
    with pytest.raises(SystemExit) as error:
        _optional_parser().parse_args([option, "8-10", option, "10-11"])
    assert error.value.code == 2
    assert "Repeated peptide lengths: [10]" in capsys.readouterr().err


def test_explicit_lengths_replace_an_embedding_app_default():
    parser = _optional_parser()
    parser.set_defaults(mhc_peptide_lengths=[12])
    args = parser.parse_args(["--mhc-peptide-lengths", "8", "--mhc-peptide-lengths", "9"])
    assert args.mhc_peptide_lengths == [8, 9]
    assert parser.parse_args([]).mhc_peptide_lengths == [12]


def test_repeated_lengths_preserve_all_scan_windows(tmp_path):
    output = tmp_path / "predictions.csv"
    main(["--sequence", "SIINFEKLA", "--extract-subsequences",
          "--predictor", "random", "--mhc-alleles", "A0201",
          "--mhc-peptide-lengths", "8", "--mhc-peptide-lengths", "9",
          "--output-csv", str(output)])
    with output.open(newline="") as stream:
        peptides = sorted(row["peptide"] for row in csv.DictReader(stream))
    assert peptides == ["IINFEKLA", "SIINFEKL", "SIINFEKLA"]


def test_cached_report_parses_options_without_loading_models(monkeypatch, tmp_path):
    def unexpected_resolution(self):
        pytest.fail("Parsing cached-report options resolved a predictor")

    monkeypatch.setattr(_LazyPredictor, "_resolve", unexpected_resolution)
    parser = _optional_parser()
    parser.add_argument("--replay", action="store_true")
    missing_alleles = tmp_path / "not-loaded.txt"
    args = parser.parse_args([
        "--replay", "--mhc-alleles-file", str(missing_alleles),
        "--mhc-alleles", "HLA-A*02:01", "--mhc-peptide-lengths", "8-9",
        "--mhc-predictor-models-path", "/unused/models",
    ])

    assert args.replay is True
    assert args.mhc_predictor is None
    assert args.mhc_alleles_file == str(missing_alleles)
    assert args.mhc_alleles == "HLA-A*02:01"
    assert args.mhc_peptide_lengths == [8, 9]
    assert args.mhc_predictor_models_path == "/unused/models"


def test_optional_parser_can_run_an_explicit_predictor():
    args = _optional_parser().parse_args([
        "--mhc-predictor", "random", "--mhc-alleles", "HLA-A*02:01",
        "--mhc-peptide-lengths", "8",
    ])

    predictor, = predictors_from_args(args)
    result, = predictor.predict(["SIINFEKL"])

    assert result.peptide == "SIINFEKL"
    assert result.affinity.allele == "HLA-A*02:01"
    assert predictor.default_peptide_lengths == [8]


@pytest.mark.parametrize("factory", [predictors_from_args, mhc_binding_predictor_from_args])
def test_fresh_prediction_requires_a_nonempty_selection(factory):
    args = _optional_parser().parse_args([])
    with pytest.raises(ValueError, match="MHC predictor required.*--mhc-predictor"):
        factory(args)


@pytest.mark.parametrize("bad", ["not-a-predictor", ","])
def test_optional_parser_still_validates_predictor_names(bad):
    with pytest.raises(SystemExit) as exc:
        _optional_parser().parse_args(["--mhc-predictor", bad])
    assert exc.value.code == 2


def test_optional_parser_still_requires_alleles_for_fresh_mhc_prediction():
    args = _optional_parser().parse_args(["--mhc-predictor", "random"])
    with pytest.raises(ValueError, match="MHC alleles required"):
        predictors_from_args(args)


def test_default_parser_requires_a_predictor(capsys):
    with pytest.raises(SystemExit) as exc:
        make_mhc_arg_parser().parse_args([])
    assert exc.value.code == 2
    assert "required: --predictor/--mhc-predictor" in capsys.readouterr().err


def test_standalone_prediction_cli_requires_a_predictor(capsys):
    with pytest.raises(SystemExit) as exc:
        main(["--sequence", "SIINFEKL", "--mhc-alleles", "HLA-A*02:01"])
    assert exc.value.code == 2
    assert "required: --predictor/--mhc-predictor" in capsys.readouterr().err


def test_unified_predictor_aliases_share_mhc_destinations():
    args = make_mhc_arg_parser().parse_args([
        "--predictor", "random", "calis",
        "--predictor-path", "/opt/bin/custom",
        "--predictor-models-path", "/opt/models",
        "--mhc-alleles", "HLA-A*02:01",
    ])
    assert args.mhc_predictor == [["random"], ["calis"]]
    assert args.mhc_predictor_path == "/opt/bin/custom"
    assert args.mhc_predictor_models_path == "/opt/models"

    comma_args = make_mhc_arg_parser().parse_args([
        "--predictor", "random,calis",
        "--mhc-alleles", "HLA-A*02:01",
    ])
    predictors = predictors_from_args(comma_args)
    assert [type(p).__name__ for p in predictors] == [
        "RandomBindingPredictor", "Calis"]

    # Backwards-compatible --mhc-predictor* flags still populate the same fields.
    legacy = make_mhc_arg_parser().parse_args([
        "--mhc-predictor", "calis",
        "--mhc-predictor-path", "/legacy/bin",
        "--mhc-predictor-models-path", "/legacy/models",
    ])
    assert legacy.mhc_predictor == [["calis"]]
    assert legacy.mhc_predictor_path == "/legacy/bin"
    assert legacy.mhc_predictor_models_path == "/legacy/models"


def test_repeated_predictor_flags_accumulate_in_order():
    args = make_mhc_arg_parser().parse_args([
        "--predictor", "random",
        "--predictor", "calis", "cavaco",
        "--mhc-predictor", "pepsickle",
        "--mhc-alleles", "HLA-A*02:01",
    ])
    assert args.mhc_predictor == [["random"], ["calis"], ["cavaco"], ["pepsickle"]]

    predictors = predictors_from_args(args)
    assert [type(p).__name__ for p in predictors] == [
        "RandomBindingPredictor", "Calis", "CavacoHalfLife", "Pepsickle"]


def test_embedded_parser_does_not_collide_with_host_num_workers_or_device(tmp_path):
    """Regression test for #947: host CLIs (isovar/vaxrank) own --num-workers."""
    from tests.snapshot_fixtures import populate_snapshot

    host_parser = ArgumentParser()
    host_parser.add_argument("--num-workers", type=int, default=1)
    host_parser.add_argument("--device", default="host-default")
    add_mhc_args(host_parser, predictor_required=False)

    # Host defaults must not bleed into predictors_from_args() or crash
    # predictors that do not accept device/num_workers (e.g. random, calis).
    args = host_parser.parse_args([
        "--mhc-predictor", "random",
        "--mhc-alleles", "HLA-A*02:01",
    ])
    assert args.num_workers == 1
    assert args.device == "host-default"
    assert args.mhc_num_workers is None
    assert args.mhc_device is None
    [pred] = predictors_from_args(args)
    assert type(pred).__name__ == "RandomBindingPredictor"

    # Host parser also stays collision-free when host flags are added AFTER
    # add_mhc_args().
    reverse_parser = ArgumentParser()
    add_mhc_args(reverse_parser, predictor_required=False)
    reverse_parser.add_argument("--num-workers", type=int, default=4)
    reverse_parser.add_argument("--device", default="host-gpu")

    big_home = populate_snapshot(tmp_path / "bigmhc", "bigmhc")
    rev_args = reverse_parser.parse_args([
        "--num-workers", "8",
        "--device", "host-cpu",
        "--mhc-predictor", "bigmhc-el",
        "--mhc-predictor-path", str(big_home),
        "--mhc-alleles", "HLA-A*02:01",
        "--mhc-device", "cpu",
        "--mhc-num-workers", "2",
    ])
    assert rev_args.num_workers == 8
    assert rev_args.device == "host-cpu"
    assert rev_args.mhc_device == "cpu"
    assert rev_args.mhc_num_workers == 2
    [big_pred] = predictors_from_args(rev_args)
    assert big_pred.device == "cpu"
    assert big_pred._requested_num_workers == 2

    # Unsupported predictor still rejects explicit --mhc-num-workers / --mhc-device.
    bad_args = host_parser.parse_args([
        "--mhc-predictor", "calis",
        "--mhc-num-workers", "2",
    ])
    with pytest.raises(ValueError, match="--mhc-num-workers"):
        predictors_from_args(bad_args)

    # Standalone parser keeps both prefixed and unprefixed aliases.
    standalone_args = make_mhc_arg_parser().parse_args([
        "--predictor", "bigmhc-el",
        "--predictor-path", str(big_home),
        "--mhc-alleles", "HLA-A*02:01",
        "--mhc-device", "cpu",
        "--mhc-num-workers", "3",
    ])
    assert standalone_args.mhc_device == "cpu"
    assert standalone_args.mhc_num_workers == 3
    [standalone_pred] = predictors_from_args(standalone_args)
    assert standalone_pred.device == "cpu"
    assert standalone_pred._requested_num_workers == 3


def test_host_predictor_extension_and_options_share_one_parser(tmp_path):
    parser = ArgumentParser()
    parser.add_argument("--num-workers", type=int)
    add_mhc_args(parser, predictor_required=False, extra_predictors=("host-model",),
                 predictor_list_command="host list-predictors")
    help_text = " ".join(parser.format_help().split())
    assert "host list-predictors" in help_text and "Available:" not in help_text
    assert "--mixmhcpred-python" not in help_text
    models, runtime = help_text.split("Predictor runtime:")
    assert "Predictors and alleles:" in models and "--peptide-lengths" in models
    assert "--predictor-path" in runtime and "--mhc-num-workers" in runtime
    defaults = parser.parse_args([])
    assert defaults.mhc_predictor is None
    assert (defaults.mhc_peptide_lengths or defaults.mhc_epitope_lengths) is None
    path = tmp_path / "alleles.txt"
    path.write_text("HLA-C*07:02\n")
    args = parser.parse_args([
        "--predictor", "host-model,random", "--mhc-predictor", "calis", "netmhcpan42f",
        "--alleles", "A0201", "--alleles-file", str(path),
        "--peptide-lengths", "8-9", "--mhc-peptide-lengths", "11",
        "--num-workers", "3", "--mhc-num-workers", "2"])
    assert args.mhc_predictor == [["host-model", "random"], ["calis"], ["netmhcpan42f"]]
    assert mhc_alleles_from_args(args) == ["HLA-A*02:01", "HLA-C*07:02"]
    assert args.mhc_peptide_lengths == [8, 9, 11]
    assert (args.num_workers, args.mhc_num_workers) == (3, 2)
    action = next(a for a in parser._actions if a.dest == "mhc_predictor")
    assert action.completer(prefix="random,host") == ["random,host-model"]
    with pytest.raises(SystemExit):
        _optional_parser().parse_args(["--predictor", "host-model"])
