from contextlib import suppress
import os

import pytest

from mhctools.base_commandline_predictor import BaseCommandlinePredictor
from mhctools.binding_prediction import BindingPrediction
from mhctools.binding_prediction_collection import BindingPredictionCollection
from mhctools.pred import COLUMNS, Kind
from mhctools.unsupported_allele import UnsupportedAllele


class _PairStubPredictor(BaseCommandlinePredictor):
    def __init__(self, supported_alleles=None):
        if supported_alleles is None:
            supported_alleles = ["HLA-A*02:01", "HLA-B*07:02"]
        self.program_name = "fakepan"
        self.peptide_mode_flags = ["-p"]
        self.allele_flag = "-a"
        self.length_flag = "-l"
        self.input_file_flag = "-f"
        self.supported_alleles_flag = "-listMHC"
        self.tempdir_flag = None
        self.extra_flags = []
        self.alleles = ["HLA-A*02:01"]
        self._supported_allele_names = set(supported_alleles)
        self._allele_cli_names = {"HLA-A*02:01": "HLA-A*02:01"}
        self.max_alleles_per_command = 1
        self.max_peptides_per_file = 10 ** 4
        self.process_limit = -1
        self.group_peptides_by_length = False
        self.default_peptide_lengths = [9]
        self.allow_X_in_peptides = False
        self.allow_lowercase_in_peptides = False
        self.min_peptide_length = 8
        self.max_peptide_length = None
        self.parse_output_fn = None
        self.parse_to_preds_fn = None
        self.calls = []

    def prepare_allele_name(self, allele_name):
        return allele_name

    def run_commands_and_collect_predictions(
            self, commands, input_filenames, temp_dir_list,
            sequence_key_mapping=None):
        predictions = []
        for output_file, command in commands.items():
            allele_arg = command[command.index("-a") + 1]
            alleles = allele_arg.split(",")
            input_filename = command[-1]
            with open(input_filename) as input_file:
                peptides = [
                    line.strip()
                    for line in input_file
                    if line.strip()]
            self.calls.append((alleles, peptides))
            for allele in alleles:
                for peptide in peptides:
                    predictions.append(BindingPrediction(
                        peptide=peptide,
                        allele=allele,
                        affinity=float(len(peptide) + len(allele)),
                        prediction_method_name=self.program_name))
            output_file.close()
            _silent_remove(output_file.name)
        for input_filename in input_filenames:
            _silent_remove(input_filename)
        return BindingPredictionCollection(predictions)


def _silent_remove(path):
    with suppress(OSError):
        os.remove(path)


def test_predict_pairs_groups_by_allele_and_preserves_input_order():
    predictor = _PairStubPredictor()

    results = predictor.predict_pairs(
        ["SIINFEKLL", "GILGFVFTL", "NLVPMVATV", "SIINFEKLL"],
        ["HLA-B*07:02", "HLA-A*02:01", "HLA-B*07:02", "HLA-A*02:01"])

    assert predictor.calls == [
        (["HLA-B*07:02"], ["SIINFEKLL", "NLVPMVATV"]),
        (["HLA-A*02:01"], ["GILGFVFTL", "SIINFEKLL"]),
    ]
    assert len(results) == 4
    assert [result.preds[0].peptide for result in results] == [
        "SIINFEKLL", "GILGFVFTL", "NLVPMVATV", "SIINFEKLL"]
    assert [result.preds[0].allele for result in results] == [
        "HLA-B*07:02", "HLA-A*02:01", "HLA-B*07:02", "HLA-A*02:01"]
    assert all(result.preds[0].kind == Kind.pMHC_affinity
               for result in results)
    assert all(result.preds[0].predictor_name == "fakepan"
               for result in results)


def test_predict_pairs_accepts_pair_iterable():
    predictor = _PairStubPredictor()

    results = predictor.predict_pairs([
        ("SIINFEKLL", "HLA-B*07:02"),
        ("GILGFVFTL", "HLA-A*02:01"),
    ])

    assert [result.preds[0].peptide for result in results] == [
        "SIINFEKLL", "GILGFVFTL"]
    assert [result.preds[0].allele for result in results] == [
        "HLA-B*07:02", "HLA-A*02:01"]


def test_predict_pairs_rejects_length_mismatch():
    predictor = _PairStubPredictor()

    with pytest.raises(ValueError) as e:
        predictor.predict_pairs(["SIINFEKLL"], [
            "HLA-A*02:01", "HLA-B*07:02"])

    assert "peptides length 1 != alleles length 2" in str(e.value)
    assert predictor.calls == []


def test_predict_pairs_rejects_malformed_pair_iterable():
    predictor = _PairStubPredictor()

    with pytest.raises(ValueError, match="Expected .* pairs"):
        predictor.predict_pairs(["SIINFEKLL"])

    assert predictor.calls == []


def test_predict_pairs_dataframe_is_canonical_schema():
    predictor = _PairStubPredictor()

    df = predictor.predict_pairs_dataframe(
        ["SIINFEKLL", "GILGFVFTL"],
        ["HLA-B*07:02", "HLA-A*02:01"],
        sample_name="sample-1")

    assert list(df.columns) == list(COLUMNS)
    assert len(df) == 2
    assert df["sample_name"].tolist() == ["sample-1", "sample-1"]
    assert df["peptide"].tolist() == ["SIINFEKLL", "GILGFVFTL"]
    assert df["allele"].tolist() == ["HLA-B*07:02", "HLA-A*02:01"]


def test_predict_pairs_raises_unsupported_allele_before_running_commands():
    predictor = _PairStubPredictor(supported_alleles=["HLA-A*02:01"])

    with pytest.raises(UnsupportedAllele, match="HLA-B"):
        predictor.predict_pairs(["SIINFEKLL"], ["HLA-B*07:02"])

    assert predictor.calls == []


def test_predict_pairs_dataframe_empty_result_has_canonical_columns():
    predictor = _PairStubPredictor()

    df = predictor.predict_pairs_dataframe([], [])

    assert list(df.columns) == list(COLUMNS)
    assert df.empty


def test_predict_pairs_skip_unsupported_scores_supported_and_nones_the_rest():
    predictor = _PairStubPredictor(supported_alleles=["HLA-A*02:01"])

    results = predictor.predict_pairs(
        ["SIINFEKLL", "GILGFVFTL", "NLVPMVATV"],
        ["HLA-A*02:01", "HLA-B*07:02", "HLA-A*02:01"],
        skip_unsupported=True)

    # length and order preserved; the unsupported allele's pair is None
    assert len(results) == 3
    assert results[1] is None
    assert [r.preds[0].peptide for r in results if r is not None] == [
        "SIINFEKLL", "NLVPMVATV"]
    assert [r.preds[0].allele for r in results if r is not None] == [
        "HLA-A*02:01", "HLA-A*02:01"]
    # the unsupported allele never reached the command runner
    assert predictor.calls == [(["HLA-A*02:01"], ["SIINFEKLL", "NLVPMVATV"])]


def test_predict_pairs_skip_unsupported_warns_which_alleles(caplog):
    predictor = _PairStubPredictor(supported_alleles=["HLA-A*02:01"])

    with caplog.at_level("WARNING"):
        predictor.predict_pairs(
            ["SIINFEKLL"], ["HLA-B*07:02"], skip_unsupported=True)

    assert "HLA-B*07:02" in caplog.text


def test_predict_pairs_skip_unsupported_all_unsupported_is_all_none():
    predictor = _PairStubPredictor(supported_alleles=["HLA-A*02:01"])

    results = predictor.predict_pairs(
        ["SIINFEKLL", "GILGFVFTL"],
        ["HLA-B*07:02", "HLA-C*07:02"],
        skip_unsupported=True)

    assert results == [None, None]
    assert predictor.calls == []


def test_predict_pairs_dataframe_skip_unsupported_omits_unsupported_rows():
    predictor = _PairStubPredictor(supported_alleles=["HLA-A*02:01"])

    df = predictor.predict_pairs_dataframe(
        ["SIINFEKLL", "GILGFVFTL", "NLVPMVATV"],
        ["HLA-A*02:01", "HLA-B*07:02", "HLA-A*02:01"],
        skip_unsupported=True)

    assert list(df.columns) == list(COLUMNS)
    assert df["peptide"].tolist() == ["SIINFEKLL", "NLVPMVATV"]
    assert df["allele"].tolist() == ["HLA-A*02:01", "HLA-A*02:01"]


def test_predict_pairs_dataframe_skip_unsupported_all_unsupported_is_empty():
    predictor = _PairStubPredictor(supported_alleles=["HLA-A*02:01"])

    df = predictor.predict_pairs_dataframe(
        ["SIINFEKLL"], ["HLA-B*07:02"], skip_unsupported=True)

    assert list(df.columns) == list(COLUMNS)
    assert df.empty


# ---- alleles optional at construction ---------------------------------------

def test_base_predictor_alleles_optional_normalizes_to_empty():
    from mhctools.base_predictor import BasePredictor

    assert BasePredictor(default_peptide_lengths=[9]).alleles == []
    assert BasePredictor(alleles=None, default_peptide_lengths=[9]).alleles == []
    # an allele passed as a bare string still works
    assert BasePredictor(
        alleles="HLA-A*02:01", default_peptide_lengths=[9]).alleles == ["HLA-A*02:01"]


def test_predict_pairs_works_without_constructor_alleles():
    predictor = _PairStubPredictor()
    predictor.alleles = []          # built for the pairs workflow, no default alleles

    results = predictor.predict_pairs(
        ["SIINFEKLL", "GILGFVFTL"], ["HLA-A*02:01", "HLA-B*07:02"])

    assert [r.preds[0].peptide for r in results] == ["SIINFEKLL", "GILGFVFTL"]


def test_predict_without_alleles_raises_rather_than_returning_nothing():
    predictor = _PairStubPredictor()
    predictor.alleles = []

    with pytest.raises(ValueError, match="without alleles"):
        predictor.predict(["SIINFEKLL"])
    with pytest.raises(ValueError, match="without alleles"):
        predictor.predict_peptides(["SIINFEKLL"])
    assert predictor.calls == []    # guarded before running any command


@pytest.mark.parametrize("group_by_length", [False, True])
def test_predict_peptides_accepts_one_shot_inputs(group_by_length):
    predictor = _PairStubPredictor()
    predictor.group_peptides_by_length = group_by_length
    peptides = ["SIINFEKL", "GILGFVFTL"]
    results = predictor.predict_peptides(iter(peptides))
    assert sorted(p.peptide for p in results) == sorted(peptides)
    assert len(predictor.predict_peptides(iter(()))) == 0


@pytest.mark.parametrize("group_by_length", [False, True])
def test_input_files_accept_iterators_without_a_size_limit(group_by_length):
    from pathlib import Path
    from mhctools.input_file_formats import create_input_peptides_files

    peptides = ["SIINFEKL", "GILGFVFTL", "NLVPMVATV"]
    paths = create_input_peptides_files(iter(peptides), group_by_length=group_by_length)
    try:
        groups = [Path(path).read_text().splitlines() for path in paths]
        assert groups == ([peptides[:1], peptides[1:]] if group_by_length else [peptides])
    finally:
        for path in paths:
            os.unlink(path)


def test_failing_peptide_iterator_removes_partial_input_files(tmp_path, monkeypatch):
    import tempfile
    from mhctools.input_file_formats import create_input_peptides_files

    monkeypatch.setattr(tempfile, "tempdir", str(tmp_path))

    def interrupted():
        yield "SIINFEKL"
        yield "GILGFVFTL"
        raise ValueError("input interrupted")

    with pytest.raises(ValueError, match="input interrupted"):
        create_input_peptides_files(interrupted(), max_peptides_per_file=1)
    assert list(tmp_path.iterdir()) == []
