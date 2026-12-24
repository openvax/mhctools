"""Prediction results stay aligned even when backends group or reorder rows."""

import json

import pytest

from mhctools import BindingPrediction, BindingPredictionCollection, RandomBindingPredictor
from mhctools.base_commandline_predictor import BaseCommandlinePredictor
from mhctools.base_predictor import BasePredictor
from mhctools.pred import COLUMNS, Kind, Prediction


ALLELES = ["HLA-A*02:01", "HLA-B*07:02"]
PEPTIDES = ["GILGFVFTL", "SIINFEKL", "NLVPMVATV", "GILGFVFTL", "SIINFEKL"]
VALUES = {"GILGFVFTL": 10.0, "SIINFEKL": 100.0, "NLVPMVATV": 1000.0}


def _binding_rows(peptides, alleles):
    # Deliberately return allele-major, length-sorted output.
    return [
        BindingPrediction(
            peptide=peptide, allele=allele, affinity=VALUES[peptide],
            prediction_method_name="fixture")
        for allele in alleles
        for peptide in sorted(peptides, key=len)
    ]


class _LegacyPredictor(BasePredictor):
    def predict_peptides(self, peptides):
        return BindingPredictionCollection(_binding_rows(peptides, self.alleles))


def test_unversioned_legacy_predictor_retains_the_original_empty_string():
    model = _LegacyPredictor(alleles=ALLELES, default_peptide_lengths=[9])
    assert model.predict_dataframe(["GILGFVFTL"]).predictor_version.tolist() == ["", ""]


@pytest.fixture(params=["base", "commandline-legacy", "commandline-native"])
def predictor(request, monkeypatch):
    if request.param == "base":
        return _LegacyPredictor(alleles=ALLELES, default_peptide_lengths=[9])

    monkeypatch.setattr(
        BaseCommandlinePredictor, "_determine_supported_alleles",
        staticmethod(lambda *args: set(ALLELES)))

    def run_commands(commands, **kwargs):
        for output, command in commands.items():
            with open(command[command.index("-f") + 1]) as source:
                peptides = source.read().splitlines()
            alleles = command[command.index("-a") + 1].split(",")
            rows = []
            for bp in _binding_rows(peptides, alleles):
                rows.append(bp.to_pred().to_dict())
                if request.param == "commandline-native":
                    rows.append(Prediction(
                        peptide=bp.peptide, allele=bp.allele,
                        kind=Kind.pMHC_presentation, score=0.75,
                        predictor_name="fixture", predictor_version="1.2").to_dict())
            output.write(json.dumps(rows))
            output.flush()

    monkeypatch.setattr(
        "mhctools.base_commandline_predictor.run_multiple_commands_redirect_stdout",
        run_commands)

    def parse_legacy(stdout, sequence_key_mapping, prediction_method_name):
        return BindingPredictionCollection([
            BindingPrediction.from_pred(Prediction.from_dict(row))
            for row in json.loads(stdout)])

    def parse_native(stdout, sequence_key_mapping, predictor_name):
        return [Prediction.from_dict(row) for row in json.loads(stdout)]

    result = BaseCommandlinePredictor(
        program_name="fixture", alleles=ALLELES,
        parse_output_fn=parse_legacy,
        parse_to_preds_fn=(
            parse_native if request.param == "commandline-native" else None),
        supported_alleles_flag="-list", input_file_flag="-f",
        length_flag="-l", allele_flag="-a",
        group_peptides_by_length=True, max_peptides_per_file=1,
        max_alleles_per_command=1)
    # Keep the fake command's spellings canonical, like its output.
    result._allele_cli_names = {allele: allele for allele in ALLELES}
    return result


def test_predict_preserves_order_duplicates_and_all_scores(predictor):
    results = predictor.predict(iter(PEPTIDES))

    assert [result.peptide for result in results] == PEPTIDES
    for peptide, result in zip(PEPTIDES, results):
        assert result.alleles == set(ALLELES)
        assert len(result.preds) == len(ALLELES) * len(result.kinds)
        assert all(pred.peptide == peptide for pred in result.preds)
        assert all(pred.value == VALUES[peptide]
                   for pred in result.preds if pred.kind == Kind.pMHC_affinity)
        assert all(pred.score == 0.75 and pred.predictor_version == "1.2"
                   for pred in result.preds if pred.kind == Kind.pMHC_presentation)
    assert results[0] == results[3]
    # PeptideResult is mutable: each occurrence must have its own container.
    results[0].preds = ()
    assert results[3].preds


def test_predict_dataframe_preserves_occurrence_blocks(predictor):
    frame = predictor.predict_dataframe(PEPTIDES, sample_name="sample")
    rows_per_input = len(ALLELES) * frame.kind.nunique()
    assert frame.peptide.tolist() == [
        peptide for peptide in PEPTIDES for _ in range(rows_per_input)]
    assert frame.sample_name.tolist() == ["sample"] * len(frame)
    assert list(frame.columns) == list(COLUMNS)


def test_predict_empty_input(predictor):
    assert predictor.predict([]) == []
    frame = predictor.predict_dataframe([])
    assert frame.empty
    assert list(frame.columns) == list(COLUMNS)


@pytest.mark.parametrize("missing", ["peptide", "allele", "all"])
def test_predict_rejects_missing_predictions(predictor, monkeypatch, missing):
    original = _binding_rows

    def incomplete_rows(peptides, alleles):
        return [bp for bp in original(peptides, alleles)
                if missing != "all"
                and not (missing == "peptide" and bp.peptide == PEPTIDES[1])
                and not (missing == "allele" and bp.allele == ALLELES[1])]

    monkeypatch.setattr(__name__ + "._binding_rows", incomplete_rows)
    with pytest.raises(ValueError, match="Missing predictions|No parseable predictions"):
        predictor.predict(PEPTIDES)


def test_random_predictor_preserves_occurrences_without_duplicating_allele_rows():
    results = RandomBindingPredictor(alleles=ALLELES).predict(PEPTIDES)
    assert [result.peptide for result in results] == PEPTIDES
    assert all(len(result.preds) == len(ALLELES) for result in results)


def test_scalar_sequence_is_one_request(predictor):
    peptide = PEPTIDES[0]
    assert [r.peptide for r in predictor.predict(peptide)] == [peptide]


def test_scalar_peptides_in_multisample_and_legacy_api():
    from mhctools import MultiSample

    peptide = PEPTIDES[0]
    samples = MultiSample({"a": [ALLELES[0]], "b": [ALLELES[1]]}, RandomBindingPredictor)
    assert samples.predict_dataframe(peptide).peptide.tolist() == [peptide, peptide]
    rows = RandomBindingPredictor(ALLELES).predict_peptides(peptide)
    assert [r.peptide for r in rows] == [peptide, peptide]


def test_unflanked_batch_restores_source_length_and_offset_order():
    proteins = {"second": "SIINFEKLAAA", "first": "AAAAAAAAAA"}
    model = RandomBindingPredictor()
    results = model.predict_proteins(proteins, peptide_lengths=iter([9, 8]))
    assert list(results) == list(proteins)
    for source, sequence in proteins.items():
        assert [(r.peptide, r.offset, r.source_sequence_name) for r in results[source]] == [
            (sequence[i:i + length], i, source)
            for length in [9, 8] for i in range(len(sequence) - length + 1)]
    assert results["first"][0].affinity.value == results["first"][1].affinity.value


def test_scan_preserves_excluded_mixmhcpred_windows_and_empty_references():
    from mhctools import MixMHCpred, Panel

    model = MixMHCpred(alleles=[ALLELES[0]], exclude_peptides_with_cysteine=True)
    peptide = "CILGFVFTL"
    windows, refs = model.predict_proteins_with_references(
        {"source": peptide}, [9], [peptide])
    assert [r.preds for r in windows["source"]] == [()]
    assert refs[peptide].preds == ()
    panel = Panel([model, RandomBindingPredictor()])
    row, = panel.predict_proteins({"source": peptide}, [9])["source"]
    assert row.peptide == peptide and row.affinity is not None


@pytest.mark.parametrize("fault", ["missing", "extra", "swapped", "mixed"])
def test_unflanked_scan_rejects_bad_batch_before_relocation(fault):
    class Broken(RandomBindingPredictor):
        def predict(self, peptides):
            x, y = super().predict(peptides)
            if fault == "mixed":
                x.preds += y.preds
            return {"missing": [x], "extra": [x, y, x],
                    "swapped": [y, x], "mixed": [x, y]}[fault]

    with pytest.raises(ValueError):
        Broken().predict_proteins({"s": "SIINFEKLAA"}, [9])


@pytest.mark.parametrize("bad", [0, [], iter([]), [False], [-1]])
def test_scan_rejects_invalid_explicit_lengths(bad):
    with pytest.raises(ValueError, match="positive|non-empty"):
        RandomBindingPredictor().predict_proteins({"s": "SIINFEKLAA"}, bad)


def test_repeated_proteins_require_distinct_source_names():
    peptide = PEPTIDES[0]
    model = RandomBindingPredictor()
    with pytest.raises(ValueError, match="distinct.*names"):
        model.predict_proteins([peptide, peptide], [9])
    assert list(model.predict_proteins({"x": peptide, "y": peptide}, 9)) == ["x", "y"]


def test_canonical_allele_order_follows_first_occurrence_even_with_aliases():
    for alleles in (ALLELES, ALLELES[::-1]):
        model = RandomBindingPredictor([*alleles, "B0702", "A0201"])
        assert [r.allele for r in model.predict(PEPTIDES[0])[0].preds] == alleles
