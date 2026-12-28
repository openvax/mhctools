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

import pandas as pd
import pytest

from mhctools.pred import (
    COLUMNS,
    FIELD_BEST_DIRECTIONS,
    Kind,
    MHC_CLASS_VALUES,
    MHC_DEPENDENCE_VALUES,
    MeasurementContext,
    PeptideResult,
    Prediction,
    VALUE_BEST_DIRECTIONS,
    best_direction,
    preds_from_rows,
)
from mhctools.sample import MultiSample
from mhctools.base_predictor import BasePredictor
from mhctools.binding_prediction import BindingPrediction
from mhctools.binding_prediction_collection import BindingPredictionCollection
from mhctools.netmhc_pan41 import NetMHCpan41
from mhctools.netmhcstabpan import NetMHCstabpan
from mhctools.netmhcii_pan import NetMHCIIpan4, NetMHCIIpan43
from mhctools.random_predictor import RandomBindingPredictor


# -- Prediction --

def test_pred_basic():
    p = Prediction(
        kind=Kind.pMHC_affinity,
        score=0.85,
        peptide="SIINFEKL",
        allele="HLA-A*02:01",
        value=120.5,
        percentile_rank=0.8,
    )
    assert p.score == 0.85
    assert p.value == 120.5
    assert p.peptide == "SIINFEKL"
    assert p.allele == "HLA-A*02:01"
    assert p.kind == Kind.pMHC_affinity


def test_pred_frozen():
    p = Prediction(kind=Kind.pMHC_affinity, score=0.5)
    with pytest.raises(AttributeError):
        p.score = 0.9


def test_pred_to_row():
    p = Prediction(
        kind=Kind.pMHC_affinity,
        score=0.85,
        peptide="SIINFEKL",
        allele="HLA-A*02:01",
    )
    row = p.to_row(sample_name="pat001")
    assert row["sample_name"] == "pat001"
    assert row["peptide"] == "SIINFEKL"
    assert row["kind"] == "pMHC_affinity"
    assert set(row.keys()) == set(COLUMNS)


def test_pred_defaults():
    p = Prediction(kind=Kind.antigen_processing, score=0.7)
    assert p.peptide == ""
    assert p.allele == ""
    assert p.n_flank == ""
    assert p.c_flank == ""
    assert p.value is None
    assert p.percentile_rank is None


def test_pred_repr():
    p = Prediction(kind=Kind.pMHC_affinity, score=0.85, peptide="SIINFEKL",
             allele="HLA-A*02:01", value=120.5, percentile_rank=0.8,
             predictor_name="netMHCpan")
    r = repr(p)
    assert "SIINFEKL" in r
    assert "HLA-A*02:01" in r
    assert "pMHC_affinity" in r
    assert "score=0.85" in r
    assert "value=120.5" in r
    assert "rank=0.80%" in r
    assert "netMHCpan" in r
    assert str(p) == r


def test_pred_repr_minimal():
    p = Prediction(kind=Kind.proteasome_cleavage, score=0.5)
    r = repr(p)
    assert "score=0.5" in r
    assert "value" not in r
    assert "rank" not in r


def test_pred_to_dict_round_trip():
    p = Prediction(kind=Kind.pMHC_affinity, score=0.85, peptide="SIINFEKL",
             allele="HLA-A*02:01", value=120.5, percentile_rank=0.8)
    d = p.to_dict()
    assert d["kind"] == "pMHC_affinity"
    assert d["score"] == 0.85
    p2 = Prediction.from_dict(d)
    assert p == p2


def test_pred_to_dict_json_serializable():
    import json
    p = Prediction(kind=Kind.pMHC_affinity, score=0.85, peptide="SIINFEKL")
    s = json.dumps(p.to_dict(), allow_nan=False)
    p2 = Prediction.from_dict(json.loads(s))
    assert p == p2


@pytest.mark.parametrize("field", ["score", "value", "percentile_rank"])
@pytest.mark.parametrize(
    "invalid", [True, "0.5", float("nan"), float("inf"), float("-inf")])
def test_pred_rejects_non_finite_or_non_numeric_results(field, invalid):
    kwargs = {"kind": Kind.pMHC_affinity, "score": 0.5, field: invalid}
    with pytest.raises(ValueError, match=f"{field} must be a finite real number"):
        Prediction(**kwargs)


def test_pred_from_dict_rejects_non_finite_result():
    with pytest.raises(ValueError, match="score must be a finite real number"):
        Prediction.from_dict({
            "kind": Kind.immunogenicity,
            "score": float("nan"),
        })


@pytest.mark.parametrize(
    "invalid", [True, "1", float("nan"), float("inf"), float("-inf")])
def test_measurement_context_rejects_invalid_timepoint(invalid):
    with pytest.raises(ValueError, match="timepoint must be a finite real number"):
        MeasurementContext(
            estimate_type="observed",
            timepoint=invalid,
            time_unit="hours",
            time_origin="dose administration",
            series_id="study-1",
        )


def test_missing_prediction_cannot_carry_percentile_rank():
    context = MeasurementContext(estimate_type="ml_predicted", status="missing")
    with pytest.raises(ValueError, match="including percentile_rank"):
        Prediction(
            kind=Kind.pMHC_affinity,
            score=None,
            percentile_rank=1.0,
            measurement_context=context,
        )


def test_pred_eq():
    p1 = Prediction(kind=Kind.pMHC_affinity, score=0.85, peptide="SIINFEKL")
    p2 = Prediction(kind=Kind.pMHC_affinity, score=0.85, peptide="SIINFEKL")
    p3 = Prediction(kind=Kind.pMHC_affinity, score=0.50, peptide="SIINFEKL")
    assert p1 == p2
    assert p1 != p3


# -- PeptideResult --

def _make_pred_set():
    return preds_from_rows(
        [
            dict(kind=Kind.pMHC_affinity, allele="HLA-A*02:01",
                 score=0.85, value=120.5, percentile_rank=0.8),
            dict(kind=Kind.pMHC_affinity, allele="HLA-B*07:02",
                 score=0.42, value=5000.0, percentile_rank=15.0),
            dict(kind=Kind.pMHC_presentation, allele="HLA-A*02:01",
                 score=0.92, percentile_rank=0.3),
            dict(kind=Kind.pMHC_presentation, allele="HLA-B*07:02",
                 score=0.15, percentile_rank=12.0),
            dict(kind=Kind.antigen_processing, score=0.85),
        ],
        peptide="SIINFEKL",
        predictor_name="mhcflurry",
        predictor_version="2.1",
    )


def test_preds_from_rows():
    ps = _make_pred_set()
    assert len(ps.preds) == 5
    for p in ps.preds:
        assert p.peptide == "SIINFEKL"
        assert p.predictor_name == "mhcflurry"


def test_peptide_result_repr():
    ps = _make_pred_set()
    r = repr(ps)
    assert "SIINFEKL" in r
    assert "5 preds" in r
    assert "pMHC_affinity" in r
    assert str(ps) == r


def test_peptide_result_repr_empty():
    assert "empty" in repr(PeptideResult())


def test_peptide_result_to_dict_round_trip():
    ps = _make_pred_set()
    d = ps.to_dict()
    assert len(d["preds"]) == 5
    ps2 = PeptideResult.from_dict(d)
    assert ps == ps2


def test_peptide_result_to_dict_json_serializable():
    import json
    ps = _make_pred_set()
    s = json.dumps(ps.to_dict())
    ps2 = PeptideResult.from_dict(json.loads(s))
    assert ps == ps2


def test_peptide_result_eq():
    ps1 = _make_pred_set()
    ps2 = _make_pred_set()
    assert ps1 == ps2


def test_best_affinity():
    ps = _make_pred_set()
    best = ps.best_affinity
    assert best is not None
    assert best.allele == "HLA-A*02:01"
    assert best.score == 0.85


def test_best_affinity_by_rank():
    ps = _make_pred_set()
    best = ps.best_affinity_by_rank
    assert best is not None
    assert best.allele == "HLA-A*02:01"
    assert best.percentile_rank == 0.8


def test_best_presentation():
    ps = _make_pred_set()
    best = ps.best_presentation
    assert best is not None
    assert best.allele == "HLA-A*02:01"
    assert best.score == 0.92


def test_best_presentation_by_rank():
    ps = _make_pred_set()
    best = ps.best_presentation_by_rank
    assert best is not None
    assert best.allele == "HLA-A*02:01"
    assert best.percentile_rank == 0.3


def test_best_stability_empty():
    ps = _make_pred_set()
    assert ps.best_stability is None
    assert ps.best_stability_by_rank is None


# -- shared fields --

def test_peptide_result_peptide():
    ps = _make_pred_set()
    assert ps.peptide == "SIINFEKL"

def test_peptide_result_offset():
    ps = _make_pred_set()
    assert ps.offset == 0

def test_peptide_result_source_sequence_name():
    ps = _make_pred_set()
    assert ps.source_sequence_name is None

def test_peptide_result_kinds():
    ps = _make_pred_set()
    assert ps.kinds == {
        Kind.pMHC_affinity,
        Kind.pMHC_presentation,
        Kind.antigen_processing,
    }

def test_peptide_result_alleles():
    ps = _make_pred_set()
    assert ps.alleles == {"HLA-A*02:01", "HLA-B*07:02"}

def test_empty_peptide_result_shared_fields():
    ps = PeptideResult()
    assert ps.peptide == ""
    assert ps.offset == 0
    assert ps.source_sequence_name is None
    assert ps.kinds == set()
    assert ps.alleles == set()


# -- kind accessors --

def test_affinity_accessor():
    ps = _make_pred_set()
    assert ps.affinity is not None
    assert ps.affinity.value == 120.5
    assert ps.affinity.score == 0.85
    assert ps.affinity.percentile_rank == 0.8
    assert ps.affinity.allele == "HLA-A*02:01"

def test_presentation_accessor():
    ps = _make_pred_set()
    assert ps.presentation is not None
    assert ps.presentation.score == 0.92
    assert ps.presentation.allele == "HLA-A*02:01"

def test_missing_kind_is_none():
    ps = _make_pred_set()
    assert ps.stability is None
    assert ps.immunogenicity is None

def test_kind_accessor_on_empty_result():
    ps = PeptideResult()
    assert ps.affinity is None


def test_filter():
    ps = _make_pred_set()
    affinity_preds = ps.filter(kind=Kind.pMHC_affinity)
    assert len(affinity_preds) == 2

    a1_preds = ps.filter(allele="HLA-A*02:01")
    assert len(a1_preds) == 2

    processing = ps.filter(kind=Kind.antigen_processing)
    assert len(processing) == 1
    assert processing[0].allele == ""


def test_to_dataframe():
    ps = _make_pred_set()
    df = ps.to_dataframe(sample_name="pat001")
    assert list(df.columns) == list(COLUMNS)
    assert len(df) == 5
    assert (df["sample_name"] == "pat001").all()
    assert (df["peptide"] == "SIINFEKL").all()


def test_empty_pred_set():
    ps = PeptideResult()
    assert ps.best_affinity is None
    df = ps.to_dataframe()
    assert list(df.columns) == list(COLUMNS)
    assert len(df) == 0


# -- predict() on a predictor --

def test_predict_returns_peptide_preds():
    predictor = RandomBindingPredictor(
        alleles=["HLA-A*02:01", "HLA-B*07:02"],
        default_peptide_lengths=[9])
    results = predictor.predict(["SIINFEKLL", "GILGFVFTL"])
    assert isinstance(results, list)
    assert all(isinstance(pp, PeptideResult) for pp in results)
    assert len(results) == 2
    for pp in results:
        assert pp.best_affinity is not None


def test_predict_dataframe():
    predictor = RandomBindingPredictor(
        alleles=["HLA-A*02:01"],
        default_peptide_lengths=[9])
    df = predictor.predict_dataframe(["SIINFEKLL"], sample_name="pat001")
    assert list(df.columns) == list(COLUMNS)
    assert (df["sample_name"] == "pat001").all()


def test_predict_proteins():
    predictor = RandomBindingPredictor(
        alleles=["HLA-A*02:01"],
        default_peptide_lengths=[9])
    result = predictor.predict_proteins({"TP53": "SIINFEKLLAA"})
    assert "TP53" in result
    assert isinstance(result["TP53"], list)
    assert all(isinstance(pp, PeptideResult) for pp in result["TP53"])
    for pp in result["TP53"]:
        for pred in pp.preds:
            assert pred.source_sequence_name == "TP53"


def test_binding_predictor_kind_support_defaults_to_single_allele_class_i():
    predictor = RandomBindingPredictor(
        alleles=["HLA-A*02:01"],
        default_peptide_lengths=[9])
    support = predictor.kind_support()
    assert predictor.supported_kinds == (Kind.pMHC_affinity,)
    assert support[Kind.pMHC_affinity]["mhc_dependence"] == "single_allele"
    assert support[Kind.pMHC_affinity]["mhc_class"] == "I"
    assert support[Kind.pMHC_affinity]["mhc_dependence"] in (
        MHC_DEPENDENCE_VALUES)
    assert support[Kind.pMHC_affinity]["mhc_class"] in MHC_CLASS_VALUES


def test_netmhcpan41_kind_support_includes_affinity_and_presentation():
    predictor = NetMHCpan41.__new__(NetMHCpan41)
    predictor.mode = "binding_affinity"

    support = predictor.kind_support()

    assert set(support) == {Kind.pMHC_affinity, Kind.pMHC_presentation}
    assert support[Kind.pMHC_affinity]["mhc_dependence"] == "single_allele"
    assert support[Kind.pMHC_presentation]["mhc_dependence"] == "single_allele"
    assert support[Kind.pMHC_affinity]["mhc_class"] == "I"


def test_netmhciipan4_el_kind_support_is_class_ii_presentation():
    predictor = NetMHCIIpan4.__new__(NetMHCIIpan4)
    predictor.mode = "elution_score"

    support = predictor.kind_support()

    assert set(support) == {Kind.pMHC_presentation}
    assert support[Kind.pMHC_presentation]["mhc_dependence"] == "single_allele"
    assert support[Kind.pMHC_presentation]["mhc_class"] == "II"


def test_netmhciipan43_ba_kind_support_is_class_ii_affinity():
    predictor = NetMHCIIpan43.__new__(NetMHCIIpan43)
    predictor.mode = "binding_affinity"

    support = predictor.kind_support()

    assert set(support) == {Kind.pMHC_affinity, Kind.pMHC_presentation}
    assert support[Kind.pMHC_affinity]["mhc_dependence"] == "single_allele"
    assert support[Kind.pMHC_presentation]["mhc_dependence"] == "single_allele"
    assert support[Kind.pMHC_affinity]["mhc_class"] == "II"
    assert support[Kind.pMHC_presentation]["mhc_class"] == "II"


def test_netmhcstabpan_kind_support_is_stability():
    predictor = NetMHCstabpan.__new__(NetMHCstabpan)

    support = predictor.kind_support()

    assert set(support) == {Kind.pMHC_stability}
    assert support[Kind.pMHC_stability]["mhc_dependence"] == "single_allele"
    assert support[Kind.pMHC_stability]["mhc_class"] == "I"


class FlankEchoPredictor(BasePredictor):
    uses_flanking_sequences = True
    flank_length = 2

    def __init__(self):
        BasePredictor.__init__(
            self,
            alleles=["HLA-A*02:01"],
            default_peptide_lengths=[3],
            min_peptide_length=3)
        self.calls = []

    def predict(self, peptides, n_flanks=None, c_flanks=None):
        peptide_list, n_flank_list, c_flank_list = self._check_flank_inputs(
            peptides, n_flanks, c_flanks)
        self.calls.append((peptide_list, n_flank_list, c_flank_list))
        results = []
        for i, peptide in enumerate(peptide_list):
            n_flank = n_flank_list[i] if n_flank_list is not None else ""
            c_flank = c_flank_list[i] if c_flank_list is not None else ""
            results.append(PeptideResult(preds=(Prediction(
                kind=Kind.pMHC_presentation,
                score=float(i),
                peptide=peptide,
                allele="HLA-A*02:01",
                n_flank=n_flank,
                c_flank=c_flank,
                predictor_name="flank_echo",
            ),)))
        return results

    def predict_with_flanks(self, peptides, n_flanks, c_flanks):
        return self.predict(peptides, n_flanks=n_flanks, c_flanks=c_flanks)


def test_predict_proteins_preserves_distinct_flanking_contexts():
    predictor = FlankEchoPredictor()
    result = predictor.predict_proteins({"protein": "XABCYABCZ"})

    peptides, n_flanks, c_flanks = predictor.calls[0]
    assert peptides.count("ABC") == 2

    abc_results = [pp for pp in result["protein"] if pp.peptide == "ABC"]
    assert len(abc_results) == 2
    assert [(pp.offset, pp.presentation.n_flank, pp.presentation.c_flank)
            for pp in abc_results] == [
                (1, "X", "YA"),
                (5, "CY", "Z"),
            ]
    assert n_flanks[1] == "X"
    assert c_flanks[1] == "YA"
    assert n_flanks[5] == "CY"
    assert c_flanks[5] == "Z"


def test_dataframe_paths_build_one_table_for_the_batch(monkeypatch):
    predictor = FlankEchoPredictor()
    proteins = {"repeat": "TTABCYYTTABCYY", "other": "SSABCYY"}
    peptides = ["ABC", "ABC"]
    flanks = dict(n_flanks=["TT", "SS"], c_flanks=["YY", "YY"])
    exact = predictor.predict(peptides, **flanks)
    scan = predictor.predict_proteins(proteins)
    expected_exact = pd.concat(
        [r.to_dataframe("s") for r in exact], ignore_index=True)
    expected_scan = pd.concat(
        [r.to_dataframe("s") for group in scan.values() for r in group],
        ignore_index=True)

    def reject_per_occurrence_frame(*args, **kwargs):
        pytest.fail("Batch formatting called PeptideResult.to_dataframe")

    monkeypatch.setattr(PeptideResult, "to_dataframe", reject_per_occurrence_frame)
    pd.testing.assert_frame_equal(
        predictor.predict_dataframe(peptides, sample_name="s", **flanks),
        expected_exact, check_exact=True)
    pd.testing.assert_frame_equal(
        predictor.predict_proteins_dataframe(proteins, sample_name="s"),
        expected_scan, check_exact=True)


@pytest.mark.parametrize("lengths", [[3], [4, 3]])
def test_flanked_scan_reuses_complete_inputs_and_preserves_occurrences(lengths):
    predictor = FlankEchoPredictor()
    proteins = {
        "repeat": "TTABCYYTTABCYY",
        "copy": "TTABCYYTTABCYY",
        "different_n": "SSABCYY",
        "different_c": "TTABCSS",
        "short_n": "TABCYY",
        "short_c": "TTABCY",
        "no_flanks": "ABC",
    }
    results = predictor.predict_proteins(proteins, peptide_lengths=lengths)

    # The backend's score depends on its input position. Repeated complete
    # inputs must reuse that exact score while retaining every source location.
    repeated = [pp for name in ("repeat", "copy") for pp in results[name]
                if pp.peptide == "ABC"]
    assert len(repeated) == 4
    assert len({pp.presentation.score for pp in repeated}) == 1
    assert len({id(pp) for pp in repeated}) == 4
    assert [(pp.source_sequence_name, pp.offset) for pp in repeated] == [
        ("repeat", 2), ("repeat", 9), ("copy", 2), ("copy", 9)]

    assert list(results) == list(proteins)
    for name, sequence in proteins.items():
        assert [(len(pp.peptide), pp.offset) for pp in results[name]] == [
            (length, offset) for length in lengths
            for offset in range(len(sequence) - length + 1)]
        assert all(pp.source_sequence_name == name for pp in results[name])

    assert len(predictor.calls) == 1
    inputs = list(zip(*predictor.calls[0]))
    assert len(inputs) == len(set(inputs))
    # N- and C-terminal changes and shorter/empty windows are separate inputs.
    assert [(n, c) for peptide, n, c in inputs if peptide == "ABC"] == [
        ("TT", "YY"), ("SS", "YY"), ("TT", "SS"),
        ("T", "YY"), ("TT", "Y"), ("", "")]


@pytest.mark.parametrize("extra_result", [False, True])
def test_flanked_scan_validates_distinct_input_result_count(monkeypatch, extra_result):
    predictor = FlankEchoPredictor()
    predict = predictor.predict_with_flanks

    def wrong_count(*args, **kwargs):
        results = predict(*args, **kwargs)
        return results + results[-1:] if extra_result else results[:-1]

    monkeypatch.setattr(predictor, "predict_with_flanks", wrong_count)
    with pytest.raises(ValueError, match="for 1 distinct flanked peptide input"):
        predictor.predict_proteins({"one": "ABC", "two": "ABC"})


@pytest.mark.parametrize("proteins", [{}, {"short": "AB"}])
def test_flanked_scan_with_no_windows_returns_no_results(proteins):
    predictor = FlankEchoPredictor()
    assert predictor.predict_proteins(proteins) == {}
    frame = predictor.predict_proteins_dataframe(proteins)
    assert frame.empty
    assert list(frame.columns) == list(COLUMNS)


def test_predict_proteins_dataframe():
    predictor = RandomBindingPredictor(
        alleles=["HLA-A*02:01"],
        default_peptide_lengths=[9])
    df = predictor.predict_proteins_dataframe(
        {"TP53": "SIINFEKLLAA"}, sample_name="pat001")
    assert list(df.columns) == list(COLUMNS)
    assert (df["source_sequence_name"] == "TP53").all()


# -- MultiSample --

def test_multi_sample_predict():
    ms = MultiSample(
        samples={
            "pat001": ["HLA-A*02:01"],
            "pat002": ["HLA-B*07:02"],
        },
        predictor_class=RandomBindingPredictor,
        default_peptide_lengths=[9],
    )
    results = ms.predict(["SIINFEKLL"])
    assert "pat001" in results
    assert "pat002" in results
    assert all(isinstance(pp, PeptideResult) for pp in results["pat001"])


def test_multi_sample_predict_dataframe():
    ms = MultiSample(
        samples={
            "pat001": ["HLA-A*02:01"],
            "pat002": ["HLA-B*07:02"],
        },
        predictor_class=RandomBindingPredictor,
        default_peptide_lengths=[9],
    )
    df = ms.predict_dataframe(["SIINFEKLL"])
    assert set(df["sample_name"]) == {"pat001", "pat002"}


def test_multi_sample_predict_accepts_one_shot_iterators():
    ms = MultiSample(
        samples={
            "pat001": ["HLA-A*02:01"],
            "pat002": ["HLA-B*07:02"],
        },
        predictor_class=RandomBindingPredictor,
        default_peptide_lengths=[9],
    )
    peptides = ["SIINFEKLL", "GILGFVFTL"]
    results = ms.predict(iter(peptides))
    assert set(results) == {"pat001", "pat002"}
    for sample_name in ("pat001", "pat002"):
        assert [pp.preds[0].peptide for pp in results[sample_name]] == peptides

    df = ms.predict_dataframe(iter(peptides))
    assert set(df["sample_name"]) == {"pat001", "pat002"}
    assert len(df) == 4


def test_multi_sample_predict_proteins_accepts_one_shot_peptide_lengths():
    ms = MultiSample(
        samples={
            "pat001": ["HLA-A*02:01"],
            "pat002": ["HLA-B*07:02"],
        },
        predictor_class=RandomBindingPredictor,
        default_peptide_lengths=[9],
    )
    seqs = {"TP53": "SIINFEKLLAA"}
    results = ms.predict_proteins(seqs, peptide_lengths=iter([9]))
    assert set(results) == {"pat001", "pat002"}
    for sample_name in ("pat001", "pat002"):
        assert "TP53" in results[sample_name]
        assert len(results[sample_name]["TP53"]) == 3

    df = ms.predict_proteins_dataframe(seqs, peptide_lengths=iter([9]))
    assert set(df["sample_name"]) == {"pat001", "pat002"}
    assert len(df) == 6


def test_peptide_contexts_accepts_one_shot_peptide_lengths():
    from mhctools.base_predictor import _peptide_contexts

    contexts = _peptide_contexts(
        {"p1": "SIINFEKLL", "p2": "GILGFVFTL"},
        iter([8, 9]),
    )
    by_protein = {}
    for ctx in contexts:
        by_protein.setdefault(ctx.source_sequence_name, []).append(ctx.peptide)
    assert by_protein == {
        "p1": ["SIINFEKL", "IINFEKLL", "SIINFEKLL"],
        "p2": ["GILGFVFT", "ILGFVFTL", "GILGFVFTL"],
    }


def test_check_results_raises_on_missing_predictions_with_one_shot_iterators():
    predictor = RandomBindingPredictor(
        alleles=["HLA-A*02:01"],
        default_peptide_lengths=[9])
    with pytest.raises(ValueError, match="Missing predictions.*SIINFEKLL"):
        predictor._check_results(
            [],
            peptides=iter(["SIINFEKLL"]),
            alleles=iter(["HLA-A*02:01"]),
        )


# -- Compat layer --

def test_binding_prediction_to_pred():
    bp = BindingPrediction(
        peptide="SIINFEKL",
        allele="HLA-A*02:01",
        affinity=200.0,
        percentile_rank=0.3,
        source_sequence_name="seq",
        offset=5,
        prediction_method_name="netMHCpan",
    )
    pred = bp.to_pred()
    assert pred.kind == Kind.pMHC_affinity
    assert pred.peptide == "SIINFEKL"
    assert pred.allele == "HLA-A*02:01"
    assert pred.value == 200.0
    assert pred.percentile_rank == 0.3
    assert pred.source_sequence_name == "seq"
    assert pred.offset == 5
    assert pred.predictor_name == "netMHCpan"


def test_binding_prediction_from_pred():
    pred = Prediction(
        kind=Kind.pMHC_affinity,
        score=0.85,
        peptide="SIINFEKL",
        allele="HLA-A*02:01",
        value=120.5,
        percentile_rank=0.8,
        predictor_name="mhcflurry",
    )
    bp = BindingPrediction.from_pred(pred)
    assert bp.peptide == "SIINFEKL"
    assert bp.allele == "HLA-A*02:01"
    assert bp.affinity == 120.5
    assert bp.percentile_rank == 0.8
    assert bp.score == 0.85
    assert bp.prediction_method_name == "mhcflurry"


def test_collection_to_preds():
    bps = BindingPredictionCollection([
        BindingPrediction(peptide="SIINFEKL", allele="HLA-A*02:01", affinity=200.0),
        BindingPrediction(peptide="SIINFEKL", allele="HLA-B*07:02", affinity=5000.0),
    ])
    preds = bps.to_preds()
    assert len(preds) == 2
    assert all(isinstance(p, Prediction) for p in preds)


def test_collection_to_peptide_preds():
    bps = BindingPredictionCollection([
        BindingPrediction(peptide="SIINFEKL", allele="HLA-A*02:01", affinity=200.0, offset=0),
        BindingPrediction(peptide="SIINFEKL", allele="HLA-B*07:02", affinity=5000.0, offset=0),
        BindingPrediction(peptide="GILGFVFTL", allele="HLA-A*02:01", affinity=50.0, offset=10),
    ])
    pp_list = bps.to_peptide_preds()
    assert len(pp_list) == 2  # two distinct peptide positions
    sizes = sorted(len(pp.preds) for pp in pp_list)
    assert sizes == [1, 2]


# -- best_direction --


def test_field_best_directions_constants():
    """score is max-better, percentile_rank is min-better — uniform across kinds."""
    assert FIELD_BEST_DIRECTIONS["score"] == "max"
    assert FIELD_BEST_DIRECTIONS["percentile_rank"] == "min"


def test_value_best_directions_kind_specific():
    """value direction is kind-dependent; affinity uses IC50 (min-better)."""
    assert VALUE_BEST_DIRECTIONS[Kind.pMHC_affinity] == "min"
    assert VALUE_BEST_DIRECTIONS[Kind.pMHC_stability] == "max"


def test_best_direction_field_defaults():
    # score is max for any kind that uses it
    assert best_direction(Kind.pMHC_affinity, "score") == "max"
    assert best_direction(Kind.pMHC_presentation, "score") == "max"
    assert best_direction(Kind.proteasome_cleavage, "score") == "max"
    # percentile_rank is min for any kind that uses it
    assert best_direction(Kind.pMHC_affinity, "percentile_rank") == "min"
    assert best_direction(Kind.pMHC_presentation, "percentile_rank") == "min"


def test_best_direction_value_kind_specific():
    assert best_direction(Kind.pMHC_affinity, "value") == "min"   # IC50
    assert best_direction(Kind.pMHC_stability, "value") == "max"  # half-life


def test_peptide_half_life_has_no_context_free_best_direction():
    with pytest.raises(ValueError, match="context-dependent"):
        best_direction(Kind.peptide_half_life, "value")


def test_best_direction_value_unregistered_raises():
    """`value` for a kind without a registered direction must raise —
    we refuse to guess the unit semantics."""
    with pytest.raises(ValueError, match="best_direction undefined"):
        best_direction(Kind.pMHC_presentation, "value")
    with pytest.raises(ValueError, match="best_direction undefined"):
        best_direction(Kind.proteasome_cleavage, "value")


def test_best_direction_unknown_field_raises():
    with pytest.raises(ValueError, match="best_direction undefined for field"):
        best_direction(Kind.pMHC_affinity, "made_up_field")


def test_best_direction_accepts_string_kind():
    # Kind constants are plain strings, so callers can pass either form.
    assert best_direction("pMHC_affinity", "value") == "min"
    assert best_direction("pMHC_affinity", "score") == "max"


# -- best_by (public, direction-aware) --


def test_best_by_score_picks_max():
    ps = _make_pred_set()
    best = ps.best_by_score(Kind.pMHC_affinity)
    assert best.allele == "HLA-A*02:01"
    assert best.score == 0.85


@pytest.mark.parametrize("scores", [
    (float("nan"), 0.5),
    (0.5, float("nan")),
])
def test_best_by_cannot_receive_order_dependent_nan(scores):
    with pytest.raises(ValueError, match="score must be a finite real number"):
        PeptideResult(tuple(
            Prediction(kind=Kind.immunogenicity, score=score)
            for score in scores
        ))


def test_best_by_rank_picks_min():
    ps = _make_pred_set()
    best = ps.best_by_rank(Kind.pMHC_affinity)
    assert best.allele == "HLA-A*02:01"
    assert best.percentile_rank == 0.8


def test_best_by_value_affinity_picks_min_ic50():
    ps = _make_pred_set()
    best = ps.best_by_value(Kind.pMHC_affinity)
    assert best.allele == "HLA-A*02:01"
    assert best.value == 120.5


def test_best_by_value_stability_picks_max_half_life():
    ps = preds_from_rows(
        [
            dict(kind=Kind.pMHC_stability, allele="HLA-A*02:01",
                 score=0.6, value=4.0),
            dict(kind=Kind.pMHC_stability, allele="HLA-B*07:02",
                 score=0.9, value=12.0),
        ],
        peptide="SIINFEKL",
    )
    best = ps.best_by_value(Kind.pMHC_stability)
    assert best.allele == "HLA-B*07:02"
    assert best.value == 12.0


def test_best_by_value_unregistered_kind_raises():
    ps = _make_pred_set()
    with pytest.raises(ValueError, match="best_direction undefined"):
        ps.best_by_value(Kind.pMHC_presentation)


def test_best_by_skips_none_field():
    # antigen_processing pred has score but None for percentile_rank
    ps = _make_pred_set()
    assert ps.best_by_rank(Kind.antigen_processing) is None
    assert ps.best_by_score(Kind.antigen_processing) is not None


def test_best_by_falls_back_to_allele_less():
    ps = preds_from_rows(
        [dict(kind=Kind.proteasome_cleavage, score=0.7),
         dict(kind=Kind.proteasome_cleavage, score=0.9)],
        peptide="SIINFEKL",
    )
    best = ps.best_by_score(Kind.proteasome_cleavage)
    assert best is not None
    assert best.score == 0.9
    assert best.allele == ""


def test_best_by_missing_kind_returns_none():
    ps = _make_pred_set()
    assert ps.best_by_score(Kind.immunogenicity) is None
    assert ps.best_by_rank(Kind.pMHC_stability) is None


def test_best_by_accepts_string_kind():
    # Kind constants are plain strings, so callers can pass either form.
    ps = _make_pred_set()
    by_kind = ps.best_by_score(Kind.pMHC_affinity)
    by_str = ps.best_by_score("pMHC_affinity")
    assert by_kind == by_str
    assert ps.best_by("pMHC_affinity", "value") == ps.best_by_value(Kind.pMHC_affinity)


def test_best_by_rank_falls_back_to_allele_less():
    # Behavior change vs the old _best_by_rank: rank predictions without an
    # allele are now considered when no allele-bearing rank pred exists. Pin
    # the new contract so it can't silently regress.
    ps = preds_from_rows(
        [
            dict(kind=Kind.pMHC_presentation, score=0.5, percentile_rank=10.0),
            dict(kind=Kind.pMHC_presentation, score=0.8, percentile_rank=2.0),
        ],
        peptide="SIINFEKL",
    )
    best = ps.best_presentation_by_rank
    assert best is not None
    assert best.allele == ""
    assert best.percentile_rank == 2.0


# --- value units ------------------------------------------------------------

def test_value_unit_returns_the_canonical_unit():
    from mhctools.pred import value_unit
    assert value_unit(Kind.pMHC_affinity) == "nM"
    assert value_unit(Kind.tap_transport) == "nM"
    assert value_unit(Kind.pMHC_stability) == "hours"
    assert value_unit(Kind.peptide_half_life) == "hours"
    assert value_unit(Kind.serum_half_life) == "hours"
    assert value_unit(Kind.blood_half_life) == "hours"


def test_value_unit_is_none_for_unitless_kinds():
    from mhctools.pred import value_unit
    for kind in (Kind.immunogenicity, Kind.pMHC_presentation,
                 Kind.antigen_processing, Kind.proteasome_cleavage,
                 Kind.endolysosomal_cleavage, Kind.erap_trimming,
                 Kind.pMHC_TCR_binding):
        assert value_unit(kind) is None, kind


def test_every_value_bearing_kind_declares_both_a_unit_and_a_direction():
    # The two registries describe the same field, so a kind in one and not the
    # other means `value` is either unitless or has no defined best direction.
    from mhctools.pred import VALUE_BEST_DIRECTIONS, VALUE_UNITS
    assert set(VALUE_UNITS) == set(VALUE_BEST_DIRECTIONS)


def test_value_units_are_linear_not_log_scaled():
    # The convention `value` rests on: a linear physical quantity, so that two
    # predictors of the same kind are comparable without asking which transform
    # each applied upstream.
    from mhctools.pred import VALUE_UNITS
    for kind, unit in VALUE_UNITS.items():
        assert "log" not in unit.lower(), kind
        assert unit in ("nM", "hours"), kind


def test_parent_peptide_and_pmhc_half_lives_remain_distinct():
    from mhctools.pred import value_unit
    half_life_kinds = (Kind.pMHC_stability, Kind.peptide_half_life)
    assert len(set(half_life_kinds)) == 2
    assert {value_unit(k) for k in half_life_kinds} == {"hours"}


def test_prediction_to_dict_matches_asdict_exactly_and_returns_fresh_dicts():
    """Regression for #742: direct to_dict matches dataclasses.asdict() in keys and values."""
    from dataclasses import asdict
    from mhctools.peptide_input import PeptideContext, PeptideInput
    from mhctools.pred import MeasurementContext

    minimal = Prediction(
        kind=Kind.pMHC_affinity,
        score=0.85,
        peptide="SIINFEKL",
        allele="HLA-A*02:01",
        value=120.5,
        percentile_rank=0.8,
        source_sequence_name="OVA",
        offset=257,
        predictor_name="mhcflurry",
        predictor_version="2.1.0",
    )
    ctx = PeptideContext(
        administration_route="iv",
        study_id="study-1",
        matrix="serum",
        timepoint=2.5,
        time_unit="hours",
        conditions=(("pH", "7.4"), ("temp", "37C")),
    )
    pi = PeptideInput(
        sequence="SIINFEKL",
        n_term="acetylated",
        c_term="amidated",
        attachments=(("N", "PEG4"), ("K7", "biotin")),
        occurrence_id="occ-1",
        source_sequence_name="OVA",
        source_start=257,
        source_gene="SERPINB14",
        source_species="Gallus gallus",
        context=ctx,
    )
    mc = MeasurementContext(
        estimate_type="observed",
        status="available",
        analyte="peptide",
        compartment="plasma",
        matrix="serum",
        unit="hours",
        transform="linear",
        score_semantics="confidence",
        timepoint=1.0,
        time_unit="hours",
        time_origin="dose",
        series_id="s1",
        detail="LC-MS",
    )
    rich = Prediction(
        kind=Kind.peptide_half_life,
        score=0.9,
        peptide="SIINFEKL",
        n_flank="LEQLE",
        c_flank="TEWTS",
        value=4.2,
        source_sequence_name="OVA",
        offset=257,
        predictor_name="custom",
        predictor_version="1.0",
        measurement_context=mc,
        peptide_input=pi,
        cache_key="k123",
    )

    for obj in (minimal, rich, mc, pi, ctx):
        direct = obj.to_dict()
        expected = asdict(obj)
        assert direct == expected
        assert list(direct.keys()) == list(expected.keys())

    # Nested dicts also match key order and return fresh copies per call
    d1 = rich.to_dict()
    assert list(d1["measurement_context"].keys()) == list(asdict(mc).keys())
    assert list(d1["peptide_input"].keys()) == list(asdict(pi).keys())
    assert list(d1["peptide_input"]["context"].keys()) == list(asdict(ctx).keys())
    d1["peptide"] = "MUTATED"
    d1["measurement_context"]["unit"] = "MUTATED"
    d1["peptide_input"]["sequence"] = "MUTATED"
    d1["peptide_input"]["context"]["matrix"] = "MUTATED"
    assert rich.to_dict() == asdict(rich)

    # Round-trip and compact PeptideInput serialization remain intact
    assert Prediction.from_dict(minimal.to_dict()) == minimal
    assert Prediction.from_dict(rich.to_dict()) == rich
    assert PeptideInput("SIINFEKL").to_dict(compact=True) == {
        "sequence": "SIINFEKL",
        "n_term": "free",
        "c_term": "free",
    }


def test_merging_rejects_a_mixed_group_even_after_an_empty_result():
    from mhctools.pred import merge_peptide_results

    mixed = PeptideResult(preds=tuple(
        Prediction(kind=Kind.pMHC_affinity, score=0.7, peptide=p)
        for p in ("SIINFEKLA", "GILGFVFTL")))
    with pytest.raises(ValueError, match="GILGFVFTL"):
        PeptideResult.merge(mixed)
    with pytest.raises(ValueError, match="GILGFVFTL"):
        merge_peptide_results([[PeptideResult()], [mixed]])


@pytest.mark.parametrize("side", ["n_flank", "c_flank"])
def test_repeated_sequences_must_match_echoed_flanks(side):
    from mhctools import Panel, annotate_table

    class Swapped(FlankEchoPredictor):
        def predict(self, *args, n_flanks=None, c_flanks=None):
            rows = super().predict(*args, n_flanks=n_flanks, c_flanks=c_flanks)
            return rows[::-1]

    model = Swapped()
    panel = Panel([model])
    table = pd.DataFrame({"peptide": ["ABC", "ABC"], side: ["M", "V"]})
    for predict in (
            lambda: panel.predict(table.peptide, **{side + "s": table[side]}),
            lambda: panel.annotate(table),
            lambda: annotate_table(table, [model]),
            lambda: model.predict_proteins({"repeat": "AAAA"})):
        with pytest.raises(ValueError, match="flank"):
            predict()


def test_matrix_half_life_rejects_mixed_contexts_and_best_by_validates_legacy_fields():
    from mhctools.pred import MeasurementContext, aligned_peptide_results

    p_hours = Prediction(
        kind=Kind.peptide_half_life,
        score=2.0,
        value=2.0,
        peptide="SIINFEKL",
        measurement_context=MeasurementContext(
            estimate_type="ml_predicted", matrix="human serum", unit="hours", transform="linear"
        ),
    )
    p_log10 = Prediction(
        kind=Kind.peptide_half_life,
        score=3.5,
        peptide="SIINFEKL",
        measurement_context=MeasurementContext(
            estimate_type="ml_predicted", matrix="human serum", score_semantics="log10_seconds"
        ),
    )
    mixed = PeptideResult(preds=(p_hours, p_log10))
    with pytest.raises(ValueError, match="multiple measurement contexts"):
        _ = mixed.serum_half_life

    with pytest.raises(ValueError, match="best_direction undefined for field 'bogus'"):
        PeptideResult(preds=(p_hours,)).best_by(Kind.serum_half_life, "bogus")
    assert PeptideResult(preds=(p_hours,)).best_by(Kind.serum_half_life, "value") == p_hours

    # aligned_peptide_results accepts canonicalized flanks matching lowercase/whitespace inputs.
    echo = PeptideResult(preds=(
        Prediction(kind=Kind.antigen_processing, score=0.5, peptide="SIINFEKL",
                   n_flank="AAA", c_flank="GGG"),
    ))
    checked = list(aligned_peptide_results(
        [" siinfekl "], [echo], n_flanks=[" aaa "], c_flanks=[" ggg "],
    ))
    assert checked == [echo]


def test_write_fasta_records_strips_carriage_returns(tmp_path):
    from mhctools._fasta import read_fasta_records, write_fasta_records

    fasta = tmp_path / "records.fasta"
    write_fasta_records(fasta, [("seq1\rINJECTED\n", "SIINFEKL")])
    assert list(read_fasta_records(fasta)) == [("seq1INJECTED", "SIINFEKL")]
