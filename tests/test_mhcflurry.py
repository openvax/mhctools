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



from .common import eq_
from numpy import testing
import pandas as pd

from mhcflurry import Class1AffinityPredictor
from mhctools import MHCflurry, MHCflurry_Affinity, Panel, mhcflurry_composite_version
from mhctools.pred import Kind

import pytest


pytestmark = pytest.mark.requires_external_tool

DEFAULT_ALLELE = "HLA-A*02:01"

protein_sequence_dict = {
    "SMAD4-001": "ASIINFKELA",
    "TP53-001": "ASILLLVFYW"
}


def test_mhcflurry_presentation_predict_subsequences():
    """Legacy predict_subsequences still works with the presentation-based MHCflurry."""
    predictor = MHCflurry(alleles=[DEFAULT_ALLELE])
    binding_predictions = predictor.predict_subsequences(
        protein_sequence_dict,
        peptide_lengths=[9])
    eq_(4, len(binding_predictions),
        "Expected 4 binding predictions from %s" % (binding_predictions,))

    # Verify affinity values are reasonable (positive nM values)
    for bp in binding_predictions:
        assert bp.affinity > 0, "Affinity should be positive, got %s" % bp.affinity
        assert bp.allele == DEFAULT_ALLELE


def test_mhcflurry_presentation_predict():
    """New predict() API returns PeptideResults with both affinity and presentation."""
    predictor = MHCflurry(alleles=[DEFAULT_ALLELE])
    peptides = ["SIINFEKL", "ASILLLVFY"]
    results = predictor.predict(peptides)

    eq_(len(peptides), len(results),
        "Expected one PeptideResult per peptide")

    for r in results:
        assert r.peptide in peptides
        assert r.affinity is not None, "Should have affinity prediction"
        assert r.presentation is not None, "Should have presentation prediction"

        # Check affinity prediction
        assert r.affinity.kind == Kind.pMHC_affinity
        assert r.affinity.value > 0, "Affinity value should be positive nM"
        assert r.affinity.score >= 0
        assert r.affinity.allele == DEFAULT_ALLELE
        assert r.affinity.predictor_name == "mhcflurry"
        assert r.affinity.predictor_version == mhcflurry_composite_version()

        # Check presentation prediction
        assert r.presentation.kind == Kind.pMHC_presentation
        assert r.presentation.score >= 0
        assert r.presentation.allele == DEFAULT_ALLELE
        assert r.presentation.predictor_name == "mhcflurry"
        assert r.presentation.predictor_version == predictor.predictor_version

        # Check that percentile ranks are present
        assert r.affinity.percentile_rank is not None
        assert r.presentation.percentile_rank is not None

    # Verify kinds
    for r in results:
        assert Kind.pMHC_affinity in r.kinds
        assert Kind.pMHC_presentation in r.kinds


def test_mhcflurry_predict_proteins_matches_direct_flanked_prediction():
    """Protein scanning should forward the same flanks as direct MHCflurry."""
    predictor = MHCflurry(alleles=[DEFAULT_ALLELE])
    peptide = "SIINFEKL"
    protein = "MDSKG%sGSRLL" % peptide
    offset = protein.index(peptide)
    n_flank_length, c_flank_length = predictor.protein_flank_lengths()
    n_flank = protein[max(0, offset - n_flank_length):offset]
    c_flank = protein[offset + len(peptide):
                      offset + len(peptide) + c_flank_length]

    protein_results = predictor.predict_proteins(
        {"protein": protein},
        peptide_lengths=[len(peptide)])
    protein_result = [
        pp for pp in protein_results["protein"] if pp.offset == offset
    ][0]

    direct = predictor.predictor.predict(
        peptides=[peptide],
        alleles=[DEFAULT_ALLELE],
        n_flanks=[n_flank],
        c_flanks=[c_flank],
        include_affinity_percentile=False,
        verbose=0)

    assert protein_result.presentation.n_flank == n_flank
    assert protein_result.presentation.c_flank == c_flank
    testing.assert_allclose(
        protein_result.presentation.score,
        direct.presentation_score.iloc[0],
        rtol=1e-6,
        atol=1e-6)
    testing.assert_allclose(
        protein_result.presentation.percentile_rank,
        direct.presentation_percentile.iloc[0],
        rtol=1e-6,
        atol=1e-6)


def test_panel_matches_standalone_mhcflurry_protein_scans():
    model = MHCflurry(alleles=[DEFAULT_ALLELE], default_peptide_lengths=[9])
    proteins = {"p": "MAAGVTDVGMAVATGSWDSFLK", "repeat": "VTDVGMAVA"}
    direct = model.predict_proteins_dataframe(proteins)
    for panel in (Panel([model]), Panel([Panel([model])], default_peptide_lengths=9)):
        assert panel.resolve_peptide_lengths() == [9]
        assert panel.protein_input_flank_lengths() == model.protein_flank_lengths()
        pd.testing.assert_frame_equal(
            panel.predict_proteins_dataframe(proteins), direct, rtol=1e-6, atol=1e-6)


@pytest.mark.parametrize("mode", ["haplotype", "per_allele"])
def test_shared_affinity_matches_separate_native_calls(monkeypatch, mode):
    alleles = ["HLA-B*07:02", "HLA-A*02:01"]
    peptides = ["GILGFVFTL", "SIINFEKL", "GILGFVFTL"]
    flanks = dict(n_flanks=["MA", "", "W"], c_flanks=["", "GG", "K"])
    model = MHCflurry(alleles=alleles, presentation_allele_mode=mode)
    backend = model.predictor
    affinity = backend.affinity_predictor
    expected_affinity = affinity.predict_to_dataframe(
        peptides=peptides * len(alleles),
        alleles=[a for a in alleles for _ in peptides],
        include_percentile_ranks=True)
    expected_presentation = backend.predict(
        peptides=peptides,
        alleles=alleles if mode == "haplotype" else {a: [a] for a in alleles},
        include_affinity_percentile=False, verbose=0, **flanks)

    calls = []
    cartesian = affinity.predict_cartesian_pan_allele

    def record_pairs(peptides, alleles, **kwargs):
        calls.append((list(peptides.sequences), list(alleles)))
        return cartesian(peptides=peptides, alleles=alleles, **kwargs)

    def reject_second_pass(**kwargs):
        pytest.fail("The native presentation call already evaluated these affinities")

    monkeypatch.setattr(affinity, "predict_cartesian_pan_allele", record_pairs)
    monkeypatch.setattr(affinity, "predict_to_dataframe", reject_second_pass)
    results = model.predict(peptides, **flanks)
    assert calls == [(peptides, sorted(alleles))]
    assert [r.peptide for r in results] == peptides
    for i, result in enumerate(results):
        affinities = result.filter(kind=Kind.pMHC_affinity)
        expected = expected_affinity.iloc[i::len(peptides)]
        assert [p.allele for p in affinities] == alleles
        # The flat and Cartesian network paths reduce in different precision.
        testing.assert_allclose([p.value for p in affinities], expected.prediction, rtol=1e-5)
        testing.assert_allclose(
            [p.percentile_rank for p in affinities], expected.prediction_percentile,
            rtol=0, atol=0.001)
        presentations = result.filter(kind=Kind.pMHC_presentation)
        expected = expected_presentation[expected_presentation.peptide_num == i]
        assert [p.allele for p in presentations] == expected.best_allele.tolist()
        testing.assert_allclose([p.score for p in presentations], expected.presentation_score)
        testing.assert_allclose(
            [p.percentile_rank for p in presentations], expected.presentation_percentile)
        assert result.processing.score == expected.processing_score.iloc[0]


@pytest.mark.parametrize("mode", ["haplotype", "per_allele"])
def test_mhcflurry_native_scan_reuses_complete_contexts(monkeypatch, mode):
    """The #626 scan retains occurrences with bit-identical repeated scores."""
    proteins = dict(
        extended_n="WWMASIINFEKLAGG",
        extended_c="MASIINFEKLAGGWW",
        full="WWWMASIINFEKLAGGWWW",
        interior="TTWWWMASIINFEKLAGGWWWTT",
    )
    predictor = MHCflurry(
        alleles=["HLA-A*02:01", "HLA-B*07:02"],
        default_peptide_lengths=[9], presentation_allele_mode=mode)
    predict = predictor.predict_with_flanks
    calls = []

    def record_inputs(peptides, n_flanks, c_flanks):
        calls.append(list(zip(peptides, n_flanks, c_flanks)))
        return predict(peptides, n_flanks, c_flanks)

    monkeypatch.setattr(predictor, "predict_with_flanks", record_inputs)
    frame = predictor.predict_proteins_dataframe(proteins)
    assert len(calls) == 1
    assert len(calls[0]) == len(set(calls[0])) < 40
    assert len(frame) == 40 * (4 if mode == "haplotype" else 5)
    keys = ["peptide", "n_flank", "c_flank", "kind", "allele"]
    values = ["value", "score", "percentile_rank"]
    assert frame.groupby(keys, dropna=False)[values].nunique(dropna=False).le(1).all().all()

    target = frame[(frame.peptide == "SIINFEKLA") &
                   (frame.n_flank == "WWWMA") & (frame.c_flank == "GGWWW")]
    assert target.groupby("source_sequence_name").offset.unique().map(list).to_dict() == {
        "full": [5], "interior": [7]}
    full = target[target.source_sequence_name == "full"]
    interior = target[target.source_sequence_name == "interior"]
    pd.testing.assert_frame_equal(
        full.drop(columns=["source_sequence_name", "offset"]).reset_index(drop=True),
        interior.drop(columns=["source_sequence_name", "offset"]).reset_index(drop=True),
        check_exact=True)


def test_mhcflurry_presentation_affinity_matches_old_api():
    """Affinity values from the presentation predictor should be close to the
    old Class1AffinityPredictor values."""
    predictor = MHCflurry(alleles=[DEFAULT_ALLELE])
    binding_predictions = predictor.predict_peptides(["SIINFEKL"])

    old_predictor = Class1AffinityPredictor.load()
    old_prediction = old_predictor.predict(["SIINFEKL"], allele=DEFAULT_ALLELE)

    assert len(binding_predictions) == 1
    # Approximate check -- presentation predictor uses the same affinity model
    # but values can differ slightly
    testing.assert_almost_equal(
        binding_predictions[0].affinity, old_prediction[0], decimal=0)


def test_mhcflurry_affinity_only():
    """MHCflurry_Affinity subclass only produces affinity predictions."""
    predictor = MHCflurry_Affinity(alleles=[DEFAULT_ALLELE])
    binding_predictions = predictor.predict_subsequences(
        protein_sequence_dict,
        peptide_lengths=[9])
    eq_(4, len(binding_predictions),
        "Expected 4 binding predictions from %s" % (binding_predictions,))

    prediction_scores = {
        (x.peptide, x.allele): x.affinity for x in binding_predictions
    }

    old_predictor = Class1AffinityPredictor.load()
    # test one prediction at a time to make sure there's no peptide/allele mixup
    for (peptide, allele), affinity in prediction_scores.items():
        prediction = old_predictor.predict([peptide], allele=allele)
        assert len(prediction) == 1
        testing.assert_almost_equal(prediction[0], affinity, decimal=0)


def test_mhcflurry_multiple_alleles():
    """MHCflurry affinity is per-allele; presentation is haplotype-level."""
    alleles = ["HLA-A*02:01", "HLA-B*07:02"]
    predictor = MHCflurry(alleles=alleles)
    results = predictor.predict(["SIINFEKL"])

    eq_(1, len(results), "Expected one PeptideResult")
    r = results[0]

    # Two per-allele affinity predictions, one haplotype-level presentation
    # prediction with best_allele attribution, and one allele-independent
    # antigen-processing prediction.
    eq_(4, len(r.preds), "Expected 4 predictions")
    eq_(2, len(r.filter(kind=Kind.pMHC_affinity)))
    eq_(1, len(r.filter(kind=Kind.pMHC_presentation)))
    eq_(1, len(r.filter(kind=Kind.antigen_processing)))

    # Both alleles should be present through affinity predictions
    # (the processing prediction is allele-less, so it doesn't add one).
    assert r.alleles == set(alleles)

    # All three kinds should be present
    assert r.kinds == {
        Kind.pMHC_affinity, Kind.pMHC_presentation, Kind.antigen_processing}


def test_mhcflurry_processing_score():
    """MHCflurry surfaces its antigen-processing (cleavage) score.

    The score is allele-independent (one per peptide, no allele) and matches
    the ``processing_score`` MHCflurry's presentation predictor computes.
    """
    from mhcflurry import Class1PresentationPredictor

    alleles = ["HLA-A*02:01", "HLA-B*07:02"]
    peptides = ["SIINFEKL", "GILGFVFTL"]
    n_flanks = ["AAA", "CCC"]
    c_flanks = ["KKK", "DDD"]

    predictor = MHCflurry(alleles=alleles)
    results = predictor.predict(peptides, n_flanks=n_flanks, c_flanks=c_flanks)

    # Ground truth straight from MHCflurry.
    raw = Class1PresentationPredictor.load().predict(
        peptides=peptides,
        alleles={a: [a] for a in alleles},
        n_flanks=n_flanks,
        c_flanks=c_flanks,
        include_affinity_percentile=False,
        verbose=0)
    expected = dict(zip(raw["peptide"], raw["processing_score"]))

    for r in results:
        processing = r.filter(kind=Kind.antigen_processing)
        eq_(1, len(processing),
            "Expected exactly one processing prediction per peptide")
        pred = processing[0]
        assert pred.allele == "", "Processing score is allele-independent"
        assert pred.predictor_name == "mhcflurry"
        # flanks are carried through as provenance
        idx = peptides.index(r.peptide)
        assert pred.n_flank == n_flanks[idx]
        assert pred.c_flank == c_flanks[idx]
        testing.assert_allclose(pred.score, expected[r.peptide], rtol=1e-5)
        # the convenience accessor resolves to the same prediction
        assert r.processing is not None
        assert r.processing.kind == Kind.antigen_processing

    # antigen_processing is advertised as an allele-independent supported kind
    support = predictor.kind_support()[Kind.antigen_processing]
    eq_("none", support["mhc_dependence"])
    eq_("none", support["mhc_class"])


def test_mhcflurry_processing_score_without_flanks():
    """The processing score is still emitted when no flanks are provided."""
    predictor = MHCflurry(alleles=["HLA-A*02:01"])
    r = predictor.predict(["SIINFEKL"])[0]
    processing = r.filter(kind=Kind.antigen_processing)
    eq_(1, len(processing), "Expected one processing prediction")
    pred = processing[0]
    assert pred.allele == ""
    assert pred.n_flank == "" and pred.c_flank == ""
    assert pred.score is not None


def test_mhcflurry_legacy_predict_peptides_unchanged():
    """Surfacing processing on predict() must not change the legacy path.

    The CLI (--output-csv) and predict_peptides go through the affinity-only
    BindingPredictionCollection path, which should stay one affinity record
    per (peptide, allele) with no antigen_processing rows.
    """
    alleles = ["HLA-A*02:01", "HLA-B*07:02"]
    peptides = ["SIINFEKL", "GILGFVFTL"]
    predictor = MHCflurry(alleles=alleles)
    collection = predictor.predict_peptides(peptides)

    eq_(len(peptides) * len(alleles), len(collection),
        "Legacy path should emit one affinity record per (peptide, allele)")
    for bp in collection:
        assert bp.affinity is not None
        assert bp.prediction_method_name == "mhcflurry"


def test_dla_and_high_resolution_requests_match_real_model_scores():
    """The generic mapping retains canine zeros and human request resolution."""
    from numpy.testing import assert_allclose
    requests = ['DLA-88*001:01', 'HLA-A*02:01:01:01']
    model = MHCflurry_Affinity(requests, include_affinity_percentile_ranks=False)
    peptides = ['SIINFEKLL']
    result = list(model.predict_peptides(peptides))
    assert {p.allele for p in result} == set(requests)
    direct = model.predictor.predict_to_dataframe(
        peptides=peptides * 2, alleles=['DLA-88*001:01', 'HLA-A*02:01'],
        include_percentile_ranks=False)
    assert_allclose([p.affinity for p in result], direct.prediction, rtol=1e-6)
