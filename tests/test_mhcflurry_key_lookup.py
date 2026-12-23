# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#       http://www.apache.org/licenses/LICENSE-2.0

"""Tests for the MHCflurry wrapper's presentation and affinity bookkeeping."""

import types

import numpy as np
import pandas as pd
import pytest

from mhctools import (
    MHC_CLASS_VALUES,
    MHC_DEPENDENCE_VALUES,
    MHCflurry,
    MHCflurry_Affinity,
)
from mhctools.pred import Kind


def _make_fake_predictor(
        aff_allele_str,
        pres_allele_str,
        supported,
        percent_rank_transforms=None,
        allele_to_sequence=None):
    """Build a fake mhcflurry Class1PresentationPredictor with configurable
    allele string in the affinity and presentation outputs."""
    predict_calls = []
    affinity_calls = []

    def predict_to_dataframe(
            peptides, alleles, include_percentile_ranks=True):
        affinity_calls.append({
            "peptides": list(peptides), "alleles": list(alleles),
            "include_percentile_ranks": include_percentile_ranks,
        })
        output_alleles = (
            [aff_allele_str] * len(peptides)
            if aff_allele_str is not None else list(alleles))
        data = {
            "peptide": peptides,
            "allele": output_alleles,
            "prediction": [500.0] * len(peptides),
        }
        if include_percentile_ranks:
            data["prediction_percentile"] = [1.5] * len(peptides)
        return pd.DataFrame(data)

    affinity_predictor = types.SimpleNamespace(
        predict_to_dataframe=predict_to_dataframe,
        supported_alleles=supported,
        affinity_calls=affinity_calls,
    )
    if percent_rank_transforms is not None:
        affinity_predictor.allele_to_percent_rank_transform = \
            percent_rank_transforms
    if allele_to_sequence is not None:
        affinity_predictor.allele_to_sequence = allele_to_sequence
        affinity_predictor.canonicalize_allele_name = lambda allele: allele

    def predict(
            peptides,
            alleles,
            sample_names=None,
            n_flanks=None,
            c_flanks=None,
            include_affinity_percentile=False,
            verbose=0,
            throw=True,
            affinity_model_kwargs=None,
            processing_batch_size="auto"):
        allele_arg = {
            k: list(v)
            for (k, v) in alleles.items()
        } if isinstance(alleles, dict) else list(alleles)
        predict_calls.append({
            "peptides": list(peptides),
            "alleles": allele_arg,
            "n_flanks": None if n_flanks is None else list(n_flanks),
            "c_flanks": None if c_flanks is None else list(c_flanks),
        })
        rows = []
        if isinstance(alleles, dict):
            for sample_name in alleles:
                for i, peptide in enumerate(peptides):
                    rows.append({
                        "peptide": peptide,
                        "peptide_num": i,
                        "sample_name": sample_name,
                        "best_allele": sample_name,
                        "presentation_score": 0.75,
                        "presentation_percentile": 2.0,
                    })
        else:
            for i, peptide in enumerate(peptides):
                rows.append({
                    "peptide": peptide,
                    "peptide_num": i,
                    "best_allele": pres_allele_str,
                    "presentation_score": 0.75,
                    "presentation_percentile": 2.0,
                })
        return pd.DataFrame(rows)
    return types.SimpleNamespace(
        affinity_predictor=affinity_predictor,
        predict=predict,
        predict_calls=predict_calls,
        supported_alleles=supported,
    )


def test_consistent_allele_strings_produce_correct_scores():
    fake = _make_fake_predictor(
        aff_allele_str="HLA-A*02:01",
        pres_allele_str="HLA-A*02:01",
        supported=["HLA-A*02:01"])
    p = MHCflurry(alleles=["HLA-A*02:01"], predictor=fake)
    results = p.predict(["SIINFEKLA"])
    assert len(results) == 1
    r = results[0]
    assert r.presentation.score == 0.75
    assert r.presentation.allele == "HLA-A*02:01"


def test_presentation_best_allele_is_attribution_not_affinity_lookup_key():
    fake = _make_fake_predictor(
        aff_allele_str="HLA-A*02:01",    # affinity output
        pres_allele_str="HLA-A0201",     # presentation attribution
        supported=["HLA-A*02:01"])
    p = MHCflurry(alleles=["HLA-A*02:01"], predictor=fake)
    result = p.predict(["SIINFEKLA"])[0]
    assert result.presentation.allele == "HLA-A*02:01"
    assert result.presentation.score == 0.75


def test_accepts_affinity_percentile_calibration_from_same_pseudosequence():
    fake = _make_fake_predictor(
        aff_allele_str="HLA-C*15:05",
        pres_allele_str="HLA-C*15:05",
        supported=["HLA-C*15:05"],
        percent_rank_transforms={"HLA-C*15:99": object()},
        allele_to_sequence={
            "HLA-C*15:05": "PSEUDOSEQ",
            "HLA-C*15:99": "PSEUDOSEQ",
        })
    predictor = MHCflurry(alleles=["HLA-C*15:05"], predictor=fake)
    results = predictor.predict(["SIINFEKLA"])
    assert results[0].affinity.percentile_rank == 1.5


def test_missing_affinity_percentile_calibration_raises_early():
    fake = _make_fake_predictor(
        aff_allele_str="HLA-C*15:05",
        pres_allele_str="HLA-C*15:05",
        supported=["HLA-C*15:05"],
        percent_rank_transforms={},
        allele_to_sequence={"HLA-C*15:05": "PSEUDOSEQ"})
    with pytest.raises(ValueError, match="affinity percentile ranks"):
        MHCflurry(alleles=["HLA-C*15:05"], predictor=fake)


def test_can_disable_missing_affinity_percentile_ranks():
    fake = _make_fake_predictor(
        aff_allele_str="HLA-C*15:05",
        pres_allele_str="HLA-C*15:05",
        supported=["HLA-C*15:05"],
        percent_rank_transforms={},
        allele_to_sequence={"HLA-C*15:05": "PSEUDOSEQ"})
    predictor = MHCflurry(
        alleles=["HLA-C*15:05"],
        predictor=fake,
        include_affinity_percentile_ranks=False)
    results = predictor.predict(["SIINFEKLA"])
    assert results[0].affinity.percentile_rank is None


def test_mhcflurry_kind_support_marks_presentation_as_haplotype_level():
    fake = _make_fake_predictor(
        aff_allele_str="HLA-A*02:01",
        pres_allele_str="HLA-A*02:01",
        supported=["HLA-A*02:01"])
    predictor = MHCflurry(
        alleles=["HLA-A*02:01"],
        default_peptide_lengths=[9],
        predictor=fake)

    support = predictor.kind_support()

    assert support[Kind.pMHC_affinity]["mhc_dependence"] == "single_allele"
    assert support[Kind.pMHC_presentation]["mhc_dependence"] == "haplotype"
    assert support[Kind.pMHC_presentation]["mhc_class"] == "I"
    assert support[Kind.pMHC_presentation]["mhc_dependence"] in (
        MHC_DEPENDENCE_VALUES)
    assert support[Kind.pMHC_presentation]["mhc_class"] in MHC_CLASS_VALUES


def test_mhcflurry_forwards_flanks_to_presentation_predictor():
    fake = _make_fake_predictor(
        aff_allele_str="HLA-A*02:01",
        pres_allele_str="HLA-A*02:01",
        supported=["HLA-A*02:01"])
    predictor = MHCflurry(
        alleles=["HLA-A*02:01"],
        default_peptide_lengths=[9],
        predictor=fake)

    results = predictor.predict(
        ["SIINFEKLA", "SIINFEKLA"],
        n_flanks=["NN", "XX"],
        c_flanks=["CC", "YY"])

    assert fake.predict_calls[0]["n_flanks"] == ["NN", "XX"]
    assert fake.predict_calls[0]["c_flanks"] == ["CC", "YY"]
    assert len(results) == 2
    assert results[0].presentation.n_flank == "NN"
    assert results[0].presentation.c_flank == "CC"
    assert results[1].presentation.n_flank == "XX"
    assert results[1].presentation.c_flank == "YY"


def test_mhcflurry_presentation_uses_full_haplotype_once():
    fake = _make_fake_predictor(
        aff_allele_str=None,
        pres_allele_str="HLA-B*07:02",
        supported=["HLA-A*02:01", "HLA-B*07:02"])
    predictor = MHCflurry(
        alleles=["HLA-A*02:01", "HLA-B*07:02"],
        predictor=fake)

    result = predictor.predict(["SIINFEKLA"])[0]

    assert len(fake.predict_calls) == 1
    assert set(fake.predict_calls[0]["alleles"]) == {
        "HLA-A*02:01",
        "HLA-B*07:02",
    }
    assert len(result.filter(kind=Kind.pMHC_affinity)) == 2
    assert len(result.filter(kind=Kind.pMHC_presentation)) == 1
    assert result.presentation.allele == "HLA-B*07:02"


@pytest.mark.parametrize("mode", ["haplotype", "per_allele"])
def test_native_affinities_share_one_pass_and_keep_ties_and_occurrences(monkeypatch, mode):
    from mhcflurry import (
        Class1AffinityPredictor, Class1PresentationPredictor,
        HistogramPercentRankTransform,
    )

    # Request B before A, opposite the backend's sorted evaluation order.
    # The two A requests also share one effective model key.
    b, a = "HLA-B*07:02", "HLA-A*02:01"
    requested = [b, a, "HLA-A*02:01:01:01"]
    peptides = ["GILGFVFTL", "NLVPMVATV", "GILGFVFTL"]
    calls = []

    def cartesian(peptides, alleles, **kwargs):
        calls.append((list(peptides.sequences), list(alleles)))
        return np.array([[50., 50.], [20., 80.], [50., 50.]])

    affinity = Class1AffinityPredictor(
        allele_to_allele_specific_models={a: [], b: []})
    monkeypatch.setattr(affinity, "predict_cartesian_pan_allele", cartesian)
    # Use native pooling and scoring, with fixed numerical inputs.
    transform = HistogramPercentRankTransform().fit(np.linspace(0, 1, 101), bins=100)
    backend = Class1PresentationPredictor(
        affinity_predictor=affinity,
        processing_predictor_with_flanks=types.SimpleNamespace(
            predict=lambda **kwargs: np.array([0.1, 0.2, 0.9])),
        weights_dataframe=pd.DataFrame(
            dict(intercept=[0.0], affinity_score=[1.0], processing_score=[1.0]),
            index=["with_flanks"]),
        percent_rank_transform=transform)
    predictor = MHCflurry(
        requested, predictor=backend, presentation_allele_mode=mode,
        include_affinity_percentile_ranks=False)
    results = predictor.predict(peptides, n_flanks=["M", "A", "V"], c_flanks=["", "S", "K"])

    assert calls == [(peptides, [a, b])]
    assert [r.peptide for r in results] == peptides
    assert [r.processing.score for r in results] == [0.1, 0.2, 0.9]
    assert [r.processing.n_flank for r in results] == ["M", "A", "V"]
    assert results[0].presentation.score != results[2].presentation.score
    for i, result in enumerate(results):
        affinities = result.filter(kind=Kind.pMHC_affinity)
        assert [p.allele for p in affinities] == requested
        assert [p.value for p in affinities] == ([80., 20., 20.] if i == 1 else [50.] * 3)
        assert all(p.percentile_rank is None for p in affinities)
        presentations = result.filter(kind=Kind.pMHC_presentation)
        assert [p.allele for p in presentations] == (
            [a if i == 1 else b] if mode == "haplotype" else requested)
        assert len(result.filter(kind=Kind.antigen_processing)) == 1


def test_mhcflurry_large_panel_uses_one_sample_per_allele():
    alleles = [
        "HLA-A*01:01",
        "HLA-A*02:01",
        "HLA-A*03:01",
        "HLA-B*07:02",
        "HLA-B*08:01",
        "HLA-C*07:01",
        "HLA-C*07:02",
    ]
    fake = _make_fake_predictor(
        aff_allele_str=None,
        pres_allele_str="unused",
        supported=alleles)
    predictor = MHCflurry(alleles=alleles, predictor=fake)

    result = predictor.predict(["SIINFEKLA"])[0]

    assert predictor.presentation_allele_mode == "per_allele"
    assert predictor.kind_support()[Kind.pMHC_presentation][
        "mhc_dependence"] == "single_allele"
    assert len(fake.predict_calls) == 1
    presentation_alleles = fake.predict_calls[0]["alleles"]
    assert set(presentation_alleles) == set(alleles)
    assert all(v == [k] for k, v in presentation_alleles.items())
    assert len(result.filter(kind=Kind.pMHC_affinity)) == len(alleles)
    presentations = result.filter(kind=Kind.pMHC_presentation)
    assert len(presentations) == len(alleles)
    assert {p.allele for p in presentations} == set(alleles)


def test_mhcflurry_rejects_large_explicit_haplotype():
    alleles = [
        "HLA-A*01:01",
        "HLA-A*02:01",
        "HLA-A*03:01",
        "HLA-B*07:02",
        "HLA-B*08:01",
        "HLA-C*07:01",
        "HLA-C*07:02",
    ]
    fake = _make_fake_predictor(
        aff_allele_str=None,
        pres_allele_str="unused",
        supported=alleles)

    with pytest.raises(ValueError, match="haplotype mode accepts at most"):
        MHCflurry(
            alleles=alleles,
            predictor=fake,
            presentation_allele_mode="haplotype")


def test_mhcflurry_predict_proteins_threads_flanking_context():
    fake = _make_fake_predictor(
        aff_allele_str="HLA-A*02:01",
        pres_allele_str="HLA-A*02:01",
        supported=["HLA-A*02:01"])
    predictor = MHCflurry(
        alleles=["HLA-A*02:01"],
        default_peptide_lengths=[9],
        predictor=fake)

    result = predictor.predict_proteins({"protein": "MSIINFEKLAC"})

    assert fake.predict_calls[0]["peptides"] == [
        "MSIINFEKL",
        "SIINFEKLA",
        "IINFEKLAC",
    ]
    assert fake.predict_calls[0]["n_flanks"] == ["", "M", "MS"]
    assert fake.predict_calls[0]["c_flanks"] == ["AC", "C", ""]
    middle = result["protein"][1]
    assert middle.peptide == "SIINFEKLA"
    assert middle.presentation.n_flank == "M"
    assert middle.presentation.c_flank == "C"


@pytest.mark.parametrize("mode", ["haplotype", "per_allele"])
def test_native_scan_expands_all_kinds_from_distinct_inputs(monkeypatch, mode):
    alleles = ["HLA-A*02:01", "HLA-B*07:02"]
    fake = _make_fake_predictor(None, alleles[1], supported=alleles)
    affinity_predict = fake.affinity_predictor.predict_to_dataframe
    presentation_predict = fake.predict

    # Make every submitted occurrence numerically different. If duplicate
    # inputs reach inference, their conflicting values must survive this stub.
    def affinity(**kwargs):
        frame = affinity_predict(**kwargs)
        frame["prediction"] = [100.0 + i for i in range(len(frame))]
        frame["prediction_percentile"] = [1.0 + i for i in range(len(frame))]
        return frame

    def presentation(**kwargs):
        frame = presentation_predict(**kwargs)
        frame["presentation_score"] = 0.1 + frame.peptide_num / 1000
        frame["presentation_percentile"] = 1.0 + frame.peptide_num
        frame["processing_score"] = 0.2 + frame.peptide_num / 1000
        return frame.iloc[::-1]

    monkeypatch.setattr(fake.affinity_predictor, "predict_to_dataframe", affinity)
    monkeypatch.setattr(fake, "predict", presentation)
    predictor = MHCflurry(
        alleles=alleles,
        default_peptide_lengths=[9],
        predictor=fake,
        presentation_allele_mode=mode,
        predictor_version="test-model-v1")
    predictor.n_flank_length = predictor.c_flank_length = 2
    proteins = {"first": "MASIINFEKLAGG", "copy": "MASIINFEKLAGG"}
    frame = predictor.predict_proteins_dataframe(proteins, sample_name="sample")

    assert len(fake.predict_calls) == len(fake.affinity_predictor.affinity_calls) == 1
    call = fake.predict_calls[0]
    assert len(call["peptides"]) == 5
    assert call["alleles"] == (
        alleles if mode == "haplotype" else {a: [a] for a in alleles})
    assert len(frame) == 10 * (4 if mode == "haplotype" else 5)
    assert set(frame.kind) == {
        Kind.pMHC_affinity, Kind.pMHC_presentation, Kind.antigen_processing}
    assert set(frame.predictor_version) == {"test-model-v1"}
    assert set(frame.sample_name) == {"sample"}
    assert list(frame[["source_sequence_name", "offset"]].drop_duplicates().itertuples(
        index=False, name=None)) == [(name, i) for name in proteins for i in range(5)]

    # Compare every value and metadata field, excluding only source location.
    first = frame[frame.source_sequence_name == "first"].drop(columns="source_sequence_name")
    copy = frame[frame.source_sequence_name == "copy"].drop(columns="source_sequence_name")
    pd.testing.assert_frame_equal(
        first.reset_index(drop=True), copy.reset_index(drop=True), check_exact=True)
    for (_, offset), rows in frame.groupby(["source_sequence_name", "offset"], sort=False):
        affinities = rows[rows.kind == Kind.pMHC_affinity]
        assert affinities.allele.tolist() == alleles
        assert affinities.value.tolist() == [100.0 + offset, 105.0 + offset]
        presentations = rows[rows.kind == Kind.pMHC_presentation]
        assert set(presentations.allele) == ({alleles[1]} if mode == "haplotype" else set(alleles))
        assert (presentations.score == 0.1 + offset / 1000).all()
        processing = rows[rows.kind == Kind.antigen_processing]
        assert processing.allele.tolist() == [""]
        assert processing.score.tolist() == [0.2 + offset / 1000]


def test_affinity_only_disabled_percentile_ranks_convert_to_none():
    def predict_to_dataframe(
            peptides, alleles, include_percentile_ranks=True):
        data = {
            "peptide": list(peptides),
            "allele": list(alleles),
            "prediction": [500.0] * len(peptides),
        }
        if include_percentile_ranks:
            data["prediction_percentile"] = [1.5] * len(peptides)
        return pd.DataFrame(data)

    fake = types.SimpleNamespace(
        predict_to_dataframe=predict_to_dataframe,
        supported_alleles=["HLA-A*02:232"],
    )
    predictor = MHCflurry_Affinity(
        alleles=["HLA-A*02:232"],
        predictor=fake,
        include_affinity_percentile_ranks=False)

    result = predictor.predict(["SIINFEKLA"])[0]

    assert result.affinity.percentile_rank is None
    assert result.best_affinity_by_rank is None


@pytest.fixture(params=[MHCflurry, MHCflurry_Affinity])
def allele_key_wrapper(request):
    return request.param


def _key_predictor(wrapper, supported, **kwargs):
    fake = _make_fake_predictor(
        aff_allele_str=None, pres_allele_str=supported[0],
        supported=supported, **kwargs)
    return fake if wrapper is MHCflurry else fake.affinity_predictor


@pytest.mark.parametrize('requested,key', [
    ('DLA-88*001:01', 'DLA-88*001:01'),
    ('DLA-88*01:01', 'DLA-88*001:01'),
    ('dla-88*001:01', 'DLA-88*001:01'),
    ('DLA-88*003:02', 'DLA-88*003:02'),
    ('DLA-88*03:02', 'DLA-88*003:02'),
    ('DLA-88*001:01', 'DLA-88*01:01'),
    ('HLA-A0201', 'HLA-A*02:01'),
    ('hla-a*02:01', 'HLA-A*02:01'),
    ('HLA-A*02:01', 'HLA-A0201'),
    ('H2-Kb', 'H-2-Kb'),
    ('H-2-Kb', 'H2-Kb'),
    ('predictor-native-key', 'predictor-native-key'),
])
def test_resolves_actual_supported_keys(allele_key_wrapper, requested, key):
    fake = _key_predictor(allele_key_wrapper, [key])
    model = allele_key_wrapper(
        [requested], predictor=fake, include_affinity_percentile_ranks=False)
    from mhctools.allele_normalization import normalize_allele_name_or_raw
    canonical = normalize_allele_name_or_raw(requested)
    assert model.alleles == [canonical]
    assert model._allele_model_names == {canonical: key}


@pytest.mark.parametrize('requested', [
    'DLA-88*999:99', 'HLA-A*99:99', 'foo',
    'HLA-A*02:01N', 'HLA-DQA1*01:01',
])
def test_rejects_unknown_or_non_equivalent_identities(allele_key_wrapper, requested):
    from mhctools.unsupported_allele import UnsupportedAllele
    fake = _key_predictor(allele_key_wrapper, ['DLA-88*001:01', 'HLA-A*02:01'])
    with pytest.raises(UnsupportedAllele):
        allele_key_wrapper(
            [requested], predictor=fake, include_affinity_percentile_ranks=False)


def test_exact_key_wins_but_ambiguous_non_exact_identity_is_rejected(allele_key_wrapper):
    from mhctools.unsupported_allele import UnsupportedAllele
    supported = ['DLA-88*001:01', 'DLA-88*01:01']
    fake = _key_predictor(allele_key_wrapper, supported)
    for exact in supported:
        model = allele_key_wrapper(
            [exact], predictor=fake, include_affinity_percentile_ranks=False)
        assert model.alleles == ["DLA-88*001:01"]
        assert model._allele_model_names == {"DLA-88*001:01": exact}
    with pytest.raises(UnsupportedAllele, match='Ambiguous'):
        allele_key_wrapper(
            ['dla-88*001:01'], predictor=fake,
            include_affinity_percentile_ranks=False)


def test_preserves_requested_order_and_forwards_resolved_keys(allele_key_wrapper):
    expected = ['DLA-88*003:02', 'H-2-Kb', 'HLA-A*02:01', 'DLA-88*001:01']
    fake = _key_predictor(allele_key_wrapper, expected)
    requested = 'DLA-88*03:02,H2-Kb,A0201,DLA-88*01:01,DLA-88*001:01'
    model = allele_key_wrapper(
        requested, predictor=fake, include_affinity_percentile_ranks=False)
    peptides = ['SIINFEKLA', 'SIINFEKLL']
    results = model.predict(peptides)
    canonical = ["DLA-88*003:02", "H2-K*b", "HLA-A*02:01", "DLA-88*001:01"]
    assert model.alleles == canonical
    affinity = fake.affinity_predictor if allele_key_wrapper is MHCflurry else fake
    assert affinity.affinity_calls[-1]['alleles'] == [a for a in expected for _ in peptides]
    assert affinity.affinity_calls[-1]['peptides'] == peptides * len(expected)
    assert all({p.allele for p in r.filter(kind=Kind.pMHC_affinity)} == set(canonical)
               for r in results)
    if allele_key_wrapper is MHCflurry:
        assert fake.predict_calls[-1]['alleles'] == expected


def test_percent_rank_support_uses_actual_dla_key(allele_key_wrapper):
    key = 'DLA-88*001:01'
    fake = _key_predictor(
        allele_key_wrapper, [key], percent_rank_transforms={key: object()})
    model = allele_key_wrapper(['DLA-88*01:01'], predictor=fake)
    assert model.alleles == [key]


@pytest.mark.parametrize('requested', ['A2', 'HLA-A*02', 'HLA-A*02:01P'])
def test_mhcflurry_rejects_groups_even_if_native_key_is_listed(allele_key_wrapper, requested):
    from mhctools.allele_normalization import AlleleIdentityError
    fake = _key_predictor(allele_key_wrapper, [requested])
    with pytest.raises(AlleleIdentityError):
        allele_key_wrapper([requested], predictor=fake)


def test_model_resolution_never_overwrites_requested_identity(allele_key_wrapper):
    canonical = ['HLA-A*02:01', 'HLA-A*02:01:01:01']
    fake = _key_predictor(allele_key_wrapper, ['HLA-A*02:01'])
    options = dict(include_affinity_percentile_ranks=False)
    if allele_key_wrapper is MHCflurry:
        options['presentation_allele_mode'] = 'per_allele'
    model = allele_key_wrapper(canonical, predictor=fake, **options)
    assert model.alleles == canonical
    assert model.allele_provenance()['model_alleles'] == {
        name: 'HLA-A*02:01' for name in canonical}
    for result in model.predict(['SIINFEKLL']):
        assert {p.allele for p in result.filter(kind=Kind.pMHC_affinity)} == set(canonical)
        if allele_key_wrapper is MHCflurry:
            assert {p.allele for p in result.filter(kind=Kind.pMHC_presentation)} == set(canonical)
    assert {p.allele for p in model.predict_peptides(['SIINFEKLL'])} == set(canonical)


@pytest.mark.parametrize("api", ["predict", "predict_peptides"])
@pytest.mark.parametrize("fault", ["reordered", "allele", "peptide", "short"])
def test_affinity_rows_must_match_each_requested_pair(allele_key_wrapper, api, fault):
    alleles = ["HLA-A*02:01", "HLA-B*07:02"]
    fake = _make_fake_predictor(None, alleles[0], alleles)
    original = fake.affinity_predictor.predict_to_dataframe

    def corrupted(**kwargs):
        frame = original(**kwargs)
        frame["prediction"] = [101., 102., 201., 202.]
        if fault == "reordered":
            return frame.iloc[::-1]
        if fault == "short":
            return frame.iloc[:-1]
        frame.loc[0, fault] = alleles[1] if fault == "allele" else "GILGFVFTL"
        return frame

    fake.affinity_predictor.predict_to_dataframe = corrupted
    backend = fake if allele_key_wrapper is MHCflurry else fake.affinity_predictor
    model = allele_key_wrapper(alleles, predictor=backend)
    with pytest.raises(ValueError, match="MHCflurry.*affinity"):
        getattr(model, api)(["SIINFEKLA", "GILGFVFTL"])


@pytest.mark.parametrize("field,value,match", [
    ("peptide_num", -1, "peptide_num"),
    ("peptide_num", 2, "peptide_num"),
    ("peptide_num", 0.5, "peptide_num"),
    ("peptide_num", True, "peptide_num"),
    ("peptide", "NLVPMVATV", "peptide"),
    ("n_flank", "V", "n_flank"),
    ("c_flank", "T", "c_flank"),
    ("sample_name", "HLA-C*04:01", "sample"),
    ("best_allele", "HLA-B*07:02", "allele"),
    ("processing_score", 0.9, "processing"),
])
def test_reject_mismatched_presentation_evidence(field, value, match):
    alleles = ["HLA-A*02:01", "HLA-B*07:02"]
    fake = _make_fake_predictor(None, alleles[0], alleles)
    original = fake.predict

    def corrupted(**kwargs):
        frame = original(**kwargs)
        frame["n_flank"] = kwargs["n_flanks"] * 2
        frame["c_flank"] = kwargs["c_flanks"] * 2
        frame["processing_score"] = [0.1, 0.2, 0.1, 0.2]
        frame[field] = frame[field].astype(object)
        frame.loc[0, field] = value
        return frame

    fake.predict = corrupted
    model = MHCflurry(alleles, predictor=fake, presentation_allele_mode="per_allele")
    with pytest.raises(ValueError, match=match):
        model.predict(["SIINFEKLA"] * 2, n_flanks=["M", "V"], c_flanks=["A", "T"])


def test_permuted_presentation_preserves_requested_order_and_distinct_flanks():
    alleles = ["HLA-B*07:02", "HLA-A*02:01"]
    fake = _make_fake_predictor(None, alleles[0], alleles)
    original = fake.predict

    def shuffled(**kwargs):
        frame = original(**kwargs)
        frame["presentation_score"] = [0.2, 0.3, 0.4, 0.5]
        frame["processing_score"] = [0.1, 0.8, 0.1, 0.8]
        return frame.iloc[::-1]

    fake.predict = shuffled
    model = MHCflurry(alleles, predictor=fake, presentation_allele_mode="per_allele")
    results = model.predict(["SIINFEKLA"] * 2, n_flanks=["M", "V"])
    for result, expected in zip(results, [[0.2, 0.4], [0.3, 0.5]], strict=True):
        rows = result.filter(kind=Kind.pMHC_presentation)
        assert [p.allele for p in rows] == alleles
        assert [p.score for p in rows] == expected
    assert [(r.processing.n_flank, r.processing.score) for r in results] == [
        ("M", 0.1), ("V", 0.8)]


@pytest.mark.parametrize("api", ["predict", "predict_peptides"])
@pytest.mark.parametrize("bad", [-1.0, 0.0, np.nan, np.inf, -np.inf, True, "3", None])
def test_invalid_ic50_never_reaches_a_score(allele_key_wrapper, api, bad):
    allele = "HLA-A*02:01"
    fake = _make_fake_predictor(None, allele, [allele])
    original = fake.affinity_predictor.predict_to_dataframe

    def invalid(**kwargs):
        return original(**kwargs).assign(prediction=bad)

    fake.affinity_predictor.predict_to_dataframe = invalid
    backend = fake if allele_key_wrapper is MHCflurry else fake.affinity_predictor
    model = allele_key_wrapper([allele], predictor=backend)
    with np.errstate(all="raise"), pytest.raises(
            ValueError, match=r"MHCflurry.*affinity.*GILGFVFTL.*HLA-A\*02:01"):
        getattr(model, api)(["GILGFVFTL"])


def test_native_shared_affinity_is_validated_before_conversion(monkeypatch):
    from mhcflurry import Class1AffinityPredictor, Class1PresentationPredictor

    allele = "HLA-A*02:01"
    backend = Class1PresentationPredictor(
        affinity_predictor=Class1AffinityPredictor(
            allele_to_allele_specific_models={allele: []}))
    frame = pd.DataFrame(dict(
        peptide=["GILGFVFTL"], peptide_num=[0], sample_name=[allele],
        best_allele=[allele], affinity=[-1.0], presentation_score=[0.4],
        presentation_percentile=[2.0]))
    monkeypatch.setattr(backend, "predict", lambda **kwargs: frame)
    model = MHCflurry([allele], predictor=backend, include_affinity_percentile_ranks=False)
    with pytest.raises(ValueError, match="affinity.*GILGFVFTL"):
        model.predict(["GILGFVFTL"])


def test_mhcflurry_affinity_scale_and_measurement_agree_across_apis(allele_key_wrapper):
    from mhcflurry.regression_target import from_ic50

    allele = "HLA-A*02:01"
    peptides = ["GILGFVFTL", "SIINFEKLA", "NLVPMVATV", "LLFGYPVYV"]
    values = np.array([0.01, 1., 500., 100000.])
    fake = _make_fake_predictor(None, allele, [allele])
    original = fake.affinity_predictor.predict_to_dataframe

    def measured(**kwargs):
        return original(**kwargs).assign(prediction=values)

    fake.affinity_predictor.predict_to_dataframe = measured
    backend = fake if allele_key_wrapper is MHCflurry else fake.affinity_predictor
    model = allele_key_wrapper([allele], predictor=backend)
    results = model.predict(peptides)
    legacy = list(model.predict_peptides(peptides))
    np.testing.assert_allclose([r.affinity.score for r in results], from_ic50(values))
    np.testing.assert_allclose([p.score for p in legacy], from_ic50(values))
    assert [r.affinity.value for r in results] == list(values)
    assert [p.affinity for p in legacy] == list(values)


@pytest.mark.parametrize("field,bad", [
    ("prediction_percentile", -4.0),
    ("prediction_percentile", 100.01),
    ("presentation_percentile", 130.),
    ("presentation_score", 4.),
    ("presentation_score", None),
    ("processing_score", -2.),
])
def test_invalid_mhcflurry_scores_and_percentiles_fail_with_context(field, bad):
    allele = "HLA-A*02:01"
    fake = _make_fake_predictor(None, allele, [allele])
    affinity = fake.affinity_predictor.predict_to_dataframe
    presentation = fake.predict
    if field == "prediction_percentile":
        fake.affinity_predictor.predict_to_dataframe = (
            lambda **kw: affinity(**kw).assign(prediction_percentile=bad))
    else:
        fake.predict = lambda **kw: presentation(**kw).assign(**{field: bad})
    model = MHCflurry([allele], predictor=fake)
    with pytest.raises(ValueError, match=r"MHCflurry.*GILGFVFTL"):
        model.predict(["GILGFVFTL"])


def test_mhcflurry_accepts_score_endpoints_and_honors_disabled_ranks():
    allele = "HLA-A*02:01"
    fake = _make_fake_predictor(None, allele, [allele])
    original = fake.affinity_predictor.predict_to_dataframe
    presentation = fake.predict
    fake.affinity_predictor.predict_to_dataframe = (
        lambda **kw: original(**kw).assign(prediction_percentile=[100., 0.]))
    fake.predict = lambda **kw: presentation(**kw).assign(
        presentation_score=[0., 1.], processing_score=[1., 0.],
        presentation_percentile=[100., 0.])
    peptides = ["GILGFVFTL", "SIINFEKLA"]
    for enabled in (True, False):
        model = MHCflurry(
            [allele], predictor=fake, include_affinity_percentile_ranks=enabled)
        results = model.predict(peptides)
        ranks = [100., 0.] if enabled else [None, None]
        assert [r.affinity.percentile_rank for r in results] == ranks
        assert [p.percentile_rank for p in model.predict_peptides(peptides)] == ranks
        assert [r.presentation.percentile_rank for r in results] == [100., 0.]
        assert [r.presentation.score for r in results] == [0., 1.]
        assert [r.processing.score for r in results] == [1., 0.]


@pytest.mark.parametrize("via_panel", [False, True])
def test_table_presentation_is_scored_for_each_rows_haplotype(via_panel):
    from mhctools import Panel, annotate_table
    from mhctools.annotate import specs_for_predictor

    a, b = "HLA-A*02:01", "HLA-B*07:02"
    fake = _make_fake_predictor(None, b, [a, b])
    original = fake.predict

    def scored(**kwargs):
        rows = original(**kwargs)
        rows["best_allele"] = kwargs["alleles"][-1]
        rows["presentation_score"] = 0.4 if kwargs["alleles"] == [a] else 0.8
        return rows

    fake.predict = scored
    model = MHCflurry([a, b], predictor=fake)
    table = pd.DataFrame(dict(
        peptide=["GILGFVFTL"] * 5, allele=["A0201", b, a, a + "," + b, a],
        n_flank=["A", "B", "C", "D", "A"]), index=[3, 8, 5, 2, 1])
    if via_panel:
        result = Panel([model]).annotate(table, allele_column="allele")
    else:
        result = annotate_table(table, specs_for_predictor(model), allele_column="allele")
    assert result.index.equals(table.index)
    assert result.mhcflurry_presentation.tolist() == [0.4, 0.8, 0.4, 0.8, 0.4]
    assert result.mhcflurry_presentation_best_allele.tolist() == [a, b, a, b, a]
    assert [(c["alleles"], c["n_flanks"]) for c in fake.predict_calls] == [
        ([a], ["A", "C"]), ([b], ["B"]), ([a, b], ["D"])]
    assert model.alleles == [a, b]
    assert model.predict(["GILGFVFTL"])[0].presentation.allele == b


def test_table_composite_retains_affinities_for_both_genotypes():
    from mhctools import IEDBForeignness, NeoantigenFitness, Panel

    a, b = "HLA-A*02:01", "HLA-B*07:02"
    fake = _make_fake_predictor(None, a, [a, b])
    original = fake.predict

    def scored(**kwargs):
        return original(**kwargs).assign(best_allele=kwargs["alleles"][0])

    fake.predict = scored
    model = MHCflurry([a, b], predictor=fake)
    peptide, ref = "MVMAYDHYV", "MVMAYDRYV"
    panel = Panel({"binding": model,
                   "foreign": IEDBForeignness(reference_peptides=[peptide]),
                   "fitness": NeoantigenFitness()})
    table = pd.DataFrame(dict(
        peptide=[peptide, peptide], reference_peptide=[ref, ref], allele=[a, b]))
    scored_table = panel.annotate(table, allele_column="allele")
    assert scored_table.fitness_best_allele.tolist() == [a, b]
    assert scored_table.fitness.notna().all()


def test_scalar_peptide_and_flanks_remain_one_mhcflurry_input(allele_key_wrapper):
    allele, peptide = "HLA-A*02:01", "SIINFEKLA"
    fake = _make_fake_predictor(None, allele, [allele])
    backend = fake if allele_key_wrapper is MHCflurry else fake.affinity_predictor
    model = allele_key_wrapper([allele], predictor=backend)
    assert [row.peptide for row in model.predict_peptides(peptide)] == [peptide]
    row, = model.predict(peptide, n_flanks="MV", c_flanks="TT")
    assert row.peptide == peptide
    if allele_key_wrapper is MHCflurry:
        assert (row.presentation.n_flank, row.presentation.c_flank) == ("MV", "TT")
