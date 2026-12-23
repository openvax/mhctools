"""Tests for the Kind-aware composable Panel class."""

import random

import pandas as pd
import pytest

from mhctools import (
    Calis,
    CavacoHalfLife,
    IEDBForeignness,
    ITCellCleavage,
    Kind,
    NeoAgGBM,
    NeoantigenFitness,
    PeptideResult,
    PhageScout,
    Panel,
    PeptideInput,
    Prediction,
    ProteasomePredictor,
    RandomBindingPredictor,
    SelfDissimilarity,
    TESLAClassifier,
    luksza_amplitude,
)
from mhctools.pred import COLUMNS


class _CountingMultiAlleleStub:
    """Deterministic multi-allele predictor that counts every predict() call."""

    def __init__(self, table, kind, mhc_class="I"):
        self._table = dict(table)
        self._kind = kind
        self._mhc_class = mhc_class
        self.calls = []

    def kind_support(self):
        return {
            self._kind: {
                "mhc_dependence": "single_allele",
                "mhc_class": self._mhc_class,
            },
        }

    def predict(self, peptides):
        if isinstance(peptides, str):
            peptides = [peptides]
        peps = list(peptides)
        self.calls.append(peps)
        out = []
        for pep in peps:
            preds = []
            for (p, allele), val in self._table.items():
                if p == pep:
                    preds.append(Prediction(
                        kind=self._kind,
                        score=val,
                        value=val,
                        peptide=pep,
                        allele=allele,
                        predictor_name="stub",
                    ))
            out.append(PeptideResult(preds=tuple(preds)))
        return out


class _CountingIEDBForeignness(IEDBForeignness):
    """Real IEDBForeignness that records how many times predict() ran."""

    def __init__(self, **kwargs):
        super().__init__(**kwargs)
        self.calls = []

    def predict(self, peptides):
        peps = [peptides] if isinstance(peptides, str) else list(peptides)
        self.calls.append(peps)
        return super().predict(peps)


class _StubProteasome(ProteasomePredictor):
    def __init__(self, probs_by_char, scoring=None):
        super().__init__(scoring=scoring)
        self._probs_by_char = dict(probs_by_char)

    def cleavage_probs(self, sequence):
        return [self._probs_by_char.get(ch, 0.1) for ch in sequence]


class _FixedTCRStub:
    def kind_support(self):
        return {
            Kind.pMHC_TCR_binding: {
                "mhc_dependence": "single_allele",
                "mhc_class": "I",
            },
        }

    def predict(self, tcrs):
        return []


def test_panel_accepts_list_tuples_and_dict_and_supports_same_model_twice():
    p_cterm = _StubProteasome({"L": 0.9, "A": 0.1, "W": 0.6}, scoring="cterm")
    p_full = _StubProteasome(
        {"L": 0.9, "A": 0.1, "W": 0.6},
        scoring="nterm_cterm_product_max_internal",
    )

    # 1. Plain list auto-names duplicates cleanly
    panel_list = Panel([p_cterm, p_full, Calis()])
    assert [name for name, _ in panel_list.steps] == [
        "stubproteasome", "stubproteasome_2", "calis"
    ]
    assert len(panel_list) == 3
    assert panel_list[0] is p_cterm
    assert panel_list["calis"] is panel_list[2]

    # 2. List of (name, step) tuples
    panel_tuples = Panel([("cterm", p_cterm), ("full", p_full)])
    assert list(panel_tuples.named_steps) == ["cterm", "full"]
    assert panel_tuples["full"] is p_full

    # 3. Dict (ordered mapping)
    panel_dict = Panel({"cterm": p_cterm, "full": p_full, "imm": Calis()})
    assert list(panel_dict.named_steps) == ["cterm", "full", "imm"]
    assert panel_dict.steps_for_kind(Kind.proteasome_cleavage) == (
        ("cterm", p_cterm),
        ("full", p_full),
    )

    df = pd.DataFrame({
        "peptide": ["AAAWAAAL"],
        "n_flank": ["AAW"],
        "c_flank": ["AAA"],
    })
    scored = panel_dict.annotate(df)
    # Explicitly named single-output steps use exact step names as columns!
    assert list(scored.columns) == ["peptide", "n_flank", "c_flank", "cterm", "full", "imm"]
    assert scored.loc[0, "cterm"] == pytest.approx(0.9)
    assert scored.loc[0, "full"] == pytest.approx(0.6 * 0.9 * (1.0 - 0.6))


def test_panel_wires_upstream_kinds_into_tesla_and_fitness_without_duplicate_runs():
    aff = _CountingMultiAlleleStub(
        {
            ("MVMAYDHYV", "HLA-A*02:01"): 15.0,
            ("MVMAYDRYV", "HLA-A*02:01"): 900.0,
            ("MVMAYDHYV", "HLA-B*07:02"): 250.0,
            ("MVMAYDRYV", "HLA-B*07:02"): 300.0,
        },
        Kind.pMHC_affinity,
    )
    stab = _CountingMultiAlleleStub(
        {
            ("MVMAYDHYV", "HLA-A*02:01"): 4.0,
            ("MVMAYDHYV", "HLA-B*07:02"): 5.0,
        },
        Kind.pMHC_stability,
    )
    iedb = _CountingIEDBForeignness(reference_peptides=["MVMAYDHYV"])

    # Neither TESLAClassifier() nor NeoantigenFitness() is manually wired!
    panel = Panel({
        "aff": aff,
        "stab": stab,
        "iedb": iedb,
        "calis": Calis(),
        "neoag": NeoAgGBM(),
        "tesla": TESLAClassifier(),
        "fitness": NeoantigenFitness(),
    })

    results = panel.predict(
        ["MVMAYDHYV"],
        reference_peptides=["MVMAYDRYV"],
        abundances=[60.0],
    )
    # CRITICAL: Each base predictor ran EXACTLY ONCE (aff batched mut + wt together!)
    assert aff.calls == [["MVMAYDHYV", "MVMAYDRYV"]]
    assert stab.calls == [["MVMAYDHYV"]]
    assert iedb.calls == [["MVMAYDHYV"]]

    assert len(results) == 1
    tesla_preds = {
        p.allele: p.score
        for p in results[0].filter(kind=Kind.immunogenicity)
        if p.predictor_name == "tesla"
    }
    assert tesla_preds == {"HLA-A*02:01": 1.0, "HLA-B*07:02": 0.0}

    fitness_preds = {
        p.allele: p.score
        for p in results[0].filter(kind=Kind.immunogenicity)
        if p.predictor_name == "neoantigen_fitness"
    }
    r_val = iedb.score_peptide("MVMAYDHYV")
    assert fitness_preds["HLA-A*02:01"] == pytest.approx(
        luksza_amplitude(900.0, 15.0) * r_val)
    assert fitness_preds["HLA-B*07:02"] == pytest.approx(
        luksza_amplitude(300.0, 250.0) * r_val)

    # predict_dataframe works uniformly with the same zero-duplication wiring
    aff.calls.clear()
    stab.calls.clear()
    iedb.calls.clear()
    tidy = panel.predict_dataframe(
        ["MVMAYDHYV"],
        sample_name="p1",
        reference_peptides=["MVMAYDRYV"],
        abundances=[60.0],
    )
    assert list(tidy.columns) == list(COLUMNS)
    assert len(aff.calls) == 1
    assert len(stab.calls) == 1
    assert len(iedb.calls) == 1

    # panel.annotate() also runs each base predictor EXACTLY ONCE!
    aff.calls.clear()
    stab.calls.clear()
    iedb.calls.clear()
    df = pd.DataFrame({
        "peptide": ["MVMAYDHYV"],
        "allele": ["HLA-A*02:01,HLA-B*07:02"],
        "reference_peptide": ["MVMAYDRYV"],
        "abundance": [60.0],
    })
    wide = panel.annotate(df, allele_column="allele")
    assert len(aff.calls) == 1
    assert len(stab.calls) == 1
    assert len(iedb.calls) == 1
    assert wide.loc[0, "tesla"] == 1.0
    assert wide.loc[0, "tesla_best_allele"] == "HLA-A*02:01"
    assert wide.loc[0, "fitness"] == pytest.approx(luksza_amplitude(900.0, 15.0) * r_val)
    assert wide.loc[0, "fitness_best_allele"] == "HLA-A*02:01"


@pytest.mark.parametrize("wiring", ["auto", "name", "instance"])
def test_protein_composites_reuse_upstream_batches_and_match_peptide_scores(wiring):
    mut, ref = "MVMAYDHYV", "MVMAYDRYV"
    a, b = "HLA-A*02:01", "HLA-B*07:02"
    aff = _CountingMultiAlleleStub(
        {(mut, a): 15., (ref, a): 900., (mut, b): 250., (ref, b): 300.},
        Kind.pMHC_affinity)
    stab = _CountingMultiAlleleStub({(mut, b): 5., (mut, a): 4.}, Kind.pMHC_stability)
    iedb = _CountingIEDBForeignness(reference_peptides=[mut])
    deps = {"auto": (None, None, None), "name": ("aff", "stab", "iedb"),
            "instance": (aff, stab, iedb)}[wiring]
    panel = Panel({
        "aff": aff, "stab": stab, "iedb": iedb,
        "tesla": TESLAClassifier(affinity_predictor=deps[0],
                                  stability_predictor=deps[1], foreignness_predictor=deps[2]),
        "fitness": NeoantigenFitness(affinity_predictor=deps[0], foreignness_predictor=deps[2]),
    })
    expected = panel.predict_dataframe([mut], reference_peptides=[ref], abundances=[60.])
    proteins = {"first": mut, "repeat": mut}
    for wrapped in (panel, Panel([panel])):
        for scan in (wrapped.predict_proteins, wrapped.predict_proteins_dataframe):
            for model in (aff, stab, iedb):
                model.calls.clear()
            result = scan(proteins, reference_peptides=iter([ref]), abundances=iter([60.]))
            assert aff.calls == [[mut, ref]]
            assert stab.calls == iedb.calls == [[mut]]
            if isinstance(result, dict):
                assert list(result) == list(proteins)
                for source, rows in result.items():
                    assert len(rows) == 1
                    assert all(p.source_sequence_name == source and p.offset == 0
                               for p in rows[0].preds)
                    assert [p.score for p in rows[0].preds] == list(expected.score)
            else:
                pd.testing.assert_frame_equal(result, pd.concat(
                    [expected.assign(source_sequence_name=source, offset=0)
                     for source in proteins], ignore_index=True))


def test_outer_composite_batches_references_only_with_nested_affinity():
    mut, ref, allele = "MVMAYDHYV", "MVMAYDRYV", "HLA-A*02:01"
    aff = _CountingMultiAlleleStub(
        {(mut, allele): 15., (ref, allele): 900.}, Kind.pMHC_affinity)
    stab = _CountingMultiAlleleStub({(mut, allele): 4.}, Kind.pMHC_stability)
    iedb = _CountingIEDBForeignness(reference_peptides=[mut])
    panel = Panel([Panel([Panel([aff]), stab]), iedb, TESLAClassifier(), NeoantigenFitness()])
    scanned = panel.predict_proteins_dataframe(
        {"s": mut, "repeat": mut}, reference_peptides=[ref], abundances=[60.])
    assert aff.calls == [[mut, ref]]
    assert stab.calls == iedb.calls == [[mut]]
    assert list(scanned.loc[scanned.predictor_name == "tesla", "score"]) == [1., 1.]
    assert set(scanned.peptide) == {mut}


def test_protein_composites_append_only_missing_references_to_native_batch():
    class CountingBinding(RandomBindingPredictor):
        def predict(self, peptides):
            self.calls.append(list(peptides))
            return super().predict(peptides)

    mut, second, ref = "MVMAYDHYV", "VMAYDHYVA", "MVMAYDRYV"
    proteins = {"s": mut + "A", "repeat": mut}
    binding = CountingBinding(default_peptide_lengths=[9])
    binding.calls = []
    state = random.getstate()
    direct = binding.predict_proteins(proteins)
    binding.calls.clear()
    random.setstate(state)
    panel = Panel([binding, IEDBForeignness(reference_peptides=[mut]), NeoantigenFitness()])
    result = panel.predict_proteins(proteins, reference_peptides=[ref, mut])
    assert binding.calls == [[mut, second, ref]]
    assert list(result) == list(proteins)
    for source, rows in result.items():
        assert [row.affinity for row in rows] == [row.affinity for row in direct[source]]
        assert all(row.immunogenicity is not None for row in rows)


def test_protein_composites_reuse_native_affinities_by_window():
    class FlankedAffinity(RandomBindingPredictor):
        uses_flanking_sequences = True
        flank_length = 1

        def predict_with_flanks(self, peptides, n_flanks, c_flanks):
            self.calls.append(list(zip(peptides, n_flanks, c_flanks)))
            return [PeptideResult(preds=(Prediction(
                kind=Kind.pMHC_affinity, peptide=pep, allele=self.alleles[0],
                score=1., value=values[pep, n], predictor_name="flanked"),))
                for pep, n in zip(peptides, n_flanks)]

    mut, ref = "MVMAYDHYV", "MVMAYDRYV"
    values = {(mut, ""): 15., (mut, "A"): 90., ("A" + mut[:-1], ""): 10., (ref, ""): 900.}
    aff = FlankedAffinity(alleles=["HLA-A*02:01"], default_peptide_lengths=[9])
    aff.calls = []
    iedb = _CountingIEDBForeignness(reference_peptides=[mut])
    panel = Panel([aff, iedb, NeoantigenFitness()])
    rows = panel.predict_proteins({"start": mut, "shift": "A" + mut},
                                  reference_peptides=[ref, ref], flank_length=1)
    assert aff.calls == [[(mut, "", ""), ("A" + mut[:-1], "", "V"),
                          (mut, "A", ""), (ref, "", "")]]
    assert iedb.calls == [[mut, "A" + mut[:-1]]]
    for row, value in [(rows["start"][0], 15.), (rows["shift"][1], 90.)]:
        assert row.affinity.value == value
        assert row.immunogenicity.score == pytest.approx(
            luksza_amplitude(900., value) * iedb.score_peptide(mut))
        assert row.immunogenicity.offset == row.offset
        assert row.immunogenicity.n_flank == row.affinity.n_flank


def test_panel_disambiguates_multiple_providers_and_guards_foreignness_semantics():
    aff1 = _CountingMultiAlleleStub(
        {("MVMAYDHYV", "HLA-A*02:01"): 15.0, ("MVMAYDRYV", "HLA-A*02:01"): 900.0},
        Kind.pMHC_affinity,
    )
    aff2 = _CountingMultiAlleleStub(
        {("MVMAYDHYV", "HLA-A*02:01"): 500.0, ("MVMAYDRYV", "HLA-A*02:01"): 500.0},
        Kind.pMHC_affinity,
    )
    stab = _CountingMultiAlleleStub(
        {("MVMAYDHYV", "HLA-A*02:01"): 4.0}, Kind.pMHC_stability)
    iedb = _CountingIEDBForeignness(reference_peptides=["GILGFVFTL"])
    self_diss = SelfDissimilarity(reference_proteome=["MKTAYIAKQRQISFVKSHFSRQ"])

    # Ambiguous: two affinity steps -> fails loudly without explicit step name
    ambiguous = Panel({"aff1": aff1, "aff2": aff2, "stab": stab, "tesla": TESLAClassifier()})
    with pytest.raises(ValueError, match="multiple upstream pMHC_affinity providers"):
        ambiguous.predict(
            ["MVMAYDHYV"], reference_peptides=["MVMAYDRYV"], abundances=[60.0])

    # Explicit step-name disambiguation works AND reuses aff1's cache (1 call total!)
    # Meanwhile SelfDissimilarity (emits Kind.foreignness) is NOT confused with IEDBForeignness!
    disambiguated = Panel({
        "aff1": aff1,
        "aff2": aff2,
        "stab": stab,
        "self_diss": self_diss,
        "iedb": iedb,
        "tesla": TESLAClassifier(affinity_predictor="aff1"),
        "fitness": NeoantigenFitness(affinity_predictor="aff1"),
    })
    aff1.calls.clear()
    aff2.calls.clear()
    res = disambiguated.predict(
        ["MVMAYDHYV"], reference_peptides=["MVMAYDRYV"], abundances=[60.0])
    assert aff1.calls == [["MVMAYDHYV", "MVMAYDRYV"]]
    assert aff2.calls == [["MVMAYDHYV"]]
    tesla_pred = [p for p in res[0].preds if p.predictor_name == "tesla"][0]
    assert tesla_pred.score == 1.0

    # Without IEDBForeignness, SelfDissimilarity MUST NOT be auto-wired into NeoantigenFitness
    wrong_foreign = Panel({
        "aff1": aff1,
        "self_diss": self_diss,
        "fitness": NeoantigenFitness(),
    })
    with pytest.raises(ValueError, match="requires an upstream IEDBForeignness"):
        wrong_foreign.predict(["MVMAYDHYV"], reference_peptides=["MVMAYDRYV"])

    # Using a step-name string outside Panel raises a clear ValueError
    with pytest.raises(ValueError, match="Panel step name"):
        TESLAClassifier(
            affinity_predictor="aff1", stability_predictor=stab
        ).predict(["MVMAYDHYV"], reference_peptides=["MVMAYDRYV"], abundances=[60.0])


def test_panel_annotate_class_steps_dedup_column_names_and_protein_scan():
    # Unnamed panel deduplicates redundant column suffixes (iedb_foreignness, not _foreignness_foreignness)
    iedb = IEDBForeignness(reference_peptides=["SIINFEKL"])
    cat_s = ITCellCleavage("S").as_peptide_predictor(scoring="cterm_minus_max_internal")
    assert cat_s.prediction_method_name == "itcell-cats-240"
    panel_classes = Panel([RandomBindingPredictor, Calis(), iedb, cat_s])
    df = pd.DataFrame({
        "peptide": ["SIINFEKL", "GILGFVFTL"],
        "allele": ["HLA-A*02:01", "HLA-B*07:02"],
        "n_flank": ["AAA", "GGG"],
        "c_flank": ["TTT", "CCC"],
    })
    scored = panel_classes.annotate(df, allele_column="allele")
    assert "randombindingpredictor_affinity" in scored.columns
    assert "calis_immunogenicity" in scored.columns
    assert "iedb_foreignness" in scored.columns
    assert "iedb_foreignness_foreignness" not in scored.columns
    assert "itcell_cats_240_endolysosomal_cleavage" in scored.columns

    # Protein scanning across mixed protein-scanning and peptide-only steps
    panel_inst = Panel({
        "mhc": RandomBindingPredictor(alleles=["HLA-A*02:01"]),
        "cat_s": cat_s,
        "calis": Calis(),
        "cavaco": CavacoHalfLife(),
    })
    by_prot = panel_inst.predict_proteins(
        {"ova": "AAASIINFEKLGGG"}, peptide_lengths=[8], flank_length=3)
    win = [r for r in by_prot["ova"] if r.peptide == "SIINFEKL"][0]
    assert win.offset == 3
    assert win.affinity is not None
    assert win.endolysosomal_cleavage is not None
    assert win.immunogenicity is not None
    assert win.peptide_half_life is not None


@pytest.mark.parametrize("item", [
    PeptideInput("SIINFEKL", occurrence_id="two", source_gene="second"),
    PeptideInput("SIINFEKL", n_term="acetylated", occurrence_id="acetyl"),
])
def test_panel_preserves_single_structured_peptide(item):
    model = CavacoHalfLife()
    expected = model.predict(item, on_unsupported="record")
    frame = model.predict_dataframe(item, on_unsupported="record")
    assert expected[0].preds[0].peptide_input == item
    single = Panel([model])
    for panel in (single, Panel([single])):
        for inputs in (item, [item]):
            assert panel.predict(inputs, on_unsupported="record") == expected
            pd.testing.assert_frame_equal(
                panel.predict_dataframe(inputs, on_unsupported="record"), frame,
                check_exact=True)
        if item.n_term == "acetylated":
            with pytest.raises(ValueError, match="Input 0 is unsupported"):
                panel.predict(item)


def test_panel_preserves_multiple_configured_alleles_and_repeated_peptides():
    model = RandomBindingPredictor(alleles=["HLA-A*02:01", "HLA-B*07:02"])
    peptides = ["MAAGVTDVG", "AAGVTDVGM", "MAAGVTDVG"]
    state = random.getstate()
    expected = model.predict_dataframe(peptides)
    assert len(expected) == 6
    for panel in (Panel([model]), Panel([Panel([model])])):
        random.setstate(state)
        pd.testing.assert_frame_equal(
            panel.predict_dataframe(iter(peptides)), expected, check_exact=True)


def test_wrapping_a_binding_predictor_preserves_native_rows_and_scores():
    proteins = {"p": "MAAGVTDVGMAVATGSWDSFLK", "repeat": "MAAGVTDVG"}
    model = RandomBindingPredictor(alleles=["HLA-A*02:01"], default_peptide_lengths=[9])
    panel = Panel([("binding", model)])
    assert panel.resolve_peptide_lengths() == [9]
    assert panel.protein_input_flank_lengths() == (0, 0)
    # Replay the same random draws to detect changes in batch order.
    state = random.getstate()
    direct = model.predict_proteins_dataframe(proteins)
    assert len(direct) == 15
    for wrapped in (panel, Panel([panel])):
        random.setstate(state)
        pd.testing.assert_frame_equal(
            wrapped.predict_proteins_dataframe(proteins), direct, check_exact=True)
    random.setstate(state)
    recorded = panel.predict_proteins_dataframe(proteins, flank_length=2)
    assert recorded.n_flank.str.len().max() == recorded.c_flank.str.len().max() == 2
    keys = ["source_sequence_name", "offset"]
    pd.testing.assert_frame_equal(
        recorded.set_index(keys).sort_index().drop(columns=["n_flank", "c_flank"]),
        direct.set_index(keys).sort_index().drop(columns=["n_flank", "c_flank"]),
        check_exact=True)


def test_empty_panel_calls_validate_options_without_running_unrelated_models():
    binding = _CountingMultiAlleleStub({}, Kind.pMHC_affinity)
    panel = Panel([binding, CavacoHalfLife()])
    for wrapped in (panel, Panel([panel])):
        for predict in (wrapped.predict, wrapped.predict_dataframe,
                        wrapped.predict_proteins, wrapped.predict_proteins_dataframe):
            with pytest.raises(ValueError, match="one entry per input"):
                predict([], isoelectric_points=iter([10]))
            assert len(predict([], isoelectric_points=[])) == 0
    assert binding.calls == []


@pytest.mark.parametrize("proteins", [{}, {"s": "AAA"}])
def test_empty_panel_scans_validate_native_lengths_without_inference(proteins):
    class NoInference(RandomBindingPredictor):
        def predict(self, peptides):
            pytest.fail("no windows to score")

    binding = NoInference()
    for wrapped in (Panel([binding]), Panel([Calis(), Panel([binding])])):
        for scan in (wrapped.predict_proteins, wrapped.predict_proteins_dataframe):
            with pytest.raises(ValueError, match="Invalid peptide length 7, shorter than min 8"):
                scan(proteins, peptide_lengths=7)
            assert len(scan(proteins, peptide_lengths=9)) == 0


def test_nested_protein_options_preserve_values_provenance_and_validation():
    model = CavacoHalfLife()
    single = Panel([model], default_peptide_lengths=3)
    nested = Panel([single])
    options = {"isoelectric_points": [10]}
    proteins = {"s": "AAA"}
    direct = model.predict(["AAA"], **options)[0].peptide_half_life
    expected = single.predict_proteins_dataframe(proteins, **options)

    for panel in (single, nested, Panel([nested])):
        result = panel.predict_proteins(proteins, **options)["s"][0].peptide_half_life
        assert result.value == direct.value
        assert result.predictor_version == direct.predictor_version
        assert result.measurement_context == direct.measurement_context
        assert result.cache_key == direct.cache_key
        pd.testing.assert_frame_equal(
            panel.predict_proteins_dataframe(proteins, **options), expected, check_exact=True)
        for scan in (panel.predict_proteins, panel.predict_proteins_dataframe):
            with pytest.raises(ValueError, match="one entry per input"):
                scan(proteins, isoelectric_points=[])
            with pytest.raises(TypeError, match="unrecognized_option"):
                scan(proteins, unrecognized_option=True)


def test_mixed_protein_options_reach_only_matching_steps_and_replay_iterators():
    proteins = {"p": "MAAGVTDVGM", "repeat": "MAAGVTDVG"}
    binding = RandomBindingPredictor(default_peptide_lengths=[9])
    panel = Panel([binding, Panel([Calis()]), CavacoHalfLife(), Panel([CavacoHalfLife])])
    expected = CavacoHalfLife().predict(
        ["MAAGVTDVG", "AAGVTDVGM"], isoelectric_points=[10, 6])
    expected_keys = {r.peptide: r.peptide_half_life.cache_key for r in expected}
    state = random.getstate()
    native = binding.predict_proteins(proteins)
    random.setstate(state)
    mixed = panel.predict_proteins(proteins, isoelectric_points=iter([10, 6]))
    for name, rows in mixed.items():
        by_offset = {r.offset: r.affinity for r in native[name]}
        for row in rows:
            assert row.immunogenicity is not None
            assert [p.cache_key for p in row.preds[2:]] == [expected_keys[row.peptide]] * 2
            assert row.affinity == by_offset[row.offset]


def test_panel_scan_lengths_follow_nested_defaults_and_explicit_overrides():
    model = RandomBindingPredictor(default_peptide_lengths=[10, 8])
    implicit = Panel([Panel([Calis()]), Panel([model]), RandomBindingPredictor()])
    explicit = Panel([implicit], default_peptide_lengths=11)
    for panel, override, expected in (
            (implicit, None, [10, 8]), (explicit, None, [11]),
            (explicit, 9, [9]), (explicit, [9, 8], [9, 8])):
        assert panel.resolve_peptide_lengths(override) == expected
        rows = panel.predict_proteins({"p": "MAAGVTDVGMAV"}, peptide_lengths=override)["p"]
        assert [(len(r.peptide), r.offset) for r in rows] == [
            (length, i) for length in expected for i in range(13 - length)]
    implicit.resolve_peptide_lengths().clear()
    assert model.default_peptide_lengths == [10, 8]
    for invalid in ([], [0], [-1], [True], [8.5]):
        with pytest.raises(ValueError, match="non-empty"):
            explicit.resolve_peptide_lengths(invalid)


def test_panel_lazy_steps_and_whole_protein_context():
    lazy = Panel([Calis])
    assert lazy.resolve_peptide_lengths() == [9]
    assert lazy.protein_input_flank_lengths() == (0, 0)
    assert len(lazy.predict_proteins("MAAGVTDVGMAV")["seq"]) == 4
    for step in (_StubProteasome({"A": 0.2}), ITCellCleavage("S").as_peptide_predictor()):
        panel = Panel([lazy, Panel([step])], default_peptide_lengths=9)
        assert panel.protein_input_flank_lengths() is None
        protein = "MAAGVTDVGMAV"
        direct = step.predict_proteins(protein, peptide_lengths=[9], flank_length=2)
        mixed = panel.predict_proteins(protein, flank_length=2)
        assert [r.preds[-1] for r in mixed["seq"]] == [r.preds[0] for r in direct["seq"]]


def test_panel_validation_errors():
    with pytest.raises(ValueError, match="at least one step"):
        Panel([])
    with pytest.raises(ValueError, match="Duplicate Panel step name"):
        Panel([("a", Calis()), ("a", Calis())])
    with pytest.raises(TypeError, match="as_peptide_predictor"):
        Panel([PhageScout()])
    with pytest.raises(TypeError, match="fixed pMHC target"):
        Panel([_FixedTCRStub()])
    with pytest.raises(TypeError, match="not_a_kwarg"):
        Panel([Calis()]).predict(["SIINFEKL"], not_a_kwarg=1)
    with pytest.raises(KeyError, match="missing"):
        _ = Panel({"calis": Calis()})["missing"]


@pytest.mark.parametrize("mixed", [False, True])
def test_panel_and_table_refuse_mismatched_prediction_identity(mixed):
    from mhctools import annotate_table
    from mhctools.annotate import specs_for_predictor
    from mhctools.panel import CachedPredictor

    first, second = "GILGFVFTL", "SIINFEKLA"
    a = "HLA-A*02:01"
    model = _CountingMultiAlleleStub(
        {(first, a): 8., (second, a): 12000.}, Kind.pMHC_affinity)
    original = model.predict

    def mismatched(peptides):
        x, y = original(peptides)
        if mixed:
            return [PeptideResult(preds=x.preds + y.preds), y]
        return [y, x]

    model.predict = mismatched
    panel = Panel([model])
    table = pd.DataFrame(dict(peptide=[first, second]))
    cache = {}
    for run in (
            lambda: panel.predict([first, second]),
            lambda: panel.annotate(table),
            lambda: annotate_table(table, specs_for_predictor(model)),
            lambda: CachedPredictor(model, cache).predict([first, second])):
        with pytest.raises(ValueError, match="GILGFVFTL.*SIINFEKLA"):
            run()
    assert cache == {}


def test_cached_predictor_preserves_generators_and_batches_unique_misses():
    from mhctools.panel import CachedPredictor

    first, second = "GILGFVFTL", "SIINFEKLA"
    a = "HLA-A*02:01"
    model = _CountingMultiAlleleStub(
        {(first, a): 8., (second, a): 12000.}, Kind.pMHC_affinity)
    cached = CachedPredictor(model, {})
    assert cached.predict(iter([first]))[0].peptide == first
    for _ in range(2):
        results = cached.predict(iter([second, first, second]))
        assert [r.peptide for r in results] == [second, first, second]
    assert model.calls == [[first], [second]]


def test_panel_preserves_paired_and_positioned_records():
    model = NeoAgGBM()
    pair = ("MVMAYDHYV", "MVMAYDRYV")
    requests = [pair, (*pair, 7)]
    panel = Panel([model])
    assert panel.predict(iter(requests)) == model.predict(requests)
    pd.testing.assert_frame_equal(panel.predict_dataframe(requests), model.predict_dataframe(requests))


def test_standalone_references_survive_empty_panel_scan():
    peptide = "GILGFVFTL"
    for step in (RandomBindingPredictor(), Panel([RandomBindingPredictor()])):
        windows, refs = Panel([step]).predict_proteins_with_references(
            {"short": "AAA"}, [9], [peptide])
        assert windows == {}
        assert refs[peptide].affinity.peptide == peptide
