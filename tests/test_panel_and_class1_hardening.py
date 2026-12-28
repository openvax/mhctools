"""Regression tests for Panel, annotate_table, Class1Presentation, and Class1Processing (#889, #895, #905)."""

from __future__ import annotations

import math

import pandas as pd
import pytest

from mhctools import (
    AnnotationSpec,
    CavacoHalfLife,
    Class1Presentation,
    Class1ProcessingPredictor,
    DeepTAP,
    ERAMER,
    HumanTAPSMM,
    IEDBForeignness,
    Kind,
    MHCflurry,
    MHCflurry_Processing,
    NeoantigenFitness,
    Panel,
    PeptideInput,
    PeptideResult,
    Prediction,
    TESLAClassifier,
    UnsupportedResidueError,
    annotate_table,
)
from mhctools.panel import CachedPredictor, predict_peptide_batch
from mhctools.pepsickle import Pepsickle

from .test_class1_presentation import A, B, PRAME, RankPanel, TapScores
from .test_class1_processing import _StubFlurryProcModel, _StubProcessing
from .test_deeptap import _stub_home
from .test_mhcflurry_key_lookup import _make_fake_predictor


class _CountingAffinityStub:
    """Flank-aware or sequence-only affinity stub recording every predict() call."""

    def __init__(self, alleles, scores_by_pep, *, uses_flanks=False):
        self.alleles = list(alleles)
        self.scores_by_pep = dict(scores_by_pep)
        self.uses_flanking_sequences = uses_flanks
        self.calls = []

    def kind_support(self):
        support = {
            Kind.pMHC_affinity: {"mhc_dependence": "single_allele", "mhc_class": "I"},
        }
        if self.uses_flanking_sequences:
            support[Kind.antigen_processing] = {
                "mhc_dependence": "none",
                "mhc_class": "I",
            }
        return support

    def predict(self, peptides, n_flanks=None, c_flanks=None):
        items = list(peptides)
        self.calls.append((
            items,
            list(n_flanks) if n_flanks is not None else None,
            list(c_flanks) if c_flanks is not None else None,
        ))
        results = []
        for idx, item in enumerate(items):
            seq = item.sequence if isinstance(item, PeptideInput) else item.strip().upper()
            nf = n_flanks[idx].strip().upper() if n_flanks is not None else ""
            cf = c_flanks[idx].strip().upper() if c_flanks is not None else ""
            preds = []
            for allele in self.alleles:
                aff = self.scores_by_pep.get((seq, allele), 50.0)
                preds.append(Prediction(
                    kind=Kind.pMHC_affinity,
                    peptide=seq,
                    allele=allele,
                    n_flank=nf,
                    c_flank=cf,
                    value=aff,
                    score=1.0 - min(aff / 50000.0, 1.0),
                    predictor_name="stub_aff",
                ))
            if self.uses_flanking_sequences:
                preds.append(Prediction(
                    kind=Kind.antigen_processing,
                    peptide=seq,
                    allele="",
                    n_flank=nf,
                    c_flank=cf,
                    score=0.9 if nf else 0.2,
                    predictor_name="stub_aff",
                ))
            results.append(PeptideResult(preds=tuple(preds)))
        return results


class _CountingStabilityStub:
    uses_flanking_sequences = False

    def __init__(self, alleles, score=4.0):
        self.alleles = list(alleles)
        self.score = score
        self.calls = []

    def kind_support(self):
        return {Kind.pMHC_stability: {"mhc_dependence": "single_allele", "mhc_class": "I"}}

    def predict(self, peptides):
        items = list(peptides)
        self.calls.append(items)
        out = []
        for item in items:
            seq = item.sequence if isinstance(item, PeptideInput) else item.strip().upper()
            out.append(PeptideResult(preds=tuple(
                Prediction(
                    kind=Kind.pMHC_stability,
                    peptide=seq,
                    allele=allele,
                    score=self.score,
                    predictor_name="stub_stab",
                )
                for allele in self.alleles
            )))
        return out


# --- #889: Panel & annotate_table -------------------------------------------


def test_panel_and_cached_predictor_preserve_peptide_input_and_references():
    # CachedPredictor preserves distinct PeptideInput chemical forms without calling .strip().
    model = CavacoHalfLife()
    free = PeptideInput("SIINFEKL", occurrence_id="free")
    acetyl = PeptideInput("SIINFEKL", n_term="acetylated", occurrence_id="acetyl")

    calls = []
    original_predict = model.predict

    def counting_predict(peptides, **kwargs):
        calls.append(list(peptides))
        return original_predict(peptides, **kwargs)

    model.predict = counting_predict
    cache = {}
    cached = CachedPredictor(model, cache)
    first = cached.predict([free])
    second = cached.predict([free])
    assert first == second
    assert len(calls) == 1
    assert calls[0] == [free]
    assert free in cache
    assert str(free).strip().upper() not in cache

    # Distinct PeptideInput with different chemistry does not collide with `free`.
    panel = Panel([CavacoHalfLife()])
    out = panel.predict([free, acetyl], on_unsupported="record")
    assert out[0].preds[0].peptide_input == free
    assert out[1].preds[0].peptide_input == acetyl
    assert out[0].preds[0].measurement_context.status == "available"
    assert out[1].preds[0].measurement_context.status == "unsupported"

    # Reference batching extracts .sequence from PeptideInput instead of str(PeptideInput).
    mut = PeptideInput("MVMAYDHYV")
    wt = PeptideInput("MVMAYDRYV")
    aff = _CountingAffinityStub([A], {("MVMAYDHYV", A): 15.0, ("MVMAYDRYV", A): 500.0})
    batch_res, batch_cache = predict_peptide_batch(aff, [mut], {}, ["MVMAYDRYV"])
    assert len(batch_res) == 1
    assert batch_res[0].peptide == "MVMAYDHYV"
    assert set(batch_cache) == {"MVMAYDHYV", "MVMAYDRYV"}
    assert aff.calls == [(["MVMAYDHYV", "MVMAYDRYV"], None, None)]

    from mhctools.panel import reference_batches

    aff_only = _CountingAffinityStub([A], {("MVMAYDHYV", A): 15.0, ("MVMAYDRYV", A): 500.0})
    stab = _CountingStabilityStub([A])
    tesla_steps = [("aff", aff_only), ("stab", stab), ("tesla", TESLAClassifier())]
    assert reference_batches(tesla_steps, [wt]) == {"aff": ["MVMAYDRYV"]}
    tesla_panel = Panel(tesla_steps)
    res = tesla_panel.predict(
        ["MVMAYDHYV"],
        reference_peptides=["MVMAYDRYV"],
        abundances=[60.0],
    )
    assert len(res) == 1
    assert aff_only.calls == [(["MVMAYDHYV", "MVMAYDRYV"], None, None)]


def test_nested_panel_preserves_flanks_and_reference_peptides_without_length_mismatch():
    flank_aff = _CountingAffinityStub(
        [A],
        {("MVMAYDHYV", A): 20.0, ("MVMAYDRYV", A): 800.0},
        uses_flanks=True,
    )
    stab = _CountingStabilityStub([A])
    iedb = IEDBForeignness(reference_peptides=["MVMAYDHYV"])

    inner = Panel([("aff", flank_aff), ("stab", stab), ("iedb", iedb), ("tesla", TESLAClassifier())])
    assert inner.uses_flanking_sequences is True
    assert Panel([stab]).uses_flanking_sequences is False

    outer = Panel([
        ("inner", inner),
        ("fitness", NeoantigenFitness(foreignness_predictor=iedb)),
    ])
    assert outer.uses_flanking_sequences is True

    results = outer.predict(
        ["MVMAYDHYV"],
        n_flanks=["LQCL"],
        c_flanks=["TEWT"],
        reference_peptides=["MVMAYDRYV"],
        abundances=[60.0],
    )
    assert len(results) == 1
    # Flanks reached the nested flank-aware predictor without being dropped.
    assert flank_aff.calls[0] == (["MVMAYDHYV"], ["LQCL"], ["TEWT"])
    # Mutant peptide was reused from flanked cache; only WT reference ran unflanked.
    assert flank_aff.calls[1:] == [(["MVMAYDRYV"], None, None)]
    # Both TESLA (inner) and NeoantigenFitness (outer) produced predictions.
    names = {p.predictor_name for p in results[0].preds}
    assert "tesla" in names
    assert "neoantigen_fitness" in names


def test_panel_reuses_flanked_affinity_cache_for_flankless_composites_without_recomputing():
    flank_aff = _CountingAffinityStub(
        [A],
        {
            ("SIINFEKLA", A): 12.0,
            ("GILGFVFTL", A): 25.0,
            ("SIINFEKLV", A): 600.0,
            ("GILGFVFTV", A): 900.0,
        },
        uses_flanks=True,
    )
    stab = _CountingStabilityStub([A])
    iedb = IEDBForeignness(reference_peptides=["SIINFEKLA"])
    panel = Panel([("aff", flank_aff), ("stab", stab), ("iedb", iedb), ("tesla", TESLAClassifier())])

    results = panel.predict(
        ["SIINFEKLA", "GILGFVFTL"],
        n_flanks=["AAA", "GGG"],
        c_flanks=["TTT", "CCC"],
        reference_peptides=["SIINFEKLV", "GILGFVFTV"],
        abundances=[50.0, 50.0],
    )
    assert len(results) == 2
    # Call 1: mutant peptides with flanks; Call 2: ONLY unseen WT references.
    assert flank_aff.calls == [
        (["SIINFEKLA", "GILGFVFTL"], ["AAA", "GGG"], ["TTT", "CCC"]),
        (["SIINFEKLV", "GILGFVFTV"], None, None),
    ]

    # Flank-dependent antigen_processing must NOT reuse a flanked entry for an
    # unflanked query (processing scores differ with vs without flanks).
    cache = {("SIINFEKLA", "AAA", "TTT"): results[0]}
    proc_cached = CachedPredictor(
        flank_aff, cache, required_kind=Kind.antigen_processing)
    unflanked = proc_cached.predict(["SIINFEKLA"])
    assert unflanked[0].processing.score == pytest.approx(0.2)
    assert len(flank_aff.calls) == 3


def test_panel_predict_proteins_binds_class1_processing_and_handles_lowercase_proteins():
    mf = MHCflurry_Processing(predictor=_StubFlurryProcModel(bonus_flank=0.15), use_flanks=True)
    mf_calls = []
    orig_mf = mf.predict

    def track_mf(*args, **kwargs):
        mf_calls.append(len(args[0]))
        return orig_mf(*args, **kwargs)

    mf.predict = track_mf

    class _StubPepsickle(Pepsickle):
        def __init__(self):
            super().__init__(scoring="cterm")
            self.batches = []

        def cleavage_batch(self, sequences):
            seqs = list(sequences)
            self.batches.append(seqs)
            return {seq: [0.4] * (len(seq) - 1) + [0.0] for seq in seqs}, {}

    cleavage = _StubPepsickle()
    panel = Panel([
        ("mf", mf),
        ("pep", cleavage),
        ("proc", Class1ProcessingPredictor(
            weights={"mhcflurry_processing": 0.5, "pepsickle": 0.5},
            mhcflurry_predictor="mf",
            pepsickle_predictor="pep",
        )),
    ])

    # Lowercase protein input must not KeyError on alignment and must bind
    # upstream step names cleanly without running mf or cleavage twice.
    proteins = {"ova": "sgleqlksiinfekl"}
    by_prot = panel.predict_proteins(proteins, peptide_lengths=[8], flank_length=4)
    assert len(by_prot["ova"]) == 8
    assert len(mf_calls) == 1
    assert len(cleavage.batches) == 1

    cterm_window = by_prot["ova"][-1]
    assert cterm_window.peptide == "SIINFEKL"
    assert cterm_window.cleavage.score == pytest.approx(1.0)
    comp = cterm_window.filter(predictor_name="class1_processing")
    assert len(comp) == 1
    assert comp[0].score is not None
    assert len(comp[0].n_flank) == 4
    assert comp[0].c_flank == ""
    # Upstream component predictions are not duplicated in the merged result.
    assert len(cterm_window.filter(predictor_name="mhcflurry_processing")) == 1
    assert len(cterm_window.filter(predictor_name="pepsickle")) == 1


def test_annotate_table_haplotype_mode_handles_unconfigured_and_blank_alleles():
    c = "HLA-C*07:02"

    def _with_processing(fake):
        orig = fake.predict
        fake.predict = lambda **kwargs: orig(**kwargs).assign(processing_score=0.65)
        return fake

    mhc_hap = MHCflurry(
        [A, B],
        predictor=_with_processing(_make_fake_predictor(None, A, [A, B])),
        presentation_allele_mode="haplotype",
    )
    pres_hap = Class1Presentation(
        [A, B],
        presentation_allele_mode="haplotype",
        predictor=_with_processing(_make_fake_predictor(None, None, [A, B])),
        netmhcpan_predictor=RankPanel(),
        deeptap_predictor=TapScores(),
    )
    table = pd.DataFrame({
        "peptide": [PRAME] * 5,
        "hla": [A, f"{A},{B}", f"{A},{c}", c, ""],
        "n_flank": ["LQCL"] * 5,
        "c_flank": ["L"] * 5,
    })

    # MHCflurry haplotype mode: unconfigured and blank rows get NaN for affinity
    # and presentation while preserving allele-independent processing.
    out_mhc = annotate_table(table, [mhc_hap], allele_column="hla")
    assert out_mhc["mhcflurry_affinity"].iloc[:3].notna().all()
    assert out_mhc["mhcflurry_presentation"].iloc[:3].notna().all()
    assert math.isnan(out_mhc["mhcflurry_affinity"].iloc[3])
    assert math.isnan(out_mhc["mhcflurry_presentation"].iloc[3])
    assert math.isnan(out_mhc["mhcflurry_affinity"].iloc[4])
    assert math.isnan(out_mhc["mhcflurry_presentation"].iloc[4])
    assert out_mhc["mhcflurry_processing"].notna().all()
    assert out_mhc["mhcflurry_presentation_best_allele"].iloc[3] is None
    assert out_mhc["mhcflurry_presentation_best_allele"].iloc[4] is None

    # Class1Presentation haplotype mode: multi-allele joint score (allele="")
    # must NEVER leak onto unconfigured or blank rows.
    out_pres = annotate_table(
        table,
        [
            AnnotationSpec(pres_hap, "pres", field="presentation"),
            AnnotationSpec(pres_hap, "proc", field="processing"),
            AnnotationSpec(pres_hap, "tap", field="tap_transport"),
        ],
        allele_column="hla",
    )
    assert out_pres["pres"].iloc[:3].notna().all()
    # Row 2 (A, C) intersects to (A,) -> matches row 0 (A).
    assert out_pres["pres"].iloc[2] == pytest.approx(out_pres["pres"].iloc[0])
    # Rows 3 (unconfigured C) and 4 (blank) must get NaN for presentation.
    assert math.isnan(out_pres["pres"].iloc[3])
    assert math.isnan(out_pres["pres"].iloc[4])
    # Allele-independent components remain available on all rows.
    assert out_pres["proc"].notna().all()
    assert out_pres["tap"].notna().all()


def test_annotate_table_normalizes_noncanonical_prediction_alleles_and_supports_alt_tpm_column():
    class _NonCanonicalAllelePredictor:
        def kind_support(self):
            return {Kind.pMHC_affinity: {"mhc_dependence": "single_allele", "mhc_class": "I"}}

        def predict(self, peptides):
            return [
                PeptideResult(preds=(
                    Prediction(
                        kind=Kind.pMHC_affinity,
                        peptide=p,
                        allele="HLA-A02:01",  # missing '*'
                        value=42.0,
                        score=0.9,
                        predictor_name="noncanon",
                    ),
                ))
                for p in peptides
            ]

    df = pd.DataFrame({
        "peptide": [PRAME, PRAME],
        "hla": ["A0201", "HLA-A*02:01"],
        "rna_tpm": [0.0, 64.0],
    })
    out = annotate_table(df, [_NonCanonicalAllelePredictor()], allele_column="hla")
    assert out["noncanonicalallelepredictor_affinity"].tolist() == [42.0, 42.0]
    assert out["noncanonicalallelepredictor_affinity_best_allele"].tolist() == [A, A]

    # Explicit alt_tpm_column works on both annotate_table() and Panel.annotate().
    pres = Class1Presentation(
        [A],
        presentation_allele_mode="haplotype",
        predictor=_make_fake_predictor(None, None, [A]),
        netmhcpan_predictor=RankPanel(),
        deeptap_predictor=TapScores(),
    )
    out_table = annotate_table(
        df,
        [AnnotationSpec(pres, "combined", field="presentation")],
        allele_column="hla",
        alt_tpm_column="rna_tpm",
    )
    out_panel = Panel([("combined", pres)]).annotate(
        df, allele_column="hla", alt_tpm_column="rna_tpm")
    assert out_table["combined"].iloc[0] < out_table["combined"].iloc[1]
    assert out_panel["combined_presentation"].tolist() == pytest.approx(
        out_table["combined"].tolist())


# --- #895 & #905: Class1Presentation, Class1Processing, Precursor flanks ----


def test_class1_presentation_normalizes_lowercase_and_whitespace_flanks():
    predictor = Class1Presentation(
        [A, B],
        presentation_allele_mode="haplotype",
        predictor=_make_fake_predictor(None, None, [A, B]),
        netmhcpan_predictor=RankPanel(),
        deeptap_predictor=TapScores(),
    )
    rows = predictor.predict(
        [PRAME.lower(), PRAME],
        n_flanks=["lqcl", "   "],
        c_flanks=[" l ", "   "],
    )
    assert len(rows) == 2
    assert rows[0].tap_transport is not None
    assert rows[0].tap_transport.score == pytest.approx(0.6753)
    assert rows[0].tap_transport.n_flank == "LQCL"
    assert rows[1].tap_transport is None
    tap_missing = rows[1].filter(kind=Kind.tap_transport)
    assert len(tap_missing) == 1
    assert tap_missing[0].score is None
    assert tap_missing[0].measurement_context.status == "missing"


def test_class1_presentation_for_genotype_restricts_netmhcpan_and_deduplicates_inputs():
    class _TrackingNetMHCpan:
        def __init__(self, alleles):
            self.alleles = list(alleles)
            self._allele_cli_names = {a: a.replace("*", "") for a in alleles}
            self.calls = []

        def predict(self, peptides):
            self.calls.append((list(self.alleles), list(peptides)))
            return [
                PeptideResult(preds=tuple(
                    Prediction(
                        kind=kind,
                        score=0.2,
                        percentile_rank=0.5 if allele == A else 2.0,
                        peptide=pep,
                        allele=allele,
                    )
                    for allele in self.alleles
                    for kind in (Kind.pMHC_affinity, Kind.pMHC_presentation)
                ))
                for pep in peptides
            ]

    net = _TrackingNetMHCpan([A, B])
    fake_mf = _make_fake_predictor(None, None, [A, B])
    predictor = Class1Presentation(
        [A, B],
        presentation_allele_mode="haplotype",
        predictor=fake_mf,
        netmhcpan_predictor=net,
        deeptap_predictor=TapScores(),
    )
    view = predictor.for_genotype([A])
    assert view.netmhcpan_predictor.alleles == [A]
    assert view.netmhcpan_predictor._allele_cli_names == {A: A.replace("*", "")}
    # Parent predictor remains unchanged.
    assert net.alleles == [A, B]

    # Repeated (peptide, n_flank, c_flank) with different alt_tpm runs sub-models once.
    rows = view.predict(
        [PRAME, PRAME],
        n_flanks=["LQCL", "LQCL"],
        c_flanks=["L", "L"],
        alt_tpm=[0, 100],
    )
    assert rows[0].presentation.score < rows[1].presentation.score
    assert len(fake_mf.predict_calls) == 1
    assert fake_mf.predict_calls[0]["peptides"] == [PRAME]
    assert view.netmhcpan_predictor.calls == [([A], [PRAME])]


def test_class1_processing_emits_missing_composite_placeholder_when_all_weighted_components_none():
    class _NoneCleavage(Pepsickle):
        def cleavage_batch(self, sequences):
            return {seq: [0.3] * (len(seq) - 1) + [0.0] for seq in sequences}, {}

    cleavage = _NoneCleavage(scoring="cterm")
    proc = Class1ProcessingPredictor(
        weights={"pepsickle": 1.0},
        pepsickle_predictor=cleavage,
    )
    (direct_row,) = proc.predict(["SIINFEKL"])
    comp = direct_row.filter(predictor_name="class1_processing")
    assert len(comp) == 1
    assert comp[0].score is None
    assert comp[0].measurement_context.status == "missing"
    assert direct_row.processing is None

    # Inside a Panel, the peptide row is retained in predict_dataframe().
    panel = Panel([("pep", cleavage), ("proc", Class1ProcessingPredictor(weights={"pepsickle": 1.0}))])
    df = panel.predict_dataframe(["SIINFEKL"])
    assert "class1_processing" in set(df["predictor_name"])
    assert len(df[df["predictor_name"] == "class1_processing"]) == 1


def test_class1_processing_inspects_custom_component_overhangs_max_length_and_calibration(tmp_path):
    assert Class1ProcessingPredictor.uses_flanking_sequences is True

    # Rejects uncalibrated DeepTAP aggregation/overhang combination up front.
    with pytest.raises(ValueError, match="No bundled human-proteome calibration"):
        Class1ProcessingPredictor(deeptap_aggregation="mean")

    # Calibrated combination (mean over (3, 4)) succeeds.
    cal_mean = Class1ProcessingPredictor(
        deeptap_aggregation="mean",
        precursor_overhangs=(3, 4),
    )
    assert cal_mean.protein_input_flank_lengths() == (15, 15)

    # Custom component overhangs are inspected by protein_input_flank_lengths().
    class _CustomTap:
        precursor_overhangs = (0, 1, 2, 3, 4, 6)
        aggregation = "max"
        max_peptide_length = 12

        def kind_support(self):
            return {Kind.tap_transport: {"mhc_dependence": "none", "mhc_class": "I"}}

        def predict(self, peptides, n_flanks=None, c_flanks=None):
            return [
                PeptideResult(preds=(Prediction(
                    kind=Kind.tap_transport, score=0.5, peptide=p,
                    n_flank=n_flanks[i] if n_flanks else "",
                    c_flank=c_flanks[i] if c_flanks else "",
                    predictor_name="deeptap_cla",
                ),))
                for i, p in enumerate(peptides)
            ]

    class _CustomEramer:
        precursor_overhangs = (3, 4, 7)

        def kind_support(self):
            return {Kind.erap_trimming: {"mhc_dependence": "none", "mhc_class": "I"}}

    mf_no_flanks = MHCflurry_Processing(
        predictor=_StubFlurryProcModel(), use_flanks=False)
    proc_custom = Class1ProcessingPredictor(
        weights={"mhcflurry_processing": 1.0},
        mhcflurry_predictor=mf_no_flanks,
        deeptap_predictor=_CustomTap(),
        eramer_predictor=_CustomEramer(),
    )
    assert proc_custom.protein_input_flank_lengths() == (7, 0)

    # Custom DeepTAP with max_peptide_length=12 cannot extend a 12-mer, so
    # Class1ProcessingPredictor must pick deeptap_cla_k0 rather than deeptap_cla_max_k0_4.
    class _ShortMaxTap(_StubProcessing):
        precursor_overhangs = (0, 1, 2, 3, 4)
        aggregation = "max"
        max_peptide_length = 12

    tap_short = _ShortMaxTap(Kind.tap_transport, "deeptap_cla", lambda p, nf, cf: 0.5)
    proc_short = Class1ProcessingPredictor(
        weights={"deeptap": 1.0},
        deeptap_predictor=tap_short,
    )
    twelve_mer = "SIINFEKLAAAA"
    flanked = proc_short.predict([twelve_mer], n_flanks=["LQCL"])[0]
    unflanked = proc_short.predict([twelve_mer])[0]
    assert flanked.processing.score == pytest.approx(unflanked.processing.score)

    # Identical windows in predict_proteins deduplicate unbound component calls.
    counting_tap = _ShortMaxTap(Kind.tap_transport, "deeptap_cla", lambda p, nf, cf: 0.6)
    seen_batches = []
    orig_tap = counting_tap.predict

    def record_tap(peptides, **kwargs):
        seen_batches.append(list(peptides))
        return orig_tap(peptides, **kwargs)

    counting_tap.predict = record_tap
    proc_dedup = Class1ProcessingPredictor(
        weights={"deeptap": 1.0},
        deeptap_predictor=counting_tap,
    )
    by_prot = proc_dedup.predict_proteins(
        {"p1": "LQCLSIINFEKL", "p2": "LQCLSIINFEKL"},
        peptide_lengths=[8],
        flank_length=4,
    )
    assert len(by_prot["p1"]) == 5 and len(by_prot["p2"]) == 5
    # 10 total windows across identical proteins collapse to 5 unique (pep, nf, cf).
    assert len(seen_batches) == 1
    assert len(seen_batches[0]) == 5


def test_precursor_n_flank_validation_ignores_invalid_chars_outside_fitting_overhangs(
        tmp_path, monkeypatch):
    # DeepTAP: 16-mer with max_peptide_length=17 only uses overhang 0..1;
    # '*' at position -4 is outside the fitting overhang and must not raise.
    dt = DeepTAP(deeptap_home=_stub_home(tmp_path), precursor_overhangs=(0, 1, 2, 3, 4))
    seen_dt = []

    def fake_dt_batch(seqs):
        seen_dt.append(list(seqs))
        return {
            seq: (Prediction(kind=Kind.tap_transport, score=0.5, peptide=seq, predictor_name="deeptap_cla"),)
            for seq in seqs
        }

    monkeypatch.setattr(dt, "_run_deeptap_batch", fake_dt_batch)
    sixteen_mer = "SIINFEKLAAAAAAAA"
    out_dt = dt.predict([sixteen_mer], n_flanks=["*AAA"])
    assert out_dt[0].tap_transport.score == pytest.approx(0.5)
    assert seen_dt == [[sixteen_mer, "A" + sixteen_mer]]
    # Invalid character INSIDE the fitting 1-aa overhang still raises.
    with pytest.raises(UnsupportedResidueError):
        dt.predict([sixteen_mer], n_flanks=["AAA*"])

    # TAP_SMM: 15-mer with max_peptide_length=16 only uses overhang 0..1.
    smm = HumanTAPSMM(precursor_overhangs=(0, 1, 2, 3, 4))
    fifteen_mer = "SIINFEKLAAAAAAA"
    out_smm = smm.predict([fifteen_mer], n_flanks=["*AAA"])
    assert out_smm[0].tap_transport is not None
    with pytest.raises(UnsupportedResidueError):
        smm.predict([fifteen_mer], n_flanks=["AAA*"])

    # ERAMER: 15-mer with max precursor length 16 only uses overhang 1.
    pwm_file = tmp_path / "PWM.xlsx"
    pwm_file.write_bytes(b"stub")
    er = ERAMER(pwm_path=str(pwm_file), precursor_overhangs=(1, 2, 3, 4))
    monkeypatch.setattr(
        er, "_ensure_loaded",
        lambda: {length: {aa: [0.1] * length for aa in "ACDEFGHIKLMNPQRSTVWY"} for length in range(9, 17)})
    out_er = er.predict([fifteen_mer], n_flanks=["*AAA"])
    assert out_er[0].erap_trimming is not None
    with pytest.raises(UnsupportedResidueError):
        er.predict([fifteen_mer], n_flanks=["AAA*"])


def test_mhcflurry_processing_predict_proteins_deduplicates_identical_contexts_and_validates_version():
    stub = _StubFlurryProcModel(bonus_flank=0.1)
    with pytest.raises(ValueError, match="predictor_version"):
        MHCflurry_Processing(predictor=stub, predictor_version="   ")

    calls = []
    orig_predict = stub.predict

    def track_predict(**kwargs):
        calls.append(len(kwargs["peptides"]))
        return orig_predict(**kwargs)

    stub.predict = track_predict
    proc = MHCflurry_Processing(predictor=stub, use_flanks=True)
    assert MHCflurry_Processing.uses_flanking_sequences is True
    by_prot = proc.predict_proteins(
        {"a": "SGLEQLKSIINFEKL", "b": "SGLEQLKSIINFEKL"},
        peptide_lengths=[8],
        flank_length=4,
    )
    assert len(by_prot["a"]) == 8 and len(by_prot["b"]) == 8
    # 16 total windows across identical proteins collapse to 8 unique contexts.
    assert calls == [8]


def test_annotate_table_tesla_autodetects_peptide_tpm_and_tpm_not_protein_abundance():
    class _FixedAffinity:
        def __init__(self, mut_val=10.0, ref_val=500.0):
            self.mut_val = mut_val
            self.ref_val = ref_val

        def kind_support(self):
            return {Kind.pMHC_affinity: {"mhc_dependence": "single_allele", "mhc_class": "I"}}

        def predict(self, peptides):
            return [
                PeptideResult(preds=(
                    Prediction(
                        kind=Kind.pMHC_affinity,
                        peptide=p,
                        allele=A,
                        value=self.mut_val if p == PRAME else self.ref_val,
                        score=0.9,
                        predictor_name="fixed_aff",
                    ),
                ))
                for p in peptides
            ]

    class _FixedStability:
        def kind_support(self):
            return {Kind.pMHC_stability: {"mhc_dependence": "single_allele", "mhc_class": "I"}}

        def predict(self, peptides):
            return [
                PeptideResult(preds=(
                    Prediction(
                        kind=Kind.pMHC_stability,
                        peptide=p,
                        allele=A,
                        value=5.0,
                        score=5.0,
                        predictor_name="fixed_stab",
                    ),
                ))
                for p in peptides
            ]

    tesla = TESLAClassifier(
        affinity_predictor=_FixedAffinity(),
        stability_predictor=_FixedStability(),
    )
    panel = Panel([("tesla", tesla)])

    # Canonical peptide_tpm takes precedence over bulk tpm when both are present.
    df_both = pd.DataFrame({
        "peptide": [PRAME, PRAME],
        "reference_peptide": ["SLLQHLIGA", "SLLQHLIGA"],
        "allele": [A, A],
        "peptide_tpm": [50.0, 5.0],
        "tpm": [1.0, 100.0],
    })
    out_both = panel.annotate(df_both, allele_column="allele")
    assert out_both["tesla"].tolist() == [1.0, 0.0]

    # Plain tpm is auto-detected when neither abundance nor peptide_tpm is present.
    df_tpm = pd.DataFrame({
        "peptide": [PRAME, PRAME],
        "reference_peptide": ["SLLQHLIGA", "SLLQHLIGA"],
        "allele": [A, A],
        "tpm": [50.0, 5.0],
    })
    out_tpm = annotate_table(
        df_tpm, [AnnotationSpec(tesla, "tesla", field="immunogenicity")], allele_column="allele"
    )
    assert out_tpm["tesla"].tolist() == [1.0, 0.0]

    # Steady-state MS proteomics protein_abundance is never conflated with mRNA TPM.
    df_ms = pd.DataFrame({
        "peptide": [PRAME],
        "reference_peptide": ["SLLQHLIGA"],
        "allele": [A],
        "protein_abundance": [500.0],
    })
    with pytest.raises(ValueError, match="abundances"):
        annotate_table(
            df_ms, [AnnotationSpec(tesla, "tesla", field="immunogenicity")], allele_column="allele"
        )
