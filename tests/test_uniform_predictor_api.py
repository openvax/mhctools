"""Tests for unified pMHC predictor APIs, CleavagePeptidePredictor, and PredictorPanel."""

import math

import pytest

from mhctools import (
    BondAssayDomain,
    BondCleavageObservation,
    Calis,
    CavacoHalfLife,
    CleavagePeptidePredictor,
    DPP4qPISA,
    IEDBForeignness,
    ITCellCleavage,
    Kind,
    NeoAgGBM,
    NeoantigenFitness,
    PeptideResult,
    PhageScout,
    Prediction,
    PredictorPanel,
    ProteasomePredictor,
    RandomBindingPredictor,
    SCORING_MODES,
    TESLAClassifier,
    aggregate_bond_cleavage,
    fit_bond_cleavage_calibration,
    luksza_amplitude,
    merge_peptide_results,
    score_internal_survival,
    score_nterm_cterm_product_anti_max_internal,
)
from mhctools.peptidases import get_cleavage_model
from mhctools.pred import COLUMNS


class _MultiAlleleStubPredictor:
    """Minimal multi-allele predictor emitting PeptideResult per input peptide."""

    def __init__(self, table, kind, mhc_class="I"):
        # table: dict[(peptide, allele), float]
        self._table = dict(table)
        self._kind = kind
        self._mhc_class = mhc_class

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
        out = []
        for pep in peptides:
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


class _StubProteasome(ProteasomePredictor):
    """Deterministic per-position cleavage probability predictor for formula checks."""

    def __init__(self, probs_by_char, scoring=None):
        super().__init__(scoring=scoring)
        self._probs_by_char = dict(probs_by_char)

    def cleavage_probs(self, sequence):
        return [self._probs_by_char.get(ch, 0.1) for ch in sequence]


class _FixedTCRStub:
    """Mimics MixTCRpred's fixed-pMHC predict(tcrs) signature."""

    def kind_support(self):
        return {
            Kind.pMHC_TCR_binding: {
                "mhc_dependence": "single_allele",
                "mhc_class": "I",
            },
        }

    def predict(self, tcrs):
        return []


def _make_itcell_calibration(cleavage_model):
    """Fit a real BondCleavageCalibration on ITCellCleavage native scores."""
    domain = BondAssayDomain(
        endpoint="site_cleavage",
        enzyme="CTSS",
        species="Homo sapiens",
        enzyme_state="active",
        enzyme_concentration_um=0.5,
        matrix="defined_buffer",
        ph=6.0,
        temperature_c=37.0,
        exposure_minutes=30.0,
        chemistry="linear_L_free",
        detection_limit_fraction=0.05,
        assay="purified_ctss_lcms_test",
    )
    train_seqs = [
        ("fam_a", "AAASIINFEKLGGG"),
        ("fam_b", "VVVGILGFVFTLKK"),
        ("fam_c", "LLLNLVPMVATVRR"),
    ]
    observations = []
    idx = 0
    for family, seq in train_seqs:
        res = cleavage_model.predict(seq)
        for site in res.sites:
            idx += 1
            # Monotonic synthetic fraction tied to native score for calibration
            frac = 1.0 / (1.0 + math.exp(-0.5 * site.score))
            is_cut = frac >= 0.5
            obs_frac = max(frac, 0.05) if is_cut else min(frac, 0.04)
            observations.append(BondCleavageObservation(
                observation_id=f"obs_{idx}",
                source="https://example.org/ctss-assay",
                study="study_2025",
                substrate_family=family,
                sequence=seq,
                bond=site.bond,
                observed_fraction=obs_frac,
                is_cleaved=is_cut,
                predictor_score=float(site.score),
                domain=domain,
            ))
    return fit_bond_cleavage_calibration(
        observations, model_name=cleavage_model.model.name), domain


# ---------------------------------------------------------------------------
# TESLAClassifier & NeoantigenFitness unified pMHC API + multi-allele pairing
# ---------------------------------------------------------------------------


def test_tesla_uniform_api_and_per_allele_pairing_prevents_cross_allele_leakage():
    # Regression test: HLA-A*02:01 has strong affinity + low agretopicity but FAILS
    # stability (0.5 h <= 1.4 h); HLA-B*07:02 has strong stability (5.0 h) but FAILS
    # affinity (250 nM >= 34 nM). Cross-pairing A*02:01 affinity with B*07:02 stability
    # would falsely call the peptide immunogenic. Per-allele pairing must call BOTH False.
    aff = _MultiAlleleStubPredictor(
        {
            ("ATRYNYTSEK", "HLA-A*02:01"): 10.0,
            ("ATRYNYTSEV", "HLA-A*02:01"): 500.0,
            ("ATRYNYTSEK", "HLA-B*07:02"): 250.0,
            ("ATRYNYTSEV", "HLA-B*07:02"): 300.0,
        },
        Kind.pMHC_affinity,
    )
    stab = _MultiAlleleStubPredictor(
        {
            ("ATRYNYTSEK", "HLA-A*02:01"): 0.5,
            ("ATRYNYTSEK", "HLA-B*07:02"): 5.0,
        },
        Kind.pMHC_stability,
    )
    tesla = TESLAClassifier(affinity_predictor=aff, stability_predictor=stab)
    assert tesla.kind_support() == {
        Kind.immunogenicity: {"mhc_dependence": "single_allele", "mhc_class": "I"},
    }
    assert tesla.supported_kinds == (Kind.immunogenicity,)

    results = tesla.predict(
        ["ATRYNYTSEK"],
        reference_peptides=["ATRYNYTSEV"],
        abundances=[50.0],
    )
    assert len(results) == 1
    by_allele = {p.allele: p for p in results[0].preds}
    assert set(by_allele) == {"HLA-A*02:01", "HLA-B*07:02"}
    assert by_allele["HLA-A*02:01"].score == 0.0
    assert by_allele["HLA-B*07:02"].score == 0.0

    # Now make HLA-A*02:01 pass stability too -> only HLA-A*02:01 is immunogenic!
    stab_ok = _MultiAlleleStubPredictor(
        {
            ("ATRYNYTSEK", "HLA-A*02:01"): 3.0,
            ("ATRYNYTSEK", "HLA-B*07:02"): 5.0,
        },
        Kind.pMHC_stability,
    )
    tesla_ok = TESLAClassifier(affinity_predictor=aff, stability_predictor=stab_ok)
    results_ok = tesla_ok.predict(
        [("ATRYNYTSEK", "ATRYNYTSEV", 50.0)],
    )
    by_allele_ok = {p.allele: p for p in results_ok[0].preds}
    assert by_allele_ok["HLA-A*02:01"].score == 1.0
    assert by_allele_ok["HLA-B*07:02"].score == 0.0

    # predict_dataframe forwards reference_peptides and abundances cleanly
    df = tesla_ok.predict_dataframe(
        ["ATRYNYTSEK"],
        sample_name="pat1",
        reference_peptides=["ATRYNYTSEV"],
        abundances=[50.0],
    )
    assert list(df.columns) == list(COLUMNS)
    assert len(df) == 2
    assert set(df["allele"]) == {"HLA-A*02:01", "HLA-B*07:02"}
    assert df.loc[df["allele"] == "HLA-A*02:01", "score"].item() == 1.0
    assert df.loc[df["allele"] == "HLA-B*07:02", "score"].item() == 0.0

    # Disjoint alleles fail loudly rather than mixing across alleles
    stab_disjoint = _MultiAlleleStubPredictor(
        {("ATRYNYTSEK", "HLA-C*07:01"): 5.0}, Kind.pMHC_stability)
    tesla_bad = TESLAClassifier(affinity_predictor=aff, stability_predictor=stab_disjoint)
    with pytest.raises(ValueError, match="No shared alleles"):
        tesla_bad.predict(
            ["ATRYNYTSEK"], reference_peptides=["ATRYNYTSEV"], abundances=[50.0])


def test_neoantigen_fitness_uniform_api_and_per_allele_pairing():
    # HLA-A*02:01: mut=10, wt=20 -> ratio=2.0
    # HLA-B*07:02: mut=50, wt=2500 -> ratio=50.0 (much higher amplitude!)
    # Cross-pairing min(mut)=10 with min(wt)=20 would lose B*07:02's true amplitude
    # and mix alleles. Per-allele pairing emits both alleles accurately.
    aff = _MultiAlleleStubPredictor(
        {
            ("IVLQLSFCK", "HLA-A*02:01"): 10.0,
            ("IVLQLSYCK", "HLA-A*02:01"): 20.0,
            ("IVLQLSFCK", "HLA-B*07:02"): 50.0,
            ("IVLQLSYCK", "HLA-B*07:02"): 2500.0,
        },
        Kind.pMHC_affinity,
    )
    for_pred = IEDBForeignness(reference_peptides=["IVLQLSFCK"])
    fitness = NeoantigenFitness(affinity_predictor=aff, foreignness_predictor=for_pred)

    assert fitness.kind_support() == {
        Kind.immunogenicity: {"mhc_dependence": "single_allele", "mhc_class": "I"},
    }
    assert fitness.supported_kinds == (Kind.immunogenicity,)

    results = fitness.predict(["IVLQLSFCK"], reference_peptides=["IVLQLSYCK"])
    assert len(results) == 1
    by_allele = {p.allele: p for p in results[0].preds}
    assert set(by_allele) == {"HLA-A*02:01", "HLA-B*07:02"}

    r_val = for_pred.score_peptide("IVLQLSFCK")
    exp_a02 = luksza_amplitude(20.0, 10.0) * r_val
    exp_b07 = luksza_amplitude(2500.0, 50.0) * r_val
    assert by_allele["HLA-A*02:01"].score == pytest.approx(exp_a02)
    assert by_allele["HLA-B*07:02"].score == pytest.approx(exp_b07)
    # Best immunogenicity selects HLA-B*07:02 (higher recognition potential)
    assert results[0].immunogenicity.allele == "HLA-B*07:02"

    # score_pairs returns the best per-allele NeoantigenFitnessResult (B*07:02)
    pair_res = fitness.score_pairs(["IVLQLSFCK"], ["IVLQLSYCK"])
    assert len(pair_res) == 1
    assert pair_res[0].recognition_potential == pytest.approx(exp_b07)
    assert pair_res[0].amplitude == pytest.approx(luksza_amplitude(2500.0, 50.0))

    # predict_dataframe + tuple input work cleanly
    df = fitness.predict_dataframe(
        [("IVLQLSFCK", "IVLQLSYCK")], sample_name="tumor1")
    assert list(df.columns) == list(COLUMNS)
    assert len(df) == 2
    assert set(df["allele"]) == {"HLA-A*02:01", "HLA-B*07:02"}


# ---------------------------------------------------------------------------
# New ProcessingPredictor probability scoring modes
# ---------------------------------------------------------------------------


def test_processing_scoring_modes_product_and_internal_survival():
    assert "nterm_cterm_product_max_internal" in SCORING_MODES
    assert "internal_survival" in SCORING_MODES

    assert score_nterm_cterm_product_anti_max_internal(
        0.8, 0.5, [0.1, 0.25]) == pytest.approx(0.5 * 0.8 * (1.0 - 0.25))
    assert score_nterm_cterm_product_anti_max_internal(
        0.8, None, [0.1, 0.25]) == pytest.approx(0.8 * (1.0 - 0.25))
    assert score_internal_survival(0.8, 0.5, [0.1, 0.25]) == pytest.approx(0.75)

    proc = _StubProteasome(
        {"N": 0.6, "C": 0.9, "X": 0.2, "A": 0.1},
        scoring="nterm_cterm_product_max_internal",
    )
    res_flanked = proc.predict(["AAXAAXC"], n_flanks=["AN"], c_flanks=["AA"])
    # n_term = prob after 'N' = 0.6; c_term = prob after 'C' = 0.9; max internal = 0.2
    assert res_flanked[0].cleavage.score == pytest.approx(0.6 * 0.9 * (1.0 - 0.2))

    res_unflanked = proc.predict(["AAXAAXC"])
    assert res_unflanked[0].cleavage.score == pytest.approx(0.9 * (1.0 - 0.2))


# ---------------------------------------------------------------------------
# CleavagePeptidePredictor & aggregate_bond_cleavage
# ---------------------------------------------------------------------------


def test_cleavage_peptide_predictor_native_modes_and_guardrails():
    itcell = ITCellCleavage("S")

    # Uncalibrated log2 enrichment must reject probability formulas like 1 - max(internal)
    with pytest.raises(ValueError, match="calibrated"):
        CleavagePeptidePredictor(itcell, scoring="cterm_max_internal")
    with pytest.raises(ValueError, match="calibrated"):
        CleavagePeptidePredictor(itcell, scoring="nterm_cterm_product_max_internal")
    with pytest.raises(ValueError, match="calibrated"):
        CleavagePeptidePredictor(itcell, scoring="internal_survival")

    # Motif rules are qualitative and rejected outright
    dpp4_motif = get_cleavage_model("dpp4-p1-pro-ala")
    with pytest.raises(ValueError, match="quantitative_model"):
        CleavagePeptidePredictor(dpp4_motif, scoring="cterm")

    # Native contrast: score(C-term) - max(score(internal))
    adapter = CleavagePeptidePredictor(itcell, scoring="cterm_minus_max_internal")
    assert adapter.kind_support() == {
        Kind.endolysosomal_cleavage: {"mhc_dependence": "none", "mhc_class": "none"},
    }

    peptide = "SIINFEKL"
    nf, cf = "AAA", "GGG"
    raw = itcell.predict(nf + peptide + cf)
    by_bond = {s.bond: s.score for s in raw.sites}
    expected_c = by_bond[len(nf) + len(peptide)]
    expected_n = by_bond[len(nf)]
    expected_max_int = max(by_bond[b] for b in range(len(nf) + 1, len(nf) + len(peptide)))

    res = adapter.predict([peptide], n_flanks=[nf], c_flanks=[cf])
    assert len(res) == 1
    assert res[0].endolysosomal_cleavage.score == pytest.approx(expected_c - expected_max_int)
    assert res[0].endolysosomal_cleavage.n_flank == nf
    assert res[0].endolysosomal_cleavage.c_flank == cf

    # N-term + C-term contrast
    pred_nc = aggregate_bond_cleavage(
        raw,
        peptide_start=len(nf),
        peptide_length=len(peptide),
        scoring="nterm_cterm_minus_max_internal",
    )
    assert pred_nc.score == pytest.approx(0.5 * (expected_n + expected_c) - expected_max_int)

    # Without C-flank, cterm_minus_max_internal abstains honestly (never fabricates 0.0)
    res_no_c = adapter.predict([peptide])
    assert res_no_c[0].preds[0].score is None
    assert res_no_c[0].preds[0].measurement_context.status == "unsupported"

    # max_internal works without flanks (extracellular/internal degradation use case)
    ps_adapter = CleavagePeptidePredictor(PhageScout(), scoring="max_internal")
    assert ps_adapter.kind_support() == {
        Kind.antigen_processing: {"mhc_dependence": "none", "mhc_class": "none"},
    }
    ps_res = ps_adapter.predict([peptide])
    ps_raw = PhageScout().predict(peptide)
    assert ps_res[0].processing.score == pytest.approx(max(s.score for s in ps_raw.sites))

    # Sparse model (DPP4qPISA only scores bond 2): C-term bond 8 is unassessed -> abstains
    dpp4_adapter = CleavagePeptidePredictor(DPP4qPISA(), scoring="cterm")
    dpp4_res = dpp4_adapter.predict([peptide], n_flanks=["AA"], c_flanks=["GG"])
    assert dpp4_res[0].preds[0].score is None
    assert dpp4_res[0].preds[0].measurement_context.status == "unsupported"


def test_cleavage_peptide_predictor_calibrated_probabilities_and_protein_scan():
    itcell = ITCellCleavage("S")
    calibration, domain = _make_itcell_calibration(itcell)

    peptide = "SIINFEKL"
    nf, cf = "AAA", "GGG"
    full_seq = nf + peptide + cf
    raw = itcell.predict(full_seq)
    cal_by_bond = {
        row["bond"]: row["cleaved_fraction"]
        for row in calibration.predict_cleavage_result(raw, domain=domain)
        if row["status"] == "calibrated_assay_estimate"
    }
    p_n = cal_by_bond[len(nf)]
    p_c = cal_by_bond[len(nf) + len(peptide)]
    p_int = [cal_by_bond[b] for b in range(len(nf) + 1, len(nf) + len(peptide))]

    # Default calibrated mode: p(C) * (1 - max(internal))
    cal_c = CleavagePeptidePredictor(
        itcell,
        calibration=calibration,
        domain=domain,
    )
    res_c = cal_c.predict([peptide], n_flanks=[nf], c_flanks=[cf])
    assert res_c[0].endolysosomal_cleavage.score == pytest.approx(p_c * (1.0 - max(p_int)))

    # Joint N + C + internal survival product: p(N) * p(C) * (1 - max(internal))
    cal_nc = CleavagePeptidePredictor(
        itcell,
        scoring="nterm_cterm_product_max_internal",
        calibration=calibration,
        domain=domain,
    )
    res_nc = cal_nc.predict([peptide], n_flanks=[nf], c_flanks=[cf])
    assert res_nc[0].endolysosomal_cleavage.score == pytest.approx(
        p_n * p_c * (1.0 - max(p_int)))

    # Pure internal survival: 1 - max(internal)
    cal_surv = CleavagePeptidePredictor(
        itcell,
        scoring="internal_survival",
        calibration=calibration,
        domain=domain,
    )
    res_surv = cal_surv.predict([peptide], n_flanks=[nf], c_flanks=[cf])
    assert res_surv[0].endolysosomal_cleavage.score == pytest.approx(1.0 - max(p_int))

    # Mismatched domain abstains cleanly with status="out_of_domain"
    wrong_domain = BondAssayDomain(
        endpoint="site_cleavage",
        enzyme="CTSS",
        species="Homo sapiens",
        enzyme_state="active",
        enzyme_concentration_um=0.5,
        matrix="serum",
        ph=7.4,
        temperature_c=37.0,
        exposure_minutes=30.0,
        chemistry="linear_L_free",
        detection_limit_fraction=0.05,
        assay="other_assay",
    )
    cal_ood = CleavagePeptidePredictor(
        itcell, calibration=calibration, domain=wrong_domain)
    res_ood = cal_ood.predict([peptide], n_flanks=[nf], c_flanks=[cf])
    assert res_ood[0].preds[0].score is None
    assert res_ood[0].preds[0].measurement_context.status == "out_of_domain"

    # Full-protein scanning evaluates each protein once and attaches source/offset
    prot_results = cal_c.predict_proteins(
        {"prot1": full_seq}, peptide_lengths=[8], flank_length=3)
    assert "prot1" in prot_results
    match = [r for r in prot_results["prot1"] if r.peptide == peptide and r.offset == 3]
    assert len(match) == 1
    assert match[0].endolysosomal_cleavage.score == pytest.approx(p_c * (1.0 - max(p_int)))
    assert match[0].endolysosomal_cleavage.source_sequence_name == "prot1"
    assert match[0].endolysosomal_cleavage.n_flank == "AAA"
    assert match[0].endolysosomal_cleavage.c_flank == "GGG"


# ---------------------------------------------------------------------------
# PredictorPanel & PeptideResult.merge
# ---------------------------------------------------------------------------


def test_predictor_panel_combines_heterogeneous_predictors_and_proteins():
    binding = RandomBindingPredictor(alleles=["HLA-A*02:01"])
    calis = Calis()
    cavaco = CavacoHalfLife()
    iedb = IEDBForeignness(reference_peptides=["GILGFVFTL", "SIINFEKL"])
    cat_s = CleavagePeptidePredictor(
        ITCellCleavage("S"), scoring="cterm_minus_max_internal")
    proteasome = _StubProteasome(
        {"L": 0.85, "A": 0.1, "G": 0.2}, scoring="cterm_max_internal")

    panel = PredictorPanel([binding, calis, cavaco, iedb, cat_s, proteasome])
    assert len(panel) == 6
    support = panel.kind_support()
    assert set(support) == {
        Kind.pMHC_affinity,
        Kind.immunogenicity,
        Kind.peptide_half_life,
        Kind.foreignness,
        Kind.endolysosomal_cleavage,
        Kind.proteasome_cleavage,
    }
    assert panel.predictors_for_kind(Kind.immunogenicity) == (calis,)
    assert panel.predictors_for_kind(Kind.endolysosomal_cleavage) == (cat_s,)

    # Iterator input works without exhaustion across members
    results = panel.predict(
        (p for p in ["SIINFEKL", "GILGFVFTL"]),
        n_flanks=["AAA", "GGG"],
        c_flanks=["TTT", "CCC"],
    )
    assert len(results) == 2
    r0 = results[0]
    assert r0.peptide == "SIINFEKL"
    assert r0.affinity is not None and r0.affinity.allele == "HLA-A*02:01"
    assert r0.immunogenicity is not None
    assert r0.peptide_half_life is not None
    assert r0.foreignness is not None
    assert r0.endolysosomal_cleavage is not None
    assert r0.cleavage is not None

    # predict_dataframe produces one tidy 17-column DataFrame
    df = panel.predict_dataframe(
        ["SIINFEKL"], n_flanks=["AAA"], c_flanks=["TTT"], sample_name="s1")
    assert list(df.columns) == list(COLUMNS)
    assert set(df["kind"]) == set(support)
    assert (df["sample_name"] == "s1").all()

    # predict_proteins works across BOTH protein-scanning AND peptide-only predictors
    by_protein = panel.predict_proteins(
        {"ova": "AAASIINFEKLGGG"}, peptide_lengths=[8], flank_length=3)
    assert "ova" in by_protein
    assert len(by_protein["ova"]) == 14 - 8 + 1
    win = [r for r in by_protein["ova"] if r.peptide == "SIINFEKL"][0]
    assert win.offset == 3
    assert win.source_sequence_name == "ova"
    assert win.affinity is not None
    assert win.immunogenicity is not None
    assert win.endolysosomal_cleavage is not None
    assert win.cleavage is not None
    assert win.peptide_half_life is not None
    assert win.foreignness is not None


def test_predictor_panel_forwards_extra_inputs_and_supports_nesting():
    aff = _MultiAlleleStubPredictor(
        {
            ("MVMAYDHYV", "HLA-A*02:01"): 15.0,
            ("MVMAYDRYV", "HLA-A*02:01"): 900.0,
        },
        Kind.pMHC_affinity,
    )
    stab = _MultiAlleleStubPredictor(
        {("MVMAYDHYV", "HLA-A*02:01"): 4.0}, Kind.pMHC_stability)
    iedb = IEDBForeignness(reference_peptides=["GILGFVFTL"])
    inner = PredictorPanel([Calis(), NeoAgGBM()])
    outer = PredictorPanel([
        aff,
        inner,
        NeoantigenFitness(affinity_predictor=aff, foreignness_predictor=iedb),
        TESLAClassifier(
            affinity_predictor=aff,
            stability_predictor=stab,
            foreignness_predictor=iedb,
        ),
    ])

    results = outer.predict(
        ["MVMAYDHYV"],
        reference_peptides=["MVMAYDRYV"],
        abundances=[60.0],
    )
    assert len(results) == 1
    imm_by_name = {
        p.predictor_name: p
        for p in results[0].filter(kind=Kind.immunogenicity)
    }
    assert set(imm_by_name) == {"calis", "neoag_gbm", "neoantigen_fitness", "tesla"}
    assert imm_by_name["tesla"].score == 1.0
    assert imm_by_name["tesla"].allele == "HLA-A*02:01"
    assert imm_by_name["neoantigen_fitness"].allele == "HLA-A*02:01"

    # Unknown extra keyword rejected early and loudly
    with pytest.raises(TypeError, match="not_a_real_kwarg"):
        outer.predict(
            ["MVMAYDHYV"],
            reference_peptides=["MVMAYDRYV"],
            abundances=[60.0],
            not_a_real_kwarg=123,
        )


def test_predictor_panel_validation_and_merge_helpers():
    with pytest.raises(ValueError, match="at least one predictor"):
        PredictorPanel([])

    # Unwrapped per-bond cleavage model gives an actionable error
    with pytest.raises(TypeError, match="CleavagePeptidePredictor"):
        PredictorPanel([PhageScout()])

    # Fixed-pMHC TCR-only predictor rejected clearly
    with pytest.raises(TypeError, match="fixed pMHC target"):
        PredictorPanel([_FixedTCRStub()])

    # PeptideResult.merge & merge_peptide_results guard against peptide mismatch
    r_a = PeptideResult(preds=(Prediction(kind=Kind.immunogenicity, score=0.5, peptide="SIINFEKL"),))
    r_b = PeptideResult(preds=(Prediction(kind=Kind.foreignness, score=0.2, peptide="SIINFEKL"),))
    r_other = PeptideResult(preds=(Prediction(kind=Kind.foreignness, score=0.2, peptide="GILGFVFTL"),))
    merged = PeptideResult.merge(r_a, r_b)
    assert len(merged.preds) == 2
    assert merged.immunogenicity.score == 0.5
    assert merged.foreignness.score == 0.2
    assert merge_peptide_results([[r_a], [r_b]]) == [merged]

    with pytest.raises(ValueError, match="Cannot merge"):
        PeptideResult.merge(r_a, r_other)
    with pytest.raises(ValueError, match="returned 2 result"):
        merge_peptide_results([[r_a], [r_b, r_b]])
