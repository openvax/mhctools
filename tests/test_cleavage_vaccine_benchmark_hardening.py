"""Regression tests for cleavage, vaccine, benchmark, and audit fixes (#890, #901, #907, #910)."""

from __future__ import annotations

import json
import random

import pytest

from mhctools import (
    BondAssayDomain,
    BondCleavageCalibration,
    CleavageTrack,
    DPP4,
    DegradationTarget,
    EnzymePredictions,
    EnzymePredictor,
    EpitopeWindow,
    ITCellCleavage,
    MHCWindow,
    PeptideInput,
    PepsickleCleavage,
    PhageScout,
    Prediction,
    RandomBindingPredictor,
    VaccineConstruct,
    annotate_target_cleavage,
    audit_cleavenet_overlap,
    cleavage_models,
    enzymes,
    format_vaccine_trajectory_report,
    motif_rule,
    predict_cleavage,
    predict_cleavage_batch,
    screen_external_class2_ic50_cohort,
    select_mhc_windows,
)
from mhctools.base_predictor import BasePredictor, PeptideContext
from mhctools.benchmark import (
    AssayMeasurement,
    ModelLineage,
    _LineageIndex,
    evaluate_benchmark,
    predict_cleavage_measurements,
    resolve_cleavage_peptide,
    sequence_substring_overlap,
)
from mhctools.cleavenet import CleaveNet, CleaveNetResult, CleaveNetScore, ENZYMES as CLEAVENET_ENZYMES
from mhctools.optional_backend import ArtifactIdentity, BackendInventory, BackendSpec
from mhctools.phagescout_preprocessing import PhageScoutParentContext, extract_phagescout_landscape_features
from mhctools.pred import Kind
from mhctools.unsupported_allele import UnsupportedAllele


# --- #890: cleavage_batch, vaccine reports, CleaveNet overlap, benchmark, IC50 ---


def test_cleavage_batch_preserves_attachments_and_validates_enzyme_states():
    # Conjugated peptides carrying attachments must not silently bypass abstention.
    conjugated = {
        "id": "conj-1",
        "scope": "construct",
        "sequence": "APACDEFG",
        "n_term": "free",
        "c_term": "free",
        "attachments": [["N-term", "KLH"]],
    }
    scenarios = [{"id": "s1", "context": "extracellular", "models": ["dpp4-p1-pro-ala"]}]
    with pytest.raises(ValueError, match="attachments"):
        predict_cleavage_batch([conjugated], scenarios, raise_on_error=True)

    # Non-activatable built-in model must reject explicit enzyme_states.
    plain = {
        "id": "p1",
        "scope": "construct",
        "sequence": "APACDEFG",
        "n_term": "free",
        "c_term": "free",
    }
    with pytest.raises(ValueError, match="activation-gated"):
        predict_cleavage_batch(
            [plain],
            [{
                "id": "s2",
                "context": "extracellular",
                "models": ["dpp4-p1-pro-ala"],
                "enzyme_states": {"DPP4": "inactive"},
            }],
            raise_on_error=True,
        )

    # Mixing an activation-gated built-in model with an imported reference panel
    # for the same enzyme (F2) must not crash on the reference panel.
    ref_panel = {
        "model": {
            "name": "custom-f2-panel",
            "version": "1",
            "enzyme": "F2",
            "uniprot": "P00734",
            "species": "Homo sapiens",
            "compartments": ["extracellular", "plasma"],
            "evidence": "substrate_reference",
            "references": ["https://example.org/f2"],
            "assay": "test panel",
            "limitations": "test only",
        },
        "cases": [
            {
                "sequence": "LTPRGVRL",
                "n_term": "free",
                "c_term": "free",
                "conditions": {"pH": "7.4"},
                "source": "https://example.org/f2",
                "source_measurement_id": "m-1",
                "interpretation": "test observation",
                "substrate_observation": "cleavage_reported",
                "bonds": [4],
            }
        ],
    }
    report = predict_cleavage_batch(
        [{
            "id": "f2-sub",
            "scope": "construct",
            "sequence": "LTPRGVRL",
            "n_term": "free",
            "c_term": "free",
        }],
        [{
            "id": "coag",
            "context": "extracellular",
            "models": ["thrombin-p2-pro", "custom-f2-panel"],
            "enzyme_states": {"F2": "active"},
        }],
        reference_panels=[ref_panel],
        raise_on_error=True,
    )
    assert all(row["status"] == "assessed" for row in report["assessments"])


def test_vaccine_report_preserves_track_start_conditional_note_and_allele_diversity():
    track = CleavageTrack.from_dict({
        "name": "synthetic",
        "context": "endosomal_apc",
        "evidence_type": "quantitative_model",
        "scores": [0.1, 0.2, 0.3],
        "start": 4,
        "conditional_on": "after initial N-terminal cut",
    })
    assert track.start == 4
    assert track.conditional_on == "after initial N-terminal cut"

    # Allele diversity must not drop allele B when A and B share the top span.
    construct = VaccineConstruct(
        identifier="v1",
        sequence="AAASIINFEKLGGG",
        delivery="synthetic_long_peptide",
        intended_epitopes=(EpitopeWindow("ep1", 4, 11),),
        mhc_windows=(
            MHCWindow("I", "HLA-A*02:01", 4, 11, 0.2, "mhcflurry"),
            MHCWindow("I", "HLA-B*07:02", 4, 11, 0.3, "mhcflurry"),  # same span as A*02:01
            MHCWindow("I", "HLA-B*07:02", 1, 9, 1.5, "mhcflurry"),   # distinct span for B*07:02
            MHCWindow("I", "HLA-A*02:01", 2, 10, 0.8, "mhcflurry"),
        ),
    )
    selected = select_mhc_windows(construct, "I", maximum=3)
    alleles_selected = {w.allele for w in selected}
    assert alleles_selected == {"HLA-A*02:01", "HLA-B*07:02"}


def test_vaccine_trajectory_report_is_invariant_to_sort_keys_roundtrip():
    from mhctools import simulate_vaccine_trajectory, vaccine_route_steps
    from .test_vaccine_trajectory import model as make_traj_model, no_cuts, set_rates

    step_rates = {step.name: 0.1 * (i + 1) for i, step in enumerate(vaccine_route_steps("slp", "I"))}
    traj_input = set_rates(make_traj_model("slp", "I"), **step_rates)
    result = simulate_vaccine_trajectory(traj_input, [0, 2, 6], no_cuts)
    direct_md = format_vaccine_trajectory_report(result)
    roundtripped = json.loads(json.dumps(result, sort_keys=True))
    sorted_md = format_vaccine_trajectory_report(roundtripped)
    assert sorted_md == direct_md


def test_benchmark_scores_dpp4_qpisa_on_substrate_depletion_and_caches_per_peptide(monkeypatch):
    from mhctools.dpp4 import DPP4qPISA

    calls = []
    orig = DPP4qPISA.predict

    def track(self, peptide):
        calls.append(peptide.sequence if isinstance(peptide, PeptideInput) else peptide)
        return orig(self, peptide)

    monkeypatch.setattr(DPP4qPISA, "predict", track)
    m1 = AssayMeasurement(
        measurement_id="dep-1",
        sequence="APACDEFG",
        chemistry="linear_L_free",
        endpoint="substrate_depletion",
        value=1.0,
        units="binary",
        species="Homo sapiens",
        matrix="buffer",
        assay="purified DPP4",
        study="test",
        source="https://example.org/dpp4",
        source_measurement_id="src-1",
        dataset="test-ds",
        enzyme="DPP4",
        bond=None,
    )
    m2 = AssayMeasurement(
        measurement_id="dep-2",
        sequence="APACDEFG",
        chemistry="linear_L_free",
        endpoint="substrate_depletion",
        value=1.0,
        units="binary",
        species="Homo sapiens",
        matrix="buffer",
        assay="purified DPP4",
        study="test",
        source="https://example.org/dpp4",
        source_measurement_id="src-2",
        dataset="test-ds",
        enzyme="DPP4",
        bond=2,
    )
    preds = predict_cleavage_measurements([m1, m2], ["dpp4-qpisa"])
    assert all(p.status == "scored" and p.value is not None for p in preds)
    assert preds[0].value == preds[1].value
    assert preds[0].endpoint == "substrate_depletion"
    # Same peptide across two measurements was scored only once.
    assert len(calls) == 1


def test_audit_cleavenet_overlap_catches_exact_matches_against_padded_training_sequences():
    records = audit_cleavenet_overlap(
        ["GGLVPRGS", "-GGLVPRGS-", "AAAAAAAA"],
        training_sequences=["-GGLVPRGS-"],
        test_sequences=["--GGGGGG--"],
    )
    assert records[0]["in_training_exact"] is True
    assert records[0]["has_overlap"] is True
    assert records[1]["in_training_exact"] is True
    assert records[2]["has_overlap"] is False


def test_screen_external_class2_ic50_cohort_guards_missing_dates_proteins_zero_survivors_and_preserves_donor():
    chains = {"HLA-DRA*01:01", "HLA-DRB1*04:01"}
    parent = {"P40692": "KEMIENCLDAKSTSIEVHFLHEESILERVQ"}
    base_rows = [
        dict(record_id="r1", study="s1", publication_year=2026, donor_id="d1",
             peptide="KEMIENCLDAKSTSI", allele="HLA-DRB1*04:01", protein="P40692",
             measurement="= 120 nM"),
        dict(record_id="r2", study="s1", publication_year=2026, donor_id="d2",
             peptide="KEMIENCLDAKSTSI", allele="HLA-DRB1*04:01", protein="P40692",
             measurement="= 180 nM"),
    ]

    # Replicate collapse retains donor_id across replicates.
    ok = screen_external_class2_ic50_cohort(
        base_rows, blocked_windows=set(), supported_chains=chains,
        cutoffs=(500,), parent_sequences=parent, study_cutoff_year=2025,
    )
    assert ok["independence_audit"]["independence_established"] is True
    assert ok["cutoffs_nM"]["500"]["records"][0]["donor_id"] == "d1+d2"

    # Missing publication date on one row fails post_cutoff_study.
    missing_date = [base_rows[0], {**base_rows[1], "publication_year": None}]
    res_date = screen_external_class2_ic50_cohort(
        missing_date, blocked_windows=set(), supported_chains=chains,
        cutoffs=(500,), parent_sequences=parent, study_cutoff_year=2025,
    )
    assert res_date["missing_year_count"] == 1
    assert res_date["independence_audit"]["post_cutoff_study"] is False
    assert res_date["independence_audit"]["independence_established"] is False

    # ISO reference_dates (including second element earlier than cutoff) are parsed.
    iso_early = [
        {**base_rows[0], "publication_year": None, "reference_dates": ["2026-01-10", "2023-05-01"]},
    ]
    res_iso = screen_external_class2_ic50_cohort(
        iso_early, blocked_windows=set(), supported_chains=chains,
        cutoffs=(500,), parent_sequences=parent, study_cutoff_year=2025,
    )
    assert res_iso["publication_years"] == [2023, 2026]
    assert res_iso["independence_audit"]["post_cutoff_study"] is False

    # Missing protein on one row fails parent_protein_window_disjoint.
    missing_prot = [base_rows[0], {**base_rows[1], "protein": ""}]
    res_prot = screen_external_class2_ic50_cohort(
        missing_prot, blocked_windows=set(), supported_chains=chains,
        cutoffs=(500,), parent_sequences=parent, study_cutoff_year=2025,
    )
    assert res_prot["missing_protein_count"] == 1
    assert res_prot["independence_audit"]["parent_protein_window_disjoint"] is False
    assert res_prot["independence_audit"]["independence_established"] is False

    # Zero pairs surviving cutoff filtering fails independence_established.
    all_ambiguous = [{**base_rows[0], "measurement": "> 200 nM"}]
    res_zero = screen_external_class2_ic50_cohort(
        all_ambiguous, blocked_windows=set(), supported_chains=chains,
        cutoffs=(500,), parent_sequences=parent, study_cutoff_year=2025,
    )
    assert res_zero["cutoffs_nM"]["500"]["records"] == []
    assert res_zero["independence_audit"]["independence_established"] is False


# --- #901: PeptidaseMotif regex, PhageScout bounds, BasePredictor, Random ---


def test_peptidase_motif_alternation_precedence_and_zero_slice_matching():
    rule = motif_rule(
        name="test-alt",
        enzyme="TEST",
        references="https://example.org/test",
        topology="internal",
        assay="test",
        limitations="test",
        left="PR|KR",
        right=".",
    )
    res1 = rule.predict("PRAAAAG")
    matched1 = [s.bond for s in res1.sites if s.match == 1]
    assert matched1 == [2]

    res2 = rule.predict("AAPKRAG")
    matched2 = [s.bond for s in res2.sites if s.match == 1]
    assert matched2 == [5]


def test_phagescout_preprocessing_rejects_out_of_range_pep_deseq2_bonds():
    ctx = PhageScoutParentContext(
        accession="P00000",
        parent_sequence="ACDEFGHIK",  # 8 internal bonds: 1..8
        min_parent_length=9,
    )
    with pytest.raises(ValueError, match="out of range"):
        extract_phagescout_landscape_features(ctx, enzyme="ELANE", pep_deseq2_scores={0: 1.0})
    with pytest.raises(ValueError, match="out of range"):
        extract_phagescout_landscape_features(ctx, enzyme="ELANE", pep_deseq2_scores={9: 1.0})


def test_base_predictor_protein_location_syncs_peptide_input_and_empty_valid_alleles_rejects(monkeypatch):
    pred = Prediction(
        kind=Kind.pMHC_affinity,
        peptide="SIINFEKL",
        allele="HLA-A*02:01",
        score=0.8,
        value=50.0,
        peptide_input=PeptideInput("SIINFEKL"),
    )
    ctx = PeptideContext(
        source_sequence_name="OVA",
        offset=7,
        peptide="SIINFEKL",
        n_flank="QLK",
        c_flank="TEW",
    )
    relocated = BasePredictor._with_protein_location(pred, ctx)
    assert relocated.offset == 7
    assert relocated.source_sequence_name == "OVA"
    assert relocated.peptide_input is not None
    assert relocated.peptide_input.source_start == 7
    assert relocated.peptide_input.source_sequence_name == "OVA"

    # Empty valid_alleles set must NOT bypass validation.
    with pytest.raises(UnsupportedAllele):
        BasePredictor._check_hla_alleles(["HLA-A*02:01"], valid_alleles=set())

    # RandomBindingPredictor never produces affinity == 0.0.
    monkeypatch.setattr(random, "random", lambda: 0.0)
    bp = RandomBindingPredictor(alleles=["HLA-A*02:01"]).predict_peptides(["SIINFEKL"])[0]
    assert bp.affinity > 0.0


# --- #910 & #907: Enzyme naming, chemistry map, serialization, perf, CLI ---


def test_canonical_hgnc_enzyme_naming_unifies_phagescout_and_itcell_without_duplicates():
    # PhageScout uses canonical HGNC symbols ELANE / CTSG.
    assert PhageScout("ELANE").model.enzyme == "ELANE"
    assert PhageScout("CTSG").model.enzyme == "CTSG"
    elane_models = {m.name for m in cleavage_models(enzyme="ELANE")}
    ctsg_models = {m.name for m in cleavage_models(enzyme="CTSG")}
    assert "phagescout-elane-pwm-relaxed-aligned" in elane_models
    assert "phagescout-ctsg-pwm-relaxed-aligned" in ctsg_models

    # ITCell uses canonical HGNC symbols CTSB / CTSS / CTSH.
    assert ITCellCleavage("B").model.enzyme == "CTSB"
    assert ITCellCleavage("S").model.enzyme == "CTSS"
    assert ITCellCleavage("H").model.enzyme == "CTSH"

    # Available enzyme list has canonical names with no legacy duplicates.
    available = set(EnzymePredictor.available())
    assert {"ELANE", "CTSG", "CTSB", "CTSS", "CTSH", "CTSL"} <= available
    assert "Neutrophil elastase" not in available
    assert "Cathepsin G" not in available
    assert "Cathepsin S" not in available

    # Legacy display aliases resolve cleanly everywhere.
    assert EnzymePredictor("Neutrophil elastase").enzyme == "ELANE"
    assert EnzymePredictor("Cathepsin G").enzyme == "CTSG"
    assert EnzymePredictor("Cathepsin S").enzyme == "CTSS"
    assert enzymes.CathepsinS.enzyme == "CTSS"
    assert enzymes["Neutrophil elastase"].enzyme == "ELANE"
    assert {r.model.enzyme for r in predict_cleavage("APACDEFGHIK", enzyme="Neutrophil elastase")} == {"ELANE"}

    # Inflammatory reference panel ELANE measurements now score PhageScout models!
    elane_meas = AssayMeasurement(
        measurement_id="elane-1",
        sequence="APACDEFGHIK",
        chemistry="linear_L_free",
        endpoint="site_cleavage",
        value=1.0,
        units="binary",
        species="Homo sapiens",
        matrix="buffer",
        assay="purified ELANE",
        study="test",
        source="https://example.org/elane",
        source_measurement_id="src-elane-1",
        dataset="test-ds",
        enzyme="ELANE",
        bond=5,
    )
    preds = predict_cleavage_measurements([elane_meas], ["phagescout-elane-pwm-relaxed-aligned"])
    assert preds[0].status == "scored"
    assert preds[0].value is not None


def test_unified_chemistry_vocabulary_and_cleavage_serialization_parity():
    # Both chemistry spellings are accepted in BondAssayDomain and benchmark.
    for chem, expected in (
        ("linear_L_amidated", ("free", "amidated")),
        ("linear_L_C_amidated", ("free", "amidated")),
        ("linear_L_acetylated", ("acetylated", "free")),
        ("linear_L_N_acetylated", ("acetylated", "free")),
        ("linear_L_acetylated_amidated", ("acetylated", "amidated")),
        ("linear_L_N_acetylated_C_amidated", ("acetylated", "amidated")),
    ):
        domain = BondAssayDomain(
            endpoint="site_cleavage",
            enzyme="CTSS",
            species="Homo sapiens",
            enzyme_state="active",
            enzyme_concentration_um=0.1,
            matrix="buffer",
            ph=6.5,
            temperature_c=37.0,
            exposure_minutes=60.0,
            chemistry=chem,
            detection_limit_fraction=0.05,
            assay="test",
        )
        assert domain.terminal_chemistry() == expected
        assert BondAssayDomain.from_dict(domain.to_dict()) == domain
        pep = resolve_cleavage_peptide("SIINFEKL", chem)
        assert pep is not None and (pep.n_term, pep.c_term) == expected

    # BondCleavageCalibration to_dict/from_dict and unsupported result parity.
    domain = BondAssayDomain(
        endpoint="site_cleavage", enzyme="CTSS", species="Homo sapiens",
        enzyme_state="active", enzyme_concentration_um=0.1, matrix="buffer",
        ph=6.5, temperature_c=37.0, exposure_minutes=60.0,
        chemistry="linear_L_free", detection_limit_fraction=0.05, assay="test",
    )
    cal = BondCleavageCalibration(
        model_name="itcell-cats-240", domain=domain,
        intercept=-1.0, slope=0.5, min_score=-5.0, max_score=5.0,
        min_length=5, max_length=20, n_observations=10, n_cuts=5,
        n_non_cuts=5, n_families=3, sources=("https://example.org/s",),
        studies=("s1",), held_out_brier_score=0.1, held_out_mae=0.2, held_out_ece=0.05,
    )
    assert BondCleavageCalibration.from_dict(cal.to_dict()) == cal
    unsup = ITCellCleavage("S").predict(PeptideInput("SIINFEKL", n_term="acetylated"))
    out = cal.predict_cleavage_result(unsup)
    assert len(out) == 1 and out[0]["status"] == "unassessed"
    assert {"domain", "above_detection_limit", "scope_note"} <= set(out[0])

    # CleavageResult.to_dataframe() retains chemistry, version, strictness, conditions.
    motif_res = predict_cleavage("APACDEFG", models="dpp4-p1-pro-ala")[0]
    df = motif_res.to_dataframe()
    assert {"n_term", "c_term", "modifications", "model_version", "motif_strictness", "conditions"} <= set(df.columns)
    assert df["n_term"].iloc[0] == "free"
    assert df["model_version"].iloc[0] == motif_res.model.version

    # annotate_target_cleavage retains rule & reason on motif rows.
    rows = annotate_target_cleavage(DegradationTarget("t", 2, 6), [motif_res])
    assert rows[0]["rule"] == motif_res.model.rule
    assert rows[0]["reason"] == motif_res.sites[0].reason

    # EnzymePredictions round-trips through to_evidence_dict / from_dict and retains ref conc.
    report = DPP4().predict("HAE" + "G" * 27)
    restored = EnzymePredictions.from_dict(report.to_evidence_dict())
    assert restored.enzyme == report.enzyme
    assert restored.cleavage_results == report.cleavage_results
    assert restored.assay_fractions == report.assay_fractions
    ep_df = report.to_dataframe()
    assert "reference_enzyme_concentration_um" in ep_df.columns

    # PepsickleCleavage exposes QuantitativeCleavageMixin.as_peptide_predictor().
    assert hasattr(PepsickleCleavage, "as_peptide_predictor")

    # CleaveNetResult.to_dataframe() produces canonical columns.
    spec = BackendSpec(
        name="cleavenet", endpoint="substrate_cleavage",
        developed_against="test", license="MIT", serialization="h5",
        entry_point="prediction_only", supported_platforms=("linux",),
        supported_interpreters=("3.12",),
    )
    inv = BackendInventory(
        spec=spec,
        artifacts=(ArtifactIdentity(
            name="w", role="weights", path="w", sha256="a" * 64,
            size=1, expected_sha256="a" * 64, status="verified", serialization="h5",
        ),),
        settings=(("architecture", "transformer"),),
    )
    cn_res = CleaveNetResult(
        peptide_input=PeptideInput("GGLVPRGS"),
        padded_sequence="-GGLVPRGS-",
        scores=tuple(CleaveNetScore(e, 0.5, 0.1) for e in CLEAVENET_ENZYMES),
        inventory=inv,
        cache_key="k",
        runtime=(("python", "3.12"),),
    )
    cn_df = cn_res.to_dataframe()
    assert len(cn_df) == len(CLEAVENET_ENZYMES)
    assert {"peptide", "padded_sequence", "enzyme", "z_score", "ensemble_sd"} <= set(cn_df.columns)


def test_cleavenet_and_cleavage_peptide_batch_deduplication_and_lineage_index_parity():
    # CleaveNet.predict deduplicates repeated padded sequences before _run_sidecar.
    cn = CleaveNet.__new__(CleaveNet)
    spec = BackendSpec(
        name="cleavenet", endpoint="substrate_cleavage",
        developed_against="test", license="MIT", serialization="h5",
        entry_point="prediction_only", supported_platforms=("linux",),
        supported_interpreters=("3.12",),
    )
    cn.artifact_inventory = BackendInventory(
        spec=spec,
        artifacts=(ArtifactIdentity(
            name="w", role="weights", path="w", sha256="a" * 64,
            size=1, expected_sha256="a" * 64, status="verified", serialization="h5",
        ),),
        settings=(),
    )
    sidecar_calls = []

    def fake_sidecar(seqs):
        sidecar_calls.append(list(seqs))
        return {
            "means": [[0.25] * len(CLEAVENET_ENZYMES) for _ in seqs],
            "ensemble_sd": [[0.05] * len(CLEAVENET_ENZYMES) for _ in seqs],
            "runtime": {"python": "3.12"},
        }

    cn._run_sidecar = fake_sidecar
    results = cn.predict(["GGLVPRGS", "GGLVPRGS", "AAAAAAAA"])
    assert len(results) == 3
    assert sidecar_calls == [["-GGLVPRGS-", "-AAAAAAAA-"]]

    # CleavagePeptidePredictor uses predict_many() when available.
    model = ITCellCleavage("S")
    batch_calls = []

    class _BatchWrapper:
        def __init__(self, inner):
            self._inner = inner
            self.model = inner.model

        def predict(self, peptide):
            pytest.fail("Expected predict_many() to be called instead of per-item predict()")

        def predict_many(self, peptides):
            batch_calls.append(list(peptides))
            return tuple(self._inner.predict(p) for p in peptides)

    from mhctools import CleavagePeptidePredictor

    cp = CleavagePeptidePredictor(_BatchWrapper(model), scoring="cterm_minus_max_internal")
    out = cp.predict(["SIINFEKL", "SIINFEKL"], n_flanks=["AAA", "AAA"], c_flanks=["TTT", "TTT"])
    assert len(out) == 2 and batch_calls == [["AAASIINFEKLTTT"]]

    # _LineageIndex matches sequence_substring_overlap on short, exact, and k-mer overlaps.
    refs = ("ABCDEF", "ABCDEFG", "SIINFEKLAA", "GILGFVFTLGG", "XYZW")
    lineage = ModelLineage("m", "complete", sequences=refs)
    idx = _LineageIndex(lineage)
    for query in ("ABCDEF", "XXABCDEFYY", "XXABCDEFGYY", "SIINFEKLBB", "QQSIINFEKLZZ", "BCDEFG", "ZZZZZZZZZZ", "XYZW"):
        assert idx.has_substring_overlap(query) == sequence_substring_overlap(query, refs)

    # evaluate_benchmark runs cleanly with indexed lineage.
    meas = AssayMeasurement(
        measurement_id="m1", sequence="XXABCDEFGYY", chemistry="linear_L_free",
        endpoint="site_cleavage", value=1.0, units="binary",
        species="Homo sapiens", matrix="buffer", assay="a", study="s",
        source="https://example.org/s", source_measurement_id="src-m1",
        dataset="test-ds", split="test", family="f1", enzyme="ELANE", bond=5,
    )
    rep = evaluate_benchmark([meas], [], [lineage], evaluation="external_validation")
    assert "sequence_substring" in rep["records"][0]["training_overlap"]


def test_cli_flag_and_help_parity():
    from mhctools.cli.artifacts import make_install_parser, make_uninstall_parser
    from mhctools.cli.benchmark import make_parser as make_benchmark_parser
    from mhctools.cli.cleavenet import make_parser as make_cleavenet_parser
    from mhctools.cli.vaccine_compare import make_parser as make_vc_parser
    from mhctools.cli.vaccine_trajectory import make_parser as make_vt_parser
    from mhctools.cli.vaccine_windows import make_parser as make_vw_parser

    # Every CleaveNet flag has help text.
    cn_parser = make_cleavenet_parser()
    for action in cn_parser._actions:
        assert action.help, f"Missing help text on cleavenet action {action.option_strings}"

    # --cache-root alias on install, uninstall, benchmark; --json on uninstall.
    assert make_install_parser().parse_args(["netchop", "--cache-root", "/tmp/x"]).data_dir == "/tmp/x"
    uninst = make_uninstall_parser().parse_args(
        ["netchop", "--version", "3.1", "--cache-root", "/tmp/x", "--json"])
    assert uninst.data_dir == "/tmp/x" and uninst.json is True
    assert make_benchmark_parser().parse_args(
        ["--fetch-checkpoints", "--cache-root", "/tmp/x"]).data_dir == "/tmp/x"

    # --out alias on vaccine-trajectory, vaccine-windows, vaccine-compare.
    assert make_vt_parser().parse_args(["--input", "in.json", "--out", "out.json"]).output == "out.json"
    assert make_vw_parser().parse_args(
        ["--input", "in.json", "--out", "out.json", "--table", "t.csv", "--report", "r.md"]).output == "out.json"
    assert make_vc_parser().parse_args(
        ["--input", "a.json", "b.json", "--out", "out.json", "--report", "r.md"]).output == "out.json"
