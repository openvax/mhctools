"""Tests for bundled primary-assay P4-P4' protease specificity PWMs (#875)."""

from copy import deepcopy
import json
import math

import pytest

from mhctools import (
    BondAssayDomain,
    BondCleavageObservation,
    CleavageResult,
    EnzymePredictor,
    Kind,
    MEROPSCleavage,
    PeptideInput,
    ProteaseAssayPWM,
    cleavage_model_requires_activation,
    cleavage_models,
    enzymes,
    fit_bond_cleavage_calibration,
    get_cleavage_model,
    load_cleavage_batch,
    predict_cleavage,
    predict_cleavage_batch,
    write_cleavage_batch,
)
from mhctools._resources import load_json_resource, load_resource_bytes
from mhctools.cli.script import main
from mhctools.protease_pwms import (
    DATA_SHA256,
    PROTEASE_ASSAY_PWM_MODELS,
    PROTEASE_ASSAY_PWM_NAMES,
    assay_pwm_weights,
    load_protease_assay_pwms,
)


def test_bundled_protease_assay_pwms_checksum_license_and_metadata():
    data = load_protease_assay_pwms()
    assert data["schema_version"] == 1
    assert data["dirichlet_pseudocount_total"] == pytest.approx(20.0)
    assert set(data["profiles"]) == set(PROTEASE_ASSAY_PWM_NAMES)
    assert data["profiles"]["kretz-f2-pwm"]["license"] == "CC-BY-4.0"
    assert data["profiles"]["mspms-klkb1-pwm"]["license"] == "CC0-1.0"
    assert data["profiles"]["kretz-f2-pwm"]["unassayed_amino_acids"] == []
    assert data["profiles"]["mspms-klkb1-pwm"]["unassayed_amino_acids"] == ["C", "M"]

    license_text = load_resource_bytes("PROTEASE_ASSAY_PWMS_LICENSE.txt").decode("utf-8")
    assert "Kretz CA, Tomberg K" in license_text
    assert "10.1038/s41598-018-21021-9" in license_text
    assert "10.5281/zenodo.16787588" in license_text
    assert "Leontovyc A" in license_text
    assert "10.1371/journal.pntd.0006446" in license_text
    assert "MSV000081747" in license_text
    assert "CC BY 4.0" in license_text
    assert "CC0 1.0" in license_text

    catalog = {m.name: m for m in cleavage_models()}
    assert set(PROTEASE_ASSAY_PWM_MODELS) <= set(catalog)
    for name in PROTEASE_ASSAY_PWM_NAMES:
        profile = data["profiles"][name]
        model = catalog[name]
        assert model.enzyme == profile["enzyme"]
        assert model.uniprot == profile["uniprot"]
        assert model.species == "Homo sapiens"
        assert model.evidence == "quantitative_model"
        assert model.score_name == "assay_pwm_log2_enrichment"
        assert model.scored_endpoint == "site_cleavage"
        assert model.version == "matrix-sha256:" + profile["sha256"]
        assert "enzyme_state='active'" in model.limitations

    klkb1_model = ProteaseAssayPWM.catalog_model("mspms-klkb1-pwm")
    assert "norleucine" in klkb1_model.limitations.lower()
    assert "0.0" in klkb1_model.limitations
    assert "KLK1" in klkb1_model.limitations


def test_assay_pwm_weights_validation_errors():
    data = load_protease_assay_pwms()
    f2_profile = data["profiles"]["kretz-f2-pwm"]
    klkb1_profile = data["profiles"]["mspms-klkb1-pwm"]

    bad_hash = deepcopy(f2_profile)
    bad_hash["sha256"] = "0" * 64
    with pytest.raises(ValueError, match="checksum mismatch"):
        assay_pwm_weights(bad_hash)

    bad_bg_hash = deepcopy(klkb1_profile)
    bad_bg_hash["background_sha256"] = "0" * 64
    with pytest.raises(ValueError, match="background raw matrix checksum mismatch"):
        assay_pwm_weights(bad_bg_hash)

    bad_totals = deepcopy(f2_profile)
    bad_totals["column_totals"][0] += 1
    with pytest.raises(ValueError, match="column_totals"):
        assay_pwm_weights(bad_totals)

    bad_bg_totals = deepcopy(klkb1_profile)
    bad_bg_totals["background_column_totals"][0] += 1
    with pytest.raises(ValueError, match="column_totals"):
        assay_pwm_weights(bad_bg_totals)

    # Unassayed amino acid with nonzero counts must fail loudly.
    bad_unassayed = deepcopy(f2_profile)
    bad_unassayed["unassayed_amino_acids"] = ["C"]
    with pytest.raises(ValueError, match="zero counts"):
        assay_pwm_weights(bad_unassayed)

    # Background frequencies missing an assayed AA or summing far from 1 must fail.
    bad_bg_keys = deepcopy(f2_profile)
    bad_bg_keys["background_frequencies"].pop("W")
    with pytest.raises(ValueError, match="assayed canonical amino acids"):
        assay_pwm_weights(bad_bg_keys)

    bad_bg_sum = deepcopy(f2_profile)
    bad_bg_sum["background_frequencies"]["A"] += 0.5
    with pytest.raises(ValueError, match="sum to 1.0"):
        assay_pwm_weights(bad_bg_sum)

    # Specifying both background modes simultaneously is rejected.
    both_bg = deepcopy(klkb1_profile)
    both_bg["background_frequencies"] = f2_profile["background_frequencies"]
    with pytest.raises(ValueError, match="exactly one"):
        assay_pwm_weights(both_bg)

    for bad_beta in (0.0, -1.0, float("nan"), True):
        with pytest.raises(ValueError, match="positive finite"):
            assay_pwm_weights(f2_profile, dirichlet_pseudocount_total=bad_beta)

    for bad_name in ("F2", "KLKB1", "merops-f2-pwm", "prtn3-pwm", 123):
        with pytest.raises(ValueError, match="exact model_name"):
            ProteaseAssayPWM(bad_name)
        with pytest.raises(ValueError, match="exact model_name"):
            ProteaseAssayPWM.catalog_model(bad_name)


def test_dirichlet_smoothing_global_and_position_specific_backgrounds():
    data = load_protease_assay_pwms()
    beta = float(data["dirichlet_pseudocount_total"])

    # 1. Global NNK background (kretz-f2-pwm, 20 assayed canonical AAs).
    f2_profile = data["profiles"]["kretz-f2-pwm"]
    f2_weights = assay_pwm_weights(f2_profile, beta)
    assert len(f2_weights) == 20
    f2_counts = {
        row[0]: [float(v) for v in row[1:]]
        for row in (line.split("\t") for line in f2_profile["raw_counts"].splitlines())
    }
    f2_bg = f2_profile["background_frequencies"]
    for pos in range(8):
        col_total = f2_profile["column_totals"][pos]
        expected_zero = math.log2(beta / (col_total + beta))
        for aa, vals in f2_counts.items():
            posterior = (vals[pos] + beta * f2_bg[aa]) / (col_total + beta)
            expected = math.log2(posterior / f2_bg[aa])
            assert f2_weights[aa][pos] == pytest.approx(expected, abs=1e-12)
            if vals[pos] == 0.0:
                assert f2_weights[aa][pos] == pytest.approx(expected_zero, abs=1e-12)

    # 2. Position-specific 18-AA background (mspms-klkb1-pwm, C and M unassayed -> 0.0).
    klkb1_profile = data["profiles"]["mspms-klkb1-pwm"]
    klkb1_weights = assay_pwm_weights(klkb1_profile, beta)
    assert len(klkb1_weights) == 20
    assert klkb1_weights["C"] == (0.0,) * 8
    assert klkb1_weights["M"] == (0.0,) * 8

    klkb1_counts = {
        row[0]: [float(v) for v in row[1:]]
        for row in (line.split("\t") for line in klkb1_profile["raw_counts"].splitlines())
    }
    klkb1_bg_counts = {
        row[0]: [float(v) for v in row[1:]]
        for row in (line.split("\t") for line in klkb1_profile["background_raw_counts"].splitlines())
    }
    for pos in range(8):
        col_total = klkb1_profile["column_totals"][pos]
        bg_total = klkb1_profile["background_column_totals"][pos]
        expected_zero = math.log2(beta / (col_total + beta))
        for aa in klkb1_counts:
            if aa in ("C", "M"):
                assert klkb1_weights[aa][pos] == 0.0
                continue
            bg_pos = klkb1_bg_counts[aa][pos] / bg_total
            posterior = (klkb1_counts[aa][pos] + beta * bg_pos) / (col_total + beta)
            expected = math.log2(posterior / bg_pos)
            assert klkb1_weights[aa][pos] == pytest.approx(expected, abs=1e-12)
            if klkb1_counts[aa][pos] == 0.0:
                assert klkb1_weights[aa][pos] == pytest.approx(expected_zero, abs=1e-12)


def test_absent_flanks_unassayed_residues_and_round_trip():
    f2 = ProteaseAssayPWM("kretz-f2-pwm", enzyme_state="active")
    peptide = PeptideInput("PRGV", source_start=20)
    res = f2.predict(peptide)
    assert res.unsupported_reason is None
    assert [s.bond for s in res.sites] == [1, 2, 3]
    assert CleavageResult.from_dict(res.to_dict()) == res
    assert [row["source_bond"] for row in res.to_dict()["sites"]] == [21, 22, 23]

    # Bond 2 splits PR|GV -> context is X X P R G V X X (positions 2,3,4,5).
    expected_bond2 = (
        f2.weights["P"][2]
        + f2.weights["R"][3]
        + f2.weights["G"][4]
        + f2.weights["V"][5]
    )
    assert res.sites[1].score == pytest.approx(expected_bond2, abs=1e-12)
    assert "absent flanks contribute zero" in res.sites[1].reason
    assert "unassayed" not in res.sites[1].reason

    f2_conds = dict(res.conditions)
    assert f2_conds["model_name"] == "kretz-f2-pwm"
    assert f2_conds["matrix_sha256"] == f2.profile["sha256"]
    assert f2_conds["bundled_data_sha256"] == DATA_SHA256
    assert f2_conds["site_count"] == "9043"
    assert f2_conds["enzyme_state"] == "active"
    assert "unassayed_amino_acids" not in f2_conds

    # KLKB1 transparently marks unassayed C and M residues and assigns them exact 0.0.
    klkb1 = ProteaseAssayPWM("mspms-klkb1-pwm", enzyme_state="active")
    with_m = klkb1.predict("AMFRSGAA")
    with_c = klkb1.predict("ACFRSGAA")
    assert CleavageResult.from_dict(with_m.to_dict()) == with_m
    # Bond 4: A M F R | S G A A vs A C F R | S G A A differ only at P3 (M vs C), both 0.0.
    assert with_m.sites[3].score == pytest.approx(with_c.sites[3].score, abs=1e-12)
    assert "unassayed residue(s) M contribute zero" in with_m.sites[3].reason
    assert "unassayed residue(s) C contribute zero" in with_c.sites[3].reason
    klkb1_conds = dict(with_m.conditions)
    assert klkb1_conds["unassayed_amino_acids"] == "C,M"
    assert klkb1_conds["background_sha256"] == klkb1.profile["background_sha256"]
    assert klkb1_conds["site_count"] == "99"


def test_activation_gating_across_direct_catalog_enzyme_batch_and_cli(tmp_path, capsys):
    for model_name, enzyme in (("kretz-f2-pwm", "F2"), ("mspms-klkb1-pwm", "KLKB1")):
        assert cleavage_model_requires_activation(model_name) is True
        for state in (None, "unknown", "zymogen", "inactive"):
            pred = ProteaseAssayPWM(model_name, enzyme_state=state)
            res = pred.predict("LTPRGVRL")
            assert res.unsupported_reason is not None
            assert f"explicitly active {enzyme}" in res.unsupported_reason
            assert res.sites == ()
            assert dict(res.conditions) == {"enzyme_state": state or "unknown"}

            via_catalog = get_cleavage_model(model_name, enzyme_state=state)
            assert via_catalog.predict("LTPRGVRL").unsupported_reason is not None

        with pytest.raises(ValueError, match="enzyme_state"):
            ProteaseAssayPWM(model_name, enzyme_state="activated")

        active = get_cleavage_model(model_name, enzyme_state="active")
        scored = active.predict("LTPRGVRL")
        assert scored.unsupported_reason is None
        assert len(scored.sites) == 7
        assert dict(scored.conditions)["enzyme_state"] == "active"

    # EnzymePredictor / enzymes namespace auto-discover the new PWMs.
    f2_bundle = enzymes.F2.predict("LTPRGVRL", enzyme_state="active")
    assert "kretz-f2-pwm" in f2_bundle.by_model
    assert f2_bundle.by_model["kretz-f2-pwm"].unsupported_reason is None
    assert enzymes.F2.predict("LTPRGVRL").by_model["kretz-f2-pwm"].unsupported_reason is not None

    klkb1_bundle = EnzymePredictor("KLKB1").predict("MISLMKRPPGFSPFRSSRIG", enzyme_state="active")
    assert set(klkb1_bundle.by_model) == {"klkb1-extended", "klkb1-observed", "mspms-klkb1-pwm"}
    assert klkb1_bundle.by_model["mspms-klkb1-pwm"].unsupported_reason is None
    assert enzymes.KLKB1.predict("MISLMKRPPGFSPFRSSRIG").by_model["mspms-klkb1-pwm"].unsupported_reason is not None

    # predict_cleavage routes enzyme_states cleanly.
    pair = predict_cleavage(
        "LTPRGVRL",
        models=["kretz-f2-pwm", "mspms-klkb1-pwm"],
        enzyme_states={"F2": "active", "KLKB1": "active"},
    )
    assert all(r.unsupported_reason is None for r in pair)

    # Batch API round-trip.
    report = predict_cleavage_batch(
        inputs=[
            dict(id="thrombin-site", scope="construct", sequence="LTPRGVRL", n_term="free", c_term="free"),
            dict(id="kng1-site", scope="construct", sequence="MISLMKRPPGFSPFRSSRIG", n_term="free", c_term="free"),
        ],
        scenarios=[
            dict(
                id="plasma-active",
                context="extracellular",
                compartments=["plasma"],
                models=["kretz-f2-pwm", "mspms-klkb1-pwm"],
                enzyme_states={"F2": "active", "KLKB1": "active"},
            ),
            dict(
                id="plasma-unactivated",
                context="extracellular",
                compartments=["plasma"],
                models=["kretz-f2-pwm", "mspms-klkb1-pwm"],
            ),
        ],
        raise_on_error=True,
    )
    by_key = {(r["scenario_id"], r["input_id"], r["model"]): r["status"] for r in report["assessments"]}
    assert by_key[("plasma-active", "thrombin-site", "kretz-f2-pwm")] == "assessed"
    assert by_key[("plasma-active", "kng1-site", "mspms-klkb1-pwm")] == "assessed"
    assert by_key[("plasma-unactivated", "thrombin-site", "kretz-f2-pwm")] == "unsupported"
    assert by_key[("plasma-unactivated", "kng1-site", "mspms-klkb1-pwm")] == "unsupported"

    out_path = tmp_path / "protease_assay_batch.json"
    write_cleavage_batch(report, out_path)
    assert load_cleavage_batch(out_path) == report

    # CLI workflow for gated and active calls.
    main(["cleavage", "--sequence", "MISLMKRPPGFSPFRSSRIG", "--model", "mspms-klkb1-pwm"])
    gated_out = json.loads(capsys.readouterr().out)["results"][0]
    assert gated_out["unsupported_reason"]
    assert gated_out["sites"] == []

    main([
        "cleavage", "--sequence", "MISLMKRPPGFSPFRSSRIG",
        "--model", "mspms-klkb1-pwm", "--enzyme-state", "KLKB1=active",
    ])
    active_out = json.loads(capsys.readouterr().out)["results"][0]
    assert "unsupported_reason" not in active_out
    assert len(active_out["sites"]) == 19
    assert dict(active_out["conditions"])["enzyme_state"] == "active"


@pytest.mark.parametrize("sample", [
    PeptideInput.from_proforma("LTPR[Phospho]GVRL"),
    PeptideInput.from_proforma("[Phospho]?LTPRGVRL"),
    PeptideInput("LTPRGVRL", n_term="acetylated"),
    PeptideInput("LTPRGVRL", c_term="amidated"),
    PeptideInput("LTPRGVRL", n_term="unknown"),
    PeptideInput("LTPRGVRL", c_term="unknown"),
    PeptideInput("A"),
])
def test_chemistry_proforma_and_length_abstention(sample):
    predictors = (
        ProteaseAssayPWM("kretz-f2-pwm", enzyme_state="active"),
        ProteaseAssayPWM("mspms-klkb1-pwm", enzyme_state="active"),
    )
    for predictor in predictors:
        result = predictor.predict(sample)
        assert result.unsupported_reason, (predictor.model.name, sample)
        assert result.sites == ()


def test_as_peptide_predictor_and_bond_calibration_integration():
    f2 = ProteaseAssayPWM("kretz-f2-pwm", enzyme_state="active")
    adapter = f2.as_peptide_predictor(scoring="cterm_minus_max_internal")
    assert adapter.kind_support() == {
        Kind.antigen_processing: {"mhc_dependence": "none", "mhc_class": "none"},
    }

    peptide, nf, cf = "SIINFEKL", "LTP", "GVR"
    raw = f2.predict(nf + peptide + cf)
    scores_by_bond = {s.bond: s.score for s in raw.sites}
    expected = (
        scores_by_bond[len(nf) + len(peptide)]
        - max(scores_by_bond[b] for b in range(len(nf) + 1, len(nf) + len(peptide)))
    )
    preds = adapter.predict([peptide], n_flanks=[nf], c_flanks=[cf])
    assert len(preds[0].preds) == 1
    assert preds[0].preds[0].kind == Kind.antigen_processing
    assert preds[0].preds[0].score == pytest.approx(expected)

    with pytest.raises(ValueError, match="calibrated"):
        f2.as_peptide_predictor(scoring="cterm_max_internal")

    klkb1 = ProteaseAssayPWM("mspms-klkb1-pwm", enzyme_state="active")
    domain = BondAssayDomain(
        endpoint="site_cleavage",
        enzyme="KLKB1",
        species="Homo sapiens",
        enzyme_state="active",
        enzyme_concentration_um=0.017,
        matrix="buffer",
        ph=8.0,
        temperature_c=37.0,
        exposure_minutes=60.0,
        chemistry="linear_L_free",
        detection_limit_fraction=0.05,
        assay="fixture purified KLKB1 assay",
    )
    obs = []
    idx = 0
    for family, seq in (
        ("famA", "PPGFSPFRSSRIGA"),
        ("famB", "AAALTFKRSLVVGG"),
        ("famC", "VVVPYFRSGLLKKA"),
    ):
        for site in klkb1.predict(seq).sites:
            idx += 1
            frac = 1.0 / (1.0 + math.exp(-0.5 * site.score))
            is_cut = frac >= 0.5
            obs_frac = max(frac, 0.05) if is_cut else min(frac, 0.04)
            obs.append(
                BondCleavageObservation(
                    f"k{idx}",
                    "https://example.org",
                    "s1",
                    family,
                    seq,
                    site.bond,
                    obs_frac,
                    is_cut,
                    float(site.score),
                    domain,
                )
            )
    cal = fit_bond_cleavage_calibration(obs, model_name="mspms-klkb1-pwm")
    cal_adapter = klkb1.as_peptide_predictor(
        scoring="cterm_max_internal", calibration=cal, domain=domain,
    )
    cal_res = cal_adapter.predict([peptide], n_flanks=[nf], c_flanks=[cf])
    assert len(cal_res[0].preds) == 1
    pred = cal_res[0].preds[0]
    assert pred.kind == Kind.antigen_processing
    assert pred.score is not None
    assert 0.0 <= pred.score <= 1.0


def test_kretz_f2_pwm_biological_discrimination_and_gallwitz_ordering():
    coag = load_json_resource("coagulation_cleavage_reference.json")
    f2_kretz = ProteaseAssayPWM("kretz-f2-pwm", enzyme_state="active")
    f2_merops = MEROPSCleavage("F2", enzyme_state="active")

    # Held-out Gallwitz et al. 2012 2xTrx relative cleavage efficiency series:
    # 150% > 100% > 8% > 5% > 1% > all four 0% negative controls.
    gallwitz_by_id = {}
    for rec in coag["measurements"]:
        if rec["measurement_id"].startswith("gallwitz2012-thrombin-"):
            res = f2_kretz.predict(rec["sequence"])
            score = next(s.score for s in res.sites if s.bond == rec["bond"])
            gallwitz_by_id[rec["measurement_id"]] = (
                int(rec["conditions"]["relative_efficiency_pct"]),
                score,
                rec["value"],
            )

    assert len(gallwitz_by_id) == 9
    s150 = gallwitz_by_id["gallwitz2012-thrombin-ltprgwrl-bond4"][1]
    s100 = gallwitz_by_id["gallwitz2012-thrombin-ltprgvrl-bond4"][1]
    s8 = gallwitz_by_id["gallwitz2012-thrombin-ltprgvll-bond4"][1]
    s5 = gallwitz_by_id["gallwitz2012-thrombin-ltvrgvrl-bond4"][1]
    s1 = gallwitz_by_id["gallwitz2012-thrombin-fga-ggvrgprv-bond4"][1]
    neg_scores = [v[1] for v in gallwitz_by_id.values() if v[2] == 0]
    assert s150 > s100 > s8 > s5 > s1 > max(neg_scores)
    assert s1 - max(neg_scores) > 3.0

    # Confirm wider separation than the smaller n=140 MEROPS thrombin PWM on the same series.
    merops_pos = []
    merops_neg = []
    for rec in coag["measurements"]:
        if rec["measurement_id"].startswith("gallwitz2012-thrombin-"):
            score = next(
                s.score for s in f2_merops.predict(rec["sequence"]).sites if s.bond == rec["bond"]
            )
            (merops_pos if rec["value"] == 1 else merops_neg).append(score)
    assert (s1 - max(neg_scores)) > (min(merops_pos) - max(merops_neg)) + 2.0

    # All 3 UniProt physiological human thrombin controls rank the true cleavage bond #1.
    for mid in (
        "uniprot-thrombin-fgb-arg44-bond6",
        "uniprot-thrombin-par1-arg41-bond6",
        "uniprot-thrombin-f13a1-arg38-bond6",
    ):
        rec = next(r for r in coag["measurements"] if r["measurement_id"] == mid)
        res = f2_kretz.predict(rec["sequence"])
        top = max(res.sites, key=lambda s: s.score)
        assert top.bond == rec["bond"], mid
        assert top.score > 4.0, mid


def test_mspms_klkb1_pwm_kng1_bradykinin_and_inflammatory_controls():
    infl = load_json_resource("inflammatory_cleavage_reference.json")
    klkb1 = ProteaseAssayPWM("mspms-klkb1-pwm", enzyme_state="active")

    kng1_rec = next(
        r for r in infl["measurements"] if r["measurement_id"] == "klkb1-kng1-arg389-ser390"
    )
    bk_neg_rec = next(
        r for r in infl["measurements"]
        if r["measurement_id"] == "klkb1-bradykinin-internal-arg-negative"
    )

    kng1_res = klkb1.predict(kng1_rec["sequence"])
    top_kng1 = max(kng1_res.sites, key=lambda s: s.score)
    assert top_kng1.bond == kng1_rec["bond"] == 15
    assert top_kng1.score > 5.0

    bk_neg_score = next(
        s.score for s in klkb1.predict(bk_neg_rec["sequence"]).sites if s.bond == bk_neg_rec["bond"]
    )
    assert top_kng1.score - bk_neg_score > 5.0
