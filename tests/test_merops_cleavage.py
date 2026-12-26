"""Tests for bundled EMBL-EBI MEROPS P4-P4' subsite PWM cleavage models (#875)."""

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
from mhctools.merops_cleavage import (
    DATA_SHA256,
    MEROPS_ENZYMES,
    MEROPS_MODELS,
    load_merops_profiles,
    merops_pwm_weights,
)


def test_bundled_merops_profiles_checksum_license_and_metadata():
    data = load_merops_profiles()
    assert data["source_database"] == "EMBL-EBI MEROPS"
    assert data["license"] == "LGPL-2.1"
    assert data["dirichlet_pseudocount_total"] == pytest.approx(20.0)
    assert "UniProtKB" in data["background_frequencies_source"]
    assert set(data["profiles"]) == set(MEROPS_ENZYMES)

    license_text = load_resource_bytes("MEROPS_LICENSE.txt").decode("utf-8")
    assert "https://www.ebi.ac.uk/merops/about/availability.shtml" in license_text
    assert "Rawlings" in license_text
    assert "GNU LESSER GENERAL PUBLIC LICENSE" in license_text
    assert "Version 2.1, February 1999" in license_text

    catalog = {m.name: m for m in cleavage_models()}
    assert set(MEROPS_MODELS) <= set(catalog)
    for name, settings in MEROPS_MODELS.items():
        enzyme = settings["enzyme"]
        model = catalog[name]
        assert model.enzyme == enzyme
        assert model.species == "Homo sapiens"
        assert model.evidence == "quantitative_model"
        assert model.score_name == "merops_log2_enrichment"
        assert model.scored_endpoint == "site_cleavage"
        assert model.version == "matrix-sha256:" + data["profiles"][enzyme]["sha256"]
        assert "https://doi.org/10.1093/nar/gkx1134" in model.references

    lgmn_model = MEROPSCleavage.catalog_model("LGMN")
    assert "lgmn-ph6-asn" in lgmn_model.limitations
    assert "lgmn-ph4-asn-asp" in lgmn_model.limitations
    assert "65%" in lgmn_model.limitations

    for enzyme in ("F2", "PLG"):
        model = MEROPSCleavage.catalog_model(enzyme)
        assert "enzyme_state='active'" in model.limitations
        assert "zymogen" in model.limitations.lower()
        assert "serpin" in model.limitations.lower()


def test_merops_pwm_weights_validates_checksum_shape_and_parameters():
    data = load_merops_profiles()
    bg = data["background_frequencies"]
    ctsl = data["profiles"]["CTSL"]

    bad_hash = deepcopy(ctsl)
    bad_hash["sha256"] = "0" * 64
    with pytest.raises(ValueError, match="checksum mismatch"):
        merops_pwm_weights(bad_hash, bg)

    bad_totals = deepcopy(ctsl)
    bad_totals["column_totals"][0] += 1
    with pytest.raises(ValueError, match="column_totals"):
        merops_pwm_weights(bad_totals, bg)

    with pytest.raises(ValueError, match="positive finite"):
        merops_pwm_weights(ctsl, bg, dirichlet_pseudocount_total=0.0)
    with pytest.raises(ValueError, match="positive finite"):
        merops_pwm_weights(ctsl, bg, dirichlet_pseudocount_total=True)

    missing_bg = dict(bg)
    missing_bg.pop("W")
    with pytest.raises(ValueError, match="20 canonical amino acids"):
        merops_pwm_weights(ctsl, missing_bg)

    for bad_enzyme in ("CTSB", "ctsl", "KLKB1", 123):
        with pytest.raises(ValueError, match="exact enzyme"):
            MEROPSCleavage(bad_enzyme)
        with pytest.raises(ValueError, match="exact enzyme"):
            MEROPSCleavage.catalog_model(bad_enzyme)


def test_dirichlet_smoothing_formula_and_zero_count_background_symmetry():
    data = load_merops_profiles()
    bg = data["background_frequencies"]
    beta = float(data["dirichlet_pseudocount_total"])

    for enzyme in MEROPS_ENZYMES:
        profile = data["profiles"][enzyme]
        weights = merops_pwm_weights(profile, bg, beta)
        assert len(weights) == 20
        assert all(len(col) == 8 and all(math.isfinite(w) for w in col) for col in weights.values())

        parsed = {
            row[0]: [float(v) for v in row[1:]]
            for row in (line.split("\t") for line in profile["raw_counts"].splitlines())
        }
        col_totals = profile["column_totals"]
        for pos in range(8):
            expected_zero_penalty = math.log2(beta / (col_totals[pos] + beta))
            zero_residues = [aa for aa, vals in parsed.items() if vals[pos] == 0.0]
            for aa in zero_residues:
                assert weights[aa][pos] == pytest.approx(expected_zero_penalty, abs=1e-12)
            for aa, vals in parsed.items():
                posterior = (vals[pos] + beta * bg[aa]) / (col_totals[pos] + beta)
                expected = math.log2(posterior / bg[aa])
                assert weights[aa][pos] == pytest.approx(expected, abs=1e-12)

    # Specifically confirm F2 P1 (16 zero-count residues spanning W=0.0127 to L=0.0988)
    # and LGMN P1 (W=0) exhibit exact background-independent zero penalties.
    f2_weights = merops_pwm_weights(data["profiles"]["F2"], bg, beta)
    assert f2_weights["W"][3] == pytest.approx(f2_weights["A"][3], abs=1e-12)
    assert f2_weights["W"][3] == pytest.approx(math.log2(20.0 / 160.0), abs=1e-12)


def test_absent_terminal_flanks_contribute_zero_and_round_trip():
    predictor = MEROPSCleavage("CTSL")
    peptide = PeptideInput("GFRA", source_start=15)
    result = predictor.predict(peptide)

    assert result.unsupported_reason is None
    assert [s.bond for s in result.sites] == [1, 2, 3]
    assert CleavageResult.from_dict(result.to_dict()) == result
    assert [row["source_bond"] for row in result.to_dict()["sites"]] == [16, 17, 18]

    # Bond 3 splits GFR|A -> context is X G F R A X X X (positions 1,2,3,4 present).
    expected_bond3 = (
        predictor.weights["G"][1]
        + predictor.weights["F"][2]
        + predictor.weights["R"][3]
        + predictor.weights["A"][4]
    )
    bond3_site = result.sites[2]
    assert bond3_site.score == pytest.approx(expected_bond3, abs=1e-12)
    assert "absent flanks contribute zero" in bond3_site.reason

    # Interior bond in an 8-mer has full P4-P4' context and no absent-flank note.
    full = predictor.predict("AAAGFRAA")
    assert "absent flanks contribute zero" not in full.sites[3].reason
    assert "absent flanks contribute zero" in full.sites[0].reason

    conditions = dict(result.conditions)
    assert conditions["merops_id"] == "C01.032"
    assert conditions["matrix_sha256"] == predictor.profile["sha256"]
    assert conditions["bundled_data_sha256"] == DATA_SHA256
    assert conditions["site_count"] == "2928"
    assert conditions["dirichlet_pseudocount_total"] == "20.0"
    assert conditions["topology"] == "internal"
    assert "enzyme_state" not in conditions


def test_activation_gating_across_direct_catalog_enzyme_batch_and_cli(tmp_path, capsys):
    assert cleavage_model_requires_activation("merops-f2-pwm") is True
    assert cleavage_model_requires_activation("merops-plg-pwm") is True
    assert cleavage_model_requires_activation("merops-ctsl-pwm") is False
    assert cleavage_model_requires_activation("merops-lgmn-pwm") is False

    # Non-gated models reject explicit enzyme_state directly and via catalog.
    for enzyme, model_name in (("CTSL", "merops-ctsl-pwm"), ("LGMN", "merops-lgmn-pwm")):
        with pytest.raises(ValueError, match="require activation"):
            MEROPSCleavage(enzyme, enzyme_state="active")
        with pytest.raises(ValueError, match="enzyme state"):
            get_cleavage_model(model_name, enzyme_state="active")
        with pytest.raises(ValueError, match="without selecting"):
            predict_cleavage("ENPVVHFFKNIVTPR", models=[model_name], enzyme_states={enzyme: "active"})

    # Activation-gated F2 and PLG abstain unless enzyme_state='active'.
    for enzyme, model_name in (("F2", "merops-f2-pwm"), ("PLG", "merops-plg-pwm")):
        for state in (None, "unknown", "zymogen", "inactive"):
            pred = MEROPSCleavage(enzyme, enzyme_state=state)
            assert pred.requires_activation is True
            res = pred.predict("LTPRGVRL")
            assert res.unsupported_reason is not None
            assert f"explicitly active {enzyme}" in res.unsupported_reason
            assert res.sites == ()
            assert dict(res.conditions) == {"enzyme_state": state or "unknown"}

            via_catalog = get_cleavage_model(model_name, enzyme_state=state)
            assert via_catalog.predict("LTPRGVRL").unsupported_reason is not None

        with pytest.raises(ValueError, match="enzyme_state"):
            MEROPSCleavage(enzyme, enzyme_state="activated")

        active = get_cleavage_model(model_name, enzyme_state="active")
        scored = active.predict("LTPRGVRL")
        assert scored.unsupported_reason is None
        assert len(scored.sites) == 7
        assert dict(scored.conditions)["enzyme_state"] == "active"

    # predict_cleavage routes enzyme_states cleanly for standalone and mixed selections.
    f2_only = predict_cleavage(
        "LTPRGVRL", models=["merops-f2-pwm"], enzyme_states={"F2": "active"},
    )
    assert f2_only[0].unsupported_reason is None
    assert dict(f2_only[0].conditions)["enzyme_state"] == "active"

    ctsl_mixed = predict_cleavage(
        "ENPVVHFFKNIVTPR",
        models=["ctsl-p2-aromatic", "merops-ctsl-pwm"],
        enzyme_states={"CTSL": "active"},
    )
    assert all(r.unsupported_reason is None for r in ctsl_mixed)

    # EnzymePredictor / enzymes namespace auto-group MEROPS PWMs under gene symbols.
    f2_bundle = enzymes.F2.predict("LTPRGVRL", enzyme_state="active")
    assert "merops-f2-pwm" in f2_bundle.by_model
    assert f2_bundle.by_model["merops-f2-pwm"].unsupported_reason is None
    assert enzymes.F2.predict("LTPRGVRL").by_model["merops-f2-pwm"].unsupported_reason is not None

    plg_bundle = enzymes.PLG.predict("ISGGGYRARPAKA", enzyme_state="active")
    assert "merops-plg-pwm" in plg_bundle.by_model
    assert plg_bundle.by_model["merops-plg-pwm"].unsupported_reason is None

    ctsl_bundle = EnzymePredictor("CTSL").predict("ENPVVHFFKNIVTPR", enzyme_state="active")
    assert "merops-ctsl-pwm" in ctsl_bundle.by_model
    assert ctsl_bundle.by_model["merops-ctsl-pwm"].unsupported_reason is None

    lgmn_bundle = enzymes.LGMN.predict("ENPVVHFFKNIVTPR", enzyme_state="active")
    assert "merops-lgmn-pwm" in lgmn_bundle.by_model
    assert lgmn_bundle.by_model["merops-lgmn-pwm"].unsupported_reason is None

    # Batch API round-trip with activation-gated and non-gated MEROPS PWMs.
    report = predict_cleavage_batch(
        inputs=[
            dict(id="thrombin-site", scope="construct", sequence="LTPRGVRL", n_term="free", c_term="free"),
            dict(id="mbp-site", scope="construct", sequence="ENPVVHFFKNIVTPR", n_term="free", c_term="free"),
        ],
        scenarios=[
            dict(
                id="coag-active",
                context="extracellular",
                compartments=["plasma"],
                models=["merops-f2-pwm", "merops-plg-pwm"],
                enzyme_states={"F2": "active", "PLG": "active"},
            ),
            dict(
                id="coag-inactive",
                context="extracellular",
                compartments=["plasma"],
                models=["merops-f2-pwm"],
            ),
            dict(
                id="apc-endosome",
                context="apc",
                compartments=["endosome"],
                models=["merops-ctsl-pwm", "merops-lgmn-pwm"],
            ),
        ],
        raise_on_error=True,
    )
    by_key = {(r["scenario_id"], r["input_id"], r["model"]): r["status"] for r in report["assessments"]}
    assert by_key[("coag-active", "thrombin-site", "merops-f2-pwm")] == "assessed"
    assert by_key[("coag-active", "thrombin-site", "merops-plg-pwm")] == "assessed"
    assert by_key[("coag-inactive", "thrombin-site", "merops-f2-pwm")] == "unsupported"
    assert by_key[("apc-endosome", "mbp-site", "merops-ctsl-pwm")] == "assessed"
    assert by_key[("apc-endosome", "mbp-site", "merops-lgmn-pwm")] == "assessed"

    out_path = tmp_path / "merops_batch.json"
    write_cleavage_batch(report, out_path)
    assert load_cleavage_batch(out_path) == report

    # CLI workflow for both activation-gated and non-gated MEROPS PWMs.
    main(["cleavage", "--sequence", "LTPRGVRL", "--model", "merops-f2-pwm"])
    gated_out = json.loads(capsys.readouterr().out)["results"][0]
    assert gated_out["unsupported_reason"]
    assert gated_out["sites"] == []

    main([
        "cleavage", "--sequence", "LTPRGVRL",
        "--model", "merops-f2-pwm", "--enzyme-state", "F2=active",
    ])
    active_out = json.loads(capsys.readouterr().out)["results"][0]
    assert "unsupported_reason" not in active_out
    assert len(active_out["sites"]) == 7
    assert dict(active_out["conditions"])["enzyme_state"] == "active"

    main(["cleavage", "--sequence", "ENPVVHFFKNIVTPR", "--model", "merops-ctsl-pwm"])
    ctsl_out = json.loads(capsys.readouterr().out)["results"][0]
    assert len(ctsl_out["sites"]) == 14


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
        MEROPSCleavage("CTSL"),
        MEROPSCleavage("LGMN"),
        MEROPSCleavage("F2", enzyme_state="active"),
        MEROPSCleavage("PLG", enzyme_state="active"),
    )
    for predictor in predictors:
        result = predictor.predict(sample)
        assert result.unsupported_reason, (predictor.model.name, sample)
        assert result.sites == ()


def test_as_peptide_predictor_and_bond_calibration_integration():
    ctsl = MEROPSCleavage("CTSL")
    adapter = ctsl.as_peptide_predictor(scoring="cterm_minus_max_internal")
    assert adapter.kind_support() == {
        Kind.endolysosomal_cleavage: {"mhc_dependence": "none", "mhc_class": "none"},
    }

    peptide, nf, cf = "SIINFEKL", "AAA", "GGG"
    raw = ctsl.predict(nf + peptide + cf)
    scores_by_bond = {s.bond: s.score for s in raw.sites}
    expected = (
        scores_by_bond[len(nf) + len(peptide)]
        - max(scores_by_bond[b] for b in range(len(nf) + 1, len(nf) + len(peptide)))
    )
    preds = adapter.predict([peptide], n_flanks=[nf], c_flanks=[cf])
    assert preds[0].endolysosomal_cleavage.score == pytest.approx(expected)

    # Uncalibrated PWM rejects probability formulas.
    with pytest.raises(ValueError, match="calibrated"):
        ctsl.as_peptide_predictor(scoring="cterm_max_internal")

    # Active F2 maps to antigen_processing kind.
    f2_adapter = MEROPSCleavage("F2", enzyme_state="active").as_peptide_predictor(
        scoring="cterm_minus_max_internal"
    )
    assert f2_adapter.kind_support() == {
        Kind.antigen_processing: {"mhc_dependence": "none", "mhc_class": "none"},
    }

    # Assay-matched BondCleavageCalibration enables calibrated probability aggregation.
    domain = BondAssayDomain(
        endpoint="site_cleavage",
        enzyme="CTSL",
        species="Homo sapiens",
        enzyme_state="active",
        enzyme_concentration_um=0.05,
        matrix="buffer",
        ph=5.5,
        temperature_c=37.0,
        exposure_minutes=60.0,
        chemistry="linear_L_free",
        detection_limit_fraction=0.05,
        assay="fixture purified CTSL assay",
    )
    def make_obs():
        rows = []
        idx = 0
        for family, seq in (
            ("famA", "AAASIINFEKLGGG"),
            ("famB", "VVVGILGFVFTLKK"),
            ("famC", "LLLNLVPMVATVRR"),
        ):
            for site in ctsl.predict(seq).sites:
                idx += 1
                frac = 1.0 / (1.0 + math.exp(-0.5 * site.score))
                is_cut = frac >= 0.5
                obs_frac = max(frac, 0.05) if is_cut else min(frac, 0.04)
                rows.append(
                    BondCleavageObservation(
                        f"o{idx}",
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
        return rows

    cal = fit_bond_cleavage_calibration(make_obs(), model_name="merops-ctsl-pwm")
    cal_adapter = ctsl.as_peptide_predictor(
        scoring="cterm_max_internal", calibration=cal, domain=domain,
    )
    cal_res = cal_adapter.predict([peptide], n_flanks=[nf], c_flanks=[cf])
    pred = cal_res[0].endolysosomal_cleavage
    assert pred is not None
    assert pred.score is not None
    assert 0.0 <= pred.score <= 1.0

    # Different-length peptide outside the calibrated assay length domain abstains.
    ood_res = cal_adapter.predict(["SIIN"], n_flanks=["AA"], c_flanks=["GG"])
    assert ood_res[0].preds[0].score is None
    assert ood_res[0].preds[0].measurement_context.status == "out_of_domain"


def test_biological_control_discrimination_on_coagulation_reference():
    coag = load_json_resource("coagulation_cleavage_reference.json")

    f2 = MEROPSCleavage("F2", enzyme_state="active")
    f2_pos_scores = []
    f2_neg_scores = []
    for rec in coag["measurements"]:
        if (
            rec["enzyme"] == "F2"
            and rec["endpoint"] == "site_cleavage"
            and rec["chemistry"] == "linear_L_free"
        ):
            res = f2.predict(rec["sequence"])
            score = next(s.score for s in res.sites if s.bond == rec["bond"])
            if rec["value"] == 1:
                f2_pos_scores.append(score)
            else:
                f2_neg_scores.append(score)
    assert len(f2_pos_scores) == 8
    assert len(f2_neg_scores) == 4
    assert min(f2_pos_scores) > max(f2_neg_scores)

    plg = MEROPSCleavage("PLG", enzyme_state="active")
    fgb_rec = next(
        r for r in coag["measurements"] if r["measurement_id"] == "uniprot-plasmin-fgb-arg42-bond7"
    )
    fgb_res = plg.predict(fgb_rec["sequence"])
    top_fgb = max(fgb_res.sites, key=lambda s: s.score)
    assert top_fgb.bond == fgb_rec["bond"] == 7

    neg_rec = next(
        r for r in coag["measurements"]
        if r["measurement_id"] == "hervio2000-plasmin-plg-arg580-bond6-negative"
    )
    neg_score = next(s.score for s in plg.predict(neg_rec["sequence"]).sites if s.bond == neg_rec["bond"])
    assert top_fgb.score > neg_score + 4.0


def test_biological_control_discrimination_on_intracellular_reference():
    intra = load_json_resource("intracellular_cleavage_reference.json")

    lgmn = MEROPSCleavage("LGMN")
    lgmn_records = [
        r for r in intra["measurements"]
        if r["enzyme"] == "LGMN" and r["endpoint"] == "site_cleavage" and r["chemistry"] == "linear_L_free"
    ]
    assert len(lgmn_records) == 3
    for rec in lgmn_records:
        seq = rec["sequence"]
        bond = rec["bond"]
        res = lgmn.predict(seq)
        top_site = max(res.sites, key=lambda s: s.score)
        assert top_site.bond == bond, rec["measurement_id"]

        # Mutating P1 Asn -> Gln causes a major log2 score drop.
        assert seq[bond - 1] == "N"
        mut_seq = seq[:bond - 1] + "Q" + seq[bond:]
        mut_score = next(s.score for s in lgmn.predict(mut_seq).sites if s.bond == bond)
        assert top_site.score - mut_score > 6.0, rec["measurement_id"]

    ctsl = MEROPSCleavage("CTSL")
    p2_f = next(s.score for s in ctsl.predict("GFRA").sites if s.bond == 3)
    p2_l = next(s.score for s in ctsl.predict("GLRA").sites if s.bond == 3)
    p2_v = next(s.score for s in ctsl.predict("GVRA").sites if s.bond == 3)
    p2_d = next(s.score for s in ctsl.predict("GDRA").sites if s.bond == 3)
    assert min(p2_f, p2_l, p2_v) > p2_d + 4.0

    # Tusar 2023 non-aromatic p3 and p4: canonical free-terminus backbones rank
    # experimentally cleaved bonds #1 (p3 bond 4, p4 bond 5), whereas protected
    # acetylated/amidated forms abstain honestly.
    p3_rec = next(r for r in intra["measurements"] if r["measurement_id"] == "tusar2023-catl-p3-bond4")
    p4_rec = next(r for r in intra["measurements"] if r["measurement_id"] == "tusar2023-catl-p4-bond5")
    assert max(ctsl.predict(p3_rec["sequence"]).sites, key=lambda s: s.score).bond == 4
    assert max(ctsl.predict(p4_rec["sequence"]).sites, key=lambda s: s.score).bond == 5
    assert ctsl.predict(PeptideInput(p3_rec["sequence"], n_term="acetylated", c_term="amidated")).unsupported_reason
    assert ctsl.predict(PeptideInput(p4_rec["sequence"], n_term="acetylated", c_term="amidated")).unsupported_reason
