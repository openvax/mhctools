"""Tests for assay-matched bond-level cleavage fraction calibration (#587)."""

import math
import pytest

from mhctools import (
    BondAssayDomain,
    BondCleavageCalibration,
    BondCleavageObservation,
    DPP4qPISA,
    PeptideInput,
    fit_bond_cleavage_calibration,
    get_cleavage_model,
)


def _dpp4_domain():
    return BondAssayDomain(
        endpoint="bond_cleaved_fraction_at_60m",
        enzyme="DPP4",
        species="Homo sapiens",
        enzyme_state="active",
        enzyme_concentration_um=0.112,
        matrix="purified_enzyme",
        ph=7.6,
        temperature_c=37.0,
        exposure_minutes=60.0,
        chemistry="linear_L_free",
        detection_limit_fraction=0.05,
        assay="Purified recombinant human DPP4 (0.112 uM, 50 mM Tris/HCl pH 7.6, 37 C, 60 min)",
    )


def _dpp4_observations(domain=None):
    """Build real-predictor bond-2 observations with cuts and non-cuts across families."""
    domain = domain or _dpp4_domain()
    qpisa = DPP4qPISA()
    # Real DPP4 qPISA scores paired with synthetic single-assay bond-2 fractions
    # spanning cleaved (Pro/Ala P1) and non-cleaved (P1' Pro / poor P1) families.
    cases = [
        ("obs-1", "fam-incretin", "HAEGTFTSDVSSYLEGQAAKEFIAWLVKGR", 0.99, True),
        ("obs-2", "fam-gip", "YAEGTFISDYSIAMDKIHQQDFVNWLLAQKGKKNDWKHNITQ", 0.99, True),
        ("obs-3", "fam-pyy", "YPIKPEAPGEDASPEELNRYYASLRHYLNLVTRQRY", 0.82, True),
        ("obs-4", "fam-vip", "HSDAVFTDNYTRLRKQMAVKKYLNSILN", 0.21, True),
        ("obs-5", "fam-p1prime-pro", "HAPGTFTSDVSSYLEGQAAKEFIAWLVKGR", 0.0, False),
        ("obs-6", "fam-p1-asp-neg", "HDEGTFTSDVSSYLEGQAAKEFIAWLVKGR", 0.0, False),
    ]
    rows = []
    for obs_id, family, seq, frac, is_cleaved in cases:
        res = qpisa.predict(seq)
        assert res.sites and res.sites[0].score is not None
        rows.append(BondCleavageObservation(
            observation_id=obs_id,
            source="https://doi.org/10.1111/j.1742-4658.2011.08051.x",
            study="keane-2011-fixture",
            substrate_family=family,
            sequence=seq,
            bond=2,
            observed_fraction=frac,
            is_cleaved=is_cleaved,
            predictor_score=res.sites[0].score,
            domain=domain,
        ))
    return rows


def test_fit_and_predict_bond_cleavage_calibration_with_real_qpisa():
    domain = _dpp4_domain()
    obs = _dpp4_observations(domain)
    cal = fit_bond_cleavage_calibration(obs, model_name="dpp4-qpisa")
    assert isinstance(cal, BondCleavageCalibration)
    assert cal.slope > 0
    assert cal.n_observations == 6
    assert cal.n_cuts == 4 and cal.n_non_cuts == 2
    assert cal.n_families == 6
    assert 0.0 <= cal.held_out_brier_score < 0.25
    assert 0.0 <= cal.held_out_mae < 0.5
    assert 0.0 <= cal.held_out_ece <= 1.0

    # Predict via CleavageResult on an in-domain peptide.
    qpisa = DPP4qPISA()
    fast_res = qpisa.predict("HAEGTFTSDVSSYLEGQAAKEFIAWLVKGR")
    slow_res = qpisa.predict("HAPGTFTSDVSSYLEGQAAKEFIAWLVKGR")
    fast_est, = cal.predict_cleavage_result(fast_res, domain=domain)
    slow_est, = cal.predict_cleavage_result(slow_res, domain=domain)
    assert fast_est["status"] == "calibrated_assay_estimate"
    assert slow_est["status"] == "calibrated_assay_estimate"
    assert 0.0 <= slow_est["cleaved_fraction"] < fast_est["cleaved_fraction"] <= 1.0
    assert fast_est["above_detection_limit"] is True
    assert "whole-peptide depletion" in fast_est["scope_note"]


def test_motif_rules_cannot_be_calibrated_as_probabilities():
    obs = _dpp4_observations()
    with pytest.raises(ValueError, match="motif_rule strictness"):
        fit_bond_cleavage_calibration(obs, model_name="dpp4-p1-pro-ala", evidence_type="motif_rule")

    cal = fit_bond_cleavage_calibration(obs, model_name="dpp4-qpisa")
    motif_result = get_cleavage_model("dpp4-p1-pro-ala").predict("HAEGTFTSDVSSYLEGQAAKEFIAWLVKGR")
    with pytest.raises(ValueError, match="motif strictness labels"):
        cal.predict_cleavage_result(motif_result)


def test_calibration_abstains_outside_measured_assay_chemistry_length_and_score():
    domain = _dpp4_domain()
    cal = fit_bond_cleavage_calibration(_dpp4_observations(domain), model_name="dpp4-qpisa")

    # Different exposure time or matrix -> abstain!
    other_time = BondAssayDomain(**{**domain.__dict__, "exposure_minutes": 120.0})
    out_time = cal.predict_bond_fraction(
        "HAEGTFTSDVSSYLEGQAAKEFIAWLVKGR", 2, 1.0, domain=other_time
    )
    assert out_time["status"] == "unassessed"
    assert out_time["cleaved_fraction"] is None

    # Modified terminal chemistry -> abstain!
    out_chem = cal.predict_bond_fraction(
        PeptideInput("HAEGTFTSDVSSYLEGQAAKEFIAWLVKGR", n_term="acetylated"), 2, 1.0
    )
    assert out_chem["status"] == "unassessed"
    assert "chemistry" in out_chem["reason"]

    # Length outside calibrated range (28-42) -> abstain!
    out_len = cal.predict_bond_fraction("HAEGTFTSD", 2, 1.0)
    assert out_len["status"] == "unassessed"
    assert "length" in out_len["reason"]

    # Score outside calibrated score range -> abstain!
    out_score = cal.predict_bond_fraction(
        "HAEGTFTSDVSSYLEGQAAKEFIAWLVKGR", 2, cal.max_score + 10.0
    )
    assert out_score["status"] == "unassessed"
    assert "score range" in out_score["reason"]

    # Non-finite score -> abstain!
    out_nan = cal.predict_bond_fraction(
        "HAEGTFTSDVSSYLEGQAAKEFIAWLVKGR", 2, math.nan
    )
    assert out_nan["status"] == "unassessed"


def test_calibration_rejects_missing_non_cuts_mixed_assays_and_conflated_endpoints():
    # Rejects whole-peptide or in-vivo presentation endpoints.
    for bad_endpoint in ("substrate_depletion", "serum_half_life", "antigen_presentation"):
        with pytest.raises(ValueError, match="conflates site cleavage"):
            BondAssayDomain(**{**_dpp4_domain().__dict__, "endpoint": bad_endpoint})

    # Rejects non-active enzyme state.
    with pytest.raises(ValueError, match="enzyme_state='active'"):
        BondAssayDomain(**{**_dpp4_domain().__dict__, "enzyme_state": "unknown"})

    # Rejects positive-only datasets (no observed non-cuts).
    obs = _dpp4_observations()
    with pytest.raises(ValueError, match="observed non-cuts"):
        fit_bond_cleavage_calibration([o for o in obs if o.is_cleaved], model_name="dpp4-qpisa")

    # Rejects pooling observations from different pH/assay domains.
    domain_b = BondAssayDomain(**{**_dpp4_domain().__dict__, "ph": 6.5})
    mixed = list(obs[:-1]) + [
        BondCleavageObservation(
            observation_id=obs[-1].observation_id,
            source=obs[-1].source,
            study=obs[-1].study,
            substrate_family=obs[-1].substrate_family,
            sequence=obs[-1].sequence,
            bond=obs[-1].bond,
            observed_fraction=obs[-1].observed_fraction,
            is_cleaved=obs[-1].is_cleaved,
            predictor_score=obs[-1].predictor_score,
            domain=domain_b,
        )
    ]
    with pytest.raises(ValueError, match="share one exact BondAssayDomain"):
        fit_bond_cleavage_calibration(mixed, model_name="dpp4-qpisa")

    # Rejects single-family dataset (no held-out family validation possible).
    same_family = [
        BondCleavageObservation(**{**o.__dict__, "substrate_family": "one-family"})
        for o in obs
    ]
    with pytest.raises(ValueError, match="at least 2 distinct substrate families"):
        fit_bond_cleavage_calibration(same_family, model_name="dpp4-qpisa")
