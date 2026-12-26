"""Source-linked tests for human thrombin (#516) and human plasmin (#517)."""

import json

import pytest

from mhctools import (
    EnzymePredictor,
    PeptideInput,
    UnsupportedResidueError,
    cleavage_model_requires_activation,
    cleavage_models,
    enzymes,
    get_cleavage_model,
    load_cleavage_batch,
    predict_cleavage,
    predict_cleavage_batch,
    write_cleavage_batch,
)
from mhctools.cli.benchmark import main as benchmark_main


@pytest.mark.parametrize("name,enzyme,uniprot", [
    ("thrombin-p2-pro", "F2", "P00734"),
    ("thrombin-p3prime-arg", "F2", "P00734"),
    ("plasmin-p1-lys-extended", "PLG", "P00747"),
    ("plasmin-p1-arg-extended", "PLG", "P00747"),
])
def test_thrombin_and_plasmin_rules_require_explicit_active_state(name, enzyme, uniprot):
    rule = get_cleavage_model(name)
    assert rule.model.enzyme == enzyme
    assert rule.model.uniprot == uniprot
    assert rule.model.species == "Homo sapiens"
    assert rule.requires_activation is True
    assert cleavage_model_requires_activation(name) is True

    # Never assume active enzyme from zymogen abundance or sequence alone.
    unknown_result = rule.predict("LTPRGVRL")
    assert unknown_result.unsupported_reason is not None
    assert "explicitly active" in unknown_result.unsupported_reason
    assert not unknown_result.sites

    for state in ("zymogen", "inactive"):
        inactive_result = get_cleavage_model(name, enzyme_state=state).predict("LTPRGVRL")
        assert inactive_result.unsupported_reason is not None
        assert not inactive_result.sites


def test_thrombin_and_plasmin_source_references_do_not_require_activation():
    for name, enzyme, uniprot in (
        ("thrombin-observed", "F2", "P00734"),
        ("plasmin-observed", "PLG", "P00747"),
    ):
        ref = get_cleavage_model(name)
        assert ref.model.enzyme == enzyme
        assert ref.model.uniprot == uniprot
        assert ref.model.evidence == "substrate_reference"
        assert cleavage_model_requires_activation(name) is False
        with pytest.raises(ValueError, match="source-reference"):
            get_cleavage_model(name, enzyme_state="active")


def test_thrombin_cooperative_p2_pro_and_p3prime_arg_alternatives():
    p2_pro = get_cleavage_model("thrombin-p2-pro", enzyme_state="active")
    p3_arg = get_cleavage_model("thrombin-p3prime-arg", enzyme_state="active")

    # Gallwitz 2012 Table 2 2x2 cooperativity matrix:
    # Consensus LTPR|GVRL (100%) and P2' Trp LTPR|GWRL (150%) carry BOTH features.
    for seq in ("LTPRGVRL", "LTPRGWRL", "LWPRGVRL"):
        assert next(s for s in p2_pro.predict(seq).sites if s.bond == 4).match == 1, seq
        assert next(s for s in p3_arg.predict(seq).sites if s.bond == 4).match == 1, seq

    # Variant 2 LTPR|GVLL (8%, P2 Pro without P3' Arg): matches p2-pro only.
    assert next(s for s in p2_pro.predict("LTPRGVLL").sites if s.bond == 4).match == 1
    assert next(s for s in p3_arg.predict("LTPRGVLL").sites if s.bond == 4).match == 0

    # Variant 1 LTVR|GVRL (5%, P2 Pro->Val retaining P3' Arg): matches p3prime-arg only.
    assert next(s for s in p2_pro.predict("LTVRGVRL").sites if s.bond == 4).match == 0
    assert next(s for s in p3_arg.predict("LTVRGVRL").sites if s.bond == 4).match == 1

    # Variant 3 LTVR|GVLL (0.3%, 200-400x drop losing both): matches neither.
    assert next(s for s in p2_pro.predict("LTVRGVLL").sites if s.bond == 4).match == 0
    assert next(s for s in p3_arg.predict("LTVRGVLL").sites if s.bond == 4).match == 0

    # Natural non-P2-Pro cooperative P3'-Arg substrates (FGA R35, FGB R44):
    assert next(s for s in p2_pro.predict("GGVRGPRV").sites if s.bond == 4).match == 0
    assert next(s for s in p3_arg.predict("GGVRGPRV").sites if s.bond == 4).match == 1
    assert next(s for s in p2_pro.predict("GFFSARGHRPLDK").sites if s.bond == 6).match == 0
    assert next(s for s in p3_arg.predict("GFFSARGHRPLDK").sites if s.bond == 6).match == 1

    # Natural P2-Pro substrates (PAR-1 R41, FXIII-A R38, Prothrombin R327) and LVPR|GS:
    assert next(s for s in p2_pro.predict("ATLDPRSFLLRNP").sites if s.bond == 6).match == 1
    assert next(s for s in p2_pro.predict("QGVVPRGVNLQEF").sites if s.bond == 6).match == 1
    assert next(s for s in p2_pro.predict("FNPRTFGS").sites if s.bond == 4).match == 1
    assert next(s for s in p2_pro.predict("LVPRGS").sites if s.bond == 4).match == 1

    # Experimentally tested 0% non-matches (Gallwitz 2012 Table 2 & Fig 3E) and P2' Asp:
    for seq, bond in (
        ("LTPRWVRL", 4),
        ("LTPRDVRL", 4),
        ("LTDRGVRL", 4),
        ("LTPRGDRL", 4),
        ("VGLWLDRV", 7),
        ("VVLFSEVL", 4),
        ("VDPRLIDG", 4),  # Protein C R211 (P1' Leu; exosite/thrombomodulin-dependent)
    ):
        assert next(s for s in p2_pro.predict(seq).sites if s.bond == bond).match == 0, seq
        assert next(s for s in p3_arg.predict(seq).sites if s.bond == bond).match == 0, seq

    # Limitations explicitly document prothrombin activation, exosites, and accessibility.
    assert "prothrombin" in p2_pro.model.limitations.lower()
    assert "exosite" in p2_pro.model.limitations.lower()
    assert "accessibility" in p2_pro.model.limitations.lower()
    assert "exosite" in p3_arg.model.limitations.lower()


def test_thrombin_terminal_chemistry_and_length_abstention():
    p2_pro = get_cleavage_model("thrombin-p2-pro", enzyme_state="active")
    p3_arg = get_cleavage_model("thrombin-p3prime-arg", enzyme_state="active")

    # Unsupported lengths abstain cleanly.
    assert p2_pro.predict("PRG").unsupported_reason is not None
    assert p3_arg.predict("PRGV").unsupported_reason is not None

    # Modified termini abstain cleanly rather than extrapolating.
    assert p2_pro.predict(PeptideInput("LTPRGVRL", n_term="acetylated")).unsupported_reason is not None
    assert p3_arg.predict(PeptideInput("LTPRGVRL", c_term="amidated")).unsupported_reason is not None


def test_thrombin_observed_exact_lookup_covers_positives_and_negatives():
    obs = get_cleavage_model("thrombin-observed")

    pos = obs.predict("LTPRGVRL")
    assert pos.substrate_observation == "cleavage_reported"
    assert [s.bond for s in pos.sites] == [4]

    fga = obs.predict("GGVRGPRV")
    assert fga.substrate_observation == "cleavage_reported"
    assert [s.bond for s in fga.sites] == [4]

    for neg_seq in ("LTPRWVRL", "LTPRDVRL", "LTDRGVRL", "VGLWLDRV", "VVLFSEVL"):
        neg = obs.predict(neg_seq)
        assert neg.substrate_observation == "no_cleavage_detected", neg_seq
        assert neg.sites == ()

    # Unseen sequences abstain cleanly.
    assert obs.predict("AAAAPRGSAAAA").unsupported_reason is not None


def test_plasmin_separates_p1_lys_and_p1_arg_without_generic_kr_or_met_substitution():
    p1_lys = get_cleavage_model("plasmin-p1-lys-extended", enzyme_state="active")
    p1_arg = get_cleavage_model("plasmin-p1-arg-extended", enzyme_state="active")

    # P1-Lys extended rule (Backes 2000): P4 [KVIF], P2 [FYW], P1 K.
    for seq in ("KAFKG", "VTYKS", "IQWKA", "FLFKG"):
        assert next(s for s in p1_lys.predict(seq).sites if s.bond == 4).match == 1, seq
        assert next(s for s in p1_arg.predict(seq).sites if s.bond == 4).match == 0, seq

    # Canonical Met must NOT substitute for noncanonical norleucine (Nle) at P4.
    assert next(s for s in p1_lys.predict("MAFKG").sites if s.bond == 4).match == 0

    # Generic Lys/Arg bonds without extended context do NOT match either rule.
    assert next(s for s in p1_lys.predict("AAAAKAAAA").sites if s.bond == 5).match == 0
    assert next(s for s in p1_arg.predict("AAAARAAAA").sites if s.bond == 5).match == 0
    assert next(s for s in p1_lys.predict("KAAKG").sites if s.bond == 4).match == 0

    # P1-Arg extended rule (Gosalia 2006 Table II top 9 + physiological FGB Arg42 GYR|A):
    for tetramer in ("AMFR", "ATFR", "ASFR", "ALFR", "AYFR", "AQFR", "AYYR", "ARFR", "AHFR"):
        seq = tetramer + "G"
        assert next(s for s in p1_arg.predict(seq).sites if s.bond == 4).match == 1, seq
        assert next(s for s in p1_lys.predict(seq).sites if s.bond == 4).match == 0, seq

    # Physiological FGB Arg42-Ala43 (GYR|A) matches plasmin-p1-arg-extended.
    assert next(s for s in p1_arg.predict("ISGGGYRARPAKA").sites if s.bond == 7).match == 1

    # P3 Asp/Glu/Pro (dark in Gosalia 2006 Fig 3A) and PLG autoactivation CPGR|V do NOT match.
    for seq, bond in (
        ("ADFRG", 4),
        ("AEFRG", 4),
        ("APFRG", 4),
        ("MISLMKRPPGFSPFRSSRIG", 15),  # KLKB1 PFR|S has P3=Pro
        ("KKCPGRVVGGCVA", 6),          # Hervio 2000 PLG autoactivation negative
    ):
        assert next(s for s in p1_arg.predict(seq).sites if s.bond == bond).match == 0, seq

    # Noncanonical residue notations are rejected explicitly by PeptideInput.
    with pytest.raises(UnsupportedResidueError):
        PeptideInput("R-M(O2)-Y-R")
    with pytest.raises(UnsupportedResidueError):
        PeptideInput("XFYKG")

    # Limitations document cooperativity, inhibitor Ki separation, and kringle/activation caveats.
    assert "plasminogen" in p1_lys.model.limitations.lower()
    assert "norleucine" in p1_lys.model.limitations.lower()
    assert "cooperativity" in p1_lys.model.limitations.lower()
    assert "ki" in p1_lys.model.limitations.lower()
    assert "alpha-2-antiplasmin" in p1_arg.model.limitations.lower()
    assert "kringle" in p1_arg.model.limitations.lower()


def test_plasmin_observed_exact_lookup_covers_fibrin_cuts_and_plg_negative():
    obs = get_cleavage_model("plasmin-observed")

    fgb_arg42 = obs.predict("ISGGGYRARPAKA")
    assert fgb_arg42.substrate_observation == "cleavage_reported"
    assert [s.bond for s in fgb_arg42.sites] == [7]

    for seq in ("YQKNNKDSHSLTT", "SSANNRDNTYNRV", "YMYLLKDLWQKRQ", "RQKQVKDNENVVN"):
        res = obs.predict(seq)
        assert res.substrate_observation == "cleavage_reported", seq
        assert [s.bond for s in res.sites] == [6]

    plg_neg = obs.predict("KKCPGRVVGGCVA")
    assert plg_neg.substrate_observation == "no_cleavage_detected"
    assert plg_neg.sites == ()

    # Unseen sequences abstain cleanly.
    assert obs.predict("AAAAAMFRGAAAA").unsupported_reason is not None


def test_predict_cleavage_and_batch_handle_coagulation_rules_and_references(tmp_path):
    results = predict_cleavage(
        PeptideInput("LTPRGVRL"),
        models=[
            "thrombin-p2-pro",
            "thrombin-p3prime-arg",
            "thrombin-observed",
            "plasmin-p1-lys-extended",
            "plasmin-p1-arg-extended",
            "plasmin-observed",
        ],
        enzyme_states={"F2": "active", "PLG": "active"},
    )
    by_name = {r.model.name: r for r in results}
    assert by_name["thrombin-p2-pro"].unsupported_reason is None
    assert by_name["thrombin-p3prime-arg"].unsupported_reason is None
    assert by_name["thrombin-observed"].substrate_observation == "cleavage_reported"
    assert by_name["plasmin-p1-lys-extended"].unsupported_reason is None
    assert by_name["plasmin-p1-arg-extended"].unsupported_reason is None
    assert by_name["plasmin-observed"].unsupported_reason is not None

    # EnzymePredictor / enzymes namespace discover F2 (thrombin) and PLG (plasmin).
    assert enzymes.F2.enzyme == "F2"
    assert enzymes.PLG.enzyme == "PLG"
    f2_preds = EnzymePredictor("F2").predict("LTPRGVRL", enzyme_state="active")
    assert set(f2_preds.by_model) == {
        "thrombin-p2-pro",
        "thrombin-p3prime-arg",
        "thrombin-observed",
        "merops-f2-pwm",
        "kretz-f2-pwm",
    }
    plg_preds = EnzymePredictor("PLG").predict("ISGGGYRARPAKA", enzyme_state="active")
    assert set(plg_preds.by_model) == {
        "plasmin-p1-lys-extended", "plasmin-p1-arg-extended", "plasmin-observed", "merops-plg-pwm",
    }

    report = predict_cleavage_batch(
        inputs=[
            dict(id="consensus", scope="construct", sequence="LTPRGVRL", n_term="free", c_term="free"),
            dict(id="fgb", scope="construct", sequence="ISGGGYRARPAKA", n_term="free", c_term="free"),
        ],
        scenarios=[
            dict(
                id="active-coagulation",
                context="extracellular",
                compartments=["plasma"],
                models=[
                    "thrombin-p2-pro",
                    "thrombin-p3prime-arg",
                    "thrombin-observed",
                    "plasmin-p1-lys-extended",
                    "plasmin-p1-arg-extended",
                    "plasmin-observed",
                ],
                enzyme_states={"F2": "active", "PLG": "active"},
            ),
        ],
        raise_on_error=True,
    )
    statuses = {(r["input_id"], r["model"]): r["status"] for r in report["assessments"]}
    assert statuses[("consensus", "thrombin-p2-pro")] == "assessed"
    assert statuses[("consensus", "thrombin-p3prime-arg")] == "assessed"
    assert statuses[("consensus", "thrombin-observed")] == "assessed"
    assert statuses[("fgb", "plasmin-p1-arg-extended")] == "assessed"
    assert statuses[("fgb", "plasmin-observed")] == "assessed"
    assert statuses[("consensus", "plasmin-observed")] == "unsupported"

    out_path = tmp_path / "coagulation_batch.json"
    write_cleavage_batch(report, out_path)
    assert load_cleavage_batch(out_path) == report


def test_coagulation_benchmark_panel_preserves_unsupported_reporters_and_noncanonical(capsys):
    benchmark_main(["--reference-cleavage", "coagulation"])
    report = json.loads(capsys.readouterr().out)
    assert report["evaluation"] == "reproduction"
    assert "thrombin" in report["dataset_notice"].lower()
    assert "plasmin" in report["dataset_notice"].lower()

    # Missing whole-plasma, exosite/cofactor, and intact-loop/kringle domains are explicit.
    absent = [d for d in report["requested_domains"] if d["measurement_count"] == 0]
    assert len(absent) == 3

    # All 6 coagulation/fibrinolysis models appear in the report and default catalog.
    expected_models = {
        "thrombin-p2-pro",
        "thrombin-p3prime-arg",
        "thrombin-observed",
        "plasmin-p1-lys-extended",
        "plasmin-p1-arg-extended",
        "plasmin-observed",
    }
    assert expected_models <= {g["model"] for g in report["groups"]}
    assert expected_models <= {m.name for m in cleavage_models()}

    # Noncanonical M(O2) pNA substrates and ACC fluorogenic reporters remain explicitly
    # unsupported for canonical PeptideInput rather than silently substituting Met.
    unsupported_ids = {
        row["measurement"]["measurement_id"]
        for row in report["records"]
        if row["prediction"] and row["prediction"]["status"] == "unsupported"
    }
    assert {
        "gosalia2006-thrombin-ampr-acc-fluorogenic",
        "gosalia2006-plasmin-amfr-acc-fluorogenic",
        "swedberg2011-plasmin-rmo2yr-pna-noncanonical",
        "swedberg2011-plasmin-fmo2yk-pna-noncanonical",
    } <= unsupported_ids
