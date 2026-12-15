"""Source-linked tests for human KLKB1 (#518) and neutrophil PRTN3/ELANE/CTSG (#519)."""

import json
from pathlib import Path

import pytest

from mhctools import (
    PeptideInput,
    cleavage_models,
    get_cleavage_model,
    predict_cleavage,
)
from mhctools.cli.benchmark import main as benchmark_main


@pytest.mark.parametrize("name,enzyme,uniprot", [
    ("klkb1-extended", "KLKB1", "P03952"),
    ("prtn3-extended", "PRTN3", "P24158"),
    ("elane-extended", "ELANE", "P08246"),
    ("ctsg-extended", "CTSG", "P08311"),
])
def test_activated_protease_rules_require_explicit_active_state(name, enzyme, uniprot):
    default_rule = get_cleavage_model(name)
    assert default_rule.model.enzyme == enzyme
    assert default_rule.model.uniprot == uniprot
    assert default_rule.model.species == "Homo sapiens"
    assert default_rule.requires_activation is True

    # Never infer enzyme activity from sequence alone.
    unknown_result = default_rule.predict("MISLMKRPPGFSPFRSSRIG")
    assert unknown_result.unsupported_reason is not None
    assert "explicitly active" in unknown_result.unsupported_reason
    assert not unknown_result.sites

    zymogen_result = get_cleavage_model(name, enzyme_state="zymogen").predict("VLLVSEVL")
    assert zymogen_result.unsupported_reason is not None
    assert not zymogen_result.sites


def test_klkb1_recognizes_kininogen_release_and_stays_distinct_from_tissue_klks():
    rule = get_cleavage_model("klkb1-extended", enzyme_state="active")
    assert "KLK1" in rule.model.limitations and "KLK6" in rule.model.limitations
    assert "citrated" in rule.model.limitations.lower()
    assert "contact-activated" in rule.model.limitations.lower()

    # Human HMW kininogen (P01042) segment spanning bradykinin (RPPGFSPFR):
    # bond 15 is PFR|S (P2=F, P1=R -> matched); not every Arg/Lys bond matches.
    kng1 = "MISLMKRPPGFSPFRSSRIG"
    result = rule.predict(kng1)
    matched = [s.bond for s in result.sites if s.match]
    assert matched == [15]
    assert 6 not in matched  # MKR|P has P2=M (illustrating extended rule is not every Arg/Lys)

    # Intact bradykinin (RPPGFSPFR) has no internal KLKB1 match; C-terminal FR has no P1' bond.
    bk_result = rule.predict("RPPGFSPFR")
    assert all(not s.match for s in bk_result.sites)

    # Exact source lookup records both physiological KNG1 cuts and bradykinin non-cleavage.
    obs = get_cleavage_model("klkb1-observed")
    kng1_obs = obs.predict(kng1)
    assert kng1_obs.substrate_observation == "cleavage_reported"
    assert [s.bond for s in kng1_obs.sites] == [6, 15]

    bk_obs = obs.predict("RPPGFSPFR")
    assert bk_obs.substrate_observation == "no_cleavage_detected"
    assert bk_obs.sites == ()

    # Unseen sequences abstain cleanly.
    assert obs.predict("AAAAFRAAAA").unsupported_reason is not None


def test_prtn3_elane_ctsg_extended_rules_distinguish_their_specificities():
    prtn3 = get_cleavage_model("prtn3-extended", enzyme_state="active")
    elane = get_cleavage_model("elane-extended", enzyme_state="active")
    ctsg = get_cleavage_model("ctsg-extended", enzyme_state="active")

    # VLLVSEVL (Fu 2018 consensus): cleaved by ELANE and PRTN3 at bond 4 (V|S), NOT by CTSG.
    assert next(s for s in elane.predict("VLLVSEVL").sites if s.bond == 4).match == 1
    assert next(s for s in prtn3.predict("VLLVSEVL").sites if s.bond == 4).match == 1
    assert next(s for s in ctsg.predict("VLLVSEVL").sites if s.bond == 4).match == 0

    # P1 Ile (VLLISEVL): accepted by ELANE, disfavored by PRTN3 (Fu 2018).
    assert next(s for s in elane.predict("VLLISEVL").sites if s.bond == 4).match == 1
    assert next(s for s in prtn3.predict("VLLISEVL").sites if s.bond == 4).match == 0

    # P1 Thr (VLLTSEVL) and P1' Asp (VLLVDEVL): accepted by PRTN3, rejected by ELANE (Fu 2018).
    assert next(s for s in prtn3.predict("VLLTSEVL").sites if s.bond == 4).match == 1
    assert next(s for s in elane.predict("VLLTSEVL").sites if s.bond == 4).match == 0
    assert next(s for s in prtn3.predict("VLLVDEVL").sites if s.bond == 4).match == 1
    assert next(s for s in elane.predict("VLLVDEVL").sites if s.bond == 4).match == 0

    # CTSG dual specificity (Thorpe 2018): Phe, Leu, and secondary Lys at P1 match;
    # weak Arg (10x lower), Asp, and unfavorable P1' Leu/Arg do not match.
    for seq in ("VLLFSEVL", "VVLFSEVL", "VVLLSEVL", "VVLKSEVL"):
        assert next(s for s in ctsg.predict(seq).sites if s.bond == 4).match == 1, seq
    for seq in ("VVLRSEVL", "VVLDSEVL", "VLLFLEVL", "VLLFREVL"):
        assert next(s for s in ctsg.predict(seq).sites if s.bond == 4).match == 0, seq

    # ELANE does not match aromatic P1 (VLLFSEVL) or polar-flanked Val (GRGGVGGRG).
    assert next(s for s in elane.predict("VLLFSEVL").sites if s.bond == 4).match == 0
    assert next(s for s in elane.predict("GRGGVGGRG").sites if s.bond == 5).match == 0

    # Limitations explicitly preserve SDS/detergent and folded-protein caveats.
    assert "SDS" in prtn3.model.limitations
    assert "Xenopus" in prtn3.model.limitations
    assert "1% SDS" in elane.model.limitations
    assert "lactoferrin" in ctsg.model.limitations.lower()


def test_predict_cleavage_passes_enzyme_states_without_affecting_phagescout():
    results = predict_cleavage(
        PeptideInput("VLLVSEVL"),
        models=["elane-extended", "prtn3-extended", "phagescout-elane-pwm-relaxed-aligned"],
        enzyme_states={"ELANE": "active", "PRTN3": "active"},
    )
    by_name = {r.model.name: r for r in results}
    assert by_name["elane-extended"].unsupported_reason is None
    assert by_name["prtn3-extended"].unsupported_reason is None
    assert by_name["phagescout-elane-pwm-relaxed-aligned"].unsupported_reason is None


def test_inflammatory_benchmark_panel_and_phagescout_overlap_audit(capsys):
    # Verify synthetic 2xTrx linkers have zero overlap with PhageScout's deposited reference proteins.
    phagescout_ref = json.loads(
        (Path(__file__).parent / "data/phagescout_source_reference.json").read_text()
    )
    phagescout_seqs = [p["sequence"] for p in phagescout_ref["proteins"]]
    for linker in ("VLLVSEVL", "VLLFSEVL", "VVLFSEVL", "VVLLSEVL", "VVLKSEVL", "GRGGVGGRG"):
        assert all(linker not in seq for seq in phagescout_seqs)

    benchmark_main(["--reference-cleavage", "inflammatory"])
    report = json.loads(capsys.readouterr().out)
    assert report["evaluation"] == "reproduction"
    assert "KLKB1" in report["dataset_notice"]
    assert "PRTN3" in report["dataset_notice"]

    # Missing whole-matrix/intact-protein domains are explicitly reported as absent (count=0).
    absent = [d for d in report["requested_domains"] if d["measurement_count"] == 0]
    assert len(absent) == 2

    # Motif rules and PhageScout models are both evaluated in their respective native scales.
    models_seen = {g["model"] for g in report["groups"]}
    assert {
        "klkb1-extended", "prtn3-extended", "elane-extended", "ctsg-extended",
        "phagescout-elane-pwm-relaxed-aligned", "phagescout-ctsg-pwm-relaxed-aligned",
    } <= models_seen

    # Every new model is discoverable via cleavage_models().
    catalog_names = {m.name for m in cleavage_models()}
    assert {
        "klkb1-extended", "klkb1-observed",
        "prtn3-extended", "prtn3-observed",
        "elane-extended", "elane-observed",
        "ctsg-extended", "ctsg-observed",
    } <= catalog_names
