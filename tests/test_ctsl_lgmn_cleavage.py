"""Source-linked tests for human CTSL (#514) and pH-scoped LGMN/AEP (#515)."""

import pytest

from mhctools import (
    EnzymePredictor,
    PeptideInput,
    cleavage_models,
    enzymes,
    get_cleavage_model,
    load_cleavage_batch,
    predict_cleavage,
    predict_cleavage_batch,
    write_cleavage_batch,
)


@pytest.mark.parametrize("name,enzyme,uniprot", [
    ("ctsl-p2-aromatic", "CTSL", "P07711"),
    ("lgmn-ph6-asn", "LGMN", "Q99538"),
    ("lgmn-ph4-asn-asp", "LGMN", "Q99538"),
])
def test_ctsl_and_lgmn_motif_rules_require_explicit_active_state(name, enzyme, uniprot):
    rule = get_cleavage_model(name)
    assert rule.model.enzyme == enzyme
    assert rule.model.uniprot == uniprot
    assert rule.model.species == "Homo sapiens"
    assert rule.model.compartments == ("endosome",)
    assert rule.requires_activation is True

    for state in (None, "unknown", "zymogen", "inactive"):
        selected = rule if state is None else get_cleavage_model(name, enzyme_state=state)
        result = selected.predict("GFRENPVVHFFKNIVTPR")
        assert result.unsupported_reason is not None
        assert "explicitly active" in result.unsupported_reason
        assert not result.sites


def test_ctsl_p2_aromatic_is_preferred_and_retains_erratum_and_chemistry_scope():
    rule = get_cleavage_model("ctsl-p2-aromatic", enzyme_state="active")
    assert rule.model.motif_strictness == "preferred"
    assert "https://doi.org/10.1021/pr200621z" in rule.model.references
    assert "https://doi.org/10.1021/pr201080h" in rule.model.references
    assert "https://doi.org/10.15252/embj.201796750" in rule.model.references
    assert "https://pmc.ncbi.nlm.nih.gov/articles/PMC10399199/" in rule.model.references
    assert "DTT" in rule.model.limitations
    assert "NOT an absolute gate" in rule.model.limitations

    # Aromatic P2 (Phe/Tyr/Trp) matches internal P2-P1|P1' bonds.
    for seq in ("GFRA", "GYRK", "GWRG"):
        result = rule.predict(seq)
        matched = [s.bond for s in result.sites if s.match]
        assert matched == [3], seq

    # Non-aromatic P2 sites do not match the aromatic-P2 preference flag.
    for seq in ("GALA", "GVRG", "GDRG"):
        result = rule.predict(seq)
        assert all(not s.match for s in result.sites), seq

    # Protected synthetic peptides (N-acetylated, C-amidated) are accepted;
    # unknown termini and 2-mers abstain cleanly.
    protected = PeptideInput("GFRA", n_term="acetylated", c_term="amidated")
    assert [s.bond for s in rule.predict(protected).sites if s.match] == [3]
    assert rule.predict(PeptideInput("GFRA", n_term="unknown", c_term="unknown")).unsupported_reason
    assert rule.predict("FR").unsupported_reason

    # Tusar 2023 CatL p3/p4 peptides are cleaved experimentally without aromatic P2,
    # showing why aromatic P2 is graded preferred rather than required.
    p3 = PeptideInput("KDLLHPSP", n_term="acetylated", c_term="amidated")
    p4 = PeptideInput("EIDLRNPKGN", n_term="acetylated", c_term="amidated")
    assert all(not s.match for s in rule.predict(p3).sites)
    assert all(not s.match for s in rule.predict(p4).sites)

    obs = get_cleavage_model("ctsl-observed")
    p3_obs = obs.predict(p3)
    assert p3_obs.substrate_observation == "cleavage_reported"
    assert [s.bond for s in p3_obs.sites] == [3, 4]

    p4_obs = obs.predict(p4)
    assert p4_obs.substrate_observation == "cleavage_reported"
    assert [s.bond for s in p4_obs.sites] == [4, 5, 8]

    # Free-terminus form of p3 and unseen sequences abstain without extrapolating.
    assert obs.predict("KDLLHPSP").unsupported_reason is not None
    assert obs.predict("GFRAGFRA").unsupported_reason is not None


def test_lgmn_ph_scoped_rules_separate_ph6_asn_and_ph4_asn_asp():
    ph6 = get_cleavage_model("lgmn-ph6-asn", enzyme_state="active")
    ph4 = get_cleavage_model("lgmn-ph4-asn-asp", enzyme_state="active")

    for rule in (ph6, ph4):
        assert rule.model.motif_strictness == "required"
        assert "https://doi.org/10.15252/embj.201796750" in rule.model.references
        assert "https://pmc.ncbi.nlm.nih.gov/articles/PMC5939596/" in rule.model.references
        assert "https://doi.org/10.1021/acscatal.1c02057" in rule.model.references
        assert "ligation" in rule.model.limitations.lower()
        assert "plant" in rule.model.limitations.lower()

    # Prolegumain activation junction (UniProt Q99538 318-329: KLMNTNDLEESR)
    # has P1-Asn at bonds 4 and 6, and P1-Asp at bond 7.
    junction = "KLMNTNDLEESR"
    assert [s.bond for s in ph6.predict(junction).sites if s.match] == [4, 6]
    assert [s.bond for s in ph4.predict(junction).sites if s.match] == [4, 6, 7]

    # P1-Asp-only sequence is recognized under acidic lysosomal pH (~4.0-4.5)
    # but not under endosomal pH (~5.8-6.0).
    assert [s.bond for s in ph6.predict("GTDA").sites if s.match] == []
    assert [s.bond for s in ph4.predict("GTDA").sites if s.match] == [3]

    # Human MBP(85-99) region (ENPVVHFFKNIVTPR): destructive Asn92 cut is bond 10
    # (FFKN|IVTPR); Asn84-Pro85 (bond 2) is also matched because legumain tolerates P1' Pro.
    mbp = "ENPVVHFFKNIVTPR"
    assert [s.bond for s in ph6.predict(mbp).sites if s.match] == [2, 10]
    assert [s.bond for s in ph4.predict(mbp).sites if s.match] == [2, 10]

    # Unknown termini abstain.
    assert ph6.predict(PeptideInput(mbp, n_term="unknown", c_term="unknown")).unsupported_reason
    assert ph4.predict(PeptideInput(mbp, n_term="unknown", c_term="unknown")).unsupported_reason

    # Exact source lookup preserves pinned hydrolysis bonds without extrapolating.
    obs = get_cleavage_model("lgmn-observed")
    mbp_obs = obs.predict(mbp)
    assert mbp_obs.substrate_observation == "cleavage_reported"
    assert [s.bond for s in mbp_obs.sites] == [10]
    assert [s.bond for s in obs.predict(junction).sites] == [6]
    assert [s.bond for s in obs.predict("AANGG").sites] == [3]
    assert obs.predict("AAAAANAAAA").unsupported_reason is not None
    assert obs.predict(PeptideInput(mbp, n_term="acetylated")).unsupported_reason is not None


def test_multi_rule_activatable_lgmn_and_mixed_batches_work_cleanly(tmp_path):
    # Selecting either LGMN pH rule individually with LGMN=active must succeed
    # (regression for single-rule-per-enzyme overwrite bug in peptidases.py).
    r_ph6 = predict_cleavage("KLMNTNDLEESR", models=["lgmn-ph6-asn"], enzyme_states={"LGMN": "active"})
    assert r_ph6[0].unsupported_reason is None
    assert [s.bond for s in r_ph6[0].sites if s.match] == [4, 6]

    r_ph4 = predict_cleavage("KLMNTNDLEESR", models=["lgmn-ph4-asn-asp"], enzyme_states={"LGMN": "active"})
    assert r_ph4[0].unsupported_reason is None
    assert [s.bond for s in r_ph4[0].sites if s.match] == [4, 6, 7]

    # Mixing activatable motif rules and exact source-reference lookups for the same
    # enzyme passes enzyme_state only to the activatable rules.
    mixed = predict_cleavage(
        "KLMNTNDLEESR",
        models=["lgmn-ph6-asn", "lgmn-ph4-asn-asp", "lgmn-observed"],
        enzyme_states={"LGMN": "active"},
    )
    by_name = {r.model.name: r for r in mixed}
    assert by_name["lgmn-ph6-asn"].unsupported_reason is None
    assert by_name["lgmn-ph4-asn-asp"].unsupported_reason is None
    assert by_name["lgmn-observed"].substrate_observation == "cleavage_reported"

    # EnzymePredictor / enzymes namespace discover both CTSL and LGMN cleanly.
    assert enzymes.CTSL.enzyme == "CTSL"
    assert enzymes.LGMN.enzyme == "LGMN"
    lgmn_preds = EnzymePredictor("LGMN").predict("KLMNTNDLEESR", enzyme_state="active")
    assert set(lgmn_preds.by_model) == {
        "lgmn-ph6-asn", "lgmn-ph4-asn-asp", "lgmn-observed", "merops-lgmn-pwm",
    }
    assert lgmn_preds.by_model["lgmn-observed"].substrate_observation == "cleavage_reported"

    ctsl_preds = EnzymePredictor("CTSL").predict(
        PeptideInput("KDLLHPSP", n_term="acetylated", c_term="amidated"),
        enzyme_state="active",
    )
    assert set(ctsl_preds.by_model) == {"ctsl-p2-aromatic", "ctsl-observed", "merops-ctsl-pwm"}
    assert ctsl_preds.by_model["ctsl-observed"].substrate_observation == "cleavage_reported"

    # Batch API also handles mixed activatable + reference models for CTSL and LGMN.
    report = predict_cleavage_batch(
        inputs=[
            dict(id="mbp", scope="construct", sequence="ENPVVHFFKNIVTPR", n_term="free", c_term="free"),
            dict(id="p3", scope="construct", sequence="KDLLHPSP", n_term="acetylated", c_term="amidated"),
        ],
        scenarios=[
            dict(
                id="apc-endosome",
                context="apc",
                compartments=["endosome"],
                models=[
                    "ctsl-p2-aromatic", "ctsl-observed",
                    "lgmn-ph6-asn", "lgmn-ph4-asn-asp", "lgmn-observed",
                ],
                enzyme_states={"CTSL": "active", "LGMN": "active"},
            ),
        ],
        raise_on_error=True,
    )
    statuses = {(r["input_id"], r["model"]): r["status"] for r in report["assessments"]}
    assert statuses[("mbp", "lgmn-ph6-asn")] == "assessed"
    assert statuses[("mbp", "lgmn-ph4-asn-asp")] == "assessed"
    assert statuses[("mbp", "lgmn-observed")] == "assessed"
    assert statuses[("p3", "ctsl-p2-aromatic")] == "assessed"
    assert statuses[("p3", "ctsl-observed")] == "assessed"
    assert statuses[("mbp", "ctsl-observed")] == "unsupported"

    out_path = tmp_path / "ctsl_lgmn_batch.json"
    write_cleavage_batch(report, out_path)
    assert load_cleavage_batch(out_path) == report

    catalog_names = {m.name for m in cleavage_models()}
    assert {
        "ctsl-p2-aromatic", "ctsl-observed",
        "lgmn-ph6-asn", "lgmn-ph4-asn-asp", "lgmn-observed",
    } <= catalog_names
