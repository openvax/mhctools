"""Source-linked tests for cytosolic peptidases and non-canonical chemistry retention (#334)."""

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
from mhctools._resources import load_json_resource
from mhctools.benchmark import AssayMeasurement, evaluate_benchmark, predict_cleavage_measurements


def test_nrdc_dibasic_rule_and_observed_plk3_cleavage():
    rule = get_cleavage_model("nrdc-dibasic")
    assert rule.model.enzyme == "NRDC"
    assert rule.model.uniprot == "O43847"
    assert rule.model.species == "Homo sapiens"
    assert rule.model.compartments == ("cytosol", "extracellular")
    assert rule.model.motif_strictness == "preferred"
    assert rule.requires_activation is False
    assert "https://doi.org/10.1038/s41467-024-47242-3" in rule.model.references
    assert "https://pubmed.ncbi.nlm.nih.gov/12590613/" in rule.model.references

    # Human Plk3 (Q9H4B4 345-365) WT P21 peptide: Gly353|Arg354 (bond 9, G|RKKK).
    wt_p21 = "AKVTKSLFGRKKKSKNHAQER"
    result = rule.predict(wt_p21)
    assert result.unsupported_reason is None
    assert [s.bond for s in result.sites if s.match] == [9]

    # Non-basic P1 before Arg-Arg also matches; Arg|Arg itself does not match [^RK]|R[KR].
    assert [s.bond for s in rule.predict("AGRRG").sites if s.match] == [2]
    assert [s.bond for s in rule.predict("AKRRG").sites if s.match] == []

    # Mutated P21mt lacks the dibasic pair.
    assert [s.bond for s in rule.predict("AKVTKSLFGMMMMSKNHAQER").sites if s.match] == []

    # Short inputs and modified termini abstain cleanly.
    assert rule.predict("GR").unsupported_reason is not None
    assert rule.predict(PeptideInput(wt_p21, n_term="acetylated")).unsupported_reason is not None

    # Exact-source catalog matches WT P21 at bond 9 and abstains on unseen peptides.
    obs = get_cleavage_model("nrdc-observed")
    obs_result = obs.predict(wt_p21)
    assert obs_result.substrate_observation == "cleavage_reported"
    assert [s.bond for s in obs_result.sites] == [9]
    assert dict(obs_result.conditions)["source_measurement_id"] == "fu2024-nrdc-plk3-p21"
    assert obs.predict("AKVTKSLFGMMMMSKNHAQER").unsupported_reason is not None
    assert obs.predict(PeptideInput(wt_p21, c_term="amidated")).unsupported_reason is not None


def test_ide_is_exact_source_catalog_only_without_spurious_motif_rule():
    ide_models = [m for m in cleavage_models(include_optional=True) if m.enzyme == "IDE"]
    assert [m.name for m in ide_models] == ["ide-observed"]
    assert ide_models[0].evidence == "substrate_reference"
    assert ide_models[0].uniprot == "P14735"
    assert ide_models[0].compartments == ("cytosol", "extracellular")

    obs = get_cleavage_model("ide-observed")
    # Human GLP-1(7-37) (P01275 98-128): IG-1 Ser18-Tyr19 (bond 12) and IG-2 Ala25-Lys26 (bond 19).
    glp1 = "HAEGTFTSDVSSYLEGQAAKEFIAWLVKGRG"
    glp1_result = obs.predict(glp1)
    assert glp1_result.substrate_observation == "cleavage_reported"
    assert [s.bond for s in glp1_result.sites] == [12, 19]
    assert glp1[12:] == "YLEGQAAKEFIAWLVKGRG"
    assert glp1[18:20] == "AK"

    # Human glucagon (P01275 53-81): whole-substrate degradation without inventing a bond.
    glucagon = "HSQGTFTSDYSKYLDSRRAQDFVQWLMNT"
    glucagon_result = obs.predict(glucagon)
    assert glucagon_result.substrate_observation == "cleavage_reported"
    assert not glucagon_result.sites
    assert glucagon_result.unsupported_reason is None

    # Unseen sequences and modified termini abstain.
    assert obs.predict("EVDPIGHLY").unsupported_reason is not None
    assert obs.predict(PeptideInput(glp1, c_term="amidated")).unsupported_reason is not None


def test_lap3_and_blmh_cytosolic_aminopeptidase_rules_and_observations():
    lap3 = get_cleavage_model("lap3-n-terminal")
    assert lap3.model.enzyme == "LAP3"
    assert lap3.model.uniprot == "P28838"
    assert lap3.model.compartments == ("cytosol",)
    assert lap3.model.motif_strictness == "permissive"

    # Beninga 1998 ovalbumin precursor QLESIINFEKL -> bond 1 Q|LESIINFEKL.
    qle = lap3.predict("QLESIINFEKL")
    assert [(s.bond, s.status) for s in qle.sites] == [(1, "matched")]
    # UniProt P28838: LAP3 tolerates Pro at P1 and P1', excludes N-terminal Arg/Lys.
    assert lap3.predict("PPGF").sites[0].status == "matched"
    assert lap3.predict("LPAA").sites[0].status == "matched"
    assert lap3.predict("RPPGF").sites[0].status == "not_matched"
    assert lap3.predict("KSLYNTVATL").sites[0].status == "not_matched"

    lap3_obs = get_cleavage_model("lap3-observed")
    lap3_obs_res = lap3_obs.predict("QLESIINFEKL")
    assert lap3_obs_res.substrate_observation == "cleavage_reported"
    assert [s.bond for s in lap3_obs_res.sites] == [1]
    assert lap3_obs.predict("SIINFEKL").unsupported_reason is not None

    blmh = get_cleavage_model("blmh-n-terminal")
    assert blmh.model.enzyme == "BLMH"
    assert blmh.model.uniprot == "Q13867"
    assert blmh.model.compartments == ("cytosol",)
    assert blmh.model.motif_strictness == "permissive"
    assert "https://pubmed.ncbi.nlm.nih.gov/8639621/" in blmh.model.references

    for seq in ("MGYVYQGL", "LGYVYQGL", "AGYVYQGL"):
        assert blmh.predict(seq).sites[0].status == "matched", seq
    for seq in ("RGYVYQGL", "PGYVYQGL"):
        res = blmh.predict(seq)
        assert res.sites[0].status == "not_matched"
        assert res.unsupported_reason is None


def test_tpp2_npepps_and_thop1_new_source_observations():
    # Balow 1986: human erythrocyte TPP2 cleaves HBA1(17-31) VGAHAGEYGAEALER at bond 3.
    hba = PeptideInput("VGAHAGEYGAEALER", source_sequence_name="HBA1", source_start=17)
    tpp2_rule = get_cleavage_model("tpp2-tripeptidyl").predict(hba)
    assert [(s.bond, s.status) for s in tpp2_rule.sites] == [(3, "matched")]
    tpp2_obs = get_cleavage_model("tpp2-observed").predict(hba)
    assert tpp2_obs.substrate_observation == "cleavage_reported"
    assert [s.bond for s in tpp2_obs.sites] == [3]
    assert tpp2_obs.to_dict()["sites"][0]["source_bond"] == 20

    # Stepping to the next exposed fragment assesses bond 3 locally -> source_bond 23.
    step2 = hba.fragment(3, len(hba.sequence), n_term="free", c_term="free")
    step2_rule = get_cleavage_model("tpp2-tripeptidyl").predict(step2)
    assert step2_rule.sites[0].status == "matched"
    assert step2_rule.to_dict()["sites"][0]["source_bond"] == 23

    # Saric 2001: HeLa bestatin-sensitive PSA/NPEPPS destroys FAPGNYPAL (no pinned bond).
    npepps_obs = get_cleavage_model("npepps-observed").predict("FAPGNYPAL")
    assert npepps_obs.substrate_observation == "cleavage_reported"
    assert not npepps_obs.sites
    assert npepps_obs.unsupported_reason is None
    assert get_cleavage_model("npepps-n-terminal").predict("FAPGNYPAL").sites[0].status == "matched"

    # Saric 2001: HeLa/recombinant THOP1 degrades SIINFEKL; Knight 1995 (Gly-Hyp-Leu)6 is non-cleaved (v3 catalog).
    thop1 = get_cleavage_model("thop1-observed")
    assert thop1.model.version == "3"
    siin = thop1.predict("SIINFEKL")
    assert siin.substrate_observation == "cleavage_reported"
    assert not siin.sites
    assert siin.unsupported_reason is None
    assert dict(siin.conditions)["source_measurement_id"] == "saric2001-thop1-siinfekl"


def test_noncanonical_intracellular_negatives_reproduce_via_proforma_and_motifs_abstain():
    data = load_json_resource("intracellular_cleavage_reference.json")
    measurements = [AssayMeasurement(**m) for m in data["measurements"]]
    predictions = predict_cleavage_measurements(measurements, data["models"])
    report = evaluate_benchmark(measurements, predictions, evaluation="reproduction")

    by_key = {
        (r["measurement"]["measurement_id"], r["model"]): r
        for r in report["records"]
    }
    ghypl6 = by_key[("knight1995-thop1-ghypl6-noncanonical", "thop1-observed")]
    assert ghypl6["measurement"]["chemistry"] == "linear_L_4Hyp_free"
    assert ghypl6["measurement"]["value"] == 0
    assert ghypl6["exclusion"] is None
    assert ghypl6["prediction"]["status"] == "scored"
    assert ghypl6["prediction"]["value"] == 0

    dsa_glp1 = by_key[("zhang2026-ide-dsa-glp1-noncanonical", "ide-observed")]
    assert dsa_glp1["measurement"]["chemistry"] == "linear_Aib8_D_Ser18_D_Ala25_free"
    assert dsa_glp1["measurement"]["value"] == 0
    assert dsa_glp1["exclusion"] is None
    assert dsa_glp1["prediction"]["status"] == "scored"
    assert dsa_glp1["prediction"]["value"] == 0

    # Canonical-only motif rules still abstain on these modified peptidoforms.
    ghypl6_input = PeptideInput.from_proforma("GP[Hydroxyl]L" * 6)
    dsa_input = PeptideInput.from_proforma("HA[Aib]EGTFTSDVSS[D-Ser]YLEGQAA[D-Ala]KEFIAWLVKGRG")
    for rule_name in ("dpp4-qpisa", "nrdc-dibasic", "lap3-n-terminal"):
        rule = get_cleavage_model(rule_name)
        assert rule.predict(ghypl6_input).unsupported_reason is not None
        assert rule.predict(dsa_input).unsupported_reason is not None


def test_cytosolic_peptidases_integrate_with_enzyme_predictor_and_batch(tmp_path):
    for symbol in ("NRDC", "IDE", "LAP3", "BLMH", "TPP2", "NPEPPS"):
        assert getattr(enzymes, symbol).enzyme == symbol

    nrdc_pred = EnzymePredictor("NRDC").predict("AKVTKSLFGRKKKSKNHAQER")
    assert set(nrdc_pred.by_model) == {"nrdc-dibasic", "nrdc-observed"}
    assert [s.bond for s in nrdc_pred.by_model["nrdc-observed"].sites] == [9]

    ide_pred = EnzymePredictor("IDE").predict("HAEGTFTSDVSSYLEGQAAKEFIAWLVKGRG")
    assert set(ide_pred.by_model) == {"ide-observed"}
    assert [s.bond for s in ide_pred.by_model["ide-observed"].sites] == [12, 19]

    lap3_pred = EnzymePredictor("LAP3").predict("QLESIINFEKL")
    assert set(lap3_pred.by_model) == {"lap3-n-terminal", "lap3-observed"}

    blmh_pred = EnzymePredictor("BLMH").predict("MGYVYQGL")
    assert set(blmh_pred.by_model) == {"blmh-n-terminal"}

    # Compartments stay accurate: extracellular includes NRDC and IDE, not LAP3/BLMH.
    extra = {r.model.enzyme for r in predict_cleavage("AKVTKSLFGRKKKSKNHAQER", compartment="extracellular")}
    assert {"NRDC", "IDE"} <= extra
    assert not ({"LAP3", "BLMH"} & extra)

    with pytest.raises(ValueError, match="not annotated"):
        predict_cleavage("QLESIINFEKL", models="lap3-n-terminal", compartment="extracellular")

    report = predict_cleavage_batch(
        inputs=[
            dict(id="plk3", scope="construct", sequence="AKVTKSLFGRKKKSKNHAQER", n_term="free", c_term="free"),
            dict(id="qle", scope="construct", sequence="QLESIINFEKL", n_term="free", c_term="free"),
            dict(id="hba", scope="construct", sequence="VGAHAGEYGAEALER", n_term="free", c_term="free"),
        ],
        scenarios=[
            dict(
                id="cytosolic-trimming",
                context="apc",
                compartments=["cytosol"],
                models=[
                    "nrdc-dibasic", "nrdc-observed",
                    "ide-observed",
                    "lap3-n-terminal", "lap3-observed",
                    "blmh-n-terminal",
                    "tpp2-tripeptidyl", "tpp2-observed",
                    "npepps-observed",
                ],
            ),
        ],
        raise_on_error=True,
    )
    statuses = {(r["input_id"], r["model"]): r["status"] for r in report["assessments"]}
    assert statuses[("plk3", "nrdc-dibasic")] == "assessed"
    assert statuses[("plk3", "nrdc-observed")] == "assessed"
    assert statuses[("qle", "lap3-n-terminal")] == "assessed"
    assert statuses[("qle", "lap3-observed")] == "assessed"
    assert statuses[("hba", "tpp2-tripeptidyl")] == "assessed"
    assert statuses[("hba", "tpp2-observed")] == "assessed"
    assert statuses[("qle", "ide-observed")] == "unsupported"

    out_path = tmp_path / "cytosolic_batch.json"
    write_cleavage_batch(report, out_path)
    assert load_cleavage_batch(out_path) == report
