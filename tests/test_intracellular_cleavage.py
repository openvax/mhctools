"""Source-observation, abstention and provenance regressions for intracellular candidates."""

from dataclasses import replace
import json

import pytest

from mhctools import PeptideInput, cleavage_models, get_cleavage_model, predict_cleavage
from mhctools._resources import load_json_resource
from mhctools.benchmark import AssayMeasurement, evaluate_benchmark, predict_cleavage_measurements
from mhctools.cli.script import main


def _panel():
    return load_json_resource("intracellular_cleavage_reference.json")


def test_source_reference_returns_observations_without_extrapolating():
    thop1 = get_cleavage_model("thop1-observed")
    result = thop1.predict(PeptideInput("GPLGPLGPL", source_start=4))
    assert [(s.bond, s.status) for s in result.sites] == [(3, "reported"), (6, "reported")]
    assert result.substrate_observation == "cleavage_reported"
    assert result.model.evidence == "substrate_reference"
    assert [s["source_bond"] for s in result.to_dict()["sites"]] == [7, 10]
    assert dict(result.conditions)["source_measurement_id"] == "knight1995-thop1-gpl3"
    # Bradykinin is cleaved at the Phe-Ser bond, giving RPPGF and SPFR.
    assert [s.bond for s in thop1.predict("RPPGFSPFR").sites] == [5]
    # One residue longer is a different chemical form, so the catalog abstains.
    unseen = thop1.predict("GPLGPLGPLG")
    assert unseen.unsupported_reason and not unseen.sites
    assert unseen.substrate_observation is None
    # Modified termini are a different chemical form too.
    assert thop1.predict(PeptideInput("RPPGFSPFR", n_term="acetylated")).unsupported_reason


def test_reported_non_cleavage_never_becomes_a_site_label():
    nln = get_cleavage_model("nln-observed")
    resistant = nln.predict("YGGFLRRIRPKLK")
    assert resistant.substrate_observation == "no_cleavage_detected"
    assert not resistant.sites
    assert resistant.unsupported_reason is None
    assert [s.bond for s in nln.predict("YGGFLRRI").sites] == [5]
    # Degradation was reported without a bond being pinned down, so no bond is invented.
    degraded = nln.predict("YGGFLRRIR")
    assert degraded.substrate_observation == "cleavage_reported" and not degraded.sites
    lnpep = get_cleavage_model("lnpep-observed")
    assert [s.bond for s in lnpep.predict("KSLYNTVATL").sites] == [1]
    assert lnpep.predict("SLYNTVATL").substrate_observation == "no_cleavage_detected"


def test_georgiadou_irap_resistant_precursor_resolved_via_uniprot():
    # Georgiadou 2010 text, Table I, IEDB epitope 28403, and UniProt O84606
    # residues 100-109 confirm DIRSSVQNKL; the Figure 3F caption's DIRSSQVNKL
    # is a VQ/QV transposition typo (#332).
    catalog = load_json_resource("intracellular_substrate_evidence.json")
    panel = _panel()
    curated = {c["sequence"] for entry in catalog["models"] for c in entry["cases"]}
    curated |= {m["sequence"] for m in panel["measurements"]}
    assert "DIRSSVQNKL" in curated
    assert "DIRSSQVNKL" not in curated
    # The Figure 3F caption typo remains documented in provenance.
    lnpep_entry = next(e for e in catalog["models"] if e["model"]["enzyme"] == "LNPEP")
    assert "DIRSSQVNKL" in lnpep_entry["model"]["limitations"]
    assert "DIRSSQVNKL" in panel["notice"]
    lnpep = get_cleavage_model("lnpep-observed")
    resistant = lnpep.predict("DIRSSVQNKL")
    assert resistant.substrate_observation == "no_cleavage_detected"
    assert not resistant.sites
    assert resistant.unsupported_reason is None
    assert "O84606" in dict(resistant.conditions)["source_typo_note"]
    assert lnpep.predict("DIRSSQVNKL").unsupported_reason


def test_compartments_separate_cytosolic_and_endosomal_enzymes():
    cytosolic = {r.model.enzyme for r in predict_cleavage("VPYGSFKHV", compartment="cytosol")}
    assert {"THOP1", "NLN"} <= cytosolic and "LNPEP" not in cytosolic
    endosomal = predict_cleavage("KSLYNTVATL", compartment="endosome")
    assert {r.model.enzyme for r in endosomal} == {"LNPEP", "Cathepsin B", "Cathepsin S", "Cathepsin H"}
    assert len(endosomal) == 10  # IRAP source lookup plus nine distinct real ITCell profiles.
    assert [s.bond for s in endosomal[0].sites] == [1]
    with pytest.raises(ValueError, match="not annotated"):
        predict_cleavage("KSLYNTVATL", models="thop1-observed", compartment="endosome")


def test_source_observations_refuse_external_validation_claims():
    measurement = next(m for m in _panel()["measurements"]
                       if m["measurement_id"] == "knight1995-thop1-gpl3-bond3")
    held_out = AssayMeasurement(**dict(measurement, split="test",
                                       measurement_id="held-out"))
    prediction = predict_cleavage_measurements([held_out], ["thop1-observed"])[0]
    assert prediction.value is None
    assert "reproduction" in prediction.reason


def test_intracellular_reference_reproduces_every_source_observation():
    data = _panel()
    measurements = [AssayMeasurement(**m) for m in data["measurements"]]
    predictions = predict_cleavage_measurements(measurements, data["models"])
    report = evaluate_benchmark(measurements, predictions, evaluation="reproduction")
    comparable = [r for r in report["records"] if r["exclusion"] is None]
    assert len(measurements) == 43 and len(comparable) == 42
    assert all(r["measurement"]["value"] == r["prediction"]["value"] for r in comparable)
    assert sum(r["measurement"]["value"] == 0 for r in comparable) == 7
    assert all(g["claim"] == "reproduction" for g in report["groups"])
    # Amidated substance P is outside the aminopeptidase P rule's documented input domain.
    amidated = [r for r in report["records"]
                if r["measurement"]["measurement_id"] == "cottrell2000-xpnpep1-substance-p-bond1"
                and r["model"] == "app1-xp"]
    assert len(amidated) == 1 and amidated[0]["exclusion"] == "not_assessed"
    # Whole-substrate labels must stay binary detection calls, not fractional depletion.
    depletion = next(r for r in comparable
                     if r["measurement"]["endpoint"] == "substrate_depletion")
    assert depletion["prediction"]["scale"] == "decision"
    assert "not fractional depletion" in depletion["prediction"]["reason"]


def test_motif_rules_grade_strictness_and_cite_sources():
    graded = {m.name: m.motif_strictness for m in cleavage_models(include_optional=True)
              if m.evidence == "motif_rule"}
    assert graded["tpp2-tripeptidyl"] == "permissive"
    assert graded["npepps-n-terminal"] == "permissive"
    assert graded["app1-xp"] == "required"
    assert graded["mme-hydrophobic"] == "preferred"
    for model in cleavage_models(include_optional=True):
        assert model.references, model.name
        if model.evidence == "motif_rule":
            assert model.motif_strictness in ("required", "preferred", "permissive"), model.name
            assert len(model.strictness_basis) > 40, model.name
        else:
            assert model.motif_strictness is None and model.strictness_basis is None, model.name


def test_intracellular_cli_reports_observations_and_missing_domains(capsys):
    main(["cleavage", "--sequence", "YGGFLRRI", "--model", "nln-observed"])
    prediction_report = json.loads(capsys.readouterr().out)
    result = prediction_report["results"][0]
    assert result["substrate_observation"] == "cleavage_reported"
    assert result["sites"][0]["bond"] == 5
    assert "motif_strictness" not in prediction_report["models"][result["model"]]
    main(["cleavage", "--list-models", "--json"])
    listed = json.loads(capsys.readouterr().out)["models"]
    assert {m["name"] for m in listed} >= {"thop1-observed", "nln-observed", "lnpep-observed"}
    assert all(m["strictness_basis"] for m in listed if m["evidence"] == "motif_rule")
    main(["benchmark", "--reference-cleavage", "intracellular"])
    report = json.loads(capsys.readouterr().out)
    assert report["evaluation"] == "reproduction"
    assert "DIRSSVQNKL" in report["dataset_notice"]
    assert "O84606" in report["dataset_notice"]
    absent = [d for d in report["requested_domains"] if d["measurement_count"] == 0]
    assert {d["requested"]["name"] for d in absent} == {
        "antigen presentation in primary dendritic cells",
        "cleavage measured in cytosol rather than purified enzyme"}


def test_reference_models_abstain_rather_than_reporting_absence():
    for model in cleavage_models():
        if model.evidence != "substrate_reference":
            continue
        predictor = get_cleavage_model(model.name)
        result = predictor.predict("WWWWWWWW")
        assert result.unsupported_reason and not result.sites
        assert result.substrate_observation is None
        with pytest.raises(ValueError, match="Explicit enzyme state"):
            get_cleavage_model(model.name, enzyme_state="active")
    with pytest.raises(ValueError, match="Substrate observations require"):
        replace(get_cleavage_model("thop1-observed").predict("RPPGFSPFR"),
                model=get_cleavage_model("prep-pro").model, sites=())


def test_reserved_condition_keys_are_rejected_with_a_clear_cause():
    from mhctools.substrate_reference import PeptidaseSubstrateReference
    metadata = dict(name="x-fixture", version="1", enzyme="X", uniprot="P00000",
                    species="Homo sapiens", compartments=("cytosol",),
                    evidence="substrate_reference", references=("https://example.org",),
                    assay="a", limitations="l")
    for reserved in ("source", "source_measurement_id"):
        with pytest.raises(ValueError, match="reserved keys"):
            PeptidaseSubstrateReference(metadata, [dict(
                sequence="AAAA", n_term="free", c_term="free",
                conditions={reserved: "collides"}, source="https://example.org",
                source_measurement_id="m1", bonds=[1], interpretation="i",
                substrate_observation="cleavage_reported")])


def test_one_bad_model_name_does_not_abort_the_whole_batch():
    measurement = AssayMeasurement(
        measurement_id="m1", source_measurement_id="m1", source="https://example.org",
        dataset="d", study="s", assay="a", sequence="RPPGFSPFR", chemistry="linear_L_free",
        endpoint="site_cleavage", units="binary", species="Homo sapiens",
        matrix="buffer", value=1, enzyme="XPNPEP1", bond=1)
    predictions = predict_cleavage_measurements(
        [measurement], ["totally-bogus-model-name", "app1-xp"])
    by_model = {p.model: p for p in predictions}
    assert by_model["totally-bogus-model-name"].status == "failed"
    assert "Unknown cleavage model" in by_model["totally-bogus-model-name"].reason
    assert by_model["app1-xp"].status == "scored"
    assert by_model["app1-xp"].value == 1


def test_reference_reason_distinguishes_unpinned_bond_from_no_match():
    # Dynorphin A 1-9 is degraded (cleavage_reported) but the source pins no bond.
    unpinned = AssayMeasurement(
        measurement_id="m2", source_measurement_id="m2", source="https://example.org",
        dataset="d", study="s", assay="a", sequence="YGGFLRRIR", chemistry="linear_L_free",
        endpoint="site_cleavage", units="binary", species="Homo sapiens", matrix="buffer",
        value=1, split="reference", enzyme="NLN", bond=1)
    prediction = predict_cleavage_measurements([unpinned], ["nln-observed"])[0]
    assert prediction.status == "not_assessed"
    assert "without pinning a bond" in prediction.reason
    assert "topology" not in prediction.reason
    # A genuinely unmatched motif-rule bond still gets the topology reason.
    motif = AssayMeasurement(
        measurement_id="m3", source_measurement_id="m3", source="https://example.org",
        dataset="d", study="s", assay="a", sequence="AAAA", chemistry="linear_L_free",
        endpoint="site_cleavage", units="binary", species="Homo sapiens", matrix="buffer",
        value=0, enzyme="XPNPEP1", bond=3)
    motif_prediction = predict_cleavage_measurements([motif], ["app1-xp"])[0]
    assert motif_prediction.reason == "Bond outside model topology"


def test_cleavage_models_rejects_a_duplicate_name():
    import mhctools.peptidases as peptidases_module
    from dataclasses import replace as dc_replace
    original = peptidases_module._RULES
    try:
        collider = dc_replace(original[0])
        collider = dc_replace(collider, model=dc_replace(collider.model, name="thop1-observed"))
        peptidases_module._RULES = original + (collider,)
        with pytest.raises(ValueError, match="Duplicate cleavage model name"):
            peptidases_module.cleavage_models()
    finally:
        peptidases_module._RULES = original


def test_malformed_catalog_case_raises_a_clear_error_not_a_keyerror():
    from mhctools.substrate_reference import PeptidaseSubstrateReference
    metadata = dict(name="x-fixture", version="1", enzyme="X", uniprot="P00000",
                    species="Homo sapiens", compartments=("cytosol",),
                    evidence="substrate_reference", references=("https://example.org",),
                    assay="a", limitations="l")
    complete_case = dict(sequence="AAAA", n_term="free", c_term="free", conditions={},
                         source="https://example.org", source_measurement_id="m1",
                         bonds=[1], interpretation="i", substrate_observation="cleavage_reported")
    for missing_field in complete_case:
        broken = {k: v for k, v in complete_case.items() if k != missing_field}
        with pytest.raises(ValueError, match="missing required fields") as excinfo:
            PeptidaseSubstrateReference(metadata, [broken])
        assert missing_field in str(excinfo.value)
    # A well-formed case still works, proving the loop above isn't vacuous.
    PeptidaseSubstrateReference(metadata, [complete_case])


def test_reference_panel_filenames_are_a_single_source_of_truth():
    from mhctools.cli.benchmark import REFERENCE_PANELS
    from mhctools._resources import load_json_resource
    assert set(REFERENCE_PANELS) == {"starter", "serum", "intracellular", "inflammatory"}
    for choice, filename in REFERENCE_PANELS.items():
        data = load_json_resource(filename)
        assert "measurements" in data and "notice" in data, choice
    with pytest.raises(SystemExit):
        main(["benchmark", "--reference-cleavage", "not-a-real-choice"])


def test_reference_construction_rejects_wrong_evidence_type():
    from mhctools.substrate_reference import PeptidaseSubstrateReference
    metadata = dict(name="x-fixture", version="1", enzyme="X", uniprot="P00000",
                    species="Homo sapiens", compartments=("cytosol",), evidence="motif_rule",
                    references=("https://example.org",), assay="a", limitations="l",
                    motif_strictness="required", strictness_basis="b")
    with pytest.raises(ValueError, match="requires substrate_reference evidence"):
        PeptidaseSubstrateReference(metadata, [])


def test_reference_construction_rejects_a_duplicate_chemical_form():
    from mhctools.substrate_reference import PeptidaseSubstrateReference
    metadata = dict(name="x-fixture", version="1", enzyme="X", uniprot="P00000",
                    species="Homo sapiens", compartments=("cytosol",),
                    evidence="substrate_reference", references=("https://example.org",),
                    assay="a", limitations="l")
    case = dict(sequence="AAAA", n_term="free", c_term="free", conditions={},
               source="https://example.org", source_measurement_id="m1", bonds=[1],
               interpretation="i", substrate_observation="cleavage_reported")
    with pytest.raises(ValueError, match="Conflicting or repeated chemical form"):
        PeptidaseSubstrateReference(metadata, [case, dict(case, source_measurement_id="m2")])


def test_substrate_references_rejects_a_malformed_top_level_entry(monkeypatch):
    from mhctools import substrate_reference as substrate_reference_module
    monkeypatch.setattr(substrate_reference_module, "load_json_resource",
                        lambda name: {"models": [{"cases": []}]})  # missing "model" key
    with pytest.raises(ValueError, match="missing required fields"):
        substrate_reference_module.substrate_references.__wrapped__()


def test_substrate_depletion_abstains_with_the_unmatched_sequence_reason():
    # No curated THOP1 case uses this sequence; the source lookup abstains,
    # and predict_cleavage_measurements must surface that abstention reason
    # rather than inventing "No whole-substrate observation" out of nothing.
    measurement = AssayMeasurement(
        measurement_id="m1", source_measurement_id="m1", source="https://example.org",
        dataset="d", study="s", assay="a", sequence="WWWWWWWWWWWWWWWWWWWW",
        chemistry="linear_L_free", endpoint="substrate_depletion", units="binary",
        species="Homo sapiens", matrix="buffer", value=1, split="reference", enzyme="THOP1")
    prediction = predict_cleavage_measurements([measurement], ["thop1-observed"])[0]
    assert prediction.status == "not_assessed"
    assert "No exact sequence" in prediction.reason


def test_site_cleavage_reason_distinguishes_no_cleavage_from_unpinned_cleavage():
    # A reference case reporting NO cleavage at all must not be described
    # with language implying cleavage happened without a pinned bond.
    resistant = AssayMeasurement(
        measurement_id="m1", source_measurement_id="m1", source="https://example.org",
        dataset="d", study="s", assay="a", sequence="YGGFLRRIRPKLK", chemistry="linear_L_free",
        endpoint="site_cleavage", units="binary", species="Homo sapiens", matrix="buffer",
        value=0, split="reference", enzyme="NLN", bond=1)
    prediction = predict_cleavage_measurements([resistant], ["nln-observed"])[0]
    assert prediction.status == "not_assessed"
    assert prediction.reason == "Source reported no cleavage for this exact sequence"
    assert "without pinning" not in prediction.reason


def test_substrate_depletion_without_an_enzyme_label_gets_an_accurate_reason():
    # AssayMeasurement permits enzyme=None outside the site_cleavage endpoint;
    # that must not be reported the same way as a genuine enzyme mismatch.
    no_enzyme = AssayMeasurement(
        measurement_id="m1", source_measurement_id="m1", source="https://example.org",
        dataset="d", study="s", assay="a", sequence="GPLGPL", chemistry="linear_L_free",
        endpoint="substrate_depletion", units="binary", species="Homo sapiens",
        matrix="buffer", value=1, split="reference")
    prediction = predict_cleavage_measurements([no_enzyme], ["thop1-observed"])[0]
    assert prediction.status == "not_assessed"
    assert prediction.reason == "Measurement has no enzyme label to match against a model"
    # A genuine mismatch still gets the original, distinct reason.
    wrong_enzyme = replace(no_enzyme, measurement_id="m2", enzyme="NLN")
    mismatch = predict_cleavage_measurements([wrong_enzyme], ["thop1-observed"])[0]
    assert mismatch.reason == "Different endpoint or enzyme"


def test_get_cleavage_model_detects_collisions_independently_of_cleavage_models():
    # get_cleavage_model() must never silently first-match a colliding name;
    # it used to only be caught if a caller happened to also call
    # cleavage_models(), which get_cleavage_model() itself never did.
    import mhctools.peptidases as peptidases_module
    from dataclasses import replace as dc_replace
    original = peptidases_module._RULES
    try:
        collider = dc_replace(original[0])
        collider = dc_replace(collider, model=dc_replace(collider.model, name="thop1-observed"))
        peptidases_module._RULES = original + (collider,)
        with pytest.raises(ValueError, match="Duplicate cleavage model name"):
            peptidases_module.get_cleavage_model("thop1-observed")
    finally:
        peptidases_module._RULES = original


def test_eramer_step_collisions_are_caught_too():
    # eramer-step is appended after cleavage_models()'s original dedup check
    # and resolved via its own hardcoded branch in get_cleavage_model(),
    # so a collision with that specific name needed its own coverage.
    import mhctools.peptidases as peptidases_module
    from dataclasses import replace as dc_replace
    original = peptidases_module._RULES
    try:
        collider = dc_replace(original[0])
        collider = dc_replace(collider, model=dc_replace(collider.model, name="eramer-step"))
        peptidases_module._RULES = original + (collider,)
        with pytest.raises(ValueError, match="Duplicate cleavage model name"):
            peptidases_module.get_cleavage_model("eramer-step")
        with pytest.raises(ValueError, match="Duplicate cleavage model name"):
            peptidases_module.cleavage_models(include_optional=True)
    finally:
        peptidases_module._RULES = original


def test_nested_model_metadata_gets_a_clear_error_not_a_raw_typeerror():
    from mhctools.substrate_reference import PeptidaseSubstrateReference
    incomplete = dict(name="x", version="1", enzyme="X", uniprot="P00000",
                      species="Homo sapiens", compartments=("cytosol",),
                      evidence="substrate_reference")  # missing references/assay/limitations
    with pytest.raises(ValueError, match="missing required fields") as excinfo:
        PeptidaseSubstrateReference(incomplete, [])
    for field in ("references", "assay", "limitations"):
        assert field in str(excinfo.value)


def test_predict_cleavage_enzyme_states_is_driven_by_requires_activation():
    # A hypothetical second activation-gated enzyme must be accepted by name
    # without editing predict_cleavage() itself.
    import mhctools.peptidases as peptidases_module
    from dataclasses import replace as dc_replace
    original = peptidases_module._RULES
    npepps = next(r for r in original if r.model.name == "npepps-n-terminal")
    try:
        activated = dc_replace(npepps, requires_activation=True)
        peptidases_module._RULES = tuple(
            activated if r.model.name == "npepps-n-terminal" else r for r in original)
        results = predict_cleavage("MKTAYIAKQ", models="npepps-n-terminal",
                                   enzyme_states={"NPEPPS": "active"})
        assert dict(results[0].conditions) == {"enzyme_state": "active"}
        with pytest.raises(ValueError, match="only supported for enzymes that require activation"):
            predict_cleavage("MKTAYIAKQ", enzyme_states={"BOGUS": "active"})
    finally:
        peptidases_module._RULES = original


def test_cleavage_catalog_caches_until_rules_change():
    import mhctools.peptidases as peptidases_module
    from dataclasses import replace as dc_replace

    first = cleavage_models()
    assert cleavage_models() is first
    assert cleavage_models(include_optional=True) is cleavage_models(include_optional=True)

    original = peptidases_module._RULES
    try:
        extra = dc_replace(
            original[0],
            model=dc_replace(original[0].model, name="custom-test-rule"),
        )
        peptidases_module._RULES = original + (extra,)
        updated = cleavage_models()
        assert updated is not first
        assert any(m.name == "custom-test-rule" for m in updated)
        assert get_cleavage_model("custom-test-rule").model.name == "custom-test-rule"
    finally:
        peptidases_module._RULES = original

    assert all(m.name != "custom-test-rule" for m in cleavage_models())


def test_predict_cleavage_measurements_accepts_one_shot_iterator():
    measurements = [
        AssayMeasurement(**m) for m in _panel()["measurements"][:3]
    ]
    predictions = predict_cleavage_measurements(
        iter(measurements),
        ["thop1-observed", "nln-observed"],
    )
    by_model = {}
    for pred in predictions:
        by_model.setdefault(pred.model, []).append(pred)
    assert set(by_model) == {"thop1-observed", "nln-observed"}
    assert len(by_model["thop1-observed"]) == 3
    assert len(by_model["nln-observed"]) == 3
