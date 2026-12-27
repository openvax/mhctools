"""Scientific topology, abstention, and public reporting regressions."""

import json

import pytest

from mhctools import (
    PeptideInput, CleavageResult, cleavage_models, get_cleavage_model,
    motif_rule, predict_cleavage,
)
from mhctools.cli.script import main


def test_public_motif_rule_uses_shared_scientific_contract():
    rule = motif_rule(
        name="source-nep-preference", enzyme="MME",
        references="https://pubmed.ncbi.nlm.nih.gov/2417254/",
        topology="internal", left=".", right="[FILY]",
        assay="Purified human kidney NEP cleavage of substance P",
        limitations="Other contexts may also be cleaved",
        strictness="preferred",
        basis="The reported substance P sites have Phe or Leu after the bond",
        c_chemistry=("free", "amidated"))
    peptide = PeptideInput("RPKPQQFFGLM", c_term="amidated")
    result = rule.predict(peptide)
    assert rule.model.motif_strictness == "preferred"
    assert {s.bond for s in result.sites if s.match} == {6, 7, 9}
    assert all(s.score is None for s in result.sites)
    assert result.to_dict()["model"]["rule"] == ".|[FILY]"
    assert "uniprot" not in result.to_dict()["model"]
    assert CleavageResult.from_dict(result.to_dict()) == result


def test_motif_pattern_mask_is_bond_aligned_and_unassessed_is_not_zero():
    internal = get_cleavage_model("mme-hydrophobic").predict("RPKPQQFFGLM")
    assert internal.pattern_mask == (0, 0, 0, 0, 0, 1, 1, 0, 1, 0)
    assert CleavageResult.from_dict(internal.to_dict()).pattern_mask == internal.pattern_mask

    n_terminal = get_cleavage_model("app2-xp").predict("RPPGFSPFR")
    assert n_terminal.pattern_mask == (1,) + (None,) * 7
    c_terminal = get_cleavage_model("cpn-basic").predict("RPPGFSPFR")
    assert c_terminal.pattern_mask == (None,) * 7 + (1,)

    unsupported = get_cleavage_model("cpn-basic").predict(
        PeptideInput("RPPGFSPFR", c_term="amidated"))
    assert unsupported.unsupported_reason is not None
    assert unsupported.pattern_mask == (None,) * 8


def test_unconstrained_flanks_and_strictness_do_not_change_pattern_matches():
    masks = []
    for strictness in ("required", "preferred", "permissive"):
        rule = motif_rule(
            name="fixture-%s" % strictness, enzyme="fixture",
            references="https://example.org/motif-fixture",
            topology="internal", right="[FILY]", strictness=strictness,
            basis="Fixture grade", assay="Fixture assay",
            limitations="Fixture has no biological claim")
        assert rule.left == "" and rule.model.rule == "|[FILY]"
        masks.append(rule.predict("RPKPQQFFGLM").pattern_mask)
    assert masks == [(0, 0, 0, 0, 0, 1, 1, 0, 1, 0)] * 3

    ungraded = motif_rule(
        name="study-nep-ungraded", enzyme="MME",
        references="https://pubmed.ncbi.nlm.nih.gov/2417254/",
        topology="internal", left=None, right="[FILY]", assay="Purified human NEP",
        limitations="Other bonds can be cleaved")
    assert ungraded.model.motif_strictness is None
    assert ungraded.predict("RPKPQQFFGLM").pattern_mask == masks[0]

    right_unconstrained = motif_rule(
        name="basic-left", enzyme="test", references="https://example.org/source",
        topology="internal", left="[RK]", strictness="permissive",
        basis="Fixture", assay="Fixture", limitations="Fixture")
    assert right_unconstrained.right == ""
    assert right_unconstrained.predict("RAK").pattern_mask == (1, 0)


def test_public_terminal_rule_infers_a_valid_minimum_length():
    rule = motif_rule(
        name="study-ace-terminal", enzyme="ACE",
        references="https://pubmed.ncbi.nlm.nih.gov/2417254/",
        topology="c_terminal", removed=2, left=".", right="..",
        strictness="permissive", basis="ACE removed a terminal dipeptide from neurotensin",
        assay="Purified human renal ACE and neurotensin",
        limitations="Sequence and chloride effects are omitted")
    assert rule.min_length == 3
    assert rule.predict("PYIL").sites[0].bond == 2


@pytest.mark.parametrize("model,sequence,bond", [
    ("cpn-basic", "RPPGFSPFR", 8),  # C-terminal Arg of bradykinin
    ("app2-xp", "RPPGFSPFR", 1),  # first residue, NOT the Pro at position 2
    ("fap-dipeptidyl", "APGAA", 2),
    ("fap-dipeptidyl", "HAEGTFTSD", 2),  # Keane 2011: human FAP removes His-Ala
    ("fap-endo-gp", "TSGPNQ", 4),  # alpha-2-antiplasmin recognition context
    ("enpep-acidic", "DRVYIHPF", 1),  # angiotensin II N-terminal Asp
    ("anpep-ala", "AAGF", 1),
    ("dpp8-xp-xa", "APGAA", 2),
    ("dpp9-xp-xa", "VPYGSFKHV", 2),  # RU1 epitope N-terminal dipeptide
    ("prep-pro", "RPPGFSPFR", 7),
    ("erap2-basic", "RSLYNTVATL", 1),
])
def test_recognition_bonds(model, sequence, bond):
    result = get_cleavage_model(model).predict(PeptideInput(sequence, source_start=20))
    assert result.unsupported_reason is None
    site = next(s for s in result.sites if s.bond == bond)
    assert site.status == "matched"
    assert site.score is None
    assert result.model.evidence == "motif_rule"
    assert result.model.score_units is None
    assert any(s["source_bond"] == 20 + bond for s in result.to_dict()["sites"])


@pytest.mark.parametrize("model,sequence", [
    ("cpn-basic", "RPPGFSPFA"),
    ("app2-xp", "AAPG"),
    ("fap-dipeptidyl", "APPG"),
    ("fap-endo-gp", "TSGPPQ"),
    ("enpep-acidic", "AAGF"),
    ("anpep-ala", "RAGF"),
    ("dpp8-xp-xa", "VPPGSFKHV"),
    ("dpp9-xp-xa", "VPPGSFKHV"),
    ("prep-pro", "AAAA"),
    ("erap2-basic", "ASLYNTVATL"),
])
def test_nonmatches_retain_rule_semantics(model, sequence):
    result = get_cleavage_model(model).predict(sequence)
    assert result.sites
    assert {s.status for s in result.sites} == {"not_matched"}
    assert all(s.score is None for s in result.sites)
    assert result.unsupported_reason is None


def test_blocked_termini_distinguish_endo_and_exo():
    peptide = PeptideInput("GPNQ", n_term="acetylated")
    assert get_cleavage_model("fap-dipeptidyl").predict(peptide).unsupported_reason
    result = get_cleavage_model("fap-endo-gp").predict(peptide)
    assert next(s for s in result.sites if s.bond == 2).status == "matched"
    assert get_cleavage_model("cpn-basic").predict(
        PeptideInput("AARK", c_term="amidated")).unsupported_reason


def test_fap_dipeptidyl_revision_records_ala_evidence():
    model = get_cleavage_model("fap-dipeptidyl").model
    assert model.version == "2"
    assert model.motif_strictness == "preferred"
    assert "10.1111/j.1742-4658.2011.08051.x" in model.references[1]


def test_all_models_abstain_for_unknown_chemistry_and_too_short_input():
    for model in cleavage_models():
        predictor = get_cleavage_model(model.name)
        for peptide in (PeptideInput("AAPRG", n_term="unknown"), PeptideInput("A")):
            result = predictor.predict(peptide)
            assert result.unsupported_reason, model.name
            assert not result.sites


def test_internal_dpp_motif_requires_conditional_fragment():
    peptide = PeptideInput("GGVPYGSFKHV", source_sequence_name="precursor", source_start=5)
    initial = get_cleavage_model("dpp9-xp-xa").predict(peptide)
    assert [(s.bond, s.status) for s in initial.sites] == [(2, "not_matched")]
    fragment = peptide.fragment(2, 11, n_term="free", c_term="free")
    followup = get_cleavage_model("dpp9-xp-xa").predict(fragment)
    assert followup.to_dict()["sites"][0]["source_bond"] == 9
    assert followup.sites[0].status == "matched"


def test_prep_length_scope():
    assert get_cleavage_model("prep-pro").predict("A" * 29 + "PA").unsupported_reason
    assert get_cleavage_model("prep-pro").predict("PAA").unsupported_reason


def test_compartment_filter_and_explicit_selection():
    results = predict_cleavage("VPYGSFKHV", compartment="cytosol")
    assert {r.model.enzyme for r in results} == {
        "DPP8", "DPP9", "PREP", "TPP2", "NPEPPS", "XPNPEP1",
        "THOP1", "NLN", "NRDC", "IDE", "LAP3", "BLMH",
    }
    assert len(predict_cleavage("HAE", models=["dpp4-qpisa", "dpp4-qpisa"])) == 1
    with pytest.raises(ValueError, match="not annotated"):
        predict_cleavage("HAE", models="dpp4-qpisa", compartment="er")
    with pytest.raises(ValueError, match="Unknown compartment"):
        predict_cleavage("HAE", compartment="blood")
    with pytest.raises(ValueError, match="Unknown cleavage model"):
        predict_cleavage("HAE", models="dpp3")


def test_cli_json_preserves_scores_chemistry_and_provenance(capsys, tmp_path):
    main(["cleavage", "--sequence", "HAE", "--model", "dpp4-qpisa",
          "--source-start", "10", "--source-id", "construct"])
    data = json.loads(capsys.readouterr().out)
    result = data["results"][0]
    assert data["schema_version"] == 4
    assert result["sites"][0]["score"] == pytest.approx(2.1694)
    assert result["sites"][0]["source_bond"] == 12
    assert result["model"] == "dpp4-qpisa"
    assert result["peptide"]["n_term"] == "free"
    assert result["peptide"]["c_term"] == "free"
    assert data["models"]["dpp4-qpisa"]["references"]
    path = tmp_path / "evidence.json"
    main(["cleavage", "--sequence", "HAE", "--model", "dpp4-qpisa",
          "--n-term", "acetylated", "--out", str(path)])
    result = json.loads(path.read_text())["results"][0]
    assert result["peptide"]["n_term"] == "acetylated"
    assert result["peptide"].get("source_start", 0) == 0
    assert result["unsupported_reason"]
    assert result["sites"] == []


def test_cli_output_write_failure_has_no_traceback(capsys, tmp_path):
    output = tmp_path / "missing" / "evidence.json"
    with pytest.raises(SystemExit) as raised:
        main([
            "cleavage", "--sequence", "HAE", "--model", "dpp4-qpisa",
            "--out", str(output),
        ])

    assert raised.value.code == 2
    stderr = capsys.readouterr().err
    assert str(output) in stderr
    assert "Traceback" not in stderr
    assert not output.exists()


def test_cli_lists_optional_models_as_table_without_loading_assets(
        capsys, monkeypatch):
    monkeypatch.setenv("ERAMER_HOME", "/does-not-exist")
    main(["cleavage", "--list-models"])
    output = capsys.readouterr().out
    lines = output.splitlines()
    assert lines[0].split() == [
        "NAME", "ENZYME", "COMPARTMENTS", "EVIDENCE", "SCORE", "UNITS"]
    assert len(lines) == 86
    assert "dpp4-qpisa" in output
    assert "dpp4-p1-pro-ala" in output
    assert "dpp4-p1prime-nonpro" in output
    assert "eramer-step" in output
    assert "pepsickle-in-vivo-human-only" in output
    assert "limitations" not in output


def test_cli_lists_optional_models_as_json(capsys, monkeypatch):
    monkeypatch.setenv("ERAMER_HOME", "/does-not-exist")
    main(["cleavage", "--list-models", "--json"])
    data = json.loads(capsys.readouterr().out)
    assert data["schema_version"] == 2
    assert len(data["models"]) == 85
    assert any(m["name"] == "eramer-step" for m in data["models"])
    assert any(m["name"] == "pepsickle-in-vivo-human-only" for m in data["models"])
    assert all("rule" in m for m in data["models"] if m["evidence"] == "motif_rule")
    assert all("score_name" not in m for m in data["models"] if m["evidence"] == "motif_rule")


def test_cli_list_models_can_write_json(capsys, tmp_path):
    output = tmp_path / "models.json"
    main(["cleavage", "--list-models", "--out", str(output)])

    assert capsys.readouterr().out == ""
    assert json.loads(output.read_text())["schema_version"] == 2


@pytest.mark.parametrize("prediction_option", [
    ["--sequence", "HAE"],
    ["--proforma", "GP[Hydroxyl]L"],
    ["--model", "dpp4-qpisa"],
    ["--n-term", "free"],
    ["--c-term", "free"],
    ["--source-id", "protein-1"],
    ["--source-start", "0"],
    ["--enzyme-state", "DPP4=active"],
])
def test_cli_list_models_rejects_every_prediction_option(
        prediction_option, capsys):
    with pytest.raises(SystemExit) as raised:
        main(["cleavage", "--list-models", *prediction_option])

    assert raised.value.code == 2
    assert "--list-models cannot be combined with prediction options" in (
        capsys.readouterr().err)


def test_cli_model_metadata_is_not_repeated_per_result(capsys):
    main(["cleavage", "--sequence", "HAE", "--sequence", "HPE",
          "--model", "dpp4-qpisa"])
    data = json.loads(capsys.readouterr().out)
    assert list(data["models"]) == ["dpp4-qpisa"]
    assert [result["model"] for result in data["results"]] == [
        "dpp4-qpisa", "dpp4-qpisa"]
    assert all(isinstance(result["model"], str) for result in data["results"])


def test_cli_json_rounds_floats_without_converting_them_to_strings():
    from mhctools.cli.cleavage import _round_floats
    rounded = _round_floats({
        "score": -0.004000000000000002,
        "nested": [0.897678376423898],
    })
    assert rounded == {"score": -0.004, "nested": [0.897678]}
    assert isinstance(rounded["score"], float)


@pytest.mark.parametrize("args", [[], ["--sequence", "HAX"],
    ["--sequence", "HAE", "--model", "unknown"],
    ["--list-models", "--sequence", "HAE"]])
def test_cli_invalid_requests_fail(args):
    with pytest.raises(SystemExit) as error:
        main(["cleavage"] + args)
    assert error.value.code == 2


def test_position_track_spans_internal_scan_and_fragment_cascade():
    """Locks in the coordinate contract a downstream tool (e.g. vaxrank)
    needs to overlay cleavage evidence from several models as one track
    indexed by position in a full parent sequence.

    Internal-topology models (here, neprilysin) assess every bond of
    whatever peptide they are given in a single predict() call. Terminal-
    topology models (here, CPN1) only ever assess the CURRENTLY exposed
    end of their input; to ask about an internal position of a longer
    precursor, the caller models that trimming step explicitly via
    ``fragment()`` and reads the result's ``source_bond``, which still maps
    back to the parent's absolute coordinates. Both modes must resolve into
    the same coordinate system so their evidence can share one track.
    """
    parent = PeptideInput("RPPGFSPFRSSRQ", source_sequence_name="precursor")
    track = {}

    def record(result):
        for site in result.to_dict()["sites"]:
            track.setdefault(site["source_bond"], []).append((result.model.name, site["match"]))

    # Mode 1: internal topology scans the whole input directly.
    internal = get_cleavage_model("mme-hydrophobic").predict(parent)
    assert internal.unsupported_reason is None
    assert len(internal.sites) == len(parent.sequence) - 1
    record(internal)
    assert track[4] == [("mme-hydrophobic", 1)]
    assert track[7] == [("mme-hydrophobic", 1)]
    assert track[1] == [("mme-hydrophobic", 0)]

    # Mode 2: terminal topology requires an explicit fragment cascade step.
    # Here, a hypothesized prior trimming exposes residues 10-13 (SSRQ).
    fragment = parent.fragment(9, len(parent.sequence), n_term="free", c_term="free")
    trimmed = get_cleavage_model("cpn-basic").predict(fragment)
    assert trimmed.unsupported_reason is None
    record(trimmed)
    # The fragment's local bond 3 (its own last internal bond) lands on the
    # parent's absolute position 12 -- the same coordinate space as mode 1.
    assert trimmed.sites[0].bond == 3
    assert track[12] == [("mme-hydrophobic", 0), ("cpn-basic", 0)]

    # One combined track, addressable by absolute parent position, carrying
    # evidence from models with entirely different assessment strategies.
    assert set(track) == set(range(1, len(parent.sequence)))


def test_compartment_help_text_matches_the_real_compartment_set(capsys):
    # CLEAVAGE_COMPARTMENTS and the --compartment help text stay static so
    # --help and tab-completion avoid loading the full cleavage catalog. This
    # test fails if any compartment is added or removed without updating them.
    from mhctools.cli.cleavage import CLEAVAGE_COMPARTMENTS
    from mhctools.peptidases import cleavage_compartments, cleavage_models

    real_compartments = {c for m in cleavage_models(include_optional=True) for c in m.compartments}
    assert set(CLEAVAGE_COMPARTMENTS) == real_compartments
    assert set(cleavage_compartments(include_optional=True)) == real_compartments
    assert set(cleavage_compartments(include_optional=False)) == real_compartments

    with pytest.raises(SystemExit):
        main(["cleavage", "--help"])
    help_text = " ".join(capsys.readouterr().out.split())
    marker = "Filter enzyme locations:"
    assert marker in help_text
    listed_text = help_text.split(marker, 1)[1].split("(", 1)[0]
    listed = {token.strip(" ,.") for token in listed_text.split(",")}
    assert listed == real_compartments
