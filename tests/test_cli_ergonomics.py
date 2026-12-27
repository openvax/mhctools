"""Tests for CLI discovery, typo hints, and Python cleavage/enzyme API ergonomics."""

import json

import pandas as pd
import pytest

from mhctools import (
    DPP4,
    EnzymePredictor,
    PeptideInput,
    cleavage_compartments,
    cleavage_models,
    enzymes,
    get_cleavage_model,
    predict_cleavage,
)
from mhctools.artifacts import artifact_status
from mhctools.cli.script import main


def test_cleavage_list_compartments_table_and_json(capsys, tmp_path):
    main(["cleavage", "--list-compartments"])
    table = capsys.readouterr().out
    assert "COMPARTMENT" in table
    assert "MODELS" in table
    assert "ENZYMES" in table
    for comp in cleavage_compartments(include_optional=True):
        assert comp in table

    main(["cleavage", "--list-compartments", "--json"])
    payload = json.loads(capsys.readouterr().out)
    assert payload["schema_version"] == 2
    by_comp = {row["compartment"]: row for row in payload["compartments"]}
    assert set(by_comp) == set(cleavage_compartments(include_optional=True))
    assert by_comp["endosome"]["model_count"] == len(
        cleavage_models(include_optional=True, compartment="endosome")
    )
    assert by_comp["endosome"]["default_model_count"] == len(
        cleavage_models(include_optional=False, compartment="endosome")
    )
    assert "CTSL" in by_comp["endosome"]["enzymes"]
    assert "LGMN" in by_comp["endosome"]["enzymes"]
    assert "ERAP1" in by_comp["er"]["enzymes"]

    out_path = tmp_path / "compartments.json"
    main(["cleavage", "--list-compartments", "--out", str(out_path)])
    assert capsys.readouterr().out == ""
    assert json.loads(out_path.read_text(encoding="utf-8")) == payload


@pytest.mark.parametrize("bad_args", [
    ["--list-compartments", "--list-models"],
    ["--list-compartments", "--compartment", "serum"],
    ["--list-compartments", "--enzyme", "F2"],
    ["--list-compartments", "--sequence", "HAEGTFTSD"],
])
def test_cleavage_list_compartments_rejects_conflicting_flags(bad_args, capsys):
    with pytest.raises(SystemExit) as raised:
        main(["cleavage", *bad_args])
    assert raised.value.code == 2
    assert capsys.readouterr().err


def test_cleavage_list_models_filters_by_compartment_and_enzyme(capsys):
    main(["cleavage", "--list-models", "--compartment", "endosome", "--json"])
    endosome_models = json.loads(capsys.readouterr().out)["models"]
    assert endosome_models
    assert all("endosome" in m["compartments"] for m in endosome_models)
    assert any(m["name"] == "merops-ctsl-pwm" for m in endosome_models)

    main(["cleavage", "--list-models", "--enzyme", "f2", "--json"])
    f2_models = json.loads(capsys.readouterr().out)["models"]
    assert {m["name"] for m in f2_models} >= {
        "thrombin-p2-pro",
        "thrombin-p3prime-arg",
        "merops-f2-pwm",
        "kretz-f2-pwm",
        "thrombin-observed",
    }
    assert all(m["enzyme"] == "F2" for m in f2_models)

    main([
        "cleavage", "--list-models",
        "--compartment", "plasma",
        "--enzyme", "F2",
        "--enzyme", "KLKB1",
        "--json",
    ])
    combo = json.loads(capsys.readouterr().out)["models"]
    assert {m["enzyme"] for m in combo} == {"F2", "KLKB1"}
    assert all("plasma" in m["compartments"] for m in combo)


def test_cleavage_cli_predict_with_enzyme_filter(capsys):
    main([
        "cleavage",
        "--sequence", "LTPRGVRL",
        "--enzyme", "f2",
        "--enzyme-state", "F2=active",
    ])
    payload = json.loads(capsys.readouterr().out)
    assert payload["schema_version"] == 4
    assert set(payload["models"]) >= {
        "thrombin-p2-pro",
        "kretz-f2-pwm",
        "merops-f2-pwm",
    }
    assert all(m["enzyme"] == "F2" for m in payload["models"].values())
    by_model = {r["model"]: r for r in payload["results"]}
    assert "unsupported_reason" not in by_model["kretz-f2-pwm"]
    assert len(by_model["kretz-f2-pwm"]["sites"]) == len("LTPRGVRL") - 1


def test_unknown_subcommand_suggests_close_match(capsys):
    with pytest.raises(SystemExit) as raised:
        main(["cleavge", "--sequence", "SIINFEKL"])
    assert raised.value.code == 2
    err = capsys.readouterr().err
    assert "Unknown subcommand 'cleavge'" in err
    assert "Did you mean cleavage" in err


def test_typo_suggestions_across_cli_and_python_apis(capsys):
    with pytest.raises(SystemExit) as raised:
        main(["--predictor", "mhcflury", "--sequence", "SIINFEKL", "--mhc-alleles", "HLA-A*02:01"])
    assert raised.value.code == 2
    assert "Did you mean" in capsys.readouterr().err

    with pytest.raises(ValueError, match="Did you mean dpp4-qpisa"):
        get_cleavage_model("dpp4-qpsa")

    with pytest.raises(ValueError, match="Did you mean cytosol"):
        predict_cleavage("SIINFEKL", compartment="cytsol")

    with pytest.raises(ValueError, match="Did you mean KLKB1"):
        predict_cleavage("SIINFEKL", enzyme="KLKB")

    with pytest.raises(ValueError, match="Did you mean KLKB1"):
        EnzymePredictor("KLKB")

    with pytest.raises(AttributeError, match="Did you mean.*CTSL"):
        _ = enzymes.CTLS

    with pytest.raises(KeyError, match="Did you mean.*CTSL"):
        _ = enzymes["CTLS"]

    with pytest.raises(ValueError, match="Did you mean netmhcpan"):
        artifact_status("netmhcpan40")


def test_cleavage_models_and_predict_cleavage_keyword_filters():
    assert cleavage_compartments() == (
        "cytosol", "endosome", "er", "extracellular", "plasma", "serum"
    )
    pwms = cleavage_models(enzyme="F2", evidence="quantitative_model")
    assert {m.name for m in pwms} == {"kretz-f2-pwm", "merops-f2-pwm"}

    results = predict_cleavage(
        "LTPRGVRL",
        enzyme="f2",
        compartment="plasma",
        enzyme_states={"F2": "active"},
    )
    assert results
    assert all(r.model.enzyme == "F2" for r in results)
    assert all("plasma" in r.model.compartments for r in results)

    # Contradictory explicit model + enzyme selection fails loudly.
    with pytest.raises(ValueError, match="targets enzyme DPP4, not F2"):
        predict_cleavage("HAEGTFTSD", models="dpp4-qpisa", enzyme="F2")

    # Optional-only enzyme without explicit model tells the user what exists.
    with pytest.raises(ValueError, match="eramer-step"):
        predict_cleavage("SIINFEKL", enzyme="ERAP1")

    with pytest.raises(ValueError, match="Did you mean quantitative_model"):
        cleavage_models(evidence="quant_model")


def test_cleavage_result_to_dataframe_preserves_scored_motif_and_unsupported():
    # Scored quantitative PWM
    pwm_result = get_cleavage_model("kretz-f2-pwm", enzyme_state="active").predict("LTPRGVRL")
    pwm_df = pwm_result.to_dataframe()
    assert isinstance(pwm_df, pd.DataFrame)
    assert len(pwm_df) == len("LTPRGVRL") - 1
    assert {
        "peptide", "model", "enzyme", "evidence", "bond", "source_bond",
        "status", "match", "score", "score_name", "score_units",
        "substrate_observation", "unsupported_reason",
    } <= set(pwm_df.columns)
    assert pwm_df["match"].isna().all()
    assert pwm_df["score"].notna().all()
    assert pwm_df.loc[pwm_df["bond"] == 4, "score"].iloc[0] > 0.0

    # Binary motif rule
    motif_result = get_cleavage_model("thrombin-p2-pro", enzyme_state="active").predict("LTPRGVRL")
    motif_df = motif_result.to_dataframe()
    assert motif_df["score"].isna().all()
    assert int(motif_df.loc[motif_df["bond"] == 4, "match"].iloc[0]) == 1

    # Unsupported result still produces one explicit status row
    inactive = get_cleavage_model("kretz-f2-pwm").predict("LTPRGVRL")
    inactive_df = inactive.to_dataframe()
    assert len(inactive_df) == 1
    assert pd.isna(inactive_df["bond"].iloc[0])
    assert "active F2" in inactive_df["unsupported_reason"].iloc[0]

    # Exact ProForma substrate observation
    resistant = PeptideInput.from_proforma("GP[Hydroxyl]L" * 6)
    obs_df = get_cleavage_model("thop1-observed").predict(resistant).to_dataframe()
    assert len(obs_df) == 1
    assert obs_df["substrate_observation"].iloc[0] == "no_cleavage_detected"


def test_enzyme_predictions_to_dataframe_and_enzymes_container_protocol():
    assert len(enzymes) == len(enzymes.list())
    assert len(enzymes) >= 20
    assert "F2" in enzymes
    assert "cathepsin s" in enzymes
    assert "not-an-enzyme" not in enzymes
    assert enzymes["f2"].enzyme == "F2"
    assert enzymes["CTSS"].enzyme == "CTSS"
    assert enzymes["CathepsinS"].enzyme == "CTSS"
    assert list(enzymes) == list(enzymes.list())

    peptide = "HAE" + "G" * 27
    report = DPP4().predict(peptide)
    df = report.to_dataframe()
    assert isinstance(df, pd.DataFrame)
    assert {"quantitative_model", "motif_rule", "assay_estimate"} <= set(df["evidence"])
    site_rows = df[df["evidence"] != "assay_estimate"]
    assay_rows = df[df["evidence"] == "assay_estimate"]
    assert "dpp4-qpisa" in set(site_rows["model"])
    assert "dpp4-p1-pro-ala" in set(site_rows["model"])
    assert len(assay_rows) == 1
    assert 0.0 < float(assay_rows["parent_remaining_fraction"].iloc[0]) < 1.0
    assert pd.isna(assay_rows["score"].iloc[0])
    assert pd.isna(assay_rows["match"].iloc[0])
