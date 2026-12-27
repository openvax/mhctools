"""Tests for CleaveNet CDLA-Permissive-2.0 leakage-audited validation (#476)."""

import json
import math
import os

import pytest

from mhctools import (
    CleaveNet,
    CleaveNetResult,
    CleaveNetScore,
    PeptideInput,
    audit_cleavenet_overlap,
    cleavenet_validation_sequences,
    evaluate_cleavenet_validation,
    load_cleavenet_validation_reference,
)
from mhctools import cleavenet
from mhctools._resources import load_resource_bytes
from mhctools.cleavenet_validation import DATA_SHA256, VALIDATION_COHORTS
from mhctools.cli.script import main
from mhctools.optional_backend import ArtifactIdentity, BackendInventory, BackendSpec


def _fixture_inventory():
    spec = BackendSpec(
        name="cleavenet",
        endpoint=cleavenet.ENDPOINT,
        developed_against="microsoft/cleavenet@" + cleavenet.UPSTREAM_REVISION,
        license="code: MIT; data: CDLA-Permissive-2.0",
        serialization="HDF5 weights",
        entry_point="prediction_only",
        supported_platforms=("macos-arm64-cpu",),
        supported_interpreters=("python3.12",),
    )
    artifact = ArtifactIdentity(
        name="weights/transformer_0/model.h5",
        role="transformer_checkpoint",
        path="/fixture/model.h5",
        sha256="a" * 64,
        size=1024,
        expected_sha256="a" * 64,
        status="verified",
    )
    return BackendInventory(
        spec=spec,
        artifacts=(artifact,),
        settings=(("architecture", "transformer"), ("ensemble_size", "5")),
        inference_status="reproduced",
    )


def test_bundled_cleavenet_validation_reference_checksum_license_and_strata():
    data = load_cleavenet_validation_reference()
    assert data["schema_version"] == 1
    assert data["license"] == "CDLA-Permissive-2.0"
    assert data["upstream_revision"] == cleavenet.UPSTREAM_REVISION
    assert data["reference"] == cleavenet.PAPER
    assert data["training_audit"]["kukreja_train_count"] == 14866
    assert data["training_audit"]["kukreja_test_count"] == 3717
    assert set(data["cohorts"]) == set(VALIDATION_COHORTS)

    license_text = load_resource_bytes("CLEAVENET_DATA_LICENSE.txt").decode("utf-8")
    assert "Community Data License Agreement - Permissive - Version 2.0" in license_text
    assert "Martin-Alonso C" in license_text
    assert "10.1038/s41467-025-67226-1" in license_text
    assert "4dac67defc99ca35d967ddc76eca0fe8b74afdad" in license_text

    bhatia = data["cohorts"]["bhatia_fret_zscore"]
    assert bhatia["same_units_as_prediction"] is True
    assert len(bhatia["substrates"]) == 71
    bhatia_strata = [s["leakage_stratum"] for s in bhatia["substrates"]]
    assert bhatia_strata.count("zero_overlap_external") == 70
    assert bhatia_strata.count("kukreja_train_substring_overlap") == 1
    overlap_row = next(
        s for s in bhatia["substrates"] if s["leakage_stratum"] == "kukreja_train_substring_overlap"
    )
    assert overlap_row["sequence"] == "GGLVPRGSG"
    assert overlap_row["substring_in_kukreja_train"] == ["GGLVPRGSGG"]

    in_vitro = data["cohorts"]["cleavenet_in_vitro_fret_fold_change"]
    assert in_vitro["same_units_as_prediction"] is False
    assert len(in_vitro["substrates"]) == 95
    assert all(s["n_terminal_mod"] == "5FAM-G" for s in in_vitro["substrates"])
    assert all(s["c_terminal_mod"] == "G-K(CPQ2)-PEG2-G-NH2" for s in in_vitro["substrates"])
    inv_strata = [s["leakage_stratum"] for s in in_vitro["substrates"]]
    assert inv_strata.count("kukreja_train_exact") == 11
    assert inv_strata.count("kukreja_test_exact") == 4
    assert inv_strata.count("prospective_model_selected") == 64
    assert inv_strata.count("prospective_baseline") == 16

    # Absent biological domains remain explicit with zero measurements.
    assert len(data["requested_domains"]) == 3
    assert all(d["measurement_count"] == 0 for d in data["requested_domains"])
    assert all(d["evidence"] == "no_evidence_in_supplied_data" for d in data["requested_domains"])


def test_audit_cleavenet_overlap_catches_exact_and_substring_matches():
    audit = audit_cleavenet_overlap(
        ["GGLVPRGSG-", "WMPLGMRAGG", "RMPLGLRAPA", "FMPLNFTASG"],
        training_sequences=["GGLVPRGSGG", "WMPLGMRAGG"],
        test_sequences=["RMPLGLRAPA"],
    )
    assert audit[0]["unpadded_sequence"] == "GGLVPRGSG"
    assert audit[0]["in_training_exact"] is False
    assert audit[0]["substring_in_training"] == ["GGLVPRGSGG"]
    assert audit[0]["has_overlap"] is True

    assert audit[1]["in_training_exact"] is True
    assert audit[1]["has_overlap"] is True

    assert audit[2]["in_test_exact"] is True
    assert audit[2]["has_overlap"] is True

    assert audit[3]["has_overlap"] is False
    assert audit[3]["substring_in_training"] == []

    with pytest.raises(ValueError, match="empty"):
        audit_cleavenet_overlap(["---"], training_sequences=["AAAAAAAAAA"])


def test_cleavenet_validation_sequences_respects_cohorts_and_overlap_filter():
    all_seqs = cleavenet_validation_sequences()
    assert len(all_seqs) == 71 + 95
    assert len(set(all_seqs)) == 166

    clean_seqs = cleavenet_validation_sequences(include_overlapping=False)
    assert len(clean_seqs) == 70 + 80
    assert "GGLVPRGSG" not in clean_seqs
    assert "WMPLGMRAGG" not in clean_seqs
    assert "RMPLGLRAPA" not in clean_seqs

    bhatia_only = cleavenet_validation_sequences("bhatia_fret_zscore", include_overlapping=False)
    assert len(bhatia_only) == 70

    with pytest.raises(ValueError, match="Unknown CleaveNet validation cohort"):
        cleavenet_validation_sequences(["nonexistent"])
    with pytest.raises(ValueError, match="At least one"):
        cleavenet_validation_sequences([])


def test_cleavenet_result_from_dict_round_trip():
    inv = _fixture_inventory()
    scores = tuple(
        CleaveNetScore(enzyme, float(i) * 0.1 - 0.5, 0.05 * (i % 3))
        for i, enzyme in enumerate(cleavenet.ENZYMES)
    )
    res = CleaveNetResult(
        peptide_input=PeptideInput("LRVFL", source_sequence_name="vaccine", source_start=12),
        padded_sequence="--LRVFL---",
        scores=scores,
        inventory=inv,
        cache_key="deadbeef" * 8,
        runtime=(("python", "3.12.6"), ("tensorflow", "2.18.0")),
    )
    round_tripped = CleaveNetResult.from_dict(res.to_dict())
    assert round_tripped == res


def test_evaluate_cleavenet_validation_preserves_native_scales_and_strata():
    data = load_cleavenet_validation_reference()
    inv = _fixture_inventory()

    # Build deterministic CleaveNetResult predictions for Bhatia (exact truth + 0.1 offset)
    # and serialized dicts for in-vitro (monotone transform of mean fold change), intentionally
    # leaving one Bhatia substrate missing so missingness accounting is exercised.
    bhatia_subs = data["cohorts"]["bhatia_fret_zscore"]["substrates"]
    in_vitro_subs = data["cohorts"]["cleavenet_in_vitro_fret_fold_change"]["substrates"]

    results = []
    for sub in bhatia_subs[:-1]:
        scores = tuple(
            CleaveNetScore(
                enzyme,
                float(sub["values"][enzyme]) + 0.1 if enzyme in sub["values"] else 0.0,
                0.2,
            )
            for enzyme in cleavenet.ENZYMES
        )
        results.append(
            CleaveNetResult(
                peptide_input=PeptideInput(sub["sequence"]),
                padded_sequence=sub["padded_sequence"],
                scores=scores,
                inventory=inv,
                cache_key="k-" + sub["substrate_id"],
                runtime=(("tensorflow", "2.18.0"),),
            )
        )

    for sub in in_vitro_subs:
        scores = []
        for enzyme in cleavenet.ENZYMES:
            if enzyme in sub["replicates"]:
                r1, r2 = sub["replicates"][enzyme]
                z = math.log2(max(0.5 * (r1 + r2), 1e-6))
            else:
                z = 0.0
            scores.append({"enzyme": enzyme, "z_score": z, "ensemble_sd": 0.15})
        results.append({
            "peptide_input": {"sequence": sub["sequence"]},
            "scores": scores,
        })

    report = evaluate_cleavenet_validation(results)
    assert report["bundled_data_sha256"] == DATA_SHA256
    assert report["license"] == "CDLA-Permissive-2.0"
    assert len(report["requested_domains"]) == 3

    # Bhatia: same Z-score units -> finite RMSE = 0.1, MAE = 0.1, Spearman = 1.0.
    b_report = report["cohorts"]["bhatia_fret_zscore"]
    b_all = b_report["strata"]["all_substrates"]
    assert b_all["substrate_count"] == 71
    assert b_all["evaluated_count"] == 70
    assert b_all["missing_count"] == 1
    assert b_all["missing_sequences"] == [bhatia_subs[-1]["sequence"]]
    b_zero = b_report["strata"]["zero_overlap"]
    assert b_zero["substrate_count"] == 70
    assert b_zero["evaluated_count"] == 69
    for enzyme in b_report["enzymes"]:
        m = b_zero["by_enzyme"][enzyme]
        assert m["spearman_rho"] == pytest.approx(1.0, abs=1e-9)
        assert m["pearson_r"] == pytest.approx(1.0, abs=1e-9)
        assert m["pearson_target"] == "z_score"
        assert m["rmse"] == pytest.approx(0.1, abs=1e-9)
        assert m["mae"] == pytest.approx(0.1, abs=1e-9)
        assert m["mean_ensemble_sd"] == pytest.approx(0.2, abs=1e-9)

    # In-vitro fold changes: different units -> RMSE/MAE must stay None; replicate Pearson present.
    iv_report = report["cohorts"]["cleavenet_in_vitro_fret_fold_change"]
    assert set(iv_report["strata"]) == {
        "all_substrates",
        "zero_overlap",
        "kukreja_train_exact",
        "kukreja_test_exact",
        "prospective_model_selected",
        "prospective_baseline",
    }
    iv_zero = iv_report["strata"]["zero_overlap"]
    assert iv_zero["substrate_count"] == 80
    assert iv_zero["evaluated_count"] == 80
    for enzyme in iv_report["enzymes"]:
        m = iv_zero["by_enzyme"][enzyme]
        assert m["spearman_rho"] == pytest.approx(1.0, abs=1e-9)
        assert m["pearson_r"] == pytest.approx(1.0, abs=1e-9)
        assert m["pearson_target"] == "log2_mean_fold_change"
        assert m["rmse"] is None
        assert m["mae"] is None
        assert m["replicate_pearson_r"] is not None
        assert -1.0 <= m["replicate_pearson_r"] <= 1.0

    # Conflicting or invalid predictions fail loudly.
    with pytest.raises(ValueError, match="Conflicting"):
        evaluate_cleavenet_validation([
            {"peptide_input": {"sequence": "FMPLNFTASG"}, "scores": [{"enzyme": "MMP1", "z_score": 1.0}]},
            {"peptide_input": {"sequence": "FMPLNFTASG"}, "scores": [{"enzyme": "MMP1", "z_score": 2.0}]},
        ])
    with pytest.raises(ValueError, match="Nonfinite"):
        evaluate_cleavenet_validation({"FMPLNFTASG": {"MMP1": float("nan")}})
    with pytest.raises(ValueError, match="Unknown CleaveNet enzyme"):
        evaluate_cleavenet_validation({"FMPLNFTASG": {"MMP99": 0.5}})


def test_cleavenet_cli_validate_mode(tmp_path, monkeypatch, capsys):
    inv = _fixture_inventory()

    class StubCleaveNet:
        def __init__(self, **kwargs):
            self.kwargs = kwargs

        def predict(self, sequences):
            out = []
            for idx, seq in enumerate(sequences):
                padded = "-" * ((10 - len(seq)) // 2) + seq + "-" * ((11 - len(seq)) // 2)
                scores = tuple(
                    CleaveNetScore(enzyme, float((idx % 7) - 3) + 0.01 * j, 0.1)
                    for j, enzyme in enumerate(cleavenet.ENZYMES)
                )
                out.append(
                    CleaveNetResult(
                        peptide_input=PeptideInput(seq),
                        padded_sequence=padded,
                        scores=scores,
                        inventory=inv,
                        cache_key=f"stub-{idx}",
                        runtime=(("tensorflow", "2.18.0"),),
                    )
                )
            return out

    monkeypatch.setattr(cleavenet, "CleaveNet", StubCleaveNet)
    out_file = tmp_path / "cleavenet_val.json"
    rc = main([
        "cleavenet",
        "--validate",
        "--cohort",
        "bhatia_fret_zscore",
        "--exclude-overlapping",
        "--out",
        str(out_file),
    ])
    assert rc == 0
    assert capsys.readouterr().out == ""
    report = json.loads(out_file.read_text(encoding="utf-8"))
    assert list(report["cohorts"]) == ["bhatia_fret_zscore"]
    strata = report["cohorts"]["bhatia_fret_zscore"]["strata"]
    assert "all_substrates" not in strata
    assert strata["zero_overlap"]["evaluated_count"] == 70
    assert strata["zero_overlap"]["missing_count"] == 0

    with pytest.raises(SystemExit) as err1:
        main(["cleavenet", "--validate", "--windows"])
    assert err1.value.code == 2
    with pytest.raises(SystemExit) as err2:
        main(["cleavenet", "--peptides", "PRVFQLRVFL", "--cohort", "bhatia_fret_zscore"])
    assert err2.value.code == 2


@pytest.mark.requires_external_tool
def test_real_cleavenet_validation_matches_audited_benchmarks():
    if not os.environ.get("CLEAVENET_HOME") or not os.environ.get("CLEAVENET_PYTHON"):
        pytest.skip("Set CLEAVENET_HOME and CLEAVENET_PYTHON to the provisioned runtime")
    model = CleaveNet()
    seqs = cleavenet_validation_sequences()
    results = model.predict(seqs)
    report = evaluate_cleavenet_validation(results)

    bhatia_zero = report["cohorts"]["bhatia_fret_zscore"]["strata"]["zero_overlap"]
    assert bhatia_zero["evaluated_count"] == 70
    assert bhatia_zero["by_enzyme"]["MMP13"]["spearman_rho"] > 0.70
    assert bhatia_zero["mean_spearman_rho"] > 0.55

    inv_zero = report["cohorts"]["cleavenet_in_vitro_fret_fold_change"]["strata"]["zero_overlap"]
    assert inv_zero["evaluated_count"] == 80
    assert inv_zero["mean_spearman_rho"] > 0.70
    inv_base = report["cohorts"]["cleavenet_in_vitro_fret_fold_change"]["strata"]["prospective_baseline"]
    assert inv_base["evaluated_count"] == 16
    assert inv_base["mean_spearman_rho"] > 0.40
