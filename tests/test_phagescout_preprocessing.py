"""Tests for PhageScout 18-feature mature-protein preprocessing contract (#521)."""

import json
from pathlib import Path

import numpy as np
import pytest

from mhctools import (
    PHAGESCOUT_CLASSIFIER_FEATURES,
    PhageScoutImputationMedians,
    PhageScoutParentContext,
    extract_phagescout_landscape_features,
    prepare_phagescout_classifier_matrix,
)


REFERENCE = json.loads(
    (Path(__file__).parent / "data/phagescout_source_reference.json").read_text()
)


def _reference_protein(accession="P01009"):
    return next(p for p in REFERENCE["proteins"] if p["accession"] == accession)


def test_parent_context_rejects_short_isolated_peptides_and_mismatched_slices():
    # Isolated vaccine peptide must not be silently normalized as a mature protein.
    with pytest.raises(ValueError, match="below min_parent_length"):
        PhageScoutParentContext("MAACVYTLA", accession="vaccine-peptide")

    prot = _reference_protein("P01009")
    seq = prot["sequence"]
    # Mismatched query peptide or bounds fail loudly.
    with pytest.raises(ValueError, match="does not match parent_sequence"):
        PhageScoutParentContext(seq, accession="P01009", query_peptide="AAAAAAAAA", query_start=10)
    with pytest.raises(ValueError, match="supplied together"):
        PhageScoutParentContext(seq, accession="P01009", query_peptide=seq[10:19])

    # Valid embedded peptide slice preserves parent coordinates.
    ctx = PhageScoutParentContext(
        seq, accession="P01009", source_start=prot["source_start"],
        query_peptide=seq[10:22], query_start=10,
    )
    assert ctx.query_bond_range() == (11, 21)


def test_extract_landscape_reproduces_deposited_raw_and_within_protein_normalizations():
    prot = _reference_protein("P01009")
    expected_rows = prot["expected"]["elastase"]
    source_start = prot["source_start"]
    pep_deseq2 = {
        row["pos"] - source_start: row["pep_deseq2"]
        for row in expected_rows
    }

    ctx = PhageScoutParentContext(
        prot["sequence"],
        accession=prot["accession"],
        source_start=source_start,
    )
    df = extract_phagescout_landscape_features(
        ctx, enzyme="ELANE", pep_deseq2_scores=pep_deseq2
    )
    assert len(df) == len(prot["sequence"]) - 1 == len(expected_rows)
    assert list(df.columns[3:]) == list(PHAGESCOUT_CLASSIFIER_FEATURES)
    assert "pwm_relaxed_aligned_weighted" not in df.columns

    # Exact raw reproduction against deposited reference rows.
    for row in expected_rows:
        bond = row["pos"] - source_start
        actual_row = df.iloc[bond - 1]
        assert int(actual_row["source_bond"]) == row["pos"]
        for feat in (
            "pwm_deseq2", "pwm_relaxed_aligned", "pwm_relaxed_unaligned",
            "pep_relaxed_aligned", "pep_relaxed_unaligned",
        ):
            if row[feat] is None:
                assert np.isnan(actual_row[feat])
            else:
                assert actual_row[feat] == pytest.approx(row[feat], abs=1e-10)

    # Check within-mature-protein min-max [0, 1] and sample-SD (ddof=1) Z-score invariants.
    pwm = df["pwm_relaxed_aligned"].to_numpy()
    pwm_01 = df["pwm_relaxed_aligned_01"].to_numpy()
    pwm_z = df["pwm_relaxed_aligned_z"].to_numpy()
    assert np.nanmin(pwm_01) == pytest.approx(0.0, abs=1e-12)
    assert np.nanmax(pwm_01) == pytest.approx(1.0, abs=1e-12)
    assert np.nanmean(pwm_z) == pytest.approx(0.0, abs=1e-12)
    assert np.nanstd(pwm_z, ddof=1) == pytest.approx(1.0, abs=1e-12)
    assert np.allclose(pwm_01, (pwm - np.nanmin(pwm)) / (np.nanmax(pwm) - np.nanmin(pwm)))

    # Embedded query peptide slice preserves exact mature-protein normalized values!
    sub_ctx = PhageScoutParentContext(
        prot["sequence"],
        accession=prot["accession"],
        source_start=source_start,
        query_peptide=prot["sequence"][20:32],
        query_start=20,
    )
    sub_df = extract_phagescout_landscape_features(
        sub_ctx, enzyme="ELANE", pep_deseq2_scores=pep_deseq2
    )
    assert list(sub_df["bond"]) == list(range(21, 32))
    assert list(sub_df["peptide_bond"]) == list(range(1, 12))
    assert np.allclose(
        sub_df["pwm_relaxed_aligned_z"].to_numpy(),
        df.loc[df["bond"].between(21, 31), "pwm_relaxed_aligned_z"].to_numpy(),
    )


def test_prepare_matrix_refuses_missing_medians_and_supports_complete_or_verified_medians():
    prot = _reference_protein("P01009")
    source_start = prot["source_start"]
    pep_deseq2 = {
        row["pos"] - source_start: row["pep_deseq2"]
        for row in prot["expected"]["elastase"]
    }
    ctx = PhageScoutParentContext(
        prot["sequence"], accession=prot["accession"], source_start=source_start
    )
    df = extract_phagescout_landscape_features(
        ctx, enzyme="ELANE", pep_deseq2_scores=pep_deseq2
    )

    # Sparse rows exist; refusing to invent missing train_medians is mandatory.
    with pytest.raises(ValueError, match="omit train_medians"):
        prepare_phagescout_classifier_matrix(df, enzyme="ELANE", balanced=True)

    # Complete-row mode scores only complete 18-feature rows with zero imputation.
    complete = prepare_phagescout_classifier_matrix(
        df, enzyme="ELANE", balanced=True, allow_complete_rows_only=True
    )
    assert complete["booster_identity"] == "phagescout-elane-phage-balanced"
    assert complete["matrix"].shape[1] == 18
    assert complete["imputation_provenance"] is None
    assert len(complete["row_indices"]) + len(complete["unassessed_row_indices"]) == len(df)
    assert all(v == 0 for v in complete["imputed_counts"].values())
    if complete["matrix"].shape[0] > 0:
        assert np.all(np.isfinite(complete["matrix"]))

    # Explicit verified medians impute sparse NaNs and enforce booster identity matching.
    meds = PhageScoutImputationMedians(
        enzyme="ELANE",
        balanced=True,
        medians={name: 0.25 for name in PHAGESCOUT_CLASSIFIER_FEATURES},
        source_url="https://zenodo.org/records/21387981",
        source_sha256="a" * 64,
        model_version="2026-test-fixture",
    )
    prepared = prepare_phagescout_classifier_matrix(
        df, enzyme="ELANE", balanced=True, imputation_medians=meds
    )
    assert prepared["matrix"].shape == (len(df), 18)
    assert np.all(np.isfinite(prepared["matrix"]))
    assert prepared["unassessed_row_indices"] == []
    assert prepared["imputation_provenance"]["source_sha256"] == "a" * 64
    assert prepared["imputed_counts"]["pep_relaxed_aligned"] > 0

    # Balanced medians cannot be used with the unbalanced booster or with CTSG.
    with pytest.raises(ValueError, match="do not match requested booster"):
        prepare_phagescout_classifier_matrix(
            df, enzyme="ELANE", balanced=False, imputation_medians=meds
        )
    with pytest.raises(ValueError, match="do not match requested booster"):
        prepare_phagescout_classifier_matrix(
            df, enzyme="CTSG", balanced=True, imputation_medians=meds
        )


def test_training_median_file_checks_content_booster_and_native_order(tmp_path):
    import hashlib

    from mhctools.phagescout_preprocessing import PHAGESCOUT_BOOSTERS

    path = tmp_path / "medians.json"
    source = "https://example.org/test-fixture.json"
    # Distinct sentinels exercise column alignment. These are not fitted medians.
    payload = {"enzyme": "CTSG", "balanced": False,
               "booster_sha256": PHAGESCOUT_BOOSTERS["CTSG", False],
               "feature_names": list(PHAGESCOUT_CLASSIFIER_FEATURES),
               "train_medians": list(range(18))}

    def read_file(**changes):
        path.write_text(json.dumps({**payload, **changes}))
        digest = hashlib.sha256(path.read_bytes()).hexdigest()
        return PhageScoutImputationMedians.from_json(path, source_url=source, expected_sha256=digest)

    loaded = read_file()
    assert loaded.medians["pep_relaxed_unaligned_z"] == 17
    assert loaded.model_version.endswith(payload["booster_sha256"])
    path.write_bytes(path.read_bytes() + b" ")
    with pytest.raises(ValueError, match="SHA-256"):
        PhageScoutImputationMedians.from_json(path, source_url=source, expected_sha256=loaded.source_sha256)
    with pytest.raises(ValueError, match="booster digest"):
        read_file(balanced=True)
    with pytest.raises(ValueError, match="booster digest"):
        read_file(enzyme="ELANE")
    with pytest.raises(ValueError, match="order"):
        read_file(feature_names=list(reversed(PHAGESCOUT_CLASSIFIER_FEATURES)))
    with pytest.raises(ValueError, match="all 18"):
        read_file(train_medians=[1.0])
    with pytest.raises(ValueError, match="finite"):
        read_file(train_medians=[None] * 18)


def test_duplicate_and_infinite_features_cannot_be_imputed():
    import pandas as pd

    features = list(PHAGESCOUT_CLASSIFIER_FEATURES)
    duplicate = pd.DataFrame([[0.0] * 19], columns=features + features[:1])
    with pytest.raises(ValueError, match="Duplicate"):
        prepare_phagescout_classifier_matrix(duplicate, enzyme="CTSG", balanced=True)
    frame = duplicate.iloc[:, :18].copy()
    frame.iloc[0, 0] = np.inf
    with pytest.raises(ValueError, match="Infinite"):
        prepare_phagescout_classifier_matrix(
            frame, enzyme="CTSG", balanced=True, allow_complete_rows_only=True)
