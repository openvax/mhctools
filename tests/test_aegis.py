# Copyright (c) 2026 Mount Sinai School of Medicine
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0

"""Unit tests for the pure-PyTorch AEGIS MHC class II predictor wrapper."""

from __future__ import annotations

import io
from pathlib import Path
import tarfile

import pytest

from mhctools import (
    AEGIS,
    AEGISResult,
    Kind,
    RankCalibrator,
    UnsupportedAllele,
    UnsupportedResidueError,
    build_allele_rank_table,
    normalize_aegis_allele,
)
from mhctools.aegis import (
    AEGIS_PSEUDOSEQ_LENGTH,
    CANONICAL_MHCII_PSEUDOSEQUENCES,
    _create_aegis_module,
    resolve_aegis_home,
    resolve_aegis_pseudosequence,
)
from mhctools.artifacts import artifact_status
from mhctools.cli.args import make_mhc_arg_parser, resolve_predictor


def _write_fake_aegis_tree(
        root: Path,
        *,
        variants: tuple[str, ...] = ("iedb_nod",),
        seeds: tuple[int, ...] = (0, 1)) -> Path:
    import torch

    for variant in variants:
        for seed in seeds:
            ckpt_dir = (
                root / "outputs" / "variants"
                / f"seq_mhc-{variant}-4-{seed}" / "checkpoints"
            )
            ckpt_dir.mkdir(parents=True, exist_ok=True)
            torch.manual_seed(100 + seed)
            model = _create_aegis_module(torch)
            torch.save(
                {"state_dict": model.state_dict(), "epoch": 50},
                ckpt_dir / "last.ckpt",
            )
    return root


def _write_fake_aegis_tarball(
        archive_path: Path,
        *,
        variants: tuple[str, ...] = ("iedb_nod",),
        seeds: tuple[int, ...] = (0, 1)) -> Path:
    import torch

    with tarfile.open(archive_path, "w:gz") as tar:
        for variant in variants:
            for seed in seeds:
                torch.manual_seed(200 + seed)
                model = _create_aegis_module(torch)
                buf = io.BytesIO()
                torch.save({"state_dict": model.state_dict(), "epoch": 10}, buf)
                payload = buf.getvalue()
                info = tarfile.TarInfo(
                    f"outputs/variants/seq_mhc-{variant}-4-{seed}/checkpoints/last.ckpt"
                )
                info.size = len(payload)
                tar.addfile(info, io.BytesIO(payload))
    return archive_path


def test_normalize_aegis_allele_and_pseudosequences(tmp_path):
    assert normalize_aegis_allele("HLA-DRB1*01:01") == ("HLA-DRB1*01:01", "DRB1_0101")
    assert normalize_aegis_allele("H2-IAg7") == ("H2-AA*d/AB*g7", "H-2-IAg7")
    assert normalize_aegis_allele("HLA-DQA1*05:01/DQB1*02:01") == (
        "HLA-DQA1*05:01/DQB1*02:01",
        "HLA-DQA10501-DQB10201",
    )
    with pytest.raises(UnsupportedAllele):
        normalize_aegis_allele("HLA-A*02:01")

    for key, pseq in CANONICAL_MHCII_PSEUDOSEQUENCES.items():
        assert len(pseq) == AEGIS_PSEUDOSEQ_LENGTH, key

    # Built-in fallback works for human DR/DP/DQ and NOD mouse H2-IAg7.
    canonical, native, pseq = resolve_aegis_pseudosequence("H2-IAg7")
    assert canonical == "H2-AA*d/AB*g7"
    assert native == "H-2-IAg7"
    assert len(pseq) == AEGIS_PSEUDOSEQ_LENGTH

    # Custom pseudosequence mapping and 2-column file override.
    custom = "A" * AEGIS_PSEUDOSEQ_LENGTH
    _, _, pseq_map = resolve_aegis_pseudosequence(
        "HLA-DRB1*01:01", pseudosequences={"HLA-DRB1*01:01": custom}
    )
    assert pseq_map == custom

    pseq_file = tmp_path / "pseudoseq.dat"
    pseq_file.write_text(f"DRB1_0101\t{'V' * AEGIS_PSEUDOSEQ_LENGTH}\n", encoding="utf-8")
    _, _, pseq_from_file = resolve_aegis_pseudosequence(
        "HLA-DRB1*01:01", pseudosequence_path=pseq_file
    )
    assert pseq_from_file == "V" * AEGIS_PSEUDOSEQ_LENGTH


def test_aegis_validation_and_tarball_extraction(tmp_path):
    home = _write_fake_aegis_tree(tmp_path / "tree", seeds=(0, 1))
    with pytest.raises(ValueError, match="at least one"):
        AEGIS([], aegis_path=home, seeds=(0, 1))
    with pytest.raises(ValueError, match="variant"):
        AEGIS(["HLA-DRB1*01:01"], variant="bad", aegis_path=home, seeds=(0, 1))
    with pytest.raises(ValueError, match="seed"):
        AEGIS(["HLA-DRB1*01:01"], seeds=(9,), aegis_path=home)
    with pytest.raises(ValueError, match="batch_size"):
        AEGIS(["HLA-DRB1*01:01"], batch_size=0, aegis_path=home, seeds=(0, 1))

    pred = AEGIS(["HLA-DRB1*01:01"], aegis_path=home, seeds=(0, 1))
    with pytest.raises(ValueError, match="peptide lengths 9-33"):
        pred.predict(["SHORT"])
    with pytest.raises(UnsupportedResidueError):
        pred.predict(["PKYVKQNTLKXAT"])

    archive = _write_fake_aegis_tarball(
        tmp_path / "aegis_models.tar.gz", variants=("iedb_nod",), seeds=(0, 1)
    )
    extracted, ckpts, identity = resolve_aegis_home(
        aegis_path=archive, data_dir=tmp_path / "cache", variant="iedb_nod", seeds=(0, 1)
    )
    assert extracted.is_dir()
    assert len(ckpts) == 2
    assert identity.model_name == "aegis-iedb_nod"


def test_aegis_predict_pairs_dedup_calibration_and_proteins(tmp_path):
    home = _write_fake_aegis_tree(tmp_path / "tree", seeds=(0, 1))
    table = build_allele_rank_table([0.05, 0.2, 0.5, 0.9])
    calibrator = RankCalibrator(
        model_name="aegis-test",
        rank_grid=table.rank_grid,
        alleles={"HLA-DRB1*01:01": table},
    )
    pred = AEGIS(
        alleles=["HLA-DRB1*01:01", "H2-IAg7"],
        aegis_path=home,
        seeds=(0, 1),
        batch_size=2,
        rank_calibrator=calibrator,
    )
    assert pred.kind_support()[Kind.pMHC_presentation]["mhc_class"] == "II"
    assert pred.predict([]) == []

    # Duplicate peptides preserve order and match identical scores.
    results = pred.predict(["PKYVKQNTLKLAT", "SHLVEALYLVCGERG", "PKYVKQNTLKLAT"])
    assert len(results) == 3
    assert len(results[0].preds) == 2
    assert results[0].preds[0].allele == "HLA-DRB1*01:01"
    assert results[0].preds[1].allele == "H2-AA*d/AB*g7"
    assert results[0].preds[0].score == pytest.approx(results[2].preds[0].score, abs=1e-7)
    assert 0.0 < results[0].preds[0].score < 1.0
    assert results[0].preds[0].percentile_rank == pytest.approx(
        table.score_to_percentile_rank(results[0].preds[0].score)
    )
    assert results[0].preds[1].percentile_rank is None
    assert results[0].preds[0].measurement_context.score_semantics == "presentation_probability"

    detailed = pred.predict_detailed(["PKYVKQNTLKLAT", "SHLVEALYLVCGERG"])
    assert isinstance(detailed, AEGISResult)
    assert len(detailed.table) == 4
    assert set(detailed.table.columns) == {
        "peptide", "allele", "probability", "seed_std",
        "percentile_rank", "variant", "n_seeds",
    }
    assert (detailed.table["n_seeds"] == 2).all()

    df = pred.predict_pairs_dataframe(
        ["PKYVKQNTLKLAT", "SHLVEALYLVCGERG"],
        ["HLA-DRB1*01:01", "H2-IAg7"],
        sample_name="nod",
    )
    assert len(df) == 2
    assert list(df["allele"]) == ["HLA-DRB1*01:01", "H2-AA*d/AB*g7"]

    protein_res = pred.predict_proteins({"INS": "SHLVEALYLVCGERGFFYTP"}, peptide_lengths=[15])
    assert "INS" in protein_res
    assert len(protein_res["INS"]) == 6


def test_aegis_cli_and_artifact_registration(tmp_path):
    assert resolve_predictor("aegis")._resolve() is AEGIS
    parser = make_mhc_arg_parser()
    parsed = parser.parse_args([
        "--mhc-predictor", "aegis",
        "--mhc-alleles", "HLA-DRB1*01:01",
    ])
    assert parsed.mhc_predictor == [["aegis"]]

    status = artifact_status("aegis", data_dir=tmp_path)
    assert status.name == "aegis"
    assert status.status == "missing"
    assert status.fetchable is True
    assert "mhctools fetch aegis" in status.detail


def test_aegis_live_smoke():
    """Live smoke test when the Zenodo 8210867 bundle has been fetched."""
    status = artifact_status("aegis")
    if status.status != "ready":
        pytest.skip("aegis bundle not fetched locally")
    pred = AEGIS(alleles=["HLA-DRB1*01:01", "H2-IAg7"])
    res = pred.predict(["PKYVKQNTLKLAT", "SHLVEALYLVCGERG", "DDDDDDDDDDDDDDD"])
    assert res[0].preds[0].score > res[2].preds[0].score
    assert res[1].preds[1].score > res[2].preds[1].score
