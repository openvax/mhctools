# Copyright (c) 2026 Mount Sinai School of Medicine
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0

"""Unit tests for the pure-PyTorch TLStab pMHC class I stability wrapper."""

from __future__ import annotations

import math
from pathlib import Path

import numpy as np
import pytest

from mhctools import (
    AlleleRankTable,
    GpuDevice,
    HardwareProfile,
    Kind,
    RankCalibrator,
    TLStab,
    TLStabResult,
    UnsupportedAllele,
    UnsupportedResidueError,
    artifact_status,
    normalize_tlstab_allele,
    predictor_metadata,
)
from mhctools.cli.args import make_mhc_arg_parser, resolve_predictor
from mhctools.hardware import GIB
from mhctools.tlstab import (
    TLSTAB_AMINO_ACIDS,
    TLSTAB_MAX_HALF_LIFE_HOURS,
    TLSTAB_NUM_FEATURES,
    _create_tlstab_fold,
    _raw_outputs_to_hours,
    build_tlstab_blosum62_lut,
    encode_tlstab_pairs,
    resolve_tlstab_home,
    resolve_tlstab_pseudosequence,
)


def _make_fake_tlstab_home(root: Path, *, num_folds: int = 10) -> Path:
    torch = pytest.importorskip("torch")
    tlstab_dir = root / "TLStab"
    weights_dir = tlstab_dir / "models" / "weights"
    misc_dir = tlstab_dir / "misc"
    weights_dir.mkdir(parents=True)
    misc_dir.mkdir(parents=True)

    (misc_dir / "updated_pseudosequences.csv").write_text(
        "allele,pseudosequence\n"
        "HLA-A*0101,YFAMYQENMAHTDANTLYIIYRDYTWVARVYRGY\n"
        "HLA-A*02:01,YFAMYGEKVAHTHVDTLYVRYHYYTWAVLAYTWY\n"
        "HLA-B*07:02,YYSEYRNIYAQTDESNLYLSYDYYTWAERAYEWY\n"
        "H-2-Kb,YNEYRYQSVAHTVADTLYIRYDYYTWAERAYTWY\n",
        encoding="utf-8",
    )

    for fold in range(1, num_folds + 1):
        model = _create_tlstab_fold(torch)
        with torch.no_grad():
            for param in model.parameters():
                param.zero_()
            # Set tiny deterministic weights so different peptides/alleles yield distinct outputs.
            model.fc1.weight[0, 0] = 0.25
            model.fc1.weight[1, 945] = 0.25
            model.fc1.bias[0] = 0.20 + 0.02 * fold
            model.fc2.weight[0, 0] = 1.0
            model.fc2.weight[0, 1] = 0.5
            model.fc3.weight[0, 0] = 0.5
            model.fc3.bias[0] = 0.15 + 0.01 * fold
        torch.save(model.state_dict(), weights_dir / f"TLStab_{fold}.pt")

    return root


def test_blosum62_lut_and_vectorized_encoding_match_upstream_spec():
    lut = build_tlstab_blosum62_lut()
    assert lut.shape == (21, 21)
    assert lut.dtype == np.float32
    # Every standard column is scaled to [0, 1] with diagonal = 1.0 and X = one-hot index 20.
    assert np.allclose(np.diag(lut[:20, :20]), 1.0)
    assert float(lut[:20, :20].min()) == pytest.approx(0.0)
    assert np.all(lut[20, :20] == 0.0)
    assert np.all(lut[:20, 20] == 0.0)
    assert lut[20, 20] == pytest.approx(1.0)

    pseq = "YFAMYGEKVAHTHVDTLYVRYHYYTWAVLAYTWY"
    aa_codes = {aa: idx for idx, aa in enumerate(TLSTAB_AMINO_ACIDS)}
    aa_codes["X"] = 20

    peptides = ["SIINFEKL", "GILGFVFTL", "ELAGIGILTV", "ACDEFGHIKLMNPQR"]
    encoded = encode_tlstab_pairs(peptides, [pseq] * len(peptides))
    assert encoded.shape == (len(peptides), TLSTAB_NUM_FEATURES)
    assert encoded.dtype == np.float32

    for row_idx, pep in enumerate(peptides):
        x_len = 15 - len(pep)
        if x_len > 0:
            aligned = (
                pep
                + "X" * (x_len + int(math.floor(x_len / 2)))
                + pep
                + "X" * (x_len + int(math.ceil(x_len / 2)))
                + pep
            )
        else:
            aligned = pep * 3
        assert len(aligned) == 45
        expected = np.concatenate([lut[aa_codes[ch]] for ch in aligned + pseq])
        assert np.array_equal(encoded[row_idx], expected)


def test_raw_outputs_to_hours_clamps_bounds_and_avoids_div_by_zero():
    vals = np.array([-0.5, 0.0, 0.5, 0.99, 1.0, 1.5], dtype=np.float64)
    hours = _raw_outputs_to_hours(vals)
    assert hours[0] == 0.0
    assert hours[1] == 0.0
    assert hours[2] == pytest.approx(1.0)  # -1 / log2(0.5) = 1.0 h
    assert hours[3] == pytest.approx(TLSTAB_MAX_HALF_LIFE_HOURS)
    assert hours[4] == pytest.approx(TLSTAB_MAX_HALF_LIFE_HOURS)
    assert hours[5] == pytest.approx(TLSTAB_MAX_HALF_LIFE_HOURS)


def test_normalize_tlstab_allele_and_pseudoseq_resolution(tmp_path):
    assert normalize_tlstab_allele("A0201") == "HLA-A*02:01"
    assert normalize_tlstab_allele("H-2-Kb") == "H2-K*b"
    with pytest.raises(UnsupportedAllele, match="class I"):
        normalize_tlstab_allele("HLA-DRB1*01:01")

    table = {
        "HLA-A*0101": "YFAMYQENMAHTDANTLYIIYRDYTWVARVYRGY",
        "H-2-Kb": "YNEYRYQSVAHTVADTLYIRYDYYTWAERAYTWY",
    }
    assert resolve_tlstab_pseudosequence("HLA-A*01:01", table=table) == (
        "HLA-A*01:01",
        "YFAMYQENMAHTDANTLYIIYRDYTWVARVYRGY",
    )
    assert resolve_tlstab_pseudosequence("H2-Kb", table=table) == (
        "H2-K*b",
        "YNEYRYQSVAHTVADTLYIRYDYYTWAERAYTWY",
    )
    # Explicit override wins over table.
    override_seq = "A" * 34
    assert resolve_tlstab_pseudosequence(
        "HLA-A*01:01", table=table, overrides={"HLA-A*01:01": override_seq}
    ) == ("HLA-A*01:01", override_seq)


def test_tlstab_end_to_end_synthetic_dedup_calibration_and_proteins(tmp_path):
    home = _make_fake_tlstab_home(tmp_path, num_folds=10)
    # Accepts either repo root or TLStab/ subdirectory.
    _, root_dir, _ = resolve_tlstab_home(tlstab_home=home)
    _, sub_dir, _ = resolve_tlstab_home(tlstab_home=home / "TLStab")
    assert root_dir == sub_dir

    cal = RankCalibrator(
        model_name="tlstab",
        rank_grid=(0.0, 50.0, 100.0),
        alleles={
            "HLA-A*02:01": AlleleRankTable((0.0, 50.0, 100.0), (10.0, 1.0, 0.0)),
        },
    )
    pred = TLStab(
        ["HLA-A*02:01", "H-2-Kb", "HLA-A*02:01"],
        folds=(1, 2, 3),
        device="cpu",
        batch_size=2,
        tlstab_home=home,
        rank_calibrator=cal,
    )
    assert pred.alleles == ["HLA-A*02:01", "H2-K*b"]
    assert pred.kind_support() == {
        Kind.pMHC_stability: {"mhc_dependence": "single_allele", "mhc_class": "I"}
    }

    detailed = pred.predict_detailed(["GILGFVFTL", "GILGFVFTL", "ALSKGVHFV"])
    assert isinstance(detailed, TLStabResult)
    assert len(detailed.predictions) == 3
    assert len(detailed.table) == 6
    assert pred.last_qc is detailed.table
    assert detailed.table["n_folds"].tolist() == [3] * 6

    first_a02 = detailed.predictions[0].preds[0]
    assert first_a02.kind == Kind.pMHC_stability
    assert first_a02.score == first_a02.value
    assert first_a02.value is not None and first_a02.value > 0.0
    assert first_a02.percentile_rank is not None
    assert first_a02.measurement_context.unit == "hours"
    assert first_a02.predictor_name == "tlstab"

    # Protein scanning preserves offsets and empty short proteins.
    by_prot = pred.predict_proteins({"M1": "AAALSKGVHFVGGG", "TINY": "AAA"}, peptide_lengths=[9])
    assert by_prot["TINY"] == []
    assert len(by_prot["M1"]) == 6
    assert by_prot["M1"][2].preds[0].offset == 2
    assert by_prot["M1"][2].preds[0].source_sequence_name == "M1"

    # Validation errors on length and non-standard residues.
    with pytest.raises(ValueError, match="8–15"):
        pred.predict(["SHORTPE"])
    with pytest.raises(ValueError, match="8–15"):
        pred.predict(["A" * 16])
    with pytest.raises(UnsupportedResidueError):
        pred.predict(["GILGFVFTX"])


def test_tlstab_multi_gpu_sharding_and_cli_registration(tmp_path, monkeypatch):
    home = _make_fake_tlstab_home(tmp_path, num_folds=10)
    dual_gpu_hw = HardwareProfile(
        cuda_devices=(
            GpuDevice(0, "L4", 24 * GIB, 22 * GIB),
            GpuDevice(1, "L4", 24 * GIB, 22 * GIB),
        ),
        mps_available=False,
        cpu_count=16,
        host_ram_bytes=64 * GIB,
        docker_available=False,
    )
    monkeypatch.setattr("mhctools.hardware.detect_hardware", lambda **kw: dual_gpu_hw)

    pred = TLStab(["HLA-A*02:01"], folds=(1, 2), num_workers=2, tlstab_home=home)
    assert pred.execution_plan.devices == ("cuda:0", "cuda:1")
    seen: list[tuple[str, int]] = []

    def fake_on_dev(unique_pairs, dev):
        seen.append((dev, len(unique_pairs)))
        return [(2.5, 0.1)] * len(unique_pairs)

    monkeypatch.setattr(pred, "_predict_raw_on_device", fake_on_dev)
    peps = ["GILGFVFTL", "ALSKGVHFV", "NLVPMVATV", "SIINFEKLL", "YLQPRTFLL", "FLAFVVFLL"]
    out = pred.predict(peps)
    assert len(out) == len(peps)
    assert {dev for dev, _ in seen} == {"cuda:0", "cuda:1"}
    assert sum(n for _, n in seen) == len(peps)

    # CLI, metadata, and artifact registration checks.
    assert resolve_predictor("tlstab")._resolve() is TLStab
    parser = make_mhc_arg_parser()
    parsed = parser.parse_args(["--predictor", "tlstab", "--mhc-alleles", "HLA-A*02:01"])
    assert parsed.mhc_predictor == [["tlstab"]]
    meta = predictor_metadata("tlstab")
    assert meta.license_tier == "unlicensed"
    assert meta.mhc_class == "I"
    status = artifact_status("tlstab", data_dir=tmp_path / "empty-cache")
    assert status.status == "missing"
    assert status.fetchable is True
    assert "--accept-license" in status.detail


def test_tlstab_live_parity_against_upstream_reference():
    """Verify live 10-fold predictions match upstream TLStab.py at commit ec58087."""
    status = artifact_status("tlstab")
    if status.status != "ready":
        pytest.skip("tlstab snapshot not fetched locally")
    pred = TLStab(alleles=["HLA-A*01:01", "HLA-A*02:01", "HLA-B*07:02", "H-2-Kb"])
    pairs = [
        ("AGDSGFAAY", "HLA-A*01:01", 0.294655),
        ("LTDEMIAQY", "HLA-A*01:01", 68.967564),
        ("ALSKGVHFV", "HLA-A*02:01", 9.759359),
        ("GILGFVFTL", "HLA-A*02:01", 2.335562),
        ("GILGFVFTL", "HLA-B*07:02", 0.0),
        ("SIINFEKL", "H-2-Kb", 1.166951),
        ("ACDEFGHIKLMNPQR", "HLA-A*02:01", 1.245925),
    ]
    res = pred.predict_pairs([(p, a) for p, a, _ in pairs])
    for (_, _, expected), row in zip(pairs, res, strict=True):
        assert row.stability.value == pytest.approx(expected, abs=1e-3)


def test_tlstab_passes_torch_module_to_inference_autocast(tmp_path, monkeypatch):
    """Regression: TLStab passes (torch, device, precision) to inference_autocast."""
    torch = pytest.importorskip("torch")
    from mhctools import tlstab as tlstab_mod

    home = _make_fake_tlstab_home(tmp_path, num_folds=10)
    seen: list[tuple[object, object, str]] = []
    real_autocast = tlstab_mod.inference_autocast

    def _spy(torch_mod, device, precision=None, **kwargs):
        seen.append((torch_mod, device, precision))
        return real_autocast(torch_mod, device, precision, **kwargs)

    monkeypatch.setattr(tlstab_mod, "inference_autocast", _spy)

    for prec in ("auto", "bf16"):
        pred = TLStab(
            ["HLA-A*02:01"],
            folds=(1, 2),
            device="cpu",
            precision=prec,
            tlstab_home=home,
        )
        (res,) = pred.predict(["GILGFVFTL"])
        assert res.stability is not None and math.isfinite(res.stability.value)

    assert len(seen) == 2
    assert seen[0][0] is torch and seen[0][1] == torch.device("cpu") and seen[0][2] == "auto"
    assert seen[1][0] is torch and seen[1][1] == torch.device("cpu") and seen[1][2] == "bf16"
