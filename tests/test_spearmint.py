# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#       http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

"""Tests for the pure-PyTorch SPEARMINT / MINT Stage 2 stability wrapper."""

from __future__ import annotations

import json
import math
from pathlib import Path
import struct

import numpy as np
import pytest
import torch

from mhctools import (
    Kind,
    RankCalibrator,
    SPEARMINT,
    SPEARMINT_Stage2,
    TESLAClassifier,
    artifact_status,
    normalize_spearmint_allele,
    predictor_metadata,
)
from mhctools.cli.args import make_mhc_arg_parser, resolve_predictor
from mhctools.spearmint import (
    CANONICAL_SPEARMINT_MHC_SEQUENCES,
    _create_spearmint_module,
    load_safetensors_state_dict,
    resolve_spearmint_home,
    resolve_spearmint_mhc_sequence,
)
from mhctools.unsupported_allele import UnsupportedAllele
from mhctools.unsupported_residue import UnsupportedResidueError


def _write_safetensors(path: Path, state_dict: dict[str, torch.Tensor]) -> None:
    """Serialize a PyTorch state_dict into canonical .safetensors binary format."""
    dtype_codes = {
        torch.float64: "F64",
        torch.float32: "F32",
        torch.float16: "F16",
        torch.bfloat16: "BF16",
        torch.int64: "I64",
        torch.int32: "I32",
        torch.int16: "I16",
        torch.int8: "I8",
        torch.uint8: "U8",
        torch.bool: "BOOL",
    }
    header: dict[str, object] = {}
    chunks: list[bytes] = []
    offset = 0
    for name, tensor in state_dict.items():
        cpu_t = tensor.detach().cpu().contiguous()
        raw = cpu_t.view(torch.uint8).numpy().tobytes()
        header[name] = {
            "dtype": dtype_codes[cpu_t.dtype],
            "shape": list(cpu_t.shape),
            "data_offsets": [offset, offset + len(raw)],
        }
        chunks.append(raw)
        offset += len(raw)
    header_bytes = json.dumps(header, separators=(",", ":")).encode("utf-8")
    with path.open("wb") as handle:
        handle.write(struct.pack("<Q", len(header_bytes)))
        handle.write(header_bytes)
        for chunk in chunks:
            handle.write(chunk)


def _write_fake_spearmint_dir(
        root: Path,
        *,
        stage: int = 3,
        use_safetensors: bool = True,
        include_lm_head: bool = True,
        include_csv: bool = True) -> Path:
    root.mkdir(parents=True, exist_ok=True)
    if stage == 3:
        config = {
            "architectures": ["SpearmintForStabilityPrediction"],
            "num_layers": 2,
            "embed_dim": 16,
            "attention_heads": 4,
            "token_dropout": True,
            "use_multimer": True,
            "hidden_dim": 8,
            "num_assays": 4,
            "assay_emb_dim": 4,
            "temp_emb_dim": 4,
            "film_hidden_dim": 8,
            "dropout": 0.0,
            "assay_types": ["SPA", "Purified_Fluor", "Cellular_Fluor", "Other"],
            "default_temp_c": 37.0,
        }
    else:
        config = {
            "architectures": ["MintStabilityForRegression"],
            "num_layers": 2,
            "embed_dim": 16,
            "attention_heads": 4,
            "token_dropout": True,
            "use_multimer": True,
            "hidden_dim": 8,
            "output_size": 1,
            "dropout": 0.0,
            "sigmoid_output": False,
        }
    (root / "config.json").write_text(json.dumps(config), encoding="utf-8")

    torch.manual_seed(42 + stage)
    model = _create_spearmint_module(torch, config, stage=stage)
    sd = dict(model.state_dict())
    if include_lm_head:
        prefix = "esm" if stage == 3 else "model"
        sd[f"{prefix}.lm_head.bias"] = torch.zeros(33, dtype=torch.float32)
        sd[f"{prefix}.lm_head.dense.weight"] = torch.zeros(16, 16, dtype=torch.float32)

    if use_safetensors:
        _write_safetensors(root / "model.safetensors", sd)
    else:
        torch.save(sd, root / "pytorch_model.bin")

    if include_csv:
        lines = ["Allele,Full Sequence"]
        for allele, seq in CANONICAL_SPEARMINT_MHC_SEQUENCES.items():
            lines.append(f"{allele},{seq}")
        lines.append("HLA-A*29:02," + CANONICAL_SPEARMINT_MHC_SEQUENCES["HLA-A*01:01"])
        (root / "2field_hla_consensus_seqs.csv").write_text(
            "\n".join(lines) + "\n", encoding="utf-8"
        )
    return root


def test_load_safetensors_state_dict_dtypes_and_bounds(tmp_path, monkeypatch):
    import importlib
    import types

    sf_path = tmp_path / "weights.safetensors"
    tensors = {
        "f32": torch.tensor([[1.5, -2.25], [0.0, 3.75]], dtype=torch.float32),
        "f16": torch.tensor([0.5, -1.0], dtype=torch.float16),
        "bf16": torch.tensor([1.0, -0.5], dtype=torch.bfloat16),
        "i64": torch.tensor([1, 2, 3], dtype=torch.int64),
        "empty": torch.empty((0, 4), dtype=torch.float32),
    }
    _write_safetensors(sf_path, tensors)

    trunc = tmp_path / "trunc.safetensors"
    trunc.write_bytes(b"\x01\x00")

    bad_hdr = tmp_path / "bad_hdr.safetensors"
    bad_hdr.write_bytes(struct.pack("<Q", 9999) + b"{}")

    bad_off = tmp_path / "bad_off.safetensors"
    hdr = json.dumps(
        {"w": {"dtype": "F32", "shape": [2], "data_offsets": [0, 64]}}
    ).encode("utf-8")
    bad_off.write_bytes(struct.pack("<Q", len(hdr)) + hdr + b"\x00" * 8)

    def _assert_contract():
        loaded = load_safetensors_state_dict(sf_path)
        assert set(loaded) == set(tensors)
        for key, expected in tensors.items():
            assert loaded[key].dtype == expected.dtype
            assert loaded[key].shape == expected.shape
            assert torch.equal(loaded[key], expected)
        with pytest.raises(ValueError, match="Truncated"):
            load_safetensors_state_dict(trunc)
        with pytest.raises(ValueError, match="Invalid safetensors header length"):
            load_safetensors_state_dict(bad_hdr)
        with pytest.raises(ValueError, match="Out-of-bounds"):
            load_safetensors_state_dict(bad_off)

    # Default backend (uses optional safetensors when installed, else pure Python).
    _assert_contract()

    # Pure-Python fallback produces the exact same tensors and ValueError contract.
    real_import = importlib.import_module

    def _without_safetensors(name, package=None):
        if name == "safetensors.torch":
            raise ImportError("simulated missing safetensors")
        return real_import(name, package)

    monkeypatch.setattr(importlib, "import_module", _without_safetensors)
    _assert_contract()

    # Backend-specific SafetensorError from safetensors.torch.load_file is also normalized.
    class _FakeSafetensorError(Exception):
        pass

    def _failing_load_file(path, device="cpu"):
        raise _FakeSafetensorError("overlapping tensor regions")

    def _with_failing_safetensors(name, package=None):
        if name == "safetensors.torch":
            return types.SimpleNamespace(load_file=_failing_load_file)
        if name == "safetensors":
            return types.SimpleNamespace(SafetensorError=_FakeSafetensorError)
        return real_import(name, package)

    monkeypatch.setattr(importlib, "import_module", _with_failing_safetensors)
    with pytest.raises(ValueError, match="Corrupt safetensors file.*overlapping"):
        load_safetensors_state_dict(sf_path)


def test_normalize_spearmint_allele_and_sequence_resolution(tmp_path, monkeypatch):
    assert normalize_spearmint_allele("A0201") == "HLA-A*02:01"
    assert normalize_spearmint_allele("HLA-B*07:02") == "HLA-B*07:02"
    with pytest.raises(UnsupportedAllele):
        normalize_spearmint_allele("HLA-DRB1*01:01")

    # Canonical built-in fallback
    canonical, seq = resolve_spearmint_mhc_sequence("HLA-A*02:01")
    assert canonical == "HLA-A*02:01"
    assert seq == CANONICAL_SPEARMINT_MHC_SEQUENCES["HLA-A*02:01"]

    # Explicit override mapping takes precedence
    custom_seq = "M" * 200
    assert resolve_spearmint_mhc_sequence(
        "HLA-A*02:01", mhc_sequences={"HLA-A*02:01": custom_seq}
    ) == ("HLA-A*02:01", custom_seq)
    with pytest.raises(ValueError, match=">= 50 residues"):
        resolve_spearmint_mhc_sequence(
            "HLA-A*02:01", mhc_sequences={"HLA-A*02:01": "A" * 34}
        )

    # CSV table lookup
    csv_path = tmp_path / "custom.csv"
    csv_path.write_text(f"Allele,Full Sequence\nHLA-A*29:02,{custom_seq}\n")
    assert resolve_spearmint_mhc_sequence(
        "HLA-A*29:02", mhc_sequence_path=csv_path
    ) == ("HLA-A*29:02", custom_seq)

    # mhcseqs fallback unlocks non-human class I alleles (e.g. canine DLA-88*001:01)
    class _FakeRec:
        mhc_class = "I"
        full_sequence = "A" * 360
        mature_sequence = "A" * 336
        groove1_len = 90
        groove2_len = 92
        status = "ok"
        is_functional = True
        is_pseudogene = False
        is_complete_groove = True

    class _FakeCat:
        def get(self, allele):
            return _FakeRec() if allele == "DLA-88*001:01" else None

    monkeypatch.setattr(
        "mhctools.spearmint.load_mhcseqs_catalog",
        lambda: (object(), _FakeCat()),
    )
    assert resolve_spearmint_mhc_sequence("DLA-88*001:01") == (
        "DLA-88*001:01", "A" * 360
    )


def test_spearmint_validation_and_home_resolution(tmp_path):
    s3_dir = _write_fake_spearmint_dir(tmp_path / "s3", stage=3)
    s2_dir = _write_fake_spearmint_dir(tmp_path / "s2", stage=2, use_safetensors=False)

    with pytest.raises(ValueError, match="at least one"):
        SPEARMINT([], spearmint_path=s3_dir, device="cpu")
    with pytest.raises(ValueError, match="assay"):
        SPEARMINT(["HLA-A*02:01"], assay="ELISA", spearmint_path=s3_dir, device="cpu")
    with pytest.raises(ValueError, match="temperature_c"):
        SPEARMINT(["HLA-A*02:01"], temperature_c=float("nan"), spearmint_path=s3_dir, device="cpu")
    with pytest.raises(ValueError, match="stage"):
        SPEARMINT(["HLA-A*02:01"], stage=1, spearmint_path=s3_dir, device="cpu")
    with pytest.raises(ValueError, match="Stage 2 is calibrated strictly"):
        SPEARMINT(
            ["HLA-A*02:01"], stage=2, assay="Purified_Fluor",
            spearmint_path=s2_dir, device="cpu",
        )
    with pytest.raises(ValueError, match="dtype"):
        SPEARMINT(["HLA-A*02:01"], dtype="int8", spearmint_path=s3_dir, device="cpu")

    root, cfg, weights, csv_path, identity = resolve_spearmint_home(
        spearmint_path=s3_dir, stage=3
    )
    assert root == s3_dir.resolve()
    assert cfg.name == "config.json"
    assert weights.name == "model.safetensors"
    assert csv_path is not None and csv_path.name == "2field_hla_consensus_seqs.csv"
    assert identity.model_name == "spearmint"
    assert len(identity.weights_sha256) == 64

    pred = SPEARMINT(["HLA-A*02:01"], spearmint_path=s3_dir, device="cpu")
    with pytest.raises(ValueError, match="8-15"):
        pred.predict(["SIINFEK"])
    with pytest.raises(UnsupportedResidueError):
        pred.predict(["SIINFEK1"])


def test_spearmint_stage3_stage2_conditioning_dedup_calibration_and_tesla(tmp_path):
    s3_dir = _write_fake_spearmint_dir(tmp_path / "s3", stage=3, use_safetensors=True)
    s2_dir = _write_fake_spearmint_dir(tmp_path / "s2", stage=2, use_safetensors=True)

    cal = RankCalibrator.fit_from_scores(
        {"HLA-A*02:01": np.linspace(0.0, 20.0, 201)},
        model_name="spearmint-test",
    )
    pred_spa = SPEARMINT(
        ["HLA-A*02:01", "HLA-B*07:02"],
        assay="SPA",
        temperature_c=37.0,
        spearmint_path=s3_dir,
        device="cpu",
        batch_size=2,
        rank_calibrator=cal,
    )
    pred_fluor = SPEARMINT(
        ["HLA-A*02:01"],
        assay="Purified_Fluor",
        temperature_c=25.0,
        spearmint_path=s3_dir,
        device="cpu",
    )

    # Deduplication + input-order preservation
    results = pred_spa.predict(["GILGFVFTL", "NLVPMVATV", "GILGFVFTL"])
    assert len(results) == 3
    assert results[0].preds[0].kind == Kind.pMHC_stability
    assert results[0].preds[0].value == results[0].preds[0].score
    assert results[0].preds[0].value >= 0.0
    assert results[0].preds[0].measurement_context.unit == "hours"
    assert results[0].preds[0].measurement_context.detail == "assay=SPA;temperature_c=37"
    assert results[0].preds[0].percentile_rank is not None
    assert results[0].preds[0].value == pytest.approx(results[2].preds[0].value)

    # FiLM assay/temperature conditioning changes output logit
    detailed_spa = pred_spa.predict_detailed(["GILGFVFTL"], ["HLA-A*02:01"])
    detailed_fluor = pred_fluor.predict_detailed(["GILGFVFTL"], ["HLA-A*02:01"])
    spa_logit = detailed_spa.table["log1p_hours"].iloc[0]
    fluor_logit = detailed_fluor.table["log1p_hours"].iloc[0]
    assert spa_logit != pytest.approx(fluor_logit)
    assert detailed_spa.table["half_life_hours"].iloc[0] == pytest.approx(
        max(0.0, math.expm1(spa_logit))
    )

    # Protein scanning works through scan_protein_windows
    prot = pred_spa.predict_proteins({"P1": "GILGFVFTLA"}, peptide_lengths=[9])
    assert len(prot["P1"]) == 2
    assert prot["P1"][0].preds[0].offset == 0
    assert prot["P1"][1].preds[0].offset == 1

    # Stage 2 wrapper works identically with stage=2
    pred_s2 = SPEARMINT_Stage2(
        ["HLA-A*02:01"], spearmint_path=s2_dir, device="cpu", batch_size=2
    )
    assert pred_s2.prediction_method_name == "spearmint-stage2"
    (s2_res,) = pred_s2.predict(["GILGFVFTL"])
    assert s2_res.stability is not None
    assert s2_res.stability.value == s2_res.stability.score >= 0.0

    # Composes directly into TESLAClassifier as stability_predictor
    from mhctools import RandomBindingPredictor

    tesla = TESLAClassifier(
        affinity_predictor=RandomBindingPredictor(["HLA-A*02:01"]),
        stability_predictor=pred_spa,
    )
    (tesla_res,) = tesla.predict(["GILGFVFTL"], ["GILGFVFTA"], [100.0])
    assert tesla_res.preds[0].kind == Kind.immunogenicity


def test_spearmint_cli_metadata_and_artifact_registration(tmp_path):
    assert resolve_predictor("spearmint")._resolve() is SPEARMINT
    assert resolve_predictor("spearmint-stage2")._resolve() is SPEARMINT_Stage2

    parser = make_mhc_arg_parser()
    parsed = parser.parse_args([
        "--mhc-predictor", "spearmint",
        "--mhc-alleles", "HLA-A*02:01",
    ])
    assert parsed.mhc_predictor == [["spearmint"]]

    meta = predictor_metadata("spearmint")
    assert (meta.min_peptide_length, meta.max_peptide_length) == (8, 15)
    assert meta.mhc_class == "I"
    assert meta.is_open_source is True
    assert meta.uses_flanking_sequences is False

    status = artifact_status("spearmint", data_dir=tmp_path)
    assert status.name == "spearmint"
    assert status.fetchable is True
    assert "mhctools fetch spearmint" in status.detail

    s2_status = artifact_status("spearmint-stage2", data_dir=tmp_path)
    assert s2_status.name == "spearmint-stage2"
    assert s2_status.fetchable is True


def test_resolve_spearmint_home_uses_managed_bundle_status_path(tmp_path, monkeypatch):
    from mhctools.artifacts import ArtifactStatus

    nested = _write_fake_spearmint_dir(
        tmp_path / "artifacts" / "spearmint" / "rev" / "bundles" / "2026-01-01T00-00-00Z",
        stage=3,
    )
    monkeypatch.setattr(
        "mhctools.spearmint.artifact_status",
        lambda name, data_dir=None: ArtifactStatus(
            name=name,
            status="ready",
            manager="mhctools",
            version="rev",
            path=str(nested),
            fetchable=True,
            detail="Verified",
        ),
    )
    root, cfg, weights, csv_path, identity = resolve_spearmint_home(data_dir=tmp_path, stage=3)
    assert root == nested
    assert cfg == nested / "config.json"
    assert weights == nested / "model.safetensors"
    assert csv_path == nested / "2field_hla_consensus_seqs.csv"
    assert identity.model_name == "spearmint"


@pytest.mark.requires_external_tool
def test_spearmint_live_smoke():
    status = artifact_status("spearmint")
    if status.status != "ready":
        pytest.skip("spearmint bundle not fetched locally")
    pred_spa = SPEARMINT(["HLA-A*02:01", "HLA-B*07:02"], assay="SPA", temperature_c=37.0)
    res_spa = pred_spa.predict_pairs([
        ("GILGFVFTL", "HLA-A*02:01"),
        ("ELAGIGILTV", "HLA-A*02:01"),
        ("GILGFVFTL", "HLA-B*07:02"),
    ])
    assert res_spa[0].stability.value == pytest.approx(8.464515, abs=1e-3)
    assert res_spa[1].stability.value == pytest.approx(3.883516, abs=1e-3)
    assert res_spa[2].stability.value == pytest.approx(0.068408, abs=1e-3)

    pred_fl = SPEARMINT(["HLA-A*02:01"], assay="Purified_Fluor", temperature_c=37.0)
    (res_fl,) = pred_fl.predict(["GILGFVFTL"])
    assert res_fl.stability.value == pytest.approx(7.257217, abs=1e-3)


def test_spearmint_cuda_default_auto_precision_fp16_parity_and_progress(
        tmp_path, monkeypatch, caplog):
    """SPEARMINT defaults to precision='auto' on CUDA with fp16_fallback=True,
    respects explicit overrides, keeps FP16/BF16 numerical stability, and logs
    progress on large batches (#999)."""
    import logging
    from mhctools import spearmint as spearmint_mod
    from mhctools.hardware import GIB, GpuDevice, HardwareProfile

    s3_dir = _write_fake_spearmint_dir(tmp_path / "s3", stage=3, use_safetensors=True)
    s2_dir = _write_fake_spearmint_dir(tmp_path / "s2", stage=2, use_safetensors=True)

    cuda_hw = HardwareProfile(
        cuda_devices=(GpuDevice(0, "Tesla T4", 16 * GIB, 14 * GIB),),
        mps_available=False,
        cpu_count=8,
        host_ram_bytes=32 * GIB,
        docker_available=False,
    )
    monkeypatch.setattr("mhctools.hardware.detect_hardware", lambda **kw: cuda_hw)
    monkeypatch.delenv("MHCTOOLS_PRECISION", raising=False)

    # CUDA + unset precision / env defaults to "auto" (BF16 on Ampere+, FP16 on T4/V100).
    pred_cuda_default = SPEARMINT(["HLA-A*02:01"], spearmint_path=s3_dir, device="auto")
    assert pred_cuda_default.device == "cuda:0"
    assert pred_cuda_default.precision == "auto"

    # Explicit precision="fp32" overrides the CUDA default.
    pred_cuda_fp32 = SPEARMINT(
        ["HLA-A*02:01"], spearmint_path=s3_dir, device="auto", precision="fp32"
    )
    assert pred_cuda_fp32.precision == "fp32"

    # Explicit dtype="float16" avoids double-autocast.
    pred_cuda_dtype16 = SPEARMINT(
        ["HLA-A*02:01"], spearmint_path=s3_dir, device="auto", dtype="float16"
    )
    assert pred_cuda_dtype16.precision == "fp32"

    # CPU stays fp32 by default.
    pred_cpu = SPEARMINT(["HLA-A*02:01"], spearmint_path=s3_dir, device="cpu")
    assert pred_cpu.precision == "fp32"

    # Explicit MHCTOOLS_PRECISION=fp32 overrides CUDA default.
    monkeypatch.setenv("MHCTOOLS_PRECISION", "fp32")
    pred_env_fp32 = SPEARMINT(["HLA-A*02:01"], spearmint_path=s3_dir, device="auto")
    assert pred_env_fp32.precision == "fp32"
    monkeypatch.delenv("MHCTOOLS_PRECISION", raising=False)

    # _score_unique_pairs_on_device passes fp16_fallback=True and logs progress on large runs.
    seen_fallback: list[bool] = []
    real_autocast = spearmint_mod.inference_autocast

    def _spy_autocast(torch_mod, device, precision=None, **kwargs):
        seen_fallback.append(kwargs.get("fp16_fallback", False))
        return real_autocast(torch_mod, device, precision, **kwargs)

    monkeypatch.setattr(spearmint_mod, "inference_autocast", _spy_autocast)
    monkeypatch.setattr(spearmint_mod, "_PROGRESS_LOG_MIN_PAIRS", 4)

    pred_batch = SPEARMINT(
        ["HLA-A*02:01"], spearmint_path=s3_dir, device="cpu", batch_size=2
    )
    peps = ["GILGFVFTL", "NLVPMVATV", "ELAGIGILTV", "FLAFVVFLL", "SIINFEKLL"]
    with caplog.at_level(logging.INFO, logger=spearmint_mod.logger.name):
        res_fp32 = pred_batch.predict(peps)
    assert seen_fallback == [True]
    assert any("SPEARMINT [cpu]:" in rec.message and "pairs/s" in rec.message for rec in caplog.records)

    # Numerical parity across fp32, bf16 autocast, and fp16 weight execution (Stage 3 & Stage 2).
    pred_bf16 = SPEARMINT(
        ["HLA-A*02:01"], spearmint_path=s3_dir, device="cpu", batch_size=2, precision="bf16"
    )
    res_bf16 = pred_bf16.predict(peps)
    for r32, r16 in zip(res_fp32, res_bf16, strict=True):
        assert math.isfinite(r16.stability.value)
        assert r16.stability.value == pytest.approx(r32.stability.value, abs=5e-2)

    # Direct float16 weight forward pass on Stage 3 and Stage 2 produces finite, close outputs.
    for stage, model_dir in ((3, s3_dir), (2, s2_dir)):
        p32 = SPEARMINT(["HLA-A*02:01"], stage=stage, spearmint_path=model_dir, device="cpu", dtype="float32")
        p16 = SPEARMINT(["HLA-A*02:01"], stage=stage, spearmint_path=model_dir, device="cpu", dtype="float16")
        out32 = p32.predict(["GILGFVFTL", "NLVPMVATV"])
        out16 = p16.predict(["GILGFVFTL", "NLVPMVATV"])
        for r32, r16 in zip(out32, out16, strict=True):
            assert math.isfinite(r16.stability.value)
            assert r16.stability.value == pytest.approx(r32.stability.value, abs=5e-2)
