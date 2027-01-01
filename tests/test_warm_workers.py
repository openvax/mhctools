# Copyright (c) 2026 Mount Sinai School of Medicine
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0

"""Tests for persistent warm sidecar workers, OOM backoff, and multi-GPU sharding (#951)."""

from __future__ import annotations

import json
from pathlib import Path
import sys
import textwrap

import pytest

from mhctools import (
    DeepMHCIIpro,
    GpuDevice,
    HLAIIPred,
    HardwareProfile,
    MHCPrime,
    PREpiBind,
    close_warm_workers,
    release_model_memory,
)
from mhctools.deepmhciipro import _DEEPMHCIIPRO_WORKER_POOL
from mhctools.deepmhciipro_sidecar import _build_acid_lut, _encode_strings_lut
from mhctools.hardware import GIB
from mhctools.warm_worker import (
    WARM_RESPONSE_PREFIX,
    WarmSidecarWorker,
    WarmWorkerPool,
)


def _write_echo_worker(path: Path) -> Path:
    path.write_text(
        textwrap.dedent(
            f"""
            import json, os, sys, time
            proto = sys.stdout
            sys.stdout = sys.stderr
            count = 0
            for raw in sys.stdin:
                line = raw.strip()
                if not line:
                    continue
                req = json.loads(line)
                op = req.get("op")
                if op == "shutdown":
                    proto.write({WARM_RESPONSE_PREFIX!r} + json.dumps({{"ok": True}}) + "\\n")
                    proto.flush()
                    raise SystemExit(0)
                if op == "crash":
                    sys.stderr.write("intentional crash\\n")
                    sys.stderr.flush()
                    raise SystemExit(7)
                if op == "sleep":
                    time.sleep(float(req.get("seconds", 1.0)))
                print("noisy library stdout line", flush=True)
                count += 1
                resp = {{"ok": True, "pid": os.getpid(), "calls": count, "val": req.get("val")}}
                proto.write({WARM_RESPONSE_PREFIX!r} + json.dumps(resp) + "\\n")
                proto.flush()
            """
        ),
        encoding="utf-8",
    )
    return path


def test_warm_worker_pool_reuses_process_and_recovers_from_crash_and_timeout(tmp_path):
    script = _write_echo_worker(tmp_path / "echo_worker.py")
    pool = WarmWorkerPool(max_workers=2)
    cleanup_dirs: list[Path] = []

    def _spawn(tag: str) -> WarmSidecarWorker:
        work = tmp_path / f"work_{tag}_{len(cleanup_dirs)}"
        work.mkdir()
        cleanup_dirs.append(work)
        return WarmSidecarWorker(
            f"echo-{tag}",
            [sys.executable, str(script)],
            cwd=work,
            cleanup_dir=work,
        )

    try:
        w1 = pool.get_or_start("k1", lambda: _spawn("k1"))
        r1 = w1.call({"op": "echo", "val": "a"})
        r2 = pool.get_or_start("k1", lambda: _spawn("k1")).call({"op": "echo", "val": "b"})
        assert r1["pid"] == r2["pid"]
        assert r1["calls"] == 1
        assert r2["calls"] == 2
        assert r2["val"] == "b"

        # Crashing worker fails cleanly and is transparently respawned on next get_or_start.
        with pytest.raises(RuntimeError, match="exited unexpectedly"):
            w1.call({"op": "crash"})
        assert not w1.is_alive
        assert not cleanup_dirs[0].exists()

        w2 = pool.get_or_start("k1", lambda: _spawn("k1"))
        r3 = w2.call({"op": "echo", "val": "c"})
        assert r3["pid"] != r1["pid"]
        assert r3["calls"] == 1

        # Timeout closes the hung worker and cleans up its directory.
        with pytest.raises(RuntimeError, match="timed out"):
            w2.call({"op": "sleep", "seconds": 2.0}, timeout=0.15)
        assert not w2.is_alive
        assert not cleanup_dirs[1].exists()

        # LRU capacity closes oldest worker when max_workers is exceeded.
        wa = pool.get_or_start("a", lambda: _spawn("a"))
        wb = pool.get_or_start("b", lambda: _spawn("b"))
        wc = pool.get_or_start("c", lambda: _spawn("c"))
        assert not wa.is_alive
        assert wb.is_alive and wc.is_alive
        assert len(pool) == 2
    finally:
        pool.close_all()
    assert len(pool) == 0
    assert all(not d.exists() for d in cleanup_dirs)


def test_checkpoint_oom_backoff_halves_batch_size():
    pytest.importorskip("torch")
    from mhctools.checkpoint_inference import _run_with_oom_backoff

    attempts: list[int] = []

    def flaky(bsz: int) -> list[int]:
        attempts.append(bsz)
        if bsz > 64:
            raise RuntimeError("CUDA out of memory. Tried to allocate 2.00 GiB")
        return [bsz]

    assert _run_with_oom_backoff(flaky, 256, "cpu") == [64]
    assert attempts == [256, 128, 64]

    # Non-OOM RuntimeErrors propagate immediately without retrying.
    non_oom_attempts: list[int] = []

    def bad(bsz: int):
        non_oom_attempts.append(bsz)
        raise RuntimeError("shape mismatch")

    with pytest.raises(RuntimeError, match="shape mismatch"):
        _run_with_oom_backoff(bad, 128, "cpu")
    assert non_oom_attempts == [128]


def test_deepmhciipro_lut_encoding_matches_scalar_reference():
    acids = "0-ACDEFGHIKLMNPQRSTVWY"
    lut, acid_index, unk_idx = _build_acid_lut(acids)
    peptides = ["PKYVKQNTLKLAT", "AAABBBCCC", "ACDEFGHIKLMNPQRSTVWYACDE", ""]
    arr = _encode_strings_lut(
        peptides, lut, acid_index, unk_idx, target_len=21, pad_left=3, pad_right=3
    )
    assert arr.shape == (4, 27)
    for idx, pep in enumerate(peptides):
        p_idx = [acid_index.get(ch, unk_idx) for ch in pep][:21]
        expected = [0] * 3 + p_idx + [0] * (21 - len(p_idx)) + [0] * 3
        assert arr[idx].tolist() == expected


def _make_runnable_deepmhciipro_stub(root: Path) -> Path:
    """Create a tiny runnable DeepMHCIIpro package with real torch checkpoints."""
    torch = pytest.importorskip("torch")
    pkg = root / "deepmhc"
    (pkg / "deepmhcii").mkdir(parents=True)
    (pkg / "configure").mkdir(parents=True)
    (pkg / "data").mkdir(parents=True)
    (pkg / "models" / "mhcii").mkdir(parents=True)

    (pkg / "__init__.py").write_text("", encoding="utf-8")
    (pkg / "deepmhcii" / "__init__.py").write_text("", encoding="utf-8")
    (pkg / "deepmhcii" / "data_utils.py").write_text(
        'ACIDS = "0-ACDEFGHIKLMNPQRSTVWY"\n'
        "BA_TYPE = 0\n"
        "EL_TYPE = 1\n",
        encoding="utf-8",
    )
    (pkg / "deepmhcii" / "networks.py").write_text(
        textwrap.dedent(
            """
            import os
            import torch
            from torch import nn

            class _TinyMember(nn.Module):
                def __init__(self):
                    super().__init__()
                    self.bias = nn.Parameter(torch.tensor(0.25))

            class Ensemble_Models(nn.Module):
                def __init__(self, model_paths=None, ensemble_num=1, pooling=False, rank_pred=True, **kwargs):
                    super().__init__()
                    self.models = nn.ModuleList([_TinyMember() for _ in range(ensemble_num)])
                    self.pid_file = kwargs.get("pid_file")

                def forward(self, pep, thr, ctx, mhc, bags, inverse=True):
                    if self.pid_file:
                        with open(self.pid_file, "a", encoding="utf-8") as handle:
                            handle.write(f"{os.getpid()}\\n")
                    bsz = pep.shape[0]
                    # Output layout: [B, 2 (BA=0, EL=1), 15 (13 cores + score + rank), 2]
                    out = torch.zeros((bsz, 2, 15, 2), dtype=torch.float32, device=pep.device)
                    base = self.models[0].bias.to(pep.device)
                    pep_signal = (pep.float().mean(dim=1) / 25.0).clamp(0.0, 0.7)
                    el_score = (base + pep_signal).clamp(0.0, 1.0)
                    ba_score = (0.15 + 0.5 * pep_signal).clamp(0.0, 1.0)
                    out[:, 1, -2, 0] = el_score
                    out[:, 1, -1, 0] = (1.0 - el_score) * 10.0
                    out[:, 0, -2, 0] = ba_score
                    out[:, 0, -1, 0] = (1.0 - ba_score) * 20.0
                    # Core index 2 has highest EL core score; mark reverse flag if inverse=True.
                    out[:, 1, 2, 0] = 0.9
                    out[:, 1, 2, 1] = 1.0 if inverse else 0.0
                    return out
            """
        ),
        encoding="utf-8",
    )

    pid_log = root / "worker_pids.txt"
    (pkg / "configure" / "mhcii_data.yaml").write_text(
        "mhc_seq: MHCII_pseudosequence.2023.all.X.dat\n"
        "threshold_woc_ba: thr.json\n"
        "threshold_woc_el: thr.json\n"
        "threshold_wc_ba: thr.json\n"
        "threshold_wc_el: thr.json\n",
        encoding="utf-8",
    )
    model_yaml = (
        "padding:\n"
        "  peptide_len: 21\n"
        "  peptide_pad: 3\n"
        "  mhc_len: 34\n"
        "model:\n"
        f"  pid_file: {str(pid_log)!r}\n"
    )
    (pkg / "configure" / "deepmhcii.yaml").write_text(model_yaml, encoding="utf-8")
    (pkg / "configure" / "deepmhcii_context.yaml").write_text(model_yaml, encoding="utf-8")
    pseq = "QEFFIASGAAVDAIMWLFLECYDLQRATYHVGFT"
    (pkg / "data" / "MHCII_pseudosequence.2023.all.X.dat").write_text(
        f"DRB1_0101 {pseq}\n", encoding="utf-8"
    )
    thr = {pseq: [[0.0, 0.5, 1.0], [[1.0, 0.0], [1.0, 0.0]]]}
    (pkg / "data" / "thr.json").write_text(json.dumps(thr), encoding="utf-8")
    torch.save({"bias": torch.tensor(0.25)}, pkg / "models" / "mhcii" / "PMC-0.pt")
    torch.save({"bias": torch.tensor(0.30)}, pkg / "models" / "mhcii" / "PMC-Context-0.pt")
    return root


def test_deepmhciipro_warm_worker_reuses_subprocess_across_batches(tmp_path):
    home = _make_runnable_deepmhciipro_stub(tmp_path)
    close_warm_workers()
    try:
        pred = DeepMHCIIpro(
            ["HLA-DRB1*01:01"],
            num_models=1,
            device="cpu",
            batch_size=2,
            deepmhciipro_home=home,
        )
        r1 = pred.predict_detailed(["PKYVKQNTLKLAT", "AAAVKQNTLKLAT"])
        r2 = pred.predict_detailed(["GGGVKQNTLKLAT"])
        assert len(r1.table) == 2
        assert len(r2.table) == 1
        assert r1.table["binding_core"].tolist()[0] == "YVKQNTLKL"
        assert bool(r1.table["reverse_binding"].tolist()[0]) is True

        # Both batches ran inside the exact same persistent subprocess PID!
        pids = (home / "worker_pids.txt").read_text(encoding="utf-8").strip().splitlines()
        assert len(pids) == 2
        assert pids[0] == pids[1]
        assert len(_DEEPMHCIIPRO_WORKER_POOL) == 1
    finally:
        close_warm_workers()
    assert len(_DEEPMHCIIPRO_WORKER_POOL) == 0


def test_release_model_memory_deepmhciipro_respawns_warm_worker_cleanly(tmp_path):
    home = _make_runnable_deepmhciipro_stub(tmp_path)
    release_model_memory(empty_device_cache=False)
    try:
        pred = DeepMHCIIpro(
            ["HLA-DRB1*01:01"],
            num_models=1,
            device="cpu",
            batch_size=2,
            deepmhciipro_home=home,
        )
        r1 = pred.predict_detailed(["PKYVKQNTLKLAT"])
        assert len(_DEEPMHCIIPRO_WORKER_POOL) == 1

        counts = release_model_memory(empty_device_cache=False)
        assert counts.get("warm_workers", 0) >= 1
        assert len(_DEEPMHCIIPRO_WORKER_POOL) == 0

        # Calling predict again transparently respawns a new warm worker with matching scores.
        r2 = pred.predict_detailed(["PKYVKQNTLKLAT"])
        assert len(_DEEPMHCIIPRO_WORKER_POOL) == 1
        assert r2.table["el_score"].tolist() == pytest.approx(r1.table["el_score"].tolist())

        pids = (home / "worker_pids.txt").read_text(encoding="utf-8").strip().splitlines()
        assert len(pids) == 2
        assert pids[0] != pids[1]
    finally:
        release_model_memory(empty_device_cache=False)


def test_sidecar_predictors_shard_across_multiple_gpus(monkeypatch, tmp_path, hlaiipred_catalog):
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
    monkeypatch.setenv("MHCTOOLS_DATA_DIR", str(tmp_path))

    # Checkpoint predictors shard across cuda:0 and cuda:1 when num_workers=2.
    seen_checkpoint_calls: list[tuple[str, str, int]] = []

    def fake_run_checkpoint(status, pairs, checkpoint="", **kwargs):
        seen_checkpoint_calls.append((status.name, str(kwargs.get("device")), len(pairs)))
        if status.name == "mhcprime":
            return [(0.5, 1.0)] * len(pairs)
        return [(0.5, None)] * len(pairs)

    monkeypatch.setattr("mhctools.checkpoint_models.run_checkpoint", fake_run_checkpoint)

    peps_c1 = [f"AAGI{i:05d}".replace("0", "A").replace("1", "C").replace("2", "D").replace("3", "E").replace("4", "F").replace("5", "G").replace("6", "H").replace("7", "I").replace("8", "K").replace("9", "L") for i in range(6)]
    peps_c2 = [p + "PLLMQA" for p in peps_c1]

    for cls, allele, peps in (
        (MHCPrime, "HLA-A*02:01", peps_c1),
        (HLAIIPred, "HLA-DRB1*01:01", peps_c2),
        (PREpiBind, "HLA-DRB1*01:01", peps_c2),
    ):
        seen_checkpoint_calls.clear()
        pred = cls([allele], num_workers=2)
        assert pred.execution_plan.devices == ("cuda:0", "cuda:1")
        out = pred.predict(peps)
        assert len(out) == len(peps)
        assert {dev for _, dev, _ in seen_checkpoint_calls} == {"cuda:0", "cuda:1"}
        assert sum(n for _, _, n in seen_checkpoint_calls) == len(peps)

    # DeepMHCIIpro also shards across cuda:0 and cuda:1 when num_workers=2.
    pkg = tmp_path / "dmhc" / "deepmhc"
    (pkg / "configure").mkdir(parents=True)
    (pkg / "data").mkdir(parents=True)
    (pkg / "models" / "mhcii").mkdir(parents=True)
    (pkg / "__init__.py").write_text("", encoding="utf-8")
    (pkg / "configure" / "mhcii_data.yaml").write_text(
        "mhc_seq: MHCII_pseudosequence.2023.all.X.dat\n", encoding="utf-8"
    )
    (pkg / "data" / "MHCII_pseudosequence.2023.all.X.dat").write_text(
        "DRB1_0101 QEFFIASGAAVDAIMWLFLECYDLQRATYHVGFT\n", encoding="utf-8"
    )
    (pkg / "models" / "mhcii" / "PMC-0.pt").write_bytes(b"fake")

    seen_dmhc_devices: list[tuple[str | None, int]] = []

    def fake_dmhc_sidecar(self, unique_items, *, use_context, device=None):
        seen_dmhc_devices.append((device, len(unique_items)))
        return [
            {
                "el_score": 0.5,
                "el_rank": 2.0,
                "ba_score": 0.4,
                "ba_rank": 5.0,
                "core_start": 0,
                "binding_core": pep[:9],
                "reverse_binding": False,
            }
            for pep, _, _ in unique_items
        ]

    monkeypatch.setattr(DeepMHCIIpro, "_run_sidecar", fake_dmhc_sidecar)
    dmhc = DeepMHCIIpro(
        ["HLA-DRB1*01:01"], num_workers=2, deepmhciipro_home=tmp_path / "dmhc"
    )
    res = dmhc.predict(peps_c2)
    assert len(res) == len(peps_c2)
    assert {dev for dev, _ in seen_dmhc_devices} == {"cuda:0", "cuda:1"}
    assert sum(n for _, n in seen_dmhc_devices) == len(peps_c2)
