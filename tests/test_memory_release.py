# Copyright (c) 2026 Mount Sinai School of Medicine
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0

"""Tests for public GPU/model memory release and sidecar VRAM cleanup (#995)."""

from __future__ import annotations

import gc
import io
import json
from pathlib import Path
import subprocess
import sys
import types

import pytest

from mhctools import MHCPrime, close_warm_workers, release_model_memory
from mhctools.memory import track_loaded_instance
from mhctools.warm_worker import WARM_RESPONSE_PREFIX, WarmSidecarWorker, WarmWorkerPool


def test_release_model_memory_clears_all_registered_model_caches(monkeypatch):
    import mhctools.aegis as aegis_mod
    import mhctools.bigmhc as bigmhc_mod
    import mhctools.caphla as caphla_mod
    import mhctools.deeptap as deeptap_mod
    import mhctools.graph_pmhc as graph_pmhc_mod
    import mhctools.mhcflurry as mhcflurry_mod
    import mhctools.pepsickle as pepsickle_mod
    import mhctools.spearmint as spearmint_mod
    import mhctools.tlstab as tlstab_mod

    release_model_memory(close_workers=False, empty_device_cache=False)

    # Monkeypatch each cache dict to a fresh isolated dict to verify both
    # clearing and that clearers resolve the current module attribute.
    caches = {
        "aegis": (aegis_mod, "_MODEL_CACHE", {("ckpt", "cpu"): ["m"]}),
        "bigmhc": (bigmhc_mod, "_MODEL_CACHE", {("dir", "el", "cpu"): (["m"], ())}),
        "caphla": (caphla_mod, "_MODEL_CACHE", {("home", "el", "cpu"): ["m"]}),
        "deeptap": (deeptap_mod, "_MODEL_CACHE", {("home", "cla", "cpu"): ["m"]}),
        "graph_pmhc": (graph_pmhc_mod, "_MODEL_CACHE", {("home", "cpu"): object()}),
        "spearmint": (spearmint_mod, "_MODEL_CACHE", {("c", "w", 3, "cpu", "float32"): object()}),
        "tlstab": (tlstab_mod, "_FOLD_MODEL_CACHE", {("home", (0,), "cpu"): (object(),)}),
        "mhcflurry": (mhcflurry_mod, "_model_cache", {("presentation", "/tmp"): (object(), None, None)}),
        "pepsickle": (pepsickle_mod, "_model_cache", {(True, "epitope", "cpu"): (object(), object())}),
    }
    for _name, (mod, attr, populated) in caches.items():
        monkeypatch.setattr(mod, attr, populated)

    counts = release_model_memory(close_workers=False, empty_device_cache=False)
    for name, (mod, attr, _populated) in caches.items():
        assert getattr(mod, attr) == {}, f"{name} cache was not cleared"
        assert counts[name] == 1

    # Second call with nothing loaded is a no-op.
    assert release_model_memory(close_workers=False, empty_device_cache=False) == {}


def test_release_model_memory_resets_tracked_instances_and_avoids_leaks():
    release_model_memory(close_workers=False, empty_device_cache=False)

    class _UnhashablePredictor:
        __hash__ = None  # type: ignore[assignment]

        def __init__(self):
            self._models = ["fake-gpu-weights"]

        def __eq__(self, other):
            return self is other

    live = _UnhashablePredictor()
    ephemeral = _UnhashablePredictor()
    track_loaded_instance(live, lambda inst: setattr(inst, "_models", None))
    track_loaded_instance(ephemeral, lambda inst: setattr(inst, "_models", None))

    del ephemeral
    gc.collect()

    counts = release_model_memory(close_workers=False, empty_device_cache=False)
    assert live._models is None
    assert counts.get("loaded_instances") == 1


def test_release_model_memory_closes_or_preserves_warm_workers(tmp_path):
    worker_script = tmp_path / "echo.py"
    worker_script.write_text(
        f"""
import json, sys
proto = sys.stdout
sys.stdout = sys.stderr
for raw in sys.stdin:
    line = raw.strip()
    if not line:
        continue
    req = json.loads(line)
    if req.get("op") == "shutdown":
        proto.write({WARM_RESPONSE_PREFIX!r} + json.dumps({{"ok": True}}) + "\\n")
        proto.flush()
        raise SystemExit(0)
    proto.write({WARM_RESPONSE_PREFIX!r} + json.dumps({{"ok": True}}) + "\\n")
    proto.flush()
""",
        encoding="utf-8",
    )

    pool = WarmWorkerPool(max_workers=2)
    try:
        work = tmp_path / "stage"
        work.mkdir()
        worker = pool.get_or_start(
            "k1",
            lambda: WarmSidecarWorker(
                "test-echo",
                [sys.executable, str(worker_script)],
                cwd=work,
                cleanup_dir=work,
            ),
        )
        assert worker.call({"op": "ping"}) == {"ok": True}
        assert worker.is_alive

        # close_workers=False preserves live sidecar workers.
        counts_keep = release_model_memory(close_workers=False, empty_device_cache=False)
        assert "warm_workers" not in counts_keep
        assert worker.is_alive
        assert len(pool) == 1

        # Default close_workers=True tears down sidecar workers and staging dir.
        counts_close = release_model_memory(empty_device_cache=False)
        assert counts_close.get("warm_workers", 0) >= 1
        assert not worker.is_alive
        assert len(pool) == 0
        assert not work.exists()
    finally:
        close_warm_workers()


def test_release_model_memory_does_not_import_torch_and_flushes_loaded_torch(monkeypatch):
    # Verify in a clean interpreter that calling release_model_memory never imports torch.
    repo_root = Path(__file__).resolve().parents[1]
    env = {"PYTHONPATH": str(repo_root)}
    proc = subprocess.run(
        [
            sys.executable,
            "-c",
            (
                "import sys, mhctools; "
                "out = mhctools.release_model_memory(); "
                "assert out == {}, out; "
                "assert 'torch' not in sys.modules"
            ),
        ],
        capture_output=True,
        text=True,
        env=env,
        check=False,
    )
    assert proc.returncode == 0, proc.stderr

    # When torch IS loaded, empty_device_cache controls CUDA/MPS flushing.
    events: list[str] = []
    fake_torch = types.SimpleNamespace(
        cuda=types.SimpleNamespace(
            is_available=lambda: True,
            empty_cache=lambda: events.append("cuda.empty_cache"),
            ipc_collect=lambda: events.append("cuda.ipc_collect"),
        ),
        mps=types.SimpleNamespace(
            empty_cache=lambda: events.append("mps.empty_cache"),
        ),
        backends=types.SimpleNamespace(
            mps=types.SimpleNamespace(is_available=lambda: True),
        ),
    )
    monkeypatch.setitem(sys.modules, "torch", fake_torch)

    release_model_memory(close_workers=False, empty_device_cache=False)
    assert events == []

    release_model_memory(close_workers=False, empty_device_cache=True)
    assert events == ["cuda.empty_cache", "cuda.ipc_collect", "mps.empty_cache"]


def test_mhcprime_batch_size_and_bf16_precision_policy(monkeypatch):
    torch = pytest.importorskip("torch")
    import mhctools.checkpoint_inference as ci

    caps = MHCPrime.capabilities()
    batch_by_backend = dict(caps.default_batch_size_by_backend)
    assert batch_by_backend["cuda"] == 512
    assert batch_by_backend["mps"] == 512
    assert batch_by_backend["cpu"] == 256

    # CPU and MPS never request upstream CUDA bf16.
    assert ci._mhcprime_use_bf16("cpu", "auto") is False
    assert ci._mhcprime_use_bf16("mps", "bf16") is False

    # On Turing / T4 GPUs without native bf16, "auto" and "fp32" stay off bf16.
    monkeypatch.setattr(torch.cuda, "is_available", lambda: True)
    monkeypatch.setattr(torch.cuda, "is_bf16_supported", lambda: False)
    assert ci._mhcprime_use_bf16("cuda:0", "fp32") is False
    assert ci._mhcprime_use_bf16("cuda:0", "fp16") is False
    assert ci._mhcprime_use_bf16("cuda:0", "auto") is False
    assert ci._mhcprime_use_bf16("cuda:0", "bf16") is True

    # On Ampere+ GPUs with native bf16, "auto" enables bf16 while "fp32" stays fp32.
    monkeypatch.setattr(torch.cuda, "is_bf16_supported", lambda: True)
    assert ci._mhcprime_use_bf16("cuda:0", "auto") is True
    assert ci._mhcprime_use_bf16("cuda:0", "fp32") is False

    # _score_mhcprime forwards use_bf16 and disable_tqdm=True to predict_dataframe.
    captured_kwargs: dict[str, object] = {}

    def fake_predict_dataframe(*, model, df, tokenizer, **kwargs):
        captured_kwargs.update(kwargs)
        out = df.copy()
        out["mhcprime"] = [-80.0] * len(df)
        out["mhcprime_rank"] = [95.0] * len(df)
        return out

    state = {
        "upstream": types.SimpleNamespace(predict_dataframe=fake_predict_dataframe),
        "supported": {"A0201": "Y" * 34},
        "model": object(),
        "tokenizer": object(),
    }
    scored = ci._score_mhcprime(
        state,
        [["AAGIGILTV", "A0201"]],
        device="cuda:0",
        batch_size=512,
        precision="fp32",
    )
    assert scored == [(-80.0, 5.0)]
    assert captured_kwargs["batch_size"] == 512
    assert captured_kwargs["use_bf16"] is False
    assert captured_kwargs["disable_tqdm"] is True


def test_checkpoint_inference_serve_releases_device_memory_before_reply(monkeypatch, tmp_path):
    pytest.importorskip("torch")
    import mhctools.checkpoint_inference as ci

    events: list[str] = []
    in_ok = tmp_path / "ok.tsv"
    in_ok.write_text("AAGIGILTV\tA0201\n", encoding="utf-8")
    out_ok = tmp_path / "ok.npz"

    in_bad = tmp_path / "bad.tsv"
    in_bad.write_text("AAGIGILTV\tMISSING\n", encoding="utf-8")
    out_bad = tmp_path / "bad.npz"

    def fake_load(name, weights, checkpoint, device):
        events.append("load")
        return {"loaded": True}

    def fake_score(name, state, rows, *, device, batch_size, precision="fp32"):
        events.append(f"score:{rows[0][1]}")
        if rows[0][1] == "MISSING":
            raise RuntimeError("simulated inference error")
        return [(-80.0, 4.0)]

    def fake_release(device):
        events.append(f"release:{device}")

    class _TrackingStdout(io.StringIO):
        def write(self, s):
            if WARM_RESPONSE_PREFIX in s:
                payload = json.loads(s.split(WARM_RESPONSE_PREFIX, 1)[1])
                events.append(f"emit:ok={payload['ok']}")
            return super().write(s)

    stdin_lines = "\n".join([
        json.dumps({"op": "predict", "input_path": str(in_ok), "output_path": str(out_ok), "batch_size": 512}),
        json.dumps({"op": "predict", "input_path": str(in_bad), "output_path": str(out_bad), "batch_size": 512}),
        json.dumps({"op": "shutdown"}),
    ]) + "\n"

    monkeypatch.setattr(ci, "_load_model_state", fake_load)
    monkeypatch.setattr(ci, "_score_with_state", fake_score)
    monkeypatch.setattr(ci, "release_device_memory", fake_release)
    monkeypatch.setattr(sys, "stdin", io.StringIO(stdin_lines))
    proto_out = _TrackingStdout()
    monkeypatch.setattr(sys, "stdout", proto_out)

    rc = ci._serve("mhcprime", tmp_path, "", "cuda:0", "fp32")
    assert rc == 0
    assert events == [
        "load",
        "score:A0201",
        "release:cuda:0",
        "emit:ok=True",
        "score:MISSING",
        "release:cuda:0",
        "emit:ok=False",
        "emit:ok=True",
    ]


def test_deepmhciipro_sidecar_serve_releases_device_memory_before_reply(monkeypatch, tmp_path):
    import numpy as np
    import mhctools.deepmhciipro_sidecar as dm

    events: list[str] = []
    in_ok = tmp_path / "ok.tsv"
    in_ok.write_text("PKYVKQNTLKLAT\tDRB1_0101\t\n", encoding="utf-8")
    out_ok = tmp_path / "ok.npz"

    in_bad = tmp_path / "bad.tsv"
    in_bad.write_text("PKYVKQNTLKLAT\tBAD_ALLELE\t\n", encoding="utf-8")
    out_bad = tmp_path / "bad.npz"

    fake_torch = types.SimpleNamespace()

    def fake_load(*args, **kwargs):
        events.append("load")
        return {"device": "cuda:0", "torch": fake_torch}

    def fake_score(state, peptides, allele_keys, contexts, *, reverse, batch_size):
        events.append(f"score:{allele_keys[0]}")
        if allele_keys[0] == "BAD_ALLELE":
            raise RuntimeError("simulated sidecar error")
        return {
            "el_score": np.asarray([0.5], dtype=np.float32),
            "el_rank": np.asarray([1.0], dtype=np.float32),
            "ba_score": np.asarray([0.4], dtype=np.float32),
            "ba_rank": np.asarray([2.0], dtype=np.float32),
            "core_start": np.asarray([0], dtype=np.int32),
            "reverse_binding": np.asarray([False], dtype=np.bool_),
        }

    def fake_release(device, torch_mod):
        assert torch_mod is fake_torch
        events.append(f"release:{device}")

    class _TrackingStdout(io.StringIO):
        def write(self, s):
            if WARM_RESPONSE_PREFIX in s:
                payload = json.loads(s.split(WARM_RESPONSE_PREFIX, 1)[1])
                events.append(f"emit:ok={payload['ok']}")
            return super().write(s)

    stdin_lines = "\n".join([
        json.dumps({"op": "predict", "input_path": str(in_ok), "output_path": str(out_ok), "batch_size": 256}),
        json.dumps({"op": "predict", "input_path": str(in_bad), "output_path": str(out_bad), "batch_size": 256}),
        json.dumps({"op": "shutdown"}),
    ]) + "\n"

    monkeypatch.setattr(dm, "_load_deepmhciipro_state", fake_load)
    monkeypatch.setattr(dm, "_score_deepmhciipro_batch", fake_score)
    monkeypatch.setattr(dm, "release_device_memory", fake_release)
    monkeypatch.setattr(sys, "stdin", io.StringIO(stdin_lines))
    proto_out = _TrackingStdout()
    monkeypatch.setattr(sys, "stdout", proto_out)

    rc = dm._serve(
        tmp_path,
        use_context=False,
        start_id=0,
        num_models=1,
        device_name="cuda:0",
        precision_name="fp32",
        weight_prefix="PMC",
    )
    assert rc == 0
    assert events == [
        "load",
        "score:DRB1_0101",
        "release:cuda:0",
        "emit:ok=True",
        "score:BAD_ALLELE",
        "release:cuda:0",
        "emit:ok=False",
        "emit:ok=True",
    ]


def test_release_model_memory_unloads_and_reloads_live_caphla_instance(monkeypatch, tmp_path):
    import csv
    from tests.snapshot_fixtures import populate_snapshot
    import mhctools.caphla as caphla_mod

    populate_snapshot(tmp_path, "caphla")
    with (tmp_path / "HLA_library.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(("Allele Name", "MHC pseudo-seq"))
        writer.writerow(("HLA-A*02:01", "A" * 34))

    release_model_memory(close_workers=False, empty_device_cache=False)
    load_calls = 0

    def fake_load_for_device(self, device_str):
        nonlocal load_calls
        load_calls += 1
        models = [object()]
        caphla_mod._MODEL_CACHE[(str(tmp_path), "el", device_str)] = models
        return {"el": models}

    monkeypatch.setattr(caphla_mod.CapHLA_EL, "_load_models_for_device", fake_load_for_device)
    pred = caphla_mod.CapHLA_EL(["HLA-A*02:01"], caphla_path=str(tmp_path), device="cpu")
    pred._ensure_loaded()
    assert load_calls == 1
    assert "el" in pred._models
    assert len(caphla_mod._MODEL_CACHE) == 1

    counts = release_model_memory(close_workers=False, empty_device_cache=False)
    assert counts["caphla"] == 1
    assert counts["loaded_instances"] >= 1
    assert pred._models == {}
    assert caphla_mod._MODEL_CACHE == {}

    # Subsequent call transparently reloads into the same live predictor instance.
    pred._ensure_loaded()
    assert load_calls == 2
    assert "el" in pred._models
    release_model_memory(close_workers=False, empty_device_cache=False)


