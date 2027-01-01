# Copyright (c) 2026 Mount Sinai School of Medicine
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0

"""Unit tests for hardware auto-detection and capability-matched execution planning."""

from __future__ import annotations

import json
import logging

import pytest

from mhctools import (
    ExecutionPlan,
    GpuDevice,
    HardwareProfile,
    PredictorCapabilities,
    clear_hardware_cache,
    detect_hardware,
    parse_cuda_visible_devices,
    plan_execution,
    shard_across_devices,
)
from mhctools.cli.script import main
from mhctools.hardware import (
    GIB,
    MIB,
    detect_cpu_count,
    detect_host_ram_bytes,
)


def _gpu(index: int, name: str, total_gib: int, free_gib: int) -> GpuDevice:
    return GpuDevice(
        index=index,
        name=name,
        total_vram_bytes=total_gib * GIB,
        free_vram_bytes=free_gib * GIB,
    )


def test_parse_cuda_visible_devices():
    assert parse_cuda_visible_devices(None) is None
    assert parse_cuda_visible_devices("") == ()
    assert parse_cuda_visible_devices("   ") == ()
    assert parse_cuda_visible_devices("-1") == ()
    assert parse_cuda_visible_devices("none") == ()
    assert parse_cuda_visible_devices("NoDevFiles") == ()
    assert parse_cuda_visible_devices("0") == ("0",)
    assert parse_cuda_visible_devices("1, 3") == ("1", "3")
    assert parse_cuda_visible_devices("GPU-abc,GPU-def") == ("GPU-abc", "GPU-def")


def test_cgroup_cpu_and_ram_detection(tmp_path):
    # Cgroup v2 CPU quota: 2.5 cores -> 2 effective CPUs
    v2_cpu = tmp_path / "cpu.max"
    v2_cpu.write_text("250000 100000\n", encoding="utf-8")
    assert detect_cpu_count(
        cgroup_v2_cpu_max=v2_cpu,
        cgroup_v1_quota=tmp_path / "missing_q",
        cgroup_v1_period=tmp_path / "missing_p",
    ) <= 2

    # Cgroup v2 "max" falls through to v1 quota: 1 core
    v2_cpu.write_text("max 100000\n", encoding="utf-8")
    v1_q = tmp_path / "cfs_quota"
    v1_p = tmp_path / "cfs_period"
    v1_q.write_text("100000\n", encoding="utf-8")
    v1_p.write_text("100000\n", encoding="utf-8")
    assert detect_cpu_count(
        cgroup_v2_cpu_max=v2_cpu,
        cgroup_v1_quota=v1_q,
        cgroup_v1_period=v1_p,
    ) == 1

    # Cgroup v2 RAM limit: 4 GiB max - 1 GiB current = 3 GiB available
    meminfo = tmp_path / "meminfo"
    meminfo.write_text("MemTotal:       67108864 kB\nMemAvailable:   33554432 kB\n", encoding="utf-8")
    v2_max = tmp_path / "memory.max"
    v2_cur = tmp_path / "memory.current"
    v2_max.write_text(str(4 * GIB), encoding="utf-8")
    v2_cur.write_text(str(1 * GIB), encoding="utf-8")
    assert detect_host_ram_bytes(
        cgroup_v2_mem_max=v2_max,
        cgroup_v2_mem_current=v2_cur,
        cgroup_v1_mem_limit=tmp_path / "m1_lim",
        cgroup_v1_mem_usage=tmp_path / "m1_use",
        proc_meminfo=meminfo,
    ) == 3 * GIB

    # Cgroup v2 "max" + v1 sentinel falls back to MemAvailable from /proc/meminfo
    v2_max.write_text("max\n", encoding="utf-8")
    v1_lim = tmp_path / "m1_lim"
    v1_lim.write_text(str(1 << 62), encoding="utf-8")
    assert detect_host_ram_bytes(
        cgroup_v2_mem_max=v2_max,
        cgroup_v2_mem_current=v2_cur,
        cgroup_v1_mem_limit=v1_lim,
        cgroup_v1_mem_usage=tmp_path / "m1_use",
        proc_meminfo=meminfo,
    ) == 33554432 * 1024


def test_plan_execution_cuda_single_and_multi_gpu(monkeypatch):
    monkeypatch.delenv("MHCTOOLS_DEVICE", raising=False)
    monkeypatch.delenv("MHCTOOLS_NUM_WORKERS", raising=False)

    caps = PredictorCapabilities(
        supported_backends=("cuda", "mps", "cpu"),
        supports_multi_gpu=True,
        min_vram_bytes=4 * GIB,
        default_batch_size_by_backend=(("cuda", 8192), ("mps", 4096), ("cpu", 1024)),
        multi_gpu_min_workload=10_000,
    )
    hw = HardwareProfile(
        cuda_devices=(
            _gpu(0, "NVIDIA L4", 24, 18),
            _gpu(1, "NVIDIA L4", 24, 22),
        ),
        mps_available=False,
        cpu_count=16,
        host_ram_bytes=64 * GIB,
        docker_available=True,
    )

    # Small workload picks the single GPU with more free VRAM (cuda:1).
    small = plan_execution(caps, workload_size=500, hardware=hw, predictor_name="BigMHC_EL")
    assert isinstance(small, ExecutionPlan)
    assert small.backend == "cuda"
    assert small.device == "cuda:1"
    assert small.devices == ("cuda:1",)
    assert small.num_workers == 1
    assert small.batch_size == 8192
    assert "cuda:1" in small.summary("BigMHC_EL")

    # Large workload fans out across both GPUs.
    large = plan_execution(caps, workload_size=50_000, hardware=hw, predictor_name="BigMHC_EL")
    assert large.backend == "cuda"
    assert large.devices == ("cuda:1", "cuda:0")
    assert large.num_workers == 2

    # Explicit GPU index selects cuda:0 directly.
    pinned = plan_execution(caps, device="cuda:0", hardware=hw, predictor_name="BigMHC_EL")
    assert pinned.device == "cuda:0"
    assert pinned.devices == ("cuda:0",)
    assert pinned.num_workers == 1


def test_plan_execution_low_vram_falls_back_to_mps_or_cpu(monkeypatch):
    monkeypatch.delenv("MHCTOOLS_DEVICE", raising=False)
    monkeypatch.delenv("MHCTOOLS_NUM_WORKERS", raising=False)

    caps = PredictorCapabilities(
        supported_backends=("cuda", "mps", "cpu"),
        min_vram_bytes=8 * GIB,
        default_batch_size_by_backend=(("cuda", 4096), ("mps", 2048), ("cpu", 512)),
    )
    low_vram_cuda = HardwareProfile(
        cuda_devices=(_gpu(0, "NVIDIA T4", 16, 2),),
        mps_available=False,
        cpu_count=8,
        host_ram_bytes=32 * GIB,
        docker_available=False,
    )
    plan = plan_execution(caps, hardware=low_vram_cuda, predictor_name="CapHLA")
    assert plan.backend == "cpu"
    assert plan.device == "cpu"
    assert plan.batch_size == 512

    apple_mps = HardwareProfile(
        cuda_devices=(),
        mps_available=True,
        cpu_count=10,
        host_ram_bytes=32 * GIB,
        docker_available=False,
    )
    mps_plan = plan_execution(caps, hardware=apple_mps, predictor_name="CapHLA")
    assert mps_plan.backend == "mps"
    assert mps_plan.device == "mps"
    assert mps_plan.batch_size == 2048

    # MPS-unsafe predictor skips MPS even on Apple Silicon.
    cuda_or_cpu = PredictorCapabilities(
        supported_backends=("cuda", "cpu"),
        default_batch_size_by_backend=(("cuda", 4096), ("cpu", 256)),
    )
    safe_plan = plan_execution(cuda_or_cpu, hardware=apple_mps, predictor_name="DeepTAP")
    assert safe_plan.backend == "cpu"
    assert safe_plan.batch_size == 256


def test_plan_execution_cpu_multiprocess_ram_and_workload_clamping(monkeypatch):
    monkeypatch.delenv("MHCTOOLS_DEVICE", raising=False)
    monkeypatch.delenv("MHCTOOLS_NUM_WORKERS", raising=False)

    caps = PredictorCapabilities(
        supported_backends=("cpu_multiprocess", "cpu"),
        supports_multiprocess=True,
        threads_per_worker=1,
        host_ram_per_worker_bytes=2 * GIB,
        min_items_per_worker=100,
    )
    # 32 CPUs but low Docker cgroup RAM (8 GiB -> 6 GiB usable -> max 3 workers)
    low_ram_docker = HardwareProfile(
        cuda_devices=(),
        mps_available=False,
        cpu_count=32,
        host_ram_bytes=8 * GIB,
        docker_available=True,
    )
    plan = plan_execution(caps, workload_size=10_000, hardware=low_ram_docker, predictor_name="HLApollo")
    assert plan.backend == "cpu_multiprocess"
    assert plan.num_workers == 3
    assert dict(plan.env_overrides)["OMP_NUM_THREADS"] == "1"

    # Tiny workload (20 peptides) must not spawn 16 workers.
    tiny = plan_execution(caps, workload_size=20, hardware=low_ram_docker, predictor_name="HLApollo")
    assert tiny.num_workers == 1
    assert tiny.backend == "cpu"
    assert tiny.env_overrides == ()

    # Explicit cpu:4 on ample workload honors 4 workers.
    explicit = plan_execution(caps, device="cpu:4", workload_size=10_000, hardware=low_ram_docker)
    assert explicit.num_workers == 4
    assert explicit.backend == "cpu_multiprocess"


def test_plan_execution_explicit_overrides_fail_loudly(monkeypatch):
    monkeypatch.delenv("MHCTOOLS_DEVICE", raising=False)
    monkeypatch.delenv("MHCTOOLS_NUM_WORKERS", raising=False)

    cpu_only = HardwareProfile(
        cuda_devices=(),
        mps_available=False,
        cpu_count=8,
        host_ram_bytes=16 * GIB,
        docker_available=False,
    )
    torch_caps = PredictorCapabilities(supported_backends=("cuda", "mps", "cpu"))
    cpu_caps = PredictorCapabilities(supported_backends=("cpu_multiprocess", "cpu"), supports_multiprocess=True)

    with pytest.raises(RuntimeError, match="no CUDA GPU"):
        plan_execution(torch_caps, device="cuda", hardware=cpu_only, predictor_name="BigMHC")
    with pytest.raises(RuntimeError, match="MPS is not available"):
        plan_execution(torch_caps, device="mps", hardware=cpu_only, predictor_name="BigMHC")
    with pytest.raises(ValueError, match="does not support CUDA"):
        plan_execution(cpu_caps, device="cuda", hardware=cpu_only, predictor_name="NetMHCpan")
    with pytest.raises(ValueError, match="Invalid device"):
        plan_execution(torch_caps, device="tpu:0", hardware=cpu_only)

    one_gpu = HardwareProfile(
        cuda_devices=(_gpu(0, "L4", 24, 20),),
        mps_available=False,
        cpu_count=8,
        host_ram_bytes=16 * GIB,
        docker_available=False,
    )
    with pytest.raises(ValueError, match="only \\['cuda:0'\\] are visible"):
        plan_execution(torch_caps, device="cuda:2", hardware=one_gpu)


def test_plan_execution_env_overrides_and_logging(monkeypatch, caplog):
    hw = HardwareProfile(
        cuda_devices=(_gpu(0, "NVIDIA L4", 24, 20),),
        mps_available=False,
        cpu_count=8,
        host_ram_bytes=32 * GIB,
        docker_available=False,
    )
    caps = PredictorCapabilities(
        supported_backends=("cuda", "cpu"),
        default_batch_size_by_backend=(("cuda", 4096), ("cpu", 512)),
    )
    monkeypatch.setenv("MHCTOOLS_DEVICE", "cpu")
    with caplog.at_level(logging.INFO, logger="mhctools.hardware"):
        plan = plan_execution(caps, workload_size=1000, hardware=hw, predictor_name="BigMHC_EL")
    assert plan.backend == "cpu"
    assert plan.batch_size == 512
    assert any("BigMHC_EL: using cpu" in rec.message for rec in caplog.records)

    monkeypatch.setenv("MHCTOOLS_NUM_WORKERS", "not-an-int")
    with pytest.raises(ValueError, match="MHCTOOLS_NUM_WORKERS"):
        plan_execution(caps, hardware=hw)


def test_detect_hardware_and_cli_subcommand(monkeypatch, capsys):
    clear_hardware_cache()
    profile = detect_hardware(probe_torch=False, probe_docker=False)
    assert profile.cpu_count >= 1
    assert profile.to_dict()["cpu_count"] == profile.cpu_count

    mock_profile = HardwareProfile(
        cuda_devices=(_gpu(0, "NVIDIA A100", 80, 76),),
        mps_available=False,
        cpu_count=16,
        host_ram_bytes=128 * GIB,
        docker_available=True,
        platform="Linux x86_64",
    )
    monkeypatch.setattr("mhctools.cli.hardware.detect_hardware", lambda **kw: mock_profile)
    monkeypatch.setenv("MHCTOOLS_DEVICE", "cuda:0")

    rc = main(["hardware"])
    assert rc == 0
    out = capsys.readouterr().out
    assert "NVIDIA A100" in out
    assert "MHCTOOLS_DEVICE" in out

    rc_json = main(["hardware", "--json"])
    assert rc_json == 0
    payload = json.loads(capsys.readouterr().out)
    assert payload["cpu_count"] == 16
    assert payload["cuda_devices"][0]["name"] == "NVIDIA A100"
    assert payload["mhctools_device"] == "cuda:0"


def test_capabilities_validation_errors():
    with pytest.raises(ValueError, match="non-empty"):
        PredictorCapabilities(supported_backends=())
    with pytest.raises(ValueError, match="Unknown backend"):
        PredictorCapabilities(supported_backends=("rocm",))
    with pytest.raises(ValueError, match="threads_per_worker"):
        PredictorCapabilities(supported_backends=("cpu",), threads_per_worker=0)
    with pytest.raises(ValueError, match="Batch size"):
        PredictorCapabilities(
            supported_backends=("cpu",),
            default_batch_size_by_backend=(("cpu", 0),),
        )
    assert MIB == 1024 * 1024


def test_pytorch_predictors_auto_plan_execution(monkeypatch, tmp_path, hlaiipred_catalog):
    from mhctools import (
        AEGIS,
        BigMHC,
        BigMHC_EL,
        CapHLA,
        CapHLA_EL,
        DeepMHCIIpro,
        DeepTAP,
        GraphPMHC,
        HLAIIPred,
        MHCPrime,
        PREpiBind,
        Pepsickle,
    )
    from tests.snapshot_fixtures import populate_snapshot
    from tests.test_aegis import _write_fake_aegis_tree
    from tests.test_deepmhciipro import _make_fake_deepmhciipro_home
    from tests.test_graph_pmhc import _make_fake_graph_pmhc_home

    monkeypatch.delenv("MHCTOOLS_DEVICE", raising=False)
    monkeypatch.delenv("MHCTOOLS_NUM_WORKERS", raising=False)

    bigmhc_home = populate_snapshot(tmp_path / "bigmhc", "bigmhc")
    caphla_home = populate_snapshot(tmp_path / "caphla", "caphla")
    (caphla_home / "HLA_library.csv").write_text(
        "Allele Name,MHC pseudo-seq\nHLA-A*02:01," + ("A" * 34) + "\n",
        encoding="utf-8",
    )
    graph_home = _make_fake_graph_pmhc_home(tmp_path / "gpmhc")
    aegis_home = _write_fake_aegis_tree(tmp_path / "aegis", seeds=(0,))
    dmhc_home = _make_fake_deepmhciipro_home(tmp_path / "dmhc")

    cuda_hw = HardwareProfile(
        cuda_devices=(_gpu(0, "NVIDIA L4", 24, 20),),
        mps_available=False,
        cpu_count=16,
        host_ram_bytes=64 * GIB,
        docker_available=True,
    )
    mps_hw = HardwareProfile(
        cuda_devices=(),
        mps_available=True,
        cpu_count=10,
        host_ram_bytes=32 * GIB,
        docker_available=False,
    )
    cpu_hw = HardwareProfile(
        cuda_devices=(),
        mps_available=False,
        cpu_count=8,
        host_ram_bytes=16 * GIB,
        docker_available=False,
    )

    # CUDA host auto-selects cuda:0 and GPU batch sizes.
    monkeypatch.setattr("mhctools.hardware.detect_hardware", lambda **kw: cuda_hw)
    big_cuda = BigMHC_EL(["HLA-A*02:01"], bigmhc_path=str(bigmhc_home))
    assert big_cuda.device == "cuda:0"
    assert big_cuda.max_batch_size == 8192
    assert big_cuda.batch_size == 8192
    cap_cuda = CapHLA_EL(["HLA-A*02:01"], caphla_path=str(caphla_home))
    assert cap_cuda.device == "cuda:0" and cap_cuda.batch_size == 2048
    gpmhc_cuda = GraphPMHC(["HLA-DRB1*01:01"], graph_pmhc_path=graph_home)
    assert gpmhc_cuda.device == "cuda:0" and gpmhc_cuda.batch_size == 256
    aegis_cuda = AEGIS(["HLA-DRB1*01:01"], aegis_path=aegis_home, seeds=(0,))
    assert aegis_cuda.device == "cuda:0" and aegis_cuda.batch_size == 2048
    dmhc_cuda = DeepMHCIIpro(["HLA-DRB1*01:01"], deepmhciipro_home=dmhc_home)
    assert dmhc_cuda.device == "cuda:0" and dmhc_cuda.batch_size == 4096
    prime_cuda = MHCPrime(["HLA-A*02:01"])
    assert prime_cuda.device == "cuda:0" and prime_cuda.batch_size == 512
    hlaii_cuda = HLAIIPred(["HLA-DRB1*01:01"])
    assert hlaii_cuda.device == "cuda:0" and hlaii_cuda.batch_size == 2048
    prepi_cuda = PREpiBind(["HLA-DRB1*01:01"])
    assert prepi_cuda.device == "cuda:0" and prepi_cuda.batch_size == 512

    # Apple Silicon MPS host picks MPS for MPS-safe models and CPU for PREpiBind.
    monkeypatch.setattr("mhctools.hardware.detect_hardware", lambda **kw: mps_hw)
    assert BigMHC(["HLA-A*02:01"], bigmhc_path=str(bigmhc_home)).device == "mps"
    assert CapHLA(["HLA-A*02:01"], caphla_path=str(caphla_home)).batch_size == 1024
    assert GraphPMHC(["HLA-DRB1*01:01"], graph_pmhc_path=graph_home).batch_size == 128
    assert AEGIS(["HLA-DRB1*01:01"], aegis_path=aegis_home, seeds=(0,)).batch_size == 1024
    assert DeepMHCIIpro(["HLA-DRB1*01:01"], deepmhciipro_home=dmhc_home).batch_size == 1024
    assert MHCPrime(["HLA-A*02:01"]).device == "mps"
    assert HLAIIPred(["HLA-DRB1*01:01"]).device == "mps"
    prepi_mps = PREpiBind(["HLA-DRB1*01:01"])
    assert prepi_mps.device == "cpu" and prepi_mps.batch_size == 64

    # CPU-only host selects CPU defaults and rejects explicit CUDA loudly.
    monkeypatch.setattr("mhctools.hardware.detect_hardware", lambda **kw: cpu_hw)
    big_cpu = BigMHC(["HLA-A*02:01"], bigmhc_path=str(bigmhc_home), batch_size=512)
    assert big_cpu.device == "cpu" and big_cpu.max_batch_size == 512
    with pytest.raises(ValueError, match="not both"):
        BigMHC(
            ["HLA-A*02:01"],
            bigmhc_path=str(bigmhc_home),
            max_batch_size=512,
            batch_size=256,
        )
    for factory in (
        lambda: BigMHC(["HLA-A*02:01"], bigmhc_path=str(bigmhc_home), device="cuda"),
        lambda: CapHLA(["HLA-A*02:01"], caphla_path=str(caphla_home), device="cuda"),
        lambda: GraphPMHC(["HLA-DRB1*01:01"], graph_pmhc_path=graph_home, device="cuda"),
        lambda: AEGIS(["HLA-DRB1*01:01"], aegis_path=aegis_home, seeds=(0,), device="cuda"),
        lambda: DeepMHCIIpro(["HLA-DRB1*01:01"], deepmhciipro_home=dmhc_home, device="cuda"),
        lambda: MHCPrime(["HLA-A*02:01"], device="cuda"),
        lambda: DeepTAP(deeptap_home=str(populate_snapshot(tmp_path / "deeptap", "deeptap")), device="cuda"),
        lambda: Pepsickle(device="cuda"),
    ):
        with pytest.raises(RuntimeError, match="no CUDA GPU"):
            factory()

    assert DeepTAP.capabilities().supported_backends == ("cuda", "mps", "cpu")
    assert DeepTAP.capabilities().supports_multi_gpu is True
    assert Pepsickle.capabilities().supported_backends == ("cuda", "mps", "cpu")


def test_checkpoint_models_forward_device_and_batch_size(monkeypatch, tmp_path, hlaiipred_catalog):
    from mhctools import HLAIIPred, MHCPrime, PREpiBind

    monkeypatch.setenv("MHCTOOLS_DATA_DIR", str(tmp_path))
    seen: list[tuple[str, str, int | None]] = []

    def fake_run_checkpoint(status, pairs, checkpoint="", **kwargs):
        seen.append((status.name, kwargs["device"], kwargs["batch_size"]))
        if status.name == "mhcprime":
            return [(-10.0, 2.0)] * len(pairs)
        return [(0.5, None)] * len(pairs)

    monkeypatch.setattr("mhctools.checkpoint_models.run_checkpoint", fake_run_checkpoint)

    MHCPrime(["HLA-A*02:01"], device="cpu", batch_size=32).predict(["AAGIGILTV"])
    HLAIIPred(["HLA-DRB1*01:01"], device="cpu", batch_size=16).predict(["PVSKMRMATPLLMQA"])
    PREpiBind(["HLA-DRB1*01:01"], device="cpu", batch_size=8).predict(["PVSKMRMATPLLMQA"])
    assert seen == [
        ("mhcprime", "cpu", 32),
        ("hlaiipred", "cpu", 16),
        ("prepibind", "cpu", 8),
    ]


def test_commandline_predictor_num_workers_env_overrides_and_caps(monkeypatch, tmp_path):
    from mhctools import (
        NetMHC3,
        NetMHCIIpan43,
        NetMHCpan42,
        NetMHCstabpan,
    )
    from mhctools.base_commandline_predictor import BaseCommandlinePredictor
    from mhctools.pred import Kind, Prediction

    monkeypatch.delenv("MHCTOOLS_DEVICE", raising=False)
    monkeypatch.delenv("MHCTOOLS_NUM_WORKERS", raising=False)

    assert BaseCommandlinePredictor.capabilities().supports_multiprocess is True
    assert NetMHCpan42.capabilities().supported_backends == ("cpu_multiprocess", "cpu")
    assert NetMHCIIpan43.capabilities().supported_backends == ("cpu_multiprocess", "cpu")
    assert NetMHCstabpan.capabilities().supported_backends == ("cpu_multiprocess", "cpu")
    assert NetMHC3.capabilities().supports_multiprocess is False
    assert NetMHC3.capabilities().supported_backends == ("cpu",)

    # Simulate 16-CPU container with 3 GiB RAM (usable 1 GiB -> 2 workers at 512 MiB/worker).
    tight_ram_hw = HardwareProfile(
        cuda_devices=(),
        mps_available=False,
        cpu_count=16,
        host_ram_bytes=3 * GIB,
        docker_available=True,
    )
    monkeypatch.setattr("mhctools.hardware.detect_hardware", lambda **kw: tight_ram_hw)
    monkeypatch.setattr(
        BaseCommandlinePredictor,
        "_determine_supported_alleles",
        staticmethod(lambda *args: frozenset({"HLA-A02:01", "HLA-B07:02", "HLA-C07:02"})),
    )

    with pytest.raises(ValueError, match="not both"):
        BaseCommandlinePredictor(
            program_name="fakepan",
            alleles=["HLA-A*02:01"],
            parse_output_fn=None,
            supported_alleles_flag="-listMHC",
            input_file_flag="-f",
            length_flag="-l",
            allele_flag="-a",
            process_limit=2,
            num_workers=4,
        )

    captured_calls: list[dict] = []

    def fake_run(commands, **kwargs):
        captured_calls.append({
            "n_commands": len(commands),
            "process_limit": kwargs.get("process_limit"),
            "env": kwargs.get("env"),
        })
        for output, cmd in commands.items():
            alleles = cmd[cmd.index("-a") + 1].split(",")
            output.write(json.dumps(alleles))
            output.flush()

    monkeypatch.setattr(
        "mhctools.base_commandline_predictor.run_multiple_commands_redirect_stdout",
        fake_run,
    )

    def parse_preds(stdout, sequence_key_mapping, predictor_name):
        return [
            Prediction(
                kind=Kind.pMHC_affinity,
                score=0.9,
                value=25.0,
                peptide="SIINFEKL",
                allele=allele.replace("HLA-A02:01", "HLA-A*02:01")
                             .replace("HLA-B07:02", "HLA-B*07:02")
                             .replace("HLA-C07:02", "HLA-C*07:02"),
                predictor_name=predictor_name,
            )
            for allele in json.loads(stdout)
        ]

    # 3 alleles, max_alleles_per_command=1 -> 3 commands, clamped to 2 workers by RAM.
    pred = BaseCommandlinePredictor(
        program_name="fakepan",
        alleles=["HLA-A*02:01", "HLA-B*07:02", "HLA-C*07:02"],
        parse_output_fn=None,
        parse_to_preds_fn=parse_preds,
        supported_alleles_flag="-listMHC",
        input_file_flag="-f",
        length_flag="-l",
        allele_flag="-a",
        max_alleles_per_command=1,
        num_workers="auto",
    )
    pred.predict(["SIINFEKL"])
    assert len(captured_calls) == 1
    assert captured_calls[0]["n_commands"] == 3
    assert captured_calls[0]["process_limit"] == 2
    assert captured_calls[0]["env"]["OMP_NUM_THREADS"] == "1"
    assert captured_calls[0]["env"]["MKL_NUM_THREADS"] == "1"
    assert captured_calls[0]["env"]["OPENBLAS_NUM_THREADS"] == "1"
    assert pred._auto_allele_group_size(n_alleles=6, n_input_files=1) == 3

    # Single-command run clamps to 1 worker and does not inject thread overrides.
    captured_calls.clear()
    single = BaseCommandlinePredictor(
        program_name="fakepan",
        alleles=["HLA-A*02:01"],
        parse_output_fn=None,
        parse_to_preds_fn=parse_preds,
        supported_alleles_flag="-listMHC",
        input_file_flag="-f",
        length_flag="-l",
        allele_flag="-a",
        max_alleles_per_command=1,
    )
    single.predict(["SIINFEKL"])
    assert captured_calls[0]["process_limit"] == 1
    assert captured_calls[0]["env"] is None

    # MHCTOOLS_NUM_WORKERS override is honored when process_limit=-1.
    monkeypatch.setenv("MHCTOOLS_NUM_WORKERS", "3")
    captured_calls.clear()
    pred_env = BaseCommandlinePredictor(
        program_name="fakepan",
        alleles=["HLA-A*02:01", "HLA-B*07:02", "HLA-C*07:02"],
        parse_output_fn=None,
        parse_to_preds_fn=parse_preds,
        supported_alleles_flag="-listMHC",
        input_file_flag="-f",
        length_flag="-l",
        allele_flag="-a",
        max_alleles_per_command=1,
    )
    pred_env.predict(["SIINFEKL"])
    assert captured_calls[0]["process_limit"] == 3


def test_hlapollo_auto_num_workers_clamps_by_ram_and_workload(monkeypatch, tmp_path):
    from mhctools import HLApollo
    from tests.test_hlapollo import _fake_hlapollo_binary

    monkeypatch.delenv("MHCTOOLS_DEVICE", raising=False)
    monkeypatch.delenv("MHCTOOLS_NUM_WORKERS", raising=False)

    # 8 GiB RAM -> 6 GiB usable -> max 3 HLApollo workers (2 GiB/worker).
    low_ram_hw = HardwareProfile(
        cuda_devices=(),
        mps_available=False,
        cpu_count=16,
        host_ram_bytes=8 * GIB,
        docker_available=True,
    )
    monkeypatch.setattr("mhctools.hardware.detect_hardware", lambda **kw: low_ram_hw)

    log_file = tmp_path / "hlapollo.log"
    fake_bin = _fake_hlapollo_binary(tmp_path, log_file=log_file)

    with pytest.raises(ValueError, match="not both"):
        HLApollo(
            alleles=["HLA-A*02:01"],
            program_name=fake_bin,
            process_limit=2,
            num_workers=4,
        )

    pred = HLApollo(
        alleles=["HLA-A*02:01", "HLA-B*27:05"],
        program_name=fake_bin,
        chunk_size=2,
    )
    assert pred.capabilities().supports_multiprocess is True

    # Small workload (1 peptide x 2 alleles = 2 rows <= chunk_size): 1 worker.
    pred.predict(["GILGFVFTL"])
    assert len(log_file.read_text().splitlines()) == 1

    # Larger workload (6 peptides x 2 alleles = 12 rows): clamped to 3 RAM-safe workers.
    log_file.write_text("", encoding="utf-8")
    peptides = [
        "GILGFVFTL", "NLVPMVATV", "SIINFEKLL",
        "YLQPRTFLL", "ELAGIGILTV", "SLLMWITQC",
    ]
    res = pred.predict(peptides)
    assert len(res) == 6
    assert [r.preds[0].peptide for r in res] == peptides
    assert len(log_file.read_text().splitlines()) == 3
    assert pred.execution_plan.num_workers == 3


def test_mixmhcpred_auto_sharding_preserves_order_and_sets_omp_threads(monkeypatch, tmp_path):
    import stat
    import sys
    import textwrap
    from mhctools import MixMHCpred

    monkeypatch.delenv("MHCTOOLS_DEVICE", raising=False)
    monkeypatch.delenv("MHCTOOLS_NUM_WORKERS", raising=False)

    log_file = tmp_path / "mix.log"
    fake_mix = tmp_path / "MixMHCpred"
    fake_mix.write_text(
        f"#!{sys.executable}\n"
        + textwrap.dedent(f"""\
            import os, sys
            args = sys.argv[1:]
            if "--help" in args:
                print("MixMHCpred (v3.0)")
                sys.exit(0)
            in_path = args[args.index("-i") + 1]
            out_path = args[args.index("-o") + 1]
            peps = [line.strip() for line in open(in_path) if line.strip()]
            with open({str(log_file)!r}, "a") as lf:
                lf.write(
                    f"n={{len(peps)}} omp={{os.environ.get('OMP_NUM_THREADS')}} "
                    f"mkl={{os.environ.get('MKL_NUM_THREADS')}} "
                    f"blas={{os.environ.get('OPENBLAS_NUM_THREADS')}}\\n"
                )
            with open(out_path, "w") as out:
                out.write("# Output from MixMHCpred (v3.0)\\n")
                out.write("Peptide\\tScore_bestAllele\\tBestAllele\\t%Rank_bestAllele\\tScore_A0201\\t%Rank_A0201\\n")
                for pep in peps:
                    score = round(sum(ord(c) for c in pep) / 1000.0, 4)
                    out.write(f"{{pep}}\\t{{score}}\\tA0201\\t1.0\\t{{score}}\\t1.0\\n")
        """),
        encoding="utf-8",
    )
    fake_mix.chmod(fake_mix.stat().st_mode | stat.S_IXUSR)

    pred = MixMHCpred(
        alleles=["HLA-A*02:01"],
        program_name=str(fake_mix),
        num_workers=2,
        chunk_size=2,
    )
    assert pred.capabilities().supports_multiprocess is True

    peptides = [
        "SIINFEKL", "GILGFVFTL", "NLVPMVATV",
        "YLQPRTFLL", "SLLMWITQC", "LLGATCMFV",
    ]
    detailed = pred.predict_detailed(peptides)
    assert detailed.table["Peptide"].tolist() == peptides
    assert [r.preds[0].peptide for r in detailed.predictions] == peptides
    lines = [line for line in log_file.read_text().splitlines() if line.strip()]
    assert len(lines) == 2
    assert all("omp=1 mkl=1 blas=1" in line for line in lines)

    # Persistent output_dir stays single-process to avoid clobbering files.
    log_file.write_text("", encoding="utf-8")
    out_dir = tmp_path / "artifacts"
    detailed_dir = pred.predict_detailed(peptides, output_dir=out_dir)
    assert detailed_dir.table["Peptide"].tolist() == peptides
    assert len([line for line in log_file.read_text().splitlines() if line.strip()]) == 1


def test_shard_across_devices_ordering_thresholds_and_validation():
    assert shard_across_devices([], ("cuda:0", "cuda:1"), lambda d, s: s) == []
    with pytest.raises(ValueError, match="non-empty"):
        shard_across_devices([1, 2], (), lambda d, s: s)

    seen_small: list[tuple[str, list[int]]] = []
    out_small = shard_across_devices(
        [10, 20, 30],
        ("cuda:1", "cuda:0"),
        lambda dev, shard: seen_small.append((dev, list(shard))) or [x * 2 for x in shard],
        min_workload=10,
    )
    assert out_small == [20, 40, 60]
    assert seen_small == [("cuda:1", [10, 20, 30])]

    seen_multi: dict[str, list[int]] = {}

    def worker(dev: str, shard: list[int]) -> list[str]:
        seen_multi[dev] = list(shard)
        return [f"{dev}:{x}" for x in shard]

    out = shard_across_devices([0, 1, 2, 3, 4], ("cuda:1", "cuda:0"), worker)
    assert out == ["cuda:1:0", "cuda:1:1", "cuda:1:2", "cuda:0:3", "cuda:0:4"]
    assert seen_multi == {"cuda:1": [0, 1, 2], "cuda:0": [3, 4]}

    with pytest.raises(RuntimeError, match="returned 1 items for shard of length 2"):
        shard_across_devices([0, 1, 2, 3], ("cuda:0", "cuda:1"), lambda dev, shard: [0])


def test_multi_gpu_sharding_fans_out_across_pytorch_predictors(monkeypatch, tmp_path):
    from mhctools import AEGIS, BigMHC_EL, CapHLA_EL, GraphPMHC
    from tests.snapshot_fixtures import populate_snapshot
    from tests.test_aegis import _write_fake_aegis_tree
    from tests.test_graph_pmhc import _make_fake_graph_pmhc_home

    monkeypatch.delenv("MHCTOOLS_DEVICE", raising=False)
    monkeypatch.delenv("MHCTOOLS_NUM_WORKERS", raising=False)

    two_gpu_hw = HardwareProfile(
        cuda_devices=(
            _gpu(0, "NVIDIA L4", 24, 18),
            _gpu(1, "NVIDIA L4", 24, 22),
        ),
        mps_available=False,
        cpu_count=16,
        host_ram_bytes=64 * GIB,
        docker_available=True,
    )
    monkeypatch.setattr("mhctools.hardware.detect_hardware", lambda **kw: two_gpu_hw)

    # BigMHC: num_workers=2 shards across ("cuda:1", "cuda:0") and restores exact order.
    big_home = populate_snapshot(tmp_path / "bigmhc", "bigmhc")
    big = BigMHC_EL(["HLA-A*02:01"], bigmhc_path=str(big_home), num_workers=2)
    big_devices: list[tuple[str, int]] = []
    monkeypatch.setattr(big, "_ensure_loaded", lambda: None)
    monkeypatch.setattr(
        big,
        "_score_unique_on_device",
        lambda shard, dev: (
            big_devices.append((dev, len(shard)))
            or [0.1 + 0.01 * i for i, _ in enumerate(shard)]
        ),
    )
    big_res = big.predict(["SIINFEKL", "GILGFVFTL", "NLVPMVATV", "YLQPRTFLL"])
    assert len(big_res) == 4
    assert sorted(big_devices) == [("cuda:0", 2), ("cuda:1", 2)]

    # CapHLA: num_workers=2 shards across both GPUs.
    cap_home = populate_snapshot(tmp_path / "caphla", "caphla")
    (cap_home / "HLA_library.csv").write_text(
        "Allele Name,MHC pseudo-seq\nHLA-A*02:01," + ("A" * 34) + "\n",
        encoding="utf-8",
    )
    cap = CapHLA_EL(["HLA-A*02:01"], caphla_path=str(cap_home), num_workers=2)
    cap_devices: list[tuple[str, int]] = []
    monkeypatch.setattr(cap, "_ensure_loaded", lambda: None)
    monkeypatch.setattr(
        cap,
        "_score_unique_on_device",
        lambda shard, dev, modes: (
            cap_devices.append((dev, len(shard)))
            or [(0.5,) for _ in shard]
        ),
    )
    cap_res = cap.predict(["SIINFEKL", "GILGFVFTL", "NLVPMVATV", "YLQPRTFLL"])
    assert len(cap_res) == 4
    assert sorted(cap_devices) == [("cuda:0", 2), ("cuda:1", 2)]

    # GraphPMHC: num_workers=2 shards across both GPUs.
    gpmhc_home = _make_fake_graph_pmhc_home(tmp_path / "gpmhc")
    gpmhc = GraphPMHC(["HLA-DRB1*01:01"], graph_pmhc_path=gpmhc_home, num_workers=2)
    gpmhc_devices: list[tuple[str, int]] = []
    monkeypatch.setattr(gpmhc, "_ensure_loaded", lambda: None)
    monkeypatch.setattr(
        gpmhc,
        "_score_unique_on_device",
        lambda shard, dev: (
            gpmhc_devices.append((dev, len(shard)))
            or [(1.5, 0) for _ in shard]
        ),
    )
    gpmhc_res = gpmhc.predict([
        "PKYVKQNTLKLAT", "SHLVEALYLVCGERG", "PVSKMRMATPLLMQA", "AAGIGILTVAAAAAA",
    ])
    assert len(gpmhc_res) == 4
    assert sorted(gpmhc_devices) == [("cuda:0", 2), ("cuda:1", 2)]

    # AEGIS: num_workers=2 shards across both GPUs.
    aegis_home = _write_fake_aegis_tree(tmp_path / "aegis", seeds=(0,))
    aegis = AEGIS(["HLA-DRB1*01:01"], aegis_path=aegis_home, seeds=(0,), num_workers=2)
    aegis_devices: list[tuple[str, int]] = []
    monkeypatch.setattr(aegis, "_ensure_loaded", lambda: None)
    monkeypatch.setattr(
        aegis,
        "_score_unique_pairs_on_device",
        lambda shard, dev: (
            aegis_devices.append((dev, len(shard)))
            or [(0.75, 0.01) for _ in shard]
        ),
    )
    aegis_res = aegis.predict([
        "PKYVKQNTLKLAT", "SHLVEALYLVCGERG", "PVSKMRMATPLLMQA", "AAGIGILTVAAAAAA",
    ])
    assert len(aegis_res) == 4
    assert sorted(aegis_devices) == [("cuda:0", 2), ("cuda:1", 2)]


def test_cli_device_and_num_workers_flags(monkeypatch, tmp_path):
    from mhctools.annotate import parse_annotation_specs
    from mhctools.cli.annotate_table import main as predict_table_main
    from mhctools.cli.args import make_mhc_arg_parser, predictors_from_args
    from tests.snapshot_fixtures import populate_snapshot

    monkeypatch.delenv("MHCTOOLS_DEVICE", raising=False)
    monkeypatch.delenv("MHCTOOLS_NUM_WORKERS", raising=False)

    big_home = populate_snapshot(tmp_path / "bigmhc", "bigmhc")
    parser = make_mhc_arg_parser()

    args = parser.parse_args([
        "--predictor", "bigmhc-el",
        "--predictor-path", str(big_home),
        "--mhc-alleles", "HLA-A*02:01",
        "--device", "cpu",
        "--num-workers", "2",
    ])
    [big_pred] = predictors_from_args(args)
    assert big_pred.device == "cpu"
    assert big_pred._requested_num_workers == 2

    # Invalid --num-workers fails at argparse time.
    with pytest.raises(SystemExit):
        parser.parse_args(["--predictor", "bigmhc-el", "--num-workers", "0"])
    with pytest.raises(SystemExit):
        parser.parse_args(["--predictor", "bigmhc-el", "--num-workers", "many"])

    # Unsupported predictor fails loudly when --device or --num-workers is passed.
    bad_dev_args = parser.parse_args(["--predictor", "calis", "--device", "cpu"])
    with pytest.raises(ValueError, match="--device is not supported"):
        predictors_from_args(bad_dev_args)

    bad_workers_args = parser.parse_args(["--predictor", "calis", "--num-workers", "2"])
    with pytest.raises(ValueError, match="--num-workers is not supported"):
        predictors_from_args(bad_workers_args)

    # parse_annotation_specs forwards device and num_workers into factory.
    monkeypatch.setenv("BIGMHC_DIR", str(big_home))
    [spec] = parse_annotation_specs("bigmhc-el", device="cpu", num_workers=2)
    built = spec.build_predictor(["HLA-A*02:01"])
    assert built.device == "cpu"
    assert built._requested_num_workers == 2

    # predict-table CLI rejects --device on an incompatible predictor before running.
    in_csv = tmp_path / "in.csv"
    out_csv = tmp_path / "out.csv"
    in_csv.write_text("peptide\nSIINFEKL\n", encoding="utf-8")
    with pytest.raises(SystemExit):
        predict_table_main([
            "--input", str(in_csv),
            "--out", str(out_csv),
            "--predictor", "calis",
            "--device", "cpu",
        ])


def test_resolve_precision_and_inference_autocast(monkeypatch):
    from contextlib import nullcontext
    from mhctools.hardware import (
        VALID_PRECISIONS,
        inference_autocast,
        move_tensor_to_device,
        resolve_precision,
    )

    monkeypatch.delenv("MHCTOOLS_PRECISION", raising=False)
    assert VALID_PRECISIONS == ("fp32", "bf16", "fp16", "auto")
    assert resolve_precision(None) == "fp32"
    assert resolve_precision("float32") == "fp32"
    assert resolve_precision("bfloat16") == "bf16"
    assert resolve_precision("float16") == "fp16"
    assert resolve_precision("AUTO") == "auto"

    monkeypatch.setenv("MHCTOOLS_PRECISION", "bf16")
    assert resolve_precision(None) == "bf16"
    assert resolve_precision("fp32") == "fp32"

    with pytest.raises(ValueError, match="precision must be one of"):
        resolve_precision("int8")
    with pytest.raises(ValueError, match="precision must be one of"):
        resolve_precision("")

    torch = pytest.importorskip("torch")
    assert isinstance(inference_autocast(torch, torch.device("cpu"), "fp32"), nullcontext)
    assert isinstance(inference_autocast(torch, torch.device("cpu"), "auto"), nullcontext)

    # bf16 autocast executes cleanly under inference_mode on CPU.
    linear = torch.nn.Linear(8, 4)
    x = torch.randn(6, 8)
    with torch.inference_mode(), inference_autocast(torch, torch.device("cpu"), "bf16"):
        y = linear(x)
    assert y.shape == (6, 4)
    assert not y.requires_grad

    # move_tensor_to_device is a no-op when already on target device.
    same = move_tensor_to_device(x, torch.device("cpu"))
    assert same is x


def test_vectorized_aegis_graph_pmhc_and_spearmint_encoding_parity(tmp_path):
    """Vectorized NumPy LUT + cached allele encoders match scalar references bit-for-bit."""
    import numpy as np
    from mhctools.aegis import _encode_aegis_pair, encode_aegis_pairs
    from mhctools.graph_pmhc import GraphPMHC
    from mhctools.spearmint import (
        CANONICAL_SPEARMINT_MHC_SEQUENCES,
        _ESM_CLS_IDX,
        _ESM_EOS_IDX,
        _ESM_TOK_TO_IDX,
        _ESM_UNK_IDX,
        _encode_esm_array,
    )

    pairs = [
        ("PKYVKQNTLKLAT", "QEFFIASGAAVDAIMWLFLECYDLQRATYHVGFT"),
        ("SHLVEALYLVCGERG", "QEFFIASGAAVDAIMESSYDYFDLQKRNYHVVFT"),
        ("AAGIGILTVAAAAAA", "QEFFIASGAAVDAIMWLFLECYDLQRATYHVGFT"),
    ]
    pseq_cache: dict[str, np.ndarray] = {}
    vec = encode_aegis_pairs(pairs, pseq_cache=pseq_cache)
    ref = np.asarray([_encode_aegis_pair(p, s) for p, s in pairs], dtype=np.int64)
    assert np.array_equal(vec, ref)
    assert len(pseq_cache) == 2

    # GraphPMHC vectorized slot encoding matches _encode_slot_row exactly.
    stub = GraphPMHC.__new__(GraphPMHC)
    stub._mhc_slot_size = 43
    chunk = [
        ("PKYVKQNTLKLAT", 0, "QEFFIASGAAVDAIMWLFLECYDLQRATYHVGFT", "AAA", "GGG"),
        ("SHLVEALYLVCGERG", 1, "QEFFIASGAAVDAIMESSYDYFDLQKRNYHVVFT", "$", "$"),
        ("AAGIGILTVAAAAAA", 0, "QEFFIASGAAVDAIMWLFLECYDLQRATYHVGFT", "M", "KLM"),
    ]
    g_cache: dict[str, np.ndarray] = {}
    g_vec = stub._encode_slot_batch(chunk, g_cache)
    g_ref = np.asarray(
        [stub._encode_slot_row(p, nf, cf, ps) for p, _, ps, nf, cf in chunk],
        dtype=np.int64,
    )
    assert np.array_equal(g_vec, g_ref)
    assert len(g_cache) == 2

    # SPEARMINT vectorized ESM array encoding matches scalar reference.
    seq = CANONICAL_SPEARMINT_MHC_SEQUENCES["HLA-A*02:01"] + "JX"
    expected_esm = (
        [_ESM_CLS_IDX]
        + [_ESM_TOK_TO_IDX.get(ch, _ESM_UNK_IDX) for ch in seq.replace("J", "L")]
        + [_ESM_EOS_IDX]
    )
    assert _encode_esm_array(seq).tolist() == expected_esm


def test_cuda_bf16_non_emulated_fp16_fallback_and_rnn_guard(monkeypatch):
    """Native bf16 detection rejects emulated bf16 on T4, enables optional FP16 fallback,
    and respects the cuDNN RNN CUDA bf16 guard (#999, #1000)."""
    from contextlib import nullcontext
    from types import SimpleNamespace
    from mhctools.hardware import (
        cuda_bf16_supported,
        cuda_fp16_tensor_cores_supported,
        inference_autocast,
    )
    from mhctools.deepmhciipro_sidecar import _cuda_bf16_supported as deepmhcii_bf16
    from mhctools.pepsickle_runtime import _cuda_bf16_supported as pepsickle_bf16

    def _fake_torch(*, native_bf16: bool, emulated_bf16: bool, sm: tuple[int, int], legacy_zero_arg: bool = False):
        calls: list[tuple[str, str]] = []

        def _autocast(*, device_type, dtype):
            calls.append((device_type, dtype))
            return SimpleNamespace(device_type=device_type, dtype=dtype)

        if legacy_zero_arg:
            bf16_fn = lambda: native_bf16  # noqa: E731
        else:
            def bf16_fn(*, including_emulation=True):
                return emulated_bf16 if including_emulation else native_bf16

        cuda = SimpleNamespace(
            is_available=lambda: True,
            is_bf16_supported=bf16_fn,
            get_device_capability=lambda device=None: sm,
        )
        return SimpleNamespace(
            cuda=cuda,
            amp=SimpleNamespace(autocast=_autocast),
            bfloat16="bf16_dtype",
            float16="fp16_dtype",
            calls=calls,
        )

    # Turing T4 (sm_75): PyTorch reports emulated bf16=True, native bf16=False.
    t4 = _fake_torch(native_bf16=False, emulated_bf16=True, sm=(7, 5))
    assert cuda_bf16_supported(t4) is False
    assert deepmhcii_bf16(t4) is False
    assert pepsickle_bf16(t4) is False
    assert cuda_fp16_tensor_cores_supported(t4, "cuda:0") is True

    # Default auto stays FP32 on T4 (never triggers slow/broken emulated bf16).
    assert isinstance(inference_autocast(t4, "cuda:0", "auto"), nullcontext)
    # Opt-in fp16_fallback selects float16 on T4 Tensor Cores (SPEARMINT, #999).
    ctx_t4 = inference_autocast(t4, "cuda:0", "auto", fp16_fallback=True)
    assert (ctx_t4.device_type, ctx_t4.dtype) == ("cuda", "fp16_dtype")

    # Ada L4 (sm_89): native bf16=True; auto picks bfloat16 even with fp16_fallback=True.
    l4 = _fake_torch(native_bf16=True, emulated_bf16=True, sm=(8, 9))
    assert cuda_bf16_supported(l4) is True
    assert deepmhcii_bf16(l4) is True
    assert pepsickle_bf16(l4) is True
    ctx_l4 = inference_autocast(l4, "cuda:0", "auto", fp16_fallback=True)
    assert (ctx_l4.device_type, ctx_l4.dtype) == ("cuda", "bf16_dtype")

    # cuDNN RNN guard (allow_cuda_bf16=False) keeps auto and bf16 in FP32 on CUDA,
    # while allowing explicit fp16 and CPU bf16 (#1000).
    assert isinstance(
        inference_autocast(l4, "cuda:0", "auto", allow_cuda_bf16=False), nullcontext
    )
    assert isinstance(
        inference_autocast(l4, "cuda:0", "bf16", allow_cuda_bf16=False), nullcontext
    )
    ctx_fp16 = inference_autocast(l4, "cuda:0", "fp16", allow_cuda_bf16=False)
    assert (ctx_fp16.device_type, ctx_fp16.dtype) == ("cuda", "fp16_dtype")
    ctx_cpu_bf16 = inference_autocast(l4, "cpu", "bf16", allow_cuda_bf16=False)
    assert (ctx_cpu_bf16.device_type, ctx_cpu_bf16.dtype) == ("cpu", "bf16_dtype")

    # Pascal P100 (sm_61): neither native bf16 nor FP16 Tensor Cores -> FP32.
    p100 = _fake_torch(native_bf16=False, emulated_bf16=False, sm=(6, 1))
    assert cuda_fp16_tensor_cores_supported(p100, "cuda:0") is False
    assert isinstance(
        inference_autocast(p100, "cuda:0", "auto", fp16_fallback=True), nullcontext
    )

    # Older PyTorch (< 2.3) 0-arg is_bf16_supported() still works via TypeError fallback.
    legacy = _fake_torch(
        native_bf16=True, emulated_bf16=True, sm=(8, 0), legacy_zero_arg=True
    )
    assert cuda_bf16_supported(legacy) is True
    assert deepmhcii_bf16(legacy) is True
    assert pepsickle_bf16(legacy) is True

    # checkpoint_inference helper also rejects emulated bf16 on T4.
    torch_mod = pytest.importorskip("torch")
    from mhctools import checkpoint_inference

    monkeypatch.setattr(torch_mod.cuda, "is_available", lambda: True)
    monkeypatch.setattr(
        torch_mod.cuda,
        "is_bf16_supported",
        lambda *, including_emulation=True: bool(including_emulation),
    )
    assert checkpoint_inference._cuda_bf16_supported() is False
    assert checkpoint_inference._mhcprime_use_bf16("cuda:0", "auto") is False
    assert isinstance(
        checkpoint_inference._autocast_context("cuda:0", "auto"), nullcontext
    )
