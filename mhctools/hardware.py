# Copyright (c) 2026 Mount Sinai School of Medicine
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0

"""Hardware auto-detection and capability-matched execution planning (#931).

Provides lazily cached, cgroup-aware hardware discovery (:func:`detect_hardware`)
and a declarative capability matcher (:func:`plan_execution`) so predictors pick
fast, memory-safe local defaults (CUDA, Apple Silicon MPS, multi-core CPU)
automatically while failing early and loudly on impossible explicit overrides.

This module avoids eager ``torch`` imports at module load time so CLI startup
and parent worker pools stay lightweight and never initialize CUDA prematurely.
"""

from __future__ import annotations

from collections.abc import Callable, Sequence
from concurrent.futures import ThreadPoolExecutor
from contextlib import nullcontext, suppress
from dataclasses import asdict, dataclass
import logging
import math
import os
from pathlib import Path
import platform as _platform
import re
import shutil
import subprocess
import threading
from typing import TypeVar

_T = TypeVar("_T")
_R = TypeVar("_R")

logger = logging.getLogger(__name__)

VALID_BACKENDS = ("cuda", "mps", "cpu_multiprocess", "cpu")
VALID_PRECISIONS = ("fp32", "bf16", "fp16", "auto")
_PRECISION_ALIASES = {
    "fp32": "fp32",
    "float32": "fp32",
    "bf16": "bf16",
    "bfloat16": "bf16",
    "fp16": "fp16",
    "float16": "fp16",
    "auto": "auto",
}
GIB = 1 << 30
MIB = 1 << 20
_HOST_RESERVE_FRACTION = 0.10
_HOST_MIN_RESERVE_BYTES = 2 * GIB
_CGROUP_UNLIMITED_THRESHOLD = 1 << 60
_CUDA_DEVICE_RE = re.compile(r"^cuda(?::(\d+))?$")
_CPU_DEVICE_RE = re.compile(r"^cpu(?::(\d+))?$")

_HARDWARE_LOCK = threading.Lock()
_CACHED_HARDWARE: HardwareProfile | None = None


@dataclass(frozen=True)
class GpuDevice:
    """One visible CUDA GPU and its memory capacity."""

    index: int
    name: str
    total_vram_bytes: int
    free_vram_bytes: int

    @property
    def device_str(self) -> str:
        return f"cuda:{self.index}"

    def to_dict(self) -> dict:
        data = asdict(self)
        data["device"] = self.device_str
        return data


@dataclass(frozen=True)
class HardwareProfile:
    """Snapshot of locally available compute resources."""

    cuda_devices: tuple[GpuDevice, ...]
    mps_available: bool
    cpu_count: int
    host_ram_bytes: int | None
    docker_available: bool
    platform: str = ""
    cuda_visible_devices: str | None = None

    @property
    def has_cuda(self) -> bool:
        return len(self.cuda_devices) > 0

    @property
    def has_mps(self) -> bool:
        return self.mps_available

    @property
    def total_vram_bytes(self) -> int:
        return sum(device.total_vram_bytes for device in self.cuda_devices)

    def to_dict(self) -> dict:
        return {
            "platform": self.platform,
            "cpu_count": self.cpu_count,
            "host_ram_bytes": self.host_ram_bytes,
            "mps_available": self.mps_available,
            "docker_available": self.docker_available,
            "cuda_visible_devices": self.cuda_visible_devices,
            "cuda_devices": [device.to_dict() for device in self.cuda_devices],
        }


@dataclass(frozen=True)
class PredictorCapabilities:
    """Declarative execution capabilities for one predictor class.

    Parameters
    ----------
    supported_backends : tuple of str
        Ordered backend preference from fastest to fallback, drawn from
        ``("cuda", "mps", "cpu_multiprocess", "cpu")``.
    supports_multi_gpu : bool, default False
        Whether the predictor can shard large workloads across multiple CUDA
        GPUs.
    supports_multiprocess : bool, default False
        Whether the predictor supports multi-process CPU sharding.
    threads_per_worker : int, default 1
        CPU threads consumed per worker process (used for CPU worker sizing and
        ``OMP_NUM_THREADS`` hints).
    min_vram_bytes : int, default 0
        Minimum free GPU VRAM required to run one instance on CUDA.
    host_ram_per_worker_bytes : int, default 512 MiB
        Estimated host RAM per CPU worker process.
    default_batch_size_by_backend : tuple of (str, int), default ()
        Recommended batch sizes keyed by backend name (e.g.
        ``(("cuda", 8192), ("mps", 4096), ("cpu", 1024))``).
    multi_gpu_min_workload : int, default 10000
        Minimum workload size before ``device="auto"`` fans out across multiple
        GPUs.
    min_items_per_worker : int, default 1
        Minimum work items per CPU worker before spawning an extra worker.
    """

    supported_backends: tuple[str, ...]
    supports_multi_gpu: bool = False
    supports_multiprocess: bool = False
    threads_per_worker: int = 1
    min_vram_bytes: int = 0
    host_ram_per_worker_bytes: int = 512 * MIB
    default_batch_size_by_backend: tuple[tuple[str, int], ...] = ()
    multi_gpu_min_workload: int = 10_000
    min_items_per_worker: int = 1

    def __post_init__(self) -> None:
        if not self.supported_backends:
            raise ValueError("supported_backends must be non-empty")
        invalid = [b for b in self.supported_backends if b not in VALID_BACKENDS]
        if invalid:
            raise ValueError(
                f"Unknown backend(s) {invalid!r}; expected subset of {VALID_BACKENDS}"
            )
        if self.threads_per_worker < 1:
            raise ValueError(
                f"threads_per_worker must be >= 1, got {self.threads_per_worker!r}"
            )
        if self.min_vram_bytes < 0:
            raise ValueError(
                f"min_vram_bytes must be >= 0, got {self.min_vram_bytes!r}"
            )
        if self.host_ram_per_worker_bytes < 0:
            raise ValueError(
                f"host_ram_per_worker_bytes must be >= 0, got "
                f"{self.host_ram_per_worker_bytes!r}"
            )
        if self.min_items_per_worker < 1:
            raise ValueError(
                f"min_items_per_worker must be >= 1, got {self.min_items_per_worker!r}"
            )
        for backend, batch in self.default_batch_size_by_backend:
            if backend not in VALID_BACKENDS:
                raise ValueError(
                    f"Unknown backend {backend!r} in default_batch_size_by_backend"
                )
            if isinstance(batch, bool) or batch < 1:
                raise ValueError(
                    f"Batch size for {backend!r} must be >= 1, got {batch!r}"
                )

    def supports_backend(self, backend: str) -> bool:
        return backend in self.supported_backends

    def batch_size_for(self, backend: str) -> int | None:
        mapping = dict(self.default_batch_size_by_backend)
        if backend in mapping:
            return mapping[backend]
        if backend == "cpu_multiprocess" and "cpu" in mapping:
            return mapping["cpu"]
        return None

    def to_dict(self) -> dict:
        return {
            "supported_backends": list(self.supported_backends),
            "supports_multi_gpu": self.supports_multi_gpu,
            "supports_multiprocess": self.supports_multiprocess,
            "threads_per_worker": self.threads_per_worker,
            "min_vram_bytes": self.min_vram_bytes,
            "host_ram_per_worker_bytes": self.host_ram_per_worker_bytes,
            "default_batch_size_by_backend": dict(self.default_batch_size_by_backend),
            "multi_gpu_min_workload": self.multi_gpu_min_workload,
            "min_items_per_worker": self.min_items_per_worker,
        }


@dataclass(frozen=True)
class ExecutionPlan:
    """Resolved execution settings matched to local hardware and capabilities."""

    backend: str
    device: str
    devices: tuple[str, ...]
    num_workers: int
    batch_size: int | None
    threads_per_worker: int = 1
    env_overrides: tuple[tuple[str, str], ...] = ()
    reason: str = ""

    def to_dict(self) -> dict:
        return {
            "backend": self.backend,
            "device": self.device,
            "devices": list(self.devices),
            "num_workers": self.num_workers,
            "batch_size": self.batch_size,
            "threads_per_worker": self.threads_per_worker,
            "env_overrides": dict(self.env_overrides),
            "reason": self.reason,
        }

    def summary(self, predictor_name: str = "") -> str:
        prefix = f"{predictor_name}: " if predictor_name else ""
        parts = [f"using {self.device}"]
        if len(self.devices) > 1:
            parts.append(f"devices={','.join(self.devices)}")
        elif self.backend == "cpu_multiprocess":
            parts.append(f"num_workers={self.num_workers}")
        if self.batch_size is not None:
            parts.append(f"batch_size={self.batch_size}")
        if self.reason:
            parts.append(f"({self.reason})")
        return prefix + ", ".join(parts)


def _format_gib(num_bytes: int | None) -> str:
    if num_bytes is None:
        return "unknown"
    return f"{num_bytes / GIB:.1f} GiB"


def _read_text(path: str | Path) -> str | None:
    try:
        return Path(path).read_text(encoding="utf-8").strip()
    except OSError:
        return None


def parse_cuda_visible_devices(raw: str | None) -> tuple[str, ...] | None:
    """Parse ``CUDA_VISIBLE_DEVICES`` into visible tokens, ``()`` (disabled), or ``None`` (unset)."""
    if raw is None:
        return None
    stripped = raw.strip()
    if not stripped or stripped.lower() in ("-1", "none", "nodevfiles"):
        return ()
    tokens = tuple(part.strip() for part in stripped.split(",") if part.strip())
    if not tokens or all(tok.lower() in ("-1", "none", "nodevfiles") for tok in tokens):
        return ()
    return tuple(tok for tok in tokens if tok.lower() not in ("-1", "none", "nodevfiles"))


def detect_cpu_count(
        *,
        cgroup_v2_cpu_max: str | Path = "/sys/fs/cgroup/cpu.max",
        cgroup_v1_quota: str | Path = "/sys/fs/cgroup/cpu/cpu.cfs_quota_us",
        cgroup_v1_period: str | Path = "/sys/fs/cgroup/cpu/cpu.cfs_period_us") -> int:
    """Return effective CPU count respecting process affinity and Linux cgroup v1/v2 quotas."""
    host_cpus: int | None = None
    sched_getaffinity = getattr(os, "sched_getaffinity", None)
    if callable(sched_getaffinity):
        try:
            affinity = sched_getaffinity(0)
            if affinity:
                host_cpus = len(affinity)
        except OSError:
            host_cpus = None
    if not host_cpus:
        host_cpus = os.cpu_count() or 1

    cgroup_cap: int | None = None
    v2_text = _read_text(cgroup_v2_cpu_max)
    if v2_text:
        parts = v2_text.split()
        if len(parts) >= 2 and parts[0] != "max":
            try:
                quota = int(parts[0])
                period = int(parts[1])
                if quota > 0 and period > 0:
                    cgroup_cap = max(1, quota // period)
            except ValueError:
                pass

    if cgroup_cap is None:
        q_text = _read_text(cgroup_v1_quota)
        p_text = _read_text(cgroup_v1_period)
        if q_text and p_text:
            try:
                quota = int(q_text)
                period = int(p_text)
                if quota > 0 and period > 0:
                    cgroup_cap = max(1, quota // period)
            except ValueError:
                pass

    if cgroup_cap is not None:
        return max(1, min(host_cpus, cgroup_cap))
    return max(1, host_cpus)


def _read_proc_meminfo_bytes(proc_meminfo: str | Path) -> int | None:
    text = _read_text(proc_meminfo)
    if not text:
        return None
    mem_available: int | None = None
    mem_total: int | None = None
    for line in text.splitlines():
        if line.startswith("MemAvailable:"):
            parts = line.split()
            if len(parts) >= 2:
                with suppress(ValueError):
                    mem_available = int(parts[1]) * 1024
        elif line.startswith("MemTotal:"):
            parts = line.split()
            if len(parts) >= 2:
                with suppress(ValueError):
                    mem_total = int(parts[1]) * 1024
    return mem_available if mem_available is not None else mem_total


def detect_host_ram_bytes(
        *,
        cgroup_v2_mem_max: str | Path = "/sys/fs/cgroup/memory.max",
        cgroup_v2_mem_current: str | Path = "/sys/fs/cgroup/memory.current",
        cgroup_v1_mem_limit: str | Path = "/sys/fs/cgroup/memory/memory.limit_in_bytes",
        cgroup_v1_mem_usage: str | Path = "/sys/fs/cgroup/memory/memory.usage_in_bytes",
        proc_meminfo: str | Path = "/proc/meminfo") -> int | None:
    """Return available/physical host RAM bytes, clamped by cgroup v1/v2 limits."""
    host_ram = _read_proc_meminfo_bytes(proc_meminfo)
    if host_ram is None:
        sysconf = getattr(os, "sysconf", None)
        if callable(sysconf):
            try:
                page_size = int(sysconf("SC_PAGE_SIZE"))
                phys_pages = int(sysconf("SC_PHYS_PAGES"))
                if page_size > 0 and phys_pages > 0:
                    host_ram = page_size * phys_pages
            except (OSError, ValueError):
                host_ram = None

    cgroup_avail: int | None = None
    v2_max = _read_text(cgroup_v2_mem_max)
    if v2_max and v2_max != "max":
        try:
            limit = int(v2_max)
            if 0 < limit < _CGROUP_UNLIMITED_THRESHOLD:
                v2_cur = _read_text(cgroup_v2_mem_current)
                used = int(v2_cur) if v2_cur and v2_cur.isdigit() else 0
                cgroup_avail = max(0, limit - used)
        except ValueError:
            pass

    if cgroup_avail is None:
        v1_lim = _read_text(cgroup_v1_mem_limit)
        if v1_lim:
            try:
                limit = int(v1_lim)
                if 0 < limit < _CGROUP_UNLIMITED_THRESHOLD:
                    v1_use = _read_text(cgroup_v1_mem_usage)
                    used = int(v1_use) if v1_use and v1_use.isdigit() else 0
                    cgroup_avail = max(0, limit - used)
            except ValueError:
                pass

    if host_ram is not None and cgroup_avail is not None:
        return min(host_ram, cgroup_avail)
    return cgroup_avail if cgroup_avail is not None else host_ram


def _usable_host_ram_bytes(host_ram_bytes: int | None) -> int | None:
    if host_ram_bytes is None:
        return None
    if host_ram_bytes <= 0:
        return 0
    reserve = max(_HOST_MIN_RESERVE_BYTES, int(host_ram_bytes * _HOST_RESERVE_FRACTION))
    return max(0, host_ram_bytes - min(reserve, host_ram_bytes))


def _probe_cuda_via_nvidia_smi(
        visible_tokens: tuple[str, ...] | None) -> tuple[GpuDevice, ...]:
    exe = shutil.which("nvidia-smi")
    if not exe:
        return ()
    try:
        completed = subprocess.run(
            [
                exe,
                "--query-gpu=index,uuid,name,memory.total,memory.free",
                "--format=csv,noheader,nounits",
            ],
            capture_output=True,
            text=True,
            timeout=5,
            check=False,
        )
    except (OSError, subprocess.SubprocessError):
        return ()
    if completed.returncode != 0 or not completed.stdout.strip():
        return ()

    all_rows: list[tuple[str, str, str, int, int]] = []
    for line in completed.stdout.splitlines():
        parts = [p.strip() for p in line.split(",")]
        if len(parts) < 5:
            continue
        idx_str, uuid_str, name, total_mib, free_mib = parts[:5]
        try:
            total_b = int(float(total_mib)) * MIB
            free_b = int(float(free_mib)) * MIB
        except ValueError:
            continue
        all_rows.append((idx_str, uuid_str, name, total_b, free_b))

    if visible_tokens is None:
        selected = all_rows
    else:
        selected = []
        by_idx = {row[0]: row for row in all_rows}
        by_uuid = {row[1]: row for row in all_rows}
        for tok in visible_tokens:
            if tok in by_idx:
                selected.append(by_idx[tok])
            elif tok in by_uuid:
                selected.append(by_uuid[tok])

    return tuple(
        GpuDevice(
            index=logical_idx,
            name=name,
            total_vram_bytes=total_b,
            free_vram_bytes=free_b,
        )
        for logical_idx, (_, _, name, total_b, free_b) in enumerate(selected)
    )


def _probe_cuda_via_torch() -> tuple[GpuDevice, ...]:
    try:
        import torch
    except ImportError:
        return ()
    try:
        if not torch.cuda.is_available():
            return ()
        count = int(torch.cuda.device_count())
    except Exception:
        return ()
    devices: list[GpuDevice] = []
    for idx in range(count):
        try:
            name = str(torch.cuda.get_device_name(idx))
        except Exception:
            name = f"CUDA GPU {idx}"
        free_b = 0
        total_b = 0
        try:
            free_raw, total_raw = torch.cuda.mem_get_info(idx)
            free_b, total_b = int(free_raw), int(total_raw)
        except Exception:
            try:
                props = torch.cuda.get_device_properties(idx)
                total_b = int(getattr(props, "total_memory", 0))
                free_b = total_b
            except Exception:
                pass
        devices.append(
            GpuDevice(
                index=idx,
                name=name,
                total_vram_bytes=total_b,
                free_vram_bytes=free_b,
            )
        )
    return tuple(devices)


def detect_cuda_devices(*, probe_torch: bool = True) -> tuple[GpuDevice, ...]:
    """Detect visible CUDA devices, honoring ``CUDA_VISIBLE_DEVICES``."""
    visible = parse_cuda_visible_devices(os.environ.get("CUDA_VISIBLE_DEVICES"))
    if visible == ():
        return ()
    # Prefer nvidia-smi first to avoid initializing a CUDA context in parent
    # processes when only inspecting hardware; fall back to torch.cuda.
    smi_devices = _probe_cuda_via_nvidia_smi(visible)
    if smi_devices:
        return smi_devices
    if probe_torch:
        return _probe_cuda_via_torch()
    return ()


def detect_mps_available(*, probe_torch: bool = True) -> bool:
    """Return True if Apple Silicon MPS acceleration is available."""
    if _platform.system() != "Darwin" or not probe_torch:
        return False
    try:
        import torch
    except ImportError:
        return False
    try:
        mps = getattr(torch.backends, "mps", None)
        return bool(mps is not None and mps.is_available())
    except Exception:
        return False


def detect_docker_available() -> bool:
    """Return True if a local Docker daemon responds to ``docker info``."""
    exe = shutil.which("docker")
    if not exe:
        return False
    try:
        completed = subprocess.run(
            [exe, "info", "--format", "{{.ServerVersion}}"],
            capture_output=True,
            text=True,
            timeout=2,
            check=False,
        )
        return completed.returncode == 0
    except (OSError, subprocess.SubprocessError):
        return False


def clear_hardware_cache() -> None:
    """Clear the cached :class:`HardwareProfile` from :func:`detect_hardware`."""
    global _CACHED_HARDWARE
    with _HARDWARE_LOCK:
        _CACHED_HARDWARE = None


def detect_hardware(
        *,
        refresh: bool = False,
        probe_torch: bool = True,
        probe_docker: bool = True) -> HardwareProfile:
    """Detect local GPUs, MPS, cgroup-aware CPUs, RAM, and Docker availability.

    Results are lazily cached per process for default arguments; pass
    ``refresh=True`` (or call :func:`clear_hardware_cache`) to re-probe.
    """
    global _CACHED_HARDWARE
    use_cache = probe_torch and probe_docker and not refresh
    if use_cache:
        with _HARDWARE_LOCK:
            if _CACHED_HARDWARE is not None:
                return _CACHED_HARDWARE

    profile = HardwareProfile(
        cuda_devices=detect_cuda_devices(probe_torch=probe_torch),
        mps_available=detect_mps_available(probe_torch=probe_torch),
        cpu_count=detect_cpu_count(),
        host_ram_bytes=detect_host_ram_bytes(),
        docker_available=detect_docker_available() if probe_docker else False,
        platform=f"{_platform.system()} {_platform.machine()}".strip(),
        cuda_visible_devices=os.environ.get("CUDA_VISIBLE_DEVICES"),
    )
    if probe_torch and probe_docker:
        with _HARDWARE_LOCK:
            _CACHED_HARDWARE = profile
    return profile


def _parse_env_num_workers() -> int | None:
    raw = os.environ.get("MHCTOOLS_NUM_WORKERS")
    if raw is None or not raw.strip():
        return None
    try:
        value = int(raw.strip())
    except ValueError:
        raise ValueError(
            f"Environment variable MHCTOOLS_NUM_WORKERS={raw!r} must be a positive integer"
        ) from None
    if value < 1:
        raise ValueError(
            f"Environment variable MHCTOOLS_NUM_WORKERS={raw!r} must be >= 1"
        )
    return value


def _validate_num_workers_arg(num_workers: int | str | None) -> int | None:
    if num_workers is None or num_workers == "auto":
        return None
    if isinstance(num_workers, bool) or not isinstance(num_workers, int):
        raise ValueError(
            f"num_workers must be 'auto' or a positive integer, got {num_workers!r}"
        )
    if num_workers < 1:
        raise ValueError(f"num_workers must be >= 1, got {num_workers!r}")
    return num_workers


def _validate_batch_size_arg(batch_size: int | str | None) -> int | None:
    if batch_size is None or batch_size == "auto":
        return None
    if isinstance(batch_size, bool) or not isinstance(batch_size, int):
        raise ValueError(
            f"batch_size must be 'auto' or a positive integer, got {batch_size!r}"
        )
    if batch_size < 1:
        raise ValueError(f"batch_size must be >= 1, got {batch_size!r}")
    return batch_size


def _eligible_cuda_devices(
        hardware: HardwareProfile,
        min_vram_bytes: int) -> list[GpuDevice]:
    eligible: list[GpuDevice] = []
    for gpu in hardware.cuda_devices:
        available = gpu.free_vram_bytes if gpu.free_vram_bytes > 0 else gpu.total_vram_bytes
        if min_vram_bytes <= 0 or available >= min_vram_bytes:
            eligible.append(gpu)
    # Prefer the GPU with the most free VRAM; break ties by lowest index.
    eligible.sort(key=lambda g: (-g.free_vram_bytes, -g.total_vram_bytes, g.index))
    return eligible


def _compute_cpu_workers(
        capabilities: PredictorCapabilities,
        hardware: HardwareProfile,
        *,
        requested_workers: int | None,
        workload_size: int | None,
        min_items_per_worker: int) -> tuple[int, str]:
    if not capabilities.supports_multiprocess or not capabilities.supports_backend("cpu_multiprocess"):
        return 1, f"{hardware.cpu_count} CPU(s), single-process"

    cpu_cap = max(1, hardware.cpu_count // capabilities.threads_per_worker)
    usable_ram = _usable_host_ram_bytes(hardware.host_ram_bytes)
    if usable_ram is not None and capabilities.host_ram_per_worker_bytes > 0:
        ram_cap = max(1, usable_ram // capabilities.host_ram_per_worker_bytes)
    else:
        ram_cap = cpu_cap

    workload_cap: int | None = None
    if workload_size is not None:
        if workload_size <= 0:
            workload_cap = 1
        else:
            workload_cap = max(1, math.ceil(workload_size / max(1, min_items_per_worker)))

    if requested_workers is not None:
        workers = requested_workers
        if workload_cap is not None:
            workers = min(workers, workload_cap)
        workers = max(1, workers)
        return workers, f"requested {requested_workers} worker(s), {hardware.cpu_count} CPU(s)"

    auto_workers = min(cpu_cap, ram_cap)
    if workload_cap is not None:
        auto_workers = min(auto_workers, workload_cap)
    auto_workers = max(1, auto_workers)
    return (
        auto_workers,
        f"{hardware.cpu_count} CPU(s), {_format_gib(hardware.host_ram_bytes)} RAM",
    )


def plan_execution(
        capabilities: PredictorCapabilities,
        *,
        device: str = "auto",
        num_workers: int | str | None = "auto",
        batch_size: int | str | None = "auto",
        workload_size: int | None = None,
        min_items_per_worker: int | None = None,
        hardware: HardwareProfile | None = None,
        predictor_name: str = "",
        log_plan: bool = True) -> ExecutionPlan:
    """Match *capabilities* against local hardware and user overrides.

    Parameters
    ----------
    capabilities : PredictorCapabilities
        Declared backend preferences and resource requirements for the predictor.
    device : str, default "auto"
        ``"auto"``, ``"cuda"``, ``"cuda:<index>"``, ``"mps"``, ``"cpu"``, or
        ``"cpu:<workers>"``. When ``"auto"``, honors ``MHCTOOLS_DEVICE`` if set.
        Explicit device requests fail loudly if unavailable or unsupported.
    num_workers : int or "auto", default "auto"
        Worker count for multi-process CPU or multi-GPU CUDA execution. When
        ``"auto"``, honors ``MHCTOOLS_NUM_WORKERS`` if set.
    batch_size : int or "auto", default "auto"
        Per-step batch size; ``"auto"`` resolves from
        ``capabilities.default_batch_size_by_backend``.
    workload_size : int, optional
        Approximate number of items to score. Used to clamp worker counts on
        small batches and gate multi-GPU fan-out.
    min_items_per_worker : int, optional
        Override ``capabilities.min_items_per_worker`` for worker clamping.
    hardware : HardwareProfile, optional
        Explicit hardware profile (for testing or pre-probed callers). Defaults
        to :func:`detect_hardware`.
    predictor_name : str, optional
        Label included in error messages and plan log lines.
    log_plan : bool, default True
        Log the resolved plan via ``logging.getLogger(__name__)``.

    Returns
    -------
    ExecutionPlan
        Immutable execution plan with backend, device(s), worker count, batch
        size, and thread environment overrides.
    """
    if not isinstance(device, str) or not device.strip():
        raise ValueError(f"device must be a non-empty string, got {device!r}")
    if workload_size is not None and (isinstance(workload_size, bool) or workload_size < 0):
        raise ValueError(f"workload_size must be >= 0, got {workload_size!r}")

    explicit_workers = _validate_num_workers_arg(num_workers)
    explicit_batch = _validate_batch_size_arg(batch_size)
    effective_min_items = (
        capabilities.min_items_per_worker
        if min_items_per_worker is None
        else min_items_per_worker
    )
    if effective_min_items < 1:
        raise ValueError(
            f"min_items_per_worker must be >= 1, got {effective_min_items!r}"
        )

    raw_device = device.strip().lower()
    env_device = (os.environ.get("MHCTOOLS_DEVICE") or "").strip().lower()
    if raw_device == "auto" and env_device:
        raw_device = env_device

    if explicit_workers is None:
        explicit_workers = _parse_env_num_workers()

    hw = hardware if hardware is not None else detect_hardware()
    label = predictor_name or "Predictor"

    plan: ExecutionPlan | None = None

    if raw_device == "auto":
        for backend in capabilities.supported_backends:
            if backend == "cuda":
                eligible = _eligible_cuda_devices(hw, capabilities.min_vram_bytes)
                if not eligible:
                    continue
                use_multi = (
                    capabilities.supports_multi_gpu
                    and len(eligible) > 1
                    and (
                        (explicit_workers is not None and explicit_workers > 1)
                        or (
                            explicit_workers is None
                            and workload_size is not None
                            and workload_size >= capabilities.multi_gpu_min_workload
                        )
                    )
                )
                if use_multi:
                    count = (
                        min(explicit_workers, len(eligible))
                        if explicit_workers is not None
                        else len(eligible)
                    )
                    chosen = eligible[:count]
                    devices = tuple(g.device_str for g in chosen)
                    reason = ", ".join(
                        f"{g.name} {_format_gib(g.free_vram_bytes)} free"
                        for g in chosen
                    )
                else:
                    top = eligible[0]
                    devices = (top.device_str,)
                    reason = (
                        f"{top.name}, {_format_gib(top.free_vram_bytes)}/"
                        f"{_format_gib(top.total_vram_bytes)} VRAM"
                    )
                resolved_batch = (
                    explicit_batch
                    if explicit_batch is not None
                    else capabilities.batch_size_for("cuda")
                )
                plan = ExecutionPlan(
                    backend="cuda",
                    device=devices[0],
                    devices=devices,
                    num_workers=len(devices),
                    batch_size=resolved_batch,
                    threads_per_worker=1,
                    reason=reason,
                )
                break
            if backend == "mps":
                if not hw.mps_available:
                    continue
                resolved_batch = (
                    explicit_batch
                    if explicit_batch is not None
                    else capabilities.batch_size_for("mps")
                )
                plan = ExecutionPlan(
                    backend="mps",
                    device="mps",
                    devices=("mps",),
                    num_workers=1,
                    batch_size=resolved_batch,
                    threads_per_worker=1,
                    reason="Apple Silicon MPS",
                )
                break
            if backend == "cpu_multiprocess":
                workers, reason = _compute_cpu_workers(
                    capabilities,
                    hw,
                    requested_workers=explicit_workers,
                    workload_size=workload_size,
                    min_items_per_worker=effective_min_items,
                )
                resolved_batch = (
                    explicit_batch
                    if explicit_batch is not None
                    else capabilities.batch_size_for("cpu_multiprocess")
                )
                env_overrides: tuple[tuple[str, str], ...] = ()
                if workers > 1:
                    t = str(capabilities.threads_per_worker)
                    env_overrides = (
                        ("OMP_NUM_THREADS", t),
                        ("MKL_NUM_THREADS", t),
                        ("OPENBLAS_NUM_THREADS", t),
                    )
                plan = ExecutionPlan(
                    backend="cpu_multiprocess" if workers > 1 else "cpu",
                    device="cpu",
                    devices=("cpu",),
                    num_workers=workers,
                    batch_size=resolved_batch,
                    threads_per_worker=capabilities.threads_per_worker,
                    env_overrides=env_overrides,
                    reason=reason,
                )
                break
            if backend == "cpu":
                resolved_batch = (
                    explicit_batch
                    if explicit_batch is not None
                    else capabilities.batch_size_for("cpu")
                )
                plan = ExecutionPlan(
                    backend="cpu",
                    device="cpu",
                    devices=("cpu",),
                    num_workers=1,
                    batch_size=resolved_batch,
                    threads_per_worker=capabilities.threads_per_worker,
                    reason=f"{hw.cpu_count} CPU(s)",
                )
                break
        if plan is None:
            raise RuntimeError(
                f"{label} could not match any supported backend "
                f"{capabilities.supported_backends!r} to this host "
                f"(CUDA devices: {len(hw.cuda_devices)}, MPS: {hw.mps_available}, "
                f"CPUs: {hw.cpu_count})."
            )
    else:
        cuda_match = _CUDA_DEVICE_RE.match(raw_device)
        cpu_match = _CPU_DEVICE_RE.match(raw_device)
        if cuda_match is not None:
            if not capabilities.supports_backend("cuda"):
                raise ValueError(
                    f"{label} does not support CUDA (supported backends: "
                    f"{capabilities.supported_backends})."
                )
            if not hw.has_cuda:
                raise RuntimeError(
                    f"{label} requested device {raw_device!r}, but no CUDA GPU is "
                    "available on this host."
                )
            idx_str = cuda_match.group(1)
            if idx_str is not None:
                req_idx = int(idx_str)
                matching = [g for g in hw.cuda_devices if g.index == req_idx]
                if not matching:
                    avail = [g.device_str for g in hw.cuda_devices]
                    raise ValueError(
                        f"{label} requested device {raw_device!r}, but only "
                        f"{avail} are visible."
                    )
                chosen_gpu = matching[0]
                available_vram = (
                    chosen_gpu.free_vram_bytes
                    if chosen_gpu.free_vram_bytes > 0
                    else chosen_gpu.total_vram_bytes
                )
                if capabilities.min_vram_bytes > 0 and available_vram < capabilities.min_vram_bytes:
                    raise RuntimeError(
                        f"{label} requested {raw_device!r} ({chosen_gpu.name}), "
                        f"which has {_format_gib(available_vram)} available VRAM "
                        f"(< required {_format_gib(capabilities.min_vram_bytes)})."
                    )
                chosen_gpus = [chosen_gpu]
            else:
                eligible = _eligible_cuda_devices(hw, capabilities.min_vram_bytes)
                if not eligible:
                    raise RuntimeError(
                        f"{label} requested CUDA, but no visible GPU has at least "
                        f"{_format_gib(capabilities.min_vram_bytes)} free VRAM."
                    )
                if capabilities.supports_multi_gpu and len(eligible) > 1 and (
                    (explicit_workers is not None and explicit_workers > 1)
                    or (
                        explicit_workers is None
                        and workload_size is not None
                        and workload_size >= capabilities.multi_gpu_min_workload
                    )
                ):
                    count = (
                        min(explicit_workers, len(eligible))
                        if explicit_workers is not None
                        else len(eligible)
                    )
                    chosen_gpus = eligible[:count]
                else:
                    chosen_gpus = [eligible[0]]

            devices = tuple(g.device_str for g in chosen_gpus)
            resolved_batch = (
                explicit_batch
                if explicit_batch is not None
                else capabilities.batch_size_for("cuda")
            )
            reason = ", ".join(
                f"{g.name}, {_format_gib(g.free_vram_bytes)}/"
                f"{_format_gib(g.total_vram_bytes)} VRAM"
                for g in chosen_gpus
            )
            plan = ExecutionPlan(
                backend="cuda",
                device=devices[0],
                devices=devices,
                num_workers=len(devices),
                batch_size=resolved_batch,
                threads_per_worker=1,
                reason=reason,
            )
        elif raw_device == "mps":
            if not capabilities.supports_backend("mps"):
                raise ValueError(
                    f"{label} does not support Apple Silicon MPS (supported "
                    f"backends: {capabilities.supported_backends})."
                )
            if not hw.mps_available:
                raise RuntimeError(
                    f"{label} requested device 'mps', but MPS is not available "
                    "on this host."
                )
            resolved_batch = (
                explicit_batch
                if explicit_batch is not None
                else capabilities.batch_size_for("mps")
            )
            plan = ExecutionPlan(
                backend="mps",
                device="mps",
                devices=("mps",),
                num_workers=1,
                batch_size=resolved_batch,
                threads_per_worker=1,
                reason="Apple Silicon MPS",
            )
        elif cpu_match is not None:
            if not (
                capabilities.supports_backend("cpu")
                or capabilities.supports_backend("cpu_multiprocess")
            ):
                raise ValueError(
                    f"{label} does not support CPU execution (supported backends: "
                    f"{capabilities.supported_backends})."
                )
            cpu_workers_str = cpu_match.group(1)
            requested = explicit_workers
            if cpu_workers_str is not None:
                parsed_cpu_workers = int(cpu_workers_str)
                if parsed_cpu_workers < 1:
                    raise ValueError(
                        f"CPU worker count in {raw_device!r} must be >= 1"
                    )
                requested = parsed_cpu_workers
            workers, reason = _compute_cpu_workers(
                capabilities,
                hw,
                requested_workers=requested,
                workload_size=workload_size,
                min_items_per_worker=effective_min_items,
            )
            backend = (
                "cpu_multiprocess"
                if (workers > 1 and capabilities.supports_backend("cpu_multiprocess"))
                else "cpu"
            )
            resolved_batch = (
                explicit_batch
                if explicit_batch is not None
                else capabilities.batch_size_for(backend)
            )
            env_overrides = ()
            if backend == "cpu_multiprocess" and workers > 1:
                t = str(capabilities.threads_per_worker)
                env_overrides = (
                    ("OMP_NUM_THREADS", t),
                    ("MKL_NUM_THREADS", t),
                    ("OPENBLAS_NUM_THREADS", t),
                )
            plan = ExecutionPlan(
                backend=backend,
                device="cpu",
                devices=("cpu",),
                num_workers=workers,
                batch_size=resolved_batch,
                threads_per_worker=capabilities.threads_per_worker,
                env_overrides=env_overrides,
                reason=reason,
            )
        else:
            raise ValueError(
                f"Invalid device {device!r} for {label}. Expected 'auto', 'cuda', "
                "'cuda:<index>', 'mps', 'cpu', or 'cpu:<workers>'."
            )

    if log_plan:
        level = (
            logging.DEBUG
            if workload_size is not None and workload_size < 100
            else logging.INFO
        )
        logger.log(level, "%s", plan.summary(predictor_name=label))
    return plan


def shard_across_devices(
        items: Sequence[_T],
        devices: Sequence[str],
        worker_fn: Callable[[str, list[_T]], Sequence[_R]],
        *,
        min_workload: int | None = None) -> list[_R]:
    """Shard *items* across *devices* in parallel and concatenate outputs in order.

    Parameters
    ----------
    items : sequence
        Input work items to distribute across devices.
    devices : sequence of str
        Ordered target devices (e.g. ``("cuda:0", "cuda:1")``).
    worker_fn : callable
        ``worker_fn(device, shard)`` returning one output per item in *shard*.
    min_workload : int, optional
        Minimum ``len(items)`` before fanning out across multiple devices;
        smaller workloads run directly on ``devices[0]``.

    Returns
    -------
    list
        Concatenated per-item outputs preserving exact input order.
    """
    device_list = list(devices)
    if not device_list:
        raise ValueError("devices must be non-empty")
    item_list = list(items)
    if not item_list:
        return []
    if (len(device_list) == 1
            or len(item_list) == 1
            or (min_workload is not None and len(item_list) < min_workload)):
        return list(worker_fn(device_list[0], item_list))

    n_shards = min(len(device_list), len(item_list))
    active_devices = device_list[:n_shards]
    base, rem = divmod(len(item_list), n_shards)
    shards: list[tuple[str, list[_T]]] = []
    offset = 0
    for idx, dev in enumerate(active_devices):
        size = base + (1 if idx < rem else 0)
        shards.append((dev, item_list[offset:offset + size]))
        offset += size

    with ThreadPoolExecutor(max_workers=n_shards) as pool:
        futures = [pool.submit(worker_fn, dev, shard) for dev, shard in shards]
        merged: list[_R] = []
        for (_, shard), future in zip(shards, futures, strict=True):
            chunk_out = list(future.result())
            if len(chunk_out) != len(shard):
                raise RuntimeError(
                    f"Device worker returned {len(chunk_out)} items for shard "
                    f"of length {len(shard)}"
                )
            merged.extend(chunk_out)
    return merged


def resolve_precision(precision: str | None = None) -> str:
    """Resolve and validate an inference precision setting.

    Parameters
    ----------
    precision : str, optional
        One of ``"fp32"`` (alias ``"float32"``), ``"bf16"`` (alias
        ``"bfloat16"``), ``"fp16"`` (alias ``"float16"``), or ``"auto"``.
        When ``None``, reads ``$MHCTOOLS_PRECISION`` and falls back to
        ``"fp32"``.

    Returns
    -------
    str
        Canonical precision token in :data:`VALID_PRECISIONS`.
    """
    if precision is None:
        env_raw = os.environ.get("MHCTOOLS_PRECISION")
        raw = env_raw.strip() if env_raw is not None else ""
        if not raw:
            return "fp32"
    else:
        if not isinstance(precision, str) or not precision.strip():
            raise ValueError(
                f"precision must be one of {VALID_PRECISIONS}, got {precision!r}"
            )
        raw = precision.strip()
    canonical = _PRECISION_ALIASES.get(raw.lower())
    if canonical is None:
        raise ValueError(
            f"precision must be one of {VALID_PRECISIONS}, got {precision!r}"
        )
    return canonical


def cuda_bf16_supported(torch_mod) -> bool:
    """Return True iff CUDA reports native (non-emulated) bfloat16 support.

    PyTorch 2.x's ``torch.cuda.is_bf16_supported()`` defaults to
    ``including_emulation=True``, which returns ``True`` on Turing (``sm_75``,
    e.g. T4) and Volta (``sm_70``) GPUs that lack native bfloat16 tensor cores.
    Native bf16 support requires Ampere (``sm_80``) or newer.
    """
    cuda_mod = getattr(torch_mod, "cuda", None)
    if cuda_mod is None:
        return False
    is_available = getattr(cuda_mod, "is_available", None)
    if callable(is_available) and not is_available():
        return False
    bf16_ok = getattr(cuda_mod, "is_bf16_supported", None)
    if not callable(bf16_ok):
        return False
    try:
        return bool(bf16_ok(including_emulation=False))
    except TypeError:
        return bool(bf16_ok())


def cuda_fp16_tensor_cores_supported(torch_mod, device=None) -> bool:
    """Return True iff the CUDA device has FP16 Tensor Cores (SM >= 7.0)."""
    cuda_mod = getattr(torch_mod, "cuda", None)
    if cuda_mod is None:
        return False
    is_available = getattr(cuda_mod, "is_available", None)
    if callable(is_available) and not is_available():
        return False
    get_cap = getattr(cuda_mod, "get_device_capability", None)
    if not callable(get_cap):
        return False
    try:
        cap = get_cap(device) if device is not None else get_cap()
    except TypeError:
        cap = get_cap()
    except RuntimeError:
        return False
    if not isinstance(cap, (tuple, list)) or len(cap) < 1:
        return False
    return int(cap[0]) >= 7


def inference_autocast(
        torch_mod,
        device,
        precision: str | None = None,
        *,
        fp16_fallback: bool = False,
        allow_cuda_bf16: bool = True):
    """Return a PyTorch autocast context manager for *device* and *precision*.

    Parameters
    ----------
    torch_mod : module
        Imported ``torch`` module.
    device : torch.device or str
        Target inference device.
    precision : str, optional
        One of :data:`VALID_PRECISIONS` (or ``None`` to read
        ``$MHCTOOLS_PRECISION`` and default to ``"fp32"``).
    fp16_fallback : bool, default False
        When ``True`` and ``precision`` resolves to ``"auto"`` on a CUDA GPU
        without native bfloat16 (e.g. Turing T4 ``sm_75`` or Volta ``sm_70``),
        fall back to ``torch.float16`` autocast when FP16 Tensor Cores are
        available (SM >= 7.0). Enable only for models verified FP16-safe.
    allow_cuda_bf16 : bool, default True
        Set ``False`` for models using cuDNN fused RNN kernels (``nn.GRU`` /
        ``nn.LSTM``), which cuDNN rejects under ``bfloat16`` on CUDA with
        ``CUDNN_STATUS_NOT_SUPPORTED``. When ``False``, ``"auto"`` and
        ``"bf16"`` stay in FP32 on CUDA (explicit ``"fp16"`` remains allowed).
    """
    resolved = resolve_precision(precision)
    if resolved == "fp32":
        return nullcontext()

    dev_type = (
        device.type
        if hasattr(device, "type")
        else str(device).split(":", 1)[0].strip().lower()
    )

    if resolved == "auto":
        if dev_type == "cuda":
            if allow_cuda_bf16 and cuda_bf16_supported(torch_mod):
                return torch_mod.amp.autocast(
                    device_type="cuda", dtype=torch_mod.bfloat16
                )
            if fp16_fallback and cuda_fp16_tensor_cores_supported(torch_mod, device):
                return torch_mod.amp.autocast(
                    device_type="cuda", dtype=torch_mod.float16
                )
        return nullcontext()

    if resolved == "bf16" and dev_type == "cuda" and not allow_cuda_bf16:
        logger.debug(
            "Skipping CUDA bfloat16 autocast (unsupported by cuDNN RNN "
            "kernels); running in fp32."
        )
        return nullcontext()

    target_dtype = (
        torch_mod.bfloat16 if resolved == "bf16" else torch_mod.float16
    )
    if dev_type in ("cuda", "cpu", "mps"):
        return torch_mod.amp.autocast(device_type=dev_type, dtype=target_dtype)
    return nullcontext()


def move_tensor_to_device(tensor, device, *, pin_threshold: int = 4096):
    """Move a CPU tensor to *device*, pinning large host buffers on CUDA."""
    if tensor.device == device:
        return tensor
    dev_type = device.type if hasattr(device, "type") else str(device).split(":", 1)[0]
    if dev_type == "cuda" and tensor.device.type == "cpu":
        if not tensor.is_pinned() and tensor.numel() >= pin_threshold:
            with suppress(RuntimeError):
                tensor = tensor.pin_memory()
        return tensor.to(device, non_blocking=bool(tensor.is_pinned()))
    return tensor.to(device)
