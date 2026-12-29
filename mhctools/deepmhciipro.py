# Copyright (c) 2026 Mount Sinai School of Medicine
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0

"""Out-of-process wrapper for DeepMHCIIpro (Zhu Lab, Fudan University).

DeepMHCIIpro (https://github.com/ZhuLab-Fudan/DeepMHCIIpro) is the pretrained
successor to DeepMHCII (You et al., *Bioinformatics* 2022; the original
``yourh/DeepMHCII`` repository does not publish model weights). Its 25-model
interaction-convolution + attention-MIL ensembles predict MHC class II eluted
ligand presentation (``EL``), binding affinity (``BA``, with IC50 nM), and
combined CD4+ T-cell epitope scores (``Epi``), with built-in per-allele
``%Rank`` thresholds, optional 3-residue N/C flanking context, and reverse
binding orientation support across 11,053 human, mouse, and animal MHC-II
alleles.

Licensing / isolation
---------------------
DeepMHCIIpro's Zenodo archive (record 22004639) is distributed under
GPL-3.0-or-later. ``mhctools`` vendors none of its source or weights and never
imports ``deepmhc`` into the Apache-2.0 host interpreter: ``mhctools fetch
deepmhciipro`` downloads and SHA-256-verifies the pinned upstream wheel, and
inference executes out-of-process via :mod:`mhctools.deepmhciipro_sidecar`.
"""

from __future__ import annotations

from contextlib import suppress
from dataclasses import dataclass
import errno
import json
import math
import os
from pathlib import Path
import shutil
import tempfile
import threading
from uuid import uuid4
import zipfile

import numpy as np
import pandas as pd

from ._validation import (
    deduplicate_batch,
    normalize_flanks,
    normalize_pair_inputs,
    split_allele_inputs,
    validate_timeout,
)
from .allele_formats import netmhciipan_allele_name, parse_allele
from .artifacts import artifact_status, data_path, fetch as fetch_artifact
from .hardware import (
    GIB,
    PredictorCapabilities,
    plan_execution,
    resolve_precision,
    shard_across_devices,
)
from .model_bundles import BUNDLES, DEEPMHCIIPRO
from .optional_backend import (
    ModelIdentity,
    _OFFLINE_BOOTSTRAP,
    sidecar_environment,
    sidecar_import_error,
)
from .pred import (
    Kind,
    MeasurementContext,
    PeptideResult,
    Prediction,
    peptide_results_dataframe,
)
from .process_helpers import resolve_sidecar_python
from .unsupported_allele import UnsupportedAllele
from .unsupported_residue import UnsupportedResidueError
from .warm_worker import WarmSidecarWorker, WarmWorkerPool
from .wrapper_base import NewModelPredictorMixin, scan_protein_windows


DEEPMHCIIPRO_VERSION = DEEPMHCIIPRO
DEEPMHCIIPRO_HOME_ENV = "DEEPMHCIIPRO_HOME"
DEEPMHCIIPRO_PYTHON_ENV = "DEEPMHCIIPRO_PYTHON"
DEEPMHCIIPRO_MIN_PEPTIDE_LENGTH = 9
DEEPMHCIIPRO_MAX_PEPTIDE_LENGTH = 21
DEEPMHCIIPRO_FLANK_LENGTH = 3
DEEPMHCIIPRO_MAX_ENSEMBLE_MODELS = 25
DEEPMHCIIPRO_WHEEL_NAME = f"deepmhcpro-{DEEPMHCIIPRO_VERSION}-py3-none-any.whl"

_STANDARD_AMINO_ACIDS = frozenset("ACDEFGHIKLMNPQRSTVWY")
_ALLOWED_FLANK_CHARS = _STANDARD_AMINO_ACIDS | {"X"}
_NO_CONTEXT_TOKEN = "XXXXXXXXXXXX"

_CACHE_LOCK = threading.Lock()
_ALLELE_SET_CACHE: dict[tuple[str, int, int], frozenset[str]] = {}
_DEEPMHCIIPRO_WORKER_POOL = WarmWorkerPool()


@dataclass
class DeepMHCIIproResult:
    """Complete parsed output from one :class:`DeepMHCIIpro` prediction call.

    ``table`` preserves the native EL/BA/Epi scores, calibrated ``%Rank``
    values, predicted IC50 (nM), 9-mer ``binding_core``, zero-based
    ``core_start``, and ``reverse_binding`` orientation aligned with
    ``predictions``.
    """

    table: pd.DataFrame
    predictions: list[PeptideResult]


def _affinity_nm(score: float) -> float:
    """Invert DeepMHCIIpro's ``1 - log(IC50) / log(50000)`` BA transform."""
    clamped = min(max(float(score), 0.0), 1.0)
    return 50000.0 ** (1.0 - clamped)


def format_deepmhciipro_context(
        peptide: str,
        n_flank: str = "",
        c_flank: str = "",
        *,
        use_context: bool = True,
        input_index: int = 0) -> str:
    """Build DeepMHCIIpro's 12-character flanking context string.

    Parameters
    ----------
    peptide : str
        Normalized peptide sequence (length >= 9).
    n_flank : str, optional
        Upstream N-terminal flanking sequence; the last 3 residues are kept
        and left-padded with ``X``.
    c_flank : str, optional
        Downstream C-terminal flanking sequence; the first 3 residues are kept
        and right-padded with ``X``.
    use_context : bool
        When ``False``, return the upstream no-context sentinel
        ``"XXXXXXXXXXXX"``. When ``True``, leading/trailing ``X`` padding is
        converted to ``"0"`` to match upstream ``deepmhc.deepmhcii.data_utils``.
    input_index : int, optional
        Row index attached to :class:`~mhctools.UnsupportedResidueError`.

    Returns
    -------
    str
        12-character context token.
    """
    n_clean = (n_flank or "").strip().upper()
    c_clean = (c_flank or "").strip().upper()
    n_used = n_clean[-DEEPMHCIIPRO_FLANK_LENGTH:] if n_clean else ""
    c_used = c_clean[:DEEPMHCIIPRO_FLANK_LENGTH] if c_clean else ""

    bad_n = set(n_used) - _ALLOWED_FLANK_CHARS
    if bad_n:
        raise UnsupportedResidueError(
            "DeepMHCIIpro N-flank %r for peptide %r contains unsupported character(s): %s"
            % (n_flank, peptide, "".join(sorted(bad_n))),
            peptides=(peptide,),
            residues=bad_n,
            input_indices=(input_index,),
            field="n_flank",
            predictor_name="DeepMHCIIpro",
        )
    bad_c = set(c_used) - _ALLOWED_FLANK_CHARS
    if bad_c:
        raise UnsupportedResidueError(
            "DeepMHCIIpro C-flank %r for peptide %r contains unsupported character(s): %s"
            % (c_flank, peptide, "".join(sorted(bad_c))),
            peptides=(peptide,),
            residues=bad_c,
            input_indices=(input_index,),
            field="c_flank",
            predictor_name="DeepMHCIIpro",
        )

    if not use_context:
        return _NO_CONTEXT_TOKEN

    n_padded = n_used.rjust(DEEPMHCIIPRO_FLANK_LENGTH, "X")
    c_padded = c_used.ljust(DEEPMHCIIPRO_FLANK_LENGTH, "X")
    raw_context = n_padded + peptide[:3] + peptide[-3:] + c_padded
    if raw_context == _NO_CONTEXT_TOKEN:
        return raw_context
    lead = len(raw_context) - len(raw_context.lstrip("X"))
    trail = len(raw_context) - len(raw_context.rstrip("X"))
    return ("0" * lead) + raw_context.strip("X") + ("0" * trail)


def normalize_deepmhciipro_allele(allele: str) -> tuple[str, str]:
    """Return ``(canonical_allele, native_deepmhciipro_key)`` for an MHC-II allele."""
    parsed = parse_allele(allele)
    if not parsed.is_class2:
        raise UnsupportedAllele(
            f"DeepMHCIIpro requires MHC class II alleles, got {allele!r}"
        )
    native = netmhciipan_allele_name(parsed)
    return parsed.to_string(), native


def _validate_unpacked_root(root: Path) -> Path:
    required = (
        root / "deepmhc" / "__init__.py",
        root / "deepmhc" / "configure" / "mhcii_data.yaml",
        root / "deepmhc" / "data" / "MHCII_pseudosequence.2023.all.X.dat",
        root / "deepmhc" / "models" / "mhcii" / "PMC-0.pt",
    )
    missing = [str(p) for p in required if not p.exists()]
    if missing:
        raise FileNotFoundError(
            f"Incomplete DeepMHCIIpro installation at {root}; missing {', '.join(missing)}"
        )
    return root


def _unpack_wheel_if_needed(wheel_path: Path, cache_root: Path, expected_sha256: str) -> Path:
    """Atomically extract a verified DeepMHCIIpro wheel once into *cache_root*."""
    marker = cache_root / ".mhctools-unpacked.json"
    if marker.is_file():
        try:
            meta = json.loads(marker.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            meta = None
        if (isinstance(meta, dict)
                and meta.get("wheel_sha256") == expected_sha256
                and (cache_root / "deepmhc" / "__init__.py").is_file()):
            return _validate_unpacked_root(cache_root)

    cache_root.parent.mkdir(parents=True, exist_ok=True)
    tmp_dir = Path(
        tempfile.mkdtemp(prefix=".deepmhciipro-unpack-", dir=str(cache_root.parent))
    )
    try:
        with zipfile.ZipFile(wheel_path, "r") as archive:
            for member in archive.infolist():
                if not member.filename.startswith("deepmhc/"):
                    continue
                target = (tmp_dir / member.filename).resolve()
                if not str(target).startswith(str(tmp_dir.resolve()) + os.sep):
                    raise ValueError(f"Unsafe wheel path entry: {member.filename!r}")
                if member.is_dir():
                    target.mkdir(parents=True, exist_ok=True)
                else:
                    target.parent.mkdir(parents=True, exist_ok=True)
                    with archive.open(member) as reader, target.open("wb") as writer:
                        shutil.copyfileobj(reader, writer)
        (tmp_dir / ".mhctools-unpacked.json").write_text(
            json.dumps({"wheel_sha256": expected_sha256}, sort_keys=True) + "\n",
            encoding="utf-8",
        )
        _validate_unpacked_root(tmp_dir)
        if cache_root.exists():
            shutil.rmtree(cache_root, ignore_errors=True)
        try:
            tmp_dir.rename(cache_root)
        except OSError as error:
            if error.errno not in (errno.ENOTEMPTY, errno.EEXIST):
                raise
            return _validate_unpacked_root(cache_root)
    finally:
        if tmp_dir.exists():
            shutil.rmtree(tmp_dir, ignore_errors=True)
    return _validate_unpacked_root(cache_root)


def resolve_deepmhciipro_home(
        deepmhciipro_home: str | Path | None = None,
        data_dir: str | Path | None = None) -> tuple[Path, ModelIdentity]:
    """Resolve an unpacked DeepMHCIIpro package root and its provenance identity."""
    override = deepmhciipro_home or os.getenv(DEEPMHCIIPRO_HOME_ENV)
    if override:
        resolved = Path(override).expanduser().resolve()
        if resolved.is_file() and resolved.suffix == ".whl":
            stat = resolved.stat()
            tag = f"user-{stat.st_size}-{stat.st_mtime_ns}"
            unpacked = _unpack_wheel_if_needed(
                resolved,
                data_path(data_dir) / "artifacts" / "deepmhciipro" / "unpacked" / tag,
                tag,
            )
            return unpacked, ModelIdentity(
                software_version=DEEPMHCIIPRO_VERSION,
                model_name="deepmhciipro",
            )
        if resolved.is_dir():
            return _validate_unpacked_root(resolved), ModelIdentity(
                software_version=DEEPMHCIIPRO_VERSION,
                model_name="deepmhciipro",
            )
        raise FileNotFoundError(
            f"DeepMHCIIpro path does not exist: {resolved}. "
            f"Set {DEEPMHCIIPRO_HOME_ENV} to an unpacked wheel/checkout or "
            "run `mhctools fetch deepmhciipro`."
        )

    status = artifact_status("deepmhciipro", data_dir=data_dir)
    if status.status != "ready":
        raise FileNotFoundError(status.detail)
    wheel_path = Path(status.path) / DEEPMHCIIPRO_WHEEL_NAME
    if not wheel_path.is_file():
        raise FileNotFoundError(
            f"Verified DeepMHCIIpro wheel missing at {wheel_path}. "
            "Run `mhctools fetch deepmhciipro`."
        )
    bundle = BUNDLES["deepmhciipro"]
    unpacked_dir = (
        data_path(data_dir) / "artifacts" / "deepmhciipro" / "unpacked" / bundle.revision
    )
    root = _unpack_wheel_if_needed(
        wheel_path, unpacked_dir, bundle.assets[DEEPMHCIIPRO_WHEEL_NAME]["sha256"]
    )
    identity = ModelIdentity(
        software_version=status.software_version or DEEPMHCIIPRO_VERSION,
        model_name="deepmhciipro",
        weights_version=status.weights_version or bundle.revision,
        weights_sha256=status.weights_sha256,
    )
    return root, identity


def deepmhciipro_runtime_error(python: str, timeout: float = 15.0) -> str | None:
    """Bounded offline check that *python* can import torch and numpy."""
    return sidecar_import_error(
        python, "import numpy\nimport torch\n", timeout=timeout
    )


def _load_supported_alleles(package_root: Path) -> frozenset[str]:
    pseudo_path = package_root / "deepmhc" / "data" / "MHCII_pseudosequence.2023.all.X.dat"
    if not pseudo_path.is_file():
        raise FileNotFoundError(
            f"DeepMHCIIpro pseudosequence table not found: {pseudo_path}"
        )
    real_path = os.path.realpath(pseudo_path)
    st = os.stat(real_path)
    cache_key = (real_path, st.st_mtime_ns, st.st_size)
    with _CACHE_LOCK:
        cached = _ALLELE_SET_CACHE.get(cache_key)
    if cached is not None:
        return cached
    alleles = []
    with pseudo_path.open(encoding="utf-8") as handle:
        for line in handle:
            parts = line.split()
            if len(parts) >= 2:
                alleles.append(parts[0])
    if not alleles:
        raise ValueError(f"DeepMHCIIpro pseudosequence table is empty: {pseudo_path}")
    frozen = frozenset(alleles)
    with _CACHE_LOCK:
        return _ALLELE_SET_CACHE.setdefault(cache_key, frozen)


class DeepMHCIIpro(NewModelPredictorMixin):
    """DeepMHCIIpro MHC class II presentation, binding-affinity, and epitope predictor.

    Parameters
    ----------
    alleles : str or list of str
        MHC class II alleles (human HLA-DR/DP/DQ, mouse H-2, BoLA, etc.).
    mode : {"both", "el", "ba", "epi"}
        ``"both"`` (default) emits both ``pMHC_presentation`` (EL) and
        ``pMHC_affinity`` (BA + predicted IC50 nM) from one forward pass.
        ``"el"`` emits presentation only; ``"ba"`` emits affinity only;
        ``"epi"`` emits combined CD4+ T-cell epitope ``immunogenicity`` scores
        (upstream average of BA and EL).
    use_context : bool or None, optional
        Whether to use the flank-aware ``PMC-Context`` ensemble. ``None``
        (default) selects ``PMC-Context`` automatically whenever any non-empty
        ``n_flanks`` or ``c_flanks`` are passed, and ``PMC`` otherwise.
    reverse : bool
        Whether to allow reverse binding orientation (default ``True``).
    num_models : int
        Number of checkpoints in the ensemble to average (1..25; default 25).
    start_id : int
        Starting checkpoint index (default 0).
    device : str, default "auto"
        PyTorch device passed to the isolated worker (``"auto"``, ``"cuda"``,
        ``"cuda:<idx>"``, ``"mps"``, or ``"cpu"``). ``"auto"`` selects CUDA,
        Apple Silicon MPS, or CPU via :func:`~mhctools.plan_execution`.
    batch_size : int or "auto", default "auto"
        Batch size per forward pass (4096 on CUDA, 1024 on MPS, 256 on CPU).
    num_workers : int or "auto", default "auto"
        Number of GPUs to shard large batches across (when ``device="auto"``).
    deepmhciipro_home : path-like, optional
        Optional unpacked wheel/checkout or ``.whl`` path. Overrides
        ``DEEPMHCIIPRO_HOME`` and the managed ``mhctools fetch deepmhciipro``
        cache.
    python : str, optional
        Python interpreter for the isolated sidecar subprocess (defaults to
        ``DEEPMHCIIPRO_PYTHON`` or the current interpreter).
    data_dir : path-like, optional
        Override the ``mhctools`` artifact cache directory.
    timeout : float
        Subprocess timeout in seconds (default 600).
    """

    VALID_MODES = ("both", "el", "ba", "epi")
    mhc_class = "II"
    mhc_dependence = "single_allele"
    uses_flanking_sequences = True
    default_peptide_lengths: tuple[int, ...] = (15,)

    @classmethod
    def capabilities(cls) -> PredictorCapabilities:
        """Return DeepMHCIIpro's hardware backend preferences and batch-size defaults."""
        return PredictorCapabilities(
            supported_backends=("cuda", "mps", "cpu"),
            supports_multi_gpu=True,
            min_vram_bytes=2 * GIB,
            host_ram_per_worker_bytes=2 * GIB,
            default_batch_size_by_backend=(("cuda", 4096), ("mps", 1024), ("cpu", 256)),
            multi_gpu_min_workload=10_000,
        )

    @classmethod
    def class_kind_support(cls):
        return {
            Kind.pMHC_presentation: {
                "mhc_dependence": "single_allele",
                "mhc_class": "II",
            },
            Kind.pMHC_affinity: {
                "mhc_dependence": "single_allele",
                "mhc_class": "II",
            },
        }

    @classmethod
    def fetch(cls, version=None, data_dir=None):
        """Fetch and SHA-256-verify the pinned DeepMHCIIpro release bundle."""
        return fetch_artifact("deepmhciipro", version=version, data_dir=data_dir)

    def __init__(
            self,
            alleles,
            mode="both",
            *,
            use_context=None,
            reverse=True,
            num_models=DEEPMHCIIPRO_MAX_ENSEMBLE_MODELS,
            start_id=0,
            device="auto",
            batch_size="auto",
            num_workers="auto",
            precision=None,
            deepmhciipro_home=None,
            python=None,
            data_dir=None,
            timeout=600):
        alleles = split_allele_inputs(alleles)
        if not alleles:
            raise ValueError("DeepMHCIIpro requires at least one allele")
        if mode not in self.VALID_MODES:
            raise ValueError(
                f"mode must be one of {self.VALID_MODES}, got {mode!r}"
            )
        if use_context is not None and not isinstance(use_context, bool):
            raise TypeError(
                f"use_context must be bool or None, got {type(use_context).__name__}"
            )
        if not isinstance(reverse, bool):
            raise TypeError(f"reverse must be bool, got {type(reverse).__name__}")
        if (isinstance(start_id, bool) or not isinstance(start_id, int)
                or start_id < 0):
            raise ValueError(f"start_id must be a non-negative int, got {start_id!r}")
        if (isinstance(num_models, bool) or not isinstance(num_models, int)
                or num_models <= 0
                or start_id + num_models > DEEPMHCIIPRO_MAX_ENSEMBLE_MODELS):
            raise ValueError(
                f"num_models must satisfy 1 <= num_models and "
                f"start_id + num_models <= {DEEPMHCIIPRO_MAX_ENSEMBLE_MODELS}, "
                f"got start_id={start_id!r}, num_models={num_models!r}"
            )
        plan = plan_execution(
            self.capabilities(),
            device=device,
            num_workers=num_workers,
            batch_size=batch_size,
            predictor_name=type(self).__name__,
        )
        assert plan.batch_size is not None

        self.mode = mode
        self.use_context = use_context
        self.uses_flanking_sequences = use_context is not False
        self.reverse = reverse
        self.start_id = start_id
        self.num_models = num_models
        self._requested_device = device
        self._requested_num_workers = num_workers
        self.execution_plan = plan
        self.device = plan.device
        self.num_workers = plan.num_workers
        self.batch_size: int = plan.batch_size
        self.precision = resolve_precision(precision)
        self.timeout = validate_timeout(timeout)
        self.data_dir = data_dir
        self.python = resolve_sidecar_python(python, DEEPMHCIIPRO_PYTHON_ENV)
        self.package_root, self._identity = resolve_deepmhciipro_home(
            deepmhciipro_home=deepmhciipro_home, data_dir=data_dir
        )
        self.predictor_version = self._identity.software_version or DEEPMHCIIPRO_VERSION
        self._supported_alleles = _load_supported_alleles(self.package_root)

        deduped: dict[str, str] = {}
        for allele in alleles:
            canonical, native = normalize_deepmhciipro_allele(allele)
            if native not in self._supported_alleles:
                raise UnsupportedAllele(
                    f"Allele {allele!r} ({native}) is not in DeepMHCIIpro's "
                    "pseudosequence catalog"
                )
            deduped.setdefault(canonical, native)
        self.alleles = list(deduped)
        self._allele_keys = list(deduped.values())
        self.last_qc: pd.DataFrame | None = None

    def __str__(self):
        return (
            f"{type(self).__name__}(mode={self.mode}, alleles={self.alleles}, "
            f"use_context={self.use_context}, reverse={self.reverse})"
        )

    def kind_support(self):
        support = {}
        if self.mode in ("both", "el"):
            support[Kind.pMHC_presentation] = {
                "mhc_dependence": "single_allele",
                "mhc_class": "II",
            }
        if self.mode in ("both", "ba"):
            support[Kind.pMHC_affinity] = {
                "mhc_dependence": "single_allele",
                "mhc_class": "II",
            }
        if self.mode == "epi":
            support[Kind.immunogenicity] = {
                "mhc_dependence": "single_allele",
                "mhc_class": "II",
            }
        return support

    def _check_peptides(self, peptides: list[str]) -> None:
        for idx, peptide in enumerate(peptides):
            if not (DEEPMHCIIPRO_MIN_PEPTIDE_LENGTH
                    <= len(peptide) <= DEEPMHCIIPRO_MAX_PEPTIDE_LENGTH):
                raise ValueError(
                    f"DeepMHCIIpro supports peptide lengths "
                    f"{DEEPMHCIIPRO_MIN_PEPTIDE_LENGTH}–{DEEPMHCIIPRO_MAX_PEPTIDE_LENGTH}, "
                    f"got {len(peptide)}-mer {peptide!r}"
                )
            bad = set(peptide) - _STANDARD_AMINO_ACIDS
            if bad:
                raise UnsupportedResidueError(
                    f"DeepMHCIIpro peptide {peptide!r} has invalid amino acid(s): "
                    f"{''.join(sorted(bad))}",
                    peptides=(peptide,),
                    residues=bad,
                    input_indices=(idx,),
                    field="peptide",
                    predictor_name=type(self).__name__,
                )

    def _run_sidecar(
            self,
            unique_items: list[tuple[str, str, str]],
            *,
            use_context: bool,
            device: str | None = None) -> list[dict]:
        target_device = self.device if device is None else str(device)
        script_path = Path(__file__).with_name("deepmhciipro_sidecar.py").resolve()
        worker_key = (
            os.path.realpath(self.python),
            os.path.realpath(str(self.package_root)),
            bool(use_context),
            int(self.start_id),
            int(self.num_models),
            target_device,
            self.precision,
            "PMC",
        )

        def _start_worker() -> WarmSidecarWorker:
            work = Path(tempfile.mkdtemp(prefix="mhctools-deepmhciipro-warm-"))
            env = sidecar_environment(dict(os.environ, PYTHONDONTWRITEBYTECODE="1"))
            env.pop("PYTHONPATH", None)
            command = [
                self.python,
                "-c",
                _OFFLINE_BOOTSTRAP,
                str(script_path),
                "--serve",
                str(self.package_root),
                "1" if use_context else "0",
                str(self.start_id),
                str(self.num_models),
                target_device,
                self.precision,
                "PMC",
            ]
            try:
                return WarmSidecarWorker(
                    "deepmhciipro",
                    command,
                    cwd=work,
                    environment=env,
                    cleanup_dir=work,
                )
            except Exception:
                shutil.rmtree(work, ignore_errors=True)
                raise

        worker = _DEEPMHCIIPRO_WORKER_POOL.get_or_start(worker_key, _start_worker)
        req_id = uuid4().hex
        in_path = worker.cwd / f"req_{req_id}.tsv"
        out_path = worker.cwd / f"resp_{req_id}.npz"
        try:
            with in_path.open("w", encoding="utf-8") as handle:
                for pep, key, ctx in unique_items:
                    handle.write(f"{pep}\t{key}\t{ctx}\n")
            response = worker.call(
                {
                    "op": "predict",
                    "input_path": str(in_path),
                    "output_path": str(out_path),
                    "batch_size": self.batch_size,
                    "reverse": self.reverse,
                },
                timeout=self.timeout,
            )
            if not response.get("ok"):
                err_msg = str(response.get("error") or "unknown sidecar error")
                tb = str(response.get("traceback") or "").strip()
                detail = f"{err_msg}\n{tb}" if tb else err_msg
                raise RuntimeError(f"deepmhciipro inference failed:\n{detail}")
            with np.load(out_path, allow_pickle=False) as data:
                el_scores = data["el_score"].tolist()
                el_ranks = data["el_rank"].tolist()
                ba_scores = data["ba_score"].tolist()
                ba_ranks = data["ba_rank"].tolist()
                core_starts = data["core_start"].tolist()
                reverse_flags = data["reverse_binding"].tolist()
        except RuntimeError:
            if not worker.is_alive:
                _DEEPMHCIIPRO_WORKER_POOL.evict(worker_key, worker)
            raise
        finally:
            for temp_file in (in_path, out_path):
                if temp_file.exists():
                    with suppress(OSError):
                        temp_file.unlink()

        if len(el_scores) != len(unique_items):
            raise RuntimeError(
                f"DeepMHCIIpro worker returned {len(el_scores)} "
                f"rows for {len(unique_items)} inputs"
            )
        rows: list[dict] = []
        for idx, (pep, _key, _ctx) in enumerate(unique_items):
            el_score = float(el_scores[idx])
            el_rank = float(el_ranks[idx])
            ba_score = float(ba_scores[idx])
            ba_rank = float(ba_ranks[idx])
            for metric_name, val in (
                ("el_score", el_score),
                ("el_rank", el_rank),
                ("ba_score", ba_score),
                ("ba_rank", ba_rank),
            ):
                if not math.isfinite(val):
                    raise ValueError(
                        f"DeepMHCIIpro returned non-finite {metric_name}: {val!r}"
                    )
            core_start = int(core_starts[idx])
            rows.append({
                "el_score": el_score,
                "el_rank": el_rank,
                "ba_score": ba_score,
                "ba_rank": ba_rank,
                "core_start": core_start,
                "binding_core": pep[core_start:core_start + 9],
                "reverse_binding": bool(reverse_flags[idx]),
            })
        return rows

    def _score_pairs_detailed(
            self,
            peptide_list: list[str],
            allele_list: list[str],
            n_flanks=None,
            c_flanks=None) -> tuple[pd.DataFrame, list[PeptideResult]]:
        if not peptide_list:
            empty_table = pd.DataFrame(columns=[
                "peptide", "allele", "n_flank", "c_flank",
                "el_score", "el_rank", "ba_score", "ba_ic50_nm", "ba_rank",
                "epi_score", "epi_rank", "binding_core", "core_start",
                "reverse_binding", "context_used",
            ])
            self.last_qc = empty_table
            return empty_table, []

        self._check_peptides(peptide_list)
        n_list = normalize_flanks(n_flanks, len(peptide_list), name="n_flanks")
        c_list = normalize_flanks(c_flanks, len(peptide_list), name="c_flanks")
        n_values = [""] * len(peptide_list) if n_list is None else n_list
        c_values = [""] * len(peptide_list) if c_list is None else c_list
        has_flanks = any(n_values) or any(c_values)
        context_used = has_flanks if self.use_context is None else self.use_context

        allele_cache: dict[str, tuple[str, str]] = {}
        canonical_alleles: list[str] = []
        allele_keys: list[str] = []
        for allele in allele_list:
            cached = allele_cache.get(allele)
            if cached is None:
                canonical, native = normalize_deepmhciipro_allele(allele)
                if native not in self._supported_alleles:
                    raise UnsupportedAllele(
                        f"Allele {allele!r} ({native}) is not in DeepMHCIIpro's "
                        "pseudosequence catalog"
                    )
                cached = (canonical, native)
                allele_cache[allele] = cached
            canonical_alleles.append(cached[0])
            allele_keys.append(cached[1])

        contexts = [
            format_deepmhciipro_context(
                pep, nf, cf, use_context=context_used, input_index=idx
            )
            for idx, (pep, nf, cf) in enumerate(
                zip(peptide_list, n_values, c_values, strict=True)
            )
        ]

        batch_keys = list(zip(peptide_list, allele_keys, contexts, strict=True))

        def _score_unique(unique: list[tuple[str, str, str]]) -> list[dict]:
            req_dev = getattr(self, "_requested_device", None)
            if req_dev is not None:
                run_plan = plan_execution(
                    self.capabilities(),
                    device=req_dev,
                    num_workers=getattr(self, "_requested_num_workers", "auto"),
                    batch_size=self.batch_size,
                    workload_size=len(unique),
                    predictor_name=type(self).__name__,
                    log_plan=False,
                )
                self.execution_plan = run_plan
                devices = run_plan.devices
            else:
                devices = (self.device,)
            if len(devices) == 1 and devices[0] == self.device:
                return self._run_sidecar(unique, use_context=context_used)
            return shard_across_devices(
                unique,
                devices,
                lambda dev, shard: self._run_sidecar(
                    shard, use_context=context_used, device=dev
                ),
            )

        scored_rows = deduplicate_batch(batch_keys, _score_unique)

        variant = "PMC-Context" if context_used else "PMC"
        identity_fields = ModelIdentity(
            software_version=self._identity.software_version,
            model_name=variant,
            weights_version=self._identity.weights_version,
            weights_sha256=self._identity.weights_sha256,
        ).identity_fields()
        el_ctx = MeasurementContext(
            estimate_type="ml_predicted",
            score_semantics="presentation_probability",
        )
        ba_ctx = MeasurementContext(
            estimate_type="ml_predicted",
            score_semantics="normalized_binding_affinity",
            unit="nM",
            transform="linear",
        )
        epi_ctx = MeasurementContext(
            estimate_type="ml_predicted",
            score_semantics="epitope_score",
        )

        table_rows = []
        results: list[PeptideResult] = []
        for pep, allele, nf, cf, row in zip(
                peptide_list, canonical_alleles, n_values, c_values, scored_rows, strict=True):
            el_score = float(row["el_score"])
            el_rank = min(max(float(row["el_rank"]), 0.0), 100.0)
            ba_score = float(row["ba_score"])
            ba_rank = min(max(float(row["ba_rank"]), 0.0), 100.0)
            ba_ic50 = _affinity_nm(ba_score)
            epi_score = 0.5 * (ba_score + el_score)
            epi_rank = 0.5 * (ba_rank + el_rank)

            table_rows.append({
                "peptide": pep,
                "allele": allele,
                "n_flank": nf,
                "c_flank": cf,
                "el_score": el_score,
                "el_rank": el_rank,
                "ba_score": ba_score,
                "ba_ic50_nm": ba_ic50,
                "ba_rank": ba_rank,
                "epi_score": epi_score,
                "epi_rank": epi_rank,
                "binding_core": str(row["binding_core"]),
                "core_start": int(row["core_start"]),
                "reverse_binding": bool(row["reverse_binding"]),
                "context_used": context_used,
            })

            preds = []
            if self.mode in ("both", "el"):
                preds.append(Prediction(
                    kind=Kind.pMHC_presentation,
                    score=el_score,
                    percentile_rank=el_rank,
                    peptide=pep,
                    allele=allele,
                    predictor_name="deepmhciipro_el",
                    predictor_version=self.predictor_version,
                    measurement_context=el_ctx,
                    **identity_fields,
                ))
            if self.mode in ("both", "ba"):
                preds.append(Prediction(
                    kind=Kind.pMHC_affinity,
                    score=ba_score,
                    value=ba_ic50,
                    percentile_rank=ba_rank,
                    peptide=pep,
                    allele=allele,
                    predictor_name="deepmhciipro_ba",
                    predictor_version=self.predictor_version,
                    measurement_context=ba_ctx,
                    **identity_fields,
                ))
            if self.mode == "epi":
                preds.append(Prediction(
                    kind=Kind.immunogenicity,
                    score=epi_score,
                    percentile_rank=epi_rank,
                    peptide=pep,
                    allele=allele,
                    predictor_name="deepmhciipro_epi",
                    predictor_version=self.predictor_version,
                    measurement_context=epi_ctx,
                    **identity_fields,
                ))
            results.append(PeptideResult(preds=tuple(preds)))

        table = pd.DataFrame(table_rows)
        self.last_qc = table
        return table, results

    def predict_pairs(self, peptides, alleles=None, n_flanks=None, c_flanks=None):
        """Predict explicit peptide/allele pairs, preserving order and duplicates."""
        peptide_list, allele_list = normalize_pair_inputs(peptides, alleles)
        _, results = self._score_pairs_detailed(
            peptide_list, allele_list, n_flanks=n_flanks, c_flanks=c_flanks
        )
        return results

    def predict_pairs_dataframe(
            self, peptides, alleles=None, sample_name="", n_flanks=None, c_flanks=None):
        """Flatten :meth:`predict_pairs` to a canonical DataFrame."""
        if not isinstance(sample_name, str):
            raise TypeError(
                f"sample_name must be str, got {type(sample_name).__name__}"
            )
        return peptide_results_dataframe(
            self.predict_pairs(
                peptides, alleles, n_flanks=n_flanks, c_flanks=c_flanks
            ),
            sample_name,
        )

    def predict_detailed(self, peptides, n_flanks=None, c_flanks=None):
        """Predict every peptide across configured alleles, returning scores and binding cores."""
        peptide_list = self._normalize_peptides(peptides)
        n_list = normalize_flanks(n_flanks, len(peptide_list), name="n_flanks")
        c_list = normalize_flanks(c_flanks, len(peptide_list), name="c_flanks")
        if not peptide_list:
            table, _ = self._score_pairs_detailed([], [])
            return DeepMHCIIproResult(table=table, predictions=[])
        n_values = [""] * len(peptide_list) if n_list is None else n_list
        c_values = [""] * len(peptide_list) if c_list is None else c_list

        expanded_peps = []
        expanded_alleles = []
        expanded_n = []
        expanded_c = []
        for pep, nf, cf in zip(peptide_list, n_values, c_values, strict=True):
            for allele in self.alleles:
                expanded_peps.append(pep)
                expanded_alleles.append(allele)
                expanded_n.append(nf)
                expanded_c.append(cf)

        table, flat_results = self._score_pairs_detailed(
            expanded_peps,
            expanded_alleles,
            n_flanks=expanded_n if n_flanks is not None else None,
            c_flanks=expanded_c if c_flanks is not None else None,
        )
        n_alleles = len(self.alleles)
        grouped = [
            PeptideResult(
                preds=tuple(
                    pred
                    for item in flat_results[i:i + n_alleles]
                    for pred in item.preds
                )
            )
            for i in range(0, len(flat_results), n_alleles)
        ]
        return DeepMHCIIproResult(table=table, predictions=grouped)

    def predict(self, peptides, n_flanks=None, c_flanks=None):
        """Predict each peptide against every configured allele."""
        return self.predict_detailed(
            peptides, n_flanks=n_flanks, c_flanks=c_flanks
        ).predictions

    def predict_proteins(self, sequence_dict, peptide_lengths=None):
        """Scan protein sequences, passing 3-aa N/C flanks unless context is disabled."""
        flank_len = 0 if self.use_context is False else DEEPMHCIIPRO_FLANK_LENGTH
        return scan_protein_windows(
            self,
            sequence_dict,
            peptide_lengths=peptide_lengths,
            n_flank_length=flank_len,
            c_flank_length=flank_len,
        )

    def predict_proteins_dataframe(
            self, sequence_dict, peptide_lengths=None, sample_name=""):
        """``predict_proteins()`` flattened to a canonical DataFrame."""
        if not isinstance(sample_name, str):
            raise TypeError(
                f"sample_name must be str, got {type(sample_name).__name__}"
            )
        return peptide_results_dataframe(
            self.predict_proteins(sequence_dict, peptide_lengths=peptide_lengths),
            sample_name,
        )


class DeepMHCIIpro_EL(DeepMHCIIpro):
    """DeepMHCIIpro eluted-ligand presentation predictor."""

    @classmethod
    def class_kind_support(cls):
        return {
            Kind.pMHC_presentation: {
                "mhc_dependence": "single_allele",
                "mhc_class": "II",
            }
        }

    def __init__(self, alleles, **kwargs):
        kwargs.pop("mode", None)
        DeepMHCIIpro.__init__(self, alleles=alleles, mode="el", **kwargs)


class DeepMHCIIpro_BA(DeepMHCIIpro):
    """DeepMHCIIpro binding-affinity predictor."""

    @classmethod
    def class_kind_support(cls):
        return {
            Kind.pMHC_affinity: {
                "mhc_dependence": "single_allele",
                "mhc_class": "II",
            }
        }

    def __init__(self, alleles, **kwargs):
        kwargs.pop("mode", None)
        DeepMHCIIpro.__init__(self, alleles=alleles, mode="ba", **kwargs)


class DeepMHCIIpro_Epi(DeepMHCIIpro):
    """DeepMHCIIpro CD4+ T-cell epitope / immunogenicity predictor."""

    @classmethod
    def class_kind_support(cls):
        return {
            Kind.immunogenicity: {
                "mhc_dependence": "single_allele",
                "mhc_class": "II",
            }
        }

    def __init__(self, alleles, **kwargs):
        kwargs.pop("mode", None)
        DeepMHCIIpro.__init__(self, alleles=alleles, mode="epi", **kwargs)
