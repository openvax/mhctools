# Copyright (c) 2026 Mount Sinai School of Medicine
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0

"""Pure-PyTorch wrapper for TLStab pMHC class I stability prediction.

TLStab (Fasoulis, Paliouras & Kavraki; https://github.com/KavrakiLab/TL-MHC)
is a 10-fold transfer-learned multilayer perceptron ensemble that predicts
peptide-MHC class I complex kinetic half-life in hours (``Kind.pMHC_stability``)
from 8–15mer peptides and 34-residue NetMHCpan MHC-I pocket pseudosequences.

Upstream publishes no LICENSE file (``unlicensed`` tier; fetch with
``mhctools fetch tlstab --accept-license`` or point ``TLSTAB_HOME`` at a local
checkout). ``mhctools`` runs the exact 10-fold PyTorch MLP forward pass
directly on CPU, Apple Silicon MPS, or CUDA (with vectorized BLOSUM62 LUT
encoding, cached fold weights, optional mixed precision, and multi-GPU
sharding) with zero ``biopython`` or ``scikit-learn`` runtime dependency.
"""

from __future__ import annotations

from collections.abc import Iterable, Mapping
from contextlib import suppress
import csv
from dataclasses import dataclass
import importlib
import math
import os
from pathlib import Path
import threading
from typing import Any

import numpy as np
import pandas as pd

from ._validation import (
    deduplicate_batch,
    normalize_pair_inputs,
    split_allele_inputs,
)
from .allele_formats import netmhc_allele_name
from .allele_normalization import parse_allele
from .artifacts import artifact_status, fetch as fetch_artifact, resolve_artifact_path
from .hardware import (
    GIB,
    PredictorCapabilities,
    inference_autocast,
    move_tensor_to_device,
    plan_execution,
    resolve_precision,
    shard_across_devices,
)
from .local_alignment import BLOSUM62_AMINO_ACIDS, BLOSUM62_MATRIX
from .memory import register_model_cache
from .mhcseqs_alleles import resolve_netmhcpan_allele
from .optional_backend import ModelIdentity
from .pred import (
    Kind,
    MeasurementContext,
    PeptideResult,
    Prediction,
    peptide_results_dataframe,
)
from .rank_calibration import RankCalibrator, resolve_rank_calibrator
from .unsupported_allele import UnsupportedAllele
from .unsupported_residue import UnsupportedResidueError
from .wrapper_base import NewModelPredictorMixin, scan_protein_windows


TLSTAB_HOME_ENV = "TLSTAB_HOME"
TLSTAB_REVISION = "ec58087383f59f8afa9c1e8fbc8c5bb68e752ccb"
TLSTAB_MIN_PEPTIDE_LENGTH = 8
TLSTAB_MAX_PEPTIDE_LENGTH = 15
TLSTAB_ALIGNED_PEPTIDE_LENGTH = 45
TLSTAB_PSEUDOSEQ_LENGTH = 34
TLSTAB_FEATURE_WIDTH = 21
TLSTAB_NUM_FEATURES = (
    TLSTAB_ALIGNED_PEPTIDE_LENGTH + TLSTAB_PSEUDOSEQ_LENGTH
) * TLSTAB_FEATURE_WIDTH
TLSTAB_LATENT_DIM = 512
TLSTAB_NUM_FOLDS = 10
TLSTAB_ALL_FOLDS = tuple(range(1, TLSTAB_NUM_FOLDS + 1))
TLSTAB_MAX_HALF_LIFE_HOURS = -1.0 / math.log2(0.99)

# Upstream NCBI / Biopython BLOSUM62 alphabet order + 'X' padding index 20.
TLSTAB_AMINO_ACIDS = "ARNDCQEGHILKMFPSTWYV"
_STANDARD_AMINO_ACIDS = frozenset(TLSTAB_AMINO_ACIDS)
_PSEUDOSEQ_ALLOWED_CHARS = _STANDARD_AMINO_ACIDS | {"X"}
_PAD_CODE = 20

_TLSTAB_ASCII_LUT = np.full(256, -1, dtype=np.int64)
for _idx, _aa in enumerate(TLSTAB_AMINO_ACIDS):
    _TLSTAB_ASCII_LUT[ord(_aa)] = _idx
_TLSTAB_ASCII_LUT[ord("X")] = _PAD_CODE
_TLSTAB_ASCII_LUT.setflags(write=False)


def build_tlstab_blosum62_lut() -> np.ndarray:
    """Build TLStab's column-wise min-max scaled ``(21, 21)`` BLOSUM62 LUT."""
    perm = [BLOSUM62_AMINO_ACIDS.index(aa) for aa in TLSTAB_AMINO_ACIDS]
    blosum = BLOSUM62_MATRIX[np.ix_(perm, perm)].astype(np.float64)
    col_min = blosum.min(axis=0, keepdims=True)
    col_max = blosum.max(axis=0, keepdims=True)
    scaled = (blosum - col_min) / (col_max - col_min)
    lut = np.zeros((21, 21), dtype=np.float32)
    lut[:20, :20] = scaled.astype(np.float32)
    lut[20, 20] = 1.0
    lut.setflags(write=False)
    return lut


_BLOSUM62_SCALED_LUT = build_tlstab_blosum62_lut()

_CACHE_LOCK = threading.Lock()
_PSEUDOSEQ_TABLE_CACHE: dict[tuple[str, int, int], dict[str, str]] = {}
_FOLD_MODEL_CACHE: dict[tuple[str, tuple[int, ...], str], tuple[Any, ...]] = {}


def _clear_model_cache() -> int:
    with _CACHE_LOCK:
        count = len(_FOLD_MODEL_CACHE)
        _FOLD_MODEL_CACHE.clear()
        return count


register_model_cache("tlstab", _clear_model_cache)


@dataclass
class TLStabResult:
    """Complete parsed output from one :class:`TLStab` prediction call.

    ``table`` preserves predicted ``half_life_hours``, ensemble ``fold_std``,
    ``n_folds``, and optional calibrated ``percentile_rank`` aligned with
    ``predictions``.
    """

    table: pd.DataFrame
    predictions: list[PeptideResult]


def normalize_tlstab_allele(allele: str) -> str:
    """Validate and return the canonical MHC class I allele string for TLStab."""
    if not isinstance(allele, str) or not allele.strip():
        raise UnsupportedAllele(f"TLStab requires a non-empty class I allele, got {allele!r}")
    try:
        parsed = parse_allele(allele)
    except Exception as exc:
        raise UnsupportedAllele(
            f"TLStab could not parse MHC class I allele {allele!r}: {exc}"
        ) from exc
    if parsed.is_class2:
        raise UnsupportedAllele(
            f"TLStab predicts MHC class I stability only, got class II allele {allele!r}"
        )
    return parsed.to_string()


def _validate_tlstab_dir(root: Path) -> Path:
    """Return the ``TLStab`` directory containing ``models/weights`` and ``misc``."""
    candidates = (root, root / "TLStab")
    for candidate in candidates:
        weights_dir = candidate / "models" / "weights"
        pseudo_csv = candidate / "misc" / "updated_pseudosequences.csv"
        if (weights_dir.is_dir()
                and pseudo_csv.is_file()
                and any(weights_dir.glob("TLStab_*.pt"))):
            return candidate
    raise FileNotFoundError(
        f"Incomplete TLStab installation at {root}: expected "
        "TLStab/models/weights/TLStab_*.pt and "
        "TLStab/misc/updated_pseudosequences.csv. "
        "Run `mhctools fetch tlstab --accept-license` or set TLSTAB_HOME."
    )


def resolve_tlstab_home(
        tlstab_home: str | Path | None = None,
        data_dir: str | Path | None = None) -> tuple[Path, Path, ModelIdentity]:
    """Resolve ``(tlstab_home, tlstab_dir, identity)`` for TLStab.

    Uses :func:`~mhctools.resolve_artifact_path` so constructor overrides,
    ``TLSTAB_HOME``, conventional checkouts, and managed snapshots follow the
    exact same discovery rules as ``mhctools ls``, while also accepting a
    direct ``TLStab/`` subdirectory override.
    """
    override = tlstab_home or os.getenv(TLSTAB_HOME_ENV)
    if override is not None:
        expanded = Path(override).expanduser()
        # Accept either the repo root (containing TLStab/...) or TLStab/ directly.
        if (expanded.is_dir()
                and (expanded / "models" / "weights").is_dir()
                and (expanded / "misc" / "updated_pseudosequences.csv").is_file()
                and all(
                    (expanded / "models" / "weights" / f"TLStab_{fold}.pt").is_file()
                    for fold in TLSTAB_ALL_FOLDS
                )):
            resolved = expanded.resolve()
            return resolved, resolved, ModelIdentity(
                software_version=TLSTAB_REVISION,
                model_name="tlstab",
            )
    root = resolve_artifact_path("tlstab", tlstab_home, data_dir=data_dir)
    tlstab_dir = _validate_tlstab_dir(root)
    status = artifact_status("tlstab", data_dir=data_dir) if tlstab_home is None else None
    if status is not None and status.status == "ready" and Path(status.path).resolve() == root.resolve():
        identity = ModelIdentity(
            software_version=status.software_version or TLSTAB_REVISION,
            model_name="tlstab",
            weights_version=status.weights_version or status.version or TLSTAB_REVISION,
            weights_sha256=status.weights_sha256,
        )
    else:
        identity = ModelIdentity(
            software_version=TLSTAB_REVISION,
            model_name="tlstab",
        )
    return root, tlstab_dir, identity


def _allele_lookup_keys(allele: str) -> tuple[str, ...]:
    """Generate ordered lookup keys matching TLStab's pseudosequence CSV spellings."""
    keys: list[str] = []
    cleaned = allele.strip()
    if cleaned:
        keys.append(cleaned)
    try:
        parsed = parse_allele(cleaned)
    except Exception:
        parsed = None
    if parsed is not None:
        canonical = parsed.to_string()
        if canonical not in keys:
            keys.append(canonical)
        # Compact two-field spelling without colon (e.g. HLA-A*0101)
        no_colon = canonical.replace(":", "")
        if no_colon not in keys:
            keys.append(no_colon)
        # NetMHCpan spelling (e.g. HLA-A01:01, H-2-Kb)
        try:
            nm = netmhc_allele_name(parsed)
        except Exception:
            nm = None
        if nm:
            for variant in (nm, nm.replace(":", "")):
                if variant not in keys:
                    keys.append(variant)
        # Mouse H2-Kb <-> H-2-Kb normalization
        if canonical.startswith("H2-"):
            h2_short = "H-2-" + canonical[3:].replace("*", "")
            h2_alt = "H2-" + canonical[3:].replace("*", "")
            for variant in (h2_short, h2_alt):
                if variant not in keys:
                    keys.append(variant)
    return tuple(keys)


def load_tlstab_pseudosequences(csv_path: str | Path) -> dict[str, str]:
    """Load and cache TLStab's 34-aa MHC class I pseudosequence CSV table."""
    resolved = os.path.realpath(os.path.expanduser(str(csv_path)))
    st = os.stat(resolved)
    cache_key = (resolved, st.st_mtime_ns, st.st_size)
    with _CACHE_LOCK:
        cached = _PSEUDOSEQ_TABLE_CACHE.get(cache_key)
    if cached is not None:
        return cached

    table: dict[str, str] = {}
    with open(resolved, encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle)
        if not reader.fieldnames or "allele" not in reader.fieldnames or "pseudosequence" not in reader.fieldnames:
            raise ValueError(
                f"TLStab pseudosequence CSV {resolved} must contain 'allele' and 'pseudosequence' columns"
            )
        for row in reader:
            raw_allele = (row.get("allele") or "").strip()
            pseq = (row.get("pseudosequence") or "").strip().upper()
            if not raw_allele or len(pseq) != TLSTAB_PSEUDOSEQ_LENGTH:
                continue
            if not set(pseq).issubset(_PSEUDOSEQ_ALLOWED_CHARS):
                continue
            table.setdefault(raw_allele, pseq)
            no_colon = raw_allele.replace(":", "")
            table.setdefault(no_colon, pseq)
            try:
                parsed = parse_allele(raw_allele)
            except Exception:
                continue
            if not parsed.is_class2:
                table.setdefault(parsed.to_string(), pseq)

    if not table:
        raise ValueError(f"TLStab pseudosequence CSV is empty: {resolved}")
    with _CACHE_LOCK:
        return _PSEUDOSEQ_TABLE_CACHE.setdefault(cache_key, table)


def _validate_pseudosequence(allele: str, pseq: str) -> str:
    cleaned = pseq.strip().upper()
    if len(cleaned) != TLSTAB_PSEUDOSEQ_LENGTH:
        raise ValueError(
            f"TLStab requires a {TLSTAB_PSEUDOSEQ_LENGTH}-aa pseudosequence for "
            f"{allele!r}, got length {len(cleaned)}"
        )
    bad = set(cleaned) - _PSEUDOSEQ_ALLOWED_CHARS
    if bad:
        raise ValueError(
            f"TLStab pseudosequence for {allele!r} contains invalid character(s): "
            f"{''.join(sorted(bad))}"
        )
    return cleaned


def resolve_tlstab_pseudosequence(
        allele: str,
        *,
        table: Mapping[str, str] | None = None,
        overrides: Mapping[str, str] | None = None) -> tuple[str, str]:
    """Return ``(canonical_allele, pseudosequence_34aa)`` for one class I allele.

    Resolution order: explicit *overrides*, TLStab's bundled
    ``updated_pseudosequences.csv`` *table*, then an installed ``mhcseqs``
    NetMHCpan 34-aa pseudosequence lookup.
    """
    canonical = normalize_tlstab_allele(allele)
    lookup_keys = _allele_lookup_keys(allele)
    if canonical not in lookup_keys:
        lookup_keys = (canonical, *lookup_keys)

    if overrides:
        for key in lookup_keys:
            if key in overrides:
                return canonical, _validate_pseudosequence(canonical, overrides[key])

    if table:
        for key in lookup_keys:
            if key in table:
                return canonical, _validate_pseudosequence(canonical, table[key])

    resolved = resolve_netmhcpan_allele(canonical)
    if resolved is not None and len(resolved.pseudosequence) == TLSTAB_PSEUDOSEQ_LENGTH:
        return canonical, _validate_pseudosequence(canonical, resolved.pseudosequence)

    raise UnsupportedAllele(
        f"Allele {allele!r} ({canonical}) has no 34-aa pseudosequence in TLStab's "
        "catalog or mhcseqs. Pass pseudosequences={allele: <34-aa>} to supply one."
    )


def encode_tlstab_pairs(
        peptides: list[str],
        pseudosequences: list[str]) -> np.ndarray:
    """Vectorized BLOSUM62 feature encoding matching upstream ``TLStab/dataloader.py``.

    Parameters
    ----------
    peptides : list of str
        Uppercase standard-amino-acid peptides of length 8–15.
    pseudosequences : list of str
        Aligned 34-residue MHC class I pseudosequences.

    Returns
    -------
    ndarray of float32, shape ``(N, 1659)``
        Concatenated 45-residue aligned peptide + 34-residue MHC pseudosequence
        encodings (79 positions × 21 scaled BLOSUM62 features).
    """
    n = len(peptides)
    if n != len(pseudosequences):
        raise ValueError(
            f"peptides length ({n}) must match pseudosequences ({len(pseudosequences)})"
        )
    if n == 0:
        return np.empty((0, TLSTAB_NUM_FEATURES), dtype=np.float32)

    pep_width = TLSTAB_ALIGNED_PEPTIDE_LENGTH * TLSTAB_FEATURE_WIDTH
    out = np.empty((n, TLSTAB_NUM_FEATURES), dtype=np.float32)

    by_len: dict[int, list[int]] = {}
    for idx, pep in enumerate(peptides):
        by_len.setdefault(len(pep), []).append(idx)

    for length, indices in by_len.items():
        if not (TLSTAB_MIN_PEPTIDE_LENGTH <= length <= TLSTAB_MAX_PEPTIDE_LENGTH):
            raise ValueError(
                f"TLStab supports peptide lengths "
                f"{TLSTAB_MIN_PEPTIDE_LENGTH}–{TLSTAB_MAX_PEPTIDE_LENGTH}, got {length}"
            )
        m = len(indices)
        raw = np.frombuffer(
            "".join(peptides[i] for i in indices).encode("ascii"),
            dtype=np.uint8,
        ).reshape(m, length)
        pep_codes = _TLSTAB_ASCII_LUT[raw]
        if bool(np.any((pep_codes < 0) | (pep_codes >= _PAD_CODE))):
            raise ValueError("TLStab peptides must contain only standard amino acids")

        aligned = np.full((m, TLSTAB_ALIGNED_PEPTIDE_LENGTH), _PAD_CODE, dtype=np.int64)
        x_len = TLSTAB_MAX_PEPTIDE_LENGTH - length
        if x_len == 0:
            aligned[:, 0:15] = pep_codes
            aligned[:, 15:30] = pep_codes
            aligned[:, 30:45] = pep_codes
        else:
            pad1 = x_len + (x_len // 2)
            pad2 = x_len + ((x_len + 1) // 2)
            s2 = length + pad1
            s3 = s2 + length + pad2
            aligned[:, 0:length] = pep_codes
            aligned[:, s2:s2 + length] = pep_codes
            aligned[:, s3:s3 + length] = pep_codes

        out[indices, :pep_width] = _BLOSUM62_SCALED_LUT[aligned].reshape(m, pep_width)

    unique_pseqs = list(dict.fromkeys(pseudosequences))
    u = len(unique_pseqs)
    raw_p = np.frombuffer(
        "".join(unique_pseqs).encode("ascii"),
        dtype=np.uint8,
    ).reshape(u, TLSTAB_PSEUDOSEQ_LENGTH)
    pseq_codes = _TLSTAB_ASCII_LUT[raw_p]
    if bool(np.any(pseq_codes < 0)):
        raise ValueError("TLStab pseudosequences contain invalid character(s)")
    pseq_width = TLSTAB_PSEUDOSEQ_LENGTH * TLSTAB_FEATURE_WIDTH
    unique_mhc_feats = _BLOSUM62_SCALED_LUT[pseq_codes].reshape(u, pseq_width)
    pseq_to_idx = {pseq: i for i, pseq in enumerate(unique_pseqs)}
    row_pseq_idx = np.fromiter(
        (pseq_to_idx[pseq] for pseq in pseudosequences),
        dtype=np.intp,
        count=n,
    )
    out[:, pep_width:] = unique_mhc_feats[row_pseq_idx]
    return out


def _create_tlstab_fold(torch):
    """Instantiate one TLStab ``Pretrained_BAEL`` MLP (1659 -> 1024 -> 512 -> 2)."""
    nn = torch.nn
    F = torch.nn.functional

    class _TLStabMLP(nn.Module):
        def __init__(self):
            super().__init__()
            self.fc1 = nn.Linear(TLSTAB_NUM_FEATURES, TLSTAB_LATENT_DIM * 2)
            self.fc2 = nn.Linear(TLSTAB_LATENT_DIM * 2, TLSTAB_LATENT_DIM)
            self.fc3 = nn.Linear(TLSTAB_LATENT_DIM, 2)

        def forward(self, x):
            x = F.relu(self.fc1(x))
            x = F.relu(self.fc2(x))
            return self.fc3(x)

    return _TLStabMLP()


def _load_tlstab_folds(
        weights_dir: Path,
        folds: tuple[int, ...],
        device_str: str) -> tuple[Any, ...]:
    torch = importlib.import_module("torch")
    cache_key = (os.path.realpath(str(weights_dir)), folds, device_str)
    with _CACHE_LOCK:
        cached = _FOLD_MODEL_CACHE.get(cache_key)
    if cached is not None:
        return cached

    device = torch.device(device_str)
    loaded = []
    for fold in folds:
        ckpt_path = weights_dir / f"TLStab_{fold}.pt"
        if not ckpt_path.is_file():
            raise FileNotFoundError(
                f"Missing TLStab fold checkpoint: {ckpt_path}. "
                "Run `mhctools fetch tlstab --accept-license`."
            )
        model = _create_tlstab_fold(torch)
        try:
            state = torch.load(str(ckpt_path), map_location="cpu", weights_only=True)
        except TypeError:
            state = torch.load(str(ckpt_path), map_location="cpu")
        model.load_state_dict(state)
        model.to(device)
        model.eval()
        loaded.append(model)

    result = tuple(loaded)
    with _CACHE_LOCK:
        return _FOLD_MODEL_CACHE.setdefault(cache_key, result)


def _normalize_folds(folds: Iterable[int] | None) -> tuple[int, ...]:
    if folds is None:
        return TLSTAB_ALL_FOLDS
    seen: list[int] = []
    for fold in folds:
        if isinstance(fold, bool) or not isinstance(fold, int):
            raise TypeError(f"Fold indices must be int, got {type(fold).__name__}")
        if not (1 <= fold <= TLSTAB_NUM_FOLDS):
            raise ValueError(
                f"TLStab fold index must be in 1..{TLSTAB_NUM_FOLDS}, got {fold}"
            )
        if fold not in seen:
            seen.append(fold)
    if not seen:
        raise ValueError("TLStab requires at least one fold index")
    return tuple(seen)


def _raw_outputs_to_hours(raw_outputs: np.ndarray) -> np.ndarray:
    """Convert raw fold outputs to half-life hours matching upstream ``TLStab.py``."""
    vals = np.asarray(raw_outputs, dtype=np.float64)
    hours = np.zeros_like(vals, dtype=np.float64)
    clipped = vals >= 1.0
    pos = (vals > 0.0) & (~clipped)
    hours[clipped] = TLSTAB_MAX_HALF_LIFE_HOURS
    hours[pos] = -1.0 / np.log2(vals[pos])
    return hours


class TLStab(NewModelPredictorMixin):
    """TLStab 10-fold transfer-learned pMHC class I stability predictor.

    Emits ``Kind.pMHC_stability`` predictions with half-life in hours on both
    ``Prediction.score`` and ``Prediction.value`` (higher = more stable
    pMHC-I complex), matching :class:`~mhctools.SPEARMINT` and
    :class:`~mhctools.NetMHCstabpan`.

    Parameters
    ----------
    alleles : str or iterable of str
        MHC class I alleles (human HLA-A/B/C, mouse H-2, Mamu, BoLA, SLA,
        Patr, or any class I allele resolved by ``mhcseqs`` or
        ``pseudosequences``).
    device : str, default "auto"
        Execution device (``"auto"``, ``"cuda"``, ``"cuda:<idx>"``,
        ``"mps"``, or ``"cpu"``).
    batch_size : int or "auto", default "auto"
        Inference batch size (8192 on CUDA, 4096 on MPS, 2048 on CPU).
    num_workers : int or "auto", default "auto"
        Number of GPUs to shard large batches across when ``device="auto"``.
    precision : str, optional
        Inference precision (``"fp32"``, ``"bf16"``, ``"fp16"``, or ``"auto"``;
        defaults to ``$MHCTOOLS_PRECISION`` or ``"fp32"``).
    folds : iterable of int, optional
        Subset of fold checkpoints in ``1..10`` to average (default all 10).
    tlstab_home : path-like, optional
        Path to a local ``KavrakiLab/TL-MHC`` checkout or ``TLStab`` folder.
        Overrides ``TLSTAB_HOME`` and the managed ``mhctools fetch tlstab``
        snapshot.
    pseudosequences : mapping of str to str, optional
        Optional ``{allele: 34-aa pseudosequence}`` overrides.
    pseudosequence_path : path-like, optional
        Optional override CSV path with ``allele,pseudosequence`` columns.
    data_dir : path-like, optional
        Override the ``mhctools`` artifact cache directory.
    rank_calibrator : RankCalibrator, mapping, path, bool, or None, optional
        Optional per-allele :class:`~mhctools.RankCalibrator` populating
        ``Prediction.percentile_rank``.
    """

    mhc_class = "I"
    mhc_dependence = "single_allele"
    uses_flanking_sequences = False
    default_peptide_lengths: tuple[int, ...] = (8, 9, 10, 11, 12)

    @classmethod
    def capabilities(cls) -> PredictorCapabilities:
        """Return TLStab's hardware backend preferences and batch-size defaults."""
        return PredictorCapabilities(
            supported_backends=("cuda", "mps", "cpu"),
            supports_multi_gpu=True,
            min_vram_bytes=1 * GIB,
            host_ram_per_worker_bytes=1 * GIB,
            default_batch_size_by_backend=(("cuda", 8192), ("mps", 4096), ("cpu", 2048)),
            multi_gpu_min_workload=10_000,
        )

    @classmethod
    def class_kind_support(cls):
        return {
            Kind.pMHC_stability: {
                "mhc_dependence": "single_allele",
                "mhc_class": "I",
            }
        }

    @classmethod
    def fetch(cls, accept_license=False, version=None, data_dir=None):
        """Fetch the pinned TLStab snapshot (requires ``accept_license=True``)."""
        return fetch_artifact(
            "tlstab",
            version=version,
            data_dir=data_dir,
            accept_license=accept_license,
        )

    def __init__(
            self,
            alleles,
            *,
            device="auto",
            batch_size="auto",
            num_workers="auto",
            precision=None,
            folds=None,
            tlstab_home=None,
            pseudosequences=None,
            pseudosequence_path=None,
            data_dir=None,
            rank_calibrator=None):
        alleles = split_allele_inputs(alleles)
        if not alleles:
            raise ValueError("TLStab requires at least one class I allele")
        self.folds = _normalize_folds(folds)
        plan = plan_execution(
            self.capabilities(),
            device=device,
            num_workers=num_workers,
            batch_size=batch_size,
            predictor_name=type(self).__name__,
        )
        assert plan.batch_size is not None

        self._requested_device = device
        self._requested_num_workers = num_workers
        self.execution_plan = plan
        self.device = plan.device
        self.num_workers = plan.num_workers
        self.batch_size: int = plan.batch_size
        self.precision = resolve_precision(precision)
        self.data_dir = data_dir
        self.tlstab_home, self.tlstab_dir, self._identity = resolve_tlstab_home(
            tlstab_home=tlstab_home, data_dir=data_dir
        )
        self.weights_dir = self.tlstab_dir / "models" / "weights"
        self.predictor_version = self._identity.software_version or TLSTAB_REVISION

        csv_path = (
            Path(pseudosequence_path).expanduser().resolve()
            if pseudosequence_path is not None
            else self.tlstab_dir / "misc" / "updated_pseudosequences.csv"
        )
        self._pseudoseq_table = load_tlstab_pseudosequences(csv_path)
        self._pseudoseq_overrides: dict[str, str] = {}
        if pseudosequences is not None:
            for raw_k, raw_v in pseudosequences.items():
                self._pseudoseq_overrides[str(raw_k).strip()] = str(raw_v).strip().upper()
                with suppress(UnsupportedAllele):
                    self._pseudoseq_overrides[normalize_tlstab_allele(str(raw_k))] = (
                        str(raw_v).strip().upper()
                    )

        self.rank_calibrator: RankCalibrator | None = (
            None
            if rank_calibrator in (None, False)
            else resolve_rank_calibrator("tlstab", rank_calibrator)
        )

        deduped: dict[str, str] = {}
        for allele in alleles:
            canonical, pseq = resolve_tlstab_pseudosequence(
                allele,
                table=self._pseudoseq_table,
                overrides=self._pseudoseq_overrides,
            )
            deduped.setdefault(canonical, pseq)
        self.alleles = list(deduped)
        self._allele_pseudoseqs = deduped
        self.last_qc: pd.DataFrame | None = None

    def __str__(self):
        return (
            f"{type(self).__name__}(alleles={self.alleles}, "
            f"folds={len(self.folds)}, device={self.device!r})"
        )

    def _default_pred_kind(self):
        return Kind.pMHC_stability

    def kind_support(self):
        return self.class_kind_support()

    def _check_peptides(self, peptides: list[str]) -> None:
        for idx, peptide in enumerate(peptides):
            if not (TLSTAB_MIN_PEPTIDE_LENGTH
                    <= len(peptide) <= TLSTAB_MAX_PEPTIDE_LENGTH):
                raise ValueError(
                    f"TLStab supports peptide lengths "
                    f"{TLSTAB_MIN_PEPTIDE_LENGTH}–{TLSTAB_MAX_PEPTIDE_LENGTH}, "
                    f"got {len(peptide)}-mer {peptide!r}"
                )
            bad = set(peptide) - _STANDARD_AMINO_ACIDS
            if bad:
                raise UnsupportedResidueError(
                    f"TLStab peptide {peptide!r} has invalid amino acid(s): "
                    f"{''.join(sorted(bad))}",
                    peptides=(peptide,),
                    residues=bad,
                    input_indices=(idx,),
                    field="peptide",
                    predictor_name=type(self).__name__,
                )

    def _predict_raw_on_device(
            self,
            unique_pairs: list[tuple[str, str]],
            device_str: str) -> list[tuple[float, float]]:
        if not unique_pairs:
            return []
        torch = importlib.import_module("torch")
        peps = [p for p, _ in unique_pairs]
        pseqs = [ps for _, ps in unique_pairs]
        feats = encode_tlstab_pairs(peps, pseqs)
        models = _load_tlstab_folds(self.weights_dir, self.folds, device_str)
        target_device = torch.device(device_str)
        precision = getattr(self, "precision", "fp32")

        n = len(unique_pairs)
        n_folds = len(models)
        fold_hours = np.empty((n_folds, n), dtype=np.float64)

        with torch.inference_mode(), inference_autocast(torch, target_device, precision):
            for start in range(0, n, self.batch_size):
                stop = min(start + self.batch_size, n)
                x = move_tensor_to_device(
                    torch.from_numpy(feats[start:stop]), target_device
                )
                for fold_idx, model in enumerate(models):
                    raw_col0 = model(x)[:, 0].float().detach().cpu().numpy()
                    fold_hours[fold_idx, start:stop] = _raw_outputs_to_hours(raw_col0)

        mean_hours = np.maximum(0.0, fold_hours.mean(axis=0))
        std_hours = fold_hours.std(axis=0)
        return [
            (float(m), float(s))
            for m, s in zip(mean_hours.tolist(), std_hours.tolist(), strict=True)
        ]

    def _predict_raw(
            self,
            unique_pairs: list[tuple[str, str]]) -> list[tuple[float, float]]:
        if not unique_pairs:
            return []
        req_dev = getattr(self, "_requested_device", None)
        if req_dev is not None:
            run_plan = plan_execution(
                self.capabilities(),
                device=req_dev,
                num_workers=getattr(self, "_requested_num_workers", "auto"),
                batch_size=self.batch_size,
                workload_size=len(unique_pairs),
                predictor_name=type(self).__name__,
                log_plan=False,
            )
            self.execution_plan = run_plan
            devices = run_plan.devices
        else:
            devices = (self.device,)
        return shard_across_devices(
            unique_pairs,
            devices,
            lambda dev, shard: self._predict_raw_on_device(shard, dev),
        )

    def _score_pairs_detailed(
            self,
            peptide_list: list[str],
            allele_list: list[str]) -> tuple[pd.DataFrame, list[PeptideResult]]:
        if not peptide_list:
            empty = pd.DataFrame(columns=[
                "peptide", "allele", "half_life_hours", "fold_std",
                "n_folds", "percentile_rank",
            ])
            self.last_qc = empty
            return empty, []

        self._check_peptides(peptide_list)
        allele_cache: dict[str, tuple[str, str]] = {}
        canonical_alleles: list[str] = []
        pseudoseqs: list[str] = []
        for allele in allele_list:
            cached = allele_cache.get(allele)
            if cached is None:
                if allele in self._allele_pseudoseqs:
                    cached = (allele, self._allele_pseudoseqs[allele])
                else:
                    cached = resolve_tlstab_pseudosequence(
                        allele,
                        table=self._pseudoseq_table,
                        overrides=self._pseudoseq_overrides,
                    )
                allele_cache[allele] = cached
            canonical_alleles.append(cached[0])
            pseudoseqs.append(cached[1])

        batch_keys = list(zip(peptide_list, pseudoseqs, strict=True))
        raw_scores = deduplicate_batch(batch_keys, self._predict_raw)

        identity_fields = self._identity.identity_fields()
        ctx = MeasurementContext(
            estimate_type="ml_predicted",
            score_semantics="half_life_hours",
            unit="hours",
            transform="linear",
        )
        calibrator = self.rank_calibrator
        n_folds = len(self.folds)
        table_rows = []
        results: list[PeptideResult] = []
        for pep, allele, (hours, fold_std) in zip(
                peptide_list, canonical_alleles, raw_scores, strict=True):
            if not math.isfinite(hours):
                raise ValueError(
                    f"TLStab returned non-finite half-life {hours!r} for {pep}/{allele}"
                )
            rank = (
                calibrator.percentile_rank(hours, allele, mhc_class="I")
                if calibrator is not None
                else None
            )
            table_rows.append({
                "peptide": pep,
                "allele": allele,
                "half_life_hours": hours,
                "fold_std": fold_std,
                "n_folds": n_folds,
                "percentile_rank": rank,
            })
            results.append(PeptideResult(preds=(Prediction(
                kind=Kind.pMHC_stability,
                score=hours,
                value=hours,
                percentile_rank=rank,
                peptide=pep,
                allele=allele,
                predictor_name="tlstab",
                predictor_version=self.predictor_version,
                measurement_context=ctx,
                **identity_fields,
            ),)))

        table = pd.DataFrame(table_rows)
        self.last_qc = table
        return table, results

    def predict_pairs(self, peptides, alleles=None):
        """Predict explicit peptide/allele pairs, preserving order and duplicates."""
        peptide_list, allele_list = normalize_pair_inputs(peptides, alleles)
        _, results = self._score_pairs_detailed(peptide_list, allele_list)
        return results

    def predict_pairs_dataframe(self, peptides, alleles=None, sample_name=""):
        """Flatten :meth:`predict_pairs` to a canonical DataFrame."""
        if not isinstance(sample_name, str):
            raise TypeError(
                f"sample_name must be str, got {type(sample_name).__name__}"
            )
        return peptide_results_dataframe(
            self.predict_pairs(peptides, alleles),
            sample_name,
        )

    def predict_detailed(self, peptides):
        """Predict every peptide across configured alleles, returning hours and fold std."""
        peptide_list = self._normalize_peptides(peptides)
        if not peptide_list:
            table, _ = self._score_pairs_detailed([], [])
            return TLStabResult(table=table, predictions=[])
        expanded_peps = [pep for pep in peptide_list for _ in self.alleles]
        expanded_alleles = [allele for _ in peptide_list for allele in self.alleles]
        table, flat_results = self._score_pairs_detailed(expanded_peps, expanded_alleles)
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
        return TLStabResult(table=table, predictions=grouped)

    def predict(self, peptides):
        """Predict stability half-life (hours) for each peptide across configured alleles."""
        return self.predict_detailed(peptides).predictions

    def predict_proteins(self, sequence_dict, peptide_lengths=None):
        """Scan protein sequences and score all windows across configured alleles."""
        return scan_protein_windows(
            self, sequence_dict, peptide_lengths=peptide_lengths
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
