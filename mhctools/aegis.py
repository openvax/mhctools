# Copyright (c) 2026 Mount Sinai School of Medicine
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0

"""Pure-PyTorch wrapper for AEGIS (Novartis, Bioinformatics 2023).

AEGIS (Hartout et al., *Bioinformatics* 2023;
https://github.com/Novartis/AEGIS) is a Transformer encoder predicting MHC
class II eluted-ligand antigen presentation across human HLA-DR/DP/DQ and
non-obese diabetic (NOD) mouse ``H2-IAg7``.

Upstream code is BSD-3-Clause and pretrained checkpoints are published on Zenodo
record 8210867 under CC-BY-4.0. This wrapper implements the exact 4-layer
PyTorch ``TransformerEncoder`` forward pass directly in PyTorch without
requiring PyTorch Lightning or Hydra at inference, loading the pinned Zenodo
checkpoints with ``torch.load(..., weights_only=True)`` on CPU, Apple Silicon
MPS, or CUDA.
"""

from __future__ import annotations

from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass
import errno
import json
import math
import os
from pathlib import Path
import shutil
import tarfile
import tempfile
import threading
from typing import Any

import numpy as np
import pandas as pd

from ._validation import (
    deduplicate_batch,
    normalize_pair_inputs,
    split_allele_inputs,
)
from .allele_formats import netmhciipan_allele_name
from .allele_normalization import parse_allele
from .artifacts import artifact_status, data_path, managed_path
from .hardware import (
    GIB,
    PredictorCapabilities,
    inference_autocast,
    move_tensor_to_device,
    plan_execution,
    resolve_precision,
    shard_across_devices,
)
from .memory import register_model_cache, track_loaded_instance
from .mhcseqs_alleles import load_mhcseqs_catalog, pseudoseq_spec_name
from .model_bundles import BUNDLES
from .optional_backend import ModelIdentity, sha256_file
from .pred import (
    Kind,
    MeasurementContext,
    PeptideResult,
    Prediction,
    peptide_results_dataframe,
)
from .rank_calibration import RankCalibrator
from .unsupported_allele import UnsupportedAllele
from .unsupported_residue import UnsupportedResidueError
from .wrapper_base import NewModelPredictorMixin, scan_protein_windows


AEGIS_CODE_REVISION = "e8e8b7e830f247e2977f7296d04fa2b19ec5420b"
AEGIS_WEIGHTS_VERSION = "zenodo-8210867"
AEGIS_HOME_ENV = "AEGIS_HOME"
AEGIS_MIN_PEPTIDE_LENGTH = 9
AEGIS_MAX_PEPTIDE_LENGTH = 33
AEGIS_PSEUDOSEQ_LENGTH = 34
AEGIS_SEQ_LEN = 1 + AEGIS_MAX_PEPTIDE_LENGTH + AEGIS_PSEUDOSEQ_LENGTH + 1  # 69
AEGIS_VALID_VARIANTS = ("iedb_nod", "iedb", "nod")
AEGIS_VALID_SEEDS = (0, 1, 2, 3)

_STANDARD_AMINO_ACIDS = frozenset("ACDEFGHIKLMNPQRSTVWY")

# Exact character-to-token index mapping from Novartis/AEGIS constants.py.
AEGIS_AA_TO_INT: dict[str, int] = {
    "X": 0,
    "M": 1,
    "R": 2,
    "H": 3,
    "K": 4,
    "D": 5,
    "E": 6,
    "S": 7,
    "T": 8,
    "N": 9,
    "Q": 10,
    "C": 11,
    "U": 12,
    "G": 13,
    "P": 14,
    "A": 15,
    "V": 16,
    "I": 17,
    "F": 18,
    "Y": 19,
    "W": 20,
    "L": 21,
}
_START_TOKEN = 22
_STOP_TOKEN = 23
_PAD_TOKEN = 0
_NUM_TOKENS = 24
_AEGIS_ASCII_LUT = np.full(256, _PAD_TOKEN, dtype=np.uint8)
for _aa, _tok in AEGIS_AA_TO_INT.items():
    _AEGIS_ASCII_LUT[ord(_aa)] = _tok
    _AEGIS_ASCII_LUT[ord(_aa.lower())] = _tok
_AEGIS_ASCII_LUT.setflags(write=False)
_EMBEDDING_SIZE = 128
_NUM_HEADS = 4
_ENC_FF_HIDDEN = 64
_FF_HIDDEN = 32
_NUM_LAYERS = 4

# Canonical 34-residue NetMHCIIpan pocket pseudosequences (Karosiene et al.
# 2013 alpha/beta contact coordinates) for AEGIS's benchmark human HLA-DR/DP/DQ
# alleles and major mouse H-2 class II alleles, used as a zero-dependency
# fallback when mhcseqs is not installed.
CANONICAL_MHCII_PSEUDOSEQUENCES: dict[str, str] = {
    "DRB1_0101": "QEFFIASGAAVDAIMWLFLECYDLQRATYHVGFT",
    "DRB1_0301": "QEFFIASGAAVDAIMESSYDYFDLQKRNYHVVFT",
    "DRB1_0401": "QEFFIASGAAVDAIMEVHFDYYDLQKATYHVGFT",
    "DRB1_0404": "QEFFIASGAAVDAIMEVHFDYYDLQRATYHVVFT",
    "DRB1_0405": "QEFFIASGAAVDAIMEVHFDYYSLQRATYHVGFT",
    "DRB1_0701": "QEFFIASGAAVDAIMWGYFELYVIDRQTVHVGFT",
    "DRB1_0802": "QEFFIASGAAVDAIMESGFDYYDFDRLTYHVGFT",
    "DRB1_0901": "QEFFIASGAAVDAIMKDFYHGYVFRRETVHVGFT",
    "DRB1_1101": "QEFFIASGAAVDAIMESSFDYFDFDRATYHVGFT",
    "DRB1_1201": "QEFFIASGAAVDAIMESGLEHFVIDRATYHAVFT",
    "DRB1_1301": "QEFFIASGAAVDAIMESSFDYFDIDEATYHVVFT",
    "DRB1_1302": "QEFFIASGAAVDAIMESSFDYFDIDEATYHVGFT",
    "DRB1_1501": "QEFFIASGAAVDAIMWPRFDYFDIQAATYHVVFT",
    "DRB1_1601": "QEFFIASGAAVDAIMWPRFDYYDFDRATYHVGFT",
    "DRB3_0101": "QEFFIASGAAVDAIMERSYDYYVLQKRNYHVGFT",
    "DRB3_0202": "QEFFIASGAAVDAIMELSFEHYDLQKQNYHVGFT",
    "DRB4_0101": "QEFFIASGAAVDAIMEACNIYYDLRRETYYVVFT",
    "DRB5_0101": "QEFFIASGAAVDAIMQDYFHDYDFDRATYHVGFT",
    "HLA-DQA10501-DQB10201": "YNYHQRXFATVLHSLYFGLSSFAIRKARVHLETT",
    "HLA-DQA10501-DQB10301": "YNYHQRXFATVLHSLYFAYTYYDVRTETVHLETT",
    "HLA-DQA10301-DQB10302": "YNYHERRFATVLHIVYFGLTYYAVRTETVHLETT",
    "HLA-DQA10401-DQB10402": "YNYHQRXFATVTHILFFGGTYYDIEDSTVHLETT",
    "HLA-DQA10101-DQB10501": "CNYHEGGGARVAHIMYFGGTHYVVGASRVHVAGI",
    "HLA-DQA10102-DQB10602": "CNYHQGGGARVAHIMFFGLTYYDVGTETVHVAGI",
    "HLA-DQA10201-DQB10202": "YNFHERXFATVLHILYFGLSSFAIRKARVHLETT",
    "HLA-DQA10201-DQB10303": "YNFHERXFATVLHILYFGLTYYDVRTETVHLETT",
    "HLA-DPA10103-DPB10201": "YAFFMFSGGAILNTLFGQFEYFDIEEVRMHLGMT",
    "HLA-DPA10103-DPB10401": "YAFFMFSGGAILNTLFGQFEYFAIEKVRMHLGMT",
    "HLA-DPA10103-DPB10402": "YAFFMFSGGAILNTLFGQFEYFDIEKVRMHLGMT",
    "HLA-DPA10103-DPB10601": "YAFFMFSGGAILNTLYLQFEYFDLEEVRMHLDVT",
    "HLA-DPA10201-DPB10101": "YAFFQFSGGAILNTLYGQFEYFAIEKVRVHLDVT",
    "HLA-DPA10201-DPB10501": "YAFFQFSGGAILNTLFGQFEYFEIEKVRMHLDVT",
    "HLA-DPA10201-DPB11401": "YAFFQFSGGAILNTLHLQFEYFDLEKVRVHLDVT",
    "HLA-DPA10301-DPB10402": "YMFFMFSGGAISNTLFGQFEYFDIEKVRMHLGMT",
    "H-2-IAg7": "YTYHLILGGQAEHILHFGLTYYSYRTETAHETPT",
    "H-2-IAb": "YSYFLASGGQVVHVLYFGYTYHDIRTETVHGPHT",
    "H-2-IAd": "YTYHLILGGQAEHILVFGLTYYDIRTETAHGPST",
    "H-2-IEk": "QEFFIASGAAVDAVMECSLVYFDFQKETVHIFFL",
    "H-2-IEd": "QEFFIASGAAVDAVMEVSFEFYDIDASTYHISFL",
}

_CACHE_LOCK = threading.Lock()
_MODEL_CACHE: dict[tuple[tuple[str, ...], str], list[Any]] = {}
_PSEUDOSEQ_FILE_CACHE: dict[tuple[str, int, int], dict[str, str]] = {}


def _clear_model_cache() -> int:
    with _CACHE_LOCK:
        count = len(_MODEL_CACHE)
        _MODEL_CACHE.clear()
        return count


def _reset_instance_models(instance: Any) -> None:
    instance._models = None


register_model_cache("aegis", _clear_model_cache)


def normalize_aegis_allele(allele: str) -> tuple[str, str]:
    """Return ``(canonical_allele, netmhciipan_key)`` for an MHC class II allele."""
    parsed = parse_allele(allele)
    if not parsed.is_class2:
        raise UnsupportedAllele(
            f"AEGIS requires MHC class II alleles, got {allele!r}"
        )
    return parsed.to_string(), netmhciipan_allele_name(parsed)


def _validate_pseudosequence(pseq: str, allele: str) -> str:
    cleaned = str(pseq).strip().upper()
    if len(cleaned) != AEGIS_PSEUDOSEQ_LENGTH:
        raise ValueError(
            f"AEGIS pseudosequence for {allele!r} must have length "
            f"{AEGIS_PSEUDOSEQ_LENGTH}, got {len(cleaned)}"
        )
    bad = set(cleaned) - set(AEGIS_AA_TO_INT)
    if bad:
        raise ValueError(
            f"AEGIS pseudosequence for {allele!r} contains unsupported "
            f"character(s): {''.join(sorted(bad))}"
        )
    return cleaned


def _load_pseudosequence_file(path: Path) -> dict[str, str]:
    resolved = path.expanduser().resolve()
    if not resolved.is_file():
        raise FileNotFoundError(f"AEGIS pseudosequence table not found: {resolved}")
    st = os.stat(resolved)
    cache_key = (str(resolved), st.st_mtime_ns, st.st_size)
    with _CACHE_LOCK:
        cached = _PSEUDOSEQ_FILE_CACHE.get(cache_key)
    if cached is not None:
        return cached
    table: dict[str, str] = {}
    with resolved.open(encoding="utf-8") as handle:
        for line in handle:
            parts = line.strip().split()
            if len(parts) >= 2 and len(parts[1]) == AEGIS_PSEUDOSEQ_LENGTH:
                table[parts[0]] = parts[1].upper()
    if not table:
        raise ValueError(f"AEGIS pseudosequence table is empty: {resolved}")
    with _CACHE_LOCK:
        _PSEUDOSEQ_FILE_CACHE[cache_key] = table
    return table


def _mhcseqs_netmhciipan_pseudoseq(allele: str) -> str | None:
    """Resolve a 34-aa NetMHCIIpan-convention pseudosequence via ``mhcseqs``."""
    mhcseqs_mod, catalog = load_mhcseqs_catalog()
    if mhcseqs_mod is None or catalog is None:
        return None
    spec = pseudoseq_spec_name(mhcseqs_mod, "netmhciipan")
    raw: str | None = None
    try:
        raw = mhcseqs_mod.pseudoseq(
            allele, spec, allow_default_dra=True, catalog=catalog
        )
    except Exception:
        try:
            raw = catalog.pseudoseq(allele, spec, allow_default_dra=True)
        except Exception:
            return None
    if not isinstance(raw, str):
        return None
    cleaned = raw.strip().upper()
    if len(cleaned) != AEGIS_PSEUDOSEQ_LENGTH:
        return None
    # NetMHCIIpan places the 1-aa deletion in HLA-DQA1*02/04/05/06 at column 7
    # ("RX") rather than column 6 ("-R") (pirl-unc/mhcseqs#295).
    if cleaned[5] == "-" and cleaned[6] != "-":
        cleaned = cleaned[:5] + cleaned[6] + "X" + cleaned[7:]
    cleaned = cleaned.replace("-", "X")
    if not set(cleaned).issubset(AEGIS_AA_TO_INT):
        return None
    return cleaned


def resolve_aegis_pseudosequence(
        allele: str,
        *,
        pseudosequences: Mapping[str, str] | None = None,
        pseudosequence_path: str | Path | None = None) -> tuple[str, str, str]:
    """Resolve ``(canonical_allele, native_key, pseudosequence_34aa)`` for AEGIS.

    Lookup priority:
    1. Explicit *pseudosequences* mapping (by raw, canonical, or native key).
    2. Explicit *pseudosequence_path* 2-column table (``Name\\tPseudosequence``).
    3. Installed ``mhcseqs`` catalog (supports thousands of human, mouse, and
       other mammalian class II alleles).
    4. Built-in :data:`CANONICAL_MHCII_PSEUDOSEQUENCES` fallback covering
       AEGIS's benchmark human HLA-DR/DP/DQ alleles and mouse H-2 alleles
       (including ``H2-IAg7``).
    """
    canonical, native = normalize_aegis_allele(allele)
    candidate_keys = (allele.strip(), canonical, native)

    if pseudosequences is not None:
        for key in candidate_keys:
            if key in pseudosequences:
                return canonical, native, _validate_pseudosequence(pseudosequences[key], allele)

    if pseudosequence_path is not None:
        table = _load_pseudosequence_file(Path(pseudosequence_path))
        for key in candidate_keys:
            if key in table:
                return canonical, native, _validate_pseudosequence(table[key], allele)

    mhcseqs_ps = _mhcseqs_netmhciipan_pseudoseq(canonical)
    if mhcseqs_ps is not None:
        return canonical, native, mhcseqs_ps

    if native in CANONICAL_MHCII_PSEUDOSEQUENCES:
        return canonical, native, CANONICAL_MHCII_PSEUDOSEQUENCES[native]

    raise UnsupportedAllele(
        f"No 34-aa MHC-II pseudosequence available for {canonical!r} "
        f"(NetMHCIIpan key {native!r}). Install `mhcseqs` for full IPD-MHC/IMGT "
        "class II coverage, or pass `pseudosequences=` / `pseudosequence_path=`."
    )


def _checkpoint_relpath(variant: str, seed: int) -> Path:
    return Path("outputs") / "variants" / f"seq_mhc-{variant}-4-{seed}" / "checkpoints" / "last.ckpt"


def _needed_checkpoint_members() -> set[str]:
    return {
        _checkpoint_relpath(variant, seed).as_posix()
        for variant in AEGIS_VALID_VARIANTS
        for seed in AEGIS_VALID_SEEDS
    }


def _validate_extracted_root(root: Path, variant: str, seeds: tuple[int, ...]) -> list[Path]:
    paths: list[Path] = []
    missing: list[str] = []
    for seed in seeds:
        ckpt = root / _checkpoint_relpath(variant, seed)
        if ckpt.is_file():
            paths.append(ckpt)
        else:
            missing.append(str(ckpt))
    if missing:
        raise FileNotFoundError(
            f"Incomplete AEGIS checkpoint directory at {root}; missing {', '.join(missing)}"
        )
    return paths


def _extract_checkpoints_if_needed(
        archive_path: Path,
        cache_root: Path,
        expected_sha256: str,
        variant: str,
        seeds: tuple[int, ...]) -> Path:
    """Atomically extract AEGIS ``seq_mhc`` ``last.ckpt`` files from the Zenodo archive."""
    marker = cache_root / ".mhctools-extracted.json"
    if marker.is_file():
        try:
            meta = json.loads(marker.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            meta = None
        if (isinstance(meta, dict)
                and meta.get("archive_sha256") == expected_sha256):
            try:
                _validate_extracted_root(cache_root, variant, seeds)
                return cache_root
            except FileNotFoundError:
                pass

    wanted = _needed_checkpoint_members()
    cache_root.parent.mkdir(parents=True, exist_ok=True)
    tmp_dir = Path(
        tempfile.mkdtemp(prefix=".aegis-extract-", dir=str(cache_root.parent))
    )
    try:
        with tarfile.open(archive_path, "r:gz") as archive:
            for member in archive:
                clean_name = member.name.lstrip("./")
                if clean_name not in wanted:
                    continue
                if not member.isfile():
                    continue
                target = (tmp_dir / clean_name).resolve()
                if not str(target).startswith(str(tmp_dir.resolve()) + os.sep):
                    raise ValueError(f"Unsafe archive entry: {member.name!r}")
                target.parent.mkdir(parents=True, exist_ok=True)
                reader = archive.extractfile(member)
                if reader is None:
                    continue
                with reader, target.open("wb") as writer:
                    shutil.copyfileobj(reader, writer)
        (tmp_dir / ".mhctools-extracted.json").write_text(
            json.dumps({"archive_sha256": expected_sha256}, sort_keys=True) + "\n",
            encoding="utf-8",
        )
        _validate_extracted_root(tmp_dir, variant, seeds)
        if cache_root.exists():
            shutil.rmtree(cache_root, ignore_errors=True)
        try:
            tmp_dir.rename(cache_root)
        except OSError as error:
            if error.errno not in (errno.ENOTEMPTY, errno.EEXIST):
                raise
            _validate_extracted_root(cache_root, variant, seeds)
    finally:
        if tmp_dir.exists():
            shutil.rmtree(tmp_dir, ignore_errors=True)
    return cache_root


def resolve_aegis_home(
        aegis_path: str | Path | None = None,
        data_dir: str | Path | None = None,
        *,
        variant: str = "iedb_nod",
        seeds: tuple[int, ...] = AEGIS_VALID_SEEDS) -> tuple[Path, list[Path], ModelIdentity]:
    """Resolve an extracted AEGIS checkpoint root and its provenance identity."""
    override = aegis_path or os.getenv(AEGIS_HOME_ENV)
    if override:
        resolved = Path(override).expanduser().resolve()
        if resolved.is_file():
            archive_sha = sha256_file(resolved)
            cache_root = data_path(data_dir) / "artifacts" / "aegis" / f"extracted-{archive_sha[:12]}"
            extracted = _extract_checkpoints_if_needed(
                resolved, cache_root, archive_sha, variant, seeds
            )
            ckpts = _validate_extracted_root(extracted, variant, seeds)
            return extracted, ckpts, ModelIdentity(
                software_version=AEGIS_CODE_REVISION,
                model_name=f"aegis-{variant}",
                weights_version=AEGIS_WEIGHTS_VERSION,
                weights_sha256=archive_sha,
            )
        if resolved.is_dir():
            archive_in_dir = resolved / "aegis_models.tar.gz"
            if archive_in_dir.is_file() and not (resolved / _checkpoint_relpath(variant, seeds[0])).is_file():
                archive_sha = sha256_file(archive_in_dir)
                cache_root = data_path(data_dir) / "artifacts" / "aegis" / f"extracted-{archive_sha[:12]}"
                extracted = _extract_checkpoints_if_needed(
                    archive_in_dir, cache_root, archive_sha, variant, seeds
                )
                ckpts = _validate_extracted_root(extracted, variant, seeds)
                return extracted, ckpts, ModelIdentity(
                    software_version=AEGIS_CODE_REVISION,
                    model_name=f"aegis-{variant}",
                    weights_version=AEGIS_WEIGHTS_VERSION,
                    weights_sha256=archive_sha,
                )
            ckpts = _validate_extracted_root(resolved, variant, seeds)
            return resolved, ckpts, ModelIdentity(
                software_version=AEGIS_CODE_REVISION,
                model_name=f"aegis-{variant}",
                weights_version="local",
                weights_sha256=sha256_file(ckpts[0]),
            )
        raise FileNotFoundError(
            f"AEGIS path does not exist: {resolved}. Pass a directory with "
            "extracted AEGIS checkpoints, aegis_models.tar.gz, or run "
            "`mhctools fetch aegis`."
        )

    status = artifact_status("aegis", data_dir=data_dir)
    if status.status != "ready":
        raise FileNotFoundError(
            f"AEGIS weights are not installed ({status.detail}). "
            "Run `mhctools fetch aegis` or set AEGIS_HOME."
        )
    bundle_dir = Path(status.path)
    asset_name = next(iter(BUNDLES["aegis"].assets))
    archive_path = bundle_dir / asset_name
    archive_sha = BUNDLES["aegis"].assets[asset_name]["sha256"]
    cache_root = managed_path("aegis", data_dir=data_dir) / f"extracted-{archive_sha[:12]}"
    extracted = _extract_checkpoints_if_needed(
        archive_path, cache_root, archive_sha, variant, seeds
    )
    ckpts = _validate_extracted_root(extracted, variant, seeds)
    return extracted, ckpts, ModelIdentity(
        software_version=AEGIS_CODE_REVISION,
        model_name=f"aegis-{variant}",
        weights_version=status.weights_version or AEGIS_WEIGHTS_VERSION,
        weights_sha256=status.weights_sha256 or archive_sha,
    )


def _create_aegis_module(torch_mod: Any) -> Any:
    """Instantiate the exact 4-layer AEGIS PyTorch TransformerEncoder."""
    nn = torch_mod.nn
    F = torch_mod.nn.functional

    class _AegisPositionalEncoding(nn.Module):
        def __init__(self, d_model: int = _EMBEDDING_SIZE, max_len: int = AEGIS_SEQ_LEN):
            super().__init__()
            pe = torch_mod.zeros(max_len, d_model)
            position = torch_mod.arange(0, max_len).unsqueeze(1).float()
            div_term = torch_mod.exp(
                torch_mod.arange(0, d_model, 2).float()
                * -(math.log(10000.0) / d_model)
            )
            pe[:, 0::2] = torch_mod.sin(position * div_term)
            pe[:, 1::2] = torch_mod.cos(position * div_term)
            self.register_buffer("pe", pe.unsqueeze(0))

        def forward(self, x):
            return x + self.pe[:, : x.size(1)]

    class _AegisFeedForward(nn.Module):
        def __init__(self, input_dim: int, ff_hidden: int = _FF_HIDDEN):
            super().__init__()
            self.linear_1 = nn.Linear(input_dim, ff_hidden)
            self.linear_2 = nn.Linear(ff_hidden, 1)

        def forward(self, x):
            return torch_mod.sigmoid(self.linear_2(F.relu(self.linear_1(x))))

    class _AegisTransformer(nn.Module):
        def __init__(self):
            super().__init__()
            self.embedding_size = _EMBEDDING_SIZE
            self.embedding = nn.Embedding(_NUM_TOKENS, _EMBEDDING_SIZE)
            self.pos_encoder = _AegisPositionalEncoding(_EMBEDDING_SIZE, AEGIS_SEQ_LEN)
            encoder_layer = nn.TransformerEncoderLayer(
                _EMBEDDING_SIZE,
                _NUM_HEADS,
                _ENC_FF_HIDDEN,
                dropout=0.0,
                batch_first=True,
            )
            self.transformer_encoder = nn.TransformerEncoder(
                encoder_layer=encoder_layer,
                num_layers=_NUM_LAYERS,
                enable_nested_tensor=False,
            )
            self.feedforward = _AegisFeedForward(
                _EMBEDDING_SIZE * AEGIS_SEQ_LEN, _FF_HIDDEN
            )

        def forward(self, tokens):
            padding_mask = tokens == _PAD_TOKEN
            x = self.embedding(tokens) * math.sqrt(self.embedding_size)
            x = self.pos_encoder(x)
            x = self.transformer_encoder(x, src_key_padding_mask=padding_mask)
            return self.feedforward(x.reshape(x.size(0), -1)).squeeze(-1)

    return _AegisTransformer()


def _encode_aegis_pair(peptide: str, pseudosequence: str) -> list[int]:
    tokens = [_START_TOKEN]
    tokens.extend(AEGIS_AA_TO_INT[ch] for ch in peptide)
    tokens.extend(AEGIS_AA_TO_INT[ch] for ch in pseudosequence)
    tokens.append(_STOP_TOKEN)
    pad_len = AEGIS_SEQ_LEN - len(tokens)
    if pad_len > 0:
        tokens.extend([_PAD_TOKEN] * pad_len)
    return tokens


def encode_aegis_pairs(
        pairs: Sequence[tuple[str, str]],
        pseq_cache: dict[str, np.ndarray] | None = None) -> np.ndarray:
    """Vectorized NumPy encoding of ``(peptide, pseudosequence)`` pairs to ``(N, 69)`` int64."""
    n = len(pairs)
    arr = np.full((n, AEGIS_SEQ_LEN), _PAD_TOKEN, dtype=np.int64)
    if n == 0:
        return arr
    cache = pseq_cache if pseq_cache is not None else {}
    arr[:, 0] = _START_TOKEN
    for row_idx, (pep, pseq) in enumerate(pairs):
        pep_tokens = _AEGIS_ASCII_LUT[np.frombuffer(pep.encode("ascii"), dtype=np.uint8)]
        pseq_tokens = cache.get(pseq)
        if pseq_tokens is None:
            pseq_tokens = _AEGIS_ASCII_LUT[
                np.frombuffer(pseq.encode("ascii"), dtype=np.uint8)
            ]
            cache[pseq] = pseq_tokens
        pep_len = pep_tokens.shape[0]
        pseq_len = pseq_tokens.shape[0]
        arr[row_idx, 1:1 + pep_len] = pep_tokens
        arr[row_idx, 1 + pep_len:1 + pep_len + pseq_len] = pseq_tokens
        arr[row_idx, 1 + pep_len + pseq_len] = _STOP_TOKEN
    return arr


@dataclass(frozen=True)
class AEGISResult:
    """Detailed AEGIS presentation predictions for a batch of peptides/pairs."""

    peptide_results: list[PeptideResult]
    table: pd.DataFrame
    model_identity: ModelIdentity


class AEGIS(NewModelPredictorMixin):
    """Pure-PyTorch wrapper for the Novartis AEGIS MHC class II predictor.

    Parameters
    ----------
    alleles : str or iterable of str
        MHC class II alleles (human HLA-DR/DP/DQ and mouse H-2, including
        NOD mouse ``H2-IAg7``).
    variant : str, default "iedb_nod"
        Trained model family to load from the Zenodo 8210867 release:
        ``"iedb_nod"`` (human IEDB + NOD mouse, recommended default),
        ``"iedb"`` (human IEDB only), or ``"nod"`` (NOD mouse only).
    seeds : iterable of int, default (0, 1, 2, 3)
        Ensemble seed indices in ``{0, 1, 2, 3}`` to average. Pass e.g.
        ``(1,)`` for single-seed inference.
    aegis_path : str or Path, optional
        Path to an extracted AEGIS directory or ``aegis_models.tar.gz``.
        Defaults to ``$AEGIS_HOME`` or the bundle installed via
        ``mhctools fetch aegis``.
    pseudosequences : mapping of str to str, optional
        Optional custom 34-aa NetMHCIIpan pseudosequence overrides.
    pseudosequence_path : str or Path, optional
        Optional path to a 2-column ``Name\\tPseudosequence`` file.
    device : str, default "auto"
        PyTorch device string (``"auto"``, ``"cuda"``, ``"cuda:<idx>"``,
        ``"mps"``, or ``"cpu"``). ``"auto"`` selects CUDA, Apple Silicon MPS,
        or CPU via :func:`~mhctools.plan_execution`.
    batch_size : int or "auto", default "auto"
        Number of peptide-allele pairs per forward batch (2048 on CUDA, 1024 on
        MPS, 256 on CPU).
    rank_calibrator : RankCalibrator or False, optional
        Optional per-allele :class:`~mhctools.RankCalibrator` to populate
        ``Prediction.percentile_rank``.
    data_dir : str or Path, optional
        Override ``MHCTOOLS_DATA_DIR`` / ``OPENVAX_DATA_CACHE``.
    """

    uses_flanking_sequences = False
    mhc_class = "II"
    mhc_dependence = "single_allele"
    default_peptide_lengths = (15,)

    @classmethod
    def capabilities(cls) -> PredictorCapabilities:
        """Return AEGIS's hardware backend preferences and batch-size defaults."""
        return PredictorCapabilities(
            supported_backends=("cuda", "mps", "cpu"),
            supports_multi_gpu=True,
            min_vram_bytes=1 * GIB,
            host_ram_per_worker_bytes=2 * GIB,
            default_batch_size_by_backend=(("cuda", 2048), ("mps", 1024), ("cpu", 256)),
            multi_gpu_min_workload=10_000,
        )

    @classmethod
    def class_kind_support(cls):
        return {
            Kind.pMHC_presentation: {
                "mhc_dependence": "single_allele",
                "mhc_class": "II",
            }
        }

    @classmethod
    def fetch(cls, version=None, data_dir=None):
        """Fetch and SHA-256-verify the CC-BY-4.0 AEGIS Zenodo 8210867 bundle."""
        from .artifacts import fetch
        return fetch("aegis", version=version, data_dir=data_dir)

    def __init__(
            self,
            alleles,
            *,
            variant: str = "iedb_nod",
            seeds: Iterable[int] = AEGIS_VALID_SEEDS,
            aegis_path: str | Path | None = None,
            pseudosequences: Mapping[str, str] | None = None,
            pseudosequence_path: str | Path | None = None,
            device: str = "auto",
            batch_size: int | str = "auto",
            num_workers: int | str = "auto",
            precision: str | None = None,
            rank_calibrator: RankCalibrator | bool | None = None,
            data_dir: str | Path | None = None):
        alleles = split_allele_inputs(alleles)
        if not alleles:
            raise ValueError("AEGIS requires at least one MHC class II allele")
        if variant not in AEGIS_VALID_VARIANTS:
            raise ValueError(
                f"variant must be one of {AEGIS_VALID_VARIANTS}, got {variant!r}"
            )
        seed_tuple = tuple(seeds)
        if not seed_tuple:
            raise ValueError("seeds must be non-empty")
        for seed in seed_tuple:
            if isinstance(seed, bool) or seed not in AEGIS_VALID_SEEDS:
                raise ValueError(
                    f"Each seed must be one of {AEGIS_VALID_SEEDS}, got {seed!r}"
                )
        seed_tuple = tuple(dict.fromkeys(seed_tuple))
        if (rank_calibrator is not None
                and rank_calibrator is not False
                and not isinstance(rank_calibrator, RankCalibrator)):
            raise TypeError(
                "rank_calibrator must be a RankCalibrator, False, or None, got "
                f"{type(rank_calibrator).__name__}"
            )
        plan = plan_execution(
            self.capabilities(),
            device=device,
            num_workers=num_workers,
            batch_size=batch_size,
            predictor_name=type(self).__name__,
        )
        assert plan.batch_size is not None

        self.variant = variant
        self.seeds = seed_tuple
        self.precision = resolve_precision(precision)
        self._requested_device = device
        self._requested_num_workers = num_workers
        self.execution_plan = plan
        self.device = plan.device
        self.num_workers = plan.num_workers
        self.batch_size: int = plan.batch_size
        self.data_dir = data_dir
        self._pseudosequences = dict(pseudosequences) if pseudosequences is not None else None
        self._pseudosequence_path = pseudosequence_path
        self.rank_calibrator = (
            rank_calibrator if isinstance(rank_calibrator, RankCalibrator) else None
        )

        self.aegis_home, self._checkpoint_paths, self.model_identity = resolve_aegis_home(
            aegis_path=aegis_path,
            data_dir=data_dir,
            variant=variant,
            seeds=seed_tuple,
        )
        self.predictor_version = self.model_identity.weights_version or AEGIS_WEIGHTS_VERSION

        deduped: dict[str, tuple[str, str]] = {}
        for allele in alleles:
            canonical, native, pseq = resolve_aegis_pseudosequence(
                allele,
                pseudosequences=self._pseudosequences,
                pseudosequence_path=self._pseudosequence_path,
            )
            deduped.setdefault(canonical, (native, pseq))
        self.alleles = list(deduped)
        self._allele_meta = deduped
        self._torch: Any = None
        self._models: list[Any] | None = None
        self.last_qc: pd.DataFrame | None = None

    @property
    def prediction_method_name(self) -> str:
        return "aegis"

    def _default_pred_kind(self) -> str:
        return Kind.pMHC_presentation

    def kind_support(self):
        return self.class_kind_support()

    def __str__(self) -> str:
        loaded = "loaded" if self._models is not None else "not loaded"
        return (
            f"AEGIS(variant={self.variant!r}, seeds={self.seeds}, "
            f"alleles={self.alleles}, {loaded})"
        )

    def _load_models_for_device(self, device_str: str) -> tuple[Any, list[Any]]:
        if device_str == self.device and self._models is not None and self._torch is not None:
            return self._torch, self._models
        import torch

        try:
            target_device = torch.device(device_str)
        except (RuntimeError, TypeError, ValueError) as exc:
            raise ValueError(f"Invalid PyTorch device {device_str!r}: {exc}") from exc

        ckpt_keys = tuple(os.path.realpath(path) for path in self._checkpoint_paths)
        cache_key = (ckpt_keys, str(target_device))
        with _CACHE_LOCK:
            cached = _MODEL_CACHE.get(cache_key)
        if cached is None:
            loaded_models: list[Any] = []
            for ckpt_path in self._checkpoint_paths:
                checkpoint = torch.load(
                    ckpt_path, map_location="cpu", weights_only=True
                )
                if not isinstance(checkpoint, dict) or "state_dict" not in checkpoint:
                    raise ValueError(
                        f"AEGIS checkpoint {ckpt_path} does not contain a 'state_dict'"
                    )
                model = _create_aegis_module(torch)
                model.load_state_dict(checkpoint["state_dict"], strict=True)
                model.eval()
                model = model.to(target_device)
                loaded_models.append(model)
            with _CACHE_LOCK:
                cached = _MODEL_CACHE.setdefault(cache_key, loaded_models)
        self._torch = torch
        return torch, cached

    def _ensure_loaded(self) -> None:
        if self._models is not None and self._torch is not None:
            return
        torch_mod, models = self._load_models_for_device(self.device)
        self._torch = torch_mod
        self._models = models
        track_loaded_instance(self, _reset_instance_models)

    def _validate_peptide(self, peptide: str, index: int) -> str:
        if len(peptide) < AEGIS_MIN_PEPTIDE_LENGTH or len(peptide) > AEGIS_MAX_PEPTIDE_LENGTH:
            raise ValueError(
                f"AEGIS supports peptide lengths {AEGIS_MIN_PEPTIDE_LENGTH}-"
                f"{AEGIS_MAX_PEPTIDE_LENGTH}, got {len(peptide)}-mer {peptide!r}"
            )
        bad = set(peptide) - _STANDARD_AMINO_ACIDS
        if bad:
            raise UnsupportedResidueError(
                f"AEGIS peptide {peptide!r} contains unsupported residue(s): "
                f"{''.join(sorted(bad))}",
                peptides=(peptide,),
                residues=bad,
                input_indices=(index,),
                field="peptide",
                predictor_name="AEGIS",
            )
        return peptide

    def _score_unique_pairs_on_device(
            self,
            unique_keys: list[tuple[str, str]],
            device_str: str) -> list[tuple[float, float]]:
        torch, models = self._load_models_for_device(device_str)
        target_device = next(models[0].parameters()).device
        pseq_cache: dict[str, np.ndarray] = {}

        mean_scores: list[float] = []
        std_scores: list[float] = []
        with torch.inference_mode(), inference_autocast(
            torch, target_device, getattr(self, "precision", "fp32")
        ):
            for start in range(0, len(unique_keys), self.batch_size):
                batch_arr = encode_aegis_pairs(
                    unique_keys[start:start + self.batch_size],
                    pseq_cache=pseq_cache,
                )
                batch_tokens = move_tensor_to_device(
                    torch.from_numpy(batch_arr), target_device
                )
                seed_outputs = [model(batch_tokens).float() for model in models]
                stacked = torch.stack(seed_outputs, dim=0)
                batch_mean = stacked.mean(dim=0).cpu().tolist()
                batch_std = (
                    stacked.std(dim=0, unbiased=False).cpu().tolist()
                    if len(models) > 1
                    else [0.0] * len(batch_mean)
                )
                mean_scores.extend(float(x) for x in batch_mean)
                std_scores.extend(float(x) for x in batch_std)
        return list(zip(mean_scores, std_scores, strict=True))

    def _score_unique_pairs(
            self,
            unique_keys: list[tuple[str, str]]) -> list[tuple[float, float]]:
        """Run batched ensemble inference over unique ``(peptide, pseudoseq)`` pairs."""
        self._ensure_loaded()
        req_dev = getattr(self, "_requested_device", None)
        if req_dev is not None:
            run_plan = plan_execution(
                self.capabilities(),
                device=req_dev,
                num_workers=getattr(self, "_requested_num_workers", "auto"),
                batch_size=self.batch_size,
                workload_size=len(unique_keys),
                predictor_name=type(self).__name__,
                log_plan=False,
            )
            self.execution_plan = run_plan
            devices = run_plan.devices
        else:
            devices = (self.device,)
        return shard_across_devices(
            unique_keys,
            devices,
            lambda dev, shard: self._score_unique_pairs_on_device(shard, dev),
        )

    def _predict_pairs_internal(
            self,
            peptides,
            alleles=None) -> tuple[list[PeptideResult], pd.DataFrame]:
        peptide_list, allele_list = normalize_pair_inputs(peptides, alleles)
        if not peptide_list:
            empty_table = pd.DataFrame(
                columns=[
                    "peptide", "allele", "probability", "seed_std",
                    "percentile_rank", "variant", "n_seeds",
                ]
            )
            return [], empty_table

        requests: list[tuple[str, str, str]] = []
        allele_cache: dict[str, tuple[str, str]] = {}
        for idx, (peptide, allele) in enumerate(
            zip(peptide_list, allele_list, strict=True)
        ):
            clean_pep = self._validate_peptide(peptide, idx)
            if allele in self._allele_meta:
                canonical = allele
                _, pseq = self._allele_meta[allele]
            elif allele in allele_cache:
                canonical, pseq = allele_cache[allele]
            else:
                canonical, _, pseq = resolve_aegis_pseudosequence(
                    allele,
                    pseudosequences=self._pseudosequences,
                    pseudosequence_path=self._pseudosequence_path,
                )
                allele_cache[allele] = (canonical, pseq)
            requests.append((clean_pep, canonical, pseq))

        pair_keys = [(pep, pseq) for pep, _, pseq in requests]
        raw_outputs = deduplicate_batch(pair_keys, self._score_unique_pairs)

        context = MeasurementContext(
            estimate_type="ml_predicted",
            score_semantics="presentation_probability",
        )
        results: list[PeptideResult] = []
        rows: list[dict[str, Any]] = []
        n_seeds = len(self.seeds)
        for (pep, canonical, _), (prob, seed_std) in zip(
            requests, raw_outputs, strict=True
        ):
            rank: float | None = (
                self.rank_calibrator.percentile_rank(prob, allele=canonical)
                if self.rank_calibrator is not None
                else None
            )
            pred = Prediction(
                kind=Kind.pMHC_presentation,
                peptide=pep,
                allele=canonical,
                score=prob,
                percentile_rank=rank,
                predictor_name=self.prediction_method_name,
                predictor_version=self.predictor_version,
                measurement_context=context,
                model_name=self.model_identity.model_name,
                software_version=self.model_identity.software_version,
                weights_version=self.model_identity.weights_version,
                weights_sha256=self.model_identity.weights_sha256,
            )
            results.append(PeptideResult(preds=(pred,)))
            rows.append({
                "peptide": pep,
                "allele": canonical,
                "probability": prob,
                "seed_std": seed_std,
                "percentile_rank": np.nan if rank is None else rank,
                "variant": self.variant,
                "n_seeds": n_seeds,
            })

        table = pd.DataFrame(rows)
        self.last_qc = table[["peptide", "allele", "probability", "seed_std"]].copy()
        return results, table

    def predict_pairs(self, peptides, alleles=None) -> list[PeptideResult]:
        """Predict presentation scores for explicit ``(peptide, allele)`` pairs."""
        results, _ = self._predict_pairs_internal(peptides, alleles)
        return results

    def predict_pairs_dataframe(
            self,
            peptides,
            alleles=None,
            sample_name: str = "") -> pd.DataFrame:
        """Return one DataFrame row per explicit ``(peptide, allele)`` pair."""
        return peptide_results_dataframe(
            self.predict_pairs(peptides, alleles), sample_name
        )

    def predict(self, peptides) -> list[PeptideResult]:
        """Predict presentation scores across all configured alleles."""
        peptide_list = self._normalize_peptides(peptides)
        if not peptide_list:
            return []
        flat_peptides = [p for p in peptide_list for _ in self.alleles]
        flat_alleles = [a for _ in peptide_list for a in self.alleles]
        flat_results, _ = self._predict_pairs_internal(flat_peptides, flat_alleles)
        n_alleles = len(self.alleles)
        return [
            PeptideResult(
                preds=tuple(
                    r.preds[0]
                    for r in flat_results[i * n_alleles:(i + 1) * n_alleles]
                )
            )
            for i in range(len(peptide_list))
        ]

    def predict_detailed(self, peptides, alleles=None) -> AEGISResult:
        """Return canonical :class:`PeptideResult` objects plus per-seed spread table."""
        if alleles is not None:
            results, table = self._predict_pairs_internal(peptides, alleles)
            return AEGISResult(
                peptide_results=results,
                table=table,
                model_identity=self.model_identity,
            )
        peptide_list = self._normalize_peptides(peptides)
        if not peptide_list:
            _, empty_table = self._predict_pairs_internal([], [])
            return AEGISResult(
                peptide_results=[],
                table=empty_table,
                model_identity=self.model_identity,
            )
        flat_peptides = [p for p in peptide_list for _ in self.alleles]
        flat_alleles = [a for _ in peptide_list for a in self.alleles]
        flat_results, table = self._predict_pairs_internal(flat_peptides, flat_alleles)
        n_alleles = len(self.alleles)
        grouped = [
            PeptideResult(
                preds=tuple(
                    r.preds[0]
                    for r in flat_results[i * n_alleles:(i + 1) * n_alleles]
                )
            )
            for i in range(len(peptide_list))
        ]
        return AEGISResult(
            peptide_results=grouped,
            table=table,
            model_identity=self.model_identity,
        )

    def predict_proteins(
            self,
            sequence_dict,
            peptide_lengths=None) -> dict[str, list[PeptideResult]]:
        """Scan protein sequences and score every window across configured alleles."""
        return scan_protein_windows(
            self,
            sequence_dict,
            peptide_lengths=peptide_lengths,
        )
