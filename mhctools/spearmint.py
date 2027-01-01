# Copyright (c) 2026 Mount Sinai School of Medicine
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0

"""Pure-PyTorch wrapper for SPEARMINT and MINT Stage 2 pMHC-I stability models.

SPEARMINT (*Stability Prediction of Epitopes with Assay Recalibration using
MINT*; Karthikeyan, Vincent & Rubinsteyn, bioRxiv 2026;
https://github.com/pirl-unc/spearmint) predicts peptide-MHC class I complex
dissociation half-life (hours) from full MHC-I heavy-chain sequences and 8-15
residue peptides using a multimer-aware ESM2-650M backbone (MINT; Ullanat et
al., *Nature Communications* 2026) with Feature-wise Linear Modulation (FiLM)
conditioning on assay modality (``SPA``, ``Purified_Fluor``,
``Cellular_Fluor``, ``Other``) and temperature (°C).

Both upstream code and Hugging Face checkpoints (``dkarthikeyan1/spearmint``
and ``dkarthikeyan1/mint-stage2-stability``) are MIT-licensed. This wrapper
runs the exact MINT/SPEARMINT PyTorch forward pass directly with zero
``transformers`` or ``safetensors`` runtime dependency, loading pinned
``.safetensors`` checkpoints on CPU, Apple Silicon MPS, or CUDA (including
multi-GPU data-parallel sharding).
"""

from __future__ import annotations

from collections.abc import Iterable, Mapping
from dataclasses import dataclass
import csv
import importlib
import json
import logging
import math
from numbers import Real
import os
from pathlib import Path
import struct
import threading
import time
from typing import Any, Literal

import numpy as np
import pandas as pd

from ._validation import (
    deduplicate_batch,
    normalize_pair_inputs,
    split_allele_inputs,
)
from .allele_normalization import parse_allele
from .artifacts import artifact_status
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
from .mhcseqs_alleles import is_complete_mhcseqs_record, load_mhcseqs_catalog
from .model_bundles import BUNDLES, SPEARMINT_S2, SPEARMINT_S3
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


SPEARMINT_HOME_ENV = "SPEARMINT_HOME"
SPEARMINT_STAGE2_HOME_ENV = "SPEARMINT_STAGE2_HOME"
SPEARMINT_MIN_PEPTIDE_LENGTH = 8
SPEARMINT_MAX_PEPTIDE_LENGTH = 15
SPEARMINT_ASSAY_TYPES = ("SPA", "Purified_Fluor", "Cellular_Fluor", "Other")
SPEARMINT_DEFAULT_ASSAY = "SPA"
SPEARMINT_DEFAULT_TEMPERATURE_C = 37.0
SPEARMINT_VALID_STAGES = (2, 3)
SPEARMINT_VALID_DTYPES = ("float32", "float16", "bfloat16")

_STANDARD_AMINO_ACIDS = frozenset("ACDEFGHIKLMNPQRSTVWY")
_MHC_ALLOWED_AMINO_ACIDS = _STANDARD_AMINO_ACIDS | frozenset("XBZOUJ")

logger = logging.getLogger(__name__)
_PROGRESS_LOG_MIN_PAIRS = 1000
_PROGRESS_LOG_MIN_INTERVAL_S = 30.0

# Exact ESM-1b / MINT alphabet ordering (size 33).
_ESM_STANDARD_TOKS = (
    "L", "A", "G", "V", "S", "E", "R", "T", "I", "D",
    "P", "K", "Q", "N", "F", "Y", "M", "H", "W", "C",
    "X", "B", "U", "Z", "O", ".", "-",
)
_ESM_ALL_TOKS = (
    "<cls>", "<pad>", "<eos>", "<unk>",
    *_ESM_STANDARD_TOKS,
    "<null_1>", "<mask>",
)
_ESM_TOK_TO_IDX = {tok: idx for idx, tok in enumerate(_ESM_ALL_TOKS)}
_ESM_CLS_IDX = _ESM_TOK_TO_IDX["<cls>"]
_ESM_PAD_IDX = _ESM_TOK_TO_IDX["<pad>"]
_ESM_EOS_IDX = _ESM_TOK_TO_IDX["<eos>"]
_ESM_UNK_IDX = _ESM_TOK_TO_IDX["<unk>"]
_ESM_MASK_IDX = _ESM_TOK_TO_IDX["<mask>"]
_ESM_ASCII_LUT = np.full(256, _ESM_UNK_IDX, dtype=np.int64)
for _tok, _idx in _ESM_TOK_TO_IDX.items():
    if len(_tok) == 1:
        _ESM_ASCII_LUT[ord(_tok)] = _idx
_ESM_ASCII_LUT[ord("J")] = _ESM_TOK_TO_IDX["L"]
_ESM_ASCII_LUT.setflags(write=False)
_ASSAY_TO_IDX = {name: idx for idx, name in enumerate(SPEARMINT_ASSAY_TYPES)}

# Canonical full MHC class I heavy-chain consensus sequences (from MIT-licensed
# pirl-unc/spearmint refs/2field_hla_consensus_seqs.csv), used as a compact
# fallback when neither 2field_hla_consensus_seqs.csv nor mhcseqs is present.
CANONICAL_SPEARMINT_MHC_SEQUENCES: dict[str, str] = {
    "HLA-A*01:01": "MAVMAPRTLLLLLSGALALTQTWAGSHSMRYFFTSVSRPGRGEPRFIAVGYVDDTQFVRFDSDAASQKMEPRAPWIEQEGPEYWDQETRNMKAHSQTDRANLGTLRGYYNQSEDGSHTIQIMYGCDVGPDGRFLRGYRQDAYDGKDYIALNEDLRSWTAADMAAQITKRKWEAVHAAEQRRVYLEGRCVDGLRRYLENGKETLQRTDPPKTHMTHHPISDHEATLRCWALGFYPAEITLTWQRDGEDQTQDTELVETRPAGDGTFQKWAAVVVPSGEEQRYTCHVQHEGLPKPLTLRWELSSQPTIPIVGIIAGLVLLGAVITGAVVAAVMWRRKSSDRKGGSYTQAASSDSAQGSDVSLTACKV",
    "HLA-A*02:01": "MAVMAPRTLVLLLSGALALTQTWAGSHSMRYFFTSVSRPGRGEPRFIAVGYVDDTQFVRFDSDAASQRMEPRAPWIEQEGPEYWDGETRKVKAHSQTHRVDLGTLRGYYNQSEAGSHTVQRMYGCDVGSDWRFLRGYHQYAYDGKDYIALKEDLRSWTAADMAAQTTKHKWEAAHVAEQLRAYLEGTCVEWLRRYLENGKETLQRTDAPKTHMTHHAVSDHEATLRCWALSFYPAEITLTWQRDGEDQTQDTELVETRPAGDGTFQKWAAVVVPSGQEQRYTCHVQHEGLPKPLTLRWEPSSQPTIPIVGIIAGLVLFGAVITGAVVAAVMWRRKSSDRKGGSYSQAASSDSAQGSDVSLTACKV",
    "HLA-A*03:01": "MAVMAPRTLLLLLSGALALTQTWAGSHSMRYFFTSVSRPGRGEPRFIAVGYVDDTQFVRFDSDAASQRMEPRAPWIEQEGPEYWDQETRNVKAQSQTDRVDLGTLRGYYNQSEAGSHTIQIMYGCDVGSDGRFLRGYRQDAYDGKDYIALNEDLRSWTAADMAAQITKRKWEAAHEAEQLRAYLDGTCVEWLRRYLENGKETLQRTDPPKTHMTHHPISDHEATLRCWALGFYPAEITLTWQRDGEDQTQDTELVETRPAGDGTFQKWAAVVVPSGEEQRYTCHVQHEGLPKPLTLRWELSSQPTIPIVGIIAGLVLLGAVITGAVVAAVMWRRKSSDRKGGSYTQAASSDSAQGSDVSLTACKV",
    "HLA-A*11:01": "MAVMAPRTLLLLLSGALALTQTWAGSHSMRYFYTSVSRPGRGEPRFIAVGYVDDTQFVRFDSDAASQRMEPRAPWIEQEGPEYWDQETRNVKAQSQTDRVDLGTLRGYYNQSEDGSHTIQIMYGCDVGPDGRFLRGYRQDAYDGKDYIALNEDLRSWTAADMAAQITKRKWEAAHAAEQQRAYLEGRCVEWLRRYLENGKETLQRTDPPKTHMTHHPISDHEATLRCWALGFYPAEITLTWQRDGEDQTQDTELVETRPAGDGTFQKWAAVVVPSGEEQRYTCHVQHEGLPKPLTLRWELSSQPTIPIVGIIAGLVLLGAVITGAVVAAVMWRRKSSDRKGGSYTQAASSDSAQGSDVSLTACKV",
    "HLA-A*24:02": "MAVMAPRTLVLLLSGALALTQTWAGSHSMRYFSTSVSRPGRGEPRFIAVGYVDDTQFVRFDSDAASQRMEPRAPWIEQEGPEYWDEETGKVKAHSQTDRENLRIALRYYNQSEAGSHTLQMMFGCDVGSDGRFLRGYHQYAYDGKDYIALKEDLRSWTAADMAAQITKRKWEAAHVAEQQRAYLEGTCVDGLRRYLENGKETLQRTDPPKTHMTHHPISDHEATLRCWALGFYPAEITLTWQRDGEDQTQDTELVETRPAGDGTFQKWAAVVVPSGEEQRYTCHVQHEGLPKPLTLRWEPSSQPTVPIVGIIAGLVLLGAVITGAVVAAVMWRRNSSDRKGGSYSQAASSDSAQGSDVSLTACKV",
    "HLA-B*07:02": "MLVMAPRTVLLLLSAALALTETWAGSHSMRYFYTSVSRPGRGEPRFISVGYVDDTQFVRFDSDAASPREEPRAPWIEQEGPEYWDRNTQIYKAQAQTDRESLRNLRGYYNQSEAGSHTLQSMYGCDVGPDGRLLRGHDQYAYDGKDYIALNEDLRSWTAADTAAQITQRKWEAAREAEQRRAYLEGECVEWLRRYLENGKDKLERADPPKTHVTHHPISDHEATLRCWALGFYPAEITLTWQRDGEDQTQDTELVETRPAGDRTFQKWAAVVVPSGEEQRYTCHVQHEGLPKPLTLRWEPSSQSTVPIVGIVAGLAVLAVVVIGAVVAAVMCRRKSSGGKGGSYSQAACSDSAQGSDVSLTA",
    "HLA-B*08:01": "MLVMAPRTVLLLLSAALALTETWAGSHSMRYFDTAMSRPGRGEPRFISVGYVDDTQFVRFDSDAASPREEPRAPWIEQEGPEYWDRNTQIFKTNTQTDRESLRNLRGYYNQSEAGSHTLQSMYGCDVGPDGRLLRGHNQYAYDGKDYIALNEDLRSWTAADTAAQITQRKWEAARVAEQDRAYLEGTCVEWLRRYLENGKDTLERADPPKTHVTHHPISDHEATLRCWALGFYPAEITLTWQRDGEDQTQDTELVETRPAGDRTFQKWAAVVVPSGEEQRYTCHVQHEGLPKPLTLRWEPSSQSTVPIVGIVAGLAVLAVVVIGAVVAAVMCRRKSSGGKGGSYSQAACSDSAQGSDVSLTA",
    "HLA-B*15:01": "MRVTAPRTVLLLLSGALALTETWAGSHSMRYFYTAMSRPGRGEPRFIAVGYVDDTQFVRFDSDAASPRMAPRAPWIEQEGPEYWDRETQISKTNTQTYRESLRNLRGYYNQSEAGSHTLQRMYGCDVGPDGRLLRGHDQSAYDGKDYIALNEDLSSWTAADTAAQITQRKWEAAREAEQWRAYLEGLCVEWLRRYLENGKETLQRADPPKTHVTHHPISDHEATLRCWALGFYPAEITLTWQRDGEDQTQDTELVETRPAGDRTFQKWAAVVVPSGEEQRYTCHVQHEGLPKPLTLRWEPSSQSTIPIVGIVAGLAVLAVVVIGAVVATVMCRRKSSGGKGGSYSQAASSDSAQGSDVSLTA",
    "HLA-B*27:05": "MRVTAPRTLLLLLWGAVALTETWAGSHSMRYFHTSVSRPGRGEPRFITVGYVDDTLFVRFDSDAASPREEPRAPWIEQEGPEYWDRETQICKAKAQTDREDLRTLLRYYNQSEAGSHTLQNMYGCDVGPDGRLLRGYHQDAYDGKDYIALNEDLSSWTAADTAAQITQRKWEAARVAEQLRAYLEGECVEWLRRYLENGKETLQRADPPKTHVTHHPISDHEATLRCWALGFYPAEITLTWQRDGEDQTQDTELVETRPAGDRTFQKWAAVVVPSGEEQRYTCHVQHEGLPKPLTLRWEPSSQSTVPIVGIVAGLAVLAVVVIGAVVAAVMCRRKSSGGKGGSYSQAACSDSAQGSDVSLTA",
    "HLA-B*35:01": "MRVTAPRTVLLLLWGAVALTETWAGSHSMRYFYTAMSRPGRGEPRFIAVGYVDDTQFVRFDSDAASPRTEPRAPWIEQEGPEYWDRNTQIFKTNTQTYRESLRNLRGYYNQSEAGSHIIQRMYGCDLGPDGRLLRGHDQSAYDGKDYIALNEDLSSWTAADTAAQITQRKWEAARVAEQLRAYLEGLCVEWLRRYLENGKETLQRADPPKTHVTHHPVSDHEATLRCWALGFYPAEITLTWQRDGEDQTQDTELVETRPAGDRTFQKWAAVVVPSGEEQRYTCHVQHEGLPKPLTLRWEPSSQSTIPIVGIVAGLAVLAVVVIGAVVATVMCRRKSSGGKGGSYSQAASSDSAQGSDVSLTA",
    "HLA-B*40:01": "MRVTAPRTVLLLLSAALALTETWAGSHSMRYFHTAMSRPGRGEPRFITVGYVDDTLFVRFDSDATSPRKEPRAPWIEQEGPEYWDRETQISKTNTQTYRESLRNLRGYYNQSEAGSHTLQRMYGCDVGPDGRLLRGHNQYAYDGKDYIALNEDLRSWTAADTAAQISQRKLEAARVAEQLRAYLEGECVEWLRRYLENGKDKLERADPPKTHVTHHPISDHEATLRCWALGFYPAEITLTWQRDGEDQTQDTELVETRPAGDRTFQKWAAVVVPSGEEQRYTCHVQHEGLPKPLTLRWEPSSQSTVPIVGIVAGLAVLAVVVIGAVVAAVMCRRKSSGGKGGSYSQAACSDSAQGSDVSLTA",
    "HLA-B*44:02": "MRVTAPRTLLLLLWGAVALTETWAGSHSMRYFYTAMSRPGRGEPRFITVGYVDDTLFVRFDSDATSPRKEPRAPWIEQEGPEYWDRETQISKTNTQTYRENLRTALRYYNQSEAGSHIIQRMYGCDVGPDGRLLRGYDQDAYDGKDYIALNEDLSSWTAADTAAQITQRKWEAARVAEQDRAYLEGLCVESLRRYLENGKETLQRADPPKTHVTHHPISDHEVTLRCWALGFYPAEITLTWQRDGEDQTQDTELVETRPAGDRTFQKWAAVVVPSGEEQRYTCHVQHEGLPKPLTLRWEPSSQSTVPIVGIVAGLAVLAVVVIGAVVAAVMCRRKSSGGKGGSYSQAACSDSAQGSDVSLTA",
    "HLA-B*57:01": "MRVTAPRTVLLLLWGAVALTETWAGSHSMRYFYTAMSRPGRGEPRFIAVGYVDDTQFVRFDSDAASPRMAPRAPWIEQEGPEYWDGETRNMKASAQTYRENLRIALRYYNQSEAGSHIIQVMYGCDVGPDGRLLRGHDQSAYDGKDYIALNEDLSSWTAADTAAQITQRKWEAARVAEQLRAYLEGLCVEWLRRYLENGKETLQRADPPKTHVTHHPISDHEATLRCWALGFYPAEITLTWQRDGEDQTQDTELVETRPAGDRTFQKWAAVVVPSGEEQRYTCHVQHEGLPKPLTLRWEPSSQSTVPIVGIVAGLAVLAVVVIGAVVAAVMCRRKSSGGKGGSYSQAACSDSAQGSDVSLTA",
    "HLA-C*07:01": "MRVMAPRALLLLLSGGLALTETWACSHSMRYFDTAVSRPGRGEPRFISVGYVDDTQFVRFDSDAASPRGEPRAPWVEQEGPEYWDRETQNYKRQAQADRVSLRNLRGYYNQSEDGSHTLQRMYGCDLGPDGRLLRGYDQSAYDGKDYIALNEDLRSWTAADTAAQITQRKLEAARAAEQLRAYLEGTCVEWLRRYLENGKETLQRAEPPKTHVTHHPLSDHEATLRCWALGFYPAEITLTWQRDGEDQTQDTELVETRPAGDGTFQKWAAVVVPSGQEQRYTCHMQHEGLQEPLTLSWEPSSQPTIPIMGIVAGLAVLVVLAVLGAVVTAMMCRRKSSGGKGGSCSQAACSNSAQGSDESLITCKA",
    "HLA-C*07:02": "MRVMAPRALLLLLSGGLALTETWACSHSMRYFDTAVSRPGRGEPRFISVGYVDDTQFVRFDSDAASPRGEPRAPWVEQEGPEYWDRETQKYKRQAQADRVSLRNLRGYYNQSEDGSHTLQRMSGCDLGPDGRLLRGYDQSAYDGKDYIALNEDLRSWTAADTAAQITQRKLEAARAAEQLRAYLEGTCVEWLRRYLENGKETLQRAEPPKTHVTHHPLSDHEATLRCWALGFYPAEITLTWQRDGEDQTQDTELVETRPAGDGTFQKWAAVVVPSGQEQRYTCHMQHEGLQEPLTLSWEPSSQPTIPIMGIVAGLAVLVVLAVLGAVVTAMMCRRKSSGGKGGSCSQAACSNSAQGSDESLITCKA",
}

_CACHE_LOCK = threading.Lock()
_MODEL_CACHE: dict[tuple[str, str, int, str, str], Any] = {}
_MHC_TABLE_CACHE: dict[tuple[str, int, int], dict[str, str]] = {}


def _clear_model_cache() -> int:
    with _CACHE_LOCK:
        count = len(_MODEL_CACHE)
        _MODEL_CACHE.clear()
        return count


def _reset_instance_model(instance: Any) -> None:
    instance._model = None


register_model_cache("spearmint", _clear_model_cache)


def _parse_safetensors_header(
    resolved: Path,
    dtype_map: dict[str, tuple[Any, int]],
    *,
    require_known_dtypes: bool,
) -> tuple[int, list[tuple[str, Any, list[int], int, int]]]:
    file_size = resolved.stat().st_size
    if file_size < 8:
        raise ValueError(f"Truncated safetensors file ({file_size} bytes): {resolved}")

    with resolved.open("rb") as handle:
        header_len = struct.unpack("<Q", handle.read(8))[0]
        if header_len == 0 or header_len > file_size - 8:
            raise ValueError(
                f"Invalid safetensors header length {header_len} for "
                f"{file_size}-byte file: {resolved}"
            )
        header_raw = handle.read(header_len)

    try:
        header = json.loads(header_raw.decode("utf-8"))
    except (UnicodeDecodeError, json.JSONDecodeError) as exc:
        raise ValueError(f"Corrupt safetensors JSON header in {resolved}: {exc}") from exc
    if not isinstance(header, dict):
        raise ValueError(f"Safetensors header must be a JSON object: {resolved}")

    data_start = 8 + header_len
    data_size = file_size - data_start
    entries: list[tuple[str, Any, list[int], int, int]] = []
    for name, meta in header.items():
        if name == "__metadata__":
            continue
        if not isinstance(meta, dict):
            raise ValueError(f"Invalid tensor entry {name!r} in {resolved}")
        dtype_code = meta.get("dtype")
        shape = meta.get("shape")
        offsets = meta.get("data_offsets")
        if not isinstance(shape, list) or any(
            isinstance(d, bool) or not isinstance(d, int) or d < 0 for d in shape
        ):
            raise ValueError(f"Invalid shape {shape!r} for {name!r}")
        if (
            not isinstance(offsets, list)
            or len(offsets) != 2
            or any(isinstance(o, bool) or not isinstance(o, int) for o in offsets)
        ):
            raise ValueError(f"Invalid data_offsets {offsets!r} for {name!r}")
        start, end = offsets
        if start < 0 or end < start or end > data_size:
            raise ValueError(
                f"Out-of-bounds data_offsets {offsets!r} for {name!r} "
                f"(payload {data_size} bytes)"
            )
        if dtype_code not in dtype_map:
            if require_known_dtypes:
                raise ValueError(
                    f"Unsupported safetensors dtype {dtype_code!r} for {name!r}"
                )
            continue
        torch_dtype, itemsize = dtype_map[dtype_code]
        numel = math.prod(shape) if shape else 1
        expected_bytes = numel * itemsize
        if end - start != expected_bytes:
            raise ValueError(
                f"Byte-length mismatch for {name!r}: expected "
                f"{expected_bytes}, got {end - start}"
            )
        entries.append((name, torch_dtype, shape, start, expected_bytes))
    return data_start, entries


def load_safetensors_state_dict(path: str | Path) -> dict[str, Any]:
    """Load a ``.safetensors`` file into a CPU PyTorch ``state_dict``.

    Uses ``safetensors.torch.load_file`` when installed, and otherwise parses
    the Safetensors binary format directly with Python's standard library
    (``struct``, ``json``) and ``torch.frombuffer`` with strict header and
    offset bounds checks. Corrupt or truncated files raise ``ValueError``
    consistently across both backends.

    Parameters
    ----------
    path : str or Path
        Path to a ``.safetensors`` checkpoint file.

    Returns
    -------
    dict of str to torch.Tensor
        Tensor mapping on CPU.
    """
    import torch

    resolved = Path(path).expanduser().resolve()
    if not resolved.is_file():
        raise FileNotFoundError(f"Safetensors checkpoint not found: {resolved}")

    try:
        st_torch = importlib.import_module("safetensors.torch")
        safetensors_load_file = getattr(st_torch, "load_file", None)
    except ImportError:
        safetensors_load_file = None

    dtype_map = {
        "F64": (torch.float64, 8),
        "F32": (torch.float32, 4),
        "F16": (torch.float16, 2),
        "BF16": (torch.bfloat16, 2),
        "I64": (torch.int64, 8),
        "I32": (torch.int32, 4),
        "I16": (torch.int16, 2),
        "I8": (torch.int8, 1),
        "U8": (torch.uint8, 1),
        "BOOL": (torch.bool, 1),
    }

    data_start, entries = _parse_safetensors_header(
        resolved,
        dtype_map,
        require_known_dtypes=safetensors_load_file is None,
    )

    if safetensors_load_file is not None:
        try:
            st_mod = importlib.import_module("safetensors")
            safetensor_error = getattr(st_mod, "SafetensorError", None)
        except ImportError:
            safetensor_error = None
        try:
            return dict(safetensors_load_file(str(resolved), device="cpu"))
        except Exception as exc:
            if safetensor_error is not None and isinstance(exc, safetensor_error):
                raise ValueError(
                    f"Corrupt safetensors file {resolved}: {exc}"
                ) from exc
            raise

    state_dict: dict[str, Any] = {}
    with resolved.open("rb") as handle:
        for name, torch_dtype, shape, start, expected_bytes in entries:
            if expected_bytes == 0:
                state_dict[name] = torch.empty(shape, dtype=torch_dtype)
            else:
                buf = bytearray(expected_bytes)
                handle.seek(data_start + start)
                n_read = handle.readinto(buf)
                if n_read != expected_bytes:
                    raise ValueError(
                        f"Short read for {name!r}: expected {expected_bytes}, got {n_read}"
                    )
                state_dict[name] = torch.frombuffer(buf, dtype=torch_dtype).reshape(shape)
    return state_dict


def normalize_spearmint_allele(allele: str) -> str:
    """Return canonical MHC class I allele name for SPEARMINT."""
    parsed = parse_allele(allele)
    if not parsed.is_class1:
        raise UnsupportedAllele(
            f"SPEARMINT requires MHC class I alleles, got {allele!r}"
        )
    return parsed.to_string()


def _validate_mhc_sequence(sequence: str, allele: str) -> str:
    cleaned = str(sequence).strip().upper()
    if len(cleaned) < 50:
        raise ValueError(
            f"SPEARMINT requires a full MHC class I heavy-chain sequence "
            f"(>= 50 residues, not a 34-aa pseudosequence) for {allele!r}, "
            f"got length {len(cleaned)}"
        )
    bad = set(cleaned) - _MHC_ALLOWED_AMINO_ACIDS
    if bad:
        raise ValueError(
            f"SPEARMINT MHC sequence for {allele!r} contains unsupported "
            f"character(s): {''.join(sorted(bad))}"
        )
    return cleaned


def _load_mhc_sequence_table(path: Path) -> dict[str, str]:
    resolved = path.expanduser().resolve()
    if not resolved.is_file():
        raise FileNotFoundError(f"SPEARMINT MHC sequence table not found: {resolved}")
    st = os.stat(resolved)
    cache_key = (str(resolved), st.st_mtime_ns, st.st_size)
    with _CACHE_LOCK:
        cached = _MHC_TABLE_CACHE.get(cache_key)
    if cached is not None:
        return cached

    table: dict[str, str] = {}
    with resolved.open(encoding="utf-8", newline="") as handle:
        sample = handle.read(4096)
        handle.seek(0)
        if "," in sample.splitlines()[0] if sample.splitlines() else False:
            reader = csv.reader(handle)
            header = next(reader, None)
            allele_col, seq_col = 0, 1
            if header is not None:
                lower = [col.strip().lower() for col in header]
                if "allele" in lower or any("seq" in col for col in lower):
                    allele_col = next(
                        (i for i, col in enumerate(lower) if "allele" in col), 0
                    )
                    seq_col = next(
                        (i for i, col in enumerate(lower) if "seq" in col), 1
                    )
                elif len(header) >= 2:
                    key = header[0].strip()
                    val = header[1].strip().upper()
                    if key and len(val) >= 50:
                        table[key] = val
            for row in reader:
                if len(row) <= max(allele_col, seq_col):
                    continue
                key = row[allele_col].strip()
                val = row[seq_col].strip().upper()
                if key and len(val) >= 50:
                    table[key] = val
        else:
            for line in handle:
                parts = line.strip().split()
                if len(parts) >= 2 and len(parts[1]) >= 50:
                    table[parts[0]] = parts[1].upper()

    if not table:
        raise ValueError(f"SPEARMINT MHC sequence table is empty: {resolved}")
    with _CACHE_LOCK:
        _MHC_TABLE_CACHE[cache_key] = table
    return table


def _mhcseqs_class1_full_sequence(canonical_allele: str) -> str | None:
    """Resolve full (precursor preferred, else mature) MHC-I sequence via ``mhcseqs``."""
    _mhcseqs_mod, catalog = load_mhcseqs_catalog()
    if catalog is None:
        return None
    record = catalog.get(canonical_allele)
    if record is None:
        return None
    if not is_complete_mhcseqs_record(record, expected_class="I"):
        return None
    for attr in ("full_sequence", "sequence", "mature_sequence"):
        raw = getattr(record, attr, None)
        if isinstance(raw, str):
            cleaned = raw.strip().upper()
            if len(cleaned) >= 50 and set(cleaned).issubset(_MHC_ALLOWED_AMINO_ACIDS):
                return cleaned
    return None


def resolve_spearmint_mhc_sequence(
        allele: str,
        *,
        mhc_sequences: Mapping[str, str] | None = None,
        mhc_sequence_path: str | Path | None = None,
        bundle_dir: str | Path | None = None) -> tuple[str, str]:
    """Resolve ``(canonical_allele, full_mhc_sequence)`` for SPEARMINT.

    Lookup priority:
    1. Explicit *mhc_sequences* mapping (raw or canonical key).
    2. Explicit *mhc_sequence_path* CSV/TSV table.
    3. ``2field_hla_consensus_seqs.csv`` inside the fetched bundle directory.
    4. Installed ``mhcseqs`` catalog (supports non-human MHC class I alleles).
    5. Built-in :data:`CANONICAL_SPEARMINT_MHC_SEQUENCES` fallback.
    """
    canonical = normalize_spearmint_allele(allele)
    candidate_keys = (allele, canonical)

    if mhc_sequences is not None:
        for key in candidate_keys:
            if key in mhc_sequences:
                return canonical, _validate_mhc_sequence(mhc_sequences[key], canonical)

    if mhc_sequence_path is not None:
        table = _load_mhc_sequence_table(Path(mhc_sequence_path))
        for key in candidate_keys:
            if key in table:
                return canonical, _validate_mhc_sequence(table[key], canonical)

    if bundle_dir is not None:
        csv_path = Path(bundle_dir) / "2field_hla_consensus_seqs.csv"
        if csv_path.is_file():
            table = _load_mhc_sequence_table(csv_path)
            for key in candidate_keys:
                if key in table:
                    return canonical, _validate_mhc_sequence(table[key], canonical)

    mhcseqs_seq = _mhcseqs_class1_full_sequence(canonical)
    if mhcseqs_seq is not None:
        return canonical, _validate_mhc_sequence(mhcseqs_seq, canonical)

    for key in candidate_keys:
        if key in CANONICAL_SPEARMINT_MHC_SEQUENCES:
            return canonical, CANONICAL_SPEARMINT_MHC_SEQUENCES[key]

    raise UnsupportedAllele(
        f"SPEARMINT could not resolve a full MHC class I sequence for {canonical!r}. "
        "Run `mhctools fetch spearmint` for the 13,040-allele HLA consensus table, "
        "install `mhcseqs` for non-human MHC class I alleles, or pass "
        "mhc_sequences={allele: full_sequence}."
    )


def _find_checkpoint_files(root: Path) -> tuple[Path, Path, Path | None]:
    config_path = root / "config.json"
    sf_path = root / "model.safetensors"
    bin_path = root / "pytorch_model.bin"
    weights_path = sf_path if sf_path.is_file() else (bin_path if bin_path.is_file() else None)
    if not config_path.is_file() or weights_path is None:
        raise FileNotFoundError(
            f"SPEARMINT directory {root} must contain config.json and "
            "model.safetensors (or pytorch_model.bin)"
        )
    csv_path = root / "2field_hla_consensus_seqs.csv"
    return config_path, weights_path, (csv_path if csv_path.is_file() else None)


def resolve_spearmint_home(
        *,
        spearmint_path: str | Path | None = None,
        data_dir: str | Path | None = None,
        stage: int = 3) -> tuple[Path, Path, Path, Path | None, ModelIdentity]:
    """Locate SPEARMINT (Stage 3) or MINT Stage 2 checkpoint files and provenance."""
    if stage not in SPEARMINT_VALID_STAGES:
        raise ValueError(f"stage must be one of {SPEARMINT_VALID_STAGES}, got {stage!r}")
    artifact_name = "spearmint" if stage == 3 else "spearmint-stage2"
    env_var = SPEARMINT_HOME_ENV if stage == 3 else SPEARMINT_STAGE2_HOME_ENV
    default_rev = SPEARMINT_S3 if stage == 3 else SPEARMINT_S2

    override = spearmint_path or os.getenv(env_var)
    if override is not None:
        resolved = Path(override).expanduser().resolve()
        if not resolved.is_dir():
            raise FileNotFoundError(
                f"SPEARMINT directory not found: {resolved}. Pass a directory "
                f"containing config.json and model.safetensors, or run "
                f"`mhctools fetch {artifact_name}`."
            )
        config_path, weights_path, csv_path = _find_checkpoint_files(resolved)
        identity = ModelIdentity(
            model_name=artifact_name,
            software_version=default_rev,
            weights_version="local",
            weights_sha256=sha256_file(weights_path),
        )
        return resolved, config_path, weights_path, csv_path, identity

    status = artifact_status(artifact_name, data_dir=data_dir)
    if status.status != "ready":
        raise FileNotFoundError(
            f"{artifact_name} weights are not installed: {status.detail}\n"
            f"Run `mhctools fetch {artifact_name}` or set {env_var}."
        )
    bundle_dir = Path(status.path)
    config_path, weights_path, csv_path = _find_checkpoint_files(bundle_dir)
    spec = BUNDLES[artifact_name]
    identity = ModelIdentity(
        model_name=artifact_name,
        software_version=spec.revision,
        weights_version=spec.revision,
        weights_sha256=spec.weights_sha256,
    )
    return bundle_dir, config_path, weights_path, csv_path, identity


def _encode_esm_array(seq: str) -> np.ndarray:
    body = _ESM_ASCII_LUT[np.frombuffer(seq.encode("ascii"), dtype=np.uint8)]
    out = np.empty(body.shape[0] + 2, dtype=np.int64)
    out[0] = _ESM_CLS_IDX
    out[1:-1] = body
    out[-1] = _ESM_EOS_IDX
    return out


def _encode_esm_sequence(seq: str) -> list[int]:
    return _encode_esm_array(seq).tolist()


def _create_spearmint_module(torch_mod: Any, config: Mapping[str, Any], stage: int) -> Any:
    """Build exact MIT-licensed MINT/SPEARMINT PyTorch module without transformers."""
    nn = torch_mod.nn
    F = torch_mod.nn.functional

    def _gelu(x):
        return x * 0.5 * (1.0 + torch_mod.erf(x / math.sqrt(2.0)))

    def _rotate_half(x):
        x1, x2 = x.chunk(2, dim=-1)
        return torch_mod.cat((-x2, x1), dim=-1)

    class _RotaryEmbedding(nn.Module):
        def __init__(self, dim: int):
            super().__init__()
            inv_freq = 1.0 / (10000 ** (torch_mod.arange(0, dim, 2).float() / dim))
            self.register_buffer("inv_freq", inv_freq)
            self._seq_len_cached: int | None = None
            self._cos_cached: Any = None
            self._sin_cached: Any = None

        def _tables(self, x):
            seq_len = x.shape[-2]
            if (
                seq_len != self._seq_len_cached
                or self._cos_cached is None
                or self._cos_cached.device != x.device
                or self._cos_cached.dtype != x.dtype
            ):
                self._seq_len_cached = seq_len
                t = torch_mod.arange(seq_len, device=x.device).type_as(self.inv_freq)
                freqs = torch_mod.einsum("i,j->ij", t, self.inv_freq)
                emb = torch_mod.cat((freqs, freqs), dim=-1).to(x.device)
                self._cos_cached = emb.cos()[None, :, :].to(x.dtype)
                self._sin_cached = emb.sin()[None, :, :].to(x.dtype)
            return self._cos_cached, self._sin_cached

        def forward(self, q, k):
            cos, sin = self._tables(k)
            c = cos[:, :q.shape[-2], :]
            s = sin[:, :q.shape[-2], :]
            q_rot = (q * c) + (_rotate_half(q) * s)
            k_rot = (k * c) + (_rotate_half(k) * s)
            return q_rot, k_rot

    class _MultiheadAttention(nn.Module):
        def __init__(
            self,
            embed_dim: int,
            num_heads: int,
            *,
            use_rotary_embeddings: bool = False,
            no_proj: bool = False,
        ):
            super().__init__()
            self.embed_dim = embed_dim
            self.num_heads = num_heads
            self.head_dim = embed_dim // num_heads
            if self.head_dim * num_heads != embed_dim:
                raise ValueError(
                    f"embed_dim ({embed_dim}) must be divisible by num_heads ({num_heads})"
                )
            self.scaling = self.head_dim ** -0.5
            self.k_proj = nn.Linear(embed_dim, embed_dim, bias=True)
            self.v_proj = nn.Linear(embed_dim, embed_dim, bias=True)
            self.q_proj = nn.Linear(embed_dim, embed_dim, bias=True)
            self.out_proj = None if no_proj else nn.Linear(embed_dim, embed_dim, bias=True)
            self.rot_emb = _RotaryEmbedding(self.head_dim) if use_rotary_embeddings else None

        def forward(self, query, key, value, key_padding_mask=None, before_softmax=False):
            tgt_len, bsz, embed_dim = query.size()
            q = self.q_proj(query) * self.scaling
            k = self.k_proj(key)
            v = self.v_proj(value)

            q = q.contiguous().view(tgt_len, bsz * self.num_heads, self.head_dim).transpose(0, 1)
            k = k.contiguous().view(-1, bsz * self.num_heads, self.head_dim).transpose(0, 1)
            v = v.contiguous().view(-1, bsz * self.num_heads, self.head_dim).transpose(0, 1)

            if self.rot_emb is not None:
                q, k = self.rot_emb(q, k)

            src_len = k.size(1)
            attn_weights = torch_mod.bmm(q, k.transpose(1, 2))
            if key_padding_mask is not None:
                attn_weights = attn_weights.view(bsz, self.num_heads, tgt_len, src_len)
                attn_weights = attn_weights.masked_fill(
                    key_padding_mask.unsqueeze(1).unsqueeze(2).to(torch_mod.bool),
                    float("-inf"),
                )
                attn_weights = attn_weights.view(bsz * self.num_heads, tgt_len, src_len)

            if before_softmax:
                return (
                    attn_weights.view(bsz, self.num_heads, tgt_len, src_len),
                    v.view(bsz, self.num_heads, src_len, self.head_dim),
                )

            attn_probs = F.softmax(attn_weights, dim=-1, dtype=torch_mod.float32).type_as(
                attn_weights
            )
            attn = torch_mod.bmm(attn_probs, v)
            attn = attn.transpose(0, 1).contiguous().view(tgt_len, bsz, embed_dim)
            assert self.out_proj is not None
            return self.out_proj(attn)

    class _TransformerLayer(nn.Module):
        def __init__(
            self,
            embed_dim: int,
            ffn_embed_dim: int,
            attention_heads: int,
            *,
            use_multimer: bool = True,
        ):
            super().__init__()
            self.use_multimer = use_multimer
            self.self_attn = _MultiheadAttention(
                embed_dim, attention_heads, use_rotary_embeddings=True, no_proj=False
            )
            if use_multimer:
                self.multimer_attn = _MultiheadAttention(
                    embed_dim, attention_heads, use_rotary_embeddings=False, no_proj=True
                )
            self.self_attn_layer_norm = nn.LayerNorm(embed_dim)
            self.fc1 = nn.Linear(embed_dim, ffn_embed_dim)
            self.fc2 = nn.Linear(ffn_embed_dim, embed_dim)
            self.final_layer_norm = nn.LayerNorm(embed_dim)

        def forward(self, x, self_attn_mask=None, self_attn_padding_mask=None):
            residual = x
            x = self.self_attn_layer_norm(x)
            if self.use_multimer:
                assert self_attn_mask is not None
                self_attn, self_v = self.self_attn(
                    x, x, x, key_padding_mask=self_attn_padding_mask, before_softmax=True
                )
                multimer_attn, multimer_v = self.multimer_attn(
                    x, x, x, key_padding_mask=self_attn_padding_mask, before_softmax=True
                )
                mask_4d = self_attn_mask.unsqueeze(1)
                attn_weights = torch_mod.where(mask_4d, multimer_attn, self_attn)
                attn_probs = F.softmax(attn_weights, dim=-1, dtype=torch_mod.float32).type_as(
                    attn_weights
                )
                self_attn_probs = attn_probs.masked_fill(mask_4d, 0.0)
                multimer_attn_probs = attn_probs.masked_fill(~mask_4d, 0.0)
                attn_out = torch_mod.matmul(self_attn_probs, self_v) + torch_mod.matmul(
                    multimer_attn_probs, multimer_v
                )
                attn_out = attn_out.transpose(1, 2).contiguous()
                attn_out = attn_out.view(*attn_out.shape[:2], -1)
                assert self.self_attn.out_proj is not None
                x = self.self_attn.out_proj(attn_out).transpose(0, 1).contiguous()
            else:
                x = self.self_attn(x, x, x, key_padding_mask=self_attn_padding_mask)
            x = residual + x

            residual = x
            x = self.final_layer_norm(x)
            x = _gelu(self.fc1(x))
            x = self.fc2(x)
            return residual + x

    class _ESM2Backbone(nn.Module):
        def __init__(
            self,
            num_layers: int,
            embed_dim: int,
            attention_heads: int,
            token_dropout: bool,
            use_multimer: bool,
        ):
            super().__init__()
            self.num_layers = num_layers
            self.embed_dim = embed_dim
            self.token_dropout = token_dropout
            self.use_multimer = use_multimer
            self.embed_tokens = nn.Embedding(
                len(_ESM_ALL_TOKS), embed_dim, padding_idx=_ESM_PAD_IDX
            )
            self.layers = nn.ModuleList(
                [
                    _TransformerLayer(
                        embed_dim,
                        4 * embed_dim,
                        attention_heads,
                        use_multimer=use_multimer,
                    )
                    for _ in range(num_layers)
                ]
            )
            self.emb_layer_norm_after = nn.LayerNorm(embed_dim)

        def forward(self, tokens, chain_ids):
            padding_mask = tokens.eq(_ESM_PAD_IDX)
            self_attn_mask = (
                ~torch_mod.eq(chain_ids.unsqueeze(-1), chain_ids.unsqueeze(-2))
                if self.use_multimer
                else None
            )
            x = self.embed_tokens(tokens)
            if self.token_dropout:
                x = x.masked_fill((tokens == _ESM_MASK_IDX).unsqueeze(-1), 0.0)
                mask_ratio_train = 0.15 * 0.8
                src_lengths = (~padding_mask).sum(-1)
                mask_ratio_observed = (
                    (tokens == _ESM_MASK_IDX).sum(-1).to(x.dtype) / src_lengths
                )
                x = x * (1.0 - mask_ratio_train) / (1.0 - mask_ratio_observed)[:, None, None]

            x = x * (1.0 - padding_mask.unsqueeze(-1).type_as(x))
            x = x.transpose(0, 1)
            layer_padding_mask = padding_mask if padding_mask.any() else None
            for layer in self.layers:
                x = layer(
                    x,
                    self_attn_mask=self_attn_mask,
                    self_attn_padding_mask=layer_padding_mask,
                )
            x = self.emb_layer_norm_after(x)
            return x.transpose(0, 1)

    num_layers = int(config.get("num_layers", 33))
    embed_dim = int(config.get("embed_dim", 1280))
    attention_heads = int(config.get("attention_heads", 20))
    token_dropout = bool(config.get("token_dropout", True))
    use_multimer = bool(config.get("use_multimer", True))
    hidden_dim = int(config.get("hidden_dim", 512))
    dropout = float(config.get("dropout", 0.0))

    if stage == 3:
        num_assays = int(config.get("num_assays", len(SPEARMINT_ASSAY_TYPES)))
        assay_emb_dim = int(config.get("assay_emb_dim", 32))
        temp_emb_dim = int(config.get("temp_emb_dim", 8))
        film_hidden_dim = int(config.get("film_hidden_dim", 512))

        class _SpearmintStage3(nn.Module):
            def __init__(self):
                super().__init__()
                self.esm = _ESM2Backbone(
                    num_layers, embed_dim, attention_heads, token_dropout, use_multimer
                )
                self.project = nn.Sequential(
                    nn.Linear(embed_dim, hidden_dim),
                    nn.ReLU(),
                )
                self.assay_emb = nn.Embedding(num_assays, assay_emb_dim)
                self.temp_linear = nn.Linear(1, temp_emb_dim)
                self.film_mlp = nn.Sequential(
                    nn.Linear(assay_emb_dim + temp_emb_dim + hidden_dim, film_hidden_dim),
                    nn.ReLU(),
                    nn.Linear(film_hidden_dim, 2 * hidden_dim),
                )
                self.drop = nn.Dropout(dropout) if dropout > 0 else nn.Identity()
                self.readout = nn.Linear(hidden_dim, 1)
                self._hidden_dim = hidden_dim

            def forward(self, chains, chain_ids, assay_idxs, temp_floats):
                mask = (
                    (~chains.eq(_ESM_CLS_IDX))
                    & (~chains.eq(_ESM_EOS_IDX))
                    & (~chains.eq(_ESM_PAD_IDX))
                )
                chain_out = self.esm(chains, chain_ids)
                masked = chain_out * mask.unsqueeze(-1).type_as(chain_out)
                r = (
                    masked.sum(dim=1, dtype=torch_mod.float32)
                    / mask.sum(dim=1, keepdim=True).float().clamp(min=1.0)
                ).to(chain_out.dtype)
                h = self.project(r)
                e_a = self.assay_emb(assay_idxs)
                e_t = self.temp_linear(temp_floats.to(dtype=h.dtype).unsqueeze(-1))
                u = torch_mod.cat([e_a, e_t, h], dim=-1)
                film_out = self.film_mlp(u)
                gamma = film_out[:, :self._hidden_dim]
                beta = film_out[:, self._hidden_dim:]
                h_mod = gamma * h + beta
                return self.readout(self.drop(h_mod)).squeeze(-1)

        return _SpearmintStage3()

    output_size = int(config.get("output_size", 1))
    sigmoid_output = bool(config.get("sigmoid_output", False))

    class _MintStage2(nn.Module):
        def __init__(self):
            super().__init__()
            self.model = _ESM2Backbone(
                num_layers, embed_dim, attention_heads, token_dropout, use_multimer
            )
            self.project = nn.Sequential(
                nn.Linear(embed_dim, hidden_dim),
                nn.ReLU(),
                nn.Dropout(dropout),
                nn.Linear(hidden_dim, output_size),
            )
            self.sigmoid_output = sigmoid_output

        def forward(self, chains, chain_ids, assay_idxs=None, temp_floats=None):
            mask = (
                (~chains.eq(_ESM_CLS_IDX))
                & (~chains.eq(_ESM_EOS_IDX))
                & (~chains.eq(_ESM_PAD_IDX))
            )
            chain_out = self.model(chains, chain_ids)
            masked = chain_out * mask.unsqueeze(-1).type_as(chain_out)
            r = (
                masked.sum(dim=1, dtype=torch_mod.float32)
                / mask.sum(dim=1, keepdim=True).float().clamp(min=1.0)
            ).to(chain_out.dtype)
            out = self.project(r)
            if self.sigmoid_output:
                out = torch_mod.sigmoid(out)
            return out.squeeze(-1)

    return _MintStage2()


@dataclass(frozen=True)
class SPEARMINTResult:
    """Detailed SPEARMINT output bundling canonical results and native log1p table."""

    peptide_results: list[PeptideResult]
    table: pd.DataFrame
    model_identity: ModelIdentity


class SPEARMINT(NewModelPredictorMixin):
    """SPEARMINT / MINT Stage 2 MHC class I complex stability predictor.

    Predicts peptide-MHC class I dissociation half-life (hours) from full
    MHC class I heavy-chain sequences and 8-15 residue peptides using a
    multimer-aware ESM2-650M backbone with FiLM assay/temperature conditioning.

    Parameters
    ----------
    alleles : str or iterable of str
        MHC class I alleles (e.g. ``["HLA-A*02:01", "HLA-B*07:02"]``).
    assay : {"SPA", "Purified_Fluor", "Cellular_Fluor", "Other"}, default "SPA"
        Assay modality for Stage 3 FiLM conditioning.
    temperature_c : float, default 37.0
        Assay temperature in Celsius for Stage 3 FiLM conditioning.
    stage : {3, 2}, default 3
        ``3`` selects the flagship assay-conditioned SPEARMINT model
        (``dkarthikeyan1/spearmint``); ``2`` selects the SPA 37 °C Stage 2
        transfer checkpoint (``dkarthikeyan1/mint-stage2-stability``).
    spearmint_path : str or Path, optional
        Local directory containing ``config.json`` and ``model.safetensors``
        (or ``pytorch_model.bin``). Defaults to ``SPEARMINT_HOME`` (or
        ``SPEARMINT_STAGE2_HOME`` for ``stage=2``), then the managed
        ``mhctools fetch spearmint`` bundle.
    data_dir : str or Path, optional
        Override the mhctools managed artifact cache directory.
    mhc_sequences : mapping of str to str, optional
        Explicit allele -> full MHC-I heavy-chain sequence overrides.
    mhc_sequence_path : str or Path, optional
        Optional CSV/TSV allele -> full MHC-I sequence table.
    device : str, default "auto"
        PyTorch device (``"auto"``, ``"cpu"``, ``"mps"``, ``"cuda"``, ``"cuda:0"``).
    num_workers : int or "auto", default "auto"
        Number of GPU devices for data-parallel sharding (or ``"auto"``).
    batch_size : int or "auto", default "auto"
        Inference batch size (or ``"auto"`` from hardware profile).
    dtype : {"float32", "float16", "bfloat16"}, default "float32"
        Model weight storage dtype.
    precision : {"fp32", "bf16", "fp16", "auto"}, optional
        Inference autocast precision. When ``None``, honors
        ``$MHCTOOLS_PRECISION`` if set; otherwise defaults to ``"auto"`` on
        CUDA (using native bfloat16 on Ampere/Ada/Hopper and float16 on
        Volta/Turing Tensor Core GPUs such as T4) and ``"fp32"`` on CPU/MPS
        or when a non-float32 ``dtype`` was explicitly requested.
    rank_calibrator : RankCalibrator or False or None, optional
        Optional :class:`~mhctools.RankCalibrator` to populate
        ``Prediction.percentile_rank``.
    default_peptide_lengths : iterable of int, default (8, 9, 10, 11, 12)
        Default peptide lengths used by :meth:`predict_proteins`.
    """

    default_peptide_lengths: tuple[int, ...] = (8, 9, 10, 11, 12)
    min_peptide_length = SPEARMINT_MIN_PEPTIDE_LENGTH
    max_peptide_length = SPEARMINT_MAX_PEPTIDE_LENGTH
    mhc_class = "I"
    uses_flanking_sequences = False

    @classmethod
    def capabilities(cls) -> PredictorCapabilities:
        """Return PyTorch hardware capabilities for SPEARMINT (815M-param ESM2)."""
        return PredictorCapabilities(
            supported_backends=("cuda", "mps", "cpu"),
            supports_multi_gpu=True,
            min_vram_bytes=4 * GIB,
            host_ram_per_worker_bytes=6 * GIB,
            default_batch_size_by_backend=(("cuda", 32), ("mps", 8), ("cpu", 4)),
            multi_gpu_min_workload=32,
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
    def fetch(cls, version=None, data_dir=None, *, stage: int = 3):
        """Download and verify pinned SPEARMINT (or Stage 2) weights."""
        from .artifacts import fetch

        if stage not in SPEARMINT_VALID_STAGES:
            raise ValueError(
                f"stage must be one of {SPEARMINT_VALID_STAGES}, got {stage!r}"
            )
        name = "spearmint" if stage == 3 else "spearmint-stage2"
        return fetch(name, version=version, data_dir=data_dir)

    def __init__(
            self,
            alleles: str | Iterable[str],
            *,
            assay: str = SPEARMINT_DEFAULT_ASSAY,
            temperature_c: float = SPEARMINT_DEFAULT_TEMPERATURE_C,
            stage: int = 3,
            spearmint_path: str | Path | None = None,
            data_dir: str | Path | None = None,
            mhc_sequences: Mapping[str, str] | None = None,
            mhc_sequence_path: str | Path | None = None,
            device: str = "auto",
            num_workers: int | Literal["auto"] = "auto",
            batch_size: int | Literal["auto"] = "auto",
            dtype: str = "float32",
            precision: str | None = None,
            rank_calibrator: RankCalibrator | bool | None = None,
            default_peptide_lengths: Iterable[int] | None = None) -> None:
        alleles_list = split_allele_inputs(alleles)
        if not alleles_list:
            raise ValueError("SPEARMINT requires at least one MHC class I allele")
        if isinstance(stage, bool) or stage not in SPEARMINT_VALID_STAGES:
            raise ValueError(
                f"stage must be one of {SPEARMINT_VALID_STAGES}, got {stage!r}"
            )
        if assay not in SPEARMINT_ASSAY_TYPES:
            raise ValueError(
                f"assay must be one of {SPEARMINT_ASSAY_TYPES}, got {assay!r}"
            )
        if isinstance(temperature_c, bool) or not isinstance(temperature_c, Real):
            raise ValueError(
                f"temperature_c must be a finite real number, got {temperature_c!r}"
            )
        temp_val = float(temperature_c)
        if not math.isfinite(temp_val):
            raise ValueError(
                f"temperature_c must be finite, got {temperature_c!r}"
            )
        if stage == 2 and (assay != SPEARMINT_DEFAULT_ASSAY or temp_val != SPEARMINT_DEFAULT_TEMPERATURE_C):
            raise ValueError(
                "SPEARMINT Stage 2 is calibrated strictly to SPA at 37.0 C; "
                "use stage=3 for assay/temperature conditioning."
            )
        if dtype not in SPEARMINT_VALID_DTYPES:
            raise ValueError(
                f"dtype must be one of {SPEARMINT_VALID_DTYPES}, got {dtype!r}"
            )
        if (
            rank_calibrator is not None
            and rank_calibrator is not False
            and not isinstance(rank_calibrator, RankCalibrator)
        ):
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

        if default_peptide_lengths is not None:
            self.default_peptide_lengths = tuple(default_peptide_lengths)

        self.stage = int(stage)
        self.assay = assay
        self.temperature_c = temp_val
        self.dtype = dtype
        if precision is not None:
            self.precision = resolve_precision(precision)
        elif dtype != "float32":
            self.precision = "fp32"
        elif os.environ.get("MHCTOOLS_PRECISION", "").strip():
            self.precision = resolve_precision(None)
        elif plan.device.startswith("cuda"):
            self.precision = "auto"
        else:
            self.precision = "fp32"
        self._requested_device = device
        self._requested_num_workers = num_workers
        self.execution_plan = plan
        self.device = plan.device
        self.num_workers = plan.num_workers
        self.batch_size: int = plan.batch_size
        self.data_dir = data_dir
        self._mhc_sequences = dict(mhc_sequences) if mhc_sequences is not None else None
        self._mhc_sequence_path = mhc_sequence_path
        self.rank_calibrator = (
            rank_calibrator if isinstance(rank_calibrator, RankCalibrator) else None
        )

        (
            self.spearmint_home,
            self._config_path,
            self._weights_path,
            self._bundle_mhc_csv,
            self.model_identity,
        ) = resolve_spearmint_home(
            spearmint_path=spearmint_path,
            data_dir=data_dir,
            stage=self.stage,
        )
        self.predictor_version = self.model_identity.weights_version

        deduped: dict[str, str] = {}
        for allele in alleles_list:
            canonical, full_seq = resolve_spearmint_mhc_sequence(
                allele,
                mhc_sequences=self._mhc_sequences,
                mhc_sequence_path=self._mhc_sequence_path,
                bundle_dir=self.spearmint_home,
            )
            deduped.setdefault(canonical, full_seq)
        self.alleles = list(deduped)
        self._allele_sequences = deduped
        self._torch: Any = None
        self._model: Any = None
        self.last_qc: pd.DataFrame | None = None

    @property
    def prediction_method_name(self) -> str:
        return "spearmint" if self.stage == 3 else "spearmint-stage2"

    def _default_pred_kind(self) -> str:
        return Kind.pMHC_stability

    def kind_support(self):
        return self.class_kind_support()

    def __str__(self) -> str:
        loaded = "loaded" if self._model is not None else "not loaded"
        return (
            f"SPEARMINT(stage={self.stage}, assay={self.assay!r}, "
            f"temperature_c={self.temperature_c:g}, alleles={self.alleles}, {loaded})"
        )

    def _load_model_for_device(self, device_str: str) -> tuple[Any, Any]:
        if device_str == self.device and self._model is not None and self._torch is not None:
            return self._torch, self._model
        import torch

        try:
            target_device = torch.device(device_str)
        except (RuntimeError, TypeError, ValueError) as exc:
            raise ValueError(f"Invalid PyTorch device {device_str!r}: {exc}") from exc

        dtype_lookup = {
            "float32": torch.float32,
            "float16": torch.float16,
            "bfloat16": torch.bfloat16,
        }
        target_dtype = dtype_lookup[self.dtype]

        cache_key = (
            os.path.realpath(self._config_path),
            os.path.realpath(self._weights_path),
            self.stage,
            str(target_device),
            self.dtype,
        )
        with _CACHE_LOCK:
            cached = _MODEL_CACHE.get(cache_key)
        if cached is None:
            config = json.loads(self._config_path.read_text(encoding="utf-8"))
            model = _create_spearmint_module(torch, config, stage=self.stage)
            if self._weights_path.suffix == ".safetensors":
                raw_sd = load_safetensors_state_dict(self._weights_path)
            else:
                raw_sd = torch.load(
                    self._weights_path, map_location="cpu", weights_only=True
                )
            filtered_sd = {
                k: v
                for k, v in raw_sd.items()
                if not k.startswith(("esm.lm_head.", "model.lm_head."))
            }
            model.load_state_dict(filtered_sd, strict=True)
            model.eval()
            model = model.to(device=target_device, dtype=target_dtype)
            with _CACHE_LOCK:
                cached = _MODEL_CACHE.setdefault(cache_key, model)
        self._torch = torch
        return torch, cached

    def _ensure_loaded(self) -> None:
        if self._model is not None and self._torch is not None:
            return
        torch_mod, model = self._load_model_for_device(self.device)
        self._torch = torch_mod
        self._model = model
        track_loaded_instance(self, _reset_instance_model)

    def _validate_peptide(self, peptide: str, index: int) -> str:
        if (
            len(peptide) < SPEARMINT_MIN_PEPTIDE_LENGTH
            or len(peptide) > SPEARMINT_MAX_PEPTIDE_LENGTH
        ):
            raise ValueError(
                f"SPEARMINT supports peptide lengths {SPEARMINT_MIN_PEPTIDE_LENGTH}-"
                f"{SPEARMINT_MAX_PEPTIDE_LENGTH}, got {len(peptide)}-mer {peptide!r}"
            )
        bad = set(peptide) - _STANDARD_AMINO_ACIDS
        if bad:
            raise UnsupportedResidueError(
                f"SPEARMINT peptide {peptide!r} contains unsupported residue(s): "
                f"{''.join(sorted(bad))}",
                peptides=(peptide,),
                residues=bad,
                input_indices=(index,),
                field="peptide",
                predictor_name="SPEARMINT",
            )
        return peptide

    def _score_unique_pairs_on_device(
            self,
            unique_keys: list[tuple[str, str]],
            device_str: str) -> list[float]:
        torch, model = self._load_model_for_device(device_str)
        target_device = next(model.parameters()).device
        assay_idx = _ASSAY_TO_IDX[self.assay]
        mhc_tok_cache: dict[str, np.ndarray] = {}
        raw_logits: list[float] = []
        total_pairs = len(unique_keys)
        log_progress = total_pairs >= _PROGRESS_LOG_MIN_PAIRS
        t_start = time.monotonic()
        last_log_t = t_start
        next_pct_milestone = 10

        with torch.inference_mode(), inference_autocast(
            torch,
            target_device,
            getattr(self, "precision", "fp32"),
            fp16_fallback=True,
        ):
            for start in range(0, total_pairs, self.batch_size):
                chunk = unique_keys[start:start + self.batch_size]
                encoded_pairs: list[tuple[np.ndarray, np.ndarray]] = []
                max_len = 0
                for pep, mhc_seq in chunk:
                    pep_arr = _encode_esm_array(pep)
                    mhc_arr = mhc_tok_cache.get(mhc_seq)
                    if mhc_arr is None:
                        mhc_arr = _encode_esm_array(mhc_seq)
                        mhc_tok_cache[mhc_seq] = mhc_arr
                    total = int(pep_arr.shape[0] + mhc_arr.shape[0])
                    if total > max_len:
                        max_len = total
                    encoded_pairs.append((pep_arr, mhc_arr))

                bsz = len(encoded_pairs)
                chains_np = np.full((bsz, max_len), _ESM_PAD_IDX, dtype=np.int64)
                chain_ids_np = np.zeros((bsz, max_len), dtype=np.int32)
                for i, (pep_arr, mhc_arr) in enumerate(encoded_pairs):
                    p_len = pep_arr.shape[0]
                    m_len = mhc_arr.shape[0]
                    chains_np[i, :p_len] = pep_arr
                    chains_np[i, p_len:p_len + m_len] = mhc_arr
                    chain_ids_np[i, p_len:p_len + m_len] = 1

                padded_chains = move_tensor_to_device(
                    torch.from_numpy(chains_np), target_device
                )
                padded_chain_ids = move_tensor_to_device(
                    torch.from_numpy(chain_ids_np), target_device
                )

                if self.stage == 3:
                    assay_t = torch.full((bsz,), assay_idx, dtype=torch.long, device=target_device)
                    temp_t = torch.full(
                        (bsz,), self.temperature_c, dtype=torch.float32, device=target_device
                    )
                    out = model(padded_chains, padded_chain_ids, assay_t, temp_t)
                else:
                    out = model(padded_chains, padded_chain_ids)

                values = out.float().cpu().reshape(-1).tolist()
                raw_logits.extend(float(v) for v in values)

                if log_progress:
                    done = len(raw_logits)
                    now = time.monotonic()
                    pct = (100.0 * done) / total_pairs
                    if (
                        done >= total_pairs
                        or pct >= next_pct_milestone
                        or (now - last_log_t) >= _PROGRESS_LOG_MIN_INTERVAL_S
                    ):
                        elapsed = max(now - t_start, 1e-6)
                        rate = done / elapsed
                        eta_s = (total_pairs - done) / rate if rate > 0 else 0.0
                        logger.info(
                            "SPEARMINT [%s]: %d/%d pairs (%.1f%%) — %.1f pairs/s, ETA %.0fs",
                            target_device,
                            done,
                            total_pairs,
                            pct,
                            rate,
                            eta_s,
                        )
                        last_log_t = now
                        while next_pct_milestone <= pct:
                            next_pct_milestone += 10
        return raw_logits

    def _score_unique_pairs(self, unique_keys: list[tuple[str, str]]) -> list[float]:
        """Run batched inference over unique ``(peptide, mhc_sequence)`` pairs."""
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
                    "peptide", "allele", "half_life_hours", "log1p_hours",
                    "percentile_rank", "assay", "temperature_c", "stage",
                ]
            )
            return [], empty_table

        requests: list[tuple[str, str, str]] = []
        allele_cache: dict[str, tuple[str, str]] = {}
        for idx, (peptide, allele) in enumerate(
            zip(peptide_list, allele_list, strict=True)
        ):
            clean_pep = self._validate_peptide(peptide, idx)
            if allele in self._allele_sequences:
                canonical = allele
                full_seq = self._allele_sequences[allele]
            elif allele in allele_cache:
                canonical, full_seq = allele_cache[allele]
            else:
                canonical, full_seq = resolve_spearmint_mhc_sequence(
                    allele,
                    mhc_sequences=self._mhc_sequences,
                    mhc_sequence_path=self._mhc_sequence_path,
                    bundle_dir=self.spearmint_home,
                )
                allele_cache[allele] = (canonical, full_seq)
            requests.append((clean_pep, canonical, full_seq))

        pair_keys = [(pep, seq) for pep, _, seq in requests]
        log1p_outputs = deduplicate_batch(pair_keys, self._score_unique_pairs)

        context = MeasurementContext(
            estimate_type="ml_predicted",
            analyte="peptide-MHC class I complex",
            unit="hours",
            transform="linear",
            score_semantics="predicted_pmhc_half_life_hours",
            detail=f"assay={self.assay};temperature_c={self.temperature_c:g}",
        )
        results: list[PeptideResult] = []
        rows: list[dict[str, Any]] = []
        for (pep, canonical, _), log1p_val in zip(requests, log1p_outputs, strict=True):
            hours = float(max(0.0, math.expm1(log1p_val)))
            rank: float | None = (
                self.rank_calibrator.percentile_rank(hours, allele=canonical)
                if self.rank_calibrator is not None
                else None
            )
            pred = Prediction(
                kind=Kind.pMHC_stability,
                peptide=pep,
                allele=canonical,
                score=hours,
                value=hours,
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
                "half_life_hours": hours,
                "log1p_hours": float(log1p_val),
                "percentile_rank": np.nan if rank is None else rank,
                "assay": self.assay,
                "temperature_c": self.temperature_c,
                "stage": self.stage,
            })

        table = pd.DataFrame(rows)
        self.last_qc = table[
            ["peptide", "allele", "half_life_hours", "log1p_hours", "assay", "temperature_c"]
        ].copy()
        return results, table

    def predict_pairs(self, peptides, alleles=None) -> list[PeptideResult]:
        """Predict pMHC-I half-life (hours) for explicit ``(peptide, allele)`` pairs."""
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
        """Predict pMHC-I half-life (hours) across all configured alleles."""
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

    def predict_detailed(self, peptides, alleles=None) -> SPEARMINTResult:
        """Return canonical :class:`PeptideResult` objects plus native ``log1p`` table."""
        if alleles is not None:
            results, table = self._predict_pairs_internal(peptides, alleles)
            return SPEARMINTResult(
                peptide_results=results,
                table=table,
                model_identity=self.model_identity,
            )
        peptide_list = self._normalize_peptides(peptides)
        if not peptide_list:
            _, empty_table = self._predict_pairs_internal([], [])
            return SPEARMINTResult(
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
        return SPEARMINTResult(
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


class SPEARMINT_Stage2(SPEARMINT):
    """MINT Stage 2 pMHC-I stability predictor (SPA 37 °C transfer model)."""

    @classmethod
    def fetch(cls, version=None, data_dir=None, *, stage: int = 2):
        return super().fetch(version=version, data_dir=data_dir, stage=stage)

    def __init__(
            self,
            alleles: str | Iterable[str],
            *,
            spearmint_path: str | Path | None = None,
            data_dir: str | Path | None = None,
            mhc_sequences: Mapping[str, str] | None = None,
            mhc_sequence_path: str | Path | None = None,
            device: str = "auto",
            num_workers: int | Literal["auto"] = "auto",
            batch_size: int | Literal["auto"] = "auto",
            dtype: str = "float32",
            precision: str | None = None,
            rank_calibrator: RankCalibrator | bool | None = None,
            default_peptide_lengths: Iterable[int] | None = None) -> None:
        super().__init__(
            alleles=alleles,
            assay=SPEARMINT_DEFAULT_ASSAY,
            temperature_c=SPEARMINT_DEFAULT_TEMPERATURE_C,
            stage=2,
            spearmint_path=spearmint_path,
            data_dir=data_dir,
            mhc_sequences=mhc_sequences,
            mhc_sequence_path=mhc_sequence_path,
            device=device,
            num_workers=num_workers,
            batch_size=batch_size,
            dtype=dtype,
            precision=precision,
            rank_calibrator=rank_calibrator,
            default_peptide_lengths=default_peptide_lengths,
        )
