# Copyright (c) 2026 Mount Sinai School of Medicine
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0

"""Pure-PyTorch wrapper for Graph-pMHC (Genentech, Briefings in Bioinformatics 2024).

Graph-pMHC (Thrift et al., *Briefings in Bioinformatics* 2024; Genentech) is a
flank-aware, structure-informed AttentiveFP graph neural network predicting
human HLA class II (HLA-DR, HLA-DP, HLA-DQ) antigen presentation and 9-mer
binding-core registers using AlphaFold2-multimer contact adjacency graphs.

Upstream (https://github.com/Genentech/gpmhc) requires legacy ``dgl==1.1.0``,
``fastai``, and CUDA-only execution. This wrapper implements the standard
published AttentiveFP message-passing equations (Xiong et al., *J. Med. Chem.*
2019) directly in PyTorch with no DGL or fastai dependency, running natively on
CPU, Apple Silicon MPS, and CUDA while loading the user's fetched upstream
``model_final.pth`` weights, ``json_input.json`` contact topology, and
``mhc_seq_df.csv`` allele sequences.

Licensing
---------
Graph-pMHC is distributed under the Genentech Non-Commercial Software License
Version 1.0. ``mhctools`` vendors none of its weights or data; acquire a pinned
snapshot via ``mhctools fetch graph-pmhc --accept-license`` (or set
``GRAPH_PMHC_HOME``).
"""

from __future__ import annotations

import csv
from dataclasses import dataclass
import json
import math
import os
from pathlib import Path
import pickle
import threading
from typing import Any

import numpy as np
import pandas as pd

from ._validation import (
    deduplicate_batch,
    normalize_flanks,
    normalize_pair_inputs,
    split_allele_inputs,
)
from .allele_normalization import parse_allele
from .artifacts import resolve_artifact_path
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
from mhcgnomes import Allele, Pair


GRAPH_PMHC_REVISION = "6af66200d94b5c86e7883d43c0155969f94c480e"
GRAPH_PMHC_MIN_PEPTIDE_LENGTH = 9
GRAPH_PMHC_MAX_PEPTIDE_LENGTH = 30
GRAPH_PMHC_FLANK_LENGTH = 5
GRAPH_PMHC_EMPTY_FLANK = "$"
GRAPH_PMHC_PAD_TOKEN = "*"

_STANDARD_AMINO_ACIDS = frozenset("ACDEFGHIKLMNPQRSTVWY")
_ALLOWED_FLANK_CHARS = _STANDARD_AMINO_ACIDS | {GRAPH_PMHC_EMPTY_FLANK}

# Exact character -> token index mapping matching Genentech/gpmhc fast_cat()
# plus tokenize()'s X -> L substitution.
_TOKEN_MAP = {
    "*": 0,
    "_": 0,
    "A": 1,
    "V": 2,
    "C": 3,
    "D": 4,
    "E": 5,
    "F": 6,
    "G": 7,
    "H": 8,
    "I": 9,
    "W": 10,
    "K": 11,
    "L": 12,
    "X": 12,
    "M": 13,
    "N": 14,
    "Y": 15,
    "P": 16,
    "Q": 17,
    "R": 18,
    "S": 19,
    "T": 20,
    "$": 21,
    "!": 22,
    "U": 21,
    "[": 27,
    "]": 29,
}
_GRAPH_PMHC_ASCII_LUT = np.zeros(256, dtype=np.uint8)
for _ch, _tok in _TOKEN_MAP.items():
    _GRAPH_PMHC_ASCII_LUT[ord(_ch)] = _tok
_GRAPH_PMHC_ASCII_LUT.setflags(write=False)

# Exact IMGT concatenation offsets used by Genentech/gpmhc/data.py.
_CONCAT_OFFSETS = (229, 229, 232)  # DR, DP, DQ

_CACHE_LOCK = threading.Lock()
_ASSETS_CACHE: dict[tuple[str, int, int], tuple[dict, dict[str, str], str]] = {}
_MODEL_CACHE: dict[tuple[str, str], object] = {}


def _clear_model_cache() -> int:
    with _CACHE_LOCK:
        count = len(_MODEL_CACHE)
        _MODEL_CACHE.clear()
        return count


def _reset_instance_model(instance: Any) -> None:
    instance._model = None


register_model_cache("graph_pmhc", _clear_model_cache)


@dataclass
class GraphPMHCResult:
    """Complete parsed output from one :class:`GraphPMHC` prediction call.

    ``table`` preserves the native presentation ``logit``, ``probability``,
    optional calibrated ``percentile_rank``, predicted 9-mer ``binding_core``,
    and zero-based ``core_start`` aligned with ``predictions``.
    """

    table: pd.DataFrame
    predictions: list[PeptideResult]


def format_graph_pmhc_flanks(
        n_flank: str = "",
        c_flank: str = "",
        *,
        peptide: str = "",
        input_index: int = 0) -> tuple[str, str]:
    """Slice and validate N- and C-terminal flanks for Graph-pMHC (1–5 chars).

    Empty or omitted flanks map to ``"$"``, matching upstream ``gpmhc/data.py``.
    """
    n_clean = (n_flank or "").strip().upper()
    c_clean = (c_flank or "").strip().upper()
    n_used = n_clean[-GRAPH_PMHC_FLANK_LENGTH:] if n_clean else GRAPH_PMHC_EMPTY_FLANK
    c_used = c_clean[:GRAPH_PMHC_FLANK_LENGTH] if c_clean else GRAPH_PMHC_EMPTY_FLANK

    bad_n = set(n_used) - _ALLOWED_FLANK_CHARS
    if bad_n:
        raise UnsupportedResidueError(
            "Graph-pMHC N-flank %r for peptide %r contains unsupported character(s): %s"
            % (n_flank, peptide, "".join(sorted(bad_n))),
            peptides=(peptide,) if peptide else (),
            residues=bad_n,
            input_indices=(input_index,),
            field="n_flank",
            predictor_name="GraphPMHC",
        )
    bad_c = set(c_used) - _ALLOWED_FLANK_CHARS
    if bad_c:
        raise UnsupportedResidueError(
            "Graph-pMHC C-flank %r for peptide %r contains unsupported character(s): %s"
            % (c_flank, peptide, "".join(sorted(bad_c))),
            peptides=(peptide,) if peptide else (),
            residues=bad_c,
            input_indices=(input_index,),
            field="c_flank",
            predictor_name="GraphPMHC",
        )
    return n_used, c_used


def _chain_lookup_keys(allele: Allele) -> tuple[str, ...]:
    gene = str(allele.gene_name).upper()
    fields = [str(f) for f in allele.allele_fields]
    if not fields or allele.mutations:
        raise UnsupportedAllele(f"Graph-pMHC has no spelling for {allele!r}")
    suffix = "".join(allele.annotations)
    full = f"{gene}*{':'.join(fields)}{suffix}"
    keys = [full]
    if len(fields) > 2:
        two_field = f"{gene}*{fields[0]}:{fields[1]}"
        if two_field not in keys:
            keys.append(two_field)
    return tuple(keys)


def normalize_graph_pmhc_allele(
        allele: str) -> tuple[str, int, tuple[str, ...], tuple[str, ...]]:
    """Parse a human HLA-DR/DP/DQ allele into ``(canonical, locus_idx, alpha_keys, beta_keys)``.

    ``locus_idx`` is ``0`` for DR, ``1`` for DP, and ``2`` for DQ.
    """
    parsed = parse_allele(allele)
    if not parsed.is_class2 or parsed.species_prefix != "HLA":
        raise UnsupportedAllele(
            f"Graph-pMHC supports human HLA class II (DR/DP/DQ) alleles only, got {allele!r}"
        )
    canonical = parsed.to_string()
    if isinstance(parsed, Allele):
        gene = str(parsed.gene_name).upper()
        if gene in ("DRB1", "DRB3", "DRB4", "DRB5"):
            return canonical, 0, ("DRA*01:01",), _chain_lookup_keys(parsed)
        raise UnsupportedAllele(
            f"Graph-pMHC requires an explicit alpha/beta pair for {allele!r}"
        )
    if not isinstance(parsed, Pair):
        raise UnsupportedAllele(
            f"Graph-pMHC requires an HLA-DR beta chain or alpha/beta pair, got {allele!r}"
        )
    alpha, beta = parsed.alpha, parsed.beta
    if alpha.species_prefix != "HLA" or beta.species_prefix != "HLA":
        raise UnsupportedAllele(
            f"Graph-pMHC supports human HLA class II alleles only, got {allele!r}"
        )
    a_gene = str(alpha.gene_name).upper()
    b_gene = str(beta.gene_name).upper()
    if a_gene in ("DRA", "DRA1") and b_gene in ("DRB1", "DRB3", "DRB4", "DRB5"):
        return canonical, 0, _chain_lookup_keys(alpha), _chain_lookup_keys(beta)
    if a_gene == "DPA1" and b_gene == "DPB1":
        return canonical, 1, _chain_lookup_keys(alpha), _chain_lookup_keys(beta)
    if a_gene == "DQA1" and b_gene == "DQB1":
        return canonical, 2, _chain_lookup_keys(alpha), _chain_lookup_keys(beta)
    raise UnsupportedAllele(
        f"Graph-pMHC supports HLA-DR, HLA-DP, and HLA-DQ pairs, got {allele!r}"
    )


def graph_pmhc_catalog(root: Path) -> tuple[dict, dict[str, str]]:
    """Read the sequence schema and allele table independently of the checkpoint."""
    json_path = root / "models" / "baseline_model" / "json_input.json"
    seq_path = root / "gpmhc" / "mhc_seq_df.csv"
    config = json.loads(json_path.read_text(encoding="utf-8"))
    full_seqs: dict[str, str] = {}
    with seq_path.open(newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            if row.get("mhc_class") == "II":
                name = (row.get("allele") or "").strip()
                seq = (row.get("full_sequence") or "").strip()
                if name and seq:
                    full_seqs[name] = seq
    if not full_seqs:
        raise ValueError(f"No class II sequences found in {seq_path}")
    return config, full_seqs


def _load_assets(root: Path) -> tuple[dict, dict[str, str], str]:
    json_path = root / "models" / "baseline_model" / "json_input.json"
    seq_path = root / "gpmhc" / "mhc_seq_df.csv"
    ckpt_path = root / "models" / "baseline_model" / "model_final.pth"
    for path in (json_path, seq_path, ckpt_path):
        if not path.is_file():
            raise FileNotFoundError(f"Graph-pMHC asset not found: {path}")

    real_root = os.path.realpath(root)
    st = os.stat(ckpt_path)
    cache_key = (real_root, st.st_mtime_ns, st.st_size)
    with _CACHE_LOCK:
        cached = _ASSETS_CACHE.get(cache_key)
    if cached is not None:
        return cached

    config, full_seqs = graph_pmhc_catalog(root)
    digest = sha256_file(ckpt_path)
    result = (config, full_seqs, digest)
    with _CACHE_LOCK:
        return _ASSETS_CACHE.setdefault(cache_key, result)


def _resolve_chain_sequence(keys: tuple[str, ...], full_seqs: dict[str, str], label: str) -> str:
    for key in keys:
        seq = full_seqs.get(key)
        if seq:
            return seq
    raise UnsupportedAllele(
        f"Allele chain {label!r} ({', '.join(keys)}) is not in Graph-pMHC's mhc_seq_df.csv"
    )


def _build_pseudosequence(
        locus_idx: int,
        alpha_keys: tuple[str, ...],
        beta_keys: tuple[str, ...],
        full_seqs: dict[str, str],
        schema_options: list,
        allele_label: str) -> str:
    alpha_seq = _resolve_chain_sequence(alpha_keys, full_seqs, allele_label)
    beta_seq = _resolve_chain_sequence(beta_keys, full_seqs, allele_label)
    concat = alpha_seq + beta_seq
    alpha_idx = schema_options[locus_idx * 2]
    beta_idx = schema_options[locus_idx * 2 + 1]
    offset = _CONCAT_OFFSETS[locus_idx]
    max_needed = max(max(alpha_idx), max(beta_idx) + offset)
    if len(concat) <= max_needed:
        raise UnsupportedAllele(
            f"Graph-pMHC sequence for {allele_label!r} is too short "
            f"({len(concat)} <= {max_needed})"
        )
    return "".join(concat[i] for i in alpha_idx) + "".join(
        concat[i + offset] for i in beta_idx
    )


class _IgnoredOptimizerObject:
    """Placeholder for fastcore metadata stored under the unused ``opt`` key."""

    def __init__(self, *args, **kwargs):
        pass

    def __setstate__(self, state):
        pass


_ALLOWED_PICKLE_GLOBALS = frozenset((
    ("_codecs", "encode"),
    ("collections", "OrderedDict"),
    ("numpy", "dtype"),
    ("numpy.core.multiarray", "scalar"),
    ("numpy._core.multiarray", "scalar"),
    ("torch", "FloatStorage"),
    ("torch._utils", "_rebuild_tensor_v2"),
))


class _StrictGraphPMHCUnpickler(pickle.Unpickler):
    """Allowlist-only unpickler for Genentech's FastAI-saved ``model_final.pth``."""

    def find_class(self, module, name):
        if (module, name) == ("fastcore.foundation", "L"):
            return _IgnoredOptimizerObject
        if (module, name) in _ALLOWED_PICKLE_GLOBALS:
            return super().find_class(module, name)
        raise pickle.UnpicklingError(
            f"Disallowed pickle global in Graph-pMHC checkpoint: {module}.{name}"
        )


class _StrictPickleModule:
    Unpickler = _StrictGraphPMHCUnpickler
    UnpicklingError = pickle.UnpicklingError


def _load_graph_pmhc_state_dict(ckpt_path: Path, torch_mod, device):
    """Load only the pure tensor ``model`` state_dict without fastai/fastcore."""
    checkpoint = torch_mod.load(
        str(ckpt_path),
        map_location=device,
        pickle_module=_StrictPickleModule,
        weights_only=False,
    )
    if isinstance(checkpoint, dict) and "model" in checkpoint:
        state_dict = checkpoint["model"]
    elif isinstance(checkpoint, dict):
        state_dict = checkpoint
    else:
        raise ValueError(
            f"Unexpected Graph-pMHC checkpoint format: {type(checkpoint).__name__}"
        )
    if not isinstance(state_dict, dict) or not all(
        isinstance(v, torch_mod.Tensor) for v in state_dict.values()
    ):
        raise ValueError("Graph-pMHC checkpoint 'model' entry must contain only tensors")
    return state_dict


def _build_core_edges(
        mhc_adj: list[list[list[int]]],
        mhc_lens: list[int],
        peptide_length: int,
        nflank_length: int,
        cflank_length: int,
        locus_idx: int,
        core_start: int) -> tuple[list[int], list[int], list[list[float]]]:
    """Construct the exact directed residue graph for one binding-core register."""
    mhc_length = mhc_lens[locus_idx]
    mhc_offset = nflank_length + peptide_length + cflank_length
    graph_idx = [[m + mhc_offset for m in pocket] for pocket in mhc_adj[locus_idx]]

    # Intramolecular peptide and MHC backbone edges ([0, 0, 1]).
    u = (
        list(range(nflank_length, nflank_length + peptide_length - 1))
        + list(range(mhc_offset, mhc_offset + mhc_length - 1))
        + list(range(nflank_length + 1, nflank_length + peptide_length))
        + list(range(mhc_offset + 1, mhc_offset + mhc_length))
    )
    v = (
        list(range(nflank_length + 1, nflank_length + peptide_length))
        + list(range(mhc_offset + 1, mhc_offset + mhc_length))
        + list(range(nflank_length, nflank_length + peptide_length - 1))
        + list(range(mhc_offset, mhc_offset + mhc_length - 1))
    )
    backbone_count = len(u)
    edges: list[list[float]] = [[0.0, 0.0, 1.0]] * backbone_count

    # N-flank edges (boundary edge to peptide P1 uses [0, 1, 0]).
    nflank_u = list(range(nflank_length)) + list(range(1, nflank_length + 1))
    nflank_v = list(range(1, nflank_length + 1)) + list(range(nflank_length))
    u = nflank_u + u
    v = nflank_v + v
    n_inner = len(nflank_u) // 2 - 1
    edges = (
        [[0.0, 0.0, 1.0]] * n_inner
        + [[0.0, 1.0, 0.0]]
        + [[0.0, 0.0, 1.0]] * n_inner
        + [[0.0, 1.0, 0.0]]
        + edges
    )

    # C-flank edges (boundary edge from peptide C-term uses [0, 1, 0]).
    c_start = nflank_length + peptide_length - 1
    cflank_u = (
        list(range(c_start, c_start + cflank_length))
        + list(range(c_start + 1, c_start + cflank_length + 1))
    )
    cflank_v = (
        list(range(c_start + 1, c_start + cflank_length + 1))
        + list(range(c_start, c_start + cflank_length))
    )
    u = u + cflank_u
    v = v + cflank_v
    c_inner = len(cflank_u) // 2 - 1
    edges = (
        edges
        + [[0.0, 1.0, 0.0]]
        + [[0.0, 0.0, 1.0]] * c_inner
        + [[0.0, 1.0, 0.0]]
        + [[0.0, 0.0, 1.0]] * c_inner
    )

    # Intermolecular binding-core <-> MHC contact edges ([1, 0, 0]).
    core_nodes = list(range(nflank_length + core_start, nflank_length + core_start + 9))
    inter_count = 0
    for pep_node, mhc_nodes in zip(core_nodes, graph_idx, strict=True):
        u.extend([pep_node] * len(mhc_nodes))
        v.extend(mhc_nodes)
        inter_count += len(mhc_nodes)
    for pep_node, mhc_nodes in zip(core_nodes, graph_idx, strict=True):
        v.extend([pep_node] * len(mhc_nodes))
        u.extend(mhc_nodes)
        inter_count += len(mhc_nodes)
    edges.extend([[1.0, 0.0, 0.0]] * inter_count)

    return u, v, edges


def _create_attentivefp_module(torch_mod, hyperparams: dict):
    """Build a pure-PyTorch AttentiveFP model matching Genentech's state_dict keys."""
    nn = torch_mod.nn
    F = torch_mod.nn.functional

    def segmented_softmax(logits, segment_ids, num_segments: int):
        # Numerically stable softmax per destination node or graph id.
        flat = logits.squeeze(-1)
        seg_max = torch_mod.full(
            (num_segments,),
            float("-inf"),
            dtype=flat.dtype,
            device=flat.device,
        )
        seg_max.scatter_reduce_(0, segment_ids, flat, reduce="amax", include_self=True)
        shifted = flat - seg_max[segment_ids]
        exp_vals = torch_mod.exp(shifted)
        seg_sum = torch_mod.zeros(num_segments, dtype=flat.dtype, device=flat.device)
        seg_sum.index_add_(0, segment_ids, exp_vals)
        return (exp_vals / seg_sum[segment_ids].clamp_min(1e-12)).unsqueeze(-1)

    def scatter_sum(values, segment_ids, num_segments: int):
        out = torch_mod.zeros(
            (num_segments, values.shape[1]),
            dtype=values.dtype,
            device=values.device,
        )
        out.index_add_(0, segment_ids, values)
        return out

    class PositionalEncoderSimple(nn.Module):
        def __init__(self, model_dim: int, max_seq_len: int = 121):
            super().__init__()
            self.pos_emb = nn.Embedding(max_seq_len, model_dim)

        def forward(self, x):
            n = x.shape[1]
            return x + self.pos_emb(torch_mod.arange(n, device=x.device))

    class AttentiveGRU1(nn.Module):
        def __init__(self, feat_size: int, dropout: float):
            super().__init__()
            self.edge_transform = nn.Sequential(
                nn.Dropout(dropout),
                nn.Linear(feat_size, feat_size),
            )
            self.gru = nn.GRUCell(feat_size, feat_size)

        def forward(self, dst, num_nodes, edge_logits, edge_feats, node_feats):
            alpha = segmented_softmax(edge_logits, dst, num_nodes)
            msg = alpha * self.edge_transform(edge_feats)
            context = F.elu(scatter_sum(msg, dst, num_nodes))
            return F.relu(self.gru(context, node_feats))

    class AttentiveGRU2(nn.Module):
        def __init__(self, feat_size: int, dropout: float):
            super().__init__()
            self.project_node = nn.Sequential(
                nn.Dropout(dropout),
                nn.Linear(feat_size, feat_size),
            )
            self.gru = nn.GRUCell(feat_size, feat_size)

        def forward(self, src, dst, num_nodes, edge_logits, node_feats):
            alpha = segmented_softmax(edge_logits, dst, num_nodes)
            hv = self.project_node(node_feats)
            msg = alpha * hv[src]
            context = F.elu(scatter_sum(msg, dst, num_nodes))
            return F.relu(self.gru(context, node_feats))

    class GetContext(nn.Module):
        def __init__(self, node_feat_size: int, edge_feat_size: int, graph_feat_size: int, dropout: float):
            super().__init__()
            self.project_node = nn.Sequential(
                nn.Linear(node_feat_size, graph_feat_size),
                nn.LeakyReLU(),
            )
            self.project_edge1 = nn.Sequential(
                nn.Linear(node_feat_size + edge_feat_size, graph_feat_size),
                nn.LeakyReLU(),
            )
            self.project_edge2 = nn.Sequential(
                nn.Dropout(dropout),
                nn.Linear(2 * graph_feat_size, 1),
                nn.LeakyReLU(),
            )
            self.attentive_gru = AttentiveGRU1(graph_feat_size, dropout)

        def forward(self, src, dst, num_nodes, node_feats, edge_feats):
            hv_new = self.project_node(node_feats)
            he1 = self.project_edge1(torch_mod.cat([node_feats[src], edge_feats], dim=1))
            logits = self.project_edge2(torch_mod.cat([hv_new[dst], he1], dim=1))
            return self.attentive_gru(dst, num_nodes, logits, he1, hv_new)

    class GNNLayer(nn.Module):
        def __init__(self, feat_size: int, dropout: float):
            super().__init__()
            self.project_edge = nn.Sequential(
                nn.Dropout(dropout),
                nn.Linear(2 * feat_size, 1),
                nn.LeakyReLU(),
            )
            self.attentive_gru = AttentiveGRU2(feat_size, dropout)

        def forward(self, src, dst, num_nodes, node_feats):
            he = torch_mod.cat([node_feats[dst], node_feats[src]], dim=1)
            logits = self.project_edge(he)
            return self.attentive_gru(src, dst, num_nodes, logits, node_feats)

    class AttentiveFPGNN(nn.Module):
        def __init__(self, node_feat_size: int, edge_feat_size: int, num_layers: int, graph_feat_size: int, dropout: float):
            super().__init__()
            self.init_context = GetContext(node_feat_size, edge_feat_size, graph_feat_size, dropout)
            self.gnn_layers = nn.ModuleList(
                GNNLayer(graph_feat_size, dropout) for _ in range(num_layers - 1)
            )

        def forward(self, src, dst, num_nodes, node_feats, edge_feats):
            h = self.init_context(src, dst, num_nodes, node_feats, edge_feats)
            for layer in self.gnn_layers:
                h = layer(src, dst, num_nodes, h)
            return h

    class GlobalPool(nn.Module):
        def __init__(self, feat_size: int, dropout: float):
            super().__init__()
            self.compute_logits = nn.Sequential(
                nn.Linear(2 * feat_size, 1),
                nn.LeakyReLU(),
            )
            self.project_nodes = nn.Sequential(
                nn.Dropout(dropout),
                nn.Linear(feat_size, feat_size),
            )
            self.gru = nn.GRUCell(feat_size, feat_size)

        def forward(self, node_graph_idx, num_graphs, node_feats, g_feats):
            expanded = F.relu(g_feats)[node_graph_idx]
            z = self.compute_logits(torch_mod.cat([expanded, node_feats], dim=1))
            a = segmented_softmax(z, node_graph_idx, num_graphs)
            hv = self.project_nodes(node_feats)
            g_repr = scatter_sum(a * hv, node_graph_idx, num_graphs)
            return self.gru(F.elu(g_repr), g_feats)

    class AttentiveFPReadout(nn.Module):
        def __init__(self, feat_size: int, num_timesteps: int, dropout: float):
            super().__init__()
            self.readouts = nn.ModuleList(
                GlobalPool(feat_size, dropout) for _ in range(num_timesteps)
            )

        def forward(self, node_graph_idx, num_graphs, node_feats):
            g_feats = scatter_sum(node_feats, node_graph_idx, num_graphs)
            for pool in self.readouts:
                g_feats = pool(node_graph_idx, num_graphs, node_feats, g_feats)
            return g_feats

    class PureGraphPMHC(nn.Module):
        def __init__(self):
            super().__init__()
            node_feat_size = int(hyperparams["node_feat_size"])
            graph_feat_size = int(hyperparams["graph_feat_size"])
            edge_feat_size = int(hyperparams["edge_feat_size"])
            gnn_layers = int(hyperparams["gnn_layers"])
            timesteps = int(hyperparams["timesteps"])
            gnn_dropout = float(hyperparams["gnn_dropout"])
            rnn_dropout = float(hyperparams["rnn_dropout"])
            classifier_dropout = float(hyperparams["classifier_dropout"])

            self.embeddings = nn.Embedding(30, node_feat_size, padding_idx=0)
            self.embeddings_2 = nn.Embedding(30, node_feat_size, padding_idx=0)
            self.posenc = PositionalEncoderSimple(node_feat_size)
            self.gnn = AttentiveFPGNN(
                node_feat_size=node_feat_size,
                edge_feat_size=edge_feat_size,
                num_layers=gnn_layers,
                graph_feat_size=graph_feat_size,
                dropout=gnn_dropout,
            )
            self.readout = AttentiveFPReadout(
                feat_size=graph_feat_size,
                num_timesteps=timesteps,
                dropout=rnn_dropout,
            )
            self.predict = nn.Sequential(
                nn.Dropout(classifier_dropout),
                nn.Linear(graph_feat_size, 1),
            )
            self.use_posenc = bool(hyperparams.get("posenc", True))

        def embed_slots(self, slot_tokens):
            h = self.embeddings(slot_tokens)
            if self.use_posenc:
                h = self.posenc(h)
            mask = (slot_tokens != 0).unsqueeze(-1)
            return h * mask

        def score_graphs(self, src, dst, node_graph_idx, num_graphs, node_feats, edge_feats):
            num_nodes = node_feats.shape[0]
            h = self.gnn(src, dst, num_nodes, node_feats, edge_feats)
            g_feats = self.readout(node_graph_idx, num_graphs, h)
            return self.predict(g_feats).squeeze(-1)

    return PureGraphPMHC()


class GraphPMHC(NewModelPredictorMixin):
    """Genentech Graph-pMHC class II presentation and binding-core predictor.

    Parameters
    ----------
    alleles : str or list of str
        Human HLA-DR, HLA-DP, or HLA-DQ alleles (DR beta chains alone pair
        with ``DRA*01:01``; DP and DQ require explicit alpha/beta pairs).
    graph_pmhc_path : path-like, optional
        Manual checkout of ``Genentech/gpmhc``. Otherwise resolves
        ``GRAPH_PMHC_HOME``, ``~/gpmhc``, or the snapshot fetched by
        :meth:`fetch`.
    device : str, default "auto"
        PyTorch device (``"auto"``, ``"cuda"``, ``"cuda:<idx>"``, ``"mps"``,
        or ``"cpu"``). ``"auto"`` selects CUDA, Apple Silicon MPS, or CPU via
        :func:`~mhctools.plan_execution`.
    batch_size : int or "auto", default "auto"
        Number of peptide/allele pairs per inference batch (256 on CUDA, 128 on
        MPS, 64 on CPU).
    rank_calibrator : RankCalibrator or False or None, optional
        Optional per-allele :class:`~mhctools.RankCalibrator` for populating
        ``Prediction.percentile_rank`` (defaults to ``None``, leaving
        ``percentile_rank`` unset).
    data_dir : path-like, optional
        Override the ``mhctools`` artifact cache directory.
    """

    mhc_class = "II"
    mhc_dependence = "single_allele"
    uses_flanking_sequences = True
    default_peptide_lengths: tuple[int, ...] = (15,)

    @classmethod
    def capabilities(cls) -> PredictorCapabilities:
        """Return Graph-pMHC's hardware backend preferences and batch-size defaults."""
        return PredictorCapabilities(
            supported_backends=("cuda", "mps", "cpu"),
            supports_multi_gpu=True,
            min_vram_bytes=2 * GIB,
            host_ram_per_worker_bytes=2 * GIB,
            default_batch_size_by_backend=(("cuda", 256), ("mps", 128), ("cpu", 64)),
            multi_gpu_min_workload=2_000,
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
    def fetch(cls, version=None, data_dir=None, accept_license=False):
        """Fetch the pinned Graph-pMHC weights and allele sequence table."""
        from .artifacts import fetch
        return fetch(
            "graph-pmhc",
            version=version,
            data_dir=data_dir,
            accept_license=accept_license,
        )

    def __init__(
            self,
            alleles,
            *,
            graph_pmhc_path=None,
            device="auto",
            batch_size="auto",
            num_workers="auto",
            precision=None,
            rank_calibrator=None,
            data_dir=None):
        alleles = split_allele_inputs(alleles)
        if not alleles:
            raise ValueError("GraphPMHC requires at least one allele")
        if (rank_calibrator is not None
                and rank_calibrator is not False
                and not isinstance(rank_calibrator, RankCalibrator)):
            raise TypeError(
                "rank_calibrator must be a RankCalibrator, False, or None, got "
                f"{type(rank_calibrator).__name__}"
            )
        resolved_precision = resolve_precision(precision)
        plan = plan_execution(
            self.capabilities(),
            device=device,
            num_workers=num_workers,
            batch_size=batch_size,
            predictor_name=type(self).__name__,
        )
        assert plan.batch_size is not None

        self.graph_pmhc_home = resolve_artifact_path(
            "graph-pmhc", explicit=graph_pmhc_path, data_dir=data_dir
        )
        self._requested_device = device
        self._requested_num_workers = num_workers
        self.execution_plan = plan
        self.device = plan.device
        self.num_workers = plan.num_workers
        self.batch_size: int = plan.batch_size
        self.precision = resolved_precision
        self.rank_calibrator = rank_calibrator if isinstance(rank_calibrator, RankCalibrator) else None
        self.predictor_version = GRAPH_PMHC_REVISION
        self._config, self._full_seqs, self._weights_sha256 = _load_assets(
            self.graph_pmhc_home
        )
        self._schema_options = self._config["dataloader_options"]["csv_to_df"]["schema_options"]
        self._mhc_slot_size = int(self._schema_options[6])
        self._mhc_adj = self._config["mhc_adj"]
        self._mhc_lens = [int(x) for x in self._config["mhc_lens"]]

        deduped: dict[str, tuple[int, str]] = {}
        for allele in alleles:
            canonical, locus_idx, alpha_keys, beta_keys = normalize_graph_pmhc_allele(allele)
            if canonical not in deduped:
                pseq = _build_pseudosequence(
                    locus_idx, alpha_keys, beta_keys, self._full_seqs,
                    self._schema_options, allele,
                )
                deduped[canonical] = (locus_idx, pseq)
        self.alleles = list(deduped)
        self._allele_meta = deduped
        self._torch: Any = None
        self._model: Any = None
        self._edge_lock = threading.Lock()
        self._edge_cache: dict[tuple[int, int, int, int, int], tuple[list[int], list[int], list[list[float]]]] = {}
        self.last_qc: pd.DataFrame | None = None

    def __str__(self):
        loaded = "loaded" if self._model is not None else "not loaded"
        return f"GraphPMHC(alleles={self.alleles}, device={self.device}, {loaded})"

    def kind_support(self):
        return {
            Kind.pMHC_presentation: {
                "mhc_dependence": "single_allele",
                "mhc_class": "II",
            }
        }

    def _load_model_for_device(self, device_str: str):
        if device_str == self.device and self._model is not None and self._torch is not None:
            return self._torch, self._model
        try:
            import torch
        except ImportError as error:
            raise ImportError("GraphPMHC requires PyTorch; install torch") from error

        device = torch.device(device_str)
        cache_key = (os.path.realpath(self.graph_pmhc_home), str(device))
        with _CACHE_LOCK:
            cached = _MODEL_CACHE.get(cache_key)
        if cached is not None:
            self._torch = torch
            return torch, cached

        ckpt_path = self.graph_pmhc_home / "models" / "baseline_model" / "model_final.pth"
        state_dict = _load_graph_pmhc_state_dict(ckpt_path, torch, device)
        model = _create_attentivefp_module(torch, self._config["model_hyper_opts"]).to(device)
        model.load_state_dict(state_dict, strict=True)
        model.eval()
        with _CACHE_LOCK:
            cached = _MODEL_CACHE.setdefault(cache_key, model)
        self._torch = torch
        return torch, cached

    def _ensure_loaded(self):
        if self._model is not None:
            return
        torch_mod, model = self._load_model_for_device(self.device)
        self._torch = torch_mod
        self._model = model
        track_loaded_instance(self, _reset_instance_model)

    def _check_peptides(self, peptides: list[str]) -> None:
        for idx, peptide in enumerate(peptides):
            if not (GRAPH_PMHC_MIN_PEPTIDE_LENGTH
                    <= len(peptide) <= GRAPH_PMHC_MAX_PEPTIDE_LENGTH):
                raise ValueError(
                    f"GraphPMHC supports peptide lengths "
                    f"{GRAPH_PMHC_MIN_PEPTIDE_LENGTH}–{GRAPH_PMHC_MAX_PEPTIDE_LENGTH}, "
                    f"got {len(peptide)}-mer {peptide!r}"
                )
            bad = set(peptide) - _STANDARD_AMINO_ACIDS
            if bad:
                raise UnsupportedResidueError(
                    f"GraphPMHC peptide {peptide!r} has invalid amino acid(s): "
                    f"{''.join(sorted(bad))}",
                    peptides=(peptide,),
                    residues=bad,
                    input_indices=(idx,),
                    field="peptide",
                    predictor_name="GraphPMHC",
                )

    def _encode_slot_row(self, peptide: str, n_flank: str, c_flank: str, mhc_pseq: str) -> list[int]:
        slot_str = (
            n_flank.rjust(GRAPH_PMHC_FLANK_LENGTH, GRAPH_PMHC_PAD_TOKEN)
            + peptide.ljust(GRAPH_PMHC_MAX_PEPTIDE_LENGTH, GRAPH_PMHC_PAD_TOKEN)
            + c_flank.ljust(GRAPH_PMHC_FLANK_LENGTH, GRAPH_PMHC_PAD_TOKEN)
            + mhc_pseq.ljust(self._mhc_slot_size, GRAPH_PMHC_PAD_TOKEN)
        )
        return [_TOKEN_MAP[ch] for ch in slot_str]

    def _get_edges(
            self,
            peptide_length: int,
            nflank_length: int,
            cflank_length: int,
            locus_idx: int,
            core_start: int):
        key = (peptide_length, nflank_length, cflank_length, locus_idx, core_start)
        with self._edge_lock:
            cached = self._edge_cache.get(key)
        if cached is None:
            built = _build_core_edges(
                self._mhc_adj,
                self._mhc_lens,
                peptide_length,
                nflank_length,
                cflank_length,
                locus_idx,
                core_start,
            )
            with self._edge_lock:
                cached = self._edge_cache.setdefault(key, built)
        return cached

    def _encode_slot_batch(
            self,
            chunk: list[tuple[str, int, str, str, str]],
            pseq_cache: dict[str, np.ndarray]) -> np.ndarray:
        """Vectorized NumPy slot-token encoding with cached per-allele MHC rows."""
        pep_block_len = (
            GRAPH_PMHC_FLANK_LENGTH
            + GRAPH_PMHC_MAX_PEPTIDE_LENGTH
            + GRAPH_PMHC_FLANK_LENGTH
        )
        total_len = pep_block_len + self._mhc_slot_size
        n = len(chunk)
        out = np.empty((n, total_len), dtype=np.int64)
        pep_str = "".join(
            nf.rjust(GRAPH_PMHC_FLANK_LENGTH, GRAPH_PMHC_PAD_TOKEN)
            + pep.ljust(GRAPH_PMHC_MAX_PEPTIDE_LENGTH, GRAPH_PMHC_PAD_TOKEN)
            + cf.ljust(GRAPH_PMHC_FLANK_LENGTH, GRAPH_PMHC_PAD_TOKEN)
            for pep, _locus, _pseq, nf, cf in chunk
        )
        pep_raw = np.frombuffer(pep_str.encode("ascii"), dtype=np.uint8).reshape(
            n, pep_block_len
        )
        out[:, :pep_block_len] = _GRAPH_PMHC_ASCII_LUT[pep_raw]
        for row_i, (_pep, _locus, pseq, _nf, _cf) in enumerate(chunk):
            mhc_arr = pseq_cache.get(pseq)
            if mhc_arr is None:
                padded_pseq = pseq.ljust(self._mhc_slot_size, GRAPH_PMHC_PAD_TOKEN)
                mhc_arr = _GRAPH_PMHC_ASCII_LUT[
                    np.frombuffer(padded_pseq.encode("ascii"), dtype=np.uint8)
                ]
                pseq_cache[pseq] = mhc_arr
            out[row_i, pep_block_len:] = mhc_arr
        return out

    def _score_unique_on_device(
            self,
            unique_items: list[tuple[str, int, str, str, str]],
            device_str: str) -> list[tuple[float, int]]:
        torch_mod, model = self._load_model_for_device(device_str)
        device = torch_mod.device(device_str)
        pseq_cache: dict[str, np.ndarray] = {}

        results: list[tuple[float, int]] = []
        with torch_mod.inference_mode(), inference_autocast(
            torch_mod, device, getattr(self, "precision", "fp32")
        ):
            for start in range(0, len(unique_items), self.batch_size):
                chunk = unique_items[start:start + self.batch_size]
                slot_arr = self._encode_slot_batch(chunk, pseq_cache)
                slot_tokens = move_tensor_to_device(
                    torch_mod.from_numpy(slot_arr), device
                )
                embedded = model.embed_slots(slot_tokens)  # (B, 83, 64)

                node_chunks = []
                src_list: list[int] = []
                dst_list: list[int] = []
                edge_feat_list: list[list[float]] = []
                node_graph_ids: list[int] = []
                pair_graph_slices: list[tuple[int, int]] = []

                node_offset = 0
                graph_idx = 0
                for row_i, (pep, locus_idx, _pseq, nf, cf) in enumerate(chunk):
                    nonzero_idx = slot_tokens[row_i].nonzero(as_tuple=False).squeeze(-1)
                    pair_nodes = embedded[row_i, nonzero_idx]  # (V_pair, 64)
                    n_nodes = int(pair_nodes.shape[0])
                    n_cores = len(pep) - 8
                    g_start = graph_idx
                    for core_pos in range(n_cores):
                        u, v, e_feats = self._get_edges(
                            len(pep), len(nf), len(cf), locus_idx, core_pos
                        )
                        node_chunks.append(pair_nodes)
                        src_list.extend(node_offset + x for x in u)
                        dst_list.extend(node_offset + x for x in v)
                        edge_feat_list.extend(e_feats)
                        node_graph_ids.extend([graph_idx] * n_nodes)
                        node_offset += n_nodes
                        graph_idx += 1
                    pair_graph_slices.append((g_start, graph_idx))

                node_feats = torch_mod.cat(node_chunks, dim=0)
                src_t = move_tensor_to_device(
                    torch_mod.tensor(src_list, dtype=torch_mod.long), device
                )
                dst_t = move_tensor_to_device(
                    torch_mod.tensor(dst_list, dtype=torch_mod.long), device
                )
                edge_feats_t = move_tensor_to_device(
                    torch_mod.tensor(edge_feat_list, dtype=torch_mod.float32), device
                )
                node_graph_t = move_tensor_to_device(
                    torch_mod.tensor(node_graph_ids, dtype=torch_mod.long), device
                )

                logits = model.score_graphs(
                    src_t, dst_t, node_graph_t, graph_idx, node_feats, edge_feats_t
                ).float().detach().cpu().numpy()

                for g_start, g_stop in pair_graph_slices:
                    core_logits = logits[g_start:g_stop]
                    best_core = int(np.argmax(core_logits))
                    results.append((float(core_logits[best_core]), best_core))
        return results

    def _score_unique(
            self,
            unique_items: list[tuple[str, int, str, str, str]]) -> list[tuple[float, int]]:
        self._ensure_loaded()
        req_dev = getattr(self, "_requested_device", None)
        if req_dev is not None:
            run_plan = plan_execution(
                self.capabilities(),
                device=req_dev,
                num_workers=getattr(self, "_requested_num_workers", "auto"),
                batch_size=self.batch_size,
                workload_size=len(unique_items),
                predictor_name=type(self).__name__,
                log_plan=False,
            )
            self.execution_plan = run_plan
            devices = run_plan.devices
        else:
            devices = (self.device,)
        return shard_across_devices(
            unique_items,
            devices,
            lambda dev, shard: self._score_unique_on_device(shard, dev),
        )

    def _score_pairs_detailed(
            self,
            peptide_list: list[str],
            allele_list: list[str],
            n_flanks=None,
            c_flanks=None) -> tuple[pd.DataFrame, list[PeptideResult]]:
        if not peptide_list:
            empty = pd.DataFrame(columns=[
                "peptide", "allele", "n_flank", "c_flank",
                "logit", "probability", "percentile_rank",
                "binding_core", "core_start",
            ])
            self.last_qc = empty
            return empty, []

        self._check_peptides(peptide_list)
        n_list = normalize_flanks(n_flanks, len(peptide_list), name="n_flanks")
        c_list = normalize_flanks(c_flanks, len(peptide_list), name="c_flanks")
        n_values = [""] * len(peptide_list) if n_list is None else n_list
        c_values = [""] * len(peptide_list) if c_list is None else c_list

        formatted_flanks = [
            format_graph_pmhc_flanks(nf, cf, peptide=pep, input_index=idx)
            for idx, (pep, nf, cf) in enumerate(
                zip(peptide_list, n_values, c_values, strict=True)
            )
        ]

        allele_cache: dict[str, tuple[str, int, str]] = {}
        resolved_alleles: list[tuple[str, int, str]] = []
        for allele in allele_list:
            cached = allele_cache.get(allele)
            if cached is None:
                canonical, locus_idx, alpha_keys, beta_keys = normalize_graph_pmhc_allele(allele)
                if canonical in self._allele_meta:
                    locus_idx, pseq = self._allele_meta[canonical]
                else:
                    pseq = _build_pseudosequence(
                        locus_idx, alpha_keys, beta_keys, self._full_seqs,
                        self._schema_options, allele,
                    )
                cached = (canonical, locus_idx, pseq)
                allele_cache[allele] = cached
            resolved_alleles.append(cached)

        keys = [
            (pep, locus_idx, pseq, nf_fmt, cf_fmt)
            for pep, (_canon, locus_idx, pseq), (nf_fmt, cf_fmt) in zip(
                peptide_list, resolved_alleles, formatted_flanks, strict=True
            )
        ]
        scored = deduplicate_batch(keys, self._score_unique)

        identity = ModelIdentity(
            software_version=GRAPH_PMHC_REVISION,
            model_name="graph_pmhc_baseline",
            weights_version=GRAPH_PMHC_REVISION,
            weights_sha256=self._weights_sha256,
        ).identity_fields()
        m_ctx = MeasurementContext(
            estimate_type="ml_predicted",
            score_semantics="presentation_probability",
        )

        table_rows = []
        results: list[PeptideResult] = []
        for pep, (canonical, _locus, _pseq), (nf_fmt, cf_fmt), (logit, core_start) in zip(
                peptide_list, resolved_alleles, formatted_flanks, scored, strict=True):
            if not math.isfinite(logit):
                raise ValueError(f"GraphPMHC returned non-finite logit: {logit!r}")
            prob = 1.0 / (1.0 + math.exp(-max(min(logit, 60.0), -60.0)))
            rank = (
                self.rank_calibrator.percentile_rank(prob, canonical, mhc_class="II")
                if self.rank_calibrator is not None else None
            )
            binding_core = pep[core_start:core_start + 9]
            table_rows.append({
                "peptide": pep,
                "allele": canonical,
                "n_flank": nf_fmt,
                "c_flank": cf_fmt,
                "logit": logit,
                "probability": prob,
                "percentile_rank": rank,
                "binding_core": binding_core,
                "core_start": core_start,
            })
            results.append(PeptideResult(preds=(Prediction(
                kind=Kind.pMHC_presentation,
                score=prob,
                percentile_rank=rank,
                peptide=pep,
                allele=canonical,
                predictor_name="graph_pmhc",
                predictor_version=self.predictor_version,
                measurement_context=m_ctx,
                **identity,
            ),)))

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
        """Predict every peptide across configured alleles, returning logits and binding cores."""
        peptide_list = self._normalize_peptides(peptides)
        n_list = normalize_flanks(n_flanks, len(peptide_list), name="n_flanks")
        c_list = normalize_flanks(c_flanks, len(peptide_list), name="c_flanks")
        if not peptide_list:
            table, _ = self._score_pairs_detailed([], [])
            return GraphPMHCResult(table=table, predictions=[])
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
        return GraphPMHCResult(table=table, predictions=grouped)

    def predict(self, peptides, n_flanks=None, c_flanks=None):
        """Predict each peptide against every configured allele."""
        return self.predict_detailed(
            peptides, n_flanks=n_flanks, c_flanks=c_flanks
        ).predictions

    def predict_proteins(self, sequence_dict, peptide_lengths=None):
        """Scan protein sequences, automatically extracting 5-aa N/C flanks."""
        return scan_protein_windows(
            self,
            sequence_dict,
            peptide_lengths=peptide_lengths,
            n_flank_length=GRAPH_PMHC_FLANK_LENGTH,
            c_flank_length=GRAPH_PMHC_FLANK_LENGTH,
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
