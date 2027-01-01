# Copyright (c) 2016. Mount Sinai School of Medicine
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

"""Wrapper for DeepTAP — a BiGRU predictor of TAP transport / binding.

TAP (transporter associated with antigen processing) shuttles cytosolic
peptides into the ER for MHC-I loading, and is a distinct step of the
processing pathway from proteasomal cleavage (NetChop / NetCleave / Pepsickle).
mhctools otherwise has no TAP predictor; DeepTAP fills that gap and emits
``Kind.tap_transport``.

Like the cleavage predictors, DeepTAP is allele-independent: it scores each
peptide once, so ``predict()`` returns one prediction per peptide (with an empty
``allele``). When ``n_flanks`` are provided (or via :meth:`predict_proteins`),
DeepTAP evaluates N-terminally extended precursor substrates
``n_flank[-k:] + peptide`` across ``precursor_overhangs`` (default ``0..4`` aa,
matching cytosolic pre-ERAP1 substrates up to DeepTAP's 17-aa limit) and
aggregates across valid precursors per trimmed mature epitope.

DeepTAP ships its pretrained 5-fold BiGRU checkpoints in-repo (Apache-2.0).
By default, mhctools loads those checkpoints directly in-process in PyTorch
(``weights_only=True``; no ``pytorch_lightning`` required) on CUDA, Apple
Silicon MPS, or CPU with vectorized NumPy LUT encoding, cached fold weights,
optional mixed precision, and multi-GPU sharding. Setting ``DEEPTAP_PYTHON``
(or ``backend="subprocess"``) retains the legacy upstream ``deeptap.py`` CLI
fallback.

Upstream: https://github.com/zjupgx/DeepTAP
Cite: Chen et al., Comput. Biol. Med. 2023 — "DeepTAP: An RNN-based method of
TAP-binding peptide prediction in the selection of tumor neoantigens".
"""

from collections import defaultdict
from dataclasses import replace
import importlib.util
import math
import os
from os.path import exists, join
from pathlib import Path
from tempfile import mkdtemp
import threading

import numpy as np
import pandas as pd

from ._validation import scan_lengths, validate_flank_length
from .artifacts import resolve_artifact_path
from .base_predictor import (
    DEFAULT_CLASS_I_PEPTIDE_LENGTHS,
    _check_flank_inputs,
    _normalize_sequence_dict,
    _peptide_contexts,
)
from .cleanup_context import CleanupFiles
from .hardware import (
    GIB,
    MIB,
    PredictorCapabilities,
    inference_autocast,
    move_tensor_to_device,
    plan_execution,
    resolve_precision,
    shard_across_devices,
)
from .memory import register_model_cache
from .optional_backend import ModelIdentity
from .pred import Kind, PeptideResult, Prediction, peptide_results_dataframe
from .process_helpers import python_import_error, resolve_sidecar_python, run_command
from .unsupported_residue import UnsupportedResidueError
from .wrapper_base import AlleleFreePredictor

# DeepTAP one-hot encodes the 20 standard amino acids plus "X" (unknown /
# padding) and pads every peptide to a fixed width of 17; longer peptides
# overflow its input tensor, so 17 is a hard model limit.
DEEPTAP_REVISION = "d2dad5bdea146ecc245304f509e97ae8137f94fd"
DEEPTAP_MAX_PEPTIDE_LENGTH = 17
DEFAULT_DEEPTAP_PRECURSOR_OVERHANGS = (0, 1, 2, 3, 4)
_VALID_AMINO_ACIDS = frozenset("ACDEFGHIKLMNPQRSTVWYX")
_DEEPTAP_NUM_FOLDS = 5
_DEEPTAP_AFFINITY_LOG_MAX = math.log(5e6)

_DEEPTAP_AA_IDX: dict[str, int] = {
    "X": 0, "A": 1, "C": 2, "D": 3, "E": 4, "F": 5, "G": 6,
    "H": 7, "I": 8, "K": 9, "L": 10, "M": 11, "N": 12, "P": 13,
    "Q": 14, "R": 15, "S": 16, "T": 17, "V": 18, "W": 19, "Y": 20,
}
_DEEPTAP_ASCII_LUT = np.zeros(256, dtype=np.uint8)
for _aa, _idx in _DEEPTAP_AA_IDX.items():
    _DEEPTAP_ASCII_LUT[ord(_aa)] = _idx
    _DEEPTAP_ASCII_LUT[ord(_aa.lower())] = _idx
_DEEPTAP_ASCII_LUT.setflags(write=False)

_TASK_TYPES = ("cla", "reg")
_AGGREGATIONS = ("max", "mean")
_BACKENDS = ("auto", "native", "subprocess")

_CACHE_LOCK = threading.Lock()
_MODEL_CACHE: dict[tuple[str, str, str], list] = {}


def _clear_model_cache() -> int:
    with _CACHE_LOCK:
        count = len(_MODEL_CACHE)
        _MODEL_CACHE.clear()
        return count


register_model_cache("deeptap", _clear_model_cache)


# Modules required for native in-process PyTorch inference vs. legacy CLI sidecar.
DEEPTAP_NATIVE_MODULES = ("torch", "numpy")
DEEPTAP_SIDECAR_MODULES = ("torch", "pytorch_lightning", "numpy", "pandas")


def encode_deeptap_peptides(peptides) -> np.ndarray:
    """Vectorized ASCII-LUT encoding of peptides to ``(N, 17)`` uint8 token IDs."""
    seq_list = list(peptides)
    if not seq_list:
        return np.empty((0, DEEPTAP_MAX_PEPTIDE_LENGTH), dtype=np.uint8)
    joined = "".join(
        seq.ljust(DEEPTAP_MAX_PEPTIDE_LENGTH, "X") for seq in seq_list
    )
    raw = np.frombuffer(joined.encode("ascii"), dtype=np.uint8).reshape(
        len(seq_list), DEEPTAP_MAX_PEPTIDE_LENGTH
    )
    return _DEEPTAP_ASCII_LUT[raw]


def _create_deeptap_module(torch_mod, config: dict):
    """Build pure-PyTorch BiGRU/BiLSTM module matching upstream ``process.py``."""
    nn = torch_mod.nn
    F = torch_mod.nn.functional

    model_type = str(config["model_type"])
    task_type = str(config["task_type"])
    hidden_size = int(config["hidden_size"])
    dropout = float(config.get("dropout", 0.0))
    bidirection = bool(config["bidirection"])
    attention = bool(config["attention"])
    n_directions = 2 if bidirection else 1

    class _DeepTAPNet(nn.Module):
        def __init__(self):
            super().__init__()
            self.model_type = model_type
            self.task_type = task_type
            self.n_directions = n_directions
            self.attention = attention
            self.embedding = nn.Embedding(21, 21)
            if model_type == "GRU":
                self.gru = nn.GRU(
                    21,
                    hidden_size,
                    num_layers=3,
                    dropout=dropout,
                    bidirectional=bidirection,
                    batch_first=True,
                )
            elif model_type == "LSTM":
                self.lstm = nn.LSTM(
                    21,
                    hidden_size,
                    num_layers=3,
                    dropout=dropout,
                    bidirectional=bidirection,
                    batch_first=True,
                )
            else:
                raise ValueError(f"Unsupported DeepTAP model_type {model_type!r}")
            out_dim = hidden_size * n_directions
            self.atten = nn.Linear(out_dim, out_dim) if attention else None
            self.linear = nn.Linear(out_dim, 1)

        def forward(self, x):
            embed_out = self.embedding(x)
            if self.model_type == "GRU":
                rnn_out, hidden = self.gru(embed_out)
            else:
                rnn_out, (hidden, _) = self.lstm(embed_out)
            if self.attention:
                assert self.atten is not None
                att_weights = F.softmax(self.atten(rnn_out), dim=1)
                out = (rnn_out * att_weights).sum(dim=1)
            else:
                hidden = hidden.permute(1, 0, 2)
                if self.n_directions == 2:
                    out = torch_mod.cat((hidden[:, -1, :], hidden[:, -2, :]), dim=1)
                else:
                    out = hidden[:, -1, :]
            logits = self.linear(out).float()
            if self.task_type == "classification":
                return torch_mod.sigmoid(logits).squeeze(-1)
            if self.task_type == "regression":
                return torch_mod.tanh(logits).squeeze(-1)
            raise ValueError(f"Unsupported DeepTAP task_type {self.task_type!r}")

    return _DeepTAPNet()


def _deeptap_checkpoint_paths(deeptap_home: str, task_type: str) -> list[Path]:
    model_dir = Path(deeptap_home) / "model" / f"{task_type}_model"
    return [model_dir / f"{fold}.ckpt" for fold in range(1, _DEEPTAP_NUM_FOLDS + 1)]


def _deeptap_has_native_checkpoints(deeptap_home: str, task_type: str) -> bool:
    return all(
        path.is_file() and path.stat().st_size > 0
        for path in _deeptap_checkpoint_paths(deeptap_home, task_type)
    )


def _score_to_affinity_nm(score: float) -> float:
    """Invert DeepTAP regression score to IC50 affinity in nM (upstream ``score2aff``)."""
    return float(math.exp((1.0 - float(score)) * _DEEPTAP_AFFINITY_LOG_MAX))


def deeptap_runtime_available(deeptap_python=None, timeout=120):
    """Whether DeepTAP can run in-process (torch + numpy) or via ``DEEPTAP_PYTHON``."""
    return deeptap_runtime_error(deeptap_python, timeout) is None


def deeptap_runtime_error(deeptap_python=None, timeout=120):
    """Explain a failed DeepTAP dependency check, or return None on success."""
    explicit_python = deeptap_python or os.environ.get("DEEPTAP_PYTHON")
    if explicit_python:
        return python_import_error(
            resolve_sidecar_python(deeptap_python, "DEEPTAP_PYTHON"),
            DEEPTAP_SIDECAR_MODULES,
            timeout=timeout,
        )
    missing = [
        mod for mod in DEEPTAP_NATIVE_MODULES
        if importlib.util.find_spec(mod) is None
    ]
    if not missing:
        return None
    return (
        f"Missing required module(s) for in-process DeepTAP: {', '.join(missing)}. "
        "Install torch and numpy, or set DEEPTAP_PYTHON to an environment with "
        "torch and pytorch_lightning."
    )


def normalize_precursor_overhangs(overhangs, *, min_overhang=0):
    """Validate and deduplicate N-terminal precursor overhang lengths.

    Parameters
    ----------
    overhangs : int or iterable of int
        Non-negative N-terminal overhang lengths (residues upstream of P1).
    min_overhang : int
        Minimum permitted overhang value (0 for DeepTAP, 1 for ERAMER).

    Returns
    -------
    tuple of int
        Deduplicated overhang lengths preserving input order.
    """
    if isinstance(overhangs, bool):
        raise ValueError("precursor_overhangs must be integers, not bool")
    if isinstance(overhangs, int):
        raw = [overhangs]
    else:
        raw = list(overhangs)
    if not raw:
        raise ValueError("precursor_overhangs must be non-empty")
    cleaned = []
    seen = set()
    for item in raw:
        if isinstance(item, bool) or not isinstance(item, int):
            raise ValueError(
                "precursor_overhangs entries must be int, got %r" % (item,))
        if item < min_overhang:
            raise ValueError(
                "precursor_overhangs entries must be >= %d, got %d"
                % (min_overhang, item))
        if item not in seen:
            seen.add(item)
            cleaned.append(item)
    return tuple(cleaned)


def expand_tap_precursors(
        peptide,
        n_flank="",
        overhangs=DEFAULT_DEEPTAP_PRECURSOR_OVERHANGS,
        max_peptide_length=DEEPTAP_MAX_PEPTIDE_LENGTH):
    """Build valid N-terminally extended TAP precursor substrates for one epitope.

    Parameters
    ----------
    peptide : str
        Trimmed mature epitope sequence.
    n_flank : str
        Upstream N-terminal flanking sequence (immediately preceding P1).
    overhangs : iterable of int
        N-terminal overhang lengths ``k`` to evaluate (``k = 0`` yields the
        mature epitope itself).
    max_peptide_length : int
        Upper length bound supported by DeepTAP (at most 17).

    Returns
    -------
    list of str
        Deduplicated valid precursor sequences of length ``<= max_peptide_length``.
    """
    peptide = peptide.strip().upper()
    n_flank = n_flank.strip().upper() if n_flank else ""
    precursors = []
    seen = set()
    for k in overhangs:
        if k == 0:
            candidate = peptide
        else:
            if len(n_flank) < k:
                continue
            candidate = n_flank[-k:] + peptide
        if len(candidate) > max_peptide_length:
            continue
        if candidate not in seen:
            seen.add(candidate)
            precursors.append(candidate)
    return precursors


class DeepTAP(AlleleFreePredictor):
    """Wrapper for the DeepTAP TAP-transport predictor.

    Parameters
    ----------
    task_type : str
        ``"cla"`` (classification; ``score`` in 0-1, higher = stronger TAP
        binding) or ``"reg"`` (regression; also fills ``value`` with the
        predicted affinity in nM, lower = stronger). Default ``"cla"``.
    deeptap_home : str, optional
        Path to a DeepTAP checkout. Resolved from the argument, then
        ``$DEEPTAP_HOME``, then ``~/DeepTAP``.
    deeptap_python : str, optional
        Interpreter that can run DeepTAP (has torch + pytorch-lightning).
        Resolved from the argument, then ``$DEEPTAP_PYTHON``, then the current
        interpreter (``sys.executable``).
    max_peptide_length : int
        Peptides longer than this are rejected. Capped at DeepTAP's hard limit
        of 17. Default 17.
    precursor_overhangs : tuple of int
        N-terminal overhang lengths ``k`` evaluated as ``n_flank[-k:] + peptide``
        when ``n_flanks`` are supplied (or in :meth:`predict_proteins`).
        Default ``(0, 1, 2, 3, 4)``.
    aggregation : str
        How to aggregate across valid precursors when ``n_flanks`` are supplied:
        ``"max"`` (default; takes max ``score`` and min affinity ``value``) or
        ``"mean"``.
    """

    @classmethod
    def capabilities(cls) -> PredictorCapabilities:
        """Return DeepTAP's GPU/MPS/CPU execution capabilities."""
        return PredictorCapabilities(
            supported_backends=("cuda", "mps", "cpu"),
            supports_multi_gpu=True,
            min_vram_bytes=256 * MIB,
            host_ram_per_worker_bytes=1 * GIB,
            default_batch_size_by_backend=(
                ("cuda", 8192),
                ("mps", 4096),
                ("cpu", 1024),
            ),
            multi_gpu_min_workload=50_000,
        )

    @classmethod
    def fetch(cls, version=None, data_dir=None):
        """Fetch the pinned DeepTAP code and weights."""
        from .artifacts import fetch
        return fetch("deeptap", version=version, data_dir=data_dir)

    mhc_class = "I"
    uses_flanking_sequences = True
    default_peptide_lengths = DEFAULT_CLASS_I_PEPTIDE_LENGTHS
    predictor_version = DEEPTAP_REVISION

    def __init__(
            self,
            task_type="cla",
            deeptap_home=None,
            deeptap_python=None,
            max_peptide_length=DEEPTAP_MAX_PEPTIDE_LENGTH,
            precursor_overhangs=DEFAULT_DEEPTAP_PRECURSOR_OVERHANGS,
            aggregation="max",
            *,
            device="auto",
            batch_size="auto",
            num_workers="auto",
            precision=None,
            backend="auto"):
        if task_type not in _TASK_TYPES:
            raise ValueError(
                "task_type must be one of %s, got %r"
                % (_TASK_TYPES, task_type))
        if max_peptide_length > DEEPTAP_MAX_PEPTIDE_LENGTH:
            raise ValueError(
                "DeepTAP pads peptides to %d residues; max_peptide_length "
                "cannot exceed that (got %d)"
                % (DEEPTAP_MAX_PEPTIDE_LENGTH, max_peptide_length))
        if aggregation not in _AGGREGATIONS:
            raise ValueError(
                "aggregation must be one of %s, got %r"
                % (_AGGREGATIONS, aggregation))
        if backend not in _BACKENDS:
            raise ValueError(
                "backend must be one of %s, got %r"
                % (_BACKENDS, backend))
        resolved_precision = resolve_precision(precision)
        plan = plan_execution(
            self.capabilities(),
            device=device,
            num_workers=num_workers,
            batch_size=batch_size,
            predictor_name=type(self).__name__,
        )
        assert plan.batch_size is not None

        self.task_type = task_type
        self.deeptap_home = str(resolve_artifact_path("deeptap", deeptap_home))
        self._explicit_deeptap_python = bool(
            deeptap_python or os.environ.get("DEEPTAP_PYTHON")
        )
        self.deeptap_python = resolve_sidecar_python(deeptap_python, "DEEPTAP_PYTHON")
        self.max_peptide_length = max_peptide_length
        self.precursor_overhangs = normalize_precursor_overhangs(
            precursor_overhangs, min_overhang=0)
        self.aggregation = aggregation
        self.backend = backend
        self._requested_device = device
        self._requested_num_workers = num_workers
        self.execution_plan = plan
        self.device = plan.device
        self.num_workers = plan.num_workers
        self.batch_size: int = plan.batch_size
        self.precision = resolved_precision
        self._torch = None
        self._models = None

    def __str__(self):
        return (
            "DeepTAP(task_type=%r, precursor_overhangs=%r, aggregation=%r, "
            "deeptap_home=%r)"
            % (self.task_type, self.precursor_overhangs, self.aggregation,
               self.deeptap_home)
        )

    def _default_pred_kind(self):
        return Kind.tap_transport

    def protein_input_flank_lengths(self):
        """Return upstream/downstream flank residues needed for protein scanning."""
        return (max(self.precursor_overhangs), 0)

    def _check_peptides(self, peptides, *, enforce_length=True):
        for index, peptide in enumerate(peptides):
            if not peptide:
                raise ValueError("Empty peptide is not allowed")
            if enforce_length and len(peptide) > self.max_peptide_length:
                raise ValueError(
                    "DeepTAP supports peptides up to %d residues; got %r "
                    "(length %d)"
                    % (self.max_peptide_length, peptide, len(peptide)))
            invalid = set(peptide) - _VALID_AMINO_ACIDS
            if invalid:
                raise UnsupportedResidueError(
                    "Peptide %r contains characters DeepTAP cannot encode: %s"
                    % (peptide, "".join(sorted(invalid))),
                    peptides=(peptide,),
                    residues=invalid,
                    input_indices=(index,),
                    field="peptide",
                    predictor_name=self.__class__.__name__,
                )

    def _use_native_backend(self) -> bool:
        backend = getattr(self, "backend", "auto")
        if backend == "subprocess":
            return False
        if backend == "native":
            return True
        if getattr(self, "_explicit_deeptap_python", False):
            return False
        if importlib.util.find_spec("torch") is None:
            return False
        return _deeptap_has_native_checkpoints(self.deeptap_home, self.task_type)

    def _load_models_for_device(self, device_str: str):
        if device_str == getattr(self, "device", "cpu") and self._models is not None and self._torch is not None:
            return self._torch, self._models
        try:
            import torch
        except ImportError as error:
            raise ImportError(
                "Native DeepTAP inference requires PyTorch; install torch or "
                "set DEEPTAP_PYTHON for the subprocess backend"
            ) from error

        target_device = torch.device(device_str)
        cache_key = (
            os.path.realpath(self.deeptap_home),
            self.task_type,
            str(target_device),
        )
        with _CACHE_LOCK:
            cached = _MODEL_CACHE.get(cache_key)
        if cached is None:
            ckpt_paths = _deeptap_checkpoint_paths(self.deeptap_home, self.task_type)
            missing = [str(p) for p in ckpt_paths if not p.is_file()]
            if missing:
                raise FileNotFoundError(
                    f"Missing DeepTAP checkpoint(s): {', '.join(missing)}"
                )
            models = []
            for ckpt_path in ckpt_paths:
                try:
                    ckpt = torch.load(
                        ckpt_path, map_location="cpu", weights_only=True
                    )
                except TypeError:
                    ckpt = torch.load(ckpt_path, map_location="cpu")
                config = ckpt["hyper_parameters"]
                raw_sd = ckpt["state_dict"]
                model = _create_deeptap_module(torch, config)
                expected_keys = set(model.state_dict().keys())
                filtered_sd = {
                    k: v for k, v in raw_sd.items() if k in expected_keys
                }
                model.load_state_dict(filtered_sd, strict=True)
                model.eval()
                model = model.to(target_device)
                models.append(model)
            with _CACHE_LOCK:
                cached = _MODEL_CACHE.setdefault(cache_key, models)
        self._torch = torch
        return torch, cached

    def _score_unique_on_device(
            self,
            unique_peptides: list[str],
            device_str: str) -> list[float]:
        torch_mod, models = self._load_models_for_device(device_str)
        device = next(models[0].parameters()).device
        precision = getattr(self, "precision", "fp32")
        batch_size = getattr(self, "batch_size", 1024)
        scores: list[float] = []
        # cuDNN fused RNN kernels (nn.GRU / nn.LSTM) reject bfloat16 on CUDA
        # with CUDNN_STATUS_NOT_SUPPORTED across GPU generations (#1000).
        with torch_mod.inference_mode(), inference_autocast(
            torch_mod, device, precision, allow_cuda_bf16=False
        ):
            for start in range(0, len(unique_peptides), batch_size):
                chunk = unique_peptides[start:start + batch_size]
                encoded = encode_deeptap_peptides(chunk)
                tokens = move_tensor_to_device(
                    torch_mod.from_numpy(encoded), device
                ).long()
                fold_outputs = [model(tokens) for model in models]
                mean_scores = torch_mod.stack(fold_outputs, dim=0).mean(dim=0)
                scores.extend(float(x) for x in mean_scores.cpu().tolist())
        return scores

    def _run_deeptap_native_batch(self, unique_peptides: list[str]):
        if not unique_peptides:
            return {}
        req_dev = getattr(self, "_requested_device", None)
        if req_dev is not None:
            run_plan = plan_execution(
                self.capabilities(),
                device=req_dev,
                num_workers=getattr(self, "_requested_num_workers", "auto"),
                batch_size=self.batch_size,
                workload_size=len(unique_peptides),
                predictor_name=type(self).__name__,
                log_plan=False,
            )
            self.execution_plan = run_plan
            devices = run_plan.devices
        else:
            devices = (getattr(self, "device", "cpu"),)

        scores = shard_across_devices(
            unique_peptides,
            devices,
            lambda dev, shard: self._score_unique_on_device(shard, dev),
        )
        predictor_name = "deeptap_%s" % self.task_type
        identity = ModelIdentity(
            software_version=DEEPTAP_REVISION,
            model_name=predictor_name,
        ).identity_fields()
        is_reg = self.task_type == "reg"
        results = {}
        for peptide, score in zip(unique_peptides, scores, strict=True):
            value = _score_to_affinity_nm(score) if is_reg else None
            results[peptide] = [
                Prediction(
                    kind=Kind.tap_transport,
                    score=float(score),
                    peptide=peptide,
                    value=value,
                    predictor_name=predictor_name,
                    predictor_version=DEEPTAP_REVISION,
                    **identity,
                )
            ]
        return results

    def _run_deeptap_subprocess_batch(self, unique_peptides):
        """Execute upstream ``deeptap.py`` once on a deduplicated sequence list."""
        if not unique_peptides:
            return {}
        temp_dir = mkdtemp(prefix="mhctools", suffix="deeptap")
        # DeepTAP derives the output basename from the input filename up to the
        # first ".", so keep the stem dot-free.
        input_file_path = join(temp_dir, "deeptap_input.csv")
        output_file_path = join(
            temp_dir, "deeptap_input_DeepTAP_%s_predresult.csv" % self.task_type)
        rank_file_path = join(
            temp_dir,
            "deeptap_input_DeepTAP_%s_predresult_rank.csv" % self.task_type)
        pd.DataFrame({"peptide": unique_peptides}).to_csv(
            input_file_path, index=False)

        args = [
            self.deeptap_python,
            join(self.deeptap_home, "deeptap.py"),
            "-t", self.task_type,
            "-f", input_file_path,
            "-o", temp_dir,
        ]

        with CleanupFiles(
                filenames=[input_file_path, output_file_path, rank_file_path],
                directories=[temp_dir]):
            run_command(args, suppress_stderr=False)
            if not exists(output_file_path):
                raise ValueError(
                    "DeepTAP produced no output file %r" % output_file_path)
            preds_by_peptide = parse_deeptap_results(
                output_file_path, self.task_type)

        missing = [
            peptide for peptide in unique_peptides
            if peptide not in preds_by_peptide
        ]
        if missing:
            raise ValueError(
                "DeepTAP output missing %d requested peptide(s): %s"
                % (len(missing), ", ".join(repr(p) for p in missing[:5])))
        return preds_by_peptide

    def _run_deeptap_batch(self, unique_peptides):
        """Score a deduplicated peptide list via native PyTorch or CLI fallback."""
        if not unique_peptides:
            return {}
        if self._use_native_backend():
            return self._run_deeptap_native_batch(unique_peptides)
        return self._run_deeptap_subprocess_batch(unique_peptides)

    def precursor_sequences(self, peptide, n_flank):
        """List eligible substrates in the configured overhang order.

        Parameters
        ----------
        peptide, n_flank : str
            Mature peptide and observed upstream sequence in N to C order.

        Returns
        -------
        list of str
            Substrates within the model's length limits.
        """
        return expand_tap_precursors(
            peptide, n_flank, self.precursor_overhangs, self.max_peptide_length)

    def predict_precursors(self, peptides, n_flanks) -> list[dict[int, Prediction]]:
        """Score individual substrates before aggregation.

        Parameters
        ----------
        peptides, n_flanks : str or iterable of str
            Mature peptides and aligned upstream sequences. Use an empty
            string for a known protein N terminus.

        Returns
        -------
        list of dict of int to Prediction
            One mapping per occurrence, keyed by extension length. Each
            prediction names the actual substrate. An empty mapping means
            that no configured extension fits.
        """
        raw, upstream, _ = _check_flank_inputs(peptides, n_flanks)
        if upstream is None:
            raise ValueError("predict_precursors requires explicit n_flanks")
        peptide_list = [p.strip().upper() for p in raw]
        n_flank_list = [n.strip().upper() for n in upstream]
        self._check_peptides(peptide_list, enforce_length=False)
        substrates = []
        for index, (peptide, n_flank) in enumerate(zip(peptide_list, n_flank_list)):
            row_seqs = self.precursor_sequences(peptide, n_flank)
            used_k = max((len(seq) - len(peptide) for seq in row_seqs), default=0)
            if used_k > 0 and n_flank:
                used_flank = n_flank[-used_k:]
                invalid = set(used_flank) - _VALID_AMINO_ACIDS
                if invalid:
                    raise UnsupportedResidueError(
                        "N-flank %r for peptide %r contains characters DeepTAP "
                        "cannot encode: %s"
                        % (n_flank, peptide, "".join(sorted(invalid))),
                        peptides=(peptide,),
                        residues=invalid,
                        input_indices=(index,),
                        field="n_flank",
                        predictor_name=self.__class__.__name__,
                    )
            substrates.append(row_seqs)

        unique = dict.fromkeys(seq for row in substrates for seq in row)
        predictions = self._run_deeptap_batch(list(unique))
        return [
            {len(seq) - len(peptide): predictions[seq][0] for seq in row}
            for peptide, row in zip(peptide_list, substrates, strict=True)
        ]

    def predict(self, peptides, n_flanks=None, c_flanks=None):
        """Predict TAP transport for a list of peptides.

        Parameters
        ----------
        peptides : str or iterable of str
            Candidate epitope sequences.
        n_flanks : str or iterable of str, optional
            Upstream N-terminal flanking sequences, one per peptide. When
            supplied, DeepTAP evaluates N-extended precursors
            ``n_flank[-k:] + peptide`` across ``self.precursor_overhangs`` and
            aggregates scores back onto the trimmed mature peptide.
        c_flanks : str or iterable of str, optional
            Downstream C-terminal flanking sequences, accepted for interface
            parity with flank-aware predictors and recorded on each
            :class:`Prediction`.

        Returns
        -------
        list of PeptideResult
            One entry per input peptide, each holding a single
            ``Kind.tap_transport`` prediction on the mature peptide. When no
            requested precursor overhang fits within ``max_peptide_length`` or
            the supplied N-flank, the prediction has ``score=None`` and
            ``measurement_context.status == "missing"`` so DataFrame outputs
            preserve 1:1 row alignment.
        """
        raw_peptides, raw_n_flanks, raw_c_flanks = _check_flank_inputs(
            peptides, n_flanks, c_flanks)
        peptide_list = [p.strip().upper() for p in raw_peptides]
        if not peptide_list:
            return []

        if raw_n_flanks is None:
            self._check_peptides(peptide_list)
            unique_peps = list(dict.fromkeys(peptide_list))
            preds_by_peptide = self._run_deeptap_batch(unique_peps)
            return [
                PeptideResult(preds=tuple(
                    replace(pred, c_flank=raw_c_flanks[i].strip().upper())
                    if raw_c_flanks is not None else pred
                    for pred in preds_by_peptide[peptide]))
                for i, peptide in enumerate(peptide_list)
            ]

        n_flank_list = [f.strip().upper() for f in raw_n_flanks]
        c_flank_list = (
            [f.strip().upper() for f in raw_c_flanks]
            if raw_c_flanks is not None else [""] * len(peptide_list)
        )

        per_item_precursors = self.predict_precursors(peptide_list, n_flank_list)
        predictor_name = "deeptap_%s" % self.task_type
        identity = ModelIdentity(
            software_version=DEEPTAP_REVISION,
            model_name=predictor_name,
        ).identity_fields()
        results = []
        for peptide, n_flank, c_flank, precs in zip(
                peptide_list, n_flank_list, c_flank_list, per_item_precursors):
            if not precs:
                results.append(PeptideResult(preds=(Prediction(
                    kind=Kind.tap_transport,
                    score=None,
                    value=None,
                    peptide=peptide,
                    n_flank=n_flank,
                    c_flank=c_flank,
                    predictor_name=predictor_name,
                    predictor_version=DEEPTAP_REVISION,
                    **identity,
                ),)))
                continue
            prec_preds = precs.values()
            scores = [float(pr.score) for pr in prec_preds if pr.score is not None]
            agg_score = (
                max(scores) if self.aggregation == "max"
                else sum(scores) / len(scores)
            )
            agg_value = None
            if self.task_type == "reg":
                vals = [float(pr.value) for pr in prec_preds if pr.value is not None]
                if vals:
                    agg_value = (
                        min(vals) if self.aggregation == "max"
                        else sum(vals) / len(vals)
                    )
            results.append(PeptideResult(preds=(Prediction(
                kind=Kind.tap_transport,
                score=float(agg_score),
                value=agg_value,
                peptide=peptide,
                n_flank=n_flank,
                c_flank=c_flank,
                predictor_name=predictor_name,
                predictor_version=DEEPTAP_REVISION,
                **identity,
            ),)))
        return results

    def predict_proteins(
            self,
            sequence_dict,
            peptide_lengths=None,
            flank_length=None):
        """Predict TAP transport across peptides scanned from full protein sequences.

        Parameters
        ----------
        sequence_dict : dict or str
            Mapping of sequence names to protein amino-acid sequences (or one
            raw sequence string).
        peptide_lengths : iterable of int, optional
            Mature epitope lengths to scan. Default ``(8, 9, 10, 11, 12)``.
        flank_length : int, optional
            Residues of flanking context to record on each returned
            :class:`Prediction`. Defaults to ``max(self.precursor_overhangs)``.

        Returns
        -------
        dict mapping str -> list of PeptideResult
        """
        sequence_dict = _normalize_sequence_dict(sequence_dict)
        lengths = scan_lengths(
            self.default_peptide_lengths
            if peptide_lengths is None else peptide_lengths
        )

        max_k = max(self.precursor_overhangs)
        record_flank = max_k if flank_length is None else validate_flank_length(flank_length)
        n_flank_len = max(record_flank, max_k)
        contexts = _peptide_contexts(
            sequence_dict,
            lengths,
            n_flank_length=n_flank_len,
            c_flank_length=record_flank,
        )
        if not contexts:
            return {name: [] for name in sequence_dict}

        batch_results = self.predict(
            [ctx.peptide for ctx in contexts],
            n_flanks=[ctx.n_flank for ctx in contexts],
            c_flanks=[ctx.c_flank for ctx in contexts],
        )
        by_source = defaultdict(list)
        for name in sequence_dict:
            by_source[name] = []
        for ctx, result in zip(contexts, batch_results):
            recorded_n = ctx.n_flank[-record_flank:] if record_flank else ""
            recorded_c = ctx.c_flank[:record_flank] if record_flank else ""
            updated_preds = tuple(
                replace(
                    pred,
                    n_flank=recorded_n,
                    c_flank=recorded_c,
                    source_sequence_name=ctx.source_sequence_name,
                    offset=ctx.offset,
                )
                for pred in result.preds
            )
            by_source[ctx.source_sequence_name].append(
                PeptideResult(preds=updated_preds))
        return dict(by_source)

    def predict_proteins_dataframe(
            self,
            sequence_dict,
            peptide_lengths=None,
            flank_length=None,
            sample_name=""):
        """``predict_proteins()`` flattened to a DataFrame."""
        results = self.predict_proteins(
            sequence_dict,
            peptide_lengths=peptide_lengths,
            flank_length=flank_length,
        )
        return peptide_results_dataframe(results, sample_name)


def parse_deeptap_results(filename, task_type="cla"):
    """Parse a DeepTAP prediction CSV into ``{peptide: [Prediction]}``.

    DeepTAP's ``cla`` output has columns ``peptide,pred_score,pred_label`` and
    its ``reg`` output ``peptide,pred_score,pred_affinity,pred_label``. In both,
    ``pred_score`` is in 0-1 with higher = stronger TAP binding; in ``reg`` mode
    the predicted affinity (nM, lower = stronger) is also surfaced as ``value``.

    Parameters
    ----------
    filename : str
    task_type : str
        ``"cla"`` or ``"reg"`` — selects whether ``pred_affinity`` is expected.

    Returns
    -------
    dict mapping peptide -> list with a single Prediction
    """
    df = pd.read_csv(filename, keep_default_na=False)
    columns = list(df.columns)
    required = ["peptide", "pred_score"]
    if task_type == "reg":
        required.append("pred_affinity")
    missing = [c for c in required if c not in columns]
    if missing:
        raise ValueError(
            "DeepTAP output missing column(s) %s; got %s"
            % (missing, columns))

    predictor_name = "deeptap_%s" % task_type
    identity = ModelIdentity(
        software_version=DEEPTAP_REVISION,
        model_name=predictor_name,
    ).identity_fields()
    results = {}
    for row in df.itertuples(index=False):
        peptide = str(getattr(row, "peptide")).strip().upper()
        value = None
        if task_type == "reg":
            value = float(getattr(row, "pred_affinity"))
        results[peptide] = [Prediction(
            kind=Kind.tap_transport,
            score=float(getattr(row, "pred_score")),
            peptide=peptide,
            value=value,
            predictor_name=predictor_name,
            predictor_version=DEEPTAP_REVISION,
            **identity)]
    return results
