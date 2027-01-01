# Copyright (c) 2026 Mount Sinai School of Medicine
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0

"""Thin in-process wrapper for the CapHLA EL and BA model ensembles.

CapHLA predicts peptide presentation (EL) and binding affinity (BA) for human
and mouse MHC class I and II. Its MIT-licensed model definitions and five-fold
weights are fetched as a pinned upstream snapshot; mhctools supplies an
import-safe API, deterministic in-process batching, allele normalization, and
canonical :class:`~mhctools.pred.Prediction` outputs.

Upstream: https://github.com/changyunjian/CapHLA
Cite: Chang and Wu, Briefings in Bioinformatics 2025, bbae595.
"""

import csv
from importlib import util
import os
from pathlib import Path
import re
import threading

import numpy as np

from ._validation import deduplicate_batch, normalize_pair_inputs, split_allele_inputs
from .artifacts import resolve_artifact_path
from .allele_formats import caphla_allele_key
from .allele_normalization import parse_allele
from .base_predictor import DEFAULT_CLASS_I_PEPTIDE_LENGTHS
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
from .optional_backend import ModelIdentity
from .pred import Kind, PeptideResult, Prediction, peptide_results_dataframe
from .rank_calibration import resolve_rank_calibrator
from .unsupported_allele import UnsupportedAllele
from .unsupported_residue import UnsupportedResidueError
from .wrapper_base import NewModelPredictorMixin, scan_protein_windows


CAPHLA_REVISION = "33ebdd6ce6dadbbb1c66b026ce4b5d81dbf3a831"
CAPHLA_PEPTIDE_LENGTHS = tuple(range(7, 26))
_AMINO_ACIDS = "ACDEFGHIKLMNPQRSTVWYX"
_AMINO_ACID_INDEX = {amino_acid: i for i, amino_acid in enumerate(_AMINO_ACIDS)}
_CAPHLA_PAD_INDEX = _AMINO_ACID_INDEX["X"]
_CAPHLA_ASCII_LUT = np.full(256, _CAPHLA_PAD_INDEX, dtype=np.uint8)
for _aa, _idx in _AMINO_ACID_INDEX.items():
    _CAPHLA_ASCII_LUT[ord(_aa)] = _idx
    _CAPHLA_ASCII_LUT[ord(_aa.lower())] = _idx
_CAPHLA_ASCII_LUT.setflags(write=False)
# Upstream CapHLA HLA_library.csv lists mouse class II alleles with a slash
# between the species prefix and locus (e.g. "H-2/IAb") alongside "H2-IAb".
_CAPHLA_MOUSE_SLASH_RE = re.compile(r"^(H-?2)/(I[AE][A-Za-z0-9]+)$")
_CACHE_LOCK = threading.Lock()
_HLA_LIBRARY_CACHE: dict[tuple[str, int, int], dict[str, str]] = {}
_MODEL_CACHE: dict[tuple[str, str, str], list] = {}


def _clear_model_cache() -> int:
    with _CACHE_LOCK:
        count = len(_MODEL_CACHE)
        _MODEL_CACHE.clear()
        return count


def _reset_instance_models(instance) -> None:
    instance._models = {}


register_model_cache("caphla", _clear_model_cache)


def encode_caphla_indices(sequences, max_length):
    """Vectorized ASCII-LUT encoding of padded sequences to ``(N, max_length)`` uint8."""
    seq_list = list(sequences)
    if not seq_list:
        return np.empty((0, max_length), dtype=np.uint8)
    joined = "".join(seq.ljust(max_length, "X") for seq in seq_list)
    raw = np.frombuffer(joined.encode("ascii"), dtype=np.uint8).reshape(
        len(seq_list), max_length
    )
    return _CAPHLA_ASCII_LUT[raw]


def normalize_caphla_allele(allele):
    """Return lossless canonical identity, native CapHLA key, and MHC class."""
    raw = str(allele).strip() if isinstance(allele, str) else allele
    if isinstance(raw, str):
        raw = _CAPHLA_MOUSE_SLASH_RE.sub(r"\1-\2", raw)
    parsed = parse_allele(raw)
    return (parsed.to_string(), caphla_allele_key(parsed),
            "II" if parsed.is_class2 else "I")


def _load_upstream_class(path, module_name, class_name):
    spec = util.spec_from_file_location(module_name, path)
    if spec is None or spec.loader is None:
        raise ImportError("Could not load CapHLA module at %s" % path)
    module = util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return getattr(module, class_name)


def _affinity_nm(score):
    """Invert CapHLA's ``1 - log(IC50) / log(50000)`` BA transform."""
    return 50000.0 ** (1.0 - float(score))


class CapHLA(NewModelPredictorMixin):
    """CapHLA presentation and binding-affinity predictor.

    Parameters
    ----------
    alleles : list of str
        Human HLA or mouse H-2 class-I/class-II alleles.
    mode : str
        ``"el"`` for presentation, ``"ba"`` for affinity, or ``"both"``.
    caphla_path : str, optional
        Manual CapHLA checkout. Otherwise uses ``CAPHLA_HOME``, ``~/CapHLA``,
        or the snapshot installed by :meth:`fetch`.
    device : str, default "auto"
        PyTorch device (``"auto"``, ``"cuda"``, ``"cuda:<idx>"``, ``"mps"``,
        or ``"cpu"``). ``"auto"`` selects CUDA, Apple Silicon MPS, or CPU via
        :func:`~mhctools.plan_execution`.
    batch_size : int or "auto", default "auto"
        Number of explicit peptide/allele pairs per inference batch. ``"auto"``
        resolves from :meth:`capabilities` (2048 on CUDA, 1024 on MPS, 256 on
        CPU).
    """

    VALID_MODES = ("el", "ba", "both")
    uses_flanking_sequences = False
    mhc_class = "both"
    mhc_dependence = "single_allele"
    default_peptide_lengths: tuple[int, ...] = (*DEFAULT_CLASS_I_PEPTIDE_LENGTHS, 15)

    @classmethod
    def capabilities(cls) -> PredictorCapabilities:
        """Return CapHLA's hardware backend preferences and batch-size defaults."""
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
                "mhc_class": "both",
            },
            Kind.pMHC_affinity: {
                "mhc_dependence": "single_allele",
                "mhc_class": "both",
            },
        }

    @classmethod
    def fetch(cls, version=None, data_dir=None):
        """Fetch the pinned CapHLA source and EL/BA weights."""
        from .artifacts import fetch
        return fetch("caphla", version=version, data_dir=data_dir)

    def __init__(
            self,
            alleles,
            mode="both",
            caphla_path=None,
            device="auto",
            batch_size="auto",
            num_workers="auto",
            rank_calibrator=None,
            precision=None):
        alleles = split_allele_inputs(alleles)
        if not alleles:
            raise ValueError("CapHLA requires at least one allele")
        if mode not in self.VALID_MODES:
            raise ValueError(
                "mode must be one of %s, got %r" % (self.VALID_MODES, mode))
        resolved_precision = resolve_precision(precision)
        plan = plan_execution(
            self.capabilities(),
            device=device,
            num_workers=num_workers,
            batch_size=batch_size,
            predictor_name=type(self).__name__,
        )
        assert plan.batch_size is not None

        self.mode = mode
        self.caphla_home = str(resolve_artifact_path("caphla", caphla_path))
        self._requested_device = device
        self._requested_num_workers = num_workers
        self.execution_plan = plan
        self.device = plan.device
        self.num_workers = plan.num_workers
        self.batch_size: int = plan.batch_size
        self.precision = resolved_precision
        self.predictor_version = CAPHLA_REVISION
        self.rank_calibrator = (
            resolve_rank_calibrator("caphla_el", rank_calibrator)
            if "el" in self._active_modes()
            else None
        )
        self._hla_library = self._load_hla_library()

        deduped = {}
        for allele in alleles:
            canonical, key, mhc_class = normalize_caphla_allele(allele)
            deduped.setdefault(canonical, (key, mhc_class))
        self.alleles = list(deduped)
        self._allele_keys = [item[0] for item in deduped.values()]
        self._mhc_classes = {item[1] for item in deduped.values()}
        if self._mhc_classes == {"I"}:
            self.default_peptide_lengths = DEFAULT_CLASS_I_PEPTIDE_LENGTHS
        elif self._mhc_classes == {"II"}:
            self.default_peptide_lengths = (15,)
        else:
            self.default_peptide_lengths = (*DEFAULT_CLASS_I_PEPTIDE_LENGTHS, 15)
        self._validate_allele_keys(self._allele_keys)

        self._torch = None
        self._models = {}

    def __str__(self):
        loaded = "loaded" if self._models else "not loaded"
        return "CapHLA(mode=%s, alleles=%s, %s)" % (
            self.mode, self.alleles, loaded)

    def _active_modes(self):
        return ("el", "ba") if self.mode == "both" else (self.mode,)

    def kind_support(self):
        mhc_class = (
            next(iter(self._mhc_classes))
            if len(self._mhc_classes) == 1 else "both")
        result = {}
        if "el" in self._active_modes():
            result[Kind.pMHC_presentation] = {
                "mhc_dependence": "single_allele",
                "mhc_class": mhc_class,
            }
        if "ba" in self._active_modes():
            result[Kind.pMHC_affinity] = {
                "mhc_dependence": "single_allele",
                "mhc_class": mhc_class,
            }
        return result

    def _load_hla_library(self):
        path = Path(self.caphla_home) / "HLA_library.csv"
        if not path.is_file():
            raise FileNotFoundError("CapHLA HLA_library.csv not found: %s" % path)
        real_path = os.path.realpath(path)
        st = os.stat(real_path)
        cache_key = (real_path, st.st_mtime_ns, st.st_size)
        with _CACHE_LOCK:
            cached = _HLA_LIBRARY_CACHE.get(cache_key)
        if cached is not None:
            return cached
        with path.open(newline="") as input_file:
            rows = csv.DictReader(input_file)
            library = {
                row["Allele Name"]: row["MHC pseudo-seq"] for row in rows}
        if not library:
            raise ValueError("CapHLA HLA_library.csv is empty")
        with _CACHE_LOCK:
            return _HLA_LIBRARY_CACHE.setdefault(cache_key, library)

    def _validate_allele_keys(self, allele_keys):
        unsupported = [key for key in allele_keys if key not in self._hla_library]
        if unsupported:
            raise UnsupportedAllele(
                "Allele(s) unsupported by CapHLA: %s" %
                ", ".join(unsupported))

    def _load_models_for_device(self, device_str):
        if device_str == self.device and all(
                mode in self._models for mode in self._active_modes()):
            return self._models
        try:
            import torch
        except ImportError as error:
            raise ImportError(
                "CapHLA requires PyTorch; install torch") from error

        definitions = {
            "el": ("EL_model.py", "_mhctools_caphla_el", "CapHLA_EL"),
            "ba": ("BA_model.py", "_mhctools_caphla_ba", "CapHLA_BA"),
        }
        real_home = os.path.realpath(self.caphla_home)
        device = torch.device(device_str)
        loaded: dict[str, list] = {}
        for mode in self._active_modes():
            cache_key = (real_home, mode, str(device))
            with _CACHE_LOCK:
                cached = _MODEL_CACHE.get(cache_key)
            if cached is not None:
                loaded[mode] = cached
                continue
            filename, module_name, class_name = definitions[mode]
            model_class = _load_upstream_class(
                str(Path(self.caphla_home) / filename), module_name, class_name)
            models = []
            for fold in range(5):
                params_path = Path(self.caphla_home) / "params" / (
                    "%s_fold%d.params" % (mode, fold))
                if not params_path.is_file():
                    raise FileNotFoundError(
                        "CapHLA checkpoint not found: %s" % params_path)
                model = model_class().to(device)
                try:
                    state = torch.load(
                        str(params_path), map_location=device, weights_only=True)
                except TypeError:
                    state = torch.load(str(params_path), map_location=device)
                model.load_state_dict(state)
                model.eval()
                models.append(model)
            with _CACHE_LOCK:
                loaded[mode] = _MODEL_CACHE.setdefault(cache_key, models)
        self._torch = torch
        return loaded

    def _ensure_loaded(self):
        missing_modes = [
            mode for mode in self._active_modes() if mode not in self._models]
        if not missing_modes:
            return
        self._models = self._load_models_for_device(self.device)
        track_loaded_instance(self, _reset_instance_models)

    def _encode(self, sequences, max_length):
        torch = self._torch
        assert torch is not None
        indices = encode_caphla_indices(sequences, max_length)
        values = torch.from_numpy(indices).to(dtype=torch.long)
        return torch.nn.functional.one_hot(
            values, num_classes=len(_AMINO_ACIDS))

    def _check_peptides(self, peptides):
        for index, peptide in enumerate(peptides):
            if len(peptide) not in CAPHLA_PEPTIDE_LENGTHS:
                raise ValueError(
                    "CapHLA supports peptide lengths 7-25, got %d-mer %r" % (
                        len(peptide), peptide))
            invalid = set(peptide) - set(_AMINO_ACIDS[:-1])
            if invalid:
                raise UnsupportedResidueError(
                    "CapHLA peptide %r has invalid amino acid(s): %s" % (
                        peptide, "".join(sorted(invalid))),
                    peptides=(peptide,),
                    residues=invalid,
                    input_indices=(index,),
                    field="peptide",
                    predictor_name=self.__class__.__name__,
                )

    def _score_unique_on_device(self, unique_pairs, device_str, active_modes):
        models_by_mode = self._load_models_for_device(device_str)
        torch_mod = self._torch
        assert torch_mod is not None
        device = torch_mod.device(device_str)
        uniq_peps = [pair[0] for pair in unique_pairs]
        uniq_keys = [pair[1] for pair in unique_pairs]
        unique_alleles = list(dict.fromkeys(uniq_keys))
        allele_to_id = {key: idx for idx, key in enumerate(unique_alleles)}
        pair_allele_ids = np.fromiter(
            (allele_to_id[key] for key in uniq_keys),
            dtype=np.int64,
            count=len(uniq_keys),
        )
        mhc_bank_indices = encode_caphla_indices(
            [self._hla_library[key] for key in unique_alleles],
            34,
        )
        per_mode = {mode: [] for mode in active_modes}
        num_classes = len(_AMINO_ACIDS)
        with torch_mod.inference_mode():
            allele_bank_ids = move_tensor_to_device(
                torch_mod.from_numpy(mhc_bank_indices), device
            ).long()
            allele_bank = torch_mod.nn.functional.one_hot(
                allele_bank_ids, num_classes=num_classes
            )
            with inference_autocast(torch_mod, device, getattr(self, "precision", "fp32")):
                for start in range(0, len(uniq_peps), self.batch_size):
                    stop = start + self.batch_size
                    pep_indices = encode_caphla_indices(uniq_peps[start:stop], 25)
                    pep_ids = move_tensor_to_device(
                        torch_mod.from_numpy(pep_indices), device
                    ).long()
                    peptide_tensor = torch_mod.nn.functional.one_hot(
                        pep_ids, num_classes=num_classes
                    )
                    batch_allele_ids = move_tensor_to_device(
                        torch_mod.from_numpy(pair_allele_ids[start:stop]), device
                    )
                    mhc_tensor = allele_bank.index_select(0, batch_allele_ids)
                    if "el" in per_mode:
                        fold_scores = [
                            torch_mod.softmax(
                                model(peptide_tensor, mhc_tensor).float(), dim=1
                            )[:, 1]
                            for model in models_by_mode["el"]
                        ]
                        scores = torch_mod.stack(fold_scores).mean(dim=0)
                        per_mode["el"].extend(scores.cpu().tolist())
                    if "ba" in per_mode:
                        fold_scores = [
                            model(peptide_tensor, mhc_tensor).float()
                            for model in models_by_mode["ba"]
                        ]
                        scores = torch_mod.stack(fold_scores).mean(dim=0)
                        per_mode["ba"].extend(scores.cpu().tolist())
        return [
            tuple(per_mode[mode][i] for mode in active_modes)
            for i in range(len(unique_pairs))
        ]

    def _predict_raw(self, peptides, allele_keys):
        self._ensure_loaded()
        active_modes = self._active_modes()
        if not peptides:
            return {mode: [] for mode in active_modes}

        def _score_unique(unique_pairs):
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
                lambda dev, shard: self._score_unique_on_device(
                    shard, dev, active_modes
                ),
            )

        pair_keys = list(zip(peptides, allele_keys, strict=True))
        expanded = deduplicate_batch(pair_keys, _score_unique)
        return {
            mode: [row[mode_idx] for row in expanded]
            for mode_idx, mode in enumerate(active_modes)
        }

    def predict_pairs(self, peptides, alleles=None):
        """Predict explicit peptide/allele pairs, preserving order and duplicates."""
        peptide_list, allele_list = normalize_pair_inputs(peptides, alleles)
        if not peptide_list:
            return []
        self._check_peptides(peptide_list)

        allele_cache: dict[str, tuple[str, str, str]] = {}
        canonical_alleles = []
        allele_keys = []
        allele_classes = []
        for allele in allele_list:
            cached = allele_cache.get(allele)
            if cached is None:
                cached = normalize_caphla_allele(allele)
                allele_cache[allele] = cached
            canonical_alleles.append(cached[0])
            allele_keys.append(cached[1])
            allele_classes.append(cached[2])
        self._validate_allele_keys(allele_keys)
        outputs = self._predict_raw(peptide_list, allele_keys)

        el_identity = ModelIdentity(
            software_version=CAPHLA_REVISION,
            model_name="caphla_el",
        ).identity_fields()
        ba_identity = ModelIdentity(
            software_version=CAPHLA_REVISION,
            model_name="caphla_ba",
        ).identity_fields()
        calibrator = getattr(self, "rank_calibrator", None)
        results = []
        for index, (peptide, allele, mhc_class) in enumerate(zip(
                peptide_list, canonical_alleles, allele_classes)):
            predictions = []
            if "el" in outputs:
                el_score = float(outputs["el"][index])
                el_rank = (
                    calibrator.percentile_rank(el_score, allele, mhc_class=mhc_class)
                    if calibrator is not None
                    else None
                )
                predictions.append(Prediction(
                    kind=Kind.pMHC_presentation,
                    score=el_score,
                    percentile_rank=el_rank,
                    peptide=peptide,
                    allele=allele,
                    predictor_name="caphla_el",
                    predictor_version=CAPHLA_REVISION,
                    **el_identity,
                ))
            if "ba" in outputs:
                score = float(outputs["ba"][index])
                predictions.append(Prediction(
                    kind=Kind.pMHC_affinity,
                    score=score,
                    value=_affinity_nm(score),
                    peptide=peptide,
                    allele=allele,
                    predictor_name="caphla_ba",
                    predictor_version=CAPHLA_REVISION,
                    **ba_identity,
                ))
            results.append(PeptideResult(preds=tuple(predictions)))
        return results

    def predict_pairs_dataframe(self, peptides, alleles=None, sample_name=""):
        """Flatten :meth:`predict_pairs` to one canonical row per output kind."""
        return peptide_results_dataframe(
            self.predict_pairs(peptides, alleles), sample_name)

    def predict(self, peptides):
        """Predict each peptide against every configured allele."""
        peptide_list = self._normalize_peptides(peptides)
        pairs = [
            (peptide, allele)
            for peptide in peptide_list
            for allele in self.alleles
        ]
        flat_results = self.predict_pairs(pairs)
        outputs_per_pair = len(self._active_modes())
        results = []
        index = 0
        for _ in peptide_list:
            predictions = []
            for _ in self.alleles:
                predictions.extend(flat_results[index].preds)
                index += 1
            if len(predictions) != len(self.alleles) * outputs_per_pair:
                raise RuntimeError("CapHLA returned an unexpected number of outputs")
            results.append(PeptideResult(preds=tuple(predictions)))
        return results

    def predict_proteins(self, sequence_dict, peptide_lengths=None):
        """Scan protein sequences and score all windows across configured alleles."""
        return scan_protein_windows(self, sequence_dict, peptide_lengths=peptide_lengths)

    def predict_proteins_dataframe(
            self, sequence_dict, peptide_lengths=None, sample_name=""):
        """``predict_proteins()`` flattened to a DataFrame."""
        return peptide_results_dataframe(
            self.predict_proteins(sequence_dict, peptide_lengths=peptide_lengths),
            sample_name,
        )


class CapHLA_EL(CapHLA):
    """CapHLA presentation-only ensemble."""

    @classmethod
    def class_kind_support(cls):
        return {
            Kind.pMHC_presentation: {
                "mhc_dependence": "single_allele",
                "mhc_class": "both",
            }
        }

    def __init__(
            self, alleles, caphla_path=None, device="auto", batch_size="auto",
            num_workers="auto", rank_calibrator=None, precision=None):
        CapHLA.__init__(
            self,
            alleles=alleles,
            mode="el",
            caphla_path=caphla_path,
            device=device,
            batch_size=batch_size,
            num_workers=num_workers,
            rank_calibrator=rank_calibrator,
            precision=precision)


class CapHLA_BA(CapHLA):
    """CapHLA binding-affinity-only ensemble."""

    @classmethod
    def class_kind_support(cls):
        return {
            Kind.pMHC_affinity: {
                "mhc_dependence": "single_allele",
                "mhc_class": "both",
            }
        }

    def __init__(
            self, alleles, caphla_path=None, device="auto", batch_size="auto",
            num_workers="auto", precision=None):
        CapHLA.__init__(
            self,
            alleles=alleles,
            mode="ba",
            caphla_path=caphla_path,
            device=device,
            batch_size=batch_size,
            num_workers=num_workers,
            precision=precision)
