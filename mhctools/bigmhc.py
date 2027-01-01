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

"""
Wrapper for BigMHC (https://github.com/KarchinLab/bigmhc).

BigMHC offers two models:

* **BigMHC_EL** — pMHC presentation (eluted-ligand trained)
* **BigMHC_IM** — immunogenicity (transfer-learned on IFN-γ / MANAFEST)

Both are pan-allelic deep neural networks that accept peptides of any
length and produce a probability score (0–1).

Models are loaded lazily on first prediction and kept in memory for
subsequent calls.
"""

from contextlib import contextmanager, suppress
import importlib
import logging
import os
import sys
import threading

import numpy as np
import torch

from ._validation import (
    deduplicate_batch,
    normalize_pair_inputs,
    require_items,
    split_allele_inputs,
)
from .allele_normalization import parse_allele
from .artifacts import resolve_artifact_path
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
from .pred import (
    Kind,
    PeptideResult,
    Prediction,
    peptide_results_dataframe,
)
from .rank_calibration import resolve_rank_calibrator
from .unsupported_allele import UnsupportedAllele
from .wrapper_base import NewModelPredictorMixin, scan_protein_windows

logger = logging.getLogger(__name__)
BIGMHC_REVISION = "c7e37a249317704bf96a1e3881a7ece3c3c977a6"
_MKLDNN_LOCK = threading.Lock()
_IMPORT_LOCK = threading.Lock()
_CACHE_LOCK = threading.Lock()
_MHCENC_CACHE: dict[str, object] = {}
_MODEL_CACHE: dict[tuple[str, str, str], tuple[list, tuple]] = {}


def _clear_model_cache() -> int:
    with _CACHE_LOCK:
        count = len(_MODEL_CACHE)
        _MODEL_CACHE.clear()
        return count


def _reset_instance_models(instance) -> None:
    instance._models = None


register_model_cache("bigmhc", _clear_model_cache)

_BIGMHC_AMINO_ACIDS = "ACDEFGHIKLMNPQRSTVWY"
_BIGMHC_AA_LUT = np.zeros((256, 20), dtype=np.int8)
for _aa_idx, _aa in enumerate(_BIGMHC_AMINO_ACIDS):
    _BIGMHC_AA_LUT[ord(_aa), _aa_idx] = 1
    _BIGMHC_AA_LUT[ord(_aa.lower()), _aa_idx] = 1


def encode_bigmhc_peptides(peptides: list[str]) -> torch.Tensor:
    """Vectorized BigMHC one-hot encoding matching upstream ``encseq.dummy``.

    Parameters
    ----------
    peptides : list of str
        Equal-length peptide sequences. Standard amino acids are encoded as
        one-hot vectors in ``ACDEFGHIKLMNPQRSTVWY`` order; unknown characters
        (such as ``X``) encode as all zeros.

    Returns
    -------
    torch.Tensor
        Contiguous ``int8`` tensor of shape ``(len(peptides), 20 * L)``.
    """
    if not peptides:
        return torch.empty((0, 0), dtype=torch.int8)
    length = len(peptides[0])
    if any(len(pep) != length for pep in peptides):
        raise ValueError("All peptides in a batch must have the same length")
    if length == 0:
        return torch.empty((len(peptides), 0), dtype=torch.int8)
    try:
        raw = "".join(peptides).encode("ascii")
        codes = np.frombuffer(raw, dtype=np.uint8).reshape(len(peptides), length)
    except UnicodeEncodeError:
        codes = np.zeros((len(peptides), length), dtype=np.uint8)
        for row_idx, pep in enumerate(peptides):
            for col_idx, ch in enumerate(pep):
                code = ord(ch)
                if code < 256:
                    codes[row_idx, col_idx] = code
    encoded = _BIGMHC_AA_LUT[codes].reshape(len(peptides), length * 20)
    return torch.from_numpy(encoded)


def _validate_bigmhc_allele(allele):
    """Canonicalize and require a human HLA class I allele for BigMHC."""
    parsed = parse_allele(allele)
    canonical = parsed.to_string()
    if parsed.species_prefix != "HLA" or not parsed.is_class1:
        raise UnsupportedAllele(
            "BigMHC was trained on human HLA class I alleles only and does not "
            "support %r" % (canonical,))
    return canonical


@contextmanager
def _without_mkldnn():
    """Temporarily disable oneDNN/MKL-DNN CPU kernels without touching TF32 state.

    PyTorch 2.16 on macOS arm64 raises ``RuntimeError: could not create a
    primitive`` inside ``nn.LSTM`` when oneDNN is enabled (#885), while
    ``torch.backends.mkldnn.flags(enabled=False)`` emits a spurious Intel-GPU
    TF32 ``UserWarning`` on exit. Toggling ``enabled`` directly under a lock
    avoids both issues and restores the caller's original setting.
    """
    mkldnn = getattr(torch.backends, "mkldnn", None)
    if mkldnn is None:
        yield
        return
    with _MKLDNN_LOCK:
        previous = getattr(mkldnn, "enabled", False)
        if not previous:
            yield
            return
        mkldnn.enabled = False
        try:
            yield
        finally:
            mkldnn.enabled = previous


def _import_bigmhc_modules(bigmhc_dir):
    """Import BigMHC's internal modules by temporarily adding src/ to sys.path."""
    src_dir = os.path.join(bigmhc_dir, "src")
    with _IMPORT_LOCK:
        added = src_dir not in sys.path
        if added:
            sys.path.insert(0, src_dir)
        try:
            # BigMHC modules use bare imports (e.g. "from bigmhc import BigMHC")
            bigmhc_mod = importlib.import_module("bigmhc")
            mhcenc_mod = importlib.import_module("mhcenc")
            encseq_mod = importlib.import_module("encseq")
            return bigmhc_mod, mhcenc_mod, encseq_mod
        finally:
            if added:
                with suppress(ValueError):
                    sys.path.remove(src_dir)


class _BigMHCBatch:
    """Encoded equal-length batch of pMHC pairs and their original row indices."""

    __slots__ = ("allele_ids", "mhc", "pep", "row_indices")

    def __init__(self, row_indices, mhc, pep, allele_ids=None):
        self.row_indices = row_indices
        self.mhc = mhc
        self.pep = pep
        self.allele_ids = allele_ids

    def __len__(self):
        return len(self.row_indices)


class _BigMHCPairDataset(torch.utils.data.Dataset):
    """Length-grouped inference dataset matching BigMHC's upstream encoding.

    Groups pairs by peptide length (ascending) and splits each length group
    into contiguous batches of at most ``max_batch_size`` rows without calling
    upstream ``dataset.Dataset.makebats()`` (which invokes pandas' deprecated
    ``DataFrame.reset_index(inplace=True, drop=True)`` under pandas 3.1+).

    When ``encpep`` is ``None`` (the default production path), peptide batches
    are encoded in one vectorized NumPy lookup via
    :func:`encode_bigmhc_peptides` and unique allele encodings are cached once
    in :attr:`allele_bank` so GPU inference can gather alleles on-device.
    """

    def __init__(
            self,
            peptides,
            alleles,
            mhcenc,
            encpep=None,
            max_batch_size=4096,
            *,
            defer_mhc=False):
        if max_batch_size < 1:
            raise ValueError(
                "max_batch_size must be >= 1, got %r" % (max_batch_size,))
        self._peptides = [str(pep).upper() for pep in peptides]
        self._alleles = list(alleles)
        if len(self._peptides) != len(self._alleles):
            raise ValueError(
                "peptides length %d != alleles length %d"
                % (len(self._peptides), len(self._alleles)))
        self._mhcenc = mhcenc
        self._encpep = encpep
        self._defer_mhc = bool(defer_mhc)

        self.allele_bank = None
        self._allele_ids = None
        if self._encpep is None and self._alleles:
            unique_alleles = list(dict.fromkeys(self._alleles))
            allele_to_id = {allele: idx for idx, allele in enumerate(unique_alleles)}
            self._allele_ids = [allele_to_id[allele] for allele in self._alleles]
            self.allele_bank = torch.stack(
                [mhcenc[allele] for allele in unique_alleles]
            )

        indices_by_len = {}
        for idx, pep in enumerate(self._peptides):
            indices_by_len.setdefault(len(pep), []).append(idx)

        self._batches = []
        for length in sorted(indices_by_len):
            idxs = indices_by_len[length]
            for start in range(0, len(idxs), max_batch_size):
                self._batches.append(idxs[start:start + max_batch_size])

    def __len__(self):
        return len(self._batches)

    def __getitem__(self, index):
        row_indices = self._batches[index]
        if self._encpep is None:
            batch_peps = [self._peptides[i] for i in row_indices]
            pep = encode_bigmhc_peptides(batch_peps)
            assert self._allele_ids is not None and self.allele_bank is not None
            allele_ids = torch.tensor(
                [self._allele_ids[i] for i in row_indices], dtype=torch.long
            )
            mhc = None if self._defer_mhc else self.allele_bank.index_select(0, allele_ids)
            return _BigMHCBatch(
                row_indices=row_indices, mhc=mhc, pep=pep, allele_ids=allele_ids
            )
        mhc = torch.stack([self._mhcenc[self._alleles[i]] for i in row_indices])
        pep = torch.stack([self._encpep(self._peptides[i]) for i in row_indices])
        return _BigMHCBatch(row_indices=row_indices, mhc=mhc, pep=pep)


class BigMHC(NewModelPredictorMixin):
    """Wrapper for BigMHC presentation and immunogenicity predictions.

    Models are loaded lazily on the first call to :meth:`predict` and
    kept in memory for all subsequent calls.

    Parameters
    ----------
    alleles : list of str
        HLA alleles (e.g. ``["HLA-A*02:01", "HLA-B*07:02"]``).
    mode : str
        ``"el"`` for presentation or ``"im"`` for immunogenicity.
    bigmhc_path : str, optional
        Path to the cloned BigMHC repository root.
    device : str, default "auto"
        PyTorch device (``"auto"``, ``"cuda"``, ``"cuda:<idx>"``, ``"mps"``,
        or ``"cpu"``). ``"auto"`` selects CUDA, Apple Silicon MPS, or CPU via
        :func:`~mhctools.plan_execution`.
    max_batch_size : int or "auto", default "auto"
        Maximum peptides per inference batch. ``"auto"`` resolves from
        :meth:`capabilities` for the chosen backend (8192 on CUDA, 4096 on
        MPS, 1024 on CPU).
    batch_size : int, optional
        Uniform alias for ``max_batch_size``. Passing both ``batch_size`` and
        an explicit ``max_batch_size`` raises ``ValueError``.
    """

    VALID_MODES = ("el", "im")
    uses_flanking_sequences = False
    default_peptide_lengths = DEFAULT_CLASS_I_PEPTIDE_LENGTHS
    mhc_class = "I"
    mhc_dependence = "single_allele"
    _disable_mkldnn = False

    @classmethod
    def capabilities(cls) -> PredictorCapabilities:
        """Return BigMHC's hardware backend preferences and batch-size defaults."""
        return PredictorCapabilities(
            supported_backends=("cuda", "mps", "cpu"),
            supports_multi_gpu=True,
            min_vram_bytes=2 * GIB,
            host_ram_per_worker_bytes=2 * GIB,
            default_batch_size_by_backend=(("cuda", 8192), ("mps", 4096), ("cpu", 1024)),
            multi_gpu_min_workload=10_000,
        )

    @classmethod
    def class_kind_support(cls):
        return {
            Kind.pMHC_presentation: {
                "mhc_dependence": "single_allele",
                "mhc_class": "I",
            }
        }

    @classmethod
    def fetch(cls, version=None, data_dir=None, accept_license=False):
        """Fetch the pinned BigMHC code and weights."""
        from .artifacts import fetch
        return fetch(
            "bigmhc",
            version=version,
            data_dir=data_dir,
            accept_license=accept_license)

    def __init__(self, alleles, mode="el", bigmhc_path=None, device="auto",
                 max_batch_size="auto", batch_size=None, num_workers="auto",
                 rank_calibrator=None, precision=None):
        alleles = split_allele_inputs(alleles)
        require_items(alleles, str, "MHC alleles")
        if mode not in self.VALID_MODES:
            raise ValueError(
                "mode must be one of %s, got %r" % (self.VALID_MODES, mode))
        if batch_size is not None and max_batch_size != "auto":
            raise ValueError("Pass either batch_size or max_batch_size, not both")
        self.mode = mode
        self.precision = resolve_precision(precision)
        requested_batch = batch_size if batch_size is not None else max_batch_size
        plan = plan_execution(
            self.capabilities(),
            device=device,
            num_workers=num_workers,
            batch_size=requested_batch,
            predictor_name=self._model_name,
        )
        assert plan.batch_size is not None
        try:
            self._torch_device = torch.device(plan.device)
        except (RuntimeError, TypeError, ValueError) as exc:
            raise ValueError(f"Invalid PyTorch device {plan.device!r}: {exc}") from exc
        self.alleles = list(dict.fromkeys(_validate_bigmhc_allele(a) for a in alleles))
        self.bigmhc_dir = str(resolve_artifact_path("bigmhc", bigmhc_path))
        self._requested_device = device
        self._requested_num_workers = num_workers
        self.execution_plan = plan
        self.device = plan.device
        self.num_workers = plan.num_workers
        self.max_batch_size: int = plan.batch_size
        self.batch_size: int = plan.batch_size
        self.predictor_version = BIGMHC_REVISION
        self.model_identity = ModelIdentity(
            software_version=BIGMHC_REVISION,
            model_name=self._model_name,
        )
        self.rank_calibrator = (
            resolve_rank_calibrator("bigmhc_el", rank_calibrator)
            if mode == "el"
            else (
                None if rank_calibrator in (None, False)
                else resolve_rank_calibrator("bigmhc_im", rank_calibrator)
            )
        )

        # Lazy-loaded state
        self._models = None
        self._mhcenc = None
        self._modules = None
        self._disable_mkldnn = False

    def __str__(self):
        loaded = "loaded" if self._models is not None else "not loaded"
        return "BigMHC(mode=%s, alleles=%s, %s)" % (
            self.mode, self.alleles, loaded)

    def _default_pred_kind(self):
        if self.mode == "im":
            return Kind.immunogenicity
        return Kind.pMHC_presentation

    def kind_support(self):
        return {
            self._default_pred_kind(): {
                "mhc_dependence": "single_allele",
                "mhc_class": "I",
            }
        }

    def _predictor_name(self):
        return "bigmhc_%s" % self.mode

    @property
    def _model_name(self):
        return "BigMHC_EL" if self.mode == "el" else "BigMHC_IM"

    # ------------------------------------------------------------------
    # Model loading (lazy, cached)
    # ------------------------------------------------------------------

    def _load_models_for_device(self, device_str):
        """Load or retrieve cached BigMHC models for *device_str*."""
        if device_str == self.device and self._models is not None:
            assert self._modules is not None
            return self._models, self._mhcenc, self._modules

        real_dir = os.path.realpath(self.bigmhc_dir)
        target_device = (
            getattr(self, "_torch_device", torch.device(device_str))
            if device_str == self.device
            else torch.device(device_str)
        )
        cache_key = (real_dir, self.mode, str(target_device))

        with _CACHE_LOCK:
            cached = _MODEL_CACHE.get(cache_key)
            cached_mhcenc = _MHCENC_CACHE.get(real_dir)
            if cached is not None and cached_mhcenc is not None:
                return cached[0], cached_mhcenc, cached[1]

        modules = _import_bigmhc_modules(self.bigmhc_dir)
        bigmhc_mod, mhcenc_mod, _ = modules

        with _CACHE_LOCK:
            mhcenc = _MHCENC_CACHE.get(real_dir)
        if mhcenc is None:
            pseudoseqs = os.path.join(self.bigmhc_dir, "data", "pseudoseqs.csv")
            mhcenc = mhcenc_mod.MHCEncoder.read(pseudoseqs)
            with _CACHE_LOCK:
                mhcenc = _MHCENC_CACHE.setdefault(real_dir, mhcenc)

        models_dir = os.path.join(self.bigmhc_dir, "models")
        el_dirs = [
            os.path.join(models_dir, "bat%d" % (2 ** x))
            for x in range(9, 16)
        ]
        if self.mode == "im":
            model_dirs = [os.path.join(d, "im") for d in el_dirs]
        else:
            model_dirs = el_dirs

        models = []
        for d in model_dirs:
            model = bigmhc_mod.BigMHC.load(d)
            model.eval()
            model = model.to(target_device)
            models.append(model)

        with _CACHE_LOCK:
            cached = _MODEL_CACHE.setdefault(cache_key, (models, modules))
        return cached[0], mhcenc, cached[1]

    def _ensure_loaded(self):
        """Load models and MHC encoder on first use, sharing immutable state across instances."""
        if self._models is not None:
            return
        models, mhcenc, modules = self._load_models_for_device(self.device)
        self._models = models
        self._mhcenc = mhcenc
        self._modules = modules
        track_loaded_instance(self, _reset_instance_models)

    # ------------------------------------------------------------------
    # Core prediction (in-process)
    # ------------------------------------------------------------------

    def _forward_model(self, model, mhc, pep, device):
        """Run one BigMHC ensemble member, retrying without oneDNN on LSTM primitive errors."""
        if self._disable_mkldnn and device.type == "cpu":
            with _without_mkldnn():
                out, _ = model(mhc=mhc, pep=pep)
            return out
        try:
            out, _ = model(mhc=mhc, pep=pep)
            return out
        except RuntimeError as exc:
            mkldnn = getattr(torch.backends, "mkldnn", None)
            if (
                device.type != "cpu"
                or "could not create a primitive" not in str(exc)
                or not getattr(mkldnn, "enabled", False)
            ):
                raise
            logger.debug(
                "Retrying BigMHC CPU LSTM inference with oneDNN disabled after: %s",
                exc,
            )
            self._disable_mkldnn = True
            with _without_mkldnn():
                out, _ = model(mhc=mhc, pep=pep)
            return out

    def _score_unique_on_device(self, unique_pairs, device_str):
        """Run one shard of unique ``(peptide, allele)`` pairs on *device_str*."""
        models, mhcenc, modules = self._load_models_for_device(device_str)
        _, _, encseq_mod = modules
        uniq_peps = [pair[0] for pair in unique_pairs]
        uniq_alleles = [pair[1] for pair in unique_pairs]
        encpep_fn = getattr(encseq_mod, "dummy", None)
        use_fast_path = (
            encpep_fn is None
            or getattr(encpep_fn, "__module__", "") == "encseq"
        )
        data = _BigMHCPairDataset(
            peptides=uniq_peps,
            alleles=uniq_alleles,
            mhcenc=mhcenc,
            encpep=None if use_fast_path else encpep_fn,
            max_batch_size=self.max_batch_size,
            defer_mhc=use_fast_path,
        )
        batches = (
            data
            if use_fast_path
            else torch.utils.data.DataLoader(
                data, batch_size=None, shuffle=False, num_workers=0
            )
        )
        allele_bank_by_dev: dict[torch.device, torch.Tensor] = {}

        unique_scores = [0.0] * len(unique_pairs)
        with torch.inference_mode():
            for bat in batches:
                dev_inputs: dict[torch.device, tuple[torch.Tensor, torch.Tensor]] = {}
                out_stack = []
                for model in models:
                    dev = next(model.parameters()).device
                    pair_tensors = dev_inputs.get(dev)
                    if pair_tensors is None:
                        if bat.mhc is None and data.allele_bank is not None:
                            dev_bank = allele_bank_by_dev.get(dev)
                            if dev_bank is None:
                                dev_bank = move_tensor_to_device(data.allele_bank, dev)
                                allele_bank_by_dev[dev] = dev_bank
                            assert bat.allele_ids is not None
                            mhc_dev = dev_bank.index_select(
                                0, move_tensor_to_device(bat.allele_ids, dev)
                            )
                        else:
                            mhc_dev = move_tensor_to_device(bat.mhc, dev)
                        pep_dev = move_tensor_to_device(bat.pep, dev)
                        pair_tensors = (mhc_dev, pep_dev)
                        dev_inputs[dev] = pair_tensors
                    # BigMHC's BiLSTM layers use cuDNN RNN kernels, which
                    # reject bfloat16 autocast on CUDA (#1000).
                    with inference_autocast(
                        torch,
                        dev,
                        getattr(self, "precision", "fp32"),
                        allow_cuda_bf16=False,
                    ):
                        out = self._forward_model(
                            model, pair_tensors[0], pair_tensors[1], dev
                        )
                    out_stack.append(torch.sigmoid(out.float()))
                ensemble_out = torch.mean(torch.stack(out_stack), dim=0)
                batch_scores = ensemble_out.cpu().reshape(-1).tolist()
                for row_idx, score in zip(bat.row_indices, batch_scores):
                    unique_scores[row_idx] = score
        return unique_scores

    def _predict_raw(self, peptides, alleles):
        """Run BigMHC in-process on deduplicated pairs, sharding across GPUs if planned."""
        if not peptides and not alleles:
            return []
        self._ensure_loaded()

        def _score_unique(unique_pairs):
            req_dev = getattr(self, "_requested_device", None)
            if req_dev is not None:
                run_plan = plan_execution(
                    self.capabilities(),
                    device=req_dev,
                    num_workers=getattr(self, "_requested_num_workers", "auto"),
                    batch_size=self.max_batch_size,
                    workload_size=len(unique_pairs),
                    predictor_name=self._model_name,
                    log_plan=False,
                )
                self.execution_plan = run_plan
                devices = run_plan.devices
            else:
                devices = (self.device,)
            return shard_across_devices(
                unique_pairs,
                devices,
                lambda dev, shard: self._score_unique_on_device(shard, dev),
            )

        pair_keys = [
            (str(pep).upper(), allele)
            for pep, allele in zip(peptides, alleles, strict=True)
        ]
        return deduplicate_batch(pair_keys, _score_unique)

    # ------------------------------------------------------------------
    # Public API
    # ------------------------------------------------------------------

    def predict_pairs(self, peptides, alleles=None):
        """Predict scores for explicit peptide/allele pairs.

        Parameters
        ----------
        peptides : list of str or iterable of (str, str)
            Peptides to score. If *alleles* is omitted, this must be an
            iterable of ``(peptide, allele)`` pairs.
        alleles : list of str, optional
            Alleles parallel to *peptides*.

        Returns
        -------
        list of PeptideResult
            One entry per input pair, in order; each contains one Prediction.
        """
        peptide_list, raw_alleles = normalize_pair_inputs(peptides, alleles)
        allele_cache: dict[str, str] = {}
        allele_list = []
        for allele in raw_alleles:
            canonical = allele_cache.get(allele)
            if canonical is None:
                canonical = _validate_bigmhc_allele(allele)
                allele_cache[allele] = canonical
            allele_list.append(canonical)
        if not peptide_list:
            return []

        scores = self._predict_raw(peptide_list, allele_list)
        if len(scores) != len(peptide_list):
            raise ValueError(
                "BigMHC returned %d scores for %d peptide/allele pairs"
                % (len(scores), len(peptide_list)))

        kind = self._default_pred_kind()
        name = self._predictor_name()
        version = getattr(self, "predictor_version", BIGMHC_REVISION)
        identity = getattr(
            self,
            "model_identity",
            ModelIdentity(software_version=version, model_name=self._model_name),
        ).identity_fields()
        calibrator = getattr(self, "rank_calibrator", None)
        results = []
        for peptide, allele, score in zip(peptide_list, allele_list, scores):
            score_val = float(score)
            rank = (
                calibrator.percentile_rank(score_val, allele, mhc_class="I")
                if calibrator is not None
                else None
            )
            results.append(PeptideResult(preds=(Prediction(
                kind=kind,
                score=score_val,
                percentile_rank=rank,
                peptide=peptide,
                allele=allele,
                predictor_name=name,
                predictor_version=version,
                **identity,
            ),)))
        return results

    def predict_pairs_dataframe(self, peptides, alleles=None, sample_name=""):
        """``predict_pairs()`` flattened to a DataFrame."""
        return peptide_results_dataframe(
            self.predict_pairs(peptides, alleles), sample_name)

    def predict(self, peptides):
        """Predict scores for peptides against all alleles.

        Parameters
        ----------
        peptides : list of str

        Returns
        -------
        list of PeptideResult
            One entry per peptide; each contains one Prediction per allele.
        """
        peptides = self._normalize_peptides(peptides)
        if not self.alleles:
            raise ValueError("BigMHC requires at least one allele")
        if not peptides:
            return []

        pairs = []
        for pep in peptides:
            for allele in self.alleles:
                pairs.append((pep, allele))
        flat_results = self.predict_pairs(pairs)

        idx = 0
        results = []
        for _ in peptides:
            preds = []
            for _ in self.alleles:
                preds.extend(flat_results[idx].preds)
                idx += 1
            results.append(PeptideResult(preds=tuple(preds)))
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


class BigMHC_EL(BigMHC):
    """BigMHC in presentation (eluted-ligand) mode."""

    def __init__(self, alleles, bigmhc_path=None, device="auto",
                 max_batch_size="auto", batch_size=None, num_workers="auto",
                 rank_calibrator=None, precision=None):
        BigMHC.__init__(
            self, alleles, mode="el", bigmhc_path=bigmhc_path,
            device=device, max_batch_size=max_batch_size,
            batch_size=batch_size, num_workers=num_workers,
            rank_calibrator=rank_calibrator, precision=precision)


class BigMHC_IM(BigMHC):
    """BigMHC in immunogenicity mode."""

    @classmethod
    def class_kind_support(cls):
        return {
            Kind.immunogenicity: {
                "mhc_dependence": "single_allele",
                "mhc_class": "I",
            }
        }

    def __init__(self, alleles, bigmhc_path=None, device="auto",
                 max_batch_size="auto", batch_size=None, num_workers="auto",
                 rank_calibrator=None, precision=None):
        BigMHC.__init__(
            self, alleles, mode="im", bigmhc_path=bigmhc_path,
            device=device, max_batch_size=max_batch_size,
            batch_size=batch_size, num_workers=num_workers,
            rank_calibrator=rank_calibrator, precision=precision)
