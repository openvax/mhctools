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

    __slots__ = ("mhc", "pep", "row_indices")

    def __init__(self, row_indices, mhc, pep):
        self.row_indices = row_indices
        self.mhc = mhc
        self.pep = pep

    def __len__(self):
        return len(self.row_indices)


class _BigMHCPairDataset(torch.utils.data.Dataset):
    """Length-grouped inference dataset matching BigMHC's upstream encoding.

    Groups pairs by peptide length (ascending) and splits each length group
    into contiguous batches of at most ``max_batch_size`` rows without calling
    upstream ``dataset.Dataset.makebats()`` (which invokes pandas' deprecated
    ``DataFrame.reset_index(inplace=True, drop=True)`` under pandas 3.1+).
    """

    def __init__(self, peptides, alleles, mhcenc, encpep, max_batch_size):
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
    device : str
        PyTorch device string. Default ``"cpu"``.
    max_batch_size : int
        Maximum peptides per inference batch. Default 4096.
    """

    VALID_MODES = ("el", "im")
    uses_flanking_sequences = False
    default_peptide_lengths = DEFAULT_CLASS_I_PEPTIDE_LENGTHS
    mhc_class = "I"
    mhc_dependence = "single_allele"
    _disable_mkldnn = False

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

    def __init__(self, alleles, mode="el", bigmhc_path=None, device="cpu",
                 max_batch_size=4096, rank_calibrator=None):
        alleles = split_allele_inputs(alleles)
        require_items(alleles, str, "MHC alleles")
        if mode not in self.VALID_MODES:
            raise ValueError(
                "mode must be one of %s, got %r" % (self.VALID_MODES, mode))
        try:
            self._torch_device = torch.device(device)
        except (RuntimeError, TypeError, ValueError) as exc:
            raise ValueError(f"Invalid PyTorch device {device!r}: {exc}") from exc
        self.alleles = list(dict.fromkeys(_validate_bigmhc_allele(a) for a in alleles))
        self.mode = mode
        self.bigmhc_dir = str(resolve_artifact_path("bigmhc", bigmhc_path))
        self.device = device
        self.max_batch_size = max_batch_size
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

    def _ensure_loaded(self):
        """Load models and MHC encoder on first use, sharing immutable state across instances."""
        if self._models is not None:
            return

        real_dir = os.path.realpath(self.bigmhc_dir)
        target_device = getattr(self, "_torch_device", torch.device(self.device))
        cache_key = (real_dir, self.mode, str(target_device))

        with _CACHE_LOCK:
            cached = _MODEL_CACHE.get(cache_key)
            cached_mhcenc = _MHCENC_CACHE.get(real_dir)
            if cached is not None and cached_mhcenc is not None:
                self._models, self._modules = cached
                self._mhcenc = cached_mhcenc
                return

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
        self._models, self._modules = cached
        self._mhcenc = mhcenc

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

    def _predict_raw(self, peptides, alleles):
        """Run BigMHC in-process on deduplicated pairs. Returns list of float scores."""
        if not peptides and not alleles:
            return []
        self._ensure_loaded()
        assert self._modules is not None
        assert self._models is not None
        _, _, encseq_mod = self._modules
        models = self._models

        def _score_unique(unique_pairs):
            uniq_peps = [pair[0] for pair in unique_pairs]
            uniq_alleles = [pair[1] for pair in unique_pairs]
            data = _BigMHCPairDataset(
                peptides=uniq_peps,
                alleles=uniq_alleles,
                mhcenc=self._mhcenc,
                encpep=encseq_mod.dummy,
                max_batch_size=self.max_batch_size,
            )
            loader = torch.utils.data.DataLoader(
                data, batch_size=None, shuffle=False, num_workers=0)

            unique_scores = [0.0] * len(unique_pairs)
            with torch.no_grad():
                for bat in loader:
                    out_stack = []
                    for model in models:
                        dev = next(model.parameters()).device
                        out = self._forward_model(
                            model, bat.mhc.to(dev), bat.pep.to(dev), dev
                        )
                        out_stack.append(torch.sigmoid(out))
                    ensemble_out = torch.mean(torch.stack(out_stack), dim=0)
                    batch_scores = ensemble_out.cpu().reshape(-1).tolist()
                    for row_idx, score in zip(bat.row_indices, batch_scores):
                        unique_scores[row_idx] = score
            return unique_scores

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

    def __init__(self, alleles, bigmhc_path=None, device="cpu",
                 max_batch_size=4096, rank_calibrator=None):
        BigMHC.__init__(
            self, alleles, mode="el", bigmhc_path=bigmhc_path,
            device=device, max_batch_size=max_batch_size,
            rank_calibrator=rank_calibrator)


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

    def __init__(self, alleles, bigmhc_path=None, device="cpu",
                 max_batch_size=4096, rank_calibrator=None):
        BigMHC.__init__(
            self, alleles, mode="im", bigmhc_path=bigmhc_path,
            device=device, max_batch_size=max_batch_size,
            rank_calibrator=rank_calibrator)
