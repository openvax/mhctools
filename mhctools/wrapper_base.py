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

"""Shared helpers for predictors that emit the new ``PeptideResult`` model
directly, rather than going through ``BasePredictor``/``BindingPrediction``.

``NewModelPredictorMixin`` holds the members that were otherwise copy-pasted
across the standalone wrappers (``predict_dataframe``, ``supported_kinds``,
``__repr__``, peptide normalization). ``AlleleFreePredictor`` adds the
allele-independent ``kind_support`` shape used by Calis, DeepTAP, and ERAMER.
"""

from collections.abc import Iterable
from dataclasses import replace
import inspect
from typing import TYPE_CHECKING, Any

from ._validation import deduplicate_batch, normalize_flanks, normalize_peptides, scan_lengths
from .pred import PeptideResult, peptide_results_dataframe


def scan_protein_windows(
        predictor: Any,
        sequence_dict: Any,
        peptide_lengths: Any = None,
        *,
        n_flank_length: int = 0,
        c_flank_length: int = 0) -> dict[str, list[PeptideResult]]:
    """Scan protein sequences into fixed-length windows and score with ``predictor``.

    Thin shared helper for :class:`NewModelPredictorMixin` predictors (such as
    ``BigMHC``, ``CapHLA``, ``CheckpointPredictor``, ``DeepMHCIIpro``, and
    ``GraphPMHC``) without introducing a deep inheritance hierarchy.
    Deduplicates unique window keys before calling ``predictor.predict()``,
    preserves zero-window proteins as empty lists, and attaches
    ``source_sequence_name`` and ``offset`` to every returned
    :class:`~mhctools.Prediction`.
    """
    from .base_predictor import _normalize_sequence_dict, _peptide_contexts

    sources = _normalize_sequence_dict(sequence_dict)
    raw_lengths = (
        getattr(predictor, "default_peptide_lengths", None)
        if peptide_lengths is None else peptide_lengths
    )
    if raw_lengths is None:
        raise ValueError(
            "Must either provide 'peptide_lengths' argument or set "
            "'default_peptide_lengths'")
    lengths = scan_lengths(raw_lengths)
    use_flanks = bool(n_flank_length or c_flank_length)
    contexts = _peptide_contexts(
        sources,
        lengths,
        n_flank_length=n_flank_length,
        c_flank_length=c_flank_length,
    )
    by_source: dict[str, list[PeptideResult]] = {name: [] for name in sources}
    if not contexts:
        return by_source
    if use_flanks:
        batch_results = deduplicate_batch(
            [(ctx.peptide, ctx.n_flank, ctx.c_flank) for ctx in contexts],
            lambda unique_items: predictor.predict(
                [item[0] for item in unique_items],
                n_flanks=[item[1] for item in unique_items],
                c_flanks=[item[2] for item in unique_items],
            ),
        )
    else:
        batch_results = deduplicate_batch(
            [ctx.peptide for ctx in contexts],
            lambda unique_peptides: predictor.predict(unique_peptides),
        )
    for ctx, result in zip(contexts, batch_results, strict=True):
        updated_preds = tuple(
            replace(
                pred,
                source_sequence_name=ctx.source_sequence_name,
                offset=ctx.offset,
            )
            for pred in result.preds
        )
        by_source[ctx.source_sequence_name].append(
            PeptideResult(preds=updated_preds))
    return by_source


class NewModelPredictorMixin:
    """Members shared by every new-model wrapper (allele-free or not)."""

    if TYPE_CHECKING:
        def kind_support(self) -> dict[Any, dict[str, str]]: ...
        def predict(self, peptides: Any, *args: Any, **kwargs: Any) -> Any: ...

    def __repr__(self):
        return str(self)

    @property
    def supported_kinds(self):
        """Prediction kind strings this predictor can emit."""
        return tuple(self.kind_support())

    @staticmethod
    def _normalize_peptides(peptides):
        """Accept a single string or an iterable of strings; strip + upper-case each."""
        return normalize_peptides(peptides)

    def predict_dataframe(self, peptides, sample_name="", n_flanks=None,
                          c_flanks=None, **kwargs):
        """``predict()`` flattened to a DataFrame.

        Forwards ``n_flanks``, ``c_flanks``, and any extra keyword arguments
        (such as ``reference_peptides``, ``variant_positions``, or
        ``abundances``) when ``predict()`` accepts them. When ``n_flanks`` or
        ``c_flanks`` are supplied for a predictor whose ``predict()`` does not
        accept flanking arguments, their types and alignment against
        ``peptides`` are still validated before calling ``predict()``.
        """
        if not isinstance(sample_name, str):
            raise TypeError(
                f"sample_name must be str, got {type(sample_name).__name__}")
        sig = inspect.signature(self.predict)
        params = sig.parameters
        accepts_var_kw = any(
            p.kind == inspect.Parameter.VAR_KEYWORD for p in params.values()
        )
        call_kwargs = dict(kwargs)
        accepts_n = accepts_var_kw or "n_flanks" in params
        accepts_c = accepts_var_kw or "c_flanks" in params
        if (n_flanks is not None and not accepts_n) or (
                c_flanks is not None and not accepts_c):
            if isinstance(peptides, str) or not isinstance(peptides, Iterable):
                peptide_count = 1
            else:
                peptides = list(peptides)
                peptide_count = len(peptides)
            if n_flanks is not None and not accepts_n:
                normalize_flanks(n_flanks, peptide_count, name="n_flanks")
            if c_flanks is not None and not accepts_c:
                normalize_flanks(c_flanks, peptide_count, name="c_flanks")
        if n_flanks is not None and accepts_n:
            call_kwargs["n_flanks"] = n_flanks
        if c_flanks is not None and accepts_c:
            call_kwargs["c_flanks"] = c_flanks
        return peptide_results_dataframe(
            self.predict(peptides, **call_kwargs), sample_name)


class AlleleFreePredictor(NewModelPredictorMixin):
    """Base for allele-independent new-model predictors.

    Subclasses set ``mhc_class`` and implement ``_default_pred_kind()`` plus the
    scoring in ``predict()``; peptide length/character validation stays with the
    subclass since each tool has its own bounds and messages.
    """

    mhc_class = "none"
    mhc_dependence = "none"

    if TYPE_CHECKING:
        def _default_pred_kind(self) -> Any: ...

    def kind_support(self):
        return {
            self._default_pred_kind(): {
                "mhc_dependence": "none",
                "mhc_class": self.mhc_class,
            },
        }
