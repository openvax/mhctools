# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#       http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

"""Compose heterogeneous ``mhctools`` predictors onto one uniform API surface.

:class:`PredictorPanel` combines any set of peptide-level predictors (MHC
binding/presentation/stability, proteasomal/endolysosomal processing, wrapped
per-bond :class:`~mhctools.CleavagePeptidePredictor`, immunogenicity,
foreignness, peptide half-life, uptake, paired SNV/TESLA/fitness models, or
peptide+TCR models) into a single object exposing the same ``predict()``,
``predict_dataframe()``, ``predict_proteins()``, and ``kind_support()``
interface.
"""

from __future__ import annotations

from collections import defaultdict
from dataclasses import replace
import inspect
from typing import Any, Iterable, Sequence

import pandas as pd

from .base_predictor import _normalize_sequence_dict, _peptide_contexts
from .cleavage_peptide import CleavagePeptidePredictor
from .pred import COLUMNS, PeptideResult, canonical_kind
from .processing_predictor import ProcessingPredictor
from .wrapper_base import NewModelPredictorMixin

_MHC_DEPENDENCE_ORDER = {
    "none": 0,
    "single_allele": 1,
    "haplotype": 2,
    "mhc_group": 3,
}


def _merge_mhc_class(first: str, second: str) -> str:
    if first == second:
        return first
    if first == "none":
        return second
    if second == "none":
        return first
    return "both"


def _merge_mhc_dependence(first: str, second: str) -> str:
    if first == second:
        return first
    return (
        first
        if _MHC_DEPENDENCE_ORDER.get(first, 0) >= _MHC_DEPENDENCE_ORDER.get(second, 0)
        else second
    )


def merge_peptide_results(
        result_lists: Sequence[Sequence[PeptideResult]],
) -> list[PeptideResult]:
    """Merge aligned ``list[PeptideResult]`` outputs from multiple predictors.

    Parameters
    ----------
    result_lists : sequence of sequence of PeptideResult
        One result list per predictor, each of the same length and in the same
        peptide order.

    Returns
    -------
    list of PeptideResult
        One combined :class:`PeptideResult` per input peptide containing all
        predictions from every predictor in order.
    """
    lists = [list(results) for results in result_lists]
    if not lists:
        return []
    expected_len = len(lists[0])
    for idx, res_list in enumerate(lists[1:], start=1):
        if len(res_list) != expected_len:
            raise ValueError(
                f"Predictor {idx} returned {len(res_list)} result(s), expected "
                f"{expected_len} to match predictor 0")
    return [
        PeptideResult.merge(*(res_list[pos] for res_list in lists))
        for pos in range(expected_len)
    ]


def _predict_signature_info(predictor) -> tuple[set[str], bool]:
    if isinstance(predictor, PredictorPanel):
        accepted_names: set[str] = {"n_flanks", "c_flanks"}
        accepts_var_kw = False
        for member in predictor.predictors:
            m_names, m_var_kw = _predict_signature_info(member)
            accepted_names.update(m_names)
            accepts_var_kw = accepts_var_kw or m_var_kw
        return accepted_names, accepts_var_kw
    sig = inspect.signature(predictor.predict)
    params = sig.parameters
    accepts_var_kw = any(
        p.kind == inspect.Parameter.VAR_KEYWORD for p in params.values()
    )
    accepted_names = {
        name for name, p in params.items()
        if p.kind in (
            inspect.Parameter.POSITIONAL_OR_KEYWORD,
            inspect.Parameter.KEYWORD_ONLY,
        )
    }
    return accepted_names, accepts_var_kw


def _invoke_member_predict(
        predictor,
        peptides,
        *,
        n_flanks=None,
        c_flanks=None,
        extra_kwargs: dict[str, Any],
) -> list[PeptideResult]:
    accepted, accepts_var_kw = _predict_signature_info(predictor)
    call_kwargs: dict[str, Any] = {}
    if n_flanks is not None and (accepts_var_kw or "n_flanks" in accepted):
        call_kwargs["n_flanks"] = n_flanks
    if c_flanks is not None and (accepts_var_kw or "c_flanks" in accepted):
        call_kwargs["c_flanks"] = c_flanks
    for key, value in extra_kwargs.items():
        if accepts_var_kw or key in accepted:
            call_kwargs[key] = value
    return list(predictor.predict(peptides, **call_kwargs))


class PredictorPanel(NewModelPredictorMixin):
    """Run multiple heterogeneous ``mhctools`` predictors through one uniform API.

    Each member predictor is called with only the keyword arguments its own
    ``predict()`` method accepts (for example ``n_flanks``/``c_flanks`` for
    flank-aware models, ``reference_peptides`` for SNV/TESLA/fitness models,
    ``abundances`` for TESLA, or ``tcrs``/``mhc`` for peptide+TCR models), and
    all resulting :class:`~mhctools.Prediction` objects are merged per peptide
    into a single ``list[PeptideResult]``.

    Parameters
    ----------
    predictors : iterable of predictor objects
        One or more peptide-level ``mhctools`` predictors implementing
        ``predict(peptides, ...)`` and ``kind_support()``. Per-bond cleavage
        models (such as :class:`~mhctools.PhageScout` or
        :class:`~mhctools.ITCellCleavage`) should first be wrapped with
        :class:`~mhctools.CleavagePeptidePredictor`.
    default_peptide_lengths : int or list of int, optional
        Default peptide lengths used by :meth:`predict_proteins` when
        ``peptide_lengths`` is omitted.
    """

    def __init__(
            self,
            predictors: Iterable[Any],
            *,
            default_peptide_lengths=None):
        members = tuple(predictors)
        if not members:
            raise ValueError("PredictorPanel requires at least one predictor")
        for member in members:
            if not callable(getattr(member, "predict", None)):
                raise TypeError(
                    f"PredictorPanel member {member!r} does not implement predict()")
            if not callable(getattr(member, "kind_support", None)):
                raise TypeError(
                    f"PredictorPanel member {member.__class__.__name__} does not "
                    f"implement kind_support(). If it is a per-bond cleavage model, "
                    f"wrap it with CleavagePeptidePredictor(model, scoring=...) first."
                )
            sig = inspect.signature(member.predict)
            positional = [
                p for p in sig.parameters.values()
                if p.kind in (
                    inspect.Parameter.POSITIONAL_ONLY,
                    inspect.Parameter.POSITIONAL_OR_KEYWORD,
                )
            ]
            if positional and positional[0].name == "tcrs":
                raise TypeError(
                    f"{member.__class__.__name__}.predict(tcrs) scores TCRs "
                    f"against one fixed pMHC target rather than accepting peptides, "
                    f"so it cannot be combined in a peptide-level PredictorPanel."
                )

        if default_peptide_lengths is not None:
            if isinstance(default_peptide_lengths, int):
                default_peptide_lengths = [default_peptide_lengths]
            else:
                default_peptide_lengths = list(default_peptide_lengths)
            if not default_peptide_lengths:
                raise ValueError("default_peptide_lengths must be non-empty")

        self.predictors = members
        self.default_peptide_lengths = default_peptide_lengths

    def __len__(self) -> int:
        return len(self.predictors)

    def __iter__(self):
        return iter(self.predictors)

    def __str__(self) -> str:
        names = ", ".join(p.__class__.__name__ for p in self.predictors)
        return f"PredictorPanel([{names}])"

    def kind_support(self) -> dict[str, dict[str, str]]:
        """Merged prediction-kind metadata across all member predictors."""
        merged: dict[str, dict[str, str]] = {}
        for member in self.predictors:
            for kind, info in member.kind_support().items():
                key = canonical_kind(kind)
                if key not in merged:
                    merged[key] = {
                        "mhc_dependence": info["mhc_dependence"],
                        "mhc_class": info["mhc_class"],
                    }
                else:
                    merged[key] = {
                        "mhc_dependence": _merge_mhc_dependence(
                            merged[key]["mhc_dependence"], info["mhc_dependence"]
                        ),
                        "mhc_class": _merge_mhc_class(
                            merged[key]["mhc_class"], info["mhc_class"]
                        ),
                    }
        return merged

    def predictors_for_kind(self, kind: str) -> tuple[Any, ...]:
        """Return all member predictors whose ``kind_support()`` includes ``kind``."""
        target = canonical_kind(kind)
        return tuple(
            member for member in self.predictors
            if target in {canonical_kind(k) for k in member.kind_support()}
        )

    def _validate_extra_kwargs(self, extra_kwargs: dict[str, Any]) -> None:
        if not extra_kwargs:
            return
        all_accepted: set[str] = set()
        any_var_kw = False
        for member in self.predictors:
            accepted, accepts_var_kw = _predict_signature_info(member)
            all_accepted.update(accepted)
            if accepts_var_kw:
                any_var_kw = True
        if any_var_kw:
            return
        unknown = sorted(set(extra_kwargs) - all_accepted)
        if unknown:
            raise TypeError(
                f"No predictor in {self} accepts keyword argument(s): "
                f"{', '.join(unknown)}"
            )

    def predict(
            self,
            peptides,
            n_flanks=None,
            c_flanks=None,
            **kwargs) -> list[PeptideResult]:
        """Run every member predictor and merge results per input peptide.

        Parameters
        ----------
        peptides : str or iterable of str
            Input peptide sequence(s).
        n_flanks, c_flanks : str or iterable of str, optional
            Optional flanking sequences forwarded to flank-aware members.
        **kwargs
            Additional model-specific keyword arguments (such as
            ``reference_peptides``, ``variant_positions``, ``abundances``,
            ``tcrs``, ``mhc``, ``on_unsupported``, or ``mode``) forwarded only
            to members whose ``predict()`` signature accepts them. Unknown
            arguments accepted by no member raise ``TypeError``.

        Returns
        -------
        list of PeptideResult
            One merged :class:`PeptideResult` per input peptide.
        """
        self._validate_extra_kwargs(kwargs)
        materialized_peptides = (
            [peptides] if isinstance(peptides, str) else list(peptides)
        )
        if not materialized_peptides:
            return []
        if n_flanks is not None and not isinstance(n_flanks, str):
            n_flanks = list(n_flanks)
        if c_flanks is not None and not isinstance(c_flanks, str):
            c_flanks = list(c_flanks)

        materialized_kwargs: dict[str, Any] = {}
        for key, value in kwargs.items():
            if (value is not None
                    and not isinstance(value, (str, bytes, dict))
                    and isinstance(value, Iterable)):
                materialized_kwargs[key] = list(value)
            else:
                materialized_kwargs[key] = value

        member_results = [
            _invoke_member_predict(
                member,
                materialized_peptides,
                n_flanks=n_flanks,
                c_flanks=c_flanks,
                extra_kwargs=materialized_kwargs,
            )
            for member in self.predictors
        ]
        return merge_peptide_results(member_results)

    def _resolve_peptide_lengths(self, peptide_lengths) -> list[int]:
        if peptide_lengths is None:
            if self.default_peptide_lengths is not None:
                return list(self.default_peptide_lengths)
            for member in self.predictors:
                member_lengths = getattr(member, "default_peptide_lengths", None)
                if member_lengths:
                    return list(member_lengths)
            return [9]
        if isinstance(peptide_lengths, int):
            return [peptide_lengths]
        lengths = list(peptide_lengths)
        if not lengths:
            raise ValueError("peptide_lengths must be a non-empty list of ints")
        return lengths

    def predict_proteins(
            self,
            sequence_dict,
            peptide_lengths=None,
            flank_length: int = 0,
            **kwargs) -> dict[str, list[PeptideResult]]:
        """Scan full proteins across every member predictor and merge per window.

        Full-protein cleavage and flank-aware predictors receive native full
        protein context via their own ``predict_proteins()`` method, while
        peptide-only predictors (including :class:`~mhctools.Calis`,
        :class:`~mhctools.WEIRDO`, :class:`~mhctools.BigMHC`,
        :class:`~mhctools.CavacoHalfLife`, etc.) are evaluated once per unique
        peptide window and aligned back onto every ``(sequence_name, offset)``.

        Parameters
        ----------
        sequence_dict : dict or str
            Mapping of sequence name -> protein sequence, or a single string.
        peptide_lengths : int or list of int, optional
            Peptide lengths to scan.
        flank_length : int
            Flanking residue count recorded on relocated peptide predictions
            (default ``0``).
        **kwargs
            Extra keyword arguments forwarded to peptide-only members if accepted.

        Returns
        -------
        dict of str -> list of PeptideResult
            Merged results per source sequence in ``(offset, length)`` window order.
        """
        self._validate_extra_kwargs(kwargs)
        sequence_dict = _normalize_sequence_dict(sequence_dict)
        lengths = self._resolve_peptide_lengths(peptide_lengths)
        contexts = list(
            _peptide_contexts(sequence_dict, lengths, flank_length=flank_length)
        )
        if not contexts:
            return {}

        unique_peptides = list(dict.fromkeys(ctx.peptide for ctx in contexts))
        per_member_by_key: list[dict[tuple[str, int, str], PeptideResult]] = []

        for member in self.predictors:
            if isinstance(member, (ProcessingPredictor, CleavagePeptidePredictor, PredictorPanel)):
                raw_by_seq = member.predict_proteins(
                    sequence_dict,
                    peptide_lengths=lengths,
                    flank_length=flank_length,
                )
                indexed = {
                    (seq_name, res.offset, res.peptide): res
                    for seq_name, res_list in raw_by_seq.items()
                    for res in res_list
                }
                per_member_by_key.append(indexed)
            elif (callable(getattr(member, "predict_proteins", None))
                  and getattr(member, "uses_flanking_sequences", False)):
                raw_by_seq = member.predict_proteins(
                    sequence_dict, peptide_lengths=lengths)
                indexed = {
                    (seq_name, res.offset, res.peptide): res
                    for seq_name, res_list in raw_by_seq.items()
                    for res in res_list
                }
                per_member_by_key.append(indexed)
            else:
                flat_results = _invoke_member_predict(
                    member,
                    unique_peptides,
                    extra_kwargs=kwargs,
                )
                by_peptide = dict(zip(unique_peptides, flat_results))
                indexed = {}
                for ctx in contexts:
                    base_res = by_peptide[ctx.peptide]
                    relocated_preds = tuple(
                        replace(
                            pred,
                            source_sequence_name=ctx.source_sequence_name,
                            offset=ctx.offset,
                            n_flank=ctx.n_flank,
                            c_flank=ctx.c_flank,
                            peptide_input=(
                                replace(
                                    pred.peptide_input,
                                    source_sequence_name=ctx.source_sequence_name,
                                    source_start=ctx.offset,
                                )
                                if pred.peptide_input is not None else None
                            ),
                        )
                        for pred in base_res.preds
                    )
                    indexed[(ctx.source_sequence_name, ctx.offset, ctx.peptide)] = (
                        PeptideResult(preds=relocated_preds)
                    )
                per_member_by_key.append(indexed)

        out: dict[str, list[PeptideResult]] = defaultdict(list)
        for ctx in contexts:
            key = (ctx.source_sequence_name, ctx.offset, ctx.peptide)
            merged = PeptideResult.merge(
                *(member_map[key] for member_map in per_member_by_key)
            )
            out[ctx.source_sequence_name].append(merged)
        return dict(out)

    def predict_proteins_dataframe(
            self,
            sequence_dict,
            peptide_lengths=None,
            flank_length: int = 0,
            sample_name: str = "",
            **kwargs) -> pd.DataFrame:
        """``predict_proteins()`` flattened to a tidy DataFrame."""
        dfs = []
        for pp_list in self.predict_proteins(
                sequence_dict,
                peptide_lengths=peptide_lengths,
                flank_length=flank_length,
                **kwargs).values():
            for pp in pp_list:
                dfs.append(pp.to_dataframe(sample_name))
        if not dfs:
            return pd.DataFrame(columns=COLUMNS)
        return pd.concat(dfs, ignore_index=True)
