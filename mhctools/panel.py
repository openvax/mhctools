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

"""Kind-aware composable predictor :class:`Panel`.

Combines independent and dependent ``mhctools`` predictors into one reusable
assay panel supporting:

* Plain lists ``Panel([MHCflurry(...), Pepsickle(), TESLAClassifier()])``
* Named ``(name, step)`` pairs ``Panel([("ba", MHCflurry(...)), ("tesla", TESLAClassifier())])``
* Ordered dicts ``Panel({"ba": MHCflurry(...), "tesla": TESLAClassifier()})``

Upstream predictions are cached and automatically wired by :class:`Kind` into
downstream composite predictors (such as :class:`~mhctools.TESLAClassifier` and
:class:`~mhctools.NeoantigenFitness`) so base models run once rather than once
per consumer.
"""

from __future__ import annotations

from collections import ChainMap, defaultdict
from collections.abc import Iterable, Iterator, Mapping, MutableMapping, Sequence
from dataclasses import replace
import inspect
from numbers import Integral
from types import MappingProxyType
from typing import Any

import pandas as pd

from .annotate import (
    _DEFAULT_ALLELE_SEP,
    _index_result_for_spec,
    _normalize_optional_float,
    _normalize_optional_int,
    _normalize_optional_tcr,
    _normalize_optional_text,
    _normalize_peptide,
    _predictor_column_prefix,
    _resolve_optional_column,
    _run_predictor_for_rows,
    _sanitize_column_prefix,
    _split_alleles,
    specs_for_predictor,
)
from .base_predictor import BasePredictor, _normalize_sequence_dict, _peptide_contexts
from .cleavage_peptide import CleavagePeptidePredictor
from .foreignness import IEDBForeignness, NeoantigenFitness
from .peptide_input import PeptideInput
from .pred import (
    Kind,
    PeptideResult,
    aligned_peptide_results,
    canonical_kind,
    merge_peptide_results,
    peptide_results_dataframe,
)
from .processing_predictor import ProcessingPredictor
from .tesla import TESLAClassifier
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


class CachedPredictor:
    """In-memory view over an already-executed upstream Panel step."""

    def __init__(self, source_predictor: Any, results_by_peptide: MutableMapping[str, PeptideResult]):
        self._source = source_predictor
        self._results_by_peptide = results_by_peptide
        if hasattr(source_predictor, "reference_sha256"):
            self.reference_sha256 = source_predictor.reference_sha256

    def kind_support(self):
        return self._source.kind_support()

    def predict(self, peptides):
        if isinstance(peptides, str):
            peptides = [peptides]
        keys = [str(pep).strip().upper() for pep in peptides]
        missing = list(dict.fromkeys(key for key in keys if key not in self._results_by_peptide))
        if missing:
            fresh = aligned_peptide_results(missing, self._source.predict(missing))
            # Populate only after validating the whole response.
            self._results_by_peptide.update(dict(zip(missing, fresh, strict=True)))
        return [self._results_by_peptide[key] for key in keys]


def _validate_step(step: Any) -> None:
    if isinstance(step, Panel):
        return
    if not callable(getattr(step, "predict", None)):
        raise TypeError(
            f"Panel step {step!r} does not implement predict()")
    if not callable(getattr(step, "kind_support", None)):
        name = step.__name__ if inspect.isclass(step) else step.__class__.__name__
        raise TypeError(
            f"Panel step {name} does not implement kind_support(). "
            f"If it is a per-bond cleavage model, call "
            f".as_peptide_predictor(scoring=...) first."
        )
    sig = inspect.signature(step.predict)
    params = list(sig.parameters.values())
    if inspect.isclass(step) and params and params[0].name == "self":
        params = params[1:]
    positional = [
        p for p in params
        if p.kind in (
            inspect.Parameter.POSITIONAL_ONLY,
            inspect.Parameter.POSITIONAL_OR_KEYWORD,
        )
    ]
    if positional and positional[0].name == "tcrs":
        name = step.__name__ if inspect.isclass(step) else step.__class__.__name__
        raise TypeError(
            f"{name}.predict(tcrs) scores TCRs against one fixed pMHC target "
            f"rather than peptides and cannot be used inside a Panel."
        )


def _default_step_name(step: Any) -> str:
    if isinstance(step, Panel):
        return "panel"
    if inspect.isclass(step):
        return _sanitize_column_prefix(step.__name__)
    return _predictor_column_prefix(step)


def _normalize_steps(steps) -> tuple[tuple[tuple[str, Any], ...], frozenset[str]]:
    raw_entries: list[tuple[str | None, Any]] = []
    if isinstance(steps, Mapping):
        for name, step in steps.items():
            if not isinstance(name, str) or not name.strip():
                raise ValueError(
                    f"Panel step names must be non-empty strings, got {name!r}")
            raw_entries.append((name.strip(), step))
    elif isinstance(steps, Iterable) and not isinstance(steps, (str, bytes)):
        for item in steps:
            if (isinstance(item, tuple) and len(item) == 2
                    and isinstance(item[0], str)):
                name, step = item
                if not name.strip():
                    raise ValueError("Panel step names must be non-empty strings")
                raw_entries.append((name.strip(), step))
            else:
                raw_entries.append((None, item))
    else:
        raise TypeError(
            "Panel expects a sequence of steps, (name, step) pairs, or a "
            f"dict mapping name -> step; got {type(steps).__name__}"
        )

    if not raw_entries:
        raise ValueError("Panel requires at least one step")

    seen_explicit: set[str] = set()
    used_names: set[str] = set()
    explicit_names: set[str] = set()
    normalized: list[tuple[str, Any]] = []

    for explicit_name, step in raw_entries:
        _validate_step(step)
        if explicit_name is not None:
            if explicit_name in seen_explicit or explicit_name in used_names:
                raise ValueError(f"Duplicate Panel step name {explicit_name!r}")
            seen_explicit.add(explicit_name)
            used_names.add(explicit_name)
            explicit_names.add(explicit_name)
            normalized.append((explicit_name, step))
        else:
            base = _default_step_name(step)
            candidate = base
            suffix = 2
            while candidate in used_names:
                candidate = f"{base}_{suffix}"
                suffix += 1
            used_names.add(candidate)
            normalized.append((candidate, step))

    return tuple(normalized), frozenset(explicit_names)


def _step_kind_support(step: Any) -> dict[str, dict[str, str]]:
    if not inspect.isclass(step):
        return {
            canonical_kind(k): dict(v)
            for k, v in step.kind_support().items()
        }
    # For uninstantiated classes, infer kinds from CLI defaults or zero-arg init
    from .annotate import _OUTPUT_FIELDS

    specs = specs_for_predictor(step)
    support: dict[str, dict[str, str]] = {}
    for spec in specs:
        kind, _ = _OUTPUT_FIELDS[spec.field]
        if kind is not None:
            support[canonical_kind(kind)] = {
                "mhc_dependence": "single_allele" if kind in (
                    Kind.pMHC_affinity, Kind.pMHC_presentation, Kind.pMHC_stability
                ) else "none",
                "mhc_class": "I" if kind in (
                    Kind.pMHC_affinity, Kind.pMHC_presentation, Kind.pMHC_stability
                ) else "none",
            }
    return support


def _predict_signature_info(step: Any) -> tuple[set[str], bool]:
    if isinstance(step, Panel):
        accepted: set[str] = {"n_flanks", "c_flanks"}
        accepts_var_kw = False
        for _, sub in step.steps:
            sub_names, sub_var = _predict_signature_info(sub)
            accepted.update(sub_names)
            accepts_var_kw = accepts_var_kw or sub_var
        return accepted, accepts_var_kw
    sig = inspect.signature(step.predict)
    params = list(sig.parameters.values())
    if inspect.isclass(step) and params and params[0].name == "self":
        params = params[1:]
    accepts_var_kw = any(p.kind == inspect.Parameter.VAR_KEYWORD for p in params)
    accepted_names = {
        p.name for p in params
        if p.kind in (
            inspect.Parameter.POSITIONAL_OR_KEYWORD,
            inspect.Parameter.KEYWORD_ONLY,
        )
    }
    return accepted_names, accepts_var_kw


def is_composite_step(step: Any) -> bool:
    """Return True if ``step`` consumes upstream ``Kind`` predictions."""
    return isinstance(step, (TESLAClassifier, NeoantigenFitness))


def resolve_upstream_dependency(
        step_name: str,
        step: Any,
        attr_name: str,
        target_spec: Any,
        required_kind: str,
        prior_runs: Sequence[tuple[str, Any, MutableMapping[str, PeptideResult]]],
        *,
        require_iedb_foreignness: bool = False,
        required: bool = True,
):
    """Resolve an upstream predictor dependency from already-executed steps."""
    if isinstance(target_spec, str):
        for prior_name, prior_pred, prior_cache in prior_runs:
            if prior_name == target_spec:
                kinds = {canonical_kind(k) for k in prior_pred.kind_support()}
                if required_kind not in kinds:
                    raise ValueError(
                        f"Panel step {step_name!r} requested "
                        f"{attr_name}={target_spec!r}, but step {prior_name!r} "
                        f"emits {sorted(kinds)} rather than {required_kind!r}"
                    )
                return CachedPredictor(prior_pred, prior_cache)
        raise ValueError(
            f"Panel step {step_name!r} references {attr_name}={target_spec!r}, "
            f"which is not an earlier step in the Panel"
        )

    if target_spec is not None:
        # Reuse cached outputs if the user wired the exact same predictor
        # instance that already ran as an earlier step in this Panel.
        for _, prior_pred, prior_cache in prior_runs:
            if prior_pred is target_spec:
                return CachedPredictor(prior_pred, prior_cache)
        return target_spec

    # Auto-resolve from prior steps by Kind (scientifically scoped for R(s))
    matches = []
    for prior_name, prior_pred, prior_cache in prior_runs:
        if require_iedb_foreignness:
            if isinstance(prior_pred, IEDBForeignness):
                matches.append((prior_name, prior_pred, prior_cache))
        else:
            kinds = {canonical_kind(k) for k in prior_pred.kind_support()}
            if required_kind in kinds:
                matches.append((prior_name, prior_pred, prior_cache))

    if len(matches) == 1:
        _, prior_pred, prior_cache = matches[0]
        return CachedPredictor(prior_pred, prior_cache)
    if len(matches) > 1:
        names = [m[0] for m in matches]
        raise ValueError(
            f"Panel step {step_name!r} ({step.__class__.__name__}) found "
            f"multiple upstream {required_kind} providers: {names}. "
            f"Disambiguate with {step.__class__.__name__}({attr_name}={names[0]!r})."
        )
    if required:
        expected = (
            "IEDBForeignness" if require_iedb_foreignness else required_kind
        )
        raise ValueError(
            f"Panel step {step_name!r} ({step.__class__.__name__}) requires "
            f"an upstream {expected} step in the Panel (or explicit "
            f"{attr_name}=...)"
        )
    return None


def bind_composite_step(
        step_name: str,
        step: Any,
        prior_runs: Sequence[tuple[str, Any, MutableMapping[str, PeptideResult]]],
) -> Any:
    """Return a bound copy of a composite step backed by cached upstream results."""
    if isinstance(step, TESLAClassifier):
        aff = resolve_upstream_dependency(
            step_name, step, "affinity_predictor", step.affinity_predictor,
            Kind.pMHC_affinity, prior_runs, required=True,
        )
        stab = resolve_upstream_dependency(
            step_name, step, "stability_predictor", step.stability_predictor,
            Kind.pMHC_stability, prior_runs, required=True,
        )
        foreign = resolve_upstream_dependency(
            step_name, step, "foreignness_predictor", step.foreignness_predictor,
            Kind.foreignness, prior_runs,
            require_iedb_foreignness=True, required=False,
        )
        assert step.affinity_threshold is not None
        assert step.stability_threshold is not None
        assert step.abundance_threshold is not None
        assert step.agretopicity_threshold is not None
        assert step.foreignness_threshold is not None
        return TESLAClassifier(
            affinity_predictor=aff,
            stability_predictor=stab,
            foreignness_predictor=foreign,
            affinity_threshold=step.affinity_threshold,
            stability_threshold=step.stability_threshold,
            abundance_threshold=step.abundance_threshold,
            agretopicity_threshold=step.agretopicity_threshold,
            foreignness_threshold=step.foreignness_threshold,
        )
    if isinstance(step, NeoantigenFitness):
        aff = resolve_upstream_dependency(
            step_name, step, "affinity_predictor", step.affinity_predictor,
            Kind.pMHC_affinity, prior_runs, required=True,
        )
        foreign = resolve_upstream_dependency(
            step_name, step, "foreignness_predictor", step.foreignness_predictor,
            Kind.foreignness, prior_runs,
            require_iedb_foreignness=True, required=True,
        )
        return NeoantigenFitness(
            affinity_predictor=aff,
            foreignness_predictor=foreign,
            correction_factor=step.correction_factor,
        )
    return step


def affinity_steps_needing_refs(
        named_steps: list[tuple[str, Any]],
) -> set[str]:
    """Identify upstream affinity step names whose cached outputs will be queried
    for wildtype ``reference_peptides`` by downstream TESLA / NeoantigenFitness."""
    needing: set[str] = set()
    seen_aff_steps: list[tuple[str, Any]] = []
    for name, step in named_steps:
        if is_composite_step(step):
            spec = step.affinity_predictor
            if isinstance(spec, str):
                needing.add(spec)
            elif spec is not None:
                for prior_name, prior_pred in seen_aff_steps:
                    if prior_pred is spec:
                        needing.add(prior_name)
            elif len(seen_aff_steps) == 1:
                needing.add(seen_aff_steps[0][0])
        else:
            kinds = {canonical_kind(k) for k in step.kind_support()}
            if Kind.pMHC_affinity in kinds:
                seen_aff_steps.append((name, step))
    return needing


def reference_batches(steps, reference_peptides):
    """Map upstream affinity steps to the normalized references they need."""
    if reference_peptides is None:
        return {}
    if isinstance(reference_peptides, str):
        reference_peptides = [reference_peptides]
    refs = [str(p).strip().upper() for p in reference_peptides]
    return dict.fromkeys(affinity_steps_needing_refs(steps), refs) if refs else {}


def predict_peptide_batch(step, peptides, options, references):
    """Return input-aligned results and the cache for downstream steps."""
    keys = [str(p).strip().upper() for p in peptides]
    if references:
        union = list(dict.fromkeys(keys + references))
        checked = aligned_peptide_results(union, step.predict(union, **options))
        cache = dict(zip(union, checked, strict=True))
        return [cache[key] for key in keys], cache
    results = list(aligned_peptide_results(peptides, step.predict(peptides, **options)))
    return results, dict(zip(keys, results, strict=True))


def predict_composite_windows(name, step, options, prior_runs, contexts, contextual):
    """Bind each occurrence to its native upstream results.

    A composite looks up dependencies by peptide. Put repeated sequences with
    distinct native contexts in separate batches so one cannot mask another.
    Options follow the first-seen unique peptide order of the protein API.
    """
    options = {
        key: list(value) if isinstance(value, Iterable) and not isinstance(value, str) else value
        for key, value in options.items()
    }
    positions = {}
    batches = defaultdict(list)
    counts = defaultdict(int)
    for ctx in contexts:
        position = positions.setdefault(ctx.peptide, len(positions))
        batches[counts[ctx.peptide]].append((position, ctx))
        counts[ctx.peptide] += 1

    results = {}
    for batch_number, batch in batches.items():
        runs = []
        for prior_name, predictor, cache in prior_runs:
            if prior_name in contextual:
                indexed = contextual[prior_name]
                # Keep reference lookups shared even for highly repeated windows.
                native = {
                    ctx.peptide.strip().upper(): indexed[ctx.source_sequence_name, ctx.offset, ctx.peptide]
                    for _, ctx in batch
                }
                cache = ChainMap(native, cache)
            runs.append((prior_name, predictor, cache))
        bound = bind_composite_step(name, step, runs)
        # The first batch validates the original option lengths and scalars.
        subset = options if not batch_number else {
            key: [value[i] for i, _ in batch] if isinstance(value, list) else value
            for key, value in options.items()
        }
        peptides = [ctx.peptide for _, ctx in batch]
        predicted = aligned_peptide_results(peptides, bound.predict(peptides, **subset))
        for (_, ctx), result in zip(batch, predicted, strict=True):
            results[ctx] = result
    return results


class Panel(NewModelPredictorMixin):
    """Kind-aware composable assay panel of ``mhctools`` predictors.

    Accepts a sequence of predictors, a sequence of ``(name, predictor)``
    pairs, or an ordered dict ``{name: predictor}``. Runs leaf predictors once
    and automatically wires upstream ``Kind`` outputs into downstream composite
    models (such as :class:`~mhctools.TESLAClassifier` and
    :class:`~mhctools.NeoantigenFitness`) without duplicate inference.

    Examples
    --------
    >>> panel = Panel({
    ...     "mhc": MHCflurry(alleles=["HLA-A*02:01"]),
    ...     "stab": NetMHCstabpan(alleles=["HLA-A*02:01"]),
    ...     "iedb": IEDBForeignness(reference_peptides=["GILGFVFTL"]),
    ...     "tesla": TESLAClassifier(),
    ...     "fitness": NeoantigenFitness(),
    ... })
    >>> results = panel.predict(
    ...     ["ATRYNYTSEK"],
    ...     reference_peptides=["ATRYNYTSEV"],
    ...     abundances=[50.0],
    ... )
    >>> df = panel.annotate(candidates_df, allele_column="allele")

    Parameters
    ----------
    steps : sequence or mapping
        Predictors as ``[p1, p2]``, ``[("a", p1), ("b", p2)]``, or
        ``{"a": p1, "b": p2}``. Predictors may be built instances or (for
        :meth:`annotate`) predictor classes such as ``MHCflurry`` or ``Calis``.
    default_peptide_lengths : int or list of int, optional
        Default peptide lengths used by :meth:`predict_proteins` when
        ``peptide_lengths`` is omitted.
    """

    def __init__(self, steps, *, default_peptide_lengths=None):
        normalized, explicit_names = _normalize_steps(steps)
        if default_peptide_lengths is not None:
            if isinstance(default_peptide_lengths, int):
                default_peptide_lengths = [default_peptide_lengths]
            else:
                default_peptide_lengths = list(default_peptide_lengths)
            if not default_peptide_lengths:
                raise ValueError("default_peptide_lengths must be non-empty")
        self.steps = normalized
        self._explicit_names = explicit_names
        self.default_peptide_lengths = default_peptide_lengths

    @property
    def named_steps(self) -> Mapping[str, Any]:
        """Read-only mapping from step name to predictor."""
        return MappingProxyType(dict(self.steps))

    def __len__(self) -> int:
        return len(self.steps)

    def __iter__(self):
        return (step for _, step in self.steps)

    def __getitem__(self, key):
        if isinstance(key, int):
            return self.steps[key][1]
        if isinstance(key, str):
            mapping = dict(self.steps)
            if key not in mapping:
                raise KeyError(
                    f"Unknown Panel step {key!r}; steps are {list(mapping)}")
            return mapping[key]
        raise TypeError(f"Panel index must be int or str, got {type(key).__name__}")

    def __str__(self) -> str:
        parts = [
            f"{name}={step.__name__ if inspect.isclass(step) else step.__class__.__name__}"
            for name, step in self.steps
        ]
        return f"Panel({', '.join(parts)})"

    def kind_support(self) -> dict[str, dict[str, str]]:
        """Merged prediction-kind metadata across all steps."""
        merged: dict[str, dict[str, str]] = {}
        for _, step in self.steps:
            for kind, info in _step_kind_support(step).items():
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

    def steps_for_kind(self, kind: str) -> tuple[tuple[str, Any], ...]:
        """Return ``(name, step)`` pairs whose ``kind_support()`` includes ``kind``."""
        target = canonical_kind(kind)
        return tuple(
            (name, step) for name, step in self.steps
            if target in _step_kind_support(step)
        )

    def _validate_extra_kwargs(self, extra_kwargs: dict[str, Any]) -> None:
        if not extra_kwargs:
            return
        all_accepted: set[str] = set()
        any_var_kw = False
        for _, step in self.steps:
            accepted, accepts_var_kw = _predict_signature_info(step)
            all_accepted.update(accepted)
            if accepts_var_kw:
                any_var_kw = True
        if any_var_kw:
            return
        unknown = sorted(set(extra_kwargs) - all_accepted)
        if unknown:
            raise TypeError(
                f"No step in {self} accepts keyword argument(s): "
                f"{', '.join(unknown)}"
            )

    def _ensure_instantiated_steps(self) -> list[tuple[str, Any]]:
        resolved: list[tuple[str, Any]] = []
        for name, step in self.steps:
            if inspect.isclass(step):
                try:
                    resolved.append((name, step()))
                except TypeError as exc:
                    raise TypeError(
                        f"Panel step {name!r} is an uninstantiated class "
                        f"{step.__name__} requiring constructor arguments (e.g. "
                        f"alleles=...); pass an initialized instance for "
                        f"predict(), or use panel.annotate(df, allele_column=...)."
                    ) from exc
            else:
                resolved.append((name, step))
        return resolved

    @staticmethod
    def _step_kwargs(
            step: Any,
            extra_kwargs: dict[str, Any],
            *,
            n_flanks=None,
            c_flanks=None,
    ) -> dict[str, Any]:
        if not extra_kwargs and n_flanks is None and c_flanks is None:
            return {}
        accepted, accepts_var_kw = _predict_signature_info(step)
        call_kwargs: dict[str, Any] = {}
        if n_flanks is not None and (accepts_var_kw or "n_flanks" in accepted):
            call_kwargs["n_flanks"] = n_flanks
        if c_flanks is not None and (accepts_var_kw or "c_flanks" in accepted):
            call_kwargs["c_flanks"] = c_flanks
        for key, value in extra_kwargs.items():
            if accepts_var_kw or key in accepted:
                call_kwargs[key] = value
        return call_kwargs

    def validate_empty_inputs(self, options, *, peptide_lengths=None):
        """Check native scan limits and aligned options without scoring any windows.

        Parameters
        ----------
        options : dict
            Materialized predictor inputs for an empty batch.
        peptide_lengths : list of int, optional
            Shared lengths to validate for a protein scan.
        """
        for _, step in self.steps:
            supplied = self._step_kwargs(step, options)
            if isinstance(step, Panel):
                step.validate_empty_inputs(supplied, peptide_lengths=peptide_lengths)
                continue
            if inspect.isclass(step):
                if not supplied and not (peptide_lengths and issubclass(step, BasePredictor)):
                    continue
                step = step()
            if isinstance(step, BasePredictor):
                if peptide_lengths is not None:
                    step._check_peptide_lengths(peptide_lengths)
                if supplied and supplied.keys() <= {"n_flanks", "c_flanks"}:
                    step._check_flank_inputs([], **supplied)
                    continue
            if supplied:
                step.predict([], **supplied)

    def predict(
            self,
            peptides,
            n_flanks=None,
            c_flanks=None,
            **kwargs) -> list[PeptideResult]:
        """Run all steps in order and return merged per-peptide results.

        Upstream predictions (including wildtype ``reference_peptides``
        affinities when a downstream :class:`TESLAClassifier` or
        :class:`NeoantigenFitness` step is present) are computed once and
        reused automatically by downstream composite steps.

        Parameters
        ----------
        peptides : str, PeptideInput, or iterable
            Input sequences or structured records supported by every step.
        n_flanks, c_flanks : str or iterable of str, optional
            Optional flanking sequences forwarded to flank-aware steps.
        **kwargs
            Additional model-specific inputs (``reference_peptides``,
            ``variant_positions``, ``abundances``, ``tcrs``, ``mhc``, etc.)
            forwarded only to steps that accept them.

        Returns
        -------
        list of PeptideResult
            One merged :class:`PeptideResult` per input peptide.
        """
        self._validate_extra_kwargs(kwargs)
        if isinstance(peptides, pd.DataFrame):
            raise TypeError("Use Panel.annotate() for a table or pass a peptide column")
        materialized_peptides = (
            [peptides] if isinstance(peptides, (str, PeptideInput)) else list(peptides)
        )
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

        if not materialized_peptides:
            if n_flanks is not None:
                materialized_kwargs["n_flanks"] = n_flanks
            if c_flanks is not None:
                materialized_kwargs["c_flanks"] = c_flanks
            if materialized_kwargs:
                self.validate_empty_inputs(materialized_kwargs)
            return []

        resolved_steps = self._ensure_instantiated_steps()
        references = reference_batches(resolved_steps, materialized_kwargs.get("reference_peptides"))

        prior_runs: list[tuple[str, Any, dict[str, PeptideResult]]] = []
        step_outputs: list[list[PeptideResult]] = []

        for name, step in resolved_steps:
            bound = bind_composite_step(name, step, prior_runs)
            uses_flanks = bool(
                (n_flanks is not None or c_flanks is not None)
                and getattr(step, "uses_flanking_sequences", False)
            )
            refs = None if uses_flanks else references.get(name)
            options = self._step_kwargs(
                bound, materialized_kwargs, n_flanks=None if refs else n_flanks,
                c_flanks=None if refs else c_flanks)
            results, cache = predict_peptide_batch(bound, materialized_peptides, options, refs)
            prior_runs.append((name, step, cache))
            step_outputs.append(results)

        return merge_peptide_results(step_outputs)

    def predict_dataframe(self, peptides, sample_name="", n_flanks=None,
                          c_flanks=None, **kwargs):
        """Flatten predictions, preserving NetTCR's paired table input."""
        if isinstance(peptides, pd.DataFrame):
            from .nettcr import NetTCR

            if len(self) == 1 and n_flanks is None and c_flanks is None:
                _, step = self._ensure_instantiated_steps()[0]
                if isinstance(step, (NetTCR, Panel)):
                    return step.predict_dataframe(peptides, sample_name=sample_name, **kwargs)
            raise TypeError(
                "A paired CDR table requires a single NetTCR step without flanks. "
                "Use Panel.annotate() with a TCR column for mixed predictors.")
        return super().predict_dataframe(
            peptides, sample_name=sample_name, n_flanks=n_flanks, c_flanks=c_flanks, **kwargs)

    def annotate(
            self,
            table: pd.DataFrame,
            peptide_column: str = "peptide",
            allele_column: str | None = None,
            allele_sep=_DEFAULT_ALLELE_SEP,
            overwrite: bool = False,
            *,
            n_flank_column: str | None = None,
            c_flank_column: str | None = None,
            reference_peptide_column: str | None = None,
            variant_position_column: str | None = None,
            abundance_column: str | None = None,
            tcr_column: str | None = None) -> pd.DataFrame:
        """Run the panel over a DataFrame and append one column per output.

        Combines :func:`~mhctools.annotate_table`'s column routing with
        ``Panel``'s upstream -> downstream ``Kind`` caching so composite
        steps (such as :class:`TESLAClassifier` and :class:`NeoantigenFitness`)
        reuse base-predictor outputs without running them twice.

        Explicitly named single-output steps write to ``<step_name>``;
        multi-output steps and unnamed steps write to ``<step_name>_<field>``
        (deduplicating redundant suffixes such as ``iedb_foreignness``).

        Parameters
        ----------
        table : pandas.DataFrame
            Input table (not mutated).
        peptide_column : str
            Column holding peptide sequences (default ``"peptide"``).
        allele_column : str, optional
            Column holding per-row allele(s). When supplied, best-allele
            selection and ``<col>_best_allele`` provenance columns are enabled.
        allele_sep : compiled regex
            Regex splitting multiple alleles in one cell.
        overwrite : bool
            If False (default), raise if an output column already exists.
        n_flank_column, c_flank_column : str, optional
            Flanking columns (auto-detected from ``"n_flank"`` / ``"c_flank"``).
        reference_peptide_column : str, optional
            Wildtype reference peptide column (auto-detected from
            ``"reference_peptide"``).
        variant_position_column : str, optional
            Optional 1-based SNV position column (auto-detected from
            ``"variant_position"``).
        abundance_column : str, optional
            Optional TPM abundance column (auto-detected from ``"abundance"``).
        tcr_column : str, optional
            Optional TCR column (auto-detected from ``"tcr"``).

        Returns
        -------
        pandas.DataFrame
            Copy of ``table`` with panel output columns appended.
        """
        if not isinstance(table, pd.DataFrame):
            raise TypeError(
                f"Panel.annotate expects a pandas DataFrame, got "
                f"{type(table).__name__}")

        df = table.copy()
        if peptide_column not in df.columns:
            raise KeyError(
                f"peptide column {peptide_column!r} not found; columns are: "
                f"{list(df.columns)}")
        if allele_column is not None and allele_column not in df.columns:
            raise KeyError(
                f"allele column {allele_column!r} not found; columns are: "
                f"{list(df.columns)}")

        resolved_n_flank = _resolve_optional_column(df, n_flank_column, "n_flank")
        resolved_c_flank = _resolve_optional_column(df, c_flank_column, "c_flank")
        resolved_ref = _resolve_optional_column(
            df, reference_peptide_column, "reference_peptide")
        resolved_var_pos = _resolve_optional_column(
            df, variant_position_column, "variant_position")
        resolved_abundance = _resolve_optional_column(
            df, abundance_column, "abundance")
        resolved_tcr = _resolve_optional_column(df, tcr_column, "tcr")

        # Expand specs per step so we can fail fast on any column collision
        step_specs: list[tuple[str, Any, list[Any]]] = []
        planned_columns: set[str] = set()
        for name, step in self.steps:
            if isinstance(step, Panel):
                raise TypeError(
                    "Nested Panel inside Panel.annotate() is not supported "
                    "directly; flatten steps into one Panel.")
            specs = specs_for_predictor(
                step,
                prefix=name,
                explicit_prefix=(name in self._explicit_names),
            )
            for spec in specs:
                cols = [spec.output_column]
                if spec.add_best_allele and allele_column is not None:
                    cols.append(spec.resolved_best_allele_column())
                for col in cols:
                    if col in df.columns and not overwrite:
                        raise ValueError(
                            f"output column {col!r} already exists; pass "
                            f"overwrite=True to replace it")
                    if col in planned_columns:
                        raise ValueError(
                            f"output column {col!r} is produced by more than "
                            f"one step")
                    planned_columns.add(col)
            step_specs.append((name, step, specs))

        peptides = [_normalize_peptide(p) for p in df[peptide_column]]
        if allele_column is not None:
            row_alleles = [
                _split_alleles(cell, allele_sep) for cell in df[allele_column]
            ]
        else:
            row_alleles = [[] for _ in peptides]
        union_alleles = sorted({a for alleles in row_alleles for a in alleles})

        row_contexts = {
            "peptides": peptides,
            "alleles": row_alleles if allele_column is not None else None,
            "n_flanks": (
                [_normalize_optional_text(v) for v in df[resolved_n_flank]]
                if resolved_n_flank is not None else None
            ),
            "c_flanks": (
                [_normalize_optional_text(v) for v in df[resolved_c_flank]]
                if resolved_c_flank is not None else None
            ),
            "reference_peptides": (
                [_normalize_peptide(v) for v in df[resolved_ref]]
                if resolved_ref is not None else None
            ),
            "variant_positions": (
                [_normalize_optional_int(v) for v in df[resolved_var_pos]]
                if resolved_var_pos is not None else None
            ),
            "abundances": (
                [_normalize_optional_float(v) for v in df[resolved_abundance]]
                if resolved_abundance is not None else None
            ),
            "tcrs": (
                [_normalize_optional_tcr(v) for v in df[resolved_tcr]]
                if resolved_tcr is not None else None
            ),
        }

        # Build concrete predictor instances (constructing class steps once
        # with union_alleles)
        built_steps: list[tuple[str, Any, list[Any]]] = []
        for name, _raw_step, specs in step_specs:
            predictor = specs[0].build_predictor(union_alleles or None)
            built_steps.append((name, predictor, specs))

        ref_list = [
            p for p in (row_contexts["reference_peptides"] or [])
            if p is not None
        ]
        affinity_steps_for_refs = (
            affinity_steps_needing_refs([(n, p) for n, p, _ in built_steps])
            if ref_list else set()
        )

        prior_runs: list[tuple[str, Any, dict[str, PeptideResult]]] = []
        for name, predictor, specs in built_steps:
            if is_composite_step(predictor):
                bound = bind_composite_step(name, predictor, prior_runs)
                row_keys, results_by_key = _run_predictor_for_rows(
                    bound, row_contexts)
                cache = {
                    key[0]: res for key, res in results_by_key.items()
                }
                prior_runs.append((name, predictor, cache))
            elif (name in affinity_steps_for_refs
                  and not getattr(predictor, "uses_flanking_sequences", False)):
                valid_muts = [p for p in peptides if p is not None]
                union_peps = list(dict.fromkeys(valid_muts + ref_list))
                if union_peps:
                    union_results = aligned_peptide_results(
                        union_peps, predictor.predict(union_peps))
                    cache = dict(zip(union_peps, union_results, strict=True))
                else:
                    cache = {}
                row_keys = [(p,) if p is not None else None for p in peptides]
                results_by_key = {(p,): res for p, res in cache.items()}
                prior_runs.append((name, predictor, cache))
            else:
                row_keys, results_by_key = _run_predictor_for_rows(
                    predictor, row_contexts)
                # Composite predictors look up both query and reference by
                # sequence alone. Never let a subset from the last genotype
                # stand in for all alleles. Batch misses on the full model.
                required = (set(getattr(predictor, "alleles", ()))
                            if name in affinity_steps_for_refs else set())
                cache = {
                    key[0]: res for key, res in results_by_key.items()
                    if not required or required.issubset(
                        p.allele for p in res.preds if p.kind == Kind.pMHC_affinity)
                }
                prior_runs.append((name, predictor, cache))

            for spec in specs:
                indexed_by_key = {
                    key: _index_result_for_spec(res, spec)
                    for key, res in results_by_key.items()
                }
                reducer = spec.direction_op()
                field = spec.prediction_field
                values = []
                best_alleles = []
                for row_key, alleles in zip(row_keys, row_alleles):
                    if row_key is None or row_key not in indexed_by_key:
                        values.append(float("nan"))
                        best_alleles.append(None)
                        continue
                    by_allele, allele_free = indexed_by_key[row_key]
                    if allele_column is not None:
                        candidates = [
                            by_allele[a] for a in alleles if a in by_allele
                        ]
                        if not candidates and allele_free is not None:
                            candidates = [allele_free]
                    else:
                        candidates = (
                            [allele_free]
                            if allele_free is not None
                            else list(by_allele.values())
                        )
                    if candidates:
                        best = reducer(candidates, key=lambda p: getattr(p, field))
                        values.append(getattr(best, field))
                        best_alleles.append(best.allele or None)
                    else:
                        values.append(float("nan"))
                        best_alleles.append(None)
                df[spec.output_column] = values
                if spec.add_best_allele and allele_column is not None:
                    df[spec.resolved_best_allele_column()] = pd.Series(
                        best_alleles, index=df.index, dtype=object)

        return df

    def resolve_peptide_lengths(
            self, peptide_lengths: int | Iterable[int] | None = None) -> list[int]:
        """Return the lengths this panel will scan, in scan order.

        Parameters
        ----------
        peptide_lengths : int or iterable of int, optional
            Override for this call, as in :meth:`predict_proteins`.

        Returns
        -------
        list of int
            A fresh list. An explicit panel default takes precedence over
            the first configured step in depth-first order. Lazy classes
            contribute only defaults available without construction.
            With no configured lengths the panel scans 9-mers.
        """
        if peptide_lengths is None:
            # Apply the fallback only once, after all nested steps.
            pending: list[Any] = [self]
            while pending:
                step = pending.pop()
                member_lengths = getattr(step, "default_peptide_lengths", None)
                if member_lengths and not isinstance(member_lengths, property):
                    peptide_lengths = member_lengths
                    break
                if isinstance(step, Panel):
                    pending.extend(child for _, child in reversed(step.steps))
            else:
                return [9]
        lengths = ([peptide_lengths] if isinstance(peptide_lengths, int)
                   else list(peptide_lengths))
        if not lengths or any(
                isinstance(n, bool) or not isinstance(n, Integral) or n <= 0
                for n in lengths):
            raise ValueError("peptide_lengths must be a non-empty list of positive ints")
        return [int(n) for n in lengths]

    def protein_input_flank_lengths(self) -> tuple[int, int] | None:
        """Return the context to retain when preparing a protein fragment.

        Returns
        -------
        tuple of int or None
            Maximum required upstream and downstream residues, independently
            across all steps. Peptide-only panels return ``(0, 0)``. Keep
            the full sequence if any step uses the whole protein or has
            unknown requirements (``None``), including unresolved lazy scanners.

        Notes
        -----
        Each step still uses its own inference window. The panel maximum
        must never be used to construct individual prediction flanks.
        """
        upstream = downstream = 0
        for name, step in self.steps:
            if isinstance(step, (ProcessingPredictor, CleavagePeptidePredictor)):
                return None
            if not callable(getattr(step, "predict_proteins", None)):
                if getattr(step, "uses_flanking_sequences", False):
                    return None
                continue
            resolver = getattr(step, "protein_input_flank_lengths", None)
            if resolver is None:
                resolver = getattr(step, "protein_flank_lengths", None)
            if inspect.isclass(step) or not callable(resolver):
                if getattr(step, "uses_flanking_sequences", None) is False:
                    continue
                return None
            limits = resolver()
            if limits is None:
                return None
            if (not isinstance(limits, (tuple, list)) or len(limits) != 2
                    or any(isinstance(n, bool) or not isinstance(n, Integral) or n < 0
                           for n in limits)):
                raise ValueError(
                    f"Panel step {name!r} must declare two nonnegative integer "
                    f"flank lengths or None, got {limits!r}")
            upstream = max(upstream, int(limits[0]))
            downstream = max(downstream, int(limits[1]))
        return upstream, downstream

    def predict_proteins(
            self,
            sequence_dict,
            peptide_lengths=None,
            flank_length: int = 0,
            **kwargs) -> dict[str, list[PeptideResult]]:
        """Scan at the shared lengths, preserving each step's native context.

        A single native scanner retains its result order. With multiple
        steps, results are aligned by source, offset and peptide. The
        optional ``flank_length`` records flanks on peptide-only and
        whole-protein results without changing model inputs.
        Predictor options are routed to matching steps through nested panels.
        Supply reference peptides and abundances in first-seen order, one
        per distinct peptide. Composite steps reuse the preceding predictions.
        """
        windows, _ = self.predict_proteins_with_references(
            sequence_dict, peptide_lengths, (), flank_length=flank_length, **kwargs)
        return windows

    def predict_proteins_with_references(
            self, sequence_dict, peptide_lengths, affinity_references, /, flank_length=0, **kwargs):
        """Scan a panel that supplies affinities to an enclosing composite.

        Parameters
        ----------
        sequence_dict, peptide_lengths, flank_length, **kwargs
            Inputs to :meth:`predict_proteins`, including any options for
            composites within this panel.
        affinity_references : iterable of str
            Additional standalone references requested by the outer panel.

        Returns
        -------
        tuple of dict, dict
            Results by source and results from affinity providers by reference.
        """
        self._validate_extra_kwargs(kwargs)
        sequence_dict = _normalize_sequence_dict(sequence_dict)
        lengths = self.resolve_peptide_lengths(peptide_lengths)
        # Multiple branches can consume the same per-peptide inputs.
        for key, value in kwargs.items():
            if isinstance(value, Iterator):
                kwargs[key] = list(value)
        if not sequence_dict or max(map(len, sequence_dict.values())) < min(lengths):
            self.validate_empty_inputs(kwargs, peptide_lengths=lengths)
            return {}, {}

        resolved_steps = self._ensure_instantiated_steps()
        requested = list(dict.fromkeys(affinity_references))
        if len(resolved_steps) == 1 and not flank_length and not kwargs and not requested:
            scan = getattr(resolved_steps[0][1], "predict_proteins", None)
            if callable(scan):
                return scan(sequence_dict, peptide_lengths=lengths), {}

        contexts = _peptide_contexts(sequence_dict, lengths, flank_length=flank_length)
        by_source = defaultdict(list)
        for ctx in contexts:
            by_source[ctx.source_sequence_name].append(ctx)
        unique_peptides = list(dict.fromkeys(ctx.peptide for ctx in contexts))
        per_step_by_key: list[dict[tuple[str, int, str], PeptideResult]] = []
        references = reference_batches(resolved_steps, kwargs.get("reference_peptides"))
        reference_results = defaultdict(list)
        prior_runs = []
        contextual = {}
        has_composites = any(is_composite_step(step) for _, step in resolved_steps)

        for name, step in resolved_steps:
            options = self._step_kwargs(step, kwargs)
            scan = getattr(step, "predict_proteins", None)
            peptide_only = getattr(step, "uses_flanking_sequences", None) is False
            refs = references.get(name)
            provides_affinity = bool(requested) and Kind.pMHC_affinity in _step_kind_support(step)
            if provides_affinity:
                refs = (refs or []) + requested
            cache = {}
            if callable(scan) and not (peptide_only and options):
                if isinstance(step, (ProcessingPredictor, CleavagePeptidePredictor, Panel)):
                    options["flank_length"] = flank_length
                # A custom scanner must retain its own input processing.
                standard_scan = (
                    isinstance(step, BasePredictor)
                    and type(step).predict_proteins is BasePredictor.predict_proteins)
                if refs and (isinstance(step, Panel) or standard_scan):
                    raw_by_seq, cache = step.predict_proteins_with_references(
                        sequence_dict, lengths, refs, **options)
                else:
                    raw_by_seq = scan(sequence_dict, peptide_lengths=lengths, **options)
                indexed = {}
                for seq_name, windows in by_source.items():
                    results = raw_by_seq.get(seq_name, ())
                    if len(results) != len(windows):
                        raise ValueError(
                            f"Panel step {name!r} returned {len(results)} results "
                            f"for {len(windows)} windows of {seq_name!r}")
                    for window, res in zip(windows, results):
                        # Empty results have no coordinates. Native scanners
                        # report them in place, e.g. NetCleave at a terminus.
                        location = res if res.preds else window
                        indexed[(seq_name, location.offset, location.peptide)] = res
                    if peptide_only and flank_length:
                        # Record flanks after aligning the native batch, which
                        # may have been scored in a different window order.
                        for window in windows:
                            key = (seq_name, window.offset, window.peptide)
                            indexed[key] = PeptideResult(preds=tuple(
                                replace(p, n_flank=window.n_flank, c_flank=window.c_flank)
                                for p in indexed[key].preds))
                if has_composites:
                    if not peptide_only and any(
                            canonical_kind(kind) in (Kind.pMHC_affinity, Kind.pMHC_stability, Kind.foreignness)
                            for kind in step.kind_support()):
                        contextual[name] = indexed
                    elif peptide_only:
                        for (_, _, peptide), result in indexed.items():
                            cache[peptide.strip().upper()] = result
            else:
                if is_composite_step(step) and contextual:
                    by_window = predict_composite_windows(
                        name, step, options, prior_runs, contexts, contextual)
                    window_results = (by_window[ctx] for ctx in contexts)
                else:
                    if has_composites or refs:
                        bound = bind_composite_step(name, step, prior_runs)
                        flat_results, cache = predict_peptide_batch(bound, unique_peptides, options, refs)
                    else:
                        flat_results = aligned_peptide_results(
                            unique_peptides, step.predict(unique_peptides, **options))
                    by_peptide = dict(zip(unique_peptides, flat_results, strict=True))
                    window_results = (by_peptide[ctx.peptide] for ctx in contexts)
                indexed = {}
                for ctx, base_res in zip(contexts, window_results, strict=True):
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
            per_step_by_key.append(indexed)
            if provides_affinity:
                standalone = CachedPredictor(step, cache).predict(requested)
                for peptide, result in zip(requested, standalone, strict=True):
                    reference_results[peptide].append(result)
            if has_composites:
                prior_runs.append((name, step, cache))

        out: dict[str, list[PeptideResult]] = defaultdict(list)
        for ctx in contexts:
            key = (ctx.source_sequence_name, ctx.offset, ctx.peptide)
            merged = PeptideResult.merge(
                *(step_map[key] for step_map in per_step_by_key)
            )
            out[ctx.source_sequence_name].append(merged)
        return dict(out), {
            peptide: PeptideResult.merge(*rows) for peptide, rows in reference_results.items()
        }

    def predict_proteins_dataframe(
            self,
            sequence_dict,
            peptide_lengths=None,
            flank_length: int = 0,
            sample_name: str = "",
            **kwargs) -> pd.DataFrame:
        """``predict_proteins()`` flattened to a tidy DataFrame."""
        results = self.predict_proteins(
            sequence_dict,
            peptide_lengths=peptide_lengths,
            flank_length=flank_length,
            **kwargs)
        return peptide_results_dataframe(results, sample_name)
