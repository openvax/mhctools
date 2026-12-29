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

from ._validation import scan_lengths, sequence_list
from .annotate import (
    _DEFAULT_ALLELE_SEP,
    _predictor_column_prefix,
    _run_predictor_for_rows,
    _sanitize_column_prefix,
    specs_for_predictor,
    table_inputs,
    write_annotation,
)
from .base_predictor import BasePredictor, _check_flank_inputs, _normalize_sequence_dict, _peptide_contexts
from .class1_processing import Class1ProcessingPredictor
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


# Sequence-only consumers still share cached references. Contextual requests
# distinguish an omitted flank (None) from a known terminus ("").
PredictionKey = str | PeptideInput | tuple[Any, ...]
PredictionCache = MutableMapping[PredictionKey, PeptideResult]

_FLANK_INVARIANT_KINDS = frozenset((
    Kind.pMHC_affinity,
    Kind.pMHC_stability,
    Kind.foreignness,
))

_COMPOSITE_INPUT_KINDS = frozenset((
    Kind.pMHC_affinity,
    Kind.pMHC_stability,
    Kind.foreignness,
    Kind.antigen_processing,
    Kind.tap_transport,
    Kind.proteasome_cleavage,
    Kind.erap_trimming,
))


def _normalize_cache_peptide(peptide: Any) -> Any:
    if isinstance(peptide, PeptideInput):
        return peptide
    if isinstance(peptide, str):
        return peptide.strip().upper()
    if isinstance(peptide, tuple) and peptide and isinstance(peptide[0], str):
        return (peptide[0].strip().upper(), *peptide[1:])
    return str(peptide).strip().upper()


def _sequence_key(peptide: Any) -> str:
    if isinstance(peptide, PeptideInput):
        return peptide.sequence
    if isinstance(peptide, str):
        return peptide.strip().upper()
    if isinstance(peptide, tuple) and peptide and isinstance(peptide[0], str):
        return peptide[0].strip().upper()
    return str(peptide).strip().upper()


def _step_uses_flanking_sequences(step: Any) -> bool:
    explicit = getattr(step, "uses_flanking_sequences", None)
    if explicit is not None and not isinstance(explicit, property):
        return bool(explicit)
    if isinstance(step, Panel):
        return step.uses_flanking_sequences
    accepted, _ = _predict_signature_info(step)
    return "n_flanks" in accepted or "c_flanks" in accepted


def _pred_signature_for_kind(result: PeptideResult, kind: str) -> tuple[Any, ...]:
    return tuple(
        (p.allele, p.score, p.value, p.percentile_rank)
        for p in result.preds
        if canonical_kind(p.kind) == kind
    )


def prediction_keys(step, peptides, n_flanks=None, c_flanks=None):
    """Build cache identities from the inputs accepted by this producer."""
    keys = [_normalize_cache_peptide(pep) for pep in peptides]
    if ((n_flanks is None and c_flanks is None)
            or not _step_uses_flanking_sequences(step)):
        return keys
    accepted, var_kw = _predict_signature_info(step)
    if not var_kw:
        if "n_flanks" not in accepted:
            n_flanks = None
        if "c_flanks" not in accepted:
            c_flanks = None
        if n_flanks is None and c_flanks is None:
            return keys
    norm_n = (
        [f.strip().upper() if isinstance(f, str) else f for f in n_flanks]
        if n_flanks is not None else [None] * len(keys)
    )
    norm_c = (
        [f.strip().upper() if isinstance(f, str) else f for f in c_flanks]
        if c_flanks is not None else [None] * len(keys)
    )
    return list(zip(keys, norm_n, norm_c, strict=True))


class CachedPredictor:
    """In-memory view over an already-executed upstream Panel step."""

    _is_panel_cache = True

    def __init__(
            self,
            source_predictor: Any,
            results_by_peptide: PredictionCache,
            *,
            required_kind: str | None = None,
            window_results: Sequence[PeptideResult] | None = None):
        self._source = source_predictor
        self._results_by_peptide = results_by_peptide
        self._required_kind = (
            canonical_kind(required_kind) if required_kind is not None else None
        )
        self._window_results = (
            list(window_results) if window_results is not None else None
        )
        if hasattr(source_predictor, "reference_sha256"):
            self.reference_sha256 = source_predictor.reference_sha256

    @property
    def uses_flanking_sequences(self) -> bool:
        return _step_uses_flanking_sequences(self._source)

    def kind_support(self):
        return self._source.kind_support()

    def _flank_invariant_kinds(self) -> set[str] | None:
        target_kind = self._required_kind
        if target_kind is None:
            source_kinds = {canonical_kind(k) for k in self._source.kind_support()}
            if not source_kinds or not source_kinds <= _FLANK_INVARIANT_KINDS:
                return None
            return source_kinds
        if target_kind in _FLANK_INVARIANT_KINDS:
            return {target_kind}
        return None

    def _fallback_from_seq_index(
            self,
            key: PredictionKey,
            kinds_to_match: set[str],
            by_seq: Mapping[str, list[PeptideResult]],
    ) -> PeptideResult | None:
        if not isinstance(key, str):
            return None
        matches = by_seq.get(key)
        if not matches:
            return None
        first_preds = tuple(
            replace(p, n_flank="", c_flank="")
            for p in matches[0].preds
            if canonical_kind(p.kind) in kinds_to_match
        )
        if not first_preds:
            return None
        ref_sigs = {
            kind: _pred_signature_for_kind(matches[0], kind)
            for kind in kinds_to_match
        }
        for other in matches[1:]:
            for kind, expected_sig in ref_sigs.items():
                if _pred_signature_for_kind(other, kind) != expected_sig:
                    return None
        return PeptideResult(preds=first_preds)

    def predict(self, peptides, n_flanks=None, c_flanks=None):
        raw_peptides = (
            [peptides] if isinstance(peptides, (str, PeptideInput)) else list(peptides)
        )
        peptides, nf, cf = _check_flank_inputs(raw_peptides, n_flanks, c_flanks)
        if self._window_results is not None:
            if len(peptides) != len(self._window_results):
                raise ValueError(
                    f"Cached protein window predictor expected {len(self._window_results)} "
                    f"peptides, got {len(peptides)}")
            return list(self._window_results)
        keys = prediction_keys(self._source, peptides, nf, cf)
        fallback_kinds = (
            self._flank_invariant_kinds()
            if nf is None and cf is None else None
        )
        by_seq: dict[str, list[PeptideResult]] | None = None
        resolved: dict[PredictionKey, PeptideResult] = {}
        missing: dict[PredictionKey, int] = {}
        for i, key in enumerate(keys):
            if key in self._results_by_peptide:
                resolved[key] = self._results_by_peptide[key]
            elif key not in resolved and key not in missing:
                fallback = None
                if fallback_kinds is not None and isinstance(key, str):
                    if by_seq is None:
                        by_seq = defaultdict(list)
                        for cached_key, result in self._results_by_peptide.items():
                            cached_pep = (
                                cached_key[0]
                                if isinstance(cached_key, tuple) and len(cached_key) == 3
                                else cached_key
                            )
                            by_seq[_sequence_key(cached_pep)].append(result)
                    fallback = self._fallback_from_seq_index(key, fallback_kinds, by_seq)
                if fallback is not None:
                    resolved[key] = fallback
                else:
                    missing[key] = i
        if missing:
            indices = list(missing.values())
            sequences = [
                peptides[i].strip().upper()
                if isinstance(peptides[i], str) else peptides[i]
                for i in indices
            ]
            extra = Panel._step_kwargs(
                self._source, {},
                n_flanks=[nf[i] for i in indices] if nf is not None else None,
                c_flanks=[cf[i] for i in indices] if cf is not None else None)
            fresh = aligned_peptide_results(
                sequences, self._source.predict(sequences, **extra),
                n_flanks=extra.get("n_flanks"), c_flanks=extra.get("c_flanks"))
            # Populate only after validating the whole response.
            new_entries = dict(zip(missing, fresh, strict=True))
            self._results_by_peptide.update(new_entries)
            resolved.update(new_entries)
        return [resolved[key] for key in keys]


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
    class_support = getattr(step, "class_kind_support", None)
    if callable(class_support):
        return {
            canonical_kind(k): dict(v)
            for k, v in class_support().items()
        }
    # For uninstantiated classes without an explicit class_kind_support(),
    # infer kinds from CLI defaults or class-level declarations and honor
    # class-level mhc_class / mhc_dependence attributes.
    from .annotate import _OUTPUT_FIELDS
    from .cli.args import _cls_accepts

    specs = specs_for_predictor(step)
    default_dep = getattr(step, "mhc_dependence", None)
    default_cls = getattr(step, "mhc_class", None)
    takes_alleles = _cls_accepts(step, "alleles")
    support: dict[str, dict[str, str]] = {}
    for spec in specs:
        kind, _ = _OUTPUT_FIELDS[spec.field]
        if kind is not None:
            canon = canonical_kind(kind)
            is_allele_bound = takes_alleles or canon in (
                Kind.pMHC_affinity, Kind.pMHC_presentation, Kind.pMHC_stability,
            )
            dep = default_dep if default_dep is not None else (
                "single_allele" if is_allele_bound else "none"
            )
            mhc_cls = default_cls if default_cls is not None else (
                "I" if is_allele_bound else "none"
            )
            support[canon] = {
                "mhc_dependence": dep,
                "mhc_class": mhc_cls,
            }
    if not support:
        declared_kind = getattr(step, "kind", None)
        if declared_kind is not None:
            canon = canonical_kind(declared_kind)
            support[canon] = {
                "mhc_dependence": default_dep or ("single_allele" if takes_alleles else "none"),
                "mhc_class": default_cls or ("I" if takes_alleles else "none"),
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
    return isinstance(step, (TESLAClassifier, NeoantigenFitness, Class1ProcessingPredictor))


def resolve_upstream_dependency(
        step_name: str,
        step: Any,
        attr_name: str,
        target_spec: Any,
        required_kind: str,
        prior_runs: Sequence[tuple[str, Any, PredictionCache]],
        *,
        require_iedb_foreignness: bool = False,
        required: bool = True,
        window_results_by_name: Mapping[str, Sequence[PeptideResult]] | None = None,
):
    """Resolve an upstream predictor dependency from already-executed steps."""
    def _wrap_cached(prior_name, prior_pred, prior_cache):
        return CachedPredictor(
            prior_pred,
            prior_cache,
            required_kind=required_kind,
            window_results=(
                window_results_by_name.get(prior_name)
                if window_results_by_name is not None else None
            ),
        )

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
                return _wrap_cached(prior_name, prior_pred, prior_cache)
        raise ValueError(
            f"Panel step {step_name!r} references {attr_name}={target_spec!r}, "
            f"which is not an earlier step in the Panel"
        )

    if target_spec is not None:
        # Reuse cached outputs if the user wired the exact same predictor
        # instance that already ran as an earlier step in this Panel.
        for prior_name, prior_pred, prior_cache in prior_runs:
            if prior_pred is target_spec:
                return _wrap_cached(prior_name, prior_pred, prior_cache)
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
        prior_name, prior_pred, prior_cache = matches[0]
        return _wrap_cached(prior_name, prior_pred, prior_cache)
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
        prior_runs: Sequence[tuple[str, Any, PredictionCache]],
        *,
        window_results_by_name: Mapping[str, Sequence[PeptideResult]] | None = None,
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
    if isinstance(step, Class1ProcessingPredictor):
        mf = (
            resolve_upstream_dependency(
                step_name, step, "mhcflurry_predictor", step.mhcflurry_predictor,
                Kind.antigen_processing, prior_runs, required=False,
                window_results_by_name=window_results_by_name,
            )
            if step.uses_mhcflurry else None
        )
        tap = (
            resolve_upstream_dependency(
                step_name, step, "deeptap_predictor", step.deeptap_predictor,
                Kind.tap_transport, prior_runs, required=False,
                window_results_by_name=window_results_by_name,
            )
            if step.uses_deeptap else None
        )
        pep = (
            resolve_upstream_dependency(
                step_name, step, "pepsickle_predictor", step.pepsickle_predictor,
                Kind.proteasome_cleavage, prior_runs, required=False,
                window_results_by_name=window_results_by_name,
            )
            if step.uses_pepsickle else None
        )
        er = (
            resolve_upstream_dependency(
                step_name, step, "eramer_predictor", step.eramer_predictor,
                Kind.erap_trimming, prior_runs, required=False,
                window_results_by_name=window_results_by_name,
            )
            if step.uses_eramer else None
        )
        return Class1ProcessingPredictor(
            mode=step.mode,
            weights=step.weights,
            mhcflurry_predictor=mf,
            deeptap_predictor=tap,
            pepsickle_predictor=pep,
            eramer_predictor=er,
            include_pepsickle=step.include_pepsickle,
            include_eramer=step.include_eramer,
            precursor_overhangs=step.precursor_overhangs,
            deeptap_aggregation=step.deeptap_aggregation,
            eramer_overhangs=step.eramer_overhangs,
            eramer_aggregation=step.eramer_aggregation,
            flank_length=step.flank_length,
            calibration=step._calibration,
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
            if not hasattr(step, "affinity_predictor"):
                continue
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
    if isinstance(reference_peptides, (str, PeptideInput)):
        reference_peptides = [reference_peptides]
    refs = [_sequence_key(p) for p in reference_peptides]
    return dict.fromkeys(affinity_steps_needing_refs(steps), refs) if refs else {}


def predict_peptide_batch(step, peptides, options, references):
    """Return input-aligned results and the cache for downstream steps."""
    if references:
        keys = [_sequence_key(p) for p in peptides]
        union = list(dict.fromkeys(keys + references))
        checked = aligned_peptide_results(union, step.predict(union, **options))
        cache = dict(zip(union, checked, strict=True))
        return [cache[key] for key in keys], cache
    results = list(aligned_peptide_results(
        peptides, step.predict(peptides, **options),
        n_flanks=options.get("n_flanks"), c_flanks=options.get("c_flanks")))
    keys = prediction_keys(step, peptides, options.get("n_flanks"), options.get("c_flanks"))
    return results, dict(zip(keys, results, strict=True))


def table_prediction_cache(step, inputs, row_keys, results, required=()):
    """Index a table producer by its actual inference inputs, before row reduction."""
    n, c = inputs["n_flanks"], inputs["c_flanks"]
    if n is not None or c is not None:
        # Annotation supplies an empty partner for a one-sided flank column.
        n = n if n is not None else [""] * len(row_keys)
        c = c if c is not None else [""] * len(row_keys)
    keys = prediction_keys(step, inputs["peptides"], n, c)
    cache = {}
    for key, row in zip(keys, row_keys, strict=True):
        if row is None:
            continue
        result = results[row]
        if required and not required.issubset(
                p.allele for p in result.preds if p.kind == Kind.pMHC_affinity):
            continue
        cache[key] = result
    return cache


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
                    ctx.peptide.strip().upper(): indexed[
                        ctx.source_sequence_name, ctx.offset, ctx.peptide.strip().upper()
                    ]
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
            default_peptide_lengths = scan_lengths(default_peptide_lengths)
        self.steps = normalized
        self._explicit_names = explicit_names
        self.default_peptide_lengths = default_peptide_lengths

    @property
    def named_steps(self) -> Mapping[str, Any]:
        """Read-only mapping from step name to predictor."""
        return MappingProxyType(dict(self.steps))

    @property
    def uses_flanking_sequences(self) -> bool:
        """Whether any step in this panel consumes flanking sequences."""
        return any(_step_uses_flanking_sequences(step) for _, step in self.steps)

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
        results, _ = self.predict_with_references(
            peptides, (), n_flanks=n_flanks, c_flanks=c_flanks, **kwargs)
        return results

    def predict_with_references(
            self,
            peptides,
            affinity_references,
            /,
            n_flanks=None,
            c_flanks=None,
            **kwargs) -> tuple[list[PeptideResult], dict[str, PeptideResult]]:
        """Run all steps and also return standalone affinity results for references."""
        self._validate_extra_kwargs(kwargs)
        if isinstance(peptides, pd.DataFrame):
            raise TypeError("Use Panel.annotate() for a table or pass a peptide column")
        materialized_peptides = (
            [peptides] if isinstance(peptides, (str, PeptideInput)) else list(peptides)
        )
        if n_flanks is not None:
            n_flanks = sequence_list(n_flanks)
        if c_flanks is not None:
            c_flanks = sequence_list(c_flanks)

        materialized_kwargs: dict[str, Any] = {}
        for key, value in kwargs.items():
            if (value is not None
                    and not isinstance(value, (str, bytes, dict))
                    and isinstance(value, Iterable)):
                materialized_kwargs[key] = list(value)
            else:
                materialized_kwargs[key] = value

        raw_refs = (
            [affinity_references]
            if isinstance(affinity_references, (str, PeptideInput))
            else list(affinity_references)
        )
        requested = list(dict.fromkeys(_sequence_key(p) for p in raw_refs))

        if not materialized_peptides:
            if n_flanks is not None:
                materialized_kwargs["n_flanks"] = n_flanks
            if c_flanks is not None:
                materialized_kwargs["c_flanks"] = c_flanks
            if materialized_kwargs:
                self.validate_empty_inputs(materialized_kwargs)
            if not requested:
                return [], {}

        resolved_steps = self._ensure_instantiated_steps()
        references = reference_batches(resolved_steps, materialized_kwargs.get("reference_peptides"))

        prior_runs: list[tuple[str, Any, PredictionCache]] = []
        step_outputs: list[list[PeptideResult]] = []
        reference_results: dict[str, list[PeptideResult]] = defaultdict(list)

        for name, step in resolved_steps:
            bound = bind_composite_step(name, step, prior_runs)
            uses_flanks = bool(
                (n_flanks is not None or c_flanks is not None)
                and _step_uses_flanking_sequences(step)
            )
            provides_affinity = bool(requested) and Kind.pMHC_affinity in _step_kind_support(step)
            if not materialized_peptides and not provides_affinity:
                continue
            step_refs = list(references.get(name) or ())
            if provides_affinity:
                step_refs = list(dict.fromkeys(step_refs + requested))

            if isinstance(bound, Panel):
                options = self._step_kwargs(bound, materialized_kwargs)
                results, ref_cache = bound.predict_with_references(
                    materialized_peptides,
                    step_refs,
                    n_flanks=n_flanks,
                    c_flanks=c_flanks,
                    **options,
                )
                keys = prediction_keys(
                    bound,
                    materialized_peptides,
                    n_flanks if uses_flanks else None,
                    c_flanks if uses_flanks else None,
                )
                cache: PredictionCache = dict(zip(keys, results, strict=True))
                for ref_pep, ref_res in ref_cache.items():
                    cache.setdefault(ref_pep, ref_res)
                if provides_affinity:
                    for ref_pep in requested:
                        reference_results[ref_pep].append(ref_cache[ref_pep])
            else:
                step_options = self._step_kwargs(bound, materialized_kwargs)
                batch_refs = (
                    step_refs
                    if (step_refs and not uses_flanks and not step_options)
                    else None
                )
                options = self._step_kwargs(
                    bound,
                    materialized_kwargs,
                    n_flanks=n_flanks if uses_flanks else None,
                    c_flanks=c_flanks if uses_flanks else None,
                )
                if materialized_peptides:
                    results, cache = predict_peptide_batch(
                        bound, materialized_peptides, options, batch_refs)
                else:
                    results, cache = [], {}
                if provides_affinity:
                    standalone = CachedPredictor(
                        bound, cache, required_kind=Kind.pMHC_affinity
                    ).predict(requested)
                    for ref_pep, ref_res in zip(requested, standalone, strict=True):
                        reference_results[ref_pep].append(ref_res)

            prior_runs.append((name, step, cache))
            if materialized_peptides:
                step_outputs.append(results)

        merged = merge_peptide_results(step_outputs) if materialized_peptides else []
        return merged, {
            peptide: PeptideResult.merge(*rows)
            for peptide, rows in reference_results.items()
        }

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
            alt_tpm_column: str | None = None,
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
            Optional mRNA transcript abundance (linear TPM) column for
            ``TESLAClassifier`` (auto-detected from ``"abundance"``,
            ``"peptide_tpm"``, or ``"tpm"``; never auto-detects steady-state
            MS proteomics ``"protein_abundance"``).
        alt_tpm_column : str, optional
            Optional variant-supporting RNA expression column (linear TPM,
            auto-detected from ``"alt_tpm"``).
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

        row_contexts = table_inputs(
            df, peptide_column, allele_column, allele_sep, n_flank_column, c_flank_column,
            reference_peptide_column, variant_position_column, abundance_column, tcr_column,
            alt_tpm_column=alt_tpm_column)
        row_alleles = row_contexts["alleles"]
        allele_cache = row_contexts["allele_cache"]
        union_alleles = sorted({a for alleles in row_alleles or () for a in alleles})
        peptides = row_contexts["peptides"]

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

        prior_runs: list[tuple[str, Any, PredictionCache]] = []
        for name, predictor, specs in built_steps:
            if is_composite_step(predictor):
                bound = bind_composite_step(name, predictor, prior_runs)
                row_keys, results_by_key = _run_predictor_for_rows(
                    bound, row_contexts)
                cache = table_prediction_cache(predictor, row_contexts, row_keys, results_by_key)
                prior_runs.append((name, predictor, cache))
            elif (name in affinity_steps_for_refs
                  and not _step_uses_flanking_sequences(predictor)):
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
                # Never substitute the last genotype for the full affinity panel.
                required = (set(getattr(predictor, "alleles", ()))
                            if name in affinity_steps_for_refs else set())
                cache = table_prediction_cache(
                    predictor, row_contexts, row_keys, results_by_key, required)
                prior_runs.append((name, predictor, cache))

            for spec in specs:
                write_annotation(
                    df, spec, row_keys, results_by_key, row_alleles,
                    allele_cache=allele_cache)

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
        return scan_lengths(peptide_lengths)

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
                if _step_uses_flanking_sequences(step):
                    return None
                continue
            resolver = getattr(step, "protein_input_flank_lengths", None)
            if resolver is None:
                resolver = getattr(step, "protein_flank_lengths", None)
            if inspect.isclass(step) or not callable(resolver):
                if not _step_uses_flanking_sequences(step):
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
        sequence_dict = {
            name: seq.strip().upper() if isinstance(seq, str) else seq
            for name, seq in _normalize_sequence_dict(sequence_dict).items()
        }
        lengths = self.resolve_peptide_lengths(peptide_lengths)
        # Multiple branches can consume the same per-peptide inputs.
        for key, value in kwargs.items():
            if isinstance(value, Iterator):
                kwargs[key] = list(value)
        requested = list(dict.fromkeys(sequence_list(affinity_references)))
        if not sequence_dict or max(map(len, sequence_dict.values())) < min(lengths):
            self.validate_empty_inputs(kwargs, peptide_lengths=lengths)
            if not requested:
                return {}, {}

        resolved_steps = self._ensure_instantiated_steps()
        if (len(resolved_steps) == 1 and not flank_length and not kwargs
                and not requested and not is_composite_step(resolved_steps[0][1])):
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
            peptide_only = not _step_uses_flanking_sequences(step)
            refs = references.get(name)
            provides_affinity = bool(requested) and Kind.pMHC_affinity in _step_kind_support(step)
            if not contexts and not provides_affinity:
                continue
            if provides_affinity:
                refs = (refs or []) + requested
            cache = {}
            if callable(scan) and not (peptide_only and options):
                if isinstance(
                        step,
                        (ProcessingPredictor, CleavagePeptidePredictor, Panel,
                         Class1ProcessingPredictor)):
                    options["flank_length"] = flank_length
                if isinstance(step, Class1ProcessingPredictor):
                    window_results_by_name = {
                        prior_name: [
                            prior_indexed[
                                ctx.source_sequence_name,
                                ctx.offset,
                                ctx.peptide.strip().upper(),
                            ]
                            for ctx in contexts
                        ]
                        for prior_name, prior_indexed in contextual.items()
                    }
                    bound = bind_composite_step(
                        name, step, prior_runs,
                        window_results_by_name=window_results_by_name)
                    raw_by_seq = bound.predict_proteins(
                        sequence_dict, peptide_lengths=lengths, **options)
                else:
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
                        indexed[(seq_name, location.offset, location.peptide.strip().upper())] = res
                    if peptide_only and flank_length:
                        # Record flanks after aligning the native batch, which
                        # may have been scored in a different window order.
                        for window in windows:
                            key = (seq_name, window.offset, window.peptide.strip().upper())
                            indexed[key] = PeptideResult(preds=tuple(
                                replace(p, n_flank=window.n_flank, c_flank=window.c_flank)
                                for p in indexed[key].preds))
                if has_composites:
                    if not peptide_only and any(
                            canonical_kind(kind) in _COMPOSITE_INPUT_KINDS
                            for kind in step.kind_support()):
                        contextual[name] = indexed
                    elif peptide_only:
                        for (_, _, peptide), result in indexed.items():
                            cache[peptide] = result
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
                    indexed[(ctx.source_sequence_name, ctx.offset, ctx.peptide.strip().upper())] = (
                        PeptideResult(preds=relocated_preds)
                    )
            per_step_by_key.append(indexed)
            if provides_affinity:
                standalone = CachedPredictor(
                    step, cache, required_kind=Kind.pMHC_affinity
                ).predict(requested)
                for peptide, result in zip(requested, standalone, strict=True):
                    reference_results[peptide].append(result)
            if has_composites:
                prior_runs.append((name, step, cache))

        out: dict[str, list[PeptideResult]] = defaultdict(list)
        for ctx in contexts:
            key = (ctx.source_sequence_name, ctx.offset, ctx.peptide.strip().upper())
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
