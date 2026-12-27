"""Named sequence-context cleavage assessments with lossless epitope overlays.

Input records and output manifests are JSON-compatible mappings. All intervals
are zero-based and half-open; bond b divides sequence[:b] and sequence[b:].
Scenario labels describe the user's question, not a learned cell-type model.
Whole-substrate MMP evidence (CleaveNet) is kept in its own separate
``substrate_assessments`` track and never collapsed into per-bond cleavage
tracks or combined survival probabilities.
"""

from copy import deepcopy
from dataclasses import asdict, replace
import html
import json
import math
from pathlib import Path

from .cleavage import CleavageModel, CleavageResult
from .cleavenet import (
    ASSAY as CLEAVENET_ASSAY,
    ENDPOINT as CLEAVENET_ENDPOINT,
    ENZYMES as CLEAVENET_ENZYMES,
    PAPER as CLEAVENET_PAPER,
    CleaveNetResult,
)
from .peptide_input import PeptideInput, sequence_only_chemistry_error
from .peptidases import (
    cleavage_model_requires_activation,
    cleavage_models,
    get_cleavage_model,
)
from .pred import Kind
from .substrate_reference import PeptidaseSubstrateReference


SCENARIO_COMPARTMENTS = {
    "tumor": ("cytosol", "er"),
    "apc": ("cytosol", "er", "endosome"),
    "extracellular": ("extracellular", "serum", "plasma"),
}

SUBSTRATE_CLEAVAGE_MODELS = ("cleavenet",)
SUBSTRATE_MODEL_COMPARTMENTS = {
    "cleavenet": ("extracellular",),
}
SUBSTRATE_COVERAGE_GAPS = {
    "cleavenet": [
        "CleaveNet scores whole 1-10-residue substrates (or overlapping 10-mer windows) as relative cleavage Z-scores across 18 isolated MMPs; it does not locate a scissile bond or estimate intact-peptide survival probability.",
        "Endogenous pro-MMP zymogen activation, TIMP inhibition, extracellular-matrix localization, and unmodified free-peptide (non-FRET) validation remain unmodeled (#476).",
    ],
}

_COVERAGE_GAPS = {
    "tumor": [
        "No cell-specific enzyme abundance, IFN response, MHC protection or processing kinetics.",
        "Cytosolic peptidase rules are partial; THOP1/NLN entries are exact-source observations.",
    ],
    "apc": [
        "ITCell B/S internal and H initial-trimming profiles and MEROPS CTSL/LGMN PWMs are sequence-specificity log2 enrichment profiles, not calibrated cleavage probabilities or cellular kinetics; CTSL and LGMN/AEP also provide activation- and pH-scoped recognition rules plus exact-source catalogs (#470, #514, #515, #875).",
        "IRAP is an exact-substrate reference, not prediction on new vaccine sequences.",
        "No uptake, endosomal escape, pH/activation or primary-DC presentation calibration.",
    ],
    "extracellular": [
        "Enzyme-location annotations do not establish activity or calibration in serum/plasma.",
        "No competing-reaction kinetics, intact-peptide half-life or systemic clearance prediction.",
    ],
}


def _json_copy(value):
    # This also refuses NaN, custom objects and non-JSON evidence before inference.
    return json.loads(json.dumps(value, allow_nan=False))


def _identifier(value, name):
    if not isinstance(value, str) or not value.strip():
        raise ValueError("%s must be a nonempty string" % name)
    return value


def _interval(value, length):
    start, end = value["start"], value["end"]
    if type(start) is not int or type(end) is not int or not 0 <= start < end <= length:
        raise ValueError("Intervals must be zero-based, half-open and inside the sequence")
    return start, end


def normalize_cleavage_input(value):
    """Validate a named full sequence or a named peptide with explicit flanks.

    Extra JSON source/evidence fields are retained. ``source_start`` refers to
    the start of the entire supplied sequence, including flanks. A native
    window has unknown molecular termini. A construct's terminal chemistry
    must be supplied to enable chemistry-dependent models.
    """
    value = _json_copy(value)
    _identifier(value.get("id"), "input id")
    scope = value.setdefault("scope", "native_window")
    if scope not in ("native_window", "protein", "construct"):
        raise ValueError("scope must be native_window, protein or construct")
    if "proforma" in value and "sequence" not in value:
        parsed = PeptideInput.from_proforma(value["proforma"])
        value["sequence"] = parsed.sequence
        value.setdefault("n_term", parsed.n_term)
        value.setdefault("c_term", parsed.c_term)
        if parsed.modifications:
            value.setdefault(
                "modifications", [[pos, mod] for pos, mod in parsed.modifications]
            )
        if parsed.unlocalized_modifications:
            value.setdefault(
                "unlocalized_modifications", list(parsed.unlocalized_modifications)
            )
    if "sequence" not in value:
        peptide = PeptideInput(value["peptide"]).sequence
        n_flank, c_flank = value["n_flank"], value["c_flank"]
        if not isinstance(n_flank, str) or not isinstance(c_flank, str):
            raise ValueError("Flanks must be strings, including explicit empty strings")
        value["sequence"] = n_flank + peptide + c_flank
        value.setdefault("epitopes", [{
            "id": value["id"], "start": len(n_flank),
            "end": len(n_flank) + len(peptide), "sequence": peptide}])
    elif any(key in value for key in ("peptide", "n_flank", "c_flank")):
        # Normalized peptide-mode records retain their original fields.
        if value.get("n_flank", "") + value.get("peptide", "") + value.get("c_flank", "") != value["sequence"]:
            raise ValueError("Sequence contradicts supplied peptide and flanks")
    value.setdefault("n_term", "unknown")
    value.setdefault("c_term", "unknown")
    value.setdefault("source_start", 0)
    value.setdefault("source_id", value["id"])
    parent = _peptide(value)
    if "proforma" in value:
        parsed_check = PeptideInput.from_proforma(value["proforma"])
        if (
            parent.sequence != parsed_check.sequence
            or parent.n_term != parsed_check.n_term
            or parent.c_term != parsed_check.c_term
            or parent.modifications != parsed_check.modifications
            or parent.unlocalized_modifications != parsed_check.unlocalized_modifications
        ):
            raise ValueError("Input chemistry fields contradict supplied proforma")
    if scope == "native_window" and (parent.n_term != "unknown" or parent.c_term != "unknown"):
        raise ValueError("Native windows do not establish molecular termini")
    epitope_ids = []
    for epitope in value.setdefault("epitopes", []):
        epitope_ids.append(_identifier(epitope.get("id"), "epitope id"))
        start, end = _interval(epitope, len(parent.sequence))
        expected = parent.sequence[start:end]
        if epitope.setdefault("sequence", expected) != expected:
            raise ValueError("Epitope sequence contradicts its interval")
    if len(epitope_ids) != len(set(epitope_ids)):
        raise ValueError("Epitope IDs must be unique within an input")
    fragment_ids = []
    for fragment in value.setdefault("fragments", []):
        fragment_ids.append(_identifier(fragment.get("id"), "fragment id"))
        _identifier(fragment.get("assumption"), "fragment production assumption")
        start, end = _interval(fragment, len(parent.sequence))
        parent.fragment(start, end, n_term=fragment["n_term"], c_term=fragment["c_term"])
    if len(fragment_ids) != len(set(fragment_ids)):
        raise ValueError("Fragment IDs must be unique within an input")
    return value


def _peptide(value):
    return PeptideInput(
        value["sequence"], n_term=value["n_term"], c_term=value["c_term"],
        attachments=value.get("attachments", ()),
        occurrence_id=value.get("occurrence_id"),
        modifications=value.get("modifications", ()),
        unlocalized_modifications=value.get("unlocalized_modifications", ()),
        source_sequence_name=value["source_id"], source_start=value["source_start"],
        source_gene=value.get("source_gene"),
        source_species=value.get("source_species"),
        context=value.get("context"))


def _normalize_scenarios(scenarios):
    result = _json_copy(list(scenarios))
    names = []
    compartments = {c for m in cleavage_models() for c in m.compartments}
    for scenario in result:
        names.append(_identifier(scenario.get("id"), "scenario id"))
        context = scenario["context"]
        if context not in SCENARIO_COMPARTMENTS:
            raise ValueError("Scenario context must be tumor, apc or extracellular")
        selected = scenario.setdefault("compartments", list(SCENARIO_COMPARTMENTS[context]))
        if not isinstance(selected, list) or not selected or set(selected) - compartments:
            raise ValueError("Scenario requires known compartments")
        has_substrate = "substrate_models" in scenario
        substrate_models = scenario.get("substrate_models", [])
        if has_substrate:
            if (
                not isinstance(substrate_models, list)
                or any(not isinstance(m, str) for m in substrate_models)
            ):
                raise ValueError("substrate_models must be a list of model names")
            if len(set(substrate_models)) != len(substrate_models):
                raise ValueError("Duplicate substrate model in scenario")
            unknown_sub = set(substrate_models) - set(SUBSTRATE_CLEAVAGE_MODELS)
            if unknown_sub:
                raise ValueError(
                    "Unknown substrate cleavage model(s): %s"
                    % ", ".join(sorted(unknown_sub))
                )
        models = scenario.get("models")
        if models is None:
            if substrate_models:
                models = []
                scenario["models"] = models
            else:
                raise ValueError("Each scenario requires an explicit nonempty model list")
        if not isinstance(models, list) or any(not isinstance(m, str) for m in models):
            raise ValueError("Each scenario requires a list of model names")
        if not models and not substrate_models:
            raise ValueError("Each scenario requires an explicit nonempty model list")
        if len(set(models)) != len(models):
            raise ValueError("Duplicate model in scenario")
        states = scenario.setdefault("enzyme_states", {})
        if not isinstance(states, dict) or any(v not in ("active", "inactive", "zymogen", "unknown") for v in states.values()):
            raise ValueError("Invalid enzyme_states")
    if len(names) != len(set(names)):
        raise ValueError("Scenario IDs must be unique")
    return result


def cleavage_overlays(value, result, *, fragment=None, legacy=False):
    """Map native evidence to epitope interiors and separate N/C boundaries.

    No threshold or aggregate probability is applied. A fragment boundary is
    not an experimentally produced terminus; its production assumption stays
    on every overlay. Unreturned bonds remain explicit unassessed entries.
    """
    offset = result.peptide.source_start - value["source_start"]
    sites = (result.to_dict()["sites"] if not legacy else [
        dict(asdict(site), source_bond=result.peptide.source_start + site.bond)
        for site in result.sites])
    by_bond = {site["bond"] + offset: site for site in sites}

    def observation(bond):
        row = {"bond": bond, "source_bond": value["source_start"] + bond}
        if bond in (0, len(value["sequence"])):
            return dict(row, status="sequence_endpoint")
        if bond in by_bond:
            return dict(by_bond[bond], **row)
        reason = result.unsupported_reason or "Model did not assess this bond"
        if fragment and not fragment["start"] < bond < fragment["end"]:
            reason = "Bond is outside this conditional fragment or at its endpoint"
        return dict(row, status="unassessed", reason=reason)

    return [{
        "epitope": deepcopy(epitope),
        "conditional_on": deepcopy(fragment),
        "substrate_observation": result.substrate_observation,
        "n_boundary": observation(epitope["start"]),
        "c_boundary": observation(epitope["end"]),
        "internal": [observation(b) for b in range(epitope["start"] + 1, epitope["end"])],
    } for epitope in value["epitopes"]]


def serialize_substrate_window(value, result):
    """Convert one ``CleaveNetResult`` into a coordinate-preserving batch window record."""
    peptide = result.peptide_input
    window_start = peptide.source_start - value["source_start"]
    window_end = window_start + len(peptide.sequence)
    if window_start < 0 or window_end > len(value["sequence"]):
        raise ValueError("Substrate window coordinates fall outside the parent input sequence")
    if value["sequence"][window_start:window_end] != peptide.sequence:
        raise ValueError("Substrate window sequence contradicts parent sequence at its coordinates")
    return {
        "window_start": window_start,
        "window_end": window_end,
        "source_start": peptide.source_start,
        "source_end": peptide.source_start + len(peptide.sequence),
        "sequence": peptide.sequence,
        "padded_sequence": result.padded_sequence,
        "applicability": result.applicability,
        "cache_key": result.cache_key,
        "scores": [asdict(score) for score in result.scores],
    }


def substrate_cleavage_overlays(value, windows, *, fragment=None, unsupported_reason=None):
    """Map whole-substrate or 10-mer window MMP scores onto epitope intervals.

    Preserves exact zero-based half-open window coordinates, overlap geometry,
    and per-enzyme peak windows (retaining exact ties). Never invents a
    central scissile bond, a release assumption, or a combined survival
    probability across enzymes.

    Parameters
    ----------
    value : Mapping
        Normalized input dict from :func:`normalize_cleavage_input`.
    windows : Sequence of CleaveNetResult or dict
        Assessed ``CleaveNetResult`` instances or serialized window dicts from
        :func:`serialize_substrate_window`.
    fragment : Mapping or None, optional
        Conditional fragment dict if this assessment was run on a fragment.
    unsupported_reason : str or None, optional
        Explicit reason when the substrate model abstained on this input.

    Returns
    -------
    list[dict]
        One substrate-cleavage overlay per epitope in ``value["epitopes"]``.
    """
    normalized = [
        serialize_substrate_window(value, item)
        if isinstance(item, CleaveNetResult)
        else dict(item)
        for item in windows
    ]
    overlays = []
    for epitope in value["epitopes"]:
        e_start, e_end = epitope["start"], epitope["end"]
        overlapping = []
        for win in normalized:
            w_start, w_end = win["window_start"], win["window_end"]
            if w_start < e_end and w_end > e_start:
                ov_start = max(w_start, e_start)
                ov_end = min(w_end, e_end)
                if w_start == e_start and w_end == e_end:
                    rel = "exact"
                elif w_start <= e_start and w_end >= e_end:
                    rel = "contains_epitope"
                elif w_start >= e_start and w_end <= e_end:
                    rel = "within_epitope"
                else:
                    rel = "partial_overlap"
                overlapping.append((win, {
                    "window_start": w_start,
                    "window_end": w_end,
                    "source_start": win["source_start"],
                    "source_end": win["source_end"],
                    "sequence": win["sequence"],
                    "padded_sequence": win["padded_sequence"],
                    "overlap_start": ov_start,
                    "overlap_end": ov_end,
                    "overlap_length": ov_end - ov_start,
                    "relationship": rel,
                    "applicability": win["applicability"],
                }))
        overlapping.sort(key=lambda pair: (pair[0]["window_start"], pair[0]["window_end"]))

        peak_by_enzyme = {}
        if overlapping:
            for enzyme in CLEAVENET_ENZYMES:
                enzyme_entries = []
                for win, _ in overlapping:
                    for score in win["scores"]:
                        if score["enzyme"] == enzyme:
                            enzyme_entries.append((win, score))
                            break
                if not enzyme_entries:
                    continue
                max_z = max(score["z_score"] for _, score in enzyme_entries)
                tied = [
                    {
                        "window_start": win["window_start"],
                        "window_end": win["window_end"],
                        "source_start": win["source_start"],
                        "source_end": win["source_end"],
                        "sequence": win["sequence"],
                        "z_score": score["z_score"],
                        "ensemble_sd": score["ensemble_sd"],
                    }
                    for win, score in enzyme_entries
                    if score["z_score"] == max_z
                ]
                peak_by_enzyme[enzyme] = {
                    "max_z_score": max_z,
                    "tied_windows": tied,
                }

        reason = None
        if not overlapping:
            if unsupported_reason:
                reason = unsupported_reason
            elif fragment and not (fragment["start"] < e_end and fragment["end"] > e_start):
                reason = "Epitope is outside this conditional fragment"
            else:
                reason = "No assessed substrate window overlapped this epitope"

        overlays.append({
            "epitope": deepcopy(epitope),
            "conditional_on": deepcopy(fragment),
            "kind": Kind.substrate_cleavage,
            "endpoint": CLEAVENET_ENDPOINT,
            "overlapping_windows": [summary for _, summary in overlapping],
            "peak_windows_by_enzyme": peak_by_enzyme,
            "unassessed_reason": reason,
        })
    return overlays


def substrate_model_catalog_entry(name, result=None):
    """Build source-attributed metadata for a whole-substrate model in a batch report."""
    if name != "cleavenet":
        raise ValueError("Unknown substrate cleavage model %r" % name)
    entry = {
        "name": "cleavenet",
        "kind": Kind.substrate_cleavage,
        "endpoint": CLEAVENET_ENDPOINT,
        "score_units": "dimensionless Z-score",
        "assay": CLEAVENET_ASSAY,
        "reference": CLEAVENET_PAPER,
        "enzymes": list(CLEAVENET_ENZYMES),
        "compartments": list(SUBSTRATE_MODEL_COMPARTMENTS["cleavenet"]),
        "assay_conditions": "model uses sequence only; no enzyme dose, incubation, pH or matrix inputs",
        "training_source": "Kukreja et al. 2015 mRNA-display data; pinned splits/kukreja",
        "validation": (
            "official-source conformance plus leakage-audited FRET validation "
            "(cleavenet_validation_reference.json); free unmodified peptides and "
            "physiological fluids remain unvalidated"
        ),
        "predictor_version": None,
        "inventory": None,
        "runtime": None,
    }
    if result is not None:
        entry["predictor_version"] = result.inventory.predictor_version
        entry["inventory"] = result.inventory.to_dict()
        entry["runtime"] = dict(result.runtime)
    return entry


def _run_substrate_batch(inputs, scenarios, *, substrate_predictors, raise_on_error):
    from .cleavenet import CleaveNet

    substrate_predictors = {} if substrate_predictors is None else dict(substrate_predictors)
    requested_models = sorted({
        name
        for scenario in scenarios
        for name in scenario.get("substrate_models", ())
    })
    for name in substrate_predictors:
        if name not in SUBSTRATE_CLEAVAGE_MODELS:
            raise ValueError("Unknown substrate cleavage model %r" % name)

    # Collect tasks and deduplicate identical window sequences per model.
    unique_windows: dict[str, dict[str, object]] = {name: {} for name in requested_models}
    tasks = []
    for scenario in scenarios:
        for value in inputs:
            parent = _peptide(value)
            for fragment in [None] + value["fragments"]:
                peptide = parent if fragment is None else parent.fragment(
                    fragment["start"], fragment["end"],
                    n_term=fragment["n_term"], c_term=fragment["c_term"],
                )
                for name in scenario.get("substrate_models", ()):
                    chem_error = sequence_only_chemistry_error(peptide)
                    if chem_error:
                        window_mode = None
                        window_peptides = ()
                    elif len(peptide.sequence) <= 10:
                        window_mode = "whole_substrate"
                        window_peptides = (peptide,)
                    else:
                        window_mode = "sliding_10mer"
                        window_peptides = tuple(
                            replace(
                                peptide,
                                sequence=peptide.sequence[start:start + 10],
                                source_start=peptide.source_start + start,
                            )
                            for start in range(len(peptide.sequence) - 9)
                        )
                    for wp in window_peptides:
                        unique_windows[name].setdefault(wp.sequence, None)
                    tasks.append((scenario, value, fragment, name, chem_error, window_mode, window_peptides))

    model_errors: dict[str, Exception] = {}
    for name in requested_models:
        seqs = list(unique_windows[name])
        if not seqs:
            continue
        try:
            predictor = substrate_predictors.get(name)
            if predictor is None:
                predictor = CleaveNet()
            returned = list(predictor.predict(seqs))
            if len(returned) != len(seqs):
                raise ValueError("Substrate predictor returned the wrong number of results")
            for seq, res in zip(seqs, returned):
                if not isinstance(res, CleaveNetResult) or res.peptide_input.sequence != seq:
                    raise ValueError("Substrate predictor changed input sequence or result type")
                unique_windows[name][seq] = res
        except Exception as error:
            if raise_on_error:
                raise
            model_errors[name] = error

    substrate_catalog = {name: substrate_model_catalog_entry(name) for name in requested_models}
    substrate_assessments = []
    for scenario, value, fragment, name, chem_error, window_mode, window_peptides in tasks:
        row = {
            "input_id": value["id"],
            "scenario_id": scenario["id"],
            "model": name,
            "kind": Kind.substrate_cleavage,
            "fragment": deepcopy(fragment),
            "window_mode": window_mode,
            "status": None,
            "unsupported_reason": None,
            "error": None,
            "windows": [],
            "overlays": [],
        }
        if chem_error:
            row["status"] = "unsupported"
            row["unsupported_reason"] = chem_error
            row["overlays"] = substrate_cleavage_overlays(
                value, (), fragment=fragment, unsupported_reason=chem_error
            )
        elif name in model_errors:
            err = model_errors[name]
            row["status"] = "failed"
            row["error"] = "%s: %s" % (type(err).__name__, err)
        else:
            occurrence_results = []
            for wp in window_peptides:
                cached = unique_windows[name][wp.sequence]
                assert isinstance(cached, CleaveNetResult)
                occ = replace(cached, peptide_input=wp)
                occurrence_results.append(occ)
                if substrate_catalog[name]["predictor_version"] is None:
                    substrate_catalog[name] = substrate_model_catalog_entry(name, occ)
            serialized = [serialize_substrate_window(value, occ) for occ in occurrence_results]
            row["status"] = "assessed"
            row["windows"] = serialized
            row["overlays"] = substrate_cleavage_overlays(value, serialized, fragment=fragment)
        substrate_assessments.append(row)
    return substrate_catalog, substrate_assessments


def predict_cleavage_batch(inputs, scenarios, *, predictors=None, substrate_predictors=None,
                           reference_panels=(), raise_on_error=False):
    """Assess named occurrences under explicitly selected biological scenarios.

    Parameters
    ----------
    inputs : iterable of dict
        Named sequences/peptide occurrences accepted by normalize_cleavage_input.
    scenarios : iterable of dict
        Named tumor/APC/extracellular questions with explicit model lists.
        Compartments filter enzyme locations, not experimental validation.
        Scenarios may optionally include ``substrate_models`` (e.g.
        ``["cleavenet"]``) to retain whole-substrate MMP evidence in a
        separate ``substrate_assessments`` track (schema version 5).
    predictors : mapping, optional
        Already constructed canonical per-bond predictors keyed by exact model
        name. Useful for user-managed assets and source-observation adapters.
    substrate_predictors : mapping, optional
        Already constructed whole-substrate predictors keyed by exact substrate
        model name (e.g. ``{"cleavenet": CleaveNet(...)}``).
    reference_panels : iterable of dict
        Experimental source catalogs with ``model`` and ``cases`` fields,
        using the PeptidaseSubstrateReference contract. One named panel per
        assay/condition; exact sequence/chemistry lookup never extrapolates.
        Panels are retained in the output so imported observations round-trip.
    raise_on_error : bool
        Raise backend errors instead of retaining failed assessment records.

    Returns
    -------
    dict
        Versioned JSON manifest retaining inputs, scenarios, model results,
        conditional fragments, epitope overlays and declared coverage gaps.
        Emits schema version 4 when only per-bond models are selected, and
        schema version 5 with separate ``substrate_models`` and
        ``substrate_assessments`` when any scenario requests
        ``substrate_models``.
    """
    inputs = [normalize_cleavage_input(value) for value in inputs]
    if len({v["id"] for v in inputs}) != len(inputs):
        raise ValueError("Input IDs must be unique")
    scenarios = _normalize_scenarios(scenarios)
    predictors = {} if predictors is None else dict(predictors)
    reference_panels = _json_copy(list(reference_panels))
    catalog = {m.name: m for m in cleavage_models(include_optional=True)}
    for panel in reference_panels:
        predictor = PeptidaseSubstrateReference(panel["model"], panel["cases"])
        name = predictor.model.name
        if name in catalog or name in predictors:
            raise ValueError("Imported reference panel duplicates model name %r" % name)
        predictors[name] = predictor
    catalog.update({name: p.model for name, p in predictors.items()})
    # Validate model selection before running any optional backend.
    for scenario in scenarios:
        for name in scenario["models"]:
            if name not in catalog:
                raise ValueError("Unknown cleavage model %r" % name)
            if not set(catalog[name].compartments) & set(scenario["compartments"]):
                raise ValueError("Model %s is outside the scenario compartments" % name)
        for sub_name in scenario.get("substrate_models", ()):
            if not set(SUBSTRATE_MODEL_COMPARTMENTS[sub_name]) & set(scenario["compartments"]):
                raise ValueError("Substrate model %s is outside the scenario compartments" % sub_name)
        selected_enzymes = {catalog[name].enzyme for name in scenario["models"]}
        if set(scenario["enzyme_states"]) - selected_enzymes:
            raise ValueError("Enzyme state supplied without selecting that enzyme")
        activatable_selected = {
            catalog[name].enzyme
            for name in scenario["models"]
            if (
                (name not in predictors and cleavage_model_requires_activation(name))
                or (name in predictors and getattr(predictors[name], "requires_activation", False))
            )
        }
        non_activatable_states = set(scenario["enzyme_states"]) - activatable_selected
        if non_activatable_states:
            raise ValueError(
                "Explicit enzyme_states are only supported for activation-gated models; "
                "not supported for %s" % ", ".join(sorted(non_activatable_states))
            )
    groups, tasks, assessments = {}, [], []
    for scenario in scenarios:
        for value in inputs:
            parent = _peptide(value)
            for fragment in [None] + value["fragments"]:
                peptide = parent if fragment is None else parent.fragment(
                    fragment["start"], fragment["end"],
                    n_term=fragment["n_term"], c_term=fragment["c_term"])
                for name in scenario["models"]:
                    if name in predictors:
                        is_reference_panel = isinstance(predictors[name], PeptidaseSubstrateReference)
                        state = (
                            None
                            if is_reference_panel or not getattr(predictors[name], "requires_activation", False)
                            else scenario["enzyme_states"].get(catalog[name].enzyme)
                        )
                    else:
                        state = (
                            scenario["enzyme_states"].get(catalog[name].enzyme)
                            if cleavage_model_requires_activation(name)
                            else None
                        )
                    model_input = replace(peptide, source_sequence_name=None, source_start=0)
                    model_key = (name, state)
                    groups.setdefault(model_key, {}).setdefault(model_input, None)
                    row = dict(input_id=value["id"], scenario_id=scenario["id"],
                               model=name, fragment=deepcopy(fragment), result=None,
                               overlays=[], error=None)
                    tasks.append((row, value, peptide, model_key, model_input))
    for (name, state), pending in groups.items():
        try:
            if name in predictors:
                if state is not None:
                    raise ValueError("Configure activation on a supplied predictor directly")
                predictor = predictors[name]
            else:
                predictor = get_cleavage_model(name, enzyme_state=state)
            predict_many = getattr(predictor, "predict_many", None)
            if predict_many is not None:
                returned = tuple(predict_many(tuple(pending)))
                if len(returned) != len(pending):
                    raise ValueError("Batch predictor returned the wrong number of results")
                pending.update(zip(pending, returned))
            else:
                for peptide in pending:
                    try:
                        pending[peptide] = predictor.predict(peptide)
                    except Exception as error:
                        if raise_on_error:
                            raise
                        pending[peptide] = error
        except Exception as error:
            if raise_on_error:
                raise
            pending.update(dict.fromkeys(pending, error))
    actual_models = {}
    for row, value, peptide, model_key, model_input in tasks:
        try:
            prediction = groups[model_key][model_input]
            if isinstance(prediction, Exception):
                raise prediction
            if prediction.peptide != model_input or prediction.model.name != row["model"]:
                raise ValueError("Predictor changed input or model identity")
            result = replace(prediction, peptide=peptide)
            result_value = result.to_dict()
            model_value = result_value.pop("model")
            existing = actual_models.get(row["model"])
            if existing is not None and existing != model_value:
                raise ValueError("Conflicting metadata for cleavage model %r" % row["model"])
            actual_models[row["model"]] = model_value
            row.update(status="unsupported" if result.unsupported_reason else "assessed",
                       result=result_value,
                       overlays=cleavage_overlays(value, result, fragment=row["fragment"]))
        except Exception as error:
            if raise_on_error:
                raise
            row.update(status="failed", error="%s: %s" % (type(error).__name__, error))
        assessments.append(row)
    models = {name: actual_models.get(name, catalog[name].to_dict())
              for scenario in scenarios for name in scenario["models"]}

    has_substrate_models = any(scenario.get("substrate_models") for scenario in scenarios)
    coverage_gaps = {}
    for s in scenarios:
        gaps = list(_COVERAGE_GAPS[s["context"]])
        for sub_name in s.get("substrate_models", ()):
            gaps.extend(SUBSTRATE_COVERAGE_GAPS[sub_name])
        coverage_gaps[s["id"]] = gaps

    if not has_substrate_models:
        return _json_copy(dict(
            schema_version=4,
            inputs=inputs,
            scenarios=scenarios,
            models=models,
            reference_panels=reference_panels,
            assessments=assessments,
            coverage_gaps=coverage_gaps,
        ))

    substrate_catalog, substrate_assessments = _run_substrate_batch(
        inputs,
        scenarios,
        substrate_predictors=substrate_predictors,
        raise_on_error=raise_on_error,
    )
    return _json_copy(dict(
        schema_version=5,
        inputs=inputs,
        scenarios=scenarios,
        models=models,
        substrate_models=substrate_catalog,
        reference_panels=reference_panels,
        assessments=assessments,
        substrate_assessments=substrate_assessments,
        coverage_gaps=coverage_gaps,
    ))


def _validate_substrate_assessments(value, inputs, scenarios):
    selected = {
        name for scenario in scenarios.values() for name in scenario.get("substrate_models", ())
    }
    sub_models = value.get("substrate_models", {})
    if set(sub_models) != selected:
        raise ValueError("Batch substrate_models catalog does not match requested substrate models")
    for name, metadata in sub_models.items():
        if metadata.get("name") != name or metadata.get("kind") != Kind.substrate_cleavage:
            raise ValueError("Batch substrate model metadata contradicts its name or kind")

    keys = set()
    for row in value.get("substrate_assessments", ()):
        source = inputs[row["input_id"]]
        scenario = scenarios[row["scenario_id"]]
        if row["model"] not in scenario.get("substrate_models", ()):
            raise ValueError("Substrate assessment model was not requested")
        if row.get("kind") != Kind.substrate_cleavage:
            raise ValueError("Substrate assessment kind must be substrate_cleavage")
        fragment = row["fragment"]
        if fragment is not None and fragment not in source["fragments"]:
            raise ValueError("Unknown conditional fragment")
        key = (source["id"], scenario["id"], row["model"], fragment["id"] if fragment else None)
        if key in keys:
            raise ValueError("Duplicate substrate assessment")
        keys.add(key)

        status = row["status"]
        if status == "failed":
            if not row["error"] or row["windows"] or row["overlays"]:
                raise ValueError("Failed substrate assessment must retain an error without windows")
            continue
        if status == "unsupported":
            if not row["unsupported_reason"] or row["windows"] or row["error"] is not None:
                raise ValueError("Unsupported substrate assessment must retain a reason without windows")
            expected_overlays = _json_copy(substrate_cleavage_overlays(
                source, (), fragment=fragment, unsupported_reason=row["unsupported_reason"]
            ))
            if row["overlays"] != expected_overlays:
                raise ValueError("Saved substrate overlays contradict unsupported status")
            continue
        if status != "assessed" or row["error"] is not None or row["unsupported_reason"] is not None:
            raise ValueError("Saved substrate assessment status contradicts evidence")

        expected_peptide = _peptide(source)
        if fragment:
            expected_peptide = expected_peptide.fragment(
                fragment["start"], fragment["end"],
                n_term=fragment["n_term"], c_term=fragment["c_term"],
            )
        parent_offset = expected_peptide.source_start - source["source_start"]
        windows = row["windows"]
        if not windows:
            raise ValueError("Assessed substrate row must contain at least one window")
        if len(expected_peptide.sequence) <= 10:
            expected_intervals = [(parent_offset, parent_offset + len(expected_peptide.sequence))]
        else:
            expected_intervals = [
                (parent_offset + start, parent_offset + start + 10)
                for start in range(len(expected_peptide.sequence) - 9)
            ]
        actual_intervals = []
        for win in windows:
            if "bond" in win:
                raise ValueError("Whole-substrate window must not contain per-bond labels")
            w_start, w_end = win["window_start"], win["window_end"]
            actual_intervals.append((w_start, w_end))
            if win["source_start"] != source["source_start"] + w_start or win["source_end"] != source["source_start"] + w_end:
                raise ValueError("Saved substrate window source coordinates contradict parent offset")
            if win["sequence"] != source["sequence"][w_start:w_end]:
                raise ValueError("Saved substrate window sequence contradicts parent sequence")
            scores = win["scores"]
            if [s["enzyme"] for s in scores] != list(CLEAVENET_ENZYMES):
                raise ValueError("Saved substrate window enzyme set or order is invalid")
            for s in scores:
                for field_name in ("z_score", "ensemble_sd"):
                    v = s[field_name]
                    if isinstance(v, bool) or not isinstance(v, (int, float)) or not math.isfinite(v):
                        raise ValueError("Nonfinite substrate score")
                if s["ensemble_sd"] < 0:
                    raise ValueError("Negative substrate ensemble_sd")
        if actual_intervals != expected_intervals:
            raise ValueError("Saved substrate windows do not match expected coordinate intervals")
        if row["overlays"] != _json_copy(substrate_cleavage_overlays(source, windows, fragment=fragment)):
            raise ValueError("Saved substrate overlays contradict substrate window evidence")

    expected_count = sum(
        len(s.get("substrate_models", ())) * sum(1 + len(v["fragments"]) for v in inputs.values())
        for s in scenarios.values()
    )
    if len(keys) != expected_count:
        raise ValueError("Saved assessment is missing requested substrate results")


def load_cleavage_batch(path):
    """Read a saved assessment without inference, validating result coordinates."""
    value = json.loads(Path(path).read_text(encoding="utf-8"))
    if value.get("schema_version") not in (1, 2, 3, 4, 5):
        raise ValueError("Unsupported cleavage batch schema version")
    inputs = {v["id"]: normalize_cleavage_input(v) for v in value["inputs"]}
    scenarios = {s["id"]: s for s in _normalize_scenarios(value["scenarios"])}
    models = value.get("models", {}) if value["schema_version"] in (4, 5) else None
    if models is not None:
        selected = {name for scenario in scenarios.values() for name in scenario["models"]}
        if set(models) != selected:
            raise ValueError("Batch model catalog does not match requested models")
        for name, metadata in models.items():
            if CleavageModel.from_dict(metadata).name != name:
                raise ValueError("Batch model metadata contradicts its name")
    for panel in value.get("reference_panels", ()):
        PeptidaseSubstrateReference(panel["model"], panel["cases"])
    if len(inputs) != len(value["inputs"]):
        raise ValueError("Duplicate input IDs")
    keys = set()
    for row in value["assessments"]:
        source = inputs[row["input_id"]]
        scenario = scenarios[row["scenario_id"]]
        if row["model"] not in scenario["models"]:
            raise ValueError("Assessment model was not requested")
        if models is None and CleavageModel.from_dict(row["requested_model"]).name != row["model"]:
            raise ValueError("Requested model metadata contradicts its name")
        fragment = row["fragment"]
        if fragment is not None and fragment not in source["fragments"]:
            raise ValueError("Unknown conditional fragment")
        key = (source["id"], scenario["id"], row["model"], fragment["id"] if fragment else None)
        if key in keys:
            raise ValueError("Duplicate assessment")
        keys.add(key)
        if row["status"] == "failed":
            if not row["error"] or row["result"] is not None or row["overlays"]:
                raise ValueError("Failed assessment must retain an error without results")
            continue
        result_value = dict(row["result"])
        if models is not None:
            if "model" in result_value:
                raise ValueError("Batch result must reference the shared model catalog")
            result_value["model"] = models[row["model"]]
        result = CleavageResult.from_dict(result_value)
        expected = _peptide(source)
        if fragment:
            expected = expected.fragment(fragment["start"], fragment["end"],
                                         n_term=fragment["n_term"], c_term=fragment["c_term"])
        if result.peptide != expected or result.model.name != row["model"]:
            raise ValueError("Saved result contradicts input/model identity")
        status = "unsupported" if result.unsupported_reason else "assessed"
        if row["status"] != status or row["error"] is not None:
            raise ValueError("Saved assessment status contradicts evidence")
        if row["overlays"] != _json_copy(cleavage_overlays(
                source, result, fragment=fragment, legacy=value["schema_version"] == 1)):
            raise ValueError("Saved overlays contradict cleavage evidence")
    expected_count = sum(len(s["models"]) * sum(1 + len(v["fragments"]) for v in inputs.values())
                         for s in scenarios.values())
    if len(keys) != expected_count:
        raise ValueError("Saved assessment is missing requested results")
    if value["schema_version"] == 5 or "substrate_assessments" in value:
        _validate_substrate_assessments(value, inputs, scenarios)
    return value


def write_cleavage_batch(report, path, *, html_path=None):
    """Save full precision JSON and optionally a self-contained evidence report."""
    if html_path is not None and Path(path).resolve() == Path(html_path).resolve():
        raise ValueError("JSON and HTML output paths must be distinct")
    Path(path).write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    if html_path is None:
        return

    def escape(value):
        return html.escape(str(value))

    parts = ["<!doctype html><html lang='en'><meta charset='utf-8'>",
             "<title>Cleavage assessment</title><style>body{font:16px system-ui;max-width:1100px;"
             "margin:40px auto;padding:0 20px;color:#192a36}table{border-collapse:collapse;width:100%}"
             "th,td{border:1px solid #cbd5db;padding:8px;text-align:left}pre{white-space:pre-wrap;"
             "overflow-wrap:anywhere}summary{cursor:pointer}h2{margin-top:2em}</style>",
             "<h1>Cleavage evidence by sequence and scenario</h1>",
             "<p>Native scores, recognition rules and source observations are separate evidence. "
             "Unassessed bonds are not evidence of resistance. No combined survival or presentation "
             "probability is calculated. Intervals are zero-based, half-open.</p>"]
    for scenario in report["scenarios"]:
        parts.append("<h2>%s (%s)</h2><ul>%s</ul>" % (
            escape(scenario["id"]), escape(scenario["context"]),
            "".join("<li>%s</li>" % escape(gap) for gap in report["coverage_gaps"][scenario["id"]])))
        for row in report["assessments"]:
            if row["scenario_id"] != scenario["id"]:
                continue
            parts.append("<h3>%s · %s · %s</h3>" % (
                escape(row["input_id"]), escape(row["model"]), escape(row["status"])))
            if row["fragment"]:
                parts.append("<p><strong>Conditional fragment:</strong> %s</p>" % escape(row["fragment"]))
            if row["error"]:
                parts.append("<p>%s</p>" % escape(row["error"]))
            for overlay in row["overlays"]:
                parts.append("<h4>Epitope %s [%d, %d)</h4><table><tr><th>Region</th>"
                             "<th>Bond</th><th>Evidence</th><th>Native score</th></tr>" % (
                                 escape(overlay["epitope"]["id"]), overlay["epitope"]["start"],
                                 overlay["epitope"]["end"]))
                for region, sites in (("N boundary", [overlay["n_boundary"]]),
                                      ("Internal", overlay["internal"]),
                                      ("C boundary", [overlay["c_boundary"]])):
                    for site in sites:
                        parts.append("<tr><td>%s</td><td>%d</td><td>%s</td><td>%s</td></tr>" % (
                            region, site["bond"],
                            escape(("matched motif (1)" if site["match"] else "not matched motif (0)")
                                   if "match" in site else site["status"]),
                            escape(site.get("score") if site.get("score") is not None else "—")))
                parts.append("</table>")
            parts.append("<details><summary>Assessment details</summary><pre>%s</pre>"
                         "</details>" % escape(json.dumps(row, indent=2)))

        sub_rows = [
            r for r in report.get("substrate_assessments", ())
            if r["scenario_id"] == scenario["id"]
        ]
        if sub_rows:
            parts.append(
                "<h3>Whole-substrate MMP evidence (separate from per-bond tracks)</h3>"
                "<p>Whole-substrate cleavage Z-scores across 18 isolated MMPs. "
                "Window scores do not identify a scissile bond, pro-MMP activation, "
                "TIMP inhibition, or intact-peptide survival probability.</p>"
            )
            for row in sub_rows:
                parts.append("<h4>%s · %s · %s</h4>" % (
                    escape(row["input_id"]), escape(row["model"]), escape(row["status"])))
                if row["fragment"]:
                    parts.append("<p><strong>Conditional fragment:</strong> %s</p>" % escape(row["fragment"]))
                if row["unsupported_reason"]:
                    parts.append("<p><strong>Unsupported:</strong> %s</p>" % escape(row["unsupported_reason"]))
                if row["error"]:
                    parts.append("<p>%s</p>" % escape(row["error"]))
                for overlay in row["overlays"]:
                    parts.append(
                        "<h5>Epitope %s [%d, %d) — overlapping substrate windows (%d)</h5>" % (
                            escape(overlay["epitope"]["id"]),
                            overlay["epitope"]["start"],
                            overlay["epitope"]["end"],
                            len(overlay["overlapping_windows"]),
                        )
                    )
                    if overlay["unassessed_reason"]:
                        parts.append("<p>%s</p>" % escape(overlay["unassessed_reason"]))
                    elif overlay["peak_windows_by_enzyme"]:
                        parts.append(
                            "<table><tr><th>Enzyme</th><th>Peak Z-score</th>"
                            "<th>Peak window(s) [start, end)</th><th>Ensemble SD</th></tr>"
                        )
                        for enzyme, peak in overlay["peak_windows_by_enzyme"].items():
                            win_labels = ", ".join(
                                "%s [%d, %d)" % (w["sequence"], w["window_start"], w["window_end"])
                                for w in peak["tied_windows"]
                            )
                            sd_labels = ", ".join(
                                "%.4f" % w["ensemble_sd"] for w in peak["tied_windows"]
                            )
                            parts.append("<tr><td>%s</td><td>%.4f</td><td>%s</td><td>%s</td></tr>" % (
                                escape(enzyme), peak["max_z_score"],
                                escape(win_labels), escape(sd_labels),
                            ))
                        parts.append("</table>")
                parts.append("<details><summary>Substrate assessment details</summary><pre>%s</pre>"
                             "</details>" % escape(json.dumps(row, indent=2)))

    parts.append("<h2>Original inputs and imported evidence</h2><pre>%s</pre>" %
                 escape(json.dumps(report["inputs"], indent=2)))
    additional = {key: value for key, value in report.items()
                  if key not in ("inputs", "scenarios", "assessments", "substrate_assessments", "coverage_gaps")}
    parts.append("<details><summary>Additional assay and validation evidence</summary><pre>%s</pre>"
                 "</details></html>" % escape(json.dumps(additional, indent=2)))
    Path(html_path).write_text("\n".join(parts), encoding="utf-8")
