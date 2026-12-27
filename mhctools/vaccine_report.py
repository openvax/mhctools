"""Structured, route-aware vaccine peptide reports.

This module separates observed/model-native evidence from the biological
route policy used to display it. It never combines unlike model scores into a
single degradation, preservation, presentation, or placement probability.
"""

from dataclasses import asdict, dataclass
from datetime import datetime
import csv
import hashlib
import json
import math
from pathlib import Path
from typing import TYPE_CHECKING

from .peptide_input import CANONICAL_AMINO_ACIDS

if TYPE_CHECKING:
    from .cleavage import CleavageResult


DELIVERY_MODALITIES = ("synthetic_long_peptide", "rna_encoded")
RNA_ROUTINGS = ("cytosolic", "secreted", "lysosomal_targeted")
TRACK_CONTEXTS = (
    "cytosolic_proteasome",
    "er_trimming",
    "endolysosomal",
    "extracellular_interstitial",
    "lymphatic_transit",
    "draining_lymph_node_extracellular",
    "tumor_stroma",
    "circulation",
)


@dataclass(frozen=True)
class EpitopeWindow:
    """One-based inclusive intended target window."""

    label: str
    start: int
    end: int

    @classmethod
    def from_dict(cls, value):
        return cls(str(value["label"]), int(value["start"]), int(value["end"]))


@dataclass(frozen=True)
class MHCWindow:
    """One candidate ligand window with one predictor's native rank."""

    mhc_class: str
    allele: str
    start: int
    end: int
    percentile_rank: float
    predictor: str

    @classmethod
    def from_dict(cls, value):
        return cls(
            str(value["mhc_class"]),
            str(value["allele"]),
            int(value["start"]),
            int(value["end"]),
            float(value["percentile_rank"]),
            str(value["predictor"]),
        )


@dataclass(frozen=True)
class CleavageTrack:
    """One model-native per-bond track; ``None`` means unassessed."""

    name: str
    context: str
    evidence_type: str
    scores: tuple
    threshold: float | None = None
    units: str = "native model output"
    provenance: str = ""
    evidence: "CleavageResult | None" = None
    start: int = 0
    conditional_on: str | None = None

    def to_dict(self):
        """Serialize canonical evidence without repeating derived motif scores."""
        value = asdict(self)
        if self.evidence is not None:
            value["evidence"] = self.evidence.to_dict()
            if self.evidence_type == "motif_rule":
                value.pop("scores")
        return value

    @classmethod
    def from_result(cls, result, context, sequence, *, start=0, name=None,
                    conditional_on=None, threshold=None):
        """Overlay canonical evidence without encoding motif decisions as scores.

        ``start`` locates the assessed peptide in the displayed sequence.
        A fragment assessment requires its explicit production assumption.
        The complete original result, including chemistry and provenance, is
        retained in the report manifest.
        """
        from .cleavage import CleavageResult
        if not isinstance(result, CleavageResult):
            raise TypeError("Expected CleavageResult")
        if (type(start) is not int or start < 0 or
                sequence[start:start + len(result.peptide.sequence)] != result.peptide.sequence):
            raise ValueError("Cleavage result does not match the displayed sequence interval")
        is_fragment = start != 0 or len(result.peptide.sequence) != len(sequence)
        if is_fragment and not conditional_on:
            raise ValueError("Fragment tracks require a production assumption")
        if result.model.evidence != "quantitative_model" and threshold is not None:
            raise ValueError("Categorical evidence cannot have a numerical threshold")
        scores = [None] * max(0, len(sequence) - 1)
        for site in result.sites:
            scores[start + site.bond - 1] = site.score
        return cls(name or result.model.name, context, result.model.evidence,
                   tuple(scores), threshold, result.model.score_units or "categorical evidence",
                   result.model.version, result, start, conditional_on)

    @property
    def categorical_sites(self):
        if self.evidence is None:
            return {}
        return {self.start + site.bond: site.status for site in self.evidence.sites
                if site.status != "scored"}

    @classmethod
    def from_dict(cls, value, sequence=None):
        if value.get("evidence") is not None:
            from .cleavage import CleavageResult
            # asdict() omits the redundant derived source_bond, accepted by
            # CleavageResult.from_dict alongside its public to_dict format.
            result = CleavageResult.from_dict(value["evidence"])
            track = cls.from_result(
                result, value["context"], sequence,
                start=value.get("start", 0), name=value.get("name"),
                conditional_on=value.get("conditional_on"), threshold=value.get("threshold"))
            if "scores" in value and tuple(value["scores"]) != track.scores:
                raise ValueError("Track scores contradict canonical evidence")
            for field in ("evidence_type", "units", "provenance"):
                if field in value and value[field] != getattr(track, field):
                    raise ValueError("Track %s contradicts canonical evidence" % field)
            return track
        scores = tuple(
            None if item is None else float(item) for item in value["scores"]
        )
        threshold = value.get("threshold")
        return cls(
            name=str(value["name"]),
            context=str(value["context"]),
            evidence_type=str(value["evidence_type"]),
            scores=scores,
            threshold=None if threshold is None else float(threshold),
            units=str(value.get("units", "native model output")),
            provenance=str(value.get("provenance", "")),
            start=int(value.get("start", 0)),
            conditional_on=value.get("conditional_on"),
        )


@dataclass(frozen=True)
class VaccineConstruct:
    """A delivered peptide or translated antigen construct."""

    identifier: str
    sequence: str
    delivery: str
    routing: str | None = None
    exposures: tuple = ()
    intended_epitopes: tuple = ()
    mhc_windows: tuple = ()
    cleavage_tracks: tuple = ()

    @classmethod
    def from_dict(cls, value):
        delivery = str(value["delivery"])
        routing = value.get("routing")
        if delivery == "rna_encoded" and routing is None:
            routing = "cytosolic"
        construct = cls(
            identifier=str(value["id"]),
            sequence=str(value["sequence"]),
            delivery=delivery,
            routing=None if routing is None else str(routing),
            exposures=tuple(str(item) for item in value.get("exposures", ())),
            intended_epitopes=tuple(
                EpitopeWindow.from_dict(item)
                for item in value.get("intended_epitopes", ())
            ),
            mhc_windows=tuple(
                MHCWindow.from_dict(item) for item in value.get("mhc_windows", ())
            ),
            cleavage_tracks=tuple(
                CleavageTrack.from_dict(item, str(value["sequence"]))
                for item in value.get("cleavage_tracks", ())
            ),
        )
        construct.validate()
        return construct

    def validate(self):
        if not self.identifier:
            raise ValueError("Construct id must not be empty")
        if (not self.sequence or self.sequence != self.sequence.upper() or
                not set(self.sequence) <= CANONICAL_AMINO_ACIDS):
            raise ValueError(
                "%s must have a nonempty canonical uppercase peptide sequence"
                % self.identifier)
        if self.delivery not in DELIVERY_MODALITIES:
            raise ValueError(
                "Unknown delivery %r; choices: %s"
                % (self.delivery, ", ".join(DELIVERY_MODALITIES)))
        if self.delivery == "rna_encoded":
            if self.routing not in RNA_ROUTINGS:
                raise ValueError(
                    "RNA construct routing must be one of %s"
                    % ", ".join(RNA_ROUTINGS))
        elif self.routing is not None:
            raise ValueError("routing is only valid for rna_encoded constructs")
        length = len(self.sequence)
        for window in self.intended_epitopes:
            if not 1 <= window.start <= window.end <= length:
                raise ValueError("Invalid intended epitope interval in %s" % self.identifier)
        for window in self.mhc_windows:
            if window.mhc_class not in ("I", "II"):
                raise ValueError("MHC class must be I or II")
            if not 1 <= window.start <= window.end <= length:
                raise ValueError("Invalid MHC interval in %s" % self.identifier)
            if not math.isfinite(window.percentile_rank) or window.percentile_rank < 0:
                raise ValueError("MHC percentile rank must be finite and nonnegative")
        names = [track.name for track in self.cleavage_tracks]
        if len(names) != len(set(names)):
            raise ValueError("Cleavage track names must be unique within a construct")
        for track in self.cleavage_tracks:
            if track.evidence is not None:
                expected = CleavageTrack.from_result(
                    track.evidence, track.context, self.sequence, start=track.start,
                    name=track.name, conditional_on=track.conditional_on, threshold=track.threshold)
                if track != expected:
                    raise ValueError("Track fields contradict canonical cleavage evidence")
            if track.context not in TRACK_CONTEXTS:
                raise ValueError("Unknown cleavage context %r" % track.context)
            if len(track.scores) != max(0, length - 1):
                raise ValueError(
                    "%s track %s needs exactly %d internal-bond values"
                    % (self.identifier, track.name, max(0, length - 1)))
            if track.threshold is not None and not math.isfinite(track.threshold):
                raise ValueError("Track thresholds must be finite")
            if any(value is not None and not math.isfinite(value)
                   for value in track.scores):
                raise ValueError("Track scores must be finite numbers or null")


@dataclass(frozen=True)
class VaccineReportInput:
    """Validated schema for the report CLI and Python API."""

    constructs: tuple
    schema_version: int = 1

    @classmethod
    def from_dict(cls, value):
        if not isinstance(value, dict):
            raise ValueError(
                f"vaccine report input must be a JSON object, got {type(value).__name__}")
        if value.get("schema_version") != 1:
            raise ValueError("vaccine report schema_version must be 1")
        constructs = tuple(
            VaccineConstruct.from_dict(item) for item in value.get("constructs", ())
        )
        if not constructs:
            raise ValueError("At least one vaccine construct is required")
        identifiers = [item.identifier for item in constructs]
        if len(identifiers) != len(set(identifiers)):
            raise ValueError("Vaccine construct ids must be unique")
        return cls(constructs=constructs)

    @classmethod
    def from_json(cls, path):
        path = Path(path)
        value = json.loads(path.read_text(encoding="utf-8"))
        if not isinstance(value, dict):
            raise ValueError(
                f"vaccine report input must be a JSON object, got {type(value).__name__}")
        for construct in value.get("constructs", ()):
            if not isinstance(construct, dict):
                raise ValueError(
                    f"vaccine construct entry must be a JSON object, got {type(construct).__name__}")
            for index, track in enumerate(construct.get("cleavage_tracks", ())):
                if not isinstance(track, dict):
                    raise ValueError(
                        f"cleavage track entry must be a JSON object, got {type(track).__name__}")
                if "cleavage_json" not in track:
                    continue
                extra = set(track) - {"cleavage_json", "context", "model", "name", "threshold"}
                if extra:
                    raise ValueError(
                        "Cleavage JSON reference has unsupported fields: %s"
                        % ", ".join(sorted(extra)))
                source = path.parent / track["cleavage_json"]
                output = json.loads(source.read_text(encoding="utf-8"))
                if output.get("schema_version") not in (2, 3, 4):
                    raise ValueError("Cleavage output must use schema_version 2, 3 or 4")
                matches = [
                    result for result in output["results"]
                    if result["peptide"]["sequence"] == construct["sequence"]
                    and ("model" not in track or result["model"] == track["model"])
                ]
                if len(matches) != 1:
                    raise ValueError(
                        "Cleavage output %s needs exactly one result matching construct %s%s"
                        % (source, construct["id"],
                           " and model %s" % track["model"] if "model" in track else "")
                    )
                selected = dict(matches[0])
                model = selected.pop("model")
                if output["models"][model]["name"] != model:
                    raise ValueError("Cleavage model metadata contradicts result name")
                from .cleavage import CleavageResult
                result = CleavageResult.from_dict({
                    **selected, "model": output["models"][model],
                })
                construct["cleavage_tracks"][index] = CleavageTrack.from_result(
                    result, track["context"], construct["sequence"],
                    name=track.get("name"), threshold=track.get("threshold"),
                ).to_dict()
        return cls.from_dict(value)

    def to_dict(self):
        return {
            "schema_version": self.schema_version,
            "constructs": [
                {
                    "id": construct.identifier,
                    "sequence": construct.sequence,
                    "delivery": construct.delivery,
                    "routing": construct.routing,
                    "exposures": list(construct.exposures),
                    "intended_epitopes": [asdict(item) for item in construct.intended_epitopes],
                    "mhc_windows": [asdict(item) for item in construct.mhc_windows],
                    "cleavage_tracks": [item.to_dict() for item in construct.cleavage_tracks],
                }
                for construct in self.constructs
            ],
        }


@dataclass(frozen=True)
class RoutePolicy:
    """Declared display relevance and rationale for a processing route context.

    Attributes
    ----------
    context : str
        Biological processing compartment or route identifier.
    relevance : str
        Relevance tier (e.g. ``"primary"``, ``"conditional"``, or ``"not_applicable"``).
    rationale : str
        Human-readable explanation for the assigned relevance tier.
    """

    context: str
    relevance: str
    rationale: str


def processing_route_policy(construct):
    """Return declared display relevance for every supported route context."""
    lymphatic_transit = "lymphatic_transit" in construct.exposures
    draining_node = "draining_lymph_node_extracellular" in construct.exposures
    if construct.delivery == "synthetic_long_peptide":
        circulation = "circulation" in construct.exposures
        tumor_stroma = "tumor_stroma" in construct.exposures
        values = {
            "extracellular_interstitial": (
                "primary",
                "Injected free peptide is exposed before and during uptake.",
            ),
            "lymphatic_transit": (
                "conditional" if lymphatic_transit else "not_applicable",
                "Requires declared lymphatic-fluid exposure; local injection alone does not "
                "establish intact lymphatic transit or nodal APC arrival.",
            ),
            "draining_lymph_node_extracellular": (
                "conditional" if draining_node else "not_applicable",
                "Requires declared draining-lymph-node extracellular exposure; neither "
                "interstitial nor blood exposure establishes node delivery or APC uptake.",
            ),
            "endolysosomal": (
                "primary",
                "Internalized SLP can be processed for class-II presentation.",
            ),
            "cytosolic_proteasome": (
                "conditional",
                "DC cytosolic export can support proteasome/TAP-dependent cross-presentation.",
            ),
            "er_trimming": (
                "conditional",
                "Relevant only after cross-presentation has produced an ER-accessible precursor.",
            ),
            "tumor_stroma": (
                "conditional" if tumor_stroma else "not_applicable",
                "Requires declared tumor/stromal exposure.",
            ),
            "circulation": (
                "conditional" if circulation else "not_applicable",
                "Requires declared blood/plasma exposure; injection alone does not establish it.",
            ),
        }
    elif construct.routing == "cytosolic":
        values = {
            "cytosolic_proteasome": (
                "primary", "Translated cytosolic antigen enters endogenous class-I processing."
            ),
            "er_trimming": (
                "primary", "ER trimming can act on transported class-I precursors."
            ),
            "endolysosomal": (
                "conditional", "Autophagy can route endogenous antigen toward class-II loading."
            ),
            "extracellular_interstitial": (
                "not_applicable", "No free extracellular peptide is declared."
            ),
            "lymphatic_transit": (
                "not_applicable", "No free extracellular peptide is declared."
            ),
            "draining_lymph_node_extracellular": (
                "not_applicable", "No free extracellular peptide is declared."
            ),
            "tumor_stroma": (
                "not_applicable", "No free extracellular peptide is declared."
            ),
            "circulation": (
                "not_applicable", "No free circulating peptide is declared."
            ),
        }
    elif construct.routing == "secreted":
        values = {
            "cytosolic_proteasome": (
                "conditional", "Translation-associated or mislocalized products can enter class-I processing."
            ),
            "er_trimming": (
                "conditional", "Relevant only to ER-accessible class-I precursors."
            ),
            "endolysosomal": (
                "conditional", "Secreted antigen may be recaptured into endolysosomal processing."
            ),
            "extracellular_interstitial": (
                "primary", "The construct explicitly declares secretion."
            ),
            "lymphatic_transit": (
                "conditional" if lymphatic_transit else "not_applicable",
                "Requires declared lymphatic-fluid exposure; secretion does not by itself "
                "establish lymphatic transit.",
            ),
            "draining_lymph_node_extracellular": (
                "conditional" if draining_node else "not_applicable",
                "Requires declared draining-lymph-node extracellular exposure; secretion does not "
                "by itself establish draining-node arrival or APC uptake.",
            ),
            "tumor_stroma": (
                "conditional", "Depends on expression site and stromal exposure."
            ),
            "circulation": (
                "conditional", "Secretion does not by itself establish systemic exposure."
            ),
        }
    else:
        values = {
            "cytosolic_proteasome": (
                "conditional", "Translation still occurs before lysosomal targeting."
            ),
            "er_trimming": (
                "conditional", "Relevant only to class-I precursors escaping the targeted route."
            ),
            "endolysosomal": (
                "primary", "The encoded antigen is explicitly targeted to lysosomal processing."
            ),
            "extracellular_interstitial": (
                "not_applicable", "Lysosomal targeting does not declare peptide secretion."
            ),
            "lymphatic_transit": (
                "not_applicable", "No free extracellular peptide is declared."
            ),
            "draining_lymph_node_extracellular": (
                "not_applicable", "No free extracellular peptide is declared."
            ),
            "tumor_stroma": (
                "not_applicable", "No free extracellular peptide is declared."
            ),
            "circulation": (
                "not_applicable", "No free circulating peptide is declared."
            ),
        }
    return tuple(RoutePolicy(context, *values[context]) for context in TRACK_CONTEXTS)


def _overlaps_intended(window, construct):
    return any(
        window.start <= epitope.end and epitope.start <= window.end
        for epitope in construct.intended_epitopes
    )


def select_mhc_windows(construct, mhc_class, maximum=10):
    """Pick at most ``maximum`` windows with rank, target, and allele diversity."""
    if maximum < 1:
        raise ValueError("maximum must be positive")
    ordered = sorted(
        (item for item in construct.mhc_windows if item.mhc_class == mhc_class),
        key=lambda item: (item.percentile_rank, item.allele, item.start, item.end),
    )
    selected = []
    seen = set()

    def add(item):
        span = (item.start, item.end)
        if span in seen or len(selected) >= maximum:
            return False
        selected.append(item)
        seen.add(span)
        return True

    intended = [item for item in ordered if _overlaps_intended(item, construct)]
    if intended:
        add(intended[0])
    for allele in dict.fromkeys(item.allele for item in ordered):
        for item in ordered:
            if item.allele == allele and add(item):
                break
    for item in ordered:
        add(item)
    return tuple(selected)


def placement_assessments(construct):
    """Report boundary and internal evidence separately for each target/track."""
    policy = {item.context: item for item in processing_route_policy(construct)}
    rows = []
    for epitope in construct.intended_epitopes:
        for track in construct.cleavage_tracks:
            internal_bonds = range(epitope.start, epitope.end)
            boundary_bonds = tuple(
                bond for bond in (epitope.start - 1, epitope.end)
                if 1 <= bond < len(construct.sequence)
            )

            internal = [
                (bond, track.scores[bond - 1])
                for bond in internal_bonds
                if track.scores[bond - 1] is not None
            ]
            boundary = [
                (bond, track.scores[bond - 1])
                for bond in boundary_bonds
                if track.scores[bond - 1] is not None
            ]
            internal_supported = (
                [] if track.threshold is None
                else [bond for bond, score in internal if score >= track.threshold]
            )
            boundary_supported = (
                [] if track.threshold is None
                else [bond for bond, score in boundary if score >= track.threshold]
            )
            categories = track.categorical_sites
            rows.append({
                "construct_id": construct.identifier,
                "delivery": construct.delivery,
                "routing": construct.routing,
                "epitope": epitope.label,
                "epitope_start": epitope.start,
                "epitope_end": epitope.end,
                "track": track.name,
                "context": track.context,
                "route_relevance": policy[track.context].relevance,
                "threshold": track.threshold,
                "internal_assessed_bonds": sorted({b for b, _ in internal} |
                                                  (set(internal_bonds) & set(categories))),
                "internal_supported_bonds": sorted(internal_supported + [
                    b for b in internal_bonds if categories.get(b) in ("matched", "reported")]),
                "boundary_assessed_bonds": sorted({b for b, _ in boundary} |
                                                  (set(boundary_bonds) & set(categories))),
                "boundary_supported_bonds": sorted(boundary_supported + [
                    b for b in boundary_bonds if categories.get(b) in ("matched", "reported")]),
                "score_units": track.units,
                "evidence_type": track.evidence_type,
                "conditional_on": track.conditional_on,
            })
    return rows


def compact_target_summary(construct):
    """Summarize each exact target without turning site flags into survival.

    Expression yield, uptake and MHC loading remain unassessed in this schema.
    Candidate cuts preserve their model, compartment, coverage and production
    assumptions. A boundary flag concerns possible release; an internal flag
    concerns disruption of the exact target. Neither supplies a kinetic rate.
    """
    construct.validate()
    policies = {p.context: p for p in processing_route_policy(construct)}
    placements = placement_assessments(construct)
    def evidence(rows, target_bonds, contexts):
        return [{
            "model": r["track"], "context": r["context"],
            "relevance": r["route_relevance"],
            "internal_cut_flags": r["internal_supported_bonds"],
            "boundary_cut_flags": r["boundary_supported_bonds"],
            "internal_assessed_bonds": r["internal_assessed_bonds"],
            "internal_unassessed_bonds": sorted(
                target_bonds - set(r["internal_assessed_bonds"])),
            "conditional_on": r["conditional_on"],
            "evidence_type": r["evidence_type"],
            "threshold": r["threshold"], "score_units": r["score_units"],
        } for r in rows if r["context"] in contexts
            and r["route_relevance"] != "not_applicable"]

    summaries = []
    for target in construct.intended_epitopes:
        rows = [r for r in placements if (r["epitope"], r["epitope_start"], r["epitope_end"])
                == (target.label, target.start, target.end)]
        target_bonds = set(range(target.start, target.end))
        processing = evidence(rows, target_bonds, ("cytosolic_proteasome", "er_trimming", "endolysosomal"))
        lymphatic = policies["lymphatic_transit"]
        draining_node = policies["draining_lymph_node_extracellular"]
        circulation = policies["circulation"]
        summaries.append({
            "construct_id": construct.identifier, "target": target.label,
            "target_sequence": construct.sequence[target.start - 1:target.end],
            "target_start": target.start, "target_end": target.end,
            "coordinate_system": "one-based inclusive residues; bond n follows residue n",
            "delivery": construct.delivery, "routing": construct.routing,
            "mrna_expression": {
                "status": "unassessed" if construct.delivery == "rna_encoded" else "not_applicable",
                "reason": "RNA delivery and translation yield are not supplied"
                if construct.delivery == "rna_encoded" else "This construct is delivered as peptide",
            },
            "antigen_processing": {
                "status": "candidate_internal_cuts" if any(r["internal_cut_flags"] for r in processing)
                else "site_evidence_only" if any(r["internal_assessed_bonds"] for r in processing)
                else "unassessed",
                "evidence": processing, "uptake": "unassessed", "mhc_loading": "unassessed",
                "question": "Can a loadable target be generated before destructive trimming?",
            },
            "lymphatic_transit": {
                "relevance": lymphatic.relevance,
                "exposure_reason": lymphatic.rationale,
                "status": "unassessed" if lymphatic.relevance != "not_applicable" else "not_applicable",
                "delivery_fraction": None,
                "target_survival": None,
                "evidence": evidence(rows, target_bonds, ("lymphatic_transit",)),
                "reason": (
                    "Lymphatic-fluid kinetics and intact-core transit fractions are not supplied; "
                    "protease-site flags do not measure lymphatic delivery or survival"
                    if lymphatic.relevance != "not_applicable"
                    else "No extracellular lymphatic-transit exposure is declared"
                ),
            },
            "draining_lymph_node_extracellular": {
                "relevance": draining_node.relevance,
                "exposure_reason": draining_node.rationale,
                "status": "unassessed" if draining_node.relevance != "not_applicable" else "not_applicable",
                "delivery_fraction": None,
                "apc_arrival": "unassessed" if draining_node.relevance != "not_applicable" else "not_applicable",
                "target_survival": None,
                "evidence": evidence(rows, target_bonds, ("draining_lymph_node_extracellular",)),
                "reason": (
                    "Draining-node intact-core delivery, extracellular survival, and nodal APC uptake "
                    "are not supplied; whole-node exposure and protease-site flags do not establish APC presentation"
                    if draining_node.relevance != "not_applicable"
                    else "No draining-lymph-node extracellular exposure is declared"
                ),
            },
            "serum": {
                "relevance": circulation.relevance, "exposure_reason": circulation.rationale,
                "status": "unassessed" if circulation.relevance != "not_applicable" else "not_applicable",
                "target_survival": None, "parent_half_life": None,
                "evidence": evidence(rows, target_bonds, ("circulation",)),
                "reason": "Fragment-specific serum kinetics are not supplied"
                if circulation.relevance != "not_applicable" else "No circulating free peptide is declared",
            },
            "matching_mhc_windows": [asdict(w) for w in construct.mhc_windows
                                     if (w.start, w.end) == (target.start, target.end)],
            "interpretation": "Site flags and native MHC ranks do not establish delivery, target survival, or presentation probability",
        })
    return summaries


def _timestamped_output_dir(base_dir, generated_at):
    if generated_at.tzinfo is None or generated_at.utcoffset() is None:
        raise ValueError("generated_at must include a timezone")
    return Path(base_dir) / generated_at.strftime("%Y-%m-%dT%H%M%S-%f%z")


def _lane_assign(windows):
    """Pack selected windows into non-overlapping lanes without dropping any.

    ``windows`` arrives in selection order, and the returned rank is that
    order's one-based index, so a figure label matches ``display_rank`` in
    ``selected-mhc-windows.csv`` for the same window. Lanes are added as
    needed: a window that was selected is always drawn, because a figure that
    quietly omitted one would disagree with its own audit table.
    """
    lane_ends = []
    assigned = []
    ordered = sorted(
        enumerate(windows, start=1),
        key=lambda item: (item[1].start, item[1].end, item[1].percentile_rank),
    )
    for rank, window in ordered:
        lane = next(
            (index for index, end in enumerate(lane_ends) if window.start > end),
            None,
        )
        if lane is None:
            lane_ends.append(window.end)
            lane = len(lane_ends) - 1
        else:
            lane_ends[lane] = window.end
        assigned.append((rank, window, lane))
    return assigned


def _render_report_pdf(report, path, maximum_mhc_windows):
    try:
        import matplotlib.pyplot as plt
        from matplotlib.backends.backend_pdf import PdfPages
        from matplotlib.patches import FancyBboxPatch, Rectangle
    except ImportError as error:
        raise ImportError(
            "vaccine report PDFs require matplotlib, a core mhctools dependency; "
            "reinstall mhctools with dependencies"
        ) from error

    colors = {"I": "#1769aa", "II": "#6a3d9a"}
    context_colors = {
        "cytosolic_proteasome": "#009e73",
        "er_trimming": "#7b4ab5",
        "endolysosomal": "#5b3d91",
        "extracellular_interstitial": "#007b83",
        "lymphatic_transit": "#2b6cb0",
        "draining_lymph_node_extracellular": "#1f4e79",
        "tumor_stroma": "#b45f06",
        "circulation": "#8a5a00",
    }
    with PdfPages(path) as pages:
        for construct in report.constructs:
            policy = {item.context: item for item in processing_route_policy(construct)}
            displayed_tracks = [
                track for track in construct.cleavage_tracks
                if policy[track.context].relevance != "not_applicable"
            ]
            upper = [
                track for track in displayed_tracks
                if track.context in ("cytosolic_proteasome", "er_trimming")
            ]
            lower = [track for track in displayed_tracks if track not in upper]
            length = len(construct.sequence)
            # Lane count follows the selection, so the ligand band grows
            # instead of discarding windows the audit table still lists.
            lane_layout = {
                mhc_class: _lane_assign(select_mhc_windows(
                    construct, mhc_class, maximum=maximum_mhc_windows))
                for mhc_class in ("I", "II")
            }
            no_mhc_windows = not any(lane_layout.values())
            header_y = {
                mhc_class: (1.02 + 0.42 * (1 + max(
                    lane for _, _, lane in assigned)) if assigned else 0.78)
                for mhc_class, assigned in lane_layout.items()
            }
            if no_mhc_windows:
                header_y["II"] = 0.47
            upper_base = header_y["I"] + 0.78
            lower_base = -(header_y["II"] + 0.78)
            # Margin past the outermost track line, whose curve spans 0.48. A
            # side with no route-relevant track stops just past its heading
            # rather than reserving an empty band.
            ymax = (upper_base + (len(upper) - 1) * 0.72 + 0.75 if upper
                    else header_y["I"] + 0.55)
            ymin = (lower_base - (len(lower) - 1) * 0.72 - 0.75 if lower
                    else -(header_y["II"] + 0.55))
            # Page height follows the drawn extent at a fixed inches-per-unit
            # scale, so a sparse construct does not print a blank half page and
            # a dense one keeps the same band spacing.
            axes_fraction = 0.9
            figure_height = max(6.0, (ymax - ymin) * 1.15 / axes_fraction)
            fig = plt.figure(figsize=(16, figure_height))
            # A near-full-height axes keeps the band spacing that was chosen
            # in data units from being padded by default subplot margins.
            ax = fig.add_axes((0.12, 0.048, 0.86, axes_fraction))
            ax.set_xlim(0.1, length + 0.9)
            ax.set_ylim(ymin, ymax)
            ax.axis("off")

            ax.add_patch(Rectangle((0.53, -0.47), length - 0.06, 0.94,
                                   facecolor="#f3f5f7", edgecolor="none"))
            for epitope in construct.intended_epitopes:
                ax.add_patch(Rectangle(
                    (epitope.start - 0.46, -0.56),
                    epitope.end - epitope.start + 0.92,
                    1.12,
                    facecolor="#fff0b3", edgecolor="#c78c00", linewidth=1.7,
                ))
            for index, residue in enumerate(construct.sequence, start=1):
                ax.text(index, 0, residue, ha="center", va="center",
                        family="monospace", fontsize=21, fontweight="bold",
                        color="#18222d")
                if index in (1, length) or index % 5 == 0:
                    ax.text(index, -0.68, str(index), ha="center", va="top",
                            fontsize=8.5, color="#56616c")

            for mhc_class, sign in (("I", 1), ("II", -1)):
                assigned = lane_layout[mhc_class]
                for rank, window, lane in assigned:
                    y = sign * (1.02 + lane * 0.42)
                    patch = FancyBboxPatch(
                        (window.start - 0.43, y - 0.14),
                        window.end - window.start + 0.86,
                        0.28,
                        boxstyle="round,pad=0.02,rounding_size=0.08",
                        facecolor="white", edgecolor=colors[mhc_class], linewidth=1.2,
                    )
                    ax.add_patch(patch)
                    label = "%s%d %s %.2g%%" % (
                        mhc_class, rank, window.allele.replace("HLA-", ""),
                        window.percentile_rank,
                    )
                    ax.text((window.start + window.end) / 2, y, label,
                            ha="center", va="center", fontsize=7.5,
                            fontweight="bold", color=colors[mhc_class], clip_on=True)
                if no_mhc_windows and mhc_class == "II":
                    continue
                if no_mhc_windows:
                    heading = "No MHC windows supplied"
                elif not assigned:
                    heading = "MHC-%s: no windows supplied" % mhc_class
                else:
                    heading = (
                        "MHC-%s: %d drawn of %d eligible; bar number is the "
                        "selection rank in selected-mhc-windows.csv" % (
                            mhc_class, len(assigned),
                            sum(1 for item in construct.mhc_windows
                                if item.mhc_class == mhc_class))
                    )
                ax.text(0.35, sign * header_y[mhc_class], heading,
                        ha="left", va="center", fontsize=9,
                        fontweight="bold", color=colors[mhc_class])

            for direction, tracks, base in ((1, upper, upper_base), (-1, lower, lower_base)):
                for track_index, track in enumerate(tracks):
                    y = base + direction * track_index * 0.72
                    color = context_colors[track.context]
                    ax.plot([0.55, length + 0.45], [y, y], color="#c9d0d6", linewidth=0.7)
                    assessed = [
                        (bond + 0.5, score) for bond, score in enumerate(track.scores, start=1)
                        if score is not None
                    ]
                    if assessed:
                        values = [score for x, score in assessed]
                        low, high = min(values), max(values)
                        span = high - low or 1.0
                        xs = [x for x, score in assessed]
                        ys = [y + direction * 0.48 * ((score - low) / span)
                              for x, score in assessed]
                        # Keep unassessed bonds as gaps; joining only scored
                        # points would imply evidence across missing bonds.
                        curve_y = [
                            math.nan if score is None else
                            y + direction * 0.48 * ((score - low) / span)
                            for score in track.scores
                        ]
                        ax.plot([bond + 0.5 for bond in range(1, length)],
                                curve_y, color=color, linewidth=1.8)
                        ax.scatter(xs, ys, color=color, s=11)
                        if track.threshold is not None:
                            threshold_y = y + direction * 0.48 * (
                                (track.threshold - low) / span
                            )
                            ax.plot(
                                [0.55, length + 0.45],
                                [threshold_y, threshold_y],
                                color=color, linewidth=0.65, alpha=0.42,
                                linestyle="--",
                            )
                            hit_x = [
                                x for x, score in assessed if score >= track.threshold
                            ]
                            hit_y = [
                                y + direction * 0.48 * ((score - low) / span)
                                for x, score in assessed if score >= track.threshold
                            ]
                            ax.scatter(hit_x, hit_y, color=color, s=30,
                                       edgecolor="white", linewidth=0.5)
                    for bond, status in track.categorical_sites.items():
                        ax.scatter([bond + 0.5], [y], marker={
                            "matched": "o", "not_matched": "x", "reported": "s"}[status],
                            color=color, s=32)
                    notes = []
                    if track.evidence:
                        detail = (track.evidence.unsupported_reason or
                                  track.evidence.substrate_observation or "")
                        if detail:
                            notes.append(detail)
                    if track.conditional_on:
                        notes.append("Conditional: " + track.conditional_on)
                    evidence_note = "; ".join(notes)
                    if evidence_note:
                        ax.text(0.55, y + direction * 0.18, evidence_note,
                                fontsize=7, color=color, wrap=True)
                    ax.text(0.35, y, "%s [%s]" % (
                        track.name, policy[track.context].relevance),
                        ha="right", va="center", fontsize=9, color=color)

            route = construct.delivery
            if construct.routing:
                route += " / " + construct.routing
            route = route.replace("_", " ")
            fig.suptitle("%s | %s | %d aa" % (
                construct.identifier, route, length),
                fontsize=16, fontweight="bold", y=0.965)
            fig.text(
                0.5, 0.025,
                "Each enzyme/model has its own native-scale track. Filled points meet that "
                "track's declared threshold. Categorical: circle = motif match, x = non-match, "
                "square = reported. These are not comparable probabilities.",
                ha="center", va="bottom", fontsize=8.5, color="#4e5963",
            )
            pages.savefig(fig, bbox_inches="tight")
            plt.close(fig)


def generate_vaccine_report(
        report, output_base, generated_at=None, maximum_mhc_windows=10):
    """Generate a timestamped PDF and machine-readable audit artifacts."""
    if isinstance(report, dict):
        report = VaccineReportInput.from_dict(report)
    if not isinstance(report, VaccineReportInput):
        raise TypeError("report must be VaccineReportInput or a schema dictionary")
    if generated_at is None:
        generated_at = datetime.now().astimezone()
    output_dir = _timestamped_output_dir(output_base, generated_at)
    output_dir.mkdir(parents=True, exist_ok=False)

    normalized_path = output_dir / "normalized-input.json"
    normalized_path.write_text(
        json.dumps(report.to_dict(), indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    route_rows = []
    placement_rows = []
    summary_rows = []
    selected_rows = []
    for construct in report.constructs:
        for route in processing_route_policy(construct):
            route_rows.append({
                "construct_id": construct.identifier,
                "delivery": construct.delivery,
                "routing": construct.routing or "",
                **asdict(route),
            })
        placement_rows.extend(placement_assessments(construct))
        summary_rows.extend(compact_target_summary(construct))
        for mhc_class in ("I", "II"):
            selected = select_mhc_windows(
                construct, mhc_class, maximum=maximum_mhc_windows
            )
            for display_rank, window in enumerate(selected, start=1):
                selected_rows.append({
                    "construct_id": construct.identifier,
                    "display_rank": display_rank,
                    **asdict(window),
                })

    def write_rows(path, rows, columns):
        with path.open("w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(handle, fieldnames=columns, extrasaction="ignore")
            writer.writeheader()
            writer.writerows(rows)

    write_rows(
        output_dir / "processing-routes.csv", route_rows,
        ["construct_id", "delivery", "routing", "context", "relevance", "rationale"],
    )
    (output_dir / "placement-assessments.json").write_text(
        json.dumps(placement_rows, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    (output_dir / "target-summary.json").write_text(
        json.dumps(summary_rows, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    write_rows(
        output_dir / "selected-mhc-windows.csv", selected_rows,
        ["construct_id", "display_rank", "mhc_class", "allele", "start", "end",
         "percentile_rank", "predictor"],
    )
    pdf_path = output_dir / "vaccine-processing-report.pdf"
    _render_report_pdf(report, pdf_path, maximum_mhc_windows)
    (output_dir / "README.md").write_text(
        "# Vaccine processing report\n\n"
        "This route-aware report preserves model-native scores. It does not calculate "
        "an ensemble probability or claim that a predicted cut occurs in vivo. RNA and "
        "synthetic-long-peptide delivery use distinct declared processing policies.\n\n"
        "[Compact target summary](target-summary.json) separates expression, processing, "
        "lymphatic transit, draining-node extracellular exposure, and serum availability. "
        "Site flags retain their model and route; missing delivery fractions, APC uptake, "
        "MHC loading, and serum kinetics stay unassessed. "
        "[Placement assessments](placement-assessments.json) give bond-level flags; "
        "[normalized input](normalized-input.json) keeps complete model evidence "
        "and sources once.\n",
        encoding="utf-8",
    )
    checksums = {}
    for artifact in sorted(output_dir.iterdir()):
        if artifact.is_file() and artifact.name != "SHA256SUMS.json":
            checksums[artifact.name] = hashlib.sha256(artifact.read_bytes()).hexdigest()
    (output_dir / "SHA256SUMS.json").write_text(
        json.dumps(checksums, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    return output_dir
