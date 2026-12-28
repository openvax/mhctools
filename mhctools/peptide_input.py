# Copyright (c) 2026 Mount Sinai School of Medicine
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0

"""Exact peptide chemical form and descriptive prediction context."""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass, fields, replace
import hashlib
import json
import math
from numbers import Real

from .proforma import (
    CANONICAL_AMINO_ACIDS,
    C_TERM_VALUES,
    N_TERM_VALUES,
    canonicalize_modification_name,
    format_proforma,
    parse_hitlist_peptidoform,
    parse_proforma,
)
from .unsupported_residue import UnsupportedResidueError


def _optional_text(name, value):
    if value is not None and (not isinstance(value, str) or not value.strip()):
        raise ValueError(f"{name} must be a nonempty string or None")


def _identity_sha256(payload):
    encoded = json.dumps(
        payload, sort_keys=True, separators=(",", ":")).encode("utf-8")
    return hashlib.sha256(encoded).hexdigest()


@dataclass(frozen=True)
class PeptideContext:
    """Versioned administration, study, assay, and cellular context.

    Every field is descriptive. ``None`` means unknown; this class does not
    infer patient-specific properties, physiological defaults, or a preferred
    formulation, route, or modification.
    """

    administration_route: str | None = None
    formulation: str | None = None
    cargo: str | None = None
    administered_material: str | None = None
    released_material: str | None = None
    measured_analyte: str | None = None
    study_id: str | None = None
    assay_species: str | None = None
    matrix: str | None = None
    cell_type: str | None = None
    cell_subtype: str | None = None
    maturation_state: str | None = None
    readout: str | None = None
    timepoint: float | None = None
    time_unit: str | None = None
    conditions: tuple[tuple[str, str], ...] = ()
    schema_version: int = 1

    def __post_init__(self):
        if self.schema_version != 1:
            raise ValueError(
                f"Unsupported PeptideContext schema_version "
                f"{self.schema_version!r}")
        for name in (
                "administration_route", "formulation", "cargo",
                "administered_material", "released_material",
                "measured_analyte", "study_id", "assay_species", "matrix",
                "cell_type", "cell_subtype", "maturation_state", "readout",
                "time_unit"):
            _optional_text(name, getattr(self, name))
        if ((self.timepoint is None) != (self.time_unit is None)):
            raise ValueError("timepoint and time_unit must be provided together")
        if self.timepoint is not None:
            if (isinstance(self.timepoint, bool) or
                    not isinstance(self.timepoint, Real) or
                    not math.isfinite(float(self.timepoint))):
                raise ValueError("timepoint must be a finite number or None")
            normalized_timepoint = float(self.timepoint)
            if normalized_timepoint == 0.0:
                normalized_timepoint = 0.0
            object.__setattr__(self, "timepoint", normalized_timepoint)
        if isinstance(self.conditions, (str, bytes)):
            raise ValueError("conditions must be nonempty string key/value pairs")
        raw_conditions = (
            self.conditions.items()
            if isinstance(self.conditions, Mapping) else self.conditions)
        parsed_conditions: list[tuple[str, str]] = []
        for entry in raw_conditions:
            if isinstance(entry, (str, bytes)):
                raise ValueError("conditions must be nonempty string key/value pairs")
            pair = tuple(entry)
            if len(pair) != 2 or not all(isinstance(value, str) and value for value in pair):
                raise ValueError("conditions must be nonempty string key/value pairs")
            parsed_conditions.append((pair[0], pair[1]))
        conditions = tuple(sorted(parsed_conditions))
        if len(dict(conditions)) != len(conditions):
            raise ValueError("conditions keys must be unique")
        object.__setattr__(self, "conditions", conditions)

    def to_dict(self):
        """Return a JSON-friendly representation."""
        return {
            "administration_route": self.administration_route,
            "formulation": self.formulation,
            "cargo": self.cargo,
            "administered_material": self.administered_material,
            "released_material": self.released_material,
            "measured_analyte": self.measured_analyte,
            "study_id": self.study_id,
            "assay_species": self.assay_species,
            "matrix": self.matrix,
            "cell_type": self.cell_type,
            "cell_subtype": self.cell_subtype,
            "maturation_state": self.maturation_state,
            "readout": self.readout,
            "timepoint": self.timepoint,
            "time_unit": self.time_unit,
            "conditions": self.conditions,
            "schema_version": self.schema_version,
        }

    @classmethod
    def from_dict(cls, value):
        """Restore a context while ignoring unknown same-version fields."""
        if isinstance(value, cls):
            return value
        valid = {field.name for field in fields(cls)}
        return cls(**{key: item for key, item in value.items() if key in valid})


@dataclass(frozen=True)
class PeptideInput:
    """Exact peptide chemical form plus provenance and context.

    ``sequence`` carries the canonical 20-letter backbone residues. Localized
    residue modifications are recorded in ``modifications`` as sorted,
    deduplicated 1-based ``(position, canonical_mod_name)`` pairs, and
    unknown-position modifications are recorded in ``unlocalized_modifications``
    (HUPO-PSI ProForma 2.0 ``[Mod]?SEQ``). ``attachments`` contains
    ``(site, identity)`` pairs. Canonical-only adapters must abstain or reject
    modified forms rather than silently stripping modifications. Source
    occurrence provenance is kept separate from the chemical/context identity
    used for inference caching.
    """

    sequence: str
    n_term: str = "free"
    c_term: str = "free"
    attachments: tuple[tuple[str, str], ...] = ()
    occurrence_id: str | None = None
    source_sequence_name: str | None = None
    source_start: int = 0
    source_gene: str | None = None
    source_species: str | None = None
    context: PeptideContext | None = None
    schema_version: int = 1
    modifications: tuple[tuple[int, str], ...] = ()
    unlocalized_modifications: tuple[str, ...] = ()

    def __post_init__(self):
        if self.schema_version != 1:
            raise ValueError(
                f"Unsupported PeptideInput schema_version "
                f"{self.schema_version!r}")
        if not isinstance(self.sequence, str) or not self.sequence:
            raise ValueError(
                "Empty peptide: expected a canonical uppercase L-peptide")
        if (self.sequence != self.sequence.upper() and
                set(self.sequence.upper()) <= CANONICAL_AMINO_ACIDS):
            raise ValueError("PeptideInput sequence must be uppercase")
        invalid = set(self.sequence) - CANONICAL_AMINO_ACIDS
        if invalid:
            raise UnsupportedResidueError(
                "non-standard residues cannot describe an unmodified "
                f"sequence: {''.join(sorted(invalid))}",
                peptides=(self.sequence,),
                residues=invalid,
                field="sequence",
            )
        if self.n_term not in N_TERM_VALUES:
            raise ValueError(
                f"n_term must be one of {sorted(N_TERM_VALUES)}, got "
                f"{self.n_term!r}")
        if self.c_term not in C_TERM_VALUES:
            raise ValueError(
                f"c_term must be one of {sorted(C_TERM_VALUES)}, got "
                f"{self.c_term!r}")
        if isinstance(self.attachments, (str, bytes)):
            raise ValueError(
                "attachments must be nonempty (site, identity) string pairs")
        raw_attachments = (
            self.attachments.items()
            if isinstance(self.attachments, Mapping) else self.attachments)
        parsed_attachments: list[tuple[str, str]] = []
        for entry in raw_attachments:
            if isinstance(entry, (str, bytes)):
                raise ValueError(
                    "attachments must be nonempty (site, identity) string pairs")
            pair = tuple(entry)
            if len(pair) != 2 or not all(isinstance(value, str) and value for value in pair):
                raise ValueError(
                    "attachments must be nonempty (site, identity) string pairs")
            parsed_attachments.append((pair[0], pair[1]))
        attachments = tuple(parsed_attachments)
        if len(set(attachments)) != len(attachments):
            raise ValueError("attachments must be unique")
        object.__setattr__(self, "attachments", tuple(sorted(attachments)))
        if isinstance(self.modifications, (str, bytes, Mapping)):
            raise TypeError(
                "modifications must be an iterable of (1-based position, name) pairs")
        normalized_mods: list[tuple[int, str]] = []
        for entry in self.modifications:
            pair = tuple(entry)
            if len(pair) != 2:
                raise ValueError(
                    f"modifications entries must be (position, name) pairs, got {entry!r}")
            position, mod_name = pair
            if (not isinstance(position, int) or isinstance(position, bool) or
                    not 1 <= position <= len(self.sequence)):
                raise ValueError(
                    f"Modification position must be an integer in 1..{len(self.sequence)}, "
                    f"got {position!r}")
            normalized_mods.append((position, canonicalize_modification_name(mod_name)))
        object.__setattr__(self, "modifications", tuple(sorted(set(normalized_mods))))
        if isinstance(self.unlocalized_modifications, (str, bytes, Mapping)):
            raise TypeError(
                "unlocalized_modifications must be an iterable of modification name strings")
        normalized_unlocalized = tuple(
            sorted(canonicalize_modification_name(name) for name in self.unlocalized_modifications)
        )
        object.__setattr__(self, "unlocalized_modifications", normalized_unlocalized)
        if (not isinstance(self.source_start, int) or
                isinstance(self.source_start, bool) or self.source_start < 0):
            raise ValueError("source_start must be a nonnegative integer")
        for name in (
                "occurrence_id", "source_sequence_name", "source_gene",
                "source_species"):
            _optional_text(name, getattr(self, name))
        if isinstance(self.context, Mapping):
            object.__setattr__(
                self, "context", PeptideContext.from_dict(self.context))
        elif self.context is not None and not isinstance(
                self.context, PeptideContext):
            raise TypeError("context must be PeptideContext, a mapping, or None")

    @property
    def has_modifications(self) -> bool:
        """Whether this peptide carries localized or unlocalized residue modifications."""
        return bool(self.modifications or self.unlocalized_modifications)

    @property
    def chemical_identity_sha256(self):
        """Identity of sequence, termini, modifications, and attachments only."""
        payload: dict[str, object] = {
            "sequence": self.sequence,
            "n_term": self.n_term,
            "c_term": self.c_term,
            "attachments": self.attachments,
        }
        if self.modifications:
            payload["modifications"] = self.modifications
        if self.unlocalized_modifications:
            payload["unlocalized_modifications"] = self.unlocalized_modifications
        return _identity_sha256(payload)

    @property
    def inference_identity_sha256(self):
        """Chemical and model-input context identity, excluding occurrence."""
        return _identity_sha256({
            "schema": "mhctools.PeptideInput.inference.v1",
            "chemical_identity_sha256": self.chemical_identity_sha256,
            "context": (
                self.context.to_dict()
                if self.context else PeptideContext().to_dict()),
        })

    @property
    def record_identity_sha256(self):
        """Full record identity including occurrence and source provenance."""
        return _identity_sha256(self.to_dict())

    def to_proforma(self) -> str:
        """Serialize this peptide to strict canonical HUPO-PSI ProForma 2.0.

        Raises ``ValueError`` when ``n_term == "unknown"``, ``c_term == "unknown"``,
        or ``attachments`` is non-empty to avoid silent chemistry loss.
        """
        return format_proforma(self)

    @classmethod
    def from_proforma(
        cls,
        text: str,
        *,
        occurrence_id: str | None = None,
        source_sequence_name: str | None = None,
        source_start: int = 0,
        source_gene: str | None = None,
        source_species: str | None = None,
        context: PeptideContext | None = None,
    ) -> PeptideInput:
        """Parse strict HUPO-PSI ProForma 2.0 into a ``PeptideInput``."""
        return parse_proforma(
            text,
            occurrence_id=occurrence_id,
            source_sequence_name=source_sequence_name,
            source_start=source_start,
            source_gene=source_gene,
            source_species=source_species,
            context=context,
        )

    @classmethod
    def from_hitlist(
        cls,
        sequence: str,
        modifications="",
        *,
        modification_sites="",
        occurrence_id: str | None = None,
        source_sequence_name: str | None = None,
        source_start: int = 0,
        source_gene: str | None = None,
        source_species: str | None = None,
        context: PeptideContext | None = None,
    ) -> PeptideInput:
        """Normalize legacy ``hitlist`` modification strings or inline ProForma."""
        return parse_hitlist_peptidoform(
            sequence,
            modifications,
            modification_sites=modification_sites,
            occurrence_id=occurrence_id,
            source_sequence_name=source_sequence_name,
            source_start=source_start,
            source_gene=source_gene,
            source_species=source_species,
            context=context,
        )

    def to_dict(self, *, compact=False):
        """Return a JSON-friendly representation, optionally omitting defaults."""
        ctx = self.context
        result = {
            "sequence": self.sequence,
            "n_term": self.n_term,
            "c_term": self.c_term,
            "attachments": self.attachments,
            "occurrence_id": self.occurrence_id,
            "source_sequence_name": self.source_sequence_name,
            "source_start": self.source_start,
            "source_gene": self.source_gene,
            "source_species": self.source_species,
            "context": ctx.to_dict() if ctx is not None else None,
            "schema_version": self.schema_version,
            "modifications": self.modifications,
            "unlocalized_modifications": self.unlocalized_modifications,
        }
        if compact:
            defaults = {
                "attachments": (), "occurrence_id": None,
                "source_sequence_name": None, "source_start": 0,
                "source_gene": None, "source_species": None,
                "context": None, "schema_version": 1,
                "modifications": (), "unlocalized_modifications": (),
            }
            result = {key: value for key, value in result.items()
                      if key not in defaults or value != defaults[key]}
        return result

    def fragment(self, start, end, *, n_term, c_term):
        """Describe a conditional fragment with explicitly supplied termini.

        Localized residue modifications falling inside ``[start, end)`` are
        preserved and re-indexed to 1-based fragment coordinates. Partial
        fragments of peptides with attachments or unlocalized modifications
        are rejected rather than silently dropping unknown-position chemistry.
        """
        if (type(start) is not int or type(end) is not int or
                not 0 <= start < end <= len(self.sequence)):
            raise ValueError("Invalid fragment interval")
        if start == 0 and n_term != self.n_term:
            raise ValueError("Retained N terminus must preserve chemistry")
        if end == len(self.sequence) and c_term != self.c_term:
            raise ValueError("Retained C terminus must preserve chemistry")
        is_partial = start != 0 or end != len(self.sequence)
        if self.attachments and is_partial:
            raise ValueError("Cannot locate attachments in a partial fragment")
        if self.unlocalized_modifications and is_partial:
            raise ValueError(
                "Cannot locate unlocalized modifications in a partial fragment")
        sliced_modifications = tuple(
            (pos - start, mod)
            for pos, mod in self.modifications
            if start < pos <= end
        )
        return replace(
            self,
            sequence=self.sequence[start:end],
            n_term=n_term,
            c_term=c_term,
            modifications=sliced_modifications,
            source_start=self.source_start + start,
        )

    @classmethod
    def from_dict(cls, value):
        """Restore an input while ignoring unknown same-version fields."""
        if isinstance(value, cls):
            return value
        valid = {field.name for field in fields(cls)}
        values = {
            key: item for key, item in value.items() if key in valid}
        if values.get("context") is not None:
            values["context"] = PeptideContext.from_dict(values["context"])
        return cls(**values)


def coerce_peptide_inputs(values):
    """Return exact inputs; strings remain the legacy natural-peptide shorthand."""
    if isinstance(values, (str, PeptideInput)):
        values = [values]
    result = []
    for value in values:
        if isinstance(value, PeptideInput):
            result.append(value)
        elif isinstance(value, str):
            result.append(PeptideInput(value.strip().upper()))
        else:
            raise TypeError("Expected PeptideInput or peptide string")
    return result


def coerce_peptide_inputs_with_errors(values):
    """Coerce inputs, capturing per-string ``ValueError`` instead of failing early.

    Non-string / non-``PeptideInput`` items still raise ``TypeError``. Each
    returned tuple is ``(peptide_input_or_none, normalized_sequence, error_or_none)``.
    """
    if isinstance(values, (str, PeptideInput)):
        values = [values]
    records = []
    for value in values:
        if isinstance(value, PeptideInput):
            records.append((value, value.sequence, None))
        elif isinstance(value, str):
            cleaned = value.strip().upper()
            try:
                item = PeptideInput(cleaned)
            except ValueError as error:
                records.append((None, cleaned, error))
            else:
                records.append((item, item.sequence, None))
        else:
            raise TypeError("Expected PeptideInput or peptide string")
    return records


def sequence_only_chemistry_error(peptide_input):
    """Reason a sequence-only natural-peptide model cannot score an input."""
    if peptide_input.n_term != "free":
        return f"unsupported N-terminal chemistry: {peptide_input.n_term}"
    if peptide_input.c_term != "free":
        return f"unsupported C-terminal chemistry: {peptide_input.c_term}"
    if peptide_input.modifications:
        return "residue modifications are unsupported by this sequence-only model"
    if peptide_input.unlocalized_modifications:
        return "unlocalized modifications are unsupported by this sequence-only model"
    if peptide_input.attachments:
        return "attachments are unsupported by this sequence-only model"
    return None
