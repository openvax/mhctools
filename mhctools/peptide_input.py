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

from .unsupported_residue import UnsupportedResidueError


CANONICAL_AMINO_ACIDS = frozenset("ACDEFGHIKLMNPQRSTVWY")
N_TERM_VALUES = frozenset(("free", "acetylated", "unknown"))
C_TERM_VALUES = frozenset(("free", "amidated", "unknown"))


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
        if (self.timepoint is not None and
                (isinstance(self.timepoint, bool) or
                 not isinstance(self.timepoint, (int, float)) or
                 not math.isfinite(self.timepoint))):
            raise ValueError("timepoint must be a finite number or None")
        conditions = (
            self.conditions.items()
            if isinstance(self.conditions, Mapping) else self.conditions)
        conditions = tuple(sorted(tuple(pair) for pair in conditions))
        if any(
                len(pair) != 2 or
                not all(isinstance(value, str) and value for value in pair)
                for pair in conditions):
            raise ValueError("conditions must be nonempty string key/value pairs")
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
    """Canonical L-peptide chemical form plus provenance and context.

    ``attachments`` contains ``(site, identity)`` pairs. Sites and identities
    are deliberately descriptive strings: adapters may support a documented
    subset, and must reject every other form rather than dropping it. Source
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
        attachments = (
            self.attachments.items()
            if isinstance(self.attachments, Mapping) else self.attachments)
        attachments = tuple(tuple(pair) for pair in attachments)
        if any(
                len(pair) != 2 or
                not all(isinstance(value, str) and value for value in pair)
                for pair in attachments):
            raise ValueError(
                "attachments must be nonempty (site, identity) string pairs")
        if len(set(attachments)) != len(attachments):
            raise ValueError("attachments must be unique")
        object.__setattr__(self, "attachments", tuple(sorted(attachments)))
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
    def chemical_identity_sha256(self):
        """Identity of sequence, termini, and attachments only."""
        return _identity_sha256({
            "sequence": self.sequence,
            "n_term": self.n_term,
            "c_term": self.c_term,
            "attachments": self.attachments,
        })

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
        }
        if compact:
            defaults = {
                "attachments": (), "occurrence_id": None,
                "source_sequence_name": None, "source_start": 0,
                "source_gene": None, "source_species": None,
                "context": None, "schema_version": 1,
            }
            result = {key: value for key, value in result.items()
                      if key not in defaults or value != defaults[key]}
        return result

    def fragment(self, start, end, *, n_term, c_term):
        """Describe a conditional fragment with explicitly supplied termini.

        Partial fragments of attached peptides cannot be described without
        a positional attachment map, so they are rejected rather than
        silently treated as unmodified.
        """
        if (type(start) is not int or type(end) is not int or
                not 0 <= start < end <= len(self.sequence)):
            raise ValueError("Invalid fragment interval")
        if start == 0 and n_term != self.n_term:
            raise ValueError("Retained N terminus must preserve chemistry")
        if end == len(self.sequence) and c_term != self.c_term:
            raise ValueError("Retained C terminus must preserve chemistry")
        if self.attachments and (start != 0 or end != len(self.sequence)):
            raise ValueError("Cannot locate attachments in a partial fragment")
        return replace(self, sequence=self.sequence[start:end],
                       n_term=n_term, c_term=c_term,
                       source_start=self.source_start + start)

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


def sequence_only_chemistry_error(peptide_input):
    """Reason a sequence-only natural-peptide model cannot score an input."""
    if peptide_input.n_term != "free":
        return f"unsupported N-terminal chemistry: {peptide_input.n_term}"
    if peptide_input.c_term != "free":
        return f"unsupported C-terminal chemistry: {peptide_input.c_term}"
    if peptide_input.attachments:
        return "attachments are unsupported by this sequence-only model"
    return None
