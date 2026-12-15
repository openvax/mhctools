"""Exact human substrate observations, explicitly separate from predictions."""

from dataclasses import fields as dataclass_fields, MISSING, replace
from functools import lru_cache

from ._resources import load_json_resource
from .cleavage import (
    CleavageModel, CleavageResult, CleavageSite, coerce_peptide)
from .peptide_input import PeptideInput


#: Fields every entry in a reference catalog's ``cases`` list must carry.
_REQUIRED_CASE_FIELDS = ("sequence", "n_term", "c_term", "conditions", "source",
                         "source_measurement_id", "bonds", "interpretation",
                         "substrate_observation")

#: Fields a catalog entry's "model" object must carry, derived directly from
#: CleavageModel's own required (no-default) fields so this can never drift
#: out of step with the model schema it validates against.
_REQUIRED_MODEL_FIELDS = tuple(
    f.name for f in dataclass_fields(CleavageModel)
    if f.default is MISSING and f.default_factory is MISSING)


def _require_fields(mapping, required, description):
    """Raise a clear ValueError naming exactly what a catalog entry is missing."""
    missing = [field for field in required if field not in mapping]
    if missing:
        raise ValueError("%s is missing required fields: %s" % (
            description, ", ".join(missing)))


class PeptidaseSubstrateReference:
    """Look up an exact chemical form; unseen sequences are never extrapolated.

    Results describe the source experiment's conditions, not an assumption
    that the same outcome occurs in the user's biological setting.
    """

    def __init__(self, metadata, cases):
        _require_fields(metadata, _REQUIRED_MODEL_FIELDS,
                        "Reference catalog model %r" % metadata.get("name", "<unnamed>"))
        self.model = CleavageModel(**metadata)
        if self.model.evidence != "substrate_reference":
            raise ValueError("Reference catalog requires substrate_reference evidence")
        reserved = {"source", "source_measurement_id"}
        self._cases = {}
        for index, case in enumerate(cases):
            _require_fields(case, _REQUIRED_CASE_FIELDS,
                            "Reference catalog case %d for %r" % (index, self.model.name))
            peptide = PeptideInput(case["sequence"], case["n_term"], case["c_term"])
            key = (peptide.sequence, peptide.n_term, peptide.c_term)
            if key in self._cases:
                raise ValueError("Conflicting or repeated chemical form in reference catalog")
            if reserved & set(case["conditions"]):
                raise ValueError(
                    "Case conditions must not use the reserved keys 'source' or 'source_measurement_id'")
            conditions = tuple(sorted(case["conditions"].items())) + (
                ("source", case["source"]), ("source_measurement_id", case["source_measurement_id"]))
            sites = tuple(CleavageSite(b, "reported", case["interpretation"]) for b in case["bonds"])
            result = CleavageResult(peptide, self.model, sites, conditions=conditions,
                                    substrate_observation=case["substrate_observation"])
            self._cases[key] = result

    def predict(self, peptide):
        """Return source observations for an exact match, preserving source offsets."""
        peptide = coerce_peptide(peptide)
        result = self._cases.get((peptide.sequence, peptide.n_term, peptide.c_term))
        if result is None:
            return CleavageResult(peptide, self.model, unsupported_reason=
                "No exact sequence/chemical-form observation in this source reference; no extrapolation")
        # replace() carries every field of the cached result forward, so a
        # future CleavageResult field is never silently dropped by rebinding
        # only peptide here.
        return replace(result, peptide=peptide)


_SUBSTRATE_REFERENCE_FILES = (
    "intracellular_substrate_evidence.json",
    "extracellular_substrate_evidence.json",
)


@lru_cache(maxsize=None)
def substrate_references():
    """Load the small packaged factual catalogs; no external weights or runtime."""
    references = []
    for filename in _SUBSTRATE_REFERENCE_FILES:
        data = load_json_resource(filename)
        models = data["models"]
        for index, item in enumerate(models):
            _require_fields(item, ("model", "cases"), "%s entry %d" % (filename, index))
            references.append(PeptidaseSubstrateReference(item["model"], item["cases"]))
    return tuple(references)
