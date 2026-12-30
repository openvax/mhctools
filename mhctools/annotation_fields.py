"""Prediction-table field metadata shared with the lightweight CLI parser."""

from .pred import Kind


# Output-field token -> (kind, Prediction attribute). ``kind`` is ``None`` when
# the field's "best" direction is kind-independent (``score`` is always
# higher-better, ``percentile_rank`` always lower-better); ``affinity`` maps to
# the ``value`` of ``pMHC_affinity`` predictions (IC50 nM, lower-better).
OUTPUT_FIELDS = {
    "affinity": (Kind.pMHC_affinity, "value"),
    "score": (None, "score"),
    "percentile_rank": (None, "percentile_rank"),
    # convenience aliases
    "rank": (None, "percentile_rank"),
    "value": (Kind.pMHC_affinity, "value"),
    "presentation": (Kind.pMHC_presentation, "score"),
    "processing": (Kind.antigen_processing, "score"),
    "proteasome_cleavage": (Kind.proteasome_cleavage, "score"),
    "endolysosomal_cleavage": (Kind.endolysosomal_cleavage, "score"),
    # NetMHCstabpan's Thalf(h) lands in both `score` and `value`; read it from
    # `score`, which is where this field has always read it.
    "stability": (Kind.pMHC_stability, "score"),
    "immunogenicity": (Kind.immunogenicity, "score"),
    "foreignness": (Kind.foreignness, "score"),
    "tap_transport": (Kind.tap_transport, "score"),
    "erap_trimming": (Kind.erap_trimming, "score"),
    # Parent-peptide half-life. Matrix-specific names remain CLI conveniences;
    # the prediction's MeasurementContext carries the actual matrix.
    "peptide_half_life": (Kind.peptide_half_life, "value"),
    "serum_half_life": (Kind.peptide_half_life, "value"),
    "blood_half_life": (Kind.peptide_half_life, "value"),
    "cpp_classification": (Kind.cpp_classification, "score"),
}


# Units of the serialized field selected by each CLI token. An empty value
# means dimensionless or predictor-specific, not unknown canonical metadata.
OUTPUT_UNITS = {
    "affinity": "nM",
    "value": "nM",
    "percentile_rank": "percentile",
    "rank": "percentile",
    "stability": "hours",
    "peptide_half_life": "hours",
    "serum_half_life": "hours",
    "blood_half_life": "hours",
}


# Ordered default output-field tokens for each CLI predictor name when the
# user omits ``:FIELD`` in ``mhctools predict-table --predictor NAME``.
# Kept static here (rather than instantiating predictors) so parsing CLI specs
# does not import optional ML runtimes or probe external binaries.
PREDICTOR_DEFAULT_FIELDS = {
    # Class I / II affinity-only predictors
    "netmhc": ("affinity",),
    "netmhc3": ("affinity",),
    "netmhc4": ("affinity",),
    "netmhcpan28": ("affinity",),
    "netmhcpan3": ("affinity",),
    "netmhcpan4": ("affinity",),
    "netmhcpan4-ba": ("affinity",),
    "netmhcpan41-ba": ("affinity",),
    "netmhcpan42-ba": ("affinity",),
    "netmhciipan3": ("affinity",),
    "netmhciipan4-ba": ("affinity",),
    "netmhciipan43-ba": ("affinity",),
    "netmhccons": ("affinity",),
    "caphla-ba": ("affinity",),
    "deepmhciipro-ba": ("affinity",),
    "random": ("affinity",),
    "smm": ("affinity",),
    "smm-pmbec": ("affinity",),
    "netmhcpan-iedb": ("affinity",),
    "netmhccons-iedb": ("affinity",),
    "smm-iedb": ("affinity",),
    "smm-pmbec-iedb": ("affinity",),
    "netmhciipan-iedb": ("affinity",),
    "mhcflurry-affinity": ("affinity",),
    # Presentation-only predictors (or wrappers whose default mode is EL)
    "netmhcpan4-el": ("presentation",),
    "netmhcpan41-el": ("presentation",),
    "netmhcpan42-el": ("presentation",),
    "netmhciipan": ("presentation",),
    "netmhciipan4": ("presentation",),
    "netmhciipan4-el": ("presentation",),
    "netmhciipan43": ("presentation",),
    "netmhciipan43-el": ("presentation",),
    "bigmhc": ("presentation",),
    "bigmhc-el": ("presentation",),
    "hlapollo": ("presentation",),
    "caphla-el": ("presentation",),
    "deepmhciipro-el": ("presentation",),
    "graph-pmhc": ("presentation",),
    "aegis": ("presentation",),
    "mhcprime": ("presentation",),
    "hlaiipred": ("presentation",),
    "prepibind-ms": ("presentation",),
    # PREpiBind binding classifiers have no physical affinity value.
    "prepibind": ("score",),
    "prepibind-ic50-500": ("score",),
    "prepibind-ic50-1000": ("score",),
    "mixmhcpred": ("presentation",),
    "mixmhc2pred": ("presentation",),
    # Multi-kind MHC predictors (emit all natural outputs in one run)
    "netmhcpan": ("affinity", "presentation"),
    "netmhcpan41": ("affinity", "presentation"),
    "netmhcpan42": ("affinity", "presentation"),
    "caphla": ("affinity", "presentation"),
    "deepmhciipro": ("affinity", "presentation"),
    "mhcflurry": ("affinity", "presentation", "processing"),
    "class1-presentation": ("presentation", "affinity", "processing", "tap_transport"),
    # pMHC stability
    "netmhcstabpan": ("stability",),
    "spearmint": ("stability",),
    "spearmint-stage2": ("stability",),
    "tlstab": ("stability",),
    # Antigen processing
    "mhcflurry-processing": ("processing",),
    "class1-processing": ("processing", "tap_transport"),
    "pepsickle": ("proteasome_cleavage",),
    "netchop": ("proteasome_cleavage",),
    "netcleave": ("proteasome_cleavage",),
    "netcleave-i": ("proteasome_cleavage",),
    "netcleave-ii": ("endolysosomal_cleavage",),
    "deeptap": ("tap_transport",),
    "tap-smm": ("tap_transport",),
    "tap-smm-human": ("tap_transport",),
    "tap-smm-mouse": ("tap_transport",),
    "eramer": ("erap_trimming",),
    # Immunogenicity
    "bigmhc-im": ("immunogenicity",),
    "calis": ("immunogenicity",),
    "prime": ("immunogenicity",),
    "deepimmuno": ("immunogenicity",),
    "tlimmuno2": ("immunogenicity",),
    "deepmhciipro-epi": ("immunogenicity",),
    # Descriptive foreignness
    "weirdo": ("foreignness",),
    # Peptide pharmacokinetics / half-life
    "cavaco": ("peptide_half_life",),
    "peptiverse": ("peptide_half_life",),
    # PlifePred2's physical unit is unestablished, so its default wrapper
    # populates native ``score`` and leaves ``value`` empty.
    "plifepred2": ("score",),
    # Cell-penetrating peptide classification
    "peptiverse-cpp": ("cpp_classification",),
}


def output_field_tokens():
    """Sorted list of accepted output-field tokens (for CLI help / errors)."""
    return sorted(OUTPUT_FIELDS)


def default_fields_for_predictor(name):
    """Return the ordered default output-field tokens for a CLI predictor name.

    Parameters
    ----------
    name : str
        Predictor name registered in :data:`mhctools.cli.args.mhc_predictors`.

    Returns
    -------
    tuple of str
        One or more field tokens from :data:`OUTPUT_FIELDS`.
    """
    from .metadata import pan_release
    key, _ = pan_release(str(name).strip().lower())
    if key not in PREDICTOR_DEFAULT_FIELDS:
        raise ValueError(
            "No default output field registered for predictor %r. "
            "Specify NAME:OUTPUT_COLUMN:FIELD explicitly." % name)
    return PREDICTOR_DEFAULT_FIELDS[key]
