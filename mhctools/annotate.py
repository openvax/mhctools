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

"""Annotate a table of peptides (and optional alleles) with predictor scores.

Downstream evaluation workflows often start from an annotated benchmark
table (columns like ``sample_id``, ``hit``, ``peptide``, and genotype/allele
information) rather than a bare peptide list. :func:`annotate_table` runs one
or more predictors over such a table and appends one score column per
predictor, choosing the best allele per row, while preserving every input
column unchanged.

The core function is I/O-free and works on any :class:`pandas.DataFrame`; the
``mhctools predict-table`` subcommand (see :mod:`mhctools.cli.annotate_table`)
wraps it with CSV reading/writing.

Design notes
------------
* Independent allele predictions use one batch over the table union.
  MHCflurry haplotype predictions batch by genotype because a winner over
  the entire union cannot recover each row's winner.
* "Best" comes from :func:`mhctools.pred.best_direction`: ``score`` is
  higher-better, ``affinity`` and ``percentile_rank`` are lower-better.
* Row alleles are normalized with
  :func:`mhctools.allele_normalization.normalize_allele_name_or_raw` so a
  cell written ``A0201`` matches a prediction emitted as ``HLA-A*02:01``, and
  exotic un-normalizable alleles still round-trip (see #220). Peptides are
  upper-cased and stripped on both sides of the join for the same reason.
"""

from __future__ import annotations

import inspect
import re
import sys
from dataclasses import dataclass, field as _dc_field
from decimal import Decimal, InvalidOperation
from typing import Optional

import pandas as pd

from .annotation_fields import (
    OUTPUT_FIELDS as _OUTPUT_FIELDS,
    OUTPUT_UNITS as _OUTPUT_UNITS,
    default_fields_for_predictor as default_fields_for_predictor,
    output_field_tokens as output_field_tokens,
)
from .allele_normalization import normalize_allele_name_or_raw
from .pred import Kind, PeptideResult, aligned_peptide_results, canonical_kind, reduce_op


# Whitespace, comma, or semicolon separate multiple alleles packed into one
# cell (e.g. a genotype column "HLA-A*02:01 HLA-B*07:02" or "A0201,B0702").
_DEFAULT_ALLELE_SEP = re.compile(r"[\s,;]+")

_KIND_TO_DEFAULT_FIELD = {
    Kind.pMHC_affinity: "affinity",
    Kind.pMHC_presentation: "presentation",
    Kind.pMHC_stability: "stability",
    Kind.antigen_processing: "processing",
    Kind.proteasome_cleavage: "proteasome_cleavage",
    Kind.endolysosomal_cleavage: "endolysosomal_cleavage",
    Kind.tap_transport: "tap_transport",
    Kind.erap_trimming: "erap_trimming",
    Kind.immunogenicity: "immunogenicity",
    Kind.foreignness: "foreignness",
    Kind.peptide_half_life: "peptide_half_life",
    Kind.cpp_classification: "cpp_classification",
    Kind.pMHC_TCR_binding: "score",
}

_IDENTIFIER_CLEAN_RE = re.compile(r"[^a-z0-9_]+")


@dataclass
class AnnotationSpec:
    """One predictor mapped to one output column.

    Parameters
    ----------
    predictor : predictor instance, or callable ``alleles -> predictor``
        A built predictor (used as-is), or a factory that builds one given
        the union of alleles in the table. Commandline predictors validate
        their alleles at construction, so passing a factory lets the predictor
        be built with exactly the alleles the table needs.
    output_column : str
        Name of the appended score column.
    field : str
        Which prediction field to write, one of :func:`output_field_tokens`
        (``"affinity"``, ``"score"``, ``"percentile_rank"``, ...). Determines
        both the value written and the best-allele direction.
    add_best_allele : bool
        If True (default) and the table has an allele column, also append a
        provenance column naming the allele that won each row.
    best_allele_column : str, optional
        Name of the provenance column. Defaults to
        ``f"{output_column}_best_allele"``.
    """

    predictor: object
    output_column: str
    field: str = "affinity"
    add_best_allele: bool = True
    best_allele_column: Optional[str] = None
    kind: Optional[str] = _dc_field(default=None, init=False)
    prediction_field: str = _dc_field(default="", init=False)
    matrix: Optional[str] = _dc_field(default=None, init=False)
    units: str = _dc_field(default="", init=False)

    def __post_init__(self):
        if self.field not in _OUTPUT_FIELDS:
            raise ValueError(
                "Unknown output field %r. Available: %s"
                % (self.field, ", ".join(output_field_tokens())))
        self.kind, self.prediction_field = _OUTPUT_FIELDS[self.field]
        self.matrix = {
            "serum_half_life": "serum",
            "blood_half_life": "whole blood",
        }.get(self.field)
        self.units = _OUTPUT_UNITS.get(self.field, "")

    def resolved_best_allele_column(self):
        return self.best_allele_column or ("%s_best_allele" % self.output_column)

    def build_predictor(self, alleles):
        """Return a predictor instance for the given union of alleles.

        A callable that is not itself a predictor (no ``predict`` method) is
        treated as a factory and called with ``alleles``; anything else is
        assumed to already be a built predictor and returned unchanged.
        """
        predictor = self.predictor
        if callable(predictor) and not hasattr(predictor, "predict"):
            return predictor(alleles)
        return predictor

    def direction_op(self):
        """``max`` or ``min`` callable for reducing candidate predictions."""
        if self.kind in (Kind.peptide_half_life, Kind.cpp_classification):
            return max
        return reduce_op(self.kind, self.prediction_field)

    def matches_context(self, prediction):
        """Whether a prediction satisfies this field's context selector."""
        if self.matrix is None:
            return True
        observed = prediction.measurement_context.matrix
        if observed is None:
            return False
        observed = observed.lower()
        return observed == self.matrix or observed.endswith(" " + self.matrix)


def parse_annotation_specs(token, *, device=None, num_workers=None, alanine_pad_flanks=None):
    """Parse a CLI predictor spec ``NAME[:OUTPUT_COLUMN[:FIELD]]`` into specs.

    When ``FIELD`` is omitted, the natural output field(s) for ``NAME`` are
    inferred via :func:`default_fields_for_predictor`:

    * Single-output predictors (such as ``calis``, ``weirdo``, ``mixmhcpred``,
      ``netmhcpan42-el``, ``cavaco``, ``pepsickle``) produce one
      :class:`AnnotationSpec` using their natural field and column
      ``f"{NAME}_{FIELD}"`` (or ``OUTPUT_COLUMN`` if given).
    * Multi-output predictors (such as ``mhcflurry``, ``netmhcpan42``,
      ``caphla``) expand bare ``NAME`` into one :class:`AnnotationSpec` per
      natural output sharing a single predictor factory so
      :func:`annotate_table` invokes ``predict()`` once. Providing
      ``NAME:OUTPUT_COLUMN`` without ``:FIELD`` on a multi-output predictor
      raises ``ValueError`` because one column cannot unambiguously hold
      multiple kinds.

    Parameters
    ----------
    token : str
        Spec string ``NAME``, ``NAME:OUTPUT_COLUMN``, ``NAME::FIELD``, or
        ``NAME:OUTPUT_COLUMN:FIELD``.
    device : str, optional
        Optional execution device forwarded to predictors that accept ``device``.
    num_workers : int or "auto", optional
        Optional worker count forwarded to predictors that accept ``num_workers``
        or ``process_limit``.
    alanine_pad_flanks : bool, optional
        Override terminal A padding for NetMHC context models. False uses X.

    Returns
    -------
    list of AnnotationSpec
        One or more specs parsed from ``token``.
    """
    # Resolve only the requested predictor without eagerly importing all 58+
    # non-heavy predictors in the registry.
    from .cli.args import _cls_accepts, _predictor_names, resolve_predictor, supports_alanine_padding
    from .metadata import pan_spec

    parts = [p.strip() for p in str(token).split(":")]
    if len(parts) > 3:
        raise ValueError(
            "Invalid predictor spec %r; expected NAME[:OUTPUT_COLUMN[:FIELD]]"
            % (token,))
    name = parts[0].lower()
    explicit_column = parts[1] if len(parts) > 1 and parts[1] else None
    explicit_field = parts[2].lower() if len(parts) > 2 and parts[2] else None

    available_names = _predictor_names()
    key, launcher, use_flanks = pan_spec(name)
    if key not in available_names:
        raise ValueError(
            "Unknown predictor %r. Available: %s"
            % (name, ", ".join(sorted(available_names))))

    cls = resolve_predictor(name)
    if alanine_pad_flanks is not None and not supports_alanine_padding(cls):
        alanine_pad_flanks = None

    def factory(alleles):
        kwargs = {}
        if alleles is not None and _cls_accepts(cls, "alleles"):
            kwargs["alleles"] = alleles
        if alanine_pad_flanks is not None:
            kwargs["alanine_pad_flanks"] = alanine_pad_flanks
        if device is not None and _cls_accepts(cls, "device"):
            kwargs["device"] = device
        if num_workers is not None:
            if _cls_accepts(cls, "num_workers"):
                kwargs["num_workers"] = num_workers
            elif _cls_accepts(cls, "process_limit"):
                kwargs["process_limit"] = -1 if num_workers == "auto" else num_workers
        return cls(**kwargs)

    # Repeated fields for one release share a run, even though resolving
    # the launcher creates a fresh partial for each spec.
    factory_id = (id(cls.func), launcher, use_flanks) if launcher or not use_flanks else id(cls)
    setattr(factory, "_mhctools_spec_key", (
        "cli_predictor", key, factory_id, device, num_workers, alanine_pad_flanks))

    if explicit_field is not None:
        if explicit_field not in _OUTPUT_FIELDS:
            raise ValueError(
                "Unknown output field %r in spec %r. Available: %s"
                % (explicit_field, token, ", ".join(output_field_tokens())))
        output_column = explicit_column or _format_output_column(
            _sanitize_column_prefix(name), explicit_field)
        return [AnnotationSpec(
            predictor=factory,
            output_column=output_column,
            field=explicit_field,
        )]

    default_fields = default_fields_for_predictor(name)
    if explicit_column is not None:
        if len(default_fields) > 1:
            raise ValueError(
                "Predictor %r produces multiple default outputs (%s) and "
                "cannot map to single column %r without an explicit field. "
                "Specify %r (e.g. %r) or pass bare %r to emit all default "
                "columns."
                % (
                    name,
                    ", ".join(default_fields),
                    explicit_column,
                    "%s:%s:FIELD" % (name, explicit_column),
                    "%s:%s:%s" % (name, explicit_column, default_fields[0]),
                    name,
                ))
        return [AnnotationSpec(
            predictor=factory,
            output_column=explicit_column,
            field=default_fields[0],
        )]

    col_prefix = _sanitize_column_prefix(name)
    return [
        AnnotationSpec(
            predictor=factory,
            output_column=_format_output_column(col_prefix, field),
            field=field,
        )
        for field in default_fields
    ]


def parse_annotation_spec(token, *, device=None, num_workers=None, alanine_pad_flanks=None):
    """Parse a single-output CLI predictor spec ``NAME[:OUTPUT_COLUMN[:FIELD]]``.

    For single-output predictors or specs with an explicit ``FIELD``, returns
    the single :class:`AnnotationSpec`. For a bare multi-output predictor name
    (such as ``"mhcflurry"`` or ``"netmhcpan42"``), use
    :func:`parse_annotation_specs` or specify ``:FIELD`` explicitly.

    Parameters
    ----------
    token : str
        Spec string ``NAME``, ``NAME:OUTPUT_COLUMN``, ``NAME::FIELD``, or
        ``NAME:OUTPUT_COLUMN:FIELD``.
    device : str, optional
        Optional execution device forwarded to predictors that accept ``device``.
    num_workers : int or "auto", optional
        Optional worker count forwarded to predictors that accept ``num_workers``
        or ``process_limit``.
    alanine_pad_flanks : bool, optional
        Override terminal A padding for NetMHC context models. False uses X.

    Returns
    -------
    AnnotationSpec
        Parsed annotation specification.
    """
    specs = parse_annotation_specs(
        token, device=device, num_workers=num_workers, alanine_pad_flanks=alanine_pad_flanks)
    if len(specs) != 1:
        fields = ", ".join(spec.field for spec in specs)
        raise ValueError(
            "Spec %r expands to multiple default outputs (%s). Use "
            "parse_annotation_specs(%r) to keep all outputs, or specify "
            "a single field such as '%s::%s'."
            % (token, fields, token, token, specs[0].field))
    return specs[0]


def _normalize_peptide(peptide):
    """Canonicalize a peptide for matching; preserve missing cells as missing.

    Predictions are joined back to rows by exact peptide string, and some
    predictors uppercase/strip the peptides they echo. Normalizing both the
    values sent to the predictor and the per-row lookup key the same way keeps
    a table written ``siinfekl`` (or with stray whitespace) from silently
    missing every prediction. Amino-acid sequences are canonically uppercase,
    so this never loses information. Missing and blank cells return ``None``
    and are not sent to a predictor; in particular, a CSV ``NaN`` must never
    become the apparently valid amino-acid sequence ``"NAN"``.
    """
    if peptide is None or pd.isna(peptide):
        return None
    normalized = str(peptide).strip().upper()
    return normalized or None


def _normalize_allele_cached(allele, allele_cache):
    if allele in allele_cache:
        return allele_cache[allele]
    normalized = normalize_allele_name_or_raw(allele)
    allele_cache[allele] = normalized
    allele_cache.setdefault(normalized, normalized)
    return normalized


def _split_alleles(cell, allele_sep, allele_cache=None):
    """Split one table cell into a list of normalized allele names."""
    if cell is None or pd.isna(cell):
        return []
    tokens = [t for t in allele_sep.split(str(cell).strip()) if t]
    # Normalize + de-dup while preserving order.
    seen = {}
    for token in tokens:
        normalized = (
            _normalize_allele_cached(token, allele_cache)
            if allele_cache is not None
            else normalize_allele_name_or_raw(token)
        )
        seen.setdefault(normalized, None)
    return list(seen)


def _sanitize_column_prefix(raw_name):
    cleaned = _IDENTIFIER_CLEAN_RE.sub("_", str(raw_name).strip().lower()).strip("_")
    return cleaned or "predictor"


def _predictor_column_prefix(predictor):
    cleavage_model = getattr(predictor, "cleavage_model", None)
    model_meta = getattr(cleavage_model, "model", None)
    if model_meta is not None and getattr(model_meta, "name", None):
        return _sanitize_column_prefix(model_meta.name)
    method_name = getattr(predictor, "prediction_method_name", None)
    if method_name:
        return _sanitize_column_prefix(method_name)
    return _sanitize_column_prefix(predictor.__class__.__name__)


def _default_fields_from_instance(predictor):
    from .checkpoint_models import PREpiBind

    if isinstance(predictor, PREpiBind):
        return default_fields_for_predictor(predictor.prediction_method_name)
    if predictor.__class__.__name__ == "PlifePred2":
        return ("score",)
    support = predictor.kind_support()
    fields = []
    for raw_kind in support:
        kind = canonical_kind(raw_kind)
        field = _KIND_TO_DEFAULT_FIELD.get(kind, "score")
        if field not in fields:
            fields.append(field)
    if not fields:
        raise ValueError(
            "Predictor %s reports no supported kinds in kind_support()"
            % predictor.__class__.__name__)
    return tuple(fields)


def _format_output_column(prefix, field):
    if prefix == field or prefix.endswith("_" + field):
        return prefix
    return "%s_%s" % (prefix, field)


def specs_for_predictor(predictor, *, prefix=None, add_best_allele=True,
                        explicit_prefix=False):
    """Expand a predictor instance, class, spec string, or ``AnnotationSpec`` into specs.

    Parameters
    ----------
    predictor : AnnotationSpec, str, predictor instance, or predictor class
        * :class:`AnnotationSpec` — returned as a single-element list.
        * ``str`` — parsed via :func:`parse_annotation_specs` (e.g.
          ``"mhcflurry"``, ``"calis:imm"``, ``"netmhcpan42::presentation"``).
        * Built predictor instance implementing ``predict()`` and
          ``kind_support()`` — expanded into one :class:`AnnotationSpec` per
          supported kind sharing the same predictor instance.
        * Predictor class (e.g. ``MHCflurry``, ``Calis``,
          ``RandomBindingPredictor``) — resolved to a factory accepting
          ``alleles`` (when supported) and expanded into its default output
          fields.
    prefix : str, optional
        Column-name prefix (defaults to the predictor's method/model/class name).
    add_best_allele : bool
        Forwarded to generated :class:`AnnotationSpec` objects (default ``True``).

    Returns
    -------
    list of AnnotationSpec
    """
    if isinstance(predictor, AnnotationSpec):
        return [predictor]
    if isinstance(predictor, str):
        parsed = parse_annotation_specs(predictor)
        parts = [p.strip() for p in predictor.split(":")]
        has_explicit_col = len(parts) > 1 and bool(parts[1])
        updated = []
        for spec in parsed:
            out_col = spec.output_column
            if prefix is not None:
                col_prefix = _sanitize_column_prefix(prefix)
                out_col = (
                    col_prefix
                    if explicit_prefix and len(parsed) == 1
                    else _format_output_column(col_prefix, spec.field)
                )
            elif not has_explicit_col and explicit_prefix and len(parsed) == 1:
                out_col = _sanitize_column_prefix(parts[0])
            updated.append(AnnotationSpec(
                predictor=spec.predictor,
                output_column=out_col,
                field=spec.field,
                add_best_allele=add_best_allele,
            ))
        return updated

    if inspect.isclass(predictor):
        if not callable(getattr(predictor, "predict", None)):
            raise TypeError(
                "%s does not implement predict()" % predictor.__name__)
        if not callable(getattr(predictor, "kind_support", None)):
            raise TypeError(
                "%s does not implement kind_support(). If it is a per-bond "
                "cleavage model, instantiate it and call "
                ".as_peptide_predictor(scoring=...) first."
                % predictor.__name__)
        from .cli.args import _LazyPredictor, _PREDICTORS, _cls_accepts, resolve_predictor

        matched_name = None
        for cli_name, entry in _PREDICTORS.items():
            if isinstance(entry, _LazyPredictor):
                if (entry._class_name == predictor.__name__
                        and predictor.__module__ == "mhctools" + entry._module_name):
                    matched_name = cli_name
                    break
            elif entry is predictor:
                matched_name = cli_name
                break
        if matched_name is not None:
            cls = resolve_predictor(matched_name)

            def factory(alleles):
                if alleles is not None and _cls_accepts(cls, "alleles"):
                    return cls(alleles=alleles)
                return cls()

            setattr(factory, "_mhctools_spec_key", ("cli_predictor", matched_name, id(cls)))

            col_prefix = _sanitize_column_prefix(prefix or matched_name)
            fields = default_fields_for_predictor(matched_name)
            return [
                AnnotationSpec(
                    predictor=factory,
                    output_column=(
                        col_prefix
                        if explicit_prefix and len(fields) == 1
                        else _format_output_column(col_prefix, field)
                    ),
                    field=field,
                    add_best_allele=add_best_allele,
                )
                for field in fields
            ]
        try:
            instance = predictor()
        except TypeError as exc:
            raise TypeError(
                "Cannot construct %s() without arguments; pass an initialized "
                "instance or an AnnotationSpec(factory, ...) instead."
                % predictor.__name__) from exc
        return specs_for_predictor(
            instance,
            prefix=prefix,
            add_best_allele=add_best_allele,
            explicit_prefix=explicit_prefix,
        )

    if not callable(getattr(predictor, "predict", None)):
        raise TypeError(
            "Expected AnnotationSpec, spec string, or predictor implementing "
            "predict(); got %s" % type(predictor).__name__)
    if not callable(getattr(predictor, "kind_support", None)):
        raise TypeError(
            "%s does not implement kind_support(). If it is a per-bond "
            "cleavage model, call .as_peptide_predictor(scoring=...) first, "
            "or wrap it in an explicit AnnotationSpec."
            % predictor.__class__.__name__)
    sig = inspect.signature(predictor.predict)
    positional = [
        p for p in sig.parameters.values()
        if p.kind in (
            inspect.Parameter.POSITIONAL_ONLY,
            inspect.Parameter.POSITIONAL_OR_KEYWORD,
        )
    ]
    if positional and positional[0].name == "tcrs":
        raise TypeError(
            "%s.predict(tcrs) scores TCRs against one fixed pMHC target rather "
            "than peptides and cannot be used directly in annotate_table()."
            % predictor.__class__.__name__)

    col_prefix = _sanitize_column_prefix(
        prefix or _predictor_column_prefix(predictor))
    fields = _default_fields_from_instance(predictor)
    return [
        AnnotationSpec(
            predictor=predictor,
            output_column=(
                col_prefix
                if explicit_prefix and len(fields) == 1
                else _format_output_column(col_prefix, field)
            ),
            field=field,
            add_best_allele=add_best_allele,
        )
        for field in fields
    ]


def _normalize_optional_text(value):
    if value is None or pd.isna(value):
        return ""
    return str(value).strip().upper()


def variant_position(value):
    """Return an exact integer for a populated position, including CSV input."""
    if pd.isna(value) or (isinstance(value, str) and not value.strip()):
        return None
    try:
        number = Decimal(str(value))
    except InvalidOperation:
        raise ValueError(f"Expected an integer variant_position, got {value!r}") from None
    if (not number.is_finite() or number != number.to_integral_value()
            or not 1 <= number <= sys.maxsize):
        raise ValueError(f"Expected a positive integer variant_position, got {value!r}")
    return int(number)


def _normalize_optional_float(value):
    if pd.isna(value) or (isinstance(value, str) and not value.strip()):
        return None
    if isinstance(value, bool):
        raise ValueError(f"Expected a numeric abundance, got {value!r}")
    return float(value)


def _normalize_optional_tcr(value):
    if value is None or pd.isna(value):
        return None
    return value


TESLA_TPM_COLUMN_CANDIDATES = ("abundance", "peptide_tpm", "tpm")


def _resolve_optional_column(df, explicit_name, default_name):
    if explicit_name is not None:
        if explicit_name not in df.columns:
            raise KeyError(
                "column %r not found; columns are: %s"
                % (explicit_name, list(df.columns)))
        return explicit_name
    candidates = (default_name,) if isinstance(default_name, str) else tuple(default_name)
    for candidate in candidates:
        if candidate in df.columns:
            return candidate
    return None


def table_inputs(
        df, peptide_column, allele_column, allele_sep, n_flank_column, c_flank_column,
        reference_peptide_column, variant_position_column, abundance_column, tcr_column,
        alt_tpm_column=None):
    """Prepare row-aligned inputs shared by the panel and table APIs.

    Reuse ordered genotypes within this table. Numeric columns are parsed only
    by steps that consume them, so unrelated metadata is preserved verbatim.
    """
    if peptide_column not in df.columns:
        raise KeyError(
            "peptide column %r not found; columns are: %s"
            % (peptide_column, list(df.columns)))
    if allele_column is not None and allele_column not in df.columns:
        raise KeyError(
            "allele column %r not found; columns are: %s"
            % (allele_column, list(df.columns)))

    resolved_n_flank = _resolve_optional_column(df, n_flank_column, "n_flank")
    resolved_c_flank = _resolve_optional_column(df, c_flank_column, "c_flank")
    resolved_ref = _resolve_optional_column(
        df, reference_peptide_column, "reference_peptide")
    resolved_var_pos = _resolve_optional_column(
        df, variant_position_column, "variant_position")
    resolved_abundance = _resolve_optional_column(
        df, abundance_column, TESLA_TPM_COLUMN_CANDIDATES)
    resolved_alt_tpm = _resolve_optional_column(
        df, alt_tpm_column, "alt_tpm")
    resolved_tcr = _resolve_optional_column(df, tcr_column, "tcr")

    peptides = [_normalize_peptide(p) for p in df[peptide_column]]
    row_alleles = None
    allele_cache = {}
    if allele_column is not None:
        row_alleles = []
        genotypes = {}
        for cell in df[allele_column]:
            key = "" if pd.isna(cell) else str(cell).strip()
            if key not in genotypes:
                genotypes[key] = tuple(_split_alleles(key, allele_sep, allele_cache))
            row_alleles.append(genotypes[key])

    return {
        "peptides": peptides,
        "alleles": row_alleles,
        "allele_cache": allele_cache,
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
            df[resolved_var_pos].tolist()
            if resolved_var_pos is not None else None
        ),
        "abundances": (
            df[resolved_abundance].tolist()
            if resolved_abundance is not None else None
        ),
        "alt_tpm": (
            df[resolved_alt_tpm].tolist()
            if resolved_alt_tpm is not None else None
        ),
        "tcrs": (
            [_normalize_optional_tcr(v) for v in df[resolved_tcr]]
            if resolved_tcr is not None else None
        ),
    }


def _predict_accepted_params(predictor):
    sig = inspect.signature(predictor.predict)
    return set(sig.parameters)


def _run_predictor_for_rows(predictor, row_contexts):
    """Run a predictor once on deduplicated row contexts.

    Returns ``(row_keys, results_by_key)`` where each ``row_key`` is either
    ``None`` (row has a missing required input and should receive ``NaN``) or
    the tuple of inputs consumed by ``predictor``.
    """
    from .mhcflurry import MHCflurry

    # A haplotype response only contains the winning allele. Partition
    # before prediction, while preserving the ordinary one-batch path for
    # independent alleles and the processing output for missing genotypes.
    genotypes = row_contexts["alleles"]
    if (isinstance(predictor, MHCflurry)
            and predictor.presentation_allele_mode == "haplotype"
            and genotypes is not None):
        configured = set(predictor.alleles)
        allele_free_kinds = {
            canonical_kind(kind)
            for kind, info in predictor.kind_support().items()
            if info.get("mhc_dependence") == "none"
        }
        groups = {}
        for i, alleles in enumerate(genotypes):
            if row_contexts["peptides"][i] is not None:
                selected = tuple(dict.fromkeys(a for a in alleles if a in configured))
                groups.setdefault(selected, []).append(i)
        row_keys = [None] * len(genotypes)
        results_by_key = {}
        for genotype, indices in groups.items():
            subset = {
                field: [values[i] for i in indices] if isinstance(values, list) else values
                for field, values in row_contexts.items()}
            subset["alleles"] = None
            if genotype:
                keys, batch = _run_predictor_for_rows(predictor.for_genotype(genotype), subset)
            else:
                # Rows with blank or unconfigured alleles still receive
                # allele-independent outputs (e.g. processing/TAP), while all
                # MHC-dependent predictions are omitted so they yield NaN.
                keys, raw_batch = _run_predictor_for_rows(
                    predictor.for_genotype(predictor.alleles[:1]), subset)
                batch = {
                    key: PeptideResult(preds=tuple(
                        pred for pred in res.preds
                        if canonical_kind(pred.kind) in allele_free_kinds
                    ))
                    for key, res in raw_batch.items()
                }
            for i, key in zip(indices, keys, strict=True):
                row_keys[i] = None if key is None else (*key, genotype)
            for key, result in batch.items():
                results_by_key[(*key, genotype)] = result
        return row_keys, results_by_key

    accepted = _predict_accepted_params(predictor)
    use_flanks = (
        "n_flanks" in accepted
        and "c_flanks" in accepted
        and getattr(predictor, "uses_flanking_sequences", True)
        and (row_contexts["n_flanks"] is not None
             or row_contexts["c_flanks"] is not None)
    )
    use_refs = (
        "reference_peptides" in accepted
        and row_contexts["reference_peptides"] is not None
    )
    use_var_pos = (
        "variant_positions" in accepted
        and row_contexts["variant_positions"] is not None
    )
    use_abundances = (
        "abundances" in accepted
        and row_contexts["abundances"] is not None
    )
    use_alt_tpm = "alt_tpm" in accepted and row_contexts["alt_tpm"] is not None
    use_tcrs = (
        "tcrs" in accepted
        and row_contexts["tcrs"] is not None
    )

    peptides = row_contexts["peptides"]
    if use_tcrs and callable(getattr(predictor, "predict_pairs", None)):
        # predict() crosses every peptide with every receptor. Annotation
        # needs only the requested pairs, expanded over each row's alleles.
        alleles = row_contexts["alleles"] if "mhc" in accepted else None
        row_keys = []
        pairs = {}
        for i, (peptide, tcr) in enumerate(zip(peptides, row_contexts["tcrs"], strict=True)):
            if peptide is None or tcr is None or (alleles is not None and not alleles[i]):
                row_keys.append(None)
                continue
            key = (peptide, tcr)
            row_keys.append(key)
            if alleles is None:
                pairs[key] = key
            else:
                for allele in alleles[i]:
                    pairs[(*key, allele)] = key
        if not pairs:
            return row_keys, {}
        grouped = {}
        checked = aligned_peptide_results(
            (pair[0] for pair in pairs), predictor.predict_pairs(list(pairs)))
        for key, result in zip(pairs.values(), checked, strict=True):
            grouped.setdefault(key, []).append(result)
        # The per-row reducer below selects only alleles from that row.
        return row_keys, {key: PeptideResult.merge(*rows) for key, rows in grouped.items()}

    n_rows = len(peptides)
    n_flanks = row_contexts["n_flanks"] or ([""] * n_rows)
    c_flanks = row_contexts["c_flanks"] or ([""] * n_rows)
    refs = row_contexts["reference_peptides"] or ([None] * n_rows)
    var_pos = [variant_position(v) for v in row_contexts["variant_positions"]] if use_var_pos else []
    abundances = ([_normalize_optional_float(v) for v in row_contexts["abundances"]]
                  if use_abundances else [])
    alt_tpm = ([_normalize_optional_float(v) for v in row_contexts["alt_tpm"]]
               if use_alt_tpm else [])
    tcrs = row_contexts["tcrs"] or ([None] * n_rows)

    row_keys = []
    unique_inputs = {}
    for idx in range(n_rows):
        pep = peptides[idx]
        if pep is None:
            row_keys.append(None)
            continue
        if use_refs and refs[idx] is None:
            row_keys.append(None)
            continue
        if use_abundances and abundances[idx] is None:
            row_keys.append(None)
            continue
        if use_tcrs and tcrs[idx] is None:
            row_keys.append(None)
            continue

        key_parts = [pep]
        if use_flanks:
            key_parts.extend((n_flanks[idx], c_flanks[idx]))
        if use_refs:
            key_parts.append(refs[idx])
        if use_var_pos:
            key_parts.append(var_pos[idx])
        if use_abundances:
            key_parts.append(abundances[idx])
        if use_alt_tpm:
            key_parts.append(alt_tpm[idx])
        if use_tcrs:
            key_parts.append(tcrs[idx])
        key = tuple(key_parts)
        row_keys.append(key)
        if key not in unique_inputs:
            unique_inputs[key] = idx

    if not unique_inputs:
        return row_keys, {}

    unique_keys = list(unique_inputs)
    batch_indices = [unique_inputs[k] for k in unique_keys]
    call_peptides = [peptides[i] for i in batch_indices]
    call_kwargs = {}
    if use_flanks:
        call_kwargs["n_flanks"] = [n_flanks[i] for i in batch_indices]
        call_kwargs["c_flanks"] = [c_flanks[i] for i in batch_indices]
    if use_refs:
        call_kwargs["reference_peptides"] = [refs[i] for i in batch_indices]
    if use_var_pos:
        call_kwargs["variant_positions"] = [var_pos[i] for i in batch_indices]
    if use_abundances:
        call_kwargs["abundances"] = [abundances[i] for i in batch_indices]
    if use_alt_tpm:
        call_kwargs["alt_tpm"] = [alt_tpm[i] for i in batch_indices]
    if use_tcrs:
        call_kwargs["tcrs"] = [tcrs[i] for i in batch_indices]

    results = predictor.predict(call_peptides, **call_kwargs)
    if len(results) != len(unique_keys):
        raise ValueError(
            "%s.predict returned %d result(s) for %d unique input(s)"
            % (predictor.__class__.__name__, len(results), len(unique_keys)))
    checked = aligned_peptide_results(
        call_peptides, results,
        n_flanks=call_kwargs.get("n_flanks"), c_flanks=call_kwargs.get("c_flanks"))
    return row_keys, dict(zip(unique_keys, checked, strict=True))


def _index_result_for_spec(peptide_result, spec, allele_cache=None):
    """Extract allele-keyed and allele-free matching predictions for one row."""
    by_allele = {}
    field = spec.prediction_field
    cache = {} if allele_cache is None else allele_cache
    predictions = (peptide_result.processing_predictions() if spec.kind == Kind.antigen_processing
                   else peptide_result.filter(kind=spec.kind))
    for pred in predictions:
        value = getattr(pred, field)
        if value is None or not spec.matches_context(pred):
            continue
        allele = _normalize_allele_cached(pred.allele, cache) if pred.allele else ""
        existing = by_allele.get(allele)
        if existing is not None:
            if spec.kind is None and existing.kind != pred.kind:
                raise ValueError(
                    "Ambiguous %r field: predictor emits multiple kinds "
                    "(%s, %s) for peptide %r allele %r. Use a kind-specific "
                    "token (e.g. affinity, presentation, immunogenicity) "
                    "instead of %r."
                    % (spec.field, existing.kind, pred.kind,
                       pred.peptide, allele, spec.field))
            if existing.measurement_context != pred.measurement_context:
                raise ValueError(
                    "Ambiguous %r field: predictor emits multiple measurement "
                    "contexts for peptide %r allele %r"
                    % (spec.field, pred.peptide, allele))
            previous = getattr(existing, field)
            if previous != value:
                raise ValueError(
                    f"Conflicting {spec.field} values for peptide {pred.peptide!r}, "
                    f"allele {allele!r}: {previous!r} and {value!r}")
        by_allele[allele] = pred
    allele_free = by_allele.pop("", None)
    return by_allele, allele_free


def write_annotation(df, spec, row_keys, results_by_key, row_alleles, allele_cache=None):
    """Reduce one output field and write values and winning alleles in row order."""
    cache = {} if allele_cache is None else allele_cache
    indexed_by_key = {
        key: _index_result_for_spec(res, spec, cache)
        for key, res in results_by_key.items()
    }
    reducer = spec.direction_op()
    field = spec.prediction_field

    values = []
    best_alleles = []
    for i, row_key in enumerate(row_keys):
        if row_key is None or row_key not in indexed_by_key:
            values.append(float("nan"))
            best_alleles.append(None)
            continue
        by_allele, allele_free = indexed_by_key[row_key]
        if row_alleles is not None:
            candidates = [
                by_allele[a] for a in row_alleles[i] if a in by_allele
            ]
            if not candidates and allele_free is not None:
                candidates = [allele_free]
        else:
            if allele_free is not None:
                candidates = [allele_free]
            else:
                candidates = list(by_allele.values())
        if candidates:
            best = reducer(candidates, key=lambda p: getattr(p, field))
            values.append(getattr(best, field))
            best_alleles.append(
                _normalize_allele_cached(best.allele, cache) if best.allele else None)
        else:
            values.append(float("nan"))
            best_alleles.append(None)

    df[spec.output_column] = values
    if spec.add_best_allele and row_alleles is not None:
        # pandas 3 infers a string dtype and converts None to NaN unless
        # the documented object/None provenance contract is explicit.
        df[spec.resolved_best_allele_column()] = pd.Series(
            best_alleles, index=df.index, dtype=object)


def annotate_table(
        table,
        specs,
        peptide_column="peptide",
        allele_column=None,
        allele_sep=_DEFAULT_ALLELE_SEP,
        overwrite=False,
        *,
        n_flank_column=None,
        c_flank_column=None,
        reference_peptide_column=None,
        variant_position_column=None,
        abundance_column=None,
        alt_tpm_column=None,
        tcr_column=None):
    """Append predictor score columns to a DataFrame (``ColumnTransformer``-style).

    Each entry in ``specs`` may be an :class:`AnnotationSpec`, a bare built
    predictor instance (e.g. ``Calis()``, ``Pepsickle()``,
    ``ITCellCleavage("S").as_peptide_predictor(...)``), a predictor class
    (e.g. ``MHCflurry``, ``RandomBindingPredictor``), or a CLI spec string
    (e.g. ``"mhcflurry"``, ``"calis:imm"``).

    Optional context columns in ``table`` (``n_flank``, ``c_flank``,
    ``reference_peptide``, ``variant_position``, ``abundance`` /
    ``peptide_tpm`` / ``tpm``, ``alt_tpm``, ``tcr`` — or
    explicit column names) are routed automatically to predictors whose
    ``predict()`` method accepts them, while ignoring them for predictors that
    do not.

    Parameters
    ----------
    table : pandas.DataFrame
        Input table; returned unmodified with new columns appended to a copy.
    specs : sequence of AnnotationSpec, predictor, predictor class, or str
        Predictors or explicit column specifications to evaluate.
    peptide_column : str
        Column holding the peptide sequence for each row.
    allele_column : str, optional
        Column holding the row's allele(s). May contain several alleles per
        cell (see ``allele_sep``). If omitted, no best-allele provenance column
        is written.
    allele_sep : compiled regex
        Splits multiple alleles packed into one cell. Defaults to splitting on
        whitespace, commas, and semicolons.
    overwrite : bool
        If False (default), raise when an output column already exists.
    n_flank_column, c_flank_column : str, optional
        Flanking sequence columns. Defaults to ``"n_flank"`` / ``"c_flank"``
        when present in ``table``.
    reference_peptide_column : str, optional
        Wildtype reference peptide column for paired models (``NeoAgGBM``,
        ``NeoantigenFitness``, ``TESLAClassifier``). Defaults to
        ``"reference_peptide"`` when present in ``table``.
    variant_position_column : str, optional
        Optional 1-based variant position column for ``NeoAgGBM``. Defaults to
        ``"variant_position"`` when present in ``table``.
    abundance_column : str, optional
        Optional mRNA transcript abundance (linear TPM) column for
        ``TESLAClassifier``. Auto-detected in priority order from
        ``"abundance"``, ``"peptide_tpm"``, or ``"tpm"`` when present in
        ``table`` (never auto-detects steady-state MS proteomics
        ``"protein_abundance"``).
    alt_tpm_column : str, optional
        Optional variant-supporting RNA expression column (linear TPM) for
        ``Class1Presentation``. Defaults to ``"alt_tpm"`` when present in
        ``table``.
    tcr_column : str, optional
        Optional TCR column for peptide+TCR models (``NetTCR``, ``Tulip``).
        Defaults to ``"tcr"`` when present in ``table``.

    Returns
    -------
    pandas.DataFrame
        A copy of ``table`` with one numeric column per spec appended (plus a
        ``<output_column>_best_allele`` column when an allele column is given).
        Rows with no usable prediction get ``NaN`` (and ``None`` best allele).

    Notes
    -----
    Every allele in the table must be supported by each predictor;
    commandline predictors raise ``UnsupportedAllele`` at construction
    otherwise, matching mhctools' behavior elsewhere.
    """
    if not isinstance(table, pd.DataFrame):
        raise TypeError(
            "annotate_table expects a pandas DataFrame, got %s; use the "
            "predict-table CLI to read a file." % type(table).__name__)

    df = table.copy()

    expanded_specs = []
    for item in specs:
        expanded_specs.extend(specs_for_predictor(item))
    specs = expanded_specs

    # Fail fast on any output-column collision before running predictors:
    # against existing input columns (unless overwrite), and against columns
    # any other spec plans to write (always — two specs writing the same
    # column would silently clobber each other, which overwrite can't fix).
    planned_columns = set()
    for spec in specs:
        new_columns = [spec.output_column]
        if spec.add_best_allele and allele_column is not None:
            new_columns.append(spec.resolved_best_allele_column())
        for column in new_columns:
            if column in df.columns and not overwrite:
                raise ValueError(
                    "output column %r already exists; pass overwrite=True to "
                    "replace it" % column)
            if column in planned_columns:
                raise ValueError(
                    "output column %r is produced by more than one spec" % column)
            planned_columns.add(column)

    row_contexts = table_inputs(
        df, peptide_column, allele_column, allele_sep, n_flank_column, c_flank_column,
        reference_peptide_column, variant_position_column, abundance_column, tcr_column,
        alt_tpm_column=alt_tpm_column)
    row_alleles = row_contexts["alleles"]
    allele_cache = row_contexts["allele_cache"]
    union_alleles = sorted({a for alleles in row_alleles or () for a in alleles})

    # Share built predictor instances and prediction results across specs
    # pointing to the same factory, canonical CLI spec key, or predictor object
    # (e.g. `mhcflurry:aff:affinity` + `mhcflurry:rank:percentile_rank`), while
    # never collapsing distinct caller-constructed instances.
    built_by_factory = {}
    runs_by_predictor_id = {}
    for spec in specs:
        factory_key = getattr(spec.predictor, "_mhctools_spec_key", id(spec.predictor))
        if factory_key in built_by_factory:
            predictor = built_by_factory[factory_key][1]
        else:
            predictor = spec.build_predictor(union_alleles or None)
            built_by_factory[factory_key] = (spec.predictor, predictor)

        predictor_key = id(predictor)
        if predictor_key in runs_by_predictor_id:
            row_keys, results_by_key = runs_by_predictor_id[predictor_key][1]
        else:
            run_result = _run_predictor_for_rows(predictor, row_contexts)
            runs_by_predictor_id[predictor_key] = (predictor, run_result)
            row_keys, results_by_key = run_result

        write_annotation(df, spec, row_keys, results_by_key, row_alleles, allele_cache=allele_cache)

    return df
