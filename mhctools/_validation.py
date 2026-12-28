"""Small runtime checks for predictor inputs, independent of optional backends."""

from collections.abc import Callable, Hashable, Iterable, Sequence
from difflib import get_close_matches
import math
from numbers import Integral, Real
from typing import TypeVar

_K = TypeVar("_K", bound=Hashable)
_V = TypeVar("_V")


# Standard text markers exported for missing cells in CSV/TSV tables (R,
# pandas, spreadsheets). Intentionally case-sensitive for "NaN"/"nan" and
# omits uppercase "NAN"/"INF" so canonical 3-mer sequences ("NAN", "INF")
# are never confused with missing numeric sentinels.
MISSING_CSV_MARKERS = frozenset((
    "NaN", "nan", "NA", "N/A", "<NA>", "null", "NULL", "None", "#N/A",
))


def is_missing_csv_marker(value: object) -> bool:
    """Return True if a raw CSV cell string is a recognized missing marker."""
    return isinstance(value, str) and value.strip() in MISSING_CSV_MARKERS


def sequence_list(values: str | Iterable[str]) -> list[str]:
    """Materialize a batch without splitting a single sequence into characters."""
    return [values] if isinstance(values, str) else list(values)


def normalize_peptides(
    peptides: str | Iterable[str],
    *,
    name: str = "peptides",
) -> list[str]:
    """Materialize and uppercase string peptide inputs without stringifying non-strings.

    Rejects ``None``, floats (including ``NaN``/``Inf``), and structured objects
    such as :class:`~mhctools.PeptideInput` with ``TypeError`` instead of
    silently converting them via ``str()``.
    """
    items = sequence_list(peptides)
    require_items(items, str, name)
    return [item.strip().upper() for item in items]


def normalize_flanks(
    flanks: str | Iterable[str] | None,
    count: int,
    *,
    name: str = "flanks",
) -> list[str] | None:
    """Materialize, type-check, length-check, and uppercase optional flank strings."""
    if flanks is None:
        return None
    items = sequence_list(flanks)
    require_items(items, str, name)
    if len(items) != count:
        raise ValueError(
            f"{name} must have one entry per peptide, got {len(items)} "
            f"flank(s) for {count} peptide(s)")
    return [item.strip().upper() for item in items]


def validate_flank_length(value: object, *, name: str = "flank_length") -> int:
    """Validate a nonnegative integer flank length (rejecting ``bool``)."""
    if isinstance(value, bool) or not isinstance(value, Integral) or value < 0:
        raise ValueError(f"{name} must be a non-negative integer, got {value!r}")
    return int(value)


def validate_timeout(
    value: object,
    *,
    name: str = "timeout",
    allow_none: bool = False,
) -> float | None:
    """Validate a finite positive timeout in seconds."""
    if value is None and allow_none:
        return None
    if isinstance(value, bool) or not isinstance(value, Real):
        raise ValueError(
            f"{name} must be a finite positive number (greater than zero), got {value!r}")
    numeric = float(value)
    if not math.isfinite(numeric) or numeric <= 0.0:
        raise ValueError(
            f"{name} must be a finite positive number (greater than zero), got {value!r}")
    return numeric


def scan_lengths(lengths) -> list[int]:
    """Validate a materialized or one-shot scan request in caller order."""
    values = [lengths] if isinstance(lengths, Integral) else list(lengths)
    if not values or any(
            isinstance(n, bool) or not isinstance(n, Integral) or n <= 0 for n in values):
        raise ValueError("peptide_lengths must be a non-empty list of positive ints")
    return [int(n) for n in values]


def require_type(value: object, expected_type: type, name: str) -> None:
    """Reject a wrong type with a short, argument-specific error."""
    if not isinstance(value, expected_type):
        raise TypeError(
            f"{name} must be {expected_type.__name__}, "
            f"got {type(value).__name__}")


def require_items(values: Sequence, expected_type: type, name: str) -> None:
    """Validate materialized inputs in one pass, retaining the failing index."""
    for index, value in enumerate(values):
        require_type(value, expected_type, f"{name}: element at index {index}")


def split_allele_inputs(
    alleles: str | Iterable[str] | None,
    *,
    name: str = "MHC alleles",
) -> list[str]:
    """Normalize single, comma-separated, or iterable allele inputs to a list of str.

    Splits comma-separated allele strings consistently across predictors while
    rejecting non-string items with ``TypeError``.
    """
    if alleles is None:
        return []
    if isinstance(alleles, str):
        return [token.strip() for token in alleles.split(",") if token.strip()]
    items = list(alleles)
    require_items(items, str, name)
    return items


def normalize_pair_inputs(
    peptides: str | Iterable,
    alleles: str | Iterable[str] | None = None,
) -> tuple[list[str], list[str]]:
    """Parse ``[(peptide, allele), ...]`` or parallel ``(peptides, alleles)`` sequences."""
    if alleles is None:
        pairs = list(peptides)
        raw_peptides = []
        allele_list = []
        for pair in pairs:
            try:
                peptide, allele = pair
            except (TypeError, ValueError) as err:
                raise ValueError(
                    "Expected (peptide, allele) pairs, got %r" % (pair,)) from err
            raw_peptides.append(peptide)
            allele_list.append(allele)
        peptide_list = normalize_peptides(raw_peptides)
    else:
        peptide_list = normalize_peptides(peptides)
        allele_list = [alleles] if isinstance(alleles, str) else list(alleles)
        if len(peptide_list) != len(allele_list):
            raise ValueError(
                "peptides length %d != alleles length %d"
                % (len(peptide_list), len(allele_list)))
    require_items(allele_list, str, "alleles")
    return peptide_list, allele_list


def deduplicate_batch(
    keys: Sequence[_K],
    score_fn: Callable[[list[_K]], Sequence[_V]],
) -> list[_V]:
    """Evaluate ``score_fn`` once per unique key and expand results back in input order."""
    if not keys:
        return []
    unique_keys = list(dict.fromkeys(keys))
    unique_results = list(score_fn(unique_keys))
    if len(unique_results) != len(unique_keys):
        raise ValueError(
            "Batch scoring function returned %d result(s) for %d unique input(s)"
            % (len(unique_results), len(unique_keys)))
    by_key = dict(zip(unique_keys, unique_results, strict=True))
    return [by_key[key] for key in keys]


def suggest_choices(
    value: str,
    choices: Iterable[str],
    *,
    limit: int = 3,
    cutoff: float = 0.6,
) -> list[str]:
    """Return case-insensitive close matches from ``choices`` for a mistyped token."""
    raw = str(value).strip()
    if not raw:
        return []
    by_lower: dict[str, str] = {}
    for choice in choices:
        by_lower.setdefault(choice.casefold(), choice)
    matches = get_close_matches(raw.casefold(), list(by_lower), n=limit, cutoff=cutoff)
    return [by_lower[m] for m in matches]


def unknown_choice_message(
    kind: str,
    value: object,
    choices: Iterable[str],
    *,
    choices_label: str = "Available",
) -> str:
    """Format an unknown-option error with optional close-match suggestions."""
    ordered = sorted(dict.fromkeys(str(c) for c in choices))
    suggestions = (
        suggest_choices(value, ordered)
        if isinstance(value, str)
        else []
    )
    hint = f" Did you mean {', '.join(suggestions)}?" if suggestions else ""
    return f"Unknown {kind} {value!r}.{hint} {choices_label}: {', '.join(ordered)}"
