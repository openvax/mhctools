"""Small runtime checks for predictor inputs, independent of optional backends."""

from collections.abc import Iterable, Sequence
from numbers import Integral


def sequence_list(values: str | Iterable[str]) -> list[str]:
    """Materialize a batch without splitting a single sequence into characters."""
    return [values] if isinstance(values, str) else list(values)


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
