"""Shared formatting and error boundaries for command-line entry points."""

import json
import os
from pathlib import Path
import re
from subprocess import SubprocessError
import sys


CLI_ERROR_TYPES = (
    ImportError,
    KeyError,
    OSError,
    RuntimeError,
    SubprocessError,
    SystemError,
    TypeError,
    ValueError,
)

_MISSING_MODULE_RE = re.compile(r"No module named ['\"]([^'\"]+)['\"]")

# Map CLI predictor names (or prefixes) to the optional Python packages and
# artifact names whose absence explains a ModuleNotFoundError during execution.
_PREDICTOR_BACKEND_HINTS = {
    "bigmhc": ("bigmhc", ("bigmhc", "torch")),
    "bigmhc-el": ("bigmhc", ("bigmhc", "torch")),
    "bigmhc-im": ("bigmhc", ("bigmhc", "torch")),
    "caphla": ("caphla", ("caphla", "torch")),
    "caphla-ba": ("caphla", ("caphla", "torch")),
    "caphla-el": ("caphla", ("caphla", "torch")),
    "mhcflurry": ("mhcflurry", ("mhcflurry", "torch", "tensorflow")),
    "mhcflurry-affinity": ("mhcflurry", ("mhcflurry", "torch", "tensorflow")),
    "mhcflurry-processing": ("mhcflurry", ("mhcflurry", "torch", "tensorflow")),
    "class1-presentation": ("mhcflurry", ("mhcflurry", "torch", "tensorflow")),
    "class1-processing": ("mhcflurry", ("mhcflurry", "pepsickle", "torch", "tensorflow")),
    "pepsickle": ("pepsickle", ("pepsickle", "torch")),
    "eramer": ("eramer", ("openpyxl",)),
    "netcleave": ("netcleave", ("tensorflow", "keras", "sklearn", "Bio")),
    "netcleave-i": ("netcleave", ("tensorflow", "keras", "sklearn", "Bio")),
    "netcleave-ii": ("netcleave", ("tensorflow", "keras", "sklearn", "Bio")),
    "deeptap": ("deeptap", ("torch",)),
    "deepimmuno": ("deepimmuno", ("tensorflow", "tf_keras")),
    "tlimmuno2": ("tlimmuno2", ("tensorflow", "tf_keras")),
    "mixmhcpred": ("mixmhcpred", ("pandas",)),
    "prime": ("prime", ("pandas",)),
    "mixtcrpred": ("mixtcrpred", ("torch", "pytorch_lightning")),
    "nettcr": ("nettcr", ("torch",)),
    "tulip": ("tulip", ("torch", "transformers")),
    "peptiverse": ("peptiverse", ("torch", "transformers", "lightgbm")),
    "peptiverse-cpp": ("peptiverse", ("torch", "transformers", "lightgbm")),
    "plifepred2": ("plifepred2", ("sklearn", "lightgbm")),
    "mhcprime": ("mhcprime", ("torch",)),
    "hlaiipred": ("hlaiipred", ("torch",)),
    "prepibind": ("prepibind", ("torch", "esm")),
    "prepibind-ms": ("prepibind", ("torch", "esm")),
    "prepibind-ic50-500": ("prepibind", ("torch", "esm")),
    "prepibind-ic50-1000": ("prepibind", ("torch", "esm")),
}


def silence_closed_stdout():
    """Prevent Python's shutdown flush from reporting a second broken pipe."""
    try:
        stdout_fd = sys.stdout.fileno()
        devnull_fd = os.open(os.devnull, os.O_WRONLY)
        try:
            os.dup2(devnull_fd, stdout_fd)
        finally:
            os.close(devnull_fd)
    except (AttributeError, OSError, ValueError):
        pass


def cli_error_message(error):
    """Return a user-facing message without Python API-only wording."""
    if isinstance(error, KeyError) and error.args:
        message = str(error.args[0])
    else:
        message = str(error)
    return message.replace(
        "pass overwrite=True", "pass --overwrite").replace(
        " (or accept_license=True)", "")


def run_cli_boundary(parser, fn, *, error_formatter=cli_error_message):
    """Execute a CLI body, treating closed pipes as exit 0 and expected errors as usage."""
    try:
        return fn()
    except BrokenPipeError:
        silence_closed_stdout()
        return 0
    except CLI_ERROR_TYPES as error:
        parser.error(error_formatter(error))


def read_json_object(path, *, label="input"):
    """Load JSON from *path* and require a top-level JSON object (dict)."""
    data = json.loads(Path(path).read_text(encoding="utf-8"))
    if not isinstance(data, dict):
        raise ValueError(
            f"{label} must be a JSON object, got {type(data).__name__}")
    return data


def _missing_module_root(error):
    name = getattr(error, "name", None)
    if name:
        return str(name).split(".", 1)[0]
    match = _MISSING_MODULE_RE.search(str(error))
    if match:
        return match.group(1).split(".", 1)[0]
    return None


def predictor_error_message(error, predictor_specs):
    """Add artifact inventory guidance only when the missing module matches a predictor."""
    if isinstance(error, ModuleNotFoundError):
        from ..artifacts import artifact_status

        missing_root = _missing_module_root(error)
        for raw_spec in predictor_specs:
            name = raw_spec.split(":", 1)[0].strip().lower()
            artifact_name, expected_modules = _PREDICTOR_BACKEND_HINTS.get(
                name, (name, (name,)))
            if missing_root is not None and missing_root not in expected_modules and missing_root != artifact_name:
                continue
            try:
                status = artifact_status(artifact_name)
            except ValueError:
                continue
            if status.status != "ready" and status.detail:
                return status.detail
    return cli_error_message(error)

