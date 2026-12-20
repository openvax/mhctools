# Copyright (c) 2026 Mount Sinai School of Medicine
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0

"""Bounded capability checks for optional predictor integrations.

Artifact discovery, process launch, and reproduced inference are deliberately
separate claims. In particular, a checkout or executable being present never
implies that its dependencies work or that it can reproduce a prediction.
"""

from dataclasses import asdict, dataclass, replace
from importlib import import_module
import json
import math
import os
import subprocess
import sys
import time
from typing import Optional

from .artifacts import ArtifactStatus, artifact_status, list_artifacts
from .optional_backend import ModelIdentity, probe_executable
from .process_helpers import resolve_sidecar_python


from .capabilities import CAPABILITY_LEVELS as CAPABILITY_LEVELS


@dataclass(frozen=True)
class IntegrationStatus(ModelIdentity):
    """Observed capability of one predictor integration.

    ``None`` means a capability was not established; it is distinct from a
    probe that ran and returned ``False``.
    """

    name: str
    located: bool
    runnable: Optional[bool]
    reproduced: Optional[bool]
    capability: str
    path: str
    detail: str

    def to_dict(self):
        """Return a JSON-serializable representation."""
        return asdict(self)

    def meets(self, level):
        """Return whether this record establishes *level*."""
        if level not in CAPABILITY_LEVELS:
            raise ValueError("Unknown capability level %r" % level)
        return getattr(self, level) is True


@dataclass(frozen=True)
class _ProbeResult:
    runnable: bool
    reproduced: Optional[bool]
    detail: str
    identity: ModelIdentity | None = None


_EXECUTABLE_ARGS = {
    "smm": ("method",),
    "mixmhc2pred": ("-h",),
    "mixmhcpred": ("--help",),
    "netmhc": ("-h",),
    "netmhccons": ("-h",),
    "netmhciipan": ("-h",),
    "netmhcpan": ("-h",),
    "netmhcstabpan": ("-h",),
    "prime": ("-h",),
}

# Import predictor modules only when their runtime is actually requested.
_SIDECAR_PROBES = {
    "deeptap": ("deeptap_runtime_available", "DEEPTAP_PYTHON"),
    "tlimmuno2": ("tlimmuno2_runtime_available", "TLIMMUNO2_PYTHON"),
    "mixtcrpred": ("mixtcrpred_runtime_available", "MIXTCRPRED_PYTHON"),
}

# Files can be located for these integrations, but no bounded runtime probe
# has been implemented. Keep that gap explicit when adding a new artifact.
_NO_RUNTIME_PROBE = {
    "bigmhc": "BigMHC model import and runtime compatibility are not probed",
    "caphla": "CapHLA model import and runtime compatibility are not probed",
    "cleavenet": "CleaveNet's isolated TensorFlow runtime is not probed",
    "eramer": "ERAMER workbook loading is not probed",
    "netcleave": "NetCleave's isolated Keras runtime is not probed",
    "nettcr": "NetTCR's TFLite runtime and model loading are not probed",
    "phagescout": "PhageScout profile loading is not probed",
    "tulip": "TULIP's isolated transformer runtime is not probed",
}

_LAUNCH_FAILURE_PATTERNS = (
    "no binaries found",
    "cannot execute binary file",
    "Exec format error",
    "Bad CPU type",
)


def _capability(located, runnable, reproduced):
    if reproduced is True:
        return "reproduced"
    if runnable is True:
        return "runnable"
    if located:
        return "located"
    return "missing"


def _probe_command(path, args, timeout):
    result = probe_executable(
        path,
        args=args,
        timeout=timeout,
        failure_patterns=_LAUNCH_FAILURE_PATTERNS,
    )
    return _ProbeResult(
        runnable=result.runnable,
        reproduced=None,
        detail=result.reason,
    )


def _probe_python_import(module_name, timeout, python_executable=None):
    python_executable = python_executable or sys.executable
    try:
        completed = subprocess.run(
            [python_executable, "-c", "import %s" % module_name],
            capture_output=True,
            text=True,
            timeout=timeout,
        )
    except (OSError, subprocess.TimeoutExpired) as error:
        return _ProbeResult(False, None, "import probe failed: %s" % error)
    if completed.returncode:
        diagnostic = (completed.stderr or completed.stdout).strip()[-500:]
        return _ProbeResult(
            False, None, "import probe exited with code %d: %s" % (
                completed.returncode, diagnostic or "no diagnostic output"))
    return _ProbeResult(True, None, "package import probe succeeded in %s" % python_executable)


def _probe_sidecar(name, timeout):
    function_name, variable = _SIDECAR_PROBES[name]
    try:
        python = resolve_sidecar_python(environment_variable=variable)
        probe = getattr(import_module("." + name, __package__), function_name)
        runnable = probe(python, timeout=timeout)
    except (ImportError, OSError, RuntimeError, ValueError) as error:
        return _ProbeResult(False, None, "%s runtime check failed: %s" % (name, error))
    detail = (
        "%s dependency compatibility check succeeded in %s; inference not tested"
        % (name, python) if runnable else
        "%s dependency compatibility check failed or timed out after %ss in %s; "
        "check the interpreter's dependencies and %s"
        % (name, timeout, python, variable))
    return _ProbeResult(runnable, None, detail)


def _probe_pepsickle(timeout):
    from .pepsickle import _pepsickle_identity, resolve_pepsickle_python
    try:
        # In-vitro-2 shares the epitope interpreter. The original GB model may
        # use a different environment; neither check may silently use the host.
        runtimes = {}
        for family in ("epitope", "in-vitro"):
            runtimes.setdefault(resolve_pepsickle_python(family) or sys.executable, family)
    except (OSError, RuntimeError) as error:
        return _ProbeResult(False, None, str(error))
    deadline = time.monotonic() + timeout
    identity = None
    for python, family in runtimes.items():
        remaining = deadline - time.monotonic()
        if remaining <= 0:
            return _ProbeResult(False, None, "Pepsickle runtime checks timed out")
        try:
            assets = _pepsickle_identity(False, family, python, remaining, operation="inventory")
        except RuntimeError as error:
            return _ProbeResult(False, None, "%s: %s" % (python, error), identity)
        if family == "epitope":
            identity = ModelIdentity(
                software_version=assets["package_version"],
                model_name="pepsickle-in-vivo-all-mammal",
                weights_sha256=assets["weights_sha256"])
    return _ProbeResult(
        True, None, "Pepsickle package imports succeeded in %s; inference not tested"
        % ", ".join(runtimes), identity)


def _probe_calis():
    try:
        from .calis import Calis
        score = Calis().predict(["GILGFVFTL"])[0].preds[0].score
    except Exception as error:  # report optional integration failures verbatim
        return _ProbeResult(False, False, "reference inference failed: %s" % error)
    expected = 0.30484
    reproduced = math.isclose(score, expected, abs_tol=1e-5)
    detail = (
        "reproduced canonical IEDB score %.5f" % expected
        if reproduced else
        "inference ran but score %.8g did not match reference %.5f"
        % (score, expected)
    )
    return _ProbeResult(True, reproduced, detail)


def _probe_netchop(status):
    # IEDB's public NetChop example and its recorded 3.1 Cterm score. Running
    # this tiny fixture is the only reliable launch probe because netChop has
    # no side-effect-free help/version mode.
    sequence = (
        "MSLLTEVETPIRNEWGCRCNDSSDPLVVAASIIGIVHLILWIIDRLFSKSIYRIFKHGL"
        "KRGPSTEGVPESMREEYREEQQNAVDADDGHFVSIELE"
    )
    try:
        from .netchop import NetChop
        options = {}
        if status.manager == "mhctools":
            options["netchop_dir"] = os.path.dirname(os.path.dirname(status.path))
        scores = NetChop(model_variant=0, **options).cleavage_probs(sequence)
    except Exception as error:  # report optional integration failures verbatim
        return _ProbeResult(False, False, "reference inference failed: %s" % error)
    expected = 0.976629
    reproduced = (
        len(scores) == len(sequence)
        and math.isclose(scores[95], expected, abs_tol=5e-7)
    )
    detail = (
        "reproduced NetChop 3.1 Cterm reference score %.6f" % expected
        if reproduced else
        "inference ran but did not reproduce the NetChop 3.1 Cterm reference"
    )
    return _ProbeResult(True, reproduced, detail)


def _probe_weirdo(timeout):
    code = """
import json
from mhctools import WEIRDO
from weirdo import get_model_manifest
manifest = get_model_manifest()
smoke = manifest['smoke']
prediction = WEIRDO().predict([smoke['peptide']])[0].preds[0]
expected = 1 - smoke['category_values'][manifest['categories'].index('human')]
print(json.dumps({'score': prediction.score, 'expected': expected, 'atol': smoke['atol']}))
"""
    try:
        result = subprocess.run(
            [sys.executable, "-c", code], capture_output=True, text=True,
            timeout=timeout, check=True,
        )
        record = json.loads(result.stdout)
        reproduced = math.isclose(record["score"], record["expected"],
                                  rel_tol=0, abs_tol=record["atol"])
    except (OSError, subprocess.SubprocessError, ValueError, KeyError) as error:
        diagnostic = getattr(error, "stderr", None) or str(error)
        return _ProbeResult(False, False, "WEIRDO reference inference failed: %s" % diagnostic[-500:])
    return _ProbeResult(True, reproduced,
                        "WEIRDO released reference score %s" % ("reproduced" if reproduced else "did not match"))


def _probe_deepimmuno(path):
    try:
        from .deepimmuno import DeepImmuno
        score = DeepImmuno(
            alleles=["HLA-A*02:01"], deepimmuno_home=path
        ).predict(["GILGFVFTL"])[0].preds[0].score
    except Exception as error:  # report optional integration failures verbatim
        return _ProbeResult(
            False, False, "native DeepImmuno reference inference failed: %s" % error)
    expected = 0.887171
    reproduced = math.isclose(score, expected, abs_tol=1e-4)
    detail = (
        "reproduced DeepImmuno reference score %.6f natively in NumPy" % expected
        if reproduced else
        "inference ran but score %.8g did not match reference %.6f"
        % (score, expected)
    )
    return _ProbeResult(True, reproduced, detail)


def _run_probe(status, timeout):
    if status.name in _SIDECAR_PROBES:
        return _probe_sidecar(status.name, timeout)
    if status.name == "deepimmuno":
        return _probe_deepimmuno(status.path)
    if status.name == "weirdo":
        return _probe_weirdo(timeout)
    if status.name == "calis":
        return _probe_calis()
    if status.name == "netchop":
        return _probe_netchop(status)
    if status.name in _EXECUTABLE_ARGS:
        deadline = time.monotonic() + timeout
        result = _probe_command(
            status.path, _EXECUTABLE_ARGS[status.name], timeout)
        remaining = deadline - time.monotonic()
        if status.name == "netmhcpan" and result.runnable and remaining > 0:
            from .netmhc_pan import probe_netmhcpan_version
            try:
                version = probe_netmhcpan_version(status.path, remaining)
            except (OSError, subprocess.TimeoutExpired) as error:
                return _ProbeResult(True, None, "Launch succeeded, version probe failed: %s" % error)
            if version:
                return _ProbeResult(True, None, result.detail, ModelIdentity(
                    software_version=version, model_name=status.name))
        return result
    if status.name in ("mhcflurry", "mhcflurry-affinity"):
        return _probe_python_import("mhcflurry", timeout)
    if status.name == "pepsickle":
        return _probe_pepsickle(timeout)
    return None


def integration_status(name, check="runnable", data_dir=None, timeout=10):
    """Report located, runnable, and reproduced state for one integration.

    Parameters
    ----------
    name : str or ArtifactStatus
        Artifact name or the result of file discovery.
    check : {"located", "runnable", "reproduced"}
        Highest capability to attempt. Reproduction probes are intentionally
        sparse and reference-backed; unsupported checks remain ``None``.
    data_dir : path-like, optional
        Override the mhctools-managed artifact directory.
    timeout : float
        Bound for command launch and import probes.
    """
    if check not in CAPABILITY_LEVELS:
        raise ValueError(
            "check must be one of %s, got %r" % (CAPABILITY_LEVELS, check))
    if timeout <= 0:
        raise ValueError("timeout must be greater than zero")
    status = name if isinstance(name, ArtifactStatus) else artifact_status(name, data_dir=data_dir)
    fallback = ""
    if status.name == "mhcflurry-affinity" and status.status == "missing":
        from mhcflurry import downloads
        # Match the wrapper's fallback only when the native default resolver
        # signals absence. Existing but incomplete bundles still fail.
        try:
            downloads.get_default_class1_models_dir()
        except OSError:
            pass  # Missing explicit override, which the wrapper will reject.
        except RuntimeError:
            if not os.environ.get("MHCFLURRY_DEFAULT_CLASS1_MODELS"):
                presentation = artifact_status("mhcflurry")
                if presentation.status == "ready":
                    status = replace(presentation, name=status.name)
                    fallback = "Using the affinity model from the MHCflurry presentation bundle. "
    identity = status
    located = status.status == "ready"
    runnable = None
    reproduced = None
    detail = status.detail
    if not located and status.status != "configured":
        if check != "located":
            runnable = False
        if check == "reproduced":
            reproduced = False
    elif check != "located":
        result = _run_probe(status, timeout)
        if result is None:
            detail = (
                "No bounded runtime probe is registered; files are located "
                "but execution has not been established")
            if status.name in _NO_RUNTIME_PROBE:
                detail += ". " + _NO_RUNTIME_PROBE[status.name]
        else:
            runnable = result.runnable
            if result.identity is not None:
                identity = result.identity
            located = located or runnable is True
            detail = result.detail
            if check == "reproduced" or result.reproduced is not None:
                reproduced = result.reproduced
    return IntegrationStatus(
        name=status.name,
        located=located,
        runnable=runnable,
        reproduced=reproduced,
        capability=_capability(located, runnable, reproduced),
        path=status.path if located else "",
        detail=fallback + detail,
        **identity.identity_fields(),
    )


def list_integrations(
        names=None, check="runnable", data_dir=None, timeout=10):
    """Return capability reports for known or selected integrations."""
    statuses = list_artifacts(names, data_dir=data_dir)
    return [
        integration_status(
            status, check=check, timeout=timeout)
        for status in statuses
    ]
