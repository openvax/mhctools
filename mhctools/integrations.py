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
import shlex
import subprocess
import sys
import time
from typing import Optional

from .artifacts import ArtifactStatus, artifact_status, list_artifacts
from .optional_backend import ModelIdentity, probe_executable
from .process_helpers import python_import_error, resolve_sidecar_python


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
    reference_sha256: str = ""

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
    "mixmhc2pred": (),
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
    "deepmhciipro": ("deepmhciipro_runtime_error", "DEEPMHCIIPRO_PYTHON"),
    "peptiverse": ("peptiverse_runtime_error", "PEPTIVERSE_PYTHON"),
    "peptiverse-cpp": ("peptiverse_cpp_runtime_error", "PEPTIVERSE_PYTHON"),
    "plifepred2": ("plifepred2_runtime_error", "PLIFEPRED2_PYTHON"),
    "deeptap": ("deeptap_runtime_error", "DEEPTAP_PYTHON"),
    "tlimmuno2": ("tlimmuno2_runtime_error", "TLIMMUNO2_PYTHON"),
    "mixtcrpred": ("mixtcrpred_runtime_error", "MIXTCRPRED_PYTHON"),
}

# Files can be located for these integrations, but no bounded runtime probe
# has been implemented. Keep that gap explicit when adding a new artifact.
_NO_RUNTIME_PROBE = {
    "aegis": "AEGIS PyTorch model loading is not probed automatically",
    "bigmhc": "BigMHC model import and runtime compatibility are not probed",
    "caphla": "CapHLA model import and runtime compatibility are not probed",
    "cleavenet": "CleaveNet's isolated TensorFlow runtime is not probed",
    "eramer": "ERAMER workbook loading is not probed",
    "graph-pmhc": "Graph-pMHC PyTorch model loading is not probed automatically",
    "hlapollo": "HLApollo binary (Nuitka onefile unpack) and Docker runtime are not probed automatically",
    "netcleave": "NetCleave's isolated Keras runtime is not probed",
    "nettcr": "NetTCR's TFLite runtime and model loading are not probed",
    "phagescout": "PhageScout profile loading is not probed",
    "spearmint": "SPEARMINT PyTorch model loading is not probed automatically",
    "spearmint-stage2": "SPEARMINT Stage 2 PyTorch model loading is not probed automatically",
    "tlstab": "TLStab PyTorch model loading is not probed automatically",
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


def mixmhc2pred_usage(returncode, output):
    """Recognize the upstream parser's no-argument response (exit(-5) on POSIX)."""
    return (
        returncode == 251
        and "ArgumentParser error: too few required arguments passed to " in output
        and "Usage: " in output
        and "--input INPUT --output OUTPUT --alleles ALLELES" in output
        and "--no_context" in output)


def _probe_command(status, timeout):
    path = status.path
    args = _EXECUTABLE_ARGS[status.name]
    result = probe_executable(
        path,
        args=args,
        timeout=timeout,
        failure_patterns=_LAUNCH_FAILURE_PATTERNS,
        usage_response=mixmhc2pred_usage if status.name == "mixmhc2pred" else None,
    )
    detail = result.reason
    if not result.runnable:
        detail += f". Run `{shlex.join([path, *args])}` directly to inspect the launcher output."
        if any(pattern.lower() in result.reason.lower() for pattern in _LAUNCH_FAILURE_PATTERNS):
            detail += " Check that the distribution includes binaries for this operating system and CPU."
    return _ProbeResult(result.runnable, None, detail)


def _probe_python(name, timeout):
    variable = ""
    try:
        if name in _SIDECAR_PROBES:
            function_name, variable = _SIDECAR_PROBES[name]
            python = resolve_sidecar_python(environment_variable=variable)
            probe = getattr(import_module("." + name.replace("-", "_"), __package__), function_name)
            failure = probe(python, timeout=timeout)
        else:
            python = sys.executable
            failure = python_import_error(python, ["mhcflurry"], timeout=timeout)
    except (ImportError, OSError, RuntimeError, ValueError) as error:
        hint = f" Set {variable} to a compatible Python executable." if variable else ""
        return _ProbeResult(False, None, f"{name} runtime check failed: {error}.{hint}")
    if failure is None:
        return _ProbeResult(True, None, f"{name} dependencies loaded in {python}. Inference was not tested.")
    detail = f"{name} dependency check failed in {python}. {failure.rstrip('.')}."
    if variable:
        detail += f" Verify {variable} selects the intended interpreter."
    detail += f" Check dependencies with `{shlex.join([python, '-m', 'pip', 'check'])}`."
    return _ProbeResult(False, None, detail)


def _probe_pepsickle(timeout):
    from .pepsickle import (
        PEPSICKLE_DEFAULT_MODEL, _pepsickle_identity,
        resolve_pepsickle_human_only, resolve_pepsickle_python,
    )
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
            return _ProbeResult(False, None, f"Pepsickle checks timed out before checking {python}. "
                                "Retry with a longer --timeout.", identity)
        try:
            assets = _pepsickle_identity(
                resolve_pepsickle_human_only(family), family, python, remaining, operation="inventory")
        except RuntimeError as error:
            variable = "PEPSICKLE_GB_PYTHON" if family == "in-vitro" else "PEPSICKLE_PYTHON"
            source = variable if os.getenv(variable) else "current Python"
            return _ProbeResult(False, None, f"{source} ({python}): {error}", identity)
        if family == "epitope":
            identity = ModelIdentity(
                software_version=assets["package_version"],
                model_name=PEPSICKLE_DEFAULT_MODEL,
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


def probe_repitope(status, timeout):
    """Probe only the runtime selected for an already validated local data source."""
    from .repitope import (
        DEFAULT_DOCKER_IMAGE, REPITOPE_DOCKER_IMAGE_ENV, REPITOPE_RSCRIPT_ENV,
        repitope_runtime_available,
    )
    if status.model_name == "table":
        return _ProbeResult(True, None, "Validated local CSV for precomputed lookup only.")
    available, detail = repitope_runtime_available(
        status.model_name, timeout=timeout,
        docker_image=os.getenv(REPITOPE_DOCKER_IMAGE_ENV, DEFAULT_DOCKER_IMAGE).strip(),
        rscript_executable=os.getenv(REPITOPE_RSCRIPT_ENV) or "Rscript")
    if not available:
        if status.model_name == "rscript":
            detail += ". Set REPITOPE_RSCRIPT to Rscript with the Repitope package installed."
        else:
            detail += ". Check Docker and set REPITOPE_DOCKER_IMAGE to a local Repitope image."
    else:
        detail += ". Data files were located. Inference was not tested."
    return _ProbeResult(available, None, detail)


def probe_native_model(status):
    """Load packaged models or run a bounded alignment control after reference verification."""
    try:
        if status.name == "itcell":
            from .itcell_cleavage import ITCELL_MODELS, ITCellCleavage
            for options in ITCELL_MODELS.values():
                ITCellCleavage(**options)
            return _ProbeResult(True, None, f"Loaded all {len(ITCELL_MODELS)} ITCell profiles")
        if status.name == "neoag-gbm":
            from .neoag_gbm import load_neoag_gbm_model
            model = load_neoag_gbm_model()
            return _ProbeResult(True, None, f"Loaded {model['n_trees']} NeoAgGBM trees")
        from .foreignness import IEDBForeignness, SelfDissimilarity
        # Building a full human proteome index would make discovery unbounded.
        control = "GILGFVFTL"
        predictor = (IEDBForeignness(reference_peptides=[control]) if status.name == "iedb-foreignness"
                     else SelfDissimilarity(reference_proteome=[control]))
        score = predictor.score_peptide(control)
        return _ProbeResult(math.isfinite(score), None,
                            "Verified the selected reference and ran a single-sequence alignment "
                            "control. The full reference was not indexed.")
    except (ImportError, OSError, RuntimeError, ValueError, KeyError) as error:
        return _ProbeResult(False, None, f"Failed to load {status.name} ({error}). Check mhctools ls.")


# CPU predictions measured with the pinned authors' inference entry points.
# Compare native scores, never percentile ranks or benchmark accuracy.
CHECKPOINT_CONTROLS = {
    "mhcprime": ("AAGIGILTV", "HLA-A*02:01", -86.08187866),
    "hlaiipred": ("PVSKMRMATPLLMQA", "HLA-DRB1*01:01", 0.27182943),
    "prepibind": ("PVSKMRMATPLLMQA", "HLA-DRB1*01:01", 0.88927253),
}


def probe_checkpoint(status, timeout, data_dir):
    """Check a real CPU control through the same offline batch path as prediction."""
    # A weights-only installation has no verified inference source. Preserve
    # its actionable fetch instructions before validating the control allele.
    if not status.software_version:
        return _ProbeResult(False, False, status.detail)
    from .checkpoint_models import HLAIIPred, MHCPrime, PREpiBind, run_checkpoint
    peptide, allele, expected = CHECKPOINT_CONTROLS[status.name]
    cls = {"mhcprime": MHCPrime, "hlaiipred": HLAIIPred, "prepibind": PREpiBind}[status.name]
    try:
        predictor = cls(allele, data_dir=data_dir)
        native = predictor.allele(allele)[1]
        [(score, _)] = run_checkpoint(
            status, [(peptide, native)], predictor.checkpoint, timeout=timeout, data_dir=data_dir)
    except (OSError, ValueError, RuntimeError) as error:
        message = str(error)
        if "timed out" in message:
            message += " Try --timeout 120 for a cold CPU runtime."
        return _ProbeResult(False, False, message)
    match = math.isclose(score, expected, rel_tol=1e-5, abs_tol=1e-5)
    detail = (f"Reproduced {predictor.prediction_method_name} control ({score:.7g})" if match
              else f"Control score {score:.7g} differs from the upstream score {expected:.7g}")
    return _ProbeResult(True, match, detail)


def _run_probe(status, timeout, data_dir=None):
    if status.name in CHECKPOINT_CONTROLS:
        return probe_checkpoint(status, timeout, data_dir)
    if status.name in {"neoag-gbm", "itcell", "iedb-foreignness", "self-dissimilarity"}:
        return probe_native_model(status)
    if status.name == "repitope":
        return probe_repitope(status, timeout)
    if status.name in _SIDECAR_PROBES or status.name in ("mhcflurry", "mhcflurry-affinity"):
        return _probe_python(status.name, timeout)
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
        result = _probe_command(status, timeout)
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
                else:
                    status = replace(status, detail=f"{status.detail} The presentation fallback "
                                     f"is also unavailable. {presentation.detail}")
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
        result = _run_probe(status, timeout, data_dir)
        if result is None:
            detail = (
                "No bounded runtime probe is registered; files are located "
                "but execution has not been established")
            if status.name in _NO_RUNTIME_PROBE:
                detail += ". " + _NO_RUNTIME_PROBE[status.name]
            detail += ". Use --check located to verify file discovery only."
        else:
            runnable = result.runnable
            if result.identity is not None:
                identity = result.identity
            located = located or runnable is True
            detail = result.detail
            if check == "reproduced" or result.reproduced is not None:
                reproduced = result.reproduced
            if check == "reproduced" and runnable and reproduced is None:
                detail = (f"{detail.rstrip('.')}. No reference reproduction check is available for "
                          f"{status.name}. Use --check runnable to verify launch or import only.")
    return IntegrationStatus(
        name=status.name,
        located=located,
        runnable=runnable,
        reproduced=reproduced,
        capability=_capability(located, runnable, reproduced),
        path=status.path if located else "",
        detail=fallback + detail,
        reference_sha256=status.reference_sha256,
        **identity.identity_fields(),
    )


def list_integrations(
        names=None, check="runnable", data_dir=None, timeout=10):
    """Return capability reports for known or selected integrations."""
    statuses = list_artifacts(names, data_dir=data_dir)
    return [
        integration_status(
            status, check=check, timeout=timeout, data_dir=data_dir)
        for status in statuses
    ]
