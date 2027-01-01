# Copyright (c) 2026 Mount Sinai School of Medicine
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

"""Discover and fetch model artifacts used by mhctools predictors.

Predictors that already manage their own downloads retain ownership of their
cache. For upstream repositories that have no download manager, mhctools can
install a pinned, minimal git snapshot in its data directory. Licensed DTU
archives are installed locally through mhctools.dtu. A repository that
merely publishes no license is not one of those -- mhctools fetches it on an
explicit acknowledgement instead, since refusing to fetch grants no rights
either way.
"""

from collections import OrderedDict
from dataclasses import asdict, dataclass, field, replace
import errno
import hashlib
from importlib import metadata, util
from importlib.resources import files
import json
import logging
import os
from pathlib import Path
import shlex
import shutil
import subprocess
import sys
import tempfile
import threading
import time
import zlib

from datacache import (
    format_bytes, get_data_dir, inspect_bundle, install_bundle, require_online,
    resolve_cache_dir, validate_file,
)
from datacache.bundle_store import validate_relative_name
from datacache.retries import (
    DEFAULT_MAX_RETRIES, DEFAULT_RETRY_BACKOFF, RETRYABLE_HTTP_STATUSES,
)
from platformdirs import user_data_path

from ._validation import unknown_choice_message
from .model_bundles import BUNDLES, SOURCES
from .optional_backend import ModelIdentity, common_checkout_paths, sha256_file

logger = logging.getLogger(__name__)


@dataclass(frozen=True)
class ArtifactStatus(ModelIdentity):
    """Status of the artifacts required by one predictor wrapper."""

    name: str
    status: str
    manager: str
    version: str
    path: str
    fetchable: bool
    detail: str
    reference_sha256: str = field(default="", kw_only=True)

    def to_dict(self):
        """Return a JSON-serializable representation."""
        return asdict(self)


@dataclass(frozen=True)
class _Snapshot:
    """A tested upstream git snapshot that mhctools can acquire."""

    repository: str
    revision: str
    required_paths: tuple
    sparse_paths: tuple = ()
    sparse_cone: bool = True
    required_globs: tuple = ()
    license_name: str = ""
    license_url: str = ""
    acceptance_required: bool = False
    # Upstream publishes no license at all. mhctools can still fetch a pinned
    # snapshot on explicit request, but it cannot grant rights it does not
    # have, so the acknowledgement must not be worded as accepting a license.
    unlicensed: bool = False
    environment_variable: str = ""
    checkout_names: tuple = ()


# Revisions are deliberately immutable. Updating one is a reviewed mhctools
# change, which gives wrappers a stable upstream layout and reproducible model
# identity instead of silently following a moving default branch.
_SNAPSHOTS = {
    "cleavenet": _Snapshot(
        repository="https://github.com/microsoft/cleavenet.git",
        revision="4dac67defc99ca35d967ddc76eca0fe8b74afdad",
        sparse_paths=("/cleavenet/", "/LICENSE", "/data/LICENSE", "/requirements.txt",
                      "/splits/kukreja/X_all.csv", "/splits/kukreja/y_all.csv",
                      "/weights/transformer_*/model.h5"),
        sparse_cone=False,
        required_paths=("cleavenet/__init__.py", "cleavenet/models.py", "cleavenet/data.py",
                        "cleavenet/analysis.py", "cleavenet/plotter.py", "cleavenet/utils.py",
                        "LICENSE", "data/LICENSE",
                        "requirements.txt", "splits/kukreja/X_all.csv", "splits/kukreja/y_all.csv",
                        *("weights/transformer_%d/model.h5" % i for i in range(5))),
        license_name="MIT (code); CDLA-Permissive-2.0 (data)",
        license_url="https://github.com/microsoft/cleavenet/tree/4dac67defc99ca35d967ddc76eca0fe8b74afdad",
        environment_variable="CLEAVENET_HOME",
    ),
    "bigmhc": _Snapshot(
        repository="https://github.com/KarchinLab/bigmhc.git",
        revision="c7e37a249317704bf96a1e3881a7ece3c3c977a6",
        sparse_paths=("data", "models", "src"),
        required_paths=("src/bigmhc.py", "data/pseudoseqs.csv", "models"),
        license_name="BigMHC Academic License",
        license_url=(
            "https://github.com/KarchinLab/bigmhc/blob/"
            "c7e37a249317704bf96a1e3881a7ece3c3c977a6/LICENSE"),
        acceptance_required=True,
        environment_variable="BIGMHC_DIR",
        checkout_names=("bigmhc",),
    ),
    "caphla": _Snapshot(
        repository="https://github.com/changyunjian/CapHLA.git",
        revision="33ebdd6ce6dadbbb1c66b026ce4b5d81dbf3a831",
        sparse_paths=("params",),
        required_paths=(
            "BA_model.py", "EL_model.py", "HLA_library.csv", "params"),
        required_globs=("params/ba_fold*.params", "params/el_fold*.params"),
        license_name="MIT",
        license_url=(
            "https://github.com/changyunjian/CapHLA/blob/"
            "33ebdd6ce6dadbbb1c66b026ce4b5d81dbf3a831/LICENSE"),
        environment_variable="CAPHLA_HOME",
        checkout_names=("CapHLA",),
    ),
    "deepimmuno": _Snapshot(
        repository="https://github.com/frankligy/DeepImmuno.git",
        revision="df42ac5b6bddfe531268335e2dcb496559cd488b",
        sparse_paths=("data", "models"),
        required_paths=("deepimmuno-cnn.py", "data", "models"),
        license_name="MIT",
        license_url=(
            "https://github.com/frankligy/DeepImmuno/blob/"
            "df42ac5b6bddfe531268335e2dcb496559cd488b/LICENSE"),
        environment_variable="DEEPIMMUNO_HOME",
        checkout_names=("DeepImmuno",),
    ),
    "deeptap": _Snapshot(
        repository="https://github.com/zjupgx/DeepTAP.git",
        revision="d2dad5bdea146ecc245304f509e97ae8137f94fd",
        sparse_paths=("data", "model"),
        required_paths=("deeptap.py", "data", "model"),
        license_name="Apache-2.0",
        license_url=(
            "https://github.com/zjupgx/DeepTAP/blob/"
            "d2dad5bdea146ecc245304f509e97ae8137f94fd/LICENSE"),
        environment_variable="DEEPTAP_HOME",
        checkout_names=("DeepTAP",),
    ),
    "eramer": _Snapshot(
        repository="https://github.com/aalokaily/ERAMER.git",
        revision="7745d5cf72d99bcda1c73f26ca746d025b46b7f3",
        required_paths=("PWM.xlsx",),
        license_name="GPL-3.0",
        license_url=(
            "https://github.com/aalokaily/ERAMER/blob/"
            "7745d5cf72d99bcda1c73f26ca746d025b46b7f3/LICENSE"),
        environment_variable="ERAMER_HOME",
        checkout_names=("ERAMER",),
    ),
    "graph-pmhc": _Snapshot(
        repository="https://github.com/Genentech/gpmhc.git",
        revision="6af66200d94b5c86e7883d43c0155969f94c480e",
        sparse_paths=(
            "/LICENSE.txt",
            "/gpmhc/mhc_seq_df.csv",
            "/models/baseline_model/json_input.json",
            "/models/baseline_model/model_final.pth",
        ),
        sparse_cone=False,
        required_paths=(
            "LICENSE.txt",
            "gpmhc/mhc_seq_df.csv",
            "models/baseline_model/json_input.json",
            "models/baseline_model/model_final.pth",
        ),
        license_name="Genentech Non-Commercial Software License Version 1.0",
        license_url=(
            "https://github.com/Genentech/gpmhc/blob/"
            "6af66200d94b5c86e7883d43c0155969f94c480e/LICENSE.txt"),
        acceptance_required=True,
        environment_variable="GRAPH_PMHC_HOME",
        checkout_names=("gpmhc", "graph-pmhc"),
    ),
    "netcleave": _Snapshot(
        repository="https://github.com/BSC-CNS-EAPM/NetCleave.git",
        revision="bc90bf8490dcc5bc7628b1f0c06f860a50e6f338",
        # Non-cone patterns keep the ~10 MB needed for --predict and skip the
        # ~118 MB of IEDB/UniParc databases and training data, which only the
        # upstream --generate/--train paths use.
        sparse_paths=(
            "/NetCleave.py",
            "/predictor/",
            "/data/models/",
            # The wrapper runs NetCleave with cwd set to this checkout and
            # NetCleave writes its result there, so the directory must exist.
            "/output/",
        ),
        sparse_cone=False,
        required_paths=(
            "NetCleave.py",
            "output",
            "predictor/core/cleavage_site_generator.py",
            "predictor/ml_main/QSAR_table.csv",
            "predictor/predictions/predict_csv.py",
            "data/models/I_mass-spectrometry_HLA/"
            "I_mass-spectrometry_HLA_model.h5",
            "data/models/II_mass-spectrometry_HLA/"
            "II_mass-spectrometry_HLA_model.h5",
        ),
        license_url=(
            "https://github.com/BSC-CNS-EAPM/NetCleave/tree/"
            "bc90bf8490dcc5bc7628b1f0c06f860a50e6f338"),
        acceptance_required=True,
        unlicensed=True,
        environment_variable="NETCLEAVE_DIR",
        checkout_names=("NetCleave",),
    ),
    "nettcr": _Snapshot(
        repository="https://github.com/mnielLab/NetTCR-2.2.git",
        revision="7cead3fe6dcb539ff8e2d9121586dafca1e059c2",
        sparse_paths=(
            "/README.md",
            "/academic_software_license_agreement.pdf",
            "/models/nettcr_2_2_pan/checkpoint/*.tflite",
        ),
        sparse_cone=False,
        required_paths=("models/nettcr_2_2_pan/checkpoint",),
        required_globs=("models/nettcr_2_2_pan/checkpoint/*.tflite",),
        license_name="NetTCR Academic Software License Agreement",
        license_url=(
            "https://github.com/mnielLab/NetTCR-2.2/blob/"
            "7cead3fe6dcb539ff8e2d9121586dafca1e059c2/"
            "academic_software_license_agreement.pdf"),
        acceptance_required=True,
        environment_variable="NETTCR_DIR",
        checkout_names=("NetTCR-2.2", "nettcr"),
    ),
    "mixtcrpred": _Snapshot(
        repository="https://github.com/GfellerLab/MixTCRpred.git",
        revision="acd6f57444bde675840890207c74ca3b0c7ffac2",
        sparse_paths=("src", "pretrained_models"),
        required_paths=(
            "LICENSE.md",
            "MixTCRpred.py",
            "src/dataloaders.py",
            "src/models.py",
            "src/utils.py",
            "pretrained_models/anchors_perc_rank.pickle",
            "pretrained_models/info_models.csv",
            # These two checkpoints ship in the upstream repository. Keep
            # them visible alongside optional Zenodo downloads rather than
            # copying them into a second cache.
            "pretrained_models/model_A0201_ELAGIGILTV.ckpt",
            "pretrained_models/model_A0201_GILGFVFTL.ckpt",
        ),
        license_name="MixTCRpred Academic Non-Commercial License",
        license_url=(
            "https://github.com/GfellerLab/MixTCRpred/blob/"
            "acd6f57444bde675840890207c74ca3b0c7ffac2/LICENSE.md"),
        acceptance_required=True,
        environment_variable="MIXTCRPRED_HOME",
        checkout_names=("MixTCRpred",),
    ),
    "tlimmuno2": _Snapshot(
        repository="https://github.com/XSLiuLab/TLimmuno2.git",
        revision="8b02617025e6896f2a4bcd1f977ed5b4a720805b",
        # The wrapper only runs Python/TLimmuno2.py, which needs the two model
        # directories and the pseudosequence table beside it. Restricting the
        # checkout to Python/ takes ~65 MB instead of the repository's ~700 MB
        # of manuscript data, reports, and rendered figures. Non-cone: cone
        # mode also materializes every root-level file, and this repository
        # keeps an 88 MB .RData session dump there.
        sparse_paths=("/Python/",),
        sparse_cone=False,
        required_paths=(
            "Python/TLimmuno2.py",
            "Python/model/TLimmuno2",
            "Python/model/BAmodel",
            "Python/data/pseudosequence.2016.all.X.dat",
            "Python/data/pseudo_blosum62.feather",
        ),
        license_url=(
            "https://github.com/XSLiuLab/TLimmuno2/tree/"
            "8b02617025e6896f2a4bcd1f977ed5b4a720805b"),
        acceptance_required=True,
        unlicensed=True,
        environment_variable="TLIMMUNO2_HOME",
        checkout_names=("TLimmuno2",),
    ),
    "tlstab": _Snapshot(
        repository="https://github.com/KavrakiLab/TL-MHC.git",
        revision="ec58087383f59f8afa9c1e8fbc8c5bb68e752ccb",
        sparse_paths=(
            "/TLStab/models/weights/TLStab_*.pt",
            "/TLStab/misc/updated_pseudosequences.csv",
        ),
        sparse_cone=False,
        required_paths=(
            "TLStab/misc/updated_pseudosequences.csv",
            *(f"TLStab/models/weights/TLStab_{fold}.pt" for fold in range(1, 11)),
        ),
        license_url=(
            "https://github.com/KavrakiLab/TL-MHC/tree/"
            "ec58087383f59f8afa9c1e8fbc8c5bb68e752ccb"),
        acceptance_required=True,
        unlicensed=True,
        environment_variable="TLSTAB_HOME",
        checkout_names=("TL-MHC", "TLStab"),
    ),
    "tulip": _Snapshot(
        repository="https://github.com/barthelemymp/TULIP-TCR.git",
        revision="798fab97a3b13d08dcbfc381ea643e8dc14297c2",
        sparse_paths=(
            "aatok", "configs", "mhctok", "model_weights", "src"),
        required_paths=(
            "predict.py", "aatok", "configs", "mhctok", "model_weights",
            "src"),
        license_name="GPL-3.0",
        license_url=(
            "https://github.com/barthelemymp/TULIP-TCR/blob/"
            "798fab97a3b13d08dcbfc381ea643e8dc14297c2/LICENSE"),
        environment_variable="TULIP_HOME",
        checkout_names=("TULIP-TCR",),
    ),
}


# These distributions cannot be fetched safely and unattended. They still
# belong in the inventory so ``mhctools ls`` reports the executable/checkout
# actually used by their wrappers and identifies who manages it.
_MANUAL_EXECUTABLES = {
    "hlapollo": {
        "environment_variables": ("HLAPOLLO_PATH",),
        "executables": ("HLA-Apollo",),
        "detail": (
            "Install Genentech/HLApollo under its non-commercial academic "
            "license (https://github.com/Genentech/HLApollo), or use "
            "backend='docker' with the official Dockerfile"),
    },
    "mixmhc2pred": {
        "environment_variables": ("MIXMHC2PRED_EXECUTABLE",),
        "executables": ("MixMHC2pred", "MixMHC2pred_unix"),
        "detail": "Install MixMHC2pred under its upstream license",
    },
    "mixmhcpred": {
        "environment_variables": ("MIXMHCPRED_PATH",),
        "executables": ("MixMHCpred",),
        "detail": "Install MixMHCpred under its academic/non-commercial license",
    },
    "netchop": {
        "environment_variables": ("NETCHOP_HOME", "NETMHC_BUNDLE_HOME"),
        "executables": ("netChop",),
        "detail": (
            "Install NetChop from DTU Health Tech; its identity-bound "
            "request form and emailed private link cannot be replaced by "
            "--accept-license"),
    },
    "netmhc": {
        "executables": ("netMHC",),
        "detail": (
            "Install NetMHC from DTU Health Tech; its identity-bound "
            "request form and emailed private link cannot be replaced by "
            "--accept-license"),
    },
    "netmhccons": {
        "executables": ("netMHCcons",),
        "detail": (
            "Install NetMHCcons from DTU Health Tech; its identity-bound "
            "request form and emailed private link cannot be replaced by "
            "--accept-license"),
    },
    "netmhciipan": {
        "executables": ("netMHCIIpan",),
        "detail": (
            "Install NetMHCIIpan from DTU Health Tech; its identity-bound "
            "request form and emailed private link cannot be replaced by "
            "--accept-license"),
    },
    "netmhcpan": {
        "executables": ("netMHCpan",),
        "detail": (
            "Install NetMHCpan from DTU Health Tech; its identity-bound "
            "request form and emailed private link cannot be replaced by "
            "--accept-license"),
    },
    "netmhcstabpan": {
        "executables": ("netMHCstabpan",),
        "detail": (
            "Install NetMHCstabpan from DTU Health Tech; its identity-bound "
            "request form and emailed private link cannot be replaced by "
            "--accept-license"),
    },
    "prime": {
        "environment_variables": ("PRIME_EXECUTABLE",),
        "executables": ("PRIME",),
        "detail": "Install PRIME under its academic/non-commercial license",
    },
}


def _legacy_data_dirs():
    """Return populated-cache fallback locations from prior mhctools conventions."""
    candidates = (
        user_data_path("mhctools", appauthor=False),
        get_data_dir("mhctools"),
        Path.home() / ".mhctools",
    )
    seen = set()
    legacy = []
    for candidate in candidates:
        text = os.path.expanduser(os.fspath(candidate))
        if os.path.isabs(text) and text not in seen:
            seen.add(text)
            legacy.append(text)
    return tuple(legacy)


def data_path(data_dir=None):
    """Return the base directory used for mhctools-managed artifacts.

    Precedence: explicit ``data_dir``, ``MHCTOOLS_DATA_DIR``,
    ``OPENVAX_DATA_CACHE`` (``<OPENVAX_DATA_CACHE>/mhctools``), populated
    shared platform cache, populated legacy cache directories (the platform
    user-data directory, ``platform_cache_dir("mhctools")``, and
    ``~/.mhctools``), then the default shared platform cache directory.
    """
    location = resolve_cache_dir(
        "mhctools",
        "MHCTOOLS_DATA_DIR",
        override=data_dir,
        legacy=_legacy_data_dirs(),
    )
    return Path(location.path).expanduser().resolve()


def managed_path(name, data_dir=None):
    """Return the pinned installation path for an mhctools-managed artifact."""
    canonical = _canonical_name(name)
    if canonical == "phagescout":
        from .phagescout_artifacts import managed_directory
        return managed_directory(data_dir)
    if canonical in BUNDLES:
        return data_path(data_dir) / "artifacts" / canonical / BUNDLES[canonical].revision
    try:
        snapshot = _SNAPSHOTS[canonical]
    except KeyError:
        raise ValueError("%s is not an mhctools-managed artifact" % name) from None
    return data_path(data_dir) / "artifacts" / canonical / snapshot.revision


def _mhcflurry_downloads():
    """Import MHCflurry's lightweight download configuration lazily."""
    from mhcflurry import downloads
    return downloads


MHCFLURRY_OVERRIDES = {
    "mhcflurry": "MHCFLURRY_DEFAULT_CLASS1_PRESENTATION_MODELS_DIR",
    "mhcflurry-affinity": "MHCFLURRY_DEFAULT_CLASS1_MODELS",
}


def _mhcflurry_status(name, download_name, relative_path):
    downloads = _mhcflurry_downloads()
    root = downloads.get_path(download_name, test_exists=False)
    path = os.path.join(root, relative_path)
    version = downloads.get_current_release() or "custom"
    default_dir = (downloads.get_default_class1_presentation_models_dir
                   if name == "mhcflurry" else downloads.get_default_class1_models_dir)
    selected = default_dir(test_exists=False)
    if os.path.realpath(path) != os.path.realpath(selected):
        # A configured override may point at entirely different weights.
        from .mhcflurry import mhcflurry_model_versions
        try:
            _, version = mhcflurry_model_versions(selected)
        except RuntimeError:
            version = "custom"
        path = selected
    variable = MHCFLURRY_OVERRIDES[name]
    return mhcflurry_artifact_status(
        name, path, str(version), override=variable if os.getenv(variable) else None)


def validate_mhcflurry_models(name, path):
    """Check the files selected by MHCflurry's manifests without loading models."""
    import pandas as pd

    root = Path(path)
    affinity = root if name == "mhcflurry-affinity" else root / "affinity_predictor"
    directories = [affinity]
    if name == "mhcflurry":
        coefficients = pd.read_csv(root / "weights.csv", index_col=0)
        modes = set(coefficients.index)
        if (not modes or not modes <= {"with_flanks", "without_flanks"} or
                not {"intercept", "affinity_score", "processing_score"} <= set(coefficients)):
            raise ValueError(f"Invalid processing models in {root / 'weights.csv'}")
        for mode in ("with_flanks", "without_flanks"):
            processing = root / ("processing_predictor_" + mode)
            if mode in modes or processing.exists():
                directories.append(processing)
    for directory in directories:
        # Config JSON fields can exceed the standard csv reader's size limit.
        manifest = directory / "manifest.csv"
        models = pd.read_csv(
            manifest, dtype=str, keep_default_na=False,
            usecols=lambda col: col in ("model_name", "allele", "config_json") or
            (isinstance(col, str) and col.startswith("checkpoint_") and col.endswith("_weights")))
        if models.empty or "model_name" not in models:
            raise ValueError(f"No models in {manifest}")
        if "config_json" not in models or (models["config_json"] == "").any():
            raise ValueError(f"Missing model configuration in {manifest}")
        required = []
        for model in models["model_name"]:
            if not model or Path(model).name != model:
                raise ValueError(f"Invalid model name in {manifest}")
            required.append(directory / f"weights_{model}.npz")
        for column in models.filter(regex="^checkpoint_"):
            for filename in models[column]:
                if filename:
                    required.append(directory / validate_relative_name(filename, portable_names=False))
        if directory == affinity:
            if "allele" not in models:
                raise ValueError(f"Missing allele column in {manifest}")
            if "pan-class1" in models["allele"].values:
                required.append(next(directory.glob("pseudosequences.*.csv"), directory / "allele_sequences.csv"))
        for file in required:
            if not file.is_file() or not file.stat().st_size:
                raise ValueError(f"Missing or empty MHCflurry file: {file}")


def mhcflurry_artifact_status(name, path, version, *, override=None, requested_version=None):
    """Describe a selected or freshly downloaded model directory."""
    import mhcflurry
    from .mhcflurry import mhcflurry_weights_sha256
    try:
        validate_mhcflurry_models(name, path)
        digest = mhcflurry_weights_sha256(path)
        detail = "Managed by MHCflurry"
    except (OSError, ValueError) as error:
        digest = ""
        if isinstance(error, FileNotFoundError):
            problem = f"Missing {error.filename}" if os.path.isdir(path) else "Directory not found"
        else:
            problem = str(error)
        detail = f"Incomplete MHCflurry models at {path}. {problem}."
        if override:
            detail += f" Correct or unset {override} before fetching the default models."
        else:
            command = ["mhctools", "fetch", name]
            if requested_version is not None:
                command += ["--version", str(requested_version)]
            if os.path.lexists(path):
                detail += " Restore the required files or back up and move the incomplete download aside."
            detail += f" Run `{shlex.join(command)}`."
    ready = bool(digest)
    return ArtifactStatus(
        name=name,
        status="ready" if ready else "missing",
        manager="mhcflurry",
        version=version,
        model_name="mhcflurry-presentation" if name == "mhcflurry" else name,
        software_version=getattr(mhcflurry, "__version__", "") or "",
        weights_version=version if ready and version != "custom" else "",
        weights_sha256=digest,
        path=os.path.abspath(path),
        fetchable=True,
        detail=detail,
    )


def _mhcflurry_presentation_status():
    return _mhcflurry_status(
        name="mhcflurry",
        download_name="models_class1_presentation",
        relative_path="models",
    )


def _mhcflurry_affinity_status():
    return _mhcflurry_status(
        name="mhcflurry-affinity",
        download_name="models_class1_pan",
        relative_path="models.combined",
    )


def _calis_status():
    from . import __version__
    from . import calis
    return ArtifactStatus(
        name="calis",
        status="ready",
        manager="mhctools package",
        version=__version__,
        software_version=__version__,
        model_name="calis",
        path=os.path.abspath(calis.__file__),
        fetchable=False,
        detail="Published model parameters are embedded in mhctools",
    )


def _pepsickle_status():
    from .pepsickle import PEPSICKLE_DEFAULT_MODEL, PEPSICKLE_SETUP, resolve_pepsickle_python

    # Inventory must neither launch an external worker nor report a host
    # installation's version for an externally configured epitope model.
    try:
        worker = resolve_pepsickle_python("epitope")
    except RuntimeError as error:
        return ArtifactStatus("pepsickle", "missing", "pepsickle package",
                              "", "", False, str(error))
    if worker:
        return ArtifactStatus(
            "pepsickle", "configured", "pepsickle package", "", worker, False,
            "External interpreter configured. Run mhctools predictors pepsickle "
            "to inspect the selected worker.", model_name=PEPSICKLE_DEFAULT_MODEL)
    spec = util.find_spec("pepsickle")
    if spec is None or spec.origin is None:
        return ArtifactStatus(
            name="pepsickle",
            status="missing",
            manager="pepsickle package",
            version="",
            path="",
            fetchable=False,
            detail=f"Pepsickle is unavailable in {sys.executable}. " + PEPSICKLE_SETUP,
        )

    package_dir = Path(spec.origin).resolve().parent
    weights = package_dir / "trained_model_dict.pickle"
    ready = weights.is_file()
    try:
        version = metadata.version("pepsickle")
    except metadata.PackageNotFoundError:
        version = ""
    return ArtifactStatus(
        name="pepsickle",
        status="ready" if ready else "missing",
        manager="pepsickle package",
        version=version,
        software_version=version,
        model_name=PEPSICKLE_DEFAULT_MODEL,
        weights_sha256=sha256_file(weights) if ready else "",
        path=str(package_dir),
        fetchable=False,
        detail=(
            "Default epitope weights are installed with the pepsickle package"
            if ready else
            f"Missing Pepsickle weights at {weights}. " + PEPSICKLE_SETUP
        ),
    )


def _weirdo_status():
    identity = ModelIdentity()
    try:
        import weirdo
        from weirdo import get_model_manifest
        manifest = get_model_manifest()
        path = Path(manifest["path"])
        ready = all((path / name).is_file() for name in manifest["files"])
        version = manifest["model_id"] + ":" + manifest["artifact_id"]
        if ready:
            identity = ModelIdentity(
                software_version=getattr(weirdo, "__version__", ""),
                model_name=manifest["model_id"], weights_version=manifest["artifact_id"],
                weights_sha256=sha256_file(path / "model.pt") if "model.pt" in manifest["files"] else "")
        detail = (
            "Bundled WEIRDO artifact located; use the reproduced capability check to verify weights and inference"
            if ready else "WEIRDO weights are missing; reinstall weirdo"
        )
    except (ImportError, OSError, ValueError) as error:
        path, version, ready = "", "", False
        detail = "Install weirdo for its bundled model: %s" % error
    return ArtifactStatus(
        name="weirdo", status="ready" if ready else "missing",
        manager="weirdo package", version=version, path=str(path),
        **identity.identity_fields(),
        fetchable=False, detail=detail,
    )


def _smm_status():
    from .smm import resolve_smm_executable
    try:
        path = resolve_smm_executable()
        detail = "Local SMM/SMM-PMBEC launcher located; models are checked during inference"
    except FileNotFoundError as error:
        path = ""
        detail = str(error)
    return ArtifactStatus(
        name="smm", status="ready" if path else "missing", manager="manual",
        version="unknown" if path else "", path=path, fetchable=False, detail=detail)


def repitope_status():
    """Check the default Repitope data selection without downloads or runtime probes."""
    from .repitope import Repitope, REPITOPE_DATA_DIR_ENV, REPITOPE_SCORE_TABLE_ENV

    table = (os.getenv(REPITOPE_SCORE_TABLE_ENV) or "").strip() or None
    status = ArtifactStatus(name="repitope", manager="user", status="missing",
                            version="", path="", fetchable=False, detail="")
    if table is not None and table.startswith(("http://", "https://")):
        return replace(status, detail=(
            "REPITOPE_SCORE_TABLE selects a URL. Inventory is offline. Set REPITOPE_SCORE_TABLE "
            "to a local score CSV or unset it to select REPITOPE_DATA_DIR."))
    try:
        predictor = Repitope()
        if table is not None:
            return replace(
                status, status="ready", model_name="table", version=predictor.table_sha256,
                path=str(Path(table).expanduser().absolute()),
                detail=f"Validated local score table. SHA-256 {predictor.table_sha256}. "
                       "Only precomputed scores are available.")
        return replace(
            status, status="ready", model_name=predictor.backend, version="unknown",
            path=str(Path(os.environ[REPITOPE_DATA_DIR_ENV]).expanduser().resolve()),
            detail=f"Located {predictor.fraglib_path} and {predictor.features_path}. "
                   f"Selected {predictor.backend}. File contents and runtime are unchecked.")
    except (OSError, ValueError, RuntimeError, TypeError) as error:
        hint = ("Correct REPITOPE_SCORE_TABLE or unset it to use REPITOPE_DATA_DIR."
                if table is not None else
                "Set REPITOPE_DATA_DIR to the directory with both .fst files "
                "or set REPITOPE_SCORE_TABLE to a local score CSV.")
        invalid_table = table is not None and not isinstance(error, FileNotFoundError)
        return replace(
            status, status="invalid" if invalid_table else "missing",
            detail=f"{str(error).rstrip('.')}. {hint}")


_VERIFIED_INSTALLATIONS = {"peptiverse", "peptiverse-cpp", "plifepred2"}


def verified_installation_status(name, esm_cache=None):
    """Inspect the wrapper's default files independently of its Python interpreter."""
    status = ArtifactStatus(
        name=name, status="missing", manager="user", version="",
        path="", fetchable=False, detail="")
    try:
        if name == "plifepred2":
            from .plifepred2 import UPSTREAM_VERSION, plifepred2_installation
            hint = (f"Set PLIFEPRED2_HOME to the plifepred2=={UPSTREAM_VERSION} package directory. "
                    "Unset PFEATURE_HOME to use its bundled comp/ directory.")
            status = replace(status, version=UPSTREAM_VERSION, path=os.getenv("PLIFEPRED2_HOME", ""))
            # Only read metadata beside the selected package, never the host interpreter's.
            if status.path:
                package = Path(status.path).expanduser().resolve()
                if package.is_dir() and package.name == "plifepred2":
                    packages = list(metadata.distributions(
                        name="plifepred2", path=[str(package.parent)]))
                    if len(packages) == 1:
                        status = replace(status, software_version=packages[0].version or "")
            root, resources, inventory = plifepred2_installation()
        else:
            from .peptiverse import UPSTREAM_REVISION, peptiverse_installation
            from .peptiverse_cpp import peptiverse_cpp_installation
            hint = ("Set PEPTIVERSE_HOME to the pinned PeptiVerse checkout and "
                    "PEPTIVERSE_ESM_HOME to its local ESM2 snapshot.")
            status = replace(status, version=UPSTREAM_REVISION, path=os.getenv("PEPTIVERSE_HOME", ""))
            inspect = peptiverse_cpp_installation if name == "peptiverse-cpp" else peptiverse_installation
            root, resources, inventory = inspect(esm_cache=esm_cache)
        status = replace(status, path=root)
        inventory.require_usable()
    except (OSError, ValueError, RuntimeError) as error:
        return replace(
            status, status="missing" if isinstance(error, FileNotFoundError) else "invalid",
            detail=f"{str(error).rstrip('.?')}. {hint}")
    # Report the endpoint checkpoint separately from the full file/settings identity.
    checkpoint = next(item for item in inventory.artifacts if item.role in (
        "half_life_model_weights", "cpp_classification_weights", "natural_peptide_extra_trees"))
    return replace(
        status, status="ready", model_name=dict(inventory.settings)["model_variant"],
        weights_sha256=checkpoint.sha256,
        detail=f"Verified {len(inventory.artifacts)} files in {root} and {resources}. "
               f"Inventory SHA-256 {inventory.identity_sha256}.")


PACKAGED_MODELS = {"neoag-gbm", "itcell"}


def packaged_model_status(name):
    """Verify packaged bytes even if a runtime loader has already cached the model."""
    from . import __version__
    from ._resources import load_resource_bytes

    if name == "neoag-gbm":
        from .neoag_gbm import MODEL_SHA256, MODEL_VERSION
        filename, expected, version = "neoag_gbm_model.json", MODEL_SHA256, MODEL_VERSION
    else:
        from .itcell_cleavage import DATA_SHA256
        filename, expected, version = "itcell_profiles.json", DATA_SHA256, "zenodo-3227044"

    digest = ""
    try:
        digest = hashlib.sha256(load_resource_bytes(filename)).hexdigest()
        if digest != expected:
            raise ValueError(f"SHA-256 mismatch, expected {expected}, got {digest}")
    except (OSError, ValueError) as error:
        state = "invalid"
        detail = (f"Cannot verify {filename} ({error}). Reinstall with "
                  f"`python -m pip install --force-reinstall --no-deps mhctools=={__version__}`.")
    else:
        state = "ready"
        detail = f"Verified packaged {filename}"
    return ArtifactStatus(
        name=name, status=state, manager="mhctools package", version=version,
        software_version=__version__, model_name=name, weights_version=version,
        weights_sha256=digest, path=str(files("mhctools.data").joinpath(filename)),
        fetchable=False, detail=detail)


def reference_status(name, source):
    """Inspect a user reference without contacting URLs or building an alignment index."""
    from . import __version__
    from .local_alignment import reference_sequences, sequences_sha256

    variable = BUNDLES[name].reference_env
    hint = f"Set {variable} to a readable local FASTA or unset it and run `mhctools fetch {name}`."
    path, digest = "", ""
    if "://" in source:
        state = "unavailable"
        detail = f"{variable} selects a remote reference. Inventory never downloads it. {hint}"
    else:
        try:
            path = str(Path(source).expanduser().absolute())
            digest = sequences_sha256(reference_sequences(Path(path)))
        except (OSError, EOFError, RuntimeError, ValueError, zlib.error) as error:
            state = "missing" if isinstance(error, FileNotFoundError) else "invalid"
            detail = f"Cannot use {variable} at {path} ({error}). {hint}"
        else:
            state, detail = "ready", f"Verified sequences from {variable}"
    return ArtifactStatus(
        name=name, status=state, manager="user", version=digest,
        software_version=__version__, model_name=name, reference_sha256=digest,
        path=path, fetchable=False, detail=detail)


_BUNDLE_RACY_WINDOW_NS = 50_000_000
_BUNDLE_CACHE_MAX_ENTRIES = 256
_BUNDLE_CACHE_LOCK = threading.Lock()
_VERIFIED_BUNDLE_CACHE: OrderedDict[tuple, object] = OrderedDict()


def clear_bundle_verification_cache():
    """Clear the in-process stat-keyed bundle verification cache."""
    with _BUNDLE_CACHE_LOCK:
        _VERIFIED_BUNDLE_CACHE.clear()


def _bundle_stat_signature(bundle_dir, assets):
    stats = []
    latest_mtime_ns = 0
    for name in sorted(assets):
        st = (bundle_dir / name).stat()
        stats.append((name, st.st_dev, st.st_ino, st.st_size, st.st_mtime_ns, st.st_ctime_ns))
        latest_mtime_ns = max(latest_mtime_ns, st.st_mtime_ns)
    manifest = bundle_dir / "manifest.json"
    if manifest.is_file():
        st = manifest.stat()
        stats.append(("__manifest__", st.st_dev, st.st_ino, st.st_size, st.st_mtime_ns, st.st_ctime_ns))
        latest_mtime_ns = max(latest_mtime_ns, st.st_mtime_ns)
    return tuple(stats), latest_mtime_ns


def _cached_inspect_bundle(root, assets, *, use_cache=True):
    """Verify an immutable datacache bundle, reusing prior verified results when unchanged."""
    if not use_cache:
        return inspect_bundle(root, assets, verify_files=True)
    meta = inspect_bundle(root, assets, verify_files=False)
    if meta.status != "available" or not meta.bundle:
        return meta
    bundle_dir = Path(meta.bundle).resolve()
    try:
        stat_sig, latest_mtime_ns = _bundle_stat_signature(bundle_dir, assets)
    except OSError:
        return inspect_bundle(root, assets, verify_files=True)
    spec_sig = tuple(
        (name, spec.get("sha256"), spec.get("size"), spec.get("url"))
        for name, spec in sorted(assets.items()))
    cache_key = (str(Path(root).expanduser().resolve()), str(bundle_dir), spec_sig, stat_sig)
    with _BUNDLE_CACHE_LOCK:
        cached = _VERIFIED_BUNDLE_CACHE.get(cache_key)
        if cached is not None:
            _VERIFIED_BUNDLE_CACHE.move_to_end(cache_key)
            return cached
    hash_start_ns = time.time_ns()
    result = inspect_bundle(root, assets, verify_files=True)
    if result.verified and latest_mtime_ns < hash_start_ns - _BUNDLE_RACY_WINDOW_NS:
        try:
            stat_after, _ = _bundle_stat_signature(bundle_dir, assets)
        except OSError:
            stat_after = None
        if stat_after == stat_sig:
            with _BUNDLE_CACHE_LOCK:
                _VERIFIED_BUNDLE_CACHE[cache_key] = result
                _VERIFIED_BUNDLE_CACHE.move_to_end(cache_key)
                while len(_VERIFIED_BUNDLE_CACHE) > _BUNDLE_CACHE_MAX_ENTRIES:
                    _VERIFIED_BUNDLE_CACHE.popitem(last=False)
    return result


def inference_source(name, data_dir=None, *, download=False):
    """Resolve the verified inference sources separately from model weights."""
    spec = SOURCES[name]
    store = data_path(data_dir) / "artifacts" / name / "source" / spec.revision
    inspection = _cached_inspect_bundle(store, spec.assets, use_cache=not download)
    command = ["mhctools", "fetch", name, "--runtime"]
    if data_dir is not None:
        command.extend(["--data-dir", str(data_path(data_dir))])
    if download and not inspection.verified:
        logger.info("Installing %s inference code (%s)", spec.model, format_bytes(spec.size))
        try:
            install_bundle(store, spec.assets, force=inspection.status == "invalid",
                           download_options={"timeout": 60})
        except (OSError, ValueError) as error:
            raise RuntimeError(
                f"Could not install {name} inference source ({error}). "
                f"Retry `{shlex.join(command)}` or copy the verified source directory to {store}."
            ) from error
        inspection = inspect_bundle(store, spec.assets)
    if not inspection.verified:
        raise ValueError(f"{name} inference source is {inspection.status} at {store}. "
                         f"{inspection.error or ''} Run `{shlex.join(command)}` and "
                         f"`python -m pip install 'mhctools[{name}]'`.")
    return Path(inspection.bundle)


def bundle_status(name, data_dir=None, *, use_cache=True):
    """Check an immutable file set against its trusted manifest, entirely offline."""
    from . import __version__

    spec = BUNDLES[name]
    source = spec.reference_env and os.environ.get(spec.reference_env)
    if source:
        return reference_status(name, source)
    root = managed_path(name, data_dir)
    software = __version__ if spec.reference_env else ""
    result = _cached_inspect_bundle(root, spec.assets, use_cache=use_cache)
    ready = result.verified
    path = root
    if ready:
        state = "ready"
        path = Path(result.bundle)
        if spec.reference_env:
            path /= next(iter(spec.assets))
            detail = f"Verified {spec.model} reference"
        elif name in SOURCES:
            detail = f"Verified {spec.model} files."
            try:
                inference_source(name, data_dir)
            except ValueError as error:
                detail += f" {error}"
            else:
                software = SOURCES[name].revision
                detail += " Verified inference source."
        else:
            software = spec.revision
            detail = f"Verified {spec.model} release bundle."
    else:
        state = "missing" if result.status == "missing" else "invalid"
        reason = result.error or "No installation found"
        command = ["mhctools", "fetch", name]
        if data_dir is not None:
            command.extend(["--data-dir", str(data_path(data_dir))])
        detail = (f"{reason} at {root}. Run `{shlex.join(command)}` "
                  f"to install {spec.model} ({format_bytes(spec.size)}).")
        if spec.reference_env:
            detail += f" Alternatively set {spec.reference_env} to your own local FASTA."
    return ArtifactStatus(
        name=name, status=state, manager="mhctools", version=spec.revision,
        path=str(path), fetchable=True, detail=detail, model_name=spec.model,
        software_version=software,
        reference_sha256=spec.reference_sha256 if ready else "",
        weights_version=spec.revision if ready and not spec.reference_env else "",
        weights_sha256=spec.weights_sha256 if ready else "")


def install_model_bundle(name, *, source=None, version=None, data_dir=None):
    """Install all pinned files from a local source or download them together."""
    spec = BUNDLES[name]
    current = bundle_status(name, data_dir)
    if current.manager == "user":
        if source is not None or version is not None or data_dir is not None:
            raise ValueError(f"Unset {spec.reference_env} before installing a managed {name} release.")
        if current.status != "ready":
            raise ValueError(current.detail)
        return current
    if version is not None and version != spec.revision:
        raise ValueError(f"Unsupported {name} release {version!r}. Use --version {spec.revision}.")
    sources = None
    if source is not None:
        path = Path(source).expanduser()
        if spec.reference_env and path.is_file():
            sources = {next(iter(spec.assets)): path}
        else:
            sources = {filename: path / filename for filename in spec.assets}
        for filename, local in sources.items():
            if not local.is_file():
                raise FileNotFoundError(f"{name} requires {local}. Supply the complete release "
                                        f"or run `mhctools fetch {name}`.")
            if current.status == "ready":
                # A valid cache hit would otherwise skip validation of the supplied files.
                asset = spec.assets[filename]
                validate_file(local, expected_size=asset["size"], expected_sha256=asset["sha256"])
    if current.status == "ready":
        return current
    logger.info("Installing %s (%s)", spec.model, format_bytes(spec.size))
    try:
        install_bundle(
            managed_path(name, data_dir), spec.assets, source_paths=sources,
            force=current.status == "invalid", download_options={"timeout": 90, "resume": "auto"})
    except (OSError, ValueError) as error:
        # Include a recovery route for offline machines and failed transfers.
        if source is not None:
            raise ValueError(f"Cannot install {name} from {source} ({error}). "
                             f"Check the local files against release {spec.revision}.") from error
        raise RuntimeError(f"Could not fetch {name} ({error}). Retry the download or use "
                           f"`mhctools install {name} SOURCE` with local files.") from error
    status = bundle_status(name, data_dir, use_cache=False)
    if status.status != "ready":
        raise RuntimeError(status.detail)
    return status


def install(name, archive=None, *, version=None, data_archive=None, data_dir=None):
    """Install local model files or a licensed DTU archive without downloading.

    Parameters
    ----------
    name : str
        Artifact name.
    archive : path-like, optional
        Pinned FASTA, directory of released model files, or DTU archive.
        Omit for models bundled in the installed mhctools package.
    version : str, optional
        Require this exact artifact revision.
    data_archive : path-like, optional
        Matching DTU data archive.
    data_dir : path-like, optional
        Destination data directory.

    Returns
    -------
    ArtifactStatus
        Verified installation, including DTU archive provenance when applicable.
    """
    canonical = _canonical_name(name)
    if canonical in BUNDLES or canonical in PACKAGED_MODELS:
        if data_archive is not None:
            raise ValueError("--data-archive is only supported for DTU tools")
        if canonical in PACKAGED_MODELS:
            if archive is not None:
                raise ValueError(f"{canonical} ships with mhctools. Run `mhctools install {canonical}`.")
            return fetch(canonical, version=version, data_dir=data_dir)
        if archive is None:
            raise ValueError(f"Supply local files or run `mhctools fetch {canonical}`.")
        return install_model_bundle(canonical, source=archive, version=version, data_dir=data_dir)
    from .dtu import install as install_dtu
    if archive is None:
        raise ValueError(f"Provide a local DTU archive for {canonical}.")
    return install_dtu(canonical, archive, version=version, data_archive=data_archive, data_dir=data_dir)


_STATUS_FUNCTIONS = {
    "repitope": repitope_status,
    "weirdo": _weirdo_status,
    "smm": _smm_status,
    "calis": _calis_status,
    "mhcflurry": _mhcflurry_presentation_status,
    "mhcflurry-affinity": _mhcflurry_affinity_status,
    "pepsickle": _pepsickle_status,
}

_ALIASES = {
    "smm-iedb": "smm",
    "smm-pmbec": "smm",
    "smm-pmbec-iedb": "smm",

    "mhcflurry-presentation": "mhcflurry",
    "tulip-tcr": "tulip",
}


def _canonical_name(name):
    normalized = name.strip().lower()
    return _ALIASES.get(normalized, normalized)


def _snapshot_is_valid(path, snapshot):
    return not _missing_snapshot_paths(path, snapshot)


def _missing_snapshot_paths(path, snapshot):
    """Name absent required assets, including unmatched model-file patterns."""
    path = Path(path)
    return [relative for relative in snapshot.required_paths
            if not (path / relative).exists()] + [
        pattern for pattern in snapshot.required_globs
        if not any(candidate.is_file() for candidate in path.glob(pattern))]


def managed_snapshot_is_valid(name, path):
    """Check required files and the upstream revision of a managed snapshot."""
    snapshot = _SNAPSHOTS[name]
    if not _snapshot_is_valid(path, snapshot):
        return False
    try:
        with (Path(path) / ".mhctools-artifact.json").open() as input_file:
            manifest = json.load(input_file)
    except (OSError, ValueError):
        return False
    return (
        isinstance(manifest, dict)
        and manifest.get("name") == name
        and manifest.get("repository") == snapshot.repository
        and manifest.get("revision") == snapshot.revision
    )


def snapshot_fetch_instructions(name, data_dir):
    """Describe how to request a managed snapshot after resolving any override."""
    snapshot = _SNAPSHOTS[name]
    command = ["mhctools", "fetch", name]
    if snapshot.acceptance_required:
        command.append("--accept-license")
    if data_dir is not None:
        command.extend(["--data-dir", str(data_path(data_dir))])
    action = "If authorized, run" if snapshot.acceptance_required else "Run"
    return f"{action} `{shlex.join(command)}` for a managed copy."


def _snapshot_status(name, data_dir=None, explicit=None):
    snapshot = _SNAPSHOTS[name]
    overrides = [("explicit path", explicit)]
    if name == "eramer":
        overrides.append(("ERAMER_PWM", os.environ.get("ERAMER_PWM")))
    overrides.append((snapshot.environment_variable,
                      os.environ.get(snapshot.environment_variable)))
    for source, value in overrides:
        if not value:
            continue
        path = Path(value).expanduser().resolve()
        if source == "ERAMER_PWM" or (name == "eramer" and path.is_file()):
            missing = [] if path.is_file() else ["PWM file"]
        else:
            missing = _missing_snapshot_paths(path, snapshot)
        detail = f"Using {name} from {source}"
        if missing:
            detail = (f"{name} from {source} at {path} is incomplete. The following files are missing "
                      f"({', '.join(missing)}). "
                      f"Restore those files or remove the override first. "
                      f"{snapshot_fetch_instructions(name, data_dir)}")
        return ArtifactStatus(
            name=name, status="missing" if missing else "ready",
            manager="user", version="unknown", path=str(path), fetchable=True,
            detail=detail,
        )

    # Resolve HOME at lookup time, not while importing the snapshot registry.
    for candidate in common_checkout_paths(*snapshot.checkout_names):
        if _snapshot_is_valid(candidate, snapshot):
            return ArtifactStatus(
                name=name, status="ready", manager="user", version="unknown",
                path=str(candidate.resolve()), fetchable=True,
                detail="Using an existing user-managed upstream installation",
            )

    path = managed_path(name, data_dir=data_dir)
    ready = managed_snapshot_is_valid(name, path)
    detail = "Pinned upstream snapshot managed by mhctools"
    if not ready:
        detail = snapshot_problem(path, snapshot) if path.exists() else f"No managed snapshot at {path}."
        if snapshot.environment_variable:
            detail += f" Set {snapshot.environment_variable} to a complete installation."
        detail += " " + snapshot_fetch_instructions(name, data_dir)
    if snapshot.unlicensed:
        detail += (" The upstream project publishes no license, so the initial fetch "
                   "requires explicit --accept-license (%s)"
                   % snapshot.license_url)
    elif snapshot.acceptance_required:
        detail += " The initial fetch requires explicit acceptance of %s (%s)" % (
            snapshot.license_name, snapshot.license_url)
    if name == "mixtcrpred" and ready:
        detail += _mixtcrpred_catalog_suffix(path)
    return ArtifactStatus(
        name=name,
        status="ready" if ready else "missing",
        manager="mhctools",
        version=snapshot.revision,
        software_version=snapshot.revision if ready else "",
        path=str(path),
        fetchable=True,
        detail=detail,
    )


def resolve_artifact_path(name, explicit=None, data_dir=None):
    """Select complete snapshot assets using the inventory's discovery policy.

    Parameters
    ----------
    name : str
        Snapshot-backed artifact name, such as ``deeptap`` or ``nettcr``.
    explicit : path-like, optional
        Constructor override. Takes precedence over the artifact's environment
        variable. Invalid overrides raise instead of selecting another install.
    data_dir : path-like, optional
        Base directory for managed snapshots. Complete conventional user
        checkouts still take precedence, as in :func:`artifact_status`.

    Returns
    -------
    pathlib.Path
        Validated checkout root, or the PWM file for ERAMER. Automatic checkouts
        must contain every required asset; managed snapshots also need matching
        provenance. This checks installation assets, not runtime dependencies.
    """
    canonical = _canonical_name(name)
    if canonical not in _SNAPSHOTS:
        raise ValueError("%s is not a snapshot-backed artifact" % name)
    status = _snapshot_status(canonical, data_dir=data_dir, explicit=explicit)
    if status.status != "ready":
        raise FileNotFoundError(status.detail)
    path = Path(status.path)
    return path / "PWM.xlsx" if canonical == "eramer" and path.is_dir() else path


def resolve_manual_executable(name):
    """Find the manually selected launcher before checking managed releases.

    Parameters
    ----------
    name : str
        Name of a manually installable command-line predictor.

    Returns
    -------
    str or None
        Launcher path or None if no manual installation takes precedence.
        A standalone native netChop on PATH is a fallback after managed
        releases. Use :func:`artifact_status` for the final selection.

    Raises
    ------
    ValueError
        If the predictor is unsupported or the installation path is invalid.
    OSError
        If a dedicated launcher setting is unusable.
    """
    name = _canonical_name(name)
    if name not in _MANUAL_EXECUTABLES:
        raise ValueError(f"{name!r} is not a manually installed command-line predictor")
    if name == "netchop":
        from .netchop import manual_netchop_dir, netchop_setup_message
        root = manual_netchop_dir()
        if root is None and os.getenv("NETCHOP_HOME"):
            raise FileNotFoundError(netchop_setup_message())
        return str(root / "bin" / "netChop") if root else None
    if name == "netmhcpan":
        from .netmhc_pan import manual_netmhcpan
        path = manual_netmhcpan()
        if path is None and os.getenv("NETMHCPAN_EXECUTABLE"):
            raise FileNotFoundError(
                f"NETMHCPAN_EXECUTABLE={os.environ['NETMHCPAN_EXECUTABLE']!r} does not resolve "
                "to an executable netMHCpan launcher. Correct or unset NETMHCPAN_EXECUTABLE "
                "to allow managed discovery.")
        return path
    if name == "mixmhcpred":
        if not os.getenv("MIXMHCPRED_PATH") and not shutil.which("MixMHCpred"):
            return None
        from .mixmhcpred import resolve_mixmhcpred_path
        return resolve_mixmhcpred_path()
    if name == "hlapollo":
        if not os.getenv("HLAPOLLO_PATH") and not shutil.which("HLA-Apollo"):
            return None
        from .hlapollo import resolve_hlapollo_path
        return resolve_hlapollo_path()

    definition = _MANUAL_EXECUTABLES[name]
    for variable in definition.get("environment_variables", ()):
        configured = os.getenv(variable)
        if configured:
            path = shutil.which(os.path.expanduser(configured))
            if path is None:
                raise FileNotFoundError(
                    f"{variable}={configured!r} does not resolve to an executable. "
                    f"Correct or unset {variable} to allow PATH discovery.")
            return os.path.abspath(path)
    executables = definition["executables"]
    # The upstream bundle puts a macOS binary and its Linux sibling side by side.
    if name == "mixmhc2pred" and sys.platform.startswith("linux"):
        executables = executables[::-1]
    for executable in executables:
        path = shutil.which(executable)
        if path:
            return os.path.abspath(path)
    return None


def _manual_executable_status(name):
    detail = str(_MANUAL_EXECUTABLES[name]["detail"])
    path = resolve_manual_executable(name)
    version = ""
    if name == "netmhcpan":
        from .netmhc_pan import installed_netmhcpan_version
        version = installed_netmhcpan_version(path) if path else ""
        detail += ". Check NETMHCPAN_EXECUTABLE or NETMHC_BUNDLE_HOME/bin"
    return ArtifactStatus(
        name=name,
        status="ready" if path else "missing",
        manager="manual",
        version=version or ("unknown" if path else ""),
        software_version=version,
        model_name=name if name == "netmhcpan" else "",
        path=os.path.abspath(path) if path else "",
        fetchable=False,
        detail=detail,
    )


def _all_names():
    return {
        "phagescout", *BUNDLES, *PACKAGED_MODELS, *_VERIFIED_INSTALLATIONS,
        *_STATUS_FUNCTIONS, *_SNAPSHOTS, *_MANUAL_EXECUTABLES,
    }


def artifact_status(name, data_dir=None):
    """Return the current status for a named predictor's artifacts."""
    canonical = _canonical_name(name)
    if canonical in BUNDLES:
        return bundle_status(canonical, data_dir)
    if canonical in PACKAGED_MODELS:
        return packaged_model_status(canonical)
    if canonical in _VERIFIED_INSTALLATIONS:
        return verified_installation_status(canonical)
    if canonical == "phagescout":
        from .phagescout_artifacts import status
        return status(data_dir)
    if canonical in _SNAPSHOTS:
        return _snapshot_status(canonical, data_dir=data_dir)
    if canonical in _MANUAL_EXECUTABLES:
        try:
            manual = _manual_executable_status(canonical)
        except (OSError, ValueError) as error:
            return ArtifactStatus(
                name=canonical, status="missing", manager="manual", version="",
                path="", fetchable=False, detail=str(error))
        if manual.status == "ready":
            return manual
        from .dtu import PROGRAMS, iter_dtu_installations
        if canonical in PROGRAMS:
            installed = next(iter_dtu_installations(canonical, data_dir), None)
            if installed is not None:
                return installed
        if canonical == "netchop":
            from .netchop import default_netchop_execution, netchop_setup_message
            # A standalone PATH launcher is the native wrapper's last resort.
            path = shutil.which("netChop")
            if path and default_netchop_execution() == "native":
                return replace(manual, status="ready", path=os.path.abspath(path), version="unknown")
            if path or os.getenv("NETMHC_BUNDLE_HOME"):
                return replace(manual, detail=netchop_setup_message())
        return replace(manual, detail=_unfetchable_message(canonical, manual, data_dir=data_dir))
    try:
        status_function = _STATUS_FUNCTIONS[canonical]
    except KeyError:
        raise ValueError(
            unknown_choice_message("artifact", name, _all_names())
        ) from None
    return status_function()


def list_artifacts(names=None, data_dir=None):
    """List known packaged, native, managed, and manual artifacts."""
    if names is None:
        canonical_names = sorted(_all_names())
    else:
        canonical_names = []
        for name in names:
            canonical = _canonical_name(name)
            if canonical not in canonical_names:
                canonical_names.append(canonical)
    # Both PeptiVerse endpoints can share a multi-GB ESM2 checkpoint.
    esm_cache = {}
    return [
        verified_installation_status(name, esm_cache) if name in _VERIFIED_INSTALLATIONS
        else artifact_status(name, data_dir=data_dir) for name in canonical_names]


def _fetch_mhcflurry(name, download_name, relative_path, version=None):
    require_online("https://github.com/openvax/mhcflurry")
    executable = shutil.which("mhcflurry-downloads")
    if executable is None:
        raise RuntimeError(
            "The mhcflurry-downloads command is unavailable. Reinstall the "
            "mhcflurry package in this Python environment.")

    environment = os.environ.copy()
    command = [executable, "fetch"]
    if version is not None:
        # MHCflurry selects its storage directory at import time using this
        # environment variable. Passing --release alone can otherwise fetch a
        # historical release into the current release's directory.
        environment["MHCFLURRY_DOWNLOADS_CURRENT_RELEASE"] = str(version)
        command.extend(["--release", str(version)])
    command.append(download_name)
    # Keep MHCflurry's progress visible without corrupting ``fetch --json``
    # stdout, matching _run_git.
    # Each subprocess is wrapped separately so the message names the step that
    # actually failed; a single try reported a failed `path` lookup as a failed
    # download.
    try:
        _run_showing_progress(command, check=True, env=environment)
    except subprocess.CalledProcessError as error:
        # Surfaced as a clean ``error:`` line and exit 2 like every other
        # fetch failure, instead of a traceback and exit 1.
        raise RuntimeError(
            "MHCflurry failed to fetch %s%s" % (
                download_name, _process_failure_detail(error))) from error
    try:
        path_result = subprocess.run(
            [executable, "path", download_name],
            check=True,
            capture_output=True,
            text=True,
            env=environment,
        )
    except subprocess.CalledProcessError as error:
        raise RuntimeError(
            "MHCflurry downloaded %s but could not report its path%s" % (
                download_name, _process_failure_detail(error))) from error
    root = path_result.stdout.strip()
    path = os.path.abspath(os.path.join(root, relative_path))
    resolved_version = str(version) if version is not None else ""
    if not resolved_version:
        resolved_version = str(
            _mhcflurry_downloads().get_current_release() or "custom")
    status = mhcflurry_artifact_status(name, path, resolved_version, requested_version=version)
    if status.status != "ready":
        raise RuntimeError(status.detail)
    return status


def _mixtcrpred_catalog_suffix(path):
    """Summarize downloaded MixTCRpred model weights inside *path*."""
    try:
        from .mixtcrpred import partition_model_catalog
        catalog = partition_model_catalog(mixtcrpred_path=path)
        models = catalog.models
        downloaded = sum(model.status == "ready" for model in models)
        suffix = "; %d/%d pMHC model weights available" % (downloaded, len(models))
        if catalog.non_specific_models:
            suffix += (
                "; %d non-specific MHC target models excluded from "
                "single-allele catalog" % len(catalog.non_specific_models)
            )
        return suffix
    except (OSError, RuntimeError, ValueError):
        return ""


def _resolve_revision(name, snapshot, version):
    if version is None or version == "default":
        return snapshot.revision
    requested = str(version).strip().lower()
    if requested and snapshot.revision.lower().startswith(requested):
        return snapshot.revision
    raise ValueError(
        "%s is tested only at revision %s, not %s" % (
            name, snapshot.revision, version))


def _process_failure_detail(error):
    """Render a child process failure, keeping whatever it said about why."""
    detail = (error.stderr or "").strip()
    return " (%s exited %d)%s" % (
        os.path.basename(error.cmd[0]),
        error.returncode,
        ": %s" % detail if detail else "")


def _run_showing_progress(command, *, capture_output=False, **keywords):
    """Run *command* with its stdout redirected to mhctools' stderr.

    ``fetch --json`` promises that stdout carries nothing but JSON, so a
    child's progress output has to go to stderr. Handing the child
    ``sys.stderr`` directly requires a real file descriptor, which it does not
    have under ``contextlib.redirect_stderr``, pytest's capture, or any host
    that replaces the stream; relaying the captured output keeps the Python
    API usable in those callers at the cost of buffering progress.
    """
    if not capture_output:
        try:
            sys.stderr.fileno()
        except (AttributeError, OSError, ValueError):
            pass
        else:
            return subprocess.run(command, stdout=sys.stderr, **keywords)
    check = keywords.pop("check", False)
    keywords.setdefault("text", True)
    # stderr is captured too, so a failure here still carries the child's
    # explanation into CalledProcessError.stderr; relaying it keeps the
    # output the caller would have seen on a real descriptor.
    completed = subprocess.run(
        command, capture_output=True, errors="replace", **keywords)
    for stream, text in (
            (sys.stderr, completed.stdout), (sys.stderr, completed.stderr)):
        if text:
            stream.write(text)
    if check:
        completed.check_returncode()
    return completed


# Git uses the same exit status for transport, revision and permission errors.
# Retry only recognizable network failures from the pinned snapshot transfer.
TRANSIENT_GIT_ERRORS = (
    "ssl connection timeout",
    "connection timed out",
    "operation timed out",
    "connection reset by peer",
    "temporary failure in name resolution",
    "could not resolve host:",
) + tuple(f"the requested url returned error: {code}" for code in RETRYABLE_HTTP_STATUSES)


def _run_git(arguments, *, max_retries=0):
    executable = shutil.which("git")
    if executable is None:
        raise RuntimeError("git is required to fetch upstream model artifacts")
    for attempt in range(max_retries + 1):
        try:
            _run_showing_progress(
                [executable, *arguments], check=True, capture_output=bool(max_retries))
            return
        except subprocess.CalledProcessError as error:
            diagnostic = (error.stderr or "").lower()
            if (attempt == max_retries or error.returncode < 0
                    or not any(message in diagnostic for message in TRANSIENT_GIT_ERRORS)):
                raise
            delay = DEFAULT_RETRY_BACKOFF * 2**attempt
            logger.warning("Git snapshot transfer failed. Retrying in %gs (%d/%d)",
                           delay, attempt + 1, max_retries)
            time.sleep(delay)


def snapshot_problem(path, snapshot):
    """Explain why a managed checkout cannot be used or overwritten."""
    missing = _missing_snapshot_paths(path, snapshot)
    problem = ("missing " + ", ".join(missing) if missing else
               "invalid provenance in .mhctools-artifact.json")
    return f"Managed snapshot at {path} is incomplete ({problem}). Inspect and move it aside before refetching."


def _fetch_snapshot(name, version=None, data_dir=None, accept_license=False):
    snapshot = _SNAPSHOTS[name]
    revision = _resolve_revision(name, snapshot, version)
    target = managed_path(name, data_dir=data_dir)
    if target.exists():
        if managed_snapshot_is_valid(name, target):
            return ArtifactStatus(
                name=name,
                status="ready",
                manager="mhctools",
                version=revision,
                software_version=revision,
                path=str(target),
                fetchable=True,
                detail="Pinned upstream snapshot managed by mhctools",
            )
        raise RuntimeError(snapshot_problem(target, snapshot))

    if snapshot.acceptance_required and not accept_license:
        if snapshot.unlicensed:
            raise RuntimeError(
                "%s publishes no license: by default its authors reserve all "
                "rights and ask only to be cited. mhctools cannot grant "
                "permission to use it. Review %s and confirm your own use is "
                "authorized, then rerun with --accept-license (or "
                "accept_license=True)." % (name, snapshot.license_url))
        raise RuntimeError(
            "%s is distributed under the %s. Review %s, then rerun with "
            "--accept-license (or accept_license=True)." % (
                name, snapshot.license_name, snapshot.license_url))

    require_online(snapshot.repository)

    target.parent.mkdir(parents=True, exist_ok=True)
    temporary_root = Path(tempfile.mkdtemp(
        prefix=".%s-" % name, dir=str(target.parent)))
    checkout = temporary_root / "checkout"
    try:
        _run_git(("init", str(checkout)))
        _run_git(("-C", str(checkout), "remote", "add", "origin",
                  snapshot.repository))
        if snapshot.sparse_paths:
            mode = "--cone" if snapshot.sparse_cone else "--no-cone"
            _run_git((
                "-C", str(checkout), "sparse-checkout", "init", mode))
            _run_git((
                "-C", str(checkout), "sparse-checkout", "set", mode)
                + snapshot.sparse_paths)
        _run_git(("-C", str(checkout), "fetch", "--depth", "1",
                  "--filter=blob:none", "origin", revision),
                 max_retries=DEFAULT_MAX_RETRIES)
        # With blob filtering, checkout can also need the remote.
        _run_git(("-C", str(checkout), "checkout", "--detach", "FETCH_HEAD"),
                 max_retries=DEFAULT_MAX_RETRIES)
        executable = shutil.which("git")
        if executable is None:
            raise RuntimeError("git executable not found on PATH")
        result = subprocess.run(
            [executable, "-C", str(checkout), "rev-parse", "HEAD"],
            check=True,
            capture_output=True,
            text=True,
        )
        actual_revision = result.stdout.strip()
        if actual_revision != revision:
            raise RuntimeError(
                "Expected revision %s but git checked out %s" % (
                    revision, actual_revision))
        if not _snapshot_is_valid(checkout, snapshot):
            raise RuntimeError(
                "%s revision %s lacks files required by its mhctools wrapper"
                % (name, revision))

        manifest = {
            "license": (
                "none published" if snapshot.unlicensed
                else snapshot.license_name),
            # Nothing is "accepted" when upstream states no terms; record the
            # weaker thing that actually happened instead.
            "license_accepted": bool(
                snapshot.acceptance_required and accept_license
                and not snapshot.unlicensed),
            "unlicensed_use_acknowledged": bool(
                snapshot.unlicensed and accept_license),
            "license_url": snapshot.license_url,
            "name": name,
            "repository": snapshot.repository,
            "revision": revision,
            "sparse_paths": list(snapshot.sparse_paths),
        }
        with (checkout / ".mhctools-artifact.json").open("w") as output:
            json.dump(manifest, output, indent=2, sort_keys=True)
            output.write("\n")
        # The checked-out content is immutable and identified by the manifest;
        # discard git objects so large model blobs are not stored twice.
        shutil.rmtree(checkout / ".git")
        try:
            checkout.rename(target)
        except OSError as error:
            # A concurrent fetch got there first. Renaming onto its populated
            # directory raises ENOTEMPTY (EEXIST on some platforms), never
            # FileExistsError, so this recovery never ran and the process that
            # lost the race got a traceback instead of the winner's snapshot.
            if error.errno not in (errno.ENOTEMPTY, errno.EEXIST):
                raise
            if not managed_snapshot_is_valid(name, target):
                raise
    except subprocess.CalledProcessError as error:
        raise RuntimeError(
            "Could not fetch %s revision %s with git" % (name, revision)) from error
    finally:
        shutil.rmtree(temporary_root, ignore_errors=True)

    return ArtifactStatus(
        name=name,
        status="ready",
        manager="mhctools",
        version=revision,
        software_version=revision,
        path=str(target),
        fetchable=True,
        detail="Pinned upstream snapshot managed by mhctools",
    )


def _unfetchable_message(name, status, data_dir=None):
    """Explain a missing artifact mhctools cannot install, and what to do.

    Manual entries previously surfaced their inventory ``detail`` verbatim,
    which described the distribution but never named the environment variable
    or executable the wrapper actually looks for.
    """
    hints = []
    definition = _MANUAL_EXECUTABLES.get(name, {})
    variables = list(definition.get("environment_variables", ()))
    executables = list(definition.get("executables", ()))
    if variables:
        hints.append("set %s" % " or ".join(variables))
    if executables:
        hints.append("put %s on PATH" % " or ".join(executables))
    message = "%s is not installed and mhctools cannot fetch it: %s." % (
        name, status.detail.rstrip("."))
    from .dtu import PROGRAMS
    if name in PROGRAMS:
        command = ["mhctools", "install", name, "ARCHIVE"]
        if data_dir is not None:
            command.extend(["--data-dir", str(data_path(data_dir))])
        message += f" For a local licensed archive, run `{shlex.join(command)}`."
    if hints:
        # A separate sentence: several details already contain their own
        # clauses, and appending to them produced garbled instructions.
        # Only the leading character: str.capitalize() would lowercase the
        # rest, and these are case-sensitive variable and executable names.
        # The clauses carry no leading "or", which otherwise began the
        # sentence for the artifacts that have no environment variable.
        sentence = " or ".join(hints)
        message += " %s%s once installed." % (
            sentence[:1].upper(), sentence[1:])
    return message


def fetch(
        name,
        version=None,
        data_dir=None,
        accept_license=False,
        models=None,
        all_models=False,
        high_confidence=False,
        include_non_specific=False,
        runtime=False):
    """Fetch a predictor's external artifacts and return their status.

    Native download managers retain ownership of their files. Tested upstream
    snapshots are installed under :func:`data_path`. Predictors whose
    parameters are already packaged are successful no-ops. Pass ``runtime=True``
    to include verified MHCPrime, HLAIIPred or PREpiBind inference source.
    """
    canonical = _canonical_name(name)
    if runtime and canonical not in SOURCES:
        raise ValueError("--runtime applies only to mhcprime, hlaiipred and prepibind")
    model_selection = bool(models or all_models or high_confidence)
    if (model_selection or include_non_specific) and canonical != "mixtcrpred":
        raise ValueError(
            "Model selection is supported only for the mixtcrpred artifact")
    if canonical == "phagescout":
        from .phagescout_artifacts import fetch_profiles
        return fetch_profiles(version=version, data_dir=data_dir)
    if canonical in BUNDLES:
        status = install_model_bundle(canonical, version=version, data_dir=data_dir)
        if runtime and not status.software_version:
            inference_source(canonical, data_dir, download=True)
            return bundle_status(canonical, data_dir, use_cache=False)
        return status
    if canonical in ("mhcflurry", "mhcflurry-affinity"):
        # Ready is a no-op here too. Re-running otherwise restarted
        # MHCflurry's downloader, which then tells the user to delete the
        # models to re-download, and failed outright with exit 2 whenever
        # mhcflurry-downloads was off PATH even though the models were
        # already present.
        if version is None:
            current = artifact_status(canonical)
            if current.status == "ready":
                return current
            if os.getenv(MHCFLURRY_OVERRIDES[canonical]):
                raise RuntimeError(current.detail)
        download_name, relative_path = {
            "mhcflurry": ("models_class1_presentation", "models"),
            "mhcflurry-affinity": ("models_class1_pan", "models.combined"),
        }[canonical]
        return _fetch_mhcflurry(
            name=canonical,
            download_name=download_name,
            relative_path=relative_path,
            version=version,
        )
    if canonical in _SNAPSHOTS:
        current = _snapshot_status(canonical, data_dir=data_dir)
        if current.manager == "user" and current.status != "ready":
            raise FileNotFoundError(current.detail)
        if data_dir is None and version is None and current.status == "ready":
            status = current
        else:
            status = _fetch_snapshot(
                canonical,
                version=version,
                data_dir=data_dir,
                accept_license=accept_license,
            )
        if canonical == "mixtcrpred" and model_selection:
            from .mixtcrpred import fetch_models
            fetch_models(
                mixtcrpred_path=status.path,
                models=models,
                all_models=all_models,
                high_confidence=high_confidence,
                include_non_specific=include_non_specific,
            )
            base_detail = status.detail.split("; ", 1)[0]
            return replace(
                status,
                detail=base_detail + _mixtcrpred_catalog_suffix(status.path),
            )
        return status

    status = artifact_status(canonical, data_dir=data_dir)
    if status.status == "invalid" or (
            status.status == "missing" and (
                canonical in _MANUAL_EXECUTABLES or canonical in _VERIFIED_INSTALLATIONS
                or canonical in ("pepsickle", "repitope"))):
        raise RuntimeError(status.detail)
    if canonical == "pepsickle" and status.status == "configured":
        from .integrations import integration_status
        from .pepsickle import PEPSICKLE_SUBPROCESS_TIMEOUT_SECONDS
        probe = integration_status(status, timeout=PEPSICKLE_SUBPROCESS_TIMEOUT_SECONDS)
        if not probe.runnable:
            raise RuntimeError(f"Pepsickle worker check failed: {probe.detail}")
        status = replace(status, status="ready", version=probe.software_version,
                         detail=probe.detail, **probe.identity_fields())
    if status.status == "ready":
        if version is not None and version != status.version:
            suggestion = ""
            if canonical == "pepsickle":
                suggestion = (f". Selected {status.path}. Set PEPSICKLE_PYTHON to an interpreter "
                              "with the requested package version and rerun `mhctools predictors pepsickle`.")
            raise ValueError(
                "%s is managed by %s at version %s; mhctools cannot fetch "
                "version %s%s" % (
                    canonical, status.manager, status.version, version, suggestion))
        # Already available is a success for every tier. Whether mhctools
        # could have installed it is reported by ``manager``/``fetchable``,
        # not by failing a request whose goal is already met.
        return status
    raise RuntimeError(_unfetchable_message(canonical, status))
