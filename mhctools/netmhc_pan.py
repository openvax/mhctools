# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#       http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

"""Auto-detecting wrapper for NetMHCpan 2.8, 3.0, and 4.x executables."""

import logging
import os
from pathlib import Path
import re
import shutil
import subprocess

from .base_predictor import DEFAULT_CLASS_I_PEPTIDE_LENGTHS
from .netmhc_pan28 import NetMHCpan28
from .netmhc_pan3 import NetMHCpan3
from .netmhc_pan4 import NetMHCpan4
from .netmhc_pan41 import NetMHCpan41
from .netmhc_pan42 import NetMHCpan42
from .parsing import netmhcpan_version_from_banner

logger = logging.getLogger(__name__)

# Maps (major, minor) version tuple to the predictor class.
# Checked in order; the last entry is the fallback for any 4.x not
# explicitly listed (future-proofing).
_VERSION_MAP = [
    ((2, 8), NetMHCpan28),
    ((3, 0), NetMHCpan3),
    ((4, 0), NetMHCpan4),
    ((4, 1), NetMHCpan41),
    ((4, 2), NetMHCpan42),
]


def resolve_netmhcpan():
    """Locate the automatic wrapper's executable without launching it.

    Returns
    -------
    str or None
        Explicit NETMHCPAN_EXECUTABLE, otherwise a generic or versioned
        launcher on PATH or under NETMHC_BUNDLE_HOME/bin, then a managed install.
    """
    from .dtu import managed_executable
    path = manual_netmhcpan()
    if path or os.getenv("NETMHCPAN_EXECUTABLE"):
        return path
    return managed_executable("netMHCpan")


def manual_netmhcpan():
    """Find a user-provided executable without consulting managed releases."""
    explicit = os.getenv("NETMHCPAN_EXECUTABLE")
    if explicit:
        return shutil.which(os.path.expanduser(explicit))
    bundle = os.getenv("NETMHC_BUNDLE_HOME")
    names = ["netMHCpan"] + ["netMHCpan-%d.%d" % v for v, _ in reversed(_VERSION_MAP)]
    for name in names:
        path = shutil.which(name)
        if not path and bundle:
            path = shutil.which(str(Path(bundle).expanduser() / "bin" / name))
        if path:
            return path
    return None


def installed_netmhcpan_version(path):
    """Read the version file alongside a resolved launcher without executing it."""
    directory = Path(path).resolve().parent
    if directory.name == "bin":
        directory = directory.parent
    version_file = directory / "data" / "version"
    if not version_file.is_file():
        return ""
    with version_file.open(encoding="ascii", errors="replace") as handle:
        return netmhcpan_version_from_banner(handle.read(4096))


def probe_netmhcpan_version(program_name, timeout=10):
    """Parse a bounded version probe, including banners from nonzero exits."""
    result = subprocess.run(
        [program_name, "--version", os.devnull], capture_output=True, timeout=timeout)
    output = result.stdout + b"\n" + (getattr(result, "stderr", None) or b"")
    return netmhcpan_version_from_banner(output.decode("ascii", "ignore"))


def _parse_version(version_str):
    """Parse '4.2c' into (4, 2). Returns None on failure."""
    # strip trailing letter suffixes like 'b', 'c'
    cleaned = re.sub(r'[a-zA-Z]+$', '', version_str)
    parts = cleaned.split('.')
    try:
        return (int(parts[0]), int(parts[1]))
    except (IndexError, ValueError):
        return None


def NetMHCpan(
        alleles=None,
        program_name="netMHCpan",
        process_limit=-1,
        default_peptide_lengths=DEFAULT_CLASS_I_PEPTIDE_LENGTHS,
        extra_flags=(),
        max_peptides_per_file=10 ** 4,
        max_alleles_per_command="auto",
        mode="binding_affinity",
        num_workers=None,
        rank_calibrator=None,
        *, use_flanks=True, alanine_pad_flanks=True):
    """
    Auto-detecting wrapper for any installed version of NetMHCpan.

    Runs ``netMHCpan --version`` to detect the installed version and returns
    the appropriate predictor class. For unrecognized versions >= 4.1,
    falls back to the latest known class (which uses the header-driven
    auto-detecting parser).
    """
    if mode not in ("binding_affinity", "elution_score"):
        raise ValueError("Unsupported mode", mode)
    if program_name == "netMHCpan":
        resolved = resolve_netmhcpan()
        if not resolved:
            from .artifacts import artifact_status
            raise FileNotFoundError(artifact_status("netmhcpan").detail)
        if resolved != shutil.which("netMHCpan"):
            program_name = resolved
    else:
        from .dtu import predictor_command
        program_name = predictor_command(program_name)
    version_str = probe_netmhcpan_version(program_name)
    version_tuple = _parse_version(version_str) if version_str else None

    common_kwargs = {
        "alleles": alleles,
        "default_peptide_lengths": default_peptide_lengths,
        "program_name": program_name,
        "process_limit": process_limit,
        "extra_flags": extra_flags,
        "max_peptides_per_file": max_peptides_per_file,
        "max_alleles_per_command": max_alleles_per_command,
        "num_workers": num_workers,
        "rank_calibrator": rank_calibrator,
    }

    cls = dict(_VERSION_MAP).get(version_tuple) if version_tuple else None
    if cls is None:
        cls = _VERSION_MAP[-1][1]
        logger.warning(
            "NetMHCpan version %s not explicitly supported, falling back to %s "
            "(header-driven auto-detecting parser)",
            version_str or "unknown", cls.__name__)
    else:
        logger.info("Detected NetMHCpan %s, using %s", version_str, cls.__name__)
    if cls in (NetMHCpan28, NetMHCpan3):
        if mode != "binding_affinity":
            raise ValueError(
                "%s only supports mode='binding_affinity', got %r"
                % (cls.__name__, mode))
    else:
        common_kwargs["mode"] = mode
    if cls is NetMHCpan42:
        common_kwargs["use_flanks"] = use_flanks
        common_kwargs["alanine_pad_flanks"] = alanine_pad_flanks
    predictor = cls(**common_kwargs)
    if version_str:
        if predictor.predictor_version[-1:].isalpha() and predictor.predictor_version != version_str:
            raise ValueError(f"Expected {predictor.predictor_version} from {program_name}, got {version_str}")
        predictor.predictor_version = version_str
    return predictor
