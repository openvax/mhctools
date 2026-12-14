"""Per-process interpreter selection for the official MixMHCpred launcher."""

from contextlib import contextmanager
from dataclasses import asdict, dataclass
import json
import os
from pathlib import Path
import shlex
import shutil
import subprocess
from tempfile import TemporaryDirectory


_SETUP = ("Install numpy 'pandas>=2,<3' scipy logomaker matplotlib in a separate venv; "
          "set MIXMHCPRED_PYTHON to its Python executable or pass python_executable.")
_PROBE = """
import json, platform, sys
import numpy, pandas, scipy, logomaker, matplotlib
print(json.dumps(dict(
    reported_executable=sys.executable, python_version=platform.python_version(),
    pandas_version=pandas.__version__, numpy_version=numpy.__version__,
    scipy_version=scipy.__version__, logomaker_version=logomaker.__version__,
    matplotlib_version=matplotlib.__version__)))
"""


def _isolated_environment():
    environment = dict(os.environ)
    # Packages belong to the selected interpreter, not the caller's import path.
    environment.pop("PYTHONPATH", None)
    environment.pop("PYTHONHOME", None)
    environment.update(PYTHONNOUSERSITE="1", MPLBACKEND="Agg")
    return environment


@dataclass(frozen=True)
class MixMHCpredRuntime:
    """Verified interpreter and dependency versions for isolated inference."""

    python_executable: str
    reported_executable: str
    python_version: str
    pandas_version: str
    numpy_version: str
    scipy_version: str
    logomaker_version: str
    matplotlib_version: str

    def to_dict(self):
        """Return runtime diagnostics without conflating host and backend."""
        return asdict(self)

    @contextmanager
    def environment(self):
        """Bind upstream's python3 calls to this interpreter for one run.

        Keep the shim alive through nested PRIME execution. Do not change
        the parent PATH or assume the chosen executable is named python3.
        """
        with TemporaryDirectory(prefix="mhctools-mixmhcpred-python-") as directory:
            launcher = Path(directory) / "python3"
            launcher.write_text("#!/bin/sh\nexec " + shlex.quote(self.python_executable) + ' "$@"\n')
            launcher.chmod(0o755)
            environment = _isolated_environment()
            environment["PATH"] = directory + os.pathsep + environment.get("PATH", os.defpath)
            yield environment


def resolve_runtime(python_executable=None, timeout=30):
    """Resolve an explicit interpreter or MIXMHCPRED_PYTHON; otherwise inherit.

    Existing upstream/user launchers retain control when no interpreter is
    configured. An explicit selection is probed before any prediction runs.
    """
    candidate = python_executable if python_executable is not None else os.environ.get("MIXMHCPRED_PYTHON")
    if not candidate:
        return None
    executable = shutil.which(str(Path(candidate).expanduser()))
    if executable is None:
        raise FileNotFoundError("MixMHCpred backend Python was not found or is not executable: %s. %s"
                                % (candidate, _SETUP))
    # Resolving this symlink would escape a venv into its base interpreter.
    executable = str(Path(executable).absolute())
    try:
        completed = subprocess.run([executable, "-c", _PROBE],
                                   env=_isolated_environment(), capture_output=True,
                                   text=True, timeout=timeout)
    except (OSError, subprocess.TimeoutExpired) as error:
        raise RuntimeError("Could not probe MixMHCpred backend Python %s: %s. %s"
                           % (executable, error, _SETUP)) from error
    if completed.returncode:
        detail = (completed.stderr or completed.stdout).strip()[-1200:]
        raise RuntimeError("MixMHCpred backend dependencies failed at %s: %s. %s"
                           % (executable, detail, _SETUP))
    try:
        info = json.loads(completed.stdout)
        runtime = MixMHCpredRuntime(python_executable=executable, **info)
        pandas_major = int(runtime.pandas_version.split(".")[0])
    except (ValueError, TypeError, AttributeError) as error:
        raise RuntimeError("Invalid MixMHCpred runtime diagnostics from %s. %s"
                           % (executable, _SETUP)) from error
    if pandas_major >= 3:
        raise RuntimeError("MixMHCpred 3.0 requires backend pandas<3; selected %s has pandas %s. %s"
                           % (executable, runtime.pandas_version, _SETUP))
    return runtime


@contextmanager
def runtime_environment(runtime):
    """Enter an isolated runtime, or retain a user-managed launcher's behavior."""
    if runtime is None:
        yield None
    else:
        with runtime.environment() as environment:
            yield environment


def read_mafft_diagnostics(diag_dir):
    """Read captured MAFFT invocation diagnostics from ``diag_dir``.

    Parameters
    ----------
    diag_dir : path-like
        Directory created by :func:`mafft_diagnostic_environment`.

    Returns
    -------
    dict
        Keys ``executable``, ``called``, ``returncode``, and ``stderr_tail``.
    """
    root = Path(diag_dir)
    executable_file = root / "mafft.executable"
    invoked_file = root / "mafft.invoked"
    status_file = root / "mafft.status"
    stderr_file = root / "mafft.stderr"

    executable = (
        executable_file.read_text(encoding="utf-8", errors="replace").strip()
        if executable_file.is_file() else "")
    has_status = status_file.is_file()
    called = invoked_file.is_file() or has_status
    returncode = None
    if has_status:
        raw = status_file.read_text(encoding="utf-8", errors="replace").strip()
        try:
            returncode = int(raw)
        except ValueError:
            returncode = None
    stderr_tail = ""
    if stderr_file.is_file():
        data = stderr_file.read_bytes()
        stderr_tail = data[-2000:].decode("utf-8", errors="replace").strip()
    return {
        "executable": executable,
        "called": called,
        "returncode": returncode,
        "stderr_tail": stderr_tail,
    }


def format_mafft_diagnostics(diag_dir, alignment_path=None):
    """Format captured MAFFT and alignment-artifact diagnostics for errors.

    Parameters
    ----------
    diag_dir : path-like
        Directory created by :func:`mafft_diagnostic_environment`.
    alignment_path : path-like, optional
        Path to MixMHCpred's ``final_alignment.fasta`` output, if known.

    Returns
    -------
    str
        Multi-line diagnostic block detailing MAFFT status, stderr tail, and
        alignment file state.
    """
    info = read_mafft_diagnostics(diag_dir)
    lines = ["MAFFT diagnostics:"]
    if info["executable"]:
        lines.append("  executable: %s" % info["executable"])
    if not info["called"]:
        lines.append("  status: not invoked before failure")
    elif info["returncode"] is None:
        lines.append("  status: invoked (interrupted before exit)")
    else:
        lines.append("  exit_code: %s" % info["returncode"])
    if info["stderr_tail"]:
        lines.append("  stderr_tail: %s" % info["stderr_tail"])
    if alignment_path is not None:
        path = Path(alignment_path)
        if not path.exists():
            lines.append("  alignment_file: missing (%s)" % path)
        else:
            size = path.stat().st_size
            if size == 0:
                lines.append("  alignment_file: empty (0 bytes) at %s" % path)
            else:
                records = sum(
                    1 for line in path.read_text(
                        encoding="utf-8", errors="replace").splitlines()
                    if line.startswith(">")
                )
                lines.append(
                    "  alignment_file: %d bytes, %d FASTA record(s) at %s"
                    % (size, records, path))
    return "\n".join(lines)


@contextmanager
def mafft_diagnostic_environment(base_env=None):
    """Wrap ``mafft`` in a transparent per-run shim that captures diagnostics.

    MixMHCpred 3.0's ``code/main_sequences.py`` runs ``mafft ... 2>/dev/null``
    via ``shell=True`` without checking MAFFT's exit code. When MAFFT fails,
    ``final_alignment.fasta`` is empty and upstream crashes with an opaque
    ``IndexError: string index out of range`` in ``transform_allele``.

    This context manager resolves the real ``mafft`` binary on ``PATH``, fails
    early if absent, and prepends a temporary shim that invokes the real binary
    with stdout and exit status unchanged while recording stderr and exit code
    to a diagnostic directory.

    Parameters
    ----------
    base_env : mapping, optional
        Environment mapping to extend. Defaults to ``os.environ``.

    Yields
    ------
    tuple of (dict, Path)
        ``(environment, diag_dir)`` where ``environment`` has the shim directory
        prepended to ``PATH`` and ``diag_dir`` holds captured MAFFT logs.
    """
    environment = dict(os.environ if base_env is None else base_env)
    search_path = environment.get("PATH", os.defpath)
    real_mafft = shutil.which("mafft", path=search_path)
    if real_mafft is None:
        raise FileNotFoundError(
            "MixMHCpred allele-sequence alignment requires 'mafft' on PATH.")
    real_mafft = str(Path(real_mafft).absolute())

    with TemporaryDirectory(prefix="mhctools-mixmhcpred-mafft-") as directory:
        diag_dir = Path(directory)
        (diag_dir / "mafft.executable").write_text(real_mafft + "\n", encoding="utf-8")
        invoked_path = diag_dir / "mafft.invoked"
        status_path = diag_dir / "mafft.status"
        stderr_path = diag_dir / "mafft.stderr"
        shim = diag_dir / "mafft"
        shim.write_text(
            "#!/bin/sh\n"
            ": >%s\n"
            "%s \"$@\" 2>%s\n"
            "status=$?\n"
            "printf '%%s\\n' \"$status\" >%s\n"
            "exit \"$status\"\n" % (
                shlex.quote(str(invoked_path)),
                shlex.quote(real_mafft),
                shlex.quote(str(stderr_path)),
                shlex.quote(str(status_path)),
            ),
            encoding="utf-8",
        )
        shim.chmod(0o755)
        environment["PATH"] = str(diag_dir) + os.pathsep + search_path
        yield environment, diag_dir
