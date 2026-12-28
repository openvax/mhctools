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

"""Subprocess execution, concurrency control, and sidecar Python resolution helpers."""

import errno
import logging
import os
from pathlib import Path
import shutil
import signal
import subprocess
from subprocess import Popen, CalledProcessError, STDOUT, TimeoutExpired
import tempfile
import time
import sys

from .hardware import detect_cpu_count

logger = logging.getLogger(__name__)

# Retry settings for Popen when the OS is out of process slots.
_POPEN_MAX_RETRIES = 5
_POPEN_BASE_DELAY = 1.0  # seconds, doubled each retry


def resolve_sidecar_python(argument=None, environment_variable=None):
    """Select an executable Python without resolving virtualenv symlinks.

    Parameters
    ----------
    argument : path-like, optional
        Explicit interpreter path or command name. Takes precedence over the
        environment variable, then defaults to the running interpreter.
    environment_variable : str, optional
        Predictor-specific variable naming its interpreter.

    Returns
    -------
    str
        Absolute executable path, retaining a virtualenv's symlink so its
        packages remain available. Invalid explicit/configured values raise
        ``FileNotFoundError`` instead of falling back to another interpreter.
    """
    configured = os.environ.get(environment_variable) if environment_variable else None
    value = argument or configured or sys.executable
    path = Path(value).expanduser()
    executable = str(path.absolute()) if path.is_file() else shutil.which(str(path))
    if executable and os.access(executable, os.X_OK):
        return os.path.abspath(executable)
    source = "argument" if argument else environment_variable if configured else "sys.executable"
    raise FileNotFoundError(
        "Python does not exist or is not an executable file: %s (from %s)"
        % (value, source))


class AsyncProcess:
    """
    A thin wrapper around Popen which starts a process asynchronously,
    suppresses stdout printing, and raises an exception if the return code
    of wait() isn't 0
    """
    def __init__(
            self,
            args,
            suppress_stderr=False,
            redirect_stderr_to_stdout=False,
            redirect_stdout_file=None,
            cwd=None,
            env=None,
            terminate_process_group=False):
        assert len(args) > 0
        self.cmd = args[0]
        self.args = args
        self.suppress_stderr = suppress_stderr
        self.redirect_stderr_to_stdout = redirect_stderr_to_stdout
        self.redirect_stdout_file = redirect_stdout_file
        # cwd/env are passed straight through to Popen (None = inherit); used by
        # wrappers around tools that hardcode relative paths or need extra env.
        self.cwd = cwd
        self.env = env
        self.terminate_process_group = terminate_process_group
        self.process = None

    def start(self):
        with open(os.devnull, 'w') as devnull:
            stdout = (
                self.redirect_stdout_file if self.redirect_stdout_file
                else devnull)
            if self.suppress_stderr:
                stderr = devnull
            elif self.redirect_stderr_to_stdout:
                stderr = STDOUT
            else:
                stderr = None
            delay = _POPEN_BASE_DELAY
            for attempt in range(_POPEN_MAX_RETRIES):
                try:
                    self.process = Popen(
                        self.args, stdout=stdout, stderr=stderr,
                        cwd=self.cwd, env=self.env,
                        start_new_session=self.terminate_process_group)
                    return
                except OSError as e:
                    if e.errno != errno.EAGAIN and not isinstance(
                            e, BlockingIOError):
                        raise
                    if attempt == _POPEN_MAX_RETRIES - 1:
                        raise
                    logger.warning(
                        "Resource temporarily unavailable starting "
                        "%s (attempt %d/%d), retrying in %.1fs",
                        self.cmd, attempt + 1, _POPEN_MAX_RETRIES,
                        delay)
                    time.sleep(delay)
                    delay *= 2

    def poll(self):
        """
        Peeks at whether the process is done or not, without
        waiting for it. Leaves exception handling and such to wait().
        """
        if self.process is None:
            self.start()
        process = self.process
        assert process is not None
        return process.poll()

    def _terminate(self, grace_seconds):
        """Terminate owned processes, including children after the leader exits."""
        process = self.process
        if process is None:
            return
        if self.terminate_process_group and os.name == "posix":
            # start_new_session makes this PID the group ID. getpgid(pid) can
            # fail after the leader exits while its children are still alive.
            process_group = process.pid
            deadline = time.monotonic() + grace_seconds

            def signal_group(signum):
                while True:
                    process.poll()
                    try:
                        os.killpg(process_group, signum)
                        return
                    except PermissionError:
                        # macOS rejects zombie-only groups. Give the leader
                        # and other members time to be reaped, within the same
                        # grace period. Persistent permission errors still raise.
                        remaining = deadline - time.monotonic()
                        if remaining <= 0:
                            raise
                        time.sleep(min(0.05, remaining))

            try:
                signal_group(signal.SIGTERM)
                while True:
                    signal_group(0)
                    remaining = deadline - time.monotonic()
                    if remaining <= 0:
                        signal_group(signal.SIGKILL)
                        break
                    time.sleep(min(0.05, remaining))
            except ProcessLookupError:
                pass  # The entire group has already exited.
            process.wait()
            return
        process.terminate()
        try:
            process.wait(timeout=grace_seconds)
        except TimeoutExpired:
            process.kill()
            process.wait()

    def wait(self, timeout=None, terminate_grace_seconds=5):
        if self.process is None:
            self.start()
        process = self.process
        assert process is not None
        try:
            ret_code = process.wait(timeout=timeout)
        except TimeoutExpired:
            self._terminate(terminate_grace_seconds)
            raise
        logger.debug(
            "%s finished with return code %s",
            self.cmd,
            ret_code)
        if ret_code:
            raise CalledProcessError(ret_code, self.cmd)
        return ret_code

# TensorFlow 2.16 replaced the bundled Keras 2 with Keras 3. From that release
# on, the Keras 2 API is only reachable through the separate `tf-keras` package.
_LEGACY_KERAS_PROBE = """
import tensorflow as tf
if tuple(int(part) for part in tf.__version__.split(".")[:2]) < (2, 16):
    import tensorflow.keras  # noqa: F401  -- still Keras 2 natively
else:
    import tf_keras  # noqa: F401  -- the Keras 2 shim that modern TF needs
"""

def legacy_keras_environment():
    """Copy the host environment with overridable Keras 2 and quiet TF defaults.

    Used by both runtime probes and predictor subprocesses so they load the
    same Keras API without modifying the host process environment.
    """
    env = dict(os.environ)
    env.setdefault("TF_USE_LEGACY_KERAS", "1")
    env.setdefault("TF_CPP_MIN_LOG_LEVEL", "3")
    return env


def legacy_keras_runtime_available(python_executable, timeout=120):
    """
    Whether `python_executable` can load Keras 2 era models.

    DeepImmuno and TLimmuno2 ship weights that only load under Keras 2. On
    TensorFlow >= 2.16 that API lives in the separate `tf-keras` package,
    reached through `TF_USE_LEGACY_KERAS=1`.

    Importing `tensorflow.keras` is not a sufficient probe: when `tf-keras` is
    missing, modern TensorFlow resolves that name to Keras 3 and the import
    succeeds, only for the weights to fail to load later. So probe `tf_keras`
    itself, which separates all three states — present and compatible, present
    but mismatched with TensorFlow (raises), and absent (raises) — while still
    accepting a genuinely old TensorFlow that has Keras 2 built in.

    Callers use this to skip when the runtime is absent or incompatible,
    instead of letting the sidecar surface it as a prediction failure.

    Parameters
    ----------
    python_executable : str
        Interpreter to probe.

    timeout : int
        Seconds to allow; importing TensorFlow is slow on a cold cache.

    Returns
    -------
    bool
    """
    return legacy_keras_runtime_error(python_executable, timeout=timeout) is None


def legacy_keras_runtime_error(python_executable, timeout=120):
    """Return the Keras 2 compatibility error, or None for a successful probe."""
    return interpreter_error(
        python_executable, _LEGACY_KERAS_PROBE, timeout=timeout,
        env=legacy_keras_environment())

def python_imports_available(
        python_executable, module_names, timeout=120, env=None):
    """
    Whether `python_executable` can import every module in `module_names`.

    Sidecar wrappers run an out-of-process interpreter that defaults to the one
    running mhctools, which need not have the sidecar's dependencies. Locating
    a checkout or a model artifact says nothing about that: a missing
    third-party import surfaces much later, as a failed prediction. Callers use
    this to establish runnability up front and skip when it is absent.

    Parameters
    ----------
    python_executable : str
        Interpreter to probe.

    module_names : sequence of str
        Modules that must all import successfully.

    timeout : int
        Seconds to allow; these are heavy imports on a cold cache.

    env : dict, optional
        Environment for the probe. Pass whatever the caller's sidecar runs
        with: a probe under a different environment can see modules the
        sidecar cannot. `PYTHONNOUSERSITE=1` is the case that bites, since it
        hides `pip install --user` packages from the sidecar but not from an
        ambient probe. Defaults to inheriting this process's environment.

    Returns
    -------
    bool
    """
    return python_import_error(python_executable, module_names, timeout=timeout, env=env) is None


def python_import_error(python_executable, module_names, timeout=120, env=None):
    """Return the interpreter's import failure, or None if all modules imported."""
    if isinstance(module_names, str):
        raise TypeError(
            "module_names must be a sequence of module names, not a string; "
            "got %r" % (module_names,))
    source = "".join("import %s\n" % name for name in module_names)
    return interpreter_error(
        python_executable, source, timeout=timeout, env=env)


def interpreter_error(python_executable, source, timeout, env=None):
    """Run one bounded interpreter probe and retain its last error line."""
    try:
        result = subprocess.run(
            [python_executable, "-c", source],
            stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, text=True, errors="replace",
            env=env, timeout=timeout)
    except subprocess.TimeoutExpired:
        return f"Probe timed out after {timeout:g} seconds. Retry with a longer --timeout."
    except (OSError, subprocess.SubprocessError) as error:
        return f"Cannot launch {python_executable}. {error}. Check the interpreter path and permissions."
    if result.returncode == 0:
        return None
    lines = (result.stderr or "").strip().splitlines()
    reason = lines[-1][-500:] if lines else "No diagnostic output"
    return f"Interpreter exited with code {result.returncode}. {reason}"

def run_command(args, timeout=None, terminate_grace_seconds=5, **kwargs):
    """
    Given a list whose first element is a command name, followed by arguments,
    execute it and show timing info.
    """
    assert len(args) > 0
    start_time = time.time()
    process = AsyncProcess(args, **kwargs)
    process.wait(
        timeout=timeout, terminate_grace_seconds=terminate_grace_seconds)
    elapsed_time = time.time() - start_time
    logger.info("%s took %0.4f seconds", args[0], elapsed_time)

class DeferredOutputFile:
    """File-like output path opened lazily so large command batches do not exhaust FDs.

    Reserves a unique path on disk via ``tempfile.mkstemp`` and closes the
    descriptor immediately. Subprocess runners open the file right before
    spawning a child and close it as soon as that child exits; direct
    ``write``/``seek``/``read``/``close`` calls work transparently for tests
    and legacy callers.
    """

    def __init__(self, prefix="", suffix="", dir=None, allele_aliases=None):
        fd, path = tempfile.mkstemp(prefix=prefix, suffix=suffix, dir=dir)
        os.close(fd)
        self.name = path
        self._handle = None
        self.allele_aliases = dict(allele_aliases) if allele_aliases else None

    @property
    def closed(self):
        return self._handle is None or self._handle.closed

    def open(self, mode="w+"):
        if self._handle is None or self._handle.closed:
            self._handle = open(self.name, mode)
        return self._handle

    def fileno(self):
        return self.open("w+").fileno()

    def write(self, data):
        return self.open("w+").write(data)

    def writelines(self, lines):
        return self.open("w+").writelines(lines)

    def flush(self):
        if self._handle is not None and not self._handle.closed:
            self._handle.flush()

    def seek(self, offset, whence=0):
        handle = self._handle
        if handle is None or handle.closed:
            handle = self.open("r")
        return handle.seek(offset, whence)

    def read(self, size=-1):
        handle = self._handle
        if handle is None or handle.closed:
            handle = self.open("r")
        return handle.read(size)

    def close(self):
        if self._handle is not None:
            try:
                self._handle.close()
            finally:
                self._handle = None

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc_val, exc_tb):
        self.close()
        return False


def run_multiple_commands_redirect_stdout(
        multiple_args_dict,
        print_commands=True,
        process_limit=-1,
        polling_freq=0.5,
        **kwargs):
    """
    Run multiple shell commands in parallel, write each of their
    stdout output to files associated with each command.

    On failure or interruption, stop and reap every active command before
    propagating the original error. Commands own their process groups by
    default so POSIX cleanup also reaches descendants. Caller-owned open
    output files remain owned by the caller; :class:`DeferredOutputFile`
    entries are opened right before spawn and closed when each process exits.

    Parameters
    ----------
    multiple_args_dict : dict
        A dictionary whose keys are files (open file objects or
        :class:`DeferredOutputFile` instances) and values are args lists.
        Run each args list as a subprocess and write stdout to the
        corresponding file.

    print_commands : bool
        Print shell commands before running them.

    process_limit : int
        Limit the number of concurrent processes to this number. 0
        if there is no limit, -1 to use max number of processors

    polling_freq : float
        Maximum number of seconds between checking for done processes when
        waiting on active commands. Polling uses adaptive backoff starting at
        5 ms up to ``polling_freq``.
    """
    assert len(multiple_args_dict) > 0
    assert all(len(args) > 0 for args in multiple_args_dict.values())
    assert all(hasattr(f, 'name') for f in multiple_args_dict)
    if process_limit < 0:
        process_limit = detect_cpu_count()
        logger.debug("Using %d processes", process_limit)
    kwargs.setdefault("terminate_process_group", True)

    max_poll = max(0.0, float(polling_freq))
    initial_poll = min(0.005, max_poll) if max_poll > 0 else 0.0

    start_time = time.time()
    active = []

    def _reap_finished():
        """Remove, wait() on, and close deferred outputs for completed processes."""
        still_running = []
        reaped = False
        for p, deferred in active:
            if p.poll() is not None:
                reaped = True
                try:
                    p.wait()
                finally:
                    if deferred is not None:
                        deferred.close()
            else:
                still_running.append((p, deferred))
        active[:] = still_running
        return reaped

    try:
        for f, args in multiple_args_dict.items():
            # Wait until we're below the limit before starting a new process.
            poll_delay = initial_poll
            while process_limit and len(active) >= process_limit:
                if _reap_finished():
                    poll_delay = initial_poll
                elif len(active) >= process_limit and poll_delay > 0:
                    time.sleep(poll_delay)
                    poll_delay = min(poll_delay * 2.0, max_poll)

            deferred = f if isinstance(f, DeferredOutputFile) else None
            stdout_handle = deferred.open("w+") if deferred is not None else f
            p = AsyncProcess(args, redirect_stdout_file=stdout_handle, **kwargs)
            # Register before startup/logging so either failure cleans up all
            # children, including the command that has just started.
            active.append((p, deferred))
            if print_commands:
                logger.debug("Running command: %s", " ".join(p.args))
            p.start()

        # Observe failures in any position without blocking on an earlier job.
        poll_delay = initial_poll
        while active:
            if _reap_finished():
                poll_delay = initial_poll
            elif active and poll_delay > 0:
                time.sleep(poll_delay)
                poll_delay = min(poll_delay * 2.0, max_poll)
    except BaseException as error:
        for p, deferred in active:
            if p.process is not None:
                try:
                    p._terminate(grace_seconds=5)
                except BaseException as cleanup_error:
                    error.add_note("Cleanup failed for %s: %s" % (p.cmd, cleanup_error))
            if deferred is not None:
                try:
                    deferred.close()
                except BaseException as close_error:
                    error.add_note("Close failed for %s: %s" % (deferred.name, close_error))
        raise

    elapsed_time = time.time() - start_time
    logger.info(
        "Ran %d commands in %0.4f seconds",
        len(multiple_args_dict),
        elapsed_time)
