#!/usr/bin/env python3
"""Run installed legacy NetMHC tools in the integration-test Linux runtime."""

import math
import os
from pathlib import Path
import signal
import subprocess
import sys
from uuid import uuid4


DEFAULT_STARTUP_TIMEOUT = 30.0
STARTUP_TIMEOUT_ENV = "MHCTOOLS_DOCKER_STARTUP_TIMEOUT"


def resolve_startup_timeout(startup_timeout=None):
    """Return a positive finite timeout (seconds) for container creation."""
    raw = (
        os.environ.get(STARTUP_TIMEOUT_ENV)
        if startup_timeout is None else startup_timeout
    )
    if raw is None or (isinstance(raw, str) and not raw.strip()):
        return DEFAULT_STARTUP_TIMEOUT
    try:
        value = float(raw)
    except (TypeError, ValueError) as error:
        raise ValueError(
            "%s must be a positive number of seconds, got %r"
            % (STARTUP_TIMEOUT_ENV, raw)
        ) from error
    if not math.isfinite(value) or value <= 0:
        raise ValueError(
            "%s must be a positive finite number of seconds, got %r"
            % (STARTUP_TIMEOUT_ENV, raw)
        )
    return value


def describe_exit_signal(exit_code):
    """Return a human-readable POSIX signal description for exit codes > 128."""
    if exit_code is None or exit_code <= 128:
        return ""
    signum = exit_code - 128
    try:
        name = signal.Signals(signum).name
    except ValueError:
        name = "signal %d" % signum
    return "signal %d (%s)" % (signum, name)


def inspect_failed_container(name, start_returncode, inspect_timeout=2.0):
    """Inspect a non-zero exiting container before removal to retain diagnostics.

    Captures platform, state, exit code, OOMKilled flag, and Docker runtime
    error so intermittent QEMU/emulation crashes retain guest context without
    masking the predictor's exit status.
    """
    signal_note = describe_exit_signal(start_returncode)
    fmt = "{{.Platform}}|{{.State.Status}}|{{.State.ExitCode}}|{{.State.OOMKilled}}|{{.State.Error}}"
    try:
        inspected = subprocess.run(
            ["docker", "inspect", "--format", fmt, name],
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            timeout=inspect_timeout,
        )
    except (OSError, subprocess.TimeoutExpired) as error:
        summary = "Docker container %s exited with status %d" % (
            name, start_returncode)
        if signal_note:
            summary += " [%s]" % signal_note
        return "%s; container inspect unavailable: %s" % (summary, error)

    if inspected.returncode != 0:
        detail = (inspected.stderr or inspected.stdout).strip()[-500:]
        summary = "Docker container %s exited with status %d" % (
            name, start_returncode)
        if signal_note:
            summary += " [%s]" % signal_note
        return "%s; docker inspect failed: %s" % (
            summary, detail or "no output")

    raw = inspected.stdout.strip()
    parts = raw.split("|", 4)
    if len(parts) != 5:
        return "Docker container %s exited with status %d; inspect=%s" % (
            name, start_returncode, raw[-500:])

    platform_name, status, exit_code, oom_killed, state_error = parts
    fields = [
        "container=%s" % name,
        "platform=%s" % (platform_name or "unknown"),
        "status=%s" % (status or "unknown"),
        "exit_code=%s" % (exit_code or start_returncode),
        "oom_killed=%s" % (oom_killed or "unknown"),
    ]
    if signal_note:
        fields.append("signal=%s" % signal_note)
    if state_error:
        fields.append("error=%s" % state_error)
    return "Docker container failure diagnostics: " + " ".join(fields)


def run_container(arguments, startup_timeout=None):
    """Own the container independently of the attached Docker client."""
    timeout = resolve_startup_timeout(startup_timeout)
    name = "mhctools-netmhc-" + uuid4().hex

    def interrupted(signum, frame):
        raise SystemExit(128 + signum)

    previous = signal.signal(signal.SIGTERM, interrupted)
    returncode = 1
    try:
        # Create before starting: interruption during creation cannot leave a
        # running container whose identity the launcher has not recorded yet.
        # Bound container creation so a stalled Docker engine surfaces promptly
        # while keeping prediction runtime in `docker start --attach` separate.
        try:
            returncode = subprocess.run(
                ["docker", "create", "--name", name] + arguments,
                stdout=subprocess.DEVNULL,
                timeout=timeout,
            ).returncode
        except subprocess.TimeoutExpired as error:
            print(
                "Timed out after %gs waiting for Docker container startup "
                "(`docker create` for %s); the Docker engine may be stalled "
                "or unresponsive (%s)" % (timeout, name, error),
                file=sys.stderr,
            )
            returncode = 124
        if returncode == 0:
            returncode = subprocess.call(["docker", "start", "--attach", name])
            if returncode != 0:
                print(
                    inspect_failed_container(name, returncode),
                    file=sys.stderr,
                )
    finally:
        signal.signal(signal.SIGTERM, signal.SIG_IGN)
        try:
            removed = subprocess.run(
                ["docker", "rm", "--force", name], stdout=subprocess.DEVNULL,
                # Finish within the batch runner's five-second signal grace.
                stderr=subprocess.PIPE, text=True, timeout=3)
            if removed.returncode and "No such container" not in removed.stderr:
                print("Could not remove %s: %s" % (name, removed.stderr[-500:].strip()),
                      file=sys.stderr)
                returncode = returncode or 1
        except (OSError, subprocess.TimeoutExpired) as error:
            print("Could not remove %s: %s" % (name, error), file=sys.stderr)
            returncode = returncode or 1
        finally:
            signal.signal(signal.SIGTERM, previous)
    return returncode


def main():
    if len(sys.argv) < 2 or sys.argv[1] not in ("netMHC-3.4", "netMHCcons"):
        raise SystemExit("Usage: run_netmhc.py {netMHC-3.4,netMHCcons} [arguments]")
    configured = os.environ.get("NETMHC_BUNDLE_HOME")
    if not configured:
        raise SystemExit("Set NETMHC_BUNDLE_HOME to your installed licensed bundle")
    bundle = Path(configured).expanduser().resolve()
    backend = sys.argv[1]
    if not (bundle / "bin" / backend).is_file():
        raise SystemExit("Missing bundle launcher: %s" % (bundle / "bin" / backend))
    command = [
        "--pull", "never",
        "--platform", "linux/amd64", "--network", "none", "--read-only",
        "--cap-drop", "ALL", "--security-opt", "no-new-privileges",
        "--tmpfs", "/tmp:rw,nosuid,size=256m",
        "--volume", "%s:/netmhc-bundle:ro" % bundle,
    ]
    arguments = []
    # Predictors pass input files by absolute path. Mount just those files;
    # all upstream scratch data stays inside the disposable container.
    original_arguments = sys.argv[2:]
    for index, argument in enumerate(original_arguments):
        path = Path(argument)
        if index and original_arguments[index - 1] == "-tdir":
            arguments.append("/tmp/netmhc")
        elif path.is_file():
            destination = "/inputs/%d%s" % (index, path.suffix)
            command.extend(("--volume", "%s:%s:ro" % (path.resolve(), destination)))
            arguments.append(destination)
        else:
            arguments.append(argument)
    command.extend((
        os.environ.get("MHCTOOLS_LEGACY_NETMHC_IMAGE", "mhctools-test-netmhc-legacy:1"),
        "/bin/sh", "-c", 'mkdir -p /tmp/netmhc; exec "$@"', "sh",
        "/netmhc-bundle/bin/%s" % backend,
    ))
    try:
        startup_timeout = resolve_startup_timeout()
    except ValueError as error:
        raise SystemExit(str(error))
    return run_container(command + arguments, startup_timeout=startup_timeout)


if __name__ == "__main__":
    sys.exit(main())
