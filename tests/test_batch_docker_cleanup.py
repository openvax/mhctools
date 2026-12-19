"""Batch cancellation must reach containers, not just their host clients."""

import importlib.util
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
from types import SimpleNamespace

import pytest

from mhctools.process_helpers import run_multiple_commands_redirect_stdout


LAUNCHER = Path(__file__).resolve().parents[1] / "scripts/test-backends/run_netmhc.py"


def _load_launcher_module():
    spec = importlib.util.spec_from_file_location("run_netmhc_test", LAUNCHER)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    return module


def check_legacy_image(probe):
    """Skip unavailable prerequisites and surface actual container errors."""
    if probe.returncode == 125 and any(message in probe.stderr.lower() for message in (
            "cannot connect to the docker daemon", "failed to connect to the docker api",
            "error during connect")):
        pytest.skip(f"Docker daemon unavailable: {probe.stderr.strip()}")
    if "No such image" in probe.stderr or "Unable to find image" in probe.stderr:
        pytest.skip("Provision the legacy Docker runtime with setup_test_backends.py")
    assert probe.returncode == 0, probe.stderr


@pytest.fixture(scope="module")
def legacy_image():
    if not shutil.which("docker"):
        pytest.skip("Docker is not installed")
    image = os.environ.get("MHCTOOLS_LEGACY_NETMHC_IMAGE", "mhctools-test-netmhc-legacy:1")
    probe = subprocess.run(
        ["docker", "run", "--rm", "--pull", "never", "--platform", "linux/amd64",
         "--network", "none", image, "true"], capture_output=True, text=True, timeout=30)
    check_legacy_image(probe)
    return image


def test_legacy_image_skips_unreachable_daemon_but_fails_on_container_errors():
    with pytest.raises(pytest.skip.Exception, match="Docker daemon unavailable"):
        check_legacy_image(subprocess.CompletedProcess(
            ["docker"], 125, stderr="docker: Cannot connect to the Docker daemon at unix:///test"))
    with pytest.raises(AssertionError, match="invalid mount"):
        check_legacy_image(subprocess.CompletedProcess(
            ["docker"], 125, stderr="docker: Error response from daemon: invalid mount"))


def _bundle(tmp_path, source):
    bundle = tmp_path / "bundle"
    launcher = bundle / "bin/netMHCcons"
    launcher.parent.mkdir(parents=True)
    launcher.write_text("#!/bin/sh\n" + source)
    launcher.chmod(0o755)
    return bundle


@pytest.mark.requires_external_tool
def test_failed_batch_removes_stubborn_container(tmp_path, legacy_image):
    bundle = _bundle(
        tmp_path, "trap '' TERM INT\nprintf 'container-ready:%s\\n' \"$(hostname)\"\n"
        "while :; do sleep 1; done\n")
    environment = dict(os.environ, NETMHC_BUNDLE_HOME=str(bundle),
                       MHCTOOLS_LEGACY_NETMHC_IMAGE=legacy_image)
    output_path = tmp_path / "container-output"
    failure = tmp_path / "fail.py"
    failure.write_text(
        "from pathlib import Path\nimport sys, time\n"
        "deadline = time.monotonic() + 30\n"
        "while 'container-ready:' not in Path(sys.argv[1]).read_text():\n"
        "    if time.monotonic() > deadline: sys.exit(8)\n"
        "    time.sleep(.05)\n"
        "sys.exit(7)\n")
    try:
        with output_path.open("w") as output, (tmp_path / "failure-output").open("w") as failed:
            with pytest.raises(subprocess.CalledProcessError) as error:
                run_multiple_commands_redirect_stdout(
                    {output: [sys.executable, str(LAUNCHER), "netMHCcons"],
                     failed: [sys.executable, str(failure), str(output_path)]},
                    env=environment, process_limit=2, polling_freq=0.05)
            assert error.value.returncode == 7, output_path.read_text()
        container = re.search(r"container-ready:([0-9a-f]+)", output_path.read_text())[1]
        remaining = subprocess.check_output(
            ["docker", "ps", "--all", "--quiet", "--filter", "id=" + container], text=True)
        assert not remaining.strip(), "Batch returned with its container still present"
    finally:
        match = re.search(r"container-ready:([0-9a-f]+)", output_path.read_text())
        if match:
            # A failed regression may remove only the container it just created.
            subprocess.run(["docker", "rm", "--force", match[1]],
                           stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, timeout=15)


@pytest.mark.parametrize("exit_code", [0, 13])
@pytest.mark.requires_external_tool
def test_container_launcher_preserves_output_and_exit_status(tmp_path, legacy_image, exit_code):
    bundle = _bundle(tmp_path, f"echo 'predictor output'\nexit {exit_code}\n")
    completed = subprocess.run(
        [sys.executable, str(LAUNCHER), "netMHCcons"],
        env=dict(os.environ, NETMHC_BUNDLE_HOME=str(bundle),
                 MHCTOOLS_LEGACY_NETMHC_IMAGE=legacy_image),
        capture_output=True, text=True, timeout=30)
    assert completed.returncode == exit_code, completed.stderr
    assert completed.stdout == "predictor output\n"


@pytest.mark.parametrize("create_status,start_status,cleanup_status,expected", [
    (23, 0, 0, 23), (0, 13, 55, 13), (0, 0, 55, 1),
])
def test_launcher_preserves_errors_and_reports_failed_cleanup(
        tmp_path, create_status, start_status, cleanup_status, expected):
    bundle = _bundle(tmp_path, "exit 0\n")
    commands = tmp_path / "docker-commands"
    fake_bin = tmp_path / "bin"
    fake_bin.mkdir()
    docker = fake_bin / "docker"
    docker.write_text(
        f"#!{sys.executable}\nimport sys\nfrom pathlib import Path\n"
        f"with Path({str(commands)!r}).open('a') as output: output.write(sys.argv[1] + '\\n')\n"
        f"statuses = {{'create': {create_status}, 'start': {start_status}, 'inspect': 0, 'rm': {cleanup_status}}}\n"
        "status = statuses[sys.argv[1]]\n"
        "if sys.argv[1] == 'inspect': print('linux/amd64|exited|13|false|')\n"
        "if status: print(sys.argv[1] + ' failed', file=sys.stderr)\n"
        "sys.exit(status)\n")
    docker.chmod(0o755)
    completed = subprocess.run(
        [sys.executable, str(LAUNCHER), "netMHCcons"],
        env=dict(os.environ, NETMHC_BUNDLE_HOME=str(bundle),
                 PATH=str(fake_bin) + os.pathsep + os.environ.get("PATH", os.defpath)),
        capture_output=True, text=True, timeout=10)
    assert completed.returncode == expected, completed.stderr
    expected_commands = (
        ["create", "rm"] if create_status
        else ["create", "start", "inspect", "rm"] if start_status
        else ["create", "start", "rm"]
    )
    assert commands.read_text().splitlines() == expected_commands
    if cleanup_status:
        assert "Could not remove mhctools-netmhc-" in completed.stderr
        assert "rm failed" in completed.stderr
    else:
        assert "create failed" in completed.stderr


def test_resolve_startup_timeout_defaults_overrides_and_validation(monkeypatch):
    launcher = _load_launcher_module()
    monkeypatch.delenv(launcher.STARTUP_TIMEOUT_ENV, raising=False)
    assert launcher.resolve_startup_timeout() == launcher.DEFAULT_STARTUP_TIMEOUT
    assert launcher.resolve_startup_timeout(12.5) == 12.5

    monkeypatch.setenv(launcher.STARTUP_TIMEOUT_ENV, "7.5")
    assert launcher.resolve_startup_timeout() == 7.5
    assert launcher.resolve_startup_timeout(4) == 4.0

    for bad in ("0", "-3", "nan", "inf", "not-a-number"):
        monkeypatch.setenv(launcher.STARTUP_TIMEOUT_ENV, bad)
        with pytest.raises(ValueError, match=launcher.STARTUP_TIMEOUT_ENV):
            launcher.resolve_startup_timeout()


@pytest.mark.parametrize("cleanup_times_out", [False, True])
def test_docker_create_timeout_reports_diagnostic_and_cleans_owned_container(
        monkeypatch, capsys, cleanup_times_out):
    launcher = _load_launcher_module()
    run_calls = []
    start_calls = []

    def fake_run(cmd, **kwargs):
        run_calls.append((cmd, kwargs))
        if cmd[:2] == ["docker", "create"]:
            raise subprocess.TimeoutExpired(cmd=cmd, timeout=kwargs["timeout"])
        if cmd[:3] == ["docker", "rm", "--force"]:
            if cleanup_times_out:
                raise subprocess.TimeoutExpired(cmd=cmd, timeout=kwargs["timeout"])
            return SimpleNamespace(returncode=0, stderr="")
        raise AssertionError("Unexpected subprocess.run command: %r" % (cmd,))

    def fake_call(cmd, **kwargs):
        start_calls.append((cmd, kwargs))
        return 0

    monkeypatch.setattr(launcher.subprocess, "run", fake_run)
    monkeypatch.setattr(launcher.subprocess, "call", fake_call)

    returncode = launcher.run_container(["image:1", "cmd"], startup_timeout=12.5)
    stderr = capsys.readouterr().err

    assert returncode == 124
    assert start_calls == []
    assert len(run_calls) == 2

    create_cmd, create_kwargs = run_calls[0]
    rm_cmd, rm_kwargs = run_calls[1]
    assert create_cmd[:3] == ["docker", "create", "--name"]
    container_name = create_cmd[3]
    assert container_name.startswith("mhctools-netmhc-")
    assert create_kwargs["timeout"] == 12.5

    assert rm_cmd == ["docker", "rm", "--force", container_name]
    assert rm_kwargs["timeout"] == 3

    assert "Timed out after 12.5s" in stderr
    assert "docker create" in stderr
    assert container_name in stderr
    assert "Docker engine" in stderr
    if cleanup_times_out:
        assert "Could not remove " + container_name in stderr


def test_startup_timeout_does_not_bound_prediction_runtime(monkeypatch):
    launcher = _load_launcher_module()
    run_calls = []
    start_calls = []

    def fake_run(cmd, **kwargs):
        run_calls.append((cmd, kwargs))
        return SimpleNamespace(returncode=0, stderr="")

    def fake_call(cmd, **kwargs):
        start_calls.append((cmd, kwargs))
        return 0

    monkeypatch.setattr(launcher.subprocess, "run", fake_run)
    monkeypatch.setattr(launcher.subprocess, "call", fake_call)

    returncode = launcher.run_container(["image:1", "cmd"], startup_timeout=5.0)
    assert returncode == 0
    assert run_calls[0][0][:3] == ["docker", "create", "--name"]
    assert run_calls[0][1]["timeout"] == 5.0
    container_name = run_calls[0][0][3]

    assert start_calls == [(["docker", "start", "--attach", container_name], {})]
    assert run_calls[1][0] == ["docker", "rm", "--force", container_name]
    assert run_calls[1][1]["timeout"] == 3


def test_launcher_subprocess_times_out_stalled_docker_create(tmp_path):
    bundle = _bundle(tmp_path, "exit 0\n")
    commands = tmp_path / "docker-commands"
    fake_bin = tmp_path / "bin"
    fake_bin.mkdir()
    docker = fake_bin / "docker"
    docker.write_text(
        "#!/bin/sh\n"
        f"printf '%s\\n' \"$1\" >> '{commands}'\n"
        "if [ \"$1\" = create ]; then\n"
        "    exec sleep 30\n"
        "fi\n"
        "exit 0\n"
    )
    docker.chmod(0o755)

    completed = subprocess.run(
        [sys.executable, str(LAUNCHER), "netMHCcons"],
        env=dict(
            os.environ,
            NETMHC_BUNDLE_HOME=str(bundle),
            MHCTOOLS_DOCKER_STARTUP_TIMEOUT="2.0",
            PATH=str(fake_bin) + os.pathsep + os.environ.get("PATH", os.defpath),
        ),
        capture_output=True,
        text=True,
        timeout=15,
    )
    assert completed.returncode == 124
    assert commands.read_text().splitlines() == ["create", "rm"]
    assert "docker create" in completed.stderr
    assert "mhctools-netmhc-" in completed.stderr


@pytest.mark.parametrize("exit_code,inspect_stdout,expected_tokens", [
    (
        139,
        "linux/amd64|exited|139|false|\n",
        ["platform=linux/amd64", "exit_code=139", "oom_killed=false", "SIGSEGV"],
    ),
    (
        137,
        "linux/amd64|exited|137|true|container OOM\n",
        ["platform=linux/amd64", "exit_code=137", "oom_killed=true", "SIGKILL", "error=container OOM"],
    ),
])
def test_failed_container_reports_guest_signal_and_oom_diagnostics(
        monkeypatch, capsys, exit_code, inspect_stdout, expected_tokens):
    launcher = _load_launcher_module()
    run_calls = []

    def fake_run(cmd, **kwargs):
        run_calls.append((cmd, kwargs))
        if cmd[:2] == ["docker", "create"]:
            return SimpleNamespace(returncode=0, stdout="", stderr="")
        if cmd[:2] == ["docker", "inspect"]:
            return SimpleNamespace(returncode=0, stdout=inspect_stdout, stderr="")
        if cmd[:3] == ["docker", "rm", "--force"]:
            return SimpleNamespace(returncode=0, stdout="", stderr="")
        raise AssertionError("Unexpected subprocess.run command: %r" % (cmd,))

    monkeypatch.setattr(launcher.subprocess, "run", fake_run)
    monkeypatch.setattr(launcher.subprocess, "call", lambda *args, **kwargs: exit_code)

    returncode = launcher.run_container(["image:1", "cmd"], startup_timeout=5.0)
    stderr = capsys.readouterr().err
    assert returncode == exit_code
    assert [cmd[1] for cmd, _ in run_calls] == ["create", "inspect", "rm"]
    for token in expected_tokens:
        assert token in stderr


def test_failed_container_inspect_timeout_preserves_exit_code(monkeypatch, capsys):
    launcher = _load_launcher_module()

    def fake_run(cmd, **kwargs):
        if cmd[:2] == ["docker", "create"]:
            return SimpleNamespace(returncode=0, stdout="", stderr="")
        if cmd[:2] == ["docker", "inspect"]:
            raise subprocess.TimeoutExpired(cmd=cmd, timeout=kwargs["timeout"])
        if cmd[:3] == ["docker", "rm", "--force"]:
            return SimpleNamespace(returncode=0, stdout="", stderr="")
        raise AssertionError("Unexpected subprocess.run command: %r" % (cmd,))

    monkeypatch.setattr(launcher.subprocess, "run", fake_run)
    monkeypatch.setattr(launcher.subprocess, "call", lambda *args, **kwargs: 139)

    returncode = launcher.run_container(["image:1", "cmd"], startup_timeout=5.0)
    stderr = capsys.readouterr().err
    assert returncode == 139
    assert "SIGSEGV" in stderr
    assert "inspect unavailable" in stderr
