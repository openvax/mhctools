# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#       http://www.apache.org/licenses/LICENSE-2.0

import json
import subprocess
import sys
from types import SimpleNamespace

import pytest

from mhctools.artifacts import ArtifactStatus, artifact_status, fetch
from mhctools.cli.script import main
from mhctools.integrations import IntegrationStatus, integration_status
from mhctools import integrations


def _artifact(name="example", ready=True):
    return ArtifactStatus(
        name=name,
        status="ready" if ready else "missing",
        manager="test",
        version="1",
        path="/tools/%s" % name if ready else "",
        fetchable=False,
        detail="artifact detail",
    )


def test_located_check_does_not_claim_runtime_capability(monkeypatch):
    monkeypatch.setattr(
        "mhctools.integrations.artifact_status", lambda *args, **kwargs: _artifact())

    status = integration_status("example", check="located")

    assert status.located is True
    assert status.runnable is None
    assert status.reproduced is None
    assert status.capability == "located"
    assert status.meets("located") is True
    assert status.meets("runnable") is False


def test_missing_artifact_blocks_requested_capabilities(monkeypatch):
    monkeypatch.setattr(
        "mhctools.integrations.artifact_status",
        lambda *args, **kwargs: _artifact(ready=False))

    status = integration_status("example", check="reproduced")

    assert status.located is False
    assert status.runnable is False
    assert status.reproduced is False
    assert status.capability == "missing"


def test_unregistered_probe_remains_unknown(monkeypatch):
    monkeypatch.setattr(
        "mhctools.integrations.artifact_status", lambda *args, **kwargs: _artifact())

    status = integration_status("example", check="runnable")

    assert status.located is True
    assert status.runnable is None
    assert status.capability == "located"
    assert "not been established" in status.detail
    assert "--check located" in status.detail


def test_executable_probe_rejects_false_zero_nested_launcher(monkeypatch):
    monkeypatch.setattr(
        integrations,
        "probe_executable",
        lambda *args, **kwargs: SimpleNamespace(
            runnable=False,
            reason="reported failure marker 'no binaries found'",
        ),
    )
    monkeypatch.setattr(
        integrations, "artifact_status",
        lambda *args, **kwargs: _artifact(name="netmhcpan"),
    )

    status = integration_status("netmhcpan", check="runnable")

    assert status.located is True
    assert status.runnable is False
    assert status.capability == "located"
    assert "no binaries found" in status.detail
    assert "/tools/netmhcpan -h" in status.detail
    assert "CPU" in status.detail


@pytest.mark.parametrize("code,usage,extra,expected", [
    (251, True, "", True),
    (1, True, "", False),
    (251, False, "", False),
    (251, True, "no binaries found", False),
])
def test_mixmhc2pred_parser_launch(tmp_path, monkeypatch, code, usage, extra, expected):
    launcher = tmp_path / "MixMHC2pred"
    signature = "--input INPUT --output OUTPUT --alleles ALLELES [ALLELES...] [--no_context]"
    launcher.write_text(
        '#!/bin/sh\n[ "$#" -eq 0 ] || exit 1\n'
        'echo "ArgumentParser error: too few required arguments passed to $0" >&2\n'
        f'echo "Usage: $0 {signature if usage else "--help"}" >&2\n'
        f'echo "{extra}" >&2\nexit {code}\n')
    launcher.chmod(0o755)
    monkeypatch.setenv("MIXMHC2PRED_EXECUTABLE", str(launcher))
    status = integration_status("mixmhc2pred")
    assert status.runnable is expected and status.reproduced is None
    if expected:
        assert "usage" in status.detail
        monkeypatch.setenv("PRIME_EXECUTABLE", str(launcher))
        assert not integration_status("prime").runnable


def test_netmhcpan_versioned_path_and_bundle_discovery(tmp_path, monkeypatch, capsys):
    from mhctools import NetMHCpan, NetMHCpan42, artifact_status
    from mhctools.base_commandline_predictor import BaseCommandlinePredictor

    monkeypatch.delenv("NETMHCPAN_EXECUTABLE", raising=False)
    monkeypatch.delenv("NETMHC_BUNDLE_HOME", raising=False)
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    monkeypatch.setenv("PATH", str(bin_dir))
    assert not integration_status("netmhcpan").located
    launcher = bin_dir / "netMHCpan-4.2"
    marker = tmp_path / "launched"
    launcher.write_text(
        "#!/bin/sh\n"
        f'echo "$1" >> "{marker}"\n'
        'if [ "$1" = "-h" ]; then exit 0; fi\n'
        'echo "# NetMHCpan version 4.2c" >&2\nexit 1\n')
    assert not integration_status("netmhcpan").located
    launcher.chmod(0o755)
    status = artifact_status("NetMHCpan")
    assert status.path == str(launcher)
    assert not status.software_version
    assert not marker.exists()
    assert main(["predictors", "netmhcpan", "--strict", "--json"]) == 0
    row, = json.loads(capsys.readouterr().out)
    assert row["located"] and row["runnable"]
    assert row["software_version"] == "4.2c"
    assert not row["weights_version"] and not row["weights_sha256"]
    assert marker.read_text().splitlines() == ["-h", "--version"]
    assert main(["predictors", "netmhcpan", "--strict", "--check", "reproduced"]) == 1
    output = capsys.readouterr().out
    assert "No reference reproduction check" in output and "--check runnable" in output

    monkeypatch.setenv("PATH", "")
    monkeypatch.setenv("NETMHC_BUNDLE_HOME", str(tmp_path))
    monkeypatch.setattr(BaseCommandlinePredictor, "_determine_supported_alleles",
                        staticmethod(lambda *args: ["HLA-A*02:01"]))
    predictor = NetMHCpan(alleles=["HLA-A*02:01"])
    assert isinstance(predictor, NetMHCpan42)
    assert predictor.program_name == str(launcher)
    assert predictor.predictor_version == "4.2c"
    monkeypatch.setenv("NETMHCPAN_EXECUTABLE", str(tmp_path / "missing"))
    invalid = integration_status("netmhcpan")
    assert not invalid.located
    assert str(tmp_path / "missing") in invalid.detail
    assert "unset NETMHCPAN_EXECUTABLE" in invalid.detail
    with pytest.raises(RuntimeError) as exc:
        fetch("netmhcpan")
    assert str(exc.value) == invalid.detail
    with pytest.raises(FileNotFoundError, match="NETMHCPAN_EXECUTABLE"):
        NetMHCpan(alleles=["HLA-A*02:01"])


def test_netmhcpan_inventory_reads_version_file_without_launch(tmp_path, monkeypatch, capsys):
    from mhctools import artifact_status
    home = tmp_path / "netMHCpan-4.2"
    (home / "data").mkdir(parents=True)
    (home / "data" / "version").write_text("NetMHCpan version 4.2c\n")
    launcher = home / "netMHCpan"
    launcher.write_text("#!/bin/sh\nexit 1\n")
    launcher.chmod(0o755)
    link = tmp_path / "netMHCpan"
    link.symlink_to(launcher)
    monkeypatch.setenv("NETMHCPAN_EXECUTABLE", str(link))
    monkeypatch.setattr(subprocess, "run", lambda *a, **kw: pytest.fail("passive discovery"))
    assert artifact_status("netmhcpan").software_version == "4.2c"
    assert integration_status("netmhcpan", check="located").runnable is None
    main(["ls", "netmhcpan", "--json"])
    row, = json.loads(capsys.readouterr().out)
    assert row["software_version"] == "4.2c"
    assert row["path"] == str(link)
    assert not row["fetchable"]


def test_calis_reference_probe_is_reproduced():
    status = integration_status("calis", check="reproduced")

    assert status.located is True
    assert status.runnable is True
    assert status.reproduced is True
    assert status.capability == "reproduced"
    assert "0.30484" in status.detail


def test_integrations_cli_json_and_strict_failure(monkeypatch, capsys):
    statuses = [IntegrationStatus(
        name="example",
        located=True,
        runnable=True,
        reproduced=None,
        capability="runnable",
        path="/tools/example",
        detail="launch succeeded",
    )]
    monkeypatch.setattr(
        integrations, "list_integrations", lambda *args, **kwargs: statuses)

    result = main([
        "integrations", "example", "--check", "reproduced", "--strict",
        "--json",
    ])
    payload = json.loads(capsys.readouterr().out)

    assert result == 1
    assert payload[0]["located"] is True
    assert payload[0]["runnable"] is True
    assert payload[0]["reproduced"] is None


def test_integrations_cli_strict_success(monkeypatch, capsys):
    statuses = [IntegrationStatus(
        name="example",
        located=True,
        runnable=True,
        reproduced=True,
        capability="reproduced",
        path="/tools/example",
        detail="reference reproduced",
    )]
    monkeypatch.setattr(
        integrations, "list_integrations", lambda *args, **kwargs: statuses)

    result = main([
        "integrations", "example", "--check", "reproduced", "--strict",
    ])
    output = capsys.readouterr().out

    assert result == 0
    assert "REPRODUCED" in output
    assert "reference reproduced" in output


def test_predictors_is_canonical_command_and_integrations_remains_alias(
        monkeypatch, capsys):
    statuses = [IntegrationStatus(
        name="example",
        located=True,
        runnable=True,
        reproduced=None,
        capability="runnable",
        path="/tools/example",
        detail="launch succeeded",
    )]
    monkeypatch.setattr(
        integrations, "list_integrations", lambda *args, **kwargs: statuses)

    assert main(["predictors", "--check", "runnable", "--strict"]) == 0
    canonical_output = capsys.readouterr().out
    assert main(["integrations", "--check", "runnable", "--strict"]) == 0
    alias_output = capsys.readouterr().out

    assert canonical_output == alias_output


@pytest.mark.parametrize("name", ["deeptap", "tlimmuno2", "mixtcrpred"])
@pytest.mark.parametrize("returncode", [0, 1])
def test_sidecar_probe_uses_configured_interpreter_and_environment(
        name, returncode, tmp_path, monkeypatch):
    python = tmp_path / "sidecar-python"
    python.symlink_to(sys.executable)
    variable = name.upper() + "_PYTHON"
    monkeypatch.setenv(variable, str(python))
    monkeypatch.delenv("TF_USE_LEGACY_KERAS", raising=False)
    monkeypatch.setattr(integrations, "artifact_status", lambda *a, **kw: _artifact(name))
    calls = []

    def run(command, **kwargs):
        calls.append((command, kwargs))
        return subprocess.CompletedProcess(command, returncode)

    monkeypatch.setattr(subprocess, "run", run)
    status = integration_status(name, check="reproduced", timeout=7)
    assert len(calls) == 1
    command, options = calls[0]
    assert command[0] == str(python)
    assert options["timeout"] == 7
    if name == "tlimmuno2":
        assert options["env"]["TF_USE_LEGACY_KERAS"] == "1"
        assert "tf_keras" in command[2]
    elif name == "mixtcrpred":
        assert options["env"]["PYTHONNOUSERSITE"] == "1"
        assert "torchvision" in command[2]
    else:
        assert "pytorch_lightning" in command[2]
    assert status.runnable is (returncode == 0)
    assert status.reproduced is None
    assert str(python) in status.detail
    if returncode:
        assert variable in status.detail and f"{python} -m pip check" in status.detail


@pytest.mark.parametrize("name", ["deeptap", "tlimmuno2", "mixtcrpred"])
def test_invalid_sidecar_is_reported_without_falling_back(name, monkeypatch):
    monkeypatch.setenv(name.upper() + "_PYTHON", "/missing/mhctools-sidecar-python")
    monkeypatch.setattr(integrations, "artifact_status", lambda *a, **kw: _artifact(name))
    monkeypatch.setattr(subprocess, "run", lambda *a, **kw: pytest.fail("wrong runtime launched"))
    status = integration_status(name)
    assert status.runnable is False
    assert name.upper() + "_PYTHON" in status.detail
    assert "/missing/mhctools-sidecar-python" in status.detail


def test_deepimmuno_probe_runs_natively_without_sidecar(monkeypatch):
    monkeypatch.delenv("DEEPIMMUNO_PYTHON", raising=False)
    monkeypatch.setattr(integrations, "artifact_status", lambda *a, **kw: _artifact("deepimmuno"))
    monkeypatch.setattr(subprocess, "run", lambda *a, **kw: pytest.fail("subprocess should not be launched"))

    class FakeDeepImmuno:
        def __init__(self, alleles, deepimmuno_home=None):
            self.alleles = alleles
            self.deepimmuno_home = deepimmuno_home

        def predict(self, peptides):
            from mhctools import Kind, PeptideResult, Prediction
            return [PeptideResult(preds=(
                Prediction(
                    kind=Kind.immunogenicity,
                    score=0.887171,
                    peptide=peptides[0],
                    allele=self.alleles[0],
                    predictor_name="deepimmuno",
                ),
            ))]

    monkeypatch.setattr("mhctools.deepimmuno.DeepImmuno", FakeDeepImmuno)
    status = integration_status("deepimmuno", check="reproduced")
    assert status.runnable is True
    assert status.reproduced is True
    assert status.capability == "reproduced"
    assert "NumPy" in status.detail


def test_runtime_timeout_is_reported(monkeypatch):
    monkeypatch.setenv("DEEPTAP_PYTHON", sys.executable)
    monkeypatch.setattr(integrations, "artifact_status", lambda *a, **kw: _artifact("deeptap"))

    def timeout(command, **kwargs):
        raise subprocess.TimeoutExpired(command, kwargs["timeout"])

    monkeypatch.setattr(subprocess, "run", timeout)
    status = integration_status("deeptap", timeout=0.5)
    assert status.runnable is False
    assert "timed out" in status.detail
    assert "0.5 seconds" in status.detail and "--timeout" in status.detail
    assert "exited with code" not in status.detail
    assert status.reproduced is None


def test_dependency_failure_names_the_missing_import_and_interpreter(tmp_path, monkeypatch):
    python = tmp_path / "python with spaces"
    python.symlink_to(sys.executable)
    monkeypatch.setenv("DEEPTAP_PYTHON", str(python))
    monkeypatch.setattr("mhctools.deeptap.DEEPTAP_SIDECAR_MODULES", ("missing_mhctools_test_dependency",))
    status = integration_status(_artifact("deeptap"))
    assert status.located and status.runnable is False
    assert "ModuleNotFoundError" in status.detail
    assert "missing_mhctools_test_dependency" in status.detail
    assert f"'{python}' -m pip check" in status.detail
    assert "Traceback" not in status.detail and "timed out" not in status.detail


@pytest.mark.parametrize("broken", [False, True])
def test_pepsickle_probes_the_interpreters_prediction_selects(tmp_path, monkeypatch, broken):
    from mhctools import Pepsickle
    normal, gb = [tmp_path / name for name in ("normal-python", "gb-python")]
    for path in (normal, gb):
        path.symlink_to(sys.executable)
    monkeypatch.setenv("PEPSICKLE_PYTHON", str(normal))
    monkeypatch.setenv("PEPSICKLE_GB_PYTHON", str(gb))
    normal_predictor = Pepsickle()
    gb_predictor = Pepsickle(model_type="in-vitro", proteasome_type="C", human_only=False)
    calls = []

    def run(command, **kwargs):
        calls.append((command[0], kwargs["timeout"]))
        request = json.loads(kwargs["input"])
        assert request["operation"] == "inventory"
        assert request["human_only"] is (command[0] == str(normal))
        response = {"identity": dict(
            executable=command[0], package_version="external-1", model_key=request["model_type"],
            weights_sha256=("a" if command[0] == str(normal) else "b") * 64,
            inference_sha256="c" * 64, features_sha256="d" * 64)}
        return subprocess.CompletedProcess(
            command, int(broken and command[0] == str(gb)), json.dumps(response), "missing package")

    monkeypatch.setattr(subprocess, "run", run)
    status = integration_status("pepsickle", timeout=3)
    assert [path for path, timeout in calls] == [
        normal_predictor.python_executable, gb_predictor.python_executable]
    assert all(0 < timeout <= 3 for path, timeout in calls)
    assert status.runnable is (not broken)
    assert status.reproduced is None
    assert str(gb) in status.detail
    if broken:
        assert status.detail.startswith("PEPSICKLE_GB_PYTHON")
    assert status.software_version == "external-1"
    assert status.model_name == "pepsickle-in-vivo-human-only"
    assert status.weights_sha256 == "a" * 64
    calls.clear()
    assert artifact_status("pepsickle").status == "configured" and not calls
    if broken:
        with pytest.raises(RuntimeError, match="gb-python.*missing package"):
            fetch("pepsickle")
    else:
        available = fetch("pepsickle", version="external-1")
        assert available.status == "ready" and available.version == "external-1"
        assert available.path == str(normal) and not available.fetchable
        assert available.identity_fields() == status.identity_fields()
        with pytest.raises(ValueError, match="external-1.*PEPSICKLE_PYTHON"):
            fetch("pepsickle", version="different")


def test_pepsickle_shared_interpreter_is_probed_once(monkeypatch):
    monkeypatch.setenv("PEPSICKLE_PYTHON", sys.executable)
    monkeypatch.setenv("PEPSICKLE_GB_PYTHON", sys.executable)
    calls = []

    def run(command, **kwargs):
        calls.append(command)
        response = {"identity": dict(
            executable=command[0], package_version="external-1", model_key="epitope",
            weights_sha256="a" * 64, inference_sha256="b" * 64, features_sha256="c" * 64)}
        return subprocess.CompletedProcess(command, 0, json.dumps(response), "")

    monkeypatch.setattr(subprocess, "run", run)
    assert integration_status("pepsickle").runnable is True
    assert len(calls) == 1


def test_every_artifact_has_a_probe_or_explicit_gap():
    names = {status.name for status in integrations.list_artifacts()}
    registered = set(integrations._EXECUTABLE_ARGS) | set(integrations._SIDECAR_PROBES) | {
        *integrations.CHECKPOINT_CONTROLS,
        "neoag-gbm", "itcell", "iedb-foreignness", "self-dissimilarity",
        "repitope", "weirdo", "calis", "deepimmuno", "netchop", "mhcflurry", "mhcflurry-affinity", "pepsickle"}
    assert not registered.intersection(integrations._NO_RUNTIME_PROBE)
    assert names == registered | set(integrations._NO_RUNTIME_PROBE)
