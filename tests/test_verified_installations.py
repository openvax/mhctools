"""Default inventory, strict CLI checks and wrappers must select the same files."""

import hashlib
import json
from pathlib import Path
import subprocess
import sys

import pytest

from mhctools import (
    PeptiVerse, PeptiVerseCPP, PlifePred2, artifact_status, fetch, integration_status,
    list_artifacts,
)
from mhctools import optional_backend, peptiverse, peptiverse_cpp, plifepred2
from mhctools.cli.script import main


def install_fixture(root, manifest, monkeypatch):
    """Use tiny checked files in the real layout, including non-loadable checkpoints."""
    for filename, (role, _, serialization) in manifest.items():
        path = root / filename
        path.parent.mkdir(parents=True, exist_ok=True)
        data = filename.encode()
        path.write_bytes(data)
        monkeypatch.setitem(manifest, filename, (role, hashlib.sha256(data).hexdigest(), serialization))


@pytest.fixture
def peptiverse_root(tmp_path, monkeypatch):
    root = tmp_path / "PeptiVerse"
    esm = root / "esm2_t33_650M_UR50D"
    monkeypatch.setenv("PEPTIVERSE_HOME", str(root))
    monkeypatch.delenv("PEPTIVERSE_ESM_HOME", raising=False)
    monkeypatch.delenv("PEPTIVERSE_PYTHON", raising=False)
    install_fixture(root, peptiverse._PEPTIVERSE_ARTIFACTS, monkeypatch)
    install_fixture(root, peptiverse_cpp._CPP_ARTIFACTS, monkeypatch)
    install_fixture(esm, peptiverse._ESM2_ARTIFACTS, monkeypatch)
    weights = esm / "model.safetensors"
    weights.write_bytes(b"shared weights")
    monkeypatch.setitem(peptiverse._ESM2_WEIGHT_ARTIFACTS, weights.name,
                        (hashlib.sha256(weights.read_bytes()).hexdigest(), "safetensors"))
    return root


@pytest.fixture
def plife_root(tmp_path, monkeypatch):
    root = tmp_path / "plifepred2"
    monkeypatch.setenv("PLIFEPRED2_HOME", str(root))
    monkeypatch.delenv("PFEATURE_HOME", raising=False)
    monkeypatch.delenv("PLIFEPRED2_PYTHON", raising=False)
    install_fixture(root, plifepred2._PLIFEPRED2_ARTIFACTS, monkeypatch)
    install_fixture(root / "comp", plifepred2._PFEATURE_ARTIFACTS, monkeypatch)
    return root


def test_verified_inventory_matches_wrappers_without_launch(
        peptiverse_root, plife_root, monkeypatch, capsys):
    monkeypatch.setattr(subprocess, "run", lambda *a, **k: pytest.fail("unexpected subprocess"))
    cases = [
        ("peptiverse", PeptiVerse, peptiverse_root, "best_model.pt"),
        ("peptiverse-cpp", PeptiVerseCPP, peptiverse_root, "best_model.joblib"),
        ("plifepred2", PlifePred2, plife_root, "Sequence_model.sav"),
    ]
    assert main(["predictors", *(c[0] for c in cases), "--check", "located",
                 "--strict", "--json"]) == 0
    reports = json.loads(capsys.readouterr().out)
    for (name, cls, root, filename), report in zip(cases, reports, strict=True):
        inventory = cls().artifact_inventory
        checkpoint, = [a for a in inventory.artifacts if Path(a.path).name == filename]
        status = fetch(name)
        assert status.status == "ready" and not status.fetchable
        assert inventory.identity_sha256 in status.detail
        assert report["name"] == name and report["path"] == status.path == str(root)
        assert report["weights_sha256"] == status.weights_sha256 == checkpoint.sha256
        assert report["weights_version"] == ""
        assert report["located"] and report["runnable"] is report["reproduced"] is None


@pytest.mark.parametrize("name,cls,other,filename", [
    ("peptiverse", PeptiVerse, "peptiverse-cpp", "best_model.pt"),
    ("peptiverse-cpp", PeptiVerseCPP, "peptiverse", "best_model.joblib"),
])
def test_peptiverse_endpoints_are_independent(peptiverse_root, name, cls, other, filename):
    checkpoint, = peptiverse_root.rglob(filename)
    checkpoint.unlink()
    assert fetch(other).status == "ready"
    with pytest.raises(FileNotFoundError, match=filename):
        cls()
    status = artifact_status(name)
    assert status.status == "missing" and filename in status.detail
    assert "PEPTIVERSE_HOME" in status.detail
    with pytest.raises(RuntimeError, match=filename):
        fetch(name)


def test_shared_esm_hash_reused_only_within_listing(peptiverse_root, monkeypatch):
    checks = []
    hash_file = optional_backend.sha256_file

    def record_hash(path):
        checks.append(path.name)
        return hash_file(path)

    monkeypatch.setattr(optional_backend, "sha256_file", record_hash)
    names = ["peptiverse-cpp", "peptiverse"]
    assert all(s.status == "ready" for s in list_artifacts(names))
    assert checks.count("model.safetensors") == 1
    weights, = peptiverse_root.rglob("model.safetensors")
    weights.write_bytes(b"changed")
    for status in list_artifacts(names):
        assert status.status == "invalid"
        assert "model.safetensors" in status.detail and "PEPTIVERSE_ESM_HOME" in status.detail
    assert checks.count("model.safetensors") == 2


def test_esm_override_blocks_colocated_fallback(peptiverse_root, monkeypatch):
    monkeypatch.setenv("PEPTIVERSE_ESM_HOME", str(peptiverse_root / "absent"))
    for name in ("peptiverse", "peptiverse-cpp"):
        report = integration_status(name)
        assert not report.located and not report.runnable
        assert "PEPTIVERSE_ESM_HOME" in report.detail


def test_plifepred2_bad_descriptor_override_and_damaged_model(plife_root, monkeypatch):
    monkeypatch.setenv("PFEATURE_HOME", str(plife_root / "wrong"))
    with pytest.raises(FileNotFoundError, match="pfeature_comp.py"):
        PlifePred2()
    report = integration_status("plifepred2")
    assert not report.located and "PFEATURE_HOME" in report.detail
    monkeypatch.delenv("PFEATURE_HOME")
    model = plife_root / "models" / "Sequence_model.sav"
    model.write_bytes(b"changed")
    assert artifact_status("plifepred2").status == "invalid"
    with pytest.raises(RuntimeError, match="Sequence_model.sav"):
        fetch("plifepred2")
    model.unlink()
    report = integration_status("plifepred2")
    assert not report.located and "PLIFEPRED2_HOME" in report.detail
    assert "plifepred2==1.1.0" in report.detail


@pytest.mark.parametrize("name,variable", [
    ("peptiverse", "PEPTIVERSE_PYTHON"), ("peptiverse-cpp", "PEPTIVERSE_PYTHON"),
    ("plifepred2", "PLIFEPRED2_PYTHON")])
def test_verified_files_do_not_imply_runnable(
        name, variable, peptiverse_root, plife_root, tmp_path, monkeypatch, capsys):
    missing = tmp_path / "absent"
    monkeypatch.setenv(variable, str(missing))
    assert main(["predictors", name, "--strict", "--json"]) == 1
    report, = json.loads(capsys.readouterr().out)
    assert report["located"] and report["runnable"] is False
    assert variable in report["detail"] and str(missing) in report["detail"]
    interpreter = tmp_path / "chosen-python"
    interpreter.symlink_to(sys.executable)
    monkeypatch.setenv(variable, str(interpreter))

    def probe(command, **kwargs):
        assert command[0] == str(interpreter)
        assert kwargs["timeout"] == 7
        assert kwargs["env"]["PYTHONNOUSERSITE"] == kwargs["env"]["HF_HUB_OFFLINE"] == "1"
        assert "socket.create_connection" in command[2]
        assert ("1.7.2" in command[2]) == (name != "peptiverse")
        return subprocess.CompletedProcess(command, 0)

    monkeypatch.setattr(subprocess, "run", probe)
    status = integration_status(name, check="reproduced", timeout=7)
    assert status.runnable and status.reproduced is None
    assert str(interpreter) in status.detail and "No reference" in status.detail


def test_plifepred2_reports_installed_and_expected_versions_separately(plife_root):
    (plife_root / "models" / "Sequence_model.sav").unlink()
    metadata = plife_root.parent / "plifepred2-1.0.dist-info"
    metadata.mkdir()
    (metadata / "METADATA").write_text("Name: plifepred2\nVersion: 1.0\n")
    status = artifact_status("plifepred2")
    assert status.status == "missing" and "Sequence_model.sav" in status.detail
    assert status.software_version == "1.0" and status.version == "1.1.0"
    assert not status.weights_version and not status.weights_sha256
