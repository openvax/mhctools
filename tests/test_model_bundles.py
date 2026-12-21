"""Offline end-to-end tests for predictor installation and inventory."""

from dataclasses import replace
import gzip
import hashlib
import json
from pathlib import Path

import pytest

from mhctools import (
    IEDBForeignness, SelfDissimilarity, artifact_status, fetch, install,
    integration_status, load_reference_sequences, managed_path,
)
from mhctools.cli.script import main
from mhctools.artifacts import inference_source
from mhctools.model_bundles import BUNDLES, SOURCES


REFERENCES = {"iedb-foreignness": IEDBForeignness, "self-dissimilarity": SelfDissimilarity}
CHECKPOINTS = ["mhcprime", "hlaiipred", "prepibind"]
PACKAGED = ["itcell", "neoag-gbm"]


@pytest.fixture(autouse=True)
def isolated_store(tmp_path, monkeypatch):
    monkeypatch.setenv("MHCTOOLS_DATA_DIR", str(tmp_path / "cache with spaces"))
    monkeypatch.setenv("DATACACHE_OFFLINE", "1")
    for name in REFERENCES:
        monkeypatch.delenv(BUNDLES[name].reference_env, raising=False)


def local_release(name, tmp_path, monkeypatch, registry=BUNDLES):
    """Keep the publisher's full file layout while serving tiny local payloads."""
    spec = registry[name]
    root = tmp_path / ("release" if registry is BUNDLES else "source")
    assets = {}
    digest = ""
    for filename in spec.assets:
        path = root / filename
        path.parent.mkdir(parents=True, exist_ok=True)
        if name in REFERENCES:
            raw = b">flu_M1\ngilgf\nvftl\n>ebv_BMLF1\nGLCTLVAML\n"
            body = gzip.compress(raw) if path.suffix == ".gz" else raw
            digest = hashlib.sha256(b"GILGFVFTL\nGLCTLVAML\n").hexdigest()
        else:
            body = filename.encode()
        path.write_bytes(body)
        assets[filename] = dict(url=path.as_uri(), size=len(body), sha256=hashlib.sha256(body).hexdigest())
    monkeypatch.setitem(registry, name, replace(spec, assets=assets, reference_sha256=digest))
    return root


@pytest.mark.parametrize("name", [*REFERENCES, *CHECKPOINTS])
def test_download_verify_detect_damage_and_repair(name, tmp_path, monkeypatch):
    root = local_release(name, tmp_path, monkeypatch)
    spec = BUNDLES[name]
    assert artifact_status(name).status == "missing"
    with pytest.raises(ValueError, match="Unsupported"):
        fetch(name, version="latest")
    assert not managed_path(name).exists()
    ready = fetch(name, version=spec.revision)
    assert ready.status == "ready" and ready.fetchable
    assert ready == artifact_status(name) == fetch(name)
    observed = integration_status(name)
    assert observed.located
    path = Path(ready.path)
    if name in REFERENCES:
        assert ready.reference_sha256 == REFERENCES[name]().reference_sha256
        assert observed.reference_sha256 == ready.reference_sha256
        assert observed.runnable and not observed.weights_sha256 and not observed.weights_version
        victim = path
    else:
        assert observed.runnable is False and not observed.software_version
        assert f"mhctools fetch {name} --runtime" in observed.detail
        assert observed.weights_version == spec.revision
        assert len(observed.weights_sha256) == 64 and not ready.reference_sha256
        for filename in spec.assets:
            assert (path / filename).read_bytes() == (root / filename).read_bytes()
        victim = path / list(spec.assets)[-1]
    victim.write_bytes(b"!" * victim.stat().st_size)
    damaged = artifact_status(name)
    assert damaged.status == "invalid" and not integration_status(name).located
    assert not damaged.reference_sha256 and not damaged.weights_sha256
    assert f"mhctools fetch {name}" in damaged.detail
    assert fetch(name).status == "ready"


@pytest.mark.parametrize("name", [*REFERENCES, *CHECKPOINTS])
def test_install_local_files_fully_offline(name, tmp_path, monkeypatch, capsys):
    root = local_release(name, tmp_path, monkeypatch)
    first = root / next(iter(BUNDLES[name].assets))
    source = first if name in REFERENCES else root
    other = tmp_path / "custom store"
    main(["install", name, str(source), "--data-dir", str(other), "--json"])
    row = json.loads(capsys.readouterr().out)
    assert row["status"] == "ready" and Path(row["path"]).is_relative_to(other)
    assert artifact_status(name).status == "missing"
    assert fetch(name, data_dir=other).to_dict() == row
    main(["predictors", name, "--data-dir", str(other), "--check", "located", "--strict"])
    assert name in capsys.readouterr().out
    first.write_bytes(b"x" * first.stat().st_size)
    with pytest.raises(ValueError, match="(?i)sha-?256"):
        install(name, source, data_dir=other)
    assert artifact_status(name, data_dir=other).status == "ready"
    with pytest.raises(ValueError, match="(?i)sha-?256"):
        install(name, source)
    assert not integration_status(name).located


@pytest.mark.parametrize("name", CHECKPOINTS)
def test_incomplete_directory_never_downloads_companions(name, tmp_path):
    with pytest.raises(FileNotFoundError, match=f"mhctools fetch {name}"):
        install(name, tmp_path)
    assert not managed_path(name).exists()


@pytest.mark.parametrize("name", REFERENCES)
def test_reference_precedence_and_digest(name, tmp_path, monkeypatch, capsys):
    local_release(name, tmp_path, monkeypatch)
    managed = fetch(name)
    override = tmp_path / "other.fa"
    override.write_text(">protein\nACDEfg\nHIKLMN\n")
    monkeypatch.setenv(BUNDLES[name].reference_env, str(override))
    selected = fetch(name)
    assert selected.manager == "user" and not selected.fetchable
    assert selected.reference_sha256 == REFERENCES[name]().reference_sha256
    assert selected.reference_sha256 == hashlib.sha256(b"ACDEFGHIKLMN\n").hexdigest()
    assert REFERENCES[name](reference_fasta=managed.path).reference_sha256 == managed.reference_sha256
    main(["ls", name])
    table = capsys.readouterr().out
    assert "REFERENCE SHA256" in table and selected.reference_sha256[:12] in table
    override.unlink()
    assert artifact_status(name).status == "missing"
    with pytest.raises(ValueError, match="Unset"):
        fetch(name, data_dir=tmp_path)
    with pytest.raises(FileNotFoundError):
        REFERENCES[name]()
    with pytest.raises(ValueError, match="unset"):
        fetch(name)


@pytest.mark.parametrize("name", REFERENCES)
@pytest.mark.parametrize("content", [b"", b">bad\n", b"<html>error</html>\n", b"\xff", b">a\nXX\n>b\n"])
def test_invalid_reference_matches_loader(name, content, tmp_path, monkeypatch):
    path = tmp_path / "invalid.fa"
    path.write_bytes(content)
    variable = BUNDLES[name].reference_env
    monkeypatch.setenv(variable, str(path))
    status = artifact_status(name)
    assert status.status == "invalid" and variable in status.detail
    with pytest.raises(ValueError):
        load_reference_sequences(path)


@pytest.mark.parametrize("name", REFERENCES)
def test_remote_reference_never_leaks_url_or_triggers_inventory_fetch(name, monkeypatch, capsys):
    variable = BUNDLES[name].reference_env
    monkeypatch.setenv(variable, "https://private.example/path?token=secret")
    main(["ls", name, "--json"])
    output = capsys.readouterr().out
    assert "secret" not in output and "private.example" not in output
    assert variable in output and json.loads(output)[0]["status"] == "unavailable"
    with pytest.raises(ValueError, match="remote") as exc:
        fetch(name)
    assert "secret" not in str(exc.value)


@pytest.mark.parametrize("name", PACKAGED)
def test_packaged_models_rechecked_after_load(name, monkeypatch, capsys):
    ready = fetch(name)
    assert ready.status == "ready" and not ready.fetchable
    assert ready.software_version != ready.weights_version
    assert hashlib.sha256(Path(ready.path).read_bytes()).hexdigest() == ready.weights_sha256
    assert integration_status(name).runnable
    main(["install", name, "--json"])
    assert json.loads(capsys.readouterr().out) == ready.to_dict()
    monkeypatch.setattr("mhctools._resources.load_resource_bytes", lambda filename: b"{}")
    assert artifact_status(name).status == "invalid"
    with pytest.raises(RuntimeError, match="force-reinstall"):
        fetch(name)
    assert not integration_status(name).located


@pytest.mark.parametrize("name", [*REFERENCES, *CHECKPOINTS])
def test_missing_release_offline_recommends_local_install(name, capsys):
    with pytest.raises(SystemExit) as exc:
        main(["fetch", name])
    assert exc.value.code == 2
    message = capsys.readouterr().err
    assert "offline" in message.lower() and f"mhctools install {name}" in message


def test_truncated_gzip_does_not_break_inventory(tmp_path, monkeypatch):
    path = tmp_path / "partial.fa.gz"
    path.write_bytes(gzip.compress(b">self\nACDEFGHIKLMN\n")[:-3])
    monkeypatch.setenv("MHCTOOLS_SELF_PROTEOME_FASTA", str(path))
    status = artifact_status("self-dissimilarity")
    assert status.status == "invalid" and not status.reference_sha256
    assert "MHCTOOLS_SELF_PROTEOME_FASTA" in status.detail


@pytest.mark.parametrize("name", CHECKPOINTS)
def test_runtime_is_opt_in_and_source_repair_preserves_weights(name, tmp_path, monkeypatch, capsys):
    local_release(name, tmp_path, monkeypatch)
    local_release(name, tmp_path, monkeypatch, registry=SOURCES)
    other = tmp_path / "selected store"
    status = fetch(name, data_dir=other)
    assert not status.software_version
    with pytest.raises(ValueError, match="--runtime"):
        inference_source(name, other)
    main(["fetch", name, "--runtime", "--data-dir", str(other), "--json"])
    row = json.loads(capsys.readouterr().out)
    assert row["software_version"] == SOURCES[name].revision
    assert row["weights_sha256"] == status.weights_sha256
    assert artifact_status(name).status == "missing"
    source = inference_source(name, other)
    victim = next(source / f for f in SOURCES[name].assets if f.endswith(".py"))
    victim.write_bytes(b"!" * victim.stat().st_size)
    damaged = artifact_status(name, other)
    assert damaged.status == "ready" and not damaged.software_version
    assert "--runtime" in damaged.detail and str(other) in damaged.detail
    assert fetch(name, runtime=True, data_dir=other).to_dict() == row


def test_runtime_rejected_for_other_artifacts():
    with pytest.raises(ValueError, match="--runtime"):
        fetch("itcell", runtime=True)
