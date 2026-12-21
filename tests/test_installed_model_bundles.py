"""Verify the public pinned releases on hosts provisioned with mhctools fetch."""

from pathlib import Path
from zipfile import ZipFile

import pytest

from mhctools import artifact_status, load_reference_sequences
from mhctools.model_bundles import BUNDLES


pytestmark = pytest.mark.requires_external_tool


@pytest.mark.parametrize("name,count", [("iedb-foreignness", 4103), ("self-dissimilarity", 245535)])
def test_installed_fasta_matches_wrapper_digest(name, count, monkeypatch):
    monkeypatch.delenv(BUNDLES[name].reference_env, raising=False)
    status = artifact_status(name)
    if status.status == "missing":
        pytest.skip(f"Run mhctools fetch {name}")
    assert status.status == "ready", status.detail
    sequences, digest = load_reference_sequences(status.path)
    assert len(sequences) == count
    assert digest == status.reference_sha256


@pytest.mark.parametrize("name,count", [("mhcprime", 1), ("hlaiipred", 2), ("prepibind", 5)])
def test_installed_checkpoint_archives(name, count):
    """Inspect real checkpoint containers without unpickling publisher code."""
    status = artifact_status(name)
    if status.status == "missing":
        pytest.skip(f"Run mhctools fetch {name}")
    assert status.status == "ready", status.detail
    root = Path(status.path)
    checkpoints = [p for p in root.rglob("*") if p.suffix in (".pt", ".pth")]
    assert len(checkpoints) == count
    for path in checkpoints:
        with ZipFile(path) as archive:
            assert any(member.endswith("/data.pkl") for member in archive.namelist())
            assert any("/data/" in member for member in archive.namelist())
    if name == "prepibind":
        with (root / "emb_hla_esmc_small_0430.h5").open("rb") as embeddings:
            assert embeddings.read(8) == b"\x89HDF\r\n\x1a\n"
