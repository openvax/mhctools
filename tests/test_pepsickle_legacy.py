"""Live legacy-artifact tests; setup_test_backends.py pepsickle provisions these."""

import json
import os
import subprocess
import sys
from pathlib import Path

import pytest

from mhctools import (
    load_cleavage_batch, pepsickle_runtime_status, predict_cleavage_batch,
    write_cleavage_batch,
)
from mhctools.pepsickle import Pepsickle


pytestmark = [
    pytest.mark.requires_external_tool,
    pytest.mark.skipif(
        not os.environ.get("PEPSICKLE_GB_PYTHON"),
        reason="Configure PEPSICKLE_GB_PYTHON for legacy-artifact inference"),
]
SEQUENCE = "LSRKVAELVHFLLLKYRAR"


@pytest.mark.parametrize("family,human_only", [
    ("epitope", False), ("epitope", True),
    ("in-vitro-2", False), ("in-vitro-2", True),
])
def test_isolated_neural_models_match_upstream(family, human_only, monkeypatch):
    worker = os.environ.get("PEPSICKLE_PYTHON") or os.environ["PEPSICKLE_GB_PYTHON"]
    monkeypatch.setenv("PEPSICKLE_PYTHON", worker)
    monkeypatch.setenv("PEPSICKLE_GB_PYTHON", "/missing/gb")
    status = pepsickle_runtime_status(family, human_only=human_only)
    assert status.available, status.detail
    assert status.identity["package_version"] == "0.1.3"
    script = """
import json, sys
from pepsickle import model_functions as mf
family, human_only, sequence = sys.argv[1:]
init = mf.initialize_epitope_model if family == "epitope" else mf.initialize_digestion_model
model = init(human_only=human_only == "True")
profiles = {kind: [float(r[2]) for r in mf.predict_protein_cleavage_locations(
    sequence, model, mod_type=family, proteasome_type=kind)]
    for kind in (["C"] if family == "epitope" else ["C", "I"])}
print(json.dumps(profiles))
"""
    completed = subprocess.run([worker, "-c", script, family, str(human_only), SEQUENCE],
                               text=True, capture_output=True, check=True, timeout=120)
    for kind, profile in json.loads(completed.stdout).items():
        model = Pepsickle(model_type=family, human_only=human_only,
                          proteasome_type=None if family == "epitope" else kind)
        result = model.predict_cleavage(SEQUENCE)
        assert [s.score for s in result.sites] == pytest.approx(profile[:-1])
        assert json.loads(dict(result.conditions)["runtime"]) == status.identity
        assert status.identity["weights_sha256"] in result.model.version


def test_legacy_ci_profiles_match_direct_upstream_and_round_trip(tmp_path):
    # Conformance sequence only: this published MAGE-A3 substrate occurs in
    # upstream's training inputs and is deliberately not labeled held out.
    script = """
import json
from pepsickle.model_functions import initialize_digestion_gb_model, predict_protein_cleavage_locations
model = initialize_digestion_gb_model()
profiles = {kind: [float(row[2]) for row in predict_protein_cleavage_locations(
    'LSRKVAELVHFLLLKYRAR', model, mod_type='in-vitro', proteasome_type=kind)] for kind in ('C', 'I')}
print(json.dumps(profiles))
"""
    completed = subprocess.run([os.environ["PEPSICKLE_GB_PYTHON"], "-c", script],
                               text=True, capture_output=True, check=True, timeout=120)
    expected = json.loads(completed.stdout)
    models = ["pepsickle-in-vitro-all-mammal-" + kind
              for kind in ("constitutive", "immunoproteasome")]
    report = predict_cleavage_batch(
        [dict(id="native", peptide=SEQUENCE[3:16], n_flank=SEQUENCE[:3], c_flank=SEQUENCE[16:],
              source_start=40, evidence=[dict(kind="conformance", held_out=False)])],
        [dict(id="tumor", context="tumor", models=models)], raise_on_error=True)
    for row, kind in zip(report["assessments"], ("C", "I")):
        assert row["status"] == "assessed"
        result = row["result"]
        assert [s["score"] for s in result["sites"]] == pytest.approx(expected[kind][:-1])
        assert result["sites"][0]["source_bond"] == 41
        runtime = json.loads(dict(result["conditions"])["runtime"])
        assert runtime["python"].startswith("3.8.")
        assert runtime["packages"]["scikit-learn"] == "0.23.2"
        assert "runtime-sha256:" in report["models"][row["model"]]["version"]
    assert expected["C"] != expected["I"]
    path = tmp_path / "legacy.json"
    write_cleavage_batch(report, path)
    assert load_cleavage_batch(path) == report


def test_legacy_runtime_needs_no_host_pepsickle_install(monkeypatch):
    monkeypatch.delenv("PEPSICKLE_PYTHON", raising=False)
    monkeypatch.setattr("mhctools.pepsickle.runtime_identity",
                        lambda *a: pytest.fail("Host Pepsickle must not be inspected"))
    result = Pepsickle(model_type="in-vitro", proteasome_type="C").predict_cleavage(SEQUENCE)
    status = pepsickle_runtime_status("in-vitro")
    assert status.available, status.detail
    assert status.identity == json.loads(dict(result.conditions)["runtime"])
    assert len(result.sites) == len(SEQUENCE) - 1
    assert all(0 <= site.score <= 1 for site in result.sites)


def test_wada_observed_products_survive_real_batch_overlay_and_reload(tmp_path):
    root = Path(__file__).resolve().parents[1]
    path, html = tmp_path / "wada.json", tmp_path / "wada.html"
    subprocess.run([sys.executable, "-m", "scripts.evaluate_wada_cleavage",
                    "--out", str(path), "--html", str(html)],
                   cwd=root, capture_output=True, text=True, check=True, timeout=180)
    report = load_cleavage_batch(path)
    assert report["experimental_assay"]["species"] == "Mus musculus"
    assert sum(len(v["observed_products"]) for v in report["inputs"]) == 47
    assert all(row["status"] == "assessed" for row in report["assessments"])
    assert all(item["prediction"]["score"] is not None
               for row in report["experimental_product_overlays"] for item in row["observed_bonds"])
    assert all(r["result"]["peptide"]["n_term"] == "unknown" for r in report["assessments"])
    # Preserve endpoint semantics even when an experimentally observed product
    # retains a construct terminus: there is no bond to score at that endpoint.
    a, c = report["assessments"]
    assert c["overlays"][0]["n_boundary"]["status"] == "sequence_endpoint"
    assert a["overlays"][1]["c_boundary"]["status"] == "scored"
    recorded = load_cleavage_batch(root / "tests/data/wada2018/pepsickle-gb-evaluation.json")
    for actual, reference in zip(report["assessments"], recorded["assessments"]):
        assert [s["score"] for s in actual["result"]["sites"]] == pytest.approx(
            [s["score"] for s in reference["result"]["sites"]])
    text = html.read_text()
    assert "37" in text and "first_detected_hours" in text and "Mus musculus" in text
