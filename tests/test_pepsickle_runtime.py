"""Runtime selection/provenance without requiring host Pepsickle assets."""

import json
import shlex
import subprocess
import sys

import pytest

from mhctools import Panel, PeptideInput, Prediction, artifact_status, pepsickle_runtime_status
from mhctools.pepsickle import Pepsickle


def foreign_identity():
    return dict(package_version="foreign-package", model_key="gradient_boosting",
                weights_sha256="a" * 64, inference_sha256="b" * 64,
                features_sha256="c" * 64, python="3.8.20",
                executable="/foreign/python", packages={"scikit-learn": "0.23.2"})


def test_external_runtime_provenance_and_changed_asset_rejection(monkeypatch):
    monkeypatch.setattr("mhctools.pepsickle._identity_cache", {})
    monkeypatch.setattr("mhctools.pepsickle.runtime_identity",
                        lambda *a: pytest.fail("Host assets must not identify a foreign runtime"))
    calls = []
    changed = False

    def run(args, input, **kwargs):
        request = json.loads(input)
        calls.append(request)
        identity = foreign_identity()
        if changed:
            identity["weights_sha256"] = "d" * 64
        response = {"identity": identity}
        if "sequences" in request:
            response["results"] = {seq: [0.2] * (len(seq) - 1) + [0.0]
                                   for seq in request["sequences"]}
        return subprocess.CompletedProcess(args, 0, json.dumps(response), "")

    monkeypatch.setattr("mhctools.pepsickle.subprocess.run", run)
    status = pepsickle_runtime_status("in-vitro", python_executable=sys.executable)
    assert status.available and status.identity == foreign_identity()
    assert calls.pop()["operation"] == "probe"
    predictor = Pepsickle(model_type="in-vitro", proteasome_type="I", python_executable=sys.executable)
    assert predictor.isolate_subprocess
    result = predictor.predict_cleavage(PeptideInput("SIINFEKL"))
    assert "package:foreign-package" in result.model.version
    assert json.loads(dict(result.conditions)["runtime"]) == foreign_identity()
    assert len(result.sites) == 7
    assert len(calls) == 2  # inspect once, infer once
    for wrapped in (predictor, Panel([predictor])):
        calls.clear()
        pred = wrapped.predict(["SIINFEKL"])[0].preds[0]
        assert pred.score is None and pred.measurement_context.status == "missing"
        assert pred.predictor_version == result.model.version
        assert pred.software_version == "foreign-package"
        assert pred.weights_sha256 == "a" * 64
        assert pred.model_name == result.model.name
        assert not pred.weights_version
        assert Prediction.from_dict(pred.to_dict()) == pred
        frame = wrapped.predict_proteins_dataframe(
            {"a": "SIINFEKL", "b": "SIINFEKL"}, peptide_lengths=8)
        assert frame.software_version.tolist() == ["foreign-package"] * 2
        assert frame.score.tolist() == [1.0, 1.0]
        assert frame.weights_sha256.tolist() == ["a" * 64] * 2
        assert frame.predictor_version.tolist() == [pred.predictor_version] * 2
        # Unflanked predict(["SIINFEKL"]) skips NN inference while retaining full provenance;
        # only predict_proteins_dataframe runs the worker on ["SIINFEKL"].
        assert [request["sequences"] for request in calls] == [["SIINFEKL"]]
    changed = True
    with pytest.raises(RuntimeError, match="changed between inspection"):
        predictor.predict_cleavage("SIINFEKL")
    with pytest.raises(RuntimeError, match="changed between inspection"):
        predictor.predict_dataframe(["SIINFEKL"], c_flanks=["AAA"])


def test_missing_worker_and_gb_only_configuration(tmp_path, monkeypatch):
    # Real Python with site packages disabled, even if the test host has Pepsickle.
    empty = tmp_path / "empty-python"
    empty.write_text('#!/bin/sh\nexec %s -I -S "$@"\n' % shlex.quote(sys.executable))
    empty.chmod(0o755)
    monkeypatch.setenv("PEPSICKLE_PYTHON", str(empty))
    monkeypatch.setenv("PEPSICKLE_GB_PYTHON", str(tmp_path / "invalid-gb"))
    for family in ("epitope", "in-vitro-2"):
        status = pepsickle_runtime_status(family)
        assert not status.available and status.identity is None
        assert "pepsickle is not installed" in status.detail
        assert "PEPSICKLE_PYTHON" in status.detail
    assert "invalid-gb" in pepsickle_runtime_status("in-vitro").detail
    with pytest.raises(RuntimeError, match="PEPSICKLE_PYTHON"):
        Pepsickle().cleavage_probs("SIINFEKL")
    monkeypatch.delenv("PEPSICKLE_PYTHON")
    monkeypatch.setattr(sys, "executable", str(empty))
    assert "pepsickle is not installed" in pepsickle_runtime_status().detail


def test_runtime_status_validates_family_and_population():
    with pytest.raises(ValueError, match="Unknown Pepsickle"):
        pepsickle_runtime_status("other")
    with pytest.raises(ValueError, match="human_only"):
        pepsickle_runtime_status("in-vitro", human_only=True)


def test_default_population_agrees_across_runtime_catalog_and_inference(monkeypatch):
    monkeypatch.setenv("PEPSICKLE_PYTHON", sys.executable)
    monkeypatch.delenv("PEPSICKLE_GB_PYTHON", raising=False)
    calls = []

    def run(args, input, **kwargs):
        request = json.loads(input)
        calls.append((request["model_type"], request["human_only"]))
        return subprocess.CompletedProcess(args, 0, json.dumps({"identity": foreign_identity()}), "")

    monkeypatch.setattr(subprocess, "run", run)
    for family, human in [("epitope", True), ("in-vitro-2", False), ("in-vitro", False)]:
        options = dict(model_type=family, proteasome_type=None if family == "epitope" else "I")
        assert pepsickle_runtime_status(family).available
        assert calls.pop() == (family, human)
        assert Pepsickle(**options).human_only is human
        model = Pepsickle.catalog_cleavage_model(**options)
        if human:
            assert model.name == artifact_status("pepsickle").model_name == "pepsickle-in-vivo-human-only"
        else:
            assert "all-mammal" in model.name


def test_runtime_status_rejects_incomplete_worker_identity(tmp_path):
    launcher = tmp_path / "broken-worker"
    launcher.write_text("#!/bin/sh\necho '{\"identity\":{}}'\n")
    launcher.chmod(0o755)
    status = pepsickle_runtime_status(python_executable=launcher)
    assert not status.available and "Incomplete worker identity" in status.detail


def test_legacy_environment_selects_only_gradient_boosting(monkeypatch):
    monkeypatch.delenv("PEPSICKLE_PYTHON", raising=False)
    monkeypatch.setenv("PEPSICKLE_GB_PYTHON", sys.executable)
    assert Pepsickle(model_type="in-vitro", proteasome_type="C").python_executable == sys.executable
    assert Pepsickle().python_executable is None
    assert Pepsickle(model_type="in-vitro-2", proteasome_type="I").python_executable is None
    monkeypatch.setenv("PEPSICKLE_GB_PYTHON", "/nonexistent/pepsickle-python")
    with pytest.raises(RuntimeError, match="not runnable"):
        Pepsickle(model_type="in-vitro", proteasome_type="C")


def test_catalog_does_not_start_configured_external_runtime(monkeypatch):
    monkeypatch.setenv("PEPSICKLE_PYTHON", sys.executable)
    monkeypatch.setenv("PEPSICKLE_GB_PYTHON", sys.executable)
    monkeypatch.setattr("mhctools.pepsickle.subprocess.run",
                        lambda *a, **k: pytest.fail("Catalog must not start the legacy runtime"))
    model = Pepsickle.catalog_cleavage_model(model_type="in-vitro", proteasome_type="C")
    assert model.version.startswith("unresolved:")
    status = artifact_status("pepsickle")
    assert status.status == "configured" and status.path == sys.executable
    assert not status.version


def test_runtime_identity_inspection_error_is_explicit(monkeypatch):
    monkeypatch.setattr("mhctools.pepsickle._identity_cache", {})
    monkeypatch.setattr("mhctools.pepsickle.subprocess.run", lambda args, **kwargs:
                        subprocess.CompletedProcess(args, 1, "", "missing runtime assets"))
    predictor = Pepsickle(python_executable=sys.executable, human_only=True)
    with pytest.raises(RuntimeError, match="missing runtime assets"):
        predictor.cleavage_model()


def test_sequence_context_preserves_partial_terminal_knowledge_and_rejects_modifications(monkeypatch):
    from mhctools import predict_cleavage_batch
    from mhctools.pepsickle import PepsickleCleavage

    facade = PepsickleCleavage(model_type="in-vitro", proteasome_type="I")
    monkeypatch.setattr(facade.predictor, "_identity", foreign_identity)
    calls = []

    def score(sequences):
        calls.append(sequences)
        return {s: [0.25] * (len(s) - 1) + [0.0] for s in sequences}

    monkeypatch.setattr(facade.predictor, "cleavage_probs_many", score)
    inputs = [PeptideInput("SIINFEKL", n_term=n, c_term=c)
              for n, c in (("free", "unknown"), ("unknown", "free"),
                           ("unknown", "unknown"), ("acetylated", "unknown"),
                           ("unknown", "amidated"))]
    results = facade.predict_many(inputs)
    assert calls == [["SIINFEKL"]]
    assert [r.peptide for r in results] == inputs
    for result in results[:3]:
        assert len(result.sites) == 7
        assert "sequence_context_only" in dict(result.conditions)["input_scope"]
    assert all(r.unsupported_reason and not r.sites for r in results[3:])
    report = predict_cleavage_batch(
        [dict(id="parent", sequence="AASIINFEKL", scope="protein", fragments=[
            dict(id="conditional", start=2, end=10, n_term="free", c_term="unknown",
                 assumption="N-terminal cut occurs; retained C-terminal chemistry is unknown")])],
        [dict(id="apc", context="apc", models=[facade.model.name])],
        predictors={facade.model.name: facade}, raise_on_error=True)
    assert all(row["status"] == "assessed" for row in report["assessments"])
    assert report["assessments"][1]["result"]["peptide"]["c_term"] == "unknown"
