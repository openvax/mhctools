"""Model provenance follows the loaded weights through every prediction door."""

import json
import sys
import types
from pathlib import Path

import pandas as pd
import pytest

from mhctools import MHCflurry, MHCflurry_Affinity, Panel, artifact_status, fetch, integration_status
from mhctools import mhcflurry as wrapper
from mhctools.cli.script import main
from .common import write_mhcflurry_models


MHCFLURRY_TWINS = (MHCflurry, MHCflurry_Affinity)
PREDICTION_DOORS = (
    "predict_dataframe", "predict_proteins_dataframe", "predict_peptides_dataframe",
)


def fake_backend():
    alleles = ["HLA-A*02:01"]

    def affinity(peptides, alleles, include_percentile_ranks=True):
        return pd.DataFrame(dict(
            peptide=peptides, allele=alleles, prediction=[12.5] * len(peptides),
            prediction_percentile=[1.5] * len(peptides),
        ))

    def presentation(peptides, alleles, **kwargs):
        return pd.DataFrame(dict(
            peptide=peptides, peptide_num=range(len(peptides)),
            best_allele=["HLA-A*02:01"] * len(peptides),
            presentation_score=[0.75] * len(peptides),
            presentation_percentile=[2.0] * len(peptides),
            processing_score=[0.25] * len(peptides),
        ))

    aff = types.SimpleNamespace(
        supported_alleles=alleles, predict_to_dataframe=affinity,
    )
    return types.SimpleNamespace(
        supported_alleles=alleles, affinity_predictor=aff, predict=presentation,
    )


@pytest.fixture
def installed_models(monkeypatch, tmp_path):
    package = types.ModuleType("mhcflurry")
    package.__version__ = "2.2.1"
    downloads = types.ModuleType("mhcflurry.downloads")
    state = {"release": "2.2.0", "loads": []}
    downloads.get_current_release = lambda: state["release"]
    downloads.get_path = lambda name, subdir="", test_exists=True: str(
        tmp_path / str(state["release"]) / name / subdir)
    downloads.get_default_class1_presentation_models_dir = lambda test_exists=True: downloads.get_path(
        "models_class1_presentation", "models")
    downloads.get_default_class1_models_dir = lambda test_exists=True: downloads.get_path(
        "models_class1_pan", "models.combined")

    def load(kind, path):
        state["loads"].append((kind, path))
        backend = fake_backend()
        return backend if kind == "presentation" else backend.affinity_predictor

    package.Class1PresentationPredictor = types.SimpleNamespace(
        load=lambda path=None: load("presentation", path))
    package.Class1AffinityPredictor = types.SimpleNamespace(
        load=lambda path=None: load("affinity", path))
    package.downloads = downloads
    monkeypatch.setitem(sys.modules, "mhcflurry", package)
    monkeypatch.setitem(sys.modules, "mhcflurry.downloads", downloads)
    monkeypatch.setattr(wrapper, "_model_cache", {})
    return package, downloads, state


@pytest.mark.parametrize("cls", MHCFLURRY_TWINS)
def test_loaded_weight_identity_follows_the_batch_and_survives_relocation(cls, installed_models):
    _, downloads, state = installed_models
    if cls is MHCflurry:
        root = Path(downloads.get_default_class1_presentation_models_dir())
        name = "mhcflurry-presentation"
    else:
        root = Path(downloads.get_default_class1_models_dir())
        name = "mhcflurry-affinity"
    weights = write_mhcflurry_models(root, presentation=cls is MHCflurry)
    model = cls(alleles=["HLA-A*02:01"], default_peptide_lengths=[9])
    inventory = artifact_status(name)
    assert inventory.software_version == "2.2.1"
    assert inventory.weights_version == "2.2.0"
    assert len(inventory.weights_sha256) == 64
    weights.write_bytes(b"second")
    assert artifact_status(name).weights_sha256 != inventory.weights_sha256
    for wrapped in (model, Panel([model])):
        frame = wrapped.predict_proteins_dataframe({"source": "SIINFEKLA"})
        assert set(frame.software_version) == {"2.2.1"}
        assert set(frame.model_name) == {name}
        assert set(frame.weights_version) == {"2.2.0"}
        assert set(frame.weights_sha256) == {inventory.weights_sha256}
    assert len(state["loads"]) == 1


@pytest.mark.parametrize("cls", MHCFLURRY_TWINS)
def test_default_model_version_reaches_every_prediction_door(cls, installed_models):
    model = cls(alleles=["HLA-A*02:01"], default_peptide_lengths=[9])
    assert model.predictor_version == "2.2.1+release-2.2.0"
    frames = []
    for door in PREDICTION_DOORS:
        inputs = {"protein": "SIINFEKLA"} if "proteins" in door else ["SIINFEKLA"]
        if door == "predict_peptides_dataframe":
            with pytest.warns(DeprecationWarning):
                frame = getattr(model, door)(inputs)
        else:
            frame = getattr(model, door)(inputs)
        assert set(frame.predictor_version) == {model.predictor_version}
        frames.append(frame)
    for frame in frames[1:]:
        columns = ["peptide", "allele", "kind", "value", "score", "percentile_rank"]
        pd.testing.assert_frame_equal(frames[0][columns], frame[columns])


@pytest.mark.parametrize("cls", MHCFLURRY_TWINS)
@pytest.mark.parametrize("source", ["injected", "path", "environment", "no_release"])
@pytest.mark.parametrize("version", [None, "custom-weights-7"])
def test_custom_models_are_never_labeled_as_default_release(
    cls, source, version, installed_models, tmp_path,
):
    _, downloads, state = installed_models
    options = {"predictor_version": version}
    if source == "injected":
        backend = fake_backend()
        options["predictor"] = backend if cls is MHCflurry else backend.affinity_predictor
    elif source == "path":
        options["models_path"] = str(tmp_path / "custom")
    elif source == "environment":
        downloads.get_default_class1_presentation_models_dir = lambda: str(tmp_path / "custom")
        downloads.get_default_class1_models_dir = lambda: str(tmp_path / "custom")
    else:
        state["release"] = None
    model = cls(alleles=["HLA-A*02:01"], **options)
    assert model.predictor_version == version
    frame = model.predict_dataframe(["SIINFEKLA"])
    assert not frame.weights_version.any()
    assert not frame.weights_sha256.any()
    if version is None:
        assert frame.predictor_version.isna().all()
    else:
        assert set(frame.predictor_version) == {version}


@pytest.mark.parametrize("cls", MHCFLURRY_TWINS)
def test_cached_object_keeps_its_version_and_release_switch_loads_new_weights(cls, installed_models):
    package, _, state = installed_models
    first = cls(alleles=["HLA-A*02:01"])
    package.__version__ = "3.0.0"
    reused = cls(alleles=["HLA-A*02:01"])
    assert reused.predictor is first.predictor
    assert reused.predictor_version == first.predictor_version == "2.2.1+release-2.2.0"
    assert len(state["loads"]) == 1
    state["release"] = "3.0.0"
    switched = cls(alleles=["HLA-A*02:01"])
    assert switched.predictor is not first.predictor
    assert switched.predictor_version == "3.0.0+release-3.0.0"
    assert first.predictor_version == "2.2.1+release-2.2.0"
    assert len(state["loads"]) == 2


@pytest.mark.parametrize("cls", MHCFLURRY_TWINS)
@pytest.mark.parametrize("version", ["", " ", 12])
def test_explicit_version_must_be_a_nonempty_string(cls, version, installed_models):
    with pytest.raises(ValueError, match="predictor_version"):
        cls(alleles=["HLA-A*02:01"], predictor_version=version)


def test_public_composite_version_checks_actual_model_path(installed_models, tmp_path):
    from mhctools import mhcflurry_composite_version, mhcflurry_model_versions

    assert mhcflurry_model_versions() == ("2.2.1", "2.2.0")
    assert mhcflurry_composite_version() == "2.2.1+release-2.2.0"
    with pytest.raises(RuntimeError, match="custom"):
        mhcflurry_composite_version(str(tmp_path / "custom"))


def test_legacy_conversion_accepts_provenance_without_changing_legacy_schema():
    from mhctools import BindingPrediction, BindingPredictionCollection

    binding = BindingPrediction(peptide="SIINFEKLA", allele="HLA-A*02:01", affinity=12.5)
    original = binding.to_dict()
    collection = BindingPredictionCollection([binding])
    outputs = [
        binding.to_pred(predictor_version="experiment-1"),
        collection.to_preds(predictor_version="experiment-1")[0],
        collection.to_peptide_preds(predictor_version="experiment-1")[0].preds[0],
    ]
    assert all(pred.predictor_version == "experiment-1" for pred in outputs)
    assert binding.to_dict() == original
    assert binding.to_pred().predictor_version == ""
    assert collection.to_preds()[0].predictor_version == ""
    assert collection.to_peptide_preds()[0].preds[0].predictor_version == ""


def test_unversioned_legacy_predictor_retains_the_original_empty_string():
    from mhctools import RandomBindingPredictor

    model = RandomBindingPredictor(alleles=["HLA-A*02:01"])
    assert model.predict_dataframe(["SIINFEKLA"]).predictor_version.tolist() == [""]


@pytest.mark.parametrize("custom", [False, True])
def test_affinity_fallback_uses_the_presentation_objects_actual_provenance(
    installed_models, tmp_path, custom, capsys, monkeypatch,
):
    _, downloads, state = installed_models
    monkeypatch.delenv("MHCFLURRY_DEFAULT_CLASS1_MODELS", raising=False)
    standalone = downloads.get_default_class1_models_dir()

    def absent_standalone(test_exists=True):
        if not test_exists:
            return standalone
        raise RuntimeError("standalone affinity bundle missing")

    downloads.get_default_class1_models_dir = absent_standalone
    if custom:
        downloads.get_default_class1_presentation_models_dir = \
            lambda **kwargs: str(tmp_path / "custom")
    root = Path(downloads.get_default_class1_presentation_models_dir())
    write_mhcflurry_models(root)
    assert artifact_status("mhcflurry-affinity").status == "missing"
    assert main(["predictors", "mhcflurry-affinity", "--strict", "--json"]) == 0
    report, = json.loads(capsys.readouterr().out)
    assert report["name"] == "mhcflurry-affinity"
    assert report["path"] == str(root) and "presentation" in report["detail"]
    assert not state["loads"]
    presentation = MHCflurry(alleles=["HLA-A*02:01"])
    affinity = MHCflurry_Affinity(alleles=["HLA-A*02:01"])
    assert report["weights_sha256"]
    for key, value in affinity.model_identity.identity_fields().items():
        assert report[key] == value
    assert affinity.predictor is presentation.predictor.affinity_predictor
    expected = None if custom else "2.2.1+release-2.2.0"
    assert affinity.predictor_version == presentation.predictor_version == expected
    assert len(state["loads"]) == 1
    assert affinity.predict_dataframe(["SIINFEKLA"]).value.tolist() == [12.5]
    monkeypatch.setattr("mhctools.artifacts.shutil.which", lambda name: None)
    with pytest.raises(RuntimeError, match="mhcflurry-downloads"):
        fetch("mhcflurry-affinity", version="2.2.0")


@pytest.mark.parametrize("name", ["mhcflurry", "mhcflurry-affinity"])
@pytest.mark.parametrize("damage", [
    "empty", "manifest", "partial", "truncated", "override", "config", "checkpoint"])
def test_incomplete_models_fail_inventory_and_strict_checks(
        installed_models, tmp_path, monkeypatch, capsys, name, damage):
    _, downloads, state = installed_models
    presentation = name == "mhcflurry"
    resolver = ("get_default_class1_presentation_models_dir" if presentation
                else "get_default_class1_models_dir")
    if not presentation:
        write_mhcflurry_models(Path(downloads.get_default_class1_presentation_models_dir()))
    root = Path(getattr(downloads, resolver)())
    if damage == "override":
        root = tmp_path / "custom"
        variable = ("MHCFLURRY_DEFAULT_CLASS1_PRESENTATION_MODELS_DIR" if presentation
                    else "MHCFLURRY_DEFAULT_CLASS1_MODELS")
        monkeypatch.setenv(variable, str(root))

        def override(test_exists=True):
            if test_exists:
                raise OSError("Missing override")
            return str(root)

        setattr(downloads, resolver, override)
        with pytest.raises(RuntimeError, match=variable):
            fetch(name)
    elif damage == "empty":
        root.mkdir(parents=True)
    else:
        weights = write_mhcflurry_models(root, presentation=presentation)
        if damage == "manifest":
            (weights.parent / "manifest.csv").unlink()
        elif damage == "config":
            (weights.parent / "manifest.csv").write_text("model_name,allele\ntest,pan-class1\n")
        elif damage == "checkpoint":
            (weights.parent / "manifest.csv").write_text(
                "model_name,allele,config_json,checkpoint_best_weights\n"
                "test,pan-class1,{},checkpoints/best/weights_test.npz\n")
        elif damage == "partial":
            with (weights.parent / "manifest.csv").open("a") as handle:
                handle.write("second,pan-class1,{}\n")
        else:
            if presentation:
                weights = root / "processing_predictor_without_flanks" / "weights_test.npz"
            weights.write_bytes(b"")
    inventory = artifact_status(name)
    assert inventory.status == "missing" and not inventory.weights_sha256
    assert not integration_status(name, check="located").located
    assert main(["predictors", name, "--strict", "--json"]) == 1
    report, = json.loads(capsys.readouterr().out)
    assert not report["runnable"] and str(root) in report["detail"]
    if damage == "override":
        assert f"unset {variable}" in report["detail"]
        assert "mhctools fetch" not in report["detail"]
    else:
        assert f"mhctools fetch {name}" in report["detail"]
    assert not state["loads"]
