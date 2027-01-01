# Copyright (c) 2026 Mount Sinai School of Medicine
# Licensed under the Apache License, Version 2.0.

"""Inventory and constructors must agree on the selected installation."""

import json
from pathlib import Path
import shutil
import sys

import pytest

import mhctools
from mhctools import artifacts
from mhctools.artifacts import artifact_status, resolve_artifact_path
from mhctools.cli.script import main
from tests.snapshot_fixtures import populate_snapshot


# Constructor, override argument, selected-path attribute, required inputs.
WRAPPERS = {
    "bigmhc": ("BigMHC", "bigmhc_path", "bigmhc_dir", {"alleles": ["A0201"]}),
    "caphla": ("CapHLA", "caphla_path", "caphla_home", {"alleles": ["A0201"]}),
    "cleavenet": ("CleaveNet", "cleavenet_home", "home", {}),
    "deepimmuno": ("DeepImmuno", "deepimmuno_home", "deepimmuno_home", {"alleles": ["A0201"]}),
    "deeptap": ("DeepTAP", "deeptap_home", "deeptap_home", {}),
    "eramer": ("ERAMER", "eramer_home", "pwm_path", {}),
    "graph-pmhc": (
        "GraphPMHC", "graph_pmhc_path", "graph_pmhc_home",
        {"alleles": ["HLA-DRB1*01:01"]},
    ),
    "mixtcrpred": ("MixTCRpred", "mixtcrpred_path", "mixtcrpred_home", {"model": "A0201_GILGFVFTL"}),
    "netcleave": ("NetCleave", "netcleave_path", "netcleave_dir", {}),
    "nettcr": ("NetTCR", "nettcr_path", "nettcr_dir", {}),
    "tlimmuno2": ("TLimmuno2", "tlimmuno2_home", "tlimmuno2_home", {"alleles": ["DRB1_0803"]}),
    "tlstab": ("TLStab", "tlstab_home", "tlstab_home", {"alleles": ["A0201"]}),
    "tulip": ("Tulip", "tulip_home", "tulip_home", {}),
}


@pytest.fixture
def isolated_snapshots(monkeypatch, tmp_path):
    home = tmp_path / "home"
    home.mkdir()
    monkeypatch.setattr(Path, "home", classmethod(lambda cls: home))
    monkeypatch.setenv("MHCTOOLS_DATA_DIR", str(tmp_path / "managed"))
    for snapshot in artifacts._SNAPSHOTS.values():
        monkeypatch.delenv(snapshot.environment_variable, raising=False)
    monkeypatch.delenv("ERAMER_PWM", raising=False)
    return home


def complete_checkout(root, name):
    populate_snapshot(root, name)
    if name == "caphla":
        (root / "HLA_library.csv").write_text(
            "Allele Name,MHC pseudo-seq\nHLA-A*02:01," + "A" * 34 + "\n")
    elif name == "graph-pmhc":
        seq229 = "ACDEFGHIKLMNPQRSTVWY" * 12
        (root / "gpmhc/mhc_seq_df.csv").write_text(
            ",id,allele,mhc_class,mhc_chain,gene,pseudo_sequence,full_sequence\n"
            f"0,1,DRA*01:01,II,alpha,DRA,ACDEFGHIKL,{seq229[:229]}\n"
            f"1,2,DRB1*01:01,II,beta,DRB1,ACDEFGHIKL,{seq229[:237]}\n")
        adj = [[0, 1], [1, 2]]
        (root / "models/baseline_model/json_input.json").write_text(json.dumps({
            "mhc_adj": [adj, adj, adj],
            "mhc_lens": [10, 10, 10],
            "dataloader_options": {
                "csv_to_df": {
                    "schema_options": [
                        [0, 1, 2, 3, 4], [0, 1, 2, 3, 4], [0, 1, 2, 3, 4],
                        [0, 1, 2, 3, 4], [0, 1, 2, 3, 4], [0, 1, 2, 3, 4],
                        10, "normal", 0,
                    ]
                }
            },
            "model_hyper_opts": {
                "batch_size": 8,
                "node_feat_size": 8,
                "graph_feat_size": 16,
                "edge_feat_size": 3,
                "gnn_layers": 2,
                "gnn_dropout": 0.0,
                "timesteps": 2,
                "rnn_dropout": 0.0,
                "classifier_dropout": 0.0,
                "bc_pad": 0,
                "readout": "recurrent",
                "posenc": 1,
            },
        }))
    elif name == "mixtcrpred":
        (root / "pretrained_models/info_models.csv").write_text(
            "MixTCRpred_model_name,Peptide,MHC,MHC_class,Host_species,Origin,Number_training_abTCR,AUC_5fold\n"
            "A0201_GILGFVFTL,GILGFVFTL,HLA-A*02:01,MHCI,HomoSapiens,Influenza,2079,0.94\n")
    elif name == "tlstab":
        (root / "TLStab/misc/updated_pseudosequences.csv").write_text(
            "allele,pseudosequence\n"
            "HLA-A*02:01,YFAMYGEKVAHTHVDTLYVRYHYYTWAVLAYTWY\n"
        )
    elif name == "tulip":
        (root / "configs/shallow.config.json").write_text("{}")
        (root / "model_weights/pytorch_model.bin").touch()
    return root


@pytest.fixture(params=sorted(WRAPPERS))
def installation(request, isolated_snapshots, monkeypatch):
    name = request.param
    snapshot = artifacts._SNAPSHOTS[name]
    target = artifacts.managed_path(name)
    populate_snapshot(target, name, managed=True)
    complete_checkout(target, name)
    if name == "cleavenet":
        from mhctools import cleavenet
        from mhctools.optional_backend import sha256_file
        # Keep checksum verification while using a tiny fixture asset.
        monkeypatch.setattr(cleavenet, "_ARTIFACTS", {
            "LICENSE": ("fixture", sha256_file(target / "LICENSE"), "text")})
    return name, snapshot, target, isolated_snapshots


def construct(name, **overrides):
    constructor, argument, attribute, inputs = WRAPPERS[name]
    instance = getattr(mhctools, constructor)(**inputs, **overrides)
    return Path(getattr(instance, attribute))


def expected_path(name, root):
    return root / "PWM.xlsx" if name == "eramer" else root


def test_inventory_covers_every_snapshot_wrapper():
    assert set(WRAPPERS) == set(artifacts._SNAPSHOTS)


def test_constructors_use_managed_snapshot(installation):
    name, snapshot, target, home = installation
    report = mhctools.integration_status(name, check="located")
    assert report.located and Path(report.path) == target
    assert construct(name) == expected_path(name, target)


@pytest.mark.parametrize("location", ["", "code"])
@pytest.mark.parametrize("complete", [False, True])
def test_partial_home_never_shadows_complete_install(installation, location, complete):
    name, snapshot, target, home = installation
    for directory in snapshot.checkout_names or ("cleavenet",):
        checkout = home / location / directory
        checkout.mkdir(parents=True, exist_ok=True)
        if complete:
            complete_checkout(checkout, name)
        else:
            marker = checkout / snapshot.required_paths[0]
            marker.parent.mkdir(parents=True, exist_ok=True)
            marker.touch()
        expected = (checkout if snapshot.checkout_names and (complete or name == "eramer")
                    else target)
        status = artifact_status(name)
        assert status.status == "ready"
        assert Path(status.path) == expected
        assert construct(name) == expected_path(name, expected)
        shutil.rmtree(checkout)


@pytest.mark.parametrize("override", ["argument", "environment"])
def test_explicit_selection_and_invalid_override_do_not_fall_back(installation, monkeypatch, override):
    name, snapshot, target, home = installation
    explicit = home / "custom"
    argument = WRAPPERS[name][1]
    kwargs = {argument: explicit} if override == "argument" else {}
    monkeypatch.setenv(snapshot.environment_variable, str(explicit))
    with pytest.raises(FileNotFoundError, match="incomplete"):
        construct(name, **kwargs)
    status = artifact_status(name)
    assert status.status == "missing"
    assert status.path == str(explicit)
    assert not mhctools.integration_status(name, check="located").located
    complete_checkout(explicit, name)
    assert mhctools.integration_status(name, check="located").located
    if override == "argument":
        monkeypatch.setenv(snapshot.environment_variable, str(home / "absent"))
    assert construct(name, **kwargs) == expected_path(name, explicit)


@pytest.mark.parametrize("name,pattern", [("nettcr", "*.tflite"), ("caphla", "ba_fold*.params")])
def test_explicit_install_requires_model_files(isolated_snapshots, name, pattern):
    root = complete_checkout(isolated_snapshots / "custom", name)
    for path in root.rglob(pattern):
        path.unlink()
    with pytest.raises(FileNotFoundError, match="missing"):
        resolve_artifact_path(name, root)


def test_custom_managed_root_and_provenance(isolated_snapshots, tmp_path):
    root = artifacts.managed_path("deeptap", data_dir=tmp_path / "other-data")
    populate_snapshot(root, "deeptap")
    with pytest.raises(FileNotFoundError, match="invalid provenance"):
        resolve_artifact_path("deeptap", data_dir=tmp_path / "other-data")
    populate_snapshot(root, "deeptap", managed=True)
    assert resolve_artifact_path("deeptap", data_dir=tmp_path / "other-data") == root


def test_eramer_file_and_directory_overrides(isolated_snapshots, monkeypatch):
    root = complete_checkout(isolated_snapshots / "ERAMER", "eramer")
    pwm = isolated_snapshots / "custom.xlsx"
    pwm.touch()
    monkeypatch.setenv("ERAMER_PWM", str(pwm))
    assert Path(mhctools.ERAMER().pwm_path) == pwm
    assert Path(mhctools.ERAMER(eramer_home=root).pwm_path) == root / "PWM.xlsx"
    assert Path(mhctools.ERAMER(eramer_home=root, pwm_path=pwm).pwm_path) == pwm
    pwm.unlink()
    assert artifact_status("eramer").status == "missing"
    with pytest.raises(FileNotFoundError, match="ERAMER_PWM"):
        mhctools.ERAMER()


def test_fetch_does_not_hide_invalid_override(isolated_snapshots, monkeypatch):
    monkeypatch.setenv("DEEPTAP_HOME", str(isolated_snapshots / "absent"))
    monkeypatch.setattr(artifacts, "_fetch_snapshot", lambda *a, **kw: pytest.fail("download attempted"))
    with pytest.raises(FileNotFoundError, match="DEEPTAP_HOME"):
        artifacts.fetch("deeptap")


LAUNCHERS = [
    ("prime", "PRIME_EXECUTABLE", "PRIME", mhctools.PRIME, "A0201"),
    ("mixmhc2pred", "MIXMHC2PRED_EXECUTABLE", "MixMHC2pred", mhctools.MixMHC2pred, "DRB1_0803"),
    ("mixmhcpred", "MIXMHCPRED_PATH", "MixMHCpred", mhctools.MixMHCpred, "A0201"),
]


def wrapper_launcher(constructor, allele, **kwargs):
    wrapper = constructor(alleles=[allele], **kwargs)
    return wrapper.executable if constructor is mhctools.MixMHCpred else wrapper.program_name


@pytest.mark.parametrize("name,variable,default,constructor,allele", LAUNCHERS)
def test_invalid_launcher_never_probes_substitute(
        tmp_path, monkeypatch, capsys, name, variable, default, constructor, allele):
    monkeypatch.setenv("PATH", str(tmp_path))
    substitute = tmp_path / default
    substitute.write_text('#!/bin/sh\necho ran > "$0.invoked"\n')
    substitute.chmod(0o755)
    invalid = tmp_path / "configured"
    monkeypatch.setenv(variable, str(invalid))
    for exists in (False, True):
        if exists:
            invalid.touch(mode=0o644)
        status = artifact_status(name)
        assert status.status == "missing" and not status.path
        assert variable in status.detail and str(invalid) in status.detail
        with pytest.raises(OSError, match=variable):
            wrapper_launcher(constructor, allele)
        with pytest.raises(RuntimeError, match=variable):
            mhctools.fetch(name)
        assert main(["predictors", name, "--check", "runnable", "--strict", "--json"]) == 1
        report, = json.loads(capsys.readouterr().out)
        assert not report["located"] and report["runnable"] is False
        assert report["detail"] == status.detail
        assert not (tmp_path / (default + ".invoked")).exists()
    assert wrapper_launcher(constructor, allele, program_name=str(substitute)) == str(substitute)


@pytest.mark.parametrize("name,variable,default,constructor,allele", LAUNCHERS)
def test_bare_launcher_override_matches_probe_and_wrapper(
        tmp_path, monkeypatch, name, variable, default, constructor, allele):
    monkeypatch.setenv("PATH", str(tmp_path))
    launcher = tmp_path / ("custom-" + default)
    launcher.write_text('#!/bin/sh\necho "$1" > "$0.invoked"\n')
    launcher.chmod(0o755)
    monkeypatch.setenv(variable, launcher.name)
    assert mhctools.fetch(name).path == wrapper_launcher(constructor, allele) == str(launcher)
    assert not (tmp_path / (launcher.name + ".invoked")).exists()
    report = mhctools.integration_status(name)
    assert report.runnable and report.path == str(launcher)
    args = {"prime": "-h", "mixmhcpred": "--help", "mixmhc2pred": ""}
    assert (tmp_path / (launcher.name + ".invoked")).read_text().strip() == args[name]


@pytest.mark.parametrize("platform,preferred,other", [
    ("linux", "MixMHC2pred_unix", "MixMHC2pred"),
    ("darwin", "MixMHC2pred", "MixMHC2pred_unix"),
])
def test_mixmhc2pred_bundle_selection(tmp_path, monkeypatch, platform, preferred, other):
    monkeypatch.setattr(sys, "platform", platform)
    monkeypatch.setenv("PATH", str(tmp_path))
    monkeypatch.delenv("MIXMHC2PRED_EXECUTABLE", raising=False)
    (tmp_path / other).touch(mode=0o755)
    assert artifact_status("mixmhc2pred").path == str(tmp_path / other)
    (tmp_path / preferred).touch(mode=0o755)
    assert artifact_status("mixmhc2pred").path == str(tmp_path / preferred)
    assert wrapper_launcher(mhctools.MixMHC2pred, "DRB1_0803") == str(tmp_path / preferred)
    monkeypatch.setenv("MIXMHC2PRED_EXECUTABLE", other)
    assert wrapper_launcher(mhctools.MixMHC2pred, "DRB1_0803") == str(tmp_path / other)


def test_mixmhc2pred_unix_and_lazy_default(tmp_path, monkeypatch):
    monkeypatch.setenv("PATH", str(tmp_path))
    monkeypatch.delenv("MIXMHC2PRED_EXECUTABLE", raising=False)
    assert wrapper_launcher(mhctools.MixMHC2pred, "DRB1_0803") == "MixMHC2pred"
    launcher = tmp_path / "MixMHC2pred_unix"
    launcher.touch(mode=0o755)
    assert wrapper_launcher(mhctools.MixMHC2pred, "DRB1_0803") == str(launcher)
    assert artifact_status("mixmhc2pred").path == str(launcher)


def test_incomplete_relative_checkout_does_not_select_same_named_command(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    (tmp_path / "checkout").mkdir()
    commands = tmp_path / "commands"
    commands.mkdir()
    (commands / "checkout").touch(mode=0o755)
    monkeypatch.setenv("PATH", str(commands))
    monkeypatch.setenv("MIXMHCPRED_PATH", "checkout")
    with pytest.raises(FileNotFoundError, match="checkout/MixMHCpred"):
        mhctools.resolve_manual_executable("MixMHCpred")
    assert not mhctools.integration_status("mixmhcpred", check="located").located


def test_mixmhcpred_inventory_respects_checkout_constraints(tmp_path, monkeypatch):
    for directory in ("works", "unsupported path"):
        checkout = tmp_path / directory
        checkout.mkdir()
        launcher = checkout / "MixMHCpred"
        launcher.touch(mode=0o755)
        monkeypatch.setenv("MIXMHCPRED_PATH", str(checkout))
        if directory == "works":
            assert mhctools.fetch("mixmhcpred").path == str(launcher)
        else:
            with pytest.raises(ValueError, match="spaces"):
                wrapper_launcher(mhctools.MixMHCpred, "A0201")
            report = mhctools.integration_status("mixmhcpred", check="located")
            assert not report.located and "spaces" in report.detail
