"""Offline planning with small subsets of the vendors' vocabulary formats."""

import json
from pathlib import Path
import subprocess
import sys

import pytest

from mhctools import filter_supported_alleles, is_allele_supported, runtime_requirements
from mhctools.cli.integrations import predictors_main
from mhctools.metadata import list_predictor_metadata, predictor_metadata
from .test_netmhcpan_mhcseqs import _FakeCatalog, _FakeMhcseqs, _FakeRecord

DQ = "HLA-DQA1*01:02/DQB1*06:02"
DR = "HLA-DRB1*01:01"


def catalog(root, filename, text):
    path = root / filename
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)
    return path


def launcher(root, name):
    path = catalog(root, name, "#!/bin/sh\nexit 1\n")
    path.chmod(0o755)
    return str(path)


def test_all_registry_names_round_trip_and_have_runtime_plans():
    for name, meta in list_predictor_metadata().items():
        assert predictor_metadata(name) == meta
        runtime = runtime_requirements(name)
        row = json.loads(json.dumps(runtime.to_dict()))
        assert row["pip_packages"] and row["compatibility_group"]
        assert bool(row["worker_python_env"]) == bool(row["worker_pip_packages"])
        assert row["requires_model_download"] == bool(row["manual_assets"] or row["model_download_commands"])
    for query in (runtime_requirements, lambda name: filter_supported_alleles(name, [])):
        with pytest.raises(KeyError, match="Unknown predictor"):
            query("unregistered")


def test_runtime_plans_separate_native_and_external_interpreters():
    pan = runtime_requirements("netmhcpan42f-el-no-flank")
    assert pan == runtime_requirements("netMHCpan-4.2f-ba")
    assert pan.manual_assets == ("netMHCpan-4.2f",)
    assert {"tcsh", "gawk"} <= set(pan.system_packages)
    assert pan.compatibility_group == "dtu_binary"
    assert not runtime_requirements("merops").requires_model_download
    assert runtime_requirements("human-tapsmm") == runtime_requirements("tap-smm-human")
    assert predictor_metadata("mouse-tapsmm") == predictor_metadata("tap-smm-mouse")
    assert "models_class1_presentation" in runtime_requirements("mhcflurry").model_download_commands[0]
    assert "models_class1_pan" in runtime_requirements("mhcflurry-affinity").model_download_commands[0]
    assert "mhctools[mhcprime]" in runtime_requirements("MHCPrime").pip_packages
    keras = runtime_requirements("netcleave-i")
    assert keras == runtime_requirements("netcleave-ii")
    assert keras.worker_python_env == "NETCLEAVE_PYTHON"
    assert any(s.startswith("tensorflow") for s in keras.worker_pip_packages)
    assert not any(s.startswith("tensorflow") for s in keras.pip_packages)
    assert runtime_requirements("graph-pmhc").compatibility_group != keras.compatibility_group
    assert runtime_requirements("hlapollo").manual_assets


def test_class_ii_workers_provision_sequence_fallback():
    for name in ("AEGIS", "netmhciipan", "netmhciipan4-ba", "netmhciipan43k-el", "netmhciipan-iedb"):
        runtime = runtime_requirements(name)
        assert "mhcseqs" in runtime.pip_packages
        assert "mhcseqs data install catalog" in runtime.model_download_commands
    assert "mhctools fetch aegis" in runtime_requirements("aegis").model_download_commands
    assert "mhcseqs" not in runtime_requirements("netmhciipan3").pip_packages


def test_filter_keeps_order_duplicates_reasons_and_aliases():
    inputs = ["A0201", "HLA-E*01:03", "HLA-A*02:01", DR, "bad", "A0201", "HLA-A*02", "HLA-G*01:01"]
    accepted, rejected = filter_supported_alleles("HLApollo", iter(inputs))
    assert accepted == ["A0201", "HLA-A*02:01", "A0201"]
    assert [a for a, _ in rejected] == [inputs[i] for i in (1, 3, 4, 6, 7)]
    assert all(reason for _, reason in rejected)
    assert "class I" in rejected[1][1]
    assert [a for a in inputs if is_allele_supported("hlapollo", a)] == accepted
    assert filter_supported_alleles("hlapollo", "A0201") == (["A0201"], [])
    assert not is_allele_supported("netcleave-i", "A0201")
    with pytest.raises(TypeError):
        filter_supported_alleles("hlapollo", [None])


def test_bigmhc_uses_catalog_not_species_or_a_neural_import(tmp_path, monkeypatch):
    monkeypatch.setenv("BIGMHC_DIR", str(tmp_path))
    good, bad = filter_supported_alleles("bigmhc", ["A0201"])
    assert not good and bad[0][1].startswith("unverified")
    path = catalog(tmp_path, "data/pseudoseqs.csv", "mhc,2_A,2_G\nHLA-A*02:01,0,1\nH2-K*b,1,0\n")
    assert filter_supported_alleles("bigmhc-el", ["A0201", "C0332", "H-2-Kb"])[0] == ["A0201"]
    with path.open("a") as f:
        f.write("HLA-C*03:32,0,1\n")
    assert is_allele_supported("bigmhc-im", "HLA-C*03:32")


def test_missing_prepibind_source_is_unverified_and_wrong_class_is_rejected(tmp_path, monkeypatch):
    monkeypatch.setenv("MHCTOOLS_DATA_DIR", str(tmp_path))
    accepted, rejected = filter_supported_alleles("prepibind", [DQ, "A0201", DR])
    assert not accepted
    assert [a for a, reason in rejected if reason.startswith("unverified:")] == [DQ, DR]
    assert "class II" in rejected[1][1]


def test_mhcflurry_projection_and_caphla_heterodimers(tmp_path, monkeypatch):
    monkeypatch.setenv("MHCFLURRY_DEFAULT_CLASS1_PRESENTATION_MODELS_DIR", str(tmp_path))
    catalog(tmp_path, "affinity_predictor/allele_sequences.csv", "allele,sequence\nHLA-A*02:01,YFAM\n")
    assert is_allele_supported("mhcflurry", "HLA-A*02:01:01")
    assert not is_allele_supported("mhcflurry", "HLA-A*02:01N")
    monkeypatch.setenv("CAPHLA_HOME", str(tmp_path))
    catalog(tmp_path, "HLA_library.csv", f"Allele Name,MHC pseudo-seq\n{DQ},QEFF\n{DR},QEFF\n")
    accepted, bad = filter_supported_alleles("caphla-ba", [DQ, "DQB1*06:02", "DRB1_0101"])
    assert accepted == [DQ, "DRB1_0101"]
    assert bad[0][0] == "DQB1*06:02"


def test_mixmhc_catalogs_include_pan_sequences_and_exact_pairs(tmp_path, monkeypatch):
    monkeypatch.setenv("MIXMHCPRED_PATH", launcher(tmp_path, "MixMHCpred"))
    catalog(tmp_path, "lib/alleles_list.txt", "Allele\t9\nA0201\t1\n")
    catalog(tmp_path, "lib/MHC_I_sequences.txt", "Allele\tSequence\nC0332\tSHSM\n")
    assert filter_supported_alleles("mixmhcpred", ["A0201", "C0332", "B0706"])[0] == ["A0201", "C0332"]
    monkeypatch.setenv("MIXMHC2PRED_EXECUTABLE", launcher(tmp_path, "MixMHC2pred"))
    native = "DQA1_01_02__DQB1_06_02"
    catalog(tmp_path, "PWMdef/Alleles_map_Human__Mouse.txt",
            f"# Human and Mouse\nOfficialName\tAlleleName\n{DQ}\t{native}\n")
    assert filter_supported_alleles("mixmhc2pred", [native, DR, DQ, "DQB1*06:02"])[0] == [native, DQ]


def test_dtu_release_catalogs_and_mhcseqs_fallback(tmp_path, monkeypatch):
    from mhctools import mhcseqs_alleles

    monkeypatch.setenv("PATH", str(tmp_path / "bin"))
    dispatcher = launcher(tmp_path / "scripts", "run-pan-release")
    for version, allele in [("4.2c", "HLA-A02:01"), ("4.2f", "HLA-C03:32")]:
        root = tmp_path / ("netMHCpan-" + version)
        catalog(root, "data/version", "NetMHCpan version " + version)
        catalog(root, "data/allelenames", allele + " " + allele)
        (tmp_path / "bin").mkdir(exist_ok=True)
        (tmp_path / "bin" / root.name).symlink_to(dispatcher)
    c1, c2 = "DLA-88*001:01", "DLA-DRB1*001:01"
    cat = _FakeCatalog(
        records={c1: _FakeRecord(c1, "I", "A" * 182)},
        pairs={c2: (_FakeRecord("DLA-DRA", "II", "C" * 229), _FakeRecord(c2, "II", "D" * 89))},
        pseudoseqs={(c1, "netmhcpan"): "YYAMYRETAETRYVDTLYRTYSDYTWATDNYTWY",
                    (c2, "netmhciipan"): "QEFFIASGAAVDATMEASFEYYVIQETTYHVIFT"})
    monkeypatch.setattr(mhcseqs_alleles, "load_mhcseqs_catalog", lambda: (_FakeMhcseqs(), cat))
    names = ["A0201", "C0332", c1, c2]
    assert filter_supported_alleles("netmhcpan42c-el", names)[0] == ["A0201", c1]
    assert filter_supported_alleles("netMHCpan-4.2f-ba-no-flank", names)[0] == ["C0332", c1]
    assert filter_supported_alleles("netmhciipan43k", names)[0] == [c2]
    assert not is_allele_supported("netmhcpan3", c1)


def test_offline_cli_plan_is_machine_readable(capsys):
    result = predictors_main(["hlapollo", "merops", "--check", "plan", "--strict",
                              "--alleles", "A0201", DR, "--json"])
    assert result == 1
    pan, cleavage = json.loads(capsys.readouterr().out)
    assert pan["supported_alleles"] == ["A0201"]
    assert pan["rejected_alleles"][0][0] == DR
    assert "supported_alleles" not in cleavage
    assert not cleavage["is_allele_dependent"]


def test_planning_never_launches_models_or_downloads(tmp_path, monkeypatch):
    monkeypatch.setenv("BIGMHC_DIR", str(tmp_path))
    catalog(tmp_path, "data/pseudoseqs.csv", "mhc,2_A\nHLA-A*02:01,1\n")
    subprocess.run([sys.executable, "-c", """
import sys
def offline(event, args):
    if event in {'socket.connect', 'socket.getaddrinfo', 'subprocess.Popen'}:
        raise AssertionError(event)
sys.addaudithook(offline)
from mhctools import filter_supported_alleles, runtime_requirements, list_predictor_metadata
for name in list_predictor_metadata():
    runtime_requirements(name)
assert filter_supported_alleles('bigmhc', ['A0201'])[0] == ['A0201']
assert filter_supported_alleles('hlapollo', ['A0201'])[0] == ['A0201']
assert not {'torch', 'tensorflow', 'keras', 'onnxruntime'} & sys.modules.keys()
"""], check=True, cwd=Path(__file__).resolve().parents[1])
