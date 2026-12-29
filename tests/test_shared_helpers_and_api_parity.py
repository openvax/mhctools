"""Regression tests for PR 6b (#905 item 4, #908, #909, #917).

Covers thin shared validation/protein-scanning helpers, BigMHC non-HLA guard,
cross-instance caching & deduplication, MultiSample single-allele batching,
ModelIdentity/predictor_version/predictor_name provenance, Panel uninstantiated
class kind_support, and cross-predictor API/export parity.
"""

from __future__ import annotations

import csv
import inspect
from io import StringIO
import subprocess
import types

import numpy as np
import pandas as pd
import pytest

import mhctools
from mhctools import (
    BigMHC,
    BigMHC_EL,
    BigMHC_IM,
    Calis,
    CapHLA,
    CapHLA_EL,
    CavacoHalfLife,
    Class1Presentation,
    Class1ProcessingPredictor,
    DeepImmuno,
    HumanTAPSMM,
    IEDBForeignness,
    IedbNetMHCcons,
    Kind,
    MHCPrime,
    MHCflurry,
    MHCflurry_Affinity,
    MHCflurry_Processing,
    MixMHC2pred,
    MultiSample,
    NetChop,
    NetMHC,
    NetMHC4,
    NetMHCIIpan,
    NetMHCIIpan43,
    NetMHCcons,
    NetMHCpan,
    NetMHCpan28,
    NetMHCpan3,
    NetMHCstabpan,
    PREpiBind,
    PRIME,
    Panel,
    Pepsickle,
    PlifePred2,
    RandomBindingPredictor,
    SMM,
    SelfDissimilarity,
    TLimmuno2,
    UnsupportedAllele,
    prepibind_ic50_500,
    prepibind_ic50_1000,
    prepibind_ms,
    specs_for_predictor,
)
from mhctools._validation import (
    deduplicate_batch,
    normalize_pair_inputs,
    split_allele_inputs,
    validate_timeout,
)
from mhctools.allele_normalization import normalize_allele_name_or_raw
from mhctools.base_commandline_predictor import BaseCommandlinePredictor
from mhctools.base_predictor import BasePredictor, DEFAULT_CLASS_I_PEPTIDE_LENGTHS
from mhctools.binding_prediction import BindingPrediction
from mhctools.binding_prediction_collection import BindingPredictionCollection
import mhctools.cli as mhctools_cli
from mhctools.mixmhc2pred import parse_mixmhc2pred_results
from mhctools.panel import _step_kind_support
from mhctools.pred import PeptideResult, Prediction
from mhctools.prime import parse_prime_results
from tests.snapshot_fixtures import populate_snapshot


# ---------------------------------------------------------------------------
# Thin validation helpers & peptide_lengths normalization (#909)
# ---------------------------------------------------------------------------


def test_split_allele_inputs_and_deduplicate_batch():
    assert split_allele_inputs(None) == []
    assert split_allele_inputs("HLA-A*02:01, HLA-B*07:02") == [
        "HLA-A*02:01",
        "HLA-B*07:02",
    ]
    with pytest.raises(TypeError):
        split_allele_inputs(["HLA-A*02:01", 123])  # type: ignore[list-item]

    seen = []

    def score(unique_keys):
        seen.append(list(unique_keys))
        return [f"s:{k}" for k in unique_keys]

    assert deduplicate_batch(["a", "b", "a", "c", "b"], score) == [
        "s:a",
        "s:b",
        "s:a",
        "s:c",
        "s:b",
    ]
    assert seen == [["a", "b", "c"]]
    assert deduplicate_batch([], score) == []


def test_normalize_pair_inputs_and_allele_or_raw_none_guard():
    peps, alleles = normalize_pair_inputs([("siinfekl", "HLA-A*02:01")])
    assert peps == ["SIINFEKL"]
    assert alleles == ["HLA-A*02:01"]
    with pytest.raises(ValueError, match="length"):
        normalize_pair_inputs(["SIINFEKL", "GILGFVFTL"], ["HLA-A*02:01"])
    with pytest.raises(TypeError):
        normalize_allele_name_or_raw(None)


def test_peptide_lengths_accept_np_int64_and_reject_bool_or_nonpositive():
    pred = BasePredictor(
        alleles=["HLA-A*02:01"],
        default_peptide_lengths=[np.int64(9), np.int64(10)],  # type: ignore[list-item]
    )
    assert pred.default_peptide_lengths == [9, 10]
    assert pred._check_peptide_lengths(np.int64(9)) == [9]  # type: ignore[arg-type]
    for bad in ([True], [0], [-1], []):
        with pytest.raises((TypeError, ValueError)):
            BasePredictor(alleles=["HLA-A*02:01"], default_peptide_lengths=bad)

    panel = Panel(
        [RandomBindingPredictor(alleles=["HLA-A*02:01"])],
        default_peptide_lengths=[np.int64(9)],
    )
    assert panel.default_peptide_lengths == [9]
    with pytest.raises(ValueError):
        Panel([RandomBindingPredictor()], default_peptide_lengths=[True])
    with pytest.raises(ValueError):
        Panel([RandomBindingPredictor()], default_peptide_lengths=[-5])


# ---------------------------------------------------------------------------
# BigMHC (#917 non-HLA rejection, #905 caching/dedup, #908, #909)
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    "allele",
    ["H-2-Kb", "H2-Db", "DLA-88*501:01", "Mamu-A1*001:01", "HLA-DRB1*01:01"],
)
@pytest.mark.parametrize("cls", [BigMHC, BigMHC_EL, BigMHC_IM])
def test_bigmhc_rejects_non_hla_and_class2_alleles(tmp_path, cls, allele):
    home = populate_snapshot(tmp_path, "bigmhc")
    with pytest.raises(UnsupportedAllele):
        cls([allele], bigmhc_path=str(home))

    valid = cls(["HLA-A*02:01"], bigmhc_path=str(home))
    with pytest.raises(UnsupportedAllele):
        valid.predict_pairs([("SIINFEKL", allele)])


def test_bigmhc_comma_alleles_protein_scan_dedup_and_provenance(tmp_path):
    home = populate_snapshot(tmp_path, "bigmhc")
    predictor = BigMHC_EL(
        "HLA-A*02:01, HLA-B*07:02",
        bigmhc_path=str(home),
    )
    assert predictor.alleles == ["HLA-A*02:01", "HLA-B*07:02"]
    assert predictor.uses_flanking_sequences is False
    assert predictor.default_peptide_lengths == DEFAULT_CLASS_I_PEPTIDE_LENGTHS

    seen_calls = []

    def fake_predict_raw(peptides, alleles):
        seen_calls.append(list(zip(peptides, alleles)))
        return [0.5] * len(peptides)

    predictor._predict_raw = fake_predict_raw  # type: ignore[method-assign]
    scanned = predictor.predict_proteins(
        {"p1": "SIINFEKLSIINFEKL", "short": "AAA"},
        peptide_lengths=[8],
    )
    assert list(scanned) == ["p1", "short"]
    assert scanned["short"] == []
    assert len(scanned["p1"]) == 9
    # Duplicate 8-mer SIINFEKL at offset 0 and offset 8 was deduplicated.
    called_peptides = [pep for pep, _ in seen_calls[0]]
    assert called_peptides.count("SIINFEKL") == 2  # once per allele, not 4x
    first_pred = scanned["p1"][0].preds[0]
    assert first_pred.source_sequence_name == "p1"
    assert first_pred.offset == 0
    assert first_pred.predictor_version == predictor.predictor_version
    assert first_pred.software_version == predictor.predictor_version
    assert first_pred.model_name == "BigMHC_EL"

    df = predictor.predict_proteins_dataframe(
        {"p1": "SIINFEKLA"}, peptide_lengths=[8], sample_name="s1"
    )
    assert set(df["sample_name"]) == {"s1"}
    assert set(df["model_name"]) == {"BigMHC_EL"}


# ---------------------------------------------------------------------------
# CapHLA (#905 caching/dedup, #908, #909)
# ---------------------------------------------------------------------------


def _caphla_fixture(tmp_path):
    populate_snapshot(tmp_path, "caphla")
    for filename in ("BA_model.py", "EL_model.py"):
        (tmp_path / filename).touch()
    with (tmp_path / "HLA_library.csv").open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(("Allele Name", "MHC pseudo-seq"))
        writer.writerow(("HLA-A*02:01", "A" * 34))
        writer.writerow(("HLA-DRB1*15:01", "D" * 34))
    return tmp_path


def test_caphla_comma_alleles_unsupported_allele_protein_scan_and_provenance(tmp_path):
    home = _caphla_fixture(tmp_path)
    with pytest.raises(UnsupportedAllele):
        CapHLA("HLA-A*99:99", caphla_path=home)

    c1 = CapHLA_EL("HLA-A*02:01", caphla_path=home)
    c2 = CapHLA_EL("HLA-DRB1*15:01", caphla_path=home)
    mixed = CapHLA("HLA-A*02:01, HLA-DRB1*15:01", caphla_path=home)
    assert c1.uses_flanking_sequences is False
    assert c1.default_peptide_lengths == DEFAULT_CLASS_I_PEPTIDE_LENGTHS
    assert c2.default_peptide_lengths == (15,)
    assert mixed.default_peptide_lengths == (*DEFAULT_CLASS_I_PEPTIDE_LENGTHS, 15)
    # Cross-instance HLA_library cache shares the parsed table.
    assert c1._hla_library is c2._hla_library

    c1._predict_raw = lambda peps, keys: {"el": [0.75] * len(peps)}  # type: ignore[method-assign]
    scanned = c1.predict_proteins({"prot": "SIINFEKLA", "tiny": "AA"}, peptide_lengths=[8])
    assert scanned["tiny"] == []
    assert len(scanned["prot"]) == 2
    pred = scanned["prot"][0].preds[0]
    assert pred.source_sequence_name == "prot"
    assert pred.offset == 0
    assert pred.model_name == "caphla_el"
    assert pred.software_version == pred.predictor_version


def test_caphla_predict_raw_deduplicates_duplicate_pairs(tmp_path):
    torch = pytest.importorskip("torch")
    home = _caphla_fixture(tmp_path)
    predictor = CapHLA_EL("HLA-A*02:01", caphla_path=home)
    forward_sizes = []

    class _FakeModel:
        def __call__(self, pep_tensor, mhc_tensor):
            forward_sizes.append(pep_tensor.shape[0])
            return torch.tensor([[0.0, 2.0]] * pep_tensor.shape[0])

    predictor._torch = torch
    predictor._models = {"el": [_FakeModel()]}
    outputs = predictor._predict_raw(
        ["SIINFEKL", "SIINFEKL", "GILGFVFTL", "SIINFEKL"],
        ["HLA-A*02:01"] * 4,
    )
    assert forward_sizes == [2]
    assert len(outputs["el"]) == 4
    assert outputs["el"][0] == outputs["el"][1] == outputs["el"][3]


# ---------------------------------------------------------------------------
# CheckpointPredictor & PREpiBind exports (#909)
# ---------------------------------------------------------------------------


def test_checkpoint_predictor_comma_alleles_protein_scan_and_prepibind_exports(monkeypatch):
    calls = []

    def fake_run(
        status,
        pairs,
        checkpoint="",
        *,
        python=None,
        data_dir=None,
        timeout=600,
        device="cpu",
        batch_size=None,
        precision="fp32",
    ):
        calls.append((status.name, list(pairs), checkpoint, python, data_dir))
        return [(0.8, 1.5 if status.name == "mhcprime" else None) for _ in pairs]

    monkeypatch.setattr("mhctools.checkpoint_models.run_checkpoint", fake_run)
    pred = MHCPrime("HLA-A*02:01, HLA-B*07:02")
    assert pred.alleles == ["HLA-A*02:01", "HLA-B*07:02"]
    assert pred.uses_flanking_sequences is False
    scanned = pred.predict_proteins({"p1": "SIINFEKLA", "empty": "AA"}, peptide_lengths=[8])
    assert scanned["empty"] == []
    assert len(scanned["p1"]) == 2
    assert scanned["p1"][1].preds[0].offset == 1

    # Public exports forward data_dir and python kwargs.
    for fn, expected_mode in (
        (prepibind_ms, "ms"),
        (prepibind_ic50_500, "ic50_500"),
        (prepibind_ic50_1000, "ic50_1000"),
    ):
        assert getattr(mhctools, fn.__name__) is fn
        inst = fn("HLA-DRB1*01:01", data_dir="/tmp/d", python="/usr/bin/python3")
        assert isinstance(inst, PREpiBind)
        assert inst.mode == expected_mode
        assert inst.data_dir == "/tmp/d"
        assert inst.python == "/usr/bin/python3"


# ---------------------------------------------------------------------------
# BaseCommandlinePredictor provenance & NetMHC family defaults (#908, #909)
# ---------------------------------------------------------------------------


def test_commandline_predictor_strips_local_path_and_stamps_provenance(monkeypatch):
    pred = BaseCommandlinePredictor.__new__(BaseCommandlinePredictor)
    pred.program_name = "/Users/example/artifacts/dtu/netmhcpan/4.2c/bin/netMHCpan"
    pred.predictor_version = "4.2c"
    pred.alleles = ["HLA-A*02:01"]
    pred._allele_cli_names = {"HLA-A*02:01": "HLA-A02:01"}
    pred.process_limit = 1
    pred.max_peptides_per_file = 100
    pred.max_alleles_per_command = 1
    pred.group_peptides_by_length = False
    pred.tempdir_flag = None
    pred.input_file_flag = "-f"
    pred.length_flag = "-l"
    pred.allele_flag = "-a"
    pred.peptide_mode_flags = []
    pred.extra_flags = []
    pred.min_peptide_length = 8
    pred.max_peptide_length = 15
    pred.allow_X_in_peptides = False
    pred.allow_lowercase_in_peptides = False
    pred._supported_allele_names = {"HLA-A02:01"}

    assert pred._canonical_predictor_name() == "netMHCpan"

    def fake_run(commands, **kwargs):
        for output in commands:
            output.write("OK\n")
            output.flush()

    monkeypatch.setattr(
        "mhctools.base_commandline_predictor.run_multiple_commands_redirect_stdout",
        fake_run,
    )

    # Legacy parse_output_fn path
    pred.parse_to_preds_fn = None
    pred.parse_output_fn = lambda stdout, sequence_key_mapping, prediction_method_name: (
        BindingPredictionCollection([
            BindingPrediction(
                peptide="SIINFEKL",
                allele="HLA-A*02:01",
                affinity=15.0,
                percentile_rank=0.5,
                prediction_method_name=prediction_method_name,
            )
        ])
    )
    legacy_res = pred.predict(["SIINFEKL"])[0].preds[0]
    assert legacy_res.predictor_name == "netMHCpan"
    assert "/Users/" not in legacy_res.predictor_name
    assert legacy_res.predictor_version == "4.2c"
    assert legacy_res.software_version == "4.2c"
    assert legacy_res.model_name == "netMHCpan"

    # Native parse_to_preds_fn path (simulating 2.8/3.0 output without banner version)
    pred.parse_to_preds_fn = lambda stdout, sequence_key_mapping, predictor_name: [
        Prediction(
            kind=Kind.pMHC_affinity,
            score=0.9,
            value=15.0,
            peptide="SIINFEKL",
            allele="HLA-A*02:01",
            predictor_name=predictor_name,
        )
    ]
    native_res = pred.predict(["SIINFEKL"])[0].preds[0]
    assert native_res.predictor_name == "netMHCpan"
    assert native_res.predictor_version == "4.2c"
    assert native_res.software_version == "4.2c"
    assert native_res.model_name == "netMHCpan"


def test_netmhc_family_defaults_and_factory_signatures(monkeypatch):
    for cls in (NetMHC4, NetMHCcons, IedbNetMHCcons):
        assert inspect.signature(cls).parameters["process_limit"].default == -1
    stab_params = inspect.signature(NetMHCstabpan).parameters
    assert tuple(stab_params["default_peptide_lengths"].default) == DEFAULT_CLASS_I_PEPTIDE_LENGTHS
    assert "extra_flags" in stab_params
    assert "mode" in inspect.signature(NetMHCpan).parameters
    assert "mode" in inspect.signature(NetMHCIIpan).parameters
    assert NetMHCpan28.predictor_version == "2.8"
    assert NetMHCpan3.predictor_version == "3.0"

    # NetMHC() and NetMHCIIpan() wrap help-probe timeouts into RuntimeError.
    def fake_timeout(*args, **kwargs):
        raise subprocess.TimeoutExpired(cmd=args[0], timeout=kwargs.get("timeout", 10))

    monkeypatch.setattr("mhctools.netmhc.subprocess.run", fake_timeout)
    with pytest.raises(RuntimeError, match="timed out"):
        NetMHC(alleles=["HLA-A*02:01"], program_name="netMHC", timeout=0.5)

    monkeypatch.setattr("mhctools.netmhcii_pan.subprocess.run", fake_timeout)
    with pytest.raises(RuntimeError, match="timed out"):
        NetMHCIIpan(alleles=["HLA-DRB1*01:01"], program_name="netMHCIIpan", timeout=0.5)


# ---------------------------------------------------------------------------
# Provenance & kind_support consistency (#908)
# ---------------------------------------------------------------------------


def test_panel_step_kind_support_on_uninstantiated_classes():
    assert _step_kind_support(NetMHCIIpan43)[Kind.pMHC_presentation]["mhc_class"] == "II"
    cap_support = _step_kind_support(CapHLA)
    assert cap_support[Kind.pMHC_presentation]["mhc_class"] == "both"
    assert cap_support[Kind.pMHC_affinity]["mhc_class"] == "both"
    for cls in (PRIME, DeepImmuno, BigMHC_IM):
        assert _step_kind_support(cls)[Kind.immunogenicity] == {
            "mhc_dependence": "single_allele",
            "mhc_class": "I",
        }
    assert _step_kind_support(TLimmuno2)[Kind.immunogenicity] == {
        "mhc_dependence": "single_allele",
        "mhc_class": "II",
    }
    assert _step_kind_support(PREpiBind)[Kind.pMHC_affinity] == {
        "mhc_dependence": "single_allele",
        "mhc_class": "II",
    }
    assert _step_kind_support(PlifePred2)[Kind.peptide_half_life] == {
        "mhc_dependence": "none",
        "mhc_class": "none",
    }


def test_kind_support_mhc_class_alignment():
    iedb = IEDBForeignness(reference_peptides=["SIINFEKL"])
    self_dis = SelfDissimilarity(reference_proteome=["SIINFEKLA"])
    assert iedb.kind_support()[Kind.foreignness]["mhc_class"] == "none"
    assert self_dis.kind_support()[Kind.foreignness]["mhc_class"] == "none"

    assert HumanTAPSMM().kind_support()[Kind.tap_transport]["mhc_class"] == "I"
    assert Pepsickle().kind_support()[Kind.proteasome_cleavage]["mhc_class"] == "I"
    assert Class1ProcessingPredictor().kind_support()[Kind.antigen_processing]["mhc_class"] == "I"


def test_model_identity_populated_across_lightweight_and_banner_predictors():
    calis_pred = Calis().predict(["SIINFEKL"])[0].preds[0]
    assert calis_pred.predictor_version == "calis-2013"
    assert calis_pred.model_name == "calis"

    tap_pred = HumanTAPSMM().predict(["SIINFEKL"])[0].preds[0]
    assert tap_pred.predictor_version == "burgevin-2008-fig3"
    assert tap_pred.model_name == "tap_smm_human"
    assert tap_pred.weights_version == "burgevin-2008-fig3"

    cavaco_pred = CavacoHalfLife().predict(["SIINFEKL"])[0].preds[0]
    assert cavaco_pred.model_name == "cavaco_equation_1"
    assert cavaco_pred.weights_version == "2021-equation-1"
    assert len(cavaco_pred.weights_sha256) == 64

    prime_text = (
        "# PRIME v2.0\n"
        "Peptide\t%Rank_bestAllele\tScore_bestAllele\t%RankBinding_bestAllele\t"
        "BestAllele\t%Rank_A0201\tScore_A0201\t%RankBinding_A0201\n"
        "GILGFVFTL\t0.1\t0.85\t0.2\tA0201\t0.1\t0.85\t0.2\n"
    )
    prime_pred = parse_prime_results(StringIO(prime_text), ["HLA-A*02:01"])["GILGFVFTL"][0]
    assert prime_pred.predictor_version == "2.0"
    assert prime_pred.software_version == "2.0"
    assert prime_pred.model_name == "prime"

    mm2_text = (
        "# MixMHC2pred (v2.0.2)\n"
        "Peptide\t%Rank_DRB1_01_01\tScore_DRB1_01_01\n"
        "PKYVKQNTLKLAT\t1.2\t0.65\n"
    )
    mm2_pred = parse_mixmhc2pred_results(
        StringIO(mm2_text), ["HLA-DRB1*01:01"], ["DRB1_01_01"]
    )["PKYVKQNTLKLAT"][0]
    assert mm2_pred.predictor_version == "2.0.2"
    assert mm2_pred.software_version == "2.0.2"
    assert mm2_pred.model_name == "mixmhc2pred"


# ---------------------------------------------------------------------------
# MHCflurry / Class1Presentation / Random predict_pairs & MHCflurry_Processing (#908, #909)
# ---------------------------------------------------------------------------


def _fake_mhcflurry_backend():
    alleles = ["HLA-A*02:01", "HLA-B*07:02"]

    def affinity(peptides, alleles, include_percentile_ranks=True):
        return pd.DataFrame(dict(
            peptide=peptides,
            allele=alleles,
            prediction=[25.0 if a == "HLA-A*02:01" else 250.0 for a in alleles],
            prediction_percentile=[0.5 if a == "HLA-A*02:01" else 4.0 for a in alleles],
        ))

    def presentation(peptides, alleles, **kwargs):
        rows = []
        if isinstance(alleles, dict):
            for sample_name, sample_alleles in alleles.items():
                for idx, pep in enumerate(peptides):
                    rows.append(dict(
                        peptide=pep,
                        peptide_num=idx,
                        sample_name=sample_name,
                        best_allele=sample_alleles[0],
                        presentation_score=0.8 if sample_alleles[0] == "HLA-A*02:01" else 0.3,
                        presentation_percentile=1.0,
                        processing_score=0.6,
                    ))
        else:
            for idx, pep in enumerate(peptides):
                rows.append(dict(
                    peptide=pep,
                    peptide_num=idx,
                    best_allele=alleles[0],
                    presentation_score=0.8,
                    presentation_percentile=1.0,
                    processing_score=0.6,
                ))
        return pd.DataFrame(rows)

    proc = types.SimpleNamespace(
        predict=lambda peptides, **kwargs: [0.6] * len(peptides),
        sequence_lengths={"n_flank": 15, "c_flank": 15},
    )
    aff = types.SimpleNamespace(supported_alleles=alleles, predict_to_dataframe=affinity)
    return types.SimpleNamespace(
        supported_alleles=alleles,
        affinity_predictor=aff,
        predict=presentation,
        processing_predictor_with_flanks=proc,
        processing_predictor_without_flanks=proc,
    )


def test_mhcflurry_class1_presentation_and_random_predict_pairs():
    backend = _fake_mhcflurry_backend()
    mf = MHCflurry(
        alleles=["HLA-A*02:01"],
        predictor=backend,
        predictor_version="test-v1",
    )
    pair_res = mf.predict_pairs(
        [("SIINFEKL", "HLA-A*02:01"), ("GILGFVFTL", "HLA-B*07:02")],
        n_flanks=["AAA", "CCC"],
        c_flanks=["DDD", "EEE"],
    )
    assert len(pair_res) == 2
    assert pair_res[0].affinity.allele == "HLA-A*02:01"
    assert pair_res[1].affinity.allele == "HLA-B*07:02"
    assert pair_res[1].affinity.n_flank == "CCC"
    pair_df = mf.predict_pairs_dataframe(
        [("SIINFEKL", "HLA-A*02:01")], sample_name="s1"
    )
    assert set(pair_df["sample_name"]) == {"s1"}

    mfa = MHCflurry_Affinity(
        alleles=["HLA-A*02:01"],
        predictor=backend.affinity_predictor,
        predictor_version="test-v1",
    )
    aff_pairs = mfa.predict_pairs(
        ["SIINFEKL", "GILGFVFTL"], ["HLA-A*02:01", "HLA-B*07:02"]
    )
    assert [r.affinity.allele for r in aff_pairs] == ["HLA-A*02:01", "HLA-B*07:02"]
    assert [r.affinity.value for r in aff_pairs] == [25.0, 250.0]

    # MHCflurry_Processing emits consistent model_name and honors default_peptide_lengths.
    proc_from_pres = MHCflurry_Processing(predictor=backend, predictor_version="test-v1")
    proc_from_raw = MHCflurry_Processing(
        predictor=backend.processing_predictor_with_flanks, predictor_version="test-v1"
    )
    assert proc_from_pres.model_identity.model_name == "mhcflurry_processing"
    assert proc_from_raw.model_identity.model_name == "mhcflurry_processing"
    proc_from_pres.default_peptide_lengths = (10,)
    scanned = proc_from_pres.predict_proteins({"p1": "SIINFEKLAQ"})
    assert [r.peptide for r in scanned["p1"]] == ["SIINFEKLAQ"]

    # Class1Presentation predict_proteins accepts None in alt_tpm dict and supports predict_pairs.
    class _StubNet:
        def __init__(self, alleles):
            self.alleles = list(alleles)

        def predict(self, peptides):
            return [
                PeptideResult(preds=tuple(
                    Prediction(
                        kind=kind,
                        score=0.9,
                        percentile_rank=0.5,
                        peptide=p,
                        allele=a,
                        predictor_name="netMHCpan-4.2",
                    )
                    for a in self.alleles
                    for kind in (Kind.pMHC_affinity, Kind.pMHC_presentation)
                ))
                for p in peptides
            ]

    c1p = Class1Presentation(
        alleles=["HLA-A*02:01", "HLA-B*07:02"],
        predictor=backend,
        predictor_version="test-v1",
        netmhcpan_predictor=_StubNet(["HLA-A*02:01", "HLA-B*07:02"]),
    )
    c1p_scan = c1p.predict_proteins(
        {"p1": "SIINFEKL", "p2": "GILGFVFTL", "short": "AA"},
        peptide_lengths=[8],
        alt_tpm={"p1": 10.0, "p2": None, "short": None},
    )
    assert c1p_scan["short"] == []
    assert len(c1p_scan["p1"]) == 1
    assert len(c1p_scan["p2"]) == 2
    assert c1p_scan["p1"][0].filter(predictor_name="class1_presentation")[0].model_name == "class1_presentation"

    c1p_pairs = c1p.predict_pairs(
        [("SIINFEKL", "HLA-A*02:01"), ("GILGFVFTL", "HLA-B*07:02")],
        alt_tpm=[5.0, None],
    )
    assert len(c1p_pairs) == 2
    assert c1p_pairs[0].filter(predictor_name="class1_presentation")[0].allele == "HLA-A*02:01"
    assert c1p_pairs[1].filter(predictor_name="class1_presentation")[0].allele == "HLA-B*07:02"

    rand = RandomBindingPredictor(alleles=["HLA-A*02:01"])
    rand_pairs = rand.predict_pairs([("SIINFEKL", "HLA-B*07:02"), ("GILGFVFTL", "HLA-A*02:01")])
    assert [r.affinity.allele for r in rand_pairs] == ["HLA-B*07:02", "HLA-A*02:01"]
    assert len(rand.predict_pairs_dataframe([("SIINFEKL", "HLA-B*07:02")])) == 1


# ---------------------------------------------------------------------------
# MultiSample single-allele pooling, flanks, and np.int64 lengths (#905, #909)
# ---------------------------------------------------------------------------


def test_multisample_batches_single_allele_once_and_forwards_flanks():
    init_calls = []
    predict_calls = []

    class _TrackingSingleAllele(BasePredictor):
        uses_flanking_sequences = True

        def __init__(self, alleles=None, default_peptide_lengths=(8, 9)):
            super().__init__(
                alleles=alleles, default_peptide_lengths=default_peptide_lengths
            )
            init_calls.append(list(self.alleles))

        def predict(self, peptides, n_flanks=None, c_flanks=None):
            predict_calls.append((list(self.alleles), list(peptides), n_flanks, c_flanks))
            return [
                PeptideResult(preds=tuple(
                    Prediction(
                        kind=Kind.pMHC_affinity,
                        score=0.8,
                        value=50.0,
                        peptide=pep,
                        allele=allele,
                        n_flank=(n_flanks[i] if n_flanks else ""),
                        c_flank=(c_flanks[i] if c_flanks else ""),
                        predictor_name="track",
                    )
                    for allele in self.alleles
                ))
                for i, pep in enumerate(peptides)
            ]

    ms = MultiSample(
        samples={
            "s1": ["HLA-A*02:01", "HLA-B*07:02"],
            "s2": ["HLA-B*07:02", "HLA-A*01:01"],
        },
        predictor_class=_TrackingSingleAllele,
    )
    out = ms.predict(["SIINFEKL"], n_flanks=["AAA"], c_flanks=["CCC"])
    # Instantiated and scored ONCE over the deduplicated union of 3 alleles!
    assert init_calls == [["HLA-A*02:01", "HLA-B*07:02", "HLA-A*01:01"]]
    assert len(predict_calls) == 1
    assert [p.allele for p in out["s1"][0].preds] == ["HLA-A*02:01", "HLA-B*07:02"]
    assert [p.allele for p in out["s2"][0].preds] == ["HLA-B*07:02", "HLA-A*01:01"]
    assert out["s1"][0].preds[0].n_flank == "AAA"

    prot_out = ms.predict_proteins({"p1": "SIINFEKLA"}, peptide_lengths=[np.int64(8)])
    assert len(prot_out["s1"]["p1"]) == 2
    assert len(prot_out["s2"]["p1"]) == 2


# ---------------------------------------------------------------------------
# Timeouts, DEEPIMMUNO_PYTHON, specs_for_predictor, cli.__all__ (#909)
# ---------------------------------------------------------------------------


def test_timeout_validation_and_smm_timeout_wrapping(monkeypatch):
    for bad in (0, -1, float("nan"), float("inf"), True):
        with pytest.raises(ValueError):
            validate_timeout(bad)
        with pytest.raises(ValueError):
            PRIME(alleles=["HLA-A*02:01"], timeout=bad)
        with pytest.raises(ValueError):
            MixMHC2pred(alleles=["HLA-DRB1*01:01"], timeout=bad)
        with pytest.raises(ValueError):
            SMM(alleles=["HLA-A*02:01"], program_name="true", timeout=bad)
        with pytest.raises(ValueError):
            NetChop(program_name="true", execution="native", timeout=bad)

    smm = SMM(alleles=["HLA-A*02:01"], program_name="true", timeout=1)

    def raise_timeout(*args, **kwargs):
        raise subprocess.TimeoutExpired(cmd=args[0], timeout=1)

    monkeypatch.setattr("mhctools.smm.subprocess.run", raise_timeout)
    with pytest.raises(RuntimeError, match="timed out"):
        smm.predict(["SIINFEKL"])


def test_deepimmuno_python_env_and_native_default(tmp_path, monkeypatch):
    home = populate_snapshot(tmp_path, "deepimmuno")
    fake_py = tmp_path / "tf-python"
    fake_py.write_text("#!/bin/sh\nexit 0\n")
    fake_py.chmod(0o755)
    monkeypatch.setenv("DEEPIMMUNO_PYTHON", str(fake_py))
    native = DeepImmuno(alleles=["HLA-A*02:01"], deepimmuno_home=str(home))
    assert native.deepimmuno_python is None
    env_backed = DeepImmuno(
        alleles=["HLA-A*02:01"], deepimmuno_home=str(home), deepimmuno_python=""
    )
    assert env_backed.deepimmuno_python == str(fake_py)


def test_specs_for_predictor_consistency_and_cli_all():
    from_str = specs_for_predictor("netmhcpan42-el")
    from_cls = specs_for_predictor(mhctools.NetMHCpan42_EL)
    assert from_str[0].output_column == from_cls[0].output_column == "netmhcpan42_el_presentation"

    custom = specs_for_predictor("netmhcpan42-el", prefix="pan", add_best_allele=False)
    assert custom[0].output_column == "pan_presentation"
    assert custom[0].add_best_allele is False

    assert "_cls_accepts" not in mhctools_cli.__all__
