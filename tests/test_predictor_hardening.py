"""Regression tests for high-severity predictor bugs (#893, #894, #896, #897, #905)."""

import logging
import subprocess
import sys
from types import SimpleNamespace

import pytest
import torch
from tests.snapshot_fixtures import populate_snapshot

from mhctools import (
    BigMHC,
    CapHLA,
    Class1ProcessingPredictor,
    DeepImmuno,
    DeepTAP,
    ERAMER,
    MHCflurry_Processing,
    MHCPrime,
    NetCleave,
    Pepsickle,
    ProcessingPredictor,
    SMM,
    TAPSMM,
    UnsupportedAllele,
    UnsupportedResidueError,
)
from mhctools.allele_formats import deepimmuno_allele_name
from mhctools.allele_normalization import parse_allele
from mhctools.deepimmuno import _rescue_unknown_hla
from mhctools.eramer import _PWM_CACHE, load_pwm
from mhctools.process_helpers import run_multiple_commands_redirect_stdout


class _StubProcessing(ProcessingPredictor):
    def cleavage_probs(self, sequence):
        return [0.5] * len(sequence)


def test_processing_predictor_predict_dataframe_signature_and_empty_peptide():
    stub = _StubProcessing()
    df = stub.predict_dataframe(["SIINFEKL"], "PAT1")
    assert df["peptide"].tolist() == ["SIINFEKL"]
    assert df["sample_name"].tolist() == ["PAT1"]
    assert df["n_flank"].tolist() == [""]

    with pytest.raises(TypeError, match="sample_name must be str"):
        stub.predict_dataframe(["SIINFEKL"], ["AAA"])  # type: ignore[arg-type]
    with pytest.raises(TypeError):
        stub.predict_dataframe(["SIINFEKL"], "PAT1", ["AAA"])  # type: ignore[misc]

    with pytest.raises(ValueError, match="Empty peptide"):
        stub.predict([""])
    with pytest.raises(ValueError, match="Empty peptide"):
        stub.predict([""], n_flanks=["AAA"], c_flanks=["GGG"])


def test_netcleave_trailing_slash_signature_and_short_flank_length(tmp_path, monkeypatch):
    home = populate_snapshot(tmp_path / "netcleave", "netcleave")
    model_dir = home / "data" / "models" / "I_mass-spectrometry_HLA"

    predictor = NetCleave(
        mhc_class="I",
        netcleave_path=str(home),
        model_path=str(model_dir) + "/",
    )
    monkeypatch.setattr(predictor, "_run_netcleave", lambda reqs: [0.8] * len(reqs))

    df = predictor.predict_dataframe(["SIINFEKL"], "PAT2", c_flanks=["GGG"])
    assert df["sample_name"].tolist() == ["PAT2"]
    assert df["peptide"].tolist() == ["SIINFEKL"]
    with pytest.raises(TypeError, match="sample_name must be str"):
        predictor.predict_dataframe(["SIINFEKL"], ["AAA"])  # type: ignore[arg-type]

    # flank_length=1 records 1-aa c_flank even though NetCleave uses 3 downstream residues.
    by_prot = predictor.predict_proteins(
        {"p": "AAASIINFEKLGGG"}, peptide_lengths=[8], flank_length=1
    )
    hit = next(r for r in by_prot["p"] if r.peptide == "SIINFEKL")
    assert hit.preds[0].n_flank == "A"
    assert hit.preds[0].c_flank == "G"

    with pytest.raises(ValueError, match="non-negative integer"):
        predictor.predict_proteins({"p": "AAASIINFEKLGGG"}, peptide_lengths=[8], flank_length=-1)


def test_negative_flank_length_rejected_across_protein_scanners(tmp_path):
    tap_smm = TAPSMM()
    with pytest.raises(ValueError, match="non-negative integer"):
        tap_smm.predict_proteins({"p": "AAASIINFEKLGGG"}, peptide_lengths=[8], flank_length=-2)

    with pytest.raises(ValueError, match="non-negative integer"):
        Class1ProcessingPredictor(flank_length=-1)
    c1p = Class1ProcessingPredictor()
    with pytest.raises(ValueError, match="non-negative integer"):
        c1p.predict_proteins({"p": "AAASIINFEKLGGG"}, peptide_lengths=[8], flank_length=-1)

    mf_proc = MHCflurry_Processing(predictor=object())
    with pytest.raises(ValueError, match="non-negative integer"):
        mf_proc.predict_proteins({"p": "AAASIINFEKLGGG"}, peptide_lengths=[8], flank_length=-1)

    dt_home = populate_snapshot(tmp_path / "deeptap", "deeptap")
    dt = DeepTAP(deeptap_home=str(dt_home))
    with pytest.raises(ValueError, match="non-negative integer"):
        dt.predict_proteins({"p": "AAASIINFEKLGGG"}, peptide_lengths=[8], flank_length=-1)

    er_home = populate_snapshot(tmp_path / "eramer", "eramer")
    er = ERAMER(eramer_home=str(er_home))
    with pytest.raises(ValueError, match="non-negative integer"):
        er.predict_proteins({"p": "AAASIINFEKLGGG"}, peptide_lengths=[8], flank_length=-1)


def test_pepsickle_skips_short_c_flank_and_normalizes_lowercase(monkeypatch):
    batch_calls = []

    def fake_batch(sequences):
        batch_calls.append(list(sequences))
        return {s: [0.5] * len(s) for s in sequences}, {"predictor_version": "v1"}

    predictor = Pepsickle()
    monkeypatch.setattr(predictor, "cleavage_batch", fake_batch)
    monkeypatch.setattr(predictor, "_batch_metadata", lambda: {"predictor_version": "v1"})

    # All <3-aa c_flanks: skips cleavage_batch completely while preserving metadata.
    res_unflanked = predictor.predict(["siinfekl"], n_flanks=["aaa"], c_flanks=["gg"])
    assert batch_calls == []
    assert res_unflanked[0].preds[0].peptide == "SIINFEKL"
    assert res_unflanked[0].preds[0].score is None
    assert res_unflanked[0].preds[0].predictor_version == "v1"

    # Mixed batch: only the >=3-aa c_flank peptide hits cleavage_batch.
    res_mixed = predictor.predict(
        ["siinfekl", "gilgfvftl"],
        n_flanks=["aaa", "bbb"],
        c_flanks=["gg", "ggg"],
    )
    assert batch_calls == [["BBBGILGFVFTLGGG"]]
    assert res_mixed[0].preds[0].score is None
    assert res_mixed[1].preds[0].score == pytest.approx(0.5)

    # Invalid residue raises structured UnsupportedResidueError (not AssertionError).
    with pytest.raises(UnsupportedResidueError) as exc:
        predictor.predict(["SIINFEKLO"], c_flanks=["GGG"])
    assert exc.value.residues == ("O",)
    assert exc.value.input_indices == (0,)

    # internal_survival still scores <3-aa c_flank peptides.
    batch_calls.clear()
    surv = Pepsickle(scoring="internal_survival")
    monkeypatch.setattr(surv, "cleavage_batch", fake_batch)
    res_surv = surv.predict(["SIINFEKL"])
    assert batch_calls == [["SIINFEKL"]]
    assert res_surv[0].preds[0].score == pytest.approx(0.5)


def test_bigmhc_device_allele_dedup_empty_guard_and_predict_pairs_normalization(
        tmp_path, monkeypatch):
    home = populate_snapshot(tmp_path / "bigmhc", "bigmhc")

    with pytest.raises(ValueError, match="Invalid PyTorch device"):
        BigMHC(alleles=["HLA-A*02:01"], bigmhc_path=str(home), device="not-a-device:99")

    # Duplicate alleles are deduplicated preserving canonical order.
    dedup = BigMHC(alleles=["HLA-A*02:01", "A0201", "B0702"], bigmhc_path=str(home))
    assert dedup.alleles == ["HLA-A*02:01", "HLA-B*07:02"]

    # Empty alleles fail loudly on predict().
    empty = BigMHC(alleles=[], bigmhc_path=str(home))
    with pytest.raises(ValueError, match="at least one allele"):
        empty.predict(["SIINFEKL"])

    # predict_pairs normalizes alleles before scoring and in emitted Predictions.
    seen = []

    def fake_raw(peptides, alleles):
        seen.append((list(peptides), list(alleles)))
        return [0.75] * len(peptides)

    monkeypatch.setattr(dedup, "_predict_raw", fake_raw)
    results = dedup.predict_pairs([("siinfekl", "A0201")])
    assert seen == [(["SIINFEKL"], ["HLA-A*02:01"])]
    assert results[0].preds[0].allele == "HLA-A*02:01"

    # _ensure_loaded moves models to self.device instead of hardcoding devices=[].
    moved_devices = []

    class _FakeModel:
        def eval(self):
            return self

        def to(self, dev):
            moved_devices.append(dev)
            return self

    fake_bigmhc_mod = SimpleNamespace(
        BigMHC=SimpleNamespace(load=lambda path: _FakeModel())
    )
    fake_mhcenc_mod = SimpleNamespace(MHCEncoder=SimpleNamespace(read=lambda path: {}))
    monkeypatch.setattr(
        "mhctools.bigmhc._import_bigmhc_modules",
        lambda path: (fake_bigmhc_mod, fake_mhcenc_mod, SimpleNamespace()),
    )
    p_cpu = BigMHC(alleles=["HLA-A*02:01"], bigmhc_path=str(home), device="cpu")
    p_cpu._ensure_loaded()
    assert len(moved_devices) == 7
    assert all(d == torch.device("cpu") for d in moved_devices)


def test_caphla_and_checkpoint_predictor_deduplicate_alleles(tmp_path):
    caphla_home = populate_snapshot(tmp_path / "caphla", "caphla")
    (caphla_home / "HLA_library.csv").write_text(
        "Allele Name,MHC pseudo-seq\nHLA-A*02:01,AAAA\nHLA-B*07:02,BBBB\n"
    )
    cap = CapHLA(alleles=["HLA-A*02:01", "A0201", "B0702"], caphla_path=str(caphla_home))
    assert cap.alleles == ["HLA-A*02:01", "HLA-B*07:02"]

    prime = MHCPrime(alleles=["HLA-A*02:01", "A0201", "HLA-B*07:02"])
    assert prime.alleles == ["HLA-A*02:01", "HLA-B*07:02"]


def test_deepimmuno_3field_truncation_non_abc_rejection_and_structured_residue_error(tmp_path):
    # 3-field allele maps cleanly to 2-field key (not "HLA-A*020101").
    assert deepimmuno_allele_name(parse_allele("HLA-A*02:01:01")) == "HLA-A*0201"

    home = populate_snapshot(tmp_path / "deepimmuno", "deepimmuno")
    p = DeepImmuno(alleles=["HLA-A*02:01:01", "HLA-A*02:01"], deepimmuno_home=str(home))
    assert p.alleles == ["HLA-A*02:01:01", "HLA-A*02:01"]

    for unsupported in (
        "HLA-E*01:01",
        "HLA-G*01:01",
        "H2-Kb",
        "Mamu-A1*001:01",
        "HLA-DRB1*01:01",
        "HLA-A*02:01N",
    ):
        with pytest.raises(UnsupportedAllele):
            DeepImmuno(alleles=[unsupported], deepimmuno_home=str(home))

    with pytest.raises(UnsupportedAllele):
        _rescue_unknown_hla("HLA-E*0101", {"A": {"02": ["01"]}, "B": {}, "C": {}})

    with pytest.raises(UnsupportedResidueError) as exc:
        p.predict(["SIINFEKLB"])
    assert exc.value.peptides == ("SIINFEKLB",)
    assert exc.value.residues == ("B",)
    assert exc.value.input_indices == (0,)
    assert exc.value.field == "peptide"
    assert exc.value.predictor_name == "DeepImmuno"


def test_smm_formats_mouse_alleles_for_iedb(monkeypatch):
    seen_commands = []

    def fake_run(command, **kwargs):
        seen_commands.append(list(command))
        tsv = (
            "allele\tseq_num\tstart\tend\tlength\tpeptide\tic50\trank\n"
            "H-2-Kb\t1\t1\t8\t8\tSIINFEKL\t12.5\t0.2\n"
        )
        return SimpleNamespace(returncode=0, stdout=tsv, stderr="")

    monkeypatch.setattr(subprocess, "run", fake_run)
    smm = SMM(alleles=["H2-Kb"], program_name=sys.executable)
    results = smm.predict(["SIINFEKL"])
    assert seen_commands[0][2] == "H-2-Kb"
    assert results[0].preds[0].allele == "H2-K*b"
    assert results[0].preds[0].value == pytest.approx(12.5)


def test_process_helpers_debug_logging_does_not_corrupt_child_stdout(tmp_path):
    out_file = tmp_path / "child_stdout.txt"
    logger = logging.getLogger("mhctools.process_helpers")
    prev_level = logger.level
    logger.setLevel(logging.DEBUG)
    try:
        with out_file.open("w") as handle:
            run_multiple_commands_redirect_stdout(
                {handle: [sys.executable, "-c", "print('CLEAN_STDOUT')"]},
                print_commands=True,
                polling_freq=0.01,
            )
    finally:
        logger.setLevel(prev_level)
    assert out_file.read_text().strip() == "CLEAN_STDOUT"


def test_eramer_load_pwm_streaming_closes_workbook_and_caches(tmp_path):
    openpyxl = pytest.importorskip("openpyxl")

    # Missing sheet closes workbook handle cleanly via try/finally.
    bad_xlsx = tmp_path / "bad.xlsx"
    wb = openpyxl.Workbook()
    wb.save(bad_xlsx)
    with pytest.raises(ValueError, match="missing sheet"):
        load_pwm(bad_xlsx)

    # Valid workbook loads via iter_rows and populates stat-keyed cache.
    good_xlsx = tmp_path / "pwm.xlsx"
    wb = openpyxl.Workbook()
    default_sheet = wb.active
    assert default_sheet is not None
    wb.remove(default_sheet)
    aas = "ACDEFGHIKLMNPQRSTVWY"
    for length in range(9, 17):
        ws = wb.create_sheet(title=f"Length {length}")
        ws.append(["pos"] + [str(i) for i in range(1, length + 1)])
        for idx, aa in enumerate(aas):
            ws.append(["", aa] + [float(idx + pos) * 0.01 for pos in range(length)])
    wb.save(good_xlsx)

    _PWM_CACHE.clear()
    first = load_pwm(good_xlsx)
    assert len(_PWM_CACHE) == 1
    second = load_pwm(good_xlsx)
    assert first == second
    assert first[9]["A"][0] == pytest.approx(0.0)
    assert first[16]["Y"][15] == pytest.approx((19 + 15) * 0.01)
