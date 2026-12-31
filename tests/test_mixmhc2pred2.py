# Copyright (c) 2016. Mount Sinai School of Medicine
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

"""Tests for the MixMHC2pred class-II presentation wrapper.

Parser and allele-mapping tests are binary-free. The end-to-end tests run only
when a MixMHC2pred executable is available (``MIXMHC2PRED_EXECUTABLE`` env var
or ``MixMHC2pred`` / ``MixMHC2pred_unix`` on ``PATH``).
"""

import os
from io import StringIO
from pathlib import Path
import shutil
from tempfile import NamedTemporaryFile

import pytest

from mhctools import MixMHC2pred, UnsupportedResidueError, format_mixmhc2pred_context
from mhctools.mixmhc2pred import parse_mixmhc2pred_results, to_mixmhc2pred_allele
from mhctools.pred import Kind


# Captured MixMHC2pred (v2.0.2, --extra_out) output for two alleles. Note the
# columns are NOT grouped per allele: every allele's %Rank/CoreP1/SubSpec come
# first, then every allele's Score/%RankPWM/ScorePWM — which is why the parser
# must look columns up by name, not by position.
_MM2_OUTPUT = (
    "####################\n"
    "# Output from MixMHC2pred (v2.0.2)\n"
    "# Alleles: DRB1_15_01, DQA1_01_02__DQB1_06_02\n"
    "####################\n"
    "Peptide\tContext\tBestAllele\t%Rank_best\tCore_best\tCoreP1_best\t"
    "SubSpec_best\t%Rank_DRB1_15_01\tCoreP1_DRB1_15_01\tSubSpec_DRB1_15_01\t"
    "%Rank_DQA1_01_02__DQB1_06_02\tCoreP1_DQA1_01_02__DQB1_06_02\t"
    "SubSpec_DQA1_01_02__DQB1_06_02\tScore_DRB1_15_01\t%RankPWM_DRB1_15_01\t"
    "ScorePWM_DRB1_15_01\tScore_DQA1_01_02__DQB1_06_02\t"
    "%RankPWM_DQA1_01_02__DQB1_06_02\tScorePWM_DQA1_01_02__DQB1_06_02\n"
    "PKYVKQNTLKLAT\t\tDQA1_01_02__DQB1_06_02\t11.3\tVKQNTLKLA\t4\t1\t74.9\t4\t1\t"
    "11.3\t4\t1\t0.0791\t43.8\t0.00912\t0.218\t6.45\t2.26\n"
    "GELIGTLNAAKVPAD\t\tDRB1_15_01\t2.52\tIGTLNAAKV\t4\t1\t2.52\t4\t1\t"
    "18.2\t7\t1\t0.408\t3.07\t3.25\t0.166\t10.6\t0.895\n"
)


# MixMHC2pred 2.0.2 with context, retaining only the requested columns.
_MM2_CONTEXT = (
    "# Output from MixMHC2pred (v2.0.2)\n"
    "# Context type: full\n"
    "Peptide\tContext\t%Rank_DRB1_15_01\t%Rank_DQA1_01_02__DQB1_06_02\t"
    "Score_DRB1_15_01\tScore_DQA1_01_02__DQB1_06_02\n"
    "GELIGTLNAAKVPAD\t---GELPAD---\t1.14\t3.73\t0.909\t0.796\n"
    "GELIGTLNAAKVPAD\tXXAGELPADQ--\t3.08\t18.4\t0.808\t0.463\n"
    "GELIGTLNAAKVPAD\tAAAGELPADCCC\t1.74\t11.3\t0.874\t0.58\n"
    "PKYVKQNTLKLAT\tAAAPKYLATCCC\t75.4\t31\t0.146\t0.386\n"
)


def _write_output():
    with NamedTemporaryFile("w", suffix="_mm2.txt", delete=False) as f:
        f.write(_MM2_OUTPUT)
        return f.name


# --- allele nomenclature mapping --------------------------------------------

@pytest.mark.parametrize("allele,expected", [
    ("HLA-DRB1*15:01", "DRB1_15_01"),
    ("HLA-DRA1*01:01-DRB1*15:01", "DRB1_15_01"),   # mhcgnomes-canonical
    ("DRB1_15_01", "DRB1_15_01"),
    ("HLA-DQA1*01:02-DQB1*06:02", "DQA1_01_02__DQB1_06_02"),
    ("DQA1_01_02__DQB1_06_02", "DQA1_01_02__DQB1_06_02"),
    ("DPA1_02_01__DPB1_01_01", "DPA1_02_01__DPB1_01_01"),
])
def test_to_mixmhc2pred_allele(allele, expected):
    assert to_mixmhc2pred_allele(allele) == expected


# --- parser (binary-free) ---------------------------------------------------

def test_parse_mixmhc2pred_shape():
    alleles = ["HLA-DRA1*01:01-DRB1*15:01", "HLA-DQA1*01:02-DQB1*06:02"]
    cli_names = ["DRB1_15_01", "DQA1_01_02__DQB1_06_02"]
    path = _write_output()
    try:
        by_peptide = parse_mixmhc2pred_results(path, alleles, cli_names)
    finally:
        os.remove(path)

    assert set(by_peptide) == {"PKYVKQNTLKLAT", "GELIGTLNAAKVPAD"}
    for _peptide, preds in by_peptide.items():
        assert len(preds) == 2
        assert {p.allele for p in preds} == set(alleles)
        for p in preds:
            assert p.kind == Kind.pMHC_presentation
            assert p.predictor_name == "mixmhc2pred"


def test_parse_mixmhc2pred_values_by_name_not_position():
    # DRB1_15_01 columns come before DQA... for %Rank but the Score_* block is
    # ordered separately; name-based lookup must still pair them correctly.
    alleles = ["HLA-DRA1*01:01-DRB1*15:01", "HLA-DQA1*01:02-DQB1*06:02"]
    cli_names = ["DRB1_15_01", "DQA1_01_02__DQB1_06_02"]
    path = _write_output()
    try:
        by_peptide = parse_mixmhc2pred_results(path, alleles, cli_names)
    finally:
        os.remove(path)

    by_allele = {p.allele: p for p in by_peptide["PKYVKQNTLKLAT"]}
    drb = by_allele["HLA-DRA1*01:01-DRB1*15:01"]
    dq = by_allele["HLA-DQA1*01:02-DQB1*06:02"]
    assert drb.score == 0.0791 and drb.percentile_rank == 74.9
    assert dq.score == 0.218 and dq.percentile_rank == 11.3


def test_parse_mixmhc2pred_missing_column_raises():
    path = _write_output()
    try:
        with pytest.raises(ValueError, match="missing column"):
            parse_mixmhc2pred_results(path, ["A_1"], ["NOT_A_REAL_ALLELE"])
    finally:
        os.remove(path)


def test_mixmhc2pred_default_kind_and_support():
    predictor = MixMHC2pred(alleles=["DRB1_15_01"], program_name="MixMHC2pred")
    assert predictor._default_pred_kind() == Kind.pMHC_presentation
    assert predictor.mhc_class == "II"
    support = predictor.kind_support()[Kind.pMHC_presentation]
    assert support["mhc_dependence"] == "single_allele"
    assert support["mhc_class"] == "II"


# --- end-to-end (requires a MixMHC2pred install) ----------------------------

MIXMHC2PRED = (
    os.environ.get("MIXMHC2PRED_EXECUTABLE")
    or shutil.which("MixMHC2pred_unix")
    or shutil.which("MixMHC2pred"))

requires_mixmhc2pred = pytest.mark.skipif(
    not MIXMHC2PRED,
    reason="MixMHC2pred not installed (set MIXMHC2PRED_EXECUTABLE or put "
           "MixMHC2pred / MixMHC2pred_unix on PATH)")


@pytest.mark.requires_external_tool
@requires_mixmhc2pred
def test_mixmhc2pred_end_to_end():
    predictor = MixMHC2pred(
        alleles=["DRB1_15_01", "HLA-DQA1*01:02-DQB1*06:02"],
        program_name=MIXMHC2PRED)
    peptides = ["PKYVKQNTLKLAT", "GELIGTLNAAKVPAD"]
    results = predictor.predict(peptides)

    assert len(results) == len(peptides)
    for result, peptide in zip(results, peptides):
        assert result.peptide == peptide
        assert len(result.preds) == 2
        for pred in result.preds:
            assert pred.kind == Kind.pMHC_presentation
            assert pred.score is not None
            assert pred.percentile_rank is not None
        assert result.presentation is not None


def test_predict_dataframe_accepts_flanks(monkeypatch):
    predictor = MixMHC2pred(alleles=["DRB1_15_01", "HLA-DQA1*01:02-DQB1*06:02"])

    def run(command, **kwargs):
        assert "--no_context" not in command
        assert Path(command[command.index("-i") + 1]).read_text() == "PKYVKQNTLKLAT\tAAAPKYLATCCC\n"
        Path(command[command.index("-o") + 1]).write_text(_MM2_CONTEXT)

    monkeypatch.setattr("mhctools.mixmhc2pred.run_command", run)
    frame = predictor.predict_dataframe(
        ["PKYVKQNTLKLAT"], sample_name="sample", n_flanks=["AAA"], c_flanks=["CCC"])
    assert frame["peptide"].tolist() == ["PKYVKQNTLKLAT", "PKYVKQNTLKLAT"]
    assert {to_mixmhc2pred_allele(row.allele): row.score for row in frame.itertuples()} == {
        "DRB1_15_01": 0.146, "DQA1_01_02__DQB1_06_02": 0.386,
    }
    assert frame["sample_name"].tolist() == ["sample", "sample"]


def test_mixmhc2pred_keeps_contexts_distinct_and_restores_original_flanks(monkeypatch):
    peptide = "GELIGTLNAAKVPAD"
    predictor = MixMHC2pred(["DRB1_15_01"])

    def run(command, **kwargs):
        assert "--no_context" not in command
        assert Path(command[command.index("-i") + 1]).read_text().splitlines() == [
            peptide + "\tAAAGELPADCCC", peptide + "\t---GELPAD---", peptide + "\tXXAGELPADQ--"]
        # The captured rows are in a different order from the request.
        Path(command[command.index("-o") + 1]).write_text(_MM2_CONTEXT)

    monkeypatch.setattr("mhctools.mixmhc2pred.run_command", run)
    n = ["VAAA", "", "XXA", "AAA"]
    c = ["CCCK", "", "Q", "CCC"]
    results = predictor.predict([peptide] * 4, n_flanks=iter(n), c_flanks=iter(c))
    preds = [r.preds[0] for r in results]
    assert [p.score for p in preds] == [0.874, 0.909, 0.808, 0.874]
    assert [p.percentile_rank for p in preds] == [1.74, 1.14, 3.08, 1.74]
    assert [p.n_flank for p in preds] == n
    assert [p.c_flank for p in preds] == c
    assert {p.model_name for p in preds} == {"mixmhc2pred_context"}


def test_mixmhc2pred_requires_echoed_context(monkeypatch):
    predictor = MixMHC2pred(["DRB1_15_01"])

    def run(command, **kwargs):
        Path(command[command.index("-o") + 1]).write_text(_MM2_OUTPUT)

    monkeypatch.setattr("mhctools.mixmhc2pred.run_command", run)
    with pytest.raises(ValueError, match="missing.*peptide/context.*--AGELPAD---"):
        predictor.predict("GELIGTLNAAKVPAD", n_flanks=["A"], c_flanks=[""])


def test_mixmhc2pred_context_residues():
    assert format_mixmhc2pred_context("GELIGTLNAAKVPAD", "a", "x") == "--AGELPADX--"
    with pytest.raises(UnsupportedResidueError, match="c_flank"):
        MixMHC2pred(["DRB1_15_01"]).predict("GELIGTLNAAKVPAD", c_flanks=["A?"])


@pytest.mark.parametrize("context,reason", [
    ("", "mixture"), ("AAAGELAAA---", "invalid context"), ("---GELPAD---", "conflicting duplicate"),
])
def test_mixmhc2pred_context_output_rejects_invalid_or_conflicting_rows(context, reason):
    output = _MM2_CONTEXT.replace("XXAGELPADQ--", context)
    with pytest.raises(ValueError, match=reason):
        parse_mixmhc2pred_results(StringIO(output), ["HLA-DRB1*15:01"], ["DRB1_15_01"])


@pytest.mark.requires_external_tool
@requires_mixmhc2pred
def test_mixmhc2pred_native_protein_context():
    predictor = MixMHC2pred(["DRB1_15_01"], program_name=MIXMHC2PRED)
    peptide = "GELIGTLNAAKVPAD"
    assert predictor.protein_flank_lengths() == (3, 3)
    windows = predictor.predict_proteins({"ends": peptide, "internal": "AAA" + peptide + "CCC"})
    ends = windows["ends"][0].preds[0]
    internal = windows["internal"][3].preds[0]
    assert (ends.peptide, internal.peptide) == (peptide, peptide)
    assert (internal.n_flank, internal.c_flank) == ("AAA", "CCC")
    assert ends.score != internal.score
    if ends.predictor_version == "2.0.2":
        assert (ends.score, internal.score) == (0.909, 0.874)


@pytest.mark.parametrize("flank", ["n_flanks", "c_flanks"])
def test_predict_dataframe_validates_flanks(flank):
    predictor = MixMHC2pred(alleles=["DRB1_15_01"])
    with pytest.raises(ValueError, match=flank + " must have one entry per peptide"):
        predictor.predict_dataframe(["PKYVKQNTLKLAT"], **{flank: []})


def test_predict_raises_when_output_omits_requested_peptide(monkeypatch):
    predictor = MixMHC2pred(alleles=["DRB1_15_01", "HLA-DQA1*01:02-DQB1*06:02"])

    def run(command, **kwargs):
        with open(command[command.index("-o") + 1], "w") as output:
            output.write(_MM2_OUTPUT)

    monkeypatch.setattr("mhctools.mixmhc2pred.run_command", run)
    with pytest.raises(ValueError, match="missing 1 requested peptide.*MISSINGPEPTIDE"):
        predictor.predict(["PKYVKQNTLKLAT", "MISSINGPEPTIDE"])


def test_parse_mixmhc2pred_accepts_one_shot_iterators():
    alleles = ["HLA-DRA1*01:01-DRB1*15:01", "HLA-DQA1*01:02-DQB1*06:02"]
    cli_names = ["DRB1_15_01", "DQA1_01_02__DQB1_06_02"]
    path = _write_output()
    try:
        by_peptide = parse_mixmhc2pred_results(
            path, iter(alleles), iter(cli_names))
    finally:
        os.remove(path)
    assert set(by_peptide) == {"PKYVKQNTLKLAT", "GELIGTLNAAKVPAD"}
    assert len(by_peptide["PKYVKQNTLKLAT"]) == 2


def test_mixmhc2pred_duplicate_rows_and_invalid_ranks():
    alleles = ["HLA-DRB1*15:01", "HLA-DQA1*01:02-DQB1*06:02"]
    names = [to_mixmhc2pred_allele(a) for a in alleles]
    last = _MM2_OUTPUT.splitlines()[-1]
    repeated = parse_mixmhc2pred_results(StringIO(_MM2_OUTPUT + last), alleles, names)
    assert repeated["GELIGTLNAAKVPAD"][0].score == 0.408
    with pytest.raises(ValueError, match="duplicate.*GELIGTLNAAKVPAD.*DRB1"):
        parse_mixmhc2pred_results(StringIO(_MM2_OUTPUT + last.replace("0.408", "0.999")), alleles, names)
    with pytest.raises(ValueError, match="rank.*PKYVKQNTLKLAT"):
        parse_mixmhc2pred_results(StringIO(_MM2_OUTPUT.replace("74.9", "-1")), alleles, names)


def test_mixmhc2pred_na_cells_emit_missing_placeholders():
    alleles = ["HLA-DRB1*15:01", "HLA-DQA1*01:02-DQB1*06:02"]
    names = [to_mixmhc2pred_allele(a) for a in alleles]
    lines = _MM2_OUTPUT.splitlines()
    header_idx = next(i for i, line in enumerate(lines) if not line.startswith("#"))
    header = lines[header_idx].split("\t")
    row = lines[header_idx + 1].split("\t")
    for col in ("%Rank_DQA1_01_02__DQB1_06_02", "Score_DQA1_01_02__DQB1_06_02"):
        row[header.index(col)] = "NA"
    lines[header_idx + 1] = "\t".join(row)
    result = parse_mixmhc2pred_results(StringIO("\n".join(lines) + "\n"), alleles, names)
    drb, dq = result["PKYVKQNTLKLAT"]
    assert drb.score == pytest.approx(0.0791)
    assert drb.percentile_rank == pytest.approx(74.9)
    assert drb.measurement_context.status == "available"
    assert dq.score is None
    assert dq.percentile_rank is None
    assert dq.measurement_context.status == "missing"


@pytest.mark.parametrize("failure", ["launch", "missing", "malformed"])
def test_mixmhc2pred_failure_cleans_stdout(tmp_path, monkeypatch, failure):
    import tempfile

    monkeypatch.setattr(tempfile, "tempdir", str(tmp_path))
    predictor = MixMHC2pred(alleles=["DRB1*15:01"], program_name=str(tmp_path / "missing"))

    def run_without_predictions(args, redirect_stdout_file, **kwargs):
        redirect_stdout_file.write("diagnostic")
        if failure == "malformed":
            Path(args[args.index("-o") + 1]).write_text("wrong header\n")

    if failure != "launch":
        monkeypatch.setattr("mhctools.mixmhc2pred.run_command", run_without_predictions)
    with pytest.raises(FileNotFoundError if failure == "launch" else ValueError):
        predictor.predict(["GELIGTLNAAKVPAD"])
    assert not list(tmp_path.iterdir())
