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

"""Tests for the PRIME immunogenicity wrapper.

The parser tests are binary-free (they parse a captured PRIME output file).
The end-to-end tests near the bottom run only when a PRIME executable is
available (``PRIME_EXECUTABLE`` env var or ``PRIME`` on ``PATH``); PRIME also
needs MixMHCpred, whose path may be given via ``MIXMHCPRED_PATH``.
"""

import os
import shutil
from tempfile import NamedTemporaryFile

import pytest
from subprocess import TimeoutExpired
from unittest.mock import patch

from mhctools import PRIME
from mhctools.prime import parse_prime_results
from mhctools.pred import Kind


# A captured PRIME (v2.1) output for alleles A0201, B0702 on three peptides.
_PRIME_OUTPUT = """\
####################
# Output from PRIME (v2.1)
# Alleles: A0201, B0702
####################
Peptide\t%Rank_bestAllele\tScore_bestAllele\t%RankBinding_bestAllele\tBestAllele\t%Rank_A0201\tScore_A0201\t%RankBinding_A0201\t%Rank_B0702\tScore_B0702\t%RankBinding_B0702
SIINFEKL\t40.396\t0.001067\t10.000\tA0201\t40.396\t0.001067\t10.000\t80.982\t0.000332\t52.000
GILGFVFTL\t0.011\t0.236432\t0.100\tA0201\t0.011\t0.236432\t0.100\t2.556\t0.013242\t16.000
NLVPMVATV\t0.087\t0.128786\t0.200\tA0201\t0.087\t0.128786\t0.200\t12.663\t0.003802\t32.000
"""


def _write_output():
    with NamedTemporaryFile("w", suffix="_prime.txt", delete=False) as f:
        f.write(_PRIME_OUTPUT)
        return f.name


# --- parser (binary-free) ---------------------------------------------------

def test_parse_prime_results_shape():
    alleles = ["HLA-A*02:01", "HLA-B*07:02"]
    path = _write_output()
    try:
        by_peptide = parse_prime_results(path, alleles)
    finally:
        os.remove(path)

    assert set(by_peptide) == {"SIINFEKL", "GILGFVFTL", "NLVPMVATV"}
    for peptide, preds in by_peptide.items():
        assert len(preds) == 2, "one prediction per allele"
        assert {p.allele for p in preds} == set(alleles)
        for p in preds:
            assert p.kind == Kind.immunogenicity
            assert p.peptide == peptide
            assert p.predictor_name == "prime"


def test_parse_prime_results_values_and_position_mapping():
    # Position mapping: first triple -> alleles[0], second -> alleles[1].
    alleles = ["HLA-A*02:01", "HLA-B*07:02"]
    path = _write_output()
    try:
        by_peptide = parse_prime_results(path, alleles)
    finally:
        os.remove(path)

    by_allele = {p.allele: p for p in by_peptide["GILGFVFTL"]}
    a = by_allele["HLA-A*02:01"]
    b = by_allele["HLA-B*07:02"]
    assert a.score == 0.236432 and a.percentile_rank == 0.011
    assert b.score == 0.013242 and b.percentile_rank == 2.556


def test_parse_prime_results_allele_identity_is_caller_supplied():
    # The returned allele is the normalized string we passed, not PRIME's
    # short column form (A0201).
    alleles = ["HLA-A*02:01", "HLA-B*07:02"]
    path = _write_output()
    try:
        by_peptide = parse_prime_results(path, alleles)
    finally:
        os.remove(path)
    alleles_seen = {p.allele for preds in by_peptide.values() for p in preds}
    assert alleles_seen == {"HLA-A*02:01", "HLA-B*07:02"}
    assert "A0201" not in alleles_seen


def test_parse_prime_results_allele_count_mismatch_raises():
    # Two alleles' worth of columns but three alleles claimed.
    path = _write_output()
    try:
        with pytest.raises(ValueError, match="per-allele columns"):
            parse_prime_results(path, ["A", "B", "C"])
    finally:
        os.remove(path)


def test_prime_default_kind_and_support():
    predictor = PRIME(alleles=["HLA-A*02:01"], program_name="PRIME")
    assert predictor._default_pred_kind() == Kind.immunogenicity
    support = predictor.kind_support()[Kind.immunogenicity]
    assert support["mhc_dependence"] == "single_allele"
    assert support["mhc_class"] == "I"


def test_prime_rejects_incompatible_mixmhcpred_before_inference():
    predictor = PRIME(
        alleles=["HLA-A*02:01"],
        program_name="PRIME",
        mixmhcpred_path="/opt/MixMHCpred")
    with patch(
            "mhctools.prime.resolve_mixmhcpred_path",
            return_value="/opt/MixMHCpred"), patch(
                "mhctools.prime.mixmhcpred_version",
                return_value="2.0.2"), patch(
                    "mhctools.prime.run_command") as run:
        with pytest.raises(RuntimeError, match="requires MixMHCpred 3.0.*2.0.2"):
            predictor.predict(["GILGFVFTL"])
    run.assert_not_called()


def test_prime_rejects_unverifiable_mixmhcpred_version():
    predictor = PRIME(alleles=["HLA-A*02:01"])
    with patch(
            "mhctools.prime.resolve_mixmhcpred_path",
            return_value="/opt/MixMHCpred"), patch(
                "mhctools.prime.mixmhcpred_version", return_value=""):
        with pytest.raises(RuntimeError, match="unknown version"):
            predictor.predict(["GILGFVFTL"])


def test_prime_timeout_terminates_and_cleans_up(tmp_path, monkeypatch):
    monkeypatch.delenv("MIXMHCPRED_PYTHON", raising=False)
    temp_dir = tmp_path / "prime-run"
    temp_dir.mkdir()
    predictor = PRIME(alleles=["HLA-A*02:01"], timeout=0.1)
    with patch.object(
            predictor, "_validate_mixmhcpred",
            return_value=("/opt/MixMHCpred", "3.0")), patch(
                "mhctools.prime.mkdtemp", return_value=str(temp_dir)), patch(
                    "mhctools.prime.run_command",
                    side_effect=TimeoutExpired("PRIME", 0.1)) as run:
        with pytest.raises(RuntimeError, match="timed out after 0.1 seconds"):
            predictor.predict(["GILGFVFTL"])
    assert not temp_dir.exists()
    assert run.call_args.kwargs["timeout"] == 0.1
    assert run.call_args.kwargs["terminate_process_group"] is True


def test_prime_timeout_must_be_positive():
    with pytest.raises(ValueError, match="greater than zero"):
        PRIME(alleles=["HLA-A*02:01"], timeout=0)


def test_prime_raises_when_output_omits_requested_peptide(monkeypatch):
    monkeypatch.delenv("MIXMHCPRED_PYTHON", raising=False)
    predictor = PRIME(alleles=["HLA-A*02:01", "HLA-B*07:02"])

    def fake_run(args, **kwargs):
        with open(args[args.index("-o") + 1], "w") as handle:
            handle.write(_PRIME_OUTPUT)

    monkeypatch.setattr(
        predictor, "_validate_mixmhcpred",
        lambda: ("/opt/MixMHCpred", "3.0"))
    monkeypatch.setattr("mhctools.prime.run_command", fake_run)
    with pytest.raises(ValueError, match="missing 1 requested peptide.*MISSINGPEPTIDE"):
        predictor.predict(["GILGFVFTL", "MISSINGPEPTIDE"])


# --- end-to-end (requires a PRIME install) ----------------------------------

PRIME_EXECUTABLE = os.environ.get("PRIME_EXECUTABLE") or shutil.which("PRIME")
MIXMHCPRED_PATH = os.environ.get("MIXMHCPRED_PATH") or shutil.which("MixMHCpred")

# PRIME shells out to MixMHCpred, so both must be present; otherwise skip
# (rather than fail) so CI without MixMHCpred stays green.
requires_prime = pytest.mark.skipif(
    not (PRIME_EXECUTABLE and MIXMHCPRED_PATH),
    reason="PRIME + MixMHCpred not both installed (set PRIME_EXECUTABLE and "
           "MIXMHCPRED_PATH, or put PRIME and MixMHCpred on PATH)")


@pytest.mark.requires_external_tool
@requires_prime
def test_prime_end_to_end():
    predictor = PRIME(
        alleles=["HLA-A*02:01", "HLA-B*07:02"],
        program_name=PRIME_EXECUTABLE,
        mixmhcpred_path=MIXMHCPRED_PATH)
    peptides = ["GILGFVFTL", "NLVPMVATV", "SIINFEKL"]
    results = predictor.predict(peptides)

    assert len(results) == len(peptides)
    for result, peptide in zip(results, peptides):
        assert result.peptide == peptide
        assert len(result.preds) == 2, "one immunogenicity pred per allele"
        for pred in result.preds:
            assert pred.kind == Kind.immunogenicity
            assert pred.allele in {"HLA-A*02:01", "HLA-B*07:02"}
            assert pred.score is not None
            assert pred.percentile_rank is not None
        # a best-immunogenicity accessor resolves
        assert result.immunogenicity is not None


@pytest.mark.requires_external_tool
@requires_prime
def test_prime_dataframe_end_to_end():
    predictor = PRIME(
        alleles=["HLA-A*02:01"],
        program_name=PRIME_EXECUTABLE,
        mixmhcpred_path=MIXMHCPRED_PATH)
    df = predictor.predict_dataframe(["GILGFVFTL", "SIINFEKL"])
    assert len(df) == 2
    assert set(df["kind"]) == {Kind.immunogenicity}
    assert (df["allele"] == "HLA-A*02:01").all()


def test_predict_dataframe_accepts_flanks(monkeypatch):
    monkeypatch.delenv("MIXMHCPRED_PYTHON", raising=False)
    predictor = PRIME(alleles=["HLA-A*02:01", "HLA-B*07:02"])
    monkeypatch.setattr(predictor, "_validate_mixmhcpred", lambda: ("MixMHCpred", "3.0"))

    def run(command, **kwargs):
        with open(command[command.index("-o") + 1], "w") as output:
            output.write(_PRIME_OUTPUT)

    monkeypatch.setattr("mhctools.prime.run_command", run)
    frame = predictor.predict_dataframe(
        ["GILGFVFTL"], sample_name="sample", n_flanks=["AAA"], c_flanks=["CCC"])
    assert frame["peptide"].tolist() == ["GILGFVFTL", "GILGFVFTL"]
    assert frame["score"].tolist() == [0.236432, 0.013242]
    assert frame["sample_name"].tolist() == ["sample", "sample"]


@pytest.mark.parametrize("flank", ["n_flanks", "c_flanks"])
def test_predict_dataframe_validates_flanks(flank):
    predictor = PRIME(alleles=["HLA-A*02:01"])
    with pytest.raises(ValueError, match=flank + " must have one entry per peptide"):
        predictor.predict_dataframe(["GILGFVFTL"], **{flank: []})


def test_prime_maps_reordered_allele_groups_and_validates_header():
    from io import StringIO

    alleles = ["HLA-A*02:01", "HLA-B*07:02"]
    reordered = []
    for line in _PRIME_OUTPUT.splitlines():
        fields = line.split("\t")
        reordered.append("\t".join(fields[:5] + fields[8:] + fields[5:8]))
    result = parse_prime_results(StringIO("\n".join(reordered)), alleles)
    assert [(p.allele, p.score, p.percentile_rank) for p in result["GILGFVFTL"]] == [
        (alleles[0], 0.236432, 0.011), (alleles[1], 0.013242, 2.556)]
    for old, new in [("B0702", "B0801"), ("%Rank_B0702", "%Rank_B0801"),
                     ("%RankBinding_B0702", "unknown")]:
        with pytest.raises(ValueError, match="(?i)prime"):
            parse_prime_results(StringIO(_PRIME_OUTPUT.replace(old, new)), alleles)


def test_prime_conflicting_rows_and_invalid_ranks():
    from io import StringIO

    alleles = ["HLA-A*02:01", "HLA-B*07:02"]
    last = _PRIME_OUTPUT.splitlines()[-1]
    repeated = parse_prime_results(StringIO(_PRIME_OUTPUT + last), alleles)
    assert repeated["NLVPMVATV"][1].score == 0.003802
    with pytest.raises(ValueError, match="duplicate.*NLVPMVATV.*B"):
        parse_prime_results(StringIO(_PRIME_OUTPUT + last.replace("0.003802", "0.99")), alleles)
    with pytest.raises(ValueError, match="rank.*NLVPMVATV"):
        parse_prime_results(StringIO(_PRIME_OUTPUT.replace("12.663", "101")), alleles)


def test_prime_na_cells_emit_missing_placeholders():
    from io import StringIO

    alleles = ["HLA-A*02:01", "HLA-B*07:02"]
    na_output = _PRIME_OUTPUT.replace("80.982\t0.000332", "NA\tNA")
    result = parse_prime_results(StringIO(na_output), alleles)
    a0201, b0702 = result["SIINFEKL"]
    assert a0201.score == pytest.approx(0.001067)
    assert a0201.measurement_context.status == "available"
    assert b0702.score is None
    assert b0702.percentile_rank is None
    assert b0702.measurement_context.status == "missing"
