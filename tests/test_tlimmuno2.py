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

"""Tests for the TLimmuno2 class-II immunogenicity wrapper.

Parser, allele-mapping, and validation tests are binary-free. The end-to-end
tests run only when a TLimmuno2 checkout is available (``TLIMMUNO2_HOME``
pointing at a clone, with ``TLIMMUNO2_PYTHON`` optionally naming an interpreter
that has TensorFlow with Keras 2, or newer TensorFlow plus the ``tf-keras``
shim). They are slow: TLimmuno2 scores ~90k background peptides per allele.
"""

from tests.snapshot_fixtures import populate_snapshot
import os
from functools import cache
from tempfile import NamedTemporaryFile

import pytest

from mhctools.artifacts import resolve_artifact_path
from mhctools import TLimmuno2, Kind
from mhctools.tlimmuno2 import (
    _tlimmuno2_allele,
    parse_tlimmuno2_results,
    tlimmuno2_runtime_available,
)


# Captured TLimmuno2 result.csv (DRB1_0803, two 15-mers).
_OUTPUT = (
    ",pep,HLA,sequence,prediction,Rank\n"
    "0,FHTMWHVTRGAVLMY,DRB1_0803,QEFFIASGAA,0.98740566,0.001933311852090558\n"
    "1,GLLFRRLTSREVLLL,DRB1_0803,QEFFIASGAA,0.9916319,0.001033321851979463\n")

_VALID = {"DRB1_0803", "DRB3_0101", "H-2-IAb",
          "HLA-DPA10103-DPB10101", "HLA-DQA10501-DQB10201"}


def _write(text):
    with NamedTemporaryFile("w", suffix="_tlimmuno2.csv", delete=False) as f:
        f.write(text)
        return f.name


# --- parser (binary-free) ---------------------------------------------------

def test_parse_tlimmuno2_results():
    path = _write(_OUTPUT)
    try:
        by_pair = parse_tlimmuno2_results(path)
    finally:
        os.remove(path)

    assert set(by_pair) == {
        ("FHTMWHVTRGAVLMY", "DRB1_0803"),
        ("GLLFRRLTSREVLLL", "DRB1_0803"),
    }
    score, pct_rank = by_pair[("FHTMWHVTRGAVLMY", "DRB1_0803")]
    assert score == pytest.approx(0.98740566)
    # Rank is a 0-1 fraction rescaled to a 0-100 percentile (lower = stronger).
    assert pct_rank == pytest.approx(0.1933311852)


def test_parse_tlimmuno2_rejects_missing_column():
    path = _write(",pep,HLA\n0,FHTMWHVTRGAVLMY,DRB1_0803\n")
    try:
        with pytest.raises(ValueError, match="prediction"):
            parse_tlimmuno2_results(path)
    finally:
        os.remove(path)


# --- allele mapping (binary-free) -------------------------------------------

def test_allele_mapping_native_and_dr_forms():
    # Native keys pass through.
    assert _tlimmuno2_allele("DRB1_0803", _VALID) == "DRB1_0803"
    assert _tlimmuno2_allele("H-2-IAb", _VALID) == "H-2-IAb"
    # Common DR short forms convert.
    assert _tlimmuno2_allele("HLA-DRB1*08:03", _VALID) == "DRB1_0803"
    assert _tlimmuno2_allele("DRB1*08:03", _VALID) == "DRB1_0803"
    # mhctools canonicalizes DR to an alpha/beta pair; keep the beta chain.
    assert _tlimmuno2_allele(
        "HLA-DRA1*01:01-DRB1*08:03", _VALID) == "DRB1_0803"
    # DP/DQ heterodimers: strip punctuation.
    assert _tlimmuno2_allele(
        "HLA-DPA1*01:03-DPB1*01:01", _VALID) == "HLA-DPA10103-DPB10101"


def test_allele_mapping_rejects_unknown():
    with pytest.raises(ValueError, match="does not recognize"):
        _tlimmuno2_allele("DRB1_9999", _VALID)


# --- construction / validation (no binary needed) ---------------------------

def _stub_home(tmp_path):
    return str(populate_snapshot(tmp_path, "tlimmuno2"))


def test_default_kind_and_support(tmp_path):
    predictor = TLimmuno2(
        alleles=["DRB1_0803"], tlimmuno2_home=_stub_home(tmp_path))
    assert predictor._default_pred_kind() == Kind.immunogenicity
    support = predictor.kind_support()[Kind.immunogenicity]
    assert support["mhc_dependence"] == "single_allele"
    assert support["mhc_class"] == "II"
    assert predictor.supported_kinds == (Kind.immunogenicity,)


def test_rejects_missing_home(tmp_path):
    with pytest.raises(FileNotFoundError, match="TLimmuno2.py"):
        TLimmuno2(alleles=["DRB1_0803"], tlimmuno2_home=str(tmp_path))


def test_rejects_no_alleles(tmp_path):
    with pytest.raises(ValueError, match="at least one allele"):
        TLimmuno2(alleles=[], tlimmuno2_home=_stub_home(tmp_path))


def test_peptide_validation(tmp_path):
    predictor = TLimmuno2(
        alleles=["DRB1_0803"], tlimmuno2_home=_stub_home(tmp_path))
    # These raise before any allele lookup or subprocess.
    with pytest.raises(ValueError, match="up to 21"):
        predictor.predict(["A" * 22])
    with pytest.raises(ValueError, match="Empty peptide"):
        predictor.predict([""])
    assert predictor.predict([]) == []


def test_predict_raises_when_output_omits_requested_pair(tmp_path, monkeypatch):
    predictor = TLimmuno2(
        alleles=["DRB1_0803"], tlimmuno2_home=_stub_home(tmp_path))
    predictor._valid_alleles = set(_VALID)

    def fake_run(args, **kwargs):
        outdir = args[args.index("--outdir") + 1]
        with open(os.path.join(outdir, "result.csv"), "w") as handle:
            handle.write(
                ",pep,HLA,sequence,prediction,Rank\n"
                "0,FHTMWHVTRGAVLMY,DRB1_0803,QEFFIASGAA,0.9874,0.0019\n"
            )

    monkeypatch.setattr("mhctools.tlimmuno2.run_command", fake_run)
    with pytest.raises(ValueError, match="missing 1 requested .*GLLFRRLTSREVLLL"):
        predictor.predict(["FHTMWHVTRGAVLMY", "GLLFRRLTSREVLLL"])


# --- end-to-end (requires a TLimmuno2 checkout) -----------------------------

try:
    TLIMMUNO2_HOME = resolve_artifact_path("tlimmuno2")
except FileNotFoundError:
    TLIMMUNO2_HOME = None

# The checkout alone is not enough: the sidecar defaults to the interpreter
# running the tests, whose TensorFlow may be too new for TLimmuno2's Keras 2
# SavedModels.
# Probed lazily and cached: it starts an interpreter and imports TensorFlow, so
# collecting the unit tests in this module must not pay for it.
@cache
def _runtime_ready():
    return bool(TLIMMUNO2_HOME) and tlimmuno2_runtime_available()

requires_tlimmuno2 = pytest.mark.skipif(
    "not _runtime_ready()",
    reason="TLimmuno2 not runnable (set TLIMMUNO2_HOME to a clone and "
           "TLIMMUNO2_PYTHON to an interpreter with TensorFlow and Keras 2 / "
           "tf-keras; see docs/testing.md)")


@pytest.mark.requires_external_tool
@requires_tlimmuno2
def test_tlimmuno2_end_to_end():
    predictor = TLimmuno2(
        alleles=["DRB1_0803"], tlimmuno2_home=TLIMMUNO2_HOME)
    peptides = ["FHTMWHVTRGAVLMY", "GLLFRRLTSREVLLL"]
    results = predictor.predict(peptides)

    assert len(results) == len(peptides)
    for result, peptide in zip(results, peptides):
        assert result.peptide == peptide
        assert len(result.preds) == 1
        pred = result.preds[0]
        assert pred.kind == Kind.immunogenicity
        assert pred.allele == "HLA-DRB1*08:03"
        assert pred.predictor_name == "tlimmuno2"
        assert 0.0 <= pred.score <= 1.0
        assert pred.percentile_rank is not None
        assert result.immunogenicity is pred

    # TLimmuno2 is deterministic; the score matches a local reference run.
    by_peptide = {r.peptide: r.preds[0].score for r in results}
    assert by_peptide["FHTMWHVTRGAVLMY"] == pytest.approx(0.9874, abs=1e-3)


def test_parse_tlimmuno2_results_preserves_na_peptide(tmp_path):
    from mhctools.tlimmuno2 import parse_tlimmuno2_results

    csv_path = tmp_path / "result.csv"
    csv_path.write_text(",pep,HLA,sequence,prediction,Rank\n0,NA,HLA-A0201,NA,0.55,0.12\n")
    parsed = parse_tlimmuno2_results(str(csv_path))
    assert ("NA", "HLA-A0201") in parsed
    assert parsed[("NA", "HLA-A0201")] == pytest.approx((0.55, 12.0))
