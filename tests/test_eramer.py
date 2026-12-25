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

"""Tests for the ERAMER ERAP1-trimming predictor.

The trimming-cascade math is tested binary-free with a synthetic PWM. The
end-to-end tests run only when an ERAMER checkout with ``PWM.xlsx`` is available
(``ERAMER_HOME``) and openpyxl is installed.
"""

from pathlib import Path

import pytest

from mhctools.artifacts import resolve_artifact_path
from mhctools import ERAMER, Kind
from mhctools.eramer import _specificity, eramer_score


# --- cascade math (synthetic PWM, no xlsx) ----------------------------------

def test_specificity_is_position_mean():
    aa_weights = {"A": [0.2, 0.4, 0.6], "C": [0.0, 0.0, 0.0]}
    assert _specificity("AAA", aa_weights) == 0.4      # (0.2+0.4+0.6)/3
    assert _specificity("CCC", aa_weights) == 0.0
    assert _specificity("AAC", aa_weights) == 0.2      # (0.2+0.4+0.0)/3


def test_eramer_score_cascade_average():
    # Two synthetic precursor lengths: score('AAA' via len-3 sheet)=0.3,
    # score('AA' via len-2 sheet)=0.5.
    wbl = {3: {"A": [0.3, 0.3, 0.3]}, 2: {"A": [0.5, 0.5]}}
    # epitope_length 1 -> trim 'AAA'(l=3) then 'AA'(l=2); mean(0.3, 0.5) = 0.4
    assert eramer_score("AAA", 1, wbl) == pytest.approx(0.4)
    # epitope_length 2 -> only the full 3-mer (l=3): 0.3
    assert eramer_score("AAA", 2, wbl) == pytest.approx(0.3)
    # nothing to trim
    assert eramer_score("AAA", 3, wbl) is None


# --- construction / validation (needs a PWM path but not a real PWM) --------

@pytest.fixture
def stub_predictor(tmp_path):
    # ERAMER validates peptides before it lazily loads the PWM, so a stub file
    # is enough to exercise construction + validation without a real workbook.
    pwm = tmp_path / "PWM.xlsx"
    pwm.write_bytes(b"not a real workbook")
    return ERAMER(pwm_path=str(pwm))


def test_default_kind_and_support(stub_predictor):
    assert stub_predictor._default_pred_kind() == Kind.erap_trimming
    support = stub_predictor.kind_support()[Kind.erap_trimming]
    assert support["mhc_dependence"] == "none"
    assert support["mhc_class"] == "I"
    assert stub_predictor.supported_kinds == (Kind.erap_trimming,)


def test_rejects_bad_epitope_length(tmp_path):
    pwm = tmp_path / "PWM.xlsx"
    pwm.write_bytes(b"x")
    with pytest.raises(ValueError, match="epitope_length"):
        ERAMER(epitope_length=7, pwm_path=str(pwm))
    with pytest.raises(ValueError, match="epitope_length"):
        ERAMER(epitope_length=16, pwm_path=str(pwm))


def test_rejects_missing_pwm(tmp_path):
    with pytest.raises(FileNotFoundError, match="incomplete"):
        ERAMER(pwm_path=str(tmp_path / "nope.xlsx"))


def test_peptide_validation(stub_predictor):
    with pytest.raises(ValueError, match="9-16 residues"):
        stub_predictor.predict(["AAAAAAAA"])          # 8-mer, too short
    with pytest.raises(ValueError, match="9-16 residues"):
        stub_predictor.predict(["A" * 17])            # 17-mer, too long
    with pytest.raises(ValueError, match="non-standard amino acid"):
        stub_predictor.predict(["GGGGGVVVVBX"])       # 11-mer, bad residues


# --- end-to-end (requires an ERAMER checkout + openpyxl) --------------------

try:
    ERAMER_HOME = str(Path(resolve_artifact_path("eramer")).parent)
except FileNotFoundError:
    ERAMER_HOME = None
try:
    import openpyxl  # noqa: F401
    _has_openpyxl = True
except ImportError:
    _has_openpyxl = False

requires_eramer = pytest.mark.skipif(
    not (ERAMER_HOME and _has_openpyxl),
    reason="ERAMER not installed (set ERAMER_HOME to a clone with PWM.xlsx; "
           "needs openpyxl)")


@pytest.mark.requires_external_tool
@requires_eramer
def test_eramer_end_to_end_matches_reference():
    # Reference values are ERAMER v1.0's own sample output (README/test.fasta).
    predictor = ERAMER(epitope_length=8, eramer_home=ERAMER_HOME)
    results = predictor.predict(["GGGGGVVVVVVAAAEE", "LLLLLLLLLLLAAAAA"])

    by_peptide = {r.peptide: r.preds[0] for r in results}
    assert by_peptide["GGGGGVVVVVVAAAEE"].kind == Kind.erap_trimming
    assert by_peptide["GGGGGVVVVVVAAAEE"].allele == ""
    assert by_peptide["GGGGGVVVVVVAAAEE"].score == pytest.approx(
        0.085322875, abs=1e-6)
    assert by_peptide["LLLLLLLLLLLAAAAA"].score == pytest.approx(
        0.273310375, abs=1e-6)
    assert results[0].erap_trimming is by_peptide["GGGGGVVVVVVAAAEE"]


@pytest.mark.requires_external_tool
@requires_eramer
def test_eramer_epitope_length_changes_cascade():
    # epitope_length 9 drops the shortest (9-mer) trimming step vs default 8.
    e8 = ERAMER(epitope_length=8, eramer_home=ERAMER_HOME)
    e9 = ERAMER(epitope_length=9, eramer_home=ERAMER_HOME)
    (r8,) = e8.predict(["GGGGGVVVVVVAAAEE"])
    (r9,) = e9.predict(["GGGGGVVVVVVAAAEE"])
    assert r8.preds[0].score == pytest.approx(0.085322875, abs=1e-6)
    assert r9.preds[0].score == pytest.approx(0.078594142857, abs=1e-6)


# --- flank & N-precursor support (binary-free) ------------------------------

def test_expand_eramer_precursors():
    from mhctools import expand_eramer_precursors

    assert expand_eramer_precursors("SIINFEKL", "SGLEQLK", (3, 4)) == [
        "QLKSIINFEKL",
        "EQLKSIINFEKL",
    ]
    # 13mer + 4 = 17 > 16, so only k=3 fits.
    assert expand_eramer_precursors("A" * 13, "BCDE", (3, 4)) == ["CDE" + "A" * 13]
    # 16mer has no valid trimming precursor <= 16.
    assert expand_eramer_precursors("A" * 16, "BCDE", (3, 4)) == []
    # Short flank yields no precursor.
    assert expand_eramer_precursors("SIINFEKL", "KL", (3, 4)) == []


def test_eramer_flanked_predict_and_proteins(tmp_path):
    pwm = tmp_path / "PWM.xlsx"
    pwm.write_bytes(b"stub")
    pred = ERAMER(pwm_path=str(pwm), precursor_overhangs=(3, 4), aggregation="mean")
    assert pred.protein_input_flank_lengths() == (4, 0)

    # Inject a deterministic synthetic PWM for precursor lengths 9..16
    synth_weights = {}
    for L in range(9, 17):
        synth_weights[L] = {
            aa: [0.1 * (L - 8) for _ in range(L)]
            for aa in "ACDEFGHIKLMNPQRSTVWY"
        }
    pred._weights_by_length = synth_weights

    rows = pred.predict_precursors(["SIINFEKL", "KSIINFEKL", "SIINFEKL"], ["EQLK", "EQL", ""])
    assert rows[0][4].peptide == rows[1][3].peptide == "EQLKSIINFEKL"
    assert rows[0][4].score == pytest.approx(0.25)
    assert rows[1][3].score == pytest.approx(0.30)
    assert rows[2] == {}
    assert pred.precursor_sequences("A" * 13, "EQLK") == ["QLK" + "A" * 13]
    with pytest.raises(ValueError, match="explicit n_flanks"):
        pred.predict_precursors("SIINFEKL", None)

    # 8mer SIINFEKL with k=3 (11mer) and k=4 (12mer):
    # k=3 intermediates: len 11 (0.3), 10 (0.2), 9 (0.1) -> mean 0.2
    # k=4 intermediates: len 12 (0.4), 11 (0.3), 10 (0.2), 9 (0.1) -> mean 0.25
    # mean(0.2, 0.25) = 0.225
    results = pred.predict(
        ["SIINFEKL", "SIINFEKL", "A" * 14],
        n_flanks=["EQLK", "K", "EQLK"],
        c_flanks=["TEW", "TEW", "GGG"],
    )
    assert results[0].peptide == "SIINFEKL"
    assert results[0].erap_trimming.score == pytest.approx(0.225)
    assert results[0].erap_trimming.n_flank == "EQLK"
    assert results[0].erap_trimming.c_flank == "TEW"
    # Short N-flank and 14mer (14 + 3 = 17 > 16) have no valid precursor: emit
    # missing-status Prediction placeholders so DataFrame alignment is preserved.
    for res, expected_pep, expected_n, expected_c in [
        (results[1], "SIINFEKL", "K", "TEW"),
        (results[2], "A" * 14, "EQLK", "GGG"),
    ]:
        assert res.peptide == expected_pep
        assert res.erap_trimming is None
        assert len(res.preds) == 1
        missing = res.preds[0]
        assert missing.kind == Kind.erap_trimming
        assert missing.score is None
        assert missing.measurement_context.status == "missing"
        assert missing.n_flank == expected_n
        assert missing.c_flank == expected_c
        assert missing.predictor_name == "eramer"

    df = pred.predict_dataframe(
        ["SIINFEKL", "SIINFEKL", "A" * 14],
        n_flanks=["EQLK", "K", "EQLK"],
        c_flanks=["TEW", "TEW", "GGG"],
    )
    assert len(df) == 3
    assert df["peptide"].tolist() == ["SIINFEKL", "SIINFEKL", "A" * 14]
    assert df["score"].notna().tolist() == [True, False, False]

    # predict_proteins records offsets and flanks cleanly, including missing rows.
    by_prot = pred.predict_proteins(
        {"OVA": "EQLKSIINFEKLTEW"}, peptide_lengths=[8], flank_length=4)
    hit = next(r for r in by_prot["OVA"] if r.peptide == "SIINFEKL")
    assert hit.erap_trimming.offset == 4
    assert hit.erap_trimming.n_flank == "EQLK"
    assert hit.erap_trimming.score == pytest.approx(0.225)
    n_term_row = by_prot["OVA"][0]
    assert n_term_row.erap_trimming is None
    assert n_term_row.preds[0].offset == 0
    assert n_term_row.preds[0].source_sequence_name == "OVA"
    assert n_term_row.preds[0].measurement_context.status == "missing"
    prot_df = pred.predict_proteins_dataframe(
        {"OVA": "EQLKSIINFEKLTEW"}, peptide_lengths=[8], flank_length=4)
    assert len(prot_df) == len("EQLKSIINFEKLTEW") - 8 + 1
    assert prot_df["score"].isna().tolist()[:3] == [True, True, True]
    assert prot_df["score"].notna().tolist()[3:] == [True, True, True, True, True]


@pytest.mark.requires_external_tool
@requires_eramer
def test_eramer_end_to_end_flanked():
    pred = ERAMER(eramer_home=ERAMER_HOME, precursor_overhangs=(3, 4), aggregation="mean")
    (res,) = pred.predict(["SIINFEKL"], n_flanks=["SGLEQLK"], c_flanks=["TEW"])
    assert res.peptide == "SIINFEKL"
    assert res.erap_trimming is not None
    assert res.erap_trimming.n_flank == "SGLEQLK"
    assert -2.0 < res.erap_trimming.score < 2.0
