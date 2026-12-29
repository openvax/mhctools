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
import zipfile

import pytest

from mhctools.artifacts import resolve_artifact_path
from mhctools import ERAMER, Kind
from mhctools.eramer import (
    _PWM_CACHE,
    _PWM_MATRIX_CACHE,
    _specificity,
    build_eramer_pwm_matrices,
    eramer_internal_trimming_score,
    eramer_score,
    eramer_scores_batch,
    load_pwm,
)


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

requires_eramer = pytest.mark.skipif(
    not ERAMER_HOME,
    reason="ERAMER not installed (set ERAMER_HOME to a clone with PWM.xlsx)")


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


def _col_letter(col_index: int) -> str:
    letters = []
    n = col_index
    while n > 0:
        n, rem = divmod(n - 1, 26)
        letters.append(chr(ord("A") + rem))
    return "".join(reversed(letters))


def _write_stdlib_pwm_xlsx(path: Path, lengths=range(9, 17), *, use_inline_str=False):
    """Build a minimal OOXML .xlsx workbook using only Python's stdlib zipfile."""
    aas = "ACDEFGHIKLMNPQRSTVWY"
    ns = "http://schemas.openxmlformats.org/spreadsheetml/2006/main"
    r_ns = "http://schemas.openxmlformats.org/officeDocument/2006/relationships"
    pkg_ns = "http://schemas.openxmlformats.org/package/2006/relationships"

    sheet_entries = []
    rel_entries = []
    sheet_xmls = {}
    for idx, length in enumerate(lengths, 1):
        rid = f"rId{idx}"
        sheet_entries.append(
            f'<sheet name="Length {length}" sheetId="{idx}" r:id="{rid}"/>')
        rel_entries.append(
            f'<Relationship Id="{rid}" '
            f'Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/worksheet" '
            f'Target="worksheets/sheet{idx}.xml"/>')
        rows = ['<row r="1"><c r="B1" t="inlineStr"><is><t>AA</t></is></c></row>']
        for aa_idx, aa in enumerate(aas):
            row_num = aa_idx + 2
            if use_inline_str:
                cells = [f'<c r="B{row_num}" t="inlineStr"><is><t>{aa}</t></is></c>']
            else:
                cells = [f'<c r="B{row_num}" t="s"><v>{aa_idx}</v></c>']
            for pos in range(length):
                col = _col_letter(3 + pos)
                val = (aa_idx + pos) * 1e-2
                # Include scientific notation to test float parsing
                val_str = f"{val:.6E}" if pos == 0 else f"{val}"
                cells.append(f'<c r="{col}{row_num}"><v>{val_str}</v></c>')
            rows.append(f'<row r="{row_num}">{"".join(cells)}</row>')
        sheet_xmls[f"xl/worksheets/sheet{idx}.xml"] = (
            f'<?xml version="1.0" encoding="UTF-8"?>'
            f'<worksheet xmlns="{ns}"><sheetData>{"".join(rows)}</sheetData></worksheet>'
        )

    workbook_xml = (
        f'<?xml version="1.0" encoding="UTF-8"?>'
        f'<workbook xmlns="{ns}" xmlns:r="{r_ns}"><sheets>'
        f'{"".join(sheet_entries)}</sheets></workbook>'
    )
    rels_xml = (
        f'<?xml version="1.0" encoding="UTF-8"?>'
        f'<Relationships xmlns="{pkg_ns}">{"".join(rel_entries)}</Relationships>'
    )
    sst_xml = (
        f'<?xml version="1.0" encoding="UTF-8"?>'
        f'<sst xmlns="{ns}">'
        + "".join(f"<si><t>{aa}</t></si>" for aa in aas)
        + "</sst>"
    )

    with zipfile.ZipFile(path, "w") as zf:
        zf.writestr("xl/workbook.xml", workbook_xml)
        zf.writestr("xl/_rels/workbook.xml.rels", rels_xml)
        if not use_inline_str:
            zf.writestr("xl/sharedStrings.xml", sst_xml)
        for member, content in sheet_xmls.items():
            zf.writestr(member, content)


@pytest.mark.parametrize("use_inline_str", [False, True])
def test_load_pwm_stdlib_ooxml_without_openpyxl(tmp_path, monkeypatch, use_inline_str):
    import sys

    xlsx_path = tmp_path / f"PWM_{use_inline_str}.xlsx"
    _write_stdlib_pwm_xlsx(xlsx_path, use_inline_str=use_inline_str)

    # Block openpyxl completely to prove zero third-party dependency (#924).
    monkeypatch.setitem(sys.modules, "openpyxl", None)
    _PWM_CACHE.clear()
    pwm = load_pwm(xlsx_path)
    assert set(pwm) == set(range(9, 17))
    assert pwm[9]["A"][0] == pytest.approx(0.0)
    assert pwm[9]["A"][8] == pytest.approx(0.08)
    assert pwm[16]["Y"][15] == pytest.approx((19 + 15) * 0.01)

    # Missing sheet fails cleanly with ValueError.
    bad_path = tmp_path / "missing_sheet.xlsx"
    _write_stdlib_pwm_xlsx(bad_path, lengths=range(9, 15))
    with pytest.raises(ValueError, match="missing sheet"):
        load_pwm(bad_path)


@pytest.mark.requires_external_tool
@requires_eramer
def test_stdlib_load_pwm_matches_openpyxl_exactly():
    openpyxl = pytest.importorskip("openpyxl")
    pwm_path = Path(ERAMER_HOME) / "PWM.xlsx"
    _PWM_CACHE.clear()
    stdlib_pwm = load_pwm(pwm_path)

    wb = openpyxl.load_workbook(pwm_path, data_only=True, read_only=True)
    try:
        for length in range(9, 17):
            ws = wb[f"Length {length}"]
            for row in ws.iter_rows(
                min_row=2, max_row=21, min_col=2, max_col=2 + length, values_only=True
            ):
                if not row or not row[0]:
                    continue
                aa = str(row[0]).strip().upper()
                expected = [float(row[1 + pos]) for pos in range(length)]
                assert stdlib_pwm[length][aa] == pytest.approx(expected, rel=0, abs=1e-12)
    finally:
        wb.close()


def test_eramer_mature_internal_trimming_k0(tmp_path):
    xlsx_path = tmp_path / "PWM.xlsx"
    _write_stdlib_pwm_xlsx(xlsx_path)

    # k=0 works in precursor_overhangs and via explicit predict_internal_trimming (#924)
    pred_k0 = ERAMER(pwm_path=str(xlsx_path), precursor_overhangs=(0,))
    assert pred_k0.protein_input_flank_lengths() == (0, 0)

    pwm = load_pwm(xlsx_path)
    assert eramer_internal_trimming_score("SIINFEKL", pwm) is None  # 8-mer protected
    expected_9 = eramer_score("GILGFVFTL", 8, pwm)
    expected_10 = eramer_score("YLQPRTFLLK", 9, pwm)
    assert eramer_internal_trimming_score("GILGFVFTL", pwm) == pytest.approx(expected_9)
    assert eramer_internal_trimming_score("YLQPRTFLLK", pwm) == pytest.approx(expected_10)

    internal = pred_k0.predict_internal_trimming(["SIINFEKL", "GILGFVFTL", "YLQPRTFLLK"])
    assert internal[0].erap_trimming is None
    assert internal[0].preds[0].measurement_context.status == "missing"
    assert internal[1].erap_trimming.score == pytest.approx(expected_9)
    assert internal[2].erap_trimming.score == pytest.approx(expected_10)

    # Flanked predict with precursor_overhangs=(0,) scores mature 9-16mers without flanks
    flanked_k0 = pred_k0.predict(
        ["SIINFEKL", "GILGFVFTL"], n_flanks=["", ""])
    assert flanked_k0[0].erap_trimming is None
    assert flanked_k0[1].erap_trimming.score == pytest.approx(expected_9)

    # Mixed overhangs (0, 3) keep k=0 distinct from k=3 in predict_precursors
    pred_mix = ERAMER(pwm_path=str(xlsx_path), precursor_overhangs=(0, 3))
    rows = pred_mix.predict_precursors(["GILGFVFTL"], ["EQL"])
    assert set(rows[0]) == {0, 3}
    assert rows[0][0].peptide == "GILGFVFTL"
    assert rows[0][0].score == pytest.approx(expected_9)
    assert rows[0][3].peptide == "EQLGILGFVFTL"
    assert rows[0][3].score == pytest.approx(eramer_score("EQLGILGFVFTL", 9, pwm))


def test_eramer_vectorized_batch_matches_scalar_exactly(tmp_path):
    import numpy as np

    xlsx_path = tmp_path / "PWM.xlsx"
    _write_stdlib_pwm_xlsx(xlsx_path)
    _PWM_CACHE.clear()
    _PWM_MATRIX_CACHE.clear()
    pwm = load_pwm(xlsx_path)
    matrices = build_eramer_pwm_matrices(pwm)

    rng = np.random.default_rng(42)
    aas = list("ACDEFGHIKLMNPQRSTVWY")
    precursors = []
    targets = []
    for length in range(9, 17):
        for target_len in (8, length - 1):
            for _ in range(25):
                seq = "".join(rng.choice(aas, size=length).tolist())
                precursors.append(seq)
                targets.append(target_len)
    # Include an already-at-target entry (returns NaN in batch, None in scalar).
    precursors.append("SIINFEKL")
    targets.append(8)

    vec_scores = eramer_scores_batch(precursors, targets, matrices)
    assert np.isnan(vec_scores[-1])
    for seq, target_len, vec_val in zip(
            precursors[:-1], targets[:-1], vec_scores[:-1].tolist(), strict=True):
        scalar_val = eramer_score(seq, target_len, pwm)
        assert scalar_val is not None
        assert vec_val == pytest.approx(scalar_val, rel=0.0, abs=1e-12)

    # Empty batch and mismatched target_lengths are handled cleanly.
    assert len(eramer_scores_batch([], 8, matrices)) == 0
    with pytest.raises(ValueError, match="target_lengths"):
        eramer_scores_batch(["GILGFVFTL"], [8, 8], matrices)
