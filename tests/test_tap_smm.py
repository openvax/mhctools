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

"""Tests for the built-in Peters (2003) human and Burgevin (2008) murine TAP SMM predictors."""

import numpy as np
import pytest
from mhcgnomes import Species

from mhctools import (
    HumanTAPSMM,
    Kind,
    MouseTAPSMM,
    Panel,
    TAPSMM,
    UnsupportedResidueError,
    load_tap_smm_matrices,
    resolve_tap_smm_species,
    tap_smm_log10_relative_ic50,
    tap_smm_score,
)
from mhctools.cli.args import make_mhc_arg_parser, predictors_from_args
from mhctools.cli.script import _run_single_predictor, parse_args as parse_cli_args


# Representative 8-, 10-, and 11-mer peptides with measured murine TAP log10
# relative IC50 values from Burgevin et al. (2008) PLoS ONE 3(6):e2402 Table S1.
_BURGEVIN_TABLE_S1_VARLEN = [
    ("IPLKYIVL", 3.69897),
    ("AVKDVTITKK", 3.447158),
    ("KVLHVTDTNK", 3.310481),
    ("EAVYGNIKHK", 3.255273),
    ("GVTSSGAIYK", 3.20412),
    ("IFLIVSLCPT", 3.15351),
    ("PRPDTRHLRV", 3.080266),
    ("KLKIISNDYK", 3.016197),
    ("DAVKDVTITKK", 3.0),
    ("HGVTSSGAIYK", 3.0),
    ("LSTLNFNNLR", 2.91169),
    ("QKVLHVTDTNK", 2.845098),
    ("SNQVKFYFNK", 2.699838),
    ("DGLNDYLHSV", 2.658011),
    ("DNTYLFNILYK", 2.647383),
    ("NIVFNLPVSK", 2.485721),
    ("ILMDSIFVST", 2.450249),
    ("CKLKIISNDYK", 2.380211),
    ("TKVMFVIRFK", 2.359835),
    ("GMPAYIRNTL", 2.260071),
    ("RLPRPDTRHL", 2.255273),
    ("CYSLPNAGDVI", 2.212188),
    ("SILMIFISSFL", 2.143015),
    ("PRPDTRHLRVL", 2.117271),
    ("YSLPNAGDVI", 2.100371),
    ("NTYLFNILYK", 2.082785),
    ("ITFALKKL", 2.060698),
    ("HSLLYSSM", 1.977724),
    ("TSNVITDQTV", 1.964731),
    ("AFEFINSLLK", 1.926857),
    ("RPMSLRSTII", 1.880814),
    ("YTLIYRQL", 1.759668),
    ("STREYLKL", 1.749736),
    ("FIYTYDRV", 1.691081),
    ("GYAPVSPIVI", 1.685742),
    ("IYIFTVRL", 1.645422),
    ("KYLPEVISTI", 1.612784),
    ("RISRFANL", 1.596597),
    ("TSLVFETL", 1.580925),
    ("RPDTRHLRVL", 1.544068),
    ("STLNFNNL", 1.526339),
    ("LNFRFENV", 1.510545),
    ("TSYKFESV", 1.491362),
    ("QLMYDIINSV", 1.477121),
    ("VSLSAYIIRV", 1.439333),
    ("EGTHVLLPFY", 1.431364),
    ("RKPFNNILNL", 1.352183),
    ("INVEYRFL", 1.348305),
    ("RPSTRNFFEL", 1.311754),
    ("ILMIFISSFLL", 1.311754),
    ("SNLFDIPLLTV", 1.243038),
    ("LMIFISSFLL", 1.230449),
    ("IGTIAGGVCYY", 1.217484),
    ("SGLFDFVNFV", 1.20412),
    ("VTMINTLEFI", 1.190332),
    ("RTLLGLILFV", 1.155336),
    ("AAFEFINSLLK", 1.09691),
    ("INFEFVCL", 1.082785),
    ("GTIAGGVCYY", 1.079181),
    ("KILSDENYLL", 1.060698),
    ("DNTYLFNILY", 1.041393),
    ("RVLYDEFVTI", 0.942008),
    ("IHYLFRCV", 0.919078),
    ("EAAFEFINSL", 0.875061),
    ("GDMCDIYLLY", 0.875061),
    ("DYIYGIPLSL", 0.812913),
    ("NLFDIPLLTV", 0.812913),
    ("TILDDNLYKV", 0.79588),
    ("IIIPFIAYFV", 0.778151),
    ("RRPMSLRSTII", 0.778151),
    ("MFLTSVINRV", 0.740363),
    ("VRTLLGLILFV", 0.720159),
    ("SIYQYVRL", 0.690196),
    ("EFLNISWFYI", 0.544068),
    ("YLYTEYFLFL", 0.544068),
    ("GGVCYYLL", 0.477121),
    ("SIIIPFIAYFV", 0.380211),
    ("KSYNYMLL", 0.278754),
    ("DRPSTRNFFEL", 0.267172),
    ("FWFKNTQFDI", 0.230449),
    ("KVFSFWLL", 0.20412),
    ("ITYRFYLI", 0.176091),
    ("SIFRFLNI", 0.176091),
    ("GYVNAILYQI", 0.176091),
    ("GKIDYYIPYV", 0.09691),
    ("RHVDGKILFV", -0.09691),
    ("TRLYDYFTRV", -0.154902),
    ("NKVDDTFYYV", -0.187087),
    ("KVSLDYINTM", -0.30103),
    ("AYLYTEYFLFL", -0.30103),
    ("SQSDTVFDYY", -0.39794),
    ("NRVYEALYYV", -0.537602),
]


def test_bundled_matrices_match_burgevin_2008_figure3_statistics():
    data = load_tap_smm_matrices()
    assert data["source_doi"] == "10.1371/journal.pone.0002402"
    assert data["license"] == "CC-BY-4.0"

    human = data["species"]["Homo sapiens"]
    mouse = data["species"]["Mus musculus"]
    assert human["offset"] == pytest.approx(2.7)
    assert mouse["offset"] == pytest.approx(2.0)

    aas = sorted("ACDEFGHIKLMNPQRSTVWY")
    h_arr = np.array([human["matrix"][aa] for aa in aas], dtype=float)
    m_arr = np.array([mouse["matrix"][aa] for aa in aas], dtype=float)
    assert h_arr.shape == (20, 9)
    assert m_arr.shape == (20, 9)

    # Every column in both 1-decimal SMM matrices sums near zero.
    assert np.all(np.abs(h_arr.sum(axis=0)) <= 0.25)
    assert np.all(np.abs(m_arr.sum(axis=0)) <= 0.25)

    # Burgevin et al. (2008) reported C-term and N-term (pos 1-3) SDs:
    # human 0.59 / 0.41 (ratio ~1.4), mouse 0.82 / 0.31 (ratio ~2.6).
    assert h_arr[:, 8].std(ddof=1) == pytest.approx(0.59, abs=0.01)
    assert h_arr[:, :3].std(ddof=1) == pytest.approx(0.41, abs=0.01)
    assert m_arr[:, 8].std(ddof=1) == pytest.approx(0.82, abs=0.01)
    assert m_arr[:, :3].std(ddof=1) == pytest.approx(0.31, abs=0.01)

    # All 7 strongly divergent (>0.55) species differences boxed in Figure 3.
    diff = np.abs(m_arr - h_arr)
    divergent = {
        (aas[i], j + 1)
        for i in range(20)
        for j in range(9)
        if diff[i, j] > 0.55
    }
    assert divergent == {
        ("D", 1), ("E", 1), ("P", 3), ("K", 9), ("M", 9), ("R", 9), ("W", 9),
    }


def test_species_resolution_uses_mhcgnomes_and_rejects_unsupported():
    for token in ("human", "Homo sapiens", "HLA", Species.get("human")):
        assert resolve_tap_smm_species(token) == "Homo sapiens"
    for token in ("mouse", "Mus musculus", "murine", "H-2", "H2", Species.get("mouse")):
        assert resolve_tap_smm_species(token) == "Mus musculus"

    with pytest.raises(ValueError, match="No bundled TAP SMM matrix"):
        resolve_tap_smm_species("rat")
    with pytest.raises(ValueError, match="Unknown TAP SMM species"):
        resolve_tap_smm_species("not-a-species")


def test_murine_table1_high_vs_low_binders_and_species_divergence():
    # Burgevin et al. (2008) Table 1: five highest and five lowest affinity
    # 9-mer substrates measured on murine TAP.
    high_binders = ["AAFEFINSL", "RDAEFVMCL", "GTHVLLPFY", "NLYISDYKM", "AIITPVVFY"]
    low_binders = ["LLAVCGCIE", "NIVYKKNNR", "KTGGPIYKR", "NMEANDPEK", "NQSSHKGVG"]

    mouse = MouseTAPSMM()
    human = HumanTAPSMM()

    # Exact manual check on AAFEFINSL (murine Fig 3):
    # 2.0 + (-0.4 -0.1 -0.7 -0.2 -0.2 -0.1 +0.0 +0.0 -0.6) = -0.3 -> score +0.3
    assert tap_smm_log10_relative_ic50("AAFEFINSL", "mouse") == pytest.approx(-0.3)
    assert tap_smm_score("AAFEFINSL", "mouse") == pytest.approx(0.3)

    hi_scores = [r.tap_transport.score for r in mouse.predict(high_binders)]
    lo_scores = [r.tap_transport.score for r in mouse.predict(low_binders)]
    assert min(hi_scores) > max(lo_scores)

    # Biological cross-species divergence: mouse TAP strongly rejects C-terminal
    # K and R (basic), whereas human TAP tolerates/favors them.
    for basic_cterm in ("KTGGPIYKR", "NIVYKKNNR", "NMEANDPEK"):
        m_score = mouse.predict([basic_cterm])[0].tap_transport.score
        h_score = human.predict([basic_cterm])[0].tap_transport.score
        assert h_score > m_score + 0.4

    # Conversely, C-terminal M and W are strongly preferred by murine TAP.
    m_met = mouse.predict(["NLYISDYKM"])[0].tap_transport.score
    h_met = human.predict(["NLYISDYKM"])[0].tap_transport.score
    assert m_met - h_met == pytest.approx(1.0)
    m_trp = mouse.predict(["CSYQSFLFW"])[0].tap_transport.score
    h_trp = human.predict(["CSYQSFLFW"])[0].tap_transport.score
    assert m_trp > h_trp + 1.0


def test_burgevin_2008_figure4_variable_length_validation():
    peptides = [pep for pep, _ in _BURGEVIN_TABLE_S1_VARLEN]
    measured_log10_ic50 = np.array([val for _, val in _BURGEVIN_TABLE_S1_VARLEN])

    mouse_scores = np.array([r.tap_transport.score for r in MouseTAPSMM().predict(peptides)])
    human_scores = np.array([r.tap_transport.score for r in HumanTAPSMM().predict(peptides)])

    # Score is -log10(rel IC50), so correlation with measured log10(IC50) is negative.
    mouse_r = float(np.corrcoef(measured_log10_ic50, mouse_scores)[0, 1])
    human_r = float(np.corrcoef(measured_log10_ic50, human_scores)[0, 1])
    assert mouse_r < 0
    assert human_r < 0
    # Figure 4 reported r^2 = 0.58 murine vs 0.21 human on these 92 peptides.
    assert mouse_r ** 2 > 0.55
    assert human_r ** 2 == pytest.approx(0.21, abs=0.02)
    assert mouse_r ** 2 > human_r ** 2 + 0.30


def test_peters_2003_alpha_downweighting_and_endpoint_formula():
    # With n_term_weight=0.2 (Peters 2003 / IEDB default), N-terminal positions
    # 1-3 are down-weighted by 0.2 relative to C-term col 9.
    # For SIINFEKL (8-mer): S1=-0.2, I2=-0.2, I3=-0.3, L9=-0.4, offset=2.7.
    expected_full_n = 2.7 + (-0.2 - 0.2 - 0.3) - 0.4
    expected_alpha_02 = 2.7 + 0.2 * (-0.2 - 0.2 - 0.3) - 0.4
    assert tap_smm_log10_relative_ic50("SIINFEKL", "human") == pytest.approx(expected_full_n)
    assert tap_smm_log10_relative_ic50(
        "SIINFEKL", "human", n_term_weight=0.2
    ) == pytest.approx(expected_alpha_02)

    # For 9-mers, use_full_9mer=False switches to the 4-position endpoint rule.
    full_9 = tap_smm_log10_relative_ic50("AAFEFINSL", "mouse", use_full_9mer=True)
    end_9 = tap_smm_log10_relative_ic50("AAFEFINSL", "mouse", use_full_9mer=False)
    assert full_9 == pytest.approx(-0.3)
    assert end_9 == pytest.approx(2.0 + (-0.4 - 0.1 - 0.7) - 0.6)


def test_precursors_flanks_missing_placeholders_and_protein_scans():
    human = HumanTAPSMM(precursor_overhangs=(0, 1), n_term_weight=0.2, aggregation="mean")
    assert human.protein_input_flank_lengths() == (1, 0)
    assert human.kind_support() == {
        Kind.tap_transport: {"mhc_dependence": "none", "mhc_class": "none"},
    }
    assert MouseTAPSMM().precursor_overhangs == (0,)
    assert MouseTAPSMM().protein_input_flank_lengths() == (0, 0)

    # predict_precursors returns individual substrate scores keyed by overhang k.
    precs = human.predict_precursors(["SIINFEKL", "SIINFEKL"], ["QLK", ""])
    assert list(precs[0]) == [0, 1]
    assert precs[0][0].peptide == "SIINFEKL"
    assert precs[0][1].peptide == "KSIINFEKL"
    assert list(precs[1]) == [0]

    (flanked,) = human.predict(["SIINFEKL"], n_flanks=["QLK"], c_flanks=["TEW"])
    pred = flanked.tap_transport
    assert pred is not None
    assert pred.predictor_name == "tap_smm_human"
    assert pred.value is None
    assert pred.measurement_context.score_semantics == "negative_log10_relative_ic50_vs_r9l"
    assert pred.n_flank == "QLK"
    assert pred.c_flank == "TEW"
    expected_mean = (precs[0][0].score + precs[0][1].score) / 2.0
    assert pred.score == pytest.approx(expected_mean, abs=1e-5)

    # Missing precursor placeholder matches DeepTAP/ERAMER/Pepsickle (#868).
    ext_only = HumanTAPSMM(precursor_overhangs=(3, 4), aggregation="max")
    mixed = ext_only.predict(
        ["SIINFEKL", "SIINFEKL", "A" * 14],
        n_flanks=["EQLK", "K", "EQLK"],
        c_flanks=["TEW", "TEW", "GGG"],
    )
    assert mixed[0].tap_transport is not None
    for missing_res, pep, nf, cf in [
        (mixed[1], "SIINFEKL", "K", "TEW"),
        (mixed[2], "A" * 14, "EQLK", "GGG"),
    ]:
        assert missing_res.peptide == pep
        assert missing_res.tap_transport is None
        assert len(missing_res.preds) == 1
        mp = missing_res.preds[0]
        assert mp.kind == Kind.tap_transport
        assert mp.score is None
        assert mp.value is None
        assert mp.measurement_context.status == "missing"
        assert mp.n_flank == nf
        assert mp.c_flank == cf

    df = ext_only.predict_dataframe(
        ["SIINFEKL", "SIINFEKL", "A" * 14],
        n_flanks=["EQLK", "K", "EQLK"],
        c_flanks=["TEW", "TEW", "GGG"],
    )
    assert len(df) == 3
    assert df["score"].notna().tolist() == [True, False, False]

    # Protein scan preserves source names, offsets, and recorded flanks.
    by_prot = human.predict_proteins({"OVA": "QLKSIINFEKLTEW"}, peptide_lengths=[8], flank_length=3)
    hit = next(r for r in by_prot["OVA"] if r.peptide == "SIINFEKL")
    assert hit.tap_transport.source_sequence_name == "OVA"
    assert hit.tap_transport.offset == 3
    assert hit.tap_transport.n_flank == "QLK"
    assert hit.tap_transport.c_flank == "TEW"
    assert hit.tap_transport.score == pytest.approx(expected_mean, abs=1e-5)

    prot_df = human.predict_proteins_dataframe(
        {"OVA": "QLKSIINFEKLTEW"}, peptide_lengths=[8], flank_length=3)
    assert len(prot_df) == len("QLKSIINFEKLTEW") - 8 + 1


def test_panel_and_cli_integration():
    panel = Panel([("human_tap", HumanTAPSMM()), ("mouse_tap", MouseTAPSMM())])
    (res,) = panel.predict(["KTGGPIYKR"])
    by_name = {p.predictor_name: p.score for p in res.preds}
    assert set(by_name) == {"tap_smm_human", "tap_smm_mouse"}
    assert by_name["tap_smm_human"] > by_name["tap_smm_mouse"]

    parser = make_mhc_arg_parser()
    for cli_name, expected_cls in (
        ("tap-smm", TAPSMM),
        ("tap-smm-human", HumanTAPSMM),
        ("tap-smm-mouse", MouseTAPSMM),
    ):
        args = parser.parse_args(["--mhc-predictor", cli_name])
        (predictor,) = predictors_from_args(args)
        assert isinstance(predictor, expected_cls)

    cli_args = parse_cli_args(["--predictor", "tap-smm-mouse", "--sequence", "AAFEFINSL"])
    rows = _run_single_predictor(MouseTAPSMM(), cli_args, "tap-smm-mouse")
    assert len(rows) == 1
    assert rows[0].peptide == "AAFEFINSL"
    assert rows[0].score == pytest.approx(0.3)

    import pandas as pd
    from mhctools import AnnotationSpec, annotate_table

    table = pd.DataFrame({"peptide": ["AAFEFINSL", "KTGGPIYKR"]})
    annotated = annotate_table(
        table,
        [
            AnnotationSpec(MouseTAPSMM(), "mouse_tap", "tap_transport"),
            AnnotationSpec(HumanTAPSMM(), "human_tap", "tap_transport"),
        ],
    )
    assert annotated["mouse_tap"].iloc[0] == pytest.approx(0.3)
    assert annotated["human_tap"].iloc[1] > annotated["mouse_tap"].iloc[1]


def test_validation_rejects_bad_inputs():
    with pytest.raises(ValueError, match="n_term_weight"):
        TAPSMM(n_term_weight=-0.1)
    with pytest.raises(ValueError, match="n_term_weight"):
        TAPSMM(n_term_weight=True)
    with pytest.raises(ValueError, match="aggregation"):
        TAPSMM(aggregation="median")
    with pytest.raises(ValueError, match="max_peptide_length"):
        TAPSMM(max_peptide_length=3)

    pred = MouseTAPSMM()
    with pytest.raises(ValueError, match="Empty peptide"):
        pred.predict([""])
    with pytest.raises(ValueError, match="4-16 residues"):
        pred.predict(["AAA"])
    with pytest.raises(ValueError, match="4-16 residues"):
        pred.predict(["A" * 17])
    with pytest.raises(UnsupportedResidueError):
        pred.predict(["SIINFEKLX"])
    with pytest.raises(UnsupportedResidueError):
        HumanTAPSMM().predict(["SIINFEKL"], n_flanks=["X"])
    with pytest.raises(ValueError, match="explicit n_flanks"):
        pred.predict_precursors(["SIINFEKL"], None)
