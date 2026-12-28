"""Regression tests for NetMHCIIpan 4.0 / 4.3 EL+BA parity (#904)."""

from pathlib import Path
import shutil

import pytest

from mhctools import (
    IedbNetMHCIIpan,
    Kind,
    NetMHCIIpan4,
    NetMHCIIpan43,
    NetMHCIIpan43_BA,
    NetMHCIIpan43_EL,
    NetMHCIIpan4_BA,
    NetMHCIIpan4_EL,
    base_commandline_predictor as commandline,
)
from mhctools.parsing import (
    parse_netmhciipan43_stdout,
    parse_netmhciipan4_stdout,
    parse_netmhciipan_to_preds,
)

_OSTEOSARC_IIPAN = (
    Path(__file__).parent / "data" / "osteosarc" / "outputs" / "netmhciipan.stdout"
)

_NETMHCIIPAN43_EL_ONLY = """\
# NetMHCIIpan version 4.3e

# Input is in PEPTIDE format

# Prediction Mode: EL

# Allele: DRB1_0101
--------------------------------------------------------------------------------------------------------------------------------------------
 Pos               MHC              Peptide   Of        Core  Core_Rel Inverted        Identity      Score_EL %Rank_EL  Exp_Bind  BindLevel
--------------------------------------------------------------------------------------------------------------------------------------------
   1         DRB1_0101      AAKAVKPKVVKPKKA    1   AKAVKPKVV     0.590        0        Sequence      0.000391    59.86        NA
   2         DRB1_0101        PKYVKQNTLKLAT    2   YVKQNTLKL     1.000        0        Sequence      0.879275     0.58        NA   <= SB
   3         DRB1_0101      PVSKMRMATPLLMQA    4   MRMATPLLM     1.000        0        Sequence      0.726510     1.24        NA   <= WB
--------------------------------------------------------------------------------------------------------------------------------------------
Number of strong binders: 1 Number of weak binders: 1
--------------------------------------------------------------------------------------------------------------------------------------------
"""

_NETMHCIIPAN40_EL_BA = """\
# NetMHCIIpan version 4.0

# Allele: DRB1_0101
--------------------------------------------------------------------------------------------------------------------------------------------
 Pos           MHC              Peptide   Of        Core  Core_Rel        Identity      Score_EL %Rank_EL Exp_Bind      Score_BA  Affinity(nM) %Rank_BA  BindLevel
--------------------------------------------------------------------------------------------------------------------------------------------
   1     DRB1_0101      PAPAPSWPLSSSVPS    4   PSWPLSSSV     0.327            test      0.000857    79.79       NA      0.327674       1442.91    54.35
   2     DRB1_0101      GAATVAAGAATTAAG    4   VAAGAATTA     0.920            test      0.800000       NA    0.000      0.514261        191.63       NA <=SB
--------------------------------------------------------------------------------------------------------------------------------------------
"""


def test_parse_netmhciipan_to_preds_43_emits_both_el_and_ba():
    text = _OSTEOSARC_IIPAN.read_text()
    preds = parse_netmhciipan_to_preds(text)
    # 110 (peptide, allele) rows -> 220 Predictions (EL + BA per row)
    assert len(preds) == 220
    by_kind = {
        p.kind: p
        for p in preds
        if p.peptide == "AAKAVKPKVVKPKKA" and p.allele == "HLA-DRB1*03:01"
    }
    assert set(by_kind) == {Kind.pMHC_affinity, Kind.pMHC_presentation}

    aff = by_kind[Kind.pMHC_affinity]
    assert aff.value == pytest.approx(6998.92)
    assert aff.score == pytest.approx(0.181729)
    assert aff.percentile_rank == pytest.approx(51.30)
    assert aff.software_version == "4.3e"
    assert aff.model_name == "netmhciipan"

    el = by_kind[Kind.pMHC_presentation]
    assert el.value is None
    assert el.score == pytest.approx(0.013925)
    assert el.percentile_rank == pytest.approx(22.77)
    assert el.software_version == "4.3e"
    assert el.model_name == "netmhciipan"


def test_parse_netmhciipan_to_preds_43_el_only_with_bind_levels():
    preds = parse_netmhciipan_to_preds(_NETMHCIIPAN43_EL_ONLY, mode="elution_score")
    assert len(preds) == 3
    assert all(p.kind == Kind.pMHC_presentation for p in preds)
    assert [p.peptide for p in preds] == [
        "AAKAVKPKVVKPKKA", "PKYVKQNTLKLAT", "PVSKMRMATPLLMQA"]
    assert [p.score for p in preds] == pytest.approx([0.000391, 0.879275, 0.726510])
    assert [p.percentile_rank for p in preds] == pytest.approx([59.86, 0.58, 1.24])
    assert [p.offset for p in preds] == [0, 1, 2]

    # Legacy parser also works on EL-only stdout with two-token <= SB / <= WB
    legacy = parse_netmhciipan43_stdout(_NETMHCIIPAN43_EL_ONLY, mode="elution_score")
    assert len(legacy) == 3
    assert all(bp.affinity is None for bp in legacy)
    assert [bp.percentile_rank for bp in legacy] == pytest.approx([59.86, 0.58, 1.24])

    # Requesting BA mode on EL-only stdout fails loudly
    with pytest.raises(ValueError, match="binding_affinity"):
        parse_netmhciipan_to_preds(_NETMHCIIPAN43_EL_ONLY, mode="binding_affinity")


def test_parse_netmhciipan_to_preds_40_el_ba_and_na_ranks():
    preds = parse_netmhciipan_to_preds(_NETMHCIIPAN40_EL_BA, mode="binding_affinity")
    assert len(preds) == 4
    second = {p.kind: p for p in preds if p.peptide == "GAATVAAGAATTAAG"}
    assert second[Kind.pMHC_affinity].value == pytest.approx(191.63)
    assert second[Kind.pMHC_affinity].score == pytest.approx(0.514261)
    assert second[Kind.pMHC_affinity].percentile_rank is None
    assert second[Kind.pMHC_presentation].score == pytest.approx(0.800000)
    assert second[Kind.pMHC_presentation].percentile_rank is None

    legacy_ba = parse_netmhciipan4_stdout(_NETMHCIIPAN40_EL_BA, mode="binding_affinity")
    assert [bp.affinity for bp in legacy_ba] == pytest.approx([1442.91, 191.63])
    assert legacy_ba[1].percentile_rank is None


def test_netmhciipan4_and_43_flags_kind_support_and_iedb_contract(monkeypatch):
    allele = "HLA-DRB1*01:01"
    monkeypatch.setattr(
        commandline.BaseCommandlinePredictor,
        "_determine_supported_alleles",
        lambda *args: [allele],
    )

    # EL-only defaults omit -BA (2x faster) and advertise presentation only
    for cls in (NetMHCIIpan4, NetMHCIIpan4_EL, NetMHCIIpan43, NetMHCIIpan43_EL):
        pred = cls(alleles=[allele])
        assert "-BA" not in pred.extra_flags
        assert set(pred.kind_support()) == {Kind.pMHC_presentation}
        assert set(cls.class_kind_support()) == {Kind.pMHC_presentation}
        assert pred.parse_to_preds_fn is not None

    # BA classes pass -BA and advertise BOTH affinity and presentation
    for cls in (NetMHCIIpan4_BA, NetMHCIIpan43_BA):
        pred = cls(alleles=[allele])
        assert "-BA" in pred.extra_flags
        assert set(pred.kind_support()) == {Kind.pMHC_affinity, Kind.pMHC_presentation}
        assert set(cls.class_kind_support()) == {Kind.pMHC_affinity, Kind.pMHC_presentation}
        assert pred.parse_to_preds_fn is not None

    # Explicit extra_flags=["-BA"] in elution mode exposes both kinds without duplicating -BA
    with_extra = NetMHCIIpan43(alleles=[allele], mode="elution_score", extra_flags=["-BA"])
    assert with_extra.extra_flags.count("-BA") == 1
    assert set(with_extra.kind_support()) == {Kind.pMHC_affinity, Kind.pMHC_presentation}

    with_ba_dup = NetMHCIIpan43_BA(alleles=[allele], extra_flags=["-BA"])
    assert with_ba_dup.extra_flags.count("-BA") == 1

    # IedbNetMHCIIpan retains the historical affinity-only contract
    iedb = IedbNetMHCIIpan(alleles=[allele])
    assert "-BA" in iedb.extra_flags
    assert iedb.parse_to_preds_fn is None
    assert set(iedb.kind_support()) == {Kind.pMHC_affinity}
    assert set(IedbNetMHCIIpan.class_kind_support()) == {Kind.pMHC_affinity}


@pytest.mark.requires_external_tool
def test_netmhciipan43_real_binary_el_vs_ba():
    if shutil.which("netMHCIIpan-4.3") is None:
        pytest.skip("netMHCIIpan-4.3 not on PATH")
    peptides = ["AAKAVKPKVVKPKKA", "PKYVKQNTLKLAT"]
    ba_results = NetMHCIIpan43_BA(alleles=["HLA-DRB1*01:01"]).predict(peptides)
    el_results = NetMHCIIpan43_EL(alleles=["HLA-DRB1*01:01"]).predict(peptides)

    for ba_res, el_res in zip(ba_results, el_results, strict=True):
        ba_kinds = {p.kind for p in ba_res.preds}
        el_kinds = {p.kind for p in el_res.preds}
        assert ba_kinds == {Kind.pMHC_affinity, Kind.pMHC_presentation}
        assert el_kinds == {Kind.pMHC_presentation}
        assert ba_res.affinity.value is not None and ba_res.affinity.value > 0
        assert ba_res.presentation.score == pytest.approx(el_res.presentation.score, abs=1e-6)
        assert ba_res.presentation.percentile_rank == pytest.approx(
            el_res.presentation.percentile_rank, abs=1e-4)
