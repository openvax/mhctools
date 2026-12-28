# Copyright (c) 2026 Mount Sinai School of Medicine
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0

"""Unit tests for the DeepMHCIIpro MHC class II wrapper."""

from __future__ import annotations

import math
from pathlib import Path
import zipfile

import pytest

from mhctools import (
    DeepMHCIIpro,
    DeepMHCIIproResult,
    DeepMHCIIpro_BA,
    DeepMHCIIpro_EL,
    DeepMHCIIpro_Epi,
    Kind,
    UnsupportedAllele,
    UnsupportedResidueError,
    format_deepmhciipro_context,
    normalize_deepmhciipro_allele,
)
from mhctools.artifacts import artifact_status
from mhctools.cli.args import make_mhc_arg_parser, resolve_predictor
from mhctools.deepmhciipro import (
    DEEPMHCIIPRO_VERSION,
    _affinity_nm,
    resolve_deepmhciipro_home,
)
from mhctools.deepmhciipro_sidecar import _load_simple_yaml


def _make_fake_deepmhciipro_home(root: Path) -> Path:
    """Create a minimal synthetic DeepMHCIIpro package directory."""
    pkg = root / "deepmhc"
    (pkg / "configure").mkdir(parents=True)
    (pkg / "data").mkdir(parents=True)
    (pkg / "models" / "mhcii").mkdir(parents=True)
    (pkg / "__init__.py").write_text("", encoding="utf-8")
    (pkg / "configure" / "mhcii_data.yaml").write_text(
        "mhc_seq: MHCII_pseudosequence.2023.all.X.dat\n",
        encoding="utf-8",
    )
    (pkg / "data" / "MHCII_pseudosequence.2023.all.X.dat").write_text(
        "DRB1_0101 QEFFIASGAAVDAIMWLFLECYDLQRATYHVGFT\n"
        "DRB1_1501 QEFFIASGAAVDAIMWPRFDYFDIQAATYHVVFT\n"
        "HLA-DPA10103-DPB10401 YAFFMFSGGAILNTLFGQFEYFAIEKVRMHLGMT\n"
        "HLA-DQA10102-DQB10602 CNYHQGGGARVAHIMFFGLTYYDVGTETVHVAGI\n"
        "H-2-IAb YSYFLASGGQVVHVLYFGYTYHDIRTETVHGPHT\n"
        "H-2-IAg7 YTYHLILGGQAEHILHFGLTYYSYRTETAHETPT\n",
        encoding="utf-8",
    )
    (pkg / "models" / "mhcii" / "PMC-0.pt").write_bytes(b"fake")
    return root


def test_normalize_deepmhciipro_allele():
    assert normalize_deepmhciipro_allele("HLA-DRB1*01:01") == (
        "HLA-DRB1*01:01", "DRB1_0101"
    )
    assert normalize_deepmhciipro_allele("HLA-DRA*01:01/DRB1*15:01") == (
        "HLA-DRA*01:01/DRB1*15:01", "DRB1_1501"
    )
    assert normalize_deepmhciipro_allele("HLA-DPA1*01:03-DPB1*04:01") == (
        "HLA-DPA1*01:03/DPB1*04:01", "HLA-DPA10103-DPB10401"
    )
    assert normalize_deepmhciipro_allele("H2-IAb") == (
        "H2-AA*b/AB*b", "H-2-IAb"
    )
    assert normalize_deepmhciipro_allele("H2-IAg7") == (
        "H2-AA*d/AB*g7", "H-2-IAg7"
    )
    assert normalize_deepmhciipro_allele("H2-Ag7") == (
        "H2-AA*d/AB*g7", "H-2-IAg7"
    )
    with pytest.raises(UnsupportedAllele, match="MHC class II"):
        normalize_deepmhciipro_allele("HLA-A*02:01")


def test_format_deepmhciipro_context():
    pep = "PKYVKQNTLKLAT"
    assert format_deepmhciipro_context(pep, use_context=False) == "XXXXXXXXXXXX"
    assert format_deepmhciipro_context(pep, n_flank="CPK", c_flank="GMR") == "CPKPKYLATGMR"
    assert format_deepmhciipro_context(pep, n_flank="M", c_flank="G") == "00MPKYLATG00"
    assert format_deepmhciipro_context(pep, n_flank="AAACP", c_flank="GMRZZ") == "ACPPKYLATGMR"
    assert format_deepmhciipro_context(pep, n_flank="", c_flank="") == "000PKYLAT000"

    with pytest.raises(UnsupportedResidueError):
        format_deepmhciipro_context(pep, n_flank="A*C", c_flank="GMR")
    with pytest.raises(UnsupportedResidueError):
        format_deepmhciipro_context(pep, n_flank="CPK", c_flank="G1R")


def test_simple_yaml_parser_handles_nested_conv_mask(tmp_path):
    cfg_path = tmp_path / "deepmhcii_context.yaml"
    cfg_path.write_text(
        "name: DeepMHCII-EL-Context\n"
        "padding:\n"
        "  peptide_len: 21\n"
        "  peptide_pad: 3\n"
        "model:\n"
        "  dropout: 0.25\n"
        "  context: True\n"
        "  conv_size: [9, 11, 13, 15]\n"
        "  conv_mask: [\n"
        "    [0, 1, 0],\n"
        "    [1, 0, 1],\n"
        "  ]\n",
        encoding="utf-8",
    )
    parsed = _load_simple_yaml(cfg_path)
    assert parsed["name"] == "DeepMHCII-EL-Context"
    assert parsed["padding"] == {"peptide_len": 21, "peptide_pad": 3}
    assert parsed["model"]["dropout"] == 0.25
    assert parsed["model"]["context"] is True
    assert parsed["model"]["conv_size"] == [9, 11, 13, 15]
    assert parsed["model"]["conv_mask"] == [[0, 1, 0], [1, 0, 1]]


def test_wheel_unpack_and_resolve(tmp_path):
    wheel_path = tmp_path / "deepmhcpro-1.0.2-py3-none-any.whl"
    with zipfile.ZipFile(wheel_path, "w") as archive:
        archive.writestr("deepmhc/__init__.py", "")
        archive.writestr("deepmhc/configure/mhcii_data.yaml", "mhc_seq: MHCII_pseudosequence.2023.all.X.dat\n")
        archive.writestr(
            "deepmhc/data/MHCII_pseudosequence.2023.all.X.dat",
            "DRB1_0101 QEFFIASGAAVDAIMWLFLECYDLQRATYHVGFT\n",
        )
        archive.writestr("deepmhc/models/mhcii/PMC-0.pt", b"fake")
    root, identity = resolve_deepmhciipro_home(
        deepmhciipro_home=wheel_path, data_dir=tmp_path / "cache"
    )
    assert (root / "deepmhc" / "__init__.py").is_file()
    assert identity.software_version == DEEPMHCIIPRO_VERSION


def test_deepmhciipro_validation_errors(tmp_path):
    home = _make_fake_deepmhciipro_home(tmp_path)
    with pytest.raises(ValueError, match="at least one allele"):
        DeepMHCIIpro([], deepmhciipro_home=home)
    with pytest.raises(ValueError, match="mode must be one of"):
        DeepMHCIIpro(["HLA-DRB1*01:01"], mode="invalid", deepmhciipro_home=home)
    with pytest.raises(ValueError, match="num_models"):
        DeepMHCIIpro(["HLA-DRB1*01:01"], num_models=0, deepmhciipro_home=home)
    with pytest.raises(ValueError, match="num_models"):
        DeepMHCIIpro(["HLA-DRB1*01:01"], start_id=20, num_models=10, deepmhciipro_home=home)
    with pytest.raises(UnsupportedAllele, match="pseudosequence catalog"):
        DeepMHCIIpro(["HLA-DRB1*04:01"], deepmhciipro_home=home)

    pred = DeepMHCIIpro(["HLA-DRB1*01:01"], deepmhciipro_home=home)
    with pytest.raises(ValueError, match="9–21"):
        pred.predict(["SHORTPEP"])
    with pytest.raises(ValueError, match="9–21"):
        pred.predict(["A" * 22])
    with pytest.raises(UnsupportedResidueError):
        pred.predict(["PKYVKQNTLKLAX"])


def test_deepmhciipro_modes_dedup_flanks_and_protein_scan(tmp_path, monkeypatch):
    home = _make_fake_deepmhciipro_home(tmp_path)
    calls: list[tuple[list[tuple[str, str, str]], bool]] = []

    def _fake_run_sidecar(self, unique_items, *, use_context):
        calls.append((list(unique_items), use_context))
        rows = []
        for pep, key, _ctx in unique_items:
            is_pos = pep.startswith("PKY") and key == "DRB1_0101"
            rows.append({
                "el_score": 0.85 if is_pos else 0.05,
                "el_rank": 0.4 if is_pos else 62.0,
                "ba_score": 0.72 if is_pos else 0.15,
                "ba_rank": 1.2 if is_pos else 88.0,
                "core_start": 2 if len(pep) >= 11 else 0,
                "binding_core": pep[2:11] if len(pep) >= 11 else pep[:9],
                "reverse_binding": key == "HLA-DPA10103-DPB10401",
            })
        return rows

    monkeypatch.setattr(DeepMHCIIpro, "_run_sidecar", _fake_run_sidecar)

    pred = DeepMHCIIpro(
        ["HLA-DRB1*01:01", "HLA-DPA1*01:03-DPB1*04:01", "HLA-DRB1*01:01"],
        deepmhciipro_home=home,
    )
    assert pred.alleles == ["HLA-DRB1*01:01", "HLA-DPA1*01:03/DPB1*04:01"]
    assert set(pred.kind_support()) == {Kind.pMHC_presentation, Kind.pMHC_affinity}

    # Unflanked call with duplicate peptide deduplicates before calling sidecar.
    detailed = pred.predict_detailed(["PKYVKQNTLKLAT", "PKYVKQNTLKLAT"])
    assert isinstance(detailed, DeepMHCIIproResult)
    assert len(calls) == 1
    assert calls[0][1] is False
    assert len(calls[0][0]) == 2  # 1 unique peptide x 2 alleles
    assert len(detailed.predictions) == 2
    assert len(detailed.predictions[0].preds) == 4  # 2 alleles x (EL + BA)
    el_pred = detailed.predictions[0].preds[0]
    ba_pred = detailed.predictions[0].preds[1]
    assert el_pred.kind == Kind.pMHC_presentation
    assert el_pred.score == pytest.approx(0.85)
    assert el_pred.percentile_rank == pytest.approx(0.4)
    assert el_pred.model_name == "PMC"
    assert ba_pred.kind == Kind.pMHC_affinity
    assert ba_pred.value == pytest.approx(_affinity_nm(0.72))
    assert ba_pred.percentile_rank == pytest.approx(1.2)
    assert detailed.table["binding_core"].tolist()[0] == "YVKQNTLKL"
    assert bool(detailed.table["reverse_binding"].tolist()[1]) is True
    assert pred.last_qc is detailed.table

    # Flanked call automatically selects PMC-Context.
    res_flanked = pred.predict(
        ["PKYVKQNTLKLAT"], n_flanks=["CPK"], c_flanks=["GMR"]
    )
    assert calls[-1][1] is True
    assert calls[-1][0][0][2] == "CPKPKYLATGMR"
    assert res_flanked[0].preds[0].model_name == "PMC-Context"

    # Single-mode subclasses emit only their expected kind.
    el_only = DeepMHCIIpro_EL(["HLA-DRB1*01:01"], deepmhciipro_home=home)
    assert set(el_only.kind_support()) == {Kind.pMHC_presentation}
    assert [p.kind for p in el_only.predict(["PKYVKQNTLKLAT"])[0].preds] == [
        Kind.pMHC_presentation
    ]

    ba_only = DeepMHCIIpro_BA(["HLA-DRB1*01:01"], deepmhciipro_home=home)
    assert set(ba_only.kind_support()) == {Kind.pMHC_affinity}
    assert [p.kind for p in ba_only.predict(["PKYVKQNTLKLAT"])[0].preds] == [
        Kind.pMHC_affinity
    ]

    epi_only = DeepMHCIIpro_Epi(["HLA-DRB1*01:01"], deepmhciipro_home=home)
    assert set(epi_only.kind_support()) == {Kind.immunogenicity}
    epi_pred = epi_only.predict(["PKYVKQNTLKLAT"])[0].preds[0]
    assert epi_pred.kind == Kind.immunogenicity
    assert epi_pred.score == pytest.approx(0.5 * (0.85 + 0.72))
    assert epi_pred.percentile_rank == pytest.approx(0.5 * (0.4 + 1.2))

    # Protein scanning extracts 3-aa N/C flanks automatically and preserves empty proteins.
    by_prot = el_only.predict_proteins(
        {"P1": "AAAPKYVKQNTLKLATGGG", "SHORT": "SHORT"},
        peptide_lengths=[13],
    )
    assert by_prot["SHORT"] == []
    assert len(by_prot["P1"]) == 7
    assert by_prot["P1"][3].preds[0].offset == 3
    assert by_prot["P1"][3].preds[0].source_sequence_name == "P1"
    assert calls[-1][1] is True


def test_deepmhciipro_cli_and_artifact_registration():
    parser = make_mhc_arg_parser()
    for cli_name, expected_cls in (
        ("deepmhciipro", DeepMHCIIpro),
        ("deepmhciipro-el", DeepMHCIIpro_EL),
        ("deepmhciipro-ba", DeepMHCIIpro_BA),
        ("deepmhciipro-epi", DeepMHCIIpro_Epi),
    ):
        assert resolve_predictor(cli_name)._resolve() is expected_cls
        parsed = parser.parse_args([
            "--mhc-predictor", cli_name,
            "--mhc-alleles", "HLA-DRB1*01:01",
        ])
        assert parsed.mhc_predictor == [[cli_name]]

    status = artifact_status("deepmhciipro", data_dir=Path("/nonexistent-mhctools-dir"))
    assert status.name == "deepmhciipro"
    assert status.fetchable is True
    assert status.status == "missing"
    assert "mhctools fetch deepmhciipro" in status.detail


def test_deepmhciipro_live_smoke():
    """Run live inference when DeepMHCIIpro weights are locally installed."""
    status = artifact_status("deepmhciipro")
    if status.status != "ready":
        pytest.skip("deepmhciipro bundle not fetched locally")
    pred = DeepMHCIIpro(
        alleles=["HLA-DRB1*01:01", "H2-IAg7"],
        num_models=3,
    )
    res = pred.predict_detailed(["PKYVKQNTLKLAT", "GGGGGGGGGGGGGGG"])
    ha_dr1 = res.table[
        (res.table["peptide"] == "PKYVKQNTLKLAT")
        & (res.table["allele"] == "HLA-DRB1*01:01")
    ].iloc[0]
    poly_g_dr1 = res.table[
        (res.table["peptide"] == "GGGGGGGGGGGGGGG")
        & (res.table["allele"] == "HLA-DRB1*01:01")
    ].iloc[0]
    assert ha_dr1["binding_core"] == "YVKQNTLKL"
    assert ha_dr1["el_score"] > poly_g_dr1["el_score"]
    assert ha_dr1["ba_ic50_nm"] < 200.0
    assert poly_g_dr1["ba_ic50_nm"] > 5000.0
    assert math.isfinite(ha_dr1["el_rank"]) and 0.0 <= ha_dr1["el_rank"] <= 100.0
