# Copyright (c) 2026 Mount Sinai School of Medicine
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0

"""Unit tests for the pure-PyTorch Graph-pMHC class II predictor wrapper."""

from __future__ import annotations

import json
import math
from pathlib import Path
import pickle

import pytest

from mhctools import (
    GraphPMHC,
    GraphPMHCResult,
    Kind,
    RankCalibrator,
    UnsupportedAllele,
    UnsupportedResidueError,
    build_allele_rank_table,
    format_graph_pmhc_flanks,
    normalize_graph_pmhc_allele,
)
from mhctools.artifacts import artifact_status, fetch
from mhctools.cli.args import make_mhc_arg_parser, resolve_predictor
from mhctools.graph_pmhc import (
    _StrictPickleModule,
    _build_core_edges,
    _create_attentivefp_module,
)


def _make_fake_graph_pmhc_home(root: Path) -> Path:
    """Create a tiny valid Graph-pMHC snapshot with real random PyTorch weights."""
    import torch

    (root / "gpmhc").mkdir(parents=True)
    (root / "models" / "baseline_model").mkdir(parents=True)
    (root / "LICENSE.txt").write_text("Genentech Non-Commercial License\n", encoding="utf-8")

    # Minimal 3-locus adjacency and schema matching upstream structure.
    dr_adj = [[0, 1], [1, 2], [2, 3], [3, 4], [4, 5], [5, 6], [6, 7], [7, 8], [8, 9]]
    dp_adj = [[0, 1], [1, 2], [2, 3], [3, 4], [4, 5], [5, 6], [6, 7], [7, 8], [8, 9]]
    dq_adj = [[0, 1], [1, 2], [2, 3], [3, 4], [4, 5], [5, 6], [6, 7], [7, 8], [8, 9]]
    cfg = {
        "mhc_adj": [dr_adj, dp_adj, dq_adj],
        "mhc_lens": [10, 10, 10],
        "dataloader_options": {
            "csv_to_df": {
                "schema_options": [
                    [0, 1, 2, 3, 4],
                    [0, 1, 2, 3, 4],
                    [0, 1, 2, 3, 4],
                    [0, 1, 2, 3, 4],
                    [0, 1, 2, 3, 4],
                    [0, 1, 2, 3, 4],
                    10,
                    "normal",
                    0,
                ]
            }
        },
        "model_hyper_opts": {
            "batch_size": 8,
            "node_feat_size": 8,
            "graph_feat_size": 16,
            "edge_feat_size": 3,
            "gnn_layers": 2,
            "gnn_dropout": 0.0,
            "timesteps": 2,
            "rnn_dropout": 0.0,
            "classifier_dropout": 0.0,
            "bc_pad": 0,
            "readout": "recurrent",
            "posenc": 1,
        },
    }
    (root / "models" / "baseline_model" / "json_input.json").write_text(
        json.dumps(cfg), encoding="utf-8"
    )
    seq229 = "ACDEFGHIKLMNPQRSTVWY" * 12
    seq232 = "VWYACDEFGHIKLMNPQRST" * 12
    (root / "gpmhc" / "mhc_seq_df.csv").write_text(
        ",id,allele,mhc_class,mhc_chain,gene,pseudo_sequence,full_sequence,flag_pseudo_sequence,flag_full_sequence,species\n"
        f"0,1,DRA*01:01,II,alpha,DRA,ACDEFGHIKL,{seq229[:229]},0,0,Homo sapiens\n"
        f"1,2,DRB1*01:01,II,beta,DRB1,ACDEFGHIKL,{seq229[:237]},0,0,Homo sapiens\n"
        f"2,3,DPA1*01:03,II,alpha,DPA1,ACDEFGHIKL,{seq229[:229]},0,0,Homo sapiens\n"
        f"3,4,DPB1*04:01,II,beta,DPB1,ACDEFGHIKL,{seq229[:229]},0,0,Homo sapiens\n"
        f"4,5,DQA1*01:02,II,alpha,DQA1,ACDEFGHIKL,{seq232[:232]},0,0,Homo sapiens\n"
        f"5,6,DQB1*06:02,II,beta,DQB1,ACDEFGHIKL,{seq232[:237]},0,0,Homo sapiens\n",
        encoding="utf-8",
    )
    torch.manual_seed(123)
    model = _create_attentivefp_module(torch, cfg["model_hyper_opts"])
    torch.save(
        {"model": model.state_dict(), "opt": {}},
        root / "models" / "baseline_model" / "model_final.pth",
    )
    return root


def test_normalize_graph_pmhc_allele():
    assert normalize_graph_pmhc_allele("HLA-DRB1*01:01") == (
        "HLA-DRB1*01:01", 0, ("DRA*01:01",), ("DRB1*01:01",)
    )
    assert normalize_graph_pmhc_allele("HLA-DRA*01:01/DRB1*15:01") == (
        "HLA-DRA*01:01/DRB1*15:01", 0, ("DRA*01:01",), ("DRB1*15:01",)
    )
    assert normalize_graph_pmhc_allele("HLA-DPA1*01:03-DPB1*04:01") == (
        "HLA-DPA1*01:03/DPB1*04:01", 1, ("DPA1*01:03",), ("DPB1*04:01",)
    )
    assert normalize_graph_pmhc_allele("HLA-DQA1*01:02-DQB1*06:02") == (
        "HLA-DQA1*01:02/DQB1*06:02", 2, ("DQA1*01:02",), ("DQB1*06:02",)
    )
    with pytest.raises(UnsupportedAllele):
        normalize_graph_pmhc_allele("HLA-A*02:01")
    with pytest.raises(UnsupportedAllele):
        normalize_graph_pmhc_allele("H2-IAb")
    with pytest.raises(UnsupportedAllele):
        normalize_graph_pmhc_allele("HLA-DPB1*04:01")


def test_format_graph_pmhc_flanks():
    assert format_graph_pmhc_flanks("", "") == ("$", "$")
    assert format_graph_pmhc_flanks("  acdefgh ", " klmnpqr ") == ("DEFGH", "KLMNP")
    assert format_graph_pmhc_flanks("A", "G") == ("A", "G")
    with pytest.raises(UnsupportedResidueError):
        format_graph_pmhc_flanks("AC*EF", "KLMNP", peptide="PKYVKQNTLKLAT")
    with pytest.raises(UnsupportedResidueError):
        format_graph_pmhc_flanks("ACDEF", "KLM1P", peptide="PKYVKQNTLKLAT")


def test_build_core_edges_counts_and_types():
    adj = [[[0, 1]] * 9, [[0]] * 9, [[0]] * 9]
    u, v, edges = _build_core_edges(adj, [10, 10, 10], 13, 5, 5, 0, 2)
    assert len(u) == len(v) == len(edges)
    # Every edge is bidirectional and valid within total node count 5+13+5+10=33
    assert max(u) < 33 and max(v) < 33
    assert [0.0, 1.0, 0.0] in edges
    assert [1.0, 0.0, 0.0] in edges
    assert [0.0, 0.0, 1.0] in edges


def test_strict_unpickler_rejects_disallowed_globals():
    bad_payload = pickle.dumps(Path("/tmp/example"))
    with pytest.raises(pickle.UnpicklingError, match="Disallowed pickle global"):
        _StrictPickleModule.Unpickler(
            __import__("io").BytesIO(bad_payload)
        ).load()


def test_graph_pmhc_synthetic_end_to_end(tmp_path):
    home = _make_fake_graph_pmhc_home(tmp_path)
    tbl = build_allele_rank_table([0.1, 0.3, 0.5, 0.7, 0.9])
    cal = RankCalibrator(
        model_name="graph_pmhc",
        rank_grid=tbl.rank_grid,
        alleles={"HLA-DRB1*01:01": tbl},
        source="test",
    )
    pred = GraphPMHC(
        alleles=[
            "HLA-DRB1*01:01",
            "HLA-DPA1*01:03-DPB1*04:01",
            "HLA-DQA1*01:02-DQB1*06:02",
            "HLA-DRB1*01:01",
        ],
        graph_pmhc_path=home,
        rank_calibrator=cal,
    )
    assert pred.alleles == [
        "HLA-DRB1*01:01",
        "HLA-DPA1*01:03/DPB1*04:01",
        "HLA-DQA1*01:02/DQB1*06:02",
    ]
    assert set(pred.kind_support()) == {Kind.pMHC_presentation}

    detailed = pred.predict_detailed(
        ["PKYVKQNTLKLAT", "PKYVKQNTLKLAT"],
        n_flanks=["GACPK", "GACPK"],
        c_flanks=["GMRNV", "GMRNV"],
    )
    assert isinstance(detailed, GraphPMHCResult)
    assert len(detailed.predictions) == 2
    assert len(detailed.predictions[0].preds) == 3
    p0 = detailed.predictions[0].preds[0]
    assert p0.kind == Kind.pMHC_presentation
    assert 0.0 < p0.score < 1.0
    assert p0.percentile_rank is not None and 0.0 <= p0.percentile_rank <= 100.0
    assert len(detailed.table["binding_core"].iloc[0]) == 9
    assert pred.last_qc is detailed.table

    # Protein scan extracts 5-aa flanks and preserves zero-window proteins.
    by_prot = pred.predict_proteins(
        {"P1": "AAAAAPKYVKQNTLKLATGGGG", "SHORT": "SHORT"},
        peptide_lengths=[13],
    )
    assert by_prot["SHORT"] == []
    assert len(by_prot["P1"]) == 10
    assert by_prot["P1"][5].preds[0].offset == 5
    assert by_prot["P1"][5].preds[0].source_sequence_name == "P1"

    # Validation errors.
    with pytest.raises(ValueError, match="9–30"):
        pred.predict(["SHORTPEP"])
    with pytest.raises(ValueError, match="9–30"):
        pred.predict(["A" * 31])
    with pytest.raises(UnsupportedResidueError):
        pred.predict(["PKYVKQNTLKLAX"])


def test_graph_pmhc_cli_and_license_gated_artifact(tmp_path):
    assert resolve_predictor("graph-pmhc")._resolve() is GraphPMHC
    parsed = make_mhc_arg_parser().parse_args([
        "--mhc-predictor", "graph-pmhc",
        "--mhc-alleles", "HLA-DRB1*01:01",
    ])
    assert parsed.mhc_predictor == [["graph-pmhc"]]

    status = artifact_status("graph-pmhc", data_dir=tmp_path)
    assert status.name == "graph-pmhc"
    assert status.fetchable is True
    with pytest.raises(RuntimeError, match="--accept-license"):
        fetch("graph-pmhc", data_dir=tmp_path)


def test_graph_pmhc_live_smoke():
    """Run live inference when Graph-pMHC weights are locally installed."""
    status = artifact_status("graph-pmhc")
    if status.status != "ready":
        pytest.skip("graph-pmhc snapshot not fetched locally")
    pred = GraphPMHC(alleles=["HLA-DRB1*01:01", "HLA-DRB1*15:01"], device="cpu")
    res = pred.predict_detailed(
        ["PKYVKQNTLKLAT", "GGGGGGGGGGGGGGG"],
        n_flanks=["GACPK", "GGGGG"],
        c_flanks=["GMRNV", "GGGGG"],
    )
    ha_dr1 = res.table[
        (res.table["peptide"] == "PKYVKQNTLKLAT")
        & (res.table["allele"] == "HLA-DRB1*01:01")
    ].iloc[0]
    ha_dr15 = res.table[
        (res.table["peptide"] == "PKYVKQNTLKLAT")
        & (res.table["allele"] == "HLA-DRB1*15:01")
    ].iloc[0]
    poly_g = res.table[
        (res.table["peptide"] == "GGGGGGGGGGGGGGG")
        & (res.table["allele"] == "HLA-DRB1*01:01")
    ].iloc[0]
    assert ha_dr1["binding_core"] == "YVKQNTLKL"
    assert ha_dr1["probability"] > ha_dr15["probability"]
    assert ha_dr1["probability"] > 10.0 * poly_g["probability"]
    assert math.isfinite(ha_dr1["logit"])
