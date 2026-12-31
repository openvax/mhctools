"""Exercise predictor, Panel, table and CLI paths without downloading weights."""

import pandas as pd
import pytest

from mhctools import (
    HLAIIPred, MHCPrime, PREpiBind, Panel, UnsupportedAllele, UnsupportedResidueError,
    annotate_table, filter_supported_alleles,
)
from mhctools.cli.script import parse_args, run_predictor
from mhctools.pred import Kind

DR = "HLA-DRB1*01:01"
DQ = "HLA-DQA1*05:01/DQB1*02:01"
CLIP = "PVSKMRMATPLLMQA"
A2 = "HLA-A*02:01"


@pytest.fixture
def calls(monkeypatch, tmp_path):
    monkeypatch.setenv("MHCTOOLS_DATA_DIR", str(tmp_path))
    calls = []

    def score(status, pairs, checkpoint, **kwargs):
        calls.append((status.name, pairs, checkpoint))
        if status.name == "mhcprime":
            return [(-86.08, 3.985)] * len(pairs)
        return [(0.25 * (i + 1), None) for i in range(len(pairs))]

    monkeypatch.setattr("mhctools.checkpoint_models.run_checkpoint", score)
    return calls


def test_hlaiipred_validates_both_chains_before_dispatch(hlaiipred_catalog, calls, monkeypatch):
    missing = ["HLA-DRA*01:01/HLA-DRB1*01:07", "DRB1*16:16", "HLA-DRB4*01:04",
               "HLA-DQA1*01:02/DQB1*02:01"]
    good, bad = filter_supported_alleles("hlaiipred", [DR, *missing, DQ])
    assert good == [DR, DQ]
    assert [a for a, _ in bad] == missing
    with pytest.raises(UnsupportedAllele) as error:
        HLAIIPred([DR, *missing])
    assert all(a in str(error.value) for a in missing)

    # Explicit pairs can introduce alleles outside the constructor panel.
    monkeypatch.setenv("MHCTOOLS_DATA_DIR", str(hlaiipred_catalog / "empty"))
    with pytest.raises(FileNotFoundError, match="fetch hlaiipred --runtime"):
        HLAIIPred(DR)
    predictor = HLAIIPred(DR, data_dir=hlaiipred_catalog)
    with pytest.raises(UnsupportedAllele, match="16:16"):
        predictor.predict_pairs_dataframe([CLIP, CLIP], [DR, missing[1]])
    assert not calls


def test_unique_native_pairs_preserve_requested_identity_and_row_order(calls, hlaiipred_catalog):
    predictor = HLAIIPred([DR, DQ])
    explicit = "HLA-DRA*01:01/DRB1*01:01"
    rows = predictor.predict_pairs([CLIP.lower(), CLIP, CLIP, CLIP], [DR, DQ, explicit, DR])
    assert calls == [("hlaiipred", [(CLIP, "DRA*01:01-DRB1*01:01"), (CLIP, "DQA1*05:01-DQB1*02:01")], "")]
    assert [row.preds[0].score for row in rows] == [0.25, 0.5, 0.25, 0.25]
    assert [row.preds[0].allele for row in rows] == [DR, DQ, explicit, DR]
    frame = predictor.predict_pairs_dataframe([(CLIP, DQ), (CLIP, DR)])
    assert frame.allele.tolist() == [DQ, DR]
    assert predictor.predict([]) == []
    with pytest.raises(ValueError, match="length"):
        predictor.predict_pairs([CLIP, CLIP], [DR])


@pytest.mark.parametrize("factory,peptide,kind", [
    (lambda: MHCPrime(A2), "AAGIGILTV", Kind.pMHC_presentation),
    (lambda: HLAIIPred([DR, DQ]), CLIP, Kind.pMHC_presentation),
    (lambda: PREpiBind([DR, DQ]), CLIP, Kind.pMHC_affinity),
    (lambda: PREpiBind(DR, mode="ms"), CLIP, Kind.pMHC_presentation),
])
def test_panel_preserves_native_output_and_alleles(factory, peptide, kind, calls, hlaiipred_catalog):
    model = factory()
    inputs = [peptide, peptide]
    expected = model.predict(inputs)
    actual = Panel([model]).predict(inputs)
    assert [row.preds for row in actual] == [row.preds for row in expected]
    assert [p.allele for p in actual[0].preds] == model.alleles
    assert all(p.kind == kind and p.value is None for p in actual[0].preds)
    if isinstance(model, PREpiBind) and len(model.alleles) > 1:
        assert calls[0][1][1] == (CLIP, "HLA-DQB1*02:01_HLA-DQA1*05:01")


@pytest.mark.parametrize("name,mode", [
    ("prepibind", "qualitative"), ("prepibind-ms", "ms"),
    ("prepibind-ic50-500", "ic50_500"), ("prepibind-ic50-1000", "ic50_1000"),
])
def test_prepibind_cli_selects_checkpoint_and_annotation_uses_score(name, mode, calls):
    args = parse_args(["--predictor", name, "--mhc-alleles", DR, "--sequence", CLIP])
    [row] = run_predictor(args)
    assert row.prediction_method_name == name
    assert row.score == 0.25 and row.affinity is None
    assert calls[0][2].startswith("prepibind_" + mode + "_")
    table = annotate_table(pd.DataFrame({"peptide": [CLIP]}), [PREpiBind(DR, mode=mode)])
    assert table.iloc[0, -1] == 0.25
    assert "affinity" not in table.columns[-1]


def test_mhcprime_cli_preserves_raw_score_and_rank(calls):
    args = parse_args(["--predictor", "mhcprime", "--mhc-alleles", A2, "--sequence", "AAGIGILTV"])
    [row] = run_predictor(args)
    assert calls == [("mhcprime", [("AAGIGILTV", "A0201")], "")]
    assert row.score == -86.08 and row.percentile_rank == 3.985


def test_invalid_inputs_fail_before_runtime(calls):
    for cls, name in [(MHCPrime, "unknown"), (MHCPrime, DR), (HLAIIPred, A2), (PREpiBind, "DQB1*02:01"),
                      (MHCPrime, "HLA-A*02:01:01"), (MHCPrime, "H-2-Kb")]:
        with pytest.raises(ValueError):
            cls(name)
    with pytest.raises(ValueError, match="mode"):
        PREpiBind(DR, mode="ic50")
    with pytest.raises(ValueError, match="15"):
        PREpiBind(DR).predict(CLIP[:-1])
    with pytest.raises(UnsupportedResidueError, match="X"):
        MHCPrime(A2).predict("AAGIGILTX")
    assert not calls
