from types import SimpleNamespace
import warnings

import pytest
import torch

from mhctools.bigmhc import BigMHC
from mhctools.pred import COLUMNS, Kind, PeptideResult


class _FakeBigMHC(BigMHC):
    def __init__(self, alleles=("HLA-A*02:01",), mode="im"):
        self.alleles = list(alleles)
        self.mode = mode
        self.calls = []

    def _predict_raw(self, peptides, alleles):
        self.calls.append((list(peptides), list(alleles)))
        return [i / 10.0 for i in range(len(peptides))]


def test_predict_pairs_scores_parallel_peptide_allele_rows():
    predictor = _FakeBigMHC(mode="im")

    results = predictor.predict_pairs(
        ["siinfekl", "GILGFVFTL"],
        ["HLA-B*07:02", "HLA-A*02:01"])

    assert predictor.calls == [(
        ["SIINFEKL", "GILGFVFTL"],
        ["HLA-B*07:02", "HLA-A*02:01"],
    )]
    assert len(results) == 2
    assert all(isinstance(result, PeptideResult) for result in results)
    assert [result.preds[0].peptide for result in results] == [
        "SIINFEKL", "GILGFVFTL"]
    assert [result.preds[0].allele for result in results] == [
        "HLA-B*07:02", "HLA-A*02:01"]
    assert [result.preds[0].score for result in results] == [0.0, 0.1]
    assert results[0].preds[0].kind == Kind.immunogenicity
    assert results[0].preds[0].predictor_name == "bigmhc_im"


def test_predict_pairs_accepts_pair_iterable():
    predictor = _FakeBigMHC(mode="el")

    results = predictor.predict_pairs([
        ("SIINFEKL", "HLA-B*07:02"),
        ("GILGFVFTL", "HLA-A*02:01"),
    ])

    assert predictor.calls == [(
        ["SIINFEKL", "GILGFVFTL"],
        ["HLA-B*07:02", "HLA-A*02:01"],
    )]
    assert results[0].preds[0].kind == Kind.pMHC_presentation
    assert results[0].preds[0].predictor_name == "bigmhc_el"


def test_predict_pairs_rejects_length_mismatch():
    predictor = _FakeBigMHC()

    with pytest.raises(ValueError) as e:
        predictor.predict_pairs(["SIINFEKL"], ["HLA-A*02:01", "HLA-B*07:02"])

    assert "peptides length 1 != alleles length 2" in str(e.value)
    assert predictor.calls == []


def test_predict_uses_pairs_for_existing_cross_product_api():
    predictor = _FakeBigMHC(
        alleles=["HLA-A*02:01", "HLA-B*07:02"],
        mode="el")

    results = predictor.predict(["siinfekl", "GILGFVFTL"])

    assert predictor.calls == [(
        ["SIINFEKL", "SIINFEKL", "GILGFVFTL", "GILGFVFTL"],
        ["HLA-A*02:01", "HLA-B*07:02", "HLA-A*02:01", "HLA-B*07:02"],
    )]
    assert len(results) == 2
    assert [pred.allele for pred in results[0].preds] == [
        "HLA-A*02:01", "HLA-B*07:02"]
    assert [pred.score for pred in results[0].preds] == [0.0, 0.1]
    assert [pred.allele for pred in results[1].preds] == [
        "HLA-A*02:01", "HLA-B*07:02"]
    assert [pred.score for pred in results[1].preds] == [0.2, 0.3]


def test_predict_pairs_dataframe_is_one_row_per_pair():
    predictor = _FakeBigMHC(mode="im")

    df = predictor.predict_pairs_dataframe(
        ["SIINFEKL", "GILGFVFTL"],
        ["HLA-A*02:01", "HLA-B*07:02"],
        sample_name="sample-1")

    assert list(df.columns) == list(COLUMNS)
    assert len(df) == 2
    assert df["sample_name"].tolist() == ["sample-1", "sample-1"]
    assert df["peptide"].tolist() == ["SIINFEKL", "GILGFVFTL"]
    assert df["allele"].tolist() == ["HLA-A*02:01", "HLA-B*07:02"]


class _StubBigMHCModel(torch.nn.Module):
    def __init__(self, offset):
        super().__init__()
        self.bias = torch.nn.Parameter(torch.tensor(float(offset)))

    def forward(self, mhc, pep):
        logits = pep[:, 0].to(self.bias.dtype) + self.bias
        return logits, None


def _make_stub_bigmhc(mode="el", makebats_warning=None):
    captured = {}

    class _StubDataset:
        def __init__(self, pmhcs, mhcenc):
            captured["pmhcs"] = pmhcs.copy()
            captured["mhcenc"] = mhcenc
            self.df = pmhcs.copy()
            self._batches = []

        def makebats(self, max_batch_size):
            captured["max_batch_size"] = max_batch_size
            if makebats_warning is not None:
                warnings.warn(makebats_warning, FutureWarning)
            self.df = self.df.reset_index(drop=True)
            # Group by peptide length in reverse order to exercise sort_index()
            # restoration of original row order across multiple batches.
            self._batches = [
                list(grp.index)
                for _, grp in sorted(
                    self.df.groupby("len"), key=lambda item: -item[0])
            ]

        def __len__(self):
            return len(self._batches)

        def __getitem__(self, idx):
            return self.getbat(idx=idx, enc=True)

        def getbat(self, idx, enc):
            bat = self.df.iloc[self._batches[idx]].copy()
            if not enc:
                return bat
            mhc = torch.zeros((len(bat), 1), dtype=torch.float32)
            pep = torch.tensor(
                [[float(v)] for v in bat["len"].tolist()],
                dtype=torch.float32)
            return SimpleNamespace(mhc=mhc, pep=pep)

    predictor = BigMHC.__new__(BigMHC)
    predictor.alleles = ["HLA-A*02:01"]
    predictor.mode = mode
    predictor.bigmhc_dir = "/stub/bigmhc"
    predictor.device = "cpu"
    predictor.max_batch_size = 4096
    predictor._mhcenc = object()
    predictor._models = [_StubBigMHCModel(0.0), _StubBigMHCModel(1.0)]
    predictor._modules = (
        None,
        None,
        SimpleNamespace(Dataset=_StubDataset),
        SimpleNamespace(mhcuid=lambda allele: allele.replace("*", "").replace(":", "")),
        None,
    )
    return predictor, captured


def test_predict_raw_builds_dataframe_without_pandas_deprecations():
    """BigMHC._predict_raw must emit zero pandas deprecation warnings (#615)."""
    predictor, captured = _make_stub_bigmhc(mode="el")
    peptides = ["siinfekl", "GILGFVFTL", "YLQPRTFLLK"]
    alleles = ["HLA-A*02:01", "HLA-B*07:02", "HLA-A*02:01"]

    with warnings.catch_warnings():
        warnings.simplefilter("error")
        scores = predictor._predict_raw(peptides, alleles)

    pmhcs = captured["pmhcs"]
    assert pmhcs.index.name == "uid"
    assert list(pmhcs.index) == [
        "HLA-A0201_SIINFEKL",
        "HLA-B0702_GILGFVFTL",
        "HLA-A0201_YLQPRTFLLK",
    ]
    assert list(pmhcs.columns) == ["mhc", "pep", "tgt", "len"]
    assert pmhcs["pep"].tolist() == ["SIINFEKL", "GILGFVFTL", "YLQPRTFLLK"]
    assert str(pmhcs["mhc"].dtype) == "string"
    assert str(pmhcs["pep"].dtype) == "string"
    assert str(pmhcs["tgt"].dtype) == "float32"
    assert str(pmhcs["len"].dtype) == "int8"

    expected = [
        float(torch.mean(torch.stack([
            torch.sigmoid(torch.tensor(float(length))),
            torch.sigmoid(torch.tensor(float(length) + 1.0)),
        ])))
        for length in (8, 9, 10)
    ]
    assert scores == pytest.approx(expected, rel=1e-6)


def test_predict_raw_preserves_upstream_dataset_warnings():
    """Upstream BigMHC Dataset warnings stay visible rather than silenced (#615)."""
    predictor, _ = _make_stub_bigmhc(
        mode="im",
        makebats_warning="upstream dataset reset_index deprecation")

    with pytest.warns(FutureWarning, match="upstream dataset reset_index deprecation"):
        scores = predictor._predict_raw(["SIINFEKL"], ["HLA-A*02:01"])

    assert len(scores) == 1
    assert 0.0 <= scores[0] <= 1.0
