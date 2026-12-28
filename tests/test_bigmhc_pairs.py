import sys
from types import SimpleNamespace
import warnings

import pytest
import torch

from mhctools.bigmhc import (
    BigMHC,
    _BigMHCPairDataset,
    _import_bigmhc_modules,
    encode_bigmhc_peptides,
)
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
    def __init__(self, offset, seen_batches=None):
        super().__init__()
        self.bias = torch.nn.Parameter(torch.tensor(float(offset)))
        self.seen_batches = seen_batches

    def forward(self, mhc, pep):
        if self.seen_batches is not None:
            self.seen_batches.append((tuple(mhc.shape), tuple(pep.shape)))
        logits = mhc[:, 0].to(self.bias.dtype) + pep[:, 0].to(self.bias.dtype) + self.bias
        return logits, None


def _make_stub_bigmhc(mode="el", max_batch_size=4096):
    captured = {"mhc_queries": [], "pep_queries": [], "seen_batches": []}

    class _StubMHCEncoder:
        def __getitem__(self, allele):
            captured["mhc_queries"].append(allele)
            code = 1 if "A*02:01" in allele else 2
            return torch.tensor([code], dtype=torch.int8)

    def _stub_encpep(pep):
        captured["pep_queries"].append(pep)
        return torch.full((len(pep),), len(pep), dtype=torch.int8)

    predictor = BigMHC.__new__(BigMHC)
    predictor.alleles = ["HLA-A*02:01"]
    predictor.mode = mode
    predictor.bigmhc_dir = "/stub/bigmhc"
    predictor.device = "cpu"
    predictor.max_batch_size = max_batch_size
    predictor._mhcenc = _StubMHCEncoder()
    predictor._models = [
        _StubBigMHCModel(0.0, seen_batches=captured["seen_batches"]),
        _StubBigMHCModel(1.0),
    ]
    predictor._modules = (
        None,
        None,
        SimpleNamespace(dummy=_stub_encpep),
    )
    return predictor, captured


def test_predict_raw_batches_by_length_and_restores_row_order_without_warnings():
    """BigMHC._predict_raw batches by ascending length without pandas (#615)."""
    predictor, captured = _make_stub_bigmhc(mode="el", max_batch_size=2)
    peptides = [
        "YLQPRTFLLK",  # 10 (row 0)
        "siinfekl",    # 8  (row 1)
        "GILGFVFTL",   # 9  (row 2)
        "SIINFEKL",    # 8  (row 3, duplicate)
        "AAAAAAAA",    # 8  (row 4, spills into 2nd len-8 batch)
        "NLVPMVATV",   # 9  (row 5)
    ]
    alleles = [
        "HLA-A*02:01",
        "HLA-B*07:02",
        "HLA-A*02:01",
        "HLA-A*02:01",
        "HLA-B*07:02",
        "HLA-B*07:02",
    ]

    with warnings.catch_warnings():
        warnings.simplefilter("error")
        scores = predictor._predict_raw(peptides, alleles)

    # Ascending length batches split at max_batch_size=2:
    # len 8 -> 2 rows, len 8 -> 1 row, len 9 -> 2 rows, len 10 -> 1 row
    assert captured["seen_batches"] == [
        ((2, 1), (2, 8)),
        ((1, 1), (1, 8)),
        ((2, 1), (2, 9)),
        ((1, 1), (1, 10)),
    ]
    assert captured["pep_queries"] == [
        "SIINFEKL", "SIINFEKL", "AAAAAAAA",
        "GILGFVFTL", "NLVPMVATV",
        "YLQPRTFLLK",
    ]
    assert captured["mhc_queries"] == [
        "HLA-B*07:02", "HLA-A*02:01", "HLA-B*07:02",
        "HLA-A*02:01", "HLA-B*07:02",
        "HLA-A*02:01",
    ]

    expected = []
    for pep, allele in zip(peptides, alleles):
        code = 1.0 if "A*02:01" in allele else 2.0
        base = code + float(len(pep))
        expected.append(float(torch.mean(torch.stack([
            torch.sigmoid(torch.tensor(base)),
            torch.sigmoid(torch.tensor(base + 1.0)),
        ]))))
    assert scores == pytest.approx(expected, rel=1e-6)


def test_predict_raw_handles_empty_input_and_validates_dataset_args():
    predictor, _ = _make_stub_bigmhc(mode="im")
    assert predictor._predict_raw([], []) == []

    with pytest.raises(ValueError, match="max_batch_size"):
        _BigMHCPairDataset(["SIINFEKL"], ["HLA-A*02:01"], {}, lambda s: s, 0)

    with pytest.raises(ValueError, match="peptides length 1 != alleles length 2"):
        _BigMHCPairDataset(
            ["SIINFEKL"], ["HLA-A*02:01", "HLA-B*07:02"], {}, lambda s: s, 4)


def test_import_bigmhc_modules_skips_upstream_dataset_module(tmp_path):
    """_import_bigmhc_modules does not import upstream bigmhc/src/dataset.py (#615)."""
    src_dir = tmp_path / "src"
    src_dir.mkdir()
    (src_dir / "bigmhc.py").write_text("MARKER = 'bigmhc'\n")
    (src_dir / "mhcenc.py").write_text("MARKER = 'mhcenc'\n")
    (src_dir / "encseq.py").write_text("MARKER = 'encseq'\n")
    (src_dir / "dataset.py").write_text(
        "raise AssertionError('upstream dataset.py must not be imported')\n"
    )

    module_names = ("bigmhc", "mhcenc", "encseq", "dataset")
    saved = {name: sys.modules.pop(name, None) for name in module_names}
    try:
        bigmhc_mod, mhcenc_mod, encseq_mod = _import_bigmhc_modules(str(tmp_path))
        assert bigmhc_mod.MARKER == "bigmhc"
        assert mhcenc_mod.MARKER == "mhcenc"
        assert encseq_mod.MARKER == "encseq"
        assert "dataset" not in sys.modules
    finally:
        for name, mod in saved.items():
            if mod is None:
                sys.modules.pop(name, None)
            else:
                sys.modules[name] = mod


def _reference_encseq_dummy(seq: str) -> torch.Tensor:
    order = "ACDEFGHIKLMNPQRSTVWY"
    res = torch.zeros(20 * len(seq), dtype=torch.int8)
    for pos, ch in enumerate(seq.upper()):
        idx = order.find(ch)
        if idx >= 0:
            res[20 * pos + idx] = 1
    return res


def test_encode_bigmhc_peptides_matches_reference_encoding():
    peptides = [
        "ACDEFGHIKLMNPQRSTVWY",
        "acdefghiklmnpqrstvwy",
        "SIINFEKLXUO*12345678",
        "GILGFVFTL\u00e9NLVPMVATVK",
    ]
    actual = encode_bigmhc_peptides(peptides)
    expected = torch.stack([_reference_encseq_dummy(p) for p in peptides])
    assert actual.dtype == torch.int8
    assert actual.shape == (4, 20 * 20)
    assert torch.equal(actual, expected)

    assert encode_bigmhc_peptides([]).shape == (0, 0)
    assert encode_bigmhc_peptides(["", ""]).shape == (2, 0)
    with pytest.raises(ValueError, match="same length"):
        encode_bigmhc_peptides(["SIINFEKL", "GILGFVFTL"])


def test_bigmhc_vectorized_fast_path_caches_unique_alleles_and_matches_scores():
    mhc_queries = []

    class _CountingMHCEncoder:
        def __getitem__(self, allele):
            mhc_queries.append(allele)
            code = 1 if "A*02:01" in allele else 2
            return torch.tensor([code, code + 1], dtype=torch.int8)

    seen_batches = []
    predictor = BigMHC.__new__(BigMHC)
    predictor.alleles = ["HLA-A*02:01", "HLA-B*07:02"]
    predictor.mode = "el"
    predictor.bigmhc_dir = "/stub/bigmhc"
    predictor.device = "cpu"
    predictor.max_batch_size = 2
    predictor._mhcenc = _CountingMHCEncoder()
    predictor._models = [
        _StubBigMHCModel(0.0, seen_batches=seen_batches),
        _StubBigMHCModel(1.0),
    ]
    # Passing encseq_mod=None selects the vectorized LUT + allele-bank fast path.
    predictor._modules = (None, None, None)

    peptides = [
        "YLQPRTFLLK",  # 10 (row 0, starts with Y -> bit 19, bit 0 is 0)
        "siinfekl",    # 8  (row 1, starts with S -> bit 0 is 0)
        "AAAAAAAA",    # 8  (row 2, starts with A -> bit 0 is 1)
        "AACDEFGH",    # 8  (row 3, starts with A -> bit 0 is 1)
        "GILGFVFTL",   # 9  (row 4, starts with G -> bit 0 is 0)
    ]
    alleles = [
        "HLA-A*02:01",
        "HLA-B*07:02",
        "HLA-A*02:01",
        "HLA-B*07:02",
        "HLA-A*02:01",
    ]
    scores = predictor._predict_raw(peptides, alleles)

    # Each unique allele is queried from mhcenc exactly once (2 total, not 5).
    assert mhc_queries == ["HLA-A*02:01", "HLA-B*07:02"]
    assert seen_batches == [
        ((2, 2), (2, 160)),
        ((1, 2), (1, 160)),
        ((1, 2), (1, 180)),
        ((1, 2), (1, 200)),
    ]
    expected = []
    for pep, allele in zip(peptides, alleles):
        code = 1.0 if "A*02:01" in allele else 2.0
        pep0 = 1.0 if pep[0].upper() == "A" else 0.0
        base = code + pep0
        expected.append(float(torch.mean(torch.stack([
            torch.sigmoid(torch.tensor(base)),
            torch.sigmoid(torch.tensor(base + 1.0)),
        ]))))
    assert scores == pytest.approx(expected, rel=1e-6)
