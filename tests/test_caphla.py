# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.

from tests.snapshot_fixtures import populate_snapshot
import csv
from pathlib import Path

import pandas as pd
import pytest

from mhctools.artifacts import resolve_artifact_path
from mhctools.caphla import (
    CAPHLA_REVISION,
    CapHLA,
    CapHLA_BA,
    CapHLA_EL,
    _affinity_nm,
    normalize_caphla_allele,
)
from mhctools.pred import COLUMNS, Kind


def test_artifact_revision_matches_wrapper():
    from mhctools.artifacts import _SNAPSHOTS
    assert _SNAPSHOTS["caphla"].revision == CAPHLA_REVISION


@pytest.fixture
def caphla_home(tmp_path):
    populate_snapshot(tmp_path, "caphla")
    for filename in ("BA_model.py", "EL_model.py"):
        (tmp_path / filename).touch()
    with (tmp_path / "HLA_library.csv").open("w", newline="") as output:
        writer = csv.writer(output)
        writer.writerow(("Allele Name", "MHC pseudo-seq"))
        writer.writerow(("HLA-A*02:01", "A" * 34))
        writer.writerow(("HLA-DRB1*15:01", "D" * 34))
        writer.writerow(("HLA-DPA1*01:03/DPB1*04:01", "P" * 34))
        writer.writerow(("HLA-A*30:14L", "L" * 34))
        writer.writerow(("HLA-DRB5*01:08N", "N" * 34))
        writer.writerow(("H2-Db", "M" * 34))
    return tmp_path


def test_allele_normalization_class_i():
    assert normalize_caphla_allele("A0201") == (
        "HLA-A*02:01", "HLA-A*02:01", "I")


def test_allele_normalization_class_ii_dr():
    assert normalize_caphla_allele("HLA-DRB1*15:01") == (
        "HLA-DRB1*15:01", "HLA-DRB1*15:01", "II")


def test_allele_normalization_class_ii_heterodimer():
    assert normalize_caphla_allele(
        "HLA-DPA1*01:03-DPB1*04:01") == (
            "HLA-DPA1*01:03/DPB1*04:01",
            "HLA-DPA1*01:03/DPB1*04:01",
            "II")


def test_allele_normalization_mouse():
    assert normalize_caphla_allele("H-2-Db") == (
        "H2-D*b", "H2-Db", "I")
    assert normalize_caphla_allele("H-2/IAb") == (
        "H2-AA*b/AB*b", "H2-IAb", "II")
    assert normalize_caphla_allele("H-2/IEk") == (
        "H2-EA*k/EB*k", "H2-IEk", "II")


def test_allele_normalization_expression_variants():
    assert normalize_caphla_allele("HLA-A*30:14L") == (
        "HLA-A*30:14L", "HLA-A*30:14L", "I")
    assert normalize_caphla_allele("HLA-DRB5*01:08N") == (
        "HLA-DRB5*01:08N", "HLA-DRB5*01:08N", "II")


def test_allele_normalization_rejects_gene_only_mouse_aliases():
    from mhctools.allele_normalization import AlleleIdentityError
    for name in ('H2-Qa1', 'H2-Qa2'):
        with pytest.raises(AlleleIdentityError, match='Gene'):
            normalize_caphla_allele(name)


def test_init_and_kind_support(caphla_home):
    predictor = CapHLA(
        ["HLA-A*02:01", "HLA-DRB1*15:01"],
        caphla_path=caphla_home)
    assert predictor.alleles == [
        "HLA-A*02:01", "HLA-DRB1*15:01"]
    assert predictor._models == {}
    assert predictor.kind_support() == {
        Kind.pMHC_presentation: {
            "mhc_dependence": "single_allele", "mhc_class": "both"},
        Kind.pMHC_affinity: {
            "mhc_dependence": "single_allele", "mhc_class": "both"},
    }


def test_mode_subclasses(caphla_home):
    el = CapHLA_EL("HLA-A*02:01", caphla_path=caphla_home)
    ba = CapHLA_BA("HLA-A*02:01", caphla_path=caphla_home)
    assert tuple(el.kind_support()) == (Kind.pMHC_presentation,)
    assert tuple(ba.kind_support()) == (Kind.pMHC_affinity,)


def test_invalid_init(caphla_home):
    with pytest.raises(ValueError, match="at least one allele"):
        CapHLA([], caphla_path=caphla_home)
    with pytest.raises(ValueError, match="mode"):
        CapHLA("HLA-A*02:01", mode="bad", caphla_path=caphla_home)
    with pytest.raises(ValueError, match="batch_size"):
        CapHLA("HLA-A*02:01", batch_size=0, caphla_path=caphla_home)
    with pytest.raises(ValueError, match="unsupported"):
        CapHLA("HLA-A*99:99", caphla_path=caphla_home)


class _FakeCapHLA(CapHLA):
    def _predict_raw(self, peptides, allele_keys):
        self.calls = (list(peptides), list(allele_keys))
        count = len(peptides)
        outputs = {}
        if self.mode in ("el", "both"):
            outputs["el"] = [0.1 + 0.1 * i for i in range(count)]
        if self.mode in ("ba", "both"):
            outputs["ba"] = [0.2 + 0.1 * i for i in range(count)]
        return outputs


def test_predict_pairs_preserves_order_duplicates_and_outputs(caphla_home):
    predictor = _FakeCapHLA("HLA-A*02:01", caphla_path=caphla_home)
    results = predictor.predict_pairs([
        ("siinfekl", "A0201"),
        ("SIINFEKL", "HLA-A*02:01"),
    ])
    assert predictor.calls == (
        ["SIINFEKL", "SIINFEKL"],
        ["HLA-A*02:01", "HLA-A*02:01"],
    )
    assert len(results) == 2
    assert [prediction.kind for prediction in results[0].preds] == [
        Kind.pMHC_presentation, Kind.pMHC_affinity]
    affinity = results[0].affinity
    assert affinity.score == pytest.approx(0.2)
    assert affinity.value == pytest.approx(_affinity_nm(0.2))
    assert affinity.percentile_rank is None
    assert affinity.predictor_version == CAPHLA_REVISION


def test_predict_cross_product(caphla_home):
    predictor = _FakeCapHLA(
        ["HLA-A*02:01", "HLA-DRB1*15:01"],
        mode="el",
        caphla_path=caphla_home)
    results = predictor.predict(["SIINFEKL", "GILGFVFTL"])
    assert len(results) == 2
    assert [prediction.allele for prediction in results[0].preds] == [
        "HLA-A*02:01", "HLA-DRB1*15:01"]
    assert predictor.calls[0] == [
        "SIINFEKL", "SIINFEKL", "GILGFVFTL", "GILGFVFTL"]


def test_empty_and_invalid_peptides(caphla_home):
    predictor = _FakeCapHLA("HLA-A*02:01", caphla_path=caphla_home)
    assert predictor.predict_pairs([]) == []
    with pytest.raises(ValueError, match="lengths 7-25"):
        predictor.predict_pairs([("SHORT", "HLA-A*02:01")])
    with pytest.raises(ValueError, match="invalid amino acid"):
        predictor.predict_pairs([("SIINFEKZ", "HLA-A*02:01")])


def test_predict_pairs_dataframe(caphla_home):
    predictor = _FakeCapHLA("HLA-A*02:01", caphla_path=caphla_home)
    dataframe = predictor.predict_pairs_dataframe(
        [("SIINFEKL", "HLA-A*02:01")], sample_name="sample")
    assert list(dataframe.columns) == list(COLUMNS)
    assert len(dataframe) == 2
    assert dataframe["sample_name"].tolist() == ["sample", "sample"]


def test_vectorized_caphla_encoding_and_allele_bank_inference(caphla_home, monkeypatch):
    """Vectorized NumPy LUT + on-device allele_bank matches scalar one-hot & runs under inference_mode."""
    torch = pytest.importorskip("torch")
    from mhctools.caphla import _AMINO_ACID_INDEX, _AMINO_ACIDS, encode_caphla_indices

    peptides = ["SIINFEKL", "GILGFVFTL", "PKYVKQNTLKLAT"]
    indices = encode_caphla_indices(peptides, 25)
    assert indices.shape == (3, 25)
    for row_idx, pep in enumerate(peptides):
        expected = [
            _AMINO_ACID_INDEX[ch] for ch in (pep + "X" * (25 - len(pep)))
        ]
        assert indices[row_idx].tolist() == expected

    observed_inference_mode = []

    class _TinyEL(torch.nn.Module):
        def forward(self, pep, mhc):
            observed_inference_mode.append(torch.is_inference_mode_enabled())
            assert pep.shape[1:] == (25, len(_AMINO_ACIDS))
            assert mhc.shape[1:] == (34, len(_AMINO_ACIDS))
            s = pep.float().sum(dim=(1, 2)) * 0.01 + mhc.float().sum(dim=(1, 2)) * 0.001
            return torch.stack([-s, s], dim=1)

    class _TinyBA(torch.nn.Module):
        def forward(self, pep, mhc):
            observed_inference_mode.append(torch.is_inference_mode_enabled())
            return (pep.float().mean(dim=(1, 2)) + mhc.float().mean(dim=(1, 2))) * 5.0

    pred = CapHLA(
        ["HLA-A*02:01", "HLA-DRB1*15:01"],
        mode="both",
        caphla_path=caphla_home,
        device="cpu",
        batch_size=2,
        precision="bf16",
    )
    assert pred.precision == "bf16"
    pred._torch = torch
    pred._models = {"el": [_TinyEL()], "ba": [_TinyBA()]}
    monkeypatch.setattr(pred, "_load_models_for_device", lambda dev: pred._models)

    results = pred.predict(peptides)
    assert len(results) == 3
    assert observed_inference_mode and all(observed_inference_mode)
    # Scores are deterministic and finite across alleles.
    for res in results:
        assert len(res.preds) == 4
        assert all(0.0 <= p.score <= 1.0 for p in res.preds)


def _installed_caphla_home():
    try:
        home = resolve_artifact_path("caphla")
    except FileNotFoundError:
        return ""
    return home if (Path(home) / "test_out.csv").is_file() else ""


CAPHLA_HOME = _installed_caphla_home()
requires_caphla = pytest.mark.skipif(
    not CAPHLA_HOME,
    reason="CapHLA not installed (run `mhctools fetch caphla`)")


@pytest.mark.requires_external_tool
@requires_caphla
def test_all_upstream_alleles_normalize_to_library_keys():
    library = pd.read_csv(Path(CAPHLA_HOME) / "HLA_library.csv")
    keys = set(library["Allele Name"])
    classes = []
    from mhctools.allele_normalization import AlleleIdentityError
    rejected = []
    for allele in library["Allele Name"]:
        try:
            _, key, mhc_class = normalize_caphla_allele(allele)
        except AlleleIdentityError:
            rejected.append(allele)
            continue
        assert key in keys
        classes.append(mhc_class)
    assert set(classes) == {"I", "II"}
    assert set(rejected) == {"H2-Qa1", "H2-Qa2"}


@pytest.mark.requires_external_tool
@requires_caphla
def test_reproduces_official_el_and_ba_fixture():
    pytest.importorskip("torch")
    inputs = pd.read_csv(Path(CAPHLA_HOME) / "test.csv", header=None)
    expected = pd.read_csv(Path(CAPHLA_HOME) / "test_out.csv")
    predictor = CapHLA(
        expected["Allele Name"].tolist(), caphla_path=CAPHLA_HOME)
    results = predictor.predict_pairs(inputs[0], inputs[1])
    presentation = [result.presentation.score for result in results]
    affinity = [result.affinity.score for result in results]
    # The wrapper and upstream CPU functions agree exactly, but float32
    # kernels differ from the published CSV by up to 3.9e-7 on Apple Silicon.
    # Keep an absolute half-part-per-million bound on these 0-1 scores.
    assert presentation == pytest.approx(
        expected["presentation_score"].tolist(), abs=5e-7)
    assert affinity == pytest.approx(
        expected["affinity_score"].tolist(), abs=5e-7)
