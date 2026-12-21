"""CPU regression controls from the authors' direct, pinned inference entry points."""

from pathlib import Path

import pytest

from mhctools import HLAIIPred, MHCPrime, PREpiBind, artifact_status

pytestmark = pytest.mark.requires_external_tool

CLASS_II = ["PVSKMRMATPLLMQA", "MRMATPLLMQALPMG"]
DR = "HLA-DRB1*01:01"


def require_installation(name):
    status = artifact_status(name)
    if not status.software_version:
        pytest.skip(status.detail)


def test_mhcprime_native_scores_singleton_and_final_batch():
    require_installation("mhcprime")
    predictor = MHCPrime("HLA-A*02:01")
    first, second = predictor.predict(["AAGIGILTV", "SLLMWITQC"])
    status = artifact_status("mhcprime")
    assert first.preds[0].software_version == status.software_version
    assert first.preds[0].weights_version == status.weights_version
    assert first.preds[0].weights_sha256 == status.weights_sha256
    assert first.preds[0].score == pytest.approx(-86.081879, abs=0.001)
    assert second.preds[0].score == pytest.approx(-72.456970, abs=0.001)
    assert first.preds[0].percentile_rank == pytest.approx(100 - 96.014656, abs=0.001)
    [single] = predictor.predict("AAGIGILTV")
    assert single.preds[0].score == pytest.approx(first.preds[0].score, abs=0.001)

    # Regression for #793. The last row of a batch of 257 is also a singleton.
    peptides = (Path(__file__).parent / "data/osteosarc/inputs/class_i.txt").read_text().splitlines()
    alleles = ["A0101", "A0201", "A0202", "A0203", "A0206", "A0301", "A1101", "A2402",
               "A2601", "A3101", "A3201", "B0702", "B0801", "B1501", "B3501", "B4402"]
    pairs = [(p, a) for p in peptides[:16] for a in alleles]
    result = predictor.predict_pairs(pairs + [("AAGIGILTV", "HLA-A*02:01")])
    assert len(result) == 257
    assert result[-1].preds[0].score == pytest.approx(first.preds[0].score, abs=0.001)


def test_hlaiipred_mean_of_released_models():
    require_installation("hlaiipred")
    rows = HLAIIPred(DR).predict(CLASS_II)
    assert [row.preds[0].score for row in rows] == pytest.approx([0.27182943, 0.10031638], abs=1e-5)


def test_prepibind_author_cpu_inference_for_all_research_heads():
    require_installation("prepibind")
    for mode, scores in {
        "qualitative": [0.88927253, 0.99852466],
        "ms": [0.99767968, 0.99919002],
        "ic50_500": [0.97404569, 0.93036120],
        "ic50_1000": [0.98922949, 0.92146890],
    }.items():
        rows = PREpiBind(DR, mode=mode).predict(CLASS_II)
        assert [row.preds[0].score for row in rows] == pytest.approx(scores, abs=1e-5)
