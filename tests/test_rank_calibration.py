# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#       http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

"""Tests for reference-proteome %Rank calibration (#915)."""

from __future__ import annotations

import csv
import json
import os

import numpy as np
import pytest

from mhctools import (
    AlleleRankTable,
    BigMHC,
    BigMHC_EL,
    CapHLA,
    CapHLA_EL,
    Kind,
    PeptideResult,
    Prediction,
    RankCalibrator,
    build_allele_rank_table,
    calibrate_predictor_ranks,
    load_el_rank_calibration,
)
from mhctools.artifacts import resolve_artifact_path
from mhctools.bigmhc import BIGMHC_REVISION
from mhctools.caphla import CAPHLA_REVISION
from mhctools.rank_calibration import DEFAULT_RANK_GRID, resolve_rank_calibrator
from tests.snapshot_fixtures import populate_snapshot


# ---------------------------------------------------------------------------
# Unit tests: AlleleRankTable interpolation, clamping, monotonicity, PIT
# ---------------------------------------------------------------------------

def test_allele_rank_table_interpolation_clamping_and_plateaus():
    table = AlleleRankTable(
        rank_grid=(0.0, 1.0, 10.0, 50.0, 100.0),
        score_knots=(1.0, 0.8, 0.5, 0.1, 0.0),
    )
    # Exact knots and clamping outside range
    assert table.score_to_percentile_rank(1.5) == 0.0
    assert table.score_to_percentile_rank(1.0) == 0.0
    assert table.score_to_percentile_rank(0.8) == pytest.approx(1.0)
    assert table.score_to_percentile_rank(0.5) == pytest.approx(10.0)
    assert table.score_to_percentile_rank(0.1) == pytest.approx(50.0)
    assert table.score_to_percentile_rank(0.0) == 100.0
    assert table.score_to_percentile_rank(-0.5) == 100.0

    # Linear interpolation between knots
    assert table.score_to_percentile_rank(0.9) == pytest.approx(0.5)
    assert table.score_to_percentile_rank(0.65) == pytest.approx(5.5)

    # Flat plateau maps deterministically to mid-rank while preserving monotonicity
    plateau = AlleleRankTable(
        rank_grid=(0.0, 1.0, 50.0, 90.0, 100.0),
        score_knots=(1.0, 0.5, 0.0, 0.0, 0.0),
    )
    # Scores strictly between 0 and 0.5 interpolate down to rank 50
    assert plateau.score_to_percentile_rank(0.25) == pytest.approx(25.5)
    # Bottom boundary hits rank 100.0
    assert plateau.score_to_percentile_rank(0.0) == 100.0
    # Interior plateau at 0.5 -> midpoint of [1.0, 50.0] = 25.5
    mid_plateau = AlleleRankTable(
        rank_grid=(0.0, 1.0, 50.0, 100.0),
        score_knots=(1.0, 0.5, 0.5, 0.0),
    )
    assert mid_plateau.score_to_percentile_rank(0.5) == pytest.approx(25.5)

    # Strict monotonicity on random grid
    probe_scores = np.linspace(-0.1, 1.1, 200)
    ranks = [table.score_to_percentile_rank(float(s)) for s in probe_scores]
    assert all(ranks[i] >= ranks[i + 1] for i in range(len(ranks) - 1))


def test_build_allele_rank_table_recovers_uniform_pit():
    rng = np.random.default_rng(42)
    # Heavy-tailed logit-overconfident distribution mimicking CapHLA/BigMHC
    logits = rng.normal(loc=-4.0, scale=2.5, size=50_000)
    probs = 1.0 / (1.0 + np.exp(-logits))
    table = build_allele_rank_table(probs)

    # Evaluate calibrated %Rank on an independent draw from the same distribution
    fresh_logits = rng.normal(loc=-4.0, scale=2.5, size=20_000)
    fresh_probs = 1.0 / (1.0 + np.exp(-fresh_logits))
    ranks = np.array([table.score_to_percentile_rank(float(p)) for p in fresh_probs])

    # PIT uniformity check across top-tail and bulk quantiles
    for target in (0.5, 2.0, 10.0, 50.0, 90.0):
        observed_pct = float(np.mean(ranks <= target) * 100.0)
        assert observed_pct == pytest.approx(target, abs=1.0)


@pytest.mark.parametrize("grid", [(0, 5, 100), (0, 100)])
@pytest.mark.parametrize("field", ["alleles", "pooled_fallback", "pooled_fallback_by_class"])
def test_rank_calibrator_rejects_different_table_grids(grid, field):
    table = AlleleRankTable(grid, (1, .5, 0) if len(grid) == 3 else (1, 0))
    options = {"alleles": {}}
    options[field] = {
        "alleles": {"HLA-A*02:01": table},
        "pooled_fallback": table,
        "pooled_fallback_by_class": {"II": table},
    }[field]
    with pytest.raises(ValueError, match=field + ".*rank_grid"):
        RankCalibrator(model_name="example", rank_grid=(0, 50, 100), **options)


def test_rank_calibrator_checks_edits_before_serialization():
    cal = RankCalibrator(model_name="example", rank_grid=(0, 50, 100), alleles={})
    cal.alleles["HLA-A*02:01"] = AlleleRankTable((0, 5, 100), (1, .5, 0))
    with pytest.raises(ValueError, match="alleles.*rank_grid"):
        cal.to_dict()


def test_rank_calibrator_fallback_and_serialization(tmp_path):
    t_a02 = AlleleRankTable((0.0, 50.0, 100.0), (0.9, 0.2, 0.0))
    t_c1_pool = AlleleRankTable((0.0, 50.0, 100.0), (0.8, 0.1, 0.0))
    t_c2_pool = AlleleRankTable((0.0, 50.0, 100.0), (0.7, 0.3, 0.0))
    cal = RankCalibrator(
        model_name="demo_el",
        rank_grid=(0.0, 50.0, 100.0),
        alleles={"HLA-A*02:01": t_a02},
        pooled_fallback=t_c1_pool,
        pooled_fallback_by_class={"I": t_c1_pool, "II": t_c2_pool},
        source="synthetic",
        weights_version="v1",
        n_peptides_per_allele=1000,
        seed=7,
    )

    # Direct allele match (including unnormalized alias lookup)
    assert cal.percentile_rank(0.2, "HLA-A*02:01") == pytest.approx(50.0)
    assert cal.percentile_rank(0.2, "A0201") == pytest.approx(50.0)
    # Unlisted Class I allele falls back to Class I pooled curve
    assert cal.percentile_rank(0.1, "HLA-A*68:01", mhc_class="I") == pytest.approx(50.0)
    # Unlisted Class II allele falls back to Class II pooled curve
    assert cal.percentile_rank(0.3, "HLA-DRB1*13:01", mhc_class="II") == pytest.approx(50.0)
    # Strict mode returns None for unlisted allele
    assert cal.percentile_rank(0.1, "HLA-A*68:01", strict_allele=True) is None
    # Missing / non-finite scores return None
    assert cal.percentile_rank(None, "HLA-A*02:01") is None
    assert cal.percentile_rank(float("nan"), "HLA-A*02:01") is None

    restored = RankCalibrator.from_dict(cal.to_dict())
    for allele, group in [("A0201", "I"), ("HLA-A*68:01", "I"), ("DRB1_1301", "II"), ("", None)]:
        for score in (0.05, 0.2, 0.5):
            assert restored.percentile_rank(score, allele, mhc_class=group) == cal.percentile_rank(
                score, allele, mhc_class=group)

    # JSON file round-trip
    out = tmp_path / "cal.json"
    out.write_text(json.dumps(cal.to_dict()), encoding="utf-8")
    loaded = load_el_rank_calibration(out)["demo_el"]
    assert loaded.model_name == "demo_el"
    assert loaded.percentile_rank(0.2, "HLA-A*02:01") == pytest.approx(50.0)
    assert loaded.percentile_rank(0.3, "HLA-DRB1*13:01", mhc_class="II") == pytest.approx(50.0)
    assert resolve_rank_calibrator("demo_el", out).percentile_rank(0.2, "HLA-A*02:01") == pytest.approx(50.0)
    assert resolve_rank_calibrator("demo_el", False) is None


# ---------------------------------------------------------------------------
# Bundled GRCh38 calibration table integrity
# ---------------------------------------------------------------------------

def test_bundled_el_rank_calibration_schema_and_monotonicity():
    calibrators = load_el_rank_calibration()
    assert set(calibrators) == {"bigmhc_el", "caphla_el"}

    big = calibrators["bigmhc_el"]
    cap = calibrators["caphla_el"]
    assert big.weights_version == BIGMHC_REVISION
    assert cap.weights_version == CAPHLA_REVISION
    assert big.rank_grid == DEFAULT_RANK_GRID
    assert cap.rank_grid == DEFAULT_RANK_GRID
    assert len(big.alleles) >= 80
    assert len(cap.alleles) >= 100
    assert big.pooled_fallback is not None
    assert "I" in cap.pooled_fallback_by_class
    assert "II" in cap.pooled_fallback_by_class

    # Common reference alleles present with strictly valid score range [0, 1]
    for allele in ("HLA-A*02:01", "HLA-B*07:02", "HLA-B*27:05", "HLA-C*07:01"):
        for cal in (big, cap):
            table = cal.table_for_allele(allele, strict_allele=True)
            assert table is not None
            assert 0.0 <= table.score_knots[-1] <= table.score_knots[0] <= 1.0
            # Higher score must always yield lower (or equal) percentile rank
            assert table.score_to_percentile_rank(0.99) <= table.score_to_percentile_rank(0.1)
            assert table.score_to_percentile_rank(0.1) <= table.score_to_percentile_rank(0.0001)


# ---------------------------------------------------------------------------
# Integration with BigMHC_EL / BigMHC_IM and CapHLA_EL / CapHLA_BA (stubbed)
# ---------------------------------------------------------------------------

class _StubBigMHC(BigMHC):
    def _predict_raw(self, peptides, alleles):
        return [0.95 if pep == "GILGFVFTL" else 0.0001 for pep in peptides]


def test_bigmhc_el_populates_percentile_rank_and_im_stays_none(tmp_path):
    big_dir = tmp_path / "bigmhc"
    (big_dir / "src").mkdir(parents=True)
    (big_dir / "data").mkdir()
    (big_dir / "models").mkdir()
    (big_dir / "src" / "bigmhc.py").write_text("")
    (big_dir / "data" / "pseudoseqs.csv").write_text("mhc,seq\n")

    el = _StubBigMHC(["HLA-A*02:01", "HLA-A*99:01"], mode="el", bigmhc_path=str(big_dir))
    results = el.predict(["GILGFVFTL", "GGGGGGGGG"])
    strong_a02 = [p for p in results[0].preds if p.allele == "HLA-A*02:01"][0]
    weak_a02 = [p for p in results[1].preds if p.allele == "HLA-A*02:01"][0]
    rare_strong = [p for p in results[0].preds if p.allele == "HLA-A*99:01"][0]
    assert strong_a02.percentile_rank is not None
    assert weak_a02.percentile_rank is not None
    assert rare_strong.percentile_rank is not None  # pooled fallback
    assert 0.0 <= strong_a02.percentile_rank < 0.5
    assert weak_a02.percentile_rank > 50.0

    # Explicit opt-out via rank_calibrator=False
    el_uncal = _StubBigMHC(
        ["HLA-A*02:01"], mode="el", bigmhc_path=str(big_dir), rank_calibrator=False)
    assert el_uncal.predict(["GILGFVFTL"])[0].preds[0].percentile_rank is None

    # BigMHC_IM is immunogenicity, not EL -> leaves percentile_rank=None by default
    im = _StubBigMHC(["HLA-A*02:01"], mode="im", bigmhc_path=str(big_dir))
    assert im.predict(["GILGFVFTL"])[0].preds[0].percentile_rank is None


class _StubCapHLA(CapHLA):
    def _predict_raw(self, peptides, allele_keys):
        outputs = {}
        if "el" in self._active_modes():
            outputs["el"] = [0.99 if pep == "GILGFVFTL" else 0.001 for pep in peptides]
        if "ba" in self._active_modes():
            outputs["ba"] = [0.8 for _ in peptides]
        return outputs


def test_caphla_el_populates_percentile_rank_and_ba_stays_none(tmp_path):
    populate_snapshot(tmp_path, "caphla")
    for filename in ("BA_model.py", "EL_model.py"):
        (tmp_path / filename).touch()
    with (tmp_path / "HLA_library.csv").open("w", newline="") as output:
        writer = csv.writer(output)
        writer.writerow(("Allele Name", "MHC pseudo-seq"))
        writer.writerow(("HLA-A*02:01", "A" * 34))
        writer.writerow(("HLA-DRB1*15:01", "D" * 34))

    pred = _StubCapHLA(
        ["HLA-A*02:01", "HLA-DRB1*15:01"], mode="both", caphla_path=tmp_path)
    results = pred.predict(["GILGFVFTL", "GGGGGGGGG"])
    strong_el = [
        p for p in results[0].preds
        if p.kind == Kind.pMHC_presentation and p.allele == "HLA-A*02:01"
    ][0]
    weak_el = [
        p for p in results[1].preds
        if p.kind == Kind.pMHC_presentation and p.allele == "HLA-A*02:01"
    ][0]
    strong_c2_el = [
        p for p in results[0].preds
        if p.kind == Kind.pMHC_presentation and p.allele == "HLA-DRB1*15:01"
    ][0]
    ba_preds = [p for r in results for p in r.preds if p.kind == Kind.pMHC_affinity]

    assert strong_el.percentile_rank is not None and strong_el.percentile_rank < 0.5
    assert weak_el.percentile_rank is not None and weak_el.percentile_rank > 50.0
    assert strong_c2_el.percentile_rank is not None and 0.0 <= strong_c2_el.percentile_rank <= 100.0
    assert all(p.percentile_rank is None for p in ba_preds)

    pred_uncal = _StubCapHLA(
        ["HLA-A*02:01"], mode="el", caphla_path=tmp_path, rank_calibrator=False)
    assert pred_uncal.predict(["GILGFVFTL"])[0].preds[0].percentile_rank is None


def test_calibrate_predictor_ranks_generic_helper():
    class _FakePredictor:
        predictor_version = "demo-1.0"

        def predict(self, peptides):
            out = []
            for idx, pep in enumerate(peptides):
                # Deterministic score scaled differently per allele
                s_a = idx / max(1, len(peptides) - 1)
                s_b = 0.5 * s_a
                out.append(PeptideResult(preds=(
                    Prediction(kind=Kind.pMHC_presentation, score=s_a, peptide=pep, allele="DLA-88*001:01"),
                    Prediction(kind=Kind.pMHC_presentation, score=s_b, peptide=pep, allele="FLA-E*003:01"),
                )))
            return out

    peps = [f"PEPTIDE{i:04d}" for i in range(500)]
    cal = calibrate_predictor_ranks(_FakePredictor(), peps, model_name="custom_pan")
    assert cal.model_name == "custom_pan"
    assert cal.weights_version == "demo-1.0"
    assert cal.percentile_rank(0.5, "DLA-88*001:01") == pytest.approx(50.0, abs=1.0)
    assert cal.percentile_rank(0.25, "FLA-E*003:01") == pytest.approx(50.0, abs=1.0)
    assert cal.percentile_rank(0.99, "DLA-88*001:01") < 2.0


def test_rank_calibrator_fit_from_scores_normalization_and_class_fallbacks():
    rng = np.random.default_rng(7)
    s_a1 = rng.uniform(0.0, 1.0, size=500)
    s_a2 = rng.uniform(0.0, 1.0, size=500)
    s_drb = rng.uniform(0.0, 0.5, size=500)

    # Alias keys normalize and merge cleanly into HLA-A*02:01
    cal = RankCalibrator.fit_from_scores(
        {
            "A0201": list(s_a1) + [float("nan"), float("inf")],
            "HLA-A*02:01": s_a2,
            "DLA-DRB1*001:01": s_drb,
        },
        model_name="netmhcpan42_custom",
        source="synthetic-bg",
        weights_version="4.2",
        seed=7,
        mhc_class_by_allele={
            "HLA-A*02:01": "I",
            "DLA-DRB1*001:01": "II",
        },
    )
    assert set(cal.alleles) == {"HLA-A*02:01", "DLA-DRB1*001:01"}
    # Unequal per-allele counts (1000 merged for A*02:01 vs 500 for DLA-DRB1*001:01)
    assert cal.n_peptides_per_allele is None
    cal_equal = RankCalibrator.fit_from_scores(
        {"HLA-A*02:01": s_a1, "DLA-DRB1*001:01": s_drb},
        model_name="netmhcpan42_equal",
    )
    assert cal_equal.n_peptides_per_allele == 500
    assert cal.percentile_rank(0.5, "HLA-A*02:01") == pytest.approx(50.0, abs=3.0)
    assert cal.percentile_rank(0.25, "DLA-DRB1*001:01") == pytest.approx(50.0, abs=3.0)
    assert set(cal.pooled_fallback_by_class) == {"I", "II"}
    # Unseen class-II allele falls back to class-II pooled distribution (range [0, 0.5])
    assert cal.percentile_rank(0.25, "DLA-DRB1*099:01", mhc_class="II") == pytest.approx(
        50.0, abs=3.0)

    roundtrip = RankCalibrator.from_dict(cal.to_dict(), model_name="netmhcpan42_custom")
    assert roundtrip.percentile_rank(0.25, "DLA-DRB1*001:01") == pytest.approx(
        cal.percentile_rank(0.25, "DLA-DRB1*001:01"))

    with pytest.raises(ValueError, match="non-empty"):
        RankCalibrator.fit_from_scores({})
    with pytest.raises(ValueError, match="No finite scores"):
        RankCalibrator.fit_from_scores({"HLA-A*02:01": [float("nan")]})


# ---------------------------------------------------------------------------
# Live biological sanity tests (real BigMHC_EL & CapHLA_EL weights)
# ---------------------------------------------------------------------------

def _bigmhc_dir() -> str | None:
    for candidate in (
        os.environ.get("BIGMHC_DIR", ""),
        os.path.join(os.path.expanduser("~"), "bigmhc"),
        os.path.join(os.path.expanduser("~"), "code", "bigmhc"),
    ):
        if candidate and os.path.isfile(os.path.join(candidate, "src", "bigmhc.py")):
            return candidate
    return None


@pytest.mark.requires_external_tool
def test_live_bigmhc_el_canonical_epitope_ranks():
    big_dir = _bigmhc_dir()
    if big_dir is None:
        pytest.skip("BigMHC not installed")
    pred = BigMHC_EL(["HLA-A*02:01", "HLA-B*07:02"], bigmhc_path=big_dir)
    results = pred.predict(["GILGFVFTL", "NLVPMVATV", "TPRVTGGGAM", "GGGGGGGGG"])
    by_key = {(p.peptide, p.allele): p for r in results for p in r.preds}
    # Canonical positive epitopes rank strongly on their cognate alleles
    assert by_key[("GILGFVFTL", "HLA-A*02:01")].percentile_rank < 0.5
    assert by_key[("NLVPMVATV", "HLA-A*02:01")].percentile_rank < 0.5
    assert by_key[("TPRVTGGGAM", "HLA-B*07:02")].percentile_rank < 0.5
    # Non-cognate & poly-G negative controls rank poorly
    assert by_key[("GILGFVFTL", "HLA-B*07:02")].percentile_rank > 10.0
    assert by_key[("GGGGGGGGG", "HLA-A*02:01")].percentile_rank > 50.0


@pytest.mark.requires_external_tool
def test_live_caphla_el_canonical_epitope_ranks():
    try:
        cap_home = resolve_artifact_path("caphla")
    except FileNotFoundError:
        pytest.skip("CapHLA not installed")
    pred = CapHLA_EL(["HLA-A*02:01", "HLA-B*07:02"], caphla_path=cap_home)
    results = pred.predict(["GILGFVFTL", "NLVPMVATV", "TPRVTGGGAM", "GGGGGGGGG"])
    by_key = {(p.peptide, p.allele): p for r in results for p in r.preds}
    assert by_key[("GILGFVFTL", "HLA-A*02:01")].percentile_rank < 0.5
    assert by_key[("NLVPMVATV", "HLA-A*02:01")].percentile_rank < 0.5
    assert by_key[("TPRVTGGGAM", "HLA-B*07:02")].percentile_rank < 0.5
    assert by_key[("GILGFVFTL", "HLA-B*07:02")].percentile_rank > 10.0
    assert by_key[("GGGGGGGGG", "HLA-A*02:01")].percentile_rank > 50.0
