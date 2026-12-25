# Copyright (c) 2016. Mount Sinai School of Medicine
#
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

"""Tests for MHCflurry_Processing, reference calibration, and Class1ProcessingPredictor."""

from __future__ import annotations

from functools import lru_cache

import pytest

import mhctools
from mhctools import (
    Class1ProcessingPredictor,
    Kind,
    MHCflurry_Processing,
    Panel,
    PeptideResult,
    Prediction,
    combine_processing_scores,
    load_processing_calibration,
    processing_percentile_rank,
    processing_score_from_z,
    standardize_processing_score,
)


# --- lightweight in-process component stubs (no external runtimes) ----------

class _StubProcessing:
    """Minimal allele-free processing stub tracking call counts and flanks."""

    def __init__(self, kind, predictor_name, score_fn):
        self.kind = kind
        self.predictor_name = predictor_name
        self.score_fn = score_fn
        self.calls = 0
        self.last_flanks = None

    def kind_support(self):
        return {self.kind: {"mhc_dependence": "none", "mhc_class": "I"}}

    def predict(self, peptides, n_flanks=None, c_flanks=None):
        self.calls += 1
        self.last_flanks = (n_flanks, c_flanks)
        nf_list = list(n_flanks) if n_flanks is not None else [""] * len(peptides)
        cf_list = list(c_flanks) if c_flanks is not None else [""] * len(peptides)
        out = []
        for pep, nf, cf in zip(peptides, nf_list, cf_list):
            sc = self.score_fn(pep, nf, cf)
            if sc is None:
                out.append(PeptideResult(preds=()))
            else:
                out.append(PeptideResult(preds=(Prediction(
                    kind=self.kind,
                    score=float(sc),
                    peptide=pep,
                    n_flank=nf,
                    c_flank=cf,
                    predictor_name=self.predictor_name,
                ),)))
        return out


class _StubFlurryProcModel:
    def __init__(self, bonus_flank=0.15):
        self.bonus_flank = bonus_flank
        self.last_kwargs = None

    def predict(self, peptides, n_flanks=None, c_flanks=None):
        self.last_kwargs = {"peptides": list(peptides), "n_flanks": n_flanks, "c_flanks": c_flanks}
        out = []
        for idx, pep in enumerate(peptides):
            base = 0.7 if pep.endswith("L") else 0.2
            if n_flanks is not None and n_flanks[idx]:
                base = min(0.99, base + self.bonus_flank)
            out.append(base)
        return out


# --- reference calibration --------------------------------------------------

def test_bundled_processing_calibration_loads_all_components():
    cal = load_processing_calibration()
    comps = cal["components"]
    for key in (
        "mhcflurry_processing_with_flanks",
        "mhcflurry_processing_without_flanks",
        "deeptap_cla_k0",
        "deeptap_cla_max_k0_4",
        "deeptap_cla_mean_k3_4",
        "pepsickle_human_cterm",
        "pepsickle_human_nterm_cterm",
    ):
        assert key in comps
        assert comps[key]["n"] >= 1000
        assert comps[key]["std"] > 0
        assert len(comps[key]["quantiles_0_to_100"]) == 101


def test_standardize_and_percentile_rank_monotonic_and_batch_invariant():
    z_low = standardize_processing_score(0.05, "mhcflurry_processing_with_flanks")
    z_high = standardize_processing_score(0.85, "mhcflurry_processing_with_flanks")
    assert z_high > z_low
    assert processing_score_from_z(z_high) > processing_score_from_z(z_low)

    pr_low = processing_percentile_rank(0.05, "mhcflurry_processing_with_flanks")
    pr_high = processing_percentile_rank(0.85, "mhcflurry_processing_with_flanks")
    assert 0.0 <= pr_high < pr_low <= 100.0

    score_a, z_a, pct_a = combine_processing_scores(
        {"mhcflurry_processing": 0.85, "deeptap": 0.95},
        {"mhcflurry_processing": 0.6, "deeptap": 0.4},
        {"mhcflurry_processing": "mhcflurry_processing_with_flanks",
         "deeptap": "deeptap_cla_max_k0_4"},
    )
    score_b, z_b, pct_b = combine_processing_scores(
        {"mhcflurry_processing": 0.05, "deeptap": 0.10},
        {"mhcflurry_processing": 0.6, "deeptap": 0.4},
        {"mhcflurry_processing": "mhcflurry_processing_with_flanks",
         "deeptap": "deeptap_cla_max_k0_4"},
    )
    assert score_a > score_b
    assert z_a > z_b
    assert pct_a < pct_b


# --- MHCflurry_Processing (binary-free) -------------------------------------

def test_mhcflurry_processing_wrapper_with_and_without_flanks():
    stub_model = _StubFlurryProcModel(bonus_flank=0.15)
    proc = MHCflurry_Processing(predictor=stub_model, use_flanks=True)
    assert proc.protein_input_flank_lengths() == (15, 15)
    assert proc.kind_support() == {
        Kind.antigen_processing: {"mhc_dependence": "none", "mhc_class": "I"},
    }

    (r_noflk,) = proc.predict(["SIINFEKL"])
    assert r_noflk.peptide == "SIINFEKL"
    assert r_noflk.processing.score == pytest.approx(0.7)
    assert r_noflk.processing.predictor_name == "mhcflurry_processing"

    (r_flk,) = proc.predict(["SIINFEKL"], n_flanks=["SGLEQLK"], c_flanks=["TEWTSSN"])
    assert r_flk.processing.score == pytest.approx(0.85)
    assert r_flk.processing.n_flank == "SGLEQLK"
    assert r_flk.processing.c_flank == "TEWTSSN"

    by_prot = proc.predict_proteins(
        {"OVA": "SGLEQLKSIINFEKLTEWTSSN"}, peptide_lengths=[8], flank_length=7)
    hit = next(r for r in by_prot["OVA"] if r.peptide == "SIINFEKL")
    assert hit.processing.offset == 7
    assert hit.processing.n_flank == "SGLEQLK"
    assert hit.processing.c_flank == "TEWTSSN"
    assert hit.processing.score == pytest.approx(0.85)


# --- Class1ProcessingPredictor (binary-free) --------------------------------

def test_class1_processing_default_mode_emits_composite_and_all_parts():
    mf = _StubProcessing(
        Kind.antigen_processing, "mhcflurry_processing",
        lambda p, nf, cf: 0.85 if p == "SIINFEKL" else 0.08,
    )
    tap = _StubProcessing(
        Kind.tap_transport, "deeptap_cla",
        lambda p, nf, cf: 0.96 if p == "SIINFEKL" else 0.25,
    )
    pep = _StubProcessing(
        Kind.proteasome_cleavage, "pepsickle",
        lambda p, nf, cf: 0.90 if p == "SIINFEKL" else 0.15,
    )
    er = _StubProcessing(
        Kind.erap_trimming, "eramer",
        lambda p, nf, cf: 0.35 if p == "SIINFEKL" else -0.20,
    )

    predictor = Class1ProcessingPredictor(
        mode="default",
        mhcflurry_predictor=mf,
        deeptap_predictor=tap,
        pepsickle_predictor=pep,
        eramer_predictor=er,
    )
    assert predictor.protein_input_flank_lengths() == (15, 15)
    assert set(predictor.kind_support()) == {
        Kind.antigen_processing,
        Kind.tap_transport,
        Kind.proteasome_cleavage,
        Kind.erap_trimming,
    }

    results = predictor.predict(
        ["SIINFEKL", "KADDDKPGA"],
        n_flanks=["SGLEQLK", "AAAAAAA"],
        c_flanks=["TEWTSSN", "GGGGGGG"],
    )
    assert len(results) == 2
    assert mf.calls == 1 and tap.calls == 1 and pep.calls == 1 and er.calls == 1

    # Single-peptide batch invariance check
    (single_res,) = predictor.predict(
        ["SIINFEKL"], n_flanks=["SGLEQLK"], c_flanks=["TEWTSSN"])

    hi, lo = results
    assert hi.peptide == "SIINFEKL"
    hi_comp = hi.filter(predictor_name="class1_processing")[0]
    lo_comp = lo.filter(predictor_name="class1_processing")[0]
    single_comp = single_res.filter(predictor_name="class1_processing")[0]
    assert hi_comp.score == pytest.approx(single_comp.score)
    assert hi_comp.percentile_rank == pytest.approx(single_comp.percentile_rank)
    assert hi_comp.score > lo_comp.score
    assert hi_comp.percentile_rank < lo_comp.percentile_rank

    # Every individual tool part is returned on the same PeptideResult with flanks preserved.
    by_name = {p.predictor_name: p for p in hi.preds}
    assert set(by_name) == {
        "class1_processing",
        "mhcflurry_processing",
        "deeptap_cla",
        "pepsickle",
        "eramer",
    }
    for p in hi.preds:
        assert p.peptide == "SIINFEKL"
        assert p.n_flank == "SGLEQLK"
        assert p.c_flank == "TEWTSSN"

    df = predictor.predict_dataframe(
        ["SIINFEKL", "KADDDKPGA"],
        n_flanks=["SGLEQLK", "AAAAAAA"],
        c_flanks=["TEWTSSN", "GGGGGGG"],
    )
    assert set(df["predictor_name"]) == {
        "class1_processing", "mhcflurry_processing", "deeptap_cla",
        "pepsickle", "eramer",
    }


def test_class1_processing_mechanistic_mode_and_predict_proteins():
    pep = _StubProcessing(
        Kind.proteasome_cleavage, "pepsickle",
        lambda p, nf, cf: 0.90 if p == "SIINFEKL" else 0.15,
    )
    tap = _StubProcessing(
        Kind.tap_transport, "deeptap_cla",
        lambda p, nf, cf: 0.95 if p == "SIINFEKL" else 0.20,
    )
    predictor = Class1ProcessingPredictor(
        mode="mechanistic",
        pepsickle_predictor=pep,
        deeptap_predictor=tap,
    )
    assert not predictor.uses_mhcflurry
    assert predictor.uses_pepsickle and predictor.uses_deeptap

    by_prot = predictor.predict_proteins(
        {"OVA": "SGLEQLKSIINFEKLTEWTSSN"}, peptide_lengths=[8], flank_length=5)
    hit = next(r for r in by_prot["OVA"] if r.peptide == "SIINFEKL")
    comp = hit.filter(predictor_name="class1_processing")[0]
    assert comp.source_sequence_name == "OVA"
    assert comp.offset == 7
    assert comp.n_flank == "LEQLK"
    assert comp.c_flank == "TEWTS"
    assert comp.score > 0.7


def test_class1_processing_panel_reuses_cached_upstream_without_duplicates():
    mf = _StubProcessing(
        Kind.antigen_processing, "mhcflurry",
        lambda p, nf, cf: 0.80,
    )
    tap = _StubProcessing(
        Kind.tap_transport, "deeptap_cla",
        lambda p, nf, cf: 0.92,
    )
    panel = Panel([
        ("mhc", mf),
        ("tap", tap),
        ("proc", Class1ProcessingPredictor(mode="default")),
    ])
    results = panel.predict(
        ["SIINFEKL", "AEASAAAAY"],
        n_flanks=["SGLEQLK", "AAAAAAA"],
        c_flanks=["TEWTSSN", "GGGGGGG"],
    )
    # Neither upstream backend should execute more than once.
    assert mf.calls == 1
    assert tap.calls == 1
    assert len(results) == 2

    # Merged PeptideResult has each component ONCE plus class1_processing.
    pred_names = [p.predictor_name for p in results[0].preds]
    assert pred_names.count("class1_processing") == 1
    assert pred_names.count("mhcflurry") == 1
    assert pred_names.count("deeptap_cla") == 1


def test_processing_panel_preserves_occurrences_in_prediction_and_annotation():
    import pandas as pd

    def model():
        return _StubProcessing(
            Kind.antigen_processing, "mhcflurry_processing",
            lambda p, nf, cf: 0.2 + 0.4 * bool(nf) + 0.2 * bool(cf))

    peptides = ["SLLQHLIGL"] * 4
    n, c = ["LQCL", "", "LQCL", "LQCL"], ["L", "L", "", "L"]
    weights = {"mhcflurry_processing": 1}
    direct = mhctools.Class1Processing(weights=weights, mhcflurry_predictor=model())
    expected = [r.processing.score for r in direct.predict(peptides, n, c)]
    assert len(set(expected)) == 3
    upstream = model()
    panel = Panel([("mf", upstream), ("proc", mhctools.Class1Processing(weights=weights))])
    rows = panel.predict(peptides, n_flanks=n, c_flanks=c)
    assert [r.processing.score for r in rows] == pytest.approx(expected)
    assert upstream.calls == 1
    table = pd.DataFrame({"peptide": peptides, "n_flank": n, "c_flank": c})
    annotated = panel.annotate(table)
    assert list(annotated["proc"]) == pytest.approx(expected)
    assert upstream.calls == 2


def test_cached_predictor_distinguishes_unknown_and_empty_flanks():
    from mhctools.panel import CachedPredictor

    mf = _StubProcessing(Kind.antigen_processing, "mhcflurry_processing", lambda *args: 0.4)
    cached = CachedPredictor(mf, {})
    peptide = "SIINFEKL"
    cached.predict(peptide)
    rows = cached.predict([peptide] * 3, n_flanks=iter(["", "QLK", "QLK"]))
    assert mf.last_flanks == (["", "QLK"], None)
    assert [r.processing.n_flank for r in rows] == ["", "QLK", "QLK"]
    cached.predict(peptide, n_flanks="")
    cached.predict(peptide)
    assert mf.calls == 2
    with pytest.raises(ValueError, match="one entry per peptide"):
        cached.predict([peptide], n_flanks=[])


def test_processing_scan_uses_declared_windows_even_with_shorter_recorded_flanks():
    processing = _StubFlurryProcModel()
    processing.sequence_lengths = {"n_flank": 3, "c_flank": 2}
    model = mhctools.MHCflurry_Processing(predictor=processing)
    assert model.protein_input_flank_lengths() == (3, 2)
    for record in (0, 6):
        rows = model.predict_proteins({"ova": "SGLEQLKSIINFEKLTEWTSSN"}, [8], flank_length=record)
        assert processing.last_kwargs["n_flanks"][7] == "QLK"
        assert processing.last_kwargs["c_flanks"][7] == "TE"
        assert rows["ova"][7].processing.c_flank == "TEWTSSN"[:record]


def test_processing_uses_native_protein_cleavage_even_with_short_recorded_flanks():
    class Cleavage(mhctools.Pepsickle):
        def cleavage_batch(self, sequences):
            self.sequences = list(sequences)
            return {seq: [0.3] * (len(seq) - 1) + [0.] for seq in self.sequences}, {}

    cleavage = Cleavage(scoring="cterm")
    model = mhctools.Class1Processing(weights={"pepsickle": 1}, pepsickle_predictor=cleavage)
    proteins = {"ova": "SGLEQLKSIINFEKL", "other": "SLLQHLIGL"}
    selected = [("ova", 7, 8), ("ova", 5, 8), ("ova", 7, 8)]
    rows = cleavage.predict_protein_windows(proteins, iter(selected), flank_length=2)
    assert cleavage.sequences == [proteins["ova"]]
    assert [r.cleavage.score for r in rows] == [1., .3, 1.]
    assert [r.cleavage.c_flank for r in rows] == ["", "KL", ""]
    assert cleavage.predict_protein_windows(proteins, []) == []
    with pytest.raises(ValueError, match="Invalid protein window"):
        cleavage.predict_protein_windows(proteins, [("ova", 8, 8)])
    for width in (0, 5):
        native = cleavage.predict_proteins(proteins, [8], width)["ova"]
        combined = model.predict_proteins(proteins, [8], width)["ova"]
        assert [r.cleavage for r in combined] == [r.cleavage for r in native]
        assert combined[-1].processing.score is not None
    assert cleavage.predict("SIINFEKL", n_flanks="SGLEQLK", c_flanks="")[0].cleavage is None


def test_class1_processing_validation_rejects_bad_mode_or_weights():
    with pytest.raises(ValueError, match="mode"):
        Class1ProcessingPredictor(mode="unknown")
    with pytest.raises(ValueError, match="Unsupported component"):
        Class1ProcessingPredictor(weights={"bogus": 1.0})
    with pytest.raises(ValueError, match="strictly positive"):
        Class1ProcessingPredictor(weights={"deeptap": 0.0})


def test_class1_processing_preserves_missing_eramer_placeholders():
    mf = _StubProcessing(
        Kind.antigen_processing, "mhcflurry_processing",
        lambda p, nf, cf: 0.7,
    )
    tap = _StubProcessing(
        Kind.tap_transport, "deeptap_cla",
        lambda p, nf, cf: 0.8,
    )
    er = _StubProcessing(
        Kind.erap_trimming, "eramer",
        lambda p, nf, cf: 0.25 if len(nf) >= 3 else None,
    )
    predictor = Class1ProcessingPredictor(
        mode="default",
        mhcflurry_predictor=mf,
        deeptap_predictor=tap,
        eramer_predictor=er,
    )
    # Without N-flanks, ERAMER does not score mature epitopes as precursors,
    # and emits a missing-status placeholder per occurrence.
    (unflanked,) = predictor.predict(["SIINFEKL"])
    assert er.calls == 0
    assert unflanked.erap_trimming is None
    er_preds = unflanked.filter(kind=Kind.erap_trimming)
    assert len(er_preds) == 1
    assert er_preds[0].score is None
    assert er_preds[0].measurement_context.status == "missing"


# --- end-to-end tests (require installed MHCflurry / DeepTAP) ---------------


@lru_cache(maxsize=None)
def _has_mhcflurry():
    try:
        import mhcflurry
        mhcflurry.Class1PresentationPredictor.load()
        return True
    except Exception:
        return False


@lru_cache(maxsize=None)
def _has_deeptap():
    try:
        from mhctools.artifacts import resolve_artifact_path
        from mhctools.deeptap import deeptap_runtime_available
        return bool(resolve_artifact_path("deeptap")) and deeptap_runtime_available()
    except Exception:
        return False


@pytest.mark.requires_external_tool
@pytest.mark.skipif("not _has_mhcflurry()", reason="MHCflurry presentation bundle unavailable")
def test_mhcflurry_processing_matches_full_mhcflurry_antigen_processing():
    peptides = ["SIINFEKL", "AELLLLHGGAQL", "YLSVILLKY"]
    n_flanks = ["SGLEQLK", "RRPRRRP", "KQLRKQL"]
    c_flanks = ["TEWTSSN", "GGGGGGG", "SSSSSSS"]

    full = mhctools.MHCflurry(alleles=["HLA-A*02:01"])
    standalone = MHCflurry_Processing(use_flanks=True)

    full_res = full.predict(peptides, n_flanks=n_flanks, c_flanks=c_flanks)
    proc_res = standalone.predict(peptides, n_flanks=n_flanks, c_flanks=c_flanks)
    for r_full, r_proc in zip(full_res, proc_res):
        assert r_proc.processing.score == pytest.approx(r_full.processing.score, abs=1e-5)


@pytest.mark.requires_external_tool
@pytest.mark.skipif(
    "not (_has_mhcflurry() and _has_deeptap())",
    reason="MHCflurry + DeepTAP runtimes required",
)
def test_class1_processing_end_to_end_positive_controls():
    predictor = Class1ProcessingPredictor(mode="default")
    results = predictor.predict(
        ["SIINFEKL", "YLSVILLKY", "KADDDKPGA"],
        n_flanks=["SGLEQLK", "EKLKQRK", "DDDDDDD"],
        c_flanks=["TEWTSSN", "ASDFGHJ", "PPPPPPP"],
    )
    by_pep = {
        r.peptide: r.filter(predictor_name="class1_processing")[0].score
        for r in results
    }
    assert by_pep["SIINFEKL"] > by_pep["KADDDKPGA"]
    assert by_pep["YLSVILLKY"] > by_pep["KADDDKPGA"]


def test_processing_boundary_reference_and_composite_in_tables():
    import pandas as pd

    predictor = mhctools.Class1Processing(
        mhcflurry_predictor=_StubProcessing(
            Kind.antigen_processing, "mhcflurry_processing", lambda *args: 0.9),
        deeptap_predictor=_StubProcessing(
            Kind.tap_transport, "deeptap_cla", lambda *args: 0.1))
    row = predictor.predict(["SLLQHLIGL"], n_flanks=[""])[0]
    assert row.processing.predictor_name == "class1_processing"
    assert row.filter(predictor_name="mhcflurry_processing")[0].score == 0.9
    table = pd.DataFrame({"peptide": ["SLLQHLIGL"] * 2, "n_flank": ["", "LQCL"]})
    annotated = mhctools.annotate_table(
        table, [mhctools.AnnotationSpec(predictor, "combined", "processing")])
    assert annotated.combined.iloc[0] == row.processing.score
    assert annotated.combined.iloc[0] != annotated.combined.iloc[1]


def test_eramer_never_trims_unflanked_mature_inputs():
    eramer = _StubProcessing(Kind.erap_trimming, "eramer", lambda *args: 0.21)
    predictor = mhctools.Class1Processing(
        weights={"deeptap": 1}, eramer_predictor=eramer,
        deeptap_predictor=_StubProcessing(
            Kind.tap_transport, "deeptap_cla", lambda *args: 0.5))
    rows = predictor.predict(["SIINFEKL", "SLLQHLIGL"], c_flanks=["T", "L"])
    assert eramer.calls == 0 and all(row.erap_trimming is None for row in rows)
    [row] = predictor.predict_with_flanks(["SIINFEKL"], ["GLEQLK"], ["T"])
    assert row.erap_trimming.score == 0.21
    assert eramer.last_flanks == (["GLEQLK"], ["T"])
