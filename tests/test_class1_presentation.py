"""Composite class I presentation on aligned peptide, protein and table inputs."""

import math

import pandas as pd
import pytest

from mhctools import (
    AnnotationSpec, Class1Presentation, Kind, PeptideResult, Prediction,
    annotate_table, presentation_contributions,
)
from mhctools.cli.script import _run_single_predictor, parse_args
from .test_mhcflurry_key_lookup import _make_fake_predictor


A, B = "HLA-A*02:01", "HLA-B*07:02"
PRAME = "SLLQHLIGL"


class RankPanel:
    """BA and EL favor different alleles. Return them in reverse panel order."""

    def predict(self, peptides):
        return [PeptideResult(preds=tuple(
            Prediction(kind=kind, score=0.2, percentile_rank=rank, peptide=pep, allele=allele)
            for allele, ba, el in [(B, 7, 0.4), (A, 0.1, 5)]
            for kind, rank in [(Kind.pMHC_affinity, ba), (Kind.pMHC_presentation, el)]
        )) for pep in peptides]


class TapScores:
    def predict(self, peptides, n_flanks, c_flanks):
        self.inputs = peptides, n_flanks, c_flanks
        return [PeptideResult(preds=(Prediction(
            kind=Kind.tap_transport, score=0.6753, peptide=pep, n_flank=nf,
            predictor_name="deeptap_cla"),)) for pep, nf in zip(peptides, n_flanks)]


def model(mode="haplotype"):
    return Class1Presentation(
        [A, B], presentation_allele_mode=mode,
        predictor=_make_fake_predictor(None, None, [A, B]),
        netmhcpan_predictor=RankPanel(), deeptap_predictor=TapScores())


def test_joint_score_and_component_provenance():
    predictor = model()
    [(row, [evidence])] = predictor.predict_with_contributions(
        [PRAME], ["LQCL"], ["L"], alt_tpm=3)
    assert (evidence["ba_allele"], evidence["el_allele"]) == (A, B)
    assert evidence["precursors"] == ["QCL" + PRAME, "LQCL" + PRAME]
    assert row.presentation.allele == ""
    assert row.presentation.predictor_name == "class1_presentation"
    assert row.presentation.percentile_rank is None
    assert row.tap_transport.score == 0.6753
    assert len(row.filter(kind=Kind.pMHC_presentation)) == 1
    assert [p.allele for p in row.filter(kind=Kind.pMHC_affinity)] == [A, B]
    assert row.affinity.predictor_name == "mhcflurry"
    expected = (
        0.26 * (0.75 - 0.0490280648) / 0.1511711183
        + 0.13 * (1 + 1.3924423516) / 0.6038459161
        + 0.13 * (-math.log10(0.4) + 1.4377846044) / 0.5703094638
        + 0.13 * (0.6753 - 0.6234805031) / 0.2727766341
        + 0.35 * (2 - 1.5799412247) / 2.0514823839)
    assert sum(evidence["contributions"].values()) == pytest.approx(expected)
    assert row.presentation.score == pytest.approx(1 / (1 + math.exp(-expected)))


def test_rna_omitted_zero_and_repeated_peptide():
    predictor = model()
    rows = predictor.predict([PRAME] * 3, alt_tpm=[0, None, 100])
    assert rows[1].presentation == predictor.predict([PRAME])[0].presentation
    assert rows[0].presentation == predictor.predict([PRAME], alt_tpm=0)[0].presentation
    assert rows[0].presentation.score < rows[2].presentation.score
    assert rows[0].presentation.score != rows[1].presentation.score
    assert all(r.tap_transport is None for r in rows)
    assert not hasattr(predictor.deeptap_predictor, "inputs")
    terms = presentation_contributions(0.75, 0.1, 0.4, with_flanks=False)
    assert terms.keys() == {"mhcflurry_without_flanks", "neg_log10_ba_rank", "neg_log10_el_rank"}
    assert terms["mhcflurry_without_flanks"] == pytest.approx(
        0.4 * (0.75 - 0.0466027584) / 0.1407974374)
    assert rows[1].presentation.score == pytest.approx(1 / (1 + math.exp(-sum(terms.values()))))


def test_only_available_extensions_and_no_mature_tap_fallback():
    predictor = model()
    rows = predictor.predict_with_flanks(
        [PRAME, PRAME, "SGLEQLKSIINFEKL"], ["AC", "QCL", "ACDE"], ["V", "L", "T"])
    assert predictor.deeptap_predictor.inputs == ([PRAME], ["QCL"], ["L"])
    assert [r.tap_transport is not None for r in rows] == [False, True, False]
    for missing_row in (rows[0], rows[2]):
        tap_preds = missing_row.filter(kind=Kind.tap_transport)
        assert len(tap_preds) == 1
        assert tap_preds[0].score is None
        assert tap_preds[0].measurement_context.status == "missing"
    unflanked = predictor.predict([PRAME], c_flanks=["V"])[0]
    assert unflanked.tap_transport is None
    assert unflanked.filter(kind=Kind.tap_transport)[0].score is None


def test_per_allele_is_equivalent_to_separate_genotypes():
    panel = model("per_allele").predict([PRAME])[0]
    joint = model()
    for allele in [A, B]:
        separate = joint.for_genotype([allele]).predict([PRAME])[0].presentation
        assert panel.filter(kind=Kind.pMHC_presentation, allele=allele) == [separate]
        assert separate.score < joint.predict([PRAME])[0].presentation.score


def test_proteins_restore_occurrences_with_distinct_rna():
    predictor = model()
    sources = {"low": "QCL" + PRAME, "high": "QCL" + PRAME}
    table = predictor.predict_proteins_dataframe(
        sources, [9], "sample", alt_tpm={"low": 0, "high": 32})
    hits = table[(table.peptide == PRAME) & (table.kind == Kind.pMHC_presentation)]
    assert hits.source_sequence_name.tolist() == ["low", "high"]
    assert hits.offset.tolist() == [3, 3]
    assert hits.n_flank.tolist() == ["QCL", "QCL"]
    assert hits.score.iloc[0] < hits.score.iloc[1]
    with pytest.raises(ValueError, match="source names"):
        predictor.predict_proteins(sources, [9], alt_tpm={"low": 0})


def test_table_and_cli_keep_rna_in_input_order():
    predictor = model()
    table = pd.DataFrame({"peptide": [PRAME] * 3, "alt_tpm": ["0", "", "32"], "hla": [A] * 3})
    annotated = annotate_table(
        table, [AnnotationSpec(predictor, "combined", "presentation")], allele_column="hla")
    assert annotated.combined.tolist() == [
        predictor.for_genotype([A]).predict([PRAME], alt_tpm=tpm)[0].presentation.score
        for tpm in (0, None, 32)]
    args = parse_args(["--predictor", "class1-presentation", "--sequence", PRAME, PRAME,
                       "--alt-tpm", "0", "32"])
    rows = _run_single_predictor(predictor, args, "class1-presentation")
    scores = [r.score for r in rows if r.prediction_method_name.endswith(":pMHC_presentation")]
    assert len(scores) == 2 and scores[0] < scores[1]


@pytest.mark.parametrize("bad", [-1, math.nan, math.inf, True, "3", [], [1, 2], [False]])
def test_invalid_rna_fails_before_inference(bad):
    predictor = model()
    with pytest.raises(ValueError, match="alt_tpm"):
        predictor.predict([PRAME], alt_tpm=bad)
    assert not predictor.predictor.predict_calls


def test_missing_ranks_fail_and_rounded_zero_is_finite():
    predictor = model()
    predictor.netmhcpan_predictor.predict = lambda peptides: [PeptideResult()]
    with pytest.raises(ValueError, match="Missing NetMHCpan"):
        predictor.predict([PRAME])
    terms = presentation_contributions(0.75, 0, 0, with_flanks=True)
    assert math.isfinite(sum(terms.values()))
    with pytest.raises(ValueError, match="ba_rank"):
        presentation_contributions(0.75, -1, 1, with_flanks=True)


@pytest.mark.requires_external_tool
def test_presentation_with_installed_backends():
    from .common import require_executable
    from .test_class1_processing import _has_deeptap, _has_mhcflurry

    require_executable("netMHCpan-4.2", args=("-h",))
    if not (_has_mhcflurry() and _has_deeptap()):
        pytest.skip("MHCflurry and DeepTAP weights required")
    predictor = Class1Presentation(alleles=[A, B])
    low, high, boundary = predictor.predict(
        [PRAME, PRAME, "EVDPIGHLY"], n_flanks=["LQCL", "LQCL", ""],
        c_flanks=["L", "L", "A"], alt_tpm=[0, 20, None])
    assert low.tap_transport.score == high.tap_transport.score
    assert low.processing.score == high.processing.score
    assert low.affinity.allele == A
    assert low.affinity.value < 500
    assert 0 < low.presentation.score < high.presentation.score < 1
    assert boundary.tap_transport is None
