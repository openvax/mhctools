"""Tests for Smith et al. 2019 (CIR) NeoAg GBM SNV immunogenicity predictor."""

import numpy as np
import pytest

from mhctools import (
    Kind,
    NeoAgGBM,
    UnsupportedResidueError,
    derive_snv_variant_position,
    extract_neoag_gbm_features,
    neoag_gbm_score,
)
from mhctools.neoag_gbm import (
    MODEL_SHA256,
    NEOAG_GBM_FEATURE_NAMES,
    load_neoag_gbm_model,
    score_neoag_gbm_matrix,
)

# Real SNV neoantigens from pirl-unc/neoag TCGA_neoAg_example.txt
# spanning lengths 8, 9, 10, 11 with reference predictions computed directly
# from Final_gbm_model.rds.
TCGA_REFERENCE_CASES = [
    ("YEHNNKLVT", "YEHNNELVT", 6, 13.169979682730808),
    ("CRANLNHHL", "CRANLNQHL", 7, 13.169979682730808),
    ("ILDTAGREEY", "ILDTAGQEEY", 7, 13.169979682730808),
    ("KLKNLDPFL", "ELKNLDPFL", 1, 13.169979682730808),
    ("RSIGRPKLK", "RSIGRPELK", 7, 13.169979682730808),
    ("MVMAYDHYV", "MVMAYDRYV", 7, 151.06696999677615),
    ("MAYDHYVAI", "MAYDRYVAI", 5, 39.51379164064941),
    ("TFMVMAYDHYV", "TFMVMAYDRYV", 9, 71.88347753170533),
    ("FMVMAYDHYV", "FMVMAYDRYV", 8, 151.06696999677615),
    ("FMVMAYDHYVA", "FMVMAYDRYVA", 8, 97.08443341137836),
    ("VMAYDHYV", "VMAYDRYV", 6, 163.93193604326314),
]

# Exact training-set feature vectors and Final_gbm_model.rds$finalModel$fit values.
TRAINING_FIT_CASES = [
    ([0, 0, 0, 0, 1, 0, 0], 34.773692528043263),
    ([0, 0, 0, 0, 0, 0, 1], 54.975769619233489),
    ([0, 0, 0, 0, 0, 0, 0], 13.169979682731192),
    ([0, 1, 1, 1, 1, 0, 1], 228.04178818298107),
]


def test_neoag_gbm_model_metadata_and_checksum():
    model = load_neoag_gbm_model()
    assert model["n_trees"] == 150
    assert model["interaction_depth"] == 2
    assert model["shrinkage"] == pytest.approx(0.1)
    assert model["feature_names"] == NEOAG_GBM_FEATURE_NAMES
    assert len(model["trees"]) == 150
    assert NeoAgGBM.predictor_version == "smith2019-gbm@" + MODEL_SHA256[:12]


def test_neoag_gbm_reproduces_r_training_fit_within_tolerance():
    matrix = np.array([row for row, _ in TRAINING_FIT_CASES], dtype=np.float64)
    expected = np.array([fit for _, fit in TRAINING_FIT_CASES], dtype=np.float64)
    actual = score_neoag_gbm_matrix(matrix)
    assert np.max(np.abs(actual - expected)) < 1e-11


@pytest.mark.parametrize("mut,ref,pos,expected", TCGA_REFERENCE_CASES)
def test_neoag_gbm_matches_r_on_tcga_examples(mut, ref, pos, expected):
    assert derive_snv_variant_position(mut, ref) == pos
    assert neoag_gbm_score(mut, ref) == pytest.approx(expected, abs=1e-10)
    assert neoag_gbm_score(mut, ref, variant_position=pos) == pytest.approx(
        expected, abs=1e-10)


def test_neoag_gbm_feature_extraction_semantics():
    # P1='V', last='V' (also Small), ref at pos 6='R' (Basic, not Small),
    # mut at pos 6='H' (not Small -> delta=0), K in P1..P1 ('V' -> 0), V in P1..3 (1)
    feats = extract_neoag_gbm_features("VMAYDHYV", "VMAYDRYV", variant_position=6)
    assert feats.tolist() == [1.0, 1.0, 1.0, 1.0, 0.0, 0.0, 1.0]

    # Relative_site_1_K checks positions 1..(L-7): for 9-mer P1..P2; for 10-mer P1..P3
    feats_9 = extract_neoag_gbm_features("KLKNLDPFL", "ELKNLDPFL", variant_position=1)
    assert feats_9[5] == 1.0  # K at P1
    feats_10 = extract_neoag_gbm_features("AAKTAGREEY", "AAKTAGQEEY", variant_position=7)
    assert feats_10[5] == 1.0  # K at P3 is within 1..(10-7)=1..3

    # Mutated_position_change_of_Small_feature: mut Small (A) - ref non-Small (R) = +1
    feats_gain = extract_neoag_gbm_features("AAAAAFAAA", "AAAAAFARA", variant_position=8)
    assert feats_gain[4] == 1.0
    # Mutated_position_change_of_Small_feature: mut non-Small (R) - ref Small (A) = -1
    feats_loss = extract_neoag_gbm_features("AAAAAFARA", "AAAAAFAAA", variant_position=8)
    assert feats_loss[4] == -1.0


def test_neoag_gbm_predictor_api_and_dataframe():
    predictor = NeoAgGBM()
    assert predictor.kind_support() == {
        Kind.immunogenicity: {"mhc_dependence": "none", "mhc_class": "I"},
    }
    muts = [row[0] for row in TCGA_REFERENCE_CASES[:4]]
    refs = [row[1] for row in TCGA_REFERENCE_CASES[:4]]
    expected = [row[3] for row in TCGA_REFERENCE_CASES[:4]]

    results = predictor.predict(muts, reference_peptides=refs)
    assert len(results) == len(muts)
    for res, mut, exp in zip(results, muts, expected):
        pred = res.immunogenicity
        assert pred is not None
        assert pred.kind == Kind.immunogenicity
        assert pred.allele == ""
        assert pred.peptide == mut
        assert pred.predictor_name == "neoag_gbm"
        assert pred.predictor_version == predictor.predictor_version
        assert pred.weights_sha256 == MODEL_SHA256
        assert pred.measurement_context.score_semantics == "smith2019-gbm-raw-immunogenicity"
        assert pred.score == pytest.approx(exp, abs=1e-10)

    # Tuple input API (with and without explicit variant position)
    tuple_results = predictor.predict(
        [(muts[0], refs[0]), (muts[1], refs[1], TCGA_REFERENCE_CASES[1][2])])
    assert [r.immunogenicity.score for r in tuple_results] == pytest.approx(
        expected[:2], abs=1e-10)

    # Single string pair
    single = predictor.predict(muts[0], reference_peptides=refs[0])
    assert len(single) == 1
    assert single[0].immunogenicity.score == pytest.approx(expected[0], abs=1e-10)

    # Empty input
    assert predictor.predict([], reference_peptides=[]) == []
    assert predictor.predict_dataframe([], reference_peptides=[]).empty

    # DataFrame output
    df = predictor.predict_dataframe(muts[:2], reference_peptides=refs[:2])
    assert list(df["peptide"]) == muts[:2]
    assert list(df["score"]) == pytest.approx(expected[:2], abs=1e-10)


def test_neoag_gbm_validation_errors():
    predictor = NeoAgGBM()
    with pytest.raises(ValueError, match="reference_peptides"):
        predictor.predict(["MVMAYDHYV"])
    with pytest.raises(ValueError, match="length 8-11"):
        neoag_gbm_score("MVMAYDH", "MVMAYDR")
    with pytest.raises(ValueError, match="length 8-11"):
        neoag_gbm_score("MVMAYDHYVAAA", "MVMAYDRYVAAA")
    with pytest.raises(UnsupportedResidueError):
        neoag_gbm_score("MVMAXDHYV", "MVMAXDRYV")
    with pytest.raises(ValueError, match="same length"):
        derive_snv_variant_position("MVMAYDHYV", "MVMAYDRYVA")
    with pytest.raises(ValueError, match="exactly 1 substituted residue"):
        derive_snv_variant_position("MVMAYDHYV", "MVMAYDHYV")
    with pytest.raises(ValueError, match="exactly 1 substituted residue"):
        derive_snv_variant_position("AVMAYDHYV", "MVMAYDRYV")
    with pytest.raises(ValueError, match="variant_position"):
        extract_neoag_gbm_features("MVMAYDHYV", "MVMAYDRYV", variant_position=0)
    with pytest.raises(ValueError, match="variant_position"):
        extract_neoag_gbm_features("MVMAYDHYV", "MVMAYDRYV", variant_position=10)
    with pytest.raises(ValueError, match="reference_peptides length"):
        predictor.predict(["MVMAYDHYV", "YEHNNKLVT"], reference_peptides=["MVMAYDRYV"])


@pytest.mark.parametrize("ref,position,match", [
    ("MVMAYDRYV", 6, "variant_position 6.*position 7"),
    ("MVMAYDHYV", 7, "exactly 1 substituted"),
    ("AVMAYDRYV", 7, "exactly 1 substituted"),
])
def test_explicit_position_cannot_bypass_pair_validation(ref, position, match):
    with pytest.raises(ValueError, match=match):
        NeoAgGBM().predict([("MVMAYDHYV", ref, position)])
