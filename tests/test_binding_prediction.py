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

import pytest

from mhctools.binding_prediction import BindingPrediction
from .common import eq_


@pytest.mark.parametrize("score", [None, 0.0, 0.75])
def test_legacy_elution_score_tracks_score(score):
    prediction = BindingPrediction("SIINFEKL", "H-2-K-b", score=score)
    assert prediction.elution_score == score
    prediction.score = 0.25
    assert prediction.elution_score == 0.25


def test_binding_prediction_fields():
    bp = BindingPrediction(
            source_sequence_name="seq",
            offset=0,
            peptide="SIINFEKL",
            allele="H-2-K-d",
            affinity=200.0,
            percentile_rank=0.3)
    eq_(bp.source_sequence_name, "seq")
    eq_(bp.offset, 0)
    eq_(bp.peptide, "SIINFEKL")
    eq_(bp.allele, "H-2-K-d")
    eq_(bp.affinity, 200.0)
    eq_(bp.percentile_rank, 0.3)

def test_binding_prediction_str_repr():
    bp = BindingPrediction(
            source_sequence_name="seq",
            offset=0,
            peptide="SIINFEKL",
            allele="H-2-K-d",
            affinity=200.0,
            percentile_rank=0.3)
    eq_(str(bp), repr(bp))
    assert "SIINFEKL" in str(bp)
    assert "200.0" in str(bp)

def test_binding_predicton_eq():
    bp1 = BindingPrediction(
        source_sequence_name="seq",
        offset=0,
        peptide="SIINFEKL",
        allele="H-2-K-d",
        affinity=200.0,
        percentile_rank=0.3)
    bp2 = BindingPrediction(
        source_sequence_name="seq",
        offset=0,
        peptide="SIINFEKLY",
        allele="H-2-K-d",
        affinity=5000.0,
        percentile_rank=9.3)
    eq_(bp1, bp1)
    eq_(bp2, bp2)
    assert bp1 != bp2

def test_binding_predicton_hash():
    bp1 = BindingPrediction(
        source_sequence_name="seq",
        offset=0,
        peptide="SIINFEKL",
        allele="H-2-K-d",
        affinity=200.0,
        percentile_rank=0.3)
    bp2 = BindingPrediction(
        source_sequence_name="seq",
        offset=0,
        peptide="SIINFEKLY",
        allele="H-2-K-d",
        affinity=5000.0,
        percentile_rank=9.3)
    eq_(hash(bp1), hash(bp1))
    assert hash(bp1) != hash(bp2)


@pytest.mark.parametrize("value", [-1, 0, float("nan"), float("inf"), True])
@pytest.mark.parametrize("score", [None, 0.95])
def test_invalid_affinity_rejected_even_with_an_explicit_score(value, score):
    from mhctools import Kind, Prediction

    with pytest.raises(ValueError, match="affinity"):
        BindingPrediction("SIINFEKLA", "HLA-A*02:01", score=score, affinity=value)
    with pytest.raises(ValueError, match="affinity|value"):
        Prediction(kind=Kind.pMHC_affinity, peptide="SIINFEKLA", score=score, value=value)


def test_binding_prediction_preserves_missing_zero_and_stability_units():
    from mhctools import Kind, Prediction

    missing = BindingPrediction("SIINFEKLA", "HLA-A*02:01").to_pred()
    assert missing.score is None and missing.measurement_context.status == "missing"
    zero = BindingPrediction("SIINFEKLA", "HLA-A*02:01", score=0).to_pred()
    assert zero.score == 0 and zero.measurement_context.status == "available"
    stability = Prediction(kind=Kind.pMHC_stability, peptide="SIINFEKLA", score=4.5, value=4.5)
    legacy = BindingPrediction.from_pred(stability)
    assert legacy.affinity is None and legacy.score == 4.5
    assert legacy.to_pred(Kind.pMHC_stability).value == 4.5
    affinity = BindingPrediction("SIINFEKLA", "HLA-A*02:01", affinity=500.0)
    assert BindingPrediction.from_pred(affinity.to_pred()).affinity == 500
    assert affinity.to_pred(Kind.pMHC_presentation).value is None
