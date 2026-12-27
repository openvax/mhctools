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

"""Synthetic random MHC binding predictor for testing and pipeline prototyping."""

import random

from . import __version__
from ._validation import sequence_list
from .base_predictor import BasePredictor, DEFAULT_CLASS_I_PEPTIDE_LENGTHS
from .binding_prediction import BindingPrediction
from .binding_prediction_collection import BindingPredictionCollection


class RandomBindingPredictor(BasePredictor):
    """Dummy binding predictor that generates random scores, affinities, and ranks.

    Useful for unit testing and exercising downstream pipelines without
    installing an external predictor binary or model weights.

    Parameters
    ----------
    alleles : iterable of str, optional
        MHC alleles to emit predictions for. Defaults to ``["HLA-A*02:01"]``.
    default_peptide_lengths : iterable of int, optional
        Default peptide lengths for protein scanning. Defaults to ``[8, 9, 10, 11, 12]``.
    """

    predictor_version = __version__

    def __init__(
            self,
            alleles=None,
            default_peptide_lengths=None):
        if alleles is None:
            alleles = ['HLA-A*02:01']
        if default_peptide_lengths is None:
            default_peptide_lengths = list(DEFAULT_CLASS_I_PEPTIDE_LENGTHS)
        BasePredictor.__init__(
            self,
            alleles=alleles,
            default_peptide_lengths=default_peptide_lengths)

    def predict_peptides(self, peptides):
        return BindingPredictionCollection([
            BindingPrediction(
                allele=allele,
                peptide=p,
                score=random.random(),
                affinity=(1.0 - random.random()) * 10000.0,
                percentile_rank=random.randint(0, 99),
                prediction_method_name="random")
            for p in sequence_list(peptides)
            for allele in self.alleles
        ])
