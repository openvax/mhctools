# Copyright (c) 2017. Mount Sinai School of Medicine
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

"""Serializable collection of legacy :class:`BindingPrediction` records."""

import pandas as pd
from sercol import Collection

from .binding_prediction import BindingPrediction
from .pred import Kind, PeptideResult


class BindingPredictionCollection(Collection):
    """Collection of :class:`BindingPrediction` objects with DataFrame and Prediction conversions."""

    def to_dataframe(
            self,
            columns=BindingPrediction.fields + ("length",)):
        """
        Converts collection of BindingPrediction objects to DataFrame
        """
        return pd.DataFrame.from_records(
            [tuple([getattr(x, name) for name in columns]) for x in self],
            columns=columns)

    def to_preds(self, kind=Kind.pMHC_affinity, predictor_version=""):
        """Convert all BindingPredictions to Prediction objects.

        Returns a list of Prediction (not grouped into PeptideResult, since
        BindingPredictionCollection has no peptide-position grouping).
        ``predictor_version`` supplies the owning model's provenance, which
        the legacy rows cannot represent; omission leaves it unknown.
        """
        return [bp.to_pred(kind=kind, predictor_version=predictor_version) for bp in self]

    def to_peptide_preds(self, kind=Kind.pMHC_affinity, predictor_version=""):
        """Convert to a list of PeptideResult, grouped by (peptide, offset, source).

        Each PeptideResult contains all alleles for one peptide position.
        ``predictor_version`` supplies the owning model's provenance, which
        the legacy rows cannot represent; omission leaves it unknown.
        """
        from collections import defaultdict
        groups = defaultdict(list)
        for bp in self:
            key = (bp.peptide, bp.offset, bp.source_sequence_name)
            groups[key].append(bp.to_pred(kind=kind, predictor_version=predictor_version))
        return [PeptideResult(preds=tuple(preds)) for preds in groups.values()]
