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

"""Legacy peptide-MHC binding prediction record type."""

from math import log
from serializable import Serializable

from .pred import Prediction, Kind, finite_number_or_none


class BindingPrediction(Serializable):
    """Legacy prediction record for a single peptide-MHC binding result.

    Stores binding score, predicted IC50 affinity, percentile rank, and
    source sequence coordinates. Use `to_pred()` to convert to the
    unified `Prediction` representation.
    """

    def __init__(
            self,
            peptide,
            allele,
            score=None,
            percentile_rank=None,
            affinity=None,
            source_sequence_name=None,
            offset=0,
            prediction_method_name=""):
        """
        Parameters
        ----------
        peptide : str
            Short amino acid sequence

        allele : str
            HLA allele, e.g. HLA-A*02:01

        score : float
            Continuous prediction of peptide-MHC binding where larger values
            indicate either higher affinity or higher probability. For affinity
            predictors this can be 1-log(IC50)/log(max_IC50). For mass spec
            predictors this can be the probability of detection.

        percentile_rank : float
            Percentile rank of the score

        affinity : float
            Predicted binding affinity IC50

        source_sequence_name : str
            Name of sequence from which peptide was extracted

        offset : int
            Base0 starting position in source sequence that all epitopes were
            extracted from

        prediction_method_name : str, optional
            Name of predictor used to generate this prediction.
        """
        self.source_sequence_name = source_sequence_name
        self.offset = offset
        self.allele = allele
        self.peptide = peptide

        affinity = finite_number_or_none("affinity", affinity)
        if affinity is not None and affinity <= 0:
            raise ValueError(f"Expected positive affinity for {peptide}, got {affinity}")
        if score is None and affinity is not None:
            # make an ascending score by taking 1-log_50k (IC50)
            score = 1.0 - (log(affinity) / log(50000))

        self.score = finite_number_or_none("score", score)
        self.percentile_rank = finite_number_or_none("percentile_rank", percentile_rank)
        self.affinity = affinity
        self.prediction_method_name = prediction_method_name

    def __str__(self):
        format_string = (
            "BindingPrediction("
            "peptide='%s', "
            "allele='%s', "
            "score=%s, "
            "percentile_rank=%s, "
            "affinity=%s, "
            "source_sequence_name=%s, "
            "offset=%d, "
            "prediction_method_name='%s')")
        return format_string % (
                self.peptide,
                self.allele,
                ("None" if self.score is None else '%0.3f' % self.score),
                ("None" if self.percentile_rank is None else '%0.3f' % self.percentile_rank),
                ("None" if self.affinity is None else '%0.3f' % self.affinity),
                ("None" if self.source_sequence_name is None else "'%s'" % self.source_sequence_name),
                self.offset,
                self.prediction_method_name)

    def clone_with_updates(self, **kwargs):
        """Returns new BindingPrediction with updated fields"""
        fields_dict = self.to_dict()
        fields_dict.update(kwargs)
        return BindingPrediction(**fields_dict)

    def __repr__(self):
        return str(self)

    @property
    def length(self):
        """Length of peptide, preserved for backwards compatibility"""
        return len(self.peptide)

    @property
    def value(self):
        """Alias for affinity preserved for backwards compatibility"""
        return self.affinity

    @property
    def elution_score(self):
        """
        Deprecated alias of `score` from when we only considered
        predictors of peptide-MHC binding affinity.

        Returns
        -------
        float
        """
        return self.score


    fields = (
        "source_sequence_name",
        "offset",
        "peptide",
        "allele",
        "score",
        "affinity",
        "percentile_rank",
        "prediction_method_name"
    )

    def to_tuple(self):
        return (
            self.source_sequence_name,
            self.offset,
            self.peptide,
            self.allele,
            self.score,
            self.affinity,
            self.percentile_rank,
            self.prediction_method_name)

    def to_dict(self):
        return {k: v for (k, v) in zip(self.fields, self.to_tuple())}

    def __eq__(self, other):
        return (
            other.__class__ is BindingPrediction and
            self.to_tuple() == other.to_tuple())

    def __hash__(self):
        return hash(self.to_tuple())

    def __lt__(self, other):
        return self.value < other.value

    def to_pred(self, kind=Kind.pMHC_affinity, predictor_version="", *, model_identity=None):
        """Convert to a Prediction object.

        Parameters
        ----------
        kind : Kind
            What this prediction measures. Defaults to pMHC_affinity since
            most BindingPrediction objects represent binding affinity.
        predictor_version : str, optional
            Provenance supplied by the owning predictor. Legacy binding
            predictions have no version field; omission leaves it unknown.
        model_identity : ModelIdentity, optional
            Software and weights captured by the owning predictor.

        Notes
        -----
        ``Prediction.value`` normally comes from ``affinity`` (IC50 nM). The
        exception is ``pMHC_stability``: NetMHCstabpan has no affinity column
        and reports ``Thalf(h)`` as its score, so the hours that
        ``VALUE_UNITS`` promises for that kind are read from ``score``. The
        legacy ``affinity`` attribute is deliberately left alone -- it is
        documented as a binding affinity, and writing a duration into it would
        silently change units for ``predict_peptides`` and ``to_dataframe``
        callers.
        """
        value = self.affinity if kind == Kind.pMHC_affinity else None
        if kind == Kind.pMHC_stability:
            value = self.score
        return Prediction(
            kind=kind,
            score=self.score,
            peptide=self.peptide,
            allele=self.allele or "",
            value=value,
            percentile_rank=self.percentile_rank,
            source_sequence_name=self.source_sequence_name,
            offset=self.offset,
            predictor_name=self.prediction_method_name,
            predictor_version=predictor_version,
            **(model_identity.identity_fields() if model_identity is not None else {}),
        )

    @classmethod
    def from_pred(cls, pred):
        """Keep nM in affinity and represent stability hours in the legacy score."""
        score = pred.score
        if pred.kind == Kind.pMHC_stability and pred.value is not None:
            if score is not None and score != pred.value:
                raise ValueError("Legacy stability cannot store separate score and hours")
            score = pred.value
        return cls(
            peptide=pred.peptide,
            allele=pred.allele,
            score=score,
            affinity=pred.value if pred.kind == Kind.pMHC_affinity else None,
            percentile_rank=pred.percentile_rank,
            source_sequence_name=pred.source_sequence_name,
            offset=pred.offset,
            prediction_method_name=pred.predictor_name,
        )
