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

"""Multi-sample prediction runner across per-sample MHC allele sets."""

import inspect

from ._validation import scan_lengths, split_allele_inputs
from .allele_normalization import normalize_allele_name_or_raw
from .base_predictor import _check_flank_inputs
from .pred import PeptideResult, sample_results_dataframe


def _predict_with_optional_flanks(predictor, peptides, n_flanks=None, c_flanks=None):
    if n_flanks is None and c_flanks is None:
        return predictor.predict(peptides)
    sig = inspect.signature(predictor.predict)
    params = sig.parameters
    accepts_var_kw = any(
        p.kind == inspect.Parameter.VAR_KEYWORD for p in params.values())
    kwargs = {}
    if n_flanks is not None and (accepts_var_kw or "n_flanks" in params):
        kwargs["n_flanks"] = n_flanks
    if c_flanks is not None and (accepts_var_kw or "c_flanks" in params):
        kwargs["c_flanks"] = c_flanks
    return predictor.predict(peptides, **kwargs)


def _slice_peptide_result(result, ordered_alleles):
    """Filter one PeptideResult to a sample's alleles in the sample's allele order."""
    allele_order = {allele: idx for idx, allele in enumerate(ordered_alleles)}
    by_allele = {allele: [] for allele in ordered_alleles}
    allele_free = []
    for pred in result.preds:
        if not pred.allele:
            allele_free.append(pred)
        elif pred.allele in allele_order:
            by_allele[pred.allele].append(pred)
    selected = []
    for allele in ordered_alleles:
        selected.extend(by_allele[allele])
    selected.extend(allele_free)
    return PeptideResult(preds=tuple(selected))


class MultiSample:
    """
    Run a predictor across multiple samples, each with its own alleles.

    For single-allele predictors (where every supported prediction kind has
    ``mhc_dependence`` in ``{"single_allele", "none"}``), the predictor is
    instantiated once over the deduplicated union of alleles across all
    samples and sliced back to each sample's allele list. Haplotype-aware
    predictors run once per sample to preserve joint allele competition.

    Parameters
    ----------
    samples : dict
        Mapping of sample_name -> list of allele strings.
        Example: {"pat001": ["HLA-A*02:01", "HLA-B*07:02"],
                  "pat002": ["HLA-A*01:01", "HLA-B*08:01"]}

    predictor_class : class
        A predictor class (e.g. NetMHCpan41) that accepts an ``alleles``
        keyword argument.

    **predictor_kwargs
        Additional keyword arguments forwarded to the predictor constructor.
    """

    def __init__(self, samples, predictor_class, **predictor_kwargs):
        self.samples = samples
        self.predictor_class = predictor_class
        self.predictor_kwargs = predictor_kwargs

    def _make_predictor(self, alleles):
        return self.predictor_class(alleles=alleles, **self.predictor_kwargs)

    def _try_shared_single_allele_plan(self):
        """Return ``(combined_predictor, sample_canonical_alleles)`` when pooling is safe."""
        if len(self.samples) <= 1:
            return None
        # Predictors with haplotype auto-switching (e.g. MHCflurry / Class1Presentation)
        # change semantics once pooled alleles cross max_haplotype_alleles unless
        # per_allele mode was explicitly requested.
        if (getattr(self.predictor_class, "max_haplotype_alleles", None) is not None
                and self.predictor_kwargs.get("presentation_allele_mode") != "per_allele"):
            return None

        raw_by_sample = {}
        for sample_name, alleles in self.samples.items():
            parsed = split_allele_inputs(alleles)
            if not parsed:
                return None
            raw_by_sample[sample_name] = parsed

        union_raw = list(dict.fromkeys(
            allele
            for allele_list in raw_by_sample.values()
            for allele in allele_list
        ))
        combined = self._make_predictor(union_raw)
        kind_support_fn = getattr(combined, "kind_support", None)
        if not callable(kind_support_fn):
            return None
        support = kind_support_fn()
        if not support or not all(
                info.get("mhc_dependence") in ("single_allele", "none")
                for info in support.values()):
            return None

        combined_alleles = set(getattr(combined, "alleles", ()))
        if not combined_alleles:
            return None

        sample_canonical = {}
        for sample_name, raw_alleles in raw_by_sample.items():
            resolved = []
            for raw in raw_alleles:
                if raw in combined_alleles:
                    canon = raw
                else:
                    try:
                        canon = normalize_allele_name_or_raw(raw)
                    except ValueError:
                        return None
                    if canon not in combined_alleles:
                        return None
                if canon not in resolved:
                    resolved.append(canon)
            sample_canonical[sample_name] = resolved
        return combined, sample_canonical

    # --- peptide predictions ---

    def predict(self, peptides, n_flanks=None, c_flanks=None):
        """
        Predict across every sample, validating optional aligned flanks.

        Returns
        -------
        dict mapping sample_name -> list of PeptideResult
        """
        peptides, n_flanks, c_flanks = _check_flank_inputs(
            peptides, n_flanks, c_flanks)
        plan = self._try_shared_single_allele_plan()
        if plan is not None:
            combined, sample_canonical = plan
            shared = _predict_with_optional_flanks(
                combined, peptides, n_flanks=n_flanks, c_flanks=c_flanks)
            return {
                sample_name: [
                    _slice_peptide_result(result, sample_canonical[sample_name])
                    for result in shared
                ]
                for sample_name in self.samples
            }
        results = {}
        for sample_name, alleles in self.samples.items():
            predictor = self._make_predictor(alleles)
            results[sample_name] = _predict_with_optional_flanks(
                predictor, peptides, n_flanks=n_flanks, c_flanks=c_flanks)
        return results

    def predict_dataframe(self, peptides, n_flanks=None, c_flanks=None):
        """predict() flattened to a DataFrame with sample_name column."""
        return sample_results_dataframe(
            self.predict(peptides, n_flanks=n_flanks, c_flanks=c_flanks))

    # --- protein scanning ---

    def predict_proteins(self, sequence_dict, peptide_lengths=None):
        """
        Returns
        -------
        dict mapping sample_name -> {sequence_name: list of PeptideResult}
        """
        if peptide_lengths is not None:
            peptide_lengths = scan_lengths(peptide_lengths)
        plan = self._try_shared_single_allele_plan()
        if plan is not None:
            combined, sample_canonical = plan
            shared = combined.predict_proteins(
                sequence_dict, peptide_lengths=peptide_lengths)
            return {
                sample_name: {
                    seq_name: [
                        _slice_peptide_result(result, sample_canonical[sample_name])
                        for result in seq_results
                    ]
                    for seq_name, seq_results in shared.items()
                }
                for sample_name in self.samples
            }
        results = {}
        for sample_name, alleles in self.samples.items():
            predictor = self._make_predictor(alleles)
            results[sample_name] = predictor.predict_proteins(
                sequence_dict, peptide_lengths=peptide_lengths)
        return results

    def predict_proteins_dataframe(self, sequence_dict, peptide_lengths=None):
        """predict_proteins() flattened to a DataFrame with sample_name column."""
        return sample_results_dataframe(
            self.predict_proteins(sequence_dict, peptide_lengths))
