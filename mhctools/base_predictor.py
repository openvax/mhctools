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

"""Abstract base class and shared peptide-scanning helpers for MHC predictors."""

from __future__ import annotations

import logging
import warnings
from collections import defaultdict, namedtuple
from collections.abc import Iterable, Sequence
from dataclasses import replace
from numbers import Integral

from ._validation import (
    require_items,
    require_type,
    scan_lengths,
    sequence_list,
    split_allele_inputs,
)
from .allele_normalization import (
    normalize_allele_name,
    normalize_allele_name_or_raw,
)

from .unsupported_allele import UnsupportedAllele
from .unsupported_residue import (
    UnsupportedResidueError,
    remap_unsupported_residue_indices,
)
from .binding_prediction_collection import BindingPredictionCollection
from .pred import (
    Kind,
    PeptideResult,
    aligned_peptide_results,
    peptide_results_dataframe,
)

logger = logging.getLogger(__name__)

# Default Class I peptide scan lengths (8-12mers) for predictors that natively
# support 8-12 residue peptides. Legacy allele-specific binaries (NetMHC 3/4,
# NetMHCcons, SMM) keep tighter per-tool defaults so unsupported lengths do not
# break alleles lacking matrices.
DEFAULT_CLASS_I_PEPTIDE_LENGTHS: tuple[int, ...] = (8, 9, 10, 11, 12)

PeptideContext = namedtuple(
    "PeptideContext",
    ["source_sequence_name", "offset", "peptide", "n_flank", "c_flank"])


def _normalize_sequence_dict(sequence_dict):
    if isinstance(sequence_dict, str):
        return {"seq": sequence_dict}
    if isinstance(sequence_dict, (list, tuple)):
        sources = {seq: seq for seq in sequence_dict}
        if len(sources) != len(sequence_dict):
            raise ValueError(
                "Repeated sequences require a mapping with distinct source names")
        return sources
    return sequence_dict


def _check_flank_inputs(
        peptides: Iterable[str],
        n_flanks: Iterable[str] | None = None,
        c_flanks: Iterable[str] | None = None,
) -> tuple[list[str], list[str] | None, list[str] | None]:
    peptide_list = sequence_list(peptides)

    def _check_flanks(name, flanks):
        if flanks is None:
            return None
        flank_list = sequence_list(flanks)
        require_items(flank_list, str, name)
        if len(flank_list) != len(peptide_list):
            raise ValueError(
                "%s must have one entry per peptide, got %d flank(s) for "
                "%d peptide(s)" % (name, len(flank_list), len(peptide_list)))
        return flank_list

    return (
        peptide_list,
        _check_flanks("n_flanks", n_flanks),
        _check_flanks("c_flanks", c_flanks),
    )


def _peptide_contexts(
        sequence_dict,
        peptide_lengths,
        flank_length=0,
        n_flank_length=None,
        c_flank_length=None,
        skip_residues=frozenset()):
    if n_flank_length is None:
        n_flank_length = flank_length
    if c_flank_length is None:
        c_flank_length = flank_length
    peptide_lengths = scan_lengths(peptide_lengths)

    contexts = []
    for name, sequence in sequence_dict.items():
        for peptide_length in peptide_lengths:
            for i in range(len(sequence) - peptide_length + 1):
                peptide = sequence[i:i + peptide_length]
                if skip_residues and not skip_residues.isdisjoint(peptide):
                    continue
                if n_flank_length or c_flank_length:
                    n_flank = sequence[max(0, i - n_flank_length):i]
                    c_flank = sequence[
                        i + peptide_length:
                        i + peptide_length + c_flank_length]
                else:
                    n_flank = ""
                    c_flank = ""
                contexts.append(PeptideContext(
                    source_sequence_name=name,
                    offset=i,
                    peptide=peptide,
                    n_flank=n_flank,
                    c_flank=c_flank,
                ))
    return contexts


class BasePredictor:
    """
    Base class for all MHC binding predictors.
    """
    uses_flanking_sequences = False
    skip_window_residues = frozenset()
    flank_length = 15
    n_flank_length = None
    c_flank_length = None
    mhc_class = "I"
    mhc_dependence = "single_allele"

    def __init__(
            self,
            alleles: str | Iterable[str] | None = None,
            valid_alleles: Sequence[str] | set[str] | None = None,
            default_peptide_lengths: int | Iterable[int] | None = None,
            min_peptide_length: int | None = 8,
            max_peptide_length: int | None = None,
            allow_X_in_peptides: bool = False,
            allow_lowercase_in_peptides: bool = False,
            keep_unparseable_alleles: bool = False) -> None:
        """
        Parameters
        ----------
        alleles : list
            List of strings containing names of HLA alleles we're
            making predictions for. Example:
                ["HLA-A*02:01", "HLA-B*07:02"]

        valid_alleles : list, optional
            If given, constrain HLA alleles to be contained within
            this set.

        default_peptide_lengths : list of int, optional
            When making predictions across subsequences of protein sequences,
            what peptide lengths to predict for.

        min_peptide_length : int
            Shortest peptide this predictor can handle

        max_peptide_length : int
            Longest peptide this predictor can handle

        allow_X_in_peptides : bool
            Allow unknown amino acids in peptide sequences

        allow_lowercase_in_peptides : bool
            Allow lowercase letters in peptide sequences

        keep_unparseable_alleles : bool
            If True, keep allele names our normalizer can't parse verbatim
            instead of raising (used by command-line predictors that validate
            against the tool's own supported-allele list, so that non-human
            alleles like H-2-Qa1 or BoLA-amani.1 can still be requested).
        """
        # alleles is optional: a predictor built without one can still score
        # explicit (peptide, allele) pairs via predict_pairs(). The
        # allele-consuming predict()/predict_peptides() path guards on empty.
        alleles = split_allele_inputs(alleles)
        self.alleles = self._check_hla_alleles(
            alleles, valid_alleles, keep_unparseable=keep_unparseable_alleles)

        if default_peptide_lengths is None:
            # Optional: a predictor that only scores explicitly supplied
            # peptides needs no defaults. The protein-scanning path still
            # raises in _check_peptide_lengths when neither explicit nor
            # default lengths are available.
            self.default_peptide_lengths = None
        else:
            if isinstance(default_peptide_lengths, (int, Integral)):
                raw_lengths = [default_peptide_lengths]
            else:
                raw_lengths = list(default_peptide_lengths)
            for index, value in enumerate(raw_lengths):
                if isinstance(value, bool) or not isinstance(value, Integral):
                    raise TypeError(
                        f"default_peptide_lengths: element at index {index} "
                        f"must be int, got {type(value).__name__}")
            self.default_peptide_lengths = scan_lengths(raw_lengths)
        self.min_peptide_length = min_peptide_length
        self.max_peptide_length = max_peptide_length
        self.allow_X_in_peptides = allow_X_in_peptides
        self.allow_lowercase_in_peptides = allow_lowercase_in_peptides

    def __repr__(self):
        return str(self)

    def __str__(self):
        return "%s(alleles=%s, default_peptide_lengths=%s)" % (
            self.__class__.__name__,
            self.alleles,
            self.default_peptide_lengths)

    # --- new API ---

    def predict(self, peptides, n_flanks=None, c_flanks=None):
        """
        Predict for one peptide string or an iterable of sequences.

        n_flanks and c_flanks are accepted for a uniform flank-aware API.
        The default BindingPrediction-based implementation validates but
        ignores them; subclasses that use flanking context should override
        this method and set ``uses_flanking_sequences = True``.

        Returns
        -------
        list of PeptideResult
            One result per input occurrence, in input order. Repeated peptides
            share predictions but have separate result containers.

        Raises
        ------
        ValueError
            If predictions are missing for a requested peptide/allele pair.
        """
        peptide_list, _, _ = _check_flank_inputs(
            peptides, n_flanks, c_flanks)
        # The legacy collection has no input-occurrence identity. Score each
        # distinct peptide once, then expand against the original input list.
        unique_peptides = list(dict.fromkeys(peptide_list))
        try:
            collection = self.predict_peptides(unique_peptides)
        except UnsupportedResidueError as error:
            if len(unique_peptides) != len(peptide_list):
                remapped = remap_unsupported_residue_indices(error, peptide_list)
                if remapped is not error:
                    raise remapped from error.__cause__
            raise
        predictions = collection.to_preds(
            kind=self._default_pred_kind(),
            predictor_version=getattr(self, "predictor_version", ""),
            model_identity=getattr(self, "model_identity", None))
        return self._peptide_results_in_input_order(
            predictions, peptide_list, self.alleles)

    def _peptide_results_in_input_order(self, predictions, peptides, alleles):
        """Expand predictions for distinct peptides into input occurrences."""
        self._check_results(predictions, peptides, alleles)
        by_peptide = defaultdict(list)
        for pred in predictions:
            by_peptide[pred.peptide].append(pred)
        results = []
        for peptide in peptides:
            if peptide not in by_peptide:
                raise ValueError("Missing predictions, example peptide='%s'" % peptide)
            results.append(PeptideResult(preds=tuple(by_peptide[peptide])))
        return results

    def predict_with_flanks(self, peptides, n_flanks, c_flanks):
        """
        Optional flank-aware prediction path.

        The default implementation validates aligned flank lists and falls
        back to ``predict(peptides)`` so predictors that do not use flanking
        context retain their existing behavior. Subclasses whose models use
        flanks should override this method and forward the flanks to the
        underlying predictor.
        """
        peptide_list, _, _ = _check_flank_inputs(peptides, n_flanks, c_flanks)
        return self.predict(peptide_list)

    def predict_dataframe(
            self, peptides, sample_name="", n_flanks=None, c_flanks=None):
        """predict() flattened to a DataFrame."""
        results = self.predict(peptides, n_flanks=n_flanks, c_flanks=c_flanks)
        return peptide_results_dataframe(results, sample_name)

    def protein_flank_lengths(self):
        """Return the configured N- and C-terminal protein-scan window limits.

        Returns
        -------
        tuple of int
            Maximum upstream and downstream residues passed to each peptide
            prediction by :meth:`predict_proteins`. A protein boundary can
            shorten the observed strings; their lengths do not redefine these
            limits. Zero means the corresponding side supplies no residues.
            Predictors that do not use flanks return ``(0, 0)``.

        Notes
        -----
        This is the same resolver used by native protein scanning. Subclasses
        whose loaded models determine the limits should override this method.
        It describes protein-window generation, not a limit on explicit flank
        strings supplied to :meth:`predict_dataframe`.
        """
        if not self.uses_flanking_sequences:
            return (0, 0)
        n_flank_length = (
            self.flank_length
            if self.n_flank_length is None else self.n_flank_length)
        c_flank_length = (
            self.flank_length
            if self.c_flank_length is None else self.c_flank_length)
        return (n_flank_length, c_flank_length)

    def _check_flank_inputs(self, peptides, n_flanks=None, c_flanks=None):
        return _check_flank_inputs(peptides, n_flanks, c_flanks)

    @staticmethod
    def _with_protein_location(pred, context):
        peptide_input = pred.peptide_input
        if peptide_input is not None:
            peptide_input = replace(
                peptide_input,
                source_sequence_name=context.source_sequence_name,
                source_start=context.offset,
            )
        return replace(
            pred,
            n_flank=context.n_flank,
            c_flank=context.c_flank,
            source_sequence_name=context.source_sequence_name,
            offset=context.offset,
            peptide_input=peptide_input,
        )

    def predict_proteins(self, sequence_dict, peptide_lengths=None):
        """
        Scan protein sequences and predict for all subsequences.

        Identical model inputs are predicted once per call, then expanded to
        every original source and offset. For flank-aware predictors, both
        flank strings are part of the input identity.

        Parameters
        ----------
        sequence_dict : dict or str
            Mapping of sequence names to amino acid strings.
            If a string, treated as {"seq": string}.

        peptide_lengths : list of int, optional

        Returns
        -------
        dict mapping sequence_name -> list of PeptideResult
        """
        windows, _ = self.predict_proteins_with_references(
            sequence_dict, peptide_lengths, ())
        return windows

    def predict_proteins_with_references(self, sequence_dict, peptide_lengths, reference_peptides):
        """Score native windows and standalone references in the same model batch.

        Parameters
        ----------
        sequence_dict : dict or str
            Proteins to scan as in :meth:`predict_proteins`.
        peptide_lengths : int, iterable of int or None
            Window lengths for the proteins only.
        reference_peptides : iterable of str
            Additional peptides to score without protein flanks.

        Returns
        -------
        tuple of dict, dict
            Native results by source and reference results by peptide. References
            do not produce extra protein windows or change their ordering.
        """
        sequence_dict = _normalize_sequence_dict(sequence_dict)

        peptide_lengths = self._check_peptide_lengths(peptide_lengths)

        n_flank_length, c_flank_length = self.protein_flank_lengths()
        contexts = _peptide_contexts(
            sequence_dict,
            peptide_lengths,
            n_flank_length=n_flank_length,
            c_flank_length=c_flank_length,
            skip_residues=self.skip_window_residues)

        reference_peptides = sequence_list(reference_peptides)
        if self.uses_flanking_sequences:
            # Source names and offsets describe occurrences, not model inputs.
            # Reusing one result also avoids batch-dependent numerical drift
            # between identical inputs (#626).
            unique_inputs = dict.fromkeys(
                (context.peptide, context.n_flank, context.c_flank)
                for context in contexts)
            references = dict.fromkeys((pep, "", "") for pep in reference_peptides)
            unique_inputs.update(references)
            peptides = [key[0] for key in unique_inputs]
            n_flanks = [key[1] for key in unique_inputs]
            c_flanks = [key[2] for key in unique_inputs]
            flat_preds = self.predict_with_flanks(
                peptides, n_flanks=n_flanks, c_flanks=c_flanks)
            if len(flat_preds) != len(unique_inputs):
                raise ValueError(
                    "%s.predict returned %d result(s) for %d distinct "
                    "flanked peptide input(s)" % (
                        self.__class__.__name__, len(flat_preds),
                        len(unique_inputs)))
            checked = aligned_peptide_results(
                peptides, flat_preds, n_flanks=n_flanks, c_flanks=c_flanks)
            predictions_by_input = dict(zip(unique_inputs, checked, strict=True))
            results = defaultdict(list)
            for context in contexts:
                pp = predictions_by_input[
                    context.peptide, context.n_flank, context.c_flank]
                relocated = PeptideResult(preds=tuple(
                    self._with_protein_location(p, context)
                    for p in pp.preds
                ))
                results[context.source_sequence_name].append(relocated)
            return dict(results), {key[0]: predictions_by_input[key] for key in references}

        # Keep the existing model batch order, then restore each source and
        # offset from the request. Empty results have no peptide to join on.
        peptide_set = {context.peptide for context in contexts}
        refs = dict.fromkeys(reference_peptides)
        peptides = sorted(peptide_set)
        peptides.extend(pep for pep in refs if pep not in peptide_set)
        checked = aligned_peptide_results(peptides, self.predict(peptides))
        by_peptide = dict(zip(peptides, checked, strict=True))
        results = defaultdict(list)
        for context in contexts:
            result = by_peptide[context.peptide]
            results[context.source_sequence_name].append(PeptideResult(preds=tuple(
                self._with_protein_location(p, context) for p in result.preds)))
        return dict(results), {pep: by_peptide[pep] for pep in refs}

    def predict_proteins_dataframe(self, sequence_dict, peptide_lengths=None, sample_name=""):
        """predict_proteins() flattened to a DataFrame."""
        results = self.predict_proteins(sequence_dict, peptide_lengths)
        return peptide_results_dataframe(results, sample_name)

    def _default_pred_kind(self):
        """Override in subclasses to set the Kind for compat conversion."""
        return Kind.pMHC_affinity

    def kind_support(self):
        """Predictor-specific MHC context for supported prediction kinds."""
        return {
            self._default_pred_kind(): {
                "mhc_dependence": "single_allele",
                "mhc_class": self.mhc_class,
            }
        }

    @property
    def supported_kinds(self):
        """Prediction kind strings this predictor can emit."""
        return tuple(self.kind_support())

    # --- deprecated API (still works) ---

    def predict_peptides(self, peptides):
        """
        Deprecated: use predict() instead.

        Given a list of peptide sequences, returns a BindingPredictionCollection.
        """
        raise NotImplementedError(
            "%s must implement predict_peptides" % (self.__class__.__name__,))

    def predict_peptides_dataframe(self, peptides):
        """Deprecated: use predict_dataframe() instead.

        Emits the canonical prediction schema (see ``mhctools.pred.COLUMNS``)
        for parity with ``predict_proteins_dataframe`` / ``predict_dataframe``.
        Previously this returned the legacy BindingPrediction schema
        (``source_sequence_name, offset, peptide, allele, score, affinity,
        percentile_rank, prediction_method_name, length``). That schema lacked
        ``predictor_version``, ``kind``, ``value`` and used
        ``prediction_method_name`` instead of ``predictor_name`` — see #193.
        """
        warnings.warn(
            "predict_peptides_dataframe is deprecated; use predict_dataframe()",
            DeprecationWarning,
            stacklevel=2)
        return self.predict_dataframe(peptides)

    def _check_peptide_lengths(
            self, peptide_lengths: int | Iterable[int] | None = None) -> list[int]:
        """
        If peptide lengths not specified, then try using the default
        lengths associated with this predictor object. If those aren't
        a valid non-empty sequence of integers, then raise an exception.
        Otherwise return the peptide lengths.
        """
        if peptide_lengths is None:
            peptide_lengths = self.default_peptide_lengths

        if peptide_lengths is None:
            raise ValueError(
                "Must either provide 'peptide_lengths' argument "
                "or set 'default_peptide_lengths")
        peptide_lengths = scan_lengths(peptide_lengths)
        for peptide_length in peptide_lengths:
            if (self.min_peptide_length is not None and
                    peptide_length < self.min_peptide_length):
                raise ValueError(
                    "Invalid peptide length %d, shorter than min %d" % (
                        peptide_length,
                        self.min_peptide_length))
            if (self.max_peptide_length is not None and
                    peptide_length > self.max_peptide_length):
                raise ValueError(
                    "Invalid peptide length %d, longer than max %d" % (
                        peptide_length,
                        self.max_peptide_length))
        return peptide_lengths

    def _check_results(self, binding_predictions, peptides, alleles):
        # Avoid materializing the Cartesian product: scan observed pairs once,
        # checking membership against the allele/peptide sets, then compare
        # unique-pair count to the expected total.
        alleles_list = list(alleles)
        peptides_list = list(peptides)
        alleles_set = set(alleles_list)
        peptides_set = set(peptides_list)
        n_expected = len(alleles_set) * len(peptides_set)
        observed = set()
        for bp in binding_predictions:
            pair = (bp.allele, bp.peptide)
            if bp.allele not in alleles_set or bp.peptide not in peptides_set:
                raise ValueError(
                    "Unexpected binding prediction peptide='%s' allele='%s'" % (
                        bp.peptide, bp.allele))
            observed.add(pair)
        # Every observed pair is in alleles_set x peptides_set, so
        # len(observed) <= n_expected; a strict inequality means at least
        # one expected pair is missing.
        if len(observed) < n_expected:
            # Iterate the original lists for a deterministic example pair.
            for a in alleles_list:
                for p in peptides_list:
                    if (a, p) not in observed:
                        raise ValueError(
                            "Missing predictions, example peptide='%s' allele='%s'. "
                            "Expected %d unique pairs, got %d." % (
                                p, a, n_expected, len(observed)))

    def _check_peptide_inputs(self, peptides: Iterable[str]) -> None:
        """
        Check peptide sequences to make sure they are valid for this predictor.
        """
        check_X = not self.allow_X_in_peptides
        check_lower = not self.allow_lowercase_in_peptides
        min_length = self.min_peptide_length
        max_length = self.max_peptide_length
        for index, p in enumerate(peptides):
            require_type(p, str, f"peptides: element at index {index}")
            if not p:
                raise ValueError("Invalid characters in peptide '%s'" % p)
            if not p.isalpha():
                unsupported = {ch for ch in p if not ch.isalpha()}
                if check_X and "X" in p:
                    unsupported.add("X")
                if check_X and not check_lower and "x" in p:
                    unsupported.add("x")
                raise UnsupportedResidueError(
                    "Invalid characters in peptide '%s'" % p,
                    peptides=(p,),
                    residues=unsupported,
                    input_indices=(index,),
                    field="peptide",
                    predictor_name=self.__class__.__name__,
                )
            if check_X and ("X" in p or (not check_lower and "x" in p)):
                unsupported = [ch for ch in ("X", "x") if ch in p and (ch == "X" or not check_lower)]
                raise UnsupportedResidueError(
                    "Invalid character 'X' in peptide '%s'" % p,
                    peptides=(p,),
                    residues=unsupported,
                    input_indices=(index,),
                    field="peptide",
                    predictor_name=self.__class__.__name__,
                )
            if check_lower and not p.isupper():
                raise ValueError("Invalid lowercase letters in peptide '%s'" % p)
            if min_length is not None and len(p) < min_length:
                raise ValueError(
                    "Peptide '%s' too short (%d chars), must be at least %d" % (
                        p, len(p), min_length))
            if max_length is not None and len(p) > max_length:
                raise ValueError(
                    "Peptide '%s' too long (%d chars), must be at most %d" % (
                        p, len(p), max_length))

    def predict_subsequences(
            self,
            sequence_dict,
            peptide_lengths=None):
        """
        Deprecated: use predict_proteins() instead.

        Given a dictionary mapping sequence names to amino acid strings,
        and an optional list of peptide lengths, returns a
        BindingPredictionCollection.
        """
        sequence_dict = _normalize_sequence_dict(sequence_dict)

        peptide_lengths = self._check_peptide_lengths(peptide_lengths)

        contexts = _peptide_contexts(
            sequence_dict, peptide_lengths, skip_residues=self.skip_window_residues)
        peptide_set = {context.peptide for context in contexts}
        peptide_to_contexts = defaultdict(list)
        for context in contexts:
            peptide_to_contexts[context.peptide].append(context)
        peptide_list = sorted(peptide_set)

        binding_predictions = self.predict_peptides(peptide_list)

        # create BindingPrediction objects with sequence name and offset
        results = []
        for binding_prediction in binding_predictions:
            peptide = binding_prediction.peptide
            for context in peptide_to_contexts[peptide]:
                results.append(binding_prediction.clone_with_updates(
                    source_sequence_name=context.source_sequence_name,
                    offset=context.offset))
        self._check_results(
            results,
            peptides=peptide_set,
            alleles=self.alleles)
        return BindingPredictionCollection(results)

    def predict_subsequences_dataframe(
            self,
            sequence_dict,
            peptide_lengths=None):
        """Deprecated: use predict_proteins_dataframe() instead."""
        return self.predict_subsequences(
                sequence_dict=sequence_dict,
                peptide_lengths=peptide_lengths).to_dataframe()

    @staticmethod
    def _check_hla_alleles(
            alleles: Iterable[str],
            valid_alleles: Sequence[str] | set[str] | None = None,
            keep_unparseable: bool = False) -> list[str]:
        """
        Given a list of HLA alleles and an optional list of valid
        HLA alleles, return unique canonical names in first-seen order.

        When keep_unparseable is True, allele names the normalizer can't
        parse are kept verbatim (original case) rather than raising, so a
        caller that validates against the tool's own supported list can still
        accept non-human alleles like H-2-Qa1 or BoLA-amani.1.
        """
        alleles = list(alleles)
        require_items(alleles, str, "MHC alleles")

        # Keep only unique alleles (don't run the predictor twice for a
        # homozygous genotype). When keep_unparseable is set (command-line
        # predictors, which validate against the tool's own -listMHC list),
        # normalize_allele_name_or_raw retains names mhcgnomes can't parse
        # using the same canonical fallback the output parser applies, so a
        # requested allele and its echoed form share one identity. Otherwise
        # normalize_allele_name raises on an unparseable name, as before.
        normalize = normalize_allele_name_or_raw if keep_unparseable else normalize_allele_name
        alleles = list(dict.fromkeys(normalize(a) for a in alleles))
        if valid_alleles is not None:
            valid_set = (
                valid_alleles if isinstance(valid_alleles, (set, frozenset))
                else set(valid_alleles)
            )
            # For some reason netMHCpan drops the '*' in names, so
            # 'HLA-A*03:01' becomes 'HLA-A03:01'
            missing_alleles = [
                allele
                for allele in alleles
                if allele not in valid_set
            ]
            if len(missing_alleles) > 0:
                raise UnsupportedAllele(
                    "Unsupported HLA alleles: %s" % missing_alleles)

        return alleles
