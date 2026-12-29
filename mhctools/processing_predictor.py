# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

"""
Base class for antigen-processing predictors and built-in scoring functions.

Scoring functions
-----------------
A scoring function combines three components extracted from a per-position
cleavage profile into a single peptide-level score::

    score = scoring(c_term, n_term, internal_probs)

*c_term* (float)
    Cleavage probability after the peptide's last residue.
*n_term* (float or None)
    Cleavage probability after the residue immediately upstream of the
    peptide. ``None`` when the peptide starts at position 0 (no upstream
    residue).
*internal_probs* (list of float)
    Cleavage probabilities at positions *within* the peptide (excluding
    the C-terminal position). Cleavage at any of these would destroy the
    peptide.
"""

from collections import defaultdict
from numbers import Integral

from ._validation import scan_lengths, validate_flank_length
from .base_predictor import (
    DEFAULT_CLASS_I_PEPTIDE_LENGTHS,
    _check_flank_inputs,
    _normalize_sequence_dict,
)
from .pred import (
    Kind,
    PeptideResult,
    Prediction,
    peptide_results_dataframe,
)


# ------------------------------------------------------------------
# Built-in scoring functions
# ------------------------------------------------------------------

def _geomean(*values):
    product = 1.0
    for v in values:
        product *= v
    return product ** (1.0 / len(values))


def score_cterm(c_term, n_term, internal):
    """C-terminal cleavage probability only."""
    return c_term


def score_nterm_cterm(c_term, n_term, internal):
    """Geometric mean of N- and C-terminal cleavage.

    Falls back to C-terminal only when *n_term* is ``None``.
    """
    if n_term is None:
        return c_term
    return _geomean(c_term, n_term)


def score_cterm_anti_max_internal(c_term, n_term, internal):
    """``c_term * (1 - max(internal))``."""
    max_i = max(internal) if internal else 0.0
    return c_term * (1.0 - max_i)


def score_cterm_anti_mean_internal(c_term, n_term, internal):
    """``c_term * (1 - mean(internal))``."""
    mean_i = sum(internal) / len(internal) if internal else 0.0
    return c_term * (1.0 - mean_i)


def score_nterm_cterm_anti_max_internal(c_term, n_term, internal):
    """Geometric mean of C-term, N-term, and ``1 - max(internal)``.

    N-term is omitted from the mean when ``None``.
    """
    max_i = max(internal) if internal else 0.0
    components = [c_term, 1.0 - max_i]
    if n_term is not None:
        components.append(n_term)
    return _geomean(*components)


def score_nterm_cterm_anti_mean_internal(c_term, n_term, internal):
    """Geometric mean of C-term, N-term, and ``1 - mean(internal)``.

    N-term is omitted from the mean when ``None``.
    """
    mean_i = sum(internal) / len(internal) if internal else 0.0
    components = [c_term, 1.0 - mean_i]
    if n_term is not None:
        components.append(n_term)
    return _geomean(*components)


def score_nterm_cterm_product_anti_max_internal(c_term, n_term, internal):
    """Joint product ``p(N) * p(C) * (1 - max(internal))``.

    When *n_term* is ``None`` (peptide starts at position 0 with no upstream
    residue), reduces to ``p(C) * (1 - max(internal))``.
    """
    max_i = max(internal) if internal else 0.0
    n_factor = 1.0 if n_term is None else n_term
    return n_factor * c_term * (1.0 - max_i)


def score_internal_survival(c_term, n_term, internal):
    """Internal survival probability ``1 - max(internal)``."""
    max_i = max(internal) if internal else 0.0
    return 1.0 - max_i


SCORING_MODES = {
    "cterm": score_cterm,
    "nterm_cterm": score_nterm_cterm,
    "cterm_max_internal": score_cterm_anti_max_internal,
    "cterm_mean_internal": score_cterm_anti_mean_internal,
    "nterm_cterm_max_internal": score_nterm_cterm_anti_max_internal,
    "nterm_cterm_mean_internal": score_nterm_cterm_anti_mean_internal,
    "nterm_cterm_product_max_internal": score_nterm_cterm_product_anti_max_internal,
    "internal_survival": score_internal_survival,
}


def resolve_scoring(scoring):
    """Resolve a scoring argument to a callable.

    Accepts a string mode name (see :data:`SCORING_MODES`), a callable,
    or ``None`` (returns ``None`` so the caller can apply its default).
    """
    if scoring is None or callable(scoring):
        return scoring
    if isinstance(scoring, str):
        if scoring not in SCORING_MODES:
            raise ValueError(
                "Unknown scoring mode %r, choose from %s" % (
                    scoring, list(SCORING_MODES)))
        return SCORING_MODES[scoring]
    raise TypeError(
        "scoring must be a string mode, callable, or None — got %r" % type(scoring))


# ------------------------------------------------------------------
# ProcessingPredictor
# ------------------------------------------------------------------

class ProcessingPredictor:
    """
    Base class for antigen-processing predictors.

    Subclasses implement :meth:`cleavage_probs` (per-position cleavage
    probabilities for a sequence).  This class provides:

    * **Component helpers** that extract C-terminal, N-terminal, and
      internal cleavage components from a probability vector.
    * **Configurable scoring** via a callable that combines those
      components into a single peptide-level score.
    * **Flanking-sequence support** so cleavage models see context around
      the peptide (optional for ``predict``, automatic for
      ``predict_proteins``).

    Unlike :class:`BasePredictor`, this class has **no allele parameter**
    because antigen processing is allele-independent.

    Parameters
    ----------
    default_peptide_lengths : list of int, optional
        Peptide lengths used when scanning proteins. Default ``[8, 9, 10, 11, 12]``.

    scoring : str or callable, optional
        Either a mode name (``"cterm"``, ``"nterm_cterm"``,
        ``"cterm_max_internal"``, ``"cterm_mean_internal"``,
        ``"nterm_cterm_max_internal"``, ``"nterm_cterm_mean_internal"``)
        or a callable ``(c_term, n_term, internal_probs) -> float``.
        Default: ``"nterm_cterm_max_internal"``.
    """

    uses_flanking_sequences = True
    mhc_class = "none"
    mhc_dependence = "none"

    def __init__(
            self,
            default_peptide_lengths=None,
            scoring=None):
        if default_peptide_lengths is None:
            default_peptide_lengths = list(DEFAULT_CLASS_I_PEPTIDE_LENGTHS)
        scoring = resolve_scoring(scoring)
        if scoring is None:
            scoring = score_nterm_cterm_anti_max_internal
        self.default_peptide_lengths = scan_lengths(default_peptide_lengths)
        self.scoring = scoring

    def __repr__(self):
        return str(self)

    def __str__(self):
        return "%s(scoring=%s)" % (
            self.__class__.__name__, getattr(self.scoring, "__name__", repr(self.scoring)))

    # ------------------------------------------------------------------
    # Abstract
    # ------------------------------------------------------------------

    def cleavage_probs(self, sequence):
        """
        Return per-position cleavage probabilities for *sequence*.

        Position *i* represents the probability of cleavage **after**
        residue *i* (0-based).

        Must be implemented by subclasses.
        """
        raise NotImplementedError(
            "%s must implement cleavage_probs" % self.__class__.__name__)

    def cleavage_probs_many(self, sequences):
        """
        Return per-position cleavage probabilities for multiple sequences.

        Subclasses can override this to batch expensive setup. The default
        implementation preserves the existing one-sequence-at-a-time behavior.
        """
        return {
            sequence: self.cleavage_probs(sequence)
            for sequence in dict.fromkeys(sequences)
        }

    # ------------------------------------------------------------------
    # Component helpers
    # ------------------------------------------------------------------

    @staticmethod
    def c_term_prob(probs, offset, length):
        """Cleavage probability after the peptide's last residue."""
        return probs[offset + length - 1]

    @staticmethod
    def n_term_prob(probs, offset, length):
        """Cleavage probability upstream of the peptide, or ``None``."""
        return probs[offset - 1] if offset > 0 else None

    @staticmethod
    def internal_probs(probs, offset, length):
        """Cleavage probabilities at positions within the peptide
        (excluding C-terminal)."""
        return probs[offset:offset + length - 1]

    @staticmethod
    def max_internal_prob(probs, offset, length):
        """Maximum internal cleavage probability."""
        internal = probs[offset:offset + length - 1]
        return max(internal) if internal else 0.0

    @staticmethod
    def mean_internal_prob(probs, offset, length):
        """Mean internal cleavage probability."""
        internal = probs[offset:offset + length - 1]
        return sum(internal) / len(internal) if internal else 0.0

    # ------------------------------------------------------------------
    # Scoring
    # ------------------------------------------------------------------

    def _peptide_score(self, probs, offset, length, *, full_protein=False, scoring=None):
        """Combine cleavage components. Only a full protein establishes its termini."""
        scoring_fn = self.scoring if scoring is None else scoring
        c = self.c_term_prob(probs, offset, length)
        n = self.n_term_prob(probs, offset, length)
        internal = self.internal_probs(probs, offset, length)
        return scoring_fn(c, n, internal)

    def _pred_kind(self):
        """Kind value for Prediction objects.  Override in subclasses."""
        return Kind.antigen_processing

    def kind_support(self):
        """Predictor-specific MHC context for supported prediction kinds."""
        return {
            self._pred_kind(): {
                "mhc_dependence": self.mhc_dependence,
                "mhc_class": self.mhc_class,
            }
        }

    @property
    def supported_kinds(self):
        """Prediction kind strings this predictor can emit."""
        return tuple(self.kind_support())

    def _predictor_name(self):
        return self.__class__.__name__.lower()

    # ------------------------------------------------------------------
    # Public API
    # ------------------------------------------------------------------

    def cleavage_batch(self, sequences):
        """Return per-sequence probabilities and metadata for this prediction batch."""
        return self.cleavage_probs_many(sequences), {}

    def _needs_cleavage_for_scoring(self, peptide, n_flank, c_flank, scoring):
        """Whether this peptide occurrence requires cleavage inference under *scoring*."""
        return True

    def _needs_cleavage(self, peptide, n_flank, c_flank):
        """Whether this peptide occurrence requires running cleavage inference."""
        return self._needs_cleavage_for_scoring(peptide, n_flank, c_flank, self.scoring)

    def _batch_metadata(self):
        """Metadata attached when all inputs are skipped before cleavage_batch()."""
        return {}

    def _prepare_predict_inputs(self, peptide_list, n_flank_list, c_flank_list):
        """Validate peptide/flank pairs before cleavage inference."""
        for index, peptide in enumerate(peptide_list):
            if not peptide or not peptide.strip():
                raise ValueError(
                    f"Empty peptide is not allowed (index {index})")
        return peptide_list, n_flank_list, c_flank_list

    def predict(self, peptides, n_flanks=None, c_flanks=None):
        """
        Predict processing scores for peptides.

        Parameters
        ----------
        peptides : list of str

        n_flanks : list of str, optional
            N-terminal flanking sequences, one per peptide.  When
            provided the cleavage model sees ``n_flank + peptide +
            c_flank`` so that edge positions get proper context.

        c_flanks : list of str, optional
            C-terminal flanking sequences, one per peptide.

        Returns
        -------
        list of PeptideResult
        """
        peptide_list, n_flank_list, c_flank_list = _check_flank_inputs(
            peptides, n_flanks, c_flanks)
        if not peptide_list:
            return []
        peptide_list, n_flank_list, c_flank_list = self._prepare_predict_inputs(
            peptide_list, n_flank_list, c_flank_list)

        prediction_inputs = []
        eligible_sequences = []
        for i, peptide in enumerate(peptide_list):
            n_flank = n_flank_list[i] if n_flank_list is not None else ""
            c_flank = c_flank_list[i] if c_flank_list is not None else ""
            full_seq = n_flank + peptide + c_flank
            needs_cleavage = self._needs_cleavage(peptide, n_flank, c_flank)
            prediction_inputs.append((peptide, n_flank, c_flank, full_seq, needs_cleavage))
            if needs_cleavage:
                eligible_sequences.append(full_seq)

        if eligible_sequences:
            probs_by_sequence, metadata = self.cleavage_batch(eligible_sequences)
        else:
            probs_by_sequence, metadata = {}, self._batch_metadata()

        results = []
        for peptide, n_flank, c_flank, full_seq, needs_cleavage in prediction_inputs:
            if needs_cleavage:
                probs = probs_by_sequence[full_seq]
                offset = len(n_flank)
                score = self._peptide_score(probs, offset, len(peptide))
            else:
                score = None
            pred = Prediction(
                kind=self._pred_kind(),
                score=score,
                peptide=peptide,
                n_flank=n_flank,
                c_flank=c_flank,
                predictor_name=self._predictor_name(),
                **metadata,
            )
            results.append(PeptideResult(preds=(pred,)))
        return results

    def predict_multi_mode(
            self,
            peptides,
            modes=("cterm", "nterm_cterm", "internal_survival", "cterm_max_internal"),
            *,
            n_flanks=None,
            c_flanks=None):
        """Score multiple cleavage aggregation modes from a single cleavage pass.

        Parameters
        ----------
        peptides : str or iterable of str
            Candidate peptide sequences.
        modes : iterable of str
            Named modes from :data:`SCORING_MODES` to evaluate from one
            per-residue cleavage profile pass.
        n_flanks, c_flanks : str or iterable of str, optional
            Flanking sequences parallel to *peptides*.

        Returns
        -------
        dict of str to list of PeptideResult
            Mapping ``mode -> [PeptideResult, ...]`` aligned with *peptides*.
        """
        mode_list = list(modes)
        if not mode_list:
            raise ValueError("modes must be non-empty")
        resolved_modes = []
        seen_modes = set()
        for mode in mode_list:
            if not isinstance(mode, str):
                raise TypeError(
                    f"Each mode must be a scoring mode name str, got {type(mode).__name__}"
                )
            if mode in seen_modes:
                raise ValueError(f"Duplicate scoring mode {mode!r}")
            seen_modes.add(mode)
            resolved_modes.append((mode, resolve_scoring(mode)))

        peptide_list, n_flank_list, c_flank_list = _check_flank_inputs(
            peptides, n_flanks, c_flanks)
        if not peptide_list:
            return {mode: [] for mode, _ in resolved_modes}
        peptide_list, n_flank_list, c_flank_list = self._prepare_predict_inputs(
            peptide_list, n_flank_list, c_flank_list)

        prediction_inputs = []
        eligible_sequences = []
        for i, peptide in enumerate(peptide_list):
            n_flank = n_flank_list[i] if n_flank_list is not None else ""
            c_flank = c_flank_list[i] if c_flank_list is not None else ""
            full_seq = n_flank + peptide + c_flank
            needs_by_mode = {
                mode: self._needs_cleavage_for_scoring(peptide, n_flank, c_flank, fn)
                for mode, fn in resolved_modes
            }
            prediction_inputs.append((peptide, n_flank, c_flank, full_seq, needs_by_mode))
            if any(needs_by_mode.values()):
                eligible_sequences.append(full_seq)

        if eligible_sequences:
            probs_by_sequence, metadata = self.cleavage_batch(eligible_sequences)
        else:
            probs_by_sequence, metadata = {}, self._batch_metadata()

        kind = self._pred_kind()
        predictor_name = self._predictor_name()
        by_mode = {mode: [] for mode, _ in resolved_modes}
        for peptide, n_flank, c_flank, full_seq, needs_by_mode in prediction_inputs:
            offset = len(n_flank)
            probs = probs_by_sequence.get(full_seq)
            for mode, fn in resolved_modes:
                if needs_by_mode[mode]:
                    score = self._peptide_score(
                        probs, offset, len(peptide), full_protein=False, scoring=fn
                    )
                else:
                    score = None
                by_mode[mode].append(PeptideResult(preds=(Prediction(
                    kind=kind,
                    score=score,
                    peptide=peptide,
                    n_flank=n_flank,
                    c_flank=c_flank,
                    predictor_name=predictor_name,
                    **metadata,
                ),)))
        return by_mode

    def predict_proteins_multi_mode(
            self,
            sequence_dict,
            modes=("cterm", "nterm_cterm", "internal_survival", "cterm_max_internal"),
            *,
            peptide_lengths=None,
            flank_length=0):
        """Scan full proteins and score multiple cleavage modes in a single pass.

        Parameters
        ----------
        sequence_dict : dict or str
            Mapping of sequence names to full protein sequences.
        modes : iterable of str
            Named modes from :data:`SCORING_MODES`.
        peptide_lengths : iterable of int, optional
            Peptide lengths to scan.
        flank_length : int, default 0
            Number of flanking residues recorded on each returned ``Prediction``.

        Returns
        -------
        dict of str to dict of str to list of PeptideResult
            ``{mode: {sequence_name: [PeptideResult, ...]}}``.
        """
        mode_list = list(modes)
        if not mode_list:
            raise ValueError("modes must be non-empty")
        resolved_modes = []
        seen_modes = set()
        for mode in mode_list:
            if not isinstance(mode, str):
                raise TypeError(
                    f"Each mode must be a scoring mode name str, got {type(mode).__name__}"
                )
            if mode in seen_modes:
                raise ValueError(f"Duplicate scoring mode {mode!r}")
            seen_modes.add(mode)
            resolved_modes.append((mode, resolve_scoring(mode)))

        sequence_dict = _normalize_sequence_dict(sequence_dict)
        flank_length = validate_flank_length(flank_length)
        lengths = scan_lengths(self._resolve_peptide_lengths(peptide_lengths))

        windows = [
            (name, offset, length)
            for name, sequence in sequence_dict.items()
            for length in lengths
            for offset in range(len(sequence) - length + 1)
        ]
        by_mode = {
            mode: {name: [] for name in sequence_dict}
            for mode, _ in resolved_modes
        }
        if not windows:
            return by_mode

        sources = {name: sequence_dict[name] for name, _, _ in windows}
        probs_by_sequence, metadata = self.cleavage_batch(sources.values())
        kind = self._pred_kind()
        predictor_name = self._predictor_name()
        for name, offset, length in windows:
            sequence = sources[name]
            probs = probs_by_sequence[sequence]
            end = offset + length
            pep = sequence[offset:end]
            n_flank = sequence[max(0, offset - flank_length):offset]
            c_flank = sequence[end:end + flank_length]
            for mode, fn in resolved_modes:
                score = self._peptide_score(
                    probs, offset=offset, length=length, full_protein=True, scoring=fn
                )
                by_mode[mode][name].append(PeptideResult(preds=(Prediction(
                    kind=kind,
                    score=score,
                    peptide=pep,
                    n_flank=n_flank,
                    c_flank=c_flank,
                    source_sequence_name=name,
                    offset=offset,
                    predictor_name=predictor_name,
                    **metadata,
                ),)))
        return by_mode

    def predict_dataframe(self, peptides, sample_name="", *, n_flanks=None,
                          c_flanks=None):
        """``predict()`` flattened to a DataFrame."""
        if not isinstance(sample_name, str):
            raise TypeError(
                f"sample_name must be str, got {type(sample_name).__name__}")
        return peptide_results_dataframe(
            self.predict(peptides, n_flanks=n_flanks, c_flanks=c_flanks),
            sample_name)

    def predict_proteins(self, sequence_dict, peptide_lengths=None,
                         flank_length=0):
        """
        Run cleavage prediction on full protein sequences and aggregate
        into peptide-level processing scores.

        This is the preferred entry-point because the full protein gives
        the cleavage model proper flanking context at every position.

        Parameters
        ----------
        sequence_dict : dict or str

        peptide_lengths : list of int, optional

        flank_length : int
            How many residues of flanking context to record in each
            :class:`Prediction`'s ``n_flank`` / ``c_flank`` fields (default 0).
            This does **not** affect the cleavage model — it always sees
            the full protein.

        Returns
        -------
        dict mapping sequence_name -> list of PeptideResult
        """
        sequence_dict = _normalize_sequence_dict(sequence_dict)

        lengths = scan_lengths(self._resolve_peptide_lengths(peptide_lengths))
        windows = (
            (name, offset, length)
            for name, sequence in sequence_dict.items()
            for length in lengths
            for offset in range(len(sequence) - length + 1)
        )
        results = defaultdict(list)
        for row in self.predict_protein_windows(sequence_dict, windows, flank_length):
            results[row.preds[0].source_sequence_name].append(row)
        return dict(results)

    def predict_protein_windows(self, sequence_dict, windows, flank_length=0):
        """Score selected windows using their original protein cleavage profiles.

        Parameters
        ----------
        sequence_dict : mapping of str to str
            Complete proteins keyed by source name.
        windows : iterable of (str, int, int)
            Source, zero-based offset and peptide length in request order.
        flank_length : int, optional
            Number of residues to record on either side. This does not
            truncate the sequence used for inference.

        Returns
        -------
        list of PeptideResult
            One result per requested window, including repeated occurrences.
        """
        sequence_dict = _normalize_sequence_dict(sequence_dict)
        flank_length = validate_flank_length(flank_length)
        windows = list(windows)
        if not windows:
            return []
        sources = {}
        for name, offset, length in windows:
            if (name not in sequence_dict
                    or isinstance(offset, bool) or not isinstance(offset, Integral) or offset < 0
                    or isinstance(length, bool) or not isinstance(length, Integral) or length < 1
                    or offset + length > len(sequence_dict[name])):
                raise ValueError(f"Invalid protein window {(name, offset, length)!r}")
            sources[name] = sequence_dict[name]
        probs_by_sequence, metadata = self.cleavage_batch(sources.values())
        results = []
        for name, offset, length in windows:
            sequence = sources[name]
            end = offset + length
            score = self._peptide_score(
                probs_by_sequence[sequence], offset=offset, length=length, full_protein=True)
            pred = Prediction(
                kind=self._pred_kind(),
                score=score,
                peptide=sequence[offset:end],
                n_flank=sequence[max(0, offset - flank_length):offset],
                c_flank=sequence[end:end + flank_length],
                source_sequence_name=name,
                offset=offset,
                predictor_name=self._predictor_name(),
                **metadata,
            )
            results.append(PeptideResult(preds=(pred,)))
        return results

    def predict_proteins_dataframe(
            self, sequence_dict, peptide_lengths=None,
            flank_length=0, sample_name=""):
        """``predict_proteins()`` flattened to a DataFrame."""
        results = self.predict_proteins(
            sequence_dict, peptide_lengths, flank_length)
        return peptide_results_dataframe(results, sample_name)

    def predict_cleavage_sites(self, sequence_dict):
        """
        Return raw per-position cleavage probabilities.

        Returns
        -------
        dict mapping sequence_name -> list of float
        """
        sequence_dict = _normalize_sequence_dict(sequence_dict)
        probs_by_sequence = self.cleavage_probs_many(sequence_dict.values())
        return {
            name: probs_by_sequence[seq]
            for name, seq in sequence_dict.items()
        }

    # ------------------------------------------------------------------
    # Helpers
    # ------------------------------------------------------------------

    def _resolve_peptide_lengths(self, peptide_lengths):
        if peptide_lengths is None:
            peptide_lengths = self.default_peptide_lengths
        if isinstance(peptide_lengths, int):
            peptide_lengths = [peptide_lengths]
        if not peptide_lengths:
            raise ValueError("peptide_lengths must be a non-empty list of ints")
        return peptide_lengths
