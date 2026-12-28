# Copyright (c) 2016. Mount Sinai School of Medicine
#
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

"""Built-in human (Peters 2003) and murine (Burgevin 2008) TAP SMM predictors.

Provides pure-Python, zero-external-dependency TAP-binding scoring matrices for
human (``Homo sapiens``) and murine (``Mus musculus``) TAP transporters from:

* Burgevin A, Saveanu L, Kim Y, Barilleau E, Kotturi M, Sette A, van Endert P,
  Peters B (2008), *"A Detailed Analysis of the Murine TAP Transporter Substrate
  Specificity"*, PLoS ONE 3(6): e2402 (Figure 3, CC BY).
* Peters B, Bulik S, Tampe R, Van Endert PM, Holzhutter HG (2003), *"Identifying
  MHC class I epitopes by predicting the TAP transport efficiency of epitope
  precursors"*, J Immunol 171(4): 1741-1749 (PMID: 12902473).

Both matrices predict ``log10(relative IC50)`` normalized to the standard
reporter peptide ``R9L`` (``RRYNASTEL``), where lower log-IC50 means tighter TAP
binding. Following IEDB MHC-I Processing and ``mhctools`` conventions
(higher ``score`` = stronger binding / higher transport efficiency),
:class:`TAPSMM` emits ``score = -log10(relative IC50)`` and leaves
:attr:`~mhctools.Prediction.value` as ``None`` because the matrices predict
dimensionless relative IC50 ratios rather than absolute nM concentrations.

Murine TAP differs sharply from human TAP at the C-terminus: basic residues
(``K`` and ``R``) are strongly disfavored by mouse TAP (``+1.0`` and ``+0.9``)
but tolerated or favored by human TAP (``-0.2`` and ``-0.6``), while ``M`` and
``W`` are strongly favored by mouse TAP (``-1.2`` and ``-1.1``).
"""

from __future__ import annotations

from dataclasses import replace
from functools import lru_cache
import math
from numbers import Real
from typing import Any

from mhcgnomes import Species

from ._resources import load_json_resource
from ._validation import scan_lengths, validate_flank_length
from .base_predictor import (
    DEFAULT_CLASS_I_PEPTIDE_LENGTHS,
    _check_flank_inputs,
    _normalize_sequence_dict,
    _peptide_contexts,
)
from .deeptap import expand_tap_precursors, normalize_precursor_overhangs
from .optional_backend import ModelIdentity
from .pred import (
    Kind,
    MeasurementContext,
    PeptideResult,
    Prediction,
    intern_measurement_context,
    peptide_results_dataframe,
)
from .unsupported_residue import UnsupportedResidueError
from .wrapper_base import AlleleFreePredictor

TAP_SMM_RESOURCE_FILENAME = "tap_smm_matrices.json"
TAP_SMM_MIN_PEPTIDE_LENGTH = 4
TAP_SMM_MAX_PEPTIDE_LENGTH = 16
TAP_SMM_SUPPORTED_SPECIES = ("Homo sapiens", "Mus musculus")

_VALID_AMINO_ACIDS = frozenset("ACDEFGHIKLMNPQRSTVWY")
_AGGREGATIONS = ("mean", "max")

_SCORE_CONTEXT = intern_measurement_context(MeasurementContext(
    estimate_type="ml_predicted",
    status="available",
    score_semantics="negative_log10_relative_ic50_vs_r9l",
))


@lru_cache(maxsize=1)
def load_tap_smm_matrices() -> dict[str, Any]:
    """Load the bundled Peters (2003) human and Burgevin (2008) murine matrices.

    Returns
    -------
    dict
        Parsed ``tap_smm_matrices.json`` payload including provenance metadata,
        per-species offsets, default precursor overhangs, and 20x9 matrices.
    """
    return load_json_resource(TAP_SMM_RESOURCE_FILENAME)


def resolve_tap_smm_species(species: str | Species) -> str:
    """Normalize a species name or MHC prefix via ``mhcgnomes``.

    Parameters
    ----------
    species : str or mhcgnomes.Species
        Species identifier such as ``"human"``, ``"Homo sapiens"``, ``"HLA"``,
        ``"mouse"``, ``"Mus musculus"``, ``"murine"``, ``"H-2"``, or a
        :class:`mhcgnomes.Species` instance.

    Returns
    -------
    str
        Canonical species name (``"Homo sapiens"`` or ``"Mus musculus"``).

    Raises
    ------
    ValueError
        If the species cannot be resolved or has no bundled TAP SMM matrix.
    """
    if isinstance(species, Species):
        parsed = species
    elif isinstance(species, str) and species.strip():
        parsed = Species.get(species.strip())
    else:
        parsed = None

    if parsed is None:
        raise ValueError(
            "Unknown TAP SMM species %r; supported species are %s"
            % (species, ", ".join(TAP_SMM_SUPPORTED_SPECIES))
        )
    if parsed.name not in TAP_SMM_SUPPORTED_SPECIES:
        raise ValueError(
            "No bundled TAP SMM matrix for species %r (%s); supported species are %s"
            % (species, parsed.name, ", ".join(TAP_SMM_SUPPORTED_SPECIES))
        )
    return parsed.name


def tap_smm_log10_relative_ic50(
        peptide: str,
        species: str | Species = "Homo sapiens",
        *,
        n_term_weight: float = 1.0,
        use_full_9mer: bool = True) -> float:
    """Predict ``log10(relative IC50)`` vs. reporter peptide R9L for one substrate.

    Lower values indicate tighter TAP binding (matching Figure 3 and Table S1
    of Burgevin et al. 2008 directly).

    Parameters
    ----------
    peptide : str
        Substrate peptide sequence of at least 4 canonical amino acids.
    species : str or mhcgnomes.Species
        Target species (human or mouse; normalized with ``mhcgnomes``).
    n_term_weight : float
        Weight ``alpha`` applied to the three N-terminal positions (P1-P3).
        Default ``1.0`` reproduces Burgevin et al. (2008) Figures 2-4; pass
        ``0.2`` for Peters et al. (2003) / IEDB precursor down-weighting.
    use_full_9mer : bool
        When ``True`` and ``n_term_weight == 1.0``, 9-mer substrates sum all
        nine matrix columns (Burgevin 2008 Figure 3). Non-9-mers, or calls with
        ``use_full_9mer=False`` or ``n_term_weight != 1.0``, score the three
        N-terminal residues (columns 1-3) and the C-terminal residue (column 9).

    Returns
    -------
    float
        Predicted ``log10(relative IC50)`` relative to ``RRYNASTEL``.
    """
    if isinstance(n_term_weight, bool) or not isinstance(n_term_weight, Real):
        raise ValueError(
            "n_term_weight must be a finite non-negative number, got %r"
            % (n_term_weight,))
    alpha = float(n_term_weight)
    if not math.isfinite(alpha) or alpha < 0.0:
        raise ValueError(
            "n_term_weight must be a finite non-negative number, got %r"
            % (n_term_weight,))

    canonical_species = resolve_tap_smm_species(species)
    seq = str(peptide).strip().upper()
    if len(seq) < TAP_SMM_MIN_PEPTIDE_LENGTH:
        raise ValueError(
            "TAPSMM requires peptides of at least %d residues; got %r (length %d)"
            % (TAP_SMM_MIN_PEPTIDE_LENGTH, peptide, len(seq)))
    invalid = set(seq) - _VALID_AMINO_ACIDS
    if invalid:
        raise UnsupportedResidueError(
            "Peptide %r contains non-standard amino acid(s): %s"
            % (peptide, "".join(sorted(invalid))),
            peptides=(seq,),
            residues=invalid,
            field="peptide",
            predictor_name="TAPSMM",
        )

    entry = load_tap_smm_matrices()["species"][canonical_species]
    matrix = entry["matrix"]
    offset = float(entry["offset"])
    if len(seq) == 9 and use_full_9mer and alpha == 1.0:
        total = offset + sum(matrix[aa][pos] for pos, aa in enumerate(seq))
    else:
        n_term = matrix[seq[0]][0] + matrix[seq[1]][1] + matrix[seq[2]][2]
        c_term = matrix[seq[-1]][8]
        total = offset + alpha * n_term + c_term
    return round(total, 6)


def tap_smm_score(
        peptide: str,
        species: str | Species = "Homo sapiens",
        *,
        n_term_weight: float = 1.0,
        use_full_9mer: bool = True) -> float:
    """Predict TAP binding score ``-log10(relative IC50)`` (higher = better).

    Parameters
    ----------
    peptide : str
        Substrate peptide sequence of at least 4 canonical amino acids.
    species : str or mhcgnomes.Species
        Target species (human or mouse; normalized with ``mhcgnomes``).
    n_term_weight : float
        Weight ``alpha`` for the three N-terminal positions (default ``1.0``).
    use_full_9mer : bool
        Whether 9-mers with ``n_term_weight == 1.0`` use all nine columns.

    Returns
    -------
    float
        Negative ``log10(relative IC50)`` relative to ``RRYNASTEL``.
    """
    return -tap_smm_log10_relative_ic50(
        peptide,
        species=species,
        n_term_weight=n_term_weight,
        use_full_9mer=use_full_9mer,
    )


class TAPSMM(AlleleFreePredictor):
    """Built-in human (Peters 2003) and murine (Burgevin 2008) TAP SMM predictor.

    Allele-independent: ``predict()`` emits one ``Kind.tap_transport``
    prediction per peptide with an empty ``allele`` and
    ``score = -log10(relative IC50 vs R9L)`` (higher = stronger TAP binding).

    When ``n_flanks`` is omitted, each peptide is scored directly as a TAP
    substrate. When ``n_flanks`` is supplied (or in :meth:`predict_proteins`),
    N-terminally extended precursor substrates ``n_flank[-k:] + peptide`` are
    evaluated across ``precursor_overhangs`` up to ``max_peptide_length`` and
    aggregated back onto the mature epitope. If no configured precursor fits,
    a missing-status :class:`~mhctools.Prediction` (``score=None``) is emitted
    so DataFrame outputs preserve 1:1 row alignment.

    Parameters
    ----------
    species : str or mhcgnomes.Species
        Target TAP species (default ``"Homo sapiens"``). Accepts species names
        or MHC prefixes recognized by ``mhcgnomes`` (for example ``"human"``,
        ``"HLA"``, ``"mouse"``, ``"murine"``, ``"H-2"``, ``"Mus musculus"``).
    precursor_overhangs : int or iterable of int, optional
        N-terminal overhang lengths ``k`` evaluated when ``n_flanks`` is
        supplied. Defaults to ``(0, 1)`` for human (Peters 2003 / IEDB default
        ``N_max = 1``) and ``(0,)`` for mouse (Burgevin 2008 found N-terminal
        precursor averaging did not improve murine epitope prediction).
    n_term_weight : float
        Weight ``alpha`` on the three N-terminal positions (P1-P3). Default
        ``1.0`` reproduces Burgevin et al. (2008) Figures 2-4; set ``0.2`` for
        Peters et al. (2003) / IEDB precursor down-weighting.
    aggregation : str
        Aggregation across eligible precursors in flanked mode: ``"mean"``
        (default, matching Peters 2003 / Burgevin 2008) or ``"max"``.
    max_peptide_length : int
        Maximum substrate length evaluated (default ``16``, matching the 8-16 aa
        TAP substrate length range reported in Burgevin 2008).
    use_full_9mer : bool
        Use all 9 matrix columns for 9-mer substrates when
        ``n_term_weight == 1.0`` (default ``True``).
    """

    mhc_class = "I"
    uses_flanking_sequences = True
    default_peptide_lengths = DEFAULT_CLASS_I_PEPTIDE_LENGTHS

    def __init__(
            self,
            species: str | Species = "Homo sapiens",
            precursor_overhangs=None,
            n_term_weight: float = 1.0,
            aggregation: str = "mean",
            max_peptide_length: int = TAP_SMM_MAX_PEPTIDE_LENGTH,
            use_full_9mer: bool = True):
        if isinstance(n_term_weight, bool) or not isinstance(n_term_weight, Real):
            raise ValueError(
                "n_term_weight must be a finite non-negative number, got %r"
                % (n_term_weight,))
        alpha = float(n_term_weight)
        if not math.isfinite(alpha) or alpha < 0.0:
            raise ValueError(
                "n_term_weight must be a finite non-negative number, got %r"
                % (n_term_weight,))
        if aggregation not in _AGGREGATIONS:
            raise ValueError(
                "aggregation must be one of %s, got %r"
                % (_AGGREGATIONS, aggregation))
        if (isinstance(max_peptide_length, bool)
                or not isinstance(max_peptide_length, int)
                or max_peptide_length < TAP_SMM_MIN_PEPTIDE_LENGTH):
            raise ValueError(
                "max_peptide_length must be an integer >= %d, got %r"
                % (TAP_SMM_MIN_PEPTIDE_LENGTH, max_peptide_length))

        self.species = resolve_tap_smm_species(species)
        payload = load_tap_smm_matrices()
        entry = payload["species"][self.species]
        self.predictor_name = str(entry["predictor_name"])
        self.predictor_version = str(payload.get("version", ""))
        self.model_identity = ModelIdentity(
            model_name=self.predictor_name,
            weights_version=self.predictor_version,
        )
        default_overhangs = tuple(int(k) for k in entry["default_precursor_overhangs"])
        self.precursor_overhangs = normalize_precursor_overhangs(
            default_overhangs if precursor_overhangs is None else precursor_overhangs,
            min_overhang=0,
        )
        self.n_term_weight = alpha
        self.aggregation = aggregation
        self.max_peptide_length = max_peptide_length
        self.use_full_9mer = bool(use_full_9mer)

    def __str__(self):
        return (
            "%s(species=%r, precursor_overhangs=%r, n_term_weight=%g, "
            "aggregation=%r)"
            % (self.__class__.__name__, self.species, self.precursor_overhangs,
               self.n_term_weight, self.aggregation)
        )

    def _default_pred_kind(self):
        return Kind.tap_transport

    def protein_input_flank_lengths(self) -> tuple[int, int]:
        """Return upstream/downstream flank residues needed for protein scanning."""
        return (max(self.precursor_overhangs), 0)

    def _check_peptides(self, peptides, *, enforce_length=True):
        for index, peptide in enumerate(peptides):
            if not peptide:
                raise ValueError("Empty peptide is not allowed")
            if enforce_length and (
                    len(peptide) < TAP_SMM_MIN_PEPTIDE_LENGTH
                    or len(peptide) > self.max_peptide_length):
                raise ValueError(
                    "%s supports peptides of %d-%d residues; got %r (length %d)"
                    % (self.__class__.__name__, TAP_SMM_MIN_PEPTIDE_LENGTH,
                       self.max_peptide_length, peptide, len(peptide)))
            invalid = set(peptide) - _VALID_AMINO_ACIDS
            if invalid:
                raise UnsupportedResidueError(
                    "Peptide %r contains non-standard amino acid(s): %s"
                    % (peptide, "".join(sorted(invalid))),
                    peptides=(peptide,),
                    residues=invalid,
                    input_indices=(index,),
                    field="peptide",
                    predictor_name=self.__class__.__name__,
                )

    def precursor_sequences(self, peptide: str, n_flank: str) -> list[str]:
        """List eligible substrates in the configured overhang order.

        Parameters
        ----------
        peptide, n_flank : str
            Mature peptide and observed upstream sequence in N to C order.

        Returns
        -------
        list of str
            Deduplicated substrates with length in
            ``[TAP_SMM_MIN_PEPTIDE_LENGTH, self.max_peptide_length]``.
        """
        return [
            seq for seq in expand_tap_precursors(
                peptide, n_flank, self.precursor_overhangs, self.max_peptide_length)
            if len(seq) >= TAP_SMM_MIN_PEPTIDE_LENGTH
        ]

    def _score_substrate(self, seq: str) -> Prediction:
        return Prediction(
            kind=Kind.tap_transport,
            score=tap_smm_score(
                seq,
                species=self.species,
                n_term_weight=self.n_term_weight,
                use_full_9mer=self.use_full_9mer,
            ),
            value=None,
            peptide=seq,
            predictor_name=self.predictor_name,
            predictor_version=self.predictor_version,
            measurement_context=_SCORE_CONTEXT,
            **self.model_identity.identity_fields(),
        )

    def predict_precursors(self, peptides, n_flanks) -> list[dict[int, Prediction]]:
        """Score individual precursor substrates before aggregation.

        Parameters
        ----------
        peptides, n_flanks : str or iterable of str
            Mature peptides and aligned upstream sequences. Use an empty
            string for a known protein N terminus.

        Returns
        -------
        list of dict of int to Prediction
            One mapping per occurrence, keyed by extension length ``k``. Each
            prediction names the actual substrate. An empty mapping means that
            no configured extension fits.
        """
        raw, upstream, _ = _check_flank_inputs(peptides, n_flanks)
        if upstream is None:
            raise ValueError("predict_precursors requires explicit n_flanks")
        peptide_list = [p.strip().upper() for p in raw]
        n_flank_list = [n.strip().upper() for n in upstream]
        self._check_peptides(peptide_list, enforce_length=False)
        substrates = []
        for index, (peptide, n_flank) in enumerate(zip(peptide_list, n_flank_list)):
            row_seqs = self.precursor_sequences(peptide, n_flank)
            used_k = max((len(seq) - len(peptide) for seq in row_seqs), default=0)
            if used_k > 0 and n_flank:
                used_flank = n_flank[-used_k:]
                invalid = set(used_flank) - _VALID_AMINO_ACIDS
                if invalid:
                    raise UnsupportedResidueError(
                        "N-flank %r for peptide %r contains non-standard amino "
                        "acid(s): %s"
                        % (n_flank, peptide, "".join(sorted(invalid))),
                        peptides=(peptide,),
                        residues=invalid,
                        input_indices=(index,),
                        field="n_flank",
                        predictor_name=self.__class__.__name__,
                    )
            substrates.append(row_seqs)

        scored: dict[str, Prediction] = {}
        rows: list[dict[int, Prediction]] = []
        for peptide, row_seqs in zip(peptide_list, substrates, strict=True):
            row: dict[int, Prediction] = {}
            for seq in row_seqs:
                if seq not in scored:
                    scored[seq] = self._score_substrate(seq)
                row[len(seq) - len(peptide)] = scored[seq]
            rows.append(row)
        return rows

    def predict(self, peptides, n_flanks=None, c_flanks=None) -> list[PeptideResult]:
        """Predict TAP binding score ``-log10(relative IC50 vs R9L)``.

        Parameters
        ----------
        peptides : str or iterable of str
            Candidate peptide sequences.
        n_flanks : str or iterable of str, optional
            Upstream N-terminal flanking sequences, one per peptide. When
            supplied, evaluates N-extended precursors ``n_flank[-k:] + peptide``
            across ``self.precursor_overhangs`` and aggregates onto the mature
            peptide.
        c_flanks : str or iterable of str, optional
            Downstream C-terminal flanking sequences, accepted for interface
            parity and recorded on each :class:`~mhctools.Prediction`.

        Returns
        -------
        list of PeptideResult
            One entry per input peptide, holding a single ``Kind.tap_transport``
            prediction (with ``score=None`` and ``status="missing"`` if no
            configured precursor fits in flanked mode).
        """
        raw_peptides, raw_n_flanks, raw_c_flanks = _check_flank_inputs(
            peptides, n_flanks, c_flanks)
        peptide_list = [p.strip().upper() for p in raw_peptides]
        if not peptide_list:
            return []

        c_flank_list = (
            [f.strip().upper() for f in raw_c_flanks]
            if raw_c_flanks is not None else [""] * len(peptide_list)
        )

        if raw_n_flanks is None:
            self._check_peptides(peptide_list, enforce_length=True)
            scored = {seq: self._score_substrate(seq) for seq in dict.fromkeys(peptide_list)}
            return [
                PeptideResult(preds=(replace(scored[peptide], c_flank=c_flank),))
                for peptide, c_flank in zip(peptide_list, c_flank_list, strict=True)
            ]

        n_flank_list = [f.strip().upper() for f in raw_n_flanks]
        per_item_precursors = self.predict_precursors(peptide_list, n_flank_list)
        identity = self.model_identity.identity_fields()
        results: list[PeptideResult] = []
        for peptide, n_flank, c_flank, precs in zip(
                peptide_list, n_flank_list, c_flank_list, per_item_precursors,
                strict=True):
            if not precs:
                results.append(PeptideResult(preds=(Prediction(
                    kind=Kind.tap_transport,
                    score=None,
                    value=None,
                    peptide=peptide,
                    n_flank=n_flank,
                    c_flank=c_flank,
                    predictor_name=self.predictor_name,
                    predictor_version=self.predictor_version,
                    **identity,
                ),)))
                continue
            scores = [float(pr.score) for pr in precs.values() if pr.score is not None]
            agg_score = (
                max(scores) if self.aggregation == "max"
                else sum(scores) / len(scores)
            )
            results.append(PeptideResult(preds=(Prediction(
                kind=Kind.tap_transport,
                score=round(float(agg_score), 6),
                value=None,
                peptide=peptide,
                n_flank=n_flank,
                c_flank=c_flank,
                predictor_name=self.predictor_name,
                predictor_version=self.predictor_version,
                measurement_context=_SCORE_CONTEXT,
                **identity,
            ),)))
        return results

    def predict_proteins(
            self,
            sequence_dict,
            peptide_lengths=None,
            flank_length=None) -> dict[str, list[PeptideResult]]:
        """Predict TAP binding across peptides scanned from full protein sequences.

        Parameters
        ----------
        sequence_dict : dict or str
            Mapping of sequence names to protein amino-acid sequences (or one
            raw sequence string).
        peptide_lengths : iterable of int, optional
            Mature epitope lengths to scan. Default ``(8, 9, 10, 11, 12)``.
        flank_length : int, optional
            Residues of flanking context to record on each returned
            :class:`~mhctools.Prediction`. Defaults to
            ``max(self.precursor_overhangs)``.

        Returns
        -------
        dict mapping str -> list of PeptideResult
        """
        sequence_dict = _normalize_sequence_dict(sequence_dict)
        lengths = scan_lengths(
            self.default_peptide_lengths
            if peptide_lengths is None else peptide_lengths
        )

        max_k = max(self.precursor_overhangs)
        record_flank = max_k if flank_length is None else validate_flank_length(flank_length)
        n_flank_len = max(record_flank, max_k)
        contexts = _peptide_contexts(
            sequence_dict,
            lengths,
            n_flank_length=n_flank_len,
            c_flank_length=record_flank,
        )
        if not contexts:
            return {name: [] for name in sequence_dict}

        batch_results = self.predict(
            [ctx.peptide for ctx in contexts],
            n_flanks=[ctx.n_flank for ctx in contexts],
            c_flanks=[ctx.c_flank for ctx in contexts],
        )
        by_source: dict[str, list[PeptideResult]] = {
            name: [] for name in sequence_dict}
        for ctx, result in zip(contexts, batch_results, strict=True):
            recorded_n = ctx.n_flank[-record_flank:] if record_flank else ""
            recorded_c = ctx.c_flank[:record_flank] if record_flank else ""
            updated_preds = tuple(
                replace(
                    pred,
                    n_flank=recorded_n,
                    c_flank=recorded_c,
                    source_sequence_name=ctx.source_sequence_name,
                    offset=ctx.offset,
                )
                for pred in result.preds
            )
            by_source[ctx.source_sequence_name].append(
                PeptideResult(preds=updated_preds))
        return by_source

    def predict_proteins_dataframe(
            self,
            sequence_dict,
            peptide_lengths=None,
            flank_length=None,
            sample_name=""):
        """``predict_proteins()`` flattened to a DataFrame."""
        results = self.predict_proteins(
            sequence_dict,
            peptide_lengths=peptide_lengths,
            flank_length=flank_length,
        )
        return peptide_results_dataframe(results, sample_name)


class HumanTAPSMM(TAPSMM):
    """Human TAP SMM predictor (Peters et al. 2003 / Burgevin et al. 2008 Fig. 3)."""

    def __init__(
            self,
            precursor_overhangs=None,
            n_term_weight: float = 1.0,
            aggregation: str = "mean",
            max_peptide_length: int = TAP_SMM_MAX_PEPTIDE_LENGTH,
            use_full_9mer: bool = True):
        super().__init__(
            species="Homo sapiens",
            precursor_overhangs=precursor_overhangs,
            n_term_weight=n_term_weight,
            aggregation=aggregation,
            max_peptide_length=max_peptide_length,
            use_full_9mer=use_full_9mer,
        )


class MouseTAPSMM(TAPSMM):
    """Murine TAP SMM-BP predictor (Burgevin et al. 2008, PLoS ONE e2402 Fig. 3)."""

    def __init__(
            self,
            precursor_overhangs=None,
            n_term_weight: float = 1.0,
            aggregation: str = "mean",
            max_peptide_length: int = TAP_SMM_MAX_PEPTIDE_LENGTH,
            use_full_9mer: bool = True):
        super().__init__(
            species="Mus musculus",
            precursor_overhangs=precursor_overhangs,
            n_term_weight=n_term_weight,
            aggregation=aggregation,
            max_peptide_length=max_peptide_length,
            use_full_9mer=use_full_9mer,
        )
