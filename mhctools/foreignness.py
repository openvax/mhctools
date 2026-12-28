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

"""Pathogen-homology foreignness ``R(s)``, Neoantigen Fitness, and self-dissimilarity.

Implements:
- Łuksza et al. 2017 (*Nature*) IEDB pathogen-homology TCR recognition potential
  ``R(s)`` (:class:`IEDBForeignness`) and Neoantigen Fitness model
  ``F = -(A * R)`` (:func:`luksza_amplitude`, :func:`neoantigen_fitness`,
  :class:`NeoantigenFitness`).
- Richman et al. 2019 (*Cell Systems*, Antigen.Garnish) self-proteome local
  alignment dissimilarity ``1 - R_self(s)`` (:class:`SelfDissimilarity`),
  differential agretopicity index (:func:`differential_agretopicity_index`),
  and composite threshold classification (:func:`antigen_garnish_classify`).

Both alignment-based predictors are scientifically distinct from
:class:`mhctools.WEIRDO` (which scores human-self k-mer category membership).
"""

from __future__ import annotations

from dataclasses import dataclass
import logging
import math
from numbers import Integral, Real
import os
from pathlib import Path
from typing import Iterable

import numpy as np

from .allele_normalization import normalize_allele_name_or_raw
from .local_alignment import (
    BLOSUM62_AMINO_ACIDS,
    ReferenceAlignmentIndex,
    _effective_gap_open,
    boltzmann_dissimilarity,
    boltzmann_recognition_potential,
    get_cached_proteome_seed_index,
    load_reference_sequences,
)
from .model_bundles import BUNDLES
from .pred import Kind, MeasurementContext, PeptideResult, Prediction
from .unsupported_residue import UnsupportedResidueError
from .wrapper_base import AlleleFreePredictor, NewModelPredictorMixin

logger = logging.getLogger(__name__)

CANONICAL_AMINO_ACIDS = frozenset(BLOSUM62_AMINO_ACIDS)

# Łuksza et al. 2017 (Nature) defaults
LUKSZA_DEFAULT_K = 4.86936
LUKSZA_DEFAULT_A = 26.0
LUKSZA_DEFAULT_CORRECTION_FACTOR = 0.0003

# Richman et al. 2019 (Antigen.Garnish, Cell Systems) defaults
ANTIGEN_GARNISH_DEFAULT_K = 4.86936
ANTIGEN_GARNISH_DEFAULT_A = 32.0
ANTIGEN_GARNISH_AFFINITY_THRESHOLD = 34.0
ANTIGEN_GARNISH_DAI_THRESHOLD = 10.0
ANTIGEN_GARNISH_DISSIMILARITY_THRESHOLD = 0.0
ANTIGEN_GARNISH_FOREIGNNESS_THRESHOLD = 1e-15

IEDB_EPITOPES_ENV = BUNDLES["iedb-foreignness"].reference_env
SELF_PROTEOME_ENV = BUNDLES["self-dissimilarity"].reference_env


def default_reference(name):
    """Prefer the configured reference, then a verified local installation."""
    from .artifacts import artifact_status

    source = os.environ.get(BUNDLES[name].reference_env)
    if source:
        return source
    status = artifact_status(name)
    if status.status != "ready":
        raise ValueError(status.detail)
    return Path(status.path)


def _validate_finite_float(value, name, *, min_value=None, min_exclusive=False, max_value=None):
    if isinstance(value, bool) or not isinstance(value, Real):
        raise ValueError(f"{name} must be a finite real number, got {value!r}")
    numeric = float(value)
    if not math.isfinite(numeric):
        raise ValueError(f"{name} must be finite, got {value!r}")
    if min_value is not None:
        if min_exclusive and numeric <= min_value:
            raise ValueError(f"{name} must be > {min_value}, got {numeric!r}")
        if not min_exclusive and numeric < min_value:
            raise ValueError(f"{name} must be >= {min_value}, got {numeric!r}")
    if max_value is not None and numeric > max_value:
        raise ValueError(f"{name} must be <= {max_value}, got {numeric!r}")
    return numeric


def _validate_peptide_list(peptides, min_len, max_len, predictor_name):
    cleaned = []
    for index, raw in enumerate(peptides):
        if not isinstance(raw, str):
            raise ValueError(
                f"{predictor_name} expected string peptide at index {index}, "
                f"got {type(raw).__name__}")
        peptide = raw.strip().upper()
        length = len(peptide)
        if length < min_len or length > max_len:
            raise ValueError(
                f"{predictor_name} supports peptides of length {min_len}-{max_len}; "
                f"got {raw!r} (length {length})")
        invalid = set(peptide) - CANONICAL_AMINO_ACIDS
        if invalid:
            raise UnsupportedResidueError(
                f"Peptide {peptide!r} contains non-standard amino acid(s): "
                f"{''.join(sorted(invalid))}",
                peptides=(peptide,),
                residues=invalid,
                input_indices=(index,),
                field="peptide",
                predictor_name=predictor_name,
            )
        cleaned.append(peptide)
    return cleaned


class IEDBForeignness(AlleleFreePredictor):
    """Łuksza et al. 2017 IEDB pathogen-homology TCR recognition potential ``R(s)``.

    Computes thermodynamic similarity against a reference corpus of positive
    IEDB epitopes using exact BLOSUM62 Smith-Waterman local alignment (no
    ``blastp`` binary required)::

        R(s) = S / (1 + S),   S = sum_{e in IEDB_+} exp(-k * (a - |s, e|))

    Parameters
    ----------
    reference_peptides : iterable of str, optional
        Positive IEDB epitope sequences. Mutually exclusive with
        ``reference_fasta``.
    reference_fasta : path-like or URL str, optional
        Local FASTA/text file or HTTP(S) URL (cached via ``datacache``). If
        both ``reference_peptides`` and ``reference_fasta`` are omitted, reads
        :data:`IEDB_EPITOPES_ENV` (``MHCTOOLS_IEDB_EPITOPES_FASTA``), then
        the local reference from ``mhctools fetch iedb-foreignness``.
    expected_sha256 : str, optional
        Optional expected SHA256 digest of the canonicalized reference corpus.
    k : float
        Steepness parameter (default ``4.86936``).
    a : float
        Alignment-score midpoint (default ``26.0``).
    gap_open : int
        Affine gap-open penalty (default ``-11``).
    gap_extend : int
        Affine gap-extend penalty (default ``-1``).
    gap_convention : {'pairwise2', 'biostrings'}
        Gap penalty convention (default ``'pairwise2'`` matching Łuksza 2017).
    min_peptide_length, max_peptide_length : int
        Supported peptide length bounds (default ``8``–``11``).
    """

    mhc_class = "none"
    prediction_method_name = "iedb_foreignness"

    def __init__(
            self,
            reference_peptides: Iterable[str] | None = None,
            reference_fasta: str | Path | None = None,
            *,
            expected_sha256: str | None = None,
            k: float = LUKSZA_DEFAULT_K,
            a: float = LUKSZA_DEFAULT_A,
            gap_open: int = -11,
            gap_extend: int = -1,
            gap_convention: str = "pairwise2",
            min_peptide_length: int = 8,
            max_peptide_length: int = 11):
        if reference_peptides is not None and reference_fasta is not None:
            raise ValueError(
                "Pass either reference_peptides or reference_fasta, not both")
        if reference_peptides is not None:
            source: str | Path | Iterable[str] = reference_peptides
        elif reference_fasta is not None:
            source = reference_fasta
        else:
            source = default_reference("iedb-foreignness")

        self.k = _validate_finite_float(k, "k", min_value=0.0, min_exclusive=True)
        self.a = _validate_finite_float(a, "a")
        _effective_gap_open(gap_open, gap_extend, gap_convention)
        self.gap_open = int(gap_open)
        self.gap_extend = int(gap_extend)
        self.gap_convention = gap_convention
        if isinstance(min_peptide_length, bool) or not isinstance(min_peptide_length, Integral):
            raise ValueError(f"min_peptide_length must be an integer, got {min_peptide_length!r}")
        if isinstance(max_peptide_length, bool) or not isinstance(max_peptide_length, Integral):
            raise ValueError(f"max_peptide_length must be an integer, got {max_peptide_length!r}")
        self.min_peptide_length = int(min_peptide_length)
        self.max_peptide_length = int(max_peptide_length)
        if self.min_peptide_length < 1 or self.max_peptide_length < self.min_peptide_length:
            raise ValueError("Invalid peptide length bounds")

        sequences, sha256 = load_reference_sequences(
            source, expected_sha256=expected_sha256)
        self.reference_sha256 = sha256
        self.n_reference_epitopes = len(sequences)
        self._index = ReferenceAlignmentIndex(sequences)

    @property
    def predictor_version(self) -> str:
        """Exact parameters and reference-corpus SHA256 for reproducible caching."""
        return (
            f"luksza2017-R:k={self.k:g}:a={self.a:g}:"
            f"gap={self.gap_convention}:go={self.gap_open}:ge={self.gap_extend}:"
            f"ref={self.reference_sha256[:12]}"
        )

    def __str__(self) -> str:
        return (
            f"IEDBForeignness(n_epitopes={self.n_reference_epitopes}, "
            f"k={self.k:g}, a={self.a:g})"
        )

    def _default_pred_kind(self):
        return Kind.foreignness

    def score_peptide(self, peptide: str) -> float:
        """Compute ``R(s)`` in ``[0, 1]`` for one validated peptide."""
        cleaned = _validate_peptide_list(
            [peptide], self.min_peptide_length, self.max_peptide_length,
            self.__class__.__name__)[0]
        scores = self._index.score_query(
            cleaned,
            gap_open=self.gap_open,
            gap_extend=self.gap_extend,
            gap_convention=self.gap_convention,
        )
        return boltzmann_recognition_potential(scores, k=self.k, a=self.a)

    def predict(self, peptides):
        """Predict IEDB pathogen-homology foreignness ``R(s)`` for peptides.

        Parameters
        ----------
        peptides : str or iterable of str
            Canonical peptides within ``[min_peptide_length, max_peptide_length]``.

        Returns
        -------
        list of PeptideResult
            One allele-free ``Kind.foreignness`` prediction per input peptide.
        """
        raw_list = [peptides] if isinstance(peptides, str) else list(peptides)
        if not raw_list:
            return []
        cleaned = _validate_peptide_list(
            raw_list, self.min_peptide_length, self.max_peptide_length,
            self.__class__.__name__)
        cache: dict[str, float] = {}
        context = MeasurementContext(
            estimate_type="fitted",
            score_semantics="iedb-pathogen-homology-R",
            detail=(
                f"Luksza et al. 2017 BLOSUM62 local-alignment foreignness "
                f"(k={self.k:g}, a={self.a:g}, n_epitopes={self.n_reference_epitopes}, "
                f"ref_sha256={self.reference_sha256[:12]})"
            ),
        )
        results = []
        for peptide in cleaned:
            score = cache.get(peptide)
            if score is None:
                sw_scores = self._index.score_query(
                    peptide,
                    gap_open=self.gap_open,
                    gap_extend=self.gap_extend,
                    gap_convention=self.gap_convention,
                )
                score = boltzmann_recognition_potential(
                    sw_scores, k=self.k, a=self.a)
                cache[peptide] = score
            results.append(PeptideResult(preds=(Prediction(
                kind=Kind.foreignness,
                score=score,
                peptide=peptide,
                predictor_name=self.prediction_method_name,
                predictor_version=self.predictor_version,
                measurement_context=context,
            ),)))
        return results


def luksza_amplitude(
        wt_affinity: float,
        mut_affinity: float,
        correction_factor: float = LUKSZA_DEFAULT_CORRECTION_FACTOR) -> float:
    """Łuksza et al. 2017 relative MHC binding amplitude ``A`` (Equation 9).

    Computes::

        A = (BA_WT / BA_mut) * (1 / (1 + correction_factor * BA_WT))

    Parameters
    ----------
    wt_affinity : float
        Wildtype peptide MHC binding affinity IC50 in nM (``>= 0``).
    mut_affinity : float
        Mutant peptide MHC binding affinity IC50 in nM (``> 0``).
    correction_factor : float
        Saturation correction ``e/[L]`` (default ``0.0003``; pass ``0.0`` to
        disable saturation correction).

    Returns
    -------
    float
        Non-negative relative binding amplitude ``A``.
    """
    wt = _validate_finite_float(wt_affinity, "wt_affinity", min_value=0.0)
    mut = _validate_finite_float(
        mut_affinity, "mut_affinity", min_value=0.0, min_exclusive=True)
    corr = _validate_finite_float(
        correction_factor, "correction_factor", min_value=0.0)
    return float((wt / mut) * (1.0 / (1.0 + corr * wt)))


@dataclass(frozen=True)
class NeoantigenFitnessResult:
    """Decomposed Łuksza et al. 2017 Neoantigen Fitness score for one neoepitope."""

    amplitude: float
    foreignness: float
    recognition_potential: float
    fitness: float


def neoantigen_fitness(
        wt_affinity: float,
        mut_affinity: float,
        foreignness: float,
        correction_factor: float = LUKSZA_DEFAULT_CORRECTION_FACTOR) -> NeoantigenFitnessResult:
    """Compute Łuksza et al. 2017 recognition potential ``A * R`` and fitness ``-(A * R)``.

    Parameters
    ----------
    wt_affinity : float
        Wildtype peptide binding affinity in nM (``>= 0``).
    mut_affinity : float
        Mutant peptide binding affinity in nM (``> 0``).
    foreignness : float
        IEDB pathogen-homology recognition potential ``R(s)`` in ``[0, 1]``.
    correction_factor : float
        Amplitude saturation correction (default ``0.0003``).

    Returns
    -------
    NeoantigenFitnessResult
        Contains ``amplitude`` (``A``), ``foreignness`` (``R``),
        ``recognition_potential`` (``A * R``, higher = more immunogenic),
        and ``fitness`` (``-(A * R)``, clone growth rate penalty).
    """
    amp = luksza_amplitude(
        wt_affinity, mut_affinity, correction_factor=correction_factor)
    rec = _validate_finite_float(
        foreignness, "foreignness", min_value=0.0, max_value=1.0)
    potential = float(amp * rec)
    return NeoantigenFitnessResult(
        amplitude=amp,
        foreignness=rec,
        recognition_potential=potential,
        fitness=-potential,
    )


class NeoantigenFitness(NewModelPredictorMixin):
    """Composable Łuksza et al. 2017 Neoantigen Fitness predictor.

    Accepts any ``mhctools`` MHC binding affinity predictor alongside an
    :class:`IEDBForeignness` instance, exposing the standard
    :meth:`predict` / :meth:`predict_dataframe` / :meth:`kind_support` API
    with per-allele ``(BA_mut, BA_WT)`` pairing, or scoring precomputed
    ``(wt_affinity, mut_affinity, foreignness)`` features directly via
    :meth:`score_from_features`.
    """

    prediction_method_name = "neoantigen_fitness"

    def __init__(
            self,
            affinity_predictor=None,
            foreignness_predictor: IEDBForeignness | str | None = None,
            *,
            correction_factor: float = LUKSZA_DEFAULT_CORRECTION_FACTOR):
        self.affinity_predictor = affinity_predictor
        self.foreignness_predictor = foreignness_predictor
        self.correction_factor = _validate_finite_float(
            correction_factor, "correction_factor", min_value=0.0)

    @property
    def predictor_version(self) -> str:
        """Parameter- and reference-versioned identifier."""
        ref_sha = getattr(self.foreignness_predictor, "reference_sha256", None)
        ref_tag = f":ref={ref_sha[:12]}" if ref_sha else ""
        return f"luksza2017-fitness:corr={self.correction_factor:g}{ref_tag}"

    def __str__(self) -> str:
        return (
            f"NeoantigenFitness(affinity_predictor={self.affinity_predictor!r}, "
            f"foreignness_predictor={self.foreignness_predictor!r}, "
            f"correction_factor={self.correction_factor:g})"
        )

    def kind_support(self) -> dict[str, dict[str, str]]:
        """Return supported prediction kind metadata."""
        mhc_class = "I"
        if (self.affinity_predictor is not None
                and hasattr(self.affinity_predictor, "kind_support")):
            info = self.affinity_predictor.kind_support().get(Kind.pMHC_affinity)
            if info and info.get("mhc_class") in ("I", "II", "both"):
                mhc_class = str(info["mhc_class"])
        return {
            Kind.immunogenicity: {
                "mhc_dependence": "single_allele",
                "mhc_class": mhc_class,
            },
        }

    def score_from_features(
            self,
            wt_affinity: float,
            mut_affinity: float,
            foreignness: float) -> NeoantigenFitnessResult:
        """Compute :class:`NeoantigenFitnessResult` from precomputed features."""
        return neoantigen_fitness(
            wt_affinity=wt_affinity,
            mut_affinity=mut_affinity,
            foreignness=foreignness,
            correction_factor=self.correction_factor,
        )

    def _predict_affinities_by_allele(
            self, peptides: list[str]) -> dict[str, dict[str, float]]:
        if self.affinity_predictor is None:
            raise ValueError(
                "NeoantigenFitness requires affinity_predictor to run end-to-end "
                "scoring; use score_from_features() for precomputed affinities")
        unique = list(dict.fromkeys(peptides))
        if hasattr(self.affinity_predictor, "predict"):
            results = self.affinity_predictor.predict(unique)
            affinities: dict[str, dict[str, float]] = {}
            for pep, res in zip(unique, results, strict=True):
                by_allele: dict[str, list[float]] = {}
                if hasattr(res, "preds"):
                    for pred in res.preds:
                        if pred.kind == Kind.pMHC_affinity and pred.value is not None:
                            key = (
                                normalize_allele_name_or_raw(str(pred.allele))
                                if pred.allele else ""
                            )
                            by_allele.setdefault(key, []).append(float(pred.value))
                elif hasattr(res, "affinity"):
                    raw_allele = getattr(res, "allele", "")
                    key = (
                        normalize_allele_name_or_raw(str(raw_allele))
                        if raw_allele else ""
                    )
                    by_allele[key] = [float(res.affinity)]
                if not by_allele:
                    raise ValueError(
                        f"affinity_predictor did not return an affinity value for {pep!r}")
                affinities[pep] = {
                    allele: min(vals) for allele, vals in by_allele.items()
                }
            return affinities
        preds = self.affinity_predictor.predict_peptides(unique)
        by_pep_allele: dict[str, dict[str, list[float]]] = {}
        for pred in preds:
            raw_allele = getattr(pred, "allele", "")
            key = (
                normalize_allele_name_or_raw(str(raw_allele))
                if raw_allele else ""
            )
            by_pep_allele.setdefault(pred.peptide, {}).setdefault(
                key, []).append(float(pred.affinity))
        missing = [pep for pep in unique if pep not in by_pep_allele]
        if missing:
            raise ValueError(
                f"affinity_predictor did not return an affinity value for {missing[:5]}")
        return {
            pep: {allele: min(vals) for allele, vals in by_pep_allele[pep].items()}
            for pep in unique
        }

    @staticmethod
    def _coerce_pair_inputs(peptides, reference_peptides=None):
        if isinstance(peptides, str):
            if reference_peptides is None:
                raise ValueError(
                    "NeoantigenFitness.predict() requires reference_peptides "
                    "alongside mutant peptides, or (mut_peptide, ref_peptide) tuples.")
            muts = [peptides]
            refs = (
                [reference_peptides]
                if isinstance(reference_peptides, str)
                else list(reference_peptides)
            )
        else:
            items = list(peptides)
            if not items:
                if reference_peptides is not None and len(list(reference_peptides)) != 0:
                    raise ValueError(
                        "reference_peptides length must match peptides length")
                return [], []
            if reference_peptides is None:
                muts, refs = [], []
                for idx, item in enumerate(items):
                    if isinstance(item, str) or not isinstance(item, Iterable):
                        raise ValueError(
                            "NeoantigenFitness.predict() requires reference_peptides "
                            "or (mut_peptide, ref_peptide) tuples; "
                            f"got {item!r} at index {idx}")
                    pair = tuple(item)
                    if len(pair) != 2:
                        raise ValueError(
                            f"Expected (mut_peptide, ref_peptide) 2-tuple at index "
                            f"{idx}, got length {len(pair)}")
                    muts.append(pair[0])
                    refs.append(pair[1])
            else:
                muts = items
                refs = (
                    [reference_peptides]
                    if isinstance(reference_peptides, str)
                    else list(reference_peptides)
                )

        from ._validation import normalize_peptides

        muts = normalize_peptides(muts, name="peptides")
        refs = normalize_peptides(refs, name="reference_peptides")
        if len(muts) != len(refs):
            raise ValueError(
                f"mut_peptides length ({len(muts)}) must match "
                f"ref_peptides length ({len(refs)})")
        return muts, refs

    def _score_pairs_by_allele(
            self,
            muts: list[str],
            refs: list[str],
    ) -> list[tuple[str, list[tuple[str, NeoantigenFitnessResult]]]]:
        if not muts:
            return []
        if self.foreignness_predictor is None:
            raise ValueError(
                "NeoantigenFitness requires foreignness_predictor for end-to-end "
                "scoring; use score_from_features() for precomputed values or "
                "run inside a Panel with an upstream IEDBForeignness step")
        if isinstance(self.affinity_predictor, str):
            raise ValueError(
                f"affinity_predictor={self.affinity_predictor!r} is a Panel "
                "step name; run inside a Panel or pass a predictor instance directly")
        if isinstance(self.foreignness_predictor, str):
            raise ValueError(
                f"foreignness_predictor={self.foreignness_predictor!r} is a Panel "
                "step name; run inside a Panel or pass a predictor instance directly")

        aff_map = self._predict_affinities_by_allele(muts + refs)
        foreignness_results = self.foreignness_predictor.predict(muts)
        output: list[tuple[str, list[tuple[str, NeoantigenFitnessResult]]]] = []
        for mut, ref, f_res in zip(muts, refs, foreignness_results, strict=True):
            foreignness_preds = [
                pred for pred in f_res.preds
                if pred.kind == Kind.foreignness and pred.score is not None
            ]
            if not foreignness_preds:
                raise ValueError(
                    f"foreignness_predictor did not return a Kind.foreignness score for {mut!r}")
            foreignness = float(foreignness_preds[0].score)
            mut_by_allele = aff_map[mut]
            ref_by_allele = aff_map[ref]
            shared_alleles = [
                allele for allele in mut_by_allele if allele in ref_by_allele
            ]
            if not shared_alleles:
                raise ValueError(
                    f"No shared alleles between mutant {mut!r} "
                    f"({sorted(mut_by_allele)}) and reference {ref!r} "
                    f"({sorted(ref_by_allele)})")
            dropped = sorted((set(mut_by_allele) | set(ref_by_allele)) - set(shared_alleles))
            if dropped:
                logger.warning(
                    "NeoantigenFitness dropped non-overlapping allele(s) %s for "
                    "peptide pair (%r, %r); keeping shared allele(s) %s",
                    dropped, mut, ref, shared_alleles)
            per_allele = [
                (
                    allele,
                    self.score_from_features(
                        wt_affinity=ref_by_allele[allele],
                        mut_affinity=mut_by_allele[allele],
                        foreignness=foreignness,
                    ),
                )
                for allele in shared_alleles
            ]
            output.append((mut, per_allele))
        return output

    def predict(
            self,
            peptides,
            reference_peptides=None) -> list[PeptideResult]:
        """Predict per-allele Łuksza et al. 2017 recognition potential ``A * R``.

        Parameters
        ----------
        peptides : str or iterable
            Either mutant peptide sequence(s) paired with ``reference_peptides``,
            or an iterable of ``(mut_peptide, ref_peptide)`` tuples.
        reference_peptides : str or iterable of str, optional
            Wildtype reference peptide(s) corresponding to ``peptides``.

        Returns
        -------
        list of PeptideResult
            One :class:`PeptideResult` per input peptide, carrying one
            ``Kind.immunogenicity`` :class:`Prediction` per shared allele with
            ``score = recognition_potential`` (higher = more immunogenic).
        """
        muts, refs = self._coerce_pair_inputs(
            peptides, reference_peptides=reference_peptides)
        scored = self._score_pairs_by_allele(muts, refs)
        results = []
        for mut, per_allele in scored:
            preds = []
            for allele, res in per_allele:
                context = MeasurementContext(
                    estimate_type="fitted",
                    score_semantics="luksza2017-recognition-potential",
                    detail=(
                        f"Luksza et al. 2017 recognition potential A*R "
                        f"(A={res.amplitude:.6g}, R={res.foreignness:.6g}, "
                        f"fitness={res.fitness:.6g})"
                    ),
                )
                preds.append(Prediction(
                    kind=Kind.immunogenicity,
                    score=res.recognition_potential,
                    peptide=mut,
                    allele=allele,
                    predictor_name=self.prediction_method_name,
                    predictor_version=self.predictor_version,
                    measurement_context=context,
                ))
            results.append(PeptideResult(preds=tuple(preds)))
        return results

    def score_pairs(
            self,
            mut_peptides: Iterable[str],
            ref_peptides: Iterable[str]) -> list[NeoantigenFitnessResult]:
        """Score paired ``(mut_peptide, ref_peptide)`` neoantigens end-to-end.

        When ``affinity_predictor`` evaluates multiple alleles, mutant and
        wildtype affinities are paired **per allele** and the allele maximizing
        ``recognition_potential`` is returned.
        """
        muts, refs = self._coerce_pair_inputs(
            mut_peptides, reference_peptides=ref_peptides)
        scored = self._score_pairs_by_allele(muts, refs)
        return [
            max(
                (res for _, res in per_allele),
                key=lambda r: r.recognition_potential,
            )
            for _, per_allele in scored
        ]


class SelfDissimilarity(AlleleFreePredictor):
    """Richman et al. 2019 (Antigen.Garnish) self-proteome alignment dissimilarity.

    Computes ``dissimilarity = 1 - R_self(s)`` via BLOSUM62 local alignment
    against a reference self proteome (distinct from both exact k-mer
    :class:`mhctools.WEIRDO` and pathogen-homology :class:`IEDBForeignness`)::

        dissimilarity(s) = 1 / (1 + sum_{p in self} exp(-k * (a - |s, p|)))

    Uses exact vectorized Smith-Waterman for small proteomes and a BLOSUM62
    3-mer neighborhood seed index with exact Smith-Waterman refinement for full
    proteomes, requiring no external ``blastp`` binary.

    Parameters
    ----------
    reference_proteome : iterable of str, optional
        Reference self protein or peptide sequences. Mutually exclusive with
        ``reference_fasta``.
    reference_fasta : path-like or URL str, optional
        Local FASTA (plain or ``.gz``) or HTTP(S) URL (cached via
        ``datacache``). If omitted alongside ``reference_proteome``, reads
        :data:`SELF_PROTEOME_ENV` (``MHCTOOLS_SELF_PROTEOME_FASTA``), then
        the local reference from ``mhctools fetch self-dissimilarity``.
    expected_sha256 : str, optional
        Optional expected SHA256 digest of the canonicalized reference proteome.
    k : float
        Steepness parameter (default ``4.86936``).
    a : float
        Alignment-score midpoint (default ``32.0``, matching Richman et al. 2019).
    gap_open, gap_extend : int
        Affine gap penalties (defaults ``-11``, ``-1``).
    gap_convention : {'biostrings', 'pairwise2'}
        Defaults to ``'biostrings'`` matching ``antigen.garnish``'s
        ``Biostrings::pairwiseAlignment``.
    seed_threshold : int
        BLOSUM62 3-mer neighborhood threshold when indexing full proteomes
        (default ``11``, matching BLASTP ``T=11``).
    min_peptide_length, max_peptide_length : int
        Supported peptide length bounds (default ``8``–``14``).
    """

    mhc_class = "none"
    prediction_method_name = "self_dissimilarity"

    def __init__(
            self,
            reference_proteome: Iterable[str] | None = None,
            reference_fasta: str | Path | None = None,
            *,
            expected_sha256: str | None = None,
            k: float = ANTIGEN_GARNISH_DEFAULT_K,
            a: float = ANTIGEN_GARNISH_DEFAULT_A,
            gap_open: int = -11,
            gap_extend: int = -1,
            gap_convention: str = "biostrings",
            seed_threshold: int = 11,
            min_peptide_length: int = 8,
            max_peptide_length: int = 14):
        if reference_proteome is not None and reference_fasta is not None:
            raise ValueError(
                "Pass either reference_proteome or reference_fasta, not both")
        if reference_proteome is not None:
            source: str | Path | Iterable[str] = reference_proteome
        elif reference_fasta is not None:
            source = reference_fasta
        else:
            source = default_reference("self-dissimilarity")

        self.k = _validate_finite_float(k, "k", min_value=0.0, min_exclusive=True)
        self.a = _validate_finite_float(a, "a")
        _effective_gap_open(gap_open, gap_extend, gap_convention)
        self.gap_open = int(gap_open)
        self.gap_extend = int(gap_extend)
        self.gap_convention = gap_convention
        if isinstance(seed_threshold, bool) or not isinstance(seed_threshold, Integral):
            raise ValueError(f"seed_threshold must be an integer, got {seed_threshold!r}")
        if isinstance(min_peptide_length, bool) or not isinstance(min_peptide_length, Integral):
            raise ValueError(f"min_peptide_length must be an integer, got {min_peptide_length!r}")
        if isinstance(max_peptide_length, bool) or not isinstance(max_peptide_length, Integral):
            raise ValueError(f"max_peptide_length must be an integer, got {max_peptide_length!r}")
        self.seed_threshold = int(seed_threshold)
        self.min_peptide_length = int(min_peptide_length)
        self.max_peptide_length = int(max_peptide_length)
        if self.min_peptide_length < 3 or self.max_peptide_length < self.min_peptide_length:
            raise ValueError("Invalid peptide length bounds (min_peptide_length >= 3)")

        sequences, sha256 = load_reference_sequences(
            source, expected_sha256=expected_sha256)
        self.reference_sha256 = sha256
        self.n_reference_proteins = len(sequences)
        self._index = get_cached_proteome_seed_index(
            sequences, sha256, seed_threshold=self.seed_threshold)

    @property
    def predictor_version(self) -> str:
        """Exact parameters and reference-proteome SHA256 for caching."""
        return (
            f"richman2019-dissimilarity:k={self.k:g}:a={self.a:g}:"
            f"gap={self.gap_convention}:go={self.gap_open}:ge={self.gap_extend}:"
            f"seed={self.seed_threshold}:ref={self.reference_sha256[:12]}"
        )

    def __str__(self) -> str:
        return (
            f"SelfDissimilarity(n_proteins={self.n_reference_proteins}, "
            f"k={self.k:g}, a={self.a:g})"
        )

    def _default_pred_kind(self):
        return Kind.foreignness

    def score_peptide(self, peptide: str) -> float:
        """Compute self-proteome alignment dissimilarity in ``[0, 1]``."""
        cleaned = _validate_peptide_list(
            [peptide], self.min_peptide_length, self.max_peptide_length,
            self.__class__.__name__)[0]
        sw_scores = self._index.score_query(
            cleaned,
            gap_open=self.gap_open,
            gap_extend=self.gap_extend,
            gap_convention=self.gap_convention,
        )
        return boltzmann_dissimilarity(sw_scores, k=self.k, a=self.a)

    def predict(self, peptides):
        """Predict self-proteome alignment dissimilarity for peptides.

        Parameters
        ----------
        peptides : str or iterable of str
            Canonical peptides within ``[min_peptide_length, max_peptide_length]``.

        Returns
        -------
        list of PeptideResult
            One allele-free ``Kind.foreignness`` prediction per input peptide
            (higher = more dissimilar to the reference self proteome).
        """
        raw_list = [peptides] if isinstance(peptides, str) else list(peptides)
        if not raw_list:
            return []
        cleaned = _validate_peptide_list(
            raw_list, self.min_peptide_length, self.max_peptide_length,
            self.__class__.__name__)
        cache: dict[str, float] = {}
        context = MeasurementContext(
            estimate_type="fitted",
            score_semantics="self-proteome-alignment-dissimilarity",
            detail=(
                f"Richman et al. 2019 BLOSUM62 self-proteome alignment "
                f"dissimilarity (k={self.k:g}, a={self.a:g}, "
                f"n_proteins={self.n_reference_proteins}, "
                f"ref_sha256={self.reference_sha256[:12]})"
            ),
        )
        results = []
        for peptide in cleaned:
            score = cache.get(peptide)
            if score is None:
                sw_scores = self._index.score_query(
                    peptide,
                    gap_open=self.gap_open,
                    gap_extend=self.gap_extend,
                    gap_convention=self.gap_convention,
                )
                score = boltzmann_dissimilarity(sw_scores, k=self.k, a=self.a)
                cache[peptide] = score
            results.append(PeptideResult(preds=(Prediction(
                kind=Kind.foreignness,
                score=score,
                peptide=peptide,
                predictor_name=self.prediction_method_name,
                predictor_version=self.predictor_version,
                measurement_context=context,
            ),)))
        return results


def differential_agretopicity_index(
        wt_affinity: float,
        mut_affinity: float) -> float:
    """Compute Differential Agretopicity Index ``DAI = BA_WT / BA_mut``.

    Higher DAI indicates stronger mutant MHC binding relative to wildtype
    (note: this is the reciprocal of TESLA's agretopicity ratio
    ``BA_mut / BA_WT``).
    """
    wt = _validate_finite_float(wt_affinity, "wt_affinity", min_value=0.0)
    mut = _validate_finite_float(
        mut_affinity, "mut_affinity", min_value=0.0, min_exclusive=True)
    return float(wt / mut)


def antigen_garnish_classify(
        affinity: float,
        dai: float | None,
        dissimilarity: float,
        foreignness: float,
        *,
        affinity_threshold: float = ANTIGEN_GARNISH_AFFINITY_THRESHOLD,
        dai_threshold: float = ANTIGEN_GARNISH_DAI_THRESHOLD,
        dissimilarity_threshold: float = ANTIGEN_GARNISH_DISSIMILARITY_THRESHOLD,
        foreignness_threshold: float = ANTIGEN_GARNISH_FOREIGNNESS_THRESHOLD) -> bool:
    """Evaluate Antigen.Garnish (Richman et al. 2019) composite filter.

    Matches ``antigen.garnish::garnish_antigens()`` strict inequalities:
    ``affinity < 34 nM`` AND ``dai > 10`` AND ``dissimilarity > 0`` AND
    ``foreignness > 1e-15`` (returns ``False`` when ``dai is None`` or NaN).
    """
    aff = _validate_finite_float(affinity, "affinity", min_value=0.0)
    diss = _validate_finite_float(
        dissimilarity, "dissimilarity", min_value=0.0, max_value=1.0)
    for_val = _validate_finite_float(
        foreignness, "foreignness", min_value=0.0, max_value=1.0)
    t_aff = _validate_finite_float(
        affinity_threshold, "affinity_threshold", min_value=0.0)
    t_dai = _validate_finite_float(
        dai_threshold, "dai_threshold", min_value=0.0)
    t_diss = _validate_finite_float(
        dissimilarity_threshold, "dissimilarity_threshold",
        min_value=0.0, max_value=1.0)
    t_for = _validate_finite_float(
        foreignness_threshold, "foreignness_threshold",
        min_value=0.0, max_value=1.0)

    if dai is None or (isinstance(dai, (float, np.floating)) and np.isnan(dai)):
        return False
    dai_val = _validate_finite_float(dai, "dai", min_value=0.0)
    return bool(
        aff < t_aff
        and dai_val > t_dai
        and diss > t_diss
        and for_val > t_for
    )
