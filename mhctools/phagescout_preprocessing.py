"""Faithful 18-feature PhageScout mature-protein preprocessing and imputation contract.

The released Zenodo 21387981 phage-only XGBoost boosters for human ELANE and
CTSG expect 18 features in an exact column order: raw, within-mature-protein
min-max (``_01``), and within-mature-protein sample-standard-deviation Z-score
(``_z``, ``ddof=1``) for each of six sequence features.

The released RDS booster attributes do not contain the ``train_medians``
vectors computed in memory during author training. This module reproduces the
exact mature-protein landscape calculation, enforces explicit parent-protein
context for embedded peptide queries, supports complete-row conformance without
imputation, and refuses to fabricate missing training medians (never silently
substituting zeros, current-protein medians, or XGBoost native missing-value
routing). Structural classifiers remain strictly separate.
"""

from __future__ import annotations

from dataclasses import dataclass
import hashlib
import json
import math
from pathlib import Path
import re
from types import MappingProxyType
from typing import Mapping, Optional, Tuple

import numpy as np
import pandas as pd

from .peptide_input import CANONICAL_AMINO_ACIDS
from .phagescout import ENZYMES, PhageScout


# Phage-only RDS files in Zenodo 21387981, verified against the deposit's MD5
# values before hashing. Structural and joint boosters are different models.
PHAGESCOUT_BOOSTERS = {
    ("ELANE", False): "204f0f370feaf01f9097ee1ef08744b5f554c0b11bba865b530bf2d940f1e777",
    ("ELANE", True): "713d4b42cfb7443061b93dba51bb905b7afefac78a910fd69256ffdd91df2e28",
    ("CTSG", False): "66ad3deb68b6f7b73cbf9028df39ff9244aafd79e248e496f2f93eb7ab83b4e2",
    ("CTSG", True): "f98247ce7b8669f90e4ac7c168091e9b18e7ad90e009c2d5daf700701a3d9a28",
}


PHAGESCOUT_BASE_FEATURES: Tuple[str, ...] = (
    "pwm_deseq2",
    "pep_deseq2",
    "pwm_relaxed_aligned",
    "pwm_relaxed_unaligned",
    "pep_relaxed_aligned",
    "pep_relaxed_unaligned",
)

# Exact 18-feature column order verified from PhageScout_code.Rmd (pwm_labels)
# and the released Zenodo 21387981 phage-only XGBoost boosters.
PHAGESCOUT_CLASSIFIER_FEATURES: Tuple[str, ...] = (
    "pwm_deseq2",
    "pwm_deseq2_01",
    "pwm_deseq2_z",
    "pep_deseq2",
    "pep_deseq2_01",
    "pep_deseq2_z",
    "pwm_relaxed_aligned",
    "pwm_relaxed_aligned_01",
    "pwm_relaxed_aligned_z",
    "pwm_relaxed_unaligned",
    "pwm_relaxed_unaligned_01",
    "pwm_relaxed_unaligned_z",
    "pep_relaxed_aligned",
    "pep_relaxed_aligned_01",
    "pep_relaxed_aligned_z",
    "pep_relaxed_unaligned",
    "pep_relaxed_unaligned_01",
    "pep_relaxed_unaligned_z",
)

_FEATURE_TO_PROFILE = {
    "pwm_deseq2": "pwm-deseq2",
    "pep_deseq2": "peptide-deseq2",
    "pwm_relaxed_aligned": "pwm-relaxed-aligned",
    "pwm_relaxed_unaligned": "pwm-relaxed-unaligned",
    "pep_relaxed_aligned": "peptide-relaxed-aligned",
    "pep_relaxed_unaligned": "peptide-relaxed-unaligned",
}

_SHA256_RE = re.compile(r"^[0-9a-f]{64}$")

# Conservative floor preventing an isolated short vaccine peptide from being
# silently min-max / Z-score normalized as if it were a complete mature protein.
DEFAULT_MIN_MATURE_PROTEIN_LENGTH = 50


def _validate_canonical_sequence(sequence: str, label: str) -> str:
    if not isinstance(sequence, str) or not sequence:
        raise ValueError("%s must be a non-empty canonical amino-acid sequence" % label)
    if sequence != sequence.upper() or not set(sequence) <= CANONICAL_AMINO_ACIDS:
        raise ValueError(
            "%s must contain only uppercase canonical amino acids (ACDEFGHIKLMNPQRSTVWY)"
            % label
        )
    return sequence


@dataclass(frozen=True)
class PhageScoutParentContext:
    """Explicit mature-protein normalization context for PhageScout classifier features.

    PhageScout's within-protein ``_01`` and ``_z`` features depend on the
    complete scored landscape of the mature substrate protein. Normalizing an
    isolated short vaccine peptide alters the feature distribution and is
    rejected unless an explicit parent sequence context is supplied.

    Parameters
    ----------
    parent_sequence : str
        Complete mature-protein sequence (canonical uppercase amino acids).
    accession : str
        Source protein identifier (e.g. UniProt accession ``"P01009"``).
    source_start : int
        Zero-based offset of ``parent_sequence`` within the full precursor
        (e.g. ``24`` for mature alpha-1-antitrypsin after its signal peptide).
    query_peptide : str, optional
        Optional embedded peptide sequence whose internal bonds are queried
        after normalizing over the full ``parent_sequence``.
    query_start : int, optional
        Zero-based start offset of ``query_peptide`` within ``parent_sequence``.
    min_parent_length : int
        Minimum mature-protein length guard (default ``50``) to prevent
        silently treating a short peptide as a complete mature protein.
    """

    parent_sequence: str
    accession: str
    source_start: int = 0
    query_peptide: Optional[str] = None
    query_start: Optional[int] = None
    min_parent_length: int = DEFAULT_MIN_MATURE_PROTEIN_LENGTH

    def __post_init__(self):
        parent = _validate_canonical_sequence(self.parent_sequence, "parent_sequence")
        if not isinstance(self.accession, str) or not self.accession.strip():
            raise ValueError("accession must be a non-empty string")
        if isinstance(self.source_start, bool) or not isinstance(self.source_start, int) or self.source_start < 0:
            raise ValueError("source_start must be a nonnegative integer")
        if (isinstance(self.min_parent_length, bool)
                or not isinstance(self.min_parent_length, int)
                or self.min_parent_length < 9):
            raise ValueError("min_parent_length must be an integer >= 9")
        if len(parent) < self.min_parent_length:
            raise ValueError(
                "parent_sequence length %d is below min_parent_length=%d; "
                "do not silently normalize an isolated short peptide as a complete "
                "mature protein" % (len(parent), self.min_parent_length)
            )
        if (self.query_peptide is None) != (self.query_start is None):
            raise ValueError("query_peptide and query_start must be supplied together")
        if self.query_peptide is not None:
            peptide = _validate_canonical_sequence(self.query_peptide, "query_peptide")
            if len(peptide) < 2:
                raise ValueError("query_peptide must contain at least 2 residues")
            start = self.query_start
            assert start is not None
            if isinstance(start, bool) or not isinstance(start, int) or start < 0:
                raise ValueError("query_start must be a nonnegative integer")
            end = start + len(peptide)
            if end > len(parent) or parent[start:end] != peptide:
                raise ValueError(
                    "query_peptide %r does not match parent_sequence[%d:%d]"
                    % (peptide, start, end)
                )

    def query_bond_range(self) -> Tuple[int, int]:
        """Return inclusive 1-based bond bounds in ``parent_sequence`` coordinates."""
        if self.query_peptide is None or self.query_start is None:
            return (1, len(self.parent_sequence) - 1)
        first_bond = self.query_start + 1
        last_bond = self.query_start + len(self.query_peptide) - 1
        return (first_bond, last_bond)


@dataclass(frozen=True)
class PhageScoutImputationMedians:
    """Versioned, checksummed training-median vector for one PhageScout booster.

    Balanced and unbalanced boosters have distinct training distributions and
    cannot share median vectors.
    """

    enzyme: str
    balanced: bool
    medians: Mapping[str, float]
    source_url: str
    source_sha256: str
    model_version: str

    def __post_init__(self):
        if self.enzyme not in ENZYMES:
            raise ValueError("enzyme must be one of %s, got %r" % (sorted(ENZYMES), self.enzyme))
        if not isinstance(self.balanced, bool):
            raise ValueError("balanced must be a bool")
        if not isinstance(self.source_url, str) or not self.source_url.startswith(("https://", "http://")):
            raise ValueError("source_url must be a URL")
        digest = str(self.source_sha256).strip().lower()
        if not _SHA256_RE.fullmatch(digest):
            raise ValueError("source_sha256 must be a 64-character lowercase hex SHA-256")
        object.__setattr__(self, "source_sha256", digest)
        if not isinstance(self.model_version, str) or not self.model_version.strip():
            raise ValueError("model_version must be a non-empty string")
        missing = set(PHAGESCOUT_CLASSIFIER_FEATURES) - set(self.medians)
        extra = set(self.medians) - set(PHAGESCOUT_CLASSIFIER_FEATURES)
        if missing or extra:
            raise ValueError(
                "medians must match exact PHAGESCOUT_CLASSIFIER_FEATURES "
                "(missing=%s, extra=%s)" % (sorted(missing), sorted(extra))
            )
        cleaned = {}
        for key in PHAGESCOUT_CLASSIFIER_FEATURES:
            val = self.medians[key]
            if isinstance(val, bool) or not isinstance(val, (int, float)) or not math.isfinite(val):
                raise ValueError("Median for %r must be a finite real number" % key)
            cleaned[key] = float(val)
        object.__setattr__(self, "medians", MappingProxyType(cleaned))

    @classmethod
    def from_json(cls, path, *, source_url, expected_sha256):
        """Read a separately supplied training vector tied to a specific released booster.

        Parameters
        ----------
        path : path-like
            JSON with enzyme, balanced, booster_sha256, feature_names and train_medians.
            The last two fields must be aligned arrays in the native feature order.
        source_url : str
            Publisher's URL for the median vector.
        expected_sha256 : str
            Independently obtained SHA-256 for the JSON bytes. The digest verifies
            identity only. The caller must establish the publisher and provenance.

        Returns
        -------
        PhageScoutImputationMedians
            Training values bound to the named phage-only booster.
        """
        raw = Path(path).read_bytes()
        digest = hashlib.sha256(raw).hexdigest()
        if digest != expected_sha256:
            raise ValueError(f"Training medians SHA-256 mismatch at {path}. Check the publisher's digest.")
        data = json.loads(raw)
        fields = {"enzyme", "balanced", "booster_sha256", "feature_names", "train_medians"}
        if not isinstance(data, dict) or set(data) != fields:
            raise ValueError(f"Expected PhageScout median fields {sorted(fields)}")
        enzyme, balanced = data["enzyme"], data["balanced"]
        if not isinstance(enzyme, str) or enzyme not in ENZYMES or not isinstance(balanced, bool):
            raise ValueError("Expected ELANE or CTSG and an explicit balanced boolean")
        booster = PHAGESCOUT_BOOSTERS[enzyme, balanced]
        if data["booster_sha256"] != booster:
            raise ValueError(f"Wrong Zenodo 21387981 booster digest for {enzyme}, balanced={balanced}")
        if data["feature_names"] != list(PHAGESCOUT_CLASSIFIER_FEATURES):
            raise ValueError("Training medians must follow the released 18-feature order")
        values = data["train_medians"]
        if not isinstance(values, list) or len(values) != len(PHAGESCOUT_CLASSIFIER_FEATURES):
            raise ValueError("Expected all 18 training medians")
        return cls(enzyme, balanced, dict(zip(PHAGESCOUT_CLASSIFIER_FEATURES, values, strict=True)),
                   source_url, digest, f"zenodo.21387981:{booster}")

    @property
    def booster_identity(self) -> str:
        """Canonical booster identifier preserving enzyme and balanced/unbalanced split."""
        suffix = "balanced" if self.balanced else "unbalanced"
        return "phagescout-%s-phage-%s" % (self.enzyme.lower(), suffix)


def _normalize_landscape_column(values: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    """Compute within-mature-protein min-max (``_01``) and sample-SD Z-score (``_z``).

    Matches ``PhageScout_code.Rmd`` lines 1462–1496:
    - ``_01`` returns ``NaN`` when fewer than 2 finite values exist or range is 0.
    - ``_z`` uses R's sample standard deviation (``ddof=1``) and returns ``NaN``
      when fewer than 2 finite values exist or ``sd == 0``.
    - Missing (``NaN``) sites remain ``NaN``.
    """
    arr = np.asarray(values, dtype=float)
    valid = np.isfinite(arr)
    out_01 = np.full_like(arr, np.nan, dtype=float)
    out_z = np.full_like(arr, np.nan, dtype=float)
    if int(np.sum(valid)) < 2:
        return out_01, out_z
    finite = arr[valid]
    lo = float(np.min(finite))
    hi = float(np.max(finite))
    span = hi - lo
    if span != 0.0:
        out_01[valid] = (finite - lo) / span
    mean = float(np.mean(finite))
    sd = float(np.std(finite, ddof=1))
    if sd != 0.0:
        out_z[valid] = (finite - mean) / sd
    return out_01, out_z


def extract_phagescout_landscape_features(
        context: PhageScoutParentContext,
        *,
        enzyme: str,
        profile_dir=None,
        pep_deseq2_scores: Optional[Mapping[int, Optional[float]]] = None,
) -> pd.DataFrame:
    """Compute all 18 PhageScout phage-only features over a complete mature protein.

    Parameters
    ----------
    context : PhageScoutParentContext
        Complete mature-protein sequence context (and optional embedded peptide
        slice). Normalization always runs over the complete ``parent_sequence``
        before slicing to ``query_peptide``.
    enzyme : str
        ``"ELANE"`` or ``"CTSG"``.
    profile_dir : str or pathlib.Path, optional
        Directory containing the optional full ``peptide-deseq2`` lookup tables
        (from ``mhctools fetch phagescout`` or ``PHAGESCOUT_HOME``). Ignored
        when ``pep_deseq2_scores`` is explicitly supplied.
    pep_deseq2_scores : mapping of int -> float or None, optional
        Optional precomputed raw ``pep_deseq2`` scores keyed by 1-based bond
        position in ``parent_sequence`` (or ``source_bond`` if
        ``context.source_start`` offsets are used? Always 1-based bond index
        in ``parent_sequence``, ``1..len(parent_sequence)-1``). Allows offline
        conformance verification against deposited tables without downloading
        the 32.6 MB optional DESeq2 tables.

    Returns
    -------
    pandas.DataFrame
        One row per bond in ``context.query_bond_range()`` with columns
        ``accession``, ``bond``, ``source_bond``, ``peptide_bond`` (when
        ``query_peptide`` is set), followed by the exact 18 columns in
        :data:`PHAGESCOUT_CLASSIFIER_FEATURES`. Sparse unmatched peptide-profile
        sites remain ``NaN``.
    """
    if not isinstance(context, PhageScoutParentContext):
        raise TypeError("context must be a PhageScoutParentContext")
    if enzyme not in ENZYMES:
        raise ValueError("enzyme must be one of %s, got %r" % (sorted(ENZYMES), enzyme))

    n_bonds = len(context.parent_sequence) - 1
    raw_by_feature = {}

    for feature in PHAGESCOUT_BASE_FEATURES:
        arr = np.full(n_bonds, np.nan, dtype=float)
        if feature == "pep_deseq2" and pep_deseq2_scores is not None:
            for bond, val in pep_deseq2_scores.items():
                if isinstance(bond, bool) or not isinstance(bond, int) or not 1 <= bond <= n_bonds:
                    raise ValueError(
                        "pep_deseq2_scores bond index %r is out of range 1..%d for "
                        "parent_sequence length %d"
                        % (bond, n_bonds, len(context.parent_sequence))
                    )
                if val is not None:
                    arr[bond - 1] = float(val)
        else:
            profile = _FEATURE_TO_PROFILE[feature]
            kwargs = {"enzyme": enzyme, "profile": profile}
            if profile == "peptide-deseq2" and profile_dir is not None:
                kwargs["profile_dir"] = profile_dir
            predictor = PhageScout(**kwargs)
            result = predictor.predict(context.parent_sequence)
            for site in result.sites:
                if site.score is not None:
                    arr[site.bond - 1] = float(site.score)
        raw_by_feature[feature] = arr

    columns = {
        "accession": [context.accession] * n_bonds,
        "bond": list(range(1, n_bonds + 1)),
        "source_bond": [context.source_start + b for b in range(1, n_bonds + 1)],
    }
    for feature in PHAGESCOUT_BASE_FEATURES:
        raw = raw_by_feature[feature]
        scaled_01, scaled_z = _normalize_landscape_column(raw)
        columns[feature] = raw
        columns[feature + "_01"] = scaled_01
        columns[feature + "_z"] = scaled_z

    df = pd.DataFrame(columns)
    first_bond, last_bond = context.query_bond_range()
    sliced = df[(df["bond"] >= first_bond) & (df["bond"] <= last_bond)].copy()
    if context.query_peptide is not None and context.query_start is not None:
        sliced.insert(3, "peptide_bond", sliced["bond"] - context.query_start)
    return sliced.reset_index(drop=True)


def prepare_phagescout_classifier_matrix(
        landscape: pd.DataFrame,
        *,
        enzyme: str,
        balanced: bool,
        imputation_medians: Optional[PhageScoutImputationMedians] = None,
        allow_complete_rows_only: bool = False,
) -> dict:
    """Prepare an exact 18-feature float64 matrix for a PhageScout phage-only booster.

    Parameters
    ----------
    landscape : pandas.DataFrame
        Feature table from :func:`extract_phagescout_landscape_features` (or a
        deposited table containing all 18 :data:`PHAGESCOUT_CLASSIFIER_FEATURES`).
    enzyme : str
        ``"ELANE"`` or ``"CTSG"``.
    balanced : bool
        Whether preparing inputs for the balanced or unbalanced booster.
    imputation_medians : PhageScoutImputationMedians, optional
        Verified, versioned training medians matching ``(enzyme, balanced)``.
        Required whenever any row contains ``NaN`` unless
        ``allow_complete_rows_only=True``.
    allow_complete_rows_only : bool
        When True and ``imputation_medians`` is None, retain only rows with all
        18 features finite (matching complete-row booster conformance without
        imputation) and report sparse rows as unassessed.

    Returns
    -------
    dict
        ``matrix`` (``np.ndarray`` of shape ``(n_scored, 18)``), ``row_indices``,
        ``unassessed_row_indices``, ``feature_names``, ``booster_identity``,
        ``imputed_counts``, and ``imputation_provenance``.
    """
    if enzyme not in ENZYMES:
        raise ValueError("enzyme must be one of %s, got %r" % (sorted(ENZYMES), enzyme))
    if not isinstance(balanced, bool):
        raise ValueError("balanced must be a bool")
    duplicates = set(landscape.columns[landscape.columns.duplicated()]) & set(PHAGESCOUT_CLASSIFIER_FEATURES)
    if duplicates:
        raise ValueError(f"Duplicate classifier features {sorted(duplicates)}")
    missing_cols = [c for c in PHAGESCOUT_CLASSIFIER_FEATURES if c not in landscape.columns]
    if missing_cols:
        raise ValueError("landscape is missing PhageScout classifier features: %s" % missing_cols)

    booster_id = "phagescout-%s-phage-%s" % (
        enzyme.lower(), "balanced" if balanced else "unbalanced")
    raw_matrix = landscape.loc[:, list(PHAGESCOUT_CLASSIFIER_FEATURES)].to_numpy(dtype=float, copy=True)
    if np.isinf(raw_matrix).any():
        raise ValueError("Infinite PhageScout features are invalid. Recheck the raw landscape before imputation.")
    nan_mask = np.isnan(raw_matrix)
    has_missing = bool(np.any(nan_mask))

    if imputation_medians is not None:
        if not isinstance(imputation_medians, PhageScoutImputationMedians):
            raise TypeError("imputation_medians must be a PhageScoutImputationMedians")
        if imputation_medians.enzyme != enzyme or imputation_medians.balanced != balanced:
            raise ValueError(
                "Imputation medians (%s) do not match requested booster (%s); "
                "balanced/unbalanced and ELANE/CTSG medians cannot be interchanged"
                % (imputation_medians.booster_identity, booster_id)
            )
        imputed_counts = {}
        for col_idx, name in enumerate(PHAGESCOUT_CLASSIFIER_FEATURES):
            col_missing = nan_mask[:, col_idx]
            count = int(np.sum(col_missing))
            if count:
                raw_matrix[col_missing, col_idx] = imputation_medians.medians[name]
            imputed_counts[name] = count
        return {
            "booster_identity": booster_id,
            "feature_names": PHAGESCOUT_CLASSIFIER_FEATURES,
            "matrix": raw_matrix,
            "row_indices": list(range(len(landscape))),
            "unassessed_row_indices": [],
            "imputed_counts": imputed_counts,
            "imputation_provenance": {
                "source_url": imputation_medians.source_url,
                "source_sha256": imputation_medians.source_sha256,
                "model_version": imputation_medians.model_version,
            },
            "scope_note": (
                "Phage-only classifier feature matrix; booster scores are model "
                "outputs, not calibrated serum-loss probabilities. Structural "
                "classifiers require separate structure-derived features."
            ),
        }

    if has_missing and not allow_complete_rows_only:
        missing_rows = int(np.sum(np.any(nan_mask, axis=1)))
        raise ValueError(
            "%d of %d rows have missing sparse PhageScout features and no "
            "verified train_medians vector was supplied for %s. The released "
            "Zenodo 21387981 RDS boosters omit train_medians; refusing to "
            "substitute zeros, current-protein medians, or XGBoost native "
            "missing-value routing. Supply verified PhageScoutImputationMedians "
            "or pass allow_complete_rows_only=True to score complete rows only."
            % (missing_rows, len(landscape), booster_id)
        )

    complete_mask = ~np.any(nan_mask, axis=1)
    kept = [int(i) for i in np.flatnonzero(complete_mask)]
    dropped = [int(i) for i in np.flatnonzero(~complete_mask)]
    return {
        "booster_identity": booster_id,
        "feature_names": PHAGESCOUT_CLASSIFIER_FEATURES,
        "matrix": raw_matrix[complete_mask],
        "row_indices": kept,
        "unassessed_row_indices": dropped,
        "imputed_counts": dict.fromkeys(PHAGESCOUT_CLASSIFIER_FEATURES, 0),
        "imputation_provenance": None,
        "scope_note": (
            "Complete-row phage-only feature matrix requiring no imputation. "
            "Sparse rows with missing profile matches remain unassessed until "
            "verified upstream train_medians are published."
        ),
    }
