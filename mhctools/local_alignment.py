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

"""Pure-Python/NumPy BLOSUM62 Smith-Waterman alignment and Boltzmann scoring.

Shared alignment engine powering Łuksza et al. 2017 IEDB pathogen-homology
foreignness ``R(s)`` and Richman et al. 2019 (Antigen.Garnish) self-proteome
alignment dissimilarity without requiring an external ``blastp`` binary.
"""

from __future__ import annotations

from collections import defaultdict
import gzip
import hashlib
import math
from pathlib import Path
from typing import Iterable, Sequence

from datacache import fetch_file
import numpy as np

from ._fasta import read_fasta_records

BLOSUM62_AMINO_ACIDS = "ACDEFGHIKLMNPQRSTVWY"
_AA_TO_INDEX = {aa: idx for idx, aa in enumerate(BLOSUM62_AMINO_ACIDS)}
_PAD_INDEX = len(BLOSUM62_AMINO_ACIDS)
_NEG_INF = -100_000

# Standard NCBI BLOSUM62 substitution matrix on the 20 canonical amino acids
# (ordered as BLOSUM62_AMINO_ACIDS).
_RAW_BLOSUM62 = (
    (4, 0, -2, -1, -2, 0, -2, -1, -1, -1, -1, -2, -1, -1, -1, 1, 0, 0, -3, -2),
    (0, 9, -3, -4, -2, -3, -3, -1, -3, -1, -1, -3, -3, -3, -3, -1, -1, -1, -2, -2),
    (-2, -3, 6, 2, -3, -1, -1, -3, -1, -4, -3, 1, -1, 0, -2, 0, -1, -3, -4, -3),
    (-1, -4, 2, 5, -3, -2, 0, -3, 1, -3, -2, 0, -1, 2, 0, 0, -1, -2, -3, -2),
    (-2, -2, -3, -3, 6, -3, -1, 0, -3, 0, 0, -3, -4, -3, -3, -2, -2, -1, 1, 3),
    (0, -3, -1, -2, -3, 6, -2, -4, -2, -4, -3, 0, -2, -2, -2, 0, -2, -3, -2, -3),
    (-2, -3, -1, 0, -1, -2, 8, -3, -1, -3, -2, 1, -2, 0, 0, -1, -2, -3, -2, 2),
    (-1, -1, -3, -3, 0, -4, -3, 4, -3, 2, 1, -3, -3, -3, -3, -2, -1, 3, -3, -1),
    (-1, -3, -1, 1, -3, -2, -1, -3, 5, -2, -1, 0, -1, 1, 2, 0, -1, -2, -3, -2),
    (-1, -1, -4, -3, 0, -4, -3, 2, -2, 4, 2, -3, -3, -2, -2, -2, -1, 1, -2, -1),
    (-1, -1, -3, -2, 0, -3, -2, 1, -1, 2, 5, -2, -2, 0, -1, -1, -1, 1, -1, -1),
    (-2, -3, 1, 0, -3, 0, 1, -3, 0, -3, -2, 6, -2, 0, 0, 1, 0, -3, -4, -2),
    (-1, -3, -1, -1, -4, -2, -2, -3, -1, -3, -2, -2, 7, -1, -2, -1, -1, -2, -4, -3),
    (-1, -3, 0, 2, -3, -2, 0, -3, 1, -2, 0, 0, -1, 5, 1, 0, -1, -2, -2, -1),
    (-1, -3, -2, 0, -3, -2, 0, -3, 2, -2, -1, 0, -2, 1, 5, -1, -1, -3, -3, -2),
    (1, -1, 0, 0, -2, 0, -1, -2, 0, -2, -1, 1, -1, 0, -1, 4, 1, -2, -3, -2),
    (0, -1, -1, -1, -2, -2, -2, -1, -1, -1, -1, 0, -1, -1, -1, 1, 5, 0, -2, -2),
    (0, -1, -3, -2, -1, -3, -3, 3, -2, 1, 1, -3, -2, -2, -3, -2, 0, 4, -3, -1),
    (-3, -2, -4, -3, 1, -2, -2, -3, -3, -2, -1, -4, -4, -2, -3, -3, -2, -3, 11, 2),
    (-2, -2, -3, -2, 3, -3, 2, -1, -2, -1, -1, -2, -3, -1, -2, -2, -2, -1, 2, 7),
)

BLOSUM62_MATRIX = np.asarray(_RAW_BLOSUM62, dtype=np.int32)
BLOSUM62_MATRIX.setflags(write=False)

# Padded 21x21 lookup table where index 20 represents padding/unknown residues
# with a large negative penalty so padded positions never extend an alignment.
_PADDED_BLOSUM62 = np.full((21, 21), -1000, dtype=np.int32)
_PADDED_BLOSUM62[:20, :20] = BLOSUM62_MATRIX
_PADDED_BLOSUM62.setflags(write=False)

GAP_CONVENTIONS = frozenset(("pairwise2", "biostrings"))


def _effective_gap_open(gap_open, gap_extend, gap_convention):
    if gap_convention not in GAP_CONVENTIONS:
        raise ValueError(
            f"gap_convention must be one of {sorted(GAP_CONVENTIONS)}, "
            f"got {gap_convention!r}")
    if isinstance(gap_open, bool) or not isinstance(gap_open, (int, np.integer)):
        raise ValueError(f"gap_open must be a non-positive integer, got {gap_open!r}")
    if isinstance(gap_extend, bool) or not isinstance(gap_extend, (int, np.integer)):
        raise ValueError(f"gap_extend must be a non-positive integer, got {gap_extend!r}")
    # Both gap_open and gap_extend are stored as non-positive penalties.
    # - pairwise2 (Bio.pairwise2.align.localds): length-L gap costs
    #   gap_open + (L - 1) * gap_extend (first gap = gap_open).
    # - biostrings (Biostrings::pairwiseAlignment / BLASTP): length-L gap costs
    #   gap_open + L * gap_extend (first gap = gap_open + gap_extend).
    gap_open_int = int(gap_open)
    gap_extend_int = int(gap_extend)
    if gap_open_int > 0:
        raise ValueError(
            f"gap_open must be <= 0 (penalty, e.g. -11), got {gap_open_int}")
    if gap_extend_int > 0:
        raise ValueError(
            f"gap_extend must be <= 0 (penalty, e.g. -1), got {gap_extend_int}")
    first_gap = (
        gap_open_int
        if gap_convention == "pairwise2"
        else gap_open_int + gap_extend_int
    )
    return first_gap, gap_extend_int


def encode_sequence(sequence):
    """Encode an amino-acid string to BLOSUM62 integer indices (20 = unknown)."""
    upper = sequence.strip().upper()
    return np.fromiter(
        (_AA_TO_INDEX.get(ch, _PAD_INDEX) for ch in upper),
        dtype=np.int32,
        count=len(upper),
    )


def _sw_matrix_batch(query_indices, ref_matrix, first_gap, gap_extend):
    """Vectorized affine-gap Smith-Waterman against a packed ``(N, M)`` matrix."""
    n_refs, max_len = ref_matrix.shape
    if n_refs == 0 or max_len == 0 or len(query_indices) == 0:
        return np.zeros(n_refs, dtype=np.int32)

    h_mat = np.zeros((n_refs, max_len + 1), dtype=np.int32)
    e_mat = np.full((n_refs, max_len + 1), _NEG_INF, dtype=np.int32)
    best = np.zeros(n_refs, dtype=np.int32)

    for qi in query_indices:
        sub = _PADDED_BLOSUM62[qi, ref_matrix]
        prev_h = h_mat
        new_h = np.zeros((n_refs, max_len + 1), dtype=np.int32)
        e_mat = np.maximum(e_mat + gap_extend, prev_h + first_gap)
        diag = prev_h[:, :-1] + sub
        cell = np.maximum(0, np.maximum(diag, e_mat[:, 1:]))

        f_vec = np.full(n_refs, _NEG_INF, dtype=np.int32)
        for j in range(max_len):
            col = np.maximum(cell[:, j], f_vec)
            new_h[:, j + 1] = col
            f_vec = np.maximum(f_vec + gap_extend, col + first_gap)

        h_mat = new_h
        np.maximum(best, h_mat.max(axis=1), out=best)
    return best


def smith_waterman_score(
        seq1,
        seq2,
        gap_open=-11,
        gap_extend=-1,
        gap_convention="pairwise2"):
    """Compute the exact BLOSUM62 Smith-Waterman local alignment score.

    Parameters
    ----------
    seq1, seq2 : str
        Amino-acid sequences to align locally.
    gap_open : int
        Gap-opening penalty (negative, default ``-11``).
    gap_extend : int
        Gap-extension penalty (negative, default ``-1``).
    gap_convention : {'pairwise2', 'biostrings'}
        ``'pairwise2'`` matches ``Bio.pairwise2.align.localds`` / Łuksza et al.
        2017 (length-L gap costs ``gap_open + (L - 1) * gap_extend``).
        ``'biostrings'`` matches ``Biostrings::pairwiseAlignment`` /
        Antigen.Garnish (length-L gap costs ``gap_open + L * gap_extend``).

    Returns
    -------
    int
        Optimal local alignment score (``>= 0``).
    """
    first_gap, ext = _effective_gap_open(gap_open, gap_extend, gap_convention)
    q_idx = encode_sequence(seq1)
    r_idx = encode_sequence(seq2)
    if len(q_idx) == 0 or len(r_idx) == 0:
        return 0
    return int(_sw_matrix_batch(q_idx, r_idx.reshape(1, -1), first_gap, ext)[0])


class ReferenceAlignmentIndex:
    """Length-bucketed packed reference index for fast vectorized Smith-Waterman."""

    def __init__(self, sequences, bucket_edges=(12, 18, 30, 60)):
        self.sequences = tuple(s.strip().upper() for s in sequences if s.strip())
        self.n_sequences = len(self.sequences)
        self.total_residues = sum(len(s) for s in self.sequences)
        self._buckets: list[tuple[np.ndarray, np.ndarray]] = []

        if not self.sequences:
            return

        grouped: dict[int, list[tuple[int, str]]] = defaultdict(list)
        for idx, seq in enumerate(self.sequences):
            length = len(seq)
            bucket_id = len(bucket_edges)
            for b_idx, edge in enumerate(bucket_edges):
                if length <= edge:
                    bucket_id = b_idx
                    break
            grouped[bucket_id].append((idx, seq))

        for bucket_id in sorted(grouped):
            entries = grouped[bucket_id]
            max_len = max(len(seq) for _, seq in entries)
            indices = np.fromiter(
                (idx for idx, _ in entries), dtype=np.int64, count=len(entries))
            matrix = np.full((len(entries), max_len), _PAD_INDEX, dtype=np.int32)
            for row_i, (_, seq) in enumerate(entries):
                encoded = encode_sequence(seq)
                matrix[row_i, : len(encoded)] = encoded
            self._buckets.append((indices, matrix))

    def score_query(
            self,
            query,
            gap_open=-11,
            gap_extend=-1,
            gap_convention="pairwise2"):
        """Return exact Smith-Waterman scores against every indexed sequence."""
        first_gap, ext = _effective_gap_open(gap_open, gap_extend, gap_convention)
        scores = np.zeros(self.n_sequences, dtype=np.int32)
        if self.n_sequences == 0:
            return scores
        q_idx = encode_sequence(query)
        if len(q_idx) == 0:
            return scores
        for indices, matrix in self._buckets:
            scores[indices] = _sw_matrix_batch(q_idx, matrix, first_gap, ext)
        return scores


def smith_waterman_scores(
        query,
        references,
        gap_open=-11,
        gap_extend=-1,
        gap_convention="pairwise2"):
    """Compute exact BLOSUM62 Smith-Waterman scores for one query vs references.

    Parameters
    ----------
    query : str
        Query peptide sequence.
    references : iterable of str
        Reference peptide or protein sequences.
    gap_open : int
        Gap-opening penalty (negative, default ``-11``).
    gap_extend : int
        Gap-extension penalty (negative, default ``-1``).
    gap_convention : {'pairwise2', 'biostrings'}
        Affine gap penalty convention.

    Returns
    -------
    numpy.ndarray
        Int32 array of local alignment scores in reference order.
    """
    index = ReferenceAlignmentIndex(list(references))
    return index.score_query(
        query,
        gap_open=gap_open,
        gap_extend=gap_extend,
        gap_convention=gap_convention,
    )


def _log_partition_sum(alignment_scores, k, a):
    if isinstance(k, bool) or not isinstance(k, (int, float, np.number)):
        raise ValueError(f"k must be a positive finite number, got {k!r}")
    k_val = float(k)
    if not math.isfinite(k_val) or k_val <= 0.0:
        raise ValueError(f"k must be a positive finite number, got {k!r}")
    if isinstance(a, bool) or not isinstance(a, (int, float, np.number)):
        raise ValueError(f"a must be a finite number, got {a!r}")
    a_val = float(a)
    if not math.isfinite(a_val):
        raise ValueError(f"a must be a finite number, got {a!r}")

    scores = np.asarray(alignment_scores, dtype=np.float64)
    if scores.size == 0:
        return float("-inf")
    if not np.all(np.isfinite(scores)):
        raise ValueError("alignment_scores must contain only finite numbers")
    exponents = -k_val * (a_val - scores)
    max_exp = float(np.max(exponents))
    if not math.isfinite(max_exp):
        return max_exp
    return max_exp + math.log(float(np.sum(np.exp(exponents - max_exp))))


def boltzmann_recognition_potential(alignment_scores, k=4.86936, a=26.0):
    """Łuksza et al. 2017 thermodynamic recognition potential ``R(s)``.

    Computes::

        R(s) = S / (1 + S),   S = sum_e exp(-k * (a - |s, e|))

    in log-space so large alignment scores never overflow float64.

    Parameters
    ----------
    alignment_scores : array-like of float
        Local alignment scores against reference epitopes.
    k : float
        Inverse temperature / steepness (default ``4.86936``).
    a : float
        Alignment-score midpoint (default ``26.0``).

    Returns
    -------
    float
        Recognition potential in ``[0.0, 1.0]``.
    """
    log_s = _log_partition_sum(alignment_scores, k=k, a=a)
    if log_s == float("-inf"):
        return 0.0
    if log_s >= 0.0:
        return float(1.0 / (1.0 + math.exp(-log_s)))
    exp_s = math.exp(log_s)
    return float(exp_s / (1.0 + exp_s))


def boltzmann_dissimilarity(alignment_scores, k=4.86936, a=32.0):
    """Richman et al. 2019 (Antigen.Garnish) self-proteome dissimilarity ``1 - R(s)``.

    Evaluates ``1 / (1 + S)`` directly in log-space so very small dissimilarity
    values (e.g. ``1e-13``) preserve full float64 precision instead of suffering
    catastrophic cancellation from ``1.0 - R``.

    Parameters
    ----------
    alignment_scores : array-like of float
        Local alignment scores against self-proteome hits.
    k : float
        Steepness parameter (default ``4.86936``).
    a : float
        Alignment-score midpoint (default ``32.0``).

    Returns
    -------
    float
        Self-dissimilarity in ``[0.0, 1.0]`` (higher = more dissimilar to self).
    """
    log_s = _log_partition_sum(alignment_scores, k=k, a=a)
    if log_s == float("-inf"):
        return 1.0
    if log_s <= 0.0:
        return float(1.0 / (1.0 + math.exp(log_s)))
    exp_neg = math.exp(-log_s)
    return float(exp_neg / (1.0 + exp_neg))


def _neighborhood_3mers(kmer, threshold):
    """Return all canonical 3-mers with ungapped BLOSUM62 score >= threshold."""
    i0 = _AA_TO_INDEX.get(kmer[0])
    i1 = _AA_TO_INDEX.get(kmer[1])
    i2 = _AA_TO_INDEX.get(kmer[2])
    if i0 is None or i1 is None or i2 is None:
        return []
    row0 = BLOSUM62_MATRIX[i0]
    row1 = BLOSUM62_MATRIX[i1]
    row2 = BLOSUM62_MATRIX[i2]
    max12 = int(row1.max()) + int(row2.max())
    max2 = int(row2.max())
    hits = []
    for a0 in range(20):
        s0 = int(row0[a0])
        if s0 + max12 < threshold:
            continue
        rem1 = threshold - s0
        c0 = BLOSUM62_AMINO_ACIDS[a0]
        for a1 in range(20):
            s1 = int(row1[a1])
            if s1 + max2 < rem1:
                continue
            rem2 = rem1 - s1
            c01 = c0 + BLOSUM62_AMINO_ACIDS[a1]
            for a2 in np.flatnonzero(row2 >= rem2):
                hits.append(c01 + BLOSUM62_AMINO_ACIDS[int(a2)])
    return hits


class ProteomeSeedIndex:
    """BLOSUM62 3-mer neighborhood seed index with exact Smith-Waterman scoring.

    For small reference sets (``total_residues <= exact_residue_cutoff``),
    scores every reference directly with :class:`ReferenceAlignmentIndex`.
    For full proteomes, indexes all 3-mers in the reference proteins and
    extracts deduplicated local windows around BLOSUM62 neighborhood seed hits
    (score ``>= seed_threshold``, matching BLASTP's ``T=11`` word seeding),
    scoring every candidate window with exact vectorized Smith-Waterman.
    """

    def __init__(
            self,
            sequences: Sequence[str],
            seed_threshold: int = 11,
            window_pad: int = 4,
            exact_residue_cutoff: int = 200_000):
        self.sequences = tuple(s.strip().upper() for s in sequences if s.strip())
        self.seed_threshold = int(seed_threshold)
        self.window_pad = int(window_pad)
        self.total_residues = sum(len(s) for s in self.sequences)
        self._exact_index: ReferenceAlignmentIndex | None = None
        self._kmer_postings: dict[str, list[tuple[int, int]]] = {}

        if self.total_residues <= exact_residue_cutoff:
            self._exact_index = ReferenceAlignmentIndex(self.sequences)
        else:
            postings: dict[str, list[tuple[int, int]]] = defaultdict(list)
            for seq_idx, seq in enumerate(self.sequences):
                limit = len(seq) - 2
                for pos in range(limit):
                    kmer = seq[pos : pos + 3]
                    if all(ch in _AA_TO_INDEX for ch in kmer):
                        postings[kmer].append((seq_idx, pos))
            self._kmer_postings = dict(postings)

    def score_query(
            self,
            query: str,
            gap_open: int = -11,
            gap_extend: int = -1,
            gap_convention: str = "biostrings") -> np.ndarray:
        """Return local alignment scores for candidate hits of ``query``."""
        if not self.sequences:
            return np.empty(0, dtype=np.int32)
        if self._exact_index is not None:
            return self._exact_index.score_query(
                query,
                gap_open=gap_open,
                gap_extend=gap_extend,
                gap_convention=gap_convention,
            )

        q = query.strip().upper()
        q_len = len(q)
        if q_len < 3:
            return np.empty(0, dtype=np.int32)

        # Map each protein index to merged candidate windows around seed hits.
        # Cache neighborhood expansion by 3-mer, but evaluate every q_pos so
        # repeated 3-mers in the query still generate windows at every offset.
        raw_windows: dict[int, list[tuple[int, int]]] = defaultdict(list)
        neighborhood_cache: dict[str, list[str]] = {}
        for q_pos in range(q_len - 2):
            seed_kmer = q[q_pos : q_pos + 3]
            neighbors = neighborhood_cache.get(seed_kmer)
            if neighbors is None:
                neighbors = _neighborhood_3mers(seed_kmer, self.seed_threshold)
                neighborhood_cache[seed_kmer] = neighbors
            for neighbor in neighbors:
                hits = self._kmer_postings.get(neighbor)
                if not hits:
                    continue
                for seq_idx, ref_pos in hits:
                    seq_len = len(self.sequences[seq_idx])
                    start = max(0, ref_pos - q_pos - self.window_pad)
                    end = min(seq_len, ref_pos + (q_len - q_pos) + self.window_pad)
                    raw_windows[seq_idx].append((start, end))

        if not raw_windows:
            return np.empty(0, dtype=np.int32)

        windows: list[str] = []
        for seq_idx, spans in raw_windows.items():
            spans.sort()
            seq = self.sequences[seq_idx]
            cur_start, cur_end = spans[0]
            for start, end in spans[1:]:
                if start <= cur_end:
                    if end > cur_end:
                        cur_end = end
                else:
                    windows.append(seq[cur_start:cur_end])
                    cur_start, cur_end = start, end
            windows.append(seq[cur_start:cur_end])

        return ReferenceAlignmentIndex(windows).score_query(
            q,
            gap_open=gap_open,
            gap_extend=gap_extend,
            gap_convention=gap_convention,
        )


def sequences_sha256(sequences: Sequence[str]) -> str:
    """Compute a deterministic SHA256 digest over canonicalized sequences."""
    hasher = hashlib.sha256()
    for seq in sequences:
        hasher.update(seq.encode("utf-8"))
        hasher.update(b"\n")
    return hasher.hexdigest()


def _read_text_or_gzip(path: Path) -> str:
    if path.suffix == ".gz":
        with gzip.open(path, "rt", encoding="utf-8") as handle:
            return handle.read()
    return path.read_text(encoding="utf-8")


def load_reference_sequences(
        source: str | Path | Iterable[str],
        *,
        expected_sha256: str | None = None,
        subdir: str = "mhctools") -> tuple[tuple[str, ...], str]:
    """Load reference sequences from an iterable, local FASTA/text file, or URL.

    URLs are downloaded and cached through :func:`datacache.fetch_file`.

    Parameters
    ----------
    source : path-like, URL str, or iterable of str
        FASTA file (plain or ``.gz``), one-sequence-per-line text file,
        HTTP(S) URL, or in-memory iterable of amino-acid sequences.
    expected_sha256 : str, optional
        Expected SHA256 hex digest of the loaded sequence corpus.
    subdir : str
        ``datacache`` subdirectory when ``source`` is a URL.

    Returns
    -------
    tuple of (tuple of str, str)
        ``(sequences, sha256_hex)`` with uppercase non-empty sequences.
    """
    if isinstance(source, (str, Path)):
        text_source = str(source)
        if text_source.startswith(("http://", "https://")):
            local_path = Path(fetch_file(download_url=text_source, subdir=subdir))
        else:
            local_path = Path(text_source).expanduser()
            if not local_path.is_file():
                raise FileNotFoundError(
                    f"Reference sequence file not found: {local_path}")
        content = _read_text_or_gzip(local_path)
        stripped_lines = [line.strip() for line in content.splitlines() if line.strip()]
        if not stripped_lines:
            raise ValueError(f"Reference sequence file is empty: {local_path}")
        if stripped_lines[0].startswith(">"):
            if local_path.suffix == ".gz":
                sequences = []
                current: list[str] = []
                for line in stripped_lines:
                    if line.startswith(">"):
                        if current:
                            sequences.append("".join(current).upper())
                            current = []
                    else:
                        current.append(line)
                if current:
                    sequences.append("".join(current).upper())
                seq_tuple = tuple(s for s in sequences if s)
            else:
                records = read_fasta_records(local_path, reject_pre_header=True)
                seq_tuple = tuple(seq.strip().upper() for _, seq in records if seq.strip())
        else:
            seq_tuple = tuple(line.upper() for line in stripped_lines)
    else:
        seq_tuple = tuple(
            str(seq).strip().upper() for seq in source if str(seq).strip())

    if not seq_tuple:
        raise ValueError("Reference sequence set must contain at least one sequence")

    digest = sequences_sha256(seq_tuple)
    if expected_sha256 is not None and digest != expected_sha256.lower():
        raise ValueError(
            f"Reference sequence SHA256 mismatch: expected {expected_sha256}, "
            f"got {digest}")
    return seq_tuple, digest
