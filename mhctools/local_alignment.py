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

from collections import OrderedDict, defaultdict
import gzip
import hashlib
from itertools import chain
import math
from pathlib import Path
import threading
from typing import Iterable, Sequence

from datacache import fetch_file
import numpy as np

from ._fasta import read_fasta_records

BLOSUM62_AMINO_ACIDS = "ACDEFGHIKLMNPQRSTVWY"
_AA_TO_INDEX = {aa: idx for idx, aa in enumerate(BLOSUM62_AMINO_ACIDS)}
_EXTENDED_AMINO_ACIDS = BLOSUM62_AMINO_ACIDS + "BZX*"
_EXTENDED_AA_TO_INDEX = {aa: idx for idx, aa in enumerate(_EXTENDED_AMINO_ACIDS)}
_X_INDEX = _EXTENDED_AA_TO_INDEX["X"]
_PAD_INDEX = len(_EXTENDED_AMINO_ACIDS)
_NEG_INF = -100_000

_ASCII_TO_INDEX = np.full(128, _X_INDEX, dtype=np.uint8)
for _ch, _idx in _EXTENDED_AA_TO_INDEX.items():
    _ASCII_TO_INDEX[ord(_ch)] = _idx
    _ASCII_TO_INDEX[ord(_ch.lower())] = _idx
_ASCII_TO_INDEX.setflags(write=False)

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

# Exact NCBI BLOSUM62 ambiguity/stop rows for B, Z, X, * ordered against
# _EXTENDED_AMINO_ACIDS = ACDEFGHIKLMNPQRSTVWYBZX*.
_RAW_BLOSUM62_AMBIGUITY = (
    # B (Asx: D or N)
    (-2, -3, 4, 1, -3, -1, 0, -3, 0, -4, -3, 3, -2, 0, -1, 0, -1, -3, -4, -3, 4, 1, -1, -4),
    # Z (Glx: E or Q)
    (-1, -3, 1, 4, -3, -2, 0, -3, 1, -3, -1, 0, -1, 3, 0, 0, -1, -2, -3, -2, 1, 4, -1, -4),
    # X (any / unknown; U, O, J also map here)
    (0, -2, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -2, -1, -1, 0, 0, -1, -2, -1, -1, -1, -1, -4),
    # * (stop marker)
    (-4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, 1),
)

BLOSUM62_MATRIX = np.asarray(_RAW_BLOSUM62, dtype=np.int32)
BLOSUM62_MATRIX.setflags(write=False)

# Padded 25x25 lookup table: indices 0..19 are canonical AAs, 20..23 are NCBI
# BLOSUM62 ambiguity/stop symbols (B, Z, X, *), and index 24 is true matrix
# padding with a large negative penalty so padded positions never extend an
# alignment.
_PADDED_BLOSUM62 = np.full((_PAD_INDEX + 1, _PAD_INDEX + 1), -1000, dtype=np.int32)
_PADDED_BLOSUM62[:20, :20] = BLOSUM62_MATRIX
for _offset, _amb_row in enumerate(_RAW_BLOSUM62_AMBIGUITY):
    _idx = 20 + _offset
    _row_arr = np.asarray(_amb_row, dtype=np.int32)
    _PADDED_BLOSUM62[_idx, :24] = _row_arr
    _PADDED_BLOSUM62[:24, _idx] = _row_arr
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
    """Encode an amino-acid string to extended BLOSUM62 integer indices.

    Indices ``0..19`` map canonical amino acids; ``20..23`` map NCBI BLOSUM62
    ambiguity/stop symbols (``B``, ``Z``, ``X``, ``*``); other non-canonical
    residues (e.g. ``U``, ``O``, ``J``) map to ``X`` (index ``22``).
    """
    upper = sequence.strip().upper()
    if not upper:
        return np.empty(0, dtype=np.int32)
    if upper.isascii():
        raw = np.frombuffer(upper.encode("ascii"), dtype=np.uint8)
        return _ASCII_TO_INDEX[raw].astype(np.int32, copy=False)
    return np.fromiter(
        (_EXTENDED_AA_TO_INDEX.get(ch, _X_INDEX) for ch in upper),
        dtype=np.int32,
        count=len(upper),
    )


def _encode_sequence_u8(sequence: str) -> np.ndarray:
    if not sequence:
        return np.empty(0, dtype=np.uint8)
    if sequence.isascii():
        raw = np.frombuffer(sequence.encode("ascii"), dtype=np.uint8)
        return _ASCII_TO_INDEX[raw].copy()
    return np.fromiter(
        (_EXTENDED_AA_TO_INDEX.get(ch, _X_INDEX) for ch in sequence),
        dtype=np.uint8,
        count=len(sequence),
    )


def _sw_matrix_batch(query_indices, ref_matrix_t, first_gap, gap_extend):
    """Vectorized affine-gap Smith-Waterman against a packed ``(M, N)`` matrix."""
    max_len, n_refs = ref_matrix_t.shape
    if n_refs == 0 or max_len == 0 or len(query_indices) == 0:
        return np.zeros(n_refs, dtype=np.int32)

    h_mat = np.zeros((max_len + 1, n_refs), dtype=np.int32)
    new_h = np.zeros((max_len + 1, n_refs), dtype=np.int32)
    e_mat = np.full((max_len, n_refs), _NEG_INF, dtype=np.int32)
    tmp_e = np.empty((max_len, n_refs), dtype=np.int32)
    cell = np.empty((max_len, n_refs), dtype=np.int32)
    f_vec = np.empty(n_refs, dtype=np.int32)
    tmp_f = np.empty(n_refs, dtype=np.int32)
    best = np.zeros(n_refs, dtype=np.int32)

    for qi in query_indices:
        np.take(_PADDED_BLOSUM62[int(qi)], ref_matrix_t, out=cell)
        e_mat += gap_extend
        np.add(h_mat[1:], first_gap, out=tmp_e)
        np.maximum(e_mat, tmp_e, out=e_mat)

        cell += h_mat[:-1]
        np.maximum(cell, e_mat, out=cell)
        np.maximum(cell, 0, out=cell)

        f_vec.fill(_NEG_INF)
        for j in range(max_len):
            col = new_h[j + 1]
            np.maximum(cell[j], f_vec, out=col)
            f_vec += gap_extend
            np.add(col, first_gap, out=tmp_f)
            np.maximum(f_vec, tmp_f, out=f_vec)

        h_mat, new_h = new_h, h_mat
        h_mat.max(axis=0, out=tmp_f)
        np.maximum(best, tmp_f, out=best)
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
    return int(_sw_matrix_batch(q_idx, r_idx.reshape(-1, 1), first_gap, ext)[0])


_DEFAULT_BUCKET_EDGES = (12, 18, 30, 60, 120, 250, 500, 1000, 2000)


def _length_bucket_id(length: int, bucket_edges: Sequence[int]) -> int:
    for b_idx, edge in enumerate(bucket_edges):
        if length <= edge:
            return b_idx
    return len(bucket_edges) + int(length - 1).bit_length()


class ReferenceAlignmentIndex:
    """Length-bucketed packed reference index for fast vectorized Smith-Waterman."""

    def __init__(self, sequences, bucket_edges=_DEFAULT_BUCKET_EDGES):
        self.sequences = tuple(s.strip().upper() for s in sequences)
        self.n_sequences = len(self.sequences)
        self.total_residues = sum(len(s) for s in self.sequences)
        self._buckets: list[tuple[np.ndarray, np.ndarray]] = []

        if not self.sequences:
            return

        grouped: dict[int, list[tuple[int, str]]] = defaultdict(list)
        for idx, seq in enumerate(self.sequences):
            if not seq:
                continue
            bucket_id = _length_bucket_id(len(seq), bucket_edges)
            grouped[bucket_id].append((idx, seq))

        for bucket_id in sorted(grouped):
            entries = grouped[bucket_id]
            max_len = max(len(seq) for _, seq in entries)
            indices = np.fromiter(
                (idx for idx, _ in entries), dtype=np.int64, count=len(entries))
            matrix_t = np.full((max_len, len(entries)), _PAD_INDEX, dtype=np.int32)
            for col_i, (_, seq) in enumerate(entries):
                encoded = encode_sequence(seq)
                matrix_t[: len(encoded), col_i] = encoded
            self._buckets.append((indices, matrix_t))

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
        for indices, matrix_t in self._buckets:
            scores[indices] = _sw_matrix_batch(q_idx, matrix_t, first_gap, ext)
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


def _neighborhood_3mer_ids(i0: int, i1: int, i2: int, threshold: int) -> list[int]:
    """Return integer IDs (0..7999) of canonical 3-mers scoring >= threshold."""
    if i0 >= 20 or i1 >= 20 or i2 >= 20:
        return []
    row0 = BLOSUM62_MATRIX[i0]
    row1 = BLOSUM62_MATRIX[i1]
    row2 = BLOSUM62_MATRIX[i2]
    max12 = max(row1.tolist()) + max(row2.tolist())
    max2 = max(row2.tolist())
    hits: list[int] = []
    for a0 in range(20):
        s0 = int(row0[a0])
        if s0 + max12 < threshold:
            continue
        rem1 = threshold - s0
        base0 = a0 * 400
        for a1 in range(20):
            s1 = int(row1[a1])
            if s1 + max2 < rem1:
                continue
            rem2 = rem1 - s1
            base01 = base0 + a1 * 20
            for a2 in np.flatnonzero(row2 >= rem2):
                hits.append(base01 + int(a2))
    return hits


def _neighborhood_3mers(kmer, threshold):
    """Return all canonical 3-mers with ungapped BLOSUM62 score >= threshold."""
    i0 = _AA_TO_INDEX.get(kmer[0])
    i1 = _AA_TO_INDEX.get(kmer[1])
    i2 = _AA_TO_INDEX.get(kmer[2])
    if i0 is None or i1 is None or i2 is None:
        return []
    return [
        BLOSUM62_AMINO_ACIDS[kid // 400]
        + BLOSUM62_AMINO_ACIDS[(kid // 20) % 20]
        + BLOSUM62_AMINO_ACIDS[kid % 20]
        for kid in _neighborhood_3mer_ids(i0, i1, i2, threshold)
    ]


class ProteomeSeedIndex:
    """BLOSUM62 3-mer neighborhood seed index with exact Smith-Waterman scoring.

    For small reference sets (``total_residues <= exact_residue_cutoff``),
    scores every reference directly with :class:`ReferenceAlignmentIndex`.
    For full proteomes, indexes all 3-mers in compact CSR NumPy arrays,
    extracts merged local windows around BLOSUM62 neighborhood seed hits
    (score ``>= seed_threshold``, matching BLASTP's ``T=11`` word seeding),
    scores candidate windows directly with vectorized Smith-Waterman, and
    aggregates the maximum score per hit protein (matching exact mode even on
    repeat-containing proteins).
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
        self._encoded_buf: np.ndarray = np.empty(0, dtype=np.uint8)
        self._seq_offsets: np.ndarray = np.empty(0, dtype=np.int64)
        self._seq_lengths: np.ndarray = np.empty(0, dtype=np.int32)
        self._kmer_offsets: np.ndarray = np.zeros(8001, dtype=np.int64)
        self._posting_seq_ids: np.ndarray = np.empty(0, dtype=np.int32)
        self._posting_positions: np.ndarray = np.empty(0, dtype=np.int32)

        if self.total_residues <= exact_residue_cutoff:
            self._exact_index = ReferenceAlignmentIndex(self.sequences)
        elif self.sequences:
            n_seqs = len(self.sequences)
            lengths = np.fromiter(
                (len(s) for s in self.sequences), dtype=np.int32, count=n_seqs)
            # Separate proteins by one sentinel byte (_PAD_INDEX) so cross-
            # protein 3-mers are excluded automatically.
            buf = np.full(
                self.total_residues + n_seqs, _PAD_INDEX, dtype=np.uint8)
            offsets = np.empty(n_seqs, dtype=np.int64)
            cursor = 0
            for idx, seq in enumerate(self.sequences):
                offsets[idx] = cursor
                seq_len = int(lengths[idx])
                buf[cursor : cursor + seq_len] = _encode_sequence_u8(seq)
                cursor += seq_len + 1

            self._encoded_buf = buf
            self._seq_offsets = offsets
            self._seq_lengths = lengths

            if len(buf) >= 3:
                b0 = buf[:-2]
                b1 = buf[1:-1]
                b2 = buf[2:]
                valid_mask = (b0 < 20) & (b1 < 20) & (b2 < 20)
                valid_pos = np.flatnonzero(valid_mask)
                if valid_pos.size > 0:
                    kmer_ids = (
                        buf[valid_pos].astype(np.int32) * 400
                        + buf[valid_pos + 1].astype(np.int32) * 20
                        + buf[valid_pos + 2].astype(np.int32)
                    )
                    seq_ids = (
                        np.searchsorted(offsets, valid_pos, side="right") - 1
                    ).astype(np.int32)
                    local_pos = (valid_pos - offsets[seq_ids]).astype(np.int32)

                    counts = np.bincount(kmer_ids, minlength=8000)
                    kmer_offsets = np.zeros(8001, dtype=np.int64)
                    np.cumsum(counts, out=kmer_offsets[1:])
                    order = np.argsort(kmer_ids, kind="stable")
                    self._kmer_offsets = kmer_offsets
                    self._posting_seq_ids = seq_ids[order]
                    self._posting_positions = local_pos[order]

    def score_query(
            self,
            query: str,
            gap_open: int = -11,
            gap_extend: int = -1,
            gap_convention: str = "biostrings") -> np.ndarray:
        """Return per-protein local alignment scores for candidate hits of ``query``."""
        first_gap, ext = _effective_gap_open(gap_open, gap_extend, gap_convention)
        if not self.sequences:
            return np.empty(0, dtype=np.int32)
        if self._exact_index is not None:
            return self._exact_index.score_query(
                query,
                gap_open=gap_open,
                gap_extend=gap_extend,
                gap_convention=gap_convention,
            )

        q_idx = encode_sequence(query)
        q_len = len(q_idx)
        if q_len < 3:
            return np.empty(0, dtype=np.int32)

        hit_seq_chunks: list[np.ndarray] = []
        hit_start_chunks: list[np.ndarray] = []
        hit_end_chunks: list[np.ndarray] = []
        neighborhood_cache: dict[tuple[int, int, int], list[int]] = {}
        kmer_offsets = self._kmer_offsets
        posting_seq_ids = self._posting_seq_ids
        posting_positions = self._posting_positions
        seq_lengths = self._seq_lengths
        window_pad = self.window_pad

        for q_pos in range(q_len - 2):
            key = (int(q_idx[q_pos]), int(q_idx[q_pos + 1]), int(q_idx[q_pos + 2]))
            neighbors = neighborhood_cache.get(key)
            if neighbors is None:
                neighbors = _neighborhood_3mer_ids(
                    key[0], key[1], key[2], self.seed_threshold)
                neighborhood_cache[key] = neighbors
            left_delta = q_pos + window_pad
            right_delta = (q_len - q_pos) + window_pad
            for kid in neighbors:
                lo = int(kmer_offsets[kid])
                hi = int(kmer_offsets[kid + 1])
                if lo == hi:
                    continue
                s_ids = posting_seq_ids[lo:hi]
                r_pos = posting_positions[lo:hi]
                starts = np.maximum(0, r_pos - left_delta)
                ends = np.minimum(seq_lengths[s_ids], r_pos + right_delta)
                hit_seq_chunks.append(s_ids)
                hit_start_chunks.append(starts)
                hit_end_chunks.append(ends)

        if not hit_seq_chunks:
            return np.empty(0, dtype=np.int32)

        all_seq_ids = np.concatenate(hit_seq_chunks)
        all_starts = np.concatenate(hit_start_chunks)
        all_ends = np.concatenate(hit_end_chunks)

        order = np.lexsort((all_ends, all_starts, all_seq_ids))
        sorted_seqs = all_seq_ids[order].tolist()
        sorted_starts = all_starts[order].tolist()
        sorted_ends = all_ends[order].tolist()

        # Merge overlapping/adjacent candidate windows per protein while
        # tracking the owning protein index for per-protein max aggregation.
        merged_windows: list[tuple[int, int, int]] = []
        cur_seq = sorted_seqs[0]
        cur_start = sorted_starts[0]
        cur_end = sorted_ends[0]
        for s_idx, start, end in zip(
                sorted_seqs[1:], sorted_starts[1:], sorted_ends[1:]):
            if s_idx == cur_seq and start <= cur_end:
                if end > cur_end:
                    cur_end = end
            else:
                merged_windows.append((cur_seq, cur_start, cur_end))
                cur_seq, cur_start, cur_end = s_idx, start, end
        merged_windows.append((cur_seq, cur_start, cur_end))

        # Score merged windows directly from pre-encoded protein slices in
        # length buckets, then take the maximum score per hit protein.
        grouped: dict[int, list[tuple[int, int, int, int]]] = defaultdict(list)
        for win_i, (s_idx, start, end) in enumerate(merged_windows):
            length = end - start
            if length <= 0:
                continue
            bucket_id = _length_bucket_id(length, _DEFAULT_BUCKET_EDGES)
            grouped[bucket_id].append((win_i, s_idx, start, end))

        win_scores = np.zeros(len(merged_windows), dtype=np.int32)
        buf = self._encoded_buf
        seq_offsets = self._seq_offsets
        for bucket_id in sorted(grouped):
            entries = grouped[bucket_id]
            max_len = max(end - start for _, _, start, end in entries)
            matrix_t = np.full((max_len, len(entries)), _PAD_INDEX, dtype=np.int32)
            win_indices = np.empty(len(entries), dtype=np.int64)
            for col_i, (win_i, s_idx, start, end) in enumerate(entries):
                win_indices[col_i] = win_i
                base = int(seq_offsets[s_idx])
                matrix_t[: end - start, col_i] = buf[base + start : base + end]
            win_scores[win_indices] = _sw_matrix_batch(q_idx, matrix_t, first_gap, ext)

        # Aggregate per-protein max so repeat proteins contribute a single
        # best-alignment score, matching exact mode.
        owner_seqs = np.fromiter(
            (s_idx for s_idx, _, _ in merged_windows),
            dtype=np.int32,
            count=len(merged_windows),
        )
        unique_seqs, inverse = np.unique(owner_seqs, return_inverse=True)
        protein_scores = np.zeros(len(unique_seqs), dtype=np.int32)
        np.maximum.at(protein_scores, inverse, win_scores)
        return protein_scores


_PROTEOME_SEED_INDEX_CACHE: OrderedDict[tuple[str, int, int, int], ProteomeSeedIndex] = OrderedDict()
_PROTEOME_SEED_INDEX_LOCK = threading.Lock()
_PROTEOME_SEED_INDEX_CACHE_MAX = 4


def get_cached_proteome_seed_index(
        sequences: Sequence[str],
        sha256: str,
        *,
        seed_threshold: int = 11,
        window_pad: int = 4,
        exact_residue_cutoff: int = 200_000) -> ProteomeSeedIndex:
    """Return a cached :class:`ProteomeSeedIndex` keyed by corpus digest & params."""
    key = (
        str(sha256),
        int(seed_threshold),
        int(window_pad),
        int(exact_residue_cutoff),
    )
    with _PROTEOME_SEED_INDEX_LOCK:
        cached = _PROTEOME_SEED_INDEX_CACHE.get(key)
        if cached is not None:
            _PROTEOME_SEED_INDEX_CACHE.move_to_end(key)
            return cached
    built = ProteomeSeedIndex(
        sequences,
        seed_threshold=seed_threshold,
        window_pad=window_pad,
        exact_residue_cutoff=exact_residue_cutoff,
    )
    with _PROTEOME_SEED_INDEX_LOCK:
        existing = _PROTEOME_SEED_INDEX_CACHE.get(key)
        if existing is not None:
            _PROTEOME_SEED_INDEX_CACHE.move_to_end(key)
            return existing
        _PROTEOME_SEED_INDEX_CACHE[key] = built
        while len(_PROTEOME_SEED_INDEX_CACHE) > _PROTEOME_SEED_INDEX_CACHE_MAX:
            _PROTEOME_SEED_INDEX_CACHE.popitem(last=False)
    return built


def sequences_sha256(sequences: Iterable[str]) -> str:
    """Compute a deterministic SHA256 digest over canonicalized sequences."""
    hasher = hashlib.sha256()
    for seq in sequences:
        hasher.update(seq.encode("utf-8"))
        hasher.update(b"\n")
    return hasher.hexdigest()


def reference_sequences(path: Path) -> Iterable[str]:
    """Stream normalized local FASTA or one-sequence-per-line references."""
    if not path.is_file():
        raise FileNotFoundError(f"Reference sequence file not found: {path}")
    opener = gzip.open if path.suffix.lower() in (".gz", ".gzip") else open
    with opener(path, "rt", encoding="utf-8") as handle:
        lines = (line.strip() for line in handle)
        lines = (line for line in lines if line and not line.startswith(";"))
        first = next(lines, None)
        if first is None:
            raise ValueError(f"Reference sequence file is empty: {path}")
        content = chain((first,), lines)
        if first.startswith(">"):
            sequences = (seq for _, seq in read_fasta_records(content))
        else:
            sequences = content
        for index, seq in enumerate(sequences, 1):
            # Retain ambiguity codes, selenocysteine and stop markers present
            # in released proteomes. Reject broken records and HTML downloads.
            if not seq or not seq.isascii() or not seq.replace("*", "").isalpha():
                raise ValueError(f"Invalid or empty sequence at reference record {index} in {path}")
            yield seq.upper()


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
        seq_tuple = tuple(reference_sequences(local_path))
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
