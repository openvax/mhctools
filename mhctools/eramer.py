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

"""ERAMER — ERAP1 trimming prediction, filling mhctools' `erap_trimming` gap.

ERAP1 (ER aminopeptidase 1) trims the N-termini of 9-16mer precursor peptides in
the ER down to the 8-10mers that MHC-I presents — the processing step between
TAP transport and MHC loading, and previously the one empty ``Kind`` in
mhctools. ERAMER (Al-okaily 2024) models ERAP1 specificity as a per-length
position-weight matrix and scores a precursor by averaging the PWM specificity
over each residue trimmed off as it is cut down to a target epitope length.

When ``n_flanks`` are supplied to :meth:`ERAMER.predict` (or via
:meth:`ERAMER.predict_proteins`), input ``peptides`` are treated as trimmed
mature epitopes and evaluated across N-extended precursors
``n_flank[-k:] + peptide`` for ``precursor_overhangs`` (default ``(3, 4)`` aa),
setting ``epitope_length = len(peptide)`` automatically per peptide. Note that
raw ERAMER scores contain HLA-allele-specific motif offsets because the PWM
scores internal epitope anchor positions; downstream allele-aware rankers
(such as ``topiary``) should normalize ERAMER scores within each HLA allele.

Licensing: ERAMER is GPLv3 and its PWM ships in a GPL-licensed ``PWM.xlsx``;
mhctools is Apache-2.0 and vendors neither. This is a clean-room Python-3
reimplementation of the trimming-cascade average (the upstream tool is Python
2.7) that loads the PWM from an upstream ERAMER checkout at runtime. Fetch the
tested snapshot with ``mhctools fetch eramer``, or point at a manual checkout
with ``ERAMER_HOME`` (or pass ``eramer_home=`` / ``pwm_path=``).

Upstream: https://github.com/aalokaily/ERAMER
Cite: Al-okaily et al., *J. Immunol. Methods* 2024 (PMID 38925438) —
"ERAMER: A novel in silico tool for prediction of ERAP1 enzyme trimming".
"""

from collections import defaultdict
from collections.abc import Mapping, Sequence
from dataclasses import replace
import os
import posixpath
import re
import xml.etree.ElementTree as ET
import zipfile

import numpy as np

from ._validation import scan_lengths, validate_flank_length
from .artifacts import resolve_artifact_path
from .base_predictor import (
    DEFAULT_CLASS_I_PEPTIDE_LENGTHS,
    _check_flank_inputs,
    _normalize_sequence_dict,
    _peptide_contexts,
)
from .deeptap import normalize_precursor_overhangs
from .optional_backend import ModelIdentity
from .pred import Kind, PeptideResult, Prediction, peptide_results_dataframe
from .unsupported_residue import UnsupportedResidueError
from .wrapper_base import AlleleFreePredictor

# ERAP1 processes precursors in this length range; ERAMER ships one PWM sheet
# per precursor length in [9, 16].
ERAMER_MIN_PRECURSOR_LENGTH = 9
ERAMER_MAX_PRECURSOR_LENGTH = 16
DEFAULT_ERAMER_PRECURSOR_OVERHANGS = (3, 4)
_PWM_LENGTHS = tuple(range(
    ERAMER_MIN_PRECURSOR_LENGTH, ERAMER_MAX_PRECURSOR_LENGTH + 1))
_AA_ORDER = "ACDEFGHIKLMNPQRSTVWY"
_AA_TO_INDEX = {aa: idx for idx, aa in enumerate(_AA_ORDER)}
_VALID_AMINO_ACIDS = frozenset(_AA_ORDER)
_AGGREGATIONS = ("mean", "max")

_AA_ASCII_LUT = np.full(256, -1, dtype=np.int16)
for _aa, _idx in _AA_TO_INDEX.items():
    _AA_ASCII_LUT[ord(_aa)] = _idx
_AA_ASCII_LUT.setflags(write=False)

_POS_ARANGES: dict[int, np.ndarray] = {}


_PWM_CACHE: dict[tuple[str, int, int, int, int, int], dict[int, dict[str, tuple[float, ...]]]] = {}
_PWM_MATRIX_CACHE: dict[tuple[str, int, int, int, int, int], dict[int, np.ndarray]] = {}
_XLSX_MAIN_NS = "http://schemas.openxmlformats.org/spreadsheetml/2006/main"
_XLSX_OFFICE_REL_NS = "http://schemas.openxmlformats.org/officeDocument/2006/relationships"
_XLSX_PKG_REL_NS = "http://schemas.openxmlformats.org/package/2006/relationships"
_CELL_REF_RE = re.compile(r"^([A-Za-z]+)(\d+)$")


def _xlsx_column_index(col_letters: str) -> int:
    index = 0
    for ch in col_letters.upper():
        index = index * 26 + (ord(ch) - ord("A") + 1)
    return index


def _xlsx_sheet_targets(archive: zipfile.ZipFile) -> dict[str, str]:
    """Map worksheet display names in an OOXML workbook to zip member paths."""
    workbook_root = ET.fromstring(archive.read("xl/workbook.xml"))
    rels_root = ET.fromstring(archive.read("xl/_rels/workbook.xml.rels"))

    rel_targets: dict[str, str] = {}
    for rel in rels_root.findall(f"{{{_XLSX_PKG_REL_NS}}}Relationship"):
        rel_id = rel.attrib.get("Id")
        target = rel.attrib.get("Target")
        if rel_id and target:
            if target.startswith("/"):
                member = posixpath.normpath(target.lstrip("/"))
            else:
                member = posixpath.normpath(posixpath.join("xl", target))
            rel_targets[rel_id] = member

    sheet_targets: dict[str, str] = {}
    rid_attr = f"{{{_XLSX_OFFICE_REL_NS}}}id"
    for sheet in workbook_root.iter(f"{{{_XLSX_MAIN_NS}}}sheet"):
        name = sheet.attrib.get("name")
        rel_id = sheet.attrib.get(rid_attr)
        if name and rel_id and rel_id in rel_targets:
            sheet_targets[name] = rel_targets[rel_id]
    return sheet_targets


def _xlsx_shared_strings(archive: zipfile.ZipFile) -> list[str]:
    """Read the optional OOXML shared-strings table."""
    if "xl/sharedStrings.xml" not in archive.namelist():
        return []
    sst_root = ET.fromstring(archive.read("xl/sharedStrings.xml"))
    t_tag = f"{{{_XLSX_MAIN_NS}}}t"
    strings: list[str] = []
    for si in sst_root.findall(f"{{{_XLSX_MAIN_NS}}}si"):
        strings.append("".join(t.text or "" for t in si.iter(t_tag)))
    return strings


def _xlsx_cell_value(cell: ET.Element, shared_strings: list[str]) -> str | None:
    cell_type = cell.attrib.get("t", "")
    if cell_type == "inlineStr":
        t_tag = f"{{{_XLSX_MAIN_NS}}}t"
        return "".join(t.text or "" for t in cell.iter(t_tag))
    v_elem = cell.find(f"{{{_XLSX_MAIN_NS}}}v")
    if v_elem is None or v_elem.text is None:
        return None
    raw = v_elem.text
    if cell_type == "s":
        return shared_strings[int(raw)]
    return raw


def _read_eramer_pwm_sheet(
        sheet_xml: bytes,
        shared_strings: list[str],
        length: int,
        sheet_name: str) -> dict[str, tuple[float, ...]]:
    """Parse one ``Length L`` worksheet (rows 2..21, cols 2..(2 + L))."""
    root = ET.fromstring(sheet_xml)
    sheet_data = root.find(f"{{{_XLSX_MAIN_NS}}}sheetData")
    if sheet_data is None:
        raise ValueError("ERAMER PWM sheet %r has no sheetData" % sheet_name)

    aa_weights: dict[str, tuple[float, ...]] = {}
    max_col = 2 + length
    current_row = 0
    for row_elem in sheet_data.findall(f"{{{_XLSX_MAIN_NS}}}row"):
        r_attr = row_elem.attrib.get("r")
        row_num = int(r_attr) if r_attr is not None else current_row + 1
        current_row = row_num
        if row_num < 2:
            continue
        if row_num > 21:
            break

        row_cells: dict[int, str | None] = {}
        current_col = 0
        for cell in row_elem.findall(f"{{{_XLSX_MAIN_NS}}}c"):
            ref = cell.attrib.get("r")
            if ref:
                match = _CELL_REF_RE.match(ref)
                if match is not None:
                    col_num = _xlsx_column_index(match.group(1))
                else:
                    col_num = current_col + 1
            else:
                col_num = current_col + 1
            current_col = col_num
            if 2 <= col_num <= max_col:
                row_cells[col_num] = _xlsx_cell_value(cell, shared_strings)

        raw_aa = row_cells.get(2)
        if not raw_aa or not str(raw_aa).strip():
            continue
        aa = str(raw_aa).strip().upper()
        weights = []
        for pos in range(length):
            val = row_cells.get(3 + pos)
            if val is None or not str(val).strip():
                raise ValueError(
                    "ERAMER PWM sheet %r missing weight for %r at position %d"
                    % (sheet_name, aa, pos + 1))
            weights.append(float(val))
        aa_weights[aa] = tuple(weights)

    missing = _VALID_AMINO_ACIDS - set(aa_weights)
    if missing:
        raise ValueError(
            "ERAMER PWM sheet %r missing amino acid(s): %s"
            % (sheet_name, "".join(sorted(missing))))
    return aa_weights


def load_pwm(pwm_path):
    """Load ERAMER's PWM into ``{length: {amino_acid: [weight_per_position]}}``.

    Parses the ``Length 9`` .. ``Length 16`` OOXML worksheets directly using
    Python's standard library (``zipfile`` + ``xml.etree.ElementTree``) with
    no third-party spreadsheet dependencies, caching parsed matrices keyed by
    file path + stat metadata.
    """
    resolved = os.path.realpath(os.path.expanduser(str(pwm_path)))
    stat_key = None
    try:
        st = os.stat(resolved)
        stat_key = (resolved, st.st_dev, st.st_ino, st.st_mtime_ns, st.st_ctime_ns, st.st_size)
        cached = _PWM_CACHE.get(stat_key)
        if cached is not None:
            return {
                length: {aa: list(weights) for aa, weights in aa_map.items()}
                for length, aa_map in cached.items()
            }
    except OSError:
        stat_key = None

    weights_by_length: dict[int, dict[str, tuple[float, ...]]] = {}
    with zipfile.ZipFile(resolved, "r") as archive:
        sheet_targets = _xlsx_sheet_targets(archive)
        shared_strings = _xlsx_shared_strings(archive)
        for length in _PWM_LENGTHS:
            sheet_name = "Length %d" % length
            member = sheet_targets.get(sheet_name)
            if member is None:
                raise ValueError(
                    "ERAMER PWM.xlsx is missing sheet %r" % sheet_name)
            weights_by_length[length] = _read_eramer_pwm_sheet(
                archive.read(member),
                shared_strings,
                length,
                sheet_name,
            )

    if stat_key is not None:
        _PWM_CACHE[stat_key] = weights_by_length
    return {
        length: {aa: list(weights) for aa, weights in aa_map.items()}
        for length, aa_map in weights_by_length.items()
    }


def build_eramer_pwm_matrices(
        weights_by_length: Mapping[int, Mapping[str, Sequence[float]]]) -> dict[int, np.ndarray]:
    """Pack a per-length ERAMER PWM dict into dense ``(20, L)`` ``float64`` matrices.

    Rows follow canonical alphabetical amino-acid order (``ACDEFGHIKLMNPQRSTVWY``)
    matching ``_AA_ASCII_LUT``. Missing rows in minimal synthetic PWMs are left
    as ``NaN`` so invalid lookups fail rather than silently contributing zero.
    """
    matrices: dict[int, np.ndarray] = {}
    for length, aa_map in weights_by_length.items():
        mat = np.full((len(_AA_ORDER), int(length)), np.nan, dtype=np.float64)
        for aa, weights in aa_map.items():
            idx = _AA_TO_INDEX.get(str(aa).upper())
            if idx is not None:
                mat[idx, :] = np.asarray(weights, dtype=np.float64)
        mat.setflags(write=False)
        matrices[int(length)] = mat
    return matrices


def load_pwm_matrices(pwm_path) -> dict[int, np.ndarray]:
    """Load and cache dense ``(20, L)`` ``float64`` ERAMER PWM matrices."""
    resolved = os.path.realpath(os.path.expanduser(str(pwm_path)))
    stat_key = None
    try:
        st = os.stat(resolved)
        stat_key = (resolved, st.st_dev, st.st_ino, st.st_mtime_ns, st.st_ctime_ns, st.st_size)
        cached = _PWM_MATRIX_CACHE.get(stat_key)
        if cached is not None:
            return cached
    except OSError:
        stat_key = None

    matrices = build_eramer_pwm_matrices(load_pwm(resolved))
    if stat_key is not None:
        _PWM_MATRIX_CACHE[stat_key] = matrices
    return matrices


def _pos_arange(length: int) -> np.ndarray:
    arr = _POS_ARANGES.get(length)
    if arr is None:
        arr = np.arange(length, dtype=np.intp)[None, :]
        arr.setflags(write=False)
        _POS_ARANGES[length] = arr
    return arr


def eramer_scores_batch(
        precursors: Sequence[str],
        target_lengths: int | Sequence[int],
        pwm_matrices: Mapping[int, np.ndarray]) -> np.ndarray:
    """Vectorized ERAMER trimming-cascade scores matching :func:`eramer_score`.

    Parameters
    ----------
    precursors : sequence of str
        Uppercase standard-amino-acid precursor sequences.
    target_lengths : int or sequence of int
        Target trimmed epitope length per precursor (or one scalar length for
        all precursors).
    pwm_matrices : mapping of int to ndarray
        Dense ``(20, L)`` ``float64`` PWM tables from
        :func:`build_eramer_pwm_matrices` or :func:`load_pwm_matrices`.

    Returns
    -------
    ndarray of float64
        1-D score array aligned with *precursors*; entries with
        ``len(precursor) <= target_length`` are ``np.nan``.
    """
    n = len(precursors)
    if n == 0:
        return np.empty(0, dtype=np.float64)
    if isinstance(target_lengths, int):
        targets = [target_lengths] * n
    else:
        targets = list(target_lengths)
        if len(targets) != n:
            raise ValueError(
                f"target_lengths length ({len(targets)}) must match precursors ({n})"
            )

    out = np.full(n, np.nan, dtype=np.float64)
    groups: dict[tuple[int, int], list[int]] = {}
    for idx, (seq, target_len) in enumerate(zip(precursors, targets, strict=True)):
        seq_len = len(seq)
        if seq_len <= target_len:
            continue
        groups.setdefault((seq_len, target_len), []).append(idx)

    for (seq_len, target_len), indices in groups.items():
        m = len(indices)
        joined = "".join(precursors[i] for i in indices).encode("ascii")
        raw = np.frombuffer(joined, dtype=np.uint8).reshape(m, seq_len)
        codes = _AA_ASCII_LUT[raw]
        if bool(np.any(codes < 0)):
            raise ValueError("Precursor batch contains non-standard amino acid(s)")

        totals = np.zeros(m, dtype=np.float64)
        n_steps = seq_len - target_len
        for sub_len in range(seq_len, target_len, -1):
            mat = pwm_matrices[sub_len]
            offset = seq_len - sub_len
            sub_codes = codes[:, offset:]
            step_sums = mat[sub_codes, _pos_arange(sub_len)].sum(axis=1)
            totals += np.round(step_sums / sub_len, 6)
        out[indices] = totals / n_steps

    return out


def _specificity(peptide, aa_weights):
    """Mean PWM specificity of a peptide (one trimming intermediate)."""
    length = len(peptide)
    total = sum(aa_weights[peptide[i]][i] for i in range(length))
    # Rounded per-residue-average, matching upstream ERAMER's compute_specificty.
    return round(total / length, 6)


def eramer_score(precursor, epitope_length, weights_by_length):
    """ERAMER trimming score: mean specificity over the trimming cascade.

    As the precursor is trimmed one residue at a time from length ``L`` down to
    ``epitope_length + 1``, each intermediate C-terminal ``l``-mer is scored by
    its PWM specificity; the returned score is their mean (higher = more likely
    trimmed by ERAP1).

    Returns ``None`` if the precursor is already at/below ``epitope_length``
    (nothing to trim).
    """
    length = len(precursor)
    scores = [
        _specificity(precursor[-sub_len:], weights_by_length[sub_len])
        for sub_len in range(length, epitope_length, -1)]
    if not scores:
        return None
    return sum(scores) / len(scores)


def eramer_internal_trimming_score(peptide, weights_by_length):
    """Score destructive N-terminal over-trimming of a mature 9-16mer epitope.

    Evaluates ``eramer_score(peptide, len(peptide) - 1, weights_by_length)``
    (single-step N-terminal trimming of the mature peptide itself). Returns
    ``None`` for 8-mers (protected by ERAP1's molecular ruler) or lengths
    outside ``[9, 16]``.
    """
    length = len(peptide)
    if not (ERAMER_MIN_PRECURSOR_LENGTH <= length <= ERAMER_MAX_PRECURSOR_LENGTH):
        return None
    return eramer_score(peptide, length - 1, weights_by_length)


def expand_eramer_precursors(
        peptide,
        n_flank="",
        overhangs=DEFAULT_ERAMER_PRECURSOR_OVERHANGS):
    """Build valid 9-16mer N-extended ERAP1 substrates for one trimmed epitope.

    Parameters
    ----------
    peptide : str
        Trimmed mature epitope sequence.
    n_flank : str
        Upstream N-terminal flanking sequence.
    overhangs : iterable of int
        Non-negative N-terminal overhang lengths ``k >= 0`` to evaluate.
        ``k >= 1`` evaluates beneficial precursor generation from
        ``n_flank[-k:] + peptide``; ``k == 0`` includes the mature 9-16mer
        peptide itself (internal N-terminal over-trimming).

    Returns
    -------
    list of str
        Deduplicated valid substrate sequences of length 9-16.
    """
    peptide = peptide.strip().upper()
    n_flank = n_flank.strip().upper() if n_flank else ""
    epitope_len = len(peptide)
    if not (8 <= epitope_len <= ERAMER_MAX_PRECURSOR_LENGTH):
        return []
    precursors = []
    seen = set()
    for k in overhangs:
        if k == 0:
            candidate = peptide
        else:
            if epitope_len > ERAMER_MAX_PRECURSOR_LENGTH - 1 or len(n_flank) < k:
                continue
            candidate = n_flank[-k:] + peptide
        if not (ERAMER_MIN_PRECURSOR_LENGTH <= len(candidate)
                <= ERAMER_MAX_PRECURSOR_LENGTH):
            continue
        if candidate not in seen:
            seen.add(candidate)
            precursors.append(candidate)
    return precursors


class ERAMER(AlleleFreePredictor):
    """ERAMER ERAP1-trimming predictor (clean-room reimplementation).

    Allele-independent: ``predict()`` returns one ``Kind.erap_trimming``
    prediction per peptide with an empty ``allele``. When ``n_flanks`` is
    omitted, input peptides are treated directly as 9-16mer ERAP1 precursors
    trimmed down to ``epitope_length``. When ``n_flanks`` is supplied (or in
    :meth:`predict_proteins`), input peptides are treated as trimmed mature
    epitopes and scored across ``n_flank[-k:] + peptide`` for
    ``precursor_overhangs`` with target trimming length ``len(peptide)``.

    Parameters
    ----------
    epitope_length : int
        Target epitope length used when ``n_flanks`` is omitted. Default 8
        (must be in 8-15).
    eramer_home : str, optional
        Path to an ERAMER checkout (containing ``PWM.xlsx``). If omitted, the PWM
        is resolved from ``$ERAMER_PWM``, then ``$ERAMER_HOME``, then
        ``~/ERAMER``.
    pwm_path : str, optional
        Direct path to ``PWM.xlsx`` (overrides *eramer_home*).
    precursor_overhangs : tuple of int
        Positive N-terminal overhang lengths ``k`` evaluated when ``n_flanks``
        are supplied (default ``(3, 4)``).
    aggregation : str
        How to aggregate across valid precursors when ``n_flanks`` are supplied:
        ``"mean"`` (default) or ``"max"``.
    """

    mhc_class = "I"
    predictor_version = "7745d5cf72d99bcda1c73f26ca746d025b46b7f3"

    @classmethod
    def fetch(cls, version=None, data_dir=None):
        """Fetch the pinned ERAMER PWM and upstream license."""
        from .artifacts import fetch
        return fetch("eramer", version=version, data_dir=data_dir)

    uses_flanking_sequences = True
    default_peptide_lengths = DEFAULT_CLASS_I_PEPTIDE_LENGTHS

    def __init__(
            self,
            epitope_length=8,
            eramer_home=None,
            pwm_path=None,
            precursor_overhangs=DEFAULT_ERAMER_PRECURSOR_OVERHANGS,
            aggregation="mean"):
        if not (8 <= epitope_length <= ERAMER_MAX_PRECURSOR_LENGTH - 1):
            raise ValueError(
                "epitope_length must be in 8-%d (the shortest trimmed "
                "intermediate must still be a >=9mer with a PWM); got %d"
                % (ERAMER_MAX_PRECURSOR_LENGTH - 1, epitope_length))
        if aggregation not in _AGGREGATIONS:
            raise ValueError(
                "aggregation must be one of %s, got %r"
                % (_AGGREGATIONS, aggregation))
        self.epitope_length = epitope_length
        self.pwm_path = str(resolve_artifact_path("eramer", pwm_path or eramer_home))
        self.precursor_overhangs = normalize_precursor_overhangs(
            precursor_overhangs, min_overhang=0)
        self.aggregation = aggregation
        self._weights_by_length = None
        self._pwm_matrices = None
        self._pwm_matrices_source = None

    def __str__(self):
        return (
            "ERAMER(epitope_length=%d, precursor_overhangs=%r, "
            "aggregation=%r, pwm_path=%r)"
            % (self.epitope_length, self.precursor_overhangs,
               self.aggregation, self.pwm_path)
        )

    def _default_pred_kind(self):
        return Kind.erap_trimming

    def protein_input_flank_lengths(self):
        """Return upstream/downstream flank residues needed for protein scanning."""
        return (max(self.precursor_overhangs), 0)

    def _ensure_loaded(self):
        if self._weights_by_length is None:
            self._weights_by_length = load_pwm(self.pwm_path)
        return self._weights_by_length

    def _ensure_matrices(self) -> dict[int, np.ndarray]:
        if self._weights_by_length is None:
            if self._pwm_matrices is None:
                self._pwm_matrices = load_pwm_matrices(self.pwm_path)
            return self._pwm_matrices
        if self._pwm_matrices is None or self._pwm_matrices_source is not self._weights_by_length:
            self._pwm_matrices = build_eramer_pwm_matrices(self._weights_by_length)
            self._pwm_matrices_source = self._weights_by_length
        return self._pwm_matrices

    def _check_peptides(self, peptides):
        for index, peptide in enumerate(peptides):
            n = len(peptide)
            if not (ERAMER_MIN_PRECURSOR_LENGTH <= n
                    <= ERAMER_MAX_PRECURSOR_LENGTH):
                raise ValueError(
                    "ERAMER precursors must be %d-%d residues; got %r (length "
                    "%d)" % (ERAMER_MIN_PRECURSOR_LENGTH,
                             ERAMER_MAX_PRECURSOR_LENGTH, peptide, n))
            if n <= self.epitope_length:
                raise ValueError(
                    "Precursor %r (length %d) is not longer than the target "
                    "epitope_length %d, so there is nothing to trim"
                    % (peptide, n, self.epitope_length))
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

    def _check_flanked_inputs(self, peptides, n_flanks):
        for index, (peptide, n_flank) in enumerate(zip(peptides, n_flanks)):
            if not peptide:
                raise ValueError("Empty peptide is not allowed")
            invalid_p = set(peptide) - _VALID_AMINO_ACIDS
            if invalid_p:
                raise UnsupportedResidueError(
                    "Peptide %r contains non-standard amino acid(s): %s"
                    % (peptide, "".join(sorted(invalid_p))),
                    peptides=(peptide,),
                    residues=invalid_p,
                    input_indices=(index,),
                    field="peptide",
                    predictor_name=self.__class__.__name__,
                )
            row_seqs = self.precursor_sequences(peptide, n_flank)
            used_k = max((len(seq) - len(peptide) for seq in row_seqs), default=0)
            used_flank = n_flank[-used_k:] if used_k > 0 and n_flank else ""
            invalid_f = set(used_flank) - _VALID_AMINO_ACIDS
            if invalid_f:
                raise UnsupportedResidueError(
                    "N-flank %r for peptide %r contains non-standard amino "
                    "acid(s): %s"
                    % (n_flank, peptide, "".join(sorted(invalid_f))),
                    peptides=(peptide,),
                    residues=invalid_f,
                    input_indices=(index,),
                    field="n_flank",
                    predictor_name=self.__class__.__name__,
                )

    def precursor_sequences(self, peptide, n_flank):
        """List eligible substrates in the configured overhang order.

        Parameters
        ----------
        peptide, n_flank : str
            Mature peptide and observed upstream sequence in N to C order.

        Returns
        -------
        list of str
            Substrates within the model's length limits.
        """
        return expand_eramer_precursors(peptide, n_flank, self.precursor_overhangs)

    def predict_precursors(self, peptides, n_flanks) -> list[dict[int, Prediction]]:
        """Score individual substrates before aggregation.

        Parameters
        ----------
        peptides, n_flanks : str or iterable of str
            Mature peptides and aligned upstream sequences. Use an empty
            string for a known protein N terminus.

        Returns
        -------
        list of dict of int to Prediction
            One mapping per occurrence, keyed by extension length. Each
            prediction names the actual substrate. An empty mapping means
            that no configured extension fits.
        """
        raw, upstream, _ = _check_flank_inputs(peptides, n_flanks)
        if upstream is None:
            raise ValueError("predict_precursors requires explicit n_flanks")
        peptide_list = [p.strip().upper() for p in raw]
        n_flank_list = [n.strip().upper() for n in upstream]
        self._check_flanked_inputs(peptide_list, n_flank_list)
        # A substrate can lead to different targets. The target length is
        # part of the scoring input even when the substrate is identical.
        row_specs: list[list[tuple[int, str, int]]] = []
        unique_keys: list[tuple[str, int]] = []
        seen_keys: set[tuple[str, int]] = set()
        for peptide, flank in zip(peptide_list, n_flank_list, strict=True):
            specs: list[tuple[int, str, int]] = []
            for seq in self.precursor_sequences(peptide, flank):
                overhang = len(seq) - len(peptide)
                target_len = len(peptide) - 1 if overhang == 0 else len(peptide)
                key = (seq, target_len)
                if key not in seen_keys:
                    seen_keys.add(key)
                    unique_keys.append(key)
                specs.append((overhang, seq, target_len))
            row_specs.append(specs)

        predictions: dict[tuple[str, int], Prediction] = {}
        if unique_keys:
            matrices = self._ensure_matrices()
            scores = eramer_scores_batch(
                [seq for seq, _ in unique_keys],
                [target_len for _, target_len in unique_keys],
                matrices,
            )
            for (seq, target_len), score in zip(unique_keys, scores.tolist(), strict=True):
                predictions[(seq, target_len)] = Prediction(
                    kind=Kind.erap_trimming,
                    score=float(score),
                    peptide=seq,
                    predictor_name="eramer",
                    predictor_version=self.predictor_version,
                    software_version=self.predictor_version,
                    model_name="eramer",
                )

        rows = [
            {overhang: predictions[(seq, target_len)] for overhang, seq, target_len in specs}
            for specs in row_specs
        ]
        return rows

    def predict_internal_trimming(self, peptides) -> list[PeptideResult]:
        """Score mature-peptide N-terminal over-trimming (``k=0``) without flanks.

        Evaluates ``eramer_score(peptide, len(peptide) - 1, pwm)`` for 9-16mer
        mature epitopes. Peptides outside ``[9, 16]`` (such as 8-mers protected
        by ERAP1's molecular ruler) receive ``score=None`` placeholders with
        ``measurement_context.status == "missing"`` so output alignment is
        preserved.
        """
        raw_peptides, _, _ = _check_flank_inputs(peptides)
        peptide_list = [p.strip().upper() for p in raw_peptides]
        if not peptide_list:
            return []
        for index, peptide in enumerate(peptide_list):
            if not peptide:
                raise ValueError("Empty peptide is not allowed")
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

        matrices = self._ensure_matrices()
        valid_unique = list(dict.fromkeys(
            pep for pep in peptide_list
            if ERAMER_MIN_PRECURSOR_LENGTH <= len(pep) <= ERAMER_MAX_PRECURSOR_LENGTH
        ))
        score_map: dict[str, float] = {}
        if valid_unique:
            batch_scores = eramer_scores_batch(
                valid_unique,
                [len(pep) - 1 for pep in valid_unique],
                matrices,
            )
            score_map = dict(zip(valid_unique, batch_scores.tolist(), strict=True))

        identity = ModelIdentity(
            software_version=self.predictor_version,
            model_name="eramer",
        ).identity_fields()
        results = []
        for peptide in peptide_list:
            score = score_map.get(peptide)
            results.append(PeptideResult(preds=(Prediction(
                kind=Kind.erap_trimming,
                score=None if score is None else float(score),
                peptide=peptide,
                predictor_name="eramer",
                predictor_version=self.predictor_version,
                **identity,
            ),)))
        return results

    def predict(self, peptides, n_flanks=None, c_flanks=None):
        """Predict ERAP1 trimming for precursor peptides or flanked mature epitopes.

        Parameters
        ----------
        peptides : str or iterable of str
            When ``n_flanks`` is ``None``, 9-16mer precursor sequences trimmed
            toward ``self.epitope_length``. When ``n_flanks`` is provided,
            trimmed mature epitope sequences (8-15mers).
        n_flanks : str or iterable of str, optional
            Upstream N-terminal flanking sequences, one per peptide.
        c_flanks : str or iterable of str, optional
            Downstream C-terminal flanking sequences, accepted for interface
            parity and recorded on each :class:`Prediction`.

        Returns
        -------
        list of PeptideResult
            One entry per input peptide, holding a single ``Kind.erap_trimming``
            prediction. When no valid 9-16mer N-extended precursor can be
            constructed in flanked mode, the prediction has ``score=None`` and
            ``measurement_context.status == "missing"`` so DataFrame outputs
            preserve 1:1 row alignment.
        """
        raw_peptides, raw_n_flanks, raw_c_flanks = _check_flank_inputs(
            peptides, n_flanks, c_flanks)
        peptide_list = [p.strip().upper() for p in raw_peptides]
        if not peptide_list:
            return []

        identity = ModelIdentity(
            software_version=self.predictor_version,
            model_name="eramer",
        ).identity_fields()
        if raw_n_flanks is None:
            self._check_peptides(peptide_list)
            matrices = self._ensure_matrices()
            unique_peptides = list(dict.fromkeys(peptide_list))
            batch_scores = eramer_scores_batch(
                unique_peptides,
                self.epitope_length,
                matrices,
            )
            score_by_peptide = dict(
                zip(unique_peptides, batch_scores.tolist(), strict=True)
            )
            c_flank_list = (
                [f.strip().upper() for f in raw_c_flanks]
                if raw_c_flanks is not None else [""] * len(peptide_list)
            )
            return [
                PeptideResult(preds=(Prediction(
                    kind=Kind.erap_trimming,
                    score=float(score_by_peptide[peptide]),
                    peptide=peptide,
                    c_flank=c_flank,
                    predictor_name="eramer",
                    predictor_version=self.predictor_version,
                    **identity),))
                for peptide, c_flank in zip(peptide_list, c_flank_list)
            ]

        n_flank_list = [f.strip().upper() for f in raw_n_flanks]
        c_flank_list = (
            [f.strip().upper() for f in raw_c_flanks]
            if raw_c_flanks is not None else [""] * len(peptide_list)
        )
        rows = self.predict_precursors(peptide_list, n_flank_list)
        results = []
        for peptide, n_flank, c_flank, row in zip(
                peptide_list, n_flank_list, c_flank_list, rows, strict=True):
            if not row:
                results.append(PeptideResult(preds=(Prediction(
                    kind=Kind.erap_trimming,
                    score=None,
                    peptide=peptide,
                    n_flank=n_flank,
                    c_flank=c_flank,
                    predictor_name="eramer",
                    predictor_version=self.predictor_version,
                    **identity,
                ),)))
                continue
            scores = [float(pred.score) for pred in row.values() if pred.score is not None]
            agg = (
                max(scores) if self.aggregation == "max"
                else sum(scores) / len(scores)
            )
            results.append(PeptideResult(preds=(Prediction(
                kind=Kind.erap_trimming,
                score=float(agg),
                peptide=peptide,
                n_flank=n_flank,
                c_flank=c_flank,
                predictor_name="eramer",
                predictor_version=self.predictor_version,
                **identity,
            ),)))
        return results

    def predict_proteins(
            self,
            sequence_dict,
            peptide_lengths=None,
            flank_length=None):
        """Predict ERAP1 trimming across epitopes scanned from protein sequences."""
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
        by_source = defaultdict(list)
        for name in sequence_dict:
            by_source[name] = []
        for ctx, result in zip(contexts, batch_results):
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
        return dict(by_source)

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
