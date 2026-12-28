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
Cite: Al-okaily et al., Comput. Biol. Med. 2024 — "ERAMER: A novel in silico
tool for prediction of ERAP1 enzyme trimming".
"""

from collections import defaultdict
from dataclasses import replace
from xml.etree import ElementTree as ET
import posixpath
import zipfile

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
_VALID_AMINO_ACIDS = frozenset("ACDEFGHIKLMNPQRSTVWY")
_AGGREGATIONS = ("mean", "max")


_PWM_CACHE: dict[tuple[str, int, int, int, int, int], dict[int, dict[str, tuple[float, ...]]]] = {}

_MAIN_NS = "http://schemas.openxmlformats.org/spreadsheetml/2006/main"
_REL_NS = "http://schemas.openxmlformats.org/officeDocument/2006/relationships"
_PKG_REL_NS = "http://schemas.openxmlformats.org/package/2006/relationships"


def read_xlsx_sheet_rows(xlsx_path, sheet_name):
    """Read one worksheet of an ``.xlsx`` archive using only the stdlib.

    Returns ``{row_number: {column_number: value}}`` with 1-based row and
    column numbers (``A`` is column 1). Shared strings, inline strings and
    numeric cells are returned as ``str`` and ``float`` respectively; blank
    cells and formula cells without a cached value are omitted.

    Parameters
    ----------
    xlsx_path : str or os.PathLike
        Path to the ``.xlsx`` workbook.
    sheet_name : str
        Exact worksheet name as declared in ``xl/workbook.xml``.

    Returns
    -------
    dict of int to dict of int to str or float
        Non-empty rows keyed by row number, each mapping 1-based column
        numbers to cell values.

    Raises
    ------
    ValueError
        If the named sheet or its workbook relationship is missing.
    """
    with zipfile.ZipFile(xlsx_path) as archive:
        workbook = ET.fromstring(archive.read("xl/workbook.xml"))
        sheet_ids = {
            sheet.get("name"): sheet.get("{%s}id" % _REL_NS)
            for sheet in workbook.findall(
                "{%s}sheets/{%s}sheet" % (_MAIN_NS, _MAIN_NS))
        }
        if sheet_name not in sheet_ids:
            raise ValueError("%s is missing sheet %r" % (xlsx_path, sheet_name))
        rel_id = sheet_ids[sheet_name]
        rels = ET.fromstring(archive.read("xl/_rels/workbook.xml.rels"))
        target = None
        for rel in rels.findall("{%s}Relationship" % _PKG_REL_NS):
            if rel.get("Id") == rel_id:
                target = rel.get("Target")
                break
        if not target:
            raise ValueError(
                "%s has no relationship for sheet %r" % (xlsx_path, sheet_name))
        sheet_part = (
            target.lstrip("/") if target.startswith("/")
            else posixpath.normpath(posixpath.join("xl", target))
        )
        shared = []
        if "xl/sharedStrings.xml" in archive.namelist():
            strings_xml = ET.fromstring(archive.read("xl/sharedStrings.xml"))
            shared = [
                "".join(node.text or "" for node in si.iter("{%s}t" % _MAIN_NS))
                for si in strings_xml.findall("{%s}si" % _MAIN_NS)
            ]
        sheet_xml = ET.fromstring(archive.read(sheet_part))
        rows = {}
        for row_el in sheet_xml.findall(
                "{%s}sheetData/{%s}row" % (_MAIN_NS, _MAIN_NS)):
            row_ref = row_el.get("r")
            if row_ref is None:
                continue
            row_number = int(row_ref)
            values = {}
            for cell in row_el.findall("{%s}c" % _MAIN_NS):
                ref = cell.get("r") or ""
                col_letters = "".join(ch for ch in ref if ch.isalpha())
                column = 0
                for ch in col_letters:
                    column = column * 26 + (ord(ch) - ord("A") + 1)
                cell_type = cell.get("t")
                if cell_type == "inlineStr":
                    value = "".join(
                        node.text or "" for node in cell.iter("{%s}t" % _MAIN_NS))
                else:
                    v = cell.find("{%s}v" % _MAIN_NS)
                    if v is None or v.text is None:
                        continue
                    if cell_type == "s":
                        value = shared[int(v.text)]
                    elif cell_type in ("str", "e", "b"):
                        value = v.text
                    else:
                        value = float(v.text)
                if column:
                    values[column] = value
            if values:
                rows[row_number] = values
        return rows


def load_pwm(pwm_path):
    """Load ERAMER's PWM into ``{length: {amino_acid: [weight_per_position]}}``.

    Reads the ``Length 9`` .. ``Length 16`` sheets from ``PWM.xlsx`` with the
    standard library OOXML reader :func:`read_xlsx_sheet_rows` and caches
    parsed matrices keyed by file path + stat metadata.
    """
    import os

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

    weights_by_length = {}
    for length in _PWM_LENGTHS:
        sheet_name = "Length %d" % length
        rows = read_xlsx_sheet_rows(pwm_path, sheet_name)
        aa_weights = {}
        # 20 amino-acid rows: rows 2..21, letter in col 2 (B), the L
        # per-position weights in cols 3..(2 + length) (C onwards).
        for row_number in range(2, 22):
            row = rows.get(row_number)
            if not row:
                continue
            aa = str(row.get(2, "")).strip().upper()
            if not aa:
                continue
            try:
                aa_weights[aa] = tuple(
                    float(row[col]) for col in range(3, 3 + length))
            except (KeyError, TypeError, ValueError) as e:
                raise ValueError(
                    "ERAMER PWM sheet %r has incomplete weights in row %d"
                    % (sheet_name, row_number)) from e
        missing = _VALID_AMINO_ACIDS - set(aa_weights)
        if missing:
            raise ValueError(
                "ERAMER PWM sheet %r missing amino acid(s): %s"
                % (sheet_name, "".join(sorted(missing))))
        weights_by_length[length] = aa_weights
    if stat_key is not None:
        _PWM_CACHE[stat_key] = weights_by_length
    return {
        length: {aa: list(weights) for aa, weights in aa_map.items()}
        for length, aa_map in weights_by_length.items()
    }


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


def expand_eramer_precursors(
        peptide,
        n_flank="",
        overhangs=DEFAULT_ERAMER_PRECURSOR_OVERHANGS):
    """Build valid 9-16mer N-extended ERAP1 precursors for one trimmed epitope.

    Parameters
    ----------
    peptide : str
        Trimmed mature epitope sequence (length 8-15).
    n_flank : str
        Upstream N-terminal flanking sequence.
    overhangs : iterable of int
        Positive N-terminal overhang lengths ``k >= 1`` to evaluate.

    Returns
    -------
    list of str
        Deduplicated valid precursor sequences of length 9-16.
    """
    peptide = peptide.strip().upper()
    n_flank = n_flank.strip().upper() if n_flank else ""
    epitope_len = len(peptide)
    if not (8 <= epitope_len <= ERAMER_MAX_PRECURSOR_LENGTH - 1):
        return []
    precursors = []
    seen = set()
    for k in overhangs:
        if len(n_flank) < k:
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
            precursor_overhangs, min_overhang=1)
        self.aggregation = aggregation
        self._weights_by_length = None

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
        predictions = {}
        rows = []
        for peptide, flank in zip(peptide_list, n_flank_list, strict=True):
            row = {}
            for seq in self.precursor_sequences(peptide, flank):
                key = (seq, len(peptide))
                if key not in predictions:
                    predictions[key] = Prediction(
                        kind=Kind.erap_trimming,
                        score=float(eramer_score(seq, len(peptide), self._ensure_loaded())),
                        peptide=seq,
                        predictor_name="eramer",
                        predictor_version=self.predictor_version,
                        software_version=self.predictor_version,
                        model_name="eramer",
                    )
                row[len(seq) - len(peptide)] = predictions[key]
            rows.append(row)
        return rows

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
            weights_by_length = self._ensure_loaded()
            c_flank_list = (
                [f.strip().upper() for f in raw_c_flanks]
                if raw_c_flanks is not None else [""] * len(peptide_list)
            )
            return [
                PeptideResult(preds=(Prediction(
                    kind=Kind.erap_trimming,
                    score=float(eramer_score(
                        peptide, self.epitope_length, weights_by_length)),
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
