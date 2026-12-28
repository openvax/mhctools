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

"""Stdout parsers for NetMHC, NetMHCpan, NetMHCIIpan, NetMHCcons, and NetMHCstabpan."""

from collections import defaultdict
import logging
import math
import re

import numpy as np

from .allele_normalization import normalize_allele_name_or_raw

from .binding_prediction import BindingPrediction
from .pred import Prediction, Kind

logger = logging.getLogger(__name__)


NETMHC_TOKENS = {
    "pos",
    "Pos",
    "Seq",
    "Number",
    "Protein",
    "Allele",
    "NetMHC",
    "Strong",
}

_COMMENT_ERROR_RE = re.compile(
    r"^#\s*(?:fatal\s+)?error(?:\b|[:.!])",
    re.IGNORECASE,
)
_WORD_ERROR_RE = re.compile(r"\berror\b", re.IGNORECASE)


def check_stdout_error(stdout, program_name):
    for raw_line in stdout.splitlines():
        line = raw_line.strip()
        if not line:
            continue
        if line.startswith("#"):
            # Banner comments echo working directories and file paths (e.g.
            # "# PWD : /tmp/test_error_dir"); only flag explicit "# Error ..."
            # diagnostics.
            if _COMMENT_ERROR_RE.match(line):
                raise ValueError("%s failed - %s" % (program_name, line))
            continue
        # Skip prediction table rows (which start with an integer position) and
        # per-protein summary lines so sequence names containing "error" never
        # trigger a false positive.
        first_token = line.split(None, 1)[0]
        if first_token.lstrip("-").isdigit() or line.startswith("Protein "):
            continue
        if _WORD_ERROR_RE.search(line):
            raise ValueError("%s failed - %s" % (program_name, line))

def split_stdout_lines(stdout):
    """
    Given the standard output from NetMHC/NetMHCpan/NetMHCcons tools,
    drop all {comments, lines of hyphens, empty lines} and split the
    remaining lines by whitespace.
    """
    # all the NetMHC formats use lines full of dashes before any actual
    # binding results
    seen_dash = False
    for line in stdout.split("\n"):
        line = line.strip()
        # wait for a line like '----------' before trying to parse entries
        # have to include multiple dashes here since NetMHC 4.0 sometimes
        # gives negative positions in its "peptide" input mode
        if line.startswith("---"):
            seen_dash = True
            continue
        if not seen_dash:
            continue
        # ignore empty lines and comments
        if not line or line.startswith("#"):
            continue
        # beginning of headers in NetMHC
        if any(line.startswith(word) for word in NETMHC_TOKENS):
            continue
        fields = line.split()
        # Data rows always start with an integer position. Anything else is
        # a header or summary line interleaved with the result blocks —
        # e.g. "HLA-A24:02 : Distance to training data ..." in multi-allele
        # NetMHCpan output, which appears after the first `---` separator
        # and would otherwise be misparsed.
        if not fields or not fields[0].lstrip("-").isdigit():
            continue
        yield fields


def clean_fields(fields, ignored_value_indices, transforms):
    """
    Sometimes, NetMHC* has fields that are only populated sometimes, which results
    in different count/indexing of the fields when that happens.

    We handle this by looking for particular strings at particular indices, and
    deleting them.

    Warning: this may result in unexpected behavior sometimes. For example, we
    ignore "SB" and "WB" for NetMHC 3.x output; which also means that any line
    with a key called SB or WB will be ignored.

    Also, sometimes NetMHC* will have fields that we want to modify in some
    consistent way, e.g. NetMHCpan3 has 1-based offsets and all other predictors
    have 0-based offsets (and we rely on 0-based offsets). We handle this using
    a map from field index to transform function.
    """
    cleaned_fields = []
    for i, field in enumerate(fields):
        if field in ignored_value_indices:
            ignored_index = ignored_value_indices[field]

            # Is the value we want to ignore at the index where we'd ignore it?
            if ignored_index == i:
                continue

        # transform this field if the index is in transforms, otherwise leave alone
        cleaned_field = transforms[i](field) if i in transforms else field
        cleaned_fields.append(cleaned_field)
    return cleaned_fields

def parse_optional_score(value):
    """Return a finite float for a numeric table cell, or ``None`` for missing/NA.

    Converts ``None``, pandas/NumPy missing values, empty strings, ``"NA"``/``"NaN"``,
    and non-finite floats (``nan``, ``inf``, ``-inf``) to ``None`` so callers can
    emit ``status="missing"`` placeholders instead of crashing on upstream ``NA``
    entries. Non-numeric corrupt strings still raise ``ValueError``.
    """
    if value is None:
        return None
    if isinstance(value, str):
        stripped = value.strip()
        if not stripped or stripped.upper() in ("NA", "NAN"):
            return None
        numeric = float(stripped)
        return numeric if math.isfinite(numeric) else None
    if isinstance(value, bool):
        raise ValueError(f"Expected numeric score or NA, got bool {value!r}")
    try:
        numeric = float(value)
    except (TypeError, ValueError):
        if str(value).strip().upper() in ("", "<NA>", "NA", "NAN"):
            return None
        raise
    return numeric if math.isfinite(numeric) else None


def allele_score_rows(
        table,
        columns,
        kind,
        predictor_name,
        *,
        predictor_version="",
        model_identity=None):
    """Read named score and rank columns without overwriting conflicting rows.

    Parameters
    ----------
    table : pandas.DataFrame
        A parsed PRIME or MixMHC2pred output table.
    columns : iterable of (allele, native_name) pairs
        Requested identities and corresponding header suffixes, in request order.
    kind : str
        Measurement reported by this predictor.
    predictor_name : str
        Source of the predictions.
    predictor_version : str, optional
        Optional predictor version parsed from tool output headers.
    model_identity : ModelIdentity, optional
        Optional structured provenance attached to each prediction.

    Returns
    -------
    dict
        One list of predictions per distinct peptide.
    """
    indices = {name: i for i, name in enumerate(table.columns)}
    fields = []
    for allele, native in columns:
        score, rank = "Score_" + native, "%Rank_" + native
        for column in (score, rank):
            if column not in indices:
                raise ValueError(f"{predictor_name} output missing column {column!r}")
        fields.append((allele, indices[score], indices[rank]))

    identity = model_identity.identity_fields() if model_identity is not None else {}
    results = {}
    for number, row in enumerate(table.itertuples(index=False, name=None), 1):
        peptide = row[indices["Peptide"]]
        if not isinstance(peptide, str) or not peptide:
            raise ValueError(f"{predictor_name} missing peptide in row {number}")
        preds = []
        for allele, score_index, rank_index in fields:
            rank = parse_optional_score(row[rank_index])
            if rank is not None and not 0 <= rank <= 100:
                raise ValueError(
                    f"{predictor_name} invalid percentile rank {rank} in row "
                    f"{number} for {peptide} and {allele}")
            score = parse_optional_score(row[score_index])
            pred = Prediction(
                kind=kind, score=score, peptide=peptide,
                allele=allele, percentile_rank=rank, predictor_name=predictor_name,
                predictor_version=predictor_version, **identity)
            if peptide in results and results[peptide][len(preds)] != pred:
                raise ValueError(
                    f"{predictor_name} conflicting duplicate in row {number} "
                    f"for {peptide} and {allele}")
            preds.append(pred)
        results[peptide] = preds
    return results


def valid_affinity(x):
    """
    Check that an IC50 affinity value is valid.

    Parameters
    ----------
    x : float

    Returns
    -------
    bool
    """
    if x is None:
        return False
    if np.isnan(x) or np.isinf(x):
        return False
    return x > 0

def resolve_sequence_key(key, sequence_key_mapping, *, strict=False):
    """Map a predictor sequence identifier back to the caller's source name.

    Handles ``defaultdict`` factories (such as ``defaultdict(lambda: "seq")``)
    even when the dict is empty, so default peptide-mode names like
    ``"PEPLIST"`` or ``"Sequence"`` are mapped instead of leaking through.
    """
    if sequence_key_mapping is None:
        return key
    if isinstance(sequence_key_mapping, defaultdict):
        if key in sequence_key_mapping:
            return sequence_key_mapping[key]
        if sequence_key_mapping.default_factory is not None:
            return sequence_key_mapping.default_factory()
        return key
    if not sequence_key_mapping:
        return key
    if strict:
        return sequence_key_mapping[key]
    return sequence_key_mapping.get(key, key)


def parse_stdout(
        stdout,
        prediction_method_name,
        sequence_key_mapping,
        key_index,
        offset_index,
        peptide_index,
        allele_index,
        score_index,
        rank_index=None,
        ic50_index=None,
        ignored_value_indices=None,
        transforms=None,
        allele_normalizer=normalize_allele_name_or_raw):
    """
    Generic function for parsing any NetMHC* output, given expected indices
    of values of interest.

    Parameters
    ----------
    stdout : str

    prediction_method_name : str

    key_index : int

    offset_index : int

    peptide_index : int

    allele_index : int

    score_index : int

    rank_index : int

    ic50_index : int

    sequence_key_mapping : dict
        Dictionary mapping sequence names (which might be hashes or truncated)
        to the sequence names which should be used in the parsed
        BindingPrediction objects

    ignored_value_indices : dict
        Map from values to the positions we'll ignore them at.
        See clean_fields.

    transforms  : dict
        Map from field index to a transform function to be applied to values in
        that field. See clean_fields.

    Returns BindingPredictionCollection
    """

    if ignored_value_indices is None:
        ignored_value_indices = {}
    if transforms is None:
        transforms = {}

    binding_predictions = []
    for fields in split_stdout_lines(stdout):
        fields = clean_fields(fields, ignored_value_indices, transforms)

        offset = int(fields[offset_index])
        peptide = str(fields[peptide_index])
        allele = str(fields[allele_index])

        if score_index is None:
            score = None
        else:
            score = _try_float(fields[score_index])

        if rank_index is None:
            rank = None
        else:
            rank = _try_float(fields[rank_index])

        if ic50_index is None:
            ic50 = None
        else:
            ic50 = _try_float(fields[ic50_index])

        key = str(fields[key_index])
        original_key = resolve_sequence_key(key, sequence_key_mapping, strict=True)

        # A native score cannot establish that a corrupt measurement is valid.
        binding_predictions.append(BindingPrediction(
            source_sequence_name=original_key,
            offset=offset,
            peptide=peptide,
            allele=allele_normalizer(allele),
            score=score,
            affinity=ic50,
            percentile_rank=rank,
            prediction_method_name=prediction_method_name))
    return binding_predictions

def parse_netmhc3_stdout(
        stdout,
        prediction_method_name="netmhc3",
        sequence_key_mapping=None,
        allele_normalizer=normalize_allele_name_or_raw):
    """
    Parse the output format for NetMHC 3.x, which looks like:

    ----------------------------------------------------------------------------------------------------
    pos    peptide      logscore affinity(nM) Bind Level    Protein Name     Allele
    ----------------------------------------------------------------------------------------------------
    0  SIINKFELL         0.437          441         WB              A1 HLA-A02:01
    --------------------------------------------------------------------------------------------------
    0  SIINKFFFQ         0.206         5411                         A2 HLA-A02:01
    1  IINKFFFQQ         0.128        12544                         A2 HLA-A02:01
    2  INKFFFQQQ         0.046        30406                         A2 HLA-A02:01
    3  NKFFFQQQQ         0.050        29197                         A2 HLA-A02:01
    --------------------------------------------------------------------------------------------------
    """
    check_stdout_error(stdout, "NetMHC-3")
    return parse_stdout(
        stdout=stdout,
        prediction_method_name=prediction_method_name,
        sequence_key_mapping=sequence_key_mapping,
        allele_normalizer=allele_normalizer,
        key_index=4,
        offset_index=0,
        peptide_index=1,
        allele_index=5,
        score_index=2,
        ic50_index=3,
        rank_index=None,
        ignored_value_indices={"WB": 4, "SB": 4})

def parse_netmhc4_stdout(
        stdout,
        prediction_method_name="netmhc4",
        sequence_key_mapping=None,
        allele_normalizer=normalize_allele_name_or_raw):
    """
    # Peptide length 9
    # Rank Threshold for Strong binding peptides   0.500
    # Rank Threshold for Weak binding peptides   2.000
    -----------------------------------------------------------------------------------
      pos          HLA      peptide         Core Offset  I_pos  I_len  D_pos  D_len        iCore        Identity 1-log50k(aff) Affinity(nM)    %Rank  BindLevel
    -----------------------------------------------------------------------------------
        0    HLA-A0201    TMDKSELVQ    TMDKSELVQ      0      0      0      0      0    TMDKSELVQ 143B_BOVIN_P293         0.051     28676.59    43.00
        1    HLA-A0201    MDKSELVQK    MDKSELVQK      0      0      0      0      0    MDKSELVQK 143B_BOVIN_P293         0.030     36155.15    70.00
        2    HLA-A0201    DKSELVQKA    DKSELVQKA      0      0      0      0      0    DKSELVQKA 143B_BOVIN_P293         0.030     36188.42    70.00
        3    HLA-A0201    KSELVQKAK    KSELVQKAK      0      0      0      0      0    KSELVQKAK 143B_BOVIN_P293         0.032     35203.22    65.00
        4    HLA-A0201    SELVQKAKL    SELVQKAKL      0      0      0      0      0    SELVQKAKL 143B_BOVIN_P293         0.031     35670.99    65.00
        5    HLA-A0201    ELVQKAKLA    ELVQKAKLA      0      0      0      0      0    ELVQKAKLA 143B_BOVIN_P293         0.080     21113.07    29.00
        6    HLA-A0201    LVQKAKLAE    LVQKAKLAE      0      0      0      0      0    LVQKAKLAE 143B_BOVIN_P293         0.027     37257.56    75.00
        7    HLA-A0201    VQKAKLAEQ    VQKAKLAEQ      0      0      0      0      0    VQKAKLAEQ 143B_BOVIN_P293         0.040     32404.62    55.00
      219    HLA-A0201    QLLRDNLTL    QLLRDNLTL      0      0      0      0      0    QLLRDNLTL 143B_BOVIN_P293         0.527       167.10     1.50 <= WB
    -----------------------------------------------------------------------------------
    """
    check_stdout_error(stdout, "NetMHC-4")
    return parse_stdout(
        stdout=stdout,
        prediction_method_name=prediction_method_name,
        sequence_key_mapping=sequence_key_mapping,
        allele_normalizer=allele_normalizer,
        key_index=10,
        offset_index=0,
        peptide_index=2,
        allele_index=1,
        ic50_index=12,
        rank_index=13,
        score_index=11)

def parse_netmhcpan28_stdout(
        stdout,
        prediction_method_name="netmhcpan",
        sequence_key_mapping=None,
        allele_normalizer=normalize_allele_name_or_raw):
    """
    # Affinity Threshold for Strong binding peptides  50.000',
    # Affinity Threshold for Weak binding peptides 500.000',
    # Rank Threshold for Strong binding peptides   0.500',
    # Rank Threshold for Weak binding peptides   2.000',
    ----------------------------------------------------------------------------
    pos  HLA  peptide  Identity 1-log50k(aff) Affinity(nM)    %Rank  BindLevel
    ----------------------------------------------------------------------------
      0  HLA-A*02:03    QQQQQYFPE   id0         0.024     38534.25   50.00
      1  HLA-A*02:03    QQQQYFPEI   id0         0.278      2461.53   15.00
      2  HLA-A*02:03    QQQYFPEIT   id0         0.078     21511.53   50.00
      3  HLA-A*02:03    QQYFPEITH   id0         0.041     32176.84   50.00
      4  HLA-A*02:03    QYFPEITHI   id0         0.085     19847.09   32.00
      5  HLA-A*02:03    YFPEITHII   id0         0.231      4123.85   15.00
      6  HLA-A*02:03    FPEITHIII   id0         0.060     26134.28   50.00
      7  HLA-A*02:03    PEITHIIIA   id0         0.034     34524.63   50.00
      8  HLA-A*02:03    EITHIIIAS   id0         0.076     21974.48   50.00
      9  HLA-A*02:03    ITHIIIASS   id0         0.170      7934.26   32.00
     10  HLA-A*02:03    THIIIASSS   id0         0.040     32361.18   50.00
     11  HLA-A*02:03    HIIIASSSL   id0         0.515       189.74    4.00 <= WB
    """
    check_stdout_error(stdout, "NetMHCpan-2.8")
    check_stdout_error(stdout, "NetMHCcons")
    return parse_stdout(
        stdout=stdout,
        prediction_method_name=prediction_method_name,
        sequence_key_mapping=sequence_key_mapping,
        allele_normalizer=allele_normalizer,
        key_index=3,
        offset_index=0,
        peptide_index=2,
        allele_index=1,
        ic50_index=5,
        rank_index=6,
        score_index=4)

def parse_netmhcpan3_stdout(
        stdout,
        prediction_method_name="netmhcpan",
        sequence_key_mapping=None,
        allele_normalizer=normalize_allele_name_or_raw):
    """
    # Rank Threshold for Strong binding peptides   0.500
    # Rank Threshold for Weak binding peptides   2.000
    -----------------------------------------------------------------------------------
    Pos          HLA         Peptide       Core Of Gp Gl Ip Il        Icore        Identity   Score Aff(nM)   %Rank  BindLevel
    -----------------------------------------------------------------------------------
    1  HLA-B*18:01        MFCQLAKT  MFCQLAKT-  0  0  0  8  1     MFCQLAKT     sequence0_0 0.02864 36676.0   45.00
    2  HLA-B*18:01        FCQLAKTY  F-CQLAKTY  0  0  0  1  1     FCQLAKTY     sequence0_0 0.07993 21056.5   13.00
    """

    check_stdout_error(stdout, "NetMHCpan-3")
    # the offset specified in "pos" (at index 0) is 1-based instead of 0-based. we adjust it to be
    # 0-based, as in all the other netmhc predictors supported by this library.
    transforms = {
        0: lambda x: int(x) - 1,
    }
    return parse_stdout(
        stdout=stdout,
        prediction_method_name=prediction_method_name,
        sequence_key_mapping=sequence_key_mapping,
        allele_normalizer=allele_normalizer,
        key_index=10,
        offset_index=0,
        peptide_index=2,
        allele_index=1,
        ic50_index=12,
        rank_index=13,
        score_index=11,
        transforms=transforms)


def parse_netmhcpan4_stdout(
        stdout,
        prediction_method_name="netmhcpan",
        sequence_key_mapping=None,
        mode="binding_affinity",
        allele_normalizer=normalize_allele_name_or_raw):
    """
    # NetMHCpan version 4.0

    # Tmpdir made /var/folders/jc/fyrvcrcs3sb8g4mkdg6nl_t80000gp/T//netMHCpanuH3SvY
    # Input is in PEPTIDE format

    # Make binding affinity predictions

    HLA-A02:01 : Distance to training data  0.000 (using nearest neighbor HLA-A02:01)

    # Rank Threshold for Strong binding peptides   0.500
    # Rank Threshold for Weak binding peptides   2.000
    -----------------------------------------------------------------------------------
      Pos          HLA         Peptide       Core Of Gp Gl Ip Il        Icore        Identity     Score Aff(nM)   %Rank  BindLevel
    -----------------------------------------------------------------------------------
        1  HLA-A*02:01        SIINFEKL  SIINF-EKL  0  0  0  5  1     SIINFEKL         PEPLIST 0.1141340 14543.1 18.9860
    -----------------------------------------------------------------------------------

    Protein PEPLIST. Allele HLA-A*02:01. Number of high binders 0. Number of weak binders 0. Number of peptides 1
    """

    check_stdout_error(stdout, "NetMHCpan-4")
    validate_netmhcpan_mode(_find_header_fields(stdout), mode)
    # the offset specified in "pos" (at index 0) is 1-based instead of 0-based. we adjust it to be
    # 0-based, as in all the other netmhc predictors supported by this library.
    transforms = {
        0: lambda x: int(x) - 1,
    }
    return parse_stdout(
        stdout=stdout,
        prediction_method_name=prediction_method_name,
        sequence_key_mapping=sequence_key_mapping,
        allele_normalizer=allele_normalizer,
        key_index=10,
        offset_index=0,
        peptide_index=2,
        allele_index=1,
        score_index=11,
        ic50_index=None if mode == "elution_score" else 12,
        rank_index=12 if mode == "elution_score" else 13,
        transforms=transforms)

def parse_netmhcpan41_stdout(
        stdout,
        prediction_method_name="netmhcpan",
        sequence_key_mapping=None,
        mode="binding_affinity",
        allele_normalizer=normalize_allele_name_or_raw):
    """
	NetMHCpan version 4.1b
	# Rank Threshold for Strong binding peptides   0.500
	# Rank Threshold for Weak binding peptides   2.000
	---------------------------------------------------------------------------------------------------------------------------
	 Pos         MHC        Peptide      Core Of Gp Gl Ip Il        Icore        Identity  Score_EL %Rank_EL Score_BA %Rank_BA  Aff(nM) BindLevel
	---------------------------------------------------------------------------------------------------------------------------
	   1 HLA-A*03:01    GKSGGGRCGGG GKSGGGRGG  0  7  2  0  0  GKSGGGRCGGG            seq1 0.0000000  100.000 0.009240   95.346 45243.03
	---------------------------------------------------------------------------------------------------------------------------

	Protein seq1. Allele HLA-A*03:01. Number of high binders 0. Number of weak binders 0. Number of peptides 1

	-----------------------------------------------------------------------------------
    """

    check_stdout_error(stdout, "NetMHCpan-4.1")
    validate_netmhcpan_mode(_find_header_fields(stdout), mode)
    # the offset specified in "pos" (at index 0) is 1-based instead of 0-based. we adjust it to be
    # 0-based, as in all the other netmhc predictors supported by this library.
    transforms = {
        0: lambda x: int(x) - 1,
    }
    return parse_stdout(
        stdout=stdout,
        prediction_method_name=prediction_method_name,
        sequence_key_mapping=sequence_key_mapping,
        allele_normalizer=allele_normalizer,
        key_index=10,
        offset_index=0,
        peptide_index=2,
        allele_index=1,
        score_index=11 if mode == "elution_score" else 13,
        ic50_index=None if mode == "elution_score" else 15,
        rank_index=12 if mode == "elution_score" else 14,
        transforms=transforms)


def _find_header_fields(stdout):
    """
    Find the header line in NetMHCpan stdout and return its whitespace-split
    fields. The header is the first non-dash, non-empty line that follows a
    line of dashes and contains known column names.
    """
    prev_was_dash = False
    for line in stdout.split("\n"):
        stripped = line.strip()
        if stripped.startswith("---"):
            prev_was_dash = True
            continue
        if prev_was_dash and stripped:
            fields = stripped.split()
            if any(f.lower() in ('pos', 'hla', 'mhc') for f in fields):
                return fields
            prev_was_dash = False
    return None


def netmhcpan_version_from_banner(text):
    """Read an explicit software version from a DTU version file or banner."""
    match = re.search(r"^\s*#?\s*NetMHCpan\s+version\s+(\d+\.\d+[\w.-]*)", text, re.I | re.M)
    return match.group(1) if match else ""


def _detect_netmhcpan_version_label(stdout, header_fields):
    """
    Best-effort detection of NetMHCpan version for logging.
    Checks for an explicit version string first, then infers from header
    column names.
    """
    version = netmhcpan_version_from_banner(stdout)
    if version:
        return "NetMHCpan %s" % version

    field_set = set(header_fields)
    if 'Score_EL' in field_set:
        return "NetMHCpan 4.1"
    if '1-log50k(aff)' in field_set and 'Core' not in field_set:
        return "NetMHCpan 2.8"
    if 'Core' in field_set and 'Aff(nM)' in field_set:
        return "NetMHCpan 3.x/4.x (binding affinity mode)"
    if 'Core' in field_set:
        return "NetMHCpan 4.x (elution score mode)"
    return "NetMHCpan (unknown version)"


def _try_float(value):
    """Convert *value* to float, returning NaN for non-numeric strings like 'NA'."""
    try:
        return float(value)
    except (ValueError, TypeError):
        return float('nan')


def _safe_float(fields, index):
    """Extract a float from fields at index, or None if index is None."""
    if index is None:
        return None
    return float(fields[index])


def _affinity_score(ic50, raw_score):
    """Compute a higher-is-better score from IC50 or raw log score.

    If IC50 is strictly positive and finite, compute 1 - log(IC50)/log(50000).
    Otherwise fall back to raw_score (already higher-is-better for NetMHC tools).
    """
    if valid_affinity(ic50):
        return 1.0 - (np.log(ic50) / np.log(50000))
    if raw_score is not None and np.isfinite(raw_score):
        return raw_score
    return 0.0


def validate_netmhcpan_mode(header_fields, mode):
    """Reject unknown modes and missing measurements before interpreting rows."""
    if mode is None:
        return
    if mode not in ("binding_affinity", "elution_score"):
        raise ValueError(f"Unknown NetMHCpan mode {mode!r}")
    fields = set(header_fields or ())
    affinity = bool({"Aff(nM)", "Affinity(nM)"} & fields)
    presentation = "Score_EL" in fields or ("Score" in fields and not affinity)
    if not (affinity if mode == "binding_affinity" else presentation):
        raise ValueError(f"NetMHCpan output lacks requested {mode} columns")


def _parse_netmhcpan_rows(
        stdout,
        predictor_name="netMHCpan",
        predictor_version="",
        sequence_key_mapping=None,
        allele_normalizer=normalize_allele_name_or_raw,
        *,
        mode=None):
    """Parse NetMHCpan stdout into one tuple of Prediction(s) per data row."""
    check_stdout_error(stdout, "NetMHCpan")

    header_fields = _find_header_fields(stdout)
    if header_fields is None:
        raise ValueError(
            "Could not find header line in NetMHCpan output. "
            "Expected a header row between lines of dashes.")

    validate_netmhcpan_mode(header_fields, mode)
    field_index = {name: i for i, name in enumerate(header_fields)}

    version_label = _detect_netmhcpan_version_label(stdout, header_fields)
    logger.info("Detected %s output format", version_label)

    software_version = netmhcpan_version_from_banner(stdout)
    if not predictor_version:
        predictor_version = software_version

    # --- locate columns from header ---

    offset_index = field_index.get('Pos', field_index.get('pos'))
    if offset_index is None:
        raise ValueError("No position column in header: %s" % header_fields)

    allele_index = field_index.get('HLA', field_index.get('MHC'))
    if allele_index is None:
        raise ValueError("No allele column in header: %s" % header_fields)

    peptide_index = field_index.get('Peptide', field_index.get('peptide'))
    if peptide_index is None:
        raise ValueError("No peptide column in header: %s" % header_fields)

    key_index = field_index.get('Identity')
    if key_index is None:
        raise ValueError("No Identity column in header: %s" % header_fields)

    has_core = 'Core' in field_index
    offset_is_one_based = has_core

    # Detect which column groups are available
    has_el = 'Score_EL' in field_index
    has_ba_separate = 'Score_BA' in field_index
    has_log_score = '1-log50k(aff)' in field_index
    has_plain_score = 'Score' in field_index

    # --- parse data rows ---

    def make_pred(kind, score, peptide, allele, key, offset, value=None, percentile_rank=None):
        return Prediction(
            kind=kind,
            score=score,
            value=value,
            percentile_rank=percentile_rank,
            peptide=peptide,
            allele=allele,
            source_sequence_name=key,
            offset=offset,
            predictor_name=predictor_name,
            predictor_version=predictor_version,
            software_version=software_version,
            model_name="netmhcpan",
        )

    rows = []
    for fields in split_stdout_lines(stdout):
        # Optional trailing bind-level tokens (<=, WB, SB) may appear
        # after the last numeric column; they are harmless because the
        # header-driven indices never reach them.

        offset = int(fields[offset_index])
        if offset_is_one_based:
            offset -= 1

        peptide = str(fields[peptide_index])
        allele = allele_normalizer(str(fields[allele_index]))

        key = resolve_sequence_key(str(fields[key_index]), sequence_key_mapping)

        if has_el and has_ba_separate:
            # NetMHCpan 4.1: emit BOTH affinity and presentation Preds
            el_score = _safe_float(fields, field_index.get('Score_EL'))
            el_rank = _safe_float(fields, field_index.get('%Rank_EL'))
            ba_score = _safe_float(fields, field_index.get('Score_BA'))
            ba_rank = _safe_float(fields, field_index.get('%Rank_BA'))
            ic50 = _safe_float(fields, field_index.get('Aff(nM)'))

            rows.append((
                make_pred(
                    kind=Kind.pMHC_affinity,
                    score=_affinity_score(ic50, ba_score),
                    peptide=peptide,
                    allele=allele,
                    key=key,
                    offset=offset,
                    value=ic50,
                    percentile_rank=ba_rank),
                make_pred(
                    kind=Kind.pMHC_presentation,
                    score=el_score if el_score is not None else 0.0,
                    peptide=peptide,
                    allele=allele,
                    key=key,
                    offset=offset,
                    percentile_rank=el_rank),
            ))

        elif has_el and not has_ba_separate:
            # NetMHCpan 4.1 EL-only (no -BA flag) or 4.0 EL mode
            el_score = _safe_float(fields, field_index.get('Score_EL', field_index.get('Score')))
            el_rank = _safe_float(fields, field_index.get('%Rank_EL', field_index.get('%Rank')))
            rows.append((make_pred(
                kind=Kind.pMHC_presentation,
                score=el_score if el_score is not None else 0.0,
                peptide=peptide,
                allele=allele,
                key=key,
                offset=offset,
                percentile_rank=el_rank),))

        elif has_log_score:
            # NetMHCpan 2.8: 1-log50k(aff), Affinity(nM), %Rank
            raw_score = _safe_float(fields, field_index['1-log50k(aff)'])
            ic50 = _safe_float(fields, field_index.get('Affinity(nM)'))
            rank = _safe_float(fields, field_index.get('%Rank'))
            rows.append((make_pred(
                kind=Kind.pMHC_affinity,
                score=_affinity_score(ic50, raw_score),
                peptide=peptide,
                allele=allele,
                key=key,
                offset=offset,
                value=ic50,
                percentile_rank=rank),))

        elif has_plain_score:
            # NetMHCpan 3.0 or 4.0 BA mode: Score, Aff(nM), %Rank
            raw_score = _safe_float(fields, field_index['Score'])
            ic50 = _safe_float(fields, field_index.get('Aff(nM)'))
            rank = _safe_float(fields, field_index.get('%Rank'))

            if ic50 is not None:
                # BA mode — has affinity
                rows.append((make_pred(
                    kind=Kind.pMHC_affinity,
                    score=_affinity_score(ic50, raw_score),
                    peptide=peptide,
                    allele=allele,
                    key=key,
                    offset=offset,
                    value=ic50,
                    percentile_rank=rank),))
            else:
                # 4.0 EL mode — Score and %Rank only, no Aff(nM)
                rows.append((make_pred(
                    kind=Kind.pMHC_presentation,
                    score=raw_score if raw_score is not None else 0.0,
                    peptide=peptide,
                    allele=allele,
                    key=key,
                    offset=offset,
                    percentile_rank=rank),))
        else:
            raise ValueError(
                "Could not determine score columns from header: %s" % header_fields)

    return rows


def parse_netmhcpan_to_preds(
        stdout,
        predictor_name="netMHCpan",
        predictor_version="",
        sequence_key_mapping=None,
        allele_normalizer=normalize_allele_name_or_raw,
        *,
        mode=None):
    """
    Auto-detecting parser for NetMHCpan output. Returns list[Prediction].

    Reads the header line between dash separators to determine column
    positions. Supports NetMHCpan 2.8, 3.0, 4.0, and 4.1.

    For NetMHCpan 4.1 (which has both EL and BA columns), emits both
    a pMHC_affinity Prediction and a pMHC_presentation Prediction per data row.

    Parameters
    ----------
    stdout : str

    predictor_name : str

    predictor_version : str
        If empty, auto-detected from stdout.

    sequence_key_mapping : dict or None

    mode : str, optional
        Require the indicated measurement but retain all available kinds.

    Returns
    -------
    list of Prediction
    """
    rows = _parse_netmhcpan_rows(
        stdout=stdout,
        predictor_name=predictor_name,
        predictor_version=predictor_version,
        sequence_key_mapping=sequence_key_mapping,
        allele_normalizer=allele_normalizer,
        mode=mode)
    return [pred for row_preds in rows for pred in row_preds]


def parse_netmhcpan_stdout(
        stdout,
        prediction_method_name="netmhcpan",
        sequence_key_mapping=None,
        mode=None,
        allele_normalizer=normalize_allele_name_or_raw):
    """
    Auto-detecting parser for NetMHCpan output. Returns list[BindingPrediction]
    for backward compatibility.

    For new code, use parse_netmhcpan_to_preds() instead.
    """
    rows = _parse_netmhcpan_rows(
        stdout=stdout,
        predictor_name=prediction_method_name,
        sequence_key_mapping=sequence_key_mapping,
        allele_normalizer=allele_normalizer,
        mode=mode)

    # For compat, pick one Prediction per data row based on mode without
    # collapsing distinct rows that share (peptide, allele, offset, source).
    if mode == "elution_score":
        keep_kind = Kind.pMHC_presentation
    else:
        keep_kind = Kind.pMHC_affinity

    results = []
    for row_preds in rows:
        preferred = [p for p in row_preds if p.kind == keep_kind]
        if mode is not None and not preferred:
            raise ValueError(f"NetMHCpan row lacks requested {mode} measurement")
        chosen = preferred[0] if preferred else row_preds[0]
        results.append(BindingPrediction.from_pred(chosen))

    return results


def parse_netmhccons_stdout(
        stdout,
        prediction_method_name="netmhccons",
        sequence_key_mapping=None,
        allele_normalizer=normalize_allele_name_or_raw):
    """
    # Affinity Threshold for Strong binding peptides  50.000',
    # Affinity Threshold for Weak binding peptides 500.000',
    # Rank Threshold for Strong binding peptides   0.500',
    # Rank Threshold for Weak binding peptides   2.000',
    ----------------------------------------------------------------------------
    pos  HLA  peptide  Identity 1-log50k(aff) Affinity(nM)    %Rank  BindLevel
    ----------------------------------------------------------------------------
      0  HLA-A*02:03    QQQQQYFPE   id0         0.024     38534.25   50.00
      1  HLA-A*02:03    QQQQYFPEI   id0         0.278      2461.53   15.00
      2  HLA-A*02:03    QQQYFPEIT   id0         0.078     21511.53   50.00
      3  HLA-A*02:03    QQYFPEITH   id0         0.041     32176.84   50.00
      4  HLA-A*02:03    QYFPEITHI   id0         0.085     19847.09   32.00
      5  HLA-A*02:03    YFPEITHII   id0         0.231      4123.85   15.00
      6  HLA-A*02:03    FPEITHIII   id0         0.060     26134.28   50.00
      7  HLA-A*02:03    PEITHIIIA   id0         0.034     34524.63   50.00
      8  HLA-A*02:03    EITHIIIAS   id0         0.076     21974.48   50.00
      9  HLA-A*02:03    ITHIIIASS   id0         0.170      7934.26   32.00
     10  HLA-A*02:03    THIIIASSS   id0         0.040     32361.18   50.00
     11  HLA-A*02:03    HIIIASSSL   id0         0.515       189.74    4.00 <= WB
    """
    check_stdout_error(stdout, "NetMHCcons")
    return parse_stdout(
        stdout=stdout,
        prediction_method_name=prediction_method_name,
        sequence_key_mapping=sequence_key_mapping,
        allele_normalizer=allele_normalizer,
        key_index=3,
        offset_index=0,
        peptide_index=2,
        allele_index=1,
        ic50_index=5,
        rank_index=6,
        score_index=4)

def parse_netmhciipan_stdout(
        stdout,
        prediction_method_name="netmhciipan",
        sequence_key_mapping=None,
        allele_normalizer=normalize_allele_name_or_raw):
    """
    # Threshold for Strong binding peptides (IC50)	50.000 nM
    # Threshold for Weak binding peptides (IC50)	500.000 nM

    # Threshold for Strong binding peptides (%Rank)	0.5%
    # Threshold for Weak binding peptides (%Rank)	2%

    # Allele: DRB1_0301
    --------------------------------------------------------------------------------------------------------------------------------------------
       Seq          Allele              Peptide    Identity  Pos      Core  Core_Rel 1-log50k(aff)  Affinity(nM)  %Rank Exp_Bind  BindingLevel
    --------------------------------------------------------------------------------------------------------------------------------------------
         0         DRB1_0301      AGFKGEQGPKGEPG    Sequence    2    FKGEQGPKG 0.810         0.080      21036.68  50.00   9.999
         1         DRB1_0301     GELIGTLNAAKVPAD    Sequence    2    LIGTLNAAK 0.650         0.340       1268.50  32.00   9.999
         2         DRB1_0301    PEVIPMFSALSEGATP    Sequence    5    MFSALSEGA 0.385         0.180       7161.16  50.00   9.999
         3         DRB1_0301       PKYVKQNTLKLAT    Sequence    2    YVKQNTLKL 0.575         0.442        418.70   6.00   9.999   <=WB
         4         DRB1_0301     VGSDWRFLRGYHQYA    Sequence    0    VGSDWRFLR 0.575         0.466        322.07  10.00   9.999   <=WB
         5         DRB1_0301         XFVKQNAAALX    Sequence    2    VKQNAAALX 0.500         0.262       2939.20  15.00   9.999
         6         DRB1_0301     AAYSDQATPLLLSPR    Sequence    1    AYSDQATPL 0.395         0.291       2152.21  50.00   9.999
         7         DRB1_0301     PVSKMRMATPLLMQA    Sequence    4    MRMATPLLM 0.890         0.770         12.00   0.01   9.999   <=SB
         8         DRB1_0301        AYMRADAAAGGA    Sequence    2    MRADAAAGG 0.835         0.303       1887.87  15.00   9.999
         9         DRB1_0301       PKYVKQNTLKLAT    Sequence    2    YVKQNTLKL 0.575         0.442        418.70   6.00   9.999   <=WB
        10         DRB1_0301     ENPVVHFFKNIVTPR    Sequence    6    FFKNIVTPR 0.425         0.357       1049.04  32.00   9.999
    """
    check_stdout_error(stdout, "NetMHCIIpan")
    return parse_stdout(
        stdout=stdout,
        prediction_method_name=prediction_method_name,
        sequence_key_mapping=sequence_key_mapping,
        allele_normalizer=allele_normalizer,
        key_index=3,
        offset_index=0,
        peptide_index=2,
        allele_index=1,
        ic50_index=8,
        rank_index=9,
        score_index=7)

def parse_netmhciipan4_stdout(
        stdout,
        prediction_method_name="netmhciipan",
        sequence_key_mapping=None,
        mode="elution_score",
        allele_normalizer=normalize_allele_name_or_raw):
    """
    # Threshold for Strong binding peptides (%Rank) 2%
    # Threshold for Weak binding peptides (%Rank)   10%

    # Allele: DRB1_0101
    --------------------------------------------------------------------------------------------------------------------------------------------
     Pos           MHC              Peptide   Of        Core  Core_Rel        Identity      Score_EL %Rank_EL Exp_Bind      Score_BA  Affinity(nM) %Rank_BA  BindLevel
    --------------------------------------------------------------------------------------------------------------------------------------------
       1     DRB1_0101      PAPAPSWPLSSSVPS    4   PSWPLSSSV     0.327            test      0.000857    79.79       NA      0.327674       1442.91    54.35
       2     DRB1_0101      APAPSWPLSSSVPSQ    3   PSWPLSSSV     0.333            test      0.001268    71.87       NA      0.346949       1171.30    50.15
       3     DRB1_0101      PAPSWPLSSSVPSQK    4   WPLSSSVPS     0.713            test      0.002836    54.45       NA      0.412004        579.40    36.66
       4     DRB1_0101      APSWPLSSSVPSQKT    3   WPLSSSVPS     0.773            test      0.003677    49.14       NA      0.448939        388.53    29.75
       5     DRB1_0101      PSWPLSSSVPSQKTY    2   WPLSSSVPS     0.407            test      0.001602    66.79       NA      0.470979        306.09    25.98
       6     DRB1_0101      SWPLSSSVPSQKTYQ    3   LSSSVPSQK     0.633            test      0.001671    65.82       NA      0.476222        289.21    25.07
       7     DRB1_0101      WPLSSSVPSQKTYQG    3   SSSVPSQKT     0.553            test      0.001697    65.45       NA      0.447217        395.83    30.05


    """
    check_stdout_error(stdout, "NetMHCIIpan")

    if mode not in ["elution_score", "binding_affinity"]:
        raise ValueError("Mode is %s but must be one of: elution_score, binding affinity" % mode)

    # the offset specified in "pos" (at index 0) is 1-based instead of 0-based. we adjust it to be
    # 0-based, as in all the other netmhc predictors supported by this library.
    transforms = {
        0: lambda x: int(x) - 1,
    }

    # Strip optional BindLevel indicators (index 13 for v4.0 layout).
    ignored = {
        "<=SB": 13,
        "<=WB": 13,
        "<=": 13,
        "SB": 14,
        "WB": 14,
    }

    # we're running NetMHCIIpan 4 with -BA every time so both EL and BA are available, but only
    # return one of them depending on the input mode
    return parse_stdout(
        stdout=stdout,
        prediction_method_name=prediction_method_name,
        sequence_key_mapping=sequence_key_mapping,
        allele_normalizer=allele_normalizer,
        key_index=6,
        offset_index=0,
        peptide_index=2,
        allele_index=1,
        ic50_index=11 if mode == "binding_affinity" else None,
        rank_index=8 if mode == "elution_score" else 12,
        score_index=7 if mode == "elution_score" else 10,
        ignored_value_indices=ignored,
        transforms=transforms)

def parse_netmhcstabpan(
        stdout,
        prediction_method_name="netmhcstabpan",
        sequence_key_mapping=None,
        mode=None,
        allele_normalizer=normalize_allele_name_or_raw):
    """
    # NetMHCstabpan version 1.0

    # Input is in PEPTIDE format

    HLA-A02:01 : Distance to traning data  0.000 (using nearest neighbor HLA-A02:01)

    # Rank Threshold for Strong binding peptides   0.500
    # Rank Threshold for Weak binding peptides   2.000
    -----------------------------------------------------------------------------------------------------
     pos      HLA         peptide         Identity       Prediction     Thalf(h) %Rank_Stab BindLevel
    -----------------------------------------------------------------------------------------------------
        0  HLA-A*02:01   AAAAAAAAAA         PEPLIST      0.075       0.27      19.00
    -----------------------------------------------------------------------------------------------------

    Protein PEPLIST. Allele HLA-A*02:01. Number of high binders 0. Number of weak binders 0. Number of peptides 1

    -----------------------------------------------------------------------------------------------------
    """

    check_stdout_error(stdout, "NetMHCstabpan")

    # NetMHCstabpan already reports 0-based positions (0, 1, 2, ... in FASTA
    # mode and 0 in peptide mode), unlike NetMHCpan 3+/4+ which are 1-based.
    return parse_stdout(
        stdout=stdout,
        prediction_method_name=prediction_method_name,
        sequence_key_mapping=sequence_key_mapping,
        allele_normalizer=allele_normalizer,
        key_index=3,
        offset_index=0,
        peptide_index=2,
        allele_index=1,
        score_index=5,
        rank_index=6,
        # Thalf(h) is both the score and, once converted to a Prediction, the
        # `value` in hours -- see BindingPrediction.to_pred. It deliberately
        # does NOT go through ic50_index: `affinity` is documented as an IC50,
        # and a duration must not be written there.
    )

def parse_netmhciipan43_stdout(
        stdout,
        prediction_method_name="netmhciipan",
        sequence_key_mapping=None,
        mode="elution_score",
        allele_normalizer=normalize_allele_name_or_raw):
    """
    # Threshold for Strong binding peptides (%Rank)  1.00%
    # Threshold for Weak binding peptides (%Rank)    5.00%

    # DRB1_0101 : Distance to training data  0.000 (using nearest neighbor DRB1_0101)

    # Allele: DRB1_0101
    --------------------------------------------------------------------------------------------------------------------------------------------
     Pos               MHC              Peptide   Of        Core  Core_Rel Inverted        Identity      Score_EL %Rank_EL  Exp_Bind      Score_BA %Rank_BA  Affinity(nM)  BindLevel
    --------------------------------------------------------------------------------------------------------------------------------------------
       1         DRB1_0101        AAAGAEAGKATTE    1   AAGAEAGKA     0.740        0        Sequence      0.000143    72.70     0.000      0.086339    95.13      19645.62
       2         DRB1_0101      AALAAAAGVPPADKY    2   LAAAAGVPP     0.950        0        Sequence      0.030661    15.86     0.300      0.616438     7.87         63.44
       3         DRB1_0101         EKPGNRNPYENL    3   GNRNPYENL     0.680        0        Sequence      0.000000   100.00     0.670      0.030746    98.27      35850.53
       4         DRB1_0101      STWLLKPGAGIMIFD    2   WLLKPGAGI     0.420        0        Sequence      0.027506    16.58     0.000      0.708645     2.85         23.39
       5         DRB1_0101      KSVPLEMLLINLTTI    4   LEMLLINLT     0.980        0        Sequence      0.007346    26.97     0.560      0.662093     4.95         38.71
       6         DRB1_0101      KTKEDLFGKKNLIPS    5   LFGKKNLIP     0.560        0        Sequence      0.000144    72.62     0.670      0.298919    55.60       1969.51
       7         DRB1_0101      KIYHKCDNACIGSIR    2   YHKCDNACI     0.830        0        Sequence      0.003393    34.40     0.940      0.407849    34.13        606.04
       8         DRB1_0101      PCLFMRTVSHVILHG    3   FMRTVSHVI     0.960        0        Sequence      0.047565    13.05     0.345      0.664932     4.80         37.54
       9         DRB1_0101      GAATVAAGAATTAAG    4   VAAGAATTA     0.920        0        Sequence      0.164981     6.81     0.000      0.514261    17.98        191.63
  """
    check_stdout_error(stdout, "NetMHCIIpan")

    if mode not in ["elution_score", "binding_affinity"]:
        raise ValueError("Mode is %s but must be one of: elution_score, binding affinity" % mode)

    # NetMHCIIpan 4.3 introduced an extra "Inverted" column and swapped
    # "%Rank_BA"/"Affinity(nM)" order compared to 4.0.
    # Inspect the parsed table header (not banner comments or file paths) so
    # this parser stays tolerant across versions without false positives.
    header_fields = _find_header_fields(stdout)
    uses_v43_layout = bool(header_fields and "Inverted" in header_fields)

    if uses_v43_layout:
        key_index = 7
        el_score_index = 8
        el_rank_index = 9
        ba_score_index = 11
        ba_rank_index = 12
        ba_ic50_index = 13
        # BindLevel (e.g. "<=SB", "<=WB") is optional at index 14
        bind_level_index = 14
    else:
        key_index = 6
        el_score_index = 7
        el_rank_index = 8
        ba_score_index = 10
        ba_rank_index = 12
        ba_ic50_index = 11
        # BindLevel is optional at index 13
        bind_level_index = 13

    # the offset specified in "pos" (at index 0) is 1-based instead of 0-based. we adjust it to be
    # 0-based, as in all the other netmhc predictors supported by this library.
    transforms = {
        0: lambda x: int(x) - 1,
    }

    # Strip optional BindLevel indicators that only appear on some rows.
    # These are at the end of the line and may be one token ("<=SB") or
    # two ("<=", "SB") depending on the netMHCIIpan version.
    ignored = {
        "<=SB": bind_level_index,
        "<=WB": bind_level_index,
        "<=": bind_level_index,
        "SB": bind_level_index + 1,
        "WB": bind_level_index + 1,
    }

    # we're running NetMHCIIpan 4.3 with -BA every time so both EL and BA are available, but only
    # return one of them depending on the input mode
    return parse_stdout(
        stdout=stdout,
        prediction_method_name=prediction_method_name,
        sequence_key_mapping=sequence_key_mapping,
        allele_normalizer=allele_normalizer,
        key_index=key_index,
        offset_index=0,
        peptide_index=2,
        allele_index=1,
        ic50_index=ba_ic50_index if mode == "binding_affinity" else None,
        rank_index=el_rank_index if mode == "elution_score" else ba_rank_index,
        score_index=el_score_index if mode == "elution_score" else ba_score_index,
        ignored_value_indices=ignored,
        transforms=transforms)
