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
        One list of predictions per peptide or (peptide, context) input.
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
    context_index = indices.get("Context")
    results = {}
    for number, row in enumerate(table.itertuples(index=False, name=None), 1):
        peptide = row[indices["Peptide"]]
        if not isinstance(peptide, str) or not peptide:
            raise ValueError(f"{predictor_name} missing peptide in row {number}")
        context = row[context_index] if context_index is not None else None
        key = peptide
        n_flank = c_flank = ""
        if isinstance(context, str) and context:
            if len(context) != 12 or context[3:9] != peptide[:3] + peptide[-3:]:
                raise ValueError(f"{predictor_name} invalid context {context!r} for {peptide} in row {number}")
            key = (peptide, context)
            n_flank, c_flank = context[:3].lstrip("-"), context[-3:].rstrip("-")
        preds = []
        for allele, score_index, rank_index in fields:
            rank = parse_optional_score(row[rank_index])
            if rank is not None and not 0 <= rank <= 100:
                raise ValueError(
                    f"{predictor_name} invalid percentile rank {rank} in row "
                    f"{number} for {peptide} and {allele}")
            score = parse_optional_score(row[score_index])
            pred = Prediction(
                kind=kind, score=score, peptide=peptide, n_flank=n_flank, c_flank=c_flank,
                allele=allele, percentile_rank=rank, predictor_name=predictor_name,
                predictor_version=predictor_version, **identity)
            if key in results and results[key][len(preds)] != pred:
                raise ValueError(
                    f"{predictor_name} conflicting duplicate in row {number} "
                    f"for {peptide} and {allele}")
            preds.append(pred)
        results[key] = preds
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
        allele_normalizer=normalize_allele_name_or_raw,
        allele_override=None):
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

    allele_override : str, optional
        Canonical allele name substituted when the predictor outputs ``USER_DEF``
        (as happens with ``-hlaseq`` custom sequences).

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
        allele = _resolve_parsed_allele(
            fields[allele_index], allele_normalizer, allele_override)

        if score_index is None:
            score = None
        else:
            score = _try_float(fields[score_index])

        if rank_index is None:
            rank = None
        else:
            rank = _safe_rank(fields, rank_index)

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
            allele=allele,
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
        allele_normalizer=normalize_allele_name_or_raw,
        allele_override=None):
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
        allele_override=allele_override,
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
        allele_normalizer=normalize_allele_name_or_raw,
        allele_override=None):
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
        allele_override=allele_override,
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


def netmhciipan_version_from_banner(text):
    """Read an explicit software version from a NetMHCIIpan version file or banner."""
    match = re.search(r"^\s*#?\s*NetMHCIIpan\s+version\s+(\d+\.\d+[\w.-]*)", text, re.I | re.M)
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
    """Extract a float from fields at index, returning None if missing or 'NA'."""
    if index is None or index >= len(fields):
        return None
    raw = fields[index].strip()
    if not raw or raw.upper() == "NA":
        return None
    return float(raw)


def _safe_rank(fields, index):
    """Extract a percentile rank, returning None for missing, 'NA', or negative sentinels.

    NetMHCpan 4.2 and NetMHCIIpan 4.3 print ``NA`` for novel ``-hlaseq``
    alleles lacking precomputed threshold files; NetMHCpan 4.1 prints
    ``-99.900``, and NetMHCpan 4.0 omits the ``%Rank`` column altogether.
    """
    rank = _safe_float(fields, index)
    if rank is None or not math.isfinite(rank) or rank < 0:
        return None
    return rank


def _resolve_parsed_allele(raw_allele, allele_normalizer, allele_override=None):
    """Map ``USER_DEF`` to *allele_override* when given, else normalize *raw_allele*."""
    token = str(raw_allele).strip()
    if allele_override is not None and token.upper() == "USER_DEF":
        return allele_normalizer(allele_override)
    return allele_normalizer(token)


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


def parse_pan_columns(
        stdout, allele_normalizer, *, peptides, allele_indices, scores, seen, mhc_class):
    """Fill one file's slice of the modern pan score matrix in input order.

    Each native row contains both kinds when -BA is enabled. Keep printed
    scores and ranks at full precision, including uncalibrated missing ranks.
    """
    check_stdout_error(stdout, "NetMHCpan" if mhc_class == "I" else "NetMHCIIpan")
    header = _find_header_fields(stdout) or []
    names = ["Score_EL", "%Rank_EL"]
    if scores.shape[-1] == 5:
        names.extend(["Score_BA", "%Rank_BA", "Aff(nM)" if mhc_class == "I" else "Affinity(nM)"])
    if header[:3] != ["Pos", "MHC", "Peptide"] or not set(names).issubset(header):
        raise ValueError(f"Missing expected NetMHC columns in {header!r}")
    columns = [header.index(name) for name in names]
    last = max(columns)
    aliases = {}
    for fields in split_stdout_lines(stdout):
        index = int(fields[0]) - 1
        if (len(fields) <= last or not 0 <= index < len(peptides)
                or fields[2] != peptides[index]):
            raise ValueError(f"Unexpected NetMHC row at position {index + 1}: {fields[:3]}")
        name = fields[1]
        if name not in aliases:
            aliases[name] = allele_indices.get(allele_normalizer(name))
            if not aliases[name]:
                raise ValueError(f"Unexpected NetMHC allele {name!r}")
        values = [float(fields[columns[0]]), _safe_rank(fields, columns[1])]
        if len(columns) == 5:
            values.extend([float(fields[columns[2]]), _safe_rank(fields, columns[3]),
                           float(fields[columns[4]])])
            if not math.isfinite(values[2]) or not math.isfinite(values[4]) or values[4] <= 0:
                raise ValueError(f"Invalid NetMHC binding measurement at position {index + 1}")
        if not math.isfinite(values[0]):
            raise ValueError(f"Invalid NetMHC presentation score at position {index + 1}")
        for j in aliases[name]:
            if seen[index, j]:
                raise ValueError(f"Duplicate NetMHC position {index + 1} for {name}")
            scores[index, j] = values
            seen[index, j] = True
    read_version = netmhcpan_version_from_banner if mhc_class == "I" else netmhciipan_version_from_banner
    return read_version(stdout)


def _parse_netmhcpan_rows(
        stdout,
        predictor_name="netMHCpan",
        predictor_version="",
        sequence_key_mapping=None,
        allele_normalizer=normalize_allele_name_or_raw,
        allele_override=None,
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
        allele = _resolve_parsed_allele(
            fields[allele_index], allele_normalizer, allele_override)

        key = resolve_sequence_key(str(fields[key_index]), sequence_key_mapping)

        if has_el and has_ba_separate:
            # NetMHCpan 4.1: emit BOTH affinity and presentation Preds
            el_score = _safe_float(fields, field_index.get('Score_EL'))
            el_rank = _safe_rank(fields, field_index.get('%Rank_EL'))
            ba_score = _safe_float(fields, field_index.get('Score_BA'))
            ba_rank = _safe_rank(fields, field_index.get('%Rank_BA'))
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
            el_rank = _safe_rank(fields, field_index.get('%Rank_EL', field_index.get('%Rank')))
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
            rank = _safe_rank(fields, field_index.get('%Rank'))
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
            rank = _safe_rank(fields, field_index.get('%Rank'))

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
        allele_override=None,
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

    allele_override : str, optional
        Canonical allele name substituted when stdout reports ``USER_DEF``.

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
        allele_override=allele_override,
        mode=mode)
    return [pred for row_preds in rows for pred in row_preds]


def parse_netmhcpan_stdout(
        stdout,
        prediction_method_name="netmhcpan",
        sequence_key_mapping=None,
        mode=None,
        allele_normalizer=normalize_allele_name_or_raw,
        allele_override=None):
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
        allele_override=allele_override,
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
    """Read NetMHCIIpan 3.x affinity rows using the release's own column names."""
    rows = _parse_netmhciipan_rows(
        stdout=stdout,
        predictor_name=prediction_method_name,
        sequence_key_mapping=sequence_key_mapping,
        allele_normalizer=allele_normalizer,
        mode="binding_affinity")
    return _netmhciipan_rows_to_binding_predictions(rows, "binding_affinity")


def validate_netmhciipan_mode(header_fields, mode):
    """Reject unknown NetMHCIIpan modes and missing measurement columns."""
    if mode is None:
        return
    if mode not in ("binding_affinity", "elution_score"):
        raise ValueError(
            "Mode is %s but must be one of: elution_score, binding_affinity"
            % mode)
    fields = set(header_fields or ())
    affinity = bool({"Score_BA", "Affinity(nM)", "1-log50k(aff)"} & fields)
    presentation = "Score_EL" in fields
    if not (affinity if mode == "binding_affinity" else presentation):
        raise ValueError(f"NetMHCIIpan output lacks requested {mode} columns")


def _parse_netmhciipan_rows(
        stdout,
        predictor_name="netmhciipan",
        predictor_version="",
        sequence_key_mapping=None,
        allele_normalizer=normalize_allele_name_or_raw,
        allele_override=None,
        *,
        mode=None):
    """Parse NetMHCIIpan 3.x / 4.0 / 4.3 stdout into Prediction tuples per row."""
    check_stdout_error(stdout, "NetMHCIIpan")

    header_fields = _find_header_fields(stdout)
    if header_fields is None:
        raise ValueError(
            "Could not find header line in NetMHCIIpan output. "
            "Expected a header row between lines of dashes.")

    validate_netmhciipan_mode(header_fields, mode)
    field_index = {name: i for i, name in enumerate(header_fields)}

    software_version = netmhciipan_version_from_banner(stdout)
    if not predictor_version:
        predictor_version = software_version

    # 3.x uses Pos for the core. The peptide position is zero-based
    # pos in 3.0, zero-based Seq in 3.1 and one-based Seq in 3.2.
    if "pos" in field_index:
        offset_index = field_index["pos"]
        offset_is_one_based = False
    elif "Seq" in field_index:
        offset_index = field_index["Seq"]
        offset_is_one_based = (software_version or predictor_version).startswith("3.2")
    elif "Pos" in field_index:
        offset_index = field_index["Pos"]
        offset_is_one_based = True
    else:
        raise ValueError("No position column in NetMHCIIpan header: %s" % header_fields)

    allele_index = field_index.get("MHC", field_index.get("Allele"))
    if allele_index is None:
        raise ValueError("No allele column in NetMHCIIpan header: %s" % header_fields)

    peptide_index = field_index.get("Peptide", field_index.get("peptide"))
    if peptide_index is None:
        raise ValueError("No peptide column in NetMHCIIpan header: %s" % header_fields)

    key_index = field_index.get("Identity")
    if key_index is None:
        raise ValueError("No Identity column in NetMHCIIpan header: %s" % header_fields)

    has_el = "Score_EL" in field_index
    has_ba = "Score_BA" in field_index or "Affinity(nM)" in field_index
    has_log_score = "1-log50k(aff)" in field_index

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
            model_name="netmhciipan",
        )

    rows = []
    for fields in split_stdout_lines(stdout):
        offset = int(fields[offset_index])
        if offset_is_one_based:
            offset -= 1

        peptide = str(fields[peptide_index])
        allele = _resolve_parsed_allele(
            fields[allele_index], allele_normalizer, allele_override)
        key = resolve_sequence_key(str(fields[key_index]), sequence_key_mapping)

        if has_el and has_ba:
            el_score = _safe_float(fields, field_index.get("Score_EL"))
            el_rank = _safe_rank(fields, field_index.get("%Rank_EL"))
            ba_score = _safe_float(fields, field_index.get("Score_BA"))
            ba_rank = _safe_rank(fields, field_index.get("%Rank_BA"))
            ic50 = _safe_float(fields, field_index.get("Affinity(nM)"))
            aff_score = (
                ba_score
                if ba_score is not None and np.isfinite(ba_score)
                else _affinity_score(ic50, ba_score)
            )
            rows.append((
                make_pred(
                    kind=Kind.pMHC_affinity,
                    score=aff_score,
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
        elif has_el:
            el_score = _safe_float(fields, field_index.get("Score_EL"))
            el_rank = _safe_rank(fields, field_index.get("%Rank_EL"))
            rows.append((make_pred(
                kind=Kind.pMHC_presentation,
                score=el_score if el_score is not None else 0.0,
                peptide=peptide,
                allele=allele,
                key=key,
                offset=offset,
                percentile_rank=el_rank),))
        elif has_log_score or has_ba:
            raw_score = _safe_float(
                fields, field_index.get("1-log50k(aff)", field_index.get("Score_BA")))
            ic50 = _safe_float(fields, field_index.get("Affinity(nM)"))
            rank = _safe_rank(
                fields, field_index.get("%Rank", field_index.get("%Rank_BA")))
            aff_score = (
                raw_score
                if raw_score is not None and np.isfinite(raw_score)
                else _affinity_score(ic50, raw_score)
            )
            rows.append((make_pred(
                kind=Kind.pMHC_affinity,
                score=aff_score,
                peptide=peptide,
                allele=allele,
                key=key,
                offset=offset,
                value=ic50,
                percentile_rank=rank),))
        else:
            raise ValueError(
                "Could not determine score columns from NetMHCIIpan header: %s"
                % header_fields)

    return rows


def parse_netmhciipan_to_preds(
        stdout,
        predictor_name="netmhciipan",
        predictor_version="",
        sequence_key_mapping=None,
        allele_normalizer=normalize_allele_name_or_raw,
        allele_override=None,
        *,
        mode=None):
    """Auto-detecting parser for NetMHCIIpan 3.x / 4.0 / 4.3 output.

    Reads the dash-delimited table header to locate columns across versions and
    modes. When ``-BA`` columns are present alongside ``Score_EL``, emits both
    a ``Kind.pMHC_affinity`` and a ``Kind.pMHC_presentation``
    :class:`~mhctools.Prediction` per data row.
    """
    rows = _parse_netmhciipan_rows(
        stdout=stdout,
        predictor_name=predictor_name,
        predictor_version=predictor_version,
        sequence_key_mapping=sequence_key_mapping,
        allele_normalizer=allele_normalizer,
        allele_override=allele_override,
        mode=mode)
    return [pred for row_preds in rows for pred in row_preds]


def _netmhciipan_rows_to_binding_predictions(rows, mode):
    keep_kind = (
        Kind.pMHC_presentation
        if mode == "elution_score"
        else Kind.pMHC_affinity
    )
    results = []
    for row_preds in rows:
        preferred = [p for p in row_preds if p.kind == keep_kind]
        if not preferred:
            raise ValueError(f"NetMHCIIpan row lacks requested {mode} measurement")
        results.append(BindingPrediction.from_pred(preferred[0]))
    return results


def parse_netmhciipan4_stdout(
        stdout,
        prediction_method_name="netmhciipan",
        sequence_key_mapping=None,
        mode="elution_score",
        allele_normalizer=normalize_allele_name_or_raw,
        allele_override=None):
    """Parse NetMHCIIpan 4.0 stdout into legacy ``BindingPrediction`` objects."""
    if mode not in ("elution_score", "binding_affinity"):
        raise ValueError(
            "Mode is %s but must be one of: elution_score, binding affinity" % mode)
    rows = _parse_netmhciipan_rows(
        stdout=stdout,
        predictor_name=prediction_method_name,
        sequence_key_mapping=sequence_key_mapping,
        allele_normalizer=allele_normalizer,
        allele_override=allele_override,
        mode=mode)
    return _netmhciipan_rows_to_binding_predictions(rows, mode)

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
        allele_normalizer=normalize_allele_name_or_raw,
        allele_override=None):
    """Parse NetMHCIIpan 4.3 (or 4.0) stdout into legacy ``BindingPrediction`` objects."""
    if mode not in ("elution_score", "binding_affinity"):
        raise ValueError(
            "Mode is %s but must be one of: elution_score, binding affinity" % mode)
    rows = _parse_netmhciipan_rows(
        stdout=stdout,
        predictor_name=prediction_method_name,
        sequence_key_mapping=sequence_key_mapping,
        allele_normalizer=allele_normalizer,
        allele_override=allele_override,
        mode=mode)
    return _netmhciipan_rows_to_binding_predictions(rows, mode)
