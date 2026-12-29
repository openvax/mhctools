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

"""Optional ``mhcseqs`` integration for uncataloged NetMHCpan / NetMHCIIpan alleles.

When a requested allele is absent from a predictor's built-in ``-listMHC`` /
``-list`` catalog (e.g. canine ``DLA-64*001:01``, feline ``FLA-E*003:01``,
cynomolgus ``Mafa-A1*001:01``, or rat ``Rano-A1*a``), this module resolves its
34-residue NetMHCpan/NetMHCIIpan pseudosequence and mature binding-groove
sequence from an installed :mod:`mhcseqs` catalog.

Two execution strategies are supported:

1. **Threshold-backed synonym** (``-hlapseudo`` + ``-allname`` for NetMHCpan,
   ``-hlapseudo`` for NetMHCIIpan): when ``<34aa>.thr.el`` (and ``.thr.ba`` in
   binding-affinity mode) already exists in the installed tool's threshold
   directory, the allele runs in fast batched mode with full native ``%Rank``.
2. **Novel pseudosequence** (``-hlaseq`` / ``-hlaseqA``): when no precomputed
   threshold file exists, the mature sequence is supplied via FASTA and
   ``USER_DEF`` rows are mapped back to the requested canonical allele.
"""

from __future__ import annotations

from dataclasses import dataclass
import importlib
import logging
import os
from pathlib import Path
import re
import shutil

logger = logging.getLogger(__name__)

STANDARD_AMINO_ACIDS = frozenset("ACDEFGHIKLMNPQRSTVWY")
NETMHCPAN_PSEUDOSEQ_LENGTH = 34
NETMHCIIPAN_PSEUDOSEQ_LENGTH = 34
MHCSEQS_CLI_PREFIX = "mhcseqs:"
MHCSEQS_HLAPSEUDO_PREFIX = "mhcseqs:hlapseudo:"
MHCSEQS_HLASEQ_PREFIX = "mhcseqs:hlaseq:"
ALLOWED_CLASS1_GROOVE_STATUSES = frozenset({"ok", "inferred_from_alpha3", "", None})
ALLOWED_CLASS2_GROOVE_STATUSES = frozenset({"ok", "beta1_only_fallback", "alpha1_only", "", None})

_THRFMT_HEADER_RE = re.compile(
    r"^#\s*\[-thrfmt\s+filename\]\s+(\S+)",
    re.MULTILINE,
)
_ALLNAME_HEADER_RE = re.compile(
    r"^#\s*\[-allname\s+filename\]\s+(.+?)\s+File with print names for alleles\s*$",
    re.MULTILINE,
)
_ALLNAME_HEADER_FALLBACK_RE = re.compile(
    r"^#\s*\[-allname\s+filename\]\s+(\S+)",
    re.MULTILINE,
)

_UNSET = object()
_cached_catalog = _UNSET
_cached_mhcseqs_module = _UNSET


@dataclass(frozen=True)
class ResolvedMhcseqsAllele:
    """Validated ``mhcseqs`` sequence bundle for an uncataloged MHC allele."""

    allele: str
    mhc_class: str
    pseudosequence: str
    mature_sequence: str
    alpha_sequence: str | None = None
    source_allele: str = ""
    source: str = ""


def clear_mhcseqs_catalog_cache() -> None:
    """Reset the cached ``mhcseqs`` module and catalog handle."""
    global _cached_catalog, _cached_mhcseqs_module
    _cached_catalog = _UNSET
    _cached_mhcseqs_module = _UNSET


def load_mhcseqs_catalog():
    """Return ``(mhcseqs_module, catalog)`` if ``mhcseqs`` is installed and ready.

    Returns ``(None, None)`` when ``mhcseqs`` is not installed or its sequence
    catalog has not been downloaded/built yet.
    """
    global _cached_catalog, _cached_mhcseqs_module
    if _cached_catalog is not _UNSET and _cached_mhcseqs_module is not _UNSET:
        return _cached_mhcseqs_module, _cached_catalog
    try:
        mhcseqs = importlib.import_module("mhcseqs")
    except ImportError:
        _cached_mhcseqs_module = None
        _cached_catalog = None
        return None, None
    try:
        catalog = mhcseqs.load_catalog()
    except Exception as exc:
        logger.debug("mhcseqs is installed but catalog could not be loaded: %s", exc)
        _cached_mhcseqs_module = mhcseqs
        _cached_catalog = None
        return mhcseqs, None
    _cached_mhcseqs_module = mhcseqs
    _cached_catalog = catalog
    return mhcseqs, catalog


def pseudoseq_spec_name(mhcseqs_mod, tool: str):
    """Select the NetMHCpan / NetMHCIIpan pseudosequence spec across mhcseqs versions."""
    baseline = getattr(mhcseqs_mod, "PseudoseqBaseline", None)
    if baseline is not None:
        attr = "NETMHCPAN" if tool == "netmhcpan" else "NETMHCIIPAN"
        if hasattr(baseline, attr):
            return getattr(baseline, attr)
    return tool


def _clean_amino_acid_sequence(sequence: str | None) -> str | None:
    if not isinstance(sequence, str):
        return None
    cleaned = sequence.strip().upper()
    if not cleaned:
        return None
    if not set(cleaned).issubset(STANDARD_AMINO_ACIDS):
        return None
    return cleaned


def _extract_hlaseq_sequence(record) -> str | None:
    """Extract a clean standard-AA sequence suitable for ``-hlaseq`` / ``-hlaseqA``."""
    mature = _clean_amino_acid_sequence(getattr(record, "mature_sequence", None))
    if mature is not None:
        return mature
    return _clean_amino_acid_sequence(getattr(record, "groove_seq", None))


def is_complete_mhcseqs_record(record, *, expected_class: str) -> bool:
    """Return True if a ``mhcseqs`` record has a complete, functional binding groove."""
    if record is None:
        return False
    if getattr(record, "mhc_class", None) != expected_class:
        return False
    if getattr(record, "is_functional", None) is False:
        return False
    if getattr(record, "is_pseudogene", None) is True:
        return False
    if getattr(record, "is_null", None) is True:
        return False
    groove_status = getattr(record, "groove_status", None)
    if groove_status is None:
        groove_status = getattr(record, "status", "ok")
    allowed_statuses = (
        ALLOWED_CLASS1_GROOVE_STATUSES
        if expected_class == "I"
        else ALLOWED_CLASS2_GROOVE_STATUSES
    )
    if groove_status not in allowed_statuses:
        return False
    if (
        getattr(record, "is_complete_groove", None) is False
        and not (
            expected_class == "II"
            and groove_status in ("beta1_only_fallback", "alpha1_only")
        )
    ):
        return False
    seq = _extract_hlaseq_sequence(record)
    if seq is None:
        return False
    if expected_class == "I":
        groove1_len = getattr(record, "groove1_len", None)
        groove2_len = getattr(record, "groove2_len", None)
        if groove1_len is not None and groove1_len < 80:
            return False
        if groove2_len is not None and groove2_len < 80:
            return False
        if len(seq) < 160:
            return False
    elif expected_class == "II":
        if len(seq) < 75:
            return False
    return True


def _validate_pseudosequence(pseudoseq: str | None, expected_length: int) -> str | None:
    cleaned = _clean_amino_acid_sequence(pseudoseq)
    if cleaned is None or len(cleaned) != expected_length:
        return None
    return cleaned


def resolve_netmhcpan_allele(
        allele: str,
        *,
        catalog=None,
        mhcseqs_mod=None) -> ResolvedMhcseqsAllele | None:
    """Resolve an uncataloged Class I allele via ``mhcseqs`` for NetMHCpan.

    Returns ``None`` when ``mhcseqs`` is unavailable, the allele is unknown or
    not Class I, or its groove/pseudosequence is incomplete or ambiguous.
    """
    if not isinstance(allele, str) or not allele or "/" in allele:
        return None
    if catalog is None or mhcseqs_mod is None:
        loaded_mod, loaded_cat = load_mhcseqs_catalog()
        if mhcseqs_mod is None:
            mhcseqs_mod = loaded_mod
        if catalog is None:
            catalog = loaded_cat
    if catalog is None or mhcseqs_mod is None:
        return None

    record = None
    get_fn = getattr(catalog, "get", None)
    if callable(get_fn):
        try:
            record = get_fn(allele)
        except Exception:
            record = None
    if record is None:
        lookup_fn = getattr(catalog, "lookup", None) or getattr(mhcseqs_mod, "lookup", None)
        if callable(lookup_fn):
            try:
                record = lookup_fn(allele)
            except Exception:
                return None
    if not is_complete_mhcseqs_record(record, expected_class="I"):
        return None

    spec = pseudoseq_spec_name(mhcseqs_mod, "netmhcpan")
    try:
        raw_ps = mhcseqs_mod.pseudoseq(allele, spec, catalog=catalog)
    except Exception:
        try:
            raw_ps = catalog.pseudoseq(allele, spec)
        except Exception:
            return None

    pseudoseq = _validate_pseudosequence(raw_ps, NETMHCPAN_PSEUDOSEQ_LENGTH)
    mature_seq = _extract_hlaseq_sequence(record)
    if pseudoseq is None or mature_seq is None:
        return None

    return ResolvedMhcseqsAllele(
        allele=allele,
        mhc_class="I",
        pseudosequence=pseudoseq,
        mature_sequence=mature_seq,
        alpha_sequence=None,
        source_allele=str(getattr(record, "allele", allele) or allele),
        source=str(getattr(record, "source", "") or ""),
    )


def resolve_netmhciipan_allele(
        allele: str,
        *,
        catalog=None,
        mhcseqs_mod=None) -> ResolvedMhcseqsAllele | None:
    """Resolve an uncataloged Class II allele or pair via ``mhcseqs`` for NetMHCIIpan.

    Monomorphic DR beta chains (e.g. ``DLA-DRB1*001:01``) are paired with their
    canonical species DRA chain by ``mhcseqs``; non-DR beta chains without an
    explicit alpha chain are rejected and return ``None``.
    """
    if not isinstance(allele, str) or not allele:
        return None
    if catalog is None or mhcseqs_mod is None:
        loaded_mod, loaded_cat = load_mhcseqs_catalog()
        if mhcseqs_mod is None:
            mhcseqs_mod = loaded_mod
        if catalog is None:
            catalog = loaded_cat
    if catalog is None or mhcseqs_mod is None:
        return None

    resolve_pair = getattr(catalog, "resolve_pair", None)
    if not callable(resolve_pair):
        return None
    try:
        alpha_rec, beta_rec = resolve_pair(allele, allow_default_dra=True)
    except Exception:
        return None

    if not (
        is_complete_mhcseqs_record(alpha_rec, expected_class="II")
        and is_complete_mhcseqs_record(beta_rec, expected_class="II")
    ):
        return None

    spec = pseudoseq_spec_name(mhcseqs_mod, "netmhciipan")
    try:
        raw_ps = mhcseqs_mod.pseudoseq(
            allele, spec, allow_default_dra=True, catalog=catalog)
    except Exception:
        try:
            raw_ps = catalog.pseudoseq(allele, spec, allow_default_dra=True)
        except Exception:
            return None

    pseudoseq = _validate_pseudosequence(raw_ps, NETMHCIIPAN_PSEUDOSEQ_LENGTH)
    alpha_seq = _extract_hlaseq_sequence(alpha_rec)
    beta_seq = _extract_hlaseq_sequence(beta_rec)
    if pseudoseq is None or alpha_seq is None or beta_seq is None:
        return None

    alpha_name = str(getattr(alpha_rec, "allele", "") or "")
    beta_name = str(getattr(beta_rec, "allele", "") or "")
    source_allele = (
        f"{alpha_name}/{beta_name}"
        if alpha_name and beta_name
        else beta_name or allele
    )
    source = str(getattr(beta_rec, "source", "") or getattr(alpha_rec, "source", "") or "")

    return ResolvedMhcseqsAllele(
        allele=allele,
        mhc_class="II",
        pseudosequence=pseudoseq,
        mature_sequence=beta_seq,
        alpha_sequence=alpha_seq,
        source_allele=source_allele,
        source=source,
    )


def extract_threshold_dir(
        program_name: str,
        supported_alleles_header: str = "",
        *,
        tool: str = "netmhcpan") -> str | None:
    """Locate the installed NetMHCpan / NetMHCIIpan threshold directory, if present."""
    if supported_alleles_header:
        match = _THRFMT_HEADER_RE.search(supported_alleles_header)
        if match is not None:
            raw = match.group(1).strip()
            if raw and not raw.startswith("$"):
                candidate = os.path.dirname(raw)
                if candidate and os.path.isdir(candidate):
                    return candidate
        allname_match = (
            _ALLNAME_HEADER_RE.search(supported_alleles_header)
            or _ALLNAME_HEADER_FALLBACK_RE.search(supported_alleles_header)
        )
        if allname_match is not None:
            allname_path = allname_match.group(1).strip()
            if allname_path and not allname_path.startswith("$"):
                data_dir = os.path.dirname(allname_path)
                for subdir in ("threshold", "thresholds"):
                    candidate = os.path.join(data_dir, subdir)
                    if os.path.isdir(candidate):
                        return candidate

    resolved_exe = (
        program_name
        if os.path.isfile(program_name)
        else shutil.which(program_name)
    )
    if not resolved_exe:
        return None

    try:
        exe_path = Path(resolved_exe).resolve()
    except OSError:
        return None

    roots = [exe_path.parent]
    if exe_path.parent.name == "bin":
        roots.append(exe_path.parent.parent)
    if exe_path.parent.parent not in roots:
        roots.append(exe_path.parent.parent)

    subdir_names = (
        ("threshold", "thresholds")
        if tool == "netmhcpan"
        else ("thresholds", "netMHCIIpan-4.0_thresholds", "threshold")
    )
    for root in roots:
        for subdir in subdir_names:
            candidate = root / "data" / subdir
            if candidate.is_dir():
                return str(candidate)
        # Also inspect platform subdirs such as Darwin_arm64/data/threshold.
        try:
            children = sorted(root.iterdir())
        except OSError:
            children = []
        for child in children:
            if not child.is_dir() or child.name in ("data", "bin", "test"):
                continue
            for subdir in subdir_names:
                candidate = child / "data" / subdir
                if candidate.is_dir():
                    return str(candidate)
    return None


def has_threshold_files(
        threshold_dir: str | None,
        pseudosequence: str,
        *,
        mode: str = "binding_affinity") -> bool:
    """Return True if precomputed threshold files exist for *pseudosequence*."""
    if not threshold_dir or not pseudosequence:
        return False
    el_path = os.path.join(threshold_dir, f"{pseudosequence}.thr.el")
    if not os.path.isfile(el_path):
        return False
    if mode == "binding_affinity":
        ba_path = os.path.join(threshold_dir, f"{pseudosequence}.thr.ba")
        if not os.path.isfile(ba_path):
            return False
    return True


def mhcseqs_cli_token(
        resolved: ResolvedMhcseqsAllele,
        *,
        use_hlapseudo: bool) -> str:
    """Return a deterministic internal token identifying a ``mhcseqs`` execution mode."""
    if use_hlapseudo:
        return f"{MHCSEQS_HLAPSEUDO_PREFIX}{resolved.pseudosequence}"
    identity = resolved.source_allele or resolved.allele
    return f"{MHCSEQS_HLASEQ_PREFIX}{identity}"
