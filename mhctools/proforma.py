# Copyright (c) 2026 Mount Sinai School of Medicine
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0

"""Strict HUPO-PSI ProForma 2.0 parsing, formatting, and hitlist normalization.

Supports localized residue modifications (``R[Mod]``), unlocalized
unknown-position modifications (``[Mod]?SEQ``), N-terminal modifications
(``[Mod]-SEQ``), and C-terminal modifications (``SEQ-[Mod]``).
"""

from __future__ import annotations

from collections import defaultdict
from collections.abc import Iterable
import re
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from .peptide_input import PeptideContext, PeptideInput


CANONICAL_AMINO_ACIDS = frozenset("ACDEFGHIKLMNPQRSTVWY")
N_TERM_VALUES = frozenset(("free", "acetylated", "pyroglutamyl", "formylated", "unknown"))
C_TERM_VALUES = frozenset((
    "free", "amidated", "methyl_ester", "amc", "acc", "pna", "unknown",
))

_CHIRAL_THREE_LETTER = (
    "Ala", "Arg", "Asn", "Asp", "Cys", "Gln", "Glu", "His", "Ile", "Leu",
    "Lys", "Met", "Phe", "Pro", "Ser", "Thr", "Trp", "Tyr", "Val",
)

MODIFICATION_ALIASES: dict[str, str] = {
    "hydroxyl": "Hydroxyl",
    "4-hyp": "Hydroxyl",
    "hyp": "Hydroxyl",
    "hydroxyproline": "Hydroxyl",
    "4-hydroxyproline": "Hydroxyl",
    "hydroxylation": "Hydroxyl",
    "mod:00039": "Hydroxyl",
    "oxidation": "Oxidation",
    "ox": "Oxidation",
    "met_ox": "Oxidation",
    "methionine_oxidation": "Oxidation",
    "unimod:35": "Oxidation",
    "mod:00719": "Oxidation",
    "met(o2)": "Met(O2)",
    "dioxidation": "Met(O2)",
    "sulfone": "Met(O2)",
    "methionine_sulfone": "Met(O2)",
    "unimod:425": "Met(O2)",
    "phospho": "Phospho",
    "phos": "Phospho",
    "phosphorylation": "Phospho",
    "phosphoserine": "Phospho",
    "phosphothreonine": "Phospho",
    "phosphotyrosine": "Phospho",
    "unimod:21": "Phospho",
    "deamidated": "Deamidated",
    "deamidation": "Deamidated",
    "deam": "Deamidated",
    "unimod:7": "Deamidated",
    "citrullination": "Citrullination",
    "citrullinated": "Citrullination",
    "cit": "Citrullination",
    "citrulline": "Citrullination",
    "mod:00219": "Citrullination",
    "carbamidomethyl": "Carbamidomethyl",
    "cam": "Carbamidomethyl",
    "cys_carbamidomethyl": "Carbamidomethyl",
    "carbamidomethylation": "Carbamidomethyl",
    "unimod:4": "Carbamidomethyl",
    "cysteinylation": "Cysteinylation",
    "cysteinylated": "Cysteinylation",
    "cys_cysteinylation": "Cysteinylation",
    "unimod:312": "Cysteinylation",
    "acetyl": "Acetyl",
    "acetylation": "Acetyl",
    "lys_acetylation": "Acetyl",
    "ac": "Acetyl",
    "unimod:1": "Acetyl",
    "methyl": "Methyl",
    "methylation": "Methyl",
    "unimod:34": "Methyl",
    "dimethyl": "Dimethyl",
    "dimethylation": "Dimethyl",
    "unimod:36": "Dimethyl",
    "trimethyl": "Trimethyl",
    "trimethylation": "Trimethyl",
    "unimod:37": "Trimethyl",
    "glygly": "GlyGly",
    "gg": "GlyGly",
    "ubiquitination": "GlyGly",
    "unimod:121": "GlyGly",
    "hexnac": "HexNAc",
    "o-glcnac": "HexNAc",
    "unimod:43": "HexNAc",
    "aib": "Aib",
    "alpha-aminoisobutyric acid": "Aib",
    "2-aminoisobutyric acid": "Aib",
    "nle": "Nle",
    "norleucine": "Nle",
    "gln->pyro-glu": "Gln->pyro-Glu",
    "unimod:28": "Gln->pyro-Glu",
    "glu->pyro-glu": "Glu->pyro-Glu",
    "unimod:27": "Glu->pyro-Glu",
    "pyro-glu": "Pyro-glu",
    "pyro_glu": "Pyro-glu",
    "pyroglutamyl": "Pyro-glu",
    "pyroglutamate": "Pyro-glu",
    "pyro-glutamate": "Pyro-glu",
    "formyl": "Formyl",
    "formylation": "Formyl",
    "unimod:122": "Formyl",
    **{
        alias: f"D-{name}"
        for name in _CHIRAL_THREE_LETTER
        for alias in (f"d-{name.lower()}", f"d_{name.lower()}")
    },
}

N_TERM_PROFORMA_ALIASES: dict[str, str] = {
    "acetyl": "acetylated",
    "acetylation": "acetylated",
    "acetylated": "acetylated",
    "nterm_acetylation": "acetylated",
    "n-term_acetylation": "acetylated",
    "n_term_acetylation": "acetylated",
    "ac": "acetylated",
    "unimod:1": "acetylated",
    "gln->pyro-glu": "pyroglutamyl",
    "glu->pyro-glu": "pyroglutamyl",
    "pyro-glu": "pyroglutamyl",
    "pyro_glu": "pyroglutamyl",
    "pyroglutamyl": "pyroglutamyl",
    "pyroglutamate": "pyroglutamyl",
    "pyro-glutamate": "pyroglutamyl",
    "pyro": "pyroglutamyl",
    "unimod:28": "pyroglutamyl",
    "unimod:27": "pyroglutamyl",
    "formyl": "formylated",
    "formylated": "formylated",
    "formylation": "formylated",
    "nterm_formylation": "formylated",
    "n-term_formylation": "formylated",
    "n_term_formylation": "formylated",
    "unimod:122": "formylated",
}

C_TERM_PROFORMA_ALIASES: dict[str, str] = {
    "amidated": "amidated",
    "amide": "amidated",
    "amidation": "amidated",
    "cterm_amidation": "amidated",
    "c-term_amidation": "amidated",
    "c_term_amidation": "amidated",
    "amid": "amidated",
    "nh2": "amidated",
    "unimod:2": "amidated",
    "methyl": "methyl_ester",
    "methyl_ester": "methyl_ester",
    "methyl ester": "methyl_ester",
    "ome": "methyl_ester",
    "unimod:34": "methyl_ester",
    "amc": "amc",
    "7-amino-4-methylcoumarin": "amc",
    "acc": "acc",
    "7-amino-4-carbamoylmethylcoumarin": "acc",
    "pna": "pna",
    "para-nitroanilide": "pna",
    "p-nitroanilide": "pna",
}

_C_TERM_TO_PROFORMA: dict[str, str] = {
    "amidated": "Amidated",
    "methyl_ester": "Methyl",
    "amc": "AMC",
    "acc": "ACC",
    "pna": "pNA",
}

_CV_PREFIXES = frozenset(("UNIMOD", "MOD", "RESID", "XLMOD", "GNO", "U", "M", "R", "FORMULA", "INFO"))
_NULL_MOD_TOKENS = frozenset(("", "none", "unmodified", "unmod", "na", "null", "-"))
_N_TERM_SITE_TOKENS = frozenset(("nterm", "n-term", "n_term", "n-terminus", "nterminus"))
_C_TERM_SITE_TOKENS = frozenset(("cterm", "c-term", "c_term", "c-terminus", "cterminus"))
_BARE_N_TERM_MODS: dict[str, str] = {
    "nterm_acetylation": "acetylated",
    "n-term_acetylation": "acetylated",
    "n_term_acetylation": "acetylated",
    "nterm_formylation": "formylated",
    "n-term_formylation": "formylated",
    "n_term_formylation": "formylated",
}
_BARE_C_TERM_MODS: dict[str, str] = {
    "cterm_amidation": "amidated",
    "c-term_amidation": "amidated",
    "c_term_amidation": "amidated",
}
_PYRO_ALIASES = frozenset((
    "gln->pyro-glu", "glu->pyro-glu", "pyro-glu", "pyro_glu",
    "pyroglutamyl", "pyroglutamate", "pyro-glutamate", "pyro",
    "unimod:28", "unimod:27",
))
_RESIDUE_POS_RE = re.compile(r"^([A-Z])([1-9]\d*)$")
_POS_ONLY_RE = re.compile(r"^([1-9]\d*)$")


def canonicalize_modification_name(name: str) -> str:
    """Validate and canonicalize a ProForma residue modification name.

    Known aliases (for example ``4-Hyp`` -> ``Hydroxyl``, ``d-ser`` ->
    ``D-Ser``, ``met_ox`` -> ``Oxidation``) are normalized to a single
    canonical name. Unknown non-empty ProForma tags (such as mass shifts or
    custom ontology accessions) are preserved verbatim.

    Parameters
    ----------
    name : str
        Modification tag text (without enclosing brackets).

    Returns
    -------
    str
        Canonical modification name.
    """
    if not isinstance(name, str) or not name or name != name.strip():
        raise ValueError(
            f"Modification name must be a nonempty string without surrounding whitespace, got {name!r}"
        )
    if any(ch in name for ch in ("[", "]", "\n", "\r", "\t")):
        raise ValueError(f"Modification name contains disallowed characters: {name!r}")
    return MODIFICATION_ALIASES.get(name.lower(), name)


def canonicalize_n_term_tag(tag: str) -> str:
    """Map a ProForma N-terminal tag to a canonical ``PeptideInput.n_term`` value.

    Parameters
    ----------
    tag : str
        N-terminal modification tag text (without enclosing brackets).

    Returns
    -------
    str
        Canonical value in :data:`N_TERM_VALUES`.
    """
    if not isinstance(tag, str) or not tag or tag != tag.strip():
        raise ValueError(f"Empty or malformed N-terminal modification tag: {tag!r}")
    resolved = N_TERM_PROFORMA_ALIASES.get(tag.lower())
    if resolved is None:
        raise ValueError(
            f"Unsupported N-terminal ProForma modification {tag!r}; supported: "
            f"{sorted(N_TERM_VALUES - {'free', 'unknown'})}"
        )
    return resolved


def canonicalize_c_term_tag(tag: str) -> str:
    """Map a ProForma C-terminal tag to a canonical ``PeptideInput.c_term`` value.

    Parameters
    ----------
    tag : str
        C-terminal modification tag text (without enclosing brackets).

    Returns
    -------
    str
        Canonical value in :data:`C_TERM_VALUES`.
    """
    if not isinstance(tag, str) or not tag or tag != tag.strip():
        raise ValueError(f"Empty or malformed C-terminal modification tag: {tag!r}")
    resolved = C_TERM_PROFORMA_ALIASES.get(tag.lower())
    if resolved is None:
        raise ValueError(
            f"Unsupported C-terminal ProForma modification {tag!r}; supported: "
            f"{sorted(C_TERM_VALUES - {'free', 'unknown'})}"
        )
    return resolved


def read_bracketed_tag(text: str, start: int) -> tuple[str, int]:
    """Read one balanced ``[tag]`` starting at ``start``.

    Parameters
    ----------
    text : str
        ProForma string being parsed.
    start : int
        Index of the opening ``'['``.

    Returns
    -------
    tuple of (str, int)
        Extracted tag text and index immediately following the closing ``']'``.
    """
    if start >= len(text) or text[start] != "[":
        raise ValueError(f"Expected '[' at position {start} in ProForma string {text!r}")
    idx = start + 1
    while idx < len(text):
        ch = text[idx]
        if ch == "[":
            raise ValueError(f"Nested '[' inside ProForma modification tag in {text!r}")
        if ch == "]":
            tag = text[start + 1 : idx]
            if not tag or tag != tag.strip():
                raise ValueError(f"Empty or whitespace-padded ProForma tag in {text!r}")
            return tag, idx + 1
        idx += 1
    raise ValueError(f"Unbalanced '[' in ProForma string {text!r}")


def parse_proforma_components(
    text: str,
) -> tuple[str, str, str, tuple[tuple[int, str], ...], tuple[str, ...]]:
    """Parse strict HUPO-PSI ProForma 2.0 into raw chemical components.

    Parameters
    ----------
    text : str
        Strict HUPO-PSI ProForma 2.0 string.

    Returns
    -------
    tuple
        ``(sequence, n_term, c_term, modifications, unlocalized_modifications)``
        where ``modifications`` are sorted, deduplicated 1-based
        ``(position, canonical_mod_name)`` pairs and
        ``unlocalized_modifications`` is a sorted tuple of canonical names.
    """
    if not isinstance(text, str) or not text:
        raise ValueError("ProForma string must be a nonempty string")
    if text != text.strip() or any(ch in text for ch in ("\n", "\r", "\t")):
        raise ValueError(
            f"ProForma string must not contain leading/trailing whitespace or control characters: {text!r}"
        )

    pos = 0
    length = len(text)
    n_term = "free"
    c_term = "free"
    unlocalized: list[str] = []
    pending_tags: list[tuple[str, int]] = []
    used_multiplicity = False

    while pos < length and text[pos] == "[":
        tag, pos = read_bracketed_tag(text, pos)
        count = 1
        if pos < length and text[pos] == "^":
            pos += 1
            num_start = pos
            while pos < length and text[pos].isdigit():
                pos += 1
            if pos == num_start:
                raise ValueError(f"Expected positive integer after '^' in ProForma string {text!r}")
            count = int(text[num_start:pos])
            if count < 1:
                raise ValueError(f"Modification multiplicity must be >= 1 in ProForma string {text!r}")
            used_multiplicity = True
        pending_tags.append((tag, count))
        if pos >= length:
            raise ValueError(
                f"ProForma string ends with leading modification tag without sequence: {text!r}"
            )
        nxt = text[pos]
        if nxt == "?":
            for pending_tag, mult in pending_tags:
                canonical = canonicalize_modification_name(pending_tag)
                unlocalized.extend([canonical] * mult)
            pending_tags.clear()
            used_multiplicity = False
            pos += 1
            continue
        if nxt == "-":
            if len(pending_tags) != 1 or used_multiplicity:
                raise ValueError(
                    f"Only a single N-terminal modification may precede '-' in ProForma string {text!r}"
                )
            n_term = canonicalize_n_term_tag(pending_tags[0][0])
            pending_tags.clear()
            pos += 1
            if pos >= length:
                raise ValueError(f"ProForma string is missing sequence after N-terminal '-': {text!r}")
            if text[pos] == "[":
                raise ValueError(
                    f"Unexpected '[' immediately after N-terminal '-' in ProForma string {text!r}"
                )
            break
        if nxt == "[":
            continue
        raise ValueError(
            f"Leading ProForma modification tag must be followed by '?' or '-' in {text!r}"
        )

    if pending_tags:
        raise ValueError(f"Unterminated leading modification tags in ProForma string {text!r}")
    if pos >= length:
        raise ValueError(f"ProForma string is missing an amino acid sequence: {text!r}")
    if text[pos] == "-":
        raise ValueError(f"Stray '-' before sequence in ProForma string {text!r}")
    if text[pos] == "?":
        raise ValueError(f"Stray '?' in ProForma string {text!r}")

    residues: list[str] = []
    modifications: list[tuple[int, str]] = []
    while pos < length:
        ch = text[pos]
        if ch in CANONICAL_AMINO_ACIDS:
            residues.append(ch)
            pos += 1
            while pos < length and text[pos] == "[":
                tag, pos = read_bracketed_tag(text, pos)
                modifications.append((len(residues), canonicalize_modification_name(tag)))
        elif ch == "-":
            if not residues:
                raise ValueError(f"Stray '-' without preceding sequence in ProForma string {text!r}")
            pos += 1
            if pos >= length or text[pos] != "[":
                raise ValueError(
                    f"Expected C-terminal '-[Mod]' after '-' in ProForma string {text!r}"
                )
            tag, pos = read_bracketed_tag(text, pos)
            if pos != length:
                raise ValueError(
                    f"Unexpected characters after C-terminal modification in ProForma string {text!r}"
                )
            c_term = canonicalize_c_term_tag(tag)
        elif ch == "]":
            raise ValueError(f"Unbalanced ']' in ProForma string {text!r}")
        elif ch == "[":
            raise ValueError(f"Unexpected '[' without preceding residue in ProForma string {text!r}")
        elif ch == "?":
            raise ValueError(f"Unexpected '?' inside sequence in ProForma string {text!r}")
        else:
            raise ValueError(
                f"Invalid residue character {ch!r} in ProForma string {text!r}; "
                "expected uppercase canonical L-amino acids A-Y outside brackets"
            )

    if not residues:
        raise ValueError(f"ProForma string is missing an amino acid sequence: {text!r}")

    return (
        "".join(residues),
        n_term,
        c_term,
        tuple(sorted(set(modifications))),
        tuple(sorted(unlocalized)),
    )


def parse_proforma(
    text: str,
    *,
    occurrence_id: str | None = None,
    source_sequence_name: str | None = None,
    source_start: int = 0,
    source_gene: str | None = None,
    source_species: str | None = None,
    context: PeptideContext | None = None,
) -> PeptideInput:
    """Parse a strict HUPO-PSI ProForma 2.0 string into a :class:`PeptideInput`.

    Parameters
    ----------
    text : str
        Strict HUPO-PSI ProForma 2.0 peptidoform (for example
        ``"GP[Hydroxyl]L"``, ``"[Acetyl]-PEPTIDE-[Amidated]"``,
        ``"[Gln->pyro-Glu]-QLYENKPRRPYIL"``, or ``"[Phospho]?EMEVTSESPEK"``).
    occurrence_id, source_sequence_name, source_gene, source_species : str, optional
        Optional provenance metadata attached to the returned record.
    source_start : int, optional
        Zero-based start coordinate in ``source_sequence_name`` (default ``0``).
    context : PeptideContext, optional
        Optional descriptive assay/administration context.

    Returns
    -------
    PeptideInput
        Canonical chemical representation with sorted, deduplicated
        ``modifications`` and sorted ``unlocalized_modifications``.
    """
    from .peptide_input import PeptideInput

    sequence, n_term, c_term, modifications, unlocalized = parse_proforma_components(text)
    return PeptideInput(
        sequence=sequence,
        n_term=n_term,
        c_term=c_term,
        modifications=modifications,
        unlocalized_modifications=unlocalized,
        occurrence_id=occurrence_id,
        source_sequence_name=source_sequence_name,
        source_start=source_start,
        source_gene=source_gene,
        source_species=source_species,
        context=context,
    )


def format_proforma(peptide: PeptideInput) -> str:
    """Serialize a :class:`PeptideInput` to strict canonical HUPO-PSI ProForma 2.0.

    Raises ``ValueError`` if ``n_term == "unknown"``, ``c_term == "unknown"``,
    or ``attachments`` is non-empty, because ProForma 2.0 cannot represent
    unspecified termini or arbitrary attachment descriptors without silent
    chemistry loss.

    Parameters
    ----------
    peptide : PeptideInput
        Exact peptide input to serialize.

    Returns
    -------
    str
        Canonical HUPO-PSI ProForma 2.0 string.
    """
    if peptide.n_term == "unknown":
        raise ValueError(
            "Cannot serialize PeptideInput with n_term='unknown' to ProForma 2.0; "
            "ProForma treats an unmodified N-terminus as free"
        )
    if peptide.c_term == "unknown":
        raise ValueError(
            "Cannot serialize PeptideInput with c_term='unknown' to ProForma 2.0; "
            "ProForma treats an unmodified C-terminus as free"
        )
    if peptide.attachments:
        raise ValueError(
            "Cannot serialize PeptideInput with attachments to ProForma 2.0 "
            "without losing attachment chemistry"
        )

    parts: list[str] = []
    if peptide.unlocalized_modifications:
        parts.append("".join(f"[{mod}]" for mod in peptide.unlocalized_modifications) + "?")

    if peptide.n_term == "acetylated":
        parts.append("[Acetyl]-")
    elif peptide.n_term == "formylated":
        parts.append("[Formyl]-")
    elif peptide.n_term == "pyroglutamyl":
        if peptide.sequence[0] == "E":
            parts.append("[Glu->pyro-Glu]-")
        elif peptide.sequence[0] == "Q":
            parts.append("[Gln->pyro-Glu]-")
        else:
            parts.append("[Pyro-glu]-")
    elif peptide.n_term != "free":
        raise ValueError(f"Unsupported n_term for ProForma serialization: {peptide.n_term!r}")

    mods_by_pos: dict[int, list[str]] = defaultdict(list)
    for position, mod_name in peptide.modifications:
        mods_by_pos[position].append(mod_name)

    for position, residue in enumerate(peptide.sequence, start=1):
        parts.append(residue)
        for mod_name in mods_by_pos.get(position, ()):
            parts.append(f"[{mod_name}]")

    if peptide.c_term != "free":
        c_tag = _C_TERM_TO_PROFORMA.get(peptide.c_term)
        if c_tag is None:
            raise ValueError(
                f"Unsupported c_term for ProForma serialization: {peptide.c_term!r}"
            )
        parts.append(f"-[{c_tag}]")

    return "".join(parts)


def is_hitlist_site_token(token: str) -> bool:
    """Return True if ``token`` names a peptide site (residue+pos, pos, or terminus)."""
    stripped = token.strip()
    lowered = stripped.lower()
    if lowered in _N_TERM_SITE_TOKENS or lowered in _C_TERM_SITE_TOKENS:
        return True
    return bool(_RESIDUE_POS_RE.match(stripped) or _POS_ONLY_RE.match(stripped))


def split_hitlist_tokens(raw: str | Iterable[str] | None) -> list[str]:
    """Split a hitlist modification or site field into individual nonempty tokens."""
    if raw is None:
        return []
    if isinstance(raw, str):
        stripped = raw.strip()
        if stripped.lower() in _NULL_MOD_TOKENS:
            return []
        chunks = [part.strip() for part in stripped.split(";") if part.strip()]
    else:
        chunks = []
        for item in raw:
            if item is None:
                continue
            if not isinstance(item, str):
                raise TypeError(f"Expected string modification token, got {type(item).__name__}")
            for part in item.split(";"):
                part = part.strip()
                if part and part.lower() not in _NULL_MOD_TOKENS:
                    chunks.append(part)

    tokens: list[str] = []
    for chunk in chunks:
        if chunk.lower() in _NULL_MOD_TOKENS:
            continue
        if "," not in chunk:
            tokens.append(chunk)
            continue
        subparts = [p.strip() for p in chunk.split(",") if p.strip()]
        if not subparts:
            continue
        if ":" in subparts[0] and all(":" not in p and is_hitlist_site_token(p) for p in subparts[1:]):
            prefix, first_site = subparts[0].rsplit(":", 1)
            prefix_s, first_site_s = prefix.strip(), first_site.strip()
            if (prefix_s
                    and prefix_s.upper() not in _CV_PREFIXES
                    and not is_hitlist_site_token(prefix_s)
                    and is_hitlist_site_token(first_site_s)):
                tokens.append(f"{prefix_s}:{first_site_s}")
                for extra_site in subparts[1:]:
                    tokens.append(f"{prefix_s}:{extra_site}")
            else:
                tokens.extend(subparts)
        else:
            tokens.extend(subparts)
    return tokens


def apply_localized_hitlist_mod(
    sequence: str,
    site: str,
    mod: str,
    n_term: str,
    c_term: str,
    localized_mods: list[tuple[int, str]],
) -> tuple[str, str]:
    """Validate and apply one localized hitlist ``(site, mod)`` specification."""
    site = site.strip()
    mod = mod.strip()
    if not mod:
        raise ValueError(f"Empty modification name for site {site!r}")
    lowered_site = site.lower()
    if lowered_site in _N_TERM_SITE_TOKENS:
        resolved = canonicalize_n_term_tag(mod)
        if n_term != "free" and n_term != resolved:
            raise ValueError(f"Conflicting N-terminal modifications: {n_term!r} vs {resolved!r}")
        return resolved, c_term
    if lowered_site in _C_TERM_SITE_TOKENS:
        resolved = canonicalize_c_term_tag(mod)
        if c_term != "free" and c_term != resolved:
            raise ValueError(f"Conflicting C-terminal modifications: {c_term!r} vs {resolved!r}")
        return n_term, resolved

    res_match = _RESIDUE_POS_RE.match(site)
    pos_match = _POS_ONLY_RE.match(site)
    if res_match:
        expected_aa = res_match.group(1)
        position = int(res_match.group(2))
        if position > len(sequence):
            raise ValueError(
                f"Modification site {site!r} exceeds sequence length {len(sequence)}"
            )
        actual_aa = sequence[position - 1]
        if actual_aa != expected_aa:
            raise ValueError(
                f"Modification site {site!r} expects residue {expected_aa!r} at "
                f"position {position}, found {actual_aa!r}"
            )
    elif pos_match:
        position = int(pos_match.group(1))
        if position > len(sequence):
            raise ValueError(
                f"Modification position {position} exceeds sequence length {len(sequence)}"
            )
    else:
        raise ValueError(f"Unrecognized hitlist modification site {site!r}")

    if position == 1 and mod.lower() in _PYRO_ALIASES:
        if sequence[0] not in ("Q", "E"):
            raise ValueError(
                f"Pyroglutamate at position 1 requires N-terminal Q or E, found {sequence[0]!r}"
            )
        if n_term != "free" and n_term != "pyroglutamyl":
            raise ValueError(f"Conflicting N-terminal modifications: {n_term!r} vs 'pyroglutamyl'")
        return "pyroglutamyl", c_term

    localized_mods.append((position, canonicalize_modification_name(mod)))
    return n_term, c_term


def parse_hitlist_peptidoform(
    sequence: str,
    modifications: str | Iterable[str] | None = "",
    *,
    modification_sites: str | Iterable[str] | None = "",
    occurrence_id: str | None = None,
    source_sequence_name: str | None = None,
    source_start: int = 0,
    source_gene: str | None = None,
    source_species: str | None = None,
    context: PeptideContext | None = None,
) -> PeptideInput:
    """Normalize legacy ``hitlist`` modification dialects or inline ProForma to ``PeptideInput``.

    Accepts all common ``hitlist`` encodings and returns a canonical
    :class:`PeptideInput` whose :meth:`~PeptideInput.to_proforma` output is
    strict HUPO-PSI ProForma 2.0:

    - ``MOD:RESPOS`` pairs (e.g. ``"OX:M5;PHOS:S2"``)
    - ``SITE:MOD`` pairs (e.g. ``"Nterm:nterm_acetylation;C16:cys_carbamidomethyl"``,
      ``"Q1:pyro_glu"``)
    - Inline ProForma in ``sequence`` (e.g. ``"LQPFPQPQ[Deamidated]LPY"``)
    - Bare unlocalized modification names (e.g. ``"met_ox"`` -> ``[Oxidation]?SEQ``)
    - Separate bare ``modifications`` paired with bare ``modification_sites``
      (e.g. ``modifications="met_ox;phospho", modification_sites="M5;S2"``)

    Parameters
    ----------
    sequence : str
        Canonical amino acid sequence or inline ProForma 2.0 string.
    modifications : str or iterable of str, optional
        Semicolon/comma-delimited modification tokens or iterable of tokens.
    modification_sites : str or iterable of str, optional
        Optional site column (either bare sites paired with ``modifications``
        or ``MOD:SITE`` / ``SITE:MOD`` tokens).
    occurrence_id, source_sequence_name, source_gene, source_species : str, optional
        Optional provenance metadata.
    source_start : int, optional
        Zero-based start coordinate in ``source_sequence_name`` (default ``0``).
    context : PeptideContext, optional
        Optional descriptive context.

    Returns
    -------
    PeptideInput
        Canonical peptide input record.
    """
    from .peptide_input import PeptideInput

    if not isinstance(sequence, str) or not sequence.strip():
        raise ValueError("sequence must be a nonempty string")
    cleaned_seq = sequence.strip()
    if any(marker in cleaned_seq for marker in ("[", "]", "-", "?")):
        base_seq, n_term, c_term, init_mods, init_unloc = parse_proforma_components(cleaned_seq)
        localized_mods: list[tuple[int, str]] = list(init_mods)
        unlocalized_mods: list[str] = list(init_unloc)
    else:
        base_seq = cleaned_seq.upper()
        n_term = "free"
        c_term = "free"
        localized_mods = []
        unlocalized_mods = []

    # Validate canonical sequence before resolving positions.
    PeptideInput(base_seq)

    mod_tokens = split_hitlist_tokens(modifications)
    site_tokens = split_hitlist_tokens(modification_sites)

    bare_mods: list[str] = []
    bare_sites: list[str] = []

    def handle_paired_token(token: str) -> bool:
        nonlocal n_term, c_term
        if ":" not in token:
            return False
        left, right = token.split(":", 1)
        left_s, right_s = left.strip(), right.strip()
        if left_s.upper() in _CV_PREFIXES:
            # Bare CV accession (e.g. "UNIMOD:35") stays an unlocalized mod,
            # while "UNIMOD:35:M5" carries a localized site after the accession.
            if ":" in right_s:
                mod_part, site_part = token.rsplit(":", 1)
                mod_s, site_s = mod_part.strip(), site_part.strip()
                if is_hitlist_site_token(site_s):
                    n_term, c_term = apply_localized_hitlist_mod(
                        base_seq, site_s, mod_s, n_term, c_term, localized_mods
                    )
                    return True
            return False
        left_is_site = is_hitlist_site_token(left_s)
        right_is_site = is_hitlist_site_token(right_s)
        if left_is_site and not right_is_site:
            n_term, c_term = apply_localized_hitlist_mod(
                base_seq, left_s, right_s, n_term, c_term, localized_mods
            )
            return True
        if right_is_site and not left_is_site:
            n_term, c_term = apply_localized_hitlist_mod(
                base_seq, right_s, left_s, n_term, c_term, localized_mods
            )
            return True
        raise ValueError(f"Malformed or ambiguous hitlist modification token: {token!r}")

    for token in mod_tokens:
        if not handle_paired_token(token):
            bare_mods.append(token)

    for token in site_tokens:
        if not handle_paired_token(token):
            if not is_hitlist_site_token(token):
                raise ValueError(f"Unrecognized hitlist modification site token: {token!r}")
            bare_sites.append(token)

    if bare_sites:
        if not bare_mods:
            raise ValueError(
                f"modification_sites {bare_sites!r} provided without corresponding bare modifications"
            )
        if len(bare_mods) == 1:
            pairs = [(bare_mods[0], site) for site in bare_sites]
        elif len(bare_mods) == len(bare_sites):
            pairs = list(zip(bare_mods, bare_sites))
        else:
            raise ValueError(
                f"Cannot pair {len(bare_mods)} bare modification(s) with "
                f"{len(bare_sites)} bare site(s)"
            )
        for mod_token, site_token in pairs:
            n_term, c_term = apply_localized_hitlist_mod(
                base_seq, site_token, mod_token, n_term, c_term, localized_mods
            )
        bare_mods = []

    already_localized_names = {mod_name for _, mod_name in localized_mods}
    for mod_token in bare_mods:
        lowered = mod_token.lower()
        if lowered in _BARE_N_TERM_MODS:
            resolved = _BARE_N_TERM_MODS[lowered]
            if n_term != "free" and n_term != resolved:
                raise ValueError(
                    f"Conflicting N-terminal modifications: {n_term!r} vs {resolved!r}"
                )
            n_term = resolved
        elif lowered in _BARE_C_TERM_MODS:
            resolved = _BARE_C_TERM_MODS[lowered]
            if c_term != "free" and c_term != resolved:
                raise ValueError(
                    f"Conflicting C-terminal modifications: {c_term!r} vs {resolved!r}"
                )
            c_term = resolved
        elif lowered in _PYRO_ALIASES:
            if base_seq[0] not in ("Q", "E"):
                raise ValueError(
                    f"Pyroglutamate requires N-terminal Q or E, found {base_seq[0]!r}"
                )
            if n_term != "free" and n_term != "pyroglutamyl":
                raise ValueError(
                    f"Conflicting N-terminal modifications: {n_term!r} vs 'pyroglutamyl'"
                )
            n_term = "pyroglutamyl"
        else:
            canonical = canonicalize_modification_name(mod_token)
            if site_tokens and canonical in already_localized_names:
                continue
            unlocalized_mods.append(canonical)

    return PeptideInput(
        sequence=base_seq,
        n_term=n_term,
        c_term=c_term,
        modifications=tuple(localized_mods),
        unlocalized_modifications=tuple(unlocalized_mods),
        occurrence_id=occurrence_id,
        source_sequence_name=source_sequence_name,
        source_start=source_start,
        source_gene=source_gene,
        source_species=source_species,
        context=context,
    )
