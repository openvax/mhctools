"""Bundled EMBL-EBI MEROPS P4-P4' subsite PWM cleavage models.

Derives Dirichlet-smoothed log2 residue-enrichment weights directly from
bundled EMBL-EBI MEROPS experimental cleavage count matrices (GNU LGPL-2.1)
for human CTSL (C01.032), LGMN (C13.004), F2/thrombin (S01.217), and
PLG/plasmin (S01.233). Attribution, source hashes, and license text accompany
the bundled data.
"""

from functools import lru_cache
import hashlib
import math
from types import MappingProxyType

from ._resources import load_json_resource
from .cleavage import (
    CleavageModel,
    CleavageResult,
    CleavageSite,
    QuantitativeCleavageMixin,
    coerce_peptide,
)
from .peptide_input import CANONICAL_AMINO_ACIDS


DATA_SHA256 = "ee8b08e31b4b599d0bc29ae6dc5af6a11ceab2a1eab90b0185b46bd3ba4cb40c"
VALID_ENZYME_STATES = ("unknown", "active", "zymogen", "inactive")
MEROPS_ENZYMES = ("CTSL", "LGMN", "F2", "PLG")
MEROPS_MODELS = {
    f"merops-{enzyme.lower()}-pwm": {"enzyme": enzyme}
    for enzyme in MEROPS_ENZYMES
}

MEROPS_REFERENCES = {
    "CTSL": (
        "https://www.ebi.ac.uk/merops/cgi-bin/pepsum?id=C01.032",
        "https://doi.org/10.1093/nar/gkx1134",
        "https://www.uniprot.org/uniprotkb/P07711/entry",
        "https://doi.org/10.1021/pr200621z",
        "https://doi.org/10.1021/pr201080h",
        "https://doi.org/10.15252/embj.201796750",
    ),
    "LGMN": (
        "https://www.ebi.ac.uk/merops/cgi-bin/pepsum?id=C13.004",
        "https://doi.org/10.1093/nar/gkx1134",
        "https://www.uniprot.org/uniprotkb/Q99538/entry",
        "https://doi.org/10.15252/embj.201796750",
    ),
    "F2": (
        "https://www.ebi.ac.uk/merops/cgi-bin/pepsum?id=S01.217",
        "https://doi.org/10.1093/nar/gkx1134",
        "https://www.uniprot.org/uniprotkb/P00734/entry",
        "https://doi.org/10.1038/nbt1408",
        "https://doi.org/10.1371/journal.pone.0031756",
    ),
    "PLG": (
        "https://www.ebi.ac.uk/merops/cgi-bin/pepsum?id=S01.233",
        "https://doi.org/10.1093/nar/gkx1134",
        "https://www.uniprot.org/uniprotkb/P00747/entry",
        "https://doi.org/10.1016/s1074-5521(00)00125-3",
    ),
}

MEROPS_ASSAYS = {
    "CTSL": (
        "EMBL-EBI MEROPS C01.032 aggregated experimental non-theoretical human "
        "cathepsin L cleavage sites (2,928 deduplicated sites across PICS, DIPPS, "
        "and curated literature) scored with a Dirichlet-smoothed (beta=20) "
        "P4-P4' log2 enrichment PWM"
    ),
    "LGMN": (
        "EMBL-EBI MEROPS C13.004 aggregated experimental non-theoretical human "
        "legumain/AEP cleavage sites (2,261 deduplicated sites, predominantly "
        "Vidmar et al. 2017 acidic DIPPS profiling and curated substrates) "
        "scored with a Dirichlet-smoothed (beta=20) P4-P4' log2 enrichment PWM"
    ),
    "F2": (
        "EMBL-EBI MEROPS S01.217 aggregated experimental non-theoretical human "
        "alpha-thrombin cleavage sites (140 deduplicated physiological and "
        "proteomic cleavage sites) scored with a Dirichlet-smoothed (beta=20) "
        "P4-P4' log2 enrichment PWM"
    ),
    "PLG": (
        "EMBL-EBI MEROPS S01.233 aggregated experimental non-theoretical human "
        "plasmin cleavage sites (120 deduplicated physiological and proteomic "
        "cleavage sites) scored with a Dirichlet-smoothed (beta=20) P4-P4' "
        "log2 enrichment PWM"
    ),
}

MEROPS_LIMITATIONS = {
    "CTSL": (
        "Sequence specificity log2 enrichment only; not calibrated cleavage "
        "probability, catalytic rate, or peptide half-life. Absent terminal "
        "flanks contribute zero. Pooled multi-study MEROPS cleavage observations "
        "do not model procathepsin L activation, compartment pH, reducing buffer "
        "(DTT), cystatin/serpin inhibition, folded-protein accessibility, "
        "exosites, or subsite cooperativity. Requires canonical unmodified "
        "sequence with assumed free termini."
    ),
    "LGMN": (
        "Sequence specificity log2 enrichment only; not calibrated cleavage "
        "probability, catalytic rate, or peptide half-life. Absent terminal "
        "flanks contribute zero. MEROPS C13.004 pools acidic pH conditions from "
        "Vidmar et al. 2017 (~65% P1-Asn and ~30% P1-Asp), so pH-specific "
        "endosomal Asn-only (~pH 5.8-6.0) versus lysosomal acidic Asp (~pH 4.0-4.5) "
        "gating requires lgmn-ph6-asn or lgmn-ph4-asn-asp. Pooled observations "
        "do not model zymogen activation, near-neutral transpeptidation/ligation, "
        "inhibitors, folded-protein accessibility, exosites, or subsite "
        "cooperativity. Requires canonical unmodified sequence with assumed "
        "free termini."
    ),
    "F2": (
        "Requires explicit enzyme_state='active'; prothrombin zymogen presence "
        "does not imply active thrombin. Sequence specificity log2 enrichment "
        "only; not calibrated cleavage probability, catalytic rate, or serum/plasma "
        "half-life. Absent terminal flanks contribute zero. Pooled multi-study "
        "MEROPS observations (n=140 sites) do not model anion-binding exosites I/II, "
        "thrombomodulin/cofactor recruitment, sodium fast/slow equilibrium, "
        "antithrombin/serpin inhibition, folded-protein accessibility, or "
        "P2-Pro/P3'-Arg subsite cooperativity. Requires canonical unmodified "
        "sequence with assumed free termini."
    ),
    "PLG": (
        "Requires explicit enzyme_state='active'; plasminogen zymogen presence "
        "does not imply active plasmin. Sequence specificity log2 enrichment "
        "only; not calibrated cleavage probability, catalytic rate, or serum/plasma "
        "half-life. Absent terminal flanks contribute zero. Pooled multi-study "
        "MEROPS observations (n=120 sites) do not model tPA/uPA activation, "
        "kringle-domain fibrin/exosite recruitment, alpha-2-antiplasmin/serpin "
        "inhibition, folded-protein accessibility, or P1-Lys/P1-Arg subsite "
        "cooperativity. Requires canonical unmodified sequence with assumed "
        "free termini."
    ),
}


@lru_cache(maxsize=1)
def load_merops_profiles():
    """Load and checksum-verify the bundled EMBL-EBI MEROPS count profiles.

    Returns
    -------
    dict
        Parsed JSON payload from ``mhctools/data/merops_profiles.json``.

    Raises
    ------
    ValueError
        If the bundled JSON fails SHA-256 verification.
    """
    return load_json_resource(
        "merops_profiles.json",
        expected_sha256=DATA_SHA256,
        error_message="MEROPS profile data checksum mismatch",
    )


def merops_pwm_weights(profile, background, dirichlet_pseudocount_total=20.0):
    """Compute Dirichlet-smoothed log2 enrichment weights for a MEROPS P4-P4' profile.

    For amino acid ``aa`` at subsite position ``pos`` (0..7 corresponding to
    ``P4..P4'``), the posterior frequency is
    ``p(aa, pos) = (count[aa][pos] + beta * bg[aa]) / (col_total[pos] + beta)``
    with total Dirichlet pseudocount ``beta = dirichlet_pseudocount_total``, and
    the position weight is ``log2(p(aa, pos) / bg[aa])``.

    Parameters
    ----------
    profile : Mapping
        One enzyme entry from :func:`load_merops_profiles`, containing
        ``raw_counts`` and ``sha256`` (and optionally ``column_totals``).
    background : Mapping of str to float
        Positive background residue frequencies keyed by all 20 canonical
        amino acid one-letter codes.
    dirichlet_pseudocount_total : float, optional
        Total Dirichlet pseudocount mass ``beta`` (default ``20.0``).

    Returns
    -------
    MappingProxyType
        Read-only mapping from canonical amino acid code to an 8-tuple of
        finite ``float`` log2 enrichment weights ordered ``P4..P4'``.

    Raises
    ------
    ValueError
        If the matrix checksum, residue set, column dimensions, counts,
        background frequencies, pseudocount total, or derived weights are
        invalid.
    """
    if isinstance(dirichlet_pseudocount_total, bool):
        raise ValueError("dirichlet_pseudocount_total must be a positive finite number")
    beta = float(dirichlet_pseudocount_total)
    if not math.isfinite(beta) or beta <= 0.0:
        raise ValueError("dirichlet_pseudocount_total must be a positive finite number")

    raw = profile["raw_counts"]
    if hashlib.sha256(raw.encode("utf-8")).hexdigest() != profile["sha256"]:
        raise ValueError("MEROPS raw matrix checksum mismatch")

    counts = {}
    for line in raw.splitlines():
        if not line.strip():
            continue
        fields = line.split()
        if len(fields) != 9:
            raise ValueError("Expected residue code followed by eight P4-P4' counts")
        aa = fields[0]
        if aa in counts:
            raise ValueError(f"Duplicate residue row {aa!r} in MEROPS count matrix")
        row_values = tuple(float(value) for value in fields[1:])
        if any(not math.isfinite(v) or v < 0.0 for v in row_values):
            raise ValueError(f"Invalid count value for residue {aa!r}")
        counts[aa] = row_values

    if set(counts) != CANONICAL_AMINO_ACIDS:
        raise ValueError("Expected all 20 canonical amino acids in MEROPS count matrix")
    if set(background) != CANONICAL_AMINO_ACIDS:
        raise ValueError("Expected all 20 canonical amino acids in background frequencies")

    bg_values = {}
    for aa in CANONICAL_AMINO_ACIDS:
        bg_val = float(background[aa])
        if not math.isfinite(bg_val) or bg_val <= 0.0:
            raise ValueError(f"Background frequency for {aa!r} must be positive and finite")
        bg_values[aa] = bg_val

    col_totals = [
        sum(counts[aa][pos] for aa in counts)
        for pos in range(8)
    ]
    if "column_totals" in profile:
        expected_totals = [float(v) for v in profile["column_totals"]]
        if len(expected_totals) != 8 or expected_totals != col_totals:
            raise ValueError("MEROPS column_totals do not match parsed raw_counts")

    weights = {}
    for aa, row_values in counts.items():
        bg = bg_values[aa]
        aa_weights = []
        for pos, count in enumerate(row_values):
            posterior = (count + beta * bg) / (col_totals[pos] + beta)
            weight = math.log2(posterior / bg)
            if not math.isfinite(weight):
                raise ValueError(f"Nonfinite PWM weight for residue {aa!r} at position {pos}")
            aa_weights.append(weight)
        weights[aa] = tuple(aa_weights)
    return MappingProxyType(weights)


@lru_cache(maxsize=16)
def _cached_merops_weights(enzyme, beta):
    data = load_merops_profiles()
    return merops_pwm_weights(
        data["profiles"][enzyme],
        data["background_frequencies"],
        beta,
    )


class MEROPSCleavage(QuantitativeCleavageMixin):
    """Score bundled EMBL-EBI MEROPS P4-P4' specificity PWMs on canonical sequence.

    Parameters
    ----------
    enzyme : str, optional
        Exact human protease gene symbol: ``"CTSL"`` (cathepsin L, endosome),
        ``"LGMN"`` (legumain/AEP, endosome), ``"F2"`` (alpha-thrombin, plasma/
        serum/extracellular), or ``"PLG"`` (plasmin, plasma/serum/extracellular).
        Defaults to ``"CTSL"``.
    enzyme_state : str or None, optional
        Activation state for activation-gated coagulation/fibrinolysis models
        (``"F2"`` and ``"PLG"``): one of ``"unknown"``, ``"active"``,
        ``"zymogen"``, or ``"inactive"`` (defaults to ``"unknown"`` when
        ``None``). Supplying ``enzyme_state`` for ``"CTSL"`` or ``"LGMN"``
        raises ``ValueError``.

    Notes
    -----
    Native scores sum Dirichlet-smoothed log2 enrichment weights across the
    eight ``P4..P4'`` positions flanking each internal peptide bond. Scores are
    sequence-specificity enrichments, not cleavage probabilities, kinetic rates,
    or serum half-lives. Absent terminal flanks contribute zero. Coagulation
    and fibrinolysis models (``F2``, ``PLG``) abstain unless
    ``enzyme_state="active"`` is explicitly declared.
    """

    def __init__(self, enzyme="CTSL", *, enzyme_state=None):
        if not isinstance(enzyme, str) or enzyme not in MEROPS_ENZYMES:
            raise ValueError(
                "MEROPSCleavage requires exact enzyme in %s; got %r"
                % (", ".join(MEROPS_ENZYMES), enzyme)
            )
        data = load_merops_profiles()
        profile = data["profiles"][enzyme]
        self.enzyme = enzyme
        self.profile = profile
        self.requires_activation = bool(profile["requires_activation"])
        if self.requires_activation:
            state = "unknown" if enzyme_state is None else enzyme_state
            if state not in VALID_ENZYME_STATES:
                raise ValueError(
                    "enzyme_state must be unknown, active, zymogen or inactive"
                )
            self.enzyme_state = state
        else:
            if enzyme_state is not None:
                raise ValueError(
                    "Explicit enzyme state is only supported for models that require activation"
                )
            self.enzyme_state = "unknown"
        self.model = self.catalog_model(enzyme)
        self.dirichlet_pseudocount_total = float(data["dirichlet_pseudocount_total"])
        self.weights = _cached_merops_weights(enzyme, self.dirichlet_pseudocount_total)

    @staticmethod
    def catalog_model(enzyme="CTSL"):
        """Return source-scoped metadata without invoking an external tool.

        Parameters
        ----------
        enzyme : str, optional
            Exact enzyme gene symbol in ``("CTSL", "LGMN", "F2", "PLG")``.

        Returns
        -------
        CleavageModel
            Source-attributed quantitative model metadata.
        """
        if not isinstance(enzyme, str) or enzyme not in MEROPS_ENZYMES:
            raise ValueError(
                "MEROPSCleavage requires exact enzyme in %s; got %r"
                % (", ".join(MEROPS_ENZYMES), enzyme)
            )
        profile = load_merops_profiles()["profiles"][enzyme]
        return CleavageModel(
            name=f"merops-{enzyme.lower()}-pwm",
            version="matrix-sha256:" + profile["sha256"],
            enzyme=enzyme,
            uniprot=profile["uniprot"],
            species="Homo sapiens",
            compartments=tuple(profile["compartments"]),
            evidence="quantitative_model",
            references=MEROPS_REFERENCES[enzyme],
            assay=MEROPS_ASSAYS[enzyme],
            limitations=MEROPS_LIMITATIONS[enzyme],
            score_name="merops_log2_enrichment",
            score_units="sum of log2 Dirichlet-smoothed profile/background ratios",
            scored_endpoint="site_cleavage",
        )

    def predict(self, peptide):
        """Score every internal peptide bond with the P4-P4' MEROPS PWM.

        Parameters
        ----------
        peptide : str or PeptideInput
            Canonical unmodified linear L-peptide with assumed free termini.

        Returns
        -------
        CleavageResult
            Per-bond native log2 enrichment scores, or an explicit abstention
            with ``unsupported_reason`` when activation state, terminal
            chemistry, residue modifications, or peptide length fall outside
            the model's documented domain.
        """
        peptide = coerce_peptide(peptide)
        abstain_conditions: tuple[tuple[str, str], ...] = (
            (("enzyme_state", self.enzyme_state),) if self.requires_activation else ()
        )
        if self.requires_activation and self.enzyme_state != "active":
            return CleavageResult(
                peptide,
                self.model,
                unsupported_reason=(
                    f"This model requires explicitly active {self.model.enzyme}; "
                    f"supplied state is {self.enzyme_state}"
                ),
                conditions=(("enzyme_state", self.enzyme_state),),
            )
        if peptide.n_term != "free" or peptide.c_term != "free":
            return CleavageResult(
                peptide,
                self.model,
                unsupported_reason=(
                    "MEROPS PWM requires canonical sequence with assumed free termini"
                ),
                conditions=abstain_conditions,
            )
        if peptide.has_modifications:
            return CleavageResult(
                peptide,
                self.model,
                unsupported_reason=(
                    "MEROPS PWM requires unmodified canonical sequence without residue modifications"
                ),
                conditions=abstain_conditions,
            )
        if len(peptide.sequence) < 2:
            return CleavageResult(
                peptide,
                self.model,
                unsupported_reason="No internal peptide bond",
                conditions=abstain_conditions,
            )
        padded = "XXX" + peptide.sequence + "XXX"
        sites = []
        merops_id = self.profile["merops_id"]
        for bond in range(1, len(peptide.sequence)):
            context = padded[bond - 1:bond + 7]
            score = sum(
                self.weights[aa][pos]
                for pos, aa in enumerate(context)
                if aa != "X"
            )
            reason = f"MEROPS {merops_id} P4-P4prime PWM; context {context}"
            if "X" in context:
                reason += "; absent flanks contribute zero"
            sites.append(CleavageSite(bond, "scored", reason, score))
        conditions: tuple[tuple[str, str], ...] = (
            ("merops_id", merops_id),
            ("matrix_sha256", self.profile["sha256"]),
            ("bundled_data_sha256", DATA_SHA256),
            ("site_count", str(self.profile["site_count"])),
            ("dirichlet_pseudocount_total", str(self.dirichlet_pseudocount_total)),
            ("topology", "internal"),
        )
        if self.requires_activation:
            conditions += (("enzyme_state", self.enzyme_state),)
        return CleavageResult(peptide, self.model, tuple(sites), conditions=conditions)
