"""Bundled primary-assay P4-P4' subsite PWM protease cleavage models.

Derives Dirichlet-smoothed log2 residue-enrichment weights directly from
openly licensed primary experimental profiling datasets:

- ``kretz-f2-pwm``: Human alpha-thrombin (``F2``, UniProt ``P00734``) derived
  from Kretz, Tomberg et al. 2018 random NNK 6-mer NGS phage display counts
  (Zenodo 16787589, CC BY 4.0).
- ``mspms-klkb1-pwm``: Human plasma kallikrein (``KLKB1``, UniProt ``P03952``)
  derived from Leontovyc et al. 2018 / MassIVE ``MSV000081747`` multiplex
  substrate profiling by mass spectrometry (CC0 1.0 / CC BY 4.0).

Attribution, source SHA-256 digests, and license notices accompany the bundled
data in ``mhctools/data/protease_assay_pwms.json`` and
``mhctools/data/PROTEASE_ASSAY_PWMS_LICENSE.txt``.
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


DATA_SHA256 = "89e72ce2e96f191417cfcab506bd14bd6c0452b9270d8ca2d5e6cbd38a6fa1b1"
VALID_ENZYME_STATES = ("unknown", "active", "zymogen", "inactive")
PROTEASE_ASSAY_PWM_NAMES = ("kretz-f2-pwm", "mspms-klkb1-pwm")
PROTEASE_ASSAY_PWM_MODELS = {
    name: {"model_name": name}
    for name in PROTEASE_ASSAY_PWM_NAMES
}

PROTEASE_ASSAY_REFERENCES = {
    "kretz-f2-pwm": (
        "https://doi.org/10.1038/s41598-018-21021-9",
        "https://doi.org/10.5281/zenodo.16787588",
        "https://www.uniprot.org/uniprotkb/P00734/entry",
        "https://doi.org/10.1371/journal.pone.0031756",
    ),
    "mspms-klkb1-pwm": (
        "https://doi.org/10.1371/journal.pntd.0006446",
        "https://massive.ucsd.edu/ProteoSAFe/dataset.jsp?task=MSV000081747",
        "https://www.uniprot.org/uniprotkb/P03952/entry",
        "https://www.uniprot.org/uniprotkb/P01042/entry",
    ),
}

PROTEASE_ASSAY_ASSAYS = {
    "kretz-f2-pwm": (
        "Human alpha-thrombin (F2, 5 nM, pH 7.4) random NNK 6-mer NGS phage "
        "display profiling (Kretz, Tomberg et al. 2018; Zenodo 16787589, "
        "CC BY 4.0): 9,043 thrombin-specific enriched canonical hexamers "
        "(>=4x over unselected input and orthogonal ADAMTS13 control) "
        "EM/MAP-aligned across all six candidate P1 positions and scored as a "
        "Dirichlet-smoothed (beta=20) P4-P4' log2 enrichment PWM against the "
        "exact unselected NNK library background"
    ),
    "mspms-klkb1-pwm": (
        "Purified human plasma kallikrein (KLKB1, 17 nM, 10 mM Tris-HCl pH 8.0, "
        "0-240 min) multiplex substrate profiling by mass spectrometry (MSP-MS, "
        "Leontovyc et al. 2018; MassIVE MSV000081747, CC0 1.0): 99 cumulative "
        "cleavage sites (>10x over t=0, p<0.05) across 219 exact "
        "RealSequence-resolved 14-mer synthetic library peptides (2,847 assayed "
        "bonds), scored as a Dirichlet-smoothed (beta=20) P4-P4' log2 enrichment "
        "PWM against the exact position-specific 18-canonical-AA library "
        "background (excluding absent Cys and noncanonical norleucine)"
    ),
}

PROTEASE_ASSAY_LIMITATIONS = {
    "kretz-f2-pwm": (
        "Requires explicit enzyme_state='active'; prothrombin zymogen presence "
        "does not imply active thrombin. Sequence specificity log2 enrichment "
        "only; not calibrated cleavage probability, catalytic rate, or "
        "plasma/serum half-life. Absent terminal flanks contribute zero. "
        "Derived from linear random 6-mer phage display (EM/MAP-aligned across "
        "P4-P4'); does not model anion-binding exosites I/II, "
        "thrombomodulin/cofactor recruitment, sodium fast/slow equilibrium, "
        "antithrombin/serpin inhibition, folded-protein loop accessibility, or "
        "higher-order P2-Pro/P3'-Arg subsite cooperativity. Requires canonical "
        "unmodified sequence with assumed free termini."
    ),
    "mspms-klkb1-pwm": (
        "Requires explicit enzyme_state='active'; contact-system/FXIIa "
        "activation of plasma prekallikrein is not inferred from sequence. "
        "Sequence specificity log2 enrichment only; not calibrated cleavage "
        "probability, catalytic rate, or plasma/serum half-life. Absent "
        "terminal flanks contribute zero. The synthetic MSP-MS 14-mer library "
        "replaces canonical Met with noncanonical norleucine (Nle) and omits "
        "Cys; neither C nor canonical M was assayed, so both receive neutral "
        "0.0 log2 enrichment rather than substituting Nle for Met or "
        "fabricating penalties. Distinct from tissue kallikreins (KLK1 P06870, "
        "KLK6 Q92876) and schistosome SmSP2. Does not model C1-inhibitor/serpin "
        "balance, citrated vs contact-activated plasma, folded-protein "
        "accessibility, or subsite cooperativity. Requires canonical unmodified "
        "sequence with assumed free termini."
    ),
}


@lru_cache(maxsize=1)
def load_protease_assay_pwms():
    """Load and checksum-verify the bundled primary-assay protease PWM data.

    Returns
    -------
    dict
        Parsed JSON payload from ``mhctools/data/protease_assay_pwms.json``.

    Raises
    ------
    ValueError
        If the bundled JSON fails SHA-256 verification.
    """
    return load_json_resource(
        "protease_assay_pwms.json",
        expected_sha256=DATA_SHA256,
        error_message="Protease assay PWM data checksum mismatch",
    )


def parse_pwm_count_matrix(
    raw,
    expected_sha256,
    *,
    expected_column_totals=None,
    label="protease assay",
):
    """Parse and validate a checksummed 20-by-8 P4-P4' count matrix string.

    Parameters
    ----------
    raw : str
        Whitespace-delimited table with one row per canonical amino acid and
        eight numeric columns ordered ``P4..P4'``.
    expected_sha256 : str
        Expected lowercase hexadecimal SHA-256 digest of ``raw`` (UTF-8).
    expected_column_totals : Sequence of float, optional
        Optional 8-element sequence of column sums to verify against ``raw``.
    label : str, optional
        Human-readable label included in validation error messages.

    Returns
    -------
    tuple[dict[str, tuple[float, ...]], list[float]]
        Parsed mapping ``{aa: (c0, ..., c7)}`` and the 8 column totals.

    Raises
    ------
    ValueError
        If the checksum, dimensions, residue set, count values, or column
        totals are invalid.
    """
    if hashlib.sha256(raw.encode("utf-8")).hexdigest() != expected_sha256:
        raise ValueError(f"{label} raw matrix checksum mismatch")

    counts = {}
    for line in raw.splitlines():
        if not line.strip():
            continue
        fields = line.split()
        if len(fields) != 9:
            raise ValueError(
                f"Expected residue code followed by eight P4-P4' counts in {label} matrix"
            )
        aa = fields[0]
        if aa in counts:
            raise ValueError(f"Duplicate residue row {aa!r} in {label} count matrix")
        row_values = tuple(float(value) for value in fields[1:])
        if any(not math.isfinite(v) or v < 0.0 for v in row_values):
            raise ValueError(f"Invalid count value for residue {aa!r} in {label} matrix")
        counts[aa] = row_values

    if set(counts) != CANONICAL_AMINO_ACIDS:
        raise ValueError(
            f"Expected all 20 canonical amino acids in {label} count matrix"
        )

    col_totals = [
        sum(counts[aa][pos] for aa in counts)
        for pos in range(8)
    ]
    if expected_column_totals is not None:
        expected = [float(v) for v in expected_column_totals]
        if len(expected) != 8 or expected != col_totals:
            raise ValueError(f"{label} column_totals do not match parsed raw counts")
    return counts, col_totals


def assay_pwm_weights(profile, dirichlet_pseudocount_total=20.0):
    """Compute Dirichlet-smoothed log2 enrichment weights for an assay P4-P4' PWM.

    Supports both global background residue frequencies
    (``profile["background_frequencies"]``) and exact position-specific
    background count matrices (``profile["background_raw_counts"]`` +
    ``profile["background_sha256"]``). Amino acids listed in
    ``profile["unassayed_amino_acids"]`` (for example ``C`` and canonical ``M``
    in norleucine-substituted MSP-MS libraries) are validated to have zero
    observed and background counts and are assigned neutral ``0.0`` weights
    rather than fabricated penalties or noncanonical substitutions.

    For each assayed amino acid ``aa`` at subsite position ``pos`` (``0..7``
    corresponding to ``P4..P4'``), the posterior frequency is
    ``p(aa, pos) = (count[aa][pos] + beta * bg[aa][pos]) / (col_total[pos] + beta)``
    with total Dirichlet pseudocount ``beta = dirichlet_pseudocount_total``, and
    the weight is ``log2(p(aa, pos) / bg[aa][pos])``.

    Parameters
    ----------
    profile : Mapping
        One profile entry from :func:`load_protease_assay_pwms`.
    dirichlet_pseudocount_total : float, optional
        Total Dirichlet pseudocount mass ``beta`` (default ``20.0``).

    Returns
    -------
    MappingProxyType
        Read-only mapping from all 20 canonical amino acid codes to 8-tuples of
        finite ``float`` log2 enrichment weights ordered ``P4..P4'``.

    Raises
    ------
    ValueError
        If checksums, dimensions, unassayed residue invariants, background
        specifications, or derived weights are invalid.
    """
    if isinstance(dirichlet_pseudocount_total, bool):
        raise ValueError("dirichlet_pseudocount_total must be a positive finite number")
    beta = float(dirichlet_pseudocount_total)
    if not math.isfinite(beta) or beta <= 0.0:
        raise ValueError("dirichlet_pseudocount_total must be a positive finite number")

    unassayed_list = profile.get("unassayed_amino_acids", ())
    unassayed = frozenset(unassayed_list)
    if len(unassayed) != len(unassayed_list) or not (unassayed <= CANONICAL_AMINO_ACIDS):
        raise ValueError("unassayed_amino_acids must contain distinct canonical amino acids")
    assayed = CANONICAL_AMINO_ACIDS - unassayed
    if not assayed:
        raise ValueError("At least one canonical amino acid must be assayed")

    counts, col_totals = parse_pwm_count_matrix(
        profile["raw_counts"],
        profile["sha256"],
        expected_column_totals=profile.get("column_totals"),
        label="protease assay",
    )
    for aa in unassayed:
        if any(v != 0.0 for v in counts[aa]):
            raise ValueError(
                f"Unassayed amino acid {aa!r} must have zero counts in raw_counts"
            )

    has_bg_counts = "background_raw_counts" in profile
    has_bg_freqs = "background_frequencies" in profile
    if has_bg_counts == has_bg_freqs:
        raise ValueError(
            "Profile must specify exactly one of background_raw_counts or background_frequencies"
        )

    bg_by_pos: dict[str, tuple[float, ...]] = {}
    if has_bg_counts:
        bg_counts, bg_totals = parse_pwm_count_matrix(
            profile["background_raw_counts"],
            profile["background_sha256"],
            expected_column_totals=profile.get("background_column_totals"),
            label="protease assay background",
        )
        for aa in unassayed:
            if any(v != 0.0 for v in bg_counts[aa]):
                raise ValueError(
                    f"Unassayed amino acid {aa!r} must have zero counts in background_raw_counts"
                )
        for aa in assayed:
            row_freqs = []
            for pos in range(8):
                if bg_totals[pos] <= 0.0 or bg_counts[aa][pos] <= 0.0:
                    raise ValueError(
                        f"Assayed amino acid {aa!r} requires positive background count at position {pos}"
                    )
                row_freqs.append(bg_counts[aa][pos] / bg_totals[pos])
            bg_by_pos[aa] = tuple(row_freqs)
    else:
        bg_map = profile["background_frequencies"]
        if set(bg_map) != assayed:
            raise ValueError(
                "background_frequencies keys must match the set of assayed canonical amino acids"
            )
        total_bg = 0.0
        for aa in assayed:
            bg_val = float(bg_map[aa])
            if not math.isfinite(bg_val) or bg_val <= 0.0:
                raise ValueError(
                    f"Background frequency for {aa!r} must be positive and finite"
                )
            total_bg += bg_val
            bg_by_pos[aa] = (bg_val,) * 8
        if abs(total_bg - 1.0) > 1e-4:
            raise ValueError(
                f"background_frequencies must sum to 1.0 (got {total_bg:.6f})"
            )

    weights = {}
    for aa in sorted(CANONICAL_AMINO_ACIDS):
        if aa in unassayed:
            weights[aa] = (0.0,) * 8
            continue
        row_values = counts[aa]
        aa_bg = bg_by_pos[aa]
        aa_weights = []
        for pos, count in enumerate(row_values):
            bg = aa_bg[pos]
            posterior = (count + beta * bg) / (col_totals[pos] + beta)
            weight = math.log2(posterior / bg)
            if not math.isfinite(weight):
                raise ValueError(
                    f"Nonfinite PWM weight for residue {aa!r} at position {pos}"
                )
            aa_weights.append(weight)
        weights[aa] = tuple(aa_weights)
    return MappingProxyType(weights)


@lru_cache(maxsize=16)
def _cached_assay_pwm_weights(model_name, beta):
    data = load_protease_assay_pwms()
    return assay_pwm_weights(data["profiles"][model_name], beta)


class ProteaseAssayPWM(QuantitativeCleavageMixin):
    """Score bundled primary-assay P4-P4' protease specificity PWMs.

    Parameters
    ----------
    model_name : str, optional
        Exact bundled model name: ``"kretz-f2-pwm"`` (human alpha-thrombin
        ``F2`` from Kretz/Tomberg 2018 NNK 6-mer phage display, Zenodo
        16787589) or ``"mspms-klkb1-pwm"`` (human plasma kallikrein ``KLKB1``
        from Leontovyc et al. 2018 / MassIVE ``MSV000081747`` MSP-MS).
        Defaults to ``"kretz-f2-pwm"``.
    enzyme_state : str or None, optional
        Activation state for activation-gated models: one of ``"unknown"``,
        ``"active"``, ``"zymogen"``, or ``"inactive"`` (defaults to
        ``"unknown"`` when ``None``). Both ``kretz-f2-pwm`` and
        ``mspms-klkb1-pwm`` require ``enzyme_state="active"``.

    Notes
    -----
    Native scores sum Dirichlet-smoothed log2 enrichment weights across the
    eight ``P4..P4'`` positions flanking each internal peptide bond. Scores
    reflect sequence specificity in the cited primary profiling assay, not
    calibrated cleavage probabilities, catalytic rates, or plasma/serum
    half-lives. Absent terminal flanks contribute zero. For ``mspms-klkb1-pwm``,
    ``C`` and canonical ``M`` were not assayed in the norleucine-substituted
    MSP-MS library and contribute neutral ``0.0`` (flagged in each affected
    site's ``reason``).
    """

    def __init__(self, model_name="kretz-f2-pwm", *, enzyme_state=None):
        if not isinstance(model_name, str) or model_name not in PROTEASE_ASSAY_PWM_NAMES:
            raise ValueError(
                "ProteaseAssayPWM requires exact model_name in %s; got %r"
                % (", ".join(PROTEASE_ASSAY_PWM_NAMES), model_name)
            )
        data = load_protease_assay_pwms()
        profile = data["profiles"][model_name]
        self.model_name = model_name
        self.enzyme = profile["enzyme"]
        self.profile = profile
        self.unassayed_amino_acids = tuple(profile.get("unassayed_amino_acids", ()))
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
        self.model = self.catalog_model(model_name)
        self.dirichlet_pseudocount_total = float(data["dirichlet_pseudocount_total"])
        self.weights = _cached_assay_pwm_weights(model_name, self.dirichlet_pseudocount_total)

    @staticmethod
    def catalog_model(model_name="kretz-f2-pwm"):
        """Return source-scoped metadata without invoking an external tool.

        Parameters
        ----------
        model_name : str, optional
            Exact model name in ``("kretz-f2-pwm", "mspms-klkb1-pwm")``.

        Returns
        -------
        CleavageModel
            Source-attributed quantitative model metadata.
        """
        if not isinstance(model_name, str) or model_name not in PROTEASE_ASSAY_PWM_NAMES:
            raise ValueError(
                "ProteaseAssayPWM requires exact model_name in %s; got %r"
                % (", ".join(PROTEASE_ASSAY_PWM_NAMES), model_name)
            )
        profile = load_protease_assay_pwms()["profiles"][model_name]
        return CleavageModel(
            name=model_name,
            version="matrix-sha256:" + profile["sha256"],
            enzyme=profile["enzyme"],
            uniprot=profile["uniprot"],
            species="Homo sapiens",
            compartments=tuple(profile["compartments"]),
            evidence="quantitative_model",
            references=PROTEASE_ASSAY_REFERENCES[model_name],
            assay=PROTEASE_ASSAY_ASSAYS[model_name],
            limitations=PROTEASE_ASSAY_LIMITATIONS[model_name],
            score_name="assay_pwm_log2_enrichment",
            score_units="sum of log2 Dirichlet-smoothed profile/background ratios",
            scored_endpoint="site_cleavage",
        )

    def predict(self, peptide):
        """Score every internal peptide bond with the P4-P4' primary-assay PWM.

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
                    "Primary-assay protease PWM requires canonical sequence with assumed free termini"
                ),
                conditions=abstain_conditions,
            )
        if peptide.has_modifications:
            return CleavageResult(
                peptide,
                self.model,
                unsupported_reason=(
                    "Primary-assay protease PWM requires unmodified canonical sequence without residue modifications"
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
        unassayed_set = frozenset(self.unassayed_amino_acids)
        sites = []
        for bond in range(1, len(peptide.sequence)):
            context = padded[bond - 1:bond + 7]
            score = sum(
                self.weights[aa][pos]
                for pos, aa in enumerate(context)
                if aa != "X"
            )
            reason = f"{self.model_name} P4-P4prime PWM; context {context}"
            if "X" in context:
                reason += "; absent flanks contribute zero"
            if unassayed_set:
                seen_unassayed = sorted({aa for aa in context if aa in unassayed_set})
                if seen_unassayed:
                    reason += (
                        "; unassayed residue(s) "
                        + ",".join(seen_unassayed)
                        + " contribute zero"
                    )
            sites.append(CleavageSite(bond, "scored", reason, score))
        conditions: tuple[tuple[str, str], ...] = (
            ("model_name", self.model_name),
            ("source_record", self.profile["source_record"]),
            ("matrix_sha256", self.profile["sha256"]),
            ("bundled_data_sha256", DATA_SHA256),
            ("site_count", str(self.profile["site_count"])),
            ("dirichlet_pseudocount_total", str(self.dirichlet_pseudocount_total)),
            ("topology", "internal"),
        )
        if "background_sha256" in self.profile:
            conditions += (("background_sha256", self.profile["background_sha256"]),)
        if self.unassayed_amino_acids:
            conditions += (("unassayed_amino_acids", ",".join(self.unassayed_amino_acids)),)
        if self.requires_activation:
            conditions += (("enzyme_state", self.enzyme_state),)
        return CleavageResult(peptide, self.model, tuple(sites), conditions=conditions)
