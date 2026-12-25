"""Curated human peptidase recognition rules and model selection.

Rules flag partial substrate-recognition patterns, not enzyme activity,
probabilities or whole-peptide stability. Every rule retains its scope.
"""

from dataclasses import dataclass, replace
import re
from typing import Optional, Tuple

from .cleavage import (
    CleavageModel, CleavageResult, CleavageSite, coerce_peptide)
from .dpp4 import DPP4qPISA
from .substrate_reference import substrate_references


@dataclass(frozen=True)
class PeptidaseMotif:
    """A partial specificity rule with explicit terminal or internal topology."""

    model: CleavageModel
    topology: str
    removed: int
    left: str
    right: str
    min_length: int = 2
    max_length: Optional[int] = None
    n_chemistry: Tuple[str, ...] = ("free",)
    c_chemistry: Tuple[str, ...] = ("free",)
    requires_activation: bool = False
    enzyme_state: str = "unknown"

    def __post_init__(self):
        if self.model.evidence != "motif_rule" or not self.model.rule:
            raise ValueError("A peptidase motif needs a model with a rule description")
        if self.topology not in ("n_terminal", "c_terminal", "internal"):
            raise ValueError("Unknown cleavage topology")
        if type(self.removed) is not int or self.removed < 0:
            raise ValueError("removed must be a nonnegative integer")
        if type(self.min_length) is not int or self.min_length < 2:
            raise ValueError("min_length must be at least two")
        if self.topology == "internal" and self.removed:
            raise ValueError("Internal rules do not remove a terminal fragment")
        if (self.topology != "internal" and
                (self.removed < 1 or self.min_length <= self.removed)):
            raise ValueError("Terminal rule must leave a peptide bond to assess")
        if (self.max_length is not None and
                (type(self.max_length) is not int or self.max_length < self.min_length)):
            raise ValueError("max_length must be at least min_length")
        re.compile(self.left)
        re.compile(self.right)
        if self.enzyme_state not in ("unknown", "active", "zymogen", "inactive"):
            raise ValueError("enzyme_state must be unknown, active, zymogen or inactive")

    def predict(self, peptide):
        """Assess eligible bonds; a non-match is not evidence of resistance."""
        peptide = coerce_peptide(peptide)
        seq = peptide.sequence
        reason = None
        conditions = (("enzyme_state", self.enzyme_state),) if self.requires_activation else ()
        if self.requires_activation and self.enzyme_state != "active":
            reason = "This rule requires explicitly active %s; supplied state is %s" % (
                self.model.enzyme, self.enzyme_state)
        elif peptide.n_term not in self.n_chemistry or peptide.c_term not in self.c_chemistry:
            reason = "Terminal chemistry is outside this rule's documented input domain"
        elif len(seq) < self.min_length:
            reason = "Rule requires at least %d residues" % self.min_length
        elif self.max_length is not None and len(seq) > self.max_length:
            reason = "Rule is limited to peptides of at most %d residues" % self.max_length
        if reason:
            return CleavageResult(peptide, self.model, unsupported_reason=reason, conditions=conditions)
        if self.topology == "n_terminal":
            bonds = (self.removed,)
        elif self.topology == "c_terminal":
            bonds = (len(seq) - self.removed,)
        else:
            bonds = range(1, len(seq))
        assert self.model.rule is not None
        sites = []
        for bond in bonds:
            match = (re.search(self.left + "$", seq[:bond]) is not None and
                     re.match(self.right, seq[bond:]) is not None)
            sites.append(CleavageSite(
                bond, "matched" if match else "not_matched", self.model.rule))
        return CleavageResult(peptide, self.model, tuple(sites), conditions=conditions)


def motif_rule(*, name, enzyme, references, topology, assay, limitations,
               left=None, right=None, strictness=None, basis=None,
               accession=None, compartments=(),
               description=None, removed=0, species="Homo sapiens", version="1",
               min_length=None, max_length=None, n_chemistry=("free",),
               c_chemistry=("free",), requires_activation=False,
               enzyme_state="unknown"):
    """Create a sourced per-bond motif predictor without registry changes.

    ``left`` and ``right`` are Python regexes for residues before and after a
    candidate bond; ``None`` leaves that flank unconstrained. ``topology`` is
    ``internal``, ``n_terminal`` or ``c_terminal``; terminal rules also give
    ``removed``. Supply cited ``references``, the assay and limitations.
    An optional source-backed
    ``strictness`` grade is ``required``, ``preferred`` or ``permissive``.
    The returned predictor accepts strings and ``PeptideInput`` records.
    ``strictness`` interprets the evidence but does not change the binary
    pattern mask or supply a cleavage probability.
    """
    left = "" if left is None else left
    right = "" if right is None else right
    if isinstance(references, str):
        references = (references,)
    if not assay or not limitations:
        raise ValueError("A motif rule needs its assay and limitations")
    if min_length is None:
        min_length = max(2, removed + 1)
    if description is None:
        description = "%s|%s" % (left, right)
    source_urls = tuple(references)
    if accession is not None:
        source_urls += ("https://www.uniprot.org/uniprotkb/%s/entry" % accession,)
    metadata = CleavageModel(
        name=name, version=version, enzyme=enzyme, uniprot=accession,
        species=species, compartments=compartments, evidence="motif_rule",
        references=source_urls,
        assay=assay,
        limitations=limitations + " Partial specificity rule; no kinetic or matrix calibration.",
        motif_strictness=strictness, strictness_basis=basis, rule=description)
    return PeptidaseMotif(
        metadata, topology, removed, left, right,
        min_length=min_length, max_length=max_length,
        n_chemistry=n_chemistry, c_chemistry=c_chemistry,
        requires_activation=requires_activation, enzyme_state=enzyme_state)


_RULES = (
    motif_rule(name="dpp4-p1-pro-ala", enzyme="DPP4", accession="P27487",
          compartments=("extracellular", "plasma", "serum"),
          references="https://doi.org/10.1515/bc.2011.028",
          topology="n_terminal", removed=2, left=".[PA]", right=".",
          description="Exposed N-terminal X-(Pro/Ala)|X preference",
          assay="Purified human DPP4 peptide-derivative kinetics, including short reporters and NPY analogues",
          limitations="Pro/Ala is a preference, not a required gate: Ser and other P1 residues can be cleaved. "
          "Short reporter substrates and full peptides have different relative rates; no time scale follows from a match.",
          c_chemistry=("free", "amidated"),
          strictness="preferred",
          basis="Kühn-Wache et al. measured strong Pro/Ala preference in short derivatives "
                "but divergent rates in longer NPY analogues."),
    motif_rule(name="dpp4-p1prime-nonpro", enzyme="DPP4", accession="P27487",
          compartments=("extracellular", "plasma", "serum"),
          references="https://doi.org/10.1038/s44320-024-00071-4",
          topology="n_terminal", removed=2, left="..", right="[^P]",
          description="Exposed N-terminal X-X|non-Pro preference",
          assay="Purified human DPP4 qPISA peptide validation",
          limitations="Tested peptides with P1-prime Pro yielded no product, but this is not "
          "a universal kinetic veto or a calibrated probability. P1 Ser/Thr can be cleaved.",
          c_chemistry=("free", "amidated"),
          strictness="preferred",
          basis="Gudipati et al. observed no product for tested P1-prime Pro peptides while "
                "other P1 residues including Ser/Thr were cleaved."),
    motif_rule(name="app1-xp", enzyme="XPNPEP1", accession="Q9NQW7", compartments=("cytosol",),
          references=("https://pubmed.ncbi.nlm.nih.gov/11106490/", "https://doi.org/10.1074/jbc.M710274200"),
          topology="n_terminal", removed=1, left=".", right="P", description="Exposed N-terminal X|Pro",
          assay="Recombinant human cytosolic aminopeptidase P; RPP and bradykinin hydrolysis",
          limitations="Removes the first residue. Manganese dependence and full substrate context affect activity; "
          "distinct from extracellular XPNPEP2 and dipeptidyl processing.",
          strictness="required",
          basis="Aminopeptidase P is defined by hydrolysis of the X-Pro bond; the source reports "
                "the recombinant human cytosolic enzyme hydrolysing the X-Pro bond of bradykinin "
                "and substance P."),
    motif_rule(name="tpp2-tripeptidyl", enzyme="TPP2", accession="P29144", compartments=("cytosol",),
          references=("https://doi.org/10.4049/jimmunol.169.8.4161",),
          topology="n_terminal", removed=3, left="..[^P]", right="[^P]", description="Exposed tripeptide with non-Pro P1 and P1-prime",
          assay="Immunopurified human TPP2 processing of RU1 antigen precursors",
          limitations="Partial proline constraint, not proof of turnover for every matching peptide. "
          "Assembly, other residues and longer substrate context are unmodeled. "
          "Not bacterial Xaa-Xaa-Pro tripeptidase specificity and not an endopeptidase model.",
          min_length=4,
          strictness="permissive",
          basis="Removing an N-terminal tripeptide is this enzyme's topology, not a selective "
                "substrate rule. The proline constraints are partial and the source does not "
                "establish turnover of every matching peptide."),
    motif_rule(name="npepps-n-terminal", enzyme="NPEPPS", accession="P55786", compartments=("cytosol",),
          references=("https://doi.org/10.4049/jimmunol.169.8.4161",),
          topology="n_terminal", removed=1, left="[^GP]", right="[^GP]", description="Exposed first bond lacking poor Gly/Pro contexts",
          assay="Human puromycin-sensitive aminopeptidase processing of RU1 precursors",
          limitations="Broad, low-specificity context flag only. Gly-containing bonds can be slowly cleaved; "
          "non-matches do not establish resistance. Other residues, competing aminopeptidases "
          "and full precursor sequence affect processing.",
          strictness="permissive",
          basis="Puromycin-sensitive aminopeptidase acts broadly; the Gly/Pro exclusion is a weak "
                "context flag and Gly-containing bonds can still be cleaved slowly."),
    motif_rule(name="ace-dipeptidyl", enzyme="ACE", accession="P12821", compartments=("plasma", "serum", "extracellular"),
          references=("https://doi.org/10.1042/BJ20040634", "https://doi.org/10.1038/srep13742"),
          topology="c_terminal", removed=2, left=".", right="[^P][^DE]", description="Free C-terminal dipeptide: non-Pro followed by non-Asp/Glu",
          assay="Human ACE dipeptide hydrolysis; angiotensins and N-acetyl-SDKP",
          limitations="Ordinary dipeptide recognition only. Domain, chloride, concentration and context affect activity. "
          "Exceptional endopeptide/tripeptide cleavage (including amidated substance P) is omitted.",
          min_length=3, n_chemistry=("free", "acetylated"),
          strictness="required",
          basis="Within the ordinary dipeptidyl-carboxypeptidase route the source's angiotensin "
                "series requires a free C-terminal dipeptide with non-Pro at P1-prime. "
                "Exceptional endopeptidase cleavages are outside this rule."),
    motif_rule(name="mme-hydrophobic", enzyme="MME", accession="P08473", compartments=("extracellular",),
          references=("https://pubmed.ncbi.nlm.nih.gov/6349683/", "https://pubmed.ncbi.nlm.nih.gov/2417254/"),
          topology="internal", removed=0, left=".", right="[FILY]", description="Selected hydrophobic P1-prime preference: Phe/Ile/Leu/Tyr",
          assay="Purified human kidney neprilysin cleavage of enkephalin, kinins and angiotensins",
          limitations="Incomplete preference flag; whole sequence affects site selection. Other residues can be cleaved. "
          "The 2-30-residue input scope is conservative, not an absolute enzyme size cutoff. "
          "Membrane exposure and circulating activity are unmodeled.",
          max_length=30, c_chemistry=("free", "amidated"),
          strictness="preferred",
          basis="The source reports a preference for hydrophobic residues after the scissile "
                "bond, and other residues are also cleaved, so a non-match is weak evidence."),
    motif_rule(name="cpb2-basic", enzyme="CPB2", accession="Q96IY4", compartments=("plasma", "serum", "extracellular"),
          references=("https://doi.org/10.1074/jbc.274.49.35046", "https://pmc.ncbi.nlm.nih.gov/articles/PMC2613638/"),
          topology="c_terminal", removed=1, left=".", right="[KR]", description="Activated CPB2 removal of free C-terminal Lys/Arg",
          assay="Human plasma-derived active TAFI/CPB2 peptide hydrolysis",
          limitations="Requires explicit enzyme_state=active. Zymogen abundance does not establish active enzyme. "
          "Activation, spontaneous inactivation, inhibitors and serum clotting effects are unmodeled.",
          requires_activation=True,
          strictness="required",
          basis="Basic carboxypeptidase activity requires a free C-terminal Lys or Arg. The grade "
                "covers recognition only and still presumes an explicitly activated enzyme."),
    motif_rule(name="cpn-basic", enzyme="CPN1", accession="P15169", compartments=("plasma", "serum", "extracellular"),
          references=("https://doi.org/10.1016/0003-9861(75)90104-6",),
          topology="c_terminal", removed=1, left=".", right="[KR]", description="Free C-terminal Lys/Arg removal",
          assay="Human plasma CPN peptide-substrate assays",
          limitations="Penultimate residues affect rates; Lys and Arg are not kinetically equivalent.",
          strictness="required",
          basis="Carboxypeptidase N removes a free C-terminal Lys or Arg; penultimate residues "
                "change the rate but not the requirement."),
    motif_rule(name="app2-xp", enzyme="XPNPEP2", accession="O43895", compartments=("plasma", "extracellular"),
          references=("https://pubmed.ncbi.nlm.nih.gov/15361070/",),
          topology="n_terminal", removed=1, left=".", right="P", description="Exposed N-terminal X|Pro",
          assay="Recombinant human membrane aminopeptidase P and kinin substrates",
          limitations="Removes the FIRST residue; this is not DPP-like dipeptide removal.",
          strictness="required",
          basis="Aminopeptidase P is defined by hydrolysis of the X-Pro bond; the source's kinin "
                "substrates all carry proline in the second position."),
    motif_rule(name="fap-dipeptidyl", enzyme="FAP", accession="Q12884", compartments=("extracellular", "plasma"),
          references=("https://pubmed.ncbi.nlm.nih.gov/16410248/",
                      "https://doi.org/10.1111/j.1742-4658.2011.08051.x"),
          topology="n_terminal", removed=2, left=".[AP]", right="[^P]",
          description="Exposed N-terminal X-Ala/Pro|non-Pro",
          assay="Purified human FAP dipeptide substrate profiling and 0.2 micromolar FAP parent-loss assay",
          limitations="Ala substrates were much slower than Pro substrates in the measured cohort. "
          "Dipeptidyl activity only; P2 preferences and whole-peptide context omitted.",
          min_length=3, version="2",
          strictness="preferred",
          basis="Purified human FAP removed N-terminal X-Ala from GLP-1, GLP-2, GIP, PHM "
                "and GRF as well as X-Pro from four neuropeptides; neither pattern proves "
                "turnover of an unseen peptide."),
    motif_rule(name="fap-endo-gp", enzyme="FAP", accession="Q12884", compartments=("extracellular", "plasma"),
          references=("https://pubmed.ncbi.nlm.nih.gov/16480718/",
           "https://pubmed.ncbi.nlm.nih.gov/16410248/",
           "https://pubmed.ncbi.nlm.nih.gov/22750443/"),
          topology="internal", removed=0, left="GP", right="[^P]", description="Gly-Pro|non-Pro endopeptidase recognition",
          assay="Human FAP substrate profiling around alpha-2-antiplasmin cleavage site",
          limitations="P3 preferences and accessibility omitted; independent of dipeptidyl activity.",
          min_length=3, n_chemistry=("free", "acetylated"),
          strictness="required",
          basis="The source's endopeptidase profiling establishes Gly-Pro before the scissile "
                "bond and a non-proline after it; P3 preferences and accessibility remain "
                "unmodeled."),
    motif_rule(name="enpep-acidic", enzyme="ENPEP", accession="Q07075", compartments=("extracellular",),
          references=("https://pubmed.ncbi.nlm.nih.gov/23888046/",),
          topology="n_terminal", removed=1, left="[DE]", right=".", description="Exposed N-terminal Asp/Glu|X",
          assay="Human aminopeptidase A structural/substrate specificity experiments",
          limitations="Calcium-dependent preference; enzyme exposure and calcium are not modeled.",
          strictness="preferred",
          basis="Aminopeptidase A prefers an acidic N-terminal residue and the preference is "
                "calcium dependent, so a non-match does not exclude slower cleavage."),
    motif_rule(name="anpep-ala", enzyme="ANPEP", accession="P15144", compartments=("extracellular",),
          references=("https://pubmed.ncbi.nlm.nih.gov/22932899/",),
          topology="n_terminal", removed=1, left="A", right=".", description="Preferred N-terminal Ala|X",
          assay="Human aminopeptidase N structural/biochemical specificity",
          limitations="Only an Ala preference flag. Broad alternative substrates and X-Pro dipeptide removal omitted.",
          strictness="permissive",
          basis="Aminopeptidase N acts broadly; alanine is a favoured first residue but many "
                "other N-termini are cleaved, so a match adds little."),
    motif_rule(name="dpp8-xp-xa", enzyme="DPP8", accession="Q6V1X1", compartments=("cytosol",),
          references=("https://pubmed.ncbi.nlm.nih.gov/11012666/",
           "https://pmc.ncbi.nlm.nih.gov/articles/PMC3656252/"),
          topology="n_terminal", removed=2, left=".[PA]", right="[^P]", description="Exposed X-(Pro/Ala)|non-Pro",
          assay="Human DPP8 biochemical characterization and substrate degradomics",
          limitations="Qualitative rule only; DPP4 and C. elegans DPF-3 coefficients are inapplicable.",
          min_length=3,
          strictness="required",
          basis="Dipeptidyl peptidase activity requires proline or alanine in the second "
                "position; the source's degradomics substrates share that constraint."),
    motif_rule(name="dpp9-xp-xa", enzyme="DPP9", accession="Q86TI2", compartments=("cytosol",),
          references=("https://pubmed.ncbi.nlm.nih.gov/19667070/",
           "https://pmc.ncbi.nlm.nih.gov/articles/PMC3656252/"),
          topology="n_terminal", removed=2, left=".[PA]", right="[^P]", description="Exposed X-(Pro/Ala)|non-Pro",
          assay="Human DPP9 peptide/antigen processing assays and substrate degradomics",
          limitations="Shared recognition pattern with DPP8 does not imply identical substrate rates.",
          min_length=3,
          strictness="required",
          basis="Dipeptidyl peptidase activity requires proline or alanine in the second "
                "position; the source's antigen-processing and degradomics substrates share that "
                "constraint."),
    motif_rule(name="prep-pro", enzyme="PREP", accession="P48147", compartments=("cytosol", "extracellular", "serum"),
          references=("https://pubmed.ncbi.nlm.nih.gov/22750443/",),
          topology="internal", removed=0, left=".P", right=".", description="Internal post-proline X-Pro|X recognition",
          assay="Recombinant human POP/FAP peptide substrate profiling",
          limitations="Conservative 4-30-residue model domain; not an absolute enzyme size cutoff. "
          "Weaker non-Pro cleavage and flanking charge preferences omitted; abundance unmodeled.",
          min_length=4, max_length=30,
          strictness="required",
          basis="Prolyl oligopeptidase requires proline before the scissile bond; documented "
                "weaker non-proline cleavage is outside this rule's scope."),
    motif_rule(name="erap2-basic", enzyme="ERAP2", accession="Q6P179", compartments=("er",),
          references=("https://pubmed.ncbi.nlm.nih.gov/12799365/",
           "https://pubmed.ncbi.nlm.nih.gov/26381406/"),
          topology="n_terminal", removed=1, left="[RK]", right=".", description="Preferred exposed N-terminal Arg/Lys|X",
          assay="Human ERAP2 biochemical specificity and peptide-complex structures",
          limitations="A basic-residue preference flag only; length, allotype and internal sequence affect trimming.",
          strictness="preferred",
          basis="The source reports a basic-residue preference at the N terminus rather than a "
                "requirement; ERAP2 trims many other residues more slowly."),
    motif_rule(name="klkb1-extended", enzyme="KLKB1", accession="P03952",
          compartments=("plasma", "serum", "extracellular"),
          references=("https://doi.org/10.1074/mcp.M500004-MCP200",
                      "https://www.seas.upenn.edu/~diamond/Pubs/2006_Gosalia_Biotech_Bioeng.pdf",
                      "https://doi.org/10.1371/journal.pntd.0006446"),
          topology="internal", removed=0, left="[FYLV][RK]", right=".",
          description="Activated human KLKB1 P2 Phe/Tyr/Leu/Val + P1 Arg/Lys preference",
          assay="Purified human plasma kallikrein (KLKB1) P1-fixed fluorogenic microarrays, "
                "activated human plasma profiling, and human KLKB1 MSP-MS comparator (pH 8.0)",
          limitations="Requires explicit enzyme_state='active' (contact-system/FXIIa activation "
                "of plasma prekallikrein). Citrated, recalcified, contact-activated plasma and "
                "serum differ sharply in active KLKB1 and inhibitor balance. Fixed-P1 fluorogenic "
                "libraries omit prime-side specificity; neither FR alone nor every Arg/Lys bond "
                "establishes cleavage. Distinct from tissue kallikreins (KLK1 P06870, KLK6 Q92876) "
                "and schistosome SmSP2.",
          min_length=4, requires_activation=True,
          strictness="preferred",
          basis="Gosalia et al. 2005 and the 2018 human plasma kallikrein MSP-MS comparator "
                "report P1 Arg/Lys preference paired with hydrophobic/aromatic P2 (classically "
                "Phe in kininogen PFR|S and P-F-R-AMC), while native substrates can also cleave "
                "other P2 contexts such as kininogen MKR|P."),
    motif_rule(name="prtn3-extended", enzyme="PRTN3", accession="P24158",
          compartments=("extracellular",),
          references=("https://doi.org/10.3389/fimmu.2018.02387",
                      "https://pmc.ncbi.nlm.nih.gov/articles/PMC7014372/"),
          topology="internal", removed=0, left="[VLIA][VAT]", right=".",
          description="Activated human PRTN3 aliphatic P2 + P1 Val/Ala/Thr extended preference",
          assay="Purified human neutrophil proteinase 3 (PRTN3/hPR-3) phage display, chromogenic "
                "substrates, and recombinant 2xTrx linker cleavage in PBS pH 7.2 (Fu et al. 2018)",
          limitations="Requires explicit enzyme_state='active'; inflammatory neutrophil/NET "
                "exposure and serpin inhibition are unmodeled and no ubiquitous serum activity is "
                "assumed. Distinct from human ELANE (P08246), CTSG (P08311), and Xenopus PR3. "
                "PRTN3 has ~40x lower mass-specific activity than hNE on VLLVSEVL and tolerates "
                "up to 4% SDS; SDS-enhanced cleavage is an assay condition, not a physiological "
                "prediction. Intact folded proteins can resist cleavage despite sequence motifs.",
          min_length=4, requires_activation=True,
          strictness="preferred",
          basis="Fu et al. 2018 showed human PRTN3 prefers Val and Ala (and accepts Thr) at P1 "
                "within aliphatic surroundings while tolerating aromatic/acidic P1-prime residues "
                "and cleaving P1 Ile more weakly than hNE; Fu et al. 2020 showed folded intact "
                "cytokines can resist cleavage."),
    motif_rule(name="elane-extended", enzyme="ELANE", accession="P08246",
          compartments=("extracellular",),
          references=("https://doi.org/10.3389/fimmu.2018.02387",
                      "https://pmc.ncbi.nlm.nih.gov/articles/PMC7014372/"),
          topology="internal", removed=0, left="[VLIA][VI]", right="[^FYWDE]",
          description="Activated human ELANE aliphatic P2 + P1 Val/Ile + non-aromatic/non-acidic P1-prime preference",
          assay="Purified human neutrophil elastase (ELANE/hNE) phage display, chromogenic "
                "substrates, and recombinant 2xTrx linker substitutions in PBS pH 7.2 (Fu et al. 2018)",
          limitations="Requires explicit enzyme_state='active'; inflammatory neutrophil/NET "
                "exposure and alpha-1-antitrypsin inhibition are unmodeled and no ubiquitous serum "
                "activity is assumed. Distinct from human PRTN3 (P24158) and CTSG (P08311). "
                "Captures aliphatic-flanked Val/Ile preference and P1-prime aromatic/acidic "
                "disfavor; P1 Ala is cleaved in some chromogenic substrates but poorly in tested "
                "2xTrx linkers, and isolated Val in GRGGVGGRG required 10-15x more enzyme. "
                "Inactivated by 1% SDS; intact folded proteins can resist cleavage.",
          min_length=4, requires_activation=True,
          strictness="preferred",
          basis="Fu et al. 2018 demonstrated that human ELANE prefers Val and Ile at P1 within "
                "aliphatic surroundings (VLLVSEVL over GRGGVGGRG by 10-15x), rejects aromatic P1 "
                "in tested 2xTrx linkers, and disfavors aromatic or acidic P1-prime residues."),
    motif_rule(name="ctsg-extended", enzyme="CTSG", accession="P08311",
          compartments=("extracellular",),
          references=("https://pmc.ncbi.nlm.nih.gov/articles/PMC5898719/",
                      "https://doi.org/10.1371/journal.pone.0195077"),
          topology="internal", removed=0, left="[VLIA][FYWLK]", right="[^LRP][DEA]",
          description="Activated human CTSG aliphatic P2 + dual aromatic/Leu/Lys P1 + non-Leu/Arg/Pro P1-prime + Asp/Glu/Ala P2-prime preference",
          assay="Purified human blood-neutrophil cathepsin G (CTSG/hCG) phage display and "
                "recombinant 2xTrx linker substitutions in PBS pH 7.2 (Thorpe et al. 2018)",
          limitations="Requires explicit enzyme_state='active'; inflammatory neutrophil/NET "
                "exposure, lactoferrin enhancement (3-5x), and serpin inhibition are unmodeled. "
                "Captures both primary chymase (Phe/Tyr/Trp/Leu) and secondary tryptase-type "
                "(Lys) P1 specificity; weaker P1 Arg (~10x slower) and alternative P2-prime "
                "contexts are excluded from this flag. Inactivated by 1% SDS.",
          min_length=4, requires_activation=True,
          strictness="preferred",
          basis="Thorpe et al. 2018 verified human CTSG dual specificity for P1 Phe/Tyr/Trp/Leu "
                "and secondary P1 Lys (~2-fold below optimal Phe) with aliphatic upstream context, "
                "P1-prime Ser preferred over Leu/Arg (3-5x drop), and Asp/Glu/Ala at P2-prime."),
    motif_rule(name="ctsl-p2-aromatic", enzyme="CTSL", accession="P07711",
          compartments=("endosome",),
          references=("https://doi.org/10.1021/pr200621z",
                      "https://doi.org/10.1021/pr201080h",
                      "https://doi.org/10.15252/embj.201796750",
                      "https://pmc.ncbi.nlm.nih.gov/articles/PMC10399199/"),
          topology="internal", removed=0, left="[FYW].", right=".",
          description="Activated human CTSL preferred P2 aromatic (Phe/Tyr/Trp) internal recognition",
          assay="Purified/recombinant human cathepsin L (CTSL) PICS (845 sites, 4 h and 16 h, "
                "Biniossek et al. 2011 and erratum), DIPPS in-gel degradomics (Vidmar et al. 2017), "
                "and MSP-MS 228 14-mer profiling at pH 4.6 and 7.2 in 5 mM DTT (Yoon et al. 2023)",
          limitations="Requires explicit enzyme_state='active'; procathepsin L is an inactive "
                "zymogen until acidic endolysosomal activation. Aromatic P2 (Phe/Tyr/Trp) is the "
                "dominant preference, NOT an absolute gate: aliphatic P2 (Leu/Val/Ile) and other "
                "non-aromatic P2 sites (such as Tusar et al. 2023 p3/p4 peptides) are also cleaved. "
                "Broad P1/prime-side tolerance, reducing-buffer (DTT) conditions, cystatin/serpin "
                "inhibition, intact folded-protein accessibility, and endolysosomal antigen "
                "presentation are unmodeled. Distinct from ITCell CatB/S/H profiles and Tusar "
                "2023 structure-feature SVMs.",
          min_length=3, n_chemistry=("free", "acetylated"), c_chemistry=("free", "amidated"),
          requires_activation=True,
          strictness="preferred",
          basis="Biniossek et al. 2011 (845 PICS cleavage sites and erratum 10.1021/pr201080h), "
                "Vidmar et al. 2017 (DIPPS), and Yoon et al. 2023 (MSP-MS at pH 4.6/7.2) establish "
                "canonical aromatic-P2 (Phe/Tyr/Trp) dominance for human CatL with limited prime-site "
                "selectivity, while aliphatic and non-aromatic P2 bonds are still cleaved."),
    motif_rule(name="lgmn-ph6-asn", enzyme="LGMN", accession="Q99538",
          compartments=("endosome",),
          references=("https://doi.org/10.15252/embj.201796750",
                      "https://pmc.ncbi.nlm.nih.gov/articles/PMC5939596/",
                      "https://doi.org/10.1073/pnas.1300686110",
                      "https://pubmed.ncbi.nlm.nih.gov/22232165/",
                      "https://doi.org/10.1021/acscatal.1c02057"),
          topology="internal", removed=0, left="N", right=".",
          description="Activated human LGMN/AEP endosomal pH (~5.8-6.0) P1-Asn|X hydrolysis recognition",
          assay="Active human legumain (LGMN/AEP) hydrolysis profiling near pH 5.8-6.5: DIPPS "
                "in-gel degradomics at pH 6.0 (Vidmar et al. 2017), PICS at pH 6.5 (Dall et al. "
                "2021), and fluorogenic PS-SCL/HyCoSuL at pH 5.8 (Poreba et al. 2018)",
          limitations="Requires explicit enzyme_state='active'; prolegumain is an inactive zymogen "
                "requiring acidic autocatalytic activation (Asn323-Asp324). Scoped to endosomal "
                "hydrolysis near pH 5.8-6.0 rather than an unconditional cut-after-Asn rule or a "
                "universal pH cutoff; unknown compartment pH must remain explicit. At strongly "
                "acidic lysosomal pH (~4.0-4.5), protonated P1-Asp cleavage becomes substantial "
                "(use lgmn-ph4-asn-asp). Near-neutral pH (>=6.0) reduces wild-type AEP stability "
                "and enables competing transpeptidation/ligation, which is separate from hydrolysis "
                "and from plant AEP/butelase ligases. P2 Thr preference, P1-prime small-residue "
                "preferences, ACP carboxypeptidase activity, protein folding, and HLA-DR protection "
                "are unmodeled; P1-prime Pro is tolerated by legumain.",
          min_length=2, n_chemistry=("free", "acetylated"), c_chemistry=("free", "amidated"),
          requires_activation=True,
          strictness="required",
          basis="Vidmar et al. 2017 (DIPPS pH 6.0), Dall et al. 2021 (PICS pH 6.5), and Poreba "
                "et al. 2018 (pH 5.8, P1-Asn ~20-30x over P1-Asp) establish a strict P1-Asn "
                "requirement for active human legumain hydrolysis near pH 5.8-6.0; non-Asn bonds "
                "are not cleaved in this regime, though accessibility and flanking context govern "
                "whether an Asn bond is cut."),
    motif_rule(name="lgmn-ph4-asn-asp", enzyme="LGMN", accession="Q99538",
          compartments=("endosome",),
          references=("https://doi.org/10.15252/embj.201796750",
                      "https://pmc.ncbi.nlm.nih.gov/articles/PMC5939596/",
                      "https://doi.org/10.1073/pnas.1300686110",
                      "https://pubmed.ncbi.nlm.nih.gov/22232165/",
                      "https://doi.org/10.1021/acscatal.1c02057"),
          topology="internal", removed=0, left="[ND]", right=".",
          description="Activated human LGMN/AEP acidic lysosomal pH (~4.0-4.5) P1-(Asn/Asp)|X hydrolysis recognition",
          assay="Active human legumain (LGMN/AEP) acidic hydrolysis profiling at pH 4.0-4.5: "
                "DIPPS in-gel degradomics at pH 4.0-5.0 (Vidmar et al. 2017), PICS at pH 4.0 "
                "(Dall et al. 2021), and fluorogenic PS-SCL at pH 4.5 (Poreba et al. 2018)",
          limitations="Requires explicit enzyme_state='active'; prolegumain is an inactive zymogen "
                "requiring acidic autocatalytic activation. Scoped to strongly acidic lysosomal "
                "hydrolysis (~pH 4.0-4.5), where protonated P1-Asp is cleaved alongside P1-Asn "
                "and hydrolysis dominates over ligation. Even at pH 4.0-4.5, P1-Asn remains "
                "kinetically favored over P1-Asp (Dall et al. 2021 time-course PICS; Poreba et al. "
                "2018), and P1-Asp shows tighter P3 selectivity (Asp/Ala/Gly/Glu) than P1-Asn. "
                "Distinct from endosomal pH ~5.8-6.0 (lgmn-ph6-asn), near-neutral ligation/"
                "transpeptidation, ACP carboxypeptidase activity, and plant AEP ligases. Unknown "
                "compartment pH and activation state must remain explicit.",
          min_length=2, n_chemistry=("free", "acetylated"), c_chemistry=("free", "amidated"),
          requires_activation=True,
          strictness="required",
          basis="Vidmar et al. 2017 (DIPPS pH 4.0-5.0), Dall et al. 2021 (PICS pH 4.0), and "
                "Poreba et al. 2018 (pH 4.5) establish that acidic lysosomal pH enables protonated "
                "P1-Asp hydrolysis alongside P1-Asn while excluding other P1 residues; P1-Asn "
                "remains kinetically faster than P1-Asp."),
)


@dataclass(frozen=True)
class _CleavageCatalog:
    default_models: Tuple[CleavageModel, ...]
    all_models: Tuple[CleavageModel, ...]
    default_compartments: frozenset
    default_names_by_compartment: dict
    entries_by_name: dict
    rules_by_name: dict
    activatable: dict


_CATALOG_CACHE = None


def _cleavage_catalog():
    """Return the cached built-in model index, rebuilding if inputs change."""
    global _CATALOG_CACHE
    rules = _RULES
    references = substrate_references()
    if _CATALOG_CACHE is not None:
        cached_rules, cached_refs, catalog = _CATALOG_CACHE
        if cached_rules is rules and cached_refs is references:
            return catalog

    from .eramer_cleavage import ERAMERCleavage
    from .itcell_cleavage import ITCELL_MODELS, ITCellCleavage
    from .pepsickle import PEPSICKLE_MODELS, Pepsickle, PepsickleCleavage
    from .phagescout import PHAGESCOUT_MODELS, PHAGESCOUT_OPTIONAL_MODELS, PhageScout

    default_models = (
        (DPP4qPISA.model,)
        + tuple(rule.model for rule in rules)
        + tuple(reference.model for reference in references)
        + tuple(ITCellCleavage.catalog_model(**settings) for settings in ITCELL_MODELS.values())
        + tuple(PhageScout.catalog_model(**settings) for settings in PHAGESCOUT_MODELS.values())
    )
    optional_models = (
        tuple(PhageScout.catalog_model(**settings) for settings in PHAGESCOUT_OPTIONAL_MODELS.values())
        # Reading ERAMERCleavage.model (a class attribute) does not load the
        # external PWM asset; only constructing ERAMERCleavage() does that.
        + (ERAMERCleavage.model,)
        # Exact Pepsickle provenance depends on installed code and weights.
        # Keep unavailable models discoverable with unresolved metadata;
        # selecting a model resolves its actual runtime before inference.
        + tuple(Pepsickle.catalog_cleavage_model(**settings) for settings in PEPSICKLE_MODELS.values())
    )
    all_models = default_models + optional_models

    entries_by_name = {}
    duplicates = set()

    def register(name, entry):
        if name in entries_by_name:
            duplicates.add(name)
        else:
            entries_by_name[name] = entry

    register("dpp4-qpisa", ("factory", DPP4qPISA))
    for rule in rules:
        register(rule.model.name, ("rule", rule))
    for reference in references:
        register(reference.model.name, ("reference", reference))
    for name, settings in ITCELL_MODELS.items():
        register(name, ("factory", lambda s=settings: ITCellCleavage(**s)))
    for name, settings in {**PHAGESCOUT_MODELS, **PHAGESCOUT_OPTIONAL_MODELS}.items():
        register(name, ("factory", lambda s=settings: PhageScout(**s)))
    register("eramer-step", ("factory", ERAMERCleavage))
    for name, settings in PEPSICKLE_MODELS.items():
        register(name, ("factory", lambda s=settings: PepsickleCleavage(**s)))

    if duplicates:
        raise ValueError("Duplicate cleavage model name in the built-in panel: %r" % (
            sorted(duplicates),))

    default_compartments = frozenset(
        c for model in default_models for c in model.compartments)
    default_names_by_compartment = {
        None: tuple(model.name for model in default_models),
        **{
            comp: tuple(model.name for model in default_models if comp in model.compartments)
            for comp in default_compartments
        },
    }
    rules_by_name = {rule.model.name: rule for rule in rules}
    activatable_map = {}
    for rule in rules:
        if rule.requires_activation:
            activatable_map.setdefault(rule.model.enzyme, []).append(rule.model.name)
    activatable = {enzyme: tuple(names) for enzyme, names in activatable_map.items()}

    catalog = _CleavageCatalog(
        default_models=default_models,
        all_models=all_models,
        default_compartments=default_compartments,
        default_names_by_compartment=default_names_by_compartment,
        entries_by_name=entries_by_name,
        rules_by_name=rules_by_name,
        activatable=activatable,
    )
    _CATALOG_CACHE = (rules, references, catalog)
    return catalog


def cleavage_models(include_optional=False):
    """List built-in model metadata without loading optional runtimes."""
    catalog = _cleavage_catalog()
    return catalog.all_models if include_optional else catalog.default_models


def cleavage_model_requires_activation(name):
    """Return True if the named built-in cleavage model requires an explicit enzyme_state."""
    rule = _cleavage_catalog().rules_by_name.get(name)
    return bool(rule is not None and rule.requires_activation)


def get_cleavage_model(name, *, enzyme_state=None):
    """Select an exact model name; never silently substitute another enzyme.

    Every source of models (the scored singletons, the motif rules, and
    the reference catalog) is checked for collisions before any is returned.

    ``enzyme_state`` is accepted only for a rule that declares
    ``requires_activation``; which rule that is can change as new activation-
    gated enzymes are curated, so this is checked per rule, not by name.
    """
    catalog = _cleavage_catalog()
    entry = catalog.entries_by_name.get(name)
    if entry is None:
        raise ValueError("Unknown cleavage model %r; choices: %s" % (
            name, ", ".join(model.name for model in catalog.all_models)))
    kind, target = entry
    if kind == "factory":
        if enzyme_state is not None:
            raise ValueError("Explicit enzyme state is not supported for %s" % name)
        return target()
    if kind == "rule":
        if enzyme_state is not None and not target.requires_activation:
            raise ValueError(
                "Explicit enzyme state is only supported for models that require activation")
        return replace(target, enzyme_state=enzyme_state) if enzyme_state is not None else target
    # Otherwise target is a PeptidaseSubstrateReference: an exact
    # source lookup, with no activation state of its own to select.
    if enzyme_state is not None:
        raise ValueError("Explicit enzyme state is not supported for source-reference models")
    return target


def predict_cleavage(peptide, models=None, compartment=None, *, enzyme_states=None):
    """Return distinct model results without aggregation or enzyme ranking.

    ``compartment`` filters annotated enzyme locations, not assay validation.
    Explicit selections incompatible with that filter are rejected.
    """
    catalog = _cleavage_catalog()
    if compartment is not None and compartment not in catalog.default_compartments:
        raise ValueError("Unknown compartment %r" % compartment)
    if models is None:
        models = catalog.default_names_by_compartment[compartment]
    elif isinstance(models, str):
        models = (models,)
    else:
        models = tuple(dict.fromkeys(models))
    enzyme_states = {} if enzyme_states is None else dict(enzyme_states)
    activatable = catalog.activatable
    if set(enzyme_states) - set(activatable):
        raise ValueError(
            "Explicit enzyme state is only supported for enzymes that require activation: %s" % (
                ", ".join(sorted(activatable)) or "none"))
    for enzyme, state_models in activatable.items():
        if enzyme in enzyme_states and not (set(state_models) & set(models)):
            raise ValueError("%s state supplied without selecting %s" % (
                enzyme, " or ".join(state_models)))
    results = []
    for name in models:
        rule = catalog.rules_by_name.get(name)
        state = (
            enzyme_states.get(rule.model.enzyme)
            if rule is not None and rule.requires_activation
            else None
        )
        predictor = get_cleavage_model(name, enzyme_state=state)
        if compartment is not None and compartment not in predictor.model.compartments:
            raise ValueError("Model %s is not annotated for compartment %s" % (name, compartment))
        results.append(predictor.predict(peptide))
    return tuple(results)
