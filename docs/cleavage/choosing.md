# Choosing processing and peptidase models

Choose a biological endpoint and a plausible compartment before choosing an
enzyme. The recommendations below reflect the model's endpoint and available
coverage. They do not rank predictors by independently established accuracy.
See [antigen processing](../predictors/processing.md) for the pathway overview.

## Class I peptide generation

Start with [Pepsickle](../predictors/processing.md#pepsickle) for proteasomal
site prediction, with [NetChop](../predictors/processing.md#netchop) as another
model to compare. Retain the parent sequence and flanks when asking whether an
epitope boundary can be generated. The [Pepsickle paper](https://doi.org/10.1093/bioinformatics/btab628)
describes separate epitope-trained and digestion-trained families.

Use the epitope-trained family for an epitope-processing question. Use the
[constitutive and immunoproteasome digestion variants](models.md#proteasome-models)
when comparing those enzyme profiles. Select the profile from your biological
scenario; a tumor or APC label alone does not establish proteasome composition.
For full proteins and vaccine constructs, use [batch assessments](batch.md).
A cleavage-site score alone does not establish MHC presentation.

## ER trimming

Use [ERAMER](../predictors/processing.md#eramer) to assess a 9–16-residue
N-terminally extended precursor toward a target epitope. Choose its cascade
API for the aggregate trimming score, or [ERAMER's single-step model](models.md#erap1-and-existing-processing-models)
for the first exposed bond. These endpoints differ.

[ERAP2 motif evidence](models.md#the-models), available as `erap2-basic`,
can flag its Arg/Lys N-terminal preference. It is a limited rule, not a
full-context ERAP2 predictor. [ERAP1 experiments](https://pubmed.ncbi.nlm.nih.gov/12436110/)
show that trimming can generate or destroy epitopes, so more trimming is not
universally favorable. Pair this analysis with [TAP transport](../predictors/processing.md#deeptap)
and [MHC binding](../predictors/binding.md) as separate endpoints.

## Cytosolic trimming and degradation

For an exposed precursor terminus, select a
[cytosolic model](models.md#cytosolic-and-endosomal-candidates) matching the
question: aminopeptidase P (`app1-xp`) for an N-terminal X-Pro bond, DPP8/9 for
dipeptide removal, TPP2 (`tpp2-tripeptidyl`, `tpp2-observed`) for tripeptide
removal, NRDC (`nrdc-dibasic`, `nrdc-observed`) for internal dibasic cleavage,
or LAP3 (`lap3-n-terminal`, `lap3-observed`), BLMH (`blmh-n-terminal`), and
NPEPPS (`npepps-n-terminal`, `npepps-observed`) for broad cytosolic
aminopeptidase trimming. TPP2, NPEPPS, LAP3, and BLMH have permissive rules
with weak selectivity information and known in vivo redundancy.

[THOP1, neurolysin, and IDE](models.md#cytosolic-and-endosomal-candidates)
provide exact-substrate experimental observations without linear motif rules.
Use these to inspect documented substrates; they abstain on novel sequences.
None of these models predicts whole-cell peptide survival or competition with
TAP and the proteasome.

## Class II endolysosomal processing

Use [NetCleave class II](../predictors/processing.md#netcleave) for a peptide's
C-terminal processing proxy, with at least three downstream residues. Its
[paper](https://pubmed.ncbi.nlm.nih.gov/34162981/) reports weaker performance for
class II than class I. It does not identify which cathepsin cuts the bond.

For enzyme-specific APC questions, [ITCell](itcell.md) provides human
cathepsin B/S internal specificity and H initial N-terminal trimming under
its published pH-6.5 assay scope, [MEROPS protease PWMs](merops.md) provide
continuous P4–P4′ log2 enrichment scoring for human cathepsin L
(`merops-ctsl-pwm`) and pooled acidic legumain/AEP (`merops-lgmn-pwm`), and
activation-gated rules plus exact-source catalogs cover `CTSL`
(`ctsl-p2-aromatic`, `ctsl-observed`) and pH-scoped `LGMN` (`lgmn-ph6-asn`,
`lgmn-ph4-asn-asp`, `lgmn-observed`). Calibrated cleavage probabilities,
pH-separated quantitative AEP models, and cellular calibration remain open
gaps. [Cathepsin S experiments](https://pubmed.ncbi.nlm.nih.gov/9616206/)
establish a role in class II presentation; they do not validate a generic
sequence-only predictor. Use the [curated reference panels](validation.md#apc-endolysosomal-enzymes)
for their measured substrates and conditions. Keep these coverage gaps explicit
when combining results with [class II binding predictions](../predictors/binding.md#netmhciipan).

## Endosomal cross-presentation

[IRAP/LNPEP](models.md#cytosolic-and-endosomal-candidates) is an endosomal
aminopeptidase implicated in [class I cross-presentation](https://pubmed.ncbi.nlm.nih.gov/19498108/).
The `lnpep-observed` model is an exact-substrate lookup, not a general
cross-presentation predictor. Its source assay used purified enzyme at pH 8.0;
do not interpret it as calibration in an acidified endosome.

Use [batch scenarios](batch.md#scenarios-and-trimming) to record an explicit
routing hypothesis and any conditional fragments. Compartment labels filter
models by enzyme location; they do not predict where an antigen travels.

## Extracellular peptide degradation

For a human DPP4 substrate, use [DPP4 qPISA](models.md#human-dpp4-qpisa) to assess
removal of the first two residues from a free N-terminus. The
[qPISA study](https://doi.org/10.1038/s44320-024-00071-4) models substrate depletion
by purified enzyme under its assay conditions, not serum half-life.

For broader candidate screening, select
[extracellular models](models.md#serum-and-extracellular-candidates) by the bond:
CPN or activated CPB2 for a C-terminal Lys/Arg; ACE for ordinary C-terminal
dipeptide removal; aminopeptidase P for N-terminal X-Pro; or FAP for its
N-terminal Ala/Pro and internal Gly-Pro activities. MME, ENPEP, and ANPEP provide narrower preference
flags. For activation-gated coagulation, fibrinolysis, and contact-system
proteases, continuous P4–P4′ PWMs are available via
[primary-assay protease PWMs](protease-pwms.md) (`kretz-f2-pwm`,
`mspms-klkb1-pwm`) and [MEROPS protease PWMs](merops.md) (`merops-f2-pwm`,
`merops-plg-pwm`) alongside their motif rules and exact-source lookups.
Preserve terminal chemistry and explicit active-enzyme assumptions.

Use `--compartment extracellular` for the broader annotated panel, or select
`serum` or `plasma` deliberately. These filters establish neither enzyme
concentration nor calibration in that fluid. For a duration endpoint, consult
[peptide half-life models](../predictors/peptide-pk.md); for delivery, consult
[uptake and exposure results](../exposure-results.md). Do not combine the
peptidase outputs into a serum-stability probability.

## Whole-substrate MMP scoring

[CleaveNet](cleavenet.md) supplies local whole-substrate MMP Z-scores and ensemble
spread, with optional ten-residue window scanning. Use its dedicated results
when you need this assay-scoped endpoint; it does not produce bond tracks.
