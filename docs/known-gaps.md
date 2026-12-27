# Known gaps

This page tracks open work. See [benchmark coverage](benchmarks.md#benchmark-coverage)
for the evidence available for each comparison.

## Cleavage validation and coverage

- **Calibrated Cathepsin L and AEP (legumain) cleavage kinetics and cellular validation of cathepsin profiles.**
  Bundled [ITCell B/S/H specificity profiles](cleavage/itcell.md) score new
  canonical sequences under their published pH 6.5 assay scope, and bundled
  LGPL-2.1 [MEROPS P4–P4′ PWMs](cleavage/merops.md) (`merops-ctsl-pwm`,
  `merops-lgmn-pwm`) now provide continuous sequence-specificity log2
  enrichment scores for human CTSL (`C01.032`, n=2,928 sites) and LGMN/AEP
  (`C13.004`, n=2,261 sites, pooling acidic Vidmar 2017 conditions) alongside
  activation- and pH-scoped recognition rules (`ctsl-p2-aromatic`,
  `lgmn-ph6-asn`, `lgmn-ph4-asn-asp`) and exact-source catalogs
  (`ctsl-observed`, `lgmn-observed`). Calibrated cleavage probabilities,
  pH-separated quantitative AEP models, folded-protein accessibility, and
  cellular/exposure calibration remain open. Additional experimental
  observations can be imported through `reference_panels`.
  [#470](https://github.com/openvax/mhctools/issues/470)
- **ProsperousPlus adapter**, blocked on the open-license requirement.
  [#281](https://github.com/openvax/mhctools/issues/281)
- **Serum and extracellular peptidases.** Bundled
  [primary-assay protease PWMs](cleavage/protease-pwms.md) (`kretz-f2-pwm`,
  n=9,043 enriched NNK 6-mers; `mspms-klkb1-pwm`, n=99 MSP-MS cleavage sites
  across 2,847 bonds) and LGPL-2.1 [MEROPS P4–P4′ PWMs](cleavage/merops.md)
  (`merops-f2-pwm`, `S01.217`, n=140; `merops-plg-pwm`, `S01.233`, n=120) now
  provide activation-gated continuous sequence-specificity scoring for human
  alpha-thrombin (`F2`), plasma kallikrein (`KLKB1`), and plasmin (`PLG`)
  alongside their motif rules (`thrombin-p2-pro`, `thrombin-p3prime-arg`,
  `klkb1-extended`, `plasmin-p1-lys-extended`, `plasmin-p1-arg-extended`) and
  exact-source catalogs (`thrombin-observed`, `klkb1-observed`,
  `plasmin-observed`). Human neutrophil proteinase 3 (`PRTN3`, n=38 MEROPS
  sites; Yu 2026 phage `hPR3` clustered with the negative control) remains
  motif-rule/reference only pending a well-powered open profiling dataset.
  Activation-gated recognition rules and exact-source catalogs also cover
  `ELANE` and `CTSG`. Interpreting sequence preferences still requires evidence
  about activation, inhibitors, exosite and cofactor recruitment, tissue
  exposure and assay conditions. Independent inflammatory, coagulation, and
  whole-serum validation remains open.
  [#278](https://github.com/openvax/mhctools/issues/278)
- **Additional protease candidates** from the
  [primary-source and artifact audit](cleavage/candidates.md).

  | Candidate | Next step | Tracking |
  |---|---|---|
  | [PhageScout ELANE/CTSG classifiers](cleavage/phagescout.md#missing-training-medians-and-reference-predictions) | Obtain the four training-median vectors and verify predictions for sites with missing features. | [#521](https://github.com/openvax/mhctools/issues/521), [upstream #1](https://github.com/YuEnoch/PhageScout/issues/1) |

  Assay-scoped recognition rules, exact-source catalogs, bundled
  [MEROPS P4–P4′ PWMs](cleavage/merops.md), and bundled
  [primary-assay protease PWMs](cleavage/protease-pwms.md) are now shipped for
  human CTSL (`merops-ctsl-pwm`, `ctsl-p2-aromatic`, `ctsl-observed`),
  LGMN/AEP (`merops-lgmn-pwm`, `lgmn-ph6-asn`, `lgmn-ph4-asn-asp`,
  `lgmn-observed`), thrombin (`kretz-f2-pwm`, `merops-f2-pwm`,
  `thrombin-p2-pro`, `thrombin-p3prime-arg`, `thrombin-observed`), plasmin
  (`merops-plg-pwm`, `plasmin-p1-lys-extended`, `plasmin-p1-arg-extended`,
  `plasmin-observed`), and plasma kallikrein (`mspms-klkb1-pwm`,
  `klkb1-extended`, `klkb1-observed`). `PRTN3` (n=38 MEROPS sites; Yu 2026
  `hPR3` clustered with the negative control) remains motif-only pending a
  well-powered open profiling dataset. Cellular/pH calibration for CatL/AEP
  remains tracked under [#470](https://github.com/openvax/mhctools/issues/470),
  and whole-plasma/whole-serum validation remains tracked under
  [#278](https://github.com/openvax/mhctools/issues/278) and
  [#291](https://github.com/openvax/mhctools/issues/291).

  The [inflammatory and coagulation reference panels](benchmarks.md#cleavage-reference-panels)
  cover plasma kallikrein, proteinase 3, neutrophil elastase, cathepsin G,
  thrombin, and plasmin. Each enzyme has activation-dependent recognition rules
  and exact source lookups. [PhageScout sequence profiles](cleavage/phagescout.md) also
  reproduce the deposited scores, including the optional full DESeq2 tables.

- **MMP substrate predictions (CleaveNet) on free unmodified peptides and physiological matrices.**
  [CleaveNet](cleavage/cleavenet.md) now integrates cleanly into canonical
  batch reports (`substrate_models: ["cleavenet"]` -> schema v5
  `substrate_assessments`, strictly separate from per-bond tracks) and ships
  leakage-audited CDLA-Permissive-2.0 validation on Bhatia FRET Z-scores
  (`bhatia_fret_zscore`, n=70 zero-overlap + 1 substring overlap) and
  CleaveNet in vitro FRET fold changes (`cleavenet_in_vitro_fret_fold_change`,
  n=80 zero-overlap + 15 Kukreja overlaps). Validation on unmodified linear
  free-terminal peptides (without 5-FAM/CPQ2 FRET handles), endogenous
  pro-MMP activation / TIMP inhibition in physiological fluids, and long
  (20–35 aa) vaccine constructs remains open.
  [#476](https://github.com/openvax/mhctools/issues/476),
  [#291](https://github.com/openvax/mhctools/issues/291)
- **Paywalled intracellular peptidase tables and BLMH substrate catalog.**
  Cytosolic models and source-observation catalogs now cover NRDC
  (`nrdc-dibasic`, `nrdc-observed`), IDE (`ide-observed` v2, deliberately
  without a linear motif rule), LAP3 (`lap3-n-terminal`, `lap3-observed`),
  BLMH (`blmh-n-terminal`), TPP2 (`tpp2-tripeptidyl`, `tpp2-observed`), NPEPPS
  (`npepps-n-terminal`, `npepps-observed`), and `THOP1` (`thop1-observed` v3,
  adding `SIINFEKL` and the ProForma-represented `(Gly-Hyp-Leu)6` 4-Hyp
  non-cleavage). `PeptideInput` now carries HUPO-PSI ProForma 2.0
  modifications so exact source catalogs reproduce `(Gly-Hyp-Leu)6` and
  `dSA-GLP-1` while canonical-only motif and sequence predictors abstain on
  modified peptides. Remaining paywalled primary tables are Portaro 1999 (13
  THOP1 epitopes, canonical THOP1 non-cleavages), Šarić 2001 (remaining 4
  epitopes), Lévy 2002 (RU1 precursor trimming by purified TPP2/NPEPPS), York
  2006 (long TPP2 precursors), and purified human BLMH peptide precursor
  sequences.
  [#334](https://github.com/openvax/mhctools/issues/334)

## Benchmarks and validation

- **Independent validation of MHCPrime, HLAIIPred and PREpiBind.**
  The [MLH1 study](technical-report.md#measured-mlh1-binding-at-1000-nm)
  adds 13 measured IC50 values for one allele. None of the full protein's
  748 nine-residue windows occurs in the 17 public PREpiBind tables.
  A 2026-12 live IEDB census of all 1,670 recent (`reference_id >= 1043000`)
  human HLA class II quantitative nM binding records screened against all 17
  PREpiBind tables confirmed that direct submission `1044682` (1,464 Mtb
  15-mers) is 100% present in PREpiBind, while `1046975` (`PMID 23553629`,
  curated post-export; human midkine `P21741`) yields 68 peptide-level
  9-mer-screened 15-mer pairs across 10 HLA-DR alleles on both sides of
  500 nM (25/43) and 1,000 nM (33/35), but fails whole-protein independence
  (12 rows overlap a 9-mer in PREpiBind) and predates export by publication
  date (2013). `screen_external_class2_ic50_cohort()` now automates strict
  censoring-bound, peptide/protein 9-mer, and study/donor provenance audits
  for future post-export human class II quantitative IC50 studies.
  HLAIIPred's sampled training backgrounds remain unavailable.
  [#797](https://github.com/openvax/mhctools/issues/797)
- **Held-out, assay-specific benchmarking of the shipped cleavage models**,
  including observed non-cleavages, terminal modifications, homologous-sequence
  leakage checks and abstention. `evaluate_benchmark()` now reports
  threshold-free tie-aware `ranking_metrics` (`auroc`, `average_precision`)
  for native continuous cleavage scores (`MEROPSCleavage`, `ProteaseAssayPWM`,
  `ITCellCleavage`, `PhageScout`) without fabricating calibrated probabilities,
  and flags substring/8-mer window leakage (`sequence_substring`).
  Purified-enzyme turnover and disappearance of intact peptide in serum remain
  separate endpoints. Reconstructing the [Pepsickle](predictors/processing.md#pepsickle)
  paper's processed validation partition and acquiring open-licensed
  long-peptide human-serum digestion/survival cohorts remain open.
  [#291](https://github.com/openvax/mhctools/issues/291)
- **Half-life endpoints.** Audit pepADMET endpoints, overlap with the Tan
  model and missing local inference artifacts.
  [#294](https://github.com/openvax/mhctools/issues/294)
