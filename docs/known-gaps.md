# Known gaps

This page tracks open work. See [benchmark coverage](benchmarks.md#benchmark-coverage)
for the evidence available for each comparison.

## Cleavage validation and coverage

- **Transferable quantitative Cathepsin L and AEP (legumain) predictors, and cellular validation of cathepsin profiles.**
  Bundled [ITCell B/S/H specificity profiles](cleavage/itcell.md) score new
  canonical sequences under their published pH 6.5 assay scope, and
  activation-gated recognition rules plus exact-source catalogs now cover
  human CTSL (`ctsl-p2-aromatic`, `ctsl-observed`) and pH-scoped LGMN/AEP
  (`lgmn-ph6-asn`, `lgmn-ph4-asn-asp`, `lgmn-observed`). Transferable
  quantitative CatL/AEP predictors and cellular/pH/exposure calibration remain
  open. Additional experimental observations can be imported through
  `reference_panels`. [#470](https://github.com/openvax/mhctools/issues/470)
- **ProsperousPlus adapter**, blocked on the open-license requirement.
  [#281](https://github.com/openvax/mhctools/issues/281)
- **Serum and extracellular peptidases.** Activation-gated recognition rules
  and exact-source catalogs now cover plasma kallikrein, neutrophil proteases
  (PRTN3, ELANE, CTSG), thrombin (`thrombin-p2-pro`, `thrombin-p3prime-arg`,
  `thrombin-observed`), and plasmin (`plasmin-p1-lys-extended`,
  `plasmin-p1-arg-extended`, `plasmin-observed`). Interpreting sequence
  preferences still requires evidence about activation, inhibitors, exosite
  and cofactor recruitment, tissue exposure and assay conditions. Independent
  inflammatory, coagulation, and whole-serum validation remains open.
  [#278](https://github.com/openvax/mhctools/issues/278)
- **Additional protease candidates** from the
  [primary-source and artifact audit](cleavage/candidates.md).

  | Candidate | Next step | Tracking |
  |---|---|---|
  | [PhageScout ELANE/CTSG classifiers](cleavage/phagescout.md#missing-training-medians-and-reference-predictions) | Obtain the four training-median vectors and verify predictions for sites with missing features. | [#521](https://github.com/openvax/mhctools/issues/521), [upstream #1](https://github.com/YuEnoch/PhageScout/issues/1) |

  Assay-scoped human CTSL (`ctsl-p2-aromatic`, `ctsl-observed`), pH-scoped
  LGMN/AEP (`lgmn-ph6-asn`, `lgmn-ph4-asn-asp`, `lgmn-observed`), cooperative
  thrombin (`thrombin-p2-pro`, `thrombin-p3prime-arg`, `thrombin-observed`),
  and P1-conditioned plasmin (`plasmin-p1-lys-extended`,
  `plasmin-p1-arg-extended`, `plasmin-observed`) recognition rules and source
  catalogs are now shipped; transferable quantitative CatL/AEP predictors remain
  tracked under [#470](https://github.com/openvax/mhctools/issues/470), and
  whole-plasma/whole-serum validation remains tracked under
  [#278](https://github.com/openvax/mhctools/issues/278) and
  [#291](https://github.com/openvax/mhctools/issues/291).

  The [inflammatory and coagulation reference panels](benchmarks.md#cleavage-reference-panels)
  cover plasma kallikrein, proteinase 3, neutrophil elastase, cathepsin G,
  thrombin, and plasmin. Each enzyme has activation-dependent recognition rules
  and exact source lookups. [PhageScout sequence profiles](cleavage/phagescout.md) also
  reproduce the deposited scores, including the optional full DESeq2 tables.

- **MMP substrate predictions** (CleaveNet), which need their own native endpoint
  and assay validation rather than conversion to per-bond probabilities.
  [#476](https://github.com/openvax/mhctools/issues/476)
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
  Additional studies need measurements on both sides of each threshold,
  especially 500 nM. The 299 published test pairs cannot fill that gap.
  Study, donor and source-protein overlap still need review across
  predictors. HLAIIPred's sampled training backgrounds remain unavailable.
  [#797](https://github.com/openvax/mhctools/issues/797)
- **Held-out, assay-specific benchmarking of the shipped cleavage models**,
  including observed non-cleavages, terminal modifications, homologous-sequence
  leakage checks and abstention. Purified-enzyme turnover and disappearance of
  intact peptide in serum are separate endpoints. Reconstructing the [Pepsickle](predictors/processing.md#pepsickle)
  paper's processed validation partition belongs here too.
  [#291](https://github.com/openvax/mhctools/issues/291)
- **Half-life endpoints.** Audit pepADMET endpoints, overlap with the Tan
  model and missing local inference artifacts.
  [#294](https://github.com/openvax/mhctools/issues/294)
