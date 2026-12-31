# Technical report

**MHCTools 4.55.2 · 2026-12-31**

## Composition and occurrence identity

[Topiary](https://github.com/openvax/topiary/blob/master/docs/class1.md) owns
the combined class I ranking policies, including expression and calibration.
MHCTools 4.x keeps its existing combined predictors for compatibility. Native
MHCflurry presentation remains an individual predictor in MHCTools.

Pepsickle computes cleavage profiles from the original protein for full
and selected window scans. This preserves the C-terminal no-cut rule.
Isolated peptides with insufficient downstream context retain missing
cleavage measurements.

For flank-aware predictors a panel keys cached inference by peptide and both
flanks. Omitted context and an observed empty boundary are distinct inputs.
MHCflurry processing uses the loaded model's input windows independently of
the number of residues recorded in a protein scan. [DeepTAP and ERAMER](predictors/processing.md#individual-precursors)
expose substrate scores before reduction. Transport can share a measurement
by sequence, while trimming also depends on the target length.

## Class I presentation ranking

[Class1Presentation](predictors/binding.md#class1presentation) combines the
raw [MHCflurry presentation score](https://pubmed.ncbi.nlm.nih.gov/32711842/),
the best binding affinity (BA) and eluted ligand (EL) percentiles from
[NetMHCpan 4.2](https://services.healthtech.dtu.dk/services/NetMHCpan-4.2/),
and [DeepTAP](https://pubmed.ncbi.nlm.nih.gov/37454505/) binding scores for
N-extended substrates. Expression is optional. The weights are exploratory
choices from comparisons on the two cell lines below. The RNA term is
an input for ranking. [Transcript abundance alone cannot determine the
surface abundance of an MHC ligand](https://pubmed.ncbi.nlm.nih.gov/17074750/).

Each transformed feature uses a fixed reference mean and sample standard
deviation. A single-peptide call therefore has the same reference as a
protein scan. The following weights multiply the standardized features.

| Feature | Reference mean | SD | Without RNA | With RNA |
|---|---:|---:|---:|---:|
| MHCflurry presentation, flanked | 0.049028 | 0.151171 | 0.40 | 0.26 |
| MHCflurry presentation, unflanked alternative | 0.046603 | 0.140797 | 0.40 | 0.26 |
| −log₁₀(BA percentile) | −1.392442 | 0.603846 | 0.20 | 0.13 |
| −log₁₀(EL percentile) | −1.437785 | 0.570309 | 0.20 | 0.13 |
| Mean DeepTAP classifier score for k = 3, 4 | 0.623481 | 0.272777 | 0.20 | 0.13 |
| log₂(1 + alt_tpm) | 1.579941 | 2.051482 | — | 0.35 |

Use one MHCflurry row depending on whether the caller supplied flanks.
Ranks are percentages from 0 to 100. A reported zero uses 0.0005 to
keep the logarithm finite. For each k, prepend the last k upstream
residues if available and if the resulting sequence has at most 17
residues. Average the available scores. With no eligible precursor, the
TAP term contributes zero on the standardized scale. A missing runtime
or missing result for an eligible substrate raises an error.
The sigmoid of the sum gives a bounded ranking score. No presentation
probability or percentile has been calibrated.

### Retrospective evaluation

The [archived comparison](https://github.com/openvax/mhctools/issues/815#issuecomment-8013493209)
supplied 29,610 COLO829 and 56,748 HCC1395 candidates. MHC and RNA
reference moments pool all 86,358 candidates. TAP moments use the 11,607
screened candidates with at least one eligible extension. The archive
estimated variant expression from RNA evidence, including proxy estimates
and zeros when unavailable. The public API keeps unknown TPM distinct
from measured zero.

Replaying the archived flanked inputs through `presentation_contributions`
gave the following results. AUROC measures how often an observed ligand
outranks an unobserved candidate, with half credit for ties. AP is average
precision. These are unconditioned comparisons within each binding screen.

| Cell line | Observed / screened | AUROC without RNA | AP without RNA | AUROC with RNA | AP with RNA |
|---|---:|---:|---:|---:|---:|
| COLO829 | 5 / 5,533 | 0.8948 | 0.0055 | 0.9964 | 0.2572 |
| HCC1395 | 7 / 9,593 | 0.9830 | 0.1557 | 0.9902 | 0.4485 |

These same 12 observed ligands informed feature selection. Unobserved
candidates can include true ligands. The comparison does not establish
performance in new samples, in unflanked mode or on individual alleles.

### Processing evidence

[Class1Processing](predictors/processing.md#class1processingpredictor)
scores processing without binding or RNA. Its default combines MHCflurry
processing (60%) and maximum DeepTAP over k = 0 through 4 (40%) using
human-proteome references. The mechanistic option combines Pepsickle
C-terminal cleavage and DeepTAP equally. Optional ERAMER records
trimming toward the target length. Neither combination assigns a probability
to a sequence of events or tests whether trimming stops at the target.
MHCflurry presentation already includes processing, so Class1Presentation
uses a separate TAP term without adding the processing composite again.

### Human and murine TAP scoring matrices

Version 4.43.0 bundles the human ([Peters et al. 2003](https://pubmed.ncbi.nlm.nih.gov/12902473/))
and murine ([Burgevin et al. 2008](https://doi.org/10.1371/journal.pone.0002402),
Figure 3, CC BY) 20×9 TAP scoring matrices in [TAPSMM](predictors/processing.md#tap-smm).
Both matrices predict base-10 log relative IC50 against the reporter peptide
`R9L` (`RRYNASTEL`) with offsets `2.7` (human) and `2.0` (mouse); MHCTools
negates that sum (`score = -log10(relative IC50)`) so higher scores correspond
to tighter binding, matching IEDB MHC-I Processing while leaving `value` empty
because relative ratios are not absolute nM concentrations. On the 92
independent 8-, 10-, and 11-mer peptides in Burgevin et al. Table S1, the
bundled murine matrix reproduces the published advantage over the human matrix
(linear `r² = 0.60` vs. `0.21`), driven primarily by murine TAP's rejection of
basic C-termini (`K`, `R`) and stronger preference for `M` and `W`.

## Pepsickle peptide scores

Version 4.39.0 changes the [Pepsickle](predictors/processing.md#pepsickle)
peptide score to the geometric mean of the N- and C-boundary scores. The
epitope family now selects human weights by default. The upstream
[epitope model](https://doi.org/10.1093/bioinformatics/btab628) learned from
C termini. Applying it at the N boundary is a ranking heuristic. It does
not model precursor trimming.

The [analysis in issue 815](https://github.com/openvax/mhctools/issues/815)
reported 12 observed somatic ligands among 15,126 binding-screened candidates
across two human tumor cohorts, COLO829 and HCC1395. All 12 had at least one
strong predicted internal site. Penalizing the strongest site reduced the
score of observed ligands. On candidates with sufficient flanks, the reported
mean area under the ROC curve across cohorts was 0.576 for the previous
all-mammal default, 0.652 for human `nterm_cterm` and 0.666 for human `cterm`.
The two-boundary score had higher mean area under the precision-recall
curve than human `cterm` (0.0104 versus 0.0035).

The small positive count limits comparisons. These results motivated the
Pepsickle defaults only. [Issue 849](https://github.com/openvax/mhctools/issues/849)
tracks independent evaluation across processing predictors. Regression
tests use the MAGE-A3 substrate to check aggregation against raw model
outputs, including the distinction between incomplete context and a
known protein end.

## Prediction integrity and native protein scans

Versions 4.38.6 through 4.38.8 preserve FASTA and CSV record identity,
validate predictor measurements and reuse the native protein scan in
the CLI. Regression tests reorder the allele columns of a captured PRIME
table and introduce invalid NetMHCpan measurements. The CLI checks result
counts and peptide identity before mapping scores to window positions.
A mixed panel uses a single set of source IDs, including when the same
sequence occurs more than once.

We compared the default Pepsickle model on a 100-residue test sequence
generated with `random.Random(12).choices("ACDEFGHIKLMNPQRSTVWY", k=100)`.
Scanning length 9 via the CLI prediction function produced 92 windows in
both versions. The 4.38.6 path sent 92 overlapping sequences totalling
3,348 residues to the backend. The 4.38.8 path sent the single source
sequence. All scores and coordinates matched each other and the native
Python API.

After one warm-up per version, the median of three local calls fell from
101.6 ms to 2.9 ms with one OpenMP thread. This comparison excludes
process startup and file I/O. It measures one model on a short synthetic
sequence. Whole-pipeline speed depends on model choice and workload.

## Batch identity and table performance

A protein scan now rejoins unflanked predictions to the original windows
in source, length and offset order. Regression tests preserve empty
MixMHCpred exclusions and separately requested references. The tests also
swap repeated sequences with distinct flanks, feed conflicting measurements
into a single output cell and exercise paired records through a panel.

For a local comparison with 4.38.4, we used 10,000 rows alternating two
peptides, one six-allele genotype and a seeded random predictor with fixed
allele order. Median process time over six warm runs fell from 99 to 25 ms
for `annotate_table` and from 111 to 28 ms for `Panel.annotate`. Peak
Python allocations measured with `tracemalloc` fell from 5.78 to 1.81 MiB.
CSV digests matched for both APIs, including a second case with alternating
allele orders. This measures repeated-cell processing without model inference.

The [PIRL-UNC NeoAg release](https://github.com/pirl-unc/neoag/tree/e14ba5803617973e49aa482e3960c8c5a69e6961)
supplies the Apache 2.0 license for the model. We verified the feature order,
initial value, hyperparameters and five arrays per tree against all 150 RDS
trees. The corrected source description changes the JSON checksum. The
numeric model is unchanged. Explicit variant positions must now agree with
the single substitution in the supplied pair.

See [benchmark coverage](benchmarks.md#benchmark-coverage) to choose a cohort
and check which conclusions its controls support.

## MHCflurry output validation

The [MHCflurry adapter](predictors/binding.md#mhcflurry) checks the
peptide and effective model allele before assigning an affinity to the
original request. Presentation rows are keyed by occurrence and sample.
Tests permute two alleles, distinguish repeated sequences by their flanks,
and reject missing pairs, foreign samples and conflicting processing scores.
The two wrappers share the same bounded IC50 score conversion. Tests
compare both APIs with MHCflurry’s `from_ic50` over 0.01 to 100,000 nM
and verify that malformed values fail before normalization. These tests
use controlled outputs to check conversion and alignment.

## Panel and table alignment

[Table annotation](api.md#annotating-tables) groups MHCflurry haplotype
requests by ordered genotype. A winner over the union can omit the only
eligible allele in another row. Tests repeat a sequence under two
single-allele genotypes and a joint genotype, then check distinct flanks,
duplicate rows and downstream affinity reuse. Fault injection covers
reordered responses and individual predictions for the wrong sequence.

## Validation of three checkpoint predictors

We compared CPU results with the authors’ inference code on two human peptides
per predictor. The tests use the same HLA identity and weights on both sides.
These controls measure implementation agreement. Evaluating predictive
accuracy requires different data.

| Model | Human control | Direct score | MHCTools score |
|---|---|---:|---:|
| MHCPrime | AAGIGILTV, HLA-A*02:01 | −86.08188 | −86.08188 |
| HLAIIPred | PVSKMRMATPLLMQA, HLA-DRB1*01:01 | 0.27183 | 0.27183 |
| PREpiBind qualitative | Same class II control | 0.88927 | 0.88927 |
| PREpiBind MS | Same class II control | 0.99768 | 0.99768 |
| PREpiBind IC50 < 500 nM | Same class II control | 0.97405 | 0.97405 |
| PREpiBind IC50 < 1,000 nM | Same class II control | 0.98923 | 0.98923 |

The [adapters](predictors/binding.md#mhcprime) deduplicate native input
pairs within each call and restore the original order and requested allele
identities. An offline subprocess loads verified upstream code and weights.
The MHCPrime head now preserves a batch dimension for a single pair, including
a final partial batch. The HLAIIPred score averages the two sigmoid outputs.
PREpiBind encodes peptides on demand in float32 on CPU. The published
evaluation used precomputed embeddings and averaged 15 runs per endpoint.
A single released head can give different results.

With [the three runtimes installed](artifacts.md), run
`pytest tests/test_installed_checkpoints.py` to repeat the comparison
against recorded direct outputs. The absolute score tolerances are 0.001
for MHCPrime and 0.00001 for the class II models.

## Training, validation and test data

All counts below come from the released files, except the MHCPrime
ablation counts reported in the authors’ notebook. A row can repeat a
peptide under another allele. For a new benchmark, exclude every row used
in fitting or model selection. Reserve the existing test sets for reproducing
published evaluations.

### MHCPrime

The [base trainer](https://github.com/ntranoslab/MHCPrime/blob/ec46830290a72d55875292e8c7f56e29c2d21145/scripts/train_mhcprime_base.py)
reads the full `ms_train_data.csv.gz` from the
[authors’ data release](https://drive.google.com/drive/folders/1375azHSVJdbXN9qm6U_ht0mbhFbXDJBJ).
It contains **37,988,523 rows**, including 744,873 positives across 192
allele names. The public trainer specifies no separate validation file.
The [companion notebook](https://github.com/ntranoslab/CLSBN26/blob/f3ef5717bc8759fc70555e5d5ae610fa25f3fecf/Analysis/data_collection_and_processing.ipynb)
uses IEDB, MHC Motif Atlas, HLAthena, NetMHCpan 4.1, MHCflurry 2.0 and
HLApollo single-allele mass spectrometry (MS) data with synthetic negatives.
It sets aside 2,075,300 rows from that pool for ablations, leaving 35,913,223.
Both subsets belong on the exclusion list for the base checkpoint.

The 3,214,300 rows of `ms_test_data.csv.gz` share zero exact peptide–allele
pairs with the training pool. But **1,582,653 of 3,104,334 distinct test
peptides** recur under other alleles. Excluding them leaves 1,558,174 rows
(8,584 positives and 1,549,590 synthetic negatives). All 272,100 distinct
peptide, allele and label triples in `ms_test_data_1_99.csv.gz` occur in the
main test file. Neither file establishes study independence.

A [2026 HLA-A*02:01 study](https://pubmed.ncbi.nlm.nih.gov/42069060/)
provides a candidate external check. On 2026-12-20 we queried the
[IEDB MHC assays](https://query-api.iedb.org/docs/swagger/) for
[reference 1048681](https://www.iedb.org/reference/1048681). We kept
positive human ligands with `Single allele present` evidence, no recorded
modification and 8–14 standard residues. Of 2,469 distinct peptides,
2,389 occurred in training at some allele and another six occurred in
the main test file. **74 candidate positives** remain. The SHA-256 of the
sorted unique sequences, each followed by a newline, is
`cf1a90f704f99ca3a6e37e9cf2dbdfc9610fd243506a3c4ca2fac8064c13a5da`.

These positives cover one allele and lack measured negatives. We froze
the background sampling rule before scoring. We did not use the candidates
to choose models or tune thresholds.

### HLAIIPred

The [paper](https://www.nature.com/articles/s42003-025-08500-2) describes
one split of Racle and HLA Ligand Atlas data and two models trained with
different negative sampling rules. The [Zenodo release](https://zenodo.org/records/15299217)
also references the Stražar monoallelic data. The released files contain
positive observations only. We counted the files directly because their
totals differ from the cohort totals described in the paper.

| File | Rows | Distinct peptides |
|---|---:|---:|
| `train_positive.csv` | 1,388,555 | 586,558 |
| `valid_positive.csv` | 113,479 | 51,450 |
| `test_positive.csv` | 163,670 | 66,736 |

Training shares no exact peptide sequence with either other split.
Validation and test share 29 distinct peptides. Among distinct test peptides,
1,344 have fewer than nine residues and 2,083 share a contiguous nine-residue
sequence with training or validation. This leaves 63,309 distinct sequences.
A shared nine-residue window is a conservative overlap check. It does not
identify a measured binding core.

A sample can list up to 14 molecules. Assigning a positive label to each
would create unsupported individual labels. Requiring one molecule, a
supported HLA identity, standard residues and no shared nine-residue window
leaves **48,539 positive test rows**. Of these, 24,752 also appear in the
[authors’ Stražar benchmark](https://github.com/pfizer-opensource/HLAIIPred/blob/abe39f4fb0738faa7fd7bf0c8ae33c836aba2139/data/strazar_hlaiipred_benchmark.csv).
Those data and the authors’ antibody benchmark have already been evaluated.

Use an independent human monoallelic class II MS cohort with new studies
and donors. Screen source proteins and shared windows against all three
files and prior benchmarks. The authors resampled human-proteome decoys
each epoch and did not publish their full identities. Negative overlap
cannot be ruled out from the released files.

Two examples illustrate why a publication date alone is insufficient.
[IEDB 1049122](https://www.iedb.org/reference/1049122) assigns the specific
human HLA-DR labels by motif or genotype inference. The class II MS records
in [IEDB 1047619](https://www.iedb.org/reference/1047619) specify human
DR or DQ only at the locus level. Neither establishes individual human
allele labels for an independent comparison.

### PREpiBind

The [data provenance](https://github.com/daylight-00/PREpiBind/blob/646390a5db6fb6081d500fbcb10740f5ea3c9917/data/LICENSE.md)
identifies IEDB ligand and T-cell exports dated 2025-04-21 and 2025-04-01.
The [model card](https://huggingface.co/daylight-00/prepibind) identifies
the selected seed and fold for each checkpoint. In each
[dataset directory](https://github.com/daylight-00/PREpiBind/tree/646390a5db6fb6081d500fbcb10740f5ea3c9917/data/dataset),
validation uses the rows of `train.csv` whose zero-based `Fold` equals
the selected fold. The other four folds supply the fit. Selection compared
validation losses across three seeds and five folds. Exclude all of
`train.csv` for each endpoint.

| Endpoint | Directory and label | Seed / fold | Fit | Validation | Test |
|---|---|---:|---:|---:|---:|
| Qualitative | `full/Target` | 100 / 0 | 90,328 | 22,543 | 48,352 |
| MS | `ms_ql/Target` | 128 / 3 | 62,354 | 15,600 | 33,490 |
| IC50 < 500 nM | `ic50/Target_500` | 128 / 2 | 26,401 | 6,603 | 14,150 |
| IC50 < 1,000 nM | `ic50/Target_1000` | 42 / 1 | 26,404 | 6,600 | 14,150 |

No test row repeats a peptide–MHC pair in the corresponding training file.
The next table counts test **rows**. The window screen excludes any shared
contiguous nine residues against that endpoint’s full training file,
regardless of allele. The last column also requires a supported human HLA
pair and a standard 15-residue peptide. Some released records are mouse data.

| Endpoint | Peptide reused | Pass window screen | Supported positives / negatives |
|---|---:|---:|---:|
| Qualitative | 36,146 | 5,228 | 4,810 / 101 |
| MS | 22,977 | 5,015 | 4,380 / 291 |
| IC50 < 500 nM | 12,182 | 358 | 193 / 106 |
| IC50 < 1,000 nM | 12,182 | 358 | 208 / 91 |

The two IC50 endpoints use the same test pairs. The filtered qualitative
and MS subsets are heavily skewed toward positives. Use them as sensitivity
checks and report class counts alongside any metrics.

For independent tests, start with human IEDB records first released after
2025-04-21. Verify the underlying studies are new and remove duplicates,
shared windows and reused source proteins across all four released endpoints,
including their test sets. Separate MS presentation, qualitative binding and
measured IC50. Retain assay units and censoring and omit measurements whose
bounds do not determine the threshold label. Freeze study IDs, assay IDs,
split rules and file hashes before scoring. The overlap counts above alone
cannot establish external independence.

## Frozen checkpoint comparisons

The [v2 data release](https://github.com/openvax/mhctools/releases/tag/checkpoint-benchmarks-v2)
adds an MLH1 competition assay and its full-length reference protein.
It preserves all five [v1 cohorts](https://github.com/openvax/mhctools/releases/tag/checkpoint-benchmarks-v1),
the row indices from the split audit, a frozen
[IEDB](https://www.iedb.org/) export and 203 [UniProt](https://www.uniprot.org/)
parent sequences. The v2 manifest pins 29 source files. The
[benchmark commands](benchmarks.md#checkpoint-comparisons) verify the
downloads and rebuild all five derived files without running a predictor.

### Selection and controls

For class I, we paired each of the 74 eligible ligands from
[IEDB 1048681](https://www.iedb.org/reference/1048681) with a background
peptide. We excluded exact sequences in either MHCPrime split and all
reported human ligands in this study from the background pool.

For class II, we used the [monoallelic DRB1 study](https://doi.org/10.1038/s42003-025-08692-7)
and the PEAKS peptide table from [MassIVE MSV000094594](https://doi.org/10.25345/C5NP1WW03).
We required positive spectrum counts in the specified cell line, unique
protein assignment, a human source and an unmodified 15-residue sequence.
We excluded any nine-residue window shared with the HLAIIPred or PREpiBind
training, validation or test records, Stražar positives or previously
benchmarked antibody sequences. One of 199 remaining pairs lacked an
exact match in the frozen parent sequences. We retained 198 pairs across
14 HLA-DR molecules and 128 proteins. Both models scored every pair and
the same controls.

Each MS control uses the same parent protein, length and allele as its
observed ligand. We removed observed sequences, split overlaps and previously
chosen controls. In record ID order, we chose the remaining window with the
smallest SHA-256 digest of the UTF-8 string `record|peptide`. These
background peptides may include true ligands. Matched concordance measures
how often a ligand outscores its control, counting ties as half.

For qualitative binding, we used the cellular MHC fluorescence assay in
[IEDB 1046262](https://www.iedb.org/reference/1046262). We excluded shared
nine-residue windows across all PREpiBind splits and both observations of
one pair with conflicting outcomes. The 42 retained pairs include 11 peptides
from two proteins and 13 HLA molecules. We counted low-positive calls as
positive. The [study](https://pubmed.ncbi.nlm.nih.gov/40186192/) predates
the IEDB export cutoff. For the two PREpiBind reproduction checks we used the same
299 published test pairs with the respective threshold labels.

### Measured MLH1 binding at 1,000 nM

[Guyer et al.](https://doi.org/10.1007/s00125-025-06458-8) published their
study on June 9, 2025, after the two April IEDB exports used by PREpiBind.
[ESM Table 4, page 5](https://static-content.springer.com/esm/art%3A10.1007%2Fs00125-025-06458-8/MediaObjects/125_2025_6458_MOESM1_ESM.pdf)
reports detectable binding in competition assays. All ten NUP50 peptides
and two of 15 MLH1 peptides were outside the required length. The remaining
13 were unmodified 15-residue human MLH1 peptides measured against
HLA-DRB1*04:01. We used the reported IC50 column, independent of T cell
responses, and multiplied micromolar values by 1,000 to obtain nanomolar
values. Each source row links to a one-based inclusive protein interval.

We checked all 15 MLH1 sequences against the complete 756-residue
[UniProt P40692](https://www.uniprot.org/uniprotkb/P40692/entry) reference
using the hashes of the source peptides. None of the 748 distinct
nine-residue windows in the protein occurred in the 16
[PREpiBind split tables](https://github.com/daylight-00/PREpiBind/tree/646390a5db6fb6081d500fbcb10740f5ea3c9917/data/dataset)
or its [peptide catalog](https://github.com/daylight-00/PREpiBind/blob/646390a5db6fb6081d500fbcb10740f5ea3c9917/data/unique_epitope_whole.csv).
This includes the beta-chain variants, `ms_ic` and all validation folds.
The audit rejects the cohort if any parent window overlaps, even outside
the measured intervals. The data release was frozen before model scoring.

At the model's strict 1,000 nM cutoff, two measurements were below threshold
and 11 above it. All exceeded 500 nM. The audit retains both class counts
and the CLI declines a 500 nM ranking on these data. Above-threshold
observations still had detectable binding. This small study covers a
single protein and allele, with overlapping intervals and only two
positives. The sequence screen does not establish independence from every
earlier export, donor or pretraining source. The study is kept separate
from the published PREpiBind test subsets.

### CPU results

| Cohort | Predictor | Positive | Comparison rows | AUROC | Average precision | Matched concordance |
|---|---|---:|---|---:|---:|---:|
| `human-i-ms` | MHCPrime | 74 | 74 background | 0.7611 | 0.7930 | 0.7838 |
| `human-ii-ms` | HLAIIPred | 198 | 198 background | 0.8773 | 0.8967 | 0.9141 |
| `human-ii-ms` | PREpiBind MS | 198 | 198 background | 0.7192 | 0.7022 | 0.7677 |
| `human-binding` | PREpiBind qualitative | 28 | 14 measured negatives | 0.6556 | 0.8197 | — |
| `human-ic50-1000` | PREpiBind 1,000 nM | 2 | 11 above threshold | 0.6364 | 0.2917 | — |
| `prepibind-ic50-500` | PREpiBind 500 nM | 193 | 106 at or above threshold | 0.7190 | 0.7798 | — |
| `prepibind-ic50-1000` | PREpiBind 1,000 nM | 208 | 91 at or above threshold | 0.7096 | 0.8364 | — |

The [five original reports](https://github.com/openvax/mhctools/releases/tag/v4.37.0)
and the [MLH1 report](https://github.com/openvax/mhctools/releases/tag/v4.38.0)
include individual scores and model versions. Use each report's `release`
and `sha256` to identify its cohort file, then match `scores_by_record`
to the `record` column in `cohorts.csv.gz`.

Each row contributes equally. AUROC gives half credit for ties. Average
precision uses the precision at each distinct score, weighted by its recall
increment. Only the two class II MS runs compare different models at the
same endpoint on identical observations. Peptides, proteins and alleles
can recur within a cohort. These results describe ranking in each sample.
They cannot establish specificity against true MS negatives, calibration,
or independence from all studies, donors, source proteins and sampled training
negatives. The 299-pair IC50 checks use the authors' test data.
The MLH1 measurement series provides a separate comparison at 1,000 nM only.

### Live IEDB class II quantitative IC50 census (2026-12-27)

To check whether any post-export human HLA class II quantitative IC50 study
provides two-sided coverage at both 500 nM and 1,000 nM with full protein and
study independence ([openvax/mhctools#797](https://github.com/openvax/mhctools/issues/797)),
we queried all 1,670 human HLA class II `nM` rows in the IEDB query API with
`reference_id >= 1043000` (spanning 8 references curated 2023–2026) and
screened them against all 17 pinned PREpiBind tables (63,146 unique peptides,
268,697 nine-residue windows):

- **IEDB `1044682`** (2024 direct submission, Mtb, 1,464 15-mer rows): 1,464 /
  1,464 rows matched PREpiBind exactly (0 unseen pairs).
- **IEDB `1046975`** ([PMID 23553629](https://pubmed.ncbi.nlm.nih.gov/23553629/),
  human midkine `P21741`, published 2013, curated into IEDB after ref `1046880`
  in 2025/2026): 92 quantitative `KD (~IC50)` competitive-fluorescence rows
  (plus 108 qualitative `Negative` rows lacking numeric censoring bounds).
  After excluding 12 rows on unsupported `HLA-DPB1*04:01`/`04:02` (missing alpha
  chain) and 12 rows matching a PREpiBind nine-residue window, **68 clean
  15-mer pairs** remain across 10 HLA-DR alleles (`DRB1*01:01`, `03:01`,
  `04:01`, `07:01`, `11:01`, `13:01`, `15:01`, `DRB3*01:01`, `DRB4*01:01`,
  `DRB5*01:01`) with exact numeric nM values on both sides of **500 nM**
  (25 positive / 43 negative) and **1,000 nM** (33 positive / 35 negative).
  However, because `P21741` itself shares a nine-residue window with PREpiBind
  and the primary publication dates from 2013, it does not satisfy
  whole-protein or post-export study independence.
- **Six remaining references** (`1046988`, `1046880`, `1046350`, `1044953`,
  `1043763`, `1043389`): non-15-mer peptides (12–32 aa) or a single negative
  unmodified 15-mer.

`screen_external_class2_ic50_cohort()`, `parse_ic50_measurement()`, and
`classify_ic50_threshold()` encode these exact censoring-bound, peptide/protein
9-mer, and study/donor provenance checks so future post-export human class II
IC50 cohorts can be audited reproducibly before any model scoring.

## NetMHC release comparisons

[Versioned launcher names](predictors/binding.md#compare-netmhcpan-and-netmhciipan-releases)
and compact names such as `netmhcpan42e` select the same wrapper and patch.
The command, measurement mode and flank setting identify each table run.
As of 4.53.0 the 4.2 and 4.3 wrappers also read patch letters from the
cached allele-listing banner for direct binary paths. A patch letter must
agree with the prediction banner. Unlettered launchers can change with
the local installation. We compared
4.2c, 4.2e and 4.2f side by side for class I and 4.3b, 4.3h and 4.3k
for class II. Regression tests also check the native 3.x
NetMHCIIpan headers against the same SMAD4 window. Version 3.0 omits
`Core_Rel`, 3.1 adds it, and 3.2 starts numbering windows at one.
Both result formats use the named affinity and rank columns and report
zero-based offsets.

In the [PRAME comparison](predictors/prame.md), NetMHCpan 4.2c and 4.2f
returned identical peptide-only binding and eluted-ligand percentile ranks
for all 2,500 HLA-A*02:01 windows. Supplying source flanks changed the
top binding prediction from PRAME 435-443 to 100-108 in both builds.
With flanks, the builds shared nine of the ten highest-ranked binding
predictions. The comparison measures agreement between models on one protein.

## Streaming NetMHC predictions

MHCTools 4.53.0 adds [`iter_predict_dataframe()`](predictors/binding.md#stream-netmhc-scores)
for class I 4.2 and class II 4.3. The iterator consumes one batch, groups
identical model inputs, and splits the peptide list among workers. Each worker
can pass several alleles to one executable. The parser uses column names
and per-file positions to fill a NumPy array directly. It checks peptides,
alleles, missing rows and duplicates before restoring the original order.
Each frame has one row per input occurrence and allele, with EL and BA
in separate columns. Peak memory depends on batch size and allele count.
The CLI's `predict-table --chunk-size` batches the regular table annotation
workflow, retaining its per-row allele selection and output columns.

### Measurements on human PRAME

On a 10-core Apple M1 Pro with 32 GB RAM, we timed one pass per condition
from the first iterator call through writing Zstandard-compressed Parquet.
Model construction and readback were outside the timer. The native arm64
executables returned both BA and EL. Class I used the 2,500 windows of
lengths 8–12 in the PRAME comparison. Class II used the 2,955 windows of
lengths 15–20. Each run fit in one 10,000-input batch. We used `HLA-A*02:01`,
`A*01:01`, `B*07:02`, `B*08:01`, `C*07:01` and `C*07:02` for class I and HLA-DRB1
alleles 01:01, 03:01, 04:01, 07:01, 11:01 and 15:01 for class II.

| Build | Workers | Pairs per run | Peptide-only pairs/s | Flanked pairs/s |
|---|---:|---:|---:|---:|
| NetMHCpan 4.2f | 1 | 15,000 | 655 | 590 |
| NetMHCpan 4.2f | 4 | 15,000 | 2,333 | 2,205 |
| NetMHCpan 4.2f | 8 | 15,000 | 3,458 | 3,158 |
| NetMHCpan 4.2f | 10 | 15,000 | 3,105 | 3,154 |
| NetMHCpan 4.2c | 8 | 15,000 | 3,741 | 2,734 |
| NetMHCIIpan 4.3k | 8 | 17,730 | 3,033 | 3,214 |

Eight workers were a good starting point on this machine. Timings vary
with hardware, concurrent work, peptide lengths and allele count. We also
verified the 4.2e, 4.3b and 4.3h Linux builds under emulation, excluding
them from native timing comparisons. For HLA-A*02:01, all five printed
measurements matched the [PRAME comparison](predictors/prame.md) across
the 10,000 combinations of peptide, build and flank condition.

A separate memory test cycled three PRAME windows through 1,850,000
inputs with six alleles, flanks and 4.2f. We checked and released each
60,000-row frame before reading the next. Across 185 batches the iterator
returned 11.1 million rows. Peak Python process memory reached 392 MiB
by batch 10 and 394 MiB by the final batch, excluding child processes.
This test exercises repeated inputs and output expansion. It does not
estimate runtime or peak memory for a proteome of distinct peptides.

## NetMHCpan and NetMHCIIpan protein context

In 4.53.1, NetMHCpan 4.2c and later 4.2 builds and NetMHCIIpan 4.3
default to `alanine_pad_flanks=True`. Only unavailable positions in the
three-residue flanks receive alanine. Supplied `X` residues stay `X`.
The [class I](https://services.healthtech.dtu.dk/services/NetMHCpan-4.2/)
and [class II](https://services.healthtech.dtu.dk/services/NetMHCIIpan-4.3/)
DTU services offer this choice for FASTA input (`-termAcon`). MHCTools
constructs explicit context strings. Set `alanine_pad_flanks=False` to
reproduce the X padding in the 4.53.0 benchmarks and the PRAME comparison.

In [terminal controls](https://github.com/openvax/mhctools/issues/977),
NetMHCIIpan 4.3k gave the same 13-alanine peptide a 21.89% elution rank
inside a polyalanine sequence and 0.00% with both sides X-padded.
Padding with alanine restored 21.89%. This sensitivity can confound comparisons
when terminal windows differ in frequency between groups. The control measures sensitivity
to encoding and provides no experimental evidence of binding.

We checked both padding settings against native FASTA output for eight
positions per build (NetMHCpan 4.2c, 4.2e, 4.2f and NetMHCIIpan 4.3b,
4.3h, 4.3k). All 96 elution scores and ranks matched at printed precision.
On 4.2f and 4.3k, both EL and BA scores and ranks also matched on 64
flank combinations per build and padding setting.

In 4.53.0 `use_flanks=False` and the `-no-flank` spec suffix set both radii
to zero, even on tables with flanks. The context encoder validates only
the three nearest external residues on each side, stops at `*` and maps
`U`, `B`, `Z`, `J` and `O` in those flanks to `X`. Window scans omit
peptides spanning these residues, `X` or a stop. Tests use the human
[GPX1 sequence](https://www.uniprot.org/uniprotkb/P07203/entry) around
selenocysteine 49 to check offsets on both sides of the omitted windows.

As of MHCTools 4.52.38, `predictor_metadata()` reports three residues on
each side for NetMHCpan 4.2c and later 4.2 builds and NetMHCIIpan 4.3.
Bare 4.2 names describe the context-capable class. Pass a live instance
or an exact release to identify 4.2a and 4.2b, which report zero on both sides.

MHCTools 4.52.34 uses [source-protein context](predictors/binding.md#protein-context-for-class-i-and-class-ii)
for NetMHCpan 4.2c and later 4.2 builds and NetMHCIIpan 4.3 when flanks
are available. Earlier wrappers discarded these inputs. The
[class I study](https://doi.org/10.3389/fimmu.2025.1616113) found an
improvement for eluted ligands that did not carry over to CD8 epitope
prediction. The [class II study](https://doi.org/10.1126/sciadv.adj6367)
found gains for eluted ligands at DR, DP and DQ, largest at DQ. Its CD4
epitope benchmark used no context. The calibrated class I composite
continues to use its original peptide-only NetMHCpan inputs.

The adapters key predictions by peptide and the 12 residues spanning
its two boundaries. They map native row positions within each file back
to the corresponding input before expanding repeats. NetMHCIIpan builds
before 4.3j require a numeric target between peptide and context. The
adapter supplies an unused placeholder. Newer builds and NetMHCpan 4.2c+
accept the two columns directly. Regression tests compare scores, ranks
and affinity estimates with native FASTA scans of human preproinsulin
(UniProt P01308, residues 12–32), including both termini. Local validation
used 4.2c, 4.2e, 4.3e and 4.3k.

Version 4.55.2 uses the [MixMHC2pred context format](https://github.com/GfellerLab/MixMHC2pred#required-arguments)
for protein windows and explicit flanks. Each boundary contributes three
residues inside the peptide and three outside it. A dash marks positions
beyond the protein, and X marks unknown residues. The adapter matches each
score to the peptide and context echoed by the executable. In a direct
2.0.2 comparison for HLA-DRB1*15:01, `GELIGTLNAAKVPAD` scored 0.909 with
context `---GELPAD---` and 0.874 with `AAAGELPADCCC`. Omitting both flank
arguments still selects peptide-only scoring.

## Offline predictor planning

HLAIIPred checks the [released alpha and beta tables](https://github.com/pfizer-opensource/HLAIIPred/tree/abe39f4fb0738faa7fd7bf0c8ae33c836aba2139/mhcII)
both when constructing the predictor and before splitting explicit pairs
across devices. Its supported alleles are limited to those tables. AEGIS and
NetMHCIIpan 4.x can resolve additional alleles from
[mhcseqs](https://github.com/pirl-unc/mhcseqs). Their worker plans include
the package and the separate catalog installation.

Version 4.55.0 separates CLI name discovery from installation checks.
`predictor_catalog()` lists the names accepted by `--predictor` and groups
aliases by their default CLI configuration. Validation and shell completion
read the same registry. Release pins and flank modifiers are parsed separately.
The planning registry additionally describes models that need other inputs,
such as T cell receptors.

Version 4.54.0 adds [offline planning](api.md#plan-a-predictor-run-offline)
for the 95 registered predictor names. The planner parses allele identities
with [mhcgnomes](https://github.com/pirl-unc/mhcgnomes), then checks the
adapter's native representation against locally available vocabulary or
sequence data. It preserves an explicit class II pair. For example, the
presence of a DQ beta chain alone cannot establish support for a particular
alpha/beta combination. HLApollo exposes its final lookup only at inference,
so its offline check covers the wrapper's allele format and locus restrictions.

The runtime registry separates host dependencies from isolated worker
interpreters. Native Graph-pMHC uses PyTorch without the upstream DGL
training environment. NetCleave uses a separate TensorFlow interpreter.
Licensed executables remain manual installation inputs. We checked resolution
of all 38 distinct MHCTools keys declared in the local
[Topiary](https://github.com/openvax/topiary) proteome planner and verified
that catalog queries on all six installed NetMHC pan builds ran without
importing PyTorch or TensorFlow. These checks establish metadata coverage.
Image construction and scheduling remain responsibilities of the caller.

## Uncataloged IPD-MHC alleles and percentile-rank calibration

Version 4.54.0 enforces the shared percentile grid used by the version 1
calibration file. Previously, if one table used ranks `(0, 5, 100)` and the
outer grid was `(0, 50, 100)`, a score at the middle knot changed from the
5th to the 50th percentile on reload. Construction and serialization now
reject mismatches for individual alleles and both pooled fallback types.
Older files retain only the outer grid. If the original grids differed,
rebuild the affected calibration from its original scores.

Versions 4.52.11 and 4.52.12 extend [NetMHCpan](predictors/binding.md#netmhcpan)
and [NetMHCIIpan](predictors/binding.md#netmhciipan) to alleles outside the
bundled DTU catalogs (such as canine `DLA-64*001:01`, `DLA-DRB1*001:01`, feline
`FLA-E*003:01`, and macaque `Mafa-*` alleles) using
[mhcseqs](https://github.com/pirl-unc/mhcseqs), a catalog of curated MHC
groove and pseudosequence records normalized with
[mhcgnomes](https://github.com/pirl-unc/mhcgnomes). Resolution enforces class
matching, complete groove coverage, and non-pseudogene status before accepting
an uncataloged allele. When a matching 34-residue threshold file already exists
in the DTU installation (for example, `Mafa-A1*001:01` sharing the
`Mamu-A1*001:01` pseudosequence), MHCTools invokes `-hlapseudo` and matches
native `-a` scores to six decimal places. For novel pseudosequences without
precomputed DTU `.thr` files, MHCTools passes `-hlaseq` (and `-hlaseqA` for
class II alpha chains), remaps `USER_DEF` back to the canonical allele name,
and preserves missing DTU ranks (`NA` or `-99.900`) as `None`.

Version 4.52.13 adds [RankCalibrator](api.md#percentile-rank-calibration) with
bundled GRCh38 reference-proteome quantile tables for `BigMHC_EL` and
`CapHLA_EL`. Version 4.52.23 adds `RankCalibrator.fit_from_scores()` and
optional `rank_calibrator=` wiring on `NetMHCpan*` and `NetMHCIIpan*` so
callers can supply empirical reference-proteome quantile tables for novel
`-hlaseq` pseudosequences. Calibration fills only missing `percentile_rank`
values and never overwrites native DTU percentile ranks or applies EL knots to
binding-affinity predictions in `-BA` dual-output runs.

We tested predicting `.thr.el` tail knots directly from the 34-residue
pseudosequence without running empirical background peptides (1-NN and 5-NN
BLOSUM62 and BLOSUM62 ridge regression across random 800-allele holdouts and a
leave-DLA-out canine split). Pseudosequence-only prediction remained noisy in
the strong- and weak-binder tails (0.5% and 2.0% rank), particularly
cross-species on DLA where single pocket substitutions shift NetMHCpan's EL
score scale non-linearly. Empirical calibration on random reference peptides
(scored once per novel pseudosequence and serialized via
`RankCalibrator.to_dict()`) avoids tail-extrapolation error and is the
recommended path.

## Additional Class I, Class II, and processing backends

Versions 4.52.14 through 4.52.18 add four presentation models and remove the
external workbook dependency from [ERAMER](predictors/processing.md#eramer):

- **ERAMER (4.52.14)**: parses upstream `PWM.xlsx` with Python's standard
  library (`zipfile` and `xml.etree.ElementTree`), removing the `openpyxl`
  runtime dependency while preserving the clean-room GPL boundary.
- **DeepMHCIIpro (4.52.15)**: class II EL, BA, and epitope predictor with
  optional 3-residue N/C flanking context, executed in an isolated worker
  subprocess to keep its GPL-3.0 runtime separate from Apache-2.0 MHCTools.
- **Graph-pMHC (4.52.16)**: class II presentation model with optional
  5-residue N/C flanking context; inference runs in pure PyTorch without
  requiring DGL.
- **AEGIS (4.52.17)**: CC-BY-4.0 class II presentation ensemble covering human
  HLA-DR/DP/DQ and NOD mouse `H2-IAg7` (9-33 residues); checkpoints load
  directly with PyTorch (`weights_only=True`) without PyTorch Lightning or
  Hydra.
- **HLApollo (4.52.18)**: class I flanked presentation wrapper (10-residue N/C
  flanks, 8-12 residues) supporting local Linux x86_64 binaries and Docker
  execution.
- **SPEARMINT (4.52.25)**: MIT-licensed class I complex stability predictor
  (`Kind.pMHC_stability`, half-life in hours; Karthikeyan, Vincent &
  Rubinsteyn, bioRxiv 2026) using the multimer-aware ESM2-650M MINT backbone
  over full MHC class I heavy-chain sequences with FiLM assay (`SPA`,
  `Purified_Fluor`, `Cellular_Fluor`, `Other`) and temperature (°C)
  conditioning. Runs in pure PyTorch with a built-in `.safetensors` reader
  (no `transformers` or `safetensors` dependency) and supports Stage 3 and
  Stage 2 checkpoints.

## Hardware-aware execution and proteome-scoring primitives

Versions 4.52.19 through 4.52.23 align execution planning across PyTorch and
command-line predictors and expose low-level primitives consumed by downstream
whole-proteome pipelines in [Topiary](https://github.com/openvax/topiary):

- **Hardware planning and multi-GPU sharding (`mhctools.hardware`)**:
  `detect_hardware()` probes CUDA GPUs, free VRAM, Apple Silicon MPS,
  cgroup-aware CPU counts, host RAM, and Docker availability. Each predictor
  declares a `PredictorCapabilities` manifest consumed by `plan_execution()`,
  with uniform `device="auto"`, `num_workers="auto"`, and `batch_size="auto"`
  defaults and CLI flags (`--device`, `--num-workers`, `mhctools hardware`).
  `BigMHC`, `CapHLA`, `GraphPMHC`, and `AEGIS` support multi-GPU data-parallel
  sharding via `shard_across_devices()`, and sharded CPU subprocesses pin
  `OMP_NUM_THREADS=1`, `MKL_NUM_THREADS=1`, and `OPENBLAS_NUM_THREADS=1`.
- **Vectorized BigMHC encoding (4.52.20)**: `BigMHC` replaces per-peptide
  Python encoding with a `(256, 20)` NumPy lookup table and caches the encoded
  unique-allele bank per device.
- **Declarative predictor metadata (`mhctools.metadata`, 4.52.23)**:
  `predictor_metadata()` and `list_predictor_metadata()` return frozen
  `PredictorMetadata` records describing N/C flank radii, mature peptide and
  N-extended precursor length bounds, minimum C-flank lengths, allele
  dependence, MHC class, and canonical license tier without importing PyTorch
  or TensorFlow.
- **Single-pass multi-mode cleavage and aligned TAP precursors (4.52.23)**:
  `ProcessingPredictor.predict_multi_mode()` and
  `predict_proteins_multi_mode()` evaluate multiple cleavage aggregation modes
  (`cterm`, `nterm_cterm`, `internal_survival`, `cterm_max_internal`) from a
  single `cleavage_batch()` pass while preserving Pepsickle's three-residue
  C-flank guard per mode. `DeepTAP.predict_precursors()` now clips overhangs to
  at most 17 residues and emits missing placeholders for over-length peptides
  in flanked batches, matching `TAPSMM` and `ERAMER`.

## Reproducing the split counts

Use the source releases linked above. Compare the literal `seq` and
`allele` columns for MHCPrime and the `Epi_Seq` and `HLA_Name` columns for
PREpiBind. For HLAIIPred, use `peptide` and count distinct nonzero entries
in `allele1` through `allele14`. Match single molecules to the released
chain tables. Remove unsupported residues before counting usable inputs.
All overlap comparisons ignore the outcome label. The one exception is the
MHCPrime subset check, which also compares the labels.

SHA-256 digests below identify the source files used for the audit. The
MHCPrime hashes cover compressed bytes. The PREpiBind paths are relative
to `data/dataset/`.

```text
997444670c0a758054975f57f2391c082442f75f9872d7829009aea30ecb0715  ms_train_data.csv.gz
3c0865cb8e2378d2b0d4fcbc44569763d068d245e601092996c1f2bb69914262  ms_test_data.csv.gz
3e2e5f0f8e34b3f2ca3b6e39bc6fd53c0ee13db2cd7441eb353827f6a64cfb4f  ms_test_data_1_99.csv.gz
ee52c262cd236b227c7c4adc6476309b73e0d73c27b080bf14973a7783221f0e  train_positive.csv
d1fb245d1882164c05d3bf8136f25455e25a943fb4bc11c2bd531cda85f10861  valid_positive.csv
e2d3ee8a879b4ab300dddd31425df3386cdb1c3c49202344dee5c872080a13f6  test_positive.csv
393eabf79765dfb35b93a80f5fcefd5b817bff5c1d47341b338f180dd3ae6fee  strazar_hlaiipred_benchmark.csv
9d8e8d7ada4d94e2b7f6199577a3870c7b346f3768c20e1ae86bca3e34a5ca3c  full/train.csv
6afa766bd86a614d53eea3fad9387ecc72c91b3d7bd21ef73af5b9c276a07f2a  full/test.csv
7c82e955dda939cb025084b3bf44b1fd967da2c887092f4fb38b21f4a3411f4c  ms_ql/train.csv
f95b5dda809f80ac69c41f0b809c4776087e8aecf16ba6d073bd6d18fa29e31b  ms_ql/test.csv
dec41abbe6ae01d0aa470c5aea76367460a6b0c1a35c084623b1ded8695a7121  ic50/train.csv
d6a32d7440258efca3fd0aafe215fc2d95fb05cd83778d4e4189683fe336e022  ic50/test.csv
```
