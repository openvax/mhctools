# Predictors overview

mhctools wraps MHC binding, presentation, stability, antigen-processing,
immunogenicity, foreignness, TCR-recognition, peptide half-life, and
cell-penetration predictors behind a shared Python and CLI interface.

For help picking a model, see [choosing a predictor](../choosing.md). For exact
Python class names, CLI names, and installation routes, see the
[predictor matrix](../predictor-matrix.md). Read
[known limits](../limitations.md) before interpreting scores across models.

## Predictor families

| Family | What it predicts | Guide |
|---|---|---|
| MHC binding, presentation & stability | Class I/II IC50 affinity, eluted-ligand presentation, pMHC complex half-life | [MHC binding and presentation](binding.md) |
| Antigen processing | Proteasomal and endolysosomal cleavage, TAP transport, ERAP1 trimming | [Antigen processing](processing.md) |
| Immunogenicity | CD8+ and CD4+ T-cell immunogenicity scores | [Immunogenicity](immunogenicity.md) |
| Foreignness | Self-proteome dissimilarity and pathogen-epitope homology | [Foreignness](foreignness.md) |
| TCR specificity | Paired TCR-pMHC recognition | [TCR specificity](tcr.md) |
| Peptide half-life | Free parent-peptide stability in solution or serum | [Peptide half-life](peptide-pk.md) |
| Cell penetration | CPP classification scores (not physical uptake) | [Cell penetration](uptake.md) |

For bond-level enzyme cleavage evidence across cytosolic, endosomal, and
extracellular proteases, see the
[peptidase cleavage API](../cleavage/index.md). `RandomBindingPredictor` is
built in as a null baseline for testing and evaluation.

## Input shapes

| Shape | Call pattern | Examples |
|---|---|---|
| Peptides + alleles | `Predictor(alleles=...).predict(peptides)` | MHCflurry, NetMHCpan, NetMHCIIpan, MixMHCpred, BigMHC, CapHLA, SPEARMINT, PRIME, DeepImmuno |
| Peptides + flanks | `predict(peptides, n_flanks=..., c_flanks=...)` | Pepsickle, NetChop, NetCleave, `CleavagePeptidePredictor` (also optional on MHCflurry, NetMHCpan 4.2, NetMHCIIpan 4.3, DeepTAP, ERAMER) |
| Peptides only | `predict(peptides)` | Calis, DeepTAP, TAP SMM, ERAMER, WEIRDO, IEDBForeignness, SelfDissimilarity, Cavaco, PeptiVerse, PlifePred2 |
| Peptides + reference | `predict(peptides, reference_peptides=...)` | NeoAg GBM, NeoantigenFitness, TESLAClassifier (also `abundances=`) |
| Peptides + TCR | `predict_pairs([(peptide, tcr)])` or `predict(peptides, tcrs)` | NetTCR, Tulip (with `mhc=`) |
| TCRs for a fixed target | `predict_tcrs(tcrs)` | MixTCRpred |
| Structured chemistry | `predict([PeptideInput(...)])` | Cavaco, PeptiVerse, PeptiVerse CPP, peptidase cleavage models |

Every peptide-level predictor also supports `predict_proteins()` to scan full
protein sequences and `predict_dataframe()` / `predict_proteins_dataframe()`
for flat pandas output. See [results and DataFrames](../results.md).

## Combining predictors

Use `Panel` to bundle predictors into one reusable object. `Panel` runs each
upstream predictor once and wires shared `Kind` predictions automatically into
downstream composites such as `NeoantigenFitness` and `TESLAClassifier`:

```python
from mhctools import Calis, IEDBForeignness, MHCflurry, NeoantigenFitness, Panel

panel = Panel({
    "mhc": MHCflurry(alleles=["HLA-A*02:01"]),
    "iedb": IEDBForeignness(reference_peptides=["GILGFVFTL"]),
    "calis": Calis(),
    "fitness": NeoantigenFitness(),
})

results = panel.predict(["SIINFEKL"], reference_peptides=["SIINFEKV"])
tidy_df = panel.predict_dataframe(["SIINFEKL"], reference_peptides=["SIINFEKV"])
wide_df = panel.annotate(candidates_df, allele_column="allele")
```

For quick one-off DataFrame annotation without building a `Panel`, call
`annotate_table(df, ["mhcflurry", "calis"], allele_column="allele")`. To merge
separate `PeptideResult` lists, use `merge_peptide_results([r1, r2])`.

Per-bond cleavage models (such as `ITCellCleavage` or `PhageScout`) can join a
`Panel` via `.as_peptide_predictor(scoring=...)`; see
[bond cleavage calibration](../cleavage/calibration.md) for calibrated
probability aggregations.

## Peptide lengths

`predict_proteins()` and the CLI use narrow default window lengths when you do
not specify them:

| Predictors | Default scan lengths |
|---|---|
| NetMHCpan, MHCflurry, MixMHCpred, HLApollo, SPEARMINT, TLStab, PRIME, Pepsickle, NetChop, `RandomBindingPredictor` | 8-12 |
| NetMHC, NetMHCcons, SMM / SMM-PMBEC | 9 |
| NetMHCIIpan | 15-20 |
| MixMHC2pred, DeepMHCIIpro, Graph-pMHC, AEGIS, HLAIIPred, PREpiBind | 15 |
| NetCleave | 8-12 (class I), 15 (class II) |
| NetMHCstabpan | none (pass `peptide_lengths=`) |

Override lengths per call or at construction:

```python
predictor.predict_proteins(proteins, peptide_lengths=[8, 9, 10, 11, 12])
MHCflurry(alleles=["HLA-A*02:01"], default_peptide_lengths=[8, 9, 10])
```

On the command line, pass `--mhc-peptide-lengths 8-12`. Explicit calls to
`predict()` are bounded only by each model's supported range (for example
MixMHCpred 8-14, CapHLA 7-25, DeepImmuno 9-10, ERAMER 9-16, PlifePred2 12-100).
