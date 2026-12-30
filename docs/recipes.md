# Recipes

Short answers to common tasks. Each assumes you have a predictor built as in the
[quickstart](getting-started.md#predict-for-peptides).

## Scan proteins instead of peptides

`predict_proteins()` takes a dictionary of sequences and returns
`{sequence_name: list[PeptideResult]}`, with each result's `offset` set:

```python
proteins = predictor.predict_proteins(
    {"TP53": "MEEPQSDPSVEPPLSQETFS...", "KRAS": "MTEYKLVVVGAGGVGKS..."},
    peptide_lengths=[9, 10],
)

for r in proteins["TP53"]:
    if r.affinity and r.affinity.value < 500:
        print(f"  offset={r.offset} {r.peptide} IC50={r.affinity.value:.0f}")
```

Repeated inputs are scored once within a scan, and every original source and
offset remains in the results. For flank-aware predictors such as MHCflurry,
the peptide and both flank strings must match exactly to reuse a prediction;
different or boundary-shortened contexts remain separate inputs.

## Run many samples with different genotypes

```python
from mhctools import MultiSample, MHCflurry

ms = MultiSample(
    samples={
        "pat001": ["HLA-A*02:01", "HLA-B*07:02"],
        "pat002": ["HLA-A*01:01", "HLA-B*08:01"],
    },
    predictor_class=MHCflurry,
)

results = ms.predict(["SIINFEKL", "GILGFVFTL"])       # {sample: [PeptideResult]}
protein_results = ms.predict_proteins({"TP53": "MEEPQ..."})  # {sample: {seq: [...]}}

df = ms.predict_dataframe(["SIINFEKL"])               # flat, with sample_name
df = ms.predict_proteins_dataframe({"TP53": "MEEPQ..."})
```

## Add predictor scores to an existing table

A benchmark table usually has columns like `sample_id`, `hit`, `peptide` and a
per-row genotype, and needs scores appended. `annotate_table` is I/O-free and works on any `DataFrame`:

```python
from mhctools import annotate_table

annotated = annotate_table(
    df,
    ["netmhcpan42c-ba:ic50_c", "netmhcpan42f-ba:ic50_f"],
    allele_column="hla")
```

This compares two installed builds on the same rows. The default peptide
column is `peptide`. Set `allele_column` to the column holding each row's
alleles. The [CLI equivalent](cli.md#annotate-a-table-predict-table) reads
and writes CSV. See the [PRAME example](predictors/prame.md) to compare
percentile ranks with and without source flanks.
