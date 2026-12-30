# Recipes

Practical patterns for everyday workflows. Each example assumes you have
installed mhctools and fetched the model weights as in the
[quickstart](getting-started.md#predict-for-peptides).

## Scan proteins instead of peptides

`predict_proteins()` slices each protein into windows of the requested lengths
and returns `{sequence_name: list[PeptideResult]}` with each result's
zero-based `offset`:

```python
from mhctools import MHCflurry

predictor = MHCflurry(alleles=["HLA-A*02:01", "HLA-B*07:02"])
proteins = predictor.predict_proteins(
    {"TP53": "MEEPQSDPSVEPPLSQETFS...", "KRAS": "MTEYKLVVVGAGGVGKS..."},
    peptide_lengths=[9, 10],
)

for r in proteins["TP53"]:
    if r.affinity and r.affinity.value < 500:
        print(f"offset={r.offset} {r.peptide} {r.affinity.allele} IC50={r.affinity.value:.0f} nM")
```

Repeated windows are scored once per scan while every original source and
offset stays in the output. Flank-aware predictors (such as MHCflurry and
NetMHCpan 4.2) extract source flanks automatically and only deduplicate when
the peptide and both flanks match.

Use `predict_proteins_dataframe()` for a flat pandas table directly.

## Run multiple samples with different genotypes

`MultiSample` takes a mapping from sample name to allele list, runs the union
of alleles efficiently, and maps results back to each sample:

```python
from mhctools import MHCflurry, MultiSample

ms = MultiSample(
    samples={
        "pat001": ["HLA-A*02:01", "HLA-B*07:02"],
        "pat002": ["HLA-A*01:01", "HLA-B*08:01"],
    },
    predictor_class=MHCflurry,
)

results = ms.predict(["SIINFEKL", "GILGFVFTL"])              # {sample: [PeptideResult]}
protein_results = ms.predict_proteins({"TP53": "MEEPQ..."})  # {sample: {seq: [...]}}

df = ms.predict_dataframe(["SIINFEKL"])                      # flat table with sample_name
df_prot = ms.predict_proteins_dataframe({"TP53": "MEEPQ..."})
```

## Combine predictors in a Panel

`Panel` runs multiple predictors together, caches shared upstream outputs, and
automatically wires dependencies (such as binding affinity and foreignness into
`NeoantigenFitness` or `TESLAClassifier`):

```python
from mhctools import Calis, DeepTAP, MHCflurry, Panel

panel = Panel({
    "mhc": MHCflurry(alleles=["HLA-A*02:01"]),
    "tap": DeepTAP(),
    "calis": Calis(),
})

results = panel.predict(
    ["GILGFVFTL", "SIINFEKL"],
    n_flanks=["KGILG", "GLEQL"],
    c_flanks=["TVPSE", "TEWTS"],
)
tidy_df = panel.predict_dataframe(["GILGFVFTL", "SIINFEKL"])
```

To merge `PeptideResult` lists produced separately, call
`merge_peptide_results([results_a, results_b])`.

## Add predictor scores to an existing table

`annotate_table()` appends predictor columns to a pandas DataFrame in memory
without writing files:

```python
import pandas as pd
from mhctools import annotate_table

df = pd.DataFrame({
    "peptide": ["GILGFVFTL", "SIINFEKL"],
    "hla": ["HLA-A*02:01", "HLA-A*02:01,HLA-B*07:02"],
})

annotated = annotate_table(
    df,
    ["mhcflurry", "calis"],
    allele_column="hla",
)
```

Each predictor adds its default output column(s) plus a `*_best_allele` column
when alleles are supplied. To pick or rename a specific field, pass
`NAME:OUTPUT_COLUMN:FIELD` (for example `"netmhcpan42-ba:ic50_nm:affinity"`).
If your table includes `n_flank` and `c_flank` columns, flank-aware predictors
use them automatically.

For CSV files from the shell, use
[`mhctools predict-table`](cli.md#annotate-a-table-predict-table).

## Plan allele support and runtimes offline

Before launching a cluster job, check which alleles each predictor supports and
what dependencies it needs without loading weights or starting subprocesses:

```python
from mhctools import filter_supported_alleles, runtime_requirements

accepted, rejected = filter_supported_alleles(
    "mhcflurry", ["HLA-A*02:01", "HLA-DRB1*01:01"]
)
print("accepted:", accepted)
print("rejected:", rejected)
print(runtime_requirements("mhcflurry").to_dict())
```

The CLI equivalent is `mhctools predictors mhcflurry --check plan --alleles 'HLA-A*02:01'`.

## Stream large NetMHCpan runs

For proteome-scale inputs on NetMHCpan 4.2 or NetMHCIIpan 4.3, stream
per-allele DataFrame chunks with `iter_predict_dataframe()` instead of holding
every `PeptideResult` in memory. See
[stream NetMHC scores](predictors/binding.md#stream-netmhc-scores).
