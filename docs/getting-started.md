# Quickstart

This guide takes you from installation to your first peptide-MHC prediction
with [MHCflurry](predictors/binding.md#mhcflurry), reading the results, and
switching to another predictor. Requires Python 3.11+ and pandas 3.x.

## Install

```sh
pip install mhctools
mhctools fetch mhcflurry
```

MHCflurry is installed with mhctools; `mhctools fetch mhcflurry` downloads its
model weights. Most other predictors use either `mhctools fetch <name>` or a
local installation. See [installing models](artifacts.md) for all tools and
`mhctools ls` / `mhctools predictors` to check what is ready on your machine.

## Predict for peptides

Create a predictor with the alleles you want to score and call `predict()`:

```python
from mhctools import MHCflurry

peptides = ["SIINFEKL", "GILGFVFTL"]
predictor = MHCflurry(alleles=["HLA-A*02:01", "HLA-B*07:02"])
results = predictor.predict(peptides)
```

`predict()` returns one `PeptideResult` per input peptide in the same order,
containing predictions across all requested alleles.

## Read the results

Accessors such as `result.affinity`, `result.presentation`, and
`result.processing` select the strongest prediction of each kind across
alleles (or `None` if the predictor does not emit that kind). For affinity,
`value` is the predicted IC50 in nM:

```python
for result in results:
    if result.affinity is not None:
        print(result.peptide, result.affinity.allele, f"{result.affinity.value:.1f} nM")
```

To inspect every prediction, iterate over `result.preds` or call
`result.filter(allele="HLA-A*02:01")`.

For a pandas table, call `predict_dataframe()`:

```python
df = predictor.predict_dataframe(peptides)
print(df[["peptide", "allele", "kind", "value", "percentile_rank"]])
```

The DataFrame has one row per prediction (peptide x allele x kind). See
[results and DataFrames](results.md) for all fields and columns.

## Scan proteins or annotate a table

To extract and score windows from full protein sequences, use
`predict_proteins()`:

```python
by_protein = predictor.predict_proteins(
    {"OVA": "MGSIGAASMEFCFDVFKELKVHHANENIFYCPIAIMSALAMVYLGAKDSTRTQINKVVRFDKLPGFGDSIEAQCGTSVNVHSSLRDILNQITKPNDVYSFSLASRLYAEERYPILPEYLQCVKELYRGGLEPINFQTAADQARELINSWVESQTNGIIRNVLQPSSVDSQTAMVLVNAIVFKGLWEKAFKDEDTQAMPFRVTEQESKPVQMMYQIGLFRVASMASEKMKILELPFASGTMSMLVLLPDEVSGLEQLESIINFEKLTEWTSSNVMEERKIKVYLPRMKMEEKYNLTSVLMAMGITDVFSSSANLSGISSAESLKISQAVHAAHAEINEAGREVVGSAEAGVDAASVSEEFRADHPFLFCIKHIATNAVLFFGRCVSP"},
    peptide_lengths=[8, 9],
)
```

To append scores to an existing pandas DataFrame or CSV, use `annotate_table()`
or `mhctools predict-table`. See [recipes](recipes.md) and the
[command-line guide](cli.md).

## Switch predictors

Most predictors share the same `predict()` / `predict_dataframe()` /
`predict_proteins()` interface. Swap the class to run another model:

```python
from mhctools import Calis, NetMHCpan42

# Licensed local NetMHCpan 4.2 install
netmhc = NetMHCpan42(alleles=["HLA-A*02:01", "HLA-B*07:02"])
netmhc_results = netmhc.predict(peptides)

# Built-in allele-independent immunogenicity baseline (no download required)
calis_results = Calis().predict(peptides)
```

Predictors in other families may also accept flanking residues (`n_flanks=`,
`c_flanks=`) or TCR sequences; see [input shapes](predictors/index.md#input-shapes).

## Next steps

- [Choose a predictor](choosing.md) for your biological question and license constraints.
- [Browse recipes](recipes.md) for protein scans, multi-sample runs, `Panel`, and table annotation.
- [Use the CLI](cli.md) to run predictions from the terminal.
- Read [prediction kinds](kinds.md) and [known limits](limitations.md) before comparing scores.
