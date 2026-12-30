# mhctools

mhctools is a Python library and CLI for running MHC binding, presentation,
stability, antigen-processing, immunogenicity, and TCR-recognition predictors
through a single interface. It normalizes allele names with
[mhcgnomes](https://github.com/pirl-unc/mhcgnomes) and returns consistent Python
objects or pandas DataFrames across every wrapped tool.

## Quickstart

Install mhctools and download the default
[MHCflurry](predictors/binding.md#mhcflurry) weights:

```sh
pip install mhctools
mhctools fetch mhcflurry
```

Run a prediction in Python:

```python
from mhctools import MHCflurry

predictor = MHCflurry(alleles=["HLA-A*02:01", "HLA-B*07:02"])
results = predictor.predict(["SIINFEKL", "GILGFVFTL"])
df = predictor.predict_dataframe(["SIINFEKL", "GILGFVFTL"])
```

Or on the command line:

```sh
mhctools --sequence SIINFEKL GILGFVFTL --predictor mhcflurry --mhc-alleles 'HLA-A*02:01'
```

Walk through results, protein scans, and switching predictors in the
[quickstart guide](getting-started.md).

## What you can predict

| Task | Guide | Common tools |
|---|---|---|
| MHC binding, presentation & stability | [MHC binding and presentation](predictors/binding.md) | MHCflurry, NetMHCpan, NetMHCIIpan, MixMHCpred, MixMHC2pred, BigMHC, SPEARMINT |
| Cleavage, TAP transport & ERAP1 trimming | [Antigen processing](predictors/processing.md) | Pepsickle, NetChop, NetCleave, DeepTAP, TAP SMM, ERAMER |
| T-cell immunogenicity | [Immunogenicity](predictors/immunogenicity.md) | Calis, PRIME, BigMHC (IM), DeepImmuno, NeoAg GBM, TLimmuno2 |
| TCR specificity | [TCR specificity](predictors/tcr.md) | NetTCR, Tulip, MixTCRpred |
| Descriptive foreignness | [Foreignness](predictors/foreignness.md) | WEIRDO, IEDBForeignness, SelfDissimilarity |
| Peptide half-life & cell penetration | [Peptide half-life](predictors/peptide-pk.md), [Cell penetration](predictors/uptake.md) | Cavaco, PeptiVerse, PlifePred2, PeptiVerse CPP |

Need help picking a model or checking license terms? See
[choosing a predictor](choosing.md) and the
[predictor matrix](predictor-matrix.md).

## Where to go next

- **Getting started**: [Quickstart](getting-started.md),
  [choosing a predictor](choosing.md), [installing models](artifacts.md), and
  [troubleshooting](troubleshooting.md).
- **Guides**: [Predictor guides](predictors/index.md),
  [results and DataFrames](results.md), [recipes](recipes.md),
  [command line](cli.md), and [allele names](alleles.md).
- **Reference**: [API reference](api.md),
  [predictor matrix](predictor-matrix.md), [prediction kinds](kinds.md), and
  [known limits](limitations.md).
- **Advanced**: [Peptidase cleavage API](cleavage/index.md),
  [vaccine modeling](vaccine-reports.md), [benchmarks](benchmarks.md),
  [technical report](technical-report.md), and [research reviews](research/index.md).
