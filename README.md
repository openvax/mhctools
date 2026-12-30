[![Tests](https://github.com/openvax/mhctools/actions/workflows/tests.yml/badge.svg)](https://github.com/openvax/mhctools/actions/workflows/tests.yml)
[![Coverage Status](https://coveralls.io/repos/github/openvax/mhctools/badge.svg?branch=master&service=github)](https://coveralls.io/repos/github/openvax/mhctools?branch=master)
[![PyPI](https://img.shields.io/pypi/v/mhctools.svg?maxAge=1000)](https://pypi.org/project/mhctools/)
[![Python versions](https://img.shields.io/pypi/pyversions/mhctools.svg)](https://pypi.org/project/mhctools/)
[![License](https://img.shields.io/pypi/l/mhctools.svg)](https://github.com/openvax/mhctools/blob/master/LICENSE)
[![Docs](https://img.shields.io/badge/docs-openvax.github.io%2Fmhctools-blue)](https://openvax.github.io/mhctools/)

# mhctools

mhctools is a Python library and CLI for running MHC binding, presentation,
stability, antigen-processing, immunogenicity, and TCR-recognition predictors
through a single interface. Results can be inspected in Python or exported as a
pandas DataFrame.

In the OpenVax stack, mhctools is the predictor layer: it normalizes allele
names with [mhcgnomes](https://github.com/pirl-unc/mhcgnomes), runs
[MHCflurry](https://github.com/openvax/mhcflurry) and external tools such as
NetMHCpan and MixMHCpred, and feeds downstream epitope pipelines like
[topiary](https://github.com/openvax/topiary) and
[vaxrank](https://github.com/openvax/vaxrank).

## Install

Requires Python 3.11+ and pandas 3.x.

```sh
pip install mhctools
mhctools fetch mhcflurry
```

[MHCflurry](https://openvax.github.io/mhctools/predictors/binding/#mhcflurry)
ships with mhctools; `mhctools fetch mhcflurry` downloads its weights. Other
predictors use `mhctools fetch <name>` or a local installation:

- `mhctools ls` shows installed model artifacts.
- `mhctools predictors --list` lists names and aliases offline.
- `mhctools predictors` checks which backends can run.
- `mhctools install netmhcpan /path/to/archive.tar.gz` installs a licensed DTU
  archive you obtained from DTU.

See [installing models](https://openvax.github.io/mhctools/artifacts/) for all
supported downloads and local setups.

## Python quick start

```python
from mhctools import MHCflurry

predictor = MHCflurry(alleles=["HLA-A*02:01", "HLA-B*07:02"])
results = predictor.predict(["SIINFEKL", "GILGFVFTL"])

for result in results:
    if result.affinity is not None:
        print(result.peptide, result.affinity.allele, result.affinity.value)
```

```
SIINFEKL HLA-A*02:01 6249.062082358259
GILGFVFTL HLA-A*02:01 25.84136114436916
```

Each `PeptideResult` corresponds to one input peptide. `result.affinity`
returns the strongest affinity prediction across alleles (IC50 in nM). Use
`predict_dataframe()` for a pandas table, `predict_proteins()` to scan protein
sequences, or `Panel` to combine multiple predictors in one call. See
[results and DataFrames](https://openvax.github.io/mhctools/results/) and
[recipes](https://openvax.github.io/mhctools/recipes/).

## Command line

Score peptides or FASTA files and write tab-separated output to stdout:

```sh
mhctools --sequence SIINFEKL GILGFVFTL --predictor mhcflurry --alleles 'HLA-A*02:01'
```

```
source_sequence_name	offset	peptide	allele	score	affinity	percentile_rank	prediction_method_name	length
	0	SIINFEKL	HLA-A*02:01	0.192203	6249.06	7.96416	mhcflurry	8
	0	GILGFVFTL	HLA-A*02:01	0.699441	25.8414	0.130863	mhcflurry	9
```

Append one or more predictors to an existing CSV:

```sh
mhctools predict-table \
    --input peptides.csv \
    --alleles-column allele \
    --predictor mhcflurry calis \
    --out scored.csv
```

Additional subcommands cover model management (`ls`, `fetch`, `install`,
`uninstall`, `predictors`, `hardware`), TCR scoring (`mixtcrpred`), per-bond
peptidase cleavage (`cleavage`, `cleavenet`), vaccine modeling
(`vaccine-report`, `vaccine-trajectory`, `vaccine-windows`, `vaccine-compare`),
and evaluation (`benchmark`). Run `mhctools --help` or `mhctools <cmd> --help`
for options.

Enable Bash/zsh tab completion in the current shell:

```sh
eval "$(register-python-argcomplete mhctools)"
```

See the [command-line guide](https://openvax.github.io/mhctools/cli/) for all
flags, chunking, and global completion setup.

## Documentation

Full documentation: [openvax.github.io/mhctools](https://openvax.github.io/mhctools/).

- [Quickstart](https://openvax.github.io/mhctools/getting-started/): install and run your first prediction
- [Choosing a predictor](https://openvax.github.io/mhctools/choosing/) and [known limits](https://openvax.github.io/mhctools/limitations/)
- [Predictor guides](https://openvax.github.io/mhctools/predictors/): binding, processing, immunogenicity, TCR, half-life
- [Recipes](https://openvax.github.io/mhctools/recipes/): protein scans, multi-sample runs, panels, table annotation
- [Command line](https://openvax.github.io/mhctools/cli/), [API reference](https://openvax.github.io/mhctools/api/), and [predictor matrix](https://openvax.github.io/mhctools/predictor-matrix/)

## Development

```sh
./develop.sh
./lint.sh
./test.sh
```

See the [testing guide](https://openvax.github.io/mhctools/testing/) and
[release instructions](https://github.com/openvax/mhctools/blob/master/RELEASING.md).

## License

[Apache License 2.0](https://github.com/openvax/mhctools/blob/master/LICENSE).
