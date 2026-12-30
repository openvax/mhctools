# TCR specificity predictors

Predictors of whether a T-cell receptor (`TCR`) recognizes a peptide-MHC
complex. All emit `Kind.pMHC_TCR_binding`, read with `result.tcr_binding`.

| Predictor | Input | Setup |
|---|---|---|
| [NetTCR](#nettcr) | `(peptide, TCR)` pairs | `mhctools fetch nettcr --accept-license` (pure-NumPy runtime) |
| [Tulip](#tulip) | `(peptide, TCR)` pairs + MHC allele | `mhctools fetch tulip` + isolated Python 3.11 (`TULIP_PYTHON`) |
| [MixTCRpred](#mixtcrpred) | TCRs for one fixed pMHC target | `pip install "mhctools[mixtcrpred]"` + `mhctools fetch mixtcrpred --accept-license` |

Because TCR models take receptor sequences rather than alleles alone, they do
not use `mhctools --predictor`; MixTCRpred provides its own
`mhctools mixtcrpred` subcommand.

## NetTCR

NetTCR 2.2 (academic/non-commercial) scores whether a paired αβ TCR (all six
CDR loops) recognizes a class I peptide. mhctools evaluates the ~8 MB TFLite
pan ensemble **in-process in pure NumPy** on Python 3.11-3.14 with no
TensorFlow or LiteRT dependency.

```sh
mhctools fetch nettcr --accept-license
```

```python
from mhctools import NetTCR, TCR

predictor = NetTCR()  # resolves NETTCR_DIR, ~/NetTCR-2.2, or fetched snapshot
tcr = TCR(
    cdr1a="NSASQS", cdr2a="VYSSG", cdr3a="VVEGDKVI",
    cdr1b="MGHRA", cdr2b="YSYEKL", cdr3b="ASSHSGYEQF",
    name="clone1",
)

# Score explicit (peptide, TCR) pairs...
results = predictor.predict_pairs([("LLWNGPMAV", tcr)])
results[0].tcr_binding.score

# ...or every peptide x TCR combination.
grid = predictor.predict(["LLWNGPMAV", "GILGFVFTL"], [tcr])
```

## Tulip

[TULIP-TCR](https://github.com/barthelemymp/TULIP-TCR) (GPL-3.0) predicts
class I `(peptide, TCR, MHC)` recognition from paired CDR3 loops and an MHC
allele. Because upstream is GPL-3.0 and pins `transformers==4.32.1`, mhctools
vendors none of it and runs upstream `predict.py` out of process in an isolated
Python 3.11 environment (`TULIP_PYTHON` and optional `TULIP_HOME`;
`scripts/setup_tulip_env.sh` creates this venv from a source checkout).

```sh
mhctools fetch tulip
```

```python
from mhctools import TCR, Tulip

tcr = TCR(cdr3a="CAGASGNTGKLIF", cdr3b="CASSIRASYEQYF", name="clone1")
predictor = Tulip()
results = predictor.predict(["GILGFVFTL"], [tcr], mhc="HLA-A*02:01")
results[0].tcr_binding.score
```

## MixTCRpred

MixTCRpred (academic/non-commercial code; CC-BY-4.0 Zenodo checkpoints) scores
paired TCRs (CDR3α/β plus optional V/J genes) against one **fixed** pMHC
target per checkpoint. Its catalog contains 146 models (43 marked
high-confidence) spanning human and mouse class I and II targets.

Only two reference checkpoints ship with the initial fetch; download individual
target checkpoints (~32 MB each) as needed:

```sh
pip install "mhctools[mixtcrpred]"
mhctools fetch mixtcrpred --accept-license
mhctools ls mixtcrpred --models --high-confidence
mhctools fetch mixtcrpred --model A0201_GILGFVFTL

mhctools mixtcrpred --model A0201_GILGFVFTL \
    --input paired-tcrs.csv --out scored-tcrs.csv
```

```python
from mhctools import MixTCRpred, TCR

target = MixTCRpred.resolve_model("GILGFVFTL", "HLA-A*02:01")
predictor = MixTCRpred(target.name)
tcr = TCR(
    cdr3a="CAGASGNTGKLIF", cdr3b="CASSIRASYEQYF",
    trav="TRAV27", traj="TRAJ42", trbv="TRBV19", trbj="TRBJ2-6",
)
prediction = predictor.predict_tcrs([tcr])[0]
prediction.score, prediction.percentile_rank
```

Key notes:

- **Subprocess timeout**: child processes default to a 1-hour timeout
  (`subprocess_timeout=` in Python or `--subprocess-timeout` on the CLI).
- **Table annotation**: `annotate_dataframe()` and `mhctools mixtcrpred` keep
  original columns and append score, percentile rank, fixed target metadata,
  normalized V/J names, V-derived CDR1/2 loops, and QC warnings.
- **Non-specific MHC targets**: four catalog checkpoints target a haplotype or
  serotype rather than a single allele; inspect them via
  `MixTCRpred.non_specific_catalog()` and opt in explicitly with
  `allow_non_specific_target=True` (`--allow-non-specific`).
- **Checkpoint safety**: PyTorch checkpoints can execute serialized code on
  load; only use verified Zenodo downloads or trusted local files.
