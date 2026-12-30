# Immunogenicity predictors

Predictors of whether a peptide elicits a T-cell response. All emit
`Kind.immunogenicity`, read via `result.immunogenicity`.

| Predictor | Class | Input | Setup |
|---|---|---|---|
| [Calis](#calis) | I | peptides only | Built in (baseline) |
| [NeoAg GBM](#neoag-gbm) | I | `(mut, ref)` SNV pairs (8-11mers) | Built in |
| [TESLA](#tesla-rule-based-classifier) | I | peptides + reference + TPM | Built in (rule classifier) |
| [PRIME](#prime) | I | peptides + alleles | Local PRIME + MixMHCpred 3.0+ |
| [DeepImmuno](#deepimmuno) | I | peptides + alleles (9-10mers) | `mhctools fetch deepimmuno` |
| [BigMHC_IM](binding.md#bigmhc) | I | peptides + alleles | `mhctools fetch bigmhc --accept-license` |
| [Repitope](#repitope) | I | peptides only (8-11mers) | Precomputed table, Docker, or R+Java |
| [TLimmuno2](#tlimmuno2) | II | peptides + class II alleles | `mhctools fetch tlimmuno2 --accept-license` |

## Read this before trusting a score

!!! warning "Low generalization on novel tumor neoepitopes"
    Every published CD8 immunogenicity model (including PRIME, BigMHC IM, and
    DeepImmuno) performs much better on viral/benchmark epitopes than on novel
    tumor neoepitopes. Independent benchmarks place the field around **AUROC
    0.50-0.65** on unseen neoepitopes (ITSNdb ~0.52-0.60, ICERFIRE ~0.56,
    IMPROVE ~0.60; IMPROVE also flagged ~70% train/test overlap in PRIME's
    self-reported set). Use these scores as weak prioritization features, not
    ground truth.

In the neutral head-to-head comparison (NeoaPred, *Bioinformatics* 2024),
BigMHC IM edged PRIME on cancer neoepitopes while PRIME tended to perform
better on viral epitopes.

## Calis

The classic IEDB class I sequence-only immunogenicity scale (Calis et al.
2013, CC-BY). Built into mhctools with zero downloads or external
dependencies; masks anchor positions (P1/P2/C-terminus) and scores the
remaining residues (`score > 0` leans immunogenic, `allele` is empty).

```python
from mhctools import Calis

results = Calis().predict(["GILGFVFTL", "NLVPMVATV"])
results[0].immunogenicity.score  # 0.30484 (higher = more immunogenic)
```

## PRIME

PRIME combines MHC-I presentation (via [MixMHCpred](binding.md#mixmhcpred)
3.0+) with TCR-recognition propensity to emit `score` and `percentile_rank`
(academic/non-commercial; requires local PRIME and MixMHCpred 3.0+ installs).

```python
from mhctools import PRIME

predictor = PRIME(
    alleles=["HLA-A*02:01", "HLA-B*07:02"],
    program_name="PRIME",
    mixmhcpred_path="/path/to/MixMHCpred",
    mixmhcpred_python="/path/to/venv/bin/python",  # optional isolated pandas 2 env
    timeout=300,
)
results = predictor.predict(["GILGFVFTL", "NLVPMVATV"])
results[0].immunogenicity.score
```

Set `MIXMHCPRED_PYTHON` to the Python executable in the isolated
[MixMHCpred environment](binding.md#mixmhcpred). In Python, the
`mixmhcpred_python` argument overrides this setting.

## DeepImmuno

DeepImmuno (Li et al. 2021, MIT) is a CNN predicting CD8+ immunogenicity
(`score` in 0-1) for **9- and 10-mers** across ~62 fixed HLA-A/B/C alleles
(other alleles snap to the nearest known allele). mhctools runs the checkpoint
**in-process in pure NumPy** with no TensorFlow required (`deepimmuno_python=`
remains available to cross-check against upstream `deepimmuno-cnn.py`).

```sh
mhctools fetch deepimmuno
```

```python
from mhctools import DeepImmuno

predictor = DeepImmuno(alleles=["HLA-A*02:01"])
results = predictor.predict(["NLVPMVATV", "GILGFVFTL"])
results[0].immunogenicity.score  # 0.9568
```

## TLimmuno2

TLimmuno2 predicts **class II (CD4+)** immunogenicity (`score` in 0-1 and
0-100 `percentile_rank`). Upstream publishes no license file (`--accept-license`
acknowledges your own authorization) and requires an isolated TensorFlow +
`tf-keras` interpreter (`TLIMMUNO2_PYTHON`; see
[isolated backends](../backends.md#tlimmuno2-and-netcleave-isolated-tensorflow)).

```sh
mhctools fetch tlimmuno2 --accept-license
```

```python
from mhctools import TLimmuno2

predictor = TLimmuno2(alleles=["DRB1_0803"])
results = predictor.predict(["FHTMWHVTRGAVLMY"])
results[0].immunogenicity.score  # 0.9874
```

TLimmuno2 computes `%Rank` against ~90,000 background peptides per distinct
allele (~1 minute per allele regardless of peptide count), so batch peptides
by allele.

## NeoAg GBM

Bundled Apache-2.0 implementation of the 7-feature gradient-boosted SNV
neoantigen model from Smith et al. (*Cancer Immunology Research* 2019;
[pirl-unc/neoag](https://github.com/pirl-unc/neoag)). Runs in pure NumPy and
matches R's predictions within `1e-10`.

Allele-independent; accepts 8-11mer `(mut_peptide, ref_peptide)` pairs
differing at exactly one residue:

```python
from mhctools import NeoAgGBM, neoag_gbm_score

results = NeoAgGBM().predict(
    ["MVMAYDHYV", "YEHNNKLVT"],
    reference_peptides=["MVMAYDRYV", "YEHNNELVT"],
)
results[0].immunogenicity.score             # 151.0670
neoag_gbm_score("MVMAYDHYV", "MVMAYDRYV")   # 151.0670
```

## TESLA rule-based classifier

`TESLAClassifier` and pure helpers (`tesla_agretopicity`, `tesla_is_presented`,
`tesla_is_recognized`, `tesla_score`) implement the Wells et al. 2020 (*Cell*)
consortium rules:

- **Presented**: `affinity < 34 nM` AND `stability > 1.4 h` AND `abundance > 33 TPM`
- **Recognized**: `agretopicity (BA_mut / BA_WT) < 0.1` OR `foreignness R(s) > 1e-16`
- **Immunogenic**: `presented AND recognized`

Here `abundance` is mRNA expression in linear TPM (distinct from MS protein
abundance). Score precomputed tables with `tesla_score` /
`TESLAClassifier.score_dataframe()`, or wire `TESLAClassifier` inside a
[`Panel`](index.md#combining-predictors) with binding, stability, and
`IEDBForeignness` predictors:

```python
from mhctools import tesla_score

res = tesla_score(
    affinity=32.4, stability=5.06, abundance=50.38,
    agretopicity=0.586, foreignness=6.15e-13,
)
assert res.presented and res.recognized and res.immunogenic
```

## Repitope

Repitope 3.1.7 (Ogishi & Yotsuyanagi 2019, MIT) scores 8-11mer peptides
against a TCR CDR3β fragment library (allele-independent). Three backends are
supported:

- `backend="table"`: fast offline lookup from a precomputed CSV
  (`score_table_path=` or `REPITOPE_SCORE_TABLE`).
- `backend="docker"`: runs `repitope:latest` (`REPITOPE_DOCKER_IMAGE`) over
  mounted `.fst`/`.rds` files (`REPITOPE_DATA_DIR`).
- `backend="rscript"`: runs local `Rscript` (`REPITOPE_RSCRIPT`) with Repitope
  3.1.7 installed.

Check configured assets offline with
[`mhctools ls repitope`](../artifacts.md#locally-provisioned-models-and-score-tables).

```python
from mhctools import Repitope

predictor = Repitope(score_table_path="/path/to/ScoreDF_MHCI_RepitopeV3.csv")
results = predictor.predict(["GILGFVFTL", "NLVPMVATV", "ELAGIGILTV"])
results[0].immunogenicity.score  # 0.9776
```
