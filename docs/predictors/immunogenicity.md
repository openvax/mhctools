# Immunogenicity predictors

Predictors of whether a peptide elicits a T-cell response. They emit
`immunogenicity`, read with `result.immunogenicity`. [Calis](#calis) needs only the
peptide; the others also need an allele.

| Predictor | Class | Needs | Notes |
|---|---|---|---|
| [Calis](#calis) | I | peptides only | Built in; the baseline |
| [NeoAg GBM](#neoag-gbm) | I | (mut, ref) SNV pairs | Built in (Smith et al. 2019); 8–11mers |
| [Repitope](#repitope) | I | peptides only | Optional Docker / R+Java or score table; 8–11mers |
| [PRIME](#prime) | I | peptides + alleles | Calls [MixMHCpred](binding.md#mixmhcpred) |
| [DeepImmuno](#deepimmuno) | I | peptides + alleles | 9- and 10-mers only |
| [TLimmuno2](#tlimmuno2) | II | peptides + class II alleles | Slow percentile rank |
| [BigMHC_IM](binding.md#bigmhc) | I | peptides + alleles | Described under [BigMHC](binding.md#bigmhc) |

## Read this before trusting a score

Every current CD8 immunogenicity predictor, including [PRIME](#prime), [BigMHC](binding.md#bigmhc) IM and
[DeepImmuno](#deepimmuno), does well on well-characterized epitopes and poorly on novel
neoepitopes. Independent benchmarks put the field at AUC 0.5–0.65 on unseen
tumor neoepitopes (ITSNdb ~0.52–0.60, ICERFIRE ~0.56, IMPROVE ~0.60). Use the
scores to prioritize candidates, not as ground truth.

In the one neutral head-to-head that scored both (NeoaPred, *Bioinformatics*
2024), BigMHC IM edged PRIME on cancer neoepitopes, while PRIME tends to do
better on viral epitopes. Its training positives are mostly viral and
cancer-testis antigens, with only ~129 (v1) / ~596 (v2) true immunogenic
neoepitopes, and its higher self-reported numbers are partly explained by
train/test overlap (IMPROVE flagged ~70% overlap with its evaluation set).

## Calis

[Calis](#calis) is the classic sequence-only IEDB class-I immunogenicity model (Calis
et al. 2013): a fixed per-amino-acid log-enrichment scale weighted by
per-position importance, with the anchor positions (P1/P2/C-terminus) masked
out.

It needs no external install and no downloaded weights. Its ~30 published
parameters (from the open-access CC-BY paper) are built in, so it is a fast,
dependency-free, allele-independent baseline. It emits one `immunogenicity`
prediction per peptide (empty `allele`); `score > 0` leans immunogenic.

```python
from mhctools import Calis

predictor = Calis()
results = predictor.predict(["GILGFVFTL", "NLVPMVATV"])
results[0].immunogenicity.score            # 0.30484 (higher = more immunogenic)
```

## PRIME

[PRIME](#prime) predicts CD8+ T-cell immunogenicity of class-I peptides by combining
MHC-I binding (via [MixMHCpred](binding.md#mixmhcpred), which it calls internally) with a
TCR-recognition propensity model. It emits one `immunogenicity` prediction per
(peptide, allele): `score` is the PRIME score (higher = more immunogenic) and
`percentile_rank` is the PRIME %Rank (lower = better).

PRIME is academic / non-commercial licensed, so mhctools shells out to an
install you provide rather than vendoring it.

```python
from mhctools import PRIME

predictor = PRIME(
    alleles=["HLA-A*02:01", "HLA-B*07:02"],
    program_name="PRIME",                    # or an absolute path
    mixmhcpred_path="/path/to/MixMHCpred",   # v3.0+, optional if on PATH
    mixmhcpred_python="/path/to/venv/bin/python",  # optional isolated runtime
    timeout=300)
results = predictor.predict(["GILGFVFTL", "NLVPMVATV"])
results[0].immunogenicity.score
```

mhctools verifies MixMHCpred's reported version before PRIME inference and
rejects versions older than 3.0 or an unparseable version. The timeout covers
the PRIME process tree, including its nested MixMHCpred call.
`mixmhcpred_python` overrides `MIXMHCPRED_PYTHON`; `--mixmhcpred-python`
selects the same interpreter in the CLI. Use the
[isolated MixMHCpred setup](binding.md#mixmhcpred) to keep pandas 3 in the host.
`predictor.runtime_info` reports the nested backend and its dependency
versions. The interpreter selection remains active through PRIME's child
processes and does not change the host PATH or Python packages.

## DeepImmuno

[DeepImmuno](#deepimmuno) predicts class-I CD8+ immunogenicity from the peptide and its
HLA-A/B/C allele with a small CNN (Li et al. 2021). It scores 9- and 10-mers
only, and supports a fixed set of ~62 alleles, snapping anything else to the
nearest it knows. It emits one `immunogenicity` prediction per (peptide,
allele); `score` is in 0–1 (higher = more immunogenic).

DeepImmuno ships its trained CNN weights in-repo and is MIT-licensed. mhctools
reads the upstream checkpoint directly and runs inference **in-process in pure
NumPy** — no TensorFlow or Keras-2 environment is required. Run
`mhctools fetch deepimmuno` (or point at a manual clone with `DEEPIMMUNO_HOME`).
Passing `deepimmuno_python=` explicitly still runs upstream `deepimmuno-cnn.py`
in a TensorFlow / `tf-keras` interpreter for legacy compatibility or
cross-checking.

```python
from mhctools import DeepImmuno

DeepImmuno.fetch()
predictor = DeepImmuno(alleles=["HLA-A*02:01"])   # resolves DEEPIMMUNO_HOME / ~/DeepImmuno
results = predictor.predict(["NLVPMVATV", "GILGFVFTL"])
results[0].immunogenicity.score                   # 0.9568 (higher = more immunogenic)
```

## TLimmuno2

[TLimmuno2](#tlimmuno2) predicts class-II (CD4+) immunogenicity. [Calis](#calis), [PRIME](#prime), [BigMHC](binding.md#bigmhc) IM,
and [DeepImmuno](#deepimmuno) predict class-I immunogenicity.

It scores a peptide against a class-II allele (transfer-learned from class-II
binding) and emits one `immunogenicity` prediction per (peptide, allele):
`score` in 0–1 (higher = more immunogenic) and `percentile_rank` from its %Rank
against a background set, rescaled to 0–100 (lower = more immunogenic).

Native [NetMHCIIpan](binding.md#netmhciipan)-style keys (`DRB1_0803`, `HLA-DPA10103-DPB10101`) pass
through; common DR forms (`HLA-DRB1*08:03`) are converted; anything TLimmuno2
does not know raises. Its upstream license is ambiguous (an Apache-2.0 README
badge, no LICENSE file), which mhctools treats the same way as [NetCleave](processing.md#netcleave): it
can fetch a pinned snapshot, but only when you confirm your own use is
authorized, so the first fetch requires `--accept-license`. `TLIMMUNO2_PYTHON`
names an interpreter that has TensorFlow (Keras 2, or newer TensorFlow plus
`tf-keras`).

```python
from mhctools import TLimmuno2

predictor = TLimmuno2(alleles=["DRB1_0803"])  # TLIMMUNO2_HOME, ~/TLimmuno2, then snapshot
results = predictor.predict(["FHTMWHVTRGAVLMY"])
results[0].immunogenicity.score                    # 0.9874 (higher = more immunogenic)
```

TLimmuno2's %Rank is computed against ~90,000 background peptides for each
distinct allele, so a call costs about a minute per allele no matter how many
peptides you pass. Batch peptides by allele. Class-II immunogenicity is noisier
than class-I, so use the score to prioritize, not as ground truth.

## NeoAg GBM

[NeoAg GBM](#neoag-gbm) implements the 7-feature gradient-boosted tree SNV
neoantigen immunogenicity model from Smith et al. (*Cancer Immunology Research*
2019). The [PIRL-UNC distribution](https://github.com/pirl-unc/neoag/tree/e14ba5803617973e49aa482e3960c8c5a69e6961)
provides the model under Apache 2.0. The package includes its license and
a JSON conversion of the 150 trees in `Final_gbm_model.rds`. Reference tests
compare Python and NumPy scores with R's raw predictions within an absolute
tolerance of `1e-10`.

It is allele-independent and accepts class-I SNV pairs `(mut_peptide, ref_peptide)`
of length 8–11 residues. The sequences must differ at exactly one residue.
If supplied, the 1-based `variant_position` must match that difference. It emits
one `immunogenicity` prediction per pair (empty `allele`; higher = more
immunogenic).

```python
from mhctools import NeoAgGBM, neoag_gbm_score

predictor = NeoAgGBM()
results = predictor.predict(
    ["MVMAYDHYV", "YEHNNKLVT"],
    reference_peptides=["MVMAYDRYV", "YEHNNELVT"],
)
results[0].immunogenicity.score                    # 151.0670
neoag_gbm_score("MVMAYDHYV", "MVMAYDRYV")          # 151.0670
```

## TESLA rule-based classifier

`TESLAClassifier` and the pure feature-level helpers (`tesla_agretopicity`,
`tesla_is_presented`, `tesla_is_recognized`, `tesla_score`) implement the Wells
et al. 2020 (*Cell*) TESLA consortium presentation and recognition rules using
strict inequalities:

- **Presented:** `affinity < 34 nM` AND `stability > 1.4 h` AND `abundance > 33 TPM`
- **Recognized:** `agretopicity (BA_mut / BA_WT) < 0.1` OR `foreignness R(s) > 1e-16`
- **Immunogenic:** `presented AND recognized`

Here `abundance` follows Wells et al. 2020 and denotes **mRNA transcript
expression in linear TPM** (auto-detected from `abundance`, `peptide_tpm`, or
`tpm` in `annotate_table()` / `Panel.annotate()`, and kept strictly distinct
from steady-state MS `protein_abundance` and nascent `protein_synthesis_rate`).

Use `tesla_score` or `TESLAClassifier.score_dataframe` on precomputed feature
tables (e.g. from `topiary`), or wire `mhctools` binding, `NetMHCstabpan`, and
`IEDBForeignness` predictors into `TESLAClassifier.predict(peptides, reference_peptides=..., abundances=...)`
(and `predict_dataframe` / `predict_pairs`), which matches mutant affinity,
wildtype affinity, and mutant stability per allele and emits one
`Kind.immunogenicity` prediction per shared allele.

```python
from mhctools import TESLAClassifier, tesla_score

res = tesla_score(
    affinity=32.4, stability=5.06, abundance=50.38,
    agretopicity=0.586, foreignness=6.15e-13,
)
assert res.presented and res.recognized and res.immunogenic
```

## Repitope

[Repitope](#repitope) wraps the MIT-licensed Repitope 3.1.7 MHC-I Contact
Peptide Profiling (CPP) immunogenicity predictor (Ogishi & Yotsuyanagi,
*Frontiers in Immunology* 2019). It is allele-independent and scores canonical
8–11mer peptides against a public TCR CDR3β fragment library.

Because upstream Repitope runs in R + Java (`extraTrees`, `rJava`, `fst`,
~32 GB heap in full mode), `Repitope` supports three explicit backends:

- `backend="table"`: fast offline lookup against a precomputed CSV such as
  `ScoreDF_MHCI_RepitopeV3.csv` (`score_table_path=...` or
  `REPITOPE_SCORE_TABLE`; supports URLs cached via `datacache`).
- `backend="docker"`: invokes a Repitope 3.1.7 container image (`repitope:latest`)
  over mounted `.fst` / `.rds` artifacts (`repitope_data_dir=...` or
  `REPITOPE_DATA_DIR`).
- `backend="rscript"`: invokes a local `Rscript` with `Repitope` 3.1.7 installed.

In automatic mode a score table takes priority. Otherwise setting
`rscript_executable=` or `REPITOPE_RSCRIPT` selects local R. The default
is Docker, with the image selected by `REPITOPE_DOCKER_IMAGE`.
Use [`mhctools ls repitope`](../artifacts.md#locally-provisioned-models-and-score-tables)
to inspect the default selection without starting R or Docker.

Set `fast_mode=False` with `docker` or `rscript` backends to run in-silico
mutagenesis (`predict_escape_potential`) and neighbor-network clustering
(`predict_cluster_average`).

```python
from mhctools import Repitope

# Fast offline table lookup (e.g. ScoreDF_MHCI_RepitopeV3.csv)
predictor = Repitope(score_table_path="/path/to/ScoreDF_MHCI_RepitopeV3.csv")
results = predictor.predict(["GILGFVFTL", "NLVPMVATV", "ELAGIGILTV"])
results[0].immunogenicity.score  # 0.9776
```
