# Foreignness

Sequence-level foreignness and self-dissimilarity predictors. All emit
`Kind.foreignness`, read with `result.foreignness`.

| Predictor | What it measures | Setup |
|---|---|---|
| **WEIRDO** | Human-self k-mer category complement (8-11mers) | Installed with mhctools |
| **[IEDBForeignness](#iedbforeignness)** | Łuksza et al. 2017 pathogen-epitope homology `R(s)` | `mhctools fetch iedb-foreignness` or custom FASTA |
| **[SelfDissimilarity](#selfdissimilarity)** | Richman et al. 2019 self-proteome dissimilarity `1 - R_self(s)` | `mhctools fetch self-dissimilarity` or custom FASTA |

## WEIRDO

`WEIRDO` computes an allele-independent sequence category score using the model
bundled with [WEIRDO](https://github.com/pirl-unc/weirdo) 2.2.0 (`1 - P(human)`
under the `human-self-complement-v1` policy; higher means lower predicted
human-proteome similarity).

```python
from mhctools import WEIRDO

predictor = WEIRDO()
results = predictor.predict(["ACDEFGHI", "MTMDKSELV"])
df = predictor.predict_dataframe(["ACDEFGHI"])
```

```sh
mhctools predict-table --input peptides.csv --out scored.csv \
    --predictor weirdo:weirdo_foreignness:foreignness
```

Accepts canonical 8-11mers (longer sequences average their 8-mer windows). This
is a descriptive sequence-category score, not a validated immune-recognition
predictor; see [WEIRDO's model contract](https://github.com/pirl-unc/weirdo/blob/main/docs/category-predictor.md).

## IEDBForeignness

`IEDBForeignness` implements Łuksza et al. 2017 (*Nature*) pathogen-homology
TCR recognition potential via exact BLOSUM62 Smith-Waterman alignment against a
positive IEDB epitope corpus (no `blastp` binary required):

```
R(s) = Z / (1 + Z),   where Z = sum_{e in IEDB+} exp(-k * (a - |s, e|))
```

Defaults are `k = 4.86936` and `a = 26.0`. Fetch the pinned
[January 2022 reference subset](../artifacts.md#references-and-checkpoints)
once (`mhctools fetch iedb-foreignness`), or pass `reference_peptides=`,
`reference_fasta=`, or `MHCTOOLS_IEDB_EPITOPES_FASTA`.

Pair `R(s)` with mutant/wildtype affinities via `luksza_amplitude`,
`neoantigen_fitness`, or `NeoantigenFitness` (inside a `Panel`) to compute
amplitude `A`, `A * R`, and clone fitness `F = -(A * R)`:

```python
from mhctools import IEDBForeignness, neoantigen_fitness

foreignness = IEDBForeignness()  # after `mhctools fetch iedb-foreignness`
r_val = foreignness.score_peptide("IVLQLSFCK")
fit = neoantigen_fitness(wt_affinity=500.0, mut_affinity=25.0, foreignness=r_val)
print(fit.amplitude, fit.recognition_potential, fit.fitness)
```

## SelfDissimilarity

`SelfDissimilarity` implements Richman et al. 2019 (*Cell Systems*,
Antigen.Garnish) self-proteome dissimilarity `1 - R_self(s)` (`k = 4.86936`,
`a = 32.0`, `gap_convention="biostrings"`), using a BLOSUM62 3-mer seed index
with exact Smith-Waterman refinement for full proteomes.

Fetch the [Ensembl 115 human proteome](../artifacts.md#references-and-checkpoints)
once (`mhctools fetch self-dissimilarity`), or supply `reference_proteome=`,
`reference_fasta=` (plain, `.gz`, or URL), or `MHCTOOLS_SELF_PROTEOME_FASTA`.

```python
from mhctools import (
    SelfDissimilarity,
    antigen_garnish_classify,
    differential_agretopicity_index,
)

diss = SelfDissimilarity()  # after `mhctools fetch self-dissimilarity`
score = diss.score_peptide("ALNDSIISV")
dai = differential_agretopicity_index(wt_affinity=1115.0, mut_affinity=6.87)
passed = antigen_garnish_classify(
    affinity=6.87, dai=dai, dissimilarity=score, foreignness=1e-4
)
```
