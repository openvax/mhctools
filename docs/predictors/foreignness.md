# Foreignness

`WEIRDO` exposes an allele-independent **category score**, using the verified model
bundled with WEIRDO 2.2.0. Install it explicitly:

```bash
pip install mhctools
mhctools predict-table --input peptides.csv --out scored.csv \
  --predictor weirdo:weirdo_foreignness:foreignness
```

`peptides.csv` must have a `peptide` column. The table command preserves input
rows and adds the requested score column; use the Python prediction frame below
when retaining full model provenance for serialization or cache replay.

```python
from mhctools import WEIRDO

predictor = WEIRDO()
predictions = predictor.predict(["ACDEFGHI", "MTMDKSELV", "ACDEFGHI"])
frame = predictor.predict_dataframe(["ACDEFGHI"])
print(predictor.predictor_version)
```

The released `human-self-complement-v1` policy returns one minus the model's
human-category output. Higher scores mean lower predicted human-category membership
under the training distribution. This is distinct from MHC presentation and immune
recognition. No independent immune-response ranking benefit has been established;
use in ranking is explicitly experimental. See [WEIRDO's model and evaluation
contract](https://github.com/pirl-unc/weirdo/blob/main/docs/category-predictor.md).

The model accepts canonical ASCII 8–11-mers, normalizes lowercase, rejects whitespace
and ambiguous residues, preserves duplicate order and returns an empty result for an
empty batch. Longer supported peptides average the category outputs of their 8-mer
windows. Other lengths and reference hosts are unsupported. In particular, the model's
rodent category is not a mouse-specific self reference.

Every result has `kind="foreignness"`, an empty allele, policy semantics in its
measurement context, and a `predictor_version` containing the adapter/package versions,
immutable artifact, score policy and reference host. Keep the entire version in caches.

Prediction never downloads weights. `artifact_status("weirdo")` reports locally
available files; `integration_status("weirdo", check="reproduced")` verifies the actual
artifact and reference output. `models_path` accepts an identical explicit local copy.

## IEDBForeignness

`IEDBForeignness` implements Łuksza et al. 2017 (*Nature*) pathogen-homology
TCR recognition potential `R(s)` via exact BLOSUM62 Smith-Waterman local
alignment against a reference corpus of positive IEDB epitopes (no `blastp`
binary required):

$$R(s) = \frac{\sum_{e \in \text{IEDB}_+} \exp\bigl(-k (a - |s, e|)\bigr)}{1 + \sum_{e \in \text{IEDB}_+} \exp\bigl(-k (a - |s, e|)\bigr)}$$

with defaults `k = 4.86936` and `a = 26.0`. Unlike `WEIRDO` (which scores
human-self k-mer category membership), `IEDBForeignness` measures sequence
homology to known immunogenic pathogen epitopes and emits `Kind.foreignness`
with `score_semantics="iedb-pathogen-homology-R"` and the reference corpus
SHA256 embedded in `predictor_version`.

Run `mhctools fetch iedb-foreignness` once to use the
[January 2022 reference subset](../artifacts.md#references-and-checkpoints)
with `IEDBForeignness()`. To select your own corpus, supply `reference_peptides` (in-memory sequences), `reference_fasta` (local
FASTA or HTTP(S) URL cached via `datacache`), or `MHCTOOLS_IEDB_EPITOPES_FASTA`.
Pair `R(s)` with mutant/wildtype MHC binding affinities via `luksza_amplitude`,
`neoantigen_fitness`, or `NeoantigenFitness` to compute `A * R` and clone
fitness `F = -(A * R)`.

```python
from mhctools import IEDBForeignness, neoantigen_fitness

foreignness = IEDBForeignness(reference_fasta="/path/to/iedb_positives.fasta")
r_val = foreignness.score_peptide("IVLQLSFCK")
fit = neoantigen_fitness(wt_affinity=500.0, mut_affinity=25.0, foreignness=r_val)
print(fit.amplitude, fit.recognition_potential, fit.fitness)
```

## SelfDissimilarity

`SelfDissimilarity` implements Richman et al. 2019 (*Cell Systems*,
Antigen.Garnish) self-proteome alignment dissimilarity `1 - R_self(s)` against a
non-mutated reference self proteome (`k = 4.86936`, `a = 32.0`,
`gap_convention="biostrings"`). It uses exact vectorized Smith-Waterman for
small reference sets and a BLOSUM62 3-mer neighborhood seed index with exact
Smith-Waterman refinement for full proteomes, preserving float64 precision in
log-space even for small dissimilarity values.

Run `mhctools fetch self-dissimilarity` once to use the
[Ensembl 115 human proteome](../artifacts.md#references-and-checkpoints)
with `SelfDissimilarity()`. For another host or release, supply `reference_proteome`, `reference_fasta` (plain or `.gz`, or URL cached
via `datacache`), or `MHCTOOLS_SELF_PROTEOME_FASTA`. Use
`differential_agretopicity_index(wt_affinity, mut_affinity)` and
`antigen_garnish_classify(affinity, dai, dissimilarity, foreignness)` for
composite Antigen.Garnish filtering.

```python
from mhctools import SelfDissimilarity, antigen_garnish_classify, differential_agretopicity_index

diss = SelfDissimilarity(reference_fasta="/path/to/human_proteome.fasta.gz")
score = diss.score_peptide("ALNDSIISV")
dai = differential_agretopicity_index(wt_affinity=1115.0, mut_affinity=6.87)
passed = antigen_garnish_classify(affinity=6.87, dai=dai, dissimilarity=score, foreignness=1e-4)
```
