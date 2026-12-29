# Antigen processing

Antigen processing includes the generation, trimming, destruction, and
transport of peptides before MHC loading. Peptidases are the enzymes that
hydrolyze peptide bonds within these pathways. The relevant compartment depends
on the pathway:

| Location | Role | Models and evidence |
|---|---|---|
| Cytosol | Proteasomal peptide generation and further trimming or degradation | [Pepsickle](#pepsickle), [NetChop](#netchop), [cytosolic peptidases](../cleavage/choosing.md#cytosolic-trimming-and-degradation) |
| ER | N-terminal trimming of class I precursors after TAP transport | [ERAMER](#eramer), [ERAP2 motif evidence](../cleavage/choosing.md#er-trimming) |
| Endosomes and lysosomes | Class II antigen processing and some class I cross-presentation routes | [NetCleave](#netcleave), [IRAP source observations](../cleavage/choosing.md#endosomal-cross-presentation), [coverage limits](../cleavage/validation.md#apc-endolysosomal-enzymes) |
| Cell surface and extracellular fluids | Peptide turnover before or outside cellular uptake | [Extracellular peptidase models](../cleavage/choosing.md#extracellular-peptide-degradation) |

Experimental work establishes roles for
[proteasomes in class I peptide generation](https://pubmed.ncbi.nlm.nih.gov/8087844/),
[ERAP1 in ER trimming](https://pubmed.ncbi.nlm.nih.gov/12436110/), and
[cathepsin S in class II processing](https://pubmed.ncbi.nlm.nih.gov/9616206/).
[IRAP-mediated cross-presentation](https://pubmed.ncbi.nlm.nih.gov/19498108/)
also illustrates why an endosomal location does not imply class II alone.
Extracellular turnover can affect which peptides reach a cell; its prediction
does not establish uptake or presentation.

## Choose the output you need

Use the peptide-level predictors below for a processing score, TAP transport,
or precursor trimming. Use the [peptidase activity API](../cleavage/index.md)
when you need individual bonds, enzyme identity, and experimental or motif
evidence. Both interfaces include [Pepsickle](#pepsickle) and
[ERAMER](#eramer); the distinction is the result format and endpoint.

The [model-selection guide](../cleavage/choosing.md) recommends models for
specific biological questions. For peptide stability and delivery endpoints,
see [peptide half-life](peptide-pk.md) and [uptake and tissue exposure](../exposure-results.md).

## Peptide-level results

The following predictors are allele-independent: `Prediction.allele` is empty.
Each emits one kind, available through a dedicated result accessor:

| Kind | Accessor | Predictors |
|---|---|---|
| `proteasome_cleavage` | `result.cleavage` | [Pepsickle](#pepsickle), [NetChop](#netchop), [NetCleave](#netcleave) (class I) |
| `endolysosomal_cleavage` | `result.endolysosomal_cleavage` | [NetCleave](#netcleave) (class II) |
| `tap_transport` | `result.tap_transport` | [DeepTAP](#deeptap), [TAP SMM](#tap-smm) |
| `erap_trimming` | `result.erap_trimming` | [ERAMER](#eramer) |

The `antigen_processing` kind covers both [MHCflurry](binding.md#mhcflurry)
and [Class1Processing](#class1processingpredictor). When both are present,
`result.processing` and the processing column in `predict-table` select
the composite. Use `result.filter(predictor_name="mhcflurry_processing")`
to inspect the standalone MHCflurry component.

Proteasome predictors summarize cleavage evidence into a peptide-level score.
C-terminal scores depend on the residues after the peptide. Pass `c_flanks=`
and `n_flanks=` where supported, or scan a protein with `predict_proteins()`.

## Pepsickle

As of 4.39.0, `Pepsickle()` uses the human epitope model and
`scoring="nterm_cterm"`. It takes the geometric mean of the scores at the
two peptide boundaries, `sqrt(p_N * p_C)`. Without an N flank it uses
`p_C` alone. [Weeder et al.](https://doi.org/10.1093/bioinformatics/btab628)
trained the epitope model on C termini. The N-boundary term is a heuristic
for ranking peptides. Use `scoring="cterm"` to examine only the C boundary.

For nonhuman or mixed mammalian inputs, select `human_only=False` explicitly.
[Upstream](https://github.com/pdxgx/pepsickle) describes the smaller human
training set as experimental. Both digestion families still default to
all-mammal weights. Only `in-vitro-2` supports human-only digestion weights.
Both PyTorch neural families (`epitope` and `in-vitro-2`) run vectorized
sliding-window batching across all sequences on CUDA, Apple Silicon MPS, or CPU
(`device="auto"`, `batch_size="auto"`, optional `precision=`), while legacy
`in-vitro` gradient boosting remains CPU-only.

### Setup

The base installation omits the upstream Pepsickle package. Use a separate
interpreter so its dependencies stay isolated from the host.

With Docker running, run these commands from the
[MHCTools source checkout](https://github.com/openvax/mhctools/tree/v4.31.0).
The [pinned worker](../backends.md#pepsickle-gradient-boosted-digestion-models)
supports all three families and includes the weights.

```sh
python scripts/setup_test_backends.py pepsickle
source env/test-backends/activate.sh
```

Alternatively set `PEPSICKLE_PYTHON` to a compatible Python or launcher.
`PEPSICKLE_GB_PYTHON` overrides it for the original `in-vitro` family only.
An explicit `python_executable=` takes priority over both. With no applicable
setting, MHCTools uses the current interpreter for existing installations.

Check one family before running it. The check loads the requested model
in a subprocess. Use only trusted workers and weights.

```python
from mhctools import pepsickle_runtime_status

status = pepsickle_runtime_status("epitope")
if not status.available:
    raise RuntimeError(status.detail)
print(status.identity["package_version"], status.identity["weights_sha256"])
```

The other family names are `in-vitro` and `in-vitro-2`. Use the same
`human_only` and interpreter settings for the check and the prediction.
The identity includes the worker's Python executable, model key, package
versions and SHA-256 hashes of its weights, inference and feature code.

### Scoring peptides

```python
from mhctools import Pepsickle

predictor = Pepsickle()
results = predictor.predict(["VAELVHFLL"], n_flanks=["LSRK"], c_flanks=["LKYRAR"])
results[0].cleavage.score
```

* **Peptides or truncated fragments.** Supply at least three C-flank residues.
  With fewer, `predict()` keeps the row. Its `result.preds[0]` has a score
  of `None` and `measurement_context.status == "missing"`. The convenience
  accessor `result.cleavage` returns `None`.
  Tables show a missing value. This cutoff follows the
  [two-cohort analysis](https://github.com/openvax/mhctools/issues/815).
  Supply eight residues on each side when available for the epitope model.
* **Complete proteins.** Pass a mapping of names to full sequences to
  `predict_proteins()`. A peptide that ends at the protein C terminus needs
  no cut, so its C factor is 1. Nearby bonds use the model's terminal padding,
  even when only one or two residues follow. `flank_length` controls the
  recorded flanks only. The raw profile still ends in Pepsickle's zero sentinel.

To use the previous model and formula, pass
`Pepsickle(human_only=False, scoring="cterm_max_internal")`.
The `*_max_internal` modes penalize the strongest predicted internal site.
That can suppress hydrophobic ligands with strong internal anchor motifs.
The `*_mean_internal` modes spread that penalty across sites.
`internal_survival` returns `1 - max(internal)` and needs no C flank.
These are optional heuristics. See the [evidence and limits](../technical-report.md#pepsickle-peptide-scores).

Use `isolate_subprocess=True` to avoid macOS OpenMP clashes. The epitope
models are proteasome-type agnostic. Digestion models require a constitutive
or immunoproteasome choice. All families support the
[per-bond cleavage API](../cleavage/models.md#proteasome-models).

## NetChop

[NetChop](#netchop) 3.1 ships as 32-bit x86 Linux binaries. On macOS and ARM Linux,
NetChop automatically runs a user-supplied licensed installation in a
digest-pinned compatibility container. Set `NETCHOP_HOME` to the directory
containing `bin/netChop` (or set `NETMHC_BUNDLE_HOME` to its parent bundle) and
preload the runtime image once:

```sh
docker pull --platform linux/386 \
  i386/debian@sha256:75efd55b326373cf69989912388c0d50c5390638af7378d2fedc3aeb9d100e46
```

Inference runs with Docker network access disabled and image pulling forbidden.
The licensed NetChop files and input directory are mounted read-only. Use
`NetChop(execution="native")` or
`NetChop(execution="container", netchop_dir="/path/to/netchop-3.1")` to select a
backend explicitly.

```python
from mhctools import NetChop

predictor = NetChop()                       # NETCHOP_HOME / NETMHC_BUNDLE_HOME / PATH
results = predictor.predict(["SIINFEKL"], c_flanks=["GGG"])
results[0].cleavage.score
```

Choose the NetChop model for the endpoint being interpreted:

| Model | Training endpoint | Interpretation |
|---|---|---|
| `NetChop(model_variant=0)` / Cterm 3.0 | MHC-I ligand C-termini | Ligand-boundary processing proxy; not an isolated protease assay |
| `NetChop(model_variant=1)` / 20S 3.0 | In-vitro proteasome degradation | More direct proteasome-digestion model; no individual catalytic-subunit assignment |

[DTU's model documentation](https://services.healthtech.dtu.dk/services/NetChop-3.1/)
reports that Cterm performs best for CTL epitope boundaries. That performance
statement does not establish better prediction of extracellular SLP turnover.
The two scores can disagree because their training endpoints differ. Neither
predicts DPP4 activity: DPP4's [qPISA model](../cleavage/models.md#human-dpp4-qpisa)
assesses the exposed N-terminal dipeptide bond and reports log2 substrate
depletion, rather than a NetChop score. Keep model, native units, bond topology,
and exposure requirements together in site-level reports.

## NetCleave

[NetCleave](#netcleave) works differently from [Pepsickle](#pepsickle) and [NetChop](#netchop): it emits a single
C-terminal cleavage score per peptide, and it covers both the MHC-I
proteasomal (`NetCleave_I` → `proteasome_cleavage`) and MHC-II endolysosomal
(`NetCleave_II` → `endolysosomal_cleavage`) pathways.

It needs the residues downstream of the peptide to build the cleavage site, so
pass `c_flanks` or scan proteins. Its weights ship in the git repo; the R
dependency mentioned in NetCleave's README is only for its training pipeline,
not for prediction.

```python
from mhctools import NetCleave_II

predictor = NetCleave_II()   # NETCLEAVE_DIR, ~/NetCleave, ~/code/NetCleave, then snapshot
# score peptides with their C-terminal flanking residues (>= 3)
results = predictor.predict(["SIINFEKL"], c_flanks=["DGH"])
results[0].endolysosomal_cleavage.score

# or scan a protein so each peptide is scored in real context
by_protein = predictor.predict_proteins({"TP53": "MEEPQ..."}, peptide_lengths=[15])
```

`mhctools fetch netcleave --accept-license` installs a pinned snapshot of about
10 MB: the entry script, `predictor/`, and `data/models/`. It skips the ~118 MB
of IEDB and UniParc databases that only upstream's `--generate`/`--train` paths
use. Upstream publishes no license file, so here the flag acknowledges that you
have confirmed your own use is authorized rather than accepting stated terms;
the recorded manifest says `"license": "none published"`. A checkout you manage
yourself still takes precedence.

[NetCleave](#netcleave)'s own paper reports that class-II C-terminal cleavage is a much weaker
signal than class I (AUC ~0.66 vs ~0.91), so weigh `endolysosomal_cleavage`
scores accordingly.

## DeepTAP

TAP (transporter associated with antigen processing) shuttles cytosolic
peptides into the ER for MHC-I loading. It is a distinct step from proteasomal
cleavage.

[DeepTAP](https://pubmed.ncbi.nlm.nih.gov/37454505/) is a BiGRU that scores each peptide once, independent of allele,
like the cleavage predictors. It emits one `tap_transport` prediction per
peptide with an empty `allele`. `score` is in 0-1 (higher = stronger TAP
binding); in `task_type="reg"` mode the predicted affinity in nM is also
surfaced as `value` (lower = stronger).

DeepTAP ships its 5-fold BiGRU checkpoints in-repo (Apache-2.0). By default,
mhctools loads the checkpoints directly in-process in PyTorch
(`weights_only=True`; no `pytorch-lightning` required) on CUDA, Apple Silicon
MPS, or CPU with vectorized encoding, cached weights, optional mixed precision
(`precision="bf16"` / `"auto"`), and multi-GPU sharding. Run
`mhctools fetch deeptap` (`DEEPTAP_HOME` selects a manual checkout). Setting
`DEEPTAP_PYTHON` (or `backend="subprocess"`) keeps the legacy upstream
`deeptap.py` CLI fallback.

```python
from mhctools import DeepTAP

DeepTAP.fetch()
predictor = DeepTAP(task_type="cla")       # resolves DEEPTAP_HOME / ~/DeepTAP
# Mature epitope scoring (n_flanks omitted)
results = predictor.predict(["SIINFEKL", "AEASAAAAY"])
results[1].tap_transport.score             # 0-1, higher = stronger TAP binding

# Precursor-aware scoring using N-terminal flanks (k = 0..4 aa overhangs, max)
flanked = predictor.predict(
    ["EVLQRGETL"], n_flanks=["KLMNPQR"], c_flanks=["ASDFG"])
flanked[0].tap_transport.score
```

When `n_flanks` are supplied (or via `predict_proteins()`), `DeepTAP` evaluates
N-terminally extended cytosolic precursor substrates `n_flank[-k:] + peptide`
across `precursor_overhangs` (default `(0, 1, 2, 3, 4)`, capped at 17 aa) and
aggregates back onto the trimmed mature epitope (`aggregation="max"` or
`"mean"`). The mature peptide is the candidate for `k=0`. A C-terminal
flank is recorded as metadata and never enters the TAP substrate.
The [presentation model](binding.md#class1presentation) uses the mean
for `k=3,4`. When no configured precursor fits within `max_peptide_length` or
the supplied N-flank, `predict()` keeps the row with `score=None` and
`measurement_context.status == "missing"` (`result.tap_transport` is `None`),
so `predict_dataframe()` preserves 1:1 row alignment. The presentation model
omits the TAP contribution when no extension fits.

## TAP SMM

`TAPSMM` (and its species shortcuts `HumanTAPSMM` and `MouseTAPSMM`) provides
built-in, zero-dependency TAP-binding scoring matrices for human
(`Homo sapiens`, [Peters et al. 2003](https://pubmed.ncbi.nlm.nih.gov/12902473/))
and mouse (`Mus musculus`, [Burgevin et al. 2008](https://doi.org/10.1371/journal.pone.0002402),
Figure 3, CC BY).

Both matrices predict `log10(relative IC50)` relative to the reporter peptide
`R9L` (`RRYNASTEL`). Following IEDB MHC-I Processing and MHCTools conventions,
`score = -log10(relative IC50)` (higher = stronger TAP binding), while `value`
remains `None` because the matrices predict dimensionless relative ratios
rather than absolute nM concentrations.

Murine TAP diverges sharply from human TAP at the C terminus: basic residues
(`K` and `R`) are strongly disfavored by mouse TAP (`+1.0` and `+0.9` in
log10 relative IC50) but tolerated or favored by human TAP (`-0.2` and `-0.6`),
while `M` and `W` are strongly preferred by mouse TAP (`-1.2` and `-1.1`). Use
`MouseTAPSMM()` or `TAPSMM(species="mouse")` for `H-2` mouse experiments where
human `DeepTAP` over-scores basic C-termini.

```python
from mhctools import HumanTAPSMM, MouseTAPSMM, TAPSMM

# Species names and MHC prefixes are normalized with mhcgnomes
mouse_tap = MouseTAPSMM()                 # equivalent to TAPSMM("H-2") / TAPSMM("mouse")
human_tap = HumanTAPSMM()                 # equivalent to TAPSMM("HLA") / TAPSMM("human")

mouse_tap.predict(["AAFEFINSL", "NMEANDPEK"])
# Peters (2003) / IEDB Processing N-terminal precursor down-weighting (alpha=0.2, N_max=1):
iedb_style = HumanTAPSMM(precursor_overhangs=(0, 1), n_term_weight=0.2, aggregation="mean")
iedb_style.predict(["SIINFEKL"], n_flanks=["SGLEQLK"])
```

By default, `HumanTAPSMM` uses `precursor_overhangs=(0, 1)` when `n_flanks` are
supplied (matching Peters 2003 / IEDB `N_max = 1`) and `MouseTAPSMM` uses
`precursor_overhangs=(0,)` (Burgevin 2008 found N-terminal precursor averaging
did not improve murine viral epitope prediction). Both expose
`precursor_sequences()`, `predict_precursors()`, `predict_proteins()`, and emit
`score=None` (`status="missing"`) when no configured precursor fits.

## ERAMER

ERAP1 trims the N-termini of 9–16mer precursor peptides in the ER down to the
8–10mers MHC-I presents, the step between TAP transport and MHC loading.

[ERAMER](https://pubmed.ncbi.nlm.nih.gov/38925438/) scores a precursor by averaging a per-length position-weight-matrix
specificity over each residue trimmed off as it is cut toward a target epitope
length. It is allele-independent, emitting one `erap_trimming` prediction per
peptide, with `score` roughly −1…1 (higher = more likely trimmed).

ERAMER is GPLv3 and its PWM ships in a GPL-licensed `PWM.xlsx`, so mhctools
vendors neither. This is a clean-room Python-3 reimplementation of the
(Python-2.7) tool's trimming-cascade average, parsing `PWM.xlsx` directly via
Python's standard library (`zipfile` + `xml.etree.ElementTree`) and scoring
batches with vectorized `(20, L)` NumPy `float64` matrices that match upstream
bit-for-bit. Run `mhctools fetch eramer`, or point at a manual clone with
`ERAMER_HOME`.

Upstream `PWM.xlsx` derives `pos1`–`pos9` log10 fold-preferences from
Evnouchidou et al. (*PLoS ONE* 2008, PMC2573961) and reuses a single repeated
column across `pos10`–`pos16` on lengths 10–16. `mhctools` preserves the
upstream workbook weights verbatim (including upstream's known `+0.699` sign
quirk for proline at position 9) rather than silently altering published scores.

```python
from mhctools import ERAMER

ERAMER.fetch()
predictor = ERAMER(epitope_length=8)       # resolves ERAMER_HOME / ~/ERAMER
results = predictor.predict(["GGGGGVVVVVVAAAEE"])   # direct 9-16mer precursor
results[0].erap_trimming.score

# Flanked mature epitopes: builds n_flank[-k:] + peptide (default k=3,4)
# and trims toward len(peptide) automatically
flanked = predictor.predict(["SIINFEKL"], n_flanks=["GLEQLK"])
flanked[0].erap_trimming.score
```

Note that raw ERAMER scores carry HLA-allele-specific motif offsets because the
PWM scores internal epitope anchor positions; downstream allele-aware rankers
should normalize ERAMER scores within each HLA allele. When no configured
9–16mer N-extended precursor fits in flanked mode, `predict()` keeps the row
with `score=None` and `measurement_context.status == "missing"`
(`result.erap_trimming` is `None`), preserving 1:1 row alignment in
`predict_dataframe()`.

## MHCflurry Processing

`MHCflurry_Processing` exposes MHCflurry's standalone allele-free class I
antigen-processing neural network (`processing_predictor_with_flanks` /
`processing_predictor_without_flanks`) directly, emitting
`Kind.antigen_processing` without running the allele-specific affinity network.

```python
from mhctools import MHCflurry_Processing

proc = MHCflurry_Processing(use_flanks=True)
results = proc.predict(["SIINFEKL"], n_flanks=["SGLEQLK"], c_flanks=["TEWTSSN"])
results[0].processing.score
```

## Selected protein cleavage windows

For complete proteins, use `Pepsickle.predict_proteins` or request individual
coordinates with `predict_protein_windows`. Each triple gives a source name,
zero-based offset and length. The model scores the original protein once
and preserves request order. A peptide at the protein C terminus requires
no cut. The peptide-only API keeps a missing score for insufficient
downstream context because a fragment alone cannot establish that boundary.

```python
from mhctools import Pepsickle

model = Pepsickle(scoring="cterm")
rows = model.predict_protein_windows({"ova": "SGLEQLKSIINFEKL"}, [("ova", 7, 8)])
assert rows[0].cleavage.score == 1.0
```

## Individual precursors

Both adapters expose `precursor_sequences(peptide, n_flank)` for inspecting
eligible substrates and `predict_precursors(peptides, n_flanks)` for scoring
them. Each output mapping belongs to one input occurrence. Its keys count
the upstream residues added to the mature peptide. The prediction names
the actual substrate.

```python
from mhctools import DeepTAP, ERAMER

peptides = ["SLLQHLIGL", "SLLQHLIGL"]
upstream = ["LQCL", ""]
tap = DeepTAP().predict_precursors(peptides, upstream)
trim = ERAMER().predict_precursors(peptides, upstream)
for k in sorted(tap[0].keys() & trim[0].keys()):
    assert tap[0][k].peptide == trim[0][k].peptide
    print(k, tap[0][k].peptide, tap[0][k].score, trim[0][k].score)
```

At the second occurrence the protein starts with the peptide. Only the
mature substrate (`k=0`) exists for DeepTAP and ERAMER returns an empty
mapping. Omitted upstream context is ambiguous for this operation, so
`predict_precursors` requires explicit N flanks. Use `predict` for each
model's unflanked mode. Matching substrates lets you compare the scores
without interpreting their product as a probability of presentation.

## Class1ProcessingPredictor

For new workflows use `topiary.Class1Processing` from
[Topiary 6.32 or later](https://github.com/openvax/topiary/blob/master/docs/class1.md).
The MHCTools 4.x API below remains available for existing callers.

`Class1Processing` (also exported as `Class1ProcessingPredictor`) combines flank-aware MHC-I processing models into a
calibrated, batch-invariant composite score on trimmed mature epitopes.
Each `PeptideResult` includes all available components.

- `mode="default"` assigns 60% to MHCflurry processing and 40% to DeepTAP.
- `mode="mechanistic"` assigns 50% to Pepsickle human C-terminal cleavage
  and 50% to DeepTAP.

Both modes standardize the component scores against the Ensembl GRCh38
human proteome. The default DeepTAP aggregation takes the maximum over
the mature peptide and available extensions of one to four residues.

```python
from mhctools import Class1Processing

predictor = Class1Processing(mode="mechanistic", include_eramer=True)
results = predictor.predict(
    ["SIINFEKL"], n_flanks=["SGLEQLK"], c_flanks=["TEWTSSN"])
composite = results[0].processing
composite.score, composite.percentile_rank
# Individual component predictions are included on the same PeptideResult:
results[0].tap_transport.score
results[0].cleavage.score
results[0].erap_trimming.score
```

ERAMER adds a separate estimate of trimming toward the requested length
when a valid upstream precursor exists. It does not evaluate whether
trimming stops there.
These models aggregate precursor scores independently. A high score
therefore does not establish that one particular precursor was produced,
transported, trimmed and loaded onto MHC. Neither mode requires an allele,
binding predictor or RNA measurement.

When placed inside a `Panel` after `MHCflurry`, `DeepTAP`, `Pepsickle`, or
`ERAMER`, `Class1ProcessingPredictor` automatically reuses cached upstream
predictions via `CachedPredictor` without running any backend twice.
