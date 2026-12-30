# Antigen processing

Antigen-processing predictors score peptide generation, transport, and trimming
before MHC loading. All peptide-level predictors here are allele-independent
(`Prediction.allele` is empty):

| Step | Kind | Accessor | Predictors |
|---|---|---|---|
| Proteasomal cleavage | `proteasome_cleavage` | `result.cleavage` | [Pepsickle](#pepsickle), [NetChop](#netchop), [NetCleave](#netcleave) (class I) |
| Endolysosomal cleavage | `endolysosomal_cleavage` | `result.endolysosomal_cleavage` | [NetCleave](#netcleave) (class II) |
| TAP transport | `tap_transport` | `result.tap_transport` | [DeepTAP](#deeptap), [TAP SMM](#tap-smm) |
| ERAP1 trimming | `erap_trimming` | `result.erap_trimming` | [ERAMER](#eramer) |
| Combined class I processing | `antigen_processing` | `result.processing` | [MHCflurry Processing](#mhcflurry-processing), [Class1Processing](#class1processingpredictor) |

For bond-level enzyme evidence (DPP4, FAP, cathepsins B/S/H/L, legumain,
coagulation/serum proteases, and custom motif rules), see the
[peptidase cleavage API](../cleavage/index.md) and
[choosing cleavage models](../cleavage/choosing.md) under Advanced.

## Pepsickle

Pepsickle ([Weeder et al. 2021](https://doi.org/10.1093/bioinformatics/btab628))
predicts proteasomal cleavage (`proteasome_cleavage`). By default, `Pepsickle()`
uses the human epitope neural model and combines N- and C-terminal boundaries
as `sqrt(p_N * p_C)` (`scoring="nterm_cterm"`; pass `scoring="cterm"` for the
C-terminal boundary alone, or `human_only=False` for non-human inputs).

PyTorch neural models (`epitope`, `in-vitro-2`) run batched on CUDA, MPS, or
CPU; the legacy `in-vitro` gradient-boosted model is CPU-only.

### Setup

Pepsickle runs in an isolated Python interpreter or Docker worker so its
dependencies stay out of the host environment. Set `PEPSICKLE_PYTHON` (or pass
`python_executable=`), or build the pinned worker from a source checkout:

```sh
python scripts/setup_test_backends.py pepsickle
source env/test-backends/activate.sh
```

Verify a model family (`"epitope"`, `"in-vitro"`, or `"in-vitro-2"`) before a
long run:

```python
from mhctools import pepsickle_runtime_status

status = pepsickle_runtime_status("epitope")
if not status.available:
    raise RuntimeError(status.detail)
print(status.identity["package_version"], status.identity["weights_sha256"])
```

### Scoring peptides

```python
from mhctools import Pepsickle

predictor = Pepsickle()
results = predictor.predict(["VAELVHFLL"], n_flanks=["LSRK"], c_flanks=["LKYRAR"])
results[0].cleavage.score
```

- **Fragments need downstream context**: supply at least 3 residues in
  `c_flanks` (8 per side when available for the epitope model). With fewer
  than 3 C-flank residues, `predict()` keeps row alignment with `score=None`
  (`status="missing"` and `result.cleavage is None`).
- **Complete proteins**: use `predict_proteins()` or
  `predict_protein_windows(proteins, [(name, offset, length), ...])`. A
  peptide ending at the protein C terminus requires no cut (`C = 1.0`).
- **Scoring variants**: `scoring="cterm_max_internal"` penalizes internal cuts
  (the pre-4.39 formula); `internal_survival` returns `1 - max(internal)` and
  requires no C-flank. Pass `isolate_subprocess=True` on macOS if you hit
  OpenMP conflicts.

## NetChop

NetChop 3.1 (DTU academic license) predicts proteasomal cleavage
(`proteasome_cleavage`). Set `NETCHOP_HOME` to your licensed install (or
`NETMHC_BUNDLE_HOME` for a shared bundle).

On macOS and ARM Linux, NetChop runs automatically inside a network-disabled
32-bit compatibility container. Preload the pinned image once:

```sh
docker pull --platform linux/386 \
    i386/debian@sha256:75efd55b326373cf69989912388c0d50c5390638af7378d2fedc3aeb9d100e46
```

```python
from mhctools import NetChop

predictor = NetChop()  # model_variant=0 (Cterm 3.0, default) or 1 (20S 3.0)
results = predictor.predict(["SIINFEKL"], c_flanks=["GGG"])
results[0].cleavage.score
```

Choose `model_variant=0` (Cterm 3.0, trained on MHC-I ligand C-termini) for
epitope boundaries or `model_variant=1` (20S 3.0, in-vitro proteasome
digestion) for direct digestion modeling. Pass `execution="native"` on x86
Linux.

## NetCleave

NetCleave emits a single C-terminal cleavage score for either class I
proteasomal (`NetCleave_I` -> `proteasome_cleavage`) or class II endolysosomal
(`NetCleave_II` -> `endolysosomal_cleavage`) processing. Downstream context
(`c_flanks` with >= 3 residues, or `predict_proteins()`) is required.

```sh
mhctools fetch netcleave --accept-license
```

Upstream publishes no license file; `--accept-license` records that you
confirmed your own authorization. Requires a TensorFlow/Keras sidecar
(`NETCLEAVE_PYTHON`; see [isolated backends](../backends.md#tlimmuno2-and-netcleave-isolated-tensorflow)).

```python
from mhctools import NetCleave_II

predictor = NetCleave_II()
results = predictor.predict(["SIINFEKL"], c_flanks=["DGH"])
results[0].endolysosomal_cleavage.score

by_protein = predictor.predict_proteins({"TP53": "MEEPQ..."}, peptide_lengths=[15])
```

NetCleave's authors report much weaker performance for class II than class I
(AUC ~0.66 vs ~0.91); weight `endolysosomal_cleavage` scores accordingly.

## DeepTAP

DeepTAP ([paper](https://pubmed.ncbi.nlm.nih.gov/37454505/), Apache-2.0) is a
5-fold BiGRU ensemble predicting human TAP transport (`tap_transport`, score
in 0-1; `task_type="reg"` also sets `value` in nM). mhctools runs inference
in-process in PyTorch on CUDA, MPS, or CPU with no `pytorch-lightning`
dependency.

```sh
mhctools fetch deeptap
```

```python
from mhctools import DeepTAP

predictor = DeepTAP(task_type="cla")
results = predictor.predict(["SIINFEKL", "AEASAAAAY"])
results[1].tap_transport.score

# Precursor-aware scoring with N-terminal flanks (evaluates k=0..4 overhangs up to 17 aa)
flanked = predictor.predict(["EVLQRGETL"], n_flanks=["KLMNPQR"], c_flanks=["ASDFG"])
flanked[0].tap_transport.score
```

When `n_flanks` are provided (or via `predict_proteins()`), DeepTAP evaluates
N-extended cytosolic precursors `n_flank[-k:] + peptide` over
`precursor_overhangs` (default `(0, 1, 2, 3, 4)`, max 17 aa) and aggregates
with `aggregation="max"` or `"mean"`. Rows where no configured precursor fits
retain `score=None` (`status="missing"`).

## TAP SMM

`TAPSMM`, `HumanTAPSMM`, and `MouseTAPSMM` provide built-in, zero-dependency
TAP-binding matrices for human ([Peters et al. 2003](https://pubmed.ncbi.nlm.nih.gov/12902473/))
and mouse ([Burgevin et al. 2008](https://doi.org/10.1371/journal.pone.0002402),
CC BY). Output is `score = -log10(relative IC50)` (higher is tighter binding;
`value` is `None` because scores are relative ratios against reporter `R9L`).

Murine TAP strongly disfavors basic C-termini (`K`, `R`) that human TAP
tolerates; use `MouseTAPSMM()` for mouse `H-2` experiments instead of human
`DeepTAP`.

```python
from mhctools import HumanTAPSMM, MouseTAPSMM

mouse_tap = MouseTAPSMM()
mouse_tap.predict(["AAFEFINSL", "NMEANDPEK"])

# IEDB-style N-terminal precursor weighting (alpha=0.2, N_max=1)
human_tap = HumanTAPSMM(precursor_overhangs=(0, 1), n_term_weight=0.2, aggregation="mean")
human_tap.predict(["SIINFEKL"], n_flanks=["SGLEQLK"])
```

## ERAMER

ERAMER ([paper](https://pubmed.ncbi.nlm.nih.gov/38925438/), GPL-3.0 workbook
read at runtime without vendoring) predicts ERAP1 N-terminal trimming
(`erap_trimming`, score roughly -1 to 1, higher = more likely trimmed) for
9-16mer precursors using vectorized NumPy scoring over the upstream `PWM.xlsx`.

```sh
mhctools fetch eramer
```

```python
from mhctools import ERAMER

predictor = ERAMER(epitope_length=8)
results = predictor.predict(["GGGGGVVVVVVAAAEE"])   # direct 9-16mer precursor
results[0].erap_trimming.score

# Flanked mature epitopes: builds n_flank[-k:] + peptide (default k=3, 4)
flanked = predictor.predict(["SIINFEKL"], n_flanks=["GLEQLK"])
flanked[0].erap_trimming.score
```

Raw ERAMER scores carry HLA-allele motif offsets because the PWM scores
internal anchor positions; normalize within allele when ranking across HLAs.

## Individual precursors

`DeepTAP`, `TAPSMM`, and `ERAMER` expose `precursor_sequences(peptide, n_flank)`
and `predict_precursors(peptides, n_flanks)` to inspect individual N-extended
substrates (`{overhang_k: Prediction}`) before aggregation:

```python
from mhctools import DeepTAP, ERAMER

tap = DeepTAP().predict_precursors(["SLLQHLIGL"], ["LQCL"])
trim = ERAMER().predict_precursors(["SLLQHLIGL"], ["LQCL"])
for k in sorted(tap[0].keys() & trim[0].keys()):
    print(k, tap[0][k].peptide, tap[0][k].score, trim[0][k].score)
```

## MHCflurry Processing

`MHCflurry_Processing` runs MHCflurry's standalone allele-independent class I
processing network (`antigen_processing`) without running MHC affinity:

```python
from mhctools import MHCflurry_Processing

proc = MHCflurry_Processing(use_flanks=True)
results = proc.predict(["SIINFEKL"], n_flanks=["SGLEQLK"], c_flanks=["TEWTSSN"])
results[0].processing.score
```

## Class1ProcessingPredictor

!!! note "Moved to Topiary"
    For new workflows, use `topiary.Class1Processing` from
    [Topiary 6.32+](https://github.com/openvax/topiary/blob/master/docs/class1.md).
    `Class1Processing` (alias `Class1ProcessingPredictor`) remains in mhctools
    4.x for compatibility.

Combines standardized processing components into one `antigen_processing`
score (`mode="default"`: 60% MHCflurry processing + 40% DeepTAP;
`mode="mechanistic"`: 50% Pepsickle human C-term + 50% DeepTAP) while keeping
each component prediction on the same `PeptideResult`:

```python
from mhctools import Class1Processing

predictor = Class1Processing(mode="mechanistic", include_eramer=True)
results = predictor.predict(["SIINFEKL"], n_flanks=["SGLEQLK"], c_flanks=["TEWTSSN"])
results[0].processing.score, results[0].processing.percentile_rank
```
