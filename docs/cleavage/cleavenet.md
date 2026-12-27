# CleaveNet MMP substrate scores

Use `CleaveNet` to score short peptide substrates against 18 matrix
metalloproteinases (MMPs). It returns whole-substrate evidence in dedicated
`CleaveNetResult` records. It does not return bond tracks.

## Install and run

Fetch the pinned prediction assets, then install their requirements into an
isolated Python 3.11 or 3.12 environment. TensorFlow stays outside the mhctools
interpreter. CPU inference is exercised on Linux and macOS arm64.

```bash
mhctools fetch cleavenet
python scripts/setup_test_backends.py cleavenet --python python3.11
source env/test-backends/activate.sh
```

The provisioning script is in the source checkout. For a package-only install,
run `mhctools fetch cleavenet --json`, create a separate virtual environment,
install `-r <returned-path>/requirements.txt`, and set `CLEAVENET_PYTHON` to its
`bin/python`. Set `CLEAVENET_HOME` to that returned path if you use a custom
artifact directory. No GPU is required. TensorFlow is pinned to 2.18.0.

```python
from mhctools import CleaveNet, PeptideInput

model = CleaveNet()
results = model.predict([
    "PRVFQLRVFL",
    PeptideInput("LRVFL", source_sequence_name="candidate", source_start=12),
])
for score in results[0].scores:
    print(score.enzyme, score.z_score, score.ensemble_sd)

record = results[1].to_dict()  # exact input, padding, assay and asset inventory
frame = model.predict_dataframe(["PRVFQLRVFL", "LRVFL"])
```

Inputs must be canonical uppercase sequences of 1–10 residues. Modified
termini, attachments, ambiguous residues and longer substrates raise before
inference. Short sequences receive centered padding to ten positions;
`LRVFL` becomes `--LRVFL---` and `AHA` becomes `---AHA----`. The extra gap goes
on the right. This follows the [upstream README](https://github.com/microsoft/cleavenet/tree/4dac67defc99ca35d967ddc76eca0fe8b74afdad#cleavenet-predictor),
rather than its CLI's batch-dependent right padding. Short inputs carry an
explicit limited-validation annotation.

For longer sequences, score overlapping ten-residue windows:

```python
windows = model.predict_windows(PeptideInput(
    "ACDEFGHIKLMNPQRSTVWY", source_sequence_name="candidate", source_start=20))
assert windows[1].peptide_input.source_start == 21
```

Coordinates are zero-based, and DataFrame `source_end` is exclusive. A window
score does not assert that the window is released from the parent or identify
a central bond. Duplicate inputs remain separate occurrences.

## Command line

The dedicated subcommand writes the native result records as JSON, or runs the
bundled leakage-audited validation cohorts with `--validate`:

```bash
mhctools cleavenet --peptides PRVFQLRVFL LRVFL > mmp-scores.json
mhctools cleavenet --peptides ACDEFGHIKLMNPQRSTVWY --windows > mmp-windows.json
mhctools cleavenet --validate --out cleavenet-validation.json
mhctools cleavenet --validate --cohort bhatia_fret_zscore --exclude-overlapping
```

`--windows` retains source intervals for each ten-residue window. Use
`--source-name` and `--source-start` to identify its parent occurrence. The
`--mhc-predictor` registry is reserved for its standard prediction table; this
subcommand serves the richer substrate endpoint.

## Canonical batch integration

Scenarios in [`predict_cleavage_batch()`](batch.md) can include
`"substrate_models": ["cleavenet"]` (requiring an `"extracellular"`
compartment) alongside or instead of per-bond `"models"`. Batch manifests
emit schema version 5 with a dedicated `substrate_assessments` track and
`substrate_models` catalog strictly separate from per-bond `assessments`:

```python
from mhctools import predict_cleavage_batch, write_cleavage_batch

report = predict_cleavage_batch(
    inputs=[{
        "id": "vaccine-construct",
        "scope": "construct",
        "sequence": "PRVFQLRVFLGGG",
        "n_term": "free",
        "c_term": "free",
        "epitopes": [{"id": "core", "start": 2, "end": 11}],
    }],
    scenarios=[{
        "id": "tme-extracellular",
        "context": "extracellular",
        "compartments": ["extracellular"],
        "models": ["cpn-basic"],
        "substrate_models": ["cleavenet"],
    }],
)
write_cleavage_batch(report, "cleavage.json", html_path="cleavage.html")
```

Sequences of 1–10 canonical free-terminal residues are scored as whole
substrates with centered padding; longer free-terminal constructs are scanned
into overlapping 10-mer windows with exact zero-based coordinates. Native
windows (`n_term="unknown"`) and chemically modified constructs abstain
explicitly unless a conditional free-terminal fragment is declared.
[`substrate_cleavage_overlays()`](../api.md#peptidase-activity) maps overlapping windows
onto each epitope and reports per-enzyme peak windows while preserving exact
ties, without inventing a central scissile bond or combined survival
probability.

## Read the evidence

The native regression target is a dimensionless cleavage Z-score from the
Kukreja mRNA-display dataset. Five transformer models supply the mean and
population standard deviation. Higher scores indicate stronger relative
substrate cleavage in that assay; the standard deviation describes ensemble
spread. Neither quantity is a cleavage probability or a calibrated confidence
interval. The [primary publication](https://doi.org/10.1038/s41467-025-67226-1)
describes the training endpoint and its dependence on assay/library context.

The output includes all 18 native heads in upstream order, including MMP24,
which the pinned README's enzyme enumeration omits. No cross-enzyme survival
score is calculated. The model has no enzyme concentration, incubation time,
pH or experimental-matrix inputs. Its display-assay target does not establish
cleavage of free peptides in serum, cathepsin/AEP activity, APC uptake,
antigen presentation or peptide half-life.

Each result preserves the exact `PeptideInput`, padded model input, assay
endpoint, source reference, runtime versions, and SHA-256 inventory of code,
weights and vocabulary resources. Files must match the reviewed revision
`4dac67defc99ca35d967ddc76eca0fe8b74afdad`. Prediction runs offline and never
trains or generates sequences.

The real-model regression reproduces the official source on a ten-mer and a
padded five-mer. In addition, `mhctools` bundles the CDLA-Permissive-2.0
experimental datasets from the pinned `microsoft/cleavenet` revision in
`mhctools/data/cleavenet_validation_reference.json` with
[`evaluate_cleavenet_validation()`](../api.md#whole-substrate-mmp-evidence) and
[`audit_cleavenet_overlap()`](../api.md#whole-substrate-mmp-evidence):

- **Training split audit (`src/train_predictor.py`).** The five shipped
  `transformer_0..4/model.h5` checkpoints were trained on 80/20 splits of
  `splits/kukreja/X_train.csv` (14,866 10-mers), selecting checkpoints by
  Kukreja validation loss only (`best-bhatia-model.h5` is never loaded).
- **Bhatia FRET cleavage Z-scores (`bhatia_fret_zscore`, 71 substrates × 7 MMPs).**
  70 substrates have zero exact or substring overlap with Kukreja `X_train` or
  `X_test`; 1 substrate (`bhatia_23`, `GGLVPRGSG`) is a 9-mer substring of
  Kukreja training sequence `GGLVPRGSGG` and is segregated into its own
  overlap stratum. Across the 70 zero-overlap substrates on the real
  TensorFlow 2.18.0 checkpoints, per-MMP Spearman correlation ranges from
  **0.425** (`MMP1`) to **0.768** (`MMP13`; mean **0.596** across 7 MMPs, RMSE
  **0.80–0.98** in native Z-score units).
- **CleaveNet in vitro FRET fold changes (`cleavenet_in_vitro_fret_fold_change`, 95 10-mers × 12 MMPs in duplicate).**
  All 95 substrates carry fluorogenic FRET handles (`5FAM-G` N-terminal and
  `G-K(CPQ2)-PEG2-G-NH2` C-terminal) and are reported in fluorescence fold
  change units (evaluated by Spearman rank correlation and log2-FC Pearson
  correlation rather than Z-score RMSE). Audit reveals 11 exact `X_train`
  overlaps (`DL58`, `DL60`–`DL65`, `DL91`, `DL93`–`DL95`), 4 exact `X_test`
  overlaps (`DL57`, `DL59`, `DL90`, `DL92`), 64 zero-overlap model-selected
  prospective substrates (mean Spearman **0.743** across 12 MMPs), and 16
  zero-overlap baseline substrates selected without CleaveNet predictor
  filtering (mean Spearman **0.468** across 12 MMPs, where replicate noise
  also limits low-signal MMPs).
- **Explicit missing domains.** Validation reports retain three
  zero-measurement gaps: unmodified linear free-terminal peptides (without
  5-FAM/CPQ2 handles), physiological fluids with endogenous pro-MMP zymogen
  activation and TIMP inhibition, and long (20–35 aa) vaccine constructs.

## Licenses

The fetch retains the [MIT code license](https://github.com/microsoft/cleavenet/blob/4dac67defc99ca35d967ddc76eca0fe8b74afdad/LICENSE)
and the separate [CDLA-Permissive-2.0 data agreement](https://github.com/microsoft/cleavenet/blob/4dac67defc99ca35d967ddc76eca0fe8b74afdad/data/LICENSE).
The curated experimental validation tables in
`mhctools/data/cleavenet_validation_reference.json` ship with the verbatim
CDLA-Permissive-2.0 agreement in `mhctools/data/CLEAVENET_DATA_LICENSE.txt`.
mhctools vendors no upstream code, weights, or Kukreja training splits.
