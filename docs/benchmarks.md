# Assay-aware benchmarks

See the [technical report](technical-report.md) for the training and validation
splits and test-set overlap of MHCPrime, HLAIIPred and PREpiBind.

## Checkpoint comparisons

Get the [versioned data](https://github.com/openvax/mhctools/releases/tag/checkpoint-benchmarks-v2)
with `mhctools benchmark --fetch-checkpoints`. This verifies each file's
size and SHA-256. The data bundle is under 0.5 MiB. Only the optional
rebuild needs the full upstream split files (about 804 MiB).

```sh
mhctools benchmark --audit-checkpoints --out audit.json
DATACACHE_OFFLINE=1 mhctools benchmark --audit-checkpoints --out offline-audit.json
```

For scoring, install the [checkpoint runtimes](artifacts.md) and fetch the
benchmark data first. For example, to compare the two class II presentation
models on the same 396 rows, run

```sh
python -m pip install 'mhctools[hlaiipred,prepibind]'
mhctools fetch hlaiipred --runtime
mhctools fetch prepibind --runtime
mhctools benchmark --fetch-checkpoints
mhctools benchmark --checkpoint-cohort human-ii-ms --out class-ii.json
```

For PREpiBind alone, the new MLH1 cohort uses 13 measured IC50 values
from [Guyer et al.](https://doi.org/10.1007/s00125-025-06458-8).

```sh
mhctools benchmark --checkpoint-cohort human-ic50-1000 --out mlh1.json
```

Two measurements fall below 1,000 nM and 11 above. All are above
500 nM. Only the 1,000 nM cohort supports two-class metrics. The
[published test subsets](technical-report.md#prepibind) cover both
thresholds separately. Version 2 preserves every earlier row. Run
`mhctools benchmark --fetch-checkpoints` once after upgrading from v1.

Pass `--model hlaiipred` or `--model prepibind-ms` to limit the `human-ii-ms` run.
Use the same `--data-dir PATH` for data and runtime commands if you override
the default. Other cohorts are `human-i-ms` (MHCPrime), `human-binding`
(PREpiBind qualitative), `prepibind-ic50-500` and `prepibind-ic50-1000`.
Each endpoint has a fixed evaluation type and eligible models.

```python
from mhctools import checkpoint_benchmark_path, evaluate_checkpoint_benchmark

directory = checkpoint_benchmark_path(download=True)
report = evaluate_checkpoint_benchmark("human-ii-ms")
for name, run in report["models"].items():
    print(name, run["count"], run["metrics"])
```

`audit_checkpoint_benchmark()` rebuilds and compares the tables and counts.
The scoring report links each score to its `record` in `cohorts.csv.gz`,
records software and weight versions separately and rejects missing or
misaligned predictions. MS comparisons use matched background controls.
Binding comparisons use experimental labels. The [technical report](technical-report.md#frozen-checkpoint-comparisons)
explains the overlap screens and why full independence remains unverified.

## Supplied measurements

`mhctools benchmark` compares predictions with experimental measurements
without discarding the assay context of either. It reads a JSON file of
measurements, optional predictions and optional model lineages, and writes a
JSON report whose metrics are stratified by endpoint, units, study, assay,
species, matrix, cell type and enzyme.

```sh
mhctools benchmark --reference-cleavage --out reference-report.json
mhctools benchmark --reference-cleavage serum --out serum-reference-report.json
mhctools benchmark --lineage-inventory --out lineage.json
mhctools benchmark --input measurements-and-predictions.json --out evaluation.json
mhctools benchmark --input site-measurements.json --model cpn-basic --model dpp9-xp-xa
```

The benchmark accepts JSON records represented by `AssayMeasurement`,
`BenchmarkPrediction` and `ModelLineage` in `mhctools.benchmark`. Each
measurement retains its own ID, original source measurement ID, source URL,
study, assay, exact sequence and chemistry, endpoint, native units, species,
matrix, optional cell type, censoring and experimental conditions. Site
records also require an enzyme and a peptide bond. No missing bond label
is converted into an experimental non-cleavage.

The input object has `measurements`, optional `predictions`, optional
`lineages`, and optional `requested_domains` lists. To run a cleavage model
use `--model` instead of supplying predictions. A minimal supplied evaluation:

```json
{
  "measurements": [{
    "measurement_id": "experiment-1",
    "source_measurement_id": "table-2-row-7",
    "source": "https://example.org/replace-with-primary-source",
    "dataset": "my-data", "study": "study-1", "assay": "incubation-1",
    "sequence": "HAEGT", "chemistry": "linear_L_free",
    "endpoint": "serum_half_life", "units": "hours",
    "species": "Homo sapiens", "matrix": "serum", "value": 2.0,
    "family": "GLP1", "conditions": {"temperature_C": "37"}
  }],
  "predictions": [{
    "measurement_id": "experiment-1", "model": "my-model",
    "endpoint": "serum_half_life", "units": "hours", "value": 3.0
  }],
  "requested_domains": [{
    "name": "primary human DC cytosolic delivery",
    "species": "Homo sapiens", "cell_type": "primary dendritic cell",
    "endpoint": "cytosolic_delivery"
  }]
}
```

These numbers and URL are illustrative fixtures, not experimental data.
Use explicit `unknown` descriptions for unspecified conditions and `null`
for an unknown measurement value. Censored observations use `less_than`,
`greater_than` or `unknown`; they remain visible but are excluded from ordinary
point-error metrics. Chemistry descriptions are preserved verbatim. The
cleavage runner can currently represent only `linear_L_free`,
`linear_L_N_acetylated` and `linear_L_C_amidated`; other descriptions abstain.

## Metrics and interpretation

Reports stratify by model, endpoint, native units/output scale, study, assay,
conditions, species, matrix, cell type and enzyme. Serum, plasma, whole blood,
systemic half-life/clearance, fluorescence uptake, CPP classification,
cytosolic delivery and antigen presentation remain distinct endpoints.
There is no implicit unit conversion or transformed-score calibration.

Compatible native regression outputs receive MAE, RMSE and signed bias.
Binary decisions receive confusion counts; explicit probabilities receive a
Brier score. Motif decisions are limited recognition rules, so their confusion
counts measure that rule's behavior on supplied labels. Native qPISA/PWM
scores cannot acquire probability metrics merely because the observed label
is binary. Intervals are evaluated only when explicitly identified as
individual-measurement prediction intervals in the native scale, with a
stated nominal coverage. Model disagreement is not an uncertainty interval.

Counts distinguish measurements, source measurements, unique sequences and
chemical forms. Missing predictions, unsupported chemistry, runtime failures,
unassessed sites and incompatible/censored records retain their reasons.

The built-in reference panels are small. The source-linked starter set
reproduces four positive observations: two CPN-like plasma observations for
bradykinin, aminopeptidase P on RPP, and DPP9 on the RU1 epitope. Eight
model/observation combinations are off-enzyme and unassessed. A positive-only
set of this size cannot estimate specificity, calibration or independent
predictive performance. CPN attribution is to CPN-like inhibitor-sensitive
plasma activity, not an isolated purified enzyme.

The optional `serum` panel adds 17 source observations, including two
experimental non-cleavages and two unsupported ACE/amide examples. Its
activation conditions are applied separately to each CPB2 measurement.

## Training overlap and applicability

`ModelLineage` records dataset, study, assay, sequence, exact chemical-form,
family and cell-type inventories. Provenance is `unknown`, `partial` or
`complete`; complete provenance requires actual sequence, study and family
inventories. Every evaluation record is checked against these inventories
and against any supplied `split="train"` partition. Related chemistry does
not erase sequence overlap. Family assignments are supplied explicitly; no
arbitrary sequence-similarity threshold or confidence score is invented.

The report labels an external evaluation unverified when training provenance,
family assignments or independence cannot be established. `split="reference"`
records are used only for `--evaluation reproduction`; the built-in reference
command always selects reproduction. Metrics remain descriptive, and model
agreement or reproduction is never represented as independent validation.

Requested domains report available measurements, comparable predictions and
missing evidence. A length restriction is a user-selected target population,
not a learned applicability threshold. The supplied reference set reports no
human serum half-life or primary-DC cytosolic-delivery observations.

## Dataset/model lineage inventory

The installed [inventory](https://github.com/openvax/mhctools/blob/master/mhctools/data/model_lineage.json) records sources,
known relationships and unresolved questions rather than assuming models
have independent training data:

- [Tan 2024](https://doi.org/10.1093/bib/bbae350) draws on PEPlife, PepTherDia,
  THPdb and literature. Its species/organ/chemistry subsets require original
  assay review before distinguishing incubation half-life from systemic PK.
  Complete raw datasets are described as available on request.
- [PEPlife2](https://www.mdpi.com/2673-5601/6/2/26) updates half-life curation
  and retains repeated sequences measured under different conditions.
- [pepADMET](https://pubmed.ncbi.nlm.nih.gov/41512092/) spans multiple ADMET
  endpoints. Its exact half-life row overlap with Tan/PEPlife is unresolved;
  shared authorship does not establish either identity or independence.
- [POSEIDON](https://doi.org/10.1186/s13321-024-00810-7) revisits CPPsite2.0
  primary studies and retains repeated peptides under different conditions.
  Its regression endpoint is fluorescence uptake.
- [PerseuCPP](https://doi.org/10.1093/bioadv/vbaf213) reuses MLCPP2.0 training
  sets and adds CPPsite2.0 data. Some negative CPP labels are generated rather
  than experimentally observed. This shared ancestry with POSEIDON requires
  row-level auditing before claiming an independent comparison.
- [PeptiVerse](https://doi.org/10.1038/s41467-026-74167-w) releases CPP training
  and validation sequence membership. Its missing assay/chemical-form/family
  metadata limits evaluation to source-label reproduction.
- qPISA coefficient reproduction and [ERAMER](predictors/processing.md#eramer) adapter agreement are documented
  in the [peptidase activity guide](cleavage/index.md); their reproduction is separate from
  new assay validation.

No third-party raw exposure/uptake datasets or model weights are redistributed.
The included small factual cleavage curation is offered under CC0 with source
measurement identifiers and explicit caveats. Broad external validation on
long vaccine peptides or primary human DCs remains an empirical data task;
this report makes missing evidence visible and supplies the evaluation path.
