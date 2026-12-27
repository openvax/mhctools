# Assay-aware benchmarks

## Benchmark coverage

Only `human-ii-ms` compares two predictors on identical observations.
**None of the six checkpoint cohorts establishes full independence from training.**
The first four screen for sequence overlap (`sequence_screened`). The
last two reuse the same 299 published test pairs with different threshold
labels (`published_test_subset`). All six reports set
`independence_established` to `false`.

| Cohort for `--checkpoint-cohort` | Predictor | Observations | Limit on interpretation |
|---|---|---|---|
| `human-i-ms` | MHCPrime | 74 ligands and 74 matched controls | Only HLA-A\*02:01. The screen excludes exact peptide matches in both released splits. |
| `human-ii-ms` | HLAIIPred and PREpiBind MS | 198 ligand–allele pairs and 198 matched controls across 14 HLA-DR molecules | The screen excludes shared nine-residue windows. HLAIIPred's resampled training backgrounds are unavailable. |
| `human-binding` | PREpiBind qualitative | 28 positive and 14 negative assay results | The 11 peptides come from two proteins. The study predates the source data export. |
| `human-ic50-1000` | PREpiBind 1,000 nM | 2 below and 11 above 1,000 nM | One protein (MLH1) and one allele (HLA-DRB1\*04:01). All 13 show detectable binding and exceed 500 nM. |
| `prepibind-ic50-500` | PREpiBind 500 nM | 193 below and 106 at or above 500 nM | Published test subset. |
| `prepibind-ic50-1000` | PREpiBind 1,000 nM | 208 below and 91 at or above 1,000 nM | Published test subset. |

For mass spectrometry (MS), each control matches the observed ligand's
parent protein, length and allele. These background peptides may themselves
be ligands. The binding cohorts use experimental measurements. See the
[selection criteria](technical-report.md#selection-and-controls),
[CPU results and score files](technical-report.md#cpu-results) and
[remaining validation gaps](known-gaps.md#benchmarks-and-validation).

### Other evidence

| Predictor or dataset | What has been checked | What remains uncertain |
|---|---|---|
| [MHCPrime, HLAIIPred and PREpiBind](technical-report.md#validation-of-three-checkpoint-predictors) | Adapter scores agree with the authors' inference code on two controls per model or mode. | Agreement on the same inputs and weights cannot estimate predictive accuracy. |
| [Pepsickle](cleavage/validation.md#source-backed-long-peptide-case-study) | The Wada case study covers 24 observed internal cleavage sites on two constructs. No exact construct or seven-residue context matched the audited training maps. | Family overlap and the original fitted partition remain unresolved. The fixture contains no verified negatives. |
| [PhageScout](cleavage/phagescout.md#source-reproduction-and-remaining-models) | Sequence profiles reproduce scores on two source proteins. [R and Python agree](cleavage/phagescout.md#phage-only-classifiers) on 64 complete-input predictions. | Classifier inputs with missing features need the original training medians. Accuracy on free peptides remains unverified. |
| [Cleavage reference panels](#cleavage-reference-panels) | Five panels compare predictions with source observations under their assay conditions. | They cannot establish independent accuracy or whole-serum survival. |
| [PeptiVerse CPP](predictors/uptake.md#peptiverse-cpp) | Five controls check agreement with the source implementation. | The released labels lack the cell and assay details needed to assess delivery to primary dendritic cells. |
| [PeptiVerse half-life](predictors/peptide-pk.md#peptiverse) and [PlifePred2](predictors/peptide-pk.md#plifepred2) | PeptiVerse reports cross-validation on 130 examples. | PeptiVerse lacks an external test set. PlifePred2's training data and assay matrix remain unverified. |

For predictor capabilities and requirements, see the [predictor matrix](predictor-matrix.md).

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

For PREpiBind alone, the MLH1 cohort uses 13 measured IC50 values
from [Guyer et al.](https://doi.org/10.1007/s00125-025-06458-8).

```sh
mhctools benchmark --checkpoint-cohort human-ic50-1000 --out mlh1.json
```

The [whole-protein screen](technical-report.md#measured-mlh1-binding-at-1000-nm)
found no shared nine-residue window between MLH1 and 17 public PREpiBind
tables. Only the 1,000 nM threshold gives both classes for MLH1.
Version 2 preserves every earlier row. Run
`mhctools benchmark --fetch-checkpoints` once after upgrading from v1.

Pass `--model hlaiipred` or `--model prepibind-ms` to limit the `human-ii-ms` run.
Use the same `--data-dir PATH` for data and runtime commands if you override
the default.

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

## Cleavage reference panels

Run one panel at a time. Omitting the panel name selects `starter`.
Each command sets `evaluation` to `reproduction`. Counts below describe
the source observations before checking whether each model applies.

| Panel | Positive | Negative | Coverage |
|---|---:|---:|---|
| `starter` | 4 | 0 | CPN-like plasma activity, aminopeptidase P and DPP9 |
| `serum` | 15 | 2 | ACE, MME and CPB2, with activation conditions for each CPB2 measurement |
| `intracellular` | 61 | 9 | THOP1, NLN, LNPEP, XPNPEP1, CTSL (`ctsl-observed`, `merops-ctsl-pwm`), LGMN/AEP (`lgmn-ph6-asn`, `lgmn-ph4-asn-asp`, `lgmn-observed`, `merops-lgmn-pwm`), NRDC, IDE, LAP3, TPP2, and NPEPPS (including 2 ProForma-represented modified negatives reproduced by exact lookup) |
| `inflammatory` | 5 | 3 | Plasma kallikrein (`klkb1-extended`, `klkb1-observed`, `mspms-klkb1-pwm`), proteinase 3, neutrophil elastase and cathepsin G |
| `coagulation` | 17 | 5 | Human alpha-thrombin (`thrombin-p2-pro`, `thrombin-p3prime-arg`, `thrombin-observed`, `kretz-f2-pwm`, `merops-f2-pwm`) and plasmin (`plasmin-p1-lys-extended`, `plasmin-p1-arg-extended`, `plasmin-observed`, `merops-plg-pwm`), plus unsupported fluorogenic/noncanonical `M(O2)` reporters |

```sh
mhctools benchmark --reference-cleavage --out reference-report.json
mhctools benchmark --reference-cleavage serum --out serum-reference-report.json
mhctools benchmark --reference-cleavage intracellular --out intracellular-reference-report.json
mhctools benchmark --reference-cleavage inflammatory --out inflammatory-reference-report.json
mhctools benchmark --reference-cleavage coagulation --out coagulation-reference-report.json
```

The intracellular panel includes 33 observed cleavage sites and 37
whole-substrate measurements (28 positive and 9 negative, including 2
modified substrates carrying 4-hydroxyproline or Aib/D-amino-acid chemistry
represented via HUPO-PSI ProForma 2.0 on `PeptideInput` and reproduced by
`thop1-observed` and `ide-observed`). A negative
whole-substrate result applies to the substrate under the assay conditions.
It does not supply an individual measurement at every bond. The `coagulation`
panel combines 18 canonical site measurements (13 positive and 5 negative) with
4 whole-substrate fluorogenic and noncanonical `M(O2)` reporter records that
remain explicitly unsupported by unmapped reporter chemistry identifiers. The other three
panels contain only site measurements.

The starter panel contains two bradykinin observations from inhibitor-sensitive
plasma activity, aminopeptidase P on RPP and DPP9 on the RU1 epitope.
Eight model/observation combinations involve a different enzyme and remain
unassessed. The serum panel includes two unsupported ACE/amide examples.

## Supplied measurements

`mhctools benchmark` compares predictions with experimental measurements
without discarding the assay context of either. It reads a JSON file of
measurements, optional predictions and optional model lineages, and writes a
JSON report whose metrics are stratified by endpoint, units, study, assay,
species, matrix, cell type and enzyme.

```sh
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
point-error metrics. Chemistry descriptions are preserved verbatim. The cleavage runner resolves
`linear_L_free`, `linear_L_N_acetylated`, `linear_L_C_amidated`,
`linear_L_N_acetylated_C_amidated`, explicitly mapped modified chemistry
identifiers (`linear_L_4Hyp_free`, `linear_Aib8_D_Ser18_D_Ala25_free`), and
generic `proforma:<ProForma 2.0>` strings into exact `PeptideInput` records;
unrepresented descriptions abstain as `unsupported`, and canonical-only models
abstain on modified peptidoforms.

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
is binary (`descriptive_metrics` stays `None`). When a native score shares the
exact endpoint (for example `site_cleavage` PWMs scored on binary cleavage
observations) and both positive and negative observations are present in a
stratum, `evaluate_benchmark()` reports threshold-free tie-aware
`ranking_metrics` (`auroc`, `average_precision`, class counts, and native
`score_units`) separately from `descriptive_metrics`. Intervals are evaluated
only when explicitly identified as individual-measurement prediction intervals
in the native scale, with a stated nominal coverage. Model disagreement is not
an uncertainty interval.

Counts distinguish measurements, source measurements, unique sequences and
chemical forms. Missing predictions, unsupported chemistry, runtime failures,
unassessed sites and incompatible/censored records retain their reasons.

## Training overlap and applicability

`ModelLineage` records dataset, study, assay, sequence, exact chemical-form,
family and cell-type inventories. Provenance is `unknown`, `partial` or
`complete`; complete provenance requires actual sequence, study and family
inventories. Every evaluation record is checked against these inventories
and against any supplied `split="train"` partition for exact sequence matches
(`sequence`) as well as partial substring containment (shorter length ≥ 7 aa)
and shared contiguous 8-mer windows (`sequence_substring`). Related chemistry
does not erase sequence overlap. Family assignments are supplied explicitly;
no arbitrary sequence-similarity threshold or confidence score is invented.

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
