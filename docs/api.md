# API reference

Use this reference to look up constructors, fields, and methods. For a complete
first prediction, start with [getting started](getting-started.md).

| Task | Reference | Explanation and examples |
|---|---|---|
| Read predictions and scores | [Results](#results) | [Results and DataFrames](results.md) |
| Scan a protein with the right flanks | [Protein-scan flank windows](#protein-scan-flank-windows) | [Protein-scan recipe](recipes.md#scan-proteins-instead-of-peptides) |
| Describe a peptide or TCR | [Inputs](#inputs) | [Input shapes](predictors/index.md#input-shapes) |
| Combine predictors into a panel | [Composing predictors](#composing-predictors) | [Combining predictors](predictors/index.md#combining-predictors) |
| Add predictions to a table | [Table annotation](#annotating-tables) | [Annotation recipe](recipes.md) |
| Spell an allele for a tool | [Allele spellings](#allele-spellings) | [Allele names](alleles.md#in-each-tools-spelling) |
| Download or inspect models | [Models and artifacts](#models-and-artifacts) | [Getting models](artifacts.md) |
| Inspect predictor flanks, lengths, and license tiers | [Predictor metadata](#predictor-metadata) | [Predictor matrix](predictor-matrix.md) |
| Calibrate percentile ranks | [Percentile-rank calibration](#percentile-rank-calibration) | [Technical report](technical-report.md#uncataloged-ipd-mhc-alleles-and-percentile-rank-calibration) |
| Plan CPU/GPU execution | [Hardware execution planning](#hardware-execution-planning) | [CLI reference](cli.md) |
| See one enzyme's methods and predictions | [Peptidase activity](#peptidase-activity) | [Enzyme-centered guide](cleavage/enzyme-predictor.md) |
| Assess individual peptide bonds | [Peptidase activity](#peptidase-activity) | [Activity guide](cleavage/index.md) |
| Model conditional vaccine exposure | [Vaccine trajectories](#vaccine-trajectories) | [Run, report and compare](vaccine-comparison.md) |

Predictor-specific setup and examples are in the [family guides](predictors/index.md).
The [predictor matrix](predictor-matrix.md) lists Python classes and command-line
names for every supported model.

## Results

Pass one peptide string or a batch of sequences. A single string is one
request, including through `MultiSample`. Supply one flank per query. For
paired models such as [NeoAg GBM](predictors/immunogenicity.md#neoag-gbm),
`Panel.predict()` also accepts the model's query/reference records.

`predict()` returns one [`PeptideResult`][mhctools.PeptideResult] per peptide.
Its predictions are [`Prediction`][mhctools.Prediction] objects, each describing
one endpoint and MHC or TCR context. [`Kind`][mhctools.Kind] names the endpoint;
[`MeasurementContext`][mhctools.MeasurementContext] records its measurement
semantics. [`MultiSample`][mhctools.MultiSample] runs a predictor for several
named MHC allele sets.

Read [results and DataFrames](results.md) for examples and
[prediction kinds](kinds.md) for score meanings and units.
Source: [prediction types](https://github.com/openvax/mhctools/blob/master/mhctools/pred.py)
and [sample helper](https://github.com/openvax/mhctools/blob/master/mhctools/sample.py).

::: mhctools.PeptideResult

::: mhctools.Prediction

::: mhctools.Kind

::: mhctools.MeasurementContext

::: mhctools.MultiSample

::: mhctools.peptide_results_dataframe

::: mhctools.sample_results_dataframe

### NetMHC score batches

`NetMHCpan42` and `NetMHCIIpan43` support
[streaming per-allele scores](predictors/binding.md#stream-netmhc-scores).
Pass `use_flanks=False` at construction to keep peptide-only scoring even
when the same inputs supply flanks to other predictors.
With context enabled, `alanine_pad_flanks=True` fills only missing outer
positions of flanks shorter than three residues. Set it to `False` to
reproduce the X padding used through 4.53.0. Inspect the effective setting
with `predictor_metadata(model).alanine_pad_flanks`.

::: mhctools.netmhc_context

::: mhctools.netmhc_pan_base.NetMHCPanBase.iter_predict_dataframe

## Protein-scan flank windows

`BasePredictor.protein_flank_lengths()` returns the maximum upstream and
downstream context lengths used by `predict_proteins` and
`predict_proteins_dataframe`. MHCflurry resolves them from the loaded processing
model. Protein ends can shorten the emitted strings; consumers must retain the
configured limits instead of inferring them from those strings. Zero means
that side supplies no residues. Explicit `predict_dataframe` flank strings are
separate inputs and are not defined by the scan-window limits. Custom scanner
subclasses should override this public method instead of the former private
`_predict_protein_flank_lengths` hook.

Base predictors return windows in source order, then requested length order,
then increasing offset. Give repeated proteins distinct source names in a
mapping. Explicit scan lengths must be positive and nonempty. Only `None`
selects defaults. NetMHCpan and NetMHCIIpan skip windows that span a stop,
selenocysteine or another unsupported residue, preserving source offsets
for the remaining peptides. For predictors using exclusion filters, an excluded window keeps its empty `PeptideResult` in the
list. A flattened DataFrame contains one row per prediction and therefore
has no rows for that window. Standalone references are returned separately,
even when the proteins have no windows.

### Preparing a protein fragment for a Panel

`Panel.resolve_peptide_lengths()` reports the lengths that the scanner uses.
A call override takes priority, followed by the panel's explicit
`default_peptide_lengths`, then the first configured step in depth-first
order. The fallback is `[9]`. Querying an uninitialized class only reads its
class defaults. Pass an instance to include settings learned during construction.

`Panel.protein_input_flank_lengths()` reports how much sequence to retain
on each side of the candidate windows. A panel with steps requiring `(5, 1)`
and `(0, 4)` needs `(5, 4)` for input preparation. Each step still receives
its own flanks. Peptide-only panels return `(0, 0)`. If any step needs the
whole protein or has unknown limits, the result is `None` and callers should
keep the entire sequence.

For a single native predictor, wrapping it in a panel preserves its scan
order and predictions. A mixed panel scans all steps at shared lengths and
aligns their results by source, offset and peptide. Use lengths supported by
every step.

`Panel.predict_proteins()` and `Panel.predict_proteins_dataframe()` forward
predictor options only to steps that accept them, including inside nested
panels. Supply `isoelectric_points`, `reference_peptides` and `abundances`
once per distinct peptide in first-seen order. Empty batches still validate
these inputs and the configured predictors' scan lengths.

In a protein scan, `TESLAClassifier` and `NeoantigenFitness` reuse earlier
steps just as they do in `Panel.predict()`. The binding predictor scores
standalone references alongside the protein windows. Only the windows appear
in the output. If a peptide occurs with different flanks, each occurrence
uses its own upstream predictions.

## Inputs

[`TCR`][mhctools.TCR] carries receptor sequences and gene identifiers.
[`PeptideInput`][mhctools.PeptideInput] records a peptide's sequence, terminal
chemistry, HUPO-PSI ProForma 2.0 modifications, attachments, and source
occurrence, with [`parse_proforma()`][mhctools.parse_proforma],
[`format_proforma()`][mhctools.format_proforma], and
[`parse_hitlist_peptidoform()`][mhctools.parse_hitlist_peptidoform].
[`PeptideContext`][mhctools.PeptideContext] adds study, formulation, and assay
context when those details are known.

See [input shapes](predictors/index.md#input-shapes), the
[TCR guide](predictors/tcr.md), and [peptide exposure inputs](exposure-results.md).
Source: [TCR types](https://github.com/openvax/mhctools/blob/master/mhctools/tcr.py),
[peptide types](https://github.com/openvax/mhctools/blob/master/mhctools/peptide_input.py),
and [ProForma parser](https://github.com/openvax/mhctools/blob/master/mhctools/proforma.py).

::: mhctools.TCR

::: mhctools.PeptideInput

::: mhctools.parse_proforma

::: mhctools.format_proforma

::: mhctools.parse_hitlist_peptidoform

::: mhctools.PeptideContext

## Composing predictors

[`Panel`][mhctools.Panel] bundles independent and dependent predictors into one
reusable assay panel, caching upstream predictions and wiring them by
[`Kind`][mhctools.Kind] into composite scorers such as `TESLAClassifier` and
`NeoantigenFitness`. [`CleavagePeptidePredictor`][mhctools.CleavagePeptidePredictor]
adapts quantitative per-bond cleavage models to the same peptide-level
interface. [`CachedPredictor`][mhctools.panel.CachedPredictor] and
[`bind_composite_step()`][mhctools.panel.bind_composite_step] expose the
Kind-based caching and wiring primitives for downstream libraries.

Pass a single `PeptideInput` or a batch when every step supports structured
peptides. The panel preserves each record's chemistry and provenance.

Configure MHC binding predictors with their usual `alleles=` argument.
For [TCR predictors](predictors/tcr.md), `panel.predict(peptides, tcrs=receptors)`
scores every peptide with every receptor. Tulip also accepts `mhc=` as a
single allele or one allele per peptide. NetTCR ignores the MHC input in a
mixed panel. No built-in step accepts a `coreceptor=` argument.

For paired rows use `panel.annotate(table, tcr_column="tcr", allele_column="allele")`.
Each receptor stays on its own row. Tulip scores each listed allele and
reports the best one. Omit `allele_column` to score without MHC. A panel
wrapping only NetTCR also accepts NetTCR's CDR table via `predict_dataframe()`.

See [combining predictors](predictors/index.md#combining-predictors).
Source: [panel composition](https://github.com/openvax/mhctools/blob/master/mhctools/panel.py)
and [peptide-level cleavage adapter](https://github.com/openvax/mhctools/blob/master/mhctools/cleavage_peptide.py).

::: mhctools.Panel

::: mhctools.CleavagePeptidePredictor

::: mhctools.panel.CachedPredictor

::: mhctools.panel.bind_composite_step

## Annotating tables

[`annotate_table()`][mhctools.annotate_table] adds predictions to a DataFrame.
An [`AnnotationSpec`][mhctools.AnnotationSpec] selects the model, endpoint, and
filter to apply. Start with the [annotation recipe](recipes.md) for a complete
example.

For heterogeneous MHCflurry haplotypes, supply `allele_column` to
`annotate_table()` or `Panel.annotate()`. Each distinct ordered genotype
gets a batch with its own presentation winner. Rows with the same peptide,
flanks and genotype share inference. A preconfigured MHCflurry instance
must cover the alleles in the table. Per-allele mode uses one shared batch.

Panel steps and table predictors must return one result per request in
input order. An empty result preserves its input position. A nonempty
result containing another peptide raises `ValueError` before annotation
or cache insertion. If a predictor echoes a nonempty flank, it must match the
requested context. Predictors that omit flanks cannot expose a swap between
identical peptides through those fields.

Both table APIs parse numeric metadata only for steps that use it. A blank
optional position requests inference from the sequence pair. Blank required
abundance leaves that step unscored. A fractional position or conflicting
values for one peptide, endpoint and allele raise `ValueError` before a table
is returned.

Source: [table annotation](https://github.com/openvax/mhctools/blob/master/mhctools/annotate.py).

::: mhctools.annotate_table

::: mhctools.AnnotationSpec

::: mhctools.aligned_peptide_results

## Allele spellings

Parse an allele with mhcgnomes and write it the way a tool expects. See
[allele names](alleles.md#in-each-tools-spelling) for the spellings and when
they are used.

::: mhctools.parse_allele

::: mhctools.format_allele

::: mhctools.netmhc_allele_name

::: mhctools.netmhc4_allele_name

::: mhctools.netmhciipan_allele_name

::: mhctools.deepimmuno_allele_name

::: mhctools.caphla_allele_key

::: mhctools.prefer_allele_spelling

## Models and artifacts

[`fetch()`][mhctools.fetch] installs managed model artifacts.
[`list_artifacts()`][mhctools.list_artifacts] reports their installation status;
[`integration_status()`][mhctools.integration_status] checks whether a predictor
can run. See [getting models](artifacts.md) for the installation workflow and
[licensing](licensing.md) for upstream terms.

Source: [artifact management](https://github.com/openvax/mhctools/blob/master/mhctools/artifacts.py)
and [integration checks](https://github.com/openvax/mhctools/blob/master/mhctools/integrations.py).

::: mhctools.fetch

::: mhctools.list_artifacts

::: mhctools.integration_status

## Predictor metadata

[`predictor_metadata()`][mhctools.predictor_metadata] resolves a CLI name,
predictor class, or live instance to a frozen
[`PredictorMetadata`][mhctools.PredictorMetadata] record covering N/C flanking
radii, peptide and precursor length limits, minimum C-flank length, allele
dependence, MHC class, and license tier without importing PyTorch or
TensorFlow.

### List CLI predictors offline

::: mhctools.predictor_catalog

### Plan a predictor run offline

```python
from mhctools import filter_supported_alleles, is_allele_supported, runtime_requirements

name = "netmhcpan42f-el"
requested = ["HLA-A*02:01", "HLA-E*01:03", "HLA-DRB1*01:01"]
accepted, rejected = filter_supported_alleles(name, requested)
for allele, reason in rejected:
    print(allele, reason)
print(is_allele_supported(name, "A0201"))
print(runtime_requirements(name).to_dict())
```

Use the batch call for a panel. It reads each catalog once and preserves input
spellings, order and duplicates in each output. An `unverified:` reason means
the planner lacks evidence, for example when a required file is missing.
The single-allele check returns `False` in that case. Skip the check entirely
for predictors with `is_allele_dependent=False`.

Check on a host with the same catalogs as the workers. BigMHC and CapHLA use
their local vocabulary files. MixMHCpred includes its pan-allele sequence
database. MixMHC2pred checks the pair against the installed allele map.
NetMHCpan and NetMHCIIpan use the selected release's list and, where
supported, the installed [mhcseqs](https://github.com/pirl-unc/mhcseqs)
catalog for sequence fallback. Workers need the same optional catalog for
that fallback. A sequence match does not guarantee a native percentile rank.

For [HLApollo](predictors/binding.md#hlapollo), the offline check covers
classical HLA-A/B/C and resolution rules. Its final lookup is embedded in
the executable. The planner cannot certify that lookup, peptide lengths,
particular TCR targets or model readiness. Use
[capability checks](artifacts.md#inventory-is-not-capability) for installation tests.

Group workers by `compatibility_group` and combine their `pip_packages` and
`system_packages`. Install `worker_pip_packages` in the separate interpreter
identified by `worker_python_env` and `worker_python_version`. Provision
`manual_assets` separately. Review license terms before running any
`model_download_commands` that require acceptance. Reading the plan runs
none of those commands.

::: mhctools.filter_supported_alleles

::: mhctools.is_allele_supported

::: mhctools.runtime_requirements

::: mhctools.RuntimeRequirements

Source: [predictor metadata](https://github.com/openvax/mhctools/blob/master/mhctools/metadata.py).

::: mhctools.PredictorMetadata

::: mhctools.predictor_metadata

::: mhctools.list_predictor_metadata

## Percentile-rank calibration

[`RankCalibrator`][mhctools.RankCalibrator] maps raw presentation or affinity
scores onto reference-proteome `%Rank` curves stored as
[`AlleleRankTable`][mhctools.AlleleRankTable] quantile knots. Use
[`load_el_rank_calibration()`][mhctools.load_el_rank_calibration] for bundled
GRCh38 tables (`BigMHC_EL`, `CapHLA_EL`),
[`calibrate_predictor_ranks()`][mhctools.calibrate_predictor_ranks] to score a
custom background, or `RankCalibrator.fit_from_scores()` to build curves from
precomputed score arrays (for example, novel `-hlaseq` alleles in
`NetMHCpan` and `NetMHCIIpan`).

All allele tables, the global pooled fallback and each class-specific fallback
must use the calibrator's exact `rank_grid`. Since 4.54.0, mismatched grids
raise `ValueError` at construction or when serializing an edited mapping.
Valid version 1 files keep the same format.

Source: [rank calibration](https://github.com/openvax/mhctools/blob/master/mhctools/rank_calibration.py).

::: mhctools.RankCalibrator

::: mhctools.AlleleRankTable

::: mhctools.build_allele_rank_table

::: mhctools.load_el_rank_calibration

::: mhctools.calibrate_predictor_ranks

## Hardware execution planning

[`detect_hardware()`][mhctools.detect_hardware] inspects available CUDA GPUs,
Apple Silicon MPS, cgroup-aware CPU counts, host RAM, and Docker.
[`plan_execution()`][mhctools.plan_execution] matches a
[`HardwareProfile`][mhctools.HardwareProfile] against a predictor's
[`PredictorCapabilities`][mhctools.PredictorCapabilities], and
[`shard_across_devices()`][mhctools.shard_across_devices] distributes batches
across multiple GPUs.
In multi-model GPU pipelines, call
[`release_model_memory()`][mhctools.release_model_memory] between predictors to
clear cached in-process model weights, shut down persistent warm sidecar
workers ([`close_warm_workers()`][mhctools.close_warm_workers]), and return
unused PyTorch CUDA/MPS allocator blocks to the driver.

Source: [hardware planner](https://github.com/openvax/mhctools/blob/master/mhctools/hardware.py),
[memory release](https://github.com/openvax/mhctools/blob/master/mhctools/memory.py),
and [warm workers](https://github.com/openvax/mhctools/blob/master/mhctools/warm_worker.py).

::: mhctools.HardwareProfile

::: mhctools.GpuDevice

::: mhctools.PredictorCapabilities

::: mhctools.ExecutionPlan

::: mhctools.detect_hardware

::: mhctools.plan_execution

::: mhctools.shard_across_devices

::: mhctools.release_model_memory

::: mhctools.close_warm_workers

<a id="cleavage"></a>

## Peptidase activity

[`predict_cleavage()`][mhctools.predict_cleavage] assesses individual bonds for
selected peptidases. [`predict_cleavage_batch()`][mhctools.predict_cleavage_batch]
assesses a set of inputs and processing scenarios.
[`DPP4`][mhctools.DPP4] and [`FAP`][mhctools.FAP] are named enzyme classes.
They discover and run every available method for that enzyme, returning
distinct results in
[`EnzymePredictions`][mhctools.EnzymePredictions].
[`EnzymePredictor.from_name()`][mhctools.EnzymePredictor.from_name] resolves
configuration strings through the named-class registry or generic catalog.
The shared [`PeptideInput`][mhctools.PeptideInput] supplies sequence and terminal
chemistry and conditional fragments. [`motif_rule()`][mhctools.motif_rule]
constructs a sourced custom motif predictor; see the [example](cleavage/models.md#define-a-sourced-motif-rule).
[`MEROPSCleavage`][mhctools.MEROPSCleavage] scores bundled EMBL-EBI MEROPS
P4–P4′ PWMs for human CTSL, LGMN, F2, and PLG; see [MEROPS protease PWMs](cleavage/merops.md).
[`ProteaseAssayPWM`][mhctools.ProteaseAssayPWM] scores bundled primary-assay
P4–P4′ PWMs for human F2 (`kretz-f2-pwm`) and KLKB1 (`mspms-klkb1-pwm`); see
[primary-assay protease PWMs](cleavage/protease-pwms.md).
The biological workflow is explained in the [peptidase activity guide](cleavage/index.md).

See [choosing processing models](cleavage/choosing.md),
[reading the evidence](cleavage/evidence.md), and [batch assessments](cleavage/batch.md).
Source: [model dispatch](https://github.com/openvax/mhctools/blob/master/mhctools/peptidases.py),
[input and result types](https://github.com/openvax/mhctools/blob/master/mhctools/cleavage.py),
and [batch assessment](https://github.com/openvax/mhctools/blob/master/mhctools/cleavage_batch.py).

::: mhctools.predict_cleavage

::: mhctools.cleavage_compartments

::: mhctools.EnzymePredictor

::: mhctools.DPP4

::: mhctools.FAP

::: mhctools.EnzymePredictions

::: mhctools.predict_cleavage_batch

::: mhctools.substrate_cleavage_overlays

::: mhctools.motif_rule

::: mhctools.MEROPSCleavage

::: mhctools.ProteaseAssayPWM

## Whole-substrate MMP evidence

::: mhctools.cleavenet.CleaveNet

::: mhctools.cleavenet.CleaveNetResult

::: mhctools.cleavenet.CleaveNetScore

::: mhctools.load_cleavenet_validation_reference

::: mhctools.cleavenet_validation_sequences

::: mhctools.audit_cleavenet_overlap

::: mhctools.evaluate_cleavenet_validation

## Leakage-audited benchmarks

::: mhctools.binary_rank_metrics

::: mhctools.sequence_substring_overlap

::: mhctools.checkpoint_benchmark_path

::: mhctools.audit_checkpoint_benchmark

::: mhctools.evaluate_checkpoint_benchmark

::: mhctools.parse_ic50_measurement

::: mhctools.classify_ic50_threshold

::: mhctools.screen_external_class2_ic50_cohort

## Vaccine trajectories

Supply explicit rates and current-fragment cleavage assessments, then summarize
or compare matched endpoints. These are conditional calculations with no fitted
physiological defaults. See the [trajectory guide](vaccine-trajectory.md) for
units and the [comparison workflow](vaccine-comparison.md) for interpretation.

::: mhctools.VaccineDose

::: mhctools.VaccineTrajectoryInput

::: mhctools.simulate_vaccine_trajectory

::: mhctools.summarize_vaccine_trajectory

::: mhctools.assess_vaccine_windows

::: mhctools.vaccine_window_rows

::: mhctools.format_vaccine_window_report

::: mhctools.summarize_core_exposure

::: mhctools.format_vaccine_trajectory_report

::: mhctools.compare_vaccine_trajectories

::: mhctools.format_vaccine_comparison_report
