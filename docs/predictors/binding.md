# MHC binding and presentation predictors

Class I and class II predictors of peptide-MHC binding affinity, eluted-ligand
presentation, and complex stability. Every row of the
[predictor matrix](../predictor-matrix.md#mhc-binding-and-presentation) links
to the section here that explains it.

All of these take peptides plus alleles and return one prediction per
peptide-allele pair (or one per peptide for [MHCflurry](#mhcflurry)'s haplotype mode). Spell
alleles any way [mhcgnomes](../alleles.md) understands, for example
`HLA-A*02:01`. Default protein scans use 8-12 residues for NetMHCpan
and 15-20 for NetMHCIIpan. See [peptide lengths](index.md#peptide-lengths).

The DTU tools ([NetMHCpan](#netmhcpan), [NetMHC](#netmhc), [NetMHCcons](#netmhccons), [NetMHCIIpan](#netmhciipan),
[NetMHCstabpan](#netmhcstabpan)) are identity-bound academic licenses, so mhctools calls an
installation you provide rather than fetching one: put the executable on
`PATH` or pass `program_name="/path/to/netMHCpan"`. See
[licensing](../licensing.md).

## Compare NetMHCpan and NetMHCIIpan releases

The minor version selects the wrapper. A letter pins the installed build.
These names work with `--predictor`, `predict-table` and Python's `annotate_table`.

| Predictor name | Executable | Python class |
|---|---|---|
| `netmhcpan42` | `netMHCpan-4.2` (installed default) | `NetMHCpan42` |
| `netmhcpan42e` | `netMHCpan-4.2e` | `NetMHCpan42` |
| `netmhciipan43k` | `netMHCIIpan-4.3k` | `NetMHCIIpan43` |

The executable spelling also works. For example, `netmhcpan42e`,
`netMHCpan-4.2e`, `netmhcpan_42e` and `netmhcpan_4_2e` select the same
build. Use one spelling per build. Append `-el` for eluted-ligand scores
or `-ba` for affinity. The optional `-static` build suffix precedes the mode.

Give each row one peptide and one allele to compare the same pair across
builds. In these CSVs, `--peptide-column` defaults to `peptide`.
`--alleles-column allele` selects the column named `allele`. It has no
default because the command also handles predictors that need no allele.

```sh
mhctools predict-table --input class1.csv --alleles-column allele \
    --predictor netmhcpan42c-el netmhcpan42e-el netmhcpan42f-el \
    --out class1-scores.csv
mhctools predict-table --input class2.csv --alleles-column allele \
    --predictor netmhciipan43b-el netmhciipan43h-el netmhciipan43k-el \
    --out class2-scores.csv
```

The spelling sets the default output prefix. For example, `netmhcpan42e-el`
adds `netmhcpan42e_el_presentation` and `netmhcpan42e_el_presentation_best_allele`.
Choose a column explicitly with `netmhcpan42e-el:score_e`. Omit the mode
to keep the wrapper's default fields.

If your CSV already has `n_flank` or `c_flank`, append `-no-flank` (or
`_no_flank`) after the optional mode to ignore those columns for one
predictor. The same spec works in `annotate_table()`. This command compares
both conditions in [the PRAME study](prame.md) on one table.

```sh
mhctools predict-table --input class1.csv --alleles-column allele \
    --predictor netmhcpan42c-ba netmhcpan42c-ba-no-flank \
                netmhcpan42f-ba netmhcpan42f-ba-no-flank \
    --chunk-size 10000 --out binding.csv
```

For example, `netmhcpan42f_ba_affinity` and
`netmhcpan42f_ba_no_flank_affinity` are separate IC50 estimates in nM.
With no flank columns both specs use peptide-only input. For class II
presentation use `netmhciipan43k-el netmhciipan43k-el-no-flank`.

In Python, select the minor version with the class and pass the exact
executable as `program_name` to select a patch.

```python
from mhctools import NetMHCpan42, NetMHCIIpan43, annotate_table

class1 = NetMHCpan42(alleles=["HLA-A*02:01"], program_name="netMHCpan-4.2e")
class2 = NetMHCIIpan43(alleles=["HLA-DRB1*01:01"], program_name="netMHCIIpan-4.3k")

scores = annotate_table(
    table, ["netmhcpan42c-ba", "netmhcpan42f-ba"], allele_column="allele"
)
```

The automatic wrappers `NetMHCpan` and `NetMHCIIpan` also accept `program_name`.
MHCTools looks for the requested command on `PATH`, in
`$NETMHC_BUNDLE_HOME/bin`, then in managed DTU installations. A letter pins
the patch. A missing or mismatched patch raises an error. A name without
a letter, such as `netMHCpan-4.2`, follows the installed 4.2 default.
Check a bundle launcher directly with `netMHCpan-4.2c --version`.
For a direct path such as `/opt/netmhcpan42f/netMHCpan`, the 4.2 and 4.3
wrappers read the patch from the allele listing at construction. Check
`class1.predictor_version` before a long run. The prediction banner must
agree with the selected patch.

## NetMHCpan

`NetMHCpan(...)` runs `netMHCpan --version` and returns the class for whatever
is installed. Use a version-specific class when you want the version fixed in
your code rather than discovered: `NetMHCpan42`, `NetMHCpan41`, `NetMHCpan4`,
`NetMHCpan3`, `NetMHCpan28`. The `_BA` and `_EL` variants select binding
affinity or eluted-ligand presentation for the single-measurement API.

[NetMHCpan](#netmhcpan) 4.1 and 4.2 emit both `pMHC_affinity` and `pMHC_presentation` for
every peptide-allele pair from a single run. An explicit mode requires
matching output columns. When parsing a saved result, omit the mode for
automatic detection. See the [NetMHCpan output guide](https://services.healthtech.dtu.dk/services/NetMHCpan-4.1/).

Reported IC50 values must be finite and positive. A missing measurement
stays missing through the legacy `BindingPrediction` conversion. The legacy
affinity field is reserved for IC50 in nM. For
[NetMHCstabpan](https://services.healthtech.dtu.dk/services/NetMHCstabpan-1.0/)
the legacy score carries half-life in hours. Use `Prediction` to retain
separate native scores and physical measurements.

```python
from mhctools import NetMHCpan42

predictor = NetMHCpan42(alleles=["HLA-A*02:01"])   # program_name="netMHCpan-4.2"
results = predictor.predict(["SIINFEKL", "GILGFVFTL"])

results[0].affinity.value                 # predicted IC50, nM
results[0].presentation.percentile_rank   # %Rank of the eluted-ligand score
```

The default window is 8-12 residues. Pass `default_peptide_lengths=[9]` (or
any supported list) to the constructor or `peptide_lengths=` to
`predict_proteins()` to customize it.
`process_limit`, `max_peptides_per_file` and `max_alleles_per_command` control
how large batches are split across `netMHCpan` processes.

### Protein context for class I and class II

NetMHCpan 4.2c and later 4.2 builds and [NetMHCIIpan 4.3](#netmhciipan)
use the context model when you supply flanks or scan a source protein.
Plain `predict(peptides)`, `predict_pairs()` and standalone reference
peptides use the peptide-only model. To select that model even when your
input includes flanks, set `use_flanks=False` on the 4.2 or 4.3 class,
including its `_EL` or `_BA` variant. This also disables context in
protein scans and sets both reported flank radii to zero.

```python
from mhctools import NetMHCpan42_BA

plain = NetMHCpan42_BA(
    alleles=["HLA-A*02:01"], program_name="netMHCpan-4.2f", use_flanks=False
)
```

For table preparation, `predictor_metadata("netmhcpan42f")` and
`predictor_metadata("netmhciipan43k-el")` report `flank_radius_n=3` and
`flank_radius_c=3`. The bare 4.2 and 4.3 wrapper names report the same
capability. If the installed patch is unknown, pass a live predictor to
`predictor_metadata()`. NetMHCpan 4.2a and 4.2b report zero on both sides.

```python
from mhctools import NetMHCpan42

predictor = NetMHCpan42(alleles=["HLA-A*02:01"])
result, = predictor.predict(["ALWGPDPAAAF"], n_flanks=["ALL"], c_flanks=["VNQ"])
print(result.presentation.model_name, result.presentation.software_version)
```

Supply both flanks in protein order. The model sees the nearest three
residues on each side, plus the first and last three residues of the
peptide. Omit **both** flank arguments for peptide-only scoring.

Since 4.53.1, `alanine_pad_flanks=True` fills missing outer positions with
`A` when a flank has zero, one or two residues. An empty string marks a
boundary. If you supply only one side, the other is empty. For example,
`n_flank="L"` and `c_flank="VX"` encode as `AAL` and `VXA`. The supplied
`X` stays in place. Results retain the original flanks.

To reproduce earlier MHCTools or DTU's default FASTA padding, set
`alanine_pad_flanks=False` on the predictor or `netmhc_context()`, or use
`--no-alanine-pad-flanks` on the CLI. This keeps context enabled and fills
missing positions with `X`. DTU's `-termAcon` selects A padding for FASTA.
MHCTools encodes the same choice in the 12-residue context it sends to DTU.

Longer flanks are accepted. Only the nearest three residues on each side
are validated and encoded. A stop (`*`) ends the sequence in that direction.
Within a flank, selenocysteine (`U`) and `B`, `Z`, `J`, `O` become `X`.
Protein scans skip windows containing these residues, `X` or `*` **inside**
the peptide. Adjacent canonical peptides retain their original offsets.

`predict_proteins()` and CLI protein scans extract these windows automatically.
`mhctools predict-table` reads the `n_flank` and `c_flank` columns.
Use `predict_dataframe()` for the full provenance. Context predictions
have `model_name` set to `netmhcpan_context` or `netmhciipan_context`,
with `_pad_a` or `_pad_x` appended only on rows that required padding.
With `-BA`, both the presentation score and the affinity estimate can
change. The underlying physical binding affinity of a given peptide–MHC
pair does not depend on the source flanks.

DTU corrected context training data in
[NetMHCpan 4.2e](https://services.healthtech.dtu.dk/services/NetMHCpan-4.2/)
and [NetMHCIIpan 4.3k](https://services.healthtech.dtu.dk/services/NetMHCIIpan-4.3/).
Earlier builds log a warning. Record the exact version when comparing runs.

### Stream NetMHC scores

For large inputs, use `iter_predict_dataframe()` on NetMHCpan 4.2 or
NetMHCIIpan 4.3. Supply iterables in the same order. Each batch consumes
up to `chunk_size` input occurrences (default 10,000) and returns one
row per occurrence and requested allele. The example writes one Parquet
file per batch using an installed Parquet engine such as PyArrow.

```python
from mhctools import NetMHCpan42

model = NetMHCpan42(
    alleles=["HLA-A*02:01", "HLA-B*07:02"],
    program_name="netMHCpan-4.2f", num_workers=8,
)
for i, batch in enumerate(model.iter_predict_dataframe(
    peptides, n_flanks=n_flanks, c_flanks=c_flanks, chunk_size=10_000
)):
    batch.to_parquet(f"scores-{i:05d}.parquet", index=False, compression="zstd")
```

`input_index` starts at zero and continues across batches, including
duplicate peptides. Rows for each index follow the requested allele order.
The frame records the peptide, allele, model name, executable name, patch,
and any flanks used. `presentation` and `presentation_percentile_rank`
are the EL score and rank. Binding mode adds `affinity` (IC50 in nM),
`affinity_percentile_rank` and `native_ba_score` (DTU's printed `Score_BA`).
The last may differ slightly from the score recomputed from rounded IC50
by `Prediction`. Lower percentile ranks indicate stronger predictions.
Missing ranks are NaN. A configured rank calibrator can fill missing EL ranks.

Use `mode="binding_affinity"` for both measurements in one invocation
(the class I default). Pass only the alleles needed for each sample and
reuse the predictor. Write or reduce each batch before taking the next one.
For the strongest binding rank per input, drop missing ranks and select
`batch.loc[valid.groupby("input_index").affinity_percentile_rank.idxmin()]`
where `valid = batch.dropna(subset=["affinity_percentile_rank"])`.
An input without a rank has no winner. See the
[throughput measurements](../technical-report.md#streaming-netmhc-predictions)
for worker counts and memory use.

## NetMHC

`NetMHC(...)` inspects the installed tool and returns `NetMHC3` (3.4) or
`NetMHC4` (4.0). Both emit class I `pMHC_affinity`.

```python
from mhctools import NetMHC

results = NetMHC(alleles=["HLA-A*02:01"]).predict(["SIINFEKL"])
results[0].affinity.value                 # IC50, nM
```

[NetMHC](#netmhc) 3.4 needs Python 2 and a Linux x86 executable. On Apple Silicon, see
[legacy NetMHC on Apple Silicon](../backends.md#legacy-netmhc-on-apple-silicon).

## NetMHCcons

[NetMHCcons](#netmhccons) 1.1 is the consensus of several [NetMHC](#netmhc)-family methods and emits
class I `pMHC_affinity`.

```python
from mhctools import NetMHCcons

results = NetMHCcons(alleles=["HLA-A*02:01"]).predict(["SIINFEKL"])
```

Like NetMHC 3.4 it needs Python 2 and a Linux x86 executable; see
[legacy NetMHC on Apple Silicon](../backends.md#legacy-netmhc-on-apple-silicon).

## NetMHCIIpan

`NetMHCIIpan(...)` returns `NetMHCIIpan43` for a 4.3 install and the 4.x or 3.x
class otherwise. The `_BA` and `_EL` variants select affinity+elution or
eluted-ligand-only runs: `NetMHCIIpan43` / `NetMHCIIpan4` / `_EL` omit `-BA` and
emit `pMHC_presentation` only, whereas `NetMHCIIpan43_BA` / `NetMHCIIpan4_BA`
(or `mode="binding_affinity"`) pass `-BA` and emit both `pMHC_affinity` and
`pMHC_presentation` in a single invocation (`NetMHCIIpan3` emits `pMHC_affinity`
only).

For 4.3, see [protein context](#protein-context-for-class-i-and-class-ii)
for flank inputs, terminal padding and version differences.

```python
from mhctools import NetMHCIIpan

predictor = NetMHCIIpan(alleles=["HLA-DRB1*15:01", "HLA-DPA1*01:03-DPB1*04:01"])
results = predictor.predict(["GELIGTLNAAKVPAD"])
results[0].presentation.score
```

The default window is 15-20 residues. Write DP and DQ alleles as alpha-beta
pairs (`HLA-DPA1*01:03-DPB1*04:01`); see [allele names](../alleles.md).

## NetMHCstabpan

[NetMHCstabpan](#netmhcstabpan) predicts the half-life of the assembled peptide-MHC complex,
emitting class I `pMHC_stability` with `value` in hours. That is a different
quantity from `peptide_half_life`; see [prediction kinds](../kinds.md#the-kinds).

```python
from mhctools import NetMHCstabpan

results = NetMHCstabpan(alleles=["HLA-A*02:01"]).predict(["SIINFEKL"])
results[0].stability.value                # complex half-life, hours
```

It has no default scanning window, so pass `peptide_lengths=` to
`predict_proteins()`.

## SPEARMINT

[SPEARMINT](#spearmint) (Karthikeyan, Vincent & Rubinsteyn, bioRxiv 2026;
[pirl-unc/spearmint](https://github.com/pirl-unc/spearmint)) predicts MHC
class I peptide-complex dissociation half-life (`Kind.pMHC_stability`,
`value` and `score` in hours) from full MHC class I heavy-chain sequences and
8-15 residue peptides using a multimer-aware ESM2-650M backbone (MINT) with
Feature-wise Linear Modulation (FiLM) conditioned on assay modality (`SPA`,
`Purified_Fluor`, `Cellular_Fluor`, `Other`) and temperature (°C).

Both upstream code and Hugging Face checkpoints (`dkarthikeyan1/spearmint` and
`dkarthikeyan1/mint-stage2-stability`) are MIT-licensed. mhctools runs the
exact PyTorch forward pass directly on CPU, Apple Silicon MPS, or CUDA
(including multi-GPU sharding) with no `transformers` or `safetensors` runtime
dependency.

```sh
mhctools fetch spearmint
# optional: Stage 2 SPA 37 C transfer checkpoint
mhctools fetch spearmint-stage2
```

```python
from mhctools import SPEARMINT

predictor = SPEARMINT(
    alleles=["HLA-A*02:01", "HLA-B*07:02"],
    assay="SPA",          # "SPA", "Purified_Fluor", "Cellular_Fluor", or "Other"
    temperature_c=37.0,
)
results = predictor.predict(["GILGFVFTL", "NLVPMVATV"])
results[0].stability.value   # predicted half-life in hours

detailed = predictor.predict_detailed(["GILGFVFTL"])
detailed.table[["allele", "half_life_hours", "log1p_hours", "assay", "temperature_c"]]
```

SPEARMINT resolves full MHC class I heavy-chain sequences from the fetched
13,040-allele IMGT consensus table (`2field_hla_consensus_seqs.csv`), falling
back to `mhcseqs` for non-human class I alleles, a built-in table of canonical
HLA-A/B/C alleles, or an explicit `mhc_sequences=` / `mhc_sequence_path=`
override. Use `SPEARMINT_Stage2` (or `SPEARMINT(..., stage=2)`) for the
SPA 37 °C Stage 2 checkpoint.

## TLStab

[TLStab](#tlstab) (Fasoulis, Paliouras & Kavraki;
[KavrakiLab/TL-MHC](https://github.com/KavrakiLab/TL-MHC)) is a 10-fold
transfer-learned multilayer perceptron ensemble predicting MHC class I
peptide-complex kinetic half-life (`Kind.pMHC_stability`, `value` and `score`
in hours) from 8–15mer peptides and 34-residue NetMHCpan class I
pseudosequences.

Upstream publishes no LICENSE file (`unlicensed` tier). Passing
`--accept-license` records that you confirmed your own use is authorized:

```sh
mhctools fetch tlstab --accept-license
```

mhctools runs the exact 10-fold PyTorch MLP ensemble directly on CPU, Apple
Silicon MPS, or CUDA (including multi-GPU sharding) with vectorized BLOSUM62
encoding and zero `biopython` or `scikit-learn` runtime dependency.

```python
from mhctools import TLStab

predictor = TLStab(alleles=["HLA-A*02:01", "HLA-A*01:01"])
results = predictor.predict(["ALSKGVHFV", "GILGFVFTL"])
results[0].stability.value   # predicted complex half-life in hours

detailed = predictor.predict_detailed(["ALSKGVHFV", "GILGFVFTL"])
detailed.table[["allele", "half_life_hours", "fold_std", "n_folds"]]
```

TLStab resolves 34-residue pseudosequences from upstream's 5,327-allele table
(`updated_pseudosequences.csv`, covering human HLA-A/B/C, mouse H-2, Mamu,
BoLA, SLA, and Patr), falling back to `mhcseqs` for uncataloged IPD-MHC alleles
or explicit `pseudosequences=` overrides.

## MHCflurry

[MHCflurry](#mhcflurry) ships as a dependency of mhctools, so only its model weights need
downloading:

```sh
mhctools fetch mhcflurry
```

MHCflurry uses the modern presentation API and emits three kinds: per-allele
`pMHC_affinity`, `pMHC_presentation`, and the allele-independent
`antigen_processing` score (read it with `result.processing`).
`MHCflurry_Affinity` uses the older affinity-only API and emits
`pMHC_affinity` alone; fetch its weights with `mhctools fetch mhcflurry-affinity`.

```python
from mhctools import MHCflurry

results = MHCflurry(alleles=["HLA-A*02:01"]).predict(["SIINFEKL"])
results[0].affinity.value        # IC50, nM
results[0].processing.score      # antigen-processing score, not allele-specific
```

`presentation_allele_mode` controls how the requested alleles are interpreted:

- `"haplotype"` treats them as one sample genotype and emits one
  `pMHC_presentation` record per peptide. The `allele` field carries
  MHCflurry's `best_allele` attribution when available.
- `"per_allele"` treats each allele as a separate one-allele synthetic sample
  and emits one presentation record per peptide/allele pair.
- `"auto"` (the default) uses haplotype mode for up to six alleles and
  per-allele mode for larger panels.

With native MHCflurry predictors that support Cartesian prediction,
`predict()` and protein scans request all samples together. MHCflurry
evaluates each peptide against the union of their alleles. The single-allele
samples supply affinities and optional affinity percentiles. In haplotype
mode, MHCflurry selects the winning allele and computes the presentation
score and percentile for the full genotype.

The Cartesian and standalone affinity calculations can differ slightly
in floating-point rounding, including in the calibrated affinity ranks.
The legacy `predict_peptides()` method still uses standalone affinity
prediction. Custom predictor implementations retain separate affinity and
presentation calls.

Custom affinity backends must return one row per input pair in the
submitted order, with matching `peptide` and model `allele`. This also
applies to both wrappers’ legacy `predict_peptides()` methods. Repeated
pairs lack occurrence IDs, so mhctools rejects detectable reordering.

Presentation rows may arrive in any order. Return the zero-based
`peptide_num` and matching `peptide` for each occurrence, including
repeats with different flanks. In per-allele mode, echo each requested
`sample_name` exactly once per occurrence. Any reported flanks and
winning allele must agree with that request. Processing scores for the
same occurrence must agree across alleles. A mismatch raises `ValueError`.

Both MHCflurry wrappers require finite, positive IC50 values in nM.
`predict()` and `predict_peptides()` preserve that measurement and use
the [MHCflurry score transform](https://github.com/openvax/mhcflurry/blob/master/mhcflurry/regression_target.py).
Scores saturate at 1 below 1 nM and 0 above 50,000 nM. Presentation
and processing scores must lie in [0, 1] and reported percentiles in
[0, 100]. Invalid measurements raise `ValueError` with the peptide
and allele. Disabled affinity ranks stay absent.

MHCflurry predictions carry both the Python package and the official
model-release identity in `predictor_version`, for example
`2.2.1+release-2.2.0`. The version is captured when weights are loaded and
retained with the cached model object. `mhcflurry_composite_version()` exposes
the same rule publicly. It checks the selected directory, including environment
overrides, against the official bundle path.

The separate `software_version` and `weights_version` fields carry the
package and release. `mhcflurry_weights_sha256(path)` computes the
`weights_sha256` digest from a compact JSON list of pairs sorted by
relative path. Each pair holds the path and file SHA-256 for a
`weights*.npz` archive or `weights.csv` file. The digest is independent
of the installation directory. Loaded predictors keep their original
identity if the files on disk subsequently change.

For custom paths or injected predictors, pass `predictor_version="my-model-id"`
to `MHCflurry` or `MHCflurry_Affinity` if the predictions need a cacheable
identity. Otherwise they stay unversioned rather than being mislabeled as the
active default release. The modern prediction and DataFrame APIs retain the
version; legacy `BindingPrediction` objects keep their original unversioned
schema.

## Class1Presentation

For new workflows use `topiary.Class1Presentation` from
[Topiary 6.32 or later](https://github.com/openvax/topiary/blob/master/docs/class1.md).
The MHCTools 4.x API below remains available for existing callers.

`Class1Presentation` ranks class I candidates using MHCflurry presentation,
NetMHCpan 4.2 binding and eluted-ligand ranks, and [DeepTAP](processing.md#deeptap)
when an upstream extension fits. It accepts the same peptide and flank inputs
as [MHCflurry](#mhcflurry). Install the MHCflurry presentation weights and
licensed [NetMHCpan 4.2](#netmhcpan) executable. Flanked predictions also
need the DeepTAP runtime when an eligible precursor exists.

```python
from mhctools import Class1Presentation

model = Class1Presentation(alleles=["HLA-A*02:01", "HLA-B*07:02"])
peptides = ["SLLQHLIGL", "EVDPIGHLY"]
rows = model.predict(peptides, n_flanks=["LQCL", "KVAEL"],
                     c_flanks=["L", "R"], alt_tpm=[8.0, 0.0])
scores = [row.presentation.score for row in rows]

# Inspect the same model without RNA.
for result, evidence in model.predict_with_contributions(
        peptides, n_flanks=["LQCL", "KVAEL"], c_flanks=["L", "R"]):
    for record in evidence:
        print(result.peptide, record["precursors"], record["contributions"])
```

The example uses illustrative flanks and expression. Supply real upstream
and downstream context in sequence order. `alt_tpm` is the variant-supporting
mRNA expression in linear transcripts per million (distinct from steady-state
MS `protein_abundance` and nascent `protein_synthesis_rate`). Pass a scalar for
all inputs or one value per peptide. Zero is a measurement. Omit the
argument or use `None` for an occurrence with unknown expression. The
two models have different weights, so use one RNA setting throughout a
ranking when possible. `predict_proteins` and `predict_proteins_dataframe`
accept a scalar or a mapping from protein name to TPM.

The default allele mode follows MHCflurry. For a joint genotype, the
model takes the best BA and EL ranks independently. Different alleles
can contribute, so multi-allele joint scores have an empty `allele`.
Use `presentation_allele_mode="per_allele"` to require all terms to refer
to the same allele. The evidence records include the three contributing
alleles, raw scores, ranks, precursors and additive contributions.

Only the composite occupies `result.presentation`. Its higher-is-better
score has no calibrated percentile or probability interpretation.
`result.processing` contains the MHCflurry component. Use
[Class1Processing](processing.md#class1processingpredictor) for the independent
processing composite. The legacy `predict_peptides` API returns affinity.

```bash
mhctools --predictor class1-presentation --mhc-alleles HLA-A*02:01 \
  --sequence SLLQHLIGL EVDPIGHLY --alt-tpm 8 0
mhctools predict-table --input peptides.csv --out scores.csv \
  --alleles-column alleles --predictor class1-presentation
```

The table command reads `peptide` and the indicated allele column, plus
optional `n_flank`, `c_flank` and `alt_tpm`. Blank TPM cells select the
RNA-free score. See the [technical report](../technical-report.md#class-i-presentation-ranking)
for the formula, reference populations and evaluation limits.

## MHCPrime

[MHCPrime](https://github.com/ntranoslab/MHCPrime) scores class I presentation
for 8–14 residues and two-field HLA-A, B or C alleles. The base checkpoint
uses no flanks. Its raw score can be negative. MHCTools reports the global
percentile rank as 100 minus the upstream percentile so lower ranks are
better. [PRIME](immunogenicity.md#prime) is a separate immunogenicity predictor.

Install the [runtime and weights](../artifacts.md) before prediction.

```python
from mhctools import MHCPrime

model = MHCPrime("HLA-A*02:01")
rows = model.predict_dataframe(["AAGIGILTV", "SLLMWITQC"])
```

## HLAIIPred

[HLAIIPred](https://github.com/pfizer-opensource/HLAIIPred) returns the
mean presentation probability from its two released models. The wrapper
scores one peptide and one HLA molecule at a time within each batch. An
allele list produces separate scores for each molecule. The upstream
runtime accepts 8–30 residues. The published training data cover 8–26.

Both class II wrappers accept two-field HLA names. A DR beta chain alone
uses DRA*01:01. For DP and DQ provide both chains. Unknown chains and
unsupported peptides raise errors. Use `predict_pairs` for aligned inputs.

```python
from mhctools import HLAIIPred

model = HLAIIPred(["HLA-DRB1*01:01", "HLA-DQA1*05:01/DQB1*02:01"])
rows = model.predict_pairs_dataframe(["PVSKMRMATPLLMQA", "MRMATPLLMQALPMG"], model.alleles)
```

## PREpiBind

[PREpiBind](https://huggingface.co/daylight-00/prepibind) uses the released
research heads, full HLA embedding store and on-demand ESMC peptide encoding
on CPU. MHCTools accepts the 15-residue inputs used in the released datasets.
Choose the mode by the experimental endpoint.

| Python mode | CLI name | Score |
|---|---|---|
| `qualitative` (default) | `prepibind` | Qualitative binding classifier |
| `ms` | `prepibind-ms` | Mass spectrometry presentation classifier |
| `ic50_500` | `prepibind-ic50-500` | Binding below 500 nM |
| `ic50_1000` | `prepibind-ic50-1000` | Binding below 1,000 nM |

Each mode returns a dimensionless score. The classifiers provide no
continuous IC50 estimate. See the [technical report](../technical-report.md)
for checkpoint selection and the limits of comparisons to published results.

```python
from mhctools import PREpiBind

model = PREpiBind("HLA-DRB1*01:01", mode="ms")
rows = model.predict_dataframe(["PVSKMRMATPLLMQA", "MRMATPLLMQALPMG"])
```

## BigMHC

[BigMHC](#bigmhc) wraps two class I models behind one constructor: `BigMHC_EL`
(eluted-ligand `pMHC_presentation`) and `BigMHC_IM` (`immunogenicity`). The
generic `BigMHC(alleles, mode="el" | "im")` selects between them. Models load
on the first `predict()` call and stay in memory.

```python
from mhctools import BigMHC_EL, BigMHC_IM

presentation = BigMHC_EL(alleles=["HLA-A*02:01"]).predict(["SIINFEKL"])
presentation[0].presentation.score

immunogenicity = BigMHC_IM(alleles=["HLA-A*02:01"]).predict(["SIINFEKL"])
immunogenicity[0].immunogenicity.score
```

```sh
mhctools fetch bigmhc --accept-license        # academic license; review it first
```

Set `BIGMHC_DIR` (or pass `bigmhc_path=`) to use your own clone. PyTorch is
required; `device="cpu"` is the default. Read the
[immunogenicity caveats](immunogenicity.md#read-this-before-trusting-a-score)
before using `BigMHC_IM` to rank neoepitopes.

## CapHLA

[CapHLA](#caphla) is a 2025 MIT-licensed PyTorch model family ([Chang & Wu, *Briefings
in Bioinformatics*](https://doi.org/10.1093/bib/bbae595)) covering human and
mouse MHC class I and II, with peptides from 7–25 residues.

The default wrapper emits both outputs for every peptide/allele pair: the EL
`presentation_score` as `pMHC_presentation`, and the BA normalized score as
`pMHC_affinity`. For EL, mhctools populates per-allele GRCh38 reference-proteome
`percentile_rank` (`0..100`, lower is stronger; pass `rank_calibrator=False` to
opt out). For BA, mhctools inverts CapHLA's training transform to provide
predicted IC50 nM in `value` and leaves `percentile_rank` unset. `CapHLA_EL`
and `CapHLA_BA` load only the five-fold ensemble they need.

```sh
pip install mhctools
mhctools fetch caphla
```

```python
from mhctools import CapHLA

predictor = CapHLA(alleles=[
    "HLA-A*02:01",
    "HLA-DPA1*01:03-DPB1*04:01",
])
results = predictor.predict(["GILGFVFTL", "GELIGTLNAAKVPAD"])
results[0].presentation.score
results[0].affinity.score
results[0].affinity.value       # predicted IC50, nM

# Explicit pairs preserve order and duplicates without a cross product.
paired = predictor.predict_pairs([
    ("GILGFVFTL", "HLA-A*02:01"),
    ("GELIGTLNAAKVPAD", "HLA-DPA1*01:03-DPB1*04:01"),
])
```

The wrapper loads the pinned upstream model definitions and weights unchanged,
batches inference deterministically in-process, and preserves canonical
mhcgnomes allele identity in its outputs.

[CapHLA](#caphla)'s performance numbers are author-reported. Treat it as a complementary
research predictor, not a default and not an independent validation.

## DeepMHCIIpro

[DeepMHCIIpro](#deepmhciipro) ([ZhuLab-Fudan/DeepMHCIIpro](https://github.com/ZhuLab-Fudan/DeepMHCIIpro),
v1.0.2) is the pretrained successor to DeepMHCII (You et al., *Bioinformatics*
2022; the original `yourh/DeepMHCII` repository publishes training code without
weights). It runs 25-model interaction-convolution and attention-MIL ensembles
for 9-21mer MHC class II peptides across 11,053 human (HLA-DR, HLA-DP, HLA-DQ),
mouse (including `H2-IAb` and NOD `H2-IAg7`), bovine, and other class II
alleles.

- `DeepMHCIIpro` (`mode="both"`, CLI `deepmhciipro`) emits both
  `pMHC_presentation` (EL) and `pMHC_affinity` (BA, with predicted IC50 in nM)
  from one run, using upstream's per-allele calibrated `%Rank` thresholds.
- `DeepMHCIIpro_EL` (`deepmhciipro-el`), `DeepMHCIIpro_BA` (`deepmhciipro-ba`),
  and `DeepMHCIIpro_Epi` (`deepmhciipro-epi`, emitting CD4+ T-cell
  `immunogenicity`) select a single output mode.
- When `n_flanks` or `c_flanks` are provided (or during `predict_proteins()`),
  the wrapper automatically selects the flank-aware `PMC-Context` ensemble using
  3-residue N- and C-terminal flanks; unflanked calls use `PMC`. Pass
  `use_context=False` to disable flanks or `reverse=False` to disable reverse
  binding orientation.
- `predict_detailed()` returns the native EL/BA/Epi scores, calibrated ranks,
  predicted 9-mer `binding_core`, `core_start`, and `reverse_binding` flag.

DeepMHCIIpro's Zenodo archive (record 22004639) is distributed under
GPL-3.0-or-later. mhctools vendors none of it and runs the fetched upstream
package out of process in an isolated Python subprocess (`DEEPMHCIIPRO_PYTHON`
overrides the interpreter; `DEEPMHCIIPRO_HOME` overrides the unpacked package
or `.whl` path).

```sh
mhctools fetch deepmhciipro
```

```python
from mhctools import DeepMHCIIpro

predictor = DeepMHCIIpro(alleles=["HLA-DRB1*01:01", "HLA-DPA1*01:03-DPB1*04:01"])
results = predictor.predict(["PKYVKQNTLKLAT", "GELIGTLNAAKVPAD"])
results[0].presentation.score
results[0].presentation.percentile_rank
results[0].affinity.value

detailed = predictor.predict_detailed(
    ["PKYVKQNTLKLAT"], n_flanks=["CPK"], c_flanks=["GMR"],
)
detailed.table[["allele", "el_score", "el_rank", "ba_ic50_nm", "binding_core", "reverse_binding"]]
```

## Graph-pMHC

[Graph-pMHC](#graph-pmhc) (Thrift et al., *Briefings in Bioinformatics* 2024;
[Genentech/gpmhc](https://github.com/Genentech/gpmhc)) is a flank-aware,
structure-informed AttentiveFP graph neural network predicting human HLA class
II (`HLA-DR`, `HLA-DP`, `HLA-DQ`) antigen presentation and 9-mer binding cores
using AlphaFold2-multimer contact adjacency graphs.

Upstream requires legacy DGL 1.1, fastai, and CUDA-only execution. mhctools
runs the standard AttentiveFP forward pass directly in PyTorch with no DGL or
fastai dependency, supporting CPU, Apple Silicon MPS, and CUDA inference from
the fetched 9.7 MB upstream snapshot (`model_final.pth`, `json_input.json`, and
`mhc_seq_df.csv`).

Graph-pMHC is distributed under Genentech's Non-Commercial Software License
Version 1.0 (`academic` tier). Review the upstream license before fetching:

```sh
mhctools fetch graph-pmhc --accept-license
```

```python
from mhctools import GraphPMHC

predictor = GraphPMHC(
    alleles=["HLA-DRB1*01:01", "HLA-DPA1*01:03-DPB1*04:01"],
    device="cpu",   # or "mps" / "cuda"
)
results = predictor.predict(
    ["PKYVKQNTLKLAT", "GELIGTLNAAKVPAD"],
    n_flanks=["GACPK", "KLEAA"],
    c_flanks=["GMRNV", "SLKGP"],
)
results[0].presentation.score  # sigmoid presentation probability in (0, 1)

detailed = predictor.predict_detailed(["PKYVKQNTLKLAT"])
detailed.table[["allele", "logit", "probability", "binding_core", "core_start"]]
```

`predict_proteins()` automatically extracts 5-residue N- and C-terminal flanks.
Note that upstream encodes omitted flanks as `"$"`, which represents a protein
N- or C-terminus in Graph-pMHC's training data and shifts logits upward; pass
real flanking sequences (or use `predict_proteins()`) for internal peptides.
Pass a per-allele `RankCalibrator` via `rank_calibrator=` to populate
`Prediction.percentile_rank`.

## AEGIS

[AEGIS](#aegis) (Hartout et al., *Bioinformatics* 2023;
[Novartis/AEGIS](https://github.com/Novartis/AEGIS)) is a 4-layer Transformer
encoder predicting MHC class II eluted-ligand presentation for human
HLA-DR/DP/DQ and NOD mouse `H2-IAg7`.

Upstream code is BSD-3-Clause and pretrained checkpoints are released on
[Zenodo record 8210867](https://zenodo.org/records/8210867) under CC-BY-4.0.
mhctools runs the exact 4-layer PyTorch `TransformerEncoder` forward pass
directly on CPU, Apple Silicon MPS, or CUDA with no PyTorch Lightning or Hydra
dependency, loading checkpoints with `torch.load(..., weights_only=True)`.

```sh
mhctools fetch aegis
```

```python
from mhctools import AEGIS

predictor = AEGIS(
    alleles=["HLA-DRB1*01:01", "H2-IAg7"],
    variant="iedb_nod",  # "iedb_nod" (human + NOD mouse), "iedb", or "nod"
    device="cpu",        # or "mps" / "cuda"
)
results = predictor.predict(["PKYVKQNTLKLAT", "SHLVEALYLVCGERG"])
results[0].presentation.score  # ensemble mean presentation probability in (0, 1)

detailed = predictor.predict_detailed(["PKYVKQNTLKLAT"])
detailed.table[["allele", "probability", "seed_std", "variant", "n_seeds"]]
```

AEGIS resolves 34-residue NetMHCIIpan pocket pseudosequences via `mhcseqs` when
installed, falling back to a built-in table of canonical human HLA-DR/DP/DQ and
mouse H-2 class II alleles (including `H2-IAg7`) or an explicit
`pseudosequences=` / `pseudosequence_path=` mapping.

## HLApollo

[HLApollo](#hlapollo) (Thrift et al., *Nature Machine Intelligence* 2024; Genentech) is a
flank-aware pan-allelic Transformer ensemble predicting human HLA class I
antigen presentation for 8-12mer peptides with 10-residue N- and C-terminal
flanking sequences.

HLApollo is distributed as a compiled Linux x86_64 binary (`HLA-Apollo`) and
official `Dockerfile` under Genentech's non-commercial academic license, so
mhctools does not bundle or redistribute upstream binaries or weights. Install
the official binary from [Genentech/HLApollo](https://github.com/Genentech/HLApollo)
and point `HLAPOLLO_PATH` (or `program_name=`) at it, or build the official
Docker image and pass `backend="docker"` (`docker_image="hla-apollo"`;
`--platform linux/amd64` is added automatically on ARM64 hosts):

```python
from mhctools import HLApollo

predictor = HLApollo(
    alleles=["HLA-A*02:01", "HLA-B*27:05"],
    program_name="/path/to/HLA-Apollo",  # or backend="docker", docker_image="hla-apollo"
    process_limit=4,                     # shards large batches across single-core workers
)

results = predictor.predict(
    ["GILGFVFTL"],
    n_flanks=["KGILG"],    # left-padded with '*' to 10 aa ("*****KGILG")
    c_flanks=["TVPSER"],   # right-padded with '*' to 10 aa ("TVPSER****")
)
results[0].presentation.score            # mhc_pred_0 presentation logit (higher = stronger)
results[0].presentation.percentile_rank  # mhc_pred_0_rank (global pan-allele rank on [0, 100])

# Protein scanning automatically extracts 10-aa N- and C-terminal flanks.
by_protein = predictor.predict_proteins({"M1": "SLLTEVETYVLSIIPSGPLKAEIAQRLEDVFAGKNTDLEVLMEWLKTRPILSPLTKGILGFVFTLTVPSERGLQRRRFVQNALNGNGDPNNMDKAVKLYRKLKREITFHGAKEISLSYSAGALASCMGLIYNRMGAVTTEVAFGLVCATCEQIADSQHRSHRQMVTTTNPLIRHENRMVLASTTAKAMEQMAGSSEQAAEAMEVASQARQMVQAMRTIGTHPSSSAGLKNDLLENLQAYQKRMGVQMQRFK"})

# Detailed output retains upstream mhc_pred_0_rank and train_allele metadata.
detailed = predictor.predict_detailed(["GILGFVFTL"], n_flanks=["KGILG"], c_flanks=["TVPSER"])
detailed.table[["allele", "peptide", "mhc_pred_0", "mhc_pred_0_rank", "train_allele"]]
```

**Important calibration note**: upstream `mhc_pred_0_rank` is a **global
pan-allele** rank on `[0, 100]`, not a per-allele rank, so median random-peptide
ranks shift substantially across alleles (for example, ~12% for `HLA-C*07:01`
vs. ~97% for `HLA-B*27:02`). For cross-allele ranking, pass a per-allele
`RankCalibrator` built with `calibrate_predictor_ranks()` via `rank_calibrator=`
(or `rank_calibrator=False` to leave `Prediction.percentile_rank` unset).

**Throughput and chunking note**: upstream `Genentech/HLApollo` distributes
only a compiled CPU-only Linux x86_64 Nuitka binary without standalone `.onnx`
graphs, and Section 7(ii) of Genentech's Academic Software License Agreement
prohibits extracting or reverse-engineering its weights for `onnxruntime-gpu`.
Each binary launch incurs ~15 s of Nuitka self-extraction and ONNX startup, so
`HLApollo` defaults to `chunk_size="auto"` (running batches `<= 2,000` rows in
one worker and scaling shards up to `10,000–25,000` rows on proteome-scale runs
across `num_workers="auto"` CPU processes).

## MixMHCpred

[MixMHCpred](#mixmhcpred) 3.0 predicts class-I presentation for peptides of length 8-14.
Version 3.0 adds pan-allele inference, MHC-I sequence alignment and
sequence-driven prediction, and optional binding-motif/peptide-length plots.

mhctools exposes all per-allele scores and percentile ranks through the
canonical prediction API. `predict_detailed` additionally retains MixMHCpred's
raw `Score_bestAllele`, `BestAllele`, and `%Rank_bestAllele` columns plus each
allele's closest training allele, sequence distance, and pan-allele status.

MixMHCpred 3.0 is licensed for academic, non-commercial research and prohibits
redistribution without written permission, so its roughly 200 MB of code,
models, and reference data are not included in mhctools. Review the
[upstream license and installation guide](https://github.com/GfellerLab/MixMHCpred)
before downloading the official tagged release:

```sh
git clone --branch v3.0 --depth 1 \
    https://github.com/GfellerLab/MixMHCpred.git
chmod +x MixMHCpred/MixMHCpred
export MIXMHCPRED_PATH="$PWD/MixMHCpred"
pip install mhctools
python3.11 -m venv .mixmhcpred-venv
.mixmhcpred-venv/bin/python -m pip install numpy 'pandas>=2,<3' scipy logomaker matplotlib
export MIXMHCPRED_PYTHON="$PWD/.mixmhcpred-venv/bin/python"
```

The mhctools host requires Python 3.11+ and pandas 3.
MixMHCpred 3.0 still uses pandas APIs removed in pandas 3, so its interpreter
needs pandas below 3. Sequence alignment additionally needs `mafft` on PATH.
The `mixmhcpred` extra was removed in mhctools 4.4.0. Replace
`pip install 'mhctools[mixmhcpred]'` with the isolated setup above so that
MixMHCpred's pandas requirement is installed in its own environment.

`MixMHCpred(python_executable="/path/to/venv/bin/python")` overrides
`MIXMHCPRED_PYTHON`. The CLI equivalent is `--mixmhcpred-python`.
An explicit interpreter is checked for dependencies before inference;
missing, incompatible or broken runtimes raise with setup guidance. Child
Python imports exclude host `PYTHONPATH`, `PYTHONHOME` and user-site packages.
With no configured interpreter, existing upstream or user launchers retain
control of their runtime.

```python
from mhctools import MixMHCpred

predictor = MixMHCpred(
    alleles=["HLA-A*02:01", "HLA-A*01:02"],  # A*01:02 uses v3 pan inference
)

# Canonical mhctools output: one pMHC_presentation Prediction per allele.
results = predictor.predict(["SIINFEKL"])
results[0].presentation.score

# Complete native output and v3 quality/provenance metadata.
detailed = predictor.predict_detailed(["SIINFEKL"])
detailed.table[["Score_bestAllele", "BestAllele", "%Rank_bestAllele"]]
detailed.allele_info[1].closest_training_allele
detailed.allele_info[1].distance
detailed.allele_info[1].pan_allele
detailed.runtime_info  # upstream, host and selected backend versions

# Retain Binding_predictions.txt, PWM/PLD files and images, and the HTML view.
motifs = predictor.predict_detailed(
    ["SIINFEKL"], output_dir="mixmhcpred-output", output_motifs=True)
motifs.artifacts.files

# Align novel MHC-I sequences, then optionally predict and render their motifs.
sequence_result = predictor.predict_allele_sequences(
    "unaligned-mhc-i.fasta",
    peptides=["SIINFEKL"],
    output_dir="mixmhcpred-sequence-output",
    output_motifs=True,
)
sequence_result.aligned_sequences
sequence_result.table
sequence_result.allele_info[0].closest_database_allele
sequence_result.artifacts.files
```

Both artifact APIs require a new output path: the wrapper refuses an existing
path because [MixMHCpred](#mixmhcpred) itself deletes and recreates its output directory.
`exclude_peptides_with_cysteine=True` is implemented by mhctools before the
external call, including under v3.0 where the legacy `-c` option was removed.
Runtime diagnostics report the actual selected backend interpreter and
Python/pandas/dependency versions separately from the host. An inherited
launcher's interpreter is marked unverified. Prediction versions remain
MixMHCpred's upstream version; isolation does not change model scores.

## MixMHC2pred

[MixMHC2pred](#mixmhc2pred) is a pan-allele class-II presentation predictor and a strong
complement to [NetMHCIIpan](#netmhciipan). The two were independently co-best in the
*Frontiers in Immunology* 2024 class-II benchmark.

It emits one `pMHC_presentation` prediction per (peptide, allele): `score` is
the raw MixMHC2pred score (higher = better) and `percentile_rank` is its %Rank
(lower = better).

It is academic / non-commercial licensed, so mhctools shells out to an install
you provide. Download a release, not a bare clone: the release ships the
`PWMdef/` allele definitions. Alleles may be given in the usual spellings
(`HLA-DRB1*15:01`) or in MixMHC2pred's own (`DRB1_15_01`,
`DQA1_01_02__DQB1_06_02`).

```python
from mhctools import MixMHC2pred

predictor = MixMHC2pred(
    alleles=["HLA-DRB1*15:01", "HLA-DQA1*01:02-DQB1*06:02"],
    program_name="/path/to/MixMHC2pred_unix")   # MixMHC2pred on macOS
results = predictor.predict(["GELIGTLNAAKVPAD"])   # class-II length peptides
results[0].presentation.score
```

## SMM and SMM-PMBEC

The [SMM](#smm-and-smm-pmbec) and [SMM-PMBEC](#smm-and-smm-pmbec) wrappers run IEDB's official matrix methods locally and
emit class I `pMHC_affinity` as IC50 in nM. Unsupported allele and length
pairs fail explicitly.

```python
from mhctools import SMM

results = SMM(alleles=["HLA-A*02:01"]).predict(["SIINFEKL"])
results[0].affinity.value
```

The launcher is found through `program_name=`, then `IEDB_MHCI_EXECUTABLE`,
then `iedb-mhci` on `PATH`. To install the pinned IEDB subset, see
[SMM and SMM-PMBEC setup](../backends.md#local-smm-and-smm-pmbec).

## RandomBindingPredictor

A built-in predictor that returns random class I affinities. It needs no
install and exists as a null baseline for evaluations and for testing code
that consumes predictions. Its synthetic results identify the method as
`random` and use the mhctools package version as `predictor_version`.
Never use its output as a biological prediction.

```python
from mhctools import RandomBindingPredictor

results = RandomBindingPredictor(alleles=["HLA-A*02:01"]).predict(["SIINFEKL"])
```

## Compatibility names for the old IEDB predictors

Every predictor runs locally. The historical Python names
`IedbNetMHCpan`, `IedbNetMHCcons`, `IedbNetMHCIIpan`, `IedbSMM`, and
`IedbSMM_PMBEC` (and their `*-iedb` CLI names) remain as local compatibility
wrappers. They require installed [NetMHCpan](#netmhcpan) 4.1 BA, [NetMHCcons](#netmhccons), [NetMHCIIpan](#netmhciipan)
4.3 BA, [SMM](#smm-and-smm-pmbec), or [SMM-PMBEC](#smm-and-smm-pmbec) respectively.

A few differences are worth knowing before you rely on them:

- The class-II alias now uses 4.3 rather than the hosted service's 4.1 default.
  Local versions and percentile calibration can produce different values.
- `IedbNetMHCpan` defaults to 8–12 residues matching `NetMHCpan41_BA`; the
  legacy allele-specific compatibility names (`IedbNetMHCcons`, `IedbSMM`,
  `IedbSMM_PMBEC`) keep their 8–11 residue default windows.
- `IedbNetMHCpan` emits affinity only, while `NetMHCpan41_BA.predict()` can emit
  both affinity and presentation.
- Affinity is still IC50 in nM.

Prefer the explicit local predictor names when you are recording model
provenance. The full list of renamed and removed spellings is in the
[migration guide](../migration.md).

There is no HTTP fallback. The HTTP-only `url`, `request_timeout`, and
`raise_on_error` constructor arguments and the CLI `--do-not-raise-on-error`
option have been removed. Missing installations and unsupported inputs raise
errors, so predictions are never silently dropped by an IEDB error policy. For
the standalone matrix methods, use the CLI names `smm` and `smm-pmbec`.
