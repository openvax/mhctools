# MHC binding and presentation predictors

Class I and class II predictors of peptide-MHC binding affinity
(`pMHC_affinity`, IC50 in nM), eluted-ligand presentation (`pMHC_presentation`),
and complex stability (`pMHC_stability`, half-life in hours).

All predictors here take peptides and MHC alleles. Alleles can be written in
any spelling [mhcgnomes](../alleles.md) parses (such as `HLA-A*02:01` or
`HLA-DPA1*01:03/DPB1*04:01`). DTU tools (NetMHCpan, NetMHCIIpan, NetMHC,
NetMHCcons, NetMHCstabpan) use your own licensed installation; see
[installing DTU archives](../artifacts.md#install-a-licensed-dtu-archive) and
[licensing](../licensing.md).

| Category | Predictors |
|---|---|
| **Class I binding & presentation** | [MHCflurry](#mhcflurry), [NetMHCpan](#netmhcpan), [MixMHCpred](#mixmhcpred), [BigMHC](#bigmhc), [CapHLA](#caphla), [HLApollo](#hlapollo), [MHCPrime](#mhcprime), [SMM / SMM-PMBEC](#smm-and-smm-pmbec) |
| **Class II binding & presentation** | [NetMHCIIpan](#netmhciipan), [MixMHC2pred](#mixmhc2pred), [DeepMHCIIpro](#deepmhciipro), [Graph-pMHC](#graph-pmhc), [AEGIS](#aegis), [HLAIIPred](#hlaiipred), [PREpiBind](#prepibind) |
| **pMHC complex stability** | [SPEARMINT](#spearmint), [TLStab](#tlstab), [NetMHCstabpan](#netmhcstabpan) |
| **Advanced & legacy** | [Advanced NetMHC options](#advanced-netmhc-options), [Legacy and baseline predictors](#legacy-and-baseline-predictors) |

## MHCflurry

MHCflurry is open source (Apache-2.0) and installed with mhctools; only its
weights need downloading:

```sh
mhctools fetch mhcflurry
```

`MHCflurry` emits three kinds in one call: per-allele `pMHC_affinity` (IC50 in
nM), `pMHC_presentation`, and allele-independent `antigen_processing`.
`MHCflurry_Affinity` runs the older affinity-only model (`mhctools fetch mhcflurry-affinity`).

```python
from mhctools import MHCflurry

predictor = MHCflurry(alleles=["HLA-A*02:01", "HLA-B*07:02"])
results = predictor.predict(["SIINFEKL", "GILGFVFTL"])

results[0].affinity.value        # predicted IC50 in nM
results[0].presentation.score    # presentation probability in [0, 1]
results[0].processing.score      # antigen-processing score (allele-independent)
```

`presentation_allele_mode` controls how multiple alleles are scored for
`pMHC_presentation`:

- `"haplotype"`: treats the allele list as one patient genotype and emits one
  presentation prediction per peptide (`allele` carries the winning allele).
- `"per_allele"`: scores each allele independently and emits one presentation
  prediction per `(peptide, allele)` pair.
- `"auto"` (default): uses `"haplotype"` for up to 6 alleles and `"per_allele"`
  for larger panels.

Predictions record both software and model-release provenance in
`software_version`, `weights_version`, `weights_sha256`, and combined
`predictor_version` (for example `2.2.1+release-2.2.0`). For custom model
directories, pass `predictor_version="my-model-id"` if you need a cacheable
version string.

## NetMHCpan

`NetMHCpan(...)` auto-detects the installed version on `PATH` or in managed DTU
installations. Use a versioned class to pin the major/minor release in code:
`NetMHCpan42`, `NetMHCpan41`, `NetMHCpan4`, `NetMHCpan3`, `NetMHCpan28` (and
`_BA` / `_EL` variants for single-measurement calls).

NetMHCpan 4.1 and 4.2 emit both `pMHC_affinity` and `pMHC_presentation` from
a single run. Default protein scan lengths are 8-12 residues.

```python
from mhctools import NetMHCpan42

predictor = NetMHCpan42(alleles=["HLA-A*02:01"])
results = predictor.predict(["SIINFEKL", "GILGFVFTL"])

results[0].affinity.value                 # predicted IC50 in nM
results[0].presentation.percentile_rank   # %Rank_EL (0-100, lower is stronger)
```

Pass `default_peptide_lengths=[9]` or `predict_proteins(seqs, peptide_lengths=[9])`
to change scan lengths, and `process_limit`, `max_peptides_per_file`, or
`max_alleles_per_command` to tune parallel batching. For flanking context,
streaming large jobs, or comparing patch builds (such as 4.2c vs 4.2f), see
[advanced NetMHC options](#advanced-netmhc-options).

## MixMHCpred

MixMHCpred 3.0 predicts class I presentation (`pMHC_presentation`, 8-14
residues) with pan-allele inference, sequence-driven prediction, and optional
motif/length plots. It is academic/non-commercial and requires a local release
plus a Python environment with pandas 2.x (while mhctools runs on pandas 3.x):

```sh
git clone --branch v3.0 --depth 1 https://github.com/GfellerLab/MixMHCpred.git
chmod +x MixMHCpred/MixMHCpred
export MIXMHCPRED_PATH="$PWD/MixMHCpred"

python3.11 -m venv .mixmhcpred-venv
.mixmhcpred-venv/bin/python -m pip install numpy 'pandas>=2,<3' scipy logomaker matplotlib
export MIXMHCPRED_PYTHON="$PWD/.mixmhcpred-venv/bin/python"
```

In Python, pass `python_executable=` to override
`MIXMHCPRED_PYTHON`. Sequence alignment (`predict_allele_sequences()`) also
requires `mafft` on `PATH`.

```python
from mhctools import MixMHCpred

predictor = MixMHCpred(alleles=["HLA-A*02:01", "HLA-A*01:02"])
results = predictor.predict(["SIINFEKL"])
results[0].presentation.score

# Full native columns, closest training allele, and optional motif artifacts
detailed = predictor.predict_detailed(["SIINFEKL"])
detailed.table[["Score_bestAllele", "BestAllele", "%Rank_bestAllele"]]
detailed.allele_info[1].closest_training_allele

# Save motifs/HTML to a new (non-existent) directory
motifs = predictor.predict_detailed(
    ["SIINFEKL"], output_dir="mixmhcpred-output", output_motifs=True
)
```

`predict_allele_sequences(fasta_path, peptides=..., output_dir=...)` aligns
novel MHC-I sequences and runs sequence-driven scoring. Both artifact APIs
require a fresh `output_dir` because MixMHCpred recreates the target folder.
`exclude_peptides_with_cysteine=True` is handled by mhctools before launch.

## BigMHC

BigMHC provides two PyTorch class I models under an academic/non-commercial
license: `BigMHC_EL` (`pMHC_presentation`) and `BigMHC_IM` (`immunogenicity`).
`BigMHC(alleles, mode="el" | "im")` selects between them.

```sh
mhctools fetch bigmhc --accept-license
```

```python
from mhctools import BigMHC_EL, BigMHC_IM

el = BigMHC_EL(alleles=["HLA-A*02:01"]).predict(["SIINFEKL"])
el[0].presentation.score

im = BigMHC_IM(alleles=["HLA-A*02:01"]).predict(["SIINFEKL"])
im[0].immunogenicity.score
```

Set `BIGMHC_DIR` (or `bigmhc_path=`) to point at an existing clone. Read the
[immunogenicity caveats](immunogenicity.md#read-this-before-trusting-a-score)
before ranking neoepitopes with `BigMHC_IM`.

## CapHLA

CapHLA ([Chang & Wu 2025](https://doi.org/10.1093/bib/bbae595)) is an
MIT-licensed PyTorch model covering human and mouse class I and II peptides
(7-25 residues). `CapHLA` emits both `pMHC_presentation` (with bundled GRCh38
per-allele `%Rank` calibration; pass `rank_calibrator=False` to disable) and
`pMHC_affinity` (IC50 in nM); `CapHLA_EL` and `CapHLA_BA` load one ensemble.

```sh
mhctools fetch caphla
```

```python
from mhctools import CapHLA

predictor = CapHLA(alleles=["HLA-A*02:01", "HLA-DPA1*01:03-DPB1*04:01"])
results = predictor.predict(["GILGFVFTL", "GELIGTLNAAKVPAD"])
results[0].presentation.score
results[0].affinity.value   # predicted IC50 in nM

# Score explicit pairs without taking a cross product
paired = predictor.predict_pairs([
    ("GILGFVFTL", "HLA-A*02:01"),
    ("GELIGTLNAAKVPAD", "HLA-DPA1*01:03-DPB1*04:01"),
])
```

CapHLA's published metrics are author-reported; treat it as a complementary
predictor rather than an independent validation benchmark.

## HLApollo

HLApollo (Thrift et al., *Nature Machine Intelligence* 2024) is a flank-aware
pan-allelic Transformer ensemble for human HLA class I presentation (8-12mers
with 10-residue N- and C-terminal flanks).

Genentech distributes HLApollo as a compiled Linux x86_64 binary (`HLA-Apollo`)
and official Dockerfile under a non-commercial academic license. Install it
from [Genentech/HLApollo](https://github.com/Genentech/HLApollo) and pass
`HLAPOLLO_PATH` / `program_name=`, or run via Docker (`backend="docker"`,
`docker_image="hla-apollo"`):

```python
from mhctools import HLApollo

predictor = HLApollo(
    alleles=["HLA-A*02:01", "HLA-B*27:05"],
    program_name="/path/to/HLA-Apollo",  # or backend="docker", docker_image="hla-apollo"
    process_limit=4,
)
results = predictor.predict(["GILGFVFTL"], n_flanks=["KGILG"], c_flanks=["TVPSER"])
results[0].presentation.score            # presentation logit
results[0].presentation.percentile_rank  # global pan-allele rank on [0, 100]

detailed = predictor.predict_detailed(["GILGFVFTL"], n_flanks=["KGILG"], c_flanks=["TVPSER"])
detailed.table[["allele", "peptide", "mhc_pred_0", "mhc_pred_0_rank", "train_allele"]]
```

`predict_proteins()` extracts 10-aa flanks automatically. Note that upstream
`mhc_pred_0_rank` is a **global pan-allele** rank rather than a per-allele
rank; pass a per-allele `RankCalibrator` via `rank_calibrator=` for
cross-allele comparisons. Because each binary launch incurs ~15 s of Nuitka
startup overhead, `HLApollo` defaults to `chunk_size="auto"`.

## MHCPrime

[MHCPrime](https://github.com/ntranoslab/MHCPrime) scores human class I
presentation (8-14 residues, two-field HLA-A/B/C alleles, no flanks). mhctools
reports global percentile rank as `100 - upstream_percentile` so lower is
stronger. ([PRIME](immunogenicity.md#prime) is a separate immunogenicity model.)

```sh
pip install 'mhctools[mhcprime]'
mhctools fetch mhcprime --runtime
```

```python
from mhctools import MHCPrime

model = MHCPrime("HLA-A*02:01")
df = model.predict_dataframe(["AAGIGILTV", "SLLMWITQC"])
```

## SMM and SMM-PMBEC

`SMM` and `SMMPMBEC` run IEDB's local class I binding-affinity matrices
(`pMHC_affinity`, IC50 in nM). Unsupported allele/length pairs raise an error.

```python
from mhctools import SMM

results = SMM(alleles=["HLA-A*02:01"]).predict(["SIINFEKL"])
results[0].affinity.value
```

mhctools looks for `program_name=`, then `IEDB_MHCI_EXECUTABLE`, then
`iedb-mhci` on `PATH`. See [local SMM setup](../backends.md#local-smm-and-smm-pmbec).

## NetMHCIIpan

`NetMHCIIpan(...)` auto-detects the installed version (`NetMHCIIpan43`,
`NetMHCIIpan4`, or `NetMHCIIpan3`). Default `NetMHCIIpan43` / `_EL` runs
emit `pMHC_presentation`; `NetMHCIIpan43_BA` (or `mode="binding_affinity"`)
passes `-BA` and emits both `pMHC_affinity` and `pMHC_presentation`.

```python
from mhctools import NetMHCIIpan

predictor = NetMHCIIpan(alleles=["HLA-DRB1*15:01", "HLA-DPA1*01:03-DPB1*04:01"])
results = predictor.predict(["GELIGTLNAAKVPAD"])
results[0].presentation.score
```

Default scan lengths are 15-20 residues. Write DP and DQ alleles as alpha-beta
pairs (`HLA-DPA1*01:03/DPB1*04:01`); see [allele names](../alleles.md). For
4.3 flanking context, streaming, and patch selection, see
[advanced NetMHC options](#advanced-netmhc-options).

## MixMHC2pred

MixMHC2pred is a pan-allele class II presentation predictor
(`pMHC_presentation`, academic/non-commercial) and a strong complement to
NetMHCIIpan. Download an official release (which includes `PWMdef/`, not a bare
git clone) and pass its executable path:

```python
from mhctools import MixMHC2pred

predictor = MixMHC2pred(
    alleles=["HLA-DRB1*15:01", "HLA-DQA1*01:02-DQB1*06:02"],
    program_name="/path/to/MixMHC2pred_unix",  # MixMHC2pred on macOS
)
results = predictor.predict(["GELIGTLNAAKVPAD"])
results[0].presentation.score
```

`predict_proteins()` scans 15-residue windows by default and supplies up to
three residues on either side. For individual peptides, pass `n_flanks` and
`c_flanks` to use [native context](https://github.com/GfellerLab/MixMHC2pred#required-arguments).
The wrapper keeps the three nearest residues on each side and pads short
flanks with `-` at protein ends. Use `""` at a boundary and `X` for an
unknown residue. Omit both arguments for `--no_context`.

## DeepMHCIIpro

[DeepMHCIIpro](https://github.com/ZhuLab-Fudan/DeepMHCIIpro) (v1.0.2, GPL-3.0)
is a 25-model class II ensemble covering 9-21mers across 11,053 human, mouse
(`H2-IAb`, `H2-IAg7`), bovine, and other class II alleles. It runs out of
process in an isolated Python subprocess (`DEEPMHCIIPRO_PYTHON` /
`DEEPMHCIIPRO_HOME`).

- `DeepMHCIIpro` emits both `pMHC_presentation` (EL) and `pMHC_affinity` (BA)
  with upstream `%Rank` calibration.
- `DeepMHCIIpro_EL`, `DeepMHCIIpro_BA`, and `DeepMHCIIpro_Epi` (CD4+
  `immunogenicity`) select single outputs.
- Supplying `n_flanks`/`c_flanks` (or calling `predict_proteins()`) enables
  the 3-aa flank `PMC-Context` ensemble automatically (`use_context=False`
  disables flanks; `reverse=False` disables reverse binding orientation).

```sh
mhctools fetch deepmhciipro
```

```python
from mhctools import DeepMHCIIpro

predictor = DeepMHCIIpro(alleles=["HLA-DRB1*01:01", "HLA-DPA1*01:03-DPB1*04:01"])
results = predictor.predict(["PKYVKQNTLKLAT", "GELIGTLNAAKVPAD"])
results[0].presentation.percentile_rank
results[0].affinity.value

detailed = predictor.predict_detailed(
    ["PKYVKQNTLKLAT"], n_flanks=["CPK"], c_flanks=["GMR"]
)
detailed.table[["allele", "el_score", "el_rank", "ba_ic50_nm", "binding_core", "reverse_binding"]]
```

## Graph-pMHC

Graph-pMHC ([Genentech/gpmhc](https://github.com/Genentech/gpmhc), academic
non-commercial) is a flank-aware AttentiveFP graph neural network predicting
human HLA-DR/DP/DQ presentation and 9-mer binding cores. mhctools runs the
forward pass directly in PyTorch on CPU, MPS, or CUDA with no DGL or fastai
dependency.

```sh
mhctools fetch graph-pmhc --accept-license
```

```python
from mhctools import GraphPMHC

predictor = GraphPMHC(
    alleles=["HLA-DRB1*01:01", "HLA-DPA1*01:03-DPB1*04:01"],
    device="cpu",
)
results = predictor.predict(
    ["PKYVKQNTLKLAT", "GELIGTLNAAKVPAD"],
    n_flanks=["GACPK", "KLEAA"],
    c_flanks=["GMRNV", "SLKGP"],
)
results[0].presentation.score  # presentation probability in (0, 1)
```

`predict_proteins()` extracts 5-residue flanks automatically. Pass real flanks
for internal peptides (omitted flanks encode as protein termini `"$"` and shift
logits upward).

## AEGIS

AEGIS ([Novartis/AEGIS](https://github.com/Novartis/AEGIS), BSD-3-Clause code,
CC-BY-4.0 weights) is a 4-layer PyTorch Transformer predicting class II
eluted-ligand presentation for human HLA-DR/DP/DQ and NOD mouse `H2-IAg7`.
mhctools runs it directly on CPU, MPS, or CUDA with no Lightning or Hydra
dependency.

For alleles outside the built-in panel, install the
[mhcseqs](https://github.com/pirl-unc/mhcseqs) sequence catalog on the worker.
`runtime_requirements("aegis")` includes both the package and the catalog step.

```sh
pip install mhcseqs
mhcseqs data install catalog
mhctools fetch aegis
```

```python
from mhctools import AEGIS

predictor = AEGIS(
    alleles=["HLA-DRB1*01:01", "H2-IAg7"],
    variant="iedb_nod",  # "iedb_nod", "iedb", or "nod"
)
results = predictor.predict(["PKYVKQNTLKLAT", "SHLVEALYLVCGERG"])
results[0].presentation.score
```

## HLAIIPred

[HLAIIPred](https://github.com/pfizer-opensource/HLAIIPred) scores human class
II presentation (8-30 residues; training data cover 8-26). Pass two-field HLA
names (a DR beta chain alone uses `DRA*01:01`; DP and DQ require both chains).

```sh
pip install 'mhctools[hlaiipred]'
mhctools fetch hlaiipred --runtime
```

Construction and explicit pair requests check both chains against the installed
HLAIIPred tables before inference. To keep supported alleles in a mixed panel,
call `supported, rejected = filter_supported_alleles("hlaiipred", alleles)`
and review the rejection reasons before constructing the predictor.

```python
from mhctools import HLAIIPred

model = HLAIIPred(["HLA-DRB1*01:01", "HLA-DQA1*05:01/DQB1*02:01"])
df = model.predict_pairs_dataframe(
    ["PVSKMRMATPLLMQA", "MRMATPLLMQALPMG"], model.alleles
)
```

## PREpiBind

[PREpiBind](https://huggingface.co/daylight-00/prepibind) provides four class II
15-mer classification heads over an ESMC backbone (`qualitative` default, `ms`,
`ic50_500`, and `ic50_1000`; CLI names `prepibind`, `prepibind-ms`,
`prepibind-ic50-500`, `prepibind-ic50-1000`). Each returns a dimensionless
classifier score, not a continuous IC50.

```sh
pip install 'mhctools[prepibind]'
mhctools fetch prepibind --runtime
```

```python
from mhctools import PREpiBind

model = PREpiBind("HLA-DRB1*01:01", mode="ms")
df = model.predict_dataframe(["PVSKMRMATPLLMQA", "MRMATPLLMQALPMG"])
```

## SPEARMINT

SPEARMINT ([pirl-unc/spearmint](https://github.com/pirl-unc/spearmint), MIT)
predicts class I pMHC dissociation half-life (`pMHC_stability`, hours) for
8-15mers conditioned on assay modality (`SPA`, `Purified_Fluor`,
`Cellular_Fluor`, `Other`) and temperature (°C). mhctools runs the PyTorch
forward pass on CPU, MPS, or CUDA (including multi-GPU sharding) without
`transformers` or `safetensors`.

```sh
mhctools fetch spearmint
# Optional Stage 2 SPA 37 C checkpoint:
mhctools fetch spearmint-stage2
```

```python
from mhctools import SPEARMINT

predictor = SPEARMINT(
    alleles=["HLA-A*02:01", "HLA-B*07:02"],
    assay="SPA",
    temperature_c=37.0,
)
results = predictor.predict(["GILGFVFTL", "NLVPMVATV"])
results[0].stability.value  # predicted half-life in hours
```

Use `SPEARMINT_Stage2` (or `SPEARMINT(..., stage=2)`) for the Stage 2
checkpoint. Heavy-chain sequences are resolved from the fetched 13,040-allele
IMGT table, with fallback to `mhcseqs` or explicit `mhc_sequences=`.

## TLStab

TLStab ([KavrakiLab/TL-MHC](https://github.com/KavrakiLab/TL-MHC), no
published upstream license) is a 10-fold PyTorch MLP ensemble predicting class
I pMHC kinetic half-life (`pMHC_stability`, hours) for 8-15mers from 34-residue
pseudosequences (resolved from upstream's 5,327-allele table or `mhcseqs`).

```sh
mhctools fetch tlstab --accept-license
```

```python
from mhctools import TLStab

predictor = TLStab(alleles=["HLA-A*02:01", "HLA-A*01:01"])
results = predictor.predict(["ALSKGVHFV", "GILGFVFTL"])
results[0].stability.value  # predicted half-life in hours
```

## NetMHCstabpan

NetMHCstabpan (DTU license) predicts class I pMHC complex dissociation
half-life (`pMHC_stability`, `value` in hours; distinct from free-peptide
`peptide_half_life`). It has no default scan length, so pass `peptide_lengths=`
to `predict_proteins()`.

```python
from mhctools import NetMHCstabpan

results = NetMHCstabpan(alleles=["HLA-A*02:01"]).predict(["SIINFEKL"])
results[0].stability.value  # complex half-life in hours
```

## Advanced NetMHC options

### Protein context for class I and class II

NetMHCpan 4.2c+ and NetMHCIIpan 4.3 automatically enable DTU's context model
when you pass `n_flanks`/`c_flanks` or scan proteins (`predict_proteins()`),
encoding the 3 nearest residues on each side:

```python
from mhctools import NetMHCpan42, NetMHCpan42_BA

# Flanked context prediction
model = NetMHCpan42(alleles=["HLA-A*02:01"])
result, = model.predict(["ALWGPDPAAAF"], n_flanks=["ALL"], c_flanks=["VNQ"])

# Force peptide-only scoring even when flanks or full proteins are passed
plain = NetMHCpan42_BA(alleles=["HLA-A*02:01"], use_flanks=False)
```

Key context rules:

- **Short-flank padding**: flanks shorter than 3 residues are padded with `A`
  by default (`alanine_pad_flanks=True`, matching DTU's `-termAcon`). Pass
  `alanine_pad_flanks=False` (CLI `--no-alanine-pad-flanks`) to pad with `X`
  instead. Omit both `n_flanks` and `c_flanks` for peptide-only scoring.
- **Non-canonical residues**: in protein scans, windows containing `*`, `X`,
  `U`, `B`, `Z`, `J`, or `O` inside the peptide are skipped while preserving
  offsets; in flanks, ambiguous residues map to `X` and `*` terminates the
  flank.
- **Provenance**: context predictions set `model_name` to `netmhcpan_context`
  or `netmhciipan_context` (with `_pad_a` or `_pad_x` on padded rows).
- **Version caveat**: DTU corrected context training data in NetMHCpan 4.2e and
  NetMHCIIpan 4.3k; earlier 4.2c/4.2d/4.3 builds log a warning. Note that
  flanks affect model predictions even though physical peptide-MHC affinity
  does not depend on source sequence context.

### Stream NetMHC scores

For large datasets on NetMHCpan 4.2 or NetMHCIIpan 4.3, stream per-allele
DataFrames in chunks with `iter_predict_dataframe()`:

```python
from mhctools import NetMHCpan42

model = NetMHCpan42(
    alleles=["HLA-A*02:01", "HLA-B*07:02"],
    program_name="netMHCpan-4.2f",
    num_workers=8,
)
for i, batch in enumerate(
    model.iter_predict_dataframe(
        peptides, n_flanks=n_flanks, c_flanks=c_flanks, chunk_size=10_000
    )
):
    batch.to_parquet(f"scores-{i:05d}.parquet", index=False, compression="zstd")
```

Each batch returns one row per `(input_index, allele)` with `presentation`,
`presentation_percentile_rank`, and (in `mode="binding_affinity"`) `affinity`
(IC50 nM), `affinity_percentile_rank`, and `native_ba_score`. See the
[technical report](../technical-report.md#streaming-netmhc-predictions) for
throughput and memory notes.

### Compare NetMHCpan and NetMHCIIpan releases

A trailing patch letter pins a specific installed build on the CLI, in
`annotate_table()`, or via `program_name=` in Python (resolved on `PATH`,
`$NETMHC_BUNDLE_HOME/bin`, then managed DTU installs):

| Spec | Executable | Python class |
|---|---|---|
| `netmhcpan42` | `netMHCpan-4.2` (default) | `NetMHCpan42` |
| `netmhcpan42f` | `netMHCpan-4.2f` | `NetMHCpan42` |
| `netmhciipan43k` | `netMHCIIpan-4.3k` | `NetMHCIIpan43` |

Append `-el` or `-ba` for mode selection, and `-no-flank` to ignore table
flanks for one spec:

```sh
mhctools predict-table --input class1.csv --alleles-column allele \
    --predictor netmhcpan42c-el netmhcpan42f-el \
    --out comparison.csv
```

```python
from mhctools import NetMHCpan42

model = NetMHCpan42(alleles=["HLA-A*02:01"], program_name="netMHCpan-4.2f")
print(model.predictor_version)
```

For an example single-protein build/flank comparison, see the
[PRAME sanity check](prame.md) under Advanced.

## Legacy and baseline predictors

### NetMHC

`NetMHC(...)` selects `NetMHC3` (3.4) or `NetMHC4` (4.0), emitting class I
`pMHC_affinity`. NetMHC 3.4 requires Python 2 and a Linux x86 binary; on Apple
Silicon see [legacy NetMHC setup](../backends.md#legacy-netmhc-on-apple-silicon).

```python
from mhctools import NetMHC

results = NetMHC(alleles=["HLA-A*02:01"]).predict(["SIINFEKL"])
results[0].affinity.value
```

### NetMHCcons

NetMHCcons 1.1 is a consensus class I `pMHC_affinity` predictor (also requires
Python 2 and a Linux x86 binary; see
[legacy NetMHC setup](../backends.md#legacy-netmhc-on-apple-silicon)).

```python
from mhctools import NetMHCcons

results = NetMHCcons(alleles=["HLA-A*02:01"]).predict(["SIINFEKL"])
```

### Class1Presentation

!!! note "Moved to Topiary"
    For new workflows, use `topiary.Class1Presentation` from
    [Topiary 6.32+](https://github.com/openvax/topiary/blob/master/docs/class1.md).
    The mhctools 4.x class remains available for existing callers.

`Class1Presentation` combines MHCflurry presentation, NetMHCpan 4.2 BA/EL
ranks, DeepTAP N-extended precursors, and optional `alt_tpm` mRNA expression
into a single composite score (`result.presentation`).

```python
from mhctools import Class1Presentation

model = Class1Presentation(alleles=["HLA-A*02:01", "HLA-B*07:02"])
rows = model.predict(
    ["SLLQHLIGL", "EVDPIGHLY"],
    n_flanks=["LQCL", "KVAEL"],
    c_flanks=["L", "R"],
    alt_tpm=[8.0, 0.0],
)
scores = [row.presentation.score for row in rows]
```

See the [technical report](../technical-report.md#class-i-presentation-ranking)
for weights, standardization constants, and evaluation limits.

### RandomBindingPredictor

Built-in null baseline returning random class I affinities (`method="random"`).
Useful for pipeline testing and null controls; never use for biological
predictions.

```python
from mhctools import RandomBindingPredictor

results = RandomBindingPredictor(alleles=["HLA-A*02:01"]).predict(["SIINFEKL"])
```

### Compatibility names for the old IEDB predictors

`IedbNetMHCpan`, `IedbNetMHCcons`, `IedbNetMHCIIpan`, `IedbSMM`, and
`IedbSMM_PMBEC` (and `*-iedb` CLI names) remain as local wrappers backed by
installed NetMHCpan 4.1 BA, NetMHCcons, NetMHCIIpan 4.3 BA, SMM, and
SMM-PMBEC. There is no HTTP fallback (removed HTTP arguments such as `url`,
`request_timeout`, and `--do-not-raise-on-error` raise errors). Prefer the
explicit local predictor names in new code; see the
[migration guide](../migration.md).
