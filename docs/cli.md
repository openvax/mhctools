# Command line

`mhctools` is a single executable covering peptide/FASTA prediction, CSV table
annotation, model downloads, and specialized workflows. Run `mhctools --help`
or `mhctools <command> --help` for full options, and `mhctools --version`
(`-V`) to print the installed release.

## Find predictors offline

```sh
mhctools predictors --list
mhctools predictors --list --json
```

The list shows names accepted by `--predictor`, grouped by MHC class and
allele dependence. JSON maps canonical names to their default aliases.
Listing does not load models, check executables or download files. Run
`mhctools predictors` without `--list` for installation diagnostics.
The [predictor matrix](predictor-matrix.md) also covers models with other
input requirements, including paired T cell receptors.

Use `--predictor` once or repeatedly. Separate names with spaces or commas.
Supply `--alleles` or `--alleles-file` for allele-dependent models.
The older `--mhc-predictor`, `--mhc-alleles`, `--mhc-alleles-file` and
`--mhc-peptide-lengths` spellings remain available.

## Predict for peptides or FASTA

Pass sequences directly, from a newline-delimited file (`--input-peptides-file`),
or from a FASTA file (`--input-fasta-file`). Results stream to stdout as
tab-separated values (use `--output-csv` to write a file):

```sh
# Score explicit peptides
mhctools --sequence SIINFEKL GILGFVFTL \
    --predictor mhcflurry \
    --alleles 'HLA-A*02:01' 'HLA-B*07:02'

# Scan protein sequences for 8-10mers and filter strong binders
mhctools --input-fasta-file proteins.fasta \
    --peptide-lengths 8-10 \
    --predictor mhcflurry \
    --alleles 'HLA-A*02:01' \
    --max-affinity 500
```

```
source_sequence_name	offset	peptide	allele	score	affinity	percentile_rank	prediction_method_name	length
	0	SIINFEKL	HLA-A*02:01	0.192203	6249.06	7.96416	mhcflurry	8
	0	GILGFVFTL	HLA-A*02:01	0.699441	25.8414	0.130863	mhcflurry	9
```

Key options:

- **Predictors**: `--predictor` (`--predictor` alias) accepts one or more
  names (repeated, space-, or comma-separated) from the
  [predictor matrix](predictor-matrix.md), including allele-independent models
  such as `calis`, `weirdo`, `cavaco`, `pepsickle`, and `deeptap`.
- **Alleles**: `--alleles` accepts space- or comma-separated values (quote
  patterns containing `*` so the shell does not expand them); `--alleles-file`
  reads one allele per line. Pass one `--alleles` flag with all values.
- **Subsequences**: pass `--extract-subsequences` with `--sequence` (or
  `--input-fasta-file`, which extracts windows automatically) and
  `--peptide-lengths 8,9,11-13`. Unnamed sequences are labeled `seq_0`,
  `seq_1`, etc.
- **Filtering**: `--max-affinity`, `--max-percentile-rank`, and `--min-score`
  filter rows that report each field; predictors without that field pass
  through unchanged.
- **Paths & hardware**: `--predictor-path`, `--predictor-models-path`,
  `--device` (`auto`, `cuda`, `cuda:<idx>`, `mps`, `cpu`, `cpu:<workers>`),
  and `--num-workers` (`auto` or positive integer). Run `mhctools hardware` to
  inspect detected GPUs, MPS, CPU count, and RAM.

FASTA source names use the first whitespace-delimited token (or leading
Ensembl ID for GENCODE headers). Duplicate source names, empty records, and
output paths that collide with inputs raise an error. For Pepsickle on
complete proteins, use `--input-fasta-file` or `--extract-subsequences`
(standalone peptides lack downstream context).

## Annotate a table (`predict-table`)

Append predictions from one or more models to an existing CSV (supports `.bz2`
and other pandas-readable compressions):

```sh
# Auto-infer natural output fields (mhcflurry adds affinity, presentation,
# and processing in a single pass; calis adds immunogenicity)
mhctools predict-table \
    --input peptides.csv \
    --alleles-column hla \
    --predictor mhcflurry calis weirdo \
    --out peptides.scored.csv

# Explicitly rename and choose fields with NAME:OUTPUT_COLUMN:FIELD
mhctools predict-table \
    --input benchmark.csv.bz2 \
    --peptide-column peptide \
    --alleles-column hla \
    --predictor netmhcpan42-ba:netmhcpan42_ic50:affinity \
    --predictor netmhcpan42-el:netmhcpan42_el:presentation \
    --out benchmark.scored.csv.bz2
```

How `predict-table` works:

- **Columns**: `--peptide-column` defaults to `peptide`. `--alleles-column`
  has no default because some models are allele-independent; cells may contain
  multiple whitespace-, comma-, or semicolon-separated alleles, and the best
  allele is recorded in `<OUTPUT_COLUMN>_best_allele`. Blank cells remain
  unscored.
- **Field selection**: specs follow `NAME[:OUTPUT_COLUMN[:FIELD]]`. Omit
  `FIELD` to write each predictor's natural columns (`<NAME>_<FIELD>`). Lower
  is better for `affinity` and `percentile_rank`; higher is better for `score`
  and kind-specific score fields.
- **Flanks**: optional `n_flank` and `c_flank` columns are passed to
  flank-aware predictors automatically. For NetMHCpan 4.2 and NetMHCIIpan 4.3,
  append `-no-flank` to ignore flanks on a specific predictor, or pass
  `--no-alanine-pad-flanks` to use X padding instead of the default A padding
  on short flanks. See
  [NetMHC release and flank options](predictors/binding.md#compare-netmhcpan-and-netmhciipan-releases).
- **Large files**: pass `--chunk-size 10000` to validate and score in batches.
  For streaming per-allele DataFrames in Python, see
  [stream NetMHC scores](predictors/binding.md#stream-netmhc-scores).
- **Metadata sidecar**: pass `--predictor-info info.csv` to record each output
  column's `score_field`, `units`, and `higher_is_better`.
- **Safe writes**: `--input`, `--out`, and `--predictor-info` must be distinct
  paths; outputs are staged and replaced atomically (`--overwrite` replaces
  existing output columns).

## Subcommands

### Core prediction and model management

| Command | Purpose | Guide |
|---|---|---|
| `mhctools` | Predict for peptides or FASTA sequences | [above](#predict-for-peptides-or-fasta) |
| `mhctools predict-table` | Append predictor scores to a CSV | [above](#annotate-a-table-predict-table) |
| `mhctools ls` | List model artifacts and their locations | [Installing models](artifacts.md) |
| `mhctools fetch` | Download model weights and tool snapshots | [Installing models](artifacts.md) |
| `mhctools install` | Install local model files or a licensed DTU archive | [DTU archives](artifacts.md#install-a-licensed-dtu-archive) |
| `mhctools uninstall` | Remove a managed DTU release | [DTU archives](artifacts.md#install-a-licensed-dtu-archive) |
| `mhctools predictors --list` | List predictor names and aliases offline | [Offline discovery](#find-predictors-offline) |
| `mhctools predictors` | Check which predictors can run (`integrations` alias) | [Capability checks](artifacts.md#inventory-is-not-capability) |
| `mhctools hardware` | Show detected GPUs, MPS, CPUs, RAM, and overrides | [Environment variables](env-vars.md) |

### Specialized and advanced workflows

| Command | Purpose | Guide |
|---|---|---|
| `mhctools mixtcrpred` | Score paired TCRs against a fixed pMHC target | [MixTCRpred](predictors/tcr.md#mixtcrpred) |
| `mhctools cleavage` | Per-bond peptidase cleavage evidence | [Peptidase cleavage](cleavage/index.md) |
| `mhctools cleavenet` | Whole-substrate MMP scores | [CleaveNet](cleavage/cleavenet.md) |
| `mhctools vaccine-report` | Route-aware vaccine construct PDF report | [Vaccine reports](vaccine-reports.md) |
| `mhctools vaccine-trajectory` | Simulate explicit SLP/mRNA kinetics | [Trajectories](vaccine-trajectory.md) |
| `mhctools vaccine-windows` | Dose-normalized candidate window exposure | [Window exposure](vaccine-windows.md) |
| `mhctools vaccine-compare` | Compare matched trajectory results | [Comparison](vaccine-comparison.md) |
| `mhctools benchmark` | Assay-aware model evaluation | [Benchmarks](benchmarks.md) |

## Plan workers offline

Inspect runtime requirements and allele eligibility without loading weights or
launching predictors:

```sh
mhctools predictors --check plan > runtimes.json
mhctools predictors netmhciipan43k-el mixmhc2pred --check plan \
    --alleles 'DRB1_0101' 'HLA-DQA1*01:02/DQB1*06:02'
```

The first command prints JSON runtime requirements for every registered
predictor. The second adds `supported_alleles` and `rejected_alleles` (with
reasons). Pass `--strict` to exit non-zero on any rejected or unverified
allele. See [offline planning in Python](api.md#plan-a-predictor-run-offline).

## Output conventions

Standard CLI prediction tables use consistent columns and units across
predictors:

| Column | Convention |
|---|---|
| `source_sequence_name`, `offset` | Source ID and zero-based offset (empty and `0` for plain peptides) |
| `peptide`, `length` | Peptide sequence and residue count |
| `allele` | Normalized canonical allele name (empty when allele-independent) |
| `score` | Predictor-specific score (higher is stronger) |
| `affinity` | Predicted IC50 in nM (when reported) |
| `percentile_rank` | Background percentile rank, 0-100 (lower is stronger) |
| `prediction_method_name` | Exact CLI predictor name selected |

Stdout streams tab-separated values directly (six significant digits for
floats) and exits cleanly on a closed pipe such as `| head`.

## Tab completion and help

Enable completion for Bash or zsh in the current shell:

```sh
eval "$(register-python-argcomplete mhctools)"
```

Add that line to your shell profile, or run `activate-global-python-argcomplete`
once and open a new shell (Bash 4.2+ or zsh; on macOS bundled Bash 3.2 use the
per-command line above). Completion covers subcommands, flags, predictor names,
and fixed option choices without loading models or contacting the network.
Mistyped subcommands, predictors, and artifact names suggest close matches.

Terminal help and catalog tables use light color styling when attached to a
TTY; redirected output, JSON, and prediction tables stay plain. Set `NO_COLOR`
or `TERM=dumb` to disable color.

## Embed mhctools options in another CLI

Applications that wrap `mhctools` can attach shared predictor, allele, and
hardware options (`--mhc-device`, `--mhc-num-workers` prefixed so they never
collide with host flags):

```python
from argparse import ArgumentParser
from mhctools.cli import add_mhc_args, predictors_from_args

parser = ArgumentParser()
parser.add_argument("--rescore", action="store_true")
add_mhc_args(parser, predictor_required=False)
args = parser.parse_args()

if args.rescore:
    predictors = predictors_from_args(args)
```

Use `mhctools.cli.predictor_catalog()` to show accepted names and aliases in the host CLI.
Parsing does not construct predictors or read allele files. Calling
`predictors_from_args()` validates that `--predictor` and any required
alleles were supplied.
