# Command line

`mhctools` is one executable with subcommands. Run `mhctools <command> --help`
for every option.

Run `mhctools --version` (or `mhctools -V`) to print the installed package
version, for example `mhctools 4.7.1`. This needs no predictor or input.
`mhctools fetch --version REVISION` instead selects an upstream artifact revision.

## Tab completion and help

For Bash or zsh, enable completion in the current shell with:

```sh
eval "$(register-python-argcomplete mhctools)"
```

Add that line to your shell configuration to keep it enabled. Alternatively,
run `activate-global-python-argcomplete` once and start a new shell for global
activation across participating OpenVax tools. Global Bash activation requires
Bash 4.2 or newer; macOS's bundled Bash 3.2 can use the per-command registration
above. [Argcomplete's documentation](https://kislyuk.github.io/argcomplete/)
covers shell setup.

Completion includes subcommands, aliases, command options, predictor names
(including comma-separated selections and `predict-table --predictor`), local
paths, and fixed option choices (such as `cleavage --compartment` and
`benchmark --checkpoint-cohort`). It does not initialize predictors, scan the
Ensembl cache, or contact the network.

Mistyped subcommands, predictors, cleavage models, compartments, enzymes, and
artifact names fail before running with close-match suggestions (for example,
`mhctools cleavge` suggests `cleavage`).

Help uses cyan flags and bold cyan headings in a terminal. Catalog tables use
the same headings, dim unavailable fields and yellow warning statuses. Redirected
help, JSON and prediction tables remain plain. Set `NO_COLOR` (including an empty
value) or `TERM=dumb` to disable styling.

## Commands

| Command | Does | More |
|---|---|---|
| `mhctools` | Predict for peptides or FASTA sequences | below |
| `mhctools ls` | List model artifacts and where they live | [getting models](artifacts.md) |
| `mhctools fetch` | Download model weights and tool snapshots | [getting models](artifacts.md) |
| `mhctools install` | Install [local model files](artifacts.md#references-and-checkpoints) or a licensed DTU archive | [DTU archives](artifacts.md#install-a-licensed-dtu-archive) |
| `mhctools uninstall` | Remove one managed DTU release | [DTU archives](artifacts.md#install-a-licensed-dtu-archive) |
| `mhctools predictors` | Report which predictors can actually run (`integrations` is an alias) | [getting models](artifacts.md#inventory-is-not-capability) |
| `mhctools hardware` | Report detected CUDA GPUs, MPS, cgroup-aware CPUs, RAM, and overrides | [environment variables](env-vars.md) |
| `mhctools predict-table` | Append predictor scores to a CSV | [below](#annotate-a-table-predict-table) |
| `mhctools cleavage` | Per-bond peptidase evidence | [cleavage](cleavage/index.md) |
| `mhctools cleavenet` | Whole-substrate MMP scores for peptides or ten-residue windows | [CleaveNet](cleavage/cleavenet.md) |
| `mhctools vaccine-report` | Route-aware vaccine construct report | [vaccine reports](vaccine-reports.md) |
| `mhctools vaccine-trajectory` | Simulate explicit SLP/mRNA kinetics and write a readable report | [trajectory guide](vaccine-trajectory.md) |
| `mhctools vaccine-windows` | Dose-normalized per-core candidate window exposure | [window guide](vaccine-windows.md) |
| `mhctools vaccine-compare` | Compare matched trajectory results with dose and evidence context | [comparison guide](vaccine-comparison.md) |
| `mhctools benchmark` | Assay-aware model evaluation | [benchmarks](benchmarks.md) |
| `mhctools mixtcrpred` | Score paired TCRs against a fixed target | [TCR predictors](predictors/tcr.md#mixtcrpred) |

The default command takes `--predictor` (`--mhc-predictor` is a backwards-compatible
alias; repeatable, space- or comma-separated), `--mhc-alleles` or
`--mhc-alleles-file` (for allele-dependent predictors), and one input. Both MHC
and non-MHC predictors (such as `mhcflurry`, `netmhcpan42`, `calis`, `weirdo`,
`cavaco`, `pepsickle`, `bigmhc`, `caphla`) can be run directly or combined in
one call. Companion path flags `--predictor-path` (`--mhc-predictor-path`) and
`--predictor-models-path` (`--mhc-predictor-models-path`) also share the unified
naming across `mhctools`, `topiary`, and `vaxrank`. Base predictor names are listed
by `mhctools --help` and in the CLI names column of the
[predictor matrix](predictor-matrix.md). TCR predictors have no name here because
their input is a peptide plus a TCR.

`--mhc-alleles` accepts separate values or a comma- or space-separated list:

```sh
--mhc-alleles 'HLA-A*02:01' 'HLA-B*07:02'
--mhc-alleles 'HLA-A*02:01,HLA-B*07:02'
--mhc-alleles 'HLA-A*02:01 HLA-B*07:02'
```

Keep the quotes so the shell does not expand `*` to filenames or reject an
unmatched pattern. Use one `--mhc-alleles` flag with all the values.
Repeating it replaces the previous values and emits a warning.
`--mhc-alleles-file` adds one allele per line.

Use `--predictor-path` for an executable or a BigMHC, CapHLA or NetCleave
installation. Use `--predictor-models-path` for MHCflurry, WEIRDO or
NetCleave model files. Use `--mhc-device` (`--device` on standalone
`mhctools` and `mhctools predict-table`; accepts `auto`, `cuda`, `cuda:<idx>`,
`mps`, `cpu`, or `cpu:<workers>`) and `--mhc-num-workers` (`--num-workers` on
standalone `mhctools` and `mhctools predict-table`; accepts `auto` or a
positive integer) to override hardware auto-detection (both honor
`MHCTOOLS_DEVICE` / `MHCTOOLS_NUM_WORKERS`; run `mhctools hardware` to
inspect detected GPUs, MPS, cgroup-aware CPUs, and host RAM). Host CLIs that
embed `add_mhc_args()` only receive the `--mhc-device` / `--mhc-num-workers`
flags so they never collide with a host application's own `--num-workers` or
`--device` options. In a mixed panel each override applies to every
compatible predictor. If no selected predictor accepts it, the CLI fails
before loading a model.

## Plan workers offline

```sh
mhctools predictors --check plan > runtimes.json
mhctools predictors netmhciipan43k-el mixmhc2pred --check plan \
    --alleles 'DRB1_0101' 'HLA-DQA1*01:02/DQB1*06:02'
```

The first command lists the [runtime requirements](api.md#plan-a-predictor-run-offline)
of every registered predictor as JSON. The second adds `supported_alleles` and
`rejected_alleles` for the requested models. Each rejection includes a reason.
`--strict` returns exit code 1 for any rejected or unverified allele.
Use `MHCTOOLS_DATA_DIR` to select the local artifact store. The planner
never launches a predictor, loads weights or downloads data.

## Predict for peptides you supply

```sh
mhctools --sequence SIINFEKL GILGFVFTL --predictor mhcflurry --mhc-alleles 'HLA-A*02:01'
```

```
source_sequence_name	offset	peptide	allele	score	affinity	percentile_rank	prediction_method_name	length
	0	SIINFEKL	HLA-A*02:01	0.192203	6249.06	7.96416	mhcflurry	8
	0	GILGFVFTL	HLA-A*02:01	0.699441	25.8414	0.130863	mhcflurry	9
```

`--sequence` may be repeated and all occurrences accumulate. Or use
`--input-peptides-file` for one peptide per line (blank lines ignored), or
`--input-fasta-file` for protein sequences. Pick exactly one of the three.

[Pepsickle](predictors/processing.md#scoring-peptides) uses the human epitope
model by default. For complete proteins, use `--input-fasta-file` or
`--sequence` with `--extract-subsequences`. Standalone peptides have no
downstream context, so the score column is blank. To supply flanks, use
`predict-table` with `n_flank` and `c_flank` columns. Include at least
three residues in `c_flank`.

FASTA source names use the first whitespace-delimited token, including
pipes in names such as `sp|P00001|A`. GENCODE headers use the leading
Ensembl ID. Duplicate source names, empty records and sequence data before
the first header are errors. Choose output paths distinct from all inputs,
including peptide and allele files.

## Extract subsequences automatically

```sh
mhctools --sequence AAAQQQSIINFEKL --extract-subsequences \
    --mhc-peptide-lengths 8-10 --mhc-predictor mhcflurry --mhc-alleles A0201
```

Use distinct positive lengths or ascending inclusive ranges, for example
`--mhc-peptide-lengths 8,9,11-13`. Repeated flags add lengths in order.
For example, `--mhc-peptide-lengths 8-9 --mhc-peptide-lengths 10` selects
8, 9 and 10. Overlapping ranges and duplicate lengths raise an error.
The deprecated `--mhc-epitope-lengths` option follows the same rules and
is mutually exclusive with `--mhc-peptide-lengths`.

When scanning unnamed sequences from the command line or a peptide file,
the first source is `seq_0`, the second is `seq_1` and so on. Repeated
sequences keep distinct IDs. Every predictor sees the same uppercase
source sequence and reports zero-based offsets. Processing predictors
with a native protein scanner use the same context as `predict_proteins`.
The CLI uses the legacy affinity output for predictors that implement
both interfaces. Use `predict-table` to select additional measurements.

## Filter predictions

`--max-affinity`, `--max-percentile-rank` and `--min-score` take finite
cutoffs. Each row must pass all cutoffs for fields it reports. Missing
fields are exempt. For example, `--max-affinity 500` leaves Calis rows in
the output because Calis reports no affinity. Score scales are specific
to each predictor.

## Annotate a table (`predict-table`)

The input CSV must have unique column names and the same number of fields
in every record. Quote cells containing commas or line breaks. An empty field
still needs its delimiter. A quoted empty field in a single-column CSV
keeps its row. Physical blank lines are skipped.

By default the CLI validates the entire CSV before scoring. For large
tables, `--chunk-size 10000` validates and annotates up to 10,000 rows at
a time. Each batch uses its own allele union and predictor instances.
If a later batch fails, the CLI discards the staged outputs. For compact
per-allele columns and reusable models, use the
[NetMHC streaming API](predictors/binding.md#stream-netmhc-scores).

Use separate paths for `--input`, `--out` and `--predictor-info`. The
`--overwrite` flag applies only to existing columns. The CLI finishes
writing both requested files in temporary directories before replacing
the destinations and rolls back earlier replacements if a later one fails.
Each file is replaced atomically. A system crash can still interrupt the
pair of renames.

Each predictor adds its natural score column(s) and selects the best allele for
each row when an allele column is supplied.
To [compare installed releases](predictors/binding.md#compare-netmhcpan-and-netmhciipan-releases),
use `--predictor netmhcpan42c netmhcpan42f`. The same names work in
the main prediction command. For example, `netmhcpan42e`, `netmhcpan_42e`,
`netmhcpan_4_2e` and `netMHCpan-4.2e` select the same installed patch.

`--peptide-column` defaults to `peptide`. Use `--peptide-column sequence` if
your header is `sequence`. `--alleles-column` has no default because some
predictors work without alleles. For NetMHCpan and NetMHCIIpan, pass the
actual column name, for example `--alleles-column allele`. One cell may
contain multiple alleles. Use one per row for a matched comparison.
For the effect of including `n_flank` and `c_flank`, see the
[PRAME comparison](predictors/prame.md). To score the same table with
and without those columns, append `-no-flank` or `_no_flank` to the second
spec. This works for NetMHCpan 4.2 and NetMHCIIpan 4.3.

```sh
mhctools predict-table --input class1.csv --alleles-column allele \
    --predictor netmhcpan42f-ba netmhcpan42f-ba-no-flank \
    --chunk-size 10000 --out comparison.csv
```

For these context models, `--alanine-pad-flanks` is on by default. It fills
only missing positions in flanks shorter than three residues. Use
`--no-alanine-pad-flanks` for X padding in protein scans or `predict-table`.
This leaves peptide-only predictors unchanged. For context-aware elution
and peptide-only binding, select `--predictor netmhciipan43k-el netmhciipan43k-ba-no-flank`.

```sh
# Auto-infer natural output fields (mhcflurry emits affinity, presentation,
# and processing from a single run; calis emits immunogenicity; weirdo emits
# foreignness):
mhctools predict-table \
    --input peptides.csv \
    --peptide-column peptide \
    --alleles-column hla \
    --predictor mhcflurry calis weirdo \
    --out peptides.scored.csv

# Or select and rename specific fields explicitly:
mhctools predict-table \
    --input benchmark.csv.bz2 \
    --peptide-column peptide \
    --alleles-column hla \
    --predictor netmhcpan42-ba:netmhcpan4.2.ba:affinity \
    --predictor netmhcpan42-el:netmhcpan4.2.el:presentation \
    --out benchmark.with_scores.csv.bz2
```

`--predictor` accepts one or more `NAME[:OUTPUT_COLUMN[:FIELD]]` specs
(space-separated, comma-separated, or repeated `--predictor`). When `FIELD` is
omitted, `mhctools` infers the predictor's natural output field(s): single-kind
predictors (e.g. `calis`, `weirdo`, `mixmhcpred`, `netmhcpan42-el`, `cavaco`,
`pepsickle`) write `<NAME>_<FIELD>`, and multi-kind predictors (e.g.
`mhcflurry`, `netmhcpan42`, `caphla`) expand into all of their default columns
while running `predict()` once. Pass `NAME:OUTPUT_COLUMN:FIELD` (or
`NAME::FIELD`) to select or rename a single field explicitly. Lower is better
for `affinity` and `percentile_rank`, higher for `score` and kind-specific
score fields.

A row may hold several alleles per cell (whitespace-, comma-, or
semicolon-separated); the best one per peptide is chosen and recorded in a
`<OUTPUT_COLUMN>_best_allele` provenance column. Missing or blank
peptide/allele cells stay unscored. They are not coerced into a literal
sequence or allele string and sent to a predictor.

Pass `--predictor-info info.csv` to also write a sidecar describing each
column's `score_field`, `units`, and `higher_is_better`. Empty `units` means
the field is dimensionless or predictor-specific.

## Output conventions

Prediction tables use the same columns and units for every predictor:

| Column | Convention |
|---|---|
| `prediction_method_name` | the exact CLI predictor name you selected, including version and mode |
| `affinity` | IC50 in nM |
| `percentile_rank` | a 0–100 percentile |
| `score` | predictor-specific |
| `source_sequence_name`, `offset` | the source sequence and its zero-based offset |

Plain peptide inputs get an empty `source_sequence_name` and offset `0`. FASTA
and subsequence inputs keep their source and zero-based offset, and their rows
are ordered by those coordinates. CSV floats are serialized with six
significant digits.

Default stdout is streamed as tab-separated values, so an empty source name
survives as an empty field and large tables don't need a second formatted copy
in memory. A downstream closed pipe (`| head`, say) exits cleanly.

## Embed options in a report application

Applications that replay saved predictions can make predictor selection
optional while keeping the shared model, allele and runtime options:

```python
from argparse import ArgumentParser
from mhctools.cli import add_mhc_args, predictors_from_args

parser = ArgumentParser()
parser.add_argument("--rescore", action="store_true")
add_mhc_args(parser, predictor_required=False)
args = parser.parse_args()

if args.rescore:
    predictors = predictors_from_args(args)
    # Run fresh predictions with the explicitly selected predictors.
```

For replay, read the application's saved predictions without constructing a
predictor.

Parsing does not construct predictors or read allele files. Calling
`predictors_from_args` requires a nonempty `--mhc-predictor` selection and the
alleles needed by the selected predictors. Unknown names remain parser errors.
The default `add_mhc_args(parser)` and the standalone prediction CLI still
require `--mhc-predictor`.
