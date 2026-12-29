# PYTHON_ARGCOMPLETE_OK
# Copyright (c) 2016. Mount Sinai School of Medicine
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

"""Main entry point for the ``mhctools`` command-line interface."""

import csv
from importlib import import_module
from io import StringIO
import math
import sys
from typing import NamedTuple


from .. import __version__
from .args import (
    _flatten_predictor_names,
    make_mhc_arg_parser,
    predictors_from_args,
)
from .errors import CLI_ERROR_TYPES, cli_error_message, silence_closed_stdout
from .outputs import staged_outputs, validate_output_paths


class Subcommand(NamedTuple):
    """One `mhctools <command>` entry.

    The module is imported on dispatch, not at startup: several subcommands
    pull heavy optional runtimes that a plain prediction run must not pay for.
    """

    name: str
    help: str
    module: str
    entry_point: str
    aliases: tuple[str, ...] = ()
    parser_factory: str = "make_parser"

    def load(self):
        module = import_module(self.module, package=__package__)
        return getattr(module, self.entry_point)

    def make_parser(self):
        module = import_module(self.module, package=__package__)
        return getattr(module, self.parser_factory)()


# The single source of truth for `mhctools <command>`: dispatch reads it and
# --help renders it, so a new subcommand cannot appear in one and not the
# other (#352).
#
# These are dispatched before argparse rather than through add_subparsers for
# two reasons. This prediction parser requires --mhc-predictor, so a subparser
# on it makes every subcommand fail on the missing flag. And argparse's
# REMAINDER does not capture a subcommand's own leading options, so `ls --all`
# would become "unrecognized
# arguments: --all" unless every subcommand exposed its parser for
# registration here.
SUBCOMMANDS = (
    Subcommand(
        "ls", "List model weights and other predictor artifacts",
        ".artifacts", "ls_main", parser_factory="make_ls_parser"),
    Subcommand(
        "fetch", "Fetch artifacts required by a predictor wrapper",
        ".artifacts", "fetch_main", parser_factory="make_fetch_parser"),
    Subcommand(
        "install", "Install local model files or a licensed DTU archive",
        ".artifacts", "install_main", parser_factory="make_install_parser"),
    Subcommand(
        "uninstall", "Remove one managed DTU tool release",
        ".artifacts", "uninstall_main", parser_factory="make_uninstall_parser"),
    Subcommand(
        "predictors",
        "Report artifact location, launchability and reference reproduction",
        ".integrations", "predictors_main", aliases=("integrations",)),
    Subcommand(
        "hardware",
        "Report detected GPUs, MPS, CPUs, RAM, and execution overrides",
        ".hardware", "main"),
    Subcommand(
        "predict-table",
        "Annotate a CSV of peptides (and optional alleles) with score columns",
        ".annotate_table", "main", parser_factory="make_arg_parser"),
    Subcommand(
        "benchmark",
        "Evaluate supplied measurements and predictions; writes a JSON report",
        ".benchmark", "main"),
    Subcommand(
        "cleavage",
        "Report peptidase motif evidence and native model scores per bond",
        ".cleavage", "main"),
    Subcommand(
        "cleavenet", "Score whole substrates or ten-residue windows for 18 MMPs",
        ".cleavenet", "main"),
    Subcommand(
        "mixtcrpred",
        "Score a paired alpha/beta TCR table with one MixTCRpred model",
        ".mixtcrpred", "main"),
    Subcommand(
        "vaccine-report",
        "Generate a route-aware peptide cleavage and MHC-window report",
        ".vaccine_report", "main"),
    Subcommand(
        "vaccine-trajectory",
        "Follow explicit SLP/mRNA rate scenarios through APC pMHC loading",
        ".vaccine_trajectory", "main"),
    Subcommand(
        "vaccine-windows",
        "Assess dose-normalized core delivery for candidate vaccine windows",
        ".vaccine_windows", "main"),
    Subcommand(
        "vaccine-compare",
        "Compare matched vaccine trajectory results with explicit dose bases",
        ".vaccine_compare", "main"),
)


def find_subcommand(name):
    """Return the Subcommand invoked by `name`, or None for the legacy form."""
    for subcommand in SUBCOMMANDS:
        if name == subcommand.name or name in subcommand.aliases:
            return subcommand
    return None


def _subcommand_epilog():
    width = max(len(subcommand.name) for subcommand in SUBCOMMANDS)
    lines = ["Subcommands:"]
    for subcommand in SUBCOMMANDS:
        lines.append("  %-*s  %s" % (width, subcommand.name, subcommand.help))
    lines.append("")
    lines.append(
        "Run `mhctools <command> --help` for a subcommand's own options. "
        "The flags above\nbelong to the bare prediction command.")
    return "\n".join(lines)


arg_parser = make_mhc_arg_parser(
    prog="mhctools",
    description=("Predict MHC ligands from protein sequences."),
    epilog=_subcommand_epilog())
arg_parser.add_argument(
    "--version", "-V", action="version", version="mhctools %s" % __version__,
    help="Show the installed mhctools version and exit")

def add_input_args(arg_parser):
    input_group = arg_parser.add_argument_group("Inputs")
    input_source = input_group.add_mutually_exclusive_group()
    input_source.add_argument(
        "--sequence",
        action="extend",
        nargs="+",
        help=(
            "Peptide sequences. May be repeated. For Pepsickle, scan complete "
            "proteins with --extract-subsequences or supply flanks through "
            "predict-table. Unflanked peptides get a blank Pepsickle score."))
    input_group.add_argument(
        "--extract-subsequences",
        default=False,
        action="store_true",
        help=(
            "Extract subsequences from peptides supplied by --sequence or "
            "--input-peptides-file, lengths specified by "
            "--mhc-peptide-lengths argument. NetMHCpan 4.2 and NetMHCIIpan "
            "4.3 use the surrounding protein sequence for context."))
    input_source.add_argument(
        "--input-peptides-file",
        help="Path to file with one peptide per line; blank lines are ignored")
    input_source.add_argument(
        "--input-fasta-file",
        help="Path to FASTA file which contains protein sequences")
    input_group.add_argument(
        "--alt-tpm", type=float, action="extend", nargs="+",
        help="Variant-supporting RNA TPM for class1-presentation. Supply one value "
             "for all inputs or one per peptide or protein, in input order. Repeatable.")
    return input_group

def finite_threshold(value):
    """Parse a finite numeric cutoff for a prediction filter."""
    from argparse import ArgumentTypeError

    number = float(value)
    if not math.isfinite(number):
        raise ArgumentTypeError("filter threshold must be finite")
    return number


def add_filter_args(parser):
    filter_group = parser.add_argument_group(
        "Filtering",
        description="Filter predictions before output. "
        "Each cutoff applies only to rows with that measurement. "
        "Rows missing a filtered field are kept if they pass the other filters.")
    filter_group.add_argument(
        "--max-affinity",
        type=finite_threshold,
        default=None,
        help="Keep predictions with affinity (IC50 nM) <= this value. "
             "E.g. --max-affinity 500")
    filter_group.add_argument(
        "--max-percentile-rank",
        type=finite_threshold,
        default=None,
        help="Keep predictions with percentile rank <= this value. "
             "E.g. --max-percentile-rank 2")
    filter_group.add_argument(
        "--min-score",
        type=finite_threshold,
        default=None,
        help="Keep predictions with predictor-specific score >= this value. "
             "E.g. --min-score 0.5")
    return filter_group

def add_output_args(parser):
    output_group = parser.add_argument_group("Outputs")
    output_group.add_argument(
        "--output-csv",
        default=None,
        help=(
            "Write the prediction table to this CSV path. affinity is IC50 "
            "in nM; percentile_rank is a percentile; score is "
            "predictor-specific."))
    return output_group

add_input_args(arg_parser)
add_filter_args(arg_parser)
add_output_args(arg_parser)

def parse_args(args_list=None):
    if args_list is None:
        args_list = sys.argv[1:]
    return arg_parser.parse_args(args_list)

def prediction_inputs(args):
    """Load the CLI input once, naming each occurrence in protein scan mode."""
    from .._fasta import parse_fasta_dictionary

    fasta = getattr(args, "input_fasta_file", None)
    if fasta:
        sequences = parse_fasta_dictionary(fasta)
        if not sequences:
            raise ValueError(f"No sequences could be parsed from fasta file: {fasta}")
        return {name: seq.upper() for name, seq in sequences.items()}

    peptides = getattr(args, "sequence", None)
    path = getattr(args, "input_peptides_file", None)
    if path:
        with open(path) as handle:
            peptides = [line.strip() for line in handle if line.strip()]
        if not peptides:
            raise ValueError(f"No peptide sequences found in file: {path}")
    if not peptides:
        raise ValueError(
            "No input sequences provided, use --sequence, --input-fasta-file, "
            "or --input-peptides-file")
    if getattr(args, "extract_subsequences", False):
        return {f"seq_{i}": seq.upper() for i, seq in enumerate(peptides)}
    return peptides


def protein_scan_results(predictor, sequences, lengths, **kwargs):
    """Yield checked (source, offset, result) triples for a protein scan."""
    import inspect

    from ..base_predictor import _peptide_contexts
    from ..pred import aligned_peptide_results

    if callable(getattr(predictor, "predict_proteins", None)):
        # Native scans can share inference across a protein and use its full
        # context. Validate locations without building a second window list.
        batches = predictor.predict_proteins(sequences, peptide_lengths=lengths, **kwargs)
        unexpected = batches.keys() - sequences.keys()
        if unexpected:
            raise ValueError(f"Unexpected protein sources: {unexpected}")
        for name, sequence in sequences.items():
            positions = ((offset, length) for length in lengths
                         for offset in range(len(sequence) - length + 1))
            for (offset, length), result in zip(positions, batches.get(name, ()), strict=True):
                for pred in result.preds:
                    if (pred.source_sequence_name != name or pred.offset != offset
                            or pred.peptide != sequence[offset:offset + length]):
                        raise ValueError(
                            f"Prediction does not match {name} at offset {offset} "
                            f"for peptide length {length}")
                yield name, offset, result
        return

    parameters = inspect.signature(predictor.predict).parameters
    use_flanks = ("n_flanks" in parameters and "c_flanks" in parameters
                  and getattr(predictor, "uses_flanking_sequences", True))
    windows = _peptide_contexts(sequences, lengths, flank_length=15 if use_flanks else 0)
    if not windows:
        return
    keys = [(w.peptide, w.n_flank, w.c_flank) for w in windows]
    unique = dict.fromkeys(keys)
    peptides = [key[0] for key in unique]
    flanks = {}
    if use_flanks:
        flanks = dict(n_flanks=[key[1] for key in unique], c_flanks=[key[2] for key in unique])
    checked = aligned_peptide_results(peptides, predictor.predict(peptides, **flanks), **flanks)
    by_key = dict(zip(unique, checked, strict=True))
    for window, key in zip(windows, keys, strict=True):
        yield window.source_sequence_name, window.offset, by_key[key]


def _run_single_predictor(predictor, args, predictor_name=None, *, inputs=None):
    from .._validation import scan_lengths
    from ..base_predictor import BasePredictor
    from ..binding_prediction import BindingPrediction
    from ..pred import Kind, aligned_peptide_results

    legacy = getattr(predictor, "predict_peptides", None)
    has_legacy = (
        callable(legacy)
        and getattr(legacy, "__func__", legacy) is not BasePredictor.predict_peptides)
    if not has_legacy and not callable(getattr(predictor, "predict", None)):
        raise ValueError(
            f"{type(predictor).__name__} does not support this command. "
            "Use `mhctools predict-table` instead.")
    if inputs is None:
        inputs = prediction_inputs(args)
    name = predictor_name or type(predictor).__name__.lower()
    scanning = isinstance(inputs, dict)

    kwargs = {}
    if name == "class1-presentation" and getattr(args, "alt_tpm", None) is not None:
        values = args.alt_tpm
        if len(values) == 1:
            kwargs["alt_tpm"] = values[0]
        elif len(values) != len(inputs):
            raise ValueError("--alt-tpm requires one shared value or one value per input")
        else:
            kwargs["alt_tpm"] = dict(zip(inputs, values, strict=True)) if scanning else values

    if has_legacy and name != "class1-presentation":
        # Preserve the established affinity-only CLI for dual-API predictors.
        rows = predictor.predict_subsequences(inputs) if scanning else predictor.predict_peptides(inputs)
        updates = {} if scanning else dict(source_sequence_name="", offset=0)
        return [row.clone_with_updates(prediction_method_name=name, **updates) for row in rows]

    if scanning:
        lengths = (getattr(args, "mhc_peptide_lengths", None)
                   or getattr(args, "mhc_epitope_lengths", None)
                   or getattr(predictor, "default_peptide_lengths", None))
        if not lengths:
            raise ValueError(
                f"{name} has no default_peptide_lengths for subsequence extraction. "
                "Pass --mhc-peptide-lengths or supply whole peptides.")
        results = protein_scan_results(predictor, inputs, scan_lengths(lengths), **kwargs)
    else:
        checked = aligned_peptide_results(inputs, predictor.predict(inputs, **kwargs))
        results = (("", 0, result) for result in checked)

    # A predictor can return a one-shot iterator. Keep each position paired
    # with the result while determining whether kind/component labels are needed.
    located = list(results)
    kinds = {pred.kind for _, _, result in located for pred in result.preds}
    names_by_kind = {}
    for _, _, result in located:
        for pred in result.preds:
            names_by_kind.setdefault(pred.kind, set()).add(pred.predictor_name or "")

    def method_label(pred):
        if len(names_by_kind.get(pred.kind, ())) > 1 and pred.predictor_name:
            return (
                f"{name}:{pred.predictor_name}:{pred.kind}"
                if len(kinds) > 1
                else f"{name}:{pred.predictor_name}"
            )
        return f"{name}:{pred.kind}" if len(kinds) > 1 else name

    return [
        BindingPrediction(
            peptide=pred.peptide,
            allele=pred.allele or "",
            score=pred.score,
            affinity=pred.value if pred.kind == Kind.pMHC_affinity else None,
            percentile_rank=pred.percentile_rank,
            source_sequence_name=source,
            offset=offset,
            prediction_method_name=method_label(pred))
        for source, offset, result in located for pred in result.preds
    ]


def run_predictor(args):
    from mhctools.binding_prediction_collection import BindingPredictionCollection

    inputs = prediction_inputs(args)
    if getattr(args, "alt_tpm", None) is not None and "class1-presentation" not in _flatten_predictor_names(args):
        raise ValueError("--alt-tpm requires class1-presentation")
    predictors = predictors_from_args(args)
    all_predictions = []
    for name, predictor in zip(_flatten_predictor_names(args), predictors, strict=True):
        all_predictions.extend(_run_single_predictor(predictor, args, name, inputs=inputs))
    if isinstance(inputs, dict):
        all_predictions.sort(key=lambda prediction: (
            prediction.source_sequence_name or "",
            prediction.offset,
        ))
    return BindingPredictionCollection(all_predictions)


def apply_filters(df, args):
    """Apply --max-affinity, --max-percentile-rank, --min-score filters."""
    if args.max_affinity is not None:
        df = df[df["affinity"].isna() | (df["affinity"] <= args.max_affinity)]
    if args.max_percentile_rank is not None:
        df = df[df["percentile_rank"].isna() | (df["percentile_rank"] <= args.max_percentile_rank)]
    if args.min_score is not None:
        df = df[df["score"].isna() | (df["score"] >= args.min_score)]
    return df


def _prediction_cell(value):
    """Return one lossless-enough, machine-readable stdout field."""
    if value is None:
        return ""
    try:
        if math.isnan(value):
            return ""
    except TypeError:
        pass
    if isinstance(value, float):
        return "%.6g" % value
    return str(value)


def _passes_filters(prediction, args):
    if args.max_affinity is not None:
        val = prediction.affinity
        if val is not None and not (isinstance(val, float) and math.isnan(val)) and val > args.max_affinity:
            return False
    if args.max_percentile_rank is not None:
        val = prediction.percentile_rank
        if val is not None and not (isinstance(val, float) and math.isnan(val)) and val > args.max_percentile_rank:
            return False
    if args.min_score is not None:
        val = prediction.score
        if val is not None and not (isinstance(val, float) and math.isnan(val)) and val < args.min_score:
            return False
    return True


def _prediction_rows_and_columns(predictions):
    """Yield ``(columns, row_iter)`` for either a DataFrame or BindingPrediction sequence."""
    if hasattr(predictions, "itertuples") and hasattr(predictions, "columns"):
        if len(predictions) == 0:
            return tuple(predictions.columns), ()
        return tuple(predictions.columns), predictions.itertuples(index=False, name=None)
    from ..binding_prediction import BindingPrediction

    columns = BindingPrediction.fields + ("length",)
    rows = (
        tuple(getattr(prediction, field) for field in columns)
        for prediction in predictions
    )
    return columns, rows


def write_predictions(df, stream, *, delimiter="\t", write_empty_header=False):
    """Stream a delimited prediction table without a full-table buffer.

    Accepts either a :class:`pandas.DataFrame` or a sequence/collection of
    :class:`~mhctools.BindingPrediction` records. Rows are written one at a
    time so a proteome-wide result does not create a second, formatted copy
    of the whole table in memory.

    An empty frame writes nothing by default (stdout TSV), so downstream
    pipelines do not receive an English notice as a data row.
    """
    columns, rows = _prediction_rows_and_columns(df)
    if len(df) == 0:
        if write_empty_header:
            writer = csv.writer(stream, delimiter=delimiter, lineterminator="\n")
            writer.writerow(columns)
        return
    writer = csv.writer(stream, delimiter=delimiter, lineterminator="\n")
    writer.writerow(columns)
    for row in rows:
        writer.writerow(_prediction_cell(value) for value in row)


def format_predictions(df):
    """Render predictions as TSV for callers that explicitly need a string.

    Parameters
    ----------
    df : pandas.DataFrame
        Prediction table from
        :meth:`BindingPredictionCollection.to_dataframe`.

    Returns
    -------
    str
        Every row and column of ``df`` as tab-separated fields, with floats
        trimmed to six significant digits. An empty frame renders as the empty
        string. The CLI uses :func:`write_predictions` directly so it streams.
    """
    stream = StringIO()
    write_predictions(df, stream)
    return stream.getvalue().rstrip("\n")


def _silence_closed_stdout():
    """Prevent Python's shutdown flush from reporting a second broken pipe."""
    silence_closed_stdout()


def main(args_list=None):
    """
    Script to make pMHC binding predictions from amino acid sequences.

    Usage example:
        mhctools
            --sequence SFFPIQQQQQAAALLLI \
            --sequence SILQQQAQAQQAQAASSSC \
            --extract-subsequences \
            --predictor netmhc \
            --mhc-alleles HLA-A0201 H2-Db \
            --output-csv epitope.csv

    The ``predict-table`` subcommand annotates an existing CSV of peptides
    (and optional alleles) with predictor score columns; see
    ``mhctools predict-table --help``.
    """
    if args_list is None:
        args_list = sys.argv[1:]
    from .completion import autocomplete
    autocomplete(arg_parser, SUBCOMMANDS)
    if not args_list:
        # A bare `mhctools` is someone looking for the interface, not a
        # malformed prediction run. Show it instead of an argparse error.
        arg_parser.print_help()
        return 0
    subcommand = find_subcommand(args_list[0])
    if subcommand is not None:
        entry_point = subcommand.load()
        if subcommand.aliases:
            # Subcommands with an alias report the name they were invoked by.
            return entry_point(args_list[1:], command_name=args_list[0])
        return entry_point(args_list[1:])
    if not args_list[0].startswith("-"):
        from .._validation import unknown_choice_message
        known = [cmd.name for cmd in SUBCOMMANDS]
        arg_parser.error(
            unknown_choice_message("subcommand", args_list[0], known)
            + ". Run `mhctools --help` for usage."
        )

    args = parse_args(args_list)
    try:
        if args.output_csv is not None:
            validate_output_paths(
                {"--input-fasta-file": args.input_fasta_file,
                 "--input-peptides-file": args.input_peptides_file,
                 "--mhc-alleles-file": args.mhc_alleles_file},
                {"--output-csv": args.output_csv})
        binding_predictions = run_predictor(args)
        n_before = len(binding_predictions)
        has_filters = (
            args.max_affinity is not None
            or args.max_percentile_rank is not None
            or args.min_score is not None
        )
        filtered = (
            [bp for bp in binding_predictions if _passes_filters(bp, args)]
            if has_filters
            else binding_predictions
        )
        n_after = len(filtered)
        if n_before != n_after:
            # Keep the note off stdout so the table stays machine-readable.
            print("Filtered %d -> %d predictions" % (n_before, n_after),
                  file=sys.stderr)
        if args.output_csv is not None:
            # Stream CSV directly without materializing a second DataFrame copy.
            from ..binding_prediction import BindingPrediction

            n_cols = len(BindingPrediction.fields) + 1
            with staged_outputs(args.output_csv) as staged:
                with open(staged[args.output_csv], "w", encoding="utf-8", newline="") as handle:
                    write_predictions(
                        filtered, handle, delimiter=",", write_empty_header=True)
            print("Wrote: %s (%d rows, %d columns)" % (
                args.output_csv, n_after, n_cols))
        elif n_after == 0:
            # Same reason the filter summary goes to stderr: stdout carries
            # the table and nothing else, so an empty result leaves it empty.
            print("No predictions.", file=sys.stderr)
        else:
            write_predictions(filtered, sys.stdout)
    except BrokenPipeError:
        # A downstream consumer such as ``head`` intentionally closed the
        # pipe. This is successful early termination, not malformed usage.
        _silence_closed_stdout()
        return 0
    except CLI_ERROR_TYPES as error:
        arg_parser.error(cli_error_message(error))
