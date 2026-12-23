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
import os
import sys
from typing import NamedTuple


from .. import __version__
from .args import (
    _flatten_predictor_names,
    make_mhc_arg_parser,
    predictors_from_args,
)
from .errors import CLI_ERROR_TYPES, cli_error_message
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
            "Peptide sequences; may be repeated"))
    input_group.add_argument(
        "--extract-subsequences",
        default=False,
        action="store_true",
        help=(
            "Extract subsequences from peptides supplied by --sequence or "
            "--input-peptides-file, lengths specified by "
            "--mhc-peptide-lengths argument."))
    input_source.add_argument(
        "--input-peptides-file",
        help="Path to file with one peptide per line; blank lines are ignored")
    input_source.add_argument(
        "--input-fasta-file",
        help="Path to FASTA file which contains protein sequences")
    return input_group

def add_filter_args(parser):
    filter_group = parser.add_argument_group(
        "Filtering",
        description="Filter predictions before output. "
        "All active filters must pass for a row to be kept.")
    filter_group.add_argument(
        "--max-affinity",
        type=float,
        default=None,
        help="Keep predictions with affinity (IC50 nM) <= this value. "
             "E.g. --max-affinity 500")
    filter_group.add_argument(
        "--max-percentile-rank",
        type=float,
        default=None,
        help="Keep predictions with percentile rank <= this value. "
             "E.g. --max-percentile-rank 2")
    filter_group.add_argument(
        "--min-score",
        type=float,
        default=None,
        help="Keep predictions with normalized score >= this value. "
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

def _extract_sequence_windows(sequence_dict, lengths, flank_length=15):
    """Extract ``(source_name, offset, peptide, n_flank, c_flank)`` windows."""
    windows = []
    for source_name, sequence in sequence_dict.items():
        seq_len = len(sequence)
        for length in lengths:
            for offset in range(0, seq_len - length + 1):
                peptide = sequence[offset : offset + length]
                n_flank = sequence[max(0, offset - flank_length) : offset]
                c_flank = sequence[offset + length : offset + length + flank_length]
                windows.append((source_name, offset, peptide, n_flank, c_flank))
    return windows


def _predictions_to_binding_predictions(results, predictor_name, coords=None):
    """Convert ``PeptideResult`` entries from ``predict()`` into ``BindingPrediction`` rows."""
    from ..binding_prediction import BindingPrediction
    from ..pred import Kind

    distinct_kinds = {
        pred.kind for result in results for pred in result.preds
    }
    multi_kind = len(distinct_kinds) > 1
    rows = []
    for idx, result in enumerate(results):
        source_name, offset = coords[idx] if coords is not None else ("", 0)
        for pred in result.preds:
            method_name = (
                "%s:%s" % (predictor_name, pred.kind)
                if multi_kind else predictor_name
            )
            rows.append(BindingPrediction(
                peptide=pred.peptide,
                allele=pred.allele or "",
                score=pred.score,
                affinity=pred.value if pred.kind == Kind.pMHC_affinity else None,
                percentile_rank=pred.percentile_rank,
                source_sequence_name=source_name,
                offset=offset,
                prediction_method_name=method_name,
            ))
    return rows


def _run_new_model_predictor(predictor, predictor_name, args):
    """Run a new-model predictor implementing ``predict()`` on CLI inputs."""
    import inspect

    input_fasta_file = getattr(args, "input_fasta_file", None)
    sequence = getattr(args, "sequence", None)
    input_peptides_file = getattr(args, "input_peptides_file", None)
    extract_subsequences = bool(getattr(args, "extract_subsequences", False))

    if input_fasta_file:
        from .._fasta import parse_fasta_dictionary

        sequence_dict = parse_fasta_dictionary(input_fasta_file)
        if not sequence_dict:
            raise ValueError(
                "No sequences could be parsed from fasta file: %s" % (
                    input_fasta_file,))
        sequence_dict = {
            key: value.upper() for key, value in sequence_dict.items()
        }
        needs_windows = True
    elif sequence:
        peptides = [str(seq) for seq in sequence]
        if extract_subsequences:
            sequence_dict = {
                "seq_%d" % i: seq.upper() for i, seq in enumerate(peptides)
            }
            needs_windows = True
        else:
            needs_windows = False
    elif input_peptides_file:
        with open(input_peptides_file) as f:
            peptides = [line.strip() for line in f if line.strip()]
        if not peptides:
            raise ValueError(
                "No peptide sequences found in file: %s" % (
                    input_peptides_file,))
        if extract_subsequences:
            sequence_dict = {
                "seq_%d" % i: seq.upper() for i, seq in enumerate(peptides)
            }
            needs_windows = True
        else:
            needs_windows = False
    else:
        raise ValueError(
            ("No input sequences provided, "
             "use --sequence, --input-fasta-file, or input-peptides-file"))

    if not needs_windows:
        results = predictor.predict(peptides)
        return _predictions_to_binding_predictions(results, predictor_name)

    lengths = (
        getattr(args, "mhc_peptide_lengths", None)
        or getattr(args, "mhc_epitope_lengths", None)
        or getattr(predictor, "default_peptide_lengths", None)
    )
    if not lengths:
        raise ValueError(
            "%s has no default_peptide_lengths for subsequence extraction; "
            "pass --mhc-peptide-lengths, supply whole peptides without "
            "--extract-subsequences, or use `mhctools predict-table`."
            % type(predictor).__name__)
    if isinstance(lengths, int):
        lengths = [lengths]

    windows = _extract_sequence_windows(sequence_dict, lengths)
    if not windows:
        return []

    sig = inspect.signature(predictor.predict)
    accepts_flanks = (
        "n_flanks" in sig.parameters and "c_flanks" in sig.parameters
    )
    if accepts_flanks:
        keys = [(pep, nf, cf) for _, _, pep, nf, cf in windows]
        unique_keys = list(dict.fromkeys(keys))
        unique_results = predictor.predict(
            [k[0] for k in unique_keys],
            n_flanks=[k[1] for k in unique_keys],
            c_flanks=[k[2] for k in unique_keys],
        )
        result_by_key = dict(zip(unique_keys, unique_results))
        expanded = [result_by_key[key] for key in keys]
    else:
        peps = [pep for _, _, pep, _, _ in windows]
        unique_peps = list(dict.fromkeys(peps))
        unique_results = predictor.predict(unique_peps)
        result_by_pep = dict(zip(unique_peps, unique_results))
        expanded = [result_by_pep[pep] for pep in peps]

    coords = [(source_name, offset) for source_name, offset, _, _, _ in windows]
    return _predictions_to_binding_predictions(
        expanded, predictor_name, coords=coords)


def _run_single_predictor(predictor, args, predictor_name=None):
    if not hasattr(predictor, "predict_peptides"):
        if hasattr(predictor, "predict"):
            return _run_new_model_predictor(
                predictor,
                predictor_name or type(predictor).__name__.lower(),
                args,
            )
        raise ValueError(
            "%s does not support this command. Use `mhctools predict-table` instead."
            % type(predictor).__name__)
    if args.input_fasta_file:
        from .._fasta import parse_fasta_dictionary

        input_dictionary = parse_fasta_dictionary(args.input_fasta_file)
        if not input_dictionary:
            raise ValueError(
                "No sequences could be parsed from fasta file: %s" % (
                    args.input_fasta_file,))
        # Capitalize sequences
        input_dictionary = dict(
            (key, value.upper()) for (key, value) in input_dictionary.items())
        return predictor.predict_subsequences(input_dictionary)
    elif args.sequence:
        if args.extract_subsequences:
            return predictor.predict_subsequences(args.sequence)
        else:
            return predictor.predict_peptides(args.sequence)
    elif args.input_peptides_file:
        with open(args.input_peptides_file) as f:
            peptides = [line.strip() for line in f if line.strip()]
        if not peptides:
            raise ValueError(
                "No peptide sequences found in file: %s" % (
                    args.input_peptides_file,))
        if args.extract_subsequences:
            return predictor.predict_subsequences(peptides)
        else:
            return predictor.predict_peptides(peptides)
    else:
        raise ValueError(
            ("No input sequences provided, "
             "use --sequence, --input-fasta-file, or input-peptides-file"))


def run_predictor(args):
    from mhctools.binding_prediction_collection import BindingPredictionCollection
    predictors = predictors_from_args(args)
    predictor_names = _flatten_predictor_names(args)
    has_source_coordinates = bool(
        args.input_fasta_file or args.extract_subsequences)
    all_predictions = []
    for predictor_name, predictor in zip(predictor_names, predictors):
        results = _run_single_predictor(
            predictor, args, predictor_name=predictor_name)
        is_new_model = not hasattr(predictor, "predict_peptides")
        for prediction in results:
            updates = {}
            if not is_new_model:
                updates["prediction_method_name"] = predictor_name
            if not has_source_coordinates:
                # Names such as PEPLIST / Sequence and row-number offsets are
                # scratch-file details emitted by some wrapped tools. Plain
                # peptide input has no source coordinates, so expose the same
                # representation regardless of predictor.
                updates.update(source_sequence_name="", offset=0)
            all_predictions.append(
                prediction.clone_with_updates(**updates)
                if updates else prediction)
    if has_source_coordinates:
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


def write_predictions(df, stream):
    """Stream a tab-separated prediction table without a full-table buffer.

    TSV preserves empty strings as actual fields and remains readable at a
    terminal.  Rows are written one at a time, so a proteome-wide result does
    not create a second, formatted copy of the whole table in memory.

    An empty frame writes nothing. "No predictions." is a message for the
    reader, not a row, and this stream is the machine-readable one: emitted
    here it is consumed as data by ``mhctools ... | awk 'NR > 1 {print $3}'``.
    The CLI reports the empty case on stderr instead.
    """
    if len(df) == 0:
        return
    writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
    writer.writerow(df.columns)
    for row in df.itertuples(index=False, name=None):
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
    try:
        stdout_fd = sys.stdout.fileno()
        devnull_fd = os.open(os.devnull, os.O_WRONLY)
        try:
            os.dup2(devnull_fd, stdout_fd)
        finally:
            os.close(devnull_fd)
    except (AttributeError, OSError, ValueError):
        pass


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

    args = parse_args(args_list)
    try:
        if args.output_csv:
            validate_output_paths(
                {"--input-fasta-file": args.input_fasta_file,
                 "--input-peptides-file": args.input_peptides_file,
                 "--mhc-alleles-file": args.mhc_alleles_file},
                {"--output-csv": args.output_csv})
        binding_predictions = run_predictor(args)
        df = binding_predictions.to_dataframe()
        n_before = len(df)
        df = apply_filters(df, args)
        n_after = len(df)
        if n_before != n_after:
            # Keep the note off stdout so the table stays machine-readable.
            print("Filtered %d -> %d predictions" % (n_before, n_after),
                  file=sys.stderr)
        if args.output_csv:
            # Don't also dump the table to a terminal the user redirected to a
            # file; a proteome-wide scan is millions of rows.
            with staged_outputs(args.output_csv) as staged:
                df.to_csv(staged[args.output_csv], index=False, float_format="%.6g")
            print("Wrote: %s (%d rows, %d columns)" % (
                args.output_csv, len(df), len(df.columns)))
        elif len(df) == 0:
            # Same reason the filter summary goes to stderr: stdout carries
            # the table and nothing else, so an empty result leaves it empty.
            print("No predictions.", file=sys.stderr)
        else:
            write_predictions(df, sys.stdout)
    except BrokenPipeError:
        # A downstream consumer such as ``head`` intentionally closed the
        # pipe. This is successful early termination, not malformed usage.
        _silence_closed_stdout()
        return 0
    except CLI_ERROR_TYPES as error:
        arg_parser.error(cli_error_message(error))
