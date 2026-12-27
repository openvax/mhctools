# Licensed under the Apache License, Version 2.0 (the "License");
# https://www.apache.org/licenses/LICENSE-2.0

"""Native whole-substrate MMP evidence, deliberately separate from bond tracks."""

from dataclasses import replace
import json

from .errors import run_cli_boundary
from .help import HelpArgumentParser as ArgumentParser
from .outputs import staged_outputs, validate_output_paths


def make_parser():
    """Build the command parser without running predictions or probing assets."""
    parser = ArgumentParser(prog="mhctools cleavenet", description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument(
        "--peptides", action="extend", nargs="+",
        help="Canonical peptide sequence(s) to score (repeatable)")
    mode.add_argument(
        "--validate",
        action="store_true",
        help="Run CleaveNet on the bundled CDLA-Permissive-2.0 leakage-audited "
             "experimental validation cohorts (Bhatia FRET Z-scores and in vitro "
             "FRET fold changes)",
    )
    parser.add_argument("--windows", action="store_true", help="Scan ten-residue windows")
    parser.add_argument(
        "--cohort",
        action="append",
        choices=("bhatia_fret_zscore", "cleavenet_in_vitro_fret_fold_change"),
        help="Validation cohort(s) to evaluate with --validate (repeatable; defaults to all)",
    )
    parser.add_argument(
        "--exclude-overlapping",
        action="store_true",
        help="With --validate, evaluate only zero-overlap substrates (excluding Kukreja overlaps)",
    )
    parser.add_argument(
        "--source-name",
        help="Optional source sequence identifier recorded on each input record")
    parser.add_argument(
        "--source-start", type=int, default=0,
        help="0-based starting coordinate of the supplied sequence(s) in the source (default: 0)")
    parser.add_argument(
        "--cleavenet-home",
        help="Path to a CleaveNet checkout/weights directory (overrides CLEAVENET_HOME)")
    parser.add_argument(
        "--cleavenet-python",
        help="Python executable with CleaveNet/TensorFlow dependencies (overrides CLEAVENET_PYTHON)")
    parser.add_argument("--out", help="Write JSON output to this path instead of stdout")
    return parser


def main(argv=None):
    parser = make_parser()
    args = parser.parse_args(argv)

    from ..cleavenet import CleaveNet
    from ..peptide_input import PeptideInput, sequence_only_chemistry_error

    if args.validate:
        if args.windows or args.source_name is not None or args.source_start != 0:
            parser.error("--validate cannot be combined with --windows, --source-name, or --source-start")
    elif args.cohort or args.exclude_overlapping:
        parser.error("--cohort and --exclude-overlapping require --validate")

    def _run():
        if args.out is not None:
            validate_output_paths({}, {"--out": args.out})
        model = CleaveNet(cleavenet_home=args.cleavenet_home,
                          cleavenet_python=args.cleavenet_python)
        if args.validate:
            from ..cleavenet_validation import (
                cleavenet_validation_sequences,
                evaluate_cleavenet_validation,
            )
            include_overlapping = not args.exclude_overlapping
            sequences = cleavenet_validation_sequences(
                cohorts=args.cohort,
                include_overlapping=include_overlapping,
            )
            results = model.predict(sequences)
            payload = evaluate_cleavenet_validation(
                results,
                cohorts=args.cohort,
                include_overlapping=include_overlapping,
            )
        else:
            inputs = [PeptideInput(sequence, source_sequence_name=args.source_name,
                                   source_start=args.source_start) for sequence in args.peptides]
            if args.windows:
                # Batch all 10-mer windows across every input into one sidecar invocation.
                windows = []
                for item in inputs:
                    error = sequence_only_chemistry_error(item)
                    if error:
                        raise ValueError(error)
                    if len(item.sequence) < 10:
                        raise ValueError("Window scanning requires at least 10 residues")
                    windows.extend(
                        replace(item, sequence=item.sequence[start:start + 10],
                                source_start=item.source_start + start)
                        for start in range(len(item.sequence) - 9)
                    )
                results = model.predict(windows)
            else:
                results = model.predict(inputs)
            payload = {"results": [result.to_dict() for result in results]}

        rendered = json.dumps(payload, indent=2, allow_nan=False)
        if args.out is not None:
            with staged_outputs(args.out) as staged:
                staged[args.out].write_text(rendered + "\n", encoding="utf-8")
        else:
            print(rendered)
        return 0

    return run_cli_boundary(parser, _run)
