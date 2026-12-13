# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0

"""CSV prediction command for the MixTCRpred wrapper."""

from .help import HelpArgumentParser as ArgumentParser


from .errors import CLI_ERROR_TYPES, cli_error_message


def make_parser():
    """Build the command parser without running predictions or probing assets."""
    parser = ArgumentParser(
        prog="mhctools mixtcrpred",
        description=(
            "Score a paired-alpha/beta TCR table with one pMHC-specific "
            "MixTCRpred model."),
    )
    parser.add_argument(
        "--model", required=True,
        help="pMHC model name, e.g. 'A0201_GILGFVFTL' "
             "(see `mhctools ls mixtcrpred --models`)")
    parser.add_argument("--input", required=True, help="Input TCR CSV")
    parser.add_argument("--out", required=True, help="Output annotated CSV")
    parser.add_argument(
        "--mixtcrpred-path",
        help="Licensed upstream checkout (default: MIXTCRPRED_HOME/cache)")
    parser.add_argument(
        "--mixtcrpred-python",
        help="Python with the MixTCRpred optional dependencies")
    parser.add_argument(
        "--subprocess-timeout", type=float, default=3600,
        help="Time limit per child process in seconds (default: %(default)s)")
    parser.add_argument(
        "--batch-size", type=int, default=256,
        help="TCRs scored per upstream invocation (default: %(default)s)")
    parser.add_argument(
        "--allow-non-specific", action="store_true",
        help="Explicitly allow models whose upstream MHC target is a "
             "haplotype, allele group, or serotype rather than a single "
             "canonical allele")
    return parser


def main(args_list=None):
    parser = make_parser()
    args = parser.parse_args(args_list)

    import pandas as pd

    # Keep heavyweight/optional predictor imports out of ordinary CLI startup.
    from ..mixtcrpred import MixTCRpred
    try:
        predictor = MixTCRpred(
            model=args.model,
            mixtcrpred_path=args.mixtcrpred_path,
            mixtcrpred_python=args.mixtcrpred_python,
            batch_size=args.batch_size,
            subprocess_timeout=args.subprocess_timeout,
            allow_non_specific_target=args.allow_non_specific,
        )
        dataframe = pd.read_csv(args.input, keep_default_na=False)
        output = predictor.annotate_dataframe(dataframe)
        output.to_csv(args.out, index=False)
        print("Wrote: %s (%d rows, %d columns)" % (
            args.out, len(output), len(output.columns)))
    except CLI_ERROR_TYPES as error:
        parser.error(cli_error_message(error))
