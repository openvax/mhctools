# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0

"""CSV prediction command for the MixTCRpred wrapper."""

from .errors import run_cli_boundary
from .help import HelpArgumentParser as ArgumentParser
from .outputs import staged_outputs, validate_output_paths


_MIXTCRPRED_OUTPUT_COLUMNS = (
    "mixtcrpred_model",
    "mixtcrpred_peptide",
    "mixtcrpred_allele",
    "mixtcrpred_mhc_target",
    "mixtcrpred_mhc_target_kind",
    "mixtcrpred_upstream_mhc",
    "mixtcrpred_score",
    "mixtcrpred_percentile_rank",
    "mixtcrpred_trav_corrected",
    "mixtcrpred_traj_corrected",
    "mixtcrpred_trbv_corrected",
    "mixtcrpred_trbj_corrected",
    "mixtcrpred_cdr1a_derived",
    "mixtcrpred_cdr2a_derived",
    "mixtcrpred_cdr1b_derived",
    "mixtcrpred_cdr2b_derived",
    "mixtcrpred_warning",
)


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
    parser.add_argument(
        "--overwrite", action="store_true", default=False,
        help="Overwrite existing mixtcrpred_* output columns if already present")
    return parser


def main(args_list=None):
    parser = make_parser()
    args = parser.parse_args(args_list)

    import pandas as pd

    # Keep heavyweight/optional predictor imports out of ordinary CLI startup.
    from ..mixtcrpred import MixTCRpred

    def _run():
        validate_output_paths({"--input": args.input}, {"--out": args.out})
        dataframe = pd.read_csv(args.input, dtype=str, keep_default_na=False)
        if not args.overwrite:
            collisions = [
                col for col in _MIXTCRPRED_OUTPUT_COLUMNS
                if col in dataframe.columns
            ]
            if collisions:
                raise ValueError(
                    "output column %r already exists; pass --overwrite to replace it"
                    % collisions[0]
                )
        predictor = MixTCRpred(
            model=args.model,
            mixtcrpred_path=args.mixtcrpred_path,
            mixtcrpred_python=args.mixtcrpred_python,
            batch_size=args.batch_size,
            subprocess_timeout=args.subprocess_timeout,
            allow_non_specific_target=args.allow_non_specific,
        )
        output = predictor.annotate_dataframe(dataframe)
        with staged_outputs(args.out) as staged:
            output.to_csv(staged[args.out], index=False)
        print("Wrote: %s (%d rows, %d columns)" % (
            args.out, len(output), len(output.columns)))
        return 0

    return run_cli_boundary(parser, _run)
