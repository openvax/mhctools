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

"""``mhctools predict-table`` — annotate a CSV of peptides with predictor scores.

Thin I/O wrapper around :func:`mhctools.annotate.annotate_table`: reads a
CSV (optionally compressed), runs the requested predictors, and writes the
input table back with one appended score column per predictor.
"""

from pathlib import Path

from .help import HelpArgumentParser as ArgumentParser

from ..annotation_fields import output_field_tokens
from ..logging import get_logger
from .errors import CLI_ERROR_TYPES, predictor_error_message


logger = get_logger(__name__)


def make_arg_parser():
    parser = ArgumentParser(
        prog="mhctools predict-table",
        description=(
            "Annotate a CSV table of peptides (and optional alleles) with "
            "predictor score columns, preserving all input columns."))
    parser.add_argument(
        "--input",
        required=True,
        help="Input CSV (.csv, .bz2, .gz). Each row must match the header width.")
    parser.add_argument(
        "--out",
        required=True,
        help="Output CSV path (compression inferred from extension).")
    parser.add_argument(
        "--peptide-column",
        default="peptide",
        help="Column holding the peptide sequence (default: peptide).")
    parser.add_argument(
        "--alleles-column",
        default=None,
        help=(
            "Column holding the row's allele(s). Multiple alleles per cell "
            "may be separated by whitespace, comma, or semicolon. Omit for "
            "allele-free predictors."))
    parser.add_argument(
        "--predictor",
        dest="predictors",
        action="extend",
        nargs="+",
        required=True,
        metavar="NAME[:OUTPUT_COLUMN[:FIELD]]",
        help=(
            "One or more predictor specs (space-separated, comma-separated, "
            "or repeated --predictor). OUTPUT_COLUMN and FIELD are optional: "
            "omitting FIELD infers each predictor's natural output field(s) "
            "(expanding multi-output predictors like mhcflurry or netmhcpan42 "
            "into all of their default columns in a single run). FIELD is one "
            "of: %s. E.g. 'calis weirdo', 'mhcflurry', or "
            "'netmhcpan42-ba:netmhcpan4.2.ba:affinity'."
            % ", ".join(output_field_tokens())))
    parser.add_argument(
        "--predictor-info",
        default=None,
        help=(
            "Optional path to write a sidecar CSV describing each output "
            "column: predictor spec, output_column, score_field, "
            "units, higher_is_better."))
    parser.add_argument(
        "--overwrite",
        action="store_true",
        default=False,
        help="Overwrite output columns if they already exist in the input.")
    return parser


def _write_predictor_info(path, raw_specs, specs):
    import pandas as pd
    from ..pred import best_direction

    rows = []
    for raw, spec in zip(raw_specs, specs):
        try:
            higher_is_better = (
                best_direction(spec.kind, spec.prediction_field) == "max")
        except ValueError:
            higher_is_better = ""
        rows.append({
            "predictor": raw,
            "output_column": spec.output_column,
            "score_field": spec.field,
            "units": spec.units,
            "higher_is_better": higher_is_better,
        })
    pd.DataFrame(rows).to_csv(path, index=False)
    print("Wrote predictor info: %s" % path)


def _format_prediction_columns(dataframe, specs):
    """Format generated numeric columns without rounding input columns."""
    import pandas as pd

    output = dataframe.copy()
    for spec in specs:
        output[spec.output_column] = output[spec.output_column].map(
            lambda value: "" if pd.isna(value) else "%.6g" % value)
    return output


def read_prediction_table(path):
    """Read text cells without allowing pandas to infer an index from extra fields."""
    import pandas as pd

    # Reading the header as a record fixes the width before the first data
    # row. Otherwise pandas can consume surplus fields as an implicit index.
    table = pd.read_csv(path, header=None, engine="python", dtype=str, keep_default_na=False)
    header = table.iloc[0].tolist()
    if len(set(header)) != len(header):
        raise ValueError(f"{path}: duplicate CSV column names")

    # The Python parser rejects long rows. Only absent trailing fields are
    # null here, so an explicit empty cell or a literal NA remains valid.
    short = table.iloc[:, -1].isna()
    if short.any():
        row = short.argmax()
        found = table.iloc[row].count()
        raise ValueError(f"Expected {len(header)} fields in line {row + 1}, saw {found}")

    data = table.iloc[1:].reset_index(drop=True)
    data.columns = header
    return data


def main(args_list=None):
    parser = make_arg_parser()
    args = parser.parse_args(args_list)

    from ..annotate import annotate_table, parse_annotation_specs

    raw_tokens = [
        piece.strip()
        for entry in args.predictors
        for piece in str(entry).split(",")
        if piece.strip()
    ]
    try:
        if not raw_tokens:
            raise ValueError("At least one --predictor spec is required")
        if args.predictor_info:
            info = Path(args.predictor_info).resolve()
            for option, path in (("--input", args.input), ("--out", args.out)):
                table = Path(path).resolve()
                if info == table or (info.exists() and table.exists() and info.samefile(table)):
                    parser.error("--predictor-info must be a different file from %s" % option)

        # Keep all input cells verbatim. Interpret missing markers only for
        # prediction, without replacing labels in the exported CSV.
        df = read_prediction_table(args.input)
        logger.info("Read %d rows, %d columns from %s",
                    len(df), len(df.columns), args.input)

        specs = []
        raw_specs = []
        for token in raw_tokens:
            expanded = parse_annotation_specs(token)
            specs.extend(expanded)
            raw_specs.extend([token] * len(expanded))

        inputs = df.copy(deep=False)
        prediction_inputs = {args.peptide_column, args.alleles_column} & set(df.columns)
        for column in prediction_inputs:
            inputs[column] = df[column].replace(["NaN", "nan", "NA", "N/A", "<NA>", "null"], None)
        annotated = annotate_table(
            inputs,
            specs,
            peptide_column=args.peptide_column,
            allele_column=args.alleles_column,
            overwrite=args.overwrite)

        outputs = {spec.output_column for spec in specs}
        if args.alleles_column:
            outputs.update(spec.resolved_best_allele_column() for spec in specs if spec.add_best_allele)
        for column in prediction_inputs - outputs:
            annotated[column] = df[column]
        serialized = _format_prediction_columns(annotated, specs)
        serialized.to_csv(args.out, index=False)
        print("Wrote: %s (%d rows, %d columns)"
              % (args.out, len(annotated), len(annotated.columns)))

        if args.predictor_info:
            _write_predictor_info(args.predictor_info, raw_specs, specs)
    except CLI_ERROR_TYPES as error:
        parser.error(predictor_error_message(error, raw_tokens or args.predictors))


if __name__ == "__main__":
    main()
