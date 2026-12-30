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

import csv

from .outputs import staged_outputs, validate_output_paths

from .help import HelpArgumentParser as ArgumentParser

from ..annotation_fields import output_field_tokens
from ..logging import get_logger
from .args import _cls_accepts, _complete_predictor_names, _parse_num_workers, resolve_predictor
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
        help="Input CSV (.csv, .bz2, .gz). Each row must match the header width. "
             "class1-presentation uses optional n_flank, c_flank and alt_tpm columns. "
             "Blank alt_tpm cells use the RNA-free model.")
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
            "Column holding the row's allele(s), e.g. --alleles-column allele. "
            "No default. Multiple alleles per cell "
            "may be separated by whitespace, comma, or semicolon. Omit for "
            "allele-free predictors."))
    predictor_action = parser.add_argument(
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
            "of: %s. Compare exact releases with 'netmhcpan42c-el netmhcpan42f-el' "
            "or 'netmhciipan43h netmhciipan43k'. "
            "Other examples include 'calis weirdo', 'mhcflurry', or "
            "'netmhcpan42-ba:netmhcpan4.2.ba:affinity'."
            % ", ".join(output_field_tokens())))
    setattr(predictor_action, "completer", _complete_predictor_names)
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
    parser.add_argument(
        "--device",
        "--mhc-device",
        dest="device",
        default=None,
        help="Execution device override ('auto', 'cuda', 'cuda:<idx>', 'mps', "
             "'cpu', or 'cpu:<workers>'). Defaults to 'auto' (or $MHCTOOLS_DEVICE).")
    parser.add_argument(
        "--num-workers",
        "--mhc-num-workers",
        dest="num_workers",
        type=_parse_num_workers,
        default=None,
        help="Worker count override ('auto' or positive integer) for "
             "multi-process CPU or multi-GPU predictors. Defaults to 'auto' "
             "(or $MHCTOOLS_NUM_WORKERS).")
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

    # pandas-stubs omits the compression-aware stream helper.
    from pandas.io.common import get_handle  # ty: ignore[import-not-found]

    # csv.reader distinguishes physical blank lines ([]) from a quoted
    # empty field ([""]). Keep compression and newline handling in pandas.
    with get_handle(
            path, "r", encoding="utf-8-sig", compression="infer") as stream:
        reader = csv.reader(stream.handle, strict=True)
        try:
            header = next((row for row in reader if row), None)
            if not header:
                raise ValueError(f"{path}: missing CSV header")
            if len(set(header)) != len(header):
                raise ValueError(f"{path}: duplicate CSV column names")
            rows = []
            for row in reader:
                if not row:
                    continue
                if len(row) != len(header):
                    raise ValueError(
                        f"Expected {len(header)} fields in line {reader.line_num}, saw {len(row)}")
                rows.append(row)
        except csv.Error as error:
            raise ValueError(f"{path}: invalid CSV at line {reader.line_num}: {error}") from error
    return pd.DataFrame(rows, columns=header, dtype=str)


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
        validate_output_paths(
            {"--input": args.input},
            {"--out": args.out, "--predictor-info": args.predictor_info})

        # Keep all input cells verbatim. Interpret missing markers only for
        # prediction, without replacing labels in the exported CSV.
        df = read_prediction_table(args.input)
        logger.info("Read %d rows, %d columns from %s",
                    len(df), len(df.columns), args.input)

        specs = []
        raw_specs = []
        predictor_names = []
        for token in raw_tokens:
            expanded = parse_annotation_specs(
                token,
                device=args.device,
                num_workers=args.num_workers,
            )
            specs.extend(expanded)
            raw_specs.extend([token] * len(expanded))
            predictor_names.append(token.split(":", 1)[0].strip().lower())

        resolved = {name: resolve_predictor(name) for name in dict.fromkeys(predictor_names)}
        if args.device is not None:
            if not str(args.device).strip():
                raise ValueError("--device must be a non-empty string")
            if not any(_cls_accepts(resolved[n], "device") for n in resolved):
                raise ValueError(
                    f"--device is not supported by selected predictor(s): "
                    f"{', '.join(resolved)}"
                )
        if args.num_workers is not None and not any(
            _cls_accepts(resolved[n], "num_workers")
            or _cls_accepts(resolved[n], "process_limit")
            for n in resolved
        ):
            raise ValueError(
                f"--num-workers is not supported by selected predictor(s): "
                f"{', '.join(resolved)}"
            )

        inputs = df.copy(deep=False)
        from .._validation import is_missing_csv_marker

        consumed_columns = {
            args.peptide_column,
            args.alleles_column,
            "n_flank",
            "c_flank",
            "reference_peptide",
            "variant_position",
            "abundance",
            "peptide_tpm",
            "tpm",
            "alt_tpm",
            "tcr",
        }
        prediction_inputs = {col for col in consumed_columns if col and col in df.columns}
        for column in prediction_inputs:
            inputs[column] = df[column].map(
                lambda value: None if is_missing_csv_marker(value) else value
            )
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
        with staged_outputs(args.out, args.predictor_info) as staged:
            serialized.to_csv(staged[args.out], index=False)
            if args.predictor_info:
                _write_predictor_info(staged[args.predictor_info], raw_specs, specs)
        print("Wrote: %s (%d rows, %d columns)"
              % (args.out, len(annotated), len(annotated.columns)))

        if args.predictor_info:
            print("Wrote predictor info: %s" % args.predictor_info)
    except CLI_ERROR_TYPES as error:
        parser.error(predictor_error_message(error, raw_tokens or args.predictors))


if __name__ == "__main__":
    main()
