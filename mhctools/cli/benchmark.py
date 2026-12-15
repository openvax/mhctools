"""Evaluate supplied measurements and predictions without merging assay scales."""

from .help import HelpArgumentParser as ArgumentParser
import json
from pathlib import Path


#: Single source of truth mapping a --reference-cleavage choice to its packaged
#: data file, so the two can never drift apart.
REFERENCE_PANELS = {
    "starter": "cleavage_reference.json",
    "serum": "serum_cleavage_reference.json",
    "intracellular": "intracellular_cleavage_reference.json",
    "inflammatory": "inflammatory_cleavage_reference.json",
}


def make_parser():
    """Build the command parser without running predictions or probing assets."""
    parser = ArgumentParser(
        prog="mhctools benchmark",
        description="Evaluate supplied measurements and predictions without "
                    "merging assay scales. Writes a JSON report.")
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--input", help="JSON containing measurements and predictions or --model inputs")
    mode.add_argument("--lineage-inventory", action="store_true",
                      help="Report the curated model/dataset relationship "
                           "inventory and exit")
    mode.add_argument("--reference-cleavage", nargs="?", const="starter", choices=tuple(REFERENCE_PANELS),
                      help="Run a source-linked reproduction panel (default: starter)")
    parser.add_argument("--model", action="append", help="Run an exact cleavage model against site records")
    parser.add_argument("--evaluation", choices=("external_validation", "reproduction"), default="external_validation",
                       help="How to label the run for --input data "
                            "(default: %(default)s). --reference-cleavage "
                            "is always reproduction.")
    parser.add_argument("--out", help="Write JSON to this path instead of stdout")
    return parser


def main(argv=None):
    parser = make_parser()
    args = parser.parse_args(argv)

    from mhctools._resources import load_json_resource
    from mhctools.benchmark import (
        AssayMeasurement, BenchmarkPrediction, ModelLineage, evaluate_benchmark,
        model_lineage_inventory, predict_cleavage_measurements,
    )
    try:
        if args.lineage_inventory:
            if args.model:
                parser.error("--model cannot be combined with --lineage-inventory")
            result = model_lineage_inventory()
        else:
            if args.reference_cleavage:
                filename = REFERENCE_PANELS[args.reference_cleavage]
                data = load_json_resource(filename)
                evaluation = "reproduction"
            else:
                data = json.loads(Path(args.input).read_text())
                evaluation = args.evaluation
            measurements = [AssayMeasurement(**m) for m in data["measurements"]]
            if args.model and data.get("predictions"):
                parser.error("Choose supplied predictions or --model, not both")
            if args.model or args.reference_cleavage:
                predictions = predict_cleavage_measurements(measurements, args.model or data["models"])
            else:
                predictions = [BenchmarkPrediction(**p) for p in data.get("predictions", [])]
            lineages = [ModelLineage(**x) for x in data.get("lineages", [])]
            result = evaluate_benchmark(measurements, predictions, lineages, evaluation, data.get("requested_domains", ()))
            if args.reference_cleavage:
                result["dataset_notice"] = data["notice"]
        output = json.dumps(result, indent=2, allow_nan=False) + "\n"
        if args.out:
            Path(args.out).write_text(output)
        else:
            print(output, end="")
    except (ValueError, TypeError, KeyError, OSError) as error:
        parser.error(str(error))
