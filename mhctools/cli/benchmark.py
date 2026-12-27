"""Evaluate supplied measurements and predictions without merging assay scales."""

from .errors import read_json_object, run_cli_boundary
from .help import HelpArgumentParser as ArgumentParser
from .outputs import staged_outputs, validate_output_paths
import json


#: Single source of truth mapping a --reference-cleavage choice to its packaged
#: data file, so the two can never drift apart.
REFERENCE_PANELS = {
    "starter": "cleavage_reference.json",
    "serum": "serum_cleavage_reference.json",
    "intracellular": "intracellular_cleavage_reference.json",
    "inflammatory": "inflammatory_cleavage_reference.json",
    "coagulation": "coagulation_cleavage_reference.json",
}


CHECKPOINT_COHORTS = (
    "human-i-ms",
    "human-ii-ms",
    "human-binding",
    "human-ic50-1000",
    "prepibind-ic50-500",
    "prepibind-ic50-1000",
)


def make_parser():
    """Build the command parser without running predictions or probing assets."""
    parser = ArgumentParser(
        prog="mhctools benchmark",
        description="Evaluate supplied measurements and predictions without "
                    "merging assay scales. Writes a JSON report.")
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--input", help="JSON containing measurements and predictions or --model inputs")
    mode.add_argument("--fetch-checkpoints", action="store_true",
                      help="Fetch the verified checkpoint benchmark data, without downloading model weights")
    mode.add_argument("--audit-checkpoints", action="store_true",
                      help="Rebuild all subsets from pinned sources (about 804 MiB on the first run)")
    mode.add_argument("--checkpoint-cohort", metavar="NAME", choices=CHECKPOINT_COHORTS,
                      help="Compare installed models on %s" % ", ".join(CHECKPOINT_COHORTS))
    parser.add_argument(
        "--data-dir",
        "--cache-root",
        dest="data_dir",
        help="Data root for checkpoint benchmarks and model installations")
    mode.add_argument("--lineage-inventory", action="store_true",
                      help="Report the curated model/dataset relationship "
                           "inventory and exit")
    mode.add_argument("--reference-cleavage", nargs="?", const="starter", choices=tuple(REFERENCE_PANELS),
                      help="Run a source-linked reproduction panel (default: starter)")
    parser.add_argument("--model", action="append", help="Choose compatible checkpoint models or cleavage models (repeatable)")
    parser.add_argument("--evaluation", choices=("external_validation", "reproduction"), default=None,
                       help="How to label the run for --input data "
                            "(default: external_validation). --reference-cleavage "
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

    def _run():
        if args.out is not None:
            validate_output_paths({"--input": args.input}, {"--out": args.out})
        if args.data_dir is not None and not (args.fetch_checkpoints or args.audit_checkpoints or args.checkpoint_cohort):
            parser.error("--data-dir applies to checkpoint benchmarks")
        if args.fetch_checkpoints or args.audit_checkpoints or args.checkpoint_cohort:
            from mhctools.checkpoint_audit import audit_checkpoint_benchmark, checkpoint_benchmark_path
            from mhctools.checkpoint_benchmark import evaluate_checkpoint_benchmark
            if args.evaluation or (args.model and not args.checkpoint_cohort):
                parser.error("Checkpoint cohorts have fixed evaluations. Only --checkpoint-cohort accepts --model.")
            if args.fetch_checkpoints:
                result = {"path": str(checkpoint_benchmark_path(args.data_dir, download=True))}
            elif args.audit_checkpoints:
                result = audit_checkpoint_benchmark(args.data_dir)
            else:
                result = evaluate_checkpoint_benchmark(args.checkpoint_cohort, args.model, args.data_dir)
        elif args.lineage_inventory:
            if args.model:
                parser.error("--model cannot be combined with --lineage-inventory")
            if args.evaluation is not None:
                parser.error("--evaluation cannot be combined with --lineage-inventory")
            result = model_lineage_inventory()
        else:
            if args.reference_cleavage:
                filename = REFERENCE_PANELS[args.reference_cleavage]
                data = load_json_resource(filename)
                evaluation = "reproduction"
            else:
                data = read_json_object(args.input, label="Benchmark input")
                evaluation = args.evaluation or "external_validation"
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
        if args.out is not None:
            with staged_outputs(args.out) as staged:
                staged[args.out].write_text(output, encoding="utf-8")
        else:
            print(output, end="")
        return 0

    return run_cli_boundary(parser, _run)
