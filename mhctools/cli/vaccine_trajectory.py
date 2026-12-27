"""JSON interface to explicitly parameterized SLP/mRNA pMHC scenarios."""

import json
from pathlib import Path

from .errors import read_json_object, run_cli_boundary
from .help import HelpArgumentParser as ArgumentParser
from .outputs import staged_outputs, validate_output_paths


def make_parser():
    """Build the command parser without running predictions or probing assets."""
    parser = ArgumentParser(
        prog="mhctools vaccine-trajectory",
        description="Conditional local SLP/secreted-mRNA trajectories to APC pMHC; requires explicit kinetics.")
    parser.add_argument("--input", required=True, help="Trajectory schema JSON, including observation times")
    parser.add_argument(
        "--output", "--out", dest="output", required=True,
        help="Output JSON with curves and full mechanism/assumption audit")
    parser.add_argument("--report", help="Optional new Markdown report with dose, presentation exposure and missing inputs")
    return parser


def main(argv=None):
    parser = make_parser()
    args = parser.parse_args(argv)

    from ..vaccine_trajectory import (
        VaccineTrajectoryInput, simulate_vaccine_trajectory,
    )
    from ..vaccine_windows import fragment_cleavage_table
    from ..vaccine_trajectory_report import format_vaccine_trajectory_report

    def _run():
        validate_output_paths(
            {"--input": args.input},
            {"--output": args.output, "--report": args.report},
        )
        paths = [Path(args.output)] + ([Path(args.report)] if args.report is not None else [])
        for path in paths:
            if path.exists():
                raise FileExistsError("Output already exists: %s" % path)
        value = read_json_object(args.input, label="Trajectory input")
        model = VaccineTrajectoryInput.from_dict(value)
        sequence = model.validate().sequence
        output = simulate_vaccine_trajectory(
            model, value["times_hours"], fragment_cleavage_table(sequence, value.get("cleavage_assessments", [])))
        rendered_report = (
            format_vaccine_trajectory_report(output)
            if args.report is not None else None
        )
        with staged_outputs(args.output, args.report) as staged:
            with staged[args.output].open("w", encoding="utf-8") as stream:
                json.dump(output, stream, indent=2, allow_nan=False)
                stream.write("\n")
            if args.report is not None and rendered_report is not None:
                staged[args.report].write_text(rendered_report, encoding="utf-8")
        print(args.output)
        if args.report is not None:
            print(args.report)
        return 0

    return run_cli_boundary(parser, _run)


if __name__ == "__main__":
    main()
