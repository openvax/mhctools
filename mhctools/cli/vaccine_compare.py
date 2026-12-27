"""Compare existing vaccine trajectory results with explicit endpoint matching."""

import hashlib
import json
from pathlib import Path

from .errors import run_cli_boundary
from .help import HelpArgumentParser as ArgumentParser
from .outputs import staged_outputs, validate_output_paths


def make_parser():
    """Build the command parser without running predictions or probing assets."""
    parser = ArgumentParser(description=__doc__, prog="mhctools vaccine-compare")
    parser.add_argument(
        "--input", required=True, action="extend", nargs="+",
        help="Two or more trajectory RESULT JSON files, in display order (repeatable)")
    parser.add_argument(
        "--output", "--out", dest="output", required=True,
        help="New comparison JSON")
    parser.add_argument("--report", required=True, help="New readable Markdown comparison")
    return parser


def main(argv=None):
    parser = make_parser()
    args = parser.parse_args(argv)

    from ..vaccine_trajectory_report import compare_vaccine_trajectories, format_vaccine_comparison_report

    def _run():
        validate_output_paths(
            {f"--input[{i}]": path for i, path in enumerate(args.input)},
            {"--output": args.output, "--report": args.report},
        )
        outputs = [Path(args.output), Path(args.report)]
        for path in outputs:
            if path.exists():
                raise FileExistsError("Output already exists: %s" % path)
        raw_inputs = [Path(path).read_bytes() for path in args.input]
        parsed_inputs = []
        for path, data in zip(args.input, raw_inputs, strict=True):
            obj = json.loads(data)
            if not isinstance(obj, dict):
                raise ValueError(
                    f"Input {path} must be a JSON object, got {type(obj).__name__}")
            parsed_inputs.append(obj)
        comparison = compare_vaccine_trajectories(parsed_inputs)
        comparison["input_files"] = [{"path": path, "sha256": hashlib.sha256(data).hexdigest()}
                                     for path, data in zip(args.input, raw_inputs, strict=True)]
        rendered_report = format_vaccine_comparison_report(comparison)
        with staged_outputs(args.output, args.report) as staged:
            with staged[args.output].open("w", encoding="utf-8") as stream:
                json.dump(comparison, stream, indent=2, allow_nan=False)
                stream.write("\n")
            staged[args.report].write_text(rendered_report, encoding="utf-8")
        print(args.report)
        return 0

    return run_cli_boundary(parser, _run)


if __name__ == "__main__":
    main()
