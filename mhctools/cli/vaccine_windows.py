"""Assess each candidate vaccine window and every supplied scored core."""

import csv
import hashlib
import json
from pathlib import Path

from .errors import run_cli_boundary
from .help import HelpArgumentParser as ArgumentParser
from .outputs import staged_outputs, validate_output_paths


def make_parser():
    """Build the command parser without running predictions or probing assets."""
    parser = ArgumentParser(prog="mhctools vaccine-windows", description=__doc__)
    parser.add_argument("--input", required=True, help="Window schema JSON with explicit kinetic profiles")
    parser.add_argument(
        "--output", "--out", dest="output", required=True,
        help="New JSON with full per-core trajectory audits")
    parser.add_argument("--table", required=True, help="New per-core CSV")
    parser.add_argument("--report", required=True, help="New readable Markdown report")
    return parser


def main(argv=None):
    parser = make_parser()
    args = parser.parse_args(argv)

    from ..vaccine_windows import assess_vaccine_windows, format_vaccine_window_report, vaccine_window_rows

    def _run():
        validate_output_paths(
            {"--input": args.input},
            {"--output": args.output, "--table": args.table, "--report": args.report},
        )
        paths = [Path(args.output), Path(args.table), Path(args.report)]
        for path in paths:
            if path.exists():
                raise FileExistsError("Output already exists: %s" % path)
        data = Path(args.input).read_bytes()
        parsed = json.loads(data)
        if not isinstance(parsed, dict):
            raise ValueError(
                f"Window input must be a JSON object, got {type(parsed).__name__}")
        result = assess_vaccine_windows(parsed)
        result["input_file"] = {"path": args.input, "sha256": hashlib.sha256(data).hexdigest()}
        rows = vaccine_window_rows(result)
        rendered_report = format_vaccine_window_report(result)
        with staged_outputs(args.output, args.table, args.report) as staged:
            with staged[args.output].open("w", encoding="utf-8") as stream:
                json.dump(result, stream, indent=2, allow_nan=False)
                stream.write("\n")
            with staged[args.table].open("w", encoding="utf-8", newline="") as stream:
                writer = csv.DictWriter(stream, fieldnames=list(rows[0]) if rows else ["candidate_id", "status"])
                writer.writeheader()
                writer.writerows(rows)
            staged[args.report].write_text(rendered_report, encoding="utf-8")
        print(args.report)
        return 0

    return run_cli_boundary(parser, _run)


if __name__ == "__main__":
    main()
