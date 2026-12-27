"""Command-line entry point for route-aware vaccine processing reports."""

from .errors import run_cli_boundary
from .help import HelpArgumentParser as ArgumentParser
from pathlib import Path


def make_parser():
    """Build the command parser without running predictions or probing assets."""
    parser = ArgumentParser(
        prog="mhctools vaccine-report",
        description=(
            "Generate a timestamped, route-aware peptide cleavage and MHC-window "
            "report from structured JSON input."
        ),
    )
    parser.add_argument("--input", required=True, help="Vaccine report schema JSON")
    parser.add_argument(
        "--output-dir", required=True,
        help="Base directory; a date/time-stamped child directory is created",
    )
    parser.add_argument(
        "--max-mhc-windows", type=int, default=10,
        help="Maximum displayed windows per MHC class and construct (default: 10)",
    )
    return parser


def main(argv=None):
    parser = make_parser()
    args = parser.parse_args(argv)

    from ..vaccine_report import VaccineReportInput, generate_vaccine_report

    def _run():
        report = VaccineReportInput.from_json(args.input)
        output = generate_vaccine_report(
            report, Path(args.output_dir), maximum_mhc_windows=args.max_mhc_windows
        )
        print(output)
        return 0

    return run_cli_boundary(parser, _run)


if __name__ == "__main__":
    main()
