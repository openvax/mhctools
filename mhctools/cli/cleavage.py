"""JSON reporting for per-bond cleavage evidence."""

import json
import sys

from .errors import read_json_object, run_cli_boundary
from .formatting import format_table
from .help import HelpArgumentParser as ArgumentParser
from .outputs import staged_outputs, validate_output_paths

# Lightweight static compartment choices for tab-completion and --help without
# eagerly loading the cleavage catalog; verified against cleavage_compartments()
# in tests/test_peptidases.py.
CLEAVAGE_COMPARTMENTS = (
    "cytosol",
    "endosome",
    "er",
    "extracellular",
    "plasma",
    "serum",
)


def _format_models(models, *, stream=None):
    """Render the model catalog as a compact, aligned table."""
    headers = ("NAME", "ENZYME", "COMPARTMENTS", "EVIDENCE", "SCORE UNITS")
    rows = [
        (
            model.name,
            model.enzyme,
            ",".join(model.compartments),
            model.evidence,
            model.score_units or "-",
        )
        for model in models
    ]
    return format_table(headers, rows, stream=stream)


def _compartment_records(all_models, default_models):
    """Summarize each compartment's total/default model counts and enzymes."""
    default_names = {model.name for model in default_models}
    compartments = sorted({c for model in all_models for c in model.compartments})
    records = []
    for comp in compartments:
        matching = [model for model in all_models if comp in model.compartments]
        enzymes = sorted({model.enzyme for model in matching})
        records.append({
            "compartment": comp,
            "model_count": len(matching),
            "default_model_count": sum(
                1 for model in matching if model.name in default_names
            ),
            "enzymes": enzymes,
            "models": [model.name for model in matching],
        })
    return records


def _format_compartments(records, *, stream=None):
    """Render the compartment summary as a compact, aligned table."""
    headers = ("COMPARTMENT", "MODELS", "ENZYMES")
    rows = [
        (
            rec["compartment"],
            str(rec["model_count"]),
            ",".join(rec["enzymes"]),
        )
        for rec in records
    ]
    return format_table(headers, rows, stream=stream)


def _compact_report(predictions):
    """Build schema v4 with model metadata stored once per model name."""
    models = {}
    results = []
    for prediction in predictions:
        row = prediction.to_dict()
        model = row.pop("model")
        name = model["name"]
        if name in models and models[name] != model:
            raise ValueError("Conflicting metadata for cleavage model %r" % name)
        models[name] = model
        peptide = row.pop("peptide")
        results.append({"peptide": peptide, "model": name, **row})
    return {"schema_version": 4, "models": models, "results": results}


def _round_floats(value):
    """Round JSON float leaves to six significant digits without stringifying."""
    if isinstance(value, float):
        return float("%.6g" % value)
    if isinstance(value, dict):
        return {key: _round_floats(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [_round_floats(item) for item in value]
    return value


def make_parser():
    """Build the command parser without running predictions or probing assets."""
    parser = ArgumentParser(
        prog="mhctools cleavage",
        description="Report peptidase motif evidence and native model scores "
                    "per bond, as JSON.")
    parser.add_argument("--list-models", action="store_true",
                        help="List the curated cleavage models with their "
                             "enzymes, compartments and evidence, then exit "
                             "(combine with --compartment or --enzyme to filter)")
    parser.add_argument("--list-compartments", action="store_true",
                        help="List annotated enzyme compartments with model "
                             "counts and enzymes, then exit")
    parser.add_argument("--json", action="store_true",
                        help="With --list-models or --list-compartments, emit "
                             "machine-readable JSON instead of a table")
    parser.add_argument("--sequence", action="append", help="Canonical linear L-peptide; repeat for multiple inputs")
    parser.add_argument("--proforma", action="append",
                        help="HUPO-PSI ProForma 2.0 peptidoform (e.g. 'GP[Hydroxyl]L' "
                             "or '[Acetyl]-PEPTIDE-[Amidated]'); repeat for multiple inputs")
    parser.add_argument("--model", action="append",
                        help="Exact model name (see --list-models); repeat to "
                             "select multiple models. Defaults to every "
                             "always-available model for --compartment/--enzyme; "
                             "models needing a fetched asset (eramer-step) "
                             "must be named explicitly.")
    parser.add_argument("--enzyme", action="append",
                        help="Filter by enzyme gene symbol (case-insensitive, "
                             "e.g. 'F2' or 'CTSL'); repeatable. Works with both "
                             "prediction and --list-models.")
    parser.add_argument("--compartment",
                        choices=CLEAVAGE_COMPARTMENTS,
                        help="Filter enzyme locations: %s (see --list-compartments). "
                             "Works with both prediction and --list-models."
                             % ", ".join(CLEAVAGE_COMPARTMENTS))
    parser.add_argument("--n-term",
                        choices=("free", "acetylated", "pyroglutamyl", "formylated", "unknown"),
                        help="N-terminal chemistry of the input peptide "
                             "(default: free)")
    parser.add_argument("--c-term",
                        choices=("free", "amidated", "methyl_ester", "amc", "acc", "pna", "unknown"),
                        help="C-terminal chemistry of the input peptide "
                             "(default: free)")
    parser.add_argument("--source-id",
                        help="Identifier of the protein the peptide came from, "
                             "echoed back in the report")
    parser.add_argument("--source-start", type=int,
                        help="Offset of the peptide within --source-id, used "
                             "to report source coordinates "
                             "(default: 0)")
    parser.add_argument("--enzyme-state", action="append", default=[],
                        metavar="ENZYME=STATE",
                        help="Declare one enzyme's state, e.g. "
                             "'CPB2=active'; STATE is active, zymogen, "
                             "inactive or unknown. Repeat per enzyme.")
    parser.add_argument("--out", help="Write JSON to this path instead of stdout")
    parser.add_argument("--input", help="Batch JSON with named inputs and explicit scenarios")
    parser.add_argument("--html", help="Also write a self-contained batch evidence report")
    return parser


def main(argv=None):
    parser = make_parser()
    args = parser.parse_args(argv)

    from mhctools.peptide_input import PeptideInput
    from mhctools.peptidases import cleavage_models, predict_cleavage_many

    def _run():
        if args.input is not None:
            if (args.sequence or args.proforma or args.model or args.enzyme or args.compartment or
                    args.list_models or args.list_compartments or args.json or
                    args.n_term is not None or args.c_term is not None or args.source_id is not None or
                    args.source_start is not None or args.enzyme_state):
                parser.error("--input defines all batch inputs/scenarios and cannot be combined with scalar options")
            if args.html is not None and args.out is None:
                parser.error("--html requires --out to retain the machine-readable evidence")
            validate_output_paths(
                {"--input": args.input},
                {"--out": args.out, "--html": args.html},
            )
            from mhctools.cleavage_batch import predict_cleavage_batch, write_cleavage_batch

            request = read_json_object(args.input, label="Batch input")
            if request.get("schema_version") != 1:
                raise ValueError("Batch input requires schema_version 1")
            result = predict_cleavage_batch(
                request["inputs"], request["scenarios"],
                reference_panels=request.get("reference_panels", ()))
            if args.out is not None:
                with staged_outputs(args.out, args.html) as staged:
                    write_cleavage_batch(
                        result,
                        staged[args.out],
                        html_path=staged.get(args.html) if args.html is not None else None,
                    )
            else:
                print(json.dumps(result, indent=2, allow_nan=False))
            return 0
        if args.html is not None:
            parser.error("--html requires --input batch mode")
        if args.list_models and args.list_compartments:
            parser.error("--list-models and --list-compartments cannot be combined")
        if args.out is not None:
            validate_output_paths({}, {"--out": args.out})
        if args.list_compartments:
            if (args.sequence or args.proforma or args.model or args.enzyme or args.compartment or
                    args.n_term is not None or args.c_term is not None or
                    args.source_id is not None or args.source_start is not None or
                    args.enzyme_state):
                parser.error("--list-compartments cannot be combined with prediction or filter options")
            records = _compartment_records(
                cleavage_models(include_optional=True),
                cleavage_models(include_optional=False),
            )
            if not args.json and args.out is None:
                print(_format_compartments(records, stream=sys.stdout))
                return 0
            result = {
                "compartments": records,
                "schema_version": 2,
            }
        elif args.list_models:
            if (args.sequence or args.proforma or args.model or
                    args.n_term is not None or args.c_term is not None or
                    args.source_id is not None or args.source_start is not None or
                    args.enzyme_state):
                parser.error("--list-models cannot be combined with prediction options")
            models = cleavage_models(
                include_optional=True,
                enzyme=args.enzyme,
                compartment=args.compartment,
            )
            if not args.json and args.out is None:
                print(_format_models(models, stream=sys.stdout))
                return 0
            # Preserve the original machine-readable catalog shape. ``--out``
            # implies JSON, matching its longstanding "Write JSON" contract.
            result = {
                "models": [model.to_dict() for model in models],
                "schema_version": 2,
            }
        else:
            if not args.sequence and not args.proforma:
                parser.error("Provide --sequence, --proforma, --list-models, or --list-compartments")
            if args.proforma and args.sequence:
                parser.error("--proforma cannot be combined with --sequence")
            if args.proforma and (args.n_term is not None or args.c_term is not None):
                parser.error(
                    "--proforma already encodes terminal chemistry and cannot be "
                    "combined with --n-term or --c-term")
            try:
                source_start = (
                    args.source_start if args.source_start is not None else 0)
                states = {}
                for value in args.enzyme_state:
                    enzyme, state = value.split("=", 1)
                    if enzyme in states:
                        raise ValueError("Duplicate enzyme state for %s" % enzyme)
                    states[enzyme] = state
                if args.proforma:
                    inputs = [
                        PeptideInput.from_proforma(
                            text,
                            source_sequence_name=args.source_id,
                            source_start=source_start,
                        )
                        for text in args.proforma
                    ]
                else:
                    n_term = args.n_term if args.n_term is not None else "free"
                    c_term = args.c_term if args.c_term is not None else "free"
                    inputs = [
                        PeptideInput(
                            seq, n_term, c_term,
                            source_sequence_name=args.source_id,
                            source_start=source_start,
                        )
                        for seq in args.sequence
                    ]
                predictions = predict_cleavage_many(
                    inputs,
                    models=args.model,
                    compartment=args.compartment,
                    enzyme=args.enzyme,
                    enzyme_states=states,
                )
                result = _compact_report(predictions)
            except BrokenPipeError:
                raise
            except Exception as error:
                # Deliberately broad: external asset loaders (e.g. openpyxl)
                # may raise package-specific exceptions that should exit cleanly.
                parser.error(str(error))

        output = json.dumps(
            _round_floats(result), indent=2, allow_nan=False) + "\n"
        if args.out is not None:
            with staged_outputs(args.out) as staged:
                staged[args.out].write_text(output, encoding="utf-8")
        else:
            print(output, end="")
        return 0

    return run_cli_boundary(parser, _run)
