# Copyright (c) 2026 Mount Sinai School of Medicine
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

"""CLI commands for discovering and fetching predictor artifacts."""

import contextlib
import json
import logging
import sys

from .errors import CLI_ERROR_TYPES, cli_error_message
from .formatting import display_version, format_table, print_model_identities
from .help import HelpArgumentParser as ArgumentParser


@contextlib.contextmanager
def _configure_fetch_logging():
    """Emit INFO/WARNING progress from mhctools fetchers to stderr when unconfigured."""
    logger = logging.getLogger("mhctools")
    has_real_handler = any(
        not isinstance(handler, logging.NullHandler)
        for handler in logger.handlers
    )
    if has_real_handler:
        yield
        return
    handler = logging.StreamHandler(sys.stderr)
    handler.setLevel(logging.INFO)
    handler.setFormatter(logging.Formatter("%(message)s"))
    previous_level = logger.level
    logger.addHandler(handler)
    if logger.level == logging.NOTSET or logger.level > logging.INFO:
        logger.setLevel(logging.INFO)
    try:
        yield
    finally:
        logger.removeHandler(handler)
        logger.setLevel(previous_level)


def _print_table(statuses):
    headers = ("NAME", "STATUS", "MANAGER", "ARTIFACT", "FETCHABLE")
    rows = [
        (
            status.name,
            status.status,
            status.manager,
            display_version(status.version),
            "yes" if status.fetchable else "no",
        )
        for status in statuses
    ]
    print(format_table(headers, rows, stream=sys.stdout))
    print_model_identities(statuses)
    installed = [status for status in statuses
                 if status.status == "ready" and status.path]
    if installed:
        print("\nInstalled paths")
        for status in installed:
            print("%s: %s" % (status.name, status.path))
    notes = [status for status in statuses
             if status.status != "ready" and status.detail]
    if notes:
        print("\nArtifact diagnostics" if any(s.status != "missing" for s in notes)
              else "\nMissing artifacts")
        for status in notes:
            print("%s: %s" % (status.name, status.detail))


def make_ls_parser():
    """Build the command parser without running predictions or probing assets."""
    parser = ArgumentParser(
        prog="mhctools ls",
        description="Locate predictor artifacts without launching workers. Show software "
                    "and weight versions separately. Use --json for full SHA-256 digests.",
    )
    parser.add_argument("name", nargs="*", help="Optional artifact names")
    parser.add_argument(
        "--versions", action="store_true",
        help="List all managed versions of one DTU tool, including those shadowed by PATH")
    parser.add_argument(
        "--data-dir",
        "--cache-root",
        dest="data_dir",
        help="Override MHCTOOLS_DATA_DIR / OPENVAX_DATA_CACHE for mhctools-managed artifacts")
    parser.add_argument(
        "--json", action="store_true", help="Emit machine-readable JSON")
    parser.add_argument(
        "--models", action="store_true",
        help="List the per-pMHC model catalog (mixtcrpred only)")
    parser.add_argument(
        "--downloaded", action="store_true",
        help="With --models, show only locally available weights")
    parser.add_argument(
        "--high-confidence", action="store_true",
        help="With --models, show only upstream high-confidence models")
    parser.add_argument(
        "--non-specific", action="store_true",
        help="With --models, list catalog models with non-specific "
             "group/haplotype/serotype MHC targets instead of single-allele "
             "models")
    return parser


def print_model_catalog(
        mixtcrpred_path=None,
        data_dir=None,
        downloaded=False,
        high_confidence=False,
        json_output=False,
        non_specific=False):
    """Print the MixTCRpred model catalog for ``mhctools ls mixtcrpred --models``."""
    from ..mixtcrpred import model_catalog, non_specific_model_catalog

    if non_specific:
        models = non_specific_model_catalog(mixtcrpred_path, data_dir=data_dir)
    else:
        models = model_catalog(mixtcrpred_path, data_dir=data_dir)
    if downloaded:
        models = tuple(model for model in models if model.status == "ready")
    if high_confidence:
        models = tuple(model for model in models if model.high_confidence)
    if json_output:
        print(json.dumps([model.to_dict() for model in models], indent=2))
        return
    if non_specific:
        headers = (
            "MODEL", "PEPTIDE", "MHC_TARGET", "TARGET_KIND", "UPSTREAM_MHC",
            "CLASS", "SPECIES", "TRAINING", "AUC", "CONFIDENCE", "STATUS",
            "MANAGER", "PATH")
        rows = [(
            model.name,
            model.peptide,
            model.mhc_target,
            model.mhc_target_kind,
            model.upstream_mhc,
            model.mhc_class,
            model.host_species,
            str(model.training_tcrs),
            "%.3f" % model.auc_5fold,
            "high" if model.high_confidence else "low",
            model.status,
            model.manager,
            model.path,
        ) for model in models]
    else:
        headers = (
            "MODEL", "PEPTIDE", "MHC", "CLASS", "SPECIES", "TRAINING",
            "AUC", "CONFIDENCE", "STATUS", "MANAGER", "PATH")
        rows = [(
            model.name,
            model.peptide,
            model.allele,
            model.mhc_class,
            model.host_species,
            str(model.training_tcrs),
            "%.3f" % model.auc_5fold,
            "high" if model.high_confidence else "low",
            model.status,
            model.manager,
            model.path,
        ) for model in models]
    print(format_table(headers, rows, stream=sys.stdout))


def ls_main(args_list=None):
    """Run ``mhctools ls``."""
    parser = make_ls_parser()
    args = parser.parse_args(args_list)

    from ..artifacts import list_artifacts
    if args.versions:
        if len(args.name) != 1 or any((
                args.models, args.downloaded, args.high_confidence, args.non_specific)):
            parser.error("--versions requires one DTU tool name and no model filters")
        from ..dtu import dtu_installations
        try:
            statuses = dtu_installations(args.name[0], args.data_dir)
        except CLI_ERROR_TYPES as error:
            parser.error(cli_error_message(error))
        if args.json:
            print(json.dumps([status.to_dict() for status in statuses], indent=2))
        else:
            _print_table(statuses)
        return
    if args.models:
        if [name.lower() for name in args.name] != ["mixtcrpred"]:
            parser.error("--models requires exactly: mhctools ls mixtcrpred")
        try:
            print_model_catalog(
                data_dir=args.data_dir,
                downloaded=args.downloaded,
                high_confidence=args.high_confidence,
                json_output=args.json,
                non_specific=args.non_specific,
            )
        except (OSError, RuntimeError, ValueError) as error:
            parser.error(str(error))
        return
    if args.downloaded or args.high_confidence or args.non_specific:
        parser.error("--downloaded/--high-confidence/--non-specific require --models")
    try:
        statuses = list_artifacts(args.name or None, data_dir=args.data_dir)
    except CLI_ERROR_TYPES as error:
        # Same contract as fetch: ls walks candidate install trees and imports
        # optional backends, so an unreadable symlink or a missing optional
        # dependency must not escape as a traceback and exit 1.
        parser.error(cli_error_message(error))
    if args.json:
        print(json.dumps([status.to_dict() for status in statuses], indent=2))
    else:
        _print_table(statuses)


def make_install_parser():
    """Build the offline installation parser."""
    parser = ArgumentParser(
        prog="mhctools install",
        description="Install local files without network access or program execution.")
    parser.add_argument("name", help="iedb-foreignness, self-dissimilarity, mhcprime, hlaiipred, "
                        "prepibind, neoag-gbm, itcell, netmhc, netmhcpan, netmhciipan, netmhccons, "
                        "netmhcstabpan or netchop")
    parser.add_argument("archive", nargs="?", metavar="SOURCE",
                        help="Pinned FASTA, model directory or DTU tar archive. "
                        "Omit for the bundled neoag-gbm and itcell models.")
    parser.add_argument("--data-archive", help="Matching tar archive for a separate data/ directory")
    parser.add_argument("--version", help="Require this exact revision or DTU release including its letter suffix")
    parser.add_argument("--data-dir", help="Override the MHCTools data directory")
    parser.add_argument("--json", action="store_true", help="Emit a JSON installation record")
    return parser


def install_main(args_list=None):
    parser = make_install_parser()
    args = parser.parse_args(args_list)
    from ..artifacts import install
    try:
        status = install(args.name, args.archive, version=args.version,
                         data_archive=args.data_archive, data_dir=args.data_dir)
    except CLI_ERROR_TYPES as error:
        parser.error(cli_error_message(error))
    if args.json:
        print(json.dumps(status.to_dict(), indent=2))
    else:
        _print_table([status])


def make_uninstall_parser():
    """Build the managed release removal parser."""
    parser = ArgumentParser(
        prog="mhctools uninstall",
        description="Remove one managed DTU release. Manual installations are left alone.")
    parser.add_argument("name", help="DTU tool name")
    parser.add_argument("--version", required=True, help="Exact installed release shown by ls --versions")
    parser.add_argument("--data-dir", help="Override the MHCTools data directory")
    return parser


def uninstall_main(args_list=None):
    parser = make_uninstall_parser()
    args = parser.parse_args(args_list)
    from ..dtu import uninstall
    try:
        removed = uninstall(args.name, args.version, data_dir=args.data_dir)
    except CLI_ERROR_TYPES as error:
        parser.error(cli_error_message(error))
    print("Removed %s %s from %s" % (removed.name, removed.version, removed.install_path))


def make_fetch_parser():
    """Build the command parser without running predictions or probing assets."""
    parser = ArgumentParser(
        prog="mhctools fetch",
        description="Install pinned predictor data or verify a packaged model.",
    )
    parser.add_argument("name", help="Artifact or predictor name")
    parser.add_argument(
        "--version",
        help="Upstream artifact release or pinned revision to fetch; this is "
             "not the mhctools version. Defaults to the revision this "
             "mhctools release was tested against.")
    parser.add_argument(
        "--data-dir",
        "--cache-root",
        dest="data_dir",
        help="Override MHCTOOLS_DATA_DIR / OPENVAX_DATA_CACHE for mhctools-managed artifacts")
    parser.add_argument(
        "--accept-license",
        action="store_true",
        help="Confirm acceptance when an upstream license requires it")
    parser.add_argument(
        "--runtime", action="store_true",
        help="Also fetch pinned Python inference code for mhcprime, hlaiipred or prepibind. "
             "Install the matching Python extra separately.")
    selection = parser.add_mutually_exclusive_group()
    selection.add_argument(
        "--model", dest="models", action="append", metavar="NAME",
        help="Fetch one model weight; repeat for multiple models "
             "(mixtcrpred only)")
    selection.add_argument(
        "--all-models", action="store_true",
        help="Fetch every available model weight (mixtcrpred only)")
    selection.add_argument(
        "--high-confidence", action="store_true",
        help="Fetch upstream's high-confidence weights (mixtcrpred only)")
    parser.add_argument(
        "--allow-non-specific", action="store_true",
        help="Allow fetching MixTCRpred models with non-specific "
             "group/haplotype/serotype MHC targets (mixtcrpred only)")
    parser.add_argument(
        "--json", action="store_true", help="Emit machine-readable JSON")
    return parser


def fetch_main(args_list=None):
    """Run ``mhctools fetch``."""
    parser = make_fetch_parser()
    args = parser.parse_args(args_list)

    from ..artifacts import fetch
    try:
        fetch_kwargs = dict(
            version=args.version,
            data_dir=args.data_dir,
            accept_license=args.accept_license,
            models=args.models,
            all_models=args.all_models,
            high_confidence=args.high_confidence,
        )
        if args.runtime:
            fetch_kwargs["runtime"] = True
        if args.allow_non_specific:
            fetch_kwargs["include_non_specific"] = True
        with _configure_fetch_logging():
            status = fetch(args.name, **fetch_kwargs)
    except CLI_ERROR_TYPES as error:
        # Every expected failure exits 2 with one error: line. Catching only
        # RuntimeError/ValueError let an OSError from the data directory, or
        # a CalledProcessError, escape as a traceback and exit 1.
        parser.error(cli_error_message(error))
    if args.json:
        print(json.dumps(status.to_dict(), indent=2))
    else:
        _print_table([status])
