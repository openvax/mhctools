# Copyright (c) 2014-2017. Mount Sinai School of Medicine
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#       http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

"""Base class for MHC predictors invoked via external command-line tools."""

from __future__ import annotations

from collections import defaultdict
from collections.abc import Callable, Iterable
from contextlib import suppress
from copy import copy
from dataclasses import replace
from inspect import Parameter, signature
import logging
import os
import re
import shutil
from subprocess import CalledProcessError, check_output
import tempfile
from typing import Any, Literal

from ._validation import require_items, require_type, sequence_list
from .allele_formats import format_allele, netmhc_allele_name, prefer_allele_spelling
from .allele_normalization import (
    normalize_allele_name,
    normalize_allele_name_or_raw,
    AlleleParseError,
    AlleleIdentityError,
    allele_identity_provenance,
    native_allele_identity,
)

from .base_predictor import BasePredictor, DEFAULT_CLASS_I_PEPTIDE_LENGTHS
from .hardware import MIB, PredictorCapabilities, plan_execution
from .mhcseqs_alleles import (
    MHCSEQS_CLI_PREFIX,
    MHCSEQS_HLAPSEUDO_PREFIX,
    MHCSEQS_HLASEQ_PREFIX,
    ResolvedMhcseqsAllele,
    extract_threshold_dir,
    has_threshold_files,
    mhcseqs_cli_token,
)
from .optional_backend import ModelIdentity
from .unsupported_allele import UnsupportedAllele
from .process_helpers import (
    DeferredOutputFile,
    run_command,
    run_multiple_commands_redirect_stdout,
)
from .cleanup_context import CleanupFiles
from .input_file_formats import create_input_peptides_files
from .binding_prediction_collection import BindingPredictionCollection
from .pred import Kind, PeptideResult, Prediction, peptide_results_dataframe
from .rank_calibration import resolve_rank_calibrator

logger = logging.getLogger(__name__)

# Upper bound on how many alleles the "auto" policy will pack into one
# predictor invocation. Batching amortizes the per-process startup cost
# (~100ms for netMHCpan) across alleles, but the marginal cost of an extra
# allele in a running process is small (~15ms), so the benefit saturates
# quickly. Past this point, larger batches mostly add downside: a single
# failing allele takes out the whole batch, one process holds more output in
# memory, and there are fewer processes to spread across cores. 20 keeps
# ~85% of the amortization while bounding those risks.
AUTO_MAX_ALLELES_PER_COMMAND = 20

# Caches keyed by (command, supported_allele_flag), memoized per process so a
# binary's supported-allele list is only read/parsed once no matter how many
# predictors are constructed.
#
# _supported_alleles_cache holds the RAW names exactly as the predictor prints
# them (e.g. `netMHCpan -listMHC`). Building it is cheap: split lines, no
# mhcgnomes. User alleles are validated against it with a fast path that only
# runs mhcgnomes on the user's handful of alleles, so the ~13k-name list is
# never normalized for the common (human HLA) case.
_supported_alleles_cache = {}
_supported_alleles_header_cache = {}

# _normalized_supported_cache holds the lazily-built {normalized_name: raw_name}
# mapping, computed only when the fast path misses (a supported allele whose
# name our normalizer rewrites into a spelling the predictor doesn't accept,
# e.g. many non-human BoLA/Mamu names). The raw_name is the predictor's own
# spelling, which is what must be passed back on the command line.
_normalized_supported_cache = {}


# NetMHCpan 3.0/4.x prints its default `-allname` path in the `-listMHC`
# header (e.g. `#\t[-allname filename]  /path/to/data/allelenames File with
# print names for alleles`). At prediction time NetMHCpan rejects any allele
# missing from column 1 of that table even when `-listMHC` listed it (#681).
_ALLNAME_HEADER_RE = re.compile(
    r"^#\s*\[-allname\s+filename\]\s+(.+?)\s+File with print names for alleles\s*$"
)
_ALLNAME_HEADER_FALLBACK_RE = re.compile(
    r"^#\s*\[-allname\s+filename\]\s+(\S+)"
)


def _extract_allelenames_path(supported_alleles_str: str) -> str | None:
    """Return the `-allname` table path from a `-listMHC` header, if any."""
    for line in supported_alleles_str.splitlines():
        if not line.startswith("#"):
            continue
        match = _ALLNAME_HEADER_RE.match(line) or _ALLNAME_HEADER_FALLBACK_RE.match(line)
        if match is not None:
            path = match.group(1).strip()
            if path and not path.startswith("$"):
                return path
    return None


def _load_allelenames_from_header(supported_alleles_str: str) -> set[str] | None:
    """Load column-1 allele names from the header's `-allname` file, if readable."""
    path = _extract_allelenames_path(supported_alleles_str)
    if path is None or not os.path.isfile(path):
        return None
    try:
        with open(path, encoding="ascii", errors="ignore") as handle:
            names = {
                parts[0]
                for line in handle
                if line.strip() and not line.lstrip().startswith("#")
                for parts in (line.split(),)
                if parts
            }
    except OSError as exc:
        logger.debug("Could not read allelenames file %s: %s", path, exc)
        return None
    return names or None


def _close_command_outputs(commands):
    for output_file in commands:
        with suppress(Exception):
            output_file.close()


def _cleanup_command_artifacts(commands, input_filenames, dirs):
    for output_file in commands:
        with suppress(Exception):
            output_file.close()
        with suppress(OSError):
            os.remove(output_file.name)
    for input_filename in input_filenames:
        with suppress(OSError):
            os.remove(input_filename)
    for temp_dirname in dirs:
        shutil.rmtree(temp_dirname, ignore_errors=True)


def _read_command_outputs(commands):
    outputs = []
    try:
        for output_file in commands:
            try:
                if isinstance(output_file, DeferredOutputFile) and output_file.closed:
                    with open(output_file.name, errors="replace") as handle:
                        outputs.append(handle.read())
                else:
                    output_file.seek(0)
                    outputs.append(output_file.read())
            finally:
                output_file.close()
    finally:
        _close_command_outputs(commands)
    return outputs


def _output_tail(outputs, max_lines=12, max_chars=2000):
    lines = [
        line.rstrip()
        for output in outputs
        for line in output.splitlines()
        if line.strip()
    ]
    if not lines:
        return "(empty output)"
    return "\n".join(lines[-max_lines:])[-max_chars:]


def _unique_in_order(values):
    return list(dict.fromkeys(values))


class BaseCommandlinePredictor(BasePredictor):
    """
    Base class for MHC binding predictors that run a local external
    program and write their output to a local file.
    """
    predictor_version: str = ""
    supports_mhcseqs_fallback: bool = False
    _mhcseqs_uses_allname: bool = False
    _mhcseqs_tool: str = "netmhcpan"

    @classmethod
    def capabilities(cls) -> PredictorCapabilities:
        """Return CPU multi-process execution capabilities for this external tool."""
        return PredictorCapabilities(
            supported_backends=("cpu_multiprocess", "cpu"),
            supports_multiprocess=True,
            threads_per_worker=1,
            host_ram_per_worker_bytes=512 * MIB,
            min_items_per_worker=1,
        )

    def __init__(
            self,
            program_name: str,
            alleles: str | Iterable[str] | None,
            parse_output_fn: Callable | None,
            supported_alleles_flag: str | None,
            input_file_flag: str,
            length_flag: str,
            allele_flag: str,
            peptide_mode_flags: Iterable[str] | None = None,
            tempdir_flag: str | None = None,
            extra_flags: Iterable[str] | None = None,
            max_peptides_per_file: int = 10 ** 4,
            max_alleles_per_command: int | Literal["auto"] | None = 1,
            process_limit: int = -1,
            num_workers: int | Literal["auto"] | None = None,
            default_peptide_lengths: int | Iterable[int] | None = None,
            group_peptides_by_length: bool = False,
            min_peptide_length: int | None = 8,
            max_peptide_length: int | None = None,
            parse_to_preds_fn: Callable | None = None,
            rank_calibrator: Any = None) -> None:
        """
        Parameters
        ----------
        program_name : str
            Name of prediction program to run
            (e.g. "netMHCcons" or "netMHCIIpan")

        alleles : list of str
            MHC alleles

        supported_alleles_flag : str
            Flag to pass to the predictor to get a list of supported alleles
            (e.g. "-A", "-list", "-listMHC")

        parse_output_fn : fn
            Takes the stdout string from the predictor and returns a collection
            of BindingPrediction objects

        input_file_flag : str
            How to specify the input FASTA file of source sequences (e.g. "-f")

        length_flag : str
            How to specify the desired predicted peptide length (e.g. "-length")

        allele_flag : str
            How to specify the allele we want predictions for (e.g. "-a")

        peptide_mode_flags : list of str
            How to switch from the default FASTA subsequences input mode to
            where peptides are explicitly given one per line of a text file.

        tempdir_flag : str, optional
            How to specify the predictor's temporary directory (e.g. "-tdir")

        extra_flags : list of str
            Extra flags to pass to the predictor

        max_peptides_per_file : int, optional
            Maximum number of lines per file when predicting peptides directly.

        max_alleles_per_command : int, "auto", or None, optional
            How many alleles to pass to a single invocation of the predictor
            via a comma-separated allele flag (e.g. ``-a A0201,B3502``). Only
            predictors whose allele flag accepts a comma-separated list (e.g.
            the netMHCpan family) should batch more than one allele.

              - ``1`` (default): one allele per command, i.e. one process per
                (input file, allele). Preserves the historical behavior.
              - ``"auto"``: batch alleles to amortize the per-process startup
                cost, while keeping enough parallel processes (input files x
                allele groups) to use the available cores and capping the
                group size at AUTO_MAX_ALLELES_PER_COMMAND. Speeds up
                many-allele runs without pessimizing small runs on
                otherwise-idle cores or over-batching into fragile mega-calls.
              - ``None`` or ``<= 0``: all alleles in a single command
                (unbounded batching).
              - ``k > 1``: at most ``k`` alleles per command.

        process_limit : int, optional
            Maximum number of parallel processes to start
            (0 for no limit, -1 for use all available processors)

        default_peptide_lengths : list of int, optional
            When making predictions across subsequences of protein sequences,
            what peptide lengths to predict for.

        group_peptides_by_length : bool
            Run commandline predictor on groups of peptides of equal length

        min_peptide_length : int
            Shortest peptide this predictor can handle

        max_peptide_length : int
            Longest peptide this predictor can handle
        """
        require_type(program_name, str, "Predictor program name")
        from .dtu import predictor_command
        self.program_name = predictor_command(program_name)

        if supported_alleles_flag is not None:
            require_type(supported_alleles_flag, str, "Supported alleles flag")
        self.supported_alleles_flag = supported_alleles_flag

        require_type(input_file_flag, str, "Input file flag")
        self.input_file_flag = input_file_flag

        require_type(length_flag, str, "Peptide length flag")
        self.length_flag = length_flag

        require_type(allele_flag, str, "Allele flag")
        self.allele_flag = allele_flag

        if peptide_mode_flags is None:
            peptide_mode_flags = ["-p"]
        self.peptide_mode_flags = list(peptide_mode_flags)
        require_items(self.peptide_mode_flags, str, "peptide_mode_flags")

        if tempdir_flag is not None:
            require_type(tempdir_flag, str, "Temporary directory flag")
        self.tempdir_flag = tempdir_flag

        if extra_flags is None:
            extra_flags = []
        self.extra_flags = list(extra_flags)
        require_items(self.extra_flags, str, "extra_flags")

        require_type(
            max_peptides_per_file, int,
            "Maximum number of lines in a peptides input file")
        self.max_peptides_per_file = max_peptides_per_file

        if max_alleles_per_command not in (None, "auto"):
            require_type(
                max_alleles_per_command, int,
                "Maximum number of alleles per command")
        self.max_alleles_per_command = max_alleles_per_command

        require_type(process_limit, int, "Maximum number of processes")
        if num_workers is not None and process_limit != -1:
            raise ValueError("Pass either num_workers or process_limit, not both")
        if num_workers is not None:
            # Validate num_workers early so bad overrides fail at construction.
            self.execution_plan = plan_execution(
                self.capabilities(),
                num_workers=num_workers,
                predictor_name=type(self).__name__,
                log_plan=False,
            )
        else:
            self.execution_plan = None
        self.process_limit = process_limit
        self._requested_num_workers = num_workers

        self.parse_output_fn = parse_output_fn
        self.parse_to_preds_fn = parse_to_preds_fn
        if rank_calibrator in (None, False):
            self.rank_calibrator = None
        else:
            self.rank_calibrator = resolve_rank_calibrator(
                self._canonical_predictor_name().lower(), rank_calibrator
            )

        if default_peptide_lengths is None:
            default_peptide_lengths = [
                length
                for length in DEFAULT_CLASS_I_PEPTIDE_LENGTHS
                if (min_peptide_length is None or length >= min_peptide_length)
                and (max_peptide_length is None or length <= max_peptide_length)
            ]
        elif isinstance(default_peptide_lengths, int):
            default_peptide_lengths = [default_peptide_lengths]

        self.group_peptides_by_length = group_peptides_by_length

        if self.supported_alleles_flag:
            # Raw names exactly as the predictor prints them; validation and
            # normalization happen lazily in _resolve_supported_alleles().
            self._supported_allele_names = self._determine_supported_alleles(
                self.program_name,
                self.supported_alleles_flag)
        else:
            # if we're not running the tool to determine supported alleles
            # then at least try running it by itself to determine if it's
            # it's present
            try:
                run_command([self.program_name])
            except Exception as err:
                raise SystemError("Failed to run %s" % self.program_name) from err
            self._supported_allele_names = None

        # Normalize (and dedupe homozygous) the requested alleles without
        # validating against the supported list — we validate below against the
        # raw list so we can hand the predictor back its own spelling.
        BasePredictor.__init__(
            self,
            alleles=alleles,
            valid_alleles=None,
            default_peptide_lengths=default_peptide_lengths,
            min_peptide_length=min_peptide_length,
            max_peptide_length=max_peptide_length,
            # Genuine parser failures require a native catalog match.
            # Parsed genes/groups always fail the identity contract.
            keep_unparseable_alleles=self._supported_allele_names is not None)

        self._mhcseqs_resolved: dict[str, ResolvedMhcseqsAllele] = {}
        self._mhcseqs_threshold_dir_cache: str | None = None
        self._mhcseqs_threshold_dir_checked: bool = False
        self._resolve_supported_alleles()

    @staticmethod
    def _determine_supported_alleles(command, supported_allele_flag):
        """
        Ask the commandline predictor (e.g. `netMHCpan -listMHC`) which alleles
        it supports and return the RAW names it prints, verbatim.

        No allele-name normalization happens here: parsing all ~13k names
        through mhcgnomes is the slow part, and it is deferred to
        _normalized_supported_alleles() which only runs when the fast
        validation path misses. Memoized per (command, supported_allele_flag).
        """
        cache_key = (command, supported_allele_flag)
        cached = _supported_alleles_cache.get(cache_key)
        if cached is not None:
            return cached
        try:
            # convert to str since Python3 returns a `bytes` object
            supported_alleles_output = check_output([
                command, supported_allele_flag
            ])
            supported_alleles_str = supported_alleles_output.decode("ascii", "ignore")
            assert len(supported_alleles_str) > 0, \
                '%s returned empty allele list' % command
            supported_alleles = {
                line.strip()
                for line in supported_alleles_str.split("\n")
                if line.strip() and not line.strip().startswith("#")
            }
            if len(supported_alleles) == 0:
                raise ValueError("Unable to determine supported alleles")

            # Cross-check against the predictor's `-allname` table when the
            # `-listMHC` header reports a readable file: NetMHCpan 4.x prints
            # alleles in `-listMHC` that are missing from `data/allelenames`
            # (e.g. `DLA-8850801` in NetMHCpan 4.2, #681) and fails at runtime
            # if passed them.
            allelenames = _load_allelenames_from_header(supported_alleles_str)
            if allelenames is not None:
                filtered = supported_alleles & allelenames
                if filtered:
                    dropped = len(supported_alleles) - len(filtered)
                    if dropped:
                        logger.debug(
                            "Filtered %d allele(s) from %s %s absent from allelenames table",
                            dropped,
                            command,
                            supported_allele_flag,
                        )
                    supported_alleles = filtered

            # Sanity check that this really is an allele list and not, e.g., a
            # mismatched executable's usage/error text (which would otherwise
            # sail through as a set of "raw" names and only fail later as an
            # UnsupportedAllele). At least one name must parse as an allele.
            # Probe lazily and stop at the first success — O(1) for a real
            # list, so this does not reintroduce the up-front full parse.
            def parses(name):
                try:
                    normalize_allele_name(name)
                    return True
                except (AlleleParseError, AlleleIdentityError):
                    return False
            if not any(parses(name) for name in supported_alleles):
                raise ValueError(
                    "No parseable alleles in output of %s %s "
                    "(possibly an incorrect executable version?)" % (
                        command, supported_allele_flag))

            frozen_alleles = frozenset(supported_alleles)
            _supported_alleles_cache[cache_key] = frozen_alleles
            _supported_alleles_header_cache[cache_key] = "\n".join(
                line for line in supported_alleles_str.splitlines()
                if line.lstrip().startswith("#")
            )
            return frozen_alleles
        except FileNotFoundError as exc:
            raise FileNotFoundError(f"Cannot find predictor executable {command!r}") from exc
        except Exception as e:
            logger.exception(e)
            raise SystemError("Failed to run %s %s. Possibly an incorrect executable version?" % (
                command,
                supported_allele_flag)) from e

    @staticmethod
    def _normalized_supported_alleles(command, supported_allele_flag, raw_names):
        """
        Lazily build (and memoize) a {normalized_name: raw_name} mapping over
        the predictor's supported alleles. This is where the expensive
        mhcgnomes normalization of the whole list happens; it is only called
        when a requested allele is not found verbatim, so the common (human
        HLA) case never pays for it.

        raw_name is the predictor's own spelling, which is what round-trips on
        the command line. When several raw spellings normalize to the same name
        (netMHCpan lists e.g. both `BoLA-1:00901` and `BoLA-100901`, or two
        colon forms for one Mamu allele), prefer_allele_spelling picks one
        deterministically.
        """
        provenance = allele_identity_provenance()
        raw_key = raw_names if isinstance(raw_names, frozenset) else frozenset(raw_names)
        cache_key = (command, supported_allele_flag, provenance["policy"],
                     provenance["mhcgnomes"], raw_key)
        cached = _normalized_supported_cache.get(cache_key)
        if cached is not None:
            return cached
        mapping = {}
        skipped = 0
        for name in raw_names:
            try:
                key = native_allele_identity(name)
            except (AlleleParseError, AlleleIdentityError):
                # Reject unsupported parsed identities, without letting an
                # unrelated catalog entry block valid requests.
                skipped += 1
                continue
            existing = mapping.get(key)
            if existing is None:
                mapping[key] = name
            else:
                mapping[key] = prefer_allele_spelling(name, existing)
        if skipped:
            logger.warning(
                "%s %s: excluded %d of %d native catalog entries because they "
                "do not identify specific alleles or valid pairs",
                command, supported_allele_flag, skipped, len(raw_names))
        _normalized_supported_cache[cache_key] = mapping
        return mapping

    def _resolve_mhcseqs_allele(self, allele: str) -> ResolvedMhcseqsAllele | None:
        return None

    @property
    def supported_alleles_header(self) -> str:
        """Native version and configuration comments from the allele listing."""
        return _supported_alleles_header_cache.get(
            (self.program_name, self.supported_alleles_flag), "")

    def _mhcseqs_threshold_dir(self) -> str | None:
        if not getattr(self, "_mhcseqs_threshold_dir_checked", False):
            self._mhcseqs_threshold_dir_cache = extract_threshold_dir(
                self.program_name,
                supported_alleles_header=self.supported_alleles_header,
                tool=getattr(self, "_mhcseqs_tool", "netmhcpan"),
            )
            self._mhcseqs_threshold_dir_checked = True
        return self._mhcseqs_threshold_dir_cache

    def _partition_supported_allele_cli_names(self, alleles):
        """
        Resolve alleles against the predictor's supported-allele list without
        raising, returning ``(allele_cli_names, unsupported)``.

        Fast path: if prepare_allele_name(allele) is printed verbatim by the
        predictor, use it directly — no full-list normalization needed. Slow
        path (only on a miss): normalize the whole supported list once and look
        the allele up by its normalized name, using the predictor's own
        spelling on the command line so names our normalizer rewrites (many
        non-human alleles) still round-trip.

        Predictors with ``supports_mhcseqs_fallback = True`` fall back to an
        installed :mod:`mhcseqs` catalog for uncataloged alleles, routing
        threshold-backed pseudosequence synonyms via ``-hlapseudo`` and novel
        pseudosequences via ``-hlaseq``.

        A predictor with no known supported-allele list (``raw_names is None``)
        supports everything, so ``unsupported`` is always empty for it.
        """
        raw_names = self._supported_allele_names
        allele_cli_names = {}
        if raw_names is None:
            return allele_cli_names, []
        unsupported = []
        normalized_map = None
        mhcseqs_resolved = getattr(self, "_mhcseqs_resolved", None)
        if mhcseqs_resolved is None:
            mhcseqs_resolved = {}
            self._mhcseqs_resolved = mhcseqs_resolved
        for allele in _unique_in_order(alleles):
            # Fast path: the predictor's expected spelling is printed verbatim.
            # prepare_allele_name can itself reject an allele (e.g. netMHCIIpan
            # re-parses and raises on unexpected genes); if so, fall through to
            # the slow path, which resolves via the predictor's own -listMHC
            # spelling and never needs prepare_allele_name.
            try:
                cli_name = self.prepare_allele_name(allele)
            except Exception:
                cli_name = None
            if cli_name is not None and cli_name in raw_names:
                allele_cli_names[allele] = cli_name
                continue
            if normalized_map is None:
                normalized_map = self._normalized_supported_alleles(
                    self.program_name,
                    self.supported_alleles_flag,
                    raw_names)
            original = normalized_map.get(allele)
            if original is not None:
                allele_cli_names[allele] = original
                continue
            if getattr(self, "supports_mhcseqs_fallback", False):
                resolved = self._resolve_mhcseqs_allele(allele)
                if resolved is not None:
                    use_hlapseudo = has_threshold_files(
                        self._mhcseqs_threshold_dir(),
                        resolved.pseudosequence,
                        mode=getattr(self, "mode", "binding_affinity"),
                    )
                    token = mhcseqs_cli_token(
                        resolved, use_hlapseudo=use_hlapseudo)
                    allele_cli_names[allele] = token
                    mhcseqs_resolved[token] = resolved
                    continue
            unsupported.append(allele)
        return allele_cli_names, unsupported

    def _resolve_supported_allele_cli_names(self, alleles):
        """
        Validate alleles against the predictor's supported-allele list and
        return the exact spelling to pass on the command line for each. Raise
        UnsupportedAllele if any allele is not supported.
        """
        allele_cli_names, unsupported = \
            self._partition_supported_allele_cli_names(alleles)
        if unsupported:
            raise UnsupportedAllele(
                "Unsupported alleles for %s: %s\n"
                "Class-II models requiring both chains need an explicit alpha/beta pair.\n"
                "Run command %s %s to see a list of valid alleles" % (
                    self.program_name,
                    unsupported,
                    self.program_name,
                    self.supported_alleles_flag))
        return allele_cli_names

    def _resolve_supported_alleles(self):
        """
        Validate self.alleles and record command-line spellings for them.
        """
        self._allele_cli_names = self._resolve_supported_allele_cli_names(
            self.alleles)

    def allele_provenance(self):
        """Return identity policy and exact request-to-native model inputs.

        Include this value, the predictor version, and prediction settings in
        external prediction-cache keys. Native catalog aliases never change
        the canonical request identity.
        """
        return dict(
            **allele_identity_provenance(),
            predictor=self.program_name,
            native_alleles={a: self._cli_allele_name(a) for a in self.alleles},
            catalog_aliases="mhcgnomes-curated-groups-only")

    def _normalize_native_output(self, name):
        # Native output may echo a historical catalog alias. Only names
        # actually in that catalog may use the curated alias bridge.
        raw = name.strip().replace("*", "")
        catalog = getattr(self, "_supported_allele_names", None)
        if catalog is not None:
            if name in catalog:
                return native_allele_identity(name)
            if raw in catalog:
                return native_allele_identity(raw)
        return normalize_allele_name_or_raw(name)

    def _parse_output(self, parser, allele_aliases=None, **kwargs):
        # Existing third-party parsers need only the original arguments. New
        # parsers may opt into the catalog-aware normalization callback.
        parameters = signature(parser).parameters
        if "allele_normalizer" in parameters or any(
                p.kind == Parameter.VAR_KEYWORD for p in parameters.values()):
            if allele_aliases:
                def normalizer(name):
                    key = str(name).strip()
                    if key in allele_aliases:
                        return allele_aliases[key]
                    return self._normalize_native_output(name)
                kwargs["allele_normalizer"] = normalizer
            else:
                kwargs["allele_normalizer"] = self._normalize_native_output
        return parser(**kwargs)

    def requested_allele_identities(self, alleles, allele_cli_names):
        """Map each native output identity to its requested allele names."""
        requests = defaultdict(list)
        for allele in alleles:
            native = self._cli_allele_name(allele, allele_cli_names)
            if native.startswith(MHCSEQS_CLI_PREFIX):
                model_identity = native
            else:
                model_identity = self._normalize_native_output(native)
            if allele not in requests[model_identity]:
                requests[model_identity].append(allele)
        return requests

    def _restore_requested_identities(self, predictions, alleles, allele_cli_names):
        requests = self.requested_allele_identities(alleles, allele_cli_names)
        restored = []
        for prediction in predictions:
            for allele in requests.get(prediction.allele, [prediction.allele]):
                if isinstance(prediction, Prediction):
                    restored.append(replace(prediction, allele=allele))
                else:
                    item = copy(prediction)
                    item.allele = allele
                    restored.append(item)
        return restored

    def prepare_allele_name(self, allele_name):
        """
        How does the predictor expect to see allele names?
        """
        return format_allele(
            allele_name,
            netmhc_allele_name,
            # Names mhcgnomes cannot parse keep their verbatim spelling.
            fallback=lambda name: name.replace("*", ""))

    def _cli_allele_name(self, allele_name, allele_cli_names=None):
        """
        The spelling to pass on the command line for a (normalized) allele.

        Prefers the predictor's own -listMHC spelling recorded during
        validation (so names like BoLA-1:00901 round-trip instead of being
        rewritten to a rejected form); falls back to prepare_allele_name for
        predictors that don't enumerate their supported alleles.
        """
        if allele_cli_names:
            resolved = allele_cli_names.get(allele_name)
            if resolved is not None:
                return resolved
        resolved = getattr(self, "_allele_cli_names", {}).get(allele_name)
        if resolved is not None:
            return resolved
        return self.prepare_allele_name(allele_name)

    def _resolve_worker_plan(
            self,
            workload_size: int | None = None,
            *,
            log_plan: bool = False) -> tuple[int, dict[str, str] | None]:
        """Resolve effective CPU worker concurrency and thread env overrides."""
        requested = getattr(self, "_requested_num_workers", None)
        if requested is not None:
            plan = plan_execution(
                self.capabilities(),
                num_workers=requested,
                workload_size=workload_size,
                predictor_name=type(self).__name__,
                log_plan=log_plan,
            )
            self.execution_plan = plan
            return plan.num_workers, (dict(plan.env_overrides) if plan.env_overrides else None)

        limit = getattr(self, "process_limit", -1)
        if limit == 0:
            # Legacy "unlimited" mode; still pin OpenMP/BLAS threads when sharding.
            if workload_size is None or workload_size > 1:
                t = str(self.capabilities().threads_per_worker)
                return 0, {
                    "OMP_NUM_THREADS": t,
                    "MKL_NUM_THREADS": t,
                    "OPENBLAS_NUM_THREADS": t,
                }
            return 0, None

        effective_req: int | str = int(limit) if limit > 0 else "auto"
        plan = plan_execution(
            self.capabilities(),
            num_workers=effective_req,
            workload_size=workload_size,
            predictor_name=type(self).__name__,
            log_plan=log_plan,
        )
        self.execution_plan = plan
        return plan.num_workers, (dict(plan.env_overrides) if plan.env_overrides else None)

    def _auto_allele_group_size(self, n_alleles, n_input_files):
        """
        Group size for max_alleles_per_command="auto": batch alleles to
        amortize the per-process startup cost, but (a) keep enough parallel
        processes (n_input_files * groups_per_file) to occupy the cores the
        command runner will use, and (b) never exceed
        AUTO_MAX_ALLELES_PER_COMMAND, past which batching stops paying off.
        """
        target, _ = self._resolve_worker_plan(workload_size=None, log_plan=False)
        if target <= 0:
            target = plan_execution(
                self.capabilities(),
                num_workers="auto",
                predictor_name=type(self).__name__,
                log_plan=False,
            ).num_workers
        n_input_files = max(1, n_input_files)
        # allele groups per file needed to reach `target` processes (ceil div)
        groups_per_file = max(1, -(-target // n_input_files))
        groups_per_file = min(groups_per_file, n_alleles)
        # group size = ceil(n_alleles / groups_per_file), capped
        group_size = max(1, -(-n_alleles // groups_per_file))
        return min(group_size, AUTO_MAX_ALLELES_PER_COMMAND)

    def _allele_groups(self, n_input_files=1, alleles=None):
        """
        Partition alleles into groups, one command (one predictor
        process) per group per input file. Group size is controlled by
        max_alleles_per_command (see __init__).

        Returns a list of lists of allele names. Empty if there are no
        alleles.
        """
        if alleles is None:
            alleles = self.alleles
        alleles = list(alleles)
        if not alleles:
            return []
        n = self.max_alleles_per_command
        if n == "auto":
            group_size = self._auto_allele_group_size(len(alleles), n_input_files)
        elif n is None or n <= 0 or n >= len(alleles):
            group_size = len(alleles)
        else:
            group_size = n
        return [alleles[i:i + group_size]
                for i in range(0, len(alleles), group_size)]

    def _build_command(
            self,
            input_filename,
            alleles,
            length=None,
            temp_dirname=None,
            peptide_mode=False,
            allele_cli_names=None):
        # accept either a single allele name or a list of them
        if isinstance(alleles, str):
            alleles = [alleles]
        args = [self.program_name]
        if peptide_mode:
            args.extend(self.peptide_mode_flags)
        allele_arg = ",".join(dict.fromkeys(
            self._cli_allele_name(allele, allele_cli_names)
            for allele in alleles))
        args.extend([self.allele_flag, allele_arg])
        if length:
            args.extend([self.length_flag, str(length)])
        if self.tempdir_flag and temp_dirname:
            args.extend([self.tempdir_flag, temp_dirname])
        args.extend(self.extra_flags)
        if self.input_file_flag:
            args.extend([self.input_file_flag, input_filename])
        else:
            args.append(input_filename)
        return args

    def _build_hlapseudo_command(
            self,
            input_filename,
            pseudo_filename,
            synthetic_names,
            allname_filename=None,
            length=None,
            temp_dirname=None,
            peptide_mode=False):
        args = [self.program_name]
        if peptide_mode:
            args.extend(self.peptide_mode_flags)
        args.extend(["-hlapseudo", pseudo_filename])
        if allname_filename is not None:
            args.extend(["-allname", allname_filename])
        args.extend([self.allele_flag, ",".join(synthetic_names)])
        if length:
            args.extend([self.length_flag, str(length)])
        if self.tempdir_flag and temp_dirname:
            args.extend([self.tempdir_flag, temp_dirname])
        args.extend(self.extra_flags)
        if self.input_file_flag:
            args.extend([self.input_file_flag, input_filename])
        else:
            args.append(input_filename)
        return args

    def _build_hlaseq_command(
            self,
            input_filename,
            beta_or_class1_fasta,
            alpha_fasta=None,
            length=None,
            temp_dirname=None,
            peptide_mode=False):
        args = [self.program_name]
        if peptide_mode:
            args.extend(self.peptide_mode_flags)
        if alpha_fasta is not None:
            args.extend(["-hlaseqA", alpha_fasta])
        args.extend(["-hlaseq", beta_or_class1_fasta])
        if length:
            args.extend([self.length_flag, str(length)])
        if self.tempdir_flag and temp_dirname:
            args.extend([self.tempdir_flag, temp_dirname])
        args.extend(self.extra_flags)
        if self.input_file_flag:
            args.extend([self.input_file_flag, input_filename])
        else:
            args.append(input_filename)
        return args

    def run_prediction_commands(self, commands, input_filenames, **kwargs):
        """Launch a batch with its generated inputs available to each process."""
        run_multiple_commands_redirect_stdout(commands, **kwargs)

    def _run_commands_and_parse_with_files(
            self,
            commands,
            input_filenames,
            temp_dir_list,
            parse_one):
        results = []

        # Cleanup either when finished or if an exception gets raised by
        # deleting the input and output files
        filenames_to_delete = list(input_filenames) + [
            f.name for f in commands]
        with CleanupFiles(
                filenames=filenames_to_delete,
                directories=temp_dir_list):
            try:
                effective_limit, env_overrides = self._resolve_worker_plan(
                    workload_size=len(commands),
                    log_plan=True,
                )
                run_kwargs: dict = dict(
                    print_commands=True,
                    process_limit=effective_limit,
                    redirect_stderr_to_stdout=True,
                )
                if env_overrides:
                    child_env = dict(os.environ)
                    child_env.update(env_overrides)
                    run_kwargs["env"] = child_env
                try:
                    self.run_prediction_commands(commands, input_filenames, **run_kwargs)
                except CalledProcessError as error:
                    outputs = _read_command_outputs(commands)
                    raise RuntimeError(
                        "%s\nPredictor output tail:\n%s" % (
                            error, _output_tail(outputs))) from error
                outputs = _read_command_outputs(commands)
                for output_file, file_contents in zip(commands, outputs):
                    results.extend(parse_one(file_contents, output_file))
            finally:
                _close_command_outputs(commands)

        if len(results) == 0:
            raise ValueError(
                "No parseable predictions from %s. Predictor output tail:\n%s"
                % (self.program_name, _output_tail(outputs)))
        return results

    def run_commands_and_parse(
            self,
            commands,
            input_filenames,
            temp_dir_list,
            parse_one):
        """
        Run the commands, parse each output with ``parse_one``, clean up.

        Parameters
        ----------
        commands : dict
            Maps open output file objects to the command writing to them.
        input_filenames : list of str
            Input files to delete once finished (or on error).
        temp_dir_list : list of str
            Temporary directories to delete once finished (or on error).
        parse_one : callable
            Takes the text of one command's output and returns a list.

        Returns
        -------
        list
            Concatenated parse results, in command order.

        Raises
        ------
        RuntimeError
            If a command fails.
        ValueError
            If no output could be parsed into predictions.
        """
        return self._run_commands_and_parse_with_files(
            commands,
            input_filenames,
            temp_dir_list,
            lambda file_contents, _output_file: parse_one(file_contents))

    def _canonical_predictor_name(self):
        """Return a short executable basename without local installation paths."""
        name = os.path.basename(str(self.program_name).rstrip("/\\"))
        return name or str(self.program_name)

    def _resolved_predictor_version(self):
        return getattr(self, "predictor_version", "") or ""

    def _resolved_model_identity(self):
        explicit = getattr(self, "model_identity", None)
        if explicit is not None:
            return explicit
        version = self._resolved_predictor_version()
        if not version:
            return None
        return ModelIdentity(
            software_version=version,
            model_name=self._canonical_predictor_name(),
        )

    def _stamp_pred_provenance(self, predictions):
        version = self._resolved_predictor_version()
        identity = self._resolved_model_identity()
        if not version and identity is None:
            return predictions
        stamped = []
        for pred in predictions:
            if not isinstance(pred, Prediction):
                stamped.append(pred)
                continue
            updates = {}
            if not pred.predictor_version and version:
                updates["predictor_version"] = version
            if identity is not None:
                if not pred.software_version and identity.software_version:
                    updates["software_version"] = identity.software_version
                if not pred.model_name and identity.model_name:
                    updates["model_name"] = identity.model_name
                if not pred.weights_version and identity.weights_version:
                    updates["weights_version"] = identity.weights_version
                if not pred.weights_sha256 and identity.weights_sha256:
                    updates["weights_sha256"] = identity.weights_sha256
            stamped.append(replace(pred, **updates) if updates else pred)
        return stamped

    def _apply_rank_calibrator(self, predictions):
        """Fill missing ``percentile_rank`` values using ``self.rank_calibrator``.

        Native non-``None`` percentile ranks reported by the underlying tool are
        preserved verbatim. When a batch emits both ``pMHC_presentation`` and
        ``pMHC_affinity`` (e.g. NetMHCpan / NetMHCIIpan ``-BA`` mode), only
        ``pMHC_presentation`` predictions are calibrated so an EL calibrator is
        never applied to BA scores.
        """
        calibrator = getattr(self, "rank_calibrator", None)
        if calibrator is None or not predictions:
            return predictions
        mhc_class = getattr(self, "mhc_class", None)
        has_presentation = any(
            isinstance(pred, Prediction) and pred.kind == Kind.pMHC_presentation
            for pred in predictions
        )
        calibrated = []
        for pred in predictions:
            if pred.percentile_rank is not None or pred.score is None:
                calibrated.append(pred)
                continue
            if isinstance(pred, Prediction):
                if has_presentation and pred.kind != Kind.pMHC_presentation:
                    calibrated.append(pred)
                    continue
                rank = calibrator.percentile_rank(
                    pred.score, pred.allele, mhc_class=mhc_class
                )
                calibrated.append(
                    replace(pred, percentile_rank=rank) if rank is not None else pred
                )
            else:
                if (
                    getattr(self, "mode", None) == "binding_affinity"
                    and Kind.pMHC_presentation in getattr(self, "affinity_mode_kinds", ())
                ):
                    calibrated.append(pred)
                    continue
                rank = calibrator.percentile_rank(
                    pred.score, pred.allele, mhc_class=mhc_class
                )
                if rank is not None:
                    item = copy(pred)
                    item.percentile_rank = rank
                    calibrated.append(item)
                else:
                    calibrated.append(pred)
        return calibrated

    def run_commands_and_collect_predictions(
            self,
            commands,
            input_filenames,
            temp_dir_list,
            sequence_key_mapping=None):
        """
        Run the commands and parse their output with ``parse_output_fn``.

        This is the legacy ``BindingPrediction`` path used by
        ``predict_peptides``, and by ``predict``/``predict_pairs`` when the
        predictor has no ``parse_to_preds_fn``. Otherwise those use
        ``run_commands_and_collect_preds``, which returns ``Pred`` objects.
        A parser that accepts an ``allele_normalizer`` argument receives one
        that resolves native output names against this predictor's allele
        catalog.

        Parameters
        ----------
        commands : dict
            Maps open output file objects to the command writing to them.
        input_filenames : list of str
            Input files to delete once finished (or on error).
        temp_dir_list : list of str
            Temporary directories to delete once finished (or on error).
        sequence_key_mapping : dict, optional
            Maps the predictor's sequence names back to the caller's keys;
            every name maps to ``"seq"`` by default.

        Returns
        -------
        BindingPredictionCollection

        Raises
        ------
        RuntimeError
            If a command fails.
        ValueError
            If no output could be parsed into predictions.
        """
        if sequence_key_mapping is None:
            sequence_key_mapping = defaultdict(lambda: "seq")
        method_name = self._canonical_predictor_name()
        binding_predictions = self._run_commands_and_parse_with_files(
            commands,
            input_filenames,
            temp_dir_list,
            lambda stdout, output_file: self._parse_output(
                self.parse_output_fn,
                allele_aliases=getattr(output_file, "allele_aliases", None),
                stdout=stdout,
                sequence_key_mapping=sequence_key_mapping,
                prediction_method_name=method_name))
        return BindingPredictionCollection(binding_predictions)

    def run_commands_and_collect_preds(
            self,
            commands,
            input_filenames,
            temp_dir_list,
            sequence_key_mapping=None):
        """
        Run the commands and parse their output with ``parse_to_preds_fn``.

        Same parameters, errors and allele normalization as
        ``run_commands_and_collect_predictions``, but returns the ``Pred``
        objects that ``predict`` and ``predict_pairs`` use when the predictor
        defines ``parse_to_preds_fn``.

        Returns
        -------
        list of Pred
        """
        if sequence_key_mapping is None:
            sequence_key_mapping = defaultdict(lambda: "seq")
        predictor_name = self._canonical_predictor_name()
        predictions = self._run_commands_and_parse_with_files(
            commands,
            input_filenames,
            temp_dir_list,
            lambda stdout, output_file: self._parse_output(
                self.parse_to_preds_fn,
                allele_aliases=getattr(output_file, "allele_aliases", None),
                stdout=stdout,
                sequence_key_mapping=sequence_key_mapping,
                predictor_name=predictor_name))
        return self._stamp_pred_provenance(predictions)

    def _build_peptide_commands(
            self,
            peptides,
            alleles,
            allele_cli_names=None,
            *,
            input_rows=None):
        self._check_peptide_inputs(peptides)
        if input_rows is not None and (len(input_rows) != len(peptides) or self.group_peptides_by_length):
            raise ValueError("Expected one input row per peptide in original order")
        # Distinct requests can use the same native input (DR beta vs pair).
        # Score each native input once and restore all requests after parsing.
        by_native = {}
        for allele in alleles:
            by_native.setdefault(self._cli_allele_name(allele, allele_cli_names), allele)
        unique_alleles = list(by_native.values())
        input_filenames = create_input_peptides_files(
            peptides if input_rows is None else input_rows,
            max_peptides_per_file=self.max_peptides_per_file,
            group_by_length=self.group_peptides_by_length)
        logger.debug("Created %d input files" % len(input_filenames))
        cleanup_filenames = list(input_filenames)
        commands = {}
        dirs = []
        tempfile_program_name = os.path.basename(self.program_name)

        native_alleles = []
        hlapseudo_alleles = []
        hlaseq_alleles = []
        for allele in unique_alleles:
            native = self._cli_allele_name(allele, allele_cli_names)
            if native.startswith(MHCSEQS_HLAPSEUDO_PREFIX):
                hlapseudo_alleles.append((allele, native))
            elif native.startswith(MHCSEQS_HLASEQ_PREFIX):
                hlaseq_alleles.append((allele, native))
            else:
                native_alleles.append(allele)

        mhcseqs_resolved = getattr(self, "_mhcseqs_resolved", {})

        def make_tempdir(tag):
            if not self.tempdir_flag:
                return None
            temp_dirname = tempfile.mkdtemp(
                prefix="tmp_%s_%s" % (tag, tempfile_program_name),
                suffix="XXXXXX")
            dirs.append(temp_dirname)
            return temp_dirname

        def write_temp_text(prefix, suffix, content):
            fd, path = tempfile.mkstemp(prefix=prefix, suffix=suffix)
            try:
                with os.fdopen(fd, "w", encoding="ascii") as handle:
                    handle.write(content)
            except BaseException:
                with suppress(OSError):
                    os.remove(path)
                raise
            cleanup_filenames.append(path)
            return path

        try:
            # 1. Native catalog alleles (existing fast batched -a path).
            for i, input_filename in enumerate(input_filenames):
                for j, allele_group in enumerate(
                        self._allele_groups(
                            n_input_files=len(input_filenames),
                            alleles=native_alleles)):
                    temp_dirname = make_tempdir(f"{i}_{j}")
                    command = self._build_command(
                        input_filename=input_filename,
                        alleles=allele_group,
                        peptide_mode=True,
                        temp_dirname=temp_dirname,
                        allele_cli_names=allele_cli_names)
                    output_file = DeferredOutputFile(
                        prefix="%s_output_length_%d_%d" % (
                            tempfile_program_name, i, j))
                    commands[output_file] = command

            # 2. mhcseqs threshold-backed synonyms (batched -hlapseudo).
            if hlapseudo_alleles:
                pseudo_groups = self._allele_groups(
                    n_input_files=len(input_filenames),
                    alleles=hlapseudo_alleles)
                group_files = []
                for g_idx, group in enumerate(pseudo_groups):
                    pseudo_lines = []
                    allname_lines = []
                    synthetic_names = []
                    alias_map = {}
                    for k, (_allele, token) in enumerate(group):
                        resolved = mhcseqs_resolved[token]
                        key = f"MHCSEQ_{k}"
                        synthetic_names.append(key)
                        alias_map[key] = token
                        pseudo_lines.append(f"{key} {resolved.pseudosequence}\n")
                        allname_lines.append(f"{key} {key}\n")
                    pseudo_path = write_temp_text(
                        f"{tempfile_program_name}_hlapseudo_{g_idx}_",
                        ".dat",
                        "".join(pseudo_lines),
                    )
                    allname_path = (
                        write_temp_text(
                            f"{tempfile_program_name}_allname_{g_idx}_",
                            ".dat",
                            "".join(allname_lines),
                        )
                        if getattr(self, "_mhcseqs_uses_allname", False)
                        else None
                    )
                    group_files.append(
                        (pseudo_path, allname_path, synthetic_names, alias_map))

                for i, input_filename in enumerate(input_filenames):
                    for g_idx, (pseudo_path, allname_path, synthetic_names, alias_map) in enumerate(group_files):
                        temp_dirname = make_tempdir(f"ps_{i}_{g_idx}")
                        command = self._build_hlapseudo_command(
                            input_filename=input_filename,
                            pseudo_filename=pseudo_path,
                            synthetic_names=synthetic_names,
                            allname_filename=allname_path,
                            peptide_mode=True,
                            temp_dirname=temp_dirname)
                        output_file = DeferredOutputFile(
                            prefix="%s_hlapseudo_%d_%d" % (
                                tempfile_program_name, i, g_idx),
                            allele_aliases=alias_map)
                        commands[output_file] = command

            # 3. mhcseqs novel pseudosequences (one -hlaseq FASTA per allele).
            if hlaseq_alleles:
                fasta_entries = []
                for a_idx, (_allele, token) in enumerate(hlaseq_alleles):
                    resolved = mhcseqs_resolved[token]
                    beta_or_c1_fa = write_temp_text(
                        f"{tempfile_program_name}_hlaseq_{a_idx}_",
                        ".fa",
                        f">MHCSEQ_{a_idx}\n{resolved.mature_sequence}\n",
                    )
                    alpha_fa = None
                    if resolved.alpha_sequence is not None:
                        alpha_fa = write_temp_text(
                            f"{tempfile_program_name}_hlaseqA_{a_idx}_",
                            ".fa",
                            f">MHCSEQA_{a_idx}\n{resolved.alpha_sequence}\n",
                        )
                    fasta_entries.append((token, beta_or_c1_fa, alpha_fa))

                for i, input_filename in enumerate(input_filenames):
                    for a_idx, (token, beta_or_c1_fa, alpha_fa) in enumerate(fasta_entries):
                        temp_dirname = make_tempdir(f"hs_{i}_{a_idx}")
                        command = self._build_hlaseq_command(
                            input_filename=input_filename,
                            beta_or_class1_fasta=beta_or_c1_fa,
                            alpha_fasta=alpha_fa,
                            peptide_mode=True,
                            temp_dirname=temp_dirname)
                        output_file = DeferredOutputFile(
                            prefix="%s_hlaseq_%d_%d" % (
                                tempfile_program_name, i, a_idx),
                            allele_aliases={"USER_DEF": token})
                        commands[output_file] = command
        except BaseException:
            _cleanup_command_artifacts(commands, cleanup_filenames, dirs)
            raise
        return commands, cleanup_filenames, dirs

    def _predict_binding_predictions_for_alleles(
            self,
            peptides,
            alleles,
            allele_cli_names=None):
        commands, input_filenames, dirs = self._build_peptide_commands(
            peptides=peptides,
            alleles=alleles,
            allele_cli_names=allele_cli_names)
        results = self.run_commands_and_collect_predictions(
            commands=commands,
            input_filenames=input_filenames,
            temp_dir_list=dirs)
        results = BindingPredictionCollection(self._apply_rank_calibrator(
            self._restore_requested_identities(
                results, alleles, allele_cli_names)))
        self._check_results(
            results,
            peptides=peptides,
            alleles=alleles)
        return results

    def _predict_for_alleles(self, peptides, alleles, allele_cli_names=None):
        if not peptides:
            return []
        unique_peptides = _unique_in_order(peptides)
        if self.parse_to_preds_fn is None:
            collection = self._predict_binding_predictions_for_alleles(
                peptides=unique_peptides,
                alleles=alleles,
                allele_cli_names=allele_cli_names)
            predictions = self._apply_rank_calibrator(collection.to_preds(
                kind=self._default_pred_kind(),
                predictor_version=self._resolved_predictor_version(),
                model_identity=self._resolved_model_identity()))
        else:
            commands, input_filenames, dirs = self._build_peptide_commands(
                peptides=unique_peptides,
                alleles=alleles,
                allele_cli_names=allele_cli_names)
            predictions = self.run_commands_and_collect_preds(
                commands=commands,
                input_filenames=input_filenames,
                temp_dir_list=dirs)
            predictions = self._apply_rank_calibrator(
                self._restore_requested_identities(
                    predictions, alleles, allele_cli_names))
        return self._peptide_results_in_input_order(predictions, peptides, alleles)

    def _check_pair_inputs(self, peptides, alleles=None):
        if alleles is None:
            pairs = list(peptides)
            peptide_list = []
            allele_list = []
            for pair in pairs:
                try:
                    peptide, allele = pair
                except (TypeError, ValueError) as err:
                    raise ValueError(
                        "Expected (peptide, allele) pairs, got %r" % (pair,)) from err
                peptide_list.append(peptide)
                allele_list.append(allele)
        else:
            peptide_list = sequence_list(peptides)
            if isinstance(alleles, str):
                allele_list = [alleles]
            else:
                allele_list = list(alleles)
            if len(peptide_list) != len(allele_list):
                raise ValueError(
                    "peptides length %d != alleles length %d"
                    % (len(peptide_list), len(allele_list)))

        self._check_peptide_inputs(peptide_list)
        require_items(allele_list, str, "MHC alleles")
        allele_list = [
            normalize_allele_name_or_raw(allele)
            for allele in allele_list]
        return peptide_list, allele_list

    @staticmethod
    def _result_lookup_for_allele(results, allele):
        lookup = {}
        for peptide_result in results:
            matching_preds = tuple(
                pred for pred in peptide_result.preds
                if pred.allele == allele)
            if not matching_preds:
                continue
            peptide = matching_preds[0].peptide
            existing = lookup.get(peptide)
            if existing is None:
                lookup[peptide] = PeptideResult(preds=matching_preds)
            else:
                lookup[peptide] = PeptideResult(
                    preds=existing.preds + matching_preds)
        return lookup

    def predict_pairs(self, peptides, alleles=None, skip_unsupported=False):
        """Predict explicit peptide/allele pairs.

        Parameters
        ----------
        peptides : list of str or iterable of (str, str)
            Peptides to score. If *alleles* is omitted, this must be an
            iterable of ``(peptide, allele)`` pairs.
        alleles : list of str, optional
            Alleles parallel to *peptides*.
        skip_unsupported : bool
            By default one unsupported allele raises UnsupportedAllele and no
            pair is scored. Set True to score the supported pairs anyway: pairs
            whose allele the predictor does not support are left as ``None`` in
            the returned list (its length and order are preserved), and the
            skipped alleles are logged at WARNING.

        Returns
        -------
        list of PeptideResult
            One entry per input pair, in order. With ``skip_unsupported`` a pair
            whose allele is unsupported is ``None`` rather than a PeptideResult.
        """
        peptide_list, allele_list = self._check_pair_inputs(peptides, alleles)
        if not peptide_list:
            return []

        unique_alleles = _unique_in_order(allele_list)
        if skip_unsupported:
            allele_cli_names, unsupported = \
                self._partition_supported_allele_cli_names(unique_alleles)
            if unsupported:
                logger.warning(
                    "Skipping %d unsupported allele(s) for %s: %s",
                    len(unsupported), self.program_name, unsupported)
        else:
            allele_cli_names = self._resolve_supported_allele_cli_names(
                unique_alleles)
            unsupported = []
        skipped = set(unsupported)
        supported_alleles = [
            allele for allele in unique_alleles if allele not in skipped]
        results = [None] * len(peptide_list)
        if not supported_alleles:
            return results

        # Group requested supported pairs by native CLI allele first so distinct
        # canonical spellings of one native model (e.g. DR beta vs DRA/DRB pair)
        # share one scoring job, then group native alleles with identical unique
        # peptide sets so max_alleles_per_command batching and process_limit
        # parallelism run all pair jobs in one combined subprocess batch.
        rep_by_native = {}
        peptides_by_native = defaultdict(list)
        for index, allele in enumerate(allele_list):
            if allele in skipped:
                continue
            native = self._cli_allele_name(allele, allele_cli_names)
            rep_by_native.setdefault(native, allele)
            peptides_by_native[native].append(peptide_list[index])

        groups_by_peptides = defaultdict(list)
        for native, rep_allele in rep_by_native.items():
            unique_group_peptides = tuple(_unique_in_order(peptides_by_native[native]))
            groups_by_peptides[unique_group_peptides].append(rep_allele)

        all_commands = {}
        all_input_filenames = []
        all_dirs = []
        try:
            for group_peptides, group_alleles in groups_by_peptides.items():
                commands, input_filenames, dirs = self._build_peptide_commands(
                    peptides=list(group_peptides),
                    alleles=group_alleles,
                    allele_cli_names=allele_cli_names)
                all_commands.update(commands)
                all_input_filenames.extend(input_filenames)
                all_dirs.extend(dirs)
        except BaseException:
            _cleanup_command_artifacts(all_commands, all_input_filenames, all_dirs)
            raise

        if self.parse_to_preds_fn is None:
            collection = self.run_commands_and_collect_predictions(
                commands=all_commands,
                input_filenames=all_input_filenames,
                temp_dir_list=all_dirs)
            collection = BindingPredictionCollection(
                self._restore_requested_identities(
                    collection, supported_alleles, allele_cli_names))
            predictions = self._apply_rank_calibrator(collection.to_preds(
                kind=self._default_pred_kind(),
                predictor_version=self._resolved_predictor_version(),
                model_identity=self._resolved_model_identity()))
        else:
            predictions = self.run_commands_and_collect_preds(
                commands=all_commands,
                input_filenames=all_input_filenames,
                temp_dir_list=all_dirs)
            predictions = self._apply_rank_calibrator(
                self._restore_requested_identities(
                    predictions, supported_alleles, allele_cli_names))

        by_pair = defaultdict(list)
        for pred in predictions:
            by_pair[(pred.peptide, pred.allele)].append(pred)

        for index, (peptide, allele) in enumerate(zip(peptide_list, allele_list)):
            if allele in skipped:
                continue
            pair_preds = by_pair.get((peptide, allele))
            if not pair_preds:
                raise ValueError(
                    "Missing predictions, example peptide='%s' allele='%s'"
                    % (peptide, allele))
            results[index] = PeptideResult(preds=tuple(pair_preds))
        return results

    def predict_pairs_dataframe(
            self, peptides, alleles=None, sample_name="",
            skip_unsupported=False):
        """``predict_pairs()`` flattened to a DataFrame.

        With ``skip_unsupported`` (see :meth:`predict_pairs`) pairs whose allele
        the predictor does not support are simply absent from the result rather
        than raising, so the DataFrame can be shorter than the input.
        """
        results = self.predict_pairs(
            peptides, alleles, skip_unsupported=skip_unsupported)
        return peptide_results_dataframe(
            (result for result in results if result is not None), sample_name)

    def _require_alleles(self):
        """Guard the allele-consuming predict paths. alleles is optional at
        construction so a predictor can score explicit (peptide, allele) pairs
        via predict_pairs(); but predict()/predict_peptides() score against
        self.alleles, and with none configured they would silently return
        nothing (see _allele_groups). Fail loud instead."""
        if not self.alleles:
            raise ValueError(
                "%s was constructed without alleles; pass alleles=[...] to the "
                "constructor, or use predict_pairs(peptides, alleles) to score "
                "explicit (peptide, allele) pairs." % type(self).__name__)

    def predict(self, peptides, n_flanks=None, c_flanks=None):
        """
        Predict for a list of peptide sequences.

        Returns one PeptideResult per input occurrence, in input order, with
        all requested alleles and available kinds. Repeated inputs are
        scored once and expanded back to their input positions. Missing
        peptide/allele predictions raise ValueError.
        """
        self._require_alleles()
        if n_flanks is not None or c_flanks is not None:
            return self.predict_with_flanks(peptides, n_flanks, c_flanks)
        return self._predict_for_alleles(
            peptides=sequence_list(peptides),
            alleles=self.alleles,
            allele_cli_names=getattr(self, "_allele_cli_names", None))

    def predict_with_flanks(self, peptides, n_flanks, c_flanks):
        """Reject explicit context unless the adapter implements it."""
        if n_flanks is None and c_flanks is None:
            return self.predict(peptides)
        raise ValueError(f"{type(self).__name__} does not support flanking sequences")

    def predict_peptides(self, peptides):
        self._require_alleles()
        peptides = sequence_list(peptides)
        if not peptides:
            return BindingPredictionCollection([])
        return self._predict_binding_predictions_for_alleles(
            peptides=peptides,
            alleles=self.alleles,
            allele_cli_names=getattr(self, "_allele_cli_names", None))
