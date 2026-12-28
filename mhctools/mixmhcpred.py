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

"""Wrapper for MixMHCpred 3.0 class-I ligand presentation predictions.

MixMHCpred 3.0 is a pan-allele predictor which can also align user-provided
MHC-I sequences and render binding-motif artifacts. Its academic license does
not permit redistribution, so mhctools shells out to a user-provided official
checkout and does not vendor MixMHCpred code, models, or reference data.

The canonical :meth:`MixMHCpred.predict` API returns one
``Kind.pMHC_presentation`` prediction per peptide and allele. The
:meth:`MixMHCpred.predict_detailed` API additionally preserves MixMHCpred's
complete table, including its independently-computed best score, best allele,
best rank, closest training allele, distance score, and pan-allele status.
Sequence alignment, sequence-driven prediction, and motif/HTML generation are
available through :meth:`MixMHCpred.predict_allele_sequences`.

Upstream: https://github.com/GfellerLab/MixMHCpred
"""

from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor
from contextlib import suppress
import math
from numbers import Real
import os
import platform
import re
import shutil
import sys
from dataclasses import dataclass
from pathlib import Path
from subprocess import STDOUT, CalledProcessError, TimeoutExpired, check_output
from tempfile import TemporaryDirectory

import pandas as pd

from ._fasta import read_fasta_records, write_fasta_records
from .allele_normalization import normalize_allele_name_or_raw
from .base_predictor import (
    BasePredictor,
    DEFAULT_CLASS_I_PEPTIDE_LENGTHS,
    _check_flank_inputs,
)
from .binding_prediction import BindingPrediction
from .binding_prediction_collection import BindingPredictionCollection
from .hardware import MIB, PredictorCapabilities, plan_execution
from .parsing import parse_optional_score
from .pred import Kind, PeptideResult, Prediction
from .process_helpers import run_command
from .mixmhcpred_runtime import (
    format_mafft_diagnostics,
    mafft_diagnostic_environment,
    resolve_runtime,
    runtime_environment,
)

_VERSION_RE = re.compile(r"MixMHCpred\s*(?:\(v)?([0-9]+(?:\.[0-9]+)+)")
_CLOSEST_RE = re.compile(r"(.+?)\s*\(([-+0-9.eE]+|NA|nan)\)\s*$", re.IGNORECASE)
_SEQUENCE_QUALITY_RE = re.compile(
    r"<h2>(.*?)</h2>\s*"
    r"<h2>closest Allele = (.*?), distance = (.*?)</h2>\s*"
    r"<h2>closest Allele from database = (.*?), distance = (.*?)</h2>",
    re.IGNORECASE | re.DOTALL,
)


@dataclass(frozen=True)
class MixMHCpredAlleleInfo:
    """Quality/provenance information for one MixMHCpred output allele."""

    allele: str
    native_allele: str
    closest_training_allele: str = ""
    distance: float | None = None
    pan_allele: bool = False
    closest_database_allele: str = ""
    database_distance: float | None = None


@dataclass(frozen=True)
class MixMHCpredArtifacts:
    """Persistent files produced by a MixMHCpred 3.0 artifact run."""

    output_dir: str
    files: tuple
    binding_predictions: str = ""
    alignment: str = ""
    overview_html: str = ""


@dataclass
class MixMHCpredResult:
    """Complete parsed output from one MixMHCpred invocation.

    ``table`` is the exact upstream tabular output, retaining
    ``Score_bestAllele``, ``BestAllele``, ``%Rank_bestAllele``, and every
    allele-specific score/rank column. ``predictions`` maps those per-allele
    columns into mhctools' canonical API.
    """

    table: pd.DataFrame
    allele_info: tuple
    version: str = ""
    comments: tuple = ()
    stdout: str = ""
    aligned_sequences: tuple = ()
    artifacts: MixMHCpredArtifacts | None = None
    runtime_info: dict | None = None

    @property
    def predictions(self):
        """Return the detailed table as canonical ``PeptideResult`` objects."""
        if self.table.empty:
            return []

        columns = list(self.table.columns)
        peptide_index = columns.index("Peptide")
        allele_columns = tuple(
            (
                info,
                columns.index(f"Score_{info.native_allele}"),
                columns.index(f"%Rank_{info.native_allele}"),
            )
            for info in self.allele_info
        )
        results = []
        for row in self.table.itertuples(index=False, name=None):
            peptide = str(row[peptide_index])
            preds = []
            for info, score_index, rank_index in allele_columns:
                preds.append(Prediction(
                    kind=Kind.pMHC_presentation,
                    score=parse_optional_score(row[score_index]),
                    peptide=peptide,
                    allele=info.allele,
                    percentile_rank=parse_optional_score(row[rank_index]),
                    predictor_name="mixmhcpred",
                    predictor_version=self.version,
                    software_version=self.version,
                    model_name="mixmhcpred",
                ))
            results.append(PeptideResult(preds=tuple(preds)))
        return results


def resolve_mixmhcpred_path(program_name=None):
    """Resolve a MixMHCpred executable.

    Resolution order is an explicit ``program_name``, ``MIXMHCPRED_PATH``,
    then ``MixMHCpred`` on ``PATH``. A path may name either the executable or
    the root of an official checkout.
    """
    override = os.getenv("MIXMHCPRED_PATH") if not program_name else None
    candidate = program_name or override
    if not candidate:
        candidate = shutil.which("MixMHCpred")
    if not candidate:
        raise FileNotFoundError(
            "MixMHCpred was not found. Download the official v3.0 release "
            "from https://github.com/GfellerLab/MixMHCpred, accept its "
            "academic/non-commercial license, and set MIXMHCPRED_PATH to "
            "the checkout or executable.")

    path = Path(candidate).expanduser()
    if path.is_dir():
        path = path / "MixMHCpred"
    elif not path.exists() and os.sep not in str(candidate):
        resolved = shutil.which(str(candidate))
        if resolved:
            path = Path(resolved)
    hint = (" Correct the program_name argument." if program_name else
            f" Correct or unset MIXMHCPRED_PATH={override!r}." if override else
            " Select an executable with MIXMHCPRED_PATH.")
    if not path.is_file():
        raise FileNotFoundError(
            f"MixMHCpred executable does not exist: {path}.{hint}")
    if " " in str(path.resolve()):
        raise ValueError(
            "MixMHCpred 3.0 does not support spaces in its installation path: "
            f"{path}.{hint}")
    if not os.access(path, os.X_OK):
        raise PermissionError(f"MixMHCpred file is not executable: {path}.{hint}")
    return str(path.resolve())


def mixmhcpred_version(program_name, timeout=10):
    """Return the version reported by ``MixMHCpred --help``."""
    program = resolve_mixmhcpred_path(program_name)
    try:
        output = check_output(
            [program, "--help"], stderr=STDOUT, text=True, timeout=timeout)
    except (CalledProcessError, OSError, TimeoutExpired) as e:
        raise RuntimeError(
            f"Could not query MixMHCpred version from {program}: {e}") from e
    match = _VERSION_RE.search(output)
    return match.group(1) if match else ""


def _native_alleles_from_table(table):
    return tuple(
        column[len("Score_"):]
        for column in table.columns
        if column.startswith("Score_") and column != "Score_bestAllele"
    )


def _normalize_output_allele(allele):
    return normalize_allele_name_or_raw(allele)


def _parse_comments(filename):
    comments = []
    with open(filename) as f:
        for line in f:
            if line.startswith("#"):
                comments.append(line.rstrip("\n"))
    return tuple(comments)


def _comment_value(comments, labels):
    for comment in comments:
        text = comment.lstrip("#").strip()
        for label in labels:
            if text.lower().startswith(label.lower()):
                return text[len(label):].strip()
    return ""


def _sequence_quality_from_html(path):
    if not path or not Path(path).is_file():
        return {}
    text = Path(path).read_text()
    result = {}
    for match in _SEQUENCE_QUALITY_RE.finditer(text):
        allele, closest, distance, database, database_distance = match.groups()
        result[allele] = (
            closest,
            float(distance),
            database,
            float(database_distance),
        )
    return result


def parse_mixmhcpred_output(
        filename,
        alleles=None,
        artifacts=None,
        stdout="",
        aligned_sequences=(),
        sequence_mode=False):
    """Parse the complete output of MixMHCpred 2.x or 3.0.

    The returned :class:`MixMHCpredResult` preserves the raw table and header
    metadata. If ``alleles`` are supplied, their caller-facing spellings are
    retained while native names are taken from the output columns. Set
    ``sequence_mode=True`` for predictions generated from user-provided MHC-I
    sequences so their pan-allele provenance is retained.
    """
    comments = _parse_comments(filename)
    table = pd.read_csv(filename, comment="#", sep="\t")
    required = {
        "Peptide", "Score_bestAllele", "BestAllele", "%Rank_bestAllele",
    }
    missing = required - set(table.columns)
    if missing:
        raise ValueError(
            "Unexpected MixMHCpred output; missing columns "
            f"{sorted(missing)} (columns: {list(table.columns)})")

    native_alleles = _native_alleles_from_table(table)
    for native in native_alleles:
        rank_column = f"%Rank_{native}"
        if rank_column not in table.columns:
            raise ValueError(
                f"MixMHCpred output missing column {rank_column!r} "
                f"(columns: {list(table.columns)})")

    if alleles is None:
        public_alleles = tuple(
            _normalize_output_allele(name) for name in native_alleles)
    else:
        public_alleles = tuple(alleles)
        if len(public_alleles) != len(native_alleles):
            raise ValueError(
                f"MixMHCpred returned {len(native_alleles)} allele(s), "
                f"expected {len(public_alleles)}: {native_alleles}")

    version = ""
    for comment in comments:
        match = _VERSION_RE.search(comment)
        if match:
            version = match.group(1)
            break

    allele_comment = _comment_value(
        comments, ("Alleles:", "Predictions for Alleles :"))
    pan_native = set()
    if " - predicted motif for " in allele_comment:
        _, pan_text = allele_comment.split(" - predicted motif for ", 1)
        pan_native = {x.strip() for x in pan_text.split(",") if x.strip()}

    closest_text = _comment_value(
        comments, ("Closest Allele (distance score):",))
    closest = []
    if closest_text:
        for item in closest_text.split(" -- "):
            match = _CLOSEST_RE.match(item)
            if not match:
                raise ValueError(
                    "Could not parse MixMHCpred closest-allele metadata: "
                    f"{item!r}")
            closest.append((match.group(1), parse_optional_score(match.group(2))))
        if len(closest) != len(native_alleles):
            raise ValueError(
                f"MixMHCpred returned {len(closest)} closest-allele entries "
                f"for {len(native_alleles)} alleles")

    sequence_quality = _sequence_quality_from_html(
        artifacts.overview_html if artifacts else "")
    allele_info = []
    for i, (public, native) in enumerate(zip(public_alleles, native_alleles)):
        closest_name = ""
        distance = None
        database_name = ""
        database_distance = None
        if closest:
            closest_name, distance = closest[i]
        elif native in sequence_quality:
            (closest_name, distance,
             database_name, database_distance) = sequence_quality[native]
        allele_info.append(MixMHCpredAlleleInfo(
            allele=public,
            native_allele=native,
            closest_training_allele=_normalize_output_allele(closest_name),
            distance=distance,
            pan_allele=sequence_mode or native in pan_native,
            closest_database_allele=_normalize_output_allele(database_name),
            database_distance=database_distance,
        ))

    return MixMHCpredResult(
        table=table,
        allele_info=tuple(allele_info),
        version=version,
        comments=comments,
        stdout=stdout,
        aligned_sequences=tuple(aligned_sequences),
        artifacts=artifacts,
    )


def parse_mixmhcpred_results(filename):
    """Parse MixMHCpred output into legacy ``BindingPrediction`` objects."""
    result = parse_mixmhcpred_output(filename)
    predictions = []
    for peptide, allele, score, percentile_rank in zip(
        result.table["Peptide"],
        result.table["BestAllele"],
        result.table["Score_bestAllele"],
        result.table["%Rank_bestAllele"],
    ):
        raw_allele = "" if allele is None or pd.isna(allele) else str(allele).strip()
        normalized_allele = (
            ""
            if not raw_allele or raw_allele.upper() == "NA"
            else _normalize_output_allele(raw_allele)
        )
        predictions.append(
            BindingPrediction(
                peptide=str(peptide),
                allele=normalized_allele,
                score=parse_optional_score(score),
                percentile_rank=parse_optional_score(percentile_rank),
                prediction_method_name="mixmhcpred",
            )
        )
    return predictions


def _validate_prediction_rows(result, peptides):
    observed = result.table["Peptide"].astype(str).tolist()
    if observed != list(peptides):
        raise RuntimeError(
            "MixMHCpred output peptides do not match its inputs. "
            f"Expected {list(peptides)}, got {observed}")
    return result


def _sequence_allele_info(names, artifacts=None):
    quality = _sequence_quality_from_html(
        artifacts.overview_html if artifacts else "")
    result = []
    for name in names:
        closest, distance, database, database_distance = quality.get(
            name, ("", None, "", None))
        result.append(MixMHCpredAlleleInfo(
            allele=name,
            native_allele=name,
            closest_training_allele=_normalize_output_allele(closest),
            distance=distance,
            pan_allele=True,
            closest_database_allele=_normalize_output_allele(database),
            database_distance=database_distance,
        ))
    return tuple(result)


def _collect_artifacts(output_dir):
    root = Path(output_dir).resolve()
    files = tuple(sorted(
        str(path.resolve()) for path in root.rglob("*") if path.is_file()))

    def existing(name):
        path = root / name
        return str(path) if path.is_file() else ""

    return MixMHCpredArtifacts(
        output_dir=str(root),
        files=files,
        binding_predictions=existing("Binding_predictions.txt"),
        alignment=existing("final_alignment.fasta"),
        overview_html=existing("Data_overview.html"),
    )


class MixMHCpred(BasePredictor):
    """MixMHCpred class-I ligand-presentation predictor.

    Parameters
    ----------
    alleles : sequence of str, optional
        MHC-I alleles. Version 3.0 accepts its training alleles plus MHC-I
        alleles present in its sequence database for pan-allele inference.
    default_peptide_lengths : sequence of int
    program_name : str, optional
        Executable or official checkout directory. If omitted, resolve
        ``MIXMHCPRED_PATH`` and then ``MixMHCpred`` on ``PATH``.
    exclude_peptides_with_cysteine : bool
        Exclude cysteine-containing peptides in mhctools before invocation.
        This is version-independent; MixMHCpred 3.0 removed the old ``-c``
        option.
    python_executable : str, optional
        Python interpreter for all upstream v3 stages. Overrides
        ``MIXMHCPRED_PYTHON``. Configure a separate pandas<3 venv to keep
        pandas 3 in the mhctools host; omission preserves existing launchers.
    timeout : float, optional
        Maximum wall-clock seconds for each MixMHCpred subprocess invocation
        (default ``None`` for no timeout). When exceeded, the owned process
        group is terminated.
    num_workers : int or "auto", default "auto"
        Maximum parallel MixMHCpred subprocesses when scoring large peptide
        batches without ``output_dir`` / ``output_motifs``.
    chunk_size : int, default 5000
        Minimum peptides per shard before splitting across worker processes.
    """

    mhc_class = "I"
    DEFAULT_CHUNK_SIZE = 5_000

    @classmethod
    def capabilities(cls) -> PredictorCapabilities:
        """Return MixMHCpred's CPU multi-process sharding capabilities."""
        return PredictorCapabilities(
            supported_backends=("cpu_multiprocess", "cpu"),
            supports_multiprocess=True,
            threads_per_worker=1,
            host_ram_per_worker_bytes=512 * MIB,
            min_items_per_worker=cls.DEFAULT_CHUNK_SIZE,
        )

    def __init__(
            self,
            alleles=None,
            default_peptide_lengths=DEFAULT_CLASS_I_PEPTIDE_LENGTHS,
            program_name=None,
            exclude_peptides_with_cysteine=False,
            python_executable=None,
            timeout=None,
            num_workers="auto",
            chunk_size=DEFAULT_CHUNK_SIZE):
        if isinstance(alleles, str):
            alleles = alleles.split(",")
        normalized = []
        for allele in alleles or ():
            value = normalize_allele_name_or_raw(allele)
            if value not in normalized:
                normalized.append(value)
        BasePredictor.__init__(
            self,
            alleles=normalized,
            default_peptide_lengths=default_peptide_lengths,
            min_peptide_length=8,
            max_peptide_length=14,
            allow_X_in_peptides=False,
            allow_lowercase_in_peptides=False,
            keep_unparseable_alleles=True,
        )
        if isinstance(chunk_size, bool) or not isinstance(chunk_size, int) or chunk_size <= 0:
            raise ValueError(f"chunk_size must be a positive int, got {chunk_size!r}")
        self.execution_plan = plan_execution(
            self.capabilities(),
            num_workers=num_workers,
            min_items_per_worker=chunk_size,
            predictor_name="MixMHCpred",
            log_plan=False,
        )
        self.num_workers = num_workers
        self.chunk_size = chunk_size
        self.program_name = program_name
        self.exclude_peptides_with_cysteine = exclude_peptides_with_cysteine
        self._version = None
        self.python_executable = python_executable
        if timeout is not None:
            if (isinstance(timeout, bool) or not isinstance(timeout, Real)
                    or not math.isfinite(float(timeout)) or float(timeout) <= 0):
                raise ValueError(
                    f"timeout must be a positive finite number or None, got {timeout!r}")
            timeout = float(timeout)
        self.timeout = timeout
        self._runtime = None
        self._runtime_resolved = False
        self._last_mafft_diagnostics: str = ""

    @property
    def runtime(self):
        """Resolve and validate an explicitly selected backend lazily."""
        if not self._runtime_resolved:
            self._runtime = resolve_runtime(self.python_executable)
            self._runtime_resolved = True
        return self._runtime

    @property
    def runtime_info(self):
        """Identify upstream, host and the configured backend independently."""
        runtime = self.runtime
        return dict(upstream_version=self.version, executable=self.executable,
                    host_python_executable=sys.executable,
                    host_python_version=platform.python_version(), host_pandas_version=pd.__version__,
                    backend=runtime.to_dict() if runtime else
                    dict(selection="inherited upstream launcher; interpreter unverified"))

    @property
    def executable(self):
        return resolve_mixmhcpred_path(self.program_name)

    @property
    def version(self):
        if self._version is None:
            self._version = mixmhcpred_version(self.executable)
        return self._version

    def _require_v3(self, feature):
        version = self.version
        if not version or int(version.split(".", 1)[0]) < 3:
            raise RuntimeError(
                f"{feature} requires MixMHCpred 3.0 or newer; detected "
                f"{version or 'an unknown version'} at {self.executable}")

    @staticmethod
    def _validate_output_dir(output_dir):
        path = Path(output_dir).expanduser().resolve()
        if path.exists():
            raise FileExistsError(
                "Refusing to let MixMHCpred replace existing output path: "
                f"{path}")
        if " " in str(path):
            raise ValueError(
                "MixMHCpred 3.0 does not support spaces in output paths: "
                f"{path}")
        return str(path)

    def _run_command(self, args, stdout_path, *, env_overrides=None):
        runtime = self.runtime
        sequence_mode = "-s" in args
        alignment_path = None
        if sequence_mode and "-o" in args:
            out_index = args.index("-o")
            if out_index + 1 < len(args):
                alignment_path = Path(args[out_index + 1]) / "final_alignment.fasta"
        self._last_mafft_diagnostics = ""

        def execute(environment):
            effective_env = environment
            if env_overrides:
                effective_env = dict(os.environ if environment is None else environment)
                effective_env.update(env_overrides)
            with open(stdout_path, "w") as stdout_file:
                run_command(
                    args,
                    suppress_stderr=False,
                    redirect_stdout_file=stdout_file,
                    redirect_stderr_to_stdout=True,
                    env=effective_env,
                    timeout=self.timeout,
                    terminate_process_group=True,
                )

        def raise_failure(error, diag_dir=None):
            stdout = (
                Path(stdout_path).read_text(encoding="utf-8", errors="replace")
                if Path(stdout_path).exists() else "")
            parts = [f"MixMHCpred failed: {error}"]
            if stdout.strip():
                parts.append(stdout.strip()[-2000:])
            if diag_dir is not None:
                detail = format_mafft_diagnostics(
                    diag_dir, alignment_path=alignment_path)
                self._last_mafft_diagnostics = detail
                parts.append(detail)
            parts.append(
                "For an isolated backend, configure MIXMHCPRED_PYTHON or python_executable.")
            raise RuntimeError("\n".join(parts)) from error

        with runtime_environment(runtime) as runtime_env:
            if sequence_mode:
                with mafft_diagnostic_environment(runtime_env) as (mafft_env, diag_dir):
                    try:
                        execute(mafft_env)
                    except (CalledProcessError, TimeoutExpired, OSError) as error:
                        raise_failure(error, diag_dir=diag_dir)
                    self._last_mafft_diagnostics = format_mafft_diagnostics(
                        diag_dir, alignment_path=alignment_path)
            else:
                try:
                    execute(runtime_env)
                except (CalledProcessError, TimeoutExpired, OSError) as error:
                    raise_failure(error)
        return Path(stdout_path).read_text(encoding="utf-8", errors="replace")

    def _predict_detailed_chunk(
            self,
            peptide_list,
            *,
            persistent_dir=None,
            output_motifs=False,
            env_overrides=None):
        created_persistent_dir = False
        with TemporaryDirectory(prefix="mhctools-mixmhcpred-") as temp_dir:
            input_path = Path(temp_dir) / "peptides.txt"
            stdout_path = Path(temp_dir) / "stdout.txt"
            input_path.write_text("\n".join(peptide_list) + "\n")
            if output_motifs:
                assert persistent_dir is not None
                output_path = Path(persistent_dir)
                prediction_path = output_path / "Binding_predictions.txt"
            elif persistent_dir is not None:
                Path(persistent_dir).mkdir(parents=True)
                created_persistent_dir = True
                output_path = Path(persistent_dir) / "Binding_predictions.txt"
                prediction_path = output_path
            else:
                output_path = Path(temp_dir) / "predictions.txt"
                prediction_path = output_path
            args = [
                self.executable,
                "-i", str(input_path),
                "-o", str(output_path),
                "-a", ",".join(self.alleles),
            ]
            if output_motifs:
                args.extend(("-m", "1"))
            try:
                if env_overrides:
                    stdout = self._run_command(
                        args, stdout_path, env_overrides=env_overrides
                    )
                else:
                    stdout = self._run_command(args, stdout_path)
            except Exception:
                if created_persistent_dir and persistent_dir is not None:
                    with suppress(OSError):
                        Path(persistent_dir).rmdir()
                raise
            if not prediction_path.is_file():
                raise RuntimeError(
                    "MixMHCpred exited without creating predictions at "
                    f"{prediction_path}. stdout: {stdout.strip()}")
            artifacts = (
                _collect_artifacts(persistent_dir)
                if persistent_dir is not None else None)
            result = parse_mixmhcpred_output(
                prediction_path,
                alleles=self.alleles,
                artifacts=artifacts,
                stdout=stdout,
            )
            if not result.version:
                result.version = self.version
            result.runtime_info = self.runtime_info
            return _validate_prediction_rows(result, peptide_list)

    def predict_detailed(self, peptides, output_dir=None, output_motifs=False):
        """Run allele-based prediction and retain every MixMHCpred output.

        Provide a new ``output_dir`` to retain ``Binding_predictions.txt`` and
        populate ``result.artifacts``. Set ``output_motifs=True`` alongside
        ``output_dir`` to additionally retain v3.0's motif matrices/images,
        peptide-length distributions, and HTML overview. The method refuses an
        existing output path because upstream deletes its output directory.
        """
        peptide_list, _, _ = _check_flank_inputs(peptides)
        self._check_peptide_inputs(peptide_list)
        if self.exclude_peptides_with_cysteine:
            peptide_list = [p for p in peptide_list if "C" not in p]
        if not peptide_list or not self.alleles:
            return MixMHCpredResult(
                table=pd.DataFrame(columns=(
                    "Peptide", "Score_bestAllele", "BestAllele",
                    "%Rank_bestAllele")),
                allele_info=(),
            )
        if output_motifs and output_dir is None:
            raise ValueError("output_dir is required when output_motifs=True")
        if output_motifs:
            self._require_v3("Motif generation")

        persistent_dir = (
            self._validate_output_dir(output_dir)
            if output_dir is not None else None)
        if persistent_dir is None and not output_motifs:
            plan = plan_execution(
                self.capabilities(),
                num_workers=self.num_workers,
                workload_size=len(peptide_list),
                min_items_per_worker=self.chunk_size,
                predictor_name="MixMHCpred",
            )
            self.execution_plan = plan
            if plan.num_workers > 1 and len(peptide_list) > self.chunk_size:
                n_chunks = min(
                    plan.num_workers,
                    max(1, (len(peptide_list) + self.chunk_size - 1) // self.chunk_size),
                )
                per_chunk = (len(peptide_list) + n_chunks - 1) // n_chunks
                chunks = [
                    peptide_list[i:i + per_chunk]
                    for i in range(0, len(peptide_list), per_chunk)
                ]
                env_overrides = dict(plan.env_overrides) if plan.env_overrides else None
                # Resolve runtime/version lazily before fanning out across threads.
                _ = self.runtime
                _ = self.executable
                with ThreadPoolExecutor(max_workers=len(chunks)) as pool:
                    chunk_results = list(pool.map(
                        lambda ch: self._predict_detailed_chunk(
                            ch, env_overrides=env_overrides
                        ),
                        chunks,
                    ))
                merged_table = pd.concat(
                    [r.table for r in chunk_results], ignore_index=True
                )
                first = chunk_results[0]
                merged = MixMHCpredResult(
                    table=merged_table,
                    allele_info=first.allele_info,
                    version=first.version,
                    comments=first.comments,
                    stdout="\n".join(r.stdout for r in chunk_results if r.stdout),
                    aligned_sequences=first.aligned_sequences,
                    artifacts=None,
                    runtime_info=first.runtime_info,
                )
                return _validate_prediction_rows(merged, peptide_list)

        return self._predict_detailed_chunk(
            peptide_list,
            persistent_dir=persistent_dir,
            output_motifs=output_motifs,
        )

    def predict(self, peptides, n_flanks=None, c_flanks=None):
        """Predict class-I presentation, preserving one result per input."""
        peptide_list, _, _ = _check_flank_inputs(
            peptides, n_flanks, c_flanks)
        self._check_peptide_inputs(peptide_list)
        if not peptide_list:
            return []
        if not self.alleles:
            return [PeptideResult() for _ in peptide_list]

        if self.exclude_peptides_with_cysteine:
            allowed = [p for p in peptide_list if "C" not in p]
        else:
            allowed = peptide_list
        unique_allowed = list(dict.fromkeys(allowed))
        by_peptide = {}
        if unique_allowed:
            detailed = self.predict_detailed(unique_allowed)
            by_peptide = dict(zip(unique_allowed, detailed.predictions, strict=True))
        results = []
        for peptide in peptide_list:
            if self.exclude_peptides_with_cysteine and "C" in peptide:
                results.append(PeptideResult())
            else:
                results.append(PeptideResult(preds=tuple(by_peptide[peptide].preds)))
        return results

    def predict_peptides(self, peptides):
        """Legacy ``BindingPredictionCollection`` prediction API."""
        return BindingPredictionCollection([
            BindingPrediction.from_pred(pred)
            for peptide_result in self.predict(peptides)
            for pred in peptide_result.preds
        ])

    def predict_allele_sequences(
            self,
            allele_sequences,
            peptides=None,
            output_dir=None,
            output_motifs=False):
        """Align MHC-I sequences and optionally predict peptides/motifs.

        Parameters
        ----------
        allele_sequences : mapping or str/path-like
            Mapping of allele identifiers to unaligned MHC-I sequences, or a
            FASTA filename.
        peptides : sequence of str, optional
            Peptides to score against sequence-derived motifs. Omit for
            alignment and/or motif generation only.
        output_dir : str/path-like, optional
            New directory in which to retain all upstream artifacts. Required
            for ``output_motifs=True``. If omitted for alignment/prediction,
            files are parsed from a temporary directory and only structured
            Python output is retained.
        output_motifs : bool
            Generate PWM tables/images, peptide-length distributions, and the
            HTML overview.
        """
        if hasattr(allele_sequences, "items"):
            records = tuple(
                (str(name), str(sequence))
                for name, sequence in allele_sequences.items())
        else:
            records = tuple(
                read_fasta_records(allele_sequences, reject_pre_header=True))
        if not records:
            raise ValueError("At least one MHC-I allele sequence is required")
        names = [name for name, _ in records]
        if any(not name for name in names) or len(set(names)) != len(names):
            raise ValueError("MHC-I FASTA identifiers must be non-empty and unique")
        for name, sequence in records:
            if not sequence or not sequence.isalpha() or not sequence.isupper():
                raise ValueError(
                    f"Invalid MHC-I sequence for {name!r}: expected uppercase "
                    "amino acids")

        peptide_list = None
        if peptides is not None:
            peptide_list, _, _ = _check_flank_inputs(peptides)
            self._check_peptide_inputs(peptide_list)
            if self.exclude_peptides_with_cysteine:
                peptide_list = [p for p in peptide_list if "C" not in p]
            if not peptide_list:
                peptide_list = None
        if output_motifs and output_dir is None:
            raise ValueError("output_dir is required when output_motifs=True")
        self._require_v3("Allele-sequence alignment and prediction")

        persistent_dir = (
            self._validate_output_dir(output_dir)
            if output_dir is not None else None)
        with TemporaryDirectory(
                prefix="mhctools-mixmhcpred-sequences-") as temp_dir:
            sequence_path = Path(temp_dir) / "alleles.fasta"
            peptide_path = Path(temp_dir) / "peptides.txt"
            stdout_path = Path(temp_dir) / "stdout.txt"
            write_fasta_records(sequence_path, records)
            if peptide_list is not None:
                peptide_path.write_text("\n".join(peptide_list) + "\n")
            run_output_dir = Path(persistent_dir or (Path(temp_dir) / "output"))
            args = [
                self.executable,
                "-s", str(sequence_path),
                "-o", str(run_output_dir),
            ]
            if peptide_list is not None:
                args.extend(("-i", str(peptide_path), "-p", "1"))
            if output_motifs:
                args.extend(("-m", "1"))
            stdout = self._run_command(args, stdout_path)
            last_diag = self._last_mafft_diagnostics
            diag_suffix = f"\n{last_diag}" if last_diag else ""

            alignment_path = run_output_dir / "final_alignment.fasta"
            if not alignment_path.is_file() or alignment_path.stat().st_size == 0:
                raise RuntimeError(
                    "MixMHCpred exited without a non-empty sequence alignment. "
                    f"Ensure MAFFT is installed and runnable.{diag_suffix}\n"
                    f"stdout: {stdout.strip()}")
            aligned = tuple(read_fasta_records(alignment_path))
            if not aligned:
                raise RuntimeError(
                    f"MixMHCpred alignment contains no FASTA records.{diag_suffix}")
            artifacts = (
                _collect_artifacts(persistent_dir) if persistent_dir else None)

            if peptide_list is None:
                return MixMHCpredResult(
                    table=pd.DataFrame(columns=(
                        "Peptide", "Score_bestAllele", "BestAllele",
                        "%Rank_bestAllele")),
                    allele_info=_sequence_allele_info(names, artifacts),
                    version=self.version,
                    stdout=stdout,
                    aligned_sequences=aligned,
                    artifacts=artifacts,
                    runtime_info=self.runtime_info,
                )

            prediction_path = run_output_dir / "Binding_predictions.txt"
            if not prediction_path.is_file():
                raise RuntimeError(
                    "MixMHCpred exited without sequence-driven predictions at "
                    f"{prediction_path}.{diag_suffix}\nstdout: {stdout.strip()}")
            result = parse_mixmhcpred_output(
                prediction_path,
                alleles=names,
                artifacts=artifacts,
                stdout=stdout,
                aligned_sequences=aligned,
                sequence_mode=True,
            )
            if not result.version:
                result.version = self.version
            result.runtime_info = self.runtime_info
            return _validate_prediction_rows(result, peptide_list)

    def _default_pred_kind(self):
        return Kind.pMHC_presentation

    def kind_support(self):
        return {
            Kind.pMHC_presentation: {
                "mhc_dependence": "single_allele",
                "mhc_class": "I",
            },
        }
