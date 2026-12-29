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

"""Wrapper for HLApollo class-I flanked MHC presentation predictions.

HLApollo (Thrift et al., *Nature Machine Intelligence* 2024; Genentech) is a
flank-aware pan-allelic Transformer ensemble predicting human HLA class I
antigen presentation for 8–12mer peptides with 10-residue N- and C-terminal
flanking context.

Upstream distributes HLApollo as a compiled Linux x86_64 Nuitka/ONNX binary
(``HLA-Apollo``) and official ``Dockerfile`` under Genentech's non-commercial
academic license. ``mhctools`` shells out to a user-installed local binary
(``program_name`` / ``HLAPOLLO_PATH`` / ``PATH``) or container image
(``backend="docker"``, ``docker_image="hla-apollo"``) and never bundles or
redistributes upstream binaries or weights.

Important calibration note
--------------------------
Upstream ``mhc_pred_0`` is an unbounded presentation logit (higher = stronger).
Upstream ``mhc_pred_0_rank`` is a **global pan-allele** percentile rank on
``[0, 100]``, not a per-allele rank: median random-peptide ranks vary
substantially across alleles (for example, ~12% for ``HLA-C*07:01`` vs. ~97%
for ``HLA-B*27:02``). By default, ``Prediction.percentile_rank`` exposes
``mhc_pred_0_rank`` while ``last_qc`` / :meth:`HLApollo.predict_detailed`
retain both ``mhc_pred_0_rank`` and ``train_allele``. Pass a per-allele
:class:`~mhctools.RankCalibrator` (via ``rank_calibrator=``) to replace it with
per-allele reference-proteome ``%Rank``, or ``rank_calibrator=False`` to leave
``Prediction.percentile_rank`` as ``None``.

Upstream: https://github.com/Genentech/HLApollo
"""

from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor
from contextlib import suppress
from dataclasses import dataclass
import logging
import math
import os
from pathlib import Path
import platform
import shutil
import subprocess
from tempfile import TemporaryDirectory
from typing import Any
from uuid import uuid4

import pandas as pd

from ._validation import (
    deduplicate_batch,
    normalize_pair_inputs,
    validate_timeout,
)
from .allele_formats import format_allele, hlapollo_allele_name
from .base_predictor import (
    BasePredictor,
    DEFAULT_CLASS_I_PEPTIDE_LENGTHS,
    _check_flank_inputs,
)
from .binding_prediction import BindingPrediction
from .binding_prediction_collection import BindingPredictionCollection
from .hardware import GIB, PredictorCapabilities, plan_execution
from .optional_backend import ModelIdentity
from .parsing import parse_optional_score
from .pred import (
    Kind,
    MeasurementContext,
    PeptideResult,
    Prediction,
    peptide_results_dataframe,
)
from .process_helpers import run_command
from .rank_calibration import RankCalibrator, resolve_rank_calibrator
from .unsupported_allele import UnsupportedAllele
from .unsupported_residue import UnsupportedResidueError

logger = logging.getLogger(__name__)

HLAPOLLO_MIN_PEPTIDE_LENGTH = 8
HLAPOLLO_MAX_PEPTIDE_LENGTH = 12
HLAPOLLO_FLANK_LENGTH = 10
HLAPOLLO_FLANK_PAD = "*"
HLAPOLLO_PATH_ENV = "HLAPOLLO_PATH"
HLAPOLLO_DOCKER_IMAGE_ENV = "HLAPOLLO_DOCKER_IMAGE"

DEFAULT_PROGRAM_NAME = "HLA-Apollo"
DEFAULT_DOCKER_IMAGE = "hla-apollo"
DEFAULT_TIMEOUT = 600
DEFAULT_CHUNK_SIZE = 500
AUTO_MIN_CHUNK_SIZE = 2_000
AUTO_LARGE_CHUNK_SIZE = 10_000
AUTO_MAX_CHUNK_SIZE = 25_000
AUTO_LARGE_WORKLOAD_THRESHOLD = 50_000
VALID_BACKENDS = frozenset(("auto", "binary", "docker"))
STANDARD_AMINO_ACIDS = frozenset("ACDEFGHIKLMNPQRSTVWY")
ALLOWED_FLANK_CHARS = STANDARD_AMINO_ACIDS | {HLAPOLLO_FLANK_PAD}

# Upstream Nuitka/ONNX binary crashes with UnicodeDecodeError under POSIX/ASCII
# locales and runs single-threaded ONNX inference regardless of thread count.
_HLAPOLLO_SUBPROCESS_ENV_OVERRIDES = {
    "LANG": "C.UTF-8",
    "LC_ALL": "C.UTF-8",
    "PYTHONUTF8": "1",
    "OMP_NUM_THREADS": "1",
    "MKL_NUM_THREADS": "1",
    "OPENBLAS_NUM_THREADS": "1",
}

_TRUTHY_FLAG_STRINGS = frozenset(("true", "1", "yes", "t"))


@dataclass
class HLApolloResult:
    """Complete parsed output from one :class:`HLApollo` prediction call.

    ``table`` preserves the upstream HLApollo columns (``mhc_pred_0``,
    ``mhc_pred_0_rank``, ``train_allele``, ``peptide_length``, formatted
    ``n_flank``/``c_flank``, and calibrated ``percentile_rank``) aligned with
    the canonical ``predictions`` list.
    """

    table: pd.DataFrame
    predictions: list[PeptideResult]


def resolve_hlapollo_chunk_size(
        workload_size: int,
        num_workers: int = 1,
        chunk_size: int | str = "auto") -> int:
    """Choose rows per HLApollo subprocess invocation.

    Each ``HLA-Apollo`` invocation pays ~15 s of Nuitka self-extraction and
    ONNX Runtime initialization. Under ``chunk_size="auto"``:

    - Interactive batches (``<= 2,000`` unique rows) run in one invocation
      without parallel startup duplication.
    - Medium batches (``2,001..49,999`` rows) assign at least 2,000 rows per
      worker shard.
    - Large proteome batches (``>= 50,000`` rows) scale to 10,000–25,000 rows
      per shard so startup overhead stays under ~1% while keeping per-chunk
      runtime and memory bounded.

    Explicit positive integers are returned verbatim.
    """
    if isinstance(chunk_size, str):
        if chunk_size.strip().lower() != "auto":
            raise ValueError(
                f"chunk_size must be 'auto' or a positive int, got {chunk_size!r}"
            )
    elif isinstance(chunk_size, bool) or not isinstance(chunk_size, int) or chunk_size <= 0:
        raise ValueError(
            f"chunk_size must be 'auto' or a positive int, got {chunk_size!r}"
        )
    else:
        return int(chunk_size)

    n_rows = max(0, int(workload_size))
    workers = max(1, int(num_workers))
    if n_rows <= AUTO_MIN_CHUNK_SIZE:
        return AUTO_MIN_CHUNK_SIZE
    floor = (
        AUTO_LARGE_CHUNK_SIZE
        if n_rows >= AUTO_LARGE_WORKLOAD_THRESHOLD
        else AUTO_MIN_CHUNK_SIZE
    )
    per_worker = (n_rows + workers - 1) // workers
    return min(AUTO_MAX_CHUNK_SIZE, max(floor, per_worker))


def format_hlapollo_flanks(
        n_flank: str = "",
        c_flank: str = "",
        *,
        peptide: str = "",
        input_index: int = 0) -> tuple[str, str]:
    """Slice and ``*``-pad N- and C-terminal flanks to HLApollo's exact 10-aa contract.

    Parameters
    ----------
    n_flank : str, optional
        Upstream N-terminal flanking sequence. The last 10 residues are kept
        and left-padded with ``*`` to length 10.
    c_flank : str, optional
        Downstream C-terminal flanking sequence. The first 10 residues are kept
        and right-padded with ``*`` to length 10.
    peptide : str, optional
        Peptide label included in error diagnostics if a flank contains
        unsupported characters.
    input_index : int, optional
        Row index included in :class:`~mhctools.UnsupportedResidueError`.

    Returns
    -------
    tuple of (str, str)
        Exact 10-character ``(n_flank_10, c_flank_10)`` pair.
    """
    n_clean = (n_flank or "").strip().upper()
    c_clean = (c_flank or "").strip().upper()
    n_used = n_clean[-HLAPOLLO_FLANK_LENGTH:] if n_clean else ""
    c_used = c_clean[:HLAPOLLO_FLANK_LENGTH] if c_clean else ""

    bad_n = set(n_used) - ALLOWED_FLANK_CHARS
    if bad_n:
        raise UnsupportedResidueError(
            "HLApollo N-flank %r for peptide %r contains unsupported character(s): %s"
            % (n_flank, peptide, "".join(sorted(bad_n))),
            peptides=(peptide,) if peptide else (),
            residues=bad_n,
            input_indices=(input_index,),
            field="n_flank",
            predictor_name="HLApollo",
        )
    bad_c = set(c_used) - ALLOWED_FLANK_CHARS
    if bad_c:
        raise UnsupportedResidueError(
            "HLApollo C-flank %r for peptide %r contains unsupported character(s): %s"
            % (c_flank, peptide, "".join(sorted(bad_c))),
            peptides=(peptide,) if peptide else (),
            residues=bad_c,
            input_indices=(input_index,),
            field="c_flank",
            predictor_name="HLApollo",
        )

    return (
        n_used.rjust(HLAPOLLO_FLANK_LENGTH, HLAPOLLO_FLANK_PAD),
        c_used.ljust(HLAPOLLO_FLANK_LENGTH, HLAPOLLO_FLANK_PAD),
    )


def resolve_hlapollo_path(program_name: str | Path | None = None) -> str:
    """Resolve an executable ``HLA-Apollo`` binary path.

    Resolution order is an explicit *program_name*, ``$HLAPOLLO_PATH``, then
    ``HLA-Apollo`` on ``PATH``. A directory path resolves to
    ``<dir>/HLA-Apollo``.
    """
    candidates: list[tuple[str, str]] = []
    if program_name is not None:
        candidates.append(("program_name", str(program_name)))
    else:
        env_path = os.getenv(HLAPOLLO_PATH_ENV)
        if env_path:
            candidates.append((HLAPOLLO_PATH_ENV, env_path))
        else:
            candidates.append(("PATH", DEFAULT_PROGRAM_NAME))

    for source, raw in candidates:
        expanded = Path(raw).expanduser()
        if expanded.is_dir():
            expanded = expanded / DEFAULT_PROGRAM_NAME
        if expanded.is_file():
            if os.access(expanded, os.X_OK):
                return os.path.abspath(str(expanded))
            raise PermissionError(
                f"HLApollo binary from {source} is not executable: {expanded}")
        found = shutil.which(raw)
        if found and os.access(found, os.X_OK):
            return os.path.abspath(found)
        raise FileNotFoundError(
            f"HLApollo binary not found via {source} ({raw!r}). "
            "HLApollo is distributed under Genentech's non-commercial academic "
            "license at https://github.com/Genentech/HLApollo. Install the "
            "Linux x86_64 HLA-Apollo binary and set HLAPOLLO_PATH / program_name, "
            "or build the official Docker image and pass backend='docker' "
            "(docker_image='hla-apollo')."
        )
    raise FileNotFoundError("HLApollo binary not found.")


def hlapollo_runtime_available(
        backend: str = "auto",
        *,
        program_name: str | Path | None = None,
        docker_executable: str = "docker",
        docker_image: str = DEFAULT_DOCKER_IMAGE,
        timeout: float = 15.0) -> tuple[bool, str]:
    """Bounded capability probe for local binary or Docker HLApollo runtimes."""
    if backend not in VALID_BACKENDS:
        raise ValueError(
            f"backend must be one of {sorted(VALID_BACKENDS)}, got {backend!r}")
    if backend in ("auto", "binary"):
        try:
            exe = resolve_hlapollo_path(program_name)
            return True, f"HLApollo binary is available at {exe}"
        except (FileNotFoundError, PermissionError) as exc:
            if backend == "binary":
                return False, str(exc)

    docker_bin = shutil.which(docker_executable)
    if not docker_bin:
        return False, f"Docker executable {docker_executable!r} not found on PATH"
    try:
        completed = subprocess.run(
            [docker_bin, "image", "inspect", docker_image],
            capture_output=True,
            text=True,
            timeout=timeout,
        )
    except (OSError, subprocess.TimeoutExpired) as error:
        return False, f"Docker probe failed for {docker_image!r}: {error}"
    if completed.returncode != 0:
        detail = (completed.stderr or completed.stdout).strip()[-400:]
        return False, f"Docker image {docker_image!r} unavailable: {detail}"
    return True, f"Docker image {docker_image!r} is available"


def _is_truthy_flag(value: Any) -> bool:
    if value is None or isinstance(value, float) and math.isnan(value):
        return False
    if isinstance(value, bool):
        return value
    if isinstance(value, (int, float)):
        return value != 0
    return str(value).strip().lower() in _TRUTHY_FLAG_STRINGS


def _optional_bool(value: Any) -> bool | None:
    if value is None:
        return None
    if isinstance(value, bool):
        return value
    text = str(value).strip().lower()
    if not text or text in ("na", "nan", "none"):
        return None
    if text in _TRUTHY_FLAG_STRINGS:
        return True
    if text in ("false", "0", "no", "f"):
        return False
    return None


def _hlapollo_subprocess_env() -> dict[str, str]:
    env = dict(os.environ)
    env.update(_HLAPOLLO_SUBPROCESS_ENV_OVERRIDES)
    return env


def parse_hlapollo_csv(
        csv_path_or_frame: str | Path | pd.DataFrame,
        *,
        expected_rows: int | None = None) -> pd.DataFrame:
    """Parse and strictly validate an HLApollo output CSV table.

    Fails loudly if ``invalid_allele``, ``invalid_aa``, or ``invalid_length``
    is flagged on any row, if required columns are missing, or if row count
    does not match *expected_rows*.
    """
    if isinstance(csv_path_or_frame, pd.DataFrame):
        frame = csv_path_or_frame.copy()
    else:
        frame = pd.read_csv(csv_path_or_frame, keep_default_na=False)

    required = {"allele", "peptide", "mhc_pred_0"}
    missing = required - set(frame.columns)
    if missing:
        raise ValueError(
            f"HLApollo output missing required column(s): {sorted(missing)}")

    if expected_rows is not None and len(frame) != expected_rows:
        raise ValueError(
            f"HLApollo returned {len(frame)} row(s) for {expected_rows} input row(s)")

    if "invalid_allele" in frame.columns:
        bad_alleles = [
            str(frame["allele"].iloc[i])
            for i in range(len(frame))
            if _is_truthy_flag(frame["invalid_allele"].iloc[i])
        ]
        if bad_alleles:
            raise UnsupportedAllele(
                f"HLApollo flagged invalid allele(s): {sorted(set(bad_alleles))}")

    if "invalid_aa" in frame.columns:
        bad_peps = [
            str(frame["peptide"].iloc[i])
            for i in range(len(frame))
            if _is_truthy_flag(frame["invalid_aa"].iloc[i])
        ]
        if bad_peps:
            raise UnsupportedResidueError(
                f"HLApollo flagged invalid amino acid(s) in peptide(s): {sorted(set(bad_peps))}",
                peptides=tuple(bad_peps),
                field="peptide",
                predictor_name="HLApollo",
            )

    if "invalid_length" in frame.columns:
        bad_len_peps = [
            str(frame["peptide"].iloc[i])
            for i in range(len(frame))
            if _is_truthy_flag(frame["invalid_length"].iloc[i])
        ]
        if bad_len_peps:
            raise ValueError(
                f"HLApollo flagged invalid peptide length(s): {sorted(set(bad_len_peps))}")

    scores = []
    for i, raw in enumerate(frame["mhc_pred_0"].tolist()):
        val = parse_optional_score(raw)
        if val is None:
            raise ValueError(f"HLApollo returned missing/non-finite mhc_pred_0 at row {i}")
        scores.append(val)
    frame["mhc_pred_0"] = scores

    if "mhc_pred_0_rank" in frame.columns:
        ranks = []
        for i, raw in enumerate(frame["mhc_pred_0_rank"].tolist()):
            val = parse_optional_score(raw)
            if val is not None and not (0.0 <= val <= 100.0):
                raise ValueError(
                    f"HLApollo mhc_pred_0_rank out of [0, 100] at row {i}: {val!r}")
            ranks.append(val)
        frame["mhc_pred_0_rank"] = ranks
    else:
        frame["mhc_pred_0_rank"] = [None] * len(frame)

    if "train_allele" in frame.columns:
        frame["train_allele"] = [_optional_bool(v) for v in frame["train_allele"].tolist()]
    else:
        frame["train_allele"] = [None] * len(frame)

    if "peptide_length" not in frame.columns:
        frame["peptide_length"] = [len(str(p)) for p in frame["peptide"].tolist()]

    return frame


class HLApollo(BasePredictor):
    """Wrapper for Genentech's HLApollo class-I flanked presentation predictor.

    Parameters
    ----------
    alleles : str or iterable of str, optional
        Classical human HLA-A, HLA-B, or HLA-C alleles (e.g. ``["HLA-A*02:01"]``).
        Optional at construction when using :meth:`predict_pairs`.
    program_name : str or Path, optional
        Path or command name for the ``HLA-Apollo`` Linux x86_64 binary.
        Defaults to ``$HLAPOLLO_PATH`` or ``HLA-Apollo`` on ``PATH``.
    backend : {"auto", "binary", "docker"}, optional
        Execution backend. ``"auto"`` prefers a local ``HLA-Apollo`` binary and
        falls back to Docker when ``docker_image`` / ``$HLAPOLLO_DOCKER_IMAGE``
        is configured.
    docker_image : str, optional
        Docker image built from Genentech/HLApollo's official ``Dockerfile``
        (default ``$HLAPOLLO_DOCKER_IMAGE`` or ``"hla-apollo"``).
    docker_executable : str, optional
        Docker CLI binary name or path (default ``"docker"``).
    docker_platform : str, optional
        Explicit ``--platform`` passed to ``docker run`` (auto-selects
        ``"linux/amd64"`` on ARM64 hosts such as Apple Silicon).
    default_peptide_lengths : iterable of int, optional
        Default lengths scanned by :meth:`predict_proteins` (8–12).
    process_limit : int, optional
        Legacy alias for ``num_workers`` (``1`` = single process,
        ``<= 0`` = automatic CPU workers).
    num_workers : int or "auto", optional
        Maximum parallel single-core HLApollo processes when sharding large
        batches. Defaults to ``"auto"`` (single process for small batches
        ``<= chunk_size``; cgroup- and RAM-clamped multi-process CPU sharding
        above ``chunk_size``).
    chunk_size : int or "auto", optional
        Rows per worker invocation (default ``"auto"``, scaling from 2,000
        rows on small/medium batches to 10,000–25,000 rows on proteome-scale
        batches to amortize the ~15 s Nuitka unpack and ONNX startup cost).
        Pass an explicit positive integer to override.
    timeout : float, optional
        Per-invocation subprocess timeout in seconds (default 600).
    rank_calibrator : RankCalibrator, mapping, path, bool, or None, optional
        Optional per-allele :class:`~mhctools.RankCalibrator` replacing
        upstream global ``mhc_pred_0_rank`` on ``Prediction.percentile_rank``.
        ``None`` (default) exposes upstream global ``mhc_pred_0_rank``;
        ``False`` leaves ``Prediction.percentile_rank`` as ``None``.
    """

    uses_flanking_sequences = True
    flank_length = HLAPOLLO_FLANK_LENGTH
    n_flank_length = HLAPOLLO_FLANK_LENGTH
    c_flank_length = HLAPOLLO_FLANK_LENGTH
    mhc_class = "I"
    mhc_dependence = "single_allele"
    predictor_version = "1.0"

    @classmethod
    def capabilities(cls) -> PredictorCapabilities:
        """Return HLApollo's CPU multi-process sharding capabilities."""
        return PredictorCapabilities(
            supported_backends=("cpu_multiprocess", "cpu"),
            supports_multiprocess=True,
            threads_per_worker=1,
            host_ram_per_worker_bytes=2 * GIB,
            min_items_per_worker=AUTO_MIN_CHUNK_SIZE,
        )

    @classmethod
    def class_kind_support(cls):
        return {
            Kind.pMHC_presentation: {
                "mhc_dependence": "single_allele",
                "mhc_class": "I",
            }
        }

    def __init__(
            self,
            alleles=None,
            *,
            program_name=None,
            backend="auto",
            docker_image=None,
            docker_executable="docker",
            docker_platform=None,
            default_peptide_lengths=DEFAULT_CLASS_I_PEPTIDE_LENGTHS,
            process_limit=None,
            num_workers=None,
            chunk_size="auto",
            timeout=DEFAULT_TIMEOUT,
            rank_calibrator=None):
        if backend not in VALID_BACKENDS:
            raise ValueError(
                f"backend must be one of {sorted(VALID_BACKENDS)}, got {backend!r}")
        if process_limit is not None and num_workers is not None:
            raise ValueError("Pass either num_workers or process_limit, not both")
        if process_limit is not None and (
            isinstance(process_limit, bool) or not isinstance(process_limit, int)
        ):
            raise TypeError(
                f"process_limit must be int, got {type(process_limit).__name__}")
        if isinstance(chunk_size, str):
            if chunk_size.strip().lower() != "auto":
                raise ValueError(
                    f"chunk_size must be 'auto' or a positive int, got {chunk_size!r}")
            normalized_chunk_size: int | str = "auto"
            plan_min_items = AUTO_MIN_CHUNK_SIZE
        elif isinstance(chunk_size, bool) or not isinstance(chunk_size, int) or chunk_size <= 0:
            raise ValueError(
                f"chunk_size must be 'auto' or a positive int, got {chunk_size!r}")
        else:
            normalized_chunk_size = int(chunk_size)
            plan_min_items = normalized_chunk_size
        self.timeout = validate_timeout(timeout)
        if process_limit is not None:
            requested_workers: int | str = "auto" if process_limit <= 0 else process_limit
            self.process_limit = process_limit
        else:
            requested_workers = "auto" if num_workers is None else num_workers
            self.process_limit = -1 if requested_workers == "auto" else requested_workers
        self._requested_num_workers = requested_workers
        self.execution_plan = plan_execution(
            self.capabilities(),
            num_workers=requested_workers,
            min_items_per_worker=plan_min_items,
            predictor_name="HLApollo",
            log_plan=False,
        )
        self.chunk_size: int | str = normalized_chunk_size
        self.docker_executable = str(docker_executable)
        self.docker_platform = docker_platform
        self._explicit_rank_disabled = rank_calibrator is False
        self.rank_calibrator: RankCalibrator | None = (
            None
            if rank_calibrator in (None, False)
            else resolve_rank_calibrator("hlapollo", rank_calibrator)
        )

        BasePredictor.__init__(
            self,
            alleles=alleles,
            default_peptide_lengths=default_peptide_lengths,
            min_peptide_length=HLAPOLLO_MIN_PEPTIDE_LENGTH,
            max_peptide_length=HLAPOLLO_MAX_PEPTIDE_LENGTH,
        )
        # Validate and cache formatted HLA-Apollo allele spellings (A*02:01) upfront.
        self._allele_cli_names = {
            allele: self._format_hlapollo_allele(allele)
            for allele in self.alleles
        }

        configured_image = docker_image or os.getenv(HLAPOLLO_DOCKER_IMAGE_ENV)
        self.docker_image = configured_image or DEFAULT_DOCKER_IMAGE
        self.program_name: str | None = None
        if backend == "binary":
            self.backend = "binary"
            self.program_name = resolve_hlapollo_path(program_name)
        elif backend == "docker":
            self.backend = "docker"
        else:
            if program_name is not None:
                self.backend = "binary"
                self.program_name = resolve_hlapollo_path(program_name)
            else:
                try:
                    self.program_name = resolve_hlapollo_path(None)
                    self.backend = "binary"
                except FileNotFoundError:
                    if configured_image:
                        self.backend = "docker"
                    else:
                        raise

        self.model_identity = ModelIdentity(
            software_version=self.predictor_version,
            model_name="hlapollo",
        )
        self.last_qc: pd.DataFrame | None = None

    def __str__(self):
        target = self.program_name if self.backend == "binary" else self.docker_image
        return (
            f"HLApollo(alleles={self.alleles}, backend={self.backend!r}, "
            f"target={target!r})"
        )

    def _default_pred_kind(self):
        return Kind.pMHC_presentation

    def kind_support(self):
        return self.class_kind_support()

    def protein_input_flank_lengths(self) -> tuple[int, int]:
        """Return ``(10, 10)`` N/C flank lengths required for HLApollo protein scanning."""
        return (HLAPOLLO_FLANK_LENGTH, HLAPOLLO_FLANK_LENGTH)

    @staticmethod
    def _format_hlapollo_allele(allele: str) -> str:
        try:
            return format_allele(allele, hlapollo_allele_name)
        except Exception as exc:
            raise UnsupportedAllele(
                f"HLApollo supports classical human HLA-A/B/C alleles only, got {allele!r}"
            ) from exc

    def _effective_docker_platform(self) -> str | None:
        if self.docker_platform is not None:
            return self.docker_platform
        machine = platform.machine().lower()
        if machine in ("arm64", "aarch64"):
            return "linux/amd64"
        return None

    def _run_chunk_binary(self, chunk_rows: list[tuple[str, str, str, str]]) -> pd.DataFrame:
        assert self.program_name is not None
        with TemporaryDirectory(prefix="mhctools-hlapollo-") as tmp_dir:
            work = Path(tmp_dir)
            in_csv = work / "input.csv"
            out_csv = work / "output.csv"
            stdout_path = work / "stdout.txt"
            pd.DataFrame(
                chunk_rows,
                columns=["allele", "peptide", "n_flank", "c_flank"],
            ).to_csv(in_csv, index=False)

            args = [self.program_name, str(in_csv), "-o", str(out_csv)]
            try:
                with open(stdout_path, "w", encoding="utf-8") as log_file:
                    run_command(
                        args,
                        suppress_stderr=False,
                        redirect_stdout_file=log_file,
                        redirect_stderr_to_stdout=True,
                        env=_hlapollo_subprocess_env(),
                        timeout=self.timeout,
                        terminate_process_group=True,
                    )
            except (subprocess.CalledProcessError, subprocess.TimeoutExpired, OSError) as error:
                tail = (
                    stdout_path.read_text(encoding="utf-8", errors="replace")[-2000:]
                    if stdout_path.is_file() else ""
                )
                raise RuntimeError(
                    f"HLApollo binary failed: {error}\n{tail.strip()}"
                ) from error

            if not out_csv.is_file():
                tail = stdout_path.read_text(encoding="utf-8", errors="replace")[-2000:]
                raise RuntimeError(
                    f"HLApollo exited without creating {out_csv}.\n{tail.strip()}")
            return parse_hlapollo_csv(out_csv, expected_rows=len(chunk_rows))

    def _run_chunk_docker(self, chunk_rows: list[tuple[str, str, str, str]]) -> pd.DataFrame:
        docker_bin = shutil.which(self.docker_executable)
        if not docker_bin:
            raise FileNotFoundError(
                f"Docker executable {self.docker_executable!r} was not found on PATH")
        with TemporaryDirectory(prefix="mhctools-hlapollo-") as tmp_dir:
            work = Path(tmp_dir)
            in_csv = work / "input.csv"
            out_csv = work / "output.csv"
            stdout_path = work / "stdout.txt"
            pd.DataFrame(
                chunk_rows,
                columns=["allele", "peptide", "n_flank", "c_flank"],
            ).to_csv(in_csv, index=False)

            container_name = f"mhctools-hlapollo-{uuid4().hex}"
            args = [docker_bin, "run", "--rm", "--name", container_name]
            plat = self._effective_docker_platform()
            if plat:
                args.extend(["--platform", plat])
            for key, val in _HLAPOLLO_SUBPROCESS_ENV_OVERRIDES.items():
                args.extend(["-e", f"{key}={val}"])
            args.extend([
                "-v", f"{work}:/work",
                self.docker_image,
                "/work/input.csv",
                "-o", "/work/output.csv",
            ])

            succeeded = False
            try:
                with open(stdout_path, "w", encoding="utf-8") as log_file:
                    run_command(
                        args,
                        suppress_stderr=False,
                        redirect_stdout_file=log_file,
                        redirect_stderr_to_stdout=True,
                        timeout=self.timeout,
                        terminate_process_group=True,
                    )
                succeeded = True
            except (subprocess.CalledProcessError, subprocess.TimeoutExpired, OSError) as error:
                tail = (
                    stdout_path.read_text(encoding="utf-8", errors="replace")[-2000:]
                    if stdout_path.is_file() else ""
                )
                raise RuntimeError(
                    f"HLApollo Docker backend failed: {error}\n{tail.strip()}"
                ) from error
            finally:
                if not succeeded:
                    with suppress(OSError, subprocess.TimeoutExpired):
                        subprocess.run(
                            [docker_bin, "rm", "--force", container_name],
                            stdout=subprocess.DEVNULL,
                            stderr=subprocess.DEVNULL,
                            timeout=5,
                        )

            if not out_csv.is_file():
                tail = stdout_path.read_text(encoding="utf-8", errors="replace")[-2000:]
                raise RuntimeError(
                    f"HLApollo Docker backend exited without creating {out_csv}.\n"
                    f"{tail.strip()}")
            return parse_hlapollo_csv(out_csv, expected_rows=len(chunk_rows))

    def _run_chunk(self, chunk_rows: list[tuple[str, str, str, str]]) -> pd.DataFrame:
        if self.backend == "docker":
            return self._run_chunk_docker(chunk_rows)
        return self._run_chunk_binary(chunk_rows)

    def _score_unique_rows(
            self,
            unique_rows: list[tuple[str, str, str, str]]) -> list[tuple[float, float | None, bool | None]]:
        if not unique_rows:
            return []
        n_rows = len(unique_rows)
        base_min = (
            AUTO_MIN_CHUNK_SIZE
            if self.chunk_size == "auto"
            else int(self.chunk_size)
        )
        base_plan = plan_execution(
            self.capabilities(),
            num_workers=self._requested_num_workers,
            workload_size=n_rows,
            min_items_per_worker=base_min,
            predictor_name="HLApollo",
            log_plan=False,
        )
        effective_chunk = resolve_hlapollo_chunk_size(
            n_rows, base_plan.num_workers, self.chunk_size
        )
        plan = plan_execution(
            self.capabilities(),
            num_workers=self._requested_num_workers,
            workload_size=n_rows,
            min_items_per_worker=effective_chunk,
            predictor_name="HLApollo",
        )
        self.execution_plan = plan
        max_workers = plan.num_workers
        if max_workers <= 1 or n_rows <= effective_chunk:
            frame = self._run_chunk(unique_rows)
        else:
            if self.chunk_size == "auto":
                n_chunks = max(1, (n_rows + effective_chunk - 1) // effective_chunk)
            else:
                n_chunks = min(
                    max_workers,
                    max(1, (n_rows + effective_chunk - 1) // effective_chunk),
                )
            per_chunk = (n_rows + n_chunks - 1) // n_chunks
            chunks = [
                unique_rows[i:i + per_chunk]
                for i in range(0, n_rows, per_chunk)
            ]
            with ThreadPoolExecutor(max_workers=min(max_workers, len(chunks))) as pool:
                frames = list(pool.map(self._run_chunk, chunks))
            frame = pd.concat(frames, ignore_index=True)

        return list(zip(
            frame["mhc_pred_0"].tolist(),
            frame["mhc_pred_0_rank"].tolist(),
            frame["train_allele"].tolist(),
            strict=True,
        ))

    def _predict_pair_rows(
            self,
            peptides: list[str],
            alleles: list[str],
            n_flanks: list[str],
            c_flanks: list[str]) -> tuple[list[PeptideResult], pd.DataFrame]:
        self._check_peptide_inputs(peptides)
        for idx, pep in enumerate(peptides):
            invalid = set(pep) - STANDARD_AMINO_ACIDS
            if invalid:
                raise UnsupportedResidueError(
                    "HLApollo peptide %r contains non-standard amino acid(s): %s"
                    % (pep, "".join(sorted(invalid))),
                    peptides=(pep,),
                    residues=invalid,
                    input_indices=(idx,),
                    field="peptide",
                    predictor_name="HLApollo",
                )
        allele_cache: dict[str, tuple[str, str]] = {}
        canonical_alleles: list[str] = []
        native_alleles: list[str] = []
        for raw_allele in alleles:
            cached = allele_cache.get(raw_allele)
            if cached is None:
                from .allele_normalization import normalize_allele_name
                canonical = normalize_allele_name(raw_allele)
                native = self._format_hlapollo_allele(canonical)
                cached = (canonical, native)
                allele_cache[raw_allele] = cached
            canonical_alleles.append(cached[0])
            native_alleles.append(cached[1])

        formatted_flanks = [
            format_hlapollo_flanks(
                nf, cf, peptide=pep, input_index=idx)
            for idx, (pep, nf, cf) in enumerate(zip(peptides, n_flanks, c_flanks, strict=True))
        ]
        dedup_keys = [
            (native_alleles[i], peptides[i], formatted_flanks[i][0], formatted_flanks[i][1])
            for i in range(len(peptides))
        ]
        scored = deduplicate_batch(dedup_keys, self._score_unique_rows)

        identity = self.model_identity.identity_fields()
        calibrator = self.rank_calibrator
        global_rank_context = MeasurementContext(
            estimate_type="ml_predicted",
            status="available",
            score_semantics="presentation_logit",
            detail=(
                "Upstream HLApollo mhc_pred_0_rank is a global pan-allele "
                "percentile rank on [0, 100], not per-allele; supply "
                "rank_calibrator for per-allele reference-proteome %Rank."
            ),
        )
        calibrated_context = MeasurementContext(
            estimate_type="ml_predicted",
            status="available",
            score_semantics="presentation_logit",
        )

        qc_rows = []
        results: list[PeptideResult] = []
        for idx, (pep, canonical, native, (nf_pad, cf_pad), (logit, global_rank, train_allele)) in enumerate(
            zip(peptides, canonical_alleles, native_alleles, formatted_flanks, scored, strict=True)
        ):
            if self._explicit_rank_disabled:
                rank = None
                ctx = calibrated_context
            elif calibrator is not None:
                rank = calibrator.percentile_rank(logit, canonical, mhc_class="I")
                ctx = calibrated_context
            else:
                rank = global_rank
                ctx = global_rank_context if global_rank is not None else calibrated_context

            pred = Prediction(
                kind=Kind.pMHC_presentation,
                score=float(logit),
                percentile_rank=rank,
                peptide=pep,
                allele=canonical,
                n_flank=n_flanks[idx].strip().upper(),
                c_flank=c_flanks[idx].strip().upper(),
                predictor_name="hlapollo",
                predictor_version=self.predictor_version,
                measurement_context=ctx,
                **identity,
            )
            results.append(PeptideResult(preds=(pred,)))
            qc_rows.append({
                "allele": canonical,
                "native_allele": native,
                "peptide": pep,
                "n_flank": nf_pad,
                "c_flank": cf_pad,
                "peptide_length": len(pep),
                "mhc_pred_0": float(logit),
                "mhc_pred_0_rank": global_rank,
                "percentile_rank": rank,
                "train_allele": train_allele,
            })

        qc_frame = pd.DataFrame(qc_rows)
        self.last_qc = qc_frame
        return results, qc_frame

    def predict_pairs(
            self,
            peptides,
            alleles=None,
            *,
            n_flanks=None,
            c_flanks=None) -> list[PeptideResult]:
        """Predict explicit ``(peptide, allele)`` pairs with optional 10-aa flanks."""
        peptide_list, allele_list = normalize_pair_inputs(peptides, alleles)
        if not peptide_list:
            self.last_qc = pd.DataFrame(columns=[
                "allele", "native_allele", "peptide", "n_flank", "c_flank",
                "peptide_length", "mhc_pred_0", "mhc_pred_0_rank",
                "percentile_rank", "train_allele",
            ])
            return []
        _, nf_checked, cf_checked = _check_flank_inputs(
            peptide_list, n_flanks, c_flanks)
        nf_list = nf_checked if nf_checked is not None else [""] * len(peptide_list)
        cf_list = cf_checked if cf_checked is not None else [""] * len(peptide_list)
        results, _ = self._predict_pair_rows(
            peptide_list, allele_list, nf_list, cf_list)
        return results

    def predict_pairs_dataframe(
            self,
            peptides,
            alleles=None,
            *,
            n_flanks=None,
            c_flanks=None,
            sample_name="") -> pd.DataFrame:
        """``predict_pairs()`` flattened to a canonical DataFrame."""
        return peptide_results_dataframe(
            self.predict_pairs(
                peptides, alleles, n_flanks=n_flanks, c_flanks=c_flanks),
            sample_name,
        )

    def predict_detailed(
            self,
            peptides,
            n_flanks=None,
            c_flanks=None) -> HLApolloResult:
        """Predict for peptides across configured alleles, returning both QC table and results."""
        if not self.alleles:
            raise ValueError(
                "HLApollo was constructed without alleles; pass alleles=[...] to "
                "the constructor or use predict_pairs(peptides, alleles).")
        raw_peptides, raw_nf, raw_cf = _check_flank_inputs(
            peptides, n_flanks, c_flanks)
        peptide_list = [p.strip().upper() for p in raw_peptides]
        if not peptide_list:
            empty_qc = pd.DataFrame(columns=[
                "allele", "native_allele", "peptide", "n_flank", "c_flank",
                "peptide_length", "mhc_pred_0", "mhc_pred_0_rank",
                "percentile_rank", "train_allele",
            ])
            self.last_qc = empty_qc
            return HLApolloResult(table=empty_qc, predictions=[])

        nf_list = raw_nf if raw_nf is not None else [""] * len(peptide_list)
        cf_list = raw_cf if raw_cf is not None else [""] * len(peptide_list)

        flat_peptides = []
        flat_alleles = []
        flat_nf = []
        flat_cf = []
        for pep, nf, cf in zip(peptide_list, nf_list, cf_list, strict=True):
            for allele in self.alleles:
                flat_peptides.append(pep)
                flat_alleles.append(allele)
                flat_nf.append(nf)
                flat_cf.append(cf)

        flat_results, qc_frame = self._predict_pair_rows(
            flat_peptides, flat_alleles, flat_nf, flat_cf)

        grouped: list[PeptideResult] = []
        idx = 0
        for _ in peptide_list:
            preds = []
            for _ in self.alleles:
                preds.extend(flat_results[idx].preds)
                idx += 1
            grouped.append(PeptideResult(preds=tuple(preds)))
        return HLApolloResult(table=qc_frame, predictions=grouped)

    def predict(self, peptides, n_flanks=None, c_flanks=None) -> list[PeptideResult]:
        """Predict presentation scores for peptides with optional N- and C-flanks."""
        return self.predict_detailed(
            peptides, n_flanks=n_flanks, c_flanks=c_flanks).predictions

    def predict_with_flanks(self, peptides, n_flanks, c_flanks) -> list[PeptideResult]:
        """Flank-aware prediction entry point used by :meth:`predict_proteins`."""
        return self.predict(peptides, n_flanks=n_flanks, c_flanks=c_flanks)

    def predict_peptides(self, peptides) -> BindingPredictionCollection:
        """Deprecated legacy API returning a :class:`BindingPredictionCollection`."""
        results = self.predict(peptides)
        return BindingPredictionCollection([
            BindingPrediction.from_pred(pred)
            for result in results
            for pred in result.preds
        ])
