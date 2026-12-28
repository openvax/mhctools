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

"""Repitope (Ogishi & Yotsuyanagi 2019) TCR-repertoire Contact Peptide Profiling predictor.

Wraps the MIT-licensed Repitope 3.1.7 MHC-I immunogenicity predictor
(``masato-ogishi/Repitope``, *Frontiers in Immunology* 2019,
``10.3389/fimmu.2019.00827``) as an allele-independent ``Kind.immunogenicity``
predictor for class-I peptides of length 8–11 residues.

Because upstream Repitope runs in R + Java (``rJava``, ``extraTrees``, ``fst``,
``Biostrings``) with large public TCR CDR3beta fragment libraries (~32 GB heap
in full mode), :class:`Repitope` supports three explicit execution backends
without adding R or Java dependencies to ``mhctools``:

- ``backend="table"``: fast, offline lookup against a precomputed Repitope
  score CSV (such as ``ScoreDF_MHCI_RepitopeV3.csv``) provided via
  ``score_table_path`` or ``REPITOPE_SCORE_TABLE`` (supports local paths and
  HTTP(S) URLs cached via ``datacache``). Unindexed peptides raise loudly.
- ``backend="docker"``: invokes a Repitope 3.1.7 container image (matching the
  ``ImmFerNo`` ``repitope:latest`` container contract) over mounted
  ``FragmentLibrary_TCRSet_Public_RepitopeV3.fst``,
  ``FeatureDF_MHCI_Weighted.10000_RepitopeV3.fst``, and
  ``Repitope_MHCI_Human_Model.rds`` artifacts.
- ``backend="rscript"``: invokes a local ``Rscript`` executable with
  ``Repitope`` 3.1.7 installed directly against local ``.fst``/``.rds`` files.
"""

from __future__ import annotations

from contextlib import suppress
import hashlib
import math
from numbers import Real
import os
from pathlib import Path
import re
import shutil
import subprocess
from tempfile import TemporaryDirectory
from typing import Iterable
from uuid import uuid4

from datacache import fetch_file
import pandas as pd

from .pred import Kind, MeasurementContext, PeptideResult, Prediction
from .process_helpers import run_command
from .unsupported_residue import UnsupportedResidueError
from .wrapper_base import AlleleFreePredictor

CANONICAL_AMINO_ACIDS = frozenset("ACDEFGHIKLMNPQRSTVWY")

MIN_PEPTIDE_LENGTH = 8
MAX_PEPTIDE_LENGTH = 11

DEFAULT_DOCKER_IMAGE = "repitope:latest"
DEFAULT_JAVA_MEM = "32G"
DEFAULT_CORES = 4
DEFAULT_TIMEOUT = 600
DEFAULT_FRAG_DEPTH = 10000
DEFAULT_FRAG_LEN = "3:8"
DEFAULT_SEEDS = "1:5"

DEFAULT_FRAGLIB_FILENAME = "FragmentLibrary_TCRSet_Public_RepitopeV3.fst"
DEFAULT_FEATURES_FILENAME = "FeatureDF_MHCI_Weighted.10000_RepitopeV3.fst"
DEFAULT_MODEL_FILENAME = "Repitope_MHCI_Human_Model.rds"

REPITOPE_DATA_DIR_ENV = "REPITOPE_DATA_DIR"
REPITOPE_SCORE_TABLE_ENV = "REPITOPE_SCORE_TABLE"
REPITOPE_DOCKER_IMAGE_ENV = "REPITOPE_DOCKER_IMAGE"
REPITOPE_RSCRIPT_ENV = "REPITOPE_RSCRIPT"

VALID_BACKENDS = frozenset(("auto", "table", "docker", "rscript"))
VALID_MODES = frozenset(("auto", "score", "predict"))

_JAVA_MEM_RE = re.compile(r"^[1-9]\d*[kKmMgG]$")

_LOCAL_RSCRIPT_TEMPLATE = r"""
args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(flag, default = NULL) {
  idx <- match(flag, args)
  if (is.na(idx) || idx == length(args)) return(default)
  args[[idx + 1L]]
}
peptides_file <- get_arg("--peptides")
output_file   <- get_arg("--output")
fraglib_file  <- get_arg("--fraglib")
features_file <- get_arg("--features")
model_file    <- get_arg("--model")
mode          <- get_arg("--mode", "auto")
fast_mode     <- identical(get_arg("--fast", "1"), "1")
frag_depth    <- as.integer(get_arg("--fragDepth", "10000"))
frag_len_raw  <- get_arg("--fragLen", "3:8")
seeds_raw     <- get_arg("--seeds", "1:5")
cores         <- as.integer(get_arg("--cores", "4"))
java_mem      <- get_arg("--javaMem", "32G")

options(java.parameters = paste0("-Xmx", java_mem))
suppressPackageStartupMessages({
  library(rJava)
  .jinit()
  library(data.table)
  library(fst)
  library(Repitope)
})
if (!"pairwiseAlignment" %in% getNamespaceExports("Biostrings")) {
  if (requireNamespace("pwalign", quietly = TRUE)) {
    assignInNamespace("pairwiseAlignment", pwalign::pairwiseAlignment, ns = "Biostrings")
  }
}
parse_nums <- function(x) {
  x <- gsub(" ", "", x)
  if (grepl("^[0-9]+:[0-9]+$", x)) {
    a <- as.integer(strsplit(x, ":")[[1]])
    return(seq.int(a[1], a[2]))
  }
  as.integer(strsplit(x, ",")[[1]])
}
FragLset <- parse_nums(frag_len_raw)
SeedSet  <- parse_nums(seeds_raw)

data("MHCI_Human", package = "Repitope")
data("MHCI_Human_MinimumFeatureSet", package = "Repitope")
mhci_meta <- MHCI_Human[, .(Peptide, Immunogenicity)]
mhci_min  <- MHCI_Human_MinimumFeatureSet
training_peptides <- mhci_meta$Peptide

DT <- data.table::fread(peptides_file)
peptideSet <- unique(as.character(DT[["Peptide"]]))

if (!fast_mode) {
  mf <- fst::read_fst(features_file, as.data.table = TRUE)
  fragLibDT <- fst::read_fst(fraglib_file, as.data.table = TRUE)
  tmp_out <- tempfile(pattern = "repitope_full_")
  dir.create(tmp_out, recursive = TRUE)
  res <- EpitopePrioritization(
    featureDF = mf[Peptide %in% mhci_meta$Peptide, ],
    metadataDF = mhci_meta,
    peptideSet = peptideSet,
    fragLib = fragLibDT,
    aaIndexIDSet = "all",
    fragLenSet = FragLset,
    fragDepth = frag_depth,
    fragLibType = "Weighted",
    featureSet = mhci_min,
    seedSet = SeedSet,
    coreN = cores,
    outDir = tmp_out
  )
  out_dt <- as.data.table(res$PrioritizationDF)
  out_dt[, ScoringPath := "full_prioritization"]
  data.table::fwrite(out_dt, output_file)
  quit(save = "no", status = 0)
}

if (mode == "score") {
  missing <- setdiff(peptideSet, training_peptides)
  if (length(missing) > 0) {
    stop(sprintf("mode='score' requires training peptides; missing: %s",
                 paste(head(missing, 5), collapse = ", ")))
  }
  score_set <- peptideSet
  predict_set <- character(0)
} else if (mode == "predict") {
  score_set <- character(0)
  predict_set <- peptideSet
} else {
  score_set <- intersect(peptideSet, training_peptides)
  predict_set <- setdiff(peptideSet, training_peptides)
}

parts <- list()
mf <- NULL
models <- NULL
ensure_mf <- function() {
  if (is.null(mf)) {
    mf <<- fst::read_fst(features_file, as.data.table = TRUE)
  }
  mf
}
ensure_models <- function() {
  if (is.null(models)) {
    ensure_mf()
    models <<- Immunogenicity_TrainModels(
      featureDF = mf[Peptide %in% mhci_meta$Peptide, ],
      metadataDF = mhci_meta,
      featureSet = mhci_min,
      seedSet = SeedSet,
      coreN = cores
    )
  }
  models
}
if (length(score_set) > 0) {
  cached <- if (!is.null(model_file) && nzchar(model_file) && file.exists(model_file)) readRDS(model_file) else NULL
  if (!is.null(cached) && identical(as.integer(cached$SeedSet), as.integer(SeedSet))) {
    internal_scores <- Immunogenicity_SummarizeInternalScores(cached)
  } else {
    internal_scores <- Immunogenicity_SummarizeInternalScores(ensure_models())
  }
  rs <- copy(internal_scores[Peptide %in% score_set, ])
  rs[, ScoringPath := "internal_cv"]
  parts[[length(parts) + 1L]] <- rs
}
if (length(predict_set) > 0) {
  ensure_models()
  target_cols <- models$FeatureSet
  missing_feats <- setdiff(predict_set, mf$Peptide)
  if (length(missing_feats) > 0) {
    fragLibDT <- fst::read_fst(fraglib_file, as.data.table = TRUE)
    tmp_feat_dir <- tempfile(pattern = "repitope_feat_")
    new_feats <- Features(
      peptideSet = missing_feats,
      fragLib = fragLibDT,
      aaIndexIDSet = "all",
      fragLenSet = FragLset,
      fragDepth = frag_depth,
      fragLibType = "Weighted",
      featureSet = mhci_min,
      seedSet = SeedSet,
      coreN = cores,
      tmpDir = tmp_feat_dir
    )[[1]]
    mf <- rbind(mf, new_feats[Peptide %in% missing_feats, ], fill = TRUE)
  }
  pred_feats <- copy(mf[Peptide %in% predict_set, ])
  pred_feats[, (target_cols) := lapply(.SD, as.numeric), .SDcols = target_cols]
  rp <- Immunogenicity_Predict(
    list(pred_feats[, .SD, .SDcols = c("Peptide", target_cols)]),
    models
  )[[1]]
  if ("Data" %in% names(rp)) rp[, Data := NULL]
  rp[, ScoringPath := "predict"]
  parts[[length(parts) + 1L]] <- rp
}

results <- rbindlist(parts, fill = TRUE)
results <- results[match(peptideSet, results$Peptide), ]
data.table::fwrite(results, output_file)
"""


def load_repitope_score_table(
        source: str | Path,
        *,
        expected_sha256: str | None = None,
        subdir: str = "mhctools") -> tuple[dict[str, tuple[float, float | None]], str]:
    """Load a precomputed Repitope CSV score table (e.g. ``ScoreDF_MHCI_RepitopeV3.csv``).

    URLs are downloaded and cached via :func:`datacache.fetch_file`.

    Parameters
    ----------
    source : path-like or URL str
        CSV file containing ``Peptide`` and ``ImmunogenicityScore`` columns
        (and optional ``ImmunogenicityScore.cv`` column).
    expected_sha256 : str, optional
        Expected SHA256 hex digest of the raw file bytes.
    subdir : str
        ``datacache`` subdirectory when ``source`` is a URL.

    Returns
    -------
    tuple of (dict, str)
        ``(scores_by_peptide, sha256_hex)`` mapping uppercase peptide to
        ``(immunogenicity_score, cv_or_none)``.
    """
    text_source = str(source)
    if text_source.startswith(("http://", "https://")):
        local_path = Path(fetch_file(download_url=text_source, subdir=subdir))
    else:
        local_path = Path(text_source).expanduser()
        if not local_path.is_file():
            raise FileNotFoundError(
                f"Repitope score table not found: {local_path}")

    raw_bytes = local_path.read_bytes()
    digest = hashlib.sha256(raw_bytes).hexdigest()
    if expected_sha256 is not None and digest != expected_sha256.lower():
        raise ValueError(
            f"Repitope score table SHA256 mismatch: expected {expected_sha256}, "
            f"got {digest}")

    frame = pd.read_csv(local_path)
    required = {"Peptide", "ImmunogenicityScore"}
    missing = required - set(frame.columns)
    if missing:
        raise ValueError(
            f"Repitope score table missing required column(s): {sorted(missing)}")

    has_cv = "ImmunogenicityScore.cv" in frame.columns
    peptides = frame["Peptide"].tolist()
    scores = frame["ImmunogenicityScore"].tolist()
    cvs = frame["ImmunogenicityScore.cv"].tolist() if has_cv else [None] * len(frame)

    table: dict[str, tuple[float, float | None]] = {}
    for row_idx, (pep_raw, score_raw, cv_raw) in enumerate(zip(peptides, scores, cvs)):
        if pd.isna(pep_raw) or not str(pep_raw).strip():
            raise ValueError(
                f"Repitope score table contains missing Peptide at row {row_idx}")
        pep = str(pep_raw).strip().upper()
        if pd.isna(score_raw):
            raise ValueError(
                f"Repitope score table contains missing ImmunogenicityScore for "
                f"{pep!r} at row {row_idx}")
        score_val = float(score_raw)
        if not math.isfinite(score_val):
            raise ValueError(
                f"Non-finite Repitope score for {pep!r}: {score_raw!r}")
        if pep in table:
            raise ValueError(
                f"Repitope score table contains duplicate peptide {pep!r} at row {row_idx}")
        cv_val = None if cv_raw is None or pd.isna(cv_raw) else float(cv_raw)
        if cv_val is not None and not math.isfinite(cv_val):
            raise ValueError(
                f"Non-finite Repitope CV score for {pep!r}: {cv_raw!r}")
        table[pep] = (score_val, cv_val)

    if not table:
        raise ValueError(f"Repitope score table contains no valid rows: {local_path}")
    return table, digest


def repitope_runtime_available(
        backend: str = "docker",
        *,
        docker_executable: str = "docker",
        docker_image: str = DEFAULT_DOCKER_IMAGE,
        rscript_executable: str = "Rscript",
        timeout: float = 15.0) -> tuple[bool, str]:
    """Bounded capability probe for optional Repitope Docker or local R runtimes."""
    if backend == "docker":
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

    if backend == "rscript":
        rscript_bin = shutil.which(rscript_executable)
        if not rscript_bin:
            return False, f"Rscript executable {rscript_executable!r} not found on PATH"
        try:
            completed = subprocess.run(
                [
                    rscript_bin,
                    "-e",
                    "cat(as.character(packageVersion('Repitope')))",
                ],
                capture_output=True,
                text=True,
                timeout=timeout,
            )
        except (OSError, subprocess.TimeoutExpired) as error:
            return False, f"Rscript Repitope probe failed: {error}"
        if completed.returncode != 0:
            detail = (completed.stderr or completed.stdout).strip()[-400:]
            return False, f"R Repitope package unavailable: {detail}"
        version = completed.stdout.strip()
        return True, f"Local R Repitope {version} is available at {rscript_bin}"

    raise ValueError(f"Unsupported Repitope probe backend {backend!r}")


def _validate_peptides(peptides: Iterable[str], min_len: int, max_len: int) -> list[str]:
    cleaned: list[str] = []
    for index, raw in enumerate(peptides):
        if not isinstance(raw, str):
            raise ValueError(
                f"Repitope expected string peptide at index {index}, "
                f"got {type(raw).__name__}")
        peptide = raw.strip().upper()
        length = len(peptide)
        if length < min_len or length > max_len:
            raise ValueError(
                f"Repitope supports MHC-I peptides of length {min_len}-{max_len}; "
                f"got {raw!r} (length {length})")
        invalid = set(peptide) - CANONICAL_AMINO_ACIDS
        if invalid:
            raise UnsupportedResidueError(
                f"Peptide {peptide!r} contains non-standard amino acid(s): "
                f"{''.join(sorted(invalid))}",
                peptides=(peptide,),
                residues=invalid,
                input_indices=(index,),
                field="peptide",
                predictor_name="Repitope",
            )
        cleaned.append(peptide)
    return cleaned


class Repitope(AlleleFreePredictor):
    """Repitope (Ogishi & Yotsuyanagi 2019) MHC-I Contact Peptide Profiling predictor.

    Allele-independent immunogenicity predictor scoring canonical 8–11mer
    peptides via Contact Peptide Profiling (CPP) against a public TCR CDR3beta
    fragment library. Emits ``Kind.immunogenicity`` predictions with empty
    ``allele``.

    Parameters
    ----------
    backend : {'auto', 'table', 'docker', 'rscript'}
        Execution backend. ``'auto'`` selects ``'table'`` when
        ``score_table_path`` (or ``REPITOPE_SCORE_TABLE``) is configured,
        ``'rscript'`` when ``rscript_executable`` or ``REPITOPE_RSCRIPT`` is
        configured, or ``'docker'`` otherwise.
    score_table_path : path-like or URL str, optional
        Precomputed Repitope score CSV (e.g. ``ScoreDF_MHCI_RepitopeV3.csv``)
        for fast offline table lookup.
    score_table_sha256 : str, optional
        Expected SHA256 digest for ``score_table_path``.
    repitope_data_dir : path-like, optional
        Directory containing ``FragmentLibrary_TCRSet_Public_RepitopeV3.fst``,
        ``FeatureDF_MHCI_Weighted.10000_RepitopeV3.fst``, and
        ``Repitope_MHCI_Human_Model.rds``. Falls back to ``REPITOPE_DATA_DIR``.
    fraglib_path, features_path, model_path : path-like, optional
        Explicit overrides for individual Repitope ``.fst`` / ``.rds`` files.
    docker_image : str, optional
        Docker image containing Repitope 3.1.7 (default ``'repitope:latest'``
        or ``REPITOPE_DOCKER_IMAGE``).
    docker_executable : str
        Docker CLI executable (default ``'docker'``).
    rscript_executable : str, optional
        Path/name of local ``Rscript`` executable when using ``backend='rscript'``.
    mode : {'auto', 'score', 'predict'}
        Repitope scoring path: ``'auto'`` uses held-out CV scores for
        ``MHCI_Human`` peptides and forward-pass ExtraTrees prediction for novel
        peptides; ``'score'`` requires training peptides; ``'predict'`` forces
        forward-pass prediction.
    fast_mode : bool
        If ``True`` (default), skips in-silico mutagenesis and neighbor-network
        clustering. Set ``False`` to enable :meth:`predict_escape_potential`
        and :meth:`predict_cluster_average`.
    java_mem : str
        JVM heap size for ``rJava`` / ``extraTrees`` (default ``'32G'``).
    cores : int
        CPU cores for R parallel feature/model workers (default ``4``).
    frag_depth : int
        TCR fragment sampling depth (default ``10000``).
    frag_len : str
        Fragment length range (default ``'3:8'``).
    seeds : str
        Ensemble random seeds (default ``'1:5'``).
    timeout : float
        Maximum wall-clock seconds per Repitope invocation (default ``600``).
    """

    mhc_class = "I"
    prediction_method_name = "repitope"

    def __init__(
            self,
            *,
            backend: str = "auto",
            score_table_path: str | Path | None = None,
            score_table_sha256: str | None = None,
            repitope_data_dir: str | Path | None = None,
            fraglib_path: str | Path | None = None,
            features_path: str | Path | None = None,
            model_path: str | Path | None = None,
            docker_image: str | None = None,
            docker_executable: str = "docker",
            rscript_executable: str | None = None,
            mode: str = "auto",
            fast_mode: bool = True,
            java_mem: str = DEFAULT_JAVA_MEM,
            cores: int = DEFAULT_CORES,
            frag_depth: int = DEFAULT_FRAG_DEPTH,
            frag_len: str = DEFAULT_FRAG_LEN,
            seeds: str = DEFAULT_SEEDS,
            timeout: float = DEFAULT_TIMEOUT):
        if backend not in VALID_BACKENDS:
            raise ValueError(
                f"backend must be one of {sorted(VALID_BACKENDS)}, got {backend!r}")
        if mode not in VALID_MODES:
            raise ValueError(
                f"mode must be one of {sorted(VALID_MODES)}, got {mode!r}")
        if not isinstance(java_mem, str) or not _JAVA_MEM_RE.match(java_mem.strip()):
            raise ValueError(
                f"java_mem must match e.g. '32G' or '4096M', got {java_mem!r}")
        if isinstance(cores, bool) or not isinstance(cores, int) or cores < 1:
            raise ValueError(f"cores must be a positive integer, got {cores!r}")
        if isinstance(frag_depth, bool) or not isinstance(frag_depth, int) or frag_depth < 1:
            raise ValueError(
                f"frag_depth must be a positive integer, got {frag_depth!r}")
        if (isinstance(timeout, bool) or not isinstance(timeout, Real)
                or not math.isfinite(float(timeout)) or float(timeout) <= 0):
            raise ValueError(
                f"timeout must be a positive finite number, got {timeout!r}")

        env_table = (os.environ.get(REPITOPE_SCORE_TABLE_ENV) or "").strip() or None
        resolved_table = score_table_path if score_table_path is not None else env_table

        if rscript_executable is None:
            rscript_executable = os.getenv(REPITOPE_RSCRIPT_ENV) or None
        if backend == "auto":
            if resolved_table is not None:
                resolved_backend = "table"
            elif rscript_executable is not None:
                resolved_backend = "rscript"
            else:
                resolved_backend = "docker"
        else:
            resolved_backend = backend

        self.backend = resolved_backend
        self.mode = mode
        self.fast_mode = bool(fast_mode)
        self.java_mem = java_mem.strip()
        self.cores = int(cores)
        self.frag_depth = int(frag_depth)
        self.frag_len = str(frag_len).strip()
        self.seeds = str(seeds).strip()
        self.timeout = float(timeout)
        self.min_peptide_length = MIN_PEPTIDE_LENGTH
        self.max_peptide_length = MAX_PEPTIDE_LENGTH

        self.docker_image = (
            docker_image.strip()
            if docker_image is not None
            else os.environ.get(REPITOPE_DOCKER_IMAGE_ENV, DEFAULT_DOCKER_IMAGE).strip()
        )
        self.docker_executable = docker_executable
        self.rscript_executable = rscript_executable or "Rscript"

        self._score_table: dict[str, tuple[float, float | None]] | None = None
        self.table_sha256: str = ""
        self.fraglib_path: Path | None = None
        self.features_path: Path | None = None
        self.model_path: Path | None = None

        if self.backend == "table":
            if resolved_table is None:
                raise ValueError(
                    "Repitope(backend='table') requires score_table_path or "
                    f"{REPITOPE_SCORE_TABLE_ENV}")
            self._score_table, self.table_sha256 = load_repitope_score_table(
                resolved_table, expected_sha256=score_table_sha256)
        else:
            data_dir_raw = (
                repitope_data_dir
                if repitope_data_dir is not None
                else os.environ.get(REPITOPE_DATA_DIR_ENV)
            )
            data_dir = Path(data_dir_raw).expanduser() if data_dir_raw else None
            self.fraglib_path = self._resolve_asset(
                fraglib_path, data_dir, DEFAULT_FRAGLIB_FILENAME, "fraglib_path")
            self.features_path = self._resolve_asset(
                features_path, data_dir, DEFAULT_FEATURES_FILENAME, "features_path")
            self.model_path = self._resolve_asset(
                model_path, data_dir, DEFAULT_MODEL_FILENAME, "model_path",
                required=False)

    @staticmethod
    def _resolve_asset(explicit, data_dir, default_filename, param_name, required=True):
        if explicit is not None:
            path = Path(explicit).expanduser().resolve()
            if not path.is_file():
                raise FileNotFoundError(
                    f"Repitope {param_name} does not exist: {path}")
            return path
        if data_dir is not None:
            candidate = (data_dir / default_filename).resolve()
            if candidate.is_file():
                return candidate
            nested = (data_dir / "data" / "in" / default_filename).resolve()
            if nested.is_file():
                return nested
            if required:
                raise FileNotFoundError(
                    f"Repitope {default_filename} not found under {data_dir}; "
                    f"pass {param_name} explicitly or set {REPITOPE_DATA_DIR_ENV}")
            return None
        if required:
            raise ValueError(
                f"Repitope requires {param_name}, repitope_data_dir, or "
                f"{REPITOPE_DATA_DIR_ENV} (or score_table_path for table mode)")
        return None

    def _version_for_mode(self, mode: str) -> str:
        if self.backend == "table":
            return f"repitope-3.1.7:table:{self.table_sha256[:12]}"
        if self.backend == "docker":
            return f"repitope-3.1.7:docker:{self.docker_image}:mode={mode}:fast={int(self.fast_mode)}"
        return f"repitope-3.1.7:rscript:mode={mode}:fast={int(self.fast_mode)}"

    @property
    def predictor_version(self) -> str:
        """Exact backend, scoring mode, and artifact/table identity for caching."""
        return self._version_for_mode(self.mode)

    def __str__(self) -> str:
        return f"Repitope(backend={self.backend!r}, mode={self.mode!r})"

    def _default_pred_kind(self):
        return Kind.immunogenicity

    def _score_from_table(self, unique_peptides: list[str]) -> pd.DataFrame:
        assert self._score_table is not None
        missing = [p for p in unique_peptides if p not in self._score_table]
        if missing:
            raise KeyError(
                f"Repitope score table is missing {len(missing)} peptide(s) "
                f"(e.g. {missing[:5]}); use backend='docker' or backend='rscript' "
                "for forward-pass prediction on novel peptides.")
        rows = []
        for pep in unique_peptides:
            score, cv = self._score_table[pep]
            rows.append({
                "Peptide": pep,
                "ImmunogenicityScore": score,
                "ImmunogenicityScore.cv": cv,
                "ScoringPath": "table_lookup",
            })
        return pd.DataFrame(rows)

    def _run_docker_backend(self, unique_peptides: list[str], mode: str) -> pd.DataFrame:
        docker_bin = shutil.which(self.docker_executable)
        if not docker_bin:
            raise FileNotFoundError(
                f"Docker executable {self.docker_executable!r} was not found on PATH")
        assert self.fraglib_path is not None and self.features_path is not None

        with TemporaryDirectory(prefix="mhctools-repitope-") as tmp_dir:
            work = Path(tmp_dir)
            in_csv = work / "peptides.csv"
            out_csv = work / "scores.csv"
            stdout_path = work / "stdout.txt"
            pd.DataFrame({"Peptide": unique_peptides}).to_csv(in_csv, index=False)

            container_name = f"mhctools-repitope-{uuid4().hex}"
            args = [
                docker_bin, "run", "--rm", "--name", container_name,
                "-e", f"JAVA_MEM={self.java_mem}",
                "-e", f"CORES={self.cores}",
                "-v", f"{work}:/work",
                "-v", f"{self.fraglib_path}:/data/fraglib.fst:ro",
                "-v", f"{self.features_path}:/data/features.fst:ro",
            ]
            if self.model_path is not None:
                args.extend(["-v", f"{self.model_path}:/data/model.rds:ro"])

            script_name = "/app/run_repitope_fast.R" if self.fast_mode else "/app/run_repitope.R"
            args.extend([
                "--entrypoint", "Rscript",
                self.docker_image,
                script_name,
                "--peptides", "/work/peptides.csv",
                "--output", "/work/scores.csv",
                "--fraglib", "/data/fraglib.fst",
                "--features", "/data/features.fst",
                "--lengths", f"{self.min_peptide_length}:{self.max_peptide_length}",
                "--fragDepth", str(self.frag_depth),
                "--fragLen", self.frag_len,
                "--seeds", self.seeds,
                "--cores", str(self.cores),
            ])
            if self.fast_mode:
                args.extend(["--mode", mode])
            if self.model_path is not None:
                args.extend(["--model", "/data/model.rds"])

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
                    f"Repitope Docker backend failed: {error}\n{tail.strip()}"
                ) from error
            finally:
                if not succeeded:
                    # Killing the host `docker run` client does not guarantee
                    # the daemon stops the container; remove by name explicitly.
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
                    f"Repitope Docker backend exited without creating {out_csv}.\n"
                    f"{tail.strip()}")
            return pd.read_csv(out_csv)

    def _run_rscript_backend(self, unique_peptides: list[str], mode: str) -> pd.DataFrame:
        rscript_bin = shutil.which(self.rscript_executable)
        if not rscript_bin:
            raise FileNotFoundError(
                f"Rscript executable {self.rscript_executable!r} was not found on PATH")
        assert self.fraglib_path is not None and self.features_path is not None

        with TemporaryDirectory(prefix="mhctools-repitope-r-") as tmp_dir:
            work = Path(tmp_dir)
            in_csv = work / "peptides.csv"
            out_csv = work / "scores.csv"
            script_path = work / "run_repitope_mhctools.R"
            stdout_path = work / "stdout.txt"
            pd.DataFrame({"Peptide": unique_peptides}).to_csv(in_csv, index=False)
            script_path.write_text(_LOCAL_RSCRIPT_TEMPLATE, encoding="utf-8")

            args = [
                rscript_bin, str(script_path),
                "--peptides", str(in_csv),
                "--output", str(out_csv),
                "--fraglib", str(self.fraglib_path),
                "--features", str(self.features_path),
                "--mode", mode,
                "--fast", "1" if self.fast_mode else "0",
                "--fragDepth", str(self.frag_depth),
                "--fragLen", self.frag_len,
                "--seeds", self.seeds,
                "--cores", str(self.cores),
                "--javaMem", self.java_mem,
            ]
            if self.model_path is not None:
                args.extend(["--model", str(self.model_path)])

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
            except (subprocess.CalledProcessError, subprocess.TimeoutExpired, OSError) as error:
                tail = (
                    stdout_path.read_text(encoding="utf-8", errors="replace")[-2000:]
                    if stdout_path.is_file() else ""
                )
                raise RuntimeError(
                    f"Repitope Rscript backend failed: {error}\n{tail.strip()}"
                ) from error

            if not out_csv.is_file():
                tail = stdout_path.read_text(encoding="utf-8", errors="replace")[-2000:]
                raise RuntimeError(
                    f"Repitope Rscript backend exited without creating {out_csv}.\n"
                    f"{tail.strip()}")
            return pd.read_csv(out_csv)

    def predict_detailed(
            self,
            peptides: str | Iterable[str],
            *,
            mode: str | None = None) -> pd.DataFrame:
        """Return detailed Repitope output columns aligned to input order."""
        effective_mode = self.mode if mode is None else mode
        if effective_mode not in VALID_MODES:
            raise ValueError(
                f"mode must be one of {sorted(VALID_MODES)}, got {effective_mode!r}")

        raw_list = [peptides] if isinstance(peptides, str) else list(peptides)
        if not raw_list:
            return pd.DataFrame(columns=[
                "Peptide", "ImmunogenicityScore", "ImmunogenicityScore.cv",
                "ScoringPath",
            ])

        cleaned = _validate_peptides(
            raw_list, self.min_peptide_length, self.max_peptide_length)
        unique_peptides = list(dict.fromkeys(cleaned))

        if self.backend == "table":
            unique_df = self._score_from_table(unique_peptides)
        elif self.backend == "docker":
            unique_df = self._run_docker_backend(unique_peptides, effective_mode)
        else:
            unique_df = self._run_rscript_backend(unique_peptides, effective_mode)

        if "Peptide" not in unique_df.columns or "ImmunogenicityScore" not in unique_df.columns:
            raise RuntimeError(
                "Repitope output is missing required 'Peptide' or "
                f"'ImmunogenicityScore' columns (got {list(unique_df.columns)})")

        unique_df = unique_df.copy()
        unique_df["Peptide"] = unique_df["Peptide"].astype(str).str.strip().str.upper()
        if unique_df["Peptide"].duplicated().any():
            dups = unique_df.loc[unique_df["Peptide"].duplicated(), "Peptide"].unique().tolist()
            raise RuntimeError(
                f"Repitope backend returned duplicate rows for peptide(s): {dups[:5]}")

        indexed = unique_df.set_index("Peptide")
        missing = [p for p in unique_peptides if p not in indexed.index]
        if missing:
            raise RuntimeError(
                f"Repitope backend omitted {len(missing)} requested peptide(s): "
                f"{missing[:5]}")
        return indexed.loc[cleaned].reset_index()

    def predict(self, peptides: str | Iterable[str], *, mode: str | None = None):
        """Predict allele-independent MHC-I immunogenicity via Repitope CPP.

        Parameters
        ----------
        peptides : str or iterable of str
            Canonical 8–11mer MHC-I peptides.
        mode : {'auto', 'score', 'predict'}, optional
            Overrides the instance's default scoring mode.

        Returns
        -------
        list of PeptideResult
            One allele-free ``Kind.immunogenicity`` prediction per input.
        """
        effective_mode = self.mode if mode is None else mode
        version = self._version_for_mode(effective_mode)
        frame = self.predict_detailed(peptides, mode=effective_mode)
        if frame.empty:
            return []

        peps = frame["Peptide"].tolist()
        scores = frame["ImmunogenicityScore"].tolist()
        paths = (
            frame["ScoringPath"].tolist()
            if "ScoringPath" in frame.columns
            else [self.backend] * len(frame)
        )
        results = []
        for peptide, raw_score, path_label in zip(peps, scores, paths):
            score = float(raw_score)
            if not math.isfinite(score):
                raise RuntimeError(
                    f"Repitope returned non-finite score for {peptide!r}: {raw_score!r}")
            context = MeasurementContext(
                estimate_type="ml_predicted",
                score_semantics="repitope-cpp-immunogenicity",
                detail=(
                    f"Ogishi et al. 2019 Repitope 3.1.7 Contact Peptide Profiling "
                    f"(backend={self.backend}, path={path_label})"
                ),
            )
            results.append(PeptideResult(preds=(Prediction(
                kind=Kind.immunogenicity,
                score=score,
                peptide=str(peptide),
                predictor_name=self.prediction_method_name,
                predictor_version=version,
                measurement_context=context,
            ),)))
        return results

    def predict_escape_potential(self, peptides: str | Iterable[str]) -> list[float]:
        """Compute in-silico mutagenesis escape potential (requires ``fast_mode=False``)."""
        if self.fast_mode or self.backend == "table":
            raise ValueError(
                "predict_escape_potential requires fast_mode=False with a "
                "docker or rscript Repitope backend")
        frame = self.predict_detailed(peptides)
        if frame.empty:
            return []
        if "EscapePotential" not in frame.columns:
            raise RuntimeError(
                "Repitope output is missing 'EscapePotential' column")
        values = []
        for peptide, raw in zip(
                frame["Peptide"].tolist(), frame["EscapePotential"].tolist()):
            val = float(raw)
            if not math.isfinite(val):
                raise RuntimeError(
                    f"Repitope returned non-finite EscapePotential for {peptide!r}: {raw!r}")
            values.append(val)
        return values

    def predict_cluster_average(self, peptides: str | Iterable[str]) -> list[float]:
        """Compute neighbor-network cluster-average immunogenicity (requires ``fast_mode=False``)."""
        if self.fast_mode or self.backend == "table":
            raise ValueError(
                "predict_cluster_average requires fast_mode=False with a "
                "docker or rscript Repitope backend")
        frame = self.predict_detailed(peptides)
        if frame.empty:
            return []
        if "ImmunogenicityScore_Cluster_Average" not in frame.columns:
            raise RuntimeError(
                "Repitope output is missing 'ImmunogenicityScore_Cluster_Average' column")
        values = []
        for peptide, raw in zip(
                frame["Peptide"].tolist(),
                frame["ImmunogenicityScore_Cluster_Average"].tolist()):
            val = float(raw)
            if not math.isfinite(val):
                raise RuntimeError(
                    "Repitope returned non-finite ImmunogenicityScore_Cluster_Average "
                    f"for {peptide!r}: {raw!r}")
            values.append(val)
        return values
