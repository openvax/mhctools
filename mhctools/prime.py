# Copyright (c) 2016. Mount Sinai School of Medicine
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

"""Wrapper for PRIME — PRedictor of Immunogenic Epitopes (Gfeller lab).

PRIME predicts CD8+ T-cell immunogenicity of class-I peptides by combining
MHC-I binding (via MixMHCpred) with a TCR-recognition propensity model. This
wrapper shells out to a user-provided PRIME install (PRIME is academic /
non-commercial licensed, so mhctools does not vendor it) and emits one
``Kind.immunogenicity`` prediction per (peptide, allele).

PRIME itself calls MixMHCpred (v3.0+ required); point at it with
``mixmhcpred_path`` if it is not on ``PATH``.

Upstream: https://github.com/GfellerLab/PRIME
Cite: Gfeller et al., Cell Systems 2023 — "Improved predictions of antigen
presentation and TCR recognition with MixMHCpred2.2 and PRIME2.0".

Like every current CD8 immunogenicity predictor, PRIME ranks better than it
generalizes to novel neoepitopes (independent benchmarks put the field near
AUC 0.5-0.65) — a prioritization aid, not ground truth.
"""

from os.path import exists, join
from pathlib import Path
import re
from subprocess import CalledProcessError, TimeoutExpired
from tempfile import mkdtemp

import pandas as pd

from ._validation import validate_timeout
from .allele_normalization import normalize_allele_name
from .artifacts import resolve_manual_executable
from .base_predictor import (
    BasePredictor,
    DEFAULT_CLASS_I_PEPTIDE_LENGTHS,
    _check_flank_inputs,
)
from .cleanup_context import CleanupFiles
from .mixmhcpred import mixmhcpred_version, resolve_mixmhcpred_path
from .mixmhcpred_runtime import resolve_runtime, runtime_environment
from .optional_backend import ModelIdentity
from .parsing import allele_score_rows
from .pred import Kind, PeptideResult
from .process_helpers import run_command

_PRIME_VERSION_RE = re.compile(r"PRIME\s*\(?v?([0-9]+(?:\.[0-9]+)+)", re.IGNORECASE)


def _prime_version_from_file(filename):
    """Extract PRIME version from leading ``#`` banner comments, if present."""
    def _scan(handle):
        for line in handle:
            stripped = line.lstrip()
            if not stripped.startswith("#"):
                break
            match = _PRIME_VERSION_RE.search(stripped)
            if match:
                return match.group(1)
        return ""

    if hasattr(filename, "read"):
        pos = filename.tell() if hasattr(filename, "tell") else None
        try:
            return _scan(filename)
        finally:
            if pos is not None and hasattr(filename, "seek"):
                filename.seek(pos)
    with open(filename, encoding="utf-8", errors="replace") as handle:
        return _scan(handle)


class PRIME(BasePredictor):
    """Wrapper for the PRIME immunogenicity predictor.

    Parameters
    ----------
    alleles : list of str
        Class-I alleles.
    default_peptide_lengths : list of int
    program_name : str, optional
        PRIME executable (name on ``PATH`` or an absolute path). If omitted,
        resolve ``PRIME_EXECUTABLE`` and then ``PRIME`` on ``PATH``, which is
        the resolution ``mhctools ls prime`` reports.
    mixmhcpred_path : str, optional
        Absolute path to the MixMHCpred executable PRIME should use, forwarded
        as PRIME's ``-mix`` option. If omitted, resolve ``MIXMHCPRED_PATH``
        or the MixMHCpred executable on ``PATH``.
    timeout : float
        Maximum seconds for one PRIME inference (default 300).
    mixmhcpred_python : str, optional
        Isolated Python interpreter for PRIME's nested MixMHCpred stages;
        overrides ``MIXMHCPRED_PYTHON``. Host dependencies are unchanged.
    """

    mhc_class = "I"
    mhc_dependence = "single_allele"

    @classmethod
    def class_kind_support(cls):
        return {
            Kind.immunogenicity: {
                "mhc_dependence": "single_allele",
                "mhc_class": "I",
            },
        }

    def __init__(
            self,
            alleles,
            default_peptide_lengths=DEFAULT_CLASS_I_PEPTIDE_LENGTHS,
            program_name=None,
            mixmhcpred_path=None,
            timeout=300,
            mixmhcpred_python=None):
        BasePredictor.__init__(
            self,
            alleles=alleles,
            default_peptide_lengths=default_peptide_lengths,
            min_peptide_length=8,
            max_peptide_length=14,
            allow_X_in_peptides=False,
            allow_lowercase_in_peptides=False)
        if not self.alleles:
            raise ValueError("PRIME requires at least one allele")
        self.program_name = (
            program_name or resolve_manual_executable("prime") or "PRIME")
        self.mixmhcpred_path = mixmhcpred_path
        self.timeout = validate_timeout(timeout)
        self._validated_mixmhcpred = None
        self.mixmhcpred_python = mixmhcpred_python
        self._mixmhcpred_runtime = None
        self._runtime_resolved = False

    @property
    def mixmhcpred_runtime(self):
        """Resolve the configured nested runtime before PRIME inference."""
        if not self._runtime_resolved:
            self._mixmhcpred_runtime = resolve_runtime(self.mixmhcpred_python)
            self._runtime_resolved = True
        return self._mixmhcpred_runtime

    @property
    def runtime_info(self):
        """Report nested MixMHCpred version and configured dependency versions."""
        executable, version = self._validate_mixmhcpred()
        runtime = self.mixmhcpred_runtime
        return dict(mixmhcpred_executable=executable, mixmhcpred_version=version,
                    host_pandas_version=pd.__version__,
                    backend=runtime.to_dict() if runtime else
                    dict(selection="inherited upstream launcher; interpreter unverified"))

    def _validate_mixmhcpred(self):
        """Resolve and require the MixMHCpred generation PRIME supports."""
        if self._validated_mixmhcpred is not None:
            return self._validated_mixmhcpred
        executable = resolve_mixmhcpred_path(self.mixmhcpred_path)
        version = mixmhcpred_version(executable)
        try:
            major = int(version.split(".", 1)[0])
        except (ValueError, IndexError):
            major = 0
        if major < 3:
            raise RuntimeError(
                "PRIME requires MixMHCpred 3.0 or newer; detected %s at %s"
                % (version or "an unknown version", executable))
        self._validated_mixmhcpred = (executable, version)
        return self._validated_mixmhcpred

    def predict(self, peptides, n_flanks=None, c_flanks=None):
        """Predict immunogenicity for a list of peptides.

        Flanks are accepted for a uniform API but ignored (PRIME does not use
        flanking context).

        Returns
        -------
        list of PeptideResult
            One entry per input peptide; each holds one
            ``Kind.immunogenicity`` prediction per allele (``score`` = PRIME
            score, higher = more immunogenic; ``percentile_rank`` = PRIME
            %Rank, lower = better).
        """
        peptide_list, _, _ = _check_flank_inputs(peptides, n_flanks, c_flanks)
        self._check_peptide_inputs(peptide_list)
        if not peptide_list:
            return []

        mixmhcpred_executable, _ = self._validate_mixmhcpred()

        # PRIME accepts HLA-A*02:01 etc.; normalize for a stable identity that
        # matches the allele strings we hand back in each Prediction.
        alleles = [normalize_allele_name(a) for a in self.alleles]
        unique_peptides = list(dict.fromkeys(peptide_list))

        temp_dir = mkdtemp(prefix="mhctools", suffix="prime")
        input_file_path = join(temp_dir, "prime_input.txt")
        output_file_path = join(temp_dir, "prime_output.txt")
        stdout_file_path = join(temp_dir, "prime_stdout.txt")
        with open(input_file_path, "w") as f:
            f.write("\n".join(unique_peptides) + "\n")

        args = [
            self.program_name,
            "-i", input_file_path,
            "-o", output_file_path,
            "-a", ",".join(alleles),
        ]
        args += ["-mix", mixmhcpred_executable]

        def _read_stdout():
            if not exists(stdout_file_path):
                return ""
            return Path(stdout_file_path).read_text(
                encoding="utf-8", errors="replace").strip()

        with CleanupFiles(
                filenames=[input_file_path, output_file_path, stdout_file_path],
                directories=[temp_dir]):
            with runtime_environment(self.mixmhcpred_runtime) as environment, open(stdout_file_path, "w") as stdout_file:
                try:
                    run_command(
                        args,
                        suppress_stderr=False,
                        redirect_stdout_file=stdout_file,
                        redirect_stderr_to_stdout=True,
                        timeout=self.timeout,
                        terminate_process_group=True,
                        env=environment)
                except TimeoutExpired as err:
                    raise RuntimeError(
                        "PRIME timed out after %s seconds" % self.timeout) from err
                except CalledProcessError as err:
                    stdout = _read_stdout()
                    detail = f"; output: {stdout[-2000:]}" if stdout else ""
                    raise RuntimeError(
                        "PRIME failed with exit code %d%s" % (err.returncode, detail)
                    ) from err
            has_output_data = False
            if exists(output_file_path):
                raw_output = Path(output_file_path).read_text(
                    encoding="utf-8", errors="replace")
                has_output_data = any(
                    line.strip() and not line.lstrip().startswith("#")
                    for line in raw_output.splitlines())
            if has_output_data:
                try:
                    preds_by_peptide = parse_prime_results(output_file_path, alleles)
                except pd.errors.EmptyDataError as err:
                    stdout = _read_stdout()
                    raise ValueError(
                        "PRIME produced empty output for alleles %s; stdout: %s"
                        % (alleles, stdout)) from err
            else:
                stdout = _read_stdout()
                raise ValueError(
                    "PRIME produced no output for alleles %s; stdout: %s"
                    % (alleles, stdout))

        missing = [
            peptide for peptide in dict.fromkeys(peptide_list)
            if peptide not in preds_by_peptide
        ]
        if missing:
            raise ValueError(
                "PRIME output missing %d requested peptide(s): %s"
                % (len(missing), ", ".join(repr(p) for p in missing[:5])))

        return [
            PeptideResult(preds=tuple(preds_by_peptide[peptide]))
            for peptide in peptide_list
        ]

    def _default_pred_kind(self):
        return Kind.immunogenicity

    def kind_support(self):
        return {
            Kind.immunogenicity: {
                "mhc_dependence": "single_allele",
                "mhc_class": "I",
            },
        }


def parse_prime_results(filename, alleles):
    """Parse a PRIME output file into ``{peptide: [Prediction, ...]}``.

    PRIME's output has a ``#``-comment header block, then columns::

        Peptide  %Rank_bestAllele  Score_bestAllele  %RankBinding_bestAllele
        BestAllele  %Rank_<A1>  Score_<A1>  %RankBinding_<A1>  %Rank_<A2> ...

    Resolve PRIME's short header names with mhcgnomes. Each requested
    identity must have one complete set of score and rank columns.

    Parameters
    ----------
    filename : str
    alleles : list of str
        The (normalized) alleles handed to PRIME, in order. Their identity is
        carried through to the returned predictions.

    Returns
    -------
    dict mapping peptide -> list of Prediction (one per allele)
    """
    alleles = list(alleles)
    version = _prime_version_from_file(filename)
    df = pd.read_csv(filename, comment="#", sep="\t")
    columns = list(df.columns)
    if "Peptide" not in columns or "BestAllele" not in columns:
        raise ValueError(
            "Unexpected PRIME output columns: %s" % columns)

    # Per-allele columns start right after the fixed best-allele block.
    base = columns.index("BestAllele") + 1
    per_allele_columns = columns[base:]
    if len(per_allele_columns) != 3 * len(alleles):
        raise ValueError(
            "PRIME returned %d per-allele columns for %d alleles (%s)"
            % (len(per_allele_columns), len(alleles), per_allele_columns))

    native_names = {}
    for column in per_allele_columns:
        if column.startswith("Score_"):
            native = column.removeprefix("Score_")
            identity = normalize_allele_name(native)
            if identity in native_names:
                raise ValueError(f"Duplicate PRIME columns for {identity}")
            native_names[identity] = native
    requested = [normalize_allele_name(a) for a in alleles]
    if len(native_names) != len(requested) or set(native_names) != set(requested):
        raise ValueError(
            f"PRIME returned alleles {list(native_names)}, expected {requested}")
    for native in native_names.values():
        if "%RankBinding_" + native not in per_allele_columns:
            raise ValueError(f"PRIME missing binding rank for {native}")
    identity = ModelIdentity(
        software_version=version,
        model_name="prime",
    )
    return allele_score_rows(
        df, [(a, native_names[key]) for a, key in zip(alleles, requested, strict=True)],
        Kind.immunogenicity, "prime",
        predictor_version=version,
        model_identity=identity)
