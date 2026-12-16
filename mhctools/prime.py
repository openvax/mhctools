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

import os
from os.path import exists, join
from subprocess import TimeoutExpired
from tempfile import mkdtemp

import pandas as pd

from .allele_normalization import normalize_allele_name
from .base_predictor import (
    BasePredictor,
    DEFAULT_CLASS_I_PEPTIDE_LENGTHS,
    _check_flank_inputs,
)
from .cleanup_context import CleanupFiles
from .mixmhcpred import mixmhcpred_version, resolve_mixmhcpred_path
from .mixmhcpred_runtime import resolve_runtime, runtime_environment
from .pred import Kind, PeptideResult, Prediction
from .process_helpers import run_command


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
        as PRIME's ``-mix`` option. If omitted, PRIME finds MixMHCpred on
        ``PATH``.
    timeout : float
        Maximum seconds for one PRIME inference (default 300).
    mixmhcpred_python : str, optional
        Isolated Python interpreter for PRIME's nested MixMHCpred stages;
        overrides ``MIXMHCPRED_PYTHON``. Host dependencies are unchanged.
    """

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
        # mhctools ls/fetch report PRIME as ready when PRIME_EXECUTABLE is
        # set, so the wrapper has to honor the same variable or the reported
        # status would not describe the executable actually run.
        self.program_name = (
            program_name or os.environ.get("PRIME_EXECUTABLE") or "PRIME")
        self.mixmhcpred_path = mixmhcpred_path
        if timeout <= 0:
            raise ValueError("timeout must be greater than zero")
        self.timeout = timeout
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

        temp_dir = mkdtemp(prefix="mhctools", suffix="prime")
        input_file_path = join(temp_dir, "prime_input.txt")
        output_file_path = join(temp_dir, "prime_output.txt")
        stdout_file_path = join(temp_dir, "prime_stdout.txt")
        with open(input_file_path, "w") as f:
            f.write("\n".join(peptide_list) + "\n")

        args = [
            self.program_name,
            "-i", input_file_path,
            "-o", output_file_path,
            "-a", ",".join(alleles),
        ]
        args += ["-mix", mixmhcpred_executable]

        with CleanupFiles(
                filenames=[input_file_path, output_file_path, stdout_file_path],
                directories=[temp_dir]):
            with runtime_environment(self.mixmhcpred_runtime) as environment, open(stdout_file_path, "w") as stdout_file:
                try:
                    run_command(
                        args,
                        suppress_stderr=False,
                        redirect_stdout_file=stdout_file,
                        timeout=self.timeout,
                        terminate_process_group=True,
                        env=environment)
                except TimeoutExpired:
                    raise RuntimeError(
                        "PRIME timed out after %s seconds" % self.timeout)
            if exists(output_file_path):
                preds_by_peptide = parse_prime_results(output_file_path, alleles)
            else:
                with open(stdout_file_path) as f:
                    stdout = f.read().strip()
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

    The per-allele column triples (``%Rank`` / ``Score`` / ``%RankBinding``)
    follow the order the alleles were passed to PRIME. PRIME rewrites allele
    names into its own short form in the column headers, so we map the triples
    to ``alleles`` **by position** rather than by header name.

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

    peptide_idx = columns.index("Peptide")
    results = {}
    for row in df.itertuples(index=False):
        peptide = row[peptide_idx]
        preds = []
        for i, allele in enumerate(alleles):
            rank = float(row[base + 3 * i])       # %Rank_<allele>
            score = float(row[base + 3 * i + 1])  # Score_<allele>
            # row[base + 3 * i + 2] is %RankBinding (MixMHCpred %Rank); we
            # surface only PRIME's own immunogenicity signal here.
            preds.append(Prediction(
                kind=Kind.immunogenicity,
                score=score,
                peptide=peptide,
                allele=allele,
                percentile_rank=rank,
                predictor_name="prime"))
        results[peptide] = preds
    return results
