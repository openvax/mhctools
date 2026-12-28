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

"""Wrapper for MixMHC2pred — pan-allele MHC class-II presentation (Gfeller lab).

MixMHC2pred predicts MHC class-II ligands / eluted-ligand likelihood. This
wrapper shells out to a user-provided MixMHC2pred install (it is academic /
non-commercial licensed, so mhctools does not vendor it) and emits one
``Kind.pMHC_presentation`` prediction per (peptide, allele), with ``score`` =
MixMHC2pred's raw presentation score (higher = better) and ``percentile_rank``
= its %Rank (lower = better).

Class-II alleles use MixMHC2pred's own nomenclature (``HLA-`` dropped, ``_``
separators, paired α/β chains joined by ``__``): e.g. ``DRB1_15_01``,
``DQA1_01_02__DQB1_06_02``. :func:`to_mixmhc2pred_allele` maps the usual
spellings (``HLA-DRB1*15:01``, the mhcgnomes-canonical
``HLA-DRA*01:01/DRB1*15:01``, or the native ``DRB1_15_01``) onto that form.

Upstream: https://github.com/GfellerLab/MixMHC2pred
Cite: Racle et al., *Nat. Biotechnol.* 2019; Racle et al., bioRxiv 2022.
"""

from os.path import exists, join
from pathlib import Path
import re
from subprocess import CalledProcessError, TimeoutExpired
from tempfile import TemporaryDirectory

import pandas as pd

from ._validation import split_allele_inputs, validate_timeout
from .artifacts import resolve_manual_executable
from .base_predictor import BasePredictor, _check_flank_inputs
from .allele_normalization import parse_allele
from mhcgnomes import Pair
from .optional_backend import ModelIdentity
from .parsing import allele_score_rows
from .pred import Kind, PeptideResult
from .process_helpers import run_command

_MIXMHC2PRED_VERSION_RE = re.compile(
    r"MixMHC2pred\s*\(?v?([0-9]+(?:\.[0-9]+)+)", re.IGNORECASE)


def _mixmhc2pred_version_from_file(filename):
    """Extract MixMHC2pred version from leading ``#`` banner comments, if present."""
    def _scan(handle):
        for line in handle:
            stripped = line.lstrip()
            if not stripped.startswith("#"):
                break
            match = _MIXMHC2PRED_VERSION_RE.search(stripped)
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


def to_mixmhc2pred_allele(allele):
    """Format a validated human class-II identity for MixMHC2pred.

    Native ``DRB1_15_01`` and ``DQA1_01_02__DQB1_06_02`` input spellings
    are also accepted. DRA is implicit in the tool; canonical identities
    retain an explicit pair supplied by the caller.
    """
    parsed = parse_allele(allele.replace("__", "/"))
    if not parsed.is_class2 or parsed.species_prefix != "HLA":
        raise ValueError("MixMHC2pred requires human class-II alleles")
    chains = (parsed.alpha, parsed.beta) if isinstance(parsed, Pair) else (parsed,)
    if isinstance(parsed, Pair) and parsed.alpha.gene_name == "DRA":
        chains = (parsed.beta,)
    if len(chains) == 1 and not chains[0].gene_name.startswith("DRB"):
        raise ValueError("MixMHC2pred requires an explicit alpha/beta pair for DP/DQ")
    return "__".join(
        chain.gene_name + "_" + "_".join(chain.allele_fields)
        + "".join(chain.annotations) for chain in chains)


class MixMHC2pred(BasePredictor):
    """Wrapper for the MixMHC2pred class-II presentation predictor.

    Parameters
    ----------
    alleles : list of str
        Class-II alleles (any spelling :func:`to_mixmhc2pred_allele` accepts).
    default_peptide_lengths : list of int
    program_name : str, optional
        MixMHC2pred executable (name on ``PATH`` or an absolute path — use
        ``MixMHC2pred_unix`` on Linux, ``MixMHC2pred`` on macOS). The allele
        definition folder (``PWMdef``) is resolved relative to the executable.
        If omitted, resolve ``MIXMHC2PRED_EXECUTABLE``, then ``MixMHC2pred``
        and ``MixMHC2pred_unix`` on ``PATH``, which is the resolution
        ``mhctools ls mixmhc2pred`` reports.
    """

    mhc_class = "II"
    mhc_dependence = "single_allele"

    @classmethod
    def class_kind_support(cls):
        return {
            Kind.pMHC_presentation: {
                "mhc_dependence": "single_allele",
                "mhc_class": "II",
            },
        }

    def __init__(
            self,
            alleles,
            default_peptide_lengths=(15,),
            program_name=None,
            timeout=None):
        alleles = split_allele_inputs(alleles)
        if not alleles:
            raise ValueError("MixMHC2pred requires at least one allele")
        canonical = []
        for allele in alleles:
            # Validate human class-II compatibility upfront rather than failing
            # later inside predict().
            to_mixmhc2pred_allele(allele)
            canonical.append(parse_allele(allele.replace("__", "/")).to_string())
        BasePredictor.__init__(
            self,
            alleles=canonical,
            default_peptide_lengths=default_peptide_lengths,
            min_peptide_length=9,
            max_peptide_length=25,
            allow_X_in_peptides=False,
            allow_lowercase_in_peptides=False)
        self.program_name = (
            program_name or resolve_manual_executable("mixmhc2pred") or "MixMHC2pred")
        self.timeout = validate_timeout(timeout, allow_none=True)

    def predict(self, peptides, n_flanks=None, c_flanks=None):
        """Predict class-II presentation for a list of peptides.

        Flanks are accepted for a uniform API but ignored (this wrapper runs
        MixMHC2pred in ``--no_context`` mode).

        Returns
        -------
        list of PeptideResult
            One entry per input peptide; each holds one
            ``Kind.pMHC_presentation`` prediction per allele.
        """
        peptide_list, _, _ = _check_flank_inputs(peptides, n_flanks, c_flanks)
        self._check_peptide_inputs(peptide_list)
        if not peptide_list:
            return []

        alleles = list(self.alleles)
        cli_names = [to_mixmhc2pred_allele(a) for a in alleles]
        unique_cli_names = list(dict.fromkeys(cli_names))
        unique_peptides = list(dict.fromkeys(peptide_list))

        with TemporaryDirectory(prefix="mhctools", suffix="mixmhc2pred") as temp_dir:
            input_file_path = join(temp_dir, "mixmhc2pred_input.txt")
            output_file_path = join(temp_dir, "mixmhc2pred_output.txt")
            with open(input_file_path, "w") as f:
                f.write("\n".join(unique_peptides) + "\n")

            args = [
                self.program_name,
                "-i", input_file_path,
                "-o", output_file_path,
                "-a", *unique_cli_names,
                "--no_context",
                "--extra_out",
            ]

            stdout_file_name = join(temp_dir, "stdout.txt")

            def _read_stdout():
                if not exists(stdout_file_name):
                    return ""
                return Path(stdout_file_name).read_text(
                    encoding="utf-8", errors="replace").strip()

            with open(stdout_file_name, "w") as stdout_file:
                try:
                    run_command(
                        args,
                        suppress_stderr=False,
                        redirect_stdout_file=stdout_file,
                        redirect_stderr_to_stdout=True,
                        timeout=self.timeout,
                        terminate_process_group=True)
                except TimeoutExpired as err:
                    raise RuntimeError(
                        "MixMHC2pred timed out after %s seconds" % self.timeout
                    ) from err
                except CalledProcessError as err:
                    stdout = _read_stdout()
                    detail = f"; output: {stdout[-2000:]}" if stdout else ""
                    raise RuntimeError(
                        "MixMHC2pred failed with exit code %d%s"
                        % (err.returncode, detail)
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
                    preds_by_peptide = parse_mixmhc2pred_results(
                        output_file_path, alleles, cli_names)
                except pd.errors.EmptyDataError as err:
                    stdout = _read_stdout()
                    raise ValueError(
                        "MixMHC2pred produced empty output for alleles %s; stdout: %s"
                        % (unique_cli_names, stdout)) from err
            else:
                stdout = _read_stdout()
                raise ValueError(
                    "MixMHC2pred produced no output for alleles %s; stdout: %s"
                    % (unique_cli_names, stdout))

        missing = [
            peptide for peptide in dict.fromkeys(peptide_list)
            if peptide not in preds_by_peptide
        ]
        if missing:
            raise ValueError(
                "MixMHC2pred output missing %d requested peptide(s): %s"
                % (len(missing), ", ".join(repr(p) for p in missing[:5])))

        return [
            PeptideResult(preds=tuple(preds_by_peptide[peptide]))
            for peptide in peptide_list
        ]

    def _default_pred_kind(self):
        return Kind.pMHC_presentation

    def kind_support(self):
        return {
            Kind.pMHC_presentation: {
                "mhc_dependence": "single_allele",
                "mhc_class": "II",
            },
        }


def parse_mixmhc2pred_results(filename, alleles, cli_names):
    """Parse a MixMHC2pred (``--extra_out``) output into ``{peptide: [preds]}``.

    MixMHC2pred's output has a ``#``-comment header, then columns including,
    per allele ``M`` (its MixMHC2pred name), ``%Rank_M`` and ``Score_M``. We
    look those up by name and attach the caller's original allele identity.

    Parameters
    ----------
    filename : str
    alleles : list of str
        The original allele identities (carried through to the predictions).
    cli_names : list of str
        The MixMHC2pred names passed for each allele, in the same order — the
        column-header suffixes to read.

    Returns
    -------
    dict mapping peptide -> list of Prediction (one per allele)
    """
    alleles = list(alleles)
    cli_names = list(cli_names)
    version = _mixmhc2pred_version_from_file(filename)
    df = pd.read_csv(filename, comment="#", sep="\t")
    if "Peptide" not in df.columns:
        raise ValueError("Unexpected MixMHC2pred output columns: %s"
                         % list(df.columns))
    if len(alleles) != len(cli_names):
        raise ValueError("MixMHC2pred requires one column name per requested allele")
    identity = ModelIdentity(
        software_version=version,
        model_name="mixmhc2pred",
    )
    return allele_score_rows(
        df, zip(alleles, cli_names, strict=True), Kind.pMHC_presentation, "mixmhc2pred",
        predictor_version=version,
        model_identity=identity)
