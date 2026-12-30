# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0

"""Source-protein context shared by NetMHCpan and NetMHCIIpan."""

from collections import defaultdict
from copy import copy
from dataclasses import replace
from functools import cached_property
import logging
import os
from pathlib import Path
import re
import shutil
import tempfile

from ._validation import sequence_list
from .base_commandline_predictor import BaseCommandlinePredictor
from .binding_prediction import BindingPrediction
from .binding_prediction_collection import BindingPredictionCollection
from .metadata import NETMHCPAN42_PEPTIDE_ONLY, PAN_FLANK_LENGTH, pan_release
from .parsing import netmhcpan_version_from_banner, netmhciipan_version_from_banner
from .pred import Kind, PeptideResult, aligned_peptide_results
from .proforma import CANONICAL_AMINO_ACIDS

logger = logging.getLogger(__name__)


def netmhc_context(peptide: str, n_flank: str, c_flank: str) -> str:
    """Encode the two peptide boundaries for DTU's context models.

    Parameters
    ----------
    peptide : str
        Ligand in source-protein orientation, at least six residues long.
    n_flank, c_flank : str
        Upstream and downstream sequences in N-to-C order.

    Returns
    -------
    str
        Three residues on each side of each boundary, with X for missing
        positions beyond a protein terminus.
    """
    if len(peptide) < 6:
        raise ValueError("NetMHC context requires at least six peptide residues")
    for name, sequence in (("peptide", peptide), ("n_flank", n_flank), ("c_flank", c_flank)):
        if set(sequence) - CANONICAL_AMINO_ACIDS - {"X"}:
            raise ValueError(f"Invalid amino acid in NetMHC {name} {sequence!r}")
    return n_flank[-3:].rjust(3, "X") + peptide[:3] + peptide[-3:] + c_flank[:3].ljust(3, "X")


class NetMHCPanBase(BaseCommandlinePredictor):
    """Shared DTU peptide input and context handling for the two pan families."""

    flank_length = PAN_FLANK_LENGTH
    mode: str

    def __init__(self, *, extra_flags=(), **kwargs):
        flags = list(extra_flags or ())
        for flag in flags:
            if flag in ("-context", "-termAcon", "-pmhc"):
                raise ValueError(f"Cannot pass {flag} directly. Supply n_flanks and c_flanks to predict()")
        super().__init__(extra_flags=flags, **kwargs)
        _, launcher = pan_release(os.path.basename(kwargs["program_name"]))
        if launcher:
            self.predictor_version = launcher.split("-")[1]
            if self.predictor_version != type(self).predictor_version:
                self.prediction_method_name = launcher
        # An unlettered 4.2 command can still resolve to a pre-context build.
        if self.mhc_class == "I" and self.uses_flanking_sequences:
            version = netmhcpan_version_from_banner(self.supported_alleles_header) or self.predictor_version
            if version in NETMHCPAN42_PEPTIDE_ONLY:
                self.uses_flanking_sequences = False
        # Let the bundle choose writable scratch space on the execution host.
        if self.bundle_launcher:
            self.tempdir_flag = None

    @cached_property
    def bundle_launcher(self):
        """Keep the versioned link name when launching the bundle dispatcher."""
        program = shutil.which(self.program_name)
        if program and Path(program).resolve().name == "run-pan-release":
            return os.path.abspath(program)
        return None

    def _parse_output(self, parser, allele_aliases=None, **kwargs):
        # A result labeled with a patch must come from that exact patch.
        expected = self.predictor_version
        if expected[-1:].isalpha():
            read_version = (netmhcpan_version_from_banner if self.mhc_class == "I"
                            else netmhciipan_version_from_banner)
            actual = read_version(kwargs["stdout"])
            if actual != expected:
                raise ValueError(
                    f"Expected {expected} from {self.program_name}, "
                    f"got {actual or 'no version banner'}")
        return super()._parse_output(parser, allele_aliases, **kwargs)

    def run_prediction_commands(self, commands, input_filenames, **kwargs):
        """Give the bundle's native and container launchers the same relative inputs."""
        program = self.bundle_launcher
        if not program:
            super().run_prediction_commands(commands, input_filenames, **kwargs)
            return

        # The bundle mounts one read-only input directory at /work on Docker.
        # Share just this batch, never the host temp directory.
        with tempfile.TemporaryDirectory() as work:
            inputs = {path: os.path.basename(path) for path in input_filenames}
            for path, name in inputs.items():
                os.link(path, Path(work) / name)
            batch = {
                output: [program, *(inputs.get(a, a) for a in args[1:])]
                for output, args in commands.items()
            }
            env = dict(kwargs.pop("env", os.environ))
            env.pop("NETMHCII_43H_INPUT_DIR", None)
            env["NETMHC_BUNDLE_INPUT_DIR"] = work
            super().run_prediction_commands(batch, input_filenames, cwd=work, env=env, **kwargs)

    @cached_property
    def context_input_format(self) -> tuple[str, int]:
        """Native release and DTU input type for a peptide with context."""
        if self.mhc_class == "I":
            version = netmhcpan_version_from_banner(self.supported_alleles_header)
            supported, modern, corrected = r"4\.2[c-z]", "4.2c", "4.2e"
        else:
            version = netmhciipan_version_from_banner(self.supported_alleles_header)
            supported, modern, corrected = r"4\.3[a-z]", "4.3j", "4.3k"
        if not re.fullmatch(supported, version):
            raise ValueError(
                f"Unsupported context version {version or 'unknown'} for {type(self).__name__}. "
                "Expected NetMHCpan 4.2c or later in 4.2, or NetMHCIIpan 4.3 with a patch letter.")
        if version < corrected:
            logger.warning("%s %s predates DTU's context training-data correction in %s",
                           self.program_name, version, corrected)
        return version, 1 if version < modern else 2

    def predict_subsequences(self, sequence_dict, peptide_lengths=None):
        """Use the same source windows for the legacy single-measurement CLI."""
        if not self.uses_flanking_sequences:
            return super().predict_subsequences(sequence_dict, peptide_lengths)
        windows = self.predict_proteins(sequence_dict, peptide_lengths)
        kind = Kind.pMHC_affinity if self.mode == "binding_affinity" else Kind.pMHC_presentation
        return BindingPredictionCollection(
            BindingPrediction.from_pred(pred) for results in windows.values()
            for result in results for pred in result.filter(kind=kind))

    def predict_proteins_with_references(self, sequence_dict, peptide_lengths, reference_peptides):
        """Standalone references use a different model from native protein windows."""
        if not self.uses_flanking_sequences:
            return super().predict_proteins_with_references(
                sequence_dict, peptide_lengths, reference_peptides)
        windows, _ = super().predict_proteins_with_references(sequence_dict, peptide_lengths, ())
        refs = list(dict.fromkeys(sequence_list(reference_peptides)))
        if not refs:
            return windows, {}
        results = aligned_peptide_results(refs, self.predict(refs))
        return windows, dict(zip(refs, results, strict=True))

    def predict_with_flanks(self, peptides, n_flanks, c_flanks):
        """Score distinct peptide/context pairs and restore all original occurrences.

        Parameters
        ----------
        peptides : iterable of str
            Peptides in source-protein orientation.
        n_flanks, c_flanks : iterable of str or None
            One flank per peptide. A missing side is padded with X. Omit
            both arguments to predict() to use the peptide-only model.

        Returns
        -------
        list of PeptideResult
            Predictions in request order with the supplied flanks and model version.
        """
        if not self.uses_flanking_sequences or (n_flanks is None and c_flanks is None):
            return super().predict_with_flanks(peptides, n_flanks, c_flanks)
        self._require_alleles()
        peptides, nf, cf = self._check_flank_inputs(peptides, n_flanks, c_flanks)
        self._check_peptide_inputs(peptides)
        if not peptides:
            return []
        conflicts = {
            "-p", "-inptype", "-neo", "-pathogen", "-mode", "-syn", "-f",
            "-s", "-u", "-filter", "-t",
        }
        for flag in self.extra_flags:
            if flag in conflicts:
                raise ValueError(f"{flag} is incompatible with NetMHC context encoding")

        requests = []
        for peptide, n, c in zip(
                peptides, nf or [""] * len(peptides), cf or [""] * len(peptides), strict=True):
            n, c = n.strip().upper(), c.strip().upper()
            requests.append(((peptide, netmhc_context(peptide, n, c)), n, c))
        inputs = list(dict.fromkeys(key for key, _, _ in requests))
        # Before 4.3j class II requires a numeric target before the context.
        # -1 is an unused placeholder in the experimental-binding column.
        version, input_type = self.context_input_format
        separator = " -1 " if input_type == 1 else " "
        view = copy(self)
        view.peptide_mode_flags = ["-inptype", str(input_type), "-context"]
        commands, files, dirs = view._build_peptide_commands(
            [peptide for peptide, _ in inputs], self.alleles,
            input_rows=[separator.join(key) for key in inputs])
        # The first files are the peptide chunks. Every -f command (including
        # custom MHC inputs) has a separate one-based Pos counter per chunk.
        size = self.max_peptides_per_file or len(inputs)
        starts = {path: i * size for i, path in enumerate(files)}

        def parse_context(stdout, output):
            if not re.search(r"(?im)^#\s*Prediction Mode:.*\bwith context\s*$", stdout):
                raise ValueError(f"{self.program_name} did not report prediction with context")
            predictions = self._parse_output(
                self.parse_to_preds_fn, allele_aliases=output.allele_aliases, stdout=stdout,
                sequence_key_mapping=defaultdict(lambda: "seq"),
                predictor_name=self._canonical_predictor_name())
            start = starts[commands[output][-1]]
            for pred in predictions:
                if pred.software_version != version:
                    raise ValueError(f"Expected {version} from {self.program_name}, got {pred.software_version!r}")
                index = start + pred.offset
                if (not 0 <= pred.offset < size or index >= len(inputs)
                        or pred.peptide != inputs[index][0]):
                    raise ValueError(f"Unexpected NetMHC context row {pred.offset + 1} for {pred.peptide}")
                yield replace(pred, offset=index, model_name=pred.model_name + "_context")

        predictions = self._run_commands_and_parse_with_files(commands, files, dirs, parse_context)
        restored = self._restore_requested_identities(predictions, self.alleles, self._allele_cli_names)
        by_input = defaultdict(dict)
        for pred in self._apply_rank_calibrator(restored):
            group = by_input[inputs[pred.offset]]
            key = pred.allele, pred.kind
            if key in group:
                raise ValueError(f"Duplicate NetMHC context prediction for row {pred.offset + 1}, {key}")
            group[key] = pred
        expected = {(allele, kind) for allele in self.alleles for kind in self.kind_support()}
        results = []
        for index, (key, n, c) in enumerate(requests):
            group = by_input[key]
            if group.keys() != expected:
                raise ValueError(f"Missing or unexpected NetMHC context predictions for row {index + 1}")
            results.append(PeptideResult(preds=tuple(
                replace(pred, offset=index, n_flank=n, c_flank=c) for pred in group.values())))
        return results
