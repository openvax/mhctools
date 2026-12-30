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
from itertools import islice
import logging
from math import ceil
from numbers import Integral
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
from .parsing import netmhcpan_version_from_banner, netmhciipan_version_from_banner, parse_pan_columns
from .pred import Kind, PeptideResult, aligned_peptide_results
from .proforma import CANONICAL_AMINO_ACIDS

logger = logging.getLogger(__name__)
AMBIGUOUS_FLANKS = str.maketrans("UBZJO", "XXXXX")


def netmhc_context(
        peptide: str, n_flank: str, c_flank: str, *, alanine_pad_flanks: bool = True) -> str:
    """Encode the two peptide boundaries for DTU's context models.

    Parameters
    ----------
    peptide : str
        Ligand in source-protein orientation, at least six residues long.
    n_flank, c_flank : str
        Upstream and downstream sequences in N-to-C order. A stop ends
        the source sequence. Rare and ambiguous flank residues become X.
    alanine_pad_flanks : bool, default True
        Fill missing outer positions with A, as in DTU FASTA -termAcon.
        Set False for X padding. Supplied X residues stay X in both modes.

    Returns
    -------
    str
        Three residues on each side of each peptide boundary.
    """
    if not isinstance(alanine_pad_flanks, bool):
        raise TypeError("alanine_pad_flanks must be a bool")
    if len(peptide) < 6:
        raise ValueError("NetMHC context requires at least six peptide residues")
    width = PAN_FLANK_LENGTH
    n_flank = n_flank[-width:].rpartition("*")[2].translate(AMBIGUOUS_FLANKS)
    c_flank = c_flank[:width].partition("*")[0].translate(AMBIGUOUS_FLANKS)
    for name, sequence in (("peptide", peptide), ("n_flank", n_flank), ("c_flank", c_flank)):
        if set(sequence) - CANONICAL_AMINO_ACIDS - {"X"}:
            raise ValueError(f"Invalid amino acid in NetMHC {name} {sequence!r}")
    pad = "A" if alanine_pad_flanks else "X"
    return n_flank.rjust(width, pad) + peptide[:3] + peptide[-3:] + c_flank.ljust(width, pad)


class NetMHCPanBase(BaseCommandlinePredictor):
    """Shared DTU peptide input and context handling for the two pan families."""

    flank_length = PAN_FLANK_LENGTH
    skip_window_residues = frozenset("UBZJOX*")
    use_flanks = True
    alanine_pad_flanks = False
    mode: str

    def __init__(self, *, extra_flags=(), **kwargs):
        if not isinstance(self.use_flanks, bool):
            raise TypeError("use_flanks must be a bool")
        if not isinstance(self.alanine_pad_flanks, bool):
            raise TypeError("alanine_pad_flanks must be a bool")
        flags = list(extra_flags or ())
        for flag in flags:
            if flag == "-termAcon":
                raise ValueError("Use alanine_pad_flanks=True for explicit context. -termAcon is for FASTA.")
            if flag in ("-context", "-pmhc"):
                raise ValueError(f"Cannot pass {flag} directly. Supply n_flanks and c_flanks to predict()")
        super().__init__(extra_flags=flags, **kwargs)
        _, launcher = pan_release(os.path.basename(kwargs["program_name"]))
        if launcher:
            self.predictor_version = launcher.split("-")[1]
            if self.predictor_version != type(self).predictor_version:
                self.prediction_method_name = launcher
        # Generic vendor executables do not include a patch in their name.
        # Keep explicit pins intact so a mismatched output still fails.
        if self.predictor_version in ("4.2", "4.3"):
            read_version = (netmhcpan_version_from_banner if self.mhc_class == "I"
                            else netmhciipan_version_from_banner)
            detected = read_version(self.supported_alleles_header)
            if detected[:-1] == self.predictor_version and detected[-1:].isalpha():
                self.predictor_version = detected
        if not self.use_flanks or self.predictor_version in NETMHCPAN42_PEPTIDE_ONLY:
            self.uses_flanking_sequences = False
            self.alanine_pad_flanks = False
        if not self.use_flanks or (self.uses_flanking_sequences and not self.alanine_pad_flanks):
            name = getattr(self, "prediction_method_name", type(self).__name__)
            self.prediction_method_name = name + ("_no_flank" if not self.use_flanks else "_pad_x")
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

    def _context_requests(self, peptides, nf, cf):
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
            context = netmhc_context(peptide, n, c, alanine_pad_flanks=self.alanine_pad_flanks)
            requests.append(((peptide, context), n, c))
        return requests

    def context_model_name(self, n_flank, c_flank):
        """Label padding on the original row, even when encoded inputs coincide."""
        model = "netmhcpan_context" if self.mhc_class == "I" else "netmhciipan_context"
        width = PAN_FLANK_LENGTH
        if (len(n_flank) < width or len(c_flank) < width
                or "*" in n_flank[-width:] or "*" in c_flank[:width]):
            return model + ("_pad_a" if self.alanine_pad_flanks else "_pad_x")
        return model

    def _pan_commands(self, inputs, *, context, workers=None):
        view = copy(self)
        if workers is not None and self.mhc_class == "II":
            # The class II wrapper has no allele grouping option. Batch
            # native alleles for streaming as in the class I auto planner.
            view.max_alleles_per_command = "auto"
        if workers and workers > 1:
            # Split peptides first so each worker can batch the same alleles.
            per_worker = max(256, ceil(len(inputs) / workers))
            view.max_peptides_per_file = min(self.max_peptides_per_file or len(inputs), per_worker)
        rows = None
        if context:
            # Before 4.3j class II requires a numeric target before context.
            _, input_type = self.context_input_format
            separator = " -1 " if input_type == 1 else " "
            view.peptide_mode_flags = ["-inptype", str(input_type), "-context"]
            rows = [separator.join(key) for key in inputs]
        commands, files, dirs = view._build_peptide_commands(
            [peptide for peptide, _ in inputs], self.alleles, input_rows=rows)
        # Input files precede auxiliary files. Pos restarts at one in each.
        size = view.max_peptides_per_file or len(inputs)
        starts = {path: i * size for i, path in enumerate(files)}
        return commands, files, dirs, starts, size

    def predict_with_flanks(self, peptides, n_flanks, c_flanks):
        """Score distinct peptide/context pairs and restore all original occurrences.

        Parameters
        ----------
        peptides : iterable of str
            Peptides in source-protein orientation.
        n_flanks, c_flanks : iterable of str or None
            One flank per peptide. Short sides are padded with A by default. Omit
            both arguments to predict() to use the peptide-only model.

        Returns
        -------
        list of PeptideResult
            Predictions in request order with the supplied flanks and model version.
        """
        if not self.use_flanks:
            peptides, _, _ = self._check_flank_inputs(peptides, n_flanks, c_flanks)
            return self.predict(peptides)
        if not self.uses_flanking_sequences or (n_flanks is None and c_flanks is None):
            return super().predict_with_flanks(peptides, n_flanks, c_flanks)
        self._require_alleles()
        peptides, nf, cf = self._check_flank_inputs(peptides, n_flanks, c_flanks)
        self._check_peptide_inputs(peptides)
        if not peptides:
            return []
        requests = self._context_requests(peptides, nf, cf)
        inputs = list(dict.fromkeys(key for key, _, _ in requests))
        version, _ = self.context_input_format
        commands, files, dirs, starts, size = self._pan_commands(inputs, context=True)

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
                yield replace(pred, offset=index)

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
            model_name = self.context_model_name(n, c)
            results.append(PeptideResult(preds=tuple(
                replace(pred, offset=index, n_flank=n, c_flank=c, model_name=model_name)
                for pred in group.values())))
        return results

    def iter_predict_dataframe(self, peptides, *, n_flanks=None, c_flanks=None, chunk_size=10_000):
        """Yield native scores in bounded batches, one row per input and allele.

        Parameters
        ----------
        peptides : iterable of str
            Peptide sequences, consumed once in input order.
        n_flanks, c_flanks : iterable of str, optional
            One flank per peptide on each supplied side. Omit both or set
            use_flanks=False on the predictor for peptide-only scoring.
        chunk_size : int
            Maximum input occurrences per batch, before expanding alleles.

        Yields
        ------
        pandas.DataFrame
            Wide rows ordered by global zero-based input_index then requested
            allele. Includes peptide, allele, predictor and model provenance,
            presentation and presentation_percentile_rank. With -BA also
            includes native_ba_score, affinity_percentile_rank and affinity
            in nM. Missing native ranks are NaN unless calibrated.
        """
        if isinstance(chunk_size, bool) or not isinstance(chunk_size, Integral) or chunk_size < 1:
            raise ValueError("chunk_size must be a positive integer")
        if type(self).predictor_version not in ("4.2", "4.3"):
            raise ValueError("Columnar scoring requires NetMHCpan 4.2 or NetMHCIIpan 4.3")
        self._require_alleles()
        context = self.use_flanks and (n_flanks is not None or c_flanks is not None)
        if context and not self.uses_flanking_sequences:
            raise ValueError(f"{self.program_name} does not support flanking sequences")
        streams = [None if values is None else iter([values] if isinstance(values, str) else values)
                   for values in (peptides, n_flanks, c_flanks)]
        start = 0
        while True:
            batch, nf, cf = self._check_flank_inputs(*(
                None if stream is None else list(islice(stream, int(chunk_size))) for stream in streams))
            if not batch:
                return
            self._check_peptide_inputs(batch)
            requests = (self._context_requests(batch, nf, cf) if context else
                        [((p, ""), "", "") for p in batch])
            yield self._pan_dataframe(requests, start, context)
            start += len(batch)

    def _pan_dataframe(self, requests, start, context):
        import numpy as np
        import pandas as pd

        indices = {}
        positions = [indices.setdefault(key, len(indices)) for key, _, _ in requests]
        inputs = list(indices)
        peptides = [key[0] for key in inputs]
        alleles = list(self.alleles)
        requested = self.requested_allele_identities(alleles, self._allele_cli_names)
        columns = {a: j for j, a in enumerate(alleles)}
        allele_indices = {k: [columns[a] for a in group] for k, group in requested.items()}
        names = ["presentation", "presentation_percentile_rank"]
        if Kind.pMHC_affinity in self.kind_support():
            names.extend(["native_ba_score", "affinity_percentile_rank", "affinity"])
        scores = np.empty((len(inputs), len(alleles), len(names)), dtype=np.float64)
        seen = np.zeros(scores.shape[:2], dtype=bool)
        workers, _ = self._resolve_worker_plan()
        commands, files, dirs, starts, size = self._pan_commands(inputs, context=context, workers=workers)

        def parse_chunk(stdout, output):
            reported = re.search(r"(?im)^#\s*Prediction Mode:.*\bwith context\s*$", stdout)
            if bool(reported) != context:
                mode = "with context" if context else "without context"
                raise ValueError(f"{self.program_name} did not report prediction {mode}")
            offset = starts[commands[output][-1]]
            rows = slice(offset, offset + size)
            version = self._parse_output(
                parse_pan_columns, allele_aliases=output.allele_aliases, stdout=stdout,
                peptides=peptides[rows], allele_indices=allele_indices,
                scores=scores[rows], seen=seen[rows], mhc_class=self.mhc_class)
            return [version]

        versions = self._run_commands_and_parse_with_files(commands, files, dirs, parse_chunk)
        if len(set(versions)) != 1 or not versions[0]:
            raise ValueError("Missing or inconsistent NetMHC version banners")
        if not seen.all():
            i, j = np.argwhere(~seen)[0]
            raise ValueError(f"Missing NetMHC prediction for {peptides[i]} and {alleles[j]}")
        if self.rank_calibrator is not None:
            for i, j in np.argwhere(np.isnan(scores[:, :, 1])):
                scores[i, j, 1] = self.rank_calibrator.percentile_rank(
                    scores[i, j, 0], alleles[j], mhc_class=self.mhc_class)

        count = len(alleles)
        data = {
            "input_index": np.repeat(np.arange(start, start + len(requests)), count),
            "peptide": np.repeat([key[0] for key, _, _ in requests], count),
            "allele": np.tile(alleles, len(requests)),
            "predictor_name": self._canonical_predictor_name(),
            "predictor_version": versions[0],
            "software_version": versions[0],
            "model_name": "netmhcpan" if self.mhc_class == "I" else "netmhciipan",
        }
        if context:
            data["model_name"] = np.repeat([self.context_model_name(n, c) for _, n, c in requests], count)
            data["n_flank"] = np.repeat([n for _, n, _ in requests], count)
            data["c_flank"] = np.repeat([c for _, _, c in requests], count)
        data.update(zip(names, scores[positions].reshape(-1, len(names)).T, strict=True))
        return pd.DataFrame(data)
