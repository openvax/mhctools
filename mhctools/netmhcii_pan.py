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

"""Wrappers and version auto-detector for NetMHCIIpan class II predictors."""

from functools import partial
import logging
import subprocess

from ._validation import validate_timeout
from .allele_formats import format_allele, netmhciipan_allele_name

from .netmhc_pan_base import NetMHCPanBase
from .mhcseqs_alleles import resolve_netmhciipan_allele
from .parsing import (
    parse_netmhciipan43_stdout,
    parse_netmhciipan4_stdout,
    parse_netmhciipan_stdout,
    parse_netmhciipan_to_preds,
)
from .pred import Kind

logger = logging.getLogger(__name__)


class NetMHCIIpanBase(NetMHCPanBase):
    """Shared base class for NetMHCIIpan 3.x and 4.x class II predictors.

    Handles class II allele formatting and common NetMHCIIpan command-line
    flag configuration.

    Parameters
    ----------
    alleles : iterable of str
        MHC class II alleles or alpha/beta pairs to predict for.
    parse_output_fn : callable
        Parser converting NetMHCIIpan stdout into predictions.
    default_peptide_lengths : iterable of int, optional
        Default peptide lengths used when scanning protein sequences.
    program_name : str, optional
        NetMHCIIpan executable name or path.
    process_limit : int, optional
        Maximum number of concurrent NetMHCIIpan processes.
    extra_flags : iterable of str, optional
        Additional command-line flags forwarded to NetMHCIIpan.
    """

    mhc_class = "II"

    def __init__(
            self,
            alleles,
            parse_output_fn,
            default_peptide_lengths=(15, 16, 17, 18, 19, 20),
            program_name="netMHCIIpan",
            process_limit=-1,
            extra_flags=(),
            parse_to_preds_fn=None,
            num_workers=None,
            rank_calibrator=None):
        super().__init__(
            program_name=program_name,
            alleles=alleles,
            default_peptide_lengths=default_peptide_lengths,
            parse_output_fn=parse_output_fn,
            parse_to_preds_fn=parse_to_preds_fn,
            supported_alleles_flag="-list",
            input_file_flag="-f",
            allele_flag="-a",
            peptide_mode_flags=["-inptype", "1"],
            length_flag="-length",
            tempdir_flag="-tdir",
            process_limit=process_limit,
            num_workers=num_workers,
            extra_flags=extra_flags,
            min_peptide_length=9,
            rank_calibrator=rank_calibrator)

    def prepare_allele_name(self, allele_name):
        """
        netMHCIIpan has some unique requirements for allele formats,
        expecting the following forms:
         - DRB1_0101 (for non-alpha/beta pairs)
         - HLA-DQA10501-DQB10636 (for alpha and beta pairs)

        Other than human class II alleles, the only other alleles that
        netMHCIIpan accepts are the following mouse alleles:
         - H-2-IAb
         - H-2-IAd
        """
        return format_allele(allele_name, netmhciipan_allele_name)


class NetMHCIIpan3(NetMHCIIpanBase):
    """
    Wrapper for NetMHCIIpan version 3.
    """
    predictor_version = "3.0"

    def __init__(
            self,
            alleles=None,
            default_peptide_lengths=(15, 16, 17, 18, 19, 20),
            program_name="netMHCIIpan-3.0",
            process_limit=-1,
            extra_flags=(),
            num_workers=None,
            rank_calibrator=None):
        NetMHCIIpanBase.__init__(
            self,
            alleles=alleles,
            parse_output_fn=parse_netmhciipan_stdout,
            parse_to_preds_fn=partial(parse_netmhciipan_to_preds, mode="binding_affinity"),
            default_peptide_lengths=default_peptide_lengths,
            program_name=program_name,
            process_limit=process_limit,
            extra_flags=extra_flags,
            num_workers=num_workers,
            rank_calibrator=rank_calibrator)


class NetMHCIIpan4(NetMHCIIpanBase):
    """
    Wrapper for NetMHCIIpan 4.0 supporting elution-only and EL+BA modes.

    In ``mode="elution_score"`` (default), ``-BA`` is omitted so NetMHCIIpan
    evaluates eluted-ligand presentation only. In ``mode="binding_affinity"``
    (or :class:`NetMHCIIpan4_BA`), ``-BA`` is passed and :meth:`predict` emits
    both ``Kind.pMHC_affinity`` and ``Kind.pMHC_presentation`` in one run.
    """
    predictor_version = "4.0"
    supports_mhcseqs_fallback = True
    _mhcseqs_uses_allname = False
    _mhcseqs_tool = "netmhciipan"

    def _resolve_mhcseqs_allele(self, allele: str):
        return resolve_netmhciipan_allele(allele)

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
            alleles=None,
            default_peptide_lengths=(15, 16, 17, 18, 19, 20),
            program_name="netMHCIIpan-4.0",
            process_limit=-1,
            mode="elution_score",
            extra_flags=(),
            num_workers=None,
            rank_calibrator=None):

        if mode not in ('binding_affinity', 'elution_score'):
            raise ValueError("Unsupported mode", mode)
        self.mode = mode
        caller_flags = list(extra_flags or ())
        flags = ["-BA"] if mode == "binding_affinity" and "-BA" not in caller_flags else []

        NetMHCIIpanBase.__init__(
            self,
            alleles=alleles,
            program_name=program_name,
            process_limit=process_limit,
            parse_output_fn=partial(parse_netmhciipan4_stdout, mode=mode),
            parse_to_preds_fn=partial(parse_netmhciipan_to_preds, mode=mode),
            default_peptide_lengths=default_peptide_lengths,
            extra_flags=flags + caller_flags,
            num_workers=num_workers,
            rank_calibrator=rank_calibrator)

    def _default_pred_kind(self):
        if self.mode == "binding_affinity":
            return Kind.pMHC_affinity
        return Kind.pMHC_presentation

    def kind_support(self):
        includes_ba = (
            self.mode == "binding_affinity"
            or "-BA" in getattr(self, "extra_flags", ())
        )
        kinds = (
            (Kind.pMHC_affinity, Kind.pMHC_presentation)
            if includes_ba
            else (Kind.pMHC_presentation,)
        )
        return {
            kind: {
                "mhc_dependence": "single_allele",
                "mhc_class": "II",
            }
            for kind in kinds
        }


class NetMHCIIpan4_EL(NetMHCIIpan4):
    """
    Wrapper for NetMHCIIpan4 when the preferred mode is elution score
    """
    def __init__(
            self,
            alleles=None,
            default_peptide_lengths=(15, 16, 17, 18, 19, 20),
            program_name="netMHCIIpan-4.0",
            process_limit=-1,
            extra_flags=(),
            num_workers=None,
            rank_calibrator=None):
        NetMHCIIpan4.__init__(
            self,
            alleles=alleles,
            default_peptide_lengths=default_peptide_lengths,
            program_name=program_name,
            process_limit=process_limit,
            mode="elution_score",
            extra_flags=extra_flags,
            num_workers=num_workers,
            rank_calibrator=rank_calibrator)


class NetMHCIIpan4_BA(NetMHCIIpan4):
    """
    Wrapper for NetMHCIIpan4 when the preferred mode is binding affinity
    """

    @classmethod
    def class_kind_support(cls):
        return {
            Kind.pMHC_affinity: {
                "mhc_dependence": "single_allele",
                "mhc_class": "II",
            },
            Kind.pMHC_presentation: {
                "mhc_dependence": "single_allele",
                "mhc_class": "II",
            },
        }

    def __init__(
            self,
            alleles=None,
            default_peptide_lengths=(15, 16, 17, 18, 19, 20),
            program_name="netMHCIIpan-4.0",
            process_limit=-1,
            extra_flags=(),
            num_workers=None,
            rank_calibrator=None):
        NetMHCIIpan4.__init__(
            self,
            alleles=alleles,
            default_peptide_lengths=default_peptide_lengths,
            program_name=program_name,
            process_limit=process_limit,
            mode="binding_affinity",
            extra_flags=extra_flags,
            num_workers=num_workers,
            rank_calibrator=rank_calibrator)


def NetMHCIIpan(
        alleles=None,
        process_limit=-1,
        program_name="netMHCIIpan",
        default_peptide_lengths=(15, 16, 17, 18, 19, 20),
        extra_flags=(),
        mode=None,
        timeout=10,
        num_workers=None,
        rank_calibrator=None,
        *, use_flanks=True, alanine_pad_flanks=True):
    """
    This function wraps NetMHCIIpan4 and NetMHCIIpan3 to automatically detect which class to use.
    """
    if mode is not None and mode not in ("binding_affinity", "elution_score"):
        raise ValueError("Unsupported mode", mode)
    timeout = validate_timeout(timeout)
    from .dtu import predictor_command
    program_name = predictor_command(program_name)
    try:
        completed = subprocess.run(
            [program_name, "-h"],
            capture_output=True,
            timeout=timeout,
        )
    except subprocess.TimeoutExpired as exc:
        raise RuntimeError(
            "Probing %s -h timed out after %s seconds" % (program_name, timeout)
        ) from exc
    if completed.returncode != 0 and not completed.stdout and not completed.stderr:
        raise RuntimeError(
            "Command %s -h failed with exit code %d"
            % (program_name, completed.returncode))
    output_str = (
        completed.stdout + b"\n" + completed.stderr
    ).decode("ascii", "ignore")
    kwargs = {
        "alleles": alleles,
        "default_peptide_lengths": default_peptide_lengths,
        "program_name": program_name,
        "process_limit": process_limit,
        "extra_flags": extra_flags,
        "num_workers": num_workers,
        "rank_calibrator": rank_calibrator,
    }
    if "NetMHCIIpan-4.0" in output_str:
        logger.info("Using NetMHCIIpan 4.0")
        if mode is not None:
            kwargs["mode"] = mode
        return NetMHCIIpan4(**kwargs)
    if "NetMHCIIpan-4" in output_str:
        logger.info("Using NetMHCIIpan 4.x")
        if mode is not None:
            kwargs["mode"] = mode
        return NetMHCIIpan43(use_flanks=use_flanks, alanine_pad_flanks=alanine_pad_flanks, **kwargs)
    if "NetMHCIIpan-3" in output_str:
        logger.info("Using NetMHCIIpan 3.x")
        if mode is not None and mode != "binding_affinity":
            raise ValueError(
                "NetMHCIIpan3 only supports mode='binding_affinity', got %r"
                % (mode,))
        return NetMHCIIpan3(**kwargs)
    raise ValueError("This software expects NetMHCIIpan version 3.x or 4.x")


class NetMHCIIpan43(NetMHCIIpanBase):
    """
    Wrapper for NetMHCIIpan 4.3 supporting elution-only and EL+BA modes.
    Pass ``program_name="netMHCIIpan-4.3k"`` to pin an installed patch.
    Set ``use_flanks=False`` for peptide-only input even on a flanked table.
    Missing positions in short flanks default to A. Set
    ``alanine_pad_flanks=False`` for X padding.

    In ``mode="elution_score"`` (default), ``-BA`` is omitted so NetMHCIIpan
    evaluates eluted-ligand presentation only. In ``mode="binding_affinity"``
    (or :class:`NetMHCIIpan43_BA`), ``-BA`` is passed and :meth:`predict` emits
    both ``Kind.pMHC_affinity`` and ``Kind.pMHC_presentation`` in one run.
    """
    predictor_version = "4.3"
    uses_flanking_sequences = True
    alanine_pad_flanks = True
    supports_mhcseqs_fallback = True
    _mhcseqs_uses_allname = False
    _mhcseqs_tool = "netmhciipan"

    def _resolve_mhcseqs_allele(self, allele: str):
        return resolve_netmhciipan_allele(allele)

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
            alleles=None,
            default_peptide_lengths=(15, 16, 17, 18, 19, 20),
            program_name="netMHCIIpan-4.3",
            process_limit=-1,
            mode="elution_score",
            extra_flags=(),
            num_workers=None,
            rank_calibrator=None,
            *, use_flanks=True, alanine_pad_flanks=True):

        self.use_flanks = use_flanks
        self.alanine_pad_flanks = alanine_pad_flanks
        if mode not in ('binding_affinity', 'elution_score'):
            raise ValueError("Unsupported mode", mode)
        self.mode = mode
        caller_flags = list(extra_flags or ())
        flags = ["-BA"] if mode == "binding_affinity" and "-BA" not in caller_flags else []

        NetMHCIIpanBase.__init__(
            self,
            alleles=alleles,
            program_name=program_name,
            process_limit=process_limit,
            parse_output_fn=partial(parse_netmhciipan43_stdout, mode=mode),
            parse_to_preds_fn=partial(parse_netmhciipan_to_preds, mode=mode),
            default_peptide_lengths=default_peptide_lengths,
            extra_flags=flags + caller_flags,
            num_workers=num_workers,
            rank_calibrator=rank_calibrator)

    def _default_pred_kind(self):
        if self.mode == "binding_affinity":
            return Kind.pMHC_affinity
        return Kind.pMHC_presentation

    def kind_support(self):
        includes_ba = (
            self.mode == "binding_affinity"
            or "-BA" in getattr(self, "extra_flags", ())
        )
        kinds = (
            (Kind.pMHC_affinity, Kind.pMHC_presentation)
            if includes_ba
            else (Kind.pMHC_presentation,)
        )
        return {
            kind: {
                "mhc_dependence": "single_allele",
                "mhc_class": "II",
            }
            for kind in kinds
        }


class NetMHCIIpan43_EL(NetMHCIIpan43):
    """
    Wrapper for NetMHCIIpan43 when the preferred mode is elution score
    """
    def __init__(
            self,
            alleles=None,
            default_peptide_lengths=(15, 16, 17, 18, 19, 20),
            program_name="netMHCIIpan-4.3",
            process_limit=-1,
            extra_flags=(),
            num_workers=None,
            rank_calibrator=None,
            *, use_flanks=True, alanine_pad_flanks=True):
        NetMHCIIpan43.__init__(
            self,
            alleles=alleles,
            default_peptide_lengths=default_peptide_lengths,
            program_name=program_name,
            process_limit=process_limit,
            mode="elution_score",
            extra_flags=extra_flags,
            num_workers=num_workers,
            rank_calibrator=rank_calibrator,
            use_flanks=use_flanks,
            alanine_pad_flanks=alanine_pad_flanks)


class NetMHCIIpan43_BA(NetMHCIIpan43):
    """
    Wrapper for NetMHCIIpan43 when the preferred mode is binding affinity
    """

    @classmethod
    def class_kind_support(cls):
        return {
            Kind.pMHC_affinity: {
                "mhc_dependence": "single_allele",
                "mhc_class": "II",
            },
            Kind.pMHC_presentation: {
                "mhc_dependence": "single_allele",
                "mhc_class": "II",
            },
        }

    def __init__(
            self,
            alleles=None,
            default_peptide_lengths=(15, 16, 17, 18, 19, 20),
            program_name="netMHCIIpan-4.3",
            process_limit=-1,
            extra_flags=(),
            num_workers=None,
            rank_calibrator=None,
            *, use_flanks=True, alanine_pad_flanks=True):
        NetMHCIIpan43.__init__(
            self,
            alleles=alleles,
            default_peptide_lengths=default_peptide_lengths,
            program_name=program_name,
            process_limit=process_limit,
            mode="binding_affinity",
            extra_flags=extra_flags,
            num_workers=num_workers,
            rank_calibrator=rank_calibrator,
            use_flanks=use_flanks,
            alanine_pad_flanks=alanine_pad_flanks)
