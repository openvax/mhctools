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

"""Shared implementation for the NetMHCpan 4.x wrappers (4.0, 4.1, 4.2)."""

from functools import partial
from typing import Any, Callable

from .base_commandline_predictor import BaseCommandlinePredictor
from .base_predictor import DEFAULT_CLASS_I_PEPTIDE_LENGTHS
from .mhcseqs_alleles import resolve_netmhcpan_allele
from .parsing import parse_netmhcpan_to_preds
from .pred import Kind


class NetMHCpan4Base(BaseCommandlinePredictor):
    """
    Common command construction for NetMHCpan 4.x.

    Subclasses set ``parse_stdout_fn`` (a parser taking ``mode=``) and
    ``affinity_mode_kinds`` (the prediction kinds reported in binding
    affinity mode), and define ``__init__`` to give their own default
    ``program_name``.

    Parameters
    ----------
    alleles : iterable of str, optional
        Alleles to predict for.
    default_peptide_lengths : iterable of int, optional
        Peptide lengths used when a call does not specify them.
    program_name : str, optional
        NetMHCpan executable to run, e.g. ``"netMHCpan-4.1"``.
    process_limit : int, optional
        Maximum number of NetMHCpan processes to run at once.
    mode : {"binding_affinity", "elution_score"}, optional
        ``"binding_affinity"`` adds ``-BA`` and reports affinities;
        ``"elution_score"`` reports presentation scores only.
    extra_flags : iterable of str, optional
        Extra command-line flags passed through to NetMHCpan.
    max_peptides_per_file : int, optional
        Maximum peptides written to one input file.
    max_alleles_per_command : int or "auto", optional
        Maximum alleles passed to one NetMHCpan command.

    Raises
    ------
    ValueError
        If ``mode`` is not one of the two values above.
    """

    parse_stdout_fn: Callable[..., Any] | None = None
    affinity_mode_kinds = (Kind.pMHC_affinity,)
    supports_mhcseqs_fallback = True
    _mhcseqs_uses_allname = True
    _mhcseqs_tool = "netmhcpan"

    def _resolve_mhcseqs_allele(self, allele: str):
        return resolve_netmhcpan_allele(allele)

    def __init__(
            self,
            alleles=None,
            default_peptide_lengths=DEFAULT_CLASS_I_PEPTIDE_LENGTHS,
            program_name=None,
            process_limit=-1,
            mode="binding_affinity",
            extra_flags=(),
            max_peptides_per_file=10 ** 4,
            max_alleles_per_command="auto",
            num_workers=None,
            rank_calibrator=None):
        if mode == "binding_affinity":
            # The -BA flag is required to predict binding affinity
            flags = ["-BA"]
        elif mode == "elution_score":
            flags = []
        else:
            raise ValueError("Unsupported mode", mode)
        self.mode = mode
        if program_name is None:
            raise ValueError("program_name must be provided")
        parse_stdout_fn = type(self).parse_stdout_fn
        if parse_stdout_fn is None:
            raise TypeError("%s must define parse_stdout_fn" % type(self).__name__)

        BaseCommandlinePredictor.__init__(
            self,
            program_name=program_name,
            alleles=alleles,
            default_peptide_lengths=default_peptide_lengths,
            parse_output_fn=partial(parse_stdout_fn, mode=mode),
            parse_to_preds_fn=partial(parse_netmhcpan_to_preds, mode=mode),
            supported_alleles_flag="-listMHC",
            input_file_flag="-f",
            length_flag="-l",
            allele_flag="-a",
            extra_flags=flags + list(extra_flags or ()),
            max_peptides_per_file=max_peptides_per_file,
            max_alleles_per_command=max_alleles_per_command,
            process_limit=process_limit,
            num_workers=num_workers,
            rank_calibrator=rank_calibrator)

    def kind_support(self):
        if self.mode == "binding_affinity":
            kinds = self.affinity_mode_kinds
        else:
            kinds = (Kind.pMHC_presentation,)
        return {
            kind: {
                "mhc_dependence": "single_allele",
                "mhc_class": "I",
            }
            for kind in kinds
        }
