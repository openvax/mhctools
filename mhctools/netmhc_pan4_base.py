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
import inspect

from .base_commandline_predictor import BaseCommandlinePredictor
from .parsing import parse_netmhcpan_to_preds
from .pred import Kind


class NetMHCpan4Base(BaseCommandlinePredictor):
    """
    Common command construction for NetMHCpan 4.x.

    Subclasses set ``parse_stdout_fn`` (a parser taking ``mode=``),
    ``affinity_mode_kinds`` (the prediction kinds reported in binding
    affinity mode), ``default_program_name``, and optionally
    ``default_mode``.

    Parameters
    ----------
    alleles : iterable of str, optional
        Alleles to predict for.
    default_peptide_lengths : iterable of int, optional
        Peptide lengths used when a call does not specify them.
    program_name : str, optional
        NetMHCpan executable to run, e.g. ``"netMHCpan-4.1"``. Defaults to
        the subclass's ``default_program_name``.
    process_limit : int, optional
        Maximum number of NetMHCpan processes to run at once.
    mode : {"binding_affinity", "elution_score"}, optional
        ``"binding_affinity"`` adds ``-BA`` and reports affinities;
        ``"elution_score"`` reports presentation scores only. Defaults to
        the subclass's ``default_mode``.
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

    parse_stdout_fn = None
    affinity_mode_kinds = (Kind.pMHC_affinity,)
    default_program_name = None
    default_mode = "binding_affinity"

    def __init_subclass__(cls, **kwargs):
        super().__init_subclass__(**kwargs)
        if "__init__" not in cls.__dict__:
            base_sig = inspect.signature(NetMHCpan4Base.__init__)
            params = []
            for param in list(base_sig.parameters.values())[1:]:
                if param.name == "program_name" and cls.default_program_name is not None:
                    param = param.replace(default=cls.default_program_name)
                elif param.name == "mode":
                    param = param.replace(default=cls.default_mode)
                params.append(param)
            cls.__signature__ = base_sig.replace(parameters=params)
        elif "__signature__" not in cls.__dict__:
            init_sig = inspect.signature(cls.__init__)
            cls.__signature__ = init_sig.replace(
                parameters=list(init_sig.parameters.values())[1:]
            )

    def __init__(
            self,
            alleles=None,
            default_peptide_lengths=(9,),
            program_name=None,
            process_limit=-1,
            mode=None,
            extra_flags=(),
            max_peptides_per_file=10 ** 4,
            max_alleles_per_command="auto"):
        if program_name is None:
            program_name = self.default_program_name
        if mode is None:
            mode = self.default_mode
        if mode == "binding_affinity":
            # The -BA flag is required to predict binding affinity
            flags = ["-BA"]
        elif mode == "elution_score":
            flags = []
        else:
            raise ValueError("Unsupported mode", mode)
        self.mode = mode

        BaseCommandlinePredictor.__init__(
            self,
            program_name=program_name,
            alleles=alleles,
            default_peptide_lengths=default_peptide_lengths,
            parse_output_fn=partial(type(self).parse_stdout_fn, mode=mode),
            parse_to_preds_fn=parse_netmhcpan_to_preds,
            supported_alleles_flag="-listMHC",
            input_file_flag="-f",
            length_flag="-l",
            allele_flag="-a",
            extra_flags=flags + list(extra_flags or ()),
            max_peptides_per_file=max_peptides_per_file,
            max_alleles_per_command=max_alleles_per_command,
            process_limit=process_limit)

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
