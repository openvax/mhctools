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

"""Wrappers for NetMHCpan 4.0 class I binding and elution predictors."""

from .base_predictor import DEFAULT_CLASS_I_PEPTIDE_LENGTHS
from .netmhc_pan4_base import NetMHCpan4Base
from .parsing import parse_netmhcpan4_stdout
from .pred import Kind


class NetMHCpan4(NetMHCpan4Base):
    """Wrapper for NetMHCpan 4.0 supporting binding affinity and elution modes."""

    parse_stdout_fn = staticmethod(parse_netmhcpan4_stdout)
    affinity_mode_kinds = (Kind.pMHC_affinity,)
    predictor_version = "4.0"

    def __init__(
            self,
            alleles=None,
            default_peptide_lengths=DEFAULT_CLASS_I_PEPTIDE_LENGTHS,
            program_name="netMHCpan-4.0",
            process_limit=-1,
            mode="binding_affinity",
            extra_flags=(),
            max_peptides_per_file=10 ** 4,
            max_alleles_per_command="auto",
            num_workers=None,
            rank_calibrator=None):
        """
        Wrapper for NetMHCpan 4.0.

        The mode argument should be one of "binding_affinity" (default) or
        "elution_score".
        """
        NetMHCpan4Base.__init__(
            self,
            alleles=alleles,
            default_peptide_lengths=default_peptide_lengths,
            program_name=program_name,
            process_limit=process_limit,
            mode=mode,
            extra_flags=extra_flags,
            max_peptides_per_file=max_peptides_per_file,
            max_alleles_per_command=max_alleles_per_command,
            num_workers=num_workers,
            rank_calibrator=rank_calibrator)


class NetMHCpan4_EL(NetMHCpan4):
    """Wrapper for NetMHCpan 4.0 when the preferred mode is elution score."""

    def __init__(
            self,
            alleles=None,
            default_peptide_lengths=DEFAULT_CLASS_I_PEPTIDE_LENGTHS,
            program_name="netMHCpan-4.0",
            process_limit=-1,
            extra_flags=(),
            max_peptides_per_file=10 ** 4,
            max_alleles_per_command="auto",
            num_workers=None,
            rank_calibrator=None):
        NetMHCpan4.__init__(
            self,
            alleles=alleles,
            default_peptide_lengths=default_peptide_lengths,
            program_name=program_name,
            process_limit=process_limit,
            mode="elution_score",
            extra_flags=extra_flags,
            max_peptides_per_file=max_peptides_per_file,
            max_alleles_per_command=max_alleles_per_command,
            num_workers=num_workers,
            rank_calibrator=rank_calibrator)


class NetMHCpan4_BA(NetMHCpan4):
    """Wrapper for NetMHCpan 4.0 when the preferred mode is binding affinity."""

    def __init__(
            self,
            alleles=None,
            default_peptide_lengths=DEFAULT_CLASS_I_PEPTIDE_LENGTHS,
            program_name="netMHCpan-4.0",
            process_limit=-1,
            extra_flags=(),
            max_peptides_per_file=10 ** 4,
            max_alleles_per_command="auto",
            num_workers=None,
            rank_calibrator=None):
        NetMHCpan4.__init__(
            self,
            alleles=alleles,
            default_peptide_lengths=default_peptide_lengths,
            program_name=program_name,
            process_limit=process_limit,
            mode="binding_affinity",
            extra_flags=extra_flags,
            max_peptides_per_file=max_peptides_per_file,
            max_alleles_per_command=max_alleles_per_command,
            num_workers=num_workers,
            rank_calibrator=rank_calibrator)
