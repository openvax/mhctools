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

"""Wrappers for NetMHCpan 4.2 class I binding and elution predictors."""

from .base_predictor import DEFAULT_CLASS_I_PEPTIDE_LENGTHS
from .netmhc_pan4_base import NetMHCpan4Base
from .parsing import parse_netmhcpan41_stdout
from .pred import Kind


class NetMHCpan42(NetMHCpan4Base):
    """Wrapper for NetMHCpan 4.2 supporting binding affinity and elution modes.

    Output format is identical to 4.1 (Score_EL, %Rank_EL, Score_BA,
    %Rank_BA, Aff(nM) columns). The class selects the 4.2 series.
    Pass ``program_name="netMHCpan-4.2e"`` to pin an installed patch.
    Set ``use_flanks=False`` for peptide-only input even on a flanked table.
    Missing positions in short flanks default to A. Set
    ``alanine_pad_flanks=False`` for X padding.
    """

    parse_stdout_fn = staticmethod(parse_netmhcpan41_stdout)
    affinity_mode_kinds = (Kind.pMHC_affinity, Kind.pMHC_presentation)
    predictor_version = "4.2"
    uses_flanking_sequences = True
    alanine_pad_flanks = True

    def __init__(
            self,
            alleles=None,
            default_peptide_lengths=DEFAULT_CLASS_I_PEPTIDE_LENGTHS,
            program_name="netMHCpan-4.2",
            process_limit=-1,
            mode="binding_affinity",
            extra_flags=(),
            max_peptides_per_file=10 ** 4,
            max_alleles_per_command="auto",
            num_workers=None,
            rank_calibrator=None,
            *, use_flanks=True, alanine_pad_flanks=True):
        """
        Wrapper for NetMHCpan 4.2.

        Output format is identical to 4.1 (Score_EL, %Rank_EL, Score_BA,
        %Rank_BA, Aff(nM) columns).

        The mode argument should be one of "binding_affinity" (default) or
        "elution_score".
        """
        self.use_flanks = use_flanks
        self.alanine_pad_flanks = alanine_pad_flanks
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


class NetMHCpan42_EL(NetMHCpan42):
    """NetMHCpan 4.2 in elution score mode."""

    def __init__(
            self,
            alleles=None,
            default_peptide_lengths=DEFAULT_CLASS_I_PEPTIDE_LENGTHS,
            program_name="netMHCpan-4.2",
            process_limit=-1,
            extra_flags=(),
            max_peptides_per_file=10 ** 4,
            max_alleles_per_command="auto",
            num_workers=None,
            rank_calibrator=None,
            *, use_flanks=True, alanine_pad_flanks=True):
        NetMHCpan42.__init__(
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
            rank_calibrator=rank_calibrator,
            use_flanks=use_flanks,
            alanine_pad_flanks=alanine_pad_flanks)


class NetMHCpan42_BA(NetMHCpan42):
    """NetMHCpan 4.2 in binding affinity mode."""

    def __init__(
            self,
            alleles=None,
            default_peptide_lengths=DEFAULT_CLASS_I_PEPTIDE_LENGTHS,
            program_name="netMHCpan-4.2",
            process_limit=-1,
            extra_flags=(),
            max_peptides_per_file=10 ** 4,
            max_alleles_per_command="auto",
            num_workers=None,
            rank_calibrator=None,
            *, use_flanks=True, alanine_pad_flanks=True):
        NetMHCpan42.__init__(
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
            rank_calibrator=rank_calibrator,
            use_flanks=use_flanks,
            alanine_pad_flanks=alanine_pad_flanks)
