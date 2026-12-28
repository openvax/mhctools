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

"""Wrapper for the NetMHCcons consensus class I binding predictor."""

from .base_commandline_predictor import BaseCommandlinePredictor
from .parsing import parse_netmhccons_stdout


class NetMHCcons(BaseCommandlinePredictor):
    """Wrapper for the NetMHCcons command-line class I binding predictor.

    Parameters
    ----------
    alleles : iterable of str, optional
        MHC class I alleles to predict for.
    program_name : str, optional
        NetMHCcons executable name or path.
    process_limit : int, optional
        Maximum number of concurrent NetMHCcons processes (``-1`` uses all
        available processors; ``0`` for unlimited).
    default_peptide_lengths : iterable of int, optional
        Default peptide lengths used when scanning protein sequences.
    """

    def __init__(
            self,
            alleles=None,
            program_name="netMHCcons",
            process_limit=-1,
            default_peptide_lengths=(9,),
            num_workers=None):
        BaseCommandlinePredictor.__init__(
            self,
            program_name=program_name,
            alleles=alleles,
            parse_output_fn=parse_netmhccons_stdout,
            # netMHCcons does not have a supported allele flag
            supported_alleles_flag=None,
            length_flag="-length",
            input_file_flag="-f",
            allele_flag="-a",
            peptide_mode_flags=["-inptype", "1"],
            tempdir_flag="-tdir",
            process_limit=process_limit,
            num_workers=num_workers,
            default_peptide_lengths=default_peptide_lengths,
            group_peptides_by_length=True)
