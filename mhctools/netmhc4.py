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

"""Wrapper for the NetMHC 4.0 command-line class I binding predictor."""

from .allele_formats import format_allele, netmhc4_allele_name
from .base_commandline_predictor import BaseCommandlinePredictor
from .parsing import parse_netmhc4_stdout


class NetMHC4(BaseCommandlinePredictor):
    """Wrapper for NetMHC 4.0 (default executable ``netMHC-4.0``).

    Parameters
    ----------
    alleles : iterable of str, optional
        MHC class I alleles to predict for.
    program_name : str, optional
        NetMHC 4.0 executable name or path.
    process_limit : int, optional
        Maximum number of concurrent NetMHC processes (``-1`` uses all
        available processors; ``0`` for unlimited).
    default_peptide_lengths : iterable of int, optional
        Default peptide lengths used when scanning protein sequences.
    """

    predictor_version = "4.0"

    def __init__(
            self,
            alleles=None,
            program_name="netMHC-4.0",
            process_limit=-1,
            default_peptide_lengths=(9,),
            num_workers=None):
        BaseCommandlinePredictor.__init__(
            self,
            program_name=program_name,
            alleles=alleles,
            parse_output_fn=parse_netmhc4_stdout,
            input_file_flag="-f",
            tempdir_flag="-tdir",
            length_flag="-l",
            allele_flag="-a",
            supported_alleles_flag="-listMHC",
            process_limit=process_limit,
            num_workers=num_workers,
            default_peptide_lengths=default_peptide_lengths)

    def prepare_allele_name(self, allele_name):
        return format_allele(
            allele_name,
            netmhc4_allele_name,
            # Names mhcgnomes cannot parse keep their verbatim spelling.
            fallback=lambda name: name.replace("*", "").replace(":", ""))
