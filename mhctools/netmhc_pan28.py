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

"""Wrapper for the NetMHCpan 2.8 command-line class I binding predictor."""

from .base_commandline_predictor import BaseCommandlinePredictor
from .base_predictor import DEFAULT_CLASS_I_PEPTIDE_LENGTHS
from .parsing import parse_netmhcpan28_stdout, parse_netmhcpan_to_preds


class NetMHCpan28(BaseCommandlinePredictor):
    """Wrapper for NetMHCpan 2.8 (default executable ``netMHCpan-2.8``).

    Parameters
    ----------
    alleles : iterable of str, optional
        MHC class I alleles to predict for.
    default_peptide_lengths : iterable of int, optional
        Default peptide lengths used when scanning protein sequences.
    program_name : str, optional
        NetMHCpan 2.8 executable name or path.
    process_limit : int, optional
        Maximum number of concurrent NetMHCpan processes.
    extra_flags : iterable of str, optional
        Additional command-line flags forwarded to NetMHCpan.
    max_peptides_per_file : int, optional
        Maximum peptides written per temporary input file.
    max_alleles_per_command : int or "auto", optional
        Maximum alleles passed per NetMHCpan invocation.
    """

    predictor_version = "2.8"

    def __init__(
            self,
            alleles=None,
            default_peptide_lengths=DEFAULT_CLASS_I_PEPTIDE_LENGTHS,
            program_name="netMHCpan-2.8",
            process_limit=-1,
            extra_flags=(),
            max_peptides_per_file=10 ** 4,
            max_alleles_per_command="auto",
            num_workers=None,
            rank_calibrator=None):
        BaseCommandlinePredictor.__init__(
            self,
            program_name=program_name,
            alleles=alleles,
            default_peptide_lengths=default_peptide_lengths,
            group_peptides_by_length=True,
            parse_output_fn=parse_netmhcpan28_stdout,
            parse_to_preds_fn=parse_netmhcpan_to_preds,
            supported_alleles_flag="-listMHC",
            input_file_flag="-f",
            length_flag="-l",
            allele_flag="-a",
            extra_flags=extra_flags,
            max_peptides_per_file=max_peptides_per_file,
            max_alleles_per_command=max_alleles_per_command,
            process_limit=process_limit,
            num_workers=num_workers,
            rank_calibrator=rank_calibrator)
