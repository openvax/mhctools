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

"""Wrapper for the NetMHC 3.x command-line class I binding predictor."""

from .base_commandline_predictor import BaseCommandlinePredictor
from .hardware import MIB, PredictorCapabilities
from .parsing import parse_netmhc3_stdout


class NetMHC3(BaseCommandlinePredictor):
    """Wrapper for NetMHC 3.x (default executable ``netMHC-3.4``).

    Parameters
    ----------
    alleles : iterable of str, optional
        MHC class I alleles to predict for.
    program_name : str, optional
        NetMHC 3.x executable name or path.
    default_peptide_lengths : iterable of int, optional
        Default peptide lengths used when scanning protein sequences.
    """

    predictor_version = "3.4"

    @classmethod
    def capabilities(cls) -> PredictorCapabilities:
        """NetMHC 3.x lacks a custom tempdir flag and runs single-process only."""
        return PredictorCapabilities(
            supported_backends=("cpu",),
            supports_multiprocess=False,
            threads_per_worker=1,
            host_ram_per_worker_bytes=512 * MIB,
        )

    def __init__(
            self,
            alleles=None,
            program_name="netMHC-3.4",
            default_peptide_lengths=(9,)):
        BaseCommandlinePredictor.__init__(
            self,
            program_name=program_name,
            alleles=alleles,
            parse_output_fn=parse_netmhc3_stdout,
            # NetMHC just expects the first arg to be an input FASTA
            input_file_flag="",
            # NetMHC doesn't have the ability to use a custom
            # temporary directory
            tempdir_flag=None,
            length_flag="--peplen",
            allele_flag="--mhc",
            extra_flags=["--nodirect"],
            supported_alleles_flag="-A",
            # because we don't have a tempdir flag, can't run more than
            # one predictor at a time
            process_limit=1,
            default_peptide_lengths=default_peptide_lengths,
            group_peptides_by_length=True)
