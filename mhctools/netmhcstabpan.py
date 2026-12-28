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

"""Wrapper for the NetMHCstabpan peptide-MHC stability predictor."""

from .base_commandline_predictor import BaseCommandlinePredictor
from .base_predictor import DEFAULT_CLASS_I_PEPTIDE_LENGTHS
from .parsing import parse_netmhcstabpan
from .pred import Kind


class NetMHCstabpan(BaseCommandlinePredictor):
    """Wrapper for NetMHCstabpan peptide-MHC complex stability predictions.

    Parameters
    ----------
    alleles : iterable of str, optional
        MHC class I alleles to predict for.
    default_peptide_lengths : iterable of int, optional
        Default peptide lengths used when scanning protein sequences.
    program_name : str, optional
        NetMHCstabpan executable name or path.
    process_limit : int, optional
        Maximum number of concurrent NetMHCstabpan processes.
    extra_flags : iterable of str, optional
        Additional command-line flags forwarded to NetMHCstabpan.
    flags : iterable of str, optional
        Legacy alias for ``extra_flags``.
    """

    def __init__(
            self,
            alleles=None,
            default_peptide_lengths=DEFAULT_CLASS_I_PEPTIDE_LENGTHS,
            program_name="netMHCstabpan",
            process_limit=-1,
            flags=(),
            extra_flags=(),
            num_workers=None):
        """
        Wrapper for NetMHCstabpan.
        """
        combined_flags = list(flags or ()) + list(extra_flags or ())
        BaseCommandlinePredictor.__init__(
            self,
            program_name=program_name,
            alleles=alleles,
            default_peptide_lengths=default_peptide_lengths,
            parse_output_fn=parse_netmhcstabpan,
            supported_alleles_flag="-listMHC",
            input_file_flag="-f",
            length_flag="-l",
            allele_flag="-a",
            extra_flags=combined_flags,
            process_limit=process_limit,
            num_workers=num_workers,
            group_peptides_by_length=True)

    def _default_pred_kind(self):
        return Kind.pMHC_stability
    
