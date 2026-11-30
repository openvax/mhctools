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

from .netmhc_pan4_base import NetMHCpan4Base
from .parsing import parse_netmhcpan41_stdout
from .pred import Kind


class NetMHCpan42(NetMHCpan4Base):
    """Wrapper for NetMHCpan 4.2 supporting binding affinity and elution modes.

    Output format is identical to 4.1 (Score_EL, %Rank_EL, Score_BA,
    %Rank_BA, Aff(nM) columns).
    """

    parse_stdout_fn = staticmethod(parse_netmhcpan41_stdout)
    affinity_mode_kinds = (Kind.pMHC_affinity, Kind.pMHC_presentation)
    default_program_name = "netMHCpan-4.2"


class NetMHCpan42_EL(NetMHCpan42):
    """NetMHCpan 4.2 in elution score mode."""

    default_mode = "elution_score"


class NetMHCpan42_BA(NetMHCpan42):
    """NetMHCpan 4.2 in binding affinity mode."""

    default_mode = "binding_affinity"
