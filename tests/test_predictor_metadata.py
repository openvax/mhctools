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

"""Tests for declarative per-predictor metadata (mhctools.metadata)."""

from __future__ import annotations

import importlib.util
from pathlib import Path
import subprocess
import sys

import pytest

from mhctools import (
    DeepTAP,
    NetMHCIIpan43,
    NetMHCpan42,
    Pepsickle,
    PredictorMetadata,
    list_predictor_metadata,
    predictor_metadata,
)
from mhctools.cli.args import _PREDICTORS


def _load_predictor_matrix_module():
    script = Path(__file__).resolve().parent.parent / "scripts" / "predictor_matrix.py"
    spec = importlib.util.spec_from_file_location("predictor_matrix", script)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_every_cli_predictor_and_matrix_row_has_matching_metadata():
    matrix = _load_predictor_matrix_module()

    for cli_name in _PREDICTORS:
        meta = predictor_metadata(cli_name)
        assert isinstance(meta, PredictorMetadata)
        assert meta.name

    for row in matrix.ROWS:
        expected_tier = row["license"]
        for cls_name in row["classes"]:
            meta = predictor_metadata(cls_name)
            assert meta.license_tier == expected_tier, (
                f"{cls_name}: metadata tier {meta.license_tier!r} != "
                f"predictor_matrix tier {expected_tier!r}"
            )
        for cli_name in row["cli"]:
            meta = predictor_metadata(cli_name)
            assert meta.license_tier == expected_tier, (
                f"{cli_name}: metadata tier {meta.license_tier!r} != "
                f"predictor_matrix tier {expected_tier!r}"
            )


def test_canonical_predictor_metadata_values():
    for name in ("netmhcpan41", "netmhcpan42a", "netmhcpan42b", "netmhciipan4", "mhcflurry"):
        assert not predictor_metadata(name).alanine_pad_flanks
    mhcflurry = predictor_metadata("mhcflurry")
    assert (mhcflurry.flank_radius_n, mhcflurry.flank_radius_c) == (15, 15)
    assert mhcflurry.uses_flanking_sequences is True
    assert (mhcflurry.min_peptide_length, mhcflurry.max_peptide_length) == (8, 15)
    assert mhcflurry.is_allele_dependent is True
    assert mhcflurry.is_open_source is True

    mhcflurry_aff = predictor_metadata("mhcflurry-affinity")
    assert mhcflurry_aff.uses_flanking_sequences is False
    assert (mhcflurry_aff.flank_radius_n, mhcflurry_aff.flank_radius_c) == (0, 0)

    hlapollo = predictor_metadata("hlapollo")
    assert (hlapollo.flank_radius_n, hlapollo.flank_radius_c) == (10, 10)
    assert (hlapollo.min_peptide_length, hlapollo.max_peptide_length) == (8, 12)
    assert hlapollo.license_tier == "academic"
    assert hlapollo.is_open_source is False

    pepsickle = predictor_metadata("pepsickle")
    assert (pepsickle.flank_radius_n, pepsickle.flank_radius_c) == (8, 8)
    assert pepsickle.min_c_flank_length == 3
    assert pepsickle.is_allele_dependent is False
    assert pepsickle.is_open_source is True

    deeptap = predictor_metadata("deeptap")
    assert (deeptap.flank_radius_n, deeptap.flank_radius_c) == (4, 0)
    assert deeptap.max_precursor_length == 17
    assert deeptap.max_peptide_length == 17
    assert deeptap.is_allele_dependent is False

    eramer = predictor_metadata("eramer")
    assert (eramer.flank_radius_n, eramer.flank_radius_c) == (4, 0)
    assert (eramer.min_peptide_length, eramer.max_peptide_length) == (8, 16)
    assert eramer.max_precursor_length == 16

    tap_smm = predictor_metadata("tap-smm-human")
    assert (tap_smm.flank_radius_n, tap_smm.flank_radius_c) == (4, 0)
    assert tap_smm.max_precursor_length == 16
    assert tap_smm.license_tier == "builtin"
    assert tap_smm.is_open_source is True

    deepmhciipro = predictor_metadata("deepmhciipro")
    assert (deepmhciipro.flank_radius_n, deepmhciipro.flank_radius_c) == (3, 3)
    assert deepmhciipro.mhc_class == "II"
    assert (deepmhciipro.min_peptide_length, deepmhciipro.max_peptide_length) == (9, 21)

    graph_pmhc = predictor_metadata("graph-pmhc")
    assert (graph_pmhc.flank_radius_n, graph_pmhc.flank_radius_c) == (5, 5)
    assert graph_pmhc.mhc_class == "II"
    assert graph_pmhc.license_tier == "academic"

    aegis = predictor_metadata("aegis")
    assert aegis.uses_flanking_sequences is False
    assert (aegis.min_peptide_length, aegis.max_peptide_length) == (9, 33)
    assert aegis.is_open_source is True

    netcleave = predictor_metadata("netcleave-i")
    assert (netcleave.flank_radius_n, netcleave.flank_radius_c) == (0, 3)
    assert netcleave.min_c_flank_length == 3
    assert netcleave.license_tier == "unlicensed"

    merops = predictor_metadata("MEROPSCleavage")
    assert (merops.flank_radius_n, merops.flank_radius_c) == (4, 4)
    assert merops.min_c_flank_length == 4

    as_dict = hlapollo.to_dict()
    assert as_dict["uses_flanking_sequences"] is True
    assert as_dict["is_open_source"] is False
    assert predictor_metadata(hlapollo) is hlapollo


def test_live_instance_metadata_overrides(tmp_path):
    # DeepTAP custom overhangs and max length
    dt_dir = tmp_path / "deeptap"
    dt_dir.mkdir()
    (dt_dir / "deeptap.py").write_text("")
    (dt_dir / "data").mkdir()
    (dt_dir / "model").mkdir()
    dt = DeepTAP(
        deeptap_home=str(dt_dir),
        precursor_overhangs=(0, 1, 2),
        max_peptide_length=15,
    )
    dt_meta = predictor_metadata(dt)
    assert dt_meta.flank_radius_n == 2
    assert dt_meta.flank_radius_c == 0
    assert dt_meta.max_peptide_length == 15
    assert dt_meta.max_precursor_length == 15

    # Pepsickle in-vitro-2 uses 3-aa flanks instead of 8-aa in-vivo flanks
    pep_invitro = Pepsickle(model_type="in-vitro-2", proteasome_type="C")
    pep_meta = predictor_metadata(pep_invitro)
    assert (pep_meta.flank_radius_n, pep_meta.flank_radius_c) == (3, 3)
    assert pep_meta.min_c_flank_length == 3

    # Subclass with use_context=False disables flanking context dynamically
    class DeepMHCIIproStub:
        use_context = False

    DeepMHCIIproStub.__name__ = "DeepMHCIIpro"
    stub_meta = predictor_metadata(DeepMHCIIproStub())
    assert (stub_meta.flank_radius_n, stub_meta.flank_radius_c) == (0, 0)
    assert stub_meta.uses_flanking_sequences is False


@pytest.mark.parametrize("name", [
    "netmhcpan42", "netmhcpan42-ba", "netmhcpan42-el", "netMHCpan-4.2",
    "netMHCpan-4.2c", "netmhcpan42f", "netmhcpan_4_2e-el", NetMHCpan42,
    "netmhciipan43", "netmhciipan43-ba", "netmhciipan43-el", "netMHCIIpan-4.3",
    "netmhciipan43a", "netMHCIIpan-4.3h", "netmhciipan43k-static-el", NetMHCIIpan43,
])
def test_pan_metadata_requests_three_residues_per_side(name):
    meta = predictor_metadata(name)
    assert meta.uses_flanking_sequences
    assert (meta.flank_radius_n, meta.flank_radius_c) == (3, 3)


@pytest.mark.parametrize("name", [
    "netmhcpan28", "netmhcpan3", "netmhcpan4", "netmhcpan41b-el",
    "netmhcpan42a", "netMHCpan-4.2b-ba", "netmhcpan42b-static-el",
    "netMHCIIpan-3.2", "netmhciipan4-el",
])
def test_earlier_pan_releases_do_not_request_flanks(name):
    meta = predictor_metadata(name)
    assert not meta.uses_flanking_sequences
    assert (meta.flank_radius_n, meta.flank_radius_c) == (0, 0)


def test_predictor_metadata_validation_and_registry_copy():
    reg = list_predictor_metadata()
    assert "hlapollo" in reg
    reg.clear()
    assert "hlapollo" in list_predictor_metadata()

    with pytest.raises(KeyError, match="Unknown predictor"):
        predictor_metadata("definitely-not-a-predictor")
    with pytest.raises(ValueError, match="flank_radius_n"):
        PredictorMetadata(name="bad", flank_radius_n=-1)
    with pytest.raises(ValueError, match="flank_radius_n"):
        PredictorMetadata(name="bad", flank_radius_n=True)
    with pytest.raises(ValueError, match="min_peptide_length"):
        PredictorMetadata(name="bad", min_peptide_length=12, max_peptide_length=8)
    with pytest.raises(ValueError, match="mhc_class"):
        PredictorMetadata(name="bad", mhc_class="III")
    with pytest.raises(ValueError, match="license_tier"):
        PredictorMetadata(name="bad", license_tier="proprietary")


def test_predictor_metadata_does_not_import_heavy_backends():
    code = (
        "import sys\n"
        "from mhctools import predictor_metadata\n"
        "for n in ('hlapollo', 'bigmhc-el', 'caphla-el', 'graph-pmhc', 'aegis', 'deepmhciipro'):\n"
        "    predictor_metadata(n)\n"
        "assert 'torch' not in sys.modules\n"
        "assert 'tensorflow' not in sys.modules\n"
    )
    proc = subprocess.run(
        [sys.executable, "-c", code],
        capture_output=True,
        text=True,
        check=False,
    )
    assert proc.returncode == 0, proc.stderr
