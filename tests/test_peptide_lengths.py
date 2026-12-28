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


"""
Class I predictors typically allow 8mer or longer peptides, whereas
NetMHCIIpan allows 9mer or longer. So far only MHCflurry has a max
length (of 15mer).
"""

import pytest

from mhctools import NetMHC, NetMHCIIpan
from mhctools.base_predictor import BasePredictor
from .common import eq_, assert_raises


@pytest.mark.requires_external_tool
def test_class2_9mer_success():
    ii_pan_predictor = NetMHCIIpan(alleles=["HLA-DRB1*01:01"])
    predictions = ii_pan_predictor.predict_peptides(["A" * 9])
    eq_(len(predictions), 1)

@pytest.mark.requires_external_tool
def test_class2_8mer_fails():
    ii_pan_predictor = NetMHCIIpan(alleles=["HLA-DRB1*01:01"])
    with assert_raises(ValueError):
        ii_pan_predictor.predict_peptides(["A" * 8])

@pytest.mark.requires_external_tool
def test_class1_8mer_success():
    netmhc = NetMHC(alleles=["HLA-A0201"])
    predictions = netmhc.predict_peptides(["A" * 8])
    eq_(len(predictions), 1)

@pytest.mark.requires_external_tool
def test_class1_7mer_failure():
    netmhc = NetMHC(alleles=["HLA-A0201"])
    with assert_raises(ValueError):
        netmhc.predict_peptides(["A" * 7])


def test_overlong_peptide_error_reports_maximum_bound():
    predictor = BasePredictor(
        alleles=["HLA-A*02:01"],
        default_peptide_lengths=[9],
        max_peptide_length=10)
    with pytest.raises(ValueError, match="must be at most 10"):
        predictor._check_peptide_inputs(["A" * 11])


# ── default_peptide_lengths=None is the documented default (#458) ──

def test_base_predictor_accepts_default_peptide_lengths_none():
    """The documented optional default must not raise during construction."""
    predictor = BasePredictor(alleles=["HLA-A*02:01"])
    assert predictor.default_peptide_lengths is None


def test_adapter_without_default_lengths_scores_supplied_peptides():
    """A custom adapter that only scores explicit peptides needs no defaults."""
    class _Adapter(BasePredictor):
        def predict_peptides(self, peptides):
            return list(peptides)

    adapter = _Adapter(alleles=["HLA-A*02:01"])
    eq_(adapter.predict_peptides(["SIINFEKL"]), ["SIINFEKL"])


def test_protein_scan_without_any_lengths_still_raises():
    """Dropping the constructor check must not weaken the protein-scan check."""
    predictor = BasePredictor(alleles=["HLA-A*02:01"])
    with pytest.raises(ValueError, match="peptide_lengths"):
        predictor.predict_proteins({"seq": "SIINFEKLQQ"})


def test_non_integer_default_peptide_lengths_still_rejected():
    with pytest.raises(TypeError):
        BasePredictor(alleles=["HLA-A*02:01"], default_peptide_lengths=["9"])


def test_scalar_default_peptide_length_still_wrapped():
    predictor = BasePredictor(alleles=["HLA-A*02:01"], default_peptide_lengths=9)
    eq_(predictor.default_peptide_lengths, [9])


# ── Class I 8-12mer defaults (#736) ──


def test_class1_predictors_default_to_8_through_12():
    import inspect

    from mhctools import (
        IedbNetMHCpan,
        ITCellCleavage,
        MHCflurry,
        MHCflurry_Affinity,
        MixMHCpred,
        NetMHCpan,
        NetMHCpan3,
        NetMHCpan4,
        NetMHCpan4_BA,
        NetMHCpan4_EL,
        NetMHCpan28,
        NetMHCpan41,
        NetMHCpan41_BA,
        NetMHCpan41_EL,
        NetMHCpan42,
        NetMHCpan42_BA,
        NetMHCpan42_EL,
        PRIME,
        RandomBindingPredictor,
    )
    from mhctools.base_commandline_predictor import BaseCommandlinePredictor
    from mhctools.base_predictor import DEFAULT_CLASS_I_PEPTIDE_LENGTHS
    from mhctools.netmhc_pan4_base import NetMHCpan4Base
    from mhctools.processing_predictor import ProcessingPredictor

    expected = (8, 9, 10, 11, 12)
    assert DEFAULT_CLASS_I_PEPTIDE_LENGTHS == expected

    signature_checked = [
        MHCflurry,
        MHCflurry_Affinity,
        NetMHCpan,
        NetMHCpan28,
        NetMHCpan3,
        NetMHCpan4Base,
        NetMHCpan4,
        NetMHCpan4_BA,
        NetMHCpan4_EL,
        NetMHCpan41,
        NetMHCpan41_BA,
        NetMHCpan41_EL,
        NetMHCpan42,
        NetMHCpan42_BA,
        NetMHCpan42_EL,
        IedbNetMHCpan,
        MixMHCpred,
        PRIME,
    ]
    for obj in signature_checked:
        default = inspect.signature(obj).parameters["default_peptide_lengths"].default
        assert tuple(default) == expected, f"{obj} default_peptide_lengths={default!r}"

    assert MixMHCpred(alleles=["HLA-A*02:01"]).default_peptide_lengths == list(expected)
    assert PRIME(alleles=["HLA-A*02:01"]).default_peptide_lengths == list(expected)
    assert RandomBindingPredictor().default_peptide_lengths == list(expected)
    assert ProcessingPredictor().default_peptide_lengths == list(expected)
    assert (
        ITCellCleavage("S").as_peptide_predictor().default_peptide_lengths
        == list(expected)
    )

    # BaseCommandlinePredictor defaults to 8-12 when None and clamps to max_peptide_length
    cmd_default = BaseCommandlinePredictor(
        program_name="true",
        alleles=["HLA-A*02:01"],
        parse_output_fn=lambda _: [],
        supported_alleles_flag=None,
        input_file_flag="-f",
        length_flag="-l",
        allele_flag="-a",
    )
    assert cmd_default.default_peptide_lengths == list(expected)

    cmd_clamped = BaseCommandlinePredictor(
        program_name="true",
        alleles=["HLA-A*02:01"],
        parse_output_fn=lambda _: [],
        supported_alleles_flag=None,
        input_file_flag="-f",
        length_flag="-l",
        allele_flag="-a",
        min_peptide_length=8,
        max_peptide_length=11,
    )
    assert cmd_clamped.default_peptide_lengths == [8, 9, 10, 11]


def test_legacy_class1_and_class2_defaults_remain_clamped():
    import inspect

    from mhctools import (
        Calis,
        IedbNetMHCcons,
        IedbSMM,
        IedbSMM_PMBEC,
        MixMHC2pred,
        NetMHC,
        NetMHC3,
        NetMHC4,
        NetMHCcons,
        NetMHCIIpan,
        NetMHCIIpan3,
        NetMHCIIpan4,
        NetMHCIIpan4_BA,
        NetMHCIIpan4_EL,
        NetMHCIIpan43,
        NetMHCIIpan43_BA,
        NetMHCIIpan43_EL,
        NetMHCstabpan,
        SMM,
        SMMPMBEC,
    )

    for obj in (NetMHC, NetMHC3, NetMHC4, NetMHCcons):
        default = inspect.signature(obj).parameters["default_peptide_lengths"].default
        assert tuple(default) == (9,), f"{obj} default_peptide_lengths={default!r}"

    for obj in (SMM, SMMPMBEC):
        inst = obj(alleles=["HLA-A*02:01"], program_name="true")
        assert inst.default_peptide_lengths == [9]

    for obj in (IedbNetMHCcons, IedbSMM, IedbSMM_PMBEC):
        default = inspect.signature(obj).parameters["default_peptide_lengths"].default
        assert tuple(default) == (8, 9, 10, 11)

    assert (
        tuple(inspect.signature(NetMHCstabpan).parameters["default_peptide_lengths"].default)
        == (8, 9, 10, 11, 12)
    )
    assert Calis().max_peptide_length == 11

    for obj in (
        NetMHCIIpan,
        NetMHCIIpan3,
        NetMHCIIpan4,
        NetMHCIIpan4_BA,
        NetMHCIIpan4_EL,
        NetMHCIIpan43,
        NetMHCIIpan43_BA,
        NetMHCIIpan43_EL,
    ):
        default = inspect.signature(obj).parameters["default_peptide_lengths"].default
        assert tuple(default) == (15, 16, 17, 18, 19, 20)

    assert (
        inspect.signature(MixMHC2pred).parameters["default_peptide_lengths"].default
        == (15,)
    )


def test_protein_scan_captures_12mer_neoantigen_by_default():
    # Regression for #736: COLO829 CDKN2A p.A68fs 12-mer AELLLLHGGAQL must be
    # emitted by default Class I protein scanning without explicit length args.
    from mhctools import ITCellCleavage, RandomBindingPredictor

    protein = "AAAELLLLHGGAQLGG"
    target_12mer = "AELLLLHGGAQL"

    binding_results = RandomBindingPredictor(alleles=["HLA-B*40:02"]).predict_proteins(
        {"CDKN2A": protein}
    )
    binding_peptides = {r.peptide for r in binding_results["CDKN2A"]}
    assert {len(p) for p in binding_peptides} == {8, 9, 10, 11, 12}
    assert target_12mer in binding_peptides

    cleavage_results = ITCellCleavage("S").as_peptide_predictor().predict_proteins(
        {"CDKN2A": protein}
    )
    cleavage_peptides = {r.peptide for r in cleavage_results["CDKN2A"]}
    assert {len(p) for p in cleavage_peptides} == {8, 9, 10, 11, 12}
    assert target_12mer in cleavage_peptides


def test_netcleave_default_protein_scan_lengths(tmp_path, monkeypatch):
    from mhctools.netcleave import NetCleave
    from tests.snapshot_fixtures import populate_snapshot

    checkout = tmp_path / "netcleave"
    checkout.mkdir()
    populate_snapshot(checkout, "netcleave")
    for mhc_class in ("I", "II"):
        model_dir = checkout / "data" / "models" / f"{mhc_class}_mass-spectrometry_HLA"
        model_dir.mkdir(parents=True, exist_ok=True)
        (model_dir / f"{mhc_class}_mass-spectrometry_HLA_model.h5").write_bytes(b"h5")

    protein = "AAAELLLLHGGAQLGGGGGGGGGG"
    for mhc_class, expected_lengths in (("I", {8, 9, 10, 11, 12}), ("II", {15})):
        predictor = NetCleave(mhc_class=mhc_class, netcleave_path=str(checkout))
        captured = []

        def fake_run(reqs, _captured=captured):
            _captured.extend(reqs)
            return [0.5] * len(reqs)

        monkeypatch.setattr(predictor, "_run_netcleave", fake_run)
        results = predictor.predict_proteins({"p": protein})
        observed_lengths = {len(r.peptide) for r in results["p"] if r.preds}
        assert observed_lengths == expected_lengths
        # Identical 7-aa C-terminal cleavage sites shared across lengths are
        # scored once in _run_netcleave and mapped back to every window length.
        assert len(captured) == len({req[2] for req in captured}) > 0
