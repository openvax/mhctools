import pytest

from mhctools.base_commandline_predictor import BaseCommandlinePredictor

from mhctools import (
    NetMHCpan4,
    NetMHCpan4_BA,
    NetMHCpan4_EL,
    NetMHCpan41,
    NetMHCpan41_BA,
    NetMHCpan41_EL,
    NetMHCpan42,
    NetMHCpan42_BA,
    NetMHCpan42_EL,
)
from mhctools.pred import Kind


@pytest.fixture(autouse=True)
def fake_supported_alleles(monkeypatch):
    monkeypatch.setattr(
        BaseCommandlinePredictor,
        "_determine_supported_alleles",
        staticmethod(lambda command, flag: ["HLA-A*02:01"]))


@pytest.mark.parametrize("cls, kinds", [
    (NetMHCpan4, {Kind.pMHC_affinity}),
    (NetMHCpan41, {Kind.pMHC_affinity, Kind.pMHC_presentation}),
    (NetMHCpan42, {Kind.pMHC_affinity, Kind.pMHC_presentation}),
])
def test_kind_support_by_mode(cls, kinds):
    predictor = cls(alleles=["HLA-A*02:01"], program_name="true")
    assert set(predictor.kind_support()) == kinds
    el = cls(alleles=["HLA-A*02:01"], program_name="true", mode="elution_score")
    assert set(el.kind_support()) == {Kind.pMHC_presentation}


@pytest.mark.parametrize("cls", [NetMHCpan4, NetMHCpan41, NetMHCpan42])
def test_mode_sets_ba_flag_and_rejects_unknown(cls):
    assert "-BA" in cls(alleles=["HLA-A*02:01"], program_name="true").extra_flags
    with pytest.raises(ValueError):
        cls(alleles=["HLA-A*02:01"], program_name="true", mode="bogus")


@pytest.mark.parametrize("cls, expected_mode, expects_ba", [
    (NetMHCpan4_EL, "elution_score", False),
    (NetMHCpan4_BA, "binding_affinity", True),
    (NetMHCpan41_EL, "elution_score", False),
    (NetMHCpan41_BA, "binding_affinity", True),
    (NetMHCpan42_EL, "elution_score", False),
    (NetMHCpan42_BA, "binding_affinity", True),
])
def test_mode_subclasses_forward_batching_and_extra_flags(cls, expected_mode, expects_ba):
    predictor = cls(
        alleles=["HLA-A*02:01"],
        program_name="true",
        extra_flags=("-inptype", "1"),
        max_peptides_per_file=250,
        max_alleles_per_command=2,
    )
    assert predictor.mode == expected_mode
    assert predictor.max_peptides_per_file == 250
    assert predictor.max_alleles_per_command == 2
    assert ("-BA" in predictor.extra_flags) is expects_ba
    assert "-inptype" in predictor.extra_flags

    predictor_none_flags = cls(
        alleles=["HLA-A*02:01"],
        program_name="true",
        extra_flags=None,
    )
    assert ("-BA" in predictor_none_flags.extra_flags) is expects_ba


@pytest.mark.parametrize("cls, expected_mode, expects_ba", [
    (NetMHCpan4_EL, "elution_score", False),
    (NetMHCpan4_BA, "binding_affinity", True),
    (NetMHCpan41_EL, "elution_score", False),
    (NetMHCpan41_BA, "binding_affinity", True),
    (NetMHCpan42_EL, "elution_score", False),
    (NetMHCpan42_BA, "binding_affinity", True),
])
def test_mode_subclasses_accept_positional_extra_flags_and_reject_mode(
        cls, expected_mode, expects_ba):
    predictor = cls(
        ["HLA-A*02:01"],
        (9,),
        "true",
        -1,
        ["-inptype", "1"],
    )
    assert predictor.mode == expected_mode
    assert ("-BA" in predictor.extra_flags) is expects_ba
    assert "-inptype" in predictor.extra_flags
    assert "1" in predictor.extra_flags

    with pytest.raises(TypeError):
        cls(alleles=["HLA-A*02:01"], program_name="true", mode=expected_mode)
