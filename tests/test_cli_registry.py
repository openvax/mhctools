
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

from argparse import ArgumentTypeError, Namespace

import pytest

from mhctools.cli import mhc_predictors, make_mhc_arg_parser, predictors_from_args, _cls_accepts
from mhctools.cli.args import (
    _parse_predictor_names,
    _build_predictor,
    mhc_binding_predictor_from_args,
)
from mhctools.bigmhc import BigMHC, BigMHC_EL, BigMHC_IM
from mhctools.caphla import CapHLA, CapHLA_BA, CapHLA_EL
from mhctools.random_predictor import RandomBindingPredictor
from mhctools.pepsickle import Pepsickle


# ── Registry completeness ──────────────────────────────────────────

def test_all_models_in_registry():
    """Verify all major model classes are available via CLI."""
    expected = [
        "netmhcpan42", "netmhcpan42-ba", "netmhcpan42-el",
        "netmhciipan43", "netmhciipan43-ba", "netmhciipan43-el",
        "bigmhc", "bigmhc-el", "bigmhc-im",
        "caphla", "caphla-ba", "caphla-el",
        "netmhcstabpan", "netchop", "pepsickle",
        # legacy entries that should still be present
        "netmhcpan", "netmhcpan4", "netmhcpan41",
        "netmhciipan", "netmhciipan4",
        "mhcflurry", "mixmhcpred", "random",
    ]
    for name in expected:
        assert name in mhc_predictors, f"{name} missing from mhc_predictors registry"


def test_deferred_registry_retains_function_and_partial_factory_identity():
    from mhctools import NetMHCpan, NetMHCpan4_BA
    assert mhc_predictors["netmhcpan"] is NetMHCpan
    assert mhc_predictors["netmhcpan4-ba"] is NetMHCpan4_BA


# Predictor classes that are public but deliberately absent from the
# --mhc-predictor registry, each with the interface that does serve them.
_UNREGISTERED_BY_DESIGN = {
    # Base classes, not concrete models.
    "ProcessingPredictor",
    "ProteasomePredictor",
    # A result container that forwards predict(), not a model.
    "MultiSample",
    # pMHC:TCR predictors need a TCR argument --mhc-predictor cannot supply;
    # they are served by the `mixtcrpred` subcommand.
    "MixTCRpred",
    "NetTCR",
    "Tulip",
    # Enzyme cleavage models, served by the `cleavage` subcommand via
    # mhctools.peptidases.cleavage_models().
    "DPP4qPISA",
    # Enzyme-centered Python facade returns mixed cleavage and assay results;
    # it does not implement the MHC predictor registry's result contract.
    "EnzymePredictor",
    "DPP4",
    "FAP",
    "ERAMERCleavage",
    "ITCellCleavage",
    "PhageScout",
    # Whole-substrate results and ensembles, served by `mhctools cleavenet`.
    "CleaveNet",
    # Paired SNV (mut_peptide, ref_peptide) immunogenicity predictor requires
    # wildtype reference peptides that --mhc-predictor cannot supply.
    "NeoAgGBM",
    # Alignment-based foreignness/dissimilarity predictors require an explicit
    # reference epitope/proteome corpus (reference_peptides / reference_fasta).
    "IEDBForeignness",
    "SelfDissimilarity",
    # Repitope requires an optional Docker/R+Java backend or precomputed score
    # table artifact that --mhc-predictor cannot supply.
    "Repitope",
}


def _registered_classes():
    """(module, class name) for every registry entry, without resolving lazies."""
    from mhctools.cli.args import _LazyPredictor
    registered = set()
    for value in mhc_predictors.values():
        if isinstance(value, _LazyPredictor):
            registered.add(("mhctools" + value._module_name, value._class_name))
        else:
            registered.add((value.__module__, value.__name__))
    return registered


def test_every_public_predictor_is_registered():
    """Every public predictor class must be selectable by name.

    topiary and other downstream callers resolve models through
    mhc_predictors, so a wrapper that is exported but unregistered is
    unreachable by name downstream (#319). The registry is a literal dict
    maintained beside the exports, so without this test it silently drifts
    every time a wrapper lands.
    """
    import inspect

    import mhctools

    registered = _registered_classes()
    missing = []
    for name in mhctools.__all__:
        obj = getattr(mhctools, name, None)
        if not inspect.isclass(obj):
            continue
        if not any(
                callable(getattr(obj, method, None))
                for method in ("predict", "predict_peptides")):
            continue
        if obj.__name__ in _UNREGISTERED_BY_DESIGN:
            continue
        if (obj.__module__, obj.__name__) not in registered:
            missing.append(name)
    assert not missing, (
        "public predictor(s) missing from mhc_predictors: %s. Add a registry "
        "key, or add the class to _UNREGISTERED_BY_DESIGN with the interface "
        "that serves it." % ", ".join(sorted(missing)))


def test_whole_peptide_predictors_registered():
    """PeptiVerse and PlifePred2 resolve by name (#319)."""
    from mhctools import PeptiVerse, PlifePred2
    assert mhc_predictors["peptiverse"] == PeptiVerse
    assert mhc_predictors["plifepred2"] == PlifePred2
    eq = _parse_predictor_names("PeptiVerse,PlifePred2")
    assert eq == ["peptiverse", "plifepred2"]


# ── BigMHC_EL / BigMHC_IM subclass registry entries ───────────────

def test_bigmhc_el_maps_to_subclass():
    assert mhc_predictors["bigmhc-el"] == BigMHC_EL


def test_bigmhc_im_maps_to_subclass():
    assert mhc_predictors["bigmhc-im"] == BigMHC_IM


def test_bigmhc_maps_to_base():
    assert mhc_predictors["bigmhc"] == BigMHC


@pytest.mark.parametrize("factory,mode", [(BigMHC_EL, "im"), (BigMHC_IM, "el")])
def test_bigmhc_fixed_mode_rejects_override(factory, mode):
    with pytest.raises(TypeError, match="mode"):
        factory(alleles=["HLA-A*02:01"], mode=mode)


def test_caphla_registry_entries():
    assert mhc_predictors["caphla"] == CapHLA
    assert mhc_predictors["caphla-ba"] == CapHLA_BA
    assert mhc_predictors["caphla-el"] == CapHLA_EL


def test_caphla_mode_subclasses():
    assert issubclass(CapHLA_BA, CapHLA)
    assert issubclass(CapHLA_EL, CapHLA)


# ── _cls_accepts introspection ─────────────────────────────────────

def test_cls_accepts_bigmhc_path():
    assert _cls_accepts(BigMHC, "bigmhc_path") is True
    assert _cls_accepts(BigMHC_EL, "bigmhc_path") is True
    assert _cls_accepts(BigMHC_IM, "bigmhc_path") is True


def test_cls_accepts_caphla_path():
    assert _cls_accepts(CapHLA, "caphla_path") is True
    assert _cls_accepts(CapHLA_BA, "caphla_path") is True
    assert _cls_accepts(CapHLA_EL, "caphla_path") is True


def test_cls_accepts_bigmhc_rejects_program_name():
    assert _cls_accepts(BigMHC, "program_name") is False


def test_cls_accepts_bigmhc_rejects_default_peptide_lengths():
    assert _cls_accepts(BigMHC, "default_peptide_lengths") is False
    assert _cls_accepts(BigMHC_EL, "default_peptide_lengths") is False


def test_cls_accepts_random_default_peptide_lengths():
    assert _cls_accepts(RandomBindingPredictor, "default_peptide_lengths") is True


def test_cls_accepts_random_rejects_bigmhc_path():
    assert _cls_accepts(RandomBindingPredictor, "bigmhc_path") is False


def test_cls_accepts_pepsickle_rejects_alleles():
    assert _cls_accepts(Pepsickle, "alleles") is False


def test_cls_accepts_pepsickle_accepts_dpl():
    assert _cls_accepts(Pepsickle, "default_peptide_lengths") is True


# ── _parse_predictor_names ─────────────────────────────────────────

def test_parse_predictor_names_single():
    assert _parse_predictor_names("random") == ["random"]


def test_parse_predictor_names_comma_separated():
    result = _parse_predictor_names("random,bigmhc,pepsickle")
    assert result == ["random", "bigmhc", "pepsickle"]


def test_parse_predictor_names_strips_whitespace():
    result = _parse_predictor_names("  random , bigmhc ")
    assert result == ["random", "bigmhc"]


def test_parse_predictor_names_case_insensitive():
    result = _parse_predictor_names("Random,BIGMHC")
    assert result == ["random", "bigmhc"]


def test_parse_predictor_names_unknown_raises():
    with pytest.raises(ArgumentTypeError, match="Unknown predictor"):
        _parse_predictor_names("nonexistent")


# ── Argparser construction ─────────────────────────────────────────

def test_parser_single_predictor():
    parser = make_mhc_arg_parser()
    args = parser.parse_args(["--mhc-predictor", "random", "--mhc-alleles", "HLA-A*02:01"])
    # nargs="+" with type that returns list → list of lists
    assert args.mhc_predictor == [["random"]]


def test_parser_multiple_space_separated():
    parser = make_mhc_arg_parser()
    args = parser.parse_args([
        "--mhc-predictor", "random", "bigmhc",
        "--mhc-alleles", "HLA-A*02:01",
    ])
    assert args.mhc_predictor == [["random"], ["bigmhc"]]


def test_parser_comma_separated():
    parser = make_mhc_arg_parser()
    args = parser.parse_args([
        "--mhc-predictor", "random,bigmhc",
        "--mhc-alleles", "HLA-A*02:01",
    ])
    assert args.mhc_predictor == [["random", "bigmhc"]]


def test_parser_mixed_space_and_comma():
    parser = make_mhc_arg_parser()
    args = parser.parse_args([
        "--mhc-predictor", "random,bigmhc", "pepsickle",
        "--mhc-alleles", "HLA-A*02:01",
    ])
    assert args.mhc_predictor == [["random", "bigmhc"], ["pepsickle"]]


# ── _build_predictor kwarg filtering ──────────────────────────────

def _stub_args(**overrides):
    defaults = dict(
        mhc_predictor=None,
        mhc_alleles="HLA-A*02:01",
        mhc_alleles_file=None,
        mhc_peptide_lengths=None,
        mhc_epitope_lengths=None,
        mhc_predictor_models_path=None,
        mhc_predictor_path=None,
    )
    defaults.update(overrides)
    return Namespace(**defaults)


def test_build_predictor_skips_dpl_for_bigmhc():
    """BigMHC doesn't accept default_peptide_lengths; should not receive it."""
    args = _stub_args()
    pred = _build_predictor(
        RandomBindingPredictor, "random",
        alleles=["HLA-A*02:01"], peptide_lengths=[9, 10], args=args)
    assert pred.default_peptide_lengths == [9, 10]

    # Use an explicit missing path: a real checkout may be installed locally.
    # BigMHC would TypeError if dpl were passed; FileNotFoundError means it got
    # through kwarg filtering and failed on path lookup.
    args.mhc_predictor_path = "/nonexistent/mhctools-test-bigmhc"
    with pytest.raises(FileNotFoundError):
        _build_predictor(
            BigMHC, "bigmhc",
            alleles=["HLA-A*02:01"], peptide_lengths=[9, 10], args=args)


def test_build_predictor_bigmhc_path_mapping():
    """--mhc-predictor-path should map to bigmhc_path for BigMHC."""
    args = _stub_args(mhc_predictor_path="/some/path")
    with pytest.raises(FileNotFoundError):
        _build_predictor(
            BigMHC_EL, "bigmhc-el",
            alleles=["HLA-A*02:01"], peptide_lengths=None, args=args)


def test_build_predictor_caphla_path_mapping():
    """--mhc-predictor-path should map to caphla_path for CapHLA."""
    args = _stub_args(mhc_predictor_path="/some/path")
    with pytest.raises(FileNotFoundError):
        _build_predictor(
            CapHLA, "caphla",
            alleles=["HLA-A*02:01"], peptide_lengths=None, args=args)


def test_build_predictor_skips_alleles_for_pepsickle():
    """Pepsickle doesn't accept alleles; should not receive them."""
    args = _stub_args()
    pred = _build_predictor(
        Pepsickle, "pepsickle",
        alleles=["HLA-A*02:01"], peptide_lengths=[9], args=args)
    assert pred is not None


# ── predictors_from_args (full integration) ────────────────────────

def _make_args(predictor_tokens, **overrides):
    """Build a Namespace matching what argparse produces with nargs='+' type."""
    names = []
    for tok in predictor_tokens:
        names.append(_parse_predictor_names(tok))
    defaults = dict(
        mhc_predictor=names,
        mhc_alleles="HLA-A*02:01",
        mhc_alleles_file=None,
        mhc_peptide_lengths=None,
        mhc_epitope_lengths=None,
        mhc_predictor_models_path=None,
        mhc_predictor_path=None,
    )
    defaults.update(overrides)
    return Namespace(**defaults)


def test_predictors_from_args_single():
    args = _make_args(["random"])
    result = predictors_from_args(args)
    assert len(result) == 1
    assert isinstance(result[0], RandomBindingPredictor)


def test_predictors_from_args_multiple():
    args = _make_args(["random", "random"])
    result = predictors_from_args(args)
    assert len(result) == 2
    assert all(isinstance(r, RandomBindingPredictor) for r in result)


def test_predictors_from_args_comma_separated():
    args = _make_args(["random,random"])
    result = predictors_from_args(args)
    assert len(result) == 2


def test_predictors_from_args_no_allele_predictor():
    """Processing predictors should not require alleles."""
    args = _make_args(["pepsickle"], mhc_alleles="")
    result = predictors_from_args(args)
    assert len(result) == 1
    assert isinstance(result[0], Pepsickle)


def test_predictors_from_args_mixed_allele_and_no_allele():
    """Alleles should be fetched when at least one predictor needs them."""
    args = _make_args(["random,pepsickle"])
    result = predictors_from_args(args)
    assert len(result) == 2
    assert isinstance(result[0], RandomBindingPredictor)
    assert isinstance(result[1], Pepsickle)


def test_predictors_from_args_peptide_lengths_only_where_accepted():
    """default_peptide_lengths passed to random, skipped for bigmhc."""
    args = _make_args(["random"], mhc_peptide_lengths=[8, 9])
    result = predictors_from_args(args)
    assert result[0].default_peptide_lengths == [8, 9]


def test_predictors_from_args_bigmhc_path():
    args = _make_args(["bigmhc-el"], mhc_predictor_path="/some/path")
    with pytest.raises(FileNotFoundError):
        predictors_from_args(args)


# ── mhc_binding_predictor_from_args (legacy compat) ───────────────

def test_legacy_binding_predictor_single():
    args = _make_args(["random"])
    result = mhc_binding_predictor_from_args(args)
    assert isinstance(result, RandomBindingPredictor)


def test_legacy_binding_predictor_rejects_multiple():
    args = _make_args(["random", "random"])
    with pytest.raises(ValueError, match="exactly one"):
        mhc_binding_predictor_from_args(args)


def test_netcleave_family_registered():
    from mhctools import NetCleave, NetCleave_I, NetCleave_II
    assert mhc_predictors["netcleave"] == NetCleave
    assert mhc_predictors["netcleave-i"] == NetCleave_I
    assert mhc_predictors["netcleave-ii"] == NetCleave_II


def test_legacy_cli_rejects_new_model_only_predictor():
    # New-model-only predictors (predict() but no predict_peptides) must give a
    # clear "use predict-table" error on the legacy CLI, not an AttributeError.
    from mhctools.cli.script import _run_single_predictor

    class _NewModelOnly:
        def predict(self, peptides):
            return []

    with pytest.raises(ValueError, match="predict-table"):
        _run_single_predictor(_NewModelOnly(), Namespace())


def test_whole_peptide_predictor_directs_to_predict_table():
    """PeptiVerse has no protein-scan path; the legacy CLI must say so (#319)."""
    from mhctools.cli.script import _run_single_predictor
    from mhctools import PeptiVerse

    predictor = PeptiVerse.__new__(PeptiVerse)  # no artifacts needed for the guard
    with pytest.raises(ValueError, match="predict-table"):
        _run_single_predictor(predictor, Namespace())
