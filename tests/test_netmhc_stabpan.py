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

import os

import pytest

from numpy.testing import assert_allclose
from mhctools import NetMHCstabpan
from mhctools.base_commandline_predictor import BaseCommandlinePredictor
from mhctools.binding_prediction_collection import BindingPredictionCollection


DEFAULT_ALLELE = 'HLA-A*02:01'

# Protein sequences to test with against known values of netMHCstabpan web server.
protein_sequences = [
    "ALDKNLHQL",
    "ALHEEVVCV",
    "ALPPTVYEV",
    "AVLGSFSYV",
    "EMASVLFKA",
]

web_server_predictions = [
    4.6393,
    10.6011,
    11.8201,
    4.6722,
    1.8404,
]

# REMINDER: a program called "netMHCstabpan" MUST be installed and working for
# this test suite to succeeed. Also all peptides must be the same length.


@pytest.mark.requires_external_tool
def test_netmhc_stabpan_accuracy():    
    # Check that the netMHCstabpan program is working and returning th eexpected outputs.
    predictor = NetMHCstabpan(
        alleles=[DEFAULT_ALLELE], program_name='netMHCstabpan')

    binding_predictions = predictor.predict_peptides(protein_sequences)
    stability_predictions = [p.score for p in binding_predictions]
    rank_predictions = [p.percentile_rank for p in binding_predictions]

    assert len(web_server_predictions) == len(binding_predictions)
    assert len(stability_predictions) == len(binding_predictions)

    for prank in rank_predictions:
        # Make sure that correct mapping is done by checking percentiles aren't above 100.
        assert prank < 100
    
    for i, (expected, actual) in enumerate(zip(web_server_predictions, stability_predictions)):
        # Check to make sure that the stability predictions are within 0.01 of the webserver values.
        # This could be the result of different versions of dependencies or the nature of the ANN itself.
        assert_allclose(expected, actual, atol=0.01, err_msg="Peptide %d: expected %f but got %f" % (i, expected, actual))


def test_netmhc_stabpan_groups_mixed_length_peptides(monkeypatch):
    def fake_collect(self, commands, input_filenames, temp_dir_list,
                     sequence_key_mapping=None):
        seen_groups = []
        for path in input_filenames:
            with open(path) as fd:
                seen_groups.append([line.strip() for line in fd])
            os.remove(path)
        for output_file in commands:
            output_file.close()
            os.remove(output_file.name)
        self.seen_groups = seen_groups
        return BindingPredictionCollection([])

    monkeypatch.setattr(
        BaseCommandlinePredictor,
        "_determine_supported_alleles",
        staticmethod(lambda command, flag: {"HLA-A02:01"}))
    monkeypatch.setattr(
        NetMHCstabpan,
        "run_commands_and_collect_predictions",
        fake_collect)
    monkeypatch.setattr(
        NetMHCstabpan,
        "_check_results",
        lambda self, binding_predictions, peptides, alleles: None)

    predictor = NetMHCstabpan(alleles=[DEFAULT_ALLELE])
    predictor.predict_peptides(["SIINFEKL", "SIINFEKLL", "SIINFEKLQY"])

    assert predictor.group_peptides_by_length is True
    assert sorted(predictor.seen_groups) == sorted([
        ["SIINFEKL"],
        ["SIINFEKLL"],
        ["SIINFEKLQY"],
    ])


_STABPAN_FIXTURE = "\n".join([
    "# NetMHCstabpan version 1.0",
    "-" * 100,
    " pos      HLA         peptide    Identity   Prediction  Thalf(h) %Rank_Stab",
    "-" * 100,
    "    0  HLA-A*02:01   AAAAAAAAAA   PEPLIST      0.075      0.27      19.00",
    "-" * 100,
])


def _zero_half_life_fixture():
    return "\n".join([
        "# NetMHCstabpan version 1.0",
        "-" * 100,
        " pos      HLA         peptide    Identity   Prediction  Thalf(h) %Rank_Stab",
        "-" * 100,
        "    0  HLA-A*02:01   AAAAAAAAAA   PEPLIST      0.000      0.00      99.00",
        "-" * 100,
    ])


def test_stability_value_is_half_life_in_hours():
    # Thalf(h) must reach `value`, the units-bearing field, because
    # Kind.pMHC_stability declares "hours" in VALUE_UNITS.
    from mhctools.parsing import parse_netmhcstabpan
    from mhctools.pred import Kind, value_unit

    predictions = parse_netmhcstabpan(_STABPAN_FIXTURE)
    assert len(predictions) == 1
    pred = predictions[0].to_pred(kind=Kind.pMHC_stability)
    assert pred.kind == Kind.pMHC_stability
    assert pred.value == 0.27
    assert pred.score == 0.27
    assert value_unit(pred.kind) == "hours"


def test_half_life_never_reaches_the_legacy_affinity_field():
    # Regression: `affinity` is documented as an IC50. A duration written
    # there silently changes units for every legacy consumer.
    from mhctools.binding_prediction_collection import BindingPredictionCollection
    from mhctools.parsing import parse_netmhcstabpan

    predictions = parse_netmhcstabpan(_STABPAN_FIXTURE)
    assert predictions[0].affinity is None

    frame = BindingPredictionCollection(predictions).to_dataframe()
    assert frame["affinity"].isna().all()
    # The half-life is still there, in the column that has always carried it.
    assert frame["score"].tolist() == [0.27]


def test_legacy_serialization_roundtrip_keeps_affinity_empty():
    from mhctools.binding_prediction import BindingPrediction
    from mhctools.parsing import parse_netmhcstabpan

    original = parse_netmhcstabpan(_STABPAN_FIXTURE)[0]
    restored = BindingPrediction.from_dict(original.to_dict())
    assert restored.affinity is None
    assert restored.score == 0.27


def test_best_by_value_finds_the_stability_half_life():
    from mhctools.parsing import parse_netmhcstabpan
    from mhctools.pred import Kind, PeptideResult

    pred = parse_netmhcstabpan(_STABPAN_FIXTURE)[0].to_pred(
        kind=Kind.pMHC_stability)
    result = PeptideResult(preds=(pred,))
    best = result.best_by_value(Kind.pMHC_stability)
    assert best is not None, "the registered max-value direction was unreachable"
    assert best.value == 0.27


def test_zero_half_life_is_kept_and_not_reconstructed_as_an_affinity():
    # A Thalf of 0 is a real reading of a very unstable complex, not a missing
    # IC50 to rebuild as 50000 ** (1 - score).
    from mhctools.parsing import parse_netmhcstabpan
    from mhctools.pred import Kind

    prediction = parse_netmhcstabpan(_zero_half_life_fixture())[0]
    assert prediction.affinity is None
    assert prediction.to_pred(kind=Kind.pMHC_stability).value == 0.0


def test_parse_netmhcstabpan_preserves_zero_based_offsets():
    from mhctools.parsing import parse_netmhcstabpan

    fasta_fixture = "\n".join([
        "# NetMHCstabpan version 1.0",
        "-" * 100,
        " pos      HLA         peptide         Identity       Pred     Thalf(h) %Rank_Stab BindLevel",
        "-" * 100,
        "    0  HLA-A*02:01    SIINFEKLL              p1      0.226       0.47      10.00",
        "    1  HLA-A*02:01    IINFEKLLA              p1      0.210       0.44      11.00",
        "    2  HLA-A*02:01    INFEKLLAA              p1      0.171       0.39      12.00",
        "-" * 100,
    ])
    predictions = parse_netmhcstabpan(fasta_fixture)
    assert [p.offset for p in predictions] == [0, 1, 2]
    assert parse_netmhcstabpan(_STABPAN_FIXTURE)[0].offset == 0


def test_parse_netmhcstabpan_raises_on_stdout_error():
    from mhctools.parsing import parse_netmhcstabpan

    error_stdout = (
        "# NetMHCstabpan version 1.0\n"
        "Error. NOT_AN_ALLELE cannot be found in hla_pseudo list\n"
    )
    with pytest.raises(ValueError, match="NetMHCstabpan failed"):
        parse_netmhcstabpan(error_stdout)


def test_netmhcstabpan_core_expansion_half_life_and_percentile_rank():
    import math
    from mhctools.netmhcstabpan import (
        expand_netmhcstabpan_cores,
        netmhcstabpan_half_life,
        netmhcstabpan_percentile_rank,
    )

    # 8-mer: 5 single-X insertions at positions 3..7 (matches DTU pep28mer).
    assert expand_netmhcstabpan_cores("SIINFEKL") == [
        "SIIXNFEKL",
        "SIINXFEKL",
        "SIINFXEKL",
        "SIINFEXKL",
        "SIINFEKXL",
    ]

    # 9-mer: identity.
    assert expand_netmhcstabpan_cores("ALDKNLHQL") == ["ALDKNLHQL"]

    # 10-mer and 12-mer: 6 contiguous deletions (matches DTU pep2lmer).
    assert expand_netmhcstabpan_cores("ABCDEFGHIJ") == [
        "ABCEFGHIJ",
        "ABCDFGHIJ",
        "ABCDEGHIJ",
        "ABCDEFHIJ",
        "ABCDEFGIJ",
        "ABCDEFGHJ",
    ]
    cores12 = expand_netmhcstabpan_cores("ABCDEFGHIJKL")
    assert len(cores12) == 6
    assert all(len(c) == 9 for c in cores12)
    assert cores12[0] == "ABCGHIJKL"
    assert cores12[-1] == "ABCDEFGHL"

    # 15-mer also expands cleanly into 6 9-mer cores.
    cores15 = expand_netmhcstabpan_cores("ALDKNLHQLAAAAAA")
    assert len(cores15) == 6 and all(len(c) == 9 for c in cores15)

    with pytest.raises(ValueError, match="length >= 8"):
        expand_netmhcstabpan_cores("SIINFEK")

    # Half-life transform: -1 / log2(pred).
    assert netmhcstabpan_half_life(0.0) == 0.0
    assert netmhcstabpan_half_life(-0.1) == 0.0
    assert netmhcstabpan_half_life(0.5) == pytest.approx(1.0)
    assert netmhcstabpan_half_life(0.861217) == pytest.approx(4.6393, abs=1e-4)
    assert math.isfinite(netmhcstabpan_half_life(1.0))

    # Stepwise %Rank_Stab lookup (strict pred > knot_score; 50.0 fallback).
    knots = ((0.5, 0.90), (2.0, 0.70), (10.0, 0.25))
    assert netmhcstabpan_percentile_rank(0.95, knots) == 0.5
    assert netmhcstabpan_percentile_rank(0.90, knots) == 2.0
    assert netmhcstabpan_percentile_rank(0.50, knots) == 10.0
    assert netmhcstabpan_percentile_rank(0.10, knots) == 50.0
    assert netmhcstabpan_percentile_rank(0.50, None) is None


def _make_fake_netmhcstabpan_tree(tmp_path):
    """Build a synthetic NetMHCstabpan 1.0 tree whose outer driver fails loudly
    if invoked while bin/nnlinplayer works and exits with code 1 (matching DTU)."""
    import sys
    from mhctools.dtu import host_platform

    install_dir = tmp_path / "netmhcstabpan_install"
    root = install_dir / "netMHCstabpan-1.0"
    plat = host_platform("netmhcstabpan")
    rdir = root / plat
    bin_dir = rdir / "bin"
    data_dir = root / "data"
    syn_dir = data_dir / "syn"
    thr_dir = data_dir / "threshold"
    bin_dir.mkdir(parents=True)
    syn_dir.mkdir(parents=True)
    thr_dir.mkdir(parents=True)
    (rdir / "data").symlink_to("../data")

    pseq_a02 = "YFAMYGEKVAHTHVDTLYVRYHYYTWAVLAYTWY"
    pseq_b07 = "YYSEYRNIYAQTDESNLYLSYDYYTWAERAYEWY"
    (data_dir / "MHC_pseudo.dat").write_text(
        f"# commented entry\n"
        f"HLA-A02:01 {pseq_a02}\n"
        f"HLA-B07:02 {pseq_b07}\n",
        encoding="ascii",
    )
    (syn_dir / "synaps").write_text("SYNAPS_FIXTURE\n", encoding="ascii")
    for pseq in (pseq_a02, pseq_b07):
        (thr_dir / f"{pseq}.thr").write_text(
            "0.50 AAAAAAAAA 0.850\n"
            "2.00 CCCCCCCCC 0.550\n"
            "10.00 DDDDDDDDD 0.200\n",
            encoding="ascii",
        )

    # Outer driver intentionally fails if called without extra_flags; echoes
    # a single valid row when called with -ia so extra_flags fallback is testable.
    outer = bin_dir / "netMHCstabpan"
    outer.write_text(
        f"#!{sys.executable}\n"
        "import sys\n"
        "if '-listMHC' in sys.argv:\n"
        "    print('HLA-A02:01')\n"
        "    print('HLA-B07:02')\n"
        "    sys.exit(0)\n"
        "if '-ia' not in sys.argv:\n"
        "    sys.stderr.write('outer netMHCstabpan should not be called directly\\n')\n"
        "    sys.exit(99)\n"
        "fidx = sys.argv.index('-f') + 1\n"
        "peps = [l.strip() for l in open(sys.argv[fidx]) if l.strip()]\n"
        "print('# NetMHCstabpan version 1.0')\n"
        "print('-' * 80)\n"
        "print(' pos HLA peptide Identity Prediction Thalf(h) %Rank_Stab')\n"
        "print('-' * 80)\n"
        "for i, p in enumerate(peps):\n"
        "    print(f'{i:4d} HLA-A*02:01 {p} PEPLIST 0.700 1.94 2.00')\n"
        "print('-' * 80)\n",
        encoding="utf-8",
    )
    outer.chmod(0o755)

    # Fake nnlinplayer: validates 43-aa <9mer_core><34aa_pseudo> lines,
    # emits deterministic scores in (0.1, 0.92), and exits with code 1 like DTU's binary.
    nnlinplayer = bin_dir / "nnlinplayer"
    nnlinplayer.write_text(
        f"#!{sys.executable}\n"
        "import sys\n"
        "assert '-seqinp' in sys.argv and '-px' in sys.argv and '-s' in sys.argv\n"
        "dat_path = sys.argv[sys.argv.index('-s') + 1]\n"
        "lines = [l.strip() for l in open(dat_path) if l.strip()]\n"
        "print(f'# Nlines {len(lines)} processed')\n"
        "for line in lines:\n"
        "    assert len(line) == 43, f'bad 0.dat line length {len(line)}: {line!r}'\n"
        "    core, pseudo = line[:9], line[9:]\n"
        "    val = 0.25 + ((sum(ord(c) for c in core) + ord(pseudo[2])) % 65) / 100.0\n"
        "    print(f'{val:.6f}')\n"
        "sys.exit(1)\n",
        encoding="utf-8",
    )
    nnlinplayer.chmod(0o755)

    # Managed DTU launcher in sibling bin/ directory.
    managed_bin = install_dir / "bin"
    managed_bin.mkdir()
    launcher = managed_bin / "netMHCstabpan"
    launcher.write_text(
        f"#!{sys.executable}\n"
        f"# setenv NMHOME \"$0:h/../netMHCstabpan-1.0\"\n"
        "import os, subprocess, sys\n"
        f"sys.exit(subprocess.call([{str(outer)!r}, *sys.argv[1:]]))\n",
        encoding="utf-8",
    )
    launcher.chmod(0o755)
    # Also write a tcsh-style launcher at root/netMHCstabpan for NMHOME parsing test.
    tcsh_launcher = root / "netMHCstabpan"
    tcsh_launcher.write_text(
        "#!/bin/tcsh -f\n"
        'setenv NMHOME "$0:h"\n'
        "exit 99\n",
        encoding="ascii",
    )
    tcsh_launcher.chmod(0o755)
    return launcher, tcsh_launcher, root


def test_netmhcstabpan_direct_nnlinplayer_end_to_end_and_extra_flags_fallback(tmp_path):
    """Direct nnlinplayer bypasses glibc 2.41 0.dat bug across 8-15mers, handles
    nnlinplayer's exit-code-1 quirk, and falls back when extra_flags are passed (#998)."""
    from mhctools.netmhcstabpan import (
        expand_netmhcstabpan_cores,
        netmhcstabpan_half_life,
        resolve_netmhcstabpan_layout,
    )
    from mhctools.pred import Kind

    launcher, tcsh_launcher, root = _make_fake_netmhcstabpan_tree(tmp_path)
    layout1 = resolve_netmhcstabpan_layout(str(launcher))
    layout2 = resolve_netmhcstabpan_layout(str(tcsh_launcher))
    assert layout1 is not None and layout2 is not None
    assert layout1.nnlinplayer == layout2.nnlinplayer

    # Works even when the outer launcher is broken (tcsh_launcher exits 99 if called!).
    pred = NetMHCstabpan(
        alleles=["HLA-A*02:01", "HLA-B*07:02"],
        program_name=str(tcsh_launcher),
        num_workers=2,
    )
    peps = [
        "SIINFEKL",          # 8-mer
        "ALDKNLHQL",         # 9-mer
        "ELAGIGILTV",        # 10-mer
        "GILGFVFTLAA",       # 11-mer
        "ALHEEVVCVAAA",      # 12-mer
        "ALDKNLHQLAAAAAA",   # 15-mer
    ]
    results = pred.predict(peps)
    assert len(results) == len(peps)
    pseq_a02 = "YFAMYGEKVAHTHVDTLYVRYHYYTWAVLAYTWY"
    for pep, res in zip(peps, results, strict=True):
        assert len(res.preds) == 2
        a02_pred = next(p for p in res.preds if p.allele == "HLA-A*02:01")
        b07_pred = next(p for p in res.preds if p.allele == "HLA-B*07:02")
        assert a02_pred.kind == Kind.pMHC_stability
        assert a02_pred.value == a02_pred.score
        cores = expand_netmhcstabpan_cores(pep)
        expected_raw = sum(
            round(0.25 + ((sum(ord(c) for c in core) + ord(pseq_a02[2])) % 65) / 100.0, 6)
            for core in cores
        ) / len(cores)
        assert a02_pred.value == pytest.approx(netmhcstabpan_half_life(expected_raw), abs=1e-5)
        assert a02_pred.percentile_rank in (0.5, 2.0, 10.0, 50.0)
        assert a02_pred.value != pytest.approx(b07_pred.value)

    # predict_peptides preserves duplicate occurrences and keeps affinity=None.
    coll = pred.predict_peptides(["ALDKNLHQL", "SIINFEKL", "ALDKNLHQL"])
    assert len(coll) == 6
    assert all(bp.affinity is None for bp in coll)

    # predict_pairs supports mixed alleles and skip_unsupported=True.
    pair_res = pred.predict_pairs(
        [("SIINFEKL", "HLA-A*02:01"), ("ALDKNLHQL", "HLA-C*07:02"), ("ELAGIGILTV", "HLA-B*07:02")],
        skip_unsupported=True,
    )
    assert pair_res[0] is not None and pair_res[0].stability.allele == "HLA-A*02:01"
    assert pair_res[1] is None
    assert pair_res[2] is not None and pair_res[2].stability.allele == "HLA-B*07:02"

    # predict_proteins restores source_sequence_name and 0-based offsets.
    prot = pred.predict_proteins({"P1": "AAALDKNLHQLGG"}, peptide_lengths=[9])
    assert len(prot["P1"]) == 5
    assert [r.preds[0].offset for r in prot["P1"]] == [0, 1, 2, 3, 4]
    assert all(r.preds[0].source_sequence_name == "P1" for r in prot["P1"])

    # extra_flags=["-ia"] bypasses direct nnlinplayer and delegates to outer driver.
    pred_ia = NetMHCstabpan(
        alleles=["HLA-A*02:01"],
        program_name=str(launcher),
        extra_flags=["-ia"],
    )
    assert pred_ia._can_use_direct_nnlinplayer() is False
    ia_res = pred_ia.predict(["ALDKNLHQL"])
    assert ia_res[0].stability.value == pytest.approx(1.94)


def test_netmhcstabpan_subprocess_guard_rejects_glibc_constant_corruption():
    """Subprocess fallback raises on constant non-zero scores from glibc 2.41 0.dat UB (#998)."""
    from mhctools.binding_prediction import BindingPrediction
    from mhctools.netmhcstabpan import _check_subprocess_glibc_corruption

    corrupted = [
        BindingPrediction(
            source_sequence_name="seq",
            offset=0,
            peptide=pep,
            allele="HLA-A*02:01",
            affinity=None,
            score=0.41,
            percentile_rank=12.0,
            prediction_method_name="netMHCstabpan",
        )
        for pep in ("SIINFEKL", "GILGFVFT", "NLVPMVAT", "ALHEEVVC", "EMASVLFK")
    ]
    with pytest.raises(RuntimeError, match="glibc 2.41"):
        _check_subprocess_glibc_corruption(corrupted)

    # Distinct scores pass cleanly.
    healthy = [
        BindingPrediction(
            source_sequence_name="seq",
            offset=0,
            peptide=pep,
            allele="HLA-A*02:01",
            affinity=None,
            score=0.2 + 0.5 * idx,
            percentile_rank=10.0 - idx,
            prediction_method_name="netMHCstabpan",
        )
        for idx, pep in enumerate(("SIINFEKL", "GILGFVFT", "NLVPMVAT", "ALHEEVVC", "EMASVLFK"))
    ]
    _check_subprocess_glibc_corruption(healthy)

    # All-zero unstable batch does not false-positive.
    all_zero = [
        BindingPrediction(
            source_sequence_name="seq",
            offset=0,
            peptide=pep,
            allele="HLA-A*02:01",
            affinity=None,
            score=0.0,
            percentile_rank=50.0,
            prediction_method_name="netMHCstabpan",
        )
        for pep in ("SIINFEKL", "GILGFVFT", "NLVPMVAT", "ALHEEVVC", "EMASVLFK")
    ]
    _check_subprocess_glibc_corruption(all_zero)
