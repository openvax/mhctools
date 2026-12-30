"""Release selection and output alignment without a licensed installation."""

from pathlib import Path
import sys

import pandas as pd
import pytest

from mhctools import Panel, annotate_table, predictor_metadata
from mhctools.cli.annotate_table import main as predict_table
from mhctools.cli.args import make_mhc_arg_parser, predictors_from_args
from mhctools.cli.script import main
from mhctools.parsing import parse_netmhciipan_stdout, parse_netmhciipan_to_preds


@pytest.fixture
def bundle(tmp_path, monkeypatch):
    """Replay the bundle's basename dispatch and read-only input directory contract."""
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    script = tmp_path / "run-pan-release"
    script.write_text(f"#!{sys.executable}\n" + """
from pathlib import Path
import os
import sys

name = Path(sys.argv[0]).name
tool, version, *_ = name.split('-')
print('#', tool, 'version', version)
first = tool == 'netMHCpan'
if '-listMHC' in sys.argv or '-list' in sys.argv:
    print('HLA-A02:01' if first else 'DRB1_0101')
    sys.exit()
work = Path(os.environ['NETMHC_BUNDLE_INPUT_DIR'])
source = Path(sys.argv[sys.argv.index('-f') + 1])
assert not source.is_absolute() and work.samefile(Path.cwd())
assert list(work.iterdir()) == [work / source] and '-tdir' not in sys.argv
with (Path(__file__).resolve().parent / 'calls').open('a') as log:
    print(name, work, file=log)
context = '-context' in sys.argv
ba = '-BA' in sys.argv
print('# Prediction Mode: EL' + ('+BA' if ba else '') + (' with Context' if context else ''))
allele = 'HLA-A*02:01' if first else 'DRB1_0101'
print('--------')
aff = 'Aff(nM)' if first else 'Affinity(nM)'
print('Pos MHC Peptide Core Identity Score_EL %Rank_EL', f'Score_BA {aff} %Rank_BA' if ba else '')
print('--------')
for i, row in enumerate(source.read_text().splitlines(), 1):
    peptide, *rest = row.split()
    assert bool(rest) == context
    score = 0.12 if version in ('4.2c', '4.3h') else 0.34
    binding = '0.6 100 2' if context else '0.5 200 10'
    if context:
        score = 0.78 if rest[-1].endswith('XXX') else 0.56
    print(i, allele, peptide, peptide[:9], 'Sequence', score, 5, binding if ba else '')
""")
    script.chmod(0o700)
    for name in ("netMHCpan-4.2c", "netMHCpan-4.2f", "netMHCIIpan-4.3h",
                 "netMHCIIpan-4.3k", "netMHCIIpan-4.3k-static"):
        (bin_dir / name).symlink_to(script)
    monkeypatch.setenv("PATH", str(tmp_path))
    monkeypatch.setenv("NETMHC_BUNDLE_HOME", str(tmp_path))
    monkeypatch.setenv("MHCTOOLS_DATA_DIR", str(tmp_path / "store"))
    return tmp_path


@pytest.mark.parametrize("name,allele,peptide", [
    ("netmhcpan42f", "HLA-A*02:01", "ALWGPDPAAAF"),
    ("netmhciipan43k", "HLA-DRB1*01:01", "ALWGPDPAAAFVNQH"),
])
def test_flank_policy_separates_runs_and_columns(bundle, name, allele, peptide):
    df = pd.DataFrame({"peptide": [peptide], "allele": [allele], "n_flank": ["ALL"], "c_flank": ["U"]})
    specs = [name + suffix for suffix in ("-ba", "-ba-no-flank", "-el", "-el_no_flank")]
    source, out = bundle / "input.csv", bundle / "result.csv"
    df.to_csv(source, index=False)
    predict_table(["--input", str(source), "--alleles-column", "allele",
                   "--predictor", *specs, "--out", str(out)])
    result = pd.read_csv(out)
    assert result[name + "_ba_affinity"].tolist() == [100]
    assert result[name + "_ba_no_flank_affinity"].tolist() == [200]
    assert result[name + "_el_presentation"].tolist() == [0.56]
    assert result[name + "_el_no_flank_presentation"].tolist() == [0.34]
    assert result.c_flank.tolist() == ["U"]
    predict_table(["--input", str(source), "--alleles-column", "allele",
                   "--predictor", name + "-el", name + "-el-no-flank",
                   "--no-alanine-pad-flanks", "--out", str(out)])
    legacy = pd.read_csv(out)
    assert legacy[name + "_el_presentation"].tolist() == [0.78]
    assert legacy[name + "_el_no_flank_presentation"].tolist() == [0.34]
    for suffix in ("", "-el", "-ba"):
        assert predictor_metadata(name + suffix).uses_flanking_sequences
        assert predictor_metadata(name + suffix).alanine_pad_flanks
        assert not predictor_metadata(name + suffix + "-no-flank").uses_flanking_sequences
        assert not predictor_metadata(name + suffix + "-no-flank").alanine_pad_flanks
    args = ["--predictor", name, name + "-no-flank", "--mhc-alleles", allele]
    models = predictors_from_args(make_mhc_arg_parser().parse_args(args))
    assert [m.uses_flanking_sequences for m in models] == [True, False]
    assert [m.alanine_pad_flanks for m in models] == [True, False]
    x_models = predictors_from_args(make_mhc_arg_parser().parse_args([*args, "--no-alanine-pad-flanks"]))
    assert not any(m.alanine_pad_flanks for m in x_models)
    paired = annotate_table(df, [*models, x_models[0]])
    assert len([c for c in paired if c.endswith("_presentation")]) == 3
    assert paired.filter(regex="_pad_x_presentation$").values.tolist() == [[0.78]]
    frame = next(models[1].iter_predict_dataframe(peptide, n_flanks="ALL"))
    assert frame.presentation.tolist() == [0.34]
    assert "n_flank" not in frame
    if name == "netmhcpan42f":
        assert frame.native_ba_score.tolist() == [0.5]
        assert frame.affinity_percentile_rank.tolist() == [10]
        assert frame.affinity.tolist() == [200]


def test_table_compares_versions_and_reuses_one_run_per_release(bundle):
    table = pd.DataFrame({"peptide": ["SIINFKELA"] * 2, "allele": ["HLA-A*02:01"] * 2})
    result = annotate_table(table, [
        "netMHCpan-4.2c", "netmhcpan42f:new:presentation", "netmhcpan-4.2f:ba:affinity",
        "netmhcpan_4_2f:other:presentation", "netmhcpan_42f:last:affinity",
    ], allele_column="allele")
    assert result.netmhcpan_4_2c_presentation.tolist() == [0.12, 0.12]
    assert result.new.tolist() == [0.34, 0.34]
    assert result.ba.tolist() == [200, 200]
    assert result.other.equals(result.new)
    assert result["last"].equals(result.ba)
    calls = [line.split(" ", 1) for line in (bundle / "calls").read_text().splitlines()]
    assert [name for name, _ in calls] == ["netMHCpan-4.2c", "netMHCpan-4.2f"]
    assert all(not Path(work).exists() for _, work in calls)


def test_class_ii_cli_and_panel_keep_patch_and_build(bundle, capsys):
    names = ["NetMHCIIpan43h", "netmhciipan43k-static-el"]
    args = ["--predictor", ",".join(names), "--mhc-alleles", "HLA-DRB1*01:01"]
    peptide = "PAPAPSWPLSSSVPS"
    main([*args, "--sequence", peptide])
    output = capsys.readouterr().out
    assert all(name.lower() in output for name in names)
    models = predictors_from_args(make_mhc_arg_parser().parse_args(args))
    result = Panel(models).predict([peptide])[0]
    assert [(p.predictor_name, p.software_version, p.score) for p in result.preds] == [
        ("netMHCIIpan-4.3h", "4.3h", 0.12), ("netMHCIIpan-4.3k-static", "4.3k", 0.34)]
    assert predictor_metadata(names[1]).mhc_class == "II"
    annotated = annotate_table(pd.DataFrame({"peptide": [peptide]}), models)
    assert annotated.netmhciipan_4_3h_presentation.tolist() == [0.12]
    assert annotated.netmhciipan_4_3k_static_presentation.tolist() == [0.34]


def test_release_never_substitutes_another_patch(bundle, capsys):
    args = ["--predictor", "netMHCpan-4.2a", "--mhc-alleles", "HLA-A*02:01"]
    with pytest.raises(SystemExit):
        main([*args, "--sequence", "SIINFKELA"])
    assert "netMHCpan-4.2a" in capsys.readouterr().err
    with pytest.raises(ValueError, match="predictor-path"):
        predictors_from_args(make_mhc_arg_parser().parse_args([*args, "--predictor-path", "netMHCpan"]))
    script = bundle / "run-pan-release"
    script.write_text(script.read_text().replace("'version', version", "'version', '4.2e'"))
    with pytest.raises(ValueError, match="Expected 4.2c.*4.2e"):
        annotate_table(pd.DataFrame({"peptide": ["SIINFKELA"], "allele": ["HLA-A*02:01"]}),
                       ["netMHCpan-4.2c"], allele_column="allele")


# First window of the SMAD4 fixture in test_netmhcii_pan.py, captured from
# each release. Pos is the core offset in all three outputs.
@pytest.mark.parametrize("version,header,row,score,affinity,rank", [
    ("3.0", "pos Allele peptide Identity Pos Core 1-log50k(aff) Affinity(nM) %Rank BindingLevel",
     "0 DRB1*01:01 PAPAPSWPLSSSVPS test 6 WPLSSSVPS 0.344 1207.19 50.00", 0.344, 1207.19, 50),
    ("3.1", "Seq Allele Peptide Identity Pos Core Core_Rel 1-log50k(aff) Affinity(nM) %Rank Exp_Bind BindingLevel",
     "0 DRB1_0101 PAPAPSWPLSSSVPS test 6 WPLSSSVPS 0.405 0.325 1479.45 80.00 9.999", 0.325, 1479.45, 80),
    ("3.2", "Seq Allele Peptide Identity Pos Core Core_Rel 1-log50k(aff) Affinity(nM) %Rank Exp_Bind BindingLevel",
     "1 DRB1_0101 PAPAPSWPLSSSVPS test 6 WPLSSSVPS 0.445 0.359 1027.49 75.00 NA", 0.359, 1027.49, 75),
])
def test_class_ii_3x_native_columns(version, header, row, score, affinity, rank):
    text = f"# NetMHCIIpan version {version}\n--------\n{header}\n--------\n{row}\n--------"
    pred, = parse_netmhciipan_to_preds(text)
    legacy, = parse_netmhciipan_stdout(text)
    assert pred.software_version == pred.predictor_version == version
    assert legacy.offset == pred.offset == 0
    assert legacy.affinity == pred.value == affinity
    assert legacy.score == pred.score == score
    assert legacy.percentile_rank == pred.percentile_rank == rank
