"""DTU context input, row identity, and parity with native protein scans."""

import subprocess
import sys

import pandas as pd
import pytest

from mhctools import NetMHCpan41, NetMHCpan42, NetMHCIIpan43, Panel, netmhc_context, predictor_metadata
from .common import require_executable

# Human insulin precursor, UniProt P01308, residues 12-32.
INSULIN = "ALLALWGPDPAAAFVNQHLCG"
CLASS_I = "ALWGPDPAAAF"
CLASS_II = "ALWGPDPAAAFVNQH"
# Human glutathione peroxidase 1, UniProt P07203 residues 33-65, Sec49.
GPX1 = "GSLRGKVLLIENVASLUGTTVRDYTQMNELQRR"


def test_context_encodes_both_cleavage_boundaries_in_source_order():
    assert netmhc_context(CLASS_I, "LLPLLALL", "VNQHLC") == "ALLALWAAFVNQ"
    assert netmhc_context(CLASS_II, "L", "LC") == "AALALWNQHLCA"
    assert netmhc_context(CLASS_I, "", "") == "AAAALWAAFAAA"
    assert netmhc_context(CLASS_II, "L", "LC", alanine_pad_flanks=False) == "XXLALWNQHLCX"
    assert netmhc_context(CLASS_I, "X", "U") == "AAXALWAAFXAA"
    with pytest.raises(ValueError, match="n_flank"):
        netmhc_context(CLASS_I, "L L", "VNQ")
    assert netmhc_context(CLASS_I, "?U*ALL", "VNQ*?") == "ALLALWAAFVNQ"
    assert netmhc_context(CLASS_I, "A*L", "V*A") == "AALALWAAFVAA"
    assert netmhc_context(CLASS_I, "A*L", "V*A", alanine_pad_flanks=False) == "XXLALWAAFVXX"
    assert netmhc_context(CLASS_I, "BUZ", "JOA") == "XXXALWAAFXXA"
    with pytest.raises(ValueError, match="peptide"):
        netmhc_context(GPX1[12:21], "ALL", "VNQ")


def context_program(tmp_path, version, fault=None):
    """Offline DTU command contract. Reverse the responses to test Pos-based joins."""
    executable = tmp_path / "predictor"
    executable.write_text(f"#!{sys.executable}\nversion = {version!r}\nfault = {fault!r}\n" + """
from pathlib import Path
import sys

args = sys.argv[1:]
first = version.startswith('4.2')
print('#', 'NetMHCpan' if first else 'NetMHCIIpan', 'version', version)
if '-listMHC' in args or '-list' in args:
    print('HLA-A02:01' if first else 'DRB1_0101')
    print('HLA-B07:02' if first else 'DRB1_0401')
    sys.exit()
allele = args[args.index('-a') + 1]
rows = Path(args[args.index('-f') + 1]).read_text().splitlines()
context = '-context' in args
print('# Prediction Mode: EL' + (' with Context' if context and fault != 'mode' else ''))
print('--------')
print('Pos MHC Peptide Core Identity Score_EL %Rank_EL')
print('--------')
for pos, row in reversed(list(enumerate(rows, 1))):
    if context:
        assert '-p' not in args and args.count('-inptype') == 1
        inptype = args[args.index('-inptype') + 1]
        if not first and version < '4.3j':
            assert inptype == '1'
            peptide, target, sequence = row.split()
            assert float(target) == -1
        else:
            assert inptype == '2'
            peptide, sequence = row.split()
        assert len(sequence) == 12
        assert sequence[3:9] == peptide[:3] + peptide[-3:]
        score = {'ALL': 0.12, 'AAL': 0.23, 'AAA': 0.34, 'XXL': 0.67, 'XXX': 0.78}.get(sequence[:3], 0.56)
    else:
        assert ('-p' in args if first else args[args.index('-inptype') + 1] == '1')
        peptide, = row.split()
        score = 0.45
    if fault == 'missing' and pos == 2:
        continue
    for name in reversed(allele.split(',')):
        rank = 'NA' if name in ('HLA-B07:02', 'DRB1_0401') else '1.0'
        print(1 if fault == 'duplicate' else pos, name, peptide, peptide[:9], 'Sequence', score, rank)
""")
    executable.chmod(0o700)
    return str(executable)


@pytest.mark.parametrize("version", ["4.2c", "4.2e", "4.2f", "4.3b", "4.3e", "4.3h", "4.3j", "4.3k"])
def test_context_input_formats_duplicate_rows_and_plain_calls(tmp_path, version):
    if version.startswith("4.2"):
        cls, allele, peptide, name = NetMHCpan42, "HLA-A*02:01", CLASS_I, "netmhcpan"
    else:
        cls, allele, peptide, name = NetMHCIIpan43, "HLA-DRB1*01:01", CLASS_II, "netmhciipan"
    predictor = cls(alleles=[allele], program_name=context_program(tmp_path, version),
                    mode="elution_score")
    assert predictor.predictor_version == version
    predictor.max_peptides_per_file = 2
    flanks = ["ALL", "L", "LLALL", "", "L"]
    rows = predictor.predict([peptide] * len(flanks), n_flanks=iter(flanks))
    assert [r.presentation.score for r in rows] == [0.12, 0.23, 0.12, 0.34, 0.23]
    assert [r.presentation.n_flank for r in rows] == flanks
    assert all(r.presentation.model_name == name + "_context_pad_a" for r in rows)
    assert all(r.presentation.software_version == version for r in rows)
    assert all(r.presentation.predictor_version == version for r in rows)

    windows, refs = predictor.predict_proteins_with_references(
        {"native": "ALL" + peptide, "isolated": peptide}, [len(peptide)], [peptide])
    assert windows["native"][3].presentation.score == 0.12
    assert windows["native"][3].offset == 3
    assert windows["isolated"][0].presentation.score == 0.34
    assert refs[peptide].presentation.model_name == name
    assert refs[peptide].presentation.score == 0.45
    assert [r.presentation.score for r in predictor.predict([peptide, peptide])] == [0.45, 0.45]


@pytest.mark.parametrize("cls,version,allele,length", [
    (NetMHCpan42, "4.2f", "HLA-A*02:01", 9),
    (NetMHCIIpan43, "4.3k", "DRB1_0101", 15),
])
@pytest.mark.parametrize("use_flanks", [True, False])
def test_selenoprotein_keeps_original_coordinates(tmp_path, cls, version, allele, length, use_flanks):
    model = cls(alleles=[allele], program_name=context_program(tmp_path, version),
                mode="elution_score", use_flanks=use_flanks)
    rows = model.predict_proteins({"GPX1": GPX1 + "*"}, [length])["GPX1"]
    offsets = list(range(17 - length)) + list(range(17, len(GPX1) - length + 1))
    assert [(r.offset, r.peptide) for r in rows] == [(i, GPX1[i:i + length]) for i in offsets]
    assert model.protein_flank_lengths() == ((3, 3) if use_flanks else (0, 0))
    if use_flanks:
        assert rows[offsets.index(17)].presentation.n_flank == "SLU"
        assert rows[-1].presentation.c_flank == "*"
    else:
        assert all(r.presentation.score == 0.45 for r in rows)
        assert model.predict(CLASS_II, n_flanks=["ALL"])[0].presentation.score == 0.45


@pytest.mark.parametrize("version", ["4.2f", "4.3b", "4.3k"])
def test_columnar_batches_preserve_duplicates_and_context(tmp_path, version):
    cls, allele = (NetMHCpan42, "HLA-A02:01") if version == "4.2f" else (NetMHCIIpan43, "DRB1_0101")
    model = cls(alleles=[allele], program_name=context_program(tmp_path, version), mode="elution_score")
    model.max_peptides_per_file = 2
    flanks = ["ALL", "L", "LLALL", "", "L", "ALL"]
    consumed = []

    def peptides():
        for i in range(len(flanks)):
            consumed.append(i)
            yield CLASS_II

    stream = model.iter_predict_dataframe(peptides(), n_flanks=iter(flanks), chunk_size=4)
    first = next(stream)
    assert consumed == list(range(4))
    last, = stream
    assert len(last) == 2
    result = pd.concat([first, last])
    assert result.input_index.tolist() == list(range(6))
    assert result.n_flank.tolist() == flanks
    assert result.presentation.tolist() == [0.12, 0.23, 0.12, 0.34, 0.23, 0.12]
    assert result.presentation_percentile_rank.tolist() == [1.0] * 6
    assert set(result.software_version) == set(result.predictor_version) == {version}
    assert "affinity" not in result
    assert list(model.iter_predict_dataframe([])) == []
    for size in (True, 1.5, 0, -1):
        with pytest.raises(ValueError, match="chunk_size"):
            next(model.iter_predict_dataframe(CLASS_II, chunk_size=size))
    for values in ([], ["ALL", "L"]):
        with pytest.raises(ValueError, match="one entry per peptide"):
            list(model.iter_predict_dataframe(CLASS_II, n_flanks=values, chunk_size=1))


@pytest.mark.parametrize("cls,version,alleles", [
    (NetMHCpan42, "4.2f", ["HLA-A*02:01", "HLA-B*07:02"]),
    (NetMHCIIpan43, "4.3k", ["HLA-DRB1*01:01", "HLA-DRB1*04:01"]),
])
def test_columnar_native_allele_order_and_missing_ranks(tmp_path, cls, version, alleles):
    model = cls(alleles=alleles, program_name=context_program(tmp_path, version),
                mode="elution_score", num_workers=1)
    frame, = model.iter_predict_dataframe([CLASS_II] * 2, n_flanks=["L", "ALL"])
    assert frame.input_index.tolist() == [0, 0, 1, 1]
    assert frame.allele.tolist() == alleles * 2
    assert frame.presentation.tolist() == [0.23, 0.23, 0.12, 0.12]
    assert frame.presentation_percentile_rank.isna().tolist() == [False, True] * 2


@pytest.mark.parametrize("version,radius", [("4.2a", 0), ("4.2b", 0), ("4.2c", 3), ("4.3k", 3)])
def test_pan_metadata_matches_installed_build(tmp_path, version, radius):
    cls, allele = (NetMHCIIpan43, "DRB1_0101") if version == "4.3k" else (NetMHCpan42, "HLA-A02:01")
    model = cls(alleles=[allele], program_name=context_program(tmp_path, version))
    meta = predictor_metadata(model)
    assert (meta.flank_radius_n, meta.flank_radius_c) == model.protein_flank_lengths() == (radius, radius)
    assert meta.uses_flanking_sequences == model.uses_flanking_sequences
    assert meta.alanine_pad_flanks is model.alanine_pad_flanks is bool(radius)


@pytest.mark.parametrize("cls,version,allele,peptide", [
    (NetMHCpan42, "4.2f", "HLA-A*02:01", CLASS_I),
    (NetMHCIIpan43, "4.3k", "DRB1_0101", CLASS_II),
])
@pytest.mark.parametrize("pad,fill,score", [(True, "A", 0.23), (False, "X", 0.67)])
def test_padding_preserves_original_rows_after_deduplication(
        tmp_path, cls, version, allele, peptide, pad, fill, score):
    model = cls(alleles=[allele], program_name=context_program(tmp_path, version),
                mode="elution_score", alanine_pad_flanks=pad)
    assert predictor_metadata(model).alanine_pad_flanks is pad
    inputs = dict(peptides=[peptide] * 3, n_flanks=["L", fill * 2 + "L", "Q*L"],
                  c_flanks=["VNQ"] * 3)
    preds = [row.presentation for row in model.predict(**inputs)]
    frame, = model.iter_predict_dataframe(**inputs)
    assert frame.n_flank.tolist() == [p.n_flank for p in preds] == inputs["n_flanks"]
    assert frame.presentation.tolist() == [p.score for p in preds] == [score] * 3
    assert frame.model_name.tolist() == [p.model_name for p in preds]
    assert preds[1].model_name.endswith("_context")
    assert preds[0].model_name == preds[2].model_name == preds[1].model_name + "_pad_" + fill.lower()


def test_unsupported_context_fails_before_prediction(tmp_path):
    program = context_program(tmp_path, "4.2c")
    kwargs = dict(alleles=["HLA-A*02:01"], program_name=program)
    with pytest.raises(ValueError, match="does not support flanking"):
        NetMHCpan41(**kwargs).predict([CLASS_I], n_flanks=["ALL"])
    with pytest.raises(ValueError, match="one entry per peptide"):
        NetMHCpan42(**kwargs).predict([CLASS_I], c_flanks=[])
    with pytest.raises(ValueError, match="context"):
        NetMHCpan42(**kwargs, extra_flags=["-context"])
    with pytest.raises(TypeError, match="alanine_pad_flanks"):
        NetMHCpan42(**kwargs, alanine_pad_flanks="False")
    with pytest.raises(ValueError, match="alanine_pad_flanks"):
        NetMHCpan42(**kwargs, extra_flags=["-termAcon"])
    for flag in ("-neo", "-pathogen", "-inptype"):
        with pytest.raises(ValueError, match="incompatible"):
            NetMHCpan42(**kwargs, extra_flags=[flag]).predict(CLASS_I, c_flanks=["VNQ"])


def test_mixed_panel_only_forwards_context_to_capable_steps(tmp_path):
    kwargs = dict(alleles=["HLA-A*02:01"], mode="elution_score",
                  program_name=context_program(tmp_path, "4.2c"))
    panel = Panel([("old", NetMHCpan41(**kwargs)), ("current", NetMHCpan42(**kwargs))])
    result, = panel.predict([CLASS_I], n_flanks=["ALL"], c_flanks=["VNQ"])
    assert [(p.model_name, p.score) for p in result.preds] == [
        ("netmhcpan", 0.45), ("netmhcpan_context", 0.12)]


@pytest.mark.parametrize("fault,reason", [
    ("mode", "did not report"),
    ("duplicate", "Duplicate"),
    ("missing", "Missing"),
])
def test_rejects_incomplete_or_misaligned_context_output(tmp_path, fault, reason):
    program = context_program(tmp_path, "4.2e", fault)
    predictor = NetMHCpan42(alleles=["HLA-A*02:01"], program_name=program, mode="elution_score")
    with pytest.raises(ValueError, match=reason):
        predictor.predict([CLASS_I, CLASS_I], n_flanks=["ALL", "L"])
    with pytest.raises(ValueError, match=reason):
        next(predictor.iter_predict_dataframe([CLASS_I, CLASS_I], n_flanks=["ALL", "L"]))


@pytest.mark.requires_external_tool
@pytest.mark.parametrize("cls,program,allele,length,length_flag", [
    (NetMHCpan42, "netMHCpan-4.2", "HLA-A02:01", 11, "-l"),
    (NetMHCIIpan43, "netMHCIIpan-4.3", "DRB1_0101", 15, "-length"),
])
@pytest.mark.parametrize("pad", [True, False])
def test_context_matches_native_fasta(tmp_path, cls, program, allele, length, length_flag, pad):
    require_executable(program, args=("-h",))
    protein = tmp_path / "insulin.fa"
    protein.write_text(f">insulin\n{INSULIN}\n")
    predictor = cls(alleles=[allele], program_name=program, mode="binding_affinity", alanine_pad_flanks=pad)
    padding = ["-termAcon"] if pad else []
    output = subprocess.check_output(
        [program, "-context", *padding, "-BA", "-a", allele, length_flag, str(length), "-f", str(protein)],
        text=True)
    expected = predictor.parse_to_preds_fn(output)
    windows = predictor.predict_proteins({"insulin": INSULIN}, [length])["insulin"]
    frame = pd.concat(predictor.iter_predict_dataframe(
        (r.peptide for r in windows), n_flanks=(r.presentation.n_flank for r in windows),
        c_flanks=(r.presentation.c_flank for r in windows), chunk_size=5))
    assert frame.peptide.tolist() == [r.peptide for r in windows]
    assert frame.presentation.tolist() == [r.presentation.score for r in windows]
    assert frame.presentation_percentile_rank.tolist() == [r.presentation.percentile_rank for r in windows]
    assert frame.affinity.tolist() == [r.affinity.value for r in windows]
    assert frame.affinity_percentile_rank.tolist() == [r.affinity.percentile_rank for r in windows]
    assert len(windows) == len(INSULIN) - length + 1
    assert len(expected) == 2 * len(windows)
    for native in expected:
        row = windows[native.offset]
        assert row.peptide == native.peptide
        assert row.source_sequence_name == "insulin"
        pred, = row.filter(kind=native.kind)
        assert pred.score == pytest.approx(native.score, abs=1e-6)
        assert pred.percentile_rank == native.percentile_rank
        assert pred.value == native.value
        assert pred.n_flank == INSULIN[max(0, native.offset - 3):native.offset]
        assert pred.c_flank == INSULIN[native.offset + length:native.offset + length + 3]
