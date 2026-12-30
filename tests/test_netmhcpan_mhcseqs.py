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

"""Tests for uncataloged NetMHCpan / NetMHCIIpan allele support via mhcseqs (#919)."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
import shutil
import stat
import sys
import textwrap

import pytest

import mhctools.base_commandline_predictor as bcp
from mhctools.mhcseqs_alleles import (
    ResolvedMhcseqsAllele,
    clear_mhcseqs_catalog_cache,
    extract_threshold_dir,
    has_threshold_files,
    is_complete_mhcseqs_record,
    resolve_netmhciipan_allele,
    resolve_netmhcpan_allele,
)
from mhctools.netmhc_pan42 import NetMHCpan42
from mhctools.netmhcii_pan import NetMHCIIpan43
from mhctools.parsing import (
    parse_netmhciipan43_stdout,
    parse_netmhciipan_to_preds,
    parse_netmhcpan41_stdout,
    parse_netmhcpan4_stdout,
    parse_netmhcpan_stdout,
    parse_netmhcpan_to_preds,
)
from mhctools.pred import Kind
from mhctools.unsupported_allele import UnsupportedAllele


# ---------------------------------------------------------------------------
# Parser tests: USER_DEF remapping + NA / -99.900 / omitted %Rank handling
# ---------------------------------------------------------------------------

_NETMHCPAN42_HLASEQ_OUT = """\
# NetMHCpan version 4.2c
# Rank Threshold for Strong binding peptides   0.500
# Rank Threshold for Weak binding peptides   2.000
---------------------------------------------------------------------------------------------------------------------------
 Pos         MHC        Peptide      Core Of Gp Gl Ip Il        Icore        Identity  Score_EL %Rank_EL Score_BA %Rank_BA  Aff(nM) BindLevel
---------------------------------------------------------------------------------------------------------------------------
   1    USER_DEF       SIINFEKL SII-NFEKL  0  0  0  3  1     SIINFEKL         PEPLIST  0.085104       NA 0.142266       NA 10726.76
   2    USER_DEF      CTPYDINQM CTPYDINQM  0  0  0  0  0    CTPYDINQM         PEPLIST  0.006048       NA 0.096132       NA 17670.55
---------------------------------------------------------------------------------------------------------------------------
"""

_NETMHCPAN41_HLASEQ_OUT = """\
# NetMHCpan version 4.1b
---------------------------------------------------------------------------------------------------------------------------
 Pos         MHC        Peptide      Core Of Gp Gl Ip Il        Icore        Identity  Score_EL %Rank_EL Score_BA %Rank_BA  Aff(nM) BindLevel
---------------------------------------------------------------------------------------------------------------------------
   1    USER_DEF       SIINFEKL SII-NFEKL  0  0  0  3  1     SIINFEKL         PEPLIST 0.0819160  -99.900 0.133084  -99.900 11847.11
---------------------------------------------------------------------------------------------------------------------------
"""

_NETMHCPAN40_HLASEQ_OUT = """\
# NetMHCpan version 4.0
-----------------------------------------------------------------------------------
  Pos          HLA         Peptide       Core Of Gp Gl Ip Il        Icore        Identity     Score Aff(nM)   %Rank  BindLevel
-----------------------------------------------------------------------------------
    1     USER_DEF        SIINFEKL  SIINF-EKL  0  0  0  5  1     SIINFEKL         PEPLIST 0.0878400 19329.1
-----------------------------------------------------------------------------------
"""

_NETMHCIIPAN43_HLASEQ_OUT = """\
# NetMHCIIpan version 4.3e
---------------------------------------------------------------------------------------------------------------------------
 Pos          MHC        Peptide   Of        Core  Core_Rel Inverted        Identity  Score_EL %Rank_EL Exp_Bind  Score_BA %Rank_BA  Affinity(nM) BindLevel
---------------------------------------------------------------------------------------------------------------------------
   1     USER_DEF  PKYVKQNTLKLAT    2   YVKQNTLKL     0.670        0        Sequence  0.245115       NA       NA  0.397085       NA        680.89
---------------------------------------------------------------------------------------------------------------------------
"""


def test_parse_netmhcpan42_hlaseq_user_def_and_na_ranks():
    preds = parse_netmhcpan_to_preds(
        _NETMHCPAN42_HLASEQ_OUT,
        allele_override="DLA-88*001:01",
        mode="binding_affinity",
    )
    assert len(preds) == 4
    assert {p.allele for p in preds} == {"DLA-88*001:01"}
    assert all(p.percentile_rank is None for p in preds)
    aff = [p for p in preds if p.kind == Kind.pMHC_affinity and p.peptide == "SIINFEKL"][0]
    el = [p for p in preds if p.kind == Kind.pMHC_presentation and p.peptide == "SIINFEKL"][0]
    assert aff.value == pytest.approx(10726.76)
    assert el.score == pytest.approx(0.085104)

    legacy = parse_netmhcpan41_stdout(
        _NETMHCPAN42_HLASEQ_OUT,
        mode="binding_affinity",
        allele_override="DLA-88*001:01",
    )
    assert len(legacy) == 2
    assert {bp.allele for bp in legacy} == {"DLA-88*001:01"}
    assert all(bp.percentile_rank is None for bp in legacy)
    assert legacy[0].affinity == pytest.approx(10726.76)

    auto_legacy = parse_netmhcpan_stdout(
        _NETMHCPAN42_HLASEQ_OUT,
        mode="binding_affinity",
        allele_override="DLA-88*001:01",
    )
    assert len(auto_legacy) == 2
    assert auto_legacy[0].allele == "DLA-88*001:01"
    assert auto_legacy[0].percentile_rank is None


def test_parse_netmhcpan41_negative_sentinel_rank_becomes_none():
    preds = parse_netmhcpan_to_preds(
        _NETMHCPAN41_HLASEQ_OUT,
        allele_override="DLA-88*001:01",
        mode="binding_affinity",
    )
    assert len(preds) == 2
    assert {p.allele for p in preds} == {"DLA-88*001:01"}
    assert all(p.percentile_rank is None for p in preds)

    legacy = parse_netmhcpan41_stdout(
        _NETMHCPAN41_HLASEQ_OUT,
        mode="binding_affinity",
        allele_override="DLA-88*001:01",
    )
    assert len(legacy) == 1
    assert legacy[0].allele == "DLA-88*001:01"
    assert legacy[0].percentile_rank is None


def test_parse_netmhcpan40_omitted_rank_column_becomes_none():
    preds = parse_netmhcpan_to_preds(
        _NETMHCPAN40_HLASEQ_OUT,
        allele_override="DLA-88*001:01",
        mode="binding_affinity",
    )
    assert len(preds) == 1
    assert preds[0].allele == "DLA-88*001:01"
    assert preds[0].value == pytest.approx(19329.1)
    assert preds[0].percentile_rank is None

    legacy = parse_netmhcpan4_stdout(
        _NETMHCPAN40_HLASEQ_OUT,
        mode="binding_affinity",
        allele_override="DLA-88*001:01",
    )
    assert len(legacy) == 1
    assert legacy[0].allele == "DLA-88*001:01"
    assert legacy[0].affinity == pytest.approx(19329.1)
    assert legacy[0].percentile_rank is None


def test_parse_netmhciipan43_hlaseq_user_def_and_na_ranks():
    preds = parse_netmhciipan_to_preds(
        _NETMHCIIPAN43_HLASEQ_OUT,
        allele_override="DLA-DRB1*001:01",
        mode="binding_affinity",
    )
    assert len(preds) == 2
    assert {p.allele for p in preds} == {"DLA-DRB1*001:01"}
    assert all(p.percentile_rank is None for p in preds)
    aff = [p for p in preds if p.kind == Kind.pMHC_affinity][0]
    assert aff.value == pytest.approx(680.89)

    legacy = parse_netmhciipan43_stdout(
        _NETMHCIIPAN43_HLASEQ_OUT,
        mode="binding_affinity",
        allele_override="DLA-DRB1*001:01",
    )
    assert len(legacy) == 1
    assert legacy[0].allele == "DLA-DRB1*001:01"
    assert legacy[0].percentile_rank is None


# ---------------------------------------------------------------------------
# mhcseqs_alleles validation & threshold directory helpers
# ---------------------------------------------------------------------------

@dataclass
class _FakeRecord:
    allele: str
    mhc_class: str
    mature_sequence: str
    groove_seq: str = ""
    groove1_len: int | None = 90
    groove2_len: int | None = 92
    status: str = "ok"
    source: str = "ipd_mhc"
    is_functional: bool | None = None
    is_pseudogene: bool | None = None
    is_complete_groove: bool | None = None


class _FakeCatalog:
    def __init__(self, records, pairs, pseudoseqs):
        self._records = records
        self._pairs = pairs
        self._pseudoseqs = pseudoseqs

    def get(self, allele):
        return self._records.get(allele)

    def resolve_pair(self, allele, allow_default_dra=True):
        if allele not in self._pairs:
            raise ValueError(f"Unknown pair {allele}")
        return self._pairs[allele]

    def pseudoseq(self, allele, spec, allow_default_dra=True):
        return self._pseudoseqs[(allele, str(spec))]


class _FakeMhcseqs:
    def pseudoseq(self, allele, spec, *, allow_default_dra=True, catalog=None):
        return catalog.pseudoseq(allele, spec, allow_default_dra=allow_default_dra)


def test_mhcseqs_guards_reject_incomplete_and_wrong_class():
    full_c1 = "A" * 182
    truncated_c1 = _FakeRecord(
        allele="H2-K*q",
        mhc_class="I",
        mature_sequence="A" * 170,
        groove1_len=71,
        groove2_len=93,
    )
    pseudogene_c1 = _FakeRecord(
        allele="HLA-H*01:01",
        mhc_class="I",
        mature_sequence=full_c1,
        is_pseudogene=True,
    )
    incomplete_flag_c1 = _FakeRecord(
        allele="DLA-88*099:01",
        mhc_class="I",
        mature_sequence=full_c1,
        is_complete_groove=False,
    )
    x_ps_c1 = _FakeRecord(
        allele="DLA-88*002:01",
        mhc_class="I",
        mature_sequence=full_c1,
    )
    good_c1 = _FakeRecord(
        allele="DLA-88*001:01",
        mhc_class="I",
        mature_sequence=full_c1,
    )
    good_c2_a = _FakeRecord(
        allele="DLA-DRA",
        mhc_class="II",
        mature_sequence="C" * 229,
        groove1_len=None,
        groove2_len=None,
    )
    good_c2_b = _FakeRecord(
        allele="DLA-DRB1*001:01",
        mhc_class="II",
        mature_sequence="D" * 89,
        groove1_len=None,
        groove2_len=None,
    )

    assert not is_complete_mhcseqs_record(truncated_c1, expected_class="I")
    assert not is_complete_mhcseqs_record(pseudogene_c1, expected_class="I")
    assert not is_complete_mhcseqs_record(incomplete_flag_c1, expected_class="I")
    assert not is_complete_mhcseqs_record(good_c2_b, expected_class="I")
    assert is_complete_mhcseqs_record(good_c1, expected_class="I")
    assert is_complete_mhcseqs_record(good_c2_b, expected_class="II")

    cat = _FakeCatalog(
        records={
            "H2-K*q": truncated_c1,
            "HLA-H*01:01": pseudogene_c1,
            "DLA-88*099:01": incomplete_flag_c1,
            "DLA-88*002:01": x_ps_c1,
            "DLA-88*001:01": good_c1,
            "DLA-DRB1*001:01": good_c2_b,
        },
        pairs={
            "DLA-DRB1*001:01": (good_c2_a, good_c2_b),
        },
        pseudoseqs={
            ("DLA-88*001:01", "netmhcpan"): "YYAMYRETAETRYVDTLYRTYSDYTWATDNYTWY",
            ("DLA-88*002:01", "netmhcpan"): "XXAMYRETAETRYVDTLYRTYSDYTWATDNYTWY",
            ("DLA-DRB1*001:01", "netmhciipan"): "QEFFIASGAAVDATMEASFEYYVIQETTYHVIFT",
        },
    )
    fake_mod = _FakeMhcseqs()

    assert resolve_netmhcpan_allele("H2-K*q", catalog=cat, mhcseqs_mod=fake_mod) is None
    assert resolve_netmhcpan_allele("HLA-H*01:01", catalog=cat, mhcseqs_mod=fake_mod) is None
    assert resolve_netmhcpan_allele("DLA-88*099:01", catalog=cat, mhcseqs_mod=fake_mod) is None
    assert resolve_netmhcpan_allele("DLA-88*002:01", catalog=cat, mhcseqs_mod=fake_mod) is None
    assert resolve_netmhcpan_allele("DLA-DRB1*001:01", catalog=cat, mhcseqs_mod=fake_mod) is None
    assert resolve_netmhcpan_allele("DLA-88*999:99", catalog=cat, mhcseqs_mod=fake_mod) is None

    resolved_c1 = resolve_netmhcpan_allele(
        "DLA-88*001:01", catalog=cat, mhcseqs_mod=fake_mod)
    assert resolved_c1 is not None
    assert resolved_c1.pseudosequence == "YYAMYRETAETRYVDTLYRTYSDYTWATDNYTWY"
    assert resolved_c1.alpha_sequence is None

    resolved_c2 = resolve_netmhciipan_allele(
        "DLA-DRB1*001:01", catalog=cat, mhcseqs_mod=fake_mod)
    assert resolved_c2 is not None
    assert resolved_c2.pseudosequence == "QEFFIASGAAVDATMEASFEYYVIQETTYHVIFT"
    assert resolved_c2.alpha_sequence == "C" * 229
    assert resolved_c2.mature_sequence == "D" * 89

    assert resolve_netmhciipan_allele("HLA-DQB1*03:01", catalog=cat, mhcseqs_mod=fake_mod) is None


def test_extract_threshold_dir_and_has_threshold_files(tmp_path):
    thr_dir = tmp_path / "data" / "threshold"
    thr_dir.mkdir(parents=True)
    ps_both = "YYAMYRENMTENAVNTLYLRVEYYTWAVMAYQWY"
    ps_el_only = "YYAMYRETAETRYVDTLYRTYSDYTWATDNYTWY"
    (thr_dir / f"{ps_both}.thr.el").write_text("0.1\n")
    (thr_dir / f"{ps_both}.thr.ba").write_text("0.2\n")
    (thr_dir / f"{ps_el_only}.thr.el").write_text("0.1\n")

    header = f"#\t[-thrfmt filename]   {thr_dir}/%s.thr.%s Format for threshold filenames\n"
    found = extract_threshold_dir("nonexistent-bin", supported_alleles_header=header)
    assert found == str(thr_dir)

    assert has_threshold_files(found, ps_both, mode="binding_affinity")
    assert has_threshold_files(found, ps_both, mode="elution_score")
    assert not has_threshold_files(found, ps_el_only, mode="binding_affinity")
    assert has_threshold_files(found, ps_el_only, mode="elution_score")


# ---------------------------------------------------------------------------
# End-to-end fake-binary tests: mixed native + -hlapseudo + -hlaseq batches
# ---------------------------------------------------------------------------

def _write_executable(path: Path, body: str) -> str:
    path.write_text(f"#!{sys.executable}\n{body}", encoding="utf-8")
    path.chmod(path.stat().st_mode | stat.S_IXUSR)
    return str(path)


def test_netmhcpan42_mixed_native_hlapseudo_and_hlaseq_stub(tmp_path, monkeypatch):
    thr_dir = tmp_path / "data" / "threshold"
    thr_dir.mkdir(parents=True)
    ps_mafa = "YYAMYRENMTENAVNTLYLRVEYYTWAVMAYQWY"
    ps_dla = "YYAMYRETAETRYVDTLYRTYSDYTWATDNYTWY"
    (thr_dir / f"{ps_mafa}.thr.el").write_text("0.1\n")
    (thr_dir / f"{ps_mafa}.thr.ba").write_text("0.2\n")
    invocations_log = tmp_path / "invocations.log"

    fake_bin = _write_executable(
        tmp_path / "fake_netmhcpan42",
        textwrap.dedent(f"""\
            import sys
            args = sys.argv[1:]
            if "-listMHC" in args:
                print("# [-thrfmt filename] {thr_dir}/%s.thr.%s Format")
                print("HLA-A02:01")
                sys.exit(0)
            with open({str(invocations_log)!r}, "a") as log:
                log.write(" ".join(args) + "\\n")
            f_idx = args.index("-f")
            peptides = [l.strip() for l in open(args[f_idx + 1]) if l.strip()]
            print("# NetMHCpan version 4.2c")
            print("-" * 80)
            print(" Pos MHC Peptide Core Of Gp Gl Ip Il Icore Identity Score_EL %Rank_EL Score_BA %Rank_BA Aff(nM)")
            print("-" * 80)
            if "-hlaseq" in args:
                hs_path = args[args.index("-hlaseq") + 1]
                seq_lines = [l.strip() for l in open(hs_path) if l.strip() and not l.startswith(">")]
                assert seq_lines and len(seq_lines[0]) >= 160
                for idx, pep in enumerate(peptides, 1):
                    print(f"{{idx}} USER_DEF {{pep}} {{pep}} 0 0 0 0 0 {{pep}} PEPLIST 0.123456 NA 0.234567 NA 4321.50")
            elif "-hlapseudo" in args:
                ps_path = args[args.index("-hlapseudo") + 1]
                an_path = args[args.index("-allname") + 1]
                ps_map = dict(line.split() for line in open(ps_path) if line.strip())
                an_map = dict(line.split() for line in open(an_path) if line.strip())
                alleles = args[args.index("-a") + 1].split(",")
                for a in alleles:
                    assert a in ps_map and a in an_map
                    for idx, pep in enumerate(peptides, 1):
                        print(f"{{idx}} {{an_map[a]}} {{pep}} {{pep}} 0 0 0 0 0 {{pep}} PEPLIST 0.779043 0.102 0.821151 0.053 6.92")
            else:
                alleles = args[args.index("-a") + 1].split(",")
                for a in alleles:
                    for idx, pep in enumerate(peptides, 1):
                        print(f"{{idx}} {{a}} {{pep}} {{pep}} 0 0 0 0 0 {{pep}} PEPLIST 0.500000 1.250 0.600000 0.800 50.00")
            print("-" * 80)
        """),
    )

    resolved_map = {
        "Mafa-A1*001:01": ResolvedMhcseqsAllele(
            allele="Mafa-A1*001:01",
            mhc_class="I",
            pseudosequence=ps_mafa,
            mature_sequence="M" * 182,
            source_allele="Mafa-A1*001:01",
            source="ipd_mhc",
        ),
        "DLA-88*001:01": ResolvedMhcseqsAllele(
            allele="DLA-88*001:01",
            mhc_class="I",
            pseudosequence=ps_dla,
            mature_sequence="D" * 181,
            source_allele="DLA-88*001:01",
            source="ipd_mhc",
        ),
    }
    monkeypatch.setattr(
        "mhctools.netmhc_pan4_base.resolve_netmhcpan_allele",
        lambda allele: resolved_map.get(allele),
    )
    bcp._supported_alleles_cache.pop((fake_bin, "-listMHC"), None)
    bcp._supported_alleles_header_cache.pop((fake_bin, "-listMHC"), None)

    predictor = NetMHCpan42(
        alleles=["HLA-A*02:01", "Mafa-A1*001:01", "DLA-88*001:01"],
        program_name=fake_bin,
        process_limit=2,
    )
    provenance = predictor.allele_provenance()
    assert provenance["native_alleles"]["HLA-A*02:01"] == "HLA-A02:01"
    assert provenance["native_alleles"]["Mafa-A1*001:01"].startswith("mhcseqs:hlapseudo:")
    assert provenance["native_alleles"]["DLA-88*001:01"].startswith("mhcseqs:hlaseq:")

    results = predictor.predict(["SIINFEKL", "CTPYDINQM"])
    assert len(results) == 2
    by_allele = {
        (p.peptide, p.allele, p.kind): p
        for r in results
        for p in r.preds
    }
    assert {p.allele for r in results for p in r.preds} == {
        "HLA-A*02:01", "Mafa-A1*001:01", "DLA-88*001:01"}
    # Native allele keeps rank
    assert by_allele[("SIINFEKL", "HLA-A*02:01", Kind.pMHC_presentation)].percentile_rank == pytest.approx(1.25)
    # Threshold-backed synonym gets full rank via -hlapseudo
    assert by_allele[("CTPYDINQM", "Mafa-A1*001:01", Kind.pMHC_presentation)].percentile_rank == pytest.approx(0.102)
    assert by_allele[("CTPYDINQM", "Mafa-A1*001:01", Kind.pMHC_affinity)].value == pytest.approx(6.92)
    # Novel pseudosequence gets scores & IC50 with percentile_rank=None and canonical allele (never USER_DEF)
    dla_aff = by_allele[("SIINFEKL", "DLA-88*001:01", Kind.pMHC_affinity)]
    dla_el = by_allele[("SIINFEKL", "DLA-88*001:01", Kind.pMHC_presentation)]
    assert dla_aff.value == pytest.approx(4321.50)
    assert dla_aff.percentile_rank is None
    assert dla_el.score == pytest.approx(0.123456)
    assert dla_el.percentile_rank is None

    # Legacy predict_peptides also handles USER_DEF + NA ranks cleanly
    bps = predictor.predict_peptides(["SIINFEKL"])
    assert {bp.allele for bp in bps} == {"HLA-A*02:01", "Mafa-A1*001:01", "DLA-88*001:01"}
    dla_bp = [bp for bp in bps if bp.allele == "DLA-88*001:01"][0]
    assert dla_bp.percentile_rank is None
    assert dla_bp.affinity == pytest.approx(4321.50)

    # predict_pairs with skip_unsupported=True skips truly unknown alleles cleanly
    pair_results = predictor.predict_pairs(
        [
            ("SIINFEKL", "HLA-A*02:01"),
            ("CTPYDINQM", "Mafa-A1*001:01"),
            ("SIINFEKL", "DLA-88*001:01"),
            ("SIINFEKL", "DLA-88*999:99"),
        ],
        skip_unsupported=True,
    )
    assert [r is not None for r in pair_results] == [True, True, True, False]
    assert pair_results[2].preds[0].allele == "DLA-88*001:01"

    # Truly unknown allele still fails loudly
    with pytest.raises(UnsupportedAllele):
        NetMHCpan42(alleles=["DLA-88*999:99"], program_name=fake_bin)

    # Verify all three invocation modes were actually exercised
    log_text = invocations_log.read_text()
    assert "-a HLA-A02:01" in log_text
    assert "-hlapseudo " in log_text and "-allname " in log_text
    assert "-hlaseq " in log_text


def test_netmhciipan43_mixed_native_hlapseudo_and_hlaseq_stub(tmp_path, monkeypatch):
    thr_dir = tmp_path / "data" / "thresholds"
    thr_dir.mkdir(parents=True)
    ps_syn = "QEFFIASGAAVDAIMWLFLECYDLQRATYHVGFT"
    ps_nov = "QEFFIASGAAVDATMEASFEYYVIQETTYHVIFT"
    (thr_dir / f"{ps_syn}.thr.el").write_text("0.1\n")
    (thr_dir / f"{ps_syn}.thr.ba").write_text("0.2\n")
    invocations_log = tmp_path / "iipan_invocations.log"

    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    fake_bin = _write_executable(
        bin_dir / "fake_netmhciipan43",
        textwrap.dedent(f"""\
            import sys
            args = sys.argv[1:]
            if "-list" in args:
                print("# NetMHCIIpan version 4.3e")
                print("DRB1_0101")
                sys.exit(0)
            with open({str(invocations_log)!r}, "a") as log:
                log.write(" ".join(args) + "\\n")
            f_idx = args.index("-f")
            peptides = [l.strip() for l in open(args[f_idx + 1]) if l.strip()]
            print("# NetMHCIIpan version 4.3e")
            print("-" * 80)
            print(" Pos MHC Peptide Of Core Core_Rel Inverted Identity Score_EL %Rank_EL Exp_Bind Score_BA %Rank_BA Affinity(nM)")
            print("-" * 80)
            if "-hlaseq" in args:
                assert "-hlaseqA" in args
                for idx, pep in enumerate(peptides, 1):
                    print(f"{{idx}} USER_DEF {{pep}} 2 {{pep[:9]}} 0.800 0 Sequence 0.245115 NA NA 0.397085 NA 680.89")
            elif "-hlapseudo" in args:
                assert "-allname" not in args
                ps_path = args[args.index("-hlapseudo") + 1]
                ps_map = dict(line.split() for line in open(ps_path) if line.strip())
                alleles = args[args.index("-a") + 1].split(",")
                for a in alleles:
                    assert a in ps_map
                    for idx, pep in enumerate(peptides, 1):
                        print(f"{{idx}} {{a}} {{pep}} 2 {{pep[:9]}} 0.900 0 Sequence 0.879275 0.58 NA 0.708546 2.86 23.42")
            else:
                alleles = args[args.index("-a") + 1].split(",")
                for a in alleles:
                    for idx, pep in enumerate(peptides, 1):
                        print(f"{{idx}} {{a}} {{pep}} 2 {{pep[:9]}} 0.950 0 Sequence 0.800000 0.75 NA 0.700000 1.50 30.00")
            print("-" * 80)
        """),
    )

    resolved_map = {
        "Mafa-DRB1*03:01": ResolvedMhcseqsAllele(
            allele="Mafa-DRB1*03:01",
            mhc_class="II",
            pseudosequence=ps_syn,
            mature_sequence="B" * 237,
            alpha_sequence="A" * 229,
            source_allele="Mafa-DRA*01:01/Mafa-DRB1*03:01",
            source="ipd_mhc",
        ),
        "DLA-DRB1*001:01": ResolvedMhcseqsAllele(
            allele="DLA-DRB1*001:01",
            mhc_class="II",
            pseudosequence=ps_nov,
            mature_sequence="D" * 89,
            alpha_sequence="E" * 229,
            source_allele="DLA-DRA/DLA-DRB1*001:01",
            source="ipd_mhc",
        ),
    }
    monkeypatch.setattr(
        "mhctools.netmhcii_pan.resolve_netmhciipan_allele",
        lambda allele: resolved_map.get(allele),
    )
    bcp._supported_alleles_cache.pop((fake_bin, "-list"), None)
    bcp._supported_alleles_header_cache.pop((fake_bin, "-list"), None)

    predictor = NetMHCIIpan43(
        alleles=["HLA-DRB1*01:01", "Mafa-DRB1*03:01", "DLA-DRB1*001:01"],
        program_name=fake_bin,
        mode="binding_affinity",
        process_limit=2,
    )
    results = predictor.predict(["PKYVKQNTLKLAT"])
    assert len(results) == 1
    by_allele = {(p.allele, p.kind): p for p in results[0].preds}
    assert {p.allele for p in results[0].preds} == {
        "HLA-DRB1*01:01", "Mafa-DRB1*03:01", "DLA-DRB1*001:01"}
    assert by_allele[("Mafa-DRB1*03:01", Kind.pMHC_presentation)].percentile_rank == pytest.approx(0.58)
    assert by_allele[("DLA-DRB1*001:01", Kind.pMHC_affinity)].value == pytest.approx(680.89)
    assert by_allele[("DLA-DRB1*001:01", Kind.pMHC_affinity)].percentile_rank is None

    log_text = invocations_log.read_text()
    assert "-hlapseudo " in log_text
    assert "-hlaseqA " in log_text and "-hlaseq " in log_text


def test_missing_mhcseqs_still_raises_unsupported_allele(tmp_path, monkeypatch):
    fake_bin = _write_executable(
        tmp_path / "fake_netmhcpan_nomhcseqs",
        textwrap.dedent("""\
            import sys
            if "-listMHC" in sys.argv[1:]:
                print("HLA-A02:01")
                sys.exit(0)
        """),
    )
    clear_mhcseqs_catalog_cache()
    monkeypatch.setattr(
        "mhctools.mhcseqs_alleles.load_mhcseqs_catalog",
        lambda: (None, None),
    )
    with pytest.raises(UnsupportedAllele):
        NetMHCpan42(alleles=["DLA-88*001:01"], program_name=fake_bin)


# ---------------------------------------------------------------------------
# Live integration tests (require netMHCpan-4.2 / netMHCIIpan-4.3 + mhcseqs)
# ---------------------------------------------------------------------------

def _mhcseqs_ready() -> bool:
    try:
        import mhcseqs  # type: ignore[import-not-found]
        mhcseqs.load_catalog()
        return True
    except Exception:
        return False


@pytest.mark.requires_external_tool
def test_live_netmhcpan42_uncataloged_ipd_mhc_alleles():
    if shutil.which("netMHCpan-4.2") is None or not _mhcseqs_ready():
        pytest.skip("requires netMHCpan-4.2 and mhcseqs catalog")

    # DLA08197 has both groove boundaries. DLA07967 is a partial record.
    predictor = NetMHCpan42(
        alleles=["DLA-64*001:01", "DLA-12*001:01", "FLA-E*003:01", "Mafa-A1*001:01"],
        program_name="netMHCpan-4.2",
        mode="binding_affinity",
    )
    peptides = ["SIINFEKL", "CTPYDINQM"]
    results = predictor.predict(peptides)
    assert len(results) == 2

    by_key = {
        (p.peptide, p.allele, p.kind): p
        for r in results
        for p in r.preds
    }
    observed_alleles = {p.allele for r in results for p in r.preds}
    assert observed_alleles == {
        "DLA-64*001:01", "DLA-12*001:01", "FLA-E*003:01", "Mafa-A1*001:01"}
    assert "USER_DEF" not in observed_alleles

    # Mafa-A1*001:01 shares Mamu-A1*001:01's 34-aa pseudosequence -> exact match!
    mamu = NetMHCpan42(
        alleles=["Mamu-A1*001:01"],
        program_name="netMHCpan-4.2",
        mode="binding_affinity",
    )
    mamu_results = mamu.predict(peptides)
    mamu_by_key = {
        (p.peptide, p.kind): p
        for r in mamu_results
        for p in r.preds
    }
    for pep in peptides:
        for kind in (Kind.pMHC_affinity, Kind.pMHC_presentation):
            mafa_p = by_key[(pep, "Mafa-A1*001:01", kind)]
            mamu_p = mamu_by_key[(pep, kind)]
            assert mafa_p.score == pytest.approx(mamu_p.score, abs=1e-6)
            assert mafa_p.percentile_rank == pytest.approx(mamu_p.percentile_rank, abs=1e-6)
            if kind == Kind.pMHC_affinity:
                assert mafa_p.value == pytest.approx(mamu_p.value, abs=1e-3)
    # Canonical strong binder CTPYDINQM on Mafa-A1*001:01
    assert by_key[("CTPYDINQM", "Mafa-A1*001:01", Kind.pMHC_presentation)].percentile_rank <= 0.5

    # Novel pseudosequences return valid scores + IC50 and percentile_rank=None
    for novel_allele in ("DLA-64*001:01", "DLA-12*001:01", "FLA-E*003:01"):
        aff = by_key[("SIINFEKL", novel_allele, Kind.pMHC_affinity)]
        el = by_key[("SIINFEKL", novel_allele, Kind.pMHC_presentation)]
        assert aff.value is not None and aff.value > 0
        assert aff.percentile_rank is None
        assert el.score is not None and 0.0 <= el.score <= 1.0
        assert el.percentile_rank is None


@pytest.mark.requires_external_tool
def test_live_netmhciipan43_uncataloged_class2_alleles():
    if shutil.which("netMHCIIpan-4.3") is None or not _mhcseqs_ready():
        pytest.skip("requires netMHCIIpan-4.3 and mhcseqs catalog")

    predictor = NetMHCIIpan43(
        alleles=["DLA-DRB1*001:01", "Mafa-DRB1*03:01", "BoLA-DRB3*001:01"],
        program_name="netMHCIIpan-4.3",
        mode="binding_affinity",
    )
    results = predictor.predict(["PKYVKQNTLKLAT"])
    assert len(results) == 1
    observed = {p.allele for p in results[0].preds}
    assert observed == {"DLA-DRB1*001:01", "Mafa-DRB1*03:01", "BoLA-DRB3*001:01"}
    assert "USER_DEF" not in observed
    dla_aff = [
        p for p in results[0].preds
        if p.allele == "DLA-DRB1*001:01" and p.kind == Kind.pMHC_affinity
    ][0]
    assert dla_aff.value is not None and dla_aff.value > 0
    assert dla_aff.percentile_rank is None


def test_netmhcpan42_and_netmhciipan43_rank_calibrator_fills_only_missing_el_ranks(
        tmp_path, monkeypatch):
    from mhctools.rank_calibration import RankCalibrator

    # Fake NetMHCpan-4.2 binary emitting native rank for HLA-A*02:01 and NA for USER_DEF
    fake_c1 = _write_executable(
        tmp_path / "fake_netmhcpan42_cal",
        textwrap.dedent("""\
            import sys
            args = sys.argv[1:]
            if "-listMHC" in args:
                print("HLA-A02:01")
                sys.exit(0)
            print("# NetMHCpan version 4.2c")
            print("-" * 120)
            print(" Pos MHC Peptide Core Of Gp Gl Ip Il Icore Identity Score_EL %Rank_EL Score_BA %Rank_BA Aff(nM) BindLevel")
            print("-" * 120)
            if "-hlaseq" in args:
                print(" 1 USER_DEF SIINFEKL SII-NFEKL 0 0 0 3 1 SIINFEKL PEPLIST 0.800000 NA 0.500000 NA 500.00")
            else:
                print(" 1 HLA-A*02:01 SIINFEKL SII-NFEKL 0 0 0 3 1 SIINFEKL PEPLIST 0.800000 0.123 0.500000 1.234 500.00 <= SB")
            print("-" * 120)
        """),
    )
    # Fake NetMHCIIpan-4.3 binary emitting NA for USER_DEF
    fake_c2 = _write_executable(
        tmp_path / "fake_netmhciipan43_cal",
        textwrap.dedent("""\
            import sys
            args = sys.argv[1:]
            if "-list" in args:
                print("DRB1_0101")
                sys.exit(0)
            print("# NetMHCIIpan version 4.3e")
            print("-" * 120)
            print(" Pos MHC Peptide Of Core Core_Rel Inverted Identity Score_EL %Rank_EL Exp_Bind Score_BA %Rank_BA Affinity(nM) BindLevel")
            print("-" * 120)
            if "-hlaseq" in args:
                print(" 1 USER_DEF PKYVKQNTLKLAT 2 YVKQNTLKL 0.670 0 Sequence 0.750000 NA NA 0.397085 NA 680.89")
            else:
                print(" 1 DRB1_0101 PKYVKQNTLKLAT 2 YVKQNTLKL 0.670 0 Sequence 0.750000 0.420 0.50 0.397085 2.100 680.89 <= SB")
            print("-" * 120)
        """),
    )

    c1_rec = _FakeRecord("DLA-88*001:01", "I", "A" * 182)
    c2_a = _FakeRecord("DLA-DRA", "II", "C" * 229, groove1_len=None, groove2_len=None)
    c2_b = _FakeRecord("DLA-DRB1*001:01", "II", "D" * 89, groove1_len=None, groove2_len=None)
    cat = _FakeCatalog(
        records={"DLA-88*001:01": c1_rec, "DLA-DRB1*001:01": c2_b},
        pairs={"DLA-DRB1*001:01": (c2_a, c2_b)},
        pseudoseqs={
            ("DLA-88*001:01", "netmhcpan"): "YYAMYRETAETRYVDTLYRTYSDYTWATDNYTWY",
            ("DLA-DRB1*001:01", "netmhciipan"): "QEFFIASGAAVDAIMWLFLECYDLQRATYHVGFT",
        },
    )
    clear_mhcseqs_catalog_cache()
    monkeypatch.setattr(
        "mhctools.mhcseqs_alleles.load_mhcseqs_catalog",
        lambda: (_FakeMhcseqs(), cat),
    )

    # Calibrator gives score=0.80 -> ~20.0% for DLA-88*001:01 and ~1.0% for HLA-A*02:01
    c1_cal = RankCalibrator.fit_from_scores(
        {
            "DLA-88*001:01": [i / 100.0 for i in range(101)],
            "HLA-A*02:01": [0.01 * i / 100.0 for i in range(101)],
        },
        model_name="netmhcpan-4.2",
    )
    pred_c1 = NetMHCpan42(
        alleles=["HLA-A*02:01", "DLA-88*001:01"],
        program_name=fake_c1,
        mode="binding_affinity",
        rank_calibrator=c1_cal,
    )
    (res_c1,) = pred_c1.predict(["SIINFEKL"])
    by_key = {(p.allele, p.kind): p for p in res_c1.preds}
    # Native DTU ranks are never overwritten
    assert by_key[("HLA-A*02:01", Kind.pMHC_presentation)].percentile_rank == pytest.approx(0.123)
    assert by_key[("HLA-A*02:01", Kind.pMHC_affinity)].percentile_rank == pytest.approx(1.234)
    # Novel -hlaseq EL rank is calibrated using canonical DLA-88*001:01 curve (not pooled)
    assert by_key[("DLA-88*001:01", Kind.pMHC_presentation)].percentile_rank == pytest.approx(
        20.0, abs=1.5)
    # BA rank stays None so EL knots are not misapplied to BA scores
    assert by_key[("DLA-88*001:01", Kind.pMHC_affinity)].percentile_rank is None

    # predict_pairs() applies the exact same calibration
    (pair_res,) = pred_c1.predict_pairs([("SIINFEKL", "DLA-88*001:01")])
    pair_by_kind = {p.kind: p for p in pair_res.preds}
    assert pair_by_kind[Kind.pMHC_presentation].percentile_rank == pytest.approx(20.0, abs=1.5)
    assert pair_by_kind[Kind.pMHC_affinity].percentile_rank is None

    # Class II NetMHCIIpan-4.3 -hlaseq calibration
    c2_cal = RankCalibrator.fit_from_scores(
        {"DLA-DRB1*001:01": [i / 100.0 for i in range(101)]},
        model_name="netmhciipan-4.3",
    )
    pred_c2 = NetMHCIIpan43(
        alleles=["HLA-DRB1*01:01", "DLA-DRB1*001:01"],
        program_name=fake_c2,
        mode="binding_affinity",
        rank_calibrator=c2_cal,
    )
    (res_c2,) = pred_c2.predict(["PKYVKQNTLKLAT"])
    c2_by_key = {(p.allele, p.kind): p for p in res_c2.preds}
    assert c2_by_key[("HLA-DRB1*01:01", Kind.pMHC_presentation)].percentile_rank == pytest.approx(0.420)
    assert c2_by_key[("DLA-DRB1*001:01", Kind.pMHC_presentation)].percentile_rank == pytest.approx(
        25.0, abs=1.5)
    assert c2_by_key[("DLA-DRB1*001:01", Kind.pMHC_affinity)].percentile_rank is None
