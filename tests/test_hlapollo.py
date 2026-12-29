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

"""Unit tests for the HLApollo flanked presentation predictor wrapper (#921)."""

from __future__ import annotations

from pathlib import Path
import stat
import sys
import textwrap

import pandas as pd
import pytest

from mhctools import (
    AlleleRankTable,
    HLApollo,
    Kind,
    RankCalibrator,
    format_hlapollo_flanks,
    hlapollo_runtime_available,
    resolve_hlapollo_path,
)
from mhctools.hlapollo import (
    AUTO_LARGE_CHUNK_SIZE,
    AUTO_MAX_CHUNK_SIZE,
    AUTO_MIN_CHUNK_SIZE,
    parse_hlapollo_csv,
    resolve_hlapollo_chunk_size,
)
from mhctools.pred import COLUMNS
from mhctools.unsupported_allele import UnsupportedAllele
from mhctools.unsupported_residue import UnsupportedResidueError


def _write_executable(path: Path, body: str) -> str:
    path.write_text(f"#!{sys.executable}\n{body}", encoding="utf-8")
    path.chmod(path.stat().st_mode | stat.S_IXUSR)
    return str(path)


def _fake_hlapollo_binary(tmp_path: Path, *, log_file: Path | None = None, mode: str = "ok") -> str:
    log_expr = repr(str(log_file)) if log_file is not None else "None"
    return _write_executable(
        tmp_path / "HLA-Apollo",
        textwrap.dedent(f"""\
            import csv, os, sys

            # Verify UTF-8 locale and single-thread ONNX env are always passed (#921).
            assert os.environ.get("LANG") == "C.UTF-8", os.environ.get("LANG")
            assert os.environ.get("LC_ALL") == "C.UTF-8", os.environ.get("LC_ALL")
            assert os.environ.get("PYTHONUTF8") == "1", os.environ.get("PYTHONUTF8")
            assert os.environ.get("OMP_NUM_THREADS") == "1", os.environ.get("OMP_NUM_THREADS")

            args = sys.argv[1:]
            in_csv = args[0]
            out_csv = args[args.index("-o") + 1]
            with open(in_csv, newline="") as fh:
                rows = list(csv.DictReader(fh))
            if {log_expr} is not None:
                with open({log_expr}, "a") as lf:
                    lf.write(f"n={{len(rows)}} rows={{rows}}\\n")

            fieldnames = [
                "allele", "peptide", "n_flank", "c_flank",
                "mhc_pred_0", "mhc_pred_0_rank",
                "invalid_allele", "invalid_aa", "invalid_length",
                "train_allele", "peptide_length",
            ]
            with open(out_csv, "w", newline="") as fh:
                writer = csv.DictWriter(fh, fieldnames=fieldnames)
                writer.writeheader()
                for row in rows:
                    pep = row["peptide"]
                    allele = row["allele"]
                    nf = row["n_flank"]
                    cf = row["c_flank"]
                    assert len(nf) == 10 and len(cf) == 10
                    # Deterministic synthetic logit incorporating peptide, allele, and flanks
                    flank_bonus = 1.0 if "K" in nf else 0.0
                    logit = (2.5 if pep == "GILGFVFTL" and allele == "A*02:01" else -3.5) + flank_bonus
                    global_rank = 0.25 if logit > 0 else 42.5
                    writer.writerow({{
                        "allele": allele,
                        "peptide": pep,
                        "n_flank": nf,
                        "c_flank": cf,
                        "mhc_pred_0": f"{{logit:.4f}}",
                        "mhc_pred_0_rank": f"{{global_rank:.2f}}",
                        "invalid_allele": "True" if {mode!r} == "invalid_allele" else "False",
                        "invalid_aa": "True" if {mode!r} == "invalid_aa" else "False",
                        "invalid_length": "True" if {mode!r} == "invalid_length" else "False",
                        "train_allele": "False" if allele == "C*07:06" else "True",
                        "peptide_length": str(len(pep)),
                    }})
        """),
    )


# ---------------------------------------------------------------------------
# Flank formatting, allele validation, and CSV parser tests
# ---------------------------------------------------------------------------

def test_format_hlapollo_flanks_padding_slicing_and_validation():
    assert format_hlapollo_flanks("", "") == ("**********", "**********")
    assert format_hlapollo_flanks("knlgt", "nkmtea") == ("*****KNLGT", "NKMTEA****")
    assert format_hlapollo_flanks("ACDEFGHIKLMNPQR", "STVWYACDEFGHIKL") == (
        "GHIKLMNPQR",
        "STVWYACDEF",
    )
    # Explicit '*' padding passes through cleanly
    assert format_hlapollo_flanks("*****KNLGT", "NKMTEA****") == (
        "*****KNLGT", "NKMTEA****")

    with pytest.raises(UnsupportedResidueError):
        format_hlapollo_flanks("ABCX", "", peptide="GILGFVFTL")
    with pytest.raises(UnsupportedResidueError):
        format_hlapollo_flanks("", "123", peptide="GILGFVFTL")


def test_hlapollo_rejects_non_hla_and_class2_alleles(tmp_path):
    fake_bin = _fake_hlapollo_binary(tmp_path)
    for bad_allele in ("H-2-Kb", "DLA-88*001:01", "HLA-DRB1*01:01", "HLA-E*01:01", "HLA-A*30:14L"):
        with pytest.raises(UnsupportedAllele):
            HLApollo(alleles=[bad_allele], program_name=fake_bin)


def test_parse_hlapollo_csv_diagnostic_guards(tmp_path):
    # Upstream example-style output table
    good = pd.DataFrame([{
        "allele": "A*02:01",
        "peptide": "GILGFVFTL",
        "n_flank": "*****KNLGT",
        "c_flank": "NKMTEA****",
        "mhc_pred_0": 1.75,
        "mhc_pred_0_rank": 0.42,
        "invalid_allele": False,
        "invalid_aa": False,
        "invalid_length": False,
        "train_allele": True,
        "peptide_length": 9,
    }])
    parsed = parse_hlapollo_csv(good, expected_rows=1)
    assert parsed["mhc_pred_0"].iloc[0] == pytest.approx(1.75)
    assert parsed["mhc_pred_0_rank"].iloc[0] == pytest.approx(0.42)
    assert bool(parsed["train_allele"].iloc[0]) is True

    # Row count mismatch raises loudly
    with pytest.raises(ValueError, match="1 row"):
        parse_hlapollo_csv(good, expected_rows=2)

    # Diagnostic flags fail loudly
    bad_allele = good.assign(invalid_allele=True)
    with pytest.raises(UnsupportedAllele, match="invalid allele"):
        parse_hlapollo_csv(bad_allele)

    bad_aa = good.assign(invalid_aa=True)
    with pytest.raises(UnsupportedResidueError, match="invalid amino acid"):
        parse_hlapollo_csv(bad_aa)

    bad_len = good.assign(invalid_length=True)
    with pytest.raises(ValueError, match="invalid peptide length"):
        parse_hlapollo_csv(bad_len)

    bad_rank = good.assign(mhc_pred_0_rank=150.0)
    with pytest.raises(ValueError, match="out of \\[0, 100\\]"):
        parse_hlapollo_csv(bad_rank)


# ---------------------------------------------------------------------------
# End-to-end binary backend tests (flanks, QC, calibration, sharding, proteins)
# ---------------------------------------------------------------------------

def test_hlapollo_binary_predict_detailed_flanks_and_calibration(tmp_path):
    log_file = tmp_path / "calls.log"
    fake_bin = _fake_hlapollo_binary(tmp_path, log_file=log_file)

    pred = HLApollo(
        alleles=["HLA-A*02:01", "HLA-C*07:06"],
        program_name=fake_bin,
    )
    assert pred.protein_flank_lengths() == (10, 10)
    assert pred.protein_input_flank_lengths() == (10, 10)
    assert pred.kind_support() == {
        Kind.pMHC_presentation: {"mhc_dependence": "single_allele", "mhc_class": "I"}
    }

    detailed = pred.predict_detailed(
        ["GILGFVFTL", "GILGFVFTL", "NLVPMVATV"],
        n_flanks=["KGILG", "KGILG", "AAAAA"],
        c_flanks=["TVPSER", "TVPSER", "GGGGG"],
    )
    assert len(detailed.predictions) == 3
    # Duplicate (peptide, n_flank, c_flank) deduplicated: 2 unique peptides x 2 alleles = 4 rows sent
    log_text = log_file.read_text()
    assert "n=4 " in log_text

    a02_pred = [p for p in detailed.predictions[0].preds if p.allele == "HLA-A*02:01"][0]
    c07_pred = [p for p in detailed.predictions[0].preds if p.allele == "HLA-C*07:06"][0]
    assert a02_pred.kind == Kind.pMHC_presentation
    assert a02_pred.score == pytest.approx(3.5)  # 2.5 + 1.0 K-flank bonus
    assert a02_pred.percentile_rank == pytest.approx(0.25)
    assert a02_pred.n_flank == "KGILG"
    assert a02_pred.c_flank == "TVPSER"
    assert "global pan-allele" in (a02_pred.measurement_context.detail or "")
    assert c07_pred.score == pytest.approx(-2.5)
    assert c07_pred.percentile_rank == pytest.approx(42.5)

    # last_qc and detailed.table preserve formatted flanks, global rank, and train_allele
    assert pred.last_qc is not None
    assert len(detailed.table) == 6
    assert detailed.table["n_flank"].iloc[0] == "*****KGILG"
    assert detailed.table["c_flank"].iloc[0] == "TVPSER****"
    train_by_allele = dict(zip(detailed.table["allele"], detailed.table["train_allele"]))
    assert train_by_allele["HLA-A*02:01"] is True
    assert train_by_allele["HLA-C*07:06"] is False

    # Per-allele RankCalibrator replaces global rank on Prediction.percentile_rank
    cal = RankCalibrator(
        model_name="hlapollo",
        rank_grid=(0.0, 50.0, 100.0),
        alleles={
            "HLA-A*02:01": AlleleRankTable((0.0, 50.0, 100.0), (5.0, 0.0, -10.0)),
            "HLA-C*07:06": AlleleRankTable((0.0, 50.0, 100.0), (5.0, -2.5, -10.0)),
        },
    )
    pred_cal = HLApollo(
        alleles=["HLA-A*02:01", "HLA-C*07:06"],
        program_name=fake_bin,
        rank_calibrator=cal,
    )
    cal_res = pred_cal.predict(["GILGFVFTL"], n_flanks=["KGILG"], c_flanks=["TVPSER"])
    by_a = {p.allele: p for p in cal_res[0].preds}
    assert by_a["HLA-A*02:01"].percentile_rank == pytest.approx(15.0)
    assert by_a["HLA-C*07:06"].percentile_rank == pytest.approx(50.0)
    # Upstream global rank is still preserved in last_qc
    assert pred_cal.last_qc["mhc_pred_0_rank"].tolist() == [0.25, 42.5]

    # rank_calibrator=False disables percentile_rank on Prediction
    pred_no_rank = HLApollo(
        alleles=["HLA-A*02:01"], program_name=fake_bin, rank_calibrator=False)
    assert pred_no_rank.predict(["GILGFVFTL"])[0].preds[0].percentile_rank is None


def test_hlapollo_multiprocess_sharding_and_predict_proteins(tmp_path):
    log_file = tmp_path / "sharded.log"
    fake_bin = _fake_hlapollo_binary(tmp_path, log_file=log_file)

    pred = HLApollo(
        alleles=["HLA-A*02:01", "HLA-B*27:05"],
        program_name=fake_bin,
        process_limit=2,
        chunk_size=2,
    )
    # 3 distinct peptides x 2 alleles = 6 unique rows -> 2 shards of 3 rows each
    results = pred.predict(["GILGFVFTL", "NLVPMVATV", "SIINFEKLL"])
    assert len(results) == 3
    lines = [line for line in log_file.read_text().splitlines() if line.strip()]
    assert len(lines) == 2

    # predict_proteins extracts exact 10-aa N/C flanks automatically
    seq = "SLLTEVETYVLSIIPGILGFVFTLTVPSERGLQRRRFVQ"
    by_prot = pred.predict_proteins({"M1": seq}, peptide_lengths=[9])
    hit = next(r for r in by_prot["M1"] if r.peptide == "GILGFVFTL")
    a02 = [p for p in hit.preds if p.allele == "HLA-A*02:01"][0]
    assert a02.n_flank == "VETYVLSIIP"
    assert a02.c_flank == "TVPSERGLQR"
    assert a02.offset == seq.index("GILGFVFTL")

    # predict_pairs + dataframe work even when alleles=None at construction
    pair_pred = HLApollo(program_name=fake_bin)
    df = pair_pred.predict_pairs_dataframe(
        [("GILGFVFTL", "A0201"), ("NLVPMVATV", "B2705")],
        n_flanks=["KGILG", ""],
        c_flanks=["TVPSER", ""],
        sample_name="s1",
    )
    assert list(df.columns) == list(COLUMNS)
    assert len(df) == 2
    assert df["allele"].tolist() == ["HLA-A*02:01", "HLA-B*27:05"]
    assert df["sample_name"].tolist() == ["s1", "s1"]


def test_hlapollo_length_and_residue_validation(tmp_path):
    fake_bin = _fake_hlapollo_binary(tmp_path)
    pred = HLApollo(alleles=["HLA-A*02:01"], program_name=fake_bin)
    with pytest.raises(ValueError, match="too short"):
        pred.predict(["AAAAAAA"])
    with pytest.raises(ValueError, match="too long"):
        pred.predict(["A" * 13])
    with pytest.raises(UnsupportedResidueError):
        pred.predict(["SIINFEKXL"])


def test_hlapollo_docker_backend_and_timeout_cleanup(tmp_path, monkeypatch):
    docker_log = tmp_path / "docker.log"
    fake_docker = _write_executable(
        tmp_path / "docker",
        textwrap.dedent(f"""\
            import csv, os, sys
            args = sys.argv[1:]
            with open({str(docker_log)!r}, "a") as lf:
                lf.write(" ".join(args) + "\\n")
            if args[:2] == ["image", "inspect"]:
                sys.exit(0)
            if args[:2] == ["rm", "--force"]:
                sys.exit(0)
            # Parse -v <host>:/work and write output.csv
            vol = args[args.index("-v") + 1]
            host_dir = vol.split(":")[0]
            in_csv = os.path.join(host_dir, "input.csv")
            out_csv = os.path.join(host_dir, "output.csv")
            with open(in_csv, newline="") as fh:
                rows = list(csv.DictReader(fh))
            with open(out_csv, "w", newline="") as fh:
                writer = csv.DictWriter(fh, fieldnames=[
                    "allele", "peptide", "n_flank", "c_flank",
                    "mhc_pred_0", "mhc_pred_0_rank",
                    "invalid_allele", "invalid_aa", "invalid_length",
                    "train_allele", "peptide_length",
                ])
                writer.writeheader()
                for row in rows:
                    writer.writerow({{
                        **row,
                        "mhc_pred_0": "1.25",
                        "mhc_pred_0_rank": "0.80",
                        "invalid_allele": "False",
                        "invalid_aa": "False",
                        "invalid_length": "False",
                        "train_allele": "True",
                        "peptide_length": str(len(row["peptide"])),
                    }})
        """),
    )

    # Simulate ARM64 host to verify automatic --platform linux/amd64
    monkeypatch.setattr("mhctools.hlapollo.platform.machine", lambda: "arm64")
    ok, msg = hlapollo_runtime_available(
        backend="docker", docker_executable=fake_docker, docker_image="hla-apollo:test")
    assert ok and "hla-apollo:test" in msg

    pred = HLApollo(
        alleles=["HLA-A*02:01"],
        backend="docker",
        docker_executable=fake_docker,
        docker_image="hla-apollo:test",
    )
    (res,) = pred.predict(["GILGFVFTL"], n_flanks=["KGILG"], c_flanks=["TVPSER"])
    assert res.presentation.score == pytest.approx(1.25)
    assert res.presentation.percentile_rank == pytest.approx(0.80)

    log_text = docker_log.read_text()
    assert "--platform linux/amd64" in log_text
    assert "-e LANG=C.UTF-8" in log_text
    assert "-e LC_ALL=C.UTF-8" in log_text
    assert "-e PYTHONUTF8=1" in log_text
    assert "-e OMP_NUM_THREADS=1" in log_text

    # On failure, docker rm --force cleans up the named container
    failing_docker = _write_executable(
        tmp_path / "docker_fail",
        textwrap.dedent(f"""\
            import sys
            args = sys.argv[1:]
            with open({str(docker_log)!r}, "a") as lf:
                lf.write("FAIL:" + " ".join(args) + "\\n")
            if args[:2] == ["rm", "--force"]:
                sys.exit(0)
            sys.exit(2)
        """),
    )
    failing_pred = HLApollo(
        alleles=["HLA-A*02:01"],
        backend="docker",
        docker_executable=failing_docker,
        docker_image="hla-apollo:test",
    )
    with pytest.raises(RuntimeError, match="HLApollo Docker backend failed"):
        failing_pred.predict(["GILGFVFTL"])
    assert "FAIL:rm --force mhctools-hlapollo-" in docker_log.read_text()


def test_resolve_hlapollo_path_env_and_directory(tmp_path, monkeypatch):
    fake_bin = _fake_hlapollo_binary(tmp_path)
    monkeypatch.setenv("HLAPOLLO_PATH", str(tmp_path))
    assert resolve_hlapollo_path() == fake_bin
    monkeypatch.setenv("HLAPOLLO_PATH", fake_bin)
    assert resolve_hlapollo_path() == fake_bin
    monkeypatch.setenv("HLAPOLLO_PATH", str(tmp_path / "does_not_exist"))
    with pytest.raises(FileNotFoundError, match="Genentech/HLApollo"):
        resolve_hlapollo_path()


def test_resolve_hlapollo_chunk_size_scales_with_workload_and_workers(tmp_path):
    # Interactive batches stay <= AUTO_MIN_CHUNK_SIZE so one worker handles them.
    assert resolve_hlapollo_chunk_size(100, num_workers=8) == AUTO_MIN_CHUNK_SIZE
    assert resolve_hlapollo_chunk_size(2_000, num_workers=16) == AUTO_MIN_CHUNK_SIZE

    # Medium batches keep at least AUTO_MIN_CHUNK_SIZE rows per worker.
    assert resolve_hlapollo_chunk_size(12_000, num_workers=64) == AUTO_MIN_CHUNK_SIZE
    assert resolve_hlapollo_chunk_size(12_000, num_workers=4) == 3_000

    # Large proteome batches scale into 10,000..25,000 rows per chunk.
    assert resolve_hlapollo_chunk_size(80_000, num_workers=64) == AUTO_LARGE_CHUNK_SIZE
    assert resolve_hlapollo_chunk_size(200_000, num_workers=16) == 12_500
    assert resolve_hlapollo_chunk_size(500_000, num_workers=8) == AUTO_MAX_CHUNK_SIZE

    # Explicit positive ints pass through unchanged; invalid inputs fail loudly.
    assert resolve_hlapollo_chunk_size(500_000, num_workers=8, chunk_size=750) == 750
    for bad in (0, -10, True, "fast"):
        with pytest.raises(ValueError, match="chunk_size"):
            resolve_hlapollo_chunk_size(1_000, num_workers=4, chunk_size=bad)

    fake_bin = _fake_hlapollo_binary(tmp_path)
    pred = HLApollo(alleles=["HLA-A*02:01"], program_name=fake_bin)
    assert pred.chunk_size == "auto"
    with pytest.raises(ValueError, match="chunk_size"):
        HLApollo(alleles=["HLA-A*02:01"], program_name=fake_bin, chunk_size="bad")
