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

"""Regression tests for PR 6a (#897, #904 items 1-4, #905 item 5, #906 hashing)."""

from collections import defaultdict
import os
from pathlib import Path
from subprocess import CalledProcessError
import sys
import tempfile
import time

import pytest

from mhctools import MixMHC2pred, MixMHCpred, PRIME
from mhctools.allele_normalization import (
    allele_identity_provenance,
    native_allele_identity,
)
import mhctools.artifacts as artifacts_mod
from mhctools.base_commandline_predictor import (
    BaseCommandlinePredictor,
    _normalized_supported_cache,
    _read_command_outputs,
)
from mhctools.base_predictor import BasePredictor
from mhctools.binding_prediction import BindingPrediction
from mhctools.binding_prediction_collection import BindingPredictionCollection
from mhctools.cleanup_context import CleanupFiles
from mhctools.netcleave import NetCleave
import mhctools.optional_backend as optional_backend
from mhctools.optional_backend import (
    clear_sha256_cache,
    probe_executable,
    sha256_file,
)
from mhctools.parsing import (
    parse_netmhc3_stdout,
    parse_netmhc4_stdout,
    parse_netmhccons_stdout,
    parse_netmhciipan43_stdout,
    parse_netmhcpan3_stdout,
    parse_netmhcpan4_stdout,
    parse_netmhcpan41_stdout,
    parse_netmhcpan_stdout,
    parse_netmhcpan_to_preds,
)
from mhctools.process_helpers import (
    DeferredOutputFile,
    run_multiple_commands_redirect_stdout,
)
from tests.snapshot_fixtures import populate_snapshot


# ---------------------------------------------------------------------------
# process_helpers: adaptive polling + DeferredOutputFile FD exhaustion guard
# ---------------------------------------------------------------------------

def test_adaptive_polling_completes_fast_commands_without_500ms_floor(tmp_path):
    """Short commands must not wait for the legacy 500 ms polling_freq floor."""
    commands = {}
    for i in range(4):
        out = DeferredOutputFile(prefix=f"fast_{i}_", dir=str(tmp_path))
        commands[out] = [sys.executable, "-c", f"print('ok-{i}')"]
    with CleanupFiles(files=list(commands)):
        t0 = time.monotonic()
        run_multiple_commands_redirect_stdout(
            commands, print_commands=False, process_limit=2, polling_freq=0.5)
        elapsed = time.monotonic() - t0
        # 2 batches of ~25ms Python subprocesses should complete far under 1.0s
        # (old flat 500ms polling added >= 1.0s of pure sleep for 2 sequential waves).
        assert elapsed < 2.0
        outputs = _read_command_outputs(commands)
        assert [o.strip() for o in outputs] == ["ok-0", "ok-1", "ok-2", "ok-3"]
        assert all(f.closed for f in commands)


def test_build_peptide_commands_uses_deferred_files_without_open_fds(tmp_path, monkeypatch):
    """Building hundreds of commands must not hold open output file descriptors."""
    monkeypatch.setattr(tempfile, "tempdir", str(tmp_path))
    predictor = BaseCommandlinePredictor.__new__(BaseCommandlinePredictor)
    predictor.program_name = "fakepan"
    predictor.peptide_mode_flags = ["-p"]
    predictor.allele_flag = "-a"
    predictor.length_flag = "-l"
    predictor.input_file_flag = "-f"
    predictor.tempdir_flag = None
    predictor.extra_flags = []
    predictor.max_alleles_per_command = 1
    predictor.max_peptides_per_file = 100
    predictor.group_peptides_by_length = False
    predictor.allow_X_in_peptides = False
    predictor.allow_lowercase_in_peptides = False
    predictor.min_peptide_length = 8
    predictor.max_peptide_length = None
    predictor._allele_cli_names = {}

    alleles = [f"HLA-A*02:{i:02d}" for i in range(1, 41)]
    commands, input_filenames, dirs = predictor._build_peptide_commands(
        peptides=["SIINFEKLL"], alleles=alleles)
    with CleanupFiles(files=list(commands), filenames=input_filenames, directories=dirs):
        assert len(commands) == 40
        assert all(isinstance(f, DeferredOutputFile) for f in commands)
        assert all(f.closed for f in commands)


def test_build_peptide_commands_cleans_up_on_mid_loop_failure(tmp_path, monkeypatch):
    monkeypatch.setattr(tempfile, "tempdir", str(tmp_path))
    predictor = BaseCommandlinePredictor.__new__(BaseCommandlinePredictor)
    predictor.program_name = "fakepan"
    predictor.peptide_mode_flags = ["-p"]
    predictor.allele_flag = "-a"
    predictor.length_flag = "-l"
    predictor.input_file_flag = "-f"
    predictor.tempdir_flag = "-tdir"
    predictor.extra_flags = []
    predictor.max_alleles_per_command = 1
    predictor.max_peptides_per_file = 100
    predictor.group_peptides_by_length = False
    predictor.allow_X_in_peptides = False
    predictor.allow_lowercase_in_peptides = False
    predictor.min_peptide_length = 8
    predictor.max_peptide_length = None
    predictor._allele_cli_names = {}

    calls = {"n": 0}
    orig_build = predictor._build_command

    def boom(*args, **kwargs):
        calls["n"] += 1
        if calls["n"] == 2:
            raise RuntimeError("mid-loop failure")
        return orig_build(*args, **kwargs)

    monkeypatch.setattr(predictor, "_build_command", boom)
    with pytest.raises(RuntimeError, match="mid-loop failure"):
        predictor._build_peptide_commands(
            peptides=["SIINFEKLL"],
            alleles=["HLA-A*02:01", "HLA-B*07:02"])
    assert list(tmp_path.iterdir()) == []


def test_run_commands_and_parse_closes_handles_on_non_called_process_error(tmp_path, monkeypatch):
    predictor = BaseCommandlinePredictor.__new__(BaseCommandlinePredictor)
    predictor.program_name = "fakepan"
    predictor.process_limit = 1
    handle = tempfile.NamedTemporaryFile("w+", dir=str(tmp_path), delete=False)

    def raise_interrupt(*args, **kwargs):
        raise KeyboardInterrupt("stop")

    monkeypatch.setattr(
        "mhctools.base_commandline_predictor.run_multiple_commands_redirect_stdout",
        raise_interrupt)
    with pytest.raises(KeyboardInterrupt):
        predictor.run_commands_and_parse(
            {handle: ["fakepan"]}, [], [], lambda text: [])
    assert handle.closed
    assert not os.path.exists(handle.name)


# ---------------------------------------------------------------------------
# BaseCommandlinePredictor: parallel predict_pairs & allele caching
# ---------------------------------------------------------------------------

def test_predict_pairs_runs_all_alleles_in_one_parallel_batch():
    """predict_pairs must submit all allele groups in one combined command batch."""
    class BatchSpyPredictor(BaseCommandlinePredictor):
        def __init__(self):
            self.program_name = "fakepan"
            self.peptide_mode_flags = ["-p"]
            self.allele_flag = "-a"
            self.length_flag = "-l"
            self.input_file_flag = "-f"
            self.supported_alleles_flag = "-listMHC"
            self.tempdir_flag = None
            self.extra_flags = []
            self.alleles = []
            self._supported_allele_names = frozenset({
                "HLA-A*02:01", "HLA-B*07:02", "HLA-C*07:02",
            })
            self._allele_cli_names = {}
            self.max_alleles_per_command = "auto"
            self.max_peptides_per_file = 100
            self.process_limit = 4
            self.group_peptides_by_length = False
            self.default_peptide_lengths = [9]
            self.allow_X_in_peptides = False
            self.allow_lowercase_in_peptides = False
            self.min_peptide_length = 8
            self.max_peptide_length = None
            self.parse_output_fn = None
            self.parse_to_preds_fn = None
            self.batch_sizes = []

        def prepare_allele_name(self, allele_name):
            return allele_name

        def run_commands_and_collect_predictions(
                self, commands, input_filenames, temp_dir_list,
                sequence_key_mapping=None):
            self.batch_sizes.append(len(commands))
            preds = []
            with CleanupFiles(
                    files=list(commands),
                    filenames=input_filenames,
                    directories=temp_dir_list):
                for _out, cmd in commands.items():
                    alleles = cmd[cmd.index("-a") + 1].split(",")
                    peps = Path(cmd[-1]).read_text().splitlines()
                    for a in alleles:
                        for p in peps:
                            preds.append(BindingPrediction(
                                peptide=p, allele=a, affinity=42.0,
                                prediction_method_name="fakepan"))
            return BindingPredictionCollection(preds)

    pred = BatchSpyPredictor()
    results = pred.predict_pairs(
        ["SIINFEKLL", "GILGFVFTL", "NLVPMVATV"],
        ["HLA-A*02:01", "HLA-B*07:02", "HLA-C*07:02"])
    # Single run_commands_and_collect_predictions call with all 3 commands combined.
    assert pred.batch_sizes == [3]
    assert [(r.preds[0].peptide, r.preds[0].allele) for r in results] == [
        ("SIINFEKLL", "HLA-A*02:01"),
        ("GILGFVFTL", "HLA-B*07:02"),
        ("NLVPMVATV", "HLA-C*07:02"),
    ]


def test_native_allele_identity_and_supported_allele_caching():
    native_allele_identity.cache_clear()
    assert native_allele_identity("HLA-A02:01") == "HLA-A*02:01"
    assert native_allele_identity("HLA-A02:01") == "HLA-A*02:01"
    assert native_allele_identity.cache_info().hits >= 1

    prov = allele_identity_provenance()
    assert prov["mhcgnomes"]

    raw = frozenset({"HLA-A02:01", "HLA-B07:02"})
    _normalized_supported_cache.clear()
    first = BaseCommandlinePredictor._normalized_supported_alleles("tool", "-list", raw)
    second = BaseCommandlinePredictor._normalized_supported_alleles("tool", "-list", raw)
    assert first is second

    # Sequence valid_alleles works cleanly without O(N*M) list scans.
    valid = [f"HLA-A*02:{i:02d}" for i in range(1, 50)]
    assert BasePredictor._check_hla_alleles(["HLA-A*02:01", "HLA-A*02:49"], valid) == [
        "HLA-A*02:01", "HLA-A*02:49",
    ]


# ---------------------------------------------------------------------------
# parsing.py: defaultdict mapping, duplicate rows, header Inverted, error checks
# ---------------------------------------------------------------------------

_NETMHCPAN41_DUP_ROWS = """\
# NetMHCpan version 4.1b
# Input is in PEPTIDE format
---------------------------------------------------------------------------------------------------------------------------
 Pos         MHC        Peptide      Core Of Gp Gl Ip Il        Icore        Identity  Score_EL %Rank_EL Score_BA %Rank_BA  Aff(nM) BindLevel
---------------------------------------------------------------------------------------------------------------------------
   1 HLA-A*02:01       SIINFEKL SII-NFEKL  0  0  0  3  1     SIINFEKL         PEPLIST 0.0100620    6.723 0.110414   20.171 15140.42
   1 HLA-A*02:01       SIINFEKL SII-NFEKL  0  0  0  3  1     SIINFEKL         PEPLIST 0.5000000    0.500 0.700000    1.000   120.00
---------------------------------------------------------------------------------------------------------------------------
"""


def test_parse_netmhcpan_stdout_preserves_duplicate_rows_and_defaultdict_mapping():
    mapping = defaultdict(lambda: "seq")
    preds = parse_netmhcpan_to_preds(
        _NETMHCPAN41_DUP_ROWS, sequence_key_mapping=mapping)
    assert len(preds) == 4
    assert all(p.source_sequence_name == "seq" for p in preds)

    bps = parse_netmhcpan_stdout(
        _NETMHCPAN41_DUP_ROWS, sequence_key_mapping=mapping, mode="binding_affinity")
    assert len(bps) == 2
    assert [bp.affinity for bp in bps] == [pytest.approx(15140.42), pytest.approx(120.0)]
    assert all(bp.source_sequence_name == "seq" for bp in bps)


def test_parse_netmhciipan43_ignores_inverted_word_in_comments():
    v40_with_inverted_comment = """\
# PWD : /tmp/my Inverted dir
# Allele: DRB1_0101
--------------------------------------------------------------------------------------------------------------------------------------------
 Pos           MHC              Peptide   Of        Core  Core_Rel        Identity      Score_EL %Rank_EL Exp_Bind      Score_BA  Affinity(nM) %Rank_BA  BindLevel
--------------------------------------------------------------------------------------------------------------------------------------------
   1     DRB1_0101      PAPAPSWPLSSSVPS    4   PSWPLSSSV     0.327        Sequence      0.000857    79.79       NA      0.327674       1442.91    54.35
"""
    mapping = defaultdict(lambda: "seq")
    rows = parse_netmhciipan43_stdout(
        v40_with_inverted_comment,
        sequence_key_mapping=mapping,
        mode="binding_affinity")
    assert len(rows) == 1
    assert rows[0].source_sequence_name == "seq"
    assert rows[0].affinity == pytest.approx(1442.91)
    assert rows[0].percentile_rank == pytest.approx(54.35)


@pytest.mark.parametrize("parser", [
    parse_netmhc3_stdout,
    parse_netmhc4_stdout,
    parse_netmhcpan3_stdout,
    parse_netmhcpan4_stdout,
    parse_netmhcpan41_stdout,
    parse_netmhccons_stdout,
])
def test_all_netmhc_parsers_detect_stdout_errors(parser):
    with pytest.raises(ValueError, match="failed"):
        parser("# Error: allele not supported\n")


# ---------------------------------------------------------------------------
# PRIME, MixMHC2pred, MixMHCpred, NetCleave diagnostics & deduplication
# ---------------------------------------------------------------------------

def test_prime_surfaces_diagnostics_on_error_and_empty_output_and_dedups(monkeypatch):
    monkeypatch.delenv("MIXMHCPRED_PYTHON", raising=False)
    with pytest.raises(ValueError, match="at least one allele"):
        PRIME(alleles=[])

    predictor = PRIME(alleles=["HLA-A*02:01"])
    monkeypatch.setattr(
        predictor, "_validate_mixmhcpred", lambda: ("/opt/MixMHCpred", "3.0"))

    # 1. CalledProcessError surfaces captured stdout/stderr.
    def fail_run(args, redirect_stdout_file, **kwargs):
        assert kwargs.get("redirect_stderr_to_stdout") is True
        redirect_stdout_file.write("MixMHCpred error: bad library\n")
        redirect_stdout_file.flush()
        raise CalledProcessError(1, "PRIME")

    monkeypatch.setattr("mhctools.prime.run_command", fail_run)
    with pytest.raises(RuntimeError, match="MixMHCpred error: bad library"):
        predictor.predict(["GILGFVFTL"])

    # 2. Pre-created "\n"-only output file with exit 0 raises ValueError with stdout.
    def blank_output_run(args, redirect_stdout_file, **kwargs):
        redirect_stdout_file.write("Error running MixMHCpred\n")
        redirect_stdout_file.flush()
        Path(args[args.index("-o") + 1]).write_text("\n")

    monkeypatch.setattr("mhctools.prime.run_command", blank_output_run)
    with pytest.raises(ValueError, match="Error running MixMHCpred"):
        predictor.predict(["GILGFVFTL"])

    # 3. Duplicate peptides are sent once to PRIME and restored in full order.
    seen_inputs = []

    def dedup_run(args, redirect_stdout_file, **kwargs):
        peps = Path(args[args.index("-i") + 1]).read_text().splitlines()
        seen_inputs.append(peps)
        Path(args[args.index("-o") + 1]).write_text(
            "Peptide\t%Rank_bestAllele\tScore_bestAllele\t%RankBinding_bestAllele\t"
            "BestAllele\t%Rank_A0201\tScore_A0201\t%RankBinding_A0201\n"
            "GILGFVFTL\t0.1\t0.9\t0.2\tA0201\t0.1\t0.9\t0.2\n"
        )

    monkeypatch.setattr("mhctools.prime.run_command", dedup_run)
    res = predictor.predict(["GILGFVFTL", "GILGFVFTL"])
    assert seen_inputs == [["GILGFVFTL"]]
    assert len(res) == 2
    assert res[0].preds[0].score == pytest.approx(0.9)
    assert res[1].preds[0].score == pytest.approx(0.9)


def test_mixmhc2pred_validates_alleles_dedups_cli_names_and_peptides_and_diagnostics(monkeypatch):
    with pytest.raises(ValueError, match="at least one allele"):
        MixMHC2pred(alleles=[])
    with pytest.raises(ValueError, match="human class-II"):
        MixMHC2pred(alleles=["HLA-A*02:01"])
    with pytest.raises(ValueError, match="explicit alpha/beta pair"):
        MixMHC2pred(alleles=["HLA-DQB1*06:02"])

    predictor = MixMHC2pred(alleles=["HLA-DRB1*15:01", "HLA-DRA*01:01/DRB1*15:01"])

    # CalledProcessError surfaces captured output.
    def fail_run(args, redirect_stdout_file, **kwargs):
        assert kwargs.get("redirect_stderr_to_stdout") is True
        redirect_stdout_file.write("MixMHC2pred invalid PWM\n")
        redirect_stdout_file.flush()
        raise CalledProcessError(2, "MixMHC2pred")

    monkeypatch.setattr("mhctools.mixmhc2pred.run_command", fail_run)
    with pytest.raises(RuntimeError, match="MixMHC2pred invalid PWM"):
        predictor.predict(["PKYVKQNTLKLAT"])

    # Native CLI allele names & input peptides are deduplicated while preserving
    # both canonical requested identities and duplicate peptide occurrences.
    seen_args = []
    seen_peps = []

    def ok_run(args, redirect_stdout_file, **kwargs):
        seen_args.append(args)
        seen_peps.append(Path(args[args.index("-i") + 1]).read_text().splitlines())
        Path(args[args.index("-o") + 1]).write_text(
            "Peptide\tContext\tBestAllele\t%Rank_best\tCore_best\tCoreP1_best\tSubSpec_best\t"
            "%Rank_DRB1_15_01\tScore_DRB1_15_01\n"
            "PKYVKQNTLKLAT\t\tDRB1_15_01\t2.5\tVKQNTLKLA\t4\t1\t2.5\t0.42\n"
        )

    monkeypatch.setattr("mhctools.mixmhc2pred.run_command", ok_run)
    results = predictor.predict(["PKYVKQNTLKLAT", "PKYVKQNTLKLAT"])
    allele_idx = seen_args[0].index("-a")
    next_flag_idx = seen_args[0].index("--no_context")
    assert seen_args[0][allele_idx + 1:next_flag_idx] == ["DRB1_15_01"]
    assert seen_peps == [["PKYVKQNTLKLAT"]]
    assert len(results) == 2
    assert [p.allele for p in results[0].preds] == [
        "HLA-DRB1*15:01", "HLA-DRA*01:01/DRB1*15:01",
    ]


def test_mixmhcpred_predict_deduplicates_peptides(monkeypatch):
    from types import SimpleNamespace
    from mhctools.pred import Kind, PeptideResult, Prediction

    predictor = MixMHCpred(alleles=["HLA-A*02:01"])
    seen = []

    def fake_detailed(peptides):
        seen.append(list(peptides))
        return SimpleNamespace(
            predictions=[
                PeptideResult(preds=(Prediction(
                    kind=Kind.pMHC_presentation, peptide=p,
                    allele="HLA-A*02:01", score=0.5, predictor_name="mixmhcpred"),))
                for p in peptides
            ],
        )

    monkeypatch.setattr(predictor, "predict_detailed", fake_detailed)
    results = predictor.predict(["GILGFVFTL", "SIINFEKL", "GILGFVFTL"])
    assert seen == [["GILGFVFTL", "SIINFEKL"]]
    assert [r.preds[0].peptide for r in results] == ["GILGFVFTL", "SIINFEKL", "GILGFVFTL"]
    # Distinct PeptideResult objects per occurrence.
    results[0].preds = ()
    assert len(results[2].preds) == 1


def test_netcleave_deduplicates_shared_7aa_cleavage_sites(tmp_path, monkeypatch):
    checkout = tmp_path / "netcleave"
    checkout.mkdir()
    populate_snapshot(checkout, "netcleave")
    model = checkout / "model"
    model.mkdir()
    (model / "model_model.h5").touch()
    predictor = NetCleave(netcleave_path=str(checkout), model_path=str(model))

    captured = []

    def fake_run(requests):
        captured.append(list(requests))
        return [0.1 * (i + 1) for i in range(len(requests))]

    monkeypatch.setattr(predictor, "_run_netcleave", fake_run)

    # All 5 lengths ending at the same C-terminal residue share one 7-aa site.
    protein = "AAAASIINFEKLDGH"
    res = predictor.predict_proteins({"p1": protein}, peptide_lengths=[8, 9, 10, 11, 12])
    # All windows ending at L|DGH share site FEKLDGH.
    sites_sent = [r[2] for r in captured[0]]
    assert len(sites_sent) == len(set(sites_sent))
    scores_at_ldgh = {
        r.cleavage.score
        for r in res["p1"]
        if r.cleavage is not None and r.cleavage.peptide.endswith("FEKL") and r.cleavage.c_flank == "DGH"
    }
    assert len(scores_at_ldgh) == 1

    # predict() also deduplicates identical 7-aa sites.
    captured.clear()
    pred_res = predictor.predict(
        ["AAAFEKL", "CCCFEKL", "DDDAAAA"],
        c_flanks=["DGH", "DGH", "QRS"])
    assert len(captured[0]) == 2
    assert pred_res[0].cleavage.score == pred_res[1].cleavage.score


# ---------------------------------------------------------------------------
# artifacts.py & optional_backend.py: probe_executable, sha256 cache, fetch
# ---------------------------------------------------------------------------

def test_probe_executable_case_insensitive_and_non_utf8():
    cap = probe_executable(
        sys.executable,
        args=("-c", "import sys; sys.stdout.buffer.write(b'\\xff FATAL ERROR\\n')"),
        failure_patterns=("fatal error",),
    )
    assert cap.located is True
    assert cap.runnable is False
    assert "failure marker" in cap.reason


def test_resolve_revision_rejects_empty_version():
    snapshot = artifacts_mod._SNAPSHOTS["deeptap"]
    with pytest.raises(ValueError, match="tested only at revision"):
        artifacts_mod._resolve_revision("deeptap", snapshot, "")
    with pytest.raises(ValueError, match="tested only at revision"):
        artifacts_mod._resolve_revision("deeptap", snapshot, "   ")
    assert artifacts_mod._resolve_revision("deeptap", snapshot, snapshot.revision[:8]) == snapshot.revision


def test_fetch_mixtcrpred_with_data_dir_reports_fetched_snapshot_not_user_home(tmp_path, monkeypatch):
    user_checkout = tmp_path / "user-mixtcrpred"
    user_checkout.mkdir()
    populate_snapshot(user_checkout, "mixtcrpred")
    monkeypatch.setenv("MIXTCRPRED_HOME", str(user_checkout))

    target_data_dir = tmp_path / "managed-data"
    managed_snapshot = artifacts_mod.managed_path("mixtcrpred", data_dir=target_data_dir)
    managed_snapshot.mkdir(parents=True)
    populate_snapshot(managed_snapshot, "mixtcrpred")
    (managed_snapshot / ".mhctools-artifact.json").write_text(
        '{"name":"mixtcrpred","repository":"%s","revision":"%s"}\n'
        % (
            artifacts_mod._SNAPSHOTS["mixtcrpred"].repository,
            artifacts_mod._SNAPSHOTS["mixtcrpred"].revision,
        )
    )

    fetched_paths = []
    monkeypatch.setattr(
        "mhctools.mixtcrpred.fetch_models",
        lambda mixtcrpred_path, **kwargs: fetched_paths.append(str(mixtcrpred_path)))

    status = artifacts_mod.fetch(
        "mixtcrpred",
        data_dir=target_data_dir,
        models=["A0201_GILGFVFTL"],
    )
    assert fetched_paths == [str(managed_snapshot)]
    assert status.path == str(managed_snapshot)
    assert status.manager == "mhctools"


def test_sha256_file_stat_cache_reuses_large_unchanged_files_and_invalidates_on_change(
        tmp_path, monkeypatch):
    clear_sha256_cache()
    big = tmp_path / "weights.bin"
    big.write_bytes(b"A" * (300 * 1024))
    # Backdate mtime past the 50 ms coarse-clock racy window.
    old_ts = time.time() - 5.0
    os.utime(big, (old_ts, old_ts))

    real_sha256 = optional_backend.hashlib.sha256
    hash_calls = {"n": 0}

    def counting_sha256(*args, **kwargs):
        hash_calls["n"] += 1
        return real_sha256(*args, **kwargs)

    monkeypatch.setattr(optional_backend.hashlib, "sha256", counting_sha256)
    first = sha256_file(big)
    second = sha256_file(big)
    assert first == second
    assert hash_calls["n"] == 1

    # Explicit bypass re-hashes from disk.
    third = sha256_file(big, use_cache=False)
    assert third == first
    assert hash_calls["n"] == 2

    # Modifying content invalidates the stat key immediately.
    big.write_bytes(b"B" * (300 * 1024 + 1))
    fourth = sha256_file(big)
    assert fourth != first
    assert hash_calls["n"] == 3


def test_cached_inspect_bundle_reuses_verified_bundle_and_detects_tampering(tmp_path, monkeypatch):
    from datacache import install_bundle

    artifacts_mod.clear_bundle_verification_cache()
    src = tmp_path / "src"
    src.mkdir()
    payload = src / "model.bin"
    payload.write_bytes(b"model-payload-bytes")
    digest = sha256_file(payload, use_cache=False)
    assets = {"model.bin": {"url": "https://example.invalid/model.bin", "size": len(b"model-payload-bytes"), "sha256": digest}}

    store = tmp_path / "store"
    install_bundle(store, assets, source_paths={"model.bin": payload})
    # Backdate files in the installed bundle past the 50 ms racy window.
    old_ts = time.time() - 5.0
    for item in store.rglob("*"):
        if item.is_file():
            os.utime(item, (old_ts, old_ts))

    real_inspect = artifacts_mod.inspect_bundle
    full_checks = {"n": 0}

    def spy_inspect(root, spec_assets=None, *, verify_files=True):
        if verify_files:
            full_checks["n"] += 1
        return real_inspect(root, spec_assets, verify_files=verify_files)

    monkeypatch.setattr(artifacts_mod, "inspect_bundle", spy_inspect)
    first = artifacts_mod._cached_inspect_bundle(store, assets)
    second = artifacts_mod._cached_inspect_bundle(store, assets)
    assert first.verified and second.verified
    assert full_checks["n"] == 1

    # Tampering invalidates cache and triggers a fresh verification failure.
    installed = Path(first.bundle) / "model.bin"
    installed.write_bytes(b"tampered-bytes!!!!!")
    third = artifacts_mod._cached_inspect_bundle(store, assets)
    assert not third.verified
    assert full_checks["n"] == 2
