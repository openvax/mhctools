# Copyright (c) 2016. Mount Sinai School of Medicine
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

"""Tests for the DeepTAP TAP-transport wrapper.

Parser and validation tests are binary-free. The end-to-end tests run only when
a DeepTAP checkout is available (``DEEPTAP_HOME`` pointing at a clone, with
``DEEPTAP_PYTHON`` optionally naming an interpreter that has torch +
pytorch-lightning).
"""

from tests.snapshot_fixtures import populate_snapshot
import os
from functools import cache
from tempfile import NamedTemporaryFile

import pytest

from mhctools.artifacts import resolve_artifact_path
from mhctools import DeepTAP, Kind
from mhctools.deeptap import (
    deeptap_runtime_available,
    parse_deeptap_results,
)
from mhctools.pred import VALUE_BEST_DIRECTIONS, best_direction


# Captured DeepTAP (classification) output, matching the committed demo.
_CLA_OUTPUT = (
    "peptide,pred_score,pred_label\n"
    "KADDDKPGA,0.2964,0\n"
    "AEASAAAAY,0.9795,1\n"
    "ALAKAGAAV,0.3405,0\n")

# Captured DeepTAP (regression) output — note the extra pred_affinity column.
_REG_OUTPUT = (
    "peptide,pred_score,pred_affinity,pred_label\n"
    "KADDDKPGA,0.2527,101416.8532,1\n"
    "AEASAAAAY,0.5676,788.6656,1\n"
    "ALAKAGAAV,0.3499,22637.9888,1\n")


def _write(text):
    with NamedTemporaryFile("w", suffix="_deeptap.csv", delete=False) as f:
        f.write(text)
        return f.name


# --- parser (binary-free) ---------------------------------------------------

def test_parse_deeptap_cla():
    path = _write(_CLA_OUTPUT)
    try:
        by_peptide = parse_deeptap_results(path, "cla")
    finally:
        os.remove(path)

    assert set(by_peptide) == {"KADDDKPGA", "AEASAAAAY", "ALAKAGAAV"}
    pred = by_peptide["AEASAAAAY"][0]
    assert pred.kind == Kind.tap_transport
    assert pred.predictor_name == "deeptap_cla"
    assert pred.peptide == "AEASAAAAY"
    assert pred.allele == ""
    assert pred.score == 0.9795
    assert pred.value is None


def test_parse_deeptap_reg_fills_value():
    path = _write(_REG_OUTPUT)
    try:
        by_peptide = parse_deeptap_results(path, "reg")
    finally:
        os.remove(path)

    pred = by_peptide["AEASAAAAY"][0]
    assert pred.kind == Kind.tap_transport
    assert pred.predictor_name == "deeptap_reg"
    assert pred.score == 0.5676
    assert pred.value == 788.6656  # predicted affinity, nM


def test_parse_deeptap_reg_requires_affinity_column():
    # A cla-shaped file has no pred_affinity, so reg parsing must reject it.
    path = _write(_CLA_OUTPUT)
    try:
        with pytest.raises(ValueError, match="pred_affinity"):
            parse_deeptap_results(path, "reg")
    finally:
        os.remove(path)


def test_tap_transport_value_direction():
    # Regression-mode affinity is nM: lower is stronger binding.
    assert VALUE_BEST_DIRECTIONS[Kind.tap_transport] == "min"
    assert best_direction(Kind.tap_transport, "value") == "min"
    assert best_direction(Kind.tap_transport, "score") == "max"


# --- construction / validation (no binary needed) ---------------------------

def _stub_home(tmp_path):
    return str(populate_snapshot(tmp_path, "deeptap"))


def test_default_kind_and_support(tmp_path):
    predictor = DeepTAP(deeptap_home=_stub_home(tmp_path))
    assert predictor._default_pred_kind() == Kind.tap_transport
    support = predictor.kind_support()[Kind.tap_transport]
    assert support["mhc_dependence"] == "none"
    assert support["mhc_class"] == "I"
    assert predictor.supported_kinds == (Kind.tap_transport,)


def test_rejects_bad_task_type(tmp_path):
    with pytest.raises(ValueError, match="task_type"):
        DeepTAP(task_type="bogus", deeptap_home=_stub_home(tmp_path))


def test_rejects_oversized_max_length(tmp_path):
    with pytest.raises(ValueError, match="pads peptides"):
        DeepTAP(deeptap_home=_stub_home(tmp_path), max_peptide_length=25)


def test_rejects_missing_home(tmp_path):
    # An empty directory is not a DeepTAP checkout.
    with pytest.raises(FileNotFoundError, match="deeptap.py"):
        DeepTAP(deeptap_home=str(tmp_path))


def test_peptide_validation(tmp_path):
    predictor = DeepTAP(deeptap_home=_stub_home(tmp_path))
    with pytest.raises(ValueError, match="up to 17"):
        predictor.predict(["A" * 18])
    with pytest.raises(ValueError, match="cannot encode"):
        predictor.predict(["SIINFEKL1"])
    with pytest.raises(ValueError, match="Empty peptide"):
        predictor.predict([""])


def test_predict_raises_when_output_omits_requested_peptide(tmp_path, monkeypatch):
    predictor = DeepTAP(task_type="cla", deeptap_home=_stub_home(tmp_path))

    def fake_run(args, **kwargs):
        outdir = args[args.index("-o") + 1]
        out_path = os.path.join(outdir, "deeptap_input_DeepTAP_cla_predresult.csv")
        with open(out_path, "w") as handle:
            handle.write("peptide,pred_score,pred_label\nAEASAAAAY,0.9795,1\n")

    monkeypatch.setattr("mhctools.deeptap.run_command", fake_run)
    with pytest.raises(ValueError, match="missing 1 requested peptide.*KADDDKPGA"):
        predictor.predict(["AEASAAAAY", "KADDDKPGA"])


# --- end-to-end (requires a DeepTAP checkout) -------------------------------

try:
    DEEPTAP_HOME = resolve_artifact_path("deeptap")
except FileNotFoundError:
    DEEPTAP_HOME = None

# The checkout alone is not enough: the sidecar defaults to the interpreter
# running the tests, which need not have torch or DeepTAP's pinned
# pytorch-lightning. Probed lazily and cached, so collecting the unit tests in
# this module does not pay for a subprocess that imports torch.
@cache
def _runtime_ready():
    return bool(DEEPTAP_HOME) and deeptap_runtime_available()

requires_deeptap = pytest.mark.skipif(
    "not _runtime_ready()",
    reason="DeepTAP not runnable (set DEEPTAP_HOME to a clone and "
           "DEEPTAP_PYTHON to an interpreter with torch + pytorch-lightning; "
           "see docs/testing.md)")


@pytest.mark.requires_external_tool
@requires_deeptap
def test_deeptap_end_to_end_cla():
    predictor = DeepTAP(task_type="cla", deeptap_home=DEEPTAP_HOME)
    peptides = ["KADDDKPGA", "AEASAAAAY", "ALAKAGAAV"]
    results = predictor.predict(peptides)

    assert len(results) == len(peptides)
    for result, peptide in zip(results, peptides):
        assert result.peptide == peptide
        assert len(result.preds) == 1
        pred = result.preds[0]
        assert pred.kind == Kind.tap_transport
        assert pred.allele == ""
        assert 0.0 <= pred.score <= 1.0
        assert result.tap_transport is pred

    # DeepTAP is deterministic; these match the committed demo scores.
    by_peptide = {r.peptide: r.preds[0].score for r in results}
    assert by_peptide["AEASAAAAY"] == pytest.approx(0.9795, abs=1e-3)
    assert by_peptide["KADDDKPGA"] == pytest.approx(0.2964, abs=1e-3)


@pytest.mark.requires_external_tool
@requires_deeptap
def test_deeptap_end_to_end_reg_sets_value():
    predictor = DeepTAP(task_type="reg", deeptap_home=DEEPTAP_HOME)
    results = predictor.predict(["AEASAAAAY"])
    pred = results[0].preds[0]
    assert pred.kind == Kind.tap_transport
    assert pred.value is not None and pred.value > 0  # affinity in nM
    assert pred.predictor_name == "deeptap_reg"


# --- flank & N-precursor support (binary-free) ------------------------------

def test_expand_tap_precursors_overhangs_and_length_cap():
    from mhctools import expand_tap_precursors

    precs = expand_tap_precursors("SIINFEKL", "SGLEQLK", overhangs=(0, 1, 2, 3, 4))
    assert precs == [
        "SIINFEKL",
        "KSIINFEKL",
        "LKSIINFEKL",
        "QLKSIINFEKL",
        "EQLKSIINFEKL",
    ]
    # 15mer capped at 17 aa: only k=0, 1, 2 fit.
    long_precs = expand_tap_precursors("A" * 15, "BCDEF", overhangs=(0, 1, 2, 3, 4))
    assert long_precs == ["A" * 15, "F" + "A" * 15, "EF" + "A" * 15]
    # Short flank omits unavailable overhangs.
    short_precs = expand_tap_precursors("SIINFEKL", "K", overhangs=(0, 1, 2, 3))
    assert short_precs == ["SIINFEKL", "KSIINFEKL"]


def test_deeptap_flank_validation_and_init(tmp_path):
    home = _stub_home(tmp_path)
    with pytest.raises(ValueError, match="aggregation"):
        DeepTAP(deeptap_home=home, aggregation="median")
    with pytest.raises(ValueError, match="precursor_overhangs"):
        DeepTAP(deeptap_home=home, precursor_overhangs=())
    with pytest.raises(ValueError, match=">= 0"):
        DeepTAP(deeptap_home=home, precursor_overhangs=(-1, 0))

    pred = DeepTAP(deeptap_home=home, precursor_overhangs=(0, 2, 4))
    assert pred.protein_input_flank_lengths() == (4, 0)
    with pytest.raises(ValueError, match="n_flanks"):
        pred.predict(["SIINFEKL", "AEASAAAAY"], n_flanks=["AAA"])
    with pytest.raises(Exception, match="cannot encode"):
        pred.predict(["SIINFEKL"], n_flanks=["AA1A"])


def test_deeptap_predict_with_flanks_aggregates_single_batch(tmp_path, monkeypatch):
    home = _stub_home(tmp_path)
    calls = []
    scores = {
        "EVLQRGETL": 0.28,
        "KEVLQRGETL": 0.45,
        "LKEVLQRGETL": 0.62,
        "QLKEVLQRGETL": 0.94,
        "EQLKEVLQRGETL": 0.88,
    }

    def fake_run(args, **kwargs):
        calls.append(args)
        in_path = args[args.index("-f") + 1]
        out_dir = args[args.index("-o") + 1]
        import pandas as pd
        peps = list(pd.read_csv(in_path)["peptide"])
        assert len(peps) == len(set(peps))
        out_path = os.path.join(out_dir, "deeptap_input_DeepTAP_cla_predresult.csv")
        with open(out_path, "w") as handle:
            handle.write("peptide,pred_score,pred_label\n")
            for p in peps:
                handle.write(f"{p},{scores[p]},1\n")

    monkeypatch.setattr("mhctools.deeptap.run_command", fake_run)

    pred_max = DeepTAP(
        deeptap_home=home, precursor_overhangs=(0, 1, 2, 3, 4), aggregation="max")
    (res_max,) = pred_max.predict(
        ["EVLQRGETL"], n_flanks=["GGEQLK"], c_flanks=["ASDF"])
    assert len(calls) == 1
    assert res_max.peptide == "EVLQRGETL"
    p = res_max.tap_transport
    assert p is not None
    assert p.score == pytest.approx(0.94)
    assert p.n_flank == "GGEQLK"
    assert p.c_flank == "ASDF"

    pred_mean = DeepTAP(
        deeptap_home=home, precursor_overhangs=(3, 4), aggregation="mean")
    rows = pred_max.predict_precursors(["EVLQRGETL"] * 3, ["GGEQLK", "QLK", ""])
    assert len(calls) == 2
    assert [list(row) for row in rows] == [[0, 1, 2, 3, 4], [0, 1, 2, 3], [0]]
    assert {p.peptide: p.score for p in rows[0].values()} == pytest.approx(scores)
    assert rows[1][3] == rows[0][3]
    assert pred_mean.predict_precursors("EVLQRGETL", "") == [{}]
    assert pred_mean.precursor_sequences("AAAAAAAAAAAAAA", "QLKL") == ["LKLAAAAAAAAAAAAAA"]
    assert pred_mean.predict("EVLQRGETL", c_flanks="ASDF")[0].tap_transport.score == 0.28
    with pytest.raises(ValueError, match="explicit n_flanks"):
        pred_max.predict_precursors("EVLQRGETL", None)
    (res_mean,) = pred_mean.predict(["EVLQRGETL"], n_flanks=["GGEQLK"])
    assert res_mean.tap_transport.score == pytest.approx((0.94 + 0.88) / 2.0)

    # When only overhangs (3, 4) are requested and no precursor fits (short
    # N-flank or 15mer exceeding DeepTAP's 17-aa cap), emit a missing-status
    # Prediction placeholder so predict_dataframe() keeps 1:1 row alignment.
    mixed = pred_mean.predict(
        ["EVLQRGETL", "EVLQRGETL", "A" * 15],
        n_flanks=["GGEQLK", "K", "GGEQLK"],
        c_flanks=["ASDF", "TEW", "GGG"],
    )
    assert [r.peptide for r in mixed] == ["EVLQRGETL", "EVLQRGETL", "A" * 15]
    assert mixed[0].tap_transport.score == pytest.approx((0.94 + 0.88) / 2.0)
    for res, expected_pep, expected_n, expected_c in [
        (mixed[1], "EVLQRGETL", "K", "TEW"),
        (mixed[2], "A" * 15, "GGEQLK", "GGG"),
    ]:
        assert res.tap_transport is None
        assert len(res.preds) == 1
        missing = res.preds[0]
        assert missing.kind == Kind.tap_transport
        assert missing.score is None
        assert missing.value is None
        assert missing.measurement_context.status == "missing"
        assert missing.peptide == expected_pep
        assert missing.n_flank == expected_n
        assert missing.c_flank == expected_c
        assert missing.predictor_name == "deeptap_cla"

    df = pred_mean.predict_dataframe(
        ["EVLQRGETL", "EVLQRGETL", "A" * 15],
        n_flanks=["GGEQLK", "K", "GGEQLK"],
        c_flanks=["ASDF", "TEW", "GGG"],
    )
    assert len(df) == 3
    assert df["peptide"].tolist() == ["EVLQRGETL", "EVLQRGETL", "A" * 15]
    assert df["score"].notna().tolist() == [True, False, False]

    prot_df = pred_mean.predict_proteins_dataframe(
        {"P1": "KKEVLQRGETL"}, peptide_lengths=[9], flank_length=3)
    assert len(prot_df) == 3
    assert prot_df["offset"].tolist() == [0, 1, 2]
    assert prot_df["score"].isna().all()
    assert (prot_df["source_sequence_name"] == "P1").all()


def test_deeptap_predict_proteins_and_reg_min_affinity(tmp_path, monkeypatch):
    home = _stub_home(tmp_path)

    def fake_run(args, **kwargs):
        in_path = args[args.index("-f") + 1]
        out_dir = args[args.index("-o") + 1]
        import pandas as pd
        peps = list(pd.read_csv(in_path)["peptide"])
        out_path = os.path.join(out_dir, "deeptap_input_DeepTAP_reg_predresult.csv")
        with open(out_path, "w") as handle:
            handle.write("peptide,pred_score,pred_affinity,pred_label\n")
            for p in peps:
                sc = min(0.99, 0.05 * len(p))
                aff = max(10.0, 10000.0 / len(p))
                handle.write(f"{p},{sc:.4f},{aff:.2f},1\n")

    monkeypatch.setattr("mhctools.deeptap.run_command", fake_run)
    pred = DeepTAP(
        task_type="reg", deeptap_home=home,
        precursor_overhangs=(0, 3), aggregation="max")
    by_prot = pred.predict_proteins(
        {"P1": "AAASIINFEKLGGG"}, peptide_lengths=[8], flank_length=3)
    results = by_prot["P1"]
    hit = next(r for r in results if r.peptide == "SIINFEKL")
    p = hit.tap_transport
    assert p is not None
    assert p.source_sequence_name == "P1"
    assert p.offset == 3
    assert p.n_flank == "AAA"
    assert p.c_flank == "GGG"
    # 11mer precursor AAASIINFEKL has higher score (0.55) and lower affinity (909.09) than 8mer
    assert p.score == pytest.approx(0.55)
    assert p.value == pytest.approx(10000.0 / 11.0, abs=0.1)


def test_parse_deeptap_results_preserves_na_peptide(tmp_path):
    from mhctools.deeptap import parse_deeptap_results

    csv_path = tmp_path / "out.csv"
    csv_path.write_text("peptide,pred_score,pred_label\nNA,0.42,0\nSIINFEKL,0.91,1\n")
    parsed = parse_deeptap_results(str(csv_path), task_type="cla")
    assert "NA" in parsed
    assert parsed["NA"][0].peptide == "NA"
    assert parsed["NA"][0].score == pytest.approx(0.42)


def test_deeptap_flanked_clips_overhangs_and_returns_missing_for_overlong_peptide(
        tmp_path, monkeypatch):
    home = _stub_home(tmp_path)
    seen_precursors = []

    def fake_run(args, **kwargs):
        in_path = args[args.index("-f") + 1]
        out_dir = args[args.index("-o") + 1]
        import pandas as pd
        peps = list(pd.read_csv(in_path, keep_default_na=False)["peptide"])
        seen_precursors.extend(peps)
        assert all(len(p) <= 17 for p in peps)
        out_path = os.path.join(out_dir, "deeptap_input_DeepTAP_cla_predresult.csv")
        with open(out_path, "w") as handle:
            handle.write("peptide,pred_score,pred_label\n")
            for p in peps:
                handle.write(f"{p},{0.05 * len(p):.4f},1\n")

    monkeypatch.setattr("mhctools.deeptap.run_command", fake_run)
    pred = DeepTAP(
        deeptap_home=home, precursor_overhangs=(0, 1, 2, 3, 4), aggregation="max")

    pep14 = "A" * 14
    pep15 = "C" * 15
    pep18 = "D" * 18

    # predict_precursors clips 14mer to k=0..3, 15mer to k=0..2, and returns {} for 18mer
    prec_rows = pred.predict_precursors(
        [pep14, pep15, pep18],
        ["BCDE", "BCDE", "BCDE"],
    )
    assert list(prec_rows[0]) == [0, 1, 2, 3]
    assert list(prec_rows[1]) == [0, 1, 2]
    assert prec_rows[2] == {}

    # Flanked predict() returns missing placeholder for 18mer instead of raising
    results = pred.predict(
        [pep14, pep15, pep18],
        n_flanks=["BCDE", "BCDE", "BCDE"],
        c_flanks=["GGGG", "GGGG", "GGGG"],
    )
    assert [r.peptide for r in results] == [pep14, pep15, pep18]
    assert results[0].tap_transport.score == pytest.approx(0.85)  # 17-aa precursor
    assert results[1].tap_transport.score == pytest.approx(0.85)  # 17-aa precursor
    assert results[2].tap_transport is None
    assert results[2].preds[0].score is None
    assert results[2].preds[0].measurement_context.status == "missing"

    # Unflanked predict() still rejects >17-aa peptides loudly
    with pytest.raises(ValueError, match="17"):
        pred.predict([pep18])


def _write_fake_deeptap_checkpoints(root, task_type="cla", *, hidden_size=8):
    torch = pytest.importorskip("torch")
    from mhctools.deeptap import _create_deeptap_module

    model_dir = root / "model" / f"{task_type}_model"
    model_dir.mkdir(parents=True, exist_ok=True)
    cfg = {
        "task_type": "classification" if task_type == "cla" else "regression",
        "batch_size": 32,
        "dropout": 0.0,
        "hidden_size": hidden_size,
        "model_type": "GRU",
        "bidirection": True,
        "attention": False,
    }
    for fold in range(1, 6):
        torch.manual_seed(100 + fold)
        net = _create_deeptap_module(torch, cfg)
        sd = dict(net.state_dict())
        # Include an unused lstm.* tensor matching real upstream Lightning ckpts.
        sd["lstm.weight_ih_l0"] = torch.zeros(4 * hidden_size, 21)
        torch.save(
            {"hyper_parameters": cfg, "state_dict": sd},
            model_dir / f"{fold}.ckpt",
        )
    return root


def test_deeptap_native_pytorch_cla_reg_and_encoding_parity(tmp_path, monkeypatch):
    """Native PyTorch BiGRU scores in-process without subprocess or Lightning."""
    pytest.importorskip("torch")
    import numpy as np
    from mhctools.deeptap import (
        _DEEPTAP_AA_IDX,
        _score_to_affinity_nm,
        encode_deeptap_peptides,
    )

    monkeypatch.delenv("DEEPTAP_PYTHON", raising=False)
    peps = ["SIINFEKL", "AEASAAAAY", "X" * 17]
    encoded = encode_deeptap_peptides(peps)
    assert encoded.shape == (3, 17)
    for row_i, pep in enumerate(peps):
        expected = [_DEEPTAP_AA_IDX[c] for c in pep] + [0] * (17 - len(pep))
        assert encoded[row_i].tolist() == expected

    home = populate_snapshot(tmp_path / "dt", "deeptap")
    _write_fake_deeptap_checkpoints(home, "cla")
    _write_fake_deeptap_checkpoints(home, "reg")

    # Ensure subprocess run_command is NEVER called on the native path.
    monkeypatch.setattr(
        "mhctools.deeptap.run_command",
        lambda *a, **kw: pytest.fail("run_command must not run on native PyTorch path"),
    )

    cla_pred = DeepTAP(
        task_type="cla",
        deeptap_home=str(home),
        device="cpu",
        batch_size=2,
        precision="fp32",
    )
    assert cla_pred._use_native_backend() is True
    cla_res = cla_pred.predict(["SIINFEKL", "AEASAAAAY", "SIINFEKL"])
    assert len(cla_res) == 3
    assert cla_res[0].tap_transport.score == cla_res[2].tap_transport.score
    assert all(0.0 <= r.tap_transport.score <= 1.0 for r in cla_res)
    assert all(r.tap_transport.value is None for r in cla_res)

    reg_pred = DeepTAP(
        task_type="reg",
        deeptap_home=str(home),
        device="cpu",
        batch_size=2,
        precision="bf16",
    )
    reg_res = reg_pred.predict(["SIINFEKL", "AEASAAAAY"])
    for r in reg_res:
        score = r.tap_transport.score
        assert -1.0 <= score <= 1.0
        assert r.tap_transport.value == pytest.approx(_score_to_affinity_nm(score))

    # Multi-GPU sharding path preserves exact order across devices.
    from mhctools.hardware import GpuDevice, HardwareProfile

    dual_gpu = HardwareProfile(
        cuda_devices=(
            GpuDevice(0, "L4", 24 * (1 << 30), 22 * (1 << 30)),
            GpuDevice(1, "L4", 24 * (1 << 30), 22 * (1 << 30)),
        ),
        mps_available=False,
        cpu_count=8,
        host_ram_bytes=64 * (1 << 30),
        docker_available=False,
    )
    monkeypatch.setattr("mhctools.hardware.detect_hardware", lambda **kw: dual_gpu)
    sharded_pred = DeepTAP(
        task_type="cla",
        deeptap_home=str(home),
        device="auto",
        num_workers=2,
    )
    seen_devs = []
    monkeypatch.setattr(
        sharded_pred,
        "_score_unique_on_device",
        lambda shard, dev: (
            seen_devs.append((dev, len(shard))) or [0.42] * len(shard)
        ),
    )
    out = sharded_pred.predict(["SIINFEKL", "AEASAAAAY", "GILGFVFTL", "NLVPMVATV"])
    assert len(out) == 4
    assert sorted(seen_devs) == [("cuda:0", 2), ("cuda:1", 2)]
    assert np.allclose([r.tap_transport.score for r in out], 0.42)


@pytest.mark.requires_external_tool
@requires_deeptap
def test_deeptap_end_to_end_flanked_precursors():
    predictor = DeepTAP(
        task_type="cla", deeptap_home=DEEPTAP_HOME,
        precursor_overhangs=(0, 1, 2, 3, 4), aggregation="max")
    (res_mature,) = predictor.predict(["SIINFEKL"])
    (res_flanked,) = predictor.predict(
        ["SIINFEKL"], n_flanks=["SGLEQLK"], c_flanks=["TEWTSSN"])
    assert res_flanked.peptide == "SIINFEKL"
    assert res_flanked.tap_transport.n_flank == "SGLEQLK"
    assert res_flanked.tap_transport.score >= res_mature.tap_transport.score


def test_deeptap_disables_cuda_bf16_autocast_for_cudnn_rnn(tmp_path, monkeypatch):
    """DeepTAP passes allow_cuda_bf16=False so nn.GRU/nn.LSTM never crash cuDNN (#1000)."""
    pytest.importorskip("torch")
    from contextlib import nullcontext
    from mhctools import deeptap as deeptap_mod

    monkeypatch.delenv("DEEPTAP_PYTHON", raising=False)
    home = populate_snapshot(tmp_path / "dt_bf16", "deeptap")
    _write_fake_deeptap_checkpoints(home, "cla")

    seen_calls: list[tuple[str, bool]] = []
    real_autocast = deeptap_mod.inference_autocast

    def _spy_autocast(torch_mod, device, precision=None, **kwargs):
        seen_calls.append((precision, kwargs.get("allow_cuda_bf16", True)))
        return nullcontext() if device.type == "cuda" else real_autocast(
            torch_mod, device, precision, **kwargs
        )

    monkeypatch.setattr(deeptap_mod, "inference_autocast", _spy_autocast)

    for prec in ("auto", "bf16", "fp16"):
        pred = DeepTAP(
            task_type="cla",
            deeptap_home=str(home),
            device="cpu",
            batch_size=2,
            precision=prec,
        )
        res = pred.predict(["SIINFEKL", "AEASAAAAY"])
        assert len(res) == 2

    assert seen_calls == [
        ("auto", False),
        ("bf16", False),
        ("fp16", False),
    ]
