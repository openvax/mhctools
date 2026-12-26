"""Tests for canonical CleaveNet whole-substrate integration in cleavage_batch (#476)."""

from copy import deepcopy
import json

import pytest

from mhctools import (
    CleaveNetResult,
    CleaveNetScore,
    Kind,
    PeptideInput,
    load_cleavage_batch,
    predict_cleavage_batch,
    substrate_cleavage_overlays,
    write_cleavage_batch,
)
from mhctools import cleavenet
from mhctools.cli.script import main
from mhctools.optional_backend import ArtifactIdentity, BackendInventory, BackendSpec


class CountingCleaveNet:
    """Deterministic local stub enforcing the real CleaveNetResult contract."""

    def __init__(self, *, tied_mmp9=False):
        self.calls = []
        self.tied_mmp9 = tied_mmp9
        spec = BackendSpec(
            name="cleavenet",
            endpoint=cleavenet.ENDPOINT,
            developed_against="microsoft/cleavenet@" + cleavenet.UPSTREAM_REVISION,
            license="code: MIT; data: CDLA-Permissive-2.0",
            serialization="HDF5 weights",
            entry_point="prediction_only",
            supported_platforms=("macos-arm64-cpu",),
            supported_interpreters=("python3.12",),
        )
        art = ArtifactIdentity(
            name="weights/transformer_0/model.h5",
            role="transformer_checkpoint",
            path="/fixture/model.h5",
            sha256="b" * 64,
            size=512,
            expected_sha256="b" * 64,
            status="verified",
        )
        self.inventory = BackendInventory(
            spec=spec,
            artifacts=(art,),
            settings=(("architecture", "transformer"), ("ensemble_size", "5")),
            inference_status="reproduced",
        )

    def predict(self, peptides):
        if isinstance(peptides, (str, PeptideInput)):
            peptides = [peptides]
        items = [PeptideInput(p) if isinstance(p, str) else p for p in peptides]
        self.calls.append([p.sequence for p in items])
        out = []
        for item in items:
            seq = item.sequence
            padded = "-" * ((10 - len(seq)) // 2) + seq + "-" * ((11 - len(seq)) // 2)
            base = (sum(ord(ch) for ch in seq) % 23) / 10.0
            scores = []
            for idx, enzyme in enumerate(cleavenet.ENZYMES):
                z = 2.5 if (self.tied_mmp9 and enzyme == "MMP9") else round(base + 0.05 * idx, 4)
                scores.append(CleaveNetScore(enzyme, z, 0.12))
            out.append(
                CleaveNetResult(
                    peptide_input=item,
                    padded_sequence=padded,
                    scores=tuple(scores),
                    inventory=self.inventory,
                    cache_key="ck-" + seq,
                    runtime=(("python", "3.12.6"), ("tensorflow", "2.18.0")),
                )
            )
        return out


def test_batch_stays_schema_v4_without_substrate_models():
    report = predict_cleavage_batch(
        inputs=[dict(id="a", scope="construct", sequence="RPPGFSPFR", n_term="free", c_term="free")],
        scenarios=[dict(id="serum", context="extracellular", models=["cpn-basic"])],
    )
    assert report["schema_version"] == 4
    assert "substrate_assessments" not in report
    assert "substrate_models" not in report


def test_cleavenet_batch_short_sliding_chemistry_fragments_and_round_trip(tmp_path, monkeypatch):
    stub = CountingCleaveNet(tied_mmp9=True)
    inputs = [
        dict(
            id="short-5mer",
            scope="construct",
            sequence="LRVFL",
            n_term="free",
            c_term="free",
            source_start=17,
            epitopes=[dict(id="ep-short", start=0, end=5)],
        ),
        dict(
            id="long-construct",
            scope="construct",
            sequence="PRVFQLRVFLGGG",
            n_term="free",
            c_term="free",
            source_start=100,
            epitopes=[dict(id="ep-core", start=2, end=11, sequence="VFQLRVFLG")],
        ),
        dict(
            id="long-construct-dup",
            scope="construct",
            sequence="PRVFQLRVFLGGG",
            n_term="free",
            c_term="free",
            source_start=200,
            epitopes=[dict(id="ep-core-2", start=2, end=11)],
        ),
        dict(
            id="native-win",
            peptide="PRVFQLRVFL",
            n_flank="AA",
            c_flank="GG",
            source_id="protein-X",
            source_start=50,
            fragments=[
                dict(
                    id="released-core",
                    start=2,
                    end=12,
                    n_term="free",
                    c_term="free",
                    assumption="Conditional if upstream/downstream cuts release the 10-mer",
                )
            ],
        ),
        dict(
            id="modified-construct",
            scope="construct",
            proforma="[Acetyl]-PRVFQLRVFL",
            epitopes=[dict(id="ep-mod", start=0, end=10)],
        ),
    ]
    scenarios = [
        dict(
            id="tme-extracellular",
            context="extracellular",
            compartments=["extracellular"],
            models=["cpn-basic"],
            substrate_models=["cleavenet"],
        ),
    ]

    report = predict_cleavage_batch(
        inputs,
        scenarios,
        substrate_predictors={"cleavenet": stub},
        raise_on_error=True,
    )
    assert report["schema_version"] == 5
    assert set(report["substrate_models"]) == {"cleavenet"}
    assert report["substrate_models"]["cleavenet"]["kind"] == Kind.substrate_cleavage
    assert report["substrate_models"]["cleavenet"]["predictor_version"] is not None
    assert any("TIMP" in gap for gap in report["coverage_gaps"]["tme-extracellular"])

    # Deduplication: CleaveNet.predict called ONCE with unique window sequences across all inputs.
    assert len(stub.calls) == 1
    assert set(stub.calls[0]) == {
        "LRVFL",
        "PRVFQLRVFL",
        "RVFQLRVFLG",
        "VFQLRVFLGG",
        "FQLRVFLGGG",
    }

    by_key = {
        (r["input_id"], r["fragment"]["id"] if r["fragment"] else None): r
        for r in report["substrate_assessments"]
    }
    assert len(by_key) == 6  # 5 inputs + 1 conditional fragment

    # 1. Short 5-mer -> whole_substrate, centered padded, limited-validation note, no bond field.
    short_row = by_key[("short-5mer", None)]
    assert short_row["status"] == "assessed"
    assert short_row["window_mode"] == "whole_substrate"
    assert len(short_row["windows"]) == 1
    win0 = short_row["windows"][0]
    assert win0["window_start"] == 0 and win0["window_end"] == 5
    assert win0["source_start"] == 17 and win0["source_end"] == 22
    assert win0["padded_sequence"] == "--LRVFL---"
    assert "limited validation" in win0["applicability"]
    assert "bond" not in win0
    assert len(win0["scores"]) == 18

    # 2. Long 13-mer -> 4 overlapping 10-mers preserving source coordinates and ties.
    long_row = by_key[("long-construct", None)]
    dup_row = by_key[("long-construct-dup", None)]
    assert long_row["window_mode"] == "sliding_10mer"
    assert [(w["window_start"], w["window_end"]) for w in long_row["windows"]] == [
        (0, 10), (1, 11), (2, 12), (3, 13),
    ]
    assert [(w["source_start"], w["source_end"]) for w in long_row["windows"]] == [
        (100, 110), (101, 111), (102, 112), (103, 113),
    ]
    assert [(w["source_start"], w["source_end"]) for w in dup_row["windows"]] == [
        (200, 210), (201, 211), (202, 212), (203, 213),
    ]
    overlay = long_row["overlays"][0]
    assert overlay["kind"] == Kind.substrate_cleavage
    assert len(overlay["overlapping_windows"]) == 4
    assert overlay["overlapping_windows"][1]["relationship"] == "contains_epitope"
    assert overlay["overlapping_windows"][2]["relationship"] == "contains_epitope"
    # Tied MMP9 scores across all 4 windows are all explicitly preserved.
    assert len(overlay["peak_windows_by_enzyme"]["MMP9"]["tied_windows"]) == 4
    assert overlay["peak_windows_by_enzyme"]["MMP9"]["max_z_score"] == pytest.approx(2.5)

    # 3. Native window abstains (unknown termini), whereas its explicit free fragment is assessed.
    native_row = by_key[("native-win", None)]
    assert native_row["status"] == "unsupported"
    assert "unknown" in native_row["unsupported_reason"]
    assert native_row["windows"] == []
    assert native_row["overlays"][0]["unassessed_reason"] == native_row["unsupported_reason"]

    frag_row = by_key[("native-win", "released-core")]
    assert frag_row["status"] == "assessed"
    assert frag_row["window_mode"] == "whole_substrate"
    assert frag_row["windows"][0]["window_start"] == 2
    assert frag_row["windows"][0]["window_end"] == 12
    assert frag_row["windows"][0]["source_start"] == 52
    assert frag_row["windows"][0]["source_end"] == 62
    assert frag_row["overlays"][0]["conditional_on"]["id"] == "released-core"
    assert frag_row["overlays"][0]["overlapping_windows"][0]["relationship"] == "exact"

    # 4. N-acetylated ProForma construct abstains honestly without stripping acetyl.
    mod_row = by_key[("modified-construct", None)]
    assert mod_row["status"] == "unsupported"
    assert "acetylated" in mod_row["unsupported_reason"]
    assert mod_row["windows"] == []

    # 5. Save/reload JSON and HTML report without running any predictor.
    json_path = tmp_path / "cleavenet_batch.json"
    html_path = tmp_path / "cleavenet_batch.html"
    write_cleavage_batch(report, json_path, html_path=html_path)
    monkeypatch.setattr(
        "mhctools.cleavage_batch.get_cleavage_model",
        lambda *a, **k: pytest.fail("Unexpected inference on reload"),
    )
    assert load_cleavage_batch(json_path) == report
    html_text = html_path.read_text(encoding="utf-8")
    assert "Whole-substrate MMP evidence" in html_text
    assert "TIMP" in html_text
    assert "PRVFQLRVFL" in html_text

    # 6. substrate_cleavage_overlays also accepts live CleaveNetResult objects directly.
    live_results = stub.predict([
        PeptideInput("PRVFQLRVFL", source_sequence_name="long-construct", source_start=100),
    ])
    direct_overlays = substrate_cleavage_overlays(report["inputs"][1], live_results)
    assert len(direct_overlays) == 1
    assert direct_overlays[0]["overlapping_windows"][0]["overlap_length"] == 8


def test_cleavenet_batch_validation_failures_and_corruption_rejection(tmp_path):
    # Compartment mismatch: CleaveNet is extracellular, not tumor cytosol/ER.
    with pytest.raises(ValueError, match="outside the scenario compartments"):
        predict_cleavage_batch(
            inputs=[dict(id="a", scope="construct", sequence="PRVFQLRVFL", n_term="free", c_term="free")],
            scenarios=[dict(id="tumor", context="tumor", models=[], substrate_models=["cleavenet"])],
        )

    with pytest.raises(ValueError, match="Unknown substrate cleavage model"):
        predict_cleavage_batch(
            inputs=[dict(id="a", scope="construct", sequence="PRVFQLRVFL", n_term="free", c_term="free")],
            scenarios=[dict(id="ext", context="extracellular", models=[], substrate_models=["unknown-mmp"])],
        )

    # Substrate-only scenario with failing backend records explicit failed row or raises.
    class BrokenCleaveNet:
        def predict(self, sequences):
            raise RuntimeError("TensorFlow 2.18.0 runtime not configured")

    kwargs = dict(
        inputs=[dict(id="a", scope="construct", sequence="PRVFQLRVFL", n_term="free", c_term="free")],
        scenarios=[dict(id="ext", context="extracellular", substrate_models=["cleavenet"])],
        substrate_predictors={"cleavenet": BrokenCleaveNet()},
    )
    failed_report = predict_cleavage_batch(**kwargs)
    assert failed_report["schema_version"] == 5
    assert failed_report["assessments"] == []
    sub_row = failed_report["substrate_assessments"][0]
    assert sub_row["status"] == "failed"
    assert "TensorFlow 2.18.0" in sub_row["error"]
    assert sub_row["windows"] == []

    failed_path = tmp_path / "failed.json"
    write_cleavage_batch(failed_report, failed_path)
    assert load_cleavage_batch(failed_path) == failed_report

    with pytest.raises(RuntimeError, match="TensorFlow 2.18.0"):
        predict_cleavage_batch(**kwargs, raise_on_error=True)

    # Saved corruption checks on schema 5.
    good = predict_cleavage_batch(
        inputs=[dict(id="a", scope="construct", sequence="PRVFQLRVFL", n_term="free", c_term="free",
                     epitopes=[dict(id="ep", start=0, end=10)])],
        scenarios=[dict(id="ext", context="extracellular", substrate_models=["cleavenet"])],
        substrate_predictors={"cleavenet": CountingCleaveNet()},
        raise_on_error=True,
    )
    path = tmp_path / "good.json"

    bad_bond = deepcopy(good)
    bad_bond["substrate_assessments"][0]["windows"][0]["bond"] = 5
    path.write_text(json.dumps(bad_bond))
    with pytest.raises(ValueError, match="per-bond"):
        load_cleavage_batch(path)

    bad_offset = deepcopy(good)
    bad_offset["substrate_assessments"][0]["windows"][0]["source_start"] = 999
    path.write_text(json.dumps(bad_offset))
    with pytest.raises(ValueError, match="coordinates"):
        load_cleavage_batch(path)

    bad_missing = deepcopy(good)
    bad_missing["substrate_assessments"].pop()
    path.write_text(json.dumps(bad_missing))
    with pytest.raises(ValueError, match="missing requested substrate"):
        load_cleavage_batch(path)


def test_cleavage_cli_batch_mode_supports_cleavenet_substrate_models(tmp_path, monkeypatch):
    stub = CountingCleaveNet()
    monkeypatch.setattr(cleavenet, "CleaveNet", lambda **kwargs: stub)
    request = {
        "schema_version": 1,
        "inputs": [
            {
                "id": "vaccine-1",
                "scope": "construct",
                "sequence": "PRVFQLRVFLGG",
                "n_term": "free",
                "c_term": "free",
                "epitopes": [{"id": "ep1", "start": 1, "end": 10}],
            }
        ],
        "scenarios": [
            {
                "id": "extracellular-mmp",
                "context": "extracellular",
                "compartments": ["extracellular"],
                "models": ["cpn-basic"],
                "substrate_models": ["cleavenet"],
            }
        ],
    }
    in_path = tmp_path / "req.json"
    out_path = tmp_path / "out.json"
    html_path = tmp_path / "out.html"
    in_path.write_text(json.dumps(request))
    main(["cleavage", "--input", str(in_path), "--out", str(out_path), "--html", str(html_path)])
    loaded = load_cleavage_batch(out_path)
    assert loaded["schema_version"] == 5
    assert len(loaded["assessments"]) == 1
    assert len(loaded["substrate_assessments"]) == 1
    assert len(loaded["substrate_assessments"][0]["windows"]) == 3
    assert "Whole-substrate MMP evidence" in html_path.read_text(encoding="utf-8")
