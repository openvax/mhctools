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

import json
import subprocess

import pytest

from mhctools.cleavage import PeptideInput
from mhctools.pepsickle import Pepsickle, PepsickleCleavage
from mhctools.processing_predictor import (
    score_cterm,
    score_cterm_anti_max_internal,
    score_nterm_cterm,
    score_nterm_cterm_anti_max_internal,
)
from mhctools.proteasome_predictor import ProteasomePredictor
from mhctools.pred import COLUMNS, Kind, PeptideResult

pepsickle = pytest.importorskip("pepsickle")


@pytest.fixture(scope="module", autouse=True)
def host_pepsickle():
    """Test in-process compatibility even when external workers are configured."""
    with pytest.MonkeyPatch.context() as patch:
        patch.delenv("PEPSICKLE_PYTHON", raising=False)
        patch.delenv("PEPSICKLE_GB_PYTHON", raising=False)
        yield


@pytest.fixture(scope="module")
def predictor():
    return Pepsickle()


PROTEIN = "MFVFLVLLPLVSSQCVNLTTRTQLPPAYTNSFTRGVY"
PEPTIDES = ["SIINFEKL", "GILGFVFTL", "NLVPMVATV"]


# -- init --

def test_init_defaults():
    p = Pepsickle()
    assert p.threshold == 0.5
    assert p.human_only is True
    assert p.isolate_subprocess is False
    assert p.default_peptide_lengths == [8, 9, 10, 11, 12]
    assert p.scoring is score_nterm_cterm
    assert not hasattr(p, "alleles")


def test_is_proteasome_predictor():
    assert isinstance(Pepsickle(), ProteasomePredictor)


def test_init_custom_scoring_callable():
    p = Pepsickle(scoring=score_cterm)
    assert p.scoring is score_cterm


def test_init_custom_scoring_string():
    p = Pepsickle(scoring="cterm")
    assert p.scoring is score_cterm


def test_str():
    s = str(Pepsickle())
    assert "Pepsickle" in s


def test_kind_support_is_mhc_independent():
    support = Pepsickle().kind_support()

    assert set(support) == {Kind.proteasome_cleavage}
    assert support[Kind.proteasome_cleavage]["mhc_dependence"] == "none"
    assert support[Kind.proteasome_cleavage]["mhc_class"] == "I"


# -- cleavage_probs --

def test_cleavage_probs(predictor):
    probs = predictor.cleavage_probs(PROTEIN)
    assert len(probs) == len(PROTEIN)
    assert all(0.0 <= p <= 1.0 for p in probs)


@pytest.mark.parametrize(
    "model_type, human_only, proteasome_type",
    [
        ("epitope", True, None),
        ("epitope", False, None),
        ("in-vitro-2", False, "C"),
        ("in-vitro-2", False, "I"),
        ("in-vitro-2", True, "C"),
    ],
)
def test_batched_neural_inference_matches_upstream_exact(
    model_type, human_only, proteasome_type
):
    """Vectorized batched neural inference matches upstream predict_protein_cleavage_locations."""
    from pepsickle import model_functions as mf

    sequences = [
        PROTEIN,
        "SIINFEKL",
        "A",
        "AC",
        "LSRKVAELVHFLLLKYRAR",
        "MFVFLVLLPLVSSQCVNLTTRTQLPPAYTNSFTRGVY" * 3,
        "ACDEFGHIKLMNPQRSTVWYBZXJU",
    ]
    pred = Pepsickle(
        model_type=model_type,
        human_only=human_only,
        proteasome_type=proteasome_type,
        device="cpu",
        batch_size=17,
    )
    batched = pred.cleavage_probs_many(sequences)
    upstream_model = (
        mf.initialize_epitope_model(human_only=human_only)
        if model_type == "epitope"
        else mf.initialize_digestion_model(human_only=human_only)
    )
    for seq in sequences:
        ref = [
            float(entry[2])
            for entry in mf.predict_protein_cleavage_locations(
                seq,
                upstream_model,
                mod_type=model_type,
                proteasome_type=proteasome_type or "C",
                threshold=0.5,
            )
        ]
        assert batched[seq] == pytest.approx(ref, abs=1e-4)

    # bf16 precision runs cleanly under inference_mode without errors.
    bf16_pred = Pepsickle(
        model_type=model_type,
        human_only=human_only,
        proteasome_type=proteasome_type,
        device="cpu",
        precision="bf16",
    )
    bf16_out = bf16_pred.cleavage_probs(PROTEIN)
    assert len(bf16_out) == len(PROTEIN)
    assert bf16_out[-1] == 0.0
    assert all(0.0 <= p <= 1.0 for p in bf16_out)


def test_in_vitro_gb_rejects_gpu_device():
    with pytest.raises(ValueError, match="does not support"):
        Pepsickle(
            model_type="in-vitro",
            human_only=False,
            proteasome_type="C",
            device="cuda",
        )


def test_foreign_worker_auto_device_delegates_device_resolution(monkeypatch, tmp_path):
    """A foreign PEPSICKLE_PYTHON (e.g. Linux Docker on macOS) resolves 'auto' itself."""
    import sys

    worker = tmp_path / "foreign-python"
    worker.symlink_to(sys.executable)
    monkeypatch.delenv("MHCTOOLS_DEVICE", raising=False)
    seen_requests = []

    def fake_run(args, input, text, capture_output, timeout):
        req = json.loads(input)
        seen_requests.append(req)
        identity = Pepsickle(human_only=True)._identity()
        if req.get("operation") == "identity":
            return subprocess.CompletedProcess(args, 0, json.dumps({"identity": identity}), "")
        results = {s: [0.25] * (len(s) - 1) + [0.0] for s in req["sequences"]}
        return subprocess.CompletedProcess(
            args, 0, json.dumps({"identity": identity, "results": results}), ""
        )

    monkeypatch.setattr("mhctools.pepsickle.subprocess.run", fake_run)
    pred = Pepsickle(human_only=True, python_executable=str(worker), device="auto")
    pred.cleavage_probs("SIINFEKL")
    infer_req = [r for r in seen_requests if "sequences" in r][0]
    assert infer_req["device"] == "auto"

    # Explicit device override is forwarded verbatim even to a foreign worker.
    seen_requests.clear()
    explicit = Pepsickle(human_only=True, python_executable=str(worker), device="cpu")
    explicit.cleavage_probs("SIINFEKL")
    explicit_req = [r for r in seen_requests if "sequences" in r][0]
    assert explicit_req["device"] == "cpu"


def test_isolated_cleavage_probs_matches_in_process():
    in_process = Pepsickle().cleavage_probs(PROTEIN)
    isolated = Pepsickle(isolate_subprocess=True).cleavage_probs(PROTEIN)
    assert isolated == pytest.approx(in_process)


def test_isolated_cleavage_probs_batches_unique_sequences(monkeypatch):
    calls = []

    def fake_run(args, input, text, capture_output, timeout):
        calls.append({
            "args": args,
            "request": json.loads(input),
            "text": text,
            "capture_output": capture_output,
            "timeout": timeout,
        })
        results = {
            sequence: [0.25] * len(sequence)
            for sequence in calls[-1]["request"]["sequences"]
        }
        return subprocess.CompletedProcess(
            args=args,
            returncode=0,
            stdout=json.dumps({"results": results,
                               "identity": Pepsickle(human_only=True)._identity()}),
            stderr="",
        )

    monkeypatch.setattr("mhctools.pepsickle.subprocess.run", fake_run)

    predictor = Pepsickle(
        threshold=0.25,
        human_only=True,
        isolate_subprocess=True,
        subprocess_timeout=7,
    )
    result = predictor.cleavage_probs_many([PROTEIN, PROTEIN, "AC"])

    assert result[PROTEIN] == [0.25] * len(PROTEIN)
    assert result["AC"] == [0.25, 0.25]
    assert len(calls) == 1
    assert calls[0]["request"] == {
        "model_type": "epitope",
        "proteasome_type": None,
        "human_only": True,
        "threshold": 0.25,
        "sequences": [PROTEIN, "AC"],
        "device": predictor.device,
        "batch_size": predictor.batch_size,
        "precision": predictor.precision,
    }
    assert calls[0]["text"] is True
    assert calls[0]["capture_output"] is True
    assert calls[0]["timeout"] == 7


# -- predict --

def test_predict_returns_peptide_preds(predictor):
    results = predictor.predict(PEPTIDES)
    assert isinstance(results, list)
    assert len(results) == len(PEPTIDES)
    for pp in results:
        assert isinstance(pp, PeptideResult)
        assert len(pp.preds) == 1
        pred = pp.preds[0]
        assert pred.kind == Kind.proteasome_cleavage
        assert pred.score is None
        assert pred.measurement_context.status == "missing"
        assert pp.cleavage is None
        assert pred.predictor_name == "pepsickle"


def test_predict_with_flanks(predictor):
    # With flanking context, C-terminal should get non-zero scores
    results = predictor.predict(
        ["SIINFEKL"],
        n_flanks=["MFVFLVLL"],
        c_flanks=["PLVSSQCV"],
    )
    pred = results[0].preds[0]
    assert pred.n_flank == "MFVFLVLL"
    assert pred.c_flank == "PLVSSQCV"
    assert pred.kind == Kind.proteasome_cleavage


def test_predict_dataframe(predictor):
    df = predictor.predict_dataframe(PEPTIDES)
    assert list(df.columns) == list(COLUMNS)
    assert len(df) == len(PEPTIDES)
    assert (df["kind"] == "proteasome_cleavage").all()
    assert (df["predictor_name"] == "pepsickle").all()
    assert df.score.isna().all()


def test_boundary_scores_and_previous_mode_on_mage_a3(predictor):
    # Same MAGE-A3 substrate as the isolated worker conformance test.
    sequence = "LSRKVAELVHFLLLKYRAR"
    peptide = sequence[3:-3]
    profile = Pepsickle(human_only=True).cleavage_probs(sequence)
    result = predictor.predict([peptide], n_flanks=["LSR"], c_flanks=["RAR"])[0]
    assert result.cleavage.model_name == "pepsickle-in-vivo-human-only"
    assert result.cleavage.score == pytest.approx((profile[2] * profile[-4]) ** 0.5)
    unflanked_n = predictor.predict([sequence[:-3]], c_flanks=["RAR"])[0]
    assert unflanked_n.cleavage.score == pytest.approx(profile[-4])

    legacy = Pepsickle(human_only=False, scoring="cterm_max_internal")
    profile = legacy.cleavage_probs(sequence)
    result = legacy.predict([peptide], n_flanks=["LSR"], c_flanks=["RAR"])[0]
    assert result.cleavage.model_name == "pepsickle-in-vivo-all-mammal"
    assert result.cleavage.score == pytest.approx(profile[-4] * (1 - max(profile[3:-4])))


@pytest.mark.parametrize("scoring", [None, "cterm", "cterm_max_internal"])
def test_short_fragment_flanks_preserve_missing_rows(scoring):
    predictor = Pepsickle(scoring=scoring)
    frame = predictor.predict_dataframe(
        ["VAELVHFLL"] * 4, n_flanks=["LSRK"] * 4, c_flanks=["", "L", "LK", "LKY"])
    assert frame.c_flank.tolist() == ["", "L", "LK", "LKY"]
    assert frame.score.isna().tolist() == [True, True, True, False]


def test_internal_survival_does_not_require_a_c_flank():
    predictor = Pepsickle(scoring="internal_survival")
    profile = predictor.cleavage_probs("VAELVHFLL")
    result = predictor.predict(["VAELVHFLL"])[0]
    assert result.cleavage.score == pytest.approx(1 - max(profile[:-1]))


# -- predict_proteins --

@pytest.mark.parametrize("flank_length", [0, 5])
def test_protein_end_requires_no_cut_and_preserves_nearby_bonds(predictor, flank_length):
    protein = "LSRKVAELVHFLLLKYRAR"
    profile = predictor.cleavage_probs(protein)
    assert profile[-1] == 0.0
    windows = predictor.predict_proteins(
        protein, peptide_lengths=9, flank_length=flank_length)["seq"]
    for offset, window in enumerate(windows):
        c = 1.0 if offset + 9 == len(protein) else profile[offset + 8]
        expected = (profile[offset - 1] * c) ** 0.5 if offset else c
        assert window.cleavage.score == pytest.approx(expected)
    assert predictor.predict([protein[-9:]], n_flanks=[protein[:-9]])[0].cleavage is None


def test_predict_proteins(predictor):
    result = predictor.predict_proteins({"spike": PROTEIN})
    assert "spike" in result
    preds_list = result["spike"]
    assert all(isinstance(pp, PeptideResult) for pp in preds_list)
    expected_count = sum(len(PROTEIN) - k + 1 for k in [8, 9, 10, 11, 12])
    assert len(preds_list) == expected_count
    for pp in preds_list:
        pred = pp.preds[0]
        assert pred.kind == Kind.proteasome_cleavage
        assert pred.source_sequence_name == "spike"
        assert 0.0 <= pred.score <= 1.0


def test_predict_proteins_scores_vary(predictor):
    result = predictor.predict_proteins({"spike": PROTEIN})
    scores = [pp.preds[0].score for pp in result["spike"]]
    assert len({round(s, 4) for s in scores}) > 1


def test_predict_proteins_with_flank_length(predictor):
    result = predictor.predict_proteins({"spike": PROTEIN}, flank_length=5)
    preds_list = result["spike"]
    # Check that flanks are recorded
    mid = preds_list[len(preds_list) // 2].preds[0]
    assert len(mid.n_flank) > 0
    assert len(mid.c_flank) > 0


def test_predict_proteins_dataframe(predictor):
    df = predictor.predict_proteins_dataframe(
        {"spike": PROTEIN}, sample_name="sample1")
    assert list(df.columns) == list(COLUMNS)
    assert (df["source_sequence_name"] == "spike").all()
    assert (df["sample_name"] == "sample1").all()


def test_predict_proteins_string_input(predictor):
    result = predictor.predict_proteins(PROTEIN)
    assert "seq" in result


def test_predict_proteins_multiple_lengths(predictor):
    p = Pepsickle(default_peptide_lengths=[8, 9, 10])
    result = p.predict_proteins({"s": PROTEIN})
    expected = sum(len(PROTEIN) - k + 1 for k in [8, 9, 10])
    assert len(result["s"]) == expected


# -- predict_cleavage_sites --

def test_predict_cleavage_sites(predictor):
    result = predictor.predict_cleavage_sites({"spike": PROTEIN})
    probs = result["spike"]
    assert len(probs) == len(PROTEIN)
    assert all(0.0 <= p <= 1.0 for p in probs)


def test_canonical_bond_result_excludes_endpoint_sentinel(monkeypatch):
    predictor = Pepsickle(human_only=True, threshold=0.37)
    monkeypatch.setattr(
        predictor,
        "cleavage_probs_many",
        lambda sequences: {sequence: [0.11, 0.22, 0.33, 0.0] for sequence in sequences},
    )
    result = predictor.predict_cleavage(
        PeptideInput("SIIN", source_sequence_name="construct", source_start=20)
    )
    assert [site.bond for site in result.sites] == [1, 2, 3]
    assert [site.score for site in result.sites] == [0.11, 0.22, 0.33]
    assert [site["source_bond"] for site in result.to_dict()["sites"]] == [21, 22, 23]
    assert result.model.name == "pepsickle-in-vivo-human-only"
    assert "weights-sha256:" in result.model.version
    assert "inference-sha256:" in result.model.version
    assert "features-sha256:" in result.model.version
    assert dict(result.conditions)["threshold"] == "0.37"


def test_canonical_facade_rejects_unmodeled_terminal_chemistry():
    facade = PepsickleCleavage(human_only=True)
    result = facade.predict(
        PeptideInput("SIINFEKL", n_term="acetylated")
    )
    assert facade.predictor.isolate_subprocess is True
    assert result.sites == ()
    assert "terminal chemistry" in result.unsupported_reason


def test_canonical_models_are_available_through_cleavage_registry():
    from mhctools import cleavage_models, get_cleavage_model

    catalog = {model.name: model for model in cleavage_models(include_optional=True)}
    assert "pepsickle-in-vivo-human-only" in catalog
    assert "weights-sha256:" in catalog["pepsickle-in-vivo-human-only"].version
    predictor = get_cleavage_model("pepsickle-in-vivo-human-only")
    assert isinstance(predictor, PepsickleCleavage)
    assert predictor.predictor.human_only is True


def test_legacy_peptide_level_predict_api_is_unchanged(predictor):
    result = predictor.predict(["SIINFEKL"])
    assert len(result) == 1
    assert result[0].preds[0].peptide == "SIINFEKL"


@pytest.mark.parametrize("human_only", [False, True])
def test_digestion_variants_match_upstream_and_change_profile(human_only):
    from pepsickle.model_functions import (
        initialize_digestion_model, predict_protein_cleavage_locations)

    model = initialize_digestion_model(human_only=human_only)
    profiles = []
    for proteasome_type in ("C", "I"):
        expected = predict_protein_cleavage_locations(
            PROTEIN, model, mod_type="in-vitro-2", proteasome_type=proteasome_type)
        predictor = Pepsickle(
            model_type="in-vitro-2", proteasome_type=proteasome_type,
            human_only=human_only, isolate_subprocess=True)
        result = predictor.predict_cleavage(PeptideInput(PROTEIN, source_start=7))
        scores = [site.score for site in result.sites]
        assert scores == pytest.approx([row[2] for row in expected[:-1]])
        assert len(scores) == len(PROTEIN) - 1
        assert dict(result.conditions)["proteasome_type"] == proteasome_type
        assert result.to_dict()["sites"][0]["source_bond"] == 8
        assert "digestion" in result.model.assay
        profiles.append(scores)
    assert profiles[0] != profiles[1]


@pytest.mark.parametrize("options, message", [
    ({"proteasome_type": "I"}, "agnostic"),
    ({"model_type": "in-vitro-2"}, "require proteasome_type"),
    ({"model_type": "in-vitro", "proteasome_type": "C", "human_only": True}, "human_only"),
    ({"model_type": "unknown"}, "Unknown"),
])
def test_inapplicable_model_settings_raise(options, message):
    with pytest.raises(ValueError, match=message):
        Pepsickle(**options)


def test_native_context_batch_uses_flanks_and_preserves_unknown_termini():
    from mhctools import predict_cleavage_batch

    inputs = [dict(id=name, peptide="SIINFEKL", n_flank=n, c_flank=c)
              for name, n, c in (("a", "AAAA", "GGGG"), ("b", "LLLL", "RRRR"))]
    report = predict_cleavage_batch(inputs, [dict(
        id="tumor", context="tumor", models=["pepsickle-in-vivo-human-only"])],
        raise_on_error=True)
    results = report["assessments"]
    assert all(r["status"] == "assessed" for r in results)
    assert all(r["result"]["peptide"]["n_term"] == "unknown" for r in results)
    assert all("sequence_context_only" in dict(r["result"]["conditions"])["input_scope"] for r in results)
    assert results[0]["overlays"][0]["c_boundary"]["score"] != results[1]["overlays"][0]["c_boundary"]["score"]


# -- scoring --

def test_scoring_cterm_only():
    p = Pepsickle(scoring=score_cterm)
    result = p.predict_proteins({"s": PROTEIN})
    probs = p.cleavage_probs(PROTEIN)
    # First 8-mer: offset=0, c_term = probs[7]
    first = result["s"][0].preds[0]
    assert len(first.peptide) == 8
    assert first.score == pytest.approx(probs[7])


def test_scoring_methods_produce_different_scores():
    fns = [score_cterm, score_cterm_anti_max_internal,
           score_nterm_cterm_anti_max_internal]
    scores_by_fn = {}
    for fn in fns:
        p = Pepsickle(scoring=fn)
        result = p.predict_proteins({"s": PROTEIN})
        scores_by_fn[fn.__name__] = [
            pp.preds[0].score for pp in result["s"]]
    unique = {
        tuple(round(s, 6) for s in v) for v in scores_by_fn.values()}
    assert len(unique) > 1
