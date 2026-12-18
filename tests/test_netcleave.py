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

from functools import lru_cache
from tests.snapshot_fixtures import populate_snapshot
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest

from mhctools import Panel, RandomBindingPredictor
from mhctools.artifacts import resolve_artifact_path
from mhctools.netcleave import (
    NetCleave,
    NetCleave_I,
    NetCleave_II,
)
from mhctools.pred import COLUMNS, Kind


# ---------------------------------------------------------------------------
# Constructor / validation — no NetCleave install required.
# ---------------------------------------------------------------------------

def test_init_invalid_class():
    with pytest.raises(ValueError, match="mhc_class"):
        NetCleave(mhc_class="bad")


def test_init_missing_path_raises():
    with pytest.raises(FileNotFoundError, match="incomplete"):
        NetCleave(netcleave_path="/nonexistent/netcleave")


@pytest.mark.parametrize("constructor", [NetCleave, NetCleave_I, NetCleave_II])
@pytest.mark.parametrize("argument,environment,expected", [
    ("explicit-python", "configured-python", "explicit-python"),
    (None, "configured-python", "configured-python"),
    (None, None, sys.executable),
])
def test_runtime_selection(constructor, argument, environment, expected, tmp_path, monkeypatch):
    """The explicit override, configured isolated runtime and default all work."""
    for name in ("explicit-python", "configured-python"):
        (tmp_path / name).symlink_to(sys.executable)
    argument = str(tmp_path / argument) if argument else None
    environment = str(tmp_path / environment) if environment else None
    expected = str(tmp_path / expected)
    populate_snapshot(tmp_path, "netcleave")
    model = tmp_path / "model"
    model.mkdir()
    (model / "model_model.h5").touch()
    if environment is None:
        monkeypatch.delenv("NETCLEAVE_PYTHON", raising=False)
    else:
        monkeypatch.setenv("NETCLEAVE_PYTHON", environment)
    predictor = constructor(
        netcleave_path=str(tmp_path), model_path=str(model),
        python_executable=argument)
    assert predictor.python_executable == expected


def test_prediction_uses_writable_scratch_not_model_checkout(tmp_path, monkeypatch):
    checkout = tmp_path / "netcleave"
    checkout.mkdir()
    populate_snapshot(checkout, "netcleave")
    model = checkout / "model"
    model.mkdir()
    (model / "model_model.h5").touch()
    predictor = NetCleave(netcleave_path=str(checkout), model_path=str(model))
    workdirs = []

    def fake_run(command, *, cwd, capture_output, timeout):
        workdir = Path(cwd)
        workdirs.append(workdir)
        assert workdir != checkout
        assert Path(command[1]) == checkout / "NetCleave.py"
        input_csv = Path(command[command.index("--predict") + 1])
        output_dir = workdir / "output"
        output_dir.mkdir()
        (output_dir / (input_csv.stem + "_NetCleave.csv")).write_text(
            "uniprot_id,epitope,cleavage_site,prediction\n"
            "0,SIINFEKL,FEKLDGH,0.75\n"
        )
        return SimpleNamespace(returncode=0, stdout=b"", stderr=b"")

    monkeypatch.setattr("mhctools.netcleave.subprocess.run", fake_run)
    assert predictor._run_netcleave([("SIINFEKL", "SIINFEKLDGH", "FEKLDGH")]) == [0.75]
    assert not workdirs[0].exists()
    assert not list((checkout / "output").iterdir())


@pytest.fixture
def fixed_netcleave(tmp_path, monkeypatch):
    checkout = tmp_path / "netcleave"
    checkout.mkdir()
    populate_snapshot(checkout, "netcleave")
    model = checkout / "model"
    model.mkdir()
    (model / "model_model.h5").touch()
    predictor = NetCleave(netcleave_path=str(checkout), model_path=str(model))

    captured = []

    def fake_run_netcleave(requests):
        captured.extend(requests)
        return [0.5] * len(requests)

    monkeypatch.setattr(predictor, "_run_netcleave", fake_run_netcleave)
    return predictor, captured


def test_predict_proteins_accepts_one_shot_peptide_lengths(fixed_netcleave):
    predictor, captured = fixed_netcleave
    results = predictor.predict_proteins(
        {"p1": "SIINFEKLLDGH", "p2": "GILGFVFTLDGH"},
        peptide_lengths=iter([9]),
    )

    assert set(results) == {"p1", "p2"}
    assert [r.cleavage.peptide for r in results["p1"] if r.cleavage is not None] == ["SIINFEKLL"]
    assert [r.cleavage.peptide for r in results["p2"] if r.cleavage is not None] == ["GILGFVFTL"]
    assert [req[0] for req in captured] == ["SIINFEKLL", "GILGFVFTL"]


def test_panel_preserves_netcleave_defaults_and_empty_terminal_results(fixed_netcleave):
    predictor, _ = fixed_netcleave
    protein = "MAAGVTDVGMAVATGSWDSFLK"
    panel = Panel([predictor])
    assert panel.protein_input_flank_lengths() == (0, 3)
    direct = predictor.predict_proteins(protein)
    assert panel.predict_proteins(protein) == direct
    mixed = Panel([predictor, RandomBindingPredictor()]).predict_proteins(protein)
    assert [r.cleavage for r in mixed["seq"]] == [r.cleavage for r in direct["seq"]]
    assert all(r.affinity is not None for r in mixed["seq"])


@pytest.mark.parametrize("csv_body", [
    # Missing requested row entirely.
    "uniprot_id,epitope,cleavage_site,prediction\n",
    # Row present with NaN prediction.
    "uniprot_id,epitope,cleavage_site,prediction\n0,SIINFEKL,FEKLDGH,nan\n",
])
def test_run_netcleave_raises_on_missing_or_nan_output(tmp_path, monkeypatch, csv_body):
    checkout = tmp_path / "netcleave"
    checkout.mkdir()
    populate_snapshot(checkout, "netcleave")
    model = checkout / "model"
    model.mkdir()
    (model / "model_model.h5").touch()
    predictor = NetCleave(netcleave_path=str(checkout), model_path=str(model))

    def fake_run(command, *, cwd, capture_output, timeout):
        workdir = Path(cwd)
        input_csv = Path(command[command.index("--predict") + 1])
        output_dir = workdir / "output"
        output_dir.mkdir()
        (output_dir / (input_csv.stem + "_NetCleave.csv")).write_text(csv_body)
        return SimpleNamespace(returncode=0, stdout=b"", stderr=b"")

    monkeypatch.setattr("mhctools.netcleave.subprocess.run", fake_run)
    with pytest.raises(ValueError, match="missing valid prediction.*SIINFEKL"):
        predictor._run_netcleave([("SIINFEKL", "SIINFEKLDGH", "FEKLDGH")])


def test_netcleave_rejects_noncanonical_residues_before_running(tmp_path, monkeypatch):
    from mhctools import UnsupportedResidueError

    checkout = tmp_path / "netcleave"
    checkout.mkdir()
    populate_snapshot(checkout, "netcleave")
    model = checkout / "model"
    model.mkdir()
    (model / "model_model.h5").touch()
    predictor = NetCleave(netcleave_path=str(checkout), model_path=str(model))

    def fail_if_called(*args, **kwargs):
        raise AssertionError("subprocess should not be called on invalid residues")

    monkeypatch.setattr("mhctools.netcleave.subprocess.run", fail_if_called)

    with pytest.raises(UnsupportedResidueError) as exc_pep:
        predictor.predict(["SIINXKL"], c_flanks=["DGH"])
    assert exc_pep.value.field == "peptide"
    assert exc_pep.value.residues == ("X",)

    with pytest.raises(UnsupportedResidueError) as exc_flank:
        predictor.predict(["SIINFEKL"], c_flanks=["DXH"])
    assert exc_flank.value.field == "c_flank"
    assert exc_flank.value.residues == ("X",)

    with pytest.raises(UnsupportedResidueError) as exc_prot:
        predictor.predict_proteins({"p1": "SIINFEKLLUXH"}, peptide_lengths=[9])
    assert exc_prot.value.residues == ("U", "X")


# ---------------------------------------------------------------------------
# Model tests — require a cloned NetCleave (weights) and a Python with
# NetCleave's own deps (tensorflow/keras, scikit-learn, biopython).
# ---------------------------------------------------------------------------

try:
    NETCLEAVE_DIR = resolve_artifact_path("netcleave")
except FileNotFoundError:
    NETCLEAVE_DIR = None


# Probed lazily and cached: collecting the unit tests in this module must not
# spawn a subprocess or fail when a cached NetCleave artifact is present on
# disk without a compatible Python environment (NETCLEAVE_PYTHON).
@lru_cache(maxsize=None)
def _runtime_ready():
    if NETCLEAVE_DIR is None:
        return False
    try:
        predictor_i = NetCleave_I(netcleave_path=NETCLEAVE_DIR)
        NetCleave_II(netcleave_path=NETCLEAVE_DIR)
    except (FileNotFoundError, ValueError):
        return False
    try:
        result = subprocess.run(
            [predictor_i.python_executable, "-c", "import Bio, keras, sklearn"],
            capture_output=True,
            timeout=60,
        )
    except (OSError, subprocess.TimeoutExpired):
        return False
    return result.returncode == 0


requires_netcleave = pytest.mark.skipif(
    "not _runtime_ready()",
    reason="NetCleave not runnable (set NETCLEAVE_DIR and NETCLEAVE_PYTHON "
           "to an interpreter with keras, scikit-learn, and biopython; "
           "see docs/testing.md)")


def test_runtime_ready_returns_false_when_python_lacks_keras(tmp_path, monkeypatch):
    """A cached NetCleave checkout without keras in the sidecar Python skips cleanly (#692)."""
    checkout = tmp_path / "netcleave"
    checkout.mkdir()
    populate_snapshot(checkout, "netcleave")
    for mhc_class in ("I", "II"):
        model_dir = checkout / "data" / "models" / f"{mhc_class}_mass-spectrometry_HLA"
        model_dir.mkdir(parents=True, exist_ok=True)
        (model_dir / f"{mhc_class}_mass-spectrometry_HLA_model.h5").touch()

    monkeypatch.setattr("tests.test_netcleave.NETCLEAVE_DIR", checkout)
    monkeypatch.delenv("NETCLEAVE_PYTHON", raising=False)
    monkeypatch.setattr(
        "tests.test_netcleave.subprocess.run",
        lambda *args, **kwargs: SimpleNamespace(returncode=1, stdout=b"", stderr=b"No module named 'keras'"),
    )
    _runtime_ready.cache_clear()
    try:
        assert _runtime_ready() is False
    finally:
        _runtime_ready.cache_clear()


# Reference C-terminal cleavage scores from NetCleave's OWN CLI
# (`NetCleave.py --predict ... --pred_input 3`) on the pan-allele models,
# with protein_seq = peptide + c_flank. Upstream code, not this wrapper.
# Keys: (peptide, c_flank).
CLASS_I_REF = {
    ("SIINFEKL", "DGH"): 0.842449,
    ("GILGFVFTL", "QRS"): 0.908024,
    ("NLVPMVATV", "KKK"): 0.582904,
    ("LLWNGPMAV", "QRS"): 0.696255,
}
CLASS_II_REF = {
    ("SIINFEKL", "DGH"): 0.360996,
    ("GILGFVFTL", "QRS"): 0.260713,
    ("NLVPMVATV", "KKK"): 0.245104,
    ("LLWNGPMAV", "QRS"): 0.227258,
}


@pytest.fixture(scope="module")
def predictor_I():
    return NetCleave_I(netcleave_path=NETCLEAVE_DIR)


@pytest.fixture(scope="module")
def predictor_II():
    return NetCleave_II(netcleave_path=NETCLEAVE_DIR)


def _predict_ref(predictor, ref):
    pairs = list(ref)
    peptides = [p for p, _ in pairs]
    c_flanks = [c for _, c in pairs]
    return pairs, predictor.predict(peptides, c_flanks=c_flanks)


@pytest.mark.requires_external_tool
@requires_netcleave
def test_reproduces_cli_class_I(predictor_I):
    pairs, results = _predict_ref(predictor_I, CLASS_I_REF)
    for (pep, cflank), pp in zip(pairs, results):
        got = pp.cleavage.score
        assert got == pytest.approx(CLASS_I_REF[(pep, cflank)], abs=1e-3)


@pytest.mark.requires_external_tool
@requires_netcleave
def test_reproduces_cli_class_II(predictor_II):
    pairs, results = _predict_ref(predictor_II, CLASS_II_REF)
    for (pep, cflank), pp in zip(pairs, results):
        got = pp.endolysosomal_cleavage.score
        assert got == pytest.approx(CLASS_II_REF[(pep, cflank)], abs=1e-3)


@pytest.mark.requires_external_tool
@requires_netcleave
def test_class_I_emits_proteasome_kind(predictor_I):
    pp = predictor_I.predict(["SIINFEKL"], c_flanks=["DGH"])[0]
    pred = pp.preds[0]
    assert pred.kind == Kind.proteasome_cleavage
    assert pred.predictor_name == "netcleave"
    assert pred.c_flank == "DGH"
    assert pred.allele == ""
    assert 0.0 <= pred.score <= 1.0


@pytest.mark.requires_external_tool
@requires_netcleave
def test_class_II_emits_endolysosomal_kind(predictor_II):
    pp = predictor_II.predict(["SIINFEKL"], c_flanks=["DGH"])[0]
    assert pp.preds[0].kind == Kind.endolysosomal_cleavage


@pytest.mark.requires_external_tool
@requires_netcleave
def test_kind_support_metadata(predictor_I, predictor_II):
    assert predictor_I.kind_support() == {
        Kind.proteasome_cleavage: {"mhc_dependence": "none", "mhc_class": "I"}}
    assert predictor_II.kind_support() == {
        Kind.endolysosomal_cleavage: {"mhc_dependence": "none", "mhc_class": "II"}}


@pytest.mark.requires_external_tool
@requires_netcleave
def test_class_I_stronger_than_class_II(predictor_I, predictor_II):
    """NetCleave's class-I C-terminal signal is much stronger than class-II
    (paper AUC 0.91 vs 0.66); the pan models reflect this on these peptides."""
    pairs = list(CLASS_I_REF)
    peptides = [p for p, _ in pairs]
    c_flanks = [c for _, c in pairs]
    s1 = [pp.cleavage.score
          for pp in predictor_I.predict(peptides, c_flanks=c_flanks)]
    s2 = [pp.endolysosomal_cleavage.score
          for pp in predictor_II.predict(peptides, c_flanks=c_flanks)]
    for a, b in zip(s1, s2):
        assert a > b


@pytest.mark.requires_external_tool
@requires_netcleave
def test_predict_requires_c_flanks(predictor_I):
    with pytest.raises(ValueError, match="c_flanks"):
        predictor_I.predict(["SIINFEKL"])


@pytest.mark.requires_external_tool
@requires_netcleave
def test_short_c_flank_yields_empty_result(predictor_I):
    # 2-residue c_flank can't build the 4+3 site -> empty PeptideResult,
    # but the result list stays aligned 1:1 with the input.
    results = predictor_I.predict(["SIINFEKL"], c_flanks=["AB"])
    assert len(results) == 1
    assert results[0].preds == ()


@pytest.mark.requires_external_tool
@requires_netcleave
def test_mixed_valid_and_short_flanks_stay_aligned(predictor_I):
    results = predictor_I.predict(
        ["SIINFEKL", "GILGFVFTL"], c_flanks=["AB", "QRS"])
    assert len(results) == 2
    assert results[0].preds == ()             # short flank
    assert results[1].cleavage is not None    # valid


@pytest.mark.requires_external_tool
@requires_netcleave
def test_predict_proteins(predictor_I):
    protein = "MASIINFEKLDGHKQRLLWNGPMAVQRSTTT"  # SIINFEKL@2, LLWNGPMAV@16
    results = predictor_I.predict_proteins({"p": protein}, peptide_lengths=[8, 9])
    assert "p" in results
    scored = {pp.cleavage.peptide: pp.cleavage
              for pp in results["p"] if pp.cleavage}
    # peptide scored in real protein context matches the CLI reference
    assert scored["SIINFEKL"].score == pytest.approx(0.842449, abs=1e-3)
    assert scored["SIINFEKL"].offset == 2
    assert scored["SIINFEKL"].source_sequence_name == "p"


@pytest.mark.requires_external_tool
@requires_netcleave
def test_predict_proteins_repeated_peptide(predictor_I):
    """Regression: a peptide occurring more than once in the protein must not
    crash (NetCleave emits one row per occurrence). Each occurrence is scored
    in its own downstream context."""
    # SIINFEKL appears at offset 2 (downstream DGH) and offset 16 (downstream QRS)
    protein = "MASIINFEKLDGHKQRSIINFEKLQRSTTT"
    results = predictor_I.predict_proteins({"p": protein}, peptide_lengths=[8])
    hits = [pp.cleavage for pp in results["p"]
            if pp.cleavage and pp.cleavage.peptide == "SIINFEKL"]
    assert len(hits) == 2
    by_offset = {h.offset: h for h in hits}
    assert by_offset[2].c_flank == "DGH"
    assert by_offset[16].c_flank == "QRS"
    # Each occurrence matches predict() with the same downstream flank, and
    # the differing downstream context gives differing scores.
    assert by_offset[2].score == pytest.approx(
        predictor_I.predict(["SIINFEKL"], c_flanks=["DGH"])[0].cleavage.score,
        abs=1e-6)
    assert by_offset[16].score == pytest.approx(
        predictor_I.predict(["SIINFEKL"], c_flanks=["QRS"])[0].cleavage.score,
        abs=1e-6)
    assert by_offset[2].score != by_offset[16].score


@pytest.mark.requires_external_tool
@requires_netcleave
def test_predict_recurring_peptide_in_flank(predictor_I):
    """Regression: a peptide that recurs within peptide+flank must not crash."""
    pp = predictor_I.predict(["AAAAAAAA"], c_flanks=["AAA"])[0]
    assert pp.cleavage is not None
    assert 0.0 <= pp.cleavage.score <= 1.0


@pytest.mark.requires_external_tool
@requires_netcleave
def test_two_instances_do_not_interfere(predictor_I, predictor_II):
    """Regression: distinct instances must not collide on the shared output
    dir — each keeps its own class-correct score and Kind."""
    a = predictor_I.predict(["SIINFEKL"], c_flanks=["DGH"])[0].cleavage
    b = predictor_II.predict(["SIINFEKL"], c_flanks=["DGH"])[0].endolysosomal_cleavage
    assert a.kind == Kind.proteasome_cleavage
    assert b.kind == Kind.endolysosomal_cleavage
    assert a.score == pytest.approx(CLASS_I_REF[("SIINFEKL", "DGH")], abs=1e-3)
    assert b.score == pytest.approx(CLASS_II_REF[("SIINFEKL", "DGH")], abs=1e-3)


@pytest.mark.requires_external_tool
@requires_netcleave
def test_predict_dataframe_schema(predictor_II):
    df = predictor_II.predict_dataframe(["SIINFEKL"], c_flanks=["DGH"])
    assert list(df.columns) == list(COLUMNS)
    assert df["kind"].iloc[0] == Kind.endolysosomal_cleavage
    assert df["c_flank"].iloc[0] == "DGH"


@pytest.mark.requires_external_tool
@requires_netcleave
def test_repeated_calls_consistent(predictor_I):
    a = predictor_I.predict(["SIINFEKL"], c_flanks=["DGH"])[0].cleavage.score
    b = predictor_I.predict(["SIINFEKL"], c_flanks=["DGH"])[0].cleavage.score
    assert a == b


@pytest.mark.requires_external_tool
@requires_netcleave
def test_predict_empty_returns_empty(predictor_I):
    assert predictor_I.predict([], c_flanks=[]) == []
    assert predictor_I.predict([]) == []   # no c_flanks needed for empty input


@pytest.mark.requires_external_tool
@requires_netcleave
def test_subclasses_set_class(predictor_I, predictor_II):
    assert predictor_I.mhc_class == "I"
    assert predictor_II.mhc_class == "II"
    assert isinstance(predictor_I, NetCleave)
    assert isinstance(predictor_II, NetCleave)
