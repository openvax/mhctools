"""Regression tests for isolated model fixes and performance improvements (#898, #899, #900, #906)."""

import logging
from pathlib import Path
import struct
import subprocess
import sys

import numpy as np
import pandas as pd
import pytest

from mhctools import (
    IEDBForeignness,
    Kind,
    MixMHCpred,
    MixTCRpred,
    NeoAgGBM,
    NeoantigenFitness,
    NetTCR,
    PeptideResult,
    PeptiVerse,
    PeptiVerseCPP,
    PlifePred2,
    Prediction,
    ProteomeSeedIndex,
    ReferenceAlignmentIndex,
    Repitope,
    SelfDissimilarity,
    TCR,
    TESLAClassifier,
    TLimmuno2,
    UnsupportedAllele,
    UnsupportedResidueError,
    antigen_garnish_classify,
    boltzmann_dissimilarity,
    load_repitope_score_table,
    smith_waterman_score,
    smith_waterman_scores,
)
from mhctools import _tf_checkpoint, _tflite_numpy, mixtcrpred, plifepred2
from mhctools.deepimmuno import (
    _AMINO_ALPHABET,
    _PSEUDOSEQUENCE_LENGTH,
    _REQUIRED_TENSOR_SHAPES,
    _DeepImmunoNativeModel,
    _conv2d_valid,
)
from mhctools.local_alignment import get_cached_proteome_seed_index
from mhctools.nettcr import _encode_feature
from mhctools.peptiverse import _MODEL_DIRECTORY
from mhctools.peptiverse_sidecar import _precompute_batched_wt_embeddings
from mhctools.repitope import _LOCAL_RSCRIPT_TEMPLATE
from mhctools.tesla import extract_allele_values
from mhctools.tulip import MISSING_TOKEN, Tulip
from tests.snapshot_fixtures import populate_snapshot


# ---------------------------------------------------------------------------
# #898 & #906: MixTCRpred, MixMHCpred, NetTCR, Tulip
# ---------------------------------------------------------------------------


def _make_mixtcrpred_home(tmp_path: Path) -> Path:
    from mhctools.artifacts import _SNAPSHOTS

    home = tmp_path / "MixTCRpred"
    for relative in _SNAPSHOTS["mixtcrpred"].required_paths:
        path = home / relative
        path.parent.mkdir(parents=True, exist_ok=True)
        path.touch()
    pd.DataFrame([{
        "MixTCRpred_model_name": "A0201_GILGFVFTL",
        "Peptide": "GILGFVFTL",
        "Origin": "Influenza A virus",
        "MHC_class": "MHCI",
        "MHC": "HLA-A*02:01",
        "Host_species": "HomoSapiens",
        "Number_training_abTCR": 2079,
        "AUC_5fold": 0.94,
    }]).to_csv(home / "pretrained_models" / "info_models.csv", index=False)
    (home / "pretrained_models" / "model_A0201_GILGFVFTL.ckpt").write_bytes(b"ckpt")
    return home


def test_mixtcrpred_empty_dataframe_case_nan_and_dedup(tmp_path, monkeypatch):
    home = _make_mixtcrpred_home(tmp_path)
    predictor = MixTCRpred(
        "A0201_GILGFVFTL", mixtcrpred_path=home, mixtcrpred_python=sys.executable)

    empty_df = pd.DataFrame(columns=["cdr3a", "cdr3b", "trav", "traj", "trbv", "trbj"])
    annotated = predictor.annotate_dataframe(empty_df)
    assert annotated.empty
    assert "mixtcrpred_score" in annotated.columns
    assert "mixtcrpred_trav_corrected" in annotated.columns

    # Lowercase/whitespace CDR3s normalize cleanly; NaN raises ValueError (not TypeError);
    # invalid residue sets input_indices.
    tcr_lower = TCR(
        cdr3a=" cagasgntgklif ", cdr3b=" cassirasyeqyf ",
        trav="TRAV27", traj="TRAJ42", trbv="TRBV19", trbj="TRBJ2-6")
    validated = mixtcrpred._validate_tcr(tcr_lower, input_index=0)
    assert validated == ("CAGASGNTGKLIF", "CASSIRASYEQYF")

    tcr_nan = TCR.__new__(TCR)
    object.__setattr__(tcr_nan, "cdr3a", float("nan"))
    object.__setattr__(tcr_nan, "cdr3b", "CASSIRASYEQYF")
    object.__setattr__(tcr_nan, "trav", "TRAV27")
    object.__setattr__(tcr_nan, "traj", "TRAJ42")
    object.__setattr__(tcr_nan, "trbv", "TRBV19")
    object.__setattr__(tcr_nan, "trbj", "TRBJ2-6")
    with pytest.raises(ValueError, match="cdr3a"):
        mixtcrpred._validate_tcr(tcr_nan, input_index=2)

    tcr_bad = TCR(
        cdr3a="CAGASGNTGKLIF", cdr3b="CASSIRABSYEQYF",
        trav="TRAV27", traj="TRAJ42", trbv="TRBV19", trbj="TRBJ2-6")
    with pytest.raises(UnsupportedResidueError) as exc_info:
        mixtcrpred._validate_tcr(tcr_bad, input_index=3)
    assert exc_info.value.input_indices == (3,)

    # Deduplication before invoking sidecar (#906)
    monkeypatch.setattr(mixtcrpred, "__file__", str(tmp_path / "mixtcrpred.py"))
    seen_rows = tmp_path / "seen_count.txt"
    (tmp_path / "mixtcrpred_sidecar.py").write_text(f"""
import csv, sys
from pathlib import Path
args = dict(zip(sys.argv[1::2], sys.argv[2::2]))
with open(args["--input"]) as f:
    rows = list(csv.DictReader(f))
Path({str(seen_rows)!r}).write_text(str(len(rows)))
with open(args["--output"], "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["__mhctools_id", "score", "percentile_rank", "note"])
    for r in rows:
        i = int(r["__mhctools_id"])
        w.writerow([i, float(i + 1), 0.5, "n" + str(i)])
""")
    t1 = TCR(cdr3a="CAGASGNTGKLIF", cdr3b="CASSIRASYEQYF",
             trav="TRAV27", traj="TRAJ42", trbv="TRBV19", trbj="TRBJ2-6")
    t2 = TCR(cdr3a="CAGASGNTGKLIF", cdr3b="CASSIRSSYEQYF",
             trav="TRAV27", traj="TRAJ42", trbv="TRBV19", trbj="TRBJ2-6")
    out = predictor._run_sidecar([t1, t2, t1])
    assert seen_rows.read_text() == "2"
    assert out["score"].tolist() == [1.0, 2.0, 1.0]
    assert predictor.last_qc["note"].tolist() == ["n0", "n1", "n0"]


def test_mixmhcpred_predict_detailed_honors_output_dir_without_motifs(
        tmp_path, monkeypatch):
    predictor = MixMHCpred(alleles=["HLA-A*02:01"], program_name=sys.executable)
    predictor._version = "3.0"
    out_dir = tmp_path / "plain_out"

    def fake_run(args, stdout_path):
        assert "-m" not in args
        dest = Path(args[args.index("-o") + 1])
        dest.write_text(
            "# MixMHCpred (v3.0)\n"
            "# Alleles: A0201\n"
            "Peptide\tScore_bestAllele\tBestAllele\t%Rank_bestAllele\tScore_A0201\t%Rank_A0201\n"
            "SIINFEKL\t-1.1\tA0201\t2.5\t-1.1\t2.5\n"
        )
        Path(stdout_path).write_text("DONE\n")
        return "DONE\n"

    monkeypatch.setattr(predictor, "_run_command", fake_run)
    result = predictor.predict_detailed(["SIINFEKL"], output_dir=out_dir, output_motifs=False)
    assert result.artifacts is not None
    assert result.artifacts.output_dir == str(out_dir.resolve())
    assert Path(result.artifacts.binding_predictions).is_file()
    assert result.artifacts.binding_predictions.endswith("Binding_predictions.txt")


def test_nettcr_non_identifier_columns_nan_case_and_empty_peptide():
    df = pd.DataFrame({
        "cdr3-a": [" cagasgntgklif "],
        "cdr3 b": ["cassirasyeqyf"],
        "cdr1.a": [float("nan")],
        "from": [None],
        "cdr1-b": [float("nan")],
        "cdr2 b": [None],
    })
    tcrs = NetTCR._tcrs_from_dataframe(
        df,
        cdr_cols={
            "cdr3a": "cdr3-a",
            "cdr3b": "cdr3 b",
            "cdr1a": "cdr1.a",
            "cdr2a": "from",
            "cdr1b": "cdr1-b",
            "cdr2b": "cdr2 b",
        },
    )
    assert len(tcrs) == 1
    assert tcrs[0].cdr3a == "CAGASGNTGKLIF"
    assert tcrs[0].cdr3b == "CASSIRASYEQYF"
    assert tcrs[0].cdr1a == ""
    assert tcrs[0].cdr2a == ""

    # Empty / None / NaN peptide rejected
    for bad in ("", "   ", None, float("nan")):
        with pytest.raises(ValueError, match="pep"):
            _encode_feature([bad], "pep")

    # Vectorized encoding matches lowercase/whitespace normalization
    enc_upper = _encode_feature(["GILGFVFTL"], "pep")
    enc_lower = _encode_feature([" gilgfvftl "], "pep")
    np.testing.assert_array_equal(enc_upper, enc_lower)
    assert enc_upper.shape == (1, 12, 20)

    # Deduplication & uppercase canonicalization in NetTCR._predict_raw
    seen_batches = []

    class _StubInterp:
        def get_input_details(self):
            return [
                {"name": f"serving_default_{name}:0", "index": i}
                for i, name in enumerate(("pep", "a1", "a2", "a3", "b1", "b2", "b3"))
            ]

        def get_output_details(self):
            return [{"index": 0}]

        def run(self, feed):
            batch = feed[0].shape[0]
            seen_batches.append(batch)
            return {0: np.full((batch, 1), 0.75, dtype=np.float32)}

    stub_model = NetTCR.__new__(NetTCR)
    stub_model._interpreters = [_StubInterp()]
    stub_model._model_paths = []

    tcr = TCR(cdr3a="CAGASGNTGKLIF", cdr3b="CASSIRASYEQYF",
              cdr1a="SVFSS", cdr2a="VVTGGEV", cdr1b="LNHDA", cdr2b="SQIVND")
    results = stub_model.predict_pairs([(" gilgfvftl ", tcr), ("GILGFVFTL", tcr)])
    assert seen_batches == [1]
    assert [r.preds[0].peptide for r in results] == ["GILGFVFTL", "GILGFVFTL"]
    assert [r.preds[0].score for r in results] == [pytest.approx(0.75), pytest.approx(0.75)]


def test_tulip_case_allele_path_and_residue_validation(tmp_path, monkeypatch):
    assert Tulip._clean("  gilgfvftl  ") == "GILGFVFTL"
    assert Tulip._clean(float("nan")) == MISSING_TOKEN
    assert Tulip._clean(pd.NA) == MISSING_TOKEN
    with pytest.raises(TypeError, match="str or None"):
        Tulip._clean(123)

    t = Tulip.__new__(Tulip)
    t.tulip_home = str(tmp_path)
    t.tulip_python = "/usr/bin/python3"
    t.model_config = str(tmp_path / "cfg.json")
    t.weights = str(tmp_path / "w.bin")
    t.batch_size = 512
    t.timeout = None

    tcr = TCR(cdr3a="CAAA", cdr3b="CASS", name="clone1")

    for bad_pep in ("", "  ", None, float("nan"), "../GILGFVFTL", "GIL/GFVFTL", "GIL\\GFVFTL"):
        with pytest.raises(ValueError):
            t.predict_pairs([(bad_pep, tcr, "A0201")])

    with pytest.raises(UnsupportedResidueError) as exc_info:
        t.predict_pairs([("GILGFXFTL", tcr, "A0201")])
    assert exc_info.value.input_indices == (0,)

    seen_csvs = []

    def fake_run(cmd, **kwargs):
        test_dir = cmd[cmd.index("--test_dir") + 1]
        output = cmd[cmd.index("--output") + 1]
        df = pd.read_csv(test_dir).reset_index(drop=True)
        seen_csvs.append(df.copy())
        for peptide, grp in df.groupby("peptide", sort=False):
            pd.DataFrame({
                "CDR3a": grp["CDR3a"].values,
                "CDR3b": grp["CDR3b"].values,
                "peptide": peptide,
                "score": [0.42] * len(grp),
                "rank": range(len(grp)),
            }).to_csv(output + str(peptide) + ".csv")
        return subprocess.CompletedProcess(cmd, 0, "ok", "")

    monkeypatch.setattr(subprocess, "run", fake_run)
    results = t.predict_pairs([
        ("gilgfvftl", TCR(cdr3a="caaa", cdr3b="cass", name="clone1"), "A0201"),
        ("GILGFVFTL", tcr, "HLA-A*02:01"),
    ])
    assert len(seen_csvs) == 1
    assert len(seen_csvs[0]) == 1
    assert seen_csvs[0].iloc[0]["peptide"] == "GILGFVFTL"
    assert seen_csvs[0].iloc[0]["MHC"] == "HLA-A*02:01"
    assert [r.preds[0].peptide for r in results] == ["GILGFVFTL", "GILGFVFTL"]
    assert [r.preds[0].allele for r in results] == ["HLA-A*02:01", "HLA-A*02:01"]


# ---------------------------------------------------------------------------
# #899 & #906: local_alignment, foreignness, TESLA, NeoAgGBM, Repitope, TLimmuno2
# ---------------------------------------------------------------------------


def test_local_alignment_ambiguity_empty_refs_long_buckets_and_repeat_proteins():
    # Exact NCBI BLOSUM62 score for X (F vs X = -1, NOT -1000 padding penalty)
    assert smith_waterman_score("SIINFEKL", "SIINXEKL") == 31
    assert smith_waterman_score("SIINFEKL", "SIINBEKL") > 25
    assert smith_waterman_score("SIINFEKL", "SIINZEKL") > 25
    assert smith_waterman_score("SIINFEKL", "SIINUEKL") == 31

    # Empty/whitespace references preserve array length & index positions
    refs = ["SIINFEKL", "", "   ", "GILGFVFTL"]
    scores = smith_waterman_scores("SIINFEKL", refs)
    assert len(scores) == 4
    assert scores[0] == smith_waterman_score("SIINFEKL", "SIINFEKL")
    assert scores[1] == 0
    assert scores[2] == 0
    assert scores[3] == smith_waterman_score("SIINFEKL", "GILGFVFTL")

    # Very long sequences (> 2000 aa) bucketed dynamically match scalar SW
    long_ref = "A" * 2100 + "SIINFEKL" + "A" * 100
    very_long_ref = "G" * 4500 + "SIINFEKL" + "G" * 100
    idx = ReferenceAlignmentIndex([long_ref, very_long_ref])
    assert len(idx._buckets) == 2
    batch = idx.score_query("SIINFEKL")
    assert batch.tolist() == [
        smith_waterman_score("SIINFEKL", long_ref),
        smith_waterman_score("SIINFEKL", very_long_ref),
    ]

    # Repeat protein: ProteomeSeedIndex aggregates per-protein max, matching exact mode
    spacer = "D" * 40
    repeat_protein = spacer.join(["ALNDSIISV"] * 5)
    exact = ProteomeSeedIndex([repeat_protein], exact_residue_cutoff=10_000_000)
    seeded = ProteomeSeedIndex([repeat_protein], exact_residue_cutoff=1)
    exact_scores = exact.score_query("ALNDSIISV", gap_convention="biostrings")
    seeded_scores = seeded.score_query("ALNDSIISV", gap_convention="biostrings")
    assert len(seeded_scores) == 1
    assert int(seeded_scores[0]) == int(exact_scores[0])
    assert boltzmann_dissimilarity(seeded_scores) == pytest.approx(
        boltzmann_dissimilarity(exact_scores), rel=1e-12)

    # Process-level caching across SelfDissimilarity instances (#906)
    s1 = SelfDissimilarity(reference_proteome=[repeat_protein])
    s2 = SelfDissimilarity(reference_proteome=[repeat_protein])
    assert s1._index is s2._index
    assert get_cached_proteome_seed_index(
        [repeat_protein], s1.reference_sha256) is s1._index


def test_foreignness_validation_version_numpy_nan_and_warnings(caplog):
    # np.float32('nan') returns False without ValueError
    assert antigen_garnish_classify(15.0, np.float32("nan"), 0.5, 0.5) is False

    # Upfront gap validation and version encoding
    with pytest.raises(ValueError, match="gap_open"):
        IEDBForeignness(reference_peptides=["GILGFVFTL"], gap_open=5)
    with pytest.raises(ValueError, match="gap_convention"):
        SelfDissimilarity(reference_proteome=["GILGFVFTL"], gap_convention="bogus")

    f1 = IEDBForeignness(reference_peptides=["GILGFVFTL"], gap_open=-11, gap_extend=-1)
    f2 = IEDBForeignness(reference_peptides=["GILGFVFTL"], gap_open=-10, gap_extend=-2)
    assert f1.predictor_version != f2.predictor_version

    d1 = SelfDissimilarity(reference_proteome=["GILGFVFTL"], seed_threshold=11)
    d2 = SelfDissimilarity(reference_proteome=["GILGFVFTL"], seed_threshold=13)
    assert d1.predictor_version != d2.predictor_version

    # NeoantigenFitness extracts Kind.foreignness explicitly & warns on dropped alleles
    class _MultiPredForeignness:
        def predict(self, peptides):
            return [
                PeptideResult(preds=(
                    Prediction(kind=Kind.pMHC_presentation, score=0.9, peptide=p),
                    Prediction(kind=Kind.foreignness, score=0.5, peptide=p),
                ))
                for p in peptides
            ]

    class _PartialAlleleAffinity:
        def predict(self, peptides):
            out = []
            for p in peptides:
                preds = [Prediction(
                    kind=Kind.pMHC_affinity, score=0.5, value=20.0,
                    peptide=p, allele="HLA-A*02:01")]
                if p == "IVLQLSFCK":
                    preds.append(Prediction(
                        kind=Kind.pMHC_affinity, score=0.5, value=30.0,
                        peptide=p, allele="HLA-B*07:02"))
                out.append(PeptideResult(preds=tuple(preds)))
            return out

    fitness = NeoantigenFitness(
        affinity_predictor=_PartialAlleleAffinity(),
        foreignness_predictor=_MultiPredForeignness(),
    )
    with caplog.at_level(logging.WARNING, logger="mhctools.foreignness"):
        res = fitness.predict(["IVLQLSFCK"], reference_peptides=["IVLQLSYCK"])
    assert len(res[0].preds) == 1
    assert res[0].preds[0].allele == "HLA-A*02:01"
    assert "dropped non-overlapping allele" in caplog.text


def test_tesla_validation_version_empty_scalar_and_warnings(caplog):
    class _Stub:
        def predict(self, peptides):
            return [PeptideResult()]

    with pytest.raises(ValueError, match="kind_name"):
        extract_allele_values(_Stub(), ["SIINFEKL"], "bogus")

    default_clf = TESLAClassifier()
    custom_clf = TESLAClassifier(affinity_threshold=50.0)
    assert default_clf.predictor_version == "wells2020-tesla-v1"
    assert custom_clf.predictor_version != default_clf.predictor_version
    assert "aff=50" in custom_clf.predictor_version

    # bool and None/pd.NA raise ValueError (never silently cast bool -> float or TypeError)
    bad_bool_df = pd.DataFrame({
        "affinity": [True],
        "stability": [2.0],
        "abundance": [50.0],
        "agretopicity": [0.05],
    })
    with pytest.raises(ValueError, match="affinity"):
        default_clf.score_dataframe(bad_bool_df)

    bad_na_df = pd.DataFrame({
        "affinity": [None],
        "stability": [2.0],
        "abundance": [50.0],
        "agretopicity": [0.05],
    })
    with pytest.raises(ValueError, match="affinity"):
        default_clf.score_dataframe(bad_na_df)

    # Empty peptides with scalar abundance raises ValueError (not TypeError)
    with pytest.raises(ValueError, match="abundances length"):
        default_clf.predict([], reference_peptides=[], abundances=50.0)

    # Explicit Kind.foreignness extraction and warning on non-overlapping alleles
    class _Aff:
        def predict(self, peptides):
            return [
                PeptideResult(preds=(
                    Prediction(kind=Kind.pMHC_affinity, score=0.8, value=15.0 if p == "ATRYNYTSEK" else 5000.0,
                               peptide=p, allele="HLA-A*02:01"),
                    Prediction(kind=Kind.pMHC_affinity, score=0.8, value=15.0 if p == "ATRYNYTSEK" else 5000.0,
                               peptide=p, allele="HLA-B*07:02"),
                ))
                for p in peptides
            ]

    class _Stab:
        def predict(self, peptides):
            return [
                PeptideResult(preds=(
                    Prediction(kind=Kind.pMHC_stability, score=2.0, value=2.0,
                               peptide=p, allele="HLA-A*02:01"),
                ))
                for p in peptides
            ]

    class _For:
        def predict(self, peptides):
            return [
                PeptideResult(preds=(
                    Prediction(kind=Kind.pMHC_presentation, score=0.9, peptide=p),
                    Prediction(kind=Kind.foreignness, score=0.0, peptide=p),
                ))
                for p in peptides
            ]

    wired = TESLAClassifier(
        affinity_predictor=_Aff(),
        stability_predictor=_Stab(),
        foreignness_predictor=_For(),
    )
    with caplog.at_level(logging.WARNING, logger="mhctools.tesla"):
        out = wired.predict(["ATRYNYTSEK"], reference_peptides=["ATRYNYTSEV"], abundances=[50.0])
    assert len(out[0].preds) == 1
    assert out[0].preds[0].allele == "HLA-A*02:01"
    assert "dropped non-overlapping allele" in caplog.text


def test_neoag_gbm_scalar_variant_positions():
    predictor = NeoAgGBM()
    r1 = predictor.predict(["YEHNNKLVT"], reference_peptides=["YEHNNELVT"], variant_positions=6)
    r2 = predictor.predict([("YEHNNKLVT", "YEHNNELVT")], variant_positions=6)
    assert r1[0].immunogenicity.score == pytest.approx(r2[0].immunogenicity.score)
    with pytest.raises(ValueError, match="variant_positions"):
        predictor.predict(["YEHNNKLVT"], reference_peptides=["YEHNNELVT"], variant_positions=True)


def test_repitope_table_validation_blank_env_mode_version_and_r_template(tmp_path, monkeypatch):
    dup_csv = tmp_path / "dup.csv"
    dup_csv.write_text("Peptide,ImmunogenicityScore\nGILGFVFTL,0.9\nGILGFVFTL,0.5\n")
    with pytest.raises(ValueError, match="duplicate peptide"):
        load_repitope_score_table(dup_csv)

    nan_csv = tmp_path / "nan.csv"
    nan_csv.write_text("Peptide,ImmunogenicityScore\nGILGFVFTL,\n")
    with pytest.raises(ValueError, match="missing ImmunogenicityScore"):
        load_repitope_score_table(nan_csv)

    # Blank REPITOPE_SCORE_TABLE="" does not force table mode
    data_dir = tmp_path / "data"
    data_dir.mkdir()
    (data_dir / "FragmentLibrary_TCRSet_Public_RepitopeV3.fst").write_bytes(b"a")
    (data_dir / "FeatureDF_MHCI_Weighted.10000_RepitopeV3.fst").write_bytes(b"b")
    monkeypatch.setenv("REPITOPE_SCORE_TABLE", "")
    monkeypatch.setenv("REPITOPE_DATA_DIR", str(data_dir))
    monkeypatch.delenv("REPITOPE_RSCRIPT", raising=False)
    pred = Repitope()
    assert pred.backend == "docker"

    # Effective mode stamped into predictor_version when overridden in predict()
    monkeypatch.setattr(
        pred,
        "_run_docker_backend",
        lambda peps, mode: pd.DataFrame({
            "Peptide": peps,
            "ImmunogenicityScore": [0.8] * len(peps),
            "ScoringPath": [mode] * len(peps),
        }),
    )
    res = pred.predict(["GILGFVFTL"], mode="predict")
    assert "mode=predict" in res[0].immunogenicity.predictor_version
    assert "mode=auto" in pred.predictor_version

    # Local R script trains models via single shared helper (#906)
    assert _LOCAL_RSCRIPT_TEMPLATE.count("Immunogenicity_TrainModels(") == 1


def test_tlimmuno2_upfront_allele_and_residue_validation(tmp_path):
    home = Path(populate_snapshot(tmp_path, "tlimmuno2"))

    # Empty stub: rejects invalid and class-I alleles in __init__ with UnsupportedAllele
    with pytest.raises(UnsupportedAllele):
        TLimmuno2(alleles=["BOGUS_ALLELE"], tlimmuno2_home=str(home))
    with pytest.raises(UnsupportedAllele):
        TLimmuno2(alleles=["HLA-A*02:01"], tlimmuno2_home=str(home))

    # Populated pseudosequence file: preserves raw spellings & rejects unknown alleles upfront
    pseudo = home / "Python" / "data" / "pseudosequence.2016.all.X.dat"
    pseudo.write_text("DRB1_0803\tQEFFIASGAA\nCUSTOM_RAW_II\tQEFFIASGAA\n")
    with pytest.raises(UnsupportedAllele):
        TLimmuno2(alleles=["DRB1_9999"], tlimmuno2_home=str(home))

    predictor = TLimmuno2(alleles=["CUSTOM_RAW_II"], tlimmuno2_home=str(home))
    assert predictor._raw_alleles["CUSTOM_RAW_II"] == "CUSTOM_RAW_II"

    # Non-canonical residues fail upfront before subprocess
    with pytest.raises(UnsupportedResidueError) as exc_info:
        predictor.predict(["FHTMWHVTRGAVLMX"])
    assert exc_info.value.input_indices == (0,)


def test_peptiverse_plifepred2_and_cpp_record_qc_and_dedup(tmp_path, monkeypatch):
    # PeptiVerse max_peptide_length <= 0 or bool rejected
    pv_home = tmp_path / "pv"
    (pv_home / _MODEL_DIRECTORY).mkdir(parents=True)
    for name in ("best_model.pt", "best_params.json", "mapie_calibration.joblib"):
        (pv_home / _MODEL_DIRECTORY / name).write_text("fake")
    (pv_home / "esm2_t33_650M_UR50D").mkdir()
    for name in ("config.json", "tokenizer_config.json", "special_tokens_map.json",
                 "vocab.txt", "model.safetensors"):
        (pv_home / "esm2_t33_650M_UR50D" / name).write_text("fake")
    (pv_home / "inference.py").write_text("")

    for bad_len in (0, -5, False, True):
        with pytest.raises(ValueError, match="max_peptide_length"):
            PeptiVerse(
                peptiverse_home=str(pv_home),
                max_peptide_length=bad_len,
                allow_unverified_assets=True,
            )

    # PeptiVerse on_unsupported='record' captures UnsupportedResidueError, aligns last_qc 1:1, dedups
    pv_seen = []
    pv = PeptiVerse(
        peptiverse_home=str(pv_home),
        peptiverse_python=sys.executable,
        allow_unverified_assets=True,
    )

    def fake_pv_sidecar(peptide_list):
        pv_seen.append(list(peptide_list))
        return pd.DataFrame({
            "__mhctools_id": range(len(peptide_list)),
            "peptide": peptide_list,
            "hours": [2.5] * len(peptide_list),
            "emb_tag": ["wt"] * len(peptide_list),
            "uncertainty": [""] * len(peptide_list),
            "uncertainty_type": [""] * len(peptide_list),
        })

    monkeypatch.setattr(pv, "_run_sidecar", fake_pv_sidecar)
    pv_res = pv.predict(["SIINFEKL", "SIINFEKLB", "SIINFEKL"], on_unsupported="record")
    assert pv_seen == [["SIINFEKL"]]
    assert [r.preds[0].measurement_context.status for r in pv_res] == [
        "available", "unsupported", "available"]
    assert pv_res[1].preds[0].score is None
    assert pv.last_qc["input_index"].tolist() == [0, 1, 2]
    assert pv.last_qc["__mhctools_id"].tolist() == [0, 1, 2]
    assert pv.last_qc["status"].tolist() == ["available", "unsupported", "available"]

    # PlifePred2 on_unsupported='record' captures UnsupportedResidueError, aligns last_qc 1:1, dedups
    pl_home = tmp_path / "plifepred2"
    (pl_home / "models").mkdir(parents=True)
    (pl_home / "models" / "Sequence_model.sav").write_text("")
    (pl_home / "models" / "sequence_features.tsv").write_text("QSO1_SC_A\n")
    pf_home = pl_home / "comp"
    (pf_home / "Data").mkdir(parents=True)
    (pf_home / "pfeature_comp.py").write_text("")
    for name in ("Schneider-Wrede.csv", "Grantham.csv", "PhysicoChemical.csv",
                 "aaind.txt", "aaindex.csv", "AAIndexNames.csv", "data",
                 "aa_attr_group.csv"):
        (pf_home / "Data" / name).write_text("")

    pl_seen = []

    def fake_pl_sidecar(**kwargs):
        args = kwargs["args"]
        in_df = pd.read_csv(args[args.index("--input") + 1])
        pl_seen.append(in_df["peptide"].tolist())
        in_df["log10_seconds"] = 3.2
        in_df.to_csv(args[args.index("--output") + 1], index=False)

    monkeypatch.setattr(plifepred2, "run_python_sidecar", fake_pl_sidecar)
    pl = PlifePred2(plifepred2_home=str(pl_home), allow_unverified_assets=True)
    pl_res = pl.predict(
        ["SIINFEKLGGALQAKKY", "SIINFEKLGGALQAKKB", "SIINFEKLGGALQAKKY"],
        on_unsupported="record",
    )
    assert pl_seen == [["SIINFEKLGGALQAKKY"]]
    assert [r.preds[0].measurement_context.status for r in pl_res] == [
        "available", "unsupported", "available"]
    assert pl.last_qc["input_index"].tolist() == [0, 1, 2]
    assert pl.last_qc["__mhctools_id"].tolist() == [0, 1, 2]
    assert pl.last_qc["status"].tolist() == ["available", "unsupported", "available"]

    # PeptiVerseCPP on_unsupported='record' captures UnsupportedResidueError and dedups
    cpp_home = tmp_path / "cpp"
    (cpp_home / "training_classifiers/permeability_penetrance/svm_gpu_wt").mkdir(parents=True)
    (cpp_home / "training_classifiers/permeability_penetrance/svm_gpu_wt/best_model.joblib").write_text("x")
    (cpp_home / "best_models.txt").write_text("x")
    (cpp_home / "inference.py").write_text("")
    (cpp_home / "esm2_t33_650M_UR50D").mkdir()
    for name in ("config.json", "tokenizer_config.json", "special_tokens_map.json",
                 "vocab.txt", "model.safetensors"):
        (cpp_home / "esm2_t33_650M_UR50D" / name).write_text("fake")
    cpp_seen = []
    cpp = PeptiVerseCPP(
        peptiverse_home=str(cpp_home),
        peptiverse_python=sys.executable,
        allow_unverified_assets=True,
    )

    def fake_cpp_sidecar(seqs):
        cpp_seen.append(list(seqs))
        return pd.DataFrame({
            "__mhctools_id": range(len(seqs)),
            "peptide": seqs,
            "score": [0.8] * len(seqs),
            "label": [1] * len(seqs),
            "threshold": [0.5493] * len(seqs),
            "emb_tag": ["wt"] * len(seqs),
            "uncertainty_type": [""] * len(seqs),
            "predictive_entropy_nats": [None] * len(seqs),
        })

    monkeypatch.setattr(cpp, "_run_sidecar", fake_cpp_sidecar)
    cpp_res = cpp.predict(["SIINFEKL", "SIINFEKLB", "SIINFEKL"], on_unsupported="record")
    assert cpp_seen == [["SIINFEKL"]]
    assert [r.preds[0].measurement_context.status for r in cpp_res] == [
        "available", "unsupported", "available"]
    assert cpp.last_qc["input_index"].tolist() == [0, 1, 2]

    # Batched sidecar helper returns False cleanly for stub embedders
    class _StubEmbedder:
        pass

    assert _precompute_batched_wt_embeddings(_StubEmbedder(), ["SIINFEKL"]) is False


# ---------------------------------------------------------------------------
# #900 & #906: _tflite_numpy, _tf_checkpoint, DeepImmuno
# ---------------------------------------------------------------------------


def test_tflite_numpy_resize_duplicate_reduce_axes_and_constant_output():
    # 1. Static batch dimension resized via resize_tensor_input + duplicate REDUCE_MAX axes
    t_in = _tflite_numpy._TensorDef(
        index=0, name="x", shape=(1, 3, 2), shape_signature=(1, 3, 2),
        dtype=np.dtype("float32"), buffer_index=0, constant=None)
    t_axes = _tflite_numpy._TensorDef(
        index=1, name="axes", shape=(2,), shape_signature=(2,),
        dtype=np.dtype("int32"), buffer_index=1,
        constant=np.array([1, 1], dtype=np.int32))
    t_out = _tflite_numpy._TensorDef(
        index=2, name="y", shape=(1, 2), shape_signature=(1, 2),
        dtype=np.dtype("float32"), buffer_index=0, constant=None)
    op = _tflite_numpy._OpDef(
        opcode=_tflite_numpy._OP_REDUCE_MAX,
        op_name="REDUCE_MAX",
        inputs=(0, 1),
        outputs=(2,),
        options={"keep_dims": False},
    )
    graph = _tflite_numpy._SubGraphDef(
        name="main",
        tensors=(t_in, t_axes, t_out),
        inputs=(0,),
        outputs=(2,),
        operators=(op,),
    )
    interp = _tflite_numpy.NumpyTFLiteInterpreter.__new__(
        _tflite_numpy.NumpyTFLiteInterpreter)
    interp._graph = graph
    interp._input_set = frozenset(graph.inputs)
    interp._resized_shapes = {}
    interp._output_shapes = {}
    interp._state = {}
    interp._allocated = False

    interp.resize_tensor_input(0, (4, 3, 2))
    interp.allocate_tensors()
    assert tuple(interp.get_output_details()[0]["shape"]) == (4, 2)
    x = np.arange(24, dtype=np.float32).reshape(4, 3, 2)
    interp.set_tensor(0, x)
    interp.invoke()
    y = interp.get_tensor(2)
    assert y.shape == (4, 2)
    np.testing.assert_allclose(y, x.max(axis=1))

    # 2. Constant output tensor resolves cleanly instead of raising KeyError
    const_out = _tflite_numpy._TensorDef(
        index=0, name="c", shape=(2,), shape_signature=(2,),
        dtype=np.dtype("float32"), buffer_index=1,
        constant=np.array([3.5, 7.5], dtype=np.float32))
    const_graph = _tflite_numpy._SubGraphDef(
        name="const", tensors=(const_out,), inputs=(), outputs=(0,), operators=())
    const_interp = _tflite_numpy.NumpyTFLiteInterpreter.__new__(
        _tflite_numpy.NumpyTFLiteInterpreter)
    const_interp._graph = const_graph
    const_interp._input_set = frozenset()
    const_interp._resized_shapes = {}
    const_interp._output_shapes = {}
    const_interp._state = {}
    const_interp._allocated = False
    out = const_interp.run({})
    np.testing.assert_allclose(out[0], [3.5, 7.5])


def test_tf_checkpoint_protobuf_bounds_and_underscore_tensor_names(tmp_path):
    # Wire types 1 (64-bit), 2 (length-delimited), 5 (32-bit) must raise on truncation
    with pytest.raises(ValueError, match="64-bit"):
        _tf_checkpoint._skip_protobuf_field(b"\x01\x02", 0, 1)
    with pytest.raises(ValueError, match="length-delimited"):
        _tf_checkpoint._skip_protobuf_field(b"\x0a\x01\x02", 0, 2)
    with pytest.raises(ValueError, match="32-bit"):
        _tf_checkpoint._skip_protobuf_field(b"\x01\x02", 0, 5)

    # Build a minimal valid LevelDB SSTable TF v2 checkpoint with a "_"-prefixed float32 tensor
    def _varint(n: int) -> bytes:
        out = bytearray()
        while True:
            b = n & 0x7F
            n >>= 7
            if n:
                out.append(b | 0x80)
            else:
                out.append(b)
                return bytes(out)

    def _entry(key: bytes, val: bytes) -> bytes:
        return _varint(0) + _varint(len(key)) + _varint(len(val)) + key + val

    def _block(entries: list[tuple[bytes, bytes]]) -> bytes:
        body = b"".join(_entry(k, v) for k, v in entries)
        # 1 restart point at offset 0 + num_restarts=1
        body += struct.pack("<II", 0, 1)
        # compression=0 (uncompressed) + 4-byte crc placeholder (ignored by reader)
        return body + b"\x00" + b"\x00\x00\x00\x00"

    tensor_val = np.array([1.25, -2.5], dtype=np.dtype("<f4"))
    payload = tensor_val.tobytes()
    # BundleEntryProto: field 1 dtype=1 (DT_FLOAT), field 2 shape=[2], field 3 shard=0,
    # field 4 offset=0, field 5 size=len(payload)
    dim_msg = b"\x08" + _varint(2)
    shape_msg = b"\x12" + _varint(len(dim_msg)) + dim_msg
    bundle_entry = (
        b"\x08\x01"
        + b"\x12" + _varint(len(shape_msg)) + shape_msg
        + b"\x18\x00"
        + b"\x20\x00"
        + b"\x28" + _varint(len(payload))
    )
    bundle_header = b"\x08\x01"  # num_shards = 1

    data_block = _block([(b"", bundle_header), (b"_custom_weight", bundle_entry)])
    data_size = len(data_block) - 5
    handle = _varint(0) + _varint(data_size)
    index_block = _block([(b"z", handle)])
    index_offset = len(data_block)
    index_size = len(index_block) - 5
    footer_handles = _varint(0) + _varint(0) + _varint(index_offset) + _varint(index_size)
    footer = footer_handles.ljust(40, b"\x00") + struct.pack("<Q", _tf_checkpoint._LEVELDB_TABLE_MAGIC)

    prefix = tmp_path / "ckpt"
    (tmp_path / "ckpt.index").write_bytes(data_block + index_block + footer)
    (tmp_path / "ckpt.data-00000-of-00001").write_bytes(payload)

    loaded = _tf_checkpoint.load_tf_checkpoint(prefix, keys=("_custom_weight",))
    np.testing.assert_allclose(loaded["_custom_weight"], tensor_val)


def test_deepimmuno_vectorized_conv2d_and_factored_predict_grid():
    rng = np.random.default_rng(7)
    x = rng.normal(size=(5, 10, 12, 3)).astype(np.float32)
    kernel = rng.normal(size=(2, 12, 3, 4)).astype(np.float32)
    bias = rng.normal(size=(4,)).astype(np.float32)

    fast = _conv2d_valid(x, kernel, bias)
    # Reference loop
    batch, h_in, w_in, _ = x.shape
    kh, kw, _, c_out = kernel.shape
    ref = np.empty((batch, h_in - kh + 1, w_in - kw + 1, c_out), dtype=np.float32)
    for i in range(h_in - kh + 1):
        for j in range(w_in - kw + 1):
            ref[:, i, j, :] = np.tensordot(
                x[:, i : i + kh, j : j + kw, :], kernel, axes=([1, 2, 3], [0, 1, 2])
            ) + bias
    np.testing.assert_allclose(fast, ref, atol=1e-5, rtol=1e-5)

    # Verify _DeepImmunoNativeModel.predict_grid factored Dense #1 matches single-pair path
    after_pca = rng.normal(size=(len(_AMINO_ALPHABET), 12)).astype(np.float32) * 0.1
    hla_pseudo = {
        "HLA-A*0201": "A" * _PSEUDOSEQUENCE_LENGTH,
        "HLA-B*0702": "G" * _PSEUDOSEQUENCE_LENGTH,
    }
    weights = {
        key: (
            np.ones(shape, dtype=np.float32)
            if "moving_variance" in key
            else rng.normal(size=shape).astype(np.float32) * 0.1
        )
        for key, shape in _REQUIRED_TENSOR_SHAPES.items()
    }
    model = _DeepImmunoNativeModel(after_pca, hla_pseudo, weights)
    scores = model.predict_grid(
        ["GILGFVFTL", "NLVPMVATV", "GILGFVFTL"],
        ["HLA-A*0201", "HLA-B*0702"],
    )
    assert len(scores) == 6
    # Duplicate peptide (rows 0 and 2) yields identical scores
    assert scores[0] == pytest.approx(scores[4], abs=1e-6)
    assert scores[1] == pytest.approx(scores[5], abs=1e-6)
    # Cross-check against direct single-pair call
    single = model.predict_grid(["NLVPMVATV"], ["HLA-B*0702"])
    assert scores[3] == pytest.approx(single[0], abs=1e-6)
