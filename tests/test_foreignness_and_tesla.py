"""Tests for local BLOSUM62 alignment, IEDBForeignness, NeoantigenFitness, SelfDissimilarity, and TESLA."""

import gzip
import math

import numpy as np
import pandas as pd
import pytest

from mhctools import (
    IEDBForeignness,
    Kind,
    NeoantigenFitness,
    PeptideResult,
    Prediction,
    ProteomeSeedIndex,
    SelfDissimilarity,
    TESLAClassifier,
    UnsupportedResidueError,
    antigen_garnish_classify,
    boltzmann_dissimilarity,
    boltzmann_recognition_potential,
    differential_agretopicity_index,
    load_reference_sequences,
    luksza_amplitude,
    neoantigen_fitness,
    smith_waterman_score,
    smith_waterman_scores,
    tesla_agretopicity,
    tesla_is_presented,
    tesla_is_recognized,
    tesla_score,
)


class _StubPredictor:
    """Minimal mhctools-like predictor emitting PeptideResult values."""

    def __init__(self, values, kind):
        self._values = dict(values)
        self._kind = kind

    def predict(self, peptides):
        out = []
        for pep in peptides:
            val = self._values[pep]
            out.append(PeptideResult(preds=(Prediction(
                kind=self._kind,
                score=val,
                value=val,
                peptide=pep,
                allele="HLA-A*02:01",
                predictor_name="stub",
            ),)))
        return out


# ---------------------------------------------------------------------------
# Smith-Waterman BLOSUM62 & Boltzmann partition functions
# ---------------------------------------------------------------------------


def test_smith_waterman_exact_match_and_gap_conventions():
    # Exact self-alignment of GILGFVFTL:
    # G(6)+I(4)+L(4)+G(6)+F(6)+V(4)+F(6)+T(5)+L(4) = 45
    assert smith_waterman_score("GILGFVFTL", "GILGFVFTL") == 45
    assert smith_waterman_score("GILGFVFTL", "GILGFVFTL", gap_convention="biostrings") == 45

    # Single-residue insertion gap: WW-WW vs WWWWW
    # 4*W(11) = 44; pairwise2 gap of length 1 costs -11 -> 33;
    # biostrings gap of length 1 costs -11 + (-1) = -12 -> 32.
    assert smith_waterman_score("WWWW", "WWXWW", gap_convention="pairwise2") == 33
    assert smith_waterman_score("WWWW", "WWXWW", gap_convention="biostrings") == 32

    # Two-residue insertion gap: WW--WW vs WWXXWW -> pairwise2: 44 - 12 = 32, biostrings: 44 - 13 = 31
    assert smith_waterman_score("WWWW", "WWXXWW", gap_convention="pairwise2") == 32
    assert smith_waterman_score("WWWW", "WWXXWW", gap_convention="biostrings") == 31

    with pytest.raises(ValueError, match="gap_convention"):
        smith_waterman_score("GILGFVFTL", "GILGFVFTL", gap_convention="invalid")


def test_smith_waterman_length_bucketed_batch_matches_scalar():
    query = "IVLQLSFCK"
    refs = [
        "IVLQLSFCK",
        "GILGFVFTL",
        "AAAAIVLQLSFCKAAAA",
        "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVVH",
        "NLVPMVATV",
    ]
    batch = smith_waterman_scores(query, refs)
    scalar = [smith_waterman_score(query, r) for r in refs]
    assert batch.tolist() == scalar


def test_boltzmann_functions_preserve_precision_and_avoid_overflow():
    # Exact empty-set limits
    assert boltzmann_recognition_potential([]) == 0.0
    assert boltzmann_dissimilarity([]) == 1.0

    # At midpoint s == a with 1 hit: S = exp(0) = 1 -> R = 0.5, dissimilarity = 0.5
    assert boltzmann_recognition_potential([26.0], k=4.86936, a=26.0) == pytest.approx(0.5)
    assert boltzmann_dissimilarity([32.0], k=4.86936, a=32.0) == pytest.approx(0.5)

    # Very large score (1000) must not overflow exp()
    assert boltzmann_recognition_potential([1000.0]) == 1.0
    assert boltzmann_dissimilarity([1000.0]) == 0.0

    # Small dissimilarity (~1e-13 as seen in Antigen.Garnish Fig 3) retains full precision
    # Score 38 vs a=32: log_s = 4.86936 * 6 = 29.21616 -> 1 / (1 + exp(29.21616)) ~= 2.049e-13
    expected_diss = 1.0 / (1.0 + math.exp(4.86936 * 6.0))
    actual_diss = boltzmann_dissimilarity([38.0], k=4.86936, a=32.0)
    assert actual_diss == pytest.approx(expected_diss, rel=1e-12)


# ---------------------------------------------------------------------------
# IEDBForeignness & NeoantigenFitness (#686)
# ---------------------------------------------------------------------------


def test_iedb_foreignness_and_reference_loading(tmp_path, monkeypatch):
    # Curated IEDB-like positive epitopes including exact match and homologs
    epitopes = [
        "GILGFVFTL",  # Flu M1 (exact)
        "NLVPMVATV",  # CMV pp65
        "ELAGIGILTV",  # MART-1
        "IVLQLSYCK",  # close homolog of Rizvi IVLQLSFCK (1 mismatch F->Y, score 44-? > 26)
    ]
    fasta_path = tmp_path / "iedb.fasta"
    fasta_path.write_text(
        "".join(f">ep{i}\n{seq}\n" for i, seq in enumerate(epitopes)),
        encoding="utf-8",
    )
    gz_path = tmp_path / "iedb.fasta.gz"
    with gzip.open(gz_path, "wt", encoding="utf-8") as handle:
        handle.write(fasta_path.read_text(encoding="utf-8"))

    seqs_plain, sha_plain = load_reference_sequences(fasta_path)
    seqs_gz, sha_gz = load_reference_sequences(gz_path)
    assert seqs_plain == tuple(epitopes) == seqs_gz
    assert sha_plain == sha_gz

    with pytest.raises(ValueError, match="SHA256 mismatch"):
        load_reference_sequences(fasta_path, expected_sha256="0" * 64)

    predictor = IEDBForeignness(reference_fasta=fasta_path, expected_sha256=sha_plain)
    assert predictor.kind_support() == {
        Kind.foreignness: {"mhc_dependence": "none", "mhc_class": "none"},
    }
    assert sha_plain[:12] in predictor.predictor_version

    results = predictor.predict(["GILGFVFTL", "IVLQLSFCK", "DDDDDDDDD", "GILGFVFTL"])
    assert len(results) == 4
    # Exact Flu M1 match saturates near 1.0
    assert results[0].foreignness.score > 0.999999
    # Close homolog IVLQLSFCK -> high R(s)
    assert results[1].foreignness.score > 0.99
    # Unrelated poly-D peptide -> near 0
    assert results[2].foreignness.score < 1e-10
    # Duplicate preserves order and value
    assert results[3].foreignness.score == results[0].foreignness.score
    assert results[0].foreignness.measurement_context.score_semantics == "iedb-pathogen-homology-R"

    # Environment variable fallback works cleanly
    monkeypatch.setenv("MHCTOOLS_IEDB_EPITOPES_FASTA", str(fasta_path))
    env_pred = IEDBForeignness()
    assert env_pred.score_peptide("GILGFVFTL") == results[0].foreignness.score

    # Missing reference fails early and loudly
    monkeypatch.setenv("MHCTOOLS_DATA_DIR", str(tmp_path / "empty-cache"))
    monkeypatch.delenv("MHCTOOLS_IEDB_EPITOPES_FASTA", raising=False)
    with pytest.raises(ValueError, match="MHCTOOLS_IEDB_EPITOPES_FASTA"):
        IEDBForeignness()


def test_iedb_foreignness_validation_and_empty():
    predictor = IEDBForeignness(reference_peptides=["GILGFVFTL"])
    assert predictor.predict([]) == []
    with pytest.raises(ValueError, match="length 8-11"):
        predictor.predict(["GILGFVF"])
    with pytest.raises(UnsupportedResidueError):
        predictor.predict(["GILGFXFTL"])


def test_luksza_amplitude_and_neoantigen_fitness_match_rizvi():
    # Formula check: A = (BA_WT / BA_mut) * (1 / (1 + 0.0003 * BA_WT))
    wt, mut = 500.0, 25.0
    expected_amp = (500.0 / 25.0) * (1.0 / (1.0 + 0.0003 * 500.0))
    assert luksza_amplitude(wt, mut) == pytest.approx(expected_amp)
    assert luksza_amplitude(wt, mut, correction_factor=0.0) == pytest.approx(20.0)

    # Rizvi cohort row 4: ALWFRKLCF (A = 1.65461629274, R = 4.52679959335e-07 -> A*R = 7.49011636113e-07)
    # Using uncorrected ratio wt/mut = 1.65461629274 with correction_factor=0.0:
    res = neoantigen_fitness(
        wt_affinity=165.461629274,
        mut_affinity=100.0,
        foreignness=4.52679959335e-07,
        correction_factor=0.0,
    )
    assert res.recognition_potential == pytest.approx(7.49011636113e-07, rel=1e-10)
    assert res.fitness == pytest.approx(-7.49011636113e-07, rel=1e-10)

    # End-to-end NeoantigenFitness composition
    aff = _StubPredictor({"IVLQLSFCK": 20.0, "IVLQLSYCK": 400.0}, Kind.pMHC_affinity)
    for_pred = IEDBForeignness(reference_peptides=["IVLQLSFCK"])
    scorer = NeoantigenFitness(affinity_predictor=aff, foreignness_predictor=for_pred)
    pair_scores = scorer.score_pairs(["IVLQLSFCK"], ["IVLQLSYCK"])
    assert len(pair_scores) == 1
    assert pair_scores[0].amplitude == pytest.approx(luksza_amplitude(400.0, 20.0))
    assert pair_scores[0].foreignness > 0.999999
    assert pair_scores[0].recognition_potential == pytest.approx(
        pair_scores[0].amplitude * pair_scores[0].foreignness)
    assert pair_scores[0].fitness == pytest.approx(-pair_scores[0].recognition_potential)


# ---------------------------------------------------------------------------
# SelfDissimilarity & Antigen.Garnish (#687)
# ---------------------------------------------------------------------------


def test_self_dissimilarity_exact_and_seed_indexed_modes():
    # Self proteome containing a protein with exact match to ALNDSIISV
    # and a distant background; verify exact vs seed-indexed agreement.
    proteins = [
        "MKTAYIAKQRQISFVKSHFSRQALNDSIISVLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQ",
        "MEEPQSDPSVEPPLSQETFSDLWKLLPENNVLSPLPSQAMDDLMLSPDDIEQWFTEDPGPDEAPR",
    ]
    exact_pred = SelfDissimilarity(reference_proteome=proteins)
    # Exact self-match peptide has near-zero dissimilarity
    self_score = exact_pred.score_peptide("ALNDSIISV")
    assert self_score < 1e-6

    # Novel unrelated peptide has dissimilarity close to 1.0
    novel_score = exact_pred.score_peptide("WWWWWWWWWW")
    assert novel_score > 0.999

    # Force seed-indexed path (exact_residue_cutoff=1) and confirm it finds the exact hit
    seeded_index = ProteomeSeedIndex(proteins, seed_threshold=11, exact_residue_cutoff=1)
    seeded_scores = seeded_index.score_query("ALNDSIISV", gap_convention="biostrings")
    assert int(np.max(seeded_scores)) == smith_waterman_score(
        "ALNDSIISV", "ALNDSIISV", gap_convention="biostrings")
    assert boltzmann_dissimilarity(seeded_scores) == pytest.approx(self_score, rel=1e-6)

    # Check PeptideResult semantics & provenance
    res = exact_pred.predict(["ALNDSIISV", "WWWWWWWWWW"])
    assert res[0].foreignness.score == pytest.approx(self_score)
    assert res[0].foreignness.measurement_context.score_semantics == "self-proteome-alignment-dissimilarity"
    assert exact_pred.reference_sha256[:12] in res[0].foreignness.predictor_version


def test_antigen_garnish_dai_and_classification():
    # DAI = BA_WT / BA_mut (reciprocal of TESLA agretopicity)
    assert differential_agretopicity_index(1000.0, 20.0) == pytest.approx(50.0)
    assert differential_agretopicity_index(1000.0, 20.0) == pytest.approx(
        1.0 / tesla_agretopicity(20.0, 1000.0))

    # Passes all 4 strict thresholds: aff < 34, dai > 10, diss > 0, foreignness > 1e-15
    assert antigen_garnish_classify(
        affinity=15.0, dai=25.0, dissimilarity=1e-5, foreignness=1e-4) is True

    # Strict boundary checks fail on equality
    assert antigen_garnish_classify(34.0, 25.0, 1e-5, 1e-4) is False
    assert antigen_garnish_classify(15.0, 10.0, 1e-5, 1e-4) is False
    assert antigen_garnish_classify(15.0, 25.0, 0.0, 1e-4) is False
    assert antigen_garnish_classify(15.0, 25.0, 1e-5, 1e-15) is False
    assert antigen_garnish_classify(15.0, None, 1e-5, 1e-4) is False

    # Real Antigen.Garnish Fig 3 row (ALNDSIISV): aff=6.87, DAI=162.24, diss=5.79e-10, iedb_score=0 -> False
    assert antigen_garnish_classify(
        affinity=6.873166, dai=162.237136, dissimilarity=5.793011e-10, foreignness=0.0) is False


# ---------------------------------------------------------------------------
# TESLA rule-based classifier (#688)
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    "peptide,aff,stab,tpm,agr,foreignness,exp_pres,exp_rec,exp_imm",
    [
        # Real Wells et al. 2020 TESLA3 validated positive via foreignness (> 1e-16)
        ("ALDHMFMYFL", 32.4, 5.06, 50.383842, 0.586220, 6.15e-13, True, True, True),
        # Real TESLA3 validated positive via foreignness
        ("ALPPTVYEV", 6.8, 11.82, 83.895846, 0.162908, 0.00761977, True, True, True),
        # Real TESLA3 validated positive via agretopicity (< 0.1) despite foreignness=0
        ("ATRYNYTSEK", 16.7, 1.89, 36.627726, 0.002437, 0.0, True, True, True),
        # Real TESLA3 negative: fails abundance (0.527 <= 33) and recognition
        ("AELLAKQLY", 28.9, 3.16, 0.527043, 0.411730, 0.0, False, False, False),
        # Real TESLA3 negative: fails abundance (17.08 <= 33) and recognition
        ("ALHEEVVCV", 21.2, 10.6, 17.08233, 1.888743, 0.0, False, False, False),
    ],
)
def test_tesla_matches_wells2020_reference_examples(
        peptide, aff, stab, tpm, agr, foreignness, exp_pres, exp_rec, exp_imm):
    res = tesla_score(
        affinity=aff,
        stability=stab,
        abundance=tpm,
        agretopicity=agr,
        foreignness=foreignness,
    )
    assert res.presented is exp_pres
    assert res.recognized is exp_rec
    assert res.immunogenic is exp_imm


def test_tesla_strict_boundaries_dataframe_and_predictor_composition():
    # Exact boundary equality must be False (strict inequalities)
    assert tesla_is_presented(34.0, 5.0, 50.0) is False
    assert tesla_is_presented(10.0, 1.4, 50.0) is False
    assert tesla_is_presented(10.0, 5.0, 33.0) is False
    assert tesla_is_presented(33.99, 1.41, 33.01) is True

    assert tesla_is_recognized(agretopicity=0.1, foreignness=1e-16) is False
    assert tesla_is_recognized(agretopicity=0.099, foreignness=0.0) is True
    assert tesla_is_recognized(agretopicity=0.5, foreignness=1.1e-16) is True
    assert tesla_is_recognized(agretopicity=None, foreignness=1e-12) is True

    with pytest.raises(ValueError, match="At least one of agretopicity or foreignness"):
        tesla_is_recognized(None, None)

    classifier = TESLAClassifier()
    frame = pd.DataFrame({
        "peptide": ["ALDHMFMYFL", "AELLAKQLY"],
        "affinity": [32.4, 28.9],
        "stability": [5.06, 3.16],
        "abundance": [50.38, 0.53],
        "agretopicity": [0.586, 0.412],
        "foreignness": [6.15e-13, 0.0],
    })
    scored = classifier.score_dataframe(frame)
    assert scored["tesla_presented"].tolist() == [True, False]
    assert scored["tesla_recognized"].tolist() == [True, False]
    assert scored["tesla_immunogenic"].tolist() == [True, False]

    # End-to-end predictor composition
    aff = _StubPredictor(
        {"ATRYNYTSEK": 16.7, "ATRYNYTSEV": 6850.0, "AELLAKQLY": 28.9, "AELLAKQLF": 70.0},
        Kind.pMHC_affinity,
    )
    stab = _StubPredictor({"ATRYNYTSEK": 1.89, "AELLAKQLY": 3.16}, Kind.pMHC_stability)
    for_pred = IEDBForeignness(reference_peptides=["GILGFVFTL"])
    wired = TESLAClassifier(
        affinity_predictor=aff,
        stability_predictor=stab,
        foreignness_predictor=for_pred,
    )
    results = wired.predict_pairs(
        mut_peptides=["ATRYNYTSEK", "AELLAKQLY"],
        ref_peptides=["ATRYNYTSEV", "AELLAKQLF"],
        abundances=[36.63, 0.53],
    )
    assert [r.immunogenicity.score for r in results] == [1.0, 0.0]
    assert [r.immunogenicity.measurement_context.class_label for r in results] == [
        "immunogenic", "non_immunogenic"]

    with pytest.raises(ValueError, match="abundances"):
        wired.predict_pairs(["ATRYNYTSEK"], ["ATRYNYTSEV"], [True])  # type: ignore[list-item]
    with pytest.raises(ValueError, match="abundances"):
        wired.predict_pairs(["ATRYNYTSEK"], ["ATRYNYTSEV"], [-5.0])


def test_proteome_seed_index_handles_repeated_query_3mers():
    # Query has repeated 3-mer "WWW" at q_pos=0 and q_pos=6.
    # Protein contains the full alignment only ending with "WWW" (no leading "WWW"),
    # preceded by 10 unrelated residues. If q_pos=6 were skipped as a duplicate seed,
    # the window anchored at q_pos=0 would truncate the prefix "WWWHHH".
    query = "WWWHHHWWW"
    # High-scoring suffix match "YYYHHHWWW" where only "WWW" at q_pos=6 hits seed_threshold=20
    protein = "AAAAAAAAAAYYYHHHWWWAAAAAAAAAA"
    exact_score = smith_waterman_score(query, protein, gap_convention="biostrings")
    index = ProteomeSeedIndex([protein], seed_threshold=20, window_pad=1, exact_residue_cutoff=1)
    seeded_scores = index.score_query(query, gap_convention="biostrings")
    assert int(np.max(seeded_scores)) == exact_score


def test_local_alignment_and_boltzmann_reject_invalid_parameters():
    with pytest.raises(ValueError, match="gap_open"):
        smith_waterman_score("GILGFVFTL", "GILGFVFTL", gap_open=11)
    with pytest.raises(ValueError, match="gap_extend"):
        smith_waterman_score("GILGFVFTL", "GILGFVFTL", gap_extend=1)
    with pytest.raises(ValueError, match="finite"):
        boltzmann_recognition_potential([26.0, float("nan")])
    with pytest.raises(ValueError, match="finite"):
        boltzmann_dissimilarity([32.0, float("inf")])
    with pytest.raises(ValueError, match="k must be"):
        boltzmann_recognition_potential([26.0], k=0.0)
    with pytest.raises(ValueError, match="a must be"):
        boltzmann_dissimilarity([32.0], a=float("nan"))
