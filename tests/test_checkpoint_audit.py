"""Compact split fixtures exercise exclusions without fetching upstream corpora."""

import csv
import gzip
import hashlib
import json

import pytest

from mhctools import checkpoint_benchmark_path
from mhctools import checkpoint_audit as audit
from mhctools.cli.script import main


DR = "HLA-DRB1*01:01"
CLIP = "PVSKMRMATPLLMQA"


def test_verify_offline_download_damage_and_repair(tmp_path, monkeypatch, capsys):
    source = tmp_path / "upstream.json"
    source.write_bytes(b'{"release":1}')
    spec = {"version": "audit-test",
            "assets": {"audit.json": {"size": source.stat().st_size,
                                       "sha256": hashlib.sha256(source.read_bytes()).hexdigest(),
                                       "url": source.as_uri()}}}
    monkeypatch.setattr(audit, "load_json_resource", lambda filename: spec)
    monkeypatch.setenv("DATACACHE_OFFLINE", "1")
    other = tmp_path / "custom cache"
    with pytest.raises(ValueError, match="--fetch-checkpoints"):
        checkpoint_benchmark_path(other)
    main(["benchmark", "--data-dir", str(other), "--fetch-checkpoints"])
    installed = checkpoint_benchmark_path(other)
    assert json.loads(capsys.readouterr().out)["path"] == str(installed)
    assert installed.is_relative_to(other)
    (installed / "audit.json").write_bytes(b'{"release":0}')
    with pytest.raises(ValueError, match="invalid"):
        checkpoint_benchmark_path(other)
    repaired = checkpoint_benchmark_path(other, download=True)
    assert (repaired / "audit.json").read_bytes() == source.read_bytes()


def test_mhcprime_reuse_screen_is_across_alleles_and_ignores_label(tmp_path):
    rows = {
        "train_data": ["0,AAGIGILTV,A0201,1", "1,KLIDDQDVSI,B0702,0"],
        "test_data": ["0,AAGIGILTV,A0301,0", "1,ERALLPLEL,A0201,1"],
        "test_data_1_99": ["0,ERALLPLEL,A0201,1"],
    }
    for split, content in rows.items():
        with gzip.open(tmp_path / f"ms_{split}.csv.gz", "wt") as stream:
            stream.write(",seq,allele,label\n" + "\n".join(content) + "\n")
    sequences = ["AAGIGILTV", "KLIDDQDVSI", "ERALLPLEL", "SLLMWITQC"]
    study = [{"linear_sequence": p, "mhc_allele_name": "HLA-A*02:01", "qualitative_measure": "Positive",
              "parent_source_antigen_iri": "UNIPROT:P18089", "elution_id": n, "structure_id": n}
             for n, p in enumerate(sequences)]
    background = {s.encode() for s in sequences}
    counts, unseen = audit.mhcprime_split(tmp_path, tmp_path, {"1048681": study}, background)
    assert counts["shared_pairs"] == 0 and counts["shared_peptides"] == 1
    assert counts["extension_matches"] == 1 and counts["novel_positive"] == 1
    assert unseen == [study[-1]] and background == {b"SLLMWITQC"}


def test_class_ii_split_requires_single_allele_and_blocks_validation_windows(tmp_path):
    header = ["peptide", "presented"] + [f"allele{i}" for i in range(1, 15)]
    for name, peptides in {
        "train": ["AAGIGILTV"],
        "valid": ["PVSKMRMAT", "KRFHATISF"],
        "test": [CLIP, "KRFHATISF", "MRMATPLLMQALPMG", "AAGIGILT", "SLLMWITQC"],
    }.items():
        rows = [[p, 1, "DRB1*01:01", "DRB1*03:01" if p == "SLLMWITQC" else "0"] + ["0"] * 12
                for p in peptides]
        audit.write_table(tmp_path / f"{name}_positive.csv", header, rows)
    (tmp_path / "DRA_DPA_DQA_pseudosequence.fasta").write_text(">DRA*01:01:01:01\n")
    (tmp_path / "DRB_DPB_DQB_pseudosequence.fasta").write_text(">DRB1*01:01\n")
    audit.write_table(tmp_path / "strazar_hlaiipred_benchmark.csv", ("peptide", "allele", "presented"),
                      [("MRMATPLLMQALPMG", DR, 1)])
    audit.write_table(tmp_path / "ada_hlaiipred_benchmark.csv", ("VH", "VL"), [("ERALLPLEL", "GVVDGLHTV")])
    counts, blocked, _ = audit.hlaiipred_split(tmp_path, tmp_path)
    assert counts["valid_test"] == counts["shorter_than_nine"] == 1
    assert counts["single_supported"] == 1
    assert {"ERALLPLEL", "SLLMWITQC", "PVSKMRMAT"} <= blocked
    with gzip.open(tmp_path / "hlaiipred-test-rows.csv.gz", "rt") as stream:
        assert list(csv.reader(stream))[1:] == [["3", "1", "1"]]


def test_binding_rejects_conflicting_labels_and_nested_sequences():
    def measured(p, result, i):
        return dict(elution_id=i, linear_sequence=p, mhc_allele_name=DR, qualitative_measure=result,
                    assay_names="qualitative binding|cellular MHC/direct/fluorescence",
                    parent_source_antigen_iri="UNIPROT:P04233")

    rows = [measured(CLIP, "Positive-Low", 1), measured(CLIP, "Negative", 2),
            measured("MRMATPLLMQALPMG", "Positive", 3), measured("KMRMATPLLMQALPM", "Negative", 4)]
    accepted = []
    stats = audit.human_binding(rows, {"LLMQALPMG"}, {"HLA-DRA*01:01", DR}, accepted)
    assert stats["conflicting_rows"] == 2 and stats["shared_window"] == 1
    assert len(accepted) == 1 and accepted[0][1] == "IEDB/4" and accepted[0][5] == "negative"


def test_matched_controls_are_reproducible_and_exclusions_visible():
    cases = [("row2", "ERALLPLEL", "HLA-A*02:01", "A"), ("row1", "AAGIGILTV", "HLA-A*02:01", "A"),
             ("row3", "AAGIGILTV", "HLA-A*02:01", "B")]
    parents = {"A": "AAGIGILTVSLLMWITQCERALLPLEL", "B": "SLLMWITQC"}
    blocked = {c[1] for c in cases}
    first, second = [], []
    for batch, result in ((cases, first), (reversed(cases), second)):
        counts = audit.matched_controls("human-i-ms", list(batch), parents, lambda p: p not in blocked, result)
        assert counts == {"candidates": 3, "matched": 2, "parent_mismatch": 1}
    assert first == second
    controls = [row[2] for row in first if row[5] == "decoy"]
    assert len(set(controls)) == 2
    assert all(p in parents["A"] and len(p) == 9 and p not in blocked for p in controls)


def test_prepibind_folds_and_shared_pairs_for_different_ic50_cutoffs(tmp_path):
    key = DR + "_HLA-DRA*01:01"
    audit.write_table(tmp_path / "HLA2_IMGT_MSA_idx_edit.csv", ["HLA_Name"], [[c] for c in key.split("_")])
    header = ("Epi_Seq", "HLA_Name", "HLA_Name_full", "Fold", "Target", "Target_500", "Target_1000")
    train = [(CLIP, key, DR, i, 1, 1, 1) for i in range(5)] + [(CLIP, key, DR, 2, 1, 1, 1)]
    test = [(CLIP, key, DR, "", 1, 1, 1), ("KMRMATPLLMQALPM", key, DR, "", 1, 1, 1),
            ("AATGAATAATGGYKV", key, DR, "", 1, 0, 1),
            ("KRFHATISFIFSIFF", key, "HLA-DRB1*03:01", "", 1, 1, 1)]
    for arm in ("full", "ms_ql", "ic50"):
        (tmp_path / arm).mkdir()
        audit.write_table(tmp_path / arm / "train.csv", header, train)
        audit.write_table(tmp_path / arm / "test.csv", header, test)
    accepted = []
    stats, blocked, _ = audit.prepibind_splits(tmp_path, tmp_path, accepted)
    assert stats["prepibind-ic50-500"]["validation"] == 2
    assert stats["prepibind-ic50-1000"]["fit"] == 5
    assert stats["prepibind"]["pair_reuse"] == 1
    assert "KRFHATISF" in blocked
    assert len(accepted) == 2 and accepted[0][1:4] == accepted[1][1:4] == (
        "ic50/test.csv#3", "AATGAATAATGGYKV", DR)
    assert [r[5] for r in accepted] == ["negative", "positive"]
    with gzip.open(tmp_path / "prepibind-test-rows.csv.gz", "rt") as stream:
        assert list(csv.reader(stream))[1:] == [["full", "3"], ["ms_ql", "3"], ["ic50", "3"]]


def test_mlh1_measured_cutoffs_and_whole_parent_exclusion(tmp_path):
    # Three MLH1 fragments from Guyer et al. ESM Table 4, in a shortened parent.
    fragments = [("AGVIRRLDETVVNRIAA", "1.01"), ("KEMIENCLDAKSTSI", "0.74"), ("EVHFLHEESILERVQ", "3.96")]
    parent = "".join(p for p, _ in fragments)
    fasta = tmp_path / "mlh1.fasta"
    fasta.write_text(">P40692\n" + parent + "\n")
    rows = []
    start = 1
    for peptide, measurement in fragments:
        end = start + len(peptide) - 1
        rows.append((start, end, measurement, hashlib.sha256(peptide.encode()).hexdigest()))
        start = end + 1
    audit.write_table(tmp_path / "mlh1-ic50.csv", ("start", "end", "ic50_uM", "peptide_sha256"), rows)
    for arm in ("full", "ms_ic", "ms_ql", "ic50"):
        (tmp_path / arm).mkdir()
        for name in ("train", "test", "train_beta", "test_beta"):
            audit.write_table(tmp_path / arm / (name + ".csv"), ["Epi_Seq"], [[CLIP]])
    audit.write_table(tmp_path / "unique_epitope_whole.csv", ["Epi_Seq"], [[CLIP]])
    comparisons = []
    report = audit.human_ic50(tmp_path, tmp_path, comparisons)
    assert report["excluded_length"] == 1
    assert report["cutoffs_nM"] == {"500": {"positive": 0, "negative": 2},
                                     "1000": {"positive": 1, "negative": 1}}
    assert [r[2:6] for r in comparisons] == [
        ("KEMIENCLDAKSTSI", "HLA-DRB1*04:01", "P40692", "positive"),
        ("EVHFLHEESILERVQ", "HLA-DRB1*04:01", "P40692", "negative"),
    ]
    fasta.write_text(">P40692\n" + parent[:-1] + "\n")
    with pytest.raises(ValueError, match="ESM Table 4"):
        audit.human_ic50(tmp_path, tmp_path, [])
    fasta.write_text(">P40692\n" + parent + "\n")
    # A shared region outside both accepted peptides must still disqualify the parent.
    audit.write_table(tmp_path / "ms_ic/test_beta.csv", ["Epi_Seq"], [[parent[:9]]])
    with pytest.raises(ValueError, match="ms_ic/test_beta"):
        audit.human_ic50(tmp_path, tmp_path, [])


def test_parse_and_classify_ic50_censoring_bounds():
    from decimal import Decimal
    from mhctools import classify_ic50_threshold, parse_ic50_measurement

    # Handles IEDB HTML nbsp separators, leading-dot decimals, and uM conversion.
    assert parse_ic50_measurement("=&nbsp;.4&nbsp;nM") == ("=", Decimal("0.4"))
    assert parse_ic50_measurement("<= 500 nM") == ("<=", Decimal("500"))
    assert parse_ic50_measurement("> 50000 nM") == (">", Decimal("50000"))
    assert parse_ic50_measurement("0.74 uM") == ("=", Decimal("740.00"))
    assert parse_ic50_measurement("< 0.5 µM") == ("<", Decimal("500.0"))

    for bad in ("", "500", "Negative", "= 0 nM", "-5 nM", "10 mg/mL"):
        with pytest.raises(ValueError):
            parse_ic50_measurement(bad)

    # Strict censoring semantics at 500 nM and 1000 nM cutoffs.
    assert classify_ic50_threshold("=", Decimal("499.9"), 500) == "positive"
    assert classify_ic50_threshold("=", Decimal("500"), 500) == "negative"
    assert classify_ic50_threshold("<", Decimal("500"), 500) == "positive"
    assert classify_ic50_threshold("<=", Decimal("500"), 500) == "ambiguous_censoring"
    assert classify_ic50_threshold("<", Decimal("1000"), 500) == "ambiguous_censoring"
    assert classify_ic50_threshold("<", Decimal("1000"), 1000) == "positive"
    assert classify_ic50_threshold(">", Decimal("500"), 500) == "negative"
    assert classify_ic50_threshold(">", Decimal("200"), 500) == "ambiguous_censoring"
    assert classify_ic50_threshold(">=", Decimal("1000"), 1000) == "negative"


def test_screen_external_class2_ic50_cohort_enforces_censoring_and_parent_protein_audit():
    from mhctools import screen_external_class2_ic50_cohort

    # Realistic IEDB 1046975 (human midkine P21741) style rows covering exact,
    # leading-dot decimal, censored, qualitative-only negative, unsupported allele,
    # conflicting replicates, and whole-parent window overlap.
    chains = {"HLA-DRA*01:01", "HLA-DRB1*01:01", "HLA-DRB1*04:01"}
    parent_midkine = (
        "MQHRGFLLLTLLALLALTSAVAKKKDKVKKGGPGSECAEWAWGPCTPSSKDCGVGFREGTCGAQTQRIR"
    )
    # Block a 9-mer in the parent protein OUTSIDE the screened peptides.
    blocked = {"GSECAEWAW"}
    rows = [
        # < 500 nM (positive at both 500 and 1000 nM), leading-dot decimal
        dict(elution_id=22979511, reference_id=1046975, pubmed_id="23553629",
             reference_dates=["2013"], linear_sequence="LTLLALLALTSAVAK",
             mhc_allele_name="HLA-DRB1*01:01", parent_source_antigen_iri="UNIPROT:P21741",
             quantitative_measure="=&nbsp;.4&nbsp;nM"),
        # Between 500 and 1000 nM (negative at 500, positive at 1000)
        dict(elution_id=22979492, reference_id=1046975, pubmed_id="23553629",
             reference_dates=["2013"], linear_sequence="MQHRGFLLLTLLALL",
             mhc_allele_name="HLA-DRB1*04:01", parent_source_antigen_iri="UNIPROT:P21741",
             quantitative_measure="=&nbsp;750&nbsp;nM"),
        # >= 1000 nM (negative at both 500 and 1000)
        dict(elution_id=22979494, reference_id=1046975, pubmed_id="23553629",
             reference_dates=["2013"], linear_sequence="RGFLLLTLLALLALT",
             mhc_allele_name="HLA-DRB1*04:01", parent_source_antigen_iri="UNIPROT:P21741",
             quantitative_measure="=&nbsp;1356&nbsp;nM"),
        # Ambiguous censoring at 500 nM (> 200 nM) and 1000 nM
        dict(elution_id=9001, reference_id=1046975, pubmed_id="23553629",
             reference_dates=["2013"], linear_sequence="LLALTSAVAKKKDKV",
             mhc_allele_name="HLA-DRB1*01:01", parent_source_antigen_iri="UNIPROT:P21741",
             quantitative_measure="> 200 nM"),
        # Qualitative Negative with NO numeric bound -> rejected from quantitative cohort
        dict(elution_id=22979497, reference_id=1046975, pubmed_id="23553629",
             reference_dates=["2013"], linear_sequence="MQHRGFLLLTLLALL",
             mhc_allele_name="HLA-DRB1*01:01", parent_source_antigen_iri="UNIPROT:P21741",
             quantitative_measure=None),
        # Unsupported DPB1 without alpha chain -> excluded
        dict(elution_id=22979489, reference_id=1046975, pubmed_id="23553629",
             reference_dates=["2013"], linear_sequence="MQHRGFLLLTLLALL",
             mhc_allele_name="HLA-DPB1*04:02", parent_source_antigen_iri="UNIPROT:P21741",
             quantitative_measure="= 190 nM"),
        # Conflicting replicates across 500 nM (300 vs 800 nM), concordant positive at 1000 nM
        dict(elution_id=9002, reference_id=1046975, pubmed_id="23553629",
             reference_dates=["2013"], linear_sequence="TSAVAKKKDKVKKGG",
             mhc_allele_name="HLA-DRB1*01:01", parent_source_antigen_iri="UNIPROT:P21741",
             quantitative_measure="= 300 nM"),
        dict(elution_id=9003, reference_id=1046975, pubmed_id="23553629",
             reference_dates=["2013"], linear_sequence="TSAVAKKKDKVKKGG",
             mhc_allele_name="HLA-DRB1*01:01", parent_source_antigen_iri="UNIPROT:P21741",
             quantitative_measure="= 800 nM"),
    ]

    result = screen_external_class2_ic50_cohort(
        rows,
        blocked_windows=blocked,
        supported_chains=chains,
        cutoffs=(500, 1000),
        parent_sequences={"UNIPROT:P21741": parent_midkine},
        study_cutoff_year=2025,
    )
    assert result["exclusions"]["missing_or_unparseable_measurement"] == 1
    assert result["exclusions"]["unsupported_allele"] == 1
    assert result["cutoffs_nM"]["500"]["positive_count"] == 1
    assert result["cutoffs_nM"]["500"]["negative_count"] == 2
    assert result["cutoffs_nM"]["500"]["two_sided"] is True
    assert result["cutoffs_nM"]["500"]["exclusions"] == {
        "ambiguous_censoring": 1,
        "conflicting_replicates": 1,
    }
    assert result["cutoffs_nM"]["1000"]["positive_count"] == 3
    assert result["cutoffs_nM"]["1000"]["negative_count"] == 1
    assert result["cutoffs_nM"]["1000"]["two_sided"] is True
    assert result["cutoffs_nM"]["1000"]["exclusions"] == {"ambiguous_censoring": 1}
    # Parent protein shares a 9-mer outside tested peptides AND pub year 2013 < 2025 -> not independent.
    assert result["parent_protein_audit"]["UNIPROT:P21741"] == "shared_windows:1"
    assert result["independence_audit"]["parent_protein_window_disjoint"] is False
    assert result["independence_audit"]["post_cutoff_study"] is False
    assert result["independence_audit"]["donor_provenance_present"] is False
    assert result["independence_audit"]["independence_established"] is False

    # A clean post-2025 study with disjoint parent protein and donor provenance passes all four gates.
    clean = screen_external_class2_ic50_cohort(
        [
            dict(record_id="c1", study="study-2026", publication_year=2026, donor_id="donor-A",
                 peptide="KEMIENCLDAKSTSI", allele="HLA-DRB1*04:01", protein="P40692",
                 measurement="= 120 nM"),
            dict(record_id="c2", study="study-2026", publication_year=2026, donor_id="donor-B",
                 peptide="EVHFLHEESILERVQ", allele="HLA-DRB1*04:01", protein="P40692",
                 measurement="> 5000 nM"),
        ],
        blocked_windows=blocked,
        supported_chains=chains,
        cutoffs=(500, 1000),
        parent_sequences={"P40692": "KEMIENCLDAKSTSIEVHFLHEESILERVQ"},
        study_cutoff_year=2025,
    )
    assert clean["independence_audit"]["independence_established"] is True
    assert clean["cutoffs_nM"]["500"]["two_sided"] is True
    assert clean["cutoffs_nM"]["1000"]["two_sided"] is True
