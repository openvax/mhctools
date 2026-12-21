"""Rebuild the checkpoint split audit and frozen human comparisons without scoring.

Data files use the authors' column names and order. Row numbers start at one
after the CSV header. Never infer individual positives from multi-allelic rows.
"""

from collections import Counter, defaultdict
import csv
from decimal import Decimal
import gzip
import hashlib
import json
from pathlib import Path
import tempfile

from datacache import fetch_file, inspect_bundle, install_bundle

from ._fasta import parse_fasta_dictionary
from ._resources import load_json_resource
from .artifacts import data_path
from .checkpoint_models import HLAIIPred, MHCPrime, PREpiBind
from .optional_backend import sha256_file
from .peptide_input import CANONICAL_AMINO_ACIDS as STANDARD

# Directory, target column, zero-based validation fold of the selected head.
HEADS = {
    "prepibind": ("full", "Target", 0),
    "prepibind-ms": ("ms_ql", "Target", 3),
    "prepibind-ic50-500": ("ic50", "Target_500", 2),
    "prepibind-ic50-1000": ("ic50", "Target_1000", 1),
}
COLUMNS = ("cohort", "record", "peptide", "allele", "protein", "outcome", "match")


def checkpoint_benchmark_path(data_dir=None, *, download=False):
    """Locate or install the independent data release through datacache.

    Parameters
    ----------
    data_dir : path-like, optional
        Override the MHCTools data root.
    download : bool
        Fetch missing assets and repair corrupted files when true.

    Returns
    -------
    pathlib.Path
        Directory containing the verified data release and source snapshots.
    """
    spec = load_json_resource("checkpoint_release.json")
    root = data_path(data_dir) / "benchmarks" / spec["version"]
    assets = spec["assets"]
    check = inspect_bundle(root, assets)
    if download and not check.verified:
        install_bundle(root, assets, force=check.status == "invalid", download_options={"timeout": 90})
        check = inspect_bundle(root, assets)
    if not check.verified:
        raise ValueError(f"Benchmark {spec['version']} is {check.status} at {root}. "
                         f"{check.error or ''} Run `mhctools benchmark --fetch-checkpoints`.")
    return Path(check.bundle)


def audit_sources(frozen, data_dir=None):
    """Fetch only missing or damaged pinned upstream inputs, respecting offline mode."""
    root = data_path(data_dir) / "benchmarks" / "sources"
    for name, spec in json.loads((frozen / "sources.json").read_bytes()).items():
        path = root / name
        path.parent.mkdir(parents=True, exist_ok=True)
        try:
            fetch_file(spec["url"], destination=path, expected_sha256=spec["sha256"],
                       expected_size=spec["size"], timeout=180,
                       force=path.exists() and sha256_file(path) != spec["sha256"])
        except (ValueError, OSError, RuntimeError) as exc:
            raise RuntimeError(f"Cannot verify {name}. Place the original file at {path} "
                               f"with SHA-256 {spec['sha256']}, then retry. {exc}") from exc
    return root


def records(path):
    """Read an upstream CSV in its original order."""
    with path.open(newline="", encoding="utf-8-sig") as stream:
        yield from csv.DictReader(stream)


def write_table(path, header, rows):
    """Write consistent UTF-8 tables without host timestamps or local paths."""
    import io

    output = io.StringIO(newline="")
    writer = csv.writer(output, lineterminator="\n")
    writer.writerow(header)
    writer.writerows(rows)
    payload = output.getvalue().encode("utf-8")
    path.write_bytes(gzip.compress(payload, mtime=0) if path.suffix == ".gz" else payload)


def windows(seq, width=9):
    """Yield all contiguous windows, including the last possible start."""
    for i in range(len(seq) - width + 1):
        yield seq[i:i + width]


def supported_key(model, allele):
    """Return the native two-field identity, or None for an unsupported molecule."""
    try:
        return model.allele(allele)[1]
    except ValueError:
        return None


def hlaiipred_split(root, out):
    """Count distinct sequences and index single-molecule rows outside train and validation."""
    paths = ("DRA_DPA_DQA_pseudosequence.fasta", "DRB_DPB_DQB_pseudosequence.fasta")
    chains = {line[1:].split()[0] for name in paths
              for line in (root / name).read_text().splitlines() if line.startswith(">")}
    if "DRA*01:01:01:01" in chains:
        chains.add("DRA*01:01")
    strazar = {(r["peptide"], supported_key(HLAIIPred, r["allele"]))
               for r in records(root / "strazar_hlaiipred_benchmark.csv") if r["presented"] == "1"}
    prior = {p for p, _ in strazar}
    report, splits = {}, {}
    for split in ("train", "valid", "test"):
        peptides = Counter(row["peptide"] for row in records(root / f"{split}_positive.csv"))
        report[split] = {"rows": peptides.total(), "distinct": len(peptides)}
        splits[split] = set(peptides)
    train, valid, test = (splits[s] for s in ("train", "valid", "test"))
    blocked = {w for p in train | valid for w in windows(p)}
    eligible = {s for s in test if len(s) >= 9 and blocked.isdisjoint(windows(s))}
    selected = []
    for i, row in enumerate(records(root / "test_positive.csv"), 1):
        peptide = row["peptide"]
        if peptide not in eligible or not STANDARD.issuperset(peptide):
            continue
        names = {row[f"allele{j}"] for j in range(1, 15)} - {"0", ""}
        if len(names) != 1:
            continue
        key = supported_key(HLAIIPred, names.pop())
        if key and chains.issuperset(key.split("-")):
            selected.append((i, int((peptide, key) in strazar), int(peptide in prior)))
    report.update(train_valid=len(train & valid), train_test=len(train & test),
                  valid_test=len(valid & test), shorter_than_nine=sum(len(p) < 9 for p in test),
                  no_shared_window=len(eligible), single_supported=len(selected),
                  strazar_same_pair=sum(r[1] for r in selected), strazar_same_peptide=sum(r[2] for r in selected))
    write_table(out / "hlaiipred-test-rows.csv.gz",
                ("row_number", "strazar_same_pair", "strazar_same_peptide"), selected)
    # A fresh comparison must also exclude the published tests and previously evaluated antibodies.
    blocked.update(w for p in test | prior for w in windows(p))
    for row in records(root / "ada_hlaiipred_benchmark.csv"):
        for chain in ("VH", "VL"):
            blocked.update(windows(row[chain]))
    return report, blocked, chains


def prepibind_splits(root, out, comparisons):
    """Reproduce the selected validation folds and the per-endpoint sensitivity subsets."""
    chains = {row["HLA_Name"] for row in records(root / "HLA2_IMGT_MSA_idx_edit.csv")}
    selected, report, blocked = [], {}, set()
    for model, (arm, field, fold) in HEADS.items():
        train = list(records(root / arm / "train.csv"))
        test = list(records(root / arm / "test.csv"))
        if {int(r["Fold"]) for r in train} != set(range(5)):
            raise ValueError(f"Unexpected fold assignment in {arm}")
        validation = sum(int(r["Fold"]) == fold for r in train)
        pairs = {(r["Epi_Seq"], r["HLA_Name"]) for r in train}
        peptides = {p for p, _ in pairs}
        mask = {word for p in peptides for word in windows(p)}
        blocked.update(mask)
        blocked.update(w for r in test for w in windows(r["Epi_Seq"]))
        counts = Counter()
        for i, row in enumerate(test, 1):
            p, key = row["Epi_Seq"], row["HLA_Name"]
            counts["pair_reuse"] += int((p, key) in pairs)
            counts["peptide_reuse"] += int(p in peptides)
            if not mask.isdisjoint(windows(p)):
                continue
            counts["no_shared_window"] += 1
            allele = row["HLA_Name_full"]
            if (len(p) != 15 or not STANDARD.issuperset(p) or not chains.issuperset(key.split("_"))
                    or supported_key(PREpiBind, allele) != key):
                continue
            outcome = {"0": "negative", "1": "positive"}[row[field]]
            counts[outcome] += 1
            if model != "prepibind-ic50-1000":
                selected.append((arm, i))
            if arm == "ic50":
                comparisons.append((model, f"ic50/test.csv#{i}", p, PREpiBind.allele(allele)[0],
                                    "", outcome, ""))
        report[model] = dict(counts, fold=fold, fit=len(train) - validation,
                             validation=validation, test=len(test))
    write_table(out / "prepibind-test-rows.csv.gz", ("dataset", "row_number"), selected)
    return report, blocked, chains


def ms_rows(path):
    """Stream the pinned numeric-index, sequence, allele and binary label columns."""
    with gzip.open(path, "rb") as stream:
        if next(stream).strip().split(b",")[1:4] != [b"seq", b"allele", b"label"]:
            raise ValueError(f"Unexpected columns in {path}")
        for line in stream:
            _, peptide, allele, label, *_ = line.rstrip().split(b",", 4)
            yield peptide, allele, label


def mhcprime_split(root, out, evidence, background):
    """Intersect the smaller test and study sets with the full training file in one pass."""
    study = {row["linear_sequence"].encode(): row for row in evidence["1048681"]
             if row["qualitative_measure"] == "Positive" and len(row["linear_sequence"]) in MHCPrime.lengths
             and STANDARD.issuperset(row["linear_sequence"])}
    test_file = root / "ms_test_data.csv.gz"
    extension = set(ms_rows(root / "ms_test_data_1_99.csv.gz"))
    test_pairs, unseen = set(), set()
    extension_matches = n_test = 0
    for p, a, label in ms_rows(test_file):
        n_test += 1
        test_pairs.add(p + b"_" + a)
        unseen.add(p)
        extension_matches += (p, a, label) in extension
        background.discard(p)
    distinct = len(unseen)
    same = n_train = positives = 0
    for p, a, label in ms_rows(root / "ms_train_data.csv.gz"):
        n_train += 1
        positives += label == b"1"
        unseen.discard(p)
        study.pop(p, None)
        background.discard(p)
        same += (p + b"_" + a) in test_pairs
    after_train = len(study)
    novel = Counter()
    for p, _, label in ms_rows(test_file):
        study.pop(p, None)
        if p in unseen:
            novel[label] += 1
    write_table(out / "mhcprime-iedb-1048681.csv",
                ("reference_id", "pubmed_id", "assay_id", "epitope_id", "allele", "peptide",
                 "parent_protein", "outcome", "status"),
                ((1048681, 42069060, r["elution_id"], r["structure_id"], r["mhc_allele_name"],
                  r["linear_sequence"], r["parent_source_antigen_iri"], r["qualitative_measure"], "candidate")
                 for _, r in sorted(study.items())))
    return dict(train=n_train, train_positive=positives, test=n_test, test_distinct=distinct,
                shared_pairs=same, shared_peptides=distinct-len(unseen),
                novel_positive=novel[b"1"], novel_negative=novel[b"0"],
                extension=len(extension), extension_matches=extension_matches,
                after_train=after_train, after_test=len(study)), list(study.values())


def matched_controls(cohort, cases, parents, allowed, comparisons):
    """Pair each observed human ligand with an unobserved same-parent, same-length window.

    Use a deterministic permutation independent of model scores. A background
    peptide is a sampling control only, never a measured binding negative.
    """
    used, counts = set(), Counter()
    for record, peptide, allele, protein in sorted(cases):
        parent = parents.get(protein)
        if parent is None or peptide not in parent:
            counts["parent_mismatch"] += 1
            continue
        pool = {p for p in windows(parent, len(peptide))
                if p != peptide and p not in used and STANDARD.issuperset(p) and allowed(p)}
        if not pool:
            counts["no_control"] += 1
            continue
        control = min(pool, key=lambda p: hashlib.sha256(f"{record}|{p}".encode()).digest())
        used.add(control)
        comparisons.append((cohort, record, peptide, allele, protein, "positive", record))
        comparisons.append((cohort, record + "/background", control, allele, protein, "decoy", record))
        counts["matched"] += 1
    return dict(counts, candidates=len(cases))


def human_binding(rows, blocked, chains, comparisons):
    """Keep directly measured qualitative outcomes and discard discordant pairs entirely."""
    groups = defaultdict(list)
    excluded = Counter()
    for row in rows:
        if row["assay_names"] != "qualitative binding|cellular MHC/direct/fluorescence":
            raise ValueError(f"Unexpected assay for IEDB {row['elution_id']}")
        p = row["linear_sequence"]
        key = supported_key(PREpiBind, row["mhc_allele_name"])
        if not key or not chains.issuperset(key.split("_")) or len(p) != 15 or not STANDARD.issuperset(p):
            excluded["unsupported"] += 1
        elif not blocked.isdisjoint(windows(p)):
            excluded["shared_window"] += 1
        else:
            groups[p, PREpiBind.allele(row["mhc_allele_name"])[0]].append(row)
    for (p, allele), group in groups.items():
        labels = {"Negative": "negative", "Positive": "positive", "Positive-Low": "positive"}
        outcomes = {labels[row["qualitative_measure"]] for row in group}
        if len(outcomes) != 1:
            excluded["conflicting_rows"] += len(group)
            continue
        record = "IEDB/" + "+".join(str(row["elution_id"]) for row in group)
        protein = group[0]["parent_source_antigen_iri"]
        comparisons.append(("human-binding", record, p, allele, protein, outcomes.pop(), ""))
    return dict(excluded, input_rows=len(rows), unique_pairs=len(groups))


def human_ic50(root, snapshots, comparisons):
    """Verify Guyer et al. ESM Table 4 against MLH1 and all PREpiBind peptide tables."""
    parent = parse_fasta_dictionary(str(snapshots / "mlh1.fasta"))["P40692"]
    parent_words = set(windows(parent))
    datasets = ["unique_epitope_whole.csv"]
    for arm in ("full", "ic50", "ms_ic", "ms_ql"):
        for split in ("train", "test"):
            datasets.extend([f"{arm}/{split}.csv", f"{arm}/{split}_beta.csv"])
    for name in datasets:
        for row in records(root / name):
            if not parent_words.isdisjoint(windows(row["Epi_Seq"])):
                raise ValueError(f"MLH1 shares a nine-residue window with {name}. Recheck cohort eligibility.")

    allele = PREpiBind.allele("HLA-DRB1*04:01")[0]
    values = {}
    excluded = 0
    for row in records(snapshots / "mlh1-ic50.csv"):
        start, end = int(row["start"]), int(row["end"])
        peptide = parent[start - 1:end]
        if (not 1 <= start <= end <= len(parent)
                or hashlib.sha256(peptide.encode("ascii")).hexdigest() != row["peptide_sha256"]):
            raise ValueError(f"MLH1 {start}-{end} disagrees with ESM Table 4. Check the UniProt version.")
        if len(peptide) != 15:
            excluded += 1
            continue
        record = f"PMID40490584/MLH1/{start}-{end}"
        concentration = Decimal(row["ic50_uM"]) * 1000
        if not concentration.is_finite() or concentration <= 0 or peptide in values:
            raise ValueError(f"Expected a unique, positive IC50 measurement at {record}")
        values[peptide] = concentration
        outcome = "positive" if concentration < 1000 else "negative"
        comparisons.append(("human-ic50-1000", record, peptide, allele, "P40692", outcome, ""))
    counts = {}
    for cutoff in (500, 1000):
        positives = sum(value < cutoff for value in values.values())
        counts[str(cutoff)] = {"positive": positives, "negative": len(values) - positives}
    return {"protein": "P40692", "protein_windows": len(parent_words), "tables_screened": len(datasets),
            "excluded_length": excluded, "cutoffs_nM": counts}


def human_class_ii(root, parents, blocked, hla_chains, pre_chains, comparisons):
    """Use positive spectrum counts for unique unmodified human peptides from MSV000094594."""
    cases, observed = {}, set()
    for i, row in enumerate(records(root / "peaks.csv"), 1):
        p = row["Peptide"][2:-2]  # PEAKS flanking residues and dots
        if len(p) != 15 or not STANDARD.issuperset(p):
            continue
        observed.add(p)
        if (row["Unique"] != "Y" or row["PTM"] or not row["Accession"].endswith("_HUMAN")
                or not blocked.isdisjoint(windows(p))):
            continue
        protein = row["Accession"].split("|")[0]
        for column, count in row.items():
            if not column.startswith("#Spec TNFa_adalimumab_") or int(count) <= 0:
                continue
            # The study's D0101 ... D1502 codes identify monoallelic DRB1 lines.
            sample = column.split("_")[2]
            name = "HLA-DRB1*" + sample.removeprefix("D")
            allele, key = HLAIIPred.allele(name)
            pre_key = PREpiBind.allele(name)[1]
            if hla_chains.issuperset(key.split("-")) and pre_chains.issuperset(pre_key.split("_")):
                cases.setdefault((p, allele), (f"MSV000094594/{i}/{sample}", p, allele, protein))
    return matched_controls("human-ii-ms", list(cases.values()), parents,
                            lambda p: p not in observed and blocked.isdisjoint(windows(p)), comparisons)


def build_checkpoint_audit(root, snapshots, out):
    """Recreate row lists, paired comparisons and counts from exact, previously verified files."""
    evidence = json.loads(gzip.decompress((snapshots / "human-iedb.json.gz").read_bytes()))
    parents = parse_fasta_dictionary(str(snapshots / "human-parents.fasta"))
    observations = set(evidence["1048681_all_ligands"])
    background = {p.encode() for seq in parents.values() for n in MHCPrime.lengths
                  for p in windows(seq, n) if p not in observations}
    stats, positives = mhcprime_split(root, out, evidence, background)
    cases = [(f"IEDB/{row['elution_id']}", row["linear_sequence"], row["mhc_allele_name"],
              row["parent_source_antigen_iri"].removeprefix("UNIPROT:")) for row in positives]
    comparisons = []
    report = {"mhcprime": stats, "human-i-ms": matched_controls(
        "human-i-ms", cases, parents, lambda p: p.encode() in background, comparisons)}
    background.clear()
    report["prepibind"], blocked, pre_chains = prepibind_splits(root, out, comparisons)
    report["human-binding"] = human_binding(evidence["1046262"], blocked, pre_chains, comparisons)
    report["human-ic50"] = human_ic50(root, snapshots, comparisons)
    report["hlaiipred"], prior, hla_chains = hlaiipred_split(root, out)
    blocked.update(prior)
    report["human-ii-ms"] = human_class_ii(root, parents, blocked, hla_chains, pre_chains, comparisons)
    report["outcomes"] = {name: dict(Counter(r[5] for r in comparisons if r[0] == name))
                          for name in sorted({r[0] for r in comparisons})}
    write_table(out / "cohorts.csv.gz", COLUMNS, sorted(comparisons))
    (out / "audit.json").write_text(json.dumps(report, sort_keys=True, indent=2) + "\n")
    return report


def audit_checkpoint_benchmark(data_dir=None):
    """Verify the published audit by rebuilding all five derived files.

    Parameters
    ----------
    data_dir : path-like, optional
        Data root. The first run fetches the frozen release and pinned sources.
        Set DATACACHE_OFFLINE=1 to require previously verified local copies.

    Returns
    -------
    dict
        Split counts, exclusions and control coverage. Any difference in the
        decompressed tables or JSON raises an error before results are returned.
    """
    frozen = checkpoint_benchmark_path(data_dir, download=True)
    root = audit_sources(frozen, data_dir)
    with tempfile.TemporaryDirectory(prefix="checkpoint-audit-") as scratch:
        out = Path(scratch)
        report = build_checkpoint_audit(root, frozen, out)
        for name in ("mhcprime-iedb-1048681.csv", "hlaiipred-test-rows.csv.gz",
                     "prepibind-test-rows.csv.gz", "cohorts.csv.gz", "audit.json"):
            path = out / name
            payload, expected = path.read_bytes(), (frozen / path.name).read_bytes()
            if path.suffix == ".gz":
                payload, expected = gzip.decompress(payload), gzip.decompress(expected)
            if payload != expected:
                raise ValueError(f"Rebuilt {path.name} differs from the data release. "
                                 "Check the pinned source files and row order.")
    return report
