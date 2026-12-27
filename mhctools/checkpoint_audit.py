"""Rebuild the checkpoint split audit and frozen human comparisons without scoring.

Data files use the authors' column names and order. Row numbers start at one
after the CSV header. Never infer individual positives from multi-allelic rows.
"""

from collections import Counter, defaultdict
import csv
from decimal import Decimal, InvalidOperation
import gzip
import hashlib
import json
from pathlib import Path
import re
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


_IC50_PATTERN = re.compile(
    r"^\s*(<=|>=|<|>|=)?\s*"
    r"([0-9]+(?:\.[0-9]+)?|\.[0-9]+(?:[eE][+-]?[0-9]+)?|[0-9]+(?:\.[0-9]+)?[eE][+-]?[0-9]+)"
    r"\s*(nM|uM|µM|μM)\s*$"
)
_UNIT_MULTIPLIERS = {
    "nM": Decimal("1"),
    "uM": Decimal("1000"),
    "µM": Decimal("1000"),
    "μM": Decimal("1000"),
}


def parse_ic50_measurement(value):
    """Parse an explicit quantitative IC50/KD string with optional censoring operator.

    Accepts exact or censored concentration strings in nanomolar or micromolar
    (including HTML ``&nbsp;`` separators and leading-dot decimals such as
    ``"=&nbsp;.4&nbsp;nM"`` from the IEDB query API). Missing units, unknown
    units, or non-positive concentrations raise ``ValueError``.

    Parameters
    ----------
    value : str
        Concentration string with explicit ``nM`` or ``uM``/``µM`` units.

    Returns
    -------
    tuple[str, decimal.Decimal]
        ``(inequality, concentration_nm)`` where ``inequality`` is one of
        ``"="``, ``"<"``, ``"<="``, ``">"``, or ``">="`` and
        ``concentration_nm`` is a positive finite ``Decimal`` in nM.
    """
    if not isinstance(value, str) or not value.strip():
        raise ValueError("IC50 measurement must be a nonempty string with explicit units")
    normalized = value.replace("&nbsp;", " ").replace("\u00a0", " ").strip()
    match = _IC50_PATTERN.match(normalized)
    if not match:
        raise ValueError(f"Cannot parse quantitative IC50 measurement with explicit nM/uM units: {value!r}")
    inequality = match.group(1) or "="
    raw_number = match.group(2)
    unit = match.group(3)
    try:
        concentration = Decimal(raw_number) * _UNIT_MULTIPLIERS[unit]
    except InvalidOperation as exc:
        raise ValueError(f"Invalid numeric IC50 value in {value!r}") from exc
    if not concentration.is_finite() or concentration <= 0:
        raise ValueError(f"IC50 concentration must be finite and positive, got {value!r}")
    return inequality, concentration


def classify_ic50_threshold(inequality, concentration_nm, cutoff_nm):
    """Classify an exact or censored IC50 measurement against a ``< cutoff`` binding threshold.

    Censored bounds that straddle the threshold (for example ``"> 200 nM"`` at
    ``500 nM`` or ``"<= 500 nM"`` at ``500 nM``) return
    ``"ambiguous_censoring"`` rather than guessing an outcome.

    Parameters
    ----------
    inequality : str
        One of ``"="``, ``"<"``, ``"<="``, ``">"``, or ``">="``.
    concentration_nm : decimal.Decimal, int, or float
        Positive measured or censoring-bound concentration in nM.
    cutoff_nm : decimal.Decimal, int, or float
        Positive binding threshold in nM (e.g. ``500`` or ``1000``).

    Returns
    -------
    str
        ``"positive"`` (provably ``< cutoff_nm``), ``"negative"`` (provably
        ``>= cutoff_nm``), or ``"ambiguous_censoring"``.
    """
    if inequality not in ("=", "<", "<=", ">", ">="):
        raise ValueError(f"Unknown inequality operator {inequality!r}")
    val = concentration_nm if isinstance(concentration_nm, Decimal) else Decimal(str(concentration_nm))
    cutoff = cutoff_nm if isinstance(cutoff_nm, Decimal) else Decimal(str(cutoff_nm))
    if not val.is_finite() or val <= 0 or not cutoff.is_finite() or cutoff <= 0:
        raise ValueError("Concentration and cutoff must be finite positive numbers")
    if inequality == "=":
        return "positive" if val < cutoff else "negative"
    if inequality == "<":
        return "positive" if val <= cutoff else "ambiguous_censoring"
    if inequality == "<=":
        return "positive" if val < cutoff else "ambiguous_censoring"
    return "negative" if val >= cutoff else "ambiguous_censoring"


def screen_external_class2_ic50_cohort(
    rows,
    *,
    blocked_windows,
    supported_chains,
    cutoffs=(500, 1000),
    parent_sequences=None,
    study_cutoff_year=None,
):
    """Screen external human HLA class II quantitative IC50 rows for benchmark eligibility.

    Enforces unmodified canonical 15-mer length, PREpiBind-supported human HLA
    class II alleles, explicit quantitative nM/uM censoring bounds, replicate
    concordance, peptide-level 9-mer window exclusion, optional whole-parent
    protein 9-mer screening, and separate analysis for every cutoff without
    promoting unverified cohorts to ``independence_established=True``.

    Parameters
    ----------
    rows : Iterable of Mapping
        Candidate assay records (IEDB ``mhc_search`` JSON rows or normalized
        dictionaries with ``peptide``/``linear_sequence``,
        ``allele``/``mhc_allele_name``, ``measurement``/``quantitative_measure``,
        and provenance keys).
    blocked_windows : Iterable of str
        9-mer peptide windows from all training, validation, and published test
        tables to exclude.
    supported_chains : Iterable of str
        Supported PREpiBind chain names (from ``HLA2_IMGT_MSA_idx_edit.csv``).
    cutoffs : Iterable of int or Decimal, optional
        Quantitative binding thresholds in nM evaluated separately
        (default ``(500, 1000)``).
    parent_sequences : Mapping of str to str, optional
        Optional full parent protein sequences keyed by protein accession/IRI.
        When supplied, every represented parent protein is screened across all
        its 9-mer windows against ``blocked_windows``.
    study_cutoff_year : int, optional
        Minimum publication year required to consider a study strictly
        post-export (for example ``2025`` for PREpiBind's 2025-04-21 IEDB
        export).

    Returns
    -------
    dict
        Screening summary with per-cutoff cohorts, exclusion counts, protein
        window audit, and an explicit ``independence_audit`` block.
    """
    blocked = set(blocked_windows)
    chains = set(supported_chains)
    cutoff_values = tuple(Decimal(str(c)) for c in cutoffs)
    if not cutoff_values or any(not c.is_finite() or c <= 0 for c in cutoff_values):
        raise ValueError("cutoffs must be positive finite numbers")

    exclusions = Counter()
    grouped = defaultdict(list)
    input_rows = 0
    studies_seen = set()
    publication_years = set()
    missing_year_count = 0
    missing_protein_count = 0
    donor_ids = set()
    missing_donor_count = 0

    for idx, row in enumerate(rows, 1):
        input_rows += 1
        modification = row.get("modification") or row.get("e_modification")
        if modification:
            exclusions["modified"] += 1
            continue
        peptide = (row.get("peptide") or row.get("linear_sequence") or "").strip().upper()
        if len(peptide) != 15:
            exclusions["unsupported_length"] += 1
            continue
        if not STANDARD.issuperset(peptide):
            exclusions["noncanonical_residue"] += 1
            continue
        allele_raw = row.get("allele") or row.get("mhc_allele_name") or ""
        try:
            allele, key = PREpiBind.allele(allele_raw)
        except ValueError:
            exclusions["unsupported_allele"] += 1
            continue
        if not chains.issuperset(key.split("_")):
            exclusions["unsupported_allele"] += 1
            continue
        raw_measurement = row.get("measurement")
        if raw_measurement is None:
            raw_measurement = row.get("quantitative_measure")
        try:
            ineq, conc_nm = parse_ic50_measurement(raw_measurement)
        except ValueError:
            exclusions["missing_or_unparseable_measurement"] += 1
            continue
        if not blocked.isdisjoint(windows(peptide)):
            exclusions["peptide_shared_window"] += 1
            continue

        record_id = str(row.get("record_id") or row.get("elution_id") or f"row-{idx}")
        protein = str(row.get("protein") or row.get("parent_source_antigen_iri") or "").strip()
        study = str(row.get("study") or row.get("reference_id") or "").strip()
        pubmed_id = str(row.get("pubmed_id") or "").strip()
        assay = str(row.get("assay") or row.get("assay_names") or "").strip()
        donor = str(row.get("donor_id") or "").strip()
        if study:
            studies_seen.add(study)
        if not protein:
            missing_protein_count += 1
        if donor:
            donor_ids.add(donor)
        else:
            missing_donor_count += 1

        raw_year = row.get("publication_year")
        date_candidates = []
        if raw_year is not None and str(raw_year).strip():
            date_candidates.append(raw_year)
        else:
            dates = row.get("reference_dates")
            if isinstance(dates, (list, tuple)):
                date_candidates.extend(dates)
            elif dates is not None and str(dates).strip():
                date_candidates.append(dates)
        row_years = []
        unparseable_date = False
        for item in date_candidates:
            text = str(item).strip()
            if not text:
                continue
            match = re.match(r"^(\d{4})(?:$|[-/\s])", text)
            if match is None:
                unparseable_date = True
                break
            row_years.append(int(match.group(1)))
        if unparseable_date or not row_years:
            missing_year_count += 1
        else:
            publication_years.update(row_years)

        grouped[(peptide, allele)].append({
            "record_id": record_id,
            "protein": protein,
            "study": study,
            "pubmed_id": pubmed_id,
            "assay": assay,
            "donor_id": donor,
            "inequality": ineq,
            "concentration_nm": conc_nm,
            "raw_measurement": str(raw_measurement),
        })

    # Whole-parent-protein 9-mer screen whenever parent sequences are supplied.
    represented_proteins = sorted({item["protein"] for items in grouped.values() for item in items if item["protein"]})
    parent_overlap = {}
    if parent_sequences is not None:
        for prot in represented_proteins:
            seq = parent_sequences.get(prot)
            if seq is None:
                parent_overlap[prot] = "parent_sequence_missing"
            else:
                hits = sum(1 for w in windows(seq) if w in blocked)
                parent_overlap[prot] = "disjoint" if hits == 0 else f"shared_windows:{hits}"
        parent_protein_window_disjoint = bool(
            represented_proteins
            and missing_protein_count == 0
            and all(status == "disjoint" for status in parent_overlap.values())
        )
    else:
        parent_protein_window_disjoint = None

    post_cutoff_study = (
        bool(
            grouped
            and missing_year_count == 0
            and publication_years
            and min(publication_years) >= study_cutoff_year
        )
        if study_cutoff_year is not None
        else None
    )
    donor_provenance_present = bool(grouped and missing_donor_count == 0 and donor_ids)

    def _merge_field(items, key):
        values = list(dict.fromkeys(item[key] for item in items if item[key]))
        return "+".join(values)

    by_cutoff = {}
    for cutoff in cutoff_values:
        cutoff_key = str(int(cutoff) if cutoff == cutoff.to_integral_value() else cutoff)
        cutoff_exclusions = Counter()
        accepted = []
        for (peptide, allele), items in sorted(grouped.items()):
            labels = {
                classify_ic50_threshold(item["inequality"], item["concentration_nm"], cutoff)
                for item in items
            }
            if "ambiguous_censoring" in labels:
                cutoff_exclusions["ambiguous_censoring"] += 1
                continue
            if len(labels) != 1:
                cutoff_exclusions["conflicting_replicates"] += 1
                continue
            outcome = labels.pop()
            accepted.append({
                "record_id": "+".join(item["record_id"] for item in items),
                "peptide": peptide,
                "allele": allele,
                "protein": _merge_field(items, "protein"),
                "study": _merge_field(items, "study"),
                "pubmed_id": _merge_field(items, "pubmed_id"),
                "assay": _merge_field(items, "assay"),
                "donor_id": _merge_field(items, "donor_id"),
                "outcome": outcome,
                "measurements": [item["raw_measurement"] for item in items],
            })
        pos = sum(1 for r in accepted if r["outcome"] == "positive")
        neg = sum(1 for r in accepted if r["outcome"] == "negative")
        by_cutoff[cutoff_key] = {
            "cutoff_nM": float(cutoff),
            "positive_count": pos,
            "negative_count": neg,
            "two_sided": bool(pos > 0 and neg > 0),
            "unique_peptides": len({r["peptide"] for r in accepted}),
            "alleles": sorted({r["allele"] for r in accepted}),
            "proteins": sorted({p for r in accepted for p in str(r["protein"]).split("+") if p}),
            "exclusions": dict(cutoff_exclusions),
            "records": accepted,
        }

    peptide_window_disjoint = bool(grouped) and any(
        bool(entry["records"]) for entry in by_cutoff.values()
    )
    independence_established = bool(
        peptide_window_disjoint
        and parent_protein_window_disjoint is True
        and post_cutoff_study is True
        and donor_provenance_present
    )

    return {
        "input_rows": input_rows,
        "eligible_unique_pairs": len(grouped),
        "exclusions": dict(exclusions),
        "studies": sorted(studies_seen),
        "publication_years": sorted(publication_years),
        "missing_year_count": missing_year_count,
        "missing_protein_count": missing_protein_count,
        "parent_protein_audit": parent_overlap,
        "cutoffs_nM": by_cutoff,
        "independence_audit": {
            "peptide_window_disjoint": peptide_window_disjoint,
            "parent_protein_window_disjoint": parent_protein_window_disjoint,
            "post_cutoff_study": post_cutoff_study,
            "donor_provenance_present": donor_provenance_present,
            "independence_established": independence_established,
        },
    }
