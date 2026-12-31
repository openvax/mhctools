# Licensed under the Apache License, Version 2.0
"""Offline allele eligibility for named predictors. Never run a predictor to plan a job."""

import ast
import csv
from functools import lru_cache
import os
from pathlib import Path
import shutil
from zipfile import ZipFile

from mhcgnomes import Allele, ParseError

from .allele_formats import (
    caphla_allele_key, checkpoint_allele_key, deepimmuno_allele_name, hlapollo_allele_name,
    netmhc_allele_name, netmhc4_allele_name, netmhciipan_allele_name,
)
from .allele_normalization import parse_allele
from .artifacts import managed_path, resolve_artifact_path, resolve_manual_executable
from .mhcseqs_alleles import resolve_netmhcpan_allele, resolve_netmhciipan_allele
from .predictor_runtime import DTU_PROGRAMS
from .unsupported_allele import UnsupportedAllele


def catalog_keys(path, kind="first"):
    """Cache local vocabulary files by identity, including edits within one process."""
    path = Path(path).resolve()
    st = path.stat()
    return read_catalog(path, kind, st.st_mtime_ns, st.st_size)


@lru_cache(maxsize=32)
def read_catalog(path, kind, mtime_ns, size):
    """Read only identifiers from a predictor's data, never importing vendor code."""
    if kind == "mhcprime":
        # The upstream data file is a Python dictionary literal.
        tree = ast.parse(path.read_text(encoding="utf-8"))
        for node in tree.body:
            if (isinstance(node, ast.Assign) and isinstance(node.value, ast.Dict)
                    and any(isinstance(t, ast.Name) and t.id == "mhc_seq_dict" for t in node.targets)):
                return frozenset(ast.literal_eval(key) for key in node.value.keys if key is not None)
        raise ValueError(f"Missing mhc_seq_dict in {path}")
    if kind == "deepmhciipro":
        with ZipFile(path) as wheel, wheel.open(DEEPMHCIIPRO_TABLE) as table:
            return frozenset(line.decode().split()[0] for line in table if line.strip())
    with path.open(encoding="utf-8-sig", newline="") as stream:
        if kind == "csv":
            rows = csv.reader(stream)
            next(rows, None)
            return frozenset(row[0].strip() for row in rows if row)
        if kind == "fasta":
            return frozenset(line[1:].split()[0] for line in stream if line.startswith(">"))
        if kind == "mixmhc2pred":
            rows = csv.DictReader((line for line in stream if not line.startswith("#")), delimiter="\t")
            return frozenset(row["AlleleName"] for row in rows)
        if kind == "smm":
            return frozenset(line.split()[0].rsplit("-", 1)[0] for line in stream if line.strip())
        return frozenset(line.split()[0] for line in stream if line.strip() and not line.startswith("#"))


def bundle_directory(name, data_dir=None):
    """Locate a data file without verifying or reading the neural checkpoints."""
    from datacache.bundle_store import BundleStore

    override = os.environ.get(name.upper().replace("-", "_") + "_HOME")
    if override and data_dir is None:
        return Path(override).expanduser()
    return BundleStore(managed_path(name, data_dir), "bundle").current_bundle()


def snapshot_directory(name):
    """Allow a planning host to mount just the catalog in the adapter's override directory."""
    from .artifacts import _SNAPSHOTS

    override = os.environ.get(_SNAPSHOTS[name].environment_variable)
    return Path(override).expanduser() if override else resolve_artifact_path(name)


DEEPMHCIIPRO_TABLE = "deepmhc/data/MHCII_pseudosequence.2023.all.X.dat"


def dtu_catalog(program):
    """Read a DTU installation's name list, including netmhc-bundle dispatch links."""
    from .dtu import host_platform, predictor_command

    if program == "netMHCpan":
        from .netmhc_pan import resolve_netmhcpan
        executable = resolve_netmhcpan()
    else:
        executable = shutil.which(predictor_command(program))
    if not executable:
        return None
    target = Path(executable).resolve()
    home = target.parent
    tool, _, version = program.removesuffix("-static").partition("-")
    if target.name == "run-pan-release":
        bundle = home.parent
        # Older payloads live under a series name. Match the data banner
        # rather than guessing the patch letter or borrowing a sibling list.
        choices = [bundle / ".local" / "versions" / f"{tool}-{version}" / "payload"]
        choices.extend(bundle.glob(f"{tool}-*/"))
        for candidate in choices:
            banner = candidate / "data" / "version"
            if banner.is_file() and banner.read_text().strip().split()[-1] == version:
                home = candidate
                break
        else:
            return None
    roots = [home, home / host_platform(tool.lower())]
    bundle_home = os.environ.get("NETMHC_BUNDLE_HOME")
    if bundle_home and tool in ("netMHC", "netMHCcons"):
        roots.append((Path(bundle_home) / "bin" / program).resolve().parent)
    for root in roots:
        for filename in ("data/allele.list", "data/allelenames", "data/allelelist", "data/alleles.dat",
                         "data/MHC_pseudo.dat", "data/pseudosequences.dat", "etc/whitelist"):
            if (root / filename).is_file():
                return catalog_keys(root / filename)
    return None


def dtu_checker(name, launcher):
    """Match the native allele spelling first, with sequence fallback only on pan 4.x."""
    base = {"netmhcpan-iedb": "netmhcpan41", "netmhciipan-iedb": "netmhciipan43"}.get(
        name, name.partition("-")[0])
    program = launcher or DTU_PROGRAMS[base]
    keys = dtu_catalog(program)
    class_ii = program.partition("-")[0] == "netMHCIIpan"
    formatter = netmhciipan_allele_name if class_ii else netmhc_allele_name
    fallback = base in ("netmhcpan", "netmhcpan4", "netmhcpan41", "netmhcpan42",
                        "netmhciipan", "netmhciipan4", "netmhciipan43")

    def check(parsed):
        if keys is not None:
            try:
                if formatter(parsed) in keys:
                    return True
                if class_ii and parsed.species_prefix == "HLA" and parsed.to_string().removeprefix("HLA-") in keys:
                    return True
            except ParseError:
                # Non-human pairs may only be addressable by pseudosequence.
                pass
            if not class_ii and not getattr(parsed, "annotations", ()) and netmhc4_allele_name(parsed) in keys:
                return True
        if fallback:
            resolver = resolve_netmhciipan_allele if class_ii else resolve_netmhcpan_allele
            if resolver(parsed.to_string()) is not None:
                return True
        if keys is None:
            raise FileNotFoundError(f"{program} allele list unavailable and no usable sequence fallback")
        return False

    return check


def flurry_checker(name):
    """Read the affinity component's sequence index without constructing an ensemble."""
    from .artifacts import MHCFLURRY_OVERRIDES

    override = os.environ.get(MHCFLURRY_OVERRIDES[name])
    if override:
        root = Path(override).expanduser()
    else:
        from mhcflurry import downloads
        dataset, subdir = (("models_class1_pan", "models.combined") if name == "mhcflurry-affinity"
                           else ("models_class1_presentation", "models"))
        root = Path(downloads.get_path(dataset, test_exists=False)) / subdir
    if name == "mhcflurry":
        root /= "affinity_predictor"
    keys = catalog_keys(root / "allele_sequences.csv", "csv")
    return lambda p: isinstance(p, Allele) and (
        p.to_string() in keys or p.restrict_allele_fields(2).to_string() in keys)


def hlaiipred_checker(data_dir=None):
    """Check native HLAIIPred keys against the same two FASTAs as prepare_input."""
    home = bundle_directory("hlaiipred", data_dir)
    if home is None:
        raise FileNotFoundError("Run mhctools fetch hlaiipred --runtime to install the allele tables")
    alpha = catalog_keys(home / "mhcII/DRA_DPA_DQA_pseudosequence.fasta", "fasta")
    beta = catalog_keys(home / "mhcII/DRB_DPB_DQB_pseudosequence.fasta", "fasta")

    def check(native):
        a, b = native.split("-")
        if a == "DRA*01:01":
            a = "DRA*01:01:01:01"
        return a in alpha and b in beta

    return check


def checkpoint_checker(name):
    """Read the published key spaces of the three research checkpoint adapters."""
    if name == "prepibind":
        from .artifacts import inference_source
        source = inference_source(name)
        chains = catalog_keys(source / "data/mhc_mapping/HLA2_IMGT_MSA_idx_edit.csv", "csv")
        return lambda p: all(k in chains for k in checkpoint_allele_key(p, name).split("_"))
    if name == "hlaiipred":
        check = hlaiipred_checker()
        return lambda p: check(checkpoint_allele_key(p, name))
    home = bundle_directory(name)
    if home is None:
        raise FileNotFoundError(f"Run mhctools fetch {name} --runtime to install the allele table")
    keys = catalog_keys(home / "data/mhc_pseudo_seqs.py", "mhcprime")
    return lambda p: checkpoint_allele_key(p, name) in keys


def mixmhc_checker(name):
    """Check the named-allele catalogs used by the Gfeller tools."""
    if name == "mixmhc2pred":
        from .mixmhc2pred import to_mixmhc2pred_allele
        program = resolve_manual_executable(name)
        if not program:
            raise FileNotFoundError("MixMHC2pred PWMdef is unavailable")
        path = Path(program).resolve().parent / "PWMdef/Alleles_map_Human__Mouse.txt"
        keys = catalog_keys(path, "mixmhc2pred")
        return lambda p: to_mixmhc2pred_allele(p.to_string()) in keys
    program = resolve_manual_executable("mixmhcpred")
    if not program:
        raise FileNotFoundError("MixMHCpred allele tables are unavailable")
    lib = Path(program).resolve().parent / "lib"
    trained = catalog_keys(lib / "alleles_list.txt")
    sequences = lib / "MHC_I_sequences.txt"
    pan = catalog_keys(sequences) if sequences.is_file() else ()

    def check(parsed):
        native = parsed.to_string()
        if parsed.species_prefix == "HLA":
            native = native.removeprefix("HLA-")
        elif parsed.species_prefix == "H2":
            native = netmhc_allele_name(parsed).replace("H-2-", "H2-")
        key = native.replace("*", "").replace(":", "")
        return key in trained or key in pan

    return check


def allele_checker(name, launcher):
    """Resolve each model's vocabulary once per panel, independent of predictor weights."""
    base = name.partition("-")[0]
    if base in DTU_PROGRAMS:
        return dtu_checker(name, launcher)
    if name in ("mhcflurry", "mhcflurry-affinity"):
        return flurry_checker(name)
    if name == "class1-presentation":
        flurry = flurry_checker("mhcflurry")
        pan = dtu_checker("netmhcpan42", None)
        return lambda p: flurry(p) and pan(p)
    if base == "bigmhc":
        keys = catalog_keys(snapshot_directory(base) / "data/pseudoseqs.csv", "csv")
        return lambda p: p.species_prefix == "HLA" and p.to_string() in keys
    if base == "caphla":
        keys = catalog_keys(snapshot_directory(base) / "HLA_library.csv", "csv")
        return lambda p: caphla_allele_key(p) in keys
    if name == "hlapollo":
        # The closed executable embeds its own final lookup. Apply the same
        # classical HLA-A/B/C and resolution rules as the wrapper.
        return hlapollo_allele_name
    if name in ("mixmhcpred", "prime", "mixmhc2pred"):
        return mixmhc_checker(name)
    if base in ("mhcprime", "hlaiipred", "prepibind"):
        return checkpoint_checker(base)
    if base == "spearmint":
        from .spearmint import resolve_spearmint_mhc_sequence
        home = bundle_directory(name)
        return lambda p: resolve_spearmint_mhc_sequence(p.to_string(), bundle_dir=home)
    if name == "aegis":
        from .aegis import resolve_aegis_pseudosequence
        return lambda p: resolve_aegis_pseudosequence(p.to_string())
    if name == "tlstab":
        from .tlstab import load_tlstab_pseudosequences, resolve_tlstab_pseudosequence
        try:
            root = snapshot_directory(name)
            if (root / "TLStab").is_dir():
                root /= "TLStab"
            table = load_tlstab_pseudosequences(root / "misc/updated_pseudosequences.csv")
        except FileNotFoundError:
            table = {}
        return lambda p: resolve_tlstab_pseudosequence(p.to_string(), table=table)
    if base == "deepmhciipro":
        root = bundle_directory(base)
        if not root:
            raise FileNotFoundError("Run mhctools fetch deepmhciipro to install the pseudosequence table")
        if (root / DEEPMHCIIPRO_TABLE).is_file():
            keys = catalog_keys(root / DEEPMHCIIPRO_TABLE)
        else:
            wheels = list(root.glob("deepmhcpro-*.whl"))
            if len(wheels) != 1:
                raise FileNotFoundError("Expected a single DeepMHCIIpro wheel or unpacked catalog")
            keys = catalog_keys(wheels[0], "deepmhciipro")
        return lambda p: netmhciipan_allele_name(p) in keys
    if name == "graph-pmhc":
        from .graph_pmhc import _build_pseudosequence, graph_pmhc_catalog, normalize_graph_pmhc_allele
        config, seqs = graph_pmhc_catalog(snapshot_directory(name))
        schema = config["dataloader_options"]["csv_to_df"]["schema_options"]

        def check_graph(parsed):
            label, locus, alpha, beta = normalize_graph_pmhc_allele(parsed.to_string())
            return _build_pseudosequence(locus, alpha, beta, seqs, schema, label)

        return check_graph
    if name == "tlimmuno2":
        keys = catalog_keys(snapshot_directory(name) / "Python/data/pseudosequence.2016.all.X.dat")
        return lambda p: netmhciipan_allele_name(p) in keys
    if name == "deepimmuno":
        return deepimmuno_allele_name
    if base == "smm":
        from .smm import resolve_smm_executable
        home = Path(resolve_smm_executable()).resolve().parent
        method = "smmpmbec" if "pmbec" in name else "smm"
        # IEDB's script lives in src/. The test backend uses a sibling bin/ launcher.
        if home.name == "src":
            home = home.parent
        elif home.name == "bin" and (home.parent / "iedb-3.1.7/mhc_i").is_dir():
            home = home.parent / "iedb-3.1.7/mhc_i"
        keys = catalog_keys(home / "data/MHCI_mhcibinding20130222" / method / "model_list.txt", "smm")
        return lambda p: p.to_string() in keys or netmhc_allele_name(p) in keys
    if name == "mixtcrpred":
        from .mixtcrpred import partition_model_catalog
        keys = {m.allele for m in partition_model_catalog().models}
        return lambda p: p.to_string() in keys
    if name in ("random", "tulip", "nettcr"):
        return lambda p: True
    raise FileNotFoundError(f"{name} depends on the selected component predictors")


def check_alleles(meta, launcher, alleles):
    """Classify in caller order, separating bad identities from missing catalogs."""
    supported, rejected = [], []
    checker = None
    unavailable = None
    for raw in alleles:
        if not isinstance(raw, str):
            raise TypeError("Expected an allele name string")
        try:
            if not meta.is_allele_dependent:
                raise UnsupportedAllele(f"{meta.name} does not take alleles")
            parsed = parse_allele(raw.replace("__", "/") if meta.name == "mixmhc2pred" else raw)
            if ((meta.mhc_class == "I" and not parsed.is_class1)
                    or (meta.mhc_class == "II" and not parsed.is_class2)):
                raise UnsupportedAllele(f"{meta.name} requires MHC class {meta.mhc_class}")
            if checker is None and unavailable is None:
                try:
                    checker = allele_checker(meta.name, launcher)
                except (OSError, ImportError, ValueError) as exc:
                    # Asset validators can also report a missing catalog as ValueError.
                    unavailable = f"unverified: {exc}"
            if checker is None:
                rejected.append((raw, unavailable))
            elif checker(parsed):
                supported.append(raw)
            else:
                rejected.append((raw, f"{parsed.to_string()} is outside the {meta.name} allele catalog"))
        except (ParseError, ValueError) as exc:
            rejected.append((raw, str(exc)))
        except FileNotFoundError as exc:
            rejected.append((raw, f"unverified: {exc}"))
    return supported, rejected
