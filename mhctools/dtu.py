# Licensed under the Apache License, Version 2.0 (the "License").
# https://www.apache.org/licenses/LICENSE-2.0

"""Local installation of user-licensed DTU tool distributions."""

from dataclasses import dataclass
import hashlib
import json
import os
from pathlib import Path
import platform
import re
import shlex
import shutil
import tarfile
import tempfile

from datacache.bundle_store import file_lock, hash_file, list_tree, open_regular, validate_relative_name

from .artifacts import ArtifactStatus, data_path
from .optional_backend import sha256_file


PROGRAMS = {program.lower(): program for program in (
    "netMHC", "netMHCpan", "netMHCIIpan", "netMHCcons", "netMHCstabpan", "netChop")}
VERSION = re.compile(r"(\d+)\.(\d+)([a-z]?)")
RECEIPT = "installation.json"


@dataclass(frozen=True)
class DTUInstallation(ArtifactStatus):
    """Installed DTU software and the provenance of its local archives."""

    archive_sha256: str
    data_archive_sha256: str
    source_url: str
    install_path: str
    platform: str

    def recovery_instructions(self):
        """Keep both recovery commands scoped to this verified release and store."""
        if self.status != "ready":
            return self.detail
        # The store is <data-dir>/artifacts/dtu/<tool>/<version>.
        options = ["--version", self.version, "--data-dir", str(Path(self.install_path).parents[3])]
        remove = shlex.join(["mhctools", "uninstall", self.name, *options])
        data = ["--data-archive", "DATA_ARCHIVE"] if self.data_archive_sha256 else []
        install = shlex.join(["mhctools", "install", self.name, "ARCHIVE", *data, *options])
        return (f"Inspect {self.install_path} and restore the original files if possible. "
                f"To replace this release, back it up, stop processes using it, then run "
                f"`{remove}` followed by `{install}` with your licensed archive paths.")


def installation_directory(name, data_dir):
    if name not in PROGRAMS:
        raise ValueError("Expected a DTU tool: %s" % ", ".join(PROGRAMS))
    path = data_path(data_dir)
    for part in ("artifacts", "dtu", name):
        path /= part
        if path.is_symlink():
            raise ValueError("Refusing symlink in DTU store: %s" % path)
    return path


def version_key(version):
    match = VERSION.fullmatch(version)
    if not match:
        raise ValueError("Invalid DTU version %r (expected e.g. 4.2c)" % version)
    major, minor, suffix = match.groups()
    return int(major), int(minor), suffix


def host_platform(name):
    # The NetChop adapter also runs these same binaries inside its i386 container.
    if name == "netchop":
        return "Linux_i386"
    machine = {"aarch64": "arm64", "amd64": "x86_64"}.get(
        platform.machine().lower(), platform.machine())
    return "%s_%s" % (platform.system(), machine)


def extract_distribution(archive, destination, name, *, data_only=False):
    """Stream one bounded tar into private staging, never following archive links.

    DTU ships executables and internal data and architecture links, which
    datacache.install_archive deliberately does not preserve. Reconstruct
    only those two known links after all archive writes are complete.
    """
    seen = set()
    root = None
    size = 0
    with os.fdopen(open_regular(Path(archive).expanduser()), "rb") as source:
        before = os.fstat(source.fileno())
        digest = hashlib.file_digest(source, "sha256").hexdigest()
        source.seek(0)
        try:
            with tarfile.open(fileobj=source, mode="r|*") as tar:
                for member in tar:
                    path = member.name.removeprefix("./")
                    if member.isdir() and path in ("", "."):
                        continue
                    validate_relative_name(path, portable_names=False)
                    top = path.split("/")[0]
                    if root is None:
                        root = top
                        if data_only:
                            if root != "data":
                                raise ValueError("Expected data/ in the separate data archive")
                        elif (not root.lower().startswith(name + "-") or
                              not VERSION.fullmatch(root[len(name) + 1:])):
                            raise ValueError("Expected %s-<version>/, found %r" % (name, root))
                    if top != root or path.casefold() in seen:
                        raise ValueError("Unexpected root or duplicate archive member: %s" % path)
                    seen.add(path.casefold())
                    size += member.size
                    if len(seen) > 200_000 or size > 8 * 1024**3 or member.size < 0:
                        raise ValueError("DTU archive exceeds size or file count limit")
                    target = destination / path
                    if member.isdir():
                        target.mkdir(parents=True, exist_ok=True)
                    elif member.isfile() and not member.issparse():
                        target.parent.mkdir(parents=True, exist_ok=True)
                        content = tar.extractfile(member)
                        if content is None:
                            raise ValueError("Unreadable archive member: %s" % path)
                        with content, target.open("xb") as output:
                            shutil.copyfileobj(content, output, length=1024 * 1024)
                        target.chmod(0o700 if member.mode & 0o111 else 0o600)
                    elif not data_only and member.issym():
                        system = host_platform(name)
                        if path == f"{root}/{system}/data" and member.linkname == "../data":
                            continue
                        if (system == "Linux_arm64" and path == f"{root}/Linux_aarch64"
                                and member.linkname == "Linux_arm64"):
                            continue
                        raise ValueError("Unexpected DTU archive link: %s" % path)
                    else:
                        raise ValueError("Unsupported archive link or special file: %s" % path)
        except (tarfile.TarError, EOFError) as error:
            raise ValueError("Invalid DTU tar archive: %s" % error) from error
        after = os.fstat(source.fileno())
        if (before.st_size, before.st_mtime_ns) != (after.st_size, after.st_mtime_ns):
            raise ValueError("DTU archive changed during installation")
    if not root:
        raise ValueError("Empty DTU archive")
    return destination / root, digest


def check_executable(path, target):
    """Check permissions and script or native binary headers without executing code."""
    if not path.is_file() or path.is_symlink() or not os.access(path, os.X_OK):
        raise ValueError("Missing or non-executable DTU program: %s" % path)
    with path.open("rb") as stream:
        header = stream.read(64)
    if header.startswith(b"#!") and header[2:].strip():
        return
    if header.startswith(b"\x7fELF") and len(header) >= 20:
        machine = {3: "i386", 62: "x86_64", 183: "arm64"}.get(
            int.from_bytes(header[18:20], "little"))
        if machine and target == "Linux_" + machine:
            return
    if header.startswith(b"\xcf\xfa\xed\xfe"):
        machine = {0x1000007: "x86_64", 0x100000c: "arm64"}.get(
            int.from_bytes(header[4:8], "little"))
        if machine and target == "Darwin_" + machine:
            return
    raise ValueError("Invalid executable or incompatible platform for %s: %s" % (target, path))


def distribution_layout(name, root):
    """Validate the selected DTU layout and return launcher, program and model data."""
    program = PROGRAMS[name]
    target = host_platform(name)
    version = root.name.split("-")[1]
    launcher = root / program
    data = root / "data"
    if name == "netchop":
        launcher = binary = root / "bin" / program
        for helper in ("clepred", "fasta2pep", "nnlinplayer", "seq2hmm", "seq2inp"):
            check_executable(root / "bin" / helper, target)
        for model in ("Cterm.3.0", "20S.3.0"):
            if not (root / "etc" / model).is_dir():
                raise ValueError("Missing NetChop model: %s" % model)
        data = root / "etc"
    elif name == "netmhciipan" and (root / ("NetMHCIIpan-%s.pl" % version)).is_file():
        # 3.x and 4.0 use a Perl entry point with native platform helpers.
        binary = root / ("NetMHCIIpan-%s.pl" % version)
        check_executable(root / target / "bin" / "mhcfsa2psseq", target)
    elif name == "netmhccons":
        binary = root / ("NetMHCcons-%s.pl" % version)
        check_executable(root / "bin" / ("mhcfsa2psseq." + target), target)
    elif name == "netmhc" and version == "3.4":
        launcher = root / "netMHC-3.4"
        binary = root / "netMHC.py"
        check_executable(root / "bin" / target / "epipred3.0", target)
        data = root / "etc"
    else:
        directory = root / target / "bin"
        if not directory.is_dir():
            raise ValueError("Missing platform directory %s/bin for %s" % (target, program))
        names = {name, name + "-" + version}
        candidates = [p for p in directory.iterdir() if p.name.lower() in names]
        if len(candidates) != 1:
            raise ValueError("Expected one %s executable in %s" % (program, directory))
        binary = candidates[0]
        if not data.exists():
            data = root / target / "data"
    check_executable(launcher, target)
    check_executable(binary, target)
    if not data.is_dir() or not any(
            p.name != "version" and p.is_file() and p.stat().st_size for p in data.rglob("*")):
        raise ValueError("Missing model data for %s. Supply the matching --data-archive." % name)
    return launcher, binary, data


def distribution_version(name, archive, root, data):
    """Reconcile DTU package suffixes with the release encoded inside the archive."""
    version = root.name.split("-")[1]
    label = re.match(r"(net\w+)-(\d+\.\d+[a-z]?)(?=\.|$)", Path(archive).name, re.I)
    versions = [version]
    if label:
        if label[1].lower() in PROGRAMS and label[1].lower() != name:
            raise ValueError("DTU archive name conflicts with selected tool")
        versions.append(label[2].lower())
        system = re.search(r"\.(Linux|Darwin)(?=[._])", Path(archive).name)
        if system and not host_platform(name).startswith(system[1] + "_"):
            raise ValueError("Incompatible archive platform: %s" % system[1])
    if (data / "version").is_file():
        with (data / "version").open(encoding="ascii", errors="replace") as stream:
            match = re.search(r"(\w+)\s+version\s+(\d+\.\d+[a-z]?)\b", stream.read(4096), re.I)
        if not match or match[1].lower() != name:
            raise ValueError("Unexpected DTU tool in data/version for %s" % name)
        versions.append(match[2].lower())
    if (len({version_key(v)[:2] for v in versions}) != 1 or
            len({v for v in versions if v[-1].isalpha()}) > 1):
        raise ValueError("Conflicting DTU versions: %s" % ", ".join(versions))
    return max(versions, key=version_key)


def configure_launcher(name, root, launcher):
    """Keep the supplied script intact and relocate only the locally used copy."""
    if name == "netchop":
        return launcher
    if launcher.stat().st_size > 1024**2:
        raise ValueError("Invalid DTU launcher script")
    text = launcher.read_text(encoding="latin-1")
    if not text.startswith("#!"):
        raise ValueError("Expected a DTU launcher script")
    # DTU's installation instructions require changing the build machine's
    # home directory. Use tcsh's script path so no user path becomes code.
    text = re.sub(r"(?m)^[ \t]*setenv[ \t]+(NMHOME|NCHOME)[ \t]+.*$",
                  r'setenv \1 "$0:h/../' + root.name + '"', text)
    if "tcsh" in text.splitlines()[0]:
        # Keep path variables a single word, including in tcsh's -x test.
        text = re.sub(
            r'(?<!")(\$(?:NMHOME|NCHOME|NETMHC\w*|NetMHCIIpanPLAT))\b(?!:)',
            r'\1:q', text)
    if name in ("netmhccons", "netmhcstabpan"):
        for variable, program in (("NETMHCpan_env", "netMHCpan-2.8"),
                                  ("NETMHC_env", "netMHC-3.4"), ("PICKPOCKET_env", "PickPocket")):
            text = re.sub(r"(?m)^setenv\s+" + variable + r"\s+.*$",
                          "setenv %s `which %s`" % (variable, program), text)
    if name == "netmhcstabpan":
        # Resolve netMHCpan-2.8 without noisy tcsh `which` errors and omit the
        # dangling `-affpred` flag when it is absent (#998).
        text = re.sub(
            r"(?m)^set\s+NetMHCpan\s*=.*$",
            "set NetMHCpan = `sh -c 'command -v netMHCpan-2.8 2>/dev/null || true'`",
            text,
        )
        text = re.sub(
            r"(?m)^([ \t]*)(\$NETMHCstabpan(?::q)?/bin/netMHCstabpan\b.*?)"
            r"[ \t]+-affpred[ \t]+\$NetMHCpan(?::q)?[ \t]*$",
            (
                r'\1if ( "$NetMHCpan" != "" ) then\n'
                r'\1   \2 -affpred $NetMHCpan:q\n'
                r'\1else\n'
                r'\1   \2\n'
                r'\1endif'
            ),
            text,
        )
    path = root.parent / "bin" / PROGRAMS[name]
    path.parent.mkdir()
    path.write_text(text, encoding="latin-1")
    path.chmod(0o700)
    return path


def distribution_inventory(root, system):
    """Record relative file metadata and the layout digest used since 4.33.1."""
    links = {}
    if (root / system).is_dir() and (root / "data").is_dir():
        links[system + "/data"] = "../data"
    if system == "Linux_arm64" and (root / system).is_dir():
        links["Linux_aarch64"] = system
    listing = list_tree(root, ignore=links, portable_names=False)
    for path, destination in links.items():
        if not (root / path).is_symlink() or os.readlink(root / path) != destination:
            raise ValueError("Missing or modified DTU link: %s" % (root / path))
    files = {}
    for name, path in listing.files.items():
        info = path.stat(follow_symlinks=False)
        files[name] = [info.st_size, bool(info.st_mode & 0o111)]
    layout = [(name, *metadata, None) for name, metadata in files.items()]
    return hashlib.sha256(json.dumps([links, layout]).encode()).hexdigest(), files


def layout_difference(expected, actual):
    """Report one concrete mismatch without dumping an entire model directory."""
    if isinstance(expected, dict):
        for name, metadata in expected.items():
            if name not in actual:
                return f"Missing DTU file {name}"
            if metadata != actual[name] and isinstance(metadata, list) and len(metadata) == 2:
                size, executable = actual[name]
                if metadata[0] != size:
                    return f"DTU file {name} has {size} bytes, expected {metadata[0]}"
                return f"DTU file {name} changed executable permission (executable={executable})"
        for name in actual:
            if name not in expected:
                return f"Unexpected DTU file {name}"
    return "DTU file names, sizes, executable permissions or links differ from installation.json"


def installation_receipt(name, directory):
    """Verify ownership and executable identities, including before removal."""
    if directory.is_symlink() or not directory.is_dir():
        raise ValueError("Expected a managed DTU directory: %s" % directory)
    path = directory / RECEIPT
    try:
        with os.fdopen(open_regular(path), "r") as handle:
            receipt = json.load(handle)
    except (OSError, ValueError) as error:
        raise ValueError(
            f"Cannot verify the DTU receipt {path} ({error}). Restore the original receipt "
            "from backup or install the licensed archive in a separate --data-dir.") from error
    if not isinstance(receipt, dict) or receipt.get("name") != name or (
            receipt.get("manager") != "mhctools" or receipt.get("version") != directory.name or
            receipt.get("install_path") != str(directory) or not receipt.get("source_url")):
        raise ValueError(f"Invalid DTU installation receipt {path}. Restore the original receipt from backup.")
    for field in ("archive_sha256", "launcher_sha256", "binary_sha256", "data_archive_sha256"):
        if field == "data_archive_sha256" and receipt.get(field) == "":
            continue
        if not re.fullmatch("[0-9a-f]{64}", str(receipt.get(field, ""))):
            raise ValueError("Invalid %s in %s" % (field, directory))
    if receipt.get("platform") != host_platform(name):
        raise ValueError("Incompatible platform in %s" % directory)
    if not isinstance(receipt.get("data"), str) or not re.fullmatch(
            re.escape(name) + r"-\d+\.\d+[a-z]?/(?:[^/]+/)?(?:data|etc)", receipt["data"], re.I):
        raise ValueError("Missing data directory in %s" % directory)
    data = directory / validate_relative_name(receipt["data"])
    if data.resolve() != data or not data.is_dir():
        raise ValueError(f"Missing or invalid DTU data directory: {data}. "
                         "Restore the original directory before removal or reinstall.")
    for key in ("launcher", "binary"):
        relative = validate_relative_name(receipt.get(key))
        path = directory / relative
        if path.resolve() != path or not path.is_file() or not os.access(path, os.X_OK) or (
                sha256_file(path) != receipt[key + "_sha256"]):
            raise ValueError(f"Missing or modified DTU executable: {path}. Restore the original "
                             "executable and permissions from backup or install in a separate --data-dir.")
    installation = DTUInstallation(
        name=name, manager="mhctools", status="ready", version=directory.name,
        software_version=directory.name, model_name=name,
        archive_sha256=receipt["archive_sha256"], data_archive_sha256=receipt["data_archive_sha256"],
        install_path=str(directory), platform=receipt["platform"], source_url=receipt["source_url"],
        path=str(directory / receipt["launcher"]), fetchable=False,
        detail="Installed from a local DTU archive")
    return installation, receipt


def read_installation(name, directory, *, staged_receipt=None):
    """Validate the installed layout without reading model weights."""
    installation, receipt = installation_receipt(name, directory)
    if staged_receipt is not None and any(
            staged_receipt[key] != receipt[key] for key in ("archive_sha256", "data_archive_sha256")):
        raise FileExistsError(
            f"Different archive already installed for {name} {directory.name}. "
            f"Check the selected tool and data archives. {installation.recovery_instructions()}")
    root = directory / Path(receipt["data"]).parts[0]
    try:
        fingerprint, files = distribution_inventory(root, installation.platform)
        if staged_receipt is not None and fingerprint != staged_receipt["layout_sha256"]:
            raise ValueError(layout_difference(staged_receipt["files"], files))
        if "layout_sha256" not in receipt:
            # Releases installed before 4.33.1 only recorded the data directory.
            distribution_layout(name, root)
        elif fingerprint != receipt["layout_sha256"]:
            raise ValueError(layout_difference(receipt.get("files"), files))
    except (OSError, ValueError) as error:
        raise ValueError(f"{error}. {installation.recovery_instructions()}") from error
    return installation


def release_directories(name, data_dir):
    """Select releases in version order before checking individual installations."""
    store = installation_directory(name, data_dir)
    if not store.exists():
        return []
    releases = (p for p in store.iterdir() if VERSION.fullmatch(p.name))
    return sorted(releases, key=lambda p: version_key(p.name), reverse=True)


def dtu_installations(name, data_dir=None):
    """List managed releases of a DTU tool in descending version order.

    Parameters
    ----------
    name : str
        DTU tool name, for example netmhcpan.
    data_dir : path-like, optional
        MHCTools data directory.

    Returns
    -------
    list of DTUInstallation
        Local releases, including invalid ones and those shadowed by PATH.
    """
    return list(iter_dtu_installations(name.lower(), data_dir))


def iter_dtu_installations(name, data_dir):
    """Check releases on demand so default discovery only scans the newest tree."""
    for directory in release_directories(name, data_dir):
        try:
            yield read_installation(name, directory)
        except (OSError, RuntimeError, ValueError) as error:
            yield DTUInstallation(
                name=name, manager="mhctools", status="invalid", version=directory.name,
                path="", install_path=str(directory), fetchable=False,
                archive_sha256="", data_archive_sha256="", platform="", source_url="",
                detail=f"Invalid {name} {directory.name} installation: {error}")


def managed_executable(program_name, data_dir=None):
    """Return an installed launcher matching a generic or version-specific command."""
    name, _, requested = program_name.lower().partition("-")
    if name not in PROGRAMS or (requested and not VERSION.fullmatch(requested)):
        return None
    for directory in release_directories(name, data_dir):
        if not requested or directory.name == requested or (
                requested[-1].isdigit() and version_key(requested)[:2] == version_key(directory.name)[:2]):
            return read_installation(name, directory).path
    return None


def predictor_command(program_name):
    """Prefer explicit paths and PATH, then the exact bundle command and the DTU store."""
    if (not program_name.startswith("net") or os.path.dirname(program_name)
            or shutil.which(program_name)):
        return program_name
    bundle = os.getenv("NETMHC_BUNDLE_HOME")
    if bundle and program_name.partition("-")[0] in ("netMHCpan", "netMHCIIpan"):
        launcher = shutil.which(str(Path(bundle).expanduser() / "bin" / program_name))
        if launcher:
            return launcher
    return managed_executable(program_name) or program_name


def install(name, archive, *, version=None, data_archive=None, data_dir=None):
    """Install an already licensed DTU tar archive without starting a program.

    Parameters
    ----------
    name : str
        NetMHC, NetMHCpan, NetMHCIIpan, NetMHCcons, NetMHCstabpan or NetChop.
    archive : path-like
        Local tool distribution obtained directly from DTU.
    version : str, optional
        Require an exact package version, including any letter suffix.
    data_archive : path-like, optional
        Separate local tar containing the matching data directory.
    data_dir : path-like, optional
        MHCTools data directory.

    Returns
    -------
    DTUInstallation
        Published installation with executable path and archive digests.
    """
    name = name.lower()
    store = installation_directory(name, data_dir)
    if version is not None:
        version_key(version)
    store.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".install-", dir=store) as staging:
        tree = Path(staging)
        root, digest = extract_distribution(archive, tree, name)
        data_digest = ""
        if data_archive is not None:
            if (root / "data").exists():
                raise ValueError("Distribution already includes data/")
            _, data_digest = extract_distribution(data_archive, root, name, data_only=True)
        launcher, binary, data = distribution_layout(name, root)
        release = distribution_version(name, archive, root, data)
        if version is not None and release != version:
            raise ValueError("Requested %s but archive contains %s" % (version, release))
        target = store / release
        system = host_platform(name)
        platform_dir = root / system
        if platform_dir.is_dir() and data == root / "data":
            (platform_dir / "data").symlink_to("../data", target_is_directory=True)
        if platform_dir.is_dir() and system == "Linux_arm64":
            # DTU names the directory arm64 but the launcher uses uname -m.
            (root / "Linux_aarch64").symlink_to("Linux_arm64", target_is_directory=True)
        launcher = configure_launcher(name, root, launcher)
        service = PROGRAMS[name][0].upper() + PROGRAMS[name][1:]
        major, minor, _ = version_key(release)
        fingerprint, files = distribution_inventory(root, system)
        receipt = dict(
            name=name, version=release, manager="mhctools", platform=system,
            data=str(data.relative_to(tree)),
            layout_sha256=fingerprint, files=files,
            archive_sha256=digest, data_archive_sha256=data_digest, install_path=str(target),
            source_url=f"https://services.healthtech.dtu.dk/services/{service}-{major}.{minor}/",
            launcher=str(launcher.relative_to(tree)), launcher_sha256=sha256_file(launcher),
            binary=str(binary.relative_to(tree)), binary_sha256=sha256_file(binary))
        (tree / RECEIPT).write_text(json.dumps(receipt, separators=(",", ":")) + "\n")
        with file_lock(store / ".lock", private=True):
            if target.exists() or target.is_symlink():
                current = read_installation(name, target, staged_receipt=receipt)
                for relative in files:
                    installed = target / root.name / relative
                    if hash_file(installed).sha256 != hash_file(root / relative).sha256:
                        raise ValueError(f"DTU file {installed} differs from the supplied archive. "
                                         f"{current.recovery_instructions()}")
                return current
            tree.rename(target)
            return read_installation(name, target)


def uninstall(name, version, *, data_dir=None):
    """Remove one exact managed DTU release, leaving manual installations alone.

    Parameters
    ----------
    name : str
        DTU tool name.
    version : str
        Exact installed version.
    data_dir : path-like, optional
        MHCTools data directory.

    Returns
    -------
    DTUInstallation
        Record of the removed installation.
    """
    name = name.lower()
    store = installation_directory(name, data_dir)
    version_key(version)
    target = store / version
    if not target.is_dir():
        raise FileNotFoundError("No managed installation of %s %s" % (name, version))
    with tempfile.TemporaryDirectory(prefix=".remove-", dir=store) as staging:
        with file_lock(store / ".lock", private=True):
            current, _ = installation_receipt(name, target)
            target.rename(Path(staging) / version)
        return current
