"""Small, non-proprietary fixtures matching the layout of DTU distributions."""

import hashlib
import io
import json
from pathlib import Path
import shlex
import subprocess
import tarfile

import pytest

from mhctools import (
    NetChop, NetMHCpan, NetMHCpan42, artifact_status, dtu_installations, fetch,
    install, integration_status, resolve_netmhcpan, uninstall,
)
from mhctools.base_commandline_predictor import BaseCommandlinePredictor
from mhctools.cli.script import main
from mhctools.dtu import PROGRAMS, host_platform, predictor_command


@pytest.fixture
def store(tmp_path, monkeypatch):
    cache = tmp_path / "local tools"
    monkeypatch.setenv("MHCTOOLS_DATA_DIR", str(cache))
    monkeypatch.setenv("PATH", str(tmp_path))
    for variable in ("NETMHC_BUNDLE_HOME", "NETMHCPAN_EXECUTABLE", "NETCHOP_HOME"):
        monkeypatch.delenv(variable, raising=False)
    return cache


@pytest.mark.parametrize("variable,layout", [
    ("NETCHOP_HOME", "bin/netChop"),
    ("NETMHC_BUNDLE_HOME", "netchop-3.1/bin/netChop"),
])
def test_netchop_home_requires_directory(store, tmp_path, monkeypatch, capsys, variable, layout):
    root = tmp_path / "install"
    launcher = root / layout
    launcher.parent.mkdir(parents=True)
    launcher.touch(mode=0o755)
    monkeypatch.setenv(variable, str(launcher))
    status = artifact_status("netchop")
    assert status.status == "missing" and not status.path
    assert variable in status.detail and layout in status.detail
    with pytest.raises(RuntimeError, match=variable):
        fetch("netchop")
    with pytest.raises(FileNotFoundError, match=variable):
        NetChop(execution="native")
    assert main(["predictors", "netchop", "--check", "located", "--strict", "--json"]) == 1
    report, = json.loads(capsys.readouterr().out)
    assert not report["located"] and report["detail"] == status.detail

    monkeypatch.setenv(variable, str(root))
    assert fetch("netchop").path == NetChop(execution="native").program_name == str(launcher)
    assert integration_status("netchop", check="located").located
    launcher.chmod(0o644)
    assert artifact_status("netchop").status == "missing"


def test_netchop_explicit_root_blocks_substitution(store, tmp_path, monkeypatch):
    launcher = tmp_path / "bin" / "netChop"
    launcher.parent.mkdir()
    launcher.touch(mode=0o755)
    monkeypatch.setenv("PATH", str(launcher.parent))
    monkeypatch.setenv("NETMHC_BUNDLE_HOME", str(launcher))
    assert fetch("netchop").path == NetChop(execution="native").program_name == str(launcher)
    monkeypatch.setenv("NETCHOP_HOME", str(launcher))
    assert artifact_status("netchop").status == "missing"
    with pytest.raises(FileNotFoundError, match="NETCHOP_HOME"):
        NetChop(execution="native")
    assert NetChop(netchop_dir=tmp_path, execution="native").program_name == str(launcher)


def test_netchop_standalone_path_requires_native_execution(store, tmp_path, monkeypatch):
    launcher = tmp_path / "netChop"
    launcher.touch(mode=0o755)
    monkeypatch.setattr("mhctools.netchop.default_netchop_execution", lambda: "native")
    assert fetch("netchop").path == NetChop().program_name == str(launcher)
    monkeypatch.setattr("mhctools.netchop.default_netchop_execution", lambda: "container")
    assert not integration_status("netchop", check="located").located
    with pytest.raises(FileNotFoundError, match="bin/netChop"):
        NetChop()


def write_tar(path, files):
    with tarfile.open(path, "w:gz") as tar:
        for key, value in files.items():
            if isinstance(value, tarfile.TarInfo):
                tar.addfile(value)
            else:
                info = tarfile.TarInfo(key)
                info.mode = 0o755 if value.startswith(b"#!") else 0o644
                info.size = len(value)
                tar.addfile(info, io.BytesIO(value))
    return path


def tool_files(name="netmhcpan", version="4.2c"):
    program = PROGRAMS[name]
    base_version = version.rstrip("abcdefghijklmnopqrstuvwxyz")
    root = f"{program}-{base_version}"
    target = host_platform(name)
    script = f"#!/bin/sh\necho '# {program} version {version}'\n".encode()
    if name == "netchop":
        files = {}
        for tool in ("netChop", "clepred", "fasta2pep", "nnlinplayer", "seq2hmm", "seq2inp"):
            files[f"{root}/bin/{tool}"] = script
        for model in ("Cterm.3.0", "20S.3.0"):
            files[f"{root}/etc/{model}/model"] = b"fixture"
        return files
    files = {f"{root}/data/matrices/sample": b"fixture"}
    files[f"{root}/{program}"] = script
    if name == "netmhccons":
        files[f"{root}/NetMHCcons-1.1.pl"] = script
        files[f"{root}/bin/mhcfsa2psseq.{target}"] = script
    else:
        files[f"{root}/data/version"] = f"{program} version {version}\n".encode()
        files[f"{root}/{target}/bin/{program}"] = script
        link = tarfile.TarInfo(f"{root}/{target}/data")
        link.type = tarfile.SYMTYPE
        link.linkname = "../data"
        files[link.name] = link
    return files


@pytest.mark.parametrize("name,version", [
    ("netmhcpan", "4.2c"), ("netmhciipan", "4.3e"), ("netmhc", "4.0"),
    ("netmhccons", "1.1"), ("netmhcstabpan", "1.0"), ("netchop", "3.1")])
def test_install_inventory_and_removal(store, tmp_path, name, version):
    archive = write_tar(tmp_path / "licensed.tar.gz", tool_files(name, version))
    installed = install(name, archive, version=version)
    assert install(name, archive) == installed == artifact_status(name) == fetch(name)
    assert installed.manager == "mhctools" and installed.status == "ready"
    assert installed.version == installed.software_version == version
    assert installed.archive_sha256 == hashlib.sha256(archive.read_bytes()).hexdigest()
    assert not installed.weights_sha256 and not installed.weights_version
    assert installed.source_url.startswith("https://services.healthtech.dtu.dk/services/")
    assert Path(installed.path).is_relative_to(store)
    if name == "netchop":
        assert NetChop(execution="native").program_name == installed.path
    else:
        assert predictor_command(PROGRAMS[name]) == installed.path
        assert integration_status(name).runnable
    assert uninstall(name, version) == installed
    assert not Path(installed.install_path).exists()
    assert archive.is_file()
    assert artifact_status(name).status == "missing"


def test_netchop_managed_install_survives_invalid_bundle_hint(store, tmp_path, monkeypatch):
    archive = write_tar(tmp_path / "licensed.tar.gz", tool_files("netchop", "3.1"))
    installed = install("netchop", archive)
    monkeypatch.setenv("NETMHC_BUNDLE_HOME", str(archive))
    assert fetch("netchop").path == NetChop(execution="native").program_name == installed.path
    monkeypatch.setenv("NETCHOP_HOME", str(archive))
    assert not integration_status("netchop", check="located").located
    with pytest.raises(FileNotFoundError, match="NETCHOP_HOME"):
        NetChop(execution="native")


def test_cli_versions_manual_precedence_and_rollback(store, tmp_path, monkeypatch, capsys):
    older = install("netmhcpan", write_tar(tmp_path / "old.tar", tool_files(version="4.1b")))
    archive = write_tar(tmp_path / "new.tar", tool_files())
    main(["install", "netmhcpan", str(archive), "--json"])
    current = json.loads(capsys.readouterr().out)
    assert artifact_status("netmhcpan").to_dict() == current
    monkeypatch.setattr(BaseCommandlinePredictor, "_determine_supported_alleles",
                        staticmethod(lambda *args: ["HLA-A*02:01"]))
    for cls in (NetMHCpan, NetMHCpan42):
        assert cls(alleles=["HLA-A*02:01"]).program_name == current["path"]
    assert predictor_command("netMHCpan-4.1") == older.path
    assert predictor_command("netMHCpan-2.8") == "netMHCpan-2.8"
    manual = tmp_path / "netMHCpan"
    manual.write_text("#!/bin/sh\nexit 0\n")
    manual.chmod(0o755)
    assert artifact_status("netmhcpan").manager == "manual"
    assert resolve_netmhcpan() == str(manual)
    main(["ls", "netmhcpan", "--versions", "--json"])
    assert json.loads(capsys.readouterr().out) == [current, older.to_dict()]
    main(["uninstall", "netmhcpan", "--version", "4.2c"])
    assert manual.is_file()
    monkeypatch.setenv("PATH", "")
    assert resolve_netmhcpan() == older.path
    monkeypatch.setenv("NETMHCPAN_EXECUTABLE", str(tmp_path / "missing"))
    assert not resolve_netmhcpan()
    assert artifact_status("netmhcpan").status == "missing"


@pytest.mark.parametrize("damage", ["missing", "truncated", "changed", "legacy"])
def test_install_checks_the_actual_model_files(store, tmp_path, damage):
    files = tool_files()
    if damage != "legacy":
        files["netMHCpan-4.2/data/matrices/other"] = b"another model"
    archive = write_tar(tmp_path / "tool.tar", files)
    installed = install("netmhcpan", archive)
    directory = Path(installed.install_path)
    sample = directory / "netMHCpan-4.2/data/matrices/sample"
    if damage == "legacy":
        receipt = directory / "installation.json"
        record = json.loads(receipt.read_text())
        del record["layout_sha256"]
        del record["files"]
        receipt.write_text(json.dumps(record))
        assert artifact_status("netmhcpan") == installed
    if damage in ("missing", "legacy"):
        sample.unlink()
    else:
        sample.write_bytes(b"changed" if damage == "changed" else b"")
    if damage != "changed":
        status = artifact_status("netmhcpan")
        assert status.status == "invalid" and not status.path
        assert not integration_status("netmhcpan").runnable
        with pytest.raises(RuntimeError, match="uninstall"):
            fetch("netmhcpan")
    with pytest.raises(ValueError, match="mhctools uninstall netmhcpan --version 4.2c") as exc:
        install("netmhcpan", archive)
    assert "data/matrices/sample" in str(exc.value)
    if damage == "truncated":
        assert "0 bytes, expected 7" in str(exc.value)
    assert directory.is_dir()
    uninstall("netmhcpan", "4.2c")
    assert install("netmhcpan", archive) == installed
    assert sample.read_bytes() == b"fixture"


def test_recovery_commands_only_touch_the_selected_store(store, tmp_path, capsys):
    other = tmp_path / "user's custom store"
    archive = write_tar(tmp_path / "tool.tar", tool_files())
    default = install("netmhcpan", archive)
    selected = install("netmhcpan", archive, data_dir=other)
    sample = Path(selected.install_path) / "netMHCpan-4.2/data/matrices/sample"
    sample.unlink()
    assert main(["predictors", "netmhcpan", "--data-dir", str(other), "--strict", "--json"]) == 1
    row, = json.loads(capsys.readouterr().out)
    detail = row["detail"]
    assert "Missing DTU file data/matrices/sample" in detail
    assert detail == artifact_status("netmhcpan", data_dir=other).detail
    remove, reinstall = [shlex.split(command) for command in detail.split("`")[1::2]]
    assert remove[:2] == ["mhctools", "uninstall"] and reinstall[:2] == ["mhctools", "install"]
    main(remove[1:])
    assert not Path(selected.install_path).exists()
    assert artifact_status("netmhcpan") == default
    main([str(archive) if arg == "ARCHIVE" else arg for arg in reinstall[1:]])
    assert sample.read_bytes() == b"fixture"
    assert artifact_status("netmhcpan", data_dir=other) == selected


def test_older_layout_digest_receipt_can_be_diagnosed_with_the_original_archive(store, tmp_path):
    archive = write_tar(tmp_path / "tool.tar", tool_files())
    installed = install("netmhcpan", archive)
    directory = Path(installed.install_path)
    path = directory / "installation.json"
    receipt = json.loads(path.read_text())
    del receipt["files"]
    path.write_text(json.dumps(receipt))
    assert artifact_status("netmhcpan") == installed
    (directory / "netMHCpan-4.2/data/matrices/sample").unlink()
    assert "differ from installation.json" in artifact_status("netmhcpan").detail
    with pytest.raises(ValueError, match="Missing DTU file data/matrices/sample"):
        install("netmhcpan", archive)


@pytest.mark.parametrize("damage", ["launcher", "receipt", "malformed"])
@pytest.mark.parametrize("newest", [False, True])
def test_invalid_dtu_release_is_isolated_without_downgrading(
        store, tmp_path, capsys, damage, newest):
    old = install("netmhcpan", write_tar(tmp_path / "old.tar", tool_files(version="4.1b")))
    new = install("netmhcpan", write_tar(tmp_path / "new.tar", tool_files()))
    broken, healthy = (new, old) if newest else (old, new)
    receipt = Path(broken.install_path) / "installation.json"
    if damage == "launcher":
        Path(broken.path).unlink()
    elif damage == "receipt":
        receipt.unlink()
    else:
        receipt.write_text("{")
    assert predictor_command("netMHCpan-" + healthy.version) == healthy.path
    with pytest.raises((OSError, ValueError)):
        predictor_command("netMHCpan-" + broken.version)
    with pytest.raises((OSError, ValueError)):
        uninstall("netmhcpan", broken.version)
    if newest:
        with pytest.raises((OSError, ValueError)):
            resolve_netmhcpan()
    else:
        assert resolve_netmhcpan() == healthy.path
    main(["ls", "netmhcpan", "--versions", "--json"])
    versions = json.loads(capsys.readouterr().out)
    assert [s["version"] for s in versions] == ["4.2c", "4.1b"]
    invalid = versions[0 if newest else 1]
    assert invalid["status"] == "invalid" and broken.version in invalid["detail"]
    assert not invalid["path"] and not invalid["archive_sha256"]
    assert str(broken.path if damage == "launcher" else receipt) in invalid["detail"]
    assert "backup" in invalid["detail"] and "mhctools uninstall" not in invalid["detail"]
    main(["ls", "netmhcpan", "calis", "--json"])
    selected, other = json.loads(capsys.readouterr().out)
    assert selected == versions[0] and other["status"] == "ready"
    result = main(["predictors", "netmhcpan", "calis", "--check", "located", "--strict", "--json"])
    selected, other = json.loads(capsys.readouterr().out)
    assert result == int(newest)
    assert selected["located"] is (not newest) and other["located"]


def test_split_package_and_explicit_data_directory(store, tmp_path):
    files = tool_files("netmhcstabpan", "1.0")
    data = {key.split("/", 1)[1]: files.pop(key) for key in list(files) if "/data/" in key}
    path = write_tar(tmp_path / "netMHCstabpan-1.0b.tar.gz", files)
    extra = write_tar(tmp_path / "data.tar.gz", data)
    other = tmp_path / "other"
    with pytest.raises(ValueError, match="data-archive"):
        install("netmhcstabpan", path, data_dir=other)
    installed = install("netmhcstabpan", path, data_dir=other, data_archive=extra)
    assert installed.version == "1.0b"
    assert installed.data_archive_sha256 == hashlib.sha256(extra.read_bytes()).hexdigest()
    assert not dtu_installations("netmhcstabpan")
    assert installed == artifact_status("netmhcstabpan", data_dir=other)
    assert integration_status("netmhcstabpan", data_dir=other).runnable
    (Path(installed.install_path) / "netMHCstabpan-1.0/data/matrices/sample").unlink()
    assert "--data-archive DATA_ARCHIVE" in artifact_status("netmhcstabpan", data_dir=other).detail


@pytest.mark.parametrize("invalid", [
    "traversal", "absolute", "hardlink", "symlink", "fifo", "link_target", "directory",
    "wrong_platform", "no_execute", "bad_header", "version", "tool", "missing_binary"])
def test_invalid_archives_never_publish_or_execute(store, tmp_path, invalid):
    files = tool_files()
    marker = tmp_path / "executed"
    files["netMHCpan-4.2/netMHCpan"] = f'#!/bin/sh\necho bad > "{marker}"\n'.encode()
    target = host_platform("netmhcpan")
    binary = f"netMHCpan-4.2/{target}/bin/netMHCpan"
    if invalid == "traversal":
        files["netMHCpan-4.2/../../outside"] = b"bad"
    elif invalid == "absolute":
        files[str(tmp_path / "outside")] = b"bad"
    elif invalid in ("hardlink", "symlink", "fifo"):
        entry = tarfile.TarInfo("netMHCpan-4.2/special")
        entry.type = {"symlink": tarfile.SYMTYPE, "hardlink": tarfile.LNKTYPE,
                      "fifo": tarfile.FIFOTYPE}[invalid]
        entry.linkname = "netMHCpan"
        files[entry.name] = entry
    elif invalid == "link_target":
        files[f"netMHCpan-4.2/{target}/data"].linkname = "../../outside"
    elif invalid == "directory":
        files["another-root/foreign"] = b"bad"
    elif invalid == "wrong_platform":
        files["netMHCpan-4.2/foreign/bin/netMHCpan"] = files.pop(binary)
    elif invalid == "no_execute":
        files[binary] = b"unusable"
    elif invalid == "bad_header":
        entry = tarfile.TarInfo(binary)
        entry.mode = 0o755
        files[binary] = entry
    elif invalid == "version":
        files["netMHCpan-4.2/data/version"] = b"NetMHCpan version 3.0"
    elif invalid == "tool":
        files["netMHCpan-4.2/data/version"] = b"NetMHCIIpan version 4.2"
    else:
        del files[binary]
    with pytest.raises(ValueError):
        install("netmhcpan", write_tar(tmp_path / "test.tar", files))
    assert dtu_installations("netmhcpan") == []
    assert not marker.exists() and not (tmp_path / "outside").exists()
    assert not list(store.rglob(".install-*"))


def test_refuse_overwrite_or_removal_outside_managed_install(store, tmp_path):
    archive = write_tar(tmp_path / "tool.tar", tool_files())
    with pytest.raises(ValueError, match="Requested"):
        install("netmhcpan", archive, version="4.2d")
    with pytest.raises(ValueError, match="Expected netmhcii"):
        install("netmhciipan", archive)
    old = install("netmhcpan", archive)
    changed = tool_files()
    changed["netMHCpan-4.2/data/matrices/sample"] = b"different"
    with pytest.raises(FileExistsError):
        install("netmhcpan", write_tar(tmp_path / "other.tar", changed))
    assert artifact_status("netmhcpan") == old
    with pytest.raises(ValueError):
        uninstall("netmhcpan", "../../")
    target = Path(old.install_path)
    foreign = target.with_name("4.3")
    foreign.symlink_to(target, target_is_directory=True)
    with pytest.raises(ValueError):
        uninstall("netmhcpan", "4.3")
    assert target.is_dir()
    Path(old.path).write_text("#!/bin/sh\nexit 1\n")
    with pytest.raises(ValueError, match="modified"):
        uninstall("netmhcpan", "4.2c")
    assert target.exists()


def test_cli_reports_invalid_archive_without_traceback(store, tmp_path, capsys):
    invalid = tmp_path / "invalid.tar"
    invalid.write_bytes(b"not an archive")
    with pytest.raises(SystemExit) as exc:
        main(["install", "netmhcpan", str(invalid)])
    assert exc.value.code == 2
    stderr = capsys.readouterr().err
    assert "Invalid DTU tar archive" in stderr and "Traceback" not in stderr


def test_netmhciipan_perl_distribution_with_platform_helper(store, tmp_path):
    files = tool_files("netmhciipan", "4.0")
    directory = "netMHCIIpan-4.0/%s/bin" % host_platform("netmhciipan")
    files[directory + "/mhcfsa2psseq"] = files.pop(directory + "/netMHCIIpan")
    files["netMHCIIpan-4.0/NetMHCIIpan-4.0.pl"] = b"#!/usr/bin/perl\nexit 0\n"
    installed = install("netmhciipan", write_tar(tmp_path / "legacy.tar", files))
    assert predictor_command("netMHCIIpan-4.0") == installed.path


def test_relocated_launcher_preserves_original_and_never_embeds_user_path(store, tmp_path):
    files = tool_files()
    original = (b"#! /bin/tcsh -f\nsetenv NMHOME /tools/src/netMHCpan-4.2\n"
                b"setenv NETMHCpan $NMHOME\nif ( ! -d $NETMHCpan/data ) exit 1\n")
    files["netMHCpan-4.2/netMHCpan"] = original
    installed = install("netmhcpan", write_tar(tmp_path / "tool.tar", files))
    root = Path(installed.install_path) / "netMHCpan-4.2"
    assert (root / "netMHCpan").read_bytes() == original
    assert '"$0:h/../netMHCpan-4.2"' in Path(installed.path).read_text()
    assert (root / installed.platform / "data").resolve() == root / "data"
    if Path("/bin/tcsh").exists():
        subprocess.run([installed.path], check=True, timeout=10)


def test_installation_rejects_conflicting_data_or_package_label(store, tmp_path):
    files = tool_files()
    with pytest.raises(ValueError, match="Conflicting"):
        install("netmhcpan", write_tar(tmp_path / "netMHCpan-4.2e.tar.gz", files))
    extra = write_tar(tmp_path / "data.tar", {
        "data/version": b"NetMHCpan version 4.1", "data/matrices/sample": b"fixture"})
    del files["netMHCpan-4.2/data/version"]
    del files["netMHCpan-4.2/data/matrices/sample"]
    with pytest.raises(ValueError, match="Conflicting"):
        install("netmhcpan", write_tar(tmp_path / "program.tar", files), data_archive=extra)
    assert not dtu_installations("netmhcpan")


def test_linux_aarch64_launcher_selects_dtu_arm64_directory(store, tmp_path, monkeypatch):
    monkeypatch.setattr("mhctools.dtu.platform.system", lambda: "Linux")
    monkeypatch.setattr("mhctools.dtu.platform.machine", lambda: "aarch64")
    files = tool_files()
    files["netMHCpan-4.2/netMHCpan"] = (
        b"#! /bin/tcsh -f\nsetenv NMHOME /tools/src/netMHCpan-4.2\n"
        b"setenv\tAR\t`uname -m`\nsetenv NETMHCpan $NMHOME/Linux_$AR\n")
    alias = tarfile.TarInfo("netMHCpan-4.2/Linux_aarch64")
    alias.type = tarfile.SYMTYPE
    alias.linkname = "Linux_arm64"
    files[alias.name] = alias
    installed = install("netmhcpan", write_tar(tmp_path / "netMHCpan-4.2c.Linux_arm64.tar.gz", files))
    assert installed.platform == "Linux_arm64"
    root = Path(installed.install_path) / "netMHCpan-4.2"
    assert (root / "Linux_aarch64").resolve() == root / "Linux_arm64"
    assert (root / "Linux_aarch64/data/version").is_file()
    alias.linkname = "../outside"
    with pytest.raises(ValueError, match="Unexpected DTU archive link"):
        install("netmhcpan", write_tar(tmp_path / "invalid.tar", files))


def test_netmhcstabpan_launcher_guards_missing_netmhcpan_affpred(store, tmp_path):
    """Relocated netMHCstabpan launcher omits dangling -affpred when netMHCpan-2.8 is absent (#998)."""
    files = tool_files("netmhcstabpan", "1.0")
    target = host_platform("netmhcstabpan")
    files["netMHCstabpan-1.0/netMHCstabpan"] = (
        b"#! /bin/tcsh -f\n"
        b"setenv NMHOME /usr/cbs/bio/src/netMHCstabpan-1.0\n"
        b"set NetMHCpan = /usr/cbs/bio/bin/netMHCpan-2.8\n"
        b"setenv NETMHCstabpan $NMHOME/" + target.encode() + b"\n"
        b"if ( -x $NETMHCstabpan/bin/netMHCstabpan ) then\n"
        b"   $NETMHCstabpan/bin/netMHCstabpan $* -affpred $NetMHCpan\n"
        b"endif\n"
    )
    files[f"netMHCstabpan-1.0/{target}/bin/netMHCstabpan"] = (
        b"#!/bin/sh\n"
        b"printf 'ARGS:%s\\n' \"$*\"\n"
    )
    installed = install(
        "netmhcstabpan",
        write_tar(tmp_path / "netMHCstabpan-1.0b.tar.gz", files),
    )
    launcher_text = Path(installed.path).read_text(encoding="latin-1")
    assert "command -v netMHCpan-2.8" in launcher_text
    assert 'if ( "$NetMHCpan" != "" ) then' in launcher_text
    assert "-affpred $NetMHCpan:q" in launcher_text

    if Path("/bin/tcsh").exists():
        # Without netMHCpan-2.8 on PATH: no dangling -affpred and no `which` noise.
        env_missing = {"PATH": "/usr/bin:/bin"}
        proc_missing = subprocess.run(
            [installed.path, "-listMHC"],
            capture_output=True,
            text=True,
            check=True,
            env=env_missing,
            timeout=10,
        )
        assert proc_missing.stdout.strip() == "ARGS:-listMHC"
        assert "Command not found" not in proc_missing.stderr

        # With netMHCpan-2.8 present on PATH: passes -affpred <path>.
        fake_bin = tmp_path / "fake_bin"
        fake_bin.mkdir()
        fake_pan = fake_bin / "netMHCpan-2.8"
        fake_pan.write_text("#!/bin/sh\nexit 0\n")
        fake_pan.chmod(0o755)
        env_present = {"PATH": f"{fake_bin}:/usr/bin:/bin"}
        proc_present = subprocess.run(
            [installed.path, "-listMHC"],
            capture_output=True,
            text=True,
            check=True,
            env=env_present,
            timeout=10,
        )
        assert proc_present.stdout.strip() == f"ARGS:-listMHC -affpred {fake_pan}"
