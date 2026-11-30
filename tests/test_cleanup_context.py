"""Unit tests for mhctools.cleanup_context.CleanupFiles."""

import logging
from pathlib import Path
import tempfile

import pytest

from mhctools.cleanup_context import CleanupFiles


def test_cleanup_files_does_not_share_mutable_defaults():
    first = CleanupFiles()
    second = CleanupFiles()

    first.files.append("sentinel-file")
    first.filenames.append("sentinel-name")
    first.dictionaries.append({"k": "v"})
    first.directories.append("sentinel-dir")

    assert second.files == []
    assert second.filenames == []
    assert second.dictionaries == []
    assert second.directories == []


def test_cleanup_files_does_not_mutate_self_files_on_exit(tmp_path):
    direct_file = tempfile.NamedTemporaryFile(dir=tmp_path, delete=False)
    dict_file = tempfile.NamedTemporaryFile(dir=tmp_path, delete=False)
    ctx = CleanupFiles(files=[direct_file], dictionaries=[{"out": dict_file}])

    with ctx:
        pass

    assert ctx.files == [direct_file]
    assert not Path(direct_file.name).exists()
    assert not Path(dict_file.name).exists()


def test_cleanup_files_ignores_integer_file_descriptor_name():
    class IntNamedFile:
        def __init__(self, fd):
            self.name = fd
            self.closed = False

        def close(self):
            self.closed = True

    int_file = IntNamedFile(42)
    anon_temp = tempfile.TemporaryFile()

    with CleanupFiles(files=[int_file, anon_temp]):
        pass

    assert int_file.closed
    assert anon_temp.closed


def test_cleanup_files_removes_files_filenames_and_directories_on_error(tmp_path):
    named_path = tmp_path / "extra.txt"
    named_path.write_text("hello")
    subdir = tmp_path / "nested"
    subdir.mkdir()
    (subdir / "child.txt").write_text("world")

    with pytest.raises(RuntimeError, match="boom"):
        with CleanupFiles(filenames=[str(named_path)], directories=[str(subdir)]):
            raise RuntimeError("boom")

    assert not named_path.exists()
    assert not subdir.exists()


def test_cleanup_files_logs_suppressed_cleanup_errors(tmp_path, caplog):
    class FailingCloseFile:
        def __init__(self, path):
            self.name = str(path)

        def close(self):
            raise RuntimeError("close failed")

    missing_file = tmp_path / "does_not_exist.txt"
    missing_dir = tmp_path / "missing_dir"
    bad_file = FailingCloseFile(missing_file)

    with caplog.at_level(logging.DEBUG, logger="mhctools.cleanup_context"):
        with CleanupFiles(
            files=[bad_file],
            filenames=[str(missing_file)],
            directories=[str(missing_dir)],
        ):
            pass

    assert "Failed to clean up" in caplog.text
    assert "close failed" in caplog.text
