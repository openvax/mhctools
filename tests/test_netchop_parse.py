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

"""
Unit tests for NetChop parsing and error handling that do NOT require the
netChop binary to be installed.
"""

import subprocess
from unittest.mock import patch

import pytest

from mhctools import NetChop


# ---------------------------------------------------------------------------
# Sample netChop output (trimmed from real output)
# ---------------------------------------------------------------------------

GOOD_OUTPUT = b"""\
some header junk
 pos  AA  C/N  score
------
   1   M    C   0.547588
   2   D    N   0.233000
   3   S    N   0.100000
---------
"""

TWO_SEQUENCE_OUTPUT = b"""\
 pos  AA  C/N  score
------
   1   M    C   0.500000
   2   D    N   0.200000
---------
 pos  AA  C/N  score
------
   1   A    C   0.600000
   2   R    N   0.300000
   3   G    N   0.100000
---------
"""

EMPTY_OUTPUT = b"Number of cleavage sites 0\n"

BAD_SCORE_OUTPUT = b"""\
 pos  AA  C/N  score
------
   1   M    C   notanumber
---------
"""

MISSING_DASHES_OUTPUT = b"""\
 pos  AA  C/N  score
no dashes here
   1   M    C   0.5
---------
"""

SHORT_LINE_OUTPUT = b"""\
 pos  AA  C/N  score
------
   1   M
---------
"""


# ---------------------------------------------------------------------------
# parse_netchop
# ---------------------------------------------------------------------------

def test_parse_netchop_good_output():
    result = NetChop.parse_netchop(GOOD_OUTPUT)
    assert len(result) == 1
    assert len(result[0]) == 3
    assert abs(result[0][0] - 0.547588) < 1e-6
    assert abs(result[0][1] - 0.233000) < 1e-6


def test_parse_netchop_two_sequences():
    result = NetChop.parse_netchop(TWO_SEQUENCE_OUTPUT)
    assert len(result) == 2
    assert len(result[0]) == 2
    assert len(result[1]) == 3


def test_parse_netchop_empty_output_returns_no_sequences():
    result = NetChop.parse_netchop(EMPTY_OUTPUT)
    assert result == []


def test_parse_netchop_bad_score_raises_valueerror():
    with pytest.raises(ValueError, match="Could not parse score"):
        NetChop.parse_netchop(BAD_SCORE_OUTPUT)


def test_parse_netchop_missing_dashes_raises_valueerror():
    with pytest.raises(ValueError, match="Expected dashes"):
        NetChop.parse_netchop(MISSING_DASHES_OUTPUT)


def test_parse_netchop_short_line_raises_valueerror():
    with pytest.raises(ValueError, match="Unexpected netChop output line"):
        NetChop.parse_netchop(SHORT_LINE_OUTPUT)


# ---------------------------------------------------------------------------
# NetChop.__init__
# ---------------------------------------------------------------------------

def test_netchop_init_missing_executable_raises_file_not_found():
    with pytest.raises(FileNotFoundError, match="Could not find"):
        NetChop(
            program_name="surely_not_installed_netchop_xyz",
            execution="native")


@patch("shutil.which", return_value="/usr/local/bin/netChop")
def test_netchop_init_found_executable_succeeds(_mock_which):
    with patch.dict("os.environ", {}, clear=True):
        obj = NetChop(program_name="netChop", execution="native")
        assert obj.program_name == "/usr/local/bin/netChop"


def test_netchop_init_native_default_bypasses_bundle_launcher(tmp_path):
    netchop_dir = tmp_path / "netchop-3.1"
    (netchop_dir / "bin").mkdir(parents=True)
    executable = netchop_dir / "bin" / "netChop"
    executable.touch(mode=0o755)
    with patch("shutil.which", return_value="/bundle/bin/netChop"):
        obj = NetChop(
            execution="native",
            netchop_dir=netchop_dir,
            model_variant=0)
    assert obj.program_name == str(executable)
    with patch("subprocess.run") as mock_run:
        mock_run.return_value.stdout = GOOD_OUTPUT
        mock_run.return_value.stderr = b""
        mock_run.return_value.returncode = 0
        obj.cleavage_probs("MDS")
    command = mock_run.call_args.args[0]
    assert command[0] == str(executable)
    assert command[1:3] == ["-v", "0"]
    environment = mock_run.call_args.kwargs["env"]
    assert environment["NETCHOP"] == str(netchop_dir.resolve())
    assert "mhctools_netchop_" in environment["TMPDIR"]


def test_netchop_init_container_requires_installation():
    with patch.dict("os.environ", {}, clear=True):
        with patch("shutil.which", return_value=None):
            with pytest.raises(FileNotFoundError, match="licensed NetChop"):
                NetChop(execution="container")


def test_manual_netchop_dir_skips_unreadable_candidate():
    from pathlib import Path

    from mhctools.netchop import manual_netchop_dir

    with patch.dict("os.environ", {"NETMHC_BUNDLE_HOME": "/restricted/bundle"}, clear=True):
        with patch("shutil.which", return_value=None):
            with patch.object(Path, "is_file", side_effect=PermissionError("denied")):
                assert manual_netchop_dir() is None


def test_netchop_init_invalid_model_variant():
    with pytest.raises(ValueError, match="model_variant"):
        NetChop(execution="native", model_variant=2)


# ---------------------------------------------------------------------------
# NetChop.cleavage_probs
# ---------------------------------------------------------------------------

@patch("shutil.which", return_value="/usr/local/bin/netChop")
def test_netchop_cleavage_probs_wrong_number_of_sequences_raises(_mock_which):
    """If netChop returns 0 sequences, cleavage_probs should raise."""
    obj = NetChop(execution="native")
    with patch("subprocess.run") as mock_run:
        mock_run.return_value.stdout = EMPTY_OUTPUT
        mock_run.return_value.stderr = b""
        mock_run.return_value.returncode = 0
        with pytest.raises(ValueError, match="Expected 1 result"):
            obj.cleavage_probs("MDS")


@patch("shutil.which", return_value="/usr/local/bin/netChop")
def test_netchop_cleavage_probs_wrong_length_raises_with_pepsickle_hint(_mock_which):
    """Length mismatch should mention pepsickle as alternative."""
    obj = NetChop(execution="native")
    with patch("subprocess.run") as mock_run:
        mock_run.return_value.stdout = GOOD_OUTPUT  # 3 scores
        mock_run.return_value.stderr = b""
        mock_run.return_value.returncode = 0
        with pytest.raises(ValueError, match="pepsickle"):
            obj.cleavage_probs("MDSH")  # 4 chars, but output has 3


@patch("shutil.which", return_value="/usr/local/bin/netChop")
def test_netchop_cleavage_probs_nonzero_returncode_raises(_mock_which):
    obj = NetChop(execution="native")
    with patch("subprocess.run") as mock_run:
        mock_run.return_value.stdout = b""
        mock_run.return_value.stderr = b"some error"
        mock_run.return_value.returncode = 1
        with pytest.raises(RuntimeError, match="exited with code 1"):
            obj.cleavage_probs("MDS")


@patch("shutil.which", return_value="/usr/local/bin/netChop")
def test_netchop_cleavage_probs_timeout_raises(_mock_which):
    obj = NetChop(execution="native")
    with patch("subprocess.run", side_effect=subprocess.TimeoutExpired("netChop", 120)):
        with pytest.raises(RuntimeError, match="timed out"):
            obj.cleavage_probs("MDS")


def test_netchop_cleavage_probs_container_is_pinned_offline_and_uses_local_install(tmp_path):
    netchop_dir = tmp_path / "netchop-3.1"
    (netchop_dir / "bin").mkdir(parents=True)
    (netchop_dir / "bin" / "netChop").touch(mode=0o755)
    with patch("shutil.which", return_value="/usr/local/bin/docker"):
        obj = NetChop(
            execution="container",
            netchop_dir=netchop_dir,
            model_variant=0)
    with patch("subprocess.run") as mock_run:
        mock_run.return_value.stdout = GOOD_OUTPUT
        mock_run.return_value.stderr = b""
        mock_run.return_value.returncode = 0
        assert obj.cleavage_probs("MDS") == [0.547588, 0.233, 0.1]
    command = mock_run.call_args.args[0]
    assert command[:3] == ["docker", "run", "--rm"]
    assert command[command.index("--pull") + 1] == "never"
    assert "--network" in command
    assert command[command.index("--network") + 1] == "none"
    assert "--read-only" in command
    assert "--cap-drop" in command
    assert obj.container_image.startswith("i386/debian@sha256:")
    assert "%s:/netchop:ro" % netchop_dir.resolve() in command
    assert command[-3:-1] == ["-v", "0"]


def test_netchop_cleavage_probs_missing_container_image_has_preload_hint(tmp_path):
    netchop_dir = tmp_path / "netchop-3.1"
    (netchop_dir / "bin").mkdir(parents=True)
    (netchop_dir / "bin" / "netChop").touch(mode=0o755)
    with patch("shutil.which", return_value="/usr/local/bin/docker"):
        obj = NetChop(execution="container", netchop_dir=netchop_dir)
    with patch("subprocess.run") as mock_run:
        mock_run.return_value.stdout = b""
        mock_run.return_value.stderr = b"docker: No such image"
        mock_run.return_value.returncode = 125
        with pytest.raises(RuntimeError, match="docker pull --platform"):
            obj.cleavage_probs("MDS")
