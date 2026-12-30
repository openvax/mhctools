"""The local test runner must own its lock before starting pytest."""

import os
from pathlib import Path
import shutil
import subprocess
import sys

import pytest


@pytest.mark.parametrize("lock_status", [0, 143])
def test_runner_propagates_lock_status(tmp_path, lock_status):
    script = tmp_path / "test.sh"
    shutil.copy2(Path(__file__).resolve().parents[1] / "test.sh", script)
    # Run the real lock code on success. Stand in for pytest and verify
    # that the inherited descriptor still protects the file at launch.
    python = tmp_path / "test-python"
    python.write_text(f"#!{sys.executable}\n" + """
import fcntl, os, sys
if sys.argv[1:3] == ["-m", "pytest"]:
    assert "-n" not in sys.argv
    assert "--max-worker-restart=0" not in sys.argv
    assert os.environ["MHCTOOLS_NUM_WORKERS"] == "1"
    assert os.environ["POLARS_MAX_THREADS"] == "1"
    assert os.environ["RAYON_NUM_THREADS"] == "1"
    assert os.environ["OPENVAX_TEST_LOCK_OWNER"] == str(os.getpid())
    with open(os.environ["OPENVAX_TEST_LOCK_FILE"], "a") as other:
        try:
            fcntl.flock(other, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            print("pytest started with lock")
        else:
            sys.exit("lock not held")
elif sys.argv[1] == "-c" and "fcntl.flock" in sys.argv[2] and int(os.environ["LOCK_STATUS"]):
    sys.exit(int(os.environ["LOCK_STATUS"]))
else:
    os.execv(sys.executable, [sys.executable, *sys.argv[1:]])
""")
    python.chmod(0o755)
    env = dict(os.environ, PYTHON=str(python), LOCK_STATUS=str(lock_status),
               OPENVAX_TEST_LOCK_FILE=str(tmp_path / "test.lock"),
               TEST_SH_ALLOW_CONCURRENT="0", TEST_SH_MAX="1")
    for name in ("CI", "GITHUB_ACTIONS", "OPENVAX_TEST_LOCK_OWNER", "MHCTOOLS_TEST_ENV",
                 "MHCTOOLS_NUM_WORKERS", "POLARS_MAX_THREADS", "RAYON_NUM_THREADS"):
        env.pop(name, None)
    result = subprocess.run([str(script)], env=env, cwd=tmp_path,
                            capture_output=True, text=True, timeout=30)
    assert result.returncode == lock_status, result.stderr
    assert result.stdout.strip() == ("" if lock_status else "pytest started with lock")
