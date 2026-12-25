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

"""Packaging declares what the package actually ships and uses (#351).

varcode was required by every install for years without being imported once,
and logging.conf was shipped as package data in two locations, one of which
did not exist. Neither is visible from the code, so pin both here.
"""

import ast
from pathlib import Path
import re
import subprocess
import sys
import tarfile
import tomllib

import pytest

REPO_ROOT = Path(__file__).resolve().parent.parent
PYPROJECT = REPO_ROOT / "pyproject.toml"


@pytest.fixture(scope="module")
def pyproject():
    with open(PYPROJECT, "rb") as handle:
        return tomllib.load(handle)


def _distribution_name(requirement):
    """'numpy>=2.0,<3.0' -> 'numpy'."""
    return re.split(r"[<>=!;\[ ]", requirement.strip())[0]


def test_every_runtime_dependency_is_imported(pyproject):
    """Runtime and routine reporting dependencies must have a consumer."""
    imported = set()
    # Reporting scripts (including serum_calibration_review.py) use the same
    # normal install as the package; ReportLab is now a routine requirement.
    paths = [path for root in ("mhctools", "scripts")
             for path in (REPO_ROOT / root).rglob("*.py")]
    for path in paths:
        for node in ast.walk(ast.parse(path.read_text(encoding="utf-8"))):
            if isinstance(node, ast.Import):
                imported.update(alias.name.split(".")[0] for alias in node.names)
            elif isinstance(node, ast.ImportFrom) and node.level == 0 and node.module:
                imported.add(node.module.split(".")[0])
    unused = []
    for requirement in pyproject["project"]["dependencies"]:
        name = _distribution_name(requirement)
        import_name = {"biopython": "Bio"}.get(name, name)
        if import_name not in imported:
            unused.append(name)
    assert not unused, (
        "dependency declared but never imported: %s" % ", ".join(unused))


def test_declared_package_data_exists(pyproject):
    """Shipping a path that isn't in the tree silently ships nothing."""
    package_data = pyproject["tool"]["setuptools"]["package-data"]
    missing = []
    for package, patterns in package_data.items():
        directory = REPO_ROOT / Path(*package.split("."))
        for pattern in patterns:
            if not list(directory.glob(pattern)):
                missing.append("%s: %s" % (package, pattern))
    assert not missing, (
        "package-data pattern matches no file: %s" % "; ".join(missing))


def test_no_unreferenced_requirements_file():
    """requirements.txt was read by nothing and had drifted from pyproject."""
    assert not (REPO_ROOT / "requirements.txt").exists()


def test_no_tflite_tensorflow_or_empty_extras(pyproject):
    """NetTCR runs natively in pure NumPy across Python 3.11-3.14 (#651) and no empty extras remain."""
    core_deps = {
        _distribution_name(req).lower()
        for req in pyproject["project"]["dependencies"]
    }
    assert "tensorflow" not in core_deps
    assert "ai-edge-litert" not in core_deps
    assert "tflite-runtime" not in core_deps

    optional_deps = pyproject["project"]["optional-dependencies"]
    assert "nettcr" not in optional_deps
    assert all(reqs for reqs in optional_deps.values()), (
        "empty compatibility extras should not remain in pyproject.toml"
    )

    assert pyproject["project"]["requires-python"] == ">=3.11"
    classifiers = set(pyproject["project"]["classifiers"])
    for py_ver in ("3.11", "3.12", "3.13", "3.14"):
        assert f"Programming Language :: Python :: {py_ver}" in classifiers


def test_source_distribution_includes_backend_runtime_assets(tmp_path):
    subprocess.run([sys.executable, "-m", "build", "--sdist", "--no-isolation",
                    "--outdir", str(tmp_path)], cwd=REPO_ROOT, check=True,
                   capture_output=True, text=True)
    with tarfile.open(next(tmp_path.glob("*.tar.gz"))) as archive:
        names = {name.split("/", 1)[-1] for name in archive.getnames()}
    assert {
        "scripts/setup_test_backends.py",
        "scripts/test-backends/Dockerfile.netmhc-legacy",
        "scripts/test-backends/run_netmhc.py",
        "scripts/test-backends/Dockerfile.pepsickle-legacy",
        "mhctools/pepsickle_runtime.py",
        "scripts/evaluate_wada_cleavage.py",
        "tests/data/wada2018/figure2ac.json",
        "tests/data/wada2018/README.md",
        "tests/data/tusar2023/catl-protected-peptides.json",
        "tests/data/tusar2023/README.md",
    } <= names


def test_every_data_license_is_declared_in_pyproject_and_manifest(pyproject):
    """Every bundled third-party data license must ship in wheel and sdist."""
    data_licenses = sorted(
        p.relative_to(REPO_ROOT).as_posix()
        for p in (REPO_ROOT / "mhctools" / "data").glob("*LICENSE*")
    )
    assert data_licenses
    declared_licenses = set(pyproject["project"]["license-files"])
    manifest_text = (REPO_ROOT / "MANIFEST.in").read_text(encoding="utf-8")
    for rel_path in data_licenses:
        assert rel_path in declared_licenses, f"{rel_path} missing from pyproject.toml license-files"
        assert rel_path in manifest_text, f"{rel_path} missing from MANIFEST.in"
