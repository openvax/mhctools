"""Headless test setup and the optional fully provisioned release gate."""

import os
import sys

import pytest


def pytest_addoption(parser):
    parser.addoption(
        "--require-all", action="store_true",
        help="Fail the run if any test is skipped or marked as an expected failure.")


def pytest_configure(config):
    import matplotlib

    # Static plot tests must not open a GUI on macOS framework Python (#607).
    matplotlib.use("Agg")
    # Direct pytest runs also share the machine with other suites. Tests of
    # explicit multi-worker plans set their own worker count.
    if "MHCTOOLS_NUM_WORKERS" not in os.environ:
        os.environ["MHCTOOLS_NUM_WORKERS"] = "1"
        config.add_cleanup(lambda: os.environ.pop("MHCTOOLS_NUM_WORKERS", None))
    if config.getoption("--require-all"):
        config.pluginmanager.register(_RequireAllTests(), "mhctools-require-all")


@pytest.fixture(scope="session")
def netmhc3_runtime():
    from mhctools.optional_backend import is_apple_silicon
    from tests.common import require_executable
    if is_apple_silicon() and not os.environ.get("MHCTOOLS_FORCE_NETMHC3_TESTS"):
        pytest.skip(
            "netMHC-3.4 has no Apple Silicon build and cannot run under Rosetta 2"
        )
    require_executable("netMHC-3.4", args=("-h",))


@pytest.fixture(scope="session")
def netmhccons_runtime(netmhc3_runtime):
    from tests.common import require_executable
    require_executable("netMHCcons", args=("-h",))


class _RequireAllTests:
    def __init__(self):
        self.incomplete = set()

    def pytest_collectreport(self, report):
        if report.skipped:
            self.incomplete.add(report.nodeid)

    def pytest_runtest_logreport(self, report):
        if report.skipped or hasattr(report, "wasxfail"):
            self.incomplete.add(report.nodeid)

    def pytest_sessionfinish(self, session, exitstatus):
        if self.incomplete and exitstatus == pytest.ExitCode.OK:
            session.exitstatus = pytest.ExitCode.TESTS_FAILED

    def pytest_terminal_summary(self, terminalreporter):
        if self.incomplete:
            terminalreporter.section("--require-all: incomplete test coverage", red=True)
            for nodeid in sorted(self.incomplete):
                terminalreporter.write_line(nodeid)


@pytest.fixture
def hlaiipred_catalog(tmp_path, monkeypatch):
    """Install a DR/DQ subset of the released FASTAs without model weights."""
    from datacache.bundle_store import BundleStore
    from mhctools.artifacts import managed_path

    monkeypatch.setenv("MHCTOOLS_DATA_DIR", str(tmp_path))
    monkeypatch.delenv("HLAIIPRED_HOME", raising=False)
    root = managed_path("hlaiipred", tmp_path)
    root.parent.mkdir(parents=True)
    store = BundleStore(root, "bundle")
    store.create()
    tables = tmp_path / "release" / "mhcII"
    tables.mkdir(parents=True)
    (tables / "DRA_DPA_DQA_pseudosequence.fasta").write_text(
        ">DRA*01:01:01:01\nQEFFIASGAAVDAIM\n>DQA1*05:01\nYNYHQFRFATVLHSL\n")
    (tables / "DRB_DPB_DQB_pseudosequence.fasta").write_text(
        ">DRB1*01:01\nWLFLECYDLQRATYHVGFT\n>DQB1*02:01\nYFGLSSFAIRKARVHLETT\n")
    store.publish(tables.parent)
    return tmp_path


@pytest.fixture
def artifact_http_server():
    """Serve scripted (status, bytes, declared size) replies for artifact tests."""
    from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
    from threading import Thread

    routes, calls = {}, []

    class Handler(BaseHTTPRequestHandler):
        def do_GET(self):
            calls.append(self.path)
            replies = routes.get(self.path)
            if not replies:
                self.send_error(404)
                return
            status, body, size = replies.pop(0) if len(replies) > 1 else replies[0]
            self.send_response(status)
            self.send_header("Content-Length", str(size))
            self.end_headers()
            self.wfile.write(body)

        def log_message(self, *args):
            pass

    with ThreadingHTTPServer(("127.0.0.1", 0), Handler) as server:
        thread = Thread(target=server.serve_forever, kwargs={"poll_interval": 0.01})
        thread.start()
        try:
            yield "http://127.0.0.1:%d" % server.server_port, routes, calls
        finally:
            server.shutdown()
            thread.join()


@pytest.fixture(scope="module", autouse=True)
def release_backend_workers():
    """Reuse loaded predictors within a module and release them before the next one."""
    yield
    workers = sys.modules.get("mhctools.warm_worker")
    if workers is not None:
        workers.close_warm_workers()
