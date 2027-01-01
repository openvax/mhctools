# Copyright (c) 2026 Mount Sinai School of Medicine
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

"""Persistent warm subprocess workers for isolated PyTorch model sidecars (#951).

Keeps verified source staging directories and loaded GPU/CPU model weights
resident across repeated prediction calls without spawning a fresh Python
interpreter, re-verifying sources, or reloading checkpoints on every batch,
while preserving strict process isolation (including GPL-3.0 boundaries).
"""

from __future__ import annotations

import atexit
from collections import deque
from collections.abc import Callable, Mapping, Sequence
from contextlib import suppress
import json
import logging
import os
from pathlib import Path
import select
import shutil
import subprocess
import threading
import time
from typing import Any

logger = logging.getLogger(__name__)

WARM_RESPONSE_PREFIX = "__MHCTOOLS_WARM_RESPONSE__ "
_WARM_RESPONSE_PREFIX_BYTES = WARM_RESPONSE_PREFIX.encode("utf-8")

_POOLS_LOCK = threading.Lock()
_REGISTERED_POOLS: list[WarmWorkerPool] = []


class WarmSidecarWorker:
    """One persistent sidecar Python process serving JSON-framed batch requests.

    Parameters
    ----------
    name : str
        Human-readable label used in error messages and logs.
    command : sequence of str
        Full command line launching the worker in ``--serve`` mode.
    cwd : path-like
        Working directory for the worker process.
    environment : mapping of str to str, optional
        Subprocess environment variables.
    cleanup_dir : path-like, optional
        Optional temporary directory removed when this worker closes.
    """

    def __init__(
            self,
            name: str,
            command: Sequence[str],
            *,
            cwd: str | Path,
            environment: Mapping[str, str] | None = None,
            cleanup_dir: str | Path | None = None) -> None:
        self.name = name
        self.command = tuple(str(arg) for arg in command)
        self.cwd = Path(cwd)
        self.cleanup_dir = Path(cleanup_dir) if cleanup_dir is not None else None
        self._lock = threading.Lock()
        self._closed = False
        self._stderr_lines: deque[str] = deque(maxlen=200)
        self._stdout_buf = bytearray()

        self._proc = subprocess.Popen(
            list(self.command),
            cwd=str(self.cwd),
            env=dict(environment) if environment is not None else None,
            stdin=subprocess.PIPE,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            bufsize=0,
        )
        self._stderr_thread = threading.Thread(
            target=self._drain_stderr,
            name=f"mhctools-warm-stderr-{name}",
            daemon=True,
        )
        self._stderr_thread.start()

    def _drain_stderr(self) -> None:
        stderr = self._proc.stderr
        if stderr is None:
            return
        try:
            while True:
                line = stderr.readline()
                if not line:
                    break
                text = line.decode("utf-8", errors="replace").rstrip("\r\n")
                if text:
                    self._stderr_lines.append(text)
        except OSError:
            pass

    @property
    def is_alive(self) -> bool:
        return not self._closed and self._proc.poll() is None

    def _stderr_tail(self) -> str:
        return "\n".join(self._stderr_lines)

    def _readline_with_deadline(self, deadline: float | None) -> bytes:
        stdout = self._proc.stdout
        if stdout is None:
            raise RuntimeError(f"{self.name} warm worker stdout is closed")
        fd = stdout.fileno()
        while True:
            nl = self._stdout_buf.find(b"\n")
            if nl != -1:
                line = bytes(self._stdout_buf[:nl])
                del self._stdout_buf[:nl + 1]
                return line
            if deadline is not None:
                remaining = deadline - time.monotonic()
                if remaining <= 0:
                    raise TimeoutError(
                        f"{self.name} warm worker timed out waiting for response"
                    )
                poll_wait = min(remaining, 1.0)
            else:
                poll_wait = 1.0
            ready, _, _ = select.select([fd], [], [], poll_wait)
            if not ready:
                if self._proc.poll() is not None:
                    # Drain any final buffered bytes before declaring EOF.
                    chunk = os.read(fd, 65536)
                    if chunk:
                        self._stdout_buf.extend(chunk)
                        continue
                    if self._stdout_buf:
                        line = bytes(self._stdout_buf)
                        self._stdout_buf.clear()
                        return line
                    return b""
                continue
            chunk = os.read(fd, 65536)
            if not chunk:
                line = bytes(self._stdout_buf)
                self._stdout_buf.clear()
                return line
            self._stdout_buf.extend(chunk)

    def call(
            self,
            request: Mapping[str, Any],
            *,
            timeout: float | None = 600.0) -> dict[str, Any]:
        """Send one JSON request line and return the parsed response object."""
        with self._lock:
            if not self.is_alive:
                raise RuntimeError(f"{self.name} warm worker is not running")
            stdin = self._proc.stdin
            if stdin is None:
                raise RuntimeError(f"{self.name} warm worker stdin is closed")
            payload = (json.dumps(request, separators=(",", ":")) + "\n").encode("utf-8")
            try:
                stdin.write(payload)
                stdin.flush()
            except OSError as error:
                self.close()
                raise RuntimeError(
                    f"{self.name} warm worker failed to accept request: {error}\n"
                    f"{self._stderr_tail()}"
                ) from error

            deadline = None if timeout is None else time.monotonic() + float(timeout)
            try:
                while True:
                    raw_line = self._readline_with_deadline(deadline)
                    if not raw_line:
                        rc = self._proc.poll()
                        tail = self._stderr_tail()
                        self.close()
                        raise RuntimeError(
                            f"{self.name} warm worker exited unexpectedly (code {rc})."
                            + (f"\n{tail}" if tail else "")
                        )
                    if raw_line.startswith(_WARM_RESPONSE_PREFIX_BYTES):
                        body = raw_line[len(_WARM_RESPONSE_PREFIX_BYTES):].decode(
                            "utf-8", errors="replace"
                        )
                        response = json.loads(body)
                        if not isinstance(response, dict):
                            raise RuntimeError(
                                f"{self.name} warm worker returned non-dict response"
                            )
                        return response
            except TimeoutError:
                self.close()
                timeout_label = f"{timeout:.3g}s" if timeout is not None else "timeout"
                raise RuntimeError(
                    f"{self.name} warm worker timed out after {timeout_label}.\n"
                    f"{self._stderr_tail()}"
                ) from None

    def close(self) -> None:
        """Shut down the worker subprocess and remove its staging directory."""
        if self._closed:
            return
        self._closed = True
        with suppress(Exception):
            if self._proc.poll() is None and self._proc.stdin is not None:
                self._proc.stdin.write(b'{"op":"shutdown"}\n')
                self._proc.stdin.flush()
                self._proc.stdin.close()
        with suppress(Exception):
            if self._proc.poll() is None:
                try:
                    self._proc.wait(timeout=3.0)
                except subprocess.TimeoutExpired:
                    self._proc.terminate()
                    try:
                        self._proc.wait(timeout=3.0)
                    except subprocess.TimeoutExpired:
                        self._proc.kill()
                        self._proc.wait(timeout=2.0)
        for stream in (self._proc.stdin, self._proc.stdout, self._proc.stderr):
            if stream is not None:
                with suppress(OSError):
                    stream.close()
        if self.cleanup_dir is not None:
            shutil.rmtree(self.cleanup_dir, ignore_errors=True)


class WarmWorkerPool:
    """Thread-safe pool of persistent :class:`WarmSidecarWorker` instances."""

    def __init__(self, *, max_workers: int = 16) -> None:
        self.max_workers = max(1, int(max_workers))
        self._lock = threading.Lock()
        self._workers: dict[Any, WarmSidecarWorker] = {}
        with _POOLS_LOCK:
            _REGISTERED_POOLS.append(self)

    def get_or_start(
            self,
            key: Any,
            factory: Callable[[], WarmSidecarWorker]) -> WarmSidecarWorker:
        """Return a live worker for *key*, launching one via *factory* if needed."""
        with self._lock:
            existing = self._workers.get(key)
            if existing is not None and existing.is_alive:
                return existing
            if existing is not None:
                existing.close()
                self._workers.pop(key, None)
            while len(self._workers) >= self.max_workers:
                oldest_key = next(iter(self._workers))
                old_worker = self._workers.pop(oldest_key)
                old_worker.close()
            worker = factory()
            self._workers[key] = worker
            return worker

    def evict(self, key: Any, worker: WarmSidecarWorker | None = None) -> None:
        """Close and remove the worker for *key* (if it still matches *worker*)."""
        with self._lock:
            current = self._workers.get(key)
            if current is None:
                return
            if worker is not None and current is not worker:
                return
            self._workers.pop(key, None)
        current.close()

    def close_all(self) -> int:
        """Close every worker currently held by this pool and return the count."""
        with self._lock:
            workers = list(self._workers.values())
            self._workers.clear()
        for worker in workers:
            worker.close()
        return len(workers)

    def __len__(self) -> int:
        with self._lock:
            return len(self._workers)


def close_warm_workers() -> int:
    """Shut down all persistent sidecar workers and release their GPU/CPU memory.

    Returns
    -------
    int
        Number of warm sidecar worker processes closed across all registered
        pools.
    """
    with _POOLS_LOCK:
        pools = list(_REGISTERED_POOLS)
    closed = 0
    for pool in pools:
        closed += pool.close_all()
    return closed


atexit.register(close_warm_workers)
