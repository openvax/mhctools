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

"""Model weight cache registry and GPU/sidecar memory release (#995)."""

from __future__ import annotations

from collections.abc import Callable
from contextlib import suppress
import gc
import logging
import sys
import threading
from typing import Any
import weakref

logger = logging.getLogger(__name__)

_REGISTRY_LOCK = threading.Lock()
_CACHE_CLEARERS: dict[str, Callable[[], int]] = {}
_LOADED_INSTANCES: dict[int, tuple[weakref.ref[Any], Callable[[Any], None]]] = {}


def register_model_cache(name: str, clear_fn: Callable[[], int]) -> None:
    """Register a model-cache clearer for :func:`release_model_memory`.

    Parameters
    ----------
    name : str
        Short identifier for the cache (for example ``"bigmhc"`` or
        ``"spearmint"``).
    clear_fn : callable
        Zero-argument callable that clears the module's cached models under
        its lock and returns the number of evicted cache entries.
    """
    with _REGISTRY_LOCK:
        _CACHE_CLEARERS[name] = clear_fn


def track_loaded_instance(
    instance: Any,
    reset_fn: Callable[[Any], None],
) -> None:
    """Weakly track a live predictor instance holding loaded model weights.

    When :func:`release_model_memory` runs, ``reset_fn(instance)`` clears the
    instance's bound model reference so even predictors kept alive inside a
    :class:`Panel` or loop drop their GPU weights and reload on demand.
    Works for both hashable and unhashable instances and removes itself
    automatically on garbage collection.
    """
    obj_id = id(instance)

    def _on_gc(ref: weakref.ref[Any], key: int = obj_id) -> None:
        with _REGISTRY_LOCK:
            entry = _LOADED_INSTANCES.get(key)
            if entry is not None and entry[0] is ref:
                _LOADED_INSTANCES.pop(key, None)

    ref = weakref.ref(instance, _on_gc)
    with _REGISTRY_LOCK:
        _LOADED_INSTANCES[obj_id] = (ref, reset_fn)


def _reset_tracked_instances() -> int:
    with _REGISTRY_LOCK:
        tracked = list(_LOADED_INSTANCES.values())
        _LOADED_INSTANCES.clear()
    reset_count = 0
    for ref, reset_fn in tracked:
        instance = ref()
        if instance is not None:
            reset_fn(instance)
            reset_count += 1
    return reset_count


def release_torch_device_cache() -> None:
    """Release unused PyTorch CUDA/MPS allocator blocks without importing torch."""
    torch_mod = sys.modules.get("torch")
    if torch_mod is None:
        return
    cuda = getattr(torch_mod, "cuda", None)
    if cuda is not None and callable(getattr(cuda, "is_available", None)):
        with suppress(Exception):
            if cuda.is_available():
                empty = getattr(cuda, "empty_cache", None)
                if callable(empty):
                    empty()
                ipc_collect = getattr(cuda, "ipc_collect", None)
                if callable(ipc_collect):
                    ipc_collect()
    mps = getattr(torch_mod, "mps", None)
    backends = getattr(torch_mod, "backends", None)
    mps_backend = getattr(backends, "mps", None) if backends is not None else None
    if (
        mps is not None
        and mps_backend is not None
        and callable(getattr(mps_backend, "is_available", None))
    ):
        with suppress(Exception):
            if mps_backend.is_available():
                empty = getattr(mps, "empty_cache", None)
                if callable(empty):
                    empty()


def release_model_memory(
    *,
    close_workers: bool = True,
    empty_device_cache: bool = True,
) -> dict[str, int]:
    """Release cached in-process models, warm sidecar workers, and GPU caches.

    Designed for multi-model GPU pipelines (such as ``topiary`` and
    ``vaxrank``) that run several neural predictors sequentially on a single
    GPU without exhausting VRAM. Cleared lazy predictors (``BigMHC``,
    ``CapHLA``, ``SPEARMINT``, ``DeepTAP``, ``AEGIS``, ``GraphPMHC``,
    ``TLStab``, ``Pepsickle``, ``MHCPrime``, ``HLAIIPred``, ``PREpiBind``,
    ``DeepMHCIIpro``) transparently reload weights on their next prediction
    call. For ``MHCflurry``, drop live predictor instances before calling so
    garbage collection can reclaim their eagerly loaded ``.predictor`` objects.

    Parameters
    ----------
    close_workers : bool, default True
        Shut down all persistent warm sidecar workers (``MHCPrime``,
        ``HLAIIPred``, ``PREpiBind``, ``DeepMHCIIpro``), releasing their
        subprocess CUDA/MPS contexts and weights.
    empty_device_cache : bool, default True
        When PyTorch is already imported in the current process, call
        ``torch.cuda.empty_cache()`` / ``torch.cuda.ipc_collect()`` and
        ``torch.mps.empty_cache()`` after garbage collection. Never imports
        ``torch`` if it has not already been loaded.

    Returns
    -------
    dict of str to int
        Non-zero release counts keyed by component name: each registered
        model cache that held entries (for example ``"bigmhc"`` or
        ``"spearmint"``), ``"loaded_instances"`` when live predictor
        instances dropped bound weights, and ``"warm_workers"`` when
        persistent sidecar processes were closed.
    """
    released: dict[str, int] = {}

    reset_count = _reset_tracked_instances()
    if reset_count > 0:
        released["loaded_instances"] = reset_count

    with _REGISTRY_LOCK:
        clearers = list(_CACHE_CLEARERS.items())
    for name, clear_fn in clearers:
        count = int(clear_fn())
        if count > 0:
            released[name] = count

    if close_workers:
        warm_worker_mod = sys.modules.get("mhctools.warm_worker")
        if warm_worker_mod is not None:
            closed = int(warm_worker_mod.close_warm_workers())
            if closed > 0:
                released["warm_workers"] = closed

    gc.collect()
    if empty_device_cache:
        release_torch_device_cache()

    return released
