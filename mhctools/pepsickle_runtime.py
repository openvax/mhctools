"""Standalone JSON sidecar; also runs in the legacy Python 3.8 environment.

Only standard-library imports occur during asset inspection. This file must
not import mhctools: the prediction interpreter need not install the host app.
"""

from contextlib import nullcontext
import hashlib
import importlib.metadata
import importlib.util
import json
from pathlib import Path
import platform
import socket
import sys
from typing import Any, NoReturn

_FEATURE_LUT_CACHE = {}


def _sha256(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def runtime_identity(human_only, model_type):
    """Describe the actual interpreter's assets without importing inference."""
    spec = importlib.util.find_spec("pepsickle")
    if spec is None or spec.origin is None:
        raise ImportError("pepsickle is not installed")
    package_dir = Path(spec.origin).resolve().parent
    weights_path = package_dir / (
        "model.joblib" if model_type == "in-vitro" else "trained_model_dict.pickle")
    inference_path = package_dir / "model_functions.py"
    features_path = package_dir / "sequence_featurization_tools.py"
    if not weights_path.is_file():
        raise RuntimeError("Installed pepsickle is missing model weights at %s" % weights_path)
    packages = {}
    for name in ("pepsickle", "numpy", "scipy", "scikit-learn", "torch", "joblib", "biopython"):
        try:
            packages[name] = importlib.metadata.version(name)
        except importlib.metadata.PackageNotFoundError:
            packages[name] = None
    return {
        "package_version": packages["pepsickle"],
        "weights_path": str(weights_path), "weights_sha256": _sha256(weights_path),
        "inference_path": str(inference_path), "inference_sha256": _sha256(inference_path),
        "features_path": str(features_path), "features_sha256": _sha256(features_path),
        "python": platform.python_version(), "executable": sys.executable,
        "platform": platform.system(), "machine": platform.machine(), "packages": packages,
        "model_key": "gradient_boosting" if model_type == "in-vitro" else "+".join(
            "%s_%s_%s_mod" % (
                "human" if human_only else "all_mammal",
                "epitope" if model_type == "epitope" else "20S_digestion", component)
            for component in ("sequence", "motif")),
    }


def load_pepsickle_model(human_only, model_type):
    """Load the optional inference package only in the selected interpreter."""
    functions = importlib.import_module("pepsickle.model_functions")
    initialize = {
        "epitope": functions.initialize_epitope_model,
        "in-vitro": functions.initialize_digestion_gb_model,
        "in-vitro-2": functions.initialize_digestion_model,
    }[model_type]
    return initialize(human_only=human_only), functions.predict_protein_cleavage_locations


def _resolve_worker_device(torch_mod, device):
    """Resolve ``"auto"`` against the worker's own PyTorch backends."""
    if device is None or str(device).strip().lower() == "auto":
        cuda = getattr(torch_mod, "cuda", None)
        if cuda is not None and callable(getattr(cuda, "is_available", None)) and cuda.is_available():
            return torch_mod.device("cuda")
        backends = getattr(torch_mod, "backends", None)
        mps = getattr(backends, "mps", None)
        if mps is not None and callable(getattr(mps, "is_available", None)) and mps.is_available():
            return torch_mod.device("mps")
        return torch_mod.device("cpu")
    return torch_mod.device(device)


def _cuda_bf16_supported(torch_mod) -> bool:
    cuda_mod = getattr(torch_mod, "cuda", None)
    if cuda_mod is None:
        return False
    is_available = getattr(cuda_mod, "is_available", None)
    if callable(is_available) and not is_available():
        return False
    bf16_ok = getattr(cuda_mod, "is_bf16_supported", None)
    if not callable(bf16_ok):
        return False
    try:
        return bool(bf16_ok(including_emulation=False))
    except TypeError:
        return bool(bf16_ok())


def _pepsickle_autocast(torch_mod, device, precision):
    prec = (precision or "fp32").strip().lower()
    if prec in ("fp32", "float32", ""):
        return nullcontext()
    dev_type = device.type if hasattr(device, "type") else str(device).split(":", 1)[0].lower()
    if prec == "auto":
        if dev_type == "cuda" and _cuda_bf16_supported(torch_mod):
            return torch_mod.amp.autocast(device_type="cuda", dtype=torch_mod.bfloat16)
        return nullcontext()
    if prec in ("bf16", "bfloat16"):
        dtype = torch_mod.bfloat16
    elif prec in ("fp16", "float16"):
        dtype = torch_mod.float16
    else:
        raise ValueError("Unsupported precision %r" % (precision,))
    if dev_type in ("cuda", "cpu", "mps"):
        amp = getattr(torch_mod, "amp", None)
        autocast = getattr(amp, "autocast", None) if amp is not None else None
        if autocast is not None:
            return autocast(device_type=dev_type, dtype=dtype)
    return nullcontext()


def _get_pepsickle_feature_tables():
    """Return cached ``(ascii_lut, feature_matrix)`` derived from ``pepsickle``."""
    cached = _FEATURE_LUT_CACHE.get("tables")
    if cached is not None:
        return cached
    import numpy as np
    sft = importlib.import_module("pepsickle.sequence_featurization_tools")
    features = sft._features
    keys = list(features.keys())
    ascii_lut = np.full(256, 255, dtype=np.uint8)
    matrix = np.empty((len(keys), len(features[keys[0]])), dtype=np.float32)
    for idx, ch in enumerate(keys):
        matrix[idx] = features[ch]
        ascii_lut[ord(ch)] = idx
        lower = ch.lower()
        if len(lower) == 1 and ord(lower) < 256:
            ascii_lut[ord(lower)] = idx
    ascii_lut.setflags(write=False)
    matrix.setflags(write=False)
    result = (ascii_lut, matrix)
    _FEATURE_LUT_CACHE["tables"] = result
    return result


def predict_pepsickle_neural_batch(
        sequences,
        model,
        *,
        model_type="epitope",
        proteasome_type="C",
        device="cpu",
        batch_size=8192,
        precision="fp32"):
    """Vectorized batched inference for Pepsickle PyTorch neural models.

    Matches ``pepsickle.model_functions.predict_protein_cleavage_locations``
    while extracting all sliding windows with NumPy strides and executing
    ``[seq_mod, motif_mod]`` in large batches on ``cuda``, ``mps``, or ``cpu``.
    """
    if model_type not in ("epitope", "in-vitro-2"):
        raise ValueError(
            "predict_pepsickle_neural_batch only supports neural models, got %r"
            % (model_type,)
        )
    if model_type == "in-vitro-2" and proteasome_type not in ("C", "I"):
        raise ValueError("Proteasome type must be 'C' or 'I', got %r" % (proteasome_type,))
    seq_list = list(sequences)
    if not seq_list:
        return {}

    import numpy as np
    import torch

    ascii_lut, feature_matrix = _get_pepsickle_feature_tables()
    pad = 8 if model_type == "epitope" else 3
    window_size = 2 * pad + 1
    pad_str = "*" * pad

    window_arrays = []
    slices = []
    total_windows = 0
    for seq in seq_list:
        seq_len = len(seq)
        if seq_len <= 1:
            slices.append((total_windows, total_windows))
            continue
        padded = pad_str + seq + pad_str
        raw = np.frombuffer(padded.encode("ascii"), dtype=np.uint8)
        ids = ascii_lut[raw]
        if np.any(ids == 255):
            raise ValueError("Sequence %r contains invalid Pepsickle residue(s)" % (seq,))
        n_win = seq_len - 1
        windows = np.lib.stride_tricks.as_strided(
            ids,
            shape=(n_win, window_size),
            strides=(ids.strides[0], ids.strides[0]),
        )
        window_arrays.append(np.ascontiguousarray(windows))
        slices.append((total_windows, total_windows + n_win))
        total_windows += n_win

    if total_windows == 0:
        return {seq: [0.0] * len(seq) for seq in seq_list}

    all_windows = (
        window_arrays[0]
        if len(window_arrays) == 1
        else np.concatenate(window_arrays, axis=0)
    )

    torch_device = _resolve_worker_device(torch, device)
    seq_mod, motif_mod = model[0], model[1]
    if next(seq_mod.parameters()).device != torch_device:
        seq_mod = seq_mod.to(torch_device)
        model[0] = seq_mod
    if next(motif_mod.parameters()).device != torch_device:
        motif_mod = motif_mod.to(torch_device)
        model[1] = motif_mod
    seq_mod.eval()
    motif_mod.eval()

    dev_feature_table = torch.from_numpy(feature_matrix.copy()).to(torch_device)
    use_cuda_pin = torch_device.type == "cuda"
    step = max(1, int(batch_size))
    all_probs = np.empty(total_windows, dtype=np.float32)

    is_digestion = model_type == "in-vitro-2"
    c_val = 1.0 if proteasome_type == "C" else 0.0
    i_val = 0.0 if proteasome_type == "C" else 1.0

    infer_ctx = getattr(torch, "inference_mode", torch.no_grad)
    with infer_ctx(), _pepsickle_autocast(torch, torch_device, precision):
        for start in range(0, total_windows, step):
            stop = min(start + step, total_windows)
            chunk = torch.from_numpy(all_windows[start:stop])
            if use_cuda_pin and chunk.numel() >= 4096:
                try:
                    chunk = chunk.pin_memory()
                    ids_t = chunk.to(torch_device, non_blocking=True).long()
                except RuntimeError:
                    ids_t = chunk.to(torch_device).long()
            else:
                ids_t = chunk.to(torch_device).long()
            feats = dev_feature_table[ids_t]
            seq_in = feats[:, :, :20]
            motif_in = feats[:, :, 22:]
            if is_digestion:
                bsz = stop - start
                c_prot = torch.full((bsz,), c_val, dtype=torch.float32, device=torch_device)
                i_prot = torch.full((bsz,), i_val, dtype=torch.float32, device=torch_device)
                p1 = torch.exp(seq_mod(seq_in, c_prot, i_prot).float()[:, 1])
                p2 = torch.exp(motif_mod(motif_in, c_prot, i_prot).float()[:, 1])
            else:
                p1 = torch.exp(seq_mod(seq_in).float()[:, 1])
                p2 = torch.exp(motif_mod(motif_in).float()[:, 1])
            probs = (p1 + p2) * 0.5
            all_probs[start:stop] = probs.cpu().numpy()

    results = {}
    for seq, (start, stop) in zip(seq_list, slices):
        if stop == start:
            results[seq] = [0.0] * len(seq)
        else:
            seq_probs = [round(float(x), 4) for x in all_probs[start:stop]]
            seq_probs.append(0.0)
            results[seq] = seq_probs
    return results


def _network_disabled(*args: Any, **kwargs: Any) -> NoReturn:
    raise RuntimeError("Network access is disabled during Pepsickle inference")


def main():
    request = json.load(sys.stdin)
    identity = runtime_identity(request["human_only"], request["model_type"])
    if request.get("operation") == "inventory":
        importlib.import_module("pepsickle")
    if request.get("operation") in ("identity", "inventory"):
        json.dump({"identity": identity}, sys.stdout)
        return
    # Inference uses installed assets only. The Docker launcher additionally
    # disables networking at the container boundary.
    socket.socket.connect = _network_disabled
    setattr(socket, "create_connection", _network_disabled)
    setattr(socket, "getaddrinfo", _network_disabled)
    model, predict = load_pepsickle_model(request["human_only"], request["model_type"])
    if request.get("operation") == "probe":
        json.dump({"identity": identity}, sys.stdout)
        return
    model_type = request["model_type"]
    if model_type in ("epitope", "in-vitro-2"):
        results = predict_pepsickle_neural_batch(
            request["sequences"],
            model,
            model_type=model_type,
            proteasome_type=request.get("proteasome_type") or "C",
            device=request.get("device") or "cpu",
            batch_size=request.get("batch_size") or 8192,
            precision=request.get("precision") or "fp32",
        )
    else:
        results = {}
        for sequence in request["sequences"]:
            predictions = predict(
                sequence, model, mod_type=model_type,
                proteasome_type=request["proteasome_type"] or "C",
                threshold=request["threshold"])
            results[sequence] = [float(entry[2]) for entry in predictions]
    json.dump({"identity": identity, "results": results}, sys.stdout, allow_nan=False)


if __name__ == "__main__":
    main()
