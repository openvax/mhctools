# Copyright (c) 2026 Mount Sinai School of Medicine
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0

"""Isolated subprocess inference worker for DeepMHCIIpro.

DeepMHCIIpro (https://github.com/ZhuLab-Fudan/DeepMHCIIpro; Zenodo record
22004639) is distributed under GPL-3.0-or-later. Running upstream ``deepmhc``
only inside this standalone subprocess keeps the Apache-2.0 ``mhctools`` host
process free of GPL imports while executing the exact upstream PyTorch model
classes and weights.

Supports both one-shot CLI mode and persistent ``--serve`` warm-worker mode
(#951) so the 25-model PyTorch ensemble, pseudosequence embeddings, and
threshold tables stay resident across repeated prediction calls.
"""

from __future__ import annotations

import ast
from contextlib import nullcontext
import gc
import importlib
import json
from pathlib import Path
import sys
import traceback

WARM_RESPONSE_PREFIX = "__MHCTOOLS_WARM_RESPONSE__ "


def _parse_scalar(text: str):
    cleaned = text.strip()
    if cleaned in ("True", "true"):
        return True
    if cleaned in ("False", "false"):
        return False
    if cleaned in ("None", "null", "~"):
        return None
    if cleaned.startswith("[") and cleaned.endswith("]"):
        return ast.literal_eval(cleaned)
    try:
        return int(cleaned)
    except ValueError:
        pass
    try:
        return float(cleaned)
    except ValueError:
        pass
    if (len(cleaned) >= 2
            and cleaned[0] == cleaned[-1]
            and cleaned[0] in ("'", '"')):
        return cleaned[1:-1]
    return cleaned


def _load_simple_yaml(path: Path) -> dict:
    """Parse DeepMHCIIpro's flat/nested YAML config without requiring ruamel/PyYAML."""
    try:
        yaml = importlib.import_module("yaml")
        with path.open(encoding="utf-8") as handle:
            loaded = yaml.safe_load(handle)
        if isinstance(loaded, dict):
            return loaded
    except ImportError:
        pass

    root: dict = {}
    stack: list[tuple[int, dict]] = [(-1, root)]
    lines = path.read_text(encoding="utf-8").splitlines()
    idx = 0
    while idx < len(lines):
        raw_line = lines[idx]
        idx += 1
        stripped = raw_line.split("#", 1)[0].rstrip()
        if not stripped.strip():
            continue
        indent = len(raw_line) - len(raw_line.lstrip(" "))
        while len(stack) > 1 and indent <= stack[-1][0]:
            stack.pop()
        target = stack[-1][1]
        key, sep, rest = stripped.strip().partition(":")
        if not sep:
            continue
        key = key.strip()
        val_str = rest.strip()
        if not val_str:
            child: dict = {}
            target[key] = child
            stack.append((indent, child))
        elif val_str == "[":
            # Multi-line nested list (conv_mask).
            buf = ["["]
            depth = 1
            while idx < len(lines) and depth > 0:
                piece = lines[idx].split("#", 1)[0].strip()
                idx += 1
                if not piece:
                    continue
                depth += piece.count("[") - piece.count("]")
                buf.append(piece)
            target[key] = ast.literal_eval(" ".join(buf))
        else:
            target[key] = _parse_scalar(val_str)
    return root


def _load_pseudosequences(path: Path) -> dict[str, str]:
    mapping: dict[str, str] = {}
    with path.open(encoding="utf-8") as handle:
        for line in handle:
            parts = line.split()
            if len(parts) >= 2:
                mapping[parts[0]] = parts[1]
    return mapping


def _build_acid_lut(acids):
    import numpy as np

    acid_index = {ch: i for i, ch in enumerate(acids)}
    unk_idx = acid_index["-"]
    lut = np.full(256, unk_idx, dtype=np.int64)
    for ch, idx in acid_index.items():
        code = ord(ch)
        if code < 256:
            lut[code] = idx
    return lut, acid_index, unk_idx


def _encode_strings_lut(
        strings: list[str],
        lut,
        acid_index: dict[str, int],
        unk_idx: int,
        target_len: int,
        *,
        pad_left: int = 0,
        pad_right: int = 0,
        pad_idx: int = 0):
    import numpy as np

    total_len = pad_left + target_len + pad_right
    out = np.full((len(strings), total_len), pad_idx, dtype=np.int64)
    by_len: dict[int, list[int]] = {}
    for i, text in enumerate(strings):
        by_len.setdefault(min(len(text), target_len), []).append(i)
    for length, indices in by_len.items():
        if length == 0:
            continue
        joined = "".join(strings[i][:length] for i in indices)
        if joined.isascii():
            raw = np.frombuffer(joined.encode("ascii"), dtype=np.uint8).reshape(
                len(indices), length
            )
            out[indices, pad_left:pad_left + length] = lut[raw]
        else:
            for i in indices:
                out[i, pad_left:pad_left + length] = [
                    acid_index.get(ch, unk_idx) for ch in strings[i][:length]
                ]
    return out


def _is_oom_error(exc: BaseException, torch) -> bool:
    oom_cls = getattr(torch, "OutOfMemoryError", None)
    if oom_cls is not None and isinstance(exc, oom_cls):
        return True
    if isinstance(exc, RuntimeError):
        msg = str(exc).lower()
        return "out of memory" in msg or "mps backend out of memory" in msg
    return False


def release_device_memory(device, torch_mod) -> None:
    """Release unused PyTorch CUDA/MPS caching-allocator blocks."""
    dev_type = (
        device.type
        if hasattr(device, "type")
        else str(device).split(":", 1)[0].strip().lower()
    )
    if dev_type == "cuda" and torch_mod.cuda.is_available():
        gc.collect()
        torch_mod.cuda.empty_cache()
        ipc_collect = getattr(torch_mod.cuda, "ipc_collect", None)
        if callable(ipc_collect):
            ipc_collect()
    elif (
        dev_type == "mps"
        and hasattr(torch_mod, "mps")
        and hasattr(torch_mod.mps, "empty_cache")
    ):
        gc.collect()
        torch_mod.mps.empty_cache()


def _run_with_oom_backoff(fn, batch_size: int, device, torch):
    """Run ``fn(current_batch_size)``, halving on GPU OOM down to batch size 1."""
    current = max(1, int(batch_size))
    while True:
        try:
            return fn(current)
        except Exception as exc:
            if not _is_oom_error(exc, torch) or current <= 1:
                raise
            exc.__traceback__ = None
            del exc
            release_device_memory(device, torch)
            current = max(1, current // 2)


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


def _autocast_ctx(device, precision_name: str, torch):
    prec = (precision_name or "fp32").strip().lower()
    if prec in ("fp32", "float32", ""):
        return nullcontext()
    dev_type = device.type
    if prec == "auto":
        if dev_type == "cuda" and _cuda_bf16_supported(torch):
            return torch.amp.autocast(device_type="cuda", dtype=torch.bfloat16)
        return nullcontext()
    if prec in ("bf16", "bfloat16"):
        dtype = torch.bfloat16
    elif prec in ("fp16", "float16"):
        dtype = torch.float16
    else:
        raise ValueError(f"Unsupported precision {precision_name!r}")
    if dev_type in ("cuda", "cpu", "mps"):
        return torch.amp.autocast(device_type=dev_type, dtype=dtype)
    return nullcontext()


def _load_deepmhciipro_state(
        package_root: Path,
        *,
        use_context: bool,
        start_id: int,
        num_models: int,
        device_name: str,
        precision_name: str,
        weight_prefix: str = "PMC") -> dict:
    package_root = package_root.resolve()
    if str(package_root) not in sys.path:
        sys.path.insert(0, str(package_root))

    import torch

    # Importing upstream deepmhc registers sys.modules['deepmhcii'] = deepmhc.deepmhcii.
    importlib.import_module("deepmhc")
    data_utils = importlib.import_module("deepmhc.deepmhcii.data_utils")
    networks = importlib.import_module("deepmhc.deepmhcii.networks")
    ACIDS = data_utils.ACIDS
    BA_TYPE = data_utils.BA_TYPE
    EL_TYPE = data_utils.EL_TYPE
    Ensemble_Models = networks.Ensemble_Models

    weight_name = f"{weight_prefix}-Context" if use_context else weight_prefix
    deepmhc_dir = package_root / "deepmhc"
    cfg_dir = deepmhc_dir / "configure"
    data_dir = deepmhc_dir / "data"
    models_dir = deepmhc_dir / "models" / "mhcii"

    data_cfg = _load_simple_yaml(cfg_dir / "mhcii_data.yaml")
    model_cfg_file = (
        cfg_dir / "deepmhcii_context.yaml"
        if use_context else cfg_dir / "deepmhcii.yaml"
    )
    model_cfg = _load_simple_yaml(model_cfg_file)
    padding_cfg = model_cfg["padding"]
    peptide_len = int(padding_cfg["peptide_len"])
    peptide_pad = int(padding_cfg["peptide_pad"])
    mhc_len = int(padding_cfg["mhc_len"])

    pseudoseqs = _load_pseudosequences(data_dir / data_cfg["mhc_seq"])
    ba_thr_key = "threshold_wc_ba" if use_context else "threshold_woc_ba"
    el_thr_key = "threshold_wc_el" if use_context else "threshold_woc_el"
    thresholds_ba = json.loads(
        (data_dir / data_cfg[ba_thr_key]).read_text(encoding="utf-8")
    )
    thresholds_el = json.loads(
        (data_dir / data_cfg[el_thr_key]).read_text(encoding="utf-8")
    )

    model_paths = [
        models_dir / f"{weight_name}-{model_id}.pt"
        for model_id in range(start_id, start_id + num_models)
    ]
    missing = [str(p) for p in model_paths if not p.is_file()]
    if missing:
        raise FileNotFoundError(
            f"Missing DeepMHCIIpro checkpoint(s): {', '.join(missing[:3])}"
        )

    device = torch.device(device_name)
    model_kwargs = dict(model_cfg["model"])
    model_kwargs.pop("loss_params", None)
    ensemble = Ensemble_Models(
        model_paths=None,
        ensemble_num=num_models,
        pooling=False,
        rank_pred=True,
        **model_kwargs,
    ).to(device)
    for member, ckpt_path in zip(ensemble.models, model_paths, strict=True):
        try:
            state_dict = torch.load(
                str(ckpt_path), map_location=device, weights_only=True
            )
        except TypeError:
            state_dict = torch.load(str(ckpt_path), map_location=device)
        member.load_state_dict(state_dict)
    ensemble.eval()

    lut, acid_index, unk_idx = _build_acid_lut(ACIDS)
    return {
        "torch": torch,
        "device": device,
        "precision": precision_name,
        "ensemble": ensemble,
        "BA_TYPE": BA_TYPE,
        "EL_TYPE": EL_TYPE,
        "peptide_len": peptide_len,
        "peptide_pad": peptide_pad,
        "mhc_len": mhc_len,
        "pseudoseqs": pseudoseqs,
        "thresholds_ba": thresholds_ba,
        "thresholds_el": thresholds_el,
        "lut": lut,
        "acid_index": acid_index,
        "unk_idx": unk_idx,
        "mhc_cache": {},
        "thr_cache": {},
    }


def _encode_alleles_cached(state: dict, allele_keys: list[str]):
    import numpy as np

    pseudoseqs = state["pseudoseqs"]
    thresholds_ba = state["thresholds_ba"]
    thresholds_el = state["thresholds_el"]
    mhc_len = state["mhc_len"]
    lut = state["lut"]
    acid_index = state["acid_index"]
    unk_idx = state["unk_idx"]
    mhc_cache = state["mhc_cache"]
    thr_cache = state["thr_cache"]

    unique_keys = list(dict.fromkeys(allele_keys))
    for key in unique_keys:
        if key not in pseudoseqs:
            raise ValueError(f"Unsupported DeepMHCIIpro allele key: {key!r}")
        pseq = pseudoseqs[key]
        if key not in mhc_cache:
            if len(pseq) != mhc_len:
                raise ValueError(
                    f"Expected {mhc_len}-aa pseudosequence for {key!r}, got {len(pseq)}"
                )
            mhc_cache[key] = _encode_strings_lut(
                [pseq], lut, acid_index, unk_idx, mhc_len
            )[0]
        if key not in thr_cache:
            if pseq not in thresholds_ba or pseq not in thresholds_el:
                raise ValueError(
                    f"DeepMHCIIpro threshold table is missing pseudosequence for {key!r}"
                )
            ba_entry = thresholds_ba[pseq]
            el_entry = thresholds_el[pseq]
            intervals = np.asarray([ba_entry[0], el_entry[0]], dtype=np.float32)
            params = np.asarray([ba_entry[1], el_entry[1]], dtype=np.float32)
            thr_cache[key] = np.concatenate(
                [intervals[:, 1:, None], params], axis=-1
            ).astype(np.float32)

    key_to_idx = {key: i for i, key in enumerate(unique_keys)}
    unique_mhc = np.stack([mhc_cache[key] for key in unique_keys], axis=0)
    unique_thr = np.stack([thr_cache[key] for key in unique_keys], axis=0)
    idx = np.fromiter(
        (key_to_idx[key] for key in allele_keys),
        dtype=np.intp,
        count=len(allele_keys),
    )
    return unique_mhc[idx], unique_thr[idx]


def _score_deepmhciipro_batch(
        state: dict,
        peptides: list[str],
        allele_keys: list[str],
        contexts: list[str],
        *,
        reverse: bool,
        batch_size: int) -> dict:
    import numpy as np

    n = len(peptides)
    if n == 0:
        return {
            "el_score": np.empty(0, dtype=np.float64),
            "el_rank": np.empty(0, dtype=np.float64),
            "ba_score": np.empty(0, dtype=np.float64),
            "ba_rank": np.empty(0, dtype=np.float64),
            "core_start": np.empty(0, dtype=np.int32),
            "reverse_binding": np.empty(0, dtype=np.bool_),
        }

    torch = state["torch"]
    device = state["device"]
    ensemble = state["ensemble"]
    BA_TYPE = state["BA_TYPE"]
    EL_TYPE = state["EL_TYPE"]
    lut = state["lut"]
    acid_index = state["acid_index"]
    unk_idx = state["unk_idx"]

    peptide_arr = _encode_strings_lut(
        peptides,
        lut,
        acid_index,
        unk_idx,
        state["peptide_len"],
        pad_left=state["peptide_pad"],
        pad_right=state["peptide_pad"],
    )
    context_arr = _encode_strings_lut(contexts, lut, acid_index, unk_idx, 12)
    mhc_arr, thr_arr = _encode_alleles_cached(state, allele_keys)
    n_cores_all = np.maximum(
        1, np.fromiter((len(p) for p in peptides), dtype=np.int64, count=n) - 8
    )

    def _run(bsz: int) -> dict:
        el_scores = np.empty(n, dtype=np.float64)
        el_ranks = np.empty(n, dtype=np.float64)
        ba_scores = np.empty(n, dtype=np.float64)
        ba_ranks = np.empty(n, dtype=np.float64)
        core_starts = np.empty(n, dtype=np.int32)
        reverse_flags = np.empty(n, dtype=np.bool_)

        with torch.inference_mode(), _autocast_ctx(device, state["precision"], torch):
            for start in range(0, n, bsz):
                stop = min(start + bsz, n)
                count = stop - start
                b_pep = torch.as_tensor(
                    peptide_arr[start:stop], dtype=torch.long, device=device
                )
                b_thr = torch.as_tensor(
                    thr_arr[start:stop], dtype=torch.float32, device=device
                )
                b_ctx = torch.as_tensor(
                    context_arr[start:stop], dtype=torch.long, device=device
                )
                b_mhc = torch.as_tensor(
                    mhc_arr[start:stop], dtype=torch.long, device=device
                )
                b_bags = torch.ones(count, dtype=torch.long, device=device)

                out = ensemble(b_pep, b_thr, b_ctx, b_mhc, b_bags, inverse=reverse)
                out_np = out.float().detach().cpu().numpy()

                el_scores[start:stop] = out_np[:, EL_TYPE, -2, 0]
                el_ranks[start:stop] = out_np[:, EL_TYPE, -1, 0]
                ba_scores[start:stop] = out_np[:, BA_TYPE, -2, 0]
                ba_ranks[start:stop] = out_np[:, BA_TYPE, -1, 0]

                n_cores_b = n_cores_all[start:stop]
                max_c = min(int(out_np.shape[2]), max(int(v) for v in n_cores_b.tolist()))
                valid_mask = np.arange(max_c)[None, :] < n_cores_b[:, None]
                masked = np.where(valid_mask, out_np[:, EL_TYPE, :max_c, 0], -np.inf)
                best_cores = np.argmax(masked, axis=1)
                row_idx = np.arange(count)
                core_starts[start:stop] = best_cores.astype(np.int32)
                reverse_flags[start:stop] = out_np[row_idx, EL_TYPE, best_cores, 1] > 0.5

        return {
            "el_score": el_scores,
            "el_rank": el_ranks,
            "ba_score": ba_scores,
            "ba_rank": ba_ranks,
            "core_start": core_starts,
            "reverse_binding": reverse_flags,
        }

    return _run_with_oom_backoff(_run, batch_size, device, torch)


def _read_items_tsv(path: Path) -> tuple[list[str], list[str], list[str]]:
    peptides: list[str] = []
    allele_keys: list[str] = []
    contexts: list[str] = []
    with path.open("r", encoding="utf-8") as handle:
        for line in handle:
            stripped = line.rstrip("\r\n")
            if not stripped:
                continue
            parts = stripped.split("\t")
            if len(parts) != 3:
                raise ValueError(
                    f"Expected 3 tab-separated columns in {path}, got {len(parts)}"
                )
            peptides.append(parts[0])
            allele_keys.append(parts[1])
            contexts.append(parts[2])
    return peptides, allele_keys, contexts


def _run_predict_request(state: dict, req: dict) -> int:
    import numpy as np

    peptides, allele_keys, contexts = _read_items_tsv(Path(req["input_path"]))
    arrays = _score_deepmhciipro_batch(
        state,
        peptides,
        allele_keys,
        contexts,
        reverse=bool(req.get("reverse", True)),
        batch_size=int(req.get("batch_size") or 256),
    )
    np.savez(Path(req["output_path"]), **arrays)
    return len(peptides)


def _serve(
        package_root: Path,
        *,
        use_context: bool,
        start_id: int,
        num_models: int,
        device_name: str,
        precision_name: str,
        weight_prefix: str) -> int:
    proto_out = sys.stdout
    sys.stdout = sys.stderr
    state: dict | None = None

    def _emit(obj: dict) -> None:
        proto_out.write(
            WARM_RESPONSE_PREFIX + json.dumps(obj, separators=(",", ":")) + "\n"
        )
        proto_out.flush()

    for raw_line in sys.stdin:
        line = raw_line.strip()
        if not line:
            continue
        try:
            req = json.loads(line)
            op = req.get("op", "predict")
            if op == "shutdown":
                _emit({"ok": True})
                return 0
            if op == "ping":
                _emit({"ok": True})
                continue
            if op != "predict":
                raise ValueError(f"Unknown warm worker op {op!r}")

            if state is None:
                state = _load_deepmhciipro_state(
                    package_root,
                    use_context=use_context,
                    start_id=start_id,
                    num_models=num_models,
                    device_name=device_name,
                    precision_name=precision_name,
                    weight_prefix=weight_prefix,
                )
            count = _run_predict_request(state, req)
            release_device_memory(state["device"], state["torch"])
            _emit({"ok": True, "count": count})
        except Exception as exc:
            err_payload = {
                "ok": False,
                "error_type": type(exc).__name__,
                "error": str(exc),
                "traceback": traceback.format_exc(),
            }
            exc.__traceback__ = None
            del exc
            if state is not None:
                release_device_memory(state["device"], state["torch"])
            else:
                torch_mod = sys.modules.get("torch")
                if torch_mod is not None:
                    release_device_memory(device_name, torch_mod)
            _emit(err_payload)
    return 0


def main(argv: list[str]) -> int:
    if len(argv) >= 2 and argv[1] == "--serve":
        if len(argv) not in (8, 9):
            sys.stderr.write(
                "Usage: deepmhciipro_sidecar.py --serve <package_root> "
                "<use_context_0_1> <start_id> <num_models> <device> <precision> "
                "[weight_prefix]\n"
            )
            return 2
        package_root = Path(argv[2])
        use_context = argv[3] not in ("0", "false", "False", "")
        start_id = int(argv[4])
        num_models = int(argv[5])
        device_name = str(argv[6])
        precision_name = str(argv[7])
        weight_prefix = str(argv[8]) if len(argv) >= 9 else "PMC"
        return _serve(
            package_root,
            use_context=use_context,
            start_id=start_id,
            num_models=num_models,
            device_name=device_name,
            precision_name=precision_name,
            weight_prefix=weight_prefix,
        )

    if len(argv) != 3:
        sys.stderr.write(
            "Usage: deepmhciipro_sidecar.py <request.json> <response.json>\n"
        )
        return 2
    request_path = Path(argv[1])
    response_path = Path(argv[2])
    request = json.loads(request_path.read_text(encoding="utf-8"))

    items = request["items"]
    if not items:
        response_path.write_text(json.dumps({"rows": []}), encoding="utf-8")
        return 0

    state = _load_deepmhciipro_state(
        Path(request["package_root"]),
        use_context=bool(request["use_context"]),
        start_id=int(request["start_id"]),
        num_models=int(request["num_models"]),
        device_name=str(request["device"]),
        precision_name=str(request.get("precision") or "fp32"),
        weight_prefix=str(request.get("weight_prefix", "PMC")),
    )
    peptides = [item["peptide"] for item in items]
    allele_keys = [item["allele_key"] for item in items]
    contexts = [item["context"] for item in items]
    arrays = _score_deepmhciipro_batch(
        state,
        peptides,
        allele_keys,
        contexts,
        reverse=bool(request["reverse"]),
        batch_size=int(request["batch_size"]),
    )

    rows = [
        {
            "el_score": float(arrays["el_score"][i]),
            "el_rank": float(arrays["el_rank"][i]),
            "ba_score": float(arrays["ba_score"][i]),
            "ba_rank": float(arrays["ba_rank"][i]),
            "core_start": int(arrays["core_start"][i]),
            "binding_core": peptides[i][
                int(arrays["core_start"][i]):int(arrays["core_start"][i]) + 9
            ],
            "reverse_binding": bool(arrays["reverse_binding"][i]),
        }
        for i in range(len(items))
    ]
    response_path.write_text(json.dumps({"rows": rows}), encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))
