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
"""

from __future__ import annotations

import ast
import importlib
from contextlib import nullcontext
import json
from pathlib import Path
import sys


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


def _build_threshold_tensor(
        allele_keys: list[str],
        pseudoseqs: dict[str, str],
        thresholds_ba: dict,
        thresholds_el: dict):
    import numpy as np

    unique_keys = list(dict.fromkeys(allele_keys))
    per_key = {}
    for key in unique_keys:
        pseq = pseudoseqs[key]
        if pseq not in thresholds_ba or pseq not in thresholds_el:
            raise ValueError(
                f"DeepMHCIIpro threshold table is missing pseudosequence for {key!r}"
            )
        ba_entry = thresholds_ba[pseq]
        el_entry = thresholds_el[pseq]
        intervals = np.asarray([ba_entry[0], el_entry[0]], dtype=np.float32)
        params = np.asarray([ba_entry[1], el_entry[1]], dtype=np.float32)
        per_key[key] = np.concatenate(
            [intervals[:, 1:, None], params], axis=-1
        ).astype(np.float32)
    return np.stack([per_key[key] for key in allele_keys], axis=0)


def main(argv: list[str]) -> int:
    if len(argv) != 3:
        sys.stderr.write(
            "Usage: deepmhciipro_sidecar.py <request.json> <response.json>\n"
        )
        return 2
    request_path = Path(argv[1])
    response_path = Path(argv[2])
    request = json.loads(request_path.read_text(encoding="utf-8"))

    package_root = Path(request["package_root"]).resolve()
    if str(package_root) not in sys.path:
        sys.path.insert(0, str(package_root))

    import numpy as np
    import torch

    # Importing upstream deepmhc registers sys.modules['deepmhcii'] = deepmhc.deepmhcii.
    importlib.import_module("deepmhc")
    data_utils = importlib.import_module("deepmhc.deepmhcii.data_utils")
    networks = importlib.import_module("deepmhc.deepmhcii.networks")
    ACIDS = data_utils.ACIDS
    BA_TYPE = data_utils.BA_TYPE
    EL_TYPE = data_utils.EL_TYPE
    Ensemble_Models = networks.Ensemble_Models

    use_context = bool(request["use_context"])
    reverse = bool(request["reverse"])
    start_id = int(request["start_id"])
    num_models = int(request["num_models"])
    batch_size = int(request["batch_size"])
    device_name = str(request["device"])
    precision_name = str(request.get("precision") or "fp32").strip().lower()
    weight_prefix = str(request.get("weight_prefix", "PMC"))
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

    items = request["items"]
    if not items:
        response_path.write_text(json.dumps({"rows": []}), encoding="utf-8")
        return 0

    acid_index = {ch: i for i, ch in enumerate(ACIDS)}
    unk_idx = acid_index["-"]
    pad_idx = 0

    peptides = [item["peptide"] for item in items]
    allele_keys = [item["allele_key"] for item in items]
    contexts = [item["context"] for item in items]

    for key in set(allele_keys):
        if key not in pseudoseqs:
            raise ValueError(f"Unsupported DeepMHCIIpro allele key: {key!r}")

    peptide_rows = []
    context_rows = []
    mhc_rows = []
    for pep, key, ctx in zip(peptides, allele_keys, contexts, strict=True):
        p_idx = [acid_index.get(ch, unk_idx) for ch in pep][:peptide_len]
        peptide_rows.append(
            [pad_idx] * peptide_pad
            + p_idx
            + [pad_idx] * (peptide_len - len(p_idx))
            + [pad_idx] * peptide_pad
        )
        c_idx = [acid_index.get(ch, unk_idx) for ch in ctx][:12]
        if len(c_idx) < 12:
            c_idx.extend([pad_idx] * (12 - len(c_idx)))
        context_rows.append(c_idx)
        m_seq = pseudoseqs[key]
        if len(m_seq) != mhc_len:
            raise ValueError(
                f"Expected {mhc_len}-aa pseudosequence for {key!r}, got {len(m_seq)}"
            )
        mhc_rows.append([acid_index.get(ch, unk_idx) for ch in m_seq])

    peptide_arr = np.asarray(peptide_rows, dtype=np.int64)
    context_arr = np.asarray(context_rows, dtype=np.int64)
    mhc_arr = np.asarray(mhc_rows, dtype=np.int64)
    thr_arr = _build_threshold_tensor(
        allele_keys, pseudoseqs, thresholds_ba, thresholds_el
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
            state = torch.load(
                str(ckpt_path), map_location=device, weights_only=True
            )
        except TypeError:
            state = torch.load(str(ckpt_path), map_location=device)
        member.load_state_dict(state)
    ensemble.eval()

    def _autocast_ctx():
        if precision_name in ("fp32", "float32", ""):
            return nullcontext()
        dev_type = device.type
        if precision_name == "auto":
            if dev_type == "cuda" and torch.cuda.is_bf16_supported():
                return torch.amp.autocast(device_type="cuda", dtype=torch.bfloat16)
            return nullcontext()
        if precision_name in ("bf16", "bfloat16"):
            dtype = torch.bfloat16
        elif precision_name in ("fp16", "float16"):
            dtype = torch.float16
        else:
            raise ValueError(f"Unsupported precision {precision_name!r}")
        if dev_type in ("cuda", "cpu", "mps"):
            return torch.amp.autocast(device_type=dev_type, dtype=dtype)
        return nullcontext()

    rows = []
    with torch.inference_mode(), _autocast_ctx():
        for start in range(0, len(items), batch_size):
            stop = min(start + batch_size, len(items))
            b_pep = torch.as_tensor(peptide_arr[start:stop], dtype=torch.long, device=device)
            b_thr = torch.as_tensor(thr_arr[start:stop], dtype=torch.float32, device=device)
            b_ctx = torch.as_tensor(context_arr[start:stop], dtype=torch.long, device=device)
            b_mhc = torch.as_tensor(mhc_arr[start:stop], dtype=torch.long, device=device)
            b_bags = torch.ones(stop - start, dtype=torch.long, device=device)

            out = ensemble(b_pep, b_thr, b_ctx, b_mhc, b_bags, inverse=reverse)
            out_np = out.float().detach().cpu().numpy()

            for offset in range(stop - start):
                pep = peptides[start + offset]
                n_cores = max(1, len(pep) - 8)
                el_score = float(out_np[offset, EL_TYPE, -2, 0])
                el_rank = float(out_np[offset, EL_TYPE, -1, 0])
                ba_score = float(out_np[offset, BA_TYPE, -2, 0])
                ba_rank = float(out_np[offset, BA_TYPE, -1, 0])
                core_scores = out_np[offset, EL_TYPE, :n_cores, 0]
                core_flags = out_np[offset, EL_TYPE, :n_cores, 1]
                core_start = int(np.argmax(core_scores))
                binding_core = pep[core_start:core_start + 9]
                reverse_binding = bool(core_flags[core_start] > 0.5)
                rows.append({
                    "el_score": el_score,
                    "el_rank": el_rank,
                    "ba_score": ba_score,
                    "ba_rank": ba_rank,
                    "core_start": core_start,
                    "binding_core": binding_core,
                    "reverse_binding": reverse_binding,
                })

    response_path.write_text(json.dumps({"rows": rows}), encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))
