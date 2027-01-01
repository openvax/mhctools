"""Offline inference using the verified upstream Python modules.

Executed in a private directory containing only the requested sources. Supports
both one-shot CLI mode and persistent ``--serve`` warm-worker mode (#951) so
weights (including ESMC-300M for PREpiBind and both HLAIIPred folds) remain
resident in GPU/CPU memory across batches with zero per-call reload overhead.
"""

from contextlib import nullcontext
import gc
from importlib import import_module
import json
from pathlib import Path
import sys
import traceback

import numpy as np
import pandas as pd
import torch
from torch.utils.data import DataLoader

WARM_RESPONSE_PREFIX = "__MHCTOOLS_WARM_RESPONSE__ "


def _cuda_bf16_supported() -> bool:
    """Return True iff CUDA reports native (non-emulated) bfloat16 support."""
    if not torch.cuda.is_available():
        return False
    bf16_ok = getattr(torch.cuda, "is_bf16_supported", None)
    if not callable(bf16_ok):
        return False
    try:
        return bool(bf16_ok(including_emulation=False))
    except TypeError:
        return bool(bf16_ok())


def _autocast_context(device, precision):
    prec = (precision or "fp32").strip().lower()
    if prec in ("fp32", "float32", ""):
        return nullcontext()
    dev_type = str(device).split(":", 1)[0].strip().lower()
    if prec == "auto":
        if dev_type == "cuda" and _cuda_bf16_supported():
            return torch.amp.autocast(device_type="cuda", dtype=torch.bfloat16)
        return nullcontext()
    if prec in ("bf16", "bfloat16"):
        dtype = torch.bfloat16
    elif prec in ("fp16", "float16"):
        dtype = torch.float16
    else:
        raise ValueError(f"Unsupported precision {precision!r}")
    if dev_type in ("cuda", "cpu", "mps"):
        return torch.amp.autocast(device_type=dev_type, dtype=dtype)
    return nullcontext()


def _is_oom_error(exc: BaseException) -> bool:
    if isinstance(exc, torch.OutOfMemoryError):
        return True
    if isinstance(exc, RuntimeError):
        msg = str(exc).lower()
        return "out of memory" in msg or "mps backend out of memory" in msg
    return False


def release_device_memory(device: str) -> None:
    """Release unused PyTorch CUDA/MPS caching-allocator blocks."""
    dev_type = str(device).split(":", 1)[0].strip().lower()
    if dev_type == "cuda" and torch.cuda.is_available():
        gc.collect()
        torch.cuda.empty_cache()
        ipc_collect = getattr(torch.cuda, "ipc_collect", None)
        if callable(ipc_collect):
            ipc_collect()
    elif (
        dev_type == "mps"
        and hasattr(torch, "mps")
        and hasattr(torch.mps, "empty_cache")
    ):
        gc.collect()
        torch.mps.empty_cache()


def _mhcprime_use_bf16(device: str, precision: str) -> bool:
    """Decide whether upstream ``mhcprime`` fast mode should cast to bfloat16."""
    dev_type = str(device).split(":", 1)[0].strip().lower()
    if dev_type != "cuda":
        return False
    prec = (precision or "fp32").strip().lower()
    if prec in ("bf16", "bfloat16"):
        return True
    if prec == "auto":
        return _cuda_bf16_supported()
    return False


def _run_with_oom_backoff(fn, batch_size: int, device: str):
    """Run ``fn(current_batch_size)``, halving on GPU OOM down to batch size 1."""
    current = max(1, int(batch_size))
    while True:
        try:
            return fn(current)
        except Exception as exc:
            if not _is_oom_error(exc) or current <= 1:
                raise
            exc.__traceback__ = None
            del exc
            release_device_memory(device)
            current = max(1, current // 2)


def _read_pairs(path: Path) -> list[list[str]]:
    if path.suffix == ".tsv":
        rows = []
        with path.open("r", encoding="utf-8") as handle:
            for line in handle:
                line = line.rstrip("\r\n")
                if not line:
                    continue
                pep, allele = line.split("\t", 1)
                rows.append([pep, allele])
        return rows
    return json.loads(path.read_text(encoding="utf-8"))


def _write_scores(path: Path, results: list[tuple[float, float | None]]) -> None:
    if path.suffix == ".npz":
        scores = np.asarray([r[0] for r in results], dtype=np.float64)
        has_ranks = any(r[1] is not None for r in results)
        ranks = np.asarray(
            [np.nan if r[1] is None else float(r[1]) for r in results],
            dtype=np.float64,
        )
        np.savez(path, scores=scores, ranks=ranks, has_ranks=np.asarray(has_ranks))
    else:
        path.write_text(json.dumps(results, allow_nan=False), encoding="utf-8")


def _load_mhcprime(weights: Path, device: str):
    src_path = str(Path("src").resolve())
    if src_path not in sys.path:
        sys.path.insert(0, src_path)
    upstream = import_module("mhcprime")
    supported = upstream.load_default_mhc_pseudosequences()
    model, tokenizer, _ = upstream.load_mhcprime_model(
        weights / "checkpoints/mhcprime_base/model_final.pt", device=device
    )
    # The published head and forward() both squeeze the last dimension.
    # Keep [batch, 1] at their boundary so one row never becomes a scalar.
    model.ffnn_head.register_forward_hook(
        lambda module, inputs, output: output.unsqueeze(-1) if output.ndim == 1 else output
    )
    model.eval()
    return {
        "upstream": upstream,
        "supported": supported,
        "model": model,
        "tokenizer": tokenizer,
    }


def _score_mhcprime(state, rows, *, device="cpu", batch_size=None, precision="fp32"):
    upstream = state["upstream"]
    table = pd.DataFrame(rows, columns=["seq", "allele"])
    missing = sorted(set(table.allele) - state["supported"].keys())
    if missing:
        raise ValueError(f"MHCPrime has no pseudosequence for {missing}")
    use_bf16 = _mhcprime_use_bf16(device, precision)

    def _run(bsz):
        scored = upstream.predict_dataframe(
            model=state["model"],
            df=table,
            tokenizer=state["tokenizer"],
            device=device,
            mode="fast",
            batch_size=bsz,
            num_workers=0,
            score_col="mhcprime",
            prediction_threshold=None,
            use_bf16=use_bf16,
            disable_tqdm=True,
        )
        if scored[["seq", "allele"]].values.tolist() != rows:
            raise ValueError("MHCPrime changed input order or dropped rows")
        return list(zip(scored.mhcprime.tolist(), (100 - scored.mhcprime_rank).tolist()))

    return _run_with_oom_backoff(_run, batch_size or 256, device)


def mhcprime(weights, rows, *, device="cpu", batch_size=None, precision="fp32"):
    """Run the native no-flank model and convert its global rank to lower-is-better."""
    state = _load_mhcprime(weights, device)
    return _score_mhcprime(state, rows, device=device, batch_size=batch_size, precision=precision)


def _load_hlaiipred(weights: Path, device: str):
    upstream = import_module("hlapred.predict")
    torch_device = torch.device(device)
    predictors = [
        upstream.HLAIIPredict(weights / "models", idx, torch_device, weights / "mhcII")
        for idx in range(2)
    ]
    for predictor in predictors:
        predictor.model.eval()
    return {
        "upstream": upstream,
        "torch_device": torch_device,
        "predictors": predictors,
    }


def _score_hlaiipred(state, rows, *, device="cpu", batch_size=None):
    upstream = state["upstream"]
    torch_device = state["torch_device"]
    peptides = [p for p, _ in rows]
    alleles = [[a] for _, a in rows]

    def _run(bsz):
        scores = []
        for predictor in state["predictors"]:
            try:
                data = predictor.prepare_input(peptides, alleles)
            except KeyError as error:
                raise ValueError(f"HLAIIPred has no pseudosequence for {error}") from error
            batches = DataLoader(
                upstream.AntibodyDataset(data),
                batch_size=bsz,
                shuffle=False,
                num_workers=0,
            )
            outputs = []
            for p, p_mask, k_mask, a, a_mask, _, _ in batches:
                p = p.to(torch_device)
                p_mask = p_mask.to(torch_device)
                k_mask = k_mask.to(torch_device)
                a = a.to(torch_device)
                a_mask = a_mask.to(torch_device)
                logits, _, _ = predictor.model(
                    p, p_mask, a, a_mask, k_mask, y=None, compile_att=False
                )
                outputs.append(logits.float().sigmoid().reshape(-1).detach().cpu())
            scores.append(torch.cat(outputs))
        return [(value, None) for value in torch.stack(scores).mean(0).tolist()]

    return _run_with_oom_backoff(_run, batch_size or 128, device)


def hlaiipred(weights, rows, *, device="cpu", batch_size=None):
    """Average both model probabilities as in predict_peptide_example.py."""
    state = _load_hlaiipred(weights, device)
    return _score_hlaiipred(state, rows, device=device, batch_size=batch_size)


def _load_prepibind(weights: Path, checkpoint: str, device: str):
    inference = import_module("prepibind.inference")
    torch_device = torch.device(device)
    seed_csv = Path("_seed_input.csv")
    pd.DataFrame([["PVSKMRMATPLLMQA", "HLA-DRB1*01:01"]], columns=["Epitope", "MHC"]).to_csv(
        seed_csv, index=False
    )
    config = inference.load_config(
        "configs/predict/config_demo.py",
        test_path=str(seed_csv),
        hla_path="data/mhc_mapping/HLA2_IMGT_MSA_idx_edit.csv",
        hla_emb_path=weights / "emb_hla_esmc_small_0430.h5",
        esm_chkp_path=weights / "esmc_300m_2024_12_v0_fp16.pth",
        chkp_path=weights / checkpoint,
        num_workers=0,
        plot=False,
    )
    model = inference.load_unified_model(config, torch_device)
    model.eval()
    return {
        "inference": inference,
        "torch_device": torch_device,
        "config": config,
        "model": model,
    }


def _score_prepibind(state, rows, *, device="cpu", batch_size=None):
    inference = state["inference"]
    config = state["config"]
    torch_device = state["torch_device"]
    model = state["model"]

    input_csv = Path("input.csv")
    pd.DataFrame(rows, columns=["Epitope", "MHC"]).to_csv(input_csv, index=False)
    data = config["Data"]
    provider = inference.DataProvider(
        epi_path=str(input_csv),
        epi_args=data["test_args"],
        hla_path=data["hla_path"],
        hla_args=data["hla_args"],
    )
    if provider.df_epi[["Epitope", "MHC"]].values.tolist() != rows:
        raise ValueError("PREpiBind changed input order or dropped rows")
    missing = {chain for _, pair in rows for chain in pair.split("_")} - provider.hla_seq_map.keys()
    if missing:
        raise ValueError(f"PREpiBind has no research mapping for {sorted(missing)}")
    dataset = config["encoder"](provider, **config["encoder_args"])

    def _run(bsz):
        batches = DataLoader(
            dataset,
            batch_size=bsz,
            collate_fn=config["collate_fn"],
            num_workers=0,
        )
        logits = inference.test_model(model, batches, torch_device)
        return [
            (value, None)
            for value in torch.as_tensor(logits).float().sigmoid().reshape(-1).detach().cpu().tolist()
        ]

    return _run_with_oom_backoff(_run, batch_size or 64, device)


def prepibind(weights, rows, checkpoint, *, device="cpu", batch_size=None):
    """Run the research checkpoint with the full HLA store and its slicing coordinates."""
    state = _load_prepibind(weights, checkpoint, device)
    return _score_prepibind(state, rows, device=device, batch_size=batch_size)


def _load_model_state(name: str, weights: Path, checkpoint: str, device: str):
    if name == "mhcprime":
        return _load_mhcprime(weights, device)
    if name == "hlaiipred":
        return _load_hlaiipred(weights, device)
    if name == "prepibind":
        return _load_prepibind(weights, checkpoint, device)
    raise ValueError(f"Unknown predictor {name}")


def _score_with_state(
    name: str,
    state,
    rows,
    *,
    device: str,
    batch_size: int | None,
    precision: str = "fp32",
):
    if name == "mhcprime":
        return _score_mhcprime(
            state, rows, device=device, batch_size=batch_size, precision=precision
        )
    if name == "hlaiipred":
        return _score_hlaiipred(state, rows, device=device, batch_size=batch_size)
    if name == "prepibind":
        return _score_prepibind(state, rows, device=device, batch_size=batch_size)
    raise ValueError(f"Unknown predictor {name}")


def _run_predict_request(
    name: str,
    state,
    req: dict,
    *,
    device: str,
    precision: str,
) -> int:
    input_path = Path(req["input_path"])
    output_path = Path(req["output_path"])
    batch_size = req.get("batch_size")
    rows = _read_pairs(input_path)
    if not rows:
        results: list[tuple[float, float | None]] = []
    else:
        with torch.inference_mode(), _autocast_context(device, precision):
            results = _score_with_state(
                name,
                state,
                rows,
                device=device,
                batch_size=batch_size,
                precision=precision,
            )
    _write_scores(output_path, results)
    return len(results)


def _serve(name: str, weights: Path, checkpoint: str, device: str, precision: str) -> int:
    """Serve repeated prediction batches over line-framed stdin/stdout."""
    proto_out = sys.stdout
    sys.stdout = sys.stderr
    state = None

    def _emit(obj: dict) -> None:
        proto_out.write(WARM_RESPONSE_PREFIX + json.dumps(obj, separators=(",", ":")) + "\n")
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
                state = _load_model_state(name, weights, checkpoint, device)
            count = _run_predict_request(
                name, state, req, device=device, precision=precision
            )
            release_device_memory(device)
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
            release_device_memory(device)
            _emit(err_payload)
    return 0


def main():
    """Run one-shot inference or persistent ``--serve`` warm-worker mode."""
    if torch.torch_version.TorchVersion(torch.__version__) < "2.6":
        raise RuntimeError("These checkpoints require torch >= 2.6 for weights-only loading.")
    torch.set_num_threads(min(torch.get_num_threads(), 4))
    args = sys.argv[1:]
    if args and args[0] == "--serve":
        if len(args) != 6:
            raise ValueError(
                "Expected arguments: --serve <name> <weights_root> <checkpoint> <device> <precision>"
            )
        _, name, root, checkpoint, device, precision = args
        raise SystemExit(_serve(name, Path(root), checkpoint, device, precision))

    if len(args) not in (3, 4, 5, 6):
        raise ValueError(
            "Expected arguments: <name> <weights_root> <checkpoint> [device] [batch_size] [precision]"
        )
    name, root, checkpoint = args[:3]
    device = args[3] if len(args) >= 4 else "cpu"
    batch_size = int(args[4]) if (len(args) >= 5 and args[4]) else None
    precision = args[5] if len(args) >= 6 else "fp32"
    rows = _read_pairs(Path("pairs.json"))
    weights = Path(root)
    with torch.inference_mode(), _autocast_context(device, precision):
        state = _load_model_state(name, weights, checkpoint, device)
        results = _score_with_state(
            name, state, rows, device=device, batch_size=batch_size, precision=precision
        )
    _write_scores(Path("scores.json"), results)


if __name__ == "__main__":
    main()
