"""Offline inference using the verified upstream Python modules.

Executed with run_python_sidecar in a private directory containing only the
requested sources. No training, package installation or model downloads.
"""

from contextlib import nullcontext
from importlib import import_module
import json
from pathlib import Path
import sys

import pandas as pd
import torch
from torch.utils.data import DataLoader


def _autocast_context(device, precision):
    prec = (precision or "fp32").strip().lower()
    if prec in ("fp32", "float32", ""):
        return nullcontext()
    dev_type = str(device).split(":", 1)[0].strip().lower()
    if prec == "auto":
        if dev_type == "cuda" and torch.cuda.is_bf16_supported():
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


def mhcprime(weights, rows, *, device="cpu", batch_size=None):
    """Run the native no-flank model and convert its global rank to lower-is-better."""
    sys.path.insert(0, str(Path("src").resolve()))
    upstream = import_module("mhcprime")

    table = pd.DataFrame(rows, columns=["seq", "allele"])
    supported = upstream.load_default_mhc_pseudosequences()
    missing = sorted(set(table.allele) - supported.keys())
    if missing:
        raise ValueError(f"MHCPrime has no pseudosequence for {missing}")
    model, tokenizer, _ = upstream.load_mhcprime_model(
        weights / "checkpoints/mhcprime_base/model_final.pt", device=device)
    # The published head and forward() both squeeze the last dimension.
    # Keep [batch, 1] at their boundary so one row never becomes a scalar.
    model.ffnn_head.register_forward_hook(
        lambda module, inputs, output: output.unsqueeze(-1) if output.ndim == 1 else output)
    scored = upstream.predict_dataframe(
        model=model, df=table, tokenizer=tokenizer, device=device, mode="fast",
        batch_size=batch_size or 256, num_workers=0, score_col="mhcprime", prediction_threshold=None)
    if scored[["seq", "allele"]].values.tolist() != rows:
        raise ValueError("MHCPrime changed input order or dropped rows")
    return list(zip(scored.mhcprime.tolist(), (100 - scored.mhcprime_rank).tolist()))


def hlaiipred(weights, rows, *, device="cpu", batch_size=None):
    """Average both model probabilities as in predict_peptide_example.py."""
    upstream = import_module("hlapred.predict")

    torch_device = torch.device(device)
    peptides = [p for p, _ in rows]
    alleles = [[a] for _, a in rows]
    scores = []
    for model_index in range(2):
        predictor = upstream.HLAIIPredict(weights / "models", model_index, torch_device, weights / "mhcII")
        try:
            data = predictor.prepare_input(peptides, alleles)
        except KeyError as error:
            raise ValueError(f"HLAIIPred has no pseudosequence for {error}") from error
        # The upstream predict() creates a second worker even on CPU. Use
        # its own dataset and forward pass in this already isolated process.
        batches = DataLoader(
            upstream.AntibodyDataset(data),
            batch_size=batch_size or 128,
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
            logits, _, _ = predictor.model(p, p_mask, a, a_mask, k_mask, y=None, compile_att=False)
            outputs.append(logits.float().sigmoid().reshape(-1).detach().cpu())
        scores.append(torch.cat(outputs))
    return [(value, None) for value in torch.stack(scores).mean(0).tolist()]


def prepibind(weights, rows, checkpoint, *, device="cpu", batch_size=None):
    """Run the research checkpoint with the full HLA store and its slicing coordinates."""
    inference = import_module("prepibind.inference")

    table = pd.DataFrame(rows, columns=["Epitope", "MHC"])
    table.to_csv("input.csv", index=False)
    config = inference.load_config(
        "configs/predict/config_demo.py", test_path="input.csv",
        hla_path="data/mhc_mapping/HLA2_IMGT_MSA_idx_edit.csv",
        hla_emb_path=weights / "emb_hla_esmc_small_0430.h5",
        esm_chkp_path=weights / "esmc_300m_2024_12_v0_fp16.pth",
        chkp_path=weights / checkpoint, num_workers=0, plot=False)
    data = config["Data"]
    provider = inference.DataProvider(
        epi_path=data["test_path"], epi_args=data["test_args"],
        hla_path=data["hla_path"], hla_args=data["hla_args"])
    if provider.df_epi[["Epitope", "MHC"]].values.tolist() != rows:
        raise ValueError("PREpiBind changed input order or dropped rows")
    missing = {chain for _, pair in rows for chain in pair.split("_")} - provider.hla_seq_map.keys()
    if missing:
        raise ValueError(f"PREpiBind has no research mapping for {sorted(missing)}")
    dataset = config["encoder"](provider, **config["encoder_args"])
    batches = DataLoader(
        dataset,
        batch_size=batch_size or 64,
        collate_fn=config["collate_fn"],
        num_workers=0,
    )
    torch_device = torch.device(device)
    model = inference.load_unified_model(config, torch_device)
    logits = inference.test_model(model, batches, torch_device)
    return [(value, None) for value in torch.as_tensor(logits).float().sigmoid().reshape(-1).detach().cpu().tolist()]


def main():
    """Write exactly one score and optional rank per requested pair."""
    if torch.torch_version.TorchVersion(torch.__version__) < "2.6":
        raise RuntimeError("These checkpoints require torch >= 2.6 for weights-only loading.")
    torch.set_num_threads(min(torch.get_num_threads(), 4))
    args = sys.argv[1:]
    if len(args) not in (3, 4, 5, 6):
        raise ValueError(
            "Expected arguments: <name> <weights_root> <checkpoint> [device] [batch_size] [precision]"
        )
    name, root, checkpoint = args[:3]
    device = args[3] if len(args) >= 4 else "cpu"
    batch_size = int(args[4]) if (len(args) >= 5 and args[4]) else None
    precision = args[5] if len(args) >= 6 else "fp32"
    rows = json.loads(Path("pairs.json").read_text())
    weights = Path(root)
    with torch.inference_mode(), _autocast_context(device, precision):
        if name == "mhcprime":
            results = mhcprime(weights, rows, device=device, batch_size=batch_size)
        elif name == "hlaiipred":
            results = hlaiipred(weights, rows, device=device, batch_size=batch_size)
        elif name == "prepibind":
            results = prepibind(weights, rows, checkpoint, device=device, batch_size=batch_size)
        else:
            raise ValueError(f"Unknown predictor {name}")
    Path("scores.json").write_text(json.dumps(results, allow_nan=False))


if __name__ == "__main__":
    main()
