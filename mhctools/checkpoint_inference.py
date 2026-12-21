"""Offline CPU inference using the verified upstream Python modules.

Executed with run_python_sidecar in a private directory containing only the
requested sources. No training, package installation or model downloads.
"""

from importlib import import_module
import json
from pathlib import Path
import sys

import pandas as pd
import torch
from torch.utils.data import DataLoader


def mhcprime(weights, rows):
    """Run the native no-flank model and convert its global rank to lower-is-better."""
    sys.path.insert(0, str(Path("src").resolve()))
    upstream = import_module("mhcprime")

    table = pd.DataFrame(rows, columns=["seq", "allele"])
    supported = upstream.load_default_mhc_pseudosequences()
    missing = sorted(set(table.allele) - supported.keys())
    if missing:
        raise ValueError(f"MHCPrime has no pseudosequence for {missing}")
    model, tokenizer, _ = upstream.load_mhcprime_model(
        weights / "checkpoints/mhcprime_base/model_final.pt", device="cpu")
    # The published head and forward() both squeeze the last dimension.
    # Keep [batch, 1] at their boundary so one row never becomes a scalar.
    model.ffnn_head.register_forward_hook(
        lambda module, inputs, output: output.unsqueeze(-1) if output.ndim == 1 else output)
    scored = upstream.predict_dataframe(
        model=model, df=table, tokenizer=tokenizer, device="cpu", mode="fast",
        batch_size=256, num_workers=0, score_col="mhcprime", prediction_threshold=None)
    if scored[["seq", "allele"]].values.tolist() != rows:
        raise ValueError("MHCPrime changed input order or dropped rows")
    return list(zip(scored.mhcprime.tolist(), (100 - scored.mhcprime_rank).tolist()))


def hlaiipred(weights, rows):
    """Average both model probabilities as in predict_peptide_example.py."""
    upstream = import_module("hlapred.predict")

    peptides = [p for p, _ in rows]
    alleles = [[a] for _, a in rows]
    scores = []
    for model_index in range(2):
        predictor = upstream.HLAIIPredict(weights / "models", model_index, torch.device("cpu"), weights / "mhcII")
        try:
            data = predictor.prepare_input(peptides, alleles)
        except KeyError as error:
            raise ValueError(f"HLAIIPred has no pseudosequence for {error}") from error
        # The upstream predict() creates a second worker even on CPU. Use
        # its own dataset and forward pass in this already isolated process.
        batches = DataLoader(upstream.AntibodyDataset(data), batch_size=128, shuffle=False, num_workers=0)
        outputs = []
        for p, p_mask, k_mask, a, a_mask, _, _ in batches:
            logits, _, _ = predictor.model(p, p_mask, a, a_mask, k_mask, y=None, compile_att=False)
            outputs.append(logits.sigmoid().reshape(-1))
        scores.append(torch.cat(outputs))
    return [(value, None) for value in torch.stack(scores).mean(0).tolist()]


def prepibind(weights, rows, checkpoint):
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
    batches = DataLoader(dataset, batch_size=64, collate_fn=config["collate_fn"], num_workers=0)
    device = torch.device("cpu")
    model = inference.load_unified_model(config, device)
    logits = inference.test_model(model, batches, device)
    return [(value, None) for value in torch.as_tensor(logits).sigmoid().reshape(-1).tolist()]


def main():
    """Write exactly one score and optional rank per requested pair."""
    if torch.torch_version.TorchVersion(torch.__version__) < "2.6":
        raise RuntimeError("These checkpoints require torch >= 2.6 for weights-only loading.")
    torch.set_num_threads(min(torch.get_num_threads(), 4))
    name, root, checkpoint = sys.argv[1:]
    rows = json.loads(Path("pairs.json").read_text())
    weights = Path(root)
    with torch.no_grad():
        if name == "mhcprime":
            results = mhcprime(weights, rows)
        elif name == "hlaiipred":
            results = hlaiipred(weights, rows)
        elif name == "prepibind":
            results = prepibind(weights, rows, checkpoint)
        else:
            raise ValueError(f"Unknown predictor {name}")
    Path("scores.json").write_text(json.dumps(results, allow_nan=False))


if __name__ == "__main__":
    main()
