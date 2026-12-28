# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0

"""Isolated runtime bridge to a user-provided PeptiVerse snapshot.

Runs in the interpreter that owns PeptiVerse's dependency stack (torch,
transformers, xgboost and ESM2) so none of it has to be importable from the
mhctools environment.

The caller selects one exact sequence endpoint: log-trained half-life or the
released CPU SVM CPP classifier. The two unused SMILES embedders are replaced
before construction. Half-life remains the default for existing callers.
"""

from argparse import ArgumentParser
import csv
import importlib
import json
from pathlib import Path
import sys


def _parse_args():
    parser = ArgumentParser()
    parser.add_argument("--home", required=True)
    parser.add_argument("--esm-home", required=True)
    parser.add_argument("--manifest", required=True)
    parser.add_argument("--input", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--device", default="")
    parser.add_argument("--uncertainty", action="store_true")
    parser.add_argument("--endpoint", choices=("half-life", "cpp"), default="half-life")
    return parser.parse_args()


def _verify_tokenized_length(embedder, peptide):
    """Check the exact residue mask that the pinned WTEmbedder uses."""
    tokens = embedder._tokenize([peptide])
    valid = embedder._valid_mask(tokens["input_ids"], tokens["attention_mask"])
    encoded_length = int(valid.sum().item())
    if encoded_length != len(peptide):
        raise RuntimeError(
            "PeptiVerse tokenizer retained %d of %d residues; refusing to "
            "score truncated or altered input" % (encoded_length, len(peptide)))


def _precompute_batched_wt_embeddings(
    embedder, unique_peptides: list[str], batch_size: int | None = None
) -> bool:
    """Verify tokenization and precompute ESM2 embeddings in a single pass.

    Populates upstream ``WTEmbedder._cache_pooled`` and ``_cache_unpooled`` so
    subsequent ``predict_property`` calls reuse the exact embeddings without
    re-tokenizing or running ESM2 a second time. Uses ``batch_size=16`` on
    CUDA (where batched transformer execution gives a large speedup) and
    ``batch_size=1`` on CPU/MPS to preserve exact float32 bit-level
    conformance (``<= 1e-10``) with upstream's single-peptide ``WTEmbedder``.
    Returns ``True`` when verification and embedding ran, or ``False`` for
    lightweight stubs that do not expose ``tokenizer``/``model``/caches.
    """
    required_attrs = (
        "tokenizer", "model", "device", "max_len", "_valid_mask",
        "_cache_pooled", "_cache_unpooled",
    )
    if not getattr(embedder, "use_cache", False) or not all(
            hasattr(embedder, attr) for attr in required_attrs):
        return False
    try:
        import torch
    except ImportError:
        return False

    if batch_size is None:
        device_str = str(embedder.device).lower()
        batch_size = 16 if device_str.startswith("cuda") else 1

    ordered = (
        sorted(unique_peptides, key=len, reverse=True)
        if batch_size > 1 else list(unique_peptides)
    )
    with torch.no_grad():
        for start in range(0, len(ordered), batch_size):
            batch = ordered[start : start + batch_size]
            if len(batch) == 1:
                tokens = embedder._tokenize(batch)
            else:
                tokens = embedder.tokenizer(
                    batch,
                    padding=True,
                    truncation=True,
                    max_length=embedder.max_len,
                    return_tensors="pt",
                )
                for key, tensor in tokens.items():
                    tokens[key] = tensor.to(embedder.device)
                if "attention_mask" not in tokens:
                    tokens["attention_mask"] = torch.ones_like(
                        tokens["input_ids"], dtype=torch.long, device=embedder.device)

            valid = embedder._valid_mask(
                tokens["input_ids"], tokens["attention_mask"])
            for idx, peptide in enumerate(batch):
                encoded_length = int(valid[idx].sum().item())
                if encoded_length != len(peptide):
                    raise RuntimeError(
                        "PeptiVerse tokenizer retained %d of %d residues; refusing to "
                        "score truncated or altered input" % (encoded_length, len(peptide)))

            hidden = embedder.model(
                input_ids=tokens["input_ids"],
                attention_mask=tokens["attention_mask"],
            ).last_hidden_state
            for idx, peptide in enumerate(batch):
                key = peptide.strip()
                valid_i = valid[idx]
                vf = valid_i.unsqueeze(-1).float()
                pooled = (
                    (hidden[idx] * vf).sum(dim=0, keepdim=True)
                    / vf.sum(dim=0, keepdim=True).clamp(min=1e-9)
                )
                embedder._cache_pooled[key] = pooled
                x_unpooled = hidden[idx : idx + 1, valid_i, :]
                m_unpooled = torch.ones(
                    (1, x_unpooled.shape[1]),
                    dtype=torch.bool,
                    device=embedder.device,
                )
                embedder._cache_unpooled[key] = (x_unpooled, m_unpooled)
    return True


def main():
    args = _parse_args()
    home = Path(args.home).resolve()
    sys.path.insert(0, str(home))

    if args.endpoint == "cpp":
        # Verify the serialized estimator's supported version BEFORE loading
        # the joblib payload. Cross-version unpickling is not a fallback.
        import sklearn
        if sklearn.__version__ != "1.7.2":
            raise RuntimeError(
                "PeptiVerse CPP requires scikit-learn==1.7.2 in the isolated "
                "interpreter; got %s" % sklearn.__version__)

    # Imported only inside this subprocess; these modules belong to the
    # separately licensed upstream snapshot, not to mhctools.
    inference = importlib.import_module("inference")

    class _UnusedEmbedder:
        def __init__(self, *args, **kwargs):
            pass

    # Upstream eagerly constructs these two large remote models even when the
    # manifest contains no SMILES endpoint. They cannot affect sequence
    # inference, so prevent both the load and any attempted hub access.
    setattr(inference, "SMILESEmbedder", _UnusedEmbedder)
    setattr(inference, "ChemBERTaEmbedder", _UnusedEmbedder)

    predictor = inference.PeptiVersePredictor(
        manifest_path=args.manifest,
        classifier_weight_root=str(home),
        esm_name=str(Path(args.esm_home).resolve()),
        device=args.device or None,
    )

    cpp = args.endpoint == "cpp"
    prop_key = "permeability_penetrance" if cpp else "halflife"
    meta = predictor.meta.get((prop_key, "wt"))
    expected_artifact = (home / "training_classifiers" /
        ("permeability_penetrance/svm_gpu_wt/best_model.joblib" if cpp else
         "half_life/transformer_wt_log/best_model.pt")).resolve()
    if not meta or Path(meta.get("artifact", "")).resolve() != expected_artifact:
        raise RuntimeError(
            "PeptiVerse loaded %r instead of exact artifact %s"
            % (None if not meta else meta.get("artifact"), expected_artifact))
    expected_meta = ("svm_gpu", "wt", "joblib") if cpp else (
        "transformer_wt_log", "wt", "torch_ckpt")
    if (meta.get("model_name"), meta.get("emb_tag"), meta.get("kind")) != expected_meta:
        raise RuntimeError("Unexpected PeptiVerse model metadata: %r" % meta)
    if cpp:
        from sklearn.svm import SVC
        model = predictor.models[(prop_key, "wt")]
        if (not isinstance(model, SVC) or model.classes_.tolist() != [0, 1] or
                not model.probability or meta.get("threshold") != 0.5493 or
                meta.get("task_type", "").lower() != "classifier"):
            raise RuntimeError("Unexpected PeptiVerse CPP estimator/classes/threshold")

    with open(args.input, newline="") as handle:
        rows = list(csv.DictReader(handle))

    unique_peptides = list(dict.fromkeys(row["peptide"] for row in rows))
    batched = (
        _precompute_batched_wt_embeddings(predictor.wt_embedder, unique_peptides)
        if unique_peptides else False
    )

    out_by_peptide = {}
    for peptide in unique_peptides:
        if not batched:
            _verify_tokenized_length(predictor.wt_embedder, peptide)
        # `predict_property` takes (prop_key, col, input_str) positionally --
        # upstream's README examples pass `mode=`, which is not a parameter of
        # the shipped signature and raises TypeError.
        out_by_peptide[peptide] = predictor.predict_property(
            prop_key,
            "wt",
            peptide,
            uncertainty=args.uncertainty)

    results = []
    for row in rows:
        out = out_by_peptide[row["peptide"]]
        record = {
            "__mhctools_id": row["__mhctools_id"],
            "peptide": row["peptide"],
            # Half-life is already inverse-transformed to hours upstream;
            # CPP is the native positive-class score. Transform neither here.
            "score" if cpp else "hours": out["score"],
            "emb_tag": out.get("emb_tag", ""),
            "uncertainty": (
                "" if out.get("uncertainty") is None
                else json.dumps(out["uncertainty"])),
            "uncertainty_type": out.get("uncertainty_type", ""),
        }
        if cpp:
            record.update(label=out["label"], threshold=out["threshold"])
        results.append(record)

    fieldnames = [
        "__mhctools_id", "peptide", "score" if cpp else "hours",
        "emb_tag", "uncertainty", "uncertainty_type",
    ]
    if cpp:
        fieldnames.extend(("label", "threshold"))
    with open(args.output, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(results)


if __name__ == "__main__":
    main()
