# Cell penetration classification

Models that classify cell-penetrating peptides (CPPs). They emit
`Kind.cpp_classification`, a class probability and label rather than a physical
uptake fraction, dendritic-cell delivery estimate, or endosomal escape rate.
See [peptide PK and exposure kinds](../exposure-results.md).

## PeptiVerse CPP

`PeptiVerseCPP` wraps the canonical-sequence CPU SVM from
[PeptiVerse](https://doi.org/10.1038/s41467-026-74167-w), sharing the pinned
source and ESM2 snapshot with the [PeptiVerse half-life adapter](peptide-pk.md#peptiverse).
Inference runs offline in an isolated Python environment (`PEPTIVERSE_PYTHON`)
requiring `scikit-learn==1.7.2` exactly.

### Setup

```sh
python3.11 -m venv /models/peptiverse-env
/models/peptiverse-env/bin/python -m pip install \
    'torch>=2.1' 'transformers==4.46.0' 'lightning==2.5.5' \
    xgboost 'scikit-learn==1.7.2' joblib mapie pandas SmilesPE rdkit

/models/peptiverse-env/bin/huggingface-cli download ChatterjeeLab/PeptiVerse \
    --revision 8cf0b21dae356278ae96b414a088e4360357d16c \
    --include inference.py best_models.txt 'tokenizer/*.py' \
      training_classifiers/permeability_penetrance/svm_gpu_wt/best_model.joblib \
    --local-dir /models/PeptiVerse
/models/peptiverse-env/bin/huggingface-cli download facebook/esm2_t33_650M_UR50D \
    --revision 08e4846e537177426273712802403f7ba8261b6c \
    --include config.json tokenizer_config.json special_tokens_map.json vocab.txt model.safetensors \
    --local-dir /models/esm2_t33_650M_UR50D

export PEPTIVERSE_HOME=/models/PeptiVerse
export PEPTIVERSE_ESM_HOME=/models/esm2_t33_650M_UR50D
export PEPTIVERSE_PYTHON=/models/peptiverse-env/bin/python
```

From a source checkout, `python scripts/setup_test_backends.py half-life`
provisions this environment automatically.

### Usage

```python
from mhctools import PeptideInput, PeptiVerseCPP

predictor = PeptiVerseCPP(device="cpu", uncertainty=True)
results = predictor.predict([
    PeptideInput("GRKKRRQRRRPQ", occurrence_id="sample-1"),
    "SIINFEKL",
])
pred = results[0].preds[0]
pred.score                             # native P(CPP) in [0, 1]; >= 0.5493 => CPP
pred.value                             # None (no physical uptake quantity)
pred.measurement_context.class_label   # "CPP" or "non-CPP"
predictor.last_qc                      # threshold, predictive entropy, domain flags
```

```sh
mhctools predict-table --input peptides.csv --out cpp.csv \
    --predictor peptiverse-cpp:cpp_probability:score
```

### Limits

- **Domain**: trained on 1,859 sequences of length 3-61 (tokenizer max 1,020
  residues; longer sequences fail rather than truncating). Accuracy on long
  vaccine peptides and primary dendritic cells is unestablished because
  upstream metadata omits original cell types and assay conditions.
- **Chemistry**: accepts canonical free-terminal L-peptides only; modified
  entries are rejected unless `on_unsupported="record"`.
- **Uncertainty**: `uncertainty=True` reports single-model binary predictive
  entropy in `last_qc.predictive_entropy_nats`, not an error bar or ensemble
  variance.
- **Serialization**: the SVC uses joblib/pickle; load only trusted verified
  snapshots (see [backend conformance](../optional-backends.md#peptiverse-inventory)).
