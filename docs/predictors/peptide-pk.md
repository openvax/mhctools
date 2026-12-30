# Peptide half-life predictors

Predictors of how long a free parent peptide persists before degradation. All
emit `Kind.peptide_half_life`, read via `result.peptide_half_life` (with assay
matrix such as serum or plasma stored in `MeasurementContext`). This is
distinct from `pMHC_stability` (half-life of an assembled peptide-MHC complex).
See [peptide PK and exposure kinds](../exposure-results.md).

| Predictor | Scope | Setup |
|---|---|---|
| [Cavaco](#cavaco) | Published linear equation; mixed assay matrix | Built in, zero dependencies |
| [PeptiVerse](#peptiverse) | Human serum parent half-life | Local PeptiVerse + ESM2 snapshots + `PEPTIVERSE_PYTHON` |
| [PlifePred2](#plifepred2) | Native regression score; assay matrix/units unestablished | Local `plifepred2==1.1.0` + `PLIFEPRED2_PYTHON` |

## Cavaco

`CavacoHalfLife` implements [Cavaco et al. 2021](https://doi.org/10.1111/cts.12985)
Equation 1 / Table S20 with zero downloads or external runtimes. Treat it as a
simple sequence baseline; accuracy on long vaccine peptides is unestablished.

```python
from mhctools import CavacoHalfLife

predictor = CavacoHalfLife()
pred = predictor.predict(["SIINFEKL"])[0].peptide_half_life
pred.score          # ln(half-life in minutes)
pred.value          # predicted half-life in hours: exp(score) / 60
predictor.last_qc   # per-input pI, nonpolar %, W/Y counts, and status

# Supply an external pI value when appropriate
predictor.predict(["SIINFEKL"], isoelectric_points=[6.2])
```

```sh
mhctools predict-table --input peptides.csv --out half-life.csv \
    --predictor cavaco:half_life_hours:peptide_half_life
```

Formula: `ln(minutes) = 2.226 + 0.053 * nonpolar% - 1.515 * I(W >= 1) + 1.290 * I(Y >= 2) - 1.052 * I(pI >= 10)`
(nonpolar residues `ACFILMPVWY`; default pI reproduces the authors' free-terminal
pKa algorithm).

**Limits**: trained on 129 peptides from mixed stability assays (`matrix=None`).
Accepts canonical free-terminal L-peptides only and rejects modified termini or
attachments (`on_unsupported="record"` retains rejected rows). The adapter
follows Equation 1's negative pI coefficient and `>= 10` threshold and fixes an
uppercase W/Y counting bug present in the authors' GUI app.

For fragment-level degradation scenarios rather than intact parent disappearance,
see [target-preserving degradation](../target-degradation.md).

## PeptiVerse

PeptiVerse ([Nature Communications 2026](https://doi.org/10.1038/s41467-026-74167-w))
predicts human-serum parent-peptide half-life using ESM2 embeddings. Inference
runs offline in an isolated subprocess (`PEPTIVERSE_PYTHON`) against pinned
local snapshots (`PEPTIVERSE_HOME`, `PEPTIVERSE_ESM_HOME`). For cell
penetration classification, see [PeptiVerse CPP](uptake.md#peptiverse-cpp).

```sh
git clone https://huggingface.co/ChatterjeeLab/PeptiVerse
git -C PeptiVerse checkout 8cf0b21dae356278ae96b414a088e4360357d16c
huggingface-cli download facebook/esm2_t33_650M_UR50D \
    --revision 08e4846e537177426273712802403f7ba8261b6c \
    --include config.json tokenizer_config.json special_tokens_map.json vocab.txt model.safetensors \
    --local-dir /models/esm2_t33_650M_UR50D
export PEPTIVERSE_HOME="$PWD/PeptiVerse"
export PEPTIVERSE_ESM_HOME=/models/esm2_t33_650M_UR50D
```

```python
from mhctools import PeptideContext, PeptideInput, PeptiVerse

predictor = PeptiVerse(device="cpu")
exact_input = PeptideInput(
    "SIINFEKL",
    occurrence_id="sample-1:occurrence-2",
    context=PeptideContext(matrix="serum", assay_species="Homo sapiens"),
)
results = predictor.predict([exact_input, "KLGGALQAK"])
results[0].peptide_half_life.value  # hours (higher = longer-lived)
```

**Limits**: canonical unmodified sequences only (modified `PeptideInput` entries
are rejected unless `on_unsupported="record"`). The sequence half-life head was
fit on 130 examples with cross-validation only and no external test set or
long-vaccine evaluation. Checkpoints use pickle serialization; load only
trusted snapshots (see [backend conformance](../optional-backends.md#peptiverse-inventory)).

## PlifePred2

PlifePred2 1.1.0 (GPL-3.0, bundling Pfeature under `comp/`) runs out of process
in an isolated interpreter (`PLIFEPRED2_HOME`, `PLIFEPRED2_PYTHON`) for natural
12-100mer peptides.

!!! note "Unestablished units and assay matrix"
    PlifePred2 ships no publication, training set, or confirmed target unit or
    assay matrix. By default, mhctools emits only the native `log10` output in
    `score` and leaves `value=None`. Pass `assume_log10_seconds=True` to opt
    into converting `10**y` seconds to hours (the most plausible interpretation
    of the model's leaf range, 22.4 s to 24.85 days).

```python
from mhctools import PlifePred2

predictor = PlifePred2()
results = predictor.predict(["SIINFEKLGGALQAKKY"])
results[0].peptide_half_life.score   # native log10 score (higher = longer-lived)
results[0].peptide_half_life.value   # None by default

# Opt in to duration in hours
hours = PlifePred2(assume_log10_seconds=True).predict(["SIINFEKLGGALQAKKY"])[0].peptide_half_life.value
```

Modified `PeptideInput` values and peptides outside 12-100 residues are
rejected explicitly. See [PlifePred2 conformance](../optional-backends.md#plifepred2-inventory)
for exact verified asset hashes and `scikit-learn==1.7.2` requirements.
