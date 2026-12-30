# Known limits of these predictors

mhctools wraps published models. It does not improve them, and several of them
are weaker than their own papers suggest. This page collects every caveat
recorded elsewhere in these docs so you can find them before you rely on a
score, rather than after.

Each row links to the full explanation in context.

## At a glance

| Predictor | What to watch out for | Details |
|---|---|---|
| CD8 immunogenicity (PRIME, BigMHC IM, DeepImmuno) | Field-wide ~0.5-0.65 AUROC on unseen tumor neoepitopes | [caveats](predictors/immunogenicity.md#read-this-before-trusting-a-score) |
| DeepImmuno | 9- and 10-mers only; ~62 fixed alleles (other alleles snap to nearest) | [DeepImmuno](predictors/immunogenicity.md#deepimmuno) |
| PRIME | Higher self-reported numbers partly reflect train/test overlap; mostly viral positives | [caveats](predictors/immunogenicity.md#read-this-before-trusting-a-score) |
| Pepsickle | Default peptide score is missing with fewer than 3 C-flank residues; use `predict_proteins()` for complete sequences | [Pepsickle](predictors/processing.md#scoring-peptides) |
| NetChop | Without `c_flanks`, a zero C-terminal score can reflect missing context | [NetChop](predictors/processing.md#netchop) |
| TLimmuno2 | ~1 minute per distinct allele; class II immunogenicity is noisier than class I | [TLimmuno2](predictors/immunogenicity.md#tlimmuno2) |
| PlifePred2 | Target units, transform, species, and assay matrix are unestablished (`value=None` by default) | [PlifePred2](predictors/peptide-pk.md#plifepred2) |
| Cavaco | Published linear equation on mixed assays; long-vaccine accuracy unestablished | [Cavaco](predictors/peptide-pk.md#cavaco) |
| PeptiVerse | Fit on 130 examples with cross-validation only; no external test set; pickle checkpoints | [PeptiVerse](predictors/peptide-pk.md#peptiverse) |
| PeptiVerse CPP | Class score, not uptake fraction; training lengths 3-61; requires `scikit-learn==1.7.2` | [PeptiVerse CPP](predictors/uptake.md#peptiverse-cpp) |
| NetCleave (class II) | Much weaker signal than class I (author-reported AUC ~0.66 vs ~0.91) | [NetCleave](predictors/processing.md#netcleave) |
| DeepTAP, ERAMER, CapHLA | Author-reported performance; no neutral independent benchmark | [Processing](predictors/processing.md), [CapHLA](predictors/binding.md#caphla) |
| MixTCRpred | PyTorch checkpoints can execute serialized code on load; use verified sources | [MixTCRpred](predictors/tcr.md#mixtcrpred) |
| DPP4qPISA | Purified-enzyme substrate depletion, not serum half-life or probability | [Peptidase cleavage](cleavage/index.md) |

## Three recurring themes

- **Self-reported evaluation**: DeepTAP, ERAMER, and CapHLA are evaluated
  only by their own authors. Treat their scores as pathway priors rather than
  validated oracles.
- **Generalization to novel neoepitopes**: CD8 immunogenicity models rank well
  on viral/benchmark sets and drop toward chance on unseen tumor neoepitopes;
  see [immunogenicity caveats](predictors/immunogenicity.md#read-this-before-trusting-a-score).
- **Unestablished semantics**: when a model's physical unit or assay matrix is
  unverified (as in PlifePred2), mhctools leaves `value` empty rather than
  guessing.

## Conventions that are easy to over-read

A few properties of the output format look like stronger claims than they are.

**`score` is higher-is-better within one endpoint only.** It is a numerical
selection convention. A larger score is not universally better for a vaccine,
and scores from different predictors or endpoints are not interchangeable. See
[score, value, and percentile_rank](kinds.md#score-value-and-percentile_rank).

**`1-log50k` is not a probability.** For affinity predictions it is a monotone
rescaling useful for ordering. It is not calibrated and not inherently bounded
to 0–1.

**Sharing a unit is not sharing a measurement.** `pMHC_stability` (hours) is
the lifetime of a peptide-MHC complex; `peptide_half_life` (hours) is the
lifetime of the parent peptide. Different molecules, different assays.

**`mhctools ls` reports files, not working software.** `ready` means a path was
located. Use `mhctools predictors` for a capability report, where `LOCATED`,
`RUNNABLE`, and `REPRODUCED` are independent observations and `not checked` is
never promoted to success. See [inventory is not
capability](artifacts.md#inventory-is-not-capability).

**A motif non-match is not evidence of resistance.** In the cleavage API,
`not_matched` and `no_cleavage_detected` are not probabilities. See the
[peptidase activity guide](cleavage/evidence.md#interpreting-rule-based-evidence).

## Where the rest lives

- [Benchmark methodology and training overlap](benchmarks.md): how mhctools
  reports provenance, repeated measurements, and missing target-domain evidence
- [Optional backend conformance](optional-backends.md): what `verified` and
  `inference_reproduced` do and do not claim
- [Peptide PK, uptake, and tissue exposure](exposure-results.md): why these
  endpoints refuse a generic ordering
