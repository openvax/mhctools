# Bond-level cleavage calibration

Motif rules (`required`, `preferred`, `permissive`) emit binary recognition
indicators, never cleavage probabilities. To calibrate a numerical bond-level
cleavage fraction for one specific experimental endpoint, use
`mhctools.cleavage_calibration`:

- **`BondAssayDomain`** pins one exact assay context: bond-level endpoint name
  (never whole-peptide depletion, serum half-life, or in-vivo presentation),
  enzyme, species, explicit `enzyme_state="active"`, concentration (`µM`),
  matrix, pH, temperature, exposure time, peptide terminal chemistry, and
  assay detection limit.
- **`BondCleavageObservation`** records source-linked peptide/bond outcomes,
  requiring both observed cuts and explicit observed non-cuts along with a
  substrate family label for grouped held-out cross-validation.
- **`fit_bond_cleavage_calibration()`** fits a regularized logistic mapping from
  a `quantitative_model`'s native bond scores to `[0, 1]` cleavage fractions,
  evaluates leave-one-substrate-family-out Brier score, MAE, and expected
  calibration error (ECE), and rejects `motif_rule` inputs or mixed assay
  domains.
- **`BondCleavageCalibration.predict_bond_fraction()`** and
  **`predict_cleavage_result()`** abstain (`status="unassessed"`) whenever a
  query falls outside the calibrated assay domain, terminal chemistry, peptide
  length range, or native score range.

```python
from mhctools import (
    BondAssayDomain,
    BondCleavageObservation,
    DPP4qPISA,
    fit_bond_cleavage_calibration,
)
```

## Using calibrated bond probabilities in peptide panels

To aggregate calibrated `[0, 1]` bond probabilities inside a `Panel` or
peptide-level workflow (using `"cterm_max_internal"` for
`p(C) * (1 - max(internal))` or `"nterm_cterm_product_max_internal"` for
`p(N) * p(C) * (1 - max(internal))`), pass a fitted `BondCleavageCalibration`
to `.as_peptide_predictor(calibration=..., scoring=...)`. Uncalibrated native
cleavage models support native-scale aggregations (`"cterm"`, `"nterm"`,
`"max_internal"`, `"cterm_minus_max_internal"`,
`"nterm_cterm_minus_max_internal"`).
