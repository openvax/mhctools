# Primary-assay protease PWMs

`ProteaseAssayPWM` provides bundled, openly licensed continuous P4–P4′
position-weight-matrix (PWM) cleavage models derived directly from primary
high-throughput protease specificity profiling datasets, with no external
runtime or downloads required:

| Model | Enzyme | UniProt | Compartments | Source assay | Sites | License | Activation gate |
| --- | --- | --- | --- | --- | --- | --- | --- |
| `kretz-f2-pwm` | `F2` (alpha-thrombin) | `P00734` | `plasma`, `serum`, `extracellular` | Random NNK 6-mer NGS phage display ([Kretz, Tomberg et al. 2018](https://doi.org/10.1038/s41598-018-21021-9); [Zenodo 16787589](https://doi.org/10.5281/zenodo.16787588)) | 9,043 enriched hexamers | CC BY 4.0 | Requires `enzyme_state="active"` |
| `mspms-klkb1-pwm` | `KLKB1` (plasma kallikrein) | `P03952` | `plasma`, `serum`, `extracellular` | 228-peptide 14-mer MSP-MS ([Leontovyč et al. 2018](https://doi.org/10.1371/journal.pntd.0006446); [MassIVE MSV000081747](https://massive.ucsd.edu/ProteoSAFe/dataset.jsp?task=MSV000081747)) | 99 sites (2,847 assayed bonds) | CC0 1.0 / CC BY 4.0 | Requires `enzyme_state="active"` |

## Usage

```python
from mhctools import ProteaseAssayPWM, enzymes, get_cleavage_model, predict_cleavage

# Both models require explicit active enzyme state.
thrombin = ProteaseAssayPWM("kretz-f2-pwm", enzyme_state="active").predict("LTPRGVRL")
kallikrein = get_cleavage_model("mspms-klkb1-pwm", enzyme_state="active").predict(
    "MISLMKRPPGFSPFRSSRIG"
)

# Select alongside motif rules and MEROPS PWMs via predict_cleavage() or enzymes.
results = predict_cleavage(
    "LTPRGVRL",
    models=["kretz-f2-pwm", "merops-f2-pwm", "thrombin-p2-pro"],
    enzyme_states={"F2": "active"},
)
klkb1_bundle = enzymes.KLKB1.predict("MISLMKRPPGFSPFRSSRIG", enzyme_state="active")
```

From the command line:

```sh
mhctools cleavage --sequence LTPRGVRL --model kretz-f2-pwm --enzyme-state F2=active
mhctools cleavage --sequence MISLMKRPPGFSPFRSSRIG --model mspms-klkb1-pwm --enzyme-state KLKB1=active
```

Because `ProteaseAssayPWM` inherits from `QuantitativeCleavageMixin`,
`ProteaseAssayPWM("kretz-f2-pwm", enzyme_state="active").as_peptide_predictor(scoring="cterm_minus_max_internal")`
adapts either model to the peptide-level `Panel` / `annotate_table()` interface.

## Derivation and scoring formula

For each assayed canonical amino acid `aa` at subsite position `pos` in
`P4..P4'`, the Dirichlet-smoothed posterior frequency is:

```text
p(aa, pos) = (count[aa][pos] + beta * bg[aa][pos]) / (col_total[pos] + beta)
weight(aa, pos) = log2(p(aa, pos) / bg[aa][pos])
```

with total Dirichlet pseudocount `beta = 20.0`. Each internal peptide bond sums
`weight(aa, pos)` across available P4–P4′ residues; absent terminal flanks
contribute zero and are noted in each site's `reason`.

### `kretz-f2-pwm` (human alpha-thrombin, `F2`)

- **Source filtering.** From 4,401,008 unique canonical NNK 6-mer clones in
  `ADAMTS13_Thrombin_6merdata.csv` ([Zenodo 16787589](https://doi.org/10.5281/zenodo.16787588)),
  9,043 thrombin-specific hexamers satisfy replicate reproducibility
  (`THR3 >= 3`, `THR4 >= 3`, `THR3 + THR4 >= 10`) and at least 4-fold CPM
  enrichment over both the unselected input library (`THR1 + THR2`) and the
  orthogonal ADAMTS13 protease control (`ADAM3 + ADAM4`).
- **EM/MAP alignment.** Rather than discarding multi-Arg hexamers (which
  artificially depletes `P3′-Arg` substrates), all 9,043 hexamers are aligned
  across all six candidate P1 positions via 15 iterations of expectation
  maximization followed by MAP assignment against the exact unselected NNK
  20-amino-acid background frequencies.
- **Validation.** In 5-fold hexamer-grouped cross-validation against random NNK
  decoys, `kretz-f2-pwm` achieves **AUROC 0.932**. On the independent
  [Gallwitz et al. 2012](https://doi.org/10.1371/journal.pone.0031756) 2xTrx
  thrombin linker substitution series (`150%, 100%, 8%, 5%, 1%, 0%`), it
  reproduces the exact monotonic cleavage-efficiency ordering
  (**Spearman ρ = 0.957**, p = 5.0e-5) with a **+3.06 log2** margin between the
  weakest positive (`GGVR|GPRV`, 1%) and the highest 0% negative control
  (compared with `+0.28` for the smaller n=140 `merops-f2-pwm`), and ranks
  physiological cleavage bonds #1 across `FGB`, `PAR1`, and `F13A1`.

### `mspms-klkb1-pwm` (human plasma kallikrein, `KLKB1`)

- **Source filtering.** From `Plasma_Kallikrein.xlsx` in
  [MassIVE MSV000081747](https://massive.ucsd.edu/ProteoSAFe/dataset.jsp?task=MSV000081747)
  ([Leontovyč et al. 2018](https://doi.org/10.1371/journal.pntd.0006446)), 99
  cumulative human KLKB1 cleavage sites (17 nM, 10 mM Tris-HCl pH 8.0,
  0–240 min, >10-fold over t=0, p < 0.05) are mapped onto 219 exact
  `RealSequence`-resolved 14-mer synthetic MSP-MS peptides (2,847 assayed
  internal bonds).
- **Norleucine and cysteine handling.** The synthetic MSP-MS peptide library
  substitutes noncanonical norleucine (`Nle`) for canonical methionine (`M`) and
  omits cysteine (`C`). `mhctools` never substitutes Nle observations for
  canonical Met: both `C` and `M` are recorded in `unassayed_amino_acids`,
  excluded from the position-specific 18-amino-acid cleaved and background
  counts, assigned neutral **`0.0`** log2 weight, and explicitly flagged in
  affected site `reason` strings and result `conditions`.
- **Validation.** In 5-fold peptide-grouped cross-validation across all 2,847
  assayed bonds, `mspms-klkb1-pwm` achieves **AUROC 0.968**. On physiological
  human HMW kininogen (`KNG1`, `P01042`), it ranks bradykinin release bond 15
  (`PFR|S`) #1 (`+6.10`) with a **+5.85 log2** margin over the internal
  bradykinin `R|P` negative control (`+0.25`).

## Scope, limitations, and excluded candidates

- **Specificity scores, not probabilities or kinetics.** Native scores are sums
  of log2 enrichment ratios, not calibrated cleavage probabilities, kinetic
  rates, or plasma/serum half-lives.
- **Canonical free-terminal peptides only.** Non-free termini and ProForma
  residue modifications return an explicit abstention (`unsupported_reason`).
- **Activation gating.** Both `kretz-f2-pwm` (`F2`) and `mspms-klkb1-pwm`
  (`KLKB1`) abstain unless `enzyme_state="active"` is explicitly supplied.
  Exosites I/II, cofactors (thrombomodulin), serpins (antithrombin,
  C1-inhibitor), contact-system activation, folded-protein accessibility, and
  subsite cooperativity remain unmodeled.
- **Why `PRTN3` and pH-split `CTSL`/`LGMN` SI PDFs are not bundled.**
  - **Human `PRTN3` (`P24158`)**: In the CC-BY-4.0 [Yu et al. 2026](https://doi.org/10.1016/j.isci.2026.117948)
    phage deposit ([Zenodo 16787589](https://doi.org/10.5281/zenodo.16787588)),
    76% (981/1,285) of DESeq2-significant `hPR3` 5-mers overlap the `No Protease`
    negative control, and the authors report that `hPR3` clustered with the
    negative control in PCA (which is why PhageScout released `ELANE` and `CTSG`
    only). In EMBL-EBI MEROPS `S01.134`, only 38 deduplicated experimental
    sites exist across 15 substrates (5-fold protein-grouped CV AUROC 0.724,
    failing to rank `VLLV|SEVL` #1). `PRTN3` therefore stays motif/reference
    only (`prtn3-extended`, `prtn3-observed`) until a well-powered, open-licensed
    profiling dataset is available.
  - **Licensing boundaries**: Supplementary PDFs from ACS Figshare deposits
    carrying non-commercial (`CC BY-NC 4.0`) terms (such as Yoon et al. 2023
    and Dall et al. 2021) and databases prohibiting derived redistribution
    (TopFIND 4.1) are not bundled. `CTSL` and `LGMN` continue to use the open
    LGPL-2.1 [MEROPS protease PWMs](merops.md) paired with their pH- and
    activation-scoped motif rules.

## Provenance and licensing

Bundled count matrices, SHA-256 digests, source URLs, and license notices are
stored in `mhctools/data/protease_assay_pwms.json` and
`mhctools/data/PROTEASE_ASSAY_PWMS_LICENSE.txt`.
