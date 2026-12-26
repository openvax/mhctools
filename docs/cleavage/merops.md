# MEROPS protease PWMs

`MEROPSCleavage` provides bundled, openly licensed (GNU LGPL-2.1) continuous
P4–P4′ position-weight-matrix (PWM) cleavage models derived from experimental
human cleavage sites in the [EMBL-EBI MEROPS Peptidase Database](https://www.ebi.ac.uk/merops/).
Four well-powered human proteases are included with no external installation:

| Model | Enzyme | MEROPS ID | UniProt | Compartments | Deduplicated sites | Activation gate |
| --- | --- | --- | --- | --- | --- | --- |
| `merops-ctsl-pwm` | `CTSL` (cathepsin L) | `C01.032` | `P07711` | `endosome` | 2,928 | No |
| `merops-lgmn-pwm` | `LGMN` (legumain / AEP) | `C13.004` | `Q99538` | `endosome` | 2,261 | No |
| `merops-f2-pwm` | `F2` (alpha-thrombin) | `S01.217` | `P00734` | `plasma`, `serum`, `extracellular` | 140 | Requires `enzyme_state="active"` |
| `merops-plg-pwm` | `PLG` (plasmin) | `S01.233` | `P00747` | `plasma`, `serum`, `extracellular` | 120 | Requires `enzyme_state="active"` |

## Usage

```python
from mhctools import MEROPSCleavage, enzymes, get_cleavage_model, predict_cleavage

ctsl = MEROPSCleavage("CTSL").predict("ENPVVHFFKNIVTPR")
lgmn = get_cleavage_model("merops-lgmn-pwm").predict("ENPVVHFFKNIVTPR")

# Coagulation and fibrinolysis PWMs require explicit active enzyme state.
thrombin = MEROPSCleavage("F2", enzyme_state="active").predict("LTPRGVRL")
plasmin = predict_cleavage(
    "ISGGGYRARPAKA",
    models=["merops-plg-pwm"],
    enzyme_states={"PLG": "active"},
)[0]

# Enzyme-centered discovery includes MEROPS PWMs alongside motif rules and observations.
f2_bundle = enzymes.F2.predict("LTPRGVRL", enzyme_state="active")
```

From the command line:

```sh
mhctools cleavage --sequence ENPVVHFFKNIVTPR --model merops-ctsl-pwm --model merops-lgmn-pwm
mhctools cleavage --sequence LTPRGVRL --model merops-f2-pwm --enzyme-state F2=active
mhctools cleavage --sequence ISGGGYRARPAKA --model merops-plg-pwm --enzyme-state PLG=active
```

Because `MEROPSCleavage` inherits from `QuantitativeCleavageMixin`, calling
`MEROPSCleavage("CTSL").as_peptide_predictor(scoring="cterm_minus_max_internal")`
adapts it to the peptide-level `Panel` / `annotate_table()` interface.

## Scoring formula

Each bundled matrix tabulates deduplicated, experimental, non-theoretical
cleavage sites from EMBL-EBI MEROPS `Substrate_search.txt` (2023-02-22) with
canonical L-amino acids at P1 and P1′ (canonical residues or absent flanks
across P4–P4′), deduplicated by `(substrate_uniprot, cleavage_position, octamer)`.

For amino acid `aa` at position `pos` in `P4..P4'`, the Dirichlet-smoothed
posterior frequency is:

```text
p(aa, pos) = (count[aa][pos] + beta * bg[aa]) / (col_total[pos] + beta)
weight(aa, pos) = log2(p(aa, pos) / bg[aa])
```

with total Dirichlet pseudocount `beta = 20.0` and normalized human proteome
background frequencies `bg[aa]` (matching the UniProtKB/ITCell human
background). Zero-count residues receive the same background-invariant penalty
`log2(beta / (col_total[pos] + beta))` regardless of their proteome abundance.
Each internal peptide bond sums `weight(aa, pos)` across available P4–P4′
residues; absent terminal flanks contribute zero and are flagged in each site's
`reason`.

## External validation note

On the independent CC-BY-4.0 human cathepsin L digestion dataset of
[Høglund et al. 2019](https://doi.org/10.3390/ijms20194843)
([Figshare 9777725](https://doi.org/10.6084/m9.figshare.9777725)),
`merops-ctsl-pwm` achieved an AUROC of **0.784** on central nervous system
proteins and **0.890** on six monoclonal antibodies at pH 6, compared with
**0.531** and **0.575** for the binary `ctsl-p2-aromatic` motif rule.

## Scope and limitations

- **Specificity scores, not probabilities or kinetics.** Native scores are sums
  of log2 enrichment ratios. They are not calibrated cleavage probabilities,
  catalytic rates, degradation percentages, or serum half-lives.
- **Canonical free-terminal peptides only.** Non-free termini and ProForma
  residue modifications (localized or unlocalized) return an explicit
  abstention (`unsupported_reason`) rather than stripping modifications.
- **Activation gating for F2 and PLG.** Prothrombin and plasminogen circulate
  as inactive zymogens; `merops-f2-pwm` and `merops-plg-pwm` abstain unless
  `enzyme_state="active"` is declared explicitly. Exosites I/II, kringle-domain
  fibrin recruitment, cofactors (thrombomodulin), serpins (antithrombin,
  alpha-2-antiplasmin), and subsite cooperativity are unmodeled.
- **LGMN pH pooling.** MEROPS `C13.004` pools acidic pH conditions from
  [Vidmar et al. 2017](https://doi.org/10.15252/embj.201796750) (~65% P1-Asn
  and ~30% P1-Asp). Use `lgmn-ph6-asn` (endosomal pH ~5.8–6.0) or
  `lgmn-ph4-asn-asp` (lysosomal pH ~4.0–4.5) when pH-specific Asn-only versus
  acidic Asp gating is needed.
- **Sample-size floor and primary-assay complements.** Human plasma kallikrein
  (`KLKB1`, n=32 experimental MEROPS sites) and neutrophil proteinase 3
  (`PRTN3`, n=38) fall below the sample-size floor for an 8-position MEROPS
  PWM. For `KLKB1` and higher-depth alpha-thrombin (`F2`, 9,043 enriched NNK
  6-mers), see the bundled [primary-assay protease PWMs](protease-pwms.md)
  (`mspms-klkb1-pwm` and `kretz-f2-pwm`). `PRTN3` remains motif-rule/reference
  only pending a well-powered open profiling dataset.

## Provenance and licensing

Sources: [EMBL-EBI MEROPS](https://www.ebi.ac.uk/merops/),
[MEROPS availability and licensing](https://www.ebi.ac.uk/merops/about/availability.shtml),
and [Rawlings et al., *Nucleic Acids Res* 2018, 46:D624–D632](https://doi.org/10.1093/nar/gkx1134).
The bundled count matrices, source SHA-256 digests, and GNU LGPL-2.1 license
text are included in `mhctools/data/merops_profiles.json` and
`mhctools/data/MEROPS_LICENSE.txt`.
