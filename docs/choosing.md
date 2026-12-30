# Choosing a predictor

Pick the biological question first, then check input requirements, setup, and
license terms. For exact class names, CLI flags, and default lengths, see the
[predictor matrix](predictor-matrix.md).

## By biological question

| Question | Predictors | Guide |
|---|---|---|
| Class I binding affinity | NetMHCpan, MHCflurry, CapHLA, SMM / SMM-PMBEC | [Binding](predictors/binding.md) |
| Class I presentation | NetMHCpan 4.1/4.2, MHCflurry, MixMHCpred, BigMHC (EL), CapHLA, HLApollo, MHCPrime | [Binding](predictors/binding.md) |
| Class II binding or presentation | NetMHCIIpan, MixMHC2pred, DeepMHCIIpro, Graph-pMHC, AEGIS, HLAIIPred, PREpiBind | [Binding](predictors/binding.md) |
| Peptide-MHC complex stability | SPEARMINT (MIT), TLStab, NetMHCstabpan (DTU) | [Binding](predictors/binding.md#spearmint) |
| Proteasomal cleavage | Pepsickle, NetChop, NetCleave (class I) | [Processing](predictors/processing.md) |
| Endolysosomal (class II) cleavage | NetCleave (class II), ITCell / MEROPS cathepsin profiles | [Processing](predictors/processing.md) |
| TAP transport | DeepTAP, TAP SMM (human and mouse) | [Processing](predictors/processing.md#deeptap) |
| ERAP1 trimming | ERAMER | [Processing](predictors/processing.md#eramer) |
| T-cell immunogenicity | Calis, PRIME, BigMHC (IM), DeepImmuno, NeoAg GBM, TESLA, Repitope; TLimmuno2 (class II) | [Immunogenicity](predictors/immunogenicity.md) |
| Recognition by a specific TCR | NetTCR, Tulip, MixTCRpred | [TCR](predictors/tcr.md) |
| Descriptive foreignness | WEIRDO, IEDBForeignness, SelfDissimilarity | [Foreignness](predictors/foreignness.md) |
| Free-peptide half-life | Cavaco, PeptiVerse, PlifePred2 | [Peptide half-life](predictors/peptide-pk.md) |
| Cell penetration classification | PeptiVerse CPP (class score, not uptake fraction) | [Cell penetration](predictors/uptake.md) |
| Per-bond peptidase evidence | Peptidase activity API (DPP4, FAP, cathepsins, serum/coagulation proteases) | [Peptidase cleavage](cleavage/index.md) |

## By setup and license

| Constraint | What to use | Details |
|---|---|---|
| **Zero downloads (built in)** | Calis, TAP SMM, NeoAg GBM, Cavaco, WEIRDO (installed with package), `RandomBindingPredictor` | Ready right after `pip install mhctools`. |
| **Open source (`mhctools fetch`)** | MHCflurry, SPEARMINT, CapHLA, DeepTAP, DeepImmuno, ERAMER, AEGIS, DeepMHCIIpro, MHCPrime, HLAIIPred, PREpiBind | Free to fetch and use commercially or academically; see [licensing](licensing.md). |
| **Academic / non-commercial** | BigMHC, Graph-pMHC, HLApollo, MixMHCpred, MixMHC2pred, PRIME, NetTCR, MixTCRpred | Review upstream terms first; fetchable ones take `--accept-license`. |
| **DTU academic license** | NetMHCpan, NetMHCIIpan, NetMHC, NetMHCcons, NetMHCstabpan, NetChop | Request directly from DTU, then install with `mhctools install` or put on `PATH`. |
| **Isolated runtime / sidecar** | Pepsickle, MixMHCpred, PRIME, TLimmuno2, NetCleave, Tulip, PeptiVerse, PlifePred2, DeepMHCIIpro, CleaveNet | Run in a separate interpreter or container via `*_PYTHON` / Docker; see [isolated backends](backends.md). |
| **Peptides only (no alleles)** | Calis, DeepTAP, TAP SMM, ERAMER, WEIRDO, Cavaco, PeptiVerse, PlifePred2, cleavage models | Allele-independent (`Prediction.allele` is empty). |

See [installing models](artifacts.md) for fetch commands and
[environment variables](env-vars.md) for custom paths.

## Good habits

- **Compare same-endpoint models.** Use `Panel` or `annotate_table()` to place
  models side by side; see [recipes](recipes.md).
- **Watch units and scales.** Physical `value` fields (IC50 in nM, stability in
  hours) are comparable when assay contexts agree; raw `score` fields use
  predictor-specific scales. See [prediction kinds](kinds.md).
- **Read immunogenicity caveats first.** CD8 immunogenicity models drop toward
  chance (~0.5-0.65 AUROC) on unseen tumor neoepitopes; see
  [immunogenicity notes](predictors/immunogenicity.md#read-this-before-trusting-a-score).
- **Check [known limits](limitations.md)** before relying on a new model family.
