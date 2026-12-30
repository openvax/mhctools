# Environment variables

Most wrappers find their tool from an explicit constructor argument first, then
an environment variable, then conventional locations such as `~/<Tool>`, then a
`mhctools fetch` snapshot. The exact order varies a little by wrapper, and
`mhctools ls` shows which one was found. "Interpreter" variables name a separate Python that has the model's
dependencies, so heavy stacks (torch, TensorFlow) stay out of the environment
mhctools runs in.

## Locating tools and models

| Variable | Used by | Meaning |
|---|---|---|
| `MHCTOOLS_DATA_DIR` | `fetch`, `ls`, every fetched snapshot | Package-specific root for mhctools-managed snapshots (takes precedence over `OPENVAX_DATA_CACHE`). |
| `OPENVAX_DATA_CACHE` | `fetch`, `ls`, every fetched snapshot | Shared OpenVax cache root; mhctools stores artifacts under `<OPENVAX_DATA_CACHE>/mhctools` unless `MHCTOOLS_DATA_DIR` or `--data-dir` / `--cache-root` is set. |
| `OPENVAX_OFFLINE`, `DATACACHE_OFFLINE` | `fetch`, PhageScout, MixTCRpred | Set to `1` / `true` to forbid remote artifact downloads while still allowing verified cache hits. |
| `MHCTOOLS_DEVICE` | `plan_execution()`, hardware-aware predictors | Default execution device when `device="auto"` (`auto`, `cuda`, `cuda:0`, `mps`, `cpu`, `cpu:4`). |
| `MHCTOOLS_NUM_WORKERS` | `plan_execution()`, hardware-aware predictors | Default worker count when `num_workers="auto"` (positive integer). |
| `MHCTOOLS_PRECISION` | `resolve_precision()`, PyTorch predictors | Default inference precision when `precision=None` (`fp32`, `bf16`, `fp16`, or `auto`; defaults to `fp32`). |
| `NETMHC_BUNDLE_HOME` | [NetChop](predictors/processing.md#netchop), NetMHCpan | Shared DTU bundle directory. NetChop looks for `netchop-3.1/bin/netChop` here. NetMHCpan checks `bin/`. |
| `NETCHOP_HOME` | NetChop | Installation directory containing an executable `bin/netChop`. |
| `MHCTOOLS_IEDB_EPITOPES_FASTA` | [IEDBForeignness](predictors/foreignness.md#iedbforeignness) | Reference FASTA overriding the installed IEDB subset. |
| `MHCTOOLS_SELF_PROTEOME_FASTA` | [SelfDissimilarity](predictors/foreignness.md#selfdissimilarity) | Reference FASTA overriding the installed human proteome. |
| `IEDB_MHCI_EXECUTABLE` | [SMM](predictors/binding.md#smm-and-smm-pmbec), [SMM-PMBEC](predictors/binding.md#smm-and-smm-pmbec) | Launcher that runs IEDB's `predict_binding.py`. |
| `MIXMHCPRED_PATH` | [MixMHCpred](predictors/binding.md#mixmhcpred), PRIME | Checkout directory, executable path or command on `PATH`. MixMHCpred 3.0 requires an installation path without spaces. |
| `MIXMHC2PRED_EXECUTABLE` | [MixMHC2pred](predictors/binding.md#mixmhc2pred) | Executable path or command on `PATH`. Defaults to `MixMHC2pred`, then `MixMHC2pred_unix`. |
| `PRIME_EXECUTABLE` | [PRIME](predictors/immunogenicity.md#prime) | Executable path or command on `PATH`. |
| `AEGIS_HOME` | [AEGIS](predictors/binding.md#aegis) | An extracted AEGIS checkpoint directory or `aegis_models.tar.gz` archive. |
| `BIGMHC_DIR` | [BigMHC](predictors/binding.md#bigmhc) | A BigMHC clone. |
| `CAPHLA_HOME` | [CapHLA](predictors/binding.md#caphla) | A CapHLA snapshot. |
| `DEEPMHCIIPRO_HOME` | [DeepMHCIIpro](predictors/binding.md#deepmhciipro) | An unpacked DeepMHCIIpro directory or `.whl` archive. |
| `DEEPIMMUNO_HOME` | [DeepImmuno](predictors/immunogenicity.md#deepimmuno) | A DeepImmuno checkout. |
| `DEEPTAP_HOME` | [DeepTAP](predictors/processing.md#deeptap) | A DeepTAP checkout. |
| `ERAMER_HOME`, `ERAMER_PWM` | [ERAMER](predictors/processing.md#eramer), `eramer-step` | An ERAMER checkout, or the path to its `PWM.xlsx`. |
| `GRAPH_PMHC_HOME` | [Graph-pMHC](predictors/binding.md#graph-pmhc) | A `Genentech/gpmhc` checkout containing `models/baseline_model/model_final.pth`. |
| `MIXTCRPRED_HOME` | [MixTCRpred](predictors/tcr.md#mixtcrpred) | A MixTCRpred checkout. |
| `NETCLEAVE_DIR` | [NetCleave](predictors/processing.md#netcleave) | A NetCleave clone. |
| `NETTCR_DIR` | [NetTCR](predictors/tcr.md#nettcr) | A NetTCR checkout. |
| `PEPTIVERSE_HOME`, `PEPTIVERSE_ESM_HOME` | [PeptiVerse half-life](predictors/peptide-pk.md#peptiverse), [CPP](predictors/uptake.md#peptiverse-cpp) | The pinned PeptiVerse snapshot and local ESM2 weights. |
| `PLIFEPRED2_HOME`, `PFEATURE_HOME` | [PlifePred2](predictors/peptide-pk.md#plifepred2) | The `plifepred2` 1.1.0 package (`PFEATURE_HOME` optional; defaults to bundled `comp/`). |
| `REPITOPE_SCORE_TABLE` | [Repitope](predictors/immunogenicity.md#repitope) | Precomputed score CSV. Takes precedence in automatic mode. Inventory accepts local files only. |
| `REPITOPE_DATA_DIR` | Repitope | Directory containing Repitope data files, directly or under `data/in/`. |
| `REPITOPE_RSCRIPT` | Repitope | Rscript executable path or command. Selects local R in automatic mode when no table is configured. |
| `REPITOPE_DOCKER_IMAGE` | Repitope | Local image for the Docker backend. Defaults to `repitope:latest`. |
| `SPEARMINT_HOME`, `SPEARMINT_STAGE2_HOME` | [SPEARMINT](predictors/binding.md#spearmint) | Local checkpoint directory containing `config.json` and `model.safetensors` (for Stage 3 or Stage 2). |
| `TLIMMUNO2_HOME` | [TLimmuno2](predictors/immunogenicity.md#tlimmuno2) | A TLimmuno2 clone. |
| `TLSTAB_HOME` | [TLStab](predictors/binding.md#tlstab) | A `KavrakiLab/TL-MHC` checkout or its `TLStab/` subdirectory. |
| `TULIP_HOME` | [Tulip](predictors/tcr.md#tulip) | A TULIP-TCR checkout. |

## Choosing an interpreter

| Variable | Used by | Needs |
|---|---|---|
| `MIXMHCPRED_PYTHON` | [MixMHCpred](predictors/binding.md#mixmhcpred) and [PRIME](predictors/immunogenicity.md#prime) | Python in the isolated MixMHCpred environment |
| `MHCPRIME_PYTHON` | [MHCPrime](predictors/binding.md#mhcprime) | Python with the `mhcprime` extra |
| `HLAIIPRED_PYTHON` | [HLAIIPred](predictors/binding.md#hlaiipred) | Python with the `hlaiipred` extra |
| `PREPIBIND_PYTHON` | [PREpiBind](predictors/binding.md#prepibind) | Python with the `prepibind` extra |
| `DEEPMHCIIPRO_PYTHON` | [DeepMHCIIpro](predictors/binding.md#deepmhciipro) | Python with `torch` and `numpy` (isolated subprocess) |
| `DEEPIMMUNO_PYTHON` | [DeepImmuno](predictors/immunogenicity.md#deepimmuno) | Optional legacy TensorFlow / `tf-keras` interpreter (unused by default; native NumPy inference needs no sidecar) |
| `TLIMMUNO2_PYTHON` | [TLimmuno2](predictors/immunogenicity.md#tlimmuno2) | TensorFlow with Keras 2, or newer TensorFlow plus `tf-keras` |
| `DEEPTAP_PYTHON` | [DeepTAP](predictors/processing.md#deeptap) | Optional legacy subprocess interpreter (`torch`, `pytorch_lightning`, `numpy`, `pandas`); unused by default because native PyTorch inference runs in-process |
| `MIXTCRPRED_PYTHON` | [MixTCRpred](predictors/tcr.md#mixtcrpred) | `torch`, `torchvision`, `pytorch_lightning`, `numpy`, `pandas`, `scipy`, `sklearn` |
| `TULIP_PYTHON` | [Tulip](predictors/tcr.md#tulip) | An isolated Python 3.11 with `torch` and `transformers==4.32.1` |
| `PEPTIVERSE_PYTHON` | [PeptiVerse half-life](predictors/peptide-pk.md#peptiverse), [CPP](predictors/uptake.md#peptiverse-cpp) | torch, `transformers==4.46.0`, xgboost, lightning; CPP requires `scikit-learn==1.7.2` |
| `PLIFEPRED2_PYTHON` | [PlifePred2](predictors/peptide-pk.md#plifepred2) | The `plifepred2` runtime |
| `NETCLEAVE_PYTHON` | [NetCleave](predictors/processing.md#netcleave) | The NetCleave runtime |
| `PEPSICKLE_PYTHON` | [Pepsickle](predictors/processing.md#pepsickle) | Interpreter for subprocess-isolated inference |
| `PEPSICKLE_GB_PYTHON` | Pepsickle gradient-boosted models | A Python 3.8 runtime with scikit-learn 0.23.2; see [cleavage models](cleavage/models.md#proteasome-models) |

A `*_PYTHON` path that does not exist raises an error rather than falling back.
Sidecar interpreters run with `PYTHONNOUSERSITE=1`, so packages installed with
`pip install --user` are invisible to them; install into the interpreter itself.

`TF_USE_LEGACY_KERAS=1` is set by the DeepImmuno and TLimmuno2 wrappers for
their subprocess; you do not need to set it yourself.

## Testing

| Variable | Meaning |
|---|---|
| `MHCTOOLS_TEST_ENV` | Path to an `activate.sh` for `./test.sh`; `/dev/null` disables it. See [testing](testing.md). |
| `TEST_SH_MAX`, `TEST_SH_MIN`, `PER_WORKER_GB` | Worker limits for `./test.sh`. |

## CleaveNet

`CLEAVENET_HOME` selects the pinned source/weight installation; otherwise the
managed `mhctools fetch cleavenet` installation is used. `CLEAVENET_PYTHON`
selects the isolated TensorFlow 2.18.0 interpreter. See [CleaveNet](cleavage/cleavenet.md).
