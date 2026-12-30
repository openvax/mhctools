# Installing models and predictors

Most predictors require model weights, reference files, or an external binary.
Use `mhctools fetch` for open and fetchable artifacts, `mhctools install` for
licensed DTU archives and offline bundles, `mhctools ls` to see what is on
disk, and `mhctools predictors` to verify what can run.

## Download models (`mhctools fetch`)

```sh
# Open-source models
mhctools fetch mhcflurry
mhctools fetch mhcflurry --version 2.2.0    # pin a release for reproducibility
mhctools fetch caphla
mhctools fetch deeptap
mhctools fetch eramer
mhctools fetch spearmint

# Academic / non-commercial models (review upstream license first)
mhctools fetch bigmhc --accept-license
mhctools fetch nettcr --accept-license
mhctools fetch mixtcrpred --accept-license
mhctools fetch mixtcrpred --model A0201_NLVPMVATV

# Models with no published upstream license (confirms your own authorization)
mhctools fetch netcleave --accept-license
mhctools fetch tlimmuno2 --accept-license
```

How `fetch` behaves:

- **Idempotent**: if a valid artifact is already available (managed by
  mhctools, a native manager like MHCflurry, or a manual checkout), `fetch`
  succeeds without re-downloading. Passing `--data-dir` or `--version`
  requests that exact destination or revision.
- **No hidden installs**: `fetch` downloads model weights and pinned source
  snapshots only. It does not install Python packages, run upstream setup
  scripts, or accept licenses on your behalf.
- **Broken overrides fail loudly**: if an explicit environment variable such
  as `NETMHCPAN_EXECUTABLE` or `MIXMHCPRED_PATH` points to a missing path,
  fix or unset it rather than expecting silent fallback.
- **Machine-readable output**: with `--json`, only JSON goes to stdout while
  download progress goes to stderr (`mhctools fetch mhcflurry --json | jq`).

## Check what is installed and runnable

```sh
mhctools ls                               # every artifact and its location
mhctools ls mixtcrpred --models --downloaded
mhctools ls --json                        # structured inventory
mhctools ls --data-dir /shared/models     # inspect a custom cache root

mhctools predictors                       # check which predictors can run
mhctools predictors mhcflurry netmhcpan --check runnable --strict
mhctools predictors calis netchop --check reproduced --strict --json
```

### Inventory is not capability

`mhctools ls` reports whether required files were located (`ready` means files
exist on disk, not that inference works). `mhctools predictors` (alias:
`mhctools integrations`) checks `LOCATED`, `RUNNABLE`, and `REPRODUCED`
independently:

- `--check runnable` verifies that binaries launch or Python sidecar
  interpreters import required dependencies (checking each `*_PYTHON` setting
  without falling back to the host interpreter).
- `--check reproduced` runs registered reference-inference probes. Backends
  without a registered probe stay `not checked` and fail `--check reproduced --strict`.
- On dependency failures, inspect `detail` for the selected interpreter and
  the error line before changing packages in the host environment.

For PRIME, also check its nested MixMHCpred 3.0+ dependency with
`mhctools predictors prime mixmhcpred`. For Pepsickle, `ls` reports an
external `PEPSICKLE_PYTHON` as `configured` without starting it; use
`mhctools predictors pepsickle` or `pepsickle_runtime_status(model_type)` to
verify a specific model family.

## Install a licensed DTU archive

DTU predictors (`netmhcpan`, `netmhciipan`, `netmhc`, `netmhccons`,
`netmhcstabpan`, `netchop`) require an identity-bound license from DTU. After
downloading the archive for your OS and CPU from DTU, install it locally:

```sh
mhctools install netmhcpan ~/Downloads/netMHCpan-4.2f.Darwin_arm64.tar.gz
mhctools ls netmhcpan --versions
mhctools predictors netmhcpan --strict
```

For split releases with a separate data archive, pass both:

```sh
mhctools install netmhcstabpan netMHCstabpan-1.0b.Linux.tar.gz \
    --data-archive netMHCstabpan-1.0-data.tar.gz --version 1.0b
```

Remove a managed release after stopping any jobs using it:

```sh
mhctools uninstall netmhcpan --version 4.2c
```

Key details:

- **Offline & verified**: `install` makes no network requests, runs no code
  from the archive, validates layout and file digests, and publishes under
  `$MHCTOOLS_DATA_DIR/artifacts/dtu/<name>/<version>/`.
- **Precedence**: manual launchers on `PATH` or dedicated environment variables
  (such as `NETMHCPAN_EXECUTABLE` or `NETCHOP_HOME`) take precedence over
  managed releases. Among managed releases, the newest version wins; use
  versioned names like `netmhcpan42e` or `program_name="netMHCpan-4.2e"` to
  pin a specific build.
- **Integrity**: if a managed release is modified or damaged on disk,
  discovery marks it `invalid` and fails rather than silently switching to an
  older build. Reinstall after verifying or removing the damaged copy.
- **Runtime prerequisites**: system tools expected by DTU scripts (such as
  `tcsh`, `perl`, Python 2 for legacy NetMHC, or Docker for NetChop on
  macOS/ARM) must be available.
- **Python API**: `mhctools.install(name, archive, version=None, data_archive=None, data_dir=None)`,
  `mhctools.uninstall(name, version)`, and `mhctools.dtu_installations(name)`.

## References and checkpoints

Public reference corpora and neural checkpoints can be fetched individually
(repeating `fetch` verifies local SHA-256 digests offline):

| Name | Installed data | Download |
|---|---|---:|
| `iedb-foreignness` | [NeoantigenEditing](https://github.com/LukszaLab/NeoantigenEditing/tree/0126b82b1b4c0d44b6e3f5559c43e6022b8cdbd3/data) Jan 2022 IEDB subset (4,103 epitopes) | 394 KiB |
| `self-dissimilarity` | [Ensembl 115](https://ftp.ensembl.org/pub/release-115/fasta/homo_sapiens/pep/) GRCh38 proteome (245,535 entries; 178.8 MiB uncompressed) | 18.7 MiB |
| `hlaiipred` | [HLAIIPred](https://github.com/pfizer-opensource/HLAIIPred) class II checkpoints and chain tables | 8.7 MiB |
| `mhcprime` | [MHCPrime](https://github.com/ntranoslab/MHCPrime) class I base checkpoint and background scores | 98.9 MiB |
| `deepmhciipro` | [DeepMHCIIpro](https://github.com/ZhuLab-Fudan/DeepMHCIIpro) v1.0.2 class II ensembles and `%Rank` thresholds | 144.1 MiB |
| `aegis` | [AEGIS](https://zenodo.org/records/8210867) class II Transformer ensembles (CC-BY-4.0) | 494.9 MiB |
| `prepibind` | [PREpiBind](https://huggingface.co/daylight-00/prepibind) four research heads, ESMC backbone, and HLA embeddings | 1.58 GiB |
| `spearmint` | [SPEARMINT](https://huggingface.co/dkarthikeyan1/spearmint) Stage 3 pMHC-I stability checkpoint and HLA consensus table (MIT) | 3.04 GiB |
| `spearmint-stage2` | [MINT Stage 2](https://huggingface.co/dkarthikeyan1/mint-stage2-stability) SPA 37 °C stability checkpoint (MIT) | 3.04 GiB |
| `neoag-gbm` | [NeoAg GBM](predictors/immunogenicity.md#neoag-gbm) ensemble (bundled in wheel) | None |
| `itcell` | [ITCell](cleavage/itcell.md) cathepsin profiles (bundled in wheel) | None |

For MHCPrime, HLAIIPred, and PREpiBind, install the matching extra and pass
`--runtime` to fetch the pinned upstream inference code alongside the weights:

```sh
pip install 'mhctools[mhcprime,hlaiipred,prepibind]'
mhctools fetch mhcprime --runtime
mhctools fetch hlaiipred --runtime
mhctools fetch prepibind --runtime
```

For air-gapped or offline hosts, copy the directory shown by `mhctools ls` or
install a verified local FASTA/bundle directly:

```sh
mhctools install iedb-foreignness /media/iedb.fasta
mhctools install self-dissimilarity /media/Homo_sapiens.GRCh38.pep.all.fa.gz
mhctools install hlaiipred /media/hlaiipred
```

Set `MHCTOOLS_DATA_DIR` on the target host if you used `--data-dir`.

## Python API

```python
from mhctools import ERAMER, MHCflurry, artifact_status, fetch, list_artifacts

MHCflurry.fetch()
fetch("mhcflurry-affinity")
ERAMER.fetch()

status = artifact_status("mhcflurry")
for artifact in list_artifacts():
    print(artifact.name, artifact.manager, artifact.version, artifact.path)
```

`resolve_artifact_path(name, explicit=None, data_dir=None)` applies the same
resolution order as predictor constructors; `resolve_manual_executable(name)`
returns any manual launcher overriding managed DTU installs (or `None`).

## Advanced details

### Where snapshots live

Predictors resolve artifacts in this order:

1. Explicit constructor path argument.
2. Predictor environment variable (see [environment variables](env-vars.md)).
3. Conventional local checkout (`~/<Tool>` or `~/code/<Tool>`) containing all
   required assets.
4. Managed snapshot under the cache directory.

The managed cache root is resolved via
[datacache](https://github.com/openvax/datacache): `--data-dir` /
`--cache-root` (or Python `data_dir=`) wins, then `MHCTOOLS_DATA_DIR`, then
`<OPENVAX_DATA_CACHE>/mhctools`, then the platform cache (or an existing
populated legacy directory such as `~/.mhctools`). Set `OPENVAX_OFFLINE=1` or
`DATACACHE_OFFLINE=1` to forbid downloads while allowing verified cache hits.

Each managed snapshot lives under `artifacts/<tool>/<revision>/` with a
`.mhctools-artifact.json` provenance manifest.

| Manager (`mhctools ls`) | Meaning |
|---|---|
| `mhctools package` / `<pkg> package` | Weights bundled inside an installed Python package |
| `mhcflurry` | MHCflurry's own native download cache |
| `mhctools` | Verified data bundle, managed snapshot, or locally installed DTU archive |
| `user` / `manual` | Existing local checkout or licensed executable you own |

### Software and weights

`mhctools ls --json` and `mhctools predictors --json` report software and
weights separately (matching the provenance columns on
[prediction rows](results.md)):

| Field | Meaning |
|---|---|
| `software_version` | Installed package, executable version, or managed source revision |
| `model_name` | Selected model or bundle |
| `weights_version` | Independently published weight release (when distinct from software) |
| `weights_sha256` | SHA-256 of the selected file or verified checkpoint bundle |
| `reference_sha256` | SHA-256 of the normalized sequence corpus (alignment predictors) |

### Locally provisioned models and score tables

Four backends use locally provisioned files rather than `fetch`:

- **PeptiVerse** and **PeptiVerse CPP**: verify distinct checkpoints plus
  shared local ESM2 weights (`PEPTIVERSE_HOME`, `PEPTIVERSE_ESM_HOME`,
  `PEPTIVERSE_PYTHON`). See [conformance](optional-backends.md#peptiverse-inventory).
- **PlifePred2**: set `PLIFEPRED2_HOME` to the `plifepred2==1.1.0` package
  directory (unset `PFEATURE_HOME` to use its bundled `comp/`). See
  [conformance](optional-backends.md#plifepred2-inventory).
- **Repitope**: validates either a local `REPITOPE_SCORE_TABLE` CSV or `.fst`
  data files under `REPITOPE_DATA_DIR`, plus `REPITOPE_RSCRIPT` or Docker
  (`REPITOPE_DOCKER_IMAGE`). See [Repitope](predictors/immunogenicity.md#repitope).

Check all four offline with:

```sh
mhctools ls peptiverse peptiverse-cpp plifepred2 repitope --json
mhctools predictors peptiverse peptiverse-cpp plifepred2 repitope --check runnable --timeout 60 --strict
```

### Licensing

`--accept-license` records that you reviewed upstream academic/non-commercial
terms (or confirmed authorization for an unlicensed repository); it does not
grant rights mhctools does not hold and cannot replace direct DTU registration.
See [licensing](licensing.md) for all five license tiers.
