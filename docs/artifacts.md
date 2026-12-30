# Getting models and installing predictors

Most predictors need model weights, reference files or a snapshot of the
upstream tool. For entries marked `FETCHABLE yes`, use

```sh
mhctools fetch <name>
```

Predictors that ship their own download manager keep using it. mhctools reports
which manager owns the files and where they landed, rather than copying them
into a second cache.

## See what is installed

`mhctools ls` lists packaged and optional artifacts, where they live, and who
manages them. Status and manager fields go in a compact table, with installed
paths and missing-artifact notes below it.
The `detail` field in JSON and Python contains the same diagnostic and
recommended next step. Discovery never runs recovery commands.

```sh
mhctools ls                               # every artifact
mhctools ls mixtcrpred                    # one artifact
mhctools ls mixtcrpred --models --downloaded
mhctools ls --json                        # full structured records
mhctools ls --data-dir /shared/models     # inventory rooted somewhere else
```

For manual tools, `ls`, `fetch` and `predictors` follow the wrapper's default
selection. A broken [dedicated setting](env-vars.md) such as `PRIME_EXECUTABLE`,
`MIXMHC2PRED_EXECUTABLE` or `MIXMHCPRED_PATH` blocks fallback to another copy.
Correct the setting or unset it to resume discovery. An explicit Python
constructor argument takes priority over the corresponding setting.

### Locally provisioned models and score tables

Use `ls` for offline inspection. Use `predictors` to check the selected runtime
after the files pass inspection.

```sh
mhctools ls peptiverse peptiverse-cpp plifepred2 repitope --json
mhctools predictors peptiverse peptiverse-cpp plifepred2 repitope --check runnable --timeout 60 --strict
```

These four entries use local files. `fetch` confirms an existing installation
or explains how to fix it. It leaves the files and environments unchanged.
None of the four has a registered reference reproduction check.

- [PeptiVerse](optional-backends.md#peptiverse-inventory) and PeptiVerse CPP
  verify distinct checkpoints. A listing of both hashes the shared ESM2
  files once. A later listing checks them again.
- [PlifePred2](optional-backends.md#plifepred2-inventory) checks the model,
  feature list and Pfeature resources. Set `PLIFEPRED2_HOME` to the installed
  package directory. Unset `PFEATURE_HOME` to select its bundled `comp/`.
- [Repitope](predictors/immunogenicity.md#repitope) validates the local CSV
  selected by `REPITOPE_SCORE_TABLE` for table lookup only. A URL stays
  offline and requires a local copy for inventory. Without a table, both
  required `.fst` files must exist under `REPITOPE_DATA_DIR` or its `data/in/`
  directory. A runtime check queries the R package when `REPITOPE_RSCRIPT`
  is set. Otherwise it inspects the selected local Docker image. Neither
  check runs a model or validates the contents of the binary data files.

### Software and weights

```sh
mhctools ls pepsickle mhcflurry netmhcpan
mhctools predictors pepsickle mhcflurry netmhcpan --check runnable --strict --timeout 60
mhctools predictors pepsickle mhcflurry netmhcpan --json
```

The first command locates files without starting external workers. The second
checks that each selected program launches or imports. The JSON output
includes full hashes. Tables show the first twelve characters. A dash or
empty string means the field is unknown or inapplicable.

| Field | Meaning |
|---|---|
| `software_version` | Installed package, executable version or managed source revision |
| `model_name` | Selected model or bundle |
| `weights_version` | Independently published weight release, when available |
| `weights_sha256` | SHA-256 of the selected file, [MHCflurry bundle](predictors/binding.md#mhcflurry) or verified checkpoint bundle |
| `reference_sha256` | SHA-256 of the normalized sequence corpus used by the alignment wrapper |

The artifact manager's `version` field remains available for `fetch --version`.
It can identify a target revision even before installation. Use the separate
fields above for installed versions and [prediction rows](results.md).

- [Pepsickle](predictors/processing.md#pepsickle) ships weights with the package.
  Inventory describes the default epitope model. With `PEPSICKLE_PYTHON` set,
  `ls` reports the launcher as configured without starting it.
  `predictors` and `fetch pepsickle` check the selected interpreters and
  report the epitope worker's package version and weights hash. Fetching
  Pepsickle leaves the host environment unchanged. For another family,
  use `pepsickle_runtime_status(model_type=...)`.
- MHCflurry has independent package and model releases. For example, software
  2.5.45 can run release 2.3.0. The affinity and presentation bundles can
  have different hashes within the same release. Inventory checks the
  manifests and required weight files before reporting a bundle as ready.
  If the default standalone bundle is absent, `predictors mhcflurry-affinity`
  can report the presentation bundle's affinity model, path and identity.
  An incomplete bundle or broken explicit override fails the check.
  `ls mhcflurry-affinity` and `fetch mhcflurry-affinity` still refer to
  the affinity download.
- For PeptiVerse and PlifePred2, `version` identifies the target revision
  or package release. `weights_sha256` identifies the selected endpoint
  checkpoint. The full inventory digest in `detail` also covers supporting
  files and settings. PlifePred2 reports the installed software version
  when the selected package has adjacent distribution metadata.
  Repitope uses the local CSV digest as its table version and leaves
  weight fields empty.
- NetMHCpan requires a licensed installation. Set `NETMHCPAN_EXECUTABLE` to
  select a specific executable. Otherwise MHCTools looks for `netMHCpan`,
  then supported versioned launchers such as `netMHCpan-4.2`, newest first.
  For each name it checks `PATH` then `$NETMHC_BUNDLE_HOME/bin`. If neither
  has a launcher it uses the newest managed release. An invalid
  explicit override fails discovery. Inventory reads the adjacent
  `data/version` when available. A runnable check also probes the banner.
  The executable version alone establishes no independent weight release.

## References and checkpoints

Install one named release at a time. The following commands download about
1.70 GiB in total. Repeating them verifies the installed copies offline.

```sh
for name in iedb-foreignness self-dissimilarity mhcprime hlaiipred prepibind neoag-gbm itcell
do
    mhctools fetch "$name"
done
mhctools predictors iedb-foreignness self-dissimilarity neoag-gbm itcell --check runnable --strict
mhctools predictors mhcprime hlaiipred prepibind --check located --strict
```

| Name | Installed data | Download |
|---|---|---:|
| `iedb-foreignness` | [NeoantigenEditing](https://github.com/LukszaLab/NeoantigenEditing/tree/0126b82b1b4c0d44b6e3f5559c43e6022b8cdbd3/data) January 2022 IEDB subset, 4,103 entries | 394 KiB |
| `self-dissimilarity` | [Ensembl 115](https://ftp.ensembl.org/pub/release-115/fasta/homo_sapiens/pep/) human GRCh38 all translations, 245,535 entries, 178.8 MiB uncompressed | 18.7 MiB |
| `mhcprime` | [MHCPrime](https://github.com/ntranoslab/MHCPrime) class I base checkpoint, pseudosequences, feature table and background scores | 98.9 MiB |
| `hlaiipred` | [HLAIIPred](https://github.com/pfizer-opensource/HLAIIPred) class II checkpoints, configuration and both chain references | 8.7 MiB |
| `prepibind` | [PREpiBind](https://huggingface.co/daylight-00/prepibind) four FP32 research checkpoints, [FP16 ESMC backbone](https://huggingface.co/daylight-00/esmc-300m-2024-12) and [full-length HLA embeddings](https://huggingface.co/datasets/daylight-00/prepibind-embeddings) | 1.58 GiB |
| `deepmhciipro` | [DeepMHCIIpro](https://github.com/ZhuLab-Fudan/DeepMHCIIpro) v1.0.2 wheel with 25-model `PMC` and `PMC-Context` class II ensembles, 11,053 pseudosequences, and `%Rank` thresholds | 144.1 MiB |
| `aegis` | [AEGIS](https://zenodo.org/records/8210867) Zenodo 8210867 CC-BY-4.0 archive with 4-seed `iedb_nod`, `iedb`, and `nod` MHC class II Transformer ensembles | 494.9 MiB |
| `spearmint` | [SPEARMINT](https://huggingface.co/dkarthikeyan1/spearmint) Stage 3 assay/temperature-conditioned MINT pMHC-I stability checkpoint (`safetensors`) and 13,040-allele HLA consensus sequence table (MIT) | 3.04 GiB |
| `spearmint-stage2` | [MINT Stage 2](https://huggingface.co/dkarthikeyan1/mint-stage2-stability) SPA 37 °C pMHC-I stability checkpoint (`safetensors`) and HLA consensus sequence table (MIT) | 3.04 GiB |
| `neoag-gbm` | [NeoAgGBM](predictors/immunogenicity.md#neoag-gbm) ensemble shipped in the wheel | None |
| `itcell` | All nine [ITCell](cleavage/itcell.md) profiles shipped in the wheel | None |

After installing the five public releases, run
`python -m pytest tests/test_installed_model_bundles.py --require-all`
from a development checkout to verify the real reference counts, sequence
digests and checkpoint containers without executing model code.

The [foreignness predictors](predictors/foreignness.md) use an explicit Python
reference first, then the corresponding [environment variable](env-vars.md),
then an installed reference. No managed download starts during construction.
A broken override blocks fallback. Inventory checks local files only and
withholds remote URLs. Each reference digest covers uppercase sequences in
file order, each followed by a newline. Headers and compression have no effect.
The alignment runtime check uses a short control after file verification.
Indexing the full human reference during prediction needs substantially more
memory than its compressed size.

For [MHCPrime](predictors/binding.md#mhcprime), [HLAIIPred](predictors/binding.md#hlaiipred)
and [PREpiBind](predictors/binding.md#prepibind), plain `fetch` installs the
model files. Add `--runtime` to get the pinned upstream inference source.
Install the matching extras in the interpreter that will run inference.

```sh
python -m pip install 'mhctools[mhcprime,hlaiipred,prepibind]'
for name in mhcprime hlaiipred prepibind
do
    mhctools fetch "$name" --runtime
done
mhctools predictors mhcprime hlaiipred prepibind --check reproduced --timeout 120 --strict
```

The Python equivalent is `MHCPrime.fetch()`, `HLAIIPred.fetch()` or
`PREpiBind.fetch()`. Installation verifies files without executing them.
Prediction runs the verified modules in an offline CPU subprocess. Inventory
reports the source revision separately from the model revision and weights
digest. The reproduction check compares one human control per default model
against direct upstream inference, including PREpiBind qualitative only.
See the [validation report](technical-report.md) for all four PREpiBind modes.
For an offline machine, transfer the model and source directories under
`artifacts/<name>/` together and install the dependencies separately.

For offline installation, copy the directory shown by `mhctools ls` from a
connected machine or supply the matching pinned FASTA. Keep relative paths
inside each model directory. Both `install` and `fetch` verify byte counts and
SHA-256 hashes before publishing a complete bundle through
[datacache](https://github.com/openvax/datacache). Inventory checks every file
again. A checkpoint bundle digest hashes the compact, sorted JSON mapping
from relative path to verified file digest. Use `fetch` to repair damaged
managed files. For different FASTAs, use an environment variable.

```sh
mhctools install iedb-foreignness /media/iedb.fasta
mhctools install self-dissimilarity /media/Homo_sapiens.GRCh38.pep.all.fa.gz
mhctools install hlaiipred /media/hlaiipred
mhctools install neoag-gbm
mhctools install itcell
```

The Python equivalents are `mhctools.fetch(name)` and
`mhctools.install(name, source)`. Omit the source for packaged models.
To use a custom `--data-dir` in later predictions, set `MHCTOOLS_DATA_DIR`
to the same directory.

## Install a licensed DTU archive

Start with a local tar archive you obtained from the Technical University of
Denmark (DTU). Choose the package for your operating system and CPU.
Only install software you trust. The installer makes no network requests,
submits no registration forms and runs no code from the archive. The
`predictors` command runs the selected tool.

~~~sh
mhctools install netmhcpan ~/Downloads/netMHCpan-4.2c.Darwin_arm64.tar.gz
mhctools ls netmhcpan
mhctools predictors netmhcpan --strict
mhctools ls netmhcpan --versions --json
~~~

Supported names are `netmhc`, `netmhcpan`, `netmhciipan`, `netmhccons`,
`netmhcstabpan` and `netchop`. Some releases ship their `data/` directory
separately. Supply both local archives in the same command.

~~~sh
mhctools install netmhcstabpan netMHCstabpan-1.0b.Linux.tar.gz \
  --data-archive netMHCstabpan-1.0-data.tar.gz --version 1.0b
~~~

The equivalent Python API is `mhctools.install(name, archive, version=None,
data_archive=None, data_dir=None)`. It returns the installed path, version,
platform, public DTU service URL and archive SHA-256 digests. These digests
identify the files you supplied. They do not authenticate DTU as the publisher
or assert an independent model release. The installation record omits the
original archive path and private download link.

MHCTools stages and validates the files before publishing the release under
`$MHCTOOLS_DATA_DIR/artifacts/dtu/<name>/<version>/`. The usual
[data directory](#where-snapshots-live) rules apply. Set `MHCTOOLS_DATA_DIR` in
the prediction process too if you used a custom `--data-dir`. The original
launcher stays intact. MHCTools configures a local copy when needed. Runtime
dependencies such as tcsh, Perl, Python 2 for legacy NetMHC, and the separate
tools required by NetMHCcons and NetMHCstabpan must already be available.
NetChop uses the [existing native or container runtime](predictors/processing.md#netchop).
Set `NETCHOP_HOME` to the installation directory containing an executable
`bin/netChop`. A shared `NETMHC_BUNDLE_HOME` is a hint for
`netchop-3.1/bin/netChop`. If the bundle lacks NetChop, discovery continues
with installation trees on `PATH`, then managed releases. Only the native
runtime can use a standalone `netChop` command as a last resort.

Manual installations retain precedence. `ls` reports the selected launcher
and its manager. `ls NAME --versions` and `mhctools.dtu_installations(name)`
list all managed releases, including any hidden by a manual launcher.
To update, install a newer archive. The newest managed version takes
precedence over older ones. A version-specific wrapper selects a matching
major and minor release. To pin a patch, use `--predictor netmhcpan42e`
or `NetMHCpan42(alleles=alleles, program_name="netMHCpan-4.2e")`.
See [comparing releases](predictors/binding.md#compare-netmhcpan-and-netmhciipan-releases)
for command lookup order. A damaged release appears as `invalid` with a
diagnostic. If the selected release is invalid, discovery fails without
silently switching to an older release.

For installations made with MHCTools 4.33.1 or later, inventory checks file
names, sizes, executable permissions and required links against the installation
record. Older installations get a layout check. Reinstalling the same archive
also compares the installed files byte for byte using SHA-256. If files have
changed, inspect the directory and explicitly remove that version before
reinstalling. Removal requires an intact receipt, data directory and verified
executables. Starting with 4.33.2, new installation records include relative
file names, sizes and executable permissions so diagnostics can identify the
first mismatch. For older records, rerun `mhctools install` with the original
archive and the same `--data-dir` for a file comparison.

If the receipt or launcher fails verification, restore the original from a
trusted backup or install into a separate directory. For verified releases,
the suggested replacement commands retain the version and data directory.
Replace `ARCHIVE` and, for split distributions, `DATA_ARCHIVE` with the
paths to your licensed files.

Stop processes using that version before removal. For example, to roll
back from 4.2c to a previously installed release, run

~~~sh
mhctools uninstall netmhcpan --version 4.2c
mhctools ls netmhcpan
~~~

`mhctools.uninstall("netmhcpan", "4.2c")` removes the same managed
directory. Manual installations and the downloaded archive remain untouched.

## Download an artifact

```sh
mhctools fetch mhcflurry                    # the upstream package's default compatible release
mhctools fetch mhcflurry --version 2.2.0    # an explicit release, for a reproducibility run
mhctools fetch eramer                       # pinned snapshot: code plus the wrapper's model files
mhctools fetch phagescout                   # optional CC BY 4.0 peptide tables (data only)
```

Academic licenses must be reviewed and accepted explicitly:

```sh
mhctools fetch nettcr --accept-license
mhctools fetch mixtcrpred --accept-license
mhctools fetch mixtcrpred --model A0201_NLVPMVATV   # MixTCRpred ships two checkpoints; name others
```

NetCleave and TLimmuno2 publish no license at all. mhctools can still fetch a
pinned snapshot, but only when you confirm that your own use is authorized.
Here `--accept-license` records that acknowledgement; it does not grant rights
mhctools does not have.

```sh
mhctools fetch netcleave --accept-license
mhctools fetch tlimmuno2 --accept-license
```

## Check what can run

`mhctools predictors` checks whether a backend can start. For Python
dependency failures, look for the selected interpreter and the last line of
its import error in `detail`. Check that environment before changing packages
in the one running MHCTools. A timeout is reported separately.

For PRIME, a launch check covers the PRIME command. Prediction also requires
MixMHCpred 3.0 or newer. Check both with `mhctools predictors prime mixmhcpred`.
MixMHC2pred has no help switch. Its launch check recognizes the expected
argument parser response when invoked without inputs.

Some backends have no reference test. For those backends, a successful
launch still fails `--check reproduced --strict`. Use `--check runnable` if
launching the backend is sufficient for your check.

```sh
mhctools predictors

# Run the registered reference-inference probes and fail if either backend does
# not reproduce its reference (unknown and not-checked also fail here).
mhctools predictors calis netchop --check reproduced --strict --json
```

## How `fetch` behaves

`fetch` works the same way for every artifact, whichever tier it belongs to.

Already-available counts as success, whether mhctools, a native
downloader, the package itself, or you installed it. Re-running is a no-op, so
a provisioning script can call `fetch` over a whole list without
special-casing manual tools. The `manager` and `fetchable` fields say who owns
each one. Naming a different destination or revision with `--data-dir` or
`--version` is a request to install that exact thing, so it is not satisfied by
an install found elsewhere; `--version` still errors if it disagrees with what
a foreign manager already has.

If an explicit override points to a missing file, correct or unset that
variable first. For example, a broken `NETMHCPAN_EXECUTABLE` takes precedence
over a valid managed copy. For MHCflurry, a missing default bundle can be
fetched with `mhctools fetch mhcflurry`. A broken model directory override
must be fixed separately.

With `--json`, only JSON goes to stdout. Downloader and git progress go to
stderr, so `mhctools fetch <name> --json | jq` is always safe.

## The same thing from Python

Use `mhctools.artifact_status(name)` for the selected installation.
`mhctools.resolve_manual_executable(name)` returns the launcher that would
take precedence over managed releases, or `None` if there is none. It raises
an error for an invalid dedicated setting.

```python
from mhctools import ERAMER, MHCflurry, fetch, list_artifacts

MHCflurry.fetch()
fetch("mhcflurry-affinity")
ERAMER.fetch()
for artifact in list_artifacts():
    print(artifact.name, artifact.manager, artifact.version, artifact.path)
```

`fetch()` obtains every safely and legally downloadable artifact the named
wrapper needs. It stops there: it does not install Python packages, execute
upstream setup scripts, or duplicate a cache owned by another package.

## Where snapshots live

The inventory and predictor constructors use the same snapshot resolver. A
constructor's explicit path wins, followed by the predictor's environment
variable, a complete checkout under `~/NAME` or `~/code/NAME`, and finally the
managed snapshot. The registry defines the conventional names for each tool;
CleaveNet uses its configured or managed location only. ERAMER also accepts a
single PWM file through `ERAMER_PWM` or its constructor.

Every selected checkout must contain the registry's required assets, including
model files matched by wildcard patterns. An incomplete conventional checkout
is skipped. An incomplete explicit path or environment override fails with the
missing paths listed; fix or unset that override to select another installation.
Managed snapshots additionally require a matching provenance manifest.

Python callers can use `resolve_artifact_path(name, explicit=None, data_dir=None)`
from `mhctools` to apply this same policy. It returns a checkout directory, or
the PWM file for ERAMER. `MHCTOOLS_DATA_DIR` selects the managed storage root for
constructors as well as the inventory.

mhctools-managed snapshots resolve their cache directory via `datacache.resolve_cache_dir`:
an explicit `--data-dir` / `--cache-root` (or Python `data_dir=`) wins, then
`MHCTOOLS_DATA_DIR`, then `<OPENVAX_DATA_CACHE>/mhctools`, then the shared
OpenVax platform cache (or an existing populated legacy directory such as
`~/Library/Application Support/mhctools`, `~/.local/share/mhctools`,
`~/.cache/mhctools`, or `~/.mhctools`). Set `OPENVAX_OFFLINE=1` (or
`DATACACHE_OFFLINE=1`) to forbid remote downloads while still reusing verified
cached artifacts.

Every snapshot lives under `artifacts/<tool>/<git-commit>/` and includes a
`.mhctools-artifact.json` recording its source repository, exact commit, sparse
paths, and license provenance.

[PhageScout's optional full peptide tables](cleavage/phagescout.md#optional-full-deseq2-peptide-profiles)
are data-only assets under `artifacts/phagescout/21387981/`. Their manifest
records fixed source URLs, byte counts and SHA-256 hashes instead of a git
commit; both tables, attribution and license are published atomically.
Each file download allows three attempts for timeouts and HTTP 408, 429, 500,
502, 503 or 504 responses, waiting one then two seconds between attempts.
Interrupted files restart from byte zero. Integrity failures and permanent
download errors stop immediately, leaving no partial installation.

## Who owns what: the MANAGER column

| Manager | Meaning |
|---|---|
| `mhctools package` / `<package> package` | Weights shipped inside an installed Python package |
| `mhcflurry` | [MHCflurry](predictors/binding.md#mhcflurry)'s own native download cache |
| `mhctools` | A verified data bundle, managed snapshot or locally installed DTU archive |
| `user` / `manual` | An existing checkout or licensed executable you own |

Manual artifacts are listed but `fetch` will not redistribute them.

Small published models such as [Calis](predictors/immunogenicity.md#calis) are fully embedded
in the mhctools package, appear as `mhctools package`, and never need a fetch.

## Inventory is not capability

`mhctools ls` is an artifact inventory: `ready` means the required path was
located, not that an executable works.

For a capability report, use `mhctools predictors`. Its `LOCATED`, `RUNNABLE`,
and `REPRODUCED` columns are independent observations, and `not checked` is
never promoted to success. `--check` sets the highest level it will attempt,
while `--strict` returns a nonzero exit unless every selected integration
reaches that level. Reproduction is available only for registered,
reference-backed probes. A successful help command establishes `runnable`, not
`reproduced`.

The earlier `mhctools integrations` spelling still works as an alias.

For [Pepsickle](predictors/processing.md#pepsickle), the artifact catalog
reports a selected external interpreter as `configured` without starting it.
Call `pepsickle_runtime_status(model_type)` to check that the selected
worker actually loads that family and to retrieve its version and hashes.

DeepImmuno, DeepTAP, TLimmuno2, and MixTCRpred have bounded dependency probes.
They use the same interpreter and dependency environment as prediction,
including each backend's `*_PYTHON` setting. Pepsickle checks both its normal
interpreter (`PEPSICKLE_PYTHON`, or the current Python) and its original in-vitro
GB interpreter (`PEPSICKLE_GB_PYTHON`, when configured). Repeated interpreters
are checked once. Interpreter paths retain virtualenv symlinks so checks and
predictions see the selected environment's packages. Invalid configured
interpreters fail instead of falling back to the current Python.

These dependency checks establish `runnable` only; model inference and
reference reproduction remain unverified. BigMHC, CapHLA, CleaveNet, ERAMER,
NetCleave, NetTCR, PhageScout, and TULIP currently have no registered runtime
probe. Their report explains the gap and leaves `runnable` unknown even when
their assets are located.

## Licensing

Some upstream tools are academic or non-commercial, and a few publish no
license at all. `--accept-license` records that you reviewed the terms and
confirmed your own use is authorized. It does not grant rights mhctools does
not have, and it cannot stand in for a license you must request yourself.

For DTU tools, complete the provider's registration yourself. The
[DTU academic request form and license](https://services.healthtech.dtu.dk/cgi-bin/sw_request?software=netMHCpan&version=4.2&packageversion=4.2e&platform=Linux)
describe the academic terms and the private link sent by email. Commercial
users must obtain the corresponding commercial license from DTU.
`--accept-license` cannot replace registration. Keep the licensed software
private. MHCTools does not redistribute DTU binaries.
