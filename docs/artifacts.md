# Getting models: `fetch`, `ls`, and `predictors`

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

```sh
mhctools ls                               # every artifact
mhctools ls mixtcrpred                    # one artifact
mhctools ls mixtcrpred --models --downloaded
mhctools ls --json                        # full structured records
mhctools ls --data-dir /shared/models     # inventory rooted somewhere else
```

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
| `weights_sha256` | SHA-256 of the selected file or [MHCflurry bundle](predictors/binding.md#mhcflurry) |

The artifact manager's `version` field remains available for `fetch --version`.
It can identify a target revision even before installation. Use the separate
fields above for installed versions and [prediction rows](results.md).

- [Pepsickle](predictors/processing.md#pepsickle) ships weights with the package.
  Inventory describes the default epitope model. With `PEPSICKLE_PYTHON` set,
  `ls` reports the launcher as configured. Run `predictors` to read the
  package version and weights hash from that interpreter. For another family,
  use `pepsickle_runtime_status(model_type=...)`.
- MHCflurry has independent package and model releases. For example, software
  2.5.45 can run release 2.3.0. The affinity and presentation bundles can
  have different hashes within the same release.
- NetMHCpan requires a licensed installation. Set `NETMHCPAN_EXECUTABLE` to
  select a specific executable. Otherwise MHCTools looks for `netMHCpan`,
  then supported versioned launchers such as `netMHCpan-4.2`, newest first.
  For each name it checks `PATH` then `$NETMHC_BUNDLE_HOME/bin`. An invalid
  explicit override fails discovery. Inventory reads the adjacent
  `data/version` when available. A runnable check also probes the banner.
  The executable version alone establishes no independent weight release.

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

`mhctools predictors` reports launchability, which is not the same as
reproduced inference:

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

An artifact that is missing and cannot be fetched fails with one shape of
message: what to install, then the environment variable or `PATH` entry the
wrapper actually reads.

With `--json`, only JSON goes to stdout. Downloader and git progress go to
stderr, so `mhctools fetch <name> --json | jq` is always safe.

## The same thing from Python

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
| `mhctools` | A pinned snapshot fetched into the data directory above |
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

The DTU [NetMHC](predictors/binding.md#netmhc)-family downloads are the clearest example: they are
identity-bound licenses. DTU requires a name, position, academic email,
affiliation, and acceptance, then sends a private download link. So
`--accept-license` cannot substitute for the official DTU request form, and
those installations stay `manual` in the inventory.
