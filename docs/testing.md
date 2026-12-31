# Running all tests

`./test.sh` runs the complete suite, with a memory-aware number of pytest
workers. Some integration tests require separately installed predictors and
models. Use the release gate to ensure every collected test actually passes:

```sh
TEST_SH_MAX=2 ./test.sh --require-all -ra
```

Local runs share a lock across OpenVax repositories. An interrupted or
failed lock acquisition stops the script before pytest starts. CI, nested
runs and explicit `TEST_SH_ALLOW_CONCURRENT=1` runs skip lock acquisition.

`--require-all` fails on skips, expected failures, and unexpected passes,
including module-level skips and parallel workers. Ordinary development runs
can still use availability-based skips when optional predictors are absent.
`./test.sh` prints skip and expected-failure reasons by default. Installed legacy
NetMHC executables that fail their startup probes produce test setup errors,
including the diagnostic output, even without `--require-all`. Their probes run
only when a test that needs the runtime is selected.
Prediction tests do not call IEDB or other public prediction services.
Internet access is needed only when installing model assets and runtimes.
For pinned Git snapshots, MHCTools retries transient connection failures
and selected HTTP errors up to twice during fetch and checkout. A missing
revision, access denial or certificate validation failure stops the transfer.

## Recorded vaccine fixtures

The [osteosarc fixtures](https://github.com/openvax/mhctools/blob/master/tests/data/osteosarc/README.md) contain source-linked
vaccine sequences and native output captures from seven real predictors.
Their parser and wrapper regression tests run offline in all public
Python CI jobs, without downloading models or installing osteosarc:

```sh
python -m pytest tests/test_osteosarc_fixtures.py --require-all
```

The fixture README documents source provenance, experimental-label caveats,
predictor versions, and the explicit regeneration commands.

## Real-model backend tests

“Optional” describes the extra software or model assets needed for a local
installation. It does not mean the backend lacks tests or is allowed to
disappear from CI. The public Python jobs run offline wrapper and fixture
tests; dedicated CI jobs provision Pepsickle, SMM/SMM-PMBEC, DeepTAP, and the
Keras-backed DeepImmuno/TLimmuno2/NetCleave models, then run real inference
with `--require-all`. That flag makes a skipped model test fail its job.
Different jobs are necessary because some upstream weights have separate
licenses and older runtime requirements. Legacy Keras runtimes stay isolated;
NetTCR runs in-process through mhctools's pure-NumPy TFLite evaluator.

“Setup group” is simply the name passed to `scripts/setup_test_backends.py`
to provision one bundle. For example, `gfeller` provisions the Gfeller lab's
MixMHCpred, MixMHC2pred and PRIME implementations; it is not a scientific
category of predictor.

`./test.sh` sources `env/test-backends/activate.sh` when it exists, so the
isolated runtimes set up by `scripts/setup_test_backends.py` are found
automatically. For direct `pytest` commands, source it yourself. Point
`MHCTOOLS_TEST_ENV` at a different `activate.sh`, or set
`MHCTOOLS_TEST_ENV=/dev/null` to run without this configuration. Installing the
backends is covered in [installing optional backends](backends.md); this page
is about running the tests that exercise them.

Each backend has focused tests. They probe the runtime and skip when it is
missing, so a skip means an unprovisioned runtime, not a broken wrapper. A
`*_PYTHON` path that does not exist raises instead of skipping, because that is a
misconfiguration.

| Backend | Setup group | Command |
|---|---|---|
| [MixMHCpred](predictors/binding.md#mixmhcpred), [PRIME](predictors/immunogenicity.md#prime) | `gfeller` | `pytest tests/test_mixmhcpred_runtime_integration.py tests/test_mixmhcpred.py tests/test_prime.py --require-all` |
| [PhageScout](cleavage/phagescout.md) full DESeq2 tables | `phagescout` | `pytest tests/test_phagescout_full_profiles.py --require-all` |
| [PeptiVerse half-life](predictors/peptide-pk.md#peptiverse) and [CPP classification](predictors/uptake.md#peptiverse-cpp), [PlifePred2](predictors/peptide-pk.md#plifepred2) | `half-life` | `pytest tests/test_peptiverse.py tests/test_peptiverse_cpp.py tests/test_plifepred2.py --require-all` |
| [Pepsickle](predictors/processing.md#pepsickle) neural and gradient-boosted models | `pepsickle` | `pytest tests/test_pepsickle_legacy.py tests/test_pepsickle_runtime.py --require-all` |
| [SMM](predictors/binding.md#smm-and-smm-pmbec), [SMM-PMBEC](predictors/binding.md#smm-and-smm-pmbec) | `smm` | `python -m pytest tests/test_smm.py tests/test_smm_integration.py --require-all` |
| [NetTCR](predictors/tcr.md#nettcr) (pure-NumPy TFLite, Python 3.11–3.14) | `nettcr` | `python -m pytest tests/test_nettcr.py --require-all -W error` |
| [DeepTAP](predictors/processing.md#deeptap) classification and regression | `deeptap` | `python -m pytest tests/test_deeptap.py --require-all -ra` |
| [DeepImmuno](predictors/immunogenicity.md#deepimmuno), [TLimmuno2](predictors/immunogenicity.md#tlimmuno2), [NetCleave](predictors/processing.md#netcleave) | `keras` | `python -m pytest tests/test_deepimmuno.py tests/test_tlimmuno2.py tests/test_netcleave.py --require-all -W error` |
| Legacy [NetMHC](predictors/binding.md#netmhc) | `legacy` | `TEST_SH_MAX=2 ./test.sh --require-all -ra` |

Notes on what CI asserts:

- **DeepTAP:** both classification and regression run on the pinned model
  snapshot in an isolated PyTorch/Lightning interpreter. Classification also
  checks the committed upstream demo scores. Missing models or runtimes fail
  the job through `--require-all`.
- **PeptiVerse CPP:** the original CPU SVC runs under scikit-learn 1.7.2.
  Direct native API scores, class labels, threshold and entropy agree with
  the adapter, including duplicates; five fixed source controls are replayed.
  This is source conformance, not independent biological validation.
- **MixMHCpred and PRIME:** the host uses pandas 3 and the isolated backend
  uses pandas below 3. Unmodified native launchers provide reference scores
  for multi-allele rows, duplicate peptides, sequence alignment, motifs/HTML,
  CLI output and nested PRIME execution. The host interpreter, pandas
  version and environment are checked before and after inference.
- **NetTCR** runs natively on Python 3.11–3.14 through mhctools's built-in
  pure-NumPy TFLite evaluator with no TensorFlow, LiteRT, or `tflite-runtime`
  installed in the host environment, zero warnings (`-W error`), and zero
  skipped model tests ([#651](https://github.com/openvax/mhctools/issues/651)).
- **DeepImmuno, TLimmuno2 and NetCleave** run through the isolated interpreter
  with the host free of TensorFlow. DeepImmuno and TLimmuno2 tests probe Keras-2
  availability; NetCleave tests require their runtime whenever its model assets
  are installed.
- **SMM:** the public Python jobs replay the
  [recorded SMM outputs](https://github.com/openvax/mhctools/blob/master/tests/data/osteosarc/smm/README.md) offline, and a
  dedicated integration job installs the pinned bundle and compares real
  inference for both methods against every recorded peptide/allele pair.
- **Pepsickle:** the CI job runs the constitutive and immunoproteasome profiles
  against direct upstream inference, checks runtime provenance, and exercises
  batch save/reload. This is implementation conformance, not held-out
  biological validation; see [cleavage validation](cleavage/validation.md).
- The legacy NetMHC runtime exists only for the old NetMHC 3.4 and [NetMHCcons](predictors/binding.md#netmhccons)
  integration tests.

Maintaining the pinned SMM subset is covered in [maintaining the IEDB SMM
subset](dev/smm-subset.md).

## Documentation checks

The predictor matrix is generated and tested:

```sh
python scripts/predictor_matrix.py            # rewrite docs/predictor-matrix.md
python scripts/predictor_matrix.py --check    # exit 1 if it is stale
python -m pytest tests/test_docs_predictor_matrix.py
```

The test fails when an exported predictor class or command-line name has no row
in the matrix. To build the site locally with broken links treated as errors:

```sh
python -m pip install -e '.[docs]'
mkdocs build --strict
```

The header version is read from `mhctools/__init__.py` during each docs build.
It describes the checked-out package version and is independent of GitHub
release metadata.

## CI and release verification

CI checks installation, dependencies, CLI startup, builds and lint on Python
3.11–3.14 with pandas 3.x. It discovers all tests and
runs every test without the
`requires_external_tool` marker. New offline test files join that matrix
automatically. Mark only tests that require separately installed predictor
binaries, weights, or isolated upstream runtimes; keep parser, mocked-adapter,
and validation tests in mixed modules unmarked. Run the same selection locally:

```sh
python -m pytest tests/ -m "not requires_external_tool" --strict-markers -ra
```

CI also runs the licensed [NetMHC](predictors/binding.md#netmhc) integration
suite, and separate real-model jobs for TULIP, [CapHLA](predictors/binding.md#caphla), [MixTCRpred](predictors/tcr.md#mixtcrpred), the two
half-life predictors, the three Gfeller MHC predictors,
[DeepImmuno](predictors/immunogenicity.md#deepimmuno)/[TLimmuno2](predictors/immunogenicity.md#tlimmuno2)/[NetCleave](predictors/processing.md#netcleave), [NetTCR](predictors/tcr.md#nettcr), and local [SMM](predictors/binding.md#smm-and-smm-pmbec)/[SMM-PMBEC](predictors/binding.md#smm-and-smm-pmbec). Each focused
model job uses `--require-all`, so a missing installation cannot silently turn it green.
The complete release run requires all installed backends and zero skips:

```sh
./lint.sh
TEST_SH_MAX=2 ./test.sh --require-all -ra
# After merging, from clean master:
PYTEST_ADDOPTS=--require-all TEST_SH_MAX=2 ./deploy.sh
```

The two-worker limit has completed the release suite on Apple Silicon. A
four-worker run intermittently crashed inside the emulated legacy NetMHCcons
runtime; [#599](https://github.com/openvax/mhctools/issues/599) tracks the unresolved
cause. A passing run with fewer workers does not establish a runtime fix.
Prediction failures remain test failures and are never retried or skipped.
The [parallel runtime investigation](dev/parallel-runtimes.md) records measured
loads, the verified timeout-cleanup fix, and the remaining diagnostic gaps for
both the QEMU crash and the native alignment timeout.

### Failed command batches

Command batches create owned process groups by default. A failed command,
startup or logging error, or `KeyboardInterrupt` cancels the active commands and
reaps their direct children before the original error returns. Cleanup errors
are attached to that error as notes; they do not prevent attempts to stop the
other commands. Caller-owned output files remain open for failure diagnostics.
While waiting for a batch, failures in later commands are observed without
waiting for an earlier command to finish first.

The legacy Docker test launcher separately owns its container. It creates a
uniquely named container before starting it, then removes that exact container
on completion or handled interruption. The cancellation regression checks a
real container whose command ignores `SIGTERM`; stopping the host Docker client
alone is insufficient. CI builds this runtime without licensed model assets and
runs the cleanup checks with `--require-all`.
If Docker is missing or the daemon is unreachable, local runs skip only
the tests that require a live container. The strict gate fails on those skips.

### Release ownership

`deploy.sh` prints the selected commit and temporary worktree. Lint, tests,
build and upload run there, and the tag points to the tested commit. The
worktree uses the caller's Python interpreter and installed test backends.
Local edits, branch switches and existing `dist/` files in the original
checkout stay separate. Changes to tracked files in the release worktree
stop publication. When requesting a version bump, keep the original checkout
clean and on the same commit until the script fast-forwards the branch.

`deploy.sh` uses the temporary `release-lock` branch on `origin` to allow one
deploy at a time across clones, worktrees and machines. Its unique owner commit
records the release version, author and timestamp. The lock covers verification,
build, upload and tagging. A competing deploy stops before running the gates.
Immediately before upload, the script checks ownership and repeats the remote
tag and PyPI checks. An existing release or failed lookup stops publication.

Normal completion, errors and handled interrupts release only the caller's own
lock. All remote Git operations in `deploy.sh` run with non-interactive SSH
bounds (`BatchMode=yes`, `ConnectTimeout`, `ServerAliveInterval`,
`ServerAliveCountMax`, respecting the user's SSH configuration) and a
per-command wall-clock deadline (`DEPLOY_GIT_REMOTE_TIMEOUT`, default `120`s;
SSH options configurable via `DEPLOY_SSH_CONNECT_TIMEOUT`,
`DEPLOY_SSH_SERVER_ALIVE_INTERVAL`, and `DEPLOY_SSH_SERVER_ALIVE_COUNT_MAX`).
A stalled transport terminates the child process group, names the stalled step
on stderr, and attempts owner-checked lock cleanup before exiting non-zero. A
killed process or lost network acknowledgement can still leave a lock behind.
Inspect it with:

```sh
git fetch --no-tags origin refs/heads/release-lock
git show --no-patch FETCH_HEAD
```

After confirming that deployment has stopped, remove the inspected owner with
a conditional push. A changed owner makes this command fail:

```sh
lock_commit=$(git rev-parse FETCH_HEAD)
git push --no-follow-tags \
    --force-with-lease="refs/heads/release-lock:$lock_commit" \
    origin :refs/heads/release-lock
```

The lock coordinates callers of `deploy.sh` sharing the same `origin`; direct
PyPI uploads do not participate. It is never automatically expired or stolen.

## CleaveNet source conformance

Provision with `python scripts/setup_test_backends.py cleavenet --python python3.11`,
source the generated activation file, then run
`python -m pytest tests/test_cleavenet.py --require-all`. The separate CI job runs
the real five-model ensemble; the quality matrix runs validation and mocked
output-contract regressions without TensorFlow. The recorded fixture comes
from official source inference, not an independent experimental benchmark.
