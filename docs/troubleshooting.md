# Troubleshooting

## `mhctools ls` says `ready` but prediction fails

`ls` is an inventory: `ready` means the required path was located, not that the
tool works. Run `mhctools predictors` for a capability report. Its `LOCATED`,
`RUNNABLE` and `REPRODUCED` columns are independent, and `not checked` is never
promoted to success. See [inventory is not capability](artifacts.md#inventory-is-not-capability).

```sh
mhctools predictors netmhcpan calis --check reproduced --json
```

## A lettered NetMHC build cannot be found

`netmhcpan42e` requires the exact 4.2e build. Check the bundle with
`netMHCpan-4.2e --version`, or list managed builds with
`mhctools ls netmhcpan --versions`. For a manually installed executable,
put its directory on `PATH` or pass its full path as `program_name` in Python.
See [release selection](predictors/binding.md#compare-netmhcpan-and-netmhciipan-releases).

## `UnsupportedAllele`

The predictor does not support that allele, or the allele is the wrong class
(a DR allele passed to a class I predictor). For the [NetMHC](predictors/binding.md#netmhc) family the error
names the command that lists supported alleles, for example
`netMHCpan-4.2 -listMHC`. See [allele names](alleles.md).

## A prediction table is shorter than my input, or `ValueError` about missing pairs

`predict()` returns one result per input peptide in input order, and raises if a
backend omits a requested peptide-allele pair rather than returning a shorter
list. If you scan proteins, remember the window is narrow by default; see
[peptide lengths](predictors/index.md#peptide-lengths).

## A cleavage score is missing or zero

[Pepsickle](predictors/processing.md#scoring-peptides) leaves the default score
blank when fewer than three residues follow a supplied peptide.
[NetChop](predictors/processing.md#netchop) can return zero without downstream
context. Pass `c_flanks=` for fragments or use `predict_proteins()` for
complete sequences.

## `env: python2: No such file or directory`

[NetMHC](predictors/binding.md#netmhc) 3.4 and [NetMHCcons](predictors/binding.md#netmhccons) need Python 2 and a Linux x86 executable. On macOS or
ARM Linux use the pinned container setup in [legacy NetMHC on Apple
Silicon](backends.md#legacy-netmhc-on-apple-silicon).

The native tcsh launcher may instead print `python2:: Too many arguments.` when
Python 2 is missing. After provisioning the container runtime, run
`source env/test-backends/activate.sh` before direct `pytest` or predictor
commands. Check `command -v netMHC-3.4`: it should resolve to the generated
`env/test-backends/bin/netMHC-3.4`, not the native bundle launcher. `./test.sh`
loads this activation file automatically.

## NetChop fails with a Docker error

[NetChop](predictors/processing.md#netchop) 3.1 ships 32-bit x86 Linux binaries, so on macOS and ARM Linux it runs
in a network-disabled Docker container. Docker must be running and the pinned
image must be pulled once beforehand; see [NetChop](predictors/processing.md#netchop).
Use `NetChop(execution="native")` on x86 Linux.

## Torch or TensorFlow errors from a sidecar predictor

[DeepTAP](predictors/processing.md#deeptap), [DeepImmuno](predictors/immunogenicity.md#deepimmuno), [TLimmuno2](predictors/immunogenicity.md#tlimmuno2), [MixTCRpred](predictors/tcr.md#mixtcrpred), [Tulip](predictors/tcr.md#tulip), [PeptiVerse](predictors/peptide-pk.md#peptiverse) and [PlifePred2](predictors/peptide-pk.md#plifepred2)
run in a separate interpreter chosen by a `*_PYTHON` variable; see
[environment variables](env-vars.md). Common causes:

- the interpreter lacks the dependency (the error names the missing module);
- `tensorflow` and `tf-keras` versions differ, which imports `tensorflow` fine
  and then raises `AttributeError` on `tensorflow.keras`; install a matching
  pair;
- the package was installed with `pip install --user`, which sidecars cannot
  see.

## Crash from duplicate OpenMP runtimes on macOS (Pepsickle)

Construct it with `Pepsickle(isolate_subprocess=True)` to run inference in a
short-lived subprocess.

## TLimmuno2 is very slow

Its percentile rank is computed against about 90,000 background peptides per
distinct allele, so a call costs about a minute per allele regardless of how
many peptides it scores. Batch peptides by allele.

## MixMHCpred refuses my output directory

`predict_detailed(..., output_dir=...)` and `predict_allele_sequences(...)`
require a path that does not exist yet, because [MixMHCpred](predictors/binding.md#mixmhcpred) deletes and recreates
its output directory.

## Tests skip, or `--require-all` fails

Prediction tests that need an installed tool skip when it is absent. The release
gate `--require-all` turns skips into failures. See [testing](testing.md) and
[installing optional backends](backends.md).
