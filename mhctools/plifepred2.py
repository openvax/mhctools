# Copyright (c) 2026 Mount Sinai School of Medicine
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

"""Wrapper for PlifePred2's natural-peptide half-life model.

.. warning::

   **This endpoint's physical unit and assay matrix are not established.**
   PlifePred2 1.1.0 documents the inverse target transform
   (``y = log10(t)``) in its inference script, but ships no publication, no
   training data, and no target unit or assay-matrix definition (its README
   explicitly leaves the physical unit unconfirmed). By default this wrapper
   therefore reports only the model's native ``log10`` output as ``score`` and
   leaves ``value`` empty. Pass ``assume_log10_seconds=True`` to opt in to a
   half-life in hours, accepting the unit inference below.

What is actually known
----------------------
The shipped sequence model (``models/Sequence_model.sav``) is a scikit-learn
``ExtraTreesRegressor`` over 100 selected Pfeature sequence descriptors plus
five binary modification flags (``d``, ``ct``, ``nt``, ``cyc``, ``ptm`` — all
zero for natural peptides). Upstream's ``plifepred2.py`` applies ``10**y`` to
the raw estimator output. Being monotone in half-life, the native output ranks
peptides identically regardless of the underlying time unit.

What is inferred, and how strongly
----------------------------------
Reading the target unit as ``log10(half-life in seconds)`` matches the leaf
range of ``Sequence_model.sav``: the minimum leaf value (``1.349725``) inverts
to ``22.4 s`` (consistent with the ~20-second floor in the lineage paper,
Mathur et al. 2018, PLoS ONE 13(6):e0196829) and the maximum (``6.331832``)
inverts to ``24.85 days``. Under ``log2`` or ``ln`` the same extrema would
invert to a few seconds up to ~9 minutes, which is implausible for a peptide
half-life dataset. Because the maximum exceeds the 2018 paper's 24-hour
ceiling, PlifePred2 was trained on a different dataset, so the lineage paper's
filters cannot independently establish the target unit.

What is not established at all
------------------------------
The **species and assay matrix**. Whether PlifePred2's data is whole blood,
plasma, serum or a mixture, from which species, and ex vivo or in vivo, is
unknown. The wrapper therefore uses generic ``Kind.peptide_half_life`` with
no invented matrix. Do not report this as a measured whole-blood property or
treat it as interchangeable with :mod:`mhctools.peptiverse`'s human-serum
endpoint. Resolving this needs the authors or a model-specific publication.

Natural peptides only
---------------------
Upstream's sequence model accepts five coarse global modification flags
(D-amino acid, C-terminal, N-terminal, cyclization, PTM), and upstream also
ships separate SMILES and PDB models. Only the unmodified natural-peptide
sequence path (all five modification flags zero) is wrapped here; modified
inputs and non-standard residues are rejected rather than reduced to the
natural-peptide sequence model.

Installation
------------
Installed as a separate GPLv3 package, never vendored:

- ``PLIFEPRED2_HOME`` — the installed ``plifepred2`` 1.1.0 package directory,
  holding ``models/Sequence_model.sav``, ``models/sequence_features.tsv``, and
  the bundled ``comp/pfeature_comp.py`` + ``comp/Data/`` resources
  (``pip install plifepred2==1.1.0`` into an isolated environment, then point
  at its ``site-packages/plifepred2``).
- ``PFEATURE_HOME`` (optional) — overrides the bundled ``PLIFEPRED2_HOME/comp``
  directory if a separate Pfeature directory is supplied.

Provenance and limits
---------------------
Upstream: https://pypi.org/project/plifepred2/ and
https://github.com/shindebpratik/plifepred2
Lineage: https://doi.org/10.1371/journal.pone.0196829

PlifePred2 itself cites no publication, so its training set is unverified
beyond what the artifacts reveal.
"""

import math
import os
from pathlib import Path
import tempfile

import pandas as pd

from .process_helpers import resolve_sidecar_python
from ._validation import validate_timeout
from .optional_backend import (
    BackendSpec,
    ModelIdentity,
    backend_inventory,
    inspect_artifact,
    prediction_cache_key,
    run_python_sidecar,
    sidecar_import_error,
)
from .peptide_input import (
    coerce_peptide_inputs_with_errors,
    sequence_only_chemistry_error,
)
from .pred import Kind, MeasurementContext, PeptideResult, Prediction
from .unsupported_residue import UnsupportedResidueError
from .wrapper_base import AlleleFreePredictor

#: Upstream package version this wrapper was written and verified against.
UPSTREAM_VERSION = "1.1.0"

#: sha256 of the ``plifepred2-1.1.0-py3-none-any.whl`` these paths were read from.
UPSTREAM_WHEEL_SHA256 = (
    "4af0c75e914c810110f38f4302c1d8a3fc6b1922791b6e0bf0130b9193132390")

# Enforce explicit peptide-length bounds rather than silently scoring
# out-of-domain peptides.
PLIFEPRED2_MIN_PEPTIDE_LENGTH = 12
PLIFEPRED2_MAX_PEPTIDE_LENGTH = 100

_VALID_AMINO_ACIDS = frozenset("ACDEFGHIKLMNPQRSTVWY")

_SEQUENCE_MODEL = os.path.join("models", "Sequence_model.sav")
_SEQUENCE_FEATURES = os.path.join("models", "sequence_features.tsv")
_SEQUENCE_FEATURE_TYPES = (
    "AAC,DPC,PCP,RRI,DDR,SEP,SER,SPC,CTC,CeTD,PAAC,APAAC,QSO")

_PLIFEPRED2_ARTIFACTS = {
    _SEQUENCE_MODEL: (
        "natural_peptide_extra_trees",
        "a135bf82470edbd863025f3d6c2e508d701b47b291bd62e603e3d19e32db73dd",
        "joblib_pickle"),
    _SEQUENCE_FEATURES: (
        "selected_sequence_features",
        "6ad121a72cbd338c9565735b55e78994804e9b86b0cad1012217211060d13420",
        "tsv"),
}

_PFEATURE_ARTIFACTS = {
    "pfeature_comp.py": (
        "sequence_descriptor_implementation",
        "e2c1ee55747ee5ddd23709c868a371f158b0f477c3dab9a29f0371e138d94dbf",
        "python_source"),
    os.path.join("Data", "Schneider-Wrede.csv"): (
        "qso_distance_matrix",
        "5ae5c4e83e41490464ac0fc120e209de2e87a2b37b8ed3350b028b7760b89a56",
        "csv"),
    os.path.join("Data", "Grantham.csv"): (
        "qso_distance_matrix",
        "87baa46a74c6510d466011358973d340d943844aeb8ce5fb46541db97aaa883c",
        "csv"),
    os.path.join("Data", "PhysicoChemical.csv"): (
        "pfeature_startup_resource",
        "f8e94cf9464539ddd0e9e97a20da2fe0ffbdcb8a48c1a632d7117153bea11c04",
        "csv"),
    os.path.join("Data", "aaind.txt"): (
        "pfeature_startup_resource",
        "c1f208dca562e550033a1079ba6d403dc6f0ef75dc9ef6238803f975d3cdc550",
        "text"),
    os.path.join("Data", "aaindex.csv"): (
        "pfeature_startup_resource",
        "c18b4e54a40136b56533100e69c6f8251d80eb5923a02a00db6d00b14d843b65",
        "csv"),
    os.path.join("Data", "AAIndexNames.csv"): (
        "pfeature_startup_resource",
        "608dca782677b57349c1a6a208be2411278db35fa739c26bdb522b275ebe0f43",
        "csv"),
    os.path.join("Data", "data"): (
        "paac_property_table",
        "ee61f3c40c87ccacd1b2070faad781ad0ce2e923a52b74d2a9836e2a5884061d",
        "tsv"),
    os.path.join("Data", "aa_attr_group.csv"): (
        "cetd_attribute_groups",
        "8cfa34e00a569810ab9af6c2562e27bb3dc2064eac0f24ca2920faa7ea90b4d9",
        "tsv"),
}

PLIFEPRED2_BACKEND_SPEC = BackendSpec(
    name="plifepred2",
    endpoint="peptide_half_life_unknown_matrix_native_regression",
    developed_against="plifepred2@%s" % UPSTREAM_VERSION,
    license="PlifePred2: GPL-3.0; bundled Pfeature: GPL-3.0",
    serialization="joblib pickle extra-trees",
    entry_point="prediction_only",
    supported_platforms=("linux-x86_64-cpu", "macos-arm64-cpu"),
    supported_interpreters=("python3.11", "python3.12"),
)

_SECONDS_PER_HOUR = 3600.0


def half_life_hours(log10_seconds):
    """Convert a raw PlifePred2 prediction to hours.

    This applies the **inferred** ``log10(seconds)`` transform; see the module
    docstring for the evidence and its limits. Upstream documents ``10**y``
    without confirming the physical time unit, so a caller reaching for this
    is accepting that inference.
    """
    return (10.0 ** log10_seconds) / _SECONDS_PER_HOUR


def _find_plifepred2_home(plifepred2_home=None):
    """Resolve the installed ``plifepred2`` package directory."""
    candidate = plifepred2_home or os.environ.get("PLIFEPRED2_HOME")
    if not candidate:
        home = Path.home() / "plifepred2"
        if home.is_dir():
            candidate = str(home)
    if not candidate:
        raise FileNotFoundError(
            "PlifePred2 not found. Set PLIFEPRED2_HOME or pass "
            "plifepred2_home= to the constructor. `pip install plifepred2==1.1.0` "
            "into an environment and point at its site-packages/plifepred2.")
    candidate = str(Path(candidate).expanduser().resolve())
    for relative in (_SEQUENCE_MODEL, _SEQUENCE_FEATURES):
        if not Path(candidate, relative).is_file():
            raise FileNotFoundError(
                f"{relative} not found in {candidate!r}. PlifePred2 requires the "
                f"plifepred2 {UPSTREAM_VERSION} package layout.")
    return candidate


def _find_pfeature_home(pfeature_home=None, plifepred2_home=None):
    """Resolve the Pfeature directory (bundled ``comp/`` or explicit checkout)."""
    candidate = pfeature_home or os.environ.get("PFEATURE_HOME")
    if not candidate and plifepred2_home:
        bundled = Path(plifepred2_home) / "comp"
        if (bundled / "pfeature_comp.py").is_file():
            candidate = str(bundled)
    if not candidate:
        home = Path.home() / "Pfeature" / "Standalone"
        if home.is_dir():
            candidate = str(home)
    if not candidate:
        raise FileNotFoundError(
            "Pfeature not found. Use plifepred2 1.1.0's bundled comp/ directory, "
            "set PFEATURE_HOME, or pass pfeature_home= to the constructor.")
    candidate = str(Path(candidate).expanduser().resolve())
    if not Path(candidate, "pfeature_comp.py").is_file():
        raise FileNotFoundError(
            "pfeature_comp.py not found in %r — point at plifepred2's comp/ "
            "directory or Pfeature's Standalone directory." % candidate)
    for relative in _PFEATURE_ARTIFACTS:
        if relative == "pfeature_comp.py":
            continue
        if not Path(candidate, relative).is_file():
            raise FileNotFoundError(
                "%s not found in %r — the pinned Pfeature process reads this "
                "resource during sequence descriptor extraction."
                % (relative, candidate))
    return candidate


def plifepred2_runtime_error(python, timeout=120):
    """Check the isolated estimator and descriptor dependencies without loading weights."""
    from .plifepred2_sidecar import _EXPECTED_SCIKIT_LEARN
    return sidecar_import_error(
        python, "import joblib, pandas, scipy, rdkit, networkx, six\n"
        "from sklearn.exceptions import InconsistentVersionWarning",
        timeout=timeout, sklearn_version=_EXPECTED_SCIKIT_LEARN)


def plifepred2_installation(plifepred2_home=None, pfeature_home=None, assume_log10_seconds=False):
    """Resolve the package and descriptor roots and inspect both sets of files."""
    plifepred2_home = _find_plifepred2_home(plifepred2_home)
    pfeature_home = _find_pfeature_home(pfeature_home, plifepred2_home=plifepred2_home)
    artifacts = []
    for relative, (role, expected_sha256, serialization) in (
            _PLIFEPRED2_ARTIFACTS.items()):
        artifacts.append(inspect_artifact(
            name="plifepred2/%s" % relative,
            role=role,
            path=Path(plifepred2_home) / relative,
            expected_sha256=expected_sha256,
            serialization=serialization))
    for relative, (role, expected_sha256, serialization) in (
            _PFEATURE_ARTIFACTS.items()):
        artifacts.append(inspect_artifact(
            name="pfeature/%s" % relative,
            role=role,
            path=Path(pfeature_home) / relative,
            expected_sha256=expected_sha256,
            serialization=serialization))
    return plifepred2_home, pfeature_home, backend_inventory(
        spec=PLIFEPRED2_BACKEND_SPEC,
        artifacts=artifacts,
        settings={
            "assume_log10_seconds": assume_log10_seconds,
            "descriptor": _SEQUENCE_FEATURE_TYPES,
            "model_variant": "natural",
            "scikit_learn": "1.7.2",
        })


class PlifePred2(AlleleFreePredictor):
    """Peptide half-life predictions from local PlifePred2 1.1.0.

    Parameters
    ----------
    plifepred2_home : str, optional
        Installed ``plifepred2`` 1.1.0 package directory. Resolved from the
        argument, then ``$PLIFEPRED2_HOME``, then ``~/plifepred2``.
    pfeature_home : str, optional
        Pfeature directory containing ``pfeature_comp.py`` and ``Data/``.
        Resolved from the argument, then ``$PFEATURE_HOME``, then bundled
        ``<plifepred2_home>/comp``, then ``~/Pfeature/Standalone``.
    plifepred2_python : str, optional
        Interpreter with ``plifepred2==1.1.0`` (``scikit-learn==1.7.2``,
        ``joblib``, ``pandas``). Resolved from the argument, then
        ``$PLIFEPRED2_PYTHON``, then the current interpreter.
    assume_log10_seconds : bool
        Opt in to reporting a half-life in hours by treating the model's output
        as ``log10(seconds)``. Off by default: upstream documents ``10**y``
        without confirming the physical time unit (see the module docstring).
        While off, ``value`` is left empty and only the native output is
        reported, in ``score``. Turning it on is an assertion that you accept
        the inference.
    allow_unverified_assets : bool
        Permit explicitly supplied files whose checksums differ from the pinned
        model and Pfeature inventory. False by default. Their actual identity
        is still recorded in :attr:`artifact_inventory` and every prediction.
    subprocess_timeout : float, optional
        Maximum seconds allowed for the isolated inference process.
    """

    mhc_class = "none"

    @classmethod
    def class_kind_support(cls):
        return {
            Kind.peptide_half_life: {
                "mhc_dependence": "none",
                "mhc_class": "none",
            },
        }

    def __init__(
            self,
            plifepred2_home=None,
            pfeature_home=None,
            plifepred2_python=None,
            assume_log10_seconds=False,
            allow_unverified_assets=False,
            subprocess_timeout=300):
        self.subprocess_timeout = validate_timeout(
            subprocess_timeout, name="subprocess_timeout", allow_none=True)
        self.plifepred2_home, self.pfeature_home, self.artifact_inventory = (
            plifepred2_installation(plifepred2_home, pfeature_home, assume_log10_seconds))
        self.plifepred2_python = resolve_sidecar_python(plifepred2_python, "PLIFEPRED2_PYTHON")
        self.assume_log10_seconds = assume_log10_seconds
        self.artifact_inventory.require_usable(
            allow_unverified=allow_unverified_assets)
        self.last_qc = pd.DataFrame()

    def __str__(self):
        return ("PlifePred2(plifepred2_home=%r, pfeature_home=%r, "
                "assume_log10_seconds=%r)") % (
            self.plifepred2_home, self.pfeature_home,
            self.assume_log10_seconds)

    def _default_pred_kind(self):
        return Kind.peptide_half_life

    def _predictor_name(self):
        return "plifepred2"

    @property
    def predictor_version(self):
        return self.artifact_inventory.predictor_version

    def _check_peptides(self, peptides):
        for index, peptide in enumerate(peptides):
            if not peptide:
                raise ValueError("Empty peptide is not allowed")
            if not (PLIFEPRED2_MIN_PEPTIDE_LENGTH
                    <= len(peptide) <= PLIFEPRED2_MAX_PEPTIDE_LENGTH):
                raise ValueError(
                    "PlifePred2 supports peptides of %d-%d residues; got %r "
                    "(length %d). Upstream drops out-of-range sequences "
                    "silently, so they are rejected here instead."
                    % (PLIFEPRED2_MIN_PEPTIDE_LENGTH,
                       PLIFEPRED2_MAX_PEPTIDE_LENGTH, peptide, len(peptide)))
            invalid = set(peptide) - _VALID_AMINO_ACIDS
            if invalid:
                raise UnsupportedResidueError(
                    "Peptide %r contains non-standard residues: %s. Only the "
                    "natural-peptide model is wrapped, so modified peptides "
                    "are rejected rather than scored as their unmodified "
                    "sequence." % (peptide, "".join(sorted(invalid))),
                    peptides=(peptide,),
                    residues=invalid,
                    input_indices=(index,),
                    field="peptide",
                    predictor_name=self.__class__.__name__,
                )

    def _input_error(self, peptide_input):
        error = sequence_only_chemistry_error(peptide_input)
        if error:
            return error
        try:
            self._check_peptides([peptide_input.sequence])
        except ValueError as error:
            return str(error)
        return None

    def _measurement_context(self, status="available", detail=None):
        return MeasurementContext(
            estimate_type="ml_predicted",
            status=status,
            analyte="parent peptide",
            matrix=None,
            unit=(
                "hours"
                if status == "available" and self.assume_log10_seconds
                else None),
            transform=(
                "linear"
                if status == "available" and self.assume_log10_seconds
                else None),
            score_semantics=(
                "native regression output; target transform and assay "
                "context unresolved"
                if status == "available" else None),
            detail=detail,
        )

    def predict(self, peptides, on_unsupported="raise"):
        """Predict peptide half-life for a list of peptides.

        Inputs may be strings (the backward-compatible shorthand for a
        canonical unmodified L-peptide with free termini) or exact
        :class:`~mhctools.peptide_input.PeptideInput` records. Modified forms
        are never reduced to sequence. By default the first unsupported input
        raises; ``on_unsupported="record"`` returns an explicit unavailable
        prediction in that position and scores the supported remainder.

        Returns
        -------
        list of PeptideResult
            One entry per input peptide, in input order, each holding a single
            ``Kind.peptide_half_life`` prediction with an empty ``allele`` and
            an unspecified matrix because upstream's assay mixture is unknown.

            ``score`` is always the model's **native output** — higher means
            longer-lived, which is all that is needed to rank. ``value`` is the
            half-life in hours, and is filled **only** when the predictor was
            constructed with ``assume_log10_seconds=True``; otherwise it is
            ``None``, because the transform from the native output to a
            duration is inferred rather than documented.
        """
        if on_unsupported not in ("raise", "record"):
            raise ValueError("on_unsupported must be 'raise' or 'record'")
        records = coerce_peptide_inputs_with_errors(peptides)
        if not records:
            self.last_qc = pd.DataFrame()
            return []

        errors = []
        for item, _, coercion_error in records:
            if coercion_error is not None:
                errors.append(str(coercion_error))
            else:
                errors.append(self._input_error(item))

        if on_unsupported == "raise" and any(errors):
            index = next(i for i, error in enumerate(errors) if error)
            coercion_error = records[index][2]
            if coercion_error is not None:
                raise coercion_error
            raise ValueError(f"Input {index} is unsupported: {errors[index]}")

        unique_supported = list(dict.fromkeys(
            seq for (_, seq, _), error in zip(records, errors) if not error))
        if unique_supported:
            output = self._run_sidecar(unique_supported)
            by_seq = {
                row["peptide"]: row for row in output.to_dict("records")}
        else:
            by_seq = {}

        identity = ModelIdentity(
            software_version=self.artifact_inventory.spec.developed_against,
            model_name=self._predictor_name(),
            weights_sha256=self.artifact_inventory.identity_sha256,
        ).identity_fields()
        results, qc = [], []
        for index, ((peptide_input, seq, _), error) in enumerate(
                zip(records, errors)):
            cache_key = (
                prediction_cache_key(peptide_input, self.artifact_inventory)
                if peptide_input is not None else None)
            if error:
                prediction = Prediction(
                    kind=Kind.peptide_half_life,
                    peptide=seq,
                    score=None,
                    predictor_name=self._predictor_name(),
                    predictor_version=self.predictor_version,
                    peptide_input=peptide_input,
                    measurement_context=self._measurement_context(
                        status="unsupported", detail=error),
                    cache_key=cache_key,
                    **identity)
                qc.append({
                    "__mhctools_id": index,
                    "input_index": index,
                    "peptide": seq,
                    "occurrence_id": (
                        peptide_input.occurrence_id
                        if peptide_input is not None else None),
                    "status": "unsupported",
                    "log10_seconds": None,
                    "hours_if_log10_seconds": None,
                    "reason": error,
                })
            else:
                row = by_seq[seq]
                native = row["log10_seconds"]
                prediction = Prediction(
                    kind=Kind.peptide_half_life,
                    peptide=seq,
                    score=native,
                    value=(half_life_hours(native)
                           if self.assume_log10_seconds else None),
                    predictor_name=self._predictor_name(),
                    predictor_version=self.predictor_version,
                    peptide_input=peptide_input,
                    measurement_context=self._measurement_context(),
                    cache_key=cache_key,
                    **identity)
                qc.append({
                    "__mhctools_id": index,
                    "input_index": index,
                    "peptide": seq,
                    "occurrence_id": (
                        peptide_input.occurrence_id
                        if peptide_input is not None else None),
                    "status": "available",
                    "log10_seconds": native,
                    "hours_if_log10_seconds": row["hours_if_log10_seconds"],
                    "reason": None,
                })
            results.append(PeptideResult(preds=(prediction,)))
        self.last_qc = pd.DataFrame(qc)
        return results

    def _run_sidecar(self, peptide_list):
        with tempfile.TemporaryDirectory(prefix="mhctools_plifepred2_") as tmp:
            tmp_path = Path(tmp)
            input_path = tmp_path / "input.csv"
            output_path = tmp_path / "output.csv"
            pd.DataFrame({
                "__mhctools_id": range(len(peptide_list)),
                "peptide": peptide_list,
            }).to_csv(input_path, index=False)

            sidecar = Path(__file__).with_name("plifepred2_sidecar.py")
            arguments = [
                "--pfeature-home", self.pfeature_home,
                "--model", str(Path(self.plifepred2_home, _SEQUENCE_MODEL)),
                "--features", str(Path(self.plifepred2_home, _SEQUENCE_FEATURES)),
                "--input", str(input_path),
                "--output", str(output_path),
            ]
            if self.subprocess_timeout is not None:
                arguments.extend([
                    "--pfeature-timeout", str(self.subprocess_timeout)])
            run_python_sidecar(
                backend_name="PlifePred2",
                python=self.plifepred2_python,
                sidecar=sidecar,
                args=arguments,
                timeout=self.subprocess_timeout)
            output = parse_plifepred2_results(output_path, peptide_list)

        self.artifact_inventory = (
            self.artifact_inventory.with_inference_reproduced())
        return output


def parse_plifepred2_results(filename, peptide_list):
    """Parse sidecar output into a DataFrame aligned with *peptide_list*.

    Pfeature links its feature rows to inputs by position only, so every input
    peptide must come back exactly once, under the ``__mhctools_id`` it was
    given and with its sequence unchanged. Anything else means the rows have
    shifted relative to the peptides and the scores belong to the wrong ones.

    Returns
    -------
    pandas.DataFrame
        Sorted by ``__mhctools_id``, carrying the model's native output as
        ``log10_seconds`` and, as ``hours_if_log10_seconds``, what that would
        mean in hours under the inferred transform. The column is named for
        its assumption on purpose: nothing upstream documents the target.
    """
    output = pd.read_csv(filename, keep_default_na=False)
    for column in ("__mhctools_id", "peptide", "log10_seconds"):
        if column not in output.columns:
            raise ValueError(
                "PlifePred2 output missing column %r; got %s"
                % (column, list(output.columns)))
    output["__mhctools_id"] = output["__mhctools_id"].astype(int)
    if sorted(output["__mhctools_id"].tolist()) != list(range(len(peptide_list))):
        raise RuntimeError(
            "PlifePred2 output did not preserve every input peptide: expected "
            "%d rows with ids 0..%d, got ids %s"
            % (len(peptide_list), len(peptide_list) - 1,
               sorted(output["__mhctools_id"].tolist())))
    output = output.sort_values("__mhctools_id").reset_index(drop=True)
    returned = output["peptide"].tolist()
    if returned != list(peptide_list):
        mismatched = [
            (i, sent, got)
            for i, (sent, got) in enumerate(zip(peptide_list, returned))
            if sent != got
        ]
        raise RuntimeError(
            "PlifePred2 returned a different peptide than it was given "
            "(id, sent, got): %s" % mismatched[:5])
    output["log10_seconds"] = output["log10_seconds"].astype(float)
    if not output["log10_seconds"].map(math.isfinite).all():
        raise RuntimeError(
            "PlifePred2 returned a non-finite prediction; the feature matrix "
            "is probably misaligned with the model")
    output["hours_if_log10_seconds"] = output["log10_seconds"].map(
        half_life_hours)
    return output
