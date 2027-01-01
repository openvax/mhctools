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

"""Wrapper for the Pepsickle proteasomal cleavage predictor."""

from dataclasses import dataclass
import hashlib
import importlib.metadata
import json
import logging
import os
from pathlib import Path
import subprocess
import sys
import threading

from .process_helpers import resolve_sidecar_python
from .cleavage import (
    CleavageModel, CleavageResult, CleavageSite, QuantitativeCleavageMixin,
    coerce_peptide)
from .hardware import MIB, PredictorCapabilities, plan_execution, resolve_precision
from .memory import register_model_cache, track_loaded_instance
from .processing_predictor import score_internal_survival
from .proteasome_predictor import ProteasomePredictor
from .pepsickle_runtime import (
    load_pepsickle_model,
    predict_pepsickle_neural_batch,
    runtime_identity,
)
from .unsupported_residue import UnsupportedResidueError

# Upstream pepsickle supports the 25 uppercase residue codes in its feature table
# (all ASCII letters except O). Normalize lowercase inputs and reject anything else
# cleanly with UnsupportedResidueError instead of leaking an upstream AssertionError.
_PEPSICKLE_VALID_RESIDUES = frozenset("ABCDEFGHIJKLMNPQRSTUVWXYZ")

# Models are cached by family/population; C/I is an inference input.
_CACHE_LOCK = threading.Lock()
_model_cache = {}
_identity_cache = {}


def _clear_model_cache() -> int:
    with _CACHE_LOCK:
        count = len(_model_cache)
        _model_cache.clear()
        return count


def _reset_instance_model(instance) -> None:
    instance._model = None


register_model_cache("pepsickle", _clear_model_cache)

logger = logging.getLogger(__name__)

PEPSICKLE_SUBPROCESS_TIMEOUT_SECONDS = 300
PEPSICKLE_DEFAULT_MODEL = "pepsickle-in-vivo-human-only"
PEPSICKLE_SETUP = (
    "Set PEPSICKLE_PYTHON to a compatible Python or launcher "
    "(PEPSICKLE_GB_PYTHON overrides it for in-vitro only). "
    "See https://openvax.github.io/mhctools/predictors/processing/#pepsickle")

PEPSICKLE_MODELS: dict[str, dict[str, object]] = {
    "pepsickle-in-vivo-" + population: dict(human_only=human)
    for population, human in (("human-only", True), ("all-mammal", False))
}
for _family in ("in-vitro", "in-vitro-2"):
    for _population, _human in (("human-only", True), ("all-mammal", False)):
        if _family == "in-vitro" and _human:
            continue  # Upstream's gradient-boosted model ignores human_only.
        for _label, _type in (("constitutive", "C"), ("immunoproteasome", "I")):
            PEPSICKLE_MODELS["pepsickle-%s-%s-%s" % (_family, _population, _label)] = dict(
                model_type=_family, human_only=_human, proteasome_type=_type)


def resolve_pepsickle_human_only(model_type, human_only=None):
    """Select human epitope weights by default and retain mammalian digestion models."""
    if model_type not in ("epitope", "in-vitro", "in-vitro-2"):
        raise ValueError("Unknown Pepsickle model_type %r" % model_type)
    if model_type == "in-vitro" and human_only:
        raise ValueError("The gradient-boosted model does not support human_only")
    return model_type == "epitope" if human_only is None else human_only


def resolve_pepsickle_python(model_type, python_executable=None):
    """Return the model family's configured Python, or None for host execution.

    Explicit paths win. The original in-vitro GB model then uses
    PEPSICKLE_GB_PYTHON when set; all families otherwise use PEPSICKLE_PYTHON.
    Prediction and capability checks share this selection policy.
    """
    value = python_executable
    if value is None and model_type == "in-vitro":
        value = os.environ.get("PEPSICKLE_GB_PYTHON")
    value = value or os.environ.get("PEPSICKLE_PYTHON")
    if not value:
        return None
    try:
        return resolve_sidecar_python(value)
    except FileNotFoundError as error:
        raise RuntimeError(
            "Pepsickle Python executable is not runnable: %s. %s" % (value, PEPSICKLE_SETUP)
        ) from error


def _pepsickle_identity(human_only, model_type="epitope", python_executable=None,
                       timeout=PEPSICKLE_SUBPROCESS_TIMEOUT_SECONDS, *, operation="identity"):
    """Return provenance from the interpreter that will actually predict."""
    cache_key = (bool(human_only), model_type, python_executable)
    if operation == "identity" and cache_key in _identity_cache:
        return _identity_cache[cache_key]
    try:
        if python_executable is None and operation == "identity":
            identity = runtime_identity(human_only, model_type)
        else:
            request = dict(operation=operation,
                           human_only=bool(human_only), model_type=model_type)
            completed = subprocess.run(
                [python_executable or sys.executable, "-c", _PEPSICKLE_SUBPROCESS_SCRIPT],
                input=json.dumps(request), text=True, capture_output=True, timeout=timeout)
            if completed.returncode:
                raise RuntimeError(completed.stderr.strip()[-600:] or
                                   "worker exited with code %d" % completed.returncode)
            identity = json.loads(completed.stdout)["identity"]
        required = ("package_version", "executable", "model_key", "weights_sha256",
                    "features_sha256", "inference_sha256")
        if not isinstance(identity, dict) or not all(
                isinstance(identity.get(key), str) and identity[key] for key in required):
            raise ValueError("Incomplete worker identity")
    except subprocess.TimeoutExpired as error:
        raise RuntimeError(
            "Pepsickle %s runtime inspection timed out after %.3g seconds. "
            "Retry `mhctools predictors pepsickle` with a longer --timeout. %s"
            % (model_type, timeout, PEPSICKLE_SETUP)) from error
    except (ImportError, OSError, RuntimeError, ValueError, KeyError, TypeError) as error:
        raise RuntimeError(
            "Could not inspect Pepsickle %s runtime: %s. %s"
            % (model_type, error, PEPSICKLE_SETUP)) from error
    if operation == "identity":
        _identity_cache[cache_key] = identity
    return identity


_PEPSICKLE_SUBPROCESS_SCRIPT = Path(__file__).with_name("pepsickle_runtime.py").read_text(encoding="utf-8")


@dataclass(frozen=True, slots=True)
class PepsickleRuntimeStatus:
    """Selected family, worker identity on successful load, and diagnostic."""

    model_type: str
    identity: dict | None
    detail: str

    @property
    def available(self) -> bool:
        """Whether the selected interpreter loaded the requested model."""
        return self.identity is not None


def pepsickle_runtime_status(model_type="epitope", *, human_only=None,
                             python_executable=None,
                             timeout=PEPSICKLE_SUBPROCESS_TIMEOUT_SECONDS) -> PepsickleRuntimeStatus:
    """Try loading one Pepsickle model in a short-lived worker without scoring.

    Parameters
    ----------
    model_type : {"epitope", "in-vitro", "in-vitro-2"}
        Model family used for both interpreter and weight selection.
    human_only : bool, optional
        Defaults to True for epitope and False for digestion. Gradient
        boosting supports only False.
    python_executable : str or None
        Explicit interpreter or launcher. Defaults to the prediction settings.
    timeout : float
        Maximum worker runtime in seconds.

    Returns
    -------
    PepsickleRuntimeStatus
        Check ``available`` before reading ``identity``, which includes the
        worker's package version, model key, executable, code and weight hashes.
        A missing or incompatible runtime yields a diagnostic in ``detail``.
    """
    human_only = resolve_pepsickle_human_only(model_type, human_only)
    if timeout <= 0:
        raise ValueError("timeout must be greater than zero")
    try:
        python = resolve_pepsickle_python(model_type, python_executable)
        identity = _pepsickle_identity(human_only, model_type, python, timeout, operation="probe")
    except RuntimeError as error:
        return PepsickleRuntimeStatus(model_type, None, str(error))
    return PepsickleRuntimeStatus(model_type, identity, "Model loaded in " + identity["executable"])


class Pepsickle(ProteasomePredictor):
    """
    Proteasomal cleavage predictor using an explicit upstream model family.

    Defaults to the human epitope model from Weeder et al. (Bioinformatics
    2021). The peptide score combines boundary evidence. The upstream
    epitope model was trained on C termini.

    For peptide inputs, supply at least three downstream residues or the
    score is missing, except for ``internal_survival``. Use ``predict_proteins``
    for complete sequences. A peptide ending at the protein C terminus
    requires no cut and receives a C-terminal factor of 1.

    Parameters
    ----------
    default_peptide_lengths : list of int, optional
        Peptide lengths used when scanning proteins. Default ``[8, 9, 10, 11, 12]``.

    scoring : str or callable, optional
        Defaults to ``"nterm_cterm"``, the geometric mean of the two boundary
        scores, or the C-terminal score alone when there is no N flank.
        See :class:`ProcessingPredictor` for alternative scoring functions.

    threshold : float
        Cleavage probability threshold used by pepsickle internally
        (default 0.5).

    human_only : bool, optional
        Defaults to True for epitope and False for digestion. Set False
        for the all-mammal epitope model.

    isolate_subprocess : bool
        If True, run pepsickle inference in a short-lived Python subprocess.
        This avoids macOS duplicate OpenMP runtime crashes when the parent
        process has already imported packages such as pandas, numpy, or
        pyarrow.

    subprocess_timeout : int
        Timeout in seconds for isolated pepsickle inference.

    model_type : {"epitope", "in-vitro", "in-vitro-2"}
        Epitope-trained neural ensemble (default), digestion-trained gradient
        boosting, or digestion-trained neural ensemble. The gradient-boosted
        artifact requires its compatible upstream scikit-learn runtime.

    python_executable : str or None
        Separate prediction interpreter or Python-compatible launcher. Implies
        subprocess isolation. Defaults to PEPSICKLE_GB_PYTHON for gradient
        boosting, then PEPSICKLE_PYTHON, then the current interpreter.

    proteasome_type : {"C", "I"} or None
        Constitutive or immunoproteasome; required for digestion models.
        Must be None for the proteasome-type-agnostic epitope model.
    """

    @classmethod
    def capabilities(cls) -> PredictorCapabilities:
        """Return Pepsickle's hardware capabilities (GPU/MPS/CPU for neural models)."""
        return PredictorCapabilities(
            supported_backends=("cuda", "mps", "cpu"),
            min_vram_bytes=128 * MIB,
            host_ram_per_worker_bytes=512 * MIB,
            default_batch_size_by_backend=(
                ("cuda", 16384),
                ("mps", 8192),
                ("cpu", 4096),
            ),
        )

    def __init__(
            self,
            default_peptide_lengths=None,
            scoring=None,
            threshold=0.5,
            human_only=None,
            isolate_subprocess=False,
            subprocess_timeout=PEPSICKLE_SUBPROCESS_TIMEOUT_SECONDS,
            model_type="epitope",
            proteasome_type=None,
            python_executable=None,
            *,
            device="auto",
            batch_size="auto",
            precision=None):
        self.human_only = resolve_pepsickle_human_only(model_type, human_only)
        if model_type == "epitope" and proteasome_type is not None:
            raise ValueError("The epitope model is proteasome-type agnostic")
        if model_type != "epitope" and proteasome_type not in ("C", "I"):
            raise ValueError("Digestion models require proteasome_type C or I")
        caps = (
            PredictorCapabilities(
                supported_backends=("cpu",),
                host_ram_per_worker_bytes=512 * MIB,
            )
            if model_type == "in-vitro"
            else self.capabilities()
        )
        resolved_precision = resolve_precision(precision)
        plan = plan_execution(
            caps,
            device=device,
            batch_size=batch_size,
            predictor_name=type(self).__name__,
        )
        ProteasomePredictor.__init__(
            self,
            default_peptide_lengths=default_peptide_lengths,
            scoring="nterm_cterm" if scoring is None else scoring,
        )
        self.threshold = threshold
        self.python_executable = resolve_pepsickle_python(model_type, python_executable)
        self.isolate_subprocess = bool(isolate_subprocess or self.python_executable)
        self.subprocess_timeout = subprocess_timeout
        self.model_type = model_type
        self.proteasome_type = proteasome_type
        self._requested_device = device
        self.execution_plan = plan
        self.device = plan.device
        self.batch_size = plan.batch_size or 4096
        self.precision = resolved_precision
        self._model = None

    def __str__(self):
        return "%s(model_type=%s, human_only=%s, scoring=%s, isolate_subprocess=%s)" % (
            self.__class__.__name__,
            self.model_type,
            self.human_only,
            getattr(self.scoring, "__name__", repr(self.scoring)),
            self.isolate_subprocess)

    def _predictor_name(self):
        if self.model_type != "epitope":
            return self._cleavage_model_from_identity(
                self.human_only, None, self.model_type, self.proteasome_type).name
        return "pepsickle"

    def _peptide_score(self, probs, offset, length, *, full_protein=False, scoring=None):
        """Keep Pepsickle's final zero sentinel out of peptide scores."""
        scoring_fn = self.scoring if scoring is None else scoring
        downstream = len(probs) - (offset + length)
        if full_protein and downstream == 0:
            # No cut is needed here. Preserve the raw per-residue profile.
            return scoring_fn(
                1.0, self.n_term_prob(probs, offset, length),
                self.internal_probs(probs, offset, length))
        if not full_protein and downstream < 3 and scoring_fn is not score_internal_survival:
            return None
        return super()._peptide_score(
            probs, offset, length, full_protein=full_protein, scoring=scoring_fn
        )

    @staticmethod
    def _cleavage_model_from_identity(human_only, identity, model_type="epitope",
                                      proteasome_type=None):
        population = "human-only" if human_only else "all-mammal"
        if identity is None:
            version = "unresolved: pepsickle runtime assets not inspected or not available"
        else:
            version = (
                "package:%s;model:%s;weights-sha256:%s;inference-sha256:%s;"
                "features-sha256:%s;runtime-sha256:%s"
                % (
                    identity["package_version"],
                    identity["model_key"],
                    identity["weights_sha256"],
                    identity["inference_sha256"],
                    identity["features_sha256"],
                    hashlib.sha256(json.dumps(identity, sort_keys=True).encode()).hexdigest(),
                )
            )
        if model_type == "epitope":
            name = "pepsickle-in-vivo-%s" % population
            assay = "Neural ensemble trained from observed epitope C termini"
            context = 8
        else:
            name = "pepsickle-%s-%s-%s" % (
                model_type, population,
                "constitutive" if proteasome_type == "C" else "immunoproteasome")
            assay = ("20S in-vitro digestion-trained %s; proteasome input %s" % (
                "gradient boosting" if model_type == "in-vitro" else "neural ensemble",
                proteasome_type))
            context = 3
        return CleavageModel(
            name=name,
            version=version,
            software_version=identity["package_version"] if identity else None,
            weights_sha256=identity["weights_sha256"] if identity else None,
            enzyme="proteasome epitope proxy" if model_type == "epitope" else "20S proteasome",
            uniprot="",
            species="Homo sapiens" if human_only else "Mammalia",
            compartments=("cytosol",),
            evidence="quantitative_model",
            references=(
                "https://doi.org/10.1093/bioinformatics/btab628",
                "https://github.com/pdxgx/pepsickle",
            ),
            assay=assay + "; %s training subset" % population,
            limitations=(
                "Native dimensionless model output, not an empirical cleavage, "
                "degradation, presentation, or vaccine efficacy probability. "
                "Uses a %d-residue context before P1 and after P1 with terminal "
                "padding. The upstream package deserializes a pickle model; "
                "isolate_subprocess controls process isolation but does not make "
                "an untrusted pickle safe." % context
            ),
            score_name="pepsickle_%s_model_output" % model_type.replace("-", "_"),
            score_units="dimensionless native model output",
            scored_endpoint="site_cleavage",
        )

    @classmethod
    def catalog_cleavage_model(cls, human_only=None, model_type="epitope", proteasome_type=None):
        """Describe a known optional model without claiming absent assets."""
        human_only = resolve_pepsickle_human_only(model_type, human_only)
        try:
            # A catalog/motif-only batch must not boot configured containers.
            # Selected predictors resolve their real identity before inference.
            identity = (None if resolve_pepsickle_python(model_type) else
                        _pepsickle_identity(human_only, model_type))
        except (ImportError, OSError, RuntimeError,
                importlib.metadata.PackageNotFoundError):
            identity = None
        return cls._cleavage_model_from_identity(human_only, identity, model_type, proteasome_type)

    def cleavage_model(self):
        """Return canonical per-bond metadata tied to installed assets."""
        return self._cleavage_model_from_identity(
            self.human_only, self._identity(),
            self.model_type, self.proteasome_type)

    def predict_cleavage(self, peptide):
        """Return every internal bond through the canonical cleavage contract.

        Pepsickle emits one score after each residue and forces its last score
        to zero because a sequence endpoint is not an internal peptide bond.
        This adapter maps array index ``i`` to bond ``i + 1`` and deliberately
        excludes that endpoint sentinel.
        """
        return self.predict_cleavage_many([peptide])[0]

    def predict_cleavage_many(self, peptides):
        """Assess sequence context, preserving free or unknown terminal states.

        Unknown termini imply only a sequence-context assessment and are
        recorded explicitly. Known terminal modifications remain unsupported.
        Inference is deduplicated by sequence with one model load per batch.
        """
        peptides = tuple(coerce_peptide(p) for p in peptides)
        model = self.cleavage_model()
        eligible = {
            p.sequence for p in peptides
            if p.n_term in ("free", "unknown")
            and p.c_term in ("free", "unknown")
            and not p.modifications
            and not p.unlocalized_modifications
        }
        scores = self.cleavage_probs_many(sorted(eligible))
        return tuple(self._canonical_result(peptide, model, scores.get(peptide.sequence))
                     for peptide in peptides)

    def _canonical_result(self, peptide, model, scores):
        if peptide.n_term not in ("free", "unknown") or peptide.c_term not in ("free", "unknown"):
            return CleavageResult(
                peptide,
                model,
                unsupported_reason=(
                    "Pepsickle does not model modified terminal chemistry"
                ),
            )
        if peptide.modifications or peptide.unlocalized_modifications:
            return CleavageResult(
                peptide,
                model,
                unsupported_reason=(
                    "Pepsickle does not model modified residues"
                ),
            )
        if len(scores) != len(peptide.sequence):
            raise ValueError(
                "Expected %d pepsickle scores for sequence, got %d"
                % (len(peptide.sequence), len(scores)))
        sites = tuple(
            CleavageSite(
                bond,
                "scored",
                "Pepsickle %s model output after residue %d" % (self.model_type, bond),
                float(score),
            )
            for bond, score in enumerate(scores[:-1], start=1)
        )
        identity = self._identity()
        conditions = (
            ("human_only", str(bool(self.human_only)).lower()),
            ("model_mode", self.model_type),
            ("proteasome_type", self.proteasome_type or "agnostic"),
            ("model_key", identity["model_key"]),
            ("threshold", "%.17g" % self.threshold),
            ("isolate_subprocess", str(bool(self.isolate_subprocess)).lower()),
            ("subprocess_timeout_seconds", str(self.subprocess_timeout)),
            ("runtime", json.dumps(identity, sort_keys=True)),
        )
        if "unknown" in (peptide.n_term, peptide.c_term):
            conditions += (("input_scope", "sequence_context_only; molecular termini unestablished"),)
        return CleavageResult(peptide, model, sites, conditions=conditions)

    def _identity(self):
        return _pepsickle_identity(
            self.human_only, self.model_type, self.python_executable, self.subprocess_timeout)

    def _load_model(self):
        if self._model is None:
            cache_key = (
                self.human_only,
                self.model_type,
                getattr(self, "device", "cpu"),
            )
            with _CACHE_LOCK:
                if cache_key not in _model_cache:
                    _model_cache[cache_key] = load_pepsickle_model(
                        self.human_only, self.model_type
                    )
                self._model = _model_cache[cache_key]
            track_loaded_instance(self, _reset_instance_model)
        return self._model

    def cleavage_probs(self, sequence):
        return self.cleavage_probs_many([sequence])[sequence]

    def cleavage_probs_many(self, sequences):
        return self.cleavage_batch(sequences)[0]

    def _needs_cleavage_for_scoring(self, peptide, n_flank, c_flank, scoring):
        """Skip NN inference for peptides lacking 3 downstream residues unless scoring internal survival."""
        return len(c_flank) >= 3 or scoring is score_internal_survival

    def _batch_metadata(self):
        if (type(self).cleavage_batch is not Pepsickle.cleavage_batch
                or "cleavage_batch" in self.__dict__):
            return {}
        identity = self._identity()
        model = self._cleavage_model_from_identity(
            self.human_only, identity, self.model_type, self.proteasome_type)
        return dict(predictor_version=model.version, **model.model_identity().identity_fields())

    def _check_pepsickle_sequence(self, seq, *, field="peptide", index=None):
        invalid = set(seq) - _PEPSICKLE_VALID_RESIDUES
        if invalid:
            raise UnsupportedResidueError(
                "Pepsickle does not support residue(s) %s in %s %r"
                % ("".join(sorted(invalid)), field, seq),
                peptides=(seq,),
                residues=invalid,
                input_indices=() if index is None else (index,),
                field=field,
                predictor_name=self.__class__.__name__,
            )

    def _prepare_predict_inputs(self, peptide_list, n_flank_list, c_flank_list):
        norm_peps = []
        for index, peptide in enumerate(peptide_list):
            cleaned = peptide.strip().upper()
            if not cleaned:
                raise ValueError(f"Empty peptide is not allowed (index {index})")
            self._check_pepsickle_sequence(cleaned, field="peptide", index=index)
            norm_peps.append(cleaned)
        norm_n = None
        if n_flank_list is not None:
            norm_n = []
            for index, flank in enumerate(n_flank_list):
                cleaned = flank.strip().upper()
                self._check_pepsickle_sequence(cleaned, field="n_flank", index=index)
                norm_n.append(cleaned)
        norm_c = None
        if c_flank_list is not None:
            norm_c = []
            for index, flank in enumerate(c_flank_list):
                cleaned = flank.strip().upper()
                self._check_pepsickle_sequence(cleaned, field="c_flank", index=index)
                norm_c.append(cleaned)
        return norm_peps, norm_n, norm_c

    def cleavage_batch(self, sequences):
        """Score unique sequences and report the identity checked for this batch."""
        raw_unique = list(dict.fromkeys(sequences))
        if not raw_unique:
            return {}, {}
        normalized_by_raw = {}
        for index, seq in enumerate(raw_unique):
            cleaned = seq.strip().upper()
            if not cleaned:
                raise ValueError("Empty sequence is not allowed")
            self._check_pepsickle_sequence(cleaned, field="sequence", index=index)
            normalized_by_raw[seq] = cleaned
        unique_sequences = list(dict.fromkeys(normalized_by_raw.values()))
        identity = self._identity()
        model = self._cleavage_model_from_identity(
            self.human_only, identity, self.model_type, self.proteasome_type)
        metadata = dict(predictor_version=model.version, **model.model_identity().identity_fields())
        if self.isolate_subprocess:
            scores = self._cleavage_probs_many_subprocess(unique_sequences, identity)
        else:
            try:
                if self.model_type in ("epitope", "in-vitro-2"):
                    model, _ = self._load_model()
                    scores = predict_pepsickle_neural_batch(
                        unique_sequences,
                        model,
                        model_type=self.model_type,
                        proteasome_type=self.proteasome_type or "C",
                        device=getattr(self, "device", "cpu"),
                        batch_size=getattr(self, "batch_size", 4096),
                        precision=getattr(self, "precision", "fp32"),
                    )
                else:
                    scores = {
                        sequence: self._cleavage_probs_in_process(sequence)
                        for sequence in unique_sequences
                    }
            except (ImportError, OSError) as error:
                raise RuntimeError("Pepsickle runtime unavailable: %s. %s" % (
                    error, PEPSICKLE_SETUP)) from error
        return {raw: scores[cleaned] for raw, cleaned in normalized_by_raw.items()}, metadata

    def _cleavage_probs_in_process(self, sequence):
        if self.model_type in ("epitope", "in-vitro-2"):
            model, _ = self._load_model()
            return predict_pepsickle_neural_batch(
                [sequence],
                model,
                model_type=self.model_type,
                proteasome_type=self.proteasome_type or "C",
                device=getattr(self, "device", "cpu"),
                batch_size=getattr(self, "batch_size", 4096),
                precision=getattr(self, "precision", "fp32"),
            )[sequence]
        model, predict = self._load_model()
        preds_raw = predict(
            sequence,
            model,
            mod_type=self.model_type,
            proteasome_type=self.proteasome_type or "C",
            threshold=self.threshold,
        )
        return [entry[2] for entry in preds_raw]

    def _cleavage_probs_many_subprocess(self, sequences, expected_identity):
        request_obj = {
            "model_type": self.model_type,
            "proteasome_type": self.proteasome_type,
            "human_only": bool(self.human_only),
            "threshold": float(self.threshold),
            "sequences": sequences,
        }
        if self.model_type in ("epitope", "in-vitro-2"):
            req_dev = getattr(self, "_requested_device", None)
            if (
                self.python_executable
                and req_dev == "auto"
                and not os.environ.get("MHCTOOLS_DEVICE")
            ):
                request_obj["device"] = "auto"
            else:
                request_obj["device"] = getattr(self, "device", "cpu")
            request_obj["batch_size"] = int(getattr(self, "batch_size", 4096))
            request_obj["precision"] = getattr(self, "precision", "fp32")
        payload = json.dumps(request_obj)
        try:
            result = subprocess.run(
                [self.python_executable or sys.executable, "-c", _PEPSICKLE_SUBPROCESS_SCRIPT],
                input=payload,
                text=True,
                capture_output=True,
                timeout=self.subprocess_timeout,
            )
        except subprocess.TimeoutExpired as e:
            msg = (
                "pepsickle subprocess timed out after %d seconds "
                "while scoring %d sequences"
                % (self.subprocess_timeout, len(sequences)))
            logger.warning(msg)
            raise RuntimeError(msg) from e
        except OSError as e:
            msg = "Could not start pepsickle subprocess: %s" % e
            logger.warning(msg)
            raise RuntimeError(msg) from e

        stderr_text = result.stderr.strip()
        if stderr_text:
            logger.warning("pepsickle subprocess stderr:\n%s", stderr_text)
        if result.returncode != 0:
            logger.warning(
                "pepsickle subprocess exited with code %d",
                result.returncode)
            if self.model_type == "in-vitro" and "sklearn.ensemble._gb_losses" in stderr_text:
                raise RuntimeError(
                    "Pepsickle's gradient-boosted artifact requires a compatible legacy "
                    "scikit-learn runtime; configure PEPSICKLE_GB_PYTHON (mhctools #471). "
                    "No alternative model was substituted.")
            raise RuntimeError(
                "pepsickle subprocess exited with code %d.\nstdout: %s\n"
                "stderr: %s\n%s"
                % (result.returncode, result.stdout.strip(), stderr_text, PEPSICKLE_SETUP))

        try:
            parsed = json.loads(result.stdout)
        except ValueError as e:
            logger.warning("Could not parse pepsickle subprocess JSON output")
            raise RuntimeError(
                "Could not parse pepsickle subprocess JSON output: %s"
                % result.stdout.strip()) from e

        if parsed.get("identity") != expected_identity:
            raise RuntimeError("Pepsickle runtime/assets changed between inspection and inference")
        results = parsed.get("results")
        if not isinstance(results, dict):
            logger.warning(
                "pepsickle subprocess output is missing a results object")
            raise RuntimeError(
                "pepsickle subprocess output is missing a results object")
        missing = [sequence for sequence in sequences if sequence not in results]
        if missing:
            logger.warning(
                "pepsickle subprocess omitted %d sequences",
                len(missing))
            raise RuntimeError(
                "pepsickle subprocess omitted %d sequences" % len(missing))

        output = {}
        for sequence in sequences:
            probs = results[sequence]
            if len(probs) != len(sequence):
                logger.warning(
                    "pepsickle subprocess returned %d scores for a "
                    "%d-residue sequence",
                    len(probs),
                    len(sequence))
                raise ValueError(
                    "Expected %d pepsickle scores for sequence, got %d"
                    % (len(sequence), len(probs)))
            output[sequence] = [float(p) for p in probs]
        return output


class PepsickleCleavage(QuantitativeCleavageMixin):
    """Canonical facade that leaves legacy peptide-level ``predict`` intact."""

    @classmethod
    def capabilities(cls) -> PredictorCapabilities:
        """Return Pepsickle's hardware capabilities (GPU/MPS/CPU for neural models)."""
        return Pepsickle.capabilities()

    def __init__(self, **kwargs):
        kwargs.setdefault("isolate_subprocess", True)
        self.predictor = Pepsickle(**kwargs)

    @property
    def model(self):
        return self.predictor.cleavage_model()

    def predict(self, peptide):
        return self.predictor.predict_cleavage(peptide)

    def predict_many(self, peptides):
        """Return canonical results with one isolated inference call per batch."""
        return self.predictor.predict_cleavage_many(peptides)
