"""Class I and II predictors with separately verified source and checkpoint releases."""

import hashlib
import json
import math
import os
from pathlib import Path
import tempfile

from mhcgnomes import ParseError

from ._validation import normalize_pair_inputs, split_allele_inputs, validate_timeout
from .allele_formats import checkpoint_allele_key, parse_allele
from .artifacts import artifact_status, fetch, inference_source
from .hardware import GIB, PredictorCapabilities, plan_execution, resolve_precision
from .model_bundles import BUNDLES, SOURCES
from .optional_backend import run_python_sidecar
from .pred import Kind, MeasurementContext, PeptideResult, Prediction, peptide_results_dataframe
from .process_helpers import resolve_sidecar_python
from .unsupported_residue import UnsupportedResidueError
from .wrapper_base import NewModelPredictorMixin, scan_protein_windows


PREPIBIND_CHECKPOINTS = {
    "qualitative": "prepibind_qualitative_s100_f0.pt",
    "ms": "prepibind_ms_s128_f3.pt",
    "ic50_500": "prepibind_ic50_500_s128_f2.pt",
    "ic50_1000": "prepibind_ic50_1000_s42_f1.pt",
}


def run_checkpoint(
        status,
        pairs,
        checkpoint="",
        *,
        python=None,
        data_dir=None,
        timeout=600,
        device="cpu",
        batch_size=None,
        precision="fp32"):
    """Run one ordered batch with verified sources and no network or persistent token cache."""
    timeout = validate_timeout(timeout)
    name = status.name
    if status.status != "ready":
        raise ValueError(f"{status.detail} Include --runtime to install the inference source.")
    source = inference_source(name, data_dir)
    variable = name.upper() + "_PYTHON"
    interpreter = resolve_sidecar_python(python, variable)
    with tempfile.TemporaryDirectory(prefix=f"mhctools-{name}-") as tmp:
        work = Path(tmp)
        # Import only manifest files. Untracked modules and __pycache__ in the
        # shared cache must never become executable. Leave large weights in place.
        files = [(source / filename, work / filename, spec)
                 for filename, spec in SOURCES[name].assets.items()]
        if name == "mhcprime":
            # importlib.resources expects the packaged feature and ranking tables.
            files.extend((Path(status.path) / filename, work / "src/mhcprime" / filename, spec)
                         for filename, spec in BUNDLES[name].assets.items()
                         if Path(filename).parent == Path("data"))
        for src, target, spec in files:
            target.parent.mkdir(parents=True, exist_ok=True)
            digest = hashlib.sha256()
            with src.open("rb") as reader, target.open("wb") as writer:
                for chunk in iter(lambda: reader.read(1024 * 1024), b""):
                    digest.update(chunk)
                    writer.write(chunk)
            if digest.hexdigest() != spec["sha256"]:
                raise ValueError(f"Invalid SHA-256 for {src}. Run mhctools fetch {name} --runtime.")
        (work / "pairs.json").write_text(json.dumps(pairs))
        environment = dict(os.environ, TORCH_FORCE_WEIGHTS_ONLY_LOAD="1",
                           PYTHONDONTWRITEBYTECODE="1", MPLBACKEND="Agg")
        environment.pop("PYTHONPATH", None)
        environment.pop("TORCH_FORCE_NO_WEIGHTS_ONLY_LOAD", None)
        resolved_precision = resolve_precision(precision)
        sidecar_args = [name, status.path, checkpoint, str(device)]
        if batch_size is not None or resolved_precision != "fp32":
            sidecar_args.append("" if batch_size is None else str(batch_size))
        if resolved_precision != "fp32":
            sidecar_args.append(resolved_precision)
        try:
            run_python_sidecar(
                name, interpreter, Path(__file__).with_name("checkpoint_inference.py"),
                sidecar_args, cwd=work, timeout=timeout, environment=environment)
        except RuntimeError as error:
            if "has no pseudosequence" in str(error) or "has no research mapping" in str(error):
                raise ValueError(str(error).splitlines()[-1] + ". Check the allele against the released HLA table.") from error
            raise RuntimeError(
                f"{error}\nCheck {variable} or install the runtime with "
                f"`{interpreter} -m pip install 'mhctools[{name}]'`.") from error
        output = json.loads((work / "scores.json").read_text())
    if len(output) != len(pairs):
        raise ValueError(f"{name} returned {len(output)} scores for {len(pairs)} pairs")
    for score, rank in output:
        if not math.isfinite(score) or (name != "mhcprime" and not 0 <= score <= 1):
            raise ValueError(f"{name} returned an invalid score {score!r}")
        if (name == "mhcprime") != (rank is not None) or (rank is not None and not 0 <= rank <= 100):
            raise ValueError(f"{name} returned an invalid percentile rank {rank!r}")
    return output


class CheckpointPredictor(NewModelPredictorMixin):
    """Shared ordered-pair interface to the pinned CPU runtimes."""

    name: str
    mhc_class: str
    mhc_dependence = "single_allele"
    uses_flanking_sequences = False
    lengths: range
    semantics: str
    checkpoint = ""
    kind = Kind.pMHC_presentation

    @classmethod
    def capabilities(cls) -> PredictorCapabilities:
        """Return hardware backend preferences for this checkpoint predictor."""
        return PredictorCapabilities(
            supported_backends=("cpu",),
            host_ram_per_worker_bytes=2 * GIB,
        )

    @classmethod
    def class_kind_support(cls):
        return {cls.kind: {"mhc_dependence": "single_allele", "mhc_class": cls.mhc_class}}

    def __init__(
            self,
            alleles,
            *,
            data_dir=None,
            python=None,
            device="auto",
            batch_size="auto",
            precision=None):
        self.data_dir = data_dir
        self.python = python
        alleles = split_allele_inputs(alleles)
        if not alleles:
            raise ValueError(f"{self.name} requires at least one allele")
        self.alleles = list(dict.fromkeys(self.allele(allele)[0] for allele in alleles))
        resolved_precision = resolve_precision(precision)
        plan = plan_execution(
            self.capabilities(),
            device=device,
            batch_size=batch_size,
            predictor_name=type(self).__name__,
        )
        self.execution_plan = plan
        self.device = plan.device
        self.batch_size = plan.batch_size
        self.precision = resolved_precision

    @classmethod
    def fetch(cls, data_dir=None):
        """Install and verify the model's weights, companion files and inference source."""
        return fetch(cls.name, data_dir=data_dir, runtime=True)

    @classmethod
    def allele(cls, name):
        """Return the requested canonical identity and the model's native key."""
        try:
            parsed = parse_allele(name)
            return parsed.to_string(), checkpoint_allele_key(parsed, cls.name)
        except ParseError as error:
            raise ValueError(f"Unsupported {cls.name} allele {name!r}. {error}") from error

    def __str__(self):
        return f"{type(self).__name__}(alleles={self.alleles}, model={self.checkpoint or self.name})"

    @property
    def prediction_method_name(self):
        return self.name

    def _default_pred_kind(self):
        return self.kind

    def kind_support(self):
        return {self.kind: {"mhc_dependence": "single_allele", "mhc_class": self.mhc_class}}

    def predict_pairs(self, peptides, alleles=None):
        """Score explicit (peptide, allele) pairs or two aligned sequences, preserving duplicates."""
        peptide_list, allele_list = normalize_pair_inputs(peptides, alleles)
        requests = []
        identities = {}
        for peptide, allele in zip(peptide_list, allele_list, strict=True):
            if len(peptide) not in self.lengths:
                raise ValueError(f"{self.name} requires {self.lengths.start}–{self.lengths.stop - 1} "
                                 f"residues, got {len(peptide)} at pair {len(requests)}")
            bad = set(peptide) - set("ACDEFGHIKLMNPQRSTVWY")
            if bad:
                raise UnsupportedResidueError(peptides=peptide, residues=bad, predictor_name=self.name)
            if allele not in identities:
                identities[allele] = self.allele(allele)
            canonical, native = identities[allele]
            requests.append((peptide, canonical, native))
        if not requests:
            return []
        status = artifact_status(self.name, self.data_dir)
        keys = list(dict.fromkeys((p, native) for p, _, native in requests))
        scores = run_checkpoint(
            status,
            keys,
            self.checkpoint,
            python=self.python,
            data_dir=self.data_dir,
            device=self.device,
            batch_size=self.batch_size,
            precision=self.precision,
        )
        indexed = dict(zip(keys, scores, strict=True))
        context = MeasurementContext(estimate_type="ml_predicted", score_semantics=self.semantics)
        model = self.checkpoint or status.model_name
        version = f"{status.software_version}:{status.weights_sha256}:{model}"
        results = []
        for peptide, allele, native in requests:
            score, rank = indexed[peptide, native]
            prediction = Prediction(
                kind=self.kind, peptide=peptide, allele=allele, score=score, percentile_rank=rank,
                predictor_name=self.prediction_method_name, predictor_version=version, measurement_context=context,
                model_name=model, software_version=status.software_version,
                weights_version=status.weights_version, weights_sha256=status.weights_sha256)
            results.append(PeptideResult(preds=(prediction,)))
        return results

    def predict_pairs_dataframe(self, peptides, alleles=None, sample_name=""):
        """Return one row per explicit pair."""
        return peptide_results_dataframe(self.predict_pairs(peptides, alleles), sample_name)

    def predict(self, peptides):
        """Score each input peptide against every configured allele in one batch."""
        flat = self.predict_pairs((p, a) for p in self._normalize_peptides(peptides) for a in self.alleles)
        n = len(self.alleles)
        return [PeptideResult(preds=tuple(row.preds[0] for row in flat[i:i+n]))
                for i in range(0, len(flat), n)]

    def predict_proteins(self, sequence_dict, peptide_lengths=None):
        """Scan protein sequences and score all windows across configured alleles."""
        return scan_protein_windows(self, sequence_dict, peptide_lengths=peptide_lengths)

    def predict_proteins_dataframe(
            self, sequence_dict, peptide_lengths=None, sample_name=""):
        """``predict_proteins()`` flattened to a DataFrame."""
        return peptide_results_dataframe(
            self.predict_proteins(sequence_dict, peptide_lengths=peptide_lengths),
            sample_name,
        )


class MHCPrime(CheckpointPredictor):
    """Ntranos lab MHCPrime class I presentation model.

    Parameters
    ----------
    alleles : str or iterable of str
        Two-field HLA-A, B or C alleles.
    data_dir : path-like, optional
        Managed installation root.
    python : path-like, optional
        Interpreter overriding MHCPRIME_PYTHON.
    """

    name = "mhcprime"
    mhc_class = "I"
    lengths = range(8, 15)
    default_peptide_lengths = tuple(lengths)
    semantics = "MHCPrime raw MS score"

    @classmethod
    def capabilities(cls) -> PredictorCapabilities:
        return PredictorCapabilities(
            supported_backends=("cuda", "mps", "cpu"),
            min_vram_bytes=2 * GIB,
            host_ram_per_worker_bytes=2 * GIB,
            default_batch_size_by_backend=(("cuda", 1024), ("mps", 512), ("cpu", 256)),
        )


class HLAIIPred(CheckpointPredictor):
    """HLAIIPred class II presentation ensemble, averaged over both released models.

    Parameters
    ----------
    alleles : str or iterable of str
        Two-field DR beta chains or explicit HLA class II alpha/beta pairs.
    data_dir : path-like, optional
        Managed installation root.
    python : path-like, optional
        Interpreter overriding HLAIIPRED_PYTHON.
    device : str, default "auto"
        PyTorch device passed to the isolated runtime.
    batch_size : int or "auto", default "auto"
        Inference batch size (512 on CUDA, 256 on MPS, 128 on CPU).
    """

    name = "hlaiipred"
    mhc_class = "II"
    lengths = range(8, 31)
    default_peptide_lengths = (15,)
    semantics = "HLAIIPred mean sigmoid presentation score"

    @classmethod
    def capabilities(cls) -> PredictorCapabilities:
        return PredictorCapabilities(
            supported_backends=("cuda", "mps", "cpu"),
            min_vram_bytes=2 * GIB,
            host_ram_per_worker_bytes=2 * GIB,
            default_batch_size_by_backend=(("cuda", 512), ("mps", 256), ("cpu", 128)),
        )


class PREpiBind(CheckpointPredictor):
    """PREpiBind research checkpoint with on-demand ESMC encoding.

    Parameters
    ----------
    alleles : str or iterable of str
        Two-field DR beta chains or explicit HLA class II alpha/beta pairs.
    mode : {"qualitative", "ms", "ic50_500", "ic50_1000"}
        Select one released assay. IC50 models give classification scores only.
    data_dir : path-like, optional
        Managed installation root.
    python : path-like, optional
        Interpreter overriding PREPIBIND_PYTHON.
    device : str, default "auto"
        PyTorch device passed to the isolated runtime (CUDA or CPU).
    batch_size : int or "auto", default "auto"
        Inference batch size (256 on CUDA, 64 on CPU).
    """

    name = "prepibind"
    mhc_class = "II"
    kind = Kind.pMHC_affinity
    lengths = range(15, 16)
    default_peptide_lengths = (15,)

    @classmethod
    def capabilities(cls) -> PredictorCapabilities:
        return PredictorCapabilities(
            supported_backends=("cuda", "cpu"),
            min_vram_bytes=4 * GIB,
            host_ram_per_worker_bytes=4 * GIB,
            default_batch_size_by_backend=(("cuda", 256), ("cpu", 64)),
        )

    def __init__(
            self,
            alleles,
            mode="qualitative",
            *,
            data_dir=None,
            python=None,
            device="auto",
            batch_size="auto",
            precision=None):
        if mode not in PREPIBIND_CHECKPOINTS:
            raise ValueError(f"Choose a PREpiBind mode from {sorted(PREPIBIND_CHECKPOINTS)}")
        self.mode = mode
        self.checkpoint = PREPIBIND_CHECKPOINTS[mode]
        self.kind = Kind.pMHC_presentation if mode == "ms" else Kind.pMHC_affinity
        self.semantics = f"PREpiBind {mode} sigmoid score"
        super().__init__(
            alleles,
            data_dir=data_dir,
            python=python,
            device=device,
            batch_size=batch_size,
            precision=precision,
        )

    @property
    def prediction_method_name(self):
        if self.mode == "qualitative":
            return self.name
        return f"{self.name}-{self.mode.replace('_', '-')}"


def prepibind_ms(
        alleles, *, data_dir=None, python=None, device="auto", batch_size="auto", precision=None):
    return PREpiBind(
        alleles, mode="ms", data_dir=data_dir, python=python,
        device=device, batch_size=batch_size, precision=precision,
    )


def prepibind_ic50_500(
        alleles, *, data_dir=None, python=None, device="auto", batch_size="auto", precision=None):
    return PREpiBind(
        alleles, mode="ic50_500", data_dir=data_dir, python=python,
        device=device, batch_size=batch_size, precision=precision,
    )


def prepibind_ic50_1000(
        alleles, *, data_dir=None, python=None, device="auto", batch_size="auto", precision=None):
    return PREpiBind(
        alleles, mode="ic50_1000", data_dir=data_dir, python=python,
        device=device, batch_size=batch_size, precision=precision,
    )
