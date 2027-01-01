# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#       http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

"""Wrappers for MHCflurry class I presentation and binding affinity predictors."""

from __future__ import annotations

from collections import defaultdict
from collections.abc import Iterable, Sequence
from copy import copy
from dataclasses import replace
import hashlib
import json
import logging
import math
from numbers import Integral, Real
import os
from pathlib import Path
import threading

from mhcgnomes import Allele, ParseError

from .allele_normalization import (
    AlleleIdentityError, allele_identity_provenance, parse_allele,
)

from ._validation import (
    deduplicate_batch,
    normalize_flanks,
    normalize_pair_inputs,
    require_items,
    scan_lengths,
    sequence_list,
    validate_flank_length,
)
from .base_predictor import (
    BasePredictor,
    DEFAULT_CLASS_I_PEPTIDE_LENGTHS,
    _check_flank_inputs,
    _normalize_sequence_dict,
    _peptide_contexts,
)
from .binding_prediction import BindingPrediction
from .binding_prediction_collection import BindingPredictionCollection
from .memory import register_model_cache
from .optional_backend import ModelIdentity, sha256_file
from .peptide_input import CANONICAL_AMINO_ACIDS
from .pred import Kind, PeptideResult, Prediction, peptide_results_dataframe
from .unsupported_allele import UnsupportedAllele
from .unsupported_residue import UnsupportedResidueError
from .wrapper_base import AlleleFreePredictor

logger = logging.getLogger(__name__)

# Loaded model and inferred provenance, keyed by (kind, resolved models path).
_CACHE_LOCK = threading.Lock()
_model_cache = {}


def _clear_model_cache() -> int:
    with _CACHE_LOCK:
        count = len(_model_cache)
        _model_cache.clear()
        return count


register_model_cache("mhcflurry", _clear_model_cache)
_PERCENT_RANK_SUPPORT_UNKNOWN = object()
_LOG_MAX_IC50 = math.log(50000.0)


def _resolve_supported_alleles(
        self,
        alleles: Iterable[str],
        valid_alleles: Sequence[str] | set[str] | None = None,
        keep_unparseable: bool = False) -> list[str]:
    """Keep canonical requests separate from MHCflurry's actual model keys.

    Exact supported spellings win. Otherwise require one equivalent identity,
    or the model's explicit two-field projection of a higher-resolution allele.
    Expression annotations remain part of both identities. Ambiguous groups
    cannot enter through an exact catalog match.
    """
    requests = list(alleles)
    require_items(requests, str, "MHC alleles")
    supported = set(valid_alleles or ())
    identity_keys = None
    resolved = {}
    for raw_name in requests:
        name = raw_name.strip()
        try:
            identity = parse_allele(name)
        except ParseError as error:
            if name not in supported:
                raise UnsupportedAllele("Unsupported MHCflurry allele: %s" % name) from error
            canonical = name
            identity = None
        else:
            if not isinstance(identity, Allele) or not identity.is_class1:
                raise UnsupportedAllele("Unsupported MHCflurry allele: %s" % name)
            canonical = identity.to_string()
        if name in supported:
            key = name
        else:
            if identity_keys is None:
                identity_keys = {}
                for candidate in sorted(supported):
                    try:
                        parsed = parse_allele(candidate)
                    except (ParseError, AlleleIdentityError):
                        continue
                    identity_keys.setdefault(parsed.to_string(), []).append(candidate)
            matches = identity_keys.get(canonical, [])
            if not matches and identity is not None and len(identity.allele_fields) > 2:
                matches = identity_keys.get(identity.restrict_allele_fields(2).to_string(), [])
            if len(matches) > 1:
                raise UnsupportedAllele(
                    "Ambiguous MHCflurry allele %s matches supported keys: %s"
                    % (name, ", ".join(matches)))
            if not matches:
                raise UnsupportedAllele("Unsupported MHCflurry allele: %s" % name)
            key = matches[0]
        resolved.setdefault(canonical, key)
    self._allele_model_names = resolved
    return list(resolved)


def _allele_provenance(self):
    """Return lossless requests and effective model keys for prediction caches."""
    return dict(**allele_identity_provenance(),
                model_alleles=dict(self._allele_model_names),
                predictor_version=self.predictor_version)


def _normalize_models_path(models_path):
    """Normalize a models directory path for cache-key deduplication.

    Different strings pointing at the same directory (relative vs.
    absolute, with ``~``, via a symlink) should share a single cache
    entry. ``None`` stays ``None`` — mhcflurry resolves that to the
    package-default path internally, and we treat it as its own key.
    """
    if models_path is None:
        return None
    return os.path.realpath(os.path.expanduser(models_path))


def mhcflurry_composite_version(models_path=None):
    """Identify an official MHCflurry model bundle and its Python package.

    Parameters
    ----------
    models_path : str or path-like, optional
        Directory actually loaded. If absent, use the configured default
        presentation directory, including environment overrides. Official
        presentation and affinity bundle paths share the release identity.

    Returns
    -------
    str
        Package and release identity, such as ``2.2.1+release-2.2.0``.
        This identifies the configured official release, not a content hash
        or verification that its files have never been modified.

    Raises
    ------
    RuntimeError
        If the package/release is unknown or the selected path is custom.
        Custom and injected models need caller-supplied provenance; labeling
        them with the active default release would describe different weights.
    """
    software, release = mhcflurry_model_versions(models_path)
    return "%s+release-%s" % (software, release)


def mhcflurry_model_versions(models_path=None):
    """Identify an official MHCflurry bundle and its installed package.

    Parameters
    ----------
    models_path : str or path-like, optional
        Selected model directory. Defaults to the configured presentation bundle.

    Returns
    -------
    tuple of str
        Software version and model release, in that order.

    Raises
    ------
    RuntimeError
        If the version is unknown or the selected path is custom.
    """
    try:
        import mhcflurry
        from mhcflurry import downloads
    except ImportError as error:
        raise RuntimeError(
            "mhcflurry is not installed; supply predictor_version explicitly."
        ) from error
    package_version = getattr(mhcflurry, "__version__", None)
    if not package_version:
        raise RuntimeError("mhcflurry exposes no __version__; supply predictor_version explicitly.")
    try:
        release = downloads.get_current_release()
    except Exception as error:
        raise RuntimeError(
            "Could not read mhcflurry's current model release; "
            "supply predictor_version explicitly."
        ) from error
    if not release:
        raise RuntimeError(
            "mhcflurry has no active model release. Run mhcflurry-downloads fetch "
            "or supply predictor_version explicitly for custom models.")
    presentation_path = downloads.get_path(
        "models_class1_presentation", "models", test_exists=False)
    official_paths = {
        _normalize_models_path(presentation_path),
        _normalize_models_path(os.path.join(presentation_path, "affinity_predictor")),
        _normalize_models_path(downloads.get_path(
            "models_class1_pan", "models.combined", test_exists=False)),
    }
    selected_path = (
        downloads.get_default_class1_presentation_models_dir(test_exists=False)
        if models_path is None else models_path)
    if _normalize_models_path(selected_path) not in official_paths:
        raise RuntimeError(
            "Cannot infer provenance for custom MHCflurry models at %r; "
            "supply predictor_version explicitly." % str(selected_path))
    return str(package_version), str(release)


def mhcflurry_weights_sha256(models_path):
    """Fingerprint a local MHCflurry weight bundle independently of its location.

    Parameters
    ----------
    models_path : str or path-like
        Loaded affinity or presentation directory.

    Returns
    -------
    str
        SHA-256 of a compact JSON list of sorted relative file names and
        SHA-256 pairs for weight archives and regression coefficients.
        Empty if no recognized weights are present.
    """
    root = Path(models_path)
    files = sorted(
        (path.relative_to(root).as_posix(), sha256_file(path))
        for path in root.rglob("weights*")
        if path.is_file() and (path.suffix == ".npz" or path.name == "weights.csv"))
    if not files:
        return ""
    return hashlib.sha256(json.dumps(files, separators=(",", ":")).encode()).hexdigest()


def _load_predictor(model_kind, predictor, models_path, predictor_version):
    """Keep loaded weights and the provenance captured at load time together."""
    if predictor_version is not None and (
            not isinstance(predictor_version, str) or not predictor_version.strip()):
        raise ValueError("predictor_version must be a non-empty string or None")
    name = "mhcflurry-" + model_kind
    if predictor is not None:
        return predictor, predictor_version, ModelIdentity(model_name=name)

    import mhcflurry
    from mhcflurry import Class1AffinityPredictor, Class1PresentationPredictor, downloads
    if model_kind == "presentation":
        loader = Class1PresentationPredictor.load
        default_path = downloads.get_default_class1_presentation_models_dir
    else:
        loader = Class1AffinityPredictor.load
        default_path = downloads.get_default_class1_models_dir
    if models_path is None:
        try:
            models_path = default_path()
        except RuntimeError as missing_affinity:
            if model_kind != "affinity":
                raise
            # Match Class1AffinityPredictor.load(): when the standalone bundle
            # is absent, use the presentation bundle's actual affinity model.
            # Its captured provenance follows that object, including overrides.
            try:
                presentation, version, identity = _load_predictor(
                    "presentation", None, None, predictor_version)
            except RuntimeError:
                raise missing_affinity from None
            return presentation.affinity_predictor, version, identity
    path = _normalize_models_path(models_path)
    cache_key = (model_kind, path)
    with _CACHE_LOCK:
        cached = _model_cache.get(cache_key)
    if cached is None:
        try:
            software, release = mhcflurry_model_versions(path)
            inferred_version = "%s+release-%s" % (software, release)
        except RuntimeError:
            # Custom/default-overridden weights remain usable but unversioned.
            # A cache consumer must require the caller to identify those weights.
            inferred_version = None
            software = getattr(mhcflurry, "__version__", "") or ""
            release = ""
        logger.info("Loading MHCflurry %s models from %s", model_kind, path)
        identity = ModelIdentity(
            software_version=software,
            model_name=name,
            weights_version=release,
            weights_sha256=mhcflurry_weights_sha256(path))
        entry = (loader(path), inferred_version, identity)
        with _CACHE_LOCK:
            cached = _model_cache.setdefault(cache_key, entry)
    loaded, inferred_version, identity = cached
    return loaded, predictor_version if predictor_version is not None else inferred_version, identity


def _affinity_percent_rank_calibrated_allele(affinity_predictor, allele):
    """Return the allele whose affinity percentile calibration can be used."""
    helper = getattr(
        affinity_predictor, "percent_rank_calibrated_allele", None)
    if callable(helper):
        return helper(allele)

    transforms = getattr(
        affinity_predictor, "allele_to_percent_rank_transform", None)
    if transforms is None:
        return _PERCENT_RANK_SUPPORT_UNKNOWN

    canonicalize = getattr(
        affinity_predictor, "canonicalize_allele_name", None)
    normalized_allele = (
        canonicalize(allele) if callable(canonicalize) else allele)
    if normalized_allele in transforms:
        return normalized_allele

    allele_to_sequence = getattr(affinity_predictor, "allele_to_sequence", None)
    if (
            not allele_to_sequence
            or normalized_allele not in allele_to_sequence):
        return None

    sequence = allele_to_sequence[normalized_allele]
    for other_allele in sorted(allele_to_sequence):
        if (
                allele_to_sequence[other_allele] == sequence
                and other_allele in transforms):
            return other_allele
    return None


def _check_affinity_percent_rank_support(affinity_predictor, alleles):
    """Raise if requested alleles cannot get affinity percentile ranks."""
    missing_alleles = []
    for allele in alleles:
        calibrated = _affinity_percent_rank_calibrated_allele(
            affinity_predictor, allele)
        if calibrated is _PERCENT_RANK_SUPPORT_UNKNOWN:
            return
        if calibrated is None:
            missing_alleles.append(allele)
    if missing_alleles:
        raise ValueError(
            "MHCflurry affinity percentile ranks are unavailable for "
            "allele(s): %s. Raw affinity prediction may still be supported. "
            "Pass include_affinity_percentile_ranks=False to omit affinity "
            "percentile ranks, or calibrate MHCflurry percentile ranks for "
            "these alleles."
            % ", ".join(sorted(missing_alleles)))


def translate_mhcflurry_residue_error(
        error: Exception,
        peptides: Sequence[str],
) -> UnsupportedResidueError | None:
    """Translate a native MHCflurry nonstandard-residue rejection.

    Returns an :class:`~mhctools.UnsupportedResidueError` when ``error`` is a
    native MHCflurry nonstandard-amino-acid ``ValueError`` (or passes through
    an already-typed ``UnsupportedResidueError`` unchanged). Returns ``None``
    for all other ``ValueError`` exceptions (length, allele, configuration, or
    malformed-output errors) so callers can re-raise them unmodified.
    """
    if isinstance(error, UnsupportedResidueError):
        return error
    if not isinstance(error, ValueError):
        return None
    message = str(error)
    if "peptides have nonstandard amino acids" not in message.lower():
        return None

    offending_peptides = []
    offending_indices = []
    offending_residues = set()
    seen_peptides = set()
    for index, peptide in enumerate(peptides):
        invalid = [ch for ch in peptide if ch.upper() not in CANONICAL_AMINO_ACIDS]
        if invalid:
            offending_indices.append(index)
            if peptide not in seen_peptides:
                seen_peptides.add(peptide)
                offending_peptides.append(peptide)
            offending_residues.update(invalid)

    if not offending_peptides:
        for index, peptide in enumerate(peptides):
            if peptide and (f"'{peptide}'" in message or f'"{peptide}"' in message):
                offending_indices.append(index)
                if peptide not in seen_peptides:
                    seen_peptides.add(peptide)
                    offending_peptides.append(peptide)

    return UnsupportedResidueError(
        message,
        peptides=offending_peptides,
        residues=offending_residues,
        input_indices=offending_indices,
        field="peptide",
        predictor_name="mhcflurry",
    )


def matches_model_allele(reported, expected):
    """Compare backend spellings without reducing the requested resolution."""
    if not isinstance(reported, str):
        return False
    if reported == expected:
        return True
    try:
        return parse_allele(reported).to_string() == parse_allele(expected).to_string()
    except (ParseError, AlleleIdentityError):
        return False


def mhcflurry_measurement(value, field, peptide, allele, *, upper=None) -> float:
    """Check a positive IC50 or a bounded score before converting a model row."""
    if type(value) is float or (isinstance(value, Real) and not isinstance(value, bool)):
        number = float(value)
        in_range = number > 0 if upper is None else 0 <= number <= upper
        if in_range and math.isfinite(number):
            return number
    domain = "positive finite nM" if upper is None else f"a finite number in [0, {upper}]"
    raise ValueError(
        f"MHCflurry returned invalid {field} {value!r} for peptide {peptide!r}, "
        f"allele {allele!r}. Expected {domain}")


def affinity_rows(predictor, peptides, model_names, include_ranks, *, shared=None):
    """Yield validated allele-major rows, preserving repeated input occurrences.

    Standalone affinity predictions have no occurrence index. Check each
    returned pair against its input before attaching the requested identity.
    Native presentation samples also identify the original input and sample.
    """
    if shared is None:
        try:
            frame = predictor.predict_to_dataframe(
                peptides=peptides * len(model_names),
                alleles=[key for key in model_names.values() for _ in peptides],
                include_percentile_ranks=include_ranks,
            )
        except ValueError as error:
            translated = translate_mhcflurry_residue_error(error, peptides)
            if translated is None or translated is error:
                raise
            raise translated from error
    else:
        frame = shared

    expected = len(peptides) * len(model_names)
    if len(frame) != expected:
        raise ValueError(
            f"MHCflurry returned {len(frame)} affinity rows, expected {expected}")
    rows = frame.itertuples(index=False)
    for allele, model in model_names.items():
        for index, peptide in enumerate(peptides):
            row = next(rows)
            reported = getattr(row, "best_allele" if shared is not None else "allele", None)
            if (getattr(row, "peptide", None) != peptide
                    or not matches_model_allele(reported, model)
                    or (shared is not None and (
                        row.sample_name != allele or row.peptide_num != index))):
                raise ValueError(
                    f"MHCflurry returned a misaligned affinity for peptide index "
                    f"{index} ({peptide!r}), allele {allele!r}, model {model!r}. "
                    f"Received {getattr(row, 'peptide', None)!r}, {reported!r}")
            value = getattr(row, "affinity" if shared is not None else "prediction", None)
            value = mhcflurry_measurement(value, "affinity", peptide, allele)
            rank = None
            if include_ranks:
                column = "affinity_percentile" if shared is not None else "prediction_percentile"
                rank = getattr(row, column, None)
                if rank is not None:
                    rank = mhcflurry_measurement(rank, column, peptide, allele, upper=100)

            # MHCflurry saturates its normalized target outside 1–50,000 nM.
            # Keep the actual positive measurement in both APIs.
            score = max(0.0, min(1.0, 1.0 - math.log(value) / _LOG_MAX_IC50))
            yield index, allele, value, rank, score


def binding_predictions(predictor, peptides, model_names, include_ranks):
    """Convert the same validated rows for both legacy MHCflurry wrappers."""
    sequences = sequence_list(peptides)
    return BindingPredictionCollection(
        BindingPrediction(
            allele=allele, peptide=sequences[index], affinity=value,
            score=score, percentile_rank=rank, prediction_method_name="mhcflurry",
        )
        for index, allele, value, rank, score in affinity_rows(
            predictor, sequences, model_names, include_ranks)
    )


class MHCflurry(BasePredictor):
    """
    MHCflurry predictor using the modern Class1PresentationPredictor API.

    Produces per-allele ``pMHC_affinity`` predictions. For presentation,
    ``presentation_allele_mode`` controls whether mhctools treats the allele
    set as one class-I haplotype or as a panel of independent one-allele
    samples. It also surfaces MHCflurry's ``antigen_processing`` (cleavage)
    score — computed by the presentation model from the peptide + flanks and
    allele-independent — as one allele-less prediction per peptide. The legacy
    ``predict_peptides`` method returns BindingPrediction objects based on
    affinity values for backward compat.

    See https://github.com/openvax/mhcflurry
    """
    uses_flanking_sequences = True
    flank_length = 15
    max_haplotype_alleles = 6
    presentation_allele_modes = frozenset((
        "auto",
        "haplotype",
        "per_allele",
    ))
    # Preserve the loaded model's keys instead of legacy two-field spelling.
    _allele_model_names: dict[str, str]
    _check_hla_alleles = _resolve_supported_alleles
    allele_provenance = _allele_provenance

    @classmethod
    def class_kind_support(cls):
        return {
            Kind.pMHC_affinity: {
                "mhc_dependence": "single_allele",
                "mhc_class": "I",
            },
            Kind.pMHC_presentation: {
                "mhc_dependence": "haplotype",
                "mhc_class": "I",
            },
            Kind.antigen_processing: {
                "mhc_dependence": "none",
                "mhc_class": "I",
            },
        }

    @classmethod
    def fetch(cls, version=None):
        """Fetch MHCflurry presentation models using its native manager."""
        from .artifacts import fetch
        return fetch("mhcflurry", version=version)

    def __init__(
            self,
            alleles,
            default_peptide_lengths=DEFAULT_CLASS_I_PEPTIDE_LENGTHS,
            predictor=None,
            models_path=None,
            include_affinity_percentile_ranks=True,
            presentation_allele_mode="auto",
            predictor_version=None):
        """
        Parameters
        -----------
        alleles : list of str

        default_peptide_lengths : list of int

        predictor : mhcflurry.Class1PresentationPredictor (optional)
            MHCflurry presentation predictor to use

        models_path : string
            Models dir to use if predictor argument is None

        predictor_version : str, optional
            Explicit model provenance, required to cache custom or injected
            weights. Official default models infer package plus model release
            at load time. Custom/injected weights otherwise remain unversioned.

        include_affinity_percentile_ranks : bool
            Whether to request affinity percentile ranks. Enabled by default.
            If enabled, requested alleles must have MHCflurry affinity
            percentile-rank calibration, either directly or through an allele
            with the same pseudosequence.

        presentation_allele_mode : {"auto", "haplotype", "per_allele"}
            How to interpret the requested alleles for presentation scoring.
            ``"haplotype"`` treats the alleles as one sample genotype and
            emits one presentation prediction per peptide. ``"per_allele"``
            treats each allele as a separate one-allele synthetic sample and
            emits one presentation prediction per peptide/allele pair.
            ``"auto"`` uses haplotype mode for up to six alleles and
            per-allele mode for larger allele panels.
        """
        self.predictor, self.predictor_version, self.model_identity = _load_predictor(
            "presentation", predictor, models_path, predictor_version)
        BasePredictor.__init__(
            self,
            alleles=alleles,
            valid_alleles=self.predictor.supported_alleles,
            default_peptide_lengths=default_peptide_lengths,
            min_peptide_length=8,
            max_peptide_length=15)

        self.include_affinity_percentile_ranks = \
            include_affinity_percentile_ranks
        self.presentation_allele_mode = self._resolve_presentation_allele_mode(
            presentation_allele_mode)

        if self.include_affinity_percentile_ranks:
            _check_affinity_percent_rank_support(
                self.predictor.affinity_predictor, list(self._allele_model_names.values()))

    def _resolve_presentation_allele_mode(self, presentation_allele_mode):
        if presentation_allele_mode not in self.presentation_allele_modes:
            raise ValueError(
                "presentation_allele_mode must be one of %s, got %r" % (
                    sorted(self.presentation_allele_modes),
                    presentation_allele_mode))
        if presentation_allele_mode == "auto":
            if len(self.alleles) <= self.max_haplotype_alleles:
                return "haplotype"
            return "per_allele"
        if (
                presentation_allele_mode == "haplotype" and
                len(self.alleles) > self.max_haplotype_alleles):
            raise ValueError(
                "MHCflurry presentation haplotype mode accepts at most %d "
                "alleles, got %d. Use presentation_allele_mode='per_allele' "
                "for allele panels." % (
                    self.max_haplotype_alleles,
                    len(self.alleles)))
        return presentation_allele_mode

    def protein_input_flank_lengths(self):
        """Return the processing model's input limits for protein scans."""
        return self.protein_flank_lengths()

    def protein_flank_lengths(self):
        """Return the loaded processing model's protein-scan window limits.

        Returns
        -------
        tuple of int
            N- and C-terminal limits read from the processing model's declared
            sequence lengths. A model without that declaration uses the base
            predictor's configured window. Observed boundary-shortened flank
            strings never determine these limits.
        """
        processing_predictor = getattr(
            self.predictor, "processing_predictor_with_flanks", None)
        sequence_lengths = getattr(
            processing_predictor, "sequence_lengths", None)
        if sequence_lengths:
            return (
                int(sequence_lengths.get("n_flank", self.flank_length)),
                int(sequence_lengths.get("c_flank", self.flank_length)),
            )
        return super().protein_flank_lengths()

    def predict_peptides(self, peptides):
        """
        Predict MHC binding affinity and presentation for peptides.

        Returns a BindingPredictionCollection (legacy API) using affinity
        values for backward compatibility.
        """
        return binding_predictions(
            self.predictor.affinity_predictor, peptides, self._allele_model_names,
            self.include_affinity_percentile_ranks)

    def predict(self, peptides, n_flanks=None, c_flanks=None):
        """
        Predict for a list of peptide sequences.

        Returns a list of PeptideResult, each containing one pMHC_affinity
        Prediction per allele. Presentation predictions are haplotype-level
        when ``presentation_allele_mode`` is ``"haplotype"`` and per-allele
        when it is ``"per_allele"``.

        Native MHCflurry evaluates the union of all sample alleles once.
        Each single-allele sample supplies its own affinity. In haplotype
        mode a joint sample supplies MHCflurry's winner and presentation.
        """
        from mhcflurry import Class1AffinityPredictor, Class1PresentationPredictor

        from .pred import PeptideResult

        peptide_list, n_flank_list, c_flank_list = _check_flank_inputs(
            peptides, n_flanks, c_flanks)
        if n_flank_list is not None or c_flank_list is not None:
            if n_flank_list is None:
                n_flank_list = [""] * len(peptide_list)
            if c_flank_list is None:
                c_flank_list = [""] * len(peptide_list)
        allele_list = list(self.alleles)

        affinity_predictor = self.predictor.affinity_predictor
        # Custom predictors (including subclasses) can implement independent
        # scores or omit affinities from their presentation results.
        share_affinities = (
            type(self.predictor) is Class1PresentationPredictor
            and type(affinity_predictor) is Class1AffinityPredictor
            and callable(getattr(affinity_predictor, "predict_cartesian_pan_allele", None))
        )
        haplotype = self.presentation_allele_mode == "haplotype"
        genotype = list(dict.fromkeys(self._allele_model_names.values()))
        samples = {a: [self._allele_model_names[a]] for a in allele_list}
        # One allele already supplies both outputs. For multiple alleles
        # retain the native genotype order, including its tie breaking.
        joint_sample = "sample1" if share_affinities and haplotype and len(allele_list) > 1 else None
        if joint_sample is not None:
            samples[joint_sample] = genotype

        kwargs = {
            "peptides": peptide_list,
            "alleles": genotype if haplotype and not share_affinities else samples,
            "include_affinity_percentile": (
                share_affinities and self.include_affinity_percentile_ranks),
            "verbose": 0,
        }
        if n_flank_list is not None:
            kwargs["n_flanks"] = n_flank_list
            kwargs["c_flanks"] = c_flank_list
        try:
            pres_df = self.predictor.predict(**kwargs)
        except ValueError as error:
            translated = translate_mhcflurry_residue_error(error, peptide_list)
            if translated is not None:
                if translated is error:
                    raise
                raise translated from error
            raise

        shared = None
        if joint_sample is not None:
            joint = pres_df.sample_name == joint_sample
            shared = pres_df.loc[~joint]
            pres_df = pres_df.loc[joint]
        elif share_affinities:
            shared = pres_df

        expected_presentation_rows = len(peptide_list)
        if not haplotype:
            expected_presentation_rows *= len(allele_list)
        if len(pres_df) != expected_presentation_rows:
            raise ValueError(
                "MHCflurry returned %d presentation row(s) for %d "
                "expected peptide/context row(s)" % (
                    len(pres_df),
                    expected_presentation_rows))

        # A presentation row can move only if it still identifies the
        # requested peptide occurrence and sample. Enforce one row per
        # expected key, then emit in request order, including tied scores.
        presentations = [{} for _ in peptide_list]
        processing = [None] * len(peptide_list)
        by_model = {}
        for name, model in self._allele_model_names.items():
            by_model.setdefault(model, name)
        for row in pres_df.itertuples(index=False):
            index = getattr(row, "peptide_num", None)
            if (not isinstance(index, Integral) or isinstance(index, bool)
                    or not 0 <= index < len(peptide_list)):
                raise ValueError(f"MHCflurry returned invalid peptide_num {index!r}")
            if getattr(row, "peptide", None) != peptide_list[index]:
                raise ValueError(f"MHCflurry returned the wrong peptide at index {index}")
            if n_flank_list is not None and c_flank_list is not None:
                for column, flanks in (("n_flank", n_flank_list), ("c_flank", c_flank_list)):
                    if getattr(row, column, flanks[index]) != flanks[index]:
                        raise ValueError(
                            f"MHCflurry returned the wrong {column} for peptide index {index}")

            reported = getattr(row, "best_allele", getattr(row, "allele", ""))
            if haplotype:
                allele = by_model.get(reported, "")
                if reported and not allele:
                    allele = next((a for key, a in by_model.items()
                                   if matches_model_allele(reported, key)), "")
                    if not allele:
                        raise ValueError(
                            f"MHCflurry returned an unrequested model allele: {reported}")
                sample = ""
            else:
                sample = allele = getattr(row, "sample_name", reported)
                if sample not in self._allele_model_names:
                    raise ValueError(f"MHCflurry returned an unexpected sample {sample!r}")
                if reported and reported != sample and not matches_model_allele(
                        reported, self._allele_model_names[sample]):
                    raise ValueError(
                        f"MHCflurry returned allele {reported!r} for sample {sample!r}")

            bucket = presentations[index]
            if sample in bucket:
                raise ValueError(
                    f"MHCflurry returned duplicate presentation row for "
                    f"peptide index {index} and allele {allele!r}")
            peptide = peptide_list[index]
            presentation = mhcflurry_measurement(
                getattr(row, "presentation_score", None), "presentation_score",
                peptide, allele, upper=1)
            percentile = getattr(row, "presentation_percentile", None)
            if percentile is not None:
                percentile = mhcflurry_measurement(
                    percentile, "presentation_percentile", peptide, allele, upper=100)
            score = getattr(row, "processing_score", None)
            if score is not None:
                score = mhcflurry_measurement(score, "processing_score", peptide, allele, upper=1)
            if bucket and processing[index] != score:
                raise ValueError(
                    f"MHCflurry returned conflicting processing scores for peptide index {index}")
            processing[index] = score
            bucket[sample] = (presentation, percentile, allele)

        identity = self.model_identity.identity_fields()
        groups = [list() for _ in peptide_list]
        for row_index, allele, affinity_nM, affinity_pct, aff_score in affinity_rows(
                affinity_predictor, peptide_list, self._allele_model_names,
                self.include_affinity_percentile_ranks, shared=shared):
            pep = peptide_list[row_index]

            n_flank = (
                n_flank_list[row_index] if n_flank_list is not None else "")
            c_flank = (
                c_flank_list[row_index] if c_flank_list is not None else "")

            groups[row_index].append(Prediction(
                kind=Kind.pMHC_affinity,
                score=aff_score,
                peptide=pep,
                allele=allele,
                n_flank=n_flank,
                c_flank=c_flank,
                value=affinity_nM,
                percentile_rank=affinity_pct,
                predictor_name="mhcflurry",
                predictor_version=self.predictor_version,
                **identity,
            ))

        for row_index, pep in enumerate(peptide_list):
            n_flank = (
                n_flank_list[row_index] if n_flank_list is not None else "")
            c_flank = (
                c_flank_list[row_index] if c_flank_list is not None else "")
            for sample in (("",) if haplotype else allele_list):
                pres_score, pres_pct, presentation_allele = presentations[row_index][sample]
                groups[row_index].append(Prediction(
                    kind=Kind.pMHC_presentation,
                    score=pres_score,
                    peptide=pep,
                    allele=presentation_allele or "",
                    n_flank=n_flank,
                    c_flank=c_flank,
                    percentile_rank=pres_pct,
                    predictor_name="mhcflurry",
                    predictor_version=self.predictor_version,
                    **identity,
                ))

            # Surface MHCflurry's antigen-processing (cleavage) score, which
            # its presentation predictor already computes from the peptide +
            # flanks. Allele-independent, so emit once per peptide, allele-less.
            processing_score = processing[row_index]
            if processing_score is not None:
                groups[row_index].append(Prediction(
                    kind=Kind.antigen_processing,
                    score=processing_score,
                    peptide=pep,
                    allele="",
                    n_flank=n_flank,
                    c_flank=c_flank,
                    predictor_name="mhcflurry",
                    predictor_version=self.predictor_version,
                    **identity,
                ))

        return [PeptideResult(preds=tuple(preds)) for preds in groups]

    def for_genotype(self, alleles):
        """Restrict presentation to an ordered subset of the configured alleles.

        Parameters
        ----------
        alleles : iterable of str
            Canonical requested allele names in tie-breaking order.

        Returns
        -------
        MHCflurry
            A view sharing the loaded predictor, version, and calibration.
        """
        selected = list(dict.fromkeys(alleles))
        if not selected:
            raise ValueError("A genotype must contain at least one allele")
        for allele in selected:
            if allele not in self._allele_model_names:
                raise ValueError(f"MHCflurry was not configured for allele {allele!r}")
        view = copy(self)
        view.alleles = selected
        view._allele_model_names = {
            allele: self._allele_model_names[allele] for allele in selected}
        return view

    def predict_pairs(self, peptides, alleles=None, n_flanks=None, c_flanks=None):
        """Predict affinity, single-allele presentation, and processing for explicit pairs."""
        peptide_list, raw_alleles = normalize_pair_inputs(peptides, alleles)
        nf = normalize_flanks(n_flanks, len(peptide_list), name="n_flanks")
        cf = normalize_flanks(c_flanks, len(peptide_list), name="c_flanks")
        if not peptide_list:
            return []

        probe = copy(self)
        _resolve_supported_alleles(
            probe, list(dict.fromkeys(raw_alleles)), self.predictor.supported_alleles)
        if self.include_affinity_percentile_ranks:
            _check_affinity_percent_rank_support(
                self.predictor.affinity_predictor,
                list(probe._allele_model_names.values()),
            )
        raw_to_canonical = {}
        for raw in dict.fromkeys(raw_alleles):
            try:
                raw_to_canonical[raw] = parse_allele(raw).to_string()
            except ParseError:
                raw_to_canonical[raw] = raw
        canonical_alleles = [raw_to_canonical[raw] for raw in raw_alleles]

        by_allele: dict[str, list[int]] = defaultdict(list)
        for index, allele in enumerate(canonical_alleles):
            by_allele[allele].append(index)

        results: list[PeptideResult | None] = [None] * len(peptide_list)
        for allele, indices in by_allele.items():
            view = copy(self)
            view.alleles = [allele]
            view._allele_model_names = {allele: probe._allele_model_names[allele]}
            view.presentation_allele_mode = "per_allele"
            ctx_keys = [
                (
                    peptide_list[i],
                    nf[i] if nf is not None else None,
                    cf[i] if cf is not None else None,
                )
                for i in indices
            ]
            allele_results = deduplicate_batch(
                ctx_keys,
                lambda unique_ctxs, _v=view: _v.predict(
                    [c[0] for c in unique_ctxs],
                    n_flanks=[c[1] for c in unique_ctxs] if nf is not None else None,
                    c_flanks=[c[2] for c in unique_ctxs] if cf is not None else None,
                ),
            )
            for idx, res in zip(indices, allele_results, strict=True):
                results[idx] = res
        return [res for res in results if res is not None]

    def predict_pairs_dataframe(
            self,
            peptides,
            alleles=None,
            sample_name="",
            n_flanks=None,
            c_flanks=None):
        """``predict_pairs()`` flattened to a DataFrame."""
        return peptide_results_dataframe(
            self.predict_pairs(
                peptides, alleles, n_flanks=n_flanks, c_flanks=c_flanks),
            sample_name,
        )

    def predict_with_flanks(self, peptides, n_flanks, c_flanks):
        return self.predict(
            peptides,
            n_flanks=n_flanks,
            c_flanks=c_flanks)

    def _default_pred_kind(self):
        return Kind.pMHC_affinity

    def kind_support(self):
        presentation_dependence = (
            "haplotype"
            if self.presentation_allele_mode == "haplotype"
            else "single_allele")
        return {
            Kind.pMHC_affinity: {
                "mhc_dependence": "single_allele",
                "mhc_class": "I",
            },
            Kind.pMHC_presentation: {
                "mhc_dependence": presentation_dependence,
                "mhc_class": "I",
            },
            Kind.antigen_processing: {
                "mhc_dependence": "none",
                "mhc_class": "I",
            },
        }


class MHCflurry_Affinity(BasePredictor):
    """
    MHCflurry predictor using the older Class1AffinityPredictor API.

    Only produces ``pMHC_affinity`` predictions. Use this if you only need
    affinity scores and don't want the presentation model overhead.

    See https://github.com/openvax/mhcflurry
    """
    _allele_model_names: dict[str, str]
    _check_hla_alleles = _resolve_supported_alleles
    allele_provenance = _allele_provenance

    @classmethod
    def class_kind_support(cls):
        return {
            Kind.pMHC_affinity: {
                "mhc_dependence": "single_allele",
                "mhc_class": "I",
            },
            Kind.pMHC_presentation: {
                "mhc_dependence": "haplotype",
                "mhc_class": "I",
            },
            Kind.antigen_processing: {
                "mhc_dependence": "none",
                "mhc_class": "I",
            },
        }

    @classmethod
    def fetch(cls, version=None):
        """Fetch MHCflurry affinity models using its native manager."""
        from .artifacts import fetch
        return fetch("mhcflurry-affinity", version=version)

    def __init__(
            self,
            alleles,
            default_peptide_lengths=DEFAULT_CLASS_I_PEPTIDE_LENGTHS,
            predictor=None,
            models_path=None,
            include_affinity_percentile_ranks=True,
            predictor_version=None):
        """
        Parameters
        -----------
        alleles : list of str

        default_peptide_lengths : list of int

        predictor : mhcflurry.Class1AffinityPredictor (optional)
            MHCflurry affinity predictor to use

        models_path : string
            Models dir to use if predictor argument is None

        predictor_version : str, optional
            Explicit model provenance. Official default models infer package
            plus model release at load time. Custom/injected weights otherwise
            remain unversioned and require a label before caching predictions.

        include_affinity_percentile_ranks : bool
            Whether to request affinity percentile ranks. Enabled by default.
            If enabled, requested alleles must have MHCflurry affinity
            percentile-rank calibration, either directly or through an allele
            with the same pseudosequence.
        """
        self.predictor, self.predictor_version, self.model_identity = _load_predictor(
            "affinity", predictor, models_path, predictor_version)
        BasePredictor.__init__(
            self,
            alleles=alleles,
            valid_alleles=self.predictor.supported_alleles,
            default_peptide_lengths=default_peptide_lengths,
            min_peptide_length=8,
            max_peptide_length=15)

        self.include_affinity_percentile_ranks = \
            include_affinity_percentile_ranks

        if self.include_affinity_percentile_ranks:
            _check_affinity_percent_rank_support(
                self.predictor, list(self._allele_model_names.values()))

    def predict_peptides(self, peptides):
        """
        Predict MHC affinity for peptides.
        """
        return binding_predictions(
            self.predictor, peptides, self._allele_model_names,
            self.include_affinity_percentile_ranks)

    def predict_pairs(self, peptides, alleles=None):
        """Predict MHC affinity for explicit ``(peptide, allele)`` pairs."""
        peptide_list, raw_alleles = normalize_pair_inputs(peptides, alleles)
        if not peptide_list:
            return []

        probe = copy(self)
        _resolve_supported_alleles(
            probe, list(dict.fromkeys(raw_alleles)), self.predictor.supported_alleles)
        if self.include_affinity_percentile_ranks:
            _check_affinity_percent_rank_support(
                self.predictor, list(probe._allele_model_names.values()))
        raw_to_canonical = {}
        for raw in dict.fromkeys(raw_alleles):
            try:
                raw_to_canonical[raw] = parse_allele(raw).to_string()
            except ParseError:
                raw_to_canonical[raw] = raw
        canonical_alleles = [raw_to_canonical[raw] for raw in raw_alleles]

        by_allele: dict[str, list[int]] = defaultdict(list)
        for index, allele in enumerate(canonical_alleles):
            by_allele[allele].append(index)

        identity = self.model_identity.identity_fields()
        results: list[PeptideResult | None] = [None] * len(peptide_list)
        for allele, indices in by_allele.items():
            model_key = probe._allele_model_names[allele]
            allele_peps = [peptide_list[i] for i in indices]
            unique_peps = list(dict.fromkeys(allele_peps))
            by_pep: dict[str, PeptideResult] = {}
            for row_index, canonical, value, rank, score in affinity_rows(
                    self.predictor,
                    unique_peps,
                    {allele: model_key},
                    self.include_affinity_percentile_ranks):
                pep = unique_peps[row_index]
                by_pep[pep] = PeptideResult(preds=(Prediction(
                    kind=Kind.pMHC_affinity,
                    score=score,
                    peptide=pep,
                    allele=canonical,
                    value=value,
                    percentile_rank=rank,
                    predictor_name="mhcflurry",
                    predictor_version=self.predictor_version,
                    **identity,
                ),))
            for idx, pep in zip(indices, allele_peps, strict=True):
                results[idx] = by_pep[pep]
        return [res for res in results if res is not None]

    def predict_pairs_dataframe(self, peptides, alleles=None, sample_name=""):
        """``predict_pairs()`` flattened to a DataFrame."""
        return peptide_results_dataframe(
            self.predict_pairs(peptides, alleles), sample_name)


class MHCflurry_Processing(AlleleFreePredictor):
    """Allele-free wrapper for MHCflurry's standalone class I processing model.

    Runs ``Class1PresentationPredictor.processing_predictor_with_flanks`` (or
    ``processing_predictor_without_flanks`` when flanks are omitted or
    ``use_flanks=False``) directly without running MHCflurry's allele-specific
    affinity neural network. Emits one ``Kind.antigen_processing`` prediction
    per peptide.

    Parameters
    ----------
    predictor : mhcflurry.Class1PresentationPredictor or Class1ProcessingPredictor, optional
        Pre-loaded MHCflurry presentation or processing predictor.
    models_path : str, optional
        Models directory used when *predictor* is ``None``.
    use_flanks : bool
        When ``True`` (default), pass ``n_flanks`` and ``c_flanks`` to
        MHCflurry's flank-aware processing model whenever flanks are provided.
    predictor_version : str, optional
        Explicit model version label.
    """

    mhc_class = "I"
    uses_flanking_sequences = True
    default_peptide_lengths = DEFAULT_CLASS_I_PEPTIDE_LENGTHS
    flank_length = 15

    @classmethod
    def class_kind_support(cls):
        return {
            Kind.pMHC_affinity: {
                "mhc_dependence": "single_allele",
                "mhc_class": "I",
            },
            Kind.pMHC_presentation: {
                "mhc_dependence": "haplotype",
                "mhc_class": "I",
            },
            Kind.antigen_processing: {
                "mhc_dependence": "none",
                "mhc_class": "I",
            },
        }

    @classmethod
    def fetch(cls, version=None):
        """Fetch MHCflurry presentation models (containing processing weights)."""
        from .artifacts import fetch
        return fetch("mhcflurry", version=version)

    def __init__(
            self,
            predictor=None,
            models_path=None,
            use_flanks=True,
            predictor_version=None):
        self.use_flanks = bool(use_flanks)
        self.uses_flanking_sequences = self.use_flanks
        if predictor is not None and not hasattr(predictor, "processing_predictor_with_flanks"):
            if predictor_version is not None and (
                    not isinstance(predictor_version, str) or not predictor_version.strip()):
                raise ValueError("predictor_version must be a non-empty string or None")
            self._proc_with_flanks = predictor if self.use_flanks else None
            self._proc_without_flanks = predictor
            self.predictor = predictor
            self.predictor_version = predictor_version or ""
            self.model_identity = ModelIdentity(model_name="mhcflurry_processing")
        else:
            loaded, version, identity = _load_predictor(
                "presentation", predictor, models_path, predictor_version)
            self.predictor = loaded
            self._proc_with_flanks = getattr(
                loaded, "processing_predictor_with_flanks", None)
            self._proc_without_flanks = getattr(
                loaded, "processing_predictor_without_flanks", None)
            self.predictor_version = version or ""
            self.model_identity = replace(identity, model_name="mhcflurry_processing")

    def __str__(self):
        return "MHCflurry_Processing(use_flanks=%r)" % (self.use_flanks,)

    def _default_pred_kind(self):
        return Kind.antigen_processing

    def protein_input_flank_lengths(self):
        """Return upstream/downstream flank residues needed for protein scanning."""
        if not self.use_flanks:
            return (0, 0)
        lengths = getattr(self._proc_with_flanks, "sequence_lengths", None) or {}
        return (int(lengths.get("n_flank", self.flank_length)),
                int(lengths.get("c_flank", self.flank_length)))

    def predict(self, peptides, n_flanks=None, c_flanks=None):
        """Predict MHCflurry class I antigen-processing scores for peptides.

        Parameters
        ----------
        peptides : str or iterable of str
            Candidate trimmed epitope sequences (8-15mers).
        n_flanks : str or iterable of str, optional
            Upstream N-terminal flanking sequences, one per peptide.
        c_flanks : str or iterable of str, optional
            Downstream C-terminal flanking sequences, one per peptide.

        Returns
        -------
        list of PeptideResult
            One entry per peptide holding a single ``Kind.antigen_processing``
            prediction with ``score`` in ``[0, 1]`` (higher = better processing).
        """
        raw_peptides, raw_n_flanks, raw_c_flanks = _check_flank_inputs(
            peptides, n_flanks, c_flanks)
        peptide_list = [p.strip().upper() for p in raw_peptides]
        if not peptide_list:
            return []

        n_flank_list = (
            [f.strip().upper() for f in raw_n_flanks]
            if raw_n_flanks is not None else [""] * len(peptide_list)
        )
        c_flank_list = (
            [f.strip().upper() for f in raw_c_flanks]
            if raw_c_flanks is not None else [""] * len(peptide_list)
        )

        has_flank_context = (
            self.use_flanks
            and (raw_n_flanks is not None or raw_c_flanks is not None)
            and self._proc_with_flanks is not None
        )
        if has_flank_context:
            proc_model = self._proc_with_flanks
            call_kwargs = {
                "peptides": peptide_list,
                "n_flanks": n_flank_list,
                "c_flanks": c_flank_list,
            }
        else:
            proc_model = self._proc_without_flanks or self._proc_with_flanks
            if proc_model is None:
                raise ValueError(
                    "Loaded MHCflurry model bundle has no processing predictor")
            call_kwargs = {"peptides": peptide_list}

        try:
            raw_scores = proc_model.predict(**call_kwargs)
        except ValueError as error:
            translated = translate_mhcflurry_residue_error(error, peptide_list)
            if translated is not None:
                if translated is error:
                    raise
                raise translated from error
            raise

        scores = list(raw_scores)
        if len(scores) != len(peptide_list):
            raise ValueError(
                "MHCflurry processing returned %d score(s) for %d peptide(s)"
                % (len(scores), len(peptide_list)))

        identity = self.model_identity.identity_fields()
        results = []
        for pep, n_flank, c_flank, raw_val in zip(
                peptide_list, n_flank_list, c_flank_list, scores):
            score = mhcflurry_measurement(
                raw_val,
                field="processing_score",
                peptide=pep,
                allele="",
                upper=1.0,
            )
            results.append(PeptideResult(preds=(Prediction(
                kind=Kind.antigen_processing,
                score=score,
                peptide=pep,
                allele="",
                n_flank=n_flank,
                c_flank=c_flank,
                predictor_name="mhcflurry_processing",
                predictor_version=self.predictor_version,
                **identity,
            ),)))
        return results

    def predict_proteins(
            self,
            sequence_dict,
            peptide_lengths=None,
            flank_length=15):
        """Predict antigen processing across peptides scanned from full proteins."""
        sequence_dict = _normalize_sequence_dict(sequence_dict)
        lengths = scan_lengths(
            self.default_peptide_lengths
            if peptide_lengths is None else peptide_lengths
        )
        record_flank = validate_flank_length(flank_length)
        model_n, model_c = self.protein_input_flank_lengths()
        contexts = _peptide_contexts(
            sequence_dict,
            lengths,
            n_flank_length=max(record_flank, model_n),
            c_flank_length=max(record_flank, model_c),
        )
        if not contexts:
            return {name: [] for name in sequence_dict}

        unique_inputs = dict.fromkeys(
            (
                ctx.peptide,
                ctx.n_flank[-model_n:] if (self.use_flanks and model_n) else "",
                ctx.c_flank[:model_c] if self.use_flanks else "",
            )
            for ctx in contexts
        )
        unique_keys = list(unique_inputs)
        batch_results = self.predict(
            [key[0] for key in unique_keys],
            n_flanks=[key[1] for key in unique_keys] if self.use_flanks else None,
            c_flanks=[key[2] for key in unique_keys] if self.use_flanks else None,
        )
        by_input = dict(zip(unique_keys, batch_results, strict=True))
        by_source = defaultdict(list)
        for name in sequence_dict:
            by_source[name] = []
        for ctx in contexts:
            result = by_input[(
                ctx.peptide,
                ctx.n_flank[-model_n:] if (self.use_flanks and model_n) else "",
                ctx.c_flank[:model_c] if self.use_flanks else "",
            )]
            recorded_n = ctx.n_flank[-record_flank:] if record_flank else ""
            recorded_c = ctx.c_flank[:record_flank] if record_flank else ""
            updated_preds = tuple(
                replace(
                    pred,
                    n_flank=recorded_n,
                    c_flank=recorded_c,
                    source_sequence_name=ctx.source_sequence_name,
                    offset=ctx.offset,
                )
                for pred in result.preds
            )
            by_source[ctx.source_sequence_name].append(
                PeptideResult(preds=updated_preds))
        return dict(by_source)

    def predict_proteins_dataframe(
            self,
            sequence_dict,
            peptide_lengths=None,
            flank_length=15,
            sample_name=""):
        """``predict_proteins()`` flattened to a DataFrame."""
        results = self.predict_proteins(
            sequence_dict,
            peptide_lengths=peptide_lengths,
            flank_length=flank_length,
        )
        return peptide_results_dataframe(results, sample_name)
