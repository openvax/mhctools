# Licensed under the Apache License, Version 2.0 (the "License").
"""Class I presentation ranking from MHCflurry, NetMHCpan, DeepTAP and optional RNA."""

from __future__ import annotations

from collections import defaultdict
from collections.abc import Mapping
from copy import copy
import math
from numbers import Real

from ._validation import normalize_flanks, normalize_pair_inputs
from .allele_normalization import parse_allele
from .base_predictor import (
    DEFAULT_CLASS_I_PEPTIDE_LENGTHS,
    _check_flank_inputs,
    _normalize_sequence_dict,
    _peptide_contexts,
)
from .deeptap import DEEPTAP_MAX_PEPTIDE_LENGTH, DeepTAP, expand_tap_precursors
from .mhcflurry import MHCflurry
from .netmhc_pan42 import NetMHCpan42
from .optional_backend import ModelIdentity
from .pred import (
    Kind, MeasurementContext, PeptideResult, Prediction, aligned_peptide_results,
    finite_number_or_none, peptide_results_dataframe,
)

# Pooled means and sample SDs, COLO829 and HCC1395. See the technical report
# for the reference populations. Never estimate these from the prediction batch.
REFERENCE = {
    "mhcflurry_with_flanks": (0.0490280648, 0.1511711183),
    "mhcflurry_without_flanks": (0.0466027584, 0.1407974374),
    "neg_log10_ba_rank": (-1.3924423516, 0.6038459161),
    "neg_log10_el_rank": (-1.4377846044, 0.5703094638),
    "deeptap_mean_3_4": (0.6234805031, 0.2727766341),
    "log2_1p_alt_tpm": (1.5799412247, 2.0514823839),
}
OVERHANGS = (3, 4)


def measurement(name, value, maximum=math.inf):
    value = finite_number_or_none(name, value)
    if value is None or not 0 <= value <= maximum:
        raise ValueError(f"Expected finite {name} in [0, {maximum}], got {value!r}")
    return value


def presentation_contributions(
        mhcflurry_score, ba_rank, el_rank, *, with_flanks, deeptap_score=None, alt_tpm=None):
    """Explain the linear class I presentation score, including for archived predictions.

    Parameters
    ----------
    mhcflurry_score : float
        Raw MHCflurry presentation score.
    ba_rank, el_rank : float
        NetMHCpan 4.2 binding and eluted-ligand percentile ranks on 0–100.
    with_flanks : bool
        Whether MHCflurry used its flanked model.
    deeptap_score : float, optional
        Mean DeepTAP classifier score for available 3- and 4-residue extensions.
    alt_tpm : float, optional
        Variant-supporting RNA abundance in TPM, including measured zero.

    Returns
    -------
    dict of str to float
        Signed terms. The sigmoid of their sum is the presentation ranking score.
    """
    mf_key = "mhcflurry_with_flanks" if with_flanks else "mhcflurry_without_flanks"
    features = {mf_key: (0.4, measurement("mhcflurry_score", mhcflurry_score, 1))}
    for key, rank in (("ba_rank", ba_rank), ("el_rank", el_rank)):
        # NetMHCpan reports percentiles to three decimals, including rounded zeros.
        rank = measurement(key, rank, 100)
        features["neg_log10_" + key] = (0.2, -math.log10(rank or 0.0005))
    if deeptap_score is not None:
        features["deeptap_mean_3_4"] = (0.2, measurement("deeptap_score", deeptap_score, 1))
    scale = 1.0 if alt_tpm is None else 0.65
    terms = {}
    for key, (weight, value) in features.items():
        mean, std = REFERENCE[key]
        terms[key] = scale * weight * (value - mean) / std
    if alt_tpm is not None:
        mean, std = REFERENCE["log2_1p_alt_tpm"]
        terms["log2_1p_alt_tpm"] = 0.35 * (math.log2(1 + measurement("alt_tpm", alt_tpm)) - mean) / std
    return terms


def expression_values(alt_tpm, count):
    if alt_tpm is None:
        return [None] * count
    if isinstance(alt_tpm, Real):
        return [measurement("alt_tpm", alt_tpm)] * count
    if isinstance(alt_tpm, (str, bytes, Mapping)):
        raise ValueError("Expected a number or one alt_tpm per peptide")
    values = [None if value is None else measurement("alt_tpm", value) for value in alt_tpm]
    if len(values) != count:
        raise ValueError(f"Expected one alt_tpm per peptide, got {len(values)} for {count}")
    return values


def netmhcpan_ranks(result, alleles):
    """Require both ranks for every requested allele, including in genotype views."""
    ranks = {}
    for pred in result.preds:
        if pred.allele not in alleles:
            continue
        key = pred.allele, pred.kind
        if key in ranks:
            raise ValueError(f"Duplicate NetMHCpan prediction for {result.peptide} {key}")
        ranks[key] = measurement(f"NetMHCpan {key} percentile", pred.percentile_rank, 100)
    for allele in alleles:
        for kind in (Kind.pMHC_affinity, Kind.pMHC_presentation):
            if (allele, kind) not in ranks:
                raise ValueError(f"Missing NetMHCpan {kind} for {result.peptide} {allele}")
    return ranks


class Class1Presentation(MHCflurry):
    """Rank class I presentation using fixed reference distributions.

    Parameters
    ----------
    alleles : str or iterable of str
        Class I alleles supported by both MHCflurry and NetMHCpan 4.2.
    default_peptide_lengths : int or iterable of int, optional
        Protein scan window sizes as in MHCflurry.
    predictor, models_path, predictor_version : optional
        Native MHCflurry model, weights directory and version as in MHCflurry.
    include_affinity_percentile_ranks : bool
        Include MHCflurry affinity percentiles.
    presentation_allele_mode : {"auto", "haplotype", "per_allele"}
        Score up to six alleles jointly by default, or score each independently.
    netmhcpan_predictor : NetMHCpan42, optional
        Configured for both BA and EL ranks on all requested alleles.
    deeptap_predictor : DeepTAP, optional
        Classifier configured for mean aggregation of overhangs (3, 4).
    """

    def __init__(
            self, alleles, default_peptide_lengths=DEFAULT_CLASS_I_PEPTIDE_LENGTHS,
            predictor=None, models_path=None, include_affinity_percentile_ranks=True,
            presentation_allele_mode="auto", predictor_version=None, *,
            netmhcpan_predictor=None, deeptap_predictor=None):
        super().__init__(
            alleles, default_peptide_lengths, predictor, models_path,
            include_affinity_percentile_ranks, presentation_allele_mode, predictor_version)
        if not self.alleles:
            raise ValueError("Class1Presentation requires at least one allele")
        if isinstance(deeptap_predictor, DeepTAP) and (
                deeptap_predictor.task_type != "cla"
                or deeptap_predictor.precursor_overhangs != OVERHANGS
                or deeptap_predictor.aggregation != "mean"
                or deeptap_predictor.max_peptide_length != DEEPTAP_MAX_PEPTIDE_LENGTH):
            raise ValueError("Expected DeepTAP classifier with mean over (3, 4) and 17-aa limit")
        self.netmhcpan_predictor = (
            NetMHCpan42(alleles=self.alleles) if netmhcpan_predictor is None
            else netmhcpan_predictor)
        self.deeptap_predictor = deeptap_predictor

    @classmethod
    def class_kind_support(cls):
        support = super().class_kind_support()
        support[Kind.tap_transport] = {"mhc_dependence": "none", "mhc_class": "I"}
        return support

    def kind_support(self):
        support = super().kind_support()
        support[Kind.tap_transport] = {"mhc_dependence": "none", "mhc_class": "I"}
        return support

    def protein_flank_lengths(self):
        n, c = super().protein_flank_lengths()
        return max(n, max(OVERHANGS)), c

    def for_genotype(self, alleles):
        """Restrict MHCflurry and NetMHCpan scoring to a subset of configured alleles."""
        view = super().for_genotype(alleles)
        net = self.netmhcpan_predictor
        for_genotype_fn = getattr(net, "for_genotype", None)
        if callable(for_genotype_fn):
            view.netmhcpan_predictor = for_genotype_fn(view.alleles)
        elif hasattr(net, "alleles") and list(net.alleles) != list(view.alleles):
            net_view = copy(net)
            net_view.alleles = list(view.alleles)
            cli_names = getattr(net, "_allele_cli_names", None)
            if isinstance(cli_names, Mapping):
                net_view._allele_cli_names = {
                    allele: cli_names[allele]
                    for allele in view.alleles
                    if allele in cli_names
                }
            view.netmhcpan_predictor = net_view
        return view

    def precursor_predictions(self, peptides, n_flanks, c_flanks):
        """Only request observed extensions. A missing precursor contributes zero z."""
        results = [None] * len(peptides)
        if n_flanks is None:
            return results
        norm_peps = [pep.strip().upper() for pep in peptides]
        norm_nf = [flank.strip().upper() for flank in n_flanks]
        norm_cf = [flank.strip().upper() for flank in c_flanks] if c_flanks is not None else None
        indices = [i for i, pep in enumerate(norm_peps)
                   if expand_tap_precursors(pep, norm_nf[i], OVERHANGS)]
        if not indices:
            return results
        if self.deeptap_predictor is None:
            self.deeptap_predictor = DeepTAP(precursor_overhangs=OVERHANGS, aggregation="mean")
        seqs = [norm_peps[i] for i in indices]
        nf = [norm_nf[i] for i in indices]
        cf = [norm_cf[i] for i in indices] if norm_cf is not None else None
        rows = self.deeptap_predictor.predict(seqs, n_flanks=nf, c_flanks=cf)
        checked = aligned_peptide_results(seqs, rows, n_flanks=nf, c_flanks=cf)
        for i, row in zip(indices, checked, strict=True):
            tap = row.tap_transport
            if tap is None or tap.score is None:
                raise ValueError(f"Missing DeepTAP prediction for {norm_peps[i]}")
            results[i] = tap
        return results

    def predict(self, peptides, n_flanks=None, c_flanks=None, *, alt_tpm=None):
        """Score each peptide in input order, preserving repeated occurrences.

        Parameters
        ----------
        peptides, n_flanks, c_flanks : iterable of str
            Mature peptides and optional aligned flanks as in MHCflurry.
        alt_tpm : float or iterable of float, optional
            Nonnegative variant-supporting TPM shared or aligned by occurrence.
            Omit or supply None for an occurrence to use the RNA-free ranking.

        Returns
        -------
        list of PeptideResult
            Composite presentation, MHCflurry affinity and processing, and
            DeepTAP predictions (with ``score=None`` and
            ``measurement_context.status == "missing"`` when no eligible
            N-extended precursor exists).
        """
        return [result for result, _ in self.predict_with_contributions(
            peptides, n_flanks, c_flanks, alt_tpm=alt_tpm)]

    def predict_with_contributions(self, peptides, n_flanks=None, c_flanks=None, *, alt_tpm=None):
        """Report the inputs and contributions behind each presentation prediction.

        Parameters
        ----------
        peptides, n_flanks, c_flanks, alt_tpm
            Same inputs as :meth:`predict`.

        Yields
        ------
        tuple of PeptideResult and list of dict
            One pair per peptide. Each presentation row has its own evidence
            record, in presentation order, including the allele for each rank.
        """
        peptides, nf, cf = _check_flank_inputs(peptides, n_flanks, c_flanks)
        expression = expression_values(alt_tpm, len(peptides))
        if not peptides:
            return
        peptides = [pep.strip().upper() for pep in peptides]
        if nf is not None:
            nf = [flank.strip().upper() for flank in nf]
        if cf is not None:
            cf = [flank.strip().upper() for flank in cf]

        # Deduplicate identical peptide/flank contexts before running neural and
        # external sub-models; RNA abundance only enters the final linear score.
        context_keys = [
            (
                pep,
                nf[i] if nf is not None else None,
                cf[i] if cf is not None else None,
            )
            for i, pep in enumerate(peptides)
        ]
        unique_contexts = list(dict.fromkeys(context_keys))
        unique_peps = [key[0] for key in unique_contexts]
        unique_nf = [key[1] for key in unique_contexts] if nf is not None else None
        unique_cf = [key[2] for key in unique_contexts] if cf is not None else None
        mf_unique = super().predict(unique_peps, n_flanks=unique_nf, c_flanks=unique_cf)
        mf_by_ctx = dict(zip(unique_contexts, mf_unique, strict=True))
        mf = [mf_by_ctx[key] for key in context_keys]

        unique_net_peps = list(dict.fromkeys(peptides))
        net_unique = aligned_peptide_results(
            unique_net_peps, self.netmhcpan_predictor.predict(unique_net_peps))
        net_by_pep = dict(zip(unique_net_peps, net_unique, strict=True))
        net = [net_by_pep[pep] for pep in peptides]

        tap_unique = self.precursor_predictions(unique_peps, unique_nf, unique_cf)
        tap_by_ctx = dict(zip(unique_contexts, tap_unique, strict=True))
        taps = [tap_by_ctx[key] for key in context_keys]
        from . import __version__ as mhctools_version

        comp_version = self.predictor_version or mhctools_version
        comp_identity = ModelIdentity(
            software_version=mhctools_version,
            model_name="class1_presentation",
            weights_version=self.model_identity.weights_version,
            weights_sha256=self.model_identity.weights_sha256,
        ).identity_fields()
        haplotype = self.presentation_allele_mode == "haplotype"
        for row, net_row, tap, tpm in zip(mf, net, taps, expression, strict=True):
            ranks = netmhcpan_ranks(net_row, self.alleles)
            preds = []
            evidence = []
            for pred in row.preds:
                if pred.kind != Kind.pMHC_presentation:
                    preds.append(pred)
                    continue
                alleles = self.alleles if haplotype else [pred.allele]
                ba_allele = min(alleles, key=lambda a: ranks[a, Kind.pMHC_affinity])
                el_allele = min(alleles, key=lambda a: ranks[a, Kind.pMHC_presentation])
                ba = ranks[ba_allele, Kind.pMHC_affinity]
                el = ranks[el_allele, Kind.pMHC_presentation]
                tap_score = None if tap is None else tap.score
                terms = presentation_contributions(
                    pred.score, ba, el, with_flanks=nf is not None or cf is not None,
                    deeptap_score=tap_score, alt_tpm=tpm)
                evidence.append(dict(
                    mhcflurry_score=pred.score, mhcflurry_allele=pred.allele,
                    ba_rank=ba, ba_allele=ba_allele, el_rank=el, el_allele=el_allele,
                    precursors=expand_tap_precursors(pred.peptide, pred.n_flank, OVERHANGS),
                    deeptap_score=tap_score, alt_tpm=tpm, contributions=terms))
                # A joint score can draw support from three different alleles.
                preds.append(Prediction(
                    kind=Kind.pMHC_presentation,
                    score=1 / (1 + math.exp(-sum(terms.values()))),
                    peptide=pred.peptide, n_flank=pred.n_flank, c_flank=pred.c_flank,
                    allele=alleles[0] if len(alleles) == 1 else "",
                    measurement_context=MeasurementContext(
                        estimate_type="ml_predicted",
                        score_semantics=("presentation_ranking_score_with_rna" if tpm is not None
                                         else "presentation_ranking_score_without_rna")),
                    predictor_name="class1_presentation",
                    predictor_version=comp_version,
                    **comp_identity))
            if tap is None:
                anchor = row.preds[0]
                tap = Prediction(
                    kind=Kind.tap_transport,
                    score=None,
                    peptide=anchor.peptide,
                    n_flank=anchor.n_flank,
                    c_flank=anchor.c_flank,
                    predictor_name="deeptap_cla",
                )
            preds.append(tap)
            yield PeptideResult(preds=tuple(preds)), evidence

    def predict_pairs(
            self,
            peptides,
            alleles=None,
            n_flanks=None,
            c_flanks=None,
            *,
            alt_tpm=None):
        """Predict class I presentation ranking for explicit ``(peptide, allele)`` pairs."""
        peptide_list, raw_alleles = normalize_pair_inputs(peptides, alleles)
        nf = normalize_flanks(n_flanks, len(peptide_list), name="n_flanks")
        cf = normalize_flanks(c_flanks, len(peptide_list), name="c_flanks")
        expression = expression_values(alt_tpm, len(peptide_list))
        if not peptide_list:
            return []

        canonical_alleles = [parse_allele(a).to_string() for a in raw_alleles]
        by_allele: dict[str, list[int]] = defaultdict(list)
        for index, allele in enumerate(canonical_alleles):
            by_allele[allele].append(index)

        results: list[PeptideResult | None] = [None] * len(peptide_list)
        for allele, indices in by_allele.items():
            view = self.for_genotype([allele])
            view.presentation_allele_mode = "per_allele"
            allele_results = view.predict(
                [peptide_list[i] for i in indices],
                n_flanks=[nf[i] for i in indices] if nf is not None else None,
                c_flanks=[cf[i] for i in indices] if cf is not None else None,
                alt_tpm=[expression[i] for i in indices],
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
            c_flanks=None,
            *,
            alt_tpm=None):
        """``predict_pairs()`` flattened to a DataFrame."""
        return peptide_results_dataframe(
            self.predict_pairs(
                peptides, alleles, n_flanks=n_flanks, c_flanks=c_flanks, alt_tpm=alt_tpm),
            sample_name,
        )

    def predict_with_flanks(self, peptides, n_flanks, c_flanks, *, alt_tpm=None):
        return self.predict(peptides, n_flanks, c_flanks, alt_tpm=alt_tpm)

    def predict_dataframe(
            self, peptides, sample_name="", n_flanks=None, c_flanks=None, *, alt_tpm=None):
        rows = self.predict(peptides, n_flanks, c_flanks, alt_tpm=alt_tpm)
        return peptide_results_dataframe(rows, sample_name)

    def predict_proteins(self, sequence_dict, peptide_lengths=None, *, alt_tpm=None):
        """Scan proteins with optional scalar TPM or a mapping keyed by source name."""
        if alt_tpm is None:
            return super().predict_proteins(sequence_dict, peptide_lengths)
        sources = _normalize_sequence_dict(sequence_dict)
        if isinstance(alt_tpm, Mapping):
            if alt_tpm.keys() != sources.keys():
                raise ValueError("alt_tpm keys must match protein source names")
            amounts = {
                name: None if value is None else measurement("alt_tpm", value)
                for name, value in alt_tpm.items()
            }
        else:
            amount = measurement("alt_tpm", alt_tpm)
            amounts = dict.fromkeys(sources, amount)
        n, c = self.protein_flank_lengths()
        windows = _peptide_contexts(
            sources, self._check_peptide_lengths(peptide_lengths),
            n_flank_length=n, c_flank_length=c)
        results: dict[str, list[PeptideResult]] = {name: [] for name in sources}
        if not windows:
            return results
        rows = self.predict(
            [w.peptide for w in windows], [w.n_flank for w in windows],
            [w.c_flank for w in windows], alt_tpm=[amounts[w.source_sequence_name] for w in windows])
        for window, row in zip(windows, rows, strict=True):
            results[window.source_sequence_name].append(PeptideResult(preds=tuple(
                self._with_protein_location(p, window) for p in row.preds)))
        return results

    def predict_proteins_dataframe(
            self, sequence_dict, peptide_lengths=None, sample_name="", *, alt_tpm=None):
        rows = self.predict_proteins(sequence_dict, peptide_lengths, alt_tpm=alt_tpm)
        return peptide_results_dataframe(rows, sample_name)
