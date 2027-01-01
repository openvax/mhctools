"""Public API, imported on first access to keep CLI startup lightweight."""

from typing import TYPE_CHECKING

# Static aliases for documentation and editor discovery. _LAZY_IMPORTS below is
# the list that decides what can be imported; tests/test_public_api.py fails if
# this block names a different object or module.
if TYPE_CHECKING:
    from .binding_prediction import (
        BindingPrediction as BindingPrediction,
    )
    from .binding_prediction_collection import (
        BindingPredictionCollection as BindingPredictionCollection,
    )
    from .logging import (
        set_log_level as set_log_level,
    )
    from .pred import (
        FIELD_BEST_DIRECTIONS as FIELD_BEST_DIRECTIONS,
        Kind as Kind,
        MHC_CLASS_VALUES as MHC_CLASS_VALUES,
        MHC_DEPENDENCE_VALUES as MHC_DEPENDENCE_VALUES,
        MeasurementContext as MeasurementContext,
        PeptidePreds as PeptidePreds,
        PeptideResult as PeptideResult,
        Pred as Pred,
        Prediction as Prediction,
        VALUE_BEST_DIRECTIONS as VALUE_BEST_DIRECTIONS,
        VALUE_UNITS as VALUE_UNITS,
        best_direction as best_direction,
        canonical_kind as canonical_kind,
        intern_measurement_context as intern_measurement_context,
        aligned_peptide_results as aligned_peptide_results,
        merge_peptide_results as merge_peptide_results,
        peptide_results_dataframe as peptide_results_dataframe,
        preds_from_rows as preds_from_rows,
        sample_results_dataframe as sample_results_dataframe,
    )
    from .sample import (
        MultiSample as MultiSample,
    )
    from .tcr import (
        TCR as TCR,
    )
    from .allele_normalization import (
        AlleleIdentityError as AlleleIdentityError,
        allele_identity_provenance as allele_identity_provenance,
        normalize_allele_name as normalize_allele_name,
        parse_allele as parse_allele,
    )
    from .allele_formats import (
        caphla_allele_key as caphla_allele_key,
        deepimmuno_allele_name as deepimmuno_allele_name,
        format_allele as format_allele,
        hlapollo_allele_name as hlapollo_allele_name,
        netmhc4_allele_name as netmhc4_allele_name,
        netmhc_allele_name as netmhc_allele_name,
        netmhciipan_allele_name as netmhciipan_allele_name,
        prefer_allele_spelling as prefer_allele_spelling,
    )
    from .annotate import (
        AnnotationSpec as AnnotationSpec,
        annotate_table as annotate_table,
        parse_annotation_spec as parse_annotation_spec,
        parse_annotation_specs as parse_annotation_specs,
        specs_for_predictor as specs_for_predictor,
    )
    from .artifacts import (
        ArtifactStatus as ArtifactStatus,
        artifact_status as artifact_status,
        resolve_artifact_path as resolve_artifact_path,
        resolve_manual_executable as resolve_manual_executable,
        data_path as data_path,
        fetch as fetch,
        install as install,
        list_artifacts as list_artifacts,
        managed_path as managed_path,
    )
    from .dtu import (
        DTUInstallation as DTUInstallation,
        dtu_installations as dtu_installations,
        uninstall as uninstall,
    )
    from .optional_backend import (
        ArtifactIdentity as ArtifactIdentity,
        BackendInventory as BackendInventory,
        BackendSpec as BackendSpec,
        ModelIdentity as ModelIdentity,
        backend_inventory as backend_inventory,
        inspect_artifact as inspect_artifact,
        prediction_cache_key as prediction_cache_key,
    )
    from .integrations import (
        IntegrationStatus as IntegrationStatus,
        integration_status as integration_status,
        list_integrations as list_integrations,
    )
    from .hardware import (
        ExecutionPlan as ExecutionPlan,
        GpuDevice as GpuDevice,
        HardwareProfile as HardwareProfile,
        PredictorCapabilities as PredictorCapabilities,
        VALID_PRECISIONS as VALID_PRECISIONS,
        clear_hardware_cache as clear_hardware_cache,
        detect_hardware as detect_hardware,
        inference_autocast as inference_autocast,
        parse_cuda_visible_devices as parse_cuda_visible_devices,
        plan_execution as plan_execution,
        resolve_precision as resolve_precision,
        shard_across_devices as shard_across_devices,
    )
    from .memory import (
        release_model_memory as release_model_memory,
    )
    from .warm_worker import (
        close_warm_workers as close_warm_workers,
    )
    from .cli.args import predictor_catalog as predictor_catalog
    from .metadata import (
        PredictorMetadata as PredictorMetadata,
        list_predictor_metadata as list_predictor_metadata,
        RuntimeRequirements as RuntimeRequirements,
        filter_supported_alleles as filter_supported_alleles,
        is_allele_supported as is_allele_supported,
        runtime_requirements as runtime_requirements,
        predictor_metadata as predictor_metadata,
    )
    from .peptide_input import (
        PeptideContext as PeptideContext,
        PeptideInput as PeptideInput,
    )
    from .proforma import (
        format_proforma as format_proforma,
        parse_hitlist_peptidoform as parse_hitlist_peptidoform,
        parse_proforma as parse_proforma,
    )
    from .smm import (
        SMM as SMM,
        SMMPMBEC as SMMPMBEC,
    )
    from .iedb import (
        IedbNetMHCcons as IedbNetMHCcons,
        IedbNetMHCpan as IedbNetMHCpan,
        IedbSMM as IedbSMM,
        IedbSMM_PMBEC as IedbSMM_PMBEC,
        IedbNetMHCIIpan as IedbNetMHCIIpan,
    )
    from .mixmhcpred import (
        MixMHCpred as MixMHCpred,
        MixMHCpredAlleleInfo as MixMHCpredAlleleInfo,
        MixMHCpredArtifacts as MixMHCpredArtifacts,
        MixMHCpredResult as MixMHCpredResult,
    )
    from .mixmhc2pred import (
        MixMHC2pred as MixMHC2pred,
        format_mixmhc2pred_context as format_mixmhc2pred_context,
    )
    from .prime import (
        PRIME as PRIME,
    )
    from .deeptap import (
        DeepTAP as DeepTAP,
        expand_tap_precursors as expand_tap_precursors,
    )
    from .tap_smm import (
        HumanTAPSMM as HumanTAPSMM,
        MouseTAPSMM as MouseTAPSMM,
        TAPSMM as TAPSMM,
        load_tap_smm_matrices as load_tap_smm_matrices,
        resolve_tap_smm_species as resolve_tap_smm_species,
        tap_smm_log10_relative_ic50 as tap_smm_log10_relative_ic50,
        tap_smm_score as tap_smm_score,
    )
    from .calis import (
        Calis as Calis,
    )
    from .neoag_gbm import (
        NeoAgGBM as NeoAgGBM,
        derive_snv_variant_position as derive_snv_variant_position,
        extract_neoag_gbm_features as extract_neoag_gbm_features,
        neoag_gbm_score as neoag_gbm_score,
    )
    from .repitope import (
        Repitope as Repitope,
        load_repitope_score_table as load_repitope_score_table,
        repitope_runtime_available as repitope_runtime_available,
    )
    from .weirdo import (
        WEIRDO as WEIRDO,
    )
    from .local_alignment import (
        BLOSUM62_AMINO_ACIDS as BLOSUM62_AMINO_ACIDS,
        BLOSUM62_MATRIX as BLOSUM62_MATRIX,
        ProteomeSeedIndex as ProteomeSeedIndex,
        ReferenceAlignmentIndex as ReferenceAlignmentIndex,
        boltzmann_dissimilarity as boltzmann_dissimilarity,
        boltzmann_recognition_potential as boltzmann_recognition_potential,
        load_reference_sequences as load_reference_sequences,
        smith_waterman_score as smith_waterman_score,
        smith_waterman_scores as smith_waterman_scores,
    )
    from .foreignness import (
        IEDBForeignness as IEDBForeignness,
        NeoantigenFitness as NeoantigenFitness,
        NeoantigenFitnessResult as NeoantigenFitnessResult,
        SelfDissimilarity as SelfDissimilarity,
        antigen_garnish_classify as antigen_garnish_classify,
        differential_agretopicity_index as differential_agretopicity_index,
        luksza_amplitude as luksza_amplitude,
        neoantigen_fitness as neoantigen_fitness,
    )
    from .tesla import (
        TESLAClassifier as TESLAClassifier,
        TESLAResult as TESLAResult,
        tesla_agretopicity as tesla_agretopicity,
        tesla_is_presented as tesla_is_presented,
        tesla_is_recognized as tesla_is_recognized,
        tesla_score as tesla_score,
    )
    from .eramer import (
        ERAMER as ERAMER,
        expand_eramer_precursors as expand_eramer_precursors,
    )
    from .rank_calibration import (
        AlleleRankTable as AlleleRankTable,
        RankCalibrator as RankCalibrator,
        build_allele_rank_table as build_allele_rank_table,
        calibrate_predictor_ranks as calibrate_predictor_ranks,
        load_el_rank_calibration as load_el_rank_calibration,
    )
    from .deepimmuno import (
        DeepImmuno as DeepImmuno,
    )
    from .peptiverse import (
        PeptiVerse as PeptiVerse,
    )
    from .peptiverse_cpp import (
        PeptiVerseCPP as PeptiVerseCPP,
    )
    from .plifepred2 import (
        PlifePred2 as PlifePred2,
    )
    from .cavaco import (
        CavacoHalfLife as CavacoHalfLife,
    )
    from .serum_degradation import (
        DegradationTarget as DegradationTarget,
        TargetFragment as TargetFragment,
        DegradationStep as DegradationStep,
        DegradationPath as DegradationPath,
        target_fragments as target_fragments,
        simulate_target_degradation as simulate_target_degradation,
        degradation_curve as degradation_curve,
        summarize_target_degradation as summarize_target_degradation,
    )
    from .target_cleavage import (
        annotate_target_cleavage as annotate_target_cleavage,
    )
    from .vaccine_windows import (
        assess_vaccine_windows as assess_vaccine_windows,
        vaccine_window_rows as vaccine_window_rows,
        format_vaccine_window_report as format_vaccine_window_report,
    )
    from .vaccine_exposure import (
        summarize_core_exposure as summarize_core_exposure,
    )
    from .vaccine_trajectory import (
        VaccineDose as VaccineDose,
        VaccineRate as VaccineRate,
        VaccineCleavageRates as VaccineCleavageRates,
        VaccineTrajectoryInput as VaccineTrajectoryInput,
        vaccine_route_steps as vaccine_route_steps,
        vaccine_trajectory_evidence as vaccine_trajectory_evidence,
        simulate_vaccine_trajectory as simulate_vaccine_trajectory,
    )
    from .vaccine_trajectory_report import (
        compare_vaccine_trajectories as compare_vaccine_trajectories,
        format_vaccine_comparison_report as format_vaccine_comparison_report,
        summarize_vaccine_trajectory as summarize_vaccine_trajectory,
        format_vaccine_trajectory_report as format_vaccine_trajectory_report,
    )
    from .serum_contributions import (
        EnzymeCutRate as EnzymeCutRate,
        serum_contribution_evidence as serum_contribution_evidence,
        serum_reference_kinetics as serum_reference_kinetics,
        empirical_terminal_cut_rates as empirical_terminal_cut_rates,
        simulate_enzyme_degradation as simulate_enzyme_degradation,
        enzyme_removal_effects as enzyme_removal_effects,
    )
    from .serum_calibration import (
        serum_calibration_evidence as serum_calibration_evidence,
        serum_assay_parent_reference as serum_assay_parent_reference,
    )
    from .cleavage import (
        CleavageModel as CleavageModel,
        CleavageSite as CleavageSite,
        CleavageResult as CleavageResult,
    )
    from .cleavage_calibration import (
        BondAssayDomain as BondAssayDomain,
        BondCleavageCalibration as BondCleavageCalibration,
        BondCleavageObservation as BondCleavageObservation,
        fit_bond_cleavage_calibration as fit_bond_cleavage_calibration,
    )
    from .cleavage_peptide import (
        CleavagePeptidePredictor as CleavagePeptidePredictor,
        NATIVE_CLEAVAGE_SCORING_MODES as NATIVE_CLEAVAGE_SCORING_MODES,
        aggregate_bond_cleavage as aggregate_bond_cleavage,
    )
    from .panel import (
        Panel as Panel,
    )
    from .cleavage_batch import (
        cleavage_overlays as cleavage_overlays,
        load_cleavage_batch as load_cleavage_batch,
        normalize_cleavage_input as normalize_cleavage_input,
        predict_cleavage_batch as predict_cleavage_batch,
        substrate_cleavage_overlays as substrate_cleavage_overlays,
        write_cleavage_batch as write_cleavage_batch,
    )
    from .dpp4 import (
        DPP4qPISA as DPP4qPISA,
    )
    from .enzyme_assay import (
        AssayConditions as AssayConditions,
        estimate_assay_parent_fraction as estimate_assay_parent_fraction,
    )
    from .enzyme_predictor import (
        DPP4 as DPP4,
        FAP as FAP,
        EnzymePredictor as EnzymePredictor,
        EnzymePredictions as EnzymePredictions,
        enzyme_predictors as enzyme_predictors,
        enzymes as enzymes,
    )
    from .peptidases import (
        cleavage_compartments as cleavage_compartments,
        cleavage_model_requires_activation as cleavage_model_requires_activation,
        cleavage_models as cleavage_models,
        get_cleavage_model as get_cleavage_model,
        motif_rule as motif_rule,
        predict_cleavage as predict_cleavage,
    )
    from .eramer_cleavage import (
        ERAMERCleavage as ERAMERCleavage,
    )
    from .itcell_cleavage import (
        ITCellCleavage as ITCellCleavage,
    )
    from .merops_cleavage import (
        MEROPSCleavage as MEROPSCleavage,
    )
    from .protease_pwms import (
        ProteaseAssayPWM as ProteaseAssayPWM,
    )
    from .phagescout import (
        PhageScout as PhageScout,
    )
    from .phagescout_preprocessing import (
        PHAGESCOUT_CLASSIFIER_FEATURES as PHAGESCOUT_CLASSIFIER_FEATURES,
        PhageScoutImputationMedians as PhageScoutImputationMedians,
        PhageScoutParentContext as PhageScoutParentContext,
        extract_phagescout_landscape_features as extract_phagescout_landscape_features,
        prepare_phagescout_classifier_matrix as prepare_phagescout_classifier_matrix,
    )
    from .tlimmuno2 import (
        TLimmuno2 as TLimmuno2,
    )
    from .processing_predictor import (
        ProcessingPredictor as ProcessingPredictor,
        SCORING_MODES as SCORING_MODES,
        resolve_scoring as resolve_scoring,
        score_cterm as score_cterm,
        score_internal_survival as score_internal_survival,
        score_nterm_cterm as score_nterm_cterm,
        score_cterm_anti_max_internal as score_cterm_anti_max_internal,
        score_cterm_anti_mean_internal as score_cterm_anti_mean_internal,
        score_nterm_cterm_anti_max_internal as score_nterm_cterm_anti_max_internal,
        score_nterm_cterm_anti_mean_internal as score_nterm_cterm_anti_mean_internal,
        score_nterm_cterm_product_anti_max_internal as score_nterm_cterm_product_anti_max_internal,
    )
    from .proteasome_predictor import (
        ProteasomePredictor as ProteasomePredictor,
    )
    from .netchop import (
        NetChop as NetChop,
    )
    from .netcleave import (
        NetCleave as NetCleave,
        NetCleave_I as NetCleave_I,
        NetCleave_II as NetCleave_II,
    )
    from .pepsickle import (
        Pepsickle as Pepsickle,
        PepsickleCleavage as PepsickleCleavage,
        PepsickleRuntimeStatus as PepsickleRuntimeStatus,
        pepsickle_runtime_status as pepsickle_runtime_status,
    )
    from .vaccine_report import (
        CleavageTrack as CleavageTrack,
        EpitopeWindow as EpitopeWindow,
        MHCWindow as MHCWindow,
        RoutePolicy as RoutePolicy,
        VaccineConstruct as VaccineConstruct,
        VaccineReportInput as VaccineReportInput,
        generate_vaccine_report as generate_vaccine_report,
        compact_target_summary as compact_target_summary,
        placement_assessments as placement_assessments,
        processing_route_policy as processing_route_policy,
        select_mhc_windows as select_mhc_windows,
    )
    from .netmhc import (
        NetMHC as NetMHC,
    )
    from .netmhc3 import (
        NetMHC3 as NetMHC3,
    )
    from .netmhc4 import (
        NetMHC4 as NetMHC4,
    )
    from .netmhc_cons import (
        NetMHCcons as NetMHCcons,
    )
    from .netmhc_pan import (
        NetMHCpan as NetMHCpan,
        resolve_netmhcpan as resolve_netmhcpan,
    )
    from .netmhc_pan28 import (
        NetMHCpan28 as NetMHCpan28,
    )
    from .netmhc_pan3 import (
        NetMHCpan3 as NetMHCpan3,
    )
    from .netmhc_pan_base import netmhc_context as netmhc_context
    from .netmhc_pan4 import (
        NetMHCpan4 as NetMHCpan4,
        NetMHCpan4_BA as NetMHCpan4_BA,
        NetMHCpan4_EL as NetMHCpan4_EL,
    )
    from .netmhc_pan41 import (
        NetMHCpan41 as NetMHCpan41,
        NetMHCpan41_BA as NetMHCpan41_BA,
        NetMHCpan41_EL as NetMHCpan41_EL,
    )
    from .netmhc_pan42 import (
        NetMHCpan42 as NetMHCpan42,
        NetMHCpan42_BA as NetMHCpan42_BA,
        NetMHCpan42_EL as NetMHCpan42_EL,
    )
    from .netmhcii_pan import (
        NetMHCIIpan as NetMHCIIpan,
        NetMHCIIpan3 as NetMHCIIpan3,
        NetMHCIIpan4 as NetMHCIIpan4,
        NetMHCIIpan4_BA as NetMHCIIpan4_BA,
        NetMHCIIpan4_EL as NetMHCIIpan4_EL,
        NetMHCIIpan43 as NetMHCIIpan43,
        NetMHCIIpan43_BA as NetMHCIIpan43_BA,
        NetMHCIIpan43_EL as NetMHCIIpan43_EL,
    )
    from .random_predictor import (
        RandomBindingPredictor as RandomBindingPredictor,
    )
    from .netmhcstabpan import (
        NetMHCstabpan as NetMHCstabpan,
    )
    from .unsupported_allele import (
        UnsupportedAllele as UnsupportedAllele,
    )
    from .unsupported_residue import (
        UnsupportedResidueError as UnsupportedResidueError,
    )
    from .cleavenet import (
        CleaveNet as CleaveNet,
        CleaveNetResult as CleaveNetResult,
        CleaveNetScore as CleaveNetScore,
    )
    from .cleavenet_validation import (
        audit_cleavenet_overlap as audit_cleavenet_overlap,
        cleavenet_validation_sequences as cleavenet_validation_sequences,
        evaluate_cleavenet_validation as evaluate_cleavenet_validation,
        load_cleavenet_validation_reference as load_cleavenet_validation_reference,
    )
    from .bigmhc import (
        BigMHC as BigMHC,
        BigMHC_EL as BigMHC_EL,
        BigMHC_IM as BigMHC_IM,
    )
    from .hlapollo import (
        HLApollo as HLApollo,
        HLApolloResult as HLApolloResult,
        format_hlapollo_flanks as format_hlapollo_flanks,
        hlapollo_runtime_available as hlapollo_runtime_available,
        resolve_hlapollo_path as resolve_hlapollo_path,
    )
    from .benchmark import (
        binary_rank_metrics as binary_rank_metrics,
        sequence_substring_overlap as sequence_substring_overlap,
    )
    from .checkpoint_audit import (
        audit_checkpoint_benchmark as audit_checkpoint_benchmark,
        checkpoint_benchmark_path as checkpoint_benchmark_path,
        classify_ic50_threshold as classify_ic50_threshold,
        parse_ic50_measurement as parse_ic50_measurement,
        screen_external_class2_ic50_cohort as screen_external_class2_ic50_cohort,
    )
    from .checkpoint_benchmark import (
        evaluate_checkpoint_benchmark as evaluate_checkpoint_benchmark,
    )
    from .checkpoint_models import (
        MHCPrime as MHCPrime,
        HLAIIPred as HLAIIPred,
        PREpiBind as PREpiBind,
        prepibind_ic50_500 as prepibind_ic50_500,
        prepibind_ic50_1000 as prepibind_ic50_1000,
        prepibind_ms as prepibind_ms,
    )
    from .caphla import (
        CapHLA as CapHLA,
        CapHLA_BA as CapHLA_BA,
        CapHLA_EL as CapHLA_EL,
    )
    from .deepmhciipro import (
        DeepMHCIIpro as DeepMHCIIpro,
        DeepMHCIIproResult as DeepMHCIIproResult,
        DeepMHCIIpro_BA as DeepMHCIIpro_BA,
        DeepMHCIIpro_EL as DeepMHCIIpro_EL,
        DeepMHCIIpro_Epi as DeepMHCIIpro_Epi,
        format_deepmhciipro_context as format_deepmhciipro_context,
        normalize_deepmhciipro_allele as normalize_deepmhciipro_allele,
    )
    from .graph_pmhc import (
        GraphPMHC as GraphPMHC,
        GraphPMHCResult as GraphPMHCResult,
        format_graph_pmhc_flanks as format_graph_pmhc_flanks,
        normalize_graph_pmhc_allele as normalize_graph_pmhc_allele,
    )
    from .aegis import (
        AEGIS as AEGIS,
        AEGISResult as AEGISResult,
        normalize_aegis_allele as normalize_aegis_allele,
    )
    from .spearmint import (
        SPEARMINT as SPEARMINT,
        SPEARMINTResult as SPEARMINTResult,
        SPEARMINT_Stage2 as SPEARMINT_Stage2,
        normalize_spearmint_allele as normalize_spearmint_allele,
    )
    from .tlstab import (
        TLStab as TLStab,
        TLStabResult as TLStabResult,
        normalize_tlstab_allele as normalize_tlstab_allele,
    )
    from .mhcflurry import (
        MHCflurry as MHCflurry,
        MHCflurry_Affinity as MHCflurry_Affinity,
        MHCflurry_Processing as MHCflurry_Processing,
        mhcflurry_composite_version as mhcflurry_composite_version,
        mhcflurry_model_versions as mhcflurry_model_versions,
        mhcflurry_weights_sha256 as mhcflurry_weights_sha256,
    )
    from .class1_presentation import (
        Class1Presentation as Class1Presentation,
        presentation_contributions as presentation_contributions,
    )
    from .class1_processing import (
        CLASS1_PROCESSING_MODES as CLASS1_PROCESSING_MODES,
        Class1Processing as Class1Processing,
        Class1ProcessingPredictor as Class1ProcessingPredictor,
        DEFAULT_CLASS1_PROCESSING_WEIGHTS as DEFAULT_CLASS1_PROCESSING_WEIGHTS,
        MECHANISTIC_CLASS1_PROCESSING_WEIGHTS as MECHANISTIC_CLASS1_PROCESSING_WEIGHTS,
        combine_processing_scores as combine_processing_scores,
        load_processing_calibration as load_processing_calibration,
        processing_percentile_rank as processing_percentile_rank,
        processing_score_from_z as processing_score_from_z,
        standardize_processing_score as standardize_processing_score,
    )
    from .mixtcrpred import (
        MixTCRpred as MixTCRpred,
        MixTCRpredModel as MixTCRpredModel,
        MixTCRpredNonSpecificModel as MixTCRpredNonSpecificModel,
    )
    from .nettcr import (
        NetTCR as NetTCR,
    )
    from .tulip import (
        Tulip as Tulip,
    )


_LAZY_IMPORTS = {
    "BindingPrediction": (".binding_prediction", "BindingPrediction"),
    "BindingPredictionCollection": (".binding_prediction_collection", "BindingPredictionCollection"),
    "set_log_level": (".logging", "set_log_level"),
    "FIELD_BEST_DIRECTIONS": (".pred", "FIELD_BEST_DIRECTIONS"),
    "Kind": (".pred", "Kind"),
    "MHC_CLASS_VALUES": (".pred", "MHC_CLASS_VALUES"),
    "MHC_DEPENDENCE_VALUES": (".pred", "MHC_DEPENDENCE_VALUES"),
    "MeasurementContext": (".pred", "MeasurementContext"),
    "PeptidePreds": (".pred", "PeptidePreds"),
    "PeptideResult": (".pred", "PeptideResult"),
    "Pred": (".pred", "Pred"),
    "Prediction": (".pred", "Prediction"),
    "VALUE_BEST_DIRECTIONS": (".pred", "VALUE_BEST_DIRECTIONS"),
    "VALUE_UNITS": (".pred", "VALUE_UNITS"),
    "best_direction": (".pred", "best_direction"),
    "canonical_kind": (".pred", "canonical_kind"),
    "intern_measurement_context": (".pred", "intern_measurement_context"),
    "aligned_peptide_results": (".pred", "aligned_peptide_results"),
    "merge_peptide_results": (".pred", "merge_peptide_results"),
    "peptide_results_dataframe": (".pred", "peptide_results_dataframe"),
    "preds_from_rows": (".pred", "preds_from_rows"),
    "sample_results_dataframe": (".pred", "sample_results_dataframe"),
    "MultiSample": (".sample", "MultiSample"),
    "TCR": (".tcr", "TCR"),
    "caphla_allele_key": (".allele_formats", "caphla_allele_key"),
    "deepimmuno_allele_name": (".allele_formats", "deepimmuno_allele_name"),
    "format_allele": (".allele_formats", "format_allele"),
    "hlapollo_allele_name": (".allele_formats", "hlapollo_allele_name"),
    "netmhc4_allele_name": (".allele_formats", "netmhc4_allele_name"),
    "netmhc_allele_name": (".allele_formats", "netmhc_allele_name"),
    "netmhciipan_allele_name": (".allele_formats", "netmhciipan_allele_name"),
    "parse_allele": (".allele_normalization", "parse_allele"),
    "AlleleIdentityError": (".allele_normalization", "AlleleIdentityError"),
    "allele_identity_provenance": (".allele_normalization", "allele_identity_provenance"),
    "normalize_allele_name": (".allele_normalization", "normalize_allele_name"),
    "prefer_allele_spelling": (".allele_formats", "prefer_allele_spelling"),
    "AnnotationSpec": (".annotate", "AnnotationSpec"),
    "annotate_table": (".annotate", "annotate_table"),
    "parse_annotation_spec": (".annotate", "parse_annotation_spec"),
    "parse_annotation_specs": (".annotate", "parse_annotation_specs"),
    "specs_for_predictor": (".annotate", "specs_for_predictor"),
    "ArtifactStatus": (".artifacts", "ArtifactStatus"),
    "artifact_status": (".artifacts", "artifact_status"),
    "resolve_artifact_path": (".artifacts", "resolve_artifact_path"),
    "resolve_manual_executable": (".artifacts", "resolve_manual_executable"),
    "data_path": (".artifacts", "data_path"),
    "fetch": (".artifacts", "fetch"),
    "list_artifacts": (".artifacts", "list_artifacts"),
    "managed_path": (".artifacts", "managed_path"),
    "DTUInstallation": (".dtu", "DTUInstallation"),
    "dtu_installations": (".dtu", "dtu_installations"),
    "install": (".artifacts", "install"),
    "uninstall": (".dtu", "uninstall"),
    "ArtifactIdentity": (".optional_backend", "ArtifactIdentity"),
    "BackendInventory": (".optional_backend", "BackendInventory"),
    "BackendSpec": (".optional_backend", "BackendSpec"),
    "ModelIdentity": (".optional_backend", "ModelIdentity"),
    "backend_inventory": (".optional_backend", "backend_inventory"),
    "inspect_artifact": (".optional_backend", "inspect_artifact"),
    "prediction_cache_key": (".optional_backend", "prediction_cache_key"),
    "IntegrationStatus": (".integrations", "IntegrationStatus"),
    "integration_status": (".integrations", "integration_status"),
    "list_integrations": (".integrations", "list_integrations"),
    "ExecutionPlan": (".hardware", "ExecutionPlan"),
    "GpuDevice": (".hardware", "GpuDevice"),
    "HardwareProfile": (".hardware", "HardwareProfile"),
    "PredictorCapabilities": (".hardware", "PredictorCapabilities"),
    "VALID_PRECISIONS": (".hardware", "VALID_PRECISIONS"),
    "clear_hardware_cache": (".hardware", "clear_hardware_cache"),
    "detect_hardware": (".hardware", "detect_hardware"),
    "inference_autocast": (".hardware", "inference_autocast"),
    "parse_cuda_visible_devices": (".hardware", "parse_cuda_visible_devices"),
    "plan_execution": (".hardware", "plan_execution"),
    "resolve_precision": (".hardware", "resolve_precision"),
    "shard_across_devices": (".hardware", "shard_across_devices"),
    "close_warm_workers": (".warm_worker", "close_warm_workers"),
    "release_model_memory": (".memory", "release_model_memory"),
    "PredictorMetadata": (".metadata", "PredictorMetadata"),
    "list_predictor_metadata": (".metadata", "list_predictor_metadata"),
    "RuntimeRequirements": (".metadata", "RuntimeRequirements"),
    "filter_supported_alleles": (".metadata", "filter_supported_alleles"),
    "is_allele_supported": (".metadata", "is_allele_supported"),
    "runtime_requirements": (".metadata", "runtime_requirements"),
    "predictor_catalog": (".cli.args", "predictor_catalog"),
    "predictor_metadata": (".metadata", "predictor_metadata"),
    "PeptideContext": (".peptide_input", "PeptideContext"),
    "PeptideInput": (".peptide_input", "PeptideInput"),
    "format_proforma": (".proforma", "format_proforma"),
    "parse_hitlist_peptidoform": (".proforma", "parse_hitlist_peptidoform"),
    "parse_proforma": (".proforma", "parse_proforma"),
    "SMM": (".smm", "SMM"),
    "SMMPMBEC": (".smm", "SMMPMBEC"),
    "IedbNetMHCcons": (".iedb", "IedbNetMHCcons"),
    "IedbNetMHCpan": (".iedb", "IedbNetMHCpan"),
    "IedbSMM": (".iedb", "IedbSMM"),
    "IedbSMM_PMBEC": (".iedb", "IedbSMM_PMBEC"),
    "IedbNetMHCIIpan": (".iedb", "IedbNetMHCIIpan"),
    "MixMHCpred": (".mixmhcpred", "MixMHCpred"),
    "MixMHCpredAlleleInfo": (".mixmhcpred", "MixMHCpredAlleleInfo"),
    "MixMHCpredArtifacts": (".mixmhcpred", "MixMHCpredArtifacts"),
    "MixMHCpredResult": (".mixmhcpred", "MixMHCpredResult"),
    "MixMHC2pred": (".mixmhc2pred", "MixMHC2pred"),
    "format_mixmhc2pred_context": (".mixmhc2pred", "format_mixmhc2pred_context"),
    "PRIME": (".prime", "PRIME"),
    "DeepTAP": (".deeptap", "DeepTAP"),
    "TAPSMM": (".tap_smm", "TAPSMM"),
    "HumanTAPSMM": (".tap_smm", "HumanTAPSMM"),
    "MouseTAPSMM": (".tap_smm", "MouseTAPSMM"),
    "load_tap_smm_matrices": (".tap_smm", "load_tap_smm_matrices"),
    "resolve_tap_smm_species": (".tap_smm", "resolve_tap_smm_species"),
    "tap_smm_log10_relative_ic50": (".tap_smm", "tap_smm_log10_relative_ic50"),
    "tap_smm_score": (".tap_smm", "tap_smm_score"),
    "Calis": (".calis", "Calis"),
    "NeoAgGBM": (".neoag_gbm", "NeoAgGBM"),
    "derive_snv_variant_position": (".neoag_gbm", "derive_snv_variant_position"),
    "extract_neoag_gbm_features": (".neoag_gbm", "extract_neoag_gbm_features"),
    "neoag_gbm_score": (".neoag_gbm", "neoag_gbm_score"),
    "Repitope": (".repitope", "Repitope"),
    "load_repitope_score_table": (".repitope", "load_repitope_score_table"),
    "repitope_runtime_available": (".repitope", "repitope_runtime_available"),
    "WEIRDO": (".weirdo", "WEIRDO"),
    "BLOSUM62_AMINO_ACIDS": (".local_alignment", "BLOSUM62_AMINO_ACIDS"),
    "BLOSUM62_MATRIX": (".local_alignment", "BLOSUM62_MATRIX"),
    "ProteomeSeedIndex": (".local_alignment", "ProteomeSeedIndex"),
    "ReferenceAlignmentIndex": (".local_alignment", "ReferenceAlignmentIndex"),
    "boltzmann_dissimilarity": (".local_alignment", "boltzmann_dissimilarity"),
    "boltzmann_recognition_potential": (".local_alignment", "boltzmann_recognition_potential"),
    "load_reference_sequences": (".local_alignment", "load_reference_sequences"),
    "smith_waterman_score": (".local_alignment", "smith_waterman_score"),
    "smith_waterman_scores": (".local_alignment", "smith_waterman_scores"),
    "IEDBForeignness": (".foreignness", "IEDBForeignness"),
    "NeoantigenFitness": (".foreignness", "NeoantigenFitness"),
    "NeoantigenFitnessResult": (".foreignness", "NeoantigenFitnessResult"),
    "SelfDissimilarity": (".foreignness", "SelfDissimilarity"),
    "antigen_garnish_classify": (".foreignness", "antigen_garnish_classify"),
    "differential_agretopicity_index": (".foreignness", "differential_agretopicity_index"),
    "luksza_amplitude": (".foreignness", "luksza_amplitude"),
    "neoantigen_fitness": (".foreignness", "neoantigen_fitness"),
    "TESLAClassifier": (".tesla", "TESLAClassifier"),
    "TESLAResult": (".tesla", "TESLAResult"),
    "tesla_agretopicity": (".tesla", "tesla_agretopicity"),
    "tesla_is_presented": (".tesla", "tesla_is_presented"),
    "tesla_is_recognized": (".tesla", "tesla_is_recognized"),
    "tesla_score": (".tesla", "tesla_score"),
    "ERAMER": (".eramer", "ERAMER"),
    "DeepImmuno": (".deepimmuno", "DeepImmuno"),
    "PeptiVerse": (".peptiverse", "PeptiVerse"),
    "PeptiVerseCPP": (".peptiverse_cpp", "PeptiVerseCPP"),
    "PlifePred2": (".plifepred2", "PlifePred2"),
    "CavacoHalfLife": (".cavaco", "CavacoHalfLife"),
    "DegradationTarget": (".serum_degradation", "DegradationTarget"),
    "TargetFragment": (".serum_degradation", "TargetFragment"),
    "DegradationStep": (".serum_degradation", "DegradationStep"),
    "DegradationPath": (".serum_degradation", "DegradationPath"),
    "target_fragments": (".serum_degradation", "target_fragments"),
    "simulate_target_degradation": (".serum_degradation", "simulate_target_degradation"),
    "degradation_curve": (".serum_degradation", "degradation_curve"),
    "summarize_target_degradation": (".serum_degradation", "summarize_target_degradation"),
    "annotate_target_cleavage": (".target_cleavage", "annotate_target_cleavage"),
    "assess_vaccine_windows": (".vaccine_windows", "assess_vaccine_windows"),
    "vaccine_window_rows": (".vaccine_windows", "vaccine_window_rows"),
    "format_vaccine_window_report": (".vaccine_windows", "format_vaccine_window_report"),
    "summarize_core_exposure": (".vaccine_exposure", "summarize_core_exposure"),
    "VaccineDose": (".vaccine_trajectory", "VaccineDose"),
    "VaccineRate": (".vaccine_trajectory", "VaccineRate"),
    "VaccineCleavageRates": (".vaccine_trajectory", "VaccineCleavageRates"),
    "VaccineTrajectoryInput": (".vaccine_trajectory", "VaccineTrajectoryInput"),
    "vaccine_route_steps": (".vaccine_trajectory", "vaccine_route_steps"),
    "vaccine_trajectory_evidence": (".vaccine_trajectory", "vaccine_trajectory_evidence"),
    "simulate_vaccine_trajectory": (".vaccine_trajectory", "simulate_vaccine_trajectory"),
    "compare_vaccine_trajectories": (".vaccine_trajectory_report", "compare_vaccine_trajectories"),
    "format_vaccine_comparison_report": (".vaccine_trajectory_report", "format_vaccine_comparison_report"),
    "summarize_vaccine_trajectory": (".vaccine_trajectory_report", "summarize_vaccine_trajectory"),
    "format_vaccine_trajectory_report": (".vaccine_trajectory_report", "format_vaccine_trajectory_report"),
    "EnzymeCutRate": (".serum_contributions", "EnzymeCutRate"),
    "serum_contribution_evidence": (".serum_contributions", "serum_contribution_evidence"),
    "serum_reference_kinetics": (".serum_contributions", "serum_reference_kinetics"),
    "empirical_terminal_cut_rates": (".serum_contributions", "empirical_terminal_cut_rates"),
    "simulate_enzyme_degradation": (".serum_contributions", "simulate_enzyme_degradation"),
    "enzyme_removal_effects": (".serum_contributions", "enzyme_removal_effects"),
    "serum_calibration_evidence": (".serum_calibration", "serum_calibration_evidence"),
    "serum_assay_parent_reference": (".serum_calibration", "serum_assay_parent_reference"),
    "CleavageModel": (".cleavage", "CleavageModel"),
    "CleavageSite": (".cleavage", "CleavageSite"),
    "CleavageResult": (".cleavage", "CleavageResult"),
    "BondAssayDomain": (".cleavage_calibration", "BondAssayDomain"),
    "BondCleavageCalibration": (".cleavage_calibration", "BondCleavageCalibration"),
    "BondCleavageObservation": (".cleavage_calibration", "BondCleavageObservation"),
    "fit_bond_cleavage_calibration": (".cleavage_calibration", "fit_bond_cleavage_calibration"),
    "CleavagePeptidePredictor": (".cleavage_peptide", "CleavagePeptidePredictor"),
    "NATIVE_CLEAVAGE_SCORING_MODES": (".cleavage_peptide", "NATIVE_CLEAVAGE_SCORING_MODES"),
    "aggregate_bond_cleavage": (".cleavage_peptide", "aggregate_bond_cleavage"),
    "Panel": (".panel", "Panel"),
    "cleavage_overlays": (".cleavage_batch", "cleavage_overlays"),
    "load_cleavage_batch": (".cleavage_batch", "load_cleavage_batch"),
    "normalize_cleavage_input": (".cleavage_batch", "normalize_cleavage_input"),
    "predict_cleavage_batch": (".cleavage_batch", "predict_cleavage_batch"),
    "substrate_cleavage_overlays": (".cleavage_batch", "substrate_cleavage_overlays"),
    "write_cleavage_batch": (".cleavage_batch", "write_cleavage_batch"),
    "DPP4qPISA": (".dpp4", "DPP4qPISA"),
    "AssayConditions": (".enzyme_assay", "AssayConditions"),
    "estimate_assay_parent_fraction": (".enzyme_assay", "estimate_assay_parent_fraction"),
    "DPP4": (".enzyme_predictor", "DPP4"),
    "FAP": (".enzyme_predictor", "FAP"),
    "EnzymePredictor": (".enzyme_predictor", "EnzymePredictor"),
    "EnzymePredictions": (".enzyme_predictor", "EnzymePredictions"),
    "enzyme_predictors": (".enzyme_predictor", "enzyme_predictors"),
    "enzymes": (".enzyme_predictor", "enzymes"),
    "cleavage_compartments": (".peptidases", "cleavage_compartments"),
    "cleavage_model_requires_activation": (".peptidases", "cleavage_model_requires_activation"),
    "cleavage_models": (".peptidases", "cleavage_models"),
    "get_cleavage_model": (".peptidases", "get_cleavage_model"),
    "motif_rule": (".peptidases", "motif_rule"),
    "predict_cleavage": (".peptidases", "predict_cleavage"),
    "ERAMERCleavage": (".eramer_cleavage", "ERAMERCleavage"),
    "ITCellCleavage": (".itcell_cleavage", "ITCellCleavage"),
    "MEROPSCleavage": (".merops_cleavage", "MEROPSCleavage"),
    "ProteaseAssayPWM": (".protease_pwms", "ProteaseAssayPWM"),
    "PhageScout": (".phagescout", "PhageScout"),
    "PHAGESCOUT_CLASSIFIER_FEATURES": (".phagescout_preprocessing", "PHAGESCOUT_CLASSIFIER_FEATURES"),
    "PhageScoutImputationMedians": (".phagescout_preprocessing", "PhageScoutImputationMedians"),
    "PhageScoutParentContext": (".phagescout_preprocessing", "PhageScoutParentContext"),
    "extract_phagescout_landscape_features": (".phagescout_preprocessing", "extract_phagescout_landscape_features"),
    "prepare_phagescout_classifier_matrix": (".phagescout_preprocessing", "prepare_phagescout_classifier_matrix"),
    "TLimmuno2": (".tlimmuno2", "TLimmuno2"),
    "ProcessingPredictor": (".processing_predictor", "ProcessingPredictor"),
    "SCORING_MODES": (".processing_predictor", "SCORING_MODES"),
    "resolve_scoring": (".processing_predictor", "resolve_scoring"),
    "score_cterm": (".processing_predictor", "score_cterm"),
    "score_internal_survival": (".processing_predictor", "score_internal_survival"),
    "score_nterm_cterm": (".processing_predictor", "score_nterm_cterm"),
    "score_cterm_anti_max_internal": (".processing_predictor", "score_cterm_anti_max_internal"),
    "score_cterm_anti_mean_internal": (".processing_predictor", "score_cterm_anti_mean_internal"),
    "score_nterm_cterm_anti_max_internal": (".processing_predictor", "score_nterm_cterm_anti_max_internal"),
    "score_nterm_cterm_anti_mean_internal": (".processing_predictor", "score_nterm_cterm_anti_mean_internal"),
    "score_nterm_cterm_product_anti_max_internal": (".processing_predictor", "score_nterm_cterm_product_anti_max_internal"),
    "ProteasomePredictor": (".proteasome_predictor", "ProteasomePredictor"),
    "NetChop": (".netchop", "NetChop"),
    "NetCleave": (".netcleave", "NetCleave"),
    "NetCleave_I": (".netcleave", "NetCleave_I"),
    "NetCleave_II": (".netcleave", "NetCleave_II"),
    "Pepsickle": (".pepsickle", "Pepsickle"),
    "PepsickleCleavage": (".pepsickle", "PepsickleCleavage"),
    "PepsickleRuntimeStatus": (".pepsickle", "PepsickleRuntimeStatus"),
    "pepsickle_runtime_status": (".pepsickle", "pepsickle_runtime_status"),
    "CleavageTrack": (".vaccine_report", "CleavageTrack"),
    "EpitopeWindow": (".vaccine_report", "EpitopeWindow"),
    "MHCWindow": (".vaccine_report", "MHCWindow"),
    "RoutePolicy": (".vaccine_report", "RoutePolicy"),
    "VaccineConstruct": (".vaccine_report", "VaccineConstruct"),
    "VaccineReportInput": (".vaccine_report", "VaccineReportInput"),
    "generate_vaccine_report": (".vaccine_report", "generate_vaccine_report"),
    "compact_target_summary": (".vaccine_report", "compact_target_summary"),
    "placement_assessments": (".vaccine_report", "placement_assessments"),
    "processing_route_policy": (".vaccine_report", "processing_route_policy"),
    "select_mhc_windows": (".vaccine_report", "select_mhc_windows"),
    "NetMHC": (".netmhc", "NetMHC"),
    "NetMHC3": (".netmhc3", "NetMHC3"),
    "NetMHC4": (".netmhc4", "NetMHC4"),
    "NetMHCcons": (".netmhc_cons", "NetMHCcons"),
    "NetMHCpan": (".netmhc_pan", "NetMHCpan"),
    "resolve_netmhcpan": (".netmhc_pan", "resolve_netmhcpan"),
    "NetMHCpan28": (".netmhc_pan28", "NetMHCpan28"),
    "NetMHCpan3": (".netmhc_pan3", "NetMHCpan3"),
    "netmhc_context": (".netmhc_pan_base", "netmhc_context"),
    "NetMHCpan4": (".netmhc_pan4", "NetMHCpan4"),
    "NetMHCpan4_BA": (".netmhc_pan4", "NetMHCpan4_BA"),
    "NetMHCpan4_EL": (".netmhc_pan4", "NetMHCpan4_EL"),
    "NetMHCpan41": (".netmhc_pan41", "NetMHCpan41"),
    "NetMHCpan41_BA": (".netmhc_pan41", "NetMHCpan41_BA"),
    "NetMHCpan41_EL": (".netmhc_pan41", "NetMHCpan41_EL"),
    "NetMHCpan42": (".netmhc_pan42", "NetMHCpan42"),
    "NetMHCpan42_BA": (".netmhc_pan42", "NetMHCpan42_BA"),
    "NetMHCpan42_EL": (".netmhc_pan42", "NetMHCpan42_EL"),
    "NetMHCIIpan": (".netmhcii_pan", "NetMHCIIpan"),
    "NetMHCIIpan3": (".netmhcii_pan", "NetMHCIIpan3"),
    "NetMHCIIpan4": (".netmhcii_pan", "NetMHCIIpan4"),
    "NetMHCIIpan4_BA": (".netmhcii_pan", "NetMHCIIpan4_BA"),
    "NetMHCIIpan4_EL": (".netmhcii_pan", "NetMHCIIpan4_EL"),
    "NetMHCIIpan43": (".netmhcii_pan", "NetMHCIIpan43"),
    "NetMHCIIpan43_BA": (".netmhcii_pan", "NetMHCIIpan43_BA"),
    "NetMHCIIpan43_EL": (".netmhcii_pan", "NetMHCIIpan43_EL"),
    "RandomBindingPredictor": (".random_predictor", "RandomBindingPredictor"),
    "NetMHCstabpan": (".netmhcstabpan", "NetMHCstabpan"),
    "UnsupportedAllele": (".unsupported_allele", "UnsupportedAllele"),
    "UnsupportedResidueError": (".unsupported_residue", "UnsupportedResidueError"),
    "CleaveNet": (".cleavenet", "CleaveNet"),
    "CleaveNetResult": (".cleavenet", "CleaveNetResult"),
    "CleaveNetScore": (".cleavenet", "CleaveNetScore"),
    "audit_cleavenet_overlap": (".cleavenet_validation", "audit_cleavenet_overlap"),
    "cleavenet_validation_sequences": (".cleavenet_validation", "cleavenet_validation_sequences"),
    "evaluate_cleavenet_validation": (".cleavenet_validation", "evaluate_cleavenet_validation"),
    "load_cleavenet_validation_reference": (".cleavenet_validation", "load_cleavenet_validation_reference"),
    "BigMHC": (".bigmhc", "BigMHC"),
    "BigMHC_EL": (".bigmhc", "BigMHC_EL"),
    "BigMHC_IM": (".bigmhc", "BigMHC_IM"),
    "HLApollo": (".hlapollo", "HLApollo"),
    "HLApolloResult": (".hlapollo", "HLApolloResult"),
    "format_hlapollo_flanks": (".hlapollo", "format_hlapollo_flanks"),
    "hlapollo_runtime_available": (".hlapollo", "hlapollo_runtime_available"),
    "resolve_hlapollo_path": (".hlapollo", "resolve_hlapollo_path"),
    "binary_rank_metrics": (".benchmark", "binary_rank_metrics"),
    "sequence_substring_overlap": (".benchmark", "sequence_substring_overlap"),
    "audit_checkpoint_benchmark": (".checkpoint_audit", "audit_checkpoint_benchmark"),
    "checkpoint_benchmark_path": (".checkpoint_audit", "checkpoint_benchmark_path"),
    "classify_ic50_threshold": (".checkpoint_audit", "classify_ic50_threshold"),
    "parse_ic50_measurement": (".checkpoint_audit", "parse_ic50_measurement"),
    "screen_external_class2_ic50_cohort": (".checkpoint_audit", "screen_external_class2_ic50_cohort"),
    "evaluate_checkpoint_benchmark": (".checkpoint_benchmark", "evaluate_checkpoint_benchmark"),
    "MHCPrime": (".checkpoint_models", "MHCPrime"),
    "HLAIIPred": (".checkpoint_models", "HLAIIPred"),
    "PREpiBind": (".checkpoint_models", "PREpiBind"),
    "prepibind_ic50_500": (".checkpoint_models", "prepibind_ic50_500"),
    "prepibind_ic50_1000": (".checkpoint_models", "prepibind_ic50_1000"),
    "prepibind_ms": (".checkpoint_models", "prepibind_ms"),
    "CapHLA": (".caphla", "CapHLA"),
    "CapHLA_BA": (".caphla", "CapHLA_BA"),
    "CapHLA_EL": (".caphla", "CapHLA_EL"),
    "DeepMHCIIpro": (".deepmhciipro", "DeepMHCIIpro"),
    "DeepMHCIIproResult": (".deepmhciipro", "DeepMHCIIproResult"),
    "DeepMHCIIpro_BA": (".deepmhciipro", "DeepMHCIIpro_BA"),
    "DeepMHCIIpro_EL": (".deepmhciipro", "DeepMHCIIpro_EL"),
    "DeepMHCIIpro_Epi": (".deepmhciipro", "DeepMHCIIpro_Epi"),
    "format_deepmhciipro_context": (".deepmhciipro", "format_deepmhciipro_context"),
    "normalize_deepmhciipro_allele": (".deepmhciipro", "normalize_deepmhciipro_allele"),
    "GraphPMHC": (".graph_pmhc", "GraphPMHC"),
    "GraphPMHCResult": (".graph_pmhc", "GraphPMHCResult"),
    "format_graph_pmhc_flanks": (".graph_pmhc", "format_graph_pmhc_flanks"),
    "normalize_graph_pmhc_allele": (".graph_pmhc", "normalize_graph_pmhc_allele"),
    "AEGIS": (".aegis", "AEGIS"),
    "AEGISResult": (".aegis", "AEGISResult"),
    "normalize_aegis_allele": (".aegis", "normalize_aegis_allele"),
    "SPEARMINT": (".spearmint", "SPEARMINT"),
    "SPEARMINTResult": (".spearmint", "SPEARMINTResult"),
    "SPEARMINT_Stage2": (".spearmint", "SPEARMINT_Stage2"),
    "normalize_spearmint_allele": (".spearmint", "normalize_spearmint_allele"),
    "TLStab": (".tlstab", "TLStab"),
    "TLStabResult": (".tlstab", "TLStabResult"),
    "normalize_tlstab_allele": (".tlstab", "normalize_tlstab_allele"),
    "MHCflurry": (".mhcflurry", "MHCflurry"),
    "MHCflurry_Affinity": (".mhcflurry", "MHCflurry_Affinity"),
    "MHCflurry_Processing": (".mhcflurry", "MHCflurry_Processing"),
    "mhcflurry_composite_version": (".mhcflurry", "mhcflurry_composite_version"),
    "mhcflurry_model_versions": (".mhcflurry", "mhcflurry_model_versions"),
    "mhcflurry_weights_sha256": (".mhcflurry", "mhcflurry_weights_sha256"),
    "Class1Presentation": (".class1_presentation", "Class1Presentation"),
    "presentation_contributions": (".class1_presentation", "presentation_contributions"),
    "CLASS1_PROCESSING_MODES": (".class1_processing", "CLASS1_PROCESSING_MODES"),
    "Class1Processing": (".class1_processing", "Class1Processing"),
    "Class1ProcessingPredictor": (".class1_processing", "Class1ProcessingPredictor"),
    "DEFAULT_CLASS1_PROCESSING_WEIGHTS": (".class1_processing", "DEFAULT_CLASS1_PROCESSING_WEIGHTS"),
    "MECHANISTIC_CLASS1_PROCESSING_WEIGHTS": (".class1_processing", "MECHANISTIC_CLASS1_PROCESSING_WEIGHTS"),
    "combine_processing_scores": (".class1_processing", "combine_processing_scores"),
    "load_processing_calibration": (".class1_processing", "load_processing_calibration"),
    "processing_percentile_rank": (".class1_processing", "processing_percentile_rank"),
    "processing_score_from_z": (".class1_processing", "processing_score_from_z"),
    "standardize_processing_score": (".class1_processing", "standardize_processing_score"),
    "expand_tap_precursors": (".deeptap", "expand_tap_precursors"),
    "expand_eramer_precursors": (".eramer", "expand_eramer_precursors"),
    "AlleleRankTable": (".rank_calibration", "AlleleRankTable"),
    "RankCalibrator": (".rank_calibration", "RankCalibrator"),
    "build_allele_rank_table": (".rank_calibration", "build_allele_rank_table"),
    "calibrate_predictor_ranks": (".rank_calibration", "calibrate_predictor_ranks"),
    "load_el_rank_calibration": (".rank_calibration", "load_el_rank_calibration"),
    "MixTCRpred": (".mixtcrpred", "MixTCRpred"),
    "MixTCRpredModel": (".mixtcrpred", "MixTCRpredModel"),
    "MixTCRpredNonSpecificModel": (".mixtcrpred", "MixTCRpredNonSpecificModel"),
    "NetTCR": (".nettcr", "NetTCR"),
    "Tulip": (".tulip", "Tulip"),
}


def __getattr__(name):
    """PEP 562: load public objects on first access."""
    if name in _LAZY_IMPORTS:
        from importlib import import_module
        module_name, attr = _LAZY_IMPORTS[name]
        module = import_module(module_name, package=__name__)
        value = getattr(module, attr)
        globals()[name] = value
        return value
    raise AttributeError(
        "module %r has no attribute %r" % (__name__, name))

def __dir__():
    """Include public exports in interactive discovery before their first use."""
    return sorted(set(globals()) | set(_LAZY_IMPORTS))


__version__ = "4.56.1"

# Importable from ``mhctools`` but left out of ``from mhctools import *``.
# These vaccine-report and cleavage-track names were never in ``__all__``;
# move a name out of this tuple to start exporting it.
_NOT_STAR_EXPORTED = (
    "CleavageTrack",
    "EpitopeWindow",
    "MHCWindow",
    "PepsickleCleavage",
    "RoutePolicy",
    "VaccineConstruct",
    "VaccineReportInput",
    "generate_vaccine_report",
    "placement_assessments",
    "processing_route_policy",
    "select_mhc_windows",
)

__all__ = [name for name in _LAZY_IMPORTS if name not in _NOT_STAR_EXPORTED]
