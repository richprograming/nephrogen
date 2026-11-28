export interface HealthResponse {
  status: string;
  version: string;
  mode: string;
  non_clinical_notice: string;
  artifacts_available: Record<string, boolean>;
}

export interface DatasetProvenanceItem {
  dataset_id: string;
  repository: string;
  source_url: string;
  modality: string;
  compartment: string;
  platform_id: string;
  organism: string;
  geo_sample_count: number;
  reported_patient_count: number | null;
  is_pooled_samples: boolean;
  pairing_status: string;
  access_status: string;
  primary_doi: string | null;
  pubmed_ids: string[];
  ingestion_status: string;
  is_synthetic: boolean;
  audit_notes: string;
}

export interface RegistryResponse {
  registry_version: string;
  last_audited_utc: string;
  datasets: DatasetProvenanceItem[];
  stage0_audit: {
    platform_gene_overlaps?: Array<{
      left_platform: string;
      right_platform: string;
      overlapping_genes: number;
      jaccard_index: number;
      coverage_of_left: number;
      coverage_of_right: number;
    }>;
  } | null;
}

export interface BootstrapCI {
  estimate: number;
  ci_low: number;
  ci_high: number;
}

export interface BinaryMetrics {
  n_samples: number;
  n_positive: number;
  prevalence: number;
  auroc: BootstrapCI;
  pr_auc: BootstrapCI;
  brier_score: number;
  ece: number;
  balanced_accuracy: number;
  mean_entropy: number;
  conformal_ambiguous_rate: number | null;
  conformal_empirical_coverage: number | null;
}

export interface Stage1Run {
  model_family: string;
  normalization_mode: string;
  internal_cv_biopsy_level: BinaryMetrics;
  discordance_stratified_oof: Record<
    string,
    {
      n_samples: number;
      n_positive?: number;
      accuracy: number;
      brier_score: number;
      mean_entropy?: number;
      conformal_ambiguous_rate: number;
      auroc?: number;
    }
  >;
  bk_confounder_oof: {
    n_bk_samples: number;
    false_positive_rate_at_0_5: number;
    mean_predicted_probability: number;
  } | null;
  external_cohorts: Record<string, BinaryMetrics>;
}

export interface Stage1Response {
  experiment_name: string;
  generated_utc: string;
  is_synthetic: boolean;
  cohort_summary: {
    n_common_genes: number;
    gse98320_biopsies: number;
    gse129166_biopsies: number;
    gse129166_blood: number;
    cv_caveat: string;
  };
  covariate_shift_audit: Record<string, Record<string, number>>;
  endpoints: Record<string, Stage1Run[]>;
}

export interface MechanisticContrastRow {
  feature: string;
  mean_diff_a_minus_b: number;
  rank_biserial_r: number;
  p_value: number;
  fdr_q_value: number;
  significant_fdr_0_05: boolean;
}

export interface Stage2ArmResult {
  arm_name: string;
  model_kind: string;
  internal_cv_biopsy_level: BinaryMetrics;
  discordance_stratified_oof: Record<
    string,
    {
      n_samples: number;
      accuracy: number;
      brier_score: number;
      conformal_ambiguous_rate: number;
    }
  >;
  bk_false_positive_rate: number | null;
  external_cohorts: Record<string, BinaryMetrics>;
}

export interface Stage2ModelBlock {
  A_bulk_only: Stage2ArmResult;
  B_cellular_prior_only_GSE151671: Stage2ArmResult;
  C_integrated_bulk_plus_cellular: Stage2ArmResult;
  D_random_control_5seeds_summary: {
    oof_auroc_mean: number;
    oof_auroc_std: number;
    oof_brier_mean: number;
    ext_biopsy_auroc_mean: number;
    ext_biopsy_auroc_std: number;
    ext_biopsy_brier_mean: number;
  };
  paired_bootstrap_tests: Record<
    string,
    {
      delta_auroc: number;
      delta_auroc_ci95: [number, number];
      delta_auroc_p_value: number;
      delta_brier: number;
      delta_brier_ci95: [number, number];
      delta_brier_p_value: number;
    }
  >;
}

export interface Stage2Response {
  experiment_name: string;
  generated_utc: string;
  is_synthetic: boolean;
  scrna_reference_audit: {
    dataset_id: string;
    qc_summary: Record<string, number>;
    annotated_cell_state_counts: Record<string, number>;
    retained_reference_states: string[];
    n_reference_marker_genes: number;
    n_cellular_prior_features: number;
  };
  mechanistic_contrasts_gse98320: Record<string, MechanisticContrastRow[]>;
  ablation_benchmarks: Record<string, Record<string, Stage2ModelBlock>>;
}

export interface ConcordancePair {
  pbmc_program: string;
  intragraft_axis: string;
  spearman_rho: number;
  perm_p_value: number;
  fdr_q_value: number;
  significant_fdr_0_05: boolean;
}

export interface Stage3Response {
  experiment_name: string;
  generated_utc: string;
  is_synthetic: boolean;
  pbmc_cohorts_audit: {
    GSE298312: {
      qc_summary: Record<string, number>;
      annotated_state_counts: Record<string, number>;
      ptri_vs_ctrl_signature: {
        top10_up: string[];
        top10_down: string[];
        group_cell_counts: Record<string, number>;
        caveat: string;
      };
    };
    GSE224445: {
      qc_summary: Record<string, number>;
      demux_group_counts_all_beads: Record<string, number>;
      bpar_vs_sta_within_cartridge_signature: {
        top10_up: string[];
        top10_down: string[];
        group_cell_counts: Record<string, number>;
        caveat: string;
      };
    };
  };
  h3_1_cross_compartment_concordance_gse98320: {
    mean_abs_rho_with_intragraft_immune_axes: number;
    max_abs_rho_with_intragraft_immune_axes: number;
    mean_abs_rho_with_parenchymal_stromal_axes: number;
    max_abs_rho_with_parenchymal_stromal_axes: number;
    n_significant_pairs_fdr_0_05: number;
    total_pairs_tested: number;
    top_15_pairs: ConcordancePair[];
    directional_scores_summary: ConcordancePair[];
  };
  h3_2_zero_shot_pbmc_signature_transfer: Record<string, Record<string, BootstrapCI>>;
  h3_3_cross_compartment_predictive_ablation: Record<
    string,
    {
      kidney_priors_trained_on_tissue: Stage2ArmResult;
      pbmc_priors_trained_on_tissue: Stage2ArmResult;
      in_compartment_blood_cv_gse129166: {
        pbmc_priors_cv: BinaryMetrics;
        kidney_priors_cv: BinaryMetrics;
        random_control_cv: BinaryMetrics;
      };
    }
  >;
}

export interface BiopsyPoint {
  sample_id: string;
  pc1: number;
  pc2: number;
  d96: string;
  archetype_cluster: number;
  archetype_label: string;
  mmdx_subset?: string | null;
  c4d_status?: string | null;
  banff_scores?: Record<string, number | null>;
  discordance_abmr: string;
  discordance_any_rejection: string;
  is_bk: boolean;
  programs: Record<string, number>;
}

export interface BiopsyAtlasResponse {
  atlas_version: string;
  generated_utc: string;
  source_cohorts: string[];
  is_synthetic: boolean;
  non_clinical_notice: string;
  n_biopsies: number;
  n_biopsies_filtered: number;
  cellular_program_names: string[];
  reference_profiles?: Record<string, Record<string, number>>;
  pca_explained_variance_ratio: [number, number];
  biopsies: BiopsyPoint[];
}

export interface FigureItem {
  stem: string;
  png_url: string | null;
  svg_url: string | null;
}

export interface FiguresResponse {
  figures: FigureItem[];
}

export interface GeneSearchResponse {
  available: boolean;
  total_genes: number;
  featured: string[];
  matches: string[];
}

export interface GeneGroupSummary {
  stratum?: string;
  group?: string;
  n: number;
  mean: number | null;
  median: number | null;
  q25: number | null;
  q75: number | null;
  values: number[];
}

export interface GeneExternalCompartment {
  n_samples: number;
  auroc_abmr: number | null;
  auroc_any_rejection: number | null;
  groups: GeneGroupSummary[];
}

export interface GeneProfileResponse {
  symbol: string;
  gse98320_n: number;
  gse98320_single_gene_auroc: {
    abmr_vs_rest: number | null;
    any_rejection_vs_no_rejection: number | null;
  };
  gse98320_strata: GeneGroupSummary[];
  cellular_program_correlations: Array<{
    program: string;
    spearman_rho: number;
    p_value: number;
  }>;
  external_gse129166: {
    biopsy: GeneExternalCompartment | null;
    blood: GeneExternalCompartment | null;
  };
}

export interface GenePairPoint {
  sample_id: string;
  x: number;
  y: number;
  d96: string;
  archetype_label: string;
  discordance_abmr: string;
}

export interface GenePairResponse {
  symbol_x: string;
  symbol_y: string;
  n_samples: number;
  gse98320_spearman_rho: number;
  gse98320_spearman_p: number;
  gse98320_pearson_r: number;
  external_biopsy_spearman_rho: number | null;
  external_blood_spearman_rho: number | null;
  points: GenePairPoint[];
}

export interface RocBlock {
  auroc: number | null;
  fpr: number[];
  tpr: number[];
}

export interface GeneSignatureResponse {
  matched_genes: string[];
  missing_genes: string[];
  error?: string;
  roc?: {
    abmr_vs_rest: {
      gse98320_biopsy: RocBlock;
      gse129166_biopsy: RocBlock;
      gse129166_blood: RocBlock;
    };
    any_rejection_vs_no_rejection: {
      gse98320_biopsy: RocBlock;
      gse129166_biopsy: RocBlock;
      gse129166_blood: RocBlock;
    };
  };
  gse98320_strata?: GeneGroupSummary[];
  discordance_tests?: Array<{
    contrast: string;
    n_a: number;
    n_b: number;
    rank_biserial_r: number | null;
    p_value: number | null;
  }>;
}

export interface VolcanoPoint {
  symbol: string;
  delta: number;
  neg_log10_q: number;
  fdr_q: number;
  status: "up" | "down" | "ns";
}

export interface DifferentialExpressionResponse {
  contrast: string;
  group_a: string;
  group_b: string;
  n_a: number;
  n_b: number;
  total_genes_tested: number;
  n_significant_up: number;
  n_significant_down: number;
  volcano_points: VolcanoPoint[];
  top_up: Array<{
    symbol: string;
    delta: number;
    fdr_q: number;
    neg_log10_q: number;
    significant: boolean;
  }>;
  top_down: Array<{
    symbol: string;
    delta: number;
    fdr_q: number;
    neg_log10_q: number;
    significant: boolean;
  }>;
}

export interface PathwayHeatmapResponse {
  matched_genes: string[];
  missing_genes: string[];
  columns: string[];
  matrix: number[][];
}

export interface GeneTripletPoint {
  sample_id: string;
  x: number;
  y: number;
  z: number;
  d96: string;
  archetype_label: string;
  discordance_abmr: string;
}

export interface GeneTripletResponse {
  symbol_x: string;
  symbol_y: string;
  symbol_z: string;
  n_samples: number;
  correlations: {
    xy: number;
    xz: number;
    yz: number;
  };
  points: GeneTripletPoint[];
}

export interface BiomarkerLeaderboardRow {
  symbol: string;
  gse98320_abmr: number | null;
  gse98320_any: number | null;
  ext_biopsy_abmr: number | null;
  ext_biopsy_any: number | null;
  ext_blood_abmr: number | null;
  ext_blood_any: number | null;
  tissue_blood_gap_abmr: number | null;
}

export interface BiomarkerLeaderboardResponse {
  sort_by: string;
  total_genes_ranked: number;
  summary: {
    n_genes_ext_biopsy_abmr_gt_080: number;
    n_genes_ext_biopsy_abmr_gt_090: number;
    n_genes_ext_blood_abmr_gt_080: number;
    max_ext_biopsy_abmr: number | null;
    max_ext_blood_abmr: number | null;
  };
  rows: BiomarkerLeaderboardRow[];
}

export interface GeneNeighborItem {
  symbol: string;
  pearson_r: number;
}

export interface GeneNeighborsResponse {
  symbol: string;
  n_samples: number;
  total_genes_scanned: number;
  top_positive: GeneNeighborItem[];
  top_negative: GeneNeighborItem[];
}
