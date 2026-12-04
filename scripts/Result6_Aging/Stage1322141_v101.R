###############################################################################
# Stage 1.3.2.2.1.4.1
# Post-run Blank Correction and NAD Candidate Evidence Consolidation
# Version: 1.0.1
#
# PURPOSE
#   1) Reuse the completed Stage 1.3.2.2.1.4 EIC metrics; do not reread mzML.
#   2) Separate core-window Blank ion signals from broad-window-only displaced
#      signals, using the 10 ppm EIC metrics.
#   3) Consolidate feature-level biological, Blank, isotope and adduct evidence.
#   4) Deduplicate [M+H]+/[M+Na]+ pairs and assign transparent evidence tiers.
#   5) Export sample-level audit tables, matrices, figures and a final report.
#
# IMPORTANT SCIENTIFIC GUARDRAILS
#   - No numeric Blank subtraction is performed.
#   - No feature is deleted and no missing value is imputed.
#   - Only two Blank files are available and their subtype is unspecified.
#   - A broad-window-only signal is not treated as target-specific Blank
#     contamination unless it is also supported in the core window.
#   - EIC shape and adduct coelution are supportive screening evidence only.
#   - No MS2 or authentic reference standards are available in this batch.
#   - No absolute concentration, NAD+/NADH ratio, flux or age-group test is
#     calculated in this stage.
#
# COMPUTATIONAL DESIGN
#   - Uses data.table only; no xcms/mzR packages are required.
#   - Does not read raw mzML files or rerun XCMS processing.
#   - Reads Stage 1.3.2.2.1.4 CSV outputs and optional Stage 1.3.2.2.1.3
#     post-run corrected candidate review table.
###############################################################################

options(stringsAsFactors = FALSE, scipen = 999)

# ================================ 1. CONFIG ==================================

PROJECT_ROOT <- "@AD8_ROOT@"
RESULT_ROOT <- file.path(
  PROJECT_ROOT,
  "Result2_AD_Global_Metabolic_Remodeling"
)

STAGE14_DIR <- file.path(
  RESULT_ROOT,
  "Stage1_3_2_2_1_4_Targeted_NAD_Chromatographic_and_Ion_Identity_Validation_v1_0"
)

STAGE13_DIR <- file.path(
  RESULT_ROOT,
  "Stage1_3_2_2_1_3_Blank_Alignment_Robustness_and_NAD_Candidate_Prioritization_v1_0"
)

STAGE13_POSTRUN_DIR <- file.path(
  STAGE13_DIR,
  "06_POSTRUN_CORRECTION_v1_0_1"
)

TARGET_FILE <- file.path(
  STAGE14_DIR,
  "00_INPUT_AUDIT",
  "FIG1_TARGETED_NAD_FEATURES_FOR_EIC.csv"
)

METRICS_FILE <- file.path(
  STAGE14_DIR,
  "04_EIC_PEAK_METRICS",
  "FIG1_NAD_EIC_PEAK_METRICS_BY_SAMPLE_FEATURE_WINDOW_PPM.csv"
)

CANDIDATE_SUMMARY_FILE <- file.path(
  STAGE14_DIR,
  "04_EIC_PEAK_METRICS",
  "FIG1_NAD_CANDIDATE_CHROMATOGRAPHIC_VALIDATION_SUMMARY.csv"
)

ADDUCT_FILE <- file.path(
  STAGE14_DIR,
  "05_ADDUCT_AND_ISOTOPE_VALIDATION",
  "FIG1_NAD_ADDUCT_PAIR_EIC_COELUTION_VALIDATION.csv"
)

ISOTOPE_FILE <- file.path(
  STAGE14_DIR,
  "05_ADDUCT_AND_ISOTOPE_VALIDATION",
  "FIG1_NAD_M1_ISOTOPE_COOELUTION_REVIEW.csv"
)

CORRECTED_CANDIDATE_FILE <- file.path(
  STAGE13_POSTRUN_DIR,
  "02_CANDIDATE_TIER_COUNTS",
  "FIG1_CORE_NAD_PATHWAY_CANDIDATES_REVIEW.csv"
)

OUT_DIR <- file.path(
  RESULT_ROOT,
  paste0(
    "Stage1_3_2_2_1_4_1_Postrun_Blank_Correction_and_",
    "NAD_Candidate_Evidence_Consolidation_v1_0_1"
  )
)

PRIMARY_PPM <- 10
SECONDARY_PPM <- 20
MASS_COMPATIBILITY_PPM <- 10
PAIR_MIN_BOTH_SAMPLES <- 16
PAIR_MEDIAN_RT_MAX_SECONDS <- 2
PAIR_Q90_RT_MAX_SECONDS <- 3
PAIR_MIN_EIC_AUC_RHO <- 0.70
BIOLOGICAL_PREVALENCE_MIN_N <- 16
SHAPE_SUPPORT_MIN_N <- 10

DIRS <- c(
  "00_INPUT_AUDIT",
  "01_BLANK_EVIDENCE",
  "02_FEATURE_LEVEL_CONSOLIDATION",
  "03_COMPOUND_LEVEL_CONSOLIDATION",
  "04_ADDUCT_PAIR_CONSOLIDATION",
  "05_INTENSITY_MATRICES",
  "06_FIGURES",
  "07_REPORT"
)

for (d in DIRS) {
  dir.create(file.path(OUT_DIR, d), recursive = TRUE, showWarnings = FALSE)
}

LOG_FILE <- file.path(OUT_DIR, "07_REPORT", "STAGE141_RUN_LOG.txt")

log_msg <- function(...) {
  z <- paste0(
    format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
    " | ",
    paste(..., collapse = "")
  )
  cat(z, "\n")
  cat(z, "\n", file = LOG_FILE, append = TRUE)
}

safe_num <- function(x) {
  suppressWarnings(as.numeric(as.character(x)))
}

as_flag <- function(x) {
  tolower(trimws(as.character(x))) %in% c("true", "1", "yes", "y")
}

safe_median <- function(x) {
  x <- safe_num(x)
  x <- x[is.finite(x)]
  if (!length(x)) return(NA_real_)
  stats::median(x)
}

safe_mean <- function(x) {
  x <- safe_num(x)
  x <- x[is.finite(x)]
  if (!length(x)) return(NA_real_)
  mean(x)
}

safe_min <- function(x) {
  x <- safe_num(x)
  x <- x[is.finite(x)]
  if (!length(x)) return(NA_real_)
  min(x)
}

safe_max <- function(x) {
  x <- safe_num(x)
  x <- x[is.finite(x)]
  if (!length(x)) return(NA_real_)
  max(x)
}

collapse_unique <- function(x, sep = "; ") {
  x <- as.character(x)
  x <- x[!is.na(x) & nzchar(trimws(x))]
  x <- unique(x)
  if (!length(x)) return("")
  paste(x, collapse = sep)
}

read_required <- function(path, label) {
  if (!file.exists(path)) {
    stop("Required input missing: ", label, " | ", path)
  }
  data.table::fread(
    path,
    data.table = TRUE,
    check.names = FALSE,
    na.strings = c("", "NA", "NaN")
  )
}

write_csv <- function(x, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  data.table::fwrite(
    data.table::as.data.table(x),
    file = path,
    na = ""
  )
  invisible(path)
}

assert_columns <- function(x, required, label) {
  missing <- setdiff(required, names(x))
  if (length(missing)) {
    stop(
      label, " is missing required columns: ",
      paste(missing, collapse = ", ")
    )
  }
}

# ============================= 2. PACKAGE CHECK ===============================

if (!requireNamespace("data.table", quietly = TRUE)) {
  stop(
    "Package data.table is required. Install it with ",
    "install.packages('data.table'), restart R, and rerun."
  )
}

log_msg("Stage started: Stage 1.3.2.2.1.4.1 | script version=1.0.1")
log_msg("R version: ", R.version.string)
log_msg("Stage14 input directory: ", STAGE14_DIR)
log_msg("Output directory: ", OUT_DIR)

# ================================ 3. INPUTS ===================================

targets <- read_required(TARGET_FILE, "Stage14 targeted NAD feature table")
metrics <- read_required(METRICS_FILE, "Stage14 EIC metrics")
candidate_summary <- read_required(
  CANDIDATE_SUMMARY_FILE,
  "Stage14 candidate chromatographic summary"
)
adduct_raw <- read_required(ADDUCT_FILE, "Stage14 adduct-pair validation")
isotope_raw <- read_required(ISOTOPE_FILE, "Stage14 isotope review")

assert_columns(
  targets,
  c(
    "feature_id", "compound_candidates", "formula_candidates",
    "pathway_candidates", "adducts", "target_mz",
    "best_abs_ppm_error", "prioritization_tier"
  ),
  "Stage14 targeted NAD feature table"
)

assert_columns(
  metrics,
  c(
    "feature_id", "sample_id", "sample_type", "group",
    "window_type", "ppm_tolerance", "eic_signal_present",
    "eic_max_intensity", "eic_snr_robust", "eic_fwhm_seconds",
    "eic_mass_error_at_apex_ppm", "eic_apex_offset_from_expected_seconds",
    "eic_shape_screen", "eic_auc_baseline_corrected", "xcms_feature_into"
  ),
  "Stage14 EIC metrics"
)

assert_columns(
  candidate_summary,
  c(
    "feature_id", "n_bio_m1_signal_at_mono_apex",
    "n_bio_m1_apex_within_2s", "median_m1_to_m0_ratio_at_apex",
    "spearman_rho_eic_auc_vs_xcms_into",
    "chromatographic_support_class", "identity_interpretation"
  ),
  "Stage14 candidate summary"
)

assert_columns(
  adduct_raw,
  c(
    "compound", "feature_id_1", "adduct_1", "feature_id_2", "adduct_2",
    "n_biological_samples_with_both_eic_signals",
    "median_abs_aligned_apex_rt_difference_seconds",
    "q90_abs_aligned_apex_rt_difference_seconds",
    "spearman_rho_between_adduct_eic_auc"
  ),
  "Stage14 adduct-pair table"
)

assert_columns(
  isotope_raw,
  c(
    "feature_id", "n_bio_m1_signal_at_mono_apex",
    "n_bio_m1_apex_within_2s", "median_m1_to_m0_ratio_at_apex"
  ),
  "Stage14 isotope table"
)

# Standardize key data types.
targets[, feature_id := as.character(feature_id)]
targets[, target_mz := safe_num(target_mz)]
targets[, best_abs_ppm_error := safe_num(best_abs_ppm_error)]
metrics[, feature_id := as.character(feature_id)]
metrics[, sample_id := as.character(sample_id)]
metrics[, sample_type := as.character(sample_type)]
metrics[, window_type := toupper(as.character(window_type))]
metrics[, ppm_tolerance := safe_num(ppm_tolerance)]
metrics[, eic_signal_present := as_flag(eic_signal_present)]
metrics[, eic_max_intensity := safe_num(eic_max_intensity)]
metrics[, eic_snr_robust := safe_num(eic_snr_robust)]
metrics[, eic_fwhm_seconds := safe_num(eic_fwhm_seconds)]
metrics[, eic_mass_error_at_apex_ppm := safe_num(eic_mass_error_at_apex_ppm)]
metrics[, eic_apex_offset_from_expected_seconds := safe_num(eic_apex_offset_from_expected_seconds)]
metrics[, eic_auc_baseline_corrected := safe_num(eic_auc_baseline_corrected)]
metrics[, xcms_feature_into := safe_num(xcms_feature_into)]
metrics[, abs_mass_error_ppm := abs(eic_mass_error_at_apex_ppm)]
metrics[, shape_supported := eic_shape_screen %in% c(
  "STRONG_SCREENING_SHAPE", "MODERATE_SCREENING_SHAPE"
)]

n_features <- data.table::uniqueN(targets$feature_id)
all_samples <- data.table::uniqueN(metrics$sample_id)
bio_ids <- sort(unique(metrics[sample_type != "Blank", sample_id]))
blank_ids <- sort(unique(metrics[sample_type == "Blank", sample_id]))

if (n_features != 54L) {
  stop("Expected 54 unique Stage14 features; found ", n_features, ".")
}
if (length(bio_ids) != 20L || length(blank_ids) != 2L) {
  stop(
    "Expected 20 biological samples and 2 Blanks; found biological=",
    length(bio_ids), ", Blank=", length(blank_ids), "."
  )
}
if (all_samples != 22L) {
  stop("Expected 22 unique samples; found ", all_samples, ".")
}

log_msg(
  "Input audit passed | samples=", all_samples,
  " | biological=", length(bio_ids),
  " | blanks=", length(blank_ids),
  " | features=", n_features,
  " | metrics rows=", nrow(metrics)
)

# ======================== 4. BIOLOGICAL EIC SUMMARY ===========================

bio10 <- metrics[
  sample_type != "Blank" &
    window_type == "CORE" &
    ppm_tolerance == PRIMARY_PPM
]
bio20 <- metrics[
  sample_type != "Blank" &
    window_type == "CORE" &
    ppm_tolerance == SECONDARY_PPM
]

bio_agg <- bio10[, .(
  n_bio_samples = data.table::uniqueN(sample_id),
  n_bio_eic_signal_10ppm = sum(eic_signal_present, na.rm = TRUE),
  n_bio_strong_shape_10ppm = sum(eic_shape_screen == "STRONG_SCREENING_SHAPE", na.rm = TRUE),
  n_bio_moderate_shape_10ppm = sum(eic_shape_screen == "MODERATE_SCREENING_SHAPE", na.rm = TRUE),
  median_bio_eic_snr = safe_median(eic_snr_robust),
  median_bio_eic_fwhm_seconds = safe_median(eic_fwhm_seconds),
  median_bio_apex_mass_error_ppm = safe_median(eic_mass_error_at_apex_ppm),
  median_bio_eic_max_intensity = safe_median(eic_max_intensity),
  median_bio_eic_auc = safe_median(eic_auc_baseline_corrected),
  median_bio_xcms_intensity = safe_median(xcms_feature_into)
), by = feature_id]

bio20_agg <- bio20[, .(
  n_bio_eic_signal_20ppm = sum(eic_signal_present, na.rm = TRUE)
), by = feature_id]

# =========================== 5. BLANK WINDOW REVIEW ============================

blank_core <- metrics[
  sample_type == "Blank" &
    window_type == "CORE" &
    ppm_tolerance == PRIMARY_PPM,
  .(
    feature_id, sample_id,
    core_signal = eic_signal_present,
    core_intensity = eic_max_intensity,
    core_snr = eic_snr_robust,
    core_mass_error_ppm = eic_mass_error_at_apex_ppm,
    core_apex_offset_seconds = eic_apex_offset_from_expected_seconds,
    core_shape = eic_shape_screen
  )
]

blank_broad <- metrics[
  sample_type == "Blank" &
    window_type == "BROAD" &
    ppm_tolerance == PRIMARY_PPM,
  .(
    feature_id, sample_id,
    broad_signal = eic_signal_present,
    broad_intensity = eic_max_intensity,
    broad_snr = eic_snr_robust,
    broad_mass_error_ppm = eic_mass_error_at_apex_ppm,
    broad_apex_offset_seconds = eic_apex_offset_from_expected_seconds,
    broad_shape = eic_shape_screen
  )
]

blank_sample <- merge(
  blank_core,
  blank_broad,
  by = c("feature_id", "sample_id"),
  all = TRUE,
  sort = FALSE
)

blank_sample[is.na(core_signal), core_signal := FALSE]
blank_sample[is.na(broad_signal), broad_signal := FALSE]
blank_sample[, core_mass_compatible :=
  core_signal & is.finite(core_mass_error_ppm) &
    abs(core_mass_error_ppm) <= MASS_COMPATIBILITY_PPM
]
blank_sample[, core_supported_peak :=
  core_mass_compatible &
    core_shape %in% c("STRONG_SCREENING_SHAPE", "MODERATE_SCREENING_SHAPE")
]
blank_sample[, broad_only_signal := broad_signal & !core_signal]
blank_sample[, broad_only_mass_compatible :=
  broad_only_signal & is.finite(broad_mass_error_ppm) &
    abs(broad_mass_error_ppm) <= MASS_COMPATIBILITY_PPM
]
blank_sample[, core_signal_unresolved := core_mass_compatible & !core_supported_peak]
blank_sample[, core_signal_mass_incompatible := core_signal & !core_mass_compatible]

# A zero-signal trace can still carry an arbitrary first-scan apex location.
# Mask offsets unless the relevant window contains a non-zero target-m/z signal.
blank_sample[core_signal == FALSE, core_apex_offset_seconds := NA_real_]
blank_sample[broad_signal == FALSE, broad_apex_offset_seconds := NA_real_]

blank_sample[, blank_sample_interpretation := data.table::fifelse(
  core_supported_peak,
  "Core-window mass-compatible signal with moderate/strong EIC shape",
  data.table::fifelse(
    core_signal_unresolved,
    "Core-window mass-compatible ion signal; chromatographic shape unresolved",
    data.table::fifelse(
      core_signal_mass_incompatible,
      "Core-window signal present but apex mass error exceeds 10 ppm or is unavailable",
      data.table::fifelse(
        broad_only_mass_compatible,
        "Broad-only displaced mass-compatible signal; not a core-window Blank peak",
        data.table::fifelse(
          broad_only_signal,
          "Broad-only displaced signal without adequate mass compatibility",
          "No target-m/z signal in tested Blank windows"
        )
      )
    )
  )
)]

blank_sample <- merge(
  blank_sample,
  bio_agg[, .(feature_id, median_bio_eic_max_intensity)],
  by = "feature_id",
  all.x = TRUE,
  sort = FALSE
)
blank_sample[, core_blank_to_bio_median_eic_max_ratio := data.table::fifelse(
  core_signal & is.finite(median_bio_eic_max_intensity) & median_bio_eic_max_intensity > 0,
  core_intensity / median_bio_eic_max_intensity,
  NA_real_
)]
blank_sample[, broad_blank_to_bio_median_eic_max_ratio := data.table::fifelse(
  broad_signal & is.finite(median_bio_eic_max_intensity) & median_bio_eic_max_intensity > 0,
  broad_intensity / median_bio_eic_max_intensity,
  NA_real_
)]

blank_agg <- blank_sample[, .(
  n_blank_core_any_signal = sum(core_signal, na.rm = TRUE),
  n_blank_core_mass_compatible = sum(core_mass_compatible, na.rm = TRUE),
  n_blank_core_supported_peak = sum(core_supported_peak, na.rm = TRUE),
  n_blank_broad_any_signal = sum(broad_signal, na.rm = TRUE),
  n_blank_broad_only_signal = sum(broad_only_signal, na.rm = TRUE),
  n_blank_broad_only_mass_compatible = sum(broad_only_mass_compatible, na.rm = TRUE),
  max_blank_core_intensity = safe_max(core_intensity[core_signal]),
  max_blank_broad_intensity = safe_max(broad_intensity[broad_signal]),
  max_abs_blank_broad_apex_offset = safe_max(abs(broad_apex_offset_seconds[broad_signal]))
), by = feature_id]

blank_lists <- blank_sample[, .(
  blank_core_signal_sample_ids = collapse_unique(sample_id[core_signal]),
  blank_core_mass_compatible_sample_ids = collapse_unique(sample_id[core_mass_compatible]),
  blank_core_supported_sample_ids = collapse_unique(sample_id[core_supported_peak]),
  blank_broad_only_sample_ids = collapse_unique(sample_id[broad_only_signal])
), by = feature_id]

# ======================== 6. OPTIONAL STAGE13 TIER UPDATE =====================

corrected_tier <- data.table::data.table(
  feature_id = character(),
  corrected_prioritization_tier = character(),
  corrected_blank_evidence_status = character(),
  corrected_abs_ppm_error = numeric(),
  corrected_review_rows = integer()
)

if (file.exists(CORRECTED_CANDIDATE_FILE)) {
  corr <- data.table::fread(
    CORRECTED_CANDIDATE_FILE,
    data.table = TRUE,
    check.names = FALSE,
    na.strings = c("", "NA", "NaN")
  )
  assert_columns(
    corr,
    c("feature_id", "prioritization_tier", "blank_evidence_status", "abs_ppm_error"),
    "Stage13 corrected candidate review"
  )
  corr[, abs_ppm_error := safe_num(abs_ppm_error)]
  corrected_tier <- corr[, .(
    corrected_prioritization_tier = collapse_unique(prioritization_tier),
    corrected_blank_evidence_status = collapse_unique(blank_evidence_status),
    corrected_abs_ppm_error = safe_min(abs_ppm_error),
    corrected_review_rows = .N
  ), by = feature_id]
  log_msg(
    "Stage13 corrected candidate review merged | rows=", nrow(corr),
    " | unique features=", data.table::uniqueN(corr$feature_id)
  )
} else {
  log_msg("Optional Stage13 corrected review not found; Stage14 tiers retained.")
}

# ======================== 7. FEATURE-LEVEL CONSOLIDATION ======================

summary_extra <- candidate_summary[, .(
  feature_id,
  n_bio_m1_signal_at_mono_apex,
  n_bio_m1_apex_within_2s,
  median_m1_to_m0_ratio_at_apex,
  spearman_rho_eic_auc_vs_xcms_into,
  n_samples_for_eic_xcms_correlation,
  chromatographic_support_class,
  identity_interpretation
)]

feature <- merge(targets, bio_agg, by = "feature_id", all.x = TRUE, sort = FALSE)
feature <- merge(feature, bio20_agg, by = "feature_id", all.x = TRUE, sort = FALSE)
feature <- merge(feature, blank_agg, by = "feature_id", all.x = TRUE, sort = FALSE)
feature <- merge(feature, blank_lists, by = "feature_id", all.x = TRUE, sort = FALSE)
feature <- merge(feature, summary_extra, by = "feature_id", all.x = TRUE, sort = FALSE)
isotope_extra <- isotope_raw[, .(feature_id, isotope_interpretation)]
feature <- merge(feature, isotope_extra, by = "feature_id", all.x = TRUE, sort = FALSE)
feature <- merge(feature, corrected_tier, by = "feature_id", all.x = TRUE, sort = FALSE)

count_cols <- c(
  "n_bio_samples", "n_bio_eic_signal_10ppm", "n_bio_eic_signal_20ppm",
  "n_bio_strong_shape_10ppm", "n_bio_moderate_shape_10ppm",
  "n_bio_m1_signal_at_mono_apex", "n_bio_m1_apex_within_2s",
  "n_blank_core_any_signal", "n_blank_core_mass_compatible",
  "n_blank_core_supported_peak", "n_blank_broad_any_signal",
  "n_blank_broad_only_signal", "n_blank_broad_only_mass_compatible"
)
for (cc in intersect(count_cols, names(feature))) {
  feature[is.na(get(cc)), (cc) := 0L]
  feature[, (cc) := as.integer(get(cc))]
}

feature[, bio_shape_supported_n :=
  n_bio_strong_shape_10ppm + n_bio_moderate_shape_10ppm
]
feature[, blank_core_to_bio_eic_max_ratio := data.table::fifelse(
  is.finite(median_bio_eic_max_intensity) & median_bio_eic_max_intensity > 0,
  max_blank_core_intensity / median_bio_eic_max_intensity,
  NA_real_
)]
feature[, effective_prioritization_tier := data.table::fifelse(
  !is.na(corrected_prioritization_tier) & nzchar(corrected_prioritization_tier),
  corrected_prioritization_tier,
  prioritization_tier
)]
feature[, tier_source := data.table::fifelse(
  !is.na(corrected_prioritization_tier) & nzchar(corrected_prioritization_tier),
  "Stage13 post-run corrected review",
  "Stage14 candidate input tier"
)]

feature[, corrected_blank_evidence_class := data.table::fifelse(
  n_blank_core_supported_peak > 0,
  "CORE_BLANK_PEAK_SUPPORTED",
  data.table::fifelse(
    n_blank_core_mass_compatible > 0,
    "CORE_BLANK_ION_SIGNAL_UNRESOLVED",
    data.table::fifelse(
      n_blank_core_any_signal > 0,
      "CORE_BLANK_NONCOMPATIBLE_OR_UNRESOLVED_SIGNAL",
      data.table::fifelse(
        n_blank_broad_only_mass_compatible > 0,
        "BROAD_ONLY_DISPLACED_MASS_COMPATIBLE_SIGNAL",
        data.table::fifelse(
          n_blank_broad_only_signal > 0,
          "BROAD_ONLY_DISPLACED_NONCOMPATIBLE_SIGNAL",
          "NO_TARGET_MZ_SIGNAL_IN_TESTED_BLANK_WINDOWS"
        )
      )
    )
  )
)]

feature[, feature_disposition := data.table::fifelse(
  n_bio_eic_signal_10ppm < 10,
  "HOLD_OR_EXPLORATORY_LOW_BIOLOGICAL_EIC_PREVALENCE",
  data.table::fifelse(
    best_abs_ppm_error > 10,
    "EXPLORATORY_MASS_MATCH_ONLY",
    data.table::fifelse(
      corrected_blank_evidence_class %in% c(
        "CORE_BLANK_PEAK_SUPPORTED", "CORE_BLANK_ION_SIGNAL_UNRESOLVED"
      ),
      "RETAIN_WITH_CORE_BLANK_CAUTION",
      data.table::fifelse(
        grepl("^BROAD_ONLY", corrected_blank_evidence_class),
        "RETAIN_WITH_DISPLACED_BROAD_WINDOW_CAVEAT",
        data.table::fifelse(
          bio_shape_supported_n >= SHAPE_SUPPORT_MIN_N,
          "RETAIN_AS_CHROMATOGRAPHICALLY_SUPPORTED_MS1_CANDIDATE",
          "RETAIN_AS_SIGNAL_SUPPORTED_BUT_SHAPE_LIMITED"
        )
      )
    )
  )
)]

feature[, pathway_group := data.table::fifelse(
  compound_candidates %in% c("NAD+", "NADH"),
  "Direct NAD redox pool",
  data.table::fifelse(
    compound_candidates %in% c("NADP+", "NADPH"),
    "Phosphorylated NAD redox pool",
    data.table::fifelse(
      compound_candidates %in% c(
        "NMN", "NAM", "NR", "Nicotinic acid mononucleotide",
        "Nicotinic acid; Picolinic acid"
      ),
      "NAD biosynthesis and salvage",
      data.table::fifelse(
        compound_candidates %in% c(
          "N1-Methylnicotinamide", "N1-Methyl-2-pyridone-5-carboxamide; N1-Methyl-4-pyridone-3-carboxamide",
          "ADP-ribose"
        ),
        "NAD catabolism and turnover",
        data.table::fifelse(
          compound_candidates == "AMP",
          "Adjacent nucleotide metabolism",
          "Tryptophan-kynurenine pathway context"
        )
      )
    )
  )
)]

feature[, blank_intensity_subtracted := FALSE]
feature[, feature_deleted := FALSE]

feature_out_cols <- c(
  "feature_id", "compound_candidates", "formula_candidates", "pathway_candidates",
  "pathway_group", "adducts", "target_mz", "observed_mz_median",
  "best_abs_ppm_error", "effective_prioritization_tier", "tier_source",
  "n_bio_eic_signal_10ppm", "n_bio_eic_signal_20ppm",
  "n_bio_strong_shape_10ppm", "n_bio_moderate_shape_10ppm",
  "bio_shape_supported_n", "median_bio_eic_snr", "median_bio_eic_fwhm_seconds",
  "median_bio_apex_mass_error_ppm", "n_bio_m1_signal_at_mono_apex",
  "n_bio_m1_apex_within_2s", "median_m1_to_m0_ratio_at_apex",
  "n_blank_core_any_signal", "n_blank_core_mass_compatible",
  "n_blank_core_supported_peak", "n_blank_broad_any_signal",
  "n_blank_broad_only_signal", "n_blank_broad_only_mass_compatible",
  "max_blank_core_intensity", "max_blank_broad_intensity",
  "max_abs_blank_broad_apex_offset", "median_bio_eic_max_intensity",
  "blank_core_to_bio_eic_max_ratio", "spearman_rho_eic_auc_vs_xcms_into",
  "chromatographic_support_class", "identity_interpretation", "isotope_interpretation",
  "corrected_blank_evidence_class",
  "blank_core_signal_sample_ids", "blank_core_mass_compatible_sample_ids",
  "blank_core_supported_sample_ids", "blank_broad_only_sample_ids",
  "feature_disposition", "blank_intensity_subtracted", "feature_deleted"
)
feature_cols_use <- intersect(feature_out_cols, names(feature))
feature_out <- feature[, ..feature_cols_use]

write_csv(
  feature_out,
  file.path(OUT_DIR, "02_FEATURE_LEVEL_CONSOLIDATION", "FIG1_NAD_FEATURE_EVIDENCE_CONSOLIDATED.csv")
)

# ======================= 8. ADDUCT-PAIR CONSOLIDATION =========================

pair_feature <- feature[, .(
  feature_id,
  corrected_blank_evidence_class,
  n_blank_core_any_signal,
  n_blank_core_supported_peak,
  n_blank_broad_only_signal,
  n_bio_eic_signal_10ppm,
  bio_shape_supported_n,
  best_abs_ppm_error
)]

pair1 <- data.table::copy(pair_feature)
data.table::setnames(
  pair1,
  old = names(pair1),
  new = paste0(names(pair1), "_1")
)
pair2 <- data.table::copy(pair_feature)
data.table::setnames(
  pair2,
  old = names(pair2),
  new = paste0(names(pair2), "_2")
)

pair <- merge(
  adduct_raw,
  pair1,
  by.x = "feature_id_1",
  by.y = "feature_id_1",
  all.x = TRUE,
  sort = FALSE
)
pair <- merge(
  pair,
  pair2,
  by.x = "feature_id_2",
  by.y = "feature_id_2",
  all.x = TRUE,
  sort = FALSE
)

pair[, pair_high_concordance_supportive_only :=
  n_biological_samples_with_both_eic_signals >= PAIR_MIN_BOTH_SAMPLES &
    median_abs_aligned_apex_rt_difference_seconds <= PAIR_MEDIAN_RT_MAX_SECONDS &
    q90_abs_aligned_apex_rt_difference_seconds <= PAIR_Q90_RT_MAX_SECONDS &
    spearman_rho_between_adduct_eic_auc >= PAIR_MIN_EIC_AUC_RHO
]

pair[, pair_rt_coelution_correlation_limited :=
  n_biological_samples_with_both_eic_signals >= PAIR_MIN_BOTH_SAMPLES &
    median_abs_aligned_apex_rt_difference_seconds <= PAIR_MEDIAN_RT_MAX_SECONDS &
    q90_abs_aligned_apex_rt_difference_seconds <= PAIR_Q90_RT_MAX_SECONDS &
    spearman_rho_between_adduct_eic_auc < PAIR_MIN_EIC_AUC_RHO
]

pair[, pair_blank_evidence_class := data.table::fifelse(
  corrected_blank_evidence_class_1 %in% c(
    "CORE_BLANK_PEAK_SUPPORTED", "CORE_BLANK_ION_SIGNAL_UNRESOLVED"
  ) | corrected_blank_evidence_class_2 %in% c(
    "CORE_BLANK_PEAK_SUPPORTED", "CORE_BLANK_ION_SIGNAL_UNRESOLVED"
  ),
  "PAIR_HAS_CORE_BLANK_CAUTION",
  data.table::fifelse(
    grepl("^BROAD_ONLY", corrected_blank_evidence_class_1) |
      grepl("^BROAD_ONLY", corrected_blank_evidence_class_2),
    "PAIR_HAS_DISPLACED_BROAD_WINDOW_CAVEAT",
    "NO_TARGET_MZ_BLANK_SIGNAL_IN_PAIR"
  )
)]

pair[, pair_direct_NAD_core_pass :=
  compound %in% c("NAD+", "NADH") &
    pair_high_concordance_supportive_only &
    best_abs_ppm_error_1 <= 5 & best_abs_ppm_error_2 <= 5 &
    n_bio_eic_signal_10ppm_1 >= BIOLOGICAL_PREVALENCE_MIN_N &
    n_bio_eic_signal_10ppm_2 >= BIOLOGICAL_PREVALENCE_MIN_N &
    bio_shape_supported_n_1 >= SHAPE_SUPPORT_MIN_N &
    bio_shape_supported_n_2 >= SHAPE_SUPPORT_MIN_N &
    n_blank_core_any_signal_1 == 0 & n_blank_core_any_signal_2 == 0
]

write_csv(
  pair,
  file.path(OUT_DIR, "04_ADDUCT_PAIR_CONSOLIDATION", "FIG1_NAD_ADDUCT_PAIR_EVIDENCE_CONSOLIDATED.csv")
)

write_csv(
  pair[pair_direct_NAD_core_pass == TRUE],
  file.path(OUT_DIR, "04_ADDUCT_PAIR_CONSOLIDATION", "FIG1_DIRECT_NAD_REDOX_ADDUCT_PAIR_EVIDENCE.csv")
)

# ======================= 9. COMPOUND-LEVEL CONSOLIDATION ======================

pair_agg <- pair[, .(
  n_adduct_pairs = .N,
  n_high_concordance_adduct_pairs = sum(pair_high_concordance_supportive_only, na.rm = TRUE),
  n_rt_coelution_corr_limited_pairs = sum(pair_rt_coelution_correlation_limited, na.rm = TRUE),
  best_pair_median_rt_difference_s = safe_min(median_abs_aligned_apex_rt_difference_seconds),
  max_pair_q90_rt_difference_s = safe_max(q90_abs_aligned_apex_rt_difference_seconds),
  pair_eic_auc_rho_max = safe_max(spearman_rho_between_adduct_eic_auc),
  pair_blank_flags = collapse_unique(pair_blank_evidence_class)
), by = .(compound_candidates = compound)]

compound <- feature[, .(
  pathway_group = pathway_group[1],
  n_features = data.table::uniqueN(feature_id),
  feature_ids = collapse_unique(feature_id),
  adducts = collapse_unique(adducts),
  best_abs_ppm_error = safe_min(best_abs_ppm_error),
  max_bio_eic_signal_n = safe_max(n_bio_eic_signal_10ppm),
  min_bio_eic_signal_n = safe_min(n_bio_eic_signal_10ppm),
  n_features_with_ge80_bio_signal = sum(n_bio_eic_signal_10ppm >= BIOLOGICAL_PREVALENCE_MIN_N),
  n_features_with_shape_support_ge10 = sum(bio_shape_supported_n >= SHAPE_SUPPORT_MIN_N),
  max_shape_supported_samples = safe_max(bio_shape_supported_n),
  max_m1_coelution_n = safe_max(n_bio_m1_apex_within_2s),
  n_features_with_core_blank_signal = sum(n_blank_core_mass_compatible > 0),
  n_features_with_core_blank_supported_peak = sum(n_blank_core_supported_peak > 0),
  n_features_with_broad_only_signal = sum(n_blank_broad_only_signal > 0),
  n_features_no_blank_signal = sum(
    corrected_blank_evidence_class == "NO_TARGET_MZ_SIGNAL_IN_TESTED_BLANK_WINDOWS"
  ),
  max_blank_core_to_bio_ratio = safe_max(blank_core_to_bio_eic_max_ratio),
  max_eic_xcms_spearman_rho = safe_max(spearman_rho_eic_auc_vs_xcms_into),
  isomer_or_compound_ambiguity = grepl(";", compound_candidates[1], fixed = TRUE)
), by = .(compound_candidates)]

compound <- merge(
  compound,
  pair_agg,
  by = "compound_candidates",
  all.x = TRUE,
  sort = FALSE
)

compound[is.na(n_adduct_pairs), n_adduct_pairs := 0L]
compound[is.na(n_high_concordance_adduct_pairs), n_high_concordance_adduct_pairs := 0L]
compound[is.na(n_rt_coelution_corr_limited_pairs), n_rt_coelution_corr_limited_pairs := 0L]

primary_direct_pairs <- pair[
  pair_direct_NAD_core_pass == TRUE,
  .(primary_direct_NAD_adduct_pair = paste(feature_id_1, "+", feature_id_2, collapse = "; ")),
  by = compound
]
setnames(primary_direct_pairs, "compound", "compound_candidates")
compound <- merge(
  compound,
  primary_direct_pairs,
  by = "compound_candidates",
  all.x = TRUE,
  sort = FALSE
)
compound[is.na(primary_direct_NAD_adduct_pair), primary_direct_NAD_adduct_pair := ""]

compound[, compound_evidence_tier := "TIER_D_EXPLORATORY_OR_HOLD"]

# The direct NAD tier is based on the paired [M+H]+/[M+Na]+ feature-level
# criteria above, not on the mere presence of a compound annotation.
direct_compounds <- unique(pair[pair_direct_NAD_core_pass == TRUE, compound])
compound[compound_candidates %in% direct_compounds,
         compound_evidence_tier := "TIER_A_PRIMARY_DIRECT_NAD_POOL"]

compound[compound_evidence_tier == "TIER_D_EXPLORATORY_OR_HOLD" &
           best_abs_ppm_error > 10,
         compound_evidence_tier := "TIER_D_EXPLORATORY_MASS_MATCH"]

compound[compound_evidence_tier == "TIER_D_EXPLORATORY_OR_HOLD" &
           pathway_group == "Tryptophan-kynurenine pathway context" &
           n_features_with_core_blank_signal > 0,
         compound_evidence_tier := "TIER_D_ADJACENT_PATHWAY_WITH_CORE_BLANK_CAUTION"]

compound[compound_evidence_tier == "TIER_D_EXPLORATORY_OR_HOLD" &
           pathway_group == "Tryptophan-kynurenine pathway context" &
           n_features_with_broad_only_signal > 0,
         compound_evidence_tier := "TIER_D_ADJACENT_PATHWAY_WITH_DISPLACED_BLANK_CAVEAT"]

compound[compound_evidence_tier == "TIER_D_EXPLORATORY_OR_HOLD" &
           pathway_group == "Tryptophan-kynurenine pathway context",
         compound_evidence_tier := "TIER_D_ADJACENT_PATHWAY_CONTEXT"]

compound[compound_evidence_tier == "TIER_D_EXPLORATORY_OR_HOLD" &
           n_features_with_core_blank_signal > 0,
         compound_evidence_tier := "TIER_C_RETAIN_WITH_CORE_BLANK_CAUTION"]

compound[compound_evidence_tier == "TIER_D_EXPLORATORY_OR_HOLD" &
           n_features_with_broad_only_signal > 0 &
           n_features_with_shape_support_ge10 >= 1,
         compound_evidence_tier := "TIER_B_SUPPORTED_WITH_DISPLACED_BLANK_CAVEAT"]

compound[compound_evidence_tier == "TIER_D_EXPLORATORY_OR_HOLD" &
           best_abs_ppm_error <= 5 &
           n_features_with_ge80_bio_signal >= 1 &
           n_features_with_shape_support_ge10 >= 1 &
           n_high_concordance_adduct_pairs >= 1 &
           pathway_group != "Adjacent nucleotide metabolism",
         compound_evidence_tier := "TIER_B_SUPPORTIVE_NAD_PATHWAY_CANDIDATE"]

compound[compound_evidence_tier == "TIER_D_EXPLORATORY_OR_HOLD" &
           best_abs_ppm_error <= 5 &
           n_features_with_ge80_bio_signal >= 1 &
           n_features_with_shape_support_ge10 >= 1 &
           pathway_group == "NAD biosynthesis and salvage",
         compound_evidence_tier := "TIER_B_SUPPORTIVE_NAD_PATHWAY_CANDIDATE"]

compound[compound_evidence_tier == "TIER_D_EXPLORATORY_OR_HOLD" &
           best_abs_ppm_error <= 5 &
           n_features_with_ge80_bio_signal >= 1 &
           n_features_with_shape_support_ge10 >= 1 &
           pathway_group == "Adjacent nucleotide metabolism",
         compound_evidence_tier := "TIER_B_ADJACENT_NUCLEOTIDE_SUPPORT"]

compound[compound_evidence_tier == "TIER_D_EXPLORATORY_OR_HOLD" &
           best_abs_ppm_error <= 5 &
           n_features_with_ge80_bio_signal >= 1,
         compound_evidence_tier := "TIER_C_SIGNAL_PRESENT_SHAPE_LIMITED"]

compound[, compound_interpretation := "Exploratory or adjacent-pathway MS1 candidate; evidence is insufficient for primary NAD-pathway prioritization under current mass-accuracy, prevalence, shape and Blank-screen criteria."]

compound[compound_candidates %in% c("NAD+", "NADH"), compound_interpretation := "Primary direct NAD redox-pool candidate: the selected [M+H]+/[M+Na]+ pair has repeated 10-ppm EIC signal in 20/20 biological samples, mass error <=5 ppm, at least 10 shape-supported samples per feature, no target-m/z signal in either tested Blank window, and supportive adduct coelution/EIC-area concordance. MS1-level evidence only; no MS2 or authentic standard."]

compound[compound_candidates == "NADP+", compound_interpretation := "Secondary phosphorylated-NAD candidate. The FT13109/FT13386 pair is coeluting and area-concordant, but FT13386 has one weak broad-window-only Blank signal displaced by about 63.6 seconds (apex mass error about 8.8 ppm); neither feature has a core-window Blank hit. Retain with a displaced-background caveat."]

compound[compound_candidates == "NADPH", compound_interpretation := "Both candidate adduct features show biological EIC signal in 20/20 samples and a coeluting, area-concordant pair with no Blank target-m/z signal; however, neither feature reaches 10/20 strong-or-moderate shape-supported samples. Retain as shape-limited MS1 evidence."]

compound[compound_candidates == "NMN", compound_interpretation := "NMN-compatible features show 10-ppm EIC signal in 20/20 biological samples for three features and no target-m/z signal in either Blank window. FT05925 provides the clearest chromatographic support (16/20 moderate-shape screens); the FT05926/FT06503 pair coelutes but has moderate EIC-area correlation (rho about 0.50). Supportive, not confirmatory."]

compound[compound_candidates == "NAM", compound_interpretation := "NAM-compatible [M+H]+ features are detected in all biological samples but also show mass-compatible core-window ion traces in both Blanks, mostly with unresolved/weak peak shape. FT01180 [M+Na]+ has a moderate core Blank peak in one Blank but only 1/20 biological EIC signals. Retain with core-Blank caution; do not use as a clean primary candidate."]

compound[compound_candidates == "N1-Methylnicotinamide", compound_interpretation := "FT00986 has repeated biological EIC and moderate shape support, but mass-compatible core-window ion traces are present in both Blanks with unresolved/weak shape. Retain with core-Blank caution."]

compound[grepl("^N1-Methyl-2-pyridone", compound_candidates), compound_interpretation := "A [M+H]+/[M+Na]+ feature pair shows supportive coelution and high EIC-area concordance, but the [M+H]+ feature has core-window Blank ion traces in both Blanks. The annotation remains ambiguous between two positional isomers. Retain with Blank and isomer-identity caveats."]

compound[compound_candidates == "Nicotinic acid mononucleotide", compound_interpretation := "Two adduct features show repeated biological EIC signal, moderate/strong shape support, no target-m/z signal in either Blank window, and supportive coelution/area concordance. Retain as a supportive NAD biosynthesis/salvage candidate; MS1 only."]

compound[compound_candidates == "ADP-ribose", compound_interpretation := "The principal [M+H]+/[M+Na]+ pair has repeated biological EIC signal, shape support, no target-m/z signal in either Blank window and supportive coelution/area concordance. Retain as a supportive NAD-turnover candidate; MS1 only."]

compound[compound_candidates == "AMP", compound_interpretation := "AMP-associated adduct features show repeated biological EIC signal, shape support and a highly concordant [M+H]+/[M+Na]+ pair without target-m/z Blank hits. Treat as adjacent nucleotide-pathway context, not a direct NAD-pool measurement."]

compound[compound_candidates == "NR", compound_interpretation := "One feature shows 20/20 biological EIC signal and good exact-mass compatibility, but chromatographic shape support is limited and the second feature is weak. Retain as exploratory precursor evidence."]

compound[compound_candidates == "Tryptophan", compound_interpretation := "Tryptophan is retained only as adjacent tryptophan-kynurenine pathway context. Its Blank signal is broad-window-only and displaced from the core RT window; it is not a direct NAD-pool candidate."]

compound_out_cols <- c(
  "compound_candidates", "pathway_group", "n_features", "feature_ids", "adducts",
  "best_abs_ppm_error", "max_bio_eic_signal_n", "min_bio_eic_signal_n",
  "n_features_with_ge80_bio_signal", "n_features_with_shape_support_ge10",
  "max_shape_supported_samples", "max_m1_coelution_n",
  "n_features_with_core_blank_signal", "n_features_with_core_blank_supported_peak",
  "n_features_with_broad_only_signal", "n_features_no_blank_signal",
  "n_adduct_pairs", "n_high_concordance_adduct_pairs",
  "n_rt_coelution_corr_limited_pairs", "best_pair_median_rt_difference_s",
  "max_pair_q90_rt_difference_s", "pair_eic_auc_rho_max",
  "primary_direct_NAD_adduct_pair", "isomer_or_compound_ambiguity",
  "compound_evidence_tier", "compound_interpretation"
)
compound_cols_use <- intersect(compound_out_cols, names(compound))
compound_out <- compound[, ..compound_cols_use]

core_names <- c(
  "NAD+", "NADH", "NADP+", "NADPH", "NMN", "NAM", "NR",
  "Nicotinic acid mononucleotide", "N1-Methylnicotinamide",
  "N1-Methyl-2-pyridone-5-carboxamide; N1-Methyl-4-pyridone-3-carboxamide",
  "ADP-ribose", "AMP"
)
core_compound_out <- compound_out[compound_candidates %in% core_names]

write_csv(
  compound_out,
  file.path(OUT_DIR, "03_COMPOUND_LEVEL_CONSOLIDATION", "FIG1_NAD_CANDIDATE_EVIDENCE_CONSOLIDATED_BY_COMPOUND.csv")
)
write_csv(
  core_compound_out,
  file.path(OUT_DIR, "03_COMPOUND_LEVEL_CONSOLIDATION", "FIG1_NAD_CORE_CANDIDATE_DECISIONS.csv")
)

# ======================= 10. BLANK DECISION LOG AND MATRICES ==================

blank_sample_out <- data.table::copy(blank_sample)
blank_sample_out[, `:=`(
  core_blank_to_bio_median_eic_max_ratio = core_blank_to_bio_median_eic_max_ratio,
  broad_blank_to_bio_median_eic_max_ratio = broad_blank_to_bio_median_eic_max_ratio
)]

write_csv(
  blank_sample_out,
  file.path(OUT_DIR, "01_BLANK_EVIDENCE", "FIG1_BLANK_EVIDENCE_BY_SAMPLE_FEATURE.csv")
)

blank_class_counts <- feature[, .(
  n_unique_features = .N
), by = corrected_blank_evidence_class]
write_csv(
  blank_class_counts,
  file.path(OUT_DIR, "01_BLANK_EVIDENCE", "FIG1_BLANK_FEATURE_CLASSIFICATION_COUNTS.csv")
)

blank_decision <- feature[, .(
  feature_id, compound_candidates, adducts, best_abs_ppm_error,
  n_bio_eic_signal_10ppm, n_blank_core_any_signal,
  n_blank_core_mass_compatible, n_blank_core_supported_peak,
  n_blank_broad_only_signal, corrected_blank_evidence_class,
  feature_disposition, blank_intensity_subtracted, feature_deleted
)]
blank_decision[, decision_rationale := data.table::fifelse(
  grepl("CORE_BLANK", corrected_blank_evidence_class),
  "Core-window mass-compatible Blank signal detected; retained with caution; no subtraction or deletion.",
  data.table::fifelse(
    grepl("^BROAD_ONLY", corrected_blank_evidence_class),
    "Broad-window-only displaced signal; not treated as target-specific core Blank contamination; retained with caveat.",
    "No target-m/z ion detected in tested Blank windows; retained for downstream review."
  )
)]
write_csv(
  blank_decision,
  file.path(OUT_DIR, "01_BLANK_EVIDENCE", "FIG1_BLANK_CORRECTION_DECISION_LOG.csv")
)

# EIC AUC and XCMS intensity matrices are kept separate. No imputation is done.
eic_auc_matrix <- data.table::dcast(
  bio10,
  sample_id + group ~ feature_id,
  value.var = "eic_auc_baseline_corrected"
)
xcms_matrix <- data.table::dcast(
  bio10,
  sample_id + group ~ feature_id,
  value.var = "xcms_feature_into"
)

write_csv(
  eic_auc_matrix,
  file.path(OUT_DIR, "05_INTENSITY_MATRICES", "FIG1_NAD_EIC_AUC_MATRIX_SAMPLE_BY_FEATURE.csv")
)
write_csv(
  xcms_matrix,
  file.path(OUT_DIR, "05_INTENSITY_MATRICES", "FIG1_NAD_XCMS_INTENSITY_MATRIX_SAMPLE_BY_FEATURE.csv")
)

# =============================== 11. COUNTS ===================================

blank_signal_summary <- data.table::data.table(
  metric = c(
    "blank_core_sample_feature_rows",
    "blank_core_signal_rows",
    "blank_core_mass_compatible_rows_abs_error_le10ppm",
    "blank_core_shape_supported_mass_compatible_rows",
    "blank_core_unique_features_with_mass_compatible_signal",
    "blank_broad_sample_feature_rows",
    "blank_broad_signal_rows",
    "blank_broad_only_signal_rows",
    "blank_broad_only_unique_features_any_core_status",
    "blank_broad_only_unique_features_without_any_core_signal"
  ),
  value = c(
    nrow(blank_core),
    sum(blank_sample$core_signal, na.rm = TRUE),
    sum(blank_sample$core_mass_compatible, na.rm = TRUE),
    sum(blank_sample$core_supported_peak, na.rm = TRUE),
    data.table::uniqueN(blank_sample[core_mass_compatible == TRUE, feature_id]),
    nrow(blank_broad),
    sum(blank_sample$broad_signal, na.rm = TRUE),
    sum(blank_sample$broad_only_signal, na.rm = TRUE),
    data.table::uniqueN(blank_sample[broad_only_signal == TRUE, feature_id]),
    data.table::uniqueN(blank_sample[
      broad_only_signal == TRUE &
        !(feature_id %in% blank_sample[core_signal == TRUE, unique(feature_id)]),
      feature_id
    ])
  )
)

write_csv(
  blank_signal_summary,
  file.path(OUT_DIR, "01_BLANK_EVIDENCE", "FIG1_BLANK_SIGNAL_SUMMARY.csv")
)

compound_tier_counts <- compound_out[, .(
  n_compound_annotation_groups = .N,
  compound_labels = collapse_unique(compound_candidates)
), by = compound_evidence_tier]
write_csv(
  compound_tier_counts,
  file.path(OUT_DIR, "03_COMPOUND_LEVEL_CONSOLIDATION", "FIG1_COMPOUND_EVIDENCE_TIER_COUNTS.csv")
)

stage_summary <- data.table::data.table(
  metric = c(
    "n_samples_total", "n_biological_samples", "n_blank_samples",
    "n_unique_features_reviewed", "n_unique_compound_annotation_groups",
    "n_candidate_features_with_ge10_bio_eic_signals_10ppm",
    "n_candidate_features_with_ge10_bio_eic_signals_20ppm",
    "n_blank_core_signal_sample_feature_rows",
    "n_blank_core_mass_compatible_rows_abs_error_le10ppm",
    "n_blank_core_supported_peak_rows",
    "n_unique_features_with_core_blank_ion_signal",
    "n_unique_features_with_core_blank_supported_peak",
    "n_blank_broad_only_signal_rows",
    "n_unique_features_with_any_broad_only_signal",
    "n_unique_features_with_broad_only_signal_and_no_core_signal_in_either_blank",
    "n_unique_adduct_pairs_reviewed", "n_high_concordance_adduct_pairs",
    "n_rt_coelution_pairs_with_limited_eic_auc_correlation",
    "n_direct_NAD_redox_pairs_meeting_primary_screen"
  ),
  value = c(
    all_samples,
    length(bio_ids),
    length(blank_ids),
    n_features,
    data.table::uniqueN(feature$compound_candidates),
    sum(feature$n_bio_eic_signal_10ppm >= 10, na.rm = TRUE),
    sum(feature$n_bio_eic_signal_20ppm >= 10, na.rm = TRUE),
    sum(blank_sample$core_signal, na.rm = TRUE),
    sum(blank_sample$core_mass_compatible, na.rm = TRUE),
    sum(blank_sample$core_supported_peak, na.rm = TRUE),
    sum(feature$n_blank_core_mass_compatible > 0, na.rm = TRUE),
    sum(feature$n_blank_core_supported_peak > 0, na.rm = TRUE),
    sum(blank_sample$broad_only_signal, na.rm = TRUE),
    data.table::uniqueN(blank_sample[broad_only_signal == TRUE, feature_id]),
    data.table::uniqueN(blank_sample[
      broad_only_signal == TRUE &
        !(feature_id %in% blank_sample[core_signal == TRUE, unique(feature_id)]),
      feature_id
    ]),
    nrow(pair),
    sum(pair$pair_high_concordance_supportive_only, na.rm = TRUE),
    sum(pair$pair_rt_coelution_correlation_limited, na.rm = TRUE),
    sum(pair$pair_direct_NAD_core_pass, na.rm = TRUE)
  )
)

write_csv(
  stage_summary,
  file.path(OUT_DIR, "07_REPORT", "FIG1_STAGE141_SUMMARY.csv")
)

# ================================ 12. FIGURES ================================

# Figure 1: core and broad-window Blank evidence by feature and Blank sample.
blank_plot <- data.table::copy(blank_sample)
blank_plot[, feature_order := match(feature_id, sort(unique(feature_id)))]
blank_plot[, blank_window := paste0(sample_id, " ", ifelse(core_signal, "core", "core"))]
blank_plot[, core_value := data.table::fifelse(
  core_supported_peak, 2,
  data.table::fifelse(core_signal, 1, 0)
)]
blank_plot[, broad_only_value := data.table::fifelse(broad_only_mass_compatible, 1, 0)]
feature_order <- sort(unique(blank_plot$feature_id))
blank_mat <- matrix(0, nrow = length(feature_order), ncol = 4)
rownames(blank_mat) <- feature_order
colnames(blank_mat) <- c("Blank1 core", "Blank2 core", "Blank1 broad-only", "Blank2 broad-only")
for (i in seq_len(nrow(blank_plot))) {
  fid <- blank_plot$feature_id[i]
  sid <- blank_plot$sample_id[i]
  col_core <- if (sid == blank_ids[1]) 1 else 2
  col_broad <- if (sid == blank_ids[1]) 3 else 4
  blank_mat[fid, col_core] <- blank_plot$core_value[i]
  blank_mat[fid, col_broad] <- blank_plot$broad_only_value[i]
}

pdf(
  file.path(OUT_DIR, "06_FIGURES", "FIG1_BLANK_WINDOW_EVIDENCE_OVERVIEW.pdf"),
  width = 9,
  height = 13
)
par(mar = c(5, 8, 3, 2))
image(
  x = seq_len(ncol(blank_mat)),
  y = seq_len(nrow(blank_mat)),
  z = t(blank_mat[nrow(blank_mat):1, , drop = FALSE]),
  axes = FALSE,
  xlab = "Blank sample and extraction window",
  ylab = "Candidate feature",
  main = "Targeted Blank evidence (10 ppm)"
)
axis(1, at = seq_len(ncol(blank_mat)), labels = colnames(blank_mat), las = 2, cex.axis = 0.8)
axis(2, at = seq_len(nrow(blank_mat)), labels = rev(rownames(blank_mat)), las = 2, cex.axis = 0.55)
box()
dev.off()

# Figure 2: number of shape-supported features by compound annotation group.
plot_compound <- compound_out[order(compound_evidence_tier, compound_candidates)]
pdf(
  file.path(OUT_DIR, "06_FIGURES", "FIG1_COMPOUND_LEVEL_NAD_EVIDENCE_OVERVIEW.pdf"),
  width = 11,
  height = 8
)
par(mar = c(5, 12, 3, 2))
barplot(
  plot_compound$n_features_with_shape_support_ge10,
  names.arg = plot_compound$compound_candidates,
  horiz = TRUE,
  las = 1,
  cex.names = 0.65,
  xlab = "Number of features with >=10 biological shape-supported samples",
  main = "Compound-level NAD/pathway MS1 evidence"
)
dev.off()

# ================================ 13. REPORT ================================

core_blank_unresolved <- feature[
  corrected_blank_evidence_class == "CORE_BLANK_ION_SIGNAL_UNRESOLVED",
  .(feature_id, compound_candidates, n_blank_core_mass_compatible)
]
core_blank_supported <- feature[
  corrected_blank_evidence_class == "CORE_BLANK_PEAK_SUPPORTED",
  .(feature_id, compound_candidates, n_blank_core_supported_peak)
]
broad_only_features <- feature[
  n_blank_broad_only_signal > 0,
  .(feature_id, compound_candidates, n_blank_broad_only_signal,
    n_blank_broad_only_mass_compatible, max_abs_blank_broad_apex_offset)
]

direct_pair_report <- pair[pair_direct_NAD_core_pass == TRUE, .(
  compound,
  feature_id_1, adduct_1, best_abs_ppm_error_1,
  n_bio_eic_signal_10ppm_1, bio_shape_supported_n_1,
  feature_id_2, adduct_2, best_abs_ppm_error_2,
  n_bio_eic_signal_10ppm_2, bio_shape_supported_n_2,
  median_abs_aligned_apex_rt_difference_seconds,
  q90_abs_aligned_apex_rt_difference_seconds,
  spearman_rho_between_adduct_eic_auc
)]

report_lines <- c(
  "Stage 1.3.2.2.1.4.1 - Post-run Blank Correction and NAD Candidate Evidence Consolidation (v1.0.1)",
  paste0("Generated: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  "",
  "SCOPE",
  "This is a post-run reanalysis of the completed Stage 1.3.2.2.1.4 EIC metrics.",
  "No mzML files were reread and no XCMS processing was rerun.",
  "No numeric Blank subtraction, feature deletion or missing-value imputation was performed.",
  "",
  "INPUTS",
  paste0("Stage14 directory: ", STAGE14_DIR),
  paste0("Stage13 corrected candidate review available: ", file.exists(CORRECTED_CANDIDATE_FILE)),
  paste0("Samples: ", all_samples, " (biological=", length(bio_ids), "; Blank=", length(blank_ids), ")"),
  paste0("Unique candidate features: ", n_features),
  paste0("Unique compound annotation groups: ", data.table::uniqueN(feature$compound_candidates)),
  "",
  "BLANK WINDOW CORRECTION",
  paste0("Core Blank feature-sample rows: ", nrow(blank_core)),
  paste0("Core-window target-m/z signals: ", sum(blank_sample$core_signal, na.rm = TRUE)),
  paste0("Core-window mass-compatible signals (abs apex error <=10 ppm): ", sum(blank_sample$core_mass_compatible, na.rm = TRUE)),
  paste0("Core-window mass-compatible signals with moderate/strong shape: ", sum(blank_sample$core_supported_peak, na.rm = TRUE)),
  paste0("Unique features with core mass-compatible Blank ion signal: ", sum(feature$n_blank_core_mass_compatible > 0, na.rm = TRUE)),
  paste0("Unique features with core Blank peak support: ", sum(feature$n_blank_core_supported_peak > 0, na.rm = TRUE)),
  paste0("Broad-only displaced signal rows: ", sum(blank_sample$broad_only_signal, na.rm = TRUE)),
  paste0("Unique features with any broad-only signal: ", data.table::uniqueN(blank_sample[broad_only_signal == TRUE, feature_id])),
  paste0("Unique features with broad-only signal and no core signal in either Blank: ", data.table::uniqueN(blank_sample[
    broad_only_signal == TRUE & !(feature_id %in% blank_sample[core_signal == TRUE, unique(feature_id)]), feature_id
  ])),
  "",
  "FEATURE-LEVEL BLANK CLASSES",
  paste0("No target-m/z signal in tested Blank windows: ", sum(feature$corrected_blank_evidence_class == "NO_TARGET_MZ_SIGNAL_IN_TESTED_BLANK_WINDOWS")),
  paste0("Core Blank ion signal, shape unresolved: ", sum(feature$corrected_blank_evidence_class == "CORE_BLANK_ION_SIGNAL_UNRESOLVED")),
  paste0("Core Blank peak supported: ", sum(feature$corrected_blank_evidence_class == "CORE_BLANK_PEAK_SUPPORTED")),
  paste0("Broad-only displaced mass-compatible signal: ", sum(feature$corrected_blank_evidence_class == "BROAD_ONLY_DISPLACED_MASS_COMPATIBLE_SIGNAL")),
  "",
  "INTERPRETATION OF IMPORTANT BLANK FINDINGS",
  "- FT01180 (NAM [M+Na]+) has one moderate-shape core Blank signal in Blank1, but only 1/20 biological EIC signals; it remains held from primary biological interpretation.",
  "- NAM [M+H]+ features FT00724/FT00725/FT00726 have mass-compatible core-window ion traces in both Blanks; most core-window shapes are unresolved/weak.",
  "- FT00986 (N1-methylnicotinamide) has core-window mass-compatible ion traces in both Blanks with unresolved/weak shape.",
  "- FT01340, annotated to two alternative N1-methyl-pyridone isomers, has core-window Blank ion traces in both Blanks; retain with Blank and isomer caveats.",
  "- FT13386 (NADP+ [M+Na]+) has one broad-only signal in Blank1 at an aligned offset of about -63.57 seconds, with apex mass error about 8.80 ppm and weak/unresolved shape; no core-window signal was detected.",
  "",
  "ADDUCT PAIR REVIEW",
  paste0("Unique [M+H]+/[M+Na]+ pairs reviewed: ", nrow(pair)),
  paste0("Pairs meeting high-concordance supportive screen: ", sum(pair$pair_high_concordance_supportive_only, na.rm = TRUE)),
  paste0("Pairs with RT coelution but lower EIC-AUC correlation: ", sum(pair$pair_rt_coelution_correlation_limited, na.rm = TRUE)),
  paste0("Direct NAD redox pairs meeting the primary screen: ", sum(pair$pair_direct_NAD_core_pass, na.rm = TRUE)),
  "",
  "PRIMARY DIRECT NAD REDOX PAIRS",
  capture.output(print(direct_pair_report)),
  "",
  "COMPOUND-LEVEL DECISIONS",
  capture.output(print(compound_out[, .(compound_candidates, compound_evidence_tier, feature_ids, n_high_concordance_adduct_pairs)])),
  "",
  "SCIENTIFIC LIMITATIONS",
  "1. Only two Blank files are available and the original Blank subtype is unspecified.",
  "2. Broad-window EICs are sensitivity checks; displaced signals may represent unrelated ions and are not treated as core-window contamination.",
  "3. Blank-to-biological intensity ratios are descriptive only; no subtraction is performed.",
  "4. No pooled QC samples are available; pooled-QC RSD cannot be estimated.",
  "5. No MS2 scans or authentic standards are available; all compound assignments remain MS1 exact-mass compatibility candidates.",
  "6. Isomeric compounds remain unresolved without orthogonal evidence.",
  "7. No absolute concentrations, NAD+/NADH molar ratio, metabolic flux or age-group differential testing is inferred.",
  "",
  "NEXT STEP",
  "Freeze the direct NAD+ and NADH paired-feature candidates for the aging comparison, retain secondary pathway candidates with their evidence flags, and perform Young-versus-Aged analysis only after checking sample metadata and biological design.",
  ""
)

writeLines(
  unlist(report_lines),
  con = file.path(OUT_DIR, "07_REPORT", "FIG1_STAGE141_FINAL_REPORT.txt"),
  useBytes = TRUE
)

policy_lines <- c(
  "BLANK CORRECTION POLICY - Stage 1.3.2.2.1.4.1",
  "",
  "This stage does not subtract Blank intensities from biological samples.",
  "The dataset contains only two Blank files and the source metadata does not specify whether they are solvent, extraction, tissue or process blanks.",
  "The two Blank files also show a pronounced RT-shift upper tail; broad-window-only signals can therefore represent displaced or unrelated ions.",
  "Accordingly, Blank evidence is retained as feature-level flags:",
  "- core-window mass-compatible ion signal;",
  "- core-window chromatographic peak support;",
  "- broad-window-only displaced signal;",
  "- no target-m/z signal in the tested windows.",
  "No feature is automatically deleted, no Blank intensity is subtracted, and no missing value is imputed.",
  "Blank-to-biological intensity ratios are descriptive only and must not be interpreted as validated contamination thresholds.",
  ""
)
writeLines(
  policy_lines,
  con = file.path(OUT_DIR, "07_REPORT", "FIG1_BLANK_CORRECTION_POLICY.txt"),
  useBytes = TRUE
)

# ================================ 14. AUDIT ===================================

input_audit <- data.table::data.table(
  input_id = c(
    "Stage14 targeted NAD feature table",
    "Stage14 EIC metrics",
    "Stage14 candidate summary",
    "Stage14 adduct-pair validation",
    "Stage14 isotope review",
    "Stage13 corrected candidate review"
  ),
  source_file = c(
    TARGET_FILE, METRICS_FILE, CANDIDATE_SUMMARY_FILE,
    ADDUCT_FILE, ISOTOPE_FILE, CORRECTED_CANDIDATE_FILE
  ),
  exists = c(
    file.exists(TARGET_FILE), file.exists(METRICS_FILE),
    file.exists(CANDIDATE_SUMMARY_FILE), file.exists(ADDUCT_FILE),
    file.exists(ISOTOPE_FILE), file.exists(CORRECTED_CANDIDATE_FILE)
  ),
  required = c(TRUE, TRUE, TRUE, TRUE, TRUE, FALSE)
)
write_csv(
  input_audit,
  file.path(OUT_DIR, "00_INPUT_AUDIT", "FIG1_STAGE141_INPUT_AUDIT.csv")
)

capture.output(
  utils::sessionInfo(),
  file = file.path(OUT_DIR, "07_REPORT", "R_SESSION_INFO.txt")
)

all_output_files <- list.files(
  OUT_DIR,
  recursive = TRUE,
  full.names = TRUE,
  include.dirs = FALSE
)
manifest <- data.table::data.table(
  file = substring(all_output_files, nchar(OUT_DIR) + 2L),
  size_bytes = file.info(all_output_files)$size,
  modified = as.character(file.info(all_output_files)$mtime)
)
write_csv(
  manifest,
  file.path(OUT_DIR, "07_REPORT", "OUTPUT_FILE_MANIFEST.csv")
)

log_msg("Feature-level rows exported: ", nrow(feature_out))
log_msg("Compound-level groups exported: ", nrow(compound_out))
log_msg("Adduct pairs exported: ", nrow(pair))
log_msg("Core Blank mass-compatible feature count: ", sum(feature$n_blank_core_mass_compatible > 0))
log_msg("Core Blank supported peak feature count: ", sum(feature$n_blank_core_supported_peak > 0))
log_msg("Direct NAD redox pairs meeting primary screen: ", sum(pair$pair_direct_NAD_core_pass))
log_msg("Stage completed successfully.")

cat("\nStage 1.3.2.2.1.4.1 completed.\n")
cat("Output directory:\n", OUT_DIR, "\n")
cat("No raw mzML files were reread; no Blank subtraction was performed.\n")
