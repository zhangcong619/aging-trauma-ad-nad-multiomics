###############################################################################
# Stage 1.3.2.2.1.5.2
# NADP(H) Redox-Pool Evidence Integration and Aging-Associated Pathway
# Interpretation
# Version: v1.0.3 PATCH 1 (Figure 2 facet-label repair)
#
# PURPOSE
# Integrate Stage 1.5.1 v1.0.2 outputs for four prespecified NADP(H)-related
# MS1 features in the MSV000087933 steady-state mouse-brain dataset.
#
# IMPORTANT INTERPRETATION BOUNDARIES
# 1. FT13109 [M+H]+ is the best-supported NADP+ MS1 candidate.
# 2. FT13135 [M+H]+ is the provisional NADPH-associated MS1 candidate; its
#    chromatographic shape support is limited.
# 3. FT13386 and FT13416 [M+Na]+ are secondary adduct evidence only.
# 4. Do not sum protonated and sodium-adduct signals.
# 5. The paired FT13135/FT13109 EIC index is an uncalibrated relative signal
#    index, NOT a molar NADPH/NADP+ ratio or a validated redox ratio.
# 6. This stage does not establish flux, redox potential, enzyme activity,
#    causality, or AD-related effects.
#
# INPUT
# Extract the Stage 1.5.1 v1.0.2 ZIP so that its folder is directly under:
# @AD8_ROOT@/Result2_AD_Global_Metabolic_Remodeling/
#
# OUTPUT
# Stage1_3_2_2_1_5_2_NADPH_Redox_Pool_Integration_v1_0_3
#
# This script does not reread mzML and does not rerun XCMS.
###############################################################################

options(stringsAsFactors = FALSE)
options(scipen = 6)

# ================================ 1. PACKAGES ================================

required_packages <- c("data.table", "ggplot2")

missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]

if (length(missing_packages)) {
  stop(
    "Missing package(s): ",
    paste(missing_packages, collapse = ", "),
    ". Install with install.packages(c('data.table','ggplot2')) and restart R."
  )
}

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

# ================================= 2. CONFIG =================================

PROJECT_ROOT <- "@AD8_ROOT@"

RESULT_ROOT <- file.path(
  PROJECT_ROOT,
  "Result2_AD_Global_Metabolic_Remodeling"
)

STAGE151_DIR <- file.path(
  RESULT_ROOT,
  paste0(
    "Stage1_3_2_2_1_5_1_",
    "Targeted_NADPH_Chromatographic_Validation_v1_0_2"
  )
)

OUT_DIR <- file.path(
  RESULT_ROOT,
  paste0(
    "Stage1_3_2_2_1_5_2_",
    "NADPH_Redox_Pool_Integration_v1_0_3"
  )
)

TARGETS <- data.table(
  feature_id = c("FT13109", "FT13135", "FT13386", "FT13416"),
  compound = c("NADP+", "NADPH", "NADP+", "NADPH"),
  adduct = c("[M+H]+", "[M+H]+", "[M+Na]+", "[M+Na]+"),
  target_label = c(
    "NADP+ [M+H]+",
    "NADPH [M+H]+",
    "NADP+ [M+Na]+",
    "NADPH [M+Na]+"
  ),
  evidence_role = c(
    "Primary NADP+ candidate",
    "Primary NADPH-associated candidate; shape-limited",
    "Secondary NADP+ adduct evidence only",
    "Secondary NADPH adduct evidence only; age-asymmetric shape"
  ),
  use_in_primary_relative_index = c(TRUE, TRUE, FALSE, FALSE)
)

DIRS <- c(
  "00_INPUT_AUDIT",
  "01_FEATURE_INTEGRATION",
  "02_AGE_EFFECTS",
  "03_RELATIVE_SIGNAL_INDEX",
  "04_PATHWAY_INTERPRETATION",
  "05_FIGURES",
  "06_REPORT"
)

for (d in DIRS) {
  dir.create(
    file.path(OUT_DIR, d),
    recursive = TRUE,
    showWarnings = FALSE
  )
}

LOG_FILE <- file.path(
  OUT_DIR,
  "06_REPORT",
  "STAGE152_RUN_LOG.txt"
)

if (file.exists(LOG_FILE)) {
  file.remove(LOG_FILE)
}

log_msg <- function(...) {
  msg <- paste0(
    format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
    " | ",
    paste(..., collapse = "")
  )
  cat(msg, "\n", file = LOG_FILE, append = TRUE)
  message(msg)
}

# ============================ 3. HELPER FUNCTIONS ============================

require_columns <- function(x, cols, object_name) {
  missing_cols <- setdiff(cols, names(x))
  if (length(missing_cols)) {
    stop(
      object_name,
      " is missing required column(s): ",
      paste(missing_cols, collapse = ", ")
    )
  }
  invisible(TRUE)
}

find_exact_file <- function(root, filename) {
  if (!dir.exists(root)) {
    return(NA_character_)
  }

  hits <- list.files(
    root,
    recursive = TRUE,
    full.names = TRUE,
    include.dirs = FALSE
  )

  hits <- hits[basename(hits) == filename]

  if (!length(hits)) {
    return(NA_character_)
  }

  info <- file.info(hits)
  hits[which.max(info$mtime)]
}

resolve_input <- function(filename, expected_subdir) {
  expected <- file.path(
    STAGE151_DIR,
    expected_subdir,
    filename
  )

  if (file.exists(expected)) {
    return(normalizePath(
      expected,
      winslash = "/",
      mustWork = TRUE
    ))
  }

  hit <- find_exact_file(STAGE151_DIR, filename)

  if (!is.na(hit)) {
    return(normalizePath(
      hit,
      winslash = "/",
      mustWork = TRUE
    ))
  }

  stop(
    "Required Stage 1.5.1 input was not found: ",
    filename,
    "\nExpected location: ",
    expected,
    "\nPlease extract the Stage 1.5.1 v1.0.2 ZIP under: ",
    RESULT_ROOT
  )
}

safe_num <- function(x) {
  suppressWarnings(as.numeric(as.character(x)))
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

safe_geomean <- function(x) {
  x <- safe_num(x)
  x <- x[is.finite(x) & x > 0]
  if (!length(x)) return(NA_real_)
  exp(mean(log(x)))
}

safe_p_welch <- function(x, y) {
  x <- safe_num(x)
  y <- safe_num(y)
  x <- x[is.finite(x)]
  y <- y[is.finite(y)]
  if (length(x) < 2L || length(y) < 2L) return(NA_real_)
  tryCatch(
    stats::t.test(x, y, var.equal = FALSE)$p.value,
    error = function(e) NA_real_
  )
}

safe_p_wilcox <- function(x, y) {
  x <- safe_num(x)
  y <- safe_num(y)
  x <- x[is.finite(x)]
  y <- y[is.finite(y)]
  if (length(x) < 2L || length(y) < 2L) return(NA_real_)
  tryCatch(
    suppressWarnings(
      stats::wilcox.test(x, y, exact = FALSE)$p.value
    ),
    error = function(e) NA_real_
  )
}

fmt_num <- function(x, digits = 4) {
  if (length(x) == 0L || !is.finite(suppressWarnings(as.numeric(x[1])))) {
    return("NA")
  }
  formatC(
    as.numeric(x[1]),
    format = "fg",
    digits = digits,
    flag = "#"
  )
}

get_one <- function(x, column, default = NA_real_) {
  if (!column %in% names(x) || !nrow(x)) return(default)
  z <- x[[column]][1]
  if (length(z) == 0L || is.na(z)) return(default)
  z
}

# ============================== 4. INPUT AUDIT ===============================

if (!dir.exists(STAGE151_DIR)) {
  stop(
    "Stage 1.5.1 v1.0.2 directory does not exist:\n",
    STAGE151_DIR,
    "\nExtract the uploaded ZIP so that the folder is directly under RESULT_ROOT."
  )
}

INPUTS <- c(
  feature_reassessment = resolve_input(
    "FEATURE_LEVEL_CHROMATOGRAPHIC_REASSESSMENT.csv",
    "02_FEATURE_LEVEL"
  ),
  sample_metrics = resolve_input(
    "TARGETED_EIC_SAMPLE_METRICS.csv",
    "01_SAMPLE_LEVEL"
  ),
  shape_summary = resolve_input(
    "TARGETED_EIC_SHAPE_SUMMARY_BY_GROUP.csv",
    "01_SAMPLE_LEVEL"
  ),
  adduct_pair = resolve_input(
    "NADP_NADPH_ADDUCT_PAIR_COELUTION.csv",
    "03_ADDUCT_ISOTOPE"
  ),
  isotope_support = resolve_input(
    "NADP_NADPH_M1_ISOTOPE_SUPPORT.csv",
    "03_ADDUCT_ISOTOPE"
  ),
  blank_audit = resolve_input(
    "FOUR_CANDIDATE_BLANK_AUDIT.csv",
    "04_BLANK"
  ),
  ppm_sensitivity = resolve_input(
    "EIC_AUC_5_10_20PPM_SENSITIVITY.csv",
    "02_FEATURE_LEVEL"
  )
)

input_audit <- data.table(
  input_name = names(INPUTS),
  input_file = unname(INPUTS),
  exists = file.exists(INPUTS),
  size_MB = round(file.info(INPUTS)$size / 1024^2, 4)
)

fwrite(
  input_audit,
  file.path(
    OUT_DIR,
    "00_INPUT_AUDIT",
    "STAGE152_INPUT_FILE_AUDIT.csv"
  )
)

if (!all(input_audit$exists)) {
  stop("At least one required Stage 1.5.1 input is missing.")
}

log_msg("Stage 1.3.2.2.1.5.2 v1.0.3 started.")
log_msg("R version: ", R.version.string)
log_msg("Stage 1.5.1 input directory: ", STAGE151_DIR)
log_msg("Output directory: ", OUT_DIR)

# ================================ 5. READ DATA ===============================

feature_stats <- fread(INPUTS[["feature_reassessment"]])
sample_metrics <- fread(INPUTS[["sample_metrics"]])
shape_summary <- fread(INPUTS[["shape_summary"]])
pair_data <- fread(INPUTS[["adduct_pair"]])
isotope_data <- fread(INPUTS[["isotope_support"]])
blank_data <- fread(INPUTS[["blank_audit"]])
ppm_data <- fread(INPUTS[["ppm_sensitivity"]])

require_columns(
  feature_stats,
  c(
    "feature_id",
    "target_compound",
    "target_adduct",
    "target_label",
    "n_aged_total",
    "n_young_total",
    "fold_change_aged_vs_young",
    "log2FC_aged_vs_young",
    "CI95_log2FC_low",
    "CI95_log2FC_high",
    "welch_p",
    "wilcoxon_p",
    "welch_FDR_BH_54",
    "wilcoxon_FDR_BH_54",
    "best_abs_ppm_error",
    "bio_shape_supported_n",
    "chromatographic_support_class",
    "corrected_blank_evidence_class",
    "feature_disposition",
    "shape_supported_Aged",
    "shape_supported_Young"
  ),
  "Feature reassessment table"
)

require_columns(
  sample_metrics,
  c(
    "feature_id",
    "sample_id",
    "sample_type",
    "group",
    "auc_5ppm",
    "auc_10ppm",
    "auc_20ppm"
  ),
  "Sample-level EIC metrics"
)

require_columns(
  shape_summary,
  c(
    "feature_id",
    "group",
    "n_samples",
    "n_signal_present",
    "n_shape_supported",
    "n_strong_shape",
    "n_moderate_shape",
    "median_snr",
    "median_fwhm_seconds",
    "m1_apex_within_2s_n"
  ),
  "Shape summary"
)

require_columns(
  pair_data,
  c(
    "compound",
    "feature_id_1",
    "feature_id_2",
    "median_abs_aligned_apex_rt_difference_seconds",
    "spearman_rho_between_adduct_eic_auc",
    "coelution_screen",
    "interpretation"
  ),
  "Adduct-pair table"
)

require_columns(
  isotope_data,
  c(
    "feature_id",
    "n_bio_m1_signal_at_mono_apex",
    "n_bio_m1_apex_within_2s",
    "median_m1_to_m0_ratio_at_apex",
    "isotope_interpretation"
  ),
  "M+1 isotope table"
)

require_columns(
  blank_data,
  c(
    "feature_id",
    "n_blank_core_signal",
    "n_blank_broad_signal",
    "max_blank_core_intensity",
    "max_blank_broad_intensity",
    "broad_signal_sample_ids",
    "broad_signal_apex_offsets_seconds",
    "broad_signal_mass_errors_ppm"
  ),
  "Blank audit table"
)

require_columns(
  ppm_data,
  c(
    "feature_id",
    "ppm_tolerance",
    "geometric_mean_FC_aged_vs_young",
    "welch_p_exploratory_unadjusted"
  ),
  "PPM sensitivity table"
)

if (anyDuplicated(feature_stats$feature_id)) {
  stop("Duplicate feature_id values in feature reassessment table.")
}

if (!setequal(feature_stats$feature_id, TARGETS$feature_id)) {
  stop(
    "The feature reassessment table does not contain exactly the four ",
    "prespecified target features."
  )
}

# ========================== 6. SAMPLE-LEVEL VALIDATION ========================

bio <- copy(
  sample_metrics[
    sample_type == "Biological" &
      feature_id %chin% TARGETS$feature_id
  ]
)

blank <- copy(
  sample_metrics[
    sample_type == "Blank" &
      feature_id %chin% TARGETS$feature_id
  ]
)

bio[, auc_5ppm := safe_num(auc_5ppm)]
bio[, auc_10ppm := safe_num(auc_10ppm)]
bio[, auc_20ppm := safe_num(auc_20ppm)]

if (uniqueN(bio$sample_id) != 20L) {
  stop(
    "Expected 20 biological samples, observed ",
    uniqueN(bio$sample_id),
    "."
  )
}

group_audit <- unique(
  bio[, .(sample_id, group)]
)[
  ,
  .N,
  by = "group"
]

if (
  !all(c("Young", "Aged") %in% group_audit$group) ||
  group_audit[group == "Young", N] != 10L ||
  group_audit[group == "Aged", N] != 10L
) {
  stop(
    "Expected 10 Young and 10 Aged biological samples. ",
    "Check sample mapping before interpreting age effects."
  )
}

expected_records <- 20L * length(TARGETS$feature_id)

if (nrow(bio) != expected_records) {
  stop(
    "Expected ",
    expected_records,
    " biological sample-feature records, observed ",
    nrow(bio),
    "."
  )
}

if (
  anyDuplicated(
    bio[, .(sample_id, feature_id)]
  ) > 0L
) {
  stop("Duplicate biological sample-feature records detected.")
}

if (
  any(!is.finite(bio$auc_10ppm)) ||
  any(bio$auc_10ppm <= 0)
) {
  stop(
    "Non-positive or missing 10-ppm AUC values detected. ",
    "The primary relative EIC index cannot be calculated safely."
  )
}

sample_audit <- data.table(
  item = c(
    "Unique biological samples",
    "Young biological samples",
    "Aged biological samples",
    "Unique blank samples",
    "Biological sample-feature records",
    "Blank sample-feature records"
  ),
  value = c(
    uniqueN(bio$sample_id),
    group_audit[group == "Young", N],
    group_audit[group == "Aged", N],
    uniqueN(blank$sample_id),
    nrow(bio),
    nrow(blank)
  )
)

fwrite(
  sample_audit,
  file.path(
    OUT_DIR,
    "00_INPUT_AUDIT",
    "STAGE152_SAMPLE_AUDIT.csv"
  )
)

log_msg(
  "Sample audit passed: 20 biological samples; Young=10; Aged=10; ",
  "target biological records=",
  nrow(bio),
  "."
)

# ========================= 7. FEATURE-LEVEL EFFECTS ==========================

calc_feature_effect <- function(d, ppm_col = "auc_10ppm") {
  x <- copy(d)
  x[, auc_value := safe_num(get(ppm_col))]
  x <- x[
    is.finite(auc_value) &
      auc_value > 0 &
      group %chin% c("Young", "Aged")
  ]

  aged <- log2(x[group == "Aged", auc_value])
  young <- log2(x[group == "Young", auc_value])

  if (length(aged) < 2L || length(young) < 2L) {
    return(data.table(
      n_aged = length(aged),
      n_young = length(young),
      geomean_aged = NA_real_,
      geomean_young = NA_real_,
      log2FC_aged_vs_young_recomputed = NA_real_,
      FC_aged_vs_young_recomputed = NA_real_,
      CI95_log2_low_recomputed = NA_real_,
      CI95_log2_high_recomputed = NA_real_,
      welch_p_recomputed = NA_real_,
      wilcoxon_p_recomputed = NA_real_
    ))
  }

  tt <- stats::t.test(
    aged,
    young,
    var.equal = FALSE
  )

  wt <- tryCatch(
    suppressWarnings(
      stats::wilcox.test(
        aged,
        young,
        exact = FALSE
      )
    ),
    error = function(e) NULL
  )

  log2_fc <- mean(aged) - mean(young)

  data.table(
    n_aged = length(aged),
    n_young = length(young),
    geomean_aged = 2^mean(aged),
    geomean_young = 2^mean(young),
    log2FC_aged_vs_young_recomputed = log2_fc,
    FC_aged_vs_young_recomputed = 2^log2_fc,
    CI95_log2_low_recomputed = unname(tt$conf.int[1]),
    CI95_log2_high_recomputed = unname(tt$conf.int[2]),
    welch_p_recomputed = tt$p.value,
    wilcoxon_p_recomputed = if (is.null(wt)) NA_real_ else wt$p.value
  )
}

effect_rows <- vector("list", length(TARGETS$feature_id))

for (i in seq_along(TARGETS$feature_id)) {
  fid <- TARGETS$feature_id[i]
  effect_rows[[i]] <- cbind(
    data.table(feature_id = fid),
    calc_feature_effect(
      bio[feature_id == fid],
      "auc_10ppm"
    )
  )
}

recomputed_effects <- rbindlist(effect_rows)

age_effects <- merge(
  TARGETS,
  feature_stats[
    ,
    .(
      feature_id,
      imported_FC = fold_change_aged_vs_young,
      imported_log2FC = log2FC_aged_vs_young,
      imported_CI95_log2_low = CI95_log2FC_low,
      imported_CI95_log2_high = CI95_log2FC_high,
      imported_Welch_P = welch_p,
      imported_Wilcoxon_P = wilcoxon_p,
      imported_Welch_FDR_BH_54 = welch_FDR_BH_54,
      imported_Wilcoxon_FDR_BH_54 = wilcoxon_FDR_BH_54,
      imported_n_aged = n_aged_total,
      imported_n_young = n_young_total,
      imported_chromatographic_support =
        chromatographic_support_class,
      imported_feature_disposition = feature_disposition
    )
  ],
  by = "feature_id",
  all.x = TRUE
)

age_effects <- merge(
  age_effects,
  recomputed_effects,
  by = "feature_id",
  all.x = TRUE
)

age_effects[
  ,
  FC_relative_difference :=
    abs(FC_aged_vs_young_recomputed - imported_FC) /
    pmax(abs(imported_FC), 1e-12)
]

fwrite(
  age_effects,
  file.path(
    OUT_DIR,
    "02_AGE_EFFECTS",
    "AGE_ASSOCIATED_NADPH_REDOX_POOL_EFFECTS.csv"
  )
)

# Reconciliation table: the recomputed AUC effect should reproduce the
# imported Stage 1.5 effect within numerical tolerance.
effect_reconciliation <- age_effects[
  ,
  .(
    feature_id,
    target_label,
    imported_FC,
    recomputed_FC = FC_aged_vs_young_recomputed,
    FC_relative_difference,
    imported_Welch_P,
    recomputed_Welch_P = welch_p_recomputed,
    imported_Welch_FDR_BH_54,
    imported_Wilcoxon_FDR_BH_54
  )
]

effect_reconciliation[
  ,
  effect_reconciliation_status := ifelse(
    is.finite(FC_relative_difference) &
      FC_relative_difference <= 0.01,
    "REPRODUCED_WITHIN_1_PERCENT",
    "REVIEW_REQUIRED"
  )
]

fwrite(
  effect_reconciliation,
  file.path(
    OUT_DIR,
    "02_AGE_EFFECTS",
    "STAGE15_EFFECT_REPRODUCIBILITY_AUDIT.csv"
  )
)

# ====================== 8. ADDUCT AND ISOTOPE INTEGRATION =====================

pair_long <- rbindlist(
  list(
    pair_data[
      ,
      .(
        feature_id = feature_id_1,
        partner_feature_id = feature_id_2,
        pair_compound = compound,
        pair_coelution_screen = coelution_screen,
        pair_median_apex_RT_difference_seconds =
          median_abs_aligned_apex_rt_difference_seconds,
        pair_q90_apex_RT_difference_seconds =
          q90_abs_aligned_apex_rt_difference_seconds,
        pair_EIC_AUC_Spearman_rho =
          spearman_rho_between_adduct_eic_auc,
        pair_interpretation = interpretation
      )
    ],
    pair_data[
      ,
      .(
        feature_id = feature_id_2,
        partner_feature_id = feature_id_1,
        pair_compound = compound,
        pair_coelution_screen = coelution_screen,
        pair_median_apex_RT_difference_seconds =
          median_abs_aligned_apex_rt_difference_seconds,
        pair_q90_apex_RT_difference_seconds =
          q90_abs_aligned_apex_rt_difference_seconds,
        pair_EIC_AUC_Spearman_rho =
          spearman_rho_between_adduct_eic_auc,
        pair_interpretation = interpretation
      )
    ]
  ),
  use.names = TRUE,
  fill = TRUE
)

pair_long <- unique(pair_long, by = "feature_id")

# Prepare a compact feature-level evidence table.
feature_base <- feature_stats[
  ,
  .(
    feature_id,
    assay,
    target_compound,
    target_adduct,
    target_label,
    n_aged_total,
    n_young_total,
    n_aged_detected,
    n_young_detected,
    aged_detection_rate,
    young_detection_rate,
    fold_change_aged_vs_young,
    log2FC_aged_vs_young,
    CI95_log2FC_low,
    CI95_log2FC_high,
    welch_p,
    wilcoxon_p,
    welch_FDR_BH_54,
    wilcoxon_FDR_BH_54,
    best_abs_ppm_error,
    bio_shape_supported_n,
    shape_supported_Aged,
    shape_supported_Young,
    chromatographic_support_class,
    identity_interpretation,
    isotope_interpretation,
    corrected_blank_evidence_class,
    feature_disposition,
    blank_intensity_subtracted,
    feature_deleted
  )
]

feature_integrated <- merge(
  feature_base,
  TARGETS[
    ,
    .(
      feature_id,
      evidence_role,
      use_in_primary_relative_index
    )
  ],
  by = "feature_id",
  all.x = TRUE
)

feature_integrated <- merge(
  feature_integrated,
  isotope_data,
  by = "feature_id",
  all.x = TRUE
)

feature_integrated <- merge(
  feature_integrated,
  blank_data,
  by = "feature_id",
  all.x = TRUE
)

feature_integrated <- merge(
  feature_integrated,
  pair_long,
  by = "feature_id",
  all.x = TRUE
)

shape_wide <- dcast(
  shape_summary,
  feature_id ~ group,
  value.var = "n_shape_supported"
)

if ("Aged" %in% names(shape_wide)) {
  setnames(shape_wide, "Aged", "shape_n_Aged_from_group_summary")
}

if ("Young" %in% names(shape_wide)) {
  setnames(shape_wide, "Young", "shape_n_Young_from_group_summary")
}

feature_integrated <- merge(
  feature_integrated,
  shape_wide,
  by = "feature_id",
  all.x = TRUE
)

ppm_wide <- dcast(
  ppm_data,
  feature_id ~ ppm_tolerance,
  value.var = "geometric_mean_FC_aged_vs_young"
)

for (ppm in c("5", "10", "20")) {
  if (!ppm %in% names(ppm_wide)) {
    ppm_wide[, (ppm) := NA_real_]
  }
}

ppm_rename <- c(
  "5" = "FC_5ppm",
  "10" = "FC_10ppm",
  "20" = "FC_20ppm"
)

for (old_name in names(ppm_rename)) {
  if (old_name %in% names(ppm_wide)) {
    setnames(
      ppm_wide,
      old = old_name,
      new = unname(ppm_rename[[old_name]])
    )
  }
}

feature_integrated <- merge(
  feature_integrated,
  ppm_wide,
  by = "feature_id",
  all.x = TRUE
)

feature_integrated[
  ,
  integrated_evidence_tier := fcase(
    target_adduct == "[M+H]+" &
      feature_id == "FT13109" &
      bio_shape_supported_n >= 15 &
      n_blank_core_signal == 0,
    "TIER_A_BEST_SUPPORTED_MS1_CANDIDATE",

    target_adduct == "[M+H]+" &
      feature_id == "FT13135" &
      bio_shape_supported_n >= 5,
    "TIER_B_PROVISIONAL_MS1_CANDIDATE_SHAPE_LIMITED",

    target_adduct == "[M+Na]+" &
      feature_id == "FT13386",
    "TIER_C_SECONDARY_ADDUCT_POOR_SHAPE_DISPLACED_BLANK_SIGNAL",

    target_adduct == "[M+Na]+" &
      feature_id == "FT13416",
    "TIER_C_SECONDARY_ADDUCT_AGE_ASYMMETRIC_SHAPE",

    default = "TIER_UNRESOLVED"
  )
]

feature_integrated[
  ,
  primary_pool_interpretation := fcase(
    feature_id == "FT13109",
    paste(
      "Best-supported NADP+-associated MS1 candidate.",
      "Repeated shape support is present in both age groups;",
      "M+1 alignment and the paired sodium-adduct coelution screen",
      "are supportive only. No authentic-standard or MS2 confirmation."
    ),

    feature_id == "FT13135",
    paste(
      "Provisional NADPH-associated MS1 candidate.",
      "The age-associated EIC signal is elevated, but only 8/20",
      "samples pass the chromatographic shape screen.",
      "Do not treat the EIC effect as validated NADPH quantification."
    ),

    feature_id == "FT13386",
    paste(
      "Secondary NADP+ sodium-adduct evidence only.",
      "No sample passes the shape-support screen; one displaced",
      "broad-window blank signal is present. Exclude from primary",
      "quantitative and relative-index analyses."
    ),

    feature_id == "FT13416",
    paste(
      "Secondary NADPH sodium-adduct evidence only.",
      "Shape support occurs in Aged samples but not Young samples.",
      "This age-asymmetric chromatographic support makes the large",
      "apparent group effect unsuitable as primary quantitative evidence."
    ),

    default = "Unclassified candidate."
  )
]

feature_integrated[
  ,
  target_order_internal := match(feature_id, TARGETS$feature_id)
]

setorder(
  feature_integrated,
  target_order_internal
)

feature_integrated[
  ,
  target_order_internal := NULL
]

fwrite(
  feature_integrated,
  file.path(
    OUT_DIR,
    "01_FEATURE_INTEGRATION",
    "NADPH_REDOX_POOL_INTEGRATED_FEATURE_EVIDENCE.csv"
  )
)

# =========================== 9. PRIMARY RELATIVE INDEX =======================

# The index is deliberately restricted to the two protonated candidates:
# FT13135 [M+H]+ / FT13109 [M+H]+.
# It is an uncalibrated relative EIC signal index, not a molar redox ratio.

make_relative_index <- function(ppm = 10L) {
  auc_col <- paste0("auc_", ppm, "ppm")

  if (!auc_col %in% names(bio)) {
    stop("Missing AUC column: ", auc_col)
  }

  d <- bio[
    feature_id %chin% c("FT13109", "FT13135"),
    .(
      sample_id,
      group,
      feature_id,
      auc_value = safe_num(get(auc_col))
    )
  ]

  w <- dcast(
    d,
    sample_id + group ~ feature_id,
    value.var = "auc_value"
  )

  require_columns(
    w,
    c("FT13109", "FT13135"),
    paste0("Relative index wide matrix at ", ppm, " ppm")
  )

  if (
    any(!is.finite(w$FT13109)) ||
    any(!is.finite(w$FT13135)) ||
    any(w$FT13109 <= 0) ||
    any(w$FT13135 <= 0)
  ) {
    stop(
      "Invalid positive AUC values for the protonated-pair index at ",
      ppm,
      " ppm."
    )
  }

  w[
    ,
    relative_EIC_signal_index :=
      FT13135 / FT13109
  ]

  w[
    ,
    log2_relative_EIC_signal_index :=
      log2(relative_EIC_signal_index)
  ]

  w[
    ,
    ppm_tolerance := as.integer(ppm)
  ]

  w[
    ,
    index_definition :=
      "FT13135 NADPH-associated [M+H]+ EIC AUC / FT13109 NADP+-associated [M+H]+ EIC AUC"
  ]

  w[
    ,
    interpretation_boundary :=
      "Uncalibrated relative EIC signal index; NOT a molar NADPH/NADP+ ratio."
  ]

  setorder(w, group, sample_id)
  w
}

index_5 <- make_relative_index(5L)
index_10 <- make_relative_index(10L)
index_20 <- make_relative_index(20L)

fwrite(
  index_10,
  file.path(
    OUT_DIR,
    "03_RELATIVE_SIGNAL_INDEX",
    "PRIMARY_NADPH_TO_NADP_RELATIVE_EIC_SIGNAL_INDEX_10PPM.csv"
  )
)

# Summarize the age-group contrast on the log2 index scale.
summarize_index <- function(index_data, ppm_label) {
  aged <- index_data[group == "Aged", log2_relative_EIC_signal_index]
  young <- index_data[group == "Young", log2_relative_EIC_signal_index]

  if (length(aged) < 2L || length(young) < 2L) {
    stop("Insufficient samples for relative index comparison.")
  }

  tt <- stats::t.test(
    aged,
    young,
    var.equal = FALSE
  )

  wt <- suppressWarnings(
    stats::wilcox.test(
      aged,
      young,
      exact = FALSE
    )
  )

  mean_diff <- mean(aged) - mean(young)

  data.table(
    ppm_tolerance = as.integer(ppm_label),
    index_definition =
      "FT13135 [M+H]+ / FT13109 [M+H]+ EIC AUC",
    n_Aged = length(aged),
    n_Young = length(young),
    Aged_geometric_mean_index = 2^mean(aged),
    Young_geometric_mean_index = 2^mean(young),
    Aged_median_index =
      stats::median(2^aged),
    Young_median_index =
      stats::median(2^young),
    Aged_minus_Young_mean_log2_index = mean_diff,
    Aged_vs_Young_fold_contrast_in_index = 2^mean_diff,
    fold_contrast_CI95_low = 2^unname(tt$conf.int[1]),
    fold_contrast_CI95_high = 2^unname(tt$conf.int[2]),
    Welch_P_exploratory = tt$p.value,
    Wilcoxon_P_exploratory = wt$p.value,
    interpretation =
      paste(
        "Exploratory relative EIC signal index only.",
        "Not a molar NADPH/NADP+ ratio, redox ratio, or redox potential."
      )
  )
}

index_sensitivity <- rbindlist(
  list(
    summarize_index(index_5, 5L),
    summarize_index(index_10, 10L),
    summarize_index(index_20, 20L)
  ),
  use.names = TRUE,
  fill = TRUE
)

fwrite(
  index_sensitivity,
  file.path(
    OUT_DIR,
    "03_RELATIVE_SIGNAL_INDEX",
    "RELATIVE_EIC_SIGNAL_INDEX_PPM_SENSITIVITY.csv"
  )
)

primary_index_summary <- index_sensitivity[
  ppm_tolerance == 10L
]

fwrite(
  primary_index_summary,
  file.path(
    OUT_DIR,
    "03_RELATIVE_SIGNAL_INDEX",
    "PRIMARY_RELATIVE_EIC_SIGNAL_INDEX_GROUP_SUMMARY.csv"
  )
)

# ======================= 10. SAMPLE-LEVEL CORRELATION ========================

primary_pair <- dcast(
  bio[
    ,
    .(
      sample_id,
      group,
      feature_id,
      auc_value = auc_10ppm
    )
  ],
  sample_id + group ~ feature_id,
  value.var = "auc_value"
)

correlation_result <- tryCatch(
  stats::cor.test(
    primary_pair$FT13109,
    primary_pair$FT13135,
    method = "spearman",
    exact = FALSE
  ),
  error = function(e) NULL
)

pair_correlation <- data.table(
  n_samples = nrow(primary_pair),
  Spearman_rho = if (is.null(correlation_result)) {
    NA_real_
  } else {
    unname(correlation_result$estimate)
  },
  P_unadjusted = if (is.null(correlation_result)) {
    NA_real_
  } else {
    correlation_result$p.value
  },
  interpretation =
    paste(
      "Cross-sample co-variation of two EIC signals is not",
      "chemical identity confirmation and is not evidence of",
      "a biochemical redox ratio."
    )
)

fwrite(
  pair_correlation,
  file.path(
    OUT_DIR,
    "03_RELATIVE_SIGNAL_INDEX",
    "PRIMARY_NADPH_NADP_EIC_SIGNAL_CORRELATION.csv"
  )
)

# ========================== 11. PATHWAY INTERPRETATION =======================

get_feature_row <- function(fid) {
  x <- feature_integrated[feature_id == fid]
  if (nrow(x) != 1L) {
    stop("Expected exactly one integrated row for ", fid)
  }
  x
}

nadp_row <- get_feature_row("FT13109")
nadph_row <- get_feature_row("FT13135")
nadp_na_row <- get_feature_row("FT13386")
nadph_na_row <- get_feature_row("FT13416")

idx <- primary_index_summary[1]

nadp_fc <- get_one(age_effects[feature_id == "FT13109"], "FC_aged_vs_young_recomputed")
nadph_fc <- get_one(age_effects[feature_id == "FT13135"], "FC_aged_vs_young_recomputed")

nadp_shape <- get_one(nadp_row, "bio_shape_supported_n")
nadph_shape <- get_one(nadph_row, "bio_shape_supported_n")

nadp_m1 <- get_one(nadp_row, "n_bio_m1_apex_within_2s")
nadph_m1 <- get_one(nadph_row, "n_bio_m1_apex_within_2s")

pathway_lines <- c(
  "Stage 1.3.2.2.1.5.2 v1.0.3",
  "NADP(H) redox-pool evidence integration and aging-associated pathway interpretation",
  "",
  "DATA SCOPE",
  "- Public steady-state mouse-brain metabolomics dataset MSV000087933.",
  "- Biological sample count: 20 (Young=10; Aged=10).",
  "- Four prespecified MS1 features were integrated.",
  "- This stage reuses Stage 1.5.1 v1.0.2 outputs and does not rerun XCMS.",
  "",
  "PRIMARY CANDIDATE INTERPRETATION",
  paste0(
    "- NADP+-associated FT13109 [M+H]+: recomputed Aged/Young EIC AUC fold change=",
    fmt_num(nadp_fc, 3),
    "; chromatographic shape support=",
    nadp_shape,
    "/20; M+1 apex within 2 seconds=",
    nadp_m1,
    "/20."
  ),
  paste0(
    "- NADPH-associated FT13135 [M+H]+: recomputed Aged/Young EIC AUC fold change=",
    fmt_num(nadph_fc, 3),
    "; chromatographic shape support=",
    nadph_shape,
    "/20; M+1 apex within 2 seconds=",
    nadph_m1,
    "/20."
  ),
  "",
  "SECONDARY ADDUCT EVIDENCE",
  paste0(
    "- FT13386 [M+Na]+: shape support=",
    get_one(nadp_na_row, "bio_shape_supported_n"),
    "/20; broad-window blank signal count=",
    get_one(nadp_na_row, "n_blank_broad_signal"),
    ". It is not used in the primary relative EIC index."
  ),
  paste0(
    "- FT13416 [M+Na]+: shape support=",
    get_one(nadph_na_row, "bio_shape_supported_n"),
    "/20; Young shape support=",
    get_one(nadph_na_row, "shape_supported_Young"),
    "/10; Aged shape support=",
    get_one(nadph_na_row, "shape_supported_Aged"),
    "/10. It is not used in the primary relative EIC index."
  ),
  "",
  "EXPLORATORY RELATIVE EIC SIGNAL INDEX",
  paste0(
    "- Definition: FT13135 [M+H]+ EIC AUC divided by FT13109 [M+H]+ EIC AUC."
  ),
  paste0(
    "- Aged/Young fold contrast in this uncalibrated index=",
    fmt_num(idx$Aged_vs_Young_fold_contrast_in_index, 3),
    "; 95% CI=",
    fmt_num(idx$fold_contrast_CI95_low, 3),
    " to ",
    fmt_num(idx$fold_contrast_CI95_high, 3),
    "; Welch P=",
    fmt_num(idx$Welch_P_exploratory, 4),
    "; Wilcoxon P=",
    fmt_num(idx$Wilcoxon_P_exploratory, 4),
    "."
  ),
  "- This is a relative EIC signal index only. It is NOT a molar NADPH/NADP+ ratio.",
  "- Different analytes can have different ionization efficiencies and response factors.",
  "- FT13135 has limited chromatographic shape support (8/20); the relative index is therefore provisional.",
  "",
  "BIOLOGICAL INTERPRETATION",
  "- The strongest current observation is an age-associated increase in the NADP+-associated FT13109 [M+H]+ signal.",
  "- The NADPH-associated FT13135 [M+H]+ signal also shows a larger EIC AUC in Aged samples, but its chromatographic shape evidence is limited.",
  "- The pattern is compatible with age-associated remodeling of the phosphorylated NAD redox-associated signal pool, but it does not establish the direction or magnitude of intracellular redox state.",
  "- Sodium adduct features are retained as secondary evidence and are not added to protonated-ion signals.",
  "",
  "STRICT LIMITATIONS",
  "1. All four assignments remain MS1-level candidate annotations; no authentic-standard co-injection or diagnostic MS/MS confirmation is provided here.",
  "2. EIC AUC is an instrument-response measure, not an absolute concentration.",
  "3. No NADPH/NADP+ molar ratio, redox potential, or NADP(H) pool size can be inferred without validated response factors and quantitative standards.",
  "4. No metabolic flux or enzyme activity can be inferred from steady-state MS1 abundance.",
  "5. The four candidates do not constitute an unbiased pathway-wide metabolomics enrichment analysis.",
  "6. This aging mouse-brain dataset is not an AD model and does not establish an AD-associated effect.",
  "7. The results are exploratory public-dataset evidence and require orthogonal validation."
)

writeLines(
  pathway_lines,
  file.path(
    OUT_DIR,
    "04_PATHWAY_INTERPRETATION",
    "NADPH_REDOX_POOL_PATHWAY_INTERPRETATION.txt"
  ),
  useBytes = TRUE
)

# ================================ 12. FIGURES ================================

# Figure 1: Age-associated effect estimates for all four features.
plot_effects <- copy(age_effects)
plot_effects[
  ,
  plot_label := paste0(
    feature_id,
    " - ",
    target_label
  )
]

p1 <- ggplot(
  plot_effects,
  aes(
    x = log2FC_aged_vs_young_recomputed,
    y = reorder(plot_label, log2FC_aged_vs_young_recomputed)
  )
) +
  geom_vline(
    xintercept = 0,
    linetype = 2,
    linewidth = 0.45
  ) +
  geom_segment(
    aes(
      x = CI95_log2_low_recomputed,
      xend = CI95_log2_high_recomputed,
      yend = reorder(plot_label, log2FC_aged_vs_young_recomputed)
    ),
    linewidth = 0.7,
    na.rm = TRUE
  ) +
  geom_point(
    size = 2.7,
    na.rm = TRUE
  ) +
  labs(
    title = "Age-associated changes in targeted NADP(H)-related EIC signals",
    subtitle = "Log2 fold change (Aged / Young); intervals are Welch 95% CIs on log2 EIC AUC",
    x = "Log2 fold change (Aged / Young)",
    y = NULL
  ) +
  theme_bw(base_size = 10) +
  theme(
    plot.title = element_text(face = "bold"),
    panel.grid.minor = element_blank()
  )

ggsave(
  file.path(
    OUT_DIR,
    "05_FIGURES",
    "FIG1_NADPH_REDOX_POOL_AGE_EFFECTS.png"
  ),
  p1,
  width = 10,
  height = 5.8,
  dpi = 600
)

ggsave(
  file.path(
    OUT_DIR,
    "05_FIGURES",
    "FIG1_NADPH_REDOX_POOL_AGE_EFFECTS.pdf"
  ),
  p1,
  width = 10,
  height = 5.8
)

# Figure 2: Individual sample AUC distributions. Facets distinguish adducts.
# PATCH 1: assign target_label by feature_id instead of merging TARGETS.
# The upstream sample-metrics table may already contain target_label; a merge
# would then create target_label.x / target_label.y and break facet_wrap().
plot_auc <- copy(bio)
plot_auc[, target_label := TARGETS$target_label[
  match(feature_id, TARGETS$feature_id)
]]
plot_auc[, auc_10ppm := safe_num(auc_10ppm)]
plot_auc <- plot_auc[
  !is.na(target_label) & is.finite(auc_10ppm) & auc_10ppm > 0
]

if (!"target_label" %in% names(plot_auc) || anyNA(plot_auc$target_label)) {
  stop("Figure 2 preparation failed: target_label is missing for one or more features.")
}

p2 <- ggplot(
  plot_auc,
  aes(
    x = group,
    y = auc_10ppm
  )
) +
  geom_boxplot(
    outlier.shape = NA,
    width = 0.55
  ) +
  geom_jitter(
    width = 0.10,
    height = 0,
    size = 1.7,
    alpha = 0.8
  ) +
  facet_wrap(
    ~ target_label,
    scales = "free_y",
    ncol = 2
  ) +
  scale_y_log10() +
  labs(
    title = "Sample-level EIC AUC distributions for NADP(H)-related candidates",
    subtitle = "10 ppm extraction; sodium adducts are secondary evidence only",
    x = NULL,
    y = "EIC AUC (log10 scale)"
  ) +
  theme_bw(base_size = 10) +
  theme(
    plot.title = element_text(face = "bold"),
    panel.grid.minor = element_blank(),
    strip.text = element_text(size = 8)
  )

ggsave(
  file.path(
    OUT_DIR,
    "05_FIGURES",
    "FIG2_TARGETED_NADPH_NADP_EIC_AUC_DISTRIBUTIONS.png"
  ),
  p2,
  width = 10,
  height = 7.5,
  dpi = 600
)

ggsave(
  file.path(
    OUT_DIR,
    "05_FIGURES",
    "FIG2_TARGETED_NADPH_NADP_EIC_AUC_DISTRIBUTIONS.pdf"
  ),
  p2,
  width = 10,
  height = 7.5
)

# Figure 3: Exploratory relative EIC signal index, not a biochemical ratio.
p3 <- ggplot(
  index_10,
  aes(
    x = group,
    y = relative_EIC_signal_index
  )
) +
  geom_boxplot(
    outlier.shape = NA,
    width = 0.55
  ) +
  geom_jitter(
    width = 0.10,
    height = 0,
    size = 1.8,
    alpha = 0.8
  ) +
  scale_y_log10() +
  labs(
    title = "Exploratory NADPH-associated / NADP+-associated EIC signal index",
    subtitle = "FT13135 [M+H]+ / FT13109 [M+H]+; not a molar NADPH/NADP+ ratio",
    x = NULL,
    y = "Uncalibrated relative EIC signal index (log10 scale)"
  ) +
  theme_bw(base_size = 10) +
  theme(
    plot.title = element_text(face = "bold"),
    panel.grid.minor = element_blank()
  )

ggsave(
  file.path(
    OUT_DIR,
    "05_FIGURES",
    "FIG3_RELATIVE_EIC_SIGNAL_INDEX_NOT_REDOX_RATIO.png"
  ),
  p3,
  width = 7.5,
  height = 5.8,
  dpi = 600
)

ggsave(
  file.path(
    OUT_DIR,
    "05_FIGURES",
    "FIG3_RELATIVE_EIC_SIGNAL_INDEX_NOT_REDOX_RATIO.pdf"
  ),
  p3,
  width = 7.5,
  height = 5.8
)

# ============================== 13. FINAL REPORT =============================

report_lines <- c(
  "Stage 1.3.2.2.1.5.2 - NADP(H) Redox-Pool Evidence Integration",
  "Version: v1.0.3",
  paste0("Generated: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  "",
  "RUN STATUS",
  "- Stage completed using saved Stage 1.5.1 v1.0.2 outputs.",
  "- No mzML files were read and no XCMS processing was performed.",
  "",
  "SAMPLE AUDIT",
  paste0("- Biological samples: ", uniqueN(bio$sample_id)),
  paste0("- Young: ", group_audit[group == "Young", N]),
  paste0("- Aged: ", group_audit[group == "Aged", N]),
  paste0("- Blank samples in upstream sample metrics: ", uniqueN(blank$sample_id)),
  "",
  "FEATURE-LEVEL AGE EFFECTS"
)

for (i in seq_len(nrow(age_effects))) {
  rr <- age_effects[i]
  report_lines <- c(
    report_lines,
    paste0(
      "- ", rr$feature_id, " (", rr$target_label, "): FC=",
      fmt_num(rr$FC_aged_vs_young_recomputed, 3),
      "; 95% CI on log2 FC=",
      fmt_num(rr$CI95_log2_low_recomputed, 3),
      " to ",
      fmt_num(rr$CI95_log2_high_recomputed, 3),
      "; Welch P=",
      fmt_num(rr$welch_p_recomputed, 4),
      "; imported BH FDR=",
      fmt_num(rr$imported_Welch_FDR_BH_54, 4),
      "."
    )
  )
}

report_lines <- c(
  report_lines,
  "",
  "INTEGRATED EVIDENCE",
  paste0(
    "- FT13109 shape support: ",
    nadp_shape,
    "/20; M+1 apex within 2 seconds: ",
    nadp_m1,
    "/20; tier: ",
    nadp_row$integrated_evidence_tier,
    "."
  ),
  paste0(
    "- FT13135 shape support: ",
    nadph_shape,
    "/20; M+1 apex within 2 seconds: ",
    nadph_m1,
    "/20; tier: ",
    nadph_row$integrated_evidence_tier,
    "."
  ),
  paste0(
    "- FT13386 sodium-adduct shape support: ",
    get_one(nadp_na_row, "bio_shape_supported_n"),
    "/20; broad blank signals: ",
    get_one(nadp_na_row, "n_blank_broad_signal"),
    "."
  ),
  paste0(
    "- FT13416 sodium-adduct shape support: ",
    get_one(nadph_na_row, "bio_shape_supported_n"),
    "/20; Young=",
    get_one(nadph_na_row, "shape_supported_Young"),
    "/10; Aged=",
    get_one(nadph_na_row, "shape_supported_Aged"),
    "/10."
  ),
  "",
  "PRIMARY RELATIVE EIC SIGNAL INDEX",
  paste0(
    "- Aged/Young fold contrast in the index: ",
    fmt_num(idx$Aged_vs_Young_fold_contrast_in_index, 3),
    "; 95% CI: ",
    fmt_num(idx$fold_contrast_CI95_low, 3),
    " to ",
    fmt_num(idx$fold_contrast_CI95_high, 3),
    "; Welch P=",
    fmt_num(idx$Welch_P_exploratory, 4),
    "; Wilcoxon P=",
    fmt_num(idx$Wilcoxon_P_exploratory, 4),
    "."
  ),
  "- This is an uncalibrated relative EIC signal index, not a molar redox ratio.",
  "",
  "INTERPRETATION",
  "- The strongest chromatographic candidate is FT13109, the NADP+-associated [M+H]+ feature.",
  "- FT13135 is a provisional NADPH-associated [M+H]+ feature because its chromatographic shape support is limited.",
  "- Sodium adducts are secondary evidence only and were excluded from the primary relative EIC index.",
  "- The data are compatible with aging-associated remodeling of phosphorylated NAD-related MS1 signals, but do not establish a biochemical redox-state shift.",
  "",
  "LIMITATIONS",
  "- MS1 candidate annotations are not confirmed metabolite identities.",
  "- EIC AUC is not absolute concentration.",
  "- The relative EIC signal index is not a molar NADPH/NADP+ ratio.",
  "- No flux, redox potential, enzyme activity, or causal mechanism is inferred.",
  "- This aging dataset is not an AD model and does not establish AD-related effects.",
  "- This targeted candidate integration is not an unbiased pathway enrichment analysis."
)

writeLines(
  report_lines,
  file.path(
    OUT_DIR,
    "06_REPORT",
    "STAGE152_FINAL_REPORT.txt"
  ),
  useBytes = TRUE
)

writeLines(
  pathway_lines,
  file.path(
    OUT_DIR,
    "04_PATHWAY_INTERPRETATION",
    "NADPH_REDOX_POOL_PATHWAY_INTERPRETATION.txt"
  ),
  useBytes = TRUE
)

writeLines(
  capture.output(sessionInfo()),
  file.path(
    OUT_DIR,
    "06_REPORT",
    "R_SESSION_INFO.txt"
  ),
  useBytes = TRUE
)

# ================================ 14. MANIFEST ===============================

output_files <- list.files(
  OUT_DIR,
  recursive = TRUE,
  full.names = TRUE,
  include.dirs = FALSE
)

manifest <- data.table(
  file = substring(
    output_files,
    nchar(OUT_DIR) + 2L
  ),
  size_bytes = file.info(output_files)$size
)

fwrite(
  manifest,
  file.path(
    OUT_DIR,
    "06_REPORT",
    "OUTPUT_FILE_MANIFEST.csv"
  )
)

log_msg("Stage completed.")
log_msg("Integrated feature rows: ", nrow(feature_integrated))
log_msg("Age-effect rows: ", nrow(age_effects))
log_msg("Primary relative index samples: ", nrow(index_10))
log_msg("Output files before manifest: ", nrow(manifest))
log_msg("No mzML reading and no XCMS processing were performed.")

cat("\n")
cat("Stage 1.3.2.2.1.5.2 v1.0.3 completed.\n")
cat("Output directory:\n", OUT_DIR, "\n")
cat(
  "Final report:\n",
  file.path(OUT_DIR, "06_REPORT", "STAGE152_FINAL_REPORT.txt"),
  "\n"
)

###############################################################################
# END OF SCRIPT
###############################################################################
