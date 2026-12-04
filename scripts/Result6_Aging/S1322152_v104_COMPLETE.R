###############################################################################
# Stage 1.3.2.2.1.5.2
# Quality-Restricted NADP(H) Redox Index Sensitivity Analysis
# Version: v1.0.4
#
# PURPOSE
# Reassess the exploratory within-sample relative EIC signal index using:
#   (1) all 20 biological samples (primary, unrestricted analysis);
#   (2) a strict subset in which BOTH primary protonated-ion candidates
#       pass the upstream chromatographic shape screen in the same sample.
#
# Primary candidates:
#   FT13109: NADP+-associated [M+H]+ feature
#   FT13135: NADPH-associated [M+H]+ feature
#
# The index is:
#   FT13135 [M+H]+ EIC AUC / FT13109 [M+H]+ EIC AUC
#
# It is an UNCALIBRATED RELATIVE EIC SIGNAL INDEX, NOT a molar ratio,
# validated NADPH/NADP+ redox ratio, redox potential, or pool-size estimate.
#
# This script:
#   - reuses Stage 1.5.1 sample-level EIC metrics;
#   - does not read mzML files;
#   - does not rerun XCMS, RT alignment, peak grouping, or gap filling;
#   - does not replace the original all-sample analysis with the restricted set;
#   - treats shape-screened analyses as exploratory sensitivity analyses.
#
# INPUT:
# @AD8_ROOT@/Result2_AD_Global_Metabolic_Remodeling/
#   Stage1_3_2_2_1_5_1_Targeted_NADPH_Chromatographic_Validation_v1_0_2/
#   01_SAMPLE_LEVEL/TARGETED_EIC_SAMPLE_METRICS.csv
#
# Optional context input:
#   02_FEATURE_LEVEL/FEATURE_LEVEL_CHROMATOGRAPHIC_REASSESSMENT.csv
#
# OUTPUT:
# Stage1_3_2_2_1_5_2_Quality_Restricted_NADPH_Redox_Index_Sensitivity_v1_0_4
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
    "Quality_Restricted_NADPH_Redox_Index_Sensitivity_v1_0_4"
  )
)

METRICS_FILENAME <- "TARGETED_EIC_SAMPLE_METRICS.csv"
FEATURE_STATS_FILENAME <- "FEATURE_LEVEL_CHROMATOGRAPHIC_REASSESSMENT.csv"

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
    "Primary NADP+-associated MS1 candidate",
    "Provisional NADPH-associated MS1 candidate; shape support limited",
    "Secondary NADP+ sodium-adduct evidence only",
    "Secondary NADPH sodium-adduct evidence only; age-asymmetric shape support"
  ),
  primary_index_member = c(TRUE, TRUE, FALSE, FALSE)
)

PRIMARY_FEATURES <- c("FT13109", "FT13135")

# These are upstream shape-screen labels, not proof of metabolite identity.
SUPPORTED_SHAPES <- c(
  "STRONG_SCREENING_SHAPE",
  "MODERATE_SCREENING_SHAPE"
)

PPM_LEVELS <- c(5L, 10L, 20L)

DIRS <- c(
  "00_INPUT_AUDIT",
  "01_SAMPLE_LEVEL_AUDIT",
  "02_FEATURE_AGE_EFFECTS",
  "03_INDEX_SENSITIVITY",
  "04_FIGURES",
  "05_REPORT"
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
  "05_REPORT",
  "STAGE152_V104_RUN_LOG.txt"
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

safe_num <- function(x) {
  suppressWarnings(as.numeric(as.character(x)))
}

is_supported_shape <- function(x) {
  x <- as.character(x)
  !is.na(x) & x %chin% SUPPORTED_SHAPES
}

safe_max <- function(x) {
  x <- safe_num(x)
  x <- x[is.finite(x)]
  if (!length(x)) return(NA_real_)
  max(x)
}

fmt_num <- function(x, digits = 4) {
  if (
    length(x) == 0L ||
    is.na(x[1]) ||
    !is.finite(suppressWarnings(as.numeric(x[1])))
  ) {
    return("NA")
  }

  formatC(
    as.numeric(x[1]),
    format = "fg",
    digits = digits,
    flag = "#"
  )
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

resolve_file <- function(root, subdir, filename, required = TRUE) {
  expected <- file.path(root, subdir, filename)

  if (file.exists(expected)) {
    return(normalizePath(
      expected,
      winslash = "/",
      mustWork = TRUE
    ))
  }

  found <- find_exact_file(root, filename)

  if (!is.na(found)) {
    return(normalizePath(
      found,
      winslash = "/",
      mustWork = TRUE
    ))
  }

  if (required) {
    stop(
      "Required input file not found: ",
      filename,
      "\nExpected: ",
      expected,
      "\nPlease extract Stage 1.5.1 v1.0.2 under: ",
      RESULT_ROOT
    )
  }

  NA_character_
}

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

# Return an age-group contrast on log2-transformed positive values.
# The reported fold contrast is the ratio of group geometric means.
calc_group_effect <- function(values, groups) {
  values <- safe_num(values)
  groups <- as.character(groups)

  keep <- is.finite(values) &
    values > 0 &
    !is.na(groups) &
    groups %chin% c("Young", "Aged")

  values <- values[keep]
  groups <- groups[keep]

  aged <- log2(values[groups == "Aged"])
  young <- log2(values[groups == "Young"])

  n_aged <- length(aged)
  n_young <- length(young)

  result <- data.table(
    n_Aged = n_aged,
    n_Young = n_young,
    geometric_mean_Aged = NA_real_,
    geometric_mean_Young = NA_real_,
    median_Aged = NA_real_,
    median_Young = NA_real_,
    Aged_vs_Young_fold_contrast = NA_real_,
    fold_contrast_CI95_low = NA_real_,
    fold_contrast_CI95_high = NA_real_,
    Welch_P_exploratory = NA_real_,
    Wilcoxon_P_exploratory = NA_real_,
    Welch_df = NA_real_
  )

  if (n_aged < 2L || n_young < 2L) {
    return(result)
  }

  result[
    ,
    `:=`(
      geometric_mean_Aged = 2^mean(aged),
      geometric_mean_Young = 2^mean(young),
      median_Aged = stats::median(2^aged),
      median_Young = stats::median(2^young),
      Aged_vs_Young_fold_contrast = 2^(mean(aged) - mean(young))
    )
  ]

  tt <- tryCatch(
    stats::t.test(
      aged,
      young,
      var.equal = FALSE
    ),
    error = function(e) NULL
  )

  wt <- tryCatch(
    suppressWarnings(
      stats::wilcox.test(
        aged,
        young,
        exact = FALSE,
        correct = TRUE
      )
    ),
    error = function(e) NULL
  )

  if (!is.null(tt)) {
    result[
      ,
      `:=`(
        fold_contrast_CI95_low = 2^unname(tt$conf.int[1]),
        fold_contrast_CI95_high = 2^unname(tt$conf.int[2]),
        Welch_P_exploratory = tt$p.value,
        Welch_df = unname(tt$parameter)
      )
    ]
  }

  if (!is.null(wt)) {
    result[
      ,
      Wilcoxon_P_exploratory := wt$p.value
    ]
  }

  result
}

save_plot_bundle <- function(plot_object, file_stem, width, height) {
  ggsave(
    filename = file.path(
      OUT_DIR,
      "04_FIGURES",
      paste0(file_stem, ".png")
    ),
    plot = plot_object,
    width = width,
    height = height,
    dpi = 600,
    bg = "white"
  )

  ggsave(
    filename = file.path(
      OUT_DIR,
      "04_FIGURES",
      paste0(file_stem, ".pdf")
    ),
    plot = plot_object,
    width = width,
    height = height,
    device = "pdf",
    bg = "white"
  )

  ggsave(
    filename = file.path(
      OUT_DIR,
      "04_FIGURES",
      paste0(file_stem, ".tiff")
    ),
    plot = plot_object,
    width = width,
    height = height,
    dpi = 600,
    device = "tiff",
    compression = "lzw",
    bg = "white"
  )
}

# ============================== 4. INPUT AUDIT ===============================

if (!dir.exists(STAGE151_DIR)) {
  stop(
    "Stage 1.5.1 v1.0.2 directory does not exist:\n",
    STAGE151_DIR,
    "\nExtract the Stage 1.5.1 ZIP under RESULT_ROOT."
  )
}

METRICS_FILE <- resolve_file(
  STAGE151_DIR,
  "01_SAMPLE_LEVEL",
  METRICS_FILENAME,
  required = TRUE
)

FEATURE_STATS_FILE <- resolve_file(
  STAGE151_DIR,
  "02_FEATURE_LEVEL",
  FEATURE_STATS_FILENAME,
  required = FALSE
)

input_audit <- data.table(
  input_name = c(
    "Stage 1.5.1 sample-level EIC metrics",
    "Stage 1.5.1 feature-level reassessment (optional)"
  ),
  file_name = c(
    METRICS_FILENAME,
    FEATURE_STATS_FILENAME
  ),
  found = c(
    file.exists(METRICS_FILE),
    !is.na(FEATURE_STATS_FILE) && file.exists(FEATURE_STATS_FILE)
  ),
  path = c(
    METRICS_FILE,
    ifelse(is.na(FEATURE_STATS_FILE), "", FEATURE_STATS_FILE)
  ),
  size_MB = c(
    file.info(METRICS_FILE)$size / 1024^2,
    if (
      !is.na(FEATURE_STATS_FILE) &&
      file.exists(FEATURE_STATS_FILE)
    ) {
      file.info(FEATURE_STATS_FILE)$size / 1024^2
    } else {
      NA_real_
    }
  )
)

input_audit[, size_MB := round(size_MB, 4)]

fwrite(
  input_audit,
  file.path(
    OUT_DIR,
    "00_INPUT_AUDIT",
    "STAGE152_V104_INPUT_FILE_AUDIT.csv"
  )
)

log_msg("Stage 1.3.2.2.1.5.2 v1.0.4 started.")
log_msg("R version: ", R.version.string)
log_msg("Stage 1.5.1 input directory: ", STAGE151_DIR)
log_msg("Sample metrics: ", METRICS_FILE)
log_msg(
  "Optional feature statistics: ",
  ifelse(is.na(FEATURE_STATS_FILE), "not found", FEATURE_STATS_FILE)
)
log_msg("Output directory: ", OUT_DIR)

# ================================ 5. READ DATA ===============================

metrics <- fread(
  METRICS_FILE,
  data.table = TRUE,
  check.names = FALSE
)

required_metric_columns <- c(
  "feature_id",
  "sample_id",
  "sample_type",
  "group",
  "auc_5ppm",
  "auc_10ppm",
  "auc_20ppm",
  "eic_shape_screen",
  "eic_signal_present",
  "eic_snr_robust",
  "eic_fwhm_seconds",
  "eic_scans_above_halfmax",
  "eic_apex_offset_from_expected_seconds"
)

require_columns(
  metrics,
  required_metric_columns,
  "TARGETED_EIC_SAMPLE_METRICS.csv"
)

metrics[, feature_id := as.character(feature_id)]
metrics[, sample_id := as.character(sample_id)]
metrics[, sample_type := as.character(sample_type)]
metrics[, group := as.character(group)]
metrics[, eic_shape_screen := as.character(eic_shape_screen)]

# Restrict to the four prespecified candidate features.
target_metrics <- copy(
  metrics[feature_id %chin% TARGETS$feature_id]
)

bio <- copy(
  target_metrics[sample_type == "Biological"]
)

blank <- copy(
  target_metrics[sample_type == "Blank"]
)

bio[, auc_5ppm := safe_num(auc_5ppm)]
bio[, auc_10ppm := safe_num(auc_10ppm)]
bio[, auc_20ppm := safe_num(auc_20ppm)]
bio[, eic_snr_robust := safe_num(eic_snr_robust)]
bio[, eic_fwhm_seconds := safe_num(eic_fwhm_seconds)]
bio[, eic_scans_above_halfmax := safe_num(eic_scans_above_halfmax)]
bio[, eic_apex_offset_from_expected_seconds :=
      safe_num(eic_apex_offset_from_expected_seconds)]

blank[, auc_5ppm := safe_num(auc_5ppm)]
blank[, auc_10ppm := safe_num(auc_10ppm)]
blank[, auc_20ppm := safe_num(auc_20ppm)]

if (uniqueN(bio$sample_id) != 20L) {
  stop(
    "Expected 20 biological samples; observed ",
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
    "Expected 10 Young and 10 Aged samples. ",
    "Check sample mapping before analysis."
  )
}

if (nrow(bio) != 80L) {
  stop(
    "Expected 80 biological sample-feature records (20 x 4); observed ",
    nrow(bio),
    "."
  )
}

if (anyDuplicated(bio[, .(sample_id, feature_id)]) > 0L) {
  stop("Duplicate biological sample-feature records detected.")
}

for (fid in TARGETS$feature_id) {
  if (uniqueN(bio[feature_id == fid, sample_id]) != 20L) {
    stop(
      "Feature ", fid,
      " does not have exactly 20 biological sample records."
    )
  }
}

if (
  any(!is.finite(bio$auc_5ppm)) ||
  any(!is.finite(bio$auc_10ppm)) ||
  any(!is.finite(bio$auc_20ppm)) ||
  any(bio$auc_5ppm <= 0) ||
  any(bio$auc_10ppm <= 0) ||
  any(bio$auc_20ppm <= 0)
) {
  stop(
    "Non-positive or missing biological AUC values detected ",
    "for one or more target features."
  )
}

sample_audit <- data.table(
  audit_item = c(
    "Biological samples",
    "Young samples",
    "Aged samples",
    "Biological sample-feature records",
    "Blank samples",
    "Blank sample-feature records",
    "Target features"
  ),
  value = c(
    uniqueN(bio$sample_id),
    group_audit[group == "Young", N],
    group_audit[group == "Aged", N],
    nrow(bio),
    uniqueN(blank$sample_id),
    nrow(blank),
    length(TARGETS$feature_id)
  )
)

fwrite(
  sample_audit,
  file.path(
    OUT_DIR,
    "00_INPUT_AUDIT",
    "STAGE152_V104_SAMPLE_AUDIT.csv"
  )
)

# ====================== 6. BUILD SAMPLE-LEVEL WIDE MATRIX =====================

sample_wide <- unique(
  bio[, .(sample_id, group)]
)

for (fid in TARGETS$feature_id) {
  d <- copy(
    bio[
      feature_id == fid,
      .(
        sample_id,
        auc_5ppm,
        auc_10ppm,
        auc_20ppm,
        eic_shape_screen,
        eic_signal_present,
        eic_snr_robust,
        eic_fwhm_seconds,
        eic_scans_above_halfmax,
        eic_apex_offset_from_expected_seconds
      )
    ]
  )

  old_names <- setdiff(names(d), "sample_id")
  new_names <- paste0(fid, "_", old_names)

  setnames(
    d,
    old = old_names,
    new = new_names
  )

  sample_wide <- merge(
    sample_wide,
    d,
    by = "sample_id",
    all.x = TRUE,
    sort = FALSE
  )
}

setorder(sample_wide, group, sample_id)

for (fid in TARGETS$feature_id) {
  shape_col <- paste0(fid, "_eic_shape_screen")
  pass_col <- paste0(fid, "_shape_pass")

  sample_wide[
    ,
    (pass_col) := is_supported_shape(get(shape_col))
  ]
}

sample_wide[
  ,
  both_primary_shape_supported :=
    FT13109_shape_pass & FT13135_shape_pass
]

# The same sample must pass both primary feature-level shape screens.
# No between-sample pairing or repeated-measures assumption is made.
for (ppm in PPM_LEVELS) {
  nadp_col <- paste0("FT13109_auc_", ppm, "ppm")
  nadph_col <- paste0("FT13135_auc_", ppm, "ppm")
  index_col <- paste0("relative_EIC_index_", ppm, "ppm")

  sample_wide[
    ,
    (index_col) := get(nadph_col) / get(nadp_col)
  ]
}

if (
  any(!is.finite(sample_wide$relative_EIC_index_10ppm)) ||
  any(sample_wide$relative_EIC_index_10ppm <= 0)
) {
  stop("Invalid 10-ppm relative EIC index values.")
}

fwrite(
  sample_wide,
  file.path(
    OUT_DIR,
    "01_SAMPLE_LEVEL_AUDIT",
    "PRIMARY_PAIR_SAMPLE_LEVEL_QUALITY_AND_INDEX_AUDIT.csv"
  )
)

# Long-format feature-level sample audit.
sample_long <- copy(
  bio[
    ,
    .(
      sample_id,
      group,
      feature_id,
      target_label,
      target_adduct,
      auc_5ppm,
      auc_10ppm,
      auc_20ppm,
      eic_shape_screen,
      eic_signal_present,
      eic_snr_robust,
      eic_fwhm_seconds,
      eic_scans_above_halfmax,
      eic_apex_offset_from_expected_seconds
    )
  ]
)

sample_long <- merge(
  sample_long,
  TARGETS[, .(feature_id, evidence_role, primary_index_member)],
  by = "feature_id",
  all.x = TRUE
)

sample_long[
  ,
  shape_pass := is_supported_shape(eic_shape_screen)
]

fwrite(
  sample_long,
  file.path(
    OUT_DIR,
    "01_SAMPLE_LEVEL_AUDIT",
    "ALL_FOUR_FEATURES_SAMPLE_LEVEL_SHAPE_AUDIT.csv"
  )
)

# =========================== 7. SHAPE SUPPORT AUDIT ===========================

support_rows <- list()

for (fid in TARGETS$feature_id) {
  d <- bio[feature_id == fid]
  pass <- is_supported_shape(d$eic_shape_screen)

  n_a <- sum(pass[d$group == "Aged"], na.rm = TRUE)
  n_y <- sum(pass[d$group == "Young"], na.rm = TRUE)
  n_a_total <- sum(d$group == "Aged")
  n_y_total <- sum(d$group == "Young")

  fisher_p <- tryCatch(
    stats::fisher.test(
      matrix(
        c(
          n_a,
          n_a_total - n_a,
          n_y,
          n_y_total - n_y
        ),
        nrow = 2,
        byrow = TRUE
      )
    )$p.value,
    error = function(e) NA_real_
  )

  support_rows[[length(support_rows) + 1L]] <- data.table(
    feature_id = fid,
    target_label = TARGETS[feature_id == fid, target_label],
    support_definition = paste(
      SUPPORTED_SHAPES,
      collapse = " OR "
    ),
    n_Aged_total = n_a_total,
    n_Aged_shape_supported = n_a,
    Aged_support_fraction = n_a / n_a_total,
    n_Young_total = n_y_total,
    n_Young_shape_supported = n_y,
    Young_support_fraction = n_y / n_y_total,
    Aged_minus_Young_support_fraction =
      n_a / n_a_total - n_y / n_y_total,
    Fisher_exact_P_exploratory = fisher_p
  )
}

n_a_both <- sum(
  sample_wide$both_primary_shape_supported[
    sample_wide$group == "Aged"
  ],
  na.rm = TRUE
)

n_y_both <- sum(
  sample_wide$both_primary_shape_supported[
    sample_wide$group == "Young"
  ],
  na.rm = TRUE
)

fisher_both <- tryCatch(
  stats::fisher.test(
    matrix(
      c(
        n_a_both,
        10L - n_a_both,
        n_y_both,
        10L - n_y_both
      ),
      nrow = 2,
      byrow = TRUE
    )
  )$p.value,
  error = function(e) NA_real_
)

support_rows[[length(support_rows) + 1L]] <- data.table(
  feature_id = "PRIMARY_PAIR_BOTH",
  target_label = "FT13109 and FT13135 both pass in the same sample",
  support_definition = paste(
    "FT13109 and FT13135 each pass",
    paste(SUPPORTED_SHAPES, collapse = " OR ")
  ),
  n_Aged_total = 10L,
  n_Aged_shape_supported = n_a_both,
  Aged_support_fraction = n_a_both / 10,
  n_Young_total = 10L,
  n_Young_shape_supported = n_y_both,
  Young_support_fraction = n_y_both / 10,
  Aged_minus_Young_support_fraction =
    n_a_both / 10 - n_y_both / 10,
  Fisher_exact_P_exploratory = fisher_both
)

shape_support_summary <- rbindlist(
  support_rows,
  use.names = TRUE,
  fill = TRUE
)

fwrite(
  shape_support_summary,
  file.path(
    OUT_DIR,
    "01_SAMPLE_LEVEL_AUDIT",
    "CHROMATOGRAPHIC_SHAPE_SUPPORT_BY_FEATURE_AND_GROUP.csv"
  )
)

# ============================ 8. BLANK AUDIT =================================

blank_summary_rows <- list()

for (fid in TARGETS$feature_id) {
  d <- blank[feature_id == fid]

  if ("eic_signal_present" %in% names(d)) {
    signal_flag <- as.logical(d$eic_signal_present)
    n_signal <- sum(signal_flag, na.rm = TRUE)
  } else {
    n_signal <- sum(
      !is.na(d$eic_shape_screen) &
        d$eic_shape_screen != "NO_MZ_SIGNAL_IN_WINDOW"
    )
  }

  blank_summary_rows[[length(blank_summary_rows) + 1L]] <- data.table(
    feature_id = fid,
    target_label = TARGETS[feature_id == fid, target_label],
    n_blank_samples = uniqueN(d$sample_id),
    n_blank_signal_present = n_signal,
    max_blank_AUC_5ppm = safe_max(d$auc_5ppm),
    max_blank_AUC_10ppm = safe_max(d$auc_10ppm),
    max_blank_AUC_20ppm = safe_max(d$auc_20ppm),
    blank_shape_labels = paste(
      sort(unique(na.omit(d$eic_shape_screen))),
      collapse = "; "
    )
  )
}

blank_summary <- rbindlist(blank_summary_rows)

fwrite(
  blank_summary,
  file.path(
    OUT_DIR,
    "01_SAMPLE_LEVEL_AUDIT",
    "FOUR_CANDIDATE_BLANK_SIGNAL_SUMMARY.csv"
  )
)

# ======================== 9. FEATURE AGE-EFFECT AUDIT ========================

feature_effect_rows <- list()

for (fid in TARGETS$feature_id) {
  d_all <- copy(bio[feature_id == fid])
  d_shape <- copy(
    d_all[is_supported_shape(eic_shape_screen)]
  )

  all_effect <- calc_group_effect(
    d_all$auc_10ppm,
    d_all$group
  )

  shape_effect <- calc_group_effect(
    d_shape$auc_10ppm,
    d_shape$group
  )

  feature_effect_rows[[length(feature_effect_rows) + 1L]] <- cbind(
    data.table(
      feature_id = fid,
      target_label = TARGETS[feature_id == fid, target_label],
      analysis_set = "ALL_BIOLOGICAL_SAMPLES",
      analysis_note = "Unrestricted Stage 1.5.1 sample set; 10 per age group."
    ),
    all_effect
  )

  feature_effect_rows[[length(feature_effect_rows) + 1L]] <- cbind(
    data.table(
      feature_id = fid,
      target_label = TARGETS[feature_id == fid, target_label],
      analysis_set = "FEATURE_SPECIFIC_SHAPE_SUPPORTED_ONLY",
      analysis_note = paste(
        "Only this feature's own upstream shape-supported samples;",
        "exploratory selected subset, not a replacement for the full analysis."
      )
    ),
    shape_effect
  )
}

feature_age_effects <- rbindlist(
  feature_effect_rows,
  use.names = TRUE,
  fill = TRUE
)

# Import original Stage 1.5.1 FDR context when available.
# No FDR is recalculated on the small shape-restricted subsets.
if (
  !is.na(FEATURE_STATS_FILE) &&
  file.exists(FEATURE_STATS_FILE)
) {
  feature_stats <- fread(
    FEATURE_STATS_FILE,
    data.table = TRUE,
    check.names = FALSE
  )

  require_columns(
    feature_stats,
    "feature_id",
    "Stage 1.5.1 feature-level reassessment"
  )

  optional_stat_cols <- c(
    "fold_change_aged_vs_young",
    "welch_p",
    "wilcoxon_p",
    "welch_FDR_BH_54",
    "wilcoxon_FDR_BH_54",
    "chromatographic_support_class",
    "feature_disposition"
  )

  for (nm in optional_stat_cols) {
    if (!nm %in% names(feature_stats)) {
      feature_stats[, (nm) := NA]
    }
  }

  imported_context <- feature_stats[
    feature_id %chin% TARGETS$feature_id,
    .(
      feature_id,
      imported_Stage151_FC = fold_change_aged_vs_young,
      imported_Stage151_Welch_P = welch_p,
      imported_Stage151_Wilcoxon_P = wilcoxon_p,
      imported_Stage151_Welch_FDR_BH_54 = welch_FDR_BH_54,
      imported_Stage151_Wilcoxon_FDR_BH_54 = wilcoxon_FDR_BH_54,
      imported_chromatographic_support_class =
        chromatographic_support_class,
      imported_feature_disposition = feature_disposition
    )
  ]

  if (anyDuplicated(imported_context$feature_id)) {
    stop(
      "The optional Stage 1.5.1 feature-level reassessment has ",
      "duplicate target feature rows."
    )
  }

  feature_age_effects <- merge(
    feature_age_effects,
    imported_context,
    by = "feature_id",
    all.x = TRUE
  )
} else {
  feature_age_effects[
    ,
    `:=`(
      imported_Stage151_FC = NA_real_,
      imported_Stage151_Welch_P = NA_real_,
      imported_Stage151_Wilcoxon_P = NA_real_,
      imported_Stage151_Welch_FDR_BH_54 = NA_real_,
      imported_Stage151_Wilcoxon_FDR_BH_54 = NA_real_,
      imported_chromatographic_support_class = NA_character_,
      imported_feature_disposition = NA_character_
    )
  ]
}

fwrite(
  feature_age_effects,
  file.path(
    OUT_DIR,
    "02_FEATURE_AGE_EFFECTS",
    "FEATURE_AGE_EFFECTS_ALL_VS_FEATURE_SHAPE_SUPPORTED.csv"
  )
)

fdr_context_output <- unique(
  feature_age_effects[
    analysis_set == "ALL_BIOLOGICAL_SAMPLES",
    .(
      feature_id,
      target_label,
      imported_Stage151_FC,
      imported_Stage151_Welch_P,
      imported_Stage151_Wilcoxon_P,
      imported_Stage151_Welch_FDR_BH_54,
      imported_Stage151_Wilcoxon_FDR_BH_54,
      imported_chromatographic_support_class,
      imported_feature_disposition
    )
  ]
)

fwrite(
  fdr_context_output,
  file.path(
    OUT_DIR,
    "02_FEATURE_AGE_EFFECTS",
    "IMPORTED_STAGE151_FDR_CONTEXT_NOT_RECALCULATED.csv"
  )
)

# ====================== 10. RELATIVE INDEX SENSITIVITY =======================

summarize_index_set <- function(data, ppm, analysis_set) {
  index_col <- paste0("relative_EIC_index_", ppm, "ppm")

  d <- copy(data)

  if (analysis_set == "STRICT_BOTH_FEATURES_SHAPE_SUPPORTED") {
    d <- d[both_primary_shape_supported == TRUE]
  }

  stats <- calc_group_effect(
    d[[index_col]],
    d$group
  )

  cbind(
    data.table(
      ppm_tolerance = as.integer(ppm),
      analysis_set = analysis_set,
      index_definition =
        "FT13135 NADPH-associated [M+H]+ EIC AUC / FT13109 NADP+-associated [M+H]+ EIC AUC",
      quality_filter = if (
        analysis_set == "ALL_BIOLOGICAL_SAMPLES"
      ) {
        "No chromatographic shape exclusion; all 20 biological samples."
      } else {
        paste(
          "Same sample must pass both FT13109 and FT13135 shape screens:",
          paste(SUPPORTED_SHAPES, collapse = " OR "),
          "."
        )
      },
      interpretation_boundary =
        "Uncalibrated relative EIC signal index; not a molar redox ratio."
    ),
    stats
  )
}

index_summary_rows <- list()

for (ppm in PPM_LEVELS) {
  index_summary_rows[[length(index_summary_rows) + 1L]] <-
    summarize_index_set(
      sample_wide,
      ppm,
      "ALL_BIOLOGICAL_SAMPLES"
    )

  index_summary_rows[[length(index_summary_rows) + 1L]] <-
    summarize_index_set(
      sample_wide,
      ppm,
      "STRICT_BOTH_FEATURES_SHAPE_SUPPORTED"
    )
}

index_sensitivity <- rbindlist(
  index_summary_rows,
  use.names = TRUE,
  fill = TRUE
)

fwrite(
  index_sensitivity,
  file.path(
    OUT_DIR,
    "03_INDEX_SENSITIVITY",
    "RELATIVE_EIC_INDEX_ALL_VS_STRICT_5_10_20PPM.csv"
  )
)

# Explicit sample-level values for the unrestricted and strict sets.
index_sample_values <- copy(
  sample_wide[
    ,
    .(
      sample_id,
      group,
      FT13109_shape_screen = FT13109_eic_shape_screen,
      FT13135_shape_screen = FT13135_eic_shape_screen,
      FT13109_shape_pass,
      FT13135_shape_pass,
      both_primary_shape_supported,
      relative_EIC_index_5ppm,
      relative_EIC_index_10ppm,
      relative_EIC_index_20ppm
    )
  ]
)

index_sample_values[
  ,
  analysis_set := fifelse(
    both_primary_shape_supported,
    "INCLUDED_IN_ALL_AND_STRICT",
    "INCLUDED_IN_ALL_ONLY"
  )
]

fwrite(
  index_sample_values,
  file.path(
    OUT_DIR,
    "03_INDEX_SENSITIVITY",
    "RELATIVE_EIC_INDEX_SAMPLE_VALUES_AND_STRICT_INCLUSION.csv"
  )
)

# ======================= 11. LEAVE-ONE-OUT INFLUENCE =========================

make_loo_table <- function(data, index_col, analysis_set) {
  d <- copy(data)

  if (analysis_set == "STRICT_BOTH_FEATURES_SHAPE_SUPPORTED") {
    d <- d[both_primary_shape_supported == TRUE]
  }

  if (nrow(d) < 5L) {
    return(data.table())
  }

  rows <- vector("list", nrow(d))

  for (i in seq_len(nrow(d))) {
    reduced <- d[-i]

    effect <- calc_group_effect(
      reduced[[index_col]],
      reduced$group
    )

    rows[[i]] <- cbind(
      data.table(
        analysis_set = analysis_set,
        ppm_tolerance = 10L,
        sample_removed = d$sample_id[i],
        group_removed = d$group[i]
      ),
      effect
    )
  }

  rbindlist(rows, use.names = TRUE, fill = TRUE)
}

loo_all <- make_loo_table(
  sample_wide,
  "relative_EIC_index_10ppm",
  "ALL_BIOLOGICAL_SAMPLES"
)

loo_strict <- make_loo_table(
  sample_wide,
  "relative_EIC_index_10ppm",
  "STRICT_BOTH_FEATURES_SHAPE_SUPPORTED"
)

loo_table <- rbindlist(
  list(loo_all, loo_strict),
  use.names = TRUE,
  fill = TRUE
)

fwrite(
  loo_table,
  file.path(
    OUT_DIR,
    "03_INDEX_SENSITIVITY",
    "RELATIVE_EIC_INDEX_LEAVE_ONE_OUT_10PPM.csv"
  )
)

loo_summary <- loo_table[
  ,
  .(
    n_leave_one_out_runs = .N,
    min_fold_contrast = if (all(is.na(Aged_vs_Young_fold_contrast))) {
      NA_real_
    } else {
      min(Aged_vs_Young_fold_contrast, na.rm = TRUE)
    },
    max_fold_contrast = if (all(is.na(Aged_vs_Young_fold_contrast))) {
      NA_real_
    } else {
      max(Aged_vs_Young_fold_contrast, na.rm = TRUE)
    },
    min_Welch_P = if (all(is.na(Welch_P_exploratory))) {
      NA_real_
    } else {
      min(Welch_P_exploratory, na.rm = TRUE)
    },
    max_Welch_P = if (all(is.na(Welch_P_exploratory))) {
      NA_real_
    } else {
      max(Welch_P_exploratory, na.rm = TRUE)
    }
  ),
  by = "analysis_set"
]

fwrite(
  loo_summary,
  file.path(
    OUT_DIR,
    "03_INDEX_SENSITIVITY",
    "RELATIVE_EIC_INDEX_LEAVE_ONE_OUT_SUMMARY.csv"
  )
)

# =============================== 12. FIGURES ================================

# Figure 1: Full-sample versus strict quality-restricted index at 10 ppm.
plot_all <- sample_wide[
  ,
  .(
    sample_id,
    group,
    relative_EIC_index = relative_EIC_index_10ppm,
    analysis_set = "All biological samples (n=20)",
    both_primary_shape_supported
  )
]

plot_strict <- sample_wide[
  both_primary_shape_supported == TRUE,
  .(
    sample_id,
    group,
    relative_EIC_index = relative_EIC_index_10ppm,
    analysis_set = "Both features shape-supported (n=7)",
    both_primary_shape_supported
  )
]

index_plot_data <- rbindlist(
  list(plot_all, plot_strict),
  use.names = TRUE,
  fill = TRUE
)

index_plot_data[
  ,
  group := factor(group, levels = c("Young", "Aged"))
]

index_plot_data[
  ,
  analysis_set := factor(
    analysis_set,
    levels = c(
      "All biological samples (n=20)",
      "Both features shape-supported (n=7)"
    )
  )
]

p1 <- ggplot(
  index_plot_data,
  aes(
    x = group,
    y = relative_EIC_index
  )
) +
  geom_boxplot(
    width = 0.55,
    outlier.shape = NA
  ) +
  geom_jitter(
    aes(shape = both_primary_shape_supported),
    width = 0.10,
    height = 0,
    size = 2.1,
    alpha = 0.85
  ) +
  facet_wrap(
    ~ analysis_set,
    scales = "free_y"
  ) +
  scale_y_log10() +
  labs(
    title = "Quality-restricted sensitivity analysis of the relative EIC index",
    subtitle = paste(
      "FT13135 [M+H]+ / FT13109 [M+H]+; uncalibrated signal index,",
      "not a molar NADPH/NADP+ ratio"
    ),
    x = NULL,
    y = "Relative EIC signal index (log10 scale)",
    shape = "Both primary features pass shape screen"
  ) +
  theme_bw(base_size = 10) +
  theme(
    plot.title = element_text(face = "bold"),
    panel.grid.minor = element_blank(),
    strip.text = element_text(face = "bold")
  )

save_plot_bundle(
  p1,
  "FIG1_RELATIVE_EIC_INDEX_ALL_VS_STRICT_10PPM",
  width = 10,
  height = 5.8
)

# Figure 2: Feature-level EIC AUC, unrestricted and feature-specific shape set.
primary_plot_rows <- list()

for (fid in PRIMARY_FEATURES) {
  d <- copy(bio[feature_id == fid])

  label <- TARGETS[feature_id == fid, target_label]

  d_all <- copy(d)
  d_all[
    ,
    `:=`(
      analysis_set = "All samples",
      plot_label = label
    )
  ]

  d_shape <- copy(
    d[is_supported_shape(eic_shape_screen)]
  )

  d_shape[
    ,
    `:=`(
      analysis_set = "Feature shape-supported only",
      plot_label = label
    )
  ]

  primary_plot_rows[[length(primary_plot_rows) + 1L]] <- d_all
  primary_plot_rows[[length(primary_plot_rows) + 1L]] <- d_shape
}

primary_plot_data <- rbindlist(
  primary_plot_rows,
  use.names = TRUE,
  fill = TRUE
)

primary_plot_data[
  ,
  group := factor(group, levels = c("Young", "Aged"))
]

primary_plot_data[
  ,
  analysis_set := factor(
    analysis_set,
    levels = c(
      "All samples",
      "Feature shape-supported only"
    )
  )
]

p2 <- ggplot(
  primary_plot_data,
  aes(
    x = group,
    y = auc_10ppm
  )
) +
  geom_boxplot(
    width = 0.55,
    outlier.shape = NA
  ) +
  geom_jitter(
    width = 0.10,
    height = 0,
    size = 1.8,
    alpha = 0.8
  ) +
  facet_grid(
    plot_label ~ analysis_set,
    scales = "free_y"
  ) +
  scale_y_log10() +
  labs(
    title = "Primary NADP(H)-associated EIC AUC by age group",
    subtitle = "Shape-restricted panels use feature-specific screening only",
    x = NULL,
    y = "EIC AUC at 10 ppm (log10 scale)"
  ) +
  theme_bw(base_size = 10) +
  theme(
    plot.title = element_text(face = "bold"),
    panel.grid.minor = element_blank(),
    strip.text = element_text(size = 8)
  )

save_plot_bundle(
  p2,
  "FIG2_PRIMARY_FEATURE_AUC_ALL_VS_FEATURE_SHAPE_SUPPORTED",
  width = 10,
  height = 7
)

# Figure 3: Sample-by-feature chromatographic shape-screen heatmap.
shape_columns <- paste0(
  TARGETS$feature_id,
  "_eic_shape_screen"
)

shape_long <- melt(
  sample_wide,
  id.vars = c("sample_id", "group"),
  measure.vars = shape_columns,
  variable.name = "feature_key",
  value.name = "shape_class"
)

shape_long[
  ,
  feature_id := sub("_eic_shape_screen$", "", feature_key)
]

shape_long[
  ,
  target_label := TARGETS$target_label[
    match(feature_id, TARGETS$feature_id)
  ]
]

shape_long[
  ,
  shape_class := factor(
    shape_class,
    levels = c(
      "STRONG_SCREENING_SHAPE",
      "MODERATE_SCREENING_SHAPE",
      "SIGNAL_PRESENT_NOISE_ESTIMATE_UNRESOLVED",
      "WEAK_OR_UNRESOLVED_CHROMATOGRAPHIC_SHAPE",
      "NO_MZ_SIGNAL_IN_WINDOW"
    )
  )
]

sample_levels <- sample_wide[
  order(
    factor(group, levels = c("Aged", "Young")),
    sample_id
  ),
  sample_id
]

shape_long[
  ,
  sample_id := factor(
    sample_id,
    levels = rev(sample_levels)
  )
]

p3 <- ggplot(
  shape_long,
  aes(
    x = target_label,
    y = sample_id,
    fill = shape_class
  )
) +
  geom_tile(
    color = "white",
    linewidth = 0.35
  ) +
  labs(
    title = "Sample-level chromatographic shape-screen status",
    subtitle = "Upstream screening categories; not metabolite identity confirmation",
    x = NULL,
    y = NULL,
    fill = "Shape-screen category"
  ) +
  theme_bw(base_size = 9) +
  theme(
    plot.title = element_text(face = "bold"),
    panel.grid = element_blank(),
    axis.text.x = element_text(
      angle = 25,
      hjust = 1,
      vjust = 1
    ),
    axis.text.y = element_text(size = 7),
    legend.position = "bottom"
  )

save_plot_bundle(
  p3,
  "FIG3_SAMPLE_LEVEL_CHROMATOGRAPHIC_SHAPE_SCREEN_HEATMAP",
  width = 10,
  height = 8
)

# Figure 4: Leave-one-out effect contrasts for the 10-ppm index.
if (nrow(loo_table)) {
  loo_plot <- copy(loo_table)

  loo_plot[
    ,
    analysis_set_label := fifelse(
      analysis_set == "ALL_BIOLOGICAL_SAMPLES",
      "All samples",
      "Strict shape-supported subset"
    )
  ]

  loo_plot[
    ,
    sample_removed := factor(
      sample_removed,
      levels = rev(unique(sample_removed))
    )
  ]

  p4 <- ggplot(
    loo_plot,
    aes(
      x = Aged_vs_Young_fold_contrast,
      y = sample_removed
    )
  ) +
    geom_vline(
      xintercept = 1,
      linetype = 2,
      linewidth = 0.45
    ) +
    geom_point(
      size = 1.8,
      na.rm = TRUE
    ) +
    facet_wrap(
      ~ analysis_set_label,
      scales = "free_y"
    ) +
    scale_x_log10() +
    labs(
      title = "Leave-one-sample-out sensitivity of the relative EIC index",
      subtitle = "10-ppm extraction; each point is the Aged/Young geometric-mean contrast after removing one sample",
      x = "Aged / Young fold contrast in relative EIC index (log10 scale)",
      y = "Sample removed"
    ) +
    theme_bw(base_size = 9) +
    theme(
      plot.title = element_text(face = "bold"),
      panel.grid.minor = element_blank(),
      strip.text = element_text(face = "bold")
    )

  save_plot_bundle(
    p4,
    "FIG4_RELATIVE_EIC_INDEX_LEAVE_ONE_OUT_10PPM",
    width = 10,
    height = 8
  )
}

# =============================== 13. FINAL REPORT ============================

idx_all_10 <- index_sensitivity[
  ppm_tolerance == 10L &
    analysis_set == "ALL_BIOLOGICAL_SAMPLES"
]

idx_strict_10 <- index_sensitivity[
  ppm_tolerance == 10L &
    analysis_set == "STRICT_BOTH_FEATURES_SHAPE_SUPPORTED"
]

idx_all_5 <- index_sensitivity[
  ppm_tolerance == 5L &
    analysis_set == "ALL_BIOLOGICAL_SAMPLES"
]

idx_all_20 <- index_sensitivity[
  ppm_tolerance == 20L &
    analysis_set == "ALL_BIOLOGICAL_SAMPLES"
]

idx_strict_5 <- index_sensitivity[
  ppm_tolerance == 5L &
    analysis_set == "STRICT_BOTH_FEATURES_SHAPE_SUPPORTED"
]

idx_strict_20 <- index_sensitivity[
  ppm_tolerance == 20L &
    analysis_set == "STRICT_BOTH_FEATURES_SHAPE_SUPPORTED"
]

loo_all_summary <- loo_summary[
  analysis_set == "ALL_BIOLOGICAL_SAMPLES"
]

loo_strict_summary <- loo_summary[
  analysis_set == "STRICT_BOTH_FEATURES_SHAPE_SUPPORTED"
]

strict_ids <- sample_wide[
  both_primary_shape_supported == TRUE,
  sample_id
]

strict_aged_ids <- sample_wide[
  both_primary_shape_supported == TRUE &
    group == "Aged",
  sample_id
]

strict_young_ids <- sample_wide[
  both_primary_shape_supported == TRUE &
    group == "Young",
  sample_id
]

get_feature_effect_row <- function(fid, set_name) {
  x <- feature_age_effects[
    feature_id == fid &
      analysis_set == set_name
  ]

  if (nrow(x) != 1L) {
    return(NULL)
  }

  x
}

nadp_all <- get_feature_effect_row(
  "FT13109",
  "ALL_BIOLOGICAL_SAMPLES"
)

nadp_shape <- get_feature_effect_row(
  "FT13109",
  "FEATURE_SPECIFIC_SHAPE_SUPPORTED_ONLY"
)

nadph_all <- get_feature_effect_row(
  "FT13135",
  "ALL_BIOLOGICAL_SAMPLES"
)

nadph_shape <- get_feature_effect_row(
  "FT13135",
  "FEATURE_SPECIFIC_SHAPE_SUPPORTED_ONLY"
)

report_lines <- c(
  "Stage 1.3.2.2.1.5.2",
  "Quality-Restricted NADP(H) Redox Index Sensitivity Analysis",
  "Version: v1.0.4",
  paste0("Generated: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  "",
  "1. RUN STATUS",
  "- Stage completed using saved Stage 1.5.1 sample-level EIC metrics.",
  "- No mzML files were read.",
  "- No XCMS processing, RT alignment, peak grouping, or gap filling was run.",
  paste0("- Biological samples: ", uniqueN(bio$sample_id), " (Young=10; Aged=10)."),
  paste0("- Target feature records: ", nrow(bio), "."),
  "",
  "2. QUALITY SCREEN DEFINITION",
  paste0(
    "- Shape-supported categories: ",
    paste(SUPPORTED_SHAPES, collapse = " OR "),
    "."
  ),
  "- This is an upstream screening classification and is not authentic-standard confirmation.",
  "- Strict index subset requires BOTH FT13109 and FT13135 to pass in the SAME biological sample.",
  paste0(
    "- Strict subset size: Aged=",
    length(strict_aged_ids),
    "; Young=",
    length(strict_young_ids),
    "."
  ),
  paste0(
    "- Strict Aged samples: ",
    paste(strict_aged_ids, collapse = ", "),
    "."
  ),
  paste0(
    "- Strict Young samples: ",
    paste(strict_young_ids, collapse = ", "),
    "."
  ),
  "",
  "3. CHROMATOGRAPHIC SUPPORT",
  paste0(
    "- FT13109 [M+H]+ support: Aged ",
    shape_support_summary[feature_id == "FT13109", n_Aged_shape_supported],
    "/10; Young ",
    shape_support_summary[feature_id == "FT13109", n_Young_shape_supported],
    "/10."
  ),
  paste0(
    "- FT13135 [M+H]+ support: Aged ",
    shape_support_summary[feature_id == "FT13135", n_Aged_shape_supported],
    "/10; Young ",
    shape_support_summary[feature_id == "FT13135", n_Young_shape_supported],
    "/10."
  ),
  paste0(
    "- Both primary features supported in the same sample: Aged ",
    n_a_both,
    "/10; Young ",
    n_y_both,
    "/10."
  ),
  "",
  "4. FEATURE-LEVEL AGE EFFECTS",
  paste0(
    "- FT13109 unrestricted Aged/Young EIC AUC fold contrast=",
    fmt_num(nadp_all$Aged_vs_Young_fold_contrast, 3),
    "; Welch P=",
    fmt_num(nadp_all$Welch_P_exploratory, 4),
    "."
  ),
  paste0(
    "- FT13109 shape-supported-only fold contrast=",
    fmt_num(nadp_shape$Aged_vs_Young_fold_contrast, 3),
    "; n Aged=",
    nadp_shape$n_Aged,
    "; n Young=",
    nadp_shape$n_Young,
    "; Welch P=",
    fmt_num(nadp_shape$Welch_P_exploratory, 4),
    "."
  ),
  paste0(
    "- FT13135 unrestricted Aged/Young EIC AUC fold contrast=",
    fmt_num(nadph_all$Aged_vs_Young_fold_contrast, 3),
    "; Welch P=",
    fmt_num(nadph_all$Welch_P_exploratory, 4),
    "."
  ),
  paste0(
    "- FT13135 shape-supported-only fold contrast=",
    fmt_num(nadph_shape$Aged_vs_Young_fold_contrast, 3),
    "; n Aged=",
    nadph_shape$n_Aged,
    "; n Young=",
    nadph_shape$n_Young,
    "; Welch P=",
    fmt_num(nadph_shape$Welch_P_exploratory, 4),
    "."
  ),
  "- Shape-restricted feature-level tests are exploratory and are not adjusted for selection induced by the shape screen.",
  "",
  "5. RELATIVE EIC INDEX SENSITIVITY",
  "- Index definition: FT13135 [M+H]+ EIC AUC / FT13109 [M+H]+ EIC AUC.",
  "- The index is uncalibrated and is NOT a molar NADPH/NADP+ ratio.",
  paste0(
    "- All samples, 10 ppm: Aged/Young fold contrast=",
    fmt_num(idx_all_10$Aged_vs_Young_fold_contrast, 3),
    "; 95% CI=",
    fmt_num(idx_all_10$fold_contrast_CI95_low, 3),
    " to ",
    fmt_num(idx_all_10$fold_contrast_CI95_high, 3),
    "; Welch P=",
    fmt_num(idx_all_10$Welch_P_exploratory, 4),
    "; Wilcoxon P=",
    fmt_num(idx_all_10$Wilcoxon_P_exploratory, 4),
    "."
  ),
  paste0(
    "- Strict both-feature subset, 10 ppm: Aged/Young fold contrast=",
    fmt_num(idx_strict_10$Aged_vs_Young_fold_contrast, 3),
    "; 95% CI=",
    fmt_num(idx_strict_10$fold_contrast_CI95_low, 3),
    " to ",
    fmt_num(idx_strict_10$fold_contrast_CI95_high, 3),
    "; Welch P=",
    fmt_num(idx_strict_10$Welch_P_exploratory, 4),
    "; Wilcoxon P=",
    fmt_num(idx_strict_10$Wilcoxon_P_exploratory, 4),
    "."
  ),
  paste0(
    "- All-sample 5-ppm versus 20-ppm index contrasts: ",
    fmt_num(idx_all_5$Aged_vs_Young_fold_contrast, 3),
    " versus ",
    fmt_num(idx_all_20$Aged_vs_Young_fold_contrast, 3),
    "."
  ),
  paste0(
    "- Strict-subset 5-ppm versus 20-ppm index contrasts: ",
    fmt_num(idx_strict_5$Aged_vs_Young_fold_contrast, 3),
    " versus ",
    fmt_num(idx_strict_20$Aged_vs_Young_fold_contrast, 3),
    "."
  ),
  "",
  "6. LEAVE-ONE-OUT SENSITIVITY",
  paste0(
    "- All-sample leave-one-out fold-contrast range: ",
    fmt_num(loo_all_summary$min_fold_contrast, 3),
    " to ",
    fmt_num(loo_all_summary$max_fold_contrast, 3),
    "."
  ),
  paste0(
    "- Strict-subset leave-one-out fold-contrast range: ",
    fmt_num(loo_strict_summary$min_fold_contrast, 3),
    " to ",
    fmt_num(loo_strict_summary$max_fold_contrast, 3),
    "."
  ),
  "- Leave-one-out results describe influence and do not increase the effective sample size.",
  "",
  "7. INTERPRETATION",
  "- The unrestricted 20-sample analysis remains the primary descriptive analysis.",
  "- The strict both-feature shape-supported subset is a sensitivity analysis only.",
  "- A positive strict-subset contrast is not sufficient to validate a biochemical redox shift, especially with only 3 Aged and 4 Young samples.",
  "- AUC values are instrument-response measures and are not absolute concentrations.",
  "- The two analytes can have different ionization efficiencies and response factors.",
  "- The relative EIC index must not be described as a molar NADPH/NADP+ ratio.",
  "",
  "8. LIMITATIONS",
  "- All four assignments remain MS1-level candidate annotations.",
  "- No authentic-standard co-injection or diagnostic MS/MS confirmation is provided here.",
  "- Shape-screen labels do not establish chemical identity.",
  "- No absolute concentration, redox potential, metabolic flux, or enzyme activity is inferred.",
  "- This aging mouse-brain dataset is not an AD model and does not establish an AD-associated effect.",
  "- The targeted candidate analysis is not an unbiased pathway enrichment analysis.",
  "- Shape-restricted analyses are post-screening sensitivity analyses and may be affected by selection."
)

writeLines(
  report_lines,
  file.path(
    OUT_DIR,
    "05_REPORT",
    "STAGE152_V104_FINAL_REPORT.txt"
  ),
  useBytes = TRUE
)

# ================================ 14. MANIFEST ===============================

writeLines(
  capture.output(sessionInfo()),
  file.path(
    OUT_DIR,
    "05_REPORT",
    "R_SESSION_INFO.txt"
  ),
  useBytes = TRUE
)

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
    "05_REPORT",
    "OUTPUT_FILE_MANIFEST.csv"
  )
)

log_msg("Stage completed.")
log_msg("Biological samples: ", uniqueN(bio$sample_id))
log_msg("Strict both-feature samples: Aged=", n_a_both, "; Young=", n_y_both)
log_msg(
  "All-sample 10-ppm index fold contrast: ",
  fmt_num(idx_all_10$Aged_vs_Young_fold_contrast, 4)
)
log_msg(
  "Strict 10-ppm index fold contrast: ",
  fmt_num(idx_strict_10$Aged_vs_Young_fold_contrast, 4)
)
log_msg("Output files before final manifest: ", nrow(manifest))
log_msg("No mzML reading and no XCMS processing were performed.")

cat("\n")
cat("Stage 1.3.2.2.1.5.2 v1.0.4 completed.\n")
cat("Output directory:\n", OUT_DIR, "\n")
cat(
  "Final report:\n",
  file.path(OUT_DIR, "05_REPORT", "STAGE152_V104_FINAL_REPORT.txt"),
  "\n"
)

###############################################################################
# END OF SCRIPT
###############################################################################
