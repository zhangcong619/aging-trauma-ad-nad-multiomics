###############################################################################
# RESULTS 2 | STAGE 1.2.2.1
# DATA614 TARGET FEATURE DETECTION-LIMIT / FLOOR-VALUE AUDIT
# Version 1.0.1
# FIX: robust diagnosis-label normalization and validated plot groups
#
# PRE-SPECIFIED TARGET:
#   Feature ID: 798.6596_8.208514
#   m/z: 798.6596
#   Retention time: 8.208514
#   Previous primary-matrix minimum: -4.9202974536 (log2 scale)
#   Previously flagged samples: 52, 72, 76, 210, 212
#
# PURPOSE:
#   Determine whether repeated minimum values for the target feature are
#   already present in the DATA614 source matrix, or arise only after later
#   processing / transformation.
#
# IMPORTANT TERMINOLOGY:
#   source_matrix.csv.gz is the DATA614 source-matrix export. It is NOT assumed
#   to be unprocessed vendor raw mass-spectrometry data.
#   primary_matrix.rds was previously verified in Stage 0.3.1 as the
#   element-wise log2 transform of source_matrix.csv.gz.
#   Repeated minima in the source matrix show that the tie predates the
#   log2 transformation, but do NOT by themselves prove LOD censoring,
#   imputation, clipping, or a biological low-abundance state.
#
# ANALYSES:
#   1. Read and align source_matrix, primary_matrix, sample_map, sample_mask.
#   2. Verify target source values versus primary log2 values.
#   3. Quantify exact and near-minimum ties, duplicate values and lower tail.
#   4. Identify all samples tied at the source-matrix minimum.
#   5. Compare the target feature's minimum-tie frequency with all 607 features.
#   6. Inspect target feature rows in feature_mask and source_annotation.
#   7. Search README/manifest/annotation metadata for LOD/floor/imputation terms.
#   8. Compare the named sensitivity_no_floor_log2 matrix, if available.
#   9. Export all 212 target-feature values with clinical and sample-mask fields.
#  10. Generate diagnostic figures.
#
# NO:
#   - 607-feature differential or clinical models are refitted.
#   - Stage 1.2 / 1.2.1 regression models are repeated.
#   - Samples are excluded or altered.
#   - Missing values are imputed.
#   - A metabolite identity or pathway is assigned.
#
# INPUT:
#   @AD8_ROOT@/Data_Organized_By_Dataset_20261110_v2/AD_processed_DATA614/
#
# OUTPUT:
#   @AD8_ROOT@/Result2_AD_Global_Metabolic_Remodeling/
#       Stage1_2_2_1_DATA614_TargetFeature_FloorValue_Audit/
#
# ASCII-only source for Windows RStudio compatibility.
###############################################################################

options(stringsAsFactors = FALSE, scipen = 999, timeout = 600)

# ============================================================================
# 1. SETTINGS AND PATHS
# ============================================================================

DATA_DIR <- paste0(
  "@AD8_ROOT@/Data_Organized_By_Dataset_20261110_v2/",
  "AD_processed_DATA614"
)

RESULT_ROOT <- "@AD8_ROOT@/Result2_AD_Global_Metabolic_Remodeling"

OUT_DIR <- file.path(
  RESULT_ROOT,
  "Stage1_2_2_1_DATA614_TargetFeature_FloorValue_Audit"
)

PREFIX <- "AD_processed_DATA614"

TARGET_FEATURE <- "798.6596_8.208514"
TARGET_MZ <- 798.6596
TARGET_RT <- 8.208514

PREVIOUSLY_FLAGGED_FLOOR_IDS <- c("52", "72", "76", "210", "212")
PREVIOUSLY_FLAGGED_INFLUENCE_IDS <- c("193", "210", "212")

# Floating-point tolerance is used only to identify numerically near-identical
# values. Exact equality is always reported separately.
ABS_TOL <- 1e-12
REL_TOL <- 1e-10

# ============================================================================
# 2. PACKAGES
# ============================================================================

install_cran_if_missing <- function(pkg) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg, repos = "https://cloud.r-project.org")
  }
}

for (pkg in c("data.table", "ggplot2", "jsonlite")) {
  install_cran_if_missing(pkg)
}

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(jsonlite)
})

# ============================================================================
# 3. OUTPUT DIRECTORIES
# ============================================================================

SUBDIRS <- c(
  "00_INPUT_AUDIT",
  "01_TARGET_SOURCE_VALUE_AUDIT",
  "02_ALL_FEATURE_FLOOR_PROFILE",
  "03_SAMPLE_LEVEL_AUDIT",
  "04_ANNOTATION_AND_METADATA",
  "05_NO_FLOOR_MATRIX_COMPARISON",
  "06_FIGURES",
  "07_REPORT"
)

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
for (d in SUBDIRS) {
  dir.create(
    file.path(OUT_DIR, d),
    recursive = TRUE,
    showWarnings = FALSE
  )
}

# ============================================================================
# 4. HELPERS
# ============================================================================

read_csv_safe <- function(path, required = FALSE) {
  if (!file.exists(path)) {
    if (required) stop("Required file not found: ", path)
    return(NULL)
  }
  tryCatch(
    data.table::fread(
      path,
      data.table = FALSE,
      check.names = FALSE,
      na.strings = c("", "NA", "NaN")
    ),
    error = function(e) {
      if (required) {
        stop(
          "Could not read ", path, ": ",
          conditionMessage(e)
        )
      }
      warning(
        "Could not read optional file ", path, ": ",
        conditionMessage(e)
      )
      NULL
    }
  )
}

write_csv <- function(x, path) {
  if (is.null(x)) return(invisible(NULL))
  data.table::fwrite(
    as.data.frame(x),
    file = path,
    bom = TRUE,
    na = ""
  )
}

to_numeric_matrix <- function(x, label) {
  if (is.null(x)) return(NULL)
  x <- as.matrix(x)
  suppressWarnings(storage.mode(x) <- "numeric")
  if (is.null(rownames(x)) || is.null(colnames(x))) {
    stop(label, " must have rownames and colnames.")
  }
  if (anyDuplicated(rownames(x))) {
    stop(label, " has duplicated rownames.")
  }
  if (anyDuplicated(colnames(x))) {
    stop(label, " has duplicated colnames.")
  }
  x
}

near_tolerance <- function(x) {
  m <- min(x[is.finite(x)], na.rm = TRUE)
  max(ABS_TOL, abs(m) * REL_TOL)
}

safe_quantile <- function(x, probs) {
  x <- x[is.finite(x)]
  if (!length(x)) return(rep(NA_real_, length(probs)))
  as.numeric(
    stats::quantile(
      x,
      probs = probs,
      na.rm = TRUE,
      names = FALSE,
      type = 7
    )
  )
}

summarize_vector <- function(x, label) {
  x <- as.numeric(x)
  fin <- x[is.finite(x)]
  if (!length(fin)) {
    return(data.frame(
      variable = label,
      n = 0,
      n_missing = sum(!is.finite(x)),
      n_unique_exact = 0,
      min = NA_real_,
      q001 = NA_real_,
      q01 = NA_real_,
      q05 = NA_real_,
      q25 = NA_real_,
      median = NA_real_,
      q75 = NA_real_,
      q95 = NA_real_,
      q99 = NA_real_,
      q999 = NA_real_,
      max = NA_real_,
      stringsAsFactors = FALSE
    ))
  }

  q <- safe_quantile(
    fin,
    c(0, .001, .01, .05, .25, .5, .75, .95, .99, .999, 1)
  )

  data.frame(
    variable = label,
    n = length(fin),
    n_missing = sum(!is.finite(x)),
    n_unique_exact = length(unique(fin)),
    min = q[1],
    q001 = q[2],
    q01 = q[3],
    q05 = q[4],
    q25 = q[5],
    median = q[6],
    q75 = q[7],
    q95 = q[8],
    q99 = q[9],
    q999 = q[10],
    max = q[11],
    stringsAsFactors = FALSE
  )
}

value_frequency <- function(x, value_name = "value") {
  x <- x[is.finite(x)]
  if (!length(x)) {
    return(data.frame(
      value = numeric(0),
      n = integer(0),
      fraction = numeric(0)
    ))
  }
  tb <- data.table::as.data.table(table(x))
  names(tb) <- c(value_name, "n")
  tb[[value_name]] <- as.numeric(as.character(tb[[value_name]]))
  tb$n <- as.integer(tb$n)
  tb$fraction <- tb$n / length(x)
  tb <- tb[order(-tb$n, tb[[value_name]])]
  as.data.frame(tb)
}

find_exact_feature_rows <- function(df, target_id) {
  if (is.null(df) || nrow(df) == 0L) return(df)
  hit <- rep(FALSE, nrow(df))
  for (nm in names(df)) {
    z <- trimws(as.character(df[[nm]]))
    hit <- hit | (!is.na(z) & z == target_id)
  }
  df[hit, , drop = FALSE]
}

find_mz_rt_rows <- function(df, target_mz, target_rt) {
  if (is.null(df) || nrow(df) == 0L) return(df)

  nm <- tolower(gsub("[^a-z0-9]", "", names(df)))
  mz_idx <- which(grepl("(^mz$|mass|mzvalue|precursormz)", nm))
  rt_idx <- which(grepl("(^rt$|retention|rtvalue|retentiontime)", nm))

  if (!length(mz_idx) || !length(rt_idx)) return(df[0, , drop = FALSE])

  mz <- suppressWarnings(as.numeric(df[[mz_idx[1]]]))
  rt <- suppressWarnings(as.numeric(df[[rt_idx[1]]]))

  keep <- is.finite(mz) & is.finite(rt) &
    abs(mz - target_mz) <= 0.001 &
    abs(rt - target_rt) <= 0.001

  df[keep, , drop = FALSE]
}

write_text <- function(x, path) {
  writeLines(as.character(x), path, useBytes = TRUE)
}

save_plot_all <- function(p, stem, width = 8, height = 6) {
  ggsave(
    paste0(stem, ".pdf"),
    plot = p,
    width = width,
    height = height,
    units = "in"
  )
  ggsave(
    paste0(stem, "_300dpi.png"),
    plot = p,
    width = width,
    height = height,
    units = "in",
    dpi = 300,
    bg = "white"
  )
  ggsave(
    paste0(stem, "_600dpi.tiff"),
    plot = p,
    width = width,
    height = height,
    units = "in",
    dpi = 600,
    compression = "lzw",
    bg = "white"
  )
}

# ============================================================================
# 5. INPUT FILES
# ============================================================================

cat("\nRESULTS 2 | STAGE 1.2.2.1 TARGET FEATURE FLOOR-VALUE AUDIT\n")
cat("Started: ", format(Sys.time()), "\n", sep = "")
cat("Data directory: ", DATA_DIR, "\n", sep = "")
cat("Output directory: ", OUT_DIR, "\n", sep = "")

source_file <- file.path(
  DATA_DIR,
  paste0(PREFIX, "__source_matrix.csv.gz")
)
primary_file <- file.path(
  DATA_DIR,
  paste0(PREFIX, "__primary_matrix.rds")
)
sample_map_file <- file.path(
  DATA_DIR,
  paste0(PREFIX, "__sample_map.csv")
)
sample_mask_file <- file.path(
  DATA_DIR,
  paste0(PREFIX, "__sample_mask.csv")
)
feature_mask_file <- file.path(
  DATA_DIR,
  paste0(PREFIX, "__feature_mask.csv")
)
annotation_file <- file.path(
  DATA_DIR,
  paste0(PREFIX, "__source_annotation.csv")
)
feature_ids_file <- file.path(
  DATA_DIR,
  paste0(PREFIX, "__feature_ids.json")
)
readme_file <- file.path(DATA_DIR, "README.txt")
manifest_json_file <- file.path(
  DATA_DIR,
  paste0(PREFIX, "__README_manifest.json")
)
file_manifest_file <- file.path(
  DATA_DIR,
  paste0(PREFIX, "__file_manifest.csv")
)
no_floor_file <- file.path(
  DATA_DIR,
  paste0(PREFIX, "__sensitivity_no_floor_log2.rds")
)

required_files <- c(
  source_file,
  primary_file,
  sample_map_file,
  sample_mask_file
)
missing_required <- required_files[!file.exists(required_files)]

if (length(missing_required)) {
  stop(
    "Required DATA614 files are missing:\n",
    paste(missing_required, collapse = "\n")
  )
}

# ============================================================================
# 6. LOAD SOURCE MATRIX AND PRIMARY MATRIX
# ============================================================================

cat("\nLoading DATA614 source matrix and primary matrix...\n")

source_dt <- data.table::fread(
  source_file,
  data.table = FALSE,
  check.names = FALSE,
  showProgress = TRUE
)

if (!"sample_id" %in% names(source_dt)) {
  stop("source_matrix.csv.gz must contain a sample_id column.")
}

source_dt$sample_id <- as.character(source_dt$sample_id)

if (anyNA(source_dt$sample_id) || anyDuplicated(source_dt$sample_id)) {
  stop("Source matrix sample_id contains missing or duplicated IDs.")
}

source_feature_ids <- setdiff(names(source_dt), "sample_id")

if (anyDuplicated(source_feature_ids)) {
  stop("Source matrix contains duplicated feature columns.")
}

if (!TARGET_FEATURE %in% source_feature_ids) {
  stop("Target feature not found in source matrix: ", TARGET_FEATURE)
}

source_matrix <- as.matrix(
  source_dt[, source_feature_ids, drop = FALSE]
)
suppressWarnings(storage.mode(source_matrix) <- "numeric")
rownames(source_matrix) <- source_dt$sample_id

rm(source_dt)
gc(verbose = FALSE)

X_primary <- to_numeric_matrix(
  readRDS(primary_file),
  "primary_matrix"
)

if (!TARGET_FEATURE %in% colnames(X_primary)) {
  stop("Target feature not found in primary_matrix.rds.")
}

common_samples <- intersect(
  rownames(X_primary),
  rownames(source_matrix)
)
common_features <- intersect(
  colnames(X_primary),
  colnames(source_matrix)
)

if (length(common_samples) != nrow(X_primary)) {
  stop("Not all primary-matrix samples are present in source_matrix.")
}
if (length(common_features) != ncol(X_primary)) {
  stop("Not all primary-matrix features are present in source_matrix.")
}
if (!setequal(rownames(X_primary), rownames(source_matrix))) {
  warning("Source and primary sample sets differ.")
}
if (!setequal(colnames(X_primary), colnames(source_matrix))) {
  warning("Source and primary feature sets differ.")
}

source_matrix <- source_matrix[
  rownames(X_primary),
  colnames(X_primary),
  drop = FALSE
]

source_target <- as.numeric(source_matrix[, TARGET_FEATURE])
primary_target <- as.numeric(X_primary[, TARGET_FEATURE])

if (any(!is.finite(source_target))) {
  stop("Target source-matrix values contain non-finite values.")
}
if (any(!is.finite(primary_target))) {
  stop("Target primary-matrix values contain non-finite values.")
}
if (any(source_target <= 0)) {
  stop(
    "Target source-matrix contains non-positive values; ",
    "log2 source comparison cannot be performed for all samples."
  )
}

log2_source_target <- log2(source_target)
target_transform_diff <- primary_target - log2_source_target

transform_validation <- data.frame(
  target_feature = TARGET_FEATURE,
  n_paired = length(source_target),
  max_abs_difference = max(abs(target_transform_diff)),
  median_abs_difference = median(abs(target_transform_diff)),
  rmse = sqrt(mean(target_transform_diff^2)),
  n_equal_within_1e_12 = sum(abs(target_transform_diff) <= 1e-12),
  all_equal_within_1e_12 = all(abs(target_transform_diff) <= 1e-12),
  correlation = cor(primary_target, log2_source_target),
  interpretation = paste(
    "Checks the target feature only. Exact agreement means the repeated",
    "minimum is already present in the source-matrix export before log2."
  ),
  stringsAsFactors = FALSE
)

write_csv(
  transform_validation,
  file.path(
    OUT_DIR, "00_INPUT_AUDIT",
    "TARGET_SOURCE_TO_PRIMARY_LOG2_VALIDATION.csv"
  )
)

# General source/primary alignment audit.
alignment_audit <- data.frame(
  source_n_samples = nrow(source_matrix),
  primary_n_samples = nrow(X_primary),
  common_n_samples = length(common_samples),
  source_n_features = ncol(source_matrix),
  primary_n_features = ncol(X_primary),
  common_n_features = length(common_features),
  sample_sets_identical = setequal(
    rownames(source_matrix), rownames(X_primary)
  ),
  feature_sets_identical = setequal(
    colnames(source_matrix), colnames(X_primary)
  ),
  stringsAsFactors = FALSE
)

write_csv(
  alignment_audit,
  file.path(
    OUT_DIR, "00_INPUT_AUDIT",
    "SOURCE_PRIMARY_MATRIX_ALIGNMENT.csv"
  )
)

# ============================================================================
# 7. LOAD SAMPLE METADATA AND SAMPLE MASK
# ============================================================================

meta <- read_csv_safe(sample_map_file, required = TRUE)
sample_mask <- read_csv_safe(sample_mask_file, required = TRUE)

if (!"sample_id" %in% names(meta)) {
  stop("sample_map.csv must contain sample_id.")
}
if (!"sample_id" %in% names(sample_mask)) {
  stop("sample_mask.csv must contain sample_id.")
}

meta$sample_id <- as.character(meta$sample_id)
sample_mask$sample_id <- as.character(sample_mask$sample_id)

if (anyDuplicated(meta$sample_id)) {
  stop("Duplicated sample_id in sample_map.")
}
if (!setequal(meta$sample_id, rownames(X_primary))) {
  stop("sample_map IDs do not match primary matrix sample IDs.")
}

meta <- meta[
  match(rownames(X_primary), meta$sample_id),
  ,
  drop = FALSE
]

sample_mask_aligned <- sample_mask[
  match(rownames(X_primary), sample_mask$sample_id),
  ,
  drop = FALSE
]

if (anyNA(sample_mask_aligned$sample_id)) {
  stop("Some primary matrix samples are missing from sample_mask.")
}

# Prefix sample-mask columns to avoid collisions with sample_map fields.
mask_keep <- setdiff(names(sample_mask_aligned), "sample_id")
if (length(mask_keep)) {
  names(sample_mask_aligned)[
    match(mask_keep, names(sample_mask_aligned))
  ] <- paste0("mask_", mask_keep)
}

sample_meta <- cbind(
  meta,
  sample_mask_aligned[
    ,
    setdiff(names(sample_mask_aligned), "sample_id"),
    drop = FALSE
  ]
)

# Standardized diagnosis field for plots and descriptive summaries.
# IMPORTANT FIX:
# Lowercase the original label BEFORE removing punctuation/spacing.
# The previous code removed uppercase letters first, which converted labels
# such as "Alzheimer's Disease" and "Mild Cognitive Impairment" incorrectly.
diagnosis_col <- intersect(
  c("Diagnostic", "group", "diagnosis"),
  names(sample_meta)
)

normalize_diagnosis_label <- function(x) {
  x <- trimws(as.character(x))
  x <- tolower(x)
  x <- gsub("[^a-z0-9]", "", x, perl = TRUE)
  x
}

map_diagnosis_label <- function(x) {
  z <- normalize_diagnosis_label(x)
  out <- rep(NA_character_, length(z))

  out[z %in% c(
    "control", "healthycontrol", "normalcontrol",
    "cognitivelynormal", "nc", "hc"
  )] <- "Control"

  out[z %in% c(
    "mci", "mildcognitiveimpairment"
  )] <- "MCI"

  out[z %in% c(
    "ad", "alzheimersdisease", "alzheimerdisease",
    "alzheimer", "alzheimers"
  )] <- "AD"

  out
}

if (length(diagnosis_col)) {
  diagnosis_source_column <- diagnosis_col[1]
  diagnosis_raw <- as.character(sample_meta[[diagnosis_source_column]])
  diagnosis_normalized <- normalize_diagnosis_label(diagnosis_raw)
  diagnosis_mapped <- map_diagnosis_label(diagnosis_raw)

  # Preserve an explicit, auditable mapping table.
  diagnosis_map_audit <- data.frame(
    source_column = diagnosis_source_column,
    raw_label = diagnosis_raw,
    normalized_label = diagnosis_normalized,
    diagnosis_std = diagnosis_mapped,
    stringsAsFactors = FALSE
  )

  diagnosis_map_audit <- as.data.frame(
    data.table::as.data.table(diagnosis_map_audit)[,
      .(n_samples = .N),
      by = .(source_column, raw_label, normalized_label, diagnosis_std)
    ]
  )

  write_csv(
    diagnosis_map_audit,
    file.path(
      OUT_DIR, "03_SAMPLE_LEVEL_AUDIT",
      "DIAGNOSIS_GROUP_MAPPING_AUDIT.csv"
    )
  )

  unmapped_labels <- unique(
    diagnosis_raw[is.na(diagnosis_mapped) | diagnosis_mapped == ""]
  )

  if (length(unmapped_labels)) {
    stop(
      "Unmapped diagnosis label(s) detected. Review ",
      "03_SAMPLE_LEVEL_AUDIT/DIAGNOSIS_GROUP_MAPPING_AUDIT.csv: ",
      paste(unmapped_labels, collapse = " | ")
    )
  }

  # Fixed display order for all diagnosis-group figures.
  sample_meta$diagnosis_std <- factor(
    diagnosis_mapped,
    levels = c("Control", "MCI", "AD")
  )

  diagnosis_counts <- as.data.frame(
    table(sample_meta$diagnosis_std, useNA = "ifany"),
    stringsAsFactors = FALSE
  )
  names(diagnosis_counts) <- c("diagnosis_std", "n_samples")

  write_csv(
    diagnosis_counts,
    file.path(
      OUT_DIR, "03_SAMPLE_LEVEL_AUDIT",
      "DIAGNOSIS_GROUP_COUNTS_FOR_FIGURES.csv"
    )
  )

  # Expected counts are a QC reference from the uploaded Stage 1.2.2.1 audit.
  expected_diagnosis_counts <- c(
    Control = 20L,
    MCI = 89L,
    AD = 103L
  )
  observed_diagnosis_counts <- table(
    factor(
      as.character(sample_meta$diagnosis_std),
      levels = names(expected_diagnosis_counts)
    )
  )

  diagnosis_counts_match_reference <- all(
    as.integer(observed_diagnosis_counts) ==
      as.integer(expected_diagnosis_counts)
  )

  if (!diagnosis_counts_match_reference) {
    warning(
      "Diagnosis counts differ from the previously audited reference ",
      "(Control=20, MCI=89, AD=103). Check the diagnosis mapping and ",
      "sample_map before interpreting figures."
    )
  }

  if (anyNA(sample_meta$diagnosis_std)) {
    stop("Some samples remain without a standardized diagnosis group.")
  }

  cat("\nDiagnosis mapping validated:\n")
  print(table(sample_meta$diagnosis_std, useNA = "ifany"))
} else {
  stop(
    "No diagnosis column found. Expected one of: Diagnostic, group, diagnosis."
  )
}

sample_meta$target_source_intensity <- source_target
sample_meta$target_log2_primary <- primary_target
sample_meta$target_log2_from_source <- log2_source_target
sample_meta$target_source_to_primary_difference <- target_transform_diff

# ============================================================================
# 8. TARGET FEATURE: EXACT AND NEAR-MINIMUM AUDIT
# ============================================================================

cat("\nAuditing exact and near-minimum target values...\n")

target_min <- min(source_target)
target_max <- max(source_target)
target_tol <- max(ABS_TOL, abs(target_min) * REL_TOL)

is_exact_min <- source_target == target_min
is_near_min <- abs(source_target - target_min) <= target_tol

n_exact_min <- sum(is_exact_min)
n_near_min <- sum(is_near_min)
n_unique_target <- length(unique(source_target))

target_summary <- summarize_vector(
  source_target,
  "target_source_matrix_intensity"
)

target_summary$target_feature <- TARGET_FEATURE
target_summary$min_exact_tie_n <- n_exact_min
target_summary$min_near_tie_n <- n_near_min
target_summary$minimum_tolerance <- target_tol
target_summary$min_exact_tie_fraction <- n_exact_min / length(source_target)
target_summary$min_near_tie_fraction <- n_near_min / length(source_target)
target_summary$min_log2 <- log2(target_min)
target_summary$primary_min <- min(primary_target)
target_summary$primary_min_tie_n <- sum(primary_target == min(primary_target))
target_summary$source_exact_unique_n <- n_unique_target

write_csv(
  target_summary,
  file.path(
    OUT_DIR, "01_TARGET_SOURCE_VALUE_AUDIT",
    "TARGET_FEATURE_SOURCE_INTENSITY_SUMMARY.csv"
  )
)

target_frequency <- value_frequency(
  source_target,
  "source_intensity"
)

write_csv(
  target_frequency,
  file.path(
    OUT_DIR, "01_TARGET_SOURCE_VALUE_AUDIT",
    "TARGET_FEATURE_EXACT_VALUE_FREQUENCY_ALL_VALUES.csv"
  )
)

write_csv(
  head(target_frequency, 30),
  file.path(
    OUT_DIR, "01_TARGET_SOURCE_VALUE_AUDIT",
    "TARGET_FEATURE_TOP30_REPEATED_VALUES.csv"
  )
)

# Lowest distinct values and their frequencies.
target_low_values <- target_frequency[
  order(target_frequency$source_intensity),
  ,
  drop = FALSE
]
target_low_values <- head(target_low_values, 30)

write_csv(
  target_low_values,
  file.path(
    OUT_DIR, "01_TARGET_SOURCE_VALUE_AUDIT",
    "TARGET_FEATURE_LOWEST30_DISTINCT_VALUES.csv"
  )
)

target_min_samples <- sample_meta[
  is_exact_min,
  ,
  drop = FALSE
]
target_min_samples$target_exact_minimum <- TRUE
target_min_samples$target_near_minimum <- TRUE

write_csv(
  target_min_samples,
  file.path(
    OUT_DIR, "01_TARGET_SOURCE_VALUE_AUDIT",
    "SAMPLES_TIED_AT_TARGET_SOURCE_MINIMUM.csv"
  )
)

# Explicitly reconcile the five samples previously identified from primary.
previous_flag_audit <- data.frame(
  sample_id = PREVIOUSLY_FLAGGED_FLOOR_IDS,
  present_in_primary = PREVIOUSLY_FLAGGED_FLOOR_IDS %in% rownames(X_primary),
  present_in_source = PREVIOUSLY_FLAGGED_FLOOR_IDS %in% rownames(source_matrix),
  stringsAsFactors = FALSE
)

idx_prev <- match(previous_flag_audit$sample_id, rownames(source_matrix))
previous_flag_audit$source_intensity <- source_target[idx_prev]
previous_flag_audit$primary_log2 <- primary_target[idx_prev]
previous_flag_audit$is_exact_source_minimum <- is_exact_min[idx_prev]
previous_flag_audit$is_near_source_minimum <- is_near_min[idx_prev]
previous_flag_audit$source_minus_primary_log2 <- target_transform_diff[idx_prev]

write_csv(
  previous_flag_audit,
  file.path(
    OUT_DIR, "01_TARGET_SOURCE_VALUE_AUDIT",
    "PREVIOUSLY_FLAGGED_FIVE_SAMPLE_RECONCILIATION.csv"
  )
)

# Other prespecified influential samples, including Sample 193.
influence_sample_audit <- sample_meta[
  sample_meta$sample_id %in% PREVIOUSLY_FLAGGED_INFLUENCE_IDS,
  ,
  drop = FALSE
]

write_csv(
  influence_sample_audit,
  file.path(
    OUT_DIR, "01_TARGET_SOURCE_VALUE_AUDIT",
    "PREVIOUSLY_FLAGGED_INFLUENCE_SAMPLES.csv"
  )
)

# ============================================================================
# 9. ALL 607 FEATURES: MINIMUM-TIE PROFILE
# ============================================================================

cat("\nComputing descriptive minimum-tie profile across all features...\n")

feature_floor_rows <- vector("list", ncol(source_matrix))

for (j in seq_len(ncol(source_matrix))) {
  x <- as.numeric(source_matrix[, j])
  fin <- x[is.finite(x)]

  if (!length(fin)) {
    feature_floor_rows[[j]] <- data.frame(
      feature_id = colnames(source_matrix)[j],
      n_finite = 0,
      n_unique_exact = 0,
      min_source = NA_real_,
      n_exact_min_ties = NA_integer_,
      n_near_min_ties = NA_integer_,
      min_tie_fraction = NA_real_,
      max_exact_value_frequency = NA_integer_,
      n_zero = NA_integer_,
      n_negative = NA_integer_,
      stringsAsFactors = FALSE
    )
    next
  }

  mn <- min(fin)
  tol <- max(ABS_TOL, abs(mn) * REL_TOL)
  freq <- table(fin)

  feature_floor_rows[[j]] <- data.frame(
    feature_id = colnames(source_matrix)[j],
    n_finite = length(fin),
    n_unique_exact = length(unique(fin)),
    min_source = mn,
    n_exact_min_ties = sum(fin == mn),
    n_near_min_ties = sum(abs(fin - mn) <= tol),
    min_tie_fraction = sum(fin == mn) / length(fin),
    max_exact_value_frequency = max(freq),
    n_zero = sum(fin == 0),
    n_negative = sum(fin < 0),
    stringsAsFactors = FALSE
  )
}

feature_floor_profile <- data.table::rbindlist(
  feature_floor_rows,
  fill = TRUE
)
feature_floor_profile <- as.data.frame(feature_floor_profile)

feature_floor_profile$is_target <- (
  feature_floor_profile$feature_id == TARGET_FEATURE
)

feature_floor_profile$min_tie_rank_desc <- rank(
  -feature_floor_profile$n_exact_min_ties,
  ties.method = "min",
  na.last = "keep"
)

target_floor_rank <- feature_floor_profile$min_tie_rank_desc[
  feature_floor_profile$is_target
]

write_csv(
  feature_floor_profile[
    order(-feature_floor_profile$n_exact_min_ties),
  ],
  file.path(
    OUT_DIR, "02_ALL_FEATURE_FLOOR_PROFILE",
    "ALL_FEATURES_MINIMUM_TIE_PROFILE.csv"
  )
)

feature_floor_summary <- data.frame(
  n_features = nrow(feature_floor_profile),
  n_features_with_repeated_exact_minimum = sum(
    feature_floor_profile$n_exact_min_ties >= 2,
    na.rm = TRUE
  ),
  n_features_with_minimum_tie_ge_3 = sum(
    feature_floor_profile$n_exact_min_ties >= 3,
    na.rm = TRUE
  ),
  n_features_with_minimum_tie_ge_5 = sum(
    feature_floor_profile$n_exact_min_ties >= 5,
    na.rm = TRUE
  ),
  target_feature = TARGET_FEATURE,
  target_minimum_tie_n = n_exact_min,
  target_minimum_tie_rank_desc = target_floor_rank,
  target_minimum_tie_percentile = mean(
    feature_floor_profile$n_exact_min_ties <= n_exact_min,
    na.rm = TRUE
  ),
  stringsAsFactors = FALSE
)

write_csv(
  feature_floor_summary,
  file.path(
    OUT_DIR, "02_ALL_FEATURE_FLOOR_PROFILE",
    "ALL_FEATURES_MINIMUM_TIE_PROFILE_SUMMARY.csv"
  )
)

# ============================================================================
# 10. FEATURE MASK, SOURCE ANNOTATION AND JSON AUDIT
# ============================================================================

cat("\nInspecting target feature annotations and processing metadata...\n")

feature_mask <- read_csv_safe(feature_mask_file)
source_annotation <- read_csv_safe(annotation_file)
file_manifest <- read_csv_safe(file_manifest_file)

if (!is.null(feature_mask)) {
  fm_exact <- find_exact_feature_rows(feature_mask, TARGET_FEATURE)
  fm_mzrt <- find_mz_rt_rows(feature_mask, TARGET_MZ, TARGET_RT)
  fm_target <- unique(rbind(
    fm_exact,
    fm_mzrt
  ))

  write_csv(
    fm_target,
    file.path(
      OUT_DIR, "04_ANNOTATION_AND_METADATA",
      "TARGET_FEATURE_MASK_ROWS.csv"
    )
  )
}

if (!is.null(source_annotation)) {
  ann_exact <- find_exact_feature_rows(
    source_annotation,
    TARGET_FEATURE
  )
  ann_mzrt <- find_mz_rt_rows(
    source_annotation,
    TARGET_MZ,
    TARGET_RT
  )
  ann_target <- unique(rbind(
    ann_exact,
    ann_mzrt
  ))

  write_csv(
    ann_target,
    file.path(
      OUT_DIR, "04_ANNOTATION_AND_METADATA",
      "TARGET_SOURCE_ANNOTATION_ROWS.csv"
    )
  )
}

if (!is.null(file_manifest)) {
  write_csv(
    file_manifest,
    file.path(
      OUT_DIR, "04_ANNOTATION_AND_METADATA",
      "DATA614_FILE_MANIFEST_COPY.csv"
    )
  )
}

# Preserve JSON structure and exact target-related lines.
json_files <- c(
  feature_ids_file,
  manifest_json_file
)
json_labels <- c(
  "feature_ids",
  "README_manifest"
)

json_hit_rows <- list()

for (i in seq_along(json_files)) {
  fp <- json_files[i]
  if (!file.exists(fp)) next

  lines <- readLines(fp, warn = FALSE, encoding = "UTF-8")
  writeLines(
    lines,
    file.path(
      OUT_DIR, "04_ANNOTATION_AND_METADATA",
      paste0(json_labels[i], "_FULL_COPY.json")
    ),
    useBytes = TRUE
  )

  hit <- grep(
    TARGET_FEATURE,
    lines,
    fixed = TRUE,
    value = TRUE
  )

  if (length(hit)) {
    json_hit_rows[[length(json_hit_rows) + 1L]] <- data.frame(
      source_file = basename(fp),
      matching_line = hit,
      stringsAsFactors = FALSE
    )
  }
}

if (length(json_hit_rows)) {
  write_csv(
    data.table::rbindlist(json_hit_rows, fill = TRUE),
    file.path(
      OUT_DIR, "04_ANNOTATION_AND_METADATA",
      "TARGET_FEATURE_JSON_MATCHING_LINES.csv"
    )
  )
}

# Search available text/metadata for documented floor, LOD, censoring or
# imputation language. A keyword hit is a lead for manual review, not proof.
metadata_text_sources <- list()

if (file.exists(readme_file)) {
  metadata_text_sources[["README.txt"]] <- readLines(
    readme_file,
    warn = FALSE,
    encoding = "UTF-8"
  )
}
if (file.exists(manifest_json_file)) {
  metadata_text_sources[["README_manifest.json"]] <- readLines(
    manifest_json_file,
    warn = FALSE,
    encoding = "UTF-8"
  )
}
if (file.exists(feature_ids_file)) {
  metadata_text_sources[["feature_ids.json"]] <- readLines(
    feature_ids_file,
    warn = FALSE,
    encoding = "UTF-8"
  )
}

keyword_pattern <- paste(
  "LOD", "limit of detection", "lower limit",
  "detection limit", "floor", "censor",
  "imput", "below detection", "minimum value",
  "missing value", "zero fill", "replacement",
  sep = "|"
)

keyword_rows <- list()

for (src_name in names(metadata_text_sources)) {
  ll <- metadata_text_sources[[src_name]]
  idx <- grep(
    keyword_pattern,
    ll,
    ignore.case = TRUE
  )

  if (length(idx)) {
    keyword_rows[[length(keyword_rows) + 1L]] <- data.frame(
      source_file = src_name,
      line_number = idx,
      text = trimws(ll[idx]),
      stringsAsFactors = FALSE
    )
  }
}

# Include target-specific feature annotation/mask rows in keyword scanning.
for (obj_name in c("feature_mask", "source_annotation")) {
  obj <- get(obj_name)
  if (is.null(obj) || !nrow(obj)) next

  target_rows <- if (obj_name == "feature_mask") {
    if (exists("fm_target")) fm_target else obj[0, , drop = FALSE]
  } else {
    if (exists("ann_target")) ann_target else obj[0, , drop = FALSE]
  }

  if (nrow(target_rows)) {
    for (nm in names(target_rows)) {
      vals <- as.character(target_rows[[nm]])
      idx <- grep(keyword_pattern, vals, ignore.case = TRUE)
      if (length(idx)) {
        keyword_rows[[length(keyword_rows) + 1L]] <- data.frame(
          source_file = paste0(obj_name, ":", nm),
          line_number = idx,
          text = vals[idx],
          stringsAsFactors = FALSE
        )
      }
    }
  }
}

if (length(keyword_rows)) {
  keyword_hits <- data.table::rbindlist(keyword_rows, fill = TRUE)
} else {
  keyword_hits <- data.frame(
    source_file = character(0),
    line_number = integer(0),
    text = character(0)
  )
}

write_csv(
  keyword_hits,
  file.path(
    OUT_DIR, "04_ANNOTATION_AND_METADATA",
    "LOD_FLOOR_CENSORING_IMPUTATION_METADATA_KEYWORD_HITS.csv"
  )
)

# ============================================================================
# 11. NAMED NO-FLOOR SENSITIVITY MATRIX: VALUE COMPARISON ONLY
# ============================================================================

cat("\nChecking the named no-floor sensitivity matrix, if present...\n")

no_floor_status <- data.frame(
  file = basename(no_floor_file),
  exists = file.exists(no_floor_file),
  loaded = FALSE,
  target_feature_present = FALSE,
  n_common_samples = 0,
  n_finite_target_values = 0,
  n_changed_vs_primary = NA_integer_,
  max_abs_difference = NA_real_,
  correlation_with_primary = NA_real_,
  semantic_definition_verified = FALSE,
  note = paste(
    "The matrix filename is not treated as proof of how floor values were",
    "handled. This stage reports only observed numerical differences."
  ),
  stringsAsFactors = FALSE
)

if (file.exists(no_floor_file)) {
  X_nofloor <- tryCatch(
    to_numeric_matrix(
      readRDS(no_floor_file),
      "sensitivity_no_floor_log2"
    ),
    error = function(e) {
      warning("Could not load no-floor matrix: ", conditionMessage(e))
      NULL
    }
  )

  if (!is.null(X_nofloor)) {
    no_floor_status$loaded <- TRUE
    no_floor_status$target_feature_present <- (
      TARGET_FEATURE %in% colnames(X_nofloor)
    )

    if (TARGET_FEATURE %in% colnames(X_nofloor)) {
      common_nf <- intersect(
        rownames(X_primary),
        rownames(X_nofloor)
      )

      nf <- as.numeric(
        X_nofloor[common_nf, TARGET_FEATURE]
      )
      pr <- as.numeric(
        X_primary[common_nf, TARGET_FEATURE]
      )

      ok <- is.finite(nf) & is.finite(pr)
      no_floor_status$n_common_samples <- length(common_nf)
      no_floor_status$n_finite_target_values <- sum(is.finite(nf))

      if (sum(ok)) {
        dif <- nf[ok] - pr[ok]
        no_floor_status$n_changed_vs_primary <- sum(
          abs(dif) > 1e-12
        )
        no_floor_status$max_abs_difference <- max(abs(dif))
        no_floor_status$correlation_with_primary <- if (
          sd(nf[ok]) > 0 && sd(pr[ok]) > 0
        ) {
          cor(nf[ok], pr[ok])
        } else {
          NA_real_
        }
      }

      no_floor_table <- data.frame(
        sample_id = common_nf,
        primary_log2 = pr,
        named_no_floor_log2 = nf,
        difference_no_floor_minus_primary = nf - pr,
        primary_is_minimum_tie = (
          pr == min(primary_target)
        )[match(common_nf, rownames(X_primary))],
        no_floor_is_missing = !is.finite(nf),
        stringsAsFactors = FALSE
      )

      write_csv(
        no_floor_table,
        file.path(
          OUT_DIR, "05_NO_FLOOR_MATRIX_COMPARISON",
          "TARGET_FEATURE_PRIMARY_VS_NAMED_NO_FLOOR_MATRIX.csv"
        )
      )

      no_floor_tie_summary <- data.frame(
        matrix = c("primary_matrix", "named_no_floor_matrix"),
        n_samples = c(length(pr), length(nf)),
        n_finite = c(sum(is.finite(pr)), sum(is.finite(nf))),
        minimum = c(
          min(pr, na.rm = TRUE),
          if (any(is.finite(nf))) min(nf, na.rm = TRUE) else NA_real_
        ),
        n_exact_minimum_ties = c(
          sum(pr == min(pr, na.rm = TRUE), na.rm = TRUE),
          if (any(is.finite(nf))) {
            sum(nf == min(nf, na.rm = TRUE), na.rm = TRUE)
          } else {
            NA_integer_
          }
        ),
        stringsAsFactors = FALSE
      )

      write_csv(
        no_floor_tie_summary,
        file.path(
          OUT_DIR, "05_NO_FLOOR_MATRIX_COMPARISON",
          "PRIMARY_VS_NAMED_NO_FLOOR_MINIMUM_TIE_SUMMARY.csv"
        )
      )
    }
  }
}

write_csv(
  no_floor_status,
  file.path(
    OUT_DIR, "05_NO_FLOOR_MATRIX_COMPARISON",
    "NAMED_NO_FLOOR_MATRIX_STATUS.csv"
  )
)

# ============================================================================
# 12. FINAL SAMPLE-LEVEL AUDIT TABLE
# ============================================================================

sample_meta$target_exact_minimum <- is_exact_min
sample_meta$target_near_minimum <- is_near_min
sample_meta$previously_flagged_floor_sample <- (
  sample_meta$sample_id %in% PREVIOUSLY_FLAGGED_FLOOR_IDS
)
sample_meta$previously_flagged_influence_sample <- (
  sample_meta$sample_id %in% PREVIOUSLY_FLAGGED_INFLUENCE_IDS
)
sample_meta$target_source_minimum <- target_min
sample_meta$target_minimum_tolerance <- target_tol

write_csv(
  sample_meta,
  file.path(
    OUT_DIR, "03_SAMPLE_LEVEL_AUDIT",
    "ALL_212_SAMPLES_TARGET_FEATURE_SOURCE_AND_PRIMARY_VALUES.csv"
  )
)

write_csv(
  sample_meta[
    sample_meta$target_exact_minimum |
      sample_meta$previously_flagged_influence_sample,
    ,
    drop = FALSE
  ],
  file.path(
    OUT_DIR, "03_SAMPLE_LEVEL_AUDIT",
    "MINIMUM_TIE_AND_INFLUENCE_SAMPLE_RECORDS.csv"
  )
)

# ============================================================================
# 13. FIGURES
# ============================================================================

cat("\nGenerating diagnostic figures...\n")

plot_target <- data.frame(
  sample_id = rownames(source_matrix),
  source_intensity = source_target,
  primary_log2 = primary_target,
  diagnosis = factor(
    as.character(sample_meta$diagnosis_std),
    levels = c("Control", "MCI", "AD")
  ),
  stringsAsFactors = FALSE
)

if (anyNA(plot_target$diagnosis)) {
  stop(
    "Figure preparation failed: one or more samples have NA diagnosis. ",
    "Review DIAGNOSIS_GROUP_MAPPING_AUDIT.csv."
  )
}
if (nrow(plot_target) != nrow(source_matrix)) {
  stop("Figure preparation failed: plot data row count differs from source matrix.")
}

plot_group_counts <- table(
  factor(plot_target$diagnosis, levels = c("Control", "MCI", "AD"))
)
if (sum(plot_group_counts) != nrow(plot_target)) {
  stop("Figure preparation failed: diagnosis groups do not cover all samples.")
}

write_csv(
  data.frame(
    diagnosis = names(plot_group_counts),
    n_samples = as.integer(plot_group_counts),
    stringsAsFactors = FALSE
  ),
  file.path(
    OUT_DIR, "03_SAMPLE_LEVEL_AUDIT",
    "FIGURE_INPUT_DIAGNOSIS_COUNTS.csv"
  )
)

plot_target$is_exact_min <- (
  plot_target$source_intensity == target_min
)
plot_target$is_previous_influence <- (
  plot_target$sample_id %in% PREVIOUSLY_FLAGGED_INFLUENCE_IDS
)

# Figure A: source-matrix target intensity distribution.
p_hist <- ggplot(
  plot_target,
  aes(x = source_intensity)
) +
  geom_histogram(
    bins = 35,
    fill = "#2878A5",
    color = "white",
    linewidth = 0.25
  ) +
  geom_vline(
    xintercept = target_min,
    color = "#B44B55",
    linewidth = 0.9,
    linetype = 2
  ) +
  labs(
    title = "Source-matrix intensity distribution of the target feature",
    subtitle = paste0(
      TARGET_FEATURE,
      "; minimum = ", signif(target_min, 6),
      "; exact minimum ties = ", n_exact_min
    ),
    x = "Source-matrix intensity",
    y = "Number of samples"
  ) +
  theme_classic(base_size = 12) +
  theme(plot.title = element_text(face = "bold"))

save_plot_all(
  p_hist,
  file.path(OUT_DIR, "06_FIGURES", "Figure_Stage1_2_2_1A_Source_Intensity_Distribution"),
  width = 7.5,
  height = 5.5
)

# Figure B: log2 primary values by diagnosis, with floor-tied samples marked.
# diagnosis is an ordered factor: Control -> MCI -> AD.
p_group <- ggplot(
  plot_target,
  aes(x = diagnosis, y = primary_log2, color = diagnosis)
) +
  geom_boxplot(
    aes(group = diagnosis),
    outlier.shape = NA,
    width = 0.55,
    alpha = 0.15,
    linewidth = 0.6
  ) +
  geom_jitter(
    width = 0.12,
    alpha = 0.68,
    size = 1.8
  ) +
  geom_point(
    data = plot_target[plot_target$is_exact_min, , drop = FALSE],
    aes(x = diagnosis, y = primary_log2),
    inherit.aes = FALSE,
    shape = 21,
    fill = "#FFFFFF",
    color = "#111111",
    size = 3.4,
    stroke = 0.9
  ) +
  scale_color_manual(
    values = c(
      "Control" = "#2878A5",
      "MCI" = "#D69A36",
      "AD" = "#B44B55"
    ),
    breaks = c("Control", "MCI", "AD"),
    drop = FALSE
  ) +
  labs(
    title = "Target feature values across diagnosis groups",
    subtitle = "Open circles identify samples tied at the source-matrix minimum",
    x = NULL,
    y = "Primary matrix intensity (log2 source scale)",
    color = "Diagnosis"
  ) +
  theme_classic(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold"),
    legend.position = "top"
  )

save_plot_all(
  p_group,
  file.path(OUT_DIR, "06_FIGURES", "Figure_Stage1_2_2_1B_Target_By_Diagnosis"),
  width = 7.5,
  height = 5.5
)

# Figure C: lower tail with sample labels.
low_order <- order(source_target)
low_idx <- head(low_order, min(25L, length(low_order)))

low_plot <- plot_target[low_idx, , drop = FALSE]
low_plot$sample_id <- factor(
  low_plot$sample_id,
  levels = low_plot$sample_id[order(low_plot$source_intensity)]
)

p_low <- ggplot(
  low_plot,
  aes(x = sample_id, y = source_intensity, color = diagnosis)
) +
  geom_point(size = 2.7) +
  geom_hline(
    yintercept = target_min,
    color = "#B44B55",
    linetype = 2,
    linewidth = 0.7
  ) +
  coord_flip() +
  scale_color_manual(
    values = c(
      "Control" = "#2878A5",
      "MCI" = "#D69A36",
      "AD" = "#B44B55"
    ),
    breaks = c("Control", "MCI", "AD"),
    drop = FALSE
  ) +
  labs(
    title = "Lowest 25 source-matrix observations",
    subtitle = "Sample IDs are shown to inspect repeated lower-tail values",
    x = "Sample ID",
    y = "Source-matrix intensity",
    color = "Diagnosis"
  ) +
  theme_classic(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold"),
    legend.position = "top"
  )

save_plot_all(
  p_low,
  file.path(OUT_DIR, "06_FIGURES", "Figure_Stage1_2_2_1C_Lower_Tail_Samples"),
  width = 8.5,
  height = 7
)

# Figure D: number of exact minimum ties across all features.
p_floor_profile <- ggplot(
  feature_floor_profile,
  aes(x = n_exact_min_ties)
) +
  geom_histogram(
    binwidth = 1,
    boundary = 0.5,
    fill = "#6D8E7A",
    color = "white"
  ) +
  geom_vline(
    xintercept = n_exact_min,
    color = "#B44B55",
    linetype = 2,
    linewidth = 0.9
  ) +
  labs(
    title = "Minimum-value tie counts across DATA614 features",
    subtitle = paste0(
      "Target feature tie count = ", n_exact_min,
      "; target rank = ", target_floor_rank,
      " among ", ncol(source_matrix), " features"
    ),
    x = "Number of samples tied at each feature's exact minimum",
    y = "Number of features"
  ) +
  theme_classic(base_size = 12) +
  theme(plot.title = element_text(face = "bold"))

save_plot_all(
  p_floor_profile,
  file.path(OUT_DIR, "06_FIGURES", "Figure_Stage1_2_2_1D_All_Feature_Minimum_Ties"),
  width = 7.5,
  height = 5.5
)

# Figure E: source versus primary log2 values.
p_transform <- ggplot(
  data.frame(
    source_log2 = log2_source_target,
    primary_log2 = primary_target,
    is_exact_min = is_exact_min
  ),
  aes(x = source_log2, y = primary_log2)
) +
  geom_point(
    aes(color = is_exact_min),
    size = 2.1,
    alpha = 0.78
  ) +
  geom_abline(
    slope = 1,
    intercept = 0,
    linetype = 2,
    color = "grey35"
  ) +
  scale_color_manual(
    values = c("FALSE" = "#2878A5", "TRUE" = "#B44B55"),
    labels = c("FALSE" = "Other samples", "TRUE" = "Exact minimum ties")
  ) +
  labs(
    title = "Source-to-primary transformation check",
    subtitle = "Expected relationship: primary matrix = log2(source matrix)",
    x = "log2(source-matrix target intensity)",
    y = "Primary-matrix target intensity",
    color = NULL
  ) +
  theme_classic(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold"),
    legend.position = "top"
  )

save_plot_all(
  p_transform,
  file.path(OUT_DIR, "06_FIGURES", "Figure_Stage1_2_2_1E_Source_Primary_Identity"),
  width = 7.5,
  height = 5.5
)

# ============================================================================
# 14. AUTOMATED EVIDENCE CLASSIFICATION
# ============================================================================

source_tie_predates_log2 <- (
  transform_validation$all_equal_within_1e_12 &&
    n_exact_min >= 2L
)

if (n_exact_min >= 2L && source_tie_predates_log2) {
  evidence_class <- paste(
    "Repeated minimum is present in the DATA614 source-matrix export",
    "and is not created by the subsequent log2 transformation."
  )
} else if (n_exact_min >= 2L && !source_tie_predates_log2) {
  evidence_class <- paste(
    "Repeated minimum is present in source matrix, but source-to-primary",
    "agreement requires review; transformation/export discrepancies exist."
  )
} else if (n_exact_min == 1L) {
  evidence_class <- paste(
    "No repeated exact minimum detected in source matrix for the target."
  )
} else {
  evidence_class <- "Target minimum tie could not be classified."
}

if (nrow(keyword_hits) == 0L) {
  metadata_evidence <- paste(
    "No LOD/floor/censoring/imputation keyword was detected in the",
    "available README/manifest/target annotation text searched."
  )
} else {
  metadata_evidence <- paste(
    nrow(keyword_hits),
    "metadata keyword hit(s) require manual review; keyword hits alone",
    "do not establish that the target feature was censored or imputed."
  )
}

no_floor_note <- if (
  isTRUE(no_floor_status$loaded[1]) &&
    isTRUE(no_floor_status$target_feature_present[1])
) {
  paste(
    "The named sensitivity matrix was loaded and compared numerically;",
    "its processing semantics were not assumed from the filename."
  )
} else if (isTRUE(no_floor_status$exists[1])) {
  paste(
    "The named sensitivity matrix exists but could not be fully compared",
    "for this target feature."
  )
} else {
  "The named sensitivity_no_floor_log2 matrix was not available."
}

# ============================================================================
# 15. FINAL REPORT
# ============================================================================

report <- c(
  "RESULTS 2 | STAGE 1.2.2.1",
  "DATA614 TARGET FEATURE DETECTION-LIMIT / FLOOR-VALUE AUDIT",
  "Version: 1.0.1 (diagnosis mapping and plotting fix)",
  paste0("Completed: ", format(Sys.time())),
  "",
  "PRE-SPECIFIED TARGET",
  paste0("Feature ID: ", TARGET_FEATURE),
  paste0("m/z: ", TARGET_MZ),
  paste0("Retention time: ", TARGET_RT),
  "",
  "DATA SOURCE BOUNDARY",
  "source_matrix.csv.gz is the DATA614 source-matrix export.",
  "It is not assumed to be unprocessed vendor raw mass-spectrometry data.",
  "primary_matrix.rds was previously verified as log2(source_matrix).",
  "",
  "MATRIX ALIGNMENT",
  paste0("Source samples: ", nrow(source_matrix)),
  paste0("Source features: ", ncol(source_matrix)),
  paste0(
    "Source-primary maximum absolute target difference: ",
    signif(transform_validation$max_abs_difference, 8)
  ),
  paste0(
    "All target values equal log2(source) within 1e-12: ",
    transform_validation$all_equal_within_1e_12
  ),
  "",
  "DIAGNOSIS GROUP MAPPING",
  paste0("Source diagnosis column: ", diagnosis_source_column),
  paste0("All samples mapped: ", !anyNA(sample_meta$diagnosis_std)),
  paste0(
    "Observed counts: ",
    paste(
      paste0(names(plot_group_counts), "=", as.integer(plot_group_counts)),
      collapse = "; "
    )
  ),
  paste0(
    "Counts match prior audit reference (Control=20, MCI=89, AD=103): ",
    diagnosis_counts_match_reference
  ),
  "",
  "TARGET FEATURE SOURCE INTENSITY",
  paste0("Minimum source intensity: ", signif(target_min, 12)),
  paste0("Minimum on log2 scale: ", signif(log2(target_min), 12)),
  paste0("Maximum source intensity: ", signif(target_max, 12)),
  paste0("Exact unique values: ", n_unique_target),
  paste0("Exact minimum tie count: ", n_exact_min),
  paste0("Near-minimum tie count: ", n_near_min),
  paste0("Near-minimum tolerance: ", signif(target_tol, 8)),
  paste0(
    "Exact minimum tie fraction: ",
    signif(n_exact_min / length(source_target), 5)
  ),
  "",
  "SAMPLES AT EXACT SOURCE MINIMUM",
  paste(
    sample_meta$sample_id[is_exact_min],
    collapse = ", "
  ),
  "",
  "RECONCILIATION WITH PREVIOUSLY FLAGGED FIVE SAMPLES",
  paste0(
    "All five previously flagged samples at exact source minimum: ",
    all(previous_flag_audit$is_exact_source_minimum)
  ),
  paste0(
    "Previously flagged IDs: ",
    paste(PREVIOUSLY_FLAGGED_FLOOR_IDS, collapse = ", ")
  ),
  "",
  "ALL-FEATURE COMPARISON",
  paste0(
    "Features with >=2 exact minimum ties: ",
    sum(feature_floor_profile$n_exact_min_ties >= 2, na.rm = TRUE)
  ),
  paste0(
    "Features with >=3 exact minimum ties: ",
    sum(feature_floor_profile$n_exact_min_ties >= 3, na.rm = TRUE)
  ),
  paste0(
    "Features with >=5 exact minimum ties: ",
    sum(feature_floor_profile$n_exact_min_ties >= 5, na.rm = TRUE)
  ),
  paste0(
    "Target minimum-tie rank (descending): ",
    target_floor_rank
  ),
  "",
  "EVIDENCE CLASSIFICATION",
  evidence_class,
  metadata_evidence,
  no_floor_note,
  "",
  "INTERPRETATION",
  "If repeated minima are present in source_matrix, the subsequent log2",
  "transformation did not create the repeated values.",
  "This does not establish whether the source-matrix values reflect",
  "instrument detection limits, upstream imputation, clipping, rounding,",
  "or true measured low abundance.",
  "Vendor raw files, acquisition/QC records, and documented preprocessing",
  "rules are needed to establish the mechanism.",
  "No values were changed, no samples were removed, and no clinical model",
  "was refitted in this stage.",
  "",
  "OUTPUT FOLDERS",
  "00_INPUT_AUDIT/",
  "01_TARGET_SOURCE_VALUE_AUDIT/",
  "02_ALL_FEATURE_FLOOR_PROFILE/",
  "03_SAMPLE_LEVEL_AUDIT/",
  "04_ANNOTATION_AND_METADATA/",
  "05_NO_FLOOR_MATRIX_COMPARISON/",
  "06_FIGURES/",
  "07_REPORT/"
)

writeLines(
  report,
  file.path(OUT_DIR, "07_REPORT", "STAGE1_2_2_1_FINAL_REPORT.txt"),
  useBytes = TRUE
)

capture.output(
  sessionInfo(),
  file = file.path(OUT_DIR, "07_REPORT", "SESSION_INFO.txt")
)

write_csv(
  data.frame(
    stage = "Stage1_2_2_1",
    target_feature = TARGET_FEATURE,
    source_minimum = target_min,
    source_minimum_tie_n = n_exact_min,
    source_primary_log2_match = transform_validation$all_equal_within_1e_12,
    target_minimum_tie_rank_among_features = target_floor_rank,
    evidence_class = evidence_class,
    metadata_keyword_hit_n = nrow(keyword_hits),
    no_floor_matrix_loaded = no_floor_status$loaded[1],
    no_floor_target_present = no_floor_status$target_feature_present[1],
    diagnosis_mapping_complete = !anyNA(sample_meta$diagnosis_std),
    diagnosis_counts_match_reference = diagnosis_counts_match_reference,
    n_Control = as.integer(plot_group_counts["Control"]),
    n_MCI = as.integer(plot_group_counts["MCI"]),
    n_AD = as.integer(plot_group_counts["AD"]),
    models_refitted = FALSE,
    samples_removed = FALSE,
    values_modified = FALSE,
    stringsAsFactors = FALSE
  ),
  file.path(OUT_DIR, "07_REPORT", "STAGE1_2_2_1_EXECUTIVE_SUMMARY.csv")
)

cat("\nSTAGE 1.2.2.1 COMPLETED\n")
cat("Target: ", TARGET_FEATURE, "\n", sep = "")
cat("Source minimum: ", signif(target_min, 12), "\n", sep = "")
cat("Exact minimum ties: ", n_exact_min, "\n", sep = "")
cat("All source values match primary log2 within 1e-12: ",
    transform_validation$all_equal_within_1e_12, "\n", sep = "")
cat("Target minimum-tie rank among features: ",
    target_floor_rank, "\n", sep = "")
cat("Evidence: ", evidence_class, "\n", sep = "")
cat(
  "Diagnosis groups: Control=", plot_group_counts["Control"],
  "; MCI=", plot_group_counts["MCI"],
  "; AD=", plot_group_counts["AD"], "\n", sep = ""
)
cat("Diagnosis mapping complete: ", !anyNA(sample_meta$diagnosis_std), "\n", sep = "")
cat("Output: ", OUT_DIR, "\n", sep = "")
cat("\nNo regression models were refitted and no samples were removed.\n")
