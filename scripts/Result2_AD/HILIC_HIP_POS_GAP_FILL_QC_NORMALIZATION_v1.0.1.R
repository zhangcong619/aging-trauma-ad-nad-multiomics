###############################################################################
# HILIC_HIP_POS_GAP_FILL_QC_NORMALIZATION_v1.0.R
#
# Result 2 / TgF344-AD HILIC-HIP-positive
# Phase B: Gap filling + feature QC + normalization candidates
#
# DECISION:
#   Retain the existing RAW-RT grouped object.
#   Do NOT run Obiwarp/adjustRtime in this phase.
#   Rationale: validated injection order is unavailable; existing sample-level
#   RT residuals are small at the global median level relative to bw=10 sec.
#
# SAFETY:
#   - No mzXML peak detection / centWave.
#   - No groupChromPeaks.
#   - No RT alignment.
#   - No automatic feature deletion.
#   - No source RDS overwrite.
#   - Gap-filled object saved separately and reused on rerun.
#   - Serial processing to limit memory demand.
#   - Outputs raw, gap-filled, filtered, median-scaled and PQN candidate matrices.
#   - Median and PQN normalization are alternatives for review; neither is
#     silently declared the final normalization method.
#
# Expected: R 4.6.1; xcms 4.10.1; data.table; BiocParallel
###############################################################################

options(stringsAsFactors = FALSE, scipen = 999)
options(BiocParallel.progressbar = TRUE)

# ================================ SETTINGS ====================================

PROJECT_ROOT <- "@AD8_ROOT@"

REPAIR_DIR <- file.path(
  PROJECT_ROOT,
  "Result2_AD_Global_Metabolic_Remodeling",
  "Stage1_3_2_2_1_Raw_MS_Processing_and_NAD_Targeted_Recovery_v1_2_3_ADMODEL_REPAIR"
)

XCMS_DIR <- file.path(REPAIR_DIR, "18_HILIC_HIP_POS_XCMS_FULL_v1_0")
SCAN_AUDIT_DIR <- file.path(REPAIR_DIR, "16_HILIC_HIP_POS_SCAN_HEADER_AUDIT_v1_0")
HETEROGENEITY_DIR <- file.path(
  REPAIR_DIR, "22_HILIC_HIP_POS_DUPLICATE_MZ_HETEROGENEITY_AUDIT_v1_2_1"
)

GROUPED_RDS <- file.path(
  XCMS_DIR, "03_COMBINED_OBJECTS",
  "HILIC_HIP_POS_ALL36_GROUPED_RAWRT.rds"
)
MAPPING_FILE <- file.path(SCAN_AUDIT_DIR, "INPUT_MAPPING_SNAPSHOT.csv")

OUT_DIR <- file.path(
  REPAIR_DIR, "23_HILIC_HIP_POS_GAP_FILL_QC_NORMALIZATION_v1_0"
)

# Conservative, prespecified QC feature eligibility rules.
BIO_DETECTION_MIN <- 0.50
QC_DETECTION_MIN_N <- 3L
QC_RSD_MAX_PERCENT <- 30

# For normalization, use only features meeting the QC/detection rules.
# Two candidates are generated for comparison, not automatically selected.
MIN_NORM_FEATURES <- 100L

# Use documented ChromPeakAreaParam defaults (quartile boundaries).
# Do not use legacy FillChromPeaksParam, which xcms documentation warns can
# underestimate peak area.
USE_CHROM_PEAK_AREA_PARAM <- TRUE

# ================================ OUTPUTS =====================================

DIRS <- c(
  file.path(OUT_DIR, "00_LOGS"),
  file.path(OUT_DIR, "01_RAW_MATRIX"),
  file.path(OUT_DIR, "02_GAPFILLED_MATRIX"),
  file.path(OUT_DIR, "03_FEATURE_QC"),
  file.path(OUT_DIR, "04_FILTERED_MATRIX"),
  file.path(OUT_DIR, "05_NORMALIZATION_CANDIDATES"),
  file.path(OUT_DIR, "06_SAMPLE_QC"),
  file.path(OUT_DIR, "90_REVIEW_PACKAGE")
)
invisible(lapply(DIRS, dir.create, recursive = TRUE, showWarnings = FALSE))

LOG_FILE <- file.path(
  OUT_DIR, "00_LOGS",
  "HILIC_HIP_POS_GAP_FILL_QC_NORMALIZATION_v1_0_RUN_LOG.txt"
)

GAPFILLED_RDS <- file.path(
  OUT_DIR, "02_GAPFILLED_MATRIX",
  "HILIC_HIP_POS_ALL36_GAPFILLED_CHROMPEAKAREA.rds"
)
RAW_MATRIX_RDS <- file.path(
  OUT_DIR, "01_RAW_MATRIX",
  "HILIC_HIP_POS_RAW_FEATURE_MATRIX_CHECKPOINT.rds"
)

# ================================ PACKAGES ====================================

required_packages <- c("data.table", "xcms", "MSnbase", "BiocParallel")
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages)) {
  stop("Missing packages: ", paste(missing_packages, collapse = ", "))
}

suppressPackageStartupMessages({
  library(data.table)
  library(xcms)
  library(MSnbase)
  library(BiocParallel)
})
BiocParallel::register(BiocParallel::SerialParam(progressbar = TRUE))

# ================================ HELPERS =====================================

log_msg <- function(...) {
  msg <- paste0(
    format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
    " | ", paste(..., collapse = "")
  )
  cat(msg, "\n")
  cat(msg, "\n", file = LOG_FILE, append = TRUE)
}

write_dt <- function(x, path) {
  x <- as.data.table(x)
  if (is.null(x) || !ncol(x)) {
    x <- data.table(status = character(), detail = character())
  }
  fwrite(x, path, na = "", quote = TRUE)
  invisible(path)
}

assert_file <- function(path, label) {
  if (!file.exists(path)) stop("Missing ", label, ": ", path)
}

safe_num <- function(x) suppressWarnings(as.numeric(as.character(x)))

matrix_to_dt <- function(mat, sample_codes) {
  mat <- as.matrix(mat)
  if (ncol(mat) != length(sample_codes)) {
    stop("Matrix/sample count mismatch: ", ncol(mat), " vs ", length(sample_codes))
  }
  out <- data.table(feature_id = rownames(mat))
  for (j in seq_along(sample_codes)) {
    out[[sample_codes[j]]] <- as.numeric(mat[, j])
  }
  out
}

row_rsd <- function(mat, idx, min_n = 3L) {
  if (!length(idx)) return(rep(NA_real_, nrow(mat)))
  apply(mat[, idx, drop = FALSE], 1L, function(z) {
    z <- safe_num(z)
    z <- z[is.finite(z) & z > 0]
    if (length(z) < min_n) return(NA_real_)
    m <- mean(z)
    if (!is.finite(m) || m <= 0) return(NA_real_)
    stats::sd(z) / m * 100
  })
}

row_detect <- function(mat) {
  rowSums(is.finite(mat) & mat > 0, na.rm = TRUE)
}

# Median scaling: divide each sample by its median across eligible features,
# then multiply by the grand median of sample medians.
median_normalize <- function(mat, feature_idx) {
  if (length(feature_idx) < MIN_NORM_FEATURES) {
    stop("Too few eligible features for median normalization: ", length(feature_idx))
  }
  sub <- mat[feature_idx, , drop = FALSE]
  sample_medians <- apply(sub, 2L, function(z) {
    z <- z[is.finite(z) & z > 0]
    if (!length(z)) NA_real_ else median(z)
  })
  if (any(!is.finite(sample_medians) | sample_medians <= 0)) {
    stop("Invalid sample median encountered during median normalization.")
  }
  reference <- median(sample_medians)
  factors <- sample_medians / reference
  list(
    matrix = sweep(mat, 2L, factors, "/"),
    factors = factors,
    reference = reference
  )
}

# PQN using the median QC spectrum as reference. This is a candidate only:
# it assumes most retained features are not globally shifted.
pqn_normalize <- function(mat, feature_idx, qc_idx) {
  if (length(feature_idx) < MIN_NORM_FEATURES) {
    stop("Too few eligible features for PQN: ", length(feature_idx))
  }
  if (length(qc_idx) < 3L) stop("At least 3 QC samples are required for PQN.")

  qc_ref <- apply(mat[feature_idx, qc_idx, drop = FALSE], 1L, function(z) {
    z <- z[is.finite(z) & z > 0]
    if (!length(z)) NA_real_ else median(z)
  })

  valid <- is.finite(qc_ref) & qc_ref > 0
  if (sum(valid) < MIN_NORM_FEATURES) {
    stop("Too few valid QC reference features for PQN: ", sum(valid))
  }

  quotients <- sweep(
    mat[feature_idx[valid], , drop = FALSE],
    1L,
    qc_ref[valid],
    "/"
  )

  factors <- apply(quotients, 2L, function(z) {
    z <- z[is.finite(z) & z > 0]
    if (!length(z)) NA_real_ else median(z)
  })

  # Normalize factors to a common geometric center.
  if (any(!is.finite(factors) | factors <= 0)) {
    stop("Invalid PQN factor encountered.")
  }
  factors <- factors / exp(mean(log(factors)))
  list(
    matrix = sweep(mat, 2L, factors, "/"),
    factors = factors,
    reference_features = sum(valid)
  )
}

# ================================ PREFLIGHT ===================================

log_msg("Starting HILIC-HIP-positive Gap Filling + QC + normalization v1.0.1.")
log_msg(
  "R=", getRversion(),
  " | xcms=", as.character(packageVersion("xcms")),
  " | data.table=", as.character(packageVersion("data.table"))
)

if (!startsWith(as.character(getRversion()), "4.6")) {
  stop("Expected R 4.6.x; current R is ", getRversion())
}
if (!startsWith(as.character(packageVersion("xcms")), "4.10")) {
  stop("Expected xcms 4.10.x; current xcms is ",
       as.character(packageVersion("xcms")))
}

assert_file(GROUPED_RDS, "existing grouped RAW-RT XCMSnExp object")
assert_file(MAPPING_FILE, "sample mapping snapshot")

mapping <- fread(MAPPING_FILE, fill = TRUE)
required_map <- c(
  "file_name", "sample_code", "sample_type_workbook",
  "genotype", "age_months"
)
if (length(setdiff(required_map, names(mapping)))) {
  stop("Mapping file missing columns: ",
       paste(setdiff(required_map, names(mapping)), collapse = ", "))
}

mapping[, file_name_base := basename(as.character(file_name))]
mapping[, sample_code := as.character(sample_code)]
mapping[, sample_type := as.character(sample_type_workbook)]
mapping[, genotype := as.character(genotype)]
mapping[, age_months := safe_num(age_months)]

log_msg("Loading grouped RAW-RT object.")
xraw <- readRDS(GROUPED_RDS)

if (!methods::is(xraw, "XCMSnExp")) {
  stop("Grouped RDS is not an XCMSnExp object.")
}
if (!xcms::hasFeatures(xraw, msLevel = 1L)) {
  stop("Grouped XCMSnExp object has no MS1 features.")
}

files <- basename(MSnbase::fileNames(xraw))
if (length(files) != 36L || anyDuplicated(files)) {
  stop("Grouped object must contain 36 unique input files.")
}

manifest <- mapping[match(files, file_name_base)]
if (anyNA(manifest$sample_code)) {
  stop("Could not map all grouped-object files to sample codes.")
}
if (uniqueN(manifest$sample_code) != 36L) {
  stop("Sample mapping is not one-to-one.")
}

manifest[, sample_group := fifelse(
  tolower(sample_type) == "qc",
  "QC",
  paste0(genotype, "_", format(age_months, trim = TRUE), "M")
)]
manifest[, sample_index := seq_len(.N)]

bio_idx <- which(tolower(manifest$sample_type) == "biological")
qc_idx <- which(tolower(manifest$sample_type) == "qc")
if (length(bio_idx) != 30L || length(qc_idx) != 6L) {
  stop("Expected 30 biological samples and 6 QC samples.")
}

sample_codes <- manifest$sample_code
n_features <- nrow(xcms::featureDefinitions(xraw))
n_peaks <- nrow(xcms::chromPeaks(xraw, msLevel = 1L))

if (n_features != 13426L || n_peaks != 503871L) {
  log_msg(
    "NOTE: object dimensions differ from prior report: features=",
    n_features, "; peaks=", n_peaks,
    ". Continuing only if object validation succeeds."
  )
}

write_dt(
  manifest,
  file.path(OUT_DIR, "06_SAMPLE_QC", "GAP_FILL_SAMPLE_MANIFEST.csv")
)

log_msg(
  "Preflight passed: files=36; biological=30; QC=6; features=",
  n_features, "; chromatographic peaks=", n_peaks
)

# ============================== RAW MATRIX ====================================

if (file.exists(RAW_MATRIX_RDS)) {
  log_msg("Loading saved raw feature matrix checkpoint.")
  raw_mat <- readRDS(RAW_MATRIX_RDS)
} else {
  log_msg("Extracting raw-detection feature matrix before gap filling.")
  raw_mat <- xcms::featureValues(
    xraw,
    value = "into",
    method = "medret",
    filled = FALSE,
    missing = NA_real_,
    msLevel = 1L
  )
  saveRDS(raw_mat, RAW_MATRIX_RDS, compress = FALSE)
  log_msg("Raw matrix checkpoint saved.")
}

raw_mat <- as.matrix(raw_mat)
if (nrow(raw_mat) != n_features || ncol(raw_mat) != 36L) {
  stop("Raw feature matrix dimensions do not match grouped object.")
}
if (is.null(rownames(raw_mat)) || anyDuplicated(rownames(raw_mat))) {
  stop("Raw matrix feature IDs are missing or duplicated.")
}
if (!is.null(colnames(raw_mat)) &&
    !identical(as.character(colnames(raw_mat)), sample_codes)) {
  log_msg("Matrix column names differ from manifest; resetting after file-order validation.")
}
colnames(raw_mat) <- sample_codes

write_dt(
  matrix_to_dt(raw_mat, sample_codes),
  file.path(
    OUT_DIR, "01_RAW_MATRIX",
    "HILIC_HIP_POS_FEATURE_INTENSITY_RAW_DETECTED_RAW_RT.csv"
  )
)

# ================================ GAP FILL ====================================

if (file.exists(GAPFILLED_RDS)) {
  log_msg("Gap-filled object already exists; loading checkpoint and skipping fill.")
  xfilled <- readRDS(GAPFILLED_RDS)
} else {
  log_msg(
    "Starting one-pass gap filling with ChromPeakAreaParam; ",
    "no RT alignment and no re-detection."
  )

  if (USE_CHROM_PEAK_AREA_PARAM) {
    fill_param <- xcms::ChromPeakAreaParam()
  } else {
    stop("This release only supports ChromPeakAreaParam for the approved run.")
  }

  capture.output(
    {
      cat("Gap-filling parameter:\n")
      print(fill_param)
      cat("\nObject dimensions before filling:\n")
      cat("files=", length(files), "\n")
      cat("features=", n_features, "\n")
      cat("chromPeaks=", n_peaks, "\n")
    },
    file = file.path(
      OUT_DIR, "02_GAPFILLED_MATRIX",
      "GAP_FILL_PARAMETERS_AND_PREFLIGHT.txt"
    )
  )

  fill_start <- Sys.time()
  xfilled <- xcms::fillChromPeaks(
    xraw,
    param = fill_param,
    msLevel = 1L,
    BPPARAM = BiocParallel::SerialParam(progressbar = TRUE)
  )
  fill_elapsed <- as.numeric(difftime(Sys.time(), fill_start, units = "mins"))

  if (!methods::is(xfilled, "XCMSnExp") ||
      !xcms::hasFeatures(xfilled, msLevel = 1L)) {
    stop("Gap filling did not return a valid grouped XCMSnExp object.")
  }

  saveRDS(xfilled, GAPFILLED_RDS, compress = FALSE)
  log_msg(
    "Gap filling completed and checkpoint saved; elapsed_min=",
    round(fill_elapsed, 2)
  )
}

# =========================== RAW / FILLED MATRICES ==============================

log_msg("Extracting raw and gap-filled intensity matrices.")
filled_mat <- xcms::featureValues(
  xfilled,
  value = "into",
  method = "medret",
  filled = TRUE,
  missing = NA_real_,
  msLevel = 1L
)
filled_mat <- as.matrix(filled_mat)

if (nrow(filled_mat) != nrow(raw_mat) ||
    ncol(filled_mat) != ncol(raw_mat)) {
  stop("Gap-filled matrix dimensions differ from raw matrix.")
}
if (!identical(rownames(filled_mat), rownames(raw_mat))) {
  stop("Feature row order changed after gap filling.")
}
colnames(filled_mat) <- sample_codes

write_dt(
  matrix_to_dt(filled_mat, sample_codes),
  file.path(
    OUT_DIR, "02_GAPFILLED_MATRIX",
    "HILIC_HIP_POS_FEATURE_INTENSITY_GAPFILLED_RAW_RT.csv"
  )
)

# ================================ FEATURE QC ==================================

log_msg("Calculating detection and QC-RSD metrics before and after gap filling.")

raw_bio_detect <- row_detect(raw_mat[, bio_idx, drop = FALSE])
filled_bio_detect <- row_detect(filled_mat[, bio_idx, drop = FALSE])
raw_qc_detect <- row_detect(raw_mat[, qc_idx, drop = FALSE])
filled_qc_detect <- row_detect(filled_mat[, qc_idx, drop = FALSE])

raw_qc_rsd <- row_rsd(raw_mat, qc_idx, min_n = QC_DETECTION_MIN_N)
filled_qc_rsd <- row_rsd(filled_mat, qc_idx, min_n = QC_DETECTION_MIN_N)

n_filled_per_feature <- rowSums(
  !is.finite(raw_mat) & is.finite(filled_mat) & filled_mat > 0,
  na.rm = TRUE
)
n_raw_detected_per_feature <- row_detect(raw_mat)
n_filled_detected_per_feature <- row_detect(filled_mat)

fd <- as.data.table(as.data.frame(xcms::featureDefinitions(xfilled)),
                    keep.rownames = "feature_id")
if (!("feature_id" %in% names(fd))) {
  fd[, feature_id := rownames(as.data.frame(xcms::featureDefinitions(xfilled)))]
}
fd[, feature_id := as.character(feature_id)]

qc_metrics <- data.table(
  feature_id = rownames(raw_mat),
  n_biological_detected_raw = as.integer(raw_bio_detect),
  n_biological_detected_gapfilled = as.integer(filled_bio_detect),
  n_biological_total = length(bio_idx),
  biological_detection_fraction_raw = raw_bio_detect / length(bio_idx),
  biological_detection_fraction_gapfilled = filled_bio_detect / length(bio_idx),
  n_qc_detected_raw = as.integer(raw_qc_detect),
  n_qc_detected_gapfilled = as.integer(filled_qc_detect),
  n_qc_total = length(qc_idx),
  qc_detection_fraction_raw = raw_qc_detect / length(qc_idx),
  qc_detection_fraction_gapfilled = filled_qc_detect / length(qc_idx),
  qc_RSD_percent_raw = raw_qc_rsd,
  qc_RSD_percent_gapfilled = filled_qc_rsd,
  n_filled_values_added = as.integer(n_filled_per_feature),
  n_detected_all_samples_raw = as.integer(n_raw_detected_per_feature),
  n_detected_all_samples_gapfilled = as.integer(n_filled_detected_per_feature)
)

qc_metrics[, qc_RSD_status_gapfilled := fifelse(
  is.na(qc_RSD_percent_gapfilled) |
    n_qc_detected_gapfilled < QC_DETECTION_MIN_N,
  "INSUFFICIENT_QC",
  fifelse(
    qc_RSD_percent_gapfilled <= QC_RSD_MAX_PERCENT,
    "PASS_RSD_LE_30",
    "FAIL_RSD_GT_30"
  )
)]

qc_metrics[, feature_qc_eligible := (
  biological_detection_fraction_gapfilled >= BIO_DETECTION_MIN &
    n_qc_detected_gapfilled >= QC_DETECTION_MIN_N &
    !is.na(qc_RSD_percent_gapfilled) &
    qc_RSD_percent_gapfilled <= QC_RSD_MAX_PERCENT
)]

qc_metrics <- merge(
  fd,
  qc_metrics,
  by = "feature_id",
  all.y = TRUE,
  sort = FALSE
)

qc_metrics[, feature_order__ := match(feature_id, rownames(raw_mat))]
setorder(qc_metrics, feature_order__)
qc_metrics[, feature_order__ := NULL]
write_dt(
  qc_metrics,
  file.path(
    OUT_DIR, "03_FEATURE_QC",
    "HILIC_HIP_POS_FEATURE_QC_METRICS_RAW_VS_GAPFILLED.csv"
  )
)

qc_summary <- data.table(
  metric = c(
    "n_features_total",
    "n_features_biological_detection_ge_50pct_raw",
    "n_features_biological_detection_ge_50pct_gapfilled",
    "n_features_qc_detection_ge_3_raw",
    "n_features_qc_detection_ge_3_gapfilled",
    "n_features_qc_RSD_le_30_raw",
    "n_features_qc_RSD_le_30_gapfilled",
    "n_features_qc_RSD_gt_30_gapfilled",
    "n_features_insufficient_qc_gapfilled",
    "n_features_meeting_all_qc_filters",
    "total_gapfilled_feature_sample_values"
  ),
  value = c(
    nrow(qc_metrics),
    sum(qc_metrics$biological_detection_fraction_raw >= BIO_DETECTION_MIN,
        na.rm = TRUE),
    sum(qc_metrics$biological_detection_fraction_gapfilled >= BIO_DETECTION_MIN,
        na.rm = TRUE),
    sum(qc_metrics$n_qc_detected_raw >= QC_DETECTION_MIN_N, na.rm = TRUE),
    sum(qc_metrics$n_qc_detected_gapfilled >= QC_DETECTION_MIN_N, na.rm = TRUE),
    sum(qc_metrics$qc_RSD_percent_raw <= QC_RSD_MAX_PERCENT, na.rm = TRUE),
    sum(qc_metrics$qc_RSD_percent_gapfilled <= QC_RSD_MAX_PERCENT, na.rm = TRUE),
    sum(qc_metrics$qc_RSD_percent_gapfilled > QC_RSD_MAX_PERCENT, na.rm = TRUE),
    sum(qc_metrics$qc_RSD_status_gapfilled == "INSUFFICIENT_QC", na.rm = TRUE),
    sum(qc_metrics$feature_qc_eligible, na.rm = TRUE),
    sum(qc_metrics$n_filled_values_added, na.rm = TRUE)
  )
)
write_dt(
  qc_summary,
  file.path(OUT_DIR, "03_FEATURE_QC", "GAP_FILL_QC_SUMMARY.csv")
)

# =========================== FILTERED FEATURE MATRIX ============================

eligible_ids <- qc_metrics[feature_qc_eligible == TRUE, feature_id]
eligible_idx <- match(eligible_ids, rownames(filled_mat))
eligible_idx <- eligible_idx[!is.na(eligible_idx)]

if (length(eligible_idx) < 100L) {
  stop("Fewer than 100 features passed the prespecified QC rules.")
}

filtered_mat <- filled_mat[eligible_idx, , drop = FALSE]
write_dt(
  matrix_to_dt(filtered_mat, sample_codes),
  file.path(
    OUT_DIR, "04_FILTERED_MATRIX",
    "HILIC_HIP_POS_FEATURE_MATRIX_QC_FILTERED_GAPFILLED.csv"
  )
)
write_dt(
  qc_metrics[feature_id %chin% eligible_ids],
  file.path(
    OUT_DIR, "04_FILTERED_MATRIX",
    "QC_PASS_FEATURE_LIST.csv"
  )
)
write_dt(
  qc_metrics[!feature_id %chin% eligible_ids],
  file.path(
    OUT_DIR, "04_FILTERED_MATRIX",
    "QC_FLAGGED_FEATURE_LIST_NOT_AUTOMATICALLY_DELETED_FROM_SOURCE.csv"
  )
)

# =============================== NORMALIZATION ================================

log_msg(
  "Generating median-scaling and QC-reference PQN candidates; ",
  "no QC-LOESS correction because injection order is unavailable."
)

# Use the filtered feature set as the common normalization feature universe.
norm_feature_idx <- seq_len(nrow(filtered_mat))

med_norm <- median_normalize(filtered_mat, norm_feature_idx)
pqn_norm <- pqn_normalize(filtered_mat, norm_feature_idx, qc_idx)

write_dt(
  matrix_to_dt(med_norm$matrix, sample_codes),
  file.path(
    OUT_DIR, "05_NORMALIZATION_CANDIDATES",
    "HILIC_HIP_POS_QC_FILTERED_GAPFILLED_MEDIAN_NORMALIZED.csv"
  )
)
write_dt(
  matrix_to_dt(pqn_norm$matrix, sample_codes),
  file.path(
    OUT_DIR, "05_NORMALIZATION_CANDIDATES",
    "HILIC_HIP_POS_QC_FILTERED_GAPFILLED_PQN_NORMALIZED.csv"
  )
)

normalization_factors <- rbindlist(list(
  data.table(
    sample_code = sample_codes,
    normalization_method = "MEDIAN_SCALING",
    factor = as.numeric(med_norm$factors)
  ),
  data.table(
    sample_code = sample_codes,
    normalization_method = "PQN_QC_REFERENCE",
    factor = as.numeric(pqn_norm$factors)
  )
))
normalization_factors <- merge(
  normalization_factors,
  manifest[, .(sample_code, sample_type, sample_group, genotype, age_months)],
  by = "sample_code",
  all.x = TRUE,
  sort = FALSE
)
write_dt(
  normalization_factors,
  file.path(
    OUT_DIR, "05_NORMALIZATION_CANDIDATES",
    "NORMALIZATION_FACTORS_BY_SAMPLE.csv"
  )
)

# Sample-level QC: total signal and median signal before/after normalization.
sample_qc <- rbindlist(lapply(seq_along(sample_codes), function(j) {
  rawv <- raw_mat[, j]
  fillv <- filled_mat[, j]
  filt <- filtered_mat[, j]
  medv <- med_norm$matrix[, j]
  pqnv <- pqn_norm$matrix[, j]

  data.table(
    sample_code = sample_codes[j],
    sample_type = manifest$sample_type[j],
    sample_group = manifest$sample_group[j],
    n_detected_raw = sum(is.finite(rawv) & rawv > 0),
    n_detected_gapfilled = sum(is.finite(fillv) & fillv > 0),
    n_qc_filtered_features = sum(is.finite(filt) & filt > 0),
    raw_median_positive = if (any(is.finite(rawv) & rawv > 0))
      median(rawv[is.finite(rawv) & rawv > 0]) else NA_real_,
    gapfilled_median_positive = if (any(is.finite(fillv) & fillv > 0))
      median(fillv[is.finite(fillv) & fillv > 0]) else NA_real_,
    median_normalized_median = if (any(is.finite(medv) & medv > 0))
      median(medv[is.finite(medv) & medv > 0]) else NA_real_,
    pqn_normalized_median = if (any(is.finite(pqnv) & pqnv > 0))
      median(pqnv[is.finite(pqnv) & pqnv > 0]) else NA_real_,
    median_scaling_factor = med_norm$factors[j],
    pqn_factor = pqn_norm$factors[j]
  )
}))
write_dt(
  sample_qc,
  file.path(OUT_DIR, "06_SAMPLE_QC", "SAMPLE_LEVEL_GAPFILL_NORMALIZATION_QC.csv")
)

# Compare normalization candidates by sample-wise factor dispersion.
norm_compare <- normalization_factors[, .(
  min_factor = min(factor, na.rm = TRUE),
  median_factor = median(factor, na.rm = TRUE),
  max_factor = max(factor, na.rm = TRUE),
  factor_CV_percent = stats::sd(factor, na.rm = TRUE) /
    mean(factor, na.rm = TRUE) * 100
), by = normalization_method]
write_dt(
  norm_compare,
  file.path(
    OUT_DIR, "05_NORMALIZATION_CANDIDATES",
    "NORMALIZATION_METHOD_FACTOR_COMPARISON.csv"
  )
)

# ============================ REVIEW / STATUS =================================

status <- c(
  "HILIC-HIP-POSITIVE GAP FILL + QC + NORMALIZATION v1.0.1",
  paste0("Completed: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  paste0("R: ", getRversion()),
  paste0("xcms: ", packageVersion("xcms")),
  paste0("Samples: ", length(sample_codes), " (30 biological; 6 QC)"),
  paste0("Grouped features: ", n_features),
  paste0("Chromatographic peaks before gap filling: ", n_peaks),
  paste0("Gap-filled values added: ", sum(n_filled_per_feature)),
  paste0("Features passing QC rules: ", length(eligible_idx)),
  paste0("QC rules: biological detection >= ", BIO_DETECTION_MIN,
         "; QC detections >= ", QC_DETECTION_MIN_N,
         "; QC RSD <= ", QC_RSD_MAX_PERCENT, "%"),
  "RT alignment: NOT PERFORMED; retained existing RAW-RT grouped object.",
  "Gap filling: xcms::fillChromPeaks with ChromPeakAreaParam defaults.",
  "Normalization candidates: median scaling and QC-reference PQN.",
  "No QC-LOESS: validated injection order was unavailable.",
  "No blank subtraction: no validated blank samples were included in this 36-file manifest.",
  "No differential testing or pathway enrichment was performed.",
  "QC-filtered matrix is an analysis view; source feature object remains unchanged.",
  paste0("Output directory: ", OUT_DIR)
)
writeLines(
  status,
  file.path(OUT_DIR, "GAP_FILL_QC_NORMALIZATION_v1_0_PHASE_STATUS.txt"),
  useBytes = TRUE
)
capture.output(
  sessionInfo(),
  file = file.path(OUT_DIR, "SESSION_INFO.txt")
)

# Compact review package.
review_paths <- c(
  file.path(OUT_DIR, "03_FEATURE_QC", "GAP_FILL_QC_SUMMARY.csv"),
  file.path(OUT_DIR, "03_FEATURE_QC",
            "HILIC_HIP_POS_FEATURE_QC_METRICS_RAW_VS_GAPFILLED.csv"),
  file.path(OUT_DIR, "04_FILTERED_MATRIX", "QC_PASS_FEATURE_LIST.csv"),
  file.path(OUT_DIR, "04_FILTERED_MATRIX",
            "QC_FLAGGED_FEATURE_LIST_NOT_AUTOMATICALLY_DELETED_FROM_SOURCE.csv"),
  file.path(OUT_DIR, "05_NORMALIZATION_CANDIDATES", "NORMALIZATION_FACTORS_BY_SAMPLE.csv"),
  file.path(OUT_DIR, "05_NORMALIZATION_CANDIDATES",
            "NORMALIZATION_METHOD_FACTOR_COMPARISON.csv"),
  file.path(OUT_DIR, "06_SAMPLE_QC", "SAMPLE_LEVEL_GAPFILL_NORMALIZATION_QC.csv"),
  file.path(OUT_DIR, "GAP_FILL_QC_NORMALIZATION_v1_0_PHASE_STATUS.txt")
)
for (f in review_paths) {
  if (file.exists(f)) {
    file.copy(
      f,
      file.path(OUT_DIR, "90_REVIEW_PACKAGE", basename(f)),
      overwrite = TRUE
    )
  }
}

file.copy(
  LOG_FILE,
  file.path(OUT_DIR, "90_REVIEW_PACKAGE", basename(LOG_FILE)),
  overwrite = TRUE
)

log_msg(
  "v1.0.1 COMPLETED | features=", n_features,
  " | gapfilled_values=", sum(n_filled_per_feature),
  " | QC_pass=", length(eligible_idx),
  " | median_norm_and_PQN_candidates_exported."
)

cat("\nHILIC-HIP-positive Gap Fill + QC + normalization v1.0 completed.\n")
cat("Output directory:\n", OUT_DIR, "\n")
cat("Review package:\n", file.path(OUT_DIR, "90_REVIEW_PACKAGE"), "\n")
cat("No raw peak detection, grouping, RT alignment or differential testing was run.\n")

###############################################################################
# END
###############################################################################
