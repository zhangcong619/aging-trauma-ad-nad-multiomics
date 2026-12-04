###############################################################################
# HILIC_HIP_POS_TARGETED_MULTIPEAK_UNASSIGNED_AUDIT_v1.2.R
#
# Targeted follow-up to the completed v1.1.2 audit.
#
# Scientific questions:
#   1. Which high-risk features show broad within-sample RT spans and/or
#      repeated multi-peak assignments?
#   2. What do the underlying chromatographic peaks look like in terms of
#      m/z, RT, peak area, peak height, and adjacent RT gaps?
#   3. Are unassigned peaks concentrated in specific samples, groups, or
#      recurrent m/z-RT regions?
#   4. Do selected high-risk bw=10 features retain the same peak membership
#      under the already-computed bw=5 and bw=7.5 groupings?
#
# Safety / runtime:
#   - Reads the v1.1.2 baseline peak-assignment cache and existing grouped RDS
#     checkpoints only.
#   - Does NOT read mzXML files.
#   - Does NOT call findChromPeaks(), centWave(), or groupChromPeaks().
#   - Does NOT rerun peak detection or feature grouping.
#   - Does NOT run RT alignment, gap filling, normalization, batch correction,
#     differential analysis, pathway analysis, or metabolite identification.
#   - Does NOT overwrite any v1.1.2 outputs or RDS checkpoints.
#   - Writes all new results to a separate v1.2 output directory.
#
# Expected environment:
#   R 4.6.1; xcms 4.10.1; MSnbase 2.38.1; data.table
###############################################################################

options(stringsAsFactors = FALSE, scipen = 999)
options(BiocParallel.progressbar = FALSE)

# ================================ SETTINGS ====================================

PROJECT_ROOT <- "@AD8_ROOT@"

REPAIR_DIR <- file.path(
  PROJECT_ROOT,
  "Result2_AD_Global_Metabolic_Remodeling",
  "Stage1_3_2_2_1_Raw_MS_Processing_and_NAD_Targeted_Recovery_v1_2_3_ADMODEL_REPAIR"
)

SOURCE_AUDIT_DIR <- file.path(
  REPAIR_DIR, "20_HILIC_HIP_POS_GROUPING_QC_AUDIT_v1_1"
)
SOURCE_TABLES <- list(
  sample = file.path(
    SOURCE_AUDIT_DIR, "01_UNASSIGNED_PEAKS",
    "UNASSIGNED_PEAKS_BY_SAMPLE.csv"
  ),
  multi_feature = file.path(
    SOURCE_AUDIT_DIR, "02_MULTIPEAK_DETAIL",
    "MULTI_PEAK_FEATURE_SUMMARY.csv"
  )
)

SCAN_AUDIT_DIR <- file.path(
  REPAIR_DIR, "16_HILIC_HIP_POS_SCAN_HEADER_AUDIT_v1_0"
)
MAPPING_FILE <- file.path(
  SCAN_AUDIT_DIR, "INPUT_MAPPING_SNAPSHOT.csv"
)
GROUPED_BW10_RDS <- file.path(
  REPAIR_DIR, "18_HILIC_HIP_POS_XCMS_FULL_v1_0",
  "03_COMBINED_OBJECTS", "HILIC_HIP_POS_ALL36_GROUPED_RAWRT.rds"
)

CHECKPOINT_DIR <- file.path(SOURCE_AUDIT_DIR, "06_CHECKPOINTS")
BASELINE_CACHE <- file.path(
  CHECKPOINT_DIR, "BW10_BASELINE_PEAK_ASSIGNMENT_CACHE.rds"
)
BW5_RDS <- file.path(
  CHECKPOINT_DIR, "GROUPED_BW_5_PEAK_MEMBERSHIP.rds"
)
BW7P5_RDS <- file.path(
  CHECKPOINT_DIR, "GROUPED_BW_7p5_PEAK_MEMBERSHIP.rds"
)

OUT_DIR <- file.path(
  REPAIR_DIR, "21_HILIC_HIP_POS_TARGETED_MULTIPEAK_UNASSIGNED_AUDIT_v1_2"
)

# Dynamic high-risk feature selection.
# These thresholds are descriptive screening criteria, not automatic
# exclusion criteria or evidence of chromatographic peak splitting.
TARGET_MAX_FEATURES <- 80L
MIN_MAX_RT_SPAN_SEC <- 30
MIN_WIDE_SPAN_SAMPLES <- 5L
MIN_MAX_PEAKS_PER_SAMPLE <- 12L
MIN_MULTIPEAK_SAMPLES <- 20L

# Add explicitly flagged samples from the v1.1.2 sample audit.
# The selection also includes the eight highest-unassigned biological samples
# and the highest-unassigned QC sample, if present.
EXPLICIT_FLAGGED_SAMPLES <- c(
  "HIP_2", "HIP_18", "HIP_20", "HIP_10", "HIP_1", "HIP_30"
)

# Fine descriptive bins for recurrent unassigned peak regions.
UNASSIGNED_MZ_BIN_WIDTH <- 0.1
UNASSIGNED_RT_BIN_WIDTH_SEC <- 5
MIN_REGION_SAMPLES <- 3L
TOP_REGION_ROWS <- 500L

EXPECTED_N <- 36L
EXPECTED_BIO <- 30L
EXPECTED_QC <- 6L

# ================================ OUTPUT ======================================

OUT_DIRS <- c(
  file.path(OUT_DIR, "00_LOGS"),
  file.path(OUT_DIR, "01_TARGET_FEATURES"),
  file.path(OUT_DIR, "02_UNASSIGNED_PEAKS"),
  file.path(OUT_DIR, "03_BW_TARGETED_IDENTITY"),
  file.path(OUT_DIR, "04_SAMPLE_GROUP_SUMMARY"),
  file.path(OUT_DIR, "05_PLOTS"),
  file.path(OUT_DIR, "90_REVIEW_PACKAGE")
)
invisible(lapply(
  OUT_DIRS, dir.create,
  recursive = TRUE, showWarnings = FALSE
))

LOG_FILE <- file.path(
  OUT_DIR, "00_LOGS",
  "HILIC_HIP_POS_TARGETED_MULTIPEAK_UNASSIGNED_AUDIT_v1_2_RUN_LOG.txt"
)

# ================================ PACKAGES ====================================

required_packages <- c(
  "data.table", "xcms", "MSnbase", "BiocParallel", "Biobase", "S4Vectors"
)
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages)) {
  stop(
    "Missing required packages: ",
    paste(missing_packages, collapse = ", ")
  )
}

suppressPackageStartupMessages({
  library(data.table)
  library(xcms)
  library(MSnbase)
  library(BiocParallel)
  library(Biobase)
  library(S4Vectors)
})
BiocParallel::register(BiocParallel::SerialParam(progressbar = FALSE))

# ================================ HELPERS =====================================

log_msg <- function(...) {
  msg <- paste0(
    format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
    " | ",
    paste(..., collapse = "")
  )
  cat(msg, "\n")
  cat(msg, "\n", file = LOG_FILE, append = TRUE)
}

write_dt <- function(x, path) {
  x <- as.data.table(x)
  if (is.null(x) || ncol(x) == 0L) {
    x <- data.table(status = character(), detail = character())
  }
  fwrite(x, path, na = "", quote = TRUE)
  invisible(path)
}

assert_file <- function(path, label) {
  if (!file.exists(path)) {
    stop("Missing ", label, ": ", path)
  }
}

safe_median <- function(x) {
  x <- suppressWarnings(as.numeric(x))
  x <- x[is.finite(x)]
  if (!length(x)) return(NA_real_)
  median(x)
}

safe_max <- function(x) {
  x <- suppressWarnings(as.numeric(x))
  x <- x[is.finite(x)]
  if (!length(x)) return(NA_real_)
  max(x)
}

# Extract peak membership from an existing grouped XCMSnExp object.
# No peak detection or grouping is performed here.
extract_membership <- function(xdata, label) {
  fd <- xcms::featureDefinitions(xdata)
  fd_df <- as.data.frame(fd)
  feature_ids <- rownames(fd_df)

  if (is.null(feature_ids) || length(feature_ids) != nrow(fd_df)) {
    feature_ids <- paste0("FT", sprintf("%05d", seq_len(nrow(fd_df))))
  }

  peak_list <- as.list(fd$peakidx)
  assignment_list <- vector("list", length(peak_list))

  for (i in seq_along(peak_list)) {
    idx <- as.integer(unlist(
      peak_list[[i]], recursive = TRUE, use.names = FALSE
    ))
    idx <- idx[!is.na(idx) & idx >= 1L]
    if (length(idx)) {
      assignment_list[[i]] <- data.table(
        peak_idx = idx,
        feature_id = feature_ids[i]
      )
    }
  }

  assignment <- rbindlist(
    assignment_list, use.names = TRUE, fill = TRUE
  )
  if (!nrow(assignment)) {
    assignment <- data.table(
      peak_idx = integer(), feature_id = character()
    )
  }

  cp <- as.data.table(xcms::chromPeaks(xdata, msLevel = 1L))
  cp[, peak_idx := .I]

  list(
    assignment = unique(assignment),
    chrom_peaks = cp,
    n_features = nrow(fd_df),
    label = label
  )
}

# Compare the chromPeaks table in a saved alternative grouping with the
# baseline cache. Peak-index matching is only valid if row order and the
# underlying peak-defining columns are identical.
validate_peak_table_identity <- function(base_cp, alt_cp, label) {
  if (nrow(base_cp) != nrow(alt_cp)) {
    stop(
      label, ": chromPeaks row count differs from bw=10 baseline. ",
      "Peak-index matching is unsafe."
    )
  }

  cols <- c("mz", "rt", "sample", "into", "maxo")
  cols <- cols[cols %in% names(base_cp) & cols %in% names(alt_cp)]

  for (nm in cols) {
    ok <- isTRUE(all.equal(
      as.numeric(base_cp[[nm]]),
      as.numeric(alt_cp[[nm]]),
      tolerance = 0,
      check.attributes = FALSE
    ))
    if (!ok) {
      stop(
        label, ": chromPeaks column '", nm,
        "' differs from bw=10 baseline. ",
        "Peak-index matching is unsafe."
      )
    }
  }
  invisible(TRUE)
}

# Build targeted feature-level membership comparisons.
compare_target_features <- function(
    base_assign, alt_assign, target_ids, bw_label) {

  target_base <- base_assign[
    feature_id %chin% target_ids,
    .(peak_idx, feature_base = feature_id)
  ]

  alt_members <- alt_assign[
    , .(peak_idx, feature_alt = feature_id)
  ]

  target_shared <- merge(
    target_base, alt_members,
    by = "peak_idx", allow.cartesian = TRUE
  )

  if (!nrow(target_shared)) {
    return(list(
      pairs = data.table(),
      best = data.table(),
      split = data.table(),
      merge = data.table()
    ))
  }

  pairs <- target_shared[, .(
    n_shared_peaks = uniqueN(peak_idx)
  ), by = .(feature_base, feature_alt)]

  base_n <- base_assign[
    feature_id %chin% target_ids,
    .(n_base_peaks = uniqueN(peak_idx)),
    by = .(feature_base = feature_id)
  ]
  alt_n <- alt_assign[
    , .(n_alt_peaks = uniqueN(peak_idx)),
    by = .(feature_alt = feature_id)
  ]

  pairs <- merge(pairs, base_n, by = "feature_base", all.x = TRUE)
  pairs <- merge(pairs, alt_n, by = "feature_alt", all.x = TRUE)

  pairs[, jaccard := n_shared_peaks /
          (n_base_peaks + n_alt_peaks - n_shared_peaks)]
  pairs[, base_overlap_fraction := n_shared_peaks / n_base_peaks]
  pairs[, alt_overlap_fraction := n_shared_peaks / n_alt_peaks]
  pairs[, comparison := bw_label]

  # Count how many alternative features share peaks with each target baseline
  # feature: a one-to-many pattern is a possible split signal.
  split_summary <- pairs[, .(
    n_alt_features_sharing_peaks = as.integer(.N),
    best_jaccard = max(jaccard, na.rm = TRUE)
  ), by = feature_base]

  # Count how many baseline features share peaks with each alternative
  # feature. Use the complete baseline membership, not only selected targets.
  all_base <- base_assign[, .(
    peak_idx, feature_base_all = feature_id
  )]
  all_alt <- alt_assign[, .(
    peak_idx, feature_alt = feature_id
  )]
  all_shared <- merge(
    all_base, all_alt,
    by = "peak_idx", allow.cartesian = TRUE
  )
  merge_summary <- all_shared[, .(
    n_base_features_sharing_peaks = as.integer(uniqueN(feature_base_all))
  ), by = feature_alt]

  pairs <- merge(
    pairs, split_summary,
    by = "feature_base", all.x = TRUE
  )
  pairs <- merge(
    pairs, merge_summary,
    by = "feature_alt", all.x = TRUE
  )

  setorder(pairs, feature_base, -jaccard, -n_shared_peaks)
  best <- pairs[, .SD[1L], by = feature_base]

  split <- split_summary[n_alt_features_sharing_peaks > 1L]
  merge <- merge_summary[n_base_features_sharing_peaks > 1L]

  list(
    pairs = pairs,
    best = best,
    split = split,
    merge = merge
  )
}

# ================================ PREFLIGHT ===================================

log_msg("Starting targeted v1.2 audit.")
log_msg(
  "R=", getRversion(),
  " | xcms=", as.character(packageVersion("xcms")),
  " | output=", OUT_DIR
)

if (!startsWith(as.character(getRversion()), "4.6")) {
  stop("Expected R 4.6.x; current R is ", getRversion())
}
if (!startsWith(as.character(packageVersion("xcms")), "4.10")) {
  stop("Expected xcms 4.10.x; current xcms is ",
       as.character(packageVersion("xcms")))
}

for (nm in names(SOURCE_TABLES)) {
  assert_file(SOURCE_TABLES[[nm]], paste0("v1.1.2 ", nm, " table"))
}
assert_file(MAPPING_FILE, "validated HILIC-HIP sample mapping snapshot")
assert_file(GROUPED_BW10_RDS, "existing bw=10 grouped XCMSnExp RDS")
assert_file(BASELINE_CACHE, "v1.1.2 bw=10 baseline peak-assignment cache")
assert_file(BW5_RDS, "existing bw=5 grouping checkpoint")
assert_file(BW7P5_RDS, "existing bw=7.5 grouping checkpoint")

sample_audit <- fread(SOURCE_TABLES$sample)
multi_feature <- fread(SOURCE_TABLES$multi_feature)
mapping <- fread(MAPPING_FILE)

required_sample_cols <- c(
  "sample_code", "file_name", "sample_type", "sample_group",
  "genotype", "age_months", "n_total_chrom_peaks",
  "n_assigned_chrom_peaks", "n_unassigned_peaks",
  "unassigned_fraction"
)
missing_sample_cols <- setdiff(
  required_sample_cols, names(sample_audit)
)
if (length(missing_sample_cols)) {
  stop(
    "Sample audit table is missing columns: ",
    paste(missing_sample_cols, collapse = ", ")
  )
}

if (nrow(sample_audit) != EXPECTED_N ||
    uniqueN(sample_audit$sample_code) != EXPECTED_N) {
  stop("Expected exactly 36 unique samples in the v1.1.2 sample audit table.")
}
if (sum(tolower(sample_audit$sample_type) == "biological") != EXPECTED_BIO ||
    sum(tolower(sample_audit$sample_type) == "qc") != EXPECTED_QC) {
  stop("Expected 30 biological and 6 QC samples.")
}

required_mapping_cols <- c(
  "file_name", "sample_code", "sample_type_workbook",
  "genotype", "age_months"
)
missing_mapping_cols <- setdiff(required_mapping_cols, names(mapping))
if (length(missing_mapping_cols)) {
  stop(
    "Mapping snapshot is missing columns: ",
    paste(missing_mapping_cols, collapse = ", ")
  )
}

# CRITICAL: the v1.1.2 sample-level CSV was generated through merge(), which
# sorts rows by sample_code. Its row order must NOT be assumed to equal the
# original XCMS sample index. Recover the authoritative order from fileNames()
# of the already-existing bw=10 grouped object, then match the mapping snapshot.
log_msg("Reading existing bw=10 object only to recover authoritative sample order.")
grouped10_order <- readRDS(GROUPED_BW10_RDS)
if (!methods::is(grouped10_order, "XCMSnExp")) {
  stop("Existing bw=10 grouped RDS is not XCMSnExp.")
}
object_files <- basename(MSnbase::fileNames(grouped10_order))
rm(grouped10_order)
invisible(gc(FALSE))

if (length(object_files) != EXPECTED_N || anyDuplicated(object_files)) {
  stop("Could not recover 36 unique sample filenames from the bw=10 object.")
}

mapping[, file_name_base := basename(as.character(file_name))]
manifest <- mapping[match(object_files, file_name_base)]
if (anyNA(manifest$sample_code)) {
  stop("Could not map every XCMS file to the validated mapping snapshot.")
}

manifest[, sample_code := as.character(sample_code)]
manifest[, file_name := as.character(file_name_base)]
manifest[, sample_type := as.character(sample_type_workbook)]
manifest[, genotype := as.character(genotype)]
manifest[, age_months := suppressWarnings(as.numeric(age_months))]
manifest[, sample_group := fifelse(
  tolower(sample_type) == "qc",
  "QC",
  paste0(genotype, "_", format(age_months, trim = TRUE), "M")
)]
manifest[, sample_index := .I]

if (uniqueN(manifest$sample_code) != EXPECTED_N ||
    sum(tolower(manifest$sample_type) == "biological") != EXPECTED_BIO ||
    sum(tolower(manifest$sample_type) == "qc") != EXPECTED_QC) {
  stop("Authoritative XCMS sample mapping does not contain 30 biological + 6 QC.")
}

# Load the baseline assignment cache only after sample order has been recovered.
log_msg("Loading saved bw=10 baseline peak-assignment cache.")
cache <- readRDS(BASELINE_CACHE)

if (!all(c("assignment", "chromPeaks") %in% names(cache))) {
  stop("Baseline cache does not contain assignment and chromPeaks fields.")
}
base_assign <- as.data.table(cache$assignment)
cp <- as.data.table(cache$chromPeaks)
rm(cache)
invisible(gc(FALSE))

if (!all(c("peak_idx", "feature_id") %in% names(base_assign))) {
  stop("Baseline assignment cache has unexpected columns.")
}
if (!("sample" %in% names(cp))) {
  stop("Cached chromPeaks table has no sample column.")
}
if (!nrow(cp) || !nrow(base_assign)) {
  stop("Baseline cache is empty.")
}
if (!("peak_idx" %in% names(cp))) {
  cp[, peak_idx := .I]
}
if (!identical(as.integer(cp$peak_idx), seq_len(nrow(cp)))) {
  stop("Cached peak_idx is not the original chromPeaks row sequence.")
}

cp[, sample_index := as.integer(sample)]
if (anyNA(cp$sample_index) ||
    any(cp$sample_index < 1L | cp$sample_index > EXPECTED_N)) {
  stop("Invalid sample index in cached chromPeaks.")
}

# Validate XCMS sample-index order against v1.1.2 per-sample counts by sample
# code, not by the sorted row order of the exported CSV.
observed_counts <- tabulate(cp$sample_index, nbins = EXPECTED_N)
sample_audit_match <- sample_audit[
  match(manifest$sample_code, sample_code)
]
if (anyNA(sample_audit_match$sample_code)) {
  stop("Some XCMS sample codes are absent from the v1.1.2 sample audit table.")
}
expected_counts <- as.integer(sample_audit_match$n_total_chrom_peaks)
if (!identical(observed_counts, expected_counts)) {
  mismatch <- data.table(
    sample_index = seq_len(EXPECTED_N),
    sample_code = manifest$sample_code,
    observed_chromPeaks = observed_counts,
    expected_chromPeaks = expected_counts
  )[observed_chromPeaks != expected_chromPeaks]
  write_dt(
    mismatch,
    file.path(OUT_DIR, "00_LOGS", "SAMPLE_INDEX_VALIDATION_FAILURE.csv")
  )
  stop(
    "Sample-index order validation failed. The script stopped to prevent ",
    "incorrect sample attribution. See SAMPLE_INDEX_VALIDATION_FAILURE.csv."
  )
}

cp[, sample_code := manifest$sample_code[sample_index]]
cp[, file_name := manifest$file_name[sample_index]]
cp[, sample_type := manifest$sample_type[sample_index]]
cp[, sample_group := manifest$sample_group[sample_index]]
cp[, genotype := manifest$genotype[sample_index]]
cp[, age_months := manifest$age_months[sample_index]]

log_msg(
  "Preflight passed: peaks=", nrow(cp),
  " | assigned membership rows=", nrow(base_assign),
  " | samples=36."
)

# =========================== TARGET FEATURE SELECTION ==========================

required_feature_cols <- c(
  "feature_id", "n_samples_with_multiple_peaks",
  "median_peaks_per_sample", "max_peaks_per_sample",
  "median_rt_span_sec", "max_rt_span_sec",
  "n_close_cluster_samples", "n_intermediate_samples",
  "n_wide_span_samples"
)
missing_feature_cols <- setdiff(
  required_feature_cols, names(multi_feature)
)
if (length(missing_feature_cols)) {
  stop(
    "Multi-peak feature summary is missing columns: ",
    paste(missing_feature_cols, collapse = ", ")
  )
}

multi_feature[, feature_id := as.character(feature_id)]
multi_feature[, score_rt := suppressWarnings(as.numeric(max_rt_span_sec))]
multi_feature[, score_wide := suppressWarnings(as.numeric(n_wide_span_samples))]
multi_feature[, score_coverage := suppressWarnings(
  as.numeric(n_samples_with_multiple_peaks)
)]
multi_feature[, score_max_peaks := suppressWarnings(
  as.numeric(max_peaks_per_sample)
)]

eligible <- multi_feature[
  score_rt >= MIN_MAX_RT_SPAN_SEC |
    score_wide >= MIN_WIDE_SPAN_SAMPLES |
    score_max_peaks >= MIN_MAX_PEAKS_PER_SAMPLE |
    score_coverage >= MIN_MULTIPEAK_SAMPLES
]

if (!nrow(eligible)) {
  stop("No features met the targeted audit screening thresholds.")
}

eligible[, severity_score :=
           pmin(score_rt, 180, na.rm = TRUE) / 180 +
           pmin(score_wide, 36, na.rm = TRUE) / 36 +
           pmin(score_max_peaks, 40, na.rm = TRUE) / 40 +
           pmin(score_coverage, 36, na.rm = TRUE) / 36]

setorder(
  eligible,
  -severity_score,
  -score_rt,
  -score_wide,
  -score_coverage
)

target_features <- head(eligible, TARGET_MAX_FEATURES)
target_ids <- unique(target_features$feature_id)

target_features[, selection_reason := paste0(
  fifelse(score_rt >= MIN_MAX_RT_SPAN_SEC, "MAX_RT_SPAN_GE_30S;", ""),
  fifelse(score_wide >= MIN_WIDE_SPAN_SAMPLES, "WIDE_SPAN_SAMPLES_GE_5;", ""),
  fifelse(score_max_peaks >= MIN_MAX_PEAKS_PER_SAMPLE, "MAX_PEAKS_GE_12;", ""),
  fifelse(score_coverage >= MIN_MULTIPEAK_SAMPLES, "MULTIPEAK_SAMPLES_GE_20;", "")
)]

write_dt(
  target_features,
  file.path(
    OUT_DIR, "01_TARGET_FEATURES",
    "TARGET_FEATURES_SELECTED_FOR_PEAK_LEVEL_REVIEW.csv"
  )
)
log_msg("Selected ", length(target_ids), " high-priority features.")

# ============================ PEAK-LEVEL FEATURE DETAIL ========================

target_assignment <- base_assign[
  feature_id %chin% target_ids,
  .(peak_idx, feature_id)
]

if (!nrow(target_assignment)) {
  stop("No selected feature IDs were found in the baseline assignment cache.")
}

target_peak_detail <- merge(
  target_assignment,
  cp,
  by = "peak_idx",
  all.x = TRUE,
  sort = FALSE
)

setorder(target_peak_detail, feature_id, sample_code, rt)

target_peak_detail[, `:=`(
  rt_gap_prev_sec = NA_real_,
  mz_deviation_ppm_from_sample_median = NA_real_,
  area_fraction_within_feature_sample = NA_real_
)]

target_peak_detail[, rt_gap_prev_sec := {
  r <- suppressWarnings(as.numeric(rt))
  if (.N <= 1L) NA_real_ else c(NA_real_, diff(r))
}, by = .(feature_id, sample_code)]

target_peak_detail[, mz_deviation_ppm_from_sample_median := {
  m <- suppressWarnings(as.numeric(mz))
  med <- median(m[is.finite(m)], na.rm = TRUE)
  if (!is.finite(med) || med == 0) rep(NA_real_, .N)
  else (m - med) / med * 1e6
}, by = .(feature_id, sample_code)]

target_peak_detail[, area_fraction_within_feature_sample := {
  a <- suppressWarnings(as.numeric(into))
  total <- sum(a[is.finite(a)], na.rm = TRUE)
  if (!is.finite(total) || total <= 0) rep(NA_real_, .N)
  else a / total
}, by = .(feature_id, sample_code)]

write_dt(
  target_peak_detail,
  file.path(
    OUT_DIR, "01_TARGET_FEATURES",
    "TARGETED_FEATURE_CHROMATOGRAPHIC_PEAK_DETAIL.csv"
  )
)

target_feature_sample_summary <- target_peak_detail[, {
  r <- suppressWarnings(as.numeric(rt))
  m <- suppressWarnings(as.numeric(mz))
  a <- suppressWarnings(as.numeric(into))
  .(
    n_peaks = as.integer(.N),
    rt_min_sec = min(r, na.rm = TRUE),
    rt_max_sec = max(r, na.rm = TRUE),
    rt_span_sec = max(r, na.rm = TRUE) - min(r, na.rm = TRUE),
    mz_min = min(m, na.rm = TRUE),
    mz_max = max(m, na.rm = TRUE),
    mz_span = max(m, na.rm = TRUE) - min(m, na.rm = TRUE),
    mz_span_ppm = if (safe_median(m) > 0)
      (max(m, na.rm = TRUE) - min(m, na.rm = TRUE)) /
        safe_median(m) * 1e6 else NA_real_,
    total_into = sum(a, na.rm = TRUE),
    max_into = safe_max(a),
    dominant_peak_area_fraction =
      if (sum(a, na.rm = TRUE) > 0) safe_max(a) / sum(a, na.rm = TRUE)
      else NA_real_
  )
}, by = .(
  feature_id, sample_code, sample_type, sample_group,
  genotype, age_months
)]

write_dt(
  target_feature_sample_summary,
  file.path(
    OUT_DIR, "01_TARGET_FEATURES",
    "TARGETED_FEATURE_SAMPLE_SUMMARY.csv"
  )
)

target_cross_group <- target_feature_sample_summary[, .(
  n_samples_with_multiple_peaks = as.integer(.N),
  median_rt_span_sec = safe_median(rt_span_sec),
  max_rt_span_sec = safe_max(rt_span_sec),
  median_peaks_per_sample = safe_median(n_peaks),
  max_peaks_per_sample = safe_max(n_peaks),
  n_samples_rt_span_gt_10s = as.integer(sum(rt_span_sec > 10, na.rm = TRUE)),
  n_samples_rt_span_gt_30s = as.integer(sum(rt_span_sec > 30, na.rm = TRUE))
), by = .(feature_id, sample_group)]

write_dt(
  target_cross_group,
  file.path(
    OUT_DIR, "01_TARGET_FEATURES",
    "TARGETED_FEATURE_CROSS_GROUP_SUMMARY.csv"
  )
)

# ============================== UNASSIGNED PEAKS ===============================

assigned_peak_ids <- unique(base_assign$peak_idx)
unassigned <- cp[!peak_idx %in% assigned_peak_ids]
unassigned[, mz_bin := floor(as.numeric(mz) / UNASSIGNED_MZ_BIN_WIDTH) *
             UNASSIGNED_MZ_BIN_WIDTH]
unassigned[, rt_bin_sec := floor(as.numeric(rt) /
                                  UNASSIGNED_RT_BIN_WIDTH_SEC) *
             UNASSIGNED_RT_BIN_WIDTH_SEC]

if (nrow(unassigned) != 48679L) {
  log_msg(
    "NOTE: unassigned peak count=", nrow(unassigned),
    " (v1.1.2 audit reported 48679)."
  )
}

unassigned_by_sample <- unassigned[, .(
  n_unassigned_peaks = as.integer(.N),
  median_unassigned_mz = safe_median(mz),
  median_unassigned_rt_sec = safe_median(rt),
  median_unassigned_into = safe_median(into),
  median_unassigned_maxo = safe_median(maxo)
), by = .(
  sample_code, file_name, sample_type, sample_group,
  genotype, age_months
)]

sample_counts <- cp[, .(
  n_total_peaks_recounted = as.integer(.N)
), by = .(sample_code)]
assigned_counts <- cp[
  peak_idx %in% assigned_peak_ids,
  .(n_assigned_peaks_recounted = as.integer(.N)),
  by = .(sample_code)
]

sample_summary <- merge(
  manifest,
  sample_counts,
  by = "sample_code",
  all.x = TRUE,
  sort = FALSE
)
sample_summary <- merge(
  sample_summary, assigned_counts,
  by = "sample_code",
  all.x = TRUE,
  sort = FALSE
)
sample_summary <- merge(
  sample_summary,
  unassigned_by_sample[, .(sample_code, n_unassigned_peaks)],
  by = "sample_code",
  all.x = TRUE,
  sort = FALSE
)

for (nm in c(
  "n_assigned_peaks_recounted", "n_unassigned_peaks"
)) {
  set(sample_summary, which(is.na(sample_summary[[nm]])), nm, 0L)
}
sample_summary[, unassigned_fraction_recounted :=
                 n_unassigned_peaks / n_total_peaks_recounted]

write_dt(
  sample_summary,
  file.path(
    OUT_DIR, "04_SAMPLE_GROUP_SUMMARY",
    "UNASSIGNED_PEAKS_RECOUNTED_BY_SAMPLE.csv"
  )
)

group_summary <- sample_summary[, .(
  n_samples = as.integer(.N),
  total_chromatographic_peaks = sum(n_total_peaks_recounted),
  assigned_peaks = sum(n_assigned_peaks_recounted),
  unassigned_peaks = sum(n_unassigned_peaks),
  weighted_unassigned_fraction =
    sum(n_unassigned_peaks) / sum(n_total_peaks_recounted),
  median_sample_unassigned_fraction =
    safe_median(unassigned_fraction_recounted),
  max_sample_unassigned_fraction =
    safe_max(unassigned_fraction_recounted)
), by = .(sample_group)]

write_dt(
  group_summary,
  file.path(
    OUT_DIR, "04_SAMPLE_GROUP_SUMMARY",
    "UNASSIGNED_PEAKS_RECOUNTED_BY_GROUP.csv"
  )
)

# Select all explicitly flagged samples, the eight highest-unassigned
# biological samples, and the highest-unassigned QC sample.
bio_top <- sample_summary[
  tolower(sample_type) == "biological"
][order(-unassigned_fraction_recounted)]
qc_top <- sample_summary[
  tolower(sample_type) == "qc"
][order(-unassigned_fraction_recounted)]

selected_samples <- unique(c(
  EXPLICIT_FLAGGED_SAMPLES,
  head(bio_top$sample_code, 8L),
  head(qc_top$sample_code, 1L)
))
selected_samples <- intersect(
  selected_samples, sample_summary$sample_code
)

unassigned_target_samples <- unassigned[
  sample_code %chin% selected_samples
]
setorder(unassigned_target_samples, sample_code, rt, mz)

write_dt(
  unassigned_target_samples,
  file.path(
    OUT_DIR, "02_UNASSIGNED_PEAKS",
    "UNASSIGNED_PEAKS_TARGETED_SAMPLE_DETAIL.csv"
  )
)

write_dt(
  sample_summary[
    sample_code %chin% selected_samples
  ][order(-unassigned_fraction_recounted)],
  file.path(
    OUT_DIR, "02_UNASSIGNED_PEAKS",
    "UNASSIGNED_PEAKS_TARGET_SAMPLE_RANKING.csv"
  )
)

# Fine m/z-RT recurrent regions, summarized by sample group.
region_group <- unassigned[, .(
  n_unassigned_peaks = as.integer(.N),
  n_samples = as.integer(uniqueN(sample_code)),
  median_intensity = safe_median(into),
  median_peak_height = safe_median(maxo)
), by = .(
  mz_bin, rt_bin_sec, sample_group
)]

region_total <- unassigned[, .(
  n_unassigned_peaks_total = as.integer(.N),
  n_samples_total = as.integer(uniqueN(sample_code)),
  median_intensity_total = safe_median(into),
  median_peak_height_total = safe_median(maxo)
), by = .(mz_bin, rt_bin_sec)]

region_recurrent <- region_total[
  n_samples_total >= MIN_REGION_SAMPLES
][order(-n_samples_total, -n_unassigned_peaks_total)]

write_dt(
  head(region_recurrent, TOP_REGION_ROWS),
  file.path(
    OUT_DIR, "02_UNASSIGNED_PEAKS",
    "UNASSIGNED_MZ_RT_REGIONS_RECURRENT_TOP500.csv"
  )
)
write_dt(
  region_group,
  file.path(
    OUT_DIR, "02_UNASSIGNED_PEAKS",
    "UNASSIGNED_MZ_RT_REGIONS_BY_GROUP.csv"
  )
)

# ============================ BW TARGETED IDENTITY =============================

log_msg("Comparing selected high-risk features against saved bw=5 and bw=7.5 objects.")

bw_paths <- list(
  bw5 = BW5_RDS,
  bw7p5 = BW7P5_RDS
)

bw_target_summaries <- list()

for (bw_label in names(bw_paths)) {
  log_msg("Loading existing ", bw_label, " checkpoint.")
  x_alt <- readRDS(bw_paths[[bw_label]])

  if (!methods::is(x_alt, "XCMSnExp")) {
    stop(bw_label, " checkpoint is not an XCMSnExp object.")
  }

  alt <- extract_membership(x_alt, bw_label)
  validate_peak_table_identity(cp, alt$chrom_peaks, bw_label)

  comp <- compare_target_features(
    base_assign = base_assign,
    alt_assign = alt$assignment,
    target_ids = target_ids,
    bw_label = bw_label
  )

  write_dt(
    comp$pairs,
    file.path(
      OUT_DIR, "03_BW_TARGETED_IDENTITY",
      paste0("TARGET_FEATURES_BW10_VS_", toupper(bw_label),
             "_ALL_OVERLAP_PAIRS.csv")
    )
  )
  write_dt(
    comp$best,
    file.path(
      OUT_DIR, "03_BW_TARGETED_IDENTITY",
      paste0("TARGET_FEATURES_BW10_VS_", toupper(bw_label),
             "_BEST_MATCH.csv")
    )
  )
  write_dt(
    comp$split,
    file.path(
      OUT_DIR, "03_BW_TARGETED_IDENTITY",
      paste0("TARGET_FEATURES_BW10_VS_", toupper(bw_label),
             "_POSSIBLE_SPLIT_FLAGS.csv")
    )
  )
  write_dt(
    comp$merge,
    file.path(
      OUT_DIR, "03_BW_TARGETED_IDENTITY",
      paste0("TARGET_FEATURES_BW10_VS_", toupper(bw_label),
             "_POSSIBLE_MERGE_FLAGS.csv")
    )
  )

  bw_target_summaries[[bw_label]] <- data.table(
    comparison = paste0("bw10_vs_", bw_label),
    n_target_features = length(target_ids),
    n_target_features_with_match = uniqueN(comp$pairs$feature_base),
    n_target_features_without_match =
      length(target_ids) - uniqueN(comp$pairs$feature_base),
    n_exact_membership_matches =
      if (nrow(comp$best)) sum(comp$best$jaccard == 1, na.rm = TRUE) else 0L,
    n_best_match_jaccard_ge_0_8 =
      if (nrow(comp$best)) sum(comp$best$jaccard >= 0.8, na.rm = TRUE) else 0L,
    median_best_jaccard =
      if (nrow(comp$best)) safe_median(comp$best$jaccard) else NA_real_,
    n_target_features_with_multiple_alt_matches = nrow(comp$split),
    n_alt_features_overlapping_multiple_baseline_features = nrow(comp$merge)
  )

  rm(x_alt, alt, comp)
  invisible(gc(FALSE))
}

bw_target_summary <- rbindlist(bw_target_summaries, fill = TRUE)
write_dt(
  bw_target_summary,
  file.path(
    OUT_DIR, "03_BW_TARGETED_IDENTITY",
    "TARGETED_FEATURE_BW_IDENTITY_SUMMARY.csv"
  )
)

# ================================ PLOTS ========================================

pdf(
  file.path(OUT_DIR, "05_PLOTS",
            "TARGETED_MULTIPEAK_UNASSIGNED_AUDIT_v1_2.pdf"),
  width = 10, height = 7, onefile = TRUE
)

hist(
  target_feature_sample_summary$rt_span_sec,
  breaks = 40,
  main = "Selected high-risk feature: within-sample RT span",
  xlab = "RT span (seconds)",
  ylab = "Feature-sample pairs"
)

barplot(
  group_summary$weighted_unassigned_fraction * 100,
  names.arg = group_summary$sample_group,
  las = 2,
  main = "Unassigned chromatographic peaks by sample group",
  ylab = "Unassigned peaks (%)"
)

barplot(
  head(
    sample_summary[
      tolower(sample_type) == "biological"
    ][order(-unassigned_fraction_recounted)]$unassigned_fraction_recounted * 100,
    12L
  ),
  names.arg = head(
    sample_summary[
      tolower(sample_type) == "biological"
    ][order(-unassigned_fraction_recounted)]$sample_code,
    12L
  ),
  las = 2,
  main = "Biological samples with highest unassigned-peak fractions",
  ylab = "Unassigned peaks (%)"
)

if (nrow(bw_target_summary)) {
  barplot(
    bw_target_summary$n_best_match_jaccard_ge_0_8,
    names.arg = bw_target_summary$comparison,
    las = 2,
    main = "Targeted features with best-match Jaccard >= 0.8",
    ylab = "Number of selected features"
  )
}

dev.off()

# ============================ REVIEW PACKAGE FILES ============================

review_files <- c(
  file.path(
    OUT_DIR, "01_TARGET_FEATURES",
    "TARGET_FEATURES_SELECTED_FOR_PEAK_LEVEL_REVIEW.csv"
  ),
  file.path(
    OUT_DIR, "01_TARGET_FEATURES",
    "TARGETED_FEATURE_SAMPLE_SUMMARY.csv"
  ),
  file.path(
    OUT_DIR, "01_TARGET_FEATURES",
    "TARGETED_FEATURE_CROSS_GROUP_SUMMARY.csv"
  ),
  file.path(
    OUT_DIR, "01_TARGET_FEATURES",
    "TARGETED_FEATURE_CHROMATOGRAPHIC_PEAK_DETAIL.csv"
  ),
  file.path(
    OUT_DIR, "02_UNASSIGNED_PEAKS",
    "UNASSIGNED_PEAKS_TARGETED_SAMPLE_DETAIL.csv"
  ),
  file.path(
    OUT_DIR, "02_UNASSIGNED_PEAKS",
    "UNASSIGNED_PEAKS_TARGET_SAMPLE_RANKING.csv"
  ),
  file.path(
    OUT_DIR, "02_UNASSIGNED_PEAKS",
    "UNASSIGNED_MZ_RT_REGIONS_RECURRENT_TOP500.csv"
  ),
  file.path(
    OUT_DIR, "02_UNASSIGNED_PEAKS",
    "UNASSIGNED_MZ_RT_REGIONS_BY_GROUP.csv"
  ),
  file.path(
    OUT_DIR, "03_BW_TARGETED_IDENTITY",
    "TARGETED_FEATURE_BW_IDENTITY_SUMMARY.csv"
  ),
  file.path(
    OUT_DIR, "03_BW_TARGETED_IDENTITY",
    "TARGET_FEATURES_BW10_VS_BW5_BEST_MATCH.csv"
  ),
  file.path(
    OUT_DIR, "03_BW_TARGETED_IDENTITY",
    "TARGET_FEATURES_BW10_VS_BW7P5_BEST_MATCH.csv"
  ),
  file.path(
    OUT_DIR, "04_SAMPLE_GROUP_SUMMARY",
    "UNASSIGNED_PEAKS_RECOUNTED_BY_GROUP.csv"
  ),
  file.path(
    OUT_DIR, "05_PLOTS",
    "TARGETED_MULTIPEAK_UNASSIGNED_AUDIT_v1_2.pdf"
  )
)

for (f in review_files) {
  if (file.exists(f)) {
    file.copy(
      f,
      file.path(OUT_DIR, "90_REVIEW_PACKAGE", basename(f)),
      overwrite = TRUE
    )
  }
}

# ================================ FINAL STATUS ================================

n_assigned_unique <- uniqueN(base_assign$peak_idx)
n_unassigned <- nrow(unassigned)

status_lines <- c(
  "HILIC-HIP-POSITIVE TARGETED MULTIPEAK/UNASSIGNED AUDIT v1.2",
  paste0("Completed: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  paste0("R: ", getRversion()),
  paste0("xcms: ", packageVersion("xcms")),
  "Input: v1.1.2 cached bw=10 peak assignments and saved bw=5/bw=7.5 objects",
  paste0("Samples: ", EXPECTED_N, " (", EXPECTED_BIO, " biological; ",
         EXPECTED_QC, " QC)"),
  paste0("Chromatographic peaks: ", nrow(cp)),
  paste0("Unique peaks assigned to bw=10 features: ", n_assigned_unique),
  paste0("Unassigned peaks: ", n_unassigned),
  paste0("Selected high-priority features: ", length(target_ids)),
  paste0("Selected unassigned-peak samples: ", length(selected_samples)),
  "",
  "Interpretation restrictions:",
  "- Target feature selection is a technical screening step, not automatic filtering.",
  "- Multiple peaks and wide RT spans do not by themselves prove incorrect grouping.",
  "- Unassigned-peak differences are technical observations, not biological effects.",
  "- bw identity is based on shared chromPeaks row membership, not chemical identity.",
  "- No sample exclusion, feature exclusion, RT alignment, gap filling, normalization,",
  "  batch correction, differential analysis, pathway analysis or metabolite ID was done.",
  "- The v1.1.2 sample table order was validated against chromPeaks sample counts.",
  "",
  paste0("Output directory: ", OUT_DIR)
)

writeLines(
  status_lines,
  file.path(OUT_DIR, "TARGETED_MULTIPEAK_UNASSIGNED_AUDIT_v1_2_PHASE_STATUS.txt"),
  useBytes = TRUE
)
capture.output(
  sessionInfo(),
  file = file.path(OUT_DIR, "SESSION_INFO.txt")
)

# Include the run log and status in the small review package.
file.copy(
  LOG_FILE,
  file.path(OUT_DIR, "90_REVIEW_PACKAGE", basename(LOG_FILE)),
  overwrite = TRUE
)
file.copy(
  file.path(OUT_DIR, "TARGETED_MULTIPEAK_UNASSIGNED_AUDIT_v1_2_PHASE_STATUS.txt"),
  file.path(OUT_DIR, "90_REVIEW_PACKAGE",
            "TARGETED_MULTIPEAK_UNASSIGNED_AUDIT_v1_2_PHASE_STATUS.txt"),
  overwrite = TRUE
)

log_msg(
  "v1.2 COMPLETED | selected_features=", length(target_ids),
  " | unassigned_peaks=", n_unassigned,
  " | targeted_samples=", length(selected_samples)
)

cat("\nTargeted HILIC-HIP-positive audit v1.2 completed.\n")
cat("Output directory:\n", OUT_DIR, "\n")
cat("Compact review files:\n", file.path(OUT_DIR, "90_REVIEW_PACKAGE"), "\n")
cat("No raw peak detection or feature grouping was repeated.\n")

###############################################################################
# END
###############################################################################
