###############################################################################
# HILIC_HIP_POS_GROUPING_QC_AUDIT_v1.1.2.R
#
# Focus:
#   (1) Direct audit of unassigned chromatographic peaks.
#   (2) Peak-level dissection of multiple peaks assigned to the same feature
#       within the same sample.
#   (3) Exact peak-membership matching across PeakDensity bw=5, 7.5 and 10.
#   (4) Sample/group-level summaries and review plots.
#
# Safety:
#   - Does NOT read or reprocess mzXML files.
#   - Does NOT call findChromPeaks()/centWave().
#   - Does NOT modify existing COMBINED/GROUPED RDS files or v1.0 outputs.
#   - Does NOT perform RT alignment, gap filling, normalization, batch
#     correction, differential testing, pathway analysis or metabolite ID.
#   - New grouping sensitivity RDS objects and all outputs are saved only
#     under the new 20_HILIC_HIP_POS_GROUPING_QC_AUDIT_v1_1 directory.
#
# Target: R 4.6.1; xcms 4.10.1; MSnbase 2.38.1; data.table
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

AUDIT_V1_DIR <- file.path(REPAIR_DIR, "19_HILIC_HIP_POS_GROUPING_QC_AUDIT_v1_0")
AUDIT_V1_TABLES <- file.path(AUDIT_V1_DIR, "01_TABLES")

SCAN_AUDIT_DIR <- file.path(REPAIR_DIR, "16_HILIC_HIP_POS_SCAN_HEADER_AUDIT_v1_0")
OUT_DIR <- file.path(REPAIR_DIR, "18_HILIC_HIP_POS_XCMS_FULL_v1_0")
COMBINED_DIR <- file.path(OUT_DIR, "03_COMBINED_OBJECTS")

COMBINED_RDS <- file.path(
  COMBINED_DIR, "HILIC_HIP_POS_ALL36_COMBINED.rds"
)
GROUPED_BW10_RDS <- file.path(
  COMBINED_DIR, "HILIC_HIP_POS_ALL36_GROUPED_RAWRT.rds"
)
MAPPING_FILE <- file.path(
  SCAN_AUDIT_DIR, "INPUT_MAPPING_SNAPSHOT.csv"
)

# v1.0 audited settings: existing bw=10; comparison bw=5 and bw=7.5.
BW_VALUES <- c(5, 7.5, 10)
BASELINE_BW <- 10

# Keep every non-bw parameter unchanged from the original v1.0 grouping.
GROUPING_FIXED <- list(
  minFraction = 0.50,
  minSamples = 2L,
  binSize = 0.005,
  ppm = 10,
  maxFeatures = 50,
  rtCenterFun = "median"
)

# If the v1.0 audit's bw=5/7.5 grouping summary exists, still rebuild each
# grouping from COMBINED_RDS to retrieve peakidx membership for exact matching.
# Each grouped object is checkpointed and reused on reruns.
RUN_EXACT_BW_MATCHING <- TRUE

# Descriptive within-sample peak separation bins (seconds).
# These are review strata, not biological truth or automatic filtering rules.
RT_GAP_CLOSE_SEC <- 2
RT_GAP_WIDE_SEC <- 10

EXPECTED_N <- 36L
EXPECTED_BIO <- 30L
EXPECTED_QC <- 6L

# ================================ OUTPUT ======================================

AUDIT_OUT <- file.path(REPAIR_DIR, "20_HILIC_HIP_POS_GROUPING_QC_AUDIT_v1_1")
DIRS <- c(
  file.path(AUDIT_OUT, "00_LOGS"),
  file.path(AUDIT_OUT, "01_UNASSIGNED_PEAKS"),
  file.path(AUDIT_OUT, "02_MULTIPEAK_DETAIL"),
  file.path(AUDIT_OUT, "03_BW_IDENTITY_MATCH"),
  file.path(AUDIT_OUT, "04_SAMPLE_GROUP_QC"),
  file.path(AUDIT_OUT, "05_PLOTS"),
  file.path(AUDIT_OUT, "06_CHECKPOINTS")
)
invisible(lapply(DIRS, dir.create, recursive = TRUE, showWarnings = FALSE))

LOG_FILE <- file.path(
  AUDIT_OUT, "00_LOGS", "HILIC_HIP_POS_GROUPING_QC_AUDIT_v1_1_2_RUN_LOG.txt"
)
LOG_CONNECTION <- NULL

# ================================ PACKAGES ====================================

required <- c(
  "data.table", "xcms", "MSnbase", "BiocParallel", "Biobase", "S4Vectors"
)
missing <- required[
  !vapply(required, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing)) {
  stop("Missing packages: ", paste(missing, collapse = ", "))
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
  if (!file.exists(path)) stop("Missing ", label, ": ", path)
}

safe_numeric <- function(x) suppressWarnings(as.numeric(as.character(x)))

safe_median <- function(x) {
  x <- x[is.finite(x)]
  if (!length(x)) return(NA_real_)
  median(x)
}
safe_min <- function(x) {
  x <- x[is.finite(x)]
  if (!length(x)) return(NA_real_)
  min(x)
}
safe_max <- function(x) {
  x <- x[is.finite(x)]
  if (!length(x)) return(NA_real_)
  max(x)
}
safe_sd <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) < 2L) return(NA_real_)
  sd(x)
}

# XCMS featureDefinitions$peakidx is a list-like column containing the row
# indices of chromPeaks assigned to each feature. Return an explicit long table.
make_peak_assignment <- function(xdata, label) {
  fd <- xcms::featureDefinitions(xdata)
  cp <- xcms::chromPeaks(xdata, msLevel = 1L)

  if (!("peakidx" %in% names(fd))) {
    stop(label, ": featureDefinitions has no peakidx column.")
  }

  ids <- rownames(as.data.frame(fd))
  if (is.null(ids) || length(ids) != nrow(fd)) {
    ids <- paste0("FT", sprintf("%05d", seq_len(nrow(fd))))
  }

  peak_list <- as.list(fd$peakidx)
  rows <- vector("list", length(peak_list))

  for (i in seq_along(peak_list)) {
    idx <- as.integer(unlist(peak_list[[i]], recursive = TRUE, use.names = FALSE))
    idx <- idx[!is.na(idx) & idx >= 1L & idx <= nrow(cp)]
    if (length(idx)) {
      rows[[i]] <- data.table(
        peak_idx = idx,
        feature_id = ids[i]
      )
    }
  }

  assignment <- rbindlist(rows, use.names = TRUE, fill = TRUE)
  if (!nrow(assignment)) {
    assignment <- data.table(
      peak_idx = integer(),
      feature_id = character()
    )
  }

  if (anyDuplicated(assignment$peak_idx)) {
    dup <- assignment[, .(
      n_feature_assignments = uniqueN(feature_id),
      feature_ids = paste(unique(feature_id), collapse = ";")
    ), by = peak_idx][n_feature_assignments > 1L]
    write_dt(
      dup,
      file.path(
        AUDIT_OUT, "03_BW_IDENTITY_MATCH",
        paste0(label, "_PEAKS_ASSIGNED_TO_MULTIPLE_FEATURES.csv")
      )
    )
    log_msg(
      "WARNING: ", nrow(dup),
      " chromatographic peaks are assigned to >1 feature in ", label
    )
  }

  list(
    assignment = unique(assignment),
    feature_definitions = as.data.table(as.data.frame(fd)),
    chrom_peaks = as.data.table(cp),
    feature_ids = ids
  )
}

# Stable membership table: one row per feature with the sorted peak-index set.
make_feature_membership <- function(assignment, label) {
  if (!nrow(assignment)) {
    return(data.table(
      feature_id = character(),
      n_peaks = integer(),
      peak_signature = character()
    ))
  }
  assignment[, .(
    n_peaks = uniqueN(peak_idx),
    peak_signature = paste(sort(unique(peak_idx)), collapse = ",")
  ), by = feature_id]
}

# Compare two groupings using exact underlying chromPeak row membership.
# This is much stronger than matching only by m/z and RT.
compare_memberships <- function(base_assignment, alt_assignment, base_label, alt_label) {
  shared <- merge(
    unique(base_assignment[, .(
      peak_idx,
      feature_base = feature_id
    )]),
    unique(alt_assignment[, .(
      peak_idx,
      feature_alt = feature_id
    )]),
    by = "peak_idx"
  )

  if (!nrow(shared)) {
    return(list(
      pairs = data.table(),
      base_summary = data.table(),
      alt_summary = data.table()
    ))
  }

  overlap <- shared[, .(n_shared_peaks = .N),
                    by = .(feature_base, feature_alt)]

  base_n <- unique(base_assignment[, .(
    feature_base = feature_id,
    n_base_peaks = uniqueN(peak_idx)
  ), by = "feature_id"])
  alt_n <- unique(alt_assignment[, .(
    feature_alt = feature_id,
    n_alt_peaks = uniqueN(peak_idx)
  ), by = "feature_id"])

  overlap <- merge(overlap, base_n, by = "feature_base", all.x = TRUE)
  overlap <- merge(overlap, alt_n, by = "feature_alt", all.x = TRUE)
  overlap[, jaccard := n_shared_peaks /
            (n_base_peaks + n_alt_peaks - n_shared_peaks)]
  overlap[, base_overlap_fraction := n_shared_peaks / n_base_peaks]
  overlap[, alt_overlap_fraction := n_shared_peaks / n_alt_peaks]
  overlap[, comparison := paste(base_label, "vs", alt_label)]

  # Best match per baseline and alternate feature.
  setorder(overlap, feature_base, -jaccard, -n_shared_peaks)
  base_best <- overlap[, .SD[1L], by = feature_base]
  setnames(
    base_best,
    c("feature_alt", "jaccard", "n_shared_peaks"),
    c("best_alt_feature", "best_jaccard", "best_shared_peaks"),
    skip_absent = TRUE
  )

  setorder(overlap, feature_alt, -jaccard, -n_shared_peaks)
  alt_best <- overlap[, .SD[1L], by = feature_alt]
  setnames(
    alt_best,
    c("feature_base", "jaccard", "n_shared_peaks"),
    c("best_base_feature", "best_jaccard", "best_shared_peaks"),
    skip_absent = TRUE
  )

  list(
    pairs = overlap,
    base_summary = base_best,
    alt_summary = alt_best
  )
}

# ================================ PREFLIGHT ===================================

log_msg("Starting v1.1.2 audit (data.table type-stability fix).")
log_msg(
  "R=", getRversion(),
  " | xcms=", as.character(packageVersion("xcms")),
  " | exact_bw_matching=", RUN_EXACT_BW_MATCHING
)

if (!startsWith(as.character(getRversion()), "4.6")) {
  stop("Expected R 4.6.x; current version is ", getRversion())
}
if (!startsWith(as.character(packageVersion("xcms")), "4.10")) {
  stop("Expected xcms 4.10.x; current version is ",
       as.character(packageVersion("xcms")))
}

assert_file(MAPPING_FILE, "input mapping snapshot")
assert_file(COMBINED_RDS, "COMBINED XCMSnExp RDS")
assert_file(GROUPED_BW10_RDS, "existing bw=10 GROUPED XCMSnExp RDS")
assert_file(
  file.path(AUDIT_V1_TABLES, "SAMPLE_LEVEL_PEAK_ASSIGNMENT_AUDIT.csv"),
  "v1.0 sample-level peak assignment audit"
)

mapping <- fread(MAPPING_FILE, data.table = TRUE, fill = TRUE)
required_map <- c(
  "file_name", "sample_code", "sample_type_workbook",
  "genotype", "age_months"
)
missing_map <- setdiff(required_map, names(mapping))
if (length(missing_map)) {
  stop("Mapping snapshot missing columns: ",
       paste(missing_map, collapse = ", "))
}

mapping[, file_name := as.character(file_name)]
mapping[, sample_code := as.character(sample_code)]
mapping[, sample_type := as.character(sample_type_workbook)]
mapping[, age_months := safe_numeric(age_months)]
mapping[, genotype := as.character(genotype)]
if ("sex" %in% names(mapping)) {
  mapping[, sex := as.character(sex)]
}

if (nrow(mapping) != EXPECTED_N ||
    uniqueN(mapping$file_name) != EXPECTED_N ||
    uniqueN(mapping$sample_code) != EXPECTED_N) {
  stop("Mapping snapshot must contain exactly 36 unique files and sample codes.")
}

grouped10 <- readRDS(GROUPED_BW10_RDS)
if (!methods::is(grouped10, "XCMSnExp")) stop("GROUPED input is not XCMSnExp.")
if (!xcms::hasFeatures(grouped10, msLevel = 1L)) stop("Existing bw=10 object has no MS1 features.")
object_files <- basename(MSnbase::fileNames(grouped10))
if (length(object_files) != EXPECTED_N) stop("GROUPED object does not contain exactly 36 files.")

manifest <- mapping[match(object_files, file_name)]
if (anyNA(manifest$sample_code)) {
  stop("Could not map every XCMS object file to the validated sample manifest.")
}
manifest[, sample_group := fifelse(
  tolower(sample_type) == "qc",
  "QC",
  paste0(genotype, "_", format(age_months, trim = TRUE), "M")
)]

if (sum(tolower(manifest$sample_type) == "biological") != EXPECTED_BIO ||
    sum(tolower(manifest$sample_type) == "qc") != EXPECTED_QC) {
  stop("Expected 30 biological and 6 QC samples.")
}

log_msg("Preflight passed: 36 samples; 30 biological; 6 QC.")

# ============================ BASELINE ASSIGNMENT =============================

log_msg("Extracting bw=10 baseline peak membership.")
n_baseline_features <- nrow(xcms::featureDefinitions(grouped10))
baseline_cache <- file.path(
  AUDIT_OUT, "06_CHECKPOINTS", "BW10_BASELINE_PEAK_ASSIGNMENT_CACHE.rds"
)
if (file.exists(baseline_cache)) {
  log_msg("Reusing cached bw=10 peak assignment extraction.")
  baseline_cached <- readRDS(baseline_cache)
  base_assign <- baseline_cached$assignment
  cp <- baseline_cached$chrom_peaks
  rm(baseline_cached)
} else {
  base <- make_peak_assignment(grouped10, "BW10_BASELINE")
  base_assign <- base$assignment
  cp <- base$chrom_peaks
  saveRDS(
    list(assignment = base_assign, chromPeaks = cp),
    baseline_cache,
    compress = FALSE
  )
  log_msg("Saved bw=10 baseline peak assignment cache.")
  rm(base)
}
invisible(gc(FALSE))

if (!nrow(cp)) {
  stop("The bw=10 object returned zero chromatographic peaks.")
}
if (nrow(base_assign) && anyDuplicated(base_assign$peak_idx)) {
  duplicate_peak_assignments <- base_assign[, .(
    n_features = uniqueN(feature_id)
  ), by = peak_idx][n_features > 1L]
  if (nrow(duplicate_peak_assignments)) {
    log_msg(
      "WARNING: ", nrow(duplicate_peak_assignments),
      " chromatographic peaks are assigned to multiple bw=10 features."
    )
  }
}

if (nrow(cp) != 503871L) {
  log_msg("NOTE: observed chromPeaks count=", nrow(cp),
          " (v1.0 previously reported 503871).")
}

# Add sample identifiers and all available chromatographic peak fields.
if (!("sample" %in% names(cp))) stop("chromPeaks lacks sample column.")
cp[, peak_idx := .I]
cp[, sample_index := as.integer(sample)]
if (anyNA(cp$sample_index) ||
    any(cp$sample_index < 1L | cp$sample_index > EXPECTED_N)) {
  stop("Invalid sample indices in chromPeaks.")
}
cp[, sample_code := manifest$sample_code[sample_index]]
cp[, file_name := manifest$file_name[sample_index]]
cp[, sample_type := manifest$sample_type[sample_index]]
cp[, sample_group := manifest$sample_group[sample_index]]
cp[, genotype := manifest$genotype[sample_index]]
cp[, age_months := manifest$age_months[sample_index]]

assigned_peak_ids <- unique(base_assign$peak_idx)
all_peak_ids <- seq_len(nrow(cp))
unassigned_ids <- setdiff(all_peak_ids, assigned_peak_ids)

# One-to-one peak assignment map for baseline.
peak_map <- base_assign[, .(
  n_feature_assignments = uniqueN(feature_id),
  feature_id = paste(unique(feature_id), collapse = ";")
), by = peak_idx]
peak_map[, assigned_to_feature := TRUE]

unassigned <- cp[peak_idx %in% unassigned_ids]
unassigned[, audit_status := "UNASSIGNED_BY_PEAKDENSITY"]
write_dt(
  unassigned,
  file.path(
    AUDIT_OUT, "01_UNASSIGNED_PEAKS",
    "UNASSIGNED_CHROMATOGRAPHIC_PEAKS_ALL.csv"
  )
)

unassigned_sample <- unassigned[, .(
  n_unassigned_peaks = .N,
  median_unassigned_mz = safe_median(mz),
  median_unassigned_rt_sec = safe_median(rt),
  median_unassigned_into = safe_median(into),
  median_unassigned_maxo = safe_median(maxo)
), by = .(sample_code, file_name, sample_type, sample_group,
          genotype, age_months)]

total_by_sample <- cp[, .(n_total_chrom_peaks = .N), by = sample_code]
assigned_by_sample <- cp[peak_idx %in% assigned_peak_ids,
                         .(n_assigned_chrom_peaks = .N), by = sample_code]

sample_unassigned <- merge(
  manifest[, .(sample_code, file_name, sample_type, sample_group,
               genotype, age_months)],
  total_by_sample, by = "sample_code", all.x = TRUE
)
sample_unassigned <- merge(
  sample_unassigned, assigned_by_sample,
  by = "sample_code", all.x = TRUE
)
sample_unassigned <- merge(
  sample_unassigned,
  unassigned_sample[, .(sample_code, n_unassigned_peaks)],
  by = "sample_code", all.x = TRUE
)
for (nm in c("n_assigned_chrom_peaks", "n_unassigned_peaks")) {
  set(sample_unassigned, which(is.na(sample_unassigned[[nm]])), nm, 0L)
}
sample_unassigned[, unassigned_fraction :=
                    n_unassigned_peaks / n_total_chrom_peaks]
sample_unassigned[, assigned_fraction :=
                    n_assigned_chrom_peaks / n_total_chrom_peaks]

write_dt(
  sample_unassigned,
  file.path(
    AUDIT_OUT, "01_UNASSIGNED_PEAKS",
    "UNASSIGNED_PEAKS_BY_SAMPLE.csv"
  )
)

group_unassigned <- sample_unassigned[, .(
  n_samples = .N,
  total_chrom_peaks = sum(n_total_chrom_peaks),
  assigned_peaks = sum(n_assigned_chrom_peaks),
  unassigned_peaks = sum(n_unassigned_peaks),
  median_unassigned_fraction = median(unassigned_fraction),
  mean_unassigned_fraction = mean(unassigned_fraction),
  min_unassigned_fraction = min(unassigned_fraction),
  max_unassigned_fraction = max(unassigned_fraction)
), by = sample_group]
write_dt(
  group_unassigned,
  file.path(
    AUDIT_OUT, "01_UNASSIGNED_PEAKS",
    "UNASSIGNED_PEAKS_BY_GROUP.csv"
  )
)

# Unassigned peaks by coarse m/z and RT bins to identify regions of enrichment.
unassigned[, mz_bin_1Da := floor(mz)]
unassigned[, rt_bin_30sec := floor(rt / 30) * 30]
unassigned_regions <- unassigned[, .(
  n_unassigned_peaks = .N,
  n_samples = uniqueN(sample_code),
  median_intensity = safe_median(into),
  median_maxo = safe_median(maxo)
), by = .(mz_bin_1Da, rt_bin_30sec)]
setorder(unassigned_regions, -n_unassigned_peaks)
write_dt(
  unassigned_regions,
  file.path(
    AUDIT_OUT, "01_UNASSIGNED_PEAKS",
    "UNASSIGNED_PEAKS_MZ_RT_REGION_SUMMARY.csv"
  )
)

# ============================ MULTI-PEAK DETAIL ===============================

log_msg("Building peak-level detail for within-sample multiple-peak features.")

fd <- xcms::featureDefinitions(grouped10)
fd_df <- as.data.table(as.data.frame(fd))
fd_ids <- rownames(as.data.frame(fd))
if (is.null(fd_ids) || length(fd_ids) != nrow(fd)) {
  fd_ids <- paste0("FT", sprintf("%05d", seq_len(nrow(fd))))
}
fd_df[, feature_id := fd_ids]
fd_peakidx <- as.list(fd$peakidx)

multi_assignments <- vector("list", length(fd_peakidx))
for (i in seq_along(fd_peakidx)) {
  idx <- as.integer(unlist(fd_peakidx[[i]], recursive = TRUE, use.names = FALSE))
  idx <- idx[!is.na(idx) & idx >= 1L & idx <= nrow(cp)]
  if (length(idx)) {
    tab <- table(cp$sample_index[idx])
    multi_samples <- as.integer(names(tab)[tab > 1L])
    if (length(multi_samples)) {
      keep_idx <- idx[cp$sample_index[idx] %in% multi_samples]
      multi_assignments[[i]] <- data.table(
        feature_id = fd_df$feature_id[i],
        peak_idx = keep_idx
      )
    }
  }
}
multi_assign <- rbindlist(multi_assignments, fill = TRUE)

if (nrow(multi_assign)) {
  multi_peak_detail <- merge(
    multi_assign, cp,
    by = "peak_idx",
    all.x = TRUE,
    sort = FALSE
  )
  multi_peak_detail <- merge(
    multi_peak_detail,
    fd_df[, setdiff(names(fd_df), "peakidx"), with = FALSE],
    by = "feature_id",
    all.x = TRUE,
    suffixes = c("_peak", "_feature"),
    sort = FALSE
  )

  setorder(multi_peak_detail, feature_id, sample_code, rt)
  write_dt(
    multi_peak_detail,
    file.path(
      AUDIT_OUT, "02_MULTIPEAK_DETAIL",
      "MULTI_PEAK_ASSIGNMENTS_PEAK_LEVEL.csv"
    )
  )

  multi_group_summary <- multi_peak_detail[, {
    rt_sorted <- sort(as.numeric(rt))
    into_vals <- as.numeric(into)
    maxo_vals <- as.numeric(maxo)
    rt_gaps <- if (length(rt_sorted) >= 2L) diff(rt_sorted) else NA_real_

    .(
      n_peaks = as.integer(.N),
      rt_min_sec = as.numeric(min(rt, na.rm = TRUE)),
      rt_max_sec = as.numeric(max(rt, na.rm = TRUE)),
      rt_span_sec = as.numeric(max(rt, na.rm = TRUE) - min(rt, na.rm = TRUE)),
      min_adjacent_rt_gap_sec = if (all(is.na(rt_gaps))) NA_real_ else as.numeric(min(rt_gaps, na.rm = TRUE)),
      median_adjacent_rt_gap_sec = as.numeric(safe_median(rt_gaps)),
      max_adjacent_rt_gap_sec = if (all(is.na(rt_gaps))) NA_real_ else as.numeric(max(rt_gaps, na.rm = TRUE)),
      mz_min = as.numeric(min(mz, na.rm = TRUE)),
      mz_max = as.numeric(max(mz, na.rm = TRUE)),
      mz_span = as.numeric(max(mz, na.rm = TRUE) - min(mz, na.rm = TRUE)),
      total_into = as.numeric(sum(into_vals, na.rm = TRUE)),
      max_into = if (all(is.na(into_vals))) NA_real_ else as.numeric(max(into_vals, na.rm = TRUE)),
      median_into = as.numeric(safe_median(into_vals)),
      maxo_max = if (all(is.na(maxo_vals))) NA_real_ else as.numeric(max(maxo_vals, na.rm = TRUE)),
      intensity_dominance_fraction = if (sum(into_vals, na.rm = TRUE) > 0)
        as.numeric(max(into_vals, na.rm = TRUE) / sum(into_vals, na.rm = TRUE)) else NA_real_,
      rt_gap_pattern = {
        span <- max(rt, na.rm = TRUE) - min(rt, na.rm = TRUE)
        if (!is.finite(span)) "UNASSESSABLE"
        else if (span <= RT_GAP_CLOSE_SEC) "CLOSE_CLUSTER_LE_2S"
        else if (span <= RT_GAP_WIDE_SEC) "INTERMEDIATE_2_TO_10S"
        else "WIDE_SPAN_GT_10S"
      }
    )
  }, by = .(feature_id, sample_code, sample_type, sample_group,
           genotype, age_months)]

  write_dt(
    multi_group_summary,
    file.path(
      AUDIT_OUT, "02_MULTIPEAK_DETAIL",
      "MULTI_PEAK_FEATURE_SAMPLE_SUMMARY.csv"
    )
  )

  multi_feature_summary <- multi_group_summary[, .(
    n_samples_with_multiple_peaks = as.integer(.N),
    median_peaks_per_sample = as.numeric(median(as.numeric(n_peaks))),
    max_peaks_per_sample = as.numeric(max(as.numeric(n_peaks))),
    median_rt_span_sec = as.numeric(median(as.numeric(rt_span_sec), na.rm = TRUE)),
    max_rt_span_sec = as.numeric(max(as.numeric(rt_span_sec), na.rm = TRUE)),
    n_close_cluster_samples = as.integer(sum(rt_gap_pattern == "CLOSE_CLUSTER_LE_2S")),
    n_intermediate_samples = as.integer(sum(rt_gap_pattern == "INTERMEDIATE_2_TO_10S")),
    n_wide_span_samples = as.integer(sum(rt_gap_pattern == "WIDE_SPAN_GT_10S"))
  ), by = feature_id]

  write_dt(
    multi_feature_summary,
    file.path(
      AUDIT_OUT, "02_MULTIPEAK_DETAIL",
      "MULTI_PEAK_FEATURE_SUMMARY.csv"
    )
  )
} else {
  multi_group_summary <- data.table()
  multi_feature_summary <- data.table()
  write_dt(
    data.table(status = "No within-sample multi-peak assignments detected."),
    file.path(
      AUDIT_OUT, "02_MULTIPEAK_DETAIL",
      "MULTI_PEAK_FEATURE_SAMPLE_SUMMARY.csv"
    )
  )
}

# Release the large grouped XCMS object after baseline peak-level tables exist.
rm(grouped10)
invisible(gc(FALSE))

# ======================= EXACT BW FEATURE IDENTITY MATCH ======================

# The v1.0 sensitivity summary compared counts only. v1.1 now compares the
# actual sets of chromatographic peak indices assigned to each feature.
# Jaccard = shared peak indices / union of peak indices.
# This distinguishes stable membership from splits/merges more reliably than
# m/z/RT proximity alone.
baseline_assignment <- base_assign
baseline_membership <- make_feature_membership(
  baseline_assignment, "bw10"
)

write_dt(
  baseline_membership,
  file.path(
    AUDIT_OUT, "03_BW_IDENTITY_MATCH",
    "BW10_FEATURE_PEAK_MEMBERSHIP_SIGNATURES.csv"
  )
)

bw_compare_summaries <- list()

if (RUN_EXACT_BW_MATCHING) {
  for (bw in BW_VALUES[BW_VALUES != BASELINE_BW]) {
    bw_tag <- gsub("\\.", "p", as.character(bw))
    checkpoint_rds <- file.path(
      AUDIT_OUT, "06_CHECKPOINTS",
      paste0("GROUPED_BW_", bw_tag, "_PEAK_MEMBERSHIP.rds")
    )
    assignment_csv <- file.path(
      AUDIT_OUT, "03_BW_IDENTITY_MATCH",
      paste0("BW_", bw_tag, "_FEATURE_PEAK_ASSIGNMENTS.csv")
    )

    if (file.exists(checkpoint_rds)) {
      log_msg("Reusing saved grouping checkpoint for bw=", bw)
      x_alt <- readRDS(checkpoint_rds)
    } else {
      log_msg("Loading saved COMBINED object for bw=", bw)
      combined_for_bw <- readRDS(COMBINED_RDS)
      if (!methods::is(combined_for_bw, "XCMSnExp")) stop("COMBINED RDS is not XCMSnExp for bw=", bw)
      if (xcms::hasFeatures(combined_for_bw, msLevel = 1L)) stop("COMBINED RDS already contains features; refusing regrouping.")
      if (!identical(basename(MSnbase::fileNames(combined_for_bw)), manifest$file_name)) {
        stop("COMBINED RDS sample order differs from manifest.")
      }
      log_msg("Running groupChromPeaks from saved COMBINED object: bw=", bw)
      pd <- do.call(
        xcms::PeakDensityParam,
        c(
          list(
            sampleGroups = as.character(manifest$sample_group),
            bw = bw
          ),
          GROUPING_FIXED
        )
      )
      x_alt <- xcms::groupChromPeaks(
        combined_for_bw,
        param = pd,
        msLevel = 1L
      )
      saveRDS(x_alt, checkpoint_rds, compress = FALSE)
      log_msg("Saved grouping checkpoint: ", checkpoint_rds)
      rm(combined_for_bw, pd)
      invisible(gc(FALSE))
    }

    alt <- make_peak_assignment(x_alt, paste0("BW", bw_tag))
    alt_assign <- alt$assignment

    alt_cp <- alt$chrom_peaks
    if (nrow(alt_cp) != nrow(cp)) {
      stop(
        "Chromatographic peak row count differs between bw=10 and bw=",
        bw, "; peak-index matching is unsafe."
      )
    }
    required_peak_compare_cols <- intersect(
      c("mz", "rt", "sample", "into", "maxo"),
      intersect(names(cp), names(alt_cp))
    )
    if (length(required_peak_compare_cols)) {
      for (nm in required_peak_compare_cols) {
        if (!isTRUE(all.equal(
          as.numeric(cp[[nm]]),
          as.numeric(alt_cp[[nm]]),
          tolerance = 0,
          check.attributes = FALSE
        ))) {
          stop(
            "chromPeaks column '", nm,
            "' differs between bw=10 and bw=", bw,
            "; peak-index matching is unsafe."
          )
        }
      }
    }
    rm(alt_cp)

    write_dt(
      alt_assign,
      assignment_csv
    )

    comp <- compare_memberships(
      baseline_assignment,
      alt_assign,
      "bw10",
      paste0("bw", bw)
    )

    pair_file <- file.path(
      AUDIT_OUT, "03_BW_IDENTITY_MATCH",
      paste0("BW10_VS_BW", bw_tag, "_FEATURE_JACCARD_PAIRS.csv")
    )
    write_dt(comp$pairs, pair_file)

    base_best_file <- file.path(
      AUDIT_OUT, "03_BW_IDENTITY_MATCH",
      paste0("BW10_VS_BW", bw_tag, "_BEST_MATCH_PER_BASE_FEATURE.csv")
    )
    alt_best_file <- file.path(
      AUDIT_OUT, "03_BW_IDENTITY_MATCH",
      paste0("BW10_VS_BW", bw_tag, "_BEST_MATCH_PER_ALT_FEATURE.csv")
    )
    write_dt(comp$base_summary, base_best_file)
    write_dt(comp$alt_summary, alt_best_file)

    # For each baseline feature, quantify the number of alternate features
    # sharing any of its chromatographic peaks (one-to-many split/merge signal).
    if (nrow(comp$pairs)) {
      base_split <- comp$pairs[, .(
        n_alt_features_sharing_peaks = .N,
        max_jaccard = max(jaccard, na.rm = TRUE),
        sum_shared_peaks = sum(n_shared_peaks)
      ), by = feature_base]
      alt_merge <- comp$pairs[, .(
        n_base_features_sharing_peaks = .N,
        max_jaccard = max(jaccard, na.rm = TRUE),
        sum_shared_peaks = sum(n_shared_peaks)
      ), by = feature_alt]
    } else {
      base_split <- data.table()
      alt_merge <- data.table()
    }
    write_dt(
      base_split,
      file.path(
        AUDIT_OUT, "03_BW_IDENTITY_MATCH",
        paste0("BW10_VS_BW", bw_tag, "_BASE_FEATURE_SPLIT_AUDIT.csv")
      )
    )
    write_dt(
      alt_merge,
      file.path(
        AUDIT_OUT, "03_BW_IDENTITY_MATCH",
        paste0("BW10_VS_BW", bw_tag, "_ALT_FEATURE_MERGE_AUDIT.csv")
      )
    )

    bw_compare_summaries[[length(bw_compare_summaries) + 1L]] <- data.table(
      comparison = paste0("bw10_vs_bw", bw),
      bw_baseline_features = n_baseline_features,
      bw_alternative_features = nrow(xcms::featureDefinitions(x_alt)),
      baseline_features_with_match = uniqueN(comp$pairs$feature_base),
      baseline_features_without_match =
        n_baseline_features -
        uniqueN(comp$pairs$feature_base),
      exact_membership_matches = if (nrow(comp$pairs))
        sum(comp$pairs$jaccard == 1, na.rm = TRUE) else 0L,
      baseline_features_best_match_jaccard_ge_0_8 =
        if (nrow(comp$base_summary))
          sum(comp$base_summary$best_jaccard >= 0.8, na.rm = TRUE) else 0L,
      baseline_features_best_match_jaccard_ge_0_5 =
        if (nrow(comp$base_summary))
          sum(comp$base_summary$best_jaccard >= 0.5, na.rm = TRUE) else 0L,
      median_best_jaccard =
        if (nrow(comp$base_summary))
          median(comp$base_summary$best_jaccard, na.rm = TRUE) else NA_real_,
      baseline_features_with_multiple_alt_matches =
        if (nrow(base_split))
          sum(base_split$n_alt_features_sharing_peaks > 1L) else 0L,
      alt_features_with_multiple_baseline_matches =
        if (nrow(alt_merge))
          sum(alt_merge$n_base_features_sharing_peaks > 1L) else 0L
    )

    rm(x_alt, alt, alt_assign, comp)
    invisible(gc(FALSE))
  }
}

if (length(bw_compare_summaries)) {
  bw_identity_summary <- rbindlist(bw_compare_summaries, fill = TRUE)
  write_dt(
    bw_identity_summary,
    file.path(
      AUDIT_OUT, "03_BW_IDENTITY_MATCH",
      "BW_EXACT_PEAK_MEMBERSHIP_IDENTITY_SUMMARY.csv"
    )
  )
}

# ============================= SAMPLE/GROUP QC ================================

sample_summary <- copy(sample_unassigned)
if (nrow(multi_assign)) {
  mp_sample <- multi_group_summary[, .(
    n_feature_sample_pairs_with_multiple_peaks = .N,
    median_rt_span_sec = median(rt_span_sec, na.rm = TRUE),
    n_wide_span_pairs = sum(rt_gap_pattern == "WIDE_SPAN_GT_10S")
  ), by = sample_code]
  sample_summary <- merge(sample_summary, mp_sample,
                          by = "sample_code", all.x = TRUE)
}
write_dt(
  sample_summary,
  file.path(
    AUDIT_OUT, "04_SAMPLE_GROUP_QC",
    "SAMPLE_LEVEL_GROUPING_QC_SUMMARY.csv"
  )
)

# Injection order is not present in the workbook mapping or scan-header
# metadata reviewed for this project. Do not infer it from sample names.
write_dt(
  data.table(
    status = "NOT_AVAILABLE",
    explanation = paste(
      "No validated injection/acquisition order field was found in the",
      "input mapping snapshot or scan-header runInfo metadata.",
      "No order-based RT drift analysis was performed."
    )
  ),
  file.path(
    AUDIT_OUT, "04_SAMPLE_GROUP_QC",
    "INJECTION_ORDER_AVAILABILITY.txt"
  )
)

# ================================ PLOTS =======================================

pdf(
  file.path(AUDIT_OUT, "05_PLOTS", "GROUPING_QC_AUDIT_v1_1_2_PLOTS.pdf"),
  width = 10, height = 7, onefile = TRUE
)

hist(
  sample_unassigned$unassigned_fraction * 100,
  breaks = 15,
  main = "Unassigned chromatographic peaks by sample",
  xlab = "Unassigned peaks (%)",
  ylab = "Number of samples"
)

barplot(
  group_unassigned$median_unassigned_fraction * 100,
  names.arg = group_unassigned$sample_group,
  las = 2,
  main = "Median unassigned peak fraction by group",
  ylab = "Unassigned peaks (%)"
)

if (nrow(multi_group_summary)) {
  hist(
    multi_group_summary$rt_span_sec,
    breaks = 50,
    main = "Within-sample RT span for multi-peak feature assignments",
    xlab = "RT span (seconds)",
    ylab = "Feature-sample pairs"
  )

  boxplot(
    rt_span_sec ~ sample_group,
    data = multi_group_summary,
    las = 2,
    main = "Multi-peak RT span by biological group/QC",
    xlab = "",
    ylab = "RT span (seconds)"
  )

  plot(
    multi_group_summary$rt_span_sec,
    multi_group_summary$intensity_dominance_fraction,
    pch = 16, cex = 0.35,
    xlab = "Within-sample RT span (seconds)",
    ylab = "Largest peak / summed peak area",
    main = "RT separation versus peak-intensity dominance"
  )
}

dev.off()

# ================================ FINAL REPORT ================================

n_total_peaks <- nrow(cp)
n_assigned_peaks <- length(assigned_peak_ids)
n_unassigned <- length(unassigned_ids)

status <- c(
  "HILIC-HIP-positive GROUPING QC AUDIT v1.1.2",
  paste0("Completed: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  paste0("R: ", getRversion()),
  paste0("xcms: ", packageVersion("xcms")),
  "Samples: 36 (30 biological; 6 QC)",
  paste0("Chromatographic peaks: ", n_total_peaks),
  paste0("Unique peaks assigned to >=1 bw10 feature: ", n_assigned_peaks),
  paste0("Unassigned peaks: ", n_unassigned),
  paste0("Unassigned fraction: ", signif(n_unassigned / n_total_peaks, 5)),
  paste0("Features in bw10 object: ", n_baseline_features),
  paste0("Feature-sample pairs with multiple peaks: ",
         if (nrow(multi_group_summary)) nrow(multi_group_summary) else 0L),
  paste0("bw comparison values: ", paste(BW_VALUES, collapse = ", ")),
  "",
  "Interpretation restrictions:",
  "- Unassigned peaks are peaks not included in any bw10 feature peakidx set.",
  "- Multiple peaks in one feature/sample are descriptive flags, not automatic errors.",
  "- RT span and intensity dominance do not prove chromatographic peak splitting.",
  "- Exact membership comparison uses chromPeaks row indices from the same COMBINED object.",
  "- Jaccard similarity quantifies peak-membership overlap, not chemical identity.",
  "- Injection order was not available; no injection-order RT drift inference was made.",
  "- No RT alignment, gap filling, normalization, batch correction, differential",
  "  testing, pathway analysis or metabolite identity confirmation was performed.",
  "",
  paste0("Output directory: ", AUDIT_OUT)
)

writeLines(
  status,
  file.path(AUDIT_OUT, "GROUPING_QC_AUDIT_v1_1_PHASE_STATUS.txt"),
  useBytes = TRUE
)
capture.output(
  sessionInfo(),
  file = file.path(AUDIT_OUT, "SESSION_INFO.txt")
)

log_msg(
  "v1.1.2 COMPLETED | total_peaks=", n_total_peaks,
  " | assigned=", n_assigned_peaks,
  " | unassigned=", n_unassigned,
  " | unassigned_fraction=", signif(n_unassigned / n_total_peaks, 5)
)

cat("\nHILIC-HIP-positive grouping QC audit v1.1.2 completed.\n")
cat("Output directory:\n", AUDIT_OUT, "\n")
cat("Unassigned peaks: ", n_unassigned, "/", n_total_peaks, "\n")
cat("Do not run gap filling until these audit outputs are reviewed.\n")

###############################################################################
# END
###############################################################################
