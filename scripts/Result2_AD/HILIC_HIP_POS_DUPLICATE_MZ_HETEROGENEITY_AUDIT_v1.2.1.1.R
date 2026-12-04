###############################################################################
# HILIC_HIP_POS_DUPLICATE_MZ_HETEROGENEITY_AUDIT_v1.2.1.1.R
#
# Purpose:
#   A focused follow-up to v1.2. It audits:
#     (1) exact duplicate chromatographic peak records across all 36 files;
#     (2) same-boundary / near-duplicate peak-record candidates;
#     (3) potential duplicate-area inflation if records were naively summed;
#     (4) within-feature/sample m/z heterogeneity in the 80 v1.2 high-risk
#         features, using 10/15/20/30 ppm mass-clustering sensitivity;
#     (5) raw-record versus exact-duplicate-collapsed sensitivity results;
#     (6) the actual saved PeakDensityParam configuration.
#
# Runtime protection:
#   - Reads existing v1.1.2 cache, v1.2 outputs, and the existing grouped RDS.
#   - Does NOT read mzXML.
#   - Does NOT run findChromPeaks(), centWave(), groupChromPeaks(),
#     adjustRtime(), fillChromPeaks(), or gap filling.
#   - Does NOT remove peaks/features from source objects.
#   - Does NOT overwrite any earlier output.
#   - All results go to a new v1.2.1 directory.
#
# Important interpretation:
#   Exact duplicate records and m/z heterogeneity are audit flags, not
#   automatic proof of erroneous peak detection or metabolite identity.
#   Duplicate-collapsed tables are sensitivity analyses only.
#
# Expected environment:
#   R 4.6.1; xcms 4.10.1; MSnbase 2.38.1; data.table; BiocParallel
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

V11_AUDIT_DIR <- file.path(
  REPAIR_DIR, "20_HILIC_HIP_POS_GROUPING_QC_AUDIT_v1_1"
)
V12_AUDIT_DIR <- file.path(
  REPAIR_DIR, "21_HILIC_HIP_POS_TARGETED_MULTIPEAK_UNASSIGNED_AUDIT_v1_2"
)
XCMS_DIR <- file.path(REPAIR_DIR, "18_HILIC_HIP_POS_XCMS_FULL_v1_0")
SCAN_AUDIT_DIR <- file.path(
  REPAIR_DIR, "16_HILIC_HIP_POS_SCAN_HEADER_AUDIT_v1_0"
)

BASELINE_CACHE <- file.path(
  V11_AUDIT_DIR, "06_CHECKPOINTS",
  "BW10_BASELINE_PEAK_ASSIGNMENT_CACHE.rds"
)
SAMPLE_AUDIT_FILE <- file.path(
  V11_AUDIT_DIR, "01_UNASSIGNED_PEAKS",
  "UNASSIGNED_PEAKS_BY_SAMPLE.csv"
)
V12_TARGET_FEATURE_FILE <- file.path(
  V12_AUDIT_DIR, "01_TARGET_FEATURES",
  "TARGET_FEATURES_SELECTED_FOR_PEAK_LEVEL_REVIEW.csv"
)
V12_TARGET_PEAK_FILE <- file.path(
  V12_AUDIT_DIR, "01_TARGET_FEATURES",
  "TARGETED_FEATURE_CHROMATOGRAPHIC_PEAK_DETAIL.csv"
)
MAPPING_FILE <- file.path(
  SCAN_AUDIT_DIR, "INPUT_MAPPING_SNAPSHOT.csv"
)
GROUPED_RDS <- file.path(
  XCMS_DIR, "03_COMBINED_OBJECTS",
  "HILIC_HIP_POS_ALL36_GROUPED_RAWRT.rds"
)
GROUP_PARAM_RDS <- file.path(
  XCMS_DIR, "PEAK_DENSITY_GROUPING_PARAMETERS.rds"
)
GROUP_PARAM_TXT <- file.path(
  XCMS_DIR, "PEAK_DENSITY_GROUPING_PARAMETERS.txt"
)

OUT_DIR <- file.path(
  REPAIR_DIR,
  "22_HILIC_HIP_POS_DUPLICATE_MZ_HETEROGENEITY_AUDIT_v1_2_1"
)

EXPECTED_N <- 36L
EXPECTED_BIO <- 30L
EXPECTED_QC <- 6L

# The original XCMS script records these values. The saved S4 parameter object
# is also read and exported below, so the values can be checked against it.
EXPECTED_GROUP_PARAMS <- data.table(
  parameter = c(
    "bw", "minFraction", "minSamples", "binSize",
    "ppm", "maxFeatures", "rtCenterFun"
  ),
  expected_value = c(
    "10", "0.5", "2", "0.005", "10", "50", "median"
  )
)

# m/z cluster thresholds are descriptive sensitivity settings.
MZ_CLUSTER_PPM <- c(10, 15, 20, 30)
MZ_HETEROGENEITY_FLAG_PPM <- 15

# Keep exact duplicate collapse as a sensitivity analysis only.
# Never use these settings to modify the source XCMS object.
WRITE_FULL_TARGET_PEAK_DETAIL <- TRUE

# ================================ OUTPUT ======================================

OUT_DIRS <- c(
  file.path(OUT_DIR, "00_LOGS"),
  file.path(OUT_DIR, "01_GLOBAL_DUPLICATES"),
  file.path(OUT_DIR, "02_TARGET_MZ_HETEROGENEITY"),
  file.path(OUT_DIR, "03_GROUPING_PARAMETER_AUDIT"),
  file.path(OUT_DIR, "04_PLOTS"),
  file.path(OUT_DIR, "90_REVIEW_PACKAGE")
)
invisible(lapply(
  OUT_DIRS, dir.create,
  recursive = TRUE, showWarnings = FALSE
))

LOG_FILE <- file.path(
  OUT_DIR, "00_LOGS",
  "HILIC_HIP_POS_DUPLICATE_MZ_HETEROGENEITY_AUDIT_v1_2_1_RUN_LOG.txt"
)

# ================================ PACKAGES ====================================

required_packages <- c(
  "data.table", "xcms", "MSnbase", "BiocParallel"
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

safe_num <- function(x) {
  suppressWarnings(as.numeric(x))
}

safe_median <- function(x) {
  x <- safe_num(x)
  x <- x[is.finite(x)]
  if (!length(x)) return(NA_real_)
  median(x)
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

collapse_unique <- function(x, sep = ";") {
  x <- unique(as.character(x[!is.na(x) & nzchar(as.character(x))]))
  if (!length(x)) return(NA_character_)
  paste(x, collapse = sep)
}

# Deterministic anchor-based 1D mass clustering. Each cluster is anchored to
# its first (lowest) m/z value; this avoids unlimited single-linkage chaining.
cluster_mz_anchor <- function(mz, ppm_tolerance) {
  mz <- safe_num(mz)
  out <- rep(NA_integer_, length(mz))
  valid <- which(is.finite(mz) & mz > 0)
  if (!length(valid)) return(out)

  ord <- valid[order(mz[valid])]
  cluster_id <- 0L
  anchor <- NA_real_

  for (idx in ord) {
    if (cluster_id == 0L) {
      cluster_id <- 1L
      anchor <- mz[idx]
    } else {
      ppm_delta <- abs(mz[idx] - anchor) / anchor * 1e6
      if (!is.finite(ppm_delta) || ppm_delta > ppm_tolerance) {
        cluster_id <- cluster_id + 1L
        anchor <- mz[idx]
      }
    }
    out[idx] <- cluster_id
  }
  out
}

get_slot_as_text <- function(object, slot_name) {
  if (!isS4(object) ||
      !(slot_name %in% methods::slotNames(object))) {
    return(NA_character_)
  }
  value <- tryCatch(
    methods::slot(object, slot_name),
    error = function(e) NULL
  )
  if (is.null(value) || !length(value)) return(NA_character_)
  paste(as.character(value), collapse = ";")
}

# Build cluster-level and feature-sample-level summaries for one peak table.
build_mz_cluster_sensitivity <- function(dat, ppm_values, data_label) {
  cluster_tables <- vector("list", length(ppm_values))
  sample_tables <- vector("list", length(ppm_values))
  names(cluster_tables) <- paste0("ppm", ppm_values)
  names(sample_tables) <- paste0("ppm", ppm_values)

  for (p in ppm_values) {
    tmp <- copy(dat)
    tmp[, mz_cluster_id := cluster_mz_anchor(mz, p),
        by = .(feature_id, sample_code)]

    cluster_summary <- tmp[, {
      mzv <- safe_num(mz)
      rtv <- safe_num(rt)
      areav <- safe_num(into)
      .(
        n_peak_records = as.integer(.N),
        n_unique_peak_idx = as.integer(uniqueN(peak_idx)),
        mz_min = safe_min(mzv),
        mz_max = safe_max(mzv),
        mz_median = safe_median(mzv),
        mz_span_ppm = if (safe_median(mzv) > 0) {
          (safe_max(mzv) - safe_min(mzv)) / safe_median(mzv) * 1e6
        } else {
          NA_real_
        },
        rt_min_sec = safe_min(rtv),
        rt_max_sec = safe_max(rtv),
        rt_span_sec = safe_max(rtv) - safe_min(rtv),
        total_into = sum(areav, na.rm = TRUE),
        max_into = safe_max(areav)
      )
    }, by = .(
      feature_id, sample_code, sample_group, genotype, age_months,
      mz_cluster_id
    )]

    cluster_summary[, `:=`(
      mz_ppm_tolerance = as.integer(p),
      data_view = data_label
    )]

    sample_summary <- cluster_summary[, .(
      n_mz_clusters = as.integer(uniqueN(mz_cluster_id)),
      n_peak_records = as.integer(sum(n_peak_records)),
      n_unique_peak_idx = as.integer(sum(n_unique_peak_idx)),
      max_cluster_rt_span_sec = safe_max(rt_span_sec),
      max_cluster_mz_span_ppm = safe_max(mz_span_ppm),
      total_into_across_clusters = sum(total_into, na.rm = TRUE),
      n_clusters_rt_span_gt_10s =
        as.integer(sum(rt_span_sec > 10, na.rm = TRUE))
    ), by = .(
      feature_id, sample_code, sample_group, genotype, age_months
    )]

    sample_summary[, `:=`(
      mz_ppm_tolerance = as.integer(p),
      data_view = data_label
    )]

    cluster_tables[[paste0("ppm", p)]] <- cluster_summary
    sample_tables[[paste0("ppm", p)]] <- sample_summary
    rm(tmp)
  }

  list(
    clusters = rbindlist(cluster_tables, use.names = TRUE, fill = TRUE),
    samples = rbindlist(sample_tables, use.names = TRUE, fill = TRUE)
  )
}

# ================================ PREFLIGHT ===================================

log_msg("Starting v1.2.1.1 hotfix duplicate/mass-heterogeneity audit.")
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

required_files <- c(
  BASELINE_CACHE, SAMPLE_AUDIT_FILE, V12_TARGET_FEATURE_FILE,
  V12_TARGET_PEAK_FILE, MAPPING_FILE, GROUPED_RDS,
  GROUP_PARAM_RDS
)
missing_files <- required_files[!file.exists(required_files)]
if (length(missing_files)) {
  stop(
    "Required existing inputs are missing:\n",
    paste(missing_files, collapse = "\n")
  )
}

sample_audit <- fread(SAMPLE_AUDIT_FILE)
target_features <- fread(V12_TARGET_FEATURE_FILE)
v12_target_detail <- fread(V12_TARGET_PEAK_FILE)
mapping <- fread(MAPPING_FILE)

required_sample_cols <- c(
  "sample_code", "n_total_chrom_peaks", "sample_type"
)
if (length(setdiff(required_sample_cols, names(sample_audit)))) {
  stop("v1.1.2 sample audit table is missing required columns.")
}
if (nrow(sample_audit) != EXPECTED_N ||
    uniqueN(sample_audit$sample_code) != EXPECTED_N) {
  stop("v1.1.2 sample audit must contain 36 unique samples.")
}
if (sum(tolower(sample_audit$sample_type) == "biological") != EXPECTED_BIO ||
    sum(tolower(sample_audit$sample_type) == "qc") != EXPECTED_QC) {
  stop("Expected 30 biological and 6 QC samples in v1.1.2 sample audit.")
}
if (!("feature_id" %in% names(target_features)) ||
    !("feature_id" %in% names(v12_target_detail))) {
  stop("v1.2 target files do not contain feature_id.")
}

# Recover the authoritative XCMS sample order from the saved grouped object.
# This object is read only; no XCMS processing function is called.
log_msg("Reading existing grouped RDS to recover sample order and feature count.")
grouped10 <- readRDS(GROUPED_RDS)
if (!methods::is(grouped10, "XCMSnExp")) {
  stop("Saved grouped RDS is not an XCMSnExp object.")
}
object_files <- basename(MSnbase::fileNames(grouped10))
if (length(object_files) != EXPECTED_N || anyDuplicated(object_files)) {
  stop("Could not recover 36 unique filenames from grouped RDS.")
}
n_features_grouped_object <- nrow(xcms::featureDefinitions(grouped10))
rm(grouped10)
invisible(gc(FALSE))

required_mapping_cols <- c(
  "file_name", "sample_code", "sample_type_workbook",
  "genotype", "age_months"
)
if (length(setdiff(required_mapping_cols, names(mapping)))) {
  stop("INPUT_MAPPING_SNAPSHOT.csv is missing required columns.")
}
mapping[, file_name_base := basename(as.character(file_name))]
manifest <- mapping[match(object_files, file_name_base)]
if (anyNA(manifest$sample_code)) {
  stop("At least one XCMS filename could not be mapped to a sample code.")
}

manifest[, sample_code := as.character(sample_code)]
manifest[, file_name := file_name_base]
manifest[, sample_type := as.character(sample_type_workbook)]
manifest[, genotype := as.character(genotype)]
manifest[, age_months := safe_num(age_months)]
manifest[, sample_group := fifelse(
  tolower(sample_type) == "qc",
  "QC",
  paste0(genotype, "_", format(age_months, trim = TRUE), "M")
)]
manifest[, sample_index := as.integer(seq_len(.N))]

if (uniqueN(manifest$sample_code) != EXPECTED_N ||
    sum(tolower(manifest$sample_type) == "biological") != EXPECTED_BIO ||
    sum(tolower(manifest$sample_type) == "qc") != EXPECTED_QC) {
  stop("Authoritative sample mapping is not 30 biological + 6 QC.")
}

# Load the cached chromPeaks table and peak-to-feature membership.
log_msg("Loading v1.1.2 baseline cache.")
cache <- readRDS(BASELINE_CACHE)
if (!all(c("assignment", "chromPeaks") %in% names(cache))) {
  stop("Baseline cache must contain assignment and chromPeaks.")
}
base_assign <- as.data.table(cache$assignment)
cp <- as.data.table(cache$chromPeaks)
rm(cache)
invisible(gc(FALSE))

if (!all(c("peak_idx", "feature_id") %in% names(base_assign))) {
  stop("Baseline assignment table must contain peak_idx and feature_id.")
}
if (!("sample" %in% names(cp))) {
  stop("Cached chromPeaks table has no sample column.")
}
if (!nrow(cp) || !nrow(base_assign)) {
  stop("Baseline cache is empty.")
}

if (!("peak_idx" %in% names(cp))) {
  cp[, peak_idx := as.integer(seq_len(.N))]
}
if (!identical(as.integer(cp$peak_idx), as.integer(seq_len(nrow(cp))))) {
  stop("Cached peak_idx is not the original chromPeaks row sequence.")
}

base_assign[, peak_idx := as.integer(peak_idx)]
base_assign[, feature_id := as.character(feature_id)]
base_assign <- unique(base_assign[, .(peak_idx, feature_id)])
if (anyNA(base_assign$peak_idx) ||
    any(base_assign$peak_idx < 1L | base_assign$peak_idx > nrow(cp))) {
  stop("Invalid peak_idx in baseline peak-to-feature assignment.")
}

cp[, sample_index := as.integer(sample)]
if (anyNA(cp$sample_index) ||
    any(cp$sample_index < 1L | cp$sample_index > EXPECTED_N)) {
  stop("Invalid sample index in cached chromPeaks.")
}

# Validate sample order by matching each XCMS sample index to the
# v1.1.2 sample audit's per-sample chromatographic peak count.
observed_counts <- tabulate(cp$sample_index, nbins = EXPECTED_N)
sample_audit_match <- sample_audit[
  match(manifest$sample_code, sample_code)
]
if (anyNA(sample_audit_match$sample_code)) {
  stop("Some mapped sample codes are absent from the v1.1.2 audit.")
}
expected_counts <- as.integer(sample_audit_match$n_total_chrom_peaks)
if (!identical(as.integer(observed_counts), expected_counts)) {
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
    "Sample-index validation failed. See SAMPLE_INDEX_VALIDATION_FAILURE.csv; ",
    "no sample-level conclusions were generated."
  )
}

cp[, sample_code := manifest$sample_code[sample_index]]
cp[, file_name := manifest$file_name[sample_index]]
cp[, sample_type := manifest$sample_type[sample_index]]
cp[, sample_group := manifest$sample_group[sample_index]]
cp[, genotype := manifest$genotype[sample_index]]
cp[, age_months := manifest$age_months[sample_index]]

log_msg(
  "Preflight passed: samples=36; chromPeaks=", nrow(cp),
  "; assigned membership rows=", nrow(base_assign),
  "; grouped features=", n_features_grouped_object
)

# =========================== GROUPING PARAMETER AUDIT ==========================

log_msg("Reading saved PeakDensityParam object.")
group_param <- readRDS(GROUP_PARAM_RDS)
param_slots <- if (isS4(group_param)) {
  methods::slotNames(group_param)
} else {
  character()
}

actual_param <- data.table(
  parameter = param_slots,
  actual_value = vapply(
    param_slots,
    function(nm) get_slot_as_text(group_param, nm),
    character(1)
  )
)
param_audit <- merge(
  EXPECTED_GROUP_PARAMS,
  actual_param,
  by = "parameter",
  all = TRUE,
  sort = FALSE
)
param_audit[, matches_expected := ifelse(
  is.na(actual_value), NA,
  trimws(actual_value) == trimws(expected_value)
)]
write_dt(
  param_audit,
  file.path(
    OUT_DIR, "03_GROUPING_PARAMETER_AUDIT",
    "PEAK_DENSITY_PARAMETER_SLOT_AUDIT.csv"
  )
)
capture.output(
  {
    cat("Saved PeakDensityParam object:\n")
    print(group_param)
    cat("\nStructure:\n")
    str(group_param)
  },
  file = file.path(
    OUT_DIR, "03_GROUPING_PARAMETER_AUDIT",
    "PEAK_DENSITY_PARAMETER_OBJECT_DETAILS.txt"
  )
)
if (file.exists(GROUP_PARAM_TXT)) {
  file.copy(
    GROUP_PARAM_TXT,
    file.path(
      OUT_DIR, "03_GROUPING_PARAMETER_AUDIT",
      "ORIGINAL_PEAK_DENSITY_GROUPING_PARAMETERS.txt"
    ),
    overwrite = TRUE
  )
}
rm(group_param, actual_param)
invisible(gc(FALSE))

# =========================== PEAK ASSIGNMENT AUDIT ==============================

log_msg("Auditing peak-to-feature assignment multiplicity.")
assignment_multiplicity <- base_assign[, .(
  n_feature_assignments = as.integer(uniqueN(feature_id)),
  feature_ids = collapse_unique(feature_id)
), by = peak_idx]

assignment_multiplicity_summary <- assignment_multiplicity[, .(
  n_peak_indices_in_assignment_table = as.integer(.N),
  n_assigned_once = as.integer(sum(n_feature_assignments == 1L)),
  n_assigned_to_multiple_features =
    as.integer(sum(n_feature_assignments > 1L))
)]
# Include all peaks in the denominator, including those absent from assignment.
n_assigned_unique <- uniqueN(base_assign$peak_idx)
assignment_multiplicity_summary[, `:=`(
  n_total_chromPeaks = as.integer(nrow(cp)),
  n_unique_assigned_peak_indices = as.integer(n_assigned_unique),
  n_unassigned_peak_indices_from_chromPeaks =
    as.integer(nrow(cp) - n_assigned_unique)
)]
write_dt(
  assignment_multiplicity_summary,
  file.path(
    OUT_DIR, "01_GLOBAL_DUPLICATES",
    "PEAK_TO_FEATURE_ASSIGNMENT_MULTIPLICITY_SUMMARY.csv"
  )
)
write_dt(
  assignment_multiplicity[n_feature_assignments > 1L],
  file.path(
    OUT_DIR, "01_GLOBAL_DUPLICATES",
    "PEAKS_ASSIGNED_TO_MULTIPLE_FEATURES.csv"
  )
)

# ============================== EXACT DUPLICATES ================================

log_msg("Computing exact duplicate peak signatures across all 36 samples.")

exact_fields <- c(
  "mz", "mzmin", "mzmax", "rt", "rtmin", "rtmax",
  "into", "intb", "maxo", "sn"
)
exact_fields <- exact_fields[exact_fields %in% names(cp)]
if (length(exact_fields) < 8L) {
  stop("Too few chromatographic peak fields for an exact duplicate audit.")
}
exact_key <- c("sample_index", exact_fields)

# .GRP creates a stable row-group identifier for each exact signature.
cp[, exact_dup_group_id := .GRP, by = exact_key]
cp[, exact_dup_n := as.integer(.N), by = "exact_dup_group_id"]

dup_rows <- cp[exact_dup_n > 1L]
exact_dup_group_summary <- dup_rows[, .(
  n_records = as.integer(.N),
  n_extra_records = as.integer(.N - 1L),
  peak_indices = paste(peak_idx, collapse = ";"),
  sample_code = sample_code[1L],
  sample_group = sample_group[1L],
  sample_type = sample_type[1L],
  mz = safe_median(mz),
  rt_sec = safe_median(rt),
  into_per_record = safe_median(into),
  maxo_per_record = safe_median(maxo),
  summed_into_if_all_records_are_added = sum(safe_num(into), na.rm = TRUE),
  max_single_record_into = safe_max(into),
  potential_excess_into_vs_one_record =
    max(0, sum(safe_num(into), na.rm = TRUE) - safe_max(into))
), by = exact_dup_group_id]

# Link exact duplicate groups to the existing feature membership.
dup_assignment <- merge(
  dup_rows[, .(
    exact_dup_group_id, peak_idx, sample_code, sample_group,
    mz, rt, into, maxo
  )],
  base_assign,
  by = "peak_idx",
  all.x = TRUE,
  allow.cartesian = TRUE,
  sort = FALSE
)
dup_assignment <- unique(dup_assignment)

dup_group_feature <- dup_assignment[, .(
  n_peak_indices = as.integer(uniqueN(peak_idx)),
  feature_ids = collapse_unique(feature_id),
  n_feature_ids = as.integer(uniqueN(feature_id[!is.na(feature_id)]))
), by = exact_dup_group_id]

exact_dup_group_summary <- merge(
  exact_dup_group_summary,
  dup_group_feature,
  by = "exact_dup_group_id",
  all.x = TRUE,
  sort = FALSE
)

write_dt(
  exact_dup_group_summary,
  file.path(
    OUT_DIR, "01_GLOBAL_DUPLICATES",
    "EXACT_DUPLICATE_PEAK_GROUPS_ALL36.csv"
  )
)
write_dt(
  dup_assignment,
  file.path(
    OUT_DIR, "01_GLOBAL_DUPLICATES",
    "EXACT_DUPLICATE_PEAK_GROUPS_WITH_FEATURE_ASSIGNMENT.csv"
  )
)

exact_dup_by_sample <- exact_dup_group_summary[, .(
  n_exact_duplicate_groups = as.integer(.N),
  n_extra_duplicate_records = as.integer(sum(n_extra_records)),
  n_records_in_duplicate_groups = as.integer(sum(n_records)),
  potential_excess_into_vs_one_record =
    sum(potential_excess_into_vs_one_record, na.rm = TRUE)
), by = .(sample_code, sample_group, sample_type)]

sample_peak_area <- cp[, .(
  total_chromPeaks_into = sum(safe_num(into), na.rm = TRUE),
  n_chromPeaks = as.integer(.N)
), by = .(sample_code, sample_group, sample_type)]

exact_dup_by_sample <- merge(
  exact_dup_by_sample,
  sample_peak_area,
  by = c("sample_code", "sample_group", "sample_type"),
  all = TRUE
)
exact_dup_by_sample[is.na(n_exact_duplicate_groups),
                    `:=`(n_exact_duplicate_groups = 0L,
                         n_extra_duplicate_records = 0L,
                         n_records_in_duplicate_groups = 0L,
                         potential_excess_into_vs_one_record = 0)]
exact_dup_by_sample[, potential_excess_into_fraction_of_all_peak_into :=
                      fifelse(
                        total_chromPeaks_into > 0,
                        potential_excess_into_vs_one_record /
                          total_chromPeaks_into,
                        NA_real_
                      )]

write_dt(
  exact_dup_by_sample[order(-n_extra_duplicate_records)],
  file.path(
    OUT_DIR, "01_GLOBAL_DUPLICATES",
    "EXACT_DUPLICATE_SUMMARY_BY_SAMPLE.csv"
  )
)

exact_dup_by_group <- exact_dup_group_summary[, .(
  n_samples_with_exact_duplicates = as.integer(uniqueN(sample_code)),
  n_exact_duplicate_groups = as.integer(.N),
  n_extra_duplicate_records = as.integer(sum(n_extra_records)),
  potential_excess_into_vs_one_record =
    sum(potential_excess_into_vs_one_record, na.rm = TRUE)
), by = sample_group]
write_dt(
  exact_dup_by_group,
  file.path(
    OUT_DIR, "01_GLOBAL_DUPLICATES",
    "EXACT_DUPLICATE_SUMMARY_BY_SAMPLE_GROUP.csv"
  )
)

dup_feature_groups <- dup_assignment[
  !is.na(feature_id),
  .(
    n_peak_indices = as.integer(uniqueN(peak_idx)),
    area_sum = sum(safe_num(into), na.rm = TRUE),
    area_max = safe_max(into),
    sample_code = sample_code[1L],
    sample_group = sample_group[1L]
  ),
  by = .(exact_dup_group_id, feature_id)
]
dup_feature_groups[, `:=`(
  n_extra_peak_records = as.integer(pmax(n_peak_indices - 1L, 0L)),
  potential_excess_into_vs_one_record = pmax(area_sum - area_max, 0)
)]
dup_feature_summary <- dup_feature_groups[, .(
  n_duplicate_groups = as.integer(uniqueN(exact_dup_group_id)),
  n_samples_affected = as.integer(uniqueN(sample_code)),
  n_extra_peak_records = as.integer(sum(n_extra_peak_records)),
  potential_excess_into_vs_one_record =
    sum(potential_excess_into_vs_one_record, na.rm = TRUE)
), by = feature_id][order(-n_extra_peak_records)]
write_dt(
  dup_feature_summary,
  file.path(
    OUT_DIR, "01_GLOBAL_DUPLICATES",
    "EXACT_DUPLICATE_POTENTIAL_IMPACT_BY_FEATURE.csv"
  )
)
write_dt(
  dup_feature_groups,
  file.path(
    OUT_DIR, "01_GLOBAL_DUPLICATES",
    "EXACT_DUPLICATE_POTENTIAL_IMPACT_BY_FEATURE_SAMPLE_GROUP.csv"
  )
)

# ======================= SAME-BOUNDARY DUPLICATE CANDIDATES =====================

log_msg("Checking repeated peak-boundary signatures (candidate duplicates).")
boundary_fields <- c("mzmin", "mzmax", "rtmin", "rtmax")
if (all(boundary_fields %in% names(cp))) {
  boundary_key <- c("sample_index", boundary_fields)
  cp[, boundary_group_id := .GRP, by = boundary_key]
  cp[, boundary_group_n := as.integer(.N), by = "boundary_group_id"]
  boundary_rows <- cp[boundary_group_n > 1L]

  boundary_summary <- boundary_rows[, .(
    n_records = as.integer(.N),
    n_unique_mz_centroids = as.integer(uniqueN(mz)),
    mz_centroid_min = safe_min(mz),
    mz_centroid_max = safe_max(mz),
    mz_centroid_span_ppm = if (safe_median(mz) > 0) {
      (safe_max(mz) - safe_min(mz)) / safe_median(mz) * 1e6
    } else {
      NA_real_
    },
    n_unique_into_values = as.integer(uniqueN(into)),
    into_min = safe_min(into),
    into_max = safe_max(into),
    peak_indices = paste(peak_idx, collapse = ";"),
    sample_code = sample_code[1L],
    sample_group = sample_group[1L]
  ), by = boundary_group_id]

  write_dt(
    boundary_summary[order(-n_records, -mz_centroid_span_ppm)],
    file.path(
      OUT_DIR, "01_GLOBAL_DUPLICATES",
      "SAME_BOUNDARY_PEAK_RECORD_CANDIDATES.csv"
    )
  )
} else {
  boundary_summary <- data.table()
  write_dt(
    data.table(status = "Required boundary fields were unavailable."),
    file.path(
      OUT_DIR, "01_GLOBAL_DUPLICATES",
      "SAME_BOUNDARY_PEAK_RECORD_CANDIDATES.csv"
    )
  )
}

# ============================ TARGET FEATURE DETAIL =============================

log_msg("Preparing all v1.2 high-risk features for m/z heterogeneity analysis.")
target_ids <- unique(as.character(target_features$feature_id))
target_ids <- target_ids[!is.na(target_ids) & nzchar(target_ids)]
if (length(target_ids) != 80L) {
  log_msg("NOTE: v1.2 target feature count is ", length(target_ids), " (expected 80).")
}

target_assignment <- base_assign[
  feature_id %chin% target_ids,
  .(peak_idx, feature_id)
]
if (!nrow(target_assignment)) {
  stop("No v1.2 target features were found in the baseline assignment cache.")
}

target_detail <- merge(
  target_assignment,
  cp,
  by = "peak_idx",
  all.x = TRUE,
  sort = FALSE
)
setorder(target_detail, feature_id, sample_code, rt, peak_idx)

# Reconcile the newly reconstructed target assignments against the v1.2
# peak-level export before conducting duplicate/mass-cluster analyses.
v12_keys <- unique(v12_target_detail[, .(
  peak_idx = as.integer(peak_idx),
  feature_id = as.character(feature_id)
)])
current_keys <- unique(target_detail[, .(
  peak_idx = as.integer(peak_idx),
  feature_id = as.character(feature_id)
)])
missing_from_rebuilt <- fsetdiff(v12_keys, current_keys)
extra_in_rebuilt <- fsetdiff(current_keys, v12_keys)
if (nrow(missing_from_rebuilt) || nrow(extra_in_rebuilt)) {
  write_dt(
    missing_from_rebuilt,
    file.path(OUT_DIR, "00_LOGS", "V12_TARGET_KEY_MISSING_FROM_CACHE.csv")
  )
  write_dt(
    extra_in_rebuilt,
    file.path(OUT_DIR, "00_LOGS", "V12_TARGET_KEY_EXTRA_IN_CACHE.csv")
  )
  stop(
    "The v1.2 target peak export does not match the rebuilt cache membership. ",
    "See the two key-difference files; no downstream v1.2.1 summary was accepted."
  )
}
log_msg(
  "v1.2 target reconciliation passed: ",
  nrow(current_keys), " unique feature-peak assignments."
)

if (WRITE_FULL_TARGET_PEAK_DETAIL) {
  write_dt(
    target_detail,
    file.path(
      OUT_DIR, "02_TARGET_MZ_HETEROGENEITY",
      "TARGET_FEATURE_PEAK_DETAIL_RAW_RECORDS.csv"
    )
  )
}

# Exact-duplicate-collapsed sensitivity view within each feature/sample.
# This is a separate table only; no source peak is deleted.
dedup_signature_fields <- c(
  "mz", "mzmin", "mzmax", "rt", "rtmin", "rtmax",
  "into", "intb", "maxo", "sn"
)
dedup_signature_fields <- dedup_signature_fields[
  dedup_signature_fields %in% names(target_detail)
]
dedup_by <- c("feature_id", "sample_code", dedup_signature_fields)
setorderv(target_detail, c("feature_id", "sample_code", "peak_idx"))
target_detail_unique <- target_detail[
  !duplicated(target_detail, by = dedup_by)
]

write_dt(
  target_detail_unique,
  file.path(
    OUT_DIR, "02_TARGET_MZ_HETEROGENEITY",
    "TARGET_FEATURE_PEAK_DETAIL_EXACT_DUPLICATES_COLLAPSED_SENSITIVITY.csv"
  )
)

# Per feature/sample raw and exact-duplicate-collapsed m/z span.
span_summary <- function(dat, view_label) {
  out <- dat[, {
    mzv <- safe_num(mz)
    rtv <- safe_num(rt)
    .(
      n_peak_records = as.integer(.N),
      n_unique_peak_idx = as.integer(uniqueN(peak_idx)),
      mz_min = safe_min(mzv),
      mz_max = safe_max(mzv),
      mz_median = safe_median(mzv),
      mz_span = safe_max(mzv) - safe_min(mzv),
      mz_span_ppm = if (safe_median(mzv) > 0) {
        (safe_max(mzv) - safe_min(mzv)) / safe_median(mzv) * 1e6
      } else {
        NA_real_
      },
      rt_min_sec = safe_min(rtv),
      rt_max_sec = safe_max(rtv),
      rt_span_sec = safe_max(rtv) - safe_min(rtv),
      total_into = sum(safe_num(into), na.rm = TRUE),
      max_into = safe_max(into)
    )
  }, by = .(
    feature_id, sample_code, sample_group, sample_type,
    genotype, age_months
  )]
  out[, data_view := view_label]
  out
}

raw_span <- span_summary(target_detail, "RAW_RECORDS")
unique_span <- span_summary(target_detail_unique, "EXACT_DUPLICATES_COLLAPSED")
write_dt(
  raw_span,
  file.path(
    OUT_DIR, "02_TARGET_MZ_HETEROGENEITY",
    "TARGET_FEATURE_SAMPLE_MZ_SPAN_RAW.csv"
  )
)
write_dt(
  unique_span,
  file.path(
    OUT_DIR, "02_TARGET_MZ_HETEROGENEITY",
    "TARGET_FEATURE_SAMPLE_MZ_SPAN_DUPLICATE_COLLAPSED.csv"
  )
)

# ============================ M/Z CLUSTER SENSITIVITY ===========================

log_msg(
  "Running m/z cluster sensitivity at ",
  paste(MZ_CLUSTER_PPM, collapse = "/"), " ppm; no XCMS grouping is run."
)

raw_clusters <- build_mz_cluster_sensitivity(
  target_detail, MZ_CLUSTER_PPM, "RAW_RECORDS"
)
unique_clusters <- build_mz_cluster_sensitivity(
  target_detail_unique, MZ_CLUSTER_PPM, "EXACT_DUPLICATES_COLLAPSED"
)

cluster_detail_all <- rbindlist(
  list(raw_clusters$clusters, unique_clusters$clusters),
  use.names = TRUE, fill = TRUE
)
sample_cluster_all <- rbindlist(
  list(raw_clusters$samples, unique_clusters$samples),
  use.names = TRUE, fill = TRUE
)

write_dt(
  cluster_detail_all,
  file.path(
    OUT_DIR, "02_TARGET_MZ_HETEROGENEITY",
    "TARGET_FEATURE_MZ_CLUSTER_DETAIL_ALL_THRESHOLDS.csv"
  )
)
write_dt(
  sample_cluster_all,
  file.path(
    OUT_DIR, "02_TARGET_MZ_HETEROGENEITY",
    "TARGET_FEATURE_SAMPLE_MZ_CLUSTER_COUNTS_ALL_THRESHOLDS.csv"
  )
)

# Detailed 10-ppm membership tables for direct review.
raw_10ppm <- target_detail
raw_10ppm[, mz_cluster_id_10ppm := cluster_mz_anchor(mz, 10),
          by = .(feature_id, sample_code)]
unique_10ppm <- target_detail_unique
unique_10ppm[, mz_cluster_id_10ppm := cluster_mz_anchor(mz, 10),
              by = .(feature_id, sample_code)]

write_dt(
  raw_10ppm,
  file.path(
    OUT_DIR, "02_TARGET_MZ_HETEROGENEITY",
    "TARGET_FEATURE_MZ_CLUSTER_MEMBERSHIP_10PPM_RAW.csv"
  )
)
write_dt(
  unique_10ppm,
  file.path(
    OUT_DIR, "02_TARGET_MZ_HETEROGENEITY",
    "TARGET_FEATURE_MZ_CLUSTER_MEMBERSHIP_10PPM_DUPLICATE_COLLAPSED.csv"
  )
)

# Merge 10/15/20/30 ppm cluster counts into raw and duplicate-collapsed spans.
sample_cluster_wide <- dcast(
  sample_cluster_all,
  feature_id + sample_code + sample_group + genotype + age_months +
    data_view ~ mz_ppm_tolerance,
  value.var = "n_mz_clusters"
)
cluster_count_cols <- as.character(MZ_CLUSTER_PPM)
for (nm in cluster_count_cols) {
  if (nm %in% names(sample_cluster_wide)) {
    setnames(sample_cluster_wide, nm, paste0("n_mz_clusters_", nm, "ppm"))
  }
}
raw_span[, data_view := "RAW_RECORDS"]
unique_span[, data_view := "EXACT_DUPLICATES_COLLAPSED"]
span_all <- rbindlist(list(raw_span, unique_span), use.names = TRUE, fill = TRUE)
span_all <- merge(
  span_all,
  sample_cluster_wide,
  by = c(
    "feature_id", "sample_code", "sample_group",
    "genotype", "age_months", "data_view"
  ),
  all.x = TRUE,
  sort = FALSE
)

span_all[, mz_heterogeneity_flag_gt_15ppm :=
           !is.na(mz_span_ppm) & mz_span_ppm > MZ_HETEROGENEITY_FLAG_PPM]
span_all[, multiple_mass_clusters_10ppm :=
           !is.na(n_mz_clusters_10ppm) & n_mz_clusters_10ppm > 1L]
span_all[, multiple_mass_clusters_15ppm :=
           !is.na(n_mz_clusters_15ppm) & n_mz_clusters_15ppm > 1L]

write_dt(
  span_all,
  file.path(
    OUT_DIR, "02_TARGET_MZ_HETEROGENEITY",
    "TARGET_FEATURE_SAMPLE_MZ_HETEROGENEITY_INTEGRATED.csv"
  )
)

feature_mz_summary <- span_all[, .(
  n_feature_sample_combinations = as.integer(.N),
  n_samples_mz_span_gt_15ppm =
    as.integer(sum(mz_heterogeneity_flag_gt_15ppm, na.rm = TRUE)),
  n_samples_with_multiple_10ppm_mass_clusters =
    as.integer(sum(multiple_mass_clusters_10ppm, na.rm = TRUE)),
  n_samples_with_multiple_15ppm_mass_clusters =
    as.integer(sum(multiple_mass_clusters_15ppm, na.rm = TRUE)),
  median_mz_span_ppm = safe_median(mz_span_ppm),
  max_mz_span_ppm = safe_max(mz_span_ppm),
  median_n_mz_clusters_10ppm = safe_median(n_mz_clusters_10ppm),
  max_n_mz_clusters_10ppm = safe_max(n_mz_clusters_10ppm)
), by = .(feature_id, data_view)]

write_dt(
  feature_mz_summary[order(data_view, -n_samples_mz_span_gt_15ppm,
                           -max_mz_span_ppm)],
  file.path(
    OUT_DIR, "02_TARGET_MZ_HETEROGENEITY",
    "TARGET_FEATURE_MZ_HETEROGENEITY_SUMMARY.csv"
  )
)

high_heterogeneity <- span_all[
  data_view == "RAW_RECORDS" &
    (mz_heterogeneity_flag_gt_15ppm | multiple_mass_clusters_10ppm)
][order(-mz_span_ppm, -n_mz_clusters_10ppm)]

write_dt(
  high_heterogeneity,
  file.path(
    OUT_DIR, "02_TARGET_MZ_HETEROGENEITY",
    "HIGH_PRIORITY_MZ_HETEROGENEITY_FEATURE_SAMPLE_FLAGS.csv"
  )
)

# Cross-group summaries to distinguish recurrent technical patterns from
# isolated sample-specific observations.
heterogeneity_group_summary <- span_all[, .(
  n_samples = as.integer(.N),
  n_samples_mz_span_gt_15ppm =
    as.integer(sum(mz_heterogeneity_flag_gt_15ppm, na.rm = TRUE)),
  fraction_samples_mz_span_gt_15ppm =
    mean(mz_heterogeneity_flag_gt_15ppm, na.rm = TRUE),
  median_mz_span_ppm = safe_median(mz_span_ppm),
  max_mz_span_ppm = safe_max(mz_span_ppm),
  median_n_mz_clusters_10ppm = safe_median(n_mz_clusters_10ppm),
  fraction_samples_multiple_10ppm_clusters =
    mean(multiple_mass_clusters_10ppm, na.rm = TRUE)
), by = .(feature_id, sample_group, data_view)]

write_dt(
  heterogeneity_group_summary,
  file.path(
    OUT_DIR, "02_TARGET_MZ_HETEROGENEITY",
    "TARGET_FEATURE_MZ_HETEROGENEITY_BY_GROUP.csv"
  )
)

# ============================ DUPLICATE IMPACT ON TARGETS =======================

target_dup_groups <- dup_feature_groups[
  feature_id %chin% target_ids
]
write_dt(
  target_dup_groups,
  file.path(
    OUT_DIR, "01_GLOBAL_DUPLICATES",
    "TARGET_FEATURE_DUPLICATE_IMPACT_BY_FEATURE_SAMPLE.csv"
  )
)

target_dup_feature_summary <- dup_feature_summary[
  feature_id %chin% target_ids
]
write_dt(
  target_dup_feature_summary,
  file.path(
    OUT_DIR, "01_GLOBAL_DUPLICATES",
    "TARGET_FEATURE_DUPLICATE_IMPACT_SUMMARY.csv"
  )
)

# ================================ PLOTS ========================================

pdf(
  file.path(
    OUT_DIR, "04_PLOTS",
    "DUPLICATE_MZ_HETEROGENEITY_AUDIT_v1_2_1.pdf"
  ),
  width = 10, height = 7, onefile = TRUE
)

if (nrow(exact_dup_group_summary)) {
  hist(
    exact_dup_group_summary$n_records,
    breaks = 30,
    main = "Exact duplicate peak records per duplicate group",
    xlab = "Records in exact duplicate group",
    ylab = "Number of duplicate groups"
  )
} else {
  plot.new()
  title("No exact duplicate peak records detected")
}

if (nrow(exact_dup_by_sample)) {
  barplot(
    exact_dup_by_sample$n_extra_duplicate_records,
    names.arg = exact_dup_by_sample$sample_code,
    las = 2,
    main = "Extra exact duplicate peak records by sample",
    ylab = "Extra records"
  )
}

if (nrow(high_heterogeneity)) {
  top_plot <- head(high_heterogeneity, 25L)
  barplot(
    top_plot$mz_span_ppm,
    names.arg = paste(top_plot$feature_id, top_plot$sample_code, sep = "\n"),
    las = 2,
    cex.names = 0.55,
    main = "Largest within-feature/sample m/z spans",
    ylab = "m/z span (ppm)"
  )
}

plot_data <- feature_mz_summary[
  data_view == "RAW_RECORDS"
][order(-n_samples_mz_span_gt_15ppm)]
if (nrow(plot_data)) {
  top_plot <- head(plot_data, 25L)
  barplot(
    top_plot$n_samples_mz_span_gt_15ppm,
    names.arg = top_plot$feature_id,
    las = 2,
    cex.names = 0.65,
    main = "High-risk features with m/z span >15 ppm",
    ylab = "Feature-sample combinations"
  )
}

dev.off()

# ============================ REVIEW PACKAGE ==================================

review_files <- c(
  file.path(
    OUT_DIR, "01_GLOBAL_DUPLICATES",
    "PEAK_TO_FEATURE_ASSIGNMENT_MULTIPLICITY_SUMMARY.csv"
  ),
  file.path(
    OUT_DIR, "01_GLOBAL_DUPLICATES",
    "EXACT_DUPLICATE_PEAK_GROUPS_ALL36.csv"
  ),
  file.path(
    OUT_DIR, "01_GLOBAL_DUPLICATES",
    "EXACT_DUPLICATE_SUMMARY_BY_SAMPLE.csv"
  ),
  file.path(
    OUT_DIR, "01_GLOBAL_DUPLICATES",
    "EXACT_DUPLICATE_SUMMARY_BY_SAMPLE_GROUP.csv"
  ),
  file.path(
    OUT_DIR, "01_GLOBAL_DUPLICATES",
    "EXACT_DUPLICATE_POTENTIAL_IMPACT_BY_FEATURE.csv"
  ),
  file.path(
    OUT_DIR, "01_GLOBAL_DUPLICATES",
    "SAME_BOUNDARY_PEAK_RECORD_CANDIDATES.csv"
  ),
  file.path(
    OUT_DIR, "01_GLOBAL_DUPLICATES",
    "TARGET_FEATURE_DUPLICATE_IMPACT_SUMMARY.csv"
  ),
  file.path(
    OUT_DIR, "02_TARGET_MZ_HETEROGENEITY",
    "TARGET_FEATURE_SAMPLE_MZ_HETEROGENEITY_INTEGRATED.csv"
  ),
  file.path(
    OUT_DIR, "02_TARGET_MZ_HETEROGENEITY",
    "TARGET_FEATURE_MZ_HETEROGENEITY_SUMMARY.csv"
  ),
  file.path(
    OUT_DIR, "02_TARGET_MZ_HETEROGENEITY",
    "HIGH_PRIORITY_MZ_HETEROGENEITY_FEATURE_SAMPLE_FLAGS.csv"
  ),
  file.path(
    OUT_DIR, "02_TARGET_MZ_HETEROGENEITY",
    "TARGET_FEATURE_MZ_HETEROGENEITY_BY_GROUP.csv"
  ),
  file.path(
    OUT_DIR, "03_GROUPING_PARAMETER_AUDIT",
    "PEAK_DENSITY_PARAMETER_SLOT_AUDIT.csv"
  ),
  file.path(
    OUT_DIR, "04_PLOTS",
    "DUPLICATE_MZ_HETEROGENEITY_AUDIT_v1_2_1.pdf"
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

n_exact_dup_groups <- nrow(exact_dup_group_summary)
n_exact_dup_extra <- if (n_exact_dup_groups) {
  sum(exact_dup_group_summary$n_extra_records)
} else {
  0L
}
n_boundary_candidate_groups <- nrow(boundary_summary)
n_target_combinations_gt15 <- sum(
  raw_span$mz_span_ppm > MZ_HETEROGENEITY_FLAG_PPM,
  na.rm = TRUE
)
n_target_features_gt15 <- uniqueN(
  raw_span[mz_span_ppm > MZ_HETEROGENEITY_FLAG_PPM, feature_id]
)

status_lines <- c(
  "HILIC-HIP-POSITIVE DUPLICATE / M/Z HETEROGENEITY AUDIT v1.2.1.1",
  paste0("Completed: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  paste0("R: ", getRversion()),
  paste0("xcms: ", packageVersion("xcms")),
  paste0("Total chromatographic peaks: ", nrow(cp)),
  paste0("Unique assigned peak indices: ", n_assigned_unique),
  paste0("Grouped features in saved object: ", n_features_grouped_object),
  paste0("Exact duplicate groups: ", n_exact_dup_groups),
  paste0("Extra exact duplicate records: ", n_exact_dup_extra),
  paste0("Same-boundary candidate groups: ", n_boundary_candidate_groups),
  paste0("v1.2 high-risk features reviewed: ", length(target_ids)),
  paste0("Feature-sample combinations with raw m/z span >15 ppm: ",
         n_target_combinations_gt15),
  paste0("High-risk features with raw m/z span >15 ppm: ",
         n_target_features_gt15),
  paste0("Mass-clustering sensitivity thresholds: ",
         paste(MZ_CLUSTER_PPM, collapse = ", "), " ppm"),
  "",
  "Interpretation restrictions:",
  "- Exact duplicate signatures are audit flags; no source rows were deleted.",
  "- Same-boundary candidates are not necessarily exact duplicates.",
  "- Duplicate-collapsed results are sensitivity analyses only.",
  "- Potential excess area assumes naive summation of duplicate records; it is",
  "  not a measured bias in the final feature matrix.",
  "- m/z clusters use deterministic anchor-based ppm windows and are not",
  "  chemical identifications or proof of distinct metabolites.",
  "- No raw mzXML was read; no centWave, groupChromPeaks, alignment or gap filling",
  "  was run; no feature/sample was excluded.",
  "",
  paste0("Output directory: ", OUT_DIR),
  paste0("Compact review directory: ", file.path(OUT_DIR, "90_REVIEW_PACKAGE"))
)

writeLines(
  status_lines,
  file.path(
    OUT_DIR,
    "DUPLICATE_MZ_HETEROGENEITY_AUDIT_v1_2_1_PHASE_STATUS.txt"
  ),
  useBytes = TRUE
)
capture.output(
  sessionInfo(),
  file = file.path(OUT_DIR, "SESSION_INFO.txt")
)

log_msg(
  "v1.2.1.1 COMPLETED | exact_duplicate_groups=", n_exact_dup_groups,
  " | extra_duplicate_records=", n_exact_dup_extra,
  " | target_features=", length(target_ids),
  " | raw_feature_sample_mz_span_gt15ppm=", n_target_combinations_gt15
)

# Copy final log only after the completion line has been written.
file.copy(
  LOG_FILE,
  file.path(
    OUT_DIR, "90_REVIEW_PACKAGE", basename(LOG_FILE)
  ),
  overwrite = TRUE
)
file.copy(
  file.path(
    OUT_DIR,
    "DUPLICATE_MZ_HETEROGENEITY_AUDIT_v1_2_1_PHASE_STATUS.txt"
  ),
  file.path(
    OUT_DIR, "90_REVIEW_PACKAGE",
    "DUPLICATE_MZ_HETEROGENEITY_AUDIT_v1_2_1_PHASE_STATUS.txt"
  ),
  overwrite = TRUE
)

cat("\nHILIC-HIP-positive v1.2.1 audit completed.\n")
cat("Output directory:\n", OUT_DIR, "\n")
cat("Compact review directory:\n",
    file.path(OUT_DIR, "90_REVIEW_PACKAGE"), "\n")
cat("No mzXML peak detection, feature grouping, alignment or gap filling was run.\n")

###############################################################################
# END
###############################################################################
