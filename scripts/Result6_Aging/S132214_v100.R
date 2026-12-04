###############################################################################
# Stage 1.3.2.2.1.4
# Targeted NAD Chromatographic and Ion-Identity Validation
# Version: 1.0.0
#
# PURPOSE
#   1) Reuse the final aligned/grouped/filled XCMSnExp object from Stage 1.3.2.2.1.2.
#   2) Reuse the original unaligned XCMSnExp object to build sample-specific
#      raw-to-adjusted RT maps from matched chromatographic peak IDs.
#   3) Extract targeted MS1 EIC traces for the 54 unique NAD/pathway candidate
#      features from the 22 Figure 1 raw mzML files.
#   4) Extract 5, 10 and 20 ppm monoisotopic EICs plus a 10 ppm M+1 isotope trace.
#   5) Quantify chromatographic shape, apex mass error, isotope coelution,
#      EIC-to-XCMS area concordance and potential [M+H]+/[M+Na]+ coelution.
#
# IMPORTANT SCIENTIFIC LIMITATIONS
#   - This is targeted MS1 chromatographic review, not chemical confirmation.
#   - The Figure 1 mzML batch has no MS2 scans and no pooled QC samples.
#   - No authentic reference standards are available in this stage.
#   - EIC support, isotope coelution and adduct coelution are supportive only.
#   - No absolute concentrations, NAD+/NADH ratios, fluxes or age-group tests
#     are calculated here.
#   - No features are deleted and no missing values are imputed.
#
# COMPUTATIONAL DESIGN
#   - Does NOT call findChromPeaks(), adjustRtime(), groupChromPeaks() or
#     fillChromPeaks().
#   - Does NOT rerun XCMS peak detection, RT alignment, grouping or gap filling.
#   - Reads each mzML file once and checkpoints its targeted EIC traces.
#   - Existing sample checkpoints are reused when their input signature matches.
###############################################################################

options(stringsAsFactors = FALSE, scipen = 999)

# ================================ 1. CONFIG ==================================

PROJECT_ROOT <- "@AD8_ROOT@"
RESULT_ROOT <- file.path(
  PROJECT_ROOT,
  "Result2_AD_Global_Metabolic_Remodeling"
)

STAGE12_DIR <- file.path(
  RESULT_ROOT,
  "Stage1_3_2_2_1_2_RT_Alignment_Recovery_and_Feature_Level_NAD_QC_v1_0"
)

STAGE13_DIR <- file.path(
  RESULT_ROOT,
  "Stage1_3_2_2_1_3_Blank_Alignment_Robustness_and_NAD_Candidate_Prioritization_v1_0"
)

POSTRUN_DIR <- file.path(
  STAGE13_DIR,
  "06_POSTRUN_CORRECTION_v1_0_1"
)

RAW_OBJECT_FILE <- file.path(
  STAGE12_DIR,
  "00_INPUT_AUDIT",
  "ORIGINAL_UNALIGNED_XCMS_OBJECT.rds"
)

FINAL_OBJECT_FILE <- file.path(
  STAGE12_DIR,
  "08_CHECKPOINTS",
  "FIG1_FINAL_ALIGNED_GROUPED_FILLED_XCMS_OBJECT.rds"
)

SAMPLE_METADATA_FILE <- file.path(
  STAGE12_DIR,
  "00_INPUT_AUDIT",
  "FIG1_SAMPLE_METADATA_USED.csv"
)

FEATURE_MATRIX_FILE <- file.path(
  STAGE12_DIR,
  "03_FEATURE_TABLES",
  "FIG1_ALIGNED_FEATURE_INTENSITY_MATRIX_SAMPLE_BY_FEATURE.rds"
)

FEATURE_DEFINITIONS_FILE <- file.path(
  STAGE12_DIR,
  "03_FEATURE_TABLES",
  "FIG1_ALIGNED_FEATURE_DEFINITIONS_NATIVE.rds"
)

NAD_CANDIDATE_FILE <- file.path(
  STAGE13_DIR,
  "03_NAD_CANDIDATE_PRIORITIZATION",
  "FIG1_NAD_PATHWAY_CANDIDATES_TIERED.csv"
)

NAD_UNIQUE_FILE <- file.path(
  STAGE13_DIR,
  "03_NAD_CANDIDATE_PRIORITIZATION",
  "FIG1_NAD_UNIQUE_FEATURE_PRIORITY_SUMMARY.csv"
)

UNIQUE_ADDUCT_PAIR_FILE <- file.path(
  POSTRUN_DIR,
  "03_ADDUCT_PAIR_DEDUPLICATION",
  "FIG1_NAD_POTENTIAL_ADDUCT_COELUSION_UNIQUE_FEATURE_PAIRS.csv"
)

OUT_DIR <- file.path(
  RESULT_ROOT,
  "Stage1_3_2_2_1_4_Targeted_NAD_Chromatographic_and_Ion_Identity_Validation_v1_0"
)

# Targeted extraction settings.
EIC_PPM_LEVELS <- c(5, 10, 20)
PRIMARY_EIC_PPM <- 10
ISOTOPE_SHIFT_DA <- 1.003355
ISOTOPE_PPM <- 10

# Core EIC window padding around the sample-specific XCMS peak boundaries.
EIC_CORE_PADDING_SECONDS <- 3
FALLBACK_HALF_WINDOW_SECONDS <- 12
FALLBACK_MAX_HALF_WINDOW_SECONDS <- 20

# The two Blank files have a pronounced RT-shift upper tail.
# A wider exploratory Blank window is therefore extracted in addition to
# the core window. This is a sensitivity review, not a blank-correction step.
BLANK_BROAD_EXTRA_SECONDS <- 75

# Sample-level EIC checkpoints allow safe resumption after interruption.
RESUME_SAMPLE_CHECKPOINTS <- TRUE

# Save individual feature EIC pages into one multi-page PDF.
MAKE_EIC_PDF <- TRUE

# ============================== 2. OUTPUT SETUP ==============================

DIRS <- c(
  "00_INPUT_AUDIT",
  "01_SAMPLE_WINDOWS",
  "02_EIC_SAMPLE_CHECKPOINTS",
  "03_EIC_TRACE_DATA",
  "04_EIC_PEAK_METRICS",
  "05_ADDUCT_AND_ISOTOPE_VALIDATION",
  "06_FIGURES",
  "07_REPORT"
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
  "07_REPORT",
  "STAGE1_3_2_2_1_4_RUN_LOG.txt"
)

log_msg <- function(...) {
  line <- paste0(
    format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
    " | ",
    paste(..., collapse = "")
  )
  cat(line, "\n")
  cat(line, "\n", file = LOG_FILE, append = TRUE)
}

safe_write <- function(x, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  data.table::fwrite(
    data.table::as.data.table(x),
    file = path,
    na = ""
  )
  invisible(path)
}

read_csv_required <- function(path, label) {
  if (!file.exists(path)) {
    stop("Required input not found: ", label, " | ", path)
  }
  data.table::fread(
    path,
    data.table = FALSE,
    check.names = FALSE,
    na.strings = c("", "NA", "NaN")
  )
}

safe_num <- function(x) {
  suppressWarnings(as.numeric(as.character(x)))
}

normalise_sample_key <- function(x) {
  x <- gsub("\\\\", "/", as.character(x))
  x <- basename(x)
  x <- sub("\\.(mzML|mzXML|cdf|mzData)$", "", x, ignore.case = TRUE)
  tolower(trimws(x))
}

collapse_unique <- function(x, sep = "; ") {
  x <- as.character(x)
  x <- x[!is.na(x) & nzchar(trimws(x))]
  x <- unique(x)
  if (!length(x)) return("")
  paste(x, collapse = sep)
}

safe_file_token <- function(x) {
  x <- gsub("[^A-Za-z0-9._-]+", "_", as.character(x))
  x <- gsub("_+", "_", x)
  substr(x, 1L, 120L)
}

# ============================= 3. PACKAGE CHECK ===============================

required_packages <- c(
  "data.table",
  "xcms",
  "Biobase",
  "mzR",
  "ggplot2"
)

missing_packages <- required_packages[
  !vapply(
    required_packages,
    requireNamespace,
    logical(1),
    quietly = TRUE
  )
]

if (length(missing_packages)) {
  stop(
    "Missing required R packages: ",
    paste(missing_packages, collapse = ", "),
    "\nInstall CRAN data.table/ggplot2 and Bioconductor xcms/Biobase/mzR, ",
    "then restart R."
  )
}

if (!identical(
  as.character(utils::packageVersion("xcms")),
  "4.10.1"
)) {
  stop(
    "This script was authored for xcms 4.10.1. Installed version: ",
    as.character(utils::packageVersion("xcms")),
    ". Review API compatibility before proceeding."
  )
}

# The stage is serial by design. No BiocParallel workers are launched.
if (requireNamespace("BiocParallel", quietly = TRUE)) {
  BiocParallel::register(BiocParallel::SerialParam(), default = TRUE)
}

# ============================== 4. INPUT AUDIT ================================

input_paths <- c(
  RAW_OBJECT_FILE,
  FINAL_OBJECT_FILE,
  SAMPLE_METADATA_FILE,
  FEATURE_MATRIX_FILE,
  FEATURE_DEFINITIONS_FILE,
  NAD_CANDIDATE_FILE,
  NAD_UNIQUE_FILE,
  UNIQUE_ADDUCT_PAIR_FILE
)

input_audit <- data.frame(
  input_name = c(
    "Original unaligned XCMS object",
    "Final aligned/grouped/filled XCMS object",
    "Figure 1 sample metadata",
    "Aligned sample-by-feature intensity matrix",
    "Native aligned feature definitions with peakidx",
    "NAD/pathway MS1 candidate table",
    "Unique NAD feature priority summary",
    "Deduplicated potential adduct pairs"
  ),
  path = input_paths,
  exists = file.exists(input_paths),
  size_MB = ifelse(
    file.exists(input_paths),
    round(file.info(input_paths)$size / 1024^2, 3),
    NA_real_
  ),
  stringsAsFactors = FALSE
)

safe_write(
  input_audit,
  file.path(OUT_DIR, "00_INPUT_AUDIT", "FIG1_STAGE14_INPUT_AUDIT.csv")
)

if (any(!file.exists(input_paths))) {
  stop(
    "One or more required inputs are missing. See ",
    file.path(OUT_DIR, "00_INPUT_AUDIT", "FIG1_STAGE14_INPUT_AUDIT.csv")
  )
}

log_msg("Stage started: Stage 1.3.2.2.1.4 | version=1.0.0")
log_msg("R version: ", R.version.string)
log_msg("xcms version: ", as.character(utils::packageVersion("xcms")))
log_msg("mzR version: ", as.character(utils::packageVersion("mzR")))
log_msg("Raw object: ", RAW_OBJECT_FILE)
log_msg("Final object: ", FINAL_OBJECT_FILE)

# =============================== 5. LOAD DATA =================================

meta <- read_csv_required(
  SAMPLE_METADATA_FILE,
  "Figure 1 sample metadata"
)

meta_required <- c(
  "file_path", "file_name", "sample_id",
  "sample_type", "group", "experiment_id"
)
meta_missing <- setdiff(meta_required, names(meta))
if (length(meta_missing)) {
  stop(
    "Sample metadata missing columns: ",
    paste(meta_missing, collapse = ", ")
  )
}

meta <- meta[
  as.character(meta$experiment_id) == "FIG1_STEADY_STATE_NAD_METABOLOME",
  ,
  drop = FALSE
]

if (nrow(meta) != 22L) {
  stop("Expected 22 Figure 1 samples; found ", nrow(meta), ".")
}

x_raw <- readRDS(RAW_OBJECT_FILE)
x_final <- readRDS(FINAL_OBJECT_FILE)

if (!methods::is(x_raw, "XCMSnExp")) {
  stop("Original unaligned input is not an XCMSnExp object.")
}
if (!methods::is(x_final, "XCMSnExp")) {
  stop("Final input is not an XCMSnExp object.")
}
if (!xcms::hasChromPeaks(x_raw) || !xcms::hasChromPeaks(x_final)) {
  stop("One of the XCMS objects does not contain chromatographic peaks.")
}
if (!xcms::hasAdjustedRtime(x_final)) {
  stop("Final XCMS object has no adjusted retention times.")
}
if (!xcms::hasFilledChromPeaks(x_final)) {
  stop("Final XCMS object does not contain gap-filled peaks.")
}

pd_final <- tryCatch(
  Biobase::pData(x_final),
  error = function(e) NULL
)
pd_raw <- tryCatch(
  Biobase::pData(x_raw),
  error = function(e) NULL
)

if (is.null(pd_final) || is.null(pd_raw)) {
  stop("Could not recover sample names from XCMS phenoData.")
}

obj_names <- rownames(pd_final)
raw_obj_names <- rownames(pd_raw)

if (length(obj_names) != 22L || length(raw_obj_names) != 22L) {
  stop("XCMS object sample count does not equal 22.")
}

obj_keys <- normalise_sample_key(obj_names)
meta_keys_file <- normalise_sample_key(meta$file_name)
meta_keys_id <- normalise_sample_key(meta$sample_id)

meta_idx <- match(obj_keys, meta_keys_file)
if (anyNA(meta_idx)) {
  meta_idx <- match(obj_keys, meta_keys_id)
}
if (anyNA(meta_idx) || anyDuplicated(meta_idx)) {
  stop("Could not uniquely map metadata rows to final XCMS sample order.")
}

meta <- meta[meta_idx, , drop = FALSE]

if (!identical(normalise_sample_key(meta$file_name), obj_keys) &&
    !identical(normalise_sample_key(meta$sample_id), obj_keys)) {
  stop("Metadata sample order does not match final XCMS object order.")
}

raw_keys <- normalise_sample_key(raw_obj_names)
if (!identical(raw_keys, obj_keys)) {
  stop("Original and final XCMS objects do not have identical sample order.")
}

meta$sample_type <- as.character(meta$sample_type)
meta$group <- as.character(meta$group)
meta$sample_id <- as.character(meta$sample_id)
meta$file_path <- as.character(meta$file_path)

blank_idx <- which(tolower(meta$sample_type) == "blank" |
                     tolower(meta$group) == "blank")
bio_idx <- setdiff(seq_len(nrow(meta)), blank_idx)

if (length(blank_idx) != 2L || length(bio_idx) != 20L) {
  stop(
    "Expected 20 biological samples and 2 blanks; found biological=",
    length(bio_idx), ", blanks=", length(blank_idx), "."
  )
}

missing_raw <- meta$file_path[!file.exists(meta$file_path)]
if (length(missing_raw)) {
  stop(
    "Raw mzML files are missing. First missing paths:\n",
    paste(head(missing_raw, 10), collapse = "\n")
  )
}

log_msg(
  "Sample mapping passed | biological=", length(bio_idx),
  " | blanks=", length(blank_idx),
  " | all raw mzML files found."
)

# ======================== 6. CANDIDATE TARGET TABLE ===========================

nad <- read_csv_required(
  NAD_CANDIDATE_FILE,
  "NAD/pathway MS1 candidate table"
)
unique_features <- read_csv_required(
  NAD_UNIQUE_FILE,
  "Unique feature priority summary"
)
adduct_pairs <- read_csv_required(
  UNIQUE_ADDUCT_PAIR_FILE,
  "Deduplicated potential adduct pairs"
)

nad_required <- c(
  "feature_id", "compound", "formula", "adduct",
  "target_mz", "observed_mz", "ppm_error",
  "prioritization_tier"
)
miss_nad <- setdiff(nad_required, names(nad))
if (length(miss_nad)) {
  stop(
    "NAD candidate table missing columns: ",
    paste(miss_nad, collapse = ", ")
  )
}

nad$feature_id <- as.character(nad$feature_id)
nad$target_mz <- safe_num(nad$target_mz)
nad$observed_mz <- safe_num(nad$observed_mz)
nad$ppm_error <- safe_num(nad$ppm_error)

# One extraction target per XCMS feature. Alternative compound/isomer
# annotations are retained as a semicolon-separated annotation list.
target_rows <- lapply(
  split(nad, nad$feature_id),
  function(d) {
    target_values <- unique(
      round(d$target_mz[is.finite(d$target_mz)], 6)
    )
    if (length(target_values) != 1L) {
      stop(
        "Feature has more than one theoretical target m/z: ",
        as.character(d$feature_id[1])
      )
    }

    data.frame(
      feature_id = as.character(d$feature_id[1]),
      compound_candidates = collapse_unique(d$compound),
      formula_candidates = collapse_unique(d$formula),
      pathway_candidates = collapse_unique(d$pathway),
      adducts = collapse_unique(d$adduct),
      target_mz = target_values[1],
      observed_mz_median = stats::median(d$observed_mz, na.rm = TRUE),
      best_abs_ppm_error = min(abs(d$ppm_error), na.rm = TRUE),
      n_annotation_rows = nrow(d),
      n_compound_annotations = length(unique(d$compound)),
      stringsAsFactors = FALSE
    )
  }
)

targets <- do.call(rbind, target_rows)
rownames(targets) <- NULL

if (nrow(targets) != 54L) {
  stop(
    "Expected 54 unique candidate features from the frozen Stage 1.3.2.2.1.3 table; found ",
    nrow(targets), "."
  )
}

priority_cols <- intersect(
  c(
    "feature_id", "compound_candidates", "best_abs_ppm_error",
    "prioritization_tier", "n_biological_detected",
    "biological_detection_fraction", "n_blank_detected",
    "blank_to_biological_median_ratio"
  ),
  names(unique_features)
)

priority <- unique_features[, priority_cols, drop = FALSE]
targets <- merge(
  targets,
  priority,
  by = "feature_id",
  all.x = TRUE,
  sort = FALSE,
  suffixes = c("", "_priority")
)

# Read the native feature-definition object exported by Stage 1.3.2.2.1.2.
# It preserves the generated FT IDs and the list-valued peakidx column.
fd_native <- readRDS(FEATURE_DEFINITIONS_FILE)
fd <- as.data.frame(fd_native)
if (!"feature_id" %in% names(fd)) {
  fd$feature_id <- rownames(fd)
}
if (is.null(fd$feature_id) || anyNA(fd$feature_id)) {
  stop("Could not recover feature IDs from featureDefinitions().")
}
fd$feature_id <- as.character(fd$feature_id)

if (!"peakidx" %in% names(fd) || !is.list(fd$peakidx)) {
  stop("featureDefinitions() does not expose the expected peakidx list column.")
}
if (!all(c("mzmed", "rtmed", "rtmin", "rtmax") %in% names(fd))) {
  stop("featureDefinitions() lacks mzmed/rtmed/rtmin/rtmax.")
}

fd <- fd[
  match(targets$feature_id, fd$feature_id),
  ,
  drop = FALSE
]

if (anyNA(fd$feature_id)) {
  missing_ids <- targets$feature_id[is.na(fd$feature_id)]
  stop(
    "Candidate features missing from final XCMS featureDefinitions: ",
    paste(missing_ids, collapse = ", ")
  )
}

targets$mzmed_xcms <- safe_num(fd$mzmed)
targets$rtmed_aligned_seconds <- safe_num(fd$rtmed)
targets$rtmin_aligned_seconds <- safe_num(fd$rtmin)
targets$rtmax_aligned_seconds <- safe_num(fd$rtmax)

if (any(!is.finite(targets$target_mz)) ||
    any(!is.finite(targets$rtmed_aligned_seconds))) {
  stop("Candidate target m/z or aligned RT contains non-finite values.")
}

# The XCMS feature RT and the candidate match RT should refer to the same
# aligned feature. Differences are exported for audit, not silently ignored.
targets$candidate_vs_xcms_rt_difference_seconds <-
  safe_num(vapply(
    targets$feature_id,
    function(id) {
      z <- nad$observed_rt_seconds[nad$feature_id == id]
      if (!length(z)) return(NA_real_)
      stats::median(z, na.rm = TRUE)
    },
    numeric(1)
  )) - targets$rtmed_aligned_seconds

safe_write(
  targets,
  file.path(OUT_DIR, "00_INPUT_AUDIT", "FIG1_TARGETED_NAD_FEATURES_FOR_EIC.csv")
)

# ========================== 7. XCMS PEAK TABLES ===============================

cp_raw_by_sample <- xcms::chromPeaks(
  x_raw,
  bySample = TRUE,
  isFilledColumn = TRUE
)
cp_final_by_sample <- xcms::chromPeaks(
  x_final,
  bySample = TRUE,
  isFilledColumn = TRUE
)
cp_final_global <- as.data.frame(
  xcms::chromPeaks(x_final, isFilledColumn = TRUE)
)

if (length(cp_raw_by_sample) != 22L ||
    length(cp_final_by_sample) != 22L) {
  stop("Could not retrieve per-sample chromatographic peak tables.")
}

# Build a monotonic interpolation map from adjusted RT to original raw RT,
# and its inverse, using the same non-filled chromatographic peak IDs.
build_rt_map <- function(raw_peaks, aligned_peaks, sample_id) {
  raw_df <- as.data.frame(raw_peaks)
  aligned_df <- as.data.frame(aligned_peaks)

  if (is.null(rownames(raw_df)) || is.null(rownames(aligned_df))) {
    stop("Peak rownames unavailable for RT mapping in sample ", sample_id)
  }

  if ("is_filled" %in% names(raw_df)) {
    raw_df <- raw_df[
      is.na(raw_df$is_filled) | !as.logical(raw_df$is_filled),
      ,
      drop = FALSE
    ]
  }
  if ("is_filled" %in% names(aligned_df)) {
    aligned_df <- aligned_df[
      is.na(aligned_df$is_filled) | !as.logical(aligned_df$is_filled),
      ,
      drop = FALSE
    ]
  }

  common <- intersect(rownames(raw_df), rownames(aligned_df))
  if (length(common) < 100L) {
    stop(
      "Too few matched non-filled peak IDs for RT mapping in ",
      sample_id, ": ", length(common)
    )
  }

  raw_rt <- safe_num(raw_df[common, "rt"])
  aligned_rt <- safe_num(aligned_df[common, "rt"])

  keep <- is.finite(raw_rt) & is.finite(aligned_rt)
  map_df <- data.frame(
    raw_rt = raw_rt[keep],
    aligned_rt = aligned_rt[keep]
  )

  # Aggregate duplicate RT coordinates before interpolation.
  map_a2r <- stats::aggregate(
    raw_rt ~ aligned_rt,
    data = map_df,
    FUN = stats::median
  )
  map_a2r <- map_a2r[order(map_a2r$aligned_rt), , drop = FALSE]

  map_r2a <- stats::aggregate(
    aligned_rt ~ raw_rt,
    data = map_df,
    FUN = stats::median
  )
  map_r2a <- map_r2a[order(map_r2a$raw_rt), , drop = FALSE]

  if (nrow(map_a2r) < 50L || nrow(map_r2a) < 50L) {
    stop("RT interpolation map has insufficient unique coordinates for ", sample_id)
  }

  list(
    aligned_to_raw_x = map_a2r$aligned_rt,
    aligned_to_raw_y = map_a2r$raw_rt,
    raw_to_aligned_x = map_r2a$raw_rt,
    raw_to_aligned_y = map_r2a$aligned_rt,
    n_matched_peaks = length(common)
  )
}

interp_map <- function(x, y, xout) {
  xout <- as.numeric(xout)
  if (!length(xout)) return(numeric(0))
  stats::approx(
    x = x,
    y = y,
    xout = xout,
    rule = 2,
    ties = "ordered"
  )$y
}

rt_maps <- vector("list", 22L)
names(rt_maps) <- meta$sample_id

for (s in seq_len(22L)) {
  rt_maps[[s]] <- build_rt_map(
    cp_raw_by_sample[[s]],
    cp_final_by_sample[[s]],
    meta$sample_id[s]
  )
}

rt_map_audit <- data.frame(
  sample_id = meta$sample_id,
  sample_type = meta$sample_type,
  group = meta$group,
  n_matched_nonfilled_peaks = vapply(
    rt_maps,
    function(z) z$n_matched_peaks,
    integer(1)
  ),
  stringsAsFactors = FALSE
)

safe_write(
  rt_map_audit,
  file.path(OUT_DIR, "00_INPUT_AUDIT", "FIG1_RAW_ALIGNED_RT_MAP_AUDIT.csv")
)

# ======================= 8. SAMPLE-SPECIFIC RT WINDOWS ========================

make_sample_windows <- function(sample_index) {
  sample_id <- meta$sample_id[sample_index]
  sample_type <- meta$sample_type[sample_index]
  cp_sample <- as.data.frame(cp_final_by_sample[[sample_index]])
  cp_ids <- rownames(cp_sample)

  out <- vector("list", nrow(targets))

  for (j in seq_len(nrow(targets))) {
    feature_id <- targets$feature_id[j]
    fd_row <- fd[match(feature_id, fd$feature_id), , drop = FALSE]

    pidx <- tryCatch(
      as.character(unlist(fd_row$peakidx[[1]], use.names = FALSE)),
      error = function(e) character(0)
    )
    pidx <- pidx[!is.na(pidx) & nzchar(pidx)]

    # Prefer the global chromPeaks table because featureDefinitions$peakidx
    # indexes the global peak table. Filter by the XCMS sample index.
    matched_peaks <- data.frame()
    if (length(pidx) && nrow(cp_final_global) &&
        !is.null(rownames(cp_final_global))) {
      global_ids <- rownames(cp_final_global)
      hit_global <- match(pidx, global_ids)
      hit_global <- hit_global[!is.na(hit_global)]

      # If rownames are absent/nonstandard but peakidx is integer indexing,
      # use the numeric row positions only when they are all in range.
      if (!length(hit_global) &&
          all(grepl("^[0-9]+$", pidx))) {
        numeric_idx <- suppressWarnings(as.integer(pidx))
        if (all(is.finite(numeric_idx)) &&
            all(numeric_idx >= 1L & numeric_idx <= nrow(cp_final_global))) {
          hit_global <- numeric_idx
        }
      }

      if (length(hit_global)) {
        candidate_peaks <- cp_final_global[unique(hit_global), , drop = FALSE]
        if ("sample" %in% names(candidate_peaks)) {
          sample_col <- suppressWarnings(as.integer(candidate_peaks$sample))
          candidate_peaks <- candidate_peaks[
            sample_col == sample_index,
            ,
            drop = FALSE
          ]
          matched_peaks <- candidate_peaks
        }
      }
    }

    # Fallback to per-sample peak table if global sample indexing is absent.
    if (!nrow(matched_peaks)) {
      hit_ids <- intersect(pidx, cp_ids)
      if (length(hit_ids)) {
        matched_peaks <- cp_sample[
          match(hit_ids, cp_ids),
          ,
          drop = FALSE
        ]
      }
    }

    rtmed <- targets$rtmed_aligned_seconds[j]
    rtmin <- targets$rtmin_aligned_seconds[j]
    rtmax <- targets$rtmax_aligned_seconds[j]

    if (nrow(matched_peaks) > 0L &&
        all(c("rt", "rtmin", "rtmax") %in% names(matched_peaks))) {
      # If a feature contains multiple peaks in one sample, use the peak
      # closest to the aligned feature median RT. Keep the count in the audit.
      peak_rt <- safe_num(matched_peaks$rt)
      pick <- which.min(abs(peak_rt - rtmed))
      selected <- matched_peaks[pick, , drop = FALSE]

      aligned_bounds <- c(
        safe_num(selected$rtmin[1]),
        safe_num(selected$rtmax[1])
      )
      aligned_bounds <- aligned_bounds[is.finite(aligned_bounds)]

      if (length(aligned_bounds) == 2L) {
        raw_bounds <- interp_map(
          rt_maps[[sample_index]]$aligned_to_raw_x,
          rt_maps[[sample_index]]$aligned_to_raw_y,
          aligned_bounds
        )
        core_lo <- min(raw_bounds, na.rm = TRUE) - EIC_CORE_PADDING_SECONDS
        core_hi <- max(raw_bounds, na.rm = TRUE) + EIC_CORE_PADDING_SECONDS
        window_source <- if (
          "is_filled" %in% names(selected) &&
          isTRUE(as.logical(selected$is_filled[1]))
        ) {
          "SAMPLE_SPECIFIC_GAP_FILLED_PEAK"
        } else {
          "SAMPLE_SPECIFIC_DETECTED_PEAK"
        }
      } else {
        expected_raw <- interp_map(
          rt_maps[[sample_index]]$aligned_to_raw_x,
          rt_maps[[sample_index]]$aligned_to_raw_y,
          rtmed
        )
        half <- min(
          max(FALLBACK_HALF_WINDOW_SECONDS, (rtmax - rtmin) / 2),
          FALLBACK_MAX_HALF_WINDOW_SECONDS
        )
        core_lo <- expected_raw - half
        core_hi <- expected_raw + half
        window_source <- "FEATURE_LEVEL_FALLBACK_BAD_PEAK_BOUNDARIES"
      }

      n_sample_peaks <- nrow(matched_peaks)
    } else {
      expected_raw <- interp_map(
        rt_maps[[sample_index]]$aligned_to_raw_x,
        rt_maps[[sample_index]]$aligned_to_raw_y,
        rtmed
      )
      half <- min(
        max(FALLBACK_HALF_WINDOW_SECONDS, (rtmax - rtmin) / 2),
        FALLBACK_MAX_HALF_WINDOW_SECONDS
      )
      core_lo <- expected_raw - half
      core_hi <- expected_raw + half
      window_source <- "FEATURE_LEVEL_FALLBACK_NO_SAMPLE_PEAK"
      n_sample_peaks <- 0L
    }

    expected_raw <- interp_map(
      rt_maps[[sample_index]]$aligned_to_raw_x,
      rt_maps[[sample_index]]$aligned_to_raw_y,
      rtmed
    )

    is_blank <- tolower(sample_type) == "blank"
    if (is_blank) {
      broad_lo <- expected_raw - BLANK_BROAD_EXTRA_SECONDS
      broad_hi <- expected_raw + BLANK_BROAD_EXTRA_SECONDS
      extract_lo <- min(core_lo, broad_lo)
      extract_hi <- max(core_hi, broad_hi)
    } else {
      broad_lo <- NA_real_
      broad_hi <- NA_real_
      extract_lo <- core_lo
      extract_hi <- core_hi
    }

    out[[j]] <- data.frame(
      sample_id = sample_id,
      sample_type = sample_type,
      group = meta$group[sample_index],
      feature_id = feature_id,
      compound_candidates = targets$compound_candidates[j],
      target_mz = targets$target_mz[j],
      rt_expected_aligned_seconds = rtmed,
      rt_expected_raw_seconds = expected_raw,
      core_rtmin_raw_seconds = core_lo,
      core_rtmax_raw_seconds = core_hi,
      broad_rtmin_raw_seconds = broad_lo,
      broad_rtmax_raw_seconds = broad_hi,
      extract_rtmin_raw_seconds = extract_lo,
      extract_rtmax_raw_seconds = extract_hi,
      n_feature_peaks_in_sample = n_sample_peaks,
      window_source = window_source,
      stringsAsFactors = FALSE
    )
  }

  do.call(rbind, out)
}

sample_windows <- do.call(
  rbind,
  lapply(seq_len(22L), make_sample_windows)
)

safe_write(
  sample_windows,
  file.path(OUT_DIR, "01_SAMPLE_WINDOWS", "FIG1_TARGET_EIC_WINDOWS_BY_SAMPLE.csv")
)

# =========================== 9. EIC EXTRACTION ================================

sum_mz_window <- function(mz, intensity, center_mz, ppm) {
  if (!length(mz) || !is.finite(center_mz)) {
    return(c(sum_intensity = 0, n_ions = 0, max_ion = 0, weighted_mz = NA_real_))
  }

  lo <- center_mz * (1 - ppm * 1e-6)
  hi <- center_mz * (1 + ppm * 1e-6)

  i1 <- findInterval(lo, mz, left.open = TRUE) + 1L
  i2 <- findInterval(hi, mz)

  if (i1 > i2 || i1 > length(mz) || i2 < 1L) {
    return(c(sum_intensity = 0, n_ions = 0, max_ion = 0, weighted_mz = NA_real_))
  }

  idx <- seq.int(max(1L, i1), min(length(mz), i2))
  if (!length(idx)) {
    return(c(sum_intensity = 0, n_ions = 0, max_ion = 0, weighted_mz = NA_real_))
  }

  ints <- intensity[idx]
  masses <- mz[idx]
  total <- sum(ints, na.rm = TRUE)

  c(
    sum_intensity = total,
    n_ions = length(idx),
    max_ion = if (length(ints)) max(ints, na.rm = TRUE) else 0,
    weighted_mz = if (is.finite(total) && total > 0) {
      sum(masses * ints, na.rm = TRUE) / total
    } else {
      NA_real_
    }
  )
}

GLOBAL_INPUT_SIGNATURE <- paste(
  unname(tools::md5sum(c(NAD_CANDIDATE_FILE, FINAL_OBJECT_FILE))),
  collapse = "|"
)

sample_signature <- function(sample_index) {
  raw_path <- meta$file_path[sample_index]
  raw_info <- file.info(raw_path)

  paste(
    GLOBAL_INPUT_SIGNATURE,
    meta$sample_id[sample_index],
    normalizePath(raw_path, winslash = "/", mustWork = TRUE),
    raw_info$size,
    as.numeric(raw_info$mtime),
    nrow(targets),
    paste(EIC_PPM_LEVELS, collapse = ","),
    PRIMARY_EIC_PPM,
    BLANK_BROAD_EXTRA_SECONDS,
    as.character(utils::packageVersion("xcms")),
    sep = "|"
  )
}

extract_one_sample <- function(sample_index) {
  sample_id <- meta$sample_id[sample_index]
  sample_type <- meta$sample_type[sample_index]
  raw_path <- meta$file_path[sample_index]

  checkpoint_file <- file.path(
    OUT_DIR,
    "02_EIC_SAMPLE_CHECKPOINTS",
    paste0(safe_file_token(sample_id), "_TARGETED_EIC.rds")
  )

  signature <- sample_signature(sample_index)

  if (RESUME_SAMPLE_CHECKPOINTS && file.exists(checkpoint_file)) {
    old <- tryCatch(readRDS(checkpoint_file), error = function(e) NULL)
    if (!is.null(old) && identical(old$signature, signature) &&
        is.data.frame(old$trace)) {
      log_msg("Sample EIC checkpoint reused | sample=", sample_id,
              " | rows=", nrow(old$trace))
      return(old$trace)
    }
  }

  log_msg("Targeted EIC extraction started | sample=", sample_id,
          " | raw=", basename(raw_path))

  windows <- sample_windows[
    sample_windows$sample_id == sample_id,
    ,
    drop = FALSE
  ]

  ms <- mzR::openMSfile(raw_path)
  on.exit(try(close(ms), silent = TRUE), add = TRUE)

  hdr <- mzR::header(ms)
  if (!all(c("msLevel", "retentionTime") %in% names(hdr))) {
    stop("mzR header lacks msLevel/retentionTime for ", sample_id)
  }

  scan_rt <- safe_num(hdr$retentionTime)
  ms_level <- safe_num(hdr$msLevel)

  if (!any(is.finite(scan_rt) & ms_level == 1)) {
    stop("No MS1 scans found in ", sample_id)
  }

  # Verify retention time units are seconds for this study's mzML files.
  max_rt <- max(scan_rt[is.finite(scan_rt) & ms_level == 1], na.rm = TRUE)
  if (max_rt < 100) {
    stop(
      "MS1 retentionTime maximum is <100 for ", sample_id,
      "; expected seconds based on the audited source headers. ",
      "Do not proceed until RT units are resolved."
    )
  }

  scan_indices <- which(
    is.finite(scan_rt) &
      ms_level == 1 &
      scan_rt >= min(windows$extract_rtmin_raw_seconds, na.rm = TRUE) &
      scan_rt <= max(windows$extract_rtmax_raw_seconds, na.rm = TRUE)
  )

  trace_rows <- vector("list", max(1L, length(scan_indices) * 2L))
  row_counter <- 0L

  for (scan in scan_indices) {
    rt_now <- scan_rt[scan]

    active <- which(
      rt_now >= windows$extract_rtmin_raw_seconds &
        rt_now <= windows$extract_rtmax_raw_seconds
    )
    if (!length(active)) next

    spec <- mzR::peaks(ms, scan)
    if (is.null(spec) || !is.matrix(spec) || nrow(spec) == 0L ||
        ncol(spec) < 2L) {
      mz_vec <- numeric(0)
      int_vec <- numeric(0)
    } else {
      mz_vec <- safe_num(spec[, 1])
      int_vec <- safe_num(spec[, 2])
      keep <- is.finite(mz_vec) & is.finite(int_vec) & int_vec >= 0
      mz_vec <- mz_vec[keep]
      int_vec <- int_vec[keep]

      if (length(mz_vec)) {
        ord <- order(mz_vec)
        mz_vec <- mz_vec[ord]
        int_vec <- int_vec[ord]
      }
    }

    for (k in active) {
      target_mz <- windows$target_mz[k]

      vals <- lapply(
        EIC_PPM_LEVELS,
        function(ppm) sum_mz_window(
          mz_vec, int_vec, target_mz, ppm
        )
      )
      names(vals) <- paste0("ppm", EIC_PPM_LEVELS)

      isotope <- sum_mz_window(
        mz_vec,
        int_vec,
        target_mz + ISOTOPE_SHIFT_DA,
        ISOTOPE_PPM
      )

      v5 <- vals[["ppm5"]]
      v10 <- vals[["ppm10"]]
      v20 <- vals[["ppm20"]]

      aligned_est <- interp_map(
        rt_maps[[sample_index]]$raw_to_aligned_x,
        rt_maps[[sample_index]]$raw_to_aligned_y,
        rt_now
      )

      in_core <- rt_now >= windows$core_rtmin_raw_seconds[k] &&
        rt_now <= windows$core_rtmax_raw_seconds[k]

      in_broad <- if (tolower(sample_type) == "blank") {
        rt_now >= windows$broad_rtmin_raw_seconds[k] &&
          rt_now <= windows$broad_rtmax_raw_seconds[k]
      } else {
        NA
      }

      row_counter <- row_counter + 1L
      trace_rows[[row_counter]] <- data.frame(
        sample_id = sample_id,
        sample_type = sample_type,
        group = meta$group[sample_index],
        feature_id = windows$feature_id[k],
        compound_candidates = windows$compound_candidates[k],
        target_mz = target_mz,
        isotope_m1_target_mz = target_mz + ISOTOPE_SHIFT_DA,
        scan_index = scan,
        rt_raw_seconds = rt_now,
        rt_aligned_est_seconds = aligned_est,
        rt_expected_aligned_seconds = windows$rt_expected_aligned_seconds[k],
        rt_offset_from_expected_aligned_seconds =
          aligned_est - windows$rt_expected_aligned_seconds[k],
        intensity_5ppm = unname(v5["sum_intensity"]),
        intensity_10ppm = unname(v10["sum_intensity"]),
        intensity_20ppm = unname(v20["sum_intensity"]),
        n_ions_10ppm = unname(v10["n_ions"]),
        max_ion_intensity_10ppm = unname(v10["max_ion"]),
        weighted_mz_10ppm = unname(v10["weighted_mz"]),
        isotope_m1_intensity_10ppm = unname(isotope["sum_intensity"]),
        isotope_m1_n_ions_10ppm = unname(isotope["n_ions"]),
        in_core_window = in_core,
        in_blank_broad_window = in_broad,
        stringsAsFactors = FALSE
      )
    }

    if (scan %% 250L == 0L) {
      log_msg("Sample scan progress | sample=", sample_id,
              " | scan=", scan, "/", nrow(hdr),
              " | targeted rows=", row_counter)
    }
  }

  trace <- if (row_counter > 0L) {
    do.call(rbind, trace_rows[seq_len(row_counter)])
  } else {
    data.frame()
  }

  payload <- list(
    signature = signature,
    sample_id = sample_id,
    sample_type = sample_type,
    raw_file = raw_path,
    extracted_at = as.character(Sys.time()),
    n_ms1_scans_in_target_windows = length(scan_indices),
    trace = trace
  )

  saveRDS(payload, checkpoint_file, compress = "gzip")

  log_msg(
    "Targeted EIC extraction completed | sample=", sample_id,
    " | scans=", length(scan_indices),
    " | rows=", nrow(trace),
    " | checkpoint=", basename(checkpoint_file)
  )

  trace
}

trace_list <- vector("list", 22L)

for (s in seq_len(22L)) {
  trace_list[[s]] <- extract_one_sample(s)
}

trace_keep <- vapply(
  trace_list,
  function(z) is.data.frame(z) && nrow(z) > 0L,
  logical(1)
)
eic_trace <- do.call(
  rbind,
  trace_list[trace_keep]
)

if (is.null(eic_trace) || !nrow(eic_trace)) {
  stop("No targeted EIC trace rows were generated.")
}

safe_write(
  eic_trace,
  file.path(OUT_DIR, "03_EIC_TRACE_DATA", "FIG1_NAD_PATHWAY_EIC_TRACES_LONG.csv")
)
saveRDS(
  eic_trace,
  file.path(OUT_DIR, "03_EIC_TRACE_DATA", "FIG1_NAD_PATHWAY_EIC_TRACES_LONG.rds"),
  compress = "gzip"
)

# ============================ 10. EIC PEAK METRICS ============================

calc_one_eic_metrics <- function(d, intensity_col, ppm, window_type) {
  d <- d[order(d$rt_raw_seconds), , drop = FALSE]
  y <- safe_num(d[[intensity_col]])
  rt <- safe_num(d$rt_raw_seconds)

  keep <- is.finite(y) & is.finite(rt)
  d <- d[keep, , drop = FALSE]
  y <- y[keep]
  rt <- rt[keep]

  if (!length(y)) {
    return(data.frame(
      n_scans = 0L,
      eic_max_intensity = NA_real_,
      eic_auc_baseline_corrected = NA_real_,
      eic_apex_raw_rt_seconds = NA_real_,
      eic_apex_aligned_rt_seconds = NA_real_,
      eic_apex_offset_from_expected_seconds = NA_real_,
      eic_baseline = NA_real_,
      eic_noise_mad = NA_real_,
      eic_snr_robust = NA_real_,
      eic_fwhm_seconds = NA_real_,
      eic_scans_above_halfmax = 0L,
      eic_weighted_mz_at_apex = NA_real_,
      eic_mass_error_at_apex_ppm = NA_real_,
      isotope_m1_intensity_at_mono_apex = NA_real_,
      isotope_m1_apex_aligned_rt_seconds = NA_real_,
      isotope_m1_apex_offset_seconds = NA_real_,
      isotope_to_mono_ratio_at_apex = NA_real_,
      eic_signal_present = FALSE,
      eic_shape_screen = "NO_TRACE_SCANS",
      stringsAsFactors = FALSE
    ))
  }

  apex_i <- which.max(y)
  max_y <- y[apex_i]
  baseline <- as.numeric(stats::quantile(
    y,
    probs = 0.20,
    na.rm = TRUE,
    names = FALSE,
    type = 7
  ))
  height <- max(0, max_y - baseline)
  noise <- suppressWarnings(stats::mad(y, center = baseline, constant = 1.4826, na.rm = TRUE))

  snr <- if (is.finite(noise) && noise > 0) {
    height / noise
  } else {
    NA_real_
  }

  corrected <- pmax(y - baseline, 0)
  auc <- if (length(rt) >= 2L) {
    sum(
      (corrected[-1L] + corrected[-length(corrected)]) / 2 *
        diff(rt),
      na.rm = TRUE
    )
  } else {
    NA_real_
  }

  half_height <- baseline + height / 2
  half_idx <- if (height > 0) which(y >= half_height) else integer(0)

  if (length(half_idx)) {
    left <- apex_i
    right <- apex_i
    while (left > 1L && y[left - 1L] >= half_height) {
      left <- left - 1L
    }
    while (right < length(y) && y[right + 1L] >= half_height) {
      right <- right + 1L
    }
    fwhm <- if (right > left) rt[right] - rt[left] else 0
    n_half <- right - left + 1L
  } else {
    fwhm <- NA_real_
    n_half <- 0L
  }

  apex_row <- d[apex_i, , drop = FALSE]
  weighted_mz <- safe_num(apex_row$weighted_mz_10ppm[1])
  target_mz <- safe_num(apex_row$target_mz[1])
  mass_error <- if (is.finite(weighted_mz) && is.finite(target_mz)) {
    (weighted_mz - target_mz) / target_mz * 1e6
  } else {
    NA_real_
  }

  isotope_at_apex <- safe_num(
    apex_row$isotope_m1_intensity_10ppm[1]
  )
  mono_at_apex <- safe_num(
    apex_row$intensity_10ppm[1]
  )
  isotope_ratio <- if (
    is.finite(isotope_at_apex) &&
      is.finite(mono_at_apex) &&
      mono_at_apex > 0
  ) {
    isotope_at_apex / mono_at_apex
  } else {
    NA_real_
  }

  isotope_trace <- safe_num(d$isotope_m1_intensity_10ppm)
  isotope_apex_rt <- NA_real_
  isotope_apex_aligned <- NA_real_
  isotope_offset <- NA_real_

  if (length(isotope_trace) && any(is.finite(isotope_trace))) {
    iso_i <- which.max(replace(isotope_trace, !is.finite(isotope_trace), -Inf))
    if (is.finite(isotope_trace[iso_i]) && isotope_trace[iso_i] > 0) {
      isotope_apex_rt <- rt[iso_i]
      isotope_apex_aligned <- safe_num(
        d$rt_aligned_est_seconds[iso_i]
      )
      isotope_offset <- isotope_apex_aligned -
        safe_num(d$rt_expected_aligned_seconds[iso_i])
    }
  }

  signal_present <- is.finite(max_y) && max_y > 0

  shape_screen <- if (!signal_present) {
    "NO_MZ_SIGNAL_IN_WINDOW"
  } else if (is.finite(snr) && snr >= 10 && n_half >= 3L) {
    "STRONG_SCREENING_SHAPE"
  } else if (is.finite(snr) && snr >= 3 && n_half >= 2L) {
    "MODERATE_SCREENING_SHAPE"
  } else if (n_half >= 2L) {
    "SIGNAL_PRESENT_NOISE_ESTIMATE_UNRESOLVED"
  } else {
    "WEAK_OR_UNRESOLVED_CHROMATOGRAPHIC_SHAPE"
  }

  data.frame(
    n_scans = length(y),
    eic_max_intensity = max_y,
    eic_auc_baseline_corrected = auc,
    eic_apex_raw_rt_seconds = rt[apex_i],
    eic_apex_aligned_rt_seconds =
      safe_num(d$rt_aligned_est_seconds[apex_i]),
    eic_apex_offset_from_expected_seconds =
      safe_num(d$rt_offset_from_expected_aligned_seconds[apex_i]),
    eic_baseline = baseline,
    eic_noise_mad = noise,
    eic_snr_robust = snr,
    eic_fwhm_seconds = fwhm,
    eic_scans_above_halfmax = n_half,
    eic_weighted_mz_at_apex = weighted_mz,
    eic_mass_error_at_apex_ppm = mass_error,
    isotope_m1_intensity_at_mono_apex = isotope_at_apex,
    isotope_m1_apex_aligned_rt_seconds = isotope_apex_aligned,
    isotope_m1_apex_offset_seconds = isotope_offset,
    isotope_to_mono_ratio_at_apex = isotope_ratio,
    eic_signal_present = signal_present,
    eic_shape_screen = shape_screen,
    stringsAsFactors = FALSE
  )
}

metric_rows <- list()
metric_counter <- 0L

trace_groups <- split(
  eic_trace,
  interaction(
    eic_trace$sample_id,
    eic_trace$feature_id,
    drop = TRUE,
    lex.order = TRUE
  )
)

for (d0 in trace_groups) {
  sample_id <- as.character(d0$sample_id[1])
  sample_type <- as.character(d0$sample_type[1])
  group <- as.character(d0$group[1])
  feature_id <- as.character(d0$feature_id[1])

  windows_to_score <- if (tolower(sample_type) == "blank") {
    c("CORE", "BROAD")
  } else {
    "CORE"
  }

  for (window_type in windows_to_score) {
    d <- if (window_type == "CORE") {
      d0[as.logical(d0$in_core_window), , drop = FALSE]
    } else {
      d0
    }

    for (ppm in EIC_PPM_LEVELS) {
      intensity_col <- paste0("intensity_", ppm, "ppm")
      met <- calc_one_eic_metrics(
        d,
        intensity_col = intensity_col,
        ppm = ppm,
        window_type = window_type
      )

      metric_counter <- metric_counter + 1L
      metric_rows[[metric_counter]] <- cbind(
        data.frame(
          sample_id = sample_id,
          sample_type = sample_type,
          group = group,
          feature_id = feature_id,
          window_type = window_type,
          ppm_tolerance = ppm,
          stringsAsFactors = FALSE
        ),
        met
      )
    }
  }
}

eic_metrics <- do.call(rbind, metric_rows)
rownames(eic_metrics) <- NULL

# Add candidate annotations and frozen XCMS feature intensity.
eic_metrics <- merge(
  eic_metrics,
  targets,
  by = "feature_id",
  all.x = TRUE,
  sort = FALSE,
  suffixes = c("", "_priority")
)

xcms_matrix <- readRDS(FEATURE_MATRIX_FILE)
if (!is.matrix(xcms_matrix) || !is.numeric(xcms_matrix)) {
  stop("Aligned XCMS intensity matrix is not a numeric matrix.")
}
if (is.null(rownames(xcms_matrix)) || is.null(colnames(xcms_matrix))) {
  stop("Aligned XCMS intensity matrix must have sample and feature names.")
}

if (!all(meta$sample_id %in% rownames(xcms_matrix))) {
  # Try normalized rowname mapping only if direct sample ID mapping fails.
  matrix_keys <- normalise_sample_key(rownames(xcms_matrix))
  meta_keys <- normalise_sample_key(meta$sample_id)
  idx <- match(meta_keys, matrix_keys)
  if (anyNA(idx)) {
    stop("Could not map sample IDs to the aligned XCMS intensity matrix.")
  }
  xcms_matrix <- xcms_matrix[idx, , drop = FALSE]
} else {
  xcms_matrix <- xcms_matrix[meta$sample_id, , drop = FALSE]
}

eic_metrics$xcms_feature_into <- NA_real_
for (i in seq_len(nrow(eic_metrics))) {
  sid <- eic_metrics$sample_id[i]
  fid <- eic_metrics$feature_id[i]
  if (sid %in% rownames(xcms_matrix) &&
      fid %in% colnames(xcms_matrix)) {
    eic_metrics$xcms_feature_into[i] <- xcms_matrix[sid, fid]
  }
}

safe_write(
  eic_metrics,
  file.path(
    OUT_DIR,
    "04_EIC_PEAK_METRICS",
    "FIG1_NAD_EIC_PEAK_METRICS_BY_SAMPLE_FEATURE_WINDOW_PPM.csv"
  )
)
saveRDS(
  eic_metrics,
  file.path(
    OUT_DIR,
    "04_EIC_PEAK_METRICS",
    "FIG1_NAD_EIC_PEAK_METRICS_BY_SAMPLE_FEATURE_WINDOW_PPM.rds"
  ),
  compress = "gzip"
)

# ====================== 11. CANDIDATE-LEVEL VALIDATION ========================

bio_metrics_10 <- eic_metrics[
  eic_metrics$sample_type != "Blank" &
    eic_metrics$window_type == "CORE" &
    eic_metrics$ppm_tolerance == PRIMARY_EIC_PPM,
  ,
  drop = FALSE
]

bio_metrics_20 <- eic_metrics[
  eic_metrics$sample_type != "Blank" &
    eic_metrics$window_type == "CORE" &
    eic_metrics$ppm_tolerance == 20,
  ,
  drop = FALSE
]

blank_core_10 <- eic_metrics[
  eic_metrics$sample_type == "Blank" &
    eic_metrics$window_type == "CORE" &
    eic_metrics$ppm_tolerance == PRIMARY_EIC_PPM,
  ,
  drop = FALSE
]

blank_broad_10 <- eic_metrics[
  eic_metrics$sample_type == "Blank" &
    eic_metrics$window_type == "BROAD" &
    eic_metrics$ppm_tolerance == PRIMARY_EIC_PPM,
  ,
  drop = FALSE
]

candidate_validation_rows <- vector("list", nrow(targets))

for (j in seq_len(nrow(targets))) {
  fid <- targets$feature_id[j]
  b10 <- bio_metrics_10[bio_metrics_10$feature_id == fid, , drop = FALSE]
  b20 <- bio_metrics_20[bio_metrics_20$feature_id == fid, , drop = FALSE]
  blc <- blank_core_10[blank_core_10$feature_id == fid, , drop = FALSE]
  blb <- blank_broad_10[blank_broad_10$feature_id == fid, , drop = FALSE]

  cor_rho <- NA_real_
  cor_n <- 0L
  cc <- b10[
    is.finite(b10$eic_auc_baseline_corrected) &
      is.finite(b10$xcms_feature_into),
    ,
    drop = FALSE
  ]

  if (nrow(cc) >= 5L &&
      length(unique(cc$eic_auc_baseline_corrected)) > 1L &&
      length(unique(cc$xcms_feature_into)) > 1L) {
    cor_rho <- suppressWarnings(stats::cor(
      cc$eic_auc_baseline_corrected,
      cc$xcms_feature_into,
      method = "spearman",
      use = "complete.obs"
    ))
    cor_n <- nrow(cc)
  }

  iso_present <- is.finite(b10$isotope_m1_intensity_at_mono_apex) &
    b10$isotope_m1_intensity_at_mono_apex > 0
  iso_coelute <- is.finite(b10$isotope_m1_apex_offset_seconds) &
    abs(b10$isotope_m1_apex_offset_seconds) <= 2

  candidate_validation_rows[[j]] <- data.frame(
    feature_id = fid,
    compound_candidates = targets$compound_candidates[j],
    formula_candidates = targets$formula_candidates[j],
    adducts = targets$adducts[j],
    target_mz = targets$target_mz[j],
    prioritization_tier = if (
      "prioritization_tier" %in% names(targets)
    ) as.character(targets$prioritization_tier[j]) else NA_character_,
    best_abs_ppm_error = targets$best_abs_ppm_error[j],
    n_bio_samples = nrow(b10),
    n_bio_eic_signal_10ppm = sum(b10$eic_signal_present, na.rm = TRUE),
    n_bio_eic_signal_20ppm = sum(b20$eic_signal_present, na.rm = TRUE),
    n_bio_strong_shape_10ppm = sum(
      b10$eic_shape_screen == "STRONG_SCREENING_SHAPE",
      na.rm = TRUE
    ),
    n_bio_moderate_shape_10ppm = sum(
      b10$eic_shape_screen == "MODERATE_SCREENING_SHAPE",
      na.rm = TRUE
    ),
    median_eic_snr_10ppm = if (any(is.finite(b10$eic_snr_robust))) {
      stats::median(b10$eic_snr_robust, na.rm = TRUE)
    } else NA_real_,
    median_eic_fwhm_seconds_10ppm = if (any(is.finite(b10$eic_fwhm_seconds))) {
      stats::median(b10$eic_fwhm_seconds, na.rm = TRUE)
    } else NA_real_,
    median_apex_mass_error_ppm_10ppm = if (
      any(is.finite(b10$eic_mass_error_at_apex_ppm))
    ) stats::median(b10$eic_mass_error_at_apex_ppm, na.rm = TRUE) else NA_real_,
    median_m1_to_m0_ratio_at_apex = if (
      any(is.finite(b10$isotope_to_mono_ratio_at_apex))
    ) stats::median(b10$isotope_to_mono_ratio_at_apex, na.rm = TRUE) else NA_real_,
    n_bio_m1_signal_at_mono_apex = sum(iso_present, na.rm = TRUE),
    n_bio_m1_apex_within_2s = sum(iso_coelute, na.rm = TRUE),
    n_blank_core_eic_signal_10ppm = sum(blc$eic_signal_present, na.rm = TRUE),
    n_blank_broad_eic_signal_10ppm = sum(blb$eic_signal_present, na.rm = TRUE),
    max_blank_broad_eic_intensity_10ppm = if (
      any(is.finite(blb$eic_max_intensity))
    ) max(blb$eic_max_intensity, na.rm = TRUE) else NA_real_,
    max_abs_blank_broad_apex_offset_seconds = if (
      any(is.finite(blb$eic_apex_offset_from_expected_seconds))
    ) max(abs(blb$eic_apex_offset_from_expected_seconds), na.rm = TRUE) else NA_real_,
    spearman_rho_eic_auc_vs_xcms_into = cor_rho,
    n_samples_for_eic_xcms_correlation = cor_n,
    stringsAsFactors = FALSE
  )
}

candidate_validation <- do.call(rbind, candidate_validation_rows)
rownames(candidate_validation) <- NULL

candidate_validation$chromatographic_support_class <- ifelse(
  candidate_validation$n_bio_strong_shape_10ppm >= 10,
  "REPEATED_STRONG_EIC_SHAPE_SCREEN",
  ifelse(
    candidate_validation$n_bio_moderate_shape_10ppm >= 10,
    "REPEATED_MODERATE_EIC_SHAPE_SCREEN",
    ifelse(
      candidate_validation$n_bio_eic_signal_10ppm >= 10,
      "REPEATED_EIC_SIGNAL_SHAPE_UNRESOLVED",
      ifelse(
        candidate_validation$n_bio_eic_signal_20ppm >= 10,
        "EIC_SIGNAL_MAINLY_AT_20PPM_EXPLORATORY",
        "LIMITED_OR_NO_EIC_SUPPORT"
      )
    )
  )
)

candidate_validation$identity_interpretation <-
  "MS1 exact-mass and EIC evidence only; no authentic standard or MS2 confirmation."

safe_write(
  candidate_validation,
  file.path(
    OUT_DIR,
    "04_EIC_PEAK_METRICS",
    "FIG1_NAD_CANDIDATE_CHROMATOGRAPHIC_VALIDATION_SUMMARY.csv"
  )
)

# ====================== 12. ADDUCT PAIR COELUTION REVIEW ======================

pair_metric_rows <- list()

for (i in seq_len(nrow(adduct_pairs))) {
  f1 <- as.character(adduct_pairs$feature_id_1[i])
  f2 <- as.character(adduct_pairs$feature_id_2[i])

  a <- bio_metrics_10[
    bio_metrics_10$feature_id == f1,
    c(
      "sample_id", "eic_apex_aligned_rt_seconds",
      "eic_auc_baseline_corrected", "eic_signal_present"
    ),
    drop = FALSE
  ]
  b <- bio_metrics_10[
    bio_metrics_10$feature_id == f2,
    c(
      "sample_id", "eic_apex_aligned_rt_seconds",
      "eic_auc_baseline_corrected", "eic_signal_present"
    ),
    drop = FALSE
  ]

  names(a)[-1] <- paste0(names(a)[-1], "_1")
  names(b)[-1] <- paste0(names(b)[-1], "_2")

  m <- merge(a, b, by = "sample_id", all = FALSE)
  if (nrow(m)) {
    m$absolute_apex_rt_difference_seconds <- abs(
      m$eic_apex_aligned_rt_seconds_1 -
        m$eic_apex_aligned_rt_seconds_2
    )
    m$both_eic_signal_present <- (
      as.logical(m$eic_signal_present_1) &
        as.logical(m$eic_signal_present_2)
    )
  }

  m_both <- if (nrow(m)) {
    m[
      m$both_eic_signal_present &
        is.finite(m$absolute_apex_rt_difference_seconds),
      ,
      drop = FALSE
    ]
  } else {
    data.frame()
  }

  rho <- NA_real_
  if (nrow(m_both) >= 5L &&
      length(unique(m_both$eic_auc_baseline_corrected_1)) > 1L &&
      length(unique(m_both$eic_auc_baseline_corrected_2)) > 1L) {
    rho <- suppressWarnings(stats::cor(
      m_both$eic_auc_baseline_corrected_1,
      m_both$eic_auc_baseline_corrected_2,
      method = "spearman",
      use = "complete.obs"
    ))
  }

  median_rt_diff <- if (nrow(m_both)) {
    stats::median(m_both$absolute_apex_rt_difference_seconds, na.rm = TRUE)
  } else {
    NA_real_
  }

  coelution_screen <- if (nrow(m_both) < 5L) {
    "INSUFFICIENT_PAIRED_BIOLOGICAL_EIC_SUPPORT"
  } else if (is.finite(median_rt_diff) && median_rt_diff <= 2) {
    "COELUTION_CONSISTENT_SCREEN_SUPPORTIVE_ONLY"
  } else {
    "COELUTION_NOT_CONSISTENT_WITHIN_2S_SCREEN"
  }

  pair_metric_rows[[i]] <- data.frame(
    compound = if ("compound_candidates" %in% names(adduct_pairs)) {
      as.character(adduct_pairs$compound_candidates[i])
    } else {
      as.character(adduct_pairs$compound[i])
    },
    feature_id_1 = f1,
    adduct_1 = as.character(adduct_pairs$adduct_1[i]),
    feature_id_2 = f2,
    adduct_2 = as.character(adduct_pairs$adduct_2[i]),
    expected_na_h_mass_difference_da =
      safe_num(adduct_pairs$expected_na_h_difference_da[i]),
    observed_na_h_mass_difference_da =
      safe_num(adduct_pairs$observed_mz_difference_da[i]),
    mass_delta_residual_mDa =
      safe_num(adduct_pairs$observed_vs_expected_adduct_delta_error_mDa[i]),
    n_biological_samples_with_both_eic_signals = nrow(m_both),
    median_abs_aligned_apex_rt_difference_seconds = median_rt_diff,
    q90_abs_aligned_apex_rt_difference_seconds = if (nrow(m_both)) {
      as.numeric(stats::quantile(
        m_both$absolute_apex_rt_difference_seconds,
        0.90,
        na.rm = TRUE,
        names = FALSE
      ))
    } else NA_real_,
    spearman_rho_between_adduct_eic_auc = rho,
    coelution_screen = coelution_screen,
    interpretation =
      "EIC coelution is supportive MS1 evidence only; it does not prove a shared neutral molecule or chemical identity.",
    stringsAsFactors = FALSE
  )
}

adduct_validation <- do.call(rbind, pair_metric_rows)
rownames(adduct_validation) <- NULL

safe_write(
  adduct_validation,
  file.path(
    OUT_DIR,
    "05_ADDUCT_AND_ISOTOPE_VALIDATION",
    "FIG1_NAD_ADDUCT_PAIR_EIC_COELUTION_VALIDATION.csv"
  )
)

# ============================= 13. ISOTOPE REVIEW =============================

isotope_summary <- candidate_validation[
  ,
  c(
    "feature_id", "compound_candidates", "target_mz",
    "n_bio_m1_signal_at_mono_apex",
    "n_bio_m1_apex_within_2s",
    "median_m1_to_m0_ratio_at_apex"
  ),
  drop = FALSE
]

isotope_summary$isotope_interpretation <-
  "M+1 coelution is supportive only; overlapping isobars and background ions remain possible."

safe_write(
  isotope_summary,
  file.path(
    OUT_DIR,
    "05_ADDUCT_AND_ISOTOPE_VALIDATION",
    "FIG1_NAD_M1_ISOTOPE_COOELUTION_REVIEW.csv"
  )
)

# ============================= 14. EIC FIGURES ================================

if (MAKE_EIC_PDF) {
  pdf_file <- file.path(
    OUT_DIR,
    "06_FIGURES",
    "FIG1_NAD_PATHWAY_TARGETED_EIC_10PPM_ALL_FEATURES.pdf"
  )

  grDevices::pdf(
    pdf_file,
    width = 13,
    height = 9,
    onefile = TRUE,
    useDingbats = FALSE
  )

  for (fid in targets$feature_id) {
    d <- eic_trace[
      eic_trace$feature_id == fid,
      ,
      drop = FALSE
    ]
    if (!nrow(d)) next

    d$relative_aligned_rt_seconds <-
      d$rt_aligned_est_seconds - d$rt_expected_aligned_seconds

    d$intensity_plot <- pmax(d$intensity_10ppm, 0) + 1

    ttl <- targets$compound_candidates[
      match(fid, targets$feature_id)
    ]

    p <- ggplot2::ggplot(
      d,
      ggplot2::aes(
        x = relative_aligned_rt_seconds,
        y = intensity_plot,
        group = sample_id,
        colour = group
      )
    ) +
      ggplot2::geom_line(linewidth = 0.25, na.rm = TRUE) +
      ggplot2::facet_wrap(
        ~sample_id,
        ncol = 4,
        scales = "free_y"
      ) +
      ggplot2::scale_y_log10() +
      ggplot2::labs(
        title = paste0(fid, " | ", ttl),
        subtitle = paste0(
          "Positive-mode targeted EIC; theoretical m/z window = 10 ppm. ",
          "X-axis is aligned RT offset from the XCMS feature median."
        ),
        x = "Aligned RT offset from feature median (seconds)",
        y = "EIC intensity (log10 scale)",
        colour = "Group"
      ) +
      ggplot2::theme_bw(base_size = 8) +
      ggplot2::theme(
        plot.title = ggplot2::element_text(face = "bold", size = 11),
        strip.text = ggplot2::element_text(size = 6),
        axis.text = ggplot2::element_text(size = 6),
        legend.position = "bottom"
      )

    print(p)
  }

  grDevices::dev.off()
  log_msg("EIC PDF generated: ", pdf_file)
}

# =============================== 15. REPORT ===================================

report_lines <- c(
  "Stage 1.3.2.2.1.4 - Targeted NAD Chromatographic and Ion-Identity Validation",
  paste0("Generated: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  "",
  "INPUTS",
  paste0("Original XCMS object: ", RAW_OBJECT_FILE),
  paste0("Final aligned/grouped/filled XCMS object: ", FINAL_OBJECT_FILE),
  paste0("Raw mzML files: ", nrow(meta)),
  paste0("Biological samples: ", length(bio_idx)),
  paste0("Blank samples: ", length(blank_idx)),
  paste0("Unique candidate features extracted: ", nrow(targets)),
  "",
  "METHOD",
  "Raw mzML files were read once per sample for targeted positive-mode MS1 EIC extraction.",
  "The original and aligned XCMS objects were used to construct sample-specific raw-to-adjusted RT interpolation maps using matched non-filled chromatographic peak IDs.",
  "For each unique feature, monoisotopic EICs were extracted at 5, 10 and 20 ppm around the theoretical target m/z.",
  "An M+1 isotope EIC was extracted at 10 ppm around target m/z + 1.003355 Da.",
  paste0("Core EIC padding around sample-specific XCMS peak boundaries: ", EIC_CORE_PADDING_SECONDS, " seconds."),
  paste0("Blank exploratory window: +/- ", BLANK_BROAD_EXTRA_SECONDS, " seconds around expected raw RT, in addition to the core window."),
  "No XCMS peak detection, RT alignment, regrouping or gap filling was rerun.",
  "",
  "CANDIDATE-LEVEL OUTPUTS",
  paste0("Candidate validation rows: ", nrow(candidate_validation)),
  paste0("Features with >=10 biological EIC signals at 10 ppm: ",
         sum(candidate_validation$n_bio_eic_signal_10ppm >= 10, na.rm = TRUE)),
  paste0("Features with >=10 biological EIC signals at 20 ppm: ",
         sum(candidate_validation$n_bio_eic_signal_20ppm >= 10, na.rm = TRUE)),
  paste0("Features with >=10 strong EIC shape screens at 10 ppm: ",
         sum(candidate_validation$n_bio_strong_shape_10ppm >= 10, na.rm = TRUE)),
  "",
  "ADDUCT AND ISOTOPE REVIEW",
  paste0("Unique potential [M+H]+/[M+Na]+ pairs reviewed: ", nrow(adduct_validation)),
  paste0("Pairs meeting the descriptive <=2-second median apex RT coelution screen: ",
         sum(adduct_validation$coelution_screen == "COELUTION_CONSISTENT_SCREEN_SUPPORTIVE_ONLY", na.rm = TRUE)),
  "The <=2-second coelution screen is exploratory and is not an instrument-validated identification criterion.",
  "M+1 isotope coelution is supportive only and cannot exclude isobaric interference.",
  "",
  "CRITICAL LIMITATIONS",
  "1. The Figure 1 source metadata reports zero MS2 scans; MS/MS confirmation is unavailable in this batch.",
  "2. No authentic reference standards or standard-matched retention times were supplied.",
  "3. No pooled QC samples are available; pooled-QC RSD cannot be estimated.",
  "4. The two Blank files have a pronounced RT-shift upper tail; broad Blank EIC windows are exploratory and can capture unrelated coeluting signals.",
  "5. EIC screening thresholds are descriptive heuristics, not validated analytical acceptance criteria.",
  "6. Isomeric compounds remain unresolved without orthogonal evidence.",
  "7. No features were deleted, no missing values were imputed, and no absolute concentrations, NAD+/NADH ratios, metabolic fluxes or age-group differential tests were calculated.",
  "",
  "INTERPRETATION",
  "This stage evaluates whether MS1 candidate ions show reproducible chromatographic signal, plausible isotope behavior and supportive adduct coelution.",
  "Passing these screens increases candidate plausibility but does not establish Level 1 metabolite identification.",
  "The next stage should only use candidates that retain adequate chromatographic and blank-background support, while preserving exploratory candidates separately."
)

writeLines(
  report_lines,
  con = file.path(OUT_DIR, "07_REPORT", "FIG1_STAGE14_FINAL_REPORT.txt"),
  useBytes = TRUE
)

summary_table <- data.frame(
  metric = c(
    "n_samples",
    "n_biological_samples",
    "n_blank_samples",
    "n_unique_candidate_features",
    "n_unique_adduct_pairs",
    "n_features_with_ge10_biological_EIC_signals_10ppm",
    "n_features_with_ge10_biological_EIC_signals_20ppm",
    "n_features_with_ge10_strong_shape_screens_10ppm",
    "n_adduct_pairs_with_descriptive_coelution_screen",
    "MS2_scans_available_in_source_metadata",
    "pooled_QC_available",
    "age_group_differential_testing_performed",
    "feature_deletion_performed"
  ),
  value = c(
    nrow(meta),
    length(bio_idx),
    length(blank_idx),
    nrow(targets),
    nrow(adduct_validation),
    sum(candidate_validation$n_bio_eic_signal_10ppm >= 10, na.rm = TRUE),
    sum(candidate_validation$n_bio_eic_signal_20ppm >= 10, na.rm = TRUE),
    sum(candidate_validation$n_bio_strong_shape_10ppm >= 10, na.rm = TRUE),
    sum(
      adduct_validation$coelution_screen ==
        "COELUTION_CONSISTENT_SCREEN_SUPPORTIVE_ONLY",
      na.rm = TRUE
    ),
    0,
    FALSE,
    FALSE,
    FALSE
  ),
  stringsAsFactors = FALSE
)

safe_write(
  summary_table,
  file.path(OUT_DIR, "07_REPORT", "FIG1_STAGE14_SUMMARY.csv")
)

capture.output(
  sessionInfo(),
  file = file.path(OUT_DIR, "07_REPORT", "R_SESSION_INFO.txt")
)

all_outputs <- list.files(
  OUT_DIR,
  recursive = TRUE,
  full.names = TRUE,
  include.dirs = FALSE
)
manifest <- data.frame(
  file = substring(all_outputs, nchar(OUT_DIR) + 2L),
  size_bytes = file.info(all_outputs)$size,
  modified = as.character(file.info(all_outputs)$mtime),
  stringsAsFactors = FALSE
)
safe_write(
  manifest,
  file.path(OUT_DIR, "07_REPORT", "OUTPUT_FILE_MANIFEST.csv")
)

log_msg(
  "Stage completed | unique_features=", nrow(targets),
  " | EIC_trace_rows=", nrow(eic_trace),
  " | candidate_validation_rows=", nrow(candidate_validation),
  " | adduct_pairs=", nrow(adduct_validation)
)
log_msg("No XCMS processing or age-group differential testing was performed.")
log_msg("Output directory: ", OUT_DIR)

cat("\nSTAGE 1.3.2.2.1.4 COMPLETED\n")
cat("Output directory:\n", OUT_DIR, "\n")
###############################################################################
# END OF SCRIPT
###############################################################################
