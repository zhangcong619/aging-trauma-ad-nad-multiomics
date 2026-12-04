###############################################################################
# Stage 1.3.2.2.1.3
# Blank Alignment Robustness and NAD Candidate Prioritization
# Version: 1.0.0
# Purpose:
#   1) Audit RT-shift behavior, especially the two Figure 1 blanks.
#   2) Compare blank-screening summaries before and after RT regrouping.
#   3) Re-tier MS1 NAD/pathway candidates using mass error and biological prevalence.
#   4) Export candidate feature intensities for downstream review.
#
# IMPORTANT:
#   - This is a downstream audit/prioritization stage.
#   - It does NOT re-import mzML files.
#   - It does NOT run findChromPeaks, adjustRtime, groupChromPeaks or fillChromPeaks.
#   - It does NOT delete features or perform Young-vs-Old differential testing.
#   - MS1 exact-mass compatibility is not a confirmed metabolite identification.
###############################################################################

options(stringsAsFactors = FALSE)
options(scipen = 999)

# =============================== 1. CONFIG ================================

PROJECT_ROOT <- "@AD8_ROOT@"
RESULT_ROOT <- file.path(
  PROJECT_ROOT,
  "Result2_AD_Global_Metabolic_Remodeling"
)

STAGE12_DIR <- file.path(
  RESULT_ROOT,
  "Stage1_3_2_2_1_2_RT_Alignment_Recovery_and_Feature_Level_NAD_QC_v1_0"
)

PREVIOUS_STAGE_DIR <- file.path(
  RESULT_ROOT,
  "Stage1_3_2_2_1_Raw_MS_Processing_and_NAD_Targeted_Recovery_v1_1_1"
)

PREVIOUS_BATCH_DIR <- file.path(
  PREVIOUS_STAGE_DIR,
  "04_FEATURE_TABLES",
  paste0(
    "MSV000087933_FIG1_STEADY_STATE_NAD_METABOLOME_",
    "Aging-study-method_Brain_positive"
  )
)

PREVIOUS_MATRIX_FILE <- file.path(
  PREVIOUS_BATCH_DIR,
  "FEATURE_INTENSITY_MATRIX_SAMPLE_BY_FEATURE.rds"
)

CURRENT_MATRIX_FILE <- file.path(
  STAGE12_DIR,
  "03_FEATURE_TABLES",
  "FIG1_ALIGNED_FEATURE_INTENSITY_MATRIX_SAMPLE_BY_FEATURE.rds"
)

FEATURE_QC_FILE <- file.path(
  STAGE12_DIR,
  "04_FEATURE_QC",
  "FIG1_ALIGNED_FEATURE_LEVEL_QC.csv"
)

SAMPLE_QC_FILE <- file.path(
  STAGE12_DIR,
  "04_FEATURE_QC",
  "FIG1_ALIGNED_SAMPLE_MISSINGNESS_QC.csv"
)

RT_SHIFT_FILE <- file.path(
  STAGE12_DIR,
  "01_RT_ALIGNMENT",
  "FIG1_RT_SHIFT_BY_SAMPLE.csv"
)

NAD_MATCH_FILE <- file.path(
  STAGE12_DIR,
  "05_NAD_TARGETED_QC",
  "FIG1_ALIGNED_NAD_PATHWAY_MS1_CANDIDATE_MATCHES.csv"
)

NAD_SUMMARY_FILE <- file.path(
  STAGE12_DIR,
  "05_NAD_TARGETED_QC",
  "FIG1_ALIGNED_NAD_CANDIDATE_SUMMARY.csv"
)

TARGET_LIBRARY_FILE <- file.path(
  STAGE12_DIR,
  "05_NAD_TARGETED_QC",
  "FIG1_POSITIVE_TARGET_ION_LIBRARY.csv"
)

FINAL_XCMS_FILE <- file.path(
  STAGE12_DIR,
  "08_CHECKPOINTS",
  "FIG1_FINAL_ALIGNED_GROUPED_FILLED_XCMS_OBJECT.rds"
)

OUT_DIR <- file.path(
  RESULT_ROOT,
  "Stage1_3_2_2_1_3_Blank_Alignment_Robustness_and_NAD_Candidate_Prioritization_v1_0"
)

# Operational review thresholds. These are screening rules, not validated
# instrument-specific acceptance criteria.
BIO_PREVALENCE_THRESHOLD <- 0.80
MASS_TOLERANCE_TIER1_PPM <- 5
MASS_TOLERANCE_TIER2_PPM <- 10
MASS_TOLERANCE_TIER3_PPM <- 20
ADDUCT_COELUTION_RT_TOLERANCE_SECONDS <- 2
EXPECTED_NA_H_DELTA_DA <- 21.981942

# ============================ 2. OUTPUT SETUP ==============================

DIRS <- c(
  "00_INPUT_AUDIT",
  "01_RT_ALIGNMENT_ROBUSTNESS",
  "02_BLANK_SENSITIVITY",
  "03_NAD_CANDIDATE_PRIORITIZATION",
  "04_NAD_CANDIDATE_INTENSITIES",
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
  "STAGE1_3_2_2_1_3_RUN_LOG.txt"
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

# ============================== 3. HELPERS ================================

if (!requireNamespace("data.table", quietly = TRUE)) {
  stop(
    "Package data.table is required. Install it with ",
    "install.packages('data.table'), restart R, and rerun this script."
  )
}

safe_median <- function(x) {
  x <- suppressWarnings(as.numeric(x))
  x <- x[is.finite(x) & x > 0]
  if (length(x) == 0L) return(NA_real_)
  stats::median(x)
}

collapse_unique <- function(x, sep = "; ") {
  x <- as.character(x)
  x <- x[!is.na(x) & nzchar(trimws(x))]
  x <- unique(x)
  if (length(x) == 0L) return("")
  paste(x, collapse = sep)
}

list_cell_to_text <- function(z) {
  if (is.null(z) || length(z) == 0L) return("")
  if (is.factor(z)) z <- as.character(z)
  if (is.atomic(z)) {
    return(paste(as.character(z), collapse = ";"))
  }
  uz <- tryCatch(
    unlist(z, recursive = TRUE, use.names = FALSE),
    error = function(e) NULL
  )
  if (!is.null(uz) && is.atomic(uz)) {
    return(paste(as.character(uz), collapse = ";"))
  }
  paste(capture.output(dput(z)), collapse = "")
}

write_csv_safe <- function(x, path) {
  if (is.null(x)) return(invisible(NULL))
  d <- as.data.frame(x, stringsAsFactors = FALSE)
  list_cols <- names(d)[vapply(d, is.list, logical(1))]
  if (length(list_cols) > 0L) {
    for (nm in list_cols) {
      d[[nm]] <- vapply(
        d[[nm]],
        list_cell_to_text,
        character(1),
        USE.NAMES = FALSE
      )
    }
  }
  data.table::fwrite(
    data.table::as.data.table(d),
    file = path,
    na = "",
    bom = FALSE
  )
  invisible(path)
}

read_csv_required <- function(path, label) {
  if (!file.exists(path)) {
    stop("Required input file is missing: ", label, " | ", path)
  }
  data.table::fread(
    path,
    data.table = FALSE,
    check.names = FALSE,
    na.strings = c("", "NA", "NaN")
  )
}

is_detected_matrix <- function(x) {
  is.finite(x) & x > 0
}

compute_blank_screen <- function(mat, matrix_label) {
  if (!is.matrix(mat) || !is.numeric(mat)) {
    stop("Input feature matrix must be a numeric matrix: ", matrix_label)
  }
  if (is.null(rownames(mat)) || is.null(colnames(mat))) {
    stop("Feature matrix must have sample and feature names: ", matrix_label)
  }

  blank_idx <- grepl(
    "^Blank",
    rownames(mat),
    ignore.case = TRUE
  )
  bio_idx <- !blank_idx

  if (sum(blank_idx) < 1L || sum(bio_idx) < 1L) {
    stop(
      "Could not identify both Blank and biological samples in ",
      matrix_label
    )
  }

  blank_mat <- mat[blank_idx, , drop = FALSE]
  bio_mat <- mat[bio_idx, , drop = FALSE]

  blank_detected <- is_detected_matrix(blank_mat)
  bio_detected <- is_detected_matrix(bio_mat)

  blank_n <- colSums(blank_detected)
  bio_n <- colSums(bio_detected)

  blank_med <- vapply(
    seq_len(ncol(blank_mat)),
    function(j) safe_median(blank_mat[, j]),
    numeric(1)
  )
  bio_med <- vapply(
    seq_len(ncol(bio_mat)),
    function(j) safe_median(bio_mat[, j]),
    numeric(1)
  )

  ratio <- rep(NA_real_, ncol(mat))
  valid_ratio <- is.finite(blank_med) &
    is.finite(bio_med) &
    bio_med > 0
  ratio[valid_ratio] <- blank_med[valid_ratio] / bio_med[valid_ratio]

  blank_class <- rep("UNCLASSIFIED", ncol(mat))
  blank_class[blank_n == 0] <- "NOT_DETECTED_IN_ANY_BLANK"
  blank_class[blank_n > 0 & bio_n == 0] <- "BLANK_ONLY"
  blank_class[
    blank_n > 0 & bio_n > 0 &
      is.finite(ratio) & ratio >= 1
  ] <- "HIGH_BLANK_TO_BIO_RATIO_GE_1"
  blank_class[
    blank_n > 0 & bio_n > 0 &
      is.finite(ratio) & ratio >= 0.30 & ratio < 1
  ] <- "MODERATE_BLANK_TO_BIO_RATIO_0.30_TO_1"
  blank_class[
    blank_n > 0 & bio_n > 0 &
      is.finite(ratio) & ratio < 0.30
  ] <- "LOW_BLANK_TO_BIO_RATIO_LT_0.30"

  screen <- data.frame(
    feature_id = colnames(mat),
    n_biological_detected = as.integer(bio_n),
    biological_detection_fraction = bio_n / nrow(bio_mat),
    biological_median_intensity = bio_med,
    n_blank_detected = as.integer(blank_n),
    blank_detection_fraction = blank_n / nrow(blank_mat),
    blank_median_intensity = blank_med,
    blank_to_biological_median_ratio = ratio,
    blank_screen_class = blank_class,
    stringsAsFactors = FALSE
  )

  overall_missing <- mean(!is_detected_matrix(mat)) * 100
  bio_missing <- mean(!is_detected_matrix(bio_mat)) * 100

  summary <- data.frame(
    matrix_stage = matrix_label,
    n_samples = nrow(mat),
    n_biological_samples = nrow(bio_mat),
    n_blank_samples = nrow(blank_mat),
    n_features = ncol(mat),
    overall_missing_percent = overall_missing,
    biological_missing_percent = bio_missing,
    n_blank_only_features = sum(blank_n > 0 & bio_n == 0),
    n_features_detected_in_any_blank = sum(blank_n > 0),
    n_features_detected_in_both_blanks = sum(blank_n == nrow(blank_mat)),
    n_high_blank_ratio_ge1 = sum(
      blank_n > 0 & bio_n > 0 & is.finite(ratio) & ratio >= 1
    ),
    n_moderate_blank_ratio_0_30_to_1 = sum(
      blank_n > 0 & bio_n > 0 &
        is.finite(ratio) & ratio >= 0.30 & ratio < 1
    ),
    n_low_blank_ratio_lt0_30 = sum(
      blank_n > 0 & bio_n > 0 & is.finite(ratio) & ratio < 0.30
    ),
    n_features_biological_prevalence_ge80 = sum(
      bio_n >= ceiling(BIO_PREVALENCE_THRESHOLD * nrow(bio_mat))
    ),
    stringsAsFactors = FALSE
  )

  sample_qc <- data.frame(
    sample_id = rownames(mat),
    sample_type = ifelse(blank_idx, "Blank", "Biological"),
    n_features_detected = rowSums(is_detected_matrix(mat)),
    n_features_missing = rowSums(!is_detected_matrix(mat)),
    missing_percent = rowMeans(!is_detected_matrix(mat)) * 100,
    stringsAsFactors = FALSE
  )

  list(
    screen = screen,
    summary = summary,
    sample_qc = sample_qc
  )
}

# ============================== 4. INPUT AUDIT =============================

log_msg("Stage started: Stage 1.3.2.2.1.3")
log_msg("R version: ", R.version.string)
log_msg("Stage 1.3.2.2.1.2 input directory: ", STAGE12_DIR)
log_msg("Output directory: ", OUT_DIR)

required_files <- c(
  CURRENT_MATRIX_FILE,
  FEATURE_QC_FILE,
  SAMPLE_QC_FILE,
  RT_SHIFT_FILE,
  NAD_MATCH_FILE,
  NAD_SUMMARY_FILE,
  TARGET_LIBRARY_FILE
)

missing_required <- required_files[!file.exists(required_files)]
if (length(missing_required) > 0L) {
  stop(
    "Missing required Stage 1.3.2.2.1.2 input(s):\n",
    paste(missing_required, collapse = "\n")
  )
}

aligned_matrix <- readRDS(CURRENT_MATRIX_FILE)

if (!is.matrix(aligned_matrix) || !is.numeric(aligned_matrix)) {
  stop("Aligned feature matrix is not a numeric matrix.")
}
if (nrow(aligned_matrix) != 22L) {
  stop(
    "Expected 22 samples in the Figure 1 matrix; found ",
    nrow(aligned_matrix),
    ". Check the input batch before proceeding."
  )
}
if (anyDuplicated(rownames(aligned_matrix)) > 0L) {
  stop("Duplicated sample IDs found in aligned matrix.")
}
if (anyDuplicated(colnames(aligned_matrix)) > 0L) {
  stop("Duplicated feature IDs found in aligned matrix.")
}

feature_qc <- read_csv_required(FEATURE_QC_FILE, "feature-level QC")
sample_qc_input <- read_csv_required(SAMPLE_QC_FILE, "sample-level QC")
rt_shift <- read_csv_required(RT_SHIFT_FILE, "RT shift table")
nad_matches <- read_csv_required(NAD_MATCH_FILE, "NAD MS1 candidate matches")
nad_summary_input <- read_csv_required(NAD_SUMMARY_FILE, "NAD candidate summary")
target_library <- read_csv_required(TARGET_LIBRARY_FILE, "positive target-ion library")

if (!all(c("feature_id", "mzmed", "rtmed") %in% names(feature_qc))) {
  stop("Feature-level QC table is missing required columns: feature_id, mzmed, rtmed.")
}
if (!all(c(
  "sample_id", "sample_type", "n_matched_chrom_peaks",
  "median_absolute_rt_shift_seconds", "q95_absolute_rt_shift_seconds"
) %in% names(rt_shift))) {
  stop("RT shift table is missing required diagnostic columns.")
}
nad_required <- c(
  "feature_id", "compound", "adduct", "observed_mz",
  "observed_rt_seconds", "ppm_error", "n_biological_detected",
  "biological_detection_fraction", "n_blank_detected",
  "n_distinct_compound_candidates_for_feature"
)
if (!all(nad_required %in% names(nad_matches))) {
  stop(
    "NAD match table is missing required columns: ",
    paste(setdiff(nad_required, names(nad_matches)), collapse = ", ")
  )
}

if (!all(colnames(aligned_matrix) %in% feature_qc$feature_id)) {
  stop("Feature IDs in the aligned matrix do not match the feature QC table.")
}
feature_qc <- feature_qc[
  match(colnames(aligned_matrix), feature_qc$feature_id),
  ,
  drop = FALSE
]

input_audit <- data.frame(
  input_name = c(
    "Aligned feature matrix",
    "Feature-level QC",
    "Sample-level QC",
    "RT shift table",
    "NAD candidate matches",
    "NAD candidate summary",
    "Positive target-ion library",
    "Final XCMS checkpoint",
    "Previous unaligned feature matrix"
  ),
  path = c(
    CURRENT_MATRIX_FILE,
    FEATURE_QC_FILE,
    SAMPLE_QC_FILE,
    RT_SHIFT_FILE,
    NAD_MATCH_FILE,
    NAD_SUMMARY_FILE,
    TARGET_LIBRARY_FILE,
    FINAL_XCMS_FILE,
    PREVIOUS_MATRIX_FILE
  ),
  exists = file.exists(c(
    CURRENT_MATRIX_FILE,
    FEATURE_QC_FILE,
    SAMPLE_QC_FILE,
    RT_SHIFT_FILE,
    NAD_MATCH_FILE,
    NAD_SUMMARY_FILE,
    TARGET_LIBRARY_FILE,
    FINAL_XCMS_FILE,
    PREVIOUS_MATRIX_FILE
  )),
  stringsAsFactors = FALSE
)
input_audit$file_size_mb <- ifelse(
  input_audit$exists,
  round(file.info(input_audit$path)$size / 1024^2, 3),
  NA_real_
)
write_csv_safe(
  input_audit,
  file.path(OUT_DIR, "00_INPUT_AUDIT", "FIG1_STAGE13_INPUT_AUDIT.csv")
)

log_msg(
  "Input audit passed | samples=", nrow(aligned_matrix),
  " | features=", ncol(aligned_matrix),
  " | NAD match rows=", nrow(nad_matches)
)

# ======================= 5. RT ALIGNMENT ROBUSTNESS ========================

rt <- data.table::as.data.table(rt_shift)
rt[, sample_type := as.character(sample_type)]
rt[, n_matched_chrom_peaks := as.numeric(n_matched_chrom_peaks)]
rt[, median_absolute_rt_shift_seconds :=
     as.numeric(median_absolute_rt_shift_seconds)]
rt[, q95_absolute_rt_shift_seconds :=
     as.numeric(q95_absolute_rt_shift_seconds)]
rt[, max_absolute_rt_shift_seconds :=
     as.numeric(max_absolute_rt_shift_seconds)]

bio_rt <- rt[tolower(sample_type) != "blank"]
blank_rt <- rt[tolower(sample_type) == "blank"]

if (nrow(bio_rt) != 20L || nrow(blank_rt) != 2L) {
  stop(
    "Unexpected RT shift sample composition. Expected 20 biological and 2 Blank; found ",
    nrow(bio_rt), " biological and ", nrow(blank_rt), " Blank."
  )
}

bio_q95_median <- stats::median(
  bio_rt$q95_absolute_rt_shift_seconds,
  na.rm = TRUE
)
bio_q95_mad <- stats::mad(
  bio_rt$q95_absolute_rt_shift_seconds,
  constant = 1.4826,
  na.rm = TRUE
)
bio_median_abs_median <- stats::median(
  bio_rt$median_absolute_rt_shift_seconds,
  na.rm = TRUE
)
bio_matched_median <- stats::median(
  bio_rt$n_matched_chrom_peaks,
  na.rm = TRUE
)

q95_review_limit <- max(
  5 * bio_q95_median,
  bio_q95_median + 5 * bio_q95_mad,
  na.rm = TRUE
)
median_abs_review_limit <- max(
  5 * bio_median_abs_median,
  na.rm = TRUE
)
matched_fraction_review_limit <- 0.50

rt[, q95_fold_vs_biological_median :=
     q95_absolute_rt_shift_seconds / bio_q95_median]
rt[, median_abs_fold_vs_biological_median :=
     median_absolute_rt_shift_seconds / bio_median_abs_median]
rt[, matched_peak_fraction_vs_biological_median :=
     n_matched_chrom_peaks / bio_matched_median]

rt[, q95_review_limit_seconds := q95_review_limit]
rt[, median_abs_review_limit_seconds := median_abs_review_limit]
rt[, matched_peak_fraction_review_limit := matched_fraction_review_limit]

rt[, rt_review_flag := "BIOLOGICAL_REFERENCE"]
rt[tolower(sample_type) == "blank", rt_review_flag :=
     ifelse(
       q95_absolute_rt_shift_seconds > q95_review_limit |
         median_absolute_rt_shift_seconds > median_abs_review_limit |
         matched_peak_fraction_vs_biological_median < matched_fraction_review_limit,
       "BLANK_RT_TAIL_OR_MATCH_COUNT_REVIEW_REQUIRED",
       "NO_FLAG_BY_OPERATIONAL_SCREEN"
     )]

rt[, rt_review_reason := ""]
rt[tolower(sample_type) == "blank" &
     q95_absolute_rt_shift_seconds > q95_review_limit,
   rt_review_reason := paste0(
     rt_review_reason,
     "Q95 absolute shift exceeds operational review limit; "
   )]
rt[tolower(sample_type) == "blank" &
     median_absolute_rt_shift_seconds > median_abs_review_limit,
   rt_review_reason := paste0(
     rt_review_reason,
     "median absolute shift exceeds operational review limit; "
   )]
rt[tolower(sample_type) == "blank" &
     matched_peak_fraction_vs_biological_median < matched_fraction_review_limit,
   rt_review_reason := paste0(
     rt_review_reason,
     "matched-peak count is below 50% of biological median; "
   )]
rt[tolower(sample_type) == "blank" & rt_review_reason == "",
   rt_review_reason := "No operational review flag; this is not proof of blank suitability."]

write_csv_safe(
  rt,
  file.path(
    OUT_DIR,
    "01_RT_ALIGNMENT_ROBUSTNESS",
    "FIG1_RT_ALIGNMENT_ROBUSTNESS_BY_SAMPLE.csv"
  )
)

blank_rt_summary <- data.frame(
  metric = c(
    "Biological median Q95 absolute RT shift (s)",
    "Biological MAD of Q95 absolute RT shift (s)",
    "Operational Q95 review limit (s)",
    "Biological median absolute RT shift (s)",
    "Operational median-absolute-shift review limit (s)",
    "Biological median matched chromatographic peaks",
    "Blank1 Q95 absolute RT shift (s)",
    "Blank2 Q95 absolute RT shift (s)",
    "Blank1 median absolute RT shift (s)",
    "Blank2 median absolute RT shift (s)"
  ),
  value = c(
    bio_q95_median,
    bio_q95_mad,
    q95_review_limit,
    bio_median_abs_median,
    median_abs_review_limit,
    bio_matched_median,
    blank_rt$q95_absolute_rt_shift_seconds[match("Blank1", blank_rt$sample_id)],
    blank_rt$q95_absolute_rt_shift_seconds[match("Blank2", blank_rt$sample_id)],
    blank_rt$median_absolute_rt_shift_seconds[match("Blank1", blank_rt$sample_id)],
    blank_rt$median_absolute_rt_shift_seconds[match("Blank2", blank_rt$sample_id)]
  ),
  interpretation = c(
    rep(
      "Descriptive batch reference; not an instrument-validated acceptance threshold.",
      6
    ),
    rep(
      "Blank RT tail requires review; do not automatically discard or realign the sample.",
      4
    )
  ),
  stringsAsFactors = FALSE
)
write_csv_safe(
  blank_rt_summary,
  file.path(
    OUT_DIR,
    "01_RT_ALIGNMENT_ROBUSTNESS",
    "FIG1_BLANK_RT_ALIGNMENT_REVIEW_SUMMARY.csv"
  )
)

log_msg(
  "RT robustness evaluated | biological Q95 median=",
  round(bio_q95_median, 3),
  " s | operational review limit=",
  round(q95_review_limit, 3),
  " s | Blank flags=",
  sum(grepl("REVIEW_REQUIRED", rt$rt_review_flag))
)

# ========================== 6. BLANK SENSITIVITY ===========================

aligned_blank_qc <- compute_blank_screen(
  aligned_matrix,
  "RT_aligned_regrouped"
)

write_csv_safe(
  aligned_blank_qc$screen,
  file.path(
    OUT_DIR,
    "02_BLANK_SENSITIVITY",
    "FIG1_ALIGNED_BLANK_FEATURE_SCREEN.csv"
  )
)
write_csv_safe(
  aligned_blank_qc$sample_qc,
  file.path(
    OUT_DIR,
    "02_BLANK_SENSITIVITY",
    "FIG1_ALIGNED_SAMPLE_MISSINGNESS_RECALCULATED.csv"
  )
)

aligned_blank_qc$screen$blank_rt_evidence_status <-
  "PROVISIONAL: Blank RT tail requires review; not a confirmed clean/contaminated classification."

matrix_summaries <- list(aligned_blank_qc$summary)
unaligned_available <- FALSE

if (file.exists(PREVIOUS_MATRIX_FILE)) {
  unaligned_matrix <- readRDS(PREVIOUS_MATRIX_FILE)

  if (!is.matrix(unaligned_matrix) || !is.numeric(unaligned_matrix)) {
    log_msg(
      "WARNING: Previous unaligned matrix exists but is not a numeric matrix; ",
      "unaligned summary skipped."
    )
  } else {
    unaligned_blank_qc <- compute_blank_screen(
      unaligned_matrix,
      "Pre_RT_alignment_v1_1_1"
    )
    unaligned_available <- TRUE

    write_csv_safe(
      unaligned_blank_qc$screen,
      file.path(
        OUT_DIR,
        "02_BLANK_SENSITIVITY",
        "FIG1_UNALIGNED_BLANK_FEATURE_SCREEN.csv"
      )
    )
    write_csv_safe(
      unaligned_blank_qc$sample_qc,
      file.path(
        OUT_DIR,
        "02_BLANK_SENSITIVITY",
        "FIG1_UNALIGNED_SAMPLE_MISSINGNESS_RECALCULATED.csv"
      )
    )

    matrix_summaries <- c(
      list(unaligned_blank_qc$summary),
      matrix_summaries
    )
    log_msg(
      "Previous unaligned matrix audited | features=",
      ncol(unaligned_matrix),
      " | summary-level comparison only."
    )
  }
} else {
  log_msg(
    "WARNING: Previous unaligned matrix not found; aligned blank screen ",
    "will be reported without pre/post comparison."
  )
}

blank_summary_comparison <- do.call(
  rbind,
  matrix_summaries
)
blank_summary_comparison$feature_level_ids_comparable <- FALSE
blank_summary_comparison$comparison_note <-
  "Pre/post regrouping feature IDs are not assumed to be one-to-one. This is a batch-level summary comparison only; no feature-level concordance is inferred."

write_csv_safe(
  blank_summary_comparison,
  file.path(
    OUT_DIR,
    "02_BLANK_SENSITIVITY",
    "FIG1_BLANK_SUMMARY_UNALIGNED_VS_ALIGNED.csv"
  )
)

# Write a separate note about blank interpretation.
blank_note <- c(
  "Blank subtype is not specified in the original source README.",
  "The source metadata labels the two Figure 1 files as sample_type=Blank.",
  "The RT-shift table shows a pronounced upper-tail shift for the two blanks relative to biological samples.",
  "Therefore, aligned blank-to-biological ratios are provisional and must not be used as the sole automatic feature-deletion rule.",
  "The previous and aligned feature matrices were generated under different feature grouping definitions.",
  "Their blank-screen summaries can be compared at batch level only; individual feature IDs are not assumed to map one-to-one.",
  "No features are deleted in this stage."
)
writeLines(
  blank_note,
  con = file.path(
    OUT_DIR,
    "02_BLANK_SENSITIVITY",
    "FIG1_BLANK_INTERPRETATION_NOTES.txt"
  ),
  useBytes = TRUE
)

# ===================== 7. NAD CANDIDATE PRIORITIZATION =====================

nad <- data.table::as.data.table(nad_matches)

numeric_cols <- c(
  "observed_mz",
  "observed_rt_seconds",
  "ppm_error",
  "n_biological_detected",
  "biological_detection_fraction",
  "n_blank_detected",
  "blank_detection_fraction",
  "blank_to_biological_median_ratio",
  "n_distinct_compound_candidates_for_feature"
)
for (nm in intersect(numeric_cols, names(nad))) {
  nad[, (nm) := suppressWarnings(as.numeric(get(nm)))]
}

nad[, abs_ppm_error := abs(ppm_error)]
nad[, biological_prevalence_ok :=
      biological_detection_fraction >= BIO_PREVALENCE_THRESHOLD &
      n_biological_detected >= 16]

nad[, mass_accuracy_tier := data.table::fifelse(
  abs_ppm_error <= MASS_TOLERANCE_TIER1_PPM,
  "TIER_1_ABS_PPM_LE_5",
  data.table::fifelse(
    abs_ppm_error <= MASS_TOLERANCE_TIER2_PPM,
    "TIER_2_ABS_PPM_5_TO_10",
    data.table::fifelse(
      abs_ppm_error <= MASS_TOLERANCE_TIER3_PPM,
      "TIER_3_ABS_PPM_10_TO_20",
      "NOT_RETAINED_ABS_PPM_GT_20"
    )
  )
)]

nad[, prioritization_tier := data.table::fifelse(
  n_biological_detected == 0,
  "HOLD_NO_BIOLOGICAL_DETECTION",
  data.table::fifelse(
    !biological_prevalence_ok,
    "HOLD_LOW_BIOLOGICAL_PREVALENCE",
    data.table::fifelse(
      abs_ppm_error <= MASS_TOLERANCE_TIER1_PPM,
      "TIER_1_HIGH_MASS_ACCURACY_AND_PREVALENCE",
      data.table::fifelse(
        abs_ppm_error <= MASS_TOLERANCE_TIER2_PPM,
        "TIER_2_INTERMEDIATE_MASS_ACCURACY",
        data.table::fifelse(
          abs_ppm_error <= MASS_TOLERANCE_TIER3_PPM,
          "TIER_3_EXPLORATORY_MASS_MATCH",
          "NOT_PRIORITIZED_MASS_ERROR_GT_20_PPM"
        )
      )
    )
  )
)]

nad[, isomer_or_compound_ambiguity :=
      !is.na(n_distinct_compound_candidates_for_feature) &
      n_distinct_compound_candidates_for_feature > 1]

nad[, blank_evidence_status := data.table::fifelse(
  n_blank_detected == 0,
  "NOT_DETECTED_IN_TWO_BLANKS_BUT_BLANK_RT_REVIEW_PENDING",
  data.table::fifelse(
    is.finite(blank_to_biological_median_ratio) &
      blank_to_biological_median_ratio >= 1,
    "HIGH_BLANK_SIGNAL_REVIEW_REQUIRED",
    data.table::fifelse(
      is.finite(blank_to_biological_median_ratio) &
        blank_to_biological_median_ratio >= 0.30,
      "MODERATE_BLANK_SIGNAL_REVIEW_REQUIRED",
      "BLANK_DETECTED_LOW_RATIO_OR_RATIO_UNAVAILABLE_REVIEW"
    )
  )
)]

nad[, identity_level :=
      "MS1 exact-mass compatibility only; no RT standard or MS/MS confirmation."]
nad[, qc_rsd_interpretation :=
      "Not estimable: no pooled QC samples in this batch."]
nad[, blank_caution :=
      "Blank RT upper-tail review pending; absence in two aligned blanks is not proof of absence from process background."]

nad_out <- as.data.frame(nad)
write_csv_safe(
  nad_out,
  file.path(
    OUT_DIR,
    "03_NAD_CANDIDATE_PRIORITIZATION",
    "FIG1_NAD_PATHWAY_CANDIDATES_TIERED.csv"
  )
)

# Aggregate to unique XCMS features, preserving compound/isomer ambiguity.
candidate_feature_summary <- nad[, {
  best_i <- which.min(abs_ppm_error)
  best_abs <- abs_ppm_error[best_i]
  bio_n <- max(n_biological_detected, na.rm = TRUE)
  bio_frac <- max(biological_detection_fraction, na.rm = TRUE)
  blank_n <- max(n_blank_detected, na.rm = TRUE)
  ambiguity_n <- max(
    ifelse(is.na(n_distinct_compound_candidates_for_feature), 1,
           n_distinct_compound_candidates_for_feature),
    na.rm = TRUE
  )

  priority <- if (bio_n == 0) {
    "HOLD_NO_BIOLOGICAL_DETECTION"
  } else if (!is.finite(bio_frac) || bio_frac < BIO_PREVALENCE_THRESHOLD) {
    "HOLD_LOW_BIOLOGICAL_PREVALENCE"
  } else if (best_abs <= MASS_TOLERANCE_TIER1_PPM) {
    "TIER_1_HIGH_MASS_ACCURACY_AND_PREVALENCE"
  } else if (best_abs <= MASS_TOLERANCE_TIER2_PPM) {
    "TIER_2_INTERMEDIATE_MASS_ACCURACY"
  } else if (best_abs <= MASS_TOLERANCE_TIER3_PPM) {
    "TIER_3_EXPLORATORY_MASS_MATCH"
  } else {
    "NOT_PRIORITIZED_MASS_ERROR_GT_20_PPM"
  }

  data.frame(
    compound_candidates = collapse_unique(compound),
    formula_candidates = collapse_unique(formula),
    pathway_candidates = collapse_unique(pathway),
    adducts = collapse_unique(adduct),
    observed_mz = observed_mz[best_i],
    observed_rt_seconds = observed_rt_seconds[best_i],
    best_signed_ppm_error = ppm_error[best_i],
    best_abs_ppm_error = best_abs,
    n_compound_candidates = ambiguity_n,
    isomer_or_compound_ambiguity = ambiguity_n > 1,
    n_biological_detected = bio_n,
    biological_detection_fraction = bio_frac,
    n_blank_detected = blank_n,
    blank_to_biological_median_ratio = suppressWarnings(
      min(blank_to_biological_median_ratio, na.rm = TRUE)
    ),
    prioritization_tier = priority,
    blank_review_status = if (blank_n == 0) {
      "NOT_DETECTED_IN_TWO_BLANKS_BUT_BLANK_RT_REVIEW_PENDING"
    } else {
      "BLANK_SIGNAL_PRESENT_OR_REQUIRES_REVIEW"
    },
    stringsAsFactors = FALSE
  )
}, by = feature_id]

candidate_feature_summary[
  !is.finite(blank_to_biological_median_ratio),
  blank_to_biological_median_ratio := NA_real_
]

write_csv_safe(
  candidate_feature_summary,
  file.path(
    OUT_DIR,
    "03_NAD_CANDIDATE_PRIORITIZATION",
    "FIG1_NAD_UNIQUE_FEATURE_PRIORITY_SUMMARY.csv"
  )
)

# Compound-level summary; isomers remain separate candidate names.
compound_summary <- nad[, {
  stable <- biological_prevalence_ok
  data.frame(
    n_match_rows = .N,
    n_unique_features = data.table::uniqueN(feature_id),
    n_tier1_unique_features = data.table::uniqueN(
      feature_id[abs_ppm_error <= MASS_TOLERANCE_TIER1_PPM & stable]
    ),
    n_tier2_unique_features = data.table::uniqueN(
      feature_id[
        abs_ppm_error > MASS_TOLERANCE_TIER1_PPM &
          abs_ppm_error <= MASS_TOLERANCE_TIER2_PPM & stable
      ]
    ),
    n_tier3_unique_features = data.table::uniqueN(
      feature_id[
        abs_ppm_error > MASS_TOLERANCE_TIER2_PPM &
          abs_ppm_error <= MASS_TOLERANCE_TIER3_PPM & stable
      ]
    ),
    best_abs_ppm_error = min(abs_ppm_error, na.rm = TRUE),
    observed_adducts = collapse_unique(adduct),
    n_features_with_blank_detection = data.table::uniqueN(
      feature_id[n_blank_detected > 0]
    ),
    n_ambiguous_features = data.table::uniqueN(
      feature_id[isomer_or_compound_ambiguity]
    ),
    stringsAsFactors = FALSE
  )
}, by = .(compound, formula, pathway, role)]

write_csv_safe(
  compound_summary,
  file.path(
    OUT_DIR,
    "03_NAD_CANDIDATE_PRIORITIZATION",
    "FIG1_NAD_COMPOUND_LEVEL_PRIORITY_SUMMARY.csv"
  )
)

# Core NAD pool/salvage/redox candidates are highlighted separately.
core_compounds <- c(
  "NAD+", "NADH", "NADP+", "NADPH", "NMN", "NR", "NAM",
  "N1-Methylnicotinamide",
  "N1-Methyl-2-pyridone-5-carboxamide",
  "N1-Methyl-4-pyridone-3-carboxamide"
)

core_candidates <- nad[
  compound %in% core_compounds
]
write_csv_safe(
  as.data.frame(core_candidates),
  file.path(
    OUT_DIR,
    "03_NAD_CANDIDATE_PRIORITIZATION",
    "FIG1_NAD_CORE_PATHWAY_CANDIDATES.csv"
  )
)

# Isomer/compound ambiguity is explicitly exported, not resolved by MS1.
ambiguity_table <- nad[
  isomer_or_compound_ambiguity == TRUE
]
write_csv_safe(
  as.data.frame(ambiguity_table),
  file.path(
    OUT_DIR,
    "03_NAD_CANDIDATE_PRIORITIZATION",
    "FIG1_NAD_ISOMER_AMBIGUITIES.csv"
  )
)

# ====================== 8. ADDUCT CO-ELUTION REVIEW ========================

pair_source <- nad[
  abs_ppm_error <= MASS_TOLERANCE_TIER2_PPM &
    biological_prevalence_ok == TRUE &
    n_biological_detected >= 16
]

pair_source <- unique(
  pair_source[, .(
    compound,
    feature_id,
    adduct,
    observed_mz,
    observed_rt_seconds,
    ppm_error,
    biological_detection_fraction,
    n_blank_detected,
    isomer_or_compound_ambiguity
  )],
  by = c("compound", "feature_id", "adduct")
)

pair_rows <- list()
pair_counter <- 0L

for (cmp in unique(pair_source$compound)) {
  d <- pair_source[compound == cmp]
  if (nrow(d) < 2L) next

  cmb <- utils::combn(seq_len(nrow(d)), 2, simplify = FALSE)

  for (ij in cmb) {
    a <- d[ij[1], ]
    b <- d[ij[2], ]

    if (identical(as.character(a$adduct), as.character(b$adduct))) next

    adduct_set <- sort(c(as.character(a$adduct), as.character(b$adduct)))
    is_h_na_pair <- identical(adduct_set, sort(c("[M+H]+", "[M+Na]+")))
    if (!is_h_na_pair) next

    rt_delta <- abs(
      as.numeric(a$observed_rt_seconds) -
        as.numeric(b$observed_rt_seconds)
    )
    if (!is.finite(rt_delta) ||
        rt_delta > ADDUCT_COELUTION_RT_TOLERANCE_SECONDS) next

    mz_delta <- abs(
      as.numeric(a$observed_mz) -
        as.numeric(b$observed_mz)
    )

    pair_counter <- pair_counter + 1L
    pair_rows[[pair_counter]] <- data.frame(
      compound = cmp,
      feature_id_1 = as.character(a$feature_id),
      adduct_1 = as.character(a$adduct),
      observed_mz_1 = as.numeric(a$observed_mz),
      ppm_error_1 = as.numeric(a$ppm_error),
      rt_seconds_1 = as.numeric(a$observed_rt_seconds),
      feature_id_2 = as.character(b$feature_id),
      adduct_2 = as.character(b$adduct),
      observed_mz_2 = as.numeric(b$observed_mz),
      ppm_error_2 = as.numeric(b$ppm_error),
      rt_seconds_2 = as.numeric(b$observed_rt_seconds),
      rt_difference_seconds = rt_delta,
      observed_mz_difference_da = mz_delta,
      expected_na_h_difference_da = EXPECTED_NA_H_DELTA_DA,
      na_h_mass_difference_error_ppm =
        (mz_delta - EXPECTED_NA_H_DELTA_DA) /
        EXPECTED_NA_H_DELTA_DA * 1e6,
      interpretation =
        "Potential co-eluting [M+H]+/[M+Na]+ feature pair; supportive only, not confirmatory identification.",
      stringsAsFactors = FALSE
    )
  }
}

if (length(pair_rows) > 0L) {
  adduct_pairs <- do.call(rbind, pair_rows)
} else {
  adduct_pairs <- data.frame(
    compound = character(0),
    feature_id_1 = character(0),
    adduct_1 = character(0),
    observed_mz_1 = numeric(0),
    ppm_error_1 = numeric(0),
    rt_seconds_1 = numeric(0),
    feature_id_2 = character(0),
    adduct_2 = character(0),
    observed_mz_2 = numeric(0),
    ppm_error_2 = numeric(0),
    rt_seconds_2 = numeric(0),
    rt_difference_seconds = numeric(0),
    observed_mz_difference_da = numeric(0),
    expected_na_h_difference_da = numeric(0),
    na_h_mass_difference_error_ppm = numeric(0),
    interpretation = character(0),
    stringsAsFactors = FALSE
  )
}

write_csv_safe(
  adduct_pairs,
  file.path(
    OUT_DIR,
    "03_NAD_CANDIDATE_PRIORITIZATION",
    "FIG1_NAD_POTENTIAL_ADDUCT_COELUTION_PAIRS.csv"
  )
)

# ====================== 9. CANDIDATE INTENSITY MATRIX ======================

eligible_feature_ids <- candidate_feature_summary$feature_id[
  candidate_feature_summary$prioritization_tier %in% c(
    "TIER_1_HIGH_MASS_ACCURACY_AND_PREVALENCE",
    "TIER_2_INTERMEDIATE_MASS_ACCURACY",
    "TIER_3_EXPLORATORY_MASS_MATCH"
  )
]

eligible_feature_ids <- intersect(
  unique(eligible_feature_ids),
  colnames(aligned_matrix)
)

candidate_intensity_matrix <- aligned_matrix[
  ,
  eligible_feature_ids,
  drop = FALSE
]

saveRDS(
  candidate_intensity_matrix,
  file.path(
    OUT_DIR,
    "04_NAD_CANDIDATE_INTENSITIES",
    "FIG1_NAD_PRIORITIZED_FEATURE_INTENSITY_MATRIX.rds"
  )
)

candidate_intensity_df <- data.frame(
  sample_id = rownames(candidate_intensity_matrix),
  candidate_intensity_matrix,
  check.names = FALSE,
  stringsAsFactors = FALSE
)
write_csv_safe(
  candidate_intensity_df,
  file.path(
    OUT_DIR,
    "04_NAD_CANDIDATE_INTENSITIES",
    "FIG1_NAD_PRIORITIZED_FEATURE_INTENSITY_MATRIX.csv"
  )
)

# Long-format intensity table, useful for plotting and downstream models.
if (ncol(candidate_intensity_matrix) > 0L) {
  long_dt <- data.table::as.data.table(candidate_intensity_matrix)
  long_dt[, sample_id := rownames(candidate_intensity_matrix)]
  data.table::setcolorder(
    long_dt,
    c("sample_id", setdiff(names(long_dt), "sample_id"))
  )
  long_dt <- data.table::melt(
    long_dt,
    id.vars = "sample_id",
    variable.name = "feature_id",
    value.name = "intensity",
    variable.factor = FALSE
  )
  write_csv_safe(
    long_dt,
    file.path(
      OUT_DIR,
      "04_NAD_CANDIDATE_INTENSITIES",
      "FIG1_NAD_PRIORITIZED_FEATURE_INTENSITIES_LONG.csv"
    )
  )
}

# ============================== 10. SUMMARY ===============================

n_tier1_rows <- sum(
  nad$prioritization_tier ==
    "TIER_1_HIGH_MASS_ACCURACY_AND_PREVALENCE",
  na.rm = TRUE
)
n_tier2_rows <- sum(
  nad$prioritization_tier ==
    "TIER_2_INTERMEDIATE_MASS_ACCURACY",
  na.rm = TRUE
)
n_tier3_rows <- sum(
  nad$prioritization_tier ==
    "TIER_3_EXPLORATORY_MASS_MATCH",
  na.rm = TRUE
)
n_hold_no_bio <- sum(
  nad$prioritization_tier == "HOLD_NO_BIOLOGICAL_DETECTION",
  na.rm = TRUE
)
n_ambiguous_features <- data.table::uniqueN(
  nad$feature_id[nad$isomer_or_compound_ambiguity]
)

stage_summary <- data.frame(
  stage = "Stage1_3_2_2_1_3_Blank_Alignment_Robustness_and_NAD_Candidate_Prioritization",
  n_samples = nrow(aligned_matrix),
  n_features_aligned = ncol(aligned_matrix),
  n_biological_samples = sum(!grepl("^Blank", rownames(aligned_matrix), ignore.case = TRUE)),
  n_blank_samples = sum(grepl("^Blank", rownames(aligned_matrix), ignore.case = TRUE)),
  n_rt_blank_review_flags = sum(
    grepl("REVIEW_REQUIRED", rt$rt_review_flag)
  ),
  n_nad_match_rows = nrow(nad),
  n_nad_unique_features = data.table::uniqueN(nad$feature_id),
  n_nad_tier1_rows = n_tier1_rows,
  n_nad_tier2_rows = n_tier2_rows,
  n_nad_tier3_rows = n_tier3_rows,
  n_nad_hold_no_biological_detection = n_hold_no_bio,
  n_nad_ambiguous_features = n_ambiguous_features,
  n_potential_adduct_coelution_pairs = nrow(adduct_pairs),
  n_prioritized_intensity_features = ncol(candidate_intensity_matrix),
  pooled_qc_present = FALSE,
  qc_rsd_estimable = FALSE,
  differential_testing_performed = FALSE,
  feature_deletion_performed = FALSE,
  stringsAsFactors = FALSE
)

write_csv_safe(
  stage_summary,
  file.path(
    OUT_DIR,
    "05_REPORT",
    "FIG1_STAGE13_SUMMARY.csv"
  )
)

# ============================== 11. REPORT ================================

aligned_summary <- aligned_blank_qc$summary

report_lines <- c(
  "Stage 1.3.2.2.1.3 - Blank Alignment Robustness and NAD Candidate Prioritization",
  paste0("Completed: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  "",
  "INPUT",
  paste0("Aligned matrix: ", CURRENT_MATRIX_FILE),
  paste0("Previous unaligned matrix available: ", unaligned_available),
  paste0("Aligned samples: ", nrow(aligned_matrix)),
  paste0("Aligned features: ", ncol(aligned_matrix)),
  "",
  "RT ALIGNMENT ROBUSTNESS",
  paste0("Biological median Q95 absolute RT shift (s): ", round(bio_q95_median, 4)),
  paste0("Biological Q95 shift MAD (s): ", round(bio_q95_mad, 4)),
  paste0("Operational Q95 review limit (s): ", round(q95_review_limit, 4)),
  paste0("Blank samples flagged for review: ", sum(grepl("REVIEW_REQUIRED", rt$rt_review_flag))),
  "Interpretation: Blank upper-tail RT shifts require review. This does not establish global RT alignment failure and does not justify automatic deletion or realignment.",
  "",
  "BLANK SCREEN - ALIGNED MATRIX",
  paste0("Overall missingness (%): ", round(aligned_summary$overall_missing_percent, 3)),
  paste0("Biological-only missingness (%): ", round(aligned_summary$biological_missing_percent, 3)),
  paste0("Blank-only features: ", aligned_summary$n_blank_only_features),
  paste0("Features detected in any blank: ", aligned_summary$n_features_detected_in_any_blank),
  paste0("Features detected in both blanks: ", aligned_summary$n_features_detected_in_both_blanks),
  paste0("High blank ratio >=1: ", aligned_summary$n_high_blank_ratio_ge1),
  paste0("Moderate blank ratio 0.30-1: ", aligned_summary$n_moderate_blank_ratio_0_30_to_1),
  "",
  "NAD/PATHWAY MS1 CANDIDATE PRIORITIZATION",
  paste0("Candidate match rows: ", nrow(nad)),
  paste0("Unique XCMS candidate features: ", data.table::uniqueN(nad$feature_id)),
  paste0("Tier 1 rows (absolute ppm <=5; prevalence >=80%): ", n_tier1_rows),
  paste0("Tier 2 rows (absolute ppm <=10; prevalence >=80%): ", n_tier2_rows),
  paste0("Tier 3 rows (absolute ppm <=20; prevalence >=80%): ", n_tier3_rows),
  paste0("Rows held for no biological detection: ", n_hold_no_bio),
  paste0("Features with compound/isomer ambiguity: ", n_ambiguous_features),
  paste0("Potential [M+H]+/[M+Na]+ co-elution pairs: ", nrow(adduct_pairs)),
  paste0("Features in prioritized intensity matrix: ", ncol(candidate_intensity_matrix)),
  "",
  "LIMITATIONS",
  "1. Blank subtype is not specified in the original source README; metadata only labels the files as Blank.",
  "2. The two Blank RT shift distributions have an upper-tail review flag. Aligned blank ratios are provisional.",
  "3. Pre/post feature IDs are not assumed to map one-to-one after regrouping; only batch-level blank summaries are compared.",
  "4. No pooled QC samples are present; pooled-QC RSD cannot be estimated.",
  "5. NAD/pathway annotations are MS1 exact-mass compatibility candidates only. No RT standard or MS/MS confirmation is available in this stage.",
  "6. Potential adduct co-elution is supportive evidence only and does not establish compound identity.",
  "7. Isomeric compounds remain unresolved where they share an exact mass.",
  "8. No feature is deleted, no imputation is performed, and no Young-vs-Old differential testing is performed.",
  "9. No absolute concentration, NAD+/NADH ratio, or metabolic flux is inferred."
)

writeLines(
  report_lines,
  con = file.path(
    OUT_DIR,
    "05_REPORT",
    "FIG1_STAGE13_FINAL_REPORT.txt"
  ),
  useBytes = TRUE
)

# =========================== 12. FILE MANIFEST =============================

manifest_files <- list.files(
  OUT_DIR,
  recursive = TRUE,
  full.names = TRUE,
  include.dirs = FALSE
)
manifest_files <- manifest_files[
  !grepl("OUTPUT_FILE_MANIFEST.csv$", manifest_files)
]

if (length(manifest_files) > 0L) {
  fi <- file.info(manifest_files)
  manifest <- data.frame(
    relative_path = substring(
      manifest_files,
      nchar(OUT_DIR) + 2L
    ),
    size_bytes = fi$size,
    size_mb = round(fi$size / 1024^2, 4),
    modified = as.character(fi$mtime),
    stringsAsFactors = FALSE
  )
  write_csv_safe(
    manifest,
    file.path(
      OUT_DIR,
      "05_REPORT",
      "OUTPUT_FILE_MANIFEST.csv"
    )
  )
}

capture.output(
  sessionInfo(),
  file = file.path(
    OUT_DIR,
    "05_REPORT",
    "R_SESSION_INFO.txt"
  )
)

log_msg(
  "STAGE COMPLETED | aligned features=", ncol(aligned_matrix),
  " | NAD rows=", nrow(nad),
  " | Tier1=", n_tier1_rows,
  " | Tier2=", n_tier2_rows,
  " | Tier3=", n_tier3_rows,
  " | adduct pairs=", nrow(adduct_pairs)
)
log_msg("No raw-file import or XCMS peak processing was performed.")
log_msg("No feature deletion, imputation, or age-group differential testing was performed.")
log_msg("Output directory: ", OUT_DIR)

cat("\n")
cat("STAGE 1.3.2.2.1.3 COMPLETED\n")
cat("Output directory:\n", OUT_DIR, "\n")
cat("Key report:\n")
cat(
  file.path(
    OUT_DIR,
    "05_REPORT",
    "FIG1_STAGE13_FINAL_REPORT.txt"
  ),
  "\n"
)
###############################################################################
# END
###############################################################################
