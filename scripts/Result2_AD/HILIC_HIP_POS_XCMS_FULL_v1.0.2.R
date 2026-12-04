###############################################################################
# HILIC_HIP_POS_XCMS_FULL_v1.0.1.R (local-timezone validation hotfix)
#
# Complete, checkpointed HILIC-HIP-positive workflow for 36 mzXML files.
# Version 1.0.1 hotfix:
#   - file modification times are parsed in the same local timezone used by
#     the original pilot/audit scripts (no forced Asia/Shanghai conversion).
#   - pilot file size/time is cross-checked against both scan audit and current
#     raw file before reusing the five existing pilot peak tables.
#
# Prepared for the user's verified environment:
#   R 4.6.1
#   xcms 4.10.1
#   MSnbase 2.38.1
#   BiocParallel 1.46.0
#
# INPUTS (already audited; no download or re-audit package required):
#   16_HILIC_HIP_POS_SCAN_HEADER_AUDIT_v1_0/
#       INPUT_MAPPING_SNAPSHOT.csv
#       SCAN_HEADER_FILE_SUMMARY.csv
#       01_SCAN_HEADERS_BY_FILE/*__SCAN_HEADERS.csv
#   17_HILIC_HIP_POS_XCMS_PILOT_v1_0/
#       XCMS_PILOT_PEAK_DETECTION_SUMMARY.csv
#       01_PEAK_TABLES/*__CENTWAVE_PEAKS.csv
#
# DESIGN:
#   PHASE 1: PEAK_DETECTION
#     - Reuses the five completed pilot peak tables (no repeat centWave).
#     - Reconstructs valid per-sample XCMSnExp containers from those tables.
#     - Processes only the remaining 31 raw files, serially.
#     - At most five raw files per R session; checkpoint after each file.
#     - Saves one XCMSnExp RDS and one peak table per sample.
#
#   PHASE 2: ALIGN_GROUP
#     - Combines the 36 per-sample XCMSnExp objects with c().
#     - Optional Obiwarp alignment (OFF by default; see RT audit rationale).
#     - Groups chromatographic peaks across samples using PeakDensityParam.
#     - Exports the raw-detection feature matrix and feature definitions.
#
#   PHASE 3: GAP_FILL_EXPORT
#     - Optional, separate gap filling using ChromPeakAreaParam.
#     - Exports a distinct gap-filled matrix; raw-detection matrix is preserved.
#     - Calculates descriptive QC detection/RSD metrics; does not filter features.
#
# EXPLICITLY NOT DONE:
#   - No MS2 processing (the audited files are MS1-only).
#   - No metabolite identification or NAD+ identity confirmation.
#   - No differential statistics, pathway enrichment, normalization, batch
#     correction, blank subtraction, or automatic feature exclusion.
#   - No parallel processing.
#
# IMPORTANT:
#   Run one phase at a time by changing RUN_PHASE below.
#   The default phase is PEAK_DETECTION. Source the script repeatedly until
#   the 36/36 checkpoint is complete. Each run processes at most five files.
###############################################################################

options(stringsAsFactors = FALSE, scipen = 999)
options(BiocParallel.progressbar = FALSE)

# =============================== USER SETTINGS ================================

PROJECT_ROOT <- "@AD8_ROOT@"

REPAIR_DIR <- file.path(
  PROJECT_ROOT,
  "Result2_AD_Global_Metabolic_Remodeling",
  "Stage1_3_2_2_1_Raw_MS_Processing_and_NAD_Targeted_Recovery_v1_2_3_ADMODEL_REPAIR"
)

AUDIT_DIR <- file.path(REPAIR_DIR, "16_HILIC_HIP_POS_SCAN_HEADER_AUDIT_v1_0")
PILOT_DIR <- file.path(REPAIR_DIR, "17_HILIC_HIP_POS_XCMS_PILOT_v1_0")
OUT_DIR <- file.path(REPAIR_DIR, "18_HILIC_HIP_POS_XCMS_FULL_v1_0")

# Change this value only when moving to the next phase:
# "PEAK_DETECTION"  -> process remaining raw files in batches of five
# "ALIGN_GROUP"     -> combine all 36 XCMSnExp objects and define features
# "GAP_FILL_EXPORT" -> fill missing peak areas and export final matrices
RUN_PHASE <- "PEAK_DETECTION"

# Hard runtime guardrails for the raw-file phase.
MAX_FILES_PER_RUN <- 5L
MAX_RUN_MINUTES <- 18
STOP_AFTER_FIRST_FILE_ERROR <- TRUE

# Reuse the five completed pilot peak tables. Do not set FALSE unless the
# pilot outputs are unavailable or have failed validation.
REUSE_FIVE_PILOT_PEAK_TABLES <- TRUE

# Retention-time alignment is optional. The scan-header audit showed that
# same-index scan RT differences across files were small (max about 3.5 sec),
# while the pilot median chromatographic peak width was about 8.6 sec.
# Therefore, raw RT grouping is the default; Obiwarp is available if later
# peak-level diagnostics show a need for alignment.
DO_OBIWARP_ALIGNMENT <- FALSE
OBIWARP_BIN_SIZE <- 0.6

# CentWave settings: exactly the settings that passed the five-file pilot.
CW_PARAMS <- list(
  ppm = 15,
  peakwidth = c(5, 30),
  snthresh = 10,
  prefilter = c(3, 100),
  mzCenterFun = "wMean",
  integrate = 1L,
  mzdiff = -0.001,
  fitgauss = FALSE,
  noise = 0,
  verboseColumns = FALSE,
  firstBaselineCheck = TRUE,
  extendLengthMSW = FALSE
)

CENTWAVE_PARAMETER_ID <- paste0(
  "centWave_ppm", CW_PARAMS$ppm,
  "_pw", CW_PARAMS$peakwidth[1], "-", CW_PARAMS$peakwidth[2],
  "_sn", CW_PARAMS$snthresh,
  "_prefilter", CW_PARAMS$prefilter[1], "-", CW_PARAMS$prefilter[2],
  "_HILIC_HIP_POS_FULL_v1.0"
)

# Cross-sample peak-density grouping parameters.
# These are explicit starting parameters for this HILIC dataset, not
# statistically optimized values. The grouped feature count and QC metrics
# must be reviewed before downstream biological inference.
GROUP_PARAMS <- list(
  bw = 10,
  minFraction = 0.50,
  minSamples = 2L,
  binSize = 0.005,
  ppm = 10,
  maxFeatures = 50,
  rtCenterFun = "median"
)
GROUP_PARAMETER_ID <- paste0(
  "PeakDensity_bw", GROUP_PARAMS$bw,
  "_minFrac", GROUP_PARAMS$minFraction,
  "_minSamples", GROUP_PARAMS$minSamples,
  "_bin", GROUP_PARAMS$binSize,
  "_ppm", GROUP_PARAMS$ppm,
  "_v1.0"
)

# Gap filling is a separate phase. The minimum m/z width of 10 ppm is used
# with ChromPeakAreaParam; this is not the same as calling all missing values
# true positives. No-signal regions remain NA.
GAP_FILL_MIN_MZ_WIDTH_PPM <- 10

PILOT_SAMPLE_CODES <- c("HIP_10", "HIP_1", "HIP_23", "HIP_17", "HIP_QC_1")
EXPECTED_FILES <- 36L
EXPECTED_BIOLOGICAL <- 30L
EXPECTED_QC <- 6L

# ================================ OUTPUT PATHS ================================

SAMPLE_OBJECT_DIR <- file.path(OUT_DIR, "01_SAMPLE_XCMS_OBJECTS")
PEAK_TABLE_DIR <- file.path(OUT_DIR, "02_PEAK_TABLES")
COMBINED_DIR <- file.path(OUT_DIR, "03_COMBINED_OBJECTS")
FEATURE_DIR <- file.path(OUT_DIR, "04_FEATURE_TABLES")
QC_DIR <- file.path(OUT_DIR, "05_QC")
LOG_DIR <- file.path(OUT_DIR, "00_LOGS")

for (d in c(
  OUT_DIR, SAMPLE_OBJECT_DIR, PEAK_TABLE_DIR, COMBINED_DIR,
  FEATURE_DIR, QC_DIR, LOG_DIR
)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

LOG_FILE <- file.path(LOG_DIR, "HILIC_HIP_POS_XCMS_FULL_RUN_LOG.txt")
CHECKPOINT_FILE <- file.path(OUT_DIR, "PEAK_DETECTION_CHECKPOINT.csv")
PEAK_SUMMARY_FILE <- file.path(OUT_DIR, "PEAK_DETECTION_36_FILE_SUMMARY.csv")

COMBINED_RDS <- file.path(COMBINED_DIR, "HILIC_HIP_POS_ALL36_COMBINED.rds")
ALIGNED_RDS <- file.path(COMBINED_DIR, "HILIC_HIP_POS_ALL36_ALIGNED.rds")
GROUPED_RDS <- file.path(
  COMBINED_DIR,
  if (DO_OBIWARP_ALIGNMENT) {
    "HILIC_HIP_POS_ALL36_GROUPED_OBIWARP.rds"
  } else {
    "HILIC_HIP_POS_ALL36_GROUPED_RAWRT.rds"
  }
)
GAPFILLED_RDS <- file.path(
  COMBINED_DIR,
  if (DO_OBIWARP_ALIGNMENT) {
    "HILIC_HIP_POS_ALL36_GAPFILLED_OBIWARP.rds"
  } else {
    "HILIC_HIP_POS_ALL36_GAPFILLED_RAWRT.rds"
  }
)

# ================================ UTILITIES ===================================

suppressPackageStartupMessages({
  if (!requireNamespace("data.table", quietly = TRUE)) {
    stop("Package 'data.table' is required. Install it before running.")
  }
})
library(data.table)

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

safe_num <- function(x) suppressWarnings(as.numeric(as.character(x)))

# IMPORTANT HOTFIX v1.0.1:
# The original pilot and scan-audit scripts saved file.info()$mtime via
# as.character(), which uses the Windows/R local timezone. Do NOT force
# Asia/Shanghai when formatting or parsing these saved timestamps.
format_mtime <- function(path) {
  fi <- file.info(path)
  if (!nrow(fi) || is.na(fi$mtime[1])) return(NA_character_)
  as.character(fi$mtime[1])
}

# Compare the original wall-clock timestamp strings.
# fread() can infer a CSV timestamp as POSIXct (often UTC) while file.info()
# produces a local-time character string. Mixing these classes can create
# a false timezone mismatch even when the displayed timestamps are identical.
# All historical mtime columns are therefore forced to character below.
same_mtime <- function(a, b, tolerance_sec = 2.0) {
  normalise_wallclock <- function(x) {
    if (inherits(x, "POSIXt")) {
      # Defensive fallback only. Normal execution reads CSV mtime as character.
      return(format(
        x,
        format = "%Y-%m-%d %H:%M:%OS6",
        tz = Sys.timezone()
      ))
    }
    if (length(x) != 1L || is.na(x)) return(NA_character_)
    trimws(as.character(x))
  }

  aa <- normalise_wallclock(a)
  bb <- normalise_wallclock(b)
  if (is.na(aa) || is.na(bb) || !nzchar(aa) || !nzchar(bb)) return(FALSE)

  # The audit and pilot were generated from the same Windows file.info()
  # wall-clock value. Exact string equality avoids timezone reinterpretation.
  identical(aa, bb)
}

safe_peak_stem <- function(file_name) {
  gsub("[^A-Za-z0-9_-]", "_",
       sub("\\.mzXML$", "", file_name, ignore.case = TRUE))
}

make_sample_group <- function(sample_type, genotype, age_months) {
  if (tolower(sample_type) == "qc") return("QC")
  paste0(genotype, "_", format(as.numeric(age_months), trim = TRUE), "M")
}

matrix_to_dt <- function(mat, sample_codes) {
  mat <- as.matrix(mat)
  if (ncol(mat) != length(sample_codes)) {
    stop("Feature matrix columns do not match the 36-sample manifest.")
  }
  out <- data.table(feature_id = rownames(mat))
  for (j in seq_along(sample_codes)) {
    out[[sample_codes[j]]] <- as.numeric(mat[, j])
  }
  out
}

# ================================ PACKAGE CHECK ===============================

required_packages <- c(
  "xcms", "MSnbase", "BiocParallel", "Biobase", "S4Vectors"
)
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages)) {
  stop(
    "Missing required packages: ", paste(missing_packages, collapse = ", "),
    ". No mzXML file has been opened."
  )
}

R_VERSION <- as.character(getRversion())
XCMS_VERSION <- as.character(utils::packageVersion("xcms"))
MSNBASE_VERSION <- as.character(utils::packageVersion("MSnbase"))
BPP_VERSION <- as.character(utils::packageVersion("BiocParallel"))

if (!startsWith(XCMS_VERSION, "4.10")) {
  stop(
    "This script was prepared for xcms 4.10.1; current version is ",
    XCMS_VERSION, ". No raw file has been opened."
  )
}
if (!startsWith(R_VERSION, "4.6")) {
  stop(
    "This script was prepared for R 4.6.1; current version is ",
    R_VERSION, ". No raw file has been opened."
  )
}

# Force serial execution even if the global R session previously registered
# a multicore or snow backend.
BiocParallel::register(BiocParallel::SerialParam(progressbar = FALSE))

log_msg(
  "Start phase=", RUN_PHASE,
  " | R=", R_VERSION,
  " | xcms=", XCMS_VERSION,
  " | MSnbase=", MSNBASE_VERSION,
  " | BiocParallel=", BPP_VERSION
)

# ================================ INPUT AUDIT =================================

MAPPING_FILE <- file.path(AUDIT_DIR, "INPUT_MAPPING_SNAPSHOT.csv")
SCAN_SUMMARY_FILE <- file.path(AUDIT_DIR, "SCAN_HEADER_FILE_SUMMARY.csv")
PILOT_SUMMARY_FILE <- file.path(PILOT_DIR, "XCMS_PILOT_PEAK_DETECTION_SUMMARY.csv")

required_files <- c(MAPPING_FILE, SCAN_SUMMARY_FILE, PILOT_SUMMARY_FILE)
missing_required <- required_files[!file.exists(required_files)]
if (length(missing_required)) {
  stop(
    "Required audit/pilot files are missing:\n",
    paste(missing_required, collapse = "\n"),
    "\nNo raw mzXML file has been opened."
  )
}

mapping <- fread(MAPPING_FILE, data.table = TRUE, fill = TRUE)

# IMPORTANT: do not let fread auto-convert historical wall-clock timestamps
# to POSIXct. They must remain the exact character strings written by the
# original Windows audit/pilot scripts.
scan_summary <- fread(
  SCAN_SUMMARY_FILE,
  data.table = TRUE,
  fill = TRUE,
  colClasses = list(character = "file_mtime")
)
pilot_summary <- fread(
  PILOT_SUMMARY_FILE,
  data.table = TRUE,
  fill = TRUE,
  colClasses = list(character = "file_mtime")
)

required_mapping_cols <- c(
  "file_path", "file_name", "sample_code", "sample_type_workbook",
  "genotype", "age_months", "sex", "final_polarity", "mapping_status",
  "current_size_bytes"
)
required_scan_cols <- c(
  "file_name", "sample_code", "read_status", "file_assessment",
  "file_size_bytes", "file_mtime", "n_ms1", "n_ms2",
  "scan_header_polarity_values", "scan_header_csv"
)
required_pilot_cols <- c(
  "sample_code", "file_name", "file_size_bytes", "file_mtime",
  "parameter_id", "status", "n_chromatographic_peaks",
  "peak_table_csv"
)

miss_map <- setdiff(required_mapping_cols, names(mapping))
miss_scan <- setdiff(required_scan_cols, names(scan_summary))
miss_pilot <- setdiff(required_pilot_cols, names(pilot_summary))
if (length(miss_map) || length(miss_scan) || length(miss_pilot)) {
  stop(
    "Input schema mismatch. Missing mapping columns: ",
    paste(miss_map, collapse = ", "),
    "; scan-summary columns: ", paste(miss_scan, collapse = ", "),
    "; pilot-summary columns: ", paste(miss_pilot, collapse = ", "),
    ". No raw mzXML file has been opened."
  )
}

mapping[, file_path := normalizePath(file_path, winslash = "/", mustWork = FALSE)]
mapping[, sample_code := as.character(sample_code)]
scan_summary[, sample_code := as.character(sample_code)]
pilot_summary[, sample_code := as.character(sample_code)]

if (nrow(mapping) != EXPECTED_FILES ||
    uniqueN(mapping$file_path) != EXPECTED_FILES ||
    uniqueN(mapping$file_name) != EXPECTED_FILES ||
    uniqueN(mapping$sample_code) != EXPECTED_FILES) {
  stop("The validated mapping does not contain 36 unique files/samples.")
}

mapping[, sample_type := as.character(sample_type_workbook)]
mapping[, sample_group := mapply(
  make_sample_group, sample_type, genotype, age_months,
  USE.NAMES = FALSE
)]
mapping[, file_size_bytes_now := as.numeric(file.info(file_path)$size)]
mapping[, file_mtime_now := vapply(file_path, format_mtime, character(1))]

if (any(!file.exists(mapping$file_path))) {
  stop("At least one of the 36 mapped raw files is missing. No processing started.")
}
if (any(mapping$file_size_bytes_now != as.numeric(mapping$current_size_bytes))) {
  stop("At least one raw file size differs from the scan-header audit snapshot.")
}
if (any(mapping$mapping_status != "MAPPED_HILIC_HIP_POS") ||
    any(tolower(mapping$final_polarity) != "positive")) {
  stop("At least one sample is not validated as HILIC-HIP-positive.")
}

n_bio <- sum(tolower(mapping$sample_type) == "biological")
n_qc <- sum(tolower(mapping$sample_type) == "qc")
if (n_bio != EXPECTED_BIOLOGICAL || n_qc != EXPECTED_QC) {
  stop(
    "Expected 30 biological + 6 QC; observed ",
    n_bio, " biological + ", n_qc, " QC."
  )
}

scan_join <- merge(
  mapping[, .(file_name, sample_code)],
  scan_summary,
  by = c("file_name", "sample_code"),
  all.x = TRUE,
  sort = FALSE
)
if (nrow(scan_join) != EXPECTED_FILES ||
    anyNA(scan_join$read_status) ||
    any(scan_join$read_status != "SUCCESS") ||
    any(scan_join$file_assessment != "PASS") ||
    any(safe_num(scan_join$n_ms1) <= 0, na.rm = TRUE) ||
    any(safe_num(scan_join$n_ms2) != 0, na.rm = TRUE) ||
    any(tolower(scan_join$scan_header_polarity_values) != "positive")) {
  stop("The 36-file scan-header audit is not fully PASS / positive / MS1-only.")
}

# Recheck the saved scan-header files for polarity, centroiding and MS level.
# This is a small metadata read (36 x ~4,200 rows), not a raw peak extraction.
for (i in seq_len(nrow(scan_join))) {
  hpath <- as.character(scan_join$scan_header_csv[i])
  if (is.na(hpath) || !file.exists(hpath)) {
    hpath <- file.path(
      AUDIT_DIR, "01_SCAN_HEADERS_BY_FILE",
      paste0(safe_peak_stem(scan_join$file_name[i]), "__SCAN_HEADERS.csv")
    )
  }
  if (!file.exists(hpath)) {
    stop("Missing scan-header CSV for ", scan_join$file_name[i])
  }
  hh <- fread(hpath, select = c("polarity", "centroided", "msLevel"),
              showProgress = FALSE)
  if (!all(safe_num(hh$polarity) == 1, na.rm = TRUE) ||
      anyNA(hh$polarity) ||
      !all(as.logical(hh$centroided) %in% TRUE) ||
      !all(safe_num(hh$msLevel) == 1, na.rm = TRUE)) {
    stop("Scan-header revalidation failed for ", scan_join$file_name[i])
  }
  rm(hh)
}
invisible(gc(FALSE))

setorder(mapping, sample_type, genotype, age_months, sample_code)
manifest <- mapping[, .(
  sample_code, file_name, file_path, sample_type,
  genotype, age_months = safe_num(age_months), sex,
  sample_group, file_size_bytes = file_size_bytes_now,
  file_mtime = file_mtime_now
)]
write_dt(manifest, file.path(OUT_DIR, "FULL36_INPUT_MANIFEST.csv"))

log_msg(
  "Preflight passed: 36 files; biological=", n_bio,
  "; QC=", n_qc, "; all scan headers positive, centroided and MS1-only."
)

# ================================ PARAMETERS ==================================

param <- do.call(xcms::CentWaveParam, CW_PARAMS)
saveRDS(param, file.path(OUT_DIR, "CENTWAVE_FULL36_PARAMETERS.rds"))
capture.output(
  list(
    parameter_id = CENTWAVE_PARAMETER_ID,
    xcms_version = XCMS_VERSION,
    R_version = R_VERSION,
    parameters = param,
    note = "Same numerical CentWave settings as the successful five-file pilot."
  ),
  file = file.path(OUT_DIR, "CENTWAVE_FULL36_PARAMETERS.txt")
)

# ================================ CHECKPOINT ==================================

if (file.exists(CHECKPOINT_FILE)) {
  checkpoint <- tryCatch(
    fread(
      CHECKPOINT_FILE,
      data.table = TRUE,
      fill = TRUE,
      colClasses = list(character = "file_mtime")
    ),
    error = function(e) data.table()
  )
} else {
  checkpoint <- data.table()
}

checkpoint_cols <- c(
  "sample_code", "file_name", "file_path", "file_size_bytes",
  "file_mtime", "parameter_id", "status", "n_peaks",
  "source", "object_rds", "peak_table_csv", "elapsed_seconds",
  "warning_messages", "error_message"
)
if (!nrow(checkpoint)) {
  checkpoint <- data.table(
    sample_code = character(),
    file_name = character(),
    file_path = character(),
    file_size_bytes = numeric(),
    file_mtime = character(),
    parameter_id = character(),
    status = character(),
    n_peaks = integer(),
    source = character(),
    object_rds = character(),
    peak_table_csv = character(),
    elapsed_seconds = numeric(),
    warning_messages = character(),
    error_message = character()
  )
}

update_checkpoint <- function(new_row) {
  if (nrow(checkpoint)) {
    checkpoint <<- checkpoint[sample_code != new_row$sample_code]
  }
  checkpoint <<- rbindlist(list(checkpoint, as.data.table(new_row)), fill = TRUE)
  setorder(checkpoint, sample_code)
  write_dt(checkpoint, CHECKPOINT_FILE)
  write_dt(checkpoint, PEAK_SUMMARY_FILE)
}

is_file_complete <- function(row) {
  if (!nrow(checkpoint)) return(FALSE)
  ix <- which(checkpoint$sample_code == row$sample_code)
  if (length(ix) != 1L) return(FALSE)
  old <- checkpoint[ix]
  old$status[1] %in% c("SUCCESS", "SUCCESS_ZERO_PEAKS", "SUCCESS_REUSED_PILOT") &&
    identical(as.character(old$parameter_id[1]), CENTWAVE_PARAMETER_ID) &&
    isTRUE(as.numeric(old$file_size_bytes[1]) == as.numeric(row$file_size_bytes)) &&
    same_mtime(old$file_mtime[1], row$file_mtime) &&
    file.exists(as.character(old$object_rds[1])) &&
    file.exists(as.character(old$peak_table_csv[1]))
}

sample_object_path <- function(sample_code) {
  file.path(SAMPLE_OBJECT_DIR, paste0(sample_code, "__XCMSnExp.rds"))
}
sample_peak_csv_path <- function(file_name) {
  file.path(PEAK_TABLE_DIR, paste0(safe_peak_stem(file_name), "__CENTWAVE_PEAKS.csv"))
}
sample_peak_rds_path <- function(file_name) {
  file.path(PEAK_TABLE_DIR, paste0(safe_peak_stem(file_name), "__CENTWAVE_PEAKS.rds"))
}

make_pdata <- function(row) {
  pd <- data.frame(
    sample_code = as.character(row$sample_code),
    sample_type = as.character(row$sample_type),
    genotype = as.character(row$genotype),
    age_months = safe_num(row$age_months),
    sex = as.character(row$sex),
    sample_group = as.character(row$sample_group),
    stringsAsFactors = FALSE,
    row.names = as.character(row$sample_code)
  )
  methods::new("AnnotatedDataFrame", data = pd)
}

# ======================== RECONSTRUCT THE FIVE PILOTS =========================

reconstruct_pilot_object <- function(row) {
  p_ix <- which(pilot_summary$sample_code == row$sample_code)
  if (length(p_ix) != 1L) {
    stop("Pilot summary does not contain exactly one record for ", row$sample_code)
  }
  ps <- pilot_summary[p_ix]

  expected_pilot_id <- paste0(
    "centWave_ppm15_pw5-30_sn10_prefilter3-100_pilot_v1.0"
  )
  if (!identical(as.character(ps$status[1]), "SUCCESS") ||
      !identical(as.character(ps$parameter_id[1]), expected_pilot_id)) {
    stop("Pilot status or parameter ID mismatch for ", row$sample_code)
  }
  # Validate the pilot against the original scan-header audit and the current
  # raw file. The audit and pilot CSVs were generated by the same R environment.
  a_ix <- which(
    scan_summary$sample_code == row$sample_code &
      scan_summary$file_name == row$file_name
  )
  if (length(a_ix) != 1L) {
    stop("Could not find exactly one scan-audit baseline for ", row$sample_code)
  }
  audit_row <- scan_summary[a_ix]

  pilot_size_ok <- isTRUE(
    as.numeric(ps$file_size_bytes[1]) == as.numeric(row$file_size_bytes)
  )
  audit_size_ok <- isTRUE(
    as.numeric(audit_row$file_size_bytes[1]) == as.numeric(row$file_size_bytes)
  )
  pilot_audit_time_ok <- same_mtime(
    ps$file_mtime[1], audit_row$file_mtime[1]
  )
  current_audit_time_ok <- same_mtime(
    row$file_mtime, audit_row$file_mtime[1]
  )

  log_msg(
    "PILOT REUSE CHECK ", row$sample_code,
    " | size pilot/current=", ps$file_size_bytes[1], "/", row$file_size_bytes,
    " | pilot_mtime=", ps$file_mtime[1],
    " | current_mtime=", row$file_mtime,
    " | audit_mtime=", audit_row$file_mtime[1],
    " | size_ok=", pilot_size_ok && audit_size_ok,
    " | pilot_audit_time_ok=", pilot_audit_time_ok,
    " | current_audit_time_ok=", current_audit_time_ok
  )

  if (!pilot_size_ok || !audit_size_ok ||
      !pilot_audit_time_ok || !current_audit_time_ok) {
    stop(
      "Pilot/raw-file integrity check failed for ", row$sample_code,
      ". Pilot size=", ps$file_size_bytes[1],
      "; current size=", row$file_size_bytes,
      "; audit size=", audit_row$file_size_bytes[1],
      "; pilot mtime=", ps$file_mtime[1],
      "; current mtime=", row$file_mtime,
      "; audit mtime=", audit_row$file_mtime[1],
      ". No pilot peaks were reused for this sample."
    )
  }

  peak_csv <- as.character(ps$peak_table_csv[1])
  if (is.na(peak_csv) || !file.exists(peak_csv)) {
    peak_csv <- file.path(
      PILOT_DIR, "01_PEAK_TABLES",
      paste0(safe_peak_stem(row$file_name), "__CENTWAVE_PEAKS.csv")
    )
  }
  if (!file.exists(peak_csv)) {
    stop("Pilot peak table CSV is missing for ", row$sample_code, ": ", peak_csv)
  }

  pk <- fread(peak_csv, data.table = TRUE)
  needed_peak_cols <- c(
    "peak_id", "mz", "mzmin", "mzmax", "rt", "rtmin", "rtmax",
    "into", "intb", "maxo", "sn", "sample"
  )
  missing_peak_cols <- setdiff(needed_peak_cols, names(pk))
  if (length(missing_peak_cols)) {
    stop("Pilot peak table lacks columns: ",
         paste(missing_peak_cols, collapse = ", "))
  }
  if (nrow(pk) != as.integer(ps$n_chromatographic_peaks[1])) {
    stop("Pilot peak count does not match the pilot summary for ", row$sample_code)
  }
  if (any(safe_num(pk$sample) != 1, na.rm = TRUE)) {
    stop("Pilot peak table has unexpected sample indices for ", row$sample_code)
  }

  raw_obj <- MSnbase::readMSData(
    files = as.character(row$file_path),
    pdata = make_pdata(row),
    msLevel. = 1L,
    mode = "onDisk",
    verbose = FALSE,
    centroided. = TRUE
  )
  xobj <- methods::as(raw_obj, "XCMSnExp")
  rm(raw_obj)

  peak_cols <- c(
    "mz", "mzmin", "mzmax", "rt", "rtmin", "rtmax",
    "into", "intb", "maxo", "sn", "sample"
  )
  cp <- as.matrix(pk[, ..peak_cols])
  storage.mode(cp) <- "double"
  rownames(cp) <- as.character(pk$peak_id)

  xcms::chromPeaks(xobj) <- cp

  cpd <- S4Vectors::DataFrame(
    ms_level = rep(1L, nrow(cp)),
    is_filled = rep(FALSE, nrow(cp))
  )
  rownames(cpd) <- rownames(cp)
  xcms::chromPeakData(xobj) <- cpd

  # The pilot CSV is an exported result rather than an XCMSnExp object.
  # Add a transparent process-history record documenting that the peak table
  # was restored from the successful pilot, not re-extracted.
  ph <- methods::new(
    "XProcessHistory",
    type = "Peak detection",
    date = as.character(Sys.time()),
    info = paste0(
      "Restored from validated five-file pilot peak table; parameter ID=",
      expected_pilot_id,
      "; no centWave re-extraction performed."
    ),
    fileIndex = 1L,
    error = NULL,
    param = param,
    msLevel = 1L
  )
  methods::slot(xobj, ".processHistory") <- list(ph)

  methods::validObject(xobj)
  xobj
}

# ================================ PEAK EXPORT =================================

export_single_peak_table <- function(xobj, row, csv_path, rds_path) {
  cp <- as.data.table(xcms::chromPeaks(xobj, msLevel = 1L))
  cp[, peak_id := rownames(xcms::chromPeaks(xobj, msLevel = 1L))]
  cp[, `:=`(
    sample_code = row$sample_code,
    file_name = row$file_name,
    sample_type = row$sample_type,
    genotype = row$genotype,
    age_months = safe_num(row$age_months),
    sex = row$sex,
    sample_group = row$sample_group,
    parameter_id = CENTWAVE_PARAMETER_ID
  )]
  setcolorder(
    cp,
    c(
      "peak_id", "sample_code", "file_name", "sample_type",
      "genotype", "age_months", "sex", "sample_group",
      "parameter_id",
      setdiff(
        names(cp),
        c(
          "peak_id", "sample_code", "file_name", "sample_type",
          "genotype", "age_months", "sex", "sample_group",
          "parameter_id"
        )
      )
    )
  )
  write_dt(cp, csv_path)
  saveRDS(cp, rds_path, compress = FALSE)
  nrow(cp)
}

# ============================== PROCESS ONE FILE ==============================

process_one_raw_file <- function(row) {
  t0 <- Sys.time()
  warnings <- character()
  raw_obj <- NULL
  xobj <- NULL

  object_path <- sample_object_path(row$sample_code)
  peak_csv <- sample_peak_csv_path(row$file_name)
  peak_rds <- sample_peak_rds_path(row$file_name)

  capture <- function(expr) {
    withCallingHandlers(
      expr,
      warning = function(w) {
        warnings <<- c(warnings, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    )
  }

  log_msg(
    "START centWave: ", row$file_name,
    " | ", row$sample_code,
    " | group=", row$sample_group
  )

  result <- tryCatch({
    raw_obj <- capture(
      MSnbase::readMSData(
        files = as.character(row$file_path),
        pdata = make_pdata(row),
        msLevel. = 1L,
        mode = "onDisk",
        verbose = FALSE,
        centroided. = TRUE
      )
    )

    if (!methods::is(raw_obj, "OnDiskMSnExp")) {
      stop("readMSData did not return OnDiskMSnExp.")
    }

    xobj <- capture(
      xcms::findChromPeaks(
        object = raw_obj,
        param = param,
        BPPARAM = BiocParallel::SerialParam(progressbar = FALSE),
        return.type = "XCMSnExp",
        msLevel = 1L
      )
    )
    raw_obj <- NULL

    if (!methods::is(xobj, "XCMSnExp") ||
        !xcms::hasChromPeaks(xobj, msLevel = 1L)) {
      stop("findChromPeaks did not return an XCMSnExp object with MS1 peaks.")
    }

    n_peaks <- export_single_peak_table(xobj, row, peak_csv, peak_rds)
    saveRDS(xobj, object_path, compress = FALSE)

    elapsed <- round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 2)
    summary_row <- data.table(
      sample_code = row$sample_code,
      file_name = row$file_name,
      file_path = row$file_path,
      file_size_bytes = row$file_size_bytes,
      file_mtime = row$file_mtime,
      parameter_id = CENTWAVE_PARAMETER_ID,
      status = if (n_peaks > 0L) "SUCCESS" else "SUCCESS_ZERO_PEAKS",
      n_peaks = as.integer(n_peaks),
      source = "NEW_CENTWAVE",
      object_rds = object_path,
      peak_table_csv = peak_csv,
      elapsed_seconds = elapsed,
      warning_messages = paste(unique(warnings), collapse = " || "),
      error_message = NA_character_
    )

    log_msg(
      "SUCCESS centWave: ", row$file_name,
      " | peaks=", n_peaks,
      " | elapsed=", elapsed, " sec"
    )
    list(summary = summary_row, success = TRUE)
  }, error = function(e) {
    elapsed <- round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 2)
    log_msg("FAILED centWave: ", row$file_name, " | ", conditionMessage(e))
    list(
      summary = data.table(
        sample_code = row$sample_code,
        file_name = row$file_name,
        file_path = row$file_path,
        file_size_bytes = row$file_size_bytes,
        file_mtime = row$file_mtime,
        parameter_id = CENTWAVE_PARAMETER_ID,
        status = "FAILED",
        n_peaks = NA_integer_,
        source = "NEW_CENTWAVE",
        object_rds = NA_character_,
        peak_table_csv = NA_character_,
        elapsed_seconds = elapsed,
        warning_messages = paste(unique(warnings), collapse = " || "),
        error_message = conditionMessage(e)
      ),
      success = FALSE
    )
  }, finally = {
    if (!is.null(raw_obj)) rm(raw_obj)
    if (!is.null(xobj)) rm(xobj)
    invisible(gc(FALSE))
  })

  result
}

# ================================ PHASE 1 =====================================

run_peak_detection_phase <- function() {
  # First restore the five completed pilot peak tables into XCMSnExp containers.
  if (!REUSE_FIVE_PILOT_PEAK_TABLES) {
    stop("REUSE_FIVE_PILOT_PEAK_TABLES must remain TRUE for this workflow.")
  }

  for (code in PILOT_SAMPLE_CODES) {
    row <- manifest[sample_code == code]
    if (nrow(row) != 1L) stop("Pilot sample missing/duplicated in manifest: ", code)
    if (is_file_complete(row)) next

    obj_path <- sample_object_path(code)
    peak_csv <- sample_peak_csv_path(row$file_name)
    peak_rds <- sample_peak_rds_path(row$file_name)

    log_msg("RESTORE pilot peak table without re-extraction: ", code)
    xobj <- reconstruct_pilot_object(row)
    n_peaks <- export_single_peak_table(xobj, row, peak_csv, peak_rds)
    saveRDS(xobj, obj_path, compress = FALSE)
    rm(xobj)
    invisible(gc(FALSE))

    update_checkpoint(data.table(
      sample_code = row$sample_code,
      file_name = row$file_name,
      file_path = row$file_path,
      file_size_bytes = row$file_size_bytes,
      file_mtime = row$file_mtime,
      parameter_id = CENTWAVE_PARAMETER_ID,
      status = "SUCCESS_REUSED_PILOT",
      n_peaks = as.integer(n_peaks),
      source = "REUSED_PILOT_CSV_NO_REEXTRACTION",
      object_rds = obj_path,
      peak_table_csv = peak_csv,
      elapsed_seconds = 0,
      warning_messages = "",
      error_message = ""
    ))
    log_msg("PILOT RESTORED: ", code, " | peaks=", n_peaks)
  }

  # Process only samples without a valid checkpoint.
  pending_idx <- which(!vapply(
    seq_len(nrow(manifest)),
    function(i) is_file_complete(manifest[i]),
    logical(1)
  ))
  pending <- manifest[pending_idx]

  if (!nrow(pending)) {
    log_msg("PEAK_DETECTION COMPLETE: all 36/36 sample objects are available.")
    return(invisible(NULL))
  }

  run_start <- Sys.time()
  processed <- 0L
  stop_due_to_error <- FALSE
  n_this_batch <- min(MAX_FILES_PER_RUN, nrow(pending))

  log_msg(
    "Pending raw files=", nrow(pending),
    "; this run limit=", n_this_batch,
    "; time limit=", MAX_RUN_MINUTES, " min."
  )

  for (i in seq_len(nrow(pending))) {
    elapsed_min <- as.numeric(difftime(Sys.time(), run_start, units = "mins"))
    if (processed >= MAX_FILES_PER_RUN || elapsed_min >= MAX_RUN_MINUTES) {
      log_msg(
        "BATCH STOP: processed=", processed,
        "; elapsed=", round(elapsed_min, 2), " min. Re-source to resume."
      )
      break
    }

    row <- pending[i]
    res <- process_one_raw_file(row)
    update_checkpoint(res$summary)
    processed <- processed + 1L

    if (!isTRUE(res$success) && STOP_AFTER_FIRST_FILE_ERROR) {
      stop_due_to_error <- TRUE
      log_msg("STOP after first raw-file error; remaining files untouched.")
      break
    }
  }

  complete_n <- if (nrow(checkpoint)) {
    sum(
      checkpoint$status %in% c("SUCCESS", "SUCCESS_ZERO_PEAKS", "SUCCESS_REUSED_PILOT") &
        checkpoint$parameter_id == CENTWAVE_PARAMETER_ID
    )
  } else 0L

  log_msg(
    "PEAK_DETECTION batch finished: this_run=", processed,
    "; checkpoint_success=", complete_n, "/", EXPECTED_FILES,
    "; stop_due_to_error=", stop_due_to_error
  )

  report <- c(
    "HILIC-HIP-positive full36 peak-detection phase",
    paste0("Updated: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
    paste0("Completed sample objects: ", complete_n, "/", EXPECTED_FILES),
    paste0("Files processed in this run: ", processed),
    paste0("Maximum files per run: ", MAX_FILES_PER_RUN),
    paste0("Maximum run minutes: ", MAX_RUN_MINUTES),
    paste0("Pilot tables reused without centWave re-extraction: ",
           sum(checkpoint$source == "REUSED_PILOT_CSV_NO_REEXTRACTION", na.rm = TRUE)),
    paste0("Parameter ID: ", CENTWAVE_PARAMETER_ID),
    paste0("xcms version: ", XCMS_VERSION),
    "",
    "When 36/36 is reached, change RUN_PHASE to ALIGN_GROUP.",
    "If interrupted, source the same script again; successful unchanged samples are skipped."
  )
  writeLines(report, file.path(OUT_DIR, "PEAK_DETECTION_PHASE_STATUS.txt"), useBytes = TRUE)
}

# ================================ PHASE 2 =====================================

export_raw_grouped_feature_tables <- function(xdata, phase_tag) {
  fd <- as.data.frame(xcms::featureDefinitions(xdata))
  fd$feature_id <- rownames(fd)
  if ("peakidx" %in% names(fd)) fd$peakidx <- NULL
  fd <- as.data.table(fd)
  setcolorder(fd, c("feature_id", setdiff(names(fd), "feature_id")))
  write_dt(fd, file.path(FEATURE_DIR, paste0("HILIC_HIP_POS_FEATURE_DEFINITIONS_", phase_tag, ".csv")))

  raw_mat <- xcms::featureValues(
    xdata, value = "into", method = "medret",
    filled = FALSE, missing = NA_real_, msLevel = 1L
  )
  sample_codes <- as.character(manifest$sample_code)
  colnames(raw_mat) <- sample_codes

  raw_mat_file <- file.path(
    FEATURE_DIR, paste0("HILIC_HIP_POS_FEATURE_INTENSITY_RAW_DETECTED_", phase_tag, ".csv")
  )
  write_dt(matrix_to_dt(raw_mat, sample_codes), raw_mat_file)

  # Descriptive QC metrics from observed (non-gap-filled) peaks only.
  qc_idx <- which(manifest$sample_type == "QC")
  bio_idx <- which(manifest$sample_type == "Biological")
  qc_n <- rowSums(!is.na(raw_mat[, qc_idx, drop = FALSE]))
  bio_n <- rowSums(!is.na(raw_mat[, bio_idx, drop = FALSE]))

  qc_rsd <- apply(raw_mat[, qc_idx, drop = FALSE], 1, function(v) {
    v <- v[is.finite(v)]
    if (length(v) < 3L) return(NA_real_)
    m <- mean(v)
    if (!is.finite(m) || m == 0) return(NA_real_)
    stats::sd(v) / abs(m) * 100
  })

  qc_status <- ifelse(
    is.na(qc_rsd), "INSUFFICIENT_QC_DETECTIONS",
    ifelse(qc_rsd <= 30, "QC_RSD_LE_30_PERCENT", "QC_RSD_GT_30_PERCENT")
  )

  qc_metrics <- data.table(
    feature_id = rownames(raw_mat),
    mzmed = if ("mzmed" %in% names(fd)) fd$mzmed else NA_real_,
    rtmed = if ("rtmed" %in% names(fd)) fd$rtmed else NA_real_,
    n_biological_detected = bio_n,
    n_biological_total = length(bio_idx),
    n_qc_detected = qc_n,
    n_qc_total = length(qc_idx),
    qc_RSD_percent_raw_detected = qc_rsd,
    qc_RSD_status = qc_status
  )

  # Group-specific raw detection counts.
  group_names <- unique(as.character(manifest$sample_group))
  for (g in group_names) {
    idx <- which(manifest$sample_group == g)
    qc_metrics[[paste0("n_detected_", g)]] <-
      rowSums(!is.na(raw_mat[, idx, drop = FALSE]))
    qc_metrics[[paste0("n_total_", g)]] <- length(idx)
  }

  write_dt(
    qc_metrics,
    file.path(FEATURE_DIR, paste0("HILIC_HIP_POS_FEATURE_QC_METRICS_RAW_", phase_tag, ".csv"))
  )

  # Per-sample detected chromatographic peak counts.
  cp <- as.data.table(xcms::chromPeaks(xdata, msLevel = 1L))
  sample_counts <- cp[, .(n_chromatographic_peaks = .N), by = .(sample)]
  sample_counts[, sample_code := manifest$sample_code[sample]]
  sample_counts <- merge(
    manifest[, .(sample_code, file_name, sample_type, genotype,
                 age_months, sex, sample_group)],
    sample_counts[, .(sample_code, n_chromatographic_peaks)],
    by = "sample_code", all.x = TRUE, sort = FALSE
  )
  sample_counts[is.na(n_chromatographic_peaks), n_chromatographic_peaks := 0L]
  write_dt(
    sample_counts,
    file.path(QC_DIR, paste0("HILIC_HIP_POS_SAMPLE_PEAK_COUNTS_", phase_tag, ".csv"))
  )

  invisible(list(raw_matrix = raw_mat, qc_metrics = qc_metrics))
}

run_align_group_phase <- function() {
  # Require every per-sample XCMSnExp object before starting the combined phase.
  object_paths <- vapply(manifest$sample_code, sample_object_path, character(1))
  missing_objects <- object_paths[!file.exists(object_paths)]
  if (length(missing_objects)) {
    stop(
      "Not all 36 per-sample XCMSnExp objects exist. Complete PEAK_DETECTION first. ",
      "Missing objects: ", paste(basename(missing_objects), collapse = "; ")
    )
  }

  if (file.exists(GROUPED_RDS)) {
    log_msg("Grouped XCMS object already exists; loading checkpoint.")
    xdata <- readRDS(GROUPED_RDS)
    export_raw_grouped_feature_tables(
      xdata,
      if (DO_OBIWARP_ALIGNMENT) "OBIWARP" else "RAW_RT"
    )
    return(invisible(NULL))
  }

  if (DO_OBIWARP_ALIGNMENT && file.exists(ALIGNED_RDS)) {
    log_msg("Loading saved aligned XCMSnExp object.")
    xdata <- readRDS(ALIGNED_RDS)
  } else if (!DO_OBIWARP_ALIGNMENT && file.exists(COMBINED_RDS)) {
    log_msg("Loading saved combined XCMSnExp object.")
    xdata <- readRDS(COMBINED_RDS)
  } else {
    log_msg("Loading 36 per-sample XCMSnExp objects for serial combination.")
    obj_list <- lapply(object_paths, readRDS)
    if (!all(vapply(obj_list, methods::is, logical(1), class2 = "XCMSnExp"))) {
      stop("At least one per-sample object is not an XCMSnExp object.")
    }

    xdata <- do.call(base::c, obj_list)
    rm(obj_list)
    invisible(gc(FALSE))

    observed_files <- basename(MSnbase::fileNames(xdata))
    if (!identical(observed_files, as.character(manifest$file_name))) {
      stop(
        "Combined XCMSnExp file order does not match the 36-file manifest. ",
        "No grouping was performed."
      )
    }

    # Re-attach the exact, validated sample metadata in the same file order.
    pd_expected <- as.data.frame(manifest[, .(
      sample_code, sample_type, genotype, age_months, sex, sample_group
    )])
    rownames(pd_expected) <- manifest$sample_code
    pd_current <- tryCatch(
      as.data.frame(Biobase::pData(xdata)),
      error = function(e) data.frame()
    )
    metadata_match <- (
      "sample_code" %in% names(pd_current) &&
      identical(as.character(pd_current$sample_code), manifest$sample_code)
    )
    if (!metadata_match) {
      Biobase::pData(xdata) <- pd_expected
    }

    if (DO_OBIWARP_ALIGNMENT) {
      log_msg("Starting optional Obiwarp RT alignment (serial backend).")
      xdata <- xcms::adjustRtime(
        xdata,
        param = xcms::ObiwarpParam(binSize = OBIWARP_BIN_SIZE),
        msLevel = 1L
      )
      saveRDS(xdata, ALIGNED_RDS, compress = FALSE)
      log_msg("Aligned object checkpoint saved.")
    } else {
      saveRDS(xdata, COMBINED_RDS, compress = FALSE)
      writeLines(
        c(
          "Obiwarp alignment was not run in this analysis version.",
          "Rationale: the uploaded scan-header audit showed small same-index RT",
          "differences across files (maximum approximately 3.5 seconds), while",
          "the five-file pilot median chromatographic peak widths were about 8.6 seconds.",
          "Peak grouping uses a 10-second RT density bandwidth.",
          "If later peak-level EIC diagnostics indicate systematic drift, set",
          "DO_OBIWARP_ALIGNMENT <- TRUE and rerun RUN_PHASE = ALIGN_GROUP."
        ),
        file.path(OUT_DIR, "RT_ALIGNMENT_DECISION.txt"),
        useBytes = TRUE
      )
      log_msg("Combined object checkpoint saved; Obiwarp skipped by default.")
    }
  }

  # Validate sample count and MS level before correspondence analysis.
  if (length(MSnbase::fileNames(xdata)) != EXPECTED_FILES ||
      !xcms::hasChromPeaks(xdata, msLevel = 1L)) {
    stop("Combined XCMSnExp object failed the 36-file/MS1 validation.")
  }

  group_param <- do.call(xcms::PeakDensityParam, c(
    list(sampleGroups = as.character(manifest$sample_group)),
    GROUP_PARAMS
  ))
  saveRDS(group_param, file.path(OUT_DIR, "PEAK_DENSITY_GROUPING_PARAMETERS.rds"))
  capture.output(
    list(
      parameter_id = GROUP_PARAMETER_ID,
      sample_groups = table(manifest$sample_group),
      parameters = group_param
    ),
    file = file.path(OUT_DIR, "PEAK_DENSITY_GROUPING_PARAMETERS.txt")
  )

  log_msg(
    "Starting groupChromPeaks: 36 files; total chromatographic peaks=",
    nrow(xcms::chromPeaks(xdata, msLevel = 1L))
  )
  xdata <- xcms::groupChromPeaks(
    xdata,
    param = group_param,
    msLevel = 1L
  )

  if (!xcms::hasFeatures(xdata, msLevel = 1L)) {
    stop("groupChromPeaks completed without feature definitions.")
  }

  saveRDS(xdata, GROUPED_RDS, compress = FALSE)
  log_msg(
    "Feature grouping complete: n_features=",
    nrow(xcms::featureDefinitions(xdata))
  )

  phase_tag <- if (DO_OBIWARP_ALIGNMENT) "OBIWARP" else "RAW_RT"
  export_raw_grouped_feature_tables(xdata, phase_tag)

  # Feature summary by biological group and QC.
  fs <- xcms::featureSummary(
    xdata,
    group = as.character(manifest$sample_group),
    perSampleCounts = TRUE,
    method = "medret",
    skipFilled = TRUE
  )
  fs_dt <- as.data.table(fs, keep.rownames = "feature_id")
  write_dt(
    fs_dt,
    file.path(FEATURE_DIR, paste0("HILIC_HIP_POS_FEATURE_SUMMARY_BY_GROUP_", phase_tag, ".csv"))
  )

  writeLines(
    c(
      "ALIGN_GROUP phase completed.",
      paste0("Files: ", length(MSnbase::fileNames(xdata))),
      paste0("Chromatographic peaks: ", nrow(xcms::chromPeaks(xdata, msLevel = 1L))),
      paste0("Grouped features: ", nrow(xcms::featureDefinitions(xdata))),
      paste0("RT alignment: ", if (DO_OBIWARP_ALIGNMENT) "Obiwarp" else "Not performed"),
      paste0("Grouping parameter ID: ", GROUP_PARAMETER_ID),
      "Raw-detection feature matrix and QC metrics were exported.",
      "No gap filling or biological differential statistics were performed."
    ),
    file.path(OUT_DIR, "ALIGN_GROUP_PHASE_STATUS.txt"),
    useBytes = TRUE
  )
}

# ================================ PHASE 3 =====================================

run_gap_fill_export_phase <- function() {
  if (!file.exists(GROUPED_RDS)) {
    stop("Grouped XCMSnExp RDS is missing. Run ALIGN_GROUP first.")
  }

  if (file.exists(GAPFILLED_RDS)) {
    log_msg("Gap-filled XCMS object already exists; loading checkpoint.")
    xdata <- readRDS(GAPFILLED_RDS)
  } else {
    xdata <- readRDS(GROUPED_RDS)
    if (!xcms::hasFeatures(xdata, msLevel = 1L)) {
      stop("Grouped XCMSnExp object has no MS1 feature definitions.")
    }

    log_msg(
      "Starting gap filling using ChromPeakAreaParam; serial backend; minMzWidthPpm=",
      GAP_FILL_MIN_MZ_WIDTH_PPM
    )
    gap_param <- xcms::ChromPeakAreaParam(
      minMzWidthPpm = GAP_FILL_MIN_MZ_WIDTH_PPM
    )
    saveRDS(gap_param, file.path(OUT_DIR, "GAP_FILL_PARAMETERS.rds"))
    capture.output(gap_param, file = file.path(OUT_DIR, "GAP_FILL_PARAMETERS.txt"))

    xdata <- xcms::fillChromPeaks(
      xdata,
      param = gap_param,
      msLevel = 1L,
      BPPARAM = BiocParallel::SerialParam(progressbar = FALSE)
    )
    saveRDS(xdata, GAPFILLED_RDS, compress = FALSE)
    log_msg("Gap-filled XCMS object checkpoint saved.")
  }

  sample_codes <- as.character(manifest$sample_code)
  gap_mat <- xcms::featureValues(
    xdata, value = "into", method = "medret",
    filled = TRUE, missing = NA_real_, msLevel = 1L
  )
  colnames(gap_mat) <- sample_codes
  write_dt(
    matrix_to_dt(gap_mat, sample_codes),
    file.path(FEATURE_DIR, "HILIC_HIP_POS_FEATURE_INTENSITY_GAPFILLED.csv")
  )

  # Preserve and re-export the raw-detection matrix from the grouped object.
  raw_mat <- xcms::featureValues(
    xdata, value = "into", method = "medret",
    filled = FALSE, missing = NA_real_, msLevel = 1L
  )
  colnames(raw_mat) <- sample_codes
  write_dt(
    matrix_to_dt(raw_mat, sample_codes),
    file.path(FEATURE_DIR, "HILIC_HIP_POS_FEATURE_INTENSITY_RAW_DETECTED.csv")
  )

  # Raw QC RSD is based only on peaks actually detected by centWave.
  qc_idx <- which(manifest$sample_type == "QC")
  bio_idx <- which(manifest$sample_type == "Biological")
  qc_n <- rowSums(!is.na(raw_mat[, qc_idx, drop = FALSE]))
  bio_n <- rowSums(!is.na(raw_mat[, bio_idx, drop = FALSE]))

  qc_rsd_raw <- apply(raw_mat[, qc_idx, drop = FALSE], 1, function(v) {
    v <- v[is.finite(v)]
    if (length(v) < 3L) return(NA_real_)
    m <- mean(v)
    if (!is.finite(m) || m == 0) return(NA_real_)
    stats::sd(v) / abs(m) * 100
  })

  qc_rsd_gap <- apply(gap_mat[, qc_idx, drop = FALSE], 1, function(v) {
    v <- v[is.finite(v)]
    if (length(v) < 3L) return(NA_real_)
    m <- mean(v)
    if (!is.finite(m) || m == 0) return(NA_real_)
    stats::sd(v) / abs(m) * 100
  })

  qc_status <- ifelse(
    is.na(qc_rsd_raw), "INSUFFICIENT_RAW_QC_DETECTIONS",
    ifelse(qc_rsd_raw <= 30, "RAW_QC_RSD_LE_30_PERCENT",
           "RAW_QC_RSD_GT_30_PERCENT")
  )

  qc_metrics <- data.table(
    feature_id = rownames(raw_mat),
    n_biological_detected_raw = bio_n,
    n_biological_total = length(bio_idx),
    n_qc_detected_raw = qc_n,
    n_qc_total = length(qc_idx),
    qc_RSD_percent_raw_detected = qc_rsd_raw,
    qc_RSD_percent_gapfilled = qc_rsd_gap,
    qc_RSD_status = qc_status
  )

  fd <- as.data.frame(xcms::featureDefinitions(xdata))
  fd$feature_id <- rownames(fd)
  if ("peakidx" %in% names(fd)) fd$peakidx <- NULL
  fd_dt <- as.data.table(fd)
  setcolorder(fd_dt, c("feature_id", setdiff(names(fd_dt), "feature_id")))
  qc_metrics <- merge(
    fd_dt[, intersect(c("feature_id", "mzmed", "rtmed", "mzmin", "mzmax",
                        "rtmin", "rtmax", "npeaks"), names(fd_dt)), with = FALSE],
    qc_metrics,
    by = "feature_id",
    all.y = TRUE,
    sort = FALSE
  )

  write_dt(
    qc_metrics,
    file.path(FEATURE_DIR, "HILIC_HIP_POS_FEATURE_QC_METRICS_FINAL.csv")
  )

  # Sample-level counts of detected and gap-filled peaks.
  cp <- as.data.table(xcms::chromPeaks(xdata, msLevel = 1L, isFilledColumn = TRUE))
  cpd <- as.data.frame(xcms::chromPeakData(xdata))
  cp[, is_filled := as.logical(cpd$is_filled)]
  sample_counts <- cp[, .(
    n_total_chromPeaks_after_gapfill = .N,
    n_gap_filled_peaks = sum(is_filled, na.rm = TRUE),
    n_original_detected_peaks = sum(!is_filled, na.rm = TRUE)
  ), by = .(sample)]
  sample_counts[, sample_code := manifest$sample_code[sample]]
  sample_counts <- merge(
    manifest[, .(sample_code, file_name, sample_type, genotype,
                 age_months, sex, sample_group)],
    sample_counts[, .(sample_code, n_total_chromPeaks_after_gapfill,
                      n_gap_filled_peaks, n_original_detected_peaks)],
    by = "sample_code", all.x = TRUE, sort = FALSE
  )
  write_dt(
    sample_counts,
    file.path(QC_DIR, "HILIC_HIP_POS_SAMPLE_GAP_FILL_SUMMARY.csv")
  )

  writeLines(
    c(
      "GAP_FILL_EXPORT phase completed.",
      paste0("Gap-filled features: ", nrow(gap_mat)),
      paste0("QC samples: ", length(qc_idx)),
      paste0("Gap-filled peak count: ",
             sum(xcms::chromPeakData(xdata)$is_filled, na.rm = TRUE)),
      paste0("Gap-fill parameter: ChromPeakAreaParam(minMzWidthPpm=",
             GAP_FILL_MIN_MZ_WIDTH_PPM, ")"),
      "The raw-detection matrix is preserved separately from the gap-filled matrix.",
      "QC RSD is descriptive and is not used to automatically delete features.",
      "No blank-based filtering was possible because no blank injections are in this 36-file set.",
      "No biological differential statistics or metabolite annotation were performed."
    ),
    file.path(OUT_DIR, "GAP_FILL_EXPORT_PHASE_STATUS.txt"),
    useBytes = TRUE
  )

  log_msg("GAP_FILL_EXPORT completed.")
}

# ================================ PHASE ROUTER ================================

if (identical(RUN_PHASE, "PEAK_DETECTION")) {
  run_peak_detection_phase()
} else if (identical(RUN_PHASE, "ALIGN_GROUP")) {
  run_align_group_phase()
} else if (identical(RUN_PHASE, "GAP_FILL_EXPORT")) {
  run_gap_fill_export_phase()
} else {
  stop(
    "Unknown RUN_PHASE: ", RUN_PHASE,
    ". Use PEAK_DETECTION, ALIGN_GROUP, or GAP_FILL_EXPORT."
  )
}

capture.output(sessionInfo(), file = file.path(OUT_DIR, "R_SESSION_INFO.txt"))
log_msg("Phase finished: ", RUN_PHASE)
cat("\nHILIC-HIP-positive full36 phase finished: ", RUN_PHASE, "\n")
cat("Output directory:\n", OUT_DIR, "\n")
cat("Peak checkpoint:\n", CHECKPOINT_FILE, "\n")
###############################################################################
