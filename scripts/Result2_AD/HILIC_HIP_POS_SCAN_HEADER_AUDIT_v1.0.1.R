###############################################################################
# HILIC_HIP_POS_SCAN_HEADER_AUDIT_v1.0.1.R
#
# Purpose:
#   Scan-header-only validation of the 36 HILIC-HIP-positive mzXML files
#   identified by the validated v1.0.1 sample-mapping audit.
#
# IMPORTANT SAFETY BOUNDARIES:
#   - Reads scan metadata only via mzR::header().
#   - Reads headers in chunks (default 1,000 scans/chunk).
#   - Does NOT call peaks(), spectra(), chromatogram(), tic(), or xcms.
#   - Does NOT extract peak arrays, align retention time, group features,
#     fill missing peaks, normalize intensities, or run group statistics.
#   - Processes files serially, closes each mzR handle, and checkpoints
#     after each file. Completed files are skipped on restart if unchanged.
#
# Based on the user's validated audit:
#   36 mzXML files = 30 biological samples + 6 QC samples.
#   Mapping source: HILIC_HIP_FILE_TO_WORKBOOK_MAPPING_v1_0_1.csv
###############################################################################

options(stringsAsFactors = FALSE, scipen = 999)

# ----------------------------- USER SETTINGS ---------------------------------

PROJECT_ROOT <- "@AD8_ROOT@"
DATA_ROOT <- file.path(
  PROJECT_ROOT,
  "Data_Organized_By_Dataset_20261110_v2",
  "MSV000097345_TgF344_AD"
)
RESULT_ROOT <- file.path(
  PROJECT_ROOT,
  "Result2_AD_Global_Metabolic_Remodeling"
)

MAPPING_BASENAME <- "HILIC_HIP_FILE_TO_WORKBOOK_MAPPING_v1_0_1.csv"
EXPECTED_FILES <- 36L
EXPECTED_BIOLOGICAL <- 30L
EXPECTED_QC <- 6L

# Memory/time controls.
HEADER_CHUNK_SIZE <- 1000L
MAX_FILES_PER_RUN <- 36L
STOP_AFTER_FIRST_FILE_READ_ERROR <- TRUE

# Use the mzR ProteoWizard backend explicitly for mzXML.
MZR_BACKEND <- "pwiz"

# ----------------------------- OUTPUT PATHS ----------------------------------

find_mapping_file <- function() {
  if (!dir.exists(RESULT_ROOT)) {
    stop("RESULT_ROOT does not exist: ", RESULT_ROOT)
  }
  hits <- list.files(
    RESULT_ROOT,
    pattern = paste0("^", gsub("\\.", "\\\\.", MAPPING_BASENAME), "$"),
    recursive = TRUE,
    full.names = TRUE,
    ignore.case = TRUE
  )
  if (!length(hits)) {
    stop(
      "Cannot find ", MAPPING_BASENAME, " under ", RESULT_ROOT,
      ". Please extract the validated 15_HILIC_HIP_POS_READINESS_AUDIT_v1_0_1 folder first."
    )
  }
  if (length(hits) > 1L) {
    fi <- file.info(hits)
    hits <- hits[order(fi$mtime, decreasing = TRUE)]
  }
  normalizePath(hits[1], winslash = "/", mustWork = TRUE)
}

MAPPING_FILE <- find_mapping_file()
AUDIT_DIR <- dirname(MAPPING_FILE)
REPAIR_ROOT <- dirname(AUDIT_DIR)
OUT_DIR <- file.path(REPAIR_ROOT, "16_HILIC_HIP_POS_SCAN_HEADER_AUDIT_v1_0")
HEADER_DIR <- file.path(OUT_DIR, "01_SCAN_HEADERS_BY_FILE")
META_DIR <- file.path(OUT_DIR, "02_FILE_METADATA")
LOG_DIR <- file.path(OUT_DIR, "00_LOGS")

dir.create(HEADER_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(META_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(LOG_DIR, recursive = TRUE, showWarnings = FALSE)

LOG_FILE <- file.path(LOG_DIR, "SCAN_HEADER_AUDIT_RUN_LOG.txt")
CHECKPOINT_FILE <- file.path(OUT_DIR, "SCAN_HEADER_FILE_SUMMARY_CHECKPOINT.csv")
FINAL_SUMMARY_FILE <- file.path(OUT_DIR, "SCAN_HEADER_FILE_SUMMARY.csv")

# ----------------------------- UTILITIES -------------------------------------

suppressPackageStartupMessages({
  if (!requireNamespace("data.table", quietly = TRUE)) {
    stop("Package 'data.table' is required. Install with install.packages('data.table').")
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

safe_scalar <- function(x) {
  if (is.null(x) || length(x) == 0L) return(NA_character_)
  if (is.list(x) && !is.data.frame(x)) {
    x <- unlist(x, recursive = TRUE, use.names = FALSE)
  }
  x <- as.character(x)
  x <- x[!is.na(x)]
  if (!length(x)) return(NA_character_)
  paste(unique(x), collapse = ";")
}

safe_numeric <- function(x) {
  suppressWarnings(as.numeric(as.character(x)))
}

safe_integer <- function(x) {
  suppressWarnings(as.integer(as.numeric(as.character(x))))
}

normalise_filter_hint <- function(x) {
  x <- as.character(x)
  x[is.na(x)] <- ""
  positive <- grepl(
    "(^|[[:space:]])\\+[[:space:]]*[[:alpha:]]|positive[[:space:]_-]*mode|(^|[^[:alpha:]])pos([^[:alpha:]]|$)",
    x, ignore.case = TRUE, perl = TRUE
  )
  negative <- grepl(
    "(^|[[:space:]])-[[:space:]]*[[:alpha:]]|negative[[:space:]_-]*mode|(^|[^[:alpha:]])neg([^[:alpha:]]|$)",
    x, ignore.case = TRUE, perl = TRUE
  )
  data.table(
    positive_hint = positive,
    negative_hint = negative
  )
}

normalise_chrom_polarity <- function(x) {
  # mzR chromatogramHeader documentation:
  # polarity 0 = negative, +1 = positive, -1 = not set.
  raw <- trimws(tolower(as.character(x)))
  out <- rep("unknown_or_not_set", length(raw))
  out[raw %in% c("1", "+1", "+", "positive", "pos")] <- "positive"
  out[raw %in% c("0", "0.0", "negative", "neg", "-")] <- "negative"
  out[raw %in% c("-1", "-1.0", "na", "n/a", "") | is.na(raw)] <- "unknown_or_not_set"
  out
}

normalise_header_polarity <- function(x) {
  # If a particular mzR build exposes a polarity field on scan headers,
  # interpret numeric coding consistently with mzR chromatogramHeader:
  # +1 = positive, 0 = negative, -1 = not set.
  raw <- trimws(tolower(as.character(x)))
  out <- rep("unknown_or_not_set", length(raw))
  out[raw %in% c("1", "+1", "+", "positive", "pos")] <- "positive"
  out[raw %in% c("0", "0.0", "negative", "neg", "-")] <- "negative"
  out[raw %in% c("-1", "-1.0", "na", "n/a", "") | is.na(raw)] <- "unknown_or_not_set"
  out
}

safe_fwrite_chunk <- function(x, path, append = FALSE) {
  fwrite(
    as.data.table(x),
    file = path,
    append = append,
    col.names = !append,
    na = "",
    quote = TRUE
  )
}

flatten_metadata <- function(x, file_name, metadata_type) {
  if (is.null(x) || !length(x)) {
    return(data.table(
      file_name = file_name,
      metadata_type = metadata_type,
      field = character(),
      value = character()
    ))
  }
  nms <- names(x)
  if (is.null(nms)) nms <- paste0("field_", seq_along(x))
  data.table(
    file_name = file_name,
    metadata_type = metadata_type,
    field = nms,
    value = vapply(x, safe_scalar, character(1))
  )
}

# ----------------------------- MAPPING VALIDATION ----------------------------

log_msg("Starting scan-header-only audit v1.0.1 hotfix.")
log_msg("Mapping file: ", MAPPING_FILE)
log_msg("Output directory: ", OUT_DIR)
log_msg("No XCMS processing will be performed.")

mapping <- fread(MAPPING_FILE, data.table = TRUE, fill = TRUE)

required_cols <- c(
  "file_path", "file_name", "size_mb", "sample_code",
  "sample_type_workbook", "genotype", "age_months", "sex",
  "final_polarity", "polarity_conflict",
  "workbook_metadata_conflict", "mapping_status"
)
missing_cols <- setdiff(required_cols, names(mapping))
if (length(missing_cols)) {
  stop("Mapping file is missing required columns: ",
       paste(missing_cols, collapse = ", "))
}

mapping[, file_path := normalizePath(file_path, winslash = "/", mustWork = FALSE)]
mapping <- mapping[
  mapping_status == "MAPPED_HILIC_HIP_POS" &
    tolower(final_polarity) == "positive"
]

if (nrow(mapping) != EXPECTED_FILES) {
  stop(
    "Expected ", EXPECTED_FILES, " mapped HILIC-HIP-positive files, but found ",
    nrow(mapping), ". No scan-header reading was started."
  )
}
if (uniqueN(mapping$file_path) != EXPECTED_FILES) {
  stop("Duplicate file paths detected in the validated mapping. No reading was started.")
}
if (uniqueN(mapping$file_name) != EXPECTED_FILES) {
  stop("Duplicate raw filenames detected in the validated mapping. No reading was started.")
}
if (any(mapping$polarity_conflict %in% TRUE, na.rm = TRUE) ||
    any(mapping$workbook_metadata_conflict %in% TRUE, na.rm = TRUE)) {
  stop("Mapping contains polarity or workbook metadata conflicts. No reading was started.")
}

mapping[, file_exists := file.exists(file_path)]
if (any(!mapping$file_exists)) {
  missing_files <- mapping[!file_exists, file_name]
  write_dt(
    mapping[!file_exists],
    file.path(OUT_DIR, "MISSING_RAW_FILES_BEFORE_SCAN_HEADER_AUDIT.csv")
  )
  stop(
    "Some mapped files are missing locally: ",
    paste(missing_files, collapse = "; "),
    ". No scan-header reading was started."
  )
}

mapping[, current_size_bytes := as.numeric(file.info(file_path)$size)]
mapping[, current_mtime := as.character(file.info(file_path)$mtime)]
mapping[, audit_size_bytes := as.numeric(size_mb) * 1024^2]
mapping[, size_difference_bytes := current_size_bytes - audit_size_bytes]

if (any(mapping$current_size_bytes <= 1024^2, na.rm = TRUE)) {
  stop("At least one raw file is <=1 MB. Inspect raw-file integrity before reading.")
}

# IMPORTANT HOTFIX v1.0.1:
# sample_type_workbook is a column in `mapping`, not a standalone R object.
# Always reference it through mapping[[...]] outside data.table's j/i scope.
sample_type_values <- tolower(trimws(as.character(mapping[["sample_type_workbook"]])))
sample_type_values[is.na(sample_type_values)] <- ""
n_bio <- sum(sample_type_values == "biological")
n_qc <- sum(sample_type_values == "qc")
unexpected_sample_types <- setdiff(
  unique(sample_type_values[nzchar(sample_type_values)]),
  c("biological", "qc")
)
if (length(unexpected_sample_types)) {
  stop(
    "Unexpected sample_type_workbook values: ",
    paste(unexpected_sample_types, collapse = "; "),
    ". No mzXML file has been opened."
  )
}
mapping_sample_type_counts <- mapping[, .N, by = .(sample_type_workbook)]
write_dt(
  mapping_sample_type_counts,
  file.path(OUT_DIR, "MAPPING_SAMPLE_TYPE_COUNTS.csv")
)
if (n_bio != EXPECTED_BIOLOGICAL || n_qc != EXPECTED_QC) {
  stop(
    "Sample-type count mismatch. Expected biological=", EXPECTED_BIOLOGICAL,
    " and QC=", EXPECTED_QC, "; observed biological=", n_bio,
    ", QC=", n_qc, ". No scan-header reading was started."
  )
}

setorder(mapping, sample_type_workbook, genotype, age_months, sample_code)
write_dt(mapping, file.path(OUT_DIR, "INPUT_MAPPING_SNAPSHOT.csv"))

log_msg(
  "Mapping validation passed: ", nrow(mapping), " files; biological=", n_bio,
  "; QC=", n_qc, "."
)
log_msg(
  "Sample-type counts: ",
  paste(
    paste0(mapping_sample_type_counts$sample_type_workbook, "=",
           mapping_sample_type_counts$N),
    collapse = "; "
  )
)

# ----------------------------- LOAD mzR SAFELY -------------------------------

mzR_load_warnings <- character()
mzR_available <- withCallingHandlers(
  requireNamespace("mzR", quietly = TRUE),
  warning = function(w) {
    mzR_load_warnings <<- c(mzR_load_warnings, conditionMessage(w))
    invokeRestart("muffleWarning")
  }
)

if (!isTRUE(mzR_available)) {
  stop(
    "mzR is not installed or cannot be loaded. Install the Bioconductor version ",
    "matching your R version, then rerun. No raw files were read."
  )
}

mzR_version <- as.character(utils::packageVersion("mzR"))
Rcpp_version <- if (requireNamespace("Rcpp", quietly = TRUE)) {
  as.character(utils::packageVersion("Rcpp"))
} else {
  NA_character_
}

log_msg("mzR version: ", mzR_version, "; Rcpp version: ", Rcpp_version)
if (length(mzR_load_warnings)) {
  log_msg("mzR load warning(s): ", paste(unique(mzR_load_warnings), collapse = " || "))
  log_msg(
    "The mzR/Rcpp build warning is recorded. The first file must open and return ",
    "scan headers successfully before the batch continues."
  )
}

mzR_ns <- asNamespace("mzR")
get_mzr_fun <- function(fun_name, required = TRUE) {
  obj <- tryCatch(get(fun_name, envir = mzR_ns, inherits = TRUE),
                  error = function(e) NULL)
  if (is.null(obj) && required) {
    stop("Required mzR function is unavailable in this installation: ", fun_name)
  }
  obj
}

open_fun <- get_mzr_fun("openMSfile")
header_fun <- get_mzr_fun("header")
runinfo_fun <- get_mzr_fun("runInfo")
chrom_header_fun <- get_mzr_fun("chromatogramHeader", required = FALSE)
instrument_fun <- get_mzr_fun("instrumentInfo", required = FALSE)

# ----------------------------- CHECKPOINT -------------------------------------

if (file.exists(CHECKPOINT_FILE)) {
  checkpoint <- tryCatch(
    fread(CHECKPOINT_FILE, data.table = TRUE, fill = TRUE),
    error = function(e) data.table()
  )
} else {
  checkpoint <- data.table()
}

if (nrow(checkpoint) &&
    all(c("file_path", "read_status", "file_size_bytes", "file_mtime",
          "scan_header_csv") %in% names(checkpoint))) {
  log_msg("Existing checkpoint found: ", nrow(checkpoint), " file record(s).")
} else {
  checkpoint <- data.table()
}

is_completed_unchanged <- function(row) {
  if (!nrow(checkpoint)) return(FALSE)
  hit <- which(checkpoint$file_path == row$file_path)
  if (length(hit) != 1L) return(FALSE)
  old <- checkpoint[hit]
  identical(as.character(old$read_status[1]), "SUCCESS") &&
    isTRUE(as.numeric(old$file_size_bytes[1]) == as.numeric(row$current_size_bytes)) &&
    identical(as.character(old$file_mtime[1]), as.character(row$current_mtime)) &&
    file.exists(as.character(old$scan_header_csv[1]))
}

update_checkpoint <- function(new_row) {
  if (nrow(checkpoint)) {
    checkpoint <<- checkpoint[file_path != new_row$file_path]
  }
  checkpoint <<- rbindlist(list(checkpoint, as.data.table(new_row)), fill = TRUE)
  setorder(checkpoint, file_name)
  write_dt(checkpoint, CHECKPOINT_FILE)
}

# ----------------------------- HEADER PROCESSOR ------------------------------

STANDARD_HEADER_FIELDS <- c(
  "seqNum", "acquisitionNum", "msLevel", "polarity",
  "peaksCount", "totIonCurrent", "retentionTime",
  "basePeakMZ", "basePeakIntensity", "collisionEnergy",
  "ionisationEnergy", "lowMZ", "highMZ",
  "precursorScanNum", "precursorMZ", "precursorCharge",
  "precursorIntensity", "mergedScan", "mergedResultScanNum",
  "mergedResultStartScanNum", "mergedResultEndScanNum",
  "filterString", "spectrumId", "centroided", "injectionTime",
  "ionMobilityDriftTime", "isolationWindowTargetMZ",
  "isolationWindowLowerOffset", "isolationWindowUpperOffset",
  "scanWindowLowerLimit", "scanWindowUpperLimit"
)

make_scan_table <- function(h, map_row, chunk_id) {
  h <- as.data.frame(h, stringsAsFactors = FALSE, check.names = FALSE)
  if (!nrow(h)) stop("mzR::header returned zero rows for a requested scan chunk.")

  # Retain documented scan-header fields only; never request or store peak arrays.
  for (nm in STANDARD_HEADER_FIELDS) {
    if (!nm %in% names(h)) h[[nm]] <- NA
  }
  h <- as.data.table(h[, STANDARD_HEADER_FIELDS, drop = FALSE])

  # Convert any list columns to compact text to keep CSV output stable.
  for (nm in names(h)) {
    if (is.list(h[[nm]]) && !is.data.frame(h[[nm]])) {
      h[[nm]] <- vapply(h[[nm]], safe_scalar, character(1))
    }
  }

  h[, `:=`(
    file_name = map_row$file_name,
    sample_code = map_row$sample_code,
    sample_type = map_row$sample_type_workbook,
    genotype = map_row$genotype,
    age_months = as.numeric(map_row$age_months),
    sex = map_row$sex,
    workbook_sheet = map_row$workbook_sheet,
    header_chunk_id = as.integer(chunk_id)
  )]
  setcolorder(
    h,
    c("file_name", "sample_code", "sample_type", "genotype",
      "age_months", "sex", "workbook_sheet", "header_chunk_id",
      STANDARD_HEADER_FIELDS)
  )
  h
}

process_one_file <- function(map_row) {
  file_path <- map_row$file_path
  file_name <- map_row$file_name
  file_size <- as.numeric(file.info(file_path)$size)
  file_mtime <- as.character(file.info(file_path)$mtime)

  safe_stem <- gsub("[^A-Za-z0-9_-]", "_",
                    sub("\\.mzXML$", "", file_name, ignore.case = TRUE))
  final_header_csv <- file.path(
    HEADER_DIR, paste0(safe_stem, "__SCAN_HEADERS.csv")
  )
  partial_header_csv <- paste0(final_header_csv, ".partial")
  runinfo_csv <- file.path(META_DIR, paste0(safe_stem, "__RUN_INFO.csv"))
  chrom_csv <- file.path(META_DIR, paste0(safe_stem, "__CHROMATOGRAM_HEADER.csv"))
  instrument_csv <- file.path(META_DIR, paste0(safe_stem, "__INSTRUMENT_INFO.csv"))

  if (file.exists(partial_header_csv)) unlink(partial_header_csv)
  # A changed raw file must not leave an older successful header CSV in place.
  if (file.exists(final_header_csv)) unlink(final_header_csv)

  warning_messages <- character()
  ms_obj <- NULL
  file_start <- Sys.time()

  capture <- function(expr) {
    withCallingHandlers(
      expr,
      warning = function(w) {
        warning_messages <<- c(warning_messages, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    )
  }

  result <- tryCatch({
    ms_obj <- capture(open_fun(file_path, backend = MZR_BACKEND, verbose = FALSE))
    if (is.null(ms_obj)) stop("openMSfile returned NULL.")

    ri <- capture(runinfo_fun(ms_obj))
    if (is.null(ri$scanCount) || length(ri$scanCount) != 1L ||
        is.na(as.numeric(ri$scanCount))) {
      stop("runInfo did not return a valid scanCount; refusing full-header fallback.")
    }
    n_scans <- as.integer(ri$scanCount)
    if (n_scans < 1L) stop("runInfo reports zero scans.")

    # Optional file-level chromatogram header: contains run-level polarity
    # (0=negative, +1=positive, -1=not set) in mzR's documented API.
    ch <- NULL
    if (!is.null(chrom_header_fun)) {
      ch <- tryCatch(
        capture(chrom_header_fun(ms_obj)),
        error = function(e) {
          warning_messages <<- c(
            warning_messages,
            paste0("chromatogramHeader: ", conditionMessage(e))
          )
          NULL
        }
      )
    }

    inst <- NULL
    if (!is.null(instrument_fun)) {
      inst <- tryCatch(
        capture(instrument_fun(ms_obj)),
        error = function(e) {
          warning_messages <<- c(
            warning_messages,
            paste0("instrumentInfo: ", conditionMessage(e))
          )
          NULL
        }
      )
    }

    # Chunked scan-header extraction. No call to peaks()/spectra().
    n_chunks <- ceiling(n_scans / HEADER_CHUNK_SIZE)
    wrote_any <- FALSE

    ms_level_all <- numeric()
    rt_all <- numeric()
    peaks_all <- numeric()
    tic_all <- numeric()
    precursor_all <- numeric()
    filter_all <- character()
    seq_all <- numeric()
    header_polarity_all <- character()

    for (chunk_id in seq_len(n_chunks)) {
      first_scan <- (chunk_id - 1L) * HEADER_CHUNK_SIZE + 1L
      last_scan <- min(chunk_id * HEADER_CHUNK_SIZE, n_scans)
      scan_idx <- seq.int(first_scan, last_scan)

      h_raw <- capture(header_fun(ms_obj, scans = scan_idx))
      if (is.null(h_raw) || !nrow(as.data.frame(h_raw))) {
        stop("Empty scan-header chunk: ", first_scan, "-", last_scan)
      }

      hdt <- as.data.table(as.data.frame(h_raw))
      scan_tbl <- make_scan_table(hdt, map_row, chunk_id)
      safe_fwrite_chunk(scan_tbl, partial_header_csv, append = wrote_any)
      wrote_any <- TRUE

      ms_level_all <- c(ms_level_all, safe_numeric(scan_tbl$msLevel))
      rt_all <- c(rt_all, safe_numeric(scan_tbl$retentionTime))
      peaks_all <- c(peaks_all, safe_numeric(scan_tbl$peaksCount))
      tic_all <- c(tic_all, safe_numeric(scan_tbl$totIonCurrent))
      precursor_all <- c(precursor_all, safe_numeric(scan_tbl$precursorMZ))
      seq_all <- c(seq_all, safe_numeric(scan_tbl$seqNum))
      filter_all <- c(filter_all, as.character(scan_tbl$filterString))
      header_polarity_all <- c(
        header_polarity_all,
        normalise_header_polarity(scan_tbl$polarity)
      )

      log_msg(
        file_name, " | header chunk ", chunk_id, "/", n_chunks,
        " | scans ", first_scan, "-", last_scan, "/", n_scans
      )
      rm(h_raw, hdt, scan_tbl)
      invisible(gc(FALSE))
    }

    if (!wrote_any || !file.exists(partial_header_csv)) {
      stop("No scan-header CSV was written.")
    }

    # Rename only after all chunks completed successfully.
    if (file.exists(final_header_csv)) unlink(final_header_csv)
    if (!file.rename(partial_header_csv, final_header_csv)) {
      stop("Could not finalize scan-header CSV: ", final_header_csv)
    }

    ms_level_all <- safe_integer(ms_level_all)
    rt_valid <- rt_all[is.finite(rt_all)]
    ms1_idx <- which(ms_level_all == 1L)
    ms2_idx <- which(ms_level_all == 2L)
    ms3_idx <- which(ms_level_all >= 3L)
    filter_hint <- normalise_filter_hint(filter_all)

    # Polarity from chromatogramHeader is the primary mzR metadata source.
    chrom_polarity_values <- character()
    chrom_polarity_status <- "UNAVAILABLE"
    if (!is.null(ch) && nrow(as.data.frame(ch))) {
      chdt <- as.data.table(as.data.frame(ch))
      if ("polarity" %in% names(chdt)) {
        chrom_polarity_values <- unique(normalise_chrom_polarity(chdt$polarity))
        chrom_polarity_values <- chrom_polarity_values[
          !is.na(chrom_polarity_values)
        ]
        if (length(chrom_polarity_values) == 1L &&
            chrom_polarity_values == "positive") {
          chrom_polarity_status <- "POSITIVE"
        } else if (length(chrom_polarity_values) == 1L &&
                   chrom_polarity_values == "negative") {
          chrom_polarity_status <- "NEGATIVE"
        } else if (length(chrom_polarity_values) > 1L &&
                   any(chrom_polarity_values == "positive") &&
                   any(chrom_polarity_values == "negative")) {
          chrom_polarity_status <- "MIXED"
        } else {
          chrom_polarity_status <- "UNKNOWN_OR_NOT_SET"
        }
      }
      chdt[, file_name := file_name]
      write_dt(chdt, chrom_csv)
    } else {
      write_dt(
        data.table(file_name = file_name, status = "CHROMATOGRAM_HEADER_UNAVAILABLE"),
        chrom_csv
      )
    }

    # Fallback filterString hints are reported separately, never silently
    # substituted for explicit polarity metadata.
    filter_polarity_status <- if (sum(filter_hint$positive_hint) > 0L &&
                                  sum(filter_hint$negative_hint) == 0L) {
      "POSITIVE_HINT_ONLY"
    } else if (sum(filter_hint$negative_hint) > 0L &&
               sum(filter_hint$positive_hint) == 0L) {
      "NEGATIVE_HINT_ONLY"
    } else if (sum(filter_hint$negative_hint) > 0L &&
               sum(filter_hint$positive_hint) > 0L) {
      "MIXED_HINTS"
    } else {
      "NO_POLARITY_HINT"
    }

    if (!is.null(inst)) {
      write_dt(
        flatten_metadata(inst, file_name, "instrumentInfo"),
        instrument_csv
      )
    } else {
      write_dt(
        data.table(file_name = file_name, metadata_type = "instrumentInfo",
                   field = NA_character_, value = NA_character_),
        instrument_csv
      )
    }

    write_dt(
      flatten_metadata(ri, file_name, "runInfo"),
      runinfo_csv
    )

    rt_decreasing <- if (length(rt_valid) >= 2L) sum(diff(rt_valid) < 0, na.rm = TRUE) else 0L
    seq_dup <- if (length(seq_all)) sum(duplicated(seq_all[is.finite(seq_all)])) else 0L

    n_ms1 <- length(ms1_idx)
    n_ms2 <- length(ms2_idx)
    n_ms3plus <- length(ms3_idx)
    n_mslevel_missing <- sum(is.na(ms_level_all))

    ms1_tic <- tic_all[ms_level_all == 1L & is.finite(tic_all)]
    ms1_peaks <- peaks_all[ms_level_all == 1L & is.finite(peaks_all)]
    ms2_precursor <- precursor_all[ms_level_all == 2L]
    ms2_precursor_missing <- if (length(ms2_precursor)) {
      sum(!is.finite(ms2_precursor))
    } else {
      NA_integer_
    }

    run_scan_count <- as.integer(ri$scanCount)
    scan_count_match <- identical(as.integer(length(ms_level_all)), run_scan_count)

    if (n_ms1 > 0L && scan_count_match && length(rt_valid) > 0L) {
      read_assessment <- "PASS"
    } else {
      read_assessment <- "REVIEW"
    }

    if (chrom_polarity_status == "POSITIVE") {
      polarity_assessment <- "POSITIVE_CONFIRMED_BY_CHROMATOGRAM_HEADER"
    } else if (chrom_polarity_status == "NEGATIVE") {
      polarity_assessment <- "NEGATIVE_CONFLICTS_WITH_HILIC_POS_METHOD"
    } else if (chrom_polarity_status == "MIXED") {
      polarity_assessment <- "MIXED_POLARITY_REVIEW"
    } else if (filter_polarity_status == "POSITIVE_HINT_ONLY") {
      polarity_assessment <- "POSITIVE_FILTERSTRING_HINT_ONLY"
    } else {
      polarity_assessment <- "POLARITY_NOT_CONFIRMED_IN_SCAN_METADATA"
    }

    if (chrom_polarity_status %in% c("NEGATIVE", "MIXED")) {
      read_assessment <- "REVIEW_POLARITY_CONFLICT"
    }

    # Per-file summary. Retention time is reported in seconds, as documented
    # by mzR::header().
    summary_row <- data.table(
      file_name = file_name,
      file_path = file_path,
      sample_code = map_row$sample_code,
      sample_type = map_row$sample_type_workbook,
      genotype = map_row$genotype,
      age_months = as.numeric(map_row$age_months),
      sex = map_row$sex,
      file_size_bytes = file_size,
      file_mtime = file_mtime,
      mzR_version = mzR_version,
      Rcpp_version = Rcpp_version,
      read_status = "SUCCESS",
      file_assessment = read_assessment,
      runinfo_scan_count = run_scan_count,
      header_scan_count = length(ms_level_all),
      scan_count_match = scan_count_match,
      n_ms1 = n_ms1,
      n_ms2 = n_ms2,
      n_ms3plus = n_ms3plus,
      n_mslevel_missing = n_mslevel_missing,
      rt_min_sec = if (length(rt_valid)) min(rt_valid) else NA_real_,
      rt_max_sec = if (length(rt_valid)) max(rt_valid) else NA_real_,
      rt_span_min = if (length(rt_valid)) (max(rt_valid) - min(rt_valid)) / 60 else NA_real_,
      n_rt_missing = sum(!is.finite(rt_all)),
      n_rt_decreasing_steps = rt_decreasing,
      n_duplicate_seqNum = seq_dup,
      ms1_peaks_min = if (length(ms1_peaks)) min(ms1_peaks) else NA_real_,
      ms1_peaks_median = if (length(ms1_peaks)) median(ms1_peaks) else NA_real_,
      ms1_peaks_max = if (length(ms1_peaks)) max(ms1_peaks) else NA_real_,
      ms1_TIC_median = if (length(ms1_tic)) median(ms1_tic) else NA_real_,
      ms1_TIC_max = if (length(ms1_tic)) max(ms1_tic) else NA_real_,
      n_ms2_precursor_mz_missing = ms2_precursor_missing,
      n_filterString_positive_hints = sum(filter_hint$positive_hint),
      n_filterString_negative_hints = sum(filter_hint$negative_hint),
      filterString_polarity_status = filter_polarity_status,
      scan_header_polarity_values = paste(unique(header_polarity_all), collapse = ";"),
      chromatogramHeader_polarity_values = paste(chrom_polarity_values, collapse = ";"),
      chromatogramHeader_polarity_status = chrom_polarity_status,
      polarity_assessment = polarity_assessment,
      scan_header_csv = final_header_csv,
      runinfo_csv = runinfo_csv,
      chromatogram_header_csv = chrom_csv,
      instrument_info_csv = instrument_csv,
      warning_messages = paste(unique(warning_messages), collapse = " || "),
      elapsed_seconds = round(as.numeric(difftime(Sys.time(), file_start, units = "secs")), 2)
    )

    list(summary = summary_row, success = TRUE)
  }, error = function(e) {
    if (file.exists(partial_header_csv)) unlink(partial_header_csv)
    list(
      summary = data.table(
        file_name = file_name,
        file_path = file_path,
        sample_code = map_row$sample_code,
        sample_type = map_row$sample_type_workbook,
        genotype = map_row$genotype,
        age_months = as.numeric(map_row$age_months),
        sex = map_row$sex,
        file_size_bytes = file_size,
        file_mtime = file_mtime,
        mzR_version = mzR_version,
        Rcpp_version = Rcpp_version,
        read_status = "FAILED",
        file_assessment = "FAILED_TO_READ_SCAN_HEADERS",
        runinfo_scan_count = NA_integer_,
        header_scan_count = NA_integer_,
        scan_count_match = NA,
        n_ms1 = NA_integer_,
        n_ms2 = NA_integer_,
        n_ms3plus = NA_integer_,
        n_mslevel_missing = NA_integer_,
        rt_min_sec = NA_real_,
        rt_max_sec = NA_real_,
        rt_span_min = NA_real_,
        n_rt_missing = NA_integer_,
        n_rt_decreasing_steps = NA_integer_,
        n_duplicate_seqNum = NA_integer_,
        n_ms2_precursor_mz_missing = NA_integer_,
        filterString_polarity_status = NA_character_,
        chromatogramHeader_polarity_values = NA_character_,
        chromatogramHeader_polarity_status = NA_character_,
        polarity_assessment = NA_character_,
        error_message = conditionMessage(e),
        warning_messages = paste(unique(warning_messages), collapse = " || "),
        scan_header_csv = NA_character_,
        elapsed_seconds = round(as.numeric(difftime(Sys.time(), file_start, units = "secs")), 2)
      ),
      success = FALSE
    )
  }, finally = {
    if (!is.null(ms_obj)) {
      # mzR registers an S4 close method for mzRpwiz objects.
      try(BiocGenerics::close(ms_obj), silent = TRUE)
    }
    invisible(gc(FALSE))
  })

  result
}

# ----------------------------- SERIAL EXECUTION ------------------------------

files_to_process <- mapping
processed_this_run <- 0L
stop_due_to_error <- FALSE

for (i in seq_len(nrow(files_to_process))) {
  row <- files_to_process[i]

  if (is_completed_unchanged(row)) {
    log_msg("SKIP unchanged completed file: ", row$file_name)
    next
  }

  if (processed_this_run >= MAX_FILES_PER_RUN) {
    log_msg("MAX_FILES_PER_RUN reached. Stop and resume in a later run.")
    break
  }

  log_msg(
    "START file ", i, "/", nrow(files_to_process), ": ",
    row$file_name, " | ", row$sample_code, " | ",
    row$sample_type_workbook
  )

  res <- process_one_file(row)
  update_checkpoint(res$summary)
  processed_this_run <- processed_this_run + 1L

  if (isTRUE(res$success)) {
    log_msg(
      "SUCCESS: ", row$file_name,
      " | assessment=", res$summary$file_assessment,
      " | MS1=", res$summary$n_ms1,
      " | MS2=", res$summary$n_ms2,
      " | elapsed=", res$summary$elapsed_seconds, " sec"
    )
  } else {
    log_msg(
      "FAILED: ", row$file_name,
      " | ", res$summary$error_message
    )
    if (STOP_AFTER_FIRST_FILE_READ_ERROR) {
      stop_due_to_error <- TRUE
      log_msg(
        "STOP_AFTER_FIRST_FILE_READ_ERROR=TRUE; remaining files were not attempted."
      )
      break
    }
  }
}

# ----------------------------- FINAL TABLES ----------------------------------

if (nrow(checkpoint)) {
  setorder(checkpoint, sample_type, genotype, age_months, sample_code)
  write_dt(checkpoint, FINAL_SUMMARY_FILE)
}

# Build a compact index of per-file scan-header CSVs.
if (nrow(checkpoint)) {
  index <- checkpoint[, .(
    file_name, sample_code, sample_type, genotype, age_months, sex,
    read_status, file_assessment, scan_header_csv, runinfo_csv,
    chromatogram_header_csv, instrument_info_csv
  )]
  write_dt(index, file.path(OUT_DIR, "SCAN_HEADER_FILES_INDEX.csv"))
} else {
  index <- data.table()
}

# Separate warning/error audit.
if (nrow(checkpoint)) {
  warning_audit <- checkpoint[
    (!is.na(warning_messages) & nzchar(warning_messages)) |
      (read_status != "SUCCESS"),
    .(file_name, sample_code, read_status, warning_messages,
      error_message = if ("error_message" %in% names(checkpoint)) error_message else NA_character_)
  ]
  write_dt(warning_audit, file.path(OUT_DIR, "SCAN_HEADER_WARNINGS_AND_ERRORS.csv"))
}

# Group-level count of file read statuses (file counts, not animal-level inference).
if (nrow(checkpoint)) {
  group_summary <- checkpoint[, .(
    n_files = .N,
    n_success = sum(read_status == "SUCCESS", na.rm = TRUE),
    n_failed = sum(read_status != "SUCCESS", na.rm = TRUE),
    n_pass = sum(file_assessment == "PASS", na.rm = TRUE),
    n_review = sum(file_assessment != "PASS", na.rm = TRUE),
    total_MS1_scans = sum(n_ms1, na.rm = TRUE),
    total_MS2_scans = sum(n_ms2, na.rm = TRUE)
  ), by = .(sample_type, genotype, age_months, sex)]
  write_dt(group_summary, file.path(OUT_DIR, "SCAN_HEADER_GROUP_SUMMARY.csv"))
}

report_lines <- c(
  "HILIC-HIP-positive scan-header-only audit",
  paste0("Completed: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  paste0("Mapping source: ", MAPPING_FILE),
  paste0("Output directory: ", OUT_DIR),
  "",
  paste0("Expected mapped files: ", EXPECTED_FILES),
  paste0("Expected biological files: ", EXPECTED_BIOLOGICAL),
  paste0("Expected QC files: ", EXPECTED_QC),
  paste0("Files processed in this run: ", processed_this_run),
  paste0("Checkpoint file records: ", nrow(checkpoint)),
  paste0("Successful scan-header reads: ",
         if (nrow(checkpoint)) sum(checkpoint$read_status == "SUCCESS", na.rm = TRUE) else 0L),
  paste0("Failed scan-header reads: ",
         if (nrow(checkpoint)) sum(checkpoint$read_status != "SUCCESS", na.rm = TRUE) else 0L),
  paste0("mzR version: ", mzR_version),
  paste0("Rcpp version: ", Rcpp_version),
  paste0("mzR load warnings: ",
         if (length(mzR_load_warnings)) paste(unique(mzR_load_warnings), collapse = " || ")
         else "None"),
  "",
  "SAFETY CONFIRMATION",
  "- Only mzR::header() was used to read scan metadata, in chunks.",
  "- No peaks(), spectra(), chromatogram(), chromatograms(), tic() or xcms functions were called.",
  "- No peak arrays or intensity vectors were extracted.",
  "- Files were processed serially; each mzR handle was closed after its file.",
  "- A checkpoint was written after every file.",
  "- Existing successful files are skipped on restart when file size and modification time are unchanged.",
  "",
  "INTERPRETATION",
  "- mzR::header() retentionTime is reported in seconds.",
  "- MS2 scans are reported but are not mandatory for a file to pass basic readability.",
  "- Explicit polarity is taken from chromatogramHeader when available; filterString hints are reported separately.",
  "- Missing explicit polarity metadata is a REVIEW item, not automatic proof of wrong polarity.",
  "- This audit validates scan-header readability only; it does not validate peak-array decoding or quantitative suitability.",
  "- A successful scan-header audit is not permission to run all XCMS batches. Only this HILIC-HIP-positive batch may be considered next."
)
writeLines(report_lines, file.path(OUT_DIR, "SCAN_HEADER_AUDIT_REPORT.txt"), useBytes = TRUE)

capture.output(sessionInfo(), file = file.path(OUT_DIR, "R_SESSION_INFO.txt"))

log_msg("Scan-header audit script finished.")
log_msg("Processed this run: ", processed_this_run)
log_msg("Checkpoint: ", CHECKPOINT_FILE)
log_msg("Final summary: ", FINAL_SUMMARY_FILE)

cat("\nHILIC-HIP-positive scan-header-only audit finished.\n")
cat("Output directory:\n", OUT_DIR, "\n")
cat("Summary:\n", FINAL_SUMMARY_FILE, "\n")
###############################################################################
