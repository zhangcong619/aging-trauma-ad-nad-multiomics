###############################################################################
# Stage 1.3.2.2.1.2 - RT Alignment Recovery and Feature-Level NAD QC
# Version: 1.0.2 | 2026-11-13
# PATCH: robust list-column CSV serialization, safe matrix export, and QC fixes.
#
# PURPOSE
#   Recover the MSV000087933 Figure 1 steady-state NAD metabolome batch from
#   the already-saved v1.1.1 XCMSnExp object. This script DOES NOT re-import
#   raw files and DOES NOT rerun findChromPeaks().
#
# INPUTS (read-only)
#   v1.1.1/03_RAW_XCMS_OBJECTS/
#     MSV000087933_FIG1_STEADY_STATE_NAD_METABOLOME_Aging-study-method_Brain_positive_XCMS_OBJECT.rds
#   v1.1.1/02_SAMPLE_METADATA/ALL_SAMPLE_METADATA_WITH_RAW_HEADER.csv
#   v1.1.1/04_FEATURE_TABLES/<batch>/FEATURE_INTENSITY_MATRIX_SAMPLE_BY_FEATURE.rds
#   v1.1.1/05_NAD_TARGETED_RECOVERY/<batch>_TARGET_ION_LIBRARY.csv (if present)
#
# METHOD
#   1. Load saved XCMSnExp object (348,066 detected chromatographic peaks).
#   2. Register BiocParallel SerialParam globally before XCMS operations.
#   3. Run Obiwarp adjustRtime on the saved object (no BPPARAM argument is
#      passed to the XCMSnExp method; its internal BiocParallel calls use the
#      registered global backend).
#   4. Re-group peaks and re-run gap filling because RT alignment invalidates
#      previous feature correspondence.
#   5. Rebuild the sample-by-feature matrix and feature-level QC annotations.
#   6. Re-match the embedded v1.1.1 NAD/pathway target ion library by MS1 mass.
#
# SAFETY
#   - The v1.1.1 source object and outputs are never overwritten.
#   - Each successful stage is saved as a separate checkpoint in this stage.
#   - If RT alignment fails, the script stops; it will not silently continue
#     with unaligned retention times.
#   - Blank subtype is recorded as unspecified (the source README does not
#     identify extraction/solvent/instrument blank subtype).
#   - The Figure 1 batch has no pooled QC samples; QC-RSD is therefore NA.
#   - MS1 exact-mass matches are candidates, not confirmed chemical IDs.
###############################################################################

options(stringsAsFactors = FALSE, scipen = 999)

# ================================ 1. CONFIG ==================================
PROJECT_ROOT <- "@AD8_ROOT@"
RESULT_ROOT <- file.path(PROJECT_ROOT, "Result2_AD_Global_Metabolic_Remodeling")
V1_1_1_DIR <- file.path(
  RESULT_ROOT,
  "Stage1_3_2_2_1_Raw_MS_Processing_and_NAD_Targeted_Recovery_v1_1_1"
)

BATCH_ID <- paste(
  "MSV000087933", "FIG1_STEADY_STATE_NAD_METABOLOME",
  "Aging-study-method", "Brain", "positive", sep = "__"
)
BATCH_DIR_NAME <- "MSV000087933_FIG1_STEADY_STATE_NAD_METABOLOME_Aging-study-method_Brain_positive"

INPUT_XCMS_OBJECT <- file.path(
  V1_1_1_DIR, "03_RAW_XCMS_OBJECTS",
  paste0(BATCH_DIR_NAME, "_XCMS_OBJECT.rds")
)
INPUT_METADATA <- file.path(
  V1_1_1_DIR, "02_SAMPLE_METADATA",
  "ALL_SAMPLE_METADATA_WITH_RAW_HEADER.csv"
)
INPUT_OLD_MATRIX <- file.path(
  V1_1_1_DIR, "04_FEATURE_TABLES", BATCH_DIR_NAME,
  "FEATURE_INTENSITY_MATRIX_SAMPLE_BY_FEATURE.rds"
)
# v1.1.1 writes this file using safe_filename(batch_id), which collapses
# repeated underscores. The resulting filename matches BATCH_DIR_NAME.
INPUT_TARGET_LIBRARY <- file.path(
  V1_1_1_DIR, "05_NAD_TARGETED_RECOVERY",
  paste0(BATCH_DIR_NAME, "_TARGET_ION_LIBRARY.csv")
)

OUT_DIR <- file.path(
  RESULT_ROOT,
  "Stage1_3_2_2_1_2_RT_Alignment_Recovery_and_Feature_Level_NAD_QC_v1_0"
)

# Preserve v1.1.1 processing parameters; do not retune in this recovery stage.
PEAK_GROUP_BW_SECONDS <- 8
PEAK_GROUP_BIN_SIZE <- 0.025
MIN_FRACTION_WITHIN_GROUP <- 0.50
MASS_TOLERANCES_PPM <- c(5, 10, 20)

# =========================== 2. OUTPUT DIRECTORIES ============================
DIRS <- c(
  "00_INPUT_AUDIT", "01_RT_ALIGNMENT", "02_REGROUPING",
  "03_FEATURE_TABLES", "04_FEATURE_QC", "05_NAD_TARGETED_QC",
  "06_BEFORE_AFTER_COMPARISON", "07_REPORT", "08_CHECKPOINTS"
)
for (d in DIRS) dir.create(file.path(OUT_DIR, d), recursive = TRUE, showWarnings = FALSE)
LOG_FILE <- file.path(OUT_DIR, "07_REPORT", "STAGE1_3_2_2_1_2_RUN_LOG.txt")

log_msg <- function(...) {
  msg <- paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " | ", paste(..., collapse = ""))
  cat(msg, "\n")
  cat(msg, "\n", file = LOG_FILE, append = TRUE)
}

# CSV does not support list columns. XCMS featureDefinitions can contain
# list-valued columns such as peakidx. Serialize each list cell for CSV only;
# the original XCMS object and the RDS feature definitions remain unchanged.
serialize_csv_cell <- function(z) {
  if (is.null(z) || length(z) == 0L) return("")

  if (is.factor(z)) z <- as.character(z)

  if (is.list(z)) {
    if (!length(z)) return("")
    vals <- vapply(z, serialize_csv_cell, character(1), USE.NAMES = FALSE)
    nms <- names(z)
    if (!is.null(nms) && length(nms) == length(vals)) {
      keep <- !is.na(nms) & nzchar(nms)
      vals[keep] <- paste0(nms[keep], "=", vals[keep])
    }
    return(paste(vals, collapse = ";"))
  }

  if (is.atomic(z)) {
    vals <- as.character(z)
    vals[is.na(vals)] <- ""
    return(paste(vals, collapse = ";"))
  }

  paste(capture.output(dput(z)), collapse = " ")
}

safe_write_csv <- function(x, path) {
  if (is.null(x)) stop("Cannot export NULL object to CSV: ", path)
  d <- as.data.frame(x, stringsAsFactors = FALSE, check.names = FALSE)

  list_cols <- names(d)[vapply(d, is.list, logical(1))]
  if (length(list_cols)) {
    for (nm in list_cols) {
      d[[nm]] <- vapply(
        d[[nm]], serialize_csv_cell, character(1), USE.NAMES = FALSE
      )
    }
  }

  # Fail early if an unsupported list column remains.
  remaining_list_cols <- names(d)[vapply(d, is.list, logical(1))]
  if (length(remaining_list_cols)) {
    stop("CSV export still contains list columns: ",
         paste(remaining_list_cols, collapse = ", "))
  }

  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  tmp <- tempfile(pattern = "csv_export_", tmpdir = dirname(path), fileext = ".csv")
  on.exit(if (file.exists(tmp)) unlink(tmp), add = TRUE)
  utils::write.csv(
    d, file = tmp, row.names = FALSE, na = "", fileEncoding = "UTF-8"
  )
  if (!file.exists(tmp) || file.info(tmp)$size <= 0) {
    stop("CSV export produced an empty file: ", path)
  }
  if (file.exists(path)) unlink(path)
  if (!file.rename(tmp, path)) {
    if (!file.copy(tmp, path, overwrite = TRUE)) {
      stop("Could not finalize CSV export: ", path)
    }
    unlink(tmp)
  }
  invisible(path)
}

# Startup self-test: verify that a list-column can be exported without the
# write.table / EncodeElement list-column error seen in the previous run.
.csv_test <- data.frame(feature_id = c("FT_TEST_1", "FT_TEST_2"),
                        stringsAsFactors = FALSE)
.csv_test$peakidx <- I(list(c(11L, 12L, 13L), integer(0)))
.csv_test_path <- tempfile(fileext = ".csv")
safe_write_csv(.csv_test, .csv_test_path)
.csv_test_read <- utils::read.csv(.csv_test_path, stringsAsFactors = FALSE,
                                  check.names = FALSE)
if (nrow(.csv_test_read) != 2L ||
    !identical(as.character(.csv_test_read$peakidx[1]), "11;12;13")) {
  stop("CSV list-column self-test failed; refusing to continue.")
}
unlink(.csv_test_path)
rm(.csv_test, .csv_test_path, .csv_test_read)

safe_median <- function(x) {
  x <- x[is.finite(x) & x > 0]
  if (!length(x)) return(NA_real_)
  stats::median(x)
}

safe_num <- function(x) {
  suppressWarnings(as.numeric(as.character(x)))
}

safe_filename <- function(x) {
  x <- gsub("[^A-Za-z0-9._-]+", "_", as.character(x))
  x <- gsub("_+", "_", x)
  substr(x, 1L, 120L)
}

normalise_sample_key <- function(x) {
  x <- gsub("\\\\", "/", as.character(x))
  x <- basename(x)
  x <- sub("\\.(mzML|mzXML|cdf|mzData)$", "", x, ignore.case = TRUE)
  tolower(trimws(x))
}

save_checkpoint <- function(x, stage, path) {
  payload <- list(
    stage = stage,
    batch_id = BATCH_ID,
    saved_at = as.character(Sys.time()),
    xcms_version = as.character(utils::packageVersion("xcms")),
    object = x
  )
  tmp <- paste0(path, ".tmp_", Sys.getpid())
  saveRDS(payload, tmp, compress = "gzip")
  if (!file.exists(tmp) || file.info(tmp)$size <= 0) stop("Checkpoint write failed: ", tmp)
  if (file.exists(path)) {
    backup <- paste0(path, ".previous")
    if (!file.copy(path, backup, overwrite = TRUE)) stop("Could not back up checkpoint: ", path)
    unlink(path)
  }
  if (!file.rename(tmp, path)) {
    if (!file.copy(tmp, path, overwrite = TRUE)) stop("Could not finalize checkpoint: ", path)
    unlink(tmp)
  }
  if (file.exists(paste0(path, ".previous"))) unlink(paste0(path, ".previous"))
  log_msg("Checkpoint saved | stage=", stage, " | file=", basename(path),
          " | size_MB=", round(file.info(path)$size / 1024^2, 2))
  invisible(path)
}

load_checkpoint <- function(path, expected_stage) {
  if (!file.exists(path)) return(NULL)
  z <- tryCatch(readRDS(path), error = function(e) {
    log_msg("Checkpoint read failed: ", basename(path), " | ", conditionMessage(e)); NULL
  })
  if (is.null(z) || !identical(z$batch_id, BATCH_ID) ||
      !identical(z$stage, expected_stage) || is.null(z$object)) return(NULL)
  z$object
}

# ============================= 3. PACKAGE CHECK ================================
required <- c("data.table", "BiocParallel", "MSnbase", "Biobase", "xcms", "mzR")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Missing required packages: ", paste(missing, collapse = ", "))
suppressPackageStartupMessages(library(data.table))

if (!identical(as.character(utils::packageVersion("xcms")), "4.10.1")) {
  stop("This recovery script is validated for xcms 4.10.1; installed version is ",
       as.character(utils::packageVersion("xcms")), ". Do not proceed without reviewing the API.")
}

if (!dir.exists(V1_1_1_DIR)) stop("v1.1.1 output directory not found: ", V1_1_1_DIR)
for (p in c(INPUT_XCMS_OBJECT, INPUT_METADATA, INPUT_OLD_MATRIX)) {
  if (!file.exists(p)) stop("Required input file not found: ", p)
}

# IMPORTANT: XCMSnExp::adjustRtime() and grouping methods use the registered
# BiocParallel default. On this Windows machine, force SerialParam globally.
# Do not pass BPPARAM to adjustRtime(XCMSnExp, ObiwarpParam).
try({
  reg <- BiocParallel::registered()
  for (nm in names(reg)) {
    prm <- reg[[nm]]
    if (methods::is(prm, "BiocParallelParam") && isTRUE(BiocParallel::bpisup(prm))) {
      try(BiocParallel::bpstop(prm), silent = TRUE)
    }
  }
}, silent = TRUE)
BiocParallel::register(BiocParallel::SerialParam(), default = TRUE)
if (!methods::is(BiocParallel::bpparam(), "SerialParam")) {
  stop("BiocParallel default backend is not SerialParam; aborting before XCMS operations.")
}

log_msg("Stage started: Stage 1.3.2.2.1.2 | script_version=1.0.2")
log_msg("R version: ", R.version.string)
log_msg("xcms version: ", as.character(utils::packageVersion("xcms")))
log_msg("BiocParallel default: ", paste(class(BiocParallel::bpparam()), collapse = "/"))
log_msg("Input XCMS object: ", INPUT_XCMS_OBJECT)
log_msg("Resume policy: existing aligned/grouped/filled checkpoints are reused; raw peak detection is never rerun.")

# ============================= 4. LOAD AND AUDIT ===============================
raw_meta <- utils::read.csv(INPUT_METADATA, check.names = FALSE, stringsAsFactors = FALSE)
need_cols <- c("batch_id", "file_path", "file_name", "sample_id", "sample_type", "group")
miss_cols <- setdiff(need_cols, names(raw_meta))
if (length(miss_cols)) stop("Metadata is missing columns: ", paste(miss_cols, collapse = ", "))
meta <- raw_meta[as.character(raw_meta$batch_id) == BATCH_ID, , drop = FALSE]
if (nrow(meta) != 22L) stop("Expected 22 metadata rows for Figure 1 batch; found ", nrow(meta))

# Load the saved final XCMSnExp object; this does not rerun peak detection.
x_input <- readRDS(INPUT_XCMS_OBJECT)
if (!methods::is(x_input, "XCMSnExp")) {
  stop("Saved object is not an XCMSnExp object. Class: ", paste(class(x_input), collapse = ", "))
}
if (!xcms::hasChromPeaks(x_input)) stop("Saved XCMS object does not contain chromatographic peaks.")

# Match metadata to the actual sample order stored in the XCMS object.
obj_pd <- tryCatch(Biobase::pData(x_input), error = function(e) NULL)
obj_names <- if (!is.null(obj_pd)) rownames(obj_pd) else NULL
if (is.null(obj_names) || length(obj_names) != nrow(meta)) {
  stop("Could not recover 22 sample names from XCMS phenoData; refusing to assume sample order.")
}
obj_keys <- normalise_sample_key(obj_names)
meta_keys_file <- normalise_sample_key(meta$file_name)
meta_keys_id <- normalise_sample_key(meta$sample_id)
idx <- match(obj_keys, meta_keys_file)
if (anyNA(idx)) idx <- match(obj_keys, meta_keys_id)
if (anyNA(idx) || anyDuplicated(idx)) {
  map_audit <- data.frame(
    object_sample = obj_names,
    object_key = obj_keys,
    metadata_file_name = NA_character_,
    metadata_sample_id = NA_character_
  )
  safe_write_csv(map_audit, file.path(OUT_DIR, "00_INPUT_AUDIT", "SAMPLE_ORDER_MAPPING_FAILED.csv"))
  stop("XCMS sample names could not be uniquely mapped to metadata; see SAMPLE_ORDER_MAPPING_FAILED.csv")
}
meta <- meta[idx, , drop = FALSE]
if (!identical(normalise_sample_key(meta$file_name), obj_keys) &&
    !identical(normalise_sample_key(meta$sample_id), obj_keys)) {
  stop("Metadata order does not match XCMS object order after matching.")
}

sample_type_norm <- tolower(trimws(as.character(meta$sample_type)))
group_norm <- tolower(trimws(as.character(meta$group)))
blank_idx <- which(sample_type_norm == "blank" | group_norm == "blank")
qc_idx <- which(grepl("(^|[^a-z])qc([^a-z]|$)|pooled.?qc", sample_type_norm) |
                  grepl("(^|[^a-z])qc([^a-z]|$)|pooled.?qc", group_norm))
bio_idx <- setdiff(seq_len(nrow(meta)), union(blank_idx, qc_idx))
if (length(blank_idx) != 2L || length(bio_idx) != 20L) {
  stop("Expected 20 biological samples and 2 blanks; found biological=", length(bio_idx),
       ", blank=", length(blank_idx), ", QC=", length(qc_idx))
}

input_peak_table <- xcms::chromPeaks(x_input, isFilledColumn = TRUE)
if ("is_filled" %in% colnames(input_peak_table)) {
  n_peaks_input <- sum(!as.logical(input_peak_table[, "is_filled"]))
  n_filled_input <- sum(as.logical(input_peak_table[, "is_filled"]))
} else {
  n_peaks_input <- nrow(input_peak_table)
  n_filled_input <- NA_integer_
}
input_has_features <- xcms::hasFeatures(x_input)
input_has_filled <- xcms::hasFilledChromPeaks(x_input)
input_has_rt <- xcms::hasAdjustedRtime(x_input)

input_audit <- data.frame(
  item = c("batch_id", "n_samples", "n_biological", "n_blank", "n_qc",
           "n_detected_chromatographic_peaks_excluding_filled", "n_gap_filled_peaks_in_input_object",
           "has_features", "has_filled_chrom_peaks", "has_adjusted_rtime",
           "xcms_version", "sample_order_verified"),
  value = c(BATCH_ID, nrow(meta), length(bio_idx), length(blank_idx), length(qc_idx),
            n_peaks_input, n_filled_input, input_has_features, input_has_filled, input_has_rt,
            as.character(utils::packageVersion("xcms")), TRUE),
  stringsAsFactors = FALSE
)
safe_write_csv(input_audit, file.path(OUT_DIR, "00_INPUT_AUDIT", "FIG1_INPUT_OBJECT_AUDIT.csv"))
safe_write_csv(meta, file.path(OUT_DIR, "00_INPUT_AUDIT", "FIG1_SAMPLE_METADATA_USED.csv"))

# Preserve a copy of the original object within this stage for audit/recovery.
backup_input <- file.path(OUT_DIR, "00_INPUT_AUDIT", "ORIGINAL_UNALIGNED_XCMS_OBJECT.rds")
if (!file.exists(backup_input)) {
  if (!file.copy(INPUT_XCMS_OBJECT, backup_input, overwrite = FALSE)) {
    stop("Could not preserve original unaligned XCMS object in stage output.")
  }
}

old_mat <- readRDS(INPUT_OLD_MATRIX)
if (!is.matrix(old_mat) || nrow(old_mat) != 22L) stop("Previous feature matrix is not a 22-row matrix.")
if (!is.null(rownames(old_mat))) {
  old_idx <- match(as.character(meta$sample_id), rownames(old_mat))
  if (anyNA(old_idx) || anyDuplicated(old_idx)) {
    stop("Previous matrix sample IDs cannot be uniquely matched to the validated metadata order.")
  }
  old_mat <- old_mat[old_idx, , drop = FALSE]
}
old_missing_mask <- !is.finite(old_mat) | old_mat <= 0
old_summary <- data.frame(
  stage = "v1.1.1_unaligned",
  n_samples = nrow(old_mat),
  n_features = ncol(old_mat),
  missing_all_percent = 100 * mean(old_missing_mask),
  missing_biological_percent = 100 * mean(old_missing_mask[bio_idx, , drop = FALSE]),
  stringsAsFactors = FALSE
)
safe_write_csv(old_summary, file.path(OUT_DIR, "06_BEFORE_AFTER_COMPARISON", "FIG1_PRE_ALIGNMENT_MATRIX_SUMMARY.csv"))
log_msg("Input audit passed | samples=22 | biological=20 | blanks=2 | peaks=", n_peaks_input,
        " | features_before=", ncol(old_mat), " | hasAdjustedRtime=", input_has_rt)

# ============================= 5. RT ALIGNMENT ================================
ALIGN_CP <- file.path(OUT_DIR, "08_CHECKPOINTS", "FIG1_ALIGNED_XCMS_OBJECT.rds")

x_aligned <- load_checkpoint(ALIGN_CP, "aligned")
if (!is.null(x_aligned)) {
  if (!xcms::hasAdjustedRtime(x_aligned)) stop("Aligned checkpoint exists but hasAdjustedRtime() is FALSE.")
  log_msg("Loaded existing aligned checkpoint; Obiwarp will not be repeated.")
} else if (input_has_rt) {
  # If the input object already has alignment, preserve it as aligned checkpoint.
  x_aligned <- x_input
  save_checkpoint(x_aligned, "aligned", ALIGN_CP)
  log_msg("Input object already had adjusted retention times; reused without re-alignment.")
} else {
  log_msg("Obiwarp RT alignment started | backend=SerialParam | samples=22")
  x_aligned <- tryCatch(
    xcms::adjustRtime(x_input, param = xcms::ObiwarpParam()),
    error = function(e) {
      log_msg("Obiwarp RT alignment FAILED: ", conditionMessage(e))
      NULL
    }
  )
  if (is.null(x_aligned)) {
    stop("RT alignment failed. Original v1.1.1 object remains untouched; inspect run log.")
  }
  if (!xcms::hasAdjustedRtime(x_aligned)) {
    stop("adjustRtime returned an object without adjusted retention times; stopping.")
  }
  if (nrow(xcms::chromPeaks(x_aligned)) != n_peaks_input) {
    stop("Chromatographic peak count changed during RT alignment unexpectedly; stopping for review.")
  }
  save_checkpoint(x_aligned, "aligned", ALIGN_CP)
  log_msg("Obiwarp RT alignment completed and checkpointed.")
}

# Peak-level RT-shift diagnostics: compare the same chromatographic peak IDs.
rt_shift_rows <- list()
raw_pk_by_sample <- tryCatch(xcms::chromPeaks(x_input, bySample = TRUE, isFilledColumn = TRUE), error = function(e) NULL)
adj_pk_by_sample <- tryCatch(xcms::chromPeaks(x_aligned, bySample = TRUE, isFilledColumn = TRUE), error = function(e) NULL)
if (!is.null(raw_pk_by_sample) && !is.null(adj_pk_by_sample) &&
    length(raw_pk_by_sample) == nrow(meta) && length(adj_pk_by_sample) == nrow(meta)) {
  for (i in seq_len(nrow(meta))) {
    rp <- as.data.frame(raw_pk_by_sample[[i]])
    ap <- as.data.frame(adj_pk_by_sample[[i]])
    if ("is_filled" %in% names(rp)) rp <- rp[!as.logical(rp$is_filled), , drop = FALSE]
    if ("is_filled" %in% names(ap)) ap <- ap[!as.logical(ap$is_filled), , drop = FALSE]
    if (nrow(rp) && nrow(ap) && "rt" %in% names(rp) && "rt" %in% names(ap)) {
      common <- intersect(rownames(rp), rownames(ap))
      if (!length(common)) {
        delta <- numeric()
      } else {
        delta <- safe_num(ap[common, "rt"]) - safe_num(rp[common, "rt"])
        delta <- delta[is.finite(delta)]
      }
    } else delta <- numeric()
    rt_shift_rows[[i]] <- data.frame(
      sample_id = as.character(meta$sample_id[i]),
      sample_type = as.character(meta$sample_type[i]),
      group = as.character(meta$group[i]),
      n_matched_chrom_peaks = length(delta),
      median_rt_shift_seconds = if (length(delta)) stats::median(delta) else NA_real_,
      median_absolute_rt_shift_seconds = if (length(delta)) stats::median(abs(delta)) else NA_real_,
      q95_absolute_rt_shift_seconds = if (length(delta)) as.numeric(stats::quantile(abs(delta), 0.95, names = FALSE)) else NA_real_,
      max_absolute_rt_shift_seconds = if (length(delta)) max(abs(delta)) else NA_real_,
      stringsAsFactors = FALSE
    )
  }
  rt_shift_table <- do.call(rbind, rt_shift_rows)
  safe_write_csv(rt_shift_table, file.path(OUT_DIR, "01_RT_ALIGNMENT", "FIG1_RT_SHIFT_BY_SAMPLE.csv"))
} else {
  rt_shift_table <- data.frame()
  log_msg("Warning: peak-level RT-shift table could not be computed from chromPeaks(bySample=TRUE).")
}

# ============================= 6. RE-GROUP AND FILL =============================
GROUP_CP <- file.path(OUT_DIR, "08_CHECKPOINTS", "FIG1_GROUPED_XCMS_OBJECT.rds")
FILL_CP <- file.path(OUT_DIR, "08_CHECKPOINTS", "FIG1_FILLED_XCMS_OBJECT.rds")

sample_groups <- as.character(meta$group)
sample_groups[is.na(sample_groups) | !nzchar(sample_groups)] <- "Biological_unassigned"
sample_groups[blank_idx] <- "Blank"
sample_groups[qc_idx] <- "QC"
sample_groups <- factor(sample_groups)

x_grouped <- load_checkpoint(GROUP_CP, "grouped")
if (!is.null(x_grouped)) {
  if (!xcms::hasFeatures(x_grouped)) stop("Grouped checkpoint does not contain feature definitions.")
  log_msg("Loaded grouped checkpoint; groupChromPeaks will not be repeated.")
} else {
  log_msg("Peak grouping started on aligned object | groups=", paste(names(table(sample_groups)),
          as.integer(table(sample_groups)), sep = ":", collapse = ";"))
  min_fraction <- if (length(unique(sample_groups)) >= 2L) MIN_FRACTION_WITHIN_GROUP else 0.20
  x_grouped <- tryCatch(
    xcms::groupChromPeaks(
      x_aligned,
      param = xcms::PeakDensityParam(
        sampleGroups = sample_groups,
        bw = PEAK_GROUP_BW_SECONDS,
        minFraction = min_fraction,
        binSize = PEAK_GROUP_BIN_SIZE
      )
    ),
    error = function(e) {
      log_msg("Peak grouping FAILED: ", conditionMessage(e)); NULL
    }
  )
  if (is.null(x_grouped) || !xcms::hasFeatures(x_grouped)) {
    stop("Peak grouping failed after RT alignment. Aligned checkpoint retained.")
  }
  save_checkpoint(x_grouped, "grouped", GROUP_CP)
}

x_filled <- load_checkpoint(FILL_CP, "filled")
if (!is.null(x_filled)) {
  if (!xcms::hasFilledChromPeaks(x_filled)) stop("Filled checkpoint does not contain gap-filled peaks.")
  log_msg("Loaded filled checkpoint; fillChromPeaks will not be repeated.")
} else {
  log_msg("Gap filling started on aligned/grouped object.")
  x_filled <- tryCatch(
    xcms::fillChromPeaks(x_grouped, param = xcms::ChromPeakAreaParam()),
    error = function(e) {
      log_msg("Gap filling FAILED: ", conditionMessage(e)); NULL
    }
  )
  if (is.null(x_filled) || !xcms::hasFilledChromPeaks(x_filled)) {
    stop("Gap filling failed. Grouped checkpoint retained.")
  }
  save_checkpoint(x_filled, "filled", FILL_CP)
}

# ============================= 7. REBUILD FEATURE MATRIX =========================
fd0 <- as.data.frame(xcms::featureDefinitions(x_filled))
if (!nrow(fd0)) stop("No feature definitions available after aligned regrouping.")
feature_ids <- rownames(fd0)
if (is.null(feature_ids) || anyNA(feature_ids) || any(!nzchar(feature_ids))) {
  feature_ids <- sprintf("FT%05d", seq_len(nrow(fd0)))
}
fd0$feature_id <- as.character(feature_ids)
fd <- as.data.frame(fd0)

fv <- as.matrix(xcms::featureValues(x_filled, value = "into"))
if (is.null(dim(fv))) stop("featureValues did not return a matrix.")

if (nrow(fv) == nrow(fd) && ncol(fv) == nrow(meta)) {
  # XCMS commonly returns feature x sample. Explicitly align sample columns.
  if (!is.null(colnames(fv))) {
    fv_keys <- normalise_sample_key(colnames(fv))
    ix <- match(obj_keys, fv_keys)
    if (anyNA(ix) || anyDuplicated(ix)) {
      stop("Could not uniquely align featureValues columns to XCMS sample order.")
    }
    fv <- fv[, ix, drop = FALSE]
  } else {
    log_msg("Warning: featureValues has no sample column names; using verified XCMS object order.")
  }
  if (!is.null(rownames(fv)) && !is.null(rownames(fd0))) {
    ix_feature <- match(rownames(fd0), rownames(fv))
    if (anyNA(ix_feature) || anyDuplicated(ix_feature)) {
      stop("Could not align featureValues rows to featureDefinitions.")
    }
    fv <- fv[ix_feature, , drop = FALSE]
  }
  mat <- t(fv)
} else if (nrow(fv) == nrow(meta) && ncol(fv) == nrow(fd)) {
  # Less common sample x feature orientation.
  if (!is.null(rownames(fv))) {
    fv_keys <- normalise_sample_key(rownames(fv))
    ix <- match(obj_keys, fv_keys)
    if (anyNA(ix) || anyDuplicated(ix)) {
      stop("Could not uniquely align featureValues rows to XCMS sample order.")
    }
    fv <- fv[ix, , drop = FALSE]
  } else {
    log_msg("Warning: featureValues has no sample row names; using verified XCMS object order.")
  }
  if (!is.null(colnames(fv)) && !is.null(rownames(fd0))) {
    ix_feature <- match(rownames(fd0), colnames(fv))
    if (anyNA(ix_feature) || anyDuplicated(ix_feature)) {
      stop("Could not align featureValues columns to featureDefinitions.")
    }
    fv <- fv[, ix_feature, drop = FALSE]
  }
  mat <- fv
} else {
  stop("featureValues dimensions do not match samples/features: ", paste(dim(fv), collapse = "x"),
       "; expected ", nrow(fd), " features and ", nrow(meta), " samples.")
}

if (anyDuplicated(fd$feature_id)) stop("Duplicate feature IDs were generated.")
rownames(mat) <- as.character(meta$sample_id)
colnames(mat) <- as.character(fd$feature_id)
storage.mode(mat) <- "numeric"

FEATURE_DIR <- file.path(OUT_DIR, "03_FEATURE_TABLES")
dir.create(FEATURE_DIR, recursive = TRUE, showWarnings = FALSE)
# Save R-native objects first. CSV is a secondary, human-readable export.
saveRDS(mat, file.path(FEATURE_DIR, "FIG1_ALIGNED_FEATURE_INTENSITY_MATRIX_SAMPLE_BY_FEATURE.rds"), compress = "gzip")
saveRDS(fd0, file.path(FEATURE_DIR, "FIG1_ALIGNED_FEATURE_DEFINITIONS_NATIVE.rds"), compress = "gzip")
safe_write_csv(fd, file.path(FEATURE_DIR, "FIG1_ALIGNED_FEATURE_DEFINITIONS.csv"))
write_matrix <- as.data.frame(mat, check.names = FALSE)
write_matrix$sample_id <- rownames(mat)
write_matrix <- write_matrix[, c("sample_id", setdiff(names(write_matrix), "sample_id")), drop = FALSE]
safe_write_csv(write_matrix,
               file.path(FEATURE_DIR, "FIG1_ALIGNED_FEATURE_INTENSITY_MATRIX_SAMPLES_BY_FEATURES.csv"))
log_msg("Feature matrix exported | samples=", nrow(mat), " | features=", ncol(mat))

# ============================= 8. FEATURE-LEVEL QC ===============================
qc_rows <- vector("list", ncol(mat))
for (j in seq_len(ncol(mat))) {
  x <- mat[, j]
  detected <- is.finite(x) & x > 0
  bio <- x[bio_idx]
  blank <- x[blank_idx]
  qc <- if (length(qc_idx)) x[qc_idx] else numeric()
  bio_det <- is.finite(bio) & bio > 0
  blank_det <- is.finite(blank) & blank > 0
  bio_med <- safe_median(bio)
  blank_med <- safe_median(blank)
  blank_to_bio <- if (is.finite(blank_med) && is.finite(bio_med) && bio_med > 0) blank_med / bio_med else NA_real_
  qc_mean <- if (length(qc) >= 1L) mean(qc[is.finite(qc) & qc > 0], na.rm = TRUE) else NA_real_
  qc_sd <- if (sum(is.finite(qc) & qc > 0) >= 2L) stats::sd(qc[is.finite(qc) & qc > 0]) else NA_real_
  qc_rsd <- if (is.finite(qc_mean) && qc_mean > 0 && is.finite(qc_sd)) 100 * qc_sd / qc_mean else NA_real_
  blank_class <- if (sum(blank_det) > 0L && sum(bio_det) == 0L) {
    "BLANK_ONLY"
  } else if (sum(blank_det) == 0L) {
    "NOT_DETECTED_IN_TWO_BLANKS"
  } else if (!is.finite(blank_to_bio)) {
    "BLANK_DETECTED_RATIO_NOT_ESTIMABLE"
  } else if (blank_to_bio >= 1) {
    "HIGH_BLANK_TO_BIO_RATIO_GE_1"
  } else if (blank_to_bio >= 0.30) {
    "MODERATE_BLANK_TO_BIO_RATIO_0.30_TO_1"
  } else {
    "LOW_BLANK_TO_BIO_RATIO_LT_0.30"
  }
  qc_rows[[j]] <- data.frame(
    feature_id = colnames(mat)[j],
    n_biological_detected = sum(bio_det),
    biological_detection_fraction = mean(bio_det),
    biological_median_intensity = bio_med,
    n_blank_detected = sum(blank_det),
    blank_detection_fraction = mean(blank_det),
    blank_median_intensity = blank_med,
    blank_to_biological_median_ratio = blank_to_bio,
    blank_qc_class = blank_class,
    qc_n_detected = sum(is.finite(qc) & qc > 0),
    qc_RSD_percent = qc_rsd,
    qc_RSD_estimable = is.finite(qc_rsd),
    blank_subtype = "Not specified in original source README",
    stringsAsFactors = FALSE
  )
}
feature_qc <- do.call(rbind, qc_rows)
feature_qc <- merge(feature_qc, fd, by = "feature_id", all.x = TRUE, sort = FALSE)
feature_qc <- feature_qc[match(colnames(mat), feature_qc$feature_id), , drop = FALSE]
if (anyNA(feature_qc$feature_id)) stop("Feature QC table could not be restored to matrix feature order.")

QC_DIR <- file.path(OUT_DIR, "04_FEATURE_QC")
safe_write_csv(feature_qc, file.path(QC_DIR, "FIG1_ALIGNED_FEATURE_LEVEL_QC.csv"))
safe_write_csv(feature_qc[feature_qc$blank_qc_class == "BLANK_ONLY", , drop = FALSE],
               file.path(QC_DIR, "FIG1_ALIGNED_BLANK_ONLY_FEATURES.csv"))
safe_write_csv(feature_qc[feature_qc$blank_qc_class == "HIGH_BLANK_TO_BIO_RATIO_GE_1", , drop = FALSE],
               file.path(QC_DIR, "FIG1_ALIGNED_HIGH_BLANK_RATIO_FEATURES.csv"))
safe_write_csv(feature_qc[feature_qc$blank_qc_class == "MODERATE_BLANK_TO_BIO_RATIO_0.30_TO_1", , drop = FALSE],
               file.path(QC_DIR, "FIG1_ALIGNED_MODERATE_BLANK_RATIO_FEATURES.csv"))

sample_qc <- data.frame(
  sample_id = rownames(mat),
  sample_type = as.character(meta$sample_type),
  group = as.character(meta$group),
  n_features_detected = rowSums(is.finite(mat) & mat > 0),
  n_features_missing = rowSums(!is.finite(mat) | mat <= 0),
  missing_percent = 100 * rowMeans(!is.finite(mat) | mat <= 0),
  stringsAsFactors = FALSE
)
safe_write_csv(sample_qc, file.path(QC_DIR, "FIG1_ALIGNED_SAMPLE_MISSINGNESS_QC.csv"))

# ============================= 9. NAD TARGETED QC ===============================
# ============================== 8. TARGET LIBRARY ===============================

ATOMIC_MASS <- c(
  C = 12.00000000000,
  H = 1.00782503223,
  N = 14.00307400443,
  O = 15.99491461957,
  P = 30.97376199842,
  S = 31.97207117440
)

PROTON_MASS <- 1.007276466621
SODIUM_CATION_MASS <- 22.989218
ELECTRON_MASS <- 0.000548579909
C13_SHIFT <- 1.00335483507
D2_SHIFT <- 1.00627674589

formula_mass <- function(formula) {
  if (is.na(formula) || !nzchar(formula)) return(NA_real_)
  tokens <- regmatches(
    formula,
    gregexpr("[A-Z][a-z]?[0-9]*", formula, perl = TRUE)
  )[[1]]
  if (!length(tokens)) return(NA_real_)

  total <- 0
  for (tok in tokens) {
    el <- sub("^([A-Z][a-z]?).*$", "\\1", tok, perl = TRUE)
    nn <- sub("^[A-Z][a-z]?", "", tok, perl = TRUE)
    n <- if (nzchar(nn)) as.numeric(nn) else 1
    if (!el %in% names(ATOMIC_MASS)) return(NA_real_)
    total <- total + ATOMIC_MASS[[el]] * n
  }
  total
}

compound_ref <- data.table(
  compound = c(
    "NAD+", "NADH", "NADP+", "NADPH", "NMN", "NR", "NAM", "Nicotinic acid",
    "Tryptophan", "Kynurenine", "3-Hydroxykynurenine",
    "3-Hydroxyanthranilic acid", "Kynurenic acid", "Anthranilic acid",
    "Quinolinic acid", "Picolinic acid", "N1-Methylnicotinamide",
    "N1-Methyl-2-pyridone-5-carboxamide", "N1-Methyl-4-pyridone-3-carboxamide",
    "ADP-ribose", "AMP", "Nicotinic acid mononucleotide"
  ),
  formula = c(
    "C21H27N7O14P2", "C21H29N7O14P2",
    "C21H28N7O17P3", "C21H30N7O17P3",
    "C11H15N2O8P", "C11H15N2O5",
    "C6H6N2O", "C6H5NO2",
    "C11H12N2O2", "C10H12N2O3", "C10H12N2O4",
    "C7H7NO3", "C10H7NO3", "C7H7NO2",
    "C7H5NO4", "C6H5NO2", "C7H8N2O",
    "C7H8N2O2", "C7H8N2O2",
    "C15H23N5O14P2", "C10H14N5O7P", "C11H15N2O9P"
  ),
  pathway = c(
    "NAD salvage/redox", "NAD salvage/redox", "NADP redox", "NADP redox",
    "NAM salvage", "NR salvage", "NAM salvage/catabolism",
    "Preiss-Handler/de novo NAD precursor",
    "Tryptophan-kynurenine de novo pathway",
    "Tryptophan-kynurenine de novo pathway",
    "Tryptophan-kynurenine de novo pathway",
    "Tryptophan-kynurenine de novo pathway",
    "Tryptophan-kynurenine de novo pathway",
    "Tryptophan-kynurenine de novo pathway",
    "Tryptophan-kynurenine de novo pathway",
    "Preiss-Handler/de novo NAD precursor",
    "NAM catabolism",
    "NAM catabolism", "NAM catabolism",
    "NAD breakdown", "Nucleotide context", "Preiss-Handler pathway"
  ),
  role = c(
    "Direct NAD pool", "Reduced NAD pool", "NAD kinase product",
    "Reduced NADP pool", "NAM salvage intermediate", "NAD precursor",
    "NAM salvage precursor and NAD breakdown product",
    "NAD precursor", "De novo precursor", "Kynurenine intermediate",
    "Kynurenine intermediate", "De novo pathway intermediate",
    "Kynurenine branch", "Kynurenine branch",
    "Quinolinate branch intermediate", "Preiss-Handler branch",
    "NAM methylation product", "NAM catabolic product",
    "NAM catabolic product", "NAD degradation product",
    "Nucleotide context", "Preiss-Handler intermediate"
  ),
  intrinsic_positive_ion = c(
    FALSE, FALSE, FALSE, FALSE, FALSE, TRUE,
    FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE,
    FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE
  ),
  multi_acidic = c(
    TRUE, TRUE, TRUE, TRUE, TRUE, FALSE, FALSE, FALSE,
    FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE,
    FALSE, FALSE, FALSE, TRUE, TRUE, TRUE
  ),
  stringsAsFactors = FALSE
)
compound_ref[, neutral_exact_mass := vapply(formula, formula_mass, numeric(1))]

adducts <- data.table(
  ion_mode = c("positive", "positive", "negative", "negative"),
  adduct = c("[M+H]+", "[M+Na]+", "[M-H]-", "[M-2H]2-"),
  calculation = c("M+H", "M+Na", "M-H", "M-2H/2")
)

make_target_ions <- function(experiment_id, dataset_id) {
  ref <- copy(compound_ref)
  ref <- ref[!is.na(neutral_exact_mass)]

  states <- data.table(
    compound = ref$compound,
    tracer = "None/steady-state",
    isotopologue = "M+0",
    label_type = "none",
    label_count = 0L,
    label_evidence = "Unlabeled-pool target"
  )

  if (identical(experiment_id, "FIG2_U13C_TRYPTOPHAN_TRACING")) {
    states[isotopologue == "M+0", tracer := "U-13C-tryptophan"]
    states <- rbindlist(list(
      states,
      data.table(
        compound = c(
          "Tryptophan", "Kynurenine", "3-Hydroxyanthranilic acid",
          "NAM", "NAD+"
        ),
        tracer = "U-13C-tryptophan",
        isotopologue = c("M+11", "M+10", "M+6", "M+6", "M+6"),
        label_type = "13C",
        label_count = c(11L, 10L, 6L, 6L, 6L),
        label_evidence = c(
          "Paper-reported isotopologue",
          "Paper-reported isotopologue",
          "Paper-reported isotopologue",
          "Paper-reported isotopologue",
          "Paper-reported; strongest reported tissue signal was liver"
        )
      )
    ), fill = TRUE)
  }

  if (identical(experiment_id, "FIG3_D4_NAM_TRACING")) {
    states[isotopologue == "M+0", tracer := "[2,4,5,6-2H]NAM"]
    states <- rbindlist(list(
      states,
      data.table(
        compound = c("NAM", "NAM", "NMN", "NAD+", "NADP+"),
        tracer = "[2,4,5,6-2H]NAM",
        isotopologue = c("M+4", "M+3", "M+3", "M+3", "M+3"),
        label_type = "2H",
        label_count = c(4L, 3L, 3L, 3L, 3L),
        label_evidence = c(
          "Paper-reported isotopologue",
          "Paper-reported recycled NAM isotopologue",
          "Paper-reported supplementary isotopologue",
          "Paper-reported isotopologue",
          "Paper-reported supplementary isotopologue"
        )
      )
    ), fill = TRUE)
  }

  if (identical(dataset_id, "MSV000097345")) {
    states[, tracer := "None/steady-state"]
  }

  states <- unique(states)
  states <- merge(states, ref, by = "compound", all.x = TRUE, sort = FALSE)
  states[, mass_shift_da := fifelse(
    label_type == "13C", label_count * C13_SHIFT,
    fifelse(label_type == "2H", label_count * D2_SHIFT, 0)
  )]
  states[, shifted_neutral_mass := neutral_exact_mass + mass_shift_da]

  ion_rows <- list()
  ii <- 0L

  for (i in seq_len(nrow(states))) {
    s <- states[i]
    if (isTRUE(s$intrinsic_positive_ion)) {
      ii <- ii + 1L
      ion_rows[[ii]] <- data.table(
        dataset_id = dataset_id,
        experiment_id = experiment_id,
        compound = s$compound,
        formula = s$formula,
        pathway = s$pathway,
        role = s$role,
        tracer = s$tracer,
        isotopologue = s$isotopologue,
        label_type = s$label_type,
        label_count = s$label_count,
        label_evidence = s$label_evidence,
        mass_shift_da = s$mass_shift_da,
        ion_mode = "positive",
        adduct = "[M]+_intrinsic",
        charge = 1L,
        target_mz = s$shifted_neutral_mass - ELECTRON_MASS,
        neutral_exact_mass = s$neutral_exact_mass
      )
      next
    }

    for (j in seq_len(nrow(adducts))) {
      a <- adducts[j]
      if (a$adduct == "[M-2H]2-" && !isTRUE(s$multi_acidic)) next

      mz <- switch(
        a$calculation,
        "M+H" = s$shifted_neutral_mass + PROTON_MASS,
        "M+Na" = s$shifted_neutral_mass + SODIUM_CATION_MASS,
        "M-H" = s$shifted_neutral_mass - PROTON_MASS,
        "M-2H/2" = (s$shifted_neutral_mass - 2 * PROTON_MASS) / 2,
        NA_real_
      )

      ii <- ii + 1L
      ion_rows[[ii]] <- data.table(
        dataset_id = dataset_id,
        experiment_id = experiment_id,
        compound = s$compound,
        formula = s$formula,
        pathway = s$pathway,
        role = s$role,
        tracer = s$tracer,
        isotopologue = s$isotopologue,
        label_type = s$label_type,
        label_count = s$label_count,
        label_evidence = s$label_evidence,
        mass_shift_da = s$mass_shift_da,
        ion_mode = a$ion_mode,
        adduct = a$adduct,
        charge = ifelse(grepl("2", a$adduct), 2L, 1L),
        target_mz = mz,
        neutral_exact_mass = s$neutral_exact_mass
      )
    }
  }

  rbindlist(ion_rows, fill = TRUE)
}



# Prefer the exact target-ion library exported by v1.1.1 so the recovery
# stage uses the same mass/adduct definitions as the preceding analysis.
if (file.exists(INPUT_TARGET_LIBRARY)) {
  target_ions <- data.table::fread(INPUT_TARGET_LIBRARY, data.table = TRUE)
  required_target_cols <- c("compound", "ion_mode", "adduct", "target_mz")
  missing_target_cols <- setdiff(required_target_cols, names(target_ions))
  if (length(missing_target_cols)) {
    stop("Original target-ion library is missing columns: ",
         paste(missing_target_cols, collapse = ", "))
  }
  target_ions <- target_ions[tolower(as.character(ion_mode)) == "positive"]
  target_ions[, target_mz := suppressWarnings(as.numeric(target_mz))]
  target_ions <- target_ions[is.finite(target_mz)]
  if (!nrow(target_ions)) stop("Original target-ion library has no valid positive-mode target m/z values.")
  log_msg("Loaded original v1.1.1 positive-mode target-ion library | rows=", nrow(target_ions))
} else {
  target_ions <- make_target_ions(
    experiment_id = "FIG1_STEADY_STATE_NAD_METABOLOME",
    dataset_id = "MSV000087933"
  )
  target_ions <- target_ions[ion_mode == "positive"]
  log_msg("Original v1.1.1 target-ion library not found; reconstructed embedded positive-mode library.")
}
safe_write_csv(target_ions, file.path(OUT_DIR, "05_NAD_TARGETED_QC", "FIG1_POSITIVE_TARGET_ION_LIBRARY.csv"))

mz_col <- if ("mzmed" %in% names(fd)) "mzmed" else if ("mz" %in% names(fd)) "mz" else NA_character_
rt_col <- if ("rtmed" %in% names(fd)) "rtmed" else if ("rt" %in% names(fd)) "rt" else NA_character_
if (is.na(mz_col)) stop("Feature definitions do not contain mzmed/mz; cannot perform NAD target matching.")

fd$observed_mz <- suppressWarnings(as.numeric(fd[[mz_col]]))
fd$observed_rt_seconds <- if (!is.na(rt_col)) suppressWarnings(as.numeric(fd[[rt_col]])) else NA_real_

match_rows <- list()
mi <- 0L
for (i in seq_len(nrow(target_ions))) {
  ti <- target_ions[i, , drop = FALSE]
  ppm <- 1e6 * (fd$observed_mz - as.numeric(ti$target_mz)) / as.numeric(ti$target_mz)
  hit_idx <- which(is.finite(ppm) & abs(ppm) <= max(MASS_TOLERANCES_PPM))
  if (!length(hit_idx)) next
  h <- fd[hit_idx, c("feature_id", "observed_mz", "observed_rt_seconds"), drop = FALSE]
  h$compound <- as.character(ti$compound)
  h$formula <- as.character(ti$formula)
  h$pathway <- as.character(ti$pathway)
  h$role <- as.character(ti$role)
  h$tracer <- as.character(ti$tracer)
  h$isotopologue <- as.character(ti$isotopologue)
  h$ion_mode <- as.character(ti$ion_mode)
  h$adduct <- as.character(ti$adduct)
  h$target_mz <- as.numeric(ti$target_mz)
  h$ppm_error <- ppm[hit_idx]
  h$mass_match_5ppm <- abs(h$ppm_error) <= 5
  h$mass_match_10ppm <- abs(h$ppm_error) <= 10
  h$mass_match_20ppm <- abs(h$ppm_error) <= 20
  h$identity_evidence <- "MS1 exact-mass compatibility only; RT standard and MS/MS not confirmed"
  mi <- mi + 1L
  match_rows[[mi]] <- h
}

if (length(match_rows)) {
  nad_hits <- do.call(rbind, match_rows)
  qc_cols <- c("feature_id", "n_biological_detected", "biological_detection_fraction",
               "biological_median_intensity", "n_blank_detected", "blank_detection_fraction",
               "blank_median_intensity", "blank_to_biological_median_ratio", "blank_qc_class",
               "qc_RSD_percent", "qc_RSD_estimable")
  nad_hits <- merge(nad_hits, feature_qc[, qc_cols, drop = FALSE], by = "feature_id", all.x = TRUE, sort = FALSE)
  compound_per_feature <- aggregate(compound ~ feature_id, data = nad_hits,
                                    FUN = function(z) length(unique(z)))
  names(compound_per_feature)[2] <- "n_distinct_compound_candidates_for_feature"
  nad_hits <- merge(nad_hits, compound_per_feature, by = "feature_id", all.x = TRUE, sort = FALSE)
  nad_hits$biological_prevalence_flag <- ifelse(
    nad_hits$biological_detection_fraction >= 0.80, "DETECTED_IN_GE_80_PERCENT_BIO_SAMPLES",
    ifelse(nad_hits$biological_detection_fraction >= 0.50, "DETECTED_IN_50_TO_79_PERCENT_BIO_SAMPLES",
           "DETECTED_IN_LT_50_PERCENT_BIO_SAMPLES")
  )
  safe_write_csv(nad_hits, file.path(OUT_DIR, "05_NAD_TARGETED_QC", "FIG1_ALIGNED_NAD_PATHWAY_MS1_CANDIDATE_MATCHES.csv"))
  nad_dt <- data.table::as.data.table(nad_hits)
  nad_summary <- nad_dt[, .(
    n_feature_target_matches = .N,
    n_le_5ppm = sum(mass_match_5ppm, na.rm = TRUE),
    n_le_10ppm = sum(mass_match_10ppm, na.rm = TRUE),
    n_le_20ppm = sum(mass_match_20ppm, na.rm = TRUE)
  ), by = .(compound, pathway, adduct)]
  nad_summary <- as.data.frame(nad_summary)
  safe_write_csv(nad_summary, file.path(OUT_DIR, "05_NAD_TARGETED_QC", "FIG1_ALIGNED_NAD_CANDIDATE_SUMMARY.csv"))
  log_msg("NAD/pathway MS1 candidate matches after RT alignment: ", nrow(nad_hits))
} else {
  nad_hits <- data.frame()
  nad_summary <- data.frame()
  safe_write_csv(nad_hits, file.path(OUT_DIR, "05_NAD_TARGETED_QC", "FIG1_ALIGNED_NAD_PATHWAY_MS1_CANDIDATE_MATCHES.csv"))
  log_msg("No positive-mode target-mass matches found after RT alignment under current adduct assumptions.")
}

# ============================= 10. BEFORE/AFTER SUMMARY =========================
matrix_missing_mask <- !is.finite(mat) | mat <= 0
new_summary <- data.frame(
  stage = "Stage1_3_2_2_1_2_RT_aligned_regrouped",
  n_samples = nrow(mat),
  n_features = ncol(mat),
  missing_all_percent = 100 * mean(matrix_missing_mask),
  missing_biological_percent = 100 * mean(matrix_missing_mask[bio_idx, , drop = FALSE]),
  n_blank_only_features = sum(feature_qc$blank_qc_class == "BLANK_ONLY", na.rm = TRUE),
  n_high_blank_ratio_features = sum(feature_qc$blank_qc_class == "HIGH_BLANK_TO_BIO_RATIO_GE_1", na.rm = TRUE),
  n_moderate_blank_ratio_features = sum(feature_qc$blank_qc_class == "MODERATE_BLANK_TO_BIO_RATIO_0.30_TO_1", na.rm = TRUE),
  n_bio_prevalence_ge80_features = sum(feature_qc$biological_detection_fraction >= 0.80, na.rm = TRUE),
  n_pooled_qc_samples = length(qc_idx),
  qc_rsd_estimable = length(qc_idx) >= 3L,
  n_nad_pathway_ms1_candidate_matches = nrow(nad_hits),
  stringsAsFactors = FALSE
)
comparison <- rbind(old_summary, new_summary[, names(old_summary), drop = FALSE])
safe_write_csv(comparison, file.path(OUT_DIR, "06_BEFORE_AFTER_COMPARISON", "FIG1_PRE_POST_ALIGNMENT_MATRIX_COMPARISON.csv"))
safe_write_csv(new_summary, file.path(OUT_DIR, "07_REPORT", "FIG1_STAGE_SUMMARY.csv"))

# Save final aligned, regrouped and filled object in a new stage-specific file.
FINAL_OBJECT <- file.path(OUT_DIR, "08_CHECKPOINTS", "FIG1_FINAL_ALIGNED_GROUPED_FILLED_XCMS_OBJECT.rds")
saveRDS(x_filled, FINAL_OBJECT, compress = "gzip")
if (!file.exists(FINAL_OBJECT) || file.info(FINAL_OBJECT)$size <= 0) stop("Final aligned XCMS object was not saved.")

# Record the key QC limitation explicitly: two blanks only, subtype unknown, no pooled QC.
report_lines <- c(
  "Stage 1.3.2.2.1.2 - RT Alignment Recovery and Feature-Level NAD Quality Control",
  paste0("Completed: ", as.character(Sys.time())),
  paste0("Batch: ", BATCH_ID),
  paste0("Input XCMS object: ", INPUT_XCMS_OBJECT),
  paste0("Output directory: ", OUT_DIR),
  paste0("Chromatographic peaks retained: ", nrow(xcms::chromPeaks(x_filled))),
  paste0("Aligned grouped features: ", ncol(mat)),
  paste0("Biological samples: ", length(bio_idx)),
  paste0("Blank samples: ", length(blank_idx)),
  paste0("Pooled QC samples: ", length(qc_idx)),
  paste0("Overall missingness (%): ", round(100 * mean(is.na(mat)), 2)),
  paste0("Biological-only missingness (%): ", round(100 * mean(is.na(mat[bio_idx, , drop = FALSE])), 2)),
  paste0("Blank-only features: ", sum(feature_qc$blank_qc_class == "BLANK_ONLY", na.rm = TRUE)),
  paste0("High blank ratio features (blank/bio >=1): ", sum(feature_qc$blank_qc_class == "HIGH_BLANK_TO_BIO_RATIO_GE_1", na.rm = TRUE)),
  paste0("Moderate blank ratio features (0.30-1): ", sum(feature_qc$blank_qc_class == "MODERATE_BLANK_TO_BIO_RATIO_0.30_TO_1", na.rm = TRUE)),
  paste0("NAD/pathway MS1 candidate matches: ", nrow(nad_hits)),
  "Blank subtype: not specified in original source README; metadata labels sample_type=Blank.",
  "No pooled QC samples are present in this Figure 1 batch; QC-RSD cannot be estimated.",
  "NAD/pathway matches are MS1 exact-mass compatibility candidates only; no RT standard or MS/MS confirmation.",
  "No absolute concentrations, NAD+/NADH ratios, or metabolic flux are inferred.",
  "The original v1.1.1 object and matrix were not overwritten.",
  "Missingness is defined as non-finite or non-positive feature intensity.",
  "List-valued XCMS feature-definition fields are serialized only in CSV exports; native RDS is retained."
)
writeLines(report_lines, file.path(OUT_DIR, "07_REPORT", "FIG1_STAGE_FINAL_REPORT.txt"), useBytes = TRUE)
writeLines(capture.output(utils::sessionInfo()),
           file.path(OUT_DIR, "07_REPORT", "R_SESSION_INFO.txt"), useBytes = TRUE)

# File manifest
out_files <- list.files(OUT_DIR, recursive = TRUE, full.names = TRUE)
manifest <- data.frame(
  file = substring(out_files, nchar(OUT_DIR) + 2L),
  size_bytes = file.info(out_files)$size,
  modified = as.character(file.info(out_files)$mtime),
  stringsAsFactors = FALSE
)
safe_write_csv(manifest, file.path(OUT_DIR, "07_REPORT", "OUTPUT_FILE_MANIFEST.csv"))
log_msg("STAGE COMPLETED | aligned features=", ncol(mat),
        " | NAD/pathway candidates=", nrow(nad_hits),
        " | output=", OUT_DIR)
log_msg("No findChromPeaks() or raw-file re-import was performed in this stage.")

