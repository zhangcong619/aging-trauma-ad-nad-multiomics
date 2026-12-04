###############################################################################
# Stage1_3_2_2_1_Raw_MS_Processing_and_NAD_Targeted_Recovery_v1_2_6_DETECTION_AWARE_QC.R
# Version: 1.2.6 | Updated: 2026-11-16 | Detection-aware QC; no XCMS rerun
#
# Purpose
#   1) Repair and process MSV000097345 TgF344-AD C18/HILIC raw brain data for Result 2.
#   2) Parse genotype, age and sex from the source method workbook (Raw name / ID / ECH).
#   3) Perform XCMS peak detection, RT alignment, feature grouping and filling.
#   4) Preserve C18/HILIC, polarity and HIP/frontal-cortex strata separately.
#   5) Default to ANALYSIS-ONLY: reuse completed feature matrices; never rerun XCMS.
#   6) If explicitly enabled, process only one user-selected failed batch per R session.
#   7) Reuse current-version per-batch checkpoints; do not overwrite previous outputs.
#   8) Keep MSV000087933 aging/tracer raw processing outside this Result 2 repair; it is
#      reserved for the separate aging dimension (Result 6).
#   3) Recover exact-mass-compatible NAD-pathway and kynurenine-pathway features.
#   4) Preserve the experiments, chromatographic methods and ion modes separately.
#   5) Import frozen DATA614 Stage 1.3.2.2 evidence only; do not refit prior models.
#   6) Import the AD-NAD+ public evidence inventory for PLOS AD 2024 and
#      AD CSF/Plasma 2019. These are publication/supplement evidence sources,
#      NOT raw-MS XCMS inputs.
#   7) Separate TgF344-AD HIP and CxF file groups during XCMS processing.
#
# IMPORTANT
#   - MS1 exact-mass compatibility is NOT confirmed chemical identification.
#   - Isotopologue peak areas are NOT natural-abundance-corrected in this script.
#   - This script does NOT estimate metabolic flux.
#   - Figure 3 NAM-tracing time points are not inferred from filenames. Fill the
#     generated sample metadata template before time-stratified comparisons.
#   - MSV000097345 genotype/age/sex are parsed from the method workbook ECH field.
#     Unmapped or conflicting biological rows stop processing before XCMS.
#   - Incomplete *.mzML.part / *.mzXML.part files are excluded automatically.
#   - C18 and HILIC, positive and negative modes, experiments, and sample-matrix
#     filename strata are processed independently. HIP and CxF are not pooled.
#   - CxF is mapped to frontal cortex only from the CORTEX_FRONTAL source-workbook sheets;
#     HIP is mapped to hippocampus from the HIPPOCAMPE source-workbook sheets.
#   - PLOS_AD_2024 and AD_CSF_PLASMA_2019 are imported as published evidence;
#     their XLSX/DOCX files are not passed to XCMS.
###############################################################################

options(stringsAsFactors = FALSE, scipen = 999)

# ================================ 1. CONFIG ==================================

PROJECT_ROOT <- "@AD8_ROOT@"
DATA_ROOT <- file.path(
  PROJECT_ROOT, "Data_Organized_By_Dataset_20261110_v2"
)

AGING_ROOT <- file.path(DATA_ROOT, "MSV000087933_NAD_Aging")
ADMODEL_ROOT <- file.path(DATA_ROOT, "MSV000097345_TgF344_AD")

# Additional public AD evidence package. These folders contain supplementary
# workbooks/documents and evidence inventories, not raw mzML/mzXML inputs.
AD_NAD_ROOT <- file.path(DATA_ROOT, "AD-NAD+")
STAGE0_SUMMARY_ROOT <- file.path(
  DATA_ROOT, "NAD_DATASET_ACQUISITION_STAGE0_SUMMARY"
)

RESULT_ROOT <- file.path(
  PROJECT_ROOT, "Result2_AD_Global_Metabolic_Remodeling"
)

PREVIOUS_STAGE_DIR <- file.path(
  RESULT_ROOT,
  "Stage1_3_2_2_NAD_Specific_Evidence_Recovery_and_Pathway_Reconstruction"
)
PREVIOUS_V1_DIR <- file.path(
  RESULT_ROOT,
  "Stage1_3_2_2_1_Raw_MS_Processing_and_NAD_Targeted_Recovery_v1_1"
)

# Versioned repair output: preserve v1.1 outputs and do not overwrite them.
OUT_DIR <- file.path(
  RESULT_ROOT,
  "Stage1_3_2_2_1_Raw_MS_Processing_and_NAD_Targeted_Recovery_v1_2_3_ADMODEL_REPAIR"
)

# ======================= 1A. SAFE EXECUTION CONTROLS ==========================
# CRITICAL: the default is ANALYSIS-ONLY. This mode reads completed XCMS
# matrices from OUT_DIR/04_FEATURE_TABLES and does NOT import mzML/mzXML or run
# findChromPeaks/adjustRtime/groupChromPeaks/fillChromPeaks.
#
# To recover a failed batch later:
#   1) Set RUN_XCMS_PROCESSING <- TRUE.
#   2) Put EXACTLY ONE failed batch_id into BATCH_IDS_TO_PROCESS.
#   3) Run in a fresh R session. Restart R before the next failed batch.
#
# Do not set BATCH_IDS_TO_PROCESS to all batches. The one-batch cap is deliberate.
RUN_XCMS_PROCESSING <- FALSE
BATCH_IDS_TO_PROCESS <- character()
MAX_BATCHES_PER_RUN <- 1L
RUN_EXISTING_MATRIX_ANALYSIS <- TRUE
WRITE_DESCRIPTIVE_GROUP_SUMMARIES <- TRUE

# v1.2.6 is deliberately analysis-only. A hard guard prevents accidental
# activation of multi-hour raw-MS/XCMS processing in this repair release.
if (isTRUE(RUN_XCMS_PROCESSING)) {
  stop(
    "v1.2.6 is an analysis-only detection/QC repair. ",
    "XCMS raw processing is hard-disabled in this release; ",
    "do not change RUN_XCMS_PROCESSING to TRUE."
  )
}

# Existing successful batch from the 2026-11-16 run is retained and reused:
# MSV000097345__MSV000097345_AD_MODEL__C18__HIP__positive
# Known failed batches (select ONE at a time only if a later recovery is needed):
# MSV000097345__MSV000097345_AD_MODEL__HILIC__CxF__positive
# MSV000097345__MSV000097345_AD_MODEL__HILIC__HIP__positive
# MSV000097345__MSV000097345_AD_MODEL__C18__CxF__negative
# MSV000097345__MSV000097345_AD_MODEL__C18__HIP__negative

# XCMS parameters. These are starting parameters, not instrument-validated
# universal settings. They are written to the run report for reproducibility.
MASS_PPM <- 15
PEAKWIDTH_SECONDS <- c(5, 45)
SNR_THRESHOLD <- 8
PREFILTER <- c(3, 100)
NOISE_THRESHOLD <- 100
MZDIFF <- -0.001
RT_ALIGNMENT <- TRUE
RT_ALIGNMENT_METHOD <- "ObiwarpParam_default"
PEAK_GROUP_BW_SECONDS <- 8
PEAK_GROUP_BIN_SIZE <- 0.025
MIN_FRACTION_WITHIN_GROUP <- 0.50

# Target mass tolerances. All are exported; 10 ppm is the default candidate tier.
MASS_TOLERANCES_PPM <- c(5, 10, 20)
PRIMARY_MASS_TOLERANCE_PPM <- 10

# Conservative blank/QC annotations. No feature is silently deleted.
BLANK_BIOLOGICAL_RATIO_MIN <- 3
BLANK_DETECTION_MAX <- 0.25
QC_RSD_MAX_PERCENT <- 30

# Do not run age-group tests on tracer datasets until sample/time-point mapping
# has been verified. Figure 1 steady-state and metadata-complete AD-model data
# can be tested.
ALLOW_TRP_TRACER_GROUP_TESTS <- FALSE
ALLOW_NAM_TRACER_GROUP_TESTS <- FALSE
ALLOW_ADMODEL_GROUP_TESTS <- FALSE
MIN_GROUP_N_FOR_TEST <- 3

# Result 2 is AD-focused. The separate aging NAD dataset is reserved for Result 6.
PROCESS_MSV000087933 <- FALSE
PROCESS_MSV000097345 <- TRUE

# Reuse the v1.1 raw-header audit when it exactly covers the discovered AD files.
REUSE_PREVIOUS_RAW_HEADER_AUDIT <- TRUE

# Persist one resumable XCMS checkpoint per batch between processing stages.
SAVE_PROCESSING_CHECKPOINTS <- TRUE

# Full XCMS objects are not saved by default; feature matrices + definitions
# + QC annotations + per-stage checkpoints are sufficient for downstream analysis.
SAVE_XCMS_OBJECTS <- FALSE

# Do not change to TRUE unless the user has independently confirmed that the
# time-point labels in the NAM-tracing sample sheet are correct.
REQUIRE_NAM_TIMEPOINT_FOR_GROUP_TEST <- TRUE

# =========================== 2. OUTPUT DIRECTORIES ============================

DIRS <- c(
  "00_INPUT_AUDIT",
  "01_RAW_FILE_AUDIT",
  "02_SAMPLE_METADATA",
  "03_RAW_XCMS_OBJECTS",
  "04_FEATURE_TABLES",
  "05_NAD_TARGETED_RECOVERY",
  "06_ISOTOPOLOGUE_RECOVERY",
  "07_STATISTICS",
  "08_IMPORTED_FROZEN_EVIDENCE",
  "09_INTEGRATED_EVIDENCE",
  "10_FIGURES",
  "11_REPORT",
  "12_CHECKPOINTS",
  "13_AD_PUBLIC_EVIDENCE"
)

for (d in DIRS) {
  dir.create(file.path(OUT_DIR, d), recursive = TRUE, showWarnings = FALSE)
}

ANALYSIS_DIR <- file.path(OUT_DIR, "14_POSTPROCESS_ANALYSIS_v1_2_6")
dir.create(ANALYSIS_DIR, recursive = TRUE, showWarnings = FALSE)
for (subdir in c("08_IMPORTED_FROZEN_EVIDENCE", "09_INTEGRATED_EVIDENCE",
                 "10_FIGURES", "13_AD_PUBLIC_EVIDENCE")) {
  dir.create(file.path(ANALYSIS_DIR, subdir),
             recursive = TRUE, showWarnings = FALSE)
}

LOG_FILE <- file.path(ANALYSIS_DIR, "STAGE1_3_2_2_1_v1_2_6_RUN_LOG.txt")

log_msg <- function(...) {
  msg <- paste0(
    format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " | ",
    paste(..., collapse = "")
  )
  cat(msg, "\n")
  cat(msg, "\n", file = LOG_FILE, append = TRUE)
}

write_dt <- function(x, path) {
  if (is.null(x)) return(invisible(NULL))
  dt <- data.table::as.data.table(x)
  if (!ncol(dt)) {
    log_msg("Skipped zero-column output table (no fields to write): ", path)
    return(invisible(NULL))
  }
  data.table::fwrite(
    dt,
    file = path,
    na = "",
    quote = TRUE
  )
  invisible(path)
}

read_dt_safe <- function(path) {
  if (is.null(path) || !length(path) || is.na(path[1]) ||
      !nzchar(as.character(path[1])) || !file.exists(path[1])) {
    return(NULL)
  }
  path <- path[1]
  tryCatch(
    data.table::fread(path, data.table = TRUE, check.names = FALSE),
    error = function(e) {
      log_msg("Could not read optional table: ", path, " | ", conditionMessage(e))
      NULL
    }
  )
}

safe_num <- function(x) {
  suppressWarnings(as.numeric(as.character(x)))
}

is_blank_text <- function(x) {
  is.na(x) | !nzchar(trimws(as.character(x))) |
    tolower(trimws(as.character(x))) %in% c("na", "n/a", "null", "none")
}

first_existing_col <- function(d, candidates) {
  if (is.null(d) || !ncol(d)) return(NA_character_)
  nms <- names(d)
  norm <- tolower(gsub("[^a-z0-9]", "", nms))
  cand <- tolower(gsub("[^a-z0-9]", "", candidates))
  idx <- match(cand, norm, nomatch = 0L)
  idx <- idx[idx > 0L]
  if (!length(idx)) return(NA_character_)
  nms[idx[1L]]
}

safe_filename <- function(x) {
  x <- gsub("[^A-Za-z0-9._-]+", "_", as.character(x))
  x <- gsub("_+", "_", x)
  substr(x, 1L, 120L)
}

# ============================= 3. PACKAGE CHECK ================================

required_cran <- c("data.table", "ggplot2")
required_bioc <- if (RUN_XCMS_PROCESSING) {
  c("xcms", "MSnbase", "mzR", "BiocParallel")
} else {
  character()
}

missing_cran <- required_cran[
  !vapply(required_cran, requireNamespace, logical(1), quietly = TRUE)
]
missing_bioc <- required_bioc[
  !vapply(required_bioc, requireNamespace, logical(1), quietly = TRUE)
]

if (length(missing_cran) || length(missing_bioc)) {
  msg <- c(
    "Missing packages detected.",
    if (length(missing_cran)) {
      paste0("CRAN: ", paste(missing_cran, collapse = ", "))
    },
    if (length(missing_bioc)) {
      paste0("Bioconductor: ", paste(missing_bioc, collapse = ", "))
    },
    "",
    "Install CRAN packages with:",
    "install.packages(c('data.table','ggplot2','readxl'))",
    "",
    "Install Bioconductor packages with:",
    "if (!requireNamespace('BiocManager', quietly=TRUE)) install.packages('BiocManager')",
    "BiocManager::install(c('xcms','MSnbase','mzR','BiocParallel'))",
    "",
    "Then restart R and source this script again."
  )
  stop(paste(msg, collapse = "\n"))
}

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

# ============================== 4. FILE DISCOVERY ==============================

discover_raw_files <- function(root, dataset_id) {
  empty_inventory <- data.table(
    dataset_id = character(), file_path = character(), file_name = character(),
    extension = character(), size_mb = numeric(),
    is_complete_raw = logical(), is_partial_download = logical(),
    file_status = character()
  )

  if (!dir.exists(root)) {
    log_msg("Dataset directory not found: ", root)
    return(empty_inventory)
  }

  all_candidate <- list.files(
    root,
    pattern = "\\.(mzML|mzXML)(\\.part)?$",
    recursive = TRUE,
    full.names = TRUE,
    ignore.case = TRUE
  )

  if (!length(all_candidate)) return(empty_inventory)

  info <- file.info(all_candidate)
  fn <- basename(all_candidate)
  complete <- grepl("\\.(mzML|mzXML)$", fn, ignore.case = TRUE)
  partial <- grepl("\\.(mzML|mzXML)\\.part$", fn, ignore.case = TRUE)

  dt <- data.table(
    dataset_id = dataset_id,
    file_path = normalizePath(all_candidate, winslash = "/", mustWork = FALSE),
    file_name = fn,
    extension = tolower(tools::file_ext(fn)),
    size_mb = round(info$size / 1024^2, 3),
    is_complete_raw = complete,
    is_partial_download = partial,
    file_status = fifelse(
      partial, "INCOMPLETE_PART_FILE",
      fifelse(complete & !is.na(info$size) & info$size > 1024^2,
              "COMPLETE_CANDIDATE", "SMALL_OR_INVALID")
    )
  )

  dt[]
}

# ============================== 5. SAMPLE SHEETS ================================

classify_aging_experiment <- function(path) {
  p <- tolower(gsub("\\\\", "/", path))
  if (grepl("figure[ _-]*1|nad metabolome", p)) {
    return("FIG1_STEADY_STATE_NAD_METABOLOME")
  }
  if (grepl("figure[ _-]*2|trptracing|trp tracing", p)) {
    return("FIG2_U13C_TRYPTOPHAN_TRACING")
  }
  if (grepl("figure[ _-]*3|namtracing|nam tracing", p)) {
    return("FIG3_D4_NAM_TRACING")
  }
  "UNCLASSIFIED_AGING_EXPERIMENT"
}

classify_aging_group <- function(file_name) {
  x <- tolower(file_name)

  if (grepl("blank", x)) return("Blank")

  if (grepl("brain[-_]old([_-]|\\.)|brain[-_]o([_-]|\\.)", x)) {
    return("Aged")
  }
  if (grepl("brain[-_]young([_-]|\\.)|brain[-_]y([_-]|\\.)", x)) {
    return("Young")
  }

  NA_character_
}

build_aging_manifest <- function(raw_dt) {
  if (!nrow(raw_dt)) return(data.table())

  d <- copy(raw_dt[is_complete_raw == TRUE & file_status == "COMPLETE_CANDIDATE"])
  d[, experiment_id := vapply(file_path, classify_aging_experiment, character(1))]
  d[, group := vapply(file_name, classify_aging_group, character(1))]
  d[, sample_type := fifelse(!is.na(group) & group == "Blank",
                             "Blank", "Biological")]
  d[, age_months := fifelse(group == "Aged", 25,
                            fifelse(group == "Young", 3, NA_real_))]
  d[, sex := NA_character_]
  d[, tracer := fifelse(
    experiment_id == "FIG2_U13C_TRYPTOPHAN_TRACING", "U-13C-tryptophan",
    fifelse(experiment_id == "FIG3_D4_NAM_TRACING",
            "[2,4,5,6-2H]NAM", "None/steady-state")
  )]
  d[, tissue := "Brain"]
  d[, timepoint_h := NA_real_]
  d[, timepoint_source := "Not encoded in filename; verify from study sample map"]
  d[, sample_id := sub("\\.(mzML|mzXML)$", "", file_name, ignore.case = TRUE)]
  d[, metadata_source := "Filename-derived experiment/group; age in months from source publication"]
  d[, group_verified := group %in% c("Aged", "Young")]

  desired_order <- c(
    "dataset_id", "experiment_id", "sample_id", "file_name", "file_path",
    "sample_type", "group", "age_months", "sex", "tissue", "tracer",
    "timepoint_h", "timepoint_source", "group_verified",
    "metadata_source", "size_mb"
  )
  setcolorder(d, desired_order[desired_order %in% names(d)])
  d[]
}

build_admodel_manifest <- function(raw_dt) {
  if (!nrow(raw_dt)) return(data.table())

  d <- copy(raw_dt[is_complete_raw == TRUE & file_status == "COMPLETE_CANDIDATE"])
  d[, experiment_id := "MSV000097345_AD_MODEL"]
  d[, chromatography := fifelse(
    grepl("HILIC", file_path, ignore.case = TRUE), "HILIC",
    fifelse(grepl("C18", file_path, ignore.case = TRUE), "C18", "Unspecified")
  )]

  # Preserve the source filename matrix code. HIP is identifiable as
  # hippocampus; CxF is deliberately unresolved until the workbook confirms it.
  d[, sample_matrix_code := fifelse(
    grepl("(^|_)HIP(_|\\.)", file_name, ignore.case = TRUE), "HIP",
    fifelse(grepl("(^|_)CxF(_|\\.)", file_name, ignore.case = TRUE),
            "CxF", "UNSPECIFIED")
  )]
  d[, tissue := fifelse(
    sample_matrix_code == "HIP", "Hippocampus",
    fifelse(sample_matrix_code == "CxF", "CxF_unresolved",
      fifelse(grepl("CTX|CORTEX|PFC", file_name, ignore.case = TRUE),
              "Cortex", "Unspecified")
    )
  )]
  d[, sample_matrix_interpretation := fifelse(
    sample_matrix_code == "HIP", "Hippocampus_from_filename",
    fifelse(sample_matrix_code == "CxF",
            "Unresolved_CxF_code_requires_workbook_confirmation",
            "Unspecified")
  )]
  d[, polarity_from_filename := fifelse(
    grepl("POS", file_name, ignore.case = TRUE), "positive_inferred",
    fifelse(grepl("NEG", file_name, ignore.case = TRUE),
            "negative_inferred", "unknown")
  )]
  d[, sample_type := fifelse(grepl("QC", file_name, ignore.case = TRUE),
                             "QC", "Biological")]
  d[, sample_id := sub("\\.(mzML|mzXML)$", "", file_name, ignore.case = TRUE)]
  d[, sample_number := suppressWarnings(as.integer(
    sub(".*_(HIP|CxF)_(QC_)?([0-9]+).*", "\\3", file_name,
        ignore.case = TRUE)
  ))]
  d[, group := NA_character_]
  d[, genotype := NA_character_]
  d[, age_months := NA_real_]
  d[, sex := NA_character_]
  d[, timepoint := NA_character_]
  d[, metadata_source := "Unassigned; complete from method workbook/publication metadata"]
  d[, group_verified := FALSE]

  d[]
}

merge_existing_sample_sheet <- function(current, path, editable_cols) {
  old_source_path <- path
  if (!file.exists(path)) {
    previous_path <- file.path(PREVIOUS_V1_DIR, basename(path))
    if (file.exists(previous_path)) {
      old_source_path <- previous_path
      log_msg("Importing editable metadata from previous v1.0 template: ",
              previous_path)
    } else {
      write_dt(current, path)
      log_msg("Created sample metadata template: ", path)
      return(current)
    }
  }

  old <- read_dt_safe(old_source_path)
  if (is.null(old) || !"file_name" %in% names(old)) {
    write_dt(current, path)
    return(current)
  }

  old[, file_name := as.character(file_name)]
  current[, file_name := as.character(file_name)]
  key_col <- if ("file_path" %in% names(old) &&
                 "file_path" %in% names(current)) "file_path" else "file_name"
  if (key_col == "file_path") {
    old[, file_path := as.character(file_path)]
    current[, file_path := as.character(file_path)]
  }
  old_idx <- match(current[[key_col]], old[[key_col]])

  for (cc in editable_cols) {
    if (!cc %in% names(old)) next
    if (!cc %in% names(current)) current[, (cc) := NA]
    old_values <- old[[cc]][old_idx]
    use <- !is.na(old_idx) & !is_blank_text(old_values)
    if (any(use)) current[[cc]][use] <- old_values[use]
  }

  write_dt(current, path)
  current[]
}

# =========================== 6. METHOD WORKBOOK AUDIT ===========================

audit_method_workbooks <- function(root, output_dir) {
  if (!requireNamespace("readxl", quietly = TRUE)) {
    log_msg("readxl not installed; Excel method workbooks will not be expanded.")
    return(data.table())
  }

  xlsx <- list.files(
    root, pattern = "\\.(xlsx|xls)$",
    recursive = TRUE, full.names = TRUE, ignore.case = TRUE
  )
  if (!length(xlsx)) return(data.table())

  audit <- list()
  ai <- 0L

  for (f in xlsx) {
    sheets <- tryCatch(readxl::excel_sheets(f), error = function(e) character())
    if (!length(sheets)) next

    for (sh in sheets) {
      dat <- tryCatch(
        as.data.table(readxl::read_excel(f, sheet = sh)),
        error = function(e) {
          log_msg("Excel sheet read failed: ", basename(f), " / ", sh,
                  " | ", conditionMessage(e))
          NULL
        }
      )
      if (is.null(dat)) next

      ai <- ai + 1L
      out_name <- paste0(
        safe_filename(tools::file_path_sans_ext(basename(f))), "__",
        safe_filename(sh), ".csv"
      )
      write_dt(dat, file.path(output_dir, out_name))

      airow <- data.table(
        workbook = normalizePath(f, winslash = "/", mustWork = FALSE),
        sheet = sh,
        n_rows = nrow(dat),
        n_columns = ncol(dat),
        columns = paste(names(dat), collapse = " | "),
        exported_csv = out_name
      )
      audit[[ai]] <- airow
    }
  }

  if (!length(audit)) return(data.table())
  rbindlist(audit, fill = TRUE)
}

# ===================== 6A.1. AD MODEL WORKBOOK RECONCILIATION =====================

normalise_file_stem <- function(x) {
  z <- basename(trimws(as.character(x)))
  z <- sub("\\.[^.]+$", "", z)
  tolower(z)
}

parse_admodel_ech <- function(x) {
  x <- trimws(as.character(x))
  if (is.na(x) || !nzchar(x)) {
    return(data.table(genotype = NA_character_,
                      age_months = NA_real_,
                      sex = NA_character_))
  }

  pattern <- paste0(
    "^\\s*(Tg(?:F344)?(?:[-_ ]?AD)?|WT|Wild[-_ ]?type|Control)",
    "\\s+([0-9]{1,2}(?:\\.[0-9]+)?)",
    "\\s+(M|F|Male|Female)\\s*$"
  )
  m <- regmatches(
    x,
    regexec(pattern, x, ignore.case = TRUE, perl = TRUE)
  )[[1L]]

  if (length(m) < 4L) {
    return(data.table(genotype = NA_character_,
                      age_months = NA_real_,
                      sex = NA_character_))
  }

  gt_raw <- gsub("[^a-z0-9]", "", tolower(m[2L]))
  gt <- if (grepl("^tg", gt_raw)) {
    "TgF344_AD"
  } else if (gt_raw %in% c("wt", "wildtype", "control")) {
    "WT"
  } else {
    NA_character_
  }

  sx_raw <- tolower(m[4L])
  sx <- if (sx_raw %in% c("m", "male")) {
    "Male"
  } else if (sx_raw %in% c("f", "female")) {
    "Female"
  } else {
    NA_character_
  }

  data.table(
    genotype = gt,
    age_months = safe_num(m[3L]),
    sex = sx
  )
}

# Regression tests for the source ECH labels observed in the TgF344-AD
# method workbooks. These stop the run if WT/Tg labels are not parsed.
.ech_test_input <- c(
  "WT 7 M", "Tg 7 M", "WT 22 M", "Tg 22 M",
  "wt 7 m", "tg 22 m"
)
.ech_test_expected_genotype <- c(
  "WT", "TgF344_AD", "WT", "TgF344_AD", "WT", "TgF344_AD"
)
.ech_test_expected_age <- c(7, 7, 22, 22, 7, 22)

.ech_test_result <- data.table::rbindlist(
  lapply(.ech_test_input, parse_admodel_ech)
)

if (!identical(
  as.character(.ech_test_result$genotype),
  .ech_test_expected_genotype
) || !identical(
  as.numeric(.ech_test_result$age_months),
  .ech_test_expected_age
) || !all(.ech_test_result$sex == "Male")) {
  stop(
    "TgF344-AD ECH parser regression test failed. ",
    "Do not continue to XCMS."
  )
}

rm(
  .ech_test_input,
  .ech_test_expected_genotype,
  .ech_test_expected_age,
  .ech_test_result
)


read_admodel_method_workbook_map <- function(metadata_dir) {
  files <- list.files(
    metadata_dir,
    pattern = "^depot-database_.*\\.csv$",
    recursive = FALSE,
    full.names = TRUE,
    ignore.case = TRUE
  )

  if (!length(files)) {
    log_msg("No exported depot-database method workbook sheets found in: ",
            metadata_dir)
    return(list(map = data.table(), conflicts = data.table()))
  }

  rows <- list()
  ri <- 0L

  for (f in files) {
    d <- tryCatch(
      data.table::fread(f, data.table = TRUE, check.names = FALSE,
                        fill = TRUE, na.strings = c("", "NA")),
      error = function(e) {
        log_msg("Method workbook CSV read failed: ", basename(f),
                " | ", conditionMessage(e))
        NULL
      }
    )
    if (is.null(d) || nrow(d) < 2L) next

    # readxl exports may contain a merged title row. The first data row
    # therefore carries the actual field labels (Raw name / ID / ECH).
    first_row <- as.character(unlist(d[1L], use.names = FALSE))
    first_norm <- tolower(trimws(first_row))
    raw_idx <- which(first_norm %in% c("raw name", "raw_name", "rawname"))[1L]
    id_idx  <- which(first_norm %in% c("id", "sample id", "sample_id"))[1L]
    ech_idx <- which(first_norm %in% c("ech", "sample information",
                                      "sample_information"))[1L]

    if (!length(raw_idx) || is.na(raw_idx) ||
        !length(id_idx) || is.na(id_idx) ||
        !length(ech_idx) || is.na(ech_idx)) {
      log_msg("Skipped workbook sheet without Raw name / ID / ECH row: ",
              basename(f))
      next
    }

    body <- d[-1L]
    if (!nrow(body)) next

    raw_name <- trimws(as.character(body[[raw_idx]]))
    sample_code <- toupper(trimws(as.character(body[[id_idx]])))
    ech_raw <- trimws(as.character(body[[ech_idx]]))

    sheet_tag <- sub("\\.csv$", "", basename(f), ignore.case = TRUE)
    chromatography <- if (grepl("HILIC", sheet_tag, ignore.case = TRUE)) {
      "HILIC"
    } else if (grepl("C18", sheet_tag, ignore.case = TRUE)) {
      "C18"
    } else {
      NA_character_
    }

    sheet_polarity <- if (grepl("POS", sheet_tag, ignore.case = TRUE)) {
      "positive"
    } else if (grepl("NEG", sheet_tag, ignore.case = TRUE)) {
      "negative"
    } else {
      NA_character_
    }

    if (grepl("CORTEX[_ -]?FRONTAL", sheet_tag, ignore.case = TRUE)) {
      matrix_code <- "CxF"
      tissue <- "Frontal cortex"
    } else if (grepl("HIPPOCAMPE|HIPPOCAMPUS", sheet_tag, ignore.case = TRUE)) {
      matrix_code <- "HIP"
      tissue <- "Hippocampus"
    } else {
      matrix_code <- NA_character_
      tissue <- NA_character_
    }

    for (i in seq_len(nrow(body))) {
      if (is_blank_text(raw_name[i]) && is_blank_text(sample_code[i])) next

      parsed <- parse_admodel_ech(ech_raw[i])
      sample_number <- suppressWarnings(as.integer(
        sub("^.*_([0-9]+)$", "\\1", sample_code[i])
      ))

      ri <- ri + 1L
      rows[[ri]] <- data.table(
        raw_name_original = raw_name[i],
        raw_stem = if (!is_blank_text(raw_name[i])) {
          normalise_file_stem(raw_name[i])
        } else {
          NA_character_
        },
        sample_code = sample_code[i],
        sample_code_norm = if (!is.na(sample_number) && !is.na(matrix_code)) {
          paste0(toupper(matrix_code), "_", sample_number)
        } else {
          toupper(sample_code[i])
        },
        sample_number = sample_number,
        sample_matrix_code = matrix_code,
        tissue = tissue,
        chromatography = chromatography,
        workbook_polarity = sheet_polarity,
        ech_raw = ech_raw[i],
        genotype = parsed$genotype,
        age_months = parsed$age_months,
        sex = parsed$sex,
        source_sheet = basename(f)
      )
    }
  }

  if (!length(rows)) {
    return(list(map = data.table(), conflicts = data.table()))
  }

  map <- data.table::rbindlist(rows, fill = TRUE)
  map <- map[!is_blank_text(sample_code)]

  # Repeated IDs across C18/HILIC sheets must agree. Conflicting IDs are
  # withheld from automatic mapping rather than silently reconciled.
  code_summary <- map[
    grepl("^(HIP|CXF)_[0-9]+$", sample_code_norm, ignore.case = TRUE),
    .(
      n_source_rows = .N,
      n_genotype = data.table::uniqueN(genotype[!is.na(genotype)]),
      n_age = data.table::uniqueN(age_months[is.finite(age_months)]),
      n_sex = data.table::uniqueN(sex[!is.na(sex)]),
      genotype_values = paste(sort(unique(genotype[!is.na(genotype)])),
                              collapse = ";"),
      age_values = paste(sort(unique(age_months[is.finite(age_months)])),
                         collapse = ";"),
      sex_values = paste(sort(unique(sex[!is.na(sex)])), collapse = ";"),
      tissue_values = paste(sort(unique(tissue[!is.na(tissue)])),
                            collapse = ";"),
      source_sheets = paste(sort(unique(source_sheet)), collapse = ";")
    ),
    by = .(sample_code = sample_code_norm)
  ]

  code_summary[, mapping_conflict :=
    n_genotype > 1L | n_age > 1L | n_sex > 1L | grepl(";", tissue_values)]

  conflicts <- code_summary[mapping_conflict == TRUE]

  code_map <- code_summary[mapping_conflict == FALSE]
  code_map[, `:=`(
    genotype = ifelse(nzchar(genotype_values), genotype_values, NA_character_),
    age_months = vapply(
      strsplit(age_values, ";", fixed = TRUE),
      function(z) if (length(z) && nzchar(z[1L])) safe_num(z[1L]) else NA_real_,
      numeric(1)
    ),
    sex = ifelse(nzchar(sex_values), sex_values, NA_character_),
    tissue = ifelse(nzchar(tissue_values), tissue_values, NA_character_)
  )]

  # Keep exact raw-name rows separately. A raw-name match takes precedence;
  # negative-mode files without a workbook sheet can use the verified ID
  # crosswalk (e.g., HIP_1 / CxF_1) from the positive-mode workbook.
  exact_summary <- map[!is_blank_text(raw_stem), .(
    n_genotype = data.table::uniqueN(genotype[!is.na(genotype)]),
    n_age = data.table::uniqueN(age_months[is.finite(age_months)]),
    n_sex = data.table::uniqueN(sex[!is.na(sex)]),
    genotype_values = paste(sort(unique(genotype[!is.na(genotype)])),
                            collapse = ";"),
    age_values = paste(sort(unique(age_months[is.finite(age_months)])),
                       collapse = ";"),
    sex_values = paste(sort(unique(sex[!is.na(sex)])), collapse = ";"),
    tissue_values = paste(sort(unique(tissue[!is.na(tissue)])),
                          collapse = ";"),
    sample_code_values = paste(sort(unique(sample_code)), collapse = ";"),
    n_workbook_polarity = data.table::uniqueN(
      workbook_polarity[!is.na(workbook_polarity)]
    ),
    workbook_polarity_values = paste(
      sort(unique(workbook_polarity[!is.na(workbook_polarity)])),
      collapse = ";"
    ),
    source_sheet = paste(sort(unique(source_sheet)), collapse = ";")
  ), by = .(raw_stem)]

  exact_summary[, mapping_conflict :=
    n_genotype > 1L | n_age > 1L | n_sex > 1L |
      n_workbook_polarity > 1L |
      grepl(";", tissue_values) | grepl(";", sample_code_values)]
  exact_conflicts <- exact_summary[mapping_conflict == TRUE]
  exact_summary <- exact_summary[mapping_conflict == FALSE]
  if (nrow(exact_conflicts)) {
    conflicts <- data.table::rbindlist(
      list(conflicts, exact_conflicts),
      fill = TRUE
    )
  }
  exact_summary[, `:=`(
    genotype = ifelse(nzchar(genotype_values), genotype_values, NA_character_),
    age_months = vapply(
      strsplit(age_values, ";", fixed = TRUE),
      function(z) if (length(z) && nzchar(z[1L])) safe_num(z[1L]) else NA_real_,
      numeric(1)
    ),
    sex = ifelse(nzchar(sex_values), sex_values, NA_character_),
    tissue = ifelse(nzchar(tissue_values), tissue_values, NA_character_),
    sample_code = ifelse(nzchar(sample_code_values), sample_code_values, NA_character_),
    workbook_polarity = ifelse(
      nzchar(workbook_polarity_values),
      workbook_polarity_values,
      NA_character_
    )
  )]

  list(
    map = map,
    code_map = code_map,
    exact_map = exact_summary,
    conflicts = conflicts
  )
}

apply_admodel_method_workbook_map <- function(ad_manifest, workbook_map,
                                               output_dir) {
  if (is.null(workbook_map) || !nrow(workbook_map$map)) {
    stop(
      "No usable TgF344-AD method workbook sample map was parsed. ",
      "Do not proceed to XCMS without genotype/age/sex mapping."
    )
  }

  d <- data.table::copy(ad_manifest)

  # Create a provisional processing-polarity field BEFORE workbook metadata
  # audit/export uses it. At this stage the value is inferred from the raw
  # filename only; the later raw scan-header audit (Section 11C) will replace
  # this provisional value with verified polarity wherever available.
  if (!"polarity_from_filename" %in% names(d)) {
    d[, polarity_from_filename := "unknown"]
  }
  if (!"processing_polarity" %in% names(d)) {
    d[, processing_polarity := fifelse(
      polarity_from_filename %in% c("positive_inferred", "negative_inferred"),
      sub("_inferred$", "", polarity_from_filename),
      "unknown"
    )]
  }

  d[, raw_stem := normalise_file_stem(file_name)]
  d[, sample_code := ifelse(
    sample_type == "Biological" & !is.na(sample_number),
    paste0(sample_matrix_code, "_", as.character(sample_number)),
    NA_character_
  )]
  d[, sample_code := toupper(sample_code)]

  exact_map <- workbook_map$exact_map
  code_map <- workbook_map$code_map

  exact_idx <- match(d$raw_stem, exact_map$raw_stem)
  code_idx <- match(d$sample_code, code_map$sample_code)

  use_exact <- !is.na(exact_idx)
  use_code <- !use_exact & !is.na(code_idx)

  d[, metadata_mapping_method := "UNMAPPED"]
  d[use_exact, metadata_mapping_method := "EXACT_RAW_NAME_MATCH"]
  d[use_code, metadata_mapping_method := "SAMPLE_CODE_CROSSWALK"]

  get_exact <- function(field) {
    out <- rep(NA, nrow(d))
    out[use_exact] <- exact_map[[field]][exact_idx[use_exact]]
    out
  }
  get_code <- function(field) {
    out <- rep(NA, nrow(d))
    out[use_code] <- code_map[[field]][code_idx[use_code]]
    out
  }
  mapped_value <- function(field) {
    a <- get_exact(field)
    b <- get_code(field)
    a[is.na(a) | (is.character(a) & !nzchar(a))] <-
      b[is.na(a) | (is.character(a) & !nzchar(a))]
    a
  }

  workbook_genotype <- mapped_value("genotype")
  workbook_age <- safe_num(mapped_value("age_months"))
  workbook_sex <- mapped_value("sex")
  workbook_tissue <- mapped_value("tissue")
  workbook_sample_code <- mapped_value("sample_code")
  workbook_polarity <- get_exact("workbook_polarity")

  # Preserve nonblank manually curated values from an existing template;
  # fill missing fields from the workbook map.
  if (!"genotype" %in% names(d)) d[, genotype := NA_character_]
  if (!"group" %in% names(d)) d[, group := NA_character_]
  if (!"age_months" %in% names(d)) d[, age_months := NA_real_]
  if (!"sex" %in% names(d)) d[, sex := NA_character_]

  fill <- is_blank_text(d$genotype) & !is_blank_text(workbook_genotype)
  d$genotype[fill] <- workbook_genotype[fill]

  fill <- !is.finite(safe_num(d$age_months)) & is.finite(workbook_age)
  d$age_months[fill] <- workbook_age[fill]

  fill <- is_blank_text(d$sex) & !is_blank_text(workbook_sex)
  d$sex[fill] <- workbook_sex[fill]

  d$workbook_polarity <- as.character(workbook_polarity)
  d[, processing_polarity := fifelse(
    polarity_from_filename %in% c("positive_inferred", "negative_inferred"),
    sub("_inferred$", "", polarity_from_filename),
    fifelse(
      workbook_polarity %in% c("positive", "negative"),
      workbook_polarity,
      "unknown"
    )
  )]
  d[, processing_polarity_source := fifelse(
    polarity_from_filename %in% c("positive_inferred", "negative_inferred"),
    "filename_inference",
    fifelse(
      workbook_polarity %in% c("positive", "negative"),
      "exact_raw_name_method_workbook",
      "unknown"
    )
  )]

  fill <- is_blank_text(d$sample_code) & !is_blank_text(workbook_sample_code)
  d$sample_code[fill] <- workbook_sample_code[fill]

  fill <- is_blank_text(d$tissue) & !is_blank_text(workbook_tissue)
  d$tissue[fill] <- workbook_tissue[fill]

  # The method workbook sheet names explicitly identify CxF as CORTEX_FRONTAL.
  # This corrects the earlier unresolved filename-code label.
  d[sample_matrix_code == "CxF" & !is.na(workbook_tissue),
    tissue := "Frontal cortex"]
  d[sample_matrix_code == "HIP" & !is.na(workbook_tissue),
    tissue := "Hippocampus"]

  d[sample_matrix_code == "CxF",
    sample_matrix_interpretation :=
      "Frontal_cortex_confirmed_by_CORTEX_FRONTAL_method_workbook"]
  d[sample_matrix_code == "HIP",
    sample_matrix_interpretation :=
      "Hippocampus_confirmed_by_HIPPOCAMPE_method_workbook"]

  if ("sample_type" %in% names(d)) {
    bio <- d$sample_type == "Biological"
  } else {
    bio <- rep(TRUE, nrow(d))
  }

  d[bio & is_blank_text(group) & !is_blank_text(genotype),
    group := genotype]

  d[, group_verified := (
    !is_blank_text(genotype) &
      is.finite(safe_num(age_months)) &
      !is_blank_text(sex) &
      genotype %in% c("WT", "TgF344_AD")
  )]
  d[!bio, group_verified := NA]

  d[metadata_mapping_method == "EXACT_RAW_NAME_MATCH",
    metadata_source := "Method workbook: exact raw-name match + ECH annotation"]
  d[metadata_mapping_method == "SAMPLE_CODE_CROSSWALK",
    metadata_source := "Method workbook: verified tissue-specific sample-code crosswalk + ECH annotation"]

  # Keep source annotation and workbook sheet traceability.
  d[, workbook_genotype := workbook_genotype]
  d[, workbook_age_months := workbook_age]
  d[, workbook_sex := workbook_sex]
  d[, workbook_tissue := workbook_tissue]

  # Export raw-file record counts by genotype, age, sex and tissue.
  # These are acquisition-file counts, NOT independent-animal counts.
  if (any(bio)) {
    group_counts <- d[bio, .(
      n_raw_file_records = .N,
      n_unique_sample_codes = data.table::uniqueN(sample_code)
    ), by = .(genotype, age_months, sex, tissue, chromatography)]
    write_dt(
      group_counts,
      file.path(output_dir, "MSV000097345_METADATA_GROUP_COUNTS_RAW_FILES.csv")
    )
  }

  metadata_audit <- d[, .(
    dataset_id, sample_id, file_name, sample_type, sample_code,
sample_matrix_code, tissue, chromatography, processing_polarity,
    processing_polarity_source, workbook_polarity,
    genotype, group, age_months, sex, metadata_mapping_method,
    metadata_source, group_verified, workbook_genotype,
    workbook_age_months, workbook_sex, workbook_tissue
  )]

  write_dt(
    workbook_map$map,
    file.path(output_dir, "MSV000097345_METHOD_WORKBOOK_SAMPLE_MAP.csv")
  )
  write_dt(
    workbook_map$conflicts,
    file.path(output_dir, "MSV000097345_METHOD_WORKBOOK_MAPPING_CONFLICTS.csv")
  )
  write_dt(
    metadata_audit,
    file.path(output_dir, "MSV000097345_METADATA_RECONCILIATION_AUDIT.csv")
  )

  unmapped <- metadata_audit[
    sample_type == "Biological" &
      (is_blank_text(genotype) | !is.finite(safe_num(age_months)) |
         is_blank_text(sex) | !group_verified)
  ]
  write_dt(
    unmapped,
    file.path(output_dir, "MSV000097345_UNMAPPED_BIOLOGICAL_SAMPLES.csv")
  )

  if (nrow(workbook_map$conflicts)) {
    log_msg("Workbook sample-code conflicts found: ",
            nrow(workbook_map$conflicts))
  }

  d[]
}


# ======================== 6B. PUBLIC AD EVIDENCE IMPORT ==========================

find_csv_by_normalized_basename <- function(root, target_name) {
  if (is.null(root) || !dir.exists(root)) return(NA_character_)
  target_key <- tolower(gsub("[^a-z0-9]", "", target_name))
  candidates <- list.files(
    root, pattern = "\\.csv$", recursive = TRUE,
    full.names = TRUE, ignore.case = TRUE
  )
  if (!length(candidates)) return(NA_character_)
  keys <- tolower(gsub("[^a-z0-9]", "", basename(candidates)))
  hit <- candidates[keys == target_key]
  if (!length(hit)) return(NA_character_)
  # Prefer the shallowest path when duplicate copies exist.
  depth <- lengths(strsplit(gsub("\\\\", "/", hit), "/", fixed = TRUE))
  hit[order(depth, nchar(hit))][1L]
}

canonicalize_metabolite_name <- function(x) {
  z <- tolower(trimws(as.character(x)))
  out <- as.character(x)
  out[z %in% c("quinolinate", "quinolinic acid")] <- "Quinolinic acid"
  out[z %in% c("3-hydroxy-kynurenine", "3-hydroxykynurenine")] <-
    "3-Hydroxykynurenine"
  out[z %in% c("niacinamide", "nicotinamide", "nam")] <- "NAM"
  out[z %in% c("tryptophan")] <- "Tryptophan"
  out[z %in% c("kynurenine")] <- "Kynurenine"
  out[z %in% c("kynurenic acid")] <- "Kynurenic acid"
  out[z %in% c("nad+")] <- "NAD+"
  out[z %in% c("nadh")] <- "NADH"
  out[z %in% c("nadp+")] <- "NADP+"
  out[z %in% c("nadph")] <- "NADPH"
  out[z %in% c("nmn")] <- "NMN"
  out[z %in% c("nr")] <- "NR"
  out
}

export_plos_figure_source_workbook <- function(plos_root, output_dir) {
  if (!dir.exists(plos_root)) return(data.table())
  if (!requireNamespace("readxl", quietly = TRUE)) {
    log_msg("readxl not installed; PLOS s024 workbook export skipped.")
    return(data.table())
  }

  files <- list.files(
    plos_root,
    pattern = "^pbio\\.3002607\\.s024\\.xlsx$",
    recursive = TRUE,
    full.names = TRUE,
    ignore.case = TRUE
  )
  if (!length(files)) {
    log_msg("PLOS AD 2024 s024 figure-source workbook not found.")
    return(data.table())
  }

  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  audit <- list()
  ai <- 0L

  for (f in files) {
    sheets <- tryCatch(readxl::excel_sheets(f), error = function(e) character())
    for (sh in sheets) {
      dat <- tryCatch(
        as.data.table(readxl::read_excel(f, sheet = sh)),
        error = function(e) {
          log_msg("PLOS workbook sheet read failed: ", sh, " | ",
                  conditionMessage(e))
          NULL
        }
      )
      if (is.null(dat)) next

      out_name <- paste0(
        "PLOS_AD_2024_s024__",
        safe_filename(sh), ".csv"
      )
      write_dt(dat, file.path(output_dir, out_name))
      ai <- ai + 1L
      audit[[ai]] <- data.table(
        workbook = normalizePath(f, winslash = "/", mustWork = FALSE),
        sheet = sh,
        n_rows = nrow(dat),
        n_columns = ncol(dat),
        columns = paste(names(dat), collapse = " | "),
        exported_csv = out_name
      )
    }
  }

  if (!length(audit)) return(data.table())
  rbindlist(audit, fill = TRUE)
}

load_public_ad_evidence <- function() {
  out_root <- file.path(ANALYSIS_DIR, "13_AD_PUBLIC_EVIDENCE")
  dir.create(out_root, recursive = TRUE, showWarnings = FALSE)

  inventory_path <- file.path(AD_NAD_ROOT, "METABOLITE_EVIDENCE_INVENTORY.csv")
  if (!file.exists(inventory_path)) {
    inventory_path <- find_csv_by_normalized_basename(
      AD_NAD_ROOT, "METABOLITE_EVIDENCE_INVENTORY.csv"
    )
  }

  source_manifest_path <- file.path(AD_NAD_ROOT, "COMBINED_SOURCE_MANIFEST.csv")
  if (!file.exists(source_manifest_path)) {
    source_manifest_path <- find_csv_by_normalized_basename(
      AD_NAD_ROOT, "COMBINED_SOURCE_MANIFEST.csv"
    )
  }

  file_manifest_path <- find_csv_by_normalized_basename(
    STAGE0_SUMMARY_ROOT, "COMBINED_DATASET_FILE_MANIFEST.csv"
  )
  if (is.na(file_manifest_path)) {
    file_manifest_path <- find_csv_by_normalized_basename(
      AD_NAD_ROOT, "COMBINED_DATASET_FILE_MANIFEST.csv"
    )
  }
  if (is.na(file_manifest_path)) {
    file_manifest_path <- find_csv_by_normalized_basename(
      DATA_ROOT, "COMBINED_DATASET_FILE_MANIFEST.csv"
    )
  }

  inv <- read_dt_safe(inventory_path)
  if (!is.null(inv) && nrow(inv)) {
    required_cols <- c(
      "dataset_id", "original_metabolite_name", "standardized_name",
      "category", "tissue", "evidence_level", "source", "limitation"
    )
    for (cc in required_cols) {
      if (!cc %in% names(inv)) inv[, (cc) := NA_character_]
    }
    if (!"numeric_rows" %in% names(inv)) inv[, numeric_rows := NA_real_]
    if (!"missing_rows" %in% names(inv)) inv[, missing_rows := NA_real_]

    inv[, dataset_id := as.character(dataset_id)]
    inv[, standardized_name := as.character(standardized_name)]
    inv[, canonical_metabolite_name := canonicalize_metabolite_name(standardized_name)]
    inv[, evidence_level := as.character(evidence_level)]
    inv[, evidence_status_class := "OTHER_REPORTED_EVIDENCE"]
    inv[
      grepl("not_confirmed|unconfirmed", evidence_level, ignore.case = TRUE),
      evidence_status_class := "NOT_CONFIRMED_IN_RETRIEVED_MATERIAL"
    ]
    inv[
      grepl("direct_measurement", evidence_level, ignore.case = TRUE),
      evidence_status_class := "PUBLICATION_REPORTED_DIRECT_MEASUREMENT_OR_LABELING"
    ]
    inv[
      grepl("annotated_metabolite", evidence_level, ignore.case = TRUE),
      evidence_status_class := "PUBLIC_SUPPLEMENT_ANNOTATION_NOT_CONFIRMED_QUANTITATION"
    ]
    inv[
      grepl("figure-source", evidence_level, ignore.case = TRUE),
      evidence_status_class := "PUBLIC_FIGURE_SOURCE_READINGS_NO_SUBJECT_ID"
    ]
    inv[
      grepl("absolute concentration group summary", evidence_level, ignore.case = TRUE),
      evidence_status_class := "PUBLISHED_GROUP_SUMMARY_NO_PARTICIPANT_MATRIX"
    ]
    inv[
      grepl("targeted relative result", evidence_level, ignore.case = TRUE),
      evidence_status_class := "PUBLISHED_TARGETED_RELATIVE_RESULT"
    ]
    inv[
      grepl("analytical transition", evidence_level, ignore.case = TRUE),
      evidence_status_class := "METHOD_PANEL_ONLY_NOT_QUANTITATIVE_RESULT"
    ]

    write_dt(
      inv,
      file.path(out_root, "PUBLIC_AD_METABOLITE_EVIDENCE_INVENTORY_IMPORTED.csv")
    )

    inv_summary <- inv[, .(
      n_inventory_rows = .N,
      n_named_metabolites = sum(
        !is.na(standardized_name) & nzchar(trimws(standardized_name))
      ),
      n_not_confirmed = sum(
        evidence_status_class == "NOT_CONFIRMED_IN_RETRIEVED_MATERIAL",
        na.rm = TRUE
      ),
      n_numeric_rows_reported = sum(safe_num(numeric_rows), na.rm = TRUE)
    ), by = dataset_id]
    write_dt(
      inv_summary,
      file.path(out_root, "PUBLIC_AD_METABOLITE_EVIDENCE_SUMMARY.csv")
    )
  } else {
    log_msg("Public AD metabolite evidence inventory not found or empty: ",
            inventory_path)
  }

  source_manifest <- read_dt_safe(source_manifest_path)
  if (!is.null(source_manifest) && nrow(source_manifest)) {
    group_cols <- intersect(
      c("dataset_id", "status", "integrity_status"),
      names(source_manifest)
    )
    if (length(group_cols)) {
      sm_summary <- source_manifest[, .(n_files = .N),
                                    by = group_cols]
      write_dt(
        sm_summary,
        file.path(out_root, "PUBLIC_SOURCE_MANIFEST_STATUS_SUMMARY.csv")
      )
    }
  } else {
    log_msg("Combined source manifest not found or empty: ", source_manifest_path)
  }

  file_manifest <- read_dt_safe(file_manifest_path)
  if (!is.null(file_manifest) && nrow(file_manifest)) {
    group_cols <- intersect(
      c("dataset_id", "file_type", "download_status"),
      names(file_manifest)
    )
    if (length(group_cols)) {
      fm_summary <- file_manifest[, .(
        n_files = .N,
        total_file_size_MB = if ("file_size_MB" %in% names(file_manifest)) {
          sum(safe_num(file_size_MB), na.rm = TRUE)
        } else {
          NA_real_
        }
      ), by = group_cols]
      write_dt(
        fm_summary,
        file.path(out_root, "COMBINED_FILE_MANIFEST_STATUS_SUMMARY.csv")
      )
    }
  } else {
    log_msg("Combined dataset file manifest not found or empty: ",
            file_manifest_path)
  }

  # Export the PLOS s024 figure-source workbook only. It is processed
  # supplementary data, not a raw LC-MS file and is never passed to XCMS.
  plos_audit <- export_plos_figure_source_workbook(
    file.path(AD_NAD_ROOT, "01_PLOS_AD_MULTIOMICS_2024"),
    file.path(out_root, "PLOS_AD_2024_S024_EXPORTED_SHEETS")
  )
  write_dt(
    plos_audit,
    file.path(out_root, "PLOS_AD_2024_S024_SHEET_AUDIT.csv")
  )

  # Keep the 2019 DOCX supplementary sources explicitly visible in the audit.
  csf_root <- file.path(AD_NAD_ROOT, "02_AD_CSF_PLASMA_METABOLOMICS_2019")
  docx_files <- if (dir.exists(csf_root)) {
    list.files(csf_root, pattern = "\\.docx$", recursive = TRUE,
               full.names = TRUE, ignore.case = TRUE)
  } else {
    character()
  }
  if (length(docx_files)) {
    fi <- file.info(docx_files)
    docx_audit <- data.table(
      file_path = normalizePath(docx_files, winslash = "/", mustWork = FALSE),
      file_name = basename(docx_files),
      size_MB = round(fi$size / 1024^2, 3),
      role = "Published supplementary document; not raw LC-MS input",
      table_values_extracted_by_this_script = FALSE
    )
    write_dt(
      docx_audit,
      file.path(out_root, "AD_CSF_PLASMA_2019_DOCX_SOURCE_AUDIT.csv")
    )
  }

  # Prepare a transparent manual extraction template for the published
  # CSF/plasma group summaries. The inventory does not contain the numeric
  # group values, so no values are imputed or fabricated here.
  if (!is.null(inv) && nrow(inv)) {
    csf_inv <- inv[dataset_id == "AD_CSF_PLASMA_2019" &
                     !is.na(standardized_name) &
                     nzchar(trimws(standardized_name))]
    if (nrow(csf_inv)) {
      csf_template <- unique(csf_inv[, .(
        dataset_id,
        metabolite = canonical_metabolite_name,
        original_metabolite_name,
        tissue,
        evidence_level,
        source_reference = source,
        group_1 = NA_character_,
        n_group_1 = NA_integer_,
        mean_group_1 = NA_real_,
        sd_group_1 = NA_real_,
        median_group_1 = NA_real_,
        iqr_group_1 = NA_real_,
        group_2 = NA_character_,
        n_group_2 = NA_integer_,
        mean_group_2 = NA_real_,
        sd_group_2 = NA_real_,
        median_group_2 = NA_real_,
        iqr_group_2 = NA_real_,
        unit = NA_character_,
        fold_change = NA_real_,
        p_value = NA_real_,
        fdr = NA_real_,
        extraction_status = "Pending_manual_transcription_from_source_DOCX"
      )])
      write_dt(
        csf_template,
        file.path(out_root,
                  "AD_CSF_PLASMA_2019_GROUP_SUMMARY_EXTRACTION_TEMPLATE.csv")
      )
    }
  }

  list(
    inventory = inv,
    source_manifest = source_manifest,
    file_manifest = file_manifest,
    inventory_path = inventory_path,
    source_manifest_path = source_manifest_path,
    file_manifest_path = file_manifest_path
  )
}

# =========================== 7. RAW HEADER AUDIT ================================

normalise_polarity <- function(x) {
  z <- tolower(trimws(as.character(x)))
  if (z %in% c("1", "+1", "positive", "pos", "+", "p")) return("positive")
  if (z %in% c("-1", "negative", "neg", "-", "n")) return("negative")
  "unknown"
}

read_raw_header_summary <- function(file_path, dataset_id, file_name) {
  base_row <- data.table(
    dataset_id = dataset_id,
    file_name = file_name,
    file_path = file_path,
    header_ok = FALSE,
    header_error = NA_character_,
    n_scans = NA_integer_,
    n_ms1 = NA_integer_,
    n_ms2 = NA_integer_,
    polarity_mode = "unknown",
    polarity_raw = NA_character_,
    rt_min_seconds = NA_real_,
    rt_max_seconds = NA_real_,
    total_ms1_tic = NA_real_,
    median_ms1_tic = NA_real_,
    median_ms1_peaks = NA_real_,
    mz_min = NA_real_,
    mz_max = NA_real_
  )

  ans <- tryCatch({
    ms <- mzR::openMSfile(file_path)
    on.exit(try(close(ms), silent = TRUE), add = TRUE)
    h <- as.data.table(mzR::header(ms))

    if (!nrow(h)) stop("No scan header rows returned.")

    ms_col <- first_existing_col(h, c("msLevel", "ms_level"))
    pol_col <- first_existing_col(h, c("polarity"))
    rt_col <- first_existing_col(h, c("retentionTime", "retention_time"))
    tic_col <- first_existing_col(h, c("totIonCurrent", "totalIonCurrent", "tic"))
    pk_col <- first_existing_col(h, c("peaksCount", "peakCount"))
    low_col <- first_existing_col(h, c("lowMZ", "lowMz"))
    high_col <- first_existing_col(h, c("highMZ", "highMz"))

    ms_level <- if (!is.na(ms_col)) safe_num(h[[ms_col]]) else rep(NA_real_, nrow(h))
    ms1 <- if (all(is.na(ms_level))) rep(TRUE, nrow(h)) else ms_level == 1
    ms2 <- if (all(is.na(ms_level))) rep(FALSE, nrow(h)) else ms_level == 2

    pol_raw <- if (!is.na(pol_col)) unique(as.character(h[[pol_col]])) else character()
    pol_norm <- unique(vapply(pol_raw, normalise_polarity, character(1)))
    pol_norm <- pol_norm[pol_norm != "unknown"]
    pol_mode <- if (length(pol_norm) == 1L) pol_norm[1L] else
      if (length(pol_norm) > 1L) "mixed" else "unknown"

    rt <- if (!is.na(rt_col)) safe_num(h[[rt_col]]) else numeric()
    tic <- if (!is.na(tic_col)) safe_num(h[[tic_col]]) else numeric()
    pk <- if (!is.na(pk_col)) safe_num(h[[pk_col]]) else numeric()
    low <- if (!is.na(low_col)) safe_num(h[[low_col]]) else numeric()
    high <- if (!is.na(high_col)) safe_num(h[[high_col]]) else numeric()

    base_row[, `:=`(
      header_ok = TRUE,
      n_scans = nrow(h),
      n_ms1 = sum(ms1, na.rm = TRUE),
      n_ms2 = sum(ms2, na.rm = TRUE),
      polarity_mode = pol_mode,
      polarity_raw = paste(pol_raw, collapse = ";"),
      rt_min_seconds = if (any(is.finite(rt))) min(rt, na.rm = TRUE) else NA_real_,
      rt_max_seconds = if (any(is.finite(rt))) max(rt, na.rm = TRUE) else NA_real_,
      total_ms1_tic = if (length(tic)) sum(tic[ms1], na.rm = TRUE) else NA_real_,
      median_ms1_tic = if (length(tic)) median(tic[ms1], na.rm = TRUE) else NA_real_,
      median_ms1_peaks = if (length(pk)) median(pk[ms1], na.rm = TRUE) else NA_real_,
      mz_min = if (any(is.finite(low))) min(low, na.rm = TRUE) else NA_real_,
      mz_max = if (any(is.finite(high))) max(high, na.rm = TRUE) else NA_real_
    )]
    base_row
  }, error = function(e) {
    base_row[, header_error := conditionMessage(e)]
    base_row
  })

  ans
}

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

# ============================= 9. XCMS PROCESSING ===============================

build_sample_groups_for_xcms <- function(meta) {
  if ("group" %in% names(meta)) {
    g <- as.character(meta$group)
  } else {
    g <- rep(NA_character_, nrow(meta))
  }

  st <- if ("sample_type" %in% names(meta)) {
    as.character(meta$sample_type)
  } else {
    rep("Biological", nrow(meta))
  }

  g[is_blank_text(g)] <- NA_character_

  # For TgF344-AD, preserve genotype- and age-specific features during
  # density grouping. The four expected biological strata are WT_7m,
  # WT_22m, TgF344_AD_7m and TgF344_AD_22m.
  if ("age_months" %in% names(meta)) {
    age_value <- safe_num(meta$age_months)
    use_age <- !is.na(g) & is.finite(age_value) & st == "Biological"
    g[use_age] <- paste0(g[use_age], "_", as.character(age_value[use_age]), "m")
  }

  # Pooled QCs and blanks remain in the feature intensity matrix and QC
  # calculations, but are excluded from feature-definition sample groups.
  # This prevents QC-only or blank-only peaks from defining biological features.
  g[st %in% c("Blank", "QC")] <- NA_character_

  # Preserve any biological samples that remain unassigned as an explicit group.
  g[is.na(g) & st == "Biological"] <- "Biological_unassigned"

  factor(g)
}

# Regression test: XCMS feature grouping must retain genotype x age strata
# and must exclude pooled QC/blank injections from feature-definition groups.
.xcms_group_test_meta <- data.table::data.table(
  group = c("WT", "WT", "TgF344_AD", "TgF344_AD", NA_character_),
  age_months = c(7, 22, 7, 22, NA_real_),
  sample_type = c("Biological", "Biological", "Biological",
                  "Biological", "QC")
)
.xcms_group_test_result <- as.character(
  build_sample_groups_for_xcms(.xcms_group_test_meta)
)
.xcms_group_test_expected <- c(
  "WT_7m", "WT_22m", "TgF344_AD_7m", "TgF344_AD_22m", NA_character_
)
if (!identical(.xcms_group_test_result, .xcms_group_test_expected)) {
  stop(
    "XCMS genotype-by-age sample-group regression test failed. ",
    "Do not continue to peak grouping."
  )
}
rm(
  .xcms_group_test_meta,
  .xcms_group_test_result,
  .xcms_group_test_expected
)


extract_feature_matrix <- function(xdata, meta) {
  fd0 <- as.data.frame(xcms::featureDefinitions(xdata))
  if (!nrow(fd0)) stop("No grouped features returned by XCMS.")

  fid <- rownames(fd0)
  if (is.null(fid) || any(!nzchar(fid))) {
    fid <- paste0("FT", seq_len(nrow(fd0)))
  }
  fd0$feature_id <- as.character(fid)
  fd <- as.data.table(fd0)

  fv <- as.matrix(xcms::featureValues(xdata, value = "into"))
  if (is.null(dim(fv))) stop("XCMS featureValues did not return a matrix.")

  if (nrow(fv) == nrow(fd) && ncol(fv) == nrow(meta)) {
    if (!is.null(colnames(fv)) &&
        all(as.character(meta$file_name) %in% colnames(fv))) {
      fv <- fv[, as.character(meta$file_name), drop = FALSE]
    }
    mat <- t(fv)
  } else if (ncol(fv) == nrow(fd) && nrow(fv) == nrow(meta)) {
    mat <- fv
  } else {
    stop(
      "featureValues dimensions do not match featureDefinitions and sample count. ",
      "featureValues=", paste(dim(fv), collapse = "x"),
      "; features=", nrow(fd), "; samples=", nrow(meta)
    )
  }

  rownames(mat) <- as.character(meta$sample_id)
  colnames(mat) <- fd$feature_id
  storage.mode(mat) <- "numeric"

  list(feature_definitions = fd, intensity_matrix = mat)
}

make_grouped_detection_long <- function(fd, meta, batch_id = NA_character_) {
  # XCMS featureDefinitions sample-group columns contain the number of samples
  # in each group in which the feature was detected during original peak picking.
  # These are pre-gap-filling detection counts, unlike featureValues after
  # fillChromPeaks. See the XCMS featureDefinitions documentation.
  fd <- data.table::as.data.table(data.table::copy(fd))
  if (!"feature_id" %in% names(fd)) {
    stop("feature_id is missing from feature definitions.")
  }
  if (!"sample_type" %in% names(meta)) {
    stop("sample_type is missing from metadata for raw detection audit.")
  }

  sample_type <- as.character(meta$sample_type)
  sample_group <- as.character(build_sample_groups_for_xcms(meta))
  bio_assigned <- sample_type == "Biological" &
    !is.na(sample_group) & nzchar(sample_group)
  n_bio_total <- sum(sample_type == "Biological", na.rm = TRUE)
  group_levels <- sort(unique(sample_group[bio_assigned]))

  if (!length(group_levels)) {
    return(data.table::data.table(
      batch_id = character(),
      feature_id = character(),
      sample_group = character(),
      n_biological_raw_files = integer(),
      n_unique_biological_sample_codes = integer(),
      one_raw_file_per_sample_code = logical(),
      all_biological_samples_accounted_for = logical(),
      n_raw_detected_samples = integer(),
      raw_peak_detection_fraction = numeric(),
      n_raw_detected_sample_codes = integer(),
      raw_peak_detection_fraction_sample_codes = numeric(),
      raw_detection_unit = character(),
      raw_detection_status = character(),
      raw_detection_source = character()
    ))
  }

  sample_code <- if ("sample_code" %in% names(meta)) {
    as.character(meta$sample_code)
  } else {
    as.character(meta$sample_id)
  }
  if ("sample_id" %in% names(meta)) {
    missing_code <- is_blank_text(sample_code)
    sample_code[missing_code] <- as.character(meta$sample_id[missing_code])
  }

  n_grouped_files <- sum(vapply(
    group_levels,
    function(g) as.integer(sum(bio_assigned & sample_group == g, na.rm = TRUE)),
    integer(1)
  ))
  all_bio_accounted <- identical(as.integer(n_grouped_files),
                                 as.integer(n_bio_total))

  out <- vector("list", length(group_levels))
  for (i in seq_along(group_levels)) {
    g <- group_levels[i]
    idx <- which(bio_assigned & sample_group == g)
    n_files <- length(idx)
    n_unique_codes <- data.table::uniqueN(sample_code[idx])
    one_file_per_code <- n_files == n_unique_codes
    has_group_column <- g %in% names(fd)

    if (has_group_column) {
      raw_n <- safe_num(fd[[g]])
      valid <- is.finite(raw_n) & raw_n >= 0 &
        raw_n <= n_files & abs(raw_n - round(raw_n)) < 1e-8
    } else {
      raw_n <- rep(NA_real_, nrow(fd))
      valid <- rep(FALSE, nrow(fd))
    }

    status <- if (!has_group_column) {
      rep("GROUP_COLUMN_MISSING", nrow(fd))
    } else {
      ifelse(valid, "AVAILABLE", "INVALID_GROUP_COUNT")
    }

    out[[i]] <- data.table::data.table(
      batch_id = as.character(batch_id),
      feature_id = as.character(fd$feature_id),
      sample_group = g,
      n_biological_raw_files = as.integer(n_files),
      n_unique_biological_sample_codes = as.integer(n_unique_codes),
      one_raw_file_per_sample_code = one_file_per_code,
      all_biological_samples_accounted_for = all_bio_accounted,
      n_raw_detected_samples = ifelse(
        valid, as.integer(round(raw_n)), NA_integer_
      ),
      raw_peak_detection_fraction = ifelse(
        valid & n_files > 0L, raw_n / n_files, NA_real_
      ),
      n_raw_detected_sample_codes = ifelse(
        valid & one_file_per_code, as.integer(round(raw_n)), NA_integer_
      ),
      raw_peak_detection_fraction_sample_codes = ifelse(
        valid & one_file_per_code & n_unique_codes > 0L,
        raw_n / n_unique_codes, NA_real_
      ),
      raw_detection_unit = if (one_file_per_code) {
        "sample_code (one raw file per code)"
      } else {
        "raw file/injection; repeated sample codes present"
      },
      raw_detection_status = status,
      raw_detection_source =
        "XCMS featureDefinitions sample-group counts; pre-gap-filling"
    )
  }

  data.table::rbindlist(out, use.names = TRUE, fill = TRUE)
}

calculate_feature_qc <- function(mat, meta, fd) {
  # Detection-aware QC:
  # - raw biological detection is reconstructed from XCMS sample-group counts
  #   in featureDefinitions (pre-gap-filling);
  # - non-zero intensity proportions and QC RSD are explicitly post-gap-filling.
  mat <- as.matrix(mat)
  storage.mode(mat) <- "numeric"

  if (nrow(mat) != nrow(meta)) {
    stop("QC matrix rows do not match metadata rows.")
  }
  if (!"sample_type" %in% names(meta)) {
    stop("sample_type is missing from sample metadata.")
  }

  st <- as.character(meta$sample_type)
  bio_idx <- which(st == "Biological")
  blank_idx <- which(st == "Blank")
  qc_idx <- which(st == "QC")
  n_features <- ncol(mat)

  empty_num <- rep(NA_real_, n_features)
  bio_mat <- if (length(bio_idx)) mat[bio_idx, , drop = FALSE] else
    matrix(numeric(), nrow = 0L, ncol = n_features)
  blank_mat <- if (length(blank_idx)) mat[blank_idx, , drop = FALSE] else
    matrix(numeric(), nrow = 0L, ncol = n_features)
  qc_mat <- if (length(qc_idx)) mat[qc_idx, , drop = FALSE] else
    matrix(numeric(), nrow = 0L, ncol = n_features)

  bio_nonzero_gapfilled <- if (length(bio_idx)) {
    is.finite(bio_mat) & bio_mat > 0
  } else {
    matrix(FALSE, nrow = 0L, ncol = n_features)
  }
  blank_nonzero_gapfilled <- if (length(blank_idx)) {
    is.finite(blank_mat) & blank_mat > 0
  } else {
    matrix(FALSE, nrow = 0L, ncol = n_features)
  }
  qc_nonzero_gapfilled <- if (length(qc_idx)) {
    is.finite(qc_mat) & qc_mat > 0
  } else {
    matrix(FALSE, nrow = 0L, ncol = n_features)
  }

  n_bio_nonzero_gapfilled <- if (length(bio_idx)) {
    colSums(bio_nonzero_gapfilled)
  } else rep(0L, n_features)
  bio_nonzero_fraction_gapfilled <- if (length(bio_idx)) {
    n_bio_nonzero_gapfilled / length(bio_idx)
  } else empty_num

  median_finite <- function(x) {
    if (!nrow(x)) return(rep(NA_real_, ncol(x)))
    vapply(seq_len(ncol(x)), function(j) {
      z <- x[, j]
      z <- z[is.finite(z)]
      if (length(z)) stats::median(z) else NA_real_
    }, numeric(1))
  }

  bio_median_gapfilled <- if (length(bio_idx)) {
    median_finite(bio_mat)
  } else empty_num
  blank_median_gapfilled <- if (length(blank_idx)) {
    median_finite(blank_mat)
  } else empty_num

  n_blank_nonzero_gapfilled <- if (length(blank_idx)) {
    colSums(blank_nonzero_gapfilled)
  } else rep(NA_integer_, n_features)
  blank_nonzero_fraction_gapfilled <- if (length(blank_idx)) {
    n_blank_nonzero_gapfilled / length(blank_idx)
  } else empty_num

  n_qc_nonzero_gapfilled <- if (length(qc_idx)) {
    colSums(qc_nonzero_gapfilled)
  } else rep(NA_integer_, n_features)

  qc_mean_gapfilled <- rep(NA_real_, n_features)
  qc_rsd_gapfilled <- rep(NA_real_, n_features)
  qc_n_positive_gapfilled <- rep(0L, n_features)
  if (length(qc_idx)) {
    for (j in seq_len(n_features)) {
      z <- qc_mat[, j]
      z <- z[is.finite(z) & z > 0]
      qc_n_positive_gapfilled[j] <- length(z)
      if (length(z)) qc_mean_gapfilled[j] <- mean(z)
      if (length(z) >= 3L && is.finite(qc_mean_gapfilled[j]) &&
          qc_mean_gapfilled[j] > 0) {
        qc_rsd_gapfilled[j] <- 100 * stats::sd(z) / qc_mean_gapfilled[j]
      }
    }
  }

  bio_to_blank_ratio_gapfilled <- rep(NA_real_, n_features)
  ok_ratio <- is.finite(bio_median_gapfilled) &
    bio_median_gapfilled > 0 &
    is.finite(blank_median_gapfilled) &
    blank_median_gapfilled > 0
  bio_to_blank_ratio_gapfilled[ok_ratio] <-
    bio_median_gapfilled[ok_ratio] / blank_median_gapfilled[ok_ratio]
  bio_to_blank_ratio_gapfilled[
    is.finite(bio_median_gapfilled) & bio_median_gapfilled > 0 &
      is.finite(blank_median_gapfilled) & blank_median_gapfilled == 0
  ] <- Inf

  blank_pass_gapfilled <- rep(NA, n_features)
  if (length(blank_idx)) {
    blank_pass_gapfilled <- is.finite(bio_median_gapfilled) &
      bio_median_gapfilled > 0 &
      (is.infinite(bio_to_blank_ratio_gapfilled) |
         (is.finite(bio_to_blank_ratio_gapfilled) &
            bio_to_blank_ratio_gapfilled >= BLANK_BIOLOGICAL_RATIO_MIN)) &
      is.finite(blank_nonzero_fraction_gapfilled) &
      blank_nonzero_fraction_gapfilled <= BLANK_DETECTION_MAX
  }

  qc_pass_gapfilled <- rep(NA, n_features)
  qc_estimable <- qc_n_positive_gapfilled >= 3L &
    is.finite(qc_rsd_gapfilled)
  qc_pass_gapfilled[qc_estimable] <-
    qc_rsd_gapfilled[qc_estimable] <= QC_RSD_MAX_PERCENT

  q <- data.table::data.table(
    feature_id = colnames(mat),
    n_biological_samples = as.integer(length(bio_idx)),
    n_biological_nonzero_gapfilled = as.integer(n_bio_nonzero_gapfilled),
    biological_nonzero_fraction_gapfilled =
      bio_nonzero_fraction_gapfilled,
    biological_median_intensity_gapfilled = bio_median_gapfilled,
    n_blank_samples = as.integer(length(blank_idx)),
    n_blank_nonzero_gapfilled = as.integer(n_blank_nonzero_gapfilled),
    blank_nonzero_fraction_gapfilled =
      blank_nonzero_fraction_gapfilled,
    blank_median_intensity_gapfilled = blank_median_gapfilled,
    biological_to_blank_median_ratio_gapfilled =
      bio_to_blank_ratio_gapfilled,
    blank_filter_pass_gapfilled_annotation = blank_pass_gapfilled,
    n_QC_samples = as.integer(length(qc_idx)),
    n_QC_nonzero_gapfilled = as.integer(n_qc_nonzero_gapfilled),
    qc_RSD_n_positive_gapfilled = as.integer(qc_n_positive_gapfilled),
    qc_mean_intensity_positive_gapfilled = qc_mean_gapfilled,
    qc_RSD_percent_gapfilled_matrix = qc_rsd_gapfilled,
    qc_RSD_pass_gapfilled_annotation = qc_pass_gapfilled,
    qc_RSD_basis =
      "Post-gap-filling feature intensity matrix; not original peak-presence QC"
  )

  fd_dt <- data.table::as.data.table(data.table::copy(fd))
  if (!"feature_id" %in% names(fd_dt)) {
    stop("feature_id is missing from feature definitions.")
  }
  if (!is.null(fd_dt) && nrow(fd_dt)) {
    q <- merge(q, fd_dt, by = "feature_id", all.x = TRUE, sort = FALSE)
  }

  det_long <- make_grouped_detection_long(fd_dt, meta)
  if (nrow(det_long)) {
    raw_summary <- det_long[, .(
      n_biological_grouped_raw_files = sum(
        n_biological_raw_files[!duplicated(sample_group)], na.rm = TRUE
      ),
      n_unique_biological_sample_codes = sum(
        n_unique_biological_sample_codes[!duplicated(sample_group)],
        na.rm = TRUE
      ),
      n_biological_detected = if (
        all(raw_detection_status == "AVAILABLE") &&
        all(all_biological_samples_accounted_for)
      ) sum(n_raw_detected_samples, na.rm = TRUE) else NA_integer_,
      biological_detection_fraction = if (
        all(raw_detection_status == "AVAILABLE") &&
        all(all_biological_samples_accounted_for) &&
        sum(n_biological_raw_files[!duplicated(sample_group)],
            na.rm = TRUE) > 0
      ) {
        sum(n_raw_detected_samples, na.rm = TRUE) /
          sum(n_biological_raw_files[!duplicated(sample_group)],
              na.rm = TRUE)
      } else NA_real_,
      raw_detection_status = if (
        !all(raw_detection_status == "AVAILABLE")
      ) "MISSING_OR_INVALID_XCMS_GROUP_COUNT" else if (
        !all(all_biological_samples_accounted_for)
      ) "UNASSIGNED_BIOLOGICAL_SAMPLES" else "AVAILABLE",
      raw_detection_source =
        "XCMS featureDefinitions sample-group counts; pre-gap-filling",
      raw_detection_unit = if (all(one_raw_file_per_sample_code)) {
        "biological sample code (one raw file per code)"
      } else {
        "raw file/injection; repeated sample codes may be present"
      }
    ), by = "feature_id"]

    q <- merge(q, raw_summary, by = "feature_id",
               all.x = TRUE, sort = FALSE)
  } else {
    q[, `:=`(
      n_biological_grouped_raw_files = NA_integer_,
      n_unique_biological_sample_codes = NA_integer_,
      n_biological_detected = NA_integer_,
      biological_detection_fraction = NA_real_,
      raw_detection_status = "RAW_GROUP_COUNTS_UNAVAILABLE",
      raw_detection_source = NA_character_,
      raw_detection_unit = NA_character_
    )]
  }

  q[]
}

summarize_detection_qc <- function(qc, batch_id) {
  qc <- data.table::as.data.table(qc)
  if (is.null(qc) || !nrow(qc)) {
    return(data.table::data.table(
      batch_id = as.character(batch_id),
      n_features = 0L,
      n_raw_detection_available = 0L,
      n_raw_detection_unavailable = 0L,
      median_raw_detection_fraction = NA_real_,
      n_features_raw_detection_ge_80pct = 0L,
      n_features_raw_detection_100pct = 0L,
      median_gapfilled_nonzero_fraction = NA_real_,
      n_features_gapfilled_nonzero_100pct = 0L,
      n_features_raw_vs_gapfilled_discordant = 0L
    ))
  }
  data.table::data.table(
    batch_id = as.character(batch_id),
    n_features = nrow(qc),
    n_raw_detection_available = sum(qc$raw_detection_status == "AVAILABLE",
                                    na.rm = TRUE),
    n_raw_detection_unavailable = sum(qc$raw_detection_status != "AVAILABLE",
                                      na.rm = TRUE),
    median_raw_detection_fraction = if (
      any(is.finite(qc$biological_detection_fraction))
    ) stats::median(qc$biological_detection_fraction, na.rm = TRUE) else NA_real_,
    n_features_raw_detection_ge_80pct = sum(
      qc$biological_detection_fraction >= 0.80, na.rm = TRUE
    ),
    n_features_raw_detection_100pct = sum(
      qc$biological_detection_fraction >= 1, na.rm = TRUE
    ),
    median_gapfilled_nonzero_fraction = if (
      any(is.finite(qc$biological_nonzero_fraction_gapfilled))
    ) stats::median(qc$biological_nonzero_fraction_gapfilled,
                    na.rm = TRUE) else NA_real_,
    n_features_gapfilled_nonzero_100pct = sum(
      qc$biological_nonzero_fraction_gapfilled >= 1, na.rm = TRUE
    ),
    n_features_raw_vs_gapfilled_discordant = sum(
      abs(qc$biological_detection_fraction -
            qc$biological_nonzero_fraction_gapfilled) > 1e-8,
      na.rm = TRUE
    )
  )
}

# Regression test: pre-gap-filling XCMS sample-group counts must remain
# distinct from post-gap-filling non-zero matrix values.
.test_meta_detection <- data.table::data.table(
  sample_id = c("T1", "T2", "T3"),
  sample_code = c("T1", "T2", "T3"),
  sample_type = rep("Biological", 3L),
  group = rep("WT", 3L),
  age_months = c(7, 7, 22)
)
.test_fd_detection <- data.table::data.table(
  feature_id = "FT_TEST",
  WT_7m = 1L,
  WT_22m = 1L
)
.test_mat_detection <- matrix(
  c(100, 200, 300), nrow = 3L, ncol = 1L,
  dimnames = list(.test_meta_detection$sample_id, "FT_TEST")
)
.test_qc_detection <- calculate_feature_qc(
  .test_mat_detection, .test_meta_detection, .test_fd_detection
)
stopifnot(
  .test_qc_detection$n_biological_detected == 2L,
  abs(.test_qc_detection$biological_detection_fraction - 2 / 3) < 1e-8,
  .test_qc_detection$n_biological_nonzero_gapfilled == 3L,
  .test_qc_detection$biological_nonzero_fraction_gapfilled == 1,
  .test_qc_detection$raw_detection_status == "AVAILABLE"
)
rm(.test_meta_detection, .test_fd_detection,
   .test_mat_detection, .test_qc_detection)
invisible(gc(verbose = FALSE))

plot_batch_qc <- function(meta, header_batch, feature_qc, batch_dir, batch_id) {
  if ("total_ms1_tic" %in% names(header_batch) &&
      any(is.finite(header_batch$total_ms1_tic))) {
    p1 <- ggplot(
      header_batch,
      aes(x = reorder(file_name, total_ms1_tic), y = total_ms1_tic,
          fill = sample_type)
    ) +
      geom_col() +
      coord_flip() +
      labs(
        title = paste0(batch_id, " | MS1 total ion current"),
        x = NULL, y = "Summed MS1 TIC"
      ) +
      theme_bw(base_size = 10)

    ggsave(
      file.path(batch_dir, "QC_MS1_TIC_by_file.pdf"),
      p1, width = 9, height = max(5, 0.22 * nrow(header_batch))
    )
  }

  if (any(is.finite(feature_qc$qc_RSD_percent_gapfilled_matrix))) {
    p2 <- ggplot(
      feature_qc[is.finite(qc_RSD_percent_gapfilled_matrix)],
      aes(x = qc_RSD_percent_gapfilled_matrix)
    ) +
      geom_histogram(bins = 35) +
      geom_vline(xintercept = QC_RSD_MAX_PERCENT, linetype = 2) +
      labs(
        title = paste0(batch_id, " | QC feature RSD"),
        x = "QC RSD (%)", y = "Number of features"
      ) +
      theme_bw(base_size = 10)
    ggsave(file.path(batch_dir, "QC_feature_RSD_distribution.pdf"),
           p2, width = 7, height = 5)
  }
}

run_xcms_batch <- function(meta, batch_id, batch_dir) {
  dir.create(batch_dir, recursive = TRUE, showWarnings = FALSE)

  matrix_csv <- file.path(
    batch_dir, "FEATURE_INTENSITY_MATRIX_SAMPLES_BY_FEATURES.csv"
  )
  matrix_rds <- file.path(
    batch_dir, "FEATURE_INTENSITY_MATRIX_SAMPLE_BY_FEATURE.rds"
  )
  definitions_csv <- file.path(batch_dir, "FEATURE_DEFINITIONS.csv")
  qc_csv <- file.path(batch_dir, "FEATURE_QC_ANNOTATIONS.csv")
  sample_metadata_csv <- file.path(batch_dir, "SAMPLE_METADATA_USED.csv")

  # Reuse a fully completed batch on script restart.
  if (all(file.exists(c(matrix_csv, matrix_rds, definitions_csv, qc_csv,
                        sample_metadata_csv)))) {
    mat0 <- tryCatch(readRDS(matrix_rds), error = function(e) NULL)
    fd0 <- read_dt_safe(definitions_csv)
    fq0 <- read_dt_safe(qc_csv)
    if (!is.null(mat0) && !is.null(fd0) && nrow(fd0) &&
        !is.null(fq0)) {
      log_msg("Reusing completed XCMS feature matrix: ", batch_id,
              " | features=", ncol(mat0), " | samples=", nrow(mat0))
      return(list(
        batch_id = batch_id,
        meta = meta,
        feature_definitions = fd0,
        intensity_matrix = mat0,
        feature_qc = fq0,
        n_peaks = NA_real_,
        n_features = nrow(fd0),
        xcms_object = NULL
      ))
    }
  }

  checkpoint_file <- file.path(
    OUT_DIR, "12_CHECKPOINTS",
    paste0(safe_filename(batch_id), "_XCMS_CHECKPOINT.rds")
  )
  checkpoint_state <- paste0(checkpoint_file, ".state.txt")
  dir.create(dirname(checkpoint_file), recursive = TRUE, showWarnings = FALSE)

  xdata <- NULL
  stage <- "NONE"

  if (SAVE_PROCESSING_CHECKPOINTS &&
      file.exists(checkpoint_file) && file.exists(checkpoint_state)) {
    stage_try <- tryCatch(
      trimws(readLines(checkpoint_state, warn = FALSE)[1L]),
      error = function(e) "NONE"
    )
    x_try <- tryCatch(readRDS(checkpoint_file), error = function(e) NULL)
    if (!is.null(x_try) && nzchar(stage_try)) {
      xdata <- x_try
      stage <- stage_try
      log_msg("Resuming XCMS checkpoint: ", batch_id, " | stage=", stage)
    } else {
      log_msg("Invalid checkpoint; raw import will be restarted: ", batch_id)
    }
  }

  save_checkpoint <- function(object, stage_label) {
    if (!SAVE_PROCESSING_CHECKPOINTS) return(invisible(NULL))
    checkpoint_tmp <- paste0(checkpoint_file, ".tmp")
    state_tmp <- paste0(checkpoint_state, ".tmp")
    saveRDS(object, checkpoint_tmp)
    if (file.exists(checkpoint_file)) unlink(checkpoint_file)
    if (!file.rename(checkpoint_tmp, checkpoint_file)) {
      stop("Could not atomically replace checkpoint: ", checkpoint_file)
    }
    writeLines(stage_label, state_tmp, useBytes = TRUE)
    if (file.exists(checkpoint_state)) unlink(checkpoint_state)
    if (!file.rename(state_tmp, checkpoint_state)) {
      stop("Could not atomically replace checkpoint state: ", checkpoint_state)
    }
    log_msg("Saved XCMS checkpoint: ", batch_id, " | stage=", stage_label)
    invisible(NULL)
  }

  if (stage == "NONE") {
    files <- as.character(meta$file_path)
    if (length(files) < 3L) {
      log_msg("Skipping batch with fewer than 3 raw files: ", batch_id)
      return(NULL)
    }

    log_msg("XCMS import started: ", batch_id, " | n_files=", length(files))
    log_msg("MSnbase readMSData started: ", batch_id)
    raw <- tryCatch(
      MSnbase::readMSData(files = files, mode = "onDisk"),
      error = function(e) {
        log_msg("MSnbase readMSData failed for ", batch_id,
                " | ", conditionMessage(e))
        NULL
      }
    )
    if (is.null(raw)) return(NULL)
    log_msg("MSnbase import completed: ", batch_id)

    peak_param <- xcms::CentWaveParam(
      ppm = MASS_PPM,
      peakwidth = PEAKWIDTH_SECONDS,
      snthresh = SNR_THRESHOLD,
      prefilter = PREFILTER,
      mzCenterFun = "wMean",
      integrate = 1,
      mzdiff = MZDIFF,
      noise = NOISE_THRESHOLD,
      fitgauss = FALSE,
      verboseColumns = TRUE
    )

    log_msg("findChromPeaks started: ", batch_id)
    xdata <- tryCatch(
      xcms::findChromPeaks(
        raw,
        param = peak_param,
BPPARAM = BiocParallel::SerialParam()
      ),
      error = function(e) {
        log_msg("findChromPeaks failed for ", batch_id,
                " | ", conditionMessage(e))
        NULL
      }
    )
    if (is.null(xdata)) return(NULL)

    peak_n <- tryCatch(
      nrow(xcms::chromPeaks(xdata)),
      error = function(e) 0L
    )
    log_msg("findChromPeaks completed: ", batch_id,
            " | chromatographic peaks=", peak_n)

    if (is.na(peak_n) || peak_n == 0L) {
      log_msg("No chromatographic peaks detected: ", batch_id)
      return(NULL)
    }

    stage <- "PEAK_DETECTED"
    save_checkpoint(xdata, stage)
    # The on-disk XCMS object retains the raw-file references it needs.
    # Drop the extra local binding to reduce peak memory.
    rm(raw)
    invisible(gc(verbose = FALSE))
  }

  peak_n <- tryCatch(
    nrow(xcms::chromPeaks(xdata)),
    error = function(e) 0L
  )
  if (is.na(peak_n) || peak_n == 0L) {
    log_msg("Checkpoint contains no chromatographic peaks: ", batch_id)
    return(NULL)
  }

  # IMPORTANT: for the XCMSnExp object produced by readMSData/findChromPeaks
  # in xcms 4.10.1, adjustRtime(XCMSnExp, ObiwarpParam) does not accept
  # BPPARAM. Passing BPPARAM caused the v1.1 'unused argument' failure.
  if (stage == "PEAK_DETECTED") {
    if (RT_ALIGNMENT && nrow(meta) >= 4L) {
      log_msg("Retention-time alignment started: ", batch_id)
      x_aligned <- tryCatch(
        xcms::adjustRtime(
          xdata,
          param = xcms::ObiwarpParam()
        ),
        error = function(e) {
          log_msg("RT alignment failed; continuing with unaligned RTs for ",
                  batch_id, " | ", conditionMessage(e))
          NULL
        }
      )
      if (!is.null(x_aligned)) {
        xdata <- x_aligned
        stage <- "RT_ALIGNED"
      } else {
        stage <- "RT_ALIGNMENT_FAILED_UNALIGNED"
      }
    } else {
      stage <- "RT_ALIGNMENT_SKIPPED"
      log_msg("RT alignment skipped by configuration/sample count: ", batch_id)
    }
    save_checkpoint(xdata, stage)
    invisible(gc(verbose = FALSE))
  }

  if (stage %in% c(
    "PEAK_DETECTED",
    "RT_ALIGNED",
    "RT_ALIGNMENT_FAILED_UNALIGNED",
    "RT_ALIGNMENT_SKIPPED"
  )) {
    sample_groups <- build_sample_groups_for_xcms(meta)
    group_sizes <- table(sample_groups)
    log_msg("Peak grouping started: ", batch_id,
            " | groups=", paste(names(group_sizes), as.integer(group_sizes),
                                sep = ":", collapse = ";"))
    min_fraction <- if (length(group_sizes) >= 2L) {
      MIN_FRACTION_WITHIN_GROUP
    } else {
      0.20
    }

    # IMPORTANT: groupChromPeaks(XCMSnExp, PeakDensityParam) does not accept
    # BPPARAM in this xcms API. The argument was the second v1.1 failure.
    x_grouped <- tryCatch(
      xcms::groupChromPeaks(
        xdata,
        param = xcms::PeakDensityParam(
          sampleGroups = sample_groups,
          bw = PEAK_GROUP_BW_SECONDS,
          minFraction = min_fraction,
          binSize = PEAK_GROUP_BIN_SIZE
        )
      ),
      error = function(e) {
        log_msg("groupChromPeaks failed for ", batch_id, " | ",
                conditionMessage(e))
        NULL
      }
    )
    if (is.null(x_grouped)) return(NULL)

    xdata <- x_grouped
    stage <- "GROUPED"
    save_checkpoint(xdata, stage)
    invisible(gc(verbose = FALSE))
  }

  if (stage == "GROUPED") {
    log_msg("Gap filling started: ", batch_id)
    x_filled <- tryCatch(
      xcms::fillChromPeaks(
        xdata,
        param = xcms::ChromPeakAreaParam()
      ),
      error = function(e) {
        log_msg("fillChromPeaks failed for ", batch_id,
                "; grouped peak values will be retained where available. | ",
                conditionMessage(e))
        NULL
      }
    )
    if (!is.null(x_filled)) {
      xdata <- x_filled
      stage <- "GAP_FILLED"
    } else {
      stage <- "GAP_FILL_FAILED_KEEP_GROUPED"
    }
    save_checkpoint(xdata, stage)
    invisible(gc(verbose = FALSE))
  }

  log_msg("Feature matrix extraction started: ", batch_id)
  extracted <- tryCatch(
    extract_feature_matrix(xdata, meta),
    error = function(e) {
      log_msg("Feature matrix extraction failed for ", batch_id,
              " | ", conditionMessage(e))
      NULL
    }
  )
  if (is.null(extracted)) return(NULL)

  fd <- extracted$feature_definitions
  mat <- extracted$intensity_matrix
  fq <- calculate_feature_qc(mat, meta, fd)

  write_dt(fd, definitions_csv)
  write_dt(fq, qc_csv)

  mat_export <- as.data.table(as.data.frame(mat, check.names = FALSE))
  mat_export[, sample_id := rownames(mat)]
  data.table::setcolorder(
    mat_export,
    c("sample_id", setdiff(names(mat_export), "sample_id"))
  )
  write_dt(mat_export, matrix_csv)
  saveRDS(mat, matrix_rds)
  write_dt(meta, file.path(batch_dir, "SAMPLE_METADATA_USED.csv"))

  if (SAVE_XCMS_OBJECTS) {
    saveRDS(
      xdata,
      file.path(
        OUT_DIR, "03_RAW_XCMS_OBJECTS",
        paste0(safe_filename(batch_id), "_XCMS_OBJECT.rds")
      )
    )
  }

  plot_batch_qc(meta, meta, fq, batch_dir, batch_id)

  log_msg(
    "XCMS batch completed: ", batch_id,
    " | chromatographic peaks=", peak_n,
    " | grouped features=", nrow(fd),
    " | samples=", nrow(meta)
  )

  # Remove the resumable checkpoint only after all feature outputs are safely
  # written. The final XCMS object, when requested, is retained separately.
  if (SAVE_PROCESSING_CHECKPOINTS) {
    unlink(c(checkpoint_file, checkpoint_state))
  }

  list(
    batch_id = batch_id,
    meta = meta,
    feature_definitions = fd,
    intensity_matrix = mat,
    feature_qc = fq,
    n_peaks = peak_n,
    n_features = nrow(fd),
    # Never return the full XCMS object to the outer loop; keep memory bounded.
    xcms_object = NULL
  )
}

# ============================ 10. TARGET MATCHING ================================

match_target_ions_to_features <- function(
    target_ions, fd, feature_qc, batch_mode, batch_id,
    dataset_id, experiment_id, polarity_verified
) {
  if (!nrow(fd) || !nrow(target_ions)) return(data.table())

  mz_col <- first_existing_col(fd, c("mzmed", "mz", "mz_center"))
  rt_col <- first_existing_col(fd, c("rtmed", "rt", "rt_center"))
  if (is.na(mz_col)) {
    log_msg("Feature table has no m/z column; target matching skipped: ", batch_id)
    return(data.table())
  }

  mode_filter <- if (batch_mode %in% c("positive", "negative")) {
    target_ions[ion_mode == batch_mode]
  } else {
    target_ions
  }
  if (!nrow(mode_filter)) return(data.table())

  feat <- copy(fd)
  if (!"feature_id" %in% names(feat)) {
    feat[, feature_id := as.character(seq_len(.N))]
  }
  feat[, observed_mz := safe_num(get(mz_col))]
  feat[, observed_rt_seconds := if (!is.na(rt_col)) safe_num(get(rt_col)) else NA_real_]

  out <- list()
  oi <- 0L

  for (i in seq_len(nrow(mode_filter))) {
    t <- mode_filter[i]
    ppm <- 1e6 * (feat$observed_mz - t$target_mz) / t$target_mz
    idx <- which(is.finite(ppm) & abs(ppm) <= max(MASS_TOLERANCES_PPM))

    if (!length(idx)) next

    h <- feat[idx, .(
      feature_id,
      observed_mz,
      observed_rt_seconds
    )]
    h[, `:=`(
      dataset_id = dataset_id,
      experiment_id = experiment_id,
      batch_id = batch_id,
      compound = t$compound,
      formula = t$formula,
      pathway = t$pathway,
      role = t$role,
      tracer = t$tracer,
      isotopologue = t$isotopologue,
      label_type = t$label_type,
      label_count = t$label_count,
      label_evidence = t$label_evidence,
      mass_shift_da = t$mass_shift_da,
      ion_mode = t$ion_mode,
      adduct = t$adduct,
      charge = t$charge,
      target_mz = t$target_mz,
      ppm_error = 1e6 * (observed_mz - t$target_mz) / t$target_mz,
      polarity_verified = polarity_verified,
      identity_evidence = "MS1 exact-mass compatibility only; RT standard/MS2 not confirmed"
    )]
    oi <- oi + 1L
    out[[oi]] <- h
  }

  if (!length(out)) return(data.table())

  hits <- rbindlist(out, fill = TRUE)
  hits[, mass_match_5ppm := abs(ppm_error) <= 5]
  hits[, mass_match_10ppm := abs(ppm_error) <= 10]
  hits[, mass_match_20ppm := abs(ppm_error) <= 20]

  if (nrow(feature_qc)) {
    qc_cols <- intersect(
      c(
        "feature_id",
        "n_biological_samples",
        "n_biological_detected",
        "biological_detection_fraction",
        "raw_detection_status",
        "raw_detection_source",
        "raw_detection_unit",
        "n_biological_nonzero_gapfilled",
        "biological_nonzero_fraction_gapfilled",
        "biological_median_intensity_gapfilled",
        "n_blank_samples",
        "n_blank_nonzero_gapfilled",
        "blank_nonzero_fraction_gapfilled",
        "blank_filter_pass_gapfilled_annotation",
        "n_QC_samples",
        "n_QC_nonzero_gapfilled",
        "qc_RSD_n_positive_gapfilled",
        "qc_RSD_percent_gapfilled_matrix",
        "qc_RSD_pass_gapfilled_annotation",
        "qc_RSD_basis"
      ),
      names(feature_qc)
    )
    hits <- merge(
      hits, feature_qc[, ..qc_cols],
      by = "feature_id", all.x = TRUE, sort = FALSE
    )
  }

  # Co-elution is a supporting screen only. A true isotopologue pair should
  # usually share RT, but co-elution alone does not establish molecular identity.
  hits[, coelution_with_M0_within_10sec := NA]
  if (any(hits$isotopologue != "M+0")) {
    key_cols <- c("compound", "tracer", "ion_mode", "adduct")
    for (i in which(hits$isotopologue != "M+0")) {
      m0 <- hits[
        compound == hits$compound[i] &
          tracer == "None/steady-state" &
          ion_mode == hits$ion_mode[i] &
          adduct == hits$adduct[i] &
          isotopologue == "M+0"
      ]
      if (!nrow(m0)) {
        m0 <- hits[
          compound == hits$compound[i] &
            tracer == hits$tracer[i] &
            ion_mode == hits$ion_mode[i] &
            adduct == hits$adduct[i] &
            isotopologue == "M+0"
        ]
      }
      if (nrow(m0) && is.finite(hits$observed_rt_seconds[i])) {
        hits$coelution_with_M0_within_10sec[i] <-
          any(abs(m0$observed_rt_seconds - hits$observed_rt_seconds[i]) <= 10,
              na.rm = TRUE)
      } else {
        hits$coelution_with_M0_within_10sec[i] <- FALSE
      }
    }
  }

  hits[]
}

make_candidate_abundance_long <- function(hits, mat, meta) {
  if (!nrow(hits)) return(data.table())

  out <- vector("list", nrow(hits))
  for (i in seq_len(nrow(hits))) {
    fid <- as.character(hits$feature_id[i])
    if (!fid %in% colnames(mat)) next

    out[[i]] <- data.table(
      candidate_row_id = i,
      dataset_id = hits$dataset_id[i],
      experiment_id = hits$experiment_id[i],
      batch_id = hits$batch_id[i],
      feature_id = fid,
      compound = hits$compound[i],
      tracer = hits$tracer[i],
      isotopologue = hits$isotopologue[i],
      label_evidence = hits$label_evidence[i],
      ion_mode = hits$ion_mode[i],
      adduct = hits$adduct[i],
      target_mz = hits$target_mz[i],
      ppm_error = hits$ppm_error[i],
      sample_id = rownames(mat),
      intensity = as.numeric(mat[, fid])
    )
  }

  ans <- rbindlist(out, fill = TRUE)
  if (!nrow(ans)) return(ans)
  meta_join <- copy(meta)
  duplicated_cols <- setdiff(intersect(names(ans), names(meta_join)), "sample_id")
  if (length(duplicated_cols)) meta_join[, (duplicated_cols) := NULL]
  merge(ans, meta_join, by = "sample_id", all.x = TRUE, sort = FALSE)
}

run_candidate_group_statistics <- function(
    abundance_long, experiment_id, group_col = "group",
    allow_test = TRUE, stratify_timepoint = FALSE,
    stratify_col = NULL
) {
  if (is.null(abundance_long) || !nrow(abundance_long) ||
      !allow_test || !group_col %in% names(abundance_long)) {
    return(data.table())
  }

  d <- copy(abundance_long)
  if ("sample_type" %in% names(d)) d <- d[sample_type == "Biological"]
  d <- d[!is_blank_text(get(group_col))]
  if (!nrow(d)) return(data.table())

  if (stratify_timepoint) {
    if (!"timepoint_h" %in% names(d) || all(is_blank_text(d$timepoint_h))) {
      log_msg("Group tests withheld for ", experiment_id,
              ": NAM-tracing timepoint_h is missing.")
      return(data.table())
    }
    d[, stratum_value := as.character(timepoint_h)]
    stratum_name <- "timepoint_h"
  } else if (!is.null(stratify_col)) {
    if (!stratify_col %in% names(d) || all(is_blank_text(d[[stratify_col]]))) {
      log_msg("Group tests withheld for ", experiment_id,
              ": required stratification field ", stratify_col, " is missing.")
      return(data.table())
    }
    d[, stratum_value := as.character(get(stratify_col))]
    stratum_name <- stratify_col
  } else {
    d[, stratum_value := "ALL"]
    stratum_name <- "unstratified"
  }

  d <- d[!is_blank_text(stratum_value)]
  strata <- unique(d$stratum_value)
  result <- list()
  ri <- 0L

  for (st in strata) {
    ds <- d[stratum_value == st]
    groups <- sort(unique(as.character(ds[[group_col]])))

    if (all(c("Aged", "Young") %in% groups)) {
      groups <- c("Young", "Aged", setdiff(groups, c("Young", "Aged")))
    } else if (all(c("WT", "TgF344_AD") %in% groups)) {
      groups <- c("WT", "TgF344_AD", setdiff(groups, c("WT", "TgF344_AD")))
    }

    # For AD-model data, do not run uncontrolled all-pairs tests across age
    # and genotype categories. The caller must stratify by age_months.
    if (identical(experiment_id, "MSV000097345_AD_MODEL") &&
        is.null(stratify_col) && !stratify_timepoint && length(groups) > 2L) {
      log_msg("AD-model all-pairs tests withheld: >2 groups without a ",
              "pre-specified age stratum.")
      next
    }

    if (length(groups) < 2L) next
    pairs <- utils::combn(groups, 2, simplify = FALSE)

    for (pair in pairs) {
      g1 <- pair[1L]
      g2 <- pair[2L]
      sub <- ds[get(group_col) %in% c(g1, g2)]

      candidate_keys <- unique(sub[, .(
        candidate_row_id, feature_id, compound, tracer, isotopologue,
        label_evidence, ion_mode, adduct, target_mz, ppm_error
      )])

      for (k in seq_len(nrow(candidate_keys))) {
        key <- candidate_keys[k]
        ss <- sub[candidate_row_id == key$candidate_row_id]
        x1 <- safe_num(ss[get(group_col) == g1, intensity])
        x2 <- safe_num(ss[get(group_col) == g2, intensity])
        x1 <- x1[is.finite(x1) & x1 > 0]
        x2 <- x2[is.finite(x2) & x2 > 0]

        if (length(x1) < MIN_GROUP_N_FOR_TEST ||
            length(x2) < MIN_GROUP_N_FOR_TEST) next

        p_t <- tryCatch(
          stats::t.test(log2(x2 + 1), log2(x1 + 1))$p.value,
          error = function(e) NA_real_
        )
        p_w <- tryCatch(
          stats::wilcox.test(x2, x1, exact = FALSE)$p.value,
          error = function(e) NA_real_
        )

        ri <- ri + 1L
        result[[ri]] <- data.table(
          experiment_id = experiment_id,
          stratum_field = stratum_name,
          stratum_value = st,
          feature_id = key$feature_id,
          compound = key$compound,
          tracer = key$tracer,
          isotopologue = key$isotopologue,
          label_evidence = key$label_evidence,
          ion_mode = key$ion_mode,
          adduct = key$adduct,
          target_mz = key$target_mz,
          ppm_error = key$ppm_error,
          group_1 = g1,
          group_2 = g2,
          n_group_1 = length(x1),
          n_group_2 = length(x2),
          median_group_1 = median(x1),
          median_group_2 = median(x2),
          log2FC_group2_vs_group1 = log2((median(x2) + 1) / (median(x1) + 1)),
          P_welch_log2 = p_t,
          P_wilcoxon = p_w
        )
      }
    }
  }

  if (!length(result)) return(data.table())
  ans <- rbindlist(result, fill = TRUE)
  ans[, FDR_BH_welch := p.adjust(P_welch_log2, method = "BH"), by = .(experiment_id, stratum_value)]
  ans[, FDR_BH_wilcoxon := p.adjust(P_wilcoxon, method = "BH"), by = .(experiment_id, stratum_value)]
  ans[]
}

# =============================== 11. MAIN RUN ===================================

log_msg("STAGE 1.3.2.2.1 v1.2.6 MEMORY-SAFE ANALYSIS-FIRST STARTED")
log_msg("Project root: ", PROJECT_ROOT)
log_msg("DATA root: ", DATA_ROOT)
log_msg("Output: ", OUT_DIR)
log_msg("XCMS parameters: ppm=", MASS_PPM,
        "; peakwidth=", paste(PEAKWIDTH_SECONDS, collapse = "-"),
        "; SNR=", SNR_THRESHOLD,
        "; prefilter=", paste(PREFILTER, collapse = ","))
log_msg("No prior DATA614 differential/clinical/network model will be refitted.")
log_msg("No isotope flux model will be fitted.")

if (!dir.exists(DATA_ROOT)) {
  stop("DATA_ROOT not found: ", DATA_ROOT)
}
if (RUN_XCMS_PROCESSING && length(BATCH_IDS_TO_PROCESS) != 1L) {
  stop(
    "Safety stop: XCMS recovery requires exactly ONE selected batch_id. ",
    "Default analysis-only mode is recommended first."
  )
}

raw_inventory_list <- list()
sample_manifest_list <- list()
header_audit_list <- list()
processed_batches <- list()
candidate_list <- list()
abundance_list <- list()
grouped_detection_list <- list()
detection_qc_summary_list <- list()
statistics_list <- list()
status_list <- list()

# ------------------------- 11A. Discover source files ---------------------------

if (PROCESS_MSV000087933) {
  raw_aging <- discover_raw_files(AGING_ROOT, "MSV000087933")
  raw_inventory_list[[length(raw_inventory_list) + 1L]] <- raw_aging

  aging_manifest <- build_aging_manifest(raw_aging)
  aging_template_path <- file.path(
    OUT_DIR, "02_SAMPLE_METADATA",
    "MSV000087933_SAMPLE_METADATA_TEMPLATE.csv"
  )
  aging_manifest <- merge_existing_sample_sheet(
    aging_manifest, aging_template_path,
    editable_cols = c("group", "age_months", "timepoint_h", "sex",
                      "tissue", "metadata_source")
  )
  sample_manifest_list[["MSV000087933"]] <- aging_manifest

  status_list[[length(status_list) + 1L]] <- data.table(
    dataset_id = "MSV000087933",
    n_complete_raw = sum(raw_aging$is_complete_raw & raw_aging$file_status == "COMPLETE_CANDIDATE"),
    n_partial_raw = sum(raw_aging$is_partial_download),
    status = if (nrow(aging_manifest)) "RAW_FILES_DISCOVERED" else "NO_COMPLETE_RAW_FILES"
  )
}

if (PROCESS_MSV000097345) {
  raw_ad <- discover_raw_files(ADMODEL_ROOT, "MSV000097345")
  raw_inventory_list[[length(raw_inventory_list) + 1L]] <- raw_ad

  ad_manifest <- build_admodel_manifest(raw_ad)

  # Export all source workbook sheets first, then parse the complete row-level
  # Raw name / ID / ECH mapping. The source workbook identifies CxF as
  # CORTEX_FRONTAL and HIP as HIPPOCAMPE.
  workbook_audit <- audit_method_workbooks(
    ADMODEL_ROOT,
    file.path(OUT_DIR, "02_SAMPLE_METADATA")
  )
  write_dt(
    workbook_audit,
    file.path(OUT_DIR, "00_INPUT_AUDIT",
              "MSV000097345_METHOD_WORKBOOK_SHEET_AUDIT.csv")
  )

  # If the source workbook is no longer in the data root, reuse the already
  # exported sheet CSVs from v1.1 (the same source workbook exports).
  current_meta_dir <- file.path(OUT_DIR, "02_SAMPLE_METADATA")
  previous_exports <- list.files(
    file.path(PREVIOUS_V1_DIR, "02_SAMPLE_METADATA"),
    pattern = "^depot-database_.*\\.csv$",
    full.names = TRUE
  )
  if (length(previous_exports)) {
    n_reused <- 0L
    for (pf in previous_exports) {
      dest <- file.path(current_meta_dir, basename(pf))
      if (!file.exists(dest)) {
        file.copy(pf, dest, overwrite = FALSE)
        n_reused <- n_reused + 1L
      }
    }
    if (n_reused) {
      log_msg("Reused ", n_reused,
              " missing exported method workbook sheets from v1.1.")
    }
  }

  workbook_map <- read_admodel_method_workbook_map(
    file.path(OUT_DIR, "02_SAMPLE_METADATA")
  )
  if (!is.null(workbook_map$map) && nrow(workbook_map$map)) {
    ad_manifest <- apply_admodel_method_workbook_map(
      ad_manifest,
      workbook_map,
      file.path(OUT_DIR, "02_SAMPLE_METADATA")
    )
  } else if (RUN_XCMS_PROCESSING) {
    stop("No usable method-workbook map; XCMS recovery is not permitted.")
  } else {
    log_msg(
      "Analysis-only mode: method-workbook map unavailable. ",
      "Will rely only on sample metadata already saved with completed feature matrices."
    )
  }

  ad_template_path <- file.path(
    OUT_DIR, "02_SAMPLE_METADATA",
    "MSV000097345_SAMPLE_METADATA_TEMPLATE.csv"
  )
  ad_manifest <- merge_existing_sample_sheet(
    ad_manifest, ad_template_path,
    editable_cols = c("group", "genotype", "age_months", "sex",
                      "timepoint", "sample_matrix_code")
  )

  # Normalize the analysis group after preserving any previously curated
  # nonblank values. The default group for this study is genotype.
  ad_manifest[, genotype := fifelse(
    grepl("^Tg", as.character(genotype), ignore.case = TRUE),
    "TgF344_AD",
    fifelse(grepl("^(WT|wild)", as.character(genotype), ignore.case = TRUE),
            "WT", as.character(genotype))
  )]
  ad_manifest[, group := fifelse(
    grepl("^Tg", as.character(group), ignore.case = TRUE),
    "TgF344_AD",
    fifelse(grepl("^(WT|wild)", as.character(group), ignore.case = TRUE),
            "WT", as.character(group))
  )]
  ad_manifest[
    is_blank_text(group) & !is_blank_text(genotype),
    group := genotype
  ]
  ad_manifest[, sex := fifelse(
    tolower(trimws(as.character(sex))) %in% c("m", "male"), "Male",
    fifelse(tolower(trimws(as.character(sex))) %in% c("f", "female"),
            "Female", as.character(sex))
  )]
  ad_manifest[, group_verified := (
    !is_blank_text(genotype) &
      genotype %in% c("WT", "TgF344_AD") &
      group %in% c("WT", "TgF344_AD") &
      is.finite(safe_num(age_months)) &
      !is_blank_text(sex)
  )]
  ad_manifest[sample_type != "Biological", group_verified := NA]

  # Hard stop if any biological file still lacks workbook-backed genotype,
  # age or sex. Do not run peak grouping with "Biological_unassigned" samples.
  ad_bio_check <- ad_manifest[sample_type == "Biological"]
  ad_missing <- ad_bio_check[
    is_blank_text(genotype) | !is.finite(safe_num(age_months)) |
      is_blank_text(sex) | !group_verified
  ]
  write_dt(
    ad_bio_check,
    file.path(OUT_DIR, "02_SAMPLE_METADATA",
              "MSV000097345_SAMPLE_METADATA_VERIFIED.csv")
  )
  write_dt(
    ad_missing,
    file.path(OUT_DIR, "02_SAMPLE_METADATA",
              "MSV000097345_METADATA_COMPLETENESS_FAILURES.csv")
  )

  ad_unique_sample_codes <- unique(
    ad_bio_check[, .(
      sample_code, sample_matrix_code, tissue,
      genotype, age_months, sex
    )]
  )
  write_dt(
    ad_unique_sample_codes,
    file.path(OUT_DIR, "02_SAMPLE_METADATA",
              "MSV000097345_UNIQUE_TISSUE_SAMPLE_CODES.csv")
  )

  ad_genotype_age_counts <- ad_unique_sample_codes[, .(
    n_unique_tissue_sample_codes = .N
  ), by = .(
    sample_matrix_code, tissue, age_months, genotype, sex
  )]
  data.table::setorder(
    ad_genotype_age_counts,
    sample_matrix_code, age_months, genotype, sex
  )
  write_dt(
    ad_genotype_age_counts,
    file.path(OUT_DIR, "02_SAMPLE_METADATA",
              "MSV000097345_GENOTYPE_AGE_SEX_COUNTS.csv")
  )

  ad_file_replicate_counts <- ad_bio_check[, .(
    n_raw_file_records = .N,
    chromatographies = paste(sort(unique(chromatography)), collapse = ";"),
    polarities = paste(sort(unique(processing_polarity)), collapse = ";")
  ), by = .(
    sample_code, sample_matrix_code, tissue,
    genotype, age_months, sex
  )]
  write_dt(
    ad_file_replicate_counts,
    file.path(OUT_DIR, "02_SAMPLE_METADATA",
              "MSV000097345_RAW_FILE_REPLICATES_PER_SAMPLE_CODE.csv")
  )

  if (nrow(ad_missing) && RUN_XCMS_PROCESSING) {
    stop(
      "TgF344-AD metadata reconciliation is incomplete: ",
      nrow(ad_missing), " biological raw files remain unmapped. ",
      "Review MSV000097345_METADATA_COMPLETENESS_FAILURES.csv. ",
      "XCMS processing has been stopped to prevent invalid group assignments."
    )
  } else if (nrow(ad_missing) && !RUN_XCMS_PROCESSING) {
    log_msg(
      "Analysis-only mode: ", nrow(ad_missing),
      " current raw-file metadata rows are incomplete. ",
      "Existing completed-batch SAMPLE_METADATA_USED.csv files will be used for candidate summaries; ",
      "no raw XCMS processing or inferential testing will be run."
    )
  }

  sample_manifest_list[["MSV000097345"]] <- ad_manifest

  status_list[[length(status_list) + 1L]] <- data.table(
    dataset_id = "MSV000097345",
    n_complete_raw = sum(raw_ad$is_complete_raw & raw_ad$file_status == "COMPLETE_CANDIDATE"),
    n_partial_raw = sum(raw_ad$is_partial_download),
    n_biological_files_metadata_verified = nrow(ad_bio_check),
    n_unique_sample_codes = data.table::uniqueN(ad_bio_check$sample_code),
    n_QC_files = sum(ad_manifest$sample_type == "QC", na.rm = TRUE),
    status = if (nrow(ad_manifest)) "RAW_FILES_DISCOVERED_METADATA_RECONCILED" else "NO_COMPLETE_RAW_FILES"
  )
}

raw_inventory <- rbindlist(raw_inventory_list, fill = TRUE)
sample_manifest <- rbindlist(sample_manifest_list, fill = TRUE)

# Import the new public AD evidence package separately from raw-MS processing.
# PLOS/CSF publication supplements are never treated as mzML/mzXML inputs.
public_evidence <- load_public_ad_evidence()

# Reconcile manifest-listed raw spectra with the files physically discovered
# under the two raw-data roots. Deferred downloads are not counted as local data.
if (!is.null(public_evidence$file_manifest) &&
    nrow(public_evidence$file_manifest) &&
    all(c("dataset_id", "filename", "file_type", "download_status") %in%
        names(public_evidence$file_manifest))) {
  mf_raw <- copy(public_evidence$file_manifest[
    tolower(as.character(file_type)) %in% c(".mzml", ".mzxml")
  ])
  if ("local_path" %in% names(mf_raw)) {
    mf_raw[, local_path_exists := vapply(
      as.character(local_path),
      function(x) !is.na(x) && nzchar(x) && file.exists(x),
      logical(1)
    )]
  } else {
    mf_raw[, local_path_exists := NA]
  }
  local_keys <- if (nrow(raw_inventory)) {
    unique(raw_inventory[, .(dataset_id, file_name)])
  } else {
    data.table(dataset_id = character(), file_name = character())
  }
  local_key_text <- paste(local_keys$dataset_id, local_keys$file_name, sep = "||")
  mf_raw[, local_discovered_by_scan := paste(dataset_id, filename, sep = "||") %in%
           local_key_text]
  write_dt(
    mf_raw,
    file.path(OUT_DIR, "01_RAW_FILE_AUDIT",
              "RAW_FILE_MANIFEST_LOCAL_RECONCILIATION.csv")
  )
}

write_dt(
  raw_inventory,
  file.path(OUT_DIR, "01_RAW_FILE_AUDIT", "RAW_FILE_INVENTORY.csv")
)
write_dt(
  sample_manifest,
  file.path(OUT_DIR, "02_SAMPLE_METADATA", "ALL_SAMPLE_METADATA_TEMPLATES.csv")
)

# Explicitly list partial files. They are not passed to MSnbase/XCMS.
partial_files <- raw_inventory[is_partial_download == TRUE]
write_dt(
  partial_files,
  file.path(OUT_DIR, "01_RAW_FILE_AUDIT", "INCOMPLETE_PART_FILES_EXCLUDED.csv")
)

log_msg(
  "Raw discovery completed: complete files=",
  sum(raw_inventory$is_complete_raw & raw_inventory$file_status == "COMPLETE_CANDIDATE"),
  "; partial files excluded=", nrow(partial_files)
)

# --------------------------- 11B. Raw scan-header audit --------------------------

complete_raw <- raw_inventory[
  is_complete_raw == TRUE & file_status == "COMPLETE_CANDIDATE"
]

header_audit <- data.table()
current_header_path <- file.path(
  OUT_DIR, "01_RAW_FILE_AUDIT", "RAW_SCAN_HEADER_AUDIT.csv"
)
previous_header_path <- file.path(
  PREVIOUS_V1_DIR, "01_RAW_FILE_AUDIT", "RAW_SCAN_HEADER_AUDIT.csv"
)

if (REUSE_PREVIOUS_RAW_HEADER_AUDIT && nrow(complete_raw)) {
  expected_paths <- unique(as.character(complete_raw$file_path))
  header_candidates <- c(current_header_path, previous_header_path)

  for (hp in header_candidates[file.exists(header_candidates)]) {
    previous_header <- read_dt_safe(hp)
    if (is.null(previous_header) || !nrow(previous_header) ||
        !all(c("file_path", "dataset_id") %in% names(previous_header))) next

    previous_header <- previous_header[
      dataset_id %in% unique(complete_raw$dataset_id)
    ]
    previous_paths <- unique(as.character(previous_header$file_path))
    if (all(expected_paths %in% previous_paths)) {
      header_audit <- previous_header[
        match(expected_paths, previous_header$file_path)
      ]
      header_audit <- header_audit[!is.na(file_path)]
      log_msg("Reused existing raw scan-header audit: ", hp,
              " | files=", nrow(header_audit))
      break
    }
  }
}

if (!nrow(header_audit) && nrow(complete_raw) && RUN_XCMS_PROCESSING) {
  # Raw header reading is only allowed in explicit one-batch recovery mode.
  for (i in seq_len(nrow(complete_raw))) {
    log_msg("Reading raw header ", i, "/", nrow(complete_raw),
            ": ", complete_raw$file_name[i])
    h <- read_raw_header_summary(
      complete_raw$file_path[i],
      complete_raw$dataset_id[i],
      complete_raw$file_name[i]
    )
    header_audit_list[[length(header_audit_list) + 1L]] <- h
  }

  header_audit <- if (length(header_audit_list)) {
    rbindlist(header_audit_list, fill = TRUE)
  } else {
    data.table()
  }
} else if (!nrow(header_audit) && nrow(complete_raw) && !RUN_XCMS_PROCESSING) {
  log_msg(
    "ANALYSIS-ONLY mode: no reusable raw-header audit found; raw files will not be opened. ",
    "Polarity remains based on filename/workbook provenance and is not marked header-verified."
  )
}

write_dt(
  header_audit,
  file.path(OUT_DIR, "01_RAW_FILE_AUDIT", "RAW_SCAN_HEADER_AUDIT.csv")
)

# ---------------------- 11C. Add processing polarity and batch IDs ----------------

if (nrow(sample_manifest) && nrow(header_audit)) {
  sample_manifest <- merge(
    sample_manifest,
    header_audit[, .(dataset_id, file_path, file_name, header_ok,
                     polarity_mode, polarity_raw, n_scans, n_ms1, n_ms2,
                     rt_min_seconds, rt_max_seconds, total_ms1_tic,
                     median_ms1_tic, median_ms1_peaks)],
    by = c("dataset_id", "file_path", "file_name"),
    all.x = TRUE, sort = FALSE
  )
}

if (nrow(sample_manifest)) {
  if (!"polarity_mode" %in% names(sample_manifest)) {
    sample_manifest[, polarity_mode := "unknown"]
  }
  if (!"polarity_from_filename" %in% names(sample_manifest)) {
    sample_manifest[, polarity_from_filename := "unknown"]
  }
  if (!"workbook_polarity" %in% names(sample_manifest)) {
    sample_manifest[, workbook_polarity := NA_character_]
  }

  sample_manifest[, filename_polarity := fifelse(
    polarity_from_filename %in% c("positive_inferred", "negative_inferred"),
    sub("_inferred$", "", polarity_from_filename),
    NA_character_
  )]

  sample_manifest[, processing_polarity := fifelse(
    polarity_mode %in% c("positive", "negative"),
    polarity_mode,
    fifelse(
      !is.na(filename_polarity),
      filename_polarity,
      fifelse(
        workbook_polarity %in% c("positive", "negative"),
        workbook_polarity,
        "unknown"
      )
    )
  )]
  sample_manifest[, processing_polarity_source := fifelse(
    polarity_mode %in% c("positive", "negative"),
    "raw_scan_header",
    fifelse(
      !is.na(filename_polarity),
      "filename_inference",
      fifelse(
        workbook_polarity %in% c("positive", "negative"),
        "exact_raw_name_method_workbook",
        "unknown"
      )
    )
  )]
  sample_manifest[, polarity_verified := polarity_mode %in% c("positive", "negative")]

  sample_manifest[, polarity_source_conflict := (
    (polarity_mode %in% c("positive", "negative") &
       !is.na(filename_polarity) &
       polarity_mode != filename_polarity) |
    (polarity_mode %in% c("positive", "negative") &
       workbook_polarity %in% c("positive", "negative") &
       polarity_mode != workbook_polarity) |
    (!is.na(filename_polarity) &
       workbook_polarity %in% c("positive", "negative") &
       filename_polarity != workbook_polarity)
  )]
  sample_manifest[is.na(polarity_source_conflict),
                  polarity_source_conflict := FALSE]

  # Split raw files by experiment + chromatography + matrix code + ion mode.
  sample_manifest[, chromatography := if ("chromatography" %in% names(sample_manifest)) {
    as.character(chromatography)
  } else {
    "Aging-study-method"
  }]
  sample_manifest[
    dataset_id == "MSV000087933" & is_blank_text(chromatography),
    chromatography := "Aging-study-method"
  ]

  if (!"sample_matrix_code" %in% names(sample_manifest)) {
    sample_manifest[, sample_matrix_code := NA_character_]
  }
  sample_manifest[
    dataset_id == "MSV000087933" | is_blank_text(sample_matrix_code),
    sample_matrix_code := fifelse(
      dataset_id == "MSV000087933", "Brain", "UNSPECIFIED"
    )
  ]

  sample_manifest[, batch_id := paste(
    dataset_id,
    ifelse(is.na(experiment_id), "UNCLASSIFIED", experiment_id),
    ifelse(is.na(chromatography), "UNSPECIFIED", chromatography),
    ifelse(is.na(sample_matrix_code), "UNSPECIFIED", sample_matrix_code),
    processing_polarity,
    sep = "__"
  )]

  ad_polarity_conflicts <- sample_manifest[
    dataset_id == "MSV000097345" & polarity_source_conflict == TRUE
  ]
  write_dt(
    ad_polarity_conflicts,
    file.path(OUT_DIR, "02_SAMPLE_METADATA",
              "MSV000097345_POLARITY_SOURCE_CONFLICTS.csv")
  )

  ad_unknown_polarity <- sample_manifest[
    dataset_id == "MSV000097345" & processing_polarity == "unknown"
  ]
  write_dt(
    ad_unknown_polarity,
    file.path(OUT_DIR, "02_SAMPLE_METADATA",
              "MSV000097345_UNKNOWN_POLARITY_FILES.csv")
  )

  if (nrow(ad_polarity_conflicts)) {
    stop(
      "TgF344-AD raw-header polarity conflicts with exact method-workbook ",
      "polarity for ", nrow(ad_polarity_conflicts),
      " files. Review MSV000097345_POLARITY_SOURCE_CONFLICTS.csv."
    )
  }
  if (nrow(ad_unknown_polarity)) {
    stop(
      "TgF344-AD processing polarity remains unknown for ",
      nrow(ad_unknown_polarity),
      " files. Review MSV000097345_UNKNOWN_POLARITY_FILES.csv."
    )
  }
}

write_dt(
  sample_manifest,
  file.path(OUT_DIR, "02_SAMPLE_METADATA", "ALL_SAMPLE_METADATA_WITH_RAW_HEADER.csv")
)

if (nrow(sample_manifest)) {
  batch_plan <- sample_manifest[, .(
    n_raw_files = .N,
    n_biological = sum(sample_type == "Biological", na.rm = TRUE),
    n_blank = sum(sample_type == "Blank", na.rm = TRUE),
    n_QC = sum(sample_type == "QC", na.rm = TRUE),
    groups = paste(sort(unique(na.omit(group))), collapse = ";"),
    polarity_verified_all = all(polarity_verified %in% TRUE),
    polarity_source = paste(
      sort(unique(processing_polarity_source)),
      collapse = ";"
    )
  ), by = .(dataset_id, experiment_id, chromatography,
            sample_matrix_code, processing_polarity, batch_id)]
  write_dt(
    batch_plan,
    file.path(OUT_DIR, "01_RAW_FILE_AUDIT", "RAW_XCMS_BATCH_PLAN.csv")
  )
}

# ---------------------------- 11D. Process XCMS batches ---------------------------

if (nrow(sample_manifest)) {
  discovered_batch_ids <- unique(sample_manifest$batch_id)

  if (RUN_XCMS_PROCESSING) {
    if (!length(BATCH_IDS_TO_PROCESS)) {
      stop(
        "RUN_XCMS_PROCESSING is TRUE but BATCH_IDS_TO_PROCESS is empty. ",
        "Select exactly one failed batch_id; all-batch processing is disabled."
      )
    }
    if (length(BATCH_IDS_TO_PROCESS) > MAX_BATCHES_PER_RUN) {
      stop(
        "This memory-safe script permits at most ", MAX_BATCHES_PER_RUN,
        " XCMS batch per R session. Select one batch and restart R between batches."
      )
    }
    unknown_batches <- setdiff(BATCH_IDS_TO_PROCESS, discovered_batch_ids)
    if (length(unknown_batches)) {
      stop("Requested batch_id not found in current batch plan: ",
           paste(unknown_batches, collapse = "; "))
    }
    batch_ids <- BATCH_IDS_TO_PROCESS
    log_msg("XCMS recovery mode: selected batch(es) only: ",
            paste(batch_ids, collapse = "; "))
  } else {
    batch_ids <- character()
    log_msg("ANALYSIS-ONLY mode: XCMS raw processing is disabled.")
  }

  for (b in batch_ids) {
    bm <- sample_manifest[batch_id == b]
    if (!nrow(bm)) next

    # For MSV000097345, use the explicitly supplied genotype column as the
    # analysis group only when the user has left group blank.
    if (unique(bm$dataset_id)[1] == "MSV000097345" &&
        "genotype" %in% names(bm) && "group" %in% names(bm)) {
use_genotype <- is_blank_text(bm$group) & !is_blank_text(bm$genotype)
      if (any(use_genotype)) {
        bm$group[use_genotype] <- as.character(bm$genotype[use_genotype])
        sample_manifest[batch_id == b, group := bm$group]
      }
    }

    # Mixed-polarity files are not combined with single-polarity files.
    if (any(bm$polarity_mode == "mixed", na.rm = TRUE)) {
      log_msg("Batch contains polarity-switching/mixed files; skipped to avoid ",
              "mixing positive and negative scans: ", b)
      status_list[[length(status_list) + 1L]] <- data.table(
        dataset_id = bm$dataset_id[1],
        batch_id = b,
        status = "MIXED_POLARITY_REQUIRES_SEPARATE_SCAN_FILTERING"
      )
      next
    }

    batch_dir <- file.path(
      OUT_DIR, "04_FEATURE_TABLES", safe_filename(b)
    )

    res <- run_xcms_batch(bm, b, batch_dir)
    if (is.null(res)) {
      status_list[[length(status_list) + 1L]] <- data.table(
        dataset_id = bm$dataset_id[1],
        batch_id = b,
        status = "XCMS_PROCESSING_FAILED_OR_NO_FEATURES"
      )
      next
    }

    processed_batches[[b]] <- list(
      n_features = as.numeric(res$n_features),
      n_peaks = as.numeric(res$n_peaks)
    )

    grouped_detection_batch <- make_grouped_detection_long(
      res$feature_definitions, bm, b
    )
    grouped_detection_list[[b]] <- grouped_detection_batch
    write_dt(
      grouped_detection_batch,
      file.path(
        ANALYSIS_DIR, safe_filename(b),
        "FEATURE_RAW_DETECTION_BY_STRATUM_v1_2_6.csv"
      )
    )
    detection_qc_summary_list[[b]] <- summarize_detection_qc(
      res$feature_qc, b
    )

    status_list[[length(status_list) + 1L]] <- data.table(
      dataset_id = bm$dataset_id[1],
      batch_id = b,
      n_samples = nrow(bm),
      n_features = res$n_features,
      n_chromatographic_peaks = res$n_peaks,
      status = "XCMS_COMPLETED"
    )

    # ------------------- 11E. NAD and kynurenine target recovery -----------------
    exp_id <- as.character(bm$experiment_id[1])
    ds_id <- as.character(bm$dataset_id[1])

    target_ions <- make_target_ions(exp_id, ds_id)
    write_dt(
      target_ions,
      file.path(
        ANALYSIS_DIR, safe_filename(b),
        paste0(safe_filename(b), "_TARGET_ION_LIBRARY.csv")
      )
    )

    batch_mode <- as.character(bm$processing_polarity[1])
    if (is.na(batch_mode)) batch_mode <- "unknown"

    hits <- match_target_ions_to_features(
      target_ions = target_ions,
      fd = res$feature_definitions,
      feature_qc = res$feature_qc,
      batch_mode = batch_mode,
      batch_id = b,
      dataset_id = ds_id,
      experiment_id = exp_id,
      polarity_verified = all(bm$polarity_verified %in% TRUE)
    )

    if (nrow(hits)) {
      hits[, `:=`(
        dataset_id = ds_id,
        batch_id = b,
        raw_batch_polarity = batch_mode,
        tissue = paste(sort(unique(na.omit(as.character(bm$tissue)))),
                       collapse = ";"),
        sample_matrix_code = paste(
          sort(unique(na.omit(as.character(bm$sample_matrix_code)))),
          collapse = ";"
        )
      )]

      candidate_list[[length(candidate_list) + 1L]] <- hits

      abundance <- make_candidate_abundance_long(
        hits,
        res$intensity_matrix,
        bm
      )
      if (nrow(abundance)) {
        abundance_list[[length(abundance_list) + 1L]] <- abundance
      }

      # Statistical comparisons are deliberately restricted:
      # - Figure 1: steady-state age comparison is filename-supported.
      # - Figure 2: disabled by default pending tracer/sample mapping confirmation.
      # - Figure 3: requires explicit timepoint_h mapping.
      # - AD model: requires verified workbook-derived genotype/age/sex labels.
      allow_stats <- FALSE
      stratify_time <- FALSE

      if (exp_id == "FIG1_STEADY_STATE_NAD_METABOLOME") {
        allow_stats <- TRUE
      }
      if (exp_id == "FIG2_U13C_TRYPTOPHAN_TRACING") {
        allow_stats <- ALLOW_TRP_TRACER_GROUP_TESTS
      }
      if (exp_id == "FIG3_D4_NAM_TRACING") {
        allow_stats <- ALLOW_NAM_TRACER_GROUP_TESTS
        stratify_time <- REQUIRE_NAM_TIMEPOINT_FOR_GROUP_TEST
      }
      ad_stratify_col <- NULL
      if (ds_id == "MSV000097345") {
        age_values <- if ("age_months" %in% names(bm)) {
          unique(safe_num(bm$age_months[!is_blank_text(bm$age_months)]))
        } else {
          numeric()
        }
        age_values <- age_values[is.finite(age_values)]
        if (length(age_values) >= 1L) {
          allow_stats <- ALLOW_ADMODEL_GROUP_TESTS
          if (length(age_values) > 1L) ad_stratify_col <- "age_months"
          if (!ALLOW_ADMODEL_GROUP_TESTS) {
            log_msg("AD-model inferential group tests remain disabled by default; ",
                    "review metadata, QC and normalization before enabling.")
          }
        } else {
          allow_stats <- FALSE
          log_msg("AD-model group statistics withheld for ", b,
                  ": age_months is not mapped in the sample metadata template.")
        }
      }

      st <- run_candidate_group_statistics(
        abundance,
        experiment_id = exp_id,
        group_col = "group",
        allow_test = allow_stats,
        stratify_timepoint = stratify_time,
        stratify_col = ad_stratify_col
      )
      if (nrow(st)) statistics_list[[length(statistics_list) + 1L]] <- st

      log_msg("NAD targeted candidates recovered in ", b,
              ": ", nrow(hits), " feature-target matches.")
    } else {
      log_msg("No target-mass-compatible XCMS features in ", b,
              " under the current target/adduct/polarity assumptions.")
    }

    # Do not retain the complete feature matrix or XCMS object across batches.
    if (exists("res")) rm(res)
    if (exists("bm")) rm(bm)
    if (exists("target_ions")) rm(target_ions)
    if (exists("hits")) rm(hits)
    if (exists("abundance")) rm(abundance)
    if (exists("st")) rm(st)
    invisible(gc(verbose = FALSE))
  }
}

# -------------------- 11F. ANALYZE EXISTING COMPLETED BATCHES --------------------
# This block is the default work path. It only reads feature matrices already
# written to disk; it never opens raw mzML/mzXML files or invokes XCMS.
if (RUN_EXISTING_MATRIX_ANALYSIS) {
  feature_root <- file.path(OUT_DIR, "04_FEATURE_TABLES")
  batch_ids_for_audit <- if (exists("batch_plan") &&
                              "batch_id" %in% names(batch_plan)) {
    unique(as.character(batch_plan$batch_id))
  } else if (dir.exists(feature_root)) {
    basename(list.dirs(feature_root, recursive = FALSE, full.names = TRUE))
  } else character()

  recovery_audit <- list()
  recovery_i <- 0L

  for (batch_id_existing in batch_ids_for_audit) {
    bd <- file.path(feature_root, safe_filename(batch_id_existing))
    matrix_rds_existing <- file.path(
      bd, "FEATURE_INTENSITY_MATRIX_SAMPLE_BY_FEATURE.rds"
    )
    definitions_existing <- file.path(bd, "FEATURE_DEFINITIONS.csv")
    metadata_existing <- file.path(bd, "SAMPLE_METADATA_USED.csv")
    qc_existing <- file.path(bd, "FEATURE_QC_ANNOTATIONS.csv")
    checkpoint_existing <- file.path(
      OUT_DIR, "12_CHECKPOINTS",
      paste0(safe_filename(batch_id_existing), "_XCMS_CHECKPOINT.rds")
    )
    checkpoint_state_existing <- paste0(checkpoint_existing, ".state.txt")

    complete_existing <- all(file.exists(c(
      matrix_rds_existing, definitions_existing, metadata_existing
    )))

    recovery_i <- recovery_i + 1L
    recovery_audit[[recovery_i]] <- data.table(
      batch_id = batch_id_existing,
      matrix_rds_exists = file.exists(matrix_rds_existing),
      feature_definitions_exists = file.exists(definitions_existing),
      sample_metadata_exists = file.exists(metadata_existing),
      original_qc_file_exists = file.exists(qc_existing),
      checkpoint_exists = file.exists(checkpoint_existing),
      checkpoint_state_exists = file.exists(checkpoint_state_existing),
      checkpoint_stage = if (file.exists(checkpoint_state_existing)) {
        tryCatch(trimws(readLines(checkpoint_state_existing, warn = FALSE)[1L]),
                 error = function(e) NA_character_)
      } else NA_character_,
      status = if (complete_existing) "COMPLETED_MATRIX_AVAILABLE" else
        if (file.exists(checkpoint_existing)) "CHECKPOINT_ONLY_OR_INCOMPLETE" else
          "INCOMPLETE_NO_MATRIX"
    )

    if (!complete_existing || batch_id_existing %in% names(processed_batches)) {
      next
    }

    log_msg("Analysis-only loading completed matrix: ", batch_id_existing)
    mat_existing <- tryCatch(
      readRDS(matrix_rds_existing),
      error = function(e) {
        log_msg("Could not read completed matrix ", batch_id_existing,
                " | ", conditionMessage(e))
        NULL
      }
    )
    fd_existing <- read_dt_safe(definitions_existing)
    meta_existing <- read_dt_safe(metadata_existing)

    if (is.null(mat_existing) || is.null(fd_existing) ||
        is.null(meta_existing) || !nrow(meta_existing)) {
      recovery_audit[[recovery_i]][, status := "READ_FAILED_OR_EMPTY"]
      if (exists("mat_existing")) rm(mat_existing)
      if (exists("fd_existing")) rm(fd_existing)
      if (exists("meta_existing")) rm(meta_existing)
      invisible(gc(verbose = FALSE))
      next
    }

    if (!"sample_id" %in% names(meta_existing) ||
        is.null(rownames(mat_existing))) {
      recovery_audit[[recovery_i]][, status := "MISSING_SAMPLE_ID_OR_MATRIX_ROWNAMES"]
      rm(mat_existing, fd_existing, meta_existing)
      invisible(gc(verbose = FALSE))
      next
    }

    row_idx <- match(as.character(meta_existing$sample_id),
                     rownames(mat_existing))
    if (anyNA(row_idx) || length(row_idx) != nrow(meta_existing)) {
      recovery_audit[[recovery_i]][, status := "MATRIX_METADATA_SAMPLE_MISMATCH"]
      rm(mat_existing, fd_existing, meta_existing)
      invisible(gc(verbose = FALSE))
      next
    }
    mat_existing <- mat_existing[row_idx, , drop = FALSE]

    # Recalculate QC with the corrected biological denominator.
    fq_existing <- calculate_feature_qc(
      mat_existing, meta_existing, fd_existing
    )
    corrected_qc_path <- file.path(
      ANALYSIS_DIR, safe_filename(batch_id_existing),
      "FEATURE_QC_ANNOTATIONS_DETECTION_AWARE_v1_2_6.csv"
    )
    dir.create(dirname(corrected_qc_path), recursive = TRUE,
               showWarnings = FALSE)
    write_dt(fq_existing, corrected_qc_path)

    grouped_detection_existing <- make_grouped_detection_long(
      fd_existing, meta_existing, batch_id_existing
    )
    grouped_detection_list[[batch_id_existing]] <-
      grouped_detection_existing
    write_dt(
      grouped_detection_existing,
      file.path(
        ANALYSIS_DIR, safe_filename(batch_id_existing),
        "FEATURE_RAW_DETECTION_BY_STRATUM_v1_2_6.csv"
      )
    )
    detection_qc_summary_list[[batch_id_existing]] <-
      summarize_detection_qc(fq_existing, batch_id_existing)

    ds_existing <- as.character(meta_existing$dataset_id[1])
    exp_existing <- as.character(meta_existing$experiment_id[1])
    mode_existing <- as.character(meta_existing$processing_polarity[1])
    if (is.na(mode_existing) || !mode_existing %in% c("positive", "negative")) {
      mode_existing <- "unknown"
    }
    target_existing <- make_target_ions(exp_existing, ds_existing)
    write_dt(
      target_existing,
      file.path(
        ANALYSIS_DIR, safe_filename(batch_id_existing),
        "TARGET_ION_LIBRARY_USED.csv"
      )
    )

    hits_existing <- match_target_ions_to_features(
      target_ions = target_existing,
      fd = fd_existing,
      feature_qc = fq_existing,
      batch_mode = mode_existing,
      batch_id = batch_id_existing,
      dataset_id = ds_existing,
      experiment_id = exp_existing,
      polarity_verified = if ("polarity_verified" %in% names(meta_existing)) {
        all(meta_existing$polarity_verified %in% TRUE)
      } else FALSE
    )

    if (nrow(hits_existing)) {
      hits_existing[, `:=`(
        tissue = if ("tissue" %in% names(meta_existing)) {
          paste(sort(unique(na.omit(as.character(meta_existing$tissue)))),
                collapse = ";")
        } else NA_character_,
        sample_matrix_code = if ("sample_matrix_code" %in% names(meta_existing)) {
          paste(sort(unique(na.omit(as.character(meta_existing$sample_matrix_code)))),
                collapse = ";")
        } else NA_character_
      )]
      candidate_list[[paste0(batch_id_existing, "_ANALYSIS_ONLY")]] <-
        hits_existing

      abundance_existing <- make_candidate_abundance_long(
        hits_existing, mat_existing, meta_existing
      )
      if (nrow(abundance_existing)) {
        abundance_list[[paste0(batch_id_existing, "_ANALYSIS_ONLY")]] <-
          abundance_existing
      }
    }

    processed_batches[[batch_id_existing]] <- list(
      n_features = as.numeric(ncol(mat_existing)),
      n_peaks = NA_real_
    )
    recovery_audit[[recovery_i]][, status := "ANALYSIS_COMPLETED_FROM_EXISTING_MATRIX"]

    rm(mat_existing, fd_existing, meta_existing, fq_existing,
       target_existing, hits_existing)
    if (exists("abundance_existing")) rm(abundance_existing)
    invisible(gc(verbose = FALSE))
  }

  recovery_audit_dt <- if (length(recovery_audit)) {
    data.table::rbindlist(recovery_audit, fill = TRUE)
  } else data.table()
  write_dt(
    recovery_audit_dt,
    file.path(ANALYSIS_DIR, "EXISTING_BATCH_MATRIX_RECOVERY_AUDIT.csv")
  )
}

# =========================== 12. COLLATE TARGET RESULTS ===========================

all_candidates <- if (length(candidate_list)) {
  rbindlist(candidate_list, fill = TRUE)
} else {
  data.table()
}

all_abundance <- if (length(abundance_list)) {
  rbindlist(abundance_list, fill = TRUE)
} else {
  data.table()
}

all_grouped_detection <- if (length(grouped_detection_list)) {
  rbindlist(grouped_detection_list, fill = TRUE)
} else {
  data.table::data.table(
    batch_id = character(),
    feature_id = character(),
    sample_group = character(),
    n_biological_raw_files = integer(),
    n_unique_biological_sample_codes = integer(),
    one_raw_file_per_sample_code = logical(),
    all_biological_samples_accounted_for = logical(),
    n_raw_detected_samples = integer(),
    raw_peak_detection_fraction = numeric(),
    n_raw_detected_sample_codes = integer(),
    raw_peak_detection_fraction_sample_codes = numeric(),
    raw_detection_unit = character(),
    raw_detection_status = character(),
    raw_detection_source = character()
  )
}
write_dt(
  all_grouped_detection,
  file.path(
    ANALYSIS_DIR,
    "ALL_FEATURE_RAW_DETECTION_BY_STRATUM_v1_2_6.csv"
  )
)

raw_group_validation_audit <- if (nrow(all_grouped_detection)) {
  all_grouped_detection[, .(
    n_biological_raw_files = unique(n_biological_raw_files)[1L],
    n_unique_biological_sample_codes =
      unique(n_unique_biological_sample_codes)[1L],
    n_features = .N,
    n_invalid_group_counts = sum(raw_detection_status != "AVAILABLE",
                                  na.rm = TRUE),
    all_biological_samples_accounted_for =
      all(all_biological_samples_accounted_for),
    status = if (
      all(raw_detection_status == "AVAILABLE") &&
      all(all_biological_samples_accounted_for)
    ) "PASS" else "REVIEW"
  ), by = .(batch_id, sample_group)]
} else {
  data.table::data.table(
    batch_id = character(),
    sample_group = character(),
    n_biological_raw_files = integer(),
    n_unique_biological_sample_codes = integer(),
    n_features = integer(),
    n_invalid_group_counts = integer(),
    all_biological_samples_accounted_for = logical(),
    status = character()
  )
}
write_dt(
  raw_group_validation_audit,
  file.path(ANALYSIS_DIR, "RAW_GROUP_COUNT_VALIDATION_AUDIT_v1_2_6.csv")
)

# Keep a stable, machine-readable schema even when no inferential tests are
# run. In the default TgF344-AD workflow, group tests are intentionally
# disabled pending review of metadata, QC and normalization.
empty_statistics_schema <- data.table(
  experiment_id = character(),
  stratum_field = character(),
  stratum_value = character(),
  feature_id = character(),
  compound = character(),
  tracer = character(),
  isotopologue = character(),
  label_evidence = character(),
  ion_mode = character(),
  adduct = character(),
  target_mz = numeric(),
  ppm_error = numeric(),
  group_1 = character(),
  group_2 = character(),
  n_group_1 = integer(),
  n_group_2 = integer(),
  median_group_1 = numeric(),
  median_group_2 = numeric(),
  log2FC_group2_vs_group1 = numeric(),
  P_welch_log2 = numeric(),
  P_wilcoxon = numeric(),
  FDR_BH_welch = numeric(),
  FDR_BH_wilcoxon = numeric()
)

all_statistics <- if (length(statistics_list)) {
  rbindlist(statistics_list, fill = TRUE)
} else {
  data.table::copy(empty_statistics_schema)
}

if (nrow(all_candidates)) {
  all_candidates[, abs_ppm_error := abs(ppm_error)]
  setorder(all_candidates, dataset_id, experiment_id, compound,
           isotopologue, abs_ppm_error)
}

candidate_detection <- data.table()
if (nrow(all_abundance) && nrow(all_grouped_detection)) {
  candidate_key <- unique(all_abundance[, .(
    batch_id, candidate_row_id, feature_id, compound
  )])
  candidate_detection <- merge(
    candidate_key,
    all_grouped_detection,
    by = c("batch_id", "feature_id"),
    all.x = TRUE,
    sort = FALSE,
    allow.cartesian = TRUE
  )
  write_dt(
    candidate_detection,
    file.path(
      ANALYSIS_DIR,
      "NAD_CANDIDATE_RAW_DETECTION_BY_STRATUM_v1_2_6.csv"
    )
  )
} else {
  write_dt(
    data.table(
      batch_id = character(), candidate_row_id = integer(),
      feature_id = character(), compound = character(),
      sample_group = character(), n_biological_raw_files = integer(),
      n_raw_detected_samples = integer(),
      raw_peak_detection_fraction = numeric(),
      raw_detection_status = character()
    ),
    file.path(
      ANALYSIS_DIR,
      "NAD_CANDIDATE_RAW_DETECTION_BY_STRATUM_v1_2_6.csv"
    )
  )
}

if (nrow(all_candidates)) {
  priority <- data.table::copy(all_candidates)
  priority[, raw_detection_status := data.table::fifelse(
    is.na(raw_detection_status), "RAW_DETECTION_UNAVAILABLE",
    as.character(raw_detection_status)
  )]
  priority[, abs_ppm_error := abs(safe_num(ppm_error))]
  feature_candidate_ambiguity <- all_candidates[, .(
    n_candidate_compound_labels_for_feature = data.table::uniqueN(compound)
  ), by = .(batch_id, feature_id)]
  priority <- merge(
    priority, feature_candidate_ambiguity,
    by = c("batch_id", "feature_id"),
    all.x = TRUE,
    sort = FALSE
  )
  priority[, candidate_identity_ambiguity := data.table::fifelse(
    n_candidate_compound_labels_for_feature > 1,
    "MULTIPLE_COMPOUND_LABELS_MATCH_SAME_XCMS_FEATURE",
    "NO_MULTIPLE_COMPOUND_LABELS_IN_CURRENT_TARGET_LIBRARY"
  )]
  priority[, mass_accuracy_tier := data.table::fifelse(
    abs_ppm_error <= 5, "TIER_1_ABS_PPM_LE_5",
    data.table::fifelse(
      abs_ppm_error <= 10, "TIER_2_ABS_PPM_5_TO_10",
      data.table::fifelse(
        abs_ppm_error <= 20, "TIER_3_ABS_PPM_10_TO_20",
        "NOT_RETAINED_ABS_PPM_GT_20"
      )
    )
  )]
  priority[, raw_prevalence_tier := data.table::fifelse(
    is.na(biological_detection_fraction), "NOT_AVAILABLE",
    data.table::fifelse(
      biological_detection_fraction >= 0.80, "GE_80_PERCENT",
      data.table::fifelse(
        biological_detection_fraction >= 0.50, "50_TO_79_PERCENT",
        "LT_50_PERCENT"
      )
    )
  )]
  priority[, qc_RSD_status := data.table::fifelse(
    !is.finite(qc_RSD_percent_gapfilled_matrix), "NOT_ESTIMABLE",
    data.table::fifelse(
      qc_RSD_percent_gapfilled_matrix <= QC_RSD_MAX_PERCENT,
      "PASS_POST_GAPFILL_QC_RSD_SCREEN",
      "FAIL_POST_GAPFILL_QC_RSD_SCREEN"
    )
  )]
  priority[, blank_assessment_status := data.table::fifelse(
    is.na(n_blank_samples) | n_blank_samples == 0,
    "NOT_ASSESSED_NO_BLANK_SAMPLES",
    "POST_GAPFILL_BLANK_SIGNAL_REVIEW_REQUIRED"
  )]
  priority[, candidate_priority := data.table::fifelse(
    raw_detection_status != "AVAILABLE",
    "HOLD_RAW_DETECTION_UNAVAILABLE",
    data.table::fifelse(
      !is.finite(biological_detection_fraction) |
        biological_detection_fraction < 0.50,
      "HOLD_LOW_RAW_DETECTION_PREVALENCE",
      data.table::fifelse(
        !is.finite(qc_RSD_percent_gapfilled_matrix) |
          qc_RSD_percent_gapfilled_matrix > QC_RSD_MAX_PERCENT,
        "HOLD_QC_RSD_NOT_ESTIMABLE_OR_ABOVE_30_PERCENT",
        data.table::fifelse(
          abs_ppm_error <= 5 & biological_detection_fraction >= 0.80,
          "TIER_1_MASS_PREVALENCE_AND_QC_SUPPORTED_CANDIDATE",
          data.table::fifelse(
            abs_ppm_error <= 10 & biological_detection_fraction >= 0.80,
            "TIER_2_MASS_PREVALENCE_AND_QC_SUPPORTED_CANDIDATE",
            data.table::fifelse(
              abs_ppm_error <= 20 & biological_detection_fraction >= 0.50,
              "TIER_3_EXPLORATORY_CANDIDATE",
              "HOLD_REVIEW_MASS_OR_PREVALENCE"
            )
          )
        )
      )
    )
  )]
  priority[, identity_level :=
    "MS1 exact-mass compatibility only; RT standard/MS2 confirmation absent."]
  priority[, qc_RSD_basis :=
    "Post-gap-filling feature intensity matrix; not original QC peak presence."]
  write_dt(
    priority,
    file.path(
      ANALYSIS_DIR,
      "NAD_CANDIDATE_QC_AND_PRIORITY_v1_2_6.csv"
    )
  )
} else {
  write_dt(
    data.table(
      feature_id = character(), compound = character(),
      ppm_error = numeric(), biological_detection_fraction = numeric(),
      qc_RSD_percent_gapfilled_matrix = numeric(),
      candidate_priority = character()
    ),
    file.path(
      ANALYSIS_DIR,
      "NAD_CANDIDATE_QC_AND_PRIORITY_v1_2_6.csv"
    )
  )
}

write_dt(
  all_candidates,
  file.path(ANALYSIS_DIR,
            "ALL_NAD_PATHWAY_MS1_CANDIDATE_FEATURE_MATCHES.csv")
)
write_dt(
  all_abundance,
  file.path(ANALYSIS_DIR,
            "NAD_PATHWAY_CANDIDATE_FEATURE_ABUNDANCE_LONG.csv")
)
write_dt(
  all_statistics,
  file.path(ANALYSIS_DIR,
            "NAD_TARGETED_CANDIDATE_GROUP_ASSOCIATIONS.csv")
)

# Explicitly distinguish a deliberately withheld analysis from an empty
# candidate search. This prevents a header-only association table from being
# misinterpreted as evidence of no biological group difference.
if (nrow(all_statistics)) {
  association_status <- "COMPLETED_WITH_ROWS"
  association_reason <- "Eligible group comparisons were calculated."
} else if (!nrow(all_candidates)) {
  association_status <- "NO_CANDIDATE_FEATURES"
  association_reason <- paste(
    "No target-mass-compatible candidate feature rows were recovered;",
    "inspect the candidate-match and batch-recovery audit files."
  )
} else if (!nrow(all_abundance)) {
  association_status <- "NO_ABUNDANCE_ROWS"
  association_reason <- paste(
    "Candidate features were matched, but no candidate abundance rows",
    "were available for group-level summaries or comparisons."
  )
} else if (!ALLOW_ADMODEL_GROUP_TESTS) {
  association_status <- "NOT_RUN_BY_DESIGN"
  association_reason <- paste(
    "TgF344-AD inferential group tests are disabled by default pending",
    "review of sample metadata, QC and normalization. This is not a",
    "negative biological result."
  )
} else {
  association_status <- "NO_ELIGIBLE_COMPARISONS"
  association_reason <- paste(
    "Tests were enabled, but no feature/group/stratum combination met",
    "the minimum sample-size and metadata requirements."
  )
}

association_status_table <- data.table(
  output_file = "NAD_TARGETED_CANDIDATE_GROUP_ASSOCIATIONS.csv",
  status = association_status,
  reason = association_reason,
  n_candidate_feature_matches = nrow(all_candidates),
  n_candidate_abundance_rows = nrow(all_abundance),
  n_association_rows = nrow(all_statistics),
  allow_admodel_group_tests = ALLOW_ADMODEL_GROUP_TESTS,
  run_xcms_processing = RUN_XCMS_PROCESSING,
  analysis_only_mode = !RUN_XCMS_PROCESSING
)
write_dt(
  association_status_table,
  file.path(
    ANALYSIS_DIR,
    "NAD_TARGETED_CANDIDATE_GROUP_ASSOCIATIONS_STATUS.csv"
  )
)
log_msg(
  "NAD association output status: ", association_status,
  " | candidate matches=", nrow(all_candidates),
  " | abundance rows=", nrow(all_abundance),
  " | association rows=", nrow(all_statistics),
  " | reason=", association_reason
)

# Descriptive summaries only: no inferential p-values are generated.
# Raw peak detection is taken from XCMS featureDefinitions sample-group counts.
# Signal summaries below are from the post-gap-filling feature intensity matrix.
if (WRITE_DESCRIPTIVE_GROUP_SUMMARIES && nrow(all_abundance)) {
  desc <- data.table::copy(all_abundance)
  if ("sample_type" %in% names(desc)) {
    desc <- desc[sample_type == "Biological"]
  }
  if (nrow(desc)) {
    if ("sample_code" %in% names(desc)) {
      desc[, analysis_sample_id := ifelse(
        !is_blank_text(sample_code), as.character(sample_code),
        as.character(sample_id)
      )]
    } else {
      desc[, analysis_sample_id := as.character(sample_id)]
    }

    first_nonblank_value <- function(x) {
      z <- as.character(x)
      z <- z[!is_blank_text(z)]
      if (length(z)) z[1L] else NA_character_
    }
    unique_or_na <- function(x) {
      z <- unique(as.character(x[!is_blank_text(x)]))
      if (length(z) == 1L) z[1L] else NA_character_
    }
    unique_num_or_na <- function(x) {
      z <- unique(safe_num(x))
      z <- z[is.finite(z)]
      if (length(z) == 1L) z[1L] else NA_real_
    }

    sample_level <- desc[, .(
      intensity_gapfilled = {
        z <- safe_num(intensity)
        z <- z[is.finite(z)]
        if (length(z)) stats::median(z) else NA_real_
      },
      group = unique_or_na(group),
      genotype = if ("genotype" %in% names(desc)) unique_or_na(genotype) else NA_character_,
      age_months = if ("age_months" %in% names(desc)) unique_num_or_na(age_months) else NA_real_,
      sex = if ("sex" %in% names(desc)) unique_or_na(sex) else NA_character_,
      n_raw_file_records = .N
    ), by = .(
      batch_id, candidate_row_id, feature_id, compound,
      analysis_sample_id
    )]

    sample_level <- sample_level[!is_blank_text(group)]
    if (nrow(sample_level)) {
      group_desc <- sample_level[, .(
        n_unique_sample_codes = .N,
        n_gapfilled_nonzero_sample_codes = sum(
          is.finite(intensity_gapfilled) & intensity_gapfilled > 0
        ),
        gapfilled_nonzero_fraction = mean(
          is.finite(intensity_gapfilled) & intensity_gapfilled > 0
        ),
        median_gapfilled_intensity = {
          z <- intensity_gapfilled[is.finite(intensity_gapfilled)]
          if (length(z)) stats::median(z) else NA_real_
        },
        median_log2_gapfilled_intensity = {
          z <- intensity_gapfilled[is.finite(intensity_gapfilled)]
          if (length(z)) stats::median(log2(z + 1)) else NA_real_
        },
        n_raw_file_records = sum(n_raw_file_records)
      ), by = .(
        batch_id, candidate_row_id, feature_id, compound,
        group, genotype, age_months, sex
      )]

      age_label <- ifelse(
        is.finite(group_desc$age_months) &
          abs(group_desc$age_months - round(group_desc$age_months)) < 1e-8,
        as.character(as.integer(round(group_desc$age_months))),
        as.character(group_desc$age_months)
      )
      group_desc[, sample_group := paste0(group, "_", age_label, "m")]

      if (nrow(candidate_detection)) {
        detection_cols <- c(
          "batch_id", "candidate_row_id", "feature_id", "compound",
          "sample_group", "n_biological_raw_files",
          "n_unique_biological_sample_codes",
          "one_raw_file_per_sample_code",
          "n_raw_detected_samples",
          "raw_peak_detection_fraction",
          "n_raw_detected_sample_codes",
          "raw_peak_detection_fraction_sample_codes",
          "raw_detection_unit", "raw_detection_status",
          "raw_detection_source"
        )
        detection_cols <- intersect(detection_cols, names(candidate_detection))
        det_for_summary <- unique(candidate_detection[, ..detection_cols])
        group_desc <- merge(
          group_desc, det_for_summary,
          by = c(
            "batch_id", "candidate_row_id", "feature_id",
            "compound", "sample_group"
          ),
          all.x = TRUE,
          sort = FALSE
        )
      }

      group_desc[, summary_basis :=
        "Gap-filled intensity summary plus pre-gap-filling XCMS sample-group detection counts; descriptive only."]
      write_dt(
        group_desc,
        file.path(
          ANALYSIS_DIR,
          "NAD_CANDIDATE_GROUP_SIGNAL_SUMMARY_GAPFILLED_AND_RAW_DETECTION_NO_INFERENCE.csv"
        )
      )
      # Backward-compatible filename; all columns now state their evidence basis.
      write_dt(
        group_desc,
        file.path(
          ANALYSIS_DIR,
          "NAD_CANDIDATE_GROUP_DESCRIPTIVE_SUMMARY_NO_INFERENCE.csv"
        )
      )
    }
  }
}

# Detection-aware QC method note and batch summary.
detection_methods <- c(
  "DETECTION-AWARE QC: v1.2.6",
  "",
  "Raw biological detection:",
  "- Derived from XCMS featureDefinitions sample-group columns (e.g. WT_7m, WT_22m).",
  "- These columns report the number of samples in each group in which a feature was found during original peak picking.",
  "- This is pre-gap-filling sample detection, not total chromatographic peak count (npeaks).",
  "- Group counts are checked against the number of biological raw files in each group.",
  "- If a group column is missing or its count is invalid, raw detection is marked unavailable rather than imputed.",
  "",
  "Gap-filled signal:",
  "- Non-zero proportions, medians, blank signal summaries and QC RSD are calculated from the exported post-gap-filling feature intensity matrix.",
  "- These post-gap-filling metrics are explicitly named with the suffix _gapfilled and are not interpreted as original peak detection.",
  "",
  "Independent sample unit:",
  "- XCMS counts raw files/samples. Where one raw file maps to one unique sample_code, the group count also maps one-to-one to sample codes.",
  "- If repeated raw files share a sample_code, animal/sample-code-level raw detection is not inferred from file-level counts.",
  "",
  "Interpretation limits:",
  "- Blank assessment is unavailable when the batch has no blank injections.",
  "- QC RSD from the post-gap-filling matrix is a provisional analytical screen, not a raw-peak-only QC statistic.",
  "- MS1 exact-mass compatibility does not confirm chemical identity; RT standards and MS/MS remain required.",
  "- No group inferential tests, absolute concentrations, NAD+/NADH ratio, or isotope flux are inferred in this analysis-only run."
)
writeLines(
  detection_methods,
  con = file.path(ANALYSIS_DIR, "DETECTION_AWARE_QC_METHODS_AND_LIMITS_v1_2_6.txt"),
  useBytes = TRUE
)

all_detection_qc_summary <- if (length(detection_qc_summary_list)) {
  data.table::rbindlist(detection_qc_summary_list, fill = TRUE)
} else {
  data.table::data.table(
    batch_id = character(),
    n_features = integer(),
    n_raw_detection_available = integer(),
    n_raw_detection_unavailable = integer(),
    median_raw_detection_fraction = numeric(),
    n_features_raw_detection_ge_80pct = integer(),
    n_features_raw_detection_100pct = integer(),
    median_gapfilled_nonzero_fraction = numeric(),
    n_features_gapfilled_nonzero_100pct = integer(),
    n_features_raw_vs_gapfilled_discordant = integer()
  )
}
write_dt(
  all_detection_qc_summary,
  file.path(ANALYSIS_DIR, "DETECTION_AWARE_QC_BATCH_SUMMARY_v1_2_6.csv")
)

# Summarize isotopologue feature recovery without calculating flux or corrected
# fractional enrichment.
if (nrow(all_candidates)) {
  iso_summary <- all_candidates[, .(
    n_feature_matches = .N,
    n_features_5ppm = sum(mass_match_5ppm, na.rm = TRUE),
    n_features_10ppm = sum(mass_match_10ppm, na.rm = TRUE),
    n_features_20ppm = sum(mass_match_20ppm, na.rm = TRUE),
    median_abs_ppm_error = median(abs(ppm_error), na.rm = TRUE),
    median_rt_seconds = median(observed_rt_seconds, na.rm = TRUE),
    n_polarity_verified = sum(polarity_verified, na.rm = TRUE),
    n_coelution_supported = sum(coelution_with_M0_within_10sec %in% TRUE, na.rm = TRUE)
  ), by = .(
    dataset_id, experiment_id, compound, pathway, tracer,
    isotopologue, label_evidence, ion_mode, adduct
  )]

  write_dt(
    iso_summary,
    file.path(ANALYSIS_DIR,
              "ISOTOPOLOGUE_FEATURE_RECOVERY_SUMMARY.csv")
  )
} else {
  iso_summary <- data.table()
}

# ======================= 13. IMPORT FROZEN DATA614 EVIDENCE =======================

frozen_candidates_path <- file.path(
  PREVIOUS_STAGE_DIR, "02_DATA614_NAD_RESCREEN",
  "DATA614_NAD_CANDIDATES_WITH_FROZEN_EVIDENCE.csv"
)
frozen_module_path <- file.path(
  PREVIOUS_STAGE_DIR, "02_DATA614_NAD_RESCREEN",
  "FROZEN_MODULE_STABILITY_SUMMARY_IMPORTED_NO_REFIT.csv"
)
frozen_mass_path <- file.path(
  PREVIOUS_STAGE_DIR, "02_DATA614_NAD_RESCREEN",
  "DATA614_NAD_MASS_COMPATIBILITY_ALL_MODES_20PPM.csv"
)

frozen_candidates <- read_dt_safe(frozen_candidates_path)
frozen_modules <- read_dt_safe(frozen_module_path)
frozen_mass <- read_dt_safe(frozen_mass_path)

write_dt(
  frozen_candidates,
  file.path(ANALYSIS_DIR, "08_IMPORTED_FROZEN_EVIDENCE",
            "DATA614_FROZEN_NAD_CANDIDATES_IMPORTED_NO_REFIT.csv")
)
write_dt(
  frozen_modules,
  file.path(ANALYSIS_DIR, "08_IMPORTED_FROZEN_EVIDENCE",
            "DATA614_FROZEN_MODULE_STABILITY_IMPORTED_NO_REFIT.csv")
)
write_dt(
  frozen_mass,
  file.path(ANALYSIS_DIR, "08_IMPORTED_FROZEN_EVIDENCE",
            "DATA614_FROZEN_MASS_COMPATIBILITY_IMPORTED_NO_REFIT.csv")
)

# ========================== 14. INTEGRATED EVIDENCE ==============================

integrated_rows <- list()

if (nrow(all_candidates)) {
  integrated_rows[[length(integrated_rows) + 1L]] <- all_candidates[, .(
    source_dataset = dataset_id,
    experiment_id,
    evidence_type = "Raw LC-MS XCMS feature; MS1 exact-mass compatibility",
    compound,
    pathway,
    isotopologue,
    tracer,
    label_evidence,
    ion_mode,
    adduct,
    feature_id,
    observed_mz,
    target_mz,
    ppm_error,
    observed_rt_seconds,
    polarity_verified,
    tissue,
    sample_matrix_code,
    evidence_status = "Candidate only; identity requires RT/MS2/standard confirmation"
  )]
}

if (!is.null(frozen_mass) && nrow(frozen_mass)) {
  fm <- copy(frozen_mass)
  fm[, source_dataset := "DATA614"]
  fm[, evidence_type := "Processed feature exact-mass compatibility; frozen Stage 1.3.2.2"]
  if (!"compound" %in% names(fm)) fm[, compound := NA_character_]
  if (!"pathway" %in% names(fm)) fm[, pathway := NA_character_]
  if (!"isotopologue" %in% names(fm)) fm[, isotopologue := "M+0"]
  if (!"tracer" %in% names(fm)) fm[, tracer := "None/steady-state"]
  if (!"label_evidence" %in% names(fm)) fm[, label_evidence := "Frozen annotation; not isotope-tracing"]
  if (!"ion_mode" %in% names(fm)) fm[, ion_mode := NA_character_]
  if (!"adduct" %in% names(fm)) fm[, adduct := NA_character_]
  if (!"feature_id" %in% names(fm)) fm[, feature_id := NA_character_]
  if (!"observed_mz" %in% names(fm)) fm[, observed_mz := NA_real_]
  if (!"target_mz" %in% names(fm)) fm[, target_mz := NA_real_]
  if (!"ppm_error" %in% names(fm)) fm[, ppm_error := NA_real_]
  if (!"observed_rt_seconds" %in% names(fm)) fm[, observed_rt_seconds := NA_real_]
  if (!"polarity_verified" %in% names(fm)) fm[, polarity_verified := FALSE]
  fm[, evidence_status := "Frozen mass-compatibility candidate; not confirmed identity"]

  integrated_rows[[length(integrated_rows) + 1L]] <- fm[, .(
    source_dataset, experiment_id = NA_character_, evidence_type,
    compound, pathway, isotopologue, tracer, label_evidence,
    ion_mode, adduct, feature_id, observed_mz, target_mz,
    ppm_error, observed_rt_seconds,
    polarity_verified, evidence_status
  )]
}

integrated_master <- if (length(integrated_rows)) {
  rbindlist(integrated_rows, fill = TRUE)
} else {
  data.table()
}

write_dt(
  integrated_master,
  file.path(ANALYSIS_DIR, "09_INTEGRATED_EVIDENCE",
            "NAD_PATHWAY_CROSS_DATASET_CANDIDATE_MASTER_TABLE.csv")
)

# Expanded evidence register: raw XCMS candidates + frozen DATA614 candidates
# + publication/supplement evidence from the AD-NAD+ Stage 0 package.
evidence_master_parts <- list()
if (nrow(integrated_master)) {
  im <- copy(integrated_master)
  im[, evidence_origin := "Raw-MS-or-frozen-DATA614"]
  if (!"tissue" %in% names(im)) im[, tissue := NA_character_]
  if (!"source_reference" %in% names(im)) im[, source_reference := NA_character_]
  if (!"limitation" %in% names(im)) im[, limitation := NA_character_]
  if (!"numeric_rows" %in% names(im)) im[, numeric_rows := NA_real_]
  if (!"missing_rows" %in% names(im)) im[, missing_rows := NA_real_]
  if (!"canonical_metabolite_name" %in% names(im)) {
    im[, canonical_metabolite_name := canonicalize_metabolite_name(compound)]
  }
  evidence_master_parts[[length(evidence_master_parts) + 1L]] <- im
}

if (!is.null(public_evidence$inventory) && nrow(public_evidence$inventory)) {
  pi <- copy(public_evidence$inventory)
  pi <- pi[
    !is.na(standardized_name) & nzchar(trimws(standardized_name))
  ]
  if (nrow(pi)) {
    public_rows <- data.table(
      source_dataset = pi$dataset_id,
      experiment_id = NA_character_,
      evidence_type = "Published/public supplementary metabolite evidence; not XCMS raw feature",
      compound = pi$standardized_name,
      canonical_metabolite_name = pi$canonical_metabolite_name,
      pathway = pi$category,
      isotopologue = NA_character_,
      tracer = NA_character_,
      label_evidence = pi$evidence_level,
      ion_mode = NA_character_,
      adduct = NA_character_,
      feature_id = NA_character_,
      observed_mz = NA_real_,
      target_mz = NA_real_,
      ppm_error = NA_real_,
      observed_rt_seconds = NA_real_,
      polarity_verified = NA,
      evidence_status = pi$evidence_status_class,
      evidence_origin = "Public-AD-publication-or-supplement",
      tissue = pi$tissue,
      source_reference = pi$source,
      limitation = pi$limitation,
      numeric_rows = safe_num(pi$numeric_rows),
      missing_rows = safe_num(pi$missing_rows)
    )
    evidence_master_parts[[length(evidence_master_parts) + 1L]] <- public_rows
  }
}

cross_dataset_evidence_master <- if (length(evidence_master_parts)) {
  rbindlist(evidence_master_parts, fill = TRUE, use.names = TRUE)
} else {
  data.table()
}
write_dt(
  cross_dataset_evidence_master,
  file.path(ANALYSIS_DIR, "09_INTEGRATED_EVIDENCE",
            "NAD_PATHWAY_CROSS_DATASET_EVIDENCE_MASTER_TABLE.csv")
)

# ============================== 15. FIGURES ======================================

if (nrow(all_candidates)) {
  p_mass <- ggplot(
    all_candidates,
    aes(x = observed_rt_seconds, y = ppm_error,
        shape = isotopologue)
  ) +
    geom_point(alpha = 0.75) +
    geom_hline(yintercept = c(-10, 0, 10), linetype = c(2, 1, 2)) +
    facet_wrap(~ dataset_id + experiment_id, scales = "free") +
    labs(
      title = "NAD-pathway targeted MS1 feature matches",
      subtitle = "Exact-mass candidates only; no confirmed metabolite identifications",
      x = "Retention time (seconds)",
      y = "Mass error (ppm)"
    ) +
    theme_bw(base_size = 9)

  ggsave(
    file.path(ANALYSIS_DIR, "10_FIGURES",
              "Figure_Stage1_3_2_2_1_NAD_Targeted_Mass_Matches.pdf"),
    p_mass, width = 12, height = 8
  )
}

if (nrow(all_abundance)) {
  iso_counts <- all_candidates[, .N, by = .(
    dataset_id, experiment_id, tracer, isotopologue
  )]
  p_iso <- ggplot(
    iso_counts,
    aes(x = isotopologue, y = N, fill = experiment_id)
  ) +
    geom_col(position = "dodge") +
    facet_wrap(~ dataset_id, scales = "free_y") +
    labs(
      title = "Targeted isotopologue-compatible feature counts",
      subtitle = "Feature matches are not natural-abundance-corrected enrichment or flux",
      x = "Expected isotopologue",
      y = "Number of MS1 feature-target matches"
    ) +
    theme_bw(base_size = 9)

  ggsave(file.path(ANALYSIS_DIR, "10_FIGURES",
              "Figure_Stage1_3_2_2_1_Isotopologue_Recovery.pdf"),
    p_iso, width = 11, height = 6
  )
}

# ================================ 16. REPORT ======================================

status_dt <- if (length(status_list)) {
  rbindlist(status_list, fill = TRUE)
} else {
  data.table()
}

write_dt(
  status_dt,
  file.path(ANALYSIS_DIR, "RAW_PROCESSING_STATUS.csv")
)

candidate_counts <- if (nrow(all_candidates)) {
  all_candidates[, .(
    n_feature_target_matches = .N,
    n_5ppm = sum(mass_match_5ppm, na.rm = TRUE),
    n_10ppm = sum(mass_match_10ppm, na.rm = TRUE),
    n_20ppm = sum(mass_match_20ppm, na.rm = TRUE),
    n_distinct_features = uniqueN(feature_id)
  ), by = .(dataset_id, experiment_id, compound, tracer, isotopologue,
             label_evidence, ion_mode)]
} else {
  data.table()
}

write_dt(
  candidate_counts,
  file.path(ANALYSIS_DIR,
            "NAD_TARGETED_CANDIDATE_COUNTS.csv")
)

n_complete <- if (nrow(raw_inventory)) {
  sum(raw_inventory$is_complete_raw & raw_inventory$file_status == "COMPLETE_CANDIDATE")
} else 0L
n_partial <- nrow(partial_files)
n_batches <- length(processed_batches)
n_features_total <- if (length(processed_batches)) {
  sum(vapply(processed_batches, function(x) x$n_features, numeric(1)))
} else 0L

manifest_verified_raw <- NA_integer_
manifest_deferred_429 <- NA_integer_
if (!is.null(public_evidence$file_manifest) &&
    nrow(public_evidence$file_manifest) &&
    all(c("file_type", "download_status") %in% names(public_evidence$file_manifest))) {
  fm_raw <- public_evidence$file_manifest[
    tolower(as.character(file_type)) %in% c(".mzml", ".mzxml") &
      as.character(dataset_id) == "MSV000097345"
  ]
  manifest_verified_raw <- sum(
    as.character(fm_raw$download_status) == "downloaded_verified",
    na.rm = TRUE
  )
  manifest_deferred_429 <- sum(
    as.character(fm_raw$download_status) == "deferred_after_server_429",
    na.rm = TRUE
  )
}

report_lines <- c(
  "STAGE 1.3.2.2.1 v1.2.6 | TgF344-AD MEMORY-SAFE ANALYSIS-FIRST RECOVERY",
  paste0("Completed: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  "",
  "SCOPE",
  "- This Result 2 repair run processes MSV000097345 TgF344-AD raw brain data only.",
  "- MSV000087933 aging/tracer raw files were not reprocessed; they remain reserved for Result 6.",
  "- PLOS_AD_2024 and AD_CSF_PLASMA_2019 were imported as publication/supplement evidence only.",
  "- PLOS and CSF/Plasma supplementary XLSX/DOCX documents were not passed to XCMS.",
  "- The v1.1 raw scan-header audit was reused when it exactly covered the discovered AD files.",
  "- BPPARAM is retained for findChromPeaks; it is removed from the XCMSnExp adjustRtime and groupChromPeaks calls.",
  "- Method workbook Raw name / ID / ECH rows are parsed and matched to local raw-file names.",
  "- CxF is mapped to frontal cortex from the CORTEX_FRONTAL workbook sheets; HIP is hippocampus.",
  "- C18/HILIC, positive/negative polarity and tissue strata remain separate.",
  "- Incomplete .part files were excluded.",
  "- Frozen DATA614 Stage 1.3.2.2 evidence was imported only; no previous models refitted.",
  "",
  "RUN COUNTS",
  paste0("Complete raw files discovered: ", n_complete),
  paste0("Incomplete .part files excluded: ", n_partial),
  paste0("XCMS batches completed: ", n_batches),
  paste0("Total grouped XCMS features across batches: ", n_features_total),
  paste0("NAD-pathway feature-target matches: ", nrow(all_candidates)),
  paste0("AD biological raw-file records with verified workbook metadata (file-level): ",
         if (exists("ad_bio_check")) sum(ad_bio_check$group_verified, na.rm = TRUE) else 0L),
  paste0("AD unique tissue-specific sample codes (not animal-level N): ",
         if (exists("ad_unique_sample_codes")) nrow(ad_unique_sample_codes) else 0L),
  paste0("AD pooled QC raw-file records: ",
         if (exists("ad_manifest")) sum(ad_manifest$sample_type == "QC", na.rm = TRUE) else 0L),
  paste0("Public AD evidence inventory rows imported: ",
         if (!is.null(public_evidence$inventory)) nrow(public_evidence$inventory) else 0L),
  paste0("Manifest-verified mzML/mzXML files: ",
         ifelse(is.na(manifest_verified_raw), "not available", manifest_verified_raw)),
  paste0("Manifest-listed files deferred after HTTP 429: ",
         ifelse(is.na(manifest_deferred_429), "not available", manifest_deferred_429)),
  "",
  "DATASET-SPECIFIC NOTES",
  "- MSV000087933 aging/tracer data are outside this Result 2 raw-MS repair run.",
  "  They remain reserved for the independent aging dimension in Result 6.",
  "- TgF344-AD genotype, age_months and sex are parsed from the method workbook ECH column.",
  "  Exact raw-name matches are preferred; negative-mode files use a tissue-specific ID crosswalk.",
  "- CxF is confirmed as frontal cortex by the CORTEX_FRONTAL workbook sheets; HIP is hippocampus.",
  "- The 134 biological entries are raw-file records, not 134 independent animals.",
  "  Repeated method acquisitions and tissue-level samples must not be counted as independent N.",
  "- C18 and HILIC, positive/negative polarity, and HIP/CxF tissue strata are",
  "  processed separately. Tissue and method matrices are not pooled.",
  "- No blank files are present in the AD-model batch plan; blank-to-biological ratios cannot be estimated.",
  "- C18 negative-mode files have no pooled QC samples and their header polarity is not resolved;",
  "  their NEG assignment remains filename-inferred and must be treated as exploratory until verified.",
  "- The C18 negative hippocampus batch has 14 complete raw files; six additional files",
  "  (HIP_21-24, HIP_26 and HIP_27) are incomplete .part downloads and were excluded.",
  "  Review the local/public file manifest before treating this tissue/mode stratum as complete.",
  "- Pooled QC samples remain in the intensity matrix for QC assessment but are excluded",
  "  from XCMS feature-definition sampleGroups; blank samples are also excluded.",
  "- Positive-mode batches contain pooled QC samples; QC RSD is assessed within each batch.",
  "- If multiple ages are present, genotype comparisons are stratified by age_months.",
  "- Manifest-listed files deferred after HTTP 429 are not treated as locally available.",
  "- PLOS AD 2024 figure-source readings lack subject IDs; no subject-level inference.",
  "- AD CSF/Plasma 2019 group summaries lack a participant-level matrix in retrieved",
  "  supplements; its NAD+ S4 analytical transition is not a quantitative NAD+ result.",
  "",
  "IDENTIFICATION AND QUANTIFICATION LIMITS",
  "- XCMS feature detection is an untargeted peak-picking/grouping workflow.",
  "- MS1 exact-mass matches are candidate annotations only, not confirmed identities.",
  "- Retention-time standards and MS/MS evidence are not supplied by this script.",
  "- Isotopologue signal areas are not natural-abundance-corrected.",
  "- No isotope flux, absolute concentration, or NAD+/NADH ratio is inferred.",
  "- No QC-based drift correction or internal-standard normalization is applied.",
  "  Group p-values are exploratory peak-area comparisons, not final validation.",
  "- AD-model inferential tests are disabled by default until metadata, QC and",
  "  normalization are reviewed; set ALLOW_ADMODEL_GROUP_TESTS only thereafter.",
  "- A missing candidate does not establish biological absence of NAD-pathway changes.",
  "- C18 methods may under-represent highly polar NAD metabolites; HILIC data are",
  "  especially relevant but only complete raw files can be processed.",
  "",
  "NEXT REQUIRED MANUAL CHECKS",
  "1. Review the metadata reconciliation audit and confirm workbook-to-file matching.",
  "2. Review per-batch XCMS QC reports, especially pooled-QC RSD and missingness.",
  "3. Confirm negative-mode polarity from acquisition metadata before primary interpretation.",
  "4. Confirm target m/z candidates using RT standards and/or MS/MS before naming",
  "   a feature as NAD+, NMN, NAM or another specific metabolite.",
  "",
  paste0("Execution mode: ", if (RUN_XCMS_PROCESSING) "ONE_SELECTED_XCMS_BATCH" else "ANALYSIS_ONLY"),
  "- Default ANALYSIS_ONLY mode does not read raw spectra or execute XCMS.",
  "- XCMS recovery is limited to one explicitly selected batch per fresh R session.",
  "- Completed feature matrices are reused; no completed batch is reprocessed.",
  "- Biological detection fraction denominator is all biological samples; NA is not silently removed.",
  "- Group summaries are descriptive only; no inferential AD-model p-values are generated.",
  paste0("Output directory: ", OUT_DIR)
)

writeLines(
  report_lines,
  con = file.path(ANALYSIS_DIR, "STAGE1_3_2_2_1_v1_2_6_FINAL_REPORT.txt"),
  useBytes = TRUE
)

# Run manifest and session information.
write_dt(
  data.table(
    file = list.files(ANALYSIS_DIR, recursive = TRUE, full.names = FALSE),
    stage = "Stage1_3_2_2_1_v1.2.6_MEMORY_SAFE_ANALYSIS_FIRST",
    created = as.character(Sys.time())
  ),
  file.path(ANALYSIS_DIR, "OUTPUT_MANIFEST.csv")
)

capture.output(
  utils::sessionInfo(),
  file = file.path(ANALYSIS_DIR, "R_SESSION_INFO.txt")
)

log_msg("STAGE 1.3.2.2.1 v1.2.6 COMPLETED")
log_msg("Complete raw files discovered: ", n_complete)
log_msg("Incomplete .part files excluded: ", n_partial)
log_msg("XCMS batches completed: ", n_batches)
log_msg("Grouped XCMS features: ", n_features_total)
log_msg("NAD-pathway MS1 feature-target matches: ", nrow(all_candidates))
log_msg("Public AD evidence inventory rows imported: ",
        if (!is.null(public_evidence$inventory)) nrow(public_evidence$inventory) else 0L)
log_msg("Output directory: ", OUT_DIR)
log_msg("Important: no metabolite identity confirmation or flux inference was performed.")

cat("\nSTAGE 1.3.2.2.1 COMPLETED\n")
cat("Output directory: ", OUT_DIR, "\n", sep = "")
cat("Complete raw files: ", n_complete, "\n", sep = "")
cat("Partial files excluded: ", n_partial, "\n", sep = "")
cat("XCMS batches completed: ", n_batches, "\n", sep = "")
cat("NAD MS1 candidate matches: ", nrow(all_candidates), "\n", sep = "")
cat("Public AD evidence inventory rows: ",
    if (!is.null(public_evidence$inventory)) nrow(public_evidence$inventory) else 0L,
    "\n", sep = "")
cat("\nReview the metadata templates before interpreting group comparisons.\n")
###############################################################################
