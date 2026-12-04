###############################################################################
# Stage1_3_2_2_1_Raw_MS_Processing_and_NAD_Targeted_Recovery_v1_1.R
# Version: 1.1.0 | Updated: 2026-11-12
#
# Purpose
#   1) Process complete mzML/mzXML raw files from:
#        - MSV000087933: Figure 1 steady-state NAD metabolome
#        - MSV000087933: Figure 2 [U-13C]tryptophan tracing
#        - MSV000087933: Figure 3 [2,4,5,6-2H]nicotinamide tracing
#        - MSV000097345: available C18/HILIC AD-model raw files
#   2) Perform XCMS peak detection, RT alignment, feature grouping and filling.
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
#   - MSV000097345 genotype/age labels are not inferred from HIP sample numbers.
#     Fill the generated sample metadata template from the source workbook.
#   - Incomplete *.mzML.part / *.mzXML.part files are excluded automatically.
#   - C18 and HILIC, positive and negative modes, experiments, and sample-matrix
#     filename strata are processed independently. HIP and CxF are not pooled.
#   - CxF is retained as an unresolved source filename code; it is NOT assumed
#     to mean cortex, CSF, or another tissue without source-workbook confirmation.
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
  "Stage1_3_2_2_1_Raw_MS_Processing_and_NAD_Targeted_Recovery"
)

# Versioned output directory: v1.0 outputs are preserved and never overwritten.
OUT_DIR <- file.path(
  RESULT_ROOT,
  "Stage1_3_2_2_1_Raw_MS_Processing_and_NAD_Targeted_Recovery_v1_1"
)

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

# Run all complete raw files discovered below each dataset root.
PROCESS_MSV000087933 <- TRUE
PROCESS_MSV000097345 <- TRUE

# Save XCMS objects. Set FALSE if disk space is limited.
SAVE_XCMS_OBJECTS <- TRUE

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

LOG_FILE <- file.path(OUT_DIR, "11_REPORT", "STAGE1_3_2_2_1_RUN_LOG.txt")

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
  data.table::fwrite(
    data.table::as.data.table(x),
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
required_bioc <- c("xcms", "MSnbase", "mzR", "BiocParallel")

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
  out_root <- file.path(OUT_DIR, "13_AD_PUBLIC_EVIDENCE")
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
  g[st == "Blank" | st == "QC"] <- st[st == "Blank" | st == "QC"]

  if (all(is.na(g))) {
    g <- ifelse(st == "QC", "QC", ifelse(st == "Blank", "Blank", "Biological"))
  } else {
    g[is.na(g)] <- "Biological_unassigned"
  }
  factor(g)
}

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

calculate_feature_qc <- function(mat, meta, fd) {
  bio_idx <- which(meta$sample_type == "Biological")
  blank_idx <- which(meta$sample_type == "Blank")
  qc_idx <- which(meta$sample_type == "QC")

  out <- lapply(seq_len(ncol(mat)), function(j) {
    x <- mat[, j]
    bio <- if (length(bio_idx)) x[bio_idx] else numeric()
    blank <- if (length(blank_idx)) x[blank_idx] else numeric()
    qc <- if (length(qc_idx)) x[qc_idx] else numeric()

    bio_med <- if (length(bio)) median(bio, na.rm = TRUE) else NA_real_
    blank_med <- if (length(blank)) median(blank, na.rm = TRUE) else NA_real_
    qc_mean <- if (length(qc)) mean(qc, na.rm = TRUE) else NA_real_
    qc_sd <- if (length(qc) >= 2L) sd(qc, na.rm = TRUE) else NA_real_
    qc_rsd <- if (is.finite(qc_mean) && qc_mean > 0 && is.finite(qc_sd)) {
      100 * qc_sd / qc_mean
    } else {
      NA_real_
    }

    blank_ratio <- if (length(blank) && is.finite(blank_med) && blank_med > 0) {
      bio_med / blank_med
    } else if (length(blank) && is.finite(bio_med) && bio_med > 0) {
      Inf
    } else {
      NA_real_
    }

    blank_det <- if (length(blank)) mean(blank > 0, na.rm = TRUE) else NA_real_
    bio_det <- if (length(bio)) mean(bio > 0, na.rm = TRUE) else NA_real_

    blank_pass <- if (length(blank)) {
      is.finite(bio_med) && bio_med > 0 &&
        (is.infinite(blank_ratio) || blank_ratio >= BLANK_BIOLOGICAL_RATIO_MIN) &&
        is.finite(blank_det) && blank_det <= BLANK_DETECTION_MAX
    } else {
      NA
    }

    qc_pass <- if (length(qc) >= 3L && is.finite(qc_rsd)) {
      qc_rsd <= QC_RSD_MAX_PERCENT
    } else {
      NA
    }

    data.table(
      feature_id = colnames(mat)[j],
      n_biological_detected = sum(bio > 0, na.rm = TRUE),
      biological_detection_fraction = bio_det,
      biological_median_intensity = bio_med,
      blank_median_intensity = blank_med,
      biological_to_blank_median_ratio = blank_ratio,
      blank_detection_fraction = blank_det,
      blank_filter_pass_annotation = blank_pass,
      qc_mean_intensity = qc_mean,
      qc_RSD_percent = qc_rsd,
      qc_RSD_pass_annotation = qc_pass
    )
  })

  q <- rbindlist(out, fill = TRUE)
  merge(q, fd, by = "feature_id", all.x = TRUE, sort = FALSE)
}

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

  if (any(is.finite(feature_qc$qc_RSD_percent))) {
    p2 <- ggplot(feature_qc[is.finite(qc_RSD_percent)],
                 aes(x = qc_RSD_percent)) +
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

  files <- meta$file_path
  if (length(files) < 3L) {
    log_msg("Skipping batch with fewer than 3 raw files: ", batch_id)
    return(NULL)
  }

  log_msg("XCMS import started: ", batch_id, " | n_files=", length(files))

  log_msg("MSnbase readMSData started: ", batch_id)
  raw <- tryCatch(
    MSnbase::readMSData(files = files, mode = "onDisk"),
    error = function(e) {
      log_msg("MSnbase readMSData failed for ", batch_id, " | ",
              conditionMessage(e))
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
      log_msg("findChromPeaks failed for ", batch_id, " | ",
              conditionMessage(e))
      NULL
    }
  )
  if (is.null(xdata)) return(NULL)

  peak_n <- tryCatch(nrow(xcms::chromPeaks(xdata)), error = function(e) 0L)
  log_msg("findChromPeaks completed: ", batch_id,
          " | chromatographic peaks=", peak_n)
  if (is.na(peak_n) || peak_n == 0L) {log_msg("No chromatographic peaks detected: ", batch_id)
    return(NULL)
  }

  if (RT_ALIGNMENT && length(files) >= 4L) {
    log_msg("Retention-time alignment started: ", batch_id)
    x_aligned <- tryCatch(
      xcms::adjustRtime(
        xdata,
        param = xcms::ObiwarpParam(),
        BPPARAM = BiocParallel::SerialParam()
      ),
      error = function(e) {
        log_msg("RT alignment failed; continuing with unaligned RTs for ",
                batch_id, " | ", conditionMessage(e))
        NULL
      }
    )
    if (!is.null(x_aligned)) xdata <- x_aligned
  }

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

  xdata <- tryCatch(
    xcms::groupChromPeaks(
      xdata,
      param = xcms::PeakDensityParam(
        sampleGroups = sample_groups,
        bw = PEAK_GROUP_BW_SECONDS,
        minFraction = min_fraction,
        binSize = PEAK_GROUP_BIN_SIZE
      ),
      BPPARAM = BiocParallel::SerialParam()
    ),
    error = function(e) {
      log_msg("groupChromPeaks failed for ", batch_id, " | ",
              conditionMessage(e))
      NULL
    }
  )
  if (is.null(xdata)) return(NULL)

  log_msg("Gap filling started: ", batch_id)
  xdata <- tryCatch(
    xcms::fillChromPeaks(
      xdata,
      param = xcms::ChromPeakAreaParam()
    ),
    error = function(e) {
      log_msg("fillChromPeaks failed for ", batch_id,
              "; grouped peak values will be retained where available. | ",
              conditionMessage(e))
      xdata
    }
  )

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

  write_dt(fd, file.path(batch_dir, "FEATURE_DEFINITIONS.csv"))
  write_dt(fq, file.path(batch_dir, "FEATURE_QC_ANNOTATIONS.csv"))
  mat_export <- as.data.table(as.data.frame(mat, check.names = FALSE))
  mat_export[, sample_id := rownames(mat)]
  setcolorder(mat_export, c("sample_id", setdiff(names(mat_export), "sample_id")))
  write_dt(
    mat_export,
    file.path(batch_dir, "FEATURE_INTENSITY_MATRIX_SAMPLES_BY_FEATURES.csv")
  )
  saveRDS(mat, file.path(batch_dir, "FEATURE_INTENSITY_MATRIX_SAMPLE_BY_FEATURE.rds"))
  write_dt(meta, file.path(batch_dir, "SAMPLE_METADATA_USED.csv"))

  if (SAVE_XCMS_OBJECTS) {
    saveRDS(xdata, file.path(
      OUT_DIR, "03_RAW_XCMS_OBJECTS",
      paste0(safe_filename(batch_id), "_XCMS_OBJECT.rds")
    ))
  }

  plot_batch_qc(meta, meta, fq, batch_dir, batch_id)

  log_msg(
    "XCMS batch completed: ", batch_id,
    " | chromatographic peaks=", peak_n,
    " | grouped features=", nrow(fd),
    " | samples=", nrow(meta)
  )

  list(
    batch_id = batch_id,
    meta = meta,
    feature_definitions = fd,
    intensity_matrix = mat,
    feature_qc = fq,
    n_peaks = peak_n,
    n_features = nrow(fd),
    xcms_object = if (SAVE_XCMS_OBJECTS) NULL else xdata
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
      c("feature_id", "blank_filter_pass_annotation",
        "qc_RSD_pass_annotation", "biological_detection_fraction",
        "blank_detection_fraction", "qc_RSD_percent"),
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

log_msg("STAGE 1.3.2.2.1 v1.1.0 STARTED")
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

raw_inventory_list <- list()
sample_manifest_list <- list()
header_audit_list <- list()
processed_batches <- list()
candidate_list <- list()
abundance_list <- list()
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
  ad_template_path <- file.path(
    OUT_DIR, "02_SAMPLE_METADATA",
    "MSV000097345_SAMPLE_METADATA_TEMPLATE.csv"
  )
  ad_manifest <- merge_existing_sample_sheet(
    ad_manifest, ad_template_path,
    editable_cols = c("group", "genotype", "age_months", "sex",
                      "timepoint", "sample_matrix_code", "tissue",
                      "metadata_source")
  )
  sample_manifest_list[["MSV000097345"]] <- ad_manifest

  status_list[[length(status_list) + 1L]] <- data.table(
    dataset_id = "MSV000097345",
    n_complete_raw = sum(raw_ad$is_complete_raw & raw_ad$file_status == "COMPLETE_CANDIDATE"),
    n_partial_raw = sum(raw_ad$is_partial_download),
    status = if (nrow(ad_manifest)) "RAW_FILES_DISCOVERED" else "NO_COMPLETE_RAW_FILES"
  )

  workbook_audit <- audit_method_workbooks(
    ADMODEL_ROOT,
    file.path(OUT_DIR, "02_SAMPLE_METADATA")
  )
  write_dt(
    workbook_audit,
    file.path(OUT_DIR, "00_INPUT_AUDIT",
              "MSV000097345_METHOD_WORKBOOK_SHEET_AUDIT.csv")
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

if (nrow(complete_raw)) {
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
}

header_audit <- if (length(header_audit_list)) {
  rbindlist(header_audit_list, fill = TRUE)
} else {
  data.table()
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

  sample_manifest[, processing_polarity := fifelse(
    polarity_mode %in% c("positive", "negative"),
    polarity_mode,
    fifelse(
      polarity_from_filename %in% c("positive_inferred", "negative_inferred"),
      sub("_inferred$", "", polarity_from_filename),
      "unknown"
    )
  )]
  sample_manifest[, polarity_verified := polarity_mode %in% c("positive", "negative")]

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
    polarity_source = paste(sort(unique(ifelse(
      polarity_verified, "raw scan header", "filename/unknown"
    ))), collapse = ";")
  ), by = .(dataset_id, experiment_id, chromatography,
            sample_matrix_code, processing_polarity, batch_id)]
  write_dt(
    batch_plan,
    file.path(OUT_DIR, "01_RAW_FILE_AUDIT", "RAW_XCMS_BATCH_PLAN.csv")
  )
}

# ---------------------------- 11D. Process XCMS batches ---------------------------

if (nrow(sample_manifest)) {
  batch_ids <- unique(sample_manifest$batch_id)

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

    processed_batches[[b]] <- res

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
        OUT_DIR, "05_NAD_TARGETED_RECOVERY",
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
      # - AD model: requires user-completed group labels.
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
  }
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

all_statistics <- if (length(statistics_list)) {
  rbindlist(statistics_list, fill = TRUE)
} else {
  data.table()
}

if (nrow(all_candidates)) {
  all_candidates[, abs_ppm_error := abs(ppm_error)]
  setorder(all_candidates, dataset_id, experiment_id, compound,
           isotopologue, abs_ppm_error)
}

write_dt(
  all_candidates,
  file.path(OUT_DIR, "05_NAD_TARGETED_RECOVERY",
            "ALL_NAD_PATHWAY_MS1_CANDIDATE_FEATURE_MATCHES.csv")
)
write_dt(
  all_abundance,
  file.path(OUT_DIR, "06_ISOTOPOLOGUE_RECOVERY",
            "NAD_PATHWAY_CANDIDATE_FEATURE_ABUNDANCE_LONG.csv")
)
write_dt(
  all_statistics,
  file.path(OUT_DIR, "07_STATISTICS",
            "NAD_TARGETED_CANDIDATE_GROUP_ASSOCIATIONS.csv")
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
    file.path(OUT_DIR, "06_ISOTOPOLOGUE_RECOVERY",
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
  file.path(OUT_DIR, "08_IMPORTED_FROZEN_EVIDENCE",
            "DATA614_FROZEN_NAD_CANDIDATES_IMPORTED_NO_REFIT.csv")
)
write_dt(
  frozen_modules,
  file.path(OUT_DIR, "08_IMPORTED_FROZEN_EVIDENCE",
            "DATA614_FROZEN_MODULE_STABILITY_IMPORTED_NO_REFIT.csv")
)
write_dt(
  frozen_mass,
  file.path(OUT_DIR, "08_IMPORTED_FROZEN_EVIDENCE",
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
  file.path(OUT_DIR, "09_INTEGRATED_EVIDENCE",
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
  file.path(OUT_DIR, "09_INTEGRATED_EVIDENCE",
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
    file.path(OUT_DIR, "10_FIGURES",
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

  ggsave(file.path(OUT_DIR, "10_FIGURES",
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
  file.path(OUT_DIR, "00_INPUT_AUDIT", "RAW_PROCESSING_STATUS.csv")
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
  file.path(OUT_DIR, "05_NAD_TARGETED_RECOVERY",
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
    tolower(as.character(file_type)) %in% c(".mzml", ".mzxml")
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
  "STAGE 1.3.2.2.1 | RAW MS PROCESSING AND NAD-TARGETED METABOLITE RECOVERY",
  paste0("Completed: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  "",
  "SCOPE",
  "- Raw mzML/mzXML files from MSV000087933 and MSV000097345 were discovered locally.",
  "- PLOS_AD_2024 and AD_CSF_PLASMA_2019 were imported as publication/supplement evidence only.",
  "- PLOS and CSF/Plasma supplementary XLSX/DOCX documents were not passed to XCMS.",
  "- Complete local raw files were audited from scan headers and processed with XCMS.",
  "- Figure 1 steady-state, Figure 2 U-13C-Trp tracing and Figure 3 D4-NAM tracing",
  "  from MSV000087933 were kept as separate experiments.",
  "- MSV000097345 chromatographic methods, ion modes, and HIP/CxF filename",
  "  strata were kept separate; CxF meaning remains unresolved pending workbook review.",
  "- Incomplete .part files were excluded.",
  "- Frozen DATA614 Stage 1.3.2.2 evidence was imported only; no previous models refitted.",
  "",
  "RUN COUNTS",
  paste0("Complete raw files discovered: ", n_complete),
  paste0("Incomplete .part files excluded: ", n_partial),
  paste0("XCMS batches completed: ", n_batches),
  paste0("Total grouped XCMS features across batches: ", n_features_total),
  paste0("NAD-pathway feature-target matches: ", nrow(all_candidates)),
  paste0("Public AD evidence inventory rows imported: ",
         if (!is.null(public_evidence$inventory)) nrow(public_evidence$inventory) else 0L),
  paste0("Manifest-verified mzML/mzXML files: ",
         ifelse(is.na(manifest_verified_raw), "not available", manifest_verified_raw)),
  paste0("Manifest-listed files deferred after HTTP 429: ",
         ifelse(is.na(manifest_deferred_429), "not available", manifest_deferred_429)),
  "",
  "DATASET-SPECIFIC NOTES",
  "- MSV000087933 age groups are parsed from Brain-old/Brain-young filenames.",
  "- Published study age labels are 25 months (aged) and 3 months (young); verify",
  "  these labels against the study metadata before final inference.",
  "- Figure 2 tracer targets reflect published [U-13C]Trp labels: Trp M+11,",
  "  kynurenine M+10, 3HAA M+6, NAM M+6 and NAD+ M+6. Tissue-specific",
  "  interpretation is essential; NAD+ M+6 was most clearly reported in liver.",
  "- Figure 3 tracer targets reflect published [2,4,5,6-2H]NAM labels: NAM M+4,",
  "  recycled NAM M+3, NMN M+3, NAD+ M+3 and NADP+ M+3. Time points must be",
  "  mapped manually before any age comparison or kinetic interpretation.",
  "- MSV000097345 group/genotype/age are not inferred from HIP/CxF sample numbers.",
  "  HIP is retained as hippocampus; CxF remains an unresolved filename code until",
  "  the source workbook confirms its anatomical/sample-matrix meaning.",
  "  Fill group as genotype (WT or TgF344_AD) and age_months from the method workbook.",
  "  If more than one age cohort is present, genotype comparisons are stratified by age.",
  "- C18 and HILIC, positive/negative polarity, and HIP/CxF filename strata are",
  "  processed separately. HIP and CxF are not pooled.",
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
  "1. Review RAW_SCAN_HEADER_AUDIT.csv and confirm acquisition polarity.",
  "2. Complete MSV000097345_SAMPLE_METADATA_TEMPLATE.csv (group/genotype/age/sex).",
  "3. Complete timepoint_h for MSV000087933 Figure 3 NAM-tracing samples.",
  "4. Review method workbook sheet exports and confirm sample-to-file mapping.",
  "5. Confirm target m/z candidates using RT standards and/or MS/MS before naming",
  "   a feature as NAD+, NMN, NAM or another specific metabolite.",
  "",
  paste0("Output directory: ", OUT_DIR)
)

writeLines(
  report_lines,
  con = file.path(OUT_DIR, "11_REPORT", "STAGE1_3_2_2_1_FINAL_REPORT.txt"),
  useBytes = TRUE
)

# Run manifest and session information.
write_dt(
  data.table(
    file = list.files(OUT_DIR, recursive = TRUE, full.names = FALSE),
    stage = "Stage1_3_2_2_1_v1.1.0",
    created = as.character(Sys.time())
  ),
  file.path(OUT_DIR, "11_REPORT", "OUTPUT_MANIFEST.csv")
)

capture.output(
  utils::sessionInfo(),
  file = file.path(OUT_DIR, "11_REPORT", "R_SESSION_INFO.txt")
)

log_msg("STAGE 1.3.2.2.1 COMPLETED")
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