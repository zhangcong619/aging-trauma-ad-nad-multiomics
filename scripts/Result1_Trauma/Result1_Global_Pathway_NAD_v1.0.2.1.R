###############################################################################
# RESULT 1 — GLOBAL IMMUNOMETABOLIC PATHWAY DISCOVERY AND NAD+ PRIORITIZATION
# Version: 1.0.2.1
# Date: 2026-11-10
#
# v1.0.2.1 CORRECTIONS
#   - Uses the official PAMPer metabolomics source annotation as the
#     authoritative source for COMP ID, Chemical ID, KEGG, HMDB, PubChem and CAS.
#   - Separates metabolite identity text from pathway annotation text to reduce
#     false-positive pathway/module membership.
#   - Restricts the NAD de novo module to canonical route metabolites and
#     separately labels kynurenine branch metabolites.
#   - Rebuilds PAMPer descriptive summaries with explicit feature-level means,
#     medians and follow-up changes; the 0h baseline is excluded from follow-up
#     priority summaries. PAMPer remains descriptive only, without patient pairing.
#   - Expands exact crosswalk identity checks to all available chemical IDs.
#   - Removes expected many-to-many join warnings and verifies workbook export.
#   - Fixes case normalization: uppercase annotation headers are now retained.
#   - Fixes CR/LF cleanup: literal letters r and n are never removed from labels.
#   - Adds strict feature-label preservation and PAMPer annotation schema/match audits.
#   - Rebuilds all downstream feature annotation, pathway membership, NAD classes,
#     pathway rankings, chemical crosswalk checks, figures and workbook.
#   - Preserves all fitted models; no LMM is refitted.
#
# PURPOSE
#   1) Reuse the already-fitted Result 1 models and matrices.
#   2) Compare multiple predefined metabolic pathways without presuming that
#      NAD+ metabolism is the leading pathway.
#   3) Prioritize pathways using transparent, unweighted evidence criteria.
#   4) Deep-dive into the four NAD-related modules only after global screening.
#
# IMPORTANT: NO REFITTING OF RESULT 1 MODELS
#   - This script reads Result1_model_results.rds and the saved intermediate
#     workspace created by Result1_Resume_From_Section12_v1.0.2.R.
#   - It does NOT call lmer(), lmerTest::lmer(), emmeans(), or refit any model.
#   - It does NOT modify files under @AD8_ROOT@/Result1_R_Analysis.
#   - All outputs are written to a new, independent directory.
#
# ANALYTICAL RULES
#   - COMBAT metabolomics and proteomics: use existing feature-level contrasts
#     versus Field. The HC-versus-Field contrast is excluded from the trauma
#     time-course pathway analysis.
#   - PAMPer proteomics: use existing contrasts versus ED.
#   - PAMPer metabolomics: descriptive only. No patient-level pairing, p-value,
#     q-value, or inferential pathway enrichment is generated.
#   - Raw measurements are never pooled across cohorts or platforms.
#   - Existing Result 1 omnibus p-values are audited. In the current saved
#     Result 1 tables, omnibus F/p fields may be missing; in that case this
#     script uses the already-fitted contrast tables and does not refit models.
#   - Pathway membership is based on exact local annotation matching, curated
#     feature-name patterns, and transparent gene-symbol sets. Unmapped and
#     ambiguous identities remain visible in the outputs.
#   - Pathway-level q-values are exploratory enrichment statistics, not proof
#     of pathway activation, metabolic flux, or causality.
#   - NAD+ concentration, NADH/NAD+ ratio, enzyme activity, and pathway flux
#     are not inferred from protein abundance or indirect metabolites.
#
# RUN
#   source("@AD8_ROOT@/Result1_Global_Pathway_NAD_v1.0.2.1.R",
#          encoding = "UTF-8")
###############################################################################

options(stringsAsFactors = FALSE, scipen = 999)
set.seed(20261110)

# =============================================================================
# 0. USER CONFIGURATION
# =============================================================================

PROJECT_ROOT <- "@AD8_ROOT@"
RESULT1_ROOT <- file.path(PROJECT_ROOT, "Result1_R_Analysis")
DATA_ROOT <- file.path(PROJECT_ROOT, "Data_Organized_By_Dataset_20261110_v2")
STAGE1_ROOT <- file.path(PROJECT_ROOT, "stage1")

WORKSPACE_RDATA <- file.path(
  RESULT1_ROOT, "08_model_objects",
  "Result1_intermediate_workspace_after_LMM.RData"
)
MODEL_RESULTS_RDS <- file.path(
  RESULT1_ROOT, "08_model_objects", "Result1_model_results.rds"
)

# Optional exact path to the Stage 1.2.3.1 chemical identity decisions file.
# Leave NA to discover it recursively under PROJECT_ROOT.
CHEMICAL_CROSSWALK_OVERRIDE <- NA_character_

# Authoritative PAMPer metabolomics sample map. Leave NA to discover it
# recursively under PROJECT_ROOT.
PAMPER_METABOLOMICS_SAMPLE_MAP_OVERRIDE <- NA_character_
PAMPER_METABOLOMICS_SOURCE_ANNOTATION_OVERRIDE <- NA_character_
PAMPER_METABOLOMICS_NO_FLOOR_RDS_OVERRIDE <- NA_character_
PAMPER_METABOLOMICS_UNAMBIGUOUS_RDS_OVERRIDE <- NA_character_

# Optional explicit annotation files. Leave empty to discover local annotation
# tables under DATA_ROOT and STAGE1_ROOT.
ANNOTATION_FILE_OVERRIDES <- character(0)

# New output directory. This is deliberately separate from Result1_R_Analysis.
OUTPUT_ROOT <- file.path(
  PROJECT_ROOT,
  "Result1_Global_Immunometabolic_Pathway_Discovery_v1.0.2.1"
)

AUTO_INSTALL_PACKAGES <- TRUE
SAVE_PNG <- TRUE
SAVE_TIFF <- TRUE
PNG_DPI <- 300
TIFF_DPI <- 600

FEATURE_Q_THRESHOLD <- 0.05
PATHWAY_Q_THRESHOLD <- 0.05
MIN_PATHWAY_FEATURES <- 3L
MIN_BACKGROUND_FEATURES <- 10L

# =============================================================================
# 1. PACKAGES
# =============================================================================

required_packages <- c(
  "readr", "readxl", "dplyr", "tidyr", "stringr", "purrr", "tibble",
  "ggplot2", "openxlsx", "digest"
)

missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages) > 0L && AUTO_INSTALL_PACKAGES) {
  install.packages(missing_packages, repos = "https://cloud.r-project.org")
}
still_missing <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(still_missing) > 0L) {
  stop("Missing required R packages: ", paste(still_missing, collapse = ", "))
}

suppressPackageStartupMessages({
  library(readr)
  library(readxl)
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(purrr)
  library(tibble)
  library(ggplot2)
  library(openxlsx)
  library(digest)
})

# =============================================================================
# 2. OUTPUT FOLDERS, SAFETY CHECKS, AND LOGGING
# =============================================================================

if (!dir.exists(PROJECT_ROOT)) stop("PROJECT_ROOT does not exist: ", PROJECT_ROOT)
if (!dir.exists(RESULT1_ROOT)) stop("Original Result 1 output is missing: ", RESULT1_ROOT)

if (normalizePath(OUTPUT_ROOT, winslash = "/", mustWork = FALSE) ==
    normalizePath(RESULT1_ROOT, winslash = "/", mustWork = FALSE)) {
  stop("OUTPUT_ROOT must never equal the original Result1_R_Analysis directory.")
}

OUT_DIRS <- c(
  "00_logs",
  "01_input_validation",
  "02_feature_registry",
  "03_pathway_membership",
  "04_global_pathway_statistics",
  "05_NAD_prioritization",
  "06_PAMPer_metabolomics_descriptive",
  "07_figures",
  "08_tables",
  "09_reproducibility",
  "10_reports"
)
dir.create(OUTPUT_ROOT, recursive = TRUE, showWarnings = FALSE)
invisible(lapply(
  file.path(OUTPUT_ROOT, OUT_DIRS),
  dir.create, recursive = TRUE, showWarnings = FALSE
))

LOG_FILE <- file.path(OUTPUT_ROOT, "00_logs", "Global_pathway_analysis_log.txt")

log_msg <- function(..., .sep = "") {
  z <- paste0(
    format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " | ",
    paste(..., collapse = .sep)
  )
  cat(z, "\n")
  cat(z, "\n", file = LOG_FILE, append = TRUE)
}

write_csv_safe <- function(x, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  if (is.null(x) || length(x) == 0L) x <- data.frame(note = "No rows available.")
  x <- as.data.frame(x)
  if (ncol(x) == 0L) x <- data.frame(note = "No rows available.")
  readr::write_csv(x, path, na = "")
}

sha256_file <- function(path) {
  if (!file.exists(path)) return(NA_character_)
  digest::digest(file = path, algo = "sha256")
}

normalise_key <- function(x) {
  x <- tolower(trimws(as.character(x)))
  x[is.na(x)] <- ""
  gsub("[^a-z0-9]+", "", x, perl = TRUE)
}

# IMPORTANT: lowercase BEFORE removing non-alphanumeric characters.
# The previous order removed all uppercase letters from headers such as
# BIOCHEMICAL, SUPER PATHWAY, COMP ID, KEGG and HMDB.
normalise_colnames <- function(x) {
  x <- tolower(trimws(as.character(x)))
  x[is.na(x)] <- ""
  gsub("[^a-z0-9]", "", x, perl = TRUE)
}

# Remove actual line breaks/tabs only. perl=TRUE ensures \r and \n are
# interpreted as control characters rather than literal letters r and n.
clean_feature_label <- function(x) {
  x <- as.character(x)
  x[is.na(x)] <- ""
  x <- gsub("[\\r\\n\\t]+", " ", x, perl = TRUE)
  x <- gsub("[[:space:]]+", " ", x, perl = TRUE)
  trimws(x)
}

safe_numeric <- function(x) suppressWarnings(as.numeric(as.character(x)))

read_table_any <- function(path) {
  ext <- tolower(tools::file_ext(path))
  if (ext == "csv") {
    return(as.data.frame(readr::read_csv(
      path,
      col_types = readr::cols(.default = readr::col_character()),
      show_col_types = FALSE, progress = FALSE, name_repair = "minimal"
    )))
  }
  if (ext %in% c("tsv", "txt")) {
    return(as.data.frame(readr::read_tsv(
      path,
      col_types = readr::cols(.default = readr::col_character()),
      show_col_types = FALSE, progress = FALSE, name_repair = "minimal"
    )))
  }
  if (ext %in% c("xlsx", "xls")) {
    return(as.data.frame(readxl::read_excel(path, .name_repair = "minimal")))
  }
  stop("Unsupported table format: ", path)
}

find_col <- function(df, exact = character(), pattern = NULL) {
  nm <- names(df)
  nn <- normalise_colnames(nm)
  ee <- unique(normalise_colnames(exact))
  ee <- ee[nzchar(ee)]
  hit <- which(nzchar(nn) & nn %in% ee)
  if (length(hit)) return(nm[hit[1]])
  if (!is.null(pattern)) {
    hit <- which(nzchar(nn) & grepl(pattern, nn, perl = TRUE))
    if (length(hit)) return(nm[hit[1]])
  }
  NA_character_
}

.column_norm_test <- c(
  BIOCHEMICAL = "biochemical",
  `SUPER PATHWAY` = "superpathway",
  `SUB PATHWAY` = "subpathway",
  `COMP ID` = "compid",
  KEGG = "kegg",
  HMDB = "hmdb"
)
if (!identical(unname(normalise_colnames(names(.column_norm_test))),
               unname(.column_norm_test))) {
  stop("Column-name normalization self-test failed; annotation parsing is unsafe.")
}

log_msg("GLOBAL IMMUNOMETABOLIC PATHWAY DISCOVERY STARTED")
log_msg("PROJECT_ROOT = ", PROJECT_ROOT)
log_msg("RESULT1_ROOT = ", RESULT1_ROOT)
log_msg("OUTPUT_ROOT = ", OUTPUT_ROOT)
log_msg("No original Result 1 files will be written or modified.")

# =============================================================================
# 3. LOAD THE FROZEN RESULT 1 WORKSPACE AND MODEL RESULTS
# =============================================================================

if (!file.exists(WORKSPACE_RDATA)) {
  stop(
    "Saved Result 1 workspace not found: ", WORKSPACE_RDATA,
    "\nPlease ensure Result1_intermediate_workspace_after_LMM.RData exists. ",
    "This script does not refit Result 1 models."
  )
}

analysis_env <- new.env(parent = globalenv())
loaded_objects <- load(WORKSPACE_RDATA, envir = analysis_env)

required_layer_objects <- c("combat_met", "combat_prot", "pamper_met", "pamper_prot")
missing_layer_objects <- required_layer_objects[
  !vapply(required_layer_objects, exists, logical(1), envir = analysis_env,
          inherits = FALSE)
]
if (length(missing_layer_objects)) {
  stop(
    "The saved workspace is missing layer objects: ",
    paste(missing_layer_objects, collapse = ", ")
  )
}

if (file.exists(MODEL_RESULTS_RDS)) {
  model_results <- readRDS(MODEL_RESULTS_RDS)
  model_source <- MODEL_RESULTS_RDS
} else {
  # Fallback to the already-fitted result objects stored in the saved workspace.
  model_results <- list(
    COMBAT_metabolomics = if (exists("combat_met_results", envir = analysis_env)) {
      get("combat_met_results", envir = analysis_env)
    } else NULL,
    COMBAT_proteomics = if (exists("combat_prot_results", envir = analysis_env)) {
      get("combat_prot_results", envir = analysis_env)
    } else NULL,
    PAMPer_proteomics = if (exists("pamper_prot_results", envir = analysis_env)) {
      get("pamper_prot_results", envir = analysis_env)
    } else NULL,
    PAMPer_metabolomics_descriptive = if (exists("pamper_met_descriptive", envir = analysis_env)) {
      get("pamper_met_descriptive", envir = analysis_env)
    } else NULL
  )
  model_source <- "Saved objects in Result1_intermediate_workspace_after_LMM.RData"
}

get_layer_object <- function(object_name, layer_key, dataset, assay) {
  obj <- get(object_name, envir = analysis_env, inherits = FALSE)
  if (is.null(obj$matrix) || is.null(obj$metadata)) {
    stop("Layer object lacks matrix or metadata: ", object_name)
  }
  m <- as.matrix(obj$matrix)
  storage.mode(m) <- "double"
  meta <- as.data.frame(obj$metadata, check.names = FALSE)

  if (is.null(rownames(m)) ||
      identical(as.character(rownames(m)), as.character(seq_len(nrow(m))))) {
    stop("Matrix row names/sample IDs are absent for ", layer_key)
  }
  if (anyDuplicated(rownames(m))) stop("Duplicated matrix sample IDs in ", layer_key)

  if (!"sample_id" %in% names(meta)) {
    if (!is.null(rownames(meta)) &&
        !identical(as.character(rownames(meta)), as.character(seq_len(nrow(meta))))) {
      meta$sample_id <- rownames(meta)
    } else {
      stop("Metadata sample_id is absent for ", layer_key)
    }
  }
  if (!"timepoint" %in% names(meta)) {
    stop("Metadata timepoint is absent for ", layer_key)
  }
  meta$sample_id <- as.character(meta$sample_id)
  meta$timepoint <- as.character(meta$timepoint)
  if (!"subject_id" %in% names(meta)) meta$subject_id <- NA_character_

  idx <- match(rownames(m), meta$sample_id)
  if (anyNA(idx)) {
    stop(
      "Saved matrix/metadata sample alignment is incomplete for ", layer_key,
      ". This script will not align by row order."
    )
  }
  meta <- meta[idx, , drop = FALSE]
  rownames(meta) <- meta$sample_id

  original_ids <- attr(obj$matrix, "original_feature_ids")
  if (is.null(original_ids) || length(original_ids) != ncol(m)) {
    original_ids <- colnames(m)
  }
  if (is.null(colnames(m))) stop("Feature column names absent for ", layer_key)

  data.frame_check <- identical(rownames(m), meta$sample_id)
  if (!data.frame_check) stop("Sample order alignment check failed for ", layer_key)

  list(
    layer = layer_key,
    dataset = dataset,
    assay = assay,
    matrix = m,
    metadata = meta,
    feature_id = as.character(original_ids),
    internal_feature_id = colnames(m)
  )
}

layers <- list(
  COMBAT_metabolomics = get_layer_object("combat_met", "COMBAT_metabolomics", "COMBAT", "metabolomics"),
  COMBAT_proteomics = get_layer_object("combat_prot", "COMBAT_proteomics", "COMBAT", "proteomics"),
  PAMPer_metabolomics = get_layer_object("pamper_met", "PAMPer_metabolomics", "PAMPer", "metabolomics"),
  PAMPer_proteomics = get_layer_object("pamper_prot", "PAMPer_proteomics", "PAMPer", "proteomics")
)

find_project_file <- function(override, exact_basename, fallback_pattern = NULL) {
  if (!is.na(override) && nzchar(override) && file.exists(override)) {
    return(normalizePath(override, winslash = "/", mustWork = TRUE))
  }
  ff <- list.files(
    PROJECT_ROOT, recursive = TRUE, full.names = TRUE,
    pattern = exact_basename, ignore.case = TRUE
  )
  ff <- ff[file.exists(ff)]
  if (!length(ff) && !is.null(fallback_pattern)) {
    ff <- list.files(
      PROJECT_ROOT, recursive = TRUE, full.names = TRUE,
      pattern = fallback_pattern, ignore.case = TRUE
    )
    ff <- ff[file.exists(ff)]
  }
  if (!length(ff)) return(NA_character_)
  hh <- vapply(ff, sha256_file, character(1))
  if (length(unique(hh)) > 1L) {
    stop(
      "Multiple non-identical candidate files found for ", exact_basename,
      ". Please set the corresponding *_OVERRIDE path explicitly:\n",
      paste(ff, collapse = "\n")
    )
  }
  normalizePath(ff[1], winslash = "/", mustWork = TRUE)
}

PAMPER_MET_SAMPLE_MAP_FILE <- find_project_file(
  PAMPER_METABOLOMICS_SAMPLE_MAP_OVERRIDE,
  "PAMPer_processed__PAMPer_metabolomics__sample_map\\.csv$",
  "PAMPer.*metabolomics.*sample.?map\\.csv$"
)
PAMPER_MET_NO_FLOOR_FILE <- find_project_file(
  PAMPER_METABOLOMICS_NO_FLOOR_RDS_OVERRIDE,
  "PAMPer_processed__PAMPer_metabolomics__sensitivity_no_floor_log2\\.rds$",
  "PAMPer.*metabolomics.*no_floor.*\\.rds$"
)
PAMPER_MET_UNAMBIGUOUS_FILE <- find_project_file(
  PAMPER_METABOLOMICS_UNAMBIGUOUS_RDS_OVERRIDE,
  "PAMPer_processed__PAMPer_metabolomics__sensitivity_unambiguous_times_log2\\.rds$",
  "PAMPer.*metabolomics.*unambiguous.*\\.rds$"
)
PAMPER_MET_SOURCE_ANNOTATION_FILE <- find_project_file(
  PAMPER_METABOLOMICS_SOURCE_ANNOTATION_OVERRIDE,
  "PAMPer_processed__PAMPer_metabolomics__source_annotation\\.csv$",
  "PAMPer.*metabolomics.*source.?annotation\\.csv$"
)

pamper_met_sample_map <- NULL
pamper_met_sample_map_audit <- tibble(
  status = "NOT_AVAILABLE",
  sample_map_file = PAMPER_MET_SAMPLE_MAP_FILE,
  note = "Authoritative PAMPer metabolomics sample map was not found."
)
pamper_met_sample_structure_audit <- tibble(
  cohort = character(), timepoint_label = character(), n_samples = integer(),
  n_sensitivity_eligible = integer(), n_ambiguous_token_time = integer(),
  n_missing_time = integer(), n_verified_subject_keys = integer(),
  n_unique_verified_subjects = integer(),
  n_unique_unverified_participant_tokens = integer()
)
pamper_met_pairing_audit <- tibble(
  n_matrix_samples = integer(), n_sample_map_rows = integer(),
  n_matrix_samples_matched = integer(), n_PAMPer_samples = integer(),
  n_verified_subject_keys = integer(), n_unique_verified_subjects = integer(),
  n_repeated_verified_subjects = integer(),
  n_unique_unverified_participant_tokens = integer(),
  n_repeated_unverified_tokens = integer(),
  n_tokens_spanning_multiple_timepoints = integer(),
  pairing_status = character(), interpretation = character()
)
pamper_met_token_audit <- tibble(
  participant_token = character(), n_samples = integer(),
  n_timepoints = integer(), timepoints = character(),
  any_verified_subject_key = logical(), used_for_patient_pairing = logical(),
  interpretation = character()
)

if (!is.na(PAMPER_MET_SAMPLE_MAP_FILE)) {
  smap <- read_table_any(PAMPER_MET_SAMPLE_MAP_FILE)
  required_map_cols <- c("sample_id", "cohort", "timepoint")
  if (!all(required_map_cols %in% names(smap))) {
    stop(
      "PAMPer metabolomics sample map lacks required columns: ",
      paste(setdiff(required_map_cols, names(smap)), collapse = ", ")
    )
  }
  if (anyDuplicated(as.character(smap$sample_id))) {
    stop("Duplicate sample_id values in authoritative PAMPer metabolomics sample map.")
  }

  smap$sample_id <- as.character(smap$sample_id)
  smap$cohort <- as.character(smap$cohort)
  smap$timepoint_numeric <- safe_numeric(smap$timepoint)
  smap$timepoint_label <- dplyr::case_when(
    toupper(smap$cohort) == "HC" ~ "HC",
    !is.na(smap$timepoint_numeric) & smap$timepoint_numeric == 0 ~ "0h",
    !is.na(smap$timepoint_numeric) & smap$timepoint_numeric == 24 ~ "24h",
    !is.na(smap$timepoint_numeric) & smap$timepoint_numeric == 72 ~ "72h",
    TRUE ~ NA_character_
  )

  for (flag_col in c("subject_key_verified", "ambiguous_token_time",
                     "missing_time", "sensitivity_sample_eligible", "is_qc")) {
    if (flag_col %in% names(smap)) {
      smap[[flag_col]] <- tolower(as.character(smap[[flag_col]])) %in%
        c("true", "1", "yes", "y")
    }
  }
  if (!"subject_id" %in% names(smap)) smap$subject_id <- NA_character_
  if (!"participant_token" %in% names(smap)) smap$participant_token <- NA_character_
  if (!"subject_key_verified" %in% names(smap)) smap$subject_key_verified <- FALSE
  if (!"is_qc" %in% names(smap)) smap$is_qc <- FALSE
  if (!"ambiguous_token_time" %in% names(smap)) smap$ambiguous_token_time <- FALSE
  if (!"missing_time" %in% names(smap)) smap$missing_time <- is.na(smap$timepoint_numeric)
  if (!"sensitivity_sample_eligible" %in% names(smap)) {
    smap$sensitivity_sample_eligible <- !smap$ambiguous_token_time & !smap$missing_time
  }

  pamper_matrix_ids <- rownames(layers$PAMPer_metabolomics$matrix)
  map_idx <- match(pamper_matrix_ids, smap$sample_id)
  if (anyNA(map_idx)) {
    stop(
      "Authoritative PAMPer sample map does not cover all matrix samples. ",
      "Unmatched matrix samples: ",
      paste(head(pamper_matrix_ids[is.na(map_idx)], 10), collapse = "; ")
    )
  }
  pamper_met_sample_map <- smap[map_idx, , drop = FALSE]
  rownames(pamper_met_sample_map) <- pamper_met_sample_map$sample_id

  pamper_met_sample_map_audit <- pamper_met_sample_map %>%
    group_by(cohort, timepoint_label) %>%
    summarise(
      n_samples = n(),
      n_sensitivity_eligible = sum(sensitivity_sample_eligible, na.rm = TRUE),
      n_ambiguous_token_time = sum(ambiguous_token_time, na.rm = TRUE),
      n_missing_time = sum(missing_time, na.rm = TRUE),
      n_verified_subject_keys = sum(subject_key_verified & !is.na(subject_id) & nzchar(subject_id), na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(
      status = "AUTHORITATIVE_SAMPLE_MAP_ALIGNED_BY_SAMPLE_ID",
      sample_map_file = PAMPER_MET_SAMPLE_MAP_FILE
    )

  pamper_met_sample_structure_audit <- pamper_met_sample_map %>%
    group_by(cohort, timepoint_label) %>%
    summarise(
      n_samples = n(),
      n_sensitivity_eligible = sum(sensitivity_sample_eligible, na.rm = TRUE),
      n_ambiguous_token_time = sum(ambiguous_token_time, na.rm = TRUE),
      n_missing_time = sum(missing_time, na.rm = TRUE),
      n_verified_subject_keys = sum(subject_key_verified & !is.na(subject_id) & nzchar(subject_id), na.rm = TRUE),
      n_unique_verified_subjects = n_distinct(subject_id[subject_key_verified & !is.na(subject_id) & nzchar(subject_id)]),
      n_unique_unverified_participant_tokens = n_distinct(
        participant_token[!is.na(participant_token) & nzchar(participant_token)]
      ),
      .groups = "drop"
    )

  verified_subjects <- pamper_met_sample_map %>%
    filter(cohort == "PAMPer", subject_key_verified,
           !is.na(subject_id), nzchar(subject_id)) %>%
    count(subject_id, name = "n_samples")

  pamper_met_token_audit <- pamper_met_sample_map %>%
    filter(
      cohort == "PAMPer",
      !is.na(participant_token),
      nzchar(participant_token)
    ) %>%
    group_by(participant_token) %>%
    summarise(
      n_samples = n(),
      n_timepoints = n_distinct(timepoint_label[!is.na(timepoint_label)]),
      timepoints = paste(
        sort(unique(timepoint_label[!is.na(timepoint_label)])),
        collapse = ";"
      ),
      any_verified_subject_key = any(subject_key_verified, na.rm = TRUE),
      used_for_patient_pairing = FALSE,
      interpretation = "Participant token retained for audit only; it is not a verified subject identifier and is not used for pairing.",
      .groups = "drop"
    )

  pamper_met_pairing_audit <- tibble(
    n_matrix_samples = nrow(layers$PAMPer_metabolomics$matrix),
    n_sample_map_rows = nrow(smap),
    n_matrix_samples_matched = length(map_idx) - sum(is.na(map_idx)),
    n_PAMPer_samples = sum(pamper_met_sample_map$cohort == "PAMPer", na.rm = TRUE),
    n_verified_subject_keys = sum(pamper_met_sample_map$cohort == "PAMPer" &
      pamper_met_sample_map$subject_key_verified &
      !is.na(pamper_met_sample_map$subject_id) &
      nzchar(pamper_met_sample_map$subject_id), na.rm = TRUE),
    n_unique_verified_subjects = nrow(verified_subjects),
    n_repeated_verified_subjects = sum(verified_subjects$n_samples > 1L),
    n_unique_unverified_participant_tokens = nrow(pamper_met_token_audit),
    n_repeated_unverified_tokens = sum(pamper_met_token_audit$n_samples > 1L),
    n_tokens_spanning_multiple_timepoints = sum(pamper_met_token_audit$n_timepoints > 1L),
    pairing_status = if (nrow(verified_subjects) > 0L) {
      "VERIFIED_SUBJECT_KEYS_AVAILABLE_REVIEW_REPEATEDNESS"
    } else {
      "NO_VERIFIED_PATIENT_LEVEL_PAIRING"
    },
    interpretation = if (nrow(verified_subjects) > 0L) {
      "Use only explicitly verified subject keys for any future paired sensitivity; this script remains descriptive."
    } else {
      "Group-level descriptive timepoint summaries only; participant_token values are unverified and were not used as patient IDs or longitudinal pairs."
    }
  )

  pamper_tp_count_text <- pamper_met_sample_map %>%
    filter(cohort == "PAMPer", !is.na(timepoint_label)) %>%
    count(timepoint_label) %>%
    arrange(match(timepoint_label, c("0h", "24h", "72h"))) %>%
    mutate(label = paste0(timepoint_label, ":", n)) %>%
    pull(label) %>%
    paste(collapse = "; ")

  log_msg(
    "PAMPer metabolomics sample map aligned: ",
    nrow(pamper_met_sample_map), " samples; PAMPer 0h/24h/72h counts = ",
    pamper_tp_count_text
  )
} else {
  log_msg(
    "WARNING: authoritative PAMPer metabolomics sample map not found. ",
    "PAMPer metabolomics descriptive analyses will be skipped."
  )
}

write_csv_safe(
  pamper_met_sample_map_audit,
  file.path(OUTPUT_ROOT, "01_input_validation",
            "PAMPer_metabolomics_authoritative_sample_map_audit.csv")
)
write_csv_safe(
  pamper_met_sample_structure_audit,
  file.path(OUTPUT_ROOT, "01_input_validation",
            "PAMPer_metabolomics_sample_structure_by_cohort_timepoint.csv")
)
write_csv_safe(
  pamper_met_pairing_audit,
  file.path(OUTPUT_ROOT, "01_input_validation",
            "PAMPer_metabolomics_patient_pairing_status.csv")
)
write_csv_safe(
  pamper_met_token_audit,
  file.path(OUTPUT_ROOT, "01_input_validation",
            "PAMPer_metabolomics_unverified_participant_token_audit.csv")
)

if (is.null(pamper_met_sample_map)) {
  stop(
    "The authoritative PAMPer metabolomics sample map was not found/aligned. ",
    "Set PAMPER_METABOLOMICS_SAMPLE_MAP_OVERRIDE in Section 0 to the exact sample_map.csv path."
  )
}

model_key_map <- c(
  COMBAT_metabolomics = "COMBAT_metabolomics",
  COMBAT_proteomics = "COMBAT_proteomics",
  PAMPer_proteomics = "PAMPer_proteomics"
)

get_model_result <- function(layer_key) {
  model_key <- unname(model_key_map[layer_key])
  if (is.na(model_key) || is.null(model_key)) return(NULL)
  z <- model_results[[model_key]]
  if (is.null(z)) return(NULL)
  z
}

# If the in-memory RDS is missing a contrast table, read the already-written
# Result 1 contrast CSV. This is a read-only fallback; no model is refitted.
contrast_csv_paths <- list(
  COMBAT_metabolomics = file.path(RESULT1_ROOT, "02_COMBAT_metabolomics",
    "COMBAT_metabolomics_LMM_contrasts.csv"),
  COMBAT_proteomics = file.path(RESULT1_ROOT, "03_COMBAT_proteomics",
    "COMBAT_proteomics_LMM_contrasts.csv"),
  PAMPer_proteomics = file.path(RESULT1_ROOT, "04_PAMPer_proteomics",
    "PAMPer_proteomics_LMM_contrasts.csv")
)

model_contrasts <- list()
model_omnibus_audit <- list()

for (layer_key in names(model_key_map)) {
  z <- get_model_result(layer_key)
  con <- if (!is.null(z) && !is.null(z$contrasts)) as.data.frame(z$contrasts) else data.frame()
  if (nrow(con) == 0L && file.exists(contrast_csv_paths[[layer_key]])) {
    con <- read_table_any(contrast_csv_paths[[layer_key]])
    log_msg("Loaded existing contrast CSV fallback for ", layer_key)
  }
  if (nrow(con) == 0L) {
    stop("No saved, already-fitted contrast results available for ", layer_key)
  }

  numeric_cols <- intersect(
    c("estimate", "SE", "df", "lower.CL", "upper.CL", "t.ratio",
      "p.value", "q_BH_global", "q_BH_within_contrast"),
    names(con)
  )
  for (cc in numeric_cols) con[[cc]] <- safe_numeric(con[[cc]])

  required_contrast_cols <- c("contrast", "estimate", "p.value", "feature_id")
  missing_cols <- setdiff(required_contrast_cols, names(con))
  if (length(missing_cols)) {
    stop("Contrast table for ", layer_key, " lacks: ", paste(missing_cols, collapse = ", "))
  }
  if (!"internal_feature_id" %in% names(con)) {
    con$internal_feature_id <- as.character(con$feature_id)
  }
  if (!"reference_timepoint" %in% names(con)) {
    con$reference_timepoint <- if (layer_key == "PAMPer_proteomics") "ED" else "Field"
  }
  if (!"q_BH_within_contrast" %in% names(con) ||
      all(is.na(con$q_BH_within_contrast))) {
    con <- con %>%
      group_by(reference_timepoint, contrast) %>%
      mutate(q_BH_within_contrast = p.adjust(p.value, method = "BH")) %>%
      ungroup()
    attr(con, "q_reconstructed_from_saved_p_values") <- TRUE
  } else {
    attr(con, "q_reconstructed_from_saved_p_values") <- FALSE
  }
  if (!"t.ratio" %in% names(con)) {
    con$t.ratio <- if ("SE" %in% names(con)) con$estimate / con$SE else NA_real_
  }
  con$layer <- layer_key
  con$dataset <- layers[[layer_key]]$dataset
  con$assay <- layers[[layer_key]]$assay
  model_contrasts[[layer_key]] <- con

  omni <- if (!is.null(z) && !is.null(z$omnibus)) as.data.frame(z$omnibus) else data.frame()
  p_nonmissing <- if ("p_timepoint" %in% names(omni)) sum(!is.na(safe_numeric(omni$p_timepoint))) else 0L
  model_omnibus_audit[[layer_key]] <- data.frame(
    layer = layer_key,
    n_omnibus_rows = nrow(omni),
    n_nonmissing_omnibus_p = p_nonmissing,
    omnibus_p_available = p_nonmissing > 0L,
    contrast_rows_available = nrow(con),
    q_within_contrast_reconstructed = isTRUE(attr(con, "q_reconstructed_from_saved_p_values")),
    note = if (p_nonmissing == 0L) {
      "Saved omnibus p-values unavailable; pathway inference uses saved pairwise contrasts only; no refitting"
    } else {
      "Saved omnibus p-values available; primary pathway comparisons still use prespecified stored contrasts"
    },
    stringsAsFactors = FALSE
  )
}

model_omnibus_audit <- bind_rows(model_omnibus_audit)
write_csv_safe(
  model_omnibus_audit,
  file.path(OUTPUT_ROOT, "01_input_validation", "Result1_saved_model_availability_audit.csv")
)

# =============================================================================
# 4. PREPARE FEATURE REGISTRY
# =============================================================================

feature_registry <- purrr::imap_dfr(layers, function(layer, layer_key) {
  data.frame(
    layer = layer_key,
    dataset = layer$dataset,
    assay = layer$assay,
    feature_id = as.character(layer$feature_id),
    internal_feature_id = as.character(layer$internal_feature_id),
    stringsAsFactors = FALSE
  )
}) %>%
  mutate(
    feature_label_clean = clean_feature_label(feature_id),
    feature_key = normalise_key(feature_id),
    internal_key = normalise_key(internal_feature_id),
    cohort = ifelse(dataset == "COMBAT", "COMBAT", "PAMPer")
  )

feature_label_integrity_audit <- feature_registry %>%
  mutate(
    raw_feature_key = normalise_key(feature_id),
    cleaned_feature_key = normalise_key(feature_label_clean),
    label_key_preserved = raw_feature_key == cleaned_feature_key
  ) %>%
  summarise(
    n_features = n(),
    n_labels_preserved = sum(label_key_preserved, na.rm = TRUE),
    n_label_key_mismatches = sum(!label_key_preserved | is.na(label_key_preserved)),
    mismatch_examples = paste(
      head(feature_id[!label_key_preserved | is.na(label_key_preserved)], 10),
      collapse = "; "
    ),
    status = ifelse(
      sum(!label_key_preserved | is.na(label_key_preserved)) == 0L,
      "PASS", "FAIL"
    )
  )
write_csv_safe(
  feature_label_integrity_audit,
  file.path(OUTPUT_ROOT, "01_input_validation", "Feature_label_preservation_audit.csv")
)
if (feature_label_integrity_audit$n_label_key_mismatches[1] > 0L) {
  stop(
    "Feature-label preservation audit failed. No downstream pathway analysis was run. ",
    "See 01_input_validation/Feature_label_preservation_audit.csv"
  )
}

# =============================================================================
# 5. DISCOVER AND READ LOCAL ANNOTATION TABLES
# =============================================================================

annotation_roots <- c(DATA_ROOT, STAGE1_ROOT, PROJECT_ROOT)
annotation_roots <- unique(annotation_roots[dir.exists(annotation_roots)])

if (length(ANNOTATION_FILE_OVERRIDES) > 0L) {
  annotation_files <- ANNOTATION_FILE_OVERRIDES[file.exists(ANNOTATION_FILE_OVERRIDES)]
} else {
  all_tab_files <- unique(unlist(lapply(annotation_roots, function(root) {
    list.files(
      root, recursive = TRUE, full.names = TRUE,
      pattern = "\\.(csv|tsv|txt|xlsx|xls)$", ignore.case = TRUE
    )
  })))
  all_tab_files <- all_tab_files[
    !grepl("Result1_R_Analysis|Result1_Global_Immunometabolic_Pathway_Discovery",
           all_tab_files, ignore.case = TRUE)
  ]
  base_low <- tolower(basename(all_tab_files))
  is_annotation <- grepl(
    "annot|feature|dictionary|crosswalk|metabolomics.*layer|proteome.*layer|protein.*target|target.*map|metabolite.*map",
    base_low
  )
  size_ok <- !is.na(file.info(all_tab_files)$size) & file.info(all_tab_files)$size <= 100 * 1024^2
  annotation_files <- all_tab_files[is_annotation & size_ok]
}

annotation_files <- unique(annotation_files[file.exists(annotation_files)])
write_csv_safe(
  data.frame(
    annotation_file = annotation_files,
    size_bytes = if (length(annotation_files)) file.info(annotation_files)$size else numeric(0),
    sha256 = if (length(annotation_files)) vapply(annotation_files, sha256_file, character(1)) else character(0),
    stringsAsFactors = FALSE
  ),
  file.path(OUTPUT_ROOT, "01_input_validation", "local_annotation_file_inventory.csv")
)

annotation_alias_rows <- list()
annotation_read_log <- list()

for (af in annotation_files) {
  tab <- tryCatch(read_table_any(af), error = function(e) NULL)
  if (is.null(tab) || nrow(tab) == 0L || ncol(tab) < 2L) {
    annotation_read_log[[af]] <- data.frame(
      file = af, status = "READ_FAILED_OR_EMPTY", n_rows = 0L,
      n_columns = 0L, note = "File could not be parsed or was empty"
    )
    next
  }

  cn <- normalise_colnames(names(tab))
  gene_col <- find_col(
    tab,
    exact = c("gene_symbol", "gene", "symbol", "hgnc_symbol", "target_gene_symbol"),
    pattern = "(^gene$|genesymbol|hgncsymbol|targetgenesymbol)"
  )
  accession_col <- find_col(
    tab,
    exact = c("uniprot", "uniprot_id", "accession", "protein_accession", "target_id", "entrez_id"),
    pattern = "(uniprot|accession|entrez|targetid|proteinid)"
  )
  pathway_cols <- names(tab)[grepl(
    "subpathway|superpathway|pathway|metaboliteclass|biochemicalclass|chemicalclass",
    cn
  )]
  label_cols <- names(tab)[grepl(
    "featureid|featurename|metabolite|compound|analyte|target|protein|assay|originalname|displayname|^name$|description|^biochemical$|^feature$",
    cn
  )]
  label_cols <- setdiff(label_cols, pathway_cols)
  if (!length(label_cols)) {
    annotation_read_log[[af]] <- data.frame(
      file = af, status = "NO_LABEL_COLUMN", n_rows = nrow(tab),
      n_columns = ncol(tab), note = "No recognized exact-match label/ID column"
    )
    next
  }

  path_text <- if (length(pathway_cols)) {
    apply(tab[, pathway_cols, drop = FALSE], 1, function(x) {
      x <- unique(trimws(as.character(x)))
      x <- x[!is.na(x) & nzchar(x)]
      paste(x, collapse = "; ")
    })
  } else rep(NA_character_, nrow(tab))

  gene_values <- if (!is.na(gene_col)) as.character(tab[[gene_col]]) else rep(NA_character_, nrow(tab))
  accession_values <- if (!is.na(accession_col)) as.character(tab[[accession_col]]) else rep(NA_character_, nrow(tab))

  comp_id_col <- find_col(tab, exact = c("COMP ID", "COMP_ID", "compid"))
  chemical_id_col <- find_col(tab, exact = c("CHEMICAL ID", "CHEMICAL_ID", "chemicalid"))
  kegg_col <- find_col(tab, exact = c("KEGG", "KEGG ID", "KEGG_ID"))
  hmdb_col <- find_col(tab, exact = c("HMDB", "HMDB ID", "HMDB_ID"))
  pubchem_col <- find_col(tab, exact = c("PUBCHEM", "PUBCHEM CID", "PUBCHEM_CID"))
  cas_col <- find_col(tab, exact = c("CAS", "CAS NUMBER", "CAS_NUMBER"))

  comp_id_values <- if (!is.na(comp_id_col)) as.character(tab[[comp_id_col]]) else rep(NA_character_, nrow(tab))
  chemical_id_values <- if (!is.na(chemical_id_col)) as.character(tab[[chemical_id_col]]) else rep(NA_character_, nrow(tab))
  kegg_values <- if (!is.na(kegg_col)) as.character(tab[[kegg_col]]) else rep(NA_character_, nrow(tab))
  hmdb_values <- if (!is.na(hmdb_col)) as.character(tab[[hmdb_col]]) else rep(NA_character_, nrow(tab))
  pubchem_values <- if (!is.na(pubchem_col)) as.character(tab[[pubchem_col]]) else rep(NA_character_, nrow(tab))
  cas_values <- if (!is.na(cas_col)) as.character(tab[[cas_col]]) else rep(NA_character_, nrow(tab))

  for (lc in label_cols) {
    alias <- trimws(as.character(tab[[lc]]))
    keep <- !is.na(alias) & nzchar(alias)
    if (!any(keep)) next
    annotation_alias_rows[[length(annotation_alias_rows) + 1L]] <- data.frame(
      annotation_alias = alias[keep],
      norm_alias = normalise_key(alias[keep]),
      annotation_gene_symbol = gene_values[keep],
      annotation_accession = accession_values[keep],
      annotation_comp_id = comp_id_values[keep],
      annotation_chemical_id = chemical_id_values[keep],
      annotation_kegg = kegg_values[keep],
      annotation_hmdb = hmdb_values[keep],
      annotation_pubchem = pubchem_values[keep],
      annotation_cas = cas_values[keep],
      annotation_pathway = path_text[keep],
      annotation_source_file = af,
      annotation_source_column = lc,
      stringsAsFactors = FALSE
    )
  }

  annotation_read_log[[af]] <- data.frame(
    file = af, status = "READ_OK", n_rows = nrow(tab),
    n_columns = ncol(tab), note = paste("Label columns:", paste(label_cols, collapse = ";")),
    stringsAsFactors = FALSE
  )
}

annotation_read_log <- bind_rows(annotation_read_log)
write_csv_safe(
  annotation_read_log,
  file.path(OUTPUT_ROOT, "01_input_validation", "annotation_read_log.csv")
)

annotation_alias_long <- if (length(annotation_alias_rows)) {
  bind_rows(annotation_alias_rows) %>%
    filter(!is.na(norm_alias), nzchar(norm_alias))
} else {
  data.frame(
    annotation_alias = character(), norm_alias = character(),
    annotation_gene_symbol = character(), annotation_accession = character(),
    annotation_comp_id = character(), annotation_chemical_id = character(),
    annotation_kegg = character(), annotation_hmdb = character(),
    annotation_pubchem = character(), annotation_cas = character(),
    annotation_pathway = character(), annotation_source_file = character(),
    annotation_source_column = character(), stringsAsFactors = FALSE
  )
}

collapse_unique <- function(x) {
  x <- unique(trimws(as.character(x)))
  x <- x[!is.na(x) & nzchar(x)]
  if (!length(x)) NA_character_ else paste(x, collapse = ";")
}

# Read the official PAMPer metabolomics source annotation separately from the
# broad local annotation inventory. This table is the authoritative source for
# PAMPer biochemical names and chemical identifiers.
pamper_source_annotation_raw <- NULL
pamper_source_annotation_schema <- tibble(
  expected_field = c(
    "BIOCHEMICAL", "SUPER PATHWAY", "SUB PATHWAY", "COMP ID",
    "CHEMICAL ID", "KEGG", "HMDB", "PUBCHEM", "CAS"
  ),
  matched_source_column = NA_character_,
  required_for_identity_and_pathway_audit = TRUE,
  status = "NOT_AVAILABLE"
)
pamper_source_annotation_lookup <- tibble(
  feature_key = character(),
  pamper_source_super_pathway = character(),
  pamper_source_sub_pathway = character(),
  pamper_source_comp_id = character(),
  pamper_source_chemical_id = character(),
  pamper_source_kegg = character(),
  pamper_source_hmdb = character(),
  pamper_source_pubchem = character(),
  pamper_source_cas = character(),
  n_source_annotation_rows = integer()
)
pamper_source_annotation_audit <- tibble(
  status = "NOT_AVAILABLE",
  source_annotation_file = PAMPER_MET_SOURCE_ANNOTATION_FILE,
  n_source_rows = 0L,
  n_unique_biochemical_names = 0L,
  n_duplicate_biochemical_names = 0L,
  note = "Official PAMPer metabolomics source annotation was not found."
)

if (!is.na(PAMPER_MET_SOURCE_ANNOTATION_FILE)) {
  pamper_source_annotation_raw <- read_table_any(PAMPER_MET_SOURCE_ANNOTATION_FILE)
  source_schema_aliases <- list(
    BIOCHEMICAL = c("BIOCHEMICAL", "biochemical", "metabolite", "compound"),
    `SUPER PATHWAY` = c("SUPER PATHWAY", "SUPER_PATHWAY"),
    `SUB PATHWAY` = c("SUB PATHWAY", "SUB_PATHWAY"),
    `COMP ID` = c("COMP ID", "COMP_ID", "COMPID"),
    `CHEMICAL ID` = c("CHEMICAL ID", "CHEMICAL_ID", "CHEMICALID"),
    KEGG = c("KEGG", "KEGG ID", "KEGG_ID"),
    HMDB = c("HMDB", "HMDB ID", "HMDB_ID"),
    PUBCHEM = c("PUBCHEM", "PUBCHEM CID", "PUBCHEM_CID"),
    CAS = c("CAS", "CAS NUMBER", "CAS_NUMBER")
  )
  schema_matched_columns <- vapply(
    source_schema_aliases,
    function(z) find_col(pamper_source_annotation_raw, exact = z),
    character(1)
  )
  pamper_source_annotation_schema <- tibble(
    expected_field = names(source_schema_aliases),
    matched_source_column = unname(schema_matched_columns),
    required_for_identity_and_pathway_audit = TRUE,
    status = ifelse(is.na(schema_matched_columns), "MISSING", "PRESENT")
  )

  biochemical_col <- find_col(
    pamper_source_annotation_raw,
    exact = c("BIOCHEMICAL", "biochemical", "metabolite", "compound")
  )
  if (is.na(biochemical_col)) {
    stop("Official PAMPer source annotation lacks a BIOCHEMICAL/name column.")
  }

  source_annotation_field <- function(df, exact_names) {
    cc <- find_col(df, exact = exact_names)
    if (is.na(cc)) rep(NA_character_, nrow(df)) else as.character(df[[cc]])
  }

  pamper_source_annotation_long <- tibble(
    feature_key = normalise_key(pamper_source_annotation_raw[[biochemical_col]]),
    pamper_source_super_pathway = source_annotation_field(
      pamper_source_annotation_raw, c("SUPER PATHWAY", "SUPER_PATHWAY")
    ),
    pamper_source_sub_pathway = source_annotation_field(
      pamper_source_annotation_raw, c("SUB PATHWAY", "SUB_PATHWAY")
    ),
    pamper_source_comp_id = source_annotation_field(
      pamper_source_annotation_raw, c("COMP ID", "COMP_ID", "COMPID")
    ),
    pamper_source_chemical_id = source_annotation_field(
      pamper_source_annotation_raw, c("CHEMICAL ID", "CHEMICAL_ID", "CHEMICALID")
    ),
    pamper_source_kegg = source_annotation_field(
      pamper_source_annotation_raw, c("KEGG", "KEGG ID", "KEGG_ID")
    ),
    pamper_source_hmdb = source_annotation_field(
      pamper_source_annotation_raw, c("HMDB", "HMDB ID", "HMDB_ID")
    ),
    pamper_source_pubchem = source_annotation_field(
      pamper_source_annotation_raw, c("PUBCHEM", "PUBCHEM CID", "PUBCHEM_CID")
    ),
    pamper_source_cas = source_annotation_field(
      pamper_source_annotation_raw, c("CAS", "CAS NUMBER", "CAS_NUMBER")
    )
  ) %>%
    filter(!is.na(feature_key), nzchar(feature_key))

  pamper_source_annotation_lookup <- pamper_source_annotation_long %>%
    group_by(feature_key) %>%
    summarise(
      across(
        c(pamper_source_super_pathway, pamper_source_sub_pathway,
          pamper_source_comp_id, pamper_source_chemical_id,
          pamper_source_kegg, pamper_source_hmdb,
          pamper_source_pubchem, pamper_source_cas),
        collapse_unique
      ),
      n_source_annotation_rows = n(),
      .groups = "drop"
    )

  duplicate_biochemical <- sum(
    (pamper_source_annotation_lookup$n_source_annotation_rows > 1L),
    na.rm = TRUE
  )
  pamper_source_annotation_audit <- tibble(
    status = "READ_OK",
    source_annotation_file = PAMPER_MET_SOURCE_ANNOTATION_FILE,
    n_source_rows = nrow(pamper_source_annotation_raw),
    n_unique_biochemical_names = nrow(pamper_source_annotation_lookup),
    n_duplicate_biochemical_names = duplicate_biochemical,
    note = if (duplicate_biochemical == 0L) {
      "Unique BIOCHEMICAL names; exact normalized-name matching is available."
    } else {
      "Duplicate BIOCHEMICAL names were retained as collapsed multi-ID records and flagged."
    }
  )
}

write_csv_safe(
  pamper_source_annotation_audit,
  file.path(OUTPUT_ROOT, "01_input_validation",
            "PAMPer_metabolomics_official_source_annotation_audit.csv")
)
write_csv_safe(
  pamper_source_annotation_schema,
  file.path(OUTPUT_ROOT, "01_input_validation",
            "PAMPer_metabolomics_source_annotation_schema_audit.csv")
)

if (nrow(annotation_alias_long)) {
  annotation_lookup <- annotation_alias_long %>%
    group_by(norm_alias) %>%
    summarise(
      annotation_aliases = collapse_unique(annotation_alias),
      annotation_gene_symbols = collapse_unique(annotation_gene_symbol),
      annotation_accessions = collapse_unique(annotation_accession),
      annotation_comp_ids = collapse_unique(annotation_comp_id),
      annotation_chemical_ids = collapse_unique(annotation_chemical_id),
      annotation_kegg_ids = collapse_unique(annotation_kegg),
      annotation_hmdb_ids = collapse_unique(annotation_hmdb),
      annotation_pubchem_ids = collapse_unique(annotation_pubchem),
      annotation_cas_ids = collapse_unique(annotation_cas),
      annotation_pathway = collapse_unique(annotation_pathway),
      annotation_sources = collapse_unique(annotation_source_file),
      .groups = "drop"
    )
} else {
  annotation_lookup <- data.frame(
    norm_alias = character(), annotation_aliases = character(),
    annotation_gene_symbols = character(), annotation_accessions = character(),
    annotation_comp_ids = character(), annotation_chemical_ids = character(),
    annotation_kegg_ids = character(), annotation_hmdb_ids = character(),
    annotation_pubchem_ids = character(), annotation_cas_ids = character(),
    annotation_pathway = character(), annotation_sources = character(),
    stringsAsFactors = FALSE
  )
}

# Exact canonical-name mappings for a small set of key NAD-related proteins.
# These are explicitly labelled as name-based mappings pending accession check.
manual_protein_map <- data.frame(
  pattern = c(
    "nicotinamide phosphoribosyltransferase",
    "nad-dependent protein deacetylase sirtuin-2",
    "adp-ribosyl cyclase/cyclic adp-ribose hydrolase 1",
    "adp-ribosyl cyclase/cyclic adp-ribose hydrolase 2"
  ),
  gene_symbol = c("NAMPT", "SIRT2", "CD38", "BST1"),
  mapping_note = c(
    "Canonical protein name; verify source accession where available",
    "Canonical protein name; verify source accession where available",
    "Canonical protein name maps to CD38; verify source accession",
    "Canonical protein name maps to BST1; verify source accession"
  ),
  stringsAsFactors = FALSE
)

manual_gene_for_label <- function(label) {
  z <- tolower(clean_feature_label(label))
  hit <- which(vapply(manual_protein_map$pattern, function(p) grepl(p, z, fixed = TRUE), logical(1)))
  if (length(hit)) return(manual_protein_map$gene_symbol[hit[1]])
  NA_character_
}

feature_registry <- feature_registry %>%
  mutate(
    annotation_lookup_key = ifelse(nzchar(feature_key), feature_key, internal_key)
  )
ann_idx_feature <- match(feature_registry$feature_key, annotation_lookup$norm_alias)
ann_idx_internal <- match(feature_registry$internal_key, annotation_lookup$norm_alias)
for (field in c(
  "annotation_aliases", "annotation_gene_symbols", "annotation_accessions",
  "annotation_comp_ids", "annotation_chemical_ids", "annotation_kegg_ids",
  "annotation_hmdb_ids", "annotation_pubchem_ids", "annotation_cas_ids",
  "annotation_pathway", "annotation_sources"
)) {
  v_feature <- annotation_lookup[[field]][ann_idx_feature]
  v_internal <- annotation_lookup[[field]][ann_idx_internal]
  feature_registry[[field]] <- ifelse(!is.na(v_feature), v_feature, v_internal)
}

pamper_source_idx <- match(
  feature_registry$feature_key,
  pamper_source_annotation_lookup$feature_key
)
for (field in c(
  "pamper_source_super_pathway", "pamper_source_sub_pathway",
  "pamper_source_comp_id", "pamper_source_chemical_id",
  "pamper_source_kegg", "pamper_source_hmdb",
  "pamper_source_pubchem", "pamper_source_cas",
  "n_source_annotation_rows"
)) {
  if (field %in% names(pamper_source_annotation_lookup)) {
    feature_registry[[field]] <- pamper_source_annotation_lookup[[field]][pamper_source_idx]
  } else {
    feature_registry[[field]] <- NA
  }
}
feature_registry$pamper_source_annotation_status <- dplyr::case_when(
  feature_registry$dataset != "PAMPer" | feature_registry$assay != "metabolomics" ~ "NOT_APPLICABLE",
  is.na(pamper_source_idx) ~ "NO_EXACT_NORMALIZED_BIOCHEMICAL_MATCH",
  !is.na(feature_registry$n_source_annotation_rows) &
    feature_registry$n_source_annotation_rows > 1L ~ "AMBIGUOUS_DUPLICATE_BIOCHEMICAL_NAME",
  TRUE ~ "EXACT_NORMALIZED_BIOCHEMICAL_MATCH"
)

feature_registry <- feature_registry %>%
  mutate(
    annotation_gene_symbol_single = ifelse(
      !is.na(annotation_gene_symbols) & !grepl(";", annotation_gene_symbols),
      annotation_gene_symbols, NA_character_
    ),
    manual_gene_symbol = ifelse(
      assay == "proteomics",
      vapply(feature_label_clean, manual_gene_for_label, character(1)),
      NA_character_
    ),
    source_label_gene_symbol = ifelse(
      assay == "proteomics" & dataset == "COMBAT" &
        grepl("^[A-Z][A-Z0-9-]{1,12}$", feature_label_clean),
      feature_label_clean, NA_character_
    ),
    gene_symbol = case_when(
      !is.na(annotation_gene_symbols) & grepl(";", annotation_gene_symbols) ~ NA_character_,
      !is.na(annotation_gene_symbol_single) ~ annotation_gene_symbol_single,
      !is.na(manual_gene_symbol) ~ manual_gene_symbol,
      !is.na(source_label_gene_symbol) ~ source_label_gene_symbol,
      TRUE ~ NA_character_
    ),
    gene_identity_status = case_when(
      !is.na(annotation_gene_symbols) & grepl(";", annotation_gene_symbols) ~
        "MULTIPLE_LOCAL_ANNOTATION_SYMBOLS_REVIEW",
      !is.na(annotation_gene_symbol_single) ~ "EXACT_LOCAL_ANNOTATION_MATCH",
      !is.na(manual_gene_symbol) ~ "CURATED_CANONICAL_NAME_MATCH_ACCESSION_CHECK_PENDING",
      !is.na(source_label_gene_symbol) ~ "COMBAT_SOURCE_FEATURE_LABEL_LIKELY_GENE_SYMBOL",
      assay == "proteomics" ~ "PROTEIN_GENE_SYMBOL_UNRESOLVED",
      TRUE ~ "NOT_APPLICABLE_METABOLITE"
    ),
    annotation_pathway_text = paste(
      coalesce(as.character(annotation_pathway), ""),
      coalesce(as.character(pamper_source_super_pathway), ""),
      coalesce(as.character(pamper_source_sub_pathway), ""),
      sep = " | "
    ),
    metabolite_identity_text = paste(
      feature_label_clean, coalesce(as.character(annotation_aliases), ""),
      sep = " | "
    ),
    metabolite_identity_text_lower = tolower(metabolite_identity_text),
    metabolite_pathway_text_lower = tolower(paste(
      metabolite_identity_text, annotation_pathway_text, sep = " | "
    )),
    protein_identity_text = paste(
      feature_label_clean, coalesce(as.character(annotation_aliases), ""),
      coalesce(as.character(gene_symbol), ""), sep = " | "
    ),
    protein_identity_text_lower = tolower(protein_identity_text),
    protein_pathway_text_lower = tolower(paste(
      protein_identity_text, annotation_pathway_text, sep = " | "
    )),
    search_text = paste(
      metabolite_identity_text, annotation_pathway_text, protein_identity_text,
      coalesce(as.character(annotation_comp_ids), ""),
      coalesce(as.character(annotation_chemical_ids), ""),
      coalesce(as.character(annotation_kegg_ids), ""),
      coalesce(as.character(annotation_hmdb_ids), ""),
      coalesce(as.character(annotation_pubchem_ids), ""),
      coalesce(as.character(annotation_cas_ids), ""),
      sep = " | "
    ),
    search_text_lower = tolower(search_text)
  )

pamper_source_annotation_matrix_coverage <- feature_registry %>%
  filter(layer == "PAMPer_metabolomics") %>%
  summarise(
    n_primary_matrix_features = n(),
    n_exact_source_annotation_matches = sum(
      pamper_source_annotation_status == "EXACT_NORMALIZED_BIOCHEMICAL_MATCH",
      na.rm = TRUE
    ),
    n_duplicate_name_matches = sum(
      pamper_source_annotation_status == "AMBIGUOUS_DUPLICATE_BIOCHEMICAL_NAME",
      na.rm = TRUE
    ),
    n_unmatched_matrix_features = sum(
      pamper_source_annotation_status == "NO_EXACT_NORMALIZED_BIOCHEMICAL_MATCH",
      na.rm = TRUE
    ),
    n_features_with_comp_id = sum(!is.na(pamper_source_comp_id) & nzchar(pamper_source_comp_id), na.rm = TRUE),
    n_features_with_chemical_id = sum(!is.na(pamper_source_chemical_id) & nzchar(pamper_source_chemical_id), na.rm = TRUE),
    n_features_with_kegg = sum(!is.na(pamper_source_kegg) & nzchar(pamper_source_kegg), na.rm = TRUE),
    n_features_with_hmdb = sum(!is.na(pamper_source_hmdb) & nzchar(pamper_source_hmdb), na.rm = TRUE),
    exact_match_fraction = ifelse(
      n() > 0,
      sum(pamper_source_annotation_status == "EXACT_NORMALIZED_BIOCHEMICAL_MATCH",
          na.rm = TRUE) / n(),
      NA_real_
    )
  )
pamper_source_annotation_unmatched_features <- feature_registry %>%
  filter(
    layer == "PAMPer_metabolomics",
    pamper_source_annotation_status != "EXACT_NORMALIZED_BIOCHEMICAL_MATCH"
  ) %>%
  select(
    feature_id, internal_feature_id, feature_label_clean,
    pamper_source_annotation_status
  )

pamper_source_annotation_audit <- bind_cols(
  pamper_source_annotation_audit[rep(1, nrow(pamper_source_annotation_audit)), , drop = FALSE],
  pamper_source_annotation_matrix_coverage[rep(1, nrow(pamper_source_annotation_audit)), , drop = FALSE]
)

write_csv_safe(
  pamper_source_annotation_audit,
  file.path(OUTPUT_ROOT, "01_input_validation",
            "PAMPer_metabolomics_official_source_annotation_audit.csv")
)
write_csv_safe(
  pamper_source_annotation_matrix_coverage,
  file.path(OUTPUT_ROOT, "01_input_validation",
            "PAMPer_metabolomics_source_annotation_matrix_coverage.csv")
)
write_csv_safe(
  pamper_source_annotation_unmatched_features,
  file.path(OUTPUT_ROOT, "01_input_validation",
            "PAMPer_metabolomics_source_annotation_unmatched_features.csv")
)

if (!is.na(PAMPER_MET_SOURCE_ANNOTATION_FILE)) {
  schema_missing <- pamper_source_annotation_schema %>%
    filter(status != "PRESENT")
  if (nrow(schema_missing) > 0L) {
    stop(
      "PAMPer official source annotation schema is incomplete: ",
      paste(schema_missing$expected_field, collapse = ", "),
      ". See PAMPer_metabolomics_source_annotation_schema_audit.csv"
    )
  }
  if (nrow(pamper_source_annotation_matrix_coverage) != 1L ||
      !is.finite(pamper_source_annotation_matrix_coverage$exact_match_fraction[1]) ||
      pamper_source_annotation_matrix_coverage$exact_match_fraction[1] < 0.95) {
    stop(
      "PAMPer official BIOCHEMICAL-to-matrix matching is below 95%. ",
      "Downstream pathway/NAD results were stopped to prevent incorrect chemical annotation."
    )
  }
  log_msg(
    "PAMPer official source annotation exact match = ",
    pamper_source_annotation_matrix_coverage$n_exact_source_annotation_matches[1],
    "/", pamper_source_annotation_matrix_coverage$n_primary_matrix_features[1],
    " (", round(100 * pamper_source_annotation_matrix_coverage$exact_match_fraction[1], 2), "%)."
  )
}

write_csv_safe(
  feature_registry,
  file.path(OUTPUT_ROOT, "02_feature_registry", "Result1_all_omics_feature_registry_with_annotations.csv")
)

# =============================================================================
# 6. FROZEN GLOBAL PATHWAY SETS (EIGHT PREDEFINED PATHWAY FAMILIES)
# =============================================================================

pathway_ids <- c(
  "P1_NAD_core_metabolism",
  "P2_Glycolysis_pyruvate",
  "P3_TCA_cycle",
  "P4_Tryptophan_kynurenine",
  "P5_Amino_acid_metabolism",
  "P6_Lipid_metabolism",
  "P7_Purine_pyrimidine",
  "P8_Glutathione_redox"
)

pathway_names <- c(
  P1_NAD_core_metabolism = "NAD+ core metabolism",
  P2_Glycolysis_pyruvate = "Glycolysis and pyruvate metabolism",
  P3_TCA_cycle = "TCA cycle",
  P4_Tryptophan_kynurenine = "Tryptophan-kynurenine metabolism",
  P5_Amino_acid_metabolism = "Amino acid metabolism",
  P6_Lipid_metabolism = "Lipid metabolism",
  P7_Purine_pyrimidine = "Purine and pyrimidine metabolism",
  P8_Glutathione_redox = "Glutathione and redox metabolism"
)

pathway_metabolite_patterns <- list(
  P1_NAD_core_metabolism = paste0(
    "nicotinamide|nicotinate|nicotinic acid|nicotinamide riboside|",
    "nicotinamide d-ribonucleotide|nicotinamide mononucleotide|",
    "(^|[^a-z])nmn([^a-z]|$)|(^|[^a-z])nad\\+?([^a-z]|$)|",
    "(^|[^a-z])nadh([^a-z]|$)|1[- ]?methylnicotinamide|",
    "n1-methyl-2-pyridone|trigonelline|quinolinate|quinolinic acid"
  ),
  P2_Glycolysis_pyruvate = paste0(
    "glucose|glucose-6-phosphate|fructose-6-phosphate|",
    "fructose-1,6-bisphosphate|dihydroxyacetone phosphate|",
    "glyceraldehyde-3-phosphate|3-phosphoglycerate|",
    "2-phosphoglycerate|phosphoenolpyruvate|pyruvate|lactate"
  ),
  P3_TCA_cycle = paste0(
    "citrate|cis-aconitate|isocitrate|2-oxoglutarate|alpha-ketoglutarate|",
    "succinate|fumarate|malate|oxaloacetate"
  ),
  P4_Tryptophan_kynurenine = paste0(
    "tryptophan|kynurenine|kynurenate|kynurenic acid|",
    "3-hydroxykynurenine|anthranilate|anthranilic acid|quinolinate|",
    "quinolinic acid|picolinate|3-hydroxyanthranilate|",
    "indole-3-acetate|indole-3-propionate|indole-3-lactate"
  ),
  P5_Amino_acid_metabolism = paste0(
    "glutamine|glutamate|arginine|ornithine|citrulline|aspartate|",
    "asparagine|alanine|serine|glycine|threonine|valine|leucine|",
    "isoleucine|methionine|cysteine|cystine|histidine|lysine|",
    "phenylalanine|tyrosine|proline|taurine"
  ),
  P6_Lipid_metabolism = paste0(
    "fatty acid|acylcarnitine|carnitine|lysophosphatidylcholine|",
    "lysophosphatidylethanolamine|\\blpc\\b|\\blpe\\b|lpc[_ (]|lpe[_ (]|",
    "phosphatidylcholine|phosphatidylethanolamine|sphingomyelin|",
    "ceramide|sphingosine|sphingosine 1-phosphate|triacylglycerol|",
    "diacylglycerol|cholesterol|cholesteryl ester|eicosanoid|prostaglandin"
  ),
  P7_Purine_pyrimidine = paste0(
    "adenosine|adenine|adenosine monophosphate|\\bamp\\b|",
    "inosine|hypoxanthine|xanthine|urate|uric acid|guanosine|guanine|",
    "guanosine monophosphate|\\bgmp\\b|uridine|uracil|cytidine|",
    "cytosine|thymidine|thymine|uridine monophosphate|\\bump\\b|",
    "inosine monophosphate|\\bimp\\b|adenosine diphosphate|\\badp\\b"
  ),
  P8_Glutathione_redox = paste0(
    "glutathione|oxidized glutathione|reduced glutathione|\\bgsh\\b|",
    "\\bgssg\\b|glutamate-cysteine|5-oxoproline|pyroglutamate|",
    "cystine|cysteine|taurine|hypotaurine|methionine sulfoxide"
  )
)

pathway_annotation_patterns <- list(
  P1_NAD_core_metabolism = "nicotinate|nicotinamide|nad metabolism|nad\\+ metabolism",
  P2_Glycolysis_pyruvate = "glycolysis|gluconeogenesis|pyruvate metabolism|carbohydrate metabolism",
  P3_TCA_cycle = "tca cycle|tricarboxylic acid|citric acid cycle",
  P4_Tryptophan_kynurenine = "tryptophan|kynurenine",
  P5_Amino_acid_metabolism = "amino acid metabolism|amino acids",
  P6_Lipid_metabolism = "lipid|fatty acid|phospholipid|sphingolipid|glycerolipid|acylcarnitine|sterol",
  P7_Purine_pyrimidine = "purine|pyrimidine|nucleotide metabolism",
  P8_Glutathione_redox = "glutathione|oxidative stress|redox|antioxidant"
)

pathway_gene_sets <- list(
  P1_NAD_core_metabolism = c(
    "NAMPT", "NMRK1", "NMRK2", "NMNAT1", "NMNAT2", "NMNAT3",
    "NAPRT", "NNMT", "NADSYN1", "QPRT", "HAAO", "AFMID",
    "IDO1", "IDO2", "TDO2", "KMO", "KYNU", "CD38", "BST1",
    paste0("PARP", 1:16), paste0("SIRT", 1:7), "SARM1", "NADK", "NADK2"
  ),
  P2_Glycolysis_pyruvate = c(
    "HK1", "HK2", "GPI", "PFKM", "PFKL", "PFKP", "ALDOA", "ALDOC",
    "TPI1", "GAPDH", "PGK1", "PGAM1", "ENO1", "ENO2", "PKM", "PKLR",
    "LDHA", "LDHB", "PDHA1", "PDHB", "DLAT", "DLD", "PDK1", "PDK2",
    "PDK3", "PDK4", "MPC1", "MPC2", "PCK1", "PCK2", "G6PD"
  ),
  P3_TCA_cycle = c(
    "CS", "ACO2", "IDH1", "IDH2", "IDH3A", "IDH3B", "IDH3G",
    "OGDH", "DLST", "DLD", "SUCLG1", "SUCLG2", "SUCLA2",
    "SDHA", "SDHB", "SDHC", "SDHD", "FH", "MDH2", "MDH1"
  ),
  P4_Tryptophan_kynurenine = c(
    "IDO1", "IDO2", "TDO2", "AFMID", "KMO", "KYNU", "HAAO",
    "QPRT", "AADAT", "ACMSD", "KAT1", "KAT2", "KAT3", "KAT4"
  ),
  P5_Amino_acid_metabolism = c(
    "GLS", "GLS2", "GLUL", "GLUD1", "GOT1", "GOT2", "GPT1", "GPT2",
    "ASNS", "ASS1", "ASL", "ARG1", "ARG2", "NOS2", "CPS1", "OTC",
    "BCAT1", "BCAT2", "BCKDHA", "BCKDHB", "DBT", "DLD", "PHGDH",
    "PSAT1", "PSPH", "SHMT1", "SHMT2", "MAT1A", "MAT2A", "CBS", "CTH"
  ),
  P6_Lipid_metabolism = c(
    "CPT1A", "CPT1B", "CPT2", "ACADVL", "ACADL", "ACADM", "ACADS",
    "HADHA", "HADHB", "ECHS1", "ACOX1", "FASN", "ACACA", "SCD",
    "ELOVL1", "ELOVL6", "LPL", "PLIN2", "PLA2G4A", "LPCAT1", "LPCAT2",
    "PLD1", "PLD2", "DGAT1", "DGAT2", "SPTLC1", "SPTLC2", "CERS2"
  ),
  P7_Purine_pyrimidine = c(
    "ADK", "ADA", "PNP", "NT5E", "ENTPD1", "ENTPD2", "ENTPD3", "ENTPD5",
    "AMPD1", "AMPD2", "AMPD3", "APRT", "HPRT1", "IMPDH1", "IMPDH2",
    "GMPS", "PPAT", "PAICS", "ATIC", "UMPS", "CAD", "DHODH", "TYMS",
    "TK1", "RRM1", "RRM2", "UCK1", "UCK2", "DCK"
  ),
  P8_Glutathione_redox = c(
    "GCLC", "GCLM", "GSS", "GSR", "GPX1", "GPX2", "GPX3", "GPX4",
    "GSTP1", "GSTM1", "GSTM2", "GSTA1", "SOD1", "SOD2", "CAT",
    "PRDX1", "PRDX2", "PRDX3", "PRDX5", "TXN", "TXN2", "TXNRD1",
    "TXNRD2", "NQO1", "NFE2L2", "KEAP1", "HMOX1"
  )
)

pathway_protein_patterns <- list(
  P1_NAD_core_metabolism = "nicotinamide phosphoribosyltransferase|sirtuin|adp-ribosyl cyclase|poly.*adp-ribose|kynureninase|tryptophan 2,3-dioxygenase|indoleamine 2,3-dioxygenase|quinolinate phosphoribosyltransferase",
  P2_Glycolysis_pyruvate = "hexokinase|glucose-6-phosphate isomerase|phosphofructokinase|aldolase|triosephosphate isomerase|glyceraldehyde-3-phosphate dehydrogenase|phosphoglycerate kinase|phosphoglycerate mutase|enolase|pyruvate kinase|lactate dehydrogenase|pyruvate dehydrogenase",
  P3_TCA_cycle = "citrate synthase|aconitate hydratase|isocitrate dehydrogenase|oxoglutarate dehydrogenase|succinate dehydrogenase|fumarate hydratase|malate dehydrogenase",
  P4_Tryptophan_kynurenine = "tryptophan 2,3-dioxygenase|indoleamine 2,3-dioxygenase|kynurenine 3-monooxygenase|kynureninase|3-hydroxyanthranilate 3,4-dioxygenase|kynurenine formamidase|quinolinate phosphoribosyltransferase",
  P5_Amino_acid_metabolism = "glutaminase|glutamine synthetase|glutamate dehydrogenase|aspartate aminotransferase|alanine aminotransferase|arginase|argininosuccinate synthetase|branched-chain aminotransferase|serine hydroxymethyltransferase|cystathionine beta-synthase",
  P6_Lipid_metabolism = "carnitine palmitoyltransferase|acyl-coa dehydrogenase|hydroxyacyl-coa dehydrogenase|fatty acid synthase|acetyl-coa carboxylase|stearoyl-coa desaturase|lipoprotein lipase|phospholipase|sphingomyelinase|ceramide synthase",
  P7_Purine_pyrimidine = "adenosine kinase|adenosine deaminase|purine nucleoside phosphorylase|ecto-5.*nucleotidase|nucleoside triphosphate diphosphohydrolase|inosine monophosphate dehydrogenase|dihydroorotate dehydrogenase|thymidylate synthase",
  P8_Glutathione_redox = "glutamate-cysteine ligase|glutathione synthetase|glutathione reductase|glutathione peroxidase|glutathione s-transferase|superoxide dismutase|catalase|peroxiredoxin|thioredoxin|thioredoxin reductase|heme oxygenase"
)

pathway_membership_rows <- list()
for (i in seq_len(nrow(feature_registry))) {
  fr <- feature_registry[i, , drop = FALSE]
  for (pid in pathway_ids) {
    name_hit <- FALSE
    annotation_hit <- FALSE
    gene_hit <- FALSE
    protein_hit <- FALSE

    if (fr$assay == "metabolomics") {
      name_hit <- grepl(
        pathway_metabolite_patterns[[pid]],
        fr$metabolite_identity_text_lower,
        ignore.case = TRUE, perl = TRUE
      )
      annotation_hit <- grepl(
        pathway_annotation_patterns[[pid]],
        fr$annotation_pathway_text,
        ignore.case = TRUE, perl = TRUE
      )
      is_member <- name_hit || annotation_hit
    } else {
      gene_hit <- !is.na(fr$gene_symbol) &&
        toupper(fr$gene_symbol) %in% pathway_gene_sets[[pid]]
      protein_hit <- grepl(
        pathway_protein_patterns[[pid]],
        fr$protein_identity_text_lower,
        ignore.case = TRUE, perl = TRUE
      )
      annotation_hit <- grepl(
        pathway_annotation_patterns[[pid]],
        fr$annotation_pathway_text,
        ignore.case = TRUE, perl = TRUE
      )
      is_member <- gene_hit || protein_hit || annotation_hit
    }

    if (is_member) {
      membership_basis <- c(
        if (name_hit) "FEATURE_NAME_OR_EXACT_ALIAS",
        if (gene_hit) "GENE_SYMBOL",
        if (protein_hit) "PROTEIN_NAME_OR_ALIAS",
        if (annotation_hit) "LOCAL_OR_OFFICIAL_PATHWAY_ANNOTATION"
      )
      pathway_membership_rows[[length(pathway_membership_rows) + 1L]] <- data.frame(
        layer = fr$layer,
        dataset = fr$dataset,
        assay = fr$assay,
        cohort = fr$cohort,
        pathway_id = pid,
        pathway_name = unname(pathway_names[pid]),
        feature_id = fr$feature_id,
        internal_feature_id = fr$internal_feature_id,
        gene_symbol = fr$gene_symbol,
        annotation_pathway = fr$annotation_pathway,
        official_PAMPer_super_pathway = fr$pamper_source_super_pathway,
        official_PAMPer_sub_pathway = fr$pamper_source_sub_pathway,
        membership_basis = paste(membership_basis, collapse = ";"),
        stringsAsFactors = FALSE
      )
    }
  }
}

pathway_membership <- if (length(pathway_membership_rows)) {
  bind_rows(pathway_membership_rows) %>%
    distinct(layer, pathway_id, internal_feature_id, .keep_all = TRUE)
} else tibble(
  layer = character(), dataset = character(), assay = character(), cohort = character(),
  pathway_id = character(), pathway_name = character(), feature_id = character(),
  internal_feature_id = character(), gene_symbol = character(),
  annotation_pathway = character(), official_PAMPer_super_pathway = character(),
  official_PAMPer_sub_pathway = character(), membership_basis = character()
)

write_csv_safe(
  pathway_membership,
  file.path(OUTPUT_ROOT, "03_pathway_membership", "Global_predefined_pathway_membership.csv")
)

# =============================================================================
# 7. FOUR NAD-RELATED MODULES (SECONDARY, FOCUSED ANALYSIS)
# =============================================================================

nad_module_ids <- c(
  "M1_NAD_salvage_nicotinamide_turnover",
  "M2_Tryptophan_kynurenine_de_novo",
  "M3_NAD_consumption",
  "M4_NAD_redox_mitochondrial_context"
)

nad_module_names <- c(
  M1_NAD_salvage_nicotinamide_turnover = "NAD+ salvage and nicotinamide turnover",
  M2_Tryptophan_kynurenine_de_novo = "Tryptophan-kynurenine de novo NAD+ pathway",
  M3_NAD_consumption = "NAD+ consumption and ADP-ribosylation",
  M4_NAD_redox_mitochondrial_context = "NAD redox and mitochondrial context"
)

nad_module_metabolite_patterns <- list(
  M1_NAD_salvage_nicotinamide_turnover = paste0(
    "nicotinamide|nicotinate|nicotinic acid|nicotinamide riboside|",
    "nicotinamide d-ribonucleotide|nicotinamide mononucleotide|",
    "(^|[^a-z])nmn([^a-z]|$)|(^|[^a-z])nr([^a-z]|$)|",
    "1[- ]?methylnicotinamide|n1-methyl-2-pyridone|",
    "1-methyl-2-pyridone|trigonelline|",
    "(^|[^a-z])nad\\+?([^a-z]|$)|(^|[^a-z])nadh([^a-z]|$)"
  ),
  M2_Tryptophan_kynurenine_de_novo = paste0(
    "tryptophan|n[- ]?formyl[- ]?(l[- ]?)?kynurenine|",
    "3[- ]hydroxykynurenine|3[- ]hydroxyanthranilate|",
    "3[- ]hydroxyanthranilic acid|quinolinate|quinolinic acid"
  ),
  M3_NAD_consumption = paste0(
    "adp-ribose|cyclic adp-ribose|cadpr|poly.*adp-ribose|parylation|",
    "(^|[^a-z])par([^a-z]|$)|(^|[^a-z])nadase([^a-z]|$)"
  ),
  M4_NAD_redox_mitochondrial_context = paste0(
    "(^|[^a-z])nad\\+?([^a-z]|$)|(^|[^a-z])nadh([^a-z]|$)|",
    "(^|[^a-z])nadp\\+?([^a-z]|$)|(^|[^a-z])nadph([^a-z]|$)|",
    "lactate|pyruvate|succinate|malate|fumarate|citrate|",
    "2-oxoglutarate|alpha-ketoglutarate|isocitrate|oxaloacetate"
  )
)

M2_CORE_GENE_SET <- c(
  "IDO1", "IDO2", "TDO2", "AFMID", "KMO", "KYNU", "HAAO", "QPRT", "NADSYN1"
)
M2_BRANCH_GENE_SET <- c("ACMSD", "AADAT")

nad_module_gene_sets <- list(
  M1_NAD_salvage_nicotinamide_turnover = c(
    "NAMPT", "NMRK1", "NMRK2", "NMNAT1", "NMNAT2", "NMNAT3",
    "NAPRT", "NNMT"
  ),
  M2_Tryptophan_kynurenine_de_novo = c(
    M2_CORE_GENE_SET, M2_BRANCH_GENE_SET
  ),
  M3_NAD_consumption = c(
    "CD38", "BST1", paste0("PARP", 1:16), paste0("SIRT", 1:7), "SARM1"
  ),
  M4_NAD_redox_mitochondrial_context = c(
    "GPD1", "POR", "HPGD", "NNT", "NADK", "NADK2",
    "LDHA", "LDHB", "MDH1", "MDH2",
    "IDH1", "IDH2", "IDH3A", "IDH3B", "IDH3G"
  )
)

nad_module_protein_patterns <- list(
  M1_NAD_salvage_nicotinamide_turnover = "nicotinamide phosphoribosyltransferase|nicotinamide riboside kinase|nicotinamide/nicotinate.*adenylyltransferase|nicotinamide n-methyltransferase|nicotinate phosphoribosyltransferase",
  M2_Tryptophan_kynurenine_de_novo = "tryptophan 2,3-dioxygenase|indoleamine 2,3-dioxygenase|kynurenine 3-monooxygenase|kynureninase|3-hydroxyanthranilate 3,4-dioxygenase|quinolinate phosphoribosyltransferase|kynurenine formamidase",
  M3_NAD_consumption = "adp-ribosyl cyclase|cyclic adp-ribose hydrolase|poly.*adp-ribose polymerase|sirtuin|nadase",
  M4_NAD_redox_mitochondrial_context = "glycerol-3-phosphate dehydrogenase.*nad|nadph.*cytochrome p450 reductase|15-hydroxyprostaglandin dehydrogenase|nicotinamide nucleotide transhydrogenase|lactate dehydrogenase|malate dehydrogenase|isocitrate dehydrogenase"
)

# Canonical measured metabolites on the de novo NAD synthesis route.
# Kynurenate, anthranilate, picolinate, xanthurenate and indole metabolites are
# treated as branch/context metabolites, not as core NAD synthesis intermediates.
M2_CORE_METABOLITE_KEYS <- normalise_key(c(
  "tryptophan", "L-tryptophan",
  "N-formylkynurenine", "N-formyl-L-kynurenine",
  "kynurenine",
  "3-hydroxykynurenine",
  "3-hydroxyanthranilate", "3-hydroxyanthranilic acid",
  "quinolinate", "quinolinic acid"
))

nad_membership_rows <- list()
for (i in seq_len(nrow(feature_registry))) {
  fr <- feature_registry[i, , drop = FALSE]
  for (mid in nad_module_ids) {
    gene_hit <- FALSE
    protein_hit <- FALSE
    if (fr$assay == "metabolomics") {
      if (mid == "M2_Tryptophan_kynurenine_de_novo") {
        hit <- normalise_key(fr$feature_label_clean) %in% M2_CORE_METABOLITE_KEYS
      } else {
        hit <- grepl(
          nad_module_metabolite_patterns[[mid]],
          fr$metabolite_identity_text_lower,
          ignore.case = TRUE, perl = TRUE
        )
      }
    } else {
      gene_hit <- !is.na(fr$gene_symbol) &&
        toupper(fr$gene_symbol) %in% nad_module_gene_sets[[mid]]
      protein_hit <- grepl(
        nad_module_protein_patterns[[mid]],
        fr$protein_identity_text_lower,
        ignore.case = TRUE, perl = TRUE
      )
      hit <- gene_hit || protein_hit
    }
    if (isTRUE(hit)) {
      nad_membership_rows[[length(nad_membership_rows) + 1L]] <- data.frame(
        layer = fr$layer,
        dataset = fr$dataset,
        assay = fr$assay,
        cohort = fr$cohort,
        module = mid,
        module_name = unname(nad_module_names[mid]),
        feature_id = fr$feature_id,
        internal_feature_id = fr$internal_feature_id,
        gene_symbol = fr$gene_symbol,
        gene_role = if (
          fr$assay == "proteomics" && mid == "M2_Tryptophan_kynurenine_de_novo" &&
            !is.na(fr$gene_symbol) && toupper(fr$gene_symbol) %in% M2_CORE_GENE_SET
        ) {
          "CORE_DE_NOVO_NAD_ROUTE_ENZYME"
        } else if (
          fr$assay == "proteomics" && mid == "M2_Tryptophan_kynurenine_de_novo" &&
            !is.na(fr$gene_symbol) && toupper(fr$gene_symbol) %in% M2_BRANCH_GENE_SET
        ) {
          "KYNURENINE_BRANCH_ENZYME"
        } else {
          NA_character_
        },
        membership_basis = paste(
          c(
            if (fr$assay == "metabolomics" && mid == "M2_Tryptophan_kynurenine_de_novo") {
              "EXACT_CANONICAL_METABOLITE_NAME"
            },
            if (fr$assay == "metabolomics" && mid != "M2_Tryptophan_kynurenine_de_novo") {
              "CURATED_METABOLITE_NAME_OR_ALIAS_PATTERN"
            },
            if (gene_hit) "GENE_SYMBOL",
            if (protein_hit) "PROTEIN_NAME_OR_ALIAS"
          ),
          collapse = ";"
        ),
        stringsAsFactors = FALSE
      )
    }
  }
}

nad_membership <- if (length(nad_membership_rows)) {
  bind_rows(nad_membership_rows) %>% distinct(layer, module, internal_feature_id, .keep_all = TRUE)
} else tibble(
  layer = character(), dataset = character(), assay = character(), cohort = character(),
  module = character(), module_name = character(), feature_id = character(),
  internal_feature_id = character(), gene_symbol = character(),
  gene_role = character(), membership_basis = character()
)

nad_membership <- nad_membership %>%
  left_join(
    feature_registry %>%
      select(layer, internal_feature_id, feature_label_clean,
             pamper_source_annotation_status),
    by = c("layer", "internal_feature_id")
  ) %>%
  mutate(
    module_feature_role = case_when(
      assay == "proteomics" &
        module == "M2_Tryptophan_kynurenine_de_novo" &
        gene_role == "CORE_DE_NOVO_NAD_ROUTE_ENZYME" ~
        "CORE_DE_NOVO_NAD_ROUTE_ENZYME_PROTEIN_ABUNDANCE_ONLY",
      assay == "proteomics" &
        module == "M2_Tryptophan_kynurenine_de_novo" &
        gene_role == "KYNURENINE_BRANCH_ENZYME" ~
        "KYNURENINE_BRANCH_ENZYME_PROTEIN_ABUNDANCE_ONLY",
      assay == "proteomics" ~ "PROTEIN_ABUNDANCE_ONLY_NOT_ENZYME_ACTIVITY",
      module == "M1_NAD_salvage_nicotinamide_turnover" &
        normalise_key(feature_label_clean) == normalise_key("nicotinamide") ~
        "NICOTINAMIDE_PRECURSOR_OR_TURNOVER_METABOLITE",
      module == "M1_NAD_salvage_nicotinamide_turnover" ~
        "NICOTINAMIDE_OR_NICOTINATE_TURNOVER_ASSOCIATED_METABOLITE",
      module == "M2_Tryptophan_kynurenine_de_novo" ~
        "CANONICAL_DE_NOVO_NAD_PATHWAY_PRECURSOR_OR_INTERMEDIATE",
      module == "M3_NAD_consumption" ~ "NAD_CONSUMPTION_OR_ADPR_RELATED_FEATURE",
      module == "M4_NAD_redox_mitochondrial_context" ~
        "INDIRECT_REDOX_OR_MITOCHONDRIAL_CONTEXT_ONLY",
      TRUE ~ "PATHWAY_ASSOCIATED_FEATURE"
    )
  )

write_csv_safe(
  nad_membership,
  file.path(OUTPUT_ROOT, "05_NAD_prioritization", "NAD_four_module_feature_membership.csv")
)

# Explicit evidence classification. Direct cofactor measurements, precursors,
# canonical de novo intermediates, branch metabolites, protein abundance and
# contextual redox metabolites are kept separate.
NAD_POOL_KEYS <- normalise_key(c("NAD", "NAD+", "NADH"))
NADP_POOL_KEYS <- normalise_key(c("NADP", "NADP+", "NADPH"))
NAD_PRECURSOR_KEYS <- normalise_key(c(
  "nicotinamide", "nicotinate", "nicotinic acid",
  "nicotinamide riboside", "nicotinamide mononucleotide", "NMN",
  "1-methylnicotinamide", "N1-methyl-2-pyridone-5-carboxamide",
  "trigonelline"
))
KYNURENINE_BRANCH_PATTERN <- paste0(
  "kynurenate|kynurenic acid|anthranilate|picolinate|xanthurenate|",
  "indole|serotonin|tryptophan betaine|N-acetylkynurenine"
)

feature_registry <- feature_registry %>%
  mutate(
    feature_name_key = normalise_key(feature_label_clean),
    direct_NAD_pool_measurement = assay == "metabolomics" &
      feature_name_key %in% NAD_POOL_KEYS,
    NADP_redox_cofactor_metabolite = assay == "metabolomics" &
      feature_name_key %in% NADP_POOL_KEYS,
    NAD_precursor_or_turnover_metabolite = assay == "metabolomics" &
      (feature_name_key %in% NAD_PRECURSOR_KEYS |
         grepl("^trigonelline", tolower(feature_label_clean))),
    de_novo_core_metabolite = assay == "metabolomics" &
      feature_name_key %in% M2_CORE_METABOLITE_KEYS,
    kynurenine_branch_metabolite = assay == "metabolomics" &
      grepl(KYNURENINE_BRANCH_PATTERN, tolower(feature_label_clean),
            ignore.case = TRUE, perl = TRUE),
    evidence_class = case_when(
      assay == "proteomics" ~ "PROTEIN_ABUNDANCE_ONLY_NOT_ENZYME_ACTIVITY_OR_NAD_POOL",
      direct_NAD_pool_measurement ~ "DIRECT_NAD_OR_NADH_POOL_METABOLITE",
      NADP_redox_cofactor_metabolite ~ "NADP_REDOX_COFACTOR_METABOLITE_NOT_NAD_PLUS_POOL",
      NAD_precursor_or_turnover_metabolite ~ "NAD_PRECURSOR_OR_TURNOVER_METABOLITE",
      de_novo_core_metabolite ~ "CORE_DE_NOVO_NAD_PATHWAY_PRECURSOR_OR_INTERMEDIATE",
      kynurenine_branch_metabolite ~ "KYNURENINE_OR_TRYPTOPHAN_BRANCH_METABOLITE_NOT_DIRECT_NAD_EVIDENCE",
      grepl("lactate|pyruvate|succinate|malate|fumarate|citrate|2-oxoglutarate|alpha-ketoglutarate",
            tolower(feature_label_clean)) ~
        "INDIRECT_REDOX_OR_MITOCHONDRIAL_CONTEXT_METABOLITE",
      TRUE ~ "PATHWAY_ASSOCIATED_FEATURE"
    ),
    interpretation_caution = case_when(
      direct_NAD_pool_measurement ~
        "Direct NAD/NADH pool measurement; does not measure pathway flux",
      NADP_redox_cofactor_metabolite ~
        "NADP/NADPH redox cofactor; not a direct NAD+ or NADH pool measurement",
      assay == "proteomics" ~
        "Protein abundance only; not enzyme activity, NAD concentration, or flux",
      kynurenine_branch_metabolite ~
        "Kynurenine/tryptophan branch metabolite; not direct evidence of NAD pool or flux",
      de_novo_core_metabolite ~
        "Canonical de novo NAD pathway precursor/intermediate; does not directly quantify NAD pool or flux",
      evidence_class == "INDIRECT_REDOX_OR_MITOCHONDRIAL_CONTEXT_METABOLITE" ~
        "Contextual metabolic proxy; not a direct NAD measurement",
      TRUE ~ "Interpret according to chemical identity and assay"
    )
  )

write_csv_safe(
  feature_registry,
  file.path(OUTPUT_ROOT, "02_feature_registry", "Result1_feature_registry_with_NAD_evidence_class.csv")
)

nad_evidence_class_coverage <- feature_registry %>%
  semi_join(
    nad_membership %>% distinct(layer, internal_feature_id),
    by = c("layer", "internal_feature_id")
  ) %>%
  filter(evidence_class != "PATHWAY_ASSOCIATED_FEATURE") %>%
  group_by(layer, dataset, assay, evidence_class) %>%
  summarise(
    n_features = n_distinct(internal_feature_id),
    feature_labels = collapse_unique(feature_label_clean),
    n_direct_NAD_pool_features = n_distinct(
      internal_feature_id[direct_NAD_pool_measurement]
    ),
    n_NADP_redox_features = n_distinct(
      internal_feature_id[NADP_redox_cofactor_metabolite]
    ),
    .groups = "drop"
  )
write_csv_safe(
  nad_evidence_class_coverage,
  file.path(OUTPUT_ROOT, "05_NAD_prioritization",
            "NAD_evidence_class_coverage_by_omics_layer.csv")
)

nad_evidence_type_registry <- bind_rows(
  feature_registry %>%
    filter(assay == "metabolomics", evidence_class != "PATHWAY_ASSOCIATED_FEATURE"),
  feature_registry %>%
    filter(assay == "proteomics") %>%
    semi_join(
      nad_membership %>% filter(assay == "proteomics") %>%
        distinct(layer, internal_feature_id),
      by = c("layer", "internal_feature_id")
    )
)

nad_evidence_type_counts <- nad_evidence_type_registry %>%
  group_by(layer, dataset, assay) %>%
  summarise(
    n_NAD_related_features = n_distinct(internal_feature_id),
    n_direct_NAD_pool_features = n_distinct(internal_feature_id[direct_NAD_pool_measurement]),
    n_NADP_redox_features = n_distinct(internal_feature_id[NADP_redox_cofactor_metabolite]),
    n_precursor_turnover_features = n_distinct(internal_feature_id[NAD_precursor_or_turnover_metabolite]),
    n_de_novo_core_metabolite_features = n_distinct(internal_feature_id[de_novo_core_metabolite]),
    n_kynurenine_branch_features = n_distinct(internal_feature_id[kynurenine_branch_metabolite]),
    n_indirect_redox_context_features = n_distinct(internal_feature_id[
      evidence_class == "INDIRECT_REDOX_OR_MITOCHONDRIAL_CONTEXT_METABOLITE"
    ]),
    n_protein_abundance_features = if (first(assay) == "proteomics") {
      n_distinct(internal_feature_id)
    } else 0L,
    .groups = "drop"
  )
write_csv_safe(
  nad_evidence_type_counts,
  file.path(OUTPUT_ROOT, "05_NAD_prioritization",
            "NAD_evidence_type_counts_by_omics_layer.csv")
)

# Specific identity audit for NAMPT, SIRT2, CD38, and BST1.
identity_audit <- feature_registry %>%
  filter(
    (!is.na(gene_symbol) & toupper(gene_symbol) %in% c("NAMPT", "SIRT2", "CD38", "BST1")) |
      grepl("nicotinamide phosphoribosyltransferase|sirtuin-2|adp-ribosyl cyclase/cyclic adp-ribose hydrolase [12]",
            feature_label_clean, ignore.case = TRUE)
  ) %>%
  select(
    layer, dataset, assay, feature_id, internal_feature_id,
    gene_symbol, gene_identity_status, annotation_accessions,
    annotation_sources, evidence_class
  )
write_csv_safe(
  identity_audit,
  file.path(OUTPUT_ROOT, "05_NAD_prioritization", "NAD_NAMPT_SIRT2_CD38_BST1_identity_audit.csv")
)

identity_targets <- c(
  "NAMPT", "SIRT2", "CD38", "BST1",
  "PARP1", "PARP2", "SIRT1", "SIRT3", "SARM1"
)
identity_layers <- c("COMBAT_proteomics", "PAMPer_proteomics")
target_identity_audit <- bind_rows(lapply(identity_layers, function(layer_key) {
  bind_rows(lapply(identity_targets, function(target_gene) {
    hit <- feature_registry %>%
      filter(
        layer == layer_key,
        assay == "proteomics",
        !is.na(gene_symbol),
        toupper(gene_symbol) == target_gene
      )
    tibble(
      layer = layer_key,
      target_gene = target_gene,
      n_candidate_features = nrow(hit),
      feature_labels = if (nrow(hit)) paste(unique(hit$feature_label_clean), collapse = ";") else NA_character_,
      source_feature_ids = if (nrow(hit)) paste(unique(hit$feature_id), collapse = ";") else NA_character_,
      accessions = if (nrow(hit)) collapse_unique(hit$annotation_accessions) else NA_character_,
      identity_status = if (nrow(hit) == 0L) {
        "NOT_DETECTED_OR_NOT_MAPPED_IN_THIS_ASSAY"
      } else if (any(hit$gene_identity_status == "EXACT_LOCAL_ANNOTATION_MATCH", na.rm = TRUE)) {
        "SUPPORTED_BY_EXACT_LOCAL_GENE_ANNOTATION"
      } else if (any(grepl("CANONICAL_NAME_MATCH", hit$gene_identity_status), na.rm = TRUE)) {
        "CANONICAL_PROTEIN_NAME_MATCH_ACCESSION_REVIEW_REQUIRED"
      } else {
        "SOURCE_LABEL_OR_OTHER_MAPPING_REQUIRES_REVIEW"
      }
    )
  }))
}))
write_csv_safe(
  target_identity_audit,
  file.path(OUTPUT_ROOT, "05_NAD_prioritization",
            "NAD_target_protein_identity_audit_complete.csv")
)

# =============================================================================
# 8. PREPARE SAVED CONTRAST TABLES FOR GLOBAL PATHWAY ANALYSIS
# =============================================================================

prepare_contrasts <- function(layer_key, con) {
  d <- as.data.frame(con, check.names = FALSE)
  d$estimate <- safe_numeric(d$estimate)
  d$p.value <- safe_numeric(d$p.value)
  d$q_BH_within_contrast <- safe_numeric(d$q_BH_within_contrast)
  d$t.ratio <- safe_numeric(d$t.ratio)
  if (all(is.na(d$t.ratio)) && "SE" %in% names(d)) {
    d$t.ratio <- d$estimate / safe_numeric(d$SE)
  }

  pieces <- strsplit(as.character(d$contrast), " - ", fixed = TRUE)
  d$comparison_timepoint <- vapply(pieces, function(z) {
    if (length(z)) trimws(z[1]) else NA_character_
  }, character(1))

  if (layer_key %in% c("COMBAT_metabolomics", "COMBAT_proteomics")) {
    d <- d %>%
      filter(reference_timepoint == "Field", !is.na(comparison_timepoint),
             comparison_timepoint != "HC", comparison_timepoint != "Field")
  } else if (layer_key == "PAMPer_proteomics") {
    d <- d %>%
      filter(reference_timepoint == "ED", comparison_timepoint %in% c("24h", "72h"))
  }

  d %>%
    filter(
      !is.na(internal_feature_id), nzchar(as.character(internal_feature_id)),
      is.finite(estimate), is.finite(p.value), is.finite(t.ratio)
    ) %>%
    mutate(
      q_BH_within_contrast = ifelse(
        is.na(q_BH_within_contrast),
        ave(p.value, comparison_timepoint, FUN = function(x) p.adjust(x, method = "BH")),
        q_BH_within_contrast
      ),
      cohort = ifelse(grepl("^COMBAT", layer_key), "COMBAT", "PAMPer"),
      layer = layer_key
    )
}

prepared_contrasts <- lapply(names(model_contrasts), function(nm) {
  prepare_contrasts(nm, model_contrasts[[nm]])
})
names(prepared_contrasts) <- names(model_contrasts)
all_prepared_contrasts <- bind_rows(prepared_contrasts)

write_csv_safe(
  all_prepared_contrasts,
  file.path(OUTPUT_ROOT, "04_global_pathway_statistics", "Saved_Result1_post_injury_contrasts_used.csv")
)

# =============================================================================
# 9. GLOBAL PATHWAY COVERAGE AND ENRICHMENT
# =============================================================================

pathway_coverage_by_layer <- bind_rows(lapply(names(layers), function(layer_key) {
  reg <- feature_registry %>% filter(layer == layer_key)
  mem <- pathway_membership %>% filter(layer == layer_key)
  tibble(
    layer = layer_key,
    dataset = first(reg$dataset),
    assay = first(reg$assay),
    cohort = first(reg$cohort),
    n_features_total = nrow(reg),
    n_features_mapped_to_any_pathway = n_distinct(mem$internal_feature_id),
    mapping_fraction = ifelse(nrow(reg) > 0,
      n_distinct(mem$internal_feature_id) / nrow(reg), NA_real_),
    n_features_unmapped = nrow(reg) - n_distinct(mem$internal_feature_id)
  )
}))

coverage_detail <- bind_rows(lapply(names(layers), function(layer_key) {
  reg <- feature_registry %>% filter(layer == layer_key)
  mem <- pathway_membership %>% filter(layer == layer_key)
  bind_rows(lapply(pathway_ids, function(pid) {
    n_mem <- n_distinct(mem$internal_feature_id[mem$pathway_id == pid])
    tibble(
      layer = layer_key,
      dataset = first(reg$dataset),
      assay = first(reg$assay),
      pathway_id = pid,
      pathway_name = unname(pathway_names[pid]),
      n_features_total = nrow(reg),
      n_features_in_pathway = n_mem,
      pathway_coverage_fraction = ifelse(nrow(reg) > 0, n_mem / nrow(reg), NA_real_)
    )
  }))
}))

write_csv_safe(
  pathway_coverage_by_layer,
  file.path(OUTPUT_ROOT, "03_pathway_membership", "Global_pathway_mapping_coverage_by_layer.csv")
)
write_csv_safe(
  coverage_detail,
  file.path(OUTPUT_ROOT, "03_pathway_membership", "Global_pathway_feature_counts_by_pathway_and_layer.csv")
)

run_pathway_enrichment_for_layer <- function(layer_key, contrast_data) {
  mem <- pathway_membership %>% filter(layer == layer_key)
  if (nrow(contrast_data) == 0L) return(data.frame())

  out <- list()
  contrast_names <- unique(contrast_data$comparison_timepoint)
  for (tp in contrast_names) {
    d <- contrast_data %>% filter(comparison_timepoint == tp) %>%
      distinct(internal_feature_id, .keep_all = TRUE)
    d <- d %>% filter(is.finite(t.ratio), is.finite(p.value))
    if (nrow(d) < (MIN_PATHWAY_FEATURES + MIN_BACKGROUND_FEATURES)) next

    for (pid in pathway_ids) {
      ids <- unique(mem$internal_feature_id[mem$pathway_id == pid])
      in_path <- d$internal_feature_id %in% ids
      n_in <- sum(in_path)
      n_out <- sum(!in_path)
      if (n_in < MIN_PATHWAY_FEATURES || n_out < MIN_BACKGROUND_FEATURES) {
        out[[length(out) + 1L]] <- tibble(
          layer = layer_key,
          cohort = ifelse(grepl("^COMBAT", layer_key), "COMBAT", "PAMPer"),
          dataset = ifelse(grepl("^COMBAT", layer_key), "COMBAT", "PAMPer"),
          assay = ifelse(grepl("metabolomics", layer_key), "metabolomics", "proteomics"),
          comparison_timepoint = tp,
          pathway_id = pid,
          pathway_name = unname(pathway_names[pid]),
          n_universe = nrow(d),
          n_pathway = n_in,
          n_background = n_out,
          n_pathway_q05 = NA_integer_,
          median_abs_t_pathway = if (n_in > 0) median(abs(d$t.ratio[in_path]), na.rm = TRUE) else NA_real_,
          median_abs_t_background = if (n_out > 0) median(abs(d$t.ratio[!in_path]), na.rm = TRUE) else NA_real_,
          median_effect = if (n_in > 0) median(d$estimate[in_path], na.rm = TRUE) else NA_real_,
          prop_positive_effect = if (n_in > 0) mean(d$estimate[in_path] > 0, na.rm = TRUE) else NA_real_,
          prop_negative_effect = if (n_in > 0) mean(d$estimate[in_path] < 0, na.rm = TRUE) else NA_real_,
          direction_coherence = NA_real_,
          p_rank_enrichment = NA_real_,
          p_ORA = NA_real_,
          status = "NOT_TESTED_LOW_PATHWAY_OR_BACKGROUND_COVERAGE"
        )
        next
      }

      p_rank <- tryCatch(
        suppressWarnings(wilcox.test(
          abs(d$t.ratio[in_path]), abs(d$t.ratio[!in_path]),
          alternative = "greater", exact = FALSE
        )$p.value),
        error = function(e) NA_real_
      )

      sig <- !is.na(d$q_BH_within_contrast) & d$q_BH_within_contrast < FEATURE_Q_THRESHOLD
      a <- sum(in_path & sig)
      b <- sum(in_path & !sig)
      cc <- sum(!in_path & sig)
      dd <- sum(!in_path & !sig)
      p_ora <- tryCatch(
        fisher.test(matrix(c(a, b, cc, dd), nrow = 2, byrow = TRUE),
                    alternative = "greater")$p.value,
        error = function(e) NA_real_
      )

      pos_prop <- mean(d$estimate[in_path] > 0, na.rm = TRUE)
      neg_prop <- mean(d$estimate[in_path] < 0, na.rm = TRUE)

      out[[length(out) + 1L]] <- tibble(
        layer = layer_key,
        cohort = ifelse(grepl("^COMBAT", layer_key), "COMBAT", "PAMPer"),
        dataset = ifelse(grepl("^COMBAT", layer_key), "COMBAT", "PAMPer"),
        assay = ifelse(grepl("metabolomics", layer_key), "metabolomics", "proteomics"),
        comparison_timepoint = tp,
        pathway_id = pid,
        pathway_name = unname(pathway_names[pid]),
        n_universe = nrow(d),
        n_pathway = n_in,
        n_background = n_out,
        n_pathway_q05 = a,
        median_abs_t_pathway = median(abs(d$t.ratio[in_path]), na.rm = TRUE),
        median_abs_t_background = median(abs(d$t.ratio[!in_path]), na.rm = TRUE),
        median_effect = median(d$estimate[in_path], na.rm = TRUE),
        prop_positive_effect = pos_prop,
        prop_negative_effect = neg_prop,
        direction_coherence = max(pos_prop, neg_prop, na.rm = TRUE),
        p_rank_enrichment = p_rank,
        p_ORA = p_ora,
        status = "TESTED"
      )
    }
  }

  res <- bind_rows(out)
  if (nrow(res)) {
    res <- res %>%
      group_by(layer) %>%
      mutate(
        q_rank_enrichment_BH = p.adjust(p_rank_enrichment, method = "BH"),
        q_ORA_BH = p.adjust(p_ORA, method = "BH")
      ) %>%
      ungroup()
  }
  res
}

pathway_stats <- bind_rows(lapply(names(prepared_contrasts), function(layer_key) {
  run_pathway_enrichment_for_layer(layer_key, prepared_contrasts[[layer_key]])
}))

write_csv_safe(
  pathway_stats,
  file.path(OUTPUT_ROOT, "04_global_pathway_statistics", "Global_pathway_enrichment_by_layer_and_timepoint.csv")
)

# =============================================================================
# 10. PAMPer METABOLOMICS DESCRIPTIVE PATHWAY SUPPORT — NO INFERENCE
# =============================================================================

pamper_met <- layers$PAMPer_metabolomics
pamper_met_membership <- pathway_membership %>% filter(layer == "PAMPer_metabolomics")
pamper_nad_membership <- nad_membership %>% filter(layer == "PAMPer_metabolomics")

pamper_met_desc_feature <- tibble(
  internal_feature_id = character(), timepoint = character(),
  mean_feature_z = double(), descriptive_delta_z_vs_0h = double()
)
pamper_met_desc_pathway <- tibble(
  pathway_id = character(), pathway_name = character(), timepoint = character(),
  mean_descriptive_delta_z_vs_0h = double()
)
pamper_met_desc_module <- tibble(
  module = character(), module_name = character(), timepoint = character(),
  mean_descriptive_delta_z_vs_0h = double()
)
pamper_met_desc_no_floor <- tibble()
pamper_met_desc_unambiguous <- tibble()
pamper_met_sensitivity_comparison <- tibble()

compute_pamper_met_descriptive <- function(matrix_in, sample_map_in,
                                           selected_ids, analysis_label,
                                           use_unambiguous_only = FALSE) {
  m <- as.matrix(matrix_in)
  if (is.null(rownames(m)) || is.null(colnames(m))) {
    stop("PAMPer metabolomics matrix requires sample and feature IDs: ", analysis_label)
  }
  if (anyDuplicated(rownames(m)) || anyDuplicated(colnames(m))) {
    stop("Duplicated sample or feature IDs in PAMPer matrix: ", analysis_label)
  }

  selected <- intersect(selected_ids, colnames(m))
  if (!length(selected)) return(tibble())

  idx <- match(rownames(m), sample_map_in$sample_id)
  if (anyNA(idx)) {
    stop("PAMPer matrix/sample map mismatch in descriptive analysis: ", analysis_label)
  }
  md <- sample_map_in[idx, , drop = FALSE]
  rownames(md) <- md$sample_id

  keep <- md$cohort == "PAMPer" &
    md$timepoint_label %in% c("0h", "24h", "72h") &
    !md$is_qc
  if (use_unambiguous_only) {
    keep <- keep & md$sensitivity_sample_eligible
  }
  if (!any(keep)) return(tibble())

  sample_ids <- rownames(m)[keep]
  mm <- m[sample_ids, selected, drop = FALSE]

  long <- as.data.frame(mm, check.names = FALSE) %>%
    tibble::rownames_to_column("sample_id") %>%
    tidyr::pivot_longer(
      cols = all_of(selected),
      names_to = "internal_feature_id",
      values_to = "value"
    ) %>%
    left_join(
      md %>% select(sample_id, cohort, timepoint_label),
      by = "sample_id"
    ) %>%
    filter(cohort == "PAMPer", !is.na(timepoint_label), is.finite(value)) %>%
    group_by(internal_feature_id) %>%
    mutate(
      feature_sd = sd(value, na.rm = TRUE),
      feature_mean = mean(value, na.rm = TRUE),
      feature_z = ifelse(
        is.finite(feature_sd) & feature_sd > 0,
        (value - feature_mean) / feature_sd,
        NA_real_
      )
    ) %>%
    ungroup()

  feature_summary <- long %>%
    group_by(internal_feature_id, timepoint = timepoint_label) %>%
    summarise(
      n_samples = n(),
      mean_value_analysis_scale = mean(value, na.rm = TRUE),
      median_value_analysis_scale = median(value, na.rm = TRUE),
      mean_feature_z = mean(feature_z, na.rm = TRUE),
      median_feature_z = median(feature_z, na.rm = TRUE),
      .groups = "drop"
    )

  baseline <- feature_summary %>%
    filter(timepoint == "0h") %>%
    select(
      internal_feature_id,
      baseline_mean_feature_z = mean_feature_z,
      baseline_median_feature_z = median_feature_z
    )

  feature_summary %>%
    left_join(baseline, by = "internal_feature_id") %>%
    mutate(
      delta_mean_feature_z_vs_0h = mean_feature_z - baseline_mean_feature_z,
      delta_median_feature_z_vs_0h = median_feature_z - baseline_median_feature_z,
      # Backward-compatible names retained for downstream tables.
      descriptive_delta_z_vs_0h = delta_mean_feature_z_vs_0h,
      descriptive_median_delta_z_vs_0h = delta_median_feature_z_vs_0h,
      cohort = "PAMPer",
      sample_eligibility = ifelse(
        use_unambiguous_only,
        "KNOWN_TIMEPOINT_AND_SAMPLE_MAP_SENSITIVITY_ELIGIBLE",
        "KNOWN_TIMEPOINT_GROUP_LEVEL_DESCRIPTIVE_ONLY"
      ),
      analysis_label = analysis_label,
      inference_status = "DESCRIPTIVE_ONLY_NO_VERIFIED_PATIENT_LEVEL_PAIRING",
      comparison_note = paste(
        "Unpaired group-level descriptive contrast; participant identity is not verified;",
        "no patient-level pairing, inferential test, p-value, or q-value."
      )
    )
}

summarise_pamper_membership <- function(feature_summary, membership_map,
                                        id_col, name_col, grouping_label) {
  if (nrow(feature_summary) == 0L || nrow(membership_map) == 0L) {
    return(tibble())
  }
  map <- membership_map %>%
    transmute(
      internal_feature_id,
      group_id = .data[[id_col]],
      group_name = .data[[name_col]]
    ) %>%
    distinct()
  desc_long <- merge(
    as.data.frame(feature_summary),
    as.data.frame(map),
    by = "internal_feature_id",
    all = FALSE,
    sort = FALSE
  )
  desc_long %>%
    group_by(group_id, group_name, timepoint) %>%
    summarise(
      n_features = n_distinct(internal_feature_id),
      n_features_with_nonmissing_delta = n_distinct(
        internal_feature_id[is.finite(delta_mean_feature_z_vs_0h)]
      ),
      mean_of_feature_mean_z = mean(mean_feature_z, na.rm = TRUE),
      median_of_feature_mean_z = median(mean_feature_z, na.rm = TRUE),
      # Backward-compatible aliases; both summarize feature-level mean z-scores.
      mean_feature_z = mean(mean_feature_z, na.rm = TRUE),
      median_feature_z = median(mean_feature_z, na.rm = TRUE),
      mean_of_feature_medians_z = mean(median_feature_z, na.rm = TRUE),
      median_of_feature_medians_z = median(median_feature_z, na.rm = TRUE),
      mean_descriptive_delta_z_vs_0h = mean(delta_mean_feature_z_vs_0h, na.rm = TRUE),
      median_descriptive_delta_z_vs_0h = median(delta_mean_feature_z_vs_0h, na.rm = TRUE),
      mean_descriptive_median_delta_z_vs_0h = mean(delta_median_feature_z_vs_0h, na.rm = TRUE),
      median_descriptive_median_delta_z_vs_0h = median(delta_median_feature_z_vs_0h, na.rm = TRUE),
      prop_features_positive_delta = mean(delta_mean_feature_z_vs_0h > 0, na.rm = TRUE),
      prop_features_negative_delta = mean(delta_mean_feature_z_vs_0h < 0, na.rm = TRUE),
      inference_status = "DESCRIPTIVE_ONLY_NO_VERIFIED_PATIENT_LEVEL_PAIRING",
      .groups = "drop"
    ) %>%
    mutate(grouping_type = grouping_label)
}

if (!is.null(pamper_met_sample_map)) {
  selected_ids <- unique(c(
    pamper_met_membership$internal_feature_id,
    pamper_nad_membership$internal_feature_id
  ))
  selected_ids <- intersect(selected_ids, colnames(pamper_met$matrix))

  if (length(selected_ids) > 0L) {
    pamper_met_desc_feature <- compute_pamper_met_descriptive(
      pamper_met$matrix, pamper_met_sample_map, selected_ids,
      analysis_label = "PRIMARY_884_FEATURE_MATRIX",
      use_unambiguous_only = FALSE
    )

    if (nrow(pamper_met_membership)) {
      pathway_summary_tmp <- summarise_pamper_membership(
        pamper_met_desc_feature,
        pamper_met_membership,
        id_col = "pathway_id",
        name_col = "pathway_name",
        grouping_label = "GLOBAL_PATHWAY"
      )
      pamper_met_desc_pathway <- pathway_summary_tmp %>%
        rename(pathway_id = group_id, pathway_name = group_name) %>%
        select(-grouping_type)
    }

    if (nrow(pamper_nad_membership)) {
      module_summary_tmp <- summarise_pamper_membership(
        pamper_met_desc_feature,
        pamper_nad_membership,
        id_col = "module",
        name_col = "module_name",
        grouping_label = "NAD_MODULE"
      )
      pamper_met_desc_module <- module_summary_tmp %>%
        rename(module = group_id, module_name = group_name) %>%
        select(-grouping_type)
    }

    # Sensitivity 1: remove features with strong minimum-value pile-up.
    if (!is.na(PAMPER_MET_NO_FLOOR_FILE) && file.exists(PAMPER_MET_NO_FLOOR_FILE)) {
      no_floor_matrix <- readRDS(PAMPER_MET_NO_FLOOR_FILE)
      pamper_met_desc_no_floor <- compute_pamper_met_descriptive(
        no_floor_matrix, pamper_met_sample_map, selected_ids,
        analysis_label = "SENSITIVITY_NO_FLOOR_LOG2_MATRIX",
        use_unambiguous_only = FALSE
      )
    }

    # Sensitivity 2: exclude samples with ambiguous token/time or missing time.
    if (!is.na(PAMPER_MET_UNAMBIGUOUS_FILE) && file.exists(PAMPER_MET_UNAMBIGUOUS_FILE)) {
      unambiguous_matrix <- readRDS(PAMPER_MET_UNAMBIGUOUS_FILE)
      pamper_met_desc_unambiguous <- compute_pamper_met_descriptive(
        unambiguous_matrix, pamper_met_sample_map, selected_ids,
        analysis_label = "SENSITIVITY_UNAMBIGUOUS_TIMEPOINT_MATRIX",
        use_unambiguous_only = TRUE
      )
    }

    sensitivity_tables <- list()
    if (nrow(pamper_met_desc_feature)) {
      sensitivity_tables$primary <- pamper_met_desc_feature %>%
        select(internal_feature_id, timepoint,
               primary_delta_z_vs_0h = descriptive_delta_z_vs_0h)
    }
    if (nrow(pamper_met_desc_no_floor)) {
      sensitivity_tables$no_floor <- pamper_met_desc_no_floor %>%
        select(internal_feature_id, timepoint,
               no_floor_delta_z_vs_0h = descriptive_delta_z_vs_0h)
    }
    if (nrow(pamper_met_desc_unambiguous)) {
      sensitivity_tables$unambiguous <- pamper_met_desc_unambiguous %>%
        select(internal_feature_id, timepoint,
               unambiguous_delta_z_vs_0h = descriptive_delta_z_vs_0h)
    }
    if (length(sensitivity_tables)) {
      pamper_met_sensitivity_comparison <- reduce(
        sensitivity_tables, full_join,
        by = c("internal_feature_id", "timepoint")
      )
      if (!"no_floor_delta_z_vs_0h" %in% names(pamper_met_sensitivity_comparison)) {
        pamper_met_sensitivity_comparison$no_floor_delta_z_vs_0h <- NA_real_
      }
      if (!"unambiguous_delta_z_vs_0h" %in% names(pamper_met_sensitivity_comparison)) {
        pamper_met_sensitivity_comparison$unambiguous_delta_z_vs_0h <- NA_real_
      }
      pamper_met_sensitivity_comparison <- pamper_met_sensitivity_comparison %>%
        mutate(
          no_floor_matrix_available = !is.na(no_floor_delta_z_vs_0h),
          unambiguous_matrix_available = !is.na(unambiguous_delta_z_vs_0h),
          no_floor_direction_agreement = ifelse(
            is.finite(primary_delta_z_vs_0h) & is.finite(no_floor_delta_z_vs_0h),
            sign(primary_delta_z_vs_0h) == sign(no_floor_delta_z_vs_0h), NA
          ),
          unambiguous_direction_agreement = ifelse(
            is.finite(primary_delta_z_vs_0h) & is.finite(unambiguous_delta_z_vs_0h),
            sign(primary_delta_z_vs_0h) == sign(unambiguous_delta_z_vs_0h), NA
          )
        )
    }
  } else {
    log_msg("PAMPer metabolomics descriptive analysis skipped: no pathway/NAD features were mapped to the primary matrix.")
  }
} else {
  log_msg(
    "PAMPer metabolomics descriptive analysis skipped: authoritative sample map unavailable."
  )
}

if (nrow(pamper_met_desc_feature) == 0L) {
  stop(
    "PAMPer metabolomics descriptive table is empty. Check feature-name mapping, ",
    "the primary matrix, and the authoritative sample map before proceeding."
  )
}

write_csv_safe(
  pamper_met_desc_feature,
  file.path(OUTPUT_ROOT, "06_PAMPer_metabolomics_descriptive",
            "PAMPer_metabolite_feature_descriptive_timepoint_profiles.csv")
)
write_csv_safe(
  pamper_met_desc_pathway,
  file.path(OUTPUT_ROOT, "06_PAMPer_metabolomics_descriptive",
            "PAMPer_metabolomics_global_pathway_descriptive_support.csv")
)
write_csv_safe(
  pamper_met_desc_module,
  file.path(OUTPUT_ROOT, "06_PAMPer_metabolomics_descriptive",
            "PAMPer_metabolomics_NAD_module_descriptive_support.csv")
)
write_csv_safe(
  pamper_met_desc_no_floor,
  file.path(OUTPUT_ROOT, "06_PAMPer_metabolomics_descriptive",
            "PAMPer_metabolomics_sensitivity_no_floor.csv")
)
write_csv_safe(
  pamper_met_desc_unambiguous,
  file.path(OUTPUT_ROOT, "06_PAMPer_metabolomics_descriptive",
            "PAMPer_metabolomics_sensitivity_unambiguous_timepoints.csv")
)
write_csv_safe(
  pamper_met_sensitivity_comparison,
  file.path(OUTPUT_ROOT, "06_PAMPer_metabolomics_descriptive",
            "PAMPer_metabolomics_descriptive_sensitivity_comparison.csv")
)

# =============================================================================
# 11. MULTI-CRITERIA PATHWAY PRIORITIZATION (NO ARBITRARY WEIGHTS)
# =============================================================================

pathway_priority_stats <- pathway_stats %>%
  group_by(pathway_id, pathway_name) %>%
  summarise(
    n_layer_timepoints_rank_q05 = sum(q_rank_enrichment_BH < PATHWAY_Q_THRESHOLD, na.rm = TRUE),
    n_layers_rank_q05 = n_distinct(layer[!is.na(q_rank_enrichment_BH) & q_rank_enrichment_BH < PATHWAY_Q_THRESHOLD]),
    n_cohorts_rank_q05 = n_distinct(cohort[!is.na(q_rank_enrichment_BH) & q_rank_enrichment_BH < PATHWAY_Q_THRESHOLD]),
    n_assay_types_rank_q05 = n_distinct(assay[!is.na(q_rank_enrichment_BH) & q_rank_enrichment_BH < PATHWAY_Q_THRESHOLD]),
    n_layer_timepoints_ORA_q05 = sum(q_ORA_BH < PATHWAY_Q_THRESHOLD, na.rm = TRUE),
    n_layers_ORA_q05 = n_distinct(layer[!is.na(q_ORA_BH) & q_ORA_BH < PATHWAY_Q_THRESHOLD]),
    n_cohorts_ORA_q05 = n_distinct(cohort[!is.na(q_ORA_BH) & q_ORA_BH < PATHWAY_Q_THRESHOLD]),
    min_q_rank_enrichment = if (all(is.na(q_rank_enrichment_BH))) NA_real_ else min(q_rank_enrichment_BH, na.rm = TRUE),
    min_q_ORA = if (all(is.na(q_ORA_BH))) NA_real_ else min(q_ORA_BH, na.rm = TRUE),
    max_n_pathway_features = max(n_pathway, na.rm = TRUE),
    median_direction_coherence = median(direction_coherence, na.rm = TRUE),
    .groups = "drop"
  )

all_pathways_frame <- tibble(
  pathway_id = pathway_ids,
  pathway_name = unname(pathway_names[pathway_ids])
)

pathway_priority <- all_pathways_frame %>%
  left_join(pathway_priority_stats, by = c("pathway_id", "pathway_name")) %>%
  left_join(
    coverage_detail %>%
      group_by(pathway_id) %>%
      summarise(
        n_layer_pathway_coverage = sum(n_features_in_pathway > 0),
        total_layer_feature_memberships = sum(n_features_in_pathway),
        .groups = "drop"
      ),
    by = "pathway_id"
  ) %>%
  left_join(
    pamper_met_desc_pathway %>%
      filter(timepoint %in% c("24h", "72h")) %>%
      group_by(pathway_id) %>%
      summarise(
        PAMPer_metabolomics_descriptive_support = n() > 0,
        PAMPer_metabolomics_n_followup_timepoints_descriptive = n_distinct(timepoint),
        PAMPer_metabolomics_mean_abs_delta_z_followup = if (
          all(is.na(mean_descriptive_delta_z_vs_0h))
        ) NA_real_ else mean(abs(mean_descriptive_delta_z_vs_0h), na.rm = TRUE),
        PAMPer_metabolomics_median_abs_delta_z_followup = if (
          all(is.na(mean_descriptive_delta_z_vs_0h))
        ) NA_real_ else median(abs(mean_descriptive_delta_z_vs_0h), na.rm = TRUE),
        .groups = "drop"
      ),
    by = "pathway_id"
  ) %>%
  mutate(
    across(c(n_layer_timepoints_rank_q05, n_layers_rank_q05, n_cohorts_rank_q05,
             n_assay_types_rank_q05, n_layer_timepoints_ORA_q05,
             n_layers_ORA_q05, n_cohorts_ORA_q05,
             n_layer_pathway_coverage, total_layer_feature_memberships),
           ~replace_na(.x, 0L)),
    PAMPer_metabolomics_descriptive_support = replace_na(PAMPer_metabolomics_descriptive_support, FALSE),
    priority_tier = case_when(
      n_cohorts_rank_q05 >= 2L ~ "Tier 1: rank-enrichment support in both cohorts",
      n_layers_rank_q05 >= 2L ~ "Tier 2: multi-layer rank-enrichment support within one cohort",
      n_layers_rank_q05 == 1L ~ "Tier 3: single-layer rank-enrichment signal",
      n_layers_ORA_q05 > 0L ~ "Tier 4: ORA-only signal; rank enrichment not significant",
      PAMPer_metabolomics_descriptive_support ~ "Tier 5: descriptive support only; no pathway-level inferential signal",
      TRUE ~ "Tier 6: no pathway-level inferential signal detected"
    )
  ) %>%
  arrange(desc(n_cohorts_rank_q05), desc(n_layers_rank_q05),
          desc(n_layer_timepoints_rank_q05), min_q_rank_enrichment)

pathway_priority$priority_rank <- seq_len(nrow(pathway_priority))

pamper_nad_metabolite_sanity_n <- feature_registry %>%
  filter(
    layer == "PAMPer_metabolomics",
    evidence_class %in% c(
      "DIRECT_NAD_OR_NADH_POOL_METABOLITE",
      "NAD_PRECURSOR_OR_TURNOVER_METABOLITE",
      "CORE_DE_NOVO_NAD_PATHWAY_PRECURSOR_OR_INTERMEDIATE"
    )
  ) %>%
  summarise(n = n_distinct(internal_feature_id)) %>%
  pull(n)
if (!length(pamper_nad_metabolite_sanity_n)) pamper_nad_metabolite_sanity_n <- 0L

pamper_source_schema_complete <- nrow(pamper_source_annotation_schema) > 0L &&
  all(pamper_source_annotation_schema$status == "PRESENT")
pamper_source_match_ok <- nrow(pamper_source_annotation_matrix_coverage) == 1L &&
  is.finite(pamper_source_annotation_matrix_coverage$exact_match_fraction[1]) &&
  pamper_source_annotation_matrix_coverage$exact_match_fraction[1] >= 0.95

critical_table_integrity <- tibble(
  table_name = c(
    "feature_registry",
    "saved_contrasts_used",
    "global_pathway_enrichment",
    "global_pathway_priority",
    "PAMPer_metabolomics_descriptive_features",
    "feature_label_preservation",
    "PAMPer_source_annotation_schema",
    "PAMPer_source_annotation_matrix_matching",
    "PAMPer_NAD_metabolite_evidence_sanity"
  ),
  observed_rows = c(
    nrow(feature_registry),
    nrow(all_prepared_contrasts),
    nrow(pathway_stats),
    nrow(pathway_priority),
    nrow(pamper_met_desc_feature),
    feature_label_integrity_audit$n_label_key_mismatches[1],
    sum(pamper_source_annotation_schema$status == "PRESENT"),
    if (nrow(pamper_source_annotation_matrix_coverage)) {
      pamper_source_annotation_matrix_coverage$n_exact_source_annotation_matches[1]
    } else 0L,
    pamper_nad_metabolite_sanity_n
  ),
  minimum_expected_rows = c(1L, 1L, 1L, length(pathway_ids), 1L, 0L,
                            nrow(pamper_source_annotation_schema), 1L, 1L),
  status = c(
    if (nrow(feature_registry) >= 1L) "PASS" else "FAIL",
    if (nrow(all_prepared_contrasts) >= 1L) "PASS" else "FAIL",
    if (nrow(pathway_stats) >= 1L) "PASS" else "FAIL",
    if (nrow(pathway_priority) == length(pathway_ids)) "PASS" else "FAIL",
    if (nrow(pamper_met_desc_feature) >= 1L) "PASS" else "FAIL",
    if (feature_label_integrity_audit$n_label_key_mismatches[1] == 0L) "PASS" else "FAIL",
    if (pamper_source_schema_complete) "PASS" else "FAIL",
    if (pamper_source_match_ok) "PASS" else "FAIL",
    if (pamper_nad_metabolite_sanity_n > 0L) "PASS" else "CHECK"
  )
)
write_csv_safe(
  critical_table_integrity,
  file.path(OUTPUT_ROOT, "08_tables", "Result1_v1.0.2.1_critical_table_integrity.csv")
)
if (any(critical_table_integrity$status == "FAIL")) {
  stop("Critical Result 1 validation failed. See Result1_v1.0.2.1_critical_table_integrity.csv")
}

write_csv_safe(
  pathway_priority,
  file.path(OUTPUT_ROOT, "04_global_pathway_statistics", "Global_pathway_priority_ranking_unweighted.csv")
)

# Add a separate evidence matrix so users can inspect every layer/timepoint
# rather than relying only on a single rank.
pathway_evidence_matrix <- pathway_stats %>%
  mutate(
    rank_enrichment_significant = !is.na(q_rank_enrichment_BH) & q_rank_enrichment_BH < PATHWAY_Q_THRESHOLD,
    ORA_significant = !is.na(q_ORA_BH) & q_ORA_BH < PATHWAY_Q_THRESHOLD
  ) %>%
  select(layer, cohort, assay, comparison_timepoint, pathway_id, pathway_name,
         n_pathway, n_pathway_q05, p_rank_enrichment, q_rank_enrichment_BH,
         p_ORA, q_ORA_BH, median_effect, direction_coherence,
         rank_enrichment_significant, ORA_significant, status)
write_csv_safe(
  pathway_evidence_matrix,
  file.path(OUTPUT_ROOT, "04_global_pathway_statistics", "Global_pathway_evidence_matrix_all_layers.csv")
)

# =============================================================================
# 12. NAD+ PRIORITIZATION AFTER GLOBAL PATHWAY SCREENING
# =============================================================================

# Base merge is used deliberately here: one saved feature contrast can map to
# more than one prespecified NAD module (e.g. shared pathway membership). This
# is an expected many-to-many expansion, not a duplicated biological sample.
nad_feature_contrasts <- merge(
  as.data.frame(all_prepared_contrasts),
  as.data.frame(
    nad_membership %>%
      select(layer, module, module_name, internal_feature_id) %>%
      distinct()
  ),
  by = c("layer", "internal_feature_id"),
  all = FALSE,
  sort = FALSE
)
nad_feature_contrasts <- merge(
  nad_feature_contrasts,
  as.data.frame(
    feature_registry %>%
      select(layer, internal_feature_id, evidence_class, interpretation_caution,
             gene_identity_status, annotation_accessions,
             pamper_source_annotation_status)
  ),
  by = c("layer", "internal_feature_id"),
  all.x = TRUE,
  sort = FALSE
) %>%
  arrange(module, layer, comparison_timepoint, q_BH_within_contrast)

write_csv_safe(
  nad_feature_contrasts,
  file.path(OUTPUT_ROOT, "05_NAD_prioritization", "NAD_feature_level_saved_contrasts_no_refit.csv")
)

nad_module_layer_time <- nad_feature_contrasts %>%
  group_by(layer, cohort, assay, module, module_name, comparison_timepoint) %>%
  summarise(
    n_features_with_saved_contrast = n_distinct(internal_feature_id),
    n_features_q05 = n_distinct(internal_feature_id[!is.na(q_BH_within_contrast) & q_BH_within_contrast < FEATURE_Q_THRESHOLD]),
    median_abs_t = median(abs(t.ratio), na.rm = TRUE),
    median_effect = median(estimate, na.rm = TRUE),
    prop_positive_effect = mean(estimate > 0, na.rm = TRUE),
    prop_negative_effect = mean(estimate < 0, na.rm = TRUE),
    direction_coherence = max(prop_positive_effect, prop_negative_effect, na.rm = TRUE),
    direct_NAD_pool_features = n_distinct(internal_feature_id[
      !is.na(evidence_class) & evidence_class == "DIRECT_NAD_OR_NADH_POOL_METABOLITE"
    ]),
    NADP_redox_cofactor_features = n_distinct(internal_feature_id[
      !is.na(evidence_class) & evidence_class == "NADP_REDOX_COFACTOR_METABOLITE_NOT_NAD_PLUS_POOL"
    ]),
    precursor_turnover_features = n_distinct(internal_feature_id[
      !is.na(evidence_class) & evidence_class == "NAD_PRECURSOR_OR_TURNOVER_METABOLITE"
    ]),
    de_novo_core_metabolite_features = n_distinct(internal_feature_id[
      !is.na(evidence_class) & evidence_class == "CORE_DE_NOVO_NAD_PATHWAY_PRECURSOR_OR_INTERMEDIATE"
    ]),
    kynurenine_branch_metabolite_features = n_distinct(internal_feature_id[
      !is.na(evidence_class) & evidence_class == "KYNURENINE_OR_TRYPTOPHAN_BRANCH_METABOLITE_NOT_DIRECT_NAD_EVIDENCE"
    ]),
    indirect_redox_context_features = n_distinct(internal_feature_id[
      !is.na(evidence_class) & evidence_class == "INDIRECT_REDOX_OR_MITOCHONDRIAL_CONTEXT_METABOLITE"
    ]),
    protein_abundance_features = n_distinct(internal_feature_id[
      !is.na(evidence_class) & grepl("PROTEIN_ABUNDANCE", evidence_class)
    ]),
    .groups = "drop"
  )
write_csv_safe(
  nad_module_layer_time,
  file.path(OUTPUT_ROOT, "05_NAD_prioritization", "NAD_module_evidence_by_layer_and_timepoint.csv")
)

nad_module_coverage <- nad_membership %>%
  group_by(layer, dataset, assay, module, module_name) %>%
  summarise(
    n_detected_features = n_distinct(internal_feature_id),
    n_gene_mapped_features = n_distinct(internal_feature_id[!is.na(gene_symbol)]),
    .groups = "drop"
  )
write_csv_safe(
  nad_module_coverage,
  file.path(OUTPUT_ROOT, "05_NAD_prioritization", "NAD_module_feature_coverage.csv")
)

nad_priority_position <- pathway_priority %>%
  filter(pathway_id == "P1_NAD_core_metabolism") %>%
  mutate(
    interpretation = paste(
      "NAD+ core metabolism is prioritized only according to the same",
      "global pathway criteria applied to all eight predefined pathway families.",
      "M4 redox/mitochondrial context is reported separately and is not treated",
      "as direct evidence of NAD+ pool change."
    )
  )
write_csv_safe(
  nad_priority_position,
  file.path(OUTPUT_ROOT, "05_NAD_prioritization", "NAD_global_pathway_priority_position.csv")
)

# =============================================================================
# 13. STAGE 1.2.3.1 CHEMICAL CROSSWALK — EXACT IDENTITY SUPPORT ONLY
# =============================================================================

find_crosswalk_file <- function() {
  if (!is.na(CHEMICAL_CROSSWALK_OVERRIDE) &&
      nzchar(CHEMICAL_CROSSWALK_OVERRIDE) &&
      file.exists(CHEMICAL_CROSSWALK_OVERRIDE)) {
    return(normalizePath(CHEMICAL_CROSSWALK_OVERRIDE, winslash = "/", mustWork = TRUE))
  }
  ff <- list.files(
    PROJECT_ROOT, recursive = TRUE, full.names = TRUE,
    pattern = "^COMBAT_PAMPer_final_identity_decisions\\.csv$",
    ignore.case = TRUE
  )
  ff <- ff[file.exists(ff)]
  if (!length(ff)) return(NA_character_)
  hh <- vapply(ff, sha256_file, character(1))
  if (length(unique(hh)) > 1L) {
    stop(
      "Multiple non-identical COMBAT_PAMPer_final_identity_decisions.csv files found. ",
      "Set CHEMICAL_CROSSWALK_OVERRIDE to the authoritative file.\n",
      paste(ff, collapse = "\n")
    )
  }
  normalizePath(ff[1], winslash = "/", mustWork = TRUE)
}

crosswalk_file <- find_crosswalk_file()
crosswalk_all <- data.frame()
crosswalk_exact <- data.frame()
if (!is.na(crosswalk_file)) {
  crosswalk_all <- read_table_any(crosswalk_file)
  required_cw <- c(
    "COMBAT_candidate", "PAMPer_best_match", "Identity_grade",
    "Eligible_for_exact_replication", "Final_decision"
  )
  if (!all(required_cw %in% names(crosswalk_all))) {
    stop(
      "Chemical crosswalk is missing required columns: ",
      paste(setdiff(required_cw, names(crosswalk_all)), collapse = ", ")
    )
  }
  crosswalk_all$COMBAT_key <- normalise_key(crosswalk_all$COMBAT_candidate)
  crosswalk_all$PAMPer_key <- normalise_key(crosswalk_all$PAMPer_best_match)
  crosswalk_all$exact_identity_eligible <-
    toupper(trimws(as.character(crosswalk_all$Identity_grade))) == "A" &
    toupper(trimws(as.character(crosswalk_all$Eligible_for_exact_replication))) == "YES"
  crosswalk_exact <- crosswalk_all %>% filter(exact_identity_eligible)
}

if (nrow(crosswalk_all)) {
  write_csv_safe(
    crosswalk_all,
    file.path(OUTPUT_ROOT, "05_NAD_prioritization", "Stage1_2_3_1_chemical_crosswalk_all_decisions.csv")
  )
  write_csv_safe(
    crosswalk_exact,
    file.path(OUTPUT_ROOT, "05_NAD_prioritization", "Stage1_2_3_1_high_confidence_exact_chemical_matches_only.csv")
  )
}

# Exact token matching against the official PAMPer source annotation, with
# local annotation IDs retained as a secondary source. No fuzzy chemical
# identity matching is used.
split_identifier_tokens <- function(x) {
  if (is.null(x) || length(x) == 0L) return(character())
  x <- as.character(x)
  x <- x[!is.na(x) & nzchar(trimws(x))]
  if (!length(x)) return(character())
  z <- unlist(strsplit(paste(x, collapse = ";"), "[;,|:]+"))
  z <- normalise_key(z)
  unique(z[nzchar(z)])
}
row_has_exact_id <- function(row, fields, tokens) {
  if (!length(tokens)) return(FALSE)
  present <- intersect(fields, names(row))
  if (!length(present)) return(FALSE)
  values <- unlist(lapply(present, function(nm) as.character(row[[nm]])))
  any(tokens %in% split_identifier_tokens(values))
}
normalise_combat_feature_key <- function(x) {
  z <- normalise_key(x)
  sub("^x(?=[0-9])", "", z, perl = TRUE)
}

if (nrow(crosswalk_exact)) {
  exact_pair_rows <- list()
  for (i in seq_len(nrow(crosswalk_exact))) {
    cw <- crosswalk_exact[i, , drop = FALSE]
    combat_candidate_key <- normalise_combat_feature_key(cw$COMBAT_candidate)

    fr_combat <- feature_registry %>%
      filter(layer == "COMBAT_metabolomics") %>%
      mutate(combat_feature_key_no_x = normalise_combat_feature_key(feature_label_clean))
    cm_hit <- fr_combat %>%
      filter(
        combat_feature_key_no_x == combat_candidate_key |
          feature_key == normalise_key(cw$COMBAT_candidate) |
          internal_key == normalise_key(cw$COMBAT_candidate)
      )

    pamper_name_tokens <- split_identifier_tokens(cw$PAMPer_best_match)
    pamper_feature_tokens <- if ("PAMPer_feature_ID" %in% names(cw)) {
      split_identifier_tokens(cw$PAMPer_feature_ID)
    } else character()
    chemical_tokens <- if ("Chemical_identifier" %in% names(cw)) {
      split_identifier_tokens(cw$Chemical_identifier)
    } else character()
    fr_pamper <- feature_registry %>%
      filter(layer == "PAMPer_metabolomics")

    id_fields <- list(
      comp_id = c("pamper_source_comp_id", "annotation_comp_ids"),
      chemical_id = c("pamper_source_chemical_id", "annotation_chemical_ids"),
      kegg = c("pamper_source_kegg", "annotation_kegg_ids"),
      hmdb = c("pamper_source_hmdb", "annotation_hmdb_ids"),
      pubchem = c("pamper_source_pubchem", "annotation_pubchem_ids"),
      cas = c("pamper_source_cas", "annotation_cas_ids")
    )

    if (nrow(fr_pamper)) {
      fr_pamper$PAMPer_name_match <- fr_pamper$feature_key %in% pamper_name_tokens |
        fr_pamper$internal_key %in% pamper_name_tokens
      fr_pamper$PAMPer_feature_ID_match <- vapply(
        seq_len(nrow(fr_pamper)),
        function(j) row_has_exact_id(
          fr_pamper[j, , drop = FALSE],
          c("pamper_source_comp_id", "pamper_source_chemical_id",
            "pamper_source_kegg", "pamper_source_hmdb",
            "pamper_source_pubchem", "pamper_source_cas"),
          pamper_feature_tokens
        ),
        logical(1)
      )
      for (id_name in names(id_fields)) {
        fr_pamper[[paste0("PAMPer_", id_name, "_match")]] <- vapply(
          seq_len(nrow(fr_pamper)),
          function(j) row_has_exact_id(
            fr_pamper[j, , drop = FALSE],
            id_fields[[id_name]],
            chemical_tokens
          ),
          logical(1)
        )
      }
      fr_pamper$PAMPer_any_chemical_id_match <-
        fr_pamper$PAMPer_feature_ID_match |
        fr_pamper$PAMPer_comp_id_match |
        fr_pamper$PAMPer_chemical_id_match |
        fr_pamper$PAMPer_kegg_match |
        fr_pamper$PAMPer_hmdb_match |
        fr_pamper$PAMPer_pubchem_match |
        fr_pamper$PAMPer_cas_match

      pm_hit <- fr_pamper %>%
        filter(PAMPer_name_match | PAMPer_any_chemical_id_match)
    } else {
      pm_hit <- fr_pamper
      pm_hit$PAMPer_name_match <- logical(0)
      pm_hit$PAMPer_feature_ID_match <- logical(0)
      pm_hit$PAMPer_any_chemical_id_match <- logical(0)
      for (id_name in names(id_fields)) {
        pm_hit[[paste0("PAMPer_", id_name, "_match")]] <- logical(0)
      }
    }

    exact_id_match <- nrow(pm_hit) > 0L &&
      any(pm_hit$PAMPer_any_chemical_id_match, na.rm = TRUE)
    name_match <- nrow(pm_hit) > 0L &&
      any(pm_hit$PAMPer_name_match, na.rm = TRUE)

    crosswalk_status <- dplyr::case_when(
      nrow(cm_hit) > 0L && nrow(pm_hit) > 0L && exact_id_match ~
        "BOTH_MATRIX_FEATURES_FOUND_WITH_EXACT_PAMPER_CHEMICAL_ID_SUPPORT",
      nrow(cm_hit) > 0L && nrow(pm_hit) > 0L && name_match ~
        "BOTH_MATRIX_FEATURES_FOUND_NAME_MATCH_ONLY",
      nrow(cm_hit) > 0L && nrow(pm_hit) == 0L ~
        "COMBAT_FOUND_PAMPER_NOT_FOUND",
      nrow(cm_hit) == 0L && nrow(pm_hit) > 0L ~
        "PAMPER_FOUND_COMBAT_NOT_FOUND",
      TRUE ~ "NEITHER_MATRIX_FEATURE_CONFIRMED"
    )

    exact_pair_rows[[i]] <- tibble(
      COMBAT_candidate = as.character(cw$COMBAT_candidate),
      PAMPer_best_match = as.character(cw$PAMPer_best_match),
      PAMPer_feature_ID = if ("PAMPer_feature_ID" %in% names(cw)) as.character(cw$PAMPer_feature_ID) else NA_character_,
      Identity_grade = as.character(cw$Identity_grade),
      Chemical_identifier = if ("Chemical_identifier" %in% names(cw)) as.character(cw$Chemical_identifier) else NA_character_,
      COMBAT_matrix_feature_found = nrow(cm_hit) > 0L,
      COMBAT_matrix_feature_id = if (nrow(cm_hit)) paste(unique(cm_hit$feature_id), collapse = ";") else NA_character_,
      PAMPer_matrix_feature_found = nrow(pm_hit) > 0L,
      PAMPer_matrix_feature_id = if (nrow(pm_hit)) paste(unique(pm_hit$feature_id), collapse = ";") else NA_character_,
      PAMPer_source_annotation_status = if (nrow(pm_hit)) {
        paste(unique(pm_hit$pamper_source_annotation_status), collapse = ";")
      } else NA_character_,
      PAMPer_name_match = name_match,
      PAMPer_feature_ID_match = nrow(pm_hit) > 0L && any(pm_hit$PAMPer_feature_ID_match, na.rm = TRUE),
      PAMPer_comp_id_match = nrow(pm_hit) > 0L && any(pm_hit$PAMPer_comp_id_match, na.rm = TRUE),
      PAMPer_chemical_id_match = nrow(pm_hit) > 0L && any(pm_hit$PAMPer_chemical_id_match, na.rm = TRUE),
      PAMPer_kegg_match = nrow(pm_hit) > 0L && any(pm_hit$PAMPer_kegg_match, na.rm = TRUE),
      PAMPer_hmdb_match = nrow(pm_hit) > 0L && any(pm_hit$PAMPer_hmdb_match, na.rm = TRUE),
      PAMPer_pubchem_match = nrow(pm_hit) > 0L && any(pm_hit$PAMPer_pubchem_match, na.rm = TRUE),
      PAMPer_cas_match = nrow(pm_hit) > 0L && any(pm_hit$PAMPer_cas_match, na.rm = TRUE),
      matrix_match_basis = paste(
        c(
          if (nrow(cm_hit) > 0L) "COMBAT_EXACT_FEATURE_NAME_OR_ID",
          if (name_match) "PAMPER_EXACT_BIOCHEMICAL_NAME",
          if (exact_id_match) "PAMPER_EXACT_CHEMICAL_IDENTIFIER"
        ),
        collapse = ";"
      ),
      exact_identity_status = crosswalk_status,
      no_cross_platform_raw_data_pooling = TRUE
    )
  }
  crosswalk_matrix_match <- bind_rows(exact_pair_rows)
} else {
  crosswalk_matrix_match <- data.frame(
    note = if (is.na(crosswalk_file)) {
      "No chemical crosswalk file was found."
    } else {
      "No A-grade rows eligible for exact replication were present in the crosswalk."
    }
  )
}

write_csv_safe(
  crosswalk_matrix_match,
  file.path(OUTPUT_ROOT, "05_NAD_prioritization", "High_confidence_crosswalk_to_current_matrix_features.csv")
)

# =============================================================================
# 14. FIGURES
# =============================================================================

save_plot_formats <- function(plot, stem, width = 10, height = 7) {
  ggsave(file.path(OUTPUT_ROOT, "07_figures", paste0(stem, ".pdf")),
         plot, width = width, height = height, device = "pdf")
  if (SAVE_PNG) {
    ggsave(file.path(OUTPUT_ROOT, "07_figures", paste0(stem, ".png")),
           plot, width = width, height = height, dpi = PNG_DPI)
  }
  if (SAVE_TIFF) {
    ggsave(file.path(OUTPUT_ROOT, "07_figures", paste0(stem, ".tiff")),
           plot, width = width, height = height, dpi = TIFF_DPI,
           compression = "lzw")
  }
}

if (nrow(pathway_stats)) {
  p_heat <- pathway_stats %>%
    mutate(
      signed_logq = -log10(pmax(q_rank_enrichment_BH, .Machine$double.xmin)),
      signed_logq = ifelse(is.na(signed_logq), 0, signed_logq),
      layer_time = paste(layer, comparison_timepoint, sep = " | ")
    ) %>%
    ggplot(aes(x = layer_time, y = pathway_name, fill = signed_logq)) +
    geom_tile(colour = "white", linewidth = 0.3) +
    scale_fill_viridis_c(name = expression(-log[10](q)), option = "C") +
    theme_bw(base_size = 9) +
    labs(
      title = "Global pathway enrichment across existing Result 1 contrasts",
      subtitle = "Rank-based enrichment of absolute feature-level t statistics; q-values adjusted within each omics layer",
      x = NULL, y = NULL
    ) +
    theme(
      axis.text.x = element_text(angle = 55, hjust = 1, vjust = 1),
      axis.text.y = element_text(size = 8),
      plot.title = element_text(face = "bold")
    )
  save_plot_formats(p_heat, "Figure_R1_Global_Pathway_Enrichment_Heatmap", 13, 7)
}

p_priority <- pathway_priority %>%
  mutate(pathway_name = factor(pathway_name, levels = rev(pathway_name))) %>%
  ggplot(aes(x = n_cohorts_rank_q05, y = pathway_name)) +
  geom_col(width = 0.68, fill = "grey45") +
  geom_point(aes(x = n_layers_rank_q05), size = 2.5, colour = "#1F78B4") +
  theme_bw(base_size = 10) +
  labs(
    title = "Unweighted global pathway prioritization",
    subtitle = "Bars: number of cohorts with pathway-level rank-enrichment q<0.05; points: number of omics layers with q<0.05",
    x = "Number of cohorts with rank-enrichment support",
    y = NULL
  ) +
  theme(plot.title = element_text(face = "bold"))
save_plot_formats(p_priority, "Figure_R1_Global_Pathway_Priority_Ranking", 10, 6)

if (nrow(nad_feature_contrasts)) {
  nad_plot_dat <- nad_feature_contrasts %>%
    mutate(
      signed_logq = sign(estimate) * -log10(pmax(q_BH_within_contrast, .Machine$double.xmin)),
      feature_label = paste(module, feature_id, sep = ": "),
      layer_time = paste(layer, comparison_timepoint, sep = " | ")
    )
  p_nad <- ggplot(
    nad_plot_dat,
    aes(x = layer_time, y = feature_label, fill = signed_logq)
  ) +
    geom_tile(colour = "white", linewidth = 0.2) +
    facet_grid(module_name ~ ., scales = "free_y", space = "free_y") +
    scale_fill_gradient2(
      low = "#2166AC", mid = "white", high = "#B2182B",
      midpoint = 0, name = "Signed -log10(q)"
    ) +
    theme_bw(base_size = 8) +
    labs(
      title = "NAD-related feature evidence from saved Result 1 contrasts",
      subtitle = "Blue: lower at follow-up than reference; red: higher; PAMPer metabolomics is not included because it is descriptive only",
      x = NULL, y = NULL
    ) +
    theme(
      axis.text.x = element_text(angle = 55, hjust = 1),
      axis.text.y = element_text(size = 6),
      strip.text.y = element_text(angle = 0),
      plot.title = element_text(face = "bold")
    )
  save_plot_formats(p_nad, "Figure_R1_NAD_Feature_Evidence_Heatmap", 13, 10)
}

if (nrow(pamper_met_desc_pathway)) {
  p_pm <- pamper_met_desc_pathway %>%
    ggplot(aes(x = timepoint, y = pathway_name, fill = mean_descriptive_delta_z_vs_0h)) +
    geom_tile(colour = "white", linewidth = 0.3) +
    scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
                         midpoint = 0, na.value = "grey90",
                         name = "Descriptive mean change in z-score") +
    theme_bw(base_size = 9) +
    labs(
      title = "PAMPer metabolomics: descriptive pathway patterns",
      subtitle = "Descriptive only; candidate tokens are not treated as verified patient IDs; no p-values",
      x = "Recorded timepoint", y = NULL
    ) +
    theme(axis.text.x = element_text(angle = 35, hjust = 1))
  save_plot_formats(p_pm, "Figure_R1_PAMPer_Metabolomics_Descriptive_Pathway_Support", 10, 6)
}

if (nrow(pamper_met_desc_module)) {
  p_pm_nad <- pamper_met_desc_module %>%
    mutate(
      timepoint = factor(timepoint, levels = c("0h", "24h", "72h")),
      module_name = factor(module_name, levels = rev(unique(module_name)))
    ) %>%
    ggplot(aes(
      x = timepoint, y = module_name,
      fill = mean_descriptive_delta_z_vs_0h
    )) +
    geom_tile(colour = "white", linewidth = 0.35) +
    scale_fill_gradient2(
      low = "#2166AC", mid = "white", high = "#B2182B",
      midpoint = 0, na.value = "grey90",
      name = "Descriptive mean change in z-score"
    ) +
    theme_bw(base_size = 9) +
    labs(
      title = "PAMPer metabolomics: NAD-module descriptive patterns",
      subtitle = "Group-level, unpaired summaries only; no verified patient pairing or inferential testing",
      x = "Recorded timepoint", y = NULL
    ) +
    theme(
      axis.text.x = element_text(angle = 35, hjust = 1),
      plot.title = element_text(face = "bold")
    )
  save_plot_formats(
    p_pm_nad,
    "Figure_R1_PAMPer_NAD_Module_Descriptive_Support",
    10, 5
  )
}

# =============================================================================
# 15. SUMMARY TABLES AND EXCEL WORKBOOK
# =============================================================================

feature_coverage_summary <- feature_registry %>%
  group_by(layer, dataset, assay) %>%
  summarise(
    n_features = n(),
    n_features_with_annotation = sum(
      !is.na(annotation_aliases) |
        pamper_source_annotation_status == "EXACT_NORMALIZED_BIOCHEMICAL_MATCH",
      na.rm = TRUE
    ),
    n_features_with_gene_symbol = sum(!is.na(gene_symbol), na.rm = TRUE),
    n_features_in_any_global_pathway = n_distinct(
      pathway_membership$internal_feature_id[pathway_membership$layer == first(layer)]
    ),
    n_features_in_NAD_modules = n_distinct(
      nad_membership$internal_feature_id[nad_membership$layer == first(layer)]
    ),
    .groups = "drop"
  )

NAD_global_summary <- pathway_priority %>%
  filter(pathway_id == "P1_NAD_core_metabolism")

analysis_summary <- tibble(
  analysis_component = c(
    "Existing Result 1 model reuse",
    "COMBAT metabolomics",
    "COMBAT proteomics",
    "PAMPer proteomics",
    "PAMPer metabolomics",
    "Official PAMPer source annotation",
    "Global pathway comparison",
    "NAD focused analysis",
    "Chemical crosswalk validation"
  ),
  status = c(
    "READ_ONLY_NO_REFIT",
    "EXISTING_FIELD_REFERENCED_CONTRASTS",
    "EXISTING_FIELD_REFERENCED_CONTRASTS",
    "EXISTING_ED_REFERENCED_CONTRASTS",
    "DESCRIPTIVE_ONLY_NO_VERIFIED_PATIENT_LEVEL_PAIRING",
    if (pamper_source_annotation_audit$status[1] == "READ_OK" && pamper_source_match_ok) "OFFICIAL_SOURCE_ANNOTATION_SCHEMA_AND_MATRIX_MATCH_VALIDATED" else "SOURCE_ANNOTATION_NOT_FULLY_VALIDATED",
    "EIGHT_PREDEFINED_PATHWAYS; LAYER_SPECIFIC_ENRICHMENT",
    "FOUR_PREDEFINED_MODULES; DIRECT_VS_INDIRECT_EVIDENCE_LABELLED",
    if (nrow(crosswalk_exact) > 0L) "A_GRADE_ROWS_CHECKED_AGAINST_CURRENT_MATRIX_IDS" else "NO_A_GRADE_EXACT_CROSSWALK_ROWS"
  ),
  note = c(
    paste("Source:", model_source),
    "Existing model estimates and p-values only; no model refitting",
    "Existing model estimates and p-values only; no model refitting",
    "Independent longitudinal protein validation using saved estimates",
    "Group-level 0h/24h/72h summaries only; no inferential p/q-values or patient-level pairing",
    "PAMPer COMP ID, Chemical ID, KEGG, HMDB, PubChem and CAS are read from the schema-validated official source annotation",
    "Rank-based and ORA enrichment are exploratory and adjusted within each omics layer",
    "NAD+ is not presumed to rank first; protein abundance is not NAD pool, enzyme activity or flux",
    "Exact normalized-name and chemical-ID matching only; raw data are never pooled across platforms"
  )
)

write_csv_safe(
  feature_coverage_summary,
  file.path(OUTPUT_ROOT, "08_tables", "Global_feature_annotation_and_pathway_coverage_summary.csv")
)
write_csv_safe(
  analysis_summary,
  file.path(OUTPUT_ROOT, "08_tables", "Result1_global_pathway_analysis_summary.csv")
)

xlsx_path <- file.path(
  OUTPUT_ROOT, "08_tables",
  "Result1_Global_Pathway_and_NAD_Prioritization_v1.0.2.1.xlsx"
)

v1021_change_log <- tibble(
  change = c(
    "Column-name normalization",
    "Feature-label preservation",
    "PAMPer official annotation schema audit",
    "PAMPer exact source annotation matching",
    "NAD evidence classification sanity check",
    "Critical integrity gates",
    "Original model preservation"
  ),
  v1_0_2_1_action = c(
    "Lowercase header names before removing punctuation; uppercase official fields such as BIOCHEMICAL, COMP ID, KEGG and HMDB are now detected correctly.",
    "Remove actual CR/LF/tab characters with Perl-compatible regex; do not remove literal r or n characters from feature names.",
    "Audit the presence of BIOCHEMICAL, SUPER PATHWAY, SUB PATHWAY, COMP ID, CHEMICAL ID, KEGG, HMDB, PUBCHEM and CAS columns.",
    "Match matrix feature IDs to official BIOCHEMICAL names after normalization; stop if exact coverage is below 95%.",
    "Confirm that PAMPer metabolomics contains recognized NAD precursor/turnover or canonical de novo pathway metabolites after identity repair.",
    "Add label-key preservation, source-schema, source-match and NAD-evidence checks to critical integrity reporting.",
    "Reuse saved matrices and already-fitted contrast results; do not refit LMMs or modify original Result 1 outputs."
  )
)
write_csv_safe(
  v1021_change_log,
  file.path(OUTPUT_ROOT, "08_tables", "Result1_v1.0.2.1_change_log.csv")
)

xlsx_path <- file.path(
  OUTPUT_ROOT, "08_tables",
  "Result1_Global_Pathway_and_NAD_Prioritization_v1.0.2.1.xlsx"
)

xlsx_objects <- list(
  Analysis_summary = analysis_summary,
  Change_log = v1021_change_log,
  Critical_table_integrity = critical_table_integrity,
  Feature_label_integrity = feature_label_integrity_audit,
  PAMPer_source_annotation_schema = pamper_source_annotation_schema,
  Saved_model_audit = model_omnibus_audit,
  Feature_coverage = feature_coverage_summary,
  Feature_registry = feature_registry,
  Global_pathway_membership = pathway_membership,
  Pathway_coverage_by_layer = pathway_coverage_by_layer,
  Pathway_coverage = coverage_detail,
  Pathway_enrichment = pathway_stats,
  Pathway_priority = pathway_priority,
  Pathway_evidence_matrix = pathway_evidence_matrix,
  NAD_membership = nad_membership,
  NAD_identity_audit = identity_audit,
  NAD_target_identity_audit = target_identity_audit,
  NAD_evidence_class_coverage = nad_evidence_class_coverage,
  NAD_evidence_type_counts = nad_evidence_type_counts,
  NAD_feature_contrasts = nad_feature_contrasts,
  NAD_module_summary = nad_module_layer_time,
  NAD_module_coverage = nad_module_coverage,
  NAD_priority_position = nad_priority_position,
  PAMPer_sample_map_audit = pamper_met_sample_map_audit,
  PAMPer_sample_structure = pamper_met_sample_structure_audit,
  PAMPer_pairing_status = pamper_met_pairing_audit,
  PAMPer_unverified_tokens = pamper_met_token_audit,
  PAMPer_source_annotation_audit = pamper_source_annotation_audit,
  PAMPer_source_annot_coverage = pamper_source_annotation_matrix_coverage,
  PAMPer_source_annot_unmatched = pamper_source_annotation_unmatched_features,
  PAMPer_source_annotation = pamper_source_annotation_lookup,
  PAMPer_met_descriptive = pamper_met_desc_feature,
  PAMPer_met_pathways = pamper_met_desc_pathway,
  PAMPer_met_NAD_modules = pamper_met_desc_module,
  PAMPer_met_no_floor = pamper_met_desc_no_floor,
  PAMPer_met_unambiguous = pamper_met_desc_unambiguous,
  PAMPer_met_sensitivity = pamper_met_sensitivity_comparison,
  Chemical_crosswalk_all = crosswalk_all,
  Chemical_crosswalk_A_grade = crosswalk_exact,
  Chemical_crosswalk_matrix_check = crosswalk_matrix_match
)

xlsx_objects <- lapply(xlsx_objects, function(x) {
  x <- as.data.frame(x)
  if (ncol(x) == 0L) x <- data.frame(note = "No rows available")
  x
})

# Explicit sheet-by-sheet workbook construction is used to make the export
# deterministic and to avoid silently producing header-only sheets.
wb <- openxlsx::createWorkbook()
for (sh in names(xlsx_objects)) {
  dat <- xlsx_objects[[sh]]
  openxlsx::addWorksheet(wb, sh)
  openxlsx::writeData(
    wb, sheet = sh, x = dat,
    startRow = 1, startCol = 1,
    colNames = TRUE, rowNames = FALSE,
    withFilter = nrow(dat) > 0L
  )
  openxlsx::freezePane(wb, sheet = sh, firstRow = TRUE)
  if (ncol(dat) > 0L) {
    openxlsx::setColWidths(
      wb, sheet = sh, cols = seq_len(ncol(dat)),
      widths = "auto"
    )
  }
}
openxlsx::saveWorkbook(wb, xlsx_path, overwrite = TRUE)

xlsx_verification <- bind_rows(lapply(names(xlsx_objects), function(sh) {
  observed <- tryCatch(
    openxlsx::read.xlsx(xlsx_path, sheet = sh, check.names = FALSE),
    error = function(e) data.frame()
  )
  tibble(
    sheet = sh,
    expected_rows = nrow(xlsx_objects[[sh]]),
    observed_rows = nrow(observed),
    expected_columns = ncol(xlsx_objects[[sh]]),
    observed_columns = ncol(observed),
    status = if (
      nrow(observed) == nrow(xlsx_objects[[sh]]) &&
      ncol(observed) == ncol(xlsx_objects[[sh]])
    ) "PASS" else "CHECK"
  )
}))
write_csv_safe(
  xlsx_verification,
  file.path(OUTPUT_ROOT, "08_tables", "Excel_workbook_export_verification.csv")
)
if (!file.exists(xlsx_path) || file.info(xlsx_path)$size < 1000L ||
    any(xlsx_verification$status != "PASS")) {
  stop(
    "Excel workbook export/read-back verification failed. ",
    "See 08_tables/Excel_workbook_export_verification.csv"
  )
}

# =============================================================================
# 16. REPRODUCIBILITY, INPUT HASHES, AND FINAL STATUS
# =============================================================================

input_manifest <- data.frame(
  input_name = c(
    "workspace_RData", "model_results_RDS", "chemical_crosswalk",
    "PAMPer_metabolomics_sample_map", "PAMPer_metabolomics_source_annotation",
    "PAMPer_metabolomics_no_floor_matrix",
    "PAMPer_metabolomics_unambiguous_timepoint_matrix"
  ),
  input_path = c(
    WORKSPACE_RDATA,
    if (file.exists(MODEL_RESULTS_RDS)) MODEL_RESULTS_RDS else NA_character_,
    crosswalk_file,
    PAMPER_MET_SAMPLE_MAP_FILE,
    PAMPER_MET_SOURCE_ANNOTATION_FILE,
    PAMPER_MET_NO_FLOOR_FILE,
    PAMPER_MET_UNAMBIGUOUS_FILE
  ),
  exists = c(
    file.exists(WORKSPACE_RDATA),
    file.exists(MODEL_RESULTS_RDS),
    !is.na(crosswalk_file) && file.exists(crosswalk_file),
    !is.na(PAMPER_MET_SAMPLE_MAP_FILE) && file.exists(PAMPER_MET_SAMPLE_MAP_FILE),
    !is.na(PAMPER_MET_SOURCE_ANNOTATION_FILE) && file.exists(PAMPER_MET_SOURCE_ANNOTATION_FILE),
    !is.na(PAMPER_MET_NO_FLOOR_FILE) && file.exists(PAMPER_MET_NO_FLOOR_FILE),
    !is.na(PAMPER_MET_UNAMBIGUOUS_FILE) && file.exists(PAMPER_MET_UNAMBIGUOUS_FILE)
  ),
  sha256 = c(
    sha256_file(WORKSPACE_RDATA),
    sha256_file(MODEL_RESULTS_RDS),
    sha256_file(crosswalk_file),
    sha256_file(PAMPER_MET_SAMPLE_MAP_FILE),
    sha256_file(PAMPER_MET_SOURCE_ANNOTATION_FILE),
    sha256_file(PAMPER_MET_NO_FLOOR_FILE),
    sha256_file(PAMPER_MET_UNAMBIGUOUS_FILE)
  ),
  stringsAsFactors = FALSE
)
write_csv_safe(
  input_manifest,
  file.path(OUTPUT_ROOT, "09_reproducibility", "input_SHA256_manifest.csv")
)

capture.output(
  sessionInfo(),
  file = file.path(OUTPUT_ROOT, "09_reproducibility", "R_sessionInfo.txt")
)

script_path <- tryCatch(
  normalizePath(sys.frame(1)$ofile, winslash = "/", mustWork = FALSE),
  error = function(e) NA_character_
)
if (!is.na(script_path) && file.exists(script_path)) {
  writeLines(
    paste0("Script: ", script_path, "\nSHA256: ", sha256_file(script_path)),
    con = file.path(OUTPUT_ROOT, "09_reproducibility", "script_SHA256.txt")
  )
}

final_status <- data.frame(
  item = c(
    "Original Result 1 directory modified",
    "Existing Result 1 models refitted",
    "Global pathway families compared",
    "NAD modules evaluated after global comparison",
    "Official PAMPer source annotation available",
    "PAMPer metabolomics patient-level pairing verified",
    "PAMPer metabolomics inferential models run",
    "Feature-label preservation audit",
    "PAMPer official annotation schema audit",
    "PAMPer matrix-to-source exact match fraction",
    "PAMPer NAD metabolite evidence sanity check",
    "Critical table integrity verification",
    "Excel workbook integrity verification",
    "Output directory"
  ),
  result = c(
    "NO",
    "NO",
    as.character(length(pathway_ids)),
    as.character(length(nad_module_ids)),
    if (pamper_source_annotation_audit$status[1] == "READ_OK") "YES" else "NO",
    if (nrow(pamper_met_pairing_audit) > 0L) pamper_met_pairing_audit$pairing_status[1] else "NOT_AVAILABLE",
    "NO — descriptive only",
    feature_label_integrity_audit$status[1],
    if (pamper_source_schema_complete) "PASS" else "FAIL",
    if (pamper_source_match_ok) {
      paste0(pamper_source_annotation_matrix_coverage$n_exact_source_annotation_matches[1],
             "/", pamper_source_annotation_matrix_coverage$n_primary_matrix_features[1],
             " (", round(100 * pamper_source_annotation_matrix_coverage$exact_match_fraction[1], 2), "%)")
    } else "FAIL_OR_NOT_AVAILABLE",
    if (pamper_nad_metabolite_sanity_n > 0L) "PASS" else "CHECK",
    if (all(critical_table_integrity$status %in% c("PASS", "CHECK"))) "PASS_WITH_CHECKS" else "FAIL",
    if (all(xlsx_verification$status == "PASS")) "PASS" else "CHECK",
    OUTPUT_ROOT
  ),
  stringsAsFactors = FALSE
)
write_csv_safe(
  final_status,
  file.path(OUTPUT_ROOT, "09_reproducibility", "FINAL_EXECUTION_STATUS.csv")
)

nad_rank_text <- if (nrow(nad_priority_position) > 0L) {
  paste0(
    "NAD+ core pathway global priority rank: ",
    nad_priority_position$priority_rank[1],
    " of ", nrow(pathway_priority),
    "; tier: ", nad_priority_position$priority_tier[1], "."
  )
} else {
  "NAD+ core pathway priority position could not be determined."
}
pamper_pairing_text <- if (nrow(pamper_met_pairing_audit) > 0L) {
  paste0(
    pamper_met_pairing_audit$pairing_status[1], "; ",
    pamper_met_pairing_audit$n_PAMPer_samples[1], " PAMPer samples; ",
    pamper_met_pairing_audit$n_unique_verified_subjects[1],
    " unique verified subjects."
  )
} else {
  "PAMPer sample pairing status unavailable."
}
report_lines <- c(
  "# Result 1 v1.0.2.1 run report",
  "",
  paste0("Generated: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  "",
  "## Analysis scope",
  "- Reused saved Result 1 matrices and already-fitted model contrasts.",
  "- No LMM refitting was performed.",
  "- Original Result1_R_Analysis files were not modified.",
  "- COMBAT metabolomics/proteomics used stored Field-referenced contrasts.",
  "- PAMPer proteomics used stored ED-referenced contrasts.",
  "- PAMPer metabolomics was descriptive only; no patient-level pairing or inferential tests were used.",
  "",
  "## Global pathway screening",
  paste0("- Predefined pathway families compared: ", length(pathway_ids), "."),
  paste0("- Global pathway result rows: ", nrow(pathway_stats), "."),
  paste0("- ", nad_rank_text),
  "- Pathway enrichment q-values are exploratory and do not establish pathway activation or flux.",
  "",
  "## Data-identity repair and validation",
  paste0("- Feature-label preservation: ", feature_label_integrity_audit$status[1],
         " (", feature_label_integrity_audit$n_label_key_mismatches[1], " key mismatches)."),
  paste0("- PAMPer source annotation schema: ", if (pamper_source_schema_complete) "PASS" else "FAIL", "."),
  paste0("- PAMPer recognized NAD precursor/de novo metabolite features: ", pamper_nad_metabolite_sanity_n, "."),
  "- The original Result 1 saved models were reused; no model was refitted.",
  "",
  "## PAMPer metabolomics audit",
  paste0("- Official source annotation: ", pamper_source_annotation_audit$status[1], "."),
  paste0(
    "- Exact source annotation coverage: ",
    pamper_source_annotation_matrix_coverage$n_exact_source_annotation_matches[1],
    "/", pamper_source_annotation_matrix_coverage$n_primary_matrix_features[1],
    " matrix features (",
    round(100 * pamper_source_annotation_matrix_coverage$exact_match_fraction[1], 1),
    "%)."
  ),
  paste0("- Source annotation file: ", PAMPER_MET_SOURCE_ANNOTATION_FILE),
  paste0("- Sample pairing: ", pamper_pairing_text),
  paste0(
    "- Unverified participant tokens retained for audit only: ",
    if (nrow(pamper_met_pairing_audit) > 0L) {
      pamper_met_pairing_audit$n_unique_unverified_participant_tokens[1]
    } else 0L,
    "; tokens spanning multiple recorded timepoints: ",
    if (nrow(pamper_met_pairing_audit) > 0L) {
      pamper_met_pairing_audit$n_tokens_spanning_multiple_timepoints[1]
    } else 0L,
    ". These tokens are not used as patient IDs."
  ),
  paste0("- Descriptive feature-timepoint rows: ", nrow(pamper_met_desc_feature), "."),
  paste0("- Descriptive pathway-timepoint rows: ", nrow(pamper_met_desc_pathway), "."),
  paste0("- Descriptive NAD-module-timepoint rows: ", nrow(pamper_met_desc_module), "."),
  "",
  "## NAD evidence interpretation",
  "- Direct NAD/NADH pool measurements are separated from NAD precursors/turnover metabolites.",
  "- Canonical tryptophan-kynurenine route metabolites are separated from branch metabolites.",
  "- Protein abundance is not interpreted as enzyme activity, NAD concentration, or metabolic flux.",
  "- Redox and mitochondrial context metabolites are indirect evidence only.",
  "",
  "## Cross-cohort identity",
  paste0("- A-grade chemical crosswalk rows evaluated: ", nrow(crosswalk_exact), "."),
  "- Exact chemical identifiers are checked against the current PAMPer source annotation and local ID fields.",
  "- Raw measurements are not pooled across cohorts or platforms.",
  "",
  "## Primary files to inspect",
  "- 08_tables/Result1_Global_Pathway_and_NAD_Prioritization_v1.0.2.1.xlsx",
  "- 01_input_validation/Feature_label_preservation_audit.csv",
  "- 01_input_validation/PAMPer_metabolomics_source_annotation_schema_audit.csv",
  "- 04_global_pathway_statistics/Global_pathway_priority_ranking_unweighted.csv",
  "- 04_global_pathway_statistics/Global_pathway_enrichment_by_layer_and_timepoint.csv",
  "- 05_NAD_prioritization/NAD_global_pathway_priority_position.csv",
  "- 05_NAD_prioritization/NAD_evidence_class_coverage_by_omics_layer.csv",
  "- 05_NAD_prioritization/NAD_evidence_type_counts_by_omics_layer.csv",
  "- 01_input_validation/PAMPer_metabolomics_patient_pairing_status.csv",
  "- 08_tables/Result1_v1.0.2.1_critical_table_integrity.csv",
  "- 08_tables/Excel_workbook_export_verification.csv",
  "- 09_reproducibility/FINAL_EXECUTION_STATUS.csv"
)
writeLines(
  report_lines,
  con = file.path(OUTPUT_ROOT, "10_reports", "Result1_v1.0.2.1_run_report.md"),
  useBytes = TRUE
)

log_msg("PAMPer metabolomics descriptive feature rows = ", nrow(pamper_met_desc_feature))
log_msg("PAMPer metabolomics pathway descriptive rows = ", nrow(pamper_met_desc_pathway))
log_msg("PAMPer metabolomics NAD-module descriptive rows = ", nrow(pamper_met_desc_module))
log_msg("PAMPer official source annotation rows = ", nrow(pamper_source_annotation_lookup))
log_msg("A-grade crosswalk rows = ", nrow(crosswalk_exact))
log_msg("Excel workbook verification = ", if (all(xlsx_verification$status == "PASS")) "PASS" else "CHECK")
log_msg("GLOBAL PATHWAY DISCOVERY AND NAD PRIORITIZATION v1.0.2.1 COMPLETED")
log_msg("Output directory = ", OUTPUT_ROOT)
log_msg("Original Result 1 models were not refitted and original output was not modified.")

cat(
  "\nGlobal pathway discovery and NAD prioritization v1.0.2.1 completed.\n",
  "First inspect:\n",
  "1) 08_tables/Result1_Global_Pathway_and_NAD_Prioritization_v1.0.2.1.xlsx\n",
  "2) 04_global_pathway_statistics/Global_pathway_priority_ranking_unweighted.csv\n",
  "3) 04_global_pathway_statistics/Global_pathway_enrichment_by_layer_and_timepoint.csv\n",
  "4) 05_NAD_prioritization/NAD_global_pathway_priority_position.csv\n",
  "5) 05_NAD_prioritization/NAD_evidence_class_coverage_by_omics_layer.csv\n",
  "6) 05_NAD_prioritization/NAD_evidence_type_counts_by_omics_layer.csv\n",
  "7) 01_input_validation/PAMPer_metabolomics_patient_pairing_status.csv\n",
  "8) 08_tables/Result1_v1.0.2.1_critical_table_integrity.csv\n",
  "9) 08_tables/Excel_workbook_export_verification.csv\n",
  "10) 09_reproducibility/FINAL_EXECUTION_STATUS.csv\n",
  sep = ""
)

###############################################################################
# END OF SCRIPT
###############################################################################
