###############################################################################
# RESULT 1
# Temporal remodeling of the trauma-associated metabolome and proteome
#
# Version: 1.0
# Analysis language: R
# Project root expected: @AD8_ROOT@
#
# PRIMARY ANALYSES
#   1) COMBAT metabolomics: repeated-measures linear mixed models
#   2) COMBAT proteomics: repeated-measures linear mixed models
#   3) PAMPer proteomics (SOMA Normalized PASS): independent longitudinal
#      validation using repeated-measures linear mixed models
#   4) PAMPer metabolomics: descriptive timepoint summaries only because
#      participant-level identity has not been independently verified.
#
# IMPORTANT
#   - Primary matrices only. Sensitivity/legacy matrices are not silently used.
#   - No cross-cohort pooling of raw measurements.
#   - No imputation is performed in this script.
#   - COMBAT Field and ED are kept as separate categories.
#   - Healthy controls are a separate reference category, not assigned a
#     trauma timepoint.
#   - PAMPer metabolomics is NOT analysed as paired longitudinal data.
###############################################################################

options(stringsAsFactors = FALSE, scipen = 999)
set.seed(20261110)

# =============================================================================
# 0. USER CONFIGURATION
# =============================================================================

PROJECT_ROOT <- "@AD8_ROOT@"

DATA_ROOT <- file.path(
  PROJECT_ROOT,
  "Data_Organized_By_Dataset_20261110_v2"
)

STAGE1_ROOT <- file.path(PROJECT_ROOT, "stage1")

OUTPUT_ROOT <- file.path(PROJECT_ROOT, "Result1_R_Analysis")

# If automatic file discovery selects the wrong file, enter the exact path here.
# Leave as NA_character_ to use automatic discovery.
FILE_OVERRIDE <- list(
  combat_metabolomics_rds = NA_character_,
  combat_proteomics_rds   = NA_character_,
  pamper_metabolomics_rds = NA_character_,
  pamper_proteomics_rds   = NA_character_
)

# Optional exact sample-map paths. Leave as NA_character_ for auto-discovery.
SAMPLE_MAP_OVERRIDE <- list(
  combat_sample_map   = NA_character_,
  pamper_metabolomics_sample_map = NA_character_,
  pamper_proteomics_sample_map  = NA_character_
)

# Model eligibility thresholds. These are feature-level safeguards, not
# significance filters.
MIN_FEATURE_N <- 30L
MIN_SUBJECTS <- 10L
MIN_REPEATED_SUBJECTS <- 5L
MIN_SAMPLES_PER_TIMEPOINT <- 3L

# If TRUE, install missing CRAN packages automatically.
AUTO_INSTALL_PACKAGES <- TRUE

# Save PNG and TIFF versions of the main figures.
SAVE_PNG <- TRUE
SAVE_TIFF <- TRUE
PNG_DPI <- 300
TIFF_DPI <- 600

# Number of top features shown in trajectory panels and heatmaps.
N_TOP_TRAJECTORY <- 12L
N_TOP_HEATMAP <- 30L

# =============================================================================
# 1. PACKAGE CHECK
# =============================================================================

required_packages <- c(
  "data.table",
  "readr",
  "readxl",
  "dplyr",
  "tidyr",
  "stringr",
  "purrr",
  "tibble",
  "ggplot2",
  "lme4",
  "lmerTest",
  "emmeans",
  "pheatmap",
  "openxlsx",
  "digest"
)

missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]

if (length(missing_packages) > 0L) {
  if (AUTO_INSTALL_PACKAGES) {
    message("Installing missing packages: ",
            paste(missing_packages, collapse = ", "))
    install.packages(missing_packages, repos = "https://cloud.r-project.org")
  } else {
    stop(
      "Missing R packages: ",
      paste(missing_packages, collapse = ", "),
      ". Install them with install.packages()."
    )
  }
}

still_missing <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]

if (length(still_missing) > 0L) {
  stop(
    "The following packages could not be installed: ",
    paste(still_missing, collapse = ", ")
  )
}

suppressPackageStartupMessages({
  library(data.table)
  library(readr)
  library(readxl)
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(purrr)
  library(tibble)
  library(ggplot2)
  library(lme4)
  library(lmerTest)
  library(emmeans)
  library(pheatmap)
  library(openxlsx)
  library(digest)
})

# =============================================================================
# 2. OUTPUT DIRECTORIES AND LOGGING
# =============================================================================

dir.create(OUTPUT_ROOT, recursive = TRUE, showWarnings = FALSE)

DIRS <- c(
  "00_logs",
  "01_input_validation",
  "02_COMBAT_metabolomics",
  "03_COMBAT_proteomics",
  "04_PAMPer_proteomics",
  "05_PAMPer_metabolomics_descriptive",
  "06_figures",
  "07_tables",
  "08_model_objects"
)

invisible(lapply(
  file.path(OUTPUT_ROOT, DIRS),
  dir.create,
  recursive = TRUE,
  showWarnings = FALSE
))

LOG_FILE <- file.path(OUTPUT_ROOT, "00_logs", "Result1_execution_log.txt")

log_message <- function(..., .sep = "") {
  msg <- paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " | ",
                paste(..., collapse = .sep))
  cat(msg, "\n")
  cat(msg, "\n", file = LOG_FILE, append = TRUE)
}

log_message("RESULT 1 SCRIPT STARTED")
log_message("PROJECT_ROOT = ", PROJECT_ROOT)
log_message("DATA_ROOT = ", DATA_ROOT)
log_message("STAGE1_ROOT = ", STAGE1_ROOT)
log_message("OUTPUT_ROOT = ", OUTPUT_ROOT)

if (!dir.exists(PROJECT_ROOT)) {
  stop("PROJECT_ROOT does not exist: ", PROJECT_ROOT,
       "\nPlease edit PROJECT_ROOT in Section 0.")
}

# =============================================================================
# 3. GENERAL FILE UTILITIES
# =============================================================================

all_project_files <- function() {
  roots <- c(PROJECT_ROOT)
  roots <- roots[dir.exists(roots)]
  unique(unlist(lapply(
    roots,
    function(z) list.files(z, recursive = TRUE, full.names = TRUE,
                           all.files = FALSE, include.dirs = FALSE)
  )))
}

normalise_path <- function(x) {
  normalizePath(x, winslash = "/", mustWork = FALSE)
}

read_table_file <- function(path) {
  ext <- tolower(tools::file_ext(path))
  if (ext == "csv") {
    return(as.data.frame(readr::read_csv(
      path,
      col_types = readr::cols(.default = readr::col_character()),
      show_col_types = FALSE,
      progress = FALSE,
      name_repair = "minimal"
    )))
  }
  if (ext %in% c("tsv", "txt")) {
    return(as.data.frame(readr::read_tsv(
      path,
      col_types = readr::cols(.default = readr::col_character()),
      show_col_types = FALSE,
      progress = FALSE,
      name_repair = "minimal"
    )))
  }
  if (ext %in% c("xlsx", "xls")) {
    return(as.data.frame(readxl::read_excel(path, .name_repair = "minimal")))
  }
  stop("Unsupported table format: ", path)
}

write_csv_safe <- function(x, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  if (is.null(x)) x <- data.frame(note = "No rows available.")
  x <- as.data.frame(x)
  if (ncol(x) == 0L) x <- data.frame(note = "No rows available.")
  readr::write_csv(x, path, na = "")
}

sha256_file <- function(path) {
  if (!file.exists(path)) return(NA_character_)
  digest::digest(file = path, algo = "sha256")
}

# =============================================================================
# 4. AUTOMATIC MATRIX FILE DISCOVERY
# =============================================================================

# Expected dimensions come from the frozen Stage 1 matrix report.
EXPECTED <- list(
  combat_metabolomics = c(856L, 251L),
  combat_proteomics   = c(856L, 457L),
  pamper_metabolomics = c(503L, 884L),
  pamper_proteomics   = c(331L, 1305L)
)

get_override <- function(key) {
  x <- FILE_OVERRIDE[[key]]
  if (is.null(x) || length(x) == 0L || is.na(x) || !nzchar(x)) {
    return(NA_character_)
  }
  x
}

is_default_rownames <- function(x) {
  if (is.null(x)) return(TRUE)
  identical(as.character(x), as.character(seq_len(length(x))))
}

numeric_matrix_from_object <- function(x) {
  # Return NULL if an object is not a usable numeric matrix/data frame.
  if (is.matrix(x)) {
    m <- x
    suppressWarnings(storage.mode(m) <- "numeric")
    if (nrow(m) < 5L || ncol(m) < 5L) return(NULL)
    return(m)
  }

  if (is.data.frame(x) || tibble::is_tibble(x)) {
    df <- as.data.frame(x, check.names = FALSE)
    if (nrow(df) < 5L || ncol(df) < 5L) return(NULL)

    id_candidates <- which(
      tolower(gsub("[^a-z0-9]", "", names(df))) %in%
        c("sampleid", "sample", "sampleidentifier", "specimenid",
          "observationid", "samplekey")
    )

    sample_ids <- NULL
    if (length(id_candidates) > 0L) {
      sample_ids <- as.character(df[[id_candidates[1L]]])
      df <- df[, -id_candidates[1L], drop = FALSE]
    }

    numeric_like <- vapply(df, function(z) {
      if (is.numeric(z) || is.integer(z)) return(TRUE)
      zz <- suppressWarnings(as.numeric(as.character(z)))
      mean(!is.na(zz) | is.na(z)) >= 0.95
    }, logical(1))

    df <- df[, numeric_like, drop = FALSE]
    if (ncol(df) < 5L) return(NULL)

    converted <- lapply(df, function(z) {
      suppressWarnings(as.numeric(as.character(z)))
    })

    m <- do.call(cbind, converted)
    storage.mode(m) <- "numeric"
    colnames(m) <- names(df)

    if (!is.null(sample_ids) && length(sample_ids) == nrow(m)) {
      rownames(m) <- sample_ids
    } else if (!is_default_rownames(rownames(x))) {
      rownames(m) <- rownames(x)
    }

    return(m)
  }

  NULL
}

collect_object_nodes <- function(x, node = "root", depth = 0L) {
  if (depth > 10L) return(list())

  out <- list()

  if (is.matrix(x) || is.data.frame(x) || tibble::is_tibble(x)) {
    out[[node]] <- x
    return(out)
  }

  if (is.list(x)) {
    nms <- names(x)
    for (i in seq_along(x)) {
      child_name <- if (!is.null(nms) && nzchar(nms[i])) {
        nms[i]
      } else {
        paste0("item", i)
      }
      child <- collect_object_nodes(
        x[[i]],
        node = paste0(node, "$", child_name),
        depth = depth + 1L
      )
      out <- c(out, child)
    }
  }

  out
}

extract_numeric_matrices <- function(rds_object) {
  nodes <- collect_object_nodes(rds_object)
  out <- list()

  for (nm in names(nodes)) {
    m <- numeric_matrix_from_object(nodes[[nm]])
    if (!is.null(m)) out[[nm]] <- m
  }

  out
}

find_matrix_rds <- function(dataset, assay, expected_dim, override_key) {
  override <- get_override(override_key)

  if (!is.na(override)) {
    if (!file.exists(override)) stop("Override RDS does not exist: ", override)
    return(override)
  }

  files <- all_project_files()
  rds_files <- files[tolower(tools::file_ext(files)) == "rds"]

  if (length(rds_files) == 0L) {
    stop("No RDS files were found under PROJECT_ROOT.")
  }

  low <- tolower(normalise_path(rds_files))

  if (dataset == "COMBAT") {
    keep_dataset <- grepl("combat", low)
  } else {
    keep_dataset <- grepl("pamper", low)
  }

  if (assay == "metabolomics") {
    keep_assay <- grepl("metabol", low)
  } else {
    keep_assay <- grepl("proteom|protein|soma", low)
  }

  exclude <- grepl(
    "sensitivity|legacy|no.?floor|feature.?mask|sample.?mask|qc.?summary|timepoint.?normalized",
    low
  )

  candidates <- rds_files[keep_dataset & keep_assay & !exclude]

  if (length(candidates) == 0L) {
    discovery <- data.frame(
      path = normalise_path(rds_files),
      stringsAsFactors = FALSE
    )
    write_csv_safe(
      discovery,
      file.path(OUTPUT_ROOT, "00_logs", "all_RDS_file_discovery.csv")
    )
    stop(
      "Could not find an RDS candidate for ", dataset, " ", assay,
      ". See 00_logs/all_RDS_file_discovery.csv. ",
      "Set FILE_OVERRIDE in Section 0 to the exact primary RDS path."
    )
  }

  scored <- list()

  for (p in candidates) {
    obj <- tryCatch(readRDS(p), error = function(e) NULL)
    if (is.null(obj)) next

    mats <- extract_numeric_matrices(obj)
    for (nm in names(mats)) {
      m <- mats[[nm]]
      d <- dim(m)

      exact <- identical(as.integer(d), as.integer(expected_dim))
      transposed <- identical(as.integer(rev(d)), as.integer(expected_dim))

      if (exact || transposed) {
        path_low <- tolower(paste(p, nm))
        score <- 0
        if (grepl("primary", path_low)) score <- score + 10
        if (grepl("primary.matrix", path_low)) score <- score + 5
        if (grepl("01_processed", path_low)) score <- score + 3
        if (grepl("/stage1/", path_low)) score <- score + 4
        if (grepl("sensitivity|legacy|timepoint", path_low)) score <- score - 20

        scored[[length(scored) + 1L]] <- data.frame(
          path = p,
          node = nm,
          nrow = d[1],
          ncol = d[2],
          transposed = transposed,
          score = score,
          stringsAsFactors = FALSE
        )
      }
    }
  }

  if (length(scored) == 0L) {
    cand_df <- data.frame(path = normalise_path(candidates))
    write_csv_safe(
      cand_df,
      file.path(OUTPUT_ROOT, "00_logs",
                paste0(dataset, "_", assay, "_RDS_candidates.csv"))
    )
    stop(
      "RDS candidates were found but none contained the expected matrix dimensions ",
      paste(expected_dim, collapse = " x "),
      " for ", dataset, " ", assay, ". See 00_logs."
    )
  }

  scored_df <- dplyr::bind_rows(scored) %>%
    arrange(desc(score), path)

  write_csv_safe(
    scored_df,
    file.path(
      OUTPUT_ROOT, "00_logs",
      paste0(dataset, "_", assay, "_matrix_candidate_audit.csv")
    )
  )

  best_score <- max(scored_df$score, na.rm = TRUE)
  best <- scored_df %>% filter(score == best_score)

  if (nrow(best) > 1L) {
    stop(
      "More than one equally ranked primary matrix candidate for ",
      dataset, " ", assay, ". Set FILE_OVERRIDE in Section 0. ",
      "See the matrix_candidate_audit.csv file."
    )
  }

  best$path[1]
}

# =============================================================================
# 5. LOAD MATRIX AND EXTRACT EMBEDDED METADATA
# =============================================================================

extract_metadata_tables <- function(rds_object) {
  nodes <- collect_object_nodes(rds_object)
  out <- list()

  for (nm in names(nodes)) {
    x <- nodes[[nm]]
    if (!(is.data.frame(x) || tibble::is_tibble(x))) next

    df <- as.data.frame(x, check.names = FALSE)
    if (nrow(df) < 5L || ncol(df) < 2L) next

    cn <- tolower(gsub("[^a-z0-9]", "", names(df)))
    has_sample <- any(cn %in% c(
      "sampleid", "sample", "sampleidentifier", "specimenid",
      "observationid", "samplekey"
    ))
    has_meta <- any(grepl(
      "subject|participant|patient|donor|time|visit|group|condition|status",
      cn
    ))

    if (has_sample && has_meta) out[[nm]] <- df
  }

  out
}

load_primary_matrix <- function(dataset, assay, expected_dim, override_key) {
  path <- find_matrix_rds(
    dataset = dataset,
    assay = assay,
    expected_dim = expected_dim,
    override_key = override_key
  )

  obj <- readRDS(path)
  matrices <- extract_numeric_matrices(obj)

  valid <- list()
  for (nm in names(matrices)) {
    m <- matrices[[nm]]
    if (identical(as.integer(dim(m)), as.integer(expected_dim))) {
      valid[[nm]] <- m
    } else if (identical(as.integer(rev(dim(m))), as.integer(expected_dim))) {
      valid[[nm]] <- t(m)
    }
  }

  if (length(valid) == 0L) {
    stop("The selected RDS no longer contains the expected matrix: ", path)
  }

  # Select the best matrix node inside the chosen RDS.
  # Prefer an explicitly named primary/matrix node; if still ambiguous, stop.
  valid_names <- names(valid)
  node_score <- vapply(valid_names, function(nm) {
    z <- tolower(nm)
    score <- 0
    if (grepl("primary", z)) score <- score + 10
    if (grepl("matrix", z)) score <- score + 5
    if (grepl("sensitivity|legacy|mask", z)) score <- score - 20
    score
  }, numeric(1))

  best_nodes <- valid_names[node_score == max(node_score)]
  if (length(best_nodes) > 1L) {
    stop(
      "The selected RDS contains multiple equally ranked matrices for ",
      dataset, " ", assay, ". Please provide the correct primary RDS or ",
      "Simplify the RDS object. Candidate nodes: ",
      paste(best_nodes, collapse = "; ")
    )
  }
  selected_node <- best_nodes[1L]

  m <- valid[[selected_node]]
  storage.mode(m) <- "numeric"

  if (is.null(rownames(m)) || is_default_rownames(rownames(m))) {
    warning(
      dataset, " ", assay,
      ": matrix row names are absent/default. Sample matching will require ",
      "an explicit sample_id column and will not assume row order."
    )
  }

  if (is.null(colnames(m))) {
    colnames(m) <- paste0("feature_", seq_len(ncol(m)))
  }

  original_feature_ids <- colnames(m)
  internal_feature_ids <- make.unique(as.character(original_feature_ids))
  colnames(m) <- internal_feature_ids

  attr(m, "original_feature_ids") <- original_feature_ids

  list(
    matrix = m,
    path = path,
    rds_object = obj,
    embedded_metadata = extract_metadata_tables(obj),
    matrix_node = selected_node
  )
}

# =============================================================================
# 6. SAMPLE-MAP DISCOVERY AND METADATA NORMALISATION
# =============================================================================

normalise_colnames <- function(x) {
  tolower(gsub("[^a-z0-9]", "", x))
}

find_column <- function(df, exact = character(), pattern = NULL) {
  nms <- names(df)
  nms_norm <- normalise_colnames(nms)
  exact_norm <- normalise_colnames(exact)

  hit <- which(nms_norm %in% exact_norm)
  if (length(hit) > 0L) return(nms[hit[1L]])

  if (!is.null(pattern)) {
    hit <- which(grepl(pattern, nms_norm))
    if (length(hit) > 0L) return(nms[hit[1L]])
  }

  NA_character_
}

normalise_subject_id <- function(x) {
  x <- trimws(as.character(x))
  x[x %in% c("", "NA", "N/A", "NULL", "-", "unknown")] <- NA_character_
  x <- gsub("^C-", "C_", x, ignore.case = TRUE)
  x <- gsub("^C([0-9])", "C_\\1", x, ignore.case = TRUE)
  x
}

parse_combat_subject_from_sample <- function(x) {
  x <- as.character(x)
  hit <- stringr::str_extract(
    x,
    regex("C[-_]?[0-9]{1,3}", ignore_case = TRUE)
  )
  hit <- toupper(hit)
  hit <- gsub("^C-?", "C_", hit)
  hit
}

parse_timepoint <- function(x, dataset) {
  raw <- tolower(trimws(as.character(x)))
  raw[raw %in% c("", "na", "n/a", "null", "-", "unknown")] <- NA_character_

  out <- rep(NA_character_, length(raw))

  is_control <- !is.na(raw) & grepl(
    "healthy|control|\\bhc\\b|normal control",
    raw,
    perl = TRUE
  )
  out[is_control] <- "HC"

  if (dataset == "COMBAT") {
    idx <- which(!is.na(raw) & is.na(out))
    z <- raw[idx]

    out[idx[grepl("field|prehospital|pre.hospital", z)]] <- "Field"

    idx2 <- which(!is.na(raw) & is.na(out))
    z2 <- raw[idx2]
    out[idx2[grepl("\\bed\\b|emergency department|emergency", z2,
                   perl = TRUE)]] <- "ED"

    idx3 <- which(!is.na(raw) & is.na(out))
    z3 <- raw[idx3]

    hour_values <- c(168, 120, 72, 48, 24, 12, 6, 4, 2, 0)
    for (h in hour_values) {
      pat <- paste0(
        "(^|[^0-9])", h,
        "\\s*(h|hr|hrs|hour|hours)?([^0-9]|$)"
      )
      hit <- grepl(pat, z3, perl = TRUE)
      if (any(hit)) {
        out[idx3[hit]] <- paste0("Hour", h)
      }
    }

    # Handle explicit labels such as Hour2, Hour_24, H72.
    idx4 <- which(!is.na(raw) & is.na(out))
    z4 <- raw[idx4]
    for (h in hour_values) {
      hit <- grepl(
        paste0("(hour|hr|h)[ _-]*", h, "(\\b|$)"),
        z4,
        perl = TRUE
      )
      if (any(hit)) out[idx4[hit]] <- paste0("Hour", h)
    }

  } else if (dataset == "PAMPer_metabolomics") {
    idx <- which(!is.na(raw) & is.na(out))
    z <- raw[idx]

    out[idx[grepl("\\bed\\b|emergency department", z, perl = TRUE)]] <- "ED"

    idx2 <- which(!is.na(raw) & is.na(out))
    z2 <- raw[idx2]
    out[idx2[grepl("(^|[^0-9])0\\s*(h|hr|hrs|hour|hours)?([^0-9]|$)|baseline",
                   z2, perl = TRUE)]] <- "0h"

    idx3 <- which(!is.na(raw) & is.na(out))
    z3 <- raw[idx3]
    out[idx3[grepl("(^|[^0-9])24\\s*(h|hr|hrs|hour|hours)?([^0-9]|$)",
                   z3, perl = TRUE)]] <- "24h"

    idx4 <- which(!is.na(raw) & is.na(out))
    z4 <- raw[idx4]
    out[idx4[grepl("(^|[^0-9])72\\s*(h|hr|hrs|hour|hours)?([^0-9]|$)",
                   z4, perl = TRUE)]] <- "72h"

  } else if (dataset == "PAMPer_proteomics") {
    idx <- which(!is.na(raw) & is.na(out))
    z <- raw[idx]

    out[idx[grepl("\\bed\\b|emergency department|admission",
                  z, perl = TRUE)]] <- "ED"

    idx2 <- which(!is.na(raw) & is.na(out))
    z2 <- raw[idx2]
    out[idx2[grepl("(^|[^0-9])24\\s*(h|hr|hrs|hour|hours)?([^0-9]|$)",
                   z2, perl = TRUE)]] <- "24h"

    idx3 <- which(!is.na(raw) & is.na(out))
    z3 <- raw[idx3]
    out[idx3[grepl("(^|[^0-9])72\\s*(h|hr|hrs|hour|hours)?([^0-9]|$)",
                   z3, perl = TRUE)]] <- "72h"
  }

  out
}

normalise_metadata_table <- function(df, dataset, assay, source_label = "") {
  df <- as.data.frame(df, check.names = FALSE)

  sample_col <- find_column(
    df,
    exact = c("sample_id", "sample", "sampleid", "sample_name",
              "specimen_id", "observation_id", "sample_key",
              "sample_identifier"),
    pattern = "^(sampleid|sample|specimenid|observationid|samplekey)$"
  )

  subject_col <- find_column(
    df,
    exact = c("subject_id", "participant_id", "patient_id",
              "donor_id", "subject", "participant", "patient",
              "participant_token", "subject_token", "patient_token"),
    pattern = "(subject|participant|patient|donor).*(id|token)$"
  )

  time_col <- find_column(
    df,
    exact = c("timepoint", "time_point", "time", "visit",
              "visit_time", "collection_time", "time_after_injury",
              "time_post_injury", "sampling_time", "time_label"),
    pattern = "(timepoint|time|visit)"
  )

  group_col <- find_column(
    df,
    exact = c("group", "cohort", "condition", "status",
              "sample_group", "case_control", "phenotype"),
    pattern = "(group|cohort|condition|status|phenotype)"
  )

  if (is.na(sample_col)) {
    rn <- rownames(df)
    if (!is_default_rownames(rn)) {
      df$.__sample_id_from_rownames <- rn
      sample_col <- ".__sample_id_from_rownames"
    }
  }

  if (is.na(sample_col)) return(NULL)

  out <- data.frame(
    sample_id = trimws(as.character(df[[sample_col]])),
    stringsAsFactors = FALSE
  )

  out$subject_id <- if (!is.na(subject_col)) {
    normalise_subject_id(df[[subject_col]])
  } else {
    NA_character_
  }

  raw_time <- if (!is.na(time_col)) {
    as.character(df[[time_col]])
  } else {
    out$sample_id
  }

  out$timepoint_raw <- raw_time
  out$timepoint <- parse_timepoint(raw_time, dataset)

  if (!is.na(group_col)) {
    out$group_raw <- as.character(df[[group_col]])
  } else {
    out$group_raw <- NA_character_
  }

  # If the sample group identifies a healthy control, use HC as its state.
  control_from_group <- !is.na(out$group_raw) &
    grepl("healthy|control|\\bhc\\b", tolower(out$group_raw), perl = TRUE)

  control_from_sample <- grepl(
    "(^|[_-])HC([_-]|$)|healthy|control",
    out$sample_id,
    ignore.case = TRUE,
    perl = TRUE
  )

  out$timepoint[control_from_group | control_from_sample] <- "HC"

  # COMBAT patient IDs may be recoverable from the published anonymous C_### key.
  # This parsing is used only if an explicit subject ID is absent.
  if (dataset == "COMBAT") {
    missing_subject <- is.na(out$subject_id)
    out$subject_id[missing_subject] <-
      parse_combat_subject_from_sample(out$sample_id[missing_subject])

    # IMPORTANT: timepoint can be NA for samples not yet classified.
    # Never use a logical index containing NA for replacement assignment.
    is_hc <- !is.na(out$timepoint) & out$timepoint == "HC"
    fill_hc <- is_hc & is.na(out$subject_id)
    out$subject_id[fill_hc] <-
      paste0("HC_", out$sample_id[fill_hc])
  }

  # Do not infer PAMPer metabolomics patient IDs from PAMP tokens.
  # For PAMPer proteomics, the subject ID must be present in the sample map.
  if (dataset == "PAMPer_proteomics") {
    out$subject_id <- normalise_subject_id(out$subject_id)
  }

  out$source_label <- source_label
  out
}

find_external_sample_maps <- function(dataset) {
  files <- all_project_files()
  tab_files <- files[
    tolower(tools::file_ext(files)) %in% c("csv", "tsv", "txt", "xlsx", "xls")
  ]

  low <- tolower(normalise_path(tab_files))

  if (dataset == "COMBAT") {
    ds_hit <- grepl("combat", low)
  } else {
    ds_hit <- grepl("pamper", low)
  }

  name_hit <- grepl(
    "sample.?map|sample.?metadata|sample.?manifest|sample.?annotation|sample.?key|metadata",
    low
  )

  # Also consider generic sample_map.csv files in the Stage1 folders.
  generic_hit <- grepl("sample.?map", basename(low))

  tab_files[(ds_hit & name_hit) | generic_hit]
}

load_sample_metadata <- function(bundle, dataset, assay, override_key, matrix) {
  override <- SAMPLE_MAP_OVERRIDE[[override_key]]

  candidate_tables <- list()

  # Embedded metadata takes priority because it may have been stored with the RDS.
  if (length(bundle$embedded_metadata) > 0L) {
    for (nm in names(bundle$embedded_metadata)) {
      candidate_tables[[paste0("embedded:", nm)]] <-
        bundle$embedded_metadata[[nm]]
    }
  }

  if (!is.null(override) && length(override) > 0L &&
      !is.na(override) && nzchar(override)) {
    if (!file.exists(override)) stop("Sample-map override does not exist: ", override)
    candidate_tables[[paste0("override:", basename(override))]] <-
      read_table_file(override)
  } else {
    external <- find_external_sample_maps(dataset)
    for (p in external) {
      key <- paste0("file:", p)
      if (key %in% names(candidate_tables)) next
      tab <- tryCatch(read_table_file(p), error = function(e) NULL)
      if (!is.null(tab)) candidate_tables[[key]] <- tab
    }
  }

  if (length(candidate_tables) == 0L) {
    stop(
      "No embedded or external sample map was found for ",
      dataset, " ", assay, "."
    )
  }

  matrix_ids <- rownames(matrix)
  if (is.null(matrix_ids) || is_default_rownames(matrix_ids)) {
    stop(
      dataset, " ", assay,
      ": the matrix has no explicit sample IDs in its row names. ",
      "The script will not align metadata by row order. ",
      "Please provide an RDS containing sample IDs or an explicit sample_id ",
      "column attached to the matrix."
    )
  }

  best <- NULL
  best_score <- -Inf
  best_name <- NA_character_

  for (nm in names(candidate_tables)) {
    norm <- normalise_metadata_table(
      candidate_tables[[nm]], dataset, assay, source_label = nm
    )
    if (is.null(norm)) next

    norm$sample_id <- trimws(as.character(norm$sample_id))
    norm <- norm[!is.na(norm$sample_id) & norm$sample_id != "", , drop = FALSE]

    if (anyDuplicated(norm$sample_id)) {
      # Do not silently choose one of duplicated sample-map rows.
      next
    }

    matched <- sum(matrix_ids %in% norm$sample_id)
    match_rate <- matched / length(matrix_ids)

    score <- match_rate * 100
    if (any(!is.na(norm$subject_id))) score <- score + 5
    if (any(!is.na(norm$timepoint))) score <- score + 5
    if (grepl("embedded:", nm)) score <- score + 3
    if (grepl("override:", nm)) score <- score + 20

    if (score > best_score) {
      best <- norm
      best_score <- score
      best_name <- nm
    }
  }

  if (is.null(best)) {
    stop("No usable sample map could be parsed for ", dataset, " ", assay, ".")
  }

  idx <- match(matrix_ids, best$sample_id)
  match_rate <- mean(!is.na(idx))

  if (match_rate < 0.95) {
    unmatched <- data.frame(
      matrix_sample_id = matrix_ids[is.na(idx)],
      stringsAsFactors = FALSE
    )
    write_csv_safe(
      unmatched,
      file.path(
        OUTPUT_ROOT, "01_input_validation",
        paste0(dataset, "_", assay, "_unmatched_matrix_sample_ids.csv")
      )
    )
    stop(
      dataset, " ", assay, ": only ",
      round(match_rate * 100, 1),
      "% of matrix sample IDs matched the sample map. ",
      "See unmatched_matrix_sample_ids.csv. No row-order matching was attempted."
    )
  }

  meta <- best[idx[!is.na(idx)], , drop = FALSE]
  m <- matrix[!is.na(idx), , drop = FALSE]
  original_feature_ids <- attr(matrix, "original_feature_ids")
  if (!is.null(original_feature_ids)) {
    attr(m, "original_feature_ids") <- original_feature_ids
  }

  if (nrow(meta) != nrow(m)) stop("Internal matrix/metadata alignment error.")

  rownames(meta) <- meta$sample_id
  rownames(m) <- meta$sample_id

  list(
    matrix = m,
    metadata = meta,
    source = best_name,
    match_rate = match_rate
  )
}

# =============================================================================
# 7. METADATA CLEAN-UP, TIMEPOINT LEVELS, AND INPUT AUDIT
# =============================================================================

time_levels_for <- function(dataset) {
  if (dataset == "COMBAT") {
    return(c(
      "HC", "Field", "ED", "Hour2", "Hour4", "Hour6", "Hour12",
      "Hour24", "Hour48", "Hour72", "Hour120", "Hour168"
    ))
  }
  if (dataset == "PAMPer_metabolomics") {
    return(c("HC", "0h", "24h", "72h", "ED"))
  }
  if (dataset == "PAMPer_proteomics") {
    return(c("ED", "24h", "72h"))
  }
  character()
}

finalise_metadata <- function(meta, dataset, assay) {
  meta$sample_id <- as.character(meta$sample_id)
  meta$subject_id <- normalise_subject_id(meta$subject_id)
  meta$timepoint <- as.character(meta$timepoint)

  # If group indicates a healthy control but the timepoint field was missing,
  # the normalisation step above should already have set HC.
  if (dataset == "COMBAT") {
    # Use unique subject IDs for controls only if no donor ID is supplied.
    hc <- !is.na(meta$timepoint) & meta$timepoint == "HC"
    fill_hc <- hc & (is.na(meta$subject_id) | meta$subject_id == "")
    meta$subject_id[fill_hc] <- paste0("HC_", meta$sample_id[fill_hc])
  }

  lev <- time_levels_for(dataset)
  meta$timepoint <- factor(meta$timepoint, levels = lev, ordered = FALSE)

  if (dataset == "COMBAT") {
    if (any(is.na(meta$subject_id))) {
      stop("COMBAT subject_id is missing for some samples; inspect sample map.")
    }
    if (any(is.na(meta$timepoint))) {
      log_message("COMBAT rows with unclassified timepoint: ",
                  sum(is.na(meta$timepoint)))
    }
  }

  if (dataset == "PAMPer_proteomics") {
    if (any(is.na(meta$subject_id))) {
      stop(
        "PAMPer proteomics primary analysis requires an explicit subject_id ",
        "for every included sample. Do not substitute an unverified token."
      )
    }
    if (any(is.na(meta$timepoint))) {
      log_message("PAMPer proteomics rows with unclassified timepoint: ",
                  sum(is.na(meta$timepoint)))
    }
  }

  meta
}

input_audit_row <- function(dataset, assay, bundle, aligned, expected_dim) {
  m <- aligned$matrix
  meta <- aligned$metadata

  data.frame(
    dataset = dataset,
    assay = assay,
    rds_path = normalise_path(bundle$path),
    matrix_node = bundle$matrix_node,
    n_observations_matrix = nrow(m),
    n_features_matrix = ncol(m),
    expected_observations = expected_dim[1],
    expected_features = expected_dim[2],
    n_sample_map_rows_matched = nrow(meta),
    sample_map_source = aligned$source,
    sample_match_rate = aligned$match_rate,
    n_subjects_nonmissing = dplyr::n_distinct(
      meta$subject_id[!is.na(meta$subject_id)]
    ),
    n_timepoints_nonmissing = dplyr::n_distinct(
      as.character(meta$timepoint[!is.na(meta$timepoint)])
    ),
    matrix_missing_fraction = mean(is.na(m)),
    matrix_infinite_values = sum(is.infinite(m)),
    matrix_sha256 = sha256_file(bundle$path),
    stringsAsFactors = FALSE
  )
}

write_timepoint_counts <- function(meta, dataset, assay) {
  out <- meta %>%
    mutate(timepoint = as.character(timepoint)) %>%
    group_by(timepoint, .drop = FALSE) %>%
    summarise(
      n_observations = n(),
      n_subjects = n_distinct(subject_id[!is.na(subject_id)]),
      .groups = "drop"
    ) %>%
    mutate(dataset = dataset, assay = assay) %>%
    select(dataset, assay, timepoint, n_observations, n_subjects)

  write_csv_safe(
    out,
    file.path(
      OUTPUT_ROOT, "01_input_validation",
      paste0(dataset, "_", assay, "_sample_counts_by_timepoint.csv")
    )
  )
  out
}


write_longitudinal_pairing_audit <- function(meta, dataset, assay) {
  out_dir <- file.path(OUTPUT_ROOT, "01_input_validation")
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  if (dataset %in% c("COMBAT", "PAMPer") &&
      assay %in% c("metabolomics", "proteomics") &&
      !(dataset == "PAMPer" && assay == "metabolomics")) {

    dat <- meta %>%
      mutate(timepoint = as.character(timepoint)) %>%
      filter(!is.na(subject_id), !is.na(timepoint))

    subject_profile <- dat %>%
      group_by(subject_id) %>%
      summarise(
        n_observations = n(),
        n_distinct_timepoints = n_distinct(timepoint),
        observed_timepoints = paste(
          sort(unique(timepoint)), collapse = ";"
        ),
        .groups = "drop"
      )

    if (dataset == "PAMPer" && assay == "proteomics") {
      required_tp <- c("ED", "24h", "72h")
      subject_profile$complete_ED_24h_72h <- vapply(
        strsplit(subject_profile$observed_timepoints, ";", fixed = TRUE),
        function(z) all(required_tp %in% z),
        logical(1)
      )
    } else {
      subject_profile$complete_ED_24h_72h <- NA
    }

    write_csv_safe(
      subject_profile,
      file.path(
        out_dir,
        paste0(dataset, "_", assay, "_subject_timepoint_pairing_audit.csv")
      )
    )

    summary <- data.frame(
      dataset = dataset,
      assay = assay,
      n_subjects = nrow(subject_profile),
      n_subjects_with_repeated_observations =
        sum(subject_profile$n_observations >= 2L),
      n_subjects_with_3_or_more_timepoints =
        sum(subject_profile$n_distinct_timepoints >= 3L),
      n_complete_ED_24h_72h = if (
        "complete_ED_24h_72h" %in% names(subject_profile)
      ) {
        sum(subject_profile$complete_ED_24h_72h, na.rm = TRUE)
      } else {
        NA_integer_
      },
      stringsAsFactors = FALSE
    )

    write_csv_safe(
      summary,
      file.path(
        out_dir,
        paste0(dataset, "_", assay, "_pairing_summary.csv")
      )
    )

    return(invisible(list(profile = subject_profile, summary = summary)))
  }

  if (dataset == "PAMPer" && assay == "metabolomics") {
    # PAMP-prefixed strings are retained as candidate sample tokens only.
    # They are NOT promoted to verified patient identifiers.
    token_audit <- meta %>%
      mutate(
        candidate_token = stringr::str_extract(
          sample_id, regex("PAMP[0-9]+", ignore_case = TRUE)
        ),
        timepoint = as.character(timepoint)
      ) %>%
      filter(!is.na(candidate_token), !is.na(timepoint)) %>%
      count(candidate_token, timepoint, name = "n_samples") %>%
      mutate(
        duplicate_candidate_token_timepoint = n_samples > 1L,
        identity_status = "Candidate token only; not a verified patient ID"
      )

    write_csv_safe(
      token_audit,
      file.path(
        out_dir,
        "PAMPer_metabolomics_candidate_token_timepoint_audit.csv"
      )
    )

    write_csv_safe(
      token_audit %>% filter(duplicate_candidate_token_timepoint),
      file.path(
        out_dir,
        "PAMPer_metabolomics_duplicate_candidate_token_timepoints.csv"
      )
    )

    token_summary <- data.frame(
      dataset = dataset,
      assay = assay,
      n_samples_with_candidate_token =
        sum(!is.na(stringr::str_extract(
          meta$sample_id, regex("PAMP[0-9]+", ignore_case = TRUE)
        ))),
      n_candidate_tokens = dplyr::n_distinct(
        stringr::str_extract(
          meta$sample_id, regex("PAMP[0-9]+", ignore_case = TRUE)
        ),
        na.rm = TRUE
      ),
      n_duplicate_token_timepoint_combinations =
        sum(token_audit$duplicate_candidate_token_timepoint),
      identity_status =
        "Descriptive candidate-token audit; not patient-level pairing",
      stringsAsFactors = FALSE
    )

    write_csv_safe(
      token_summary,
      file.path(
        out_dir,
        "PAMPer_metabolomics_candidate_token_audit_summary.csv"
      )
    )

    return(invisible(list(
      token_audit = token_audit,
      summary = token_summary
    )))
  }

  invisible(NULL)
}

# =============================================================================
# 8. LOAD ALL FOUR PRIMARY DATA LAYERS
# =============================================================================

log_message("Loading primary matrices.")

load_layer <- function(dataset, assay, expected_dim, override_key, map_key) {
  log_message("Loading ", dataset, " ", assay)

  bundle <- load_primary_matrix(
    dataset, assay, expected_dim, override_key
  )

  # Use assay-specific PAMPer labels for timepoint parsing and frozen level sets.
  metadata_dataset <- if (dataset == "PAMPer") {
    paste0("PAMPer_", assay)
  } else {
    dataset
  }

  aligned <- load_sample_metadata(
    bundle, metadata_dataset, assay, map_key, bundle$matrix
  )

  aligned$metadata <- finalise_metadata(
    aligned$metadata, metadata_dataset, assay
  )

  # Align matrix row names to the final metadata order.
  original_feature_ids <- attr(aligned$matrix, "original_feature_ids")
  aligned$matrix <- aligned$matrix[
    aligned$metadata$sample_id, , drop = FALSE
  ]
  if (!is.null(original_feature_ids)) {
    attr(aligned$matrix, "original_feature_ids") <- original_feature_ids
  }

  if (!identical(rownames(aligned$matrix), aligned$metadata$sample_id)) {
    stop("Final sample alignment failed for ", dataset, " ", assay)
  }

  list(
    matrix = aligned$matrix,
    metadata = aligned$metadata,
    bundle = bundle,
    aligned = aligned
  )
}

combat_met <- load_layer(
  "COMBAT", "metabolomics", EXPECTED$combat_metabolomics,
  "combat_metabolomics_rds", "combat_sample_map"
)

combat_prot <- load_layer(
  "COMBAT", "proteomics", EXPECTED$combat_proteomics,
  "combat_proteomics_rds", "combat_sample_map"
)

pamper_met <- load_layer(
  "PAMPer", "metabolomics", EXPECTED$pamper_metabolomics,
  "pamper_metabolomics_rds", "pamper_metabolomics_sample_map"
)

pamper_prot <- load_layer(
  "PAMPer", "proteomics", EXPECTED$pamper_proteomics,
  "pamper_proteomics_rds", "pamper_proteomics_sample_map"
)

# COMBAT metabolomics/proteomics should have the same observation IDs.
combat_id_check <- data.frame(
  sample_id = rownames(combat_met$matrix),
  in_metabolomics = TRUE,
  in_proteomics = rownames(combat_met$matrix) %in%
    rownames(combat_prot$matrix)
)

write_csv_safe(
  combat_id_check,
  file.path(OUTPUT_ROOT, "01_input_validation",
            "COMBAT_cross_omics_sample_ID_match.csv")
)

if (mean(combat_id_check$in_proteomics) < 0.99) {
  stop(
    "COMBAT metabolomics/proteomics sample IDs do not match at >=99%. ",
    "Do not perform cross-omics paired analyses until reconciled."
  )
}

# Save input audit.
audit <- bind_rows(
  input_audit_row(
    "COMBAT", "metabolomics", combat_met$bundle,
    combat_met$aligned, EXPECTED$combat_metabolomics
  ),
  input_audit_row(
    "COMBAT", "proteomics", combat_prot$bundle,
    combat_prot$aligned, EXPECTED$combat_proteomics
  ),
  input_audit_row(
    "PAMPer", "metabolomics", pamper_met$bundle,
    pamper_met$aligned, EXPECTED$pamper_metabolomics
  ),
  input_audit_row(
    "PAMPer", "proteomics", pamper_prot$bundle,
    pamper_prot$aligned, EXPECTED$pamper_proteomics
  )
)

write_csv_safe(
  audit,
  file.path(OUTPUT_ROOT, "01_input_validation",
            "Result1_input_matrix_audit.csv")
)

timepoint_counts <- bind_rows(
  write_timepoint_counts(combat_met$metadata, "COMBAT", "metabolomics"),
  write_timepoint_counts(combat_prot$metadata, "COMBAT", "proteomics"),
  write_timepoint_counts(pamper_met$metadata, "PAMPer", "metabolomics"),
  write_timepoint_counts(pamper_prot$metadata, "PAMPer", "proteomics")
)

write_csv_safe(
  timepoint_counts,
  file.path(OUTPUT_ROOT, "07_tables",
            "Result1_sample_counts_by_timepoint.csv")
)

# Reproducible participant/timepoint structure audit.
combat_met_pairing <- write_longitudinal_pairing_audit(
  combat_met$metadata, "COMBAT", "metabolomics"
)
combat_prot_pairing <- write_longitudinal_pairing_audit(
  combat_prot$metadata, "COMBAT", "proteomics"
)
pamper_prot_pairing <- write_longitudinal_pairing_audit(
  pamper_prot$metadata, "PAMPer", "proteomics"
)
pamper_met_token_audit <- write_longitudinal_pairing_audit(
  pamper_met$metadata, "PAMPer", "metabolomics"
)

# =============================================================================
# 9. FEATURE-LEVEL LINEAR MIXED MODEL
# =============================================================================

fit_one_lmm <- function(feature_index, matrix, metadata, dataset, assay,
                        reference_levels) {

  feature_id <- colnames(matrix)[feature_index]
  original_ids <- attr(matrix, "original_feature_ids")
  if (is.null(original_ids) || length(original_ids) != ncol(matrix)) {
    original_feature_id <- feature_id
  } else {
    original_feature_id <- as.character(original_ids[feature_index])
  }

  dat <- data.frame(
    sample_id = metadata$sample_id,
    subject_id = metadata$subject_id,
    timepoint = as.character(metadata$timepoint),
    value = as.numeric(matrix[, feature_index]),
    stringsAsFactors = FALSE
  )

  dat <- dat %>%
    filter(
      !is.na(value),
      is.finite(value),
      !is.na(subject_id),
      !is.na(timepoint),
      timepoint != ""
    )

  if (nrow(dat) < MIN_FEATURE_N) {
    return(list(
      omnibus = NULL, contrasts = NULL, means = NULL,
      diagnostic = data.frame(
        feature_id = original_feature_id,
        internal_feature_id = feature_id,
        status = "SKIPPED_LOW_N",
        n_observations = nrow(dat),
        n_subjects = n_distinct(dat$subject_id),
        n_repeated_subjects = 0L,
        error = NA_character_
      )
    ))
  }

  # Remove timepoint levels with insufficient feature-specific observations.
  tp_counts <- table(dat$timepoint)
  keep_tp <- names(tp_counts)[tp_counts >= MIN_SAMPLES_PER_TIMEPOINT]
  dat <- dat %>% filter(timepoint %in% keep_tp)

  model_levels <- if (dataset == "COMBAT") {
    time_levels_for("COMBAT")
  } else if (assay == "proteomics") {
    time_levels_for("PAMPer_proteomics")
  } else {
    time_levels_for("PAMPer_metabolomics")
  }

  dat$timepoint <- factor(
    dat$timepoint,
    levels = model_levels[model_levels %in% keep_tp]
  )
  dat$timepoint <- droplevels(dat$timepoint)

  n_subjects <- n_distinct(dat$subject_id)
  subject_counts <- table(dat$subject_id)
  n_repeated_subjects <- sum(subject_counts >= 2L)

  if (nrow(dat) < MIN_FEATURE_N ||
      n_subjects < MIN_SUBJECTS ||
      n_repeated_subjects < MIN_REPEATED_SUBJECTS ||
      nlevels(dat$timepoint) < 2L) {
    return(list(
      omnibus = NULL, contrasts = NULL, means = NULL,
      diagnostic = data.frame(
        feature_id = original_feature_id,
        internal_feature_id = feature_id,
        status = "SKIPPED_INSUFFICIENT_LONGITUDINAL_SUPPORT",
        n_observations = nrow(dat),
        n_subjects = n_subjects,
        n_repeated_subjects = n_repeated_subjects,
        error = NA_character_
      )
    ))
  }

  warnings_seen <- character()
  fit_error <- NA_character_

  fit <- withCallingHandlers(
    tryCatch(
      lmerTest::lmer(
        value ~ timepoint + (1 | subject_id),
        data = dat,
        REML = FALSE,
        control = lme4::lmerControl(
          optimizer = "bobyqa",
          optCtrl = list(maxfun = 200000),
          check.nobs.vs.nlev = "ignore"
        )
      ),
      error = function(e) {
        fit_error <<- conditionMessage(e)
        NULL
      }
    ),
    warning = function(w) {
      warnings_seen <<- c(warnings_seen, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )

  if (is.null(fit)) {
    return(list(
      omnibus = NULL, contrasts = NULL, means = NULL,
      diagnostic = data.frame(
        feature_id = original_feature_id,
        internal_feature_id = feature_id,
        status = "MODEL_ERROR",
        n_observations = nrow(dat),
        n_subjects = n_subjects,
        n_repeated_subjects = n_repeated_subjects,
        error = fit_error
      )
    ))
  }

  an <- tryCatch(
    as.data.frame(lmerTest::anova(
      fit, type = 3, ddf = "Satterthwaite"
    )),
    error = function(e) NULL
  )

  p_time <- NA_real_
  f_time <- NA_real_
  df1 <- NA_real_
  df2 <- NA_real_

  if (!is.null(an) && "timepoint" %in% rownames(an)) {
    row <- an["timepoint", , drop = FALSE]
    p_col <- grep("^Pr\\(", names(row), value = TRUE)
    f_col <- intersect(c("F.value", "F value"), names(row))
    df1_col <- intersect(c("NumDF", "Df"), names(row))
    df2_col <- intersect(c("DenDF"), names(row))

    if (length(p_col) > 0L) p_time <- as.numeric(row[[p_col[1L]]])
    if (length(f_col) > 0L) f_time <- as.numeric(row[[f_col[1L]]])
    if (length(df1_col) > 0L) df1 <- as.numeric(row[[df1_col[1L]]])
    if (length(df2_col) > 0L) df2 <- as.numeric(row[[df2_col[1L]]])
  }

  omnibus <- data.frame(
    dataset = dataset,
    assay = assay,
    feature_id = original_feature_id,
    internal_feature_id = feature_id,
    n_observations = nrow(dat),
    n_subjects = n_subjects,
    n_repeated_subjects = n_repeated_subjects,
    n_timepoints = nlevels(dat$timepoint),
    F_timepoint = f_time,
    df1 = df1,
    df2 = df2,
    p_timepoint = p_time,
    stringsAsFactors = FALSE
  )

  emm <- tryCatch(
    emmeans::emmeans(fit, ~ timepoint),
    error = function(e) NULL
  )

  means <- NULL
  contrast_tables <- list()

  if (!is.null(emm)) {
    means <- tryCatch(
      as.data.frame(summary(emm, infer = c(TRUE, TRUE))),
      error = function(e) NULL
    )

    if (!is.null(means)) {
      means$dataset <- dataset
      means$assay <- assay
      means$feature_id <- original_feature_id
      means$internal_feature_id <- feature_id
    }

    emm_levels <- as.character(emm@levels$timepoint)

    for (ref_name in reference_levels) {
      if (!ref_name %in% emm_levels) next
      if (length(emm_levels) < 2L) next

      ref_index <- match(ref_name, emm_levels)

      con <- tryCatch(
        emmeans::contrast(
          emm,
          method = "trt.vs.ctrl",
          ref = ref_index,
          adjust = "none"
        ),
        error = function(e) NULL
      )

      if (is.null(con)) next

      con_df <- tryCatch(
        as.data.frame(summary(con, infer = c(TRUE, TRUE))),
        error = function(e) NULL
      )

      if (is.null(con_df) || nrow(con_df) == 0L) next

      con_df$dataset <- dataset
      con_df$assay <- assay
      con_df$feature_id <- original_feature_id
      con_df$internal_feature_id <- feature_id
      con_df$reference_timepoint <- ref_name
      contrast_tables[[ref_name]] <- con_df
    }
  }

  contrasts_out <- if (length(contrast_tables) > 0L) {
    bind_rows(contrast_tables)
  } else {
    NULL
  }

  diag_status <- if (lme4::isSingular(fit, tol = 1e-4)) {
    "SINGULAR_FIT"
  } else if (length(warnings_seen) > 0L) {
    "FIT_WITH_WARNINGS"
  } else {
    "OK"
  }

  diagnostic <- data.frame(
    feature_id = original_feature_id,
    internal_feature_id = feature_id,
    status = diag_status,
    n_observations = nrow(dat),
    n_subjects = n_subjects,
    n_repeated_subjects = n_repeated_subjects,
    error = if (length(warnings_seen) > 0L) {
      paste(unique(warnings_seen), collapse = " | ")
    } else {
      NA_character_
    },
    stringsAsFactors = FALSE
  )

  list(
    omnibus = omnibus,
    contrasts = contrasts_out,
    means = means,
    diagnostic = diagnostic
  )
}

run_lmm_assay <- function(layer, dataset, assay, out_subdir,
                          reference_levels) {

  log_message("Starting feature-wise LMM: ", dataset, " ", assay)

  m <- layer$matrix
  meta <- layer$metadata

  # Model only samples with a recognised timepoint and subject identifier.
  usable <- !is.na(meta$timepoint) & !is.na(meta$subject_id)
  original_feature_ids <- attr(m, "original_feature_ids")
  m_use <- m[usable, , drop = FALSE]
  if (!is.null(original_feature_ids)) {
    attr(m_use, "original_feature_ids") <- original_feature_ids
  }
  meta_use <- meta[usable, , drop = FALSE]

  if (nrow(m_use) == 0L) {
    stop("No usable observations for ", dataset, " ", assay)
  }

  results <- vector("list", ncol(m_use))

  for (j in seq_len(ncol(m_use))) {
    if (j %% 50L == 0L) {
      log_message(dataset, " ", assay, ": fitted ", j,
                  " / ", ncol(m_use), " features")
    }

    results[[j]] <- fit_one_lmm(
      feature_index = j,
      matrix = m_use,
      metadata = meta_use,
      dataset = dataset,
      assay = assay,
      reference_levels = reference_levels
    )
  }

  bind_nonempty <- function(items) {
    items <- Filter(function(z) !is.null(z) && length(z) > 0L, items)
    if (length(items) == 0L) return(data.frame())
    dplyr::bind_rows(items)
  }

  omnibus <- bind_nonempty(lapply(results, `[[`, "omnibus"))
  contrasts <- bind_nonempty(lapply(results, `[[`, "contrasts"))
  means <- bind_nonempty(lapply(results, `[[`, "means"))
  diagnostics <- bind_nonempty(lapply(results, `[[`, "diagnostic"))

  if (nrow(omnibus) > 0L) {
    omnibus$q_BH <- p.adjust(omnibus$p_timepoint, method = "BH")
    omnibus <- omnibus %>% arrange(q_BH, p_timepoint)
  }

  if (nrow(contrasts) > 0L) {
    contrasts$q_BH_global <- p.adjust(contrasts$p.value, method = "BH")
    contrasts <- contrasts %>%
      group_by(reference_timepoint, contrast) %>%
      mutate(q_BH_within_contrast = p.adjust(p.value, method = "BH")) %>%
      ungroup() %>%
      arrange(reference_timepoint, q_BH_within_contrast)

    # The model estimates are on the original matrix scale.
    # COMBAT matrices are log2-transformed; PAMPer SOMA values are not
    # converted to fold changes here.
    if (dataset == "COMBAT") {
      contrasts$fold_change_2power_estimate <- 2^contrasts$estimate
      contrasts$fold_change_2power_lower <- 2^contrasts$lower.CL
      contrasts$fold_change_2power_upper <- 2^contrasts$upper.CL
    }
  }

  out_dir <- file.path(OUTPUT_ROOT, out_subdir)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  write_csv_safe(
    omnibus,
    file.path(out_dir, paste0(dataset, "_", assay, "_LMM_omnibus.csv"))
  )
  write_csv_safe(
    contrasts,
    file.path(out_dir, paste0(dataset, "_", assay, "_LMM_contrasts.csv"))
  )
  write_csv_safe(
    means,
    file.path(out_dir, paste0(dataset, "_", assay, "_LMM_emmeans.csv"))
  )
  write_csv_safe(
    diagnostics,
    file.path(out_dir, paste0(dataset, "_", assay, "_LMM_diagnostics.csv"))
  )

  list(
    omnibus = omnibus,
    contrasts = contrasts,
    means = means,
    diagnostics = diagnostics
  )
}

# =============================================================================
# 10. RUN PRIMARY LONGITUDINAL MODELS
# =============================================================================

old_contrasts <- getOption("contrasts")
options(contrasts = c("contr.sum", "contr.poly"))

combat_met_results <- run_lmm_assay(
  layer = combat_met,
  dataset = "COMBAT",
  assay = "metabolomics",
  out_subdir = "02_COMBAT_metabolomics",
  reference_levels = c("HC", "Field")
)

combat_prot_results <- run_lmm_assay(
  layer = combat_prot,
  dataset = "COMBAT",
  assay = "proteomics",
  out_subdir = "03_COMBAT_proteomics",
  reference_levels = c("HC", "Field")
)

pamper_prot_results <- run_lmm_assay(
  layer = pamper_prot,
  dataset = "PAMPer",
  assay = "proteomics",
  out_subdir = "04_PAMPer_proteomics",
  reference_levels = c("ED")
)

options(contrasts = old_contrasts)

# =============================================================================
# 11. PAMPer METABOLOMICS: DESCRIPTIVE ONLY
# =============================================================================

# Patient-level identity for PAMPer metabolomics is not treated as verified.
# Therefore, this section does not fit a repeated-measures model and does not
# report inferential p-values.

run_pamper_metabolomics_descriptive <- function(layer) {
  log_message("Starting PAMPer metabolomics descriptive analysis only.")

  m <- layer$matrix
  meta <- layer$metadata

  usable <- !is.na(meta$timepoint)
  original_feature_ids <- attr(m, "original_feature_ids")
  m_use <- m[usable, , drop = FALSE]
  if (!is.null(original_feature_ids)) {
    attr(m_use, "original_feature_ids") <- original_feature_ids
  }
  meta_use <- meta[usable, , drop = FALSE]

  if (nrow(m_use) == 0L) {
    stop("No PAMPer metabolomics observations have a recognised timepoint.")
  }

  feature_ids <- colnames(m_use)
  long <- as.data.frame(m_use, check.names = FALSE) %>%
    mutate(sample_id = rownames(m_use)) %>%
    pivot_longer(
      cols = all_of(feature_ids),
      names_to = "internal_feature_id",
      values_to = "value"
    ) %>%
    left_join(
      meta_use %>%
        select(sample_id, timepoint, group_raw, timepoint_raw),
      by = "sample_id"
    )

  summary_table <- long %>%
    group_by(internal_feature_id, timepoint) %>%
    summarise(
      n_observations_total = n(),
      n_observations_nonmissing = sum(!is.na(value)),
      missing_fraction = mean(is.na(value)),
      mean_value = if (all(is.na(value))) NA_real_ else mean(value, na.rm = TRUE),
      median_value = if (all(is.na(value))) NA_real_ else median(value, na.rm = TRUE),
      sd_value = if (sum(!is.na(value)) < 2L) NA_real_ else sd(value, na.rm = TRUE),
      .groups = "drop"
    )

  original_ids <- attr(m, "original_feature_ids")
  feature_map <- data.frame(
    internal_feature_id = colnames(m),
    feature_id = if (!is.null(original_ids) &&
                     length(original_ids) == ncol(m)) {
      as.character(original_ids)
    } else {
      colnames(m)
    },
    stringsAsFactors = FALSE
  )

  summary_table <- summary_table %>%
    left_join(feature_map, by = "internal_feature_id") %>%
    select(feature_id, internal_feature_id, everything())

  write_csv_safe(
    summary_table,
    file.path(
      OUTPUT_ROOT, "05_PAMPer_metabolomics_descriptive",
      "PAMPer_metabolomics_feature_by_timepoint_descriptive_summary.csv"
    )
  )

  # Sample counts by timepoint.
  sample_counts <- meta_use %>%
    mutate(timepoint = as.character(timepoint)) %>%
    group_by(timepoint) %>%
    summarise(
      n_samples = n(),
      .groups = "drop"
    )

  write_csv_safe(
    sample_counts,
    file.path(
      OUTPUT_ROOT, "05_PAMPer_metabolomics_descriptive",
      "PAMPer_metabolomics_descriptive_sample_counts.csv"
    )
  )

  # Descriptive heatmap: top variable features, without inferential testing.
  feature_sd <- apply(m_use, 2, sd, na.rm = TRUE)
  feature_sd[!is.finite(feature_sd)] <- NA_real_
  top_features <- names(sort(feature_sd, decreasing = TRUE, na.last = NA))
  top_features <- head(top_features, min(N_TOP_HEATMAP, length(top_features)))

  if (length(top_features) >= 2L) {
    heat_long <- long %>%
      filter(internal_feature_id %in% top_features) %>%
      group_by(internal_feature_id, timepoint) %>%
      summarise(
        mean_value = if (all(is.na(value))) NA_real_ else mean(value, na.rm = TRUE),
        .groups = "drop"
      )

    heat_wide <- heat_long %>%
      mutate(timepoint = as.character(timepoint)) %>%
      tidyr::pivot_wider(
        names_from = timepoint,
        values_from = mean_value
      )

    mean_by_time <- as.data.frame(heat_wide)
    rownames(mean_by_time) <- mean_by_time$internal_feature_id
    mean_by_time$internal_feature_id <- NULL
    mean_by_time <- as.matrix(mean_by_time)

    if (nrow(mean_by_time) >= 2L && ncol(mean_by_time) >= 2L) {
      row_sd <- apply(mean_by_time, 1, sd, na.rm = TRUE)
      keep <- is.finite(row_sd) & row_sd > 0
      mean_by_time <- mean_by_time[keep, , drop = FALSE]

      if (nrow(mean_by_time) >= 2L) {
        z <- t(scale(t(mean_by_time)))
        z[!is.finite(z)] <- NA_real_
        z <- z[stats::complete.cases(z), , drop = FALSE]

        if (nrow(z) >= 2L) {
        pdf(
          file.path(
            OUTPUT_ROOT, "06_figures",
            "Figure_R1_PAMPer_metabolomics_descriptive_heatmap.pdf"
          ),
          width = 10, height = 8
        )
        pheatmap::pheatmap(
          z,
          cluster_rows = TRUE,
          cluster_cols = FALSE,
          na_col = "grey90",
          main = "PAMPer metabolomics: descriptive timepoint patterns",
          fontsize = 7
        )
        dev.off()
        }
      }
    }
  }

  # Descriptive mean z-score plot for selected high-variance features.
  if (length(top_features) > 0L) {
    plot_dat <- long %>%
      filter(internal_feature_id %in% top_features) %>%
      group_by(internal_feature_id) %>%
      mutate(
        feature_z = if (sd(value, na.rm = TRUE) > 0) {
          (value - mean(value, na.rm = TRUE)) / sd(value, na.rm = TRUE)
        } else {
          NA_real_
        }
      ) %>%
      group_by(internal_feature_id, timepoint) %>%
      summarise(
        mean_z = mean(feature_z, na.rm = TRUE),
        n = sum(!is.na(feature_z)),
        .groups = "drop"
      )

    p <- ggplot(
      plot_dat,
      aes(x = timepoint, y = mean_z, group = internal_feature_id)
    ) +
      geom_line(alpha = 0.45, linewidth = 0.45) +
      geom_point(size = 1.2, alpha = 0.7) +
      theme_bw(base_size = 10) +
      labs(
        title = "PAMPer metabolomics: descriptive feature patterns",
        subtitle = "Exploratory display only; no patient-level inferential model",
        x = "Recorded sampling timepoint",
        y = "Mean feature-wise z-score"
      ) +
      theme(
        axis.text.x = element_text(angle = 35, hjust = 1),
        plot.title = element_text(face = "bold")
      )

    ggsave(
      file.path(
        OUTPUT_ROOT, "06_figures",
        "Figure_R1_PAMPer_metabolomics_descriptive_profiles.pdf"
      ),
      p, width = 10, height = 6
    )
    if (SAVE_PNG) {
      ggsave(
        file.path(
          OUTPUT_ROOT, "06_figures",
          "Figure_R1_PAMPer_metabolomics_descriptive_profiles.png"
        ),
        p, width = 10, height = 6, dpi = PNG_DPI
      )
    }
    if (SAVE_TIFF) {
      ggsave(
        file.path(
          OUTPUT_ROOT, "06_figures",
          "Figure_R1_PAMPer_metabolomics_descriptive_profiles.tiff"
        ),
        p, width = 10, height = 6, dpi = TIFF_DPI,
        compression = "lzw"
      )
    }
  }

  invisible(list(
    summary = summary_table,
    sample_counts = sample_counts
  ))
}

pamper_met_descriptive <- run_pamper_metabolomics_descriptive(pamper_met)

# =============================================================================
# 12. FIGURE GENERATION FOR LMM RESULTS
# =============================================================================

save_ggplot_formats <- function(plot, stem, width = 10, height = 7) {
  pdf_path <- file.path(OUTPUT_ROOT, "06_figures", paste0(stem, ".pdf"))
  ggsave(pdf_path, plot, width = width, height = height)

  if (SAVE_PNG) {
    ggsave(
      file.path(OUTPUT_ROOT, "06_figures", paste0(stem, ".png")),
      plot, width = width, height = height, dpi = PNG_DPI
    )
  }

  if (SAVE_TIFF) {
    ggsave(
      file.path(OUTPUT_ROOT, "06_figures", paste0(stem, ".tiff")),
      plot, width = width, height = height, dpi = TIFF_DPI,
      compression = "lzw"
    )
  }
}

make_lmm_figures <- function(results, dataset, assay, contrast_reference,
                             stem_prefix) {

  omni <- results$omnibus
  con <- results$contrasts
  means <- results$means

  if (nrow(omni) == 0L) return(invisible(NULL))

  # Volcano-like plot of omnibus timepoint association.
  volcano <- omni %>%
    mutate(
      neglog10_q = -log10(pmax(q_BH, .Machine$double.xmin)),
      significant = q_BH < 0.05
    )

  p_volcano <- ggplot(
    volcano,
    aes(x = F_timepoint, y = neglog10_q)
  ) +
    geom_point(aes(alpha = significant), size = 1.5, na.rm = TRUE) +
    scale_alpha_manual(values = c(`FALSE` = 0.45, `TRUE` = 0.9)) +
    theme_bw(base_size = 10) +
    labs(
      title = paste(dataset, assay, "global timepoint effects"),
      x = "F statistic for omnibus timepoint effect",
      y = expression(-log[10]("BH-adjusted q"))
    ) +
    theme(legend.position = "none")

  save_ggplot_formats(
    p_volcano,
    paste0(stem_prefix, "_omnibus_timepoint_associations"),
    width = 8, height = 6
  )

  # Top feature trajectory panels from model-estimated marginal means.
  if (!is.null(means) && nrow(means) > 0L) {
    top_ids <- omni %>%
      filter(!is.na(q_BH)) %>%
      arrange(q_BH, p_timepoint) %>%
      slice_head(n = N_TOP_TRAJECTORY) %>%
      pull(internal_feature_id)

    traj <- means %>%
      filter(internal_feature_id %in% top_ids) %>%
      mutate(
        timepoint = factor(
          as.character(timepoint),
          levels = time_levels_for(
            if (dataset == "COMBAT") "COMBAT" else
              if (assay == "proteomics") "PAMPer_proteomics" else
                "PAMPer_metabolomics"
          )
        )
      )

    if (nrow(traj) > 0L) {
      p_traj <- ggplot(
        traj,
        aes(x = timepoint, y = emmean, group = 1)
      ) +
        geom_line(linewidth = 0.45, colour = "grey35") +
        geom_point(size = 1.5) +
        geom_errorbar(
          aes(ymin = lower.CL, ymax = upper.CL),
          width = 0.15, linewidth = 0.35
        ) +
        facet_wrap(~ feature_id, scales = "free_y", ncol = 3) +
        theme_bw(base_size = 9) +
        labs(
          title = paste(dataset, assay, "top temporal features"),
          subtitle = paste0(
            "Model-estimated marginal means; reference category: ",
            contrast_reference
          ),
          x = "Timepoint",
          y = "Estimated marginal mean"
        ) +
        theme(
          axis.text.x = element_text(angle = 35, hjust = 1),
          strip.text = element_text(size = 7),
          plot.title = element_text(face = "bold")
        )

      save_ggplot_formats(
        p_traj,
        paste0(stem_prefix, "_top_feature_trajectories"),
        width = 12, height = 9
      )

      # Heatmap of estimated marginal means for the most significant features.
      hm <- traj %>%
        select(internal_feature_id, timepoint, emmean) %>%
        distinct() %>%
        pivot_wider(
          names_from = timepoint,
          values_from = emmean
        ) %>%
        as.data.frame()

      rownames(hm) <- hm$internal_feature_id
      hm$internal_feature_id <- NULL
      hm <- as.matrix(hm)

      if (nrow(hm) >= 2L && ncol(hm) >= 2L) {
        row_sd <- apply(hm, 1, sd, na.rm = TRUE)
        keep <- is.finite(row_sd) & row_sd > 0
        hm <- hm[keep, , drop = FALSE]

        if (nrow(hm) >= 2L) {
          z <- t(scale(t(hm)))
          z[!is.finite(z)] <- NA_real_
          z <- z[stats::complete.cases(z), , drop = FALSE]

          if (nrow(z) >= 2L) {
          pdf(
            file.path(
              OUTPUT_ROOT, "06_figures",
              paste0(stem_prefix, "_top_feature_heatmap.pdf")
            ),
            width = 10, height = 8
          )
          pheatmap::pheatmap(
            z,
            cluster_rows = TRUE,
            cluster_cols = FALSE,
            na_col = "grey90",
            main = paste(dataset, assay, "top feature timepoint heatmap"),
            fontsize = 7
          )
          dev.off()
          }
        }
      }
    }
  }

  # Contrast plot: effect estimates against the designated reference.
  if (!is.null(con) && nrow(con) > 0L) {
    con_ref <- con %>%
      filter(reference_timepoint == contrast_reference)

    if ("q_BH_within_contrast" %in% names(con_ref)) {
      con_ref$q_plot <- con_ref$q_BH_within_contrast
    } else if ("q_BH_global" %in% names(con_ref)) {
      con_ref$q_plot <- con_ref$q_BH_global
    } else {
      con_ref$q_plot <- NA_real_
    }

    con_ref$neglog10_q <- -log10(
      pmax(con_ref$q_plot, .Machine$double.xmin)
    )

    if (nrow(con_ref) > 0L) {
      p_con <- ggplot(
        con_ref,
        aes(x = estimate, y = neglog10_q)
      ) +
        geom_point(aes(alpha = q_plot < 0.05), size = 1.4, na.rm = TRUE) +
        geom_vline(xintercept = 0, linetype = 2, colour = "grey50") +
        scale_alpha_manual(values = c(`FALSE` = 0.45, `TRUE` = 0.9)) +
        theme_bw(base_size = 10) +
        labs(
          title = paste(dataset, assay, "contrasts versus", contrast_reference),
          x = "Estimated difference from reference",
          y = expression(-log[10]("BH-adjusted q"))
        ) +
        theme(legend.position = "none")

      save_ggplot_formats(
        p_con,
        paste0(stem_prefix, "_contrasts_vs_", contrast_reference),
        width = 8, height = 6
      )
    }
  }

  invisible(NULL)
}

make_lmm_figures(
  combat_met_results, "COMBAT", "metabolomics", "HC",
  "Figure_R1_COMBAT_metabolomics"
)

make_lmm_figures(
  combat_prot_results, "COMBAT", "proteomics", "HC",
  "Figure_R1_COMBAT_proteomics"
)

make_lmm_figures(
  pamper_prot_results, "PAMPer", "proteomics", "ED",
  "Figure_R1_PAMPer_proteomics"
)

# =============================================================================
# 13. RESULT 1 SUMMARY TABLES
# =============================================================================

count_significant <- function(x) {
  if (is.null(x) || nrow(x) == 0L || !"q_BH" %in% names(x)) return(NA_integer_)
  sum(x$q_BH < 0.05, na.rm = TRUE)
}

result_summary <- bind_rows(
  data.frame(
    dataset = "COMBAT",
    assay = "metabolomics",
    n_observations = nrow(combat_met$matrix),
    n_features = ncol(combat_met$matrix),
    n_subjects = n_distinct(combat_met$metadata$subject_id),
    n_features_modelled = nrow(combat_met_results$omnibus),
    n_features_q05 = count_significant(combat_met_results$omnibus),
    analysis_type = "Repeated-measures LMM",
    stringsAsFactors = FALSE
  ),
  data.frame(
    dataset = "COMBAT",
    assay = "proteomics",
    n_observations = nrow(combat_prot$matrix),
    n_features = ncol(combat_prot$matrix),
    n_subjects = n_distinct(combat_prot$metadata$subject_id),
    n_features_modelled = nrow(combat_prot_results$omnibus),
    n_features_q05 = count_significant(combat_prot_results$omnibus),
    analysis_type = "Repeated-measures LMM",
    stringsAsFactors = FALSE
  ),
  data.frame(
    dataset = "PAMPer",
    assay = "proteomics",
    n_observations = nrow(pamper_prot$matrix),
    n_features = ncol(pamper_prot$matrix),
    n_subjects = n_distinct(pamper_prot$metadata$subject_id),
    n_features_modelled = nrow(pamper_prot_results$omnibus),
    n_features_q05 = count_significant(pamper_prot_results$omnibus),
    analysis_type = "Independent longitudinal validation LMM",
    stringsAsFactors = FALSE
  ),
  data.frame(
    dataset = "PAMPer",
    assay = "metabolomics",
    n_observations = nrow(pamper_met$matrix),
    n_features = ncol(pamper_met$matrix),
    n_subjects = NA_integer_,
    n_features_modelled = 0L,
    n_features_q05 = NA_integer_,
    analysis_type = paste(
      "Descriptive only; patient-level identity not independently verified"
    ),
    stringsAsFactors = FALSE
  )
)

write_csv_safe(
  result_summary,
  file.path(OUTPUT_ROOT, "07_tables", "Result1_overall_summary.csv")
)

# Combine major result tables into one workbook.
wb <- openxlsx::createWorkbook()

add_sheet <- function(wb, sheet, data) {
  openxlsx::addWorksheet(wb, sheet)
  openxlsx::writeData(wb, sheet, as.data.frame(data))
  openxlsx::freezePane(wb, sheet, firstRow = TRUE)
  openxlsx::setColWidths(
    wb, sheet, cols = seq_len(max(1, ncol(as.data.frame(data)))),
    widths = "auto"
  )
}

safe_sheet_data <- function(x, label) {
  if (is.null(x) || ncol(as.data.frame(x)) == 0L) {
    return(data.frame(note = paste("No rows available for", label)))
  }
  as.data.frame(x)
}

add_sheet(wb, "Overall_summary", safe_sheet_data(result_summary, "overall summary"))
add_sheet(wb, "Sample_counts", safe_sheet_data(timepoint_counts, "sample counts"))
add_sheet(wb, "Input_audit", safe_sheet_data(audit, "input audit"))
add_sheet(wb, "COMBAT_met_omnibus",
          safe_sheet_data(combat_met_results$omnibus, "COMBAT metabolomics omnibus"))

add_sheet(wb, "COMBAT_met_contrasts",
          safe_sheet_data(combat_met_results$contrasts, "COMBAT metabolomics contrasts"))
add_sheet(wb, "COMBAT_prot_omnibus",
          safe_sheet_data(combat_prot_results$omnibus, "COMBAT proteomics omnibus"))
add_sheet(wb, "COMBAT_prot_contrasts",
          safe_sheet_data(combat_prot_results$contrasts, "COMBAT proteomics contrasts"))
add_sheet(wb, "PAMPer_prot_omnibus",
          safe_sheet_data(pamper_prot_results$omnibus, "PAMPer proteomics omnibus"))
add_sheet(wb, "PAMPer_prot_contrasts",
          safe_sheet_data(pamper_prot_results$contrasts, "PAMPer proteomics contrasts"))
add_sheet(
  wb, "PAMPer_met_descriptive",
  safe_sheet_data(pamper_met_descriptive$summary, "PAMPer metabolomics descriptive summary")
)

openxlsx::saveWorkbook(
  wb,
  file.path(OUTPUT_ROOT, "07_tables", "Result1_all_tables.xlsx"),
  overwrite = TRUE
)

# =============================================================================
# 14. SAVE MODEL RESULTS AND REPRODUCIBILITY INFORMATION
# =============================================================================

saveRDS(
  list(
    COMBAT_metabolomics = combat_met_results,
    COMBAT_proteomics = combat_prot_results,
    PAMPer_proteomics = pamper_prot_results,
    PAMPer_metabolomics_descriptive = pamper_met_descriptive
  ),
  file.path(OUTPUT_ROOT, "08_model_objects", "Result1_model_results.rds")
)

capture.output(
  sessionInfo(),
  file = file.path(OUTPUT_ROOT, "00_logs", "R_sessionInfo.txt")
)

# Save package versions.
package_versions <- data.frame(
  package = required_packages,
  version = vapply(
    required_packages,
    function(p) as.character(utils::packageVersion(p)),
    character(1)
  ),
  stringsAsFactors = FALSE
)

write_csv_safe(
  package_versions,
  file.path(OUTPUT_ROOT, "00_logs", "R_package_versions.csv")
)

# Save script checksum if this script is saved to disk.
script_path <- tryCatch(
  normalizePath(sys.frame(1)$ofile, winslash = "/", mustWork = FALSE),
  error = function(e) NA_character_
)

if (!is.na(script_path) && file.exists(script_path)) {
  writeLines(
    paste0("Script: ", script_path, "\nSHA256: ", sha256_file(script_path)),
    con = file.path(OUTPUT_ROOT, "00_logs", "script_SHA256.txt")
  )
}

log_message("RESULT 1 SCRIPT COMPLETED SUCCESSFULLY.")
log_message("Results directory: ", OUTPUT_ROOT)

cat(
  "\nRESULT 1 analysis completed.\n",
  "Please inspect the following first:\n",
  "1) 07_tables/Result1_overall_summary.csv\n",
  "2) 01_input_validation/Result1_input_matrix_audit.csv\n",
  "3) 00_logs/Result1_execution_log.txt\n",
  "4) 06_figures/\n",
  sep = ""
)

###############################################################################
# END OF SCRIPT
###############################################################################
