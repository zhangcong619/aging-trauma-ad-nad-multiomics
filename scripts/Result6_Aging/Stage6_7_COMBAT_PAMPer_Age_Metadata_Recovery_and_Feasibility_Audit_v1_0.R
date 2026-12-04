###############################################################################
# RESULT 6 | STAGE 6.7 v1.0
# COMBAT/PAMPer Age Metadata Recovery and Feasibility Audit
#
# Run from the project root:
# source("@AD8_ROOT@/Stage6_7_COMBAT_PAMPer_Age_Metadata_Recovery_and_Feasibility_Audit_v1_0.R",
#        encoding = "UTF-8")
#
# PURPOSE
# - Search existing Result 1 packages, processed cohort folders, sample maps,
#   audit tables, workbooks and RDS objects for numeric age and ID crosswalks.
# - Reconcile age candidates to the exact COMBAT/PAMPer sample maps.
# - Separate verified subject IDs from unverified PAMPer metabolomics tokens.
# - Produce feasibility gates and author-data-request specifications.
#
# STRICT BOUNDARIES
# - Metadata/source audit only. NO differential-expression or age-interaction model.
# - NO Result 1 model refitting, XCMS, raw-MS processing, GEO download, or matrix
#   transformation.
# - NO row-order matching, inferred age, guessed patient IDs, or token promotion.
# - Existing Result 1 and Results 1-5 outputs are read-only.
###############################################################################

options(stringsAsFactors = FALSE, scipen = 999)

ROOT <- "@AD8_ROOT@"
R6_ROOT <- file.path(ROOT, "Result6_Aging_Associated_Modulation")
OUT <- file.path(
  R6_ROOT,
  "Stage6_7_COMBAT_PAMPer_Age_Metadata_Recovery_and_Feasibility_Audit_v1_0"
)

DIRS <- c(
  "00_logs", "01_source_inventory", "02_schema_audit",
  "03_age_candidates", "04_sample_map_reconciliation",
  "05_subject_age_linkage", "06_feasibility_gates",
  "07_manual_review", "08_report"
)
for (d in DIRS) dir.create(file.path(OUT, d), recursive = TRUE, showWarnings = FALSE)

LOG <- file.path(OUT, "00_logs", "STAGE6_7_EXECUTION_LOG.txt")
writeLines(character(), LOG, useBytes = TRUE)

log_msg <- function(...) {
  z <- paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
              " | ", paste0(..., collapse = ""))
  cat(z, "\n")
  cat(z, "\n", file = LOG, append = TRUE)
}
write_csv <- function(x, path) {
  if (!is.data.frame(x)) x <- as.data.frame(x)
  if (ncol(x) == 0L) x <- data.frame(status = "NO_ROWS_OR_NO_COLUMNS")
  utils::write.csv(x, path, row.names = FALSE, na = "", fileEncoding = "UTF-8")
}
if (!requireNamespace("readxl", quietly = TRUE)) {
  install.packages("readxl", repos = "https://cloud.r-project.org")
}
if (!requireNamespace("readxl", quietly = TRUE)) {
  stop("Package 'readxl' is required but could not be installed.")
}
bind_rows_base <- function(x) {
  x <- Filter(function(z) is.data.frame(z) && nrow(z) >= 0L, x)
  if (!length(x)) return(data.frame())
  all_names <- unique(unlist(lapply(x, names), use.names = FALSE))
  x2 <- lapply(x, function(z) {
    miss <- setdiff(all_names, names(z))
    for (m in miss) z[[m]] <- NA
    z[, all_names, drop = FALSE]
  })
  do.call(rbind, x2)
}
norm_col <- function(x) tolower(gsub("[^a-z0-9]", "", as.character(x)))
clean_chr <- function(x) {
  z <- trimws(as.character(x))
  z[is.na(x) | z %in% c("", "NA", "N/A", "NULL", "NaN", "-", "unknown")] <- NA_character_
  z
}
norm_id <- function(x, dataset = "") {
  z <- toupper(trimws(as.character(x)))
  z[z %in% c("", "NA", "N/A", "NULL", "NAN", "-")] <- NA_character_
  # Conservative COMBAT punctuation harmonization only; preserve numeric padding.
  if (dataset == "COMBAT") z <- sub("^C-([0-9]+)$", "C_\\1", z)
  z
}
parse_exact_age <- function(x) {
  if (is.numeric(x) || is.integer(x)) {
    z <- suppressWarnings(as.numeric(x))
  } else {
    s <- trimws(as.character(x))
    m <- regexec("^([0-9]{1,3}(?:\\.[0-9]+)?)\\s*(?:years?|yrs?|y)?$", s,
                 ignore.case = TRUE, perl = TRUE)
    rr <- regmatches(s, m)
    z <- vapply(rr, function(a) {
      if (length(a) >= 2L) suppressWarnings(as.numeric(a[2])) else NA_real_
    }, numeric(1))
  }
  z[!is.finite(z)] <- NA_real_
  z
}
find_exact_col <- function(nms, choices) {
  nn <- norm_col(nms)
  cc <- norm_col(choices)
  hit <- match(cc, nn)
  hit <- hit[!is.na(hit)]
  if (length(hit)) nms[hit[1]] else NA_character_
}
find_age_col <- function(nms) {
  exact <- find_exact_col(nms, c(
    "age", "age_years", "age_year", "age_in_years", "patient_age",
    "age_at_injury", "age_at_admission", "age_at_enrollment",
    "age_at_baseline", "age_years_at_injury", "age_years_at_enrollment"
  ))
  if (!is.na(exact)) return(exact)
  nn <- norm_col(nms)
  bad <- grepl("age(group|category|categorical|band|bin|range|class)", nn)
  hit <- which(grepl("^age($|year|at|in)", nn) & !bad)
  if (length(hit)) nms[hit[1]] else NA_character_
}
find_subject_col <- function(nms) {
  find_exact_col(nms, c(
    "subject_id", "patient_id", "participant_id", "donor_id",
    "study_subject_id", "subject_code", "patient_code", "participant_code",
    "patient_number", "patient_or_control_code", "case_id", "subject",
    "participant", "patient"
  ))
}
find_token_col <- function(nms) {
  find_exact_col(nms, c("participant_token", "subject_token", "patient_token"))
}
find_sample_col <- function(nms) {
  find_exact_col(nms, c(
    "sample_id", "sample_name", "specimen_id", "observation_id",
    "sample_key", "sample_identifier", "sample", "sample_code",
    "sample_label", "geo_accession", "gsm"
  ))
}
find_time_col <- function(nms) {
  find_exact_col(nms, c(
    "timepoint", "time_point", "time", "visit", "visit_time",
    "collection_time", "time_after_injury", "time_post_injury",
    "sampling_time", "time_label"
  ))
}
find_sex_col <- function(nms) find_exact_col(nms, c("sex", "gender", "biological_sex"))
find_group_col <- function(nms) find_exact_col(nms, c(
  "group", "cohort", "condition", "status", "sample_group",
  "case_control", "phenotype", "treatment_arm", "outcome"
))
is_default_rownames <- function(x) {
  is.null(x) || identical(as.character(x), as.character(seq_along(x)))
}
dataset_from_path <- function(p) {
  z <- tolower(gsub("\\\\", "/", p))
  if (grepl("combat", z)) "COMBAT" else if (grepl("pamper", z)) "PAMPer" else "UNCLASSIFIED"
}
file_type <- function(p) tolower(tools::file_ext(p))
is_metadata_candidate <- function(p) {
  b <- tolower(basename(p))
  meta_pat <- paste(
    "sample.?map", "sample.?metadata", "sample.?manifest", "sample.?annotation",
    "participant", "subject", "patient", "clinical", "demograph", "age",
    "timepoint", "pairing", "sample.?id.?issues", "repeated.?participant",
    "time.?field", "sample.?inventory", "sample.?quality",
    "result1_input_matrix_audit", "result1_all_tables", "result1_model_results",
    "data.file.s1.data.combat", "metabolomics layer of pamper",
    "protome layer of pamper", "pamper.*\\.xlsx$", "combat.*\\.xlsx$",
    sep = "|"
  )
  ext <- file_type(p)
  name_hit <- grepl(meta_pat, b, ignore.case = TRUE)
  rds_hit <- ext == "rds" && (
    grepl("combat|pamper|result1_model_results", p, ignore.case = TRUE) ||
      grepl("primary.*matrix|matrix.*primary", b, ignore.case = TRUE)
  )
  supplement_hit <- ext %in% c("xlsx", "xls") &&
    grepl("pamper_source_metadata", p, ignore.case = TRUE) &&
    grepl("mmc[23]\\.xlsx$", b, ignore.case = TRUE)
  name_hit || rds_hit || supplement_hit
}

# ----------------------------- 1. INPUT ROOTS ---------------------------------
DATA_ROOTS <- c(
  file.path(ROOT, "Data_Organized_By_Dataset_20261110_v2"),
  file.path(ROOT, "Data_Organized_By_Dataset_20261110")
)
RESULT1_DIR <- file.path(ROOT, "Result1_R_Analysis")
RESULT1_ZIP <- file.path(ROOT, "Result1_Upload_Package_20261122_081132.zip")
STAGE61_DIR <- file.path(R6_ROOT, "Stage6_1_1_Cohort_Identity_Age_Source_Repair_v1_0")
STAGE533_DIR <- file.path(ROOT, "Stage5_3_3_Final_Verification")
STAGE123_DIR <- file.path(ROOT, "result1", "Stage1_2_3_COMBAT_PAMPer_20261109_200306")
COMBAT_META_DIR <- file.path(ROOT, "COMBAT_source_metadata")
PAMPER_META_DIR <- file.path(ROOT, "PAMPer_source_metadata")

search_dirs <- c(
  file.path(DATA_ROOTS, "COMBAT_processed"),
  file.path(DATA_ROOTS, "PAMPer_processed"),
  COMBAT_META_DIR, PAMPER_META_DIR,
  RESULT1_DIR, STAGE61_DIR, STAGE533_DIR, STAGE123_DIR
)
search_dirs <- unique(search_dirs[dir.exists(search_dirs)])

local_files <- unique(unlist(lapply(search_dirs, function(d) {
  list.files(d, recursive = TRUE, full.names = TRUE, all.files = FALSE)
}), use.names = FALSE))
root_level_files <- list.files(ROOT, recursive = FALSE, full.names = TRUE, all.files = FALSE)
local_files <- unique(c(local_files, root_level_files))
local_candidates <- local_files[vapply(local_files, is_metadata_candidate, logical(1))]
local_candidates <- local_candidates[file.exists(local_candidates)]

# Extract only candidate metadata/maps/audit workbooks and relevant RDS files
# from the frozen Result 1 upload package. The original ZIP is never modified.
zip_extract_dir <- tempfile("Stage6_7_Result1_extract_")
dir.create(zip_extract_dir, recursive = TRUE, showWarnings = FALSE)
zip_candidates <- character()
if (file.exists(RESULT1_ZIP)) {
  zi <- tryCatch(utils::unzip(RESULT1_ZIP, list = TRUE), error = function(e) NULL)
  if (!is.null(zi) && "Name" %in% names(zi)) {
    zn <- as.character(zi$Name)
    pat <- paste(
      "sample.?map|sample.?metadata|sample.?manifest|participant|subject|patient",
      "clinical|demograph|age|timepoint|pairing|sample.?id.?issues",
      "repeated.?participant|time.?field|sample.?inventory|sample.?quality",
      "result1_input_matrix_audit|result1_all_tables|result1_model_results",
      "(combat_processed|pamper_processed).+\\.rds$|combat.*\\.rds$|pamper.*\\.rds$",
      sep = "|"
    )
    keep <- grepl(pat, zn, ignore.case = TRUE)
    keep <- keep & grepl("\\.(csv|tsv|txt|xlsx|xls|rds)$", zn, ignore.case = TRUE)
    zip_entries <- zn[keep]
    if (length(zip_entries)) {
      try(utils::unzip(RESULT1_ZIP, files = zip_entries,
                       exdir = zip_extract_dir, overwrite = TRUE), silent = TRUE)
      zip_candidates <- list.files(zip_extract_dir, recursive = TRUE,
                                   full.names = TRUE, all.files = FALSE)
      zip_candidates <- zip_candidates[vapply(zip_candidates, is_metadata_candidate, logical(1))]
    }
  }
} else {
  log_msg("Result1 upload ZIP not found at expected path; local folder scan will continue.")
}
candidate_files <- unique(c(local_candidates, zip_candidates))
candidate_files <- candidate_files[file.exists(candidate_files)]

inventory <- data.frame(
  source_file = candidate_files,
  basename = basename(candidate_files),
  extension = vapply(candidate_files, file_type, character(1)),
  dataset_hint = vapply(candidate_files, dataset_from_path, character(1)),
  size_bytes = as.numeric(file.info(candidate_files)$size),
  source_location = ifelse(grepl("Stage6_7_Result1_extract_", candidate_files, fixed = TRUE),
                           "RESULT1_ZIP_EXTRACT", "LOCAL_PROJECT"),
  stringsAsFactors = FALSE
)
write_csv(inventory, file.path(OUT, "01_source_inventory", "01_CANDIDATE_SOURCE_FILE_INVENTORY.csv"))
log_msg("Candidate files discovered: ", nrow(inventory),
        "; Result1 ZIP present: ", file.exists(RESULT1_ZIP))

# ----------------------------- 2. TABLE SCAN ----------------------------------
schema_rows <- list()
age_record_rows <- list()
age_row_label_rows <- list()
scan_errors <- list()

scan_one_table <- function(df, source_file, sheet = "", dataset_hint = "") {
  df <- as.data.frame(df, check.names = FALSE)
  if (is.null(names(df))) names(df) <- paste0("V", seq_len(ncol(df)))

  age_col <- find_age_col(names(df))
  subject_col <- find_subject_col(names(df))
  token_col <- find_token_col(names(df))
  sample_col <- find_sample_col(names(df))
  time_col <- find_time_col(names(df))
  sex_col <- find_sex_col(names(df))
  group_col <- find_group_col(names(df))

  rn_sample <- NA_character_
  if (is.na(sample_col) && !is_default_rownames(rownames(df))) {
    rn_sample <- "ROW_NAMES"
  }

  age_raw <- if (!is.na(age_col)) df[[age_col]] else rep(NA, nrow(df))
  age_num <- parse_exact_age(age_raw)
  id_col <- if (!is.na(subject_col)) subject_col else
    if (!is.na(token_col)) token_col else if (!is.na(sample_col)) sample_col else rn_sample
  id_type <- if (!is.na(subject_col)) "SUBJECT_ID_CANDIDATE" else
    if (!is.na(token_col)) "UNVERIFIED_PARTICIPANT_TOKEN" else
      if (!is.na(sample_col) || !is.na(rn_sample)) "SAMPLE_ID" else "NO_LINKABLE_ID"

  id_values <- if (!is.na(subject_col)) clean_chr(df[[subject_col]]) else
    if (!is.na(token_col)) clean_chr(df[[token_col]]) else
      if (!is.na(sample_col)) clean_chr(df[[sample_col]]) else
        if (!is.na(rn_sample)) clean_chr(rownames(df)) else rep(NA_character_, nrow(df))

  sample_values <- if (!is.na(sample_col)) clean_chr(df[[sample_col]]) else
    if (!is.na(rn_sample)) clean_chr(rownames(df)) else rep(NA_character_, nrow(df))
  subject_values <- if (!is.na(subject_col)) clean_chr(df[[subject_col]]) else rep(NA_character_, nrow(df))
  token_values <- if (!is.na(token_col)) clean_chr(df[[token_col]]) else rep(NA_character_, nrow(df))
  time_values <- if (!is.na(time_col)) clean_chr(df[[time_col]]) else rep(NA_character_, nrow(df))
  sex_values <- if (!is.na(sex_col)) clean_chr(df[[sex_col]]) else rep(NA_character_, nrow(df))

  age_label_detected <- FALSE
  if (nrow(df) > 0 && ncol(df) > 0) {
    txt_cols <- which(vapply(df, function(z) is.character(z) || is.factor(z), logical(1)))
    if (length(txt_cols)) {
      vals <- unlist(lapply(df[seq_len(min(nrow(df), 500L)), txt_cols, drop = FALSE],
                            function(z) as.character(z)), use.names = FALSE)
      age_label_detected <- any(grepl("^\\s*age\\s*(\\(|$|:)", vals, ignore.case = TRUE))
    }
  }

  n_valid_age <- sum(is.finite(age_num))
  n_valid_id <- sum(!is.na(id_values))
  conflict_n <- 0L
  if (n_valid_id > 0L && n_valid_age > 0L) {
    ok <- !is.na(id_values) & is.finite(age_num)
    sp <- split(age_num[ok], id_values[ok])
    conflict_n <- sum(vapply(sp, function(z) length(unique(z)) > 1L, logical(1)))
  }

  schema_rows[[length(schema_rows) + 1L]] <<- data.frame(
    source_file = source_file, sheet = sheet, dataset_hint = dataset_hint,
    n_rows = nrow(df), n_columns = ncol(df),
    age_column = age_col, n_numeric_exact_age = n_valid_age,
    age_min = if (n_valid_age) min(age_num, na.rm = TRUE) else NA_real_,
    age_median = if (n_valid_age) stats::median(age_num, na.rm = TRUE) else NA_real_,
    age_max = if (n_valid_age) max(age_num, na.rm = TRUE) else NA_real_,
    subject_id_column = subject_col, participant_token_column = token_col,
    sample_id_column = sample_col, timepoint_column = time_col,
    sex_column = sex_col, group_or_outcome_column = group_col,
    id_type_candidate = id_type, n_nonmissing_id = n_valid_id,
    n_unique_id = length(unique(id_values[!is.na(id_values)])),
    n_inconsistent_id_age = conflict_n,
    age_variable_row_label_detected = age_label_detected,
    column_names = paste(names(df), collapse = " | "),
    stringsAsFactors = FALSE
  )

  if (age_label_detected && is.na(age_col)) {
    age_row_label_rows[[length(age_row_label_rows) + 1L]] <<- data.frame(
      source_file = source_file, sheet = sheet,
      note = "An age variable label appears in table cells/row labels; this may be an aggregate demographic table, not participant-level age.",
      stringsAsFactors = FALSE
    )
  }

  if (n_valid_age > 0L && n_valid_id > 0L) {
    rec <- data.frame(
      dataset_hint = dataset_hint,
      source_file = source_file, sheet = sheet,
      age_column = age_col, id_type = id_type,
      id_value = id_values,
      subject_id = subject_values,
      participant_token = token_values,
      sample_id = sample_values,
      timepoint = time_values, sex = sex_values,
      age_years = age_num,
      age_in_plausible_range = is.finite(age_num) & age_num >= 0 & age_num <= 110,
      stringsAsFactors = FALSE
    )
    rec <- rec[is.finite(rec$age_years) & !is.na(rec$id_value), , drop = FALSE]
    if (nrow(rec)) age_record_rows[[length(age_record_rows) + 1L]] <<- rec
  }
}

for (p in candidate_files) {
  ext <- file_type(p)
  ds <- dataset_from_path(p)
  tryCatch({
    if (ext %in% c("csv", "tsv", "txt")) {
      if (file.info(p)$size > 200 * 1024^2) stop("Metadata file exceeds 200 MB safety limit.")
      dat <- if (ext == "tsv") {
        utils::read.delim(p, check.names = FALSE, stringsAsFactors = FALSE,
                          fileEncoding = "UTF-8", quote = "\"", comment.char = "")
      } else {
        utils::read.csv(p, check.names = FALSE, stringsAsFactors = FALSE,
                        fileEncoding = "UTF-8", quote = "\"", comment.char = "")
      }
      scan_one_table(dat, p, "", ds)
    } else if (ext %in% c("xlsx", "xls")) {
      sheets <- readxl::excel_sheets(p)
      for (sh in sheets) {
        # Cohort/source workbooks are modest in size; cap rows for safety.
        dat <- readxl::read_excel(p, sheet = sh, n_max = 100000,
                                  .name_repair = "minimal")
        scan_one_table(dat, p, sh, ds)
      }
    }
  }, error = function(e) {
    scan_errors[[length(scan_errors) + 1L]] <<- data.frame(
      source_file = p, error = conditionMessage(e), stringsAsFactors = FALSE
    )
  })
}

schema_df <- bind_rows_base(schema_rows)
age_records <- bind_rows_base(age_record_rows)
age_row_labels <- bind_rows_base(age_row_label_rows)
write_csv(schema_df, file.path(OUT, "02_schema_audit", "01_WORKBOOK_AND_TABLE_SCHEMA_AUDIT.csv"))
write_csv(age_records, file.path(OUT, "03_age_candidates", "01_NUMERIC_AGE_RECORD_CANDIDATES.csv"))
write_csv(age_row_labels, file.path(OUT, "03_age_candidates", "02_AGE_ROW_LABEL_CANDIDATES.csv"))
write_csv(bind_rows_base(scan_errors), file.path(OUT, "00_logs", "SOURCE_READ_ERRORS.csv"))
log_msg("Tables/workbook sheets scanned: ", nrow(schema_df),
        "; numeric age candidate rows: ", nrow(age_records))

# ----------------------------- 3. RDS SCAN ------------------------------------
rds_schema <- list()
rds_age_records <- list()
rds_matrix_rows <- list()
rds_matrix_ids <- list()

collect_rds_nodes <- function(x, prefix = "root", depth = 0L, max_depth = 7L) {
  out <- list(data_frames = list(), matrices = list())
  if (is.data.frame(x)) {
    out$data_frames[[prefix]] <- as.data.frame(x, check.names = FALSE)
    return(out)
  }
  if (is.matrix(x) && is.numeric(x)) {
    out$matrices[[prefix]] <- x
    return(out)
  }
  if (depth >= max_depth || !is.list(x)) return(out)
  nms <- names(x)
  for (i in seq_along(x)) {
    nm <- if (!is.null(nms) && nzchar(nms[i])) nms[i] else paste0("item", i)
    child <- collect_rds_nodes(x[[i]], paste0(prefix, "$", nm), depth + 1L, max_depth)
    out$data_frames <- c(out$data_frames, child$data_frames)
    out$matrices <- c(out$matrices, child$matrices)
  }
  out
}

rds_files <- candidate_files[tolower(tools::file_ext(candidate_files)) == "rds"]
for (p in rds_files) {
  tryCatch({
    obj <- readRDS(p)
    nodes <- collect_rds_nodes(obj)
    for (nm in names(nodes$data_frames)) {
      scan_one_table(nodes$data_frames[[nm]], p, paste0("RDS:", nm), dataset_from_path(p))
    }
    for (nm in names(nodes$matrices)) {
      m <- nodes$matrices[[nm]]
      rids <- rownames(m)
      rds_matrix_rows[[length(rds_matrix_rows) + 1L]] <- data.frame(
        source_file = p, matrix_node = nm,
        n_rows = nrow(m), n_columns = ncol(m),
        has_rownames = !is_default_rownames(rids),
        n_unique_rownames = if (!is_default_rownames(rids)) length(unique(rids)) else 0L,
        rowname_preview = if (!is_default_rownames(rids))
          paste(head(rids, 8L), collapse = " | ") else "",
        stringsAsFactors = FALSE
      )
      rds_matrix_ids[[length(rds_matrix_ids) + 1L]] <- list(
        source_file = p, matrix_node = nm,
        row_ids = if (!is_default_rownames(rids)) as.character(rids) else character()
      )
    }
  }, error = function(e) {
    scan_errors[[length(scan_errors) + 1L]] <<- data.frame(
      source_file = p, error = paste0("RDS read: ", conditionMessage(e)),
      stringsAsFactors = FALSE
    )
  })
}
# Re-write schema/error outputs after embedded RDS metadata scan.
schema_df <- bind_rows_base(schema_rows)
age_records <- bind_rows_base(age_record_rows)
write_csv(schema_df, file.path(OUT, "02_schema_audit", "01_WORKBOOK_AND_TABLE_SCHEMA_AUDIT.csv"))
write_csv(age_records, file.path(OUT, "03_age_candidates", "01_NUMERIC_AGE_RECORD_CANDIDATES.csv"))
write_csv(bind_rows_base(rds_matrix_rows), file.path(OUT, "02_schema_audit", "02_RDS_MATRIX_DIMENSION_AND_SAMPLE_ID_AUDIT.csv"))
write_csv(bind_rows_base(scan_errors), file.path(OUT, "00_logs", "SOURCE_READ_ERRORS.csv"))
write_csv(bind_rows_base(age_row_label_rows),
          file.path(OUT, "03_age_candidates", "02_AGE_ROW_LABEL_CANDIDATES.csv"))

# ----------------------------- 4. MAP DISCOVERY -------------------------------
map_files <- candidate_files[
  grepl("sample.?map", basename(candidate_files), ignore.case = TRUE) &
    vapply(candidate_files, function(p) dataset_from_path(p) %in% c("COMBAT", "PAMPer"),
           logical(1)) &
    tolower(tools::file_ext(candidate_files)) == "csv"
]

choose_map <- function(files, preferred_pattern, role) {
  hit <- files[grepl(preferred_pattern, basename(files), ignore.case = TRUE)]
  if (!length(hit)) return(NA_character_)
  if (length(hit) > 1L) {
    md <- unname(tools::md5sum(hit))
    if (length(unique(md)) > 1L) {
      log_msg("MAP CONFLICT for ", role, ": non-identical candidates; no automatic selection.")
      return(NA_character_)
    }
  }
  hit[1]
}
map_paths <- list(
  COMBAT_primary = choose_map(map_files, "combat_processed__14__sample_map\\.csv$", "COMBAT primary"),
  PAMPer_metabolomics = choose_map(map_files, "pamper_processed__sample_map\\.csv$", "PAMPer metabolomics"),
  PAMPer_SOMA_primary = choose_map(map_files, "pamper_processed__12__sample_map\\.csv$", "PAMPer SOMA primary"),
  PAMPer_SOMA_QC = choose_map(map_files, "pamper_processed__19__sample_map\\.csv$", "PAMPer SOMA QC"),
  PAMPer_SOMA_alt = choose_map(map_files, "pamper_processed__26__sample_map\\.csv$", "PAMPer SOMA alternate")
)
map_objects <- list()
map_summary_rows <- list()

read_map <- function(p) {
  if (is.na(p) || !file.exists(p)) return(NULL)
  utils::read.csv(p, check.names = FALSE, stringsAsFactors = FALSE,
                  fileEncoding = "UTF-8")
}
for (role in names(map_paths)) {
  p <- map_paths[[role]]
  if (is.na(p)) next
  d <- tryCatch(read_map(p), error = function(e) NULL)
  if (is.null(d)) next
  ds <- if (grepl("^COMBAT", role)) "COMBAT" else "PAMPer"
  sc <- find_sample_col(names(d))
  subc <- find_subject_col(names(d))
  tokc <- find_token_col(names(d))
  tc <- find_time_col(names(d))
  gc <- find_group_col(names(d))
  sample <- if (!is.na(sc)) clean_chr(d[[sc]]) else rep(NA_character_, nrow(d))
  subject <- if (!is.na(subc)) clean_chr(d[[subc]]) else rep(NA_character_, nrow(d))
  token <- if (!is.na(tokc)) clean_chr(d[[tokc]]) else rep(NA_character_, nrow(d))
  time <- if (!is.na(tc)) clean_chr(d[[tc]]) else rep(NA_character_, nrow(d))
  group <- if (!is.na(gc)) clean_chr(d[[gc]]) else rep(NA_character_, nrow(d))
  map_objects[[role]] <- list(
    data = d, dataset = ds, sample_id = sample, subject_id = subject,
    participant_token = token, timepoint = time, group = group,
    source_file = p
  )
  subject_counts <- if (any(!is.na(subject))) {
    tt <- table(subject[!is.na(subject)])
    as.integer(table(tt)[names(table(tt)) == "1"])
  } else NA_integer_
  map_summary_rows[[length(map_summary_rows) + 1L]] <- data.frame(
    map_role = role, dataset = ds, source_file = p,
    n_rows = nrow(d), n_columns = ncol(d),
    sample_id_column = sc, n_nonmissing_sample_ids = sum(!is.na(sample)),
    n_unique_sample_ids = length(unique(sample[!is.na(sample)])),
    subject_id_column = subc,
    n_nonmissing_subject_ids = sum(!is.na(subject)),
    n_unique_subject_ids = length(unique(subject[!is.na(subject)])),
    participant_token_column = tokc,
    n_unique_participant_tokens = length(unique(token[!is.na(token)])),
    timepoint_column = tc,
    n_unique_timepoints = length(unique(time[!is.na(time)])),
    group_column = gc,
    n_HC_rows = sum(grepl("(^|[^A-Z])HC([^A-Z]|$)|healthy|control", group,
                          ignore.case = TRUE), na.rm = TRUE),
    stringsAsFactors = FALSE
  )
}
map_summary <- bind_rows_base(map_summary_rows)
write_csv(map_summary, file.path(OUT, "04_sample_map_reconciliation", "01_CANONICAL_SAMPLE_MAP_SUMMARY.csv"))

# Reconcile PAMPer __12/__19/__26 sample-ID sets and QC flags.
map_pair_rows <- list()
if (all(c("PAMPer_SOMA_primary", "PAMPer_SOMA_QC") %in% names(map_objects))) {
  a <- map_objects[["PAMPer_SOMA_primary"]]
  b <- map_objects[["PAMPer_SOMA_QC"]]
  ia <- unique(na.omit(a$sample_id)); ib <- unique(na.omit(b$sample_id))
  qc_col <- find_exact_col(names(b$data), c("qc_flag", "QC_flag", "qc_status"))
  qc <- if (!is.na(qc_col)) toupper(clean_chr(b$data[[qc_col]])) else rep(NA_character_, nrow(b$data))
  map_pair_rows[[1]] <- data.frame(
    comparison = "__12_vs__19",
    n_primary_sample_ids = length(ia), n_qc_sample_ids = length(ib),
    n_shared_sample_ids = length(intersect(ia, ib)),
    n_primary_not_in_qc = length(setdiff(ia, ib)),
    n_qc_not_in_primary = length(setdiff(ib, ia)),
    qc_PASS = sum(qc == "PASS", na.rm = TRUE),
    qc_FLAG = sum(qc == "FLAG", na.rm = TRUE),
    stringsAsFactors = FALSE
  )
}
if (all(c("PAMPer_SOMA_primary", "PAMPer_SOMA_alt") %in% names(map_objects))) {
  a <- map_objects[["PAMPer_SOMA_primary"]]
  b <- map_objects[["PAMPer_SOMA_alt"]]
  ia <- unique(na.omit(a$sample_id)); ib <- unique(na.omit(b$sample_id))
  map_pair_rows[[length(map_pair_rows) + 1L]] <- data.frame(
    comparison = "__12_vs__26",
    n_primary_sample_ids = length(ia), n_qc_sample_ids = length(ib),
    n_shared_sample_ids = length(intersect(ia, ib)),
    n_primary_not_in_qc = length(setdiff(ia, ib)),
    n_qc_not_in_primary = length(setdiff(ib, ia)),
    qc_PASS = NA_integer_, qc_FLAG = NA_integer_,
    stringsAsFactors = FALSE
  )
}
write_csv(bind_rows_base(map_pair_rows),
          file.path(OUT, "04_sample_map_reconciliation", "02_PAMPER_SOMA_MAP_VERSION_RECONCILIATION.csv"))

# ----------------------------- 5. AGE LINKAGE ----------------------------------
linkage_rows <- list()
linkage_detail_rows <- list()

link_one_source_to_map <- function(age_df, map_obj, map_role) {
  if (!nrow(age_df) || is.null(map_obj)) return(NULL)
  ds <- map_obj$dataset
  map <- map_obj$data
  map_sample <- map_obj$sample_id
  map_subject <- map_obj$subject_id
  map_token <- map_obj$participant_token

  # Match sample IDs first when both source and map provide explicit sample IDs.
  method <- "NO_EXACT_JOIN_KEY"
  map_idx <- rep(NA_integer_, nrow(age_df))
  if ("sample_id" %in% names(age_df) && any(!is.na(age_df$sample_id)) &&
      any(!is.na(map_sample))) {
    ix <- match(norm_id(age_df$sample_id, ds), norm_id(map_sample, ds))
    if (sum(!is.na(ix)) > 0L) {
      map_idx <- ix
      method <- "EXACT_SAMPLE_ID"
    }
  }
  if (all(is.na(map_idx)) && "subject_id" %in% names(age_df) &&
      any(!is.na(age_df$subject_id)) && any(!is.na(map_subject))) {
    ix <- match(norm_id(age_df$subject_id, ds), norm_id(map_subject, ds))
    if (sum(!is.na(ix)) > 0L) {
      map_idx <- ix
      method <- "EXACT_SUBJECT_ID"
    }
  }
  if (all(is.na(map_idx)) && "participant_token" %in% names(age_df) &&
      any(!is.na(age_df$participant_token)) && any(!is.na(map_token))) {
    ix <- match(norm_id(age_df$participant_token, ds), norm_id(map_token, ds))
    if (sum(!is.na(ix)) > 0L) {
      map_idx <- ix
      method <- "TOKEN_ONLY_UNVERIFIED"
    }
  }
  matched <- !is.na(map_idx)
  if (!any(matched)) return(data.frame(
    source_file = unique(age_df$source_file)[1],
    sheet = unique(age_df$sheet)[1],
    map_role = map_role, dataset = ds,
    join_method = method, n_age_records = nrow(age_df),
    n_matched_records = 0L, n_map_subjects = length(unique(map_subject[!is.na(map_subject)])),
    n_matched_subjects = 0L, age_coverage = 0,
    n_eligible_map_units = NA_integer_, n_matched_eligible_units = 0L,
    age_coverage_noncontrol = 0,
    noncontrol_scope = "No age records linked",
    n_subjects_with_conflicting_ages = NA_integer_,
    identity_status = if (ds == "PAMPer" && map_role == "PAMPer_metabolomics")
      "UNVERIFIED_TOKEN_MAP" else "NO_MATCH",
    stringsAsFactors = FALSE
  ))

  joined <- age_df[matched, , drop = FALSE]
  joined$map_row <- map_idx[matched]
  joined$map_subject_id <- map_subject[map_idx[matched]]
  joined$map_participant_token <- map_token[map_idx[matched]]
  joined$map_sample_id <- map_sample[map_idx[matched]]
  joined$map_timepoint <- map_obj$timepoint[map_idx[matched]]

  if (all(is.na(joined$map_subject_id))) {
    subject_key <- if (method == "TOKEN_ONLY_UNVERIFIED") joined$map_participant_token else joined$map_sample_id
  } else {
    subject_key <- joined$map_subject_id
  }
  joined$subject_key <- subject_key
  good <- !is.na(subject_key) & is.finite(joined$age_years)
  sp <- split(joined$age_years[good], subject_key[good])
  conflict_n <- if (length(sp)) sum(vapply(sp, function(z) length(unique(z)) > 1L, logical(1))) else 0L
  n_linked <- length(unique(subject_key[good]))
  n_map <- if (any(!is.na(map_subject))) length(unique(map_subject[!is.na(map_subject)])) else
    length(unique(map_token[!is.na(map_token)]))
  coverage <- if (n_map > 0L) n_linked / n_map else NA_real_

  control_blob <- paste(
    ifelse(is.na(map_obj$group), "", map_obj$group),
    ifelse(is.na(map_obj$timepoint), "", map_obj$timepoint)
  )
  control_flag <- grepl(
    "(^|[^A-Z])HC([^A-Z]|$)|healthy|control",
    control_blob, ignore.case = TRUE
  )
  eligible_map_units <- if (any(!is.na(map_subject))) {
    unique(map_subject[!is.na(map_subject) & !control_flag])
  } else {
    unique(map_token[!is.na(map_token) & !control_flag])
  }
  matched_control <- control_flag[map_idx[matched]]
  eligible_idx <- good & !matched_control
  eligible_matched_keys <- unique(subject_key[eligible_idx])
  n_eligible <- length(eligible_map_units)
  n_eligible_matched <- length(eligible_matched_keys)
  coverage_noncontrol <- if (n_eligible > 0L) n_eligible_matched / n_eligible else NA_real_
  noncontrol_scope <- if (any(control_flag)) {
    "Non-control/trauma units; control rows excluded using map group/timepoint labels"
  } else {
    "All mapped units; no explicit HC/control label detected"
  }

  detail <- data.frame(
    source_file = joined$source_file, sheet = joined$sheet,
    map_role = map_role, join_method = method,
    map_subject_id = joined$map_subject_id,
    map_participant_token = joined$map_participant_token,
    map_sample_id = joined$map_sample_id,
    map_timepoint = joined$map_timepoint,
    age_years = joined$age_years,
    stringsAsFactors = FALSE
  )
  linkage_detail_rows[[length(linkage_detail_rows) + 1L]] <<- detail

  identity_status <- if (
    method == "TOKEN_ONLY_UNVERIFIED" ||
      (ds == "PAMPer" && map_role == "PAMPer_metabolomics") ||
      all(is.na(joined$map_subject_id))
  ) {
    "UNVERIFIED_PARTICIPANT_TOKEN_OR_SAMPLE_ONLY"
  } else if (conflict_n > 0L) {
    "AGE_CONFLICTS_REQUIRE_RESOLUTION"
  } else {
    "CANDIDATE_EXACT_ID_JOIN_REQUIRES_SOURCE_REVIEW"
  }

  data.frame(
    source_file = unique(joined$source_file)[1],
    sheet = unique(joined$sheet)[1],
    map_role = map_role, dataset = ds,
    join_method = method, n_age_records = nrow(age_df),
    n_matched_records = sum(matched),
    n_map_subjects = n_map,
    n_matched_subjects = n_linked,
    age_coverage = coverage,
    n_eligible_map_units = n_eligible,
    n_matched_eligible_units = n_eligible_matched,
    age_coverage_noncontrol = coverage_noncontrol,
    noncontrol_scope = noncontrol_scope,
    n_subjects_with_conflicting_ages = conflict_n,
    identity_status = identity_status,
    stringsAsFactors = FALSE
  )
}

if (nrow(age_records) && length(map_objects)) {
  # Rebuild source-level records with all possible explicit join keys.
  for (i in seq_len(nrow(schema_df))) {
    sr <- schema_df[i, , drop = FALSE]
    if (is.na(sr$age_column) || sr$n_numeric_exact_age < 1L) next
    source_rows <- age_records[
      age_records$source_file == sr$source_file &
        age_records$sheet == sr$sheet, , drop = FALSE
    ]
    if (!nrow(source_rows)) next

    # Candidate source key columns are carried separately in the extracted records.
    # Use the strongest available exact key and preserve token-only status.
    for (role in names(map_objects)) {
      ds <- map_objects[[role]]$dataset
      if (ds != sr$dataset_hint && sr$dataset_hint != "UNCLASSIFIED") next
      linkage_rows[[length(linkage_rows) + 1L]] <-
        link_one_source_to_map(source_rows, map_objects[[role]], role)
    }
  }
}
linkage_summary <- bind_rows_base(linkage_rows)
linkage_detail <- bind_rows_base(linkage_detail_rows)
write_csv(linkage_summary, file.path(OUT, "05_subject_age_linkage", "01_AGE_TO_SAMPLEMAP_LINKAGE_SUMMARY.csv"))
write_csv(linkage_detail, file.path(OUT, "05_subject_age_linkage", "02_AGE_TO_SAMPLEMAP_LINKAGE_DETAIL.csv"))

# ----------------------------- 6. MATRIX/RDS JOIN -----------------------------
matrix_join_rows <- list()
if (length(rds_matrix_ids) && length(map_objects)) {
  for (i in seq_along(rds_matrix_ids)) {
    rr <- rds_matrix_ids[[i]]
    ids <- unique(rr$row_ids[!is.na(rr$row_ids) & nzchar(rr$row_ids)])
    for (role in names(map_objects)) {
      obj <- map_objects[[role]]
      ds_hint <- dataset_from_path(rr$source_file)
      if (ds_hint != "UNCLASSIFIED" && obj$dataset != ds_hint) next
      map_keep <- rep(TRUE, length(obj$sample_id))
      if (role == "PAMPer_SOMA_QC") {
        qc_col <- find_exact_col(names(obj$data), c("qc_flag", "QC_flag", "qc_status"))
        if (!is.na(qc_col)) map_keep <- toupper(clean_chr(obj$data[[qc_col]])) == "PASS"
      }
      map_keep[is.na(map_keep)] <- FALSE
      map_ids <- unique(obj$sample_id[map_keep & !is.na(obj$sample_id) & nzchar(obj$sample_id)])
      n_match <- if (length(ids) && length(map_ids)) {
        sum(norm_id(ids, obj$dataset) %in% norm_id(map_ids, obj$dataset))
      } else 0L
      matrix_join_rows[[length(matrix_join_rows) + 1L]] <- data.frame(
        source_file = rr$source_file, matrix_node = rr$matrix_node,
        map_role = role, n_matrix_rows = length(rr$row_ids),
        n_unique_matrix_row_ids = length(ids),
        n_unique_map_sample_ids = length(map_ids),
        n_exact_sample_id_matches = n_match,
        matrix_id_match_fraction = if (length(ids)) n_match / length(ids) else NA_real_,
        has_rownames = length(rr$row_ids) > 0L,
        note = if (length(ids)) "Exact row-name/sample_id set comparison; no row-order matching." else
          "No matrix row names available; sample identity cannot be established from this RDS object.",
        stringsAsFactors = FALSE
      )
    }
  }
}
write_csv(bind_rows_base(matrix_join_rows),
          file.path(OUT, "04_sample_map_reconciliation", "03_RESULT1_RDS_MATRIX_IDENTITY_AUDIT.csv"))

# ----------------------------- 7. FEASIBILITY GATES ---------------------------
get_map_summary <- function(role) {
  if (!nrow(map_summary) || !("map_role" %in% names(map_summary))) return(NULL)
  z <- map_summary[map_summary$map_role == role, , drop = FALSE]
  if (nrow(z)) z[1, , drop = FALSE] else NULL
}
has_candidate_link <- function(dataset, role_pattern = NULL) {
  if (!nrow(linkage_summary)) return(FALSE)
  z <- linkage_summary[linkage_summary$dataset == dataset, , drop = FALSE]
  if (!is.null(role_pattern)) z <- z[grepl(role_pattern, z$map_role)]
  any(z$n_matched_subjects > 0 & z$n_subjects_with_conflicting_ages == 0, na.rm = TRUE)
}
best_coverage <- function(dataset, role_pattern = NULL) {
  if (!nrow(linkage_summary)) return(NA_real_)
  z <- linkage_summary[linkage_summary$dataset == dataset, , drop = FALSE]
  if (!is.null(role_pattern)) z <- z[grepl(role_pattern, z$map_role), , drop = FALSE]
  cov_col <- if ("age_coverage_noncontrol" %in% names(z)) "age_coverage_noncontrol" else "age_coverage"
  if (!nrow(z) || !any(is.finite(z[[cov_col]]))) return(NA_real_)
  max(z[[cov_col]], na.rm = TRUE)
}

combat_map_sum <- get_map_summary("COMBAT_primary")
pamper_met_sum <- get_map_summary("PAMPer_metabolomics")
pamper_soma_sum <- get_map_summary("PAMPer_SOMA_primary")

combat_candidate <- has_candidate_link("COMBAT", "COMBAT_primary")
pamper_soma_candidate <- has_candidate_link("PAMPer", "PAMPer_SOMA_primary")
pamper_met_candidate <- has_candidate_link("PAMPer", "PAMPer_metabolomics")

combat_cov <- best_coverage("COMBAT", "COMBAT_primary")
pamper_soma_cov <- best_coverage("PAMPer", "PAMPer_SOMA_primary")
pamper_met_cov <- best_coverage("PAMPer", "PAMPer_metabolomics")

combat_status <- if (combat_candidate) "CANDIDATE_AGE_LINK_FOUND_MANUAL_SOURCE_VALIDATION_REQUIRED" else
  "BLOCKED_NO_SUBJECT_LINKED_NUMERIC_AGE_FOUND"
pamper_soma_status <- if (pamper_soma_candidate) "CANDIDATE_AGE_LINK_FOUND_MANUAL_SOURCE_VALIDATION_REQUIRED" else
  "BLOCKED_NO_SUBJECT_LINKED_NUMERIC_AGE_FOUND"
pamper_met_status <- if (pamper_met_candidate) "TOKEN_LINK_ONLY_REQUIRES_IDENTITY_VALIDATION" else
  "BLOCKED_UNVERIFIED_PARTICIPANT_TOKENS_AND_NO_VERIFIED_AGE_LINK"

gate <- data.frame(
  cohort = c("COMBAT", "PAMPer_SOMA_proteomics", "PAMPer_untargeted_metabolomics"),
  primary_sample_map = c("COMBAT_processed__14__sample_map.csv",
                         "PAMPer_processed__12__sample_map.csv",
                         "PAMPer_processed__sample_map.csv"),
  current_identity_status = c(
    if (!is.null(combat_map_sum)) paste0(combat_map_sum$n_unique_subject_ids, " unique subject IDs; ",
      combat_map_sum$n_rows, " map rows") else "PRIMARY_MAP_NOT_FOUND",
    if (!is.null(pamper_soma_sum)) paste0(pamper_soma_sum$n_unique_subject_ids, " unique subject IDs; ",
      pamper_soma_sum$n_rows, " map rows") else "PRIMARY_MAP_NOT_FOUND",
    if (!is.null(pamper_met_sum)) paste0(pamper_met_sum$n_unique_subject_ids, " verified subject IDs; ",
      pamper_met_sum$n_unique_participant_tokens, " unverified participant tokens; ",
      pamper_met_sum$n_rows, " map rows") else "PRIMARY_MAP_NOT_FOUND"
  ),
  best_age_link_coverage = c(combat_cov, pamper_soma_cov, pamper_met_cov),
  coverage_unit = c("non-control/trauma COMBAT subject IDs where map labels permit",
                    "verified PAMPer SOMA subject IDs",
                    "unverified non-control participant tokens; not subject-level coverage"),
  age_link_candidate_found = c(combat_candidate, pamper_soma_candidate, pamper_met_candidate),
  current_gate = c(combat_status, pamper_soma_status, pamper_met_status),
  statistical_model_authorized = FALSE,
  required_next_action = c(
    "Obtain a de-identified clinical file with C## subject ID, age_years, sex and the sample/timepoint crosswalk; verify against the 856-row map.",
    "Obtain age_years and sex linked to the verified SOMA subject IDs; verify sample-level mapping and QC-PASS intersection.",
    "First recover a validated participant-ID crosswalk for the 195 tokens; then link age and confirm sample/timepoint identity."
  ),
  stringsAsFactors = FALSE
)
write_csv(gate, file.path(OUT, "06_feasibility_gates", "01_FINAL_AGE_METADATA_FEASIBILITY_GATE.csv"))

# Manual review sheet: no source is considered verified until all required fields
# are explicitly approved by the investigator.
manual_review <- if (nrow(linkage_summary)) {
  data.frame(
    source_file = linkage_summary$source_file,
    sheet = linkage_summary$sheet,
    dataset = linkage_summary$dataset,
    map_role = linkage_summary$map_role,
    join_method = linkage_summary$join_method,
    age_coverage = linkage_summary$age_coverage,
    n_matched_subjects = linkage_summary$n_matched_subjects,
    n_subjects_with_conflicting_ages = linkage_summary$n_subjects_with_conflicting_ages,
    source_document_verified = "NO",
    age_definition_verified = "NO",
    ID_crosswalk_verified = "NO",
    omics_sample_join_verified = "NO",
    approved_for_age_model = "NO",
    reviewer_notes = "",
    stringsAsFactors = FALSE
  )
} else {
  data.frame(
    source_file = character(), sheet = character(), dataset = character(),
    map_role = character(), join_method = character(), age_coverage = numeric(),
    n_matched_subjects = integer(), n_subjects_with_conflicting_ages = integer(),
    source_document_verified = character(), age_definition_verified = character(),
    ID_crosswalk_verified = character(), omics_sample_join_verified = character(),
    approved_for_age_model = character(), reviewer_notes = character(),
    stringsAsFactors = FALSE
  )
}
write_csv(manual_review, file.path(OUT, "07_manual_review", "01_MANUAL_AGE_SOURCE_APPROVAL_TEMPLATE.csv"))

# Subject-level templates use existing verified map IDs only. They contain no
# invented age values and are not a substitute for source clinical data.
make_subject_template <- function(role, out_name) {
  obj <- map_objects[[role]]
  if (is.null(obj)) return(invisible(NULL))
  ids <- unique(na.omit(obj$subject_id))
  if (!length(ids)) return(invisible(NULL))
  tmp <- data.frame(
    subject_id = ids, age_years = NA_real_, sex = NA_character_,
    source_file = NA_character_, source_sheet = NA_character_,
    age_definition = NA_character_, source_verified = "NO",
    ID_crosswalk_verified = "NO", stringsAsFactors = FALSE
  )
  write_csv(tmp, file.path(OUT, "07_manual_review", out_name))
}
make_subject_template("COMBAT_primary", "02_COMBAT_SUBJECT_AGE_LINK_TEMPLATE.csv")
make_subject_template("PAMPer_SOMA_primary", "03_PAMPer_SOMA_SUBJECT_AGE_LINK_TEMPLATE.csv")

# ----------------------------- 8. PUBLIC SOURCE REGISTER ----------------------
public_sources <- data.frame(
  cohort = c("COMBAT", "COMBAT", "PAMPer", "PAMPer"),
  source = c(
    "Dryad cohort data deposit",
    "Cohen et al. 2026 primary multiomic paper",
    "Mendeley PAMPer data deposit",
    "Wu et al. 2021 primary PAMPer multi-omic paper"
  ),
  doi_or_accession = c(
    "10.5061/dryad.d51c5b0dn",
    "10.1126/scitranslmed.adw5223",
    "10.17632/vt8nhp2y2t.1",
    "10.1016/j.xcrm.2021.100478"
  ),
  url = c(
    "https://datadryad.org/dataset/doi:10.5061/dryad.d51c5b0dn",
    "https://pmc.ncbi.nlm.nih.gov/articles/PMC13387355/",
    "https://data.mendeley.com/datasets/vt8nhp2y2t/1",
    "https://pmc.ncbi.nlm.nih.gov/articles/PMC8715070/"
  ),
  age_metadata_implication = c(
    "Public deposit contains omics data; Dryad states clinical data are available upon request. Sample labels include anonymized C## and Hour###.",
    "Patient-level data and additional information required for reanalysis are available from corresponding authors upon request.",
    "Public deposit provides PAMPer omics data; the local project inventory must be checked for any separate clinical crosswalk.",
    "Supplementary Table S1/S2 are demographic information grouped by outcome; patient-level reanalysis data are available from the lead contact upon request."
  ),
  model_use = c(
    "No age interaction without a de-identified C##-to-age crosswalk.",
    "No age interaction without a patient-level age/ID/sample crosswalk.",
    "Do not treat participant tokens as verified IDs.",
    "Aggregate demographic summaries are not individual-level age observations."
  ),
  stringsAsFactors = FALSE
)
write_csv(public_sources, file.path(OUT, "01_source_inventory", "02_PUBLIC_SOURCE_REGISTER.csv"))

# ----------------------------- 9. DATA REQUEST SPECIFICATION ------------------
request_spec <- data.frame(
  cohort = c("COMBAT", "COMBAT", "PAMPer", "PAMPer", "PAMPer"),
  required_field = c(
    "deidentified_subject_id", "age_years_at_injury_or_enrollment",
    "deidentified_subject_id", "age_years_at_enrollment", "sample_id_to_subject_id_timepoint_crosswalk"
  ),
  reason = c(
    "Must match the existing C## participant key.",
    "Numeric age is the exposure; aggregate median/IQR is insufficient.",
    "Must match the verified PAMPer SOMA subject IDs and/or resolve metabolomics tokens.",
    "Needed for continuous age modelling; age bands alone are insufficient.",
    "Required to connect clinical age to ED/24h/72h omics observations without row-order inference."
  ),
  privacy_boundary = "De-identified study IDs and age in years only; no names, dates of birth, addresses or other direct identifiers requested.",
  stringsAsFactors = FALSE
)
write_csv(request_spec, file.path(OUT, "07_manual_review", "04_AUTHOR_DATA_REQUEST_FIELD_SPECIFICATION.csv"))

# ----------------------------- 10. FINAL REPORT -------------------------------
count_age_sources <- if (nrow(schema_df)) {
  sum(!is.na(schema_df$age_column) & schema_df$n_numeric_exact_age > 0L)
} else 0L
count_aggregate_age <- if (nrow(age_row_labels)) nrow(age_row_labels) else 0L
count_link_rows <- nrow(linkage_summary)

report <- c(
  "RESULT 6 | STAGE 6.7 v1.0",
  "COMBAT/PAMPer AGE METADATA RECOVERY AND FEASIBILITY AUDIT",
  paste0("Generated: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  "",
  "SCOPE",
  "Read-only source and metadata audit. No Result 1 models were refitted; no XCMS, raw-MS processing, differential testing or age-interaction model was run.",
  paste0("Candidate local files scanned: ", nrow(inventory)),
  paste0("Table/workbook/RDS metadata schemas inspected: ", nrow(schema_df)),
  paste0("Source tables with numeric age plus an ID candidate: ", count_age_sources),
  paste0("Tables with possible age row-labels but no age column: ", count_aggregate_age),
  paste0("Age-to-sample-map linkage summaries: ", count_link_rows),
  "",
  "FROZEN SAMPLE-MAP CONTEXT",
  "COMBAT primary map: expected 856 observations and 215 verified subject IDs (118 trauma + 97 healthy controls); exact local map counts are reported in 04_sample_map_reconciliation.",
  "PAMPer untargeted metabolomics: 503 observations; 195 participant tokens were previously audited as unverified, with no verified subject IDs. Do not use these tokens as patient IDs.",
  "PAMPer SOMA proteomics: 331 normalized observations and 153 verified subjects; 45/153 complete ED-24h-72h triads. The __12 primary map, __19 QC map and __26 alternate map are kept distinct.",
  "",
  "PUBLIC DATA AVAILABILITY",
  "COMBAT Dryad provides the omics data and states that clinical data are available upon request. Its public sample labels use anonymized C## patient identifiers and Hour### timepoints.",
  "PAMPer supplementary demographic Tables S1/S2 are described as grouped by outcome; aggregate summaries cannot be converted into individual patient ages. Patient-level reanalysis information is available from the lead contact upon request.",
  "",
  "INTERPRETATION",
  "A numeric age column without a verified subject/sample ID join is not usable for age-by-time inference.",
  "An exact sample-map join is still a candidate until the original source document, age definition, ID crosswalk and omics sample join are manually verified.",
  "PAMPer metabolomics remains blocked until the participant-token identity problem is independently resolved.",
  "No age values are inferred from age bands, group labels, sample numbers, published cohort medians, or timepoint labels.",
  "",
  "NEXT ACTION",
  "Review 06_feasibility_gates/01_FINAL_AGE_METADATA_FEASIBILITY_GATE.csv and 07_manual_review/01_MANUAL_AGE_SOURCE_APPROVAL_TEMPLATE.csv.",
  "If no subject-linked numeric ages are found, request only de-identified subject IDs, numeric age in years, sex and sample/timepoint crosswalk from the corresponding study teams.",
  "Only after the manual source/ID/omics gates are approved should a separate age-by-time modelling stage be considered.",
  "",
  "OUTPUTS",
  "01_source_inventory/01_CANDIDATE_SOURCE_FILE_INVENTORY.csv",
  "01_source_inventory/02_PUBLIC_SOURCE_REGISTER.csv",
  "02_schema_audit/01_WORKBOOK_AND_TABLE_SCHEMA_AUDIT.csv",
  "02_schema_audit/02_RDS_MATRIX_DIMENSION_AND_SAMPLE_ID_AUDIT.csv",
  "03_age_candidates/01_NUMERIC_AGE_RECORD_CANDIDATES.csv",
  "03_age_candidates/02_AGE_ROW_LABEL_CANDIDATES.csv",
  "04_sample_map_reconciliation/01_CANONICAL_SAMPLE_MAP_SUMMARY.csv",
  "04_sample_map_reconciliation/02_PAMPER_SOMA_MAP_VERSION_RECONCILIATION.csv",
  "05_subject_age_linkage/01_AGE_TO_SAMPLEMAP_LINKAGE_SUMMARY.csv",
  "05_subject_age_linkage/02_AGE_TO_SAMPLEMAP_LINKAGE_DETAIL.csv",
  "06_feasibility_gates/01_FINAL_AGE_METADATA_FEASIBILITY_GATE.csv",
  "07_manual_review/01_MANUAL_AGE_SOURCE_APPROVAL_TEMPLATE.csv"
)
writeLines(report, file.path(OUT, "08_report", "STAGE6_7_FINAL_AUDIT_REPORT.txt"), useBytes = TRUE)

status <- if (nrow(gate) && all(grepl("^CANDIDATE_AGE_LINK_FOUND", gate$current_gate[1:2]))) {
  "AGE_LINK_CANDIDATES_FOUND_MANUAL_VALIDATION_REQUIRED"
} else {
  "SOURCE_AUDIT_COMPLETE_AGE_LINK_NOT_YET_CERTIFIED"
}
writeLines(status, file.path(OUT, "00_logs", "STAGE_STATUS.txt"), useBytes = TRUE)
writeLines(capture.output(sessionInfo()), file.path(OUT, "00_logs", "R_SESSION_INFO.txt"), useBytes = TRUE)

out_files <- list.files(OUT, recursive = TRUE, full.names = TRUE, include.dirs = FALSE)
manifest <- data.frame(
  file = substring(out_files, nchar(OUT) + 2L),
  size_bytes = as.numeric(file.info(out_files)$size),
  md5 = unname(tools::md5sum(out_files)),
  stringsAsFactors = FALSE
)
write_csv(manifest, file.path(OUT, "00_logs", "OUTPUT_MANIFEST.csv"))

if (dir.exists(zip_extract_dir)) unlink(zip_extract_dir, recursive = TRUE)
log_msg("Stage 6.7 finished: ", status, "; output=", OUT)
cat("\nStage 6.7 completed: ", status, "\nOutput directory: ", OUT, "\n")
###############################################################################
# END OF SCRIPT
###############################################################################
