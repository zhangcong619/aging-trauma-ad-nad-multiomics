###############################################################################
# RESULT 3 | STAGE 3.1
# Cross-disease input audit and evidence harmonization
# Version: 1.0.1
# Date: 2026-11-20
#
# PURPOSE
#   1) Import frozen Result 1 trauma pathway evidence and frozen Result 2 AD
#      evidence without refitting any completed model.
#   2) Harmonize evidence to the same eight global pathway families used in R1.
#   3) Separate inferential evidence, descriptive evidence, and candidate-only
#      chemical annotations.
#   4) Generate an auditable trauma-versus-AD evidence matrix and preliminary
#      publication-style figures.
#
# IMPORTANT SCIENTIFIC BOUNDARIES
#   - No raw matrices are pooled across cohorts, diseases, or platforms.
#   - No completed Result 1 or Result 2 model is refitted.
#   - PAMPer metabolomics remains descriptive only; no patient-level pairing
#     or inferential p/q-values are created.
#   - DATA614 M01/M02 remain exploratory co-variation modules, not validated
#     biochemical pathways.
#   - MSV000096802 remains sample/injection-level exploratory evidence because
#     participant IDs were not independently verified.
#   - PR002628 lipid labels remain source annotations; no covariate adjustment
#     for age, sex, APOE, MMSE, CERAD, or Braak was available in the frozen map.
#   - TgF344-AD mass matches remain candidates unless supported by inferential
#     group contrasts and chemical confirmation. FT10321 has no group test.
#   - The aging/tracer dataset MSV000087933 is excluded here and reserved for
#     Result 6.
#   - A shared pathway label does not mean the same metabolite was replicated.
#   - No cross-disease pooled effect size, meta-analysis, or causal claim is made.
#
# INPUTS (auto-discovered under PROJECT_ROOT; override paths below if needed)
#   Result 1:
#     Result1_Global_Pathway_NAD_Evidence_Harmonization_v1.0.2.2.3_REPAIRED.xlsx
#     Global_pathway_evidence_matrix_all_layers.csv (preferred, if present)
#     Result1_Global_Pathway_and_NAD_Prioritization.xlsx (optional fallback)
#   Result 2:
#     Result2_Evidence_Integration_Master_v1_0.csv
#     Result2_Supplementary_Tables_v1_0.xlsx
#
# RUN
#   source("@AD8_ROOT@/Stage3_1_CrossDisease_Input_Audit_and_Harmonization.R",
#          encoding = "UTF-8")
###############################################################################

options(stringsAsFactors = FALSE, scipen = 999)
set.seed(20261119)

# =============================================================================
# 0. USER CONFIGURATION
# =============================================================================

PROJECT_ROOT <- "@AD8_ROOT@"

R1_REPAIRED_WORKBOOK_OVERRIDE <- file.path(
  PROJECT_ROOT,
  "Result1_Global_Immunometabolic_Pathway_Discovery_v1.0.2.2.3",
  "06_tables",
  "Result1_Global_Pathway_NAD_Evidence_Harmonization_v1.0.2.2.3_REPAIRED.xlsx"
)
R1_PATHWAY_EVIDENCE_CSV_OVERRIDE <- NA_character_
R1_PATHWAY_WORKBOOK_OVERRIDE <- NA_character_

R2_EVIDENCE_MASTER_OVERRIDE <- file.path(
  PROJECT_ROOT, "Result2_Evidence_Integration_Master_v1_0.csv"
)
R2_SUPPLEMENTARY_WORKBOOK_OVERRIDE <- NA_character_

OUTPUT_ROOT <- file.path(
  PROJECT_ROOT,
  "Result3_CrossDisease_Integration",
  "Stage3_1_Input_Audit_and_Evidence_Harmonization_v1.0"
)

AUTO_INSTALL_PACKAGES <- TRUE
SAVE_PNG <- TRUE
SAVE_TIFF <- TRUE
PNG_DPI <- 300
TIFF_DPI <- 600

# =============================================================================
# 1. PACKAGES
# =============================================================================

required_packages <- c(
  "readr", "readxl", "dplyr", "tidyr", "stringr", "purrr",
  "tibble", "ggplot2", "openxlsx", "digest", "scales"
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
  stop("Missing required packages: ", paste(still_missing, collapse = ", "))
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
  library(scales)
})

if (!dir.exists(PROJECT_ROOT)) {
  stop("PROJECT_ROOT does not exist: ", PROJECT_ROOT,
       "\nEdit PROJECT_ROOT in Section 0.")
}

# =============================================================================
# 2. OUTPUT FOLDERS, LOGGING, AND UTILITIES
# =============================================================================

out_dirs <- c(
  "00_logs",
  "01_input_validation",
  "02_frozen_R1_evidence",
  "03_frozen_R2_evidence",
  "04_pathway_harmonization",
  "05_cross_disease_comparison",
  "06_figures",
  "07_tables",
  "08_report",
  "09_reproducibility"
)
dir.create(OUTPUT_ROOT, recursive = TRUE, showWarnings = FALSE)
invisible(lapply(file.path(OUTPUT_ROOT, out_dirs),
                 dir.create, recursive = TRUE, showWarnings = FALSE))

LOG_FILE <- file.path(OUTPUT_ROOT, "00_logs", "Stage3_1_execution_log.txt")

log_msg <- function(..., .sep = "") {
  z <- paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
              " | ", paste(..., collapse = .sep))
  cat(z, "\n")
  cat(z, "\n", file = LOG_FILE, append = TRUE)
}

write_csv_safe <- function(x, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  x <- as.data.frame(x)
  if (ncol(x) == 0L) x <- data.frame(note = "No columns available")
  readr::write_csv(x, path, na = "")
}

sha256_file <- function(path) {
  if (is.null(path) || is.na(path) || !file.exists(path)) return(NA_character_)
  digest::digest(file = path, algo = "sha256")
}

norm_key <- function(x) {
  x <- tolower(trimws(as.character(x)))
  x[is.na(x)] <- ""
  gsub("[^a-z0-9]+", "", x)
}

safe_num <- function(x) suppressWarnings(as.numeric(as.character(x)))

find_exact_file <- function(file_name, override = NA_character_,
                            roots = PROJECT_ROOT, required = TRUE) {
  if (!is.na(override) && nzchar(override)) {
    if (!file.exists(override)) stop("Override file does not exist: ", override)
    return(normalizePath(override, winslash = "/", mustWork = TRUE))
  }

  hits <- unique(unlist(lapply(roots[dir.exists(roots)], function(root) {
    all_files <- list.files(root, recursive = TRUE, full.names = TRUE)
    all_files[tolower(basename(all_files)) == tolower(file_name)]
  })))
  hits <- hits[file.exists(hits)]

  if (length(hits) == 0L) {
    if (interactive()) {
      message("Select input file: ", file_name)
      chosen <- tryCatch(file.choose(), error = function(e) "")
      if (nzchar(chosen) && file.exists(chosen)) {
        return(normalizePath(chosen, winslash = "/", mustWork = TRUE))
      }
    }
    if (required) stop("Required input not found: ", file_name,
                       "\nSearch roots: ", paste(roots, collapse = "; "),
                       "\nSet the corresponding *_OVERRIDE path in Section 0.")
    return(NA_character_)
  }

  if (length(hits) > 1L) {
    mt <- file.info(hits)$mtime
    hits <- hits[order(mt, decreasing = TRUE)]
    log_msg("Multiple copies found for ", file_name,
            "; selected most recently modified: ", hits[1])
  }
  normalizePath(hits[1], winslash = "/", mustWork = TRUE)
}

read_sheet_safe <- function(path, sheet) {
  if (is.na(path) || !file.exists(path)) return(NULL)
  ss <- readxl::excel_sheets(path)
  if (!sheet %in% ss) return(NULL)
  as.data.frame(readxl::read_excel(path, sheet = sheet,
                                   .name_repair = "minimal"),
                check.names = FALSE)
}

find_col <- function(df, candidates) {
  if (is.null(df) || nrow(df) == 0L) return(NA_character_)
  nms <- names(df)
  key <- norm_key(nms)
  cand <- norm_key(candidates)
  hit <- which(key %in% cand)
  if (length(hit)) nms[hit[1]] else NA_character_
}

# =============================================================================
# 3. LOCATE AND FREEZE INPUT FILES
# =============================================================================

R1_ROOT <- file.path(PROJECT_ROOT,
  "Result1_Global_Immunometabolic_Pathway_Discovery_v1.0.2.2.3")

# STRICT VERSION LOCK: only the repaired v1.0.2.2.3 workbook is accepted.
R1_REPAIRED_WORKBOOK <- NA_character_
if (!is.na(R1_REPAIRED_WORKBOOK_OVERRIDE) &&
    file.exists(R1_REPAIRED_WORKBOOK_OVERRIDE)) {
  R1_REPAIRED_WORKBOOK <- normalizePath(
    R1_REPAIRED_WORKBOOK_OVERRIDE, winslash = "/", mustWork = TRUE
  )
} else if (dir.exists(R1_ROOT)) {
  r1_hits <- list.files(
    R1_ROOT, recursive = TRUE, full.names = TRUE,
    pattern = "^Result1_Global_Pathway_NAD_Evidence_Harmonization_v1\\.0\\.2\\.2\\.3_REPAIRED\\.xlsx$",
    ignore.case = TRUE
  )
  if (length(r1_hits) > 0L) {
    R1_REPAIRED_WORKBOOK <- normalizePath(
      r1_hits[1], winslash = "/", mustWork = TRUE
    )
  }
}
if (is.na(R1_REPAIRED_WORKBOOK)) {
  stop(
    "Required repaired Result 1 v1.0.2.2.3 workbook not found.\n",
    "Expected under: ", R1_ROOT,
    "\nThe script will not fall back to v1.0.2.1 or v1.0.1."
  )
}

# Search for the pathway matrix only inside the final v1.0.2.2.3 folder.
R1_PATHWAY_EVIDENCE_CSV <- NA_character_
if (!is.na(R1_PATHWAY_EVIDENCE_CSV_OVERRIDE) &&
    file.exists(R1_PATHWAY_EVIDENCE_CSV_OVERRIDE)) {
  R1_PATHWAY_EVIDENCE_CSV <- normalizePath(
    R1_PATHWAY_EVIDENCE_CSV_OVERRIDE, winslash = "/", mustWork = TRUE
  )
} else if (dir.exists(R1_ROOT)) {
  r1_csv_hits <- list.files(
    R1_ROOT, recursive = TRUE, full.names = TRUE,
    pattern = "^Global_pathway_evidence_matrix_all_layers\\.csv$",
    ignore.case = TRUE
  )
  if (length(r1_csv_hits) > 0L) {
    r1_csv_hits <- r1_csv_hits[
      order(file.info(r1_csv_hits)$mtime, decreasing = TRUE)
    ]
    R1_PATHWAY_EVIDENCE_CSV <- normalizePath(
      r1_csv_hits[1], winslash = "/", mustWork = TRUE
    )
  }
}

# Legacy v1.0.1 prioritization workbook intentionally disabled.
R1_PATHWAY_WORKBOOK <- NA_character_

R2_EVIDENCE_MASTER <- find_exact_file(
  "Result2_Evidence_Integration_Master_v1_0.csv",
  R2_EVIDENCE_MASTER_OVERRIDE,
  roots = PROJECT_ROOT,
  required = TRUE
)

R2_SUPPLEMENTARY_WORKBOOK <- find_exact_file(
  "Result2_Supplementary_Tables_v1_0.xlsx",
  R2_SUPPLEMENTARY_WORKBOOK_OVERRIDE,
  roots = PROJECT_ROOT,
  required = TRUE
)

input_paths <- tibble(
  input_name = c(
    "R1_repaired_evidence_workbook",
    "R1_pathway_evidence_matrix_csv",
    "R1_pathway_prioritization_workbook",
    "R2_evidence_integration_master",
    "R2_supplementary_workbook"
  ),
  path = c(
    R1_REPAIRED_WORKBOOK,
    R1_PATHWAY_EVIDENCE_CSV,
    R1_PATHWAY_WORKBOOK,
    R2_EVIDENCE_MASTER,
    R2_SUPPLEMENTARY_WORKBOOK
  )
) %>%
  mutate(
    exists = !is.na(path) & file.exists(path),
    bytes = ifelse(exists, file.info(path)$size, NA_real_),
    modified = ifelse(exists,
      as.character(file.info(path)$mtime), NA_character_),
    sha256 = vapply(path, sha256_file, character(1))
  )

write_csv_safe(input_paths,
  file.path(OUTPUT_ROOT, "01_input_validation", "R3_input_file_manifest.csv"))

log_msg("R1 repaired workbook: ", R1_REPAIRED_WORKBOOK)
log_msg("R1 pathway evidence CSV: ",
        ifelse(is.na(R1_PATHWAY_EVIDENCE_CSV), "NOT FOUND", R1_PATHWAY_EVIDENCE_CSV))
log_msg("R1 pathway workbook: ",
        ifelse(is.na(R1_PATHWAY_WORKBOOK), "NOT FOUND", R1_PATHWAY_WORKBOOK))
log_msg("R2 evidence master: ", R2_EVIDENCE_MASTER)
log_msg("R2 supplementary workbook: ", R2_SUPPLEMENTARY_WORKBOOK)

# =============================================================================
# 4. IMPORT FROZEN RESULT 1 TRAUMA EVIDENCE
# =============================================================================

r1_sheets <- readxl::excel_sheets(R1_REPAIRED_WORKBOOK)
write_csv_safe(
  tibble(sheet_name = r1_sheets),
  file.path(OUTPUT_ROOT, "01_input_validation", "R1_repaired_workbook_sheet_inventory.csv")
)

r1_global_pathways <- read_sheet_safe(R1_REPAIRED_WORKBOOK,
                                      "Global_pathway_context")
if (is.null(r1_global_pathways)) {
  stop("The repaired Result 1 workbook lacks the required sheet ",
       "'Global_pathway_context'.")
}

required_r1_path_cols <- c(
  "pathway_id", "pathway_name", "priority_rank", "min_q_rank_enrichment"
)
missing_r1 <- setdiff(required_r1_path_cols, names(r1_global_pathways))
if (length(missing_r1)) {
  stop("Global_pathway_context lacks required columns: ",
       paste(missing_r1, collapse = ", "))
}

r1_global_pathways <- r1_global_pathways %>%
  mutate(
    priority_rank = safe_num(priority_rank),
    min_q_rank_enrichment = safe_num(min_q_rank_enrichment)
  ) %>%
  arrange(priority_rank)

# Prefer the final-version layer-level CSV. Use the older workbook only as a
# transparent fallback, and record which source supplied the table.
r1_layer_evidence <- NULL
r1_layer_evidence_source <- NA_character_

if (!is.na(R1_PATHWAY_EVIDENCE_CSV) &&
    file.exists(R1_PATHWAY_EVIDENCE_CSV)) {
  r1_layer_evidence <- as.data.frame(readr::read_csv(
    R1_PATHWAY_EVIDENCE_CSV, show_col_types = FALSE,
    name_repair = "minimal"
  ))
  r1_layer_evidence_source <- R1_PATHWAY_EVIDENCE_CSV
}

if (is.null(r1_layer_evidence)) {
  # Use the layer-level table from the same final repaired workbook if it is
  # present. Do not silently substitute an older Result 1 analysis workbook.
  r1_layer_evidence <- read_sheet_safe(R1_REPAIRED_WORKBOOK,
                                       "Pathway_evidence_matrix")
  if (!is.null(r1_layer_evidence)) {
    r1_layer_evidence_source <- paste0(R1_REPAIRED_WORKBOOK,
                                       " [Pathway_evidence_matrix]")
  }
}

if (is.null(r1_layer_evidence)) {
  # Some repaired workbooks contain the final summary but not the full
  # layer-by-timepoint matrix. Continue with global ranking only, and flag it.
  log_msg("WARNING: no layer-level R1 pathway evidence matrix found.")
  r1_layer_evidence <- data.frame()
} else {
  required_layer_cols <- c("layer", "pathway_id")
  missing_layer <- setdiff(required_layer_cols, names(r1_layer_evidence))
  if (length(missing_layer)) {
    stop("R1 layer-level pathway evidence lacks: ",
         paste(missing_layer, collapse = ", "))
  }
}

r1_nad_scope <- read_sheet_safe(R1_REPAIRED_WORKBOOK, "NAD_candidate_scope")
r1_combat_nad <- read_sheet_safe(R1_REPAIRED_WORKBOOK, "COMBAT_NAD_metabolites")
r1_pamper_modules <- read_sheet_safe(R1_REPAIRED_WORKBOOK,
                                     "PAMPer_module_summary_fixed")
r1_protein_targets <- read_sheet_safe(R1_REPAIRED_WORKBOOK,
                                      "Six_target_contrasts")
r1_chemical_crosswalk <- read_sheet_safe(
  R1_REPAIRED_WORKBOOK, "Chemical_crosswalk_exact"
)

write_csv_safe(r1_global_pathways,
  file.path(OUTPUT_ROOT, "02_frozen_R1_evidence", "R1_global_pathway_context.csv"))
write_csv_safe(r1_layer_evidence,
  file.path(OUTPUT_ROOT, "02_frozen_R1_evidence", "R1_pathway_evidence_by_layer.csv"))
if (!is.null(r1_nad_scope)) write_csv_safe(r1_nad_scope,
  file.path(OUTPUT_ROOT, "02_frozen_R1_evidence", "R1_NAD_candidate_scope.csv"))
if (!is.null(r1_combat_nad)) write_csv_safe(r1_combat_nad,
  file.path(OUTPUT_ROOT, "02_frozen_R1_evidence", "R1_COMBAT_NAD_metabolites.csv"))
if (!is.null(r1_pamper_modules)) write_csv_safe(r1_pamper_modules,
  file.path(OUTPUT_ROOT, "02_frozen_R1_evidence", "R1_PAMPer_module_descriptive.csv"))
if (!is.null(r1_protein_targets)) write_csv_safe(r1_protein_targets,
  file.path(OUTPUT_ROOT, "02_frozen_R1_evidence", "R1_PAMPer_target_protein_contrasts.csv"))
if (!is.null(r1_chemical_crosswalk)) write_csv_safe(r1_chemical_crosswalk,
  file.path(OUTPUT_ROOT, "02_frozen_R1_evidence", "R1_chemical_crosswalk_exact_sheet.csv"))

# Inferential R1 layers only. PAMPer metabolomics is explicitly descriptive.
inferential_trauma_layers <- c(
  "COMBAT_metabolomics", "COMBAT_proteomics", "PAMPer_proteomics"
)

if (nrow(r1_layer_evidence) > 0L) {
  q_col <- find_col(r1_layer_evidence,
    c("q_rank_enrichment_BH", "q_rank_enrichment", "q_BH_rank",
      "min_q_rank_enrichment"))
  if (is.na(q_col)) {
    log_msg("WARNING: no recognizable rank-enrichment q column in R1 layer matrix.")
    r1_layer_evidence$.__q_rank <- NA_real_
  } else {
    r1_layer_evidence$.__q_rank <- safe_num(r1_layer_evidence[[q_col]])
  }

  r1_layer_evidence$.__layer <- as.character(r1_layer_evidence$layer)
  r1_layer_evidence$.__is_inferential_layer <-
    r1_layer_evidence$.__layer %in% inferential_trauma_layers

  r1_trauma_pathway_summary <- r1_layer_evidence %>%
    filter(.__is_inferential_layer) %>%
    group_by(pathway_id) %>%
    summarise(
      n_trauma_inferential_layer_timepoints = n(),
      n_trauma_layer_timepoints_q05 = sum(.__q_rank < 0.05, na.rm = TRUE),
      n_trauma_layers_q05 = n_distinct(.__layer[!is.na(.__q_rank) & .__q_rank < 0.05]),
      min_trauma_q_rank = if (all(is.na(.__q_rank))) NA_real_ else min(.__q_rank, na.rm = TRUE),
      trauma_inferential_support = any(.__q_rank < 0.05, na.rm = TRUE),
      .groups = "drop"
    )
} else {
  r1_trauma_pathway_summary <- r1_global_pathways %>%
    transmute(
      pathway_id,
      n_trauma_inferential_layer_timepoints = NA_integer_,
      n_trauma_layer_timepoints_q05 = NA_integer_,
      n_trauma_layers_q05 = NA_integer_,
      min_trauma_q_rank = min_q_rank_enrichment,
      trauma_inferential_support = !is.na(min_q_rank_enrichment) &
        min_q_rank_enrichment < 0.05
    )
}

# Keep PAMPer metabolomics as descriptive support, never inferential.
pamper_descriptive_pathways <- data.frame()
if (!is.null(r1_pamper_modules) && nrow(r1_pamper_modules) > 0L) {
  pamper_descriptive_pathways <- r1_pamper_modules %>%
    mutate(module = as.character(module)) %>%
    transmute(
      dataset = "PAMPer_metabolomics",
      pathway_or_module = module,
      descriptive_support = TRUE,
      inference_status = "DESCRIPTIVE_ONLY_NO_PATIENT_LEVEL_PAIRING"
    )
}
write_csv_safe(pamper_descriptive_pathways,
  file.path(OUTPUT_ROOT, "02_frozen_R1_evidence",
            "R1_PAMPer_metabolomics_descriptive_support.csv"))

# =============================================================================
# 5. IMPORT FROZEN RESULT 2 AD EVIDENCE
# =============================================================================

r2_master <- as.data.frame(readr::read_csv(
  R2_EVIDENCE_MASTER, show_col_types = FALSE,
  name_repair = "minimal"
))
required_r2_master_cols <- c(
  "dataset", "analysis_layer", "data_scope", "key_result",
  "evidence_grade", "limitations"
)
missing_r2 <- setdiff(required_r2_master_cols, names(r2_master))
if (length(missing_r2)) {
  stop("R2 evidence master lacks required columns: ",
       paste(missing_r2, collapse = ", "))
}

r2_sheets <- readxl::excel_sheets(R2_SUPPLEMENTARY_WORKBOOK)
r2_sheet_inventory <- map_dfr(r2_sheets, function(sh) {
  dat <- tryCatch(readxl::read_excel(
    R2_SUPPLEMENTARY_WORKBOOK, sheet = sh, n_max = 5,
    .name_repair = "minimal"
  ), error = function(e) NULL)
  tibble(
    sheet_name = sh,
    preview_rows = if (is.null(dat)) NA_integer_ else nrow(dat),
    n_columns = if (is.null(dat)) NA_integer_ else ncol(dat),
    columns = if (is.null(dat)) NA_character_ else
      paste(names(dat), collapse = " | ")
  )
})
write_csv_safe(r2_sheet_inventory,
  file.path(OUTPUT_ROOT, "01_input_validation",
            "R2_supplementary_workbook_sheet_inventory.csv"))
write_csv_safe(r2_master,
  file.path(OUTPUT_ROOT, "03_frozen_R2_evidence",
            "R2_Evidence_Integration_Master_frozen.csv"))

# Export every supplementary sheet as a CSV audit copy. This is read-only and
# does not change the frozen source workbook.
R2_SHEET_EXPORT_DIR <- file.path(OUTPUT_ROOT, "03_frozen_R2_evidence",
                                 "supplementary_sheet_exports")
dir.create(R2_SHEET_EXPORT_DIR, recursive = TRUE, showWarnings = FALSE)

r2_sheet_objects <- list()
for (sh in r2_sheets) {
  dat <- tryCatch(as.data.frame(readxl::read_excel(
    R2_SUPPLEMENTARY_WORKBOOK, sheet = sh,
    .name_repair = "minimal"
  ), check.names = FALSE), error = function(e) NULL)
  if (!is.null(dat)) {
    r2_sheet_objects[[sh]] <- dat
    safe_name <- gsub("[^A-Za-z0-9_-]+", "_", sh)
    write_csv_safe(dat, file.path(R2_SHEET_EXPORT_DIR,
                                  paste0("R2_", safe_name, ".csv")))
  }
}

# =============================================================================
# 6. CURATED AD PATHWAY CROSSWALK
# =============================================================================
# The mapping below is deliberately conservative. It maps AD findings to the
# same broad pathway families used in Result 1, but retains the original
# compartment, statistical level, identity confidence, and eligibility.
#
# "primary_convergence_eligible" means that the evidence can contribute to a
# descriptive cross-disease pathway comparison. It does NOT imply exact
# metabolite replication or causal pathway activity.

ad_pathway_evidence <- tibble::tribble(
  ~dataset, ~compartment, ~pathway_id, ~pathway_name, ~subpathway,
  ~feature_or_signal, ~q_value, ~q_type, ~direction, ~evidence_tier,
  ~identity_confidence, ~primary_convergence_eligible, ~interpretation_note,

  "MSV000096802", "Human peripheral; positive mode",
  "P6_Lipid_metabolism", "Lipid metabolism", "Glycosphingolipid",
  "Glycosphingolipid class score; Gb3-labelled features",
  0.00378, "class-score BH q", "Gb3-labelled features higher in AD",
  "Human peripheral exploratory inferential signal",
  "Source labels; not MS/MS-confirmed", TRUE,
  "Injection-level evidence; participant IDs not verified; class-level q is significant",

  "MSV000096802", "Human peripheral; positive mode",
  "P6_Lipid_metabolism", "Lipid metabolism", "Acylcarnitine / fatty-acid oxidation",
  "Acylcarnitine class score; tetradecanoyl-L-carnitine (C14)",
  0.00585, "class-score BH q", "C14 feature higher in AD",
  "Human peripheral exploratory inferential signal",
  "Source labels; not MS/MS-confirmed", TRUE,
  "Injection-level evidence; class-level q is significant",

  "MSV000096802", "Human peripheral; positive mode",
  "P6_Lipid_metabolism", "Lipid metabolism", "Cholesteryl ester / sterol",
  "Cholesteryl ester class score",
  0.02796, "class-score BH q", "Direction not assigned from master summary",
  "Human peripheral exploratory inferential signal",
  "Class-score annotation", TRUE,
  "Injection-level evidence; no participant-level covariate adjustment",

  "MSV000096802", "Human peripheral; negative mode",
  "P6_Lipid_metabolism", "Lipid metabolism", "Lysophosphatidic acid / glycerophospholipid",
  "LPA class score; LPA(16:0), LPA(18:2), LPA(18:1)",
  0.00154, "class-score BH q", "LPA-labelled features higher in AD",
  "Human peripheral exploratory inferential signal",
  "Source labels; not MS/MS-confirmed", TRUE,
  "Injection-level evidence; class-level q is significant",

  "PR002628", "Human brain",
  "P6_Lipid_metabolism", "Lipid metabolism", "Lysophospholipid / glycerophospholipid",
  "LPE(22:6)",
  0.0143, "symptomatic AD vs control global pairwise BH q",
  "Lower in symptomatic AD",
  "Human brain feature-level inferential signal",
  "Source-annotated lipid; not independently MS/MS-confirmed", TRUE,
  "Omnibus q=0.0187; pairwise q=0.0143; no age/sex/APOE/MMSE/CERAD/Braak adjustment",

  "TgF344-AD_HILIC", "Preclinical hippocampus",
  "P4_Tryptophan_kynurenine", "Tryptophan-kynurenine metabolism",
  "Kynurenine branch", "Kynurenine-like FT04261",
  0.0439, "AD-internal age-contrast median-scaling FDR",
  "Higher with age within AD genotype",
  "Age-associated candidate; not AD-vs-WT or genotype-by-age evidence",
  "MS1 mass-compatible candidate", FALSE,
  "22-month AD-vs-WT FDR=0.0862/0.0795; genotype-by-age FDR=0.691; do not count as AD-specific convergence",

  "TgF344-AD_HILIC", "Preclinical hippocampus",
  "P1_NAD_core_metabolism", "NAD+ core metabolism",
  "Nicotinamide turnover", "NAM-like FT01631 and FT01632",
  NA_real_, "No significant genotype or genotype-by-age test",
  "No inferential direction",
  "Candidate-only; not significant in primary AD contrasts",
  "MS1 mass-compatible; FT01632 multi-peak ambiguity", FALSE,
  "No direct NAD+, NADH, NMN, NR, ADPR, NADP+ or NADPH match in the targeted library",

  "TgF344-AD_C18", "Preclinical hippocampus",
  "P1_NAD_core_metabolism", "NAD+ core metabolism",
  "Direct coenzyme candidate", "NAD+-compatible FT10321",
  NA_real_, "Group tests not run",
  "No inferential direction",
  "MS1 candidate-only",
  "−0.90 ppm MS1 match; no MS/MS or standard", FALSE,
  "Only one completed XCMS batch; do not infer genotype association or NAD-pool change",

  "DATA614", "Human primary metabolomics",
  "P1_NAD_core_metabolism", "NAD+ core metabolism",
  "NAD-related exact-mass screen", "No 5- or 10-ppm NAD candidate; one Level-4 candidate at 18.73 ppm",
  NA_real_, "No strict candidate; no validated NAD feature",
  "No inferential direction",
  "No strict NAD evidence",
  "Unresolved features; acquisition mode assumption not verified", FALSE,
  "Does not establish biological absence of NAD-related abnormalities"
)

write_csv_safe(ad_pathway_evidence,
  file.path(OUTPUT_ROOT, "04_pathway_harmonization",
            "R3_AD_pathway_evidence_curated_crosswalk.csv"))

# Excluded or contextual signals that must not be promoted to primary AD
# pathway support in this Result 3 comparison.
ad_context_only <- ad_pathway_evidence %>%
  filter(!primary_convergence_eligible) %>%
  select(dataset, compartment, pathway_id, subpathway, feature_or_signal,
         q_value, q_type, evidence_tier, identity_confidence,
         interpretation_note)

write_csv_safe(ad_context_only,
  file.path(OUTPUT_ROOT, "04_pathway_harmonization",
            "R3_AD_context_only_or_candidate_only_evidence.csv"))

# =============================================================================
# 7. SUMMARIZE AD AND TRAUMA PATHWAY SUPPORT
# =============================================================================

ad_pathway_summary <- ad_pathway_evidence %>%
  filter(primary_convergence_eligible) %>%
  group_by(pathway_id, pathway_name) %>%
  summarise(
    n_AD_datasets_with_inferential_support =
      n_distinct(dataset[!is.na(q_value) & q_value < 0.05]),
    AD_supporting_datasets = paste(
      sort(unique(dataset[!is.na(q_value) & q_value < 0.05])),
      collapse = "; "
    ),
    n_AD_compartments = n_distinct(compartment),
    min_AD_q = if (all(is.na(q_value))) NA_real_ else min(q_value, na.rm = TRUE),
    n_AD_evidence_rows = n(),
    AD_has_human_inferential_support =
      any(grepl("^Human", compartment) & !is.na(q_value) & q_value < 0.05),
    .groups = "drop"
  )

trauma_pathway_summary <- r1_global_pathways %>%
  select(pathway_id, pathway_name, priority_rank, min_q_rank_enrichment,
         any_of(c("n_cohorts_rank_q05", "n_layers_rank_q05",
                  "n_layer_timepoints_rank_q05", "priority_tier"))) %>%
  left_join(r1_trauma_pathway_summary, by = "pathway_id",
            suffix = c("_global", "_layer")) %>%
  mutate(
    trauma_inferential_support = coalesce(
      trauma_inferential_support,
      !is.na(min_q_rank_enrichment) & min_q_rank_enrichment < 0.05
    )
  )

cross_disease_matrix <- r1_global_pathways %>%
  select(pathway_id, pathway_name, priority_rank, min_q_rank_enrichment) %>%
  left_join(
    trauma_pathway_summary %>%
      select(pathway_id, trauma_inferential_support,
             any_of(c("n_trauma_inferential_layer_timepoints",
                      "n_trauma_layer_timepoints_q05",
                      "n_trauma_layers_q05", "min_trauma_q_rank"))),
    by = "pathway_id"
  ) %>%
  left_join(ad_pathway_summary, by = c("pathway_id", "pathway_name")) %>%
  mutate(
    AD_inferential_support = coalesce(
      n_AD_datasets_with_inferential_support > 0, FALSE
    ),
    cross_disease_status = case_when(
      trauma_inferential_support & AD_inferential_support ~
        "Cross-disease pathway-level evidence; exact metabolite replication not established",
      trauma_inferential_support & !AD_inferential_support ~
        "Trauma-supported; no AD inferential pathway support in current frozen evidence",
      !trauma_inferential_support & AD_inferential_support ~
        "AD-supported; no trauma inferential pathway support in current frozen evidence",
      TRUE ~ "No cross-disease inferential pathway convergence detected"
    ),
    evidence_boundary = case_when(
      pathway_id == "P6_Lipid_metabolism" & AD_inferential_support ~
        "AD evidence spans peripheral lipid-class signals and brain LPE(22:6); not the same lipid replicated across compartments",
      pathway_id == "P1_NAD_core_metabolism" ~
        "NAD-related AD signals are candidate-only or absent under strict mass criteria; no validated shared NAD-pool abnormality",
      TRUE ~ "Broad pathway membership is not equivalent to biochemical pathway activation or flux"
    )
  ) %>%
  arrange(priority_rank)

write_csv_safe(trauma_pathway_summary,
  file.path(OUTPUT_ROOT, "05_cross_disease_comparison",
            "R3_Trauma_pathway_support_summary.csv"))
write_csv_safe(ad_pathway_summary,
  file.path(OUTPUT_ROOT, "05_cross_disease_comparison",
            "R3_AD_pathway_support_summary.csv"))
write_csv_safe(cross_disease_matrix,
  file.path(OUTPUT_ROOT, "05_cross_disease_comparison",
            "R3_CrossDisease_pathway_convergence_matrix.csv"))

# =============================================================================
# 8. CHEMICAL IDENTITY / CROSS-COHORT REPLICATION AUDIT
# =============================================================================

identity_audit <- tibble(
  comparison = c(
    "COMBAT vs PAMPer metabolomics",
    "Trauma metabolomics vs MSV000096802",
    "Trauma metabolomics vs PR002628",
    "Trauma metabolomics vs TgF344-AD",
    "AD peripheral vs AD brain"
  ),
  current_identity_basis = c(
    "Result 1 A-grade crosswalk decisions, where available",
    "Source labels and broad lipid/pathway categories only",
    "Source lipid annotations and broad lipid/pathway categories only",
    "MS1 mass-compatible candidates; no confirmed MS/MS identities",
    "Different lipid species/annotations; no same named molecule independently replicated"
  ),
  exact_identity_replication_established = c(
    NA, FALSE, FALSE, FALSE, FALSE
  ),
  allowed_interpretation = c(
    "Use only A-grade identity rows from the frozen R1 crosswalk; do not reassign grades",
    "Pathway/class-level comparison only; do not claim exact metabolite replication",
    "Pathway/class-level comparison only; do not claim exact metabolite replication",
    "Candidate-level chemical compatibility only; no confirmed chemical identity",
    "Compartment-specific lipid remodeling; not replication of the same lipid"
  ),
  stringsAsFactors = FALSE
)

write_csv_safe(identity_audit,
  file.path(OUTPUT_ROOT, "05_cross_disease_comparison",
            "R3_Chemical_identity_and_replication_audit.csv"))

# =============================================================================
# 9. FIGURES
# =============================================================================

theme_r3 <- theme_classic(base_size = 9, base_family = "Arial") +
  theme(
    plot.title = element_text(face = "bold", size = 10, colour = "#17364A"),
    plot.subtitle = element_text(size = 7.5, colour = "#566875"),
    axis.text = element_text(size = 7.2, colour = "#263746"),
    axis.title = element_text(size = 8, colour = "#263746"),
    axis.line = element_line(colour = "#263746", linewidth = 0.35),
    axis.ticks = element_line(colour = "#263746", linewidth = 0.3),
    panel.grid = element_blank(),
    legend.title = element_text(size = 7.5, face = "bold"),
    legend.text = element_text(size = 7),
    plot.margin = margin(7, 8, 7, 8)
  )

save_plot_all <- function(plot, stem, width = 11, height = 7) {
  ggplot2::ggsave(
    file.path(OUTPUT_ROOT, "06_figures", paste0(stem, ".pdf")),
    plot, width = width, height = height, device = "pdf"
  )
  if (SAVE_PNG) ggplot2::ggsave(
    file.path(OUTPUT_ROOT, "06_figures", paste0(stem, ".png")),
    plot, width = width, height = height, dpi = PNG_DPI, bg = "white"
  )
  if (SAVE_TIFF) ggplot2::ggsave(
    file.path(OUTPUT_ROOT, "06_figures", paste0(stem, "_600dpi.tiff")),
    plot, width = width, height = height, dpi = TIFF_DPI,
    compression = "lzw", bg = "white"
  )
}

# Figure 4A: pathway evidence matrix. Scores encode evidence class, not effect
# size and not a cross-disease significance statistic.
figure_matrix <- cross_disease_matrix %>%
  transmute(
    pathway_id, pathway_name, priority_rank,
    `Trauma (global pathway evidence)` =
      ifelse(trauma_inferential_support, "Inferential support", "No FDR-significant support"),
    `AD human datasets` =
      ifelse(AD_inferential_support, "Inferential support", "No inferential support"),
    `AD preclinical candidate context` =
      ifelse(pathway_id %in% c("P1_NAD_core_metabolism",
                               "P4_Tryptophan_kynurenine",
                               "P6_Lipid_metabolism"),
             "Candidate/context only", "No pathway-specific evidence")
  ) %>%
  pivot_longer(
    cols = -c(pathway_id, pathway_name, priority_rank),
    names_to = "evidence_source", values_to = "evidence_status"
  ) %>%
  mutate(
    pathway_name = factor(pathway_name,
      levels = rev(r1_global_pathways$pathway_name)),
    evidence_source = factor(evidence_source,
      levels = c("Trauma (global pathway evidence)",
                 "AD human datasets",
                 "AD preclinical candidate context")),
    evidence_status = factor(evidence_status,
      levels = c("No FDR-significant support",
                 "No inferential support",
                 "No pathway-specific evidence",
                 "Candidate/context only",
                 "Inferential support"))
  )

p4a <- ggplot(figure_matrix,
              aes(x = evidence_source, y = pathway_name,
                  fill = evidence_status)) +
  geom_tile(colour = "white", linewidth = 0.8, width = 0.96, height = 0.92) +
  scale_fill_manual(
    values = c(
      "No FDR-significant support" = "#F0F2F3",
      "No inferential support" = "#F0F2F3",
      "No pathway-specific evidence" = "#F0F2F3",
      "Candidate/context only" = "#E7DDBF",
      "Inferential support" = "#4E8294"
    ),
    drop = FALSE
  ) +
  labs(
    title = "Cross-disease pathway evidence landscape",
    subtitle = "Evidence classes are shown separately; candidate-only signals are not counted as inferential convergence",
    x = NULL, y = NULL, fill = "Evidence class"
  ) +
  theme_r3 +
  theme(axis.text.x = element_text(angle = 15, hjust = 0.5),
        axis.line = element_blank(),
        axis.ticks = element_blank())
save_plot_all(p4a, "Figure4A_CrossDisease_Pathway_Evidence_Matrix",
              width = 10.5, height = 6.5)

# Figure 4B: global trauma pathway rank and AD human dataset support.
p4b_dat <- cross_disease_matrix %>%
  mutate(
    pathway_name = factor(pathway_name,
      levels = rev(r1_global_pathways$pathway_name)),
    AD_dataset_count = coalesce(n_AD_datasets_with_inferential_support, 0L),
    trauma_q = min_q_rank_enrichment
  )

p4b <- ggplot(p4b_dat, aes(y = pathway_name)) +
  geom_segment(aes(x = 0, xend = 8 - priority_rank + 1,
                   yend = pathway_name),
               linewidth = 2.0, colour = "#D7E1E7") +
  geom_point(aes(x = 8 - priority_rank + 1),
             size = 3.0, colour = "#315F78") +
  geom_point(aes(x = 8 - priority_rank + 1,
                 size = AD_dataset_count),
             shape = 21, fill = "#C18A32", colour = "white",
             stroke = 0.5, alpha = 0.95) +
  scale_size_continuous(range = c(1.5, 5),
                        breaks = c(0, 1, 2),
                        limits = c(0, 2),
                        name = "AD datasets\nwith inferential support") +
  scale_x_continuous(breaks = 1:8,
                     labels = paste0("Rank ", 8:1),
                     limits = c(0.5, 8.5)) +
  labs(
    title = "Trauma pathway priority and AD evidence recurrence",
    subtitle = "Horizontal position reflects the frozen trauma global rank; marker size reflects the number of AD datasets with inferential support",
    x = "Trauma global pathway priority (higher rank = greater priority)", y = NULL
  ) +
  theme_r3 +
  theme(axis.line.y = element_blank(),
        axis.ticks.y = element_blank(),
        panel.grid.major.x = element_line(colour = "#E8EDF0",
                                          linewidth = 0.3))
save_plot_all(p4b, "Figure4B_Trauma_Priority_and_AD_Recurrence",
              width = 10.5, height = 6.5)

# Figure 4C: evidence hierarchy for NAD, included as a boundary panel rather
# than a claim of shared NAD-pool depletion.
nad_rows <- tibble(
  evidence_source = c(
    "Trauma global screen",
    "Trauma direct pool metabolites",
    "DATA614 exact-mass screen",
    "TgF344-AD HILIC",
    "TgF344-AD C18"
  ),
  evidence_level = c(
    "Global pathway rank 8/8",
    "No direct NAD+/NADH pool feature",
    "No 5/10-ppm match; one 18.73-ppm Level-4 candidate",
    "NAM-like candidates not significant",
    "One NAD+-compatible MS1 feature; no group test"
  ),
  tier = factor(c("Global rank", "No direct evidence",
                  "Low-confidence candidate", "Non-significant candidate",
                  "Candidate; no inference"),
                levels = c("Global rank", "No direct evidence",
                           "Low-confidence candidate",
                           "Non-significant candidate",
                           "Candidate; no inference"))
)

p4c <- ggplot(nad_rows,
              aes(x = tier, y = reorder(evidence_source, -as.numeric(tier)))) +
  geom_point(aes(colour = tier), size = 3.2) +
  geom_text(aes(label = evidence_level), hjust = 0,
            nudge_x = 0.12, size = 2.8, colour = "#263746") +
  scale_colour_manual(values = c(
    "Global rank" = "#315F78",
    "No direct evidence" = "#9AA7AE",
    "Low-confidence candidate" = "#C18A32",
    "Non-significant candidate" = "#C18A32",
    "Candidate; no inference" = "#C18A32"
  ), drop = FALSE) +
  coord_cartesian(xlim = c(0.7, 5.6), clip = "off") +
  labs(
    title = "NAD-related evidence remains candidate-level across diseases",
    subtitle = "No current dataset establishes an absolute NAD+ concentration, NADH/NAD+ ratio, or metabolic flux",
    x = NULL, y = NULL
  ) +
  theme_r3 +
  theme(legend.position = "none",
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        axis.line.x = element_blank(),
        plot.margin = margin(7, 100, 7, 8))
save_plot_all(p4c, "Figure4C_NAD_Evidence_Hierarchy_Boundaries",
              width = 11, height = 4.8)

# =============================================================================
# 10. EXPORT TABLES AND WORKBOOK
# =============================================================================

write_csv_safe(figure_matrix,
  file.path(OUTPUT_ROOT, "05_cross_disease_comparison",
            "R3_Figure4A_pathway_evidence_matrix_data.csv"))

wb <- openxlsx::createWorkbook()
add_wb_sheet <- function(name, dat) {
  if (is.null(dat)) dat <- data.frame(note = "Not available in frozen inputs")
  dat <- as.data.frame(dat)
  if (ncol(dat) == 0L) dat <- data.frame(note = "No rows")
  openxlsx::addWorksheet(wb, name)
  openxlsx::writeData(wb, name, dat)
  openxlsx::freezePane(wb, name, firstRow = TRUE)
  openxlsx::setColWidths(wb, name, cols = seq_len(ncol(dat)), widths = "auto")
}

add_wb_sheet("Input_manifest", input_paths)
add_wb_sheet("R1_global_pathways", r1_global_pathways)
add_wb_sheet("R1_layer_evidence", r1_layer_evidence)
add_wb_sheet("R1_trauma_summary", trauma_pathway_summary)
add_wb_sheet("R2_evidence_master", r2_master)
add_wb_sheet("AD_pathway_crosswalk", ad_pathway_evidence)
add_wb_sheet("AD_context_only", ad_context_only)
add_wb_sheet("AD_pathway_summary", ad_pathway_summary)
add_wb_sheet("CrossDisease_matrix", cross_disease_matrix)
add_wb_sheet("Identity_audit", identity_audit)
add_wb_sheet("R2_sheet_inventory", r2_sheet_inventory)

openxlsx::saveWorkbook(
  wb,
  file.path(OUTPUT_ROOT, "07_tables",
            "Result3_Stage3_1_CrossDisease_Evidence_Harmonization.xlsx"),
  overwrite = TRUE
)

# =============================================================================
# 11. REPORT, EXECUTION STATUS, AND REPRODUCIBILITY
# =============================================================================

nad_rank <- r1_global_pathways$priority_rank[
  r1_global_pathways$pathway_id == "P1_NAD_core_metabolism"
]
nad_rank_text <- if (length(nad_rank)) paste0(nad_rank[1], "/",
                                              nrow(r1_global_pathways)) else
  "not available"

n_ad_supported <- sum(
  cross_disease_matrix$AD_inferential_support %in% TRUE,
  na.rm = TRUE
)
n_trauma_supported <- sum(
  cross_disease_matrix$trauma_inferential_support %in% TRUE,
  na.rm = TRUE
)
n_shared <- sum(
  cross_disease_matrix$trauma_inferential_support %in% TRUE &
    cross_disease_matrix$AD_inferential_support %in% TRUE,
  na.rm = TRUE
)

report_lines <- c(
  "RESULT 3 | STAGE 3.1",
  "Cross-disease input audit and evidence harmonization",
  paste0("Completed: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  "",
  "INPUTS",
  paste0("R1 repaired workbook: ", R1_REPAIRED_WORKBOOK),
  paste0("R1 layer evidence source: ",
         ifelse(is.na(r1_layer_evidence_source), "not available",
                r1_layer_evidence_source)),
  paste0("R2 evidence master: ", R2_EVIDENCE_MASTER),
  paste0("R2 supplementary workbook: ", R2_SUPPLEMENTARY_WORKBOOK),
  "",
  "FROZEN RESULT 1 TRAUMA EVIDENCE",
  paste0("Global pathway families: ", nrow(r1_global_pathways)),
  paste0("NAD+ core pathway rank: ", nad_rank_text),
  paste0("Trauma pathways with inferential rank-enrichment support: ",
         n_trauma_supported),
  "COMBAT metabolomics/proteomics and PAMPer proteomics are inferential layers.",
  "PAMPer metabolomics remains descriptive-only and was not counted as inferential evidence.",
  "",
  "FROZEN RESULT 2 AD EVIDENCE",
  paste0("AD pathway families with human inferential support: ", n_ad_supported),
  "The current curated AD inferential pathway evidence is concentrated in broad lipid metabolism.",
  "MSV000096802 peripheral class-level signals and PR002628 brain LPE(22:6) are kept as separate compartments.",
  "They do not establish replication of the same named lipid across blood and brain.",
  "DATA614 modules are not interpreted as biochemical pathways.",
  "TgF344-AD HILIC candidate annotations and C18 FT10321 are not counted as inferential NAD pathway evidence.",
  "",
  "CROSS-DISEASE COMPARISON",
  paste0("Pathway families with inferential support on both disease sides: ", n_shared),
  "This is an evidence-overlap classification, not a pooled statistical test or meta-analysis.",
  "Directionality is not compared across platforms unless the same chemical identity is independently supported.",
  "",
  "NAD+ EVIDENCE BOUNDARY",
  "NAD+ was not presumed to be the leading pathway.",
  "No current dataset establishes absolute NAD+ concentration, NADH/NAD+ ratio, or metabolic flux.",
  "FT10321 is an MS1 mass-compatible candidate without group testing, MS/MS, or authentic-standard confirmation.",
  "",
  "EXCLUSIONS",
  "MSV000087933 aging/tracer data are excluded from Result 3 and reserved for Result 6.",
  "No raw matrices were pooled and no completed models were refitted.",
  "",
  "NEXT STEP",
  "Review the input manifest, pathway crosswalk, and the full exported Result 2 supplementary sheets.",
  "Then proceed to Stage 3.2: feature-level chemical identity crosswalk and direction-aware pathway concordance."
)

writeLines(report_lines,
  file.path(OUTPUT_ROOT, "08_report", "STAGE3_1_FINAL_REPORT.txt"))

status <- tibble(
  item = c(
    "Result 1 models refitted",
    "Result 2 models refitted",
    "Raw matrices pooled across diseases",
    "PAMPer metabolomics inferential tests generated",
    "Aging dataset included",
    "NAD+ assumed to be top-ranked",
    "R1 global pathways imported",
    "R2 AD evidence master imported",
    "Cross-disease inferential pathway overlaps"
  ),
  result = c(
    "NO", "NO", "NO", "NO", "NO", "NO",
    as.character(nrow(r1_global_pathways)),
    as.character(nrow(r2_master)),
    as.character(n_shared)
  )
)
write_csv_safe(status,
  file.path(OUTPUT_ROOT, "09_reproducibility", "STAGE3_1_EXECUTION_STATUS.csv"))

capture.output(sessionInfo(),
  file = file.path(OUTPUT_ROOT, "09_reproducibility", "R_sessionInfo.txt"))

script_path <- tryCatch(
  normalizePath(sys.frame(1)$ofile, winslash = "/", mustWork = FALSE),
  error = function(e) NA_character_
)
if (!is.na(script_path) && file.exists(script_path)) {
  writeLines(
    paste0("Script: ", script_path, "\nSHA256: ", sha256_file(script_path)),
    file.path(OUTPUT_ROOT, "09_reproducibility", "script_SHA256.txt")
  )
}

log_msg("STAGE 3.1 COMPLETED")
log_msg("Trauma pathways with inferential support: ", n_trauma_supported)
log_msg("AD pathways with human inferential support: ", n_ad_supported)
log_msg("Cross-disease inferential pathway overlaps: ", n_shared)
log_msg("Output directory: ", OUTPUT_ROOT)

cat(
  "\nRESULT 3 STAGE 3.1 COMPLETED\n",
  "Output directory: ", OUTPUT_ROOT, "\n",
  "First inspect:\n",
  "1) 07_tables/Result3_Stage3_1_CrossDisease_Evidence_Harmonization.xlsx\n",
  "2) 05_cross_disease_comparison/R3_CrossDisease_pathway_convergence_matrix.csv\n",
  "3) 08_report/STAGE3_1_FINAL_REPORT.txt\n",
  "4) 09_reproducibility/STAGE3_1_EXECUTION_STATUS.csv\n",
  sep = ""
)

###############################################################################
# END OF SCRIPT
###############################################################################
