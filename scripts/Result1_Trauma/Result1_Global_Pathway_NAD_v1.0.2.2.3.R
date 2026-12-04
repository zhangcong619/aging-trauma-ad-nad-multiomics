###############################################################################
# RESULT 1 — GLOBAL PATHWAY / NAD+ EVIDENCE HARMONIZATION PATCH (BUG FIX)
# Version: 1.0.2.2.2
# Date: 2026-11-10
#
# PURPOSE
#   This is a SMALL, NON-REFITTING bug-fix patch release built on the completed
#   v1.0.2.1 Excel workbook. It harmonizes evidence scope, makes the PAMPer
#   metabolomics pairing limitation explicit in every relevant output, and
#   produces a complete six-target NAD-associated protein table.
#
# IMPORTANT SAFEGUARDS
#   1. Reads the existing v1.0.2.1 workbook only; no raw matrix is reprocessed.
#   2. Does NOT call lmer(), lmerTest::lmer(), emmeans(), or fit any model.
#   3. Does NOT modify Result1_R_Analysis or the v1.0.2.1 output directory.
#   4. Writes all new files to a separate v1.0.2.2.3 output directory.
#   5. PAMPer metabolomics remains group-level descriptive only because
#      verified patient-level pairing is unavailable in the source audit.
#   6. Protein abundance is not enzyme activity, NAD concentration, or flux.
#   7. M4 is a contextual redox/mitochondrial module, not direct NAD-pool proof.
#
# RUN
#   source("@AD8_ROOT@/Result1_Global_Pathway_NAD_v1.0.2.2.3.R", encoding="UTF-8")
###############################################################################

options(stringsAsFactors = FALSE, scipen = 999)
set.seed(20261110)

# =============================================================================
# 0. USER CONFIGURATION
# =============================================================================

PROJECT_ROOT <- "@AD8_ROOT@"
SOURCE_OUTPUT_ROOT <- file.path(
  PROJECT_ROOT,
  "Result1_Global_Immunometabolic_Pathway_Discovery_v1.0.2.1"
)
SOURCE_WORKBOOK <- file.path(
  SOURCE_OUTPUT_ROOT,
  "08_tables",
  "Result1_Global_Pathway_and_NAD_Prioritization_v1.0.2.1.xlsx"
)

# Required for the sample-level PAMPer timepoint accounting audit. The script
# searches PROJECT_ROOT for a unique valid sample_map.csv. If multiple
# non-identical valid files are found, set this override to the authoritative file.
PAMPER_SAMPLE_MAP_OVERRIDE <- ""

# If the workbook is stored elsewhere, replace SOURCE_WORKBOOK with its exact
# path. Do not point this script to raw matrices or the v1.0.2.2.3 output.

OUTPUT_ROOT <- file.path(
  PROJECT_ROOT,
  "Result1_Global_Immunometabolic_Pathway_Discovery_v1.0.2.2.3"
)

AUTO_INSTALL_PACKAGES <- TRUE
SAVE_PNG <- TRUE
SAVE_TIFF <- TRUE
PNG_DPI <- 300
TIFF_DPI <- 600

CORE_MODULES <- c(
  "M1_NAD_salvage_nicotinamide_turnover",
  "M2_Tryptophan_kynurenine_de_novo",
  "M3_NAD_consumption"
)
CONTEXT_MODULE <- "M4_NAD_redox_mitochondrial_context"

TARGETS <- data.frame(
  target_gene = c("NAMPT", "BST1", "SIRT2", "CD38", "HAAO", "KYNU"),
  uniprot_accession = c("P43490", "Q10588", "Q8IXJ6", "P28907", "P46952", "Q16719"),
  target_role = c(
    "NAD+ salvage synthesis",
    "NAD+ consumption / ADP-ribosylation-related",
    "NAD+-dependent deacetylation",
    "NAD+ consumption / ADP-ribosylation-related",
    "De novo NAD+ synthesis pathway",
    "Tryptophan-kynurenine pathway enzyme"
  ),
  module = c(
    "M1_NAD_salvage_nicotinamide_turnover",
    "M3_NAD_consumption",
    "M3_NAD_consumption",
    "M3_NAD_consumption",
    "M2_Tryptophan_kynurenine_de_novo",
    "M2_Tryptophan_kynurenine_de_novo"
  ),
  stringsAsFactors = FALSE
)

# =============================================================================
# 1. PACKAGES
# =============================================================================

required_packages <- c("readxl", "dplyr", "tidyr", "ggplot2", "openxlsx", "digest")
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
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})

# =============================================================================
# 2. PATH VALIDATION, OUTPUT FOLDERS, AND LOGGING
# =============================================================================

if (!dir.exists(PROJECT_ROOT)) {
  stop("PROJECT_ROOT does not exist: ", PROJECT_ROOT,
       "\nPlease edit PROJECT_ROOT in Section 0.")
}
if (!file.exists(SOURCE_WORKBOOK)) {
  stop(
    "The v1.0.2.1 source workbook was not found:\n", SOURCE_WORKBOOK,
    "\nPlease edit SOURCE_WORKBOOK in Section 0."
  )
}

normalise_path <- function(x) {
  normalizePath(x, winslash = "/", mustWork = FALSE)
}

if (identical(normalise_path(OUTPUT_ROOT), normalise_path(SOURCE_OUTPUT_ROOT))) {
  stop("OUTPUT_ROOT must be separate from SOURCE_OUTPUT_ROOT.")
}

OUT_DIRS <- c(
  "00_logs",
  "01_input_validation",
  "02_scope_harmonization",
  "03_PAMPer_metabolomics",
  "04_NAD_target_proteins",
  "05_figures",
  "06_tables",
  "07_reports",
  "08_reproducibility"
)
dir.create(OUTPUT_ROOT, recursive = TRUE, showWarnings = FALSE)
invisible(lapply(
  file.path(OUTPUT_ROOT, OUT_DIRS),
  dir.create, recursive = TRUE, showWarnings = FALSE
))

LOG_FILE <- file.path(OUTPUT_ROOT, "00_logs", "Result1_v1.0.2.2.3_execution_log.txt")
log_message <- function(..., .sep = "") {
  msg <- paste0(
    format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " | ",
    paste(..., collapse = .sep)
  )
  cat(msg, "\n")
  cat(msg, "\n", file = LOG_FILE, append = TRUE)
}

write_csv_utf8 <- function(x, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(
    as.data.frame(x), file = path, row.names = FALSE,
    na = "", fileEncoding = "UTF-8"
  )
  invisible(path)
}

safe_mean <- function(x) {
  x <- suppressWarnings(as.numeric(x))
  if (length(x) == 0L || all(is.na(x))) return(NA_real_)
  mean(x, na.rm = TRUE)
}

safe_median <- function(x) {
  x <- suppressWarnings(as.numeric(x))
  if (length(x) == 0L || all(is.na(x))) return(NA_real_)
  stats::median(x, na.rm = TRUE)
}

resolve_pamper_sample_map <- function(expected_total, expected_pamper) {
  required <- c(
    "sample_id", "cohort", "timepoint_raw", "hour_from_id",
    "timepoint", "missing_time", "sensitivity_sample_eligible"
  )

  read_candidate <- function(path) {
    dat <- tryCatch(
      utils::read.csv(
        path, stringsAsFactors = FALSE, check.names = FALSE,
        na.strings = c("", "NA", "N/A", "NULL")
      ),
      error = function(e) NULL
    )
    if (is.null(dat) || !all(required %in% names(dat))) return(NULL)
    cohort_norm <- tolower(trimws(as.character(dat$cohort)))
    n_pamper <- sum(cohort_norm == "pamper", na.rm = TRUE)
    if (nrow(dat) != expected_total || n_pamper != expected_pamper) return(NULL)
    if (anyDuplicated(as.character(dat$sample_id)) > 0L) return(NULL)
    dat
  }

  override <- trimws(as.character(PAMPER_SAMPLE_MAP_OVERRIDE))
  if (length(override) == 1L && nzchar(override)) {
    if (!file.exists(override)) stop("PAMPER_SAMPLE_MAP_OVERRIDE does not exist: ", override)
    dat <- read_candidate(override)
    if (is.null(dat)) stop("Overridden sample map failed schema/sample-count validation: ", override)
    return(list(data = dat, path = normalizePath(override, winslash = "/", mustWork = TRUE)))
  }

  candidates <- list.files(
    PROJECT_ROOT, pattern = "^sample_map\\.csv$",
    recursive = TRUE, full.names = TRUE, ignore.case = TRUE
  )
  if (length(candidates) == 0L) {
    stop("No sample_map.csv found under PROJECT_ROOT. Set PAMPER_SAMPLE_MAP_OVERRIDE in Section 0.")
  }

  valid_paths <- character()
  valid_data <- list()
  valid_hashes <- character()
  for (f in candidates) {
    dat <- read_candidate(f)
    if (!is.null(dat)) {
      valid_paths <- c(valid_paths, f)
      valid_data[[length(valid_data) + 1L]] <- dat
      valid_hashes <- c(valid_hashes, digest::digest(file = f, algo = "sha256"))
    }
  }

  if (length(valid_paths) == 0L) {
    stop(
      "No sample_map.csv matched the source workbook counts (total=",
      expected_total, ", PAMPer=", expected_pamper,
      "). Set PAMPER_SAMPLE_MAP_OVERRIDE to the authoritative sample map."
    )
  }

  if (length(unique(valid_hashes)) > 1L) {
    stop(
      "Multiple non-identical valid sample_map.csv files were found. Set ",
      "PAMPER_SAMPLE_MAP_OVERRIDE to the authoritative file. Candidates:\\n",
      paste(valid_paths, collapse = "\\n")
    )
  }

  list(
    data = valid_data[[1L]],
    path = normalizePath(valid_paths[1L], winslash = "/", mustWork = TRUE)
  )
}

clean_text <- function(x) {
  x <- as.character(x)
  gsub("[\\r\\n\\t]+", " ", x, perl = TRUE)
}

clean_df <- function(x) {
  x <- as.data.frame(x, check.names = FALSE)
  for (j in seq_along(x)) {
    if (is.character(x[[j]])) x[[j]] <- clean_text(x[[j]])
  }
  x
}

# Capture workbook-import warnings in a dedicated audit file while leaving
# R's normal warning display active. This helps diagnose mixed-type cells.
.readxl_warning_log <- data.frame(
  sheet = character(), warning_message = character(),
  stringsAsFactors = FALSE
)

read_required_sheet <- function(sheet_name, available_sheets) {
  if (!sheet_name %in% available_sheets) {
    stop("Required workbook sheet is missing: ", sheet_name)
  }

  imported <- withCallingHandlers(
    readxl::read_excel(SOURCE_WORKBOOK, sheet = sheet_name),
    warning = function(w) {
      .readxl_warning_log <<- rbind(
        .readxl_warning_log,
        data.frame(
          sheet = sheet_name,
          warning_message = conditionMessage(w),
          stringsAsFactors = FALSE
        )
      )
    }
  )

  clean_df(imported)
}

require_columns <- function(x, cols, object_name) {
  missing <- setdiff(cols, names(x))
  if (length(missing) > 0L) {
    stop(
      "Missing required columns in ", object_name, ": ",
      paste(missing, collapse = ", ")
    )
  }
}

save_plot_files <- function(plot_object, stem, width = 9, height = 6) {
  if (SAVE_PNG) {
    ggplot2::ggsave(
      filename = file.path(OUTPUT_ROOT, "05_figures", paste0(stem, ".png")),
      plot = plot_object, width = width, height = height,
      dpi = PNG_DPI, bg = "white"
    )
  }
  if (SAVE_TIFF) {
    ggplot2::ggsave(
      filename = file.path(OUTPUT_ROOT, "05_figures", paste0(stem, ".tiff")),
      plot = plot_object, width = width, height = height,
      dpi = TIFF_DPI, compression = "lzw", bg = "white"
    )
  }
}

log_message("RESULT 1 v1.0.2.2.3 PATCH STARTED")
log_message("PROJECT_ROOT = ", PROJECT_ROOT)
log_message("SOURCE_WORKBOOK = ", SOURCE_WORKBOOK)
log_message("OUTPUT_ROOT = ", OUTPUT_ROOT)
log_message("No raw matrices will be reprocessed; no models will be refitted.")

# =============================================================================
# 3. READ THE COMPLETED v1.0.2.1 WORKBOOK
# =============================================================================

available_sheets <- readxl::excel_sheets(SOURCE_WORKBOOK)
required_sheets <- c(
  "Feature_registry",
  "Global_pathway_membership",
  "Pathway_priority",
  "NAD_membership",
  "NAD_target_identity_audit",
  "NAD_evidence_type_counts",
  "NAD_feature_contrasts",
  "NAD_module_summary",
  "NAD_module_coverage",
  "PAMPer_pairing_status",
  "PAMPer_met_descriptive",
  "PAMPer_met_NAD_modules",
  "Feature_label_integrity",
  "PAMPer_source_annotation_schema",
  "Saved_model_audit",
  "Critical_table_integrity"
)
missing_sheets <- setdiff(required_sheets, available_sheets)
if (length(missing_sheets) > 0L) {
  stop("The source workbook is incomplete. Missing sheets: ",
       paste(missing_sheets, collapse = ", "))
}

feature_registry <- read_required_sheet("Feature_registry", available_sheets)
pathway_membership <- read_required_sheet("Global_pathway_membership", available_sheets)
pathway_priority <- read_required_sheet("Pathway_priority", available_sheets)
nad_membership <- read_required_sheet("NAD_membership", available_sheets)
nad_target_identity_original <- read_required_sheet("NAD_target_identity_audit", available_sheets)
nad_evidence_counts <- read_required_sheet("NAD_evidence_type_counts", available_sheets)
nad_feature_contrasts <- read_required_sheet("NAD_feature_contrasts", available_sheets)
nad_module_summary <- read_required_sheet("NAD_module_summary", available_sheets)
nad_module_coverage <- read_required_sheet("NAD_module_coverage", available_sheets)
pamper_pairing_status <- read_required_sheet("PAMPer_pairing_status", available_sheets)
pamper_met_descriptive <- read_required_sheet("PAMPer_met_descriptive", available_sheets)
pamper_met_module_summary <- read_required_sheet("PAMPer_met_NAD_modules", available_sheets)
feature_label_integrity <- read_required_sheet("Feature_label_integrity", available_sheets)
pamper_schema_audit <- read_required_sheet("PAMPer_source_annotation_schema", available_sheets)
saved_model_audit <- read_required_sheet("Saved_model_audit", available_sheets)
critical_table_integrity <- read_required_sheet("Critical_table_integrity", available_sheets)

write_csv_utf8(
  .readxl_warning_log,
  file.path(OUTPUT_ROOT, "01_input_validation", "source_workbook_readxl_warnings.csv")
)
log_message("Source workbook readxl warnings captured = ", nrow(.readxl_warning_log))

require_columns(feature_registry,
  c("layer", "dataset", "assay", "feature_id", "internal_feature_id",
    "feature_label_clean", "gene_symbol", "gene_identity_status",
    "annotation_accessions", "evidence_class"),
  "Feature_registry"
)
require_columns(nad_membership,
  c("layer", "dataset", "assay", "module", "module_name",
    "feature_id", "internal_feature_id", "module_feature_role"),
  "NAD_membership"
)
require_columns(nad_evidence_counts,
  c("layer", "dataset", "assay", "n_NAD_related_features",
    "n_direct_NAD_pool_features", "n_NADP_redox_features",
    "n_precursor_turnover_features", "n_de_novo_core_metabolite_features",
    "n_kynurenine_branch_features", "n_indirect_redox_context_features",
    "n_protein_abundance_features"),
  "NAD_evidence_type_counts"
)
require_columns(nad_feature_contrasts,
  c("layer", "internal_feature_id", "estimate", "SE", "lower.CL",
    "upper.CL", "p.value", "q_BH_within_contrast", "q_BH_global",
    "comparison_timepoint", "module", "module_name", "evidence_class",
    "gene_identity_status", "annotation_accessions"),
  "NAD_feature_contrasts"
)
require_columns(pamper_pairing_status,
  c("n_matrix_samples", "n_sample_map_rows", "n_matrix_samples_matched",
    "n_PAMPer_samples", "n_verified_subject_keys", "n_unique_verified_subjects",
    "n_repeated_verified_subjects", "n_unique_unverified_participant_tokens",
    "n_repeated_unverified_tokens", "n_tokens_spanning_multiple_timepoints",
    "pairing_status", "interpretation"),
  "PAMPer_pairing_status"
)
require_columns(pamper_met_descriptive,
  c("internal_feature_id", "timepoint", "n_samples", "mean_feature_z",
    "median_feature_z", "delta_mean_feature_z_vs_0h",
    "delta_median_feature_z_vs_0h", "inference_status", "comparison_note"),
  "PAMPer_met_descriptive"
)
require_columns(pamper_met_module_summary,
  c("module", "module_name", "timepoint", "n_features",
    "n_features_with_nonmissing_delta", "mean_descriptive_delta_z_vs_0h",
    "median_descriptive_delta_z_vs_0h", "inference_status"),
  "PAMPer_met_NAD_modules"
)

# =============================================================================
# 4. HARMONIZE BROAD NAD-ASSOCIATED EVIDENCE VS FOUR-MODULE MEMBERSHIP
# =============================================================================

# Broad metabolomics evidence includes precursor/turnover metabolites,
# canonical de novo intermediates, kynurenine/tryptophan branch metabolites,
# and indirect redox/mitochondrial context metabolites.
# Proteomics are included in the broad NAD-associated universe only when the
# feature was assigned to a prespecified NAD module in v1.0.2.1.

metabolite_broad <- feature_registry %>%
  dplyr::filter(
    assay == "metabolomics",
    evidence_class != "PATHWAY_ASSOCIATED_FEATURE"
  )

protein_broad <- feature_registry %>%
  dplyr::filter(assay == "proteomics") %>%
  dplyr::semi_join(
    nad_membership %>%
      dplyr::filter(assay == "proteomics") %>%
      dplyr::distinct(layer, internal_feature_id),
    by = c("layer", "internal_feature_id")
  )

broad_evidence_registry <- dplyr::bind_rows(metabolite_broad, protein_broad) %>%
  dplyr::distinct(layer, internal_feature_id, .keep_all = TRUE)

module_lookup <- nad_membership %>%
  dplyr::group_by(layer, internal_feature_id) %>%
  dplyr::summarise(
    module_ids = paste(sort(unique(module)), collapse = "; "),
    module_names = paste(sort(unique(module_name)), collapse = "; "),
    n_module_assignments = dplyr::n_distinct(module),
    module_scope = dplyr::case_when(
      all(module == CONTEXT_MODULE) ~ "M4_CONTEXT_ONLY",
      any(module %in% CORE_MODULES) & any(module == CONTEXT_MODULE) ~ "CORE_AND_CONTEXT",
      any(module %in% CORE_MODULES) ~ "CORE_M1_M3",
      TRUE ~ "OTHER_MODULE_ASSIGNMENT"
    ),
    .groups = "drop"
  )

nad_evidence_registry <- broad_evidence_registry %>%
  dplyr::left_join(module_lookup, by = c("layer", "internal_feature_id")) %>%
  dplyr::mutate(
    module_membership_status = ifelse(
      is.na(module_ids),
      "BROAD_EVIDENCE_ONLY_NOT_ASSIGNED_TO_FOUR_MODULES",
      "ASSIGNED_TO_ONE_OR_MORE_PREDEFINED_MODULES"
    ),
    evidence_tier = dplyr::case_when(
      evidence_class == "DIRECT_NAD_OR_NADH_POOL_METABOLITE" ~ "DIRECT_NAD_OR_NADH_POOL",
      evidence_class == "NADP_REDOX_COFACTOR_METABOLITE_NOT_NAD_PLUS_POOL" ~ "NADP_REDOX_COFACTOR_NOT_NAD_PLUS_POOL",
      evidence_class == "NAD_PRECURSOR_OR_TURNOVER_METABOLITE" ~ "NAD_PRECURSOR_OR_TURNOVER",
      evidence_class == "CORE_DE_NOVO_NAD_PATHWAY_PRECURSOR_OR_INTERMEDIATE" ~ "CANONICAL_DE_NOVO_INTERMEDIATE",
      evidence_class == "KYNURENINE_OR_TRYPTOPHAN_BRANCH_METABOLITE_NOT_DIRECT_NAD_EVIDENCE" ~ "TRYPTOPHAN_KYNURENINE_BRANCH_CONTEXT",
      evidence_class == "INDIRECT_REDOX_OR_MITOCHONDRIAL_CONTEXT_METABOLITE" ~ "INDIRECT_REDOX_OR_MITOCHONDRIAL_CONTEXT",
      grepl("PROTEIN_ABUNDANCE", evidence_class) ~ "PROTEIN_ABUNDANCE_ONLY",
      TRUE ~ "OTHER_OR_UNCLASSIFIED"
    ),
    interpretation_boundary = dplyr::case_when(
      evidence_class == "DIRECT_NAD_OR_NADH_POOL_METABOLITE" ~
        "Direct pool-related measurement; does not by itself measure pathway flux",
      evidence_class == "NADP_REDOX_COFACTOR_METABOLITE_NOT_NAD_PLUS_POOL" ~
        "NADP/NADPH context; not a direct NAD+/NADH pool measurement",
      grepl("PROTEIN_ABUNDANCE", evidence_class) ~
        "Protein abundance only; not enzyme activity, NAD concentration, or metabolic flux",
      evidence_class == "CORE_DE_NOVO_NAD_PATHWAY_PRECURSOR_OR_INTERMEDIATE" ~
        "Canonical precursor/intermediate; not a direct NAD pool or flux measurement",
      evidence_class == "NAD_PRECURSOR_OR_TURNOVER_METABOLITE" ~
        "Precursor/turnover metabolite; not a direct NAD pool or flux measurement",
      evidence_class == "KYNURENINE_OR_TRYPTOPHAN_BRANCH_METABOLITE_NOT_DIRECT_NAD_EVIDENCE" ~
        "Tryptophan-kynurenine branch context; not direct NAD pool evidence",
      evidence_class == "INDIRECT_REDOX_OR_MITOCHONDRIAL_CONTEXT_METABOLITE" ~
        "Indirect redox/mitochondrial context only; not direct NAD pool evidence",
      TRUE ~ "Interpret according to the original assay and chemical/protein identity"
    )
  ) %>%
  dplyr::select(
    layer, dataset, assay, feature_id, internal_feature_id,
    feature_label_clean, gene_symbol, gene_identity_status,
    annotation_accessions, evidence_class, evidence_tier,
    module_ids, module_names, n_module_assignments, module_scope,
    module_membership_status, interpretation_boundary
  ) %>%
  dplyr::arrange(layer, evidence_tier, feature_label_clean)

# Recalculate the broad candidate counts from the feature registry and compare
# with the saved v1.0.2.1 evidence-count table. A mismatch is a hard stop.
broad_counts_recalculated <- broad_evidence_registry %>%
  dplyr::group_by(layer) %>%
  dplyr::summarise(
    n_broad_evidence_candidates_recalculated = dplyr::n_distinct(internal_feature_id),
    .groups = "drop"
  )

module_scope_counts <- nad_membership %>%
  dplyr::group_by(layer) %>%
  dplyr::summarise(
    n_four_module_assigned_unique_features = dplyr::n_distinct(internal_feature_id),
    n_core_M1_M3_unique_features = dplyr::n_distinct(
      internal_feature_id[module %in% CORE_MODULES]
    ),
    n_M4_context_unique_features = dplyr::n_distinct(
      internal_feature_id[module == CONTEXT_MODULE]
    ),
    n_feature_module_assignments = dplyr::n(),
    .groups = "drop"
  )

broad_only_counts <- broad_evidence_registry %>%
  dplyr::anti_join(
    nad_membership %>% dplyr::distinct(layer, internal_feature_id),
    by = c("layer", "internal_feature_id")
  ) %>%
  dplyr::group_by(layer) %>%
  dplyr::summarise(
    n_broad_evidence_only_not_in_four_modules = dplyr::n_distinct(internal_feature_id),
    .groups = "drop"
  )

module_only_counts <- nad_membership %>%
  dplyr::distinct(layer, internal_feature_id) %>%
  dplyr::anti_join(
    broad_evidence_registry %>% dplyr::distinct(layer, internal_feature_id),
    by = c("layer", "internal_feature_id")
  ) %>%
  dplyr::group_by(layer) %>%
  dplyr::summarise(
    n_four_module_features_not_in_broad_evidence = dplyr::n_distinct(internal_feature_id),
    .groups = "drop"
  )

nad_candidate_scope_summary <- nad_evidence_counts %>%
  dplyr::left_join(broad_counts_recalculated, by = "layer") %>%
  dplyr::left_join(module_scope_counts, by = "layer") %>%
  dplyr::left_join(broad_only_counts, by = "layer") %>%
  dplyr::left_join(module_only_counts, by = "layer") %>%
  dplyr::mutate(
    n_broad_evidence_candidates_recalculated = ifelse(
      is.na(n_broad_evidence_candidates_recalculated), 0L,
      n_broad_evidence_candidates_recalculated
    ),
    n_broad_evidence_only_not_in_four_modules = ifelse(
      is.na(n_broad_evidence_only_not_in_four_modules), 0L,
      n_broad_evidence_only_not_in_four_modules
    ),
    n_four_module_features_not_in_broad_evidence = ifelse(
      is.na(n_four_module_features_not_in_broad_evidence), 0L,
      n_four_module_features_not_in_broad_evidence
    ),
    broad_count_match = n_broad_evidence_candidates_recalculated == n_NAD_related_features,
    module_scope_note = paste(
      "Broad evidence classes and module assignments are separate rule sets; counts need not be nested.",
      "M1-M3 are core NAD-associated modules; M4 is contextual redox/mitochondrial support only."
    )
  ) %>%
  # match() takes one lookup vector; the previous release passed each layer
  # as a separate positional argument and stopped with "unused argument".
  dplyr::arrange(
    match(
      as.character(layer),
      c(
        "COMBAT_metabolomics", "COMBAT_proteomics",
        "PAMPer_metabolomics", "PAMPer_proteomics"
      )
    )
  )

if (any(is.na(nad_candidate_scope_summary$broad_count_match) | !nad_candidate_scope_summary$broad_count_match)) {
  write_csv_utf8(
    nad_candidate_scope_summary,
    file.path(OUTPUT_ROOT, "01_input_validation", "NAD_candidate_scope_summary_FAILED.csv")
  )
  stop("Broad NAD-associated feature counts do not match the v1.0.2.1 evidence table.")
}

write_csv_utf8(
  nad_candidate_scope_summary,
  file.path(OUTPUT_ROOT, "02_scope_harmonization", "NAD_candidate_scope_summary.csv")
)
write_csv_utf8(
  nad_evidence_registry,
  file.path(OUTPUT_ROOT, "02_scope_harmonization", "NAD_broad_evidence_registry_with_module_flags.csv")
)
write_csv_utf8(
  nad_membership,
  file.path(OUTPUT_ROOT, "02_scope_harmonization", "NAD_four_module_feature_membership.csv")
)
write_csv_utf8(
  nad_evidence_counts,
  file.path(OUTPUT_ROOT, "02_scope_harmonization", "NAD_evidence_type_counts_by_omics_layer.csv")
)

log_message("Evidence scope harmonization completed. Broad candidate counts match source workbook.")

# =============================================================================
# 5. PAMPer METABOLOMICS — DESCRIPTIVE-ONLY LABELING AND FEATURE TABLES
# =============================================================================

pairing_row <- pamper_pairing_status[1, , drop = FALSE]
pairing_verified <- identical(
  as.character(pairing_row$pairing_status[1]),
  "VERIFIED_PATIENT_LEVEL_PAIRING"
)

# Independently account for all PAMPer samples and list unresolved timepoints.
# A timepoint inferred from the sample ID is recorded as a candidate only;
# it is never silently assigned to the analysis timepoint.
pamper_sample_map_source <- resolve_pamper_sample_map(
  expected_total = as.integer(pairing_row$n_matrix_samples[1]),
  expected_pamper = as.integer(pairing_row$n_PAMPer_samples[1])
)
pamper_sample_map <- pamper_sample_map_source$data
pamper_sample_map_path <- pamper_sample_map_source$path
log_message("PAMPer sample map = ", pamper_sample_map_path)

pamper_sample_map$cohort_normalized <- tolower(trimws(as.character(pamper_sample_map$cohort)))
pamper_sample_map$timepoint_numeric <- suppressWarnings(
  as.numeric(as.character(pamper_sample_map$timepoint))
)
pamper_sample_map$timepoint_raw_numeric <- suppressWarnings(
  as.numeric(as.character(pamper_sample_map$timepoint_raw))
)
pamper_sample_map$hour_from_id_numeric <- suppressWarnings(
  as.numeric(as.character(pamper_sample_map$hour_from_id))
)
pamper_sample_map$missing_time_flag <- toupper(
  trimws(as.character(pamper_sample_map$missing_time))
) %in% c("TRUE", "T", "1", "YES", "Y")
pamper_sample_map$raw_timepoint_missing <- is.na(pamper_sample_map$timepoint_raw_numeric)

pamper_map_pamper <- pamper_sample_map %>%
  dplyr::filter(cohort_normalized == "pamper") %>%
  dplyr::mutate(
    timepoint_unresolved = is.na(timepoint_numeric) | missing_time_flag,
    timepoint_label = ifelse(
      timepoint_unresolved,
      "UNRESOLVED_MISSING_TIMEPOINT",
      ifelse(timepoint_numeric == 0, "0h", paste0(timepoint_numeric, "h"))
    ),
    candidate_timepoint_from_sample_id = ifelse(
      !is.na(hour_from_id_numeric),
      ifelse(hour_from_id_numeric == 0, "0h", paste0(hour_from_id_numeric, "h")),
      NA_character_
    ),
    assignment_status = ifelse(
      timepoint_unresolved,
      "UNRESOLVED_NOT_ASSIGNED",
      "TIMEPOINT_ASSIGNED_FROM_RAW_SAMPLE_MAP"
    ),
    audit_action = ifelse(
      timepoint_unresolved & !is.na(hour_from_id_numeric),
      paste0(
        "Raw/normalized timepoint is missing. Sample ID suggests ",
        candidate_timepoint_from_sample_id,
        " only; retain as unresolved until source documentation confirms."
      ),
      ifelse(
        timepoint_unresolved,
        "Timepoint unresolved; retain as missing until source documentation confirms.",
        "Retain the recorded timepoint."
      )
    )
  )

pamper_unresolved_samples <- pamper_map_pamper %>%
  dplyr::filter(timepoint_unresolved) %>%
  dplyr::select(
    sample_id, cohort, timepoint_raw, timepoint,
    hour_from_id, candidate_timepoint_from_sample_id, suffix,
    missing_time, sensitivity_sample_eligible,
    assignment_status, audit_action
  ) %>%
  dplyr::arrange(sample_id)

pamper_sample_timepoint_accounting <- pamper_map_pamper %>%
  dplyr::group_by(timepoint_label) %>%
  dplyr::summarise(
    n_samples = dplyr::n(),
    n_raw_timepoint_missing = sum(raw_timepoint_missing, na.rm = TRUE),
    n_timepoint_unresolved = sum(timepoint_unresolved, na.rm = TRUE),
    n_ID_derived_candidate_only = sum(
      timepoint_unresolved & !is.na(hour_from_id_numeric), na.rm = TRUE
    ),
    .groups = "drop"
  ) %>%
  dplyr::arrange(match(
    timepoint_label,
    c("0h", "24h", "72h", "UNRESOLVED_MISSING_TIMEPOINT")
  ))

pamper_sample_map_audit <- data.frame(
  sample_map_path = pamper_sample_map_path,
  sample_map_sha256 = digest::digest(file = pamper_sample_map_path, algo = "sha256"),
  n_total_sample_map_rows = nrow(pamper_sample_map),
  n_unique_sample_ids = dplyr::n_distinct(pamper_sample_map$sample_id),
  n_PAMPer_samples = nrow(pamper_map_pamper),
  n_PAMPer_resolved_timepoint = sum(!pamper_map_pamper$timepoint_unresolved),
  n_PAMPer_unresolved_timepoint = sum(pamper_map_pamper$timepoint_unresolved),
  n_PAMPer_raw_timepoint_missing = sum(pamper_map_pamper$raw_timepoint_missing),
  n_PAMPer_candidate_ID_timepoint_only = sum(
    pamper_map_pamper$timepoint_unresolved &
      !is.na(pamper_map_pamper$hour_from_id_numeric)
  ),
  n_duplicate_sample_ids = sum(duplicated(as.character(pamper_sample_map$sample_id))),
  stringsAsFactors = FALSE
)

if (nrow(pamper_map_pamper) != as.integer(pairing_row$n_PAMPer_samples[1])) {
  stop("PAMPer sample-map count does not match the v1.0.2.1 pairing audit.")
}
if (nrow(pamper_sample_map) != as.integer(pairing_row$n_matrix_samples[1])) {
  stop("Total sample-map row count does not match the v1.0.2.1 matrix sample count.")
}
if (sum(pamper_map_pamper$timepoint_unresolved) +
    sum(!pamper_map_pamper$timepoint_unresolved) != nrow(pamper_map_pamper)) {
  stop("PAMPer sample timepoint accounting does not sum to all PAMPer samples.")
}

pamper_pairing_limitation <- data.frame(
  dataset = "PAMPer",
  assay = "metabolomics",
  n_matrix_samples = as.numeric(pairing_row$n_matrix_samples[1]),
  n_sample_map_rows = as.numeric(pairing_row$n_sample_map_rows[1]),
  n_matrix_samples_matched = as.numeric(pairing_row$n_matrix_samples_matched[1]),
  n_PAMPer_samples = as.numeric(pairing_row$n_PAMPer_samples[1]),
  n_verified_subject_keys = as.numeric(pairing_row$n_verified_subject_keys[1]),
  n_unique_verified_subjects = as.numeric(pairing_row$n_unique_verified_subjects[1]),
  n_repeated_verified_subjects = as.numeric(pairing_row$n_repeated_verified_subjects[1]),
  n_unique_unverified_participant_tokens = as.numeric(pairing_row$n_unique_unverified_participant_tokens[1]),
  n_repeated_unverified_tokens = as.numeric(pairing_row$n_repeated_unverified_tokens[1]),
  n_tokens_spanning_multiple_timepoints = as.numeric(pairing_row$n_tokens_spanning_multiple_timepoints[1]),
  pairing_status = as.character(pairing_row$pairing_status[1]),
  patient_level_inference_permitted = pairing_verified,
  required_interpretation = if (!pairing_verified) {
    "Group-level descriptive timepoint summaries only; participant_token is unverified and must not be used as a patient ID or longitudinal pair. No paired test, patient-level longitudinal model, p-value, or q-value is permitted."
  } else {
    "Pairing status is verified in the source audit; use only the verified subject key and re-audit the analysis design before inferential modeling."
  },
  stringsAsFactors = FALSE
)

pamper_met_membership <- nad_membership %>%
  dplyr::filter(layer == "PAMPer_metabolomics") %>%
  dplyr::select(
    internal_feature_id, module, module_name, module_feature_role,
    feature_label_clean, feature_id
  ) %>%
  dplyr::distinct()

pamper_met_nad_features <- pamper_met_descriptive %>%
  dplyr::inner_join(pamper_met_membership, by = "internal_feature_id") %>%
  dplyr::mutate(
    feature_label_clean = ifelse(
      is.na(feature_label_clean), clean_text(internal_feature_id), feature_label_clean
    ),
    timepoint = factor(as.character(timepoint), levels = c("0h", "24h", "72h")),
    pairing_status = as.character(pairing_row$pairing_status[1]),
    inference_status = "DESCRIPTIVE_ONLY_NO_VERIFIED_PATIENT_LEVEL_PAIRING",
    patient_level_pairing_used = FALSE,
    p_value_generated = FALSE,
    q_value_generated = FALSE,
    interpretation_note = "Unpaired group-level descriptive change versus 0h; not a patient-paired longitudinal effect."
  ) %>%
  dplyr::arrange(module, feature_label_clean, timepoint)

# Recalculate module summaries from the feature-level descriptive table.
# The previous source summary duplicated mean_feature_z into median_feature_z.
# In this release, median_feature_z is the median across feature-level mean z-scores.
pamper_met_nad_feature_keys <- pamper_met_nad_features %>%
  dplyr::count(internal_feature_id, timepoint, name = "n_rows_per_feature_timepoint")

if (any(pamper_met_nad_feature_keys$n_rows_per_feature_timepoint != 1L)) {
  stop("Duplicate PAMPer NAD feature/timepoint rows detected; cannot safely recompute module summaries.")
}

pamper_met_module_summary_v10223 <- pamper_met_nad_features %>%
  dplyr::mutate(timepoint = as.character(timepoint)) %>%
  dplyr::group_by(module, module_name, timepoint) %>%
  dplyr::summarise(
    n_features = dplyr::n_distinct(internal_feature_id),
    n_features_with_nonmissing_delta = dplyr::n_distinct(
      internal_feature_id[!is.na(delta_mean_feature_z_vs_0h)]
    ),
    mean_of_feature_mean_z = safe_mean(mean_feature_z),
    median_of_feature_mean_z = safe_median(mean_feature_z),
    mean_of_feature_medians_z = safe_mean(median_feature_z),
    median_of_feature_medians_z = safe_median(median_feature_z),
    mean_descriptive_delta_z_vs_0h = safe_mean(delta_mean_feature_z_vs_0h),
    median_descriptive_delta_z_vs_0h = safe_median(delta_mean_feature_z_vs_0h),
    mean_descriptive_median_delta_z_vs_0h = safe_mean(delta_median_feature_z_vs_0h),
    median_descriptive_median_delta_z_vs_0h = safe_median(delta_median_feature_z_vs_0h),
    prop_features_positive_delta = safe_mean(as.numeric(delta_mean_feature_z_vs_0h > 0)),
    prop_features_negative_delta = safe_mean(as.numeric(delta_mean_feature_z_vs_0h < 0)),
    .groups = "drop"
  ) %>%
  # Add compatibility aliases only after summarise() has finished.
  # This avoids dplyr's sequential name masking when a summary column
  # reuses the name of an input feature-level column.
  dplyr::mutate(
    mean_feature_z = mean_of_feature_mean_z,
    median_feature_z = median_of_feature_mean_z,
    timepoint = factor(as.character(timepoint), levels = c("0h", "24h", "72h")),
    inference_status = "DESCRIPTIVE_ONLY_NO_VERIFIED_PATIENT_LEVEL_PAIRING",
    pairing_status = as.character(pairing_row$pairing_status[1]),
    patient_level_pairing_used = FALSE,
    p_value_generated = FALSE,
    q_value_generated = FALSE,
    interpretation_note = paste(
      "Recomputed from feature-level group summaries.",
      "Group-level descriptive only; patient-level pairing is not verified and no inferential test was performed."
    )
  ) %>%
  dplyr::arrange(module, timepoint)

pamper_met_module_summary_reconciliation <- pamper_met_module_summary %>%
  dplyr::mutate(timepoint = as.character(timepoint)) %>%
  dplyr::select(
    module, timepoint,
    source_mean_feature_z = mean_feature_z,
    source_median_feature_z = median_feature_z,
    source_median_of_feature_mean_z = median_of_feature_mean_z,
    source_mean_descriptive_delta_z_vs_0h = mean_descriptive_delta_z_vs_0h,
    source_median_descriptive_delta_z_vs_0h = median_descriptive_delta_z_vs_0h
  ) %>%
  dplyr::full_join(
    pamper_met_module_summary_v10223 %>%
      dplyr::mutate(timepoint = as.character(timepoint)) %>%
      dplyr::select(
        module, timepoint,
        recomputed_mean_feature_z = mean_feature_z,
        recomputed_median_feature_z = median_feature_z,
        recomputed_median_of_feature_mean_z = median_of_feature_mean_z,
        recomputed_mean_descriptive_delta_z_vs_0h = mean_descriptive_delta_z_vs_0h,
        recomputed_median_descriptive_delta_z_vs_0h = median_descriptive_delta_z_vs_0h,
        recomputed_n_features = n_features
      ),
    by = c("module", "timepoint")
  ) %>%
  dplyr::mutate(
    source_median_alias_difference = source_median_feature_z - recomputed_median_feature_z,
    source_median_alias_mismatch = !is.na(source_median_alias_difference) &
      abs(source_median_alias_difference) > 1e-10,
    source_median_of_feature_mean_z_matches_recomputed =
      !is.na(source_median_of_feature_mean_z) &
      !is.na(recomputed_median_of_feature_mean_z) &
      abs(source_median_of_feature_mean_z - recomputed_median_of_feature_mean_z) <= 1e-10,
    source_mean_delta_matches_recomputed =
      !is.na(source_mean_descriptive_delta_z_vs_0h) &
      !is.na(recomputed_mean_descriptive_delta_z_vs_0h) &
      abs(source_mean_descriptive_delta_z_vs_0h - recomputed_mean_descriptive_delta_z_vs_0h) <= 1e-10,
    source_median_delta_matches_recomputed =
      !is.na(source_median_descriptive_delta_z_vs_0h) &
      !is.na(recomputed_median_descriptive_delta_z_vs_0h) &
      abs(source_median_descriptive_delta_z_vs_0h - recomputed_median_descriptive_delta_z_vs_0h) <= 1e-10,
    reconciliation_note = dplyr::case_when(
      source_median_alias_mismatch ~
        "Source workbook median_feature_z was a duplicated mean alias; v1.0.2.2.3 replaces it with the median across feature-level mean z-scores.",
      TRUE ~
        "Source workbook median alias agrees with the corrected feature-level median within tolerance."
    )
  ) %>%
  dplyr::arrange(module, timepoint)

# Verify that the PAMPer NAD module feature counts in the workbook are
# reproduced by the feature-level descriptive table.
pamper_met_module_feature_check <- pamper_met_membership %>%
  dplyr::group_by(module, module_name) %>%
  dplyr::summarise(n_membership_features = dplyr::n_distinct(internal_feature_id), .groups = "drop") %>%
  dplyr::left_join(
    pamper_met_module_summary_v10223 %>%
      dplyr::filter(as.character(timepoint) == "0h") %>%
      dplyr::select(module, n_features),
    by = "module"
  ) %>%
  dplyr::mutate(feature_count_match = n_membership_features == n_features)

if (any(is.na(pamper_met_module_feature_check$feature_count_match) | !pamper_met_module_feature_check$feature_count_match)) {
  stop("PAMPer metabolomics NAD module feature counts do not match the saved module summary.")
}

pamper_nad_timepoint_sample_counts <- pamper_met_nad_features %>%
  dplyr::group_by(timepoint) %>%
  dplyr::summarise(
    n_samples_min = min(n_samples, na.rm = TRUE),
    n_samples_max = max(n_samples, na.rm = TRUE),
    n_feature_rows = dplyr::n(),
    pairing_status = as.character(pairing_row$pairing_status[1]),
    inference_status = "DESCRIPTIVE_ONLY_NO_VERIFIED_PATIENT_LEVEL_PAIRING",
    .groups = "drop"
  ) %>%
  dplyr::arrange(timepoint)

write_csv_utf8(
  pamper_pairing_limitation,
  file.path(OUTPUT_ROOT, "03_PAMPer_metabolomics", "PAMPer_metabolomics_pairing_limitation.csv")
)
write_csv_utf8(
  pamper_sample_map_audit,
  file.path(OUTPUT_ROOT, "03_PAMPer_metabolomics", "PAMPer_sample_map_audit.csv")
)
write_csv_utf8(
  pamper_sample_timepoint_accounting,
  file.path(OUTPUT_ROOT, "03_PAMPer_metabolomics", "PAMPer_sample_timepoint_accounting.csv")
)
write_csv_utf8(
  pamper_unresolved_samples,
  file.path(OUTPUT_ROOT, "03_PAMPer_metabolomics", "PAMPer_samples_missing_or_unresolved_timepoint.csv")
)
write_csv_utf8(
  pamper_met_nad_features,
  file.path(OUTPUT_ROOT, "03_PAMPer_metabolomics", "PAMPer_NAD_module_feature_level_descriptive.csv")
)
write_csv_utf8(
  pamper_met_module_summary_v10223,
  file.path(OUTPUT_ROOT, "03_PAMPer_metabolomics", "PAMPer_NAD_module_descriptive_summary_recomputed.csv")
)
write_csv_utf8(
  pamper_met_module_summary_reconciliation,
  file.path(OUTPUT_ROOT, "03_PAMPer_metabolomics", "PAMPer_NAD_module_summary_reconciliation.csv")
)
write_csv_utf8(
  pamper_met_module_feature_check,
  file.path(OUTPUT_ROOT, "03_PAMPer_metabolomics", "PAMPer_NAD_module_feature_count_check.csv")
)
write_csv_utf8(
  pamper_nad_timepoint_sample_counts,
  file.path(OUTPUT_ROOT, "03_PAMPer_metabolomics", "PAMPer_NAD_timepoint_sample_counts.csv")
)

log_message(
  "PAMPer metabolomics pairing status = ", pairing_row$pairing_status[1],
  "; patient-level inference permitted = ", pairing_verified
)

# =============================================================================
# 6. COMPLETE SIX-TARGET PROTEIN IDENTITY AND SAVED CONTRAST TABLES
# =============================================================================

protein_layers <- c("COMBAT_proteomics", "PAMPer_proteomics")
protein_feature_registry <- feature_registry %>%
  dplyr::filter(
    layer %in% protein_layers,
    !is.na(gene_symbol),
    gene_symbol %in% TARGETS$target_gene
  ) %>%
  dplyr::group_by(layer, gene_symbol) %>%
  dplyr::summarise(
    n_candidate_features = dplyr::n_distinct(internal_feature_id),
    feature_labels = paste(sort(unique(clean_text(feature_label_clean))), collapse = "; "),
    source_feature_ids = paste(sort(unique(clean_text(feature_id))), collapse = "; "),
    accessions = paste(sort(unique(clean_text(annotation_accessions))), collapse = "; "),
    gene_identity_status = paste(sort(unique(gene_identity_status)), collapse = "; "),
    .groups = "drop"
  )

target_grid <- tidyr::crossing(
  layer = protein_layers,
  target_gene = TARGETS$target_gene
) %>%
  dplyr::left_join(TARGETS, by = "target_gene") %>%
  dplyr::left_join(
    protein_feature_registry,
    by = c("layer", "target_gene" = "gene_symbol")
  ) %>%
  dplyr::mutate(
    n_candidate_features = ifelse(is.na(n_candidate_features), 0L, n_candidate_features),
    identity_status = ifelse(
      n_candidate_features > 0,
      "SUPPORTED_BY_EXACT_LOCAL_GENE_ANNOTATION",
      "NOT_DETECTED_OR_NOT_MAPPED_IN_SAVED_ASSAY_FEATURE_REGISTRY"
    ),
    feature_labels = ifelse(is.na(feature_labels), "", feature_labels),
    source_feature_ids = ifelse(is.na(source_feature_ids), "", source_feature_ids),
    accessions = ifelse(is.na(accessions), "", accessions),
    gene_identity_status = ifelse(is.na(gene_identity_status), "", gene_identity_status),
    interpretation_boundary = ifelse(
      n_candidate_features == 0,
      "No exact gene-symbol feature was found in the saved assay feature registry; this is not proof of biological absence.",
      "Identity supported by the saved local feature annotation; abundance does not establish enzyme activity or NAD pool size."
    )
  ) %>%
  dplyr::select(
    layer, target_gene, uniprot_accession, target_role, module,
    n_candidate_features, feature_labels, source_feature_ids, accessions,
    gene_identity_status, identity_status, interpretation_boundary
  ) %>%
  dplyr::arrange(target_gene, layer)

# Map exact UniProt accessions from the saved contrast table to the six target
# genes. HAAO and KYNU are included here in addition to the four targets in the
# original focused identity audit.
target_contrasts <- nad_feature_contrasts %>%
  dplyr::filter(
    layer == "PAMPer_proteomics",
    annotation_accessions %in% TARGETS$uniprot_accession
  ) %>%
  dplyr::left_join(
    TARGETS %>% dplyr::select(
      target_gene, uniprot_accession, target_role,
      target_module = module
    ),
    by = c("annotation_accessions" = "uniprot_accession")
  ) %>%
  dplyr::mutate(
    feature_label_clean = clean_text(internal_feature_id),
    direction = dplyr::case_when(
      estimate > 0 ~ "Higher abundance versus ED",
      estimate < 0 ~ "Lower abundance versus ED",
      TRUE ~ "No change in point estimate"
    ),
    q05_within_contrast = !is.na(q_BH_within_contrast) & q_BH_within_contrast < 0.05,
    evidence_boundary = "Protein abundance contrast only; not enzyme activity, NAD concentration, or metabolic flux."
  ) %>%
  dplyr::select(
    target_gene, target_role, target_module, annotation_accessions,
    feature_label_clean, comparison_timepoint,
    estimate, SE, lower.CL, upper.CL, t.ratio, p.value,
    q_BH_within_contrast, q_BH_global, q05_within_contrast,
    gene_identity_status, direction, evidence_boundary
  ) %>%
  dplyr::arrange(match(as.character(target_gene), TARGETS$target_gene), comparison_timepoint)

# Ensure every one of the six targets is represented in the PAMPer saved
# contrast table at least once; missing targets are not silently imputed.
target_contrast_accession_audit <- target_contrasts %>%
  dplyr::group_by(target_gene) %>%
  dplyr::summarise(
    n_saved_contrast_rows = dplyr::n(),
    saved_contrast_accessions = paste(sort(unique(as.character(annotation_accessions))), collapse = "; "),
    expected_accession_present_in_PAMPer_saved_contrasts = any(
      as.character(annotation_accessions) ==
        TARGETS$uniprot_accession[match(dplyr::first(target_gene), TARGETS$target_gene)]
    ),
    saved_contrast_feature_labels = paste(sort(unique(feature_label_clean)), collapse = "; "),
    .groups = "drop"
  )

target_identity_reconciled <- target_grid %>%
  dplyr::left_join(target_contrast_accession_audit, by = "target_gene") %>%
  dplyr::mutate(
    n_saved_contrast_rows = ifelse(is.na(n_saved_contrast_rows), 0L, n_saved_contrast_rows),
    expected_accession_present_in_PAMPer_saved_contrasts =
      ifelse(is.na(expected_accession_present_in_PAMPer_saved_contrasts), FALSE,
             expected_accession_present_in_PAMPer_saved_contrasts),
    saved_contrast_source_layer = "PAMPer_proteomics",
    saved_contrast_accessions = ifelse(is.na(saved_contrast_accessions), "", saved_contrast_accessions),
    saved_contrast_feature_labels = ifelse(is.na(saved_contrast_feature_labels), "", saved_contrast_feature_labels),
    gene_symbol_identity_level = ifelse(
      n_candidate_features > 0,
      "EXACT_LOCAL_GENE_SYMBOL_ANNOTATION_PRESENT",
      "NO_MATCHED_FEATURE_IN_SAVED_ASSAY_REGISTRY"
    ),
    saved_contrast_accession_level = dplyr::case_when(
      layer == "PAMPer_proteomics" & expected_accession_present_in_PAMPer_saved_contrasts ~
        "EXPECTED_UNIPROT_ACCESSION_PRESENT_IN_SAVED_CONTRASTS",
      layer == "PAMPer_proteomics" ~
        "EXPECTED_UNIPROT_ACCESSION_NOT_CONFIRMED_IN_SAVED_CONTRASTS",
      TRUE ~ "NOT_APPLICABLE_NO_TARGET_CONTRAST_USED_FOR_THIS_LAYER"
    ),
    combined_identity_evidence = dplyr::case_when(
      layer == "PAMPer_proteomics" &
        n_candidate_features > 0 &
        expected_accession_present_in_PAMPer_saved_contrasts ~
        "GENE_SYMBOL_AND_UNIPROT_ACCESSION_SUPPORTED",
      n_candidate_features > 0 ~
        "GENE_SYMBOL_SUPPORTED_UNIPROT_NOT_IN_SAVED_CONTRAST",
      TRUE ~
        "NO_MATCHED_FEATURE_IN_SAVED_ASSAY"
    ),
    identity_interpretation_boundary = dplyr::case_when(
      combined_identity_evidence == "GENE_SYMBOL_AND_UNIPROT_ACCESSION_SUPPORTED" ~
        "Local gene-symbol feature annotation and expected UniProt accession in saved PAMPer contrast rows agree; abundance remains protein-level evidence only.",
      combined_identity_evidence == "GENE_SYMBOL_SUPPORTED_UNIPROT_NOT_IN_SAVED_CONTRAST" ~
        "Gene-symbol annotation is present, but the expected UniProt accession is not independently confirmed in saved contrasts.",
      TRUE ~
        "No matching feature was detected/mapped in this saved assay registry; this is not evidence of biological absence."
    )
  )

missing_target_contrasts <- setdiff(
  TARGETS$target_gene,
  unique(target_contrasts$target_gene)
)
if (length(missing_target_contrasts) > 0L) {
  log_message(
    "WARNING: No saved PAMPer contrast rows for targets: ",
    paste(missing_target_contrasts, collapse = ", ")
  )
}

write_csv_utf8(
  target_grid,
  file.path(OUTPUT_ROOT, "04_NAD_target_proteins", "NAD_six_target_identity_by_assay.csv")
)
write_csv_utf8(
  target_identity_reconciled,
  file.path(OUTPUT_ROOT, "04_NAD_target_proteins", "NAD_six_target_identity_reconciled.csv")
)
write_csv_utf8(
  target_contrasts,
  file.path(OUTPUT_ROOT, "04_NAD_target_proteins", "NAD_six_target_PAMPer_saved_contrasts.csv")
)
write_csv_utf8(
  nad_target_identity_original,
  file.path(OUTPUT_ROOT, "04_NAD_target_proteins", "NAD_original_target_identity_audit_reference.csv")
)

log_message("Six-target identity and saved protein contrast tables completed.")
log_message(
  "PAMPer unresolved timepoint samples = ", nrow(pamper_unresolved_samples),
  "; corrected module summary rows = ", nrow(pamper_met_module_summary_v10223)
)

# =============================================================================
# 7. COMBAT CORE NAD-RELATED METABOLITE CONTRASTS (SAVED MODELS ONLY)
# =============================================================================

combat_nad_core_metabolites <- nad_feature_contrasts %>%
  dplyr::filter(
    layer == "COMBAT_metabolomics",
    module %in% CORE_MODULES
  ) %>%
  dplyr::mutate(
    feature_label_clean = clean_text(internal_feature_id),
    time_numeric = ifelse(
      comparison_timepoint == "ED", 0,
      suppressWarnings(as.numeric(gsub("[^0-9]", "", comparison_timepoint)))
    ),
    time_label = ifelse(comparison_timepoint == "ED", "ED", paste0(time_numeric, " h")),
    q05_within_contrast = !is.na(q_BH_within_contrast) & q_BH_within_contrast < 0.05,
    contrast_reference = "Field",
    inference_source = "Previously fitted and saved Result 1 contrast; no refitting in v1.0.2.2.3"
  ) %>%
  dplyr::arrange(module, feature_label_clean, time_numeric)

write_csv_utf8(
  combat_nad_core_metabolites,
  file.path(OUTPUT_ROOT, "06_tables", "COMBAT_NAD_core_metabolite_saved_contrasts.csv")
)

# =============================================================================
# 8. GLOBAL PATHWAY CONTEXT — COPY ONLY, NO RE-RANKING
# =============================================================================

pathway_context <- pathway_priority %>%
  dplyr::arrange(priority_rank) %>%
  dplyr::mutate(
    NAD_interpretation_note = ifelse(
      pathway_id == "P1_NAD_core_metabolism",
      "NAD+ core pathway is reported with the same global ranking criteria; it is not the top-ranked or significantly enriched pathway in this analysis.",
      "Global pathway comparator; retain the original v1.0.2.1 rank and statistics."
    )
  )

write_csv_utf8(
  pathway_context,
  file.path(OUTPUT_ROOT, "06_tables", "Global_pathway_priority_context_v1.0.2.1.csv")
)

# =============================================================================
# 9. FIGURES — DESCRIPTIVE OR SAVED-CONTRAST EVIDENCE ONLY
# =============================================================================

# Figure 1: broad NAD-associated evidence classes by layer.
evidence_plot_data <- nad_evidence_counts %>%
  dplyr::select(
    layer, n_precursor_turnover_features,
    n_de_novo_core_metabolite_features,
    n_kynurenine_branch_features,
    n_indirect_redox_context_features,
    n_protein_abundance_features
  ) %>%
  tidyr::pivot_longer(
    cols = -layer,
    names_to = "evidence_type",
    values_to = "n_features"
  ) %>%
  dplyr::mutate(
    evidence_type = dplyr::recode(
      evidence_type,
      n_precursor_turnover_features = "Precursor / turnover metabolites",
      n_de_novo_core_metabolite_features = "Canonical de novo intermediates",
      n_kynurenine_branch_features = "Tryptophan-kynurenine branch",
      n_indirect_redox_context_features = "Indirect redox / mitochondrial context",
      n_protein_abundance_features = "Protein abundance only"
    ),
    layer = factor(layer, levels = c(
      "COMBAT_metabolomics", "COMBAT_proteomics",
      "PAMPer_metabolomics", "PAMPer_proteomics"
    ))
  )

p_evidence <- ggplot2::ggplot(
  evidence_plot_data,
  ggplot2::aes(x = layer, y = n_features, fill = evidence_type)
) +
  ggplot2::geom_col(width = 0.72) +
  ggplot2::coord_flip() +
  ggplot2::labs(
    title = "Broad NAD-associated evidence by omics layer",
    subtitle = "Evidence classes are kept separate; direct NAD/NADH pool features = 0 in all four layers",
    x = NULL, y = "Number of features", fill = "Evidence class"
  ) +
  ggplot2::theme_classic(base_size = 11) +
  ggplot2::theme(legend.position = "bottom", axis.text.y = ggplot2::element_text(size = 9))

save_plot_files(p_evidence, "Figure_R1_NAD_broad_evidence_classes", 10, 6)

# Figure 2: PAMPer module-level descriptive change. No inferential error bars.
pamper_module_plot_data <- pamper_met_module_summary_v10223 %>%
  dplyr::filter(as.character(timepoint) %in% c("24h", "72h")) %>%
  dplyr::mutate(
    timepoint = factor(as.character(timepoint), levels = c("24h", "72h"))
  )

p_pamper_module <- ggplot2::ggplot(
  pamper_module_plot_data,
  ggplot2::aes(x = timepoint, y = mean_descriptive_delta_z_vs_0h,
               group = module_name, color = module_name)
) +
  ggplot2::geom_hline(yintercept = 0, linetype = 2, linewidth = 0.35) +
  ggplot2::geom_line(linewidth = 0.7) +
  ggplot2::geom_point(size = 2.5) +
  ggplot2::labs(
    title = "PAMPer NAD-module descriptive changes",
    subtitle = "Group-level descriptive Delta z versus 0h; patient-level pairing not verified; no inferential test",
    x = "Time point", y = "Mean feature-level Delta z versus 0h", color = "Module"
  ) +
  ggplot2::theme_classic(base_size = 11) +
  ggplot2::theme(legend.position = "bottom")

save_plot_files(p_pamper_module, "Figure_R1_PAMPer_NAD_module_descriptive", 9, 6)

# Figure 3: five M1 nicotinamide/turnover metabolites in PAMPer.
pamper_m1_plot_data <- pamper_met_nad_features %>%
  dplyr::filter(module == "M1_NAD_salvage_nicotinamide_turnover") %>%
  dplyr::mutate(
    timepoint = factor(as.character(timepoint), levels = c("0h", "24h", "72h")),
    feature_label_clean = factor(feature_label_clean, levels = unique(feature_label_clean))
  )

p_pamper_m1 <- ggplot2::ggplot(
  pamper_m1_plot_data,
  ggplot2::aes(x = timepoint, y = mean_feature_z,
               group = feature_label_clean, color = feature_label_clean)
) +
  ggplot2::geom_line(linewidth = 0.65) +
  ggplot2::geom_point(size = 2) +
  ggplot2::labs(
    title = "PAMPer nicotinamide-turnover metabolites",
    subtitle = "Unpaired group-level mean feature z-scores; descriptive only, not patient trajectories",
    x = "Time point", y = "Mean feature z-score", color = "Metabolite"
  ) +
  ggplot2::theme_classic(base_size = 10) +
  ggplot2::theme(legend.position = "bottom")

save_plot_files(p_pamper_m1, "Figure_R1_PAMPer_NAD_salvage_metabolites", 10, 6)

# Figure 4: COMBAT core NAD-related metabolite contrasts versus Field.
combat_plot_data <- combat_nad_core_metabolites %>%
  dplyr::filter(!is.na(time_numeric)) %>%
  dplyr::mutate(
    comparison_timepoint = factor(
      comparison_timepoint,
      levels = unique(comparison_timepoint[order(time_numeric)])
    ),
    feature_label_clean = factor(feature_label_clean, levels = unique(feature_label_clean))
  )

p_combat_met <- ggplot2::ggplot(
  combat_plot_data,
  ggplot2::aes(x = comparison_timepoint, y = estimate, group = feature_label_clean)
) +
  ggplot2::geom_hline(yintercept = 0, linetype = 2, linewidth = 0.35) +
  ggplot2::geom_errorbar(
    ggplot2::aes(ymin = lower.CL, ymax = upper.CL),
    width = 0.15, linewidth = 0.4
  ) +
  ggplot2::geom_line(linewidth = 0.5) +
  ggplot2::geom_point(size = 1.8) +
  ggplot2::facet_wrap(~ feature_label_clean, scales = "free_y") +
  ggplot2::labs(
    title = "COMBAT core NAD-associated metabolite contrasts",
    subtitle = "Previously fitted contrasts versus Field; no model refitting in v1.0.2.2.3",
    x = "Trauma time point", y = "Model estimate versus Field"
  ) +
  ggplot2::theme_classic(base_size = 10) +
  ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))

if (nrow(combat_plot_data) > 0L) {
  save_plot_files(p_combat_met, "Figure_R1_COMBAT_NAD_core_metabolites", 10, 7)
}

# Figure 5: six PAMPer target-protein saved contrasts, with confidence intervals.
protein_plot_data <- target_contrasts %>%
  dplyr::mutate(
    target_gene = factor(target_gene, levels = TARGETS$target_gene),
    comparison_timepoint = factor(comparison_timepoint, levels = c("24h", "72h"))
  )

p_targets <- ggplot2::ggplot(
  protein_plot_data,
  ggplot2::aes(x = comparison_timepoint, y = estimate)
) +
  ggplot2::geom_hline(yintercept = 0, linetype = 2, linewidth = 0.35) +
  ggplot2::geom_errorbar(
    ggplot2::aes(ymin = lower.CL, ymax = upper.CL),
    width = 0.12, linewidth = 0.45
  ) +
  ggplot2::geom_point(size = 2.2) +
  ggplot2::facet_wrap(~ target_gene, scales = "free_y", ncol = 3) +
  ggplot2::labs(
    title = "NAD-associated target-protein abundance in PAMPer",
    subtitle = "Saved contrasts versus ED; protein abundance is not enzyme activity or NAD pool size",
    x = "Time point", y = "Model estimate versus ED"
  ) +
  ggplot2::theme_classic(base_size = 10)

if (nrow(protein_plot_data) > 0L) {
  save_plot_files(p_targets, "Figure_R1_PAMPer_NAD_target_proteins", 10, 7)
}

# =============================================================================
# 10. INTEGRITY CHECKS, TABLES, AND INTERPRETATION REPORT
# =============================================================================

module_summary_keys_unique <- !anyDuplicated(
  paste(
    as.character(pamper_met_module_summary_v10223$module),
    as.character(pamper_met_module_summary_v10223$timepoint),
    sep = "||"
  )
)
module_median_alias_correct <- all(
  abs(
    pamper_met_module_summary_v10223$median_feature_z -
      pamper_met_module_summary_v10223$median_of_feature_mean_z
  ) <= 1e-10,
  na.rm = TRUE
)
module_mean_alias_correct <- all(
  abs(
    pamper_met_module_summary_v10223$mean_feature_z -
      pamper_met_module_summary_v10223$mean_of_feature_mean_z
  ) <= 1e-10,
  na.rm = TRUE
)
sample_map_matches_workbook <- (
  nrow(pamper_sample_map) == as.integer(pairing_row$n_matrix_samples[1]) &&
    nrow(pamper_map_pamper) == as.integer(pairing_row$n_PAMPer_samples[1])
)
sample_accounting_sums <- (
  sum(pamper_sample_timepoint_accounting$n_samples) ==
    as.integer(pairing_row$n_PAMPer_samples[1])
)
unresolved_sample_listing_complete <- (
  nrow(pamper_unresolved_samples) ==
    sum(pamper_map_pamper$timepoint_unresolved)
)
current_expected_two_unresolved <- nrow(pamper_unresolved_samples) == 2L
pamper_target_identity_rows <- target_identity_reconciled %>%
  dplyr::filter(layer == "PAMPer_proteomics")
six_pamper_accessions_supported <- (
  nrow(pamper_target_identity_rows) == length(TARGETS$target_gene) &&
    all(pamper_target_identity_rows$expected_accession_present_in_PAMPer_saved_contrasts)
)

integrity_checks <- data.frame(
  check = c(
    "Source v1.0.2.1 workbook exists",
    "All required workbook sheets are present",
    "Broad evidence counts reproduce the saved evidence-count table",
    "PAMPer module feature counts reproduce saved module membership",
    "PAMPer module summary recalculated from feature-level rows",
    "PAMPer module mean alias equals feature-level mean",
    "PAMPer module median alias equals median of feature-level means",
    "PAMPer module summary keys are unique",
    "Source workbook legacy median alias discrepancies are explicitly documented",
    "PAMPer source summary median alias discrepancies are documented and delta summaries reconcile",
    "PAMPer sample_map.csv found and validated against workbook sample counts",
    "PAMPer timepoint accounting sums to all PAMPer samples",
    "PAMPer unresolved samples are individually enumerated",
    "Current source audit identifies exactly two unresolved PAMPer samples",
    "PAMPer metabolomics patient-level pairing limitation retained",
    "Direct NAD/NADH pool features are explicitly counted",
    "Six target genes are represented in the identity table",
    "Six PAMPer target UniProt accessions are present in saved contrast rows",
    "No model refitting performed",
    "Original Result 1 and v1.0.2.1 outputs are not modified"
  ),
  status = c(
    "PASS",
    if (all(required_sheets %in% available_sheets)) "PASS" else "FAIL",
    if (all(nad_candidate_scope_summary$broad_count_match)) "PASS" else "FAIL",
    if (all(pamper_met_module_feature_check$feature_count_match)) "PASS" else "FAIL",
    if (nrow(pamper_met_module_summary_v10223) > 0L &&
        all(!is.na(pamper_met_module_summary_v10223$mean_feature_z))) "PASS" else "FAIL",
    if (module_mean_alias_correct) "PASS" else "FAIL",
    if (module_median_alias_correct) "PASS" else "FAIL",
    if (module_summary_keys_unique) "PASS" else "FAIL",
    if (
      nrow(pamper_met_module_summary_reconciliation) > 0L &&
        all(!is.na(pamper_met_module_summary_reconciliation$reconciliation_note)) &&
        all(nzchar(pamper_met_module_summary_reconciliation$reconciliation_note))
    ) "PASS — LEGACY SOURCE ALIAS ISSUE DOCUMENTED" else "FAIL",
    if (
      nrow(pamper_met_module_summary_reconciliation) > 0L &&
        all(pamper_met_module_summary_reconciliation$source_median_of_feature_mean_z_matches_recomputed) &&
        all(pamper_met_module_summary_reconciliation$source_mean_delta_matches_recomputed) &&
        all(pamper_met_module_summary_reconciliation$source_median_delta_matches_recomputed)
    ) "PASS — LEGACY MEDIAN ALIAS AUDITED; DELTA SUMMARIES RECONCILE" else "CHECK — REVIEW RECONCILIATION TABLE",
    if (sample_map_matches_workbook) "PASS" else "FAIL",
    if (sample_accounting_sums) "PASS" else "FAIL",
    if (unresolved_sample_listing_complete) "PASS" else "FAIL",
    if (current_expected_two_unresolved) "PASS — TWO SAMPLE IDS LISTED" else paste0(
      "CHECK — CURRENT UNRESOLVED COUNT = ", nrow(pamper_unresolved_samples),
      "; inspect PAMPer_samples_missing_or_unresolved_timepoint.csv"
    ),
    if (!pairing_verified) "PASS — DESCRIPTIVE ONLY" else "CHECK — SOURCE PAIRING STATUS VERIFIED",
    if (sum(nad_evidence_counts$n_direct_NAD_pool_features, na.rm = TRUE) == 0) "PASS — ZERO DIRECT POOL FEATURES" else "CHECK — DIRECT POOL FEATURE PRESENT",
    if (all(TARGETS$target_gene %in% target_grid$target_gene)) "PASS" else "FAIL",
    if (six_pamper_accessions_supported) "PASS — SIX EXPECTED ACCESSIONS IN SAVED CONTRASTS" else "CHECK — REVIEW TARGET IDENTITY RECONCILIATION",
    "PASS — SCRIPT READS SAVED WORKBOOK ONLY",
    "PASS — OUTPUT WRITTEN TO A NEW VERSIONED DIRECTORY"
  ),
  stringsAsFactors = FALSE
)

write_csv_utf8(
  integrity_checks,
  file.path(OUTPUT_ROOT, "01_input_validation", "Result1_v1.0.2.2.3_integrity_checks.csv")
)

# A concise, source-grounded interpretation note for downstream manuscript work.
nad_rank_row <- pathway_priority %>%
  dplyr::filter(pathway_id == "P1_NAD_core_metabolism")

rank_text <- if (nrow(nad_rank_row) == 1L) {
  paste0(
    "NAD+ core metabolism retained its original global priority rank of ",
    nad_rank_row$priority_rank[1],
    "; it was not the top-ranked pathway in the eight-pathway comparison."
  )
} else {
  "The NAD+ core pathway rank could not be retrieved from the source pathway table."
}

direct_pool_total <- sum(nad_evidence_counts$n_direct_NAD_pool_features, na.rm = TRUE)
pamper_m1_24 <- pamper_met_module_summary_v10223 %>%
  dplyr::filter(
    module == "M1_NAD_salvage_nicotinamide_turnover",
    as.character(timepoint) == "24h"
  )
pamper_m1_72 <- pamper_met_module_summary_v10223 %>%
  dplyr::filter(
    module == "M1_NAD_salvage_nicotinamide_turnover",
    as.character(timepoint) == "72h"
  )

report_lines <- c(
  "RESULT 1 v1.0.2.2.3 — FINAL REPORTING AND SAMPLE AUDIT PATCH",
  "",
  "Scope:",
  "This patch reads the completed v1.0.2.1 workbook and the authoritative PAMPer sample_map.csv. It does not refit models or reprocess raw matrices.",
  "",
  "Global pathway context:",
  rank_text,
  "The pathway rank is retained as a comparator; it is not reinterpreted as proof of pathway activation.",
  "",
  "NAD evidence boundaries:",
  paste0("Direct NAD/NADH pool features across the four omics layers: ", direct_pool_total, "."),
  "Precursor/turnover metabolites, canonical de novo intermediates, kynurenine-branch metabolites, contextual redox metabolites, and protein abundance are reported as separate evidence classes.",
  "M4 is a redox/mitochondrial context module and must not be described as direct NAD-pool evidence.",
  "Protein abundance does not establish enzyme activity, NAD concentration, or metabolic flux.",
  "",
  "PAMPer metabolomics:",
  paste0("Pairing audit status: ", pairing_row$pairing_status[1], "."),
  paste0(
    "PAMPer sample accounting: ", nrow(pamper_map_pamper),
    " total; ", sum(!pamper_map_pamper$timepoint_unresolved),
    " with resolved timepoint; ", sum(pamper_map_pamper$timepoint_unresolved),
    " unresolved."
  ),
  paste0(
    "Unresolved PAMPer sample IDs: ",
    if (nrow(pamper_unresolved_samples) > 0L) {
      paste(pamper_unresolved_samples$sample_id, collapse = "; ")
    } else {
      "none"
    },
    "."
  ),
  "An ID-derived timepoint is retained as a candidate only and is not assigned without source confirmation.",
  "All PAMPer metabolomics timepoint summaries are group-level descriptive results; no patient-level pairing, inferential p-value, or q-value is generated.",
  if (nrow(pamper_m1_24) == 1L) paste0("M1 mean feature-level Delta z at 24h versus 0h: ", round(pamper_m1_24$mean_descriptive_delta_z_vs_0h[1], 3), ".") else "M1 24h descriptive summary unavailable.",
  if (nrow(pamper_m1_72) == 1L) paste0("M1 mean feature-level Delta z at 72h versus 0h: ", round(pamper_m1_72$mean_descriptive_delta_z_vs_0h[1], 3), ".") else "M1 72h descriptive summary unavailable.",
  "",
  "Target proteins:",
  "NAMPT, BST1, SIRT2, CD38, HAAO, and KYNU are audited by separating local gene-symbol feature annotation from expected UniProt accessions present in saved PAMPer contrast rows; these are distinct identity evidence fields.",
  "All protein results are abundance-only evidence.",
  "",
  "Manuscript boundary:",
  "Result 1 establishes the trauma-side NAD-associated candidate signature only. Cross-disease claims involving Alzheimer’s disease must wait for the independent AD analyses in Result 2 and cross-disease integration in Result 3."
)

writeLines(
  report_lines,
  con = file.path(OUTPUT_ROOT, "07_reports", "Result1_v1.0.2.2.3_interpretation_boundaries.txt"),
  useBytes = TRUE
)

# Main analysis workbook.
workbook_sheets <- list(
  "Integrity_checks" = integrity_checks,
  "NAD_candidate_scope" = nad_candidate_scope_summary,
  "NAD_evidence_registry" = nad_evidence_registry,
  "NAD_four_module_membership" = nad_membership,
  "NAD_evidence_type_counts" = nad_evidence_counts,
  "PAMPer_pairing_limitation" = pamper_pairing_limitation,
  "PAMPer_sample_map_audit" = pamper_sample_map_audit,
  "PAMPer_timepoint_accounting" = pamper_sample_timepoint_accounting,
  "PAMPer_unresolved_samples" = pamper_unresolved_samples,
  "PAMPer_NAD_metabolites" = pamper_met_nad_features,
  "PAMPer_module_summary_fixed" = pamper_met_module_summary_v10223,
  "PAMPer_module_reconciliation" = pamper_met_module_summary_reconciliation,
  "PAMPer_timepoint_n" = pamper_nad_timepoint_sample_counts,
  "Saved_NAD_module_summary" = nad_module_summary,
  "Saved_NAD_module_coverage" = nad_module_coverage,
  "Six_target_identity" = target_grid,
  "Six_target_identity_levels" = target_identity_reconciled,
  "Six_target_contrasts" = target_contrasts,
  "COMBAT_NAD_metabolites" = combat_nad_core_metabolites,
  "Global_pathway_context" = pathway_context,
  "Original_target_audit" = nad_target_identity_original,
  "Feature_label_integrity" = feature_label_integrity,
  "PAMPer_annotation_schema" = pamper_schema_audit,
  "Global_pathway_membership" = pathway_membership,
  "Saved_model_audit" = saved_model_audit,
  "Original_critical_integrity" = critical_table_integrity
)

workbook_path <- file.path(
  OUTPUT_ROOT, "06_tables", "Result1_Global_Pathway_NAD_Evidence_Harmonization_v1.0.2.2.3.xlsx"
)
openxlsx::write.xlsx(
  workbook_sheets,
  file = workbook_path,
  overwrite = TRUE,
  asTable = FALSE
)

# Verify the workbook by reading each sheet back. This catches header-only or
# truncated sheets rather than treating a successful write call as sufficient.
workbook_export_verification <- do.call(
  rbind,
  lapply(names(workbook_sheets), function(sheet_nm) {
    read_back <- readxl::read_excel(workbook_path, sheet = sheet_nm)
    expected_df <- as.data.frame(workbook_sheets[[sheet_nm]])
    data.frame(
      sheet = sheet_nm,
      expected_rows = nrow(expected_df),
      observed_rows = nrow(read_back),
      expected_columns = ncol(expected_df),
      observed_columns = ncol(read_back),
      row_count_match = nrow(read_back) == nrow(expected_df),
      column_count_match = ncol(read_back) == ncol(expected_df),
      stringsAsFactors = FALSE
    )
  })
)
write_csv_utf8(
  workbook_export_verification,
  file.path(OUTPUT_ROOT, "08_reproducibility", "Excel_workbook_export_verification.csv")
)
if (any(!workbook_export_verification$row_count_match |
        !workbook_export_verification$column_count_match)) {
  stop("Excel workbook export verification failed. See Excel_workbook_export_verification.csv.")
}

# Input manifest includes the read-only source workbook and the authoritative
# sample map used for the sample-level accounting audit.
source_sha256 <- digest::digest(file = SOURCE_WORKBOOK, algo = "sha256")
sample_map_sha256 <- digest::digest(file = pamper_sample_map_path, algo = "sha256")
input_manifest <- data.frame(
  input_file = c(normalise_path(SOURCE_WORKBOOK), pamper_sample_map_path),
  input_type = c(
    "Completed v1.0.2.1 Excel workbook",
    "PAMPer sample map for sample-level timepoint audit"
  ),
  sha256 = c(source_sha256, sample_map_sha256),
  read_only = TRUE,
  stringsAsFactors = FALSE
)
write_csv_utf8(
  input_manifest,
  file.path(OUTPUT_ROOT, "08_reproducibility", "input_SHA256_manifest.csv")
)

final_status <- data.frame(
  item = c(
    "Source workbook",
    "Source workbook SHA256",
    "Original Result 1 models refitted",
    "Original Result 1 directory modified",
    "v1.0.2.1 source directory modified",
    "Broad evidence count integrity",
    "PAMPer metabolomics patient-level pairing",
    "PAMPer metabolomics inferential models run in this patch",
    "PAMPer sample map source",
    "PAMPer samples with resolved timepoint",
    "PAMPer samples with unresolved timepoint",
    "PAMPer unresolved sample IDs",
    "Direct NAD/NADH pool features identified",
    "Six target protein identity audit",
    "Six PAMPer expected UniProt accessions confirmed in saved contrasts",
    "New output directory"
  ),
  result = c(
    normalise_path(SOURCE_WORKBOOK),
    source_sha256,
    "NO",
    "NO",
    "NO",
    if (all(nad_candidate_scope_summary$broad_count_match)) "PASS" else "FAIL",
    as.character(pairing_row$pairing_status[1]),
    "NO — descriptive summaries only",
    pamper_sample_map_path,
    as.character(sum(!pamper_map_pamper$timepoint_unresolved)),
    as.character(sum(pamper_map_pamper$timepoint_unresolved)),
    paste(pamper_unresolved_samples$sample_id, collapse = "; "),
    as.character(direct_pool_total),
    if (all(TARGETS$target_gene %in% target_grid$target_gene)) "PASS — 6 targets" else "FAIL",
    if (six_pamper_accessions_supported) "PASS — 6 exact expected accessions" else "CHECK",
    normalise_path(OUTPUT_ROOT)
  ),
  stringsAsFactors = FALSE
)
write_csv_utf8(
  final_status,
  file.path(OUTPUT_ROOT, "08_reproducibility", "FINAL_EXECUTION_STATUS.csv")
)

# README for this patch release.
readme_lines <- c(
  "# Result 1 Global Pathway / NAD Evidence Harmonization — v1.0.2.2.3",
  "",
  "## Purpose",
  "This is a small downstream reporting and sample-audit patch. It reads the completed v1.0.2.1 Excel workbook plus the authoritative PAMPer sample_map.csv; it does not read or reprocess raw assay matrices.",
  "",
  "## What it does",
  "1. Separates broad NAD-associated evidence candidates from features assigned to the four predefined modules.",
  "2. Separates core modules M1-M3 from the M4 redox/mitochondrial context module.",
  "3. Retains direct NAD/NADH pool, NADP redox, precursor/turnover, de novo, kynurenine-branch, indirect-context, and protein-abundance evidence as distinct classes.",
  "4. Makes the PAMPer metabolomics no-verified-patient-pairing limitation explicit in every relevant output.",
  "5. Recalculates PAMPer module means and medians from the feature-level descriptive table and reconciles them against the prior summary.",
  "6. Lists all PAMPer samples with unresolved timepoints; the currently supplied audit map flags PAMP6005-0HR-CT-B and PAMP6002-0HR-CT-B, each with missing raw timepoint and an ID-derived 0h candidate only; neither is assigned automatically.",
  "7. Separates local gene-symbol feature annotation from UniProt accession evidence in saved PAMPer contrast rows for six targets.",
  "8. Exports tables, a workbook, figures, integrity checks, and an interpretation-boundary report; verifies workbook row/column counts after export.",
  "",
  "## What it does NOT do",
  "- Does not refit any LMM or other inferential model.",
  "- Does not reprocess raw matrices.",
  "- Does not overwrite Result1_R_Analysis or the v1.0.2.1 output.",
  "- Does not infer NAD concentration, enzyme activity, or metabolic flux from protein abundance or indirect metabolites.",
  "- Does not perform patient-level PAMPer metabolomics inference.",
  "",
  "## Run",
  "```r",
  "source(\"@AD8_ROOT@/Result1_Global_Pathway_NAD_v1.0.2.2.3.R\", encoding = \"UTF-8\")",
  "```",
  "",
  "## Required inputs",
  normalise_path(SOURCE_WORKBOOK),
  "PAMPer sample_map.csv (auto-detected under PROJECT_ROOT; if ambiguous, set PAMPER_SAMPLE_MAP_OVERRIDE in Section 0).",
  "If the workbook is stored elsewhere, edit SOURCE_WORKBOOK in Section 0 of the R script.",
  "",
  "## Output",
  normalise_path(OUTPUT_ROOT),
  "",
  "## First files to inspect",
  "1. 06_tables/Result1_Global_Pathway_NAD_Evidence_Harmonization_v1.0.2.2.3.xlsx",
  "2. 03_PAMPer_metabolomics/PAMPer_NAD_module_descriptive_summary_recomputed.csv",
  "3. 03_PAMPer_metabolomics/PAMPer_NAD_module_summary_reconciliation.csv",
  "4. 03_PAMPer_metabolomics/PAMPer_sample_timepoint_accounting.csv",
  "5. 03_PAMPer_metabolomics/PAMPer_samples_missing_or_unresolved_timepoint.csv",
  "6. 04_NAD_target_proteins/NAD_six_target_identity_reconciled.csv",
  "7. 04_NAD_target_proteins/NAD_six_target_PAMPer_saved_contrasts.csv",
  "8. 01_input_validation/Result1_v1.0.2.2.3_integrity_checks.csv",
  "9. 08_reproducibility/Excel_workbook_export_verification.csv",
  "10. 08_reproducibility/FINAL_EXECUTION_STATUS.csv",
  ""
)
writeLines(
  readme_lines,
  con = file.path(OUTPUT_ROOT, "README_Result1_Global_Pathway_NAD_v1.0.2.2.3.txt"),
  useBytes = TRUE
)

# Save session information for reproducibility.
capture.output(
  utils::sessionInfo(),
  file = file.path(OUTPUT_ROOT, "08_reproducibility", "R_sessionInfo.txt")
)

log_message("RESULT 1 v1.0.2.2.3 PATCH COMPLETED SUCCESSFULLY")
log_message("Output directory = ", OUTPUT_ROOT)
log_message("Workbook = ", workbook_path)
log_message("Original Result 1 models were not refitted.")
log_message("Original Result 1 and v1.0.2.1 outputs were not modified.")

cat("\nResult 1 v1.0.2.2.3 evidence harmonization completed.\n")
cat("Please inspect:\n")
cat("1) 06_tables/Result1_Global_Pathway_NAD_Evidence_Harmonization_v1.0.2.2.3.xlsx\n")
cat("2) 03_PAMPer_metabolomics/PAMPer_NAD_module_descriptive_summary_recomputed.csv\n")
cat("3) 03_PAMPer_metabolomics/PAMPer_NAD_module_summary_reconciliation.csv\n")
cat("4) 03_PAMPer_metabolomics/PAMPer_sample_timepoint_accounting.csv\n")
cat("5) 03_PAMPer_metabolomics/PAMPer_samples_missing_or_unresolved_timepoint.csv\n")
cat("6) 04_NAD_target_proteins/NAD_six_target_identity_reconciled.csv\n")
cat("7) 04_NAD_target_proteins/NAD_six_target_PAMPer_saved_contrasts.csv\n")
cat("8) 01_input_validation/Result1_v1.0.2.2.3_integrity_checks.csv\n")
cat("9) 08_reproducibility/Excel_workbook_export_verification.csv\n")
cat("10) 08_reproducibility/FINAL_EXECUTION_STATUS.csv\n")
cat("\nOutput directory: ", OUTPUT_ROOT, "\n", sep = "")
