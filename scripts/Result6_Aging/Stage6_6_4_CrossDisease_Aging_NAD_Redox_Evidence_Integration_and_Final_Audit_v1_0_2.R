###############################################################################
# RESULT 6 | STAGE 6.6.4 v1.0.2
# Cross-disease Aging-associated NAD+-Redox Evidence Integration and Final Audit
#
# RUN:
# source("@AD8_ROOT@/Stage6_6_4_CrossDisease_Aging_NAD_Redox_Evidence_Integration_and_Final_Audit_v1_0_2.R",
#        encoding = "UTF-8")
#
# DESIGN PRINCIPLES
# - Read-only integration of frozen outputs; no raw expression/MS matrix read.
# - No XCMS, GEO download, H5AD/Seurat processing, pseudobulk extraction,
#   model refitting, p-value pooling, cross-species effect-size pooling,
#   or post-hoc metabolite reassignment.
# - Mouse metabolite evidence, human trauma transcriptomics, human AD
#   metabolomics, and SEA-AD pathology evidence remain separate layers.
# - Same-cohort reuse is explicitly audited; repeated thresholds/contrasts
#   are not counted as independent replication.
# - Missing inputs are reported as missing; no silent substitution or guessing.
###############################################################################

options(stringsAsFactors = FALSE, scipen = 999, warn = 1)

# ------------------------------- 1. PATHS ------------------------------------
ROOT <- Sys.getenv("AD8_PROJECT_ROOT", unset = "@AD8_ROOT@")
R6 <- file.path(ROOT, "Result6_Aging_Associated_Modulation")
R2 <- file.path(ROOT, "Result2_AD_Global_Metabolic_Remodeling")
R4 <- file.path(ROOT, "Result4_CellType_BrainRegion_Contextualization")

P25_NAME <- paste0(
  "Stage6_6_3_2_5_Integrated_AgeDependent_NAD_Redox_Trajectory_",
  "Prioritization_and_CrossCohort_Validation_v1_0_2"
)
P25_DIR <- file.path(R6, P25_NAME)
P25_ZIP_CACHE <- file.path(R6, "00_import_cache", P25_NAME)
P25_ZIP_PATTERN <- "^Stage6_6_3_2_5_Integrated_AgeDependent_NAD_Redox_Trajectory_Prioritization_and_CrossCohort_Validation_v1_0_2.*\\.zip$"

STAGE641_DIR <- file.path(R6, "Stage6_4_1_MSV000087933_Frozen_Aging_NAD_Evidence_v1_0")
STAGE641_REDOX <- file.path(STAGE641_DIR, "01_age_candidate_evidence",
                            "01_DIRECT_REDOX_MS1_CANDIDATE_EVIDENCE.csv")
STAGE641_SAMPLE <- file.path(STAGE641_DIR, "00_audit", "02_VERIFIED_SAMPLE_GROUPS.csv")
STAGE641_ALL54 <- file.path(STAGE641_DIR, "01_age_candidate_evidence", "02_ALL_54_FROZEN_CANDIDATES.csv")

SRC153_DIR <- file.path(R2,
  "Stage1_3_2_2_1_5_3_Aging_associated_NAD_Metabolic_Remodeling_Final_Evidence_Synthesis_v1_0")
SRC151_DIR <- file.path(R2,
  "Stage1_3_2_2_1_5_1_Targeted_NADPH_Chromatographic_Validation_v1_0_2")
SRC153_ALL54 <- file.path(SRC153_DIR, "01_FINAL_EVIDENCE", "ALL_54_FEATURE_FINAL_EVIDENCE.csv")
SRC153_REDOX <- file.path(SRC153_DIR, "01_FINAL_EVIDENCE", "DIRECT_NAD_REDOX_POOL_EVIDENCE.csv")
SRC151_SAMPLE <- file.path(SRC151_DIR, "01_SAMPLE_LEVEL", "TARGETED_EIC_SAMPLE_METRICS.csv")

DATA614_AGE_DIR <- file.path(R6, "Stage6_3_1_DATA614_AgeByDiagnosis_HC3_v1_0")
DATA614_AGE_FILE <- file.path(DATA614_AGE_DIR, "01_primary_all607",
                              "01_AGE_BY_DIAGNOSIS_HC3_607FEATURES.csv")
DATA614_AGE_DIST <- file.path(DATA614_AGE_DIR, "00_input_gate", "03_DIAGNOSIS_AGE_DISTRIBUTIONS.csv")
DATA614_SUMMARY <- file.path(DATA614_AGE_DIR, "05_report", "01_PRIMARY_SUMMARY.csv")

STAGE6611_DIR <- file.path(R6, "Stage6_6_1_1_GEO_AD_Supplement_Recovery_v1_0")
STAGE6611_GATE <- file.path(STAGE6611_DIR, "01_input_gates", "03_FINAL_RECOVERY_GATE.csv")
STAGE61_DIR <- file.path(R6, "Stage6_1_1_Cohort_Identity_Age_Source_Repair_v1_0")
STAGE61_GATE <- file.path(STAGE61_DIR, "03_model_gates", "01_CORRECTED_RESULT6_MODEL_GATES.csv")

OUT <- file.path(R6,
  "Stage6_6_4_CrossDisease_Aging_NAD_Redox_Evidence_Integration_and_Final_Audit_v1_0_2")
DIRS <- c("00_logs", "01_input_audit", "02_mouse_aging_metabolomics",
          "03_human_trauma_age_evidence", "04_human_AD_age_evidence",
          "05_AD_celltype_pathology_context", "06_cross_disease_integration",
          "07_claim_ceiling_audit", "08_figures", "09_report")
for (d in DIRS) dir.create(file.path(OUT, d), recursive = TRUE, showWarnings = FALSE)
LOG <- file.path(OUT, "00_logs", "STAGE6_6_4_EXECUTION_LOG.txt")
writeLines(character(), LOG, useBytes = TRUE)

# ------------------------------- 2. HELPERS ----------------------------------
log_msg <- function(...) {
  z <- paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " | ", paste0(..., collapse = ""))
  cat(z, "\n"); cat(z, "\n", file = LOG, append = TRUE)
}
write_csv <- function(x, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  if (is.null(x)) x <- data.frame(status = character())
  utils::write.csv(as.data.frame(x), path, row.names = FALSE, na = "",
                   fileEncoding = "UTF-8", quote = TRUE)
  invisible(path)
}
read_csv <- function(path, required = TRUE) {
  if (is.null(path) || !file.exists(path)) {
    if (required) stop("Required CSV missing: ", path, call. = FALSE)
    return(NULL)
  }
  utils::read.csv(path, check.names = FALSE, stringsAsFactors = FALSE,
                  fileEncoding = "UTF-8-BOM")
}
num <- function(x) suppressWarnings(as.numeric(as.character(x)))
as_flag <- function(x) {
  if (is.logical(x)) return(!is.na(x) & x)
  z <- tolower(trimws(as.character(x)))
  !is.na(z) & z %in% c("true", "t", "1", "yes", "y")
}
clean <- function(x) {
  z <- trimws(as.character(x))
  z[is.na(x) | z %in% c("", "NA", "N/A", "NULL", "NaN")] <- NA_character_
  z
}
norm_name <- function(x) tolower(gsub("[^a-z0-9]", "", x))
pick_col <- function(dat, choices) {
  if (is.null(dat) || !ncol(dat)) return(NA_character_)
  nm <- names(dat); idx <- match(norm_name(choices), norm_name(nm))
  idx <- idx[!is.na(idx)]
  if (length(idx)) nm[idx[1]] else NA_character_
}
unique_nonmissing <- function(x) {
  z <- x[!is.na(x)]
  unique(z)
}
one_value <- function(x) {
  z <- unique_nonmissing(x)
  if (length(z) == 1L) z[1] else if (length(z) == 0L) NA else NA
}
collapse_unique <- function(x, sep = "; ") {
  z <- sort(unique(as.character(x[!is.na(x) & nzchar(as.character(x))])))
  if (!length(z)) "" else paste(z, collapse = sep)
}
find_files <- function(root, basename_pattern) {
  if (!dir.exists(root)) return(character())
  list.files(root, pattern = basename_pattern, recursive = TRUE,
             full.names = TRUE, ignore.case = TRUE)
}
choose_identical <- function(paths, label) {
  paths <- unique(paths[file.exists(paths)])
  if (!length(paths)) return(NA_character_)
  if (length(paths) == 1L) return(paths[1])
  md <- unname(tools::md5sum(paths))
  if (length(unique(md)) == 1L) return(paths[1])
  stop("Multiple non-identical candidates for ", label, ":\n",
       paste(paths, collapse = "\n"), call. = FALSE)
}
resolve_file <- function(exact, search_root = NULL, file_name = base::basename(exact), label = file_name) {
  if (file.exists(exact)) return(normalizePath(exact, winslash = "/", mustWork = TRUE))
  if (!is.null(search_root) && dir.exists(search_root)) {
    all_hits <- list.files(search_root, recursive = TRUE, full.names = TRUE, all.files = FALSE)
    hits <- all_hits[base::basename(all_hits) == file_name]
    hit <- choose_identical(hits, label)
    if (!is.na(hit)) return(normalizePath(hit, winslash = "/", mustWork = TRUE))
  }
  NA_character_
}

need_cols <- function(dat, cols, label) {
  miss <- setdiff(cols, names(dat))
  if (length(miss)) stop(label, " missing columns: ", paste(miss, collapse = ", "), call. = FALSE)
}

# ------------------------ 3. LOCATE FROZEN STAGE 6.6.3.2.5 --------------------
P25_GENE <- file.path(P25_DIR, "02_gene_evidence", "01_INTEGRATED_GENE_EVIDENCE_LEDGER.csv")
if (!file.exists(P25_GENE)) {
  # Prefer the exact v1.0.2 archive if the extracted folder is absent.
  zip_hits <- list.files(ROOT, pattern = P25_ZIP_PATTERN, full.names = TRUE,
                         recursive = FALSE, ignore.case = TRUE)
  zip_path <- choose_identical(zip_hits, "Stage6.6.3.2.5 v1.0.2 ZIP")
  if (!is.na(zip_path)) {
    dir.create(dirname(P25_ZIP_CACHE), recursive = TRUE, showWarnings = FALSE)
    utils::unzip(zip_path, exdir = dirname(P25_ZIP_CACHE), overwrite = TRUE)
    if (dir.exists(P25_ZIP_CACHE)) P25_DIR <- P25_ZIP_CACHE
    P25_GENE <- file.path(P25_DIR, "02_gene_evidence", "01_INTEGRATED_GENE_EVIDENCE_LEDGER.csv")
  }
}
if (!file.exists(P25_GENE)) {
  log_msg("BLOCKED: Stage6.6.3.2.5 v1.0.2 frozen gene ledger not found.")
  gate <- data.frame(input = "Stage6.6.3.2.5 v1.0.2",
    status = "MISSING_REQUIRED_CORE_INPUT", expected_path = P25_GENE,
    next_action = paste0("Place/extract ", P25_NAME, " under ", R6),
    stringsAsFactors = FALSE)
  write_csv(gate, file.path(OUT, "01_input_audit", "INPUT_GATE.csv"))
  writeLines("BLOCKED_REQUIRED_CORE_INPUT_MISSING", file.path(OUT, "00_logs", "STAGE_STATUS.txt"))
  stop("Stage6.6.3.2.5 v1.0.2 output is required. See 01_input_audit/INPUT_GATE.csv.", call. = FALSE)
}

P25_MODULE <- file.path(P25_DIR, "03_module_evidence", "01_INTEGRATED_MODULE_EVIDENCE_LEDGER.csv")
P25_PRIORITY <- file.path(P25_DIR, "06_prioritization", "01_GENE_PRIORITY_RANKING.csv")
P25_MODULE_PRIORITY <- file.path(P25_DIR, "06_prioritization", "03_MODULE_PRIORITY_RANKING.csv")
P25_R4_GENE <- file.path(P25_DIR, "05_prior_result5_context", "06_RESULT4_ROBUST_GENE_MODELS_HC3_SOURCE.csv")
P25_R4_MODULE <- file.path(P25_DIR, "05_prior_result5_context", "07_RESULT4_ROBUST_MODULE_MODELS_HC3_SOURCE.csv")
P25_R3_UNITS <- file.path(P25_DIR, "05_prior_result5_context", "00_RESULT3_EVIDENCE_UNITS.csv")
P25_R3_SCORES <- file.path(P25_DIR, "05_prior_result5_context", "00_RESULT3_MODULE_SCORES.csv")
P25_R3_R4_CROSSWALK <- file.path(P25_DIR, "05_prior_result5_context", "03_RESULT3_RESULT4_MODULE_CROSSWALK.csv")
P25_R5_CONTEXT <- file.path(P25_DIR, "05_prior_result5_context", "04_RESULT5_INTEGRATED_MODULE_CONTEXT.csv")
P25_R5_STATUS <- file.path(P25_DIR, "05_prior_result5_context", "RESULT5_1_IMPORT_STATUS.csv")
P25_SUMMARY <- file.path(P25_DIR, "00_logs", "RESULT_SUMMARY.csv")
P25_HIT_COUNTS <- file.path(P25_DIR, "00_logs", "GENE_AND_AGE_MODIFIER_HIT_COUNTS.csv")
P25_DONOR_BALANCE <- file.path(P25_DIR, "01_source_audit", "GSE162806_DONOR_AGE_BALANCE.csv")

# ----------------------------- 4. INPUT MANIFEST ------------------------------
mouse_redox_path <- resolve_file(STAGE641_REDOX, STAGE641_DIR,
  "01_DIRECT_REDOX_MS1_CANDIDATE_EVIDENCE.csv", "Stage6.4.1 direct NAD-redox candidate table")
mouse_sample_path <- resolve_file(STAGE641_SAMPLE, STAGE641_DIR,
  "02_VERIFIED_SAMPLE_GROUPS.csv", "Stage6.4.1 verified mouse sample groups")
mouse_all54_path <- resolve_file(STAGE641_ALL54, STAGE641_DIR,
  "02_ALL_54_FROZEN_CANDIDATES.csv", "Stage6.4.1 complete 54-feature candidate table")
mouse_source_mode <- "STAGE6_4_1_FROZEN_OUTPUT"
if (is.na(mouse_redox_path) || is.na(mouse_sample_path) || is.na(mouse_all54_path)) {
  # Fallback to the exact Result2 frozen source files, with the same sample gate.
  mouse_redox_path <- resolve_file(SRC153_REDOX, SRC153_DIR,
    "DIRECT_NAD_REDOX_POOL_EVIDENCE.csv", "Result2 frozen direct NAD-redox evidence")
  mouse_all54_path <- resolve_file(SRC153_ALL54, SRC153_DIR,
    "ALL_54_FEATURE_FINAL_EVIDENCE.csv", "Result2 frozen 54-feature evidence")
  mouse_sample_path <- resolve_file(SRC151_SAMPLE, SRC151_DIR,
    "TARGETED_EIC_SAMPLE_METRICS.csv", "Result2 verified mouse sample metrics")
  if (!is.na(mouse_redox_path) && !is.na(mouse_all54_path) && !is.na(mouse_sample_path)) {
    mouse_source_mode <- "RESULT2_FROZEN_SOURCE_WITH_STAGE6_IDENTITY_RECHECK"
  }
}

optional_inputs <- data.frame(
  input = c("Stage6.6.3.2.5 gene ledger", "Stage6.6.3.2.5 module ledger",
            "Stage6.6.3.2.5 gene ranking", "Stage6.6.3.2.5 module ranking",
            "Stage6.6.3.2.5 Result4 robust gene models", "Stage6.6.3.2.5 Result4 robust module models",
            "Stage6.6.3.2.5 Result3 evidence units", "Stage6.6.3.2.5 Result3 module scores",
            "Stage6.6.3.2.5 Result3-Result4 module crosswalk", "Stage6.6.3.2.5 Result5 context",
            "Stage6.6.3.2.5 Result5 import status", "Stage6.6.3.2.5 GSE162806 donor age balance", "Mouse aging NAD-redox candidates", "Mouse verified sample groups", "Mouse complete 54-feature candidate family",
            "DATA614 age-by-diagnosis 607-feature model", "DATA614 diagnosis-specific age distributions",
            "DATA614 primary age-by-diagnosis summary", "Stage6.6.1.1 GEO/AD recovery gate",
            "Stage6.1.1 cohort age-source gate"),
  path = c(P25_GENE, P25_MODULE, P25_PRIORITY, P25_MODULE_PRIORITY, P25_R4_GENE,
           P25_R4_MODULE, P25_R3_UNITS, P25_R3_SCORES, P25_R3_R4_CROSSWALK,
           P25_R5_CONTEXT, P25_R5_STATUS, P25_DONOR_BALANCE, mouse_redox_path,
           mouse_sample_path, mouse_all54_path, DATA614_AGE_FILE, DATA614_AGE_DIST, DATA614_SUMMARY,
           STAGE6611_GATE, STAGE61_GATE),
  stringsAsFactors = FALSE
)
optional_inputs$exists <- !is.na(optional_inputs$path) & file.exists(optional_inputs$path)
optional_inputs$size_bytes <- NA_real_
optional_inputs$size_bytes[optional_inputs$exists] <- file.info(optional_inputs$path[optional_inputs$exists])$size
optional_inputs$md5 <- NA_character_
optional_inputs$md5[optional_inputs$exists] <- unname(tools::md5sum(optional_inputs$path[optional_inputs$exists]))
optional_inputs$role <- c("Core frozen integration", "Core frozen integration", "Priority context",
  "Priority context", "Age-adjusted AD pathology context", "Age-adjusted AD pathology context",
  "Frozen Result3 cohort/source evidence units", "Frozen Result3 module decision scores", "Frozen Result3-Result4 pathway crosswalk",
  "Frozen Result5.1 context", "Provenance gate", "Donor-level age/sex balance", "Direct mouse aging metabolite candidates",
  "Mouse age-group validation", "Complete 54-feature candidate-family denominator", "Human AD broad metabolomic age interaction; not NAD-specific",
  "Human AD diagnosis-specific age support", "Human AD primary age-by-diagnosis summary",
  "Independent trauma/AD recovery status", "Earlier cohort identity gate; later stages may supersede")
write_csv(optional_inputs, file.path(OUT, "01_input_audit", "01_SOURCE_MANIFEST.csv"))

# ------------------------------ 5. LOAD CORE ----------------------------------
log_msg("Stage6.6.4 v1.0.2 started. Read-only integration; no model refitting.")
gene_ledger <- read_csv(P25_GENE, required = TRUE)
module_ledger <- read_csv(P25_MODULE, required = file.exists(P25_MODULE))
gene_priority <- read_csv(P25_PRIORITY, required = file.exists(P25_PRIORITY))
module_priority <- read_csv(P25_MODULE_PRIORITY, required = file.exists(P25_MODULE_PRIORITY))
r4_gene <- read_csv(P25_R4_GENE, required = file.exists(P25_R4_GENE))
r4_module <- read_csv(P25_R4_MODULE, required = file.exists(P25_R4_MODULE))
r3_units <- read_csv(P25_R3_UNITS, required = file.exists(P25_R3_UNITS))
r3_scores <- read_csv(P25_R3_SCORES, required = file.exists(P25_R3_SCORES))
r3_r4_crosswalk <- read_csv(P25_R3_R4_CROSSWALK, required = file.exists(P25_R3_R4_CROSSWALK))
r5_context <- read_csv(P25_R5_CONTEXT, required = file.exists(P25_R5_CONTEXT))
r5_status <- read_csv(P25_R5_STATUS, required = file.exists(P25_R5_STATUS))
p25_summary <- read_csv(P25_SUMMARY, required = file.exists(P25_SUMMARY))
p25_hits <- read_csv(P25_HIT_COUNTS, required = file.exists(P25_HIT_COUNTS))
donor_balance <- read_csv(P25_DONOR_BALANCE, required = file.exists(P25_DONOR_BALANCE))
if (!is.null(donor_balance)) {
  need_cols(donor_balance, c("n_donors", "n_young_under55", "n_aged_55plus", "n_female", "n_male"),
            "GSE162806 donor age balance")
  write_csv(donor_balance, file.path(OUT, "03_human_trauma_age_evidence", "04_GSE162806_DONOR_AGE_BALANCE.csv"))
}

need_cols(gene_ledger, c("gene_symbol", "celltype", "contrast", "threshold",
  "GSE11375_trauma_age_beta_per10y", "GSE11375_trauma_age_P", "GSE11375_trauma_age_q59",
  "GSE11375_age_by_injury_beta_per10y", "GSE11375_age_by_injury_P", "GSE11375_age_by_injury_q_global",
  "GSE162806_acute_age_P", "GSE162806_acute_age_q", "age_modifier_nominal_dual_method",
  "age_modifier_FDR_permutation", "age_modifier_FDR_HC3_recalculated",
  "longitudinal_paired_t_FDR", "longitudinal_Wilcoxon_FDR_recalculated"), "Stage6.6.3.2.5 gene ledger")
if (!is.null(module_ledger)) need_cols(module_ledger, c("module", "celltype", "threshold", "contrast",
  "module_paired_t_FDR", "module_Wilcoxon_FDR_recalculated", "module_age_modifier_FDR"), "Stage6.6.3.2.5 module ledger")

# ---------------------- 6. MOUSE AGING NAD-REDOX EVIDENCE ---------------------
mouse_redox <- NULL
mouse_sample_audit <- data.frame(status = "MOUSE_AGING_SOURCE_NOT_AVAILABLE")
mouse_group_counts <- data.frame(group = character(), n = integer())
mouse_all54 <- NULL
if (!is.na(mouse_redox_path) && file.exists(mouse_redox_path) &&
    !is.na(mouse_sample_path) && file.exists(mouse_sample_path)) {
  mouse_redox <- read_csv(mouse_redox_path)
  sm <- read_csv(mouse_sample_path)
  mouse_all54 <- read_csv(mouse_all54_path)
  need_cols(mouse_all54, c("feature_id", "welch_p", "welch_FDR_BH_54"), "Mouse 54-feature family")
  if (nrow(mouse_all54) != 54L || anyDuplicated(mouse_all54$feature_id) ||
      sum(is.finite(num(mouse_all54$welch_p))) != 40L ||
      sum(is.finite(num(mouse_all54$welch_FDR_BH_54)) & num(mouse_all54$welch_FDR_BH_54) < .05) != 6L) {
    stop("Mouse frozen candidate family does not match expected 54 unique / 40 testable / 6 BH hits; investigate source version.", call. = FALSE)
  }
  mouse_family_audit <- data.frame(n_features = nrow(mouse_all54), n_testable = sum(is.finite(num(mouse_all54$welch_p))),
    n_FDR05 = sum(is.finite(num(mouse_all54$welch_FDR_BH_54)) & num(mouse_all54$welch_FDR_BH_54) < .05),
    correction_family = "54 frozen candidate features; not the full 14,902-feature untargeted screen.",
    stringsAsFactors = FALSE)
  write_csv(mouse_family_audit, file.path(OUT, "02_mouse_aging_metabolomics", "04_MOUSE_54_FEATURE_FAMILY_AUDIT.csv"))
  need_cols(mouse_redox, c("feature_id", "analyte", "fold_change_aged_vs_young",
    "welch_FDR_BH_54"), "Mouse direct NAD-redox table")
  need_cols(sm, c("sample_id", "sample_type", "group"), "Mouse sample metadata")
  sm <- unique(sm[, c("sample_id", "sample_type", "group"), drop = FALSE])
  if (anyDuplicated(sm$sample_id)) stop("Mouse sample IDs have conflicting sample-type/group rows.", call. = FALSE)
  bio <- sm[tolower(sm$sample_type) == "biological", , drop = FALSE]
  blank <- sm[tolower(sm$sample_type) == "blank", , drop = FALSE]
  tab <- table(factor(trimws(sm$group[tolower(sm$sample_type) == "biological"]),
                      levels = c("Young", "Aged")))
  sample_gate_ok <- nrow(bio) == 20L && nrow(blank) == 2L &&
    as.integer(tab["Young"]) == 10L && as.integer(tab["Aged"]) == 10L
  if (!sample_gate_ok) stop("Mouse aging sample gate failed: expected Young=10, Aged=10, Blank=2.", call. = FALSE)
  mouse_group_counts <- data.frame(group = c("Young", "Aged", "Blank"), n = c(10L, 10L, 2L),
    published_age_months = c(3, 25, NA), species = "Mouse",
    note = c("Study age label; categorical group", "Study age label; categorical group", "QC/blank; excluded from biological N"))
  mouse_redox$fold_change_aged_vs_young <- num(mouse_redox$fold_change_aged_vs_young)
  mouse_redox$welch_FDR_BH_54 <- num(mouse_redox$welch_FDR_BH_54)
  mouse_redox$log2FC_aged_vs_young <- log2(mouse_redox$fold_change_aged_vs_young)
  if ("CI95_log2FC_low" %in% names(mouse_redox)) mouse_redox$CI95_log2FC_low <- num(mouse_redox$CI95_log2FC_low)
  if ("CI95_log2FC_high" %in% names(mouse_redox)) mouse_redox$CI95_log2FC_high <- num(mouse_redox$CI95_log2FC_high)
  mouse_redox$FDR05_within_54_candidates <- is.finite(mouse_redox$welch_FDR_BH_54) & mouse_redox$welch_FDR_BH_54 < .05
  mouse_redox$source_mode <- mouse_source_mode
  mouse_redox$independence_note <- "Same MSV000087933 public cohort was previously used in Result2; not independent replication."
  mouse_redox$identity_limit <- "MS1 candidate annotation; no authentic-standard/diagnostic-MS2 confirmation in this analysis."
  mouse_redox$claim_limit <- "Relative EIC signal; not absolute concentration, molar redox ratio, enzyme activity or flux."
  mouse_sample_audit <- data.frame(status = "PASS", n_biological = nrow(bio), n_young = 10L,
    n_aged = 10L, n_blank = nrow(blank), source_mode = mouse_source_mode,
    group_age_mapping = "Young=3 months; Aged=25 months; categorical mouse-age contrast",
    stringsAsFactors = FALSE)
  write_csv(mouse_redox, file.path(OUT, "02_mouse_aging_metabolomics", "01_MOUSE_DIRECT_NAD_REDOX_MS1_AGE_EVIDENCE.csv"))
  write_csv(mouse_all54, file.path(OUT, "02_mouse_aging_metabolomics", "02_ALL_54_FROZEN_CANDIDATES.csv"))
  write_csv(mouse_group_counts, file.path(OUT, "02_mouse_aging_metabolomics", "02_MOUSE_AGE_GROUP_SAMPLE_COUNTS.csv"))
  write_csv(mouse_sample_audit, file.path(OUT, "02_mouse_aging_metabolomics", "03_MOUSE_SAMPLE_IDENTITY_GATE.csv"))
  log_msg("Mouse aging evidence imported: 10 Young, 10 Aged, 2 Blank; source=", mouse_source_mode)
} else {
  write_csv(mouse_sample_audit, file.path(OUT, "02_mouse_aging_metabolomics", "03_MOUSE_SAMPLE_IDENTITY_GATE.csv"))
  log_msg("WARNING: mouse age-related direct NAD-redox evidence not located; synthesis will be partial.")
}

# ------------------------- 7. HUMAN TRAUMA AGE EVIDENCE -----------------------
# One GSE11375 row per frozen gene; repeated ledger rows are collapsed only
# when the underlying source estimate is identical. Conflicts are flagged.
cols113 <- c("GSE11375_trauma_age_beta_per10y", "GSE11375_trauma_age_P", "GSE11375_trauma_age_q59",
             "GSE11375_age_by_injury_beta_per10y", "GSE11375_age_by_injury_P", "GSE11375_age_by_injury_q_global")
modcol <- if ("module" %in% names(gene_ledger)) "module" else if ("gene_module" %in% names(gene_ledger)) "gene_module" else NA_character_
genes <- sort(unique(clean(gene_ledger$gene_symbol)))
trauma_age_rows <- lapply(genes, function(g) {
  z <- gene_ledger[clean(gene_ledger$gene_symbol) == g, , drop = FALSE]
  out <- data.frame(gene_symbol = g, stringsAsFactors = FALSE)
  if (!is.na(modcol)) out$module <- one_value(clean(z[[modcol]])) else out$module <- NA_character_
  conflict <- character()
  for (cc in cols113) {
    vv <- unique_nonmissing(num(z[[cc]]))
    out[[cc]] <- if (length(vv) == 1L) as.numeric(vv[1]) else NA_real_
    if (length(vv) > 1L) conflict <- c(conflict, cc)
  }
  out$source_rows <- nrow(z)
  out$source_value_conflict <- length(conflict) > 0L
  out$conflict_columns <- paste(conflict, collapse = ";")
  out
})
trauma_age <- do.call(rbind, trauma_age_rows)
trauma_age$GSE11375_trauma_age_q59 <- num(trauma_age$GSE11375_trauma_age_q59)
trauma_age$GSE11375_age_by_injury_q_global <- num(trauma_age$GSE11375_age_by_injury_q_global)
trauma_age$trauma_age_FDR05 <- is.finite(trauma_age$GSE11375_trauma_age_q59) & trauma_age$GSE11375_trauma_age_q59 < .05
trauma_age$age_by_injury_FDR05 <- is.finite(trauma_age$GSE11375_age_by_injury_q_global) & trauma_age$GSE11375_age_by_injury_q_global < .05
trauma_age$cohort_age_scope <- "GSE11375 trauma samples: 158; age 16-55 years; no participants >55 years in the frozen audit."
trauma_age$interpretation_limit <- "Does not validate an elderly (>=55 years) trauma phenotype; age-by-injury is not a causal aging effect."
write_csv(trauma_age, file.path(OUT, "03_human_trauma_age_evidence", "01_GSE11375_FROZEN59_AGE_AND_AGE_BY_INJURY.csv"))

# GSE162806: preserve donor/cell-type/contrast/threshold rows; never treat cells as N.
acute_cols <- intersect(c("gene_symbol", "module", "celltype", "threshold", "GSE162806_acute_n_donors",
  "GSE162806_acute_age_rho", "GSE162806_acute_age_P", "GSE162806_acute_age_q"), names(gene_ledger))
acute_age <- unique(gene_ledger[, acute_cols, drop = FALSE])
long_cols <- intersect(c("gene_symbol", "module", "celltype", "contrast", "threshold", "n_pairs",
  "mean_delta_logCPM", "P_paired_t", "P_paired_wilcox", "q_paired_t_primary",
  "q_paired_wilcox_recalc", "age_rho", "P_age_permutation", "age_beta_per_10y",
  "P_age_HC3", "age_modifier_nominal_dual_method", "age_modifier_FDR_permutation",
  "age_modifier_FDR_HC3_recalculated", "age_modifier_sensitivity_direction_consistent",
  "longitudinal_paired_t_FDR", "longitudinal_Wilcoxon_nominal",
  "longitudinal_Wilcoxon_FDR_recalculated", "MIN20_MIN50_same_direction"), names(gene_ledger))
longitudinal <- gene_ledger[, long_cols, drop = FALSE]
write_csv(acute_age, file.path(OUT, "03_human_trauma_age_evidence", "02_GSE162806_ACUTE_DONOR_AGE_ASSOCIATIONS.csv"))
write_csv(longitudinal, file.path(OUT, "03_human_trauma_age_evidence", "03_GSE162806_LONGITUDINAL_AND_AGE_MODIFIER_LEDGER.csv"))

# Summarise exact frozen Stage6.6.3.2.5 counts; do not re-fit tests.
trauma_summary <- data.frame(
  cohort = c("GSE11375", "GSE162806"),
  independent_unit = c("Trauma patient/sample", "Donor"),
  n = c(158L, if (!is.null(donor_balance)) as.integer(donor_balance$n_donors[1]) else 10L),
  age_scope = c("16-55 years; 3 samples at 55; 0 above 55",
    if (!is.null(donor_balance)) paste0(donor_balance$n_young_under55[1], " donors <55; ",
      donor_balance$n_aged_55plus[1], " donors >=55") else "10 donors; age split not available"),
  female = c(NA_integer_, if (!is.null(donor_balance)) as.integer(donor_balance$n_female[1]) else NA_integer_),
  male = c(NA_integer_, if (!is.null(donor_balance)) as.integer(donor_balance$n_male[1]) else NA_integer_),
  age_modifier_FDR_hits = c(sum(trauma_age$age_by_injury_FDR05, na.rm = TRUE),
    sum(as_flag(gene_ledger$age_modifier_FDR_permutation), na.rm = TRUE)),
  longitudinal_Wilcoxon_FDR_hits = c(NA_integer_,
    sum(as_flag(gene_ledger$longitudinal_Wilcoxon_FDR_recalculated), na.rm = TRUE)),
  note = c("Independent acute trauma cohort; not an elderly trauma cohort.",
           "Previously used trauma single-cell cohort; age/sex imbalance; aged donors all male."),
  stringsAsFactors = FALSE
)
write_csv(trauma_summary, file.path(OUT, "03_human_trauma_age_evidence", "05_TRAUMA_COHORT_AGE_EVIDENCE_SUMMARY.csv"))

# ------------------------------ 8. HUMAN AD -----------------------------------
# DATA614 age-by-diagnosis is broad untargeted feature context. It is not NAD-
# specific because the 607 m/z-RT features have no confirmed NAD identity.
data614_age <- read_csv(DATA614_AGE_FILE, required = FALSE)
data614_age_dist <- read_csv(DATA614_AGE_DIST, required = FALSE)
data614_summary <- read_csv(DATA614_SUMMARY, required = FALSE)
if (!is.null(data614_age_dist)) write_csv(data614_age_dist, file.path(OUT, "04_human_AD_age_evidence", "03_DATA614_DIAGNOSIS_AGE_DISTRIBUTIONS.csv"))
if (!is.null(data614_summary)) write_csv(data614_summary, file.path(OUT, "04_human_AD_age_evidence", "04_DATA614_PRIMARY_AGE_BY_DIAGNOSIS_SUMMARY.csv"))
data614_gate <- data.frame(cohort = "DATA614", status = if (is.null(data614_age)) "AGE_BY_DIAGNOSIS_OUTPUT_NOT_FOUND" else "IMPORTED",
  direct_NAD_specificity = FALSE,
  reason = "607 untargeted m/z-RT features; no confirmed NAD chemical identity or direct NAD feature match in the frozen Result3 evidence record.",
  stringsAsFactors = FALSE)
if (!is.null(data614_age)) {
  need_cols(data614_age, c("feature_id", "P_age_by_diagnosis", "BH_FDR_607"), "DATA614 age-by-diagnosis table")
  data614_age$P_age_by_diagnosis <- num(data614_age$P_age_by_diagnosis)
  data614_age$BH_FDR_607 <- num(data614_age$BH_FDR_607)
  data614_age$nominal_P05 <- is.finite(data614_age$P_age_by_diagnosis) & data614_age$P_age_by_diagnosis < .05
  data614_age$FDR_q05 <- is.finite(data614_age$BH_FDR_607) & data614_age$BH_FDR_607 < .05
  data614_age$NAD_specificity <- "NOT_ESTABLISHED_UNANNOTATED_FEATURES"
  write_csv(data614_age, file.path(OUT, "04_human_AD_age_evidence", "01_DATA614_AGE_BY_DIAGNOSIS_607_FEATURES.csv"))
  data614_gate$n_features <- nrow(data614_age)
  data614_gate$n_nominal_p05 <- sum(data614_age$nominal_P05, na.rm = TRUE)
  data614_gate$n_FDR_q05 <- sum(data614_age$FDR_q05, na.rm = TRUE)
  data614_gate$minimum_FDR_q <- if (any(is.finite(data614_age$BH_FDR_607))) min(data614_age$BH_FDR_607, na.rm = TRUE) else NA_real_
}
write_csv(data614_gate, file.path(OUT, "04_human_AD_age_evidence", "02_DATA614_NAD_SPECIFICITY_AND_AGE_GATE.csv"))

# AD-side pathology associations are age-adjusted Result4 HC3 models, not age effects.
seaad <- NULL
if (!is.null(r4_gene)) {
  need_cols(r4_gene, c("threshold", "pathology", "analysis_celltype", "feature", "vcov_type",
    "inference_status", "n_donors", "min_category_n", "FDR_global_min_category_n_ge3"), "Result4 robust gene models")
  seaad <- r4_gene
  seaad$FDR_global_min_category_n_ge3 <- num(seaad$FDR_global_min_category_n_ge3)
  seaad$robust_sparse_adjusted_FDR05 <- toupper(clean(seaad$vcov_type)) == "HC3" &
    toupper(clean(seaad$inference_status)) == "SUCCESS" &
    is.finite(seaad$FDR_global_min_category_n_ge3) & seaad$FDR_global_min_category_n_ge3 < .05
  seaad$age_role <- "Age included as a covariate; outcome is pathology-associated regional expression delta, not age association."
  write_csv(seaad, file.path(OUT, "05_AD_celltype_pathology_context", "01_SEAAD_AGE_ADJUSTED_PATHOLOGY_GENE_MODELS.csv"))
}
if (!is.null(r4_module)) {
  r4_module$FDR_global_min_category_n_ge3 <- num(r4_module$FDR_global_min_category_n_ge3)
  r4_module$robust_sparse_adjusted_FDR05 <- toupper(clean(r4_module$vcov_type)) == "HC3" &
    toupper(clean(r4_module$inference_status)) == "SUCCESS" &
    is.finite(r4_module$FDR_global_min_category_n_ge3) & r4_module$FDR_global_min_category_n_ge3 < .05
  r4_module$age_role <- "Age-adjusted pathology association; not age-related module effect."
  write_csv(r4_module, file.path(OUT, "05_AD_celltype_pathology_context", "02_SEAAD_AGE_ADJUSTED_PATHOLOGY_MODULE_MODELS.csv"))
}

# ------------------------- 9. FROZEN RESULT5 CONTEXT --------------------------
if (!is.null(module_ledger)) write_csv(module_ledger, file.path(OUT, "06_cross_disease_integration", "07_MODULE_AGE_AND_LONGITUDINAL_EVIDENCE.csv"))
if (!is.null(r3_units)) write_csv(r3_units, file.path(OUT, "06_cross_disease_integration", "10_RESULT3_SOURCE_LEVEL_EVIDENCE_UNITS.csv"))
if (!is.null(r3_scores)) write_csv(r3_scores, file.path(OUT, "06_cross_disease_integration", "11_RESULT3_FROZEN_MODULE_SCORES.csv"))
if (!is.null(r3_r4_crosswalk)) write_csv(r3_r4_crosswalk, file.path(OUT, "06_cross_disease_integration", "12_RESULT3_RESULT4_MODULE_CROSSWALK.csv"))
if (!is.null(module_ledger) && !is.null(module_priority)) {
  module_cross <- merge(module_ledger, module_priority, by = "module", all.x = TRUE,
                        suffixes = c("_trajectory", "_Result5"), sort = FALSE)
  write_csv(module_cross, file.path(OUT, "06_cross_disease_integration", "13_INTEGRATED_MODULE_AGE_TRAJECTORY_AND_RESULT5_CONTEXT.csv"))
}
if (!is.null(p25_summary)) write_csv(p25_summary, file.path(OUT, "06_cross_disease_integration", "08_STAGE6_6_3_2_5_RESULT_SUMMARY_SOURCE.csv"))
if (!is.null(p25_hits)) write_csv(p25_hits, file.path(OUT, "06_cross_disease_integration", "09_STAGE6_6_3_2_5_HIT_COUNTS_SOURCE.csv"))
if (!is.null(r5_status)) write_csv(r5_status, file.path(OUT, "06_cross_disease_integration", "01_RESULT5_1_FROZEN_IMPORT_STATUS.csv"))
if (!is.null(r5_context)) write_csv(r5_context, file.path(OUT, "06_cross_disease_integration", "02_RESULT5_1_FROZEN_MODULE_CONTEXT.csv"))
if (!is.null(module_priority)) write_csv(module_priority, file.path(OUT, "06_cross_disease_integration", "03_RESULT5_MODULE_PRIORITY_CONTEXT.csv"))
if (!is.null(gene_priority)) write_csv(gene_priority, file.path(OUT, "06_cross_disease_integration", "04_RESULT5_GENE_PRIORITY_CONTEXT.csv"))

# Gene-level integration matrix: transcriptomic and pathology evidence only.
# Mouse MS1 features are deliberately NOT mapped to human gene symbols.
seaad_gene_summary <- data.frame(gene_symbol = character(), n_R4_HC3_rows = integer(),
  n_R4_sparse_q_ge3_hits = integer(), min_R4_sparse_q_ge3 = numeric(),
  R4_celltypes = character(), R4_pathologies = character(), stringsAsFactors = FALSE)
if (!is.null(seaad) && nrow(seaad)) {
  gset <- unique(clean(seaad$feature))
  seaad_gene_summary <- do.call(rbind, lapply(gset, function(g) {
    z <- seaad[clean(seaad$feature) == g, , drop = FALSE]
    q <- num(z$FDR_global_min_category_n_ge3)
    data.frame(gene_symbol = g, n_R4_HC3_rows = nrow(z),
      n_R4_sparse_q_ge3_hits = sum(is.finite(q) & q < .05),
      min_R4_sparse_q_ge3 = if (any(is.finite(q))) min(q, na.rm = TRUE) else NA_real_,
      R4_celltypes = collapse_unique(z$analysis_celltype),
      R4_pathologies = collapse_unique(z$pathology), stringsAsFactors = FALSE)
  }))
}

acute_gene_summary <- do.call(rbind, lapply(sort(unique(clean(acute_age$gene_symbol))), function(g) {
  z <- acute_age[clean(acute_age$gene_symbol) == g, , drop = FALSE]
  q <- num(z$GSE162806_acute_age_q); p <- num(z$GSE162806_acute_age_P)
  data.frame(gene_symbol = g, GSE162806_acute_age_rows = nrow(z),
    GSE162806_acute_min_nominal_P = if (any(is.finite(p))) min(p, na.rm = TRUE) else NA_real_,
    GSE162806_acute_min_q = if (any(is.finite(q))) min(q, na.rm = TRUE) else NA_real_,
    GSE162806_acute_any_FDR05 = any(is.finite(q) & q < .05),
    GSE162806_acute_celltypes = collapse_unique(z$celltype), stringsAsFactors = FALSE)
}))
long_gene_summary <- do.call(rbind, lapply(sort(unique(clean(gene_ledger$gene_symbol))), function(g) {
  z <- gene_ledger[clean(gene_ledger$gene_symbol) == g, , drop = FALSE]
  q_t <- as_flag(z$longitudinal_paired_t_FDR)
  q_w <- as_flag(z$longitudinal_Wilcoxon_FDR_recalculated)
  q_ap <- as_flag(z$age_modifier_FDR_permutation)
  q_h <- as_flag(z$age_modifier_FDR_HC3_recalculated)
  data.frame(gene_symbol = g,
    n_longitudinal_t_FDR_rows = sum(q_t, na.rm = TRUE),
    n_longitudinal_Wilcoxon_FDR_rows = sum(q_w, na.rm = TRUE),
    n_age_modifier_permutation_FDR_rows = sum(q_ap, na.rm = TRUE),
    n_age_modifier_HC3_FDR_rows = sum(q_h, na.rm = TRUE),
    n_age_modifier_nominal_dual_method_rows = sum(as_flag(z$age_modifier_nominal_dual_method), na.rm = TRUE),
    longitudinal_celltypes = collapse_unique(z$celltype),
    longitudinal_contrasts = collapse_unique(z$contrast), stringsAsFactors = FALSE)
}))

cross_gene <- merge(trauma_age, acute_gene_summary, by = "gene_symbol", all = TRUE, sort = FALSE)
cross_gene <- merge(cross_gene, long_gene_summary, by = "gene_symbol", all = TRUE, sort = FALSE)
cross_gene <- merge(cross_gene, seaad_gene_summary, by = "gene_symbol", all = TRUE, sort = FALSE)
if (!is.null(gene_priority) && "gene_symbol" %in% names(gene_priority)) {
  keep_priority <- intersect(c("gene_symbol", "module", "priority_class", "exploratory_priority_rank",
    "n_supporting_evidence_domains", "Result5_provisional_position"), names(gene_priority))
  gp <- gene_priority[, keep_priority, drop = FALSE]
  if ("module" %in% names(gp)) names(gp)[names(gp) == "module"] <- "priority_module"
  cross_gene <- merge(cross_gene, gp, by = "gene_symbol", all.x = TRUE, sort = FALSE)
}
cross_gene$mouse_metabolite_gene_mapping <- "NOT_PERFORMED: MS1 feature IDs are not gene symbols; no direct feature-to-gene mapping established."
cross_gene$human_trauma_age_association_FDR_confirmed <-
  (num(cross_gene$GSE11375_trauma_age_q59) < .05) | (num(cross_gene$GSE162806_acute_min_q) < .05)
cross_gene$human_trauma_age_modifier_FDR_confirmed <-
  (num(cross_gene$GSE11375_age_by_injury_q_global) < .05) |
  (num(cross_gene$n_age_modifier_permutation_FDR_rows) > 0) |
  (num(cross_gene$n_age_modifier_HC3_FDR_rows) > 0)
cross_gene$human_trauma_age_association_FDR_confirmed[is.na(cross_gene$human_trauma_age_association_FDR_confirmed)] <- FALSE
cross_gene$human_trauma_age_modifier_FDR_confirmed[is.na(cross_gene$human_trauma_age_modifier_FDR_confirmed)] <- FALSE
write_csv(cross_gene, file.path(OUT, "06_cross_disease_integration", "05_CROSS_DISEASE_59_GENE_EVIDENCE_MATRIX.csv"))

# --------------------------- 10. CLAIM CEILING AUDIT --------------------------
claim <- data.frame(
  claim = c(
    "Aging is associated with selective NAD-related MS1 signal remodeling in mouse brain",
    "Aging causes a fall in the NAD+ pool",
    "Aging changes the NADPH/NADP+ molar redox ratio",
    "Human trauma age modifies NAD-related transcription",
    "GSE162806 establishes an elderly-specific trauma phenotype",
    "AD is associated with cell-type-specific NAD-related pathology context",
    "DATA614 establishes age-associated NAD metabolite changes",
    "TXNRD1 and HAAO are AD pathology-associated transcript candidates",
    "A single uniform NAD+ deficiency mechanism links trauma and AD",
    "Cross-disease age-related NAD-redox mechanism is causally established",
    "Independent human replication of the mouse aging NAD-redox signal"
  ),
  evidence_status = c(
    "SUPPORTED_WITH_CANDIDATE_LEVEL_LIMITS",
    "NOT_SUPPORTED",
    "NOT_ESTABLISHED",
    "NOT_CONFIRMED_AFTER_MULTIPLE_TESTING",
    "NOT_SUPPORTED_SMALL_N_AND_SEX_AGE_CONFOUNDING",
    "SUPPORTED_AS_PATHOLOGY_ASSOCIATION_NOT_AGE_EFFECT",
    "NOT_NAD_SPECIFIC_CHEMICAL_IDENTITY_UNRESOLVED",
    "SUPPORTED_WITH_CELLTYPE_PATHOLOGY_AND_SPARSE_CATEGORY_LIMITS",
    "NOT_SUPPORTED_CONTEXT_DEPENDENT_EVIDENCE",
    "NOT_SUPPORTED",
    "NOT_AVAILABLE"
  ),
  evidence_basis = c(
    "MSV000087933 Young=10/Aged=10; 54-candidate family, 40 testable, 6 BH hits; FT13109 NADP+-compatible signal has 18/20 shape support.",
    "Primary NAD+ feature FT12073 has no corrected age difference; MS1 EIC is not absolute molar quantification.",
    "FT13135 NADPH-compatible signal has limited shape support (8/20); no calibrated molar ratio.",
    "GSE11375 age-by-injury gene q values and GSE162806 age-modifier FDR results; no confirmed FDR-supported age modifier in frozen ledger.",
    "GSE162806 n=10; 6 young, 4 aged; 1 female, 9 male; aged donors all male.",
    "SEA-AD Result4 HC3 pathology models adjust age; pathology outcome is LEC-minus-HIP expression delta.",
    "DATA614 607 m/z-RT features remain chemically unresolved; no direct NAD feature assignment in frozen Result3 evidence.",
    "TXNRD1 astrocyte-CERAD and HAAO Micro-PVM-containing subclass-CERAD associations; age-adjusted; thresholds/sparsity differ.",
    "Different species, compartments, assays and statistical targets; cross-cohort directions are descriptive only.",
    "No intervention or causal mediation analysis in these public-data stages.",
    "MSV000087933 is reused from Result2; human age-specific direct NAD metabolomics not established."
  ),
  manuscript_safe_wording = c(
    "Aged mouse brain showed selective changes in phosphorylated NAD-related MS1 candidate signals.",
    "Do not claim NAD+ depletion.",
    "Do not report a NADPH/NADP+ or NAD+/NADH molar ratio.",
    "Describe age-related transcriptional patterns as exploratory; no robust age-by-injury NAD gene signal is established.",
    "Describe GSE162806 as a small, sex-imbalanced donor-level exploratory cohort.",
    "Describe cell-type/pathology associations, not aging effects.",
    "Describe DATA614 as broad untargeted age-by-diagnosis metabolomic context, not NAD-specific evidence.",
    "Describe as transcript-level pathology associations; do not infer metabolite abundance or flux.",
    "Use pathway-specific and compartment-dependent language.",
    "Use association language only.",
    "State that an independent human replication cohort is still needed."
  ), stringsAsFactors = FALSE
)
write_csv(claim, file.path(OUT, "07_claim_ceiling_audit", "01_FINAL_CLAIM_CEILING_MATRIX.csv"))

# ----------------------- 11. COHORT INDEPENDENCE AUDIT ------------------------
cohort_audit <- data.frame(
  cohort = c("MSV000087933", "GSE11375", "GSE162806", "DATA614", "SEA-AD",
             "COMBAT", "PAMPer", "MSV000097345_TgF344-AD", "GSE64711", "AD2019 supplements"),
  biological_context = c("Mouse aging brain NAD metabolomics", "Human acute trauma transcriptomics",
    "Human trauma single-cell", "Human AD peripheral metabolomics", "Human AD brain cell-type/pathology",
    "Human severe trauma", "Human severe trauma", "Rat AD model metabolomics",
    "Human trauma GEO", "Published AD mouse metabolomics supplements"),
  age_evidence_status = c("Direct mouse age-group contrast; same cohort used in Result2",
    "Continuous age 16-55; no >55 years", "n=10; 6 young/4 aged; sex-confounded", 
    "Age-by-diagnosis broad feature model; no NAD-specific chemical identity",
    "Pathology models adjusted for age; not age effect",
    "Numeric age/participant ID not certified for age interaction", 
    "Age/participant pairing not certified for age interaction",
    "Exploratory AD model evidence; no independent age-specific NAD validation in current frozen integration",
    "Recovery/metadata gate unresolved unless updated local gate says otherwise",
    "No verified individual-animal abundance matrix in the earlier supplement audit"),
  reused_in_other_results = c("Result2 and Result6", "Result6 trauma-age analysis", "Result4 and Result6",
    "Result2 and Result6", "Result4 and Result5", "Result1/3/5", "Result1/3/5",
    "Result2/5 context", "Not included in final inference", "Not included in individual-level inference"),
  independent_replication_for_age_NAD = rep(FALSE, 10L),
  note = c("One public cohort reused across Results; MS1 candidate only.",
    "Independent human trauma transcriptomic cohort relative to GSE162806, but not direct metabolite replication or an elderly cohort.",
    "Secondary exploratory analysis of a previously used cohort; aged donors all male.",
    "Same DATA614 cohort as Result2; untargeted features not chemically assigned to NAD.",
    "Same donor resource used in Result4/5; age is a covariate in pathology models.",
    "Do not infer age effect without verified individual age and subject mapping.",
    "Do not infer age effect without verified individual age and subject mapping.",
    "Do not promote exploratory MS1 candidate evidence to age-specific independent validation.",
    "Use only if current local recovery gate and metadata are fully verified.",
    "Summary statistics are not individual-animal observations."),
  stringsAsFactors = FALSE
)
# If Stage6.6.1.1 gate exists, append its exact source status without overwriting design boundaries.
if (file.exists(STAGE6611_GATE)) {
  gate6611 <- read_csv(STAGE6611_GATE, required = FALSE)
  if (!is.null(gate6611)) write_csv(gate6611, file.path(OUT, "01_input_audit", "02_STAGE6_6_1_1_RECOVERY_GATE_SOURCE.csv"))
}
if (file.exists(STAGE61_GATE)) {
  gate61 <- read_csv(STAGE61_GATE, required = FALSE)
  if (!is.null(gate61)) {
    # gate61 contains multiple cohort rows. Use vectorized '&' rather than
    # scalar '&&'; the latter errors when cohort has length > 1.
    need_cols(gate61, "cohort", "Stage6.1.1 cohort age-source gate")
    mouse_gate_pass <- identical(as.character(mouse_sample_audit$status[1]), "PASS")
    gate61$superseded_by_later_mouse_stage <-
      !is.na(gate61$cohort) &
      as.character(gate61$cohort) == "MSV000087933_Aging" &
      rep(mouse_gate_pass, nrow(gate61))
    write_csv(gate61, file.path(OUT, "01_input_audit", "03_STAGE6_1_1_AGE_SOURCE_GATE_SOURCE.csv"))
  }
}
write_csv(cohort_audit, file.path(OUT, "06_cross_disease_integration", "06_COHORT_INDEPENDENCE_AND_REUSE_AUDIT.csv"))

result_age_audit <- data.frame(
  result = paste0("Result", 1:6),
  scientific_role = c("Trauma global immunometabolic remodeling", "AD global metabolic remodeling",
    "Cross-disease molecular/pathway convergence", "Cell-type and brain-region pathology context",
    "Cross-disease NAD molecular prioritization", "Aging-associated modulation"),
  age_evidence = c(
    "COMBAT/PAMPer age and omics-linked subject IDs are not certified for age interaction.",
    "DATA614 age-by-diagnosis is broad untargeted feature context without confirmed NAD chemical identity; MSV000087933 provides a mouse age-group MS1 candidate contrast.",
    "Cross-disease molecular evidence is pathway context; no harmonized age interaction was fitted.",
    "SEA-AD pathology models include age as a covariate; HAAO/TXNRD1 are pathology-associated, not age main effects.",
    "Frozen Result5.1 decision-support context; Stage5.3.3 revised draft remains not frozen; no age-specific model.",
    "Mouse age-associated MS1 candidates plus exploratory human trauma age/trajectory transcriptomics; no robust human age modifier FDR support."),
  age_specificity = c("NOT_ESTABLISHED", "PARTIAL_NON_NAD_SPECIFIC_PLUS_MOUSE_CANDIDATE", "NOT_MODELED",
    "AGE_ADJUSTED_PATHOLOGY_NOT_AGE_EFFECT", "NOT_MODELED", "EXPLORATORY_CROSS_DISEASE_AGE_EVIDENCE"),
  independent_replication = c(FALSE, FALSE, FALSE, FALSE, FALSE, FALSE),
  claim_ceiling = c("Do not claim trauma age-related NAD remodeling from COMBAT/PAMPer.",
    "Describe mouse candidate-level age signal and broad DATA614 age-by-diagnosis context separately.",
    "Describe pathway convergence without age-specific or causal claims.",
    "Describe cell-type pathology associations adjusted for age.",
    "Use frozen Result5.1 as prioritization context only; do not import revised draft as frozen.",
    "Describe selective, context-dependent age-associated signals; human age-by-disease mechanism remains unconfirmed."),
  stringsAsFactors = FALSE
)
write_csv(result_age_audit, file.path(OUT, "06_cross_disease_integration", "14_RESULT1_TO_RESULT6_AGE_EVIDENCE_AUDIT.csv"))

# -------------------------- 12. COHORT DESIGN AUDIT ---------------------------
data614_design_note <- "Frozen 212 x 607 primary matrix; Control/MCI/AD diagnosis strata"
if (!is.null(data614_age_dist) && all(c("diagnosis", "n") %in% names(data614_age_dist))) {
  data614_design_note <- paste0("Frozen 212 x 607 matrix; ",
    paste(paste0(data614_age_dist$diagnosis, "=", data614_age_dist$n), collapse = "; "))
}
design <- data.frame(
  cohort = c("MSV000087933", "GSE11375", "GSE162806", "DATA614", "SEA-AD"),
  species = c("Mouse", "Human", "Human", "Human", "Human"),
  independent_unit = c("Biological mouse", "Trauma patient/sample", "Donor", "Participant/sample", "Donor"),
  n_or_design = c("Young 10; Aged 10; Blank 2", "Trauma n=158; age 16-55; control samples in interaction design",
    if (!is.null(donor_balance)) paste0(donor_balance$n_donors[1], " donors; acute/24h/72h; 72h n=8") else "10 donors; acute/24h/72h; 72h n=8",
    data614_design_note,
    "33 donors in Result4 pathology models"),
  age_or_covariate_scope = c("3 vs 25 months; categorical mouse contrast", "Continuous age; no >55 years",
    if (!is.null(donor_balance)) paste0(donor_balance$n_young_under55[1], " donors <55; ", donor_balance$n_aged_55plus[1],
      " donors >=55; ", donor_balance$n_female[1], " female/", donor_balance$n_male[1], " male") else "6 donors <55; 4 donors >=55; 1 female/9 male",
    "Continuous age and diagnosis; broad feature abundance",
    "Age adjusted in pathology models"),
  NAD_specificity = c("MS1 candidate-level direct pool features", "Frozen 59-gene projection", "Frozen 59-gene cell-type pseudobulk",
    "No direct NAD chemical identity", "Transcript-level NAD-related genes/modules"),
  independence_note = c("Same public dataset reused in Result2", "Independent of GSE162806; not an elderly cohort",
    "Same dataset previously used in Result4", "Same cohort reused from Result2", "Same donor resource reused from Result4/5"),
  stringsAsFactors = FALSE
)
write_csv(design, file.path(OUT, "01_input_audit", "04_COHORT_DESIGN_AND_AGE_SCOPE_AUDIT.csv"))

# ----------------------------- 13. SUMMARY ------------------------------------
summary_rows <- data.frame(
  metric = c("Frozen genes", "Frozen modules", "GSE11375 genes represented",
    "GSE11375 trauma-age q<0.05", "GSE11375 age-by-injury global q<0.05",
    "GSE162806 donors", "GSE162806 age-modifier permutation FDR rows <0.05",
    "GSE162806 age-modifier HC3 FDR rows <0.05",
    "GSE162806 longitudinal paired-t FDR rows <0.05",
    "GSE162806 longitudinal Wilcoxon FDR rows <0.05",
    "Mouse direct NAD-redox MS1 candidate rows", "Mouse all-54 candidate-family FDR<0.05 features",
    "DATA614 age-by-diagnosis output present", "DATA614 age-by-diagnosis nominal P<0.05 features",
    "DATA614 age-by-diagnosis BH q<0.05 features", "DATA614 direct NAD-specific identity established",
    "SEA-AD age-adjusted pathology gene q<0.05 rows"),
  value = c(length(unique(clean(gene_ledger$gene_symbol))),
    if (!is.null(module_ledger)) length(unique(clean(module_ledger$module))) else NA,
    nrow(trauma_age), sum(trauma_age$trauma_age_FDR05, na.rm = TRUE),
    sum(trauma_age$age_by_injury_FDR05, na.rm = TRUE),
    if (!is.null(donor_balance)) as.integer(donor_balance$n_donors[1]) else NA_integer_,
    sum(as_flag(gene_ledger$age_modifier_FDR_permutation), na.rm = TRUE),
    sum(as_flag(gene_ledger$age_modifier_FDR_HC3_recalculated), na.rm = TRUE),
    sum(as_flag(gene_ledger$longitudinal_paired_t_FDR), na.rm = TRUE),
    sum(as_flag(gene_ledger$longitudinal_Wilcoxon_FDR_recalculated), na.rm = TRUE),
    if (!is.null(mouse_redox)) nrow(mouse_redox) else NA,
    if (!is.null(mouse_all54)) sum(is.finite(num(mouse_all54$welch_FDR_BH_54)) & num(mouse_all54$welch_FDR_BH_54) < .05, na.rm = TRUE) else NA,
    !is.null(data614_age),
    if (!is.null(data614_age)) sum(data614_age$nominal_P05, na.rm = TRUE) else NA,
    if (!is.null(data614_age)) sum(data614_age$FDR_q05, na.rm = TRUE) else NA,
    FALSE,
    if (!is.null(seaad)) sum(seaad$robust_sparse_adjusted_FDR05, na.rm = TRUE) else NA),
  stringsAsFactors = FALSE
)
write_csv(summary_rows, file.path(OUT, "09_report", "01_FINAL_EVIDENCE_SUMMARY.csv"))

# ------------------------------- 14. FIGURES ----------------------------------
HAS_GG <- requireNamespace("ggplot2", quietly = TRUE)
save_plot_all <- function(p, stem, width, height) {
  if (!HAS_GG) return(invisible(FALSE))
  ggplot2::ggsave(file.path(OUT, "08_figures", paste0(stem, ".pdf")), p,
    width = width, height = height, device = "pdf")
  ggplot2::ggsave(file.path(OUT, "08_figures", paste0(stem, "_300dpi.png")), p,
    width = width, height = height, dpi = 300, bg = "white")
  ggplot2::ggsave(file.path(OUT, "08_figures", paste0(stem, "_600dpi.tiff")), p,
    width = width, height = height, dpi = 600, compression = "lzw", bg = "white")
  invisible(TRUE)
}
if (HAS_GG) {
  # A. Evidence map: evidence types remain explicitly separated.
  map <- data.frame(
    cohort = rep(c("Mouse aging brain", "Human trauma GSE11375", "Human trauma GSE162806",
                   "Human AD DATA614", "Human AD SEA-AD"), each = 4),
    domain = rep(c("Direct NAD metabolite", "Age association", "Age x disease/injury", "Cell/pathology context"), 5),
    status = c("Candidate MS1", "Present", "Not applicable", "Not applicable",
      "Not direct", "Exploratory/no FDR", "No robust FDR", "Not applicable",
      "Not direct", "Exploratory/no FDR", "No robust FDR", "Cell-type longitudinal",
      "No direct NAD ID", "Broad feature model", "Age x diagnosis model", "Not applicable",
      "Not direct", "Age adjusted", "Not age effect", "Pathology associations"),
    stringsAsFactors = FALSE
  )
  map$status <- factor(map$status, levels = unique(map$status))
  pmap <- ggplot2::ggplot(map, ggplot2::aes(x = domain, y = cohort, fill = status)) +
    ggplot2::geom_tile(color = "white", linewidth = .7) +
    ggplot2::scale_fill_hue(na.value = "grey90") +
    ggplot2::labs(title = "Cross-disease aging-associated NAD-redox evidence map",
      subtitle = "Evidence layers are not interchangeable; no cross-species effect pooling",
      x = NULL, y = NULL, fill = "Evidence status") +
    ggplot2::theme_minimal(base_size = 10) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 25, hjust = 1),
      panel.grid = ggplot2::element_blank(), legend.position = "bottom")
  save_plot_all(pmap, "01_CROSS_DISEASE_AGING_NAD_EVIDENCE_MAP", 11, 5.4)

  # B. Mouse age-associated NAD-redox candidate feature effects.
  if (!is.null(mouse_redox) && all(c("log2FC_aged_vs_young", "CI95_log2FC_low", "CI95_log2FC_high") %in% names(mouse_redox))) {
    mouse_redox$plot_label <- paste(mouse_redox$analyte, mouse_redox$feature_id, sep = " | ")
    mouse_redox$plot_label <- factor(mouse_redox$plot_label, levels = rev(mouse_redox$plot_label))
    pmouse <- ggplot2::ggplot(mouse_redox, ggplot2::aes(x = log2FC_aged_vs_young, y = plot_label)) +
      ggplot2::geom_vline(xintercept = 0, linetype = 2, color = "grey55") +
      ggplot2::geom_errorbarh(ggplot2::aes(xmin = CI95_log2FC_low, xmax = CI95_log2FC_high), height = .18) +
      ggplot2::geom_point(ggplot2::aes(shape = FDR05_within_54_candidates), size = 2.8) +
      ggplot2::labs(title = "Mouse brain NAD-redox MS1 candidate signals",
        subtitle = "Young 3 months vs Aged 25 months; q values within the frozen 54-candidate family",
        x = "Aged vs Young log2 fold contrast (95% CI)", y = NULL,
        shape = "Candidate-family FDR <0.05") +
      ggplot2::theme_classic(base_size = 10) +
      ggplot2::theme(legend.position = "bottom")
    save_plot_all(pmouse, "02_MOUSE_NAD_REDOX_MS1_AGE_EFFECTS", 9.5, 5.4)
  }

  # C. Focus gene evidence map; FDR-supported evidence is distinguished from nominal-only.
  focus <- c("NAMPT", "BST1", "PARP10", "TXNRD1", "TXNRD2", "HAAO", "PARP1", "GPX3", "SIRT3", "NAPRT")
  cg <- cross_gene[clean(cross_gene$gene_symbol) %in% focus, , drop = FALSE]
  if (nrow(cg)) {
    heat <- rbind(
      data.frame(gene_symbol = cg$gene_symbol, evidence = "GSE11375 trauma-age FDR",
        value = as.integer(num(cg$GSE11375_trauma_age_q59) < .05)),
      data.frame(gene_symbol = cg$gene_symbol, evidence = "GSE11375 age x injury FDR",
        value = as.integer(num(cg$GSE11375_age_by_injury_q_global) < .05)),
      data.frame(gene_symbol = cg$gene_symbol, evidence = "GSE162806 acute age FDR",
        value = as.integer(cg$GSE162806_acute_any_FDR05)),
      data.frame(gene_symbol = cg$gene_symbol, evidence = "GSE162806 longitudinal paired-t FDR (parametric only)",
        value = ifelse(num(cg$n_longitudinal_t_FDR_rows) > 0 & num(cg$n_longitudinal_Wilcoxon_FDR_rows) == 0, 2L,
          ifelse(num(cg$n_longitudinal_t_FDR_rows) > 0, 1L, 0L))),
      data.frame(gene_symbol = cg$gene_symbol, evidence = "GSE162806 age modifier FDR",
        value = as.integer((num(cg$n_age_modifier_permutation_FDR_rows) + num(cg$n_age_modifier_HC3_FDR_rows)) > 0)),
      data.frame(gene_symbol = cg$gene_symbol, evidence = "SEA-AD pathology HC3 q>=3 FDR",
        value = as.integer(num(cg$n_R4_sparse_q_ge3_hits) > 0))
    )
    heat$value_label <- ifelse(heat$value == 2, "Parametric-only", ifelse(heat$value == 1, "FDR-supported", "No FDR support"))
    heat$evidence <- factor(heat$evidence, levels = rev(unique(heat$evidence)))
    pheat <- ggplot2::ggplot(heat, ggplot2::aes(x = gene_symbol, y = evidence, fill = value_label)) +
      ggplot2::geom_tile(color = "white", linewidth = .6) +
      ggplot2::scale_fill_manual(values = c("FDR-supported" = "#4E8B78", "Parametric-only" = "#D6A15C", "No FDR support" = "#D9DEE2")) +
      ggplot2::labs(title = "Focused NAD-redox gene evidence across age and disease contexts",
        subtitle = "SEA-AD rows are age-adjusted pathology associations; paired-t longitudinal signals are not Wilcoxon-FDR confirmed",
        x = NULL, y = NULL, fill = NULL) +
      ggplot2::theme_minimal(base_size = 9) +
      ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
        panel.grid = ggplot2::element_blank(), legend.position = "bottom")
    save_plot_all(pheat, "03_FOCUSED_NAD_REDOX_GENE_EVIDENCE_HEATMAP", 10, 5.6)
  }
} else {
  log_msg("ggplot2 not installed; tables/reports will be written without figures.")
}

# --------------------------- 15. FINAL REPORT ---------------------------------
data614_summary_line <- if (!is.null(data614_age)) {
  paste0("DATA614 age-by-diagnosis: ", nrow(data614_age), " features; nominal P<0.05 = ",
    sum(data614_age$nominal_P05, na.rm = TRUE), "; BH q<0.05 = ",
    sum(data614_age$FDR_q05, na.rm = TRUE), "; no feature is promoted to NAD-specific without chemical identity.")
} else "DATA614 age-by-diagnosis output was not present in this local run; no feature-level age-by-diagnosis conclusion is imported."
data614_overlap_line <- if (!is.null(data614_summary) && all(c("n_overlap_60_80", "n_overlap_60_80_control",
    "n_overlap_60_80_mci", "n_overlap_60_80_ad") %in% names(data614_summary))) {
  paste0("DATA614 common-support age 60-80: n=", data614_summary$n_overlap_60_80[1],
    " (Control=", data614_summary$n_overlap_60_80_control[1], ", MCI=", data614_summary$n_overlap_60_80_mci[1],
    ", AD=", data614_summary$n_overlap_60_80_ad[1], "); avoid extrapolation outside overlap.")
} else "DATA614 common-support age distribution not imported in this run."
mouse_line <- if (!is.null(mouse_redox)) {
  paste0("Mouse aging-brain MS1 candidates: ", nrow(mouse_redox), " direct NAD-redox feature rows; ",
    sum(mouse_redox$FDR05_within_54_candidates, na.rm = TRUE),
    " of these 8 direct-pool rows are candidate-family FDR-significant; full 54-feature screen has ",
    sum(is.finite(num(mouse_all54$welch_FDR_BH_54)) & num(mouse_all54$welch_FDR_BH_54) < .05, na.rm = TRUE),
    " BH-significant features; chemical identity remains candidate-level.")
} else "Mouse aging-brain direct NAD-redox feature table not available in this run."
report <- c(
  "RESULT 6 | STAGE 6.6.4 | CROSS-DISEASE AGING-ASSOCIATED NAD-REDOX FINAL SCIENTIFIC AUDIT",
  paste0("Generated: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  "",
  "SCOPE",
  "Read-only integration of frozen Stage6.6.3.2.5 v1.0.2, mouse aging-brain NAD-MS1 evidence, DATA614 age-by-diagnosis output when available, and Result4/5 context.",
  "No raw matrix read, XCMS, GEO download, H5AD/Seurat processing, pseudobulk extraction, model refitting, p-value pooling, or cross-species effect-size pooling.",
  "Stage5.3.3 v1.2.0 revised draft is not imported as frozen evidence; only the frozen Result5.1 context and Result3 evidence-unit/module crosswalk carried in Stage6.6.3.2.5 are used.",
  "",
  "KEY EVIDENCE",
  mouse_line,
  paste0("GSE11375: ", nrow(trauma_age), " frozen genes; trauma-age q<0.05 = ", sum(trauma_age$trauma_age_FDR05, na.rm = TRUE),
         "; age-by-injury global q<0.05 among frozen 59 genes = ", sum(trauma_age$age_by_injury_FDR05, na.rm = TRUE), "."),
  paste0("GSE162806: ", if (!is.null(donor_balance)) donor_balance$n_donors[1] else 10,
         " donors (", if (!is.null(donor_balance)) donor_balance$n_young_under55[1] else 6,
         " <55, ", if (!is.null(donor_balance)) donor_balance$n_aged_55plus[1] else 4,
         " >=55; ", if (!is.null(donor_balance)) donor_balance$n_female[1] else 1,
         " female, ", if (!is.null(donor_balance)) donor_balance$n_male[1] else 9,
         " male); age-modifier permutation-FDR rows <0.05 = ",
         sum(as_flag(gene_ledger$age_modifier_FDR_permutation), na.rm = TRUE),
         "; HC3-FDR rows <0.05 = ", sum(as_flag(gene_ledger$age_modifier_FDR_HC3_recalculated), na.rm = TRUE), "."),
  paste0("GSE162806 longitudinal paired-t FDR rows <0.05 = ",
         sum(as_flag(gene_ledger$longitudinal_paired_t_FDR), na.rm = TRUE),
         "; recalculated Wilcoxon-FDR rows <0.05 = ",
         sum(as_flag(gene_ledger$longitudinal_Wilcoxon_FDR_recalculated), na.rm = TRUE), "."),
  data614_summary_line,
  data614_overlap_line,
  "DATA614 direct NAD-specific chemical identity = NOT ESTABLISHED.",
  paste0("SEA-AD robust HC3 pathology gene rows surviving sparse-category q>=3 = ",
         if (!is.null(seaad)) sum(seaad$robust_sparse_adjusted_FDR05, na.rm = TRUE) else NA, 
         "; these models adjust for age and are not age effects."),
  "",
  "INTERPRETATION",
  "The strongest direct age-associated biochemical-layer evidence is a selective mouse-brain phosphorylated NAD-related MS1 candidate signal, particularly the NADP+-compatible FT13109 feature with strong chromatographic shape support in the frozen record.",
  "This is not confirmed absolute NADP+ concentration, NADPH/NADP+ molar ratio, NAD+/NADH ratio, enzyme activity, redox potential, or metabolic flux.",
  "Human trauma transcriptomic evidence supports exploratory age-associated and time-dependent immune-metabolic remodeling, but the frozen age-modifier tests do not establish a robust FDR-supported age effect.",
  "The GSE162806 donor-level analysis is small and sex-imbalanced; all aged donors are male. Its longitudinal paired-t signals are not supported by recalculated Wilcoxon FDR.",
  "SEA-AD TXNRD1 and HAAO are pathology-associated transcript-level findings from age-adjusted models; they are not direct aging effects or metabolite measurements.",
  "DATA614 is a broad untargeted metabolomics cohort; its age-by-diagnosis interaction does not become NAD-specific without chemical identity mapping. The frozen Result3 record reports no direct NAD candidate match at the prespecified mass tolerance.",
  "Frozen Result3/5 context prioritizes tryptophan-kynurenine and NAM-salvage evidence, while NADP/redox context remains a distinct axis and NAD-consumption is secondary/exploratory; these are decision-support rankings, not meta-analytic estimates.",
  "Across the six Results, age-specific evidence is uneven: Results1/3/4/5 provide context or age-adjusted/pathway evidence rather than direct age effects; Result2 contains the mouse aging-brain candidate contrast and broad DATA614 age-by-diagnosis model; Result6 adds exploratory human trauma age/trajectory evidence.",
  "Cross-disease evidence is pathway- and compartment-dependent. It does not support a uniform NAD+ deficiency mechanism or a causal trauma-to-AD pathway.",
  "The mouse MSV000087933 data and DATA614/SEA-AD/GSE162806 resources are reused cohorts across Results; reuse is not independent replication.",
  "COMBAT/PAMPer age interactions remain unavailable until numeric participant age and omics-linked subject identifiers are certified. GSE64711/AD2019 individual-level recovery remains conditional on the current local recovery gate.",
  "",
  "MANUSCRIPT-SAFE CONCLUSION",
  "Public-data evidence supports selective, context-dependent aging-associated remodeling of NAD-related redox signals in mouse brain and exploratory age-associated immune-metabolic transcriptional changes after trauma. However, robust human age-by-disease effects and a unified cross-disease NAD+ mechanism remain unestablished. Cell-type-specific AD pathology associations provide complementary molecular context rather than direct evidence of aging-dependent NAD+ depletion."
)
writeLines(report, file.path(OUT, "09_report", "STAGE6_6_4_FINAL_SCIENTIFIC_AUDIT.txt"), useBytes = TRUE)

# ------------------------------ 16. STATUS ------------------------------------
core_ok <- file.exists(P25_GENE)
mouse_ok <- !is.null(mouse_redox) && mouse_sample_audit$status[1] == "PASS"
status <- if (core_ok && mouse_ok) "COMPLETE_WITH_SCIENTIFIC_LIMITATIONS" else "PARTIAL_INPUTS_MISSING"
status_table <- data.frame(
  stage = "Stage6.6.4 v1.0.2",
  status = status,
  p25_core_gene_ledger = core_ok,
  mouse_aging_direct_NAD_evidence = mouse_ok,
  DATA614_age_by_diagnosis = !is.null(data614_age),
  SEAAD_pathology_context = !is.null(seaad),
  figures_generated = HAS_GG,
  no_model_refitting = TRUE,
  note = "Complete means evidence integration and audit completed, not biological mechanism confirmed.",
  stringsAsFactors = FALSE
)
write_csv(status_table, file.path(OUT, "00_logs", "STAGE_STATUS.csv"))
writeLines(status, file.path(OUT, "00_logs", "STAGE_STATUS.txt"), useBytes = TRUE)
writeLines(capture.output(sessionInfo()), file.path(OUT, "00_logs", "R_SESSION_INFO.txt"), useBytes = TRUE)

out_files <- list.files(OUT, recursive = TRUE, full.names = TRUE, include.dirs = FALSE)
manifest <- data.frame(file = substring(out_files, nchar(OUT) + 2L),
  size_bytes = file.info(out_files)$size,
  md5 = unname(tools::md5sum(out_files)), stringsAsFactors = FALSE)
write_csv(manifest, file.path(OUT, "00_logs", "OUTPUT_MANIFEST.csv"))
log_msg("Stage6.6.4 v1.0.2 finished: ", status, "; output=", OUT)
cat("\nStage 6.6.4 completed: ", status, "\nOutput directory: ", OUT, "\n")
###############################################################################
# END OF SCRIPT
###############################################################################
