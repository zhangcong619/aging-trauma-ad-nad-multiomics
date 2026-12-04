# =============================================================================
# Stage 5.3 — Direction and Compartment Heterogeneity Analysis
# Reproducible R execution pipeline v1.0.2 (direct input path)
#
# Purpose:
#   Recalculate direction classifications, longitudinal summaries, normalization
#   concordance, SEA-AD threshold sensitivity, within-module coordination, and
#   cross-disease/compartment evidence maps from frozen upstream outputs.
#
# Important boundaries:
#   - Does NOT refit Result 1–4 models.
#   - Does NOT reread H5AD or repeat pseudobulk extraction.
#   - Does NOT pool incompatible study-level effect estimates.
#   - Does NOT treat MIN20/MIN50 as independent replications.
#   - Does NOT infer enzyme activity, NAD pool, redox ratio, or metabolic flux
#     from transcript/protein abundance.
#   - Final status is PENDING USER REVIEW; this script does not self-declare
#     the manuscript result frozen.
#
# Run:
#   source("@AD8_ROOT@/Stage5_3_R_Analysis_v1_0_2.R", encoding="UTF-8")
# =============================================================================

options(stringsAsFactors = FALSE, scipen = 999)

required_packages <- c("openxlsx", "ggplot2")
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages)) {
  stop(
    "Missing R packages: ", paste(missing_packages, collapse = ", "),
    ". Install them once with install.packages(c(",
    paste(sprintf('"%s"', missing_packages), collapse = ", "),
    ")), then rerun this script."
  )
}
suppressPackageStartupMessages({
  library(openxlsx)
  library(ggplot2)
})

# ---- Direct, explicit input paths (v1.0.2) ----------------------------------
# The user confirmed the actual Windows folder in Explorer:
# @AD8_ROOT@/Stage5_3_Inputs_v1_0_1/inputs
PROJECT_DIR <- "@AD8_ROOT@"
INPUT_DIR <- "@AD8_ROOT@/Stage5_3_Inputs_v1_0_1/inputs"

required_input_names <- c(
  "Result3_Supplementary_Tables_v1.txt",
  "Stage5_1_CrossDisease_Molecular_Evidence_Registry_v1_0.xlsx",
  "Stage5_2_CrossDisease_NAD_Network_Reconstruction_v1_0.xlsx",
  "Stage4_2_4_5_1_Leverage_Robust_Inference_Pathology_Decomposition_v1_0_5_2.zip"
)

if (!dir.exists(PROJECT_DIR)) {
  stop("Project directory does not exist: ", PROJECT_DIR, call. = FALSE)
}
if (!dir.exists(INPUT_DIR)) {
  stop(
    paste0(
      "Input folder does not exist: ", INPUT_DIR, "\n",
      "Expected the four frozen input files inside this exact folder."
    ),
    call. = FALSE
  )
}

missing_now <- required_input_names[
  !file.exists(file.path(INPUT_DIR, required_input_names))
]
if (length(missing_now)) {
  stop(
    paste0(
      "The following required input file(s) are missing from:\n",
      INPUT_DIR, "\n\n",
      paste0(" - ", missing_now, collapse = "\n"),
      "\n\nPlease check the exact file names and make sure the ZIP was fully extracted."
    ),
    call. = FALSE
  )
}

OUTPUT_DIR <- file.path(PROJECT_DIR, "Stage5_3_R_Analysis_Output_v1_0_2")
EXTRACT_DIR <- file.path(OUTPUT_DIR, "_Stage4_frozen_extract")
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(EXTRACT_DIR, recursive = TRUE, showWarnings = FALSE)

LOG_FILE <- file.path(OUTPUT_DIR, "STAGE5_3_R_RUN_LOG.txt")
if (file.exists(LOG_FILE)) file.remove(LOG_FILE)

log_msg <- function(...) {
  msg <- paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " | ",
                paste(..., collapse = ""))
  cat(msg, "\n")
  cat(msg, "\n", file = LOG_FILE, append = TRUE)
}
stop_if <- function(cond, msg) {
  if (isTRUE(cond)) stop(msg, call. = FALSE)
}
num <- function(x) suppressWarnings(as.numeric(as.character(x)))
safe_min <- function(x) if (all(is.na(x))) NA_real_ else min(x, na.rm = TRUE)
safe_max <- function(x) if (all(is.na(x))) NA_real_ else max(x, na.rm = TRUE)
dir_from_num <- function(x) {
  ifelse(is.na(x), "Not available",
         ifelse(x > 0, "Higher", ifelse(x < 0, "Lower", "No change")))
}
check_cols <- function(d, cols, label) {
  miss <- setdiff(cols, names(d))
  stop_if(length(miss) > 0,
          paste0(label, " is missing required columns: ", paste(miss, collapse = ", ")))
}
read_csv_utf8 <- function(path) {
  read.csv(path, check.names = FALSE, stringsAsFactors = FALSE,
           na.strings = c("", "NA"), fileEncoding = "UTF-8",
           strip.white = TRUE)
}
write_csv_utf8 <- function(d, path) {
  write.csv(d, path, row.names = FALSE, na = "", fileEncoding = "UTF-8")
}
sha256_file <- function(path) {
  # openssl is optional; use a portable MD5 fallback if it is unavailable.
  if (requireNamespace("openssl", quietly = TRUE)) {
    as.character(openssl::sha256(file(path, "rb")))
  } else {
    unname(tools::md5sum(path))
  }
}

log_msg("Stage 5.3 R analysis v1.0.2 (direct input) started.")
log_msg("Direct input directory: ", INPUT_DIR)
log_msg("R version: ", R.version.string)
log_msg("No upstream model refitting, H5AD reading, or pseudobulk extraction will be performed.")

# ---- 1. Input validation -----------------------------------------------------
P3TXT <- file.path(INPUT_DIR, required_input_names[1])
P51 <- file.path(INPUT_DIR, required_input_names[2])
P52 <- file.path(INPUT_DIR, required_input_names[3])
P4ZIP <- file.path(INPUT_DIR, required_input_names[4])
input_paths <- c(P3TXT, P51, P52, P4ZIP)
input_labels <- c("Result3 supplementary table extract", "Stage5.1 frozen evidence registry",
                  "Stage5.2 frozen network workbook", "Stage4.2.4.5.1 detailed frozen output ZIP")
missing_inputs <- input_paths[!file.exists(input_paths)]
stop_if(length(missing_inputs) > 0,
        paste0("Missing bundled input(s): ", paste(basename(missing_inputs), collapse = "; ")))
log_msg("All four frozen input files found.")

# ---- 2. Parse Result 3 supplementary tables ---------------------------------
parse_result3_text <- function(path) {
  lines <- readLines(path, warn = FALSE, encoding = "UTF-8")
  starts <- grep("^<PARSED TEXT FOR SHEET:", lines)
  if (!length(starts)) stop("No sheet markers found in Result3 supplementary table text.")
  out <- list()
  for (j in seq_along(starts)) {
    s <- starts[j]
    if (s + 2 > length(lines)) next
    name_line <- lines[s + 1]
    sheet_name <- sub("^TAB NAME: (.*)>$", "\\1", name_line)
    e <- if (j < length(starts)) starts[j + 1] else length(lines) + 1
    body <- lines[(s + 2):(e - 1)]
    body_text <- paste(body, collapse = "\n")
    d <- tryCatch(
      read.csv(text = body_text, check.names = FALSE, stringsAsFactors = FALSE,
               na.strings = c("", "NA"), fill = TRUE, quote = "\"",
               comment.char = ""),
      error = function(e) stop("Failed parsing Result3 sheet ", sheet_name, ": ", conditionMessage(e))
    )
    out[[sheet_name]] <- d
  }
  out
}
src <- parse_result3_text(P3TXT)
required_r3_sheets <- c("S01_DatasetInventory", "S02_TraumaPathwayRank",
                        "S03_COMBAT_NAD", "S04_PAMPer_NAD",
                        "S06_HumanAD_External", "S07_Periph_Class_Analysis",
                        "S08_Periph_LipidFeatures", "S09_Brain_Lipidomics",
                        "S10_TgF_HILIC", "S11_Identity_Audit")
stop_if(!all(required_r3_sheets %in% names(src)),
        paste0("Result3 text extract is missing sheet(s): ",
               paste(setdiff(required_r3_sheets, names(src)), collapse = ", ")))
log_msg("Parsed ", length(src), " Result3 supplementary sheets.")

# ---- 3. Read frozen Stage5.1 and Stage5.2 workbooks --------------------------
sheet51 <- openxlsx::getSheetNames(P51)
sheet52 <- openxlsx::getSheetNames(P52)
read_sheet <- function(path, available, requested, label) {
  stop_if(!(requested %in% available),
          paste0(label, " workbook missing sheet ", requested,
                 ". Available sheets: ", paste(available, collapse = " | ")))
  openxlsx::read.xlsx(path, sheet = requested, check.names = FALSE)
}
r3_units <- read_sheet(P51, sheet51, "01_Result3_Evidence_Units", "Stage5.1")
r3_module_scores <- read_sheet(P51, sheet51, "02_Result3_Module_Scores", "Stage5.1")
r4_candidates <- read_sheet(P51, sheet51, "03_Result4_Candidate_Robustness", "Stage5.1")
r4_gene_robust <- read_sheet(P51, sheet51, "04_Result4_Robust_Gene_Models_H", "Stage5.1")
r4_module_robust <- read_sheet(P51, sheet51, "05_Result4_Robust_Module_Models", "Stage5.1")
r4_crosswalk <- read_sheet(P51, sheet51, "09_R3_R4_Module_Crosswalk", "Stage5.1")
edge20 <- read_sheet(P52, sheet52, "13_Result4_Within_Module_Correl", "Stage5.2")
edge50 <- read_sheet(P52, sheet52, "14_Result4_Within_Module_Correl", "Stage5.2")

# ---- 4. Extract detailed Stage4 frozen category means and pairwise contrasts -
unzip(P4ZIP, exdir = EXTRACT_DIR, overwrite = TRUE)
gene_mean_files <- list.files(EXTRACT_DIR, pattern = "^10_GENE_ADJUSTED_PATHOLOGY_CATEGORY_MEANS\\.csv$",
                              recursive = TRUE, full.names = TRUE)
gene_pair_files <- list.files(EXTRACT_DIR, pattern = "^11_GENE_PATHOLOGY_PAIRWISE_CONTRASTS\\.csv$",
                              recursive = TRUE, full.names = TRUE)
module_mean_files <- list.files(EXTRACT_DIR, pattern = "^12_MODULE_ADJUSTED_PATHOLOGY_CATEGORY_MEANS\\.csv$",
                                recursive = TRUE, full.names = TRUE)
module_pair_files <- list.files(EXTRACT_DIR, pattern = "^13_MODULE_PATHOLOGY_PAIRWISE_CONTRASTS\\.csv$",
                                recursive = TRUE, full.names = TRUE)
gene_omnibus_files <- list.files(EXTRACT_DIR, pattern = "^02_GENE_ROBUST_OMNIBUS_HC0_HC5\\.csv$",
                                 recursive = TRUE, full.names = TRUE)
stop_if(any(lengths(list(gene_mean_files, gene_pair_files, module_mean_files,
                         module_pair_files, gene_omnibus_files)) != 1),
        "Expected exactly one copy of each required Stage4 detailed CSV inside the frozen ZIP.")
gene_means <- read_csv_utf8(gene_mean_files)
gene_pairs <- read_csv_utf8(gene_pair_files)
module_means <- read_csv_utf8(module_mean_files)
module_pairs <- read_csv_utf8(module_pair_files)
gene_omnibus_all <- read_csv_utf8(gene_omnibus_files)
log_msg("Loaded Stage4 detailed category means, pairwise contrasts and gene omnibus audit.")

# ---- 5. COMBAT longitudinal direction and time-course summaries --------------
combat <- src[["S03_COMBAT_NAD"]]
check_cols(combat, c("Metabolite", "Time point", "Log2 estimate", "95% CI lower",
                     "95% CI upper", "Fold change", "Global BH q", "Within-contrast BH q"),
           "S03_COMBAT_NAD")
combat$Log2_estimate_numeric <- num(combat[["Log2 estimate"]])
combat$CI_lower_numeric <- num(combat[["95% CI lower"]])
combat$CI_upper_numeric <- num(combat[["95% CI upper"]])
combat$within_q_numeric <- num(combat[["Within-contrast BH q"]])
combat$global_q_numeric <- num(combat[["Global BH q"]])
combat$direction <- dir_from_num(combat$Log2_estimate_numeric)
combat$CI_excludes_zero <- with(combat,
  !is.na(CI_lower_numeric) & !is.na(CI_upper_numeric) &
    (CI_lower_numeric > 0 | CI_upper_numeric < 0))
combat$within_FDR_significant <- !is.na(combat$within_q_numeric) & combat$within_q_numeric < 0.05
combat$global_FDR_significant <- !is.na(combat$global_q_numeric) & combat$global_q_numeric < 0.05
time_levels <- c("ED", "Hour2", "Hour4", "Hour6", "Hour12", "Hour24",
                 "Hour48", "Hour72", "Hour120", "Hour168")
combat$time_order <- match(combat[["Time point"]], time_levels)
combat$compartment_label <- "Trauma cohort; specimen compartment not specified in frozen Result3 inventory"
combat$comparison <- "Injury time point versus Field reference"
combat$independence_note <- "Repeated time points are longitudinal contrasts within one cohort, not independent replications."
combat_split <- split(combat, combat$Metabolite)
combat_summary <- do.call(rbind, lapply(names(combat_split), function(nm) {
  d <- combat_split[[nm]]
  sig_dirs <- unique(d$direction[d$within_FDR_significant])
  sig_pattern <- if (!length(sig_dirs)) "No within-contrast FDR-significant time points" else
    if (length(sig_dirs) == 1) paste0("Consistent ", sig_dirs) else "Mixed directions among significant time points"
  data.frame(
    metabolite = nm, n_timepoints = nrow(d),
    n_within_FDR_significant = sum(d$within_FDR_significant, na.rm = TRUE),
    n_global_FDR_significant = sum(d$global_FDR_significant, na.rm = TRUE),
    n_CI_excludes_zero = sum(d$CI_excludes_zero, na.rm = TRUE),
    n_higher_estimates = sum(d$direction == "Higher", na.rm = TRUE),
    n_lower_estimates = sum(d$direction == "Lower", na.rm = TRUE),
    min_within_q = safe_min(d$within_q_numeric),
    min_global_q = safe_min(d$global_q_numeric),
    significant_direction_pattern = sig_pattern,
    interpretation = "Descriptive longitudinal trajectory; time points are not independent cohorts.",
    stringsAsFactors = FALSE
  )
}))
row.names(combat_summary) <- NULL

# ---- 6. PAMPer protein-abundance direction and temporal concordance ----------
pamper <- src[["S04_PAMPer_NAD"]]
check_cols(pamper, c("Protein", "Time point", "Fold change",
                     "Within-contrast BH q", "Global BH q"),
           "S04_PAMPer_NAD")
pamper$fold_change_numeric <- num(pamper[["Fold change"]])
pamper$log2_fold_change <- log2(pamper$fold_change_numeric)
pamper$within_q_numeric <- num(pamper[["Within-contrast BH q"]])
pamper$global_q_numeric <- num(pamper[["Global BH q"]])
pamper$direction <- ifelse(pamper$fold_change_numeric > 1, "Higher abundance",
                           ifelse(pamper$fold_change_numeric < 1, "Lower abundance", "No change"))
pamper$within_FDR_significant <- !is.na(pamper$within_q_numeric) & pamper$within_q_numeric < 0.05
pamper$global_FDR_significant <- !is.na(pamper$global_q_numeric) & pamper$global_q_numeric < 0.05
pamper$both_FDR_significant <- pamper$within_FDR_significant & pamper$global_FDR_significant
pamper$compartment_label <- "Trauma cohort; specimen compartment not specified in frozen Result3 inventory"
pamper$evidence_boundary <- "Protein abundance only; not enzyme activity, NAD pool, redox ratio or metabolic flux."
pamper_split <- split(pamper, pamper$Protein)
pamper_summary <- do.call(rbind, lapply(names(pamper_split), function(nm) {
  d <- pamper_split[[nm]]
  u <- unique(d$direction)
  data.frame(
    protein = nm, n_timepoints = nrow(d),
    direction_24h = if ("24h" %in% d$`Time point`) d$direction[match("24h", d$`Time point`)] else NA,
    direction_72h = if ("72h" %in% d$`Time point`) d$direction[match("72h", d$`Time point`)] else NA,
    n_within_FDR_significant = sum(d$within_FDR_significant, na.rm = TRUE),
    n_global_FDR_significant = sum(d$global_FDR_significant, na.rm = TRUE),
    n_both_FDR_significant = sum(d$both_FDR_significant, na.rm = TRUE),
    temporal_direction = if (length(u) == 1) paste("Concordant:", u) else "Discordant across time points",
    min_within_q = safe_min(d$within_q_numeric),
    min_global_q = safe_min(d$global_q_numeric),
    stringsAsFactors = FALSE
  )
}))
row.names(pamper_summary) <- NULL

# ---- 7. Human AD external evidence: explicit direction/compartment coding -----
human_raw <- src[["S06_HumanAD_External"]]
check_cols(human_raw, c("index", "Analyte/source", "Cohort or population",
                        "Finding", "Published statistic", "Evidence boundary"),
           "S06_HumanAD_External")
get_human_row <- function(idx) {
  z <- human_raw[human_raw$index == idx, , drop = FALSE]
  if (nrow(z) != 1) stop("Expected one S06_HumanAD_External source row with index ", idx)
  z
}
make_human_evidence <- function(idx, analyte, compartment, direction, comparator,
                                evidence_class, statistic = NULL, note = NULL) {
  z <- get_human_row(idx)
  data.frame(
    source_row_index = idx, analyte = analyte, compartment = compartment,
    direction = direction, comparator = comparator, evidence_class = evidence_class,
    published_statistic = if (is.null(statistic)) as.character(z[["Published statistic"]]) else statistic,
    source_finding = as.character(z[["Finding"]]),
    evidence_boundary = if (is.null(note)) as.character(z[["Evidence boundary"]]) else note,
    stringsAsFactors = FALSE
  )
}
human_direction <- do.call(rbind, list(
  make_human_evidence(0, "NAD+", "Human AD brain molecular subtype",
    "Lower", "Knight-C4 versus other AD subtypes", "Published quantitative figure-source signal"),
  make_human_evidence(1, "NAD+", "Human AD brain molecular subtype",
    "Lower", "ROSMAP-C1 versus other AD subtypes", "Published quantitative figure-source signal"),
  make_human_evidence(2, "L-tryptophan", "Human AD brain molecular subtype",
    "Higher", "Knight-C4 versus other AD subtypes", "Published quantitative figure-source signal"),
  make_human_evidence(3, "L-tryptophan", "Human AD brain molecular subtype",
    "Higher", "ROSMAP-C1 versus other AD subtypes", "Published quantitative figure-source signal"),
  make_human_evidence(4, "1-methylnicotinamide", "Human AD brain molecular subtype",
    "Higher list-level", "Shared increased-metabolite lists", "Published overlap-list evidence"),
  make_human_evidence(5, "Trigonelline", "Human AD brain molecular subtype",
    "Lower list-level", "Shared decreased-metabolite list", "Published overlap-list evidence",
    note = "Trigonelline is chemically distinct from 1-methylnicotinamide; no individual metabolite P value was reported."),
  make_human_evidence(6, "L-tryptophan", "AD peripheral blood",
    "Lower", "AD versus control pooled literature", "External meta-analysis"),
  make_human_evidence(6, "Kynurenine/tryptophan ratio", "AD peripheral blood",
    "Higher", "AD versus control pooled literature", "External meta-analysis"),
  make_human_evidence(6, "3-hydroxykynurenine", "AD CSF",
    "Lower", "AD versus control pooled literature", "External meta-analysis"),
  make_human_evidence(6, "Kynurenic acid", "AD CSF",
    "Higher", "AD versus control pooled literature", "External meta-analysis"),
  make_human_evidence(6, "Kynurenic acid", "AD peripheral blood",
    "Lower", "AD versus control pooled literature", "External meta-analysis"),
  make_human_evidence(6, "Kynurenine", "AD peripheral/central literature",
    "No overall AD-control difference", "AD versus control pooled literature", "External meta-analysis"),
  make_human_evidence(6, "Quinolinic acid", "AD peripheral/central literature",
    "No overall AD-control difference", "AD versus control pooled literature", "External meta-analysis"),
  make_human_evidence(7, "Kynurenine", "Matched plasma and CSF",
    "Association only", "Plasma KYN versus CSF p-tau", "Published biomarker association"),
  make_human_evidence(8, "Nicotinamide fate", "Biochemical context",
    "Not a disease direction", "Stable-isotope tracing literature", "Mechanistic context only")
))
row.names(human_direction) <- NULL

# ---- 8. TgF344-AD candidate direction and normalization sensitivity ----------
tgf <- src[["S10_TgF_HILIC"]]
check_cols(tgf, c("feature_id", "compound", "pathway", "logFC_PQN", "P.Value_PQN",
                  "adj.P.Val_PQN", "logFC_Median", "P.Value_Median", "adj.P.Val_Median"),
           "S10_TgF_HILIC")
tgf$logFC_PQN_numeric <- num(tgf$logFC_PQN)
tgf$logFC_Median_numeric <- num(tgf$logFC_Median)
tgf$PQN_direction <- dir_from_num(tgf$logFC_PQN_numeric)
tgf$Median_direction <- dir_from_num(tgf$logFC_Median_numeric)
tgf$same_direction_recomputed <- tgf$PQN_direction == tgf$Median_direction
tgf$same_direction_source <- tolower(as.character(tgf$same_direction)) %in% c("true", "t", "1", "yes")
tgf$nominal_P_both_lt_0_05 <- num(tgf$P.Value_PQN) < 0.05 & num(tgf$P.Value_Median) < 0.05
tgf$FDR_both_lt_0_05 <- num(tgf$adj.P.Val_PQN) < 0.05 & num(tgf$adj.P.Val_Median) < 0.05
tgf$normalization_logFC_difference <- tgf$logFC_PQN_numeric - tgf$logFC_Median_numeric
tgf$evidence_tier <- "MS1 / exact-mass candidate; not validated identity"
tgf$interpretation_boundary <- "Candidate feature only; normalization concordance is not independent replication; no candidate passed FDR under both normalizations."
tgf_summary <- data.frame(
  n_candidate_features = nrow(tgf),
  n_same_direction = sum(tgf$same_direction_recomputed, na.rm = TRUE),
  proportion_same_direction = mean(tgf$same_direction_recomputed, na.rm = TRUE),
  n_nominal_P_both = sum(tgf$nominal_P_both_lt_0_05, na.rm = TRUE),
  n_FDR_both = sum(tgf$FDR_both_lt_0_05, na.rm = TRUE),
  correlation_logFC_PQN_vs_Median = cor(tgf$logFC_PQN_numeric, tgf$logFC_Median_numeric,
                                         use = "complete.obs", method = "pearson"),
  max_abs_logFC_difference = max(abs(tgf$normalization_logFC_difference), na.rm = TRUE),
  interpretation = "All direction checks compare two normalizations of the same underlying samples; they are sensitivity analyses, not independent replication.",
  stringsAsFactors = FALSE
)

# ---- 9. AD lipid compartment context (kept separate from direct NAD evidence) -
periph_class_raw <- src[["S07_Periph_Class_Analysis"]]
periph_feat_raw <- src[["S08_Periph_LipidFeatures"]]
brain_lipid_raw <- src[["S09_Brain_Lipidomics"]]
periph_class <- periph_class_raw[periph_class_raw$Analysis == "AD versus HC contrast", , drop = FALSE]
periph_class$direction <- ifelse(num(periph_class[["Fold change AD/HC"]]) > 1, "Higher",
                                 ifelse(num(periph_class[["Fold change AD/HC"]]) < 1, "Lower", "Not available"))
periph_class$compartment <- "AD peripheral metabolomics"
periph_class$evidence_boundary <- "Group-level class contrast; source reports subject IDs missing/unverified and age/sex covariate adjustment unavailable."
periph_features <- periph_feat_raw
periph_features$direction <- ifelse(num(periph_features[["Fold change AD/HC"]]) > 1, "Higher",
                                    ifelse(num(periph_features[["Fold change AD/HC"]]) < 1, "Lower", "Not available"))
periph_features$compartment <- "AD peripheral metabolomics"
periph_features$evidence_boundary <- "Feature-level group contrast; subject IDs missing/unverified and age/sex covariate adjustment unavailable."
brain_lipid <- brain_lipid_raw
brain_lipid$direction <- ifelse(grepl("log2 diff=-", brain_lipid[["Additional result"]], fixed = TRUE),
                                "Lower", ifelse(grepl("log2 diff=", brain_lipid[["Additional result"]], fixed = TRUE),
                                                "Higher", "No direction in class-level omnibus"))
brain_lipid$compartment <- "AD brain lipidomics"
brain_lipid$evidence_boundary <- "Brain cohort: 316 verified donors; no age/sex/APOE/MMSE/CERAD/Braak adjustment; no lipid class passed FDR."
lipid_context <- rbind(
  data.frame(analysis_level = "Peripheral class", feature = periph_class[["Lipid class"]],
             ion_mode = periph_class[["Ion mode"]], fold_change = num(periph_class[["Fold change AD/HC"]]),
             global_q = num(periph_class[["Global BH q (3 contrasts)"]]), compartment = periph_class$compartment,
             direction = periph_class$direction, evidence_boundary = periph_class$evidence_boundary),
  data.frame(analysis_level = "Peripheral feature", feature = periph_features[["Feature annotation"]],
             ion_mode = periph_features[["Ion mode"]], fold_change = num(periph_features[["Fold change AD/HC"]]),
             global_q = num(periph_features[["Global BH q (3 contrasts)"]]), compartment = periph_features$compartment,
             direction = periph_features$direction, evidence_boundary = periph_features$evidence_boundary),
  data.frame(analysis_level = as.character(brain_lipid[["Analysis level"]]), feature = brain_lipid[["Lipid"]],
             ion_mode = "Not specified in summary table", fold_change = NA_real_,
             global_q = num(brain_lipid[["Global BH q"]]), compartment = brain_lipid$compartment,
             direction = brain_lipid$direction, evidence_boundary = brain_lipid$evidence_boundary)
)

# ---- 10. Result4 robust gene/module category direction -----------------------
check_cols(r4_gene_robust, c("threshold", "pathology", "analysis_celltype", "feature",
                             "model_key", "vcov_type", "P_robust",
                             "FDR_global_planned_family", "FDR_global_min_category_n_ge3"),
           "Stage5.1 robust gene model table")
check_cols(r4_module_robust, c("threshold", "pathology", "analysis_celltype", "feature",
                               "model_key", "vcov_type", "P_robust",
                               "FDR_global_planned_family", "FDR_global_min_category_n_ge3"),
           "Stage5.1 robust module model table")
gene_models_hc3 <- r4_gene_robust[r4_gene_robust$vcov_type == "HC3", , drop = FALSE]
module_models_hc3 <- r4_module_robust[r4_module_robust$vcov_type == "HC3", , drop = FALSE]
gene_means_hc3 <- gene_means[gene_means$vcov_type == "HC3", , drop = FALSE]
gene_pairs_hc3 <- gene_pairs[gene_pairs$vcov_type == "HC3", , drop = FALSE]
module_means_hc3 <- module_means[module_means$vcov_type == "HC3", , drop = FALSE]
module_pairs_hc3 <- module_pairs[module_pairs$vcov_type == "HC3", , drop = FALSE]

selected_gene_means <- gene_means_hc3[gene_means_hc3$model_key %in% gene_models_hc3$model_key, , drop = FALSE]
selected_gene_pairs <- gene_pairs_hc3[gene_pairs_hc3$model_key %in% gene_models_hc3$model_key, , drop = FALSE]
selected_module_means <- module_means_hc3[module_means_hc3$model_key %in% module_models_hc3$model_key, , drop = FALSE]
selected_module_pairs <- module_pairs_hc3[module_pairs_hc3$model_key %in% module_models_hc3$model_key, , drop = FALSE]

summarise_robust_models <- function(models, means, pairs, model_type) {
  if (!nrow(models)) return(data.frame())
  out <- lapply(seq_len(nrow(models)), function(i) {
    r <- models[i, , drop = FALSE]
    m <- means[means$model_key == r$model_key, , drop = FALSE]
    p <- pairs[pairs$model_key == r$model_key, , drop = FALSE]
    m <- m[order(num(m$pathology_level)), , drop = FALSE]
    if (nrow(m)) {
      mean_text <- paste(sprintf("%s: %.3f [%.3f, %.3f], n=%s",
        m$pathology_level_label, num(m$adjusted_mean), num(m$CI95_low),
        num(m$CI95_high), as.character(m$n_donors)), collapse = "; ")
    } else mean_text <- "No matched HC3 category means"
    retained <- p[!is.na(num(p$FDR_pairwise_global_min_category_n_ge3)) &
                    num(p$FDR_pairwise_global_min_category_n_ge3) < 0.05 &
                    num(p$min_category_n) >= 3, , drop = FALSE]
    if (nrow(retained)) {
      retained$pair_direction <- ifelse(num(retained$estimate_difference) > 0,
        paste0(retained$category_1_label, " > ", retained$category_2_label),
        paste0(retained$category_1_label, " < ", retained$category_2_label))
      pair_text <- paste(sprintf("%s (difference %.3f; 95%% CI %.3f to %.3f; global sparse-adjusted q=%.4g)",
        retained$pair_direction, num(retained$estimate_difference),
        num(retained$CI95_low), num(retained$CI95_high),
        num(retained$FDR_pairwise_global_min_category_n_ge3)), collapse = "; ")
    } else pair_text <- "No pairwise contrast passed global BH with minimum category n >= 3"
    data.frame(
      model_type = model_type, threshold = r$threshold, pathology = r$pathology,
      analysis_celltype = r$analysis_celltype, feature = r$feature,
      model_key = r$model_key, n_donors = r$n_donors, min_category_n = r$min_category_n,
      HC3_P = num(r$P_robust), HC3_global_q = num(r$FDR_global_planned_family),
      HC3_sparse_adjusted_q = num(r$FDR_global_min_category_n_ge3),
      reliability_flag = r$reliability_flag,
      adjusted_category_means = mean_text, retained_pairwise_direction = pair_text,
      interpretation_boundary = if (model_type == "GENE")
        "Donor-level cell-type pseudobulk LEC-minus-HIP expression delta association with pathology; not metabolite abundance, enzyme activity, NAD pool or flux. MIN20/MIN50 are same-cohort sensitivity thresholds."
      else
        "Donor-level cell-type pseudobulk module-score LEC-minus-HIP delta association with pathology; not metabolite abundance, enzyme activity, NAD pool or flux. MIN20/MIN50 are same-cohort sensitivity thresholds.",
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, out)
}
r4_gene_summary <- summarise_robust_models(gene_models_hc3, selected_gene_means, selected_gene_pairs, "GENE")
r4_module_summary <- summarise_robust_models(module_models_hc3, selected_module_means, selected_module_pairs, "MODULE")

# ---- 11. Result4 MIN20/MIN50 candidate slope sensitivity ---------------------
check_cols(r4_candidates, c("candidate_id", "gene_symbol", "pathology", "analysis_celltype",
                            "threshold", "beta_full_recomputed", "n_LODO_success",
                            "n_LODO_same_direction", "n_LODO_sign_flips"),
           "Stage5.1 candidate robustness matrix")
r4_candidates$beta_full_recomputed_numeric <- num(r4_candidates$beta_full_recomputed)
r4_candidates$beta_direction <- dir_from_num(r4_candidates$beta_full_recomputed_numeric)
r4_candidates$LODO_direction_fraction <- ifelse(num(r4_candidates$n_LODO_success) > 0,
  num(r4_candidates$n_LODO_same_direction) / num(r4_candidates$n_LODO_success), NA_real_)
r4_candidates$LODO_all_same_direction <- !is.na(r4_candidates$LODO_direction_fraction) &
  r4_candidates$LODO_direction_fraction == 1
candidate_split <- split(r4_candidates, r4_candidates$candidate_id)
candidate_sensitivity <- do.call(rbind, lapply(names(candidate_split), function(k) {
  d <- candidate_split[[k]]
  a <- d[d$threshold == "MIN20", , drop = FALSE]
  b <- d[d$threshold == "MIN50", , drop = FALSE]
  if (nrow(a) != 1 || nrow(b) != 1) {
    return(data.frame(
      candidate_id = k, gene_symbol = NA_character_, pathology = NA_character_,
      analysis_celltype = NA_character_, MIN20_MIN50_pair_valid = FALSE,
      beta_direction_MIN20 = NA_character_, beta_direction_MIN50 = NA_character_,
      beta_direction_concordant = NA, beta_MIN20 = NA_real_, beta_MIN50 = NA_real_,
      abs_beta_difference = NA_real_, LODO_fraction_MIN20 = NA_real_,
      LODO_fraction_MIN50 = NA_real_, LODO_sign_flips_MIN20 = NA_real_,
      LODO_sign_flips_MIN50 = NA_real_,
      interpretation = "Missing or duplicated threshold row; manual audit required",
      stringsAsFactors = FALSE))
  }
  da <- a$beta_direction; db <- b$beta_direction
  data.frame(
    candidate_id = k, gene_symbol = a$gene_symbol, pathology = a$pathology,
    analysis_celltype = a$analysis_celltype,
    MIN20_MIN50_pair_valid = TRUE,
    beta_direction_MIN20 = da, beta_direction_MIN50 = db,
    beta_direction_concordant = da == db,
    beta_MIN20 = a$beta_full_recomputed_numeric,
    beta_MIN50 = b$beta_full_recomputed_numeric,
    abs_beta_difference = abs(a$beta_full_recomputed_numeric - b$beta_full_recomputed_numeric),
    LODO_fraction_MIN20 = a$LODO_direction_fraction,
    LODO_fraction_MIN50 = b$LODO_direction_fraction,
    LODO_sign_flips_MIN20 = a$n_LODO_sign_flips,
    LODO_sign_flips_MIN50 = b$n_LODO_sign_flips,
    interpretation = "MIN20/MIN50 are threshold sensitivity analyses within the same SEA-AD cohort, not independent replications.",
    stringsAsFactors = FALSE
  )
}))
row.names(candidate_sensitivity) <- NULL

# ---- 12. Within-module transcript co-variation summaries --------------------
check_cols(edge20, c("threshold", "analysis_celltype", "module", "gene_A", "gene_B",
                     "spearman_rho", "PValue", "FDR_global_all_edges",
                     "FDR_within_celltype_module"), "Stage5.2 MIN20 within-module edges")
check_cols(edge50, c("threshold", "analysis_celltype", "module", "gene_A", "gene_B",
                     "spearman_rho", "PValue", "FDR_global_all_edges",
                     "FDR_within_celltype_module"), "Stage5.2 MIN50 within-module edges")
edge20$threshold <- "MIN20"
edge50$threshold <- "MIN50"
within_edges <- rbind(edge20, edge50)
within_edges$rho_numeric <- num(within_edges$spearman_rho)
within_edges$FDR_global_numeric <- num(within_edges$FDR_global_all_edges)
within_edges$FDR_module_numeric <- num(within_edges$FDR_within_celltype_module)
within_split <- split(within_edges,
  interaction(within_edges$threshold, within_edges$analysis_celltype, within_edges$module,
              drop = TRUE, lex.order = TRUE))
within_summary <- do.call(rbind, lapply(names(within_split), function(k) {
  d <- within_split[[k]]
  data.frame(
    group_key = k, threshold = d$threshold[1],
    analysis_celltype = d$analysis_celltype[1], module = d$module[1],
    n_edges = nrow(d), n_positive = sum(d$rho_numeric > 0, na.rm = TRUE),
    n_negative = sum(d$rho_numeric < 0, na.rm = TRUE),
    median_rho = median(d$rho_numeric, na.rm = TRUE),
    median_abs_rho = median(abs(d$rho_numeric), na.rm = TRUE),
    n_global_FDR_lt_0_05 = sum(d$FDR_global_numeric < 0.05, na.rm = TRUE),
    n_module_celltype_FDR_lt_0_05 = sum(d$FDR_module_numeric < 0.05, na.rm = TRUE),
    interpretation_boundary = "Within-cell-type transcript co-variation; not a biochemical reaction, enzyme activity, metabolite flux or causal interaction.",
    stringsAsFactors = FALSE
  )
}))
row.names(within_summary) <- NULL

# ---- 13. Cross-disease direction ledger and heterogeneity classification -----
combat_ledger <- data.frame(
  analyte = combat$Metabolite, source = "COMBAT", disease_context = "Severe trauma",
  compartment = combat$compartment_label, comparison = combat$comparison,
  timepoint = combat[["Time point"]], direction = combat$direction,
  effect_metric = "Log2 estimate", effect_value = combat$Log2_estimate_numeric,
  lower_CI = combat$CI_lower_numeric, upper_CI = combat$CI_upper_numeric,
  within_q = combat$within_q_numeric, global_q = combat$global_q_numeric,
  evidence_class = "Inferential longitudinal metabolite contrast",
  interpretation_boundary = combat$independence_note, stringsAsFactors = FALSE
)
pamper_ledger <- data.frame(
  analyte = pamper$Protein, source = "PAMPer", disease_context = "Severe trauma",
  compartment = pamper$compartment_label, comparison = "24h/72h versus ED",
  timepoint = pamper[["Time point"]], direction = pamper$direction,
  effect_metric = "Fold change protein abundance", effect_value = pamper$fold_change_numeric,
  lower_CI = NA_real_, upper_CI = NA_real_, within_q = pamper$within_q_numeric,
  global_q = pamper$global_q_numeric, evidence_class = "Inferential protein-abundance contrast",
  interpretation_boundary = pamper$evidence_boundary, stringsAsFactors = FALSE
)
human_ledger <- data.frame(
  analyte = human_direction$analyte, source = paste0("Human AD external source row ", human_direction$source_row_index),
  disease_context = "Alzheimer's disease", compartment = human_direction$compartment,
  comparison = human_direction$comparator, timepoint = NA_character_,
  direction = human_direction$direction, effect_metric = "Published statistic / qualitative direction",
  effect_value = NA_real_, lower_CI = NA_real_, upper_CI = NA_real_,
  within_q = NA_real_, global_q = NA_real_, evidence_class = human_direction$evidence_class,
  interpretation_boundary = human_direction$evidence_boundary, stringsAsFactors = FALSE
)
tgf_ledger <- data.frame(
  analyte = tgf$compound, source = paste0("TgF344-AD ", tgf$feature_id),
  disease_context = "AD rat model", compartment = "Brain HILIC positive-ion candidate feature",
  comparison = "TgF344-AD genotype contrast as frozen in Result3 supplement",
  timepoint = NA_character_,
  direction = ifelse(tgf$same_direction_recomputed, tgf$PQN_direction,
                     "Discordant between normalizations"),
  effect_metric = "logFC (PQN and median normalization)",
  effect_value = tgf$logFC_PQN_numeric, lower_CI = NA_real_, upper_CI = NA_real_,
  within_q = num(tgf$P.Value_PQN), global_q = num(tgf$adj.P.Val_PQN),
  evidence_class = "MS1 / exact-mass candidate; not validated identity",
  interpretation_boundary = tgf$interpretation_boundary, stringsAsFactors = FALSE
)
evidence_ledger <- rbind(combat_ledger, pamper_ledger, human_ledger, tgf_ledger)

# Compact comparison matrix. It deliberately distinguishes disease comparators,
# assay layers and candidate-only observations rather than calculating a pooled effect.
combat_get <- function(met) combat_summary[combat_summary$metabolite == met, , drop = FALSE]
pamper_get <- function(prot) pamper_summary[pamper_summary$protein == prot, , drop = FALSE]
tgf_get <- function(comp) tgf[tgf$compound == comp, , drop = FALSE]
trp_c <- combat_get("L_Tryptophan")
kyn_c <- combat_get("Kynurenine")
nam_c <- combat_get("Nicotinamide")
pam_nampt <- pamper_get("NAMPT")
pam_haao <- pamper_get("HAAO")
tgf_3hk <- tgf_get("3-Hydroxykynurenine")
tgf_kyn <- tgf_get("Kynurenine")
tgf_kyna <- tgf_get("Kynurenic acid")
tgf_1mna <- tgf_get("N1-Methylnicotinamide")
comparison_matrix <- data.frame(
  analyte = c("L-tryptophan", "L-tryptophan", "L-tryptophan", "L-tryptophan",
              "Kynurenine", "Kynurenine", "Kynurenine", "3-hydroxykynurenine",
              "3-hydroxykynurenine", "Kynurenic acid", "Kynurenic acid",
              "NAD+", "NAD+", "NAD+", "Nicotinamide", "NAMPT", "HAAO",
              "1-methylnicotinamide"),
  source = c("COMBAT", "AD peripheral meta-analysis", "Knight-C4/ROSMAP-C1", "TgF344-AD",
             "COMBAT", "AD peripheral/central meta-analysis", "TgF344-AD",
             "AD CSF meta-analysis", "TgF344-AD", "AD CSF meta-analysis",
             "AD peripheral meta-analysis", "Human AD brain subtypes",
             "Trauma cohorts", "TgF344-AD C18", "COMBAT", "PAMPer", "PAMPer",
             "Human AD overlap list / TgF344 candidate features"),
  compartment = c("Trauma cohort; specimen not specified", "Peripheral blood",
                  "Brain molecular subtype", "Rat brain HILIC candidate",
                  "Trauma cohort; specimen not specified", "Peripheral/central literature",
                  "Rat brain HILIC candidate", "CSF", "Rat brain HILIC candidate",
                  "CSF", "Peripheral blood", "Human AD brain",
                  "Trauma cohort", "Rat brain C18 candidate",
                  "Trauma cohort; specimen not specified", "Trauma cohort; specimen not specified",
                  "Trauma cohort; specimen not specified", "AD brain / rat brain candidate"),
  direction = c(
    if (nrow(trp_c)) paste0("Lower at ", trp_c$n_lower_estimates, "/", trp_c$n_timepoints,
                            " time points; within-q<0.05 at ", trp_c$n_within_FDR_significant, "/", trp_c$n_timepoints) else "Unavailable",
    "Lower", "Higher", if (nrow(tgf[tgf$compound == "Tryptophan",])) "Higher candidate" else "Not available",
    if (nrow(kyn_c)) paste0("Time-dependent; within-q<0.05 at ", kyn_c$n_within_FDR_significant, "/", kyn_c$n_timepoints) else "Unavailable",
    "No overall AD-control difference; peripheral KYN/TRP ratio higher",
    if (nrow(tgf_kyn)) paste0(tgf_kyn$PQN_direction[1], " candidate; FDR not significant") else "Not available",
    "Lower", if (nrow(tgf_3hk)) paste0(tgf_3hk$PQN_direction[1], " candidate; FDR not significant") else "Not available",
    "Higher", "Lower", "Lower in Knight-C4 and ROSMAP-C1 versus other AD subtypes",
    "No direct NAD+/NADH pool measurement in COMBAT/PAMPer",
    "MS1 exact-mass compatible only; no quantitative genotype contrast",
    if (nrow(nam_c)) paste0("Lower at ", nam_c$n_lower_estimates, "/", nam_c$n_timepoints,
                            " time points; within-q<0.05 at ", nam_c$n_within_FDR_significant, "/", nam_c$n_timepoints) else "Unavailable",
    if (nrow(pam_nampt)) paste0("Higher protein abundance at 24h and 72h; significant at ",
                                pam_nampt$n_both_FDR_significant, "/", pam_nampt$n_timepoints) else "Unavailable",
    if (nrow(pam_haao)) paste0("Higher protein abundance at 24h and 72h; significant at ",
                               pam_haao$n_both_FDR_significant, "/", pam_haao$n_timepoints) else "Unavailable",
    if (nrow(tgf_1mna)) paste0("Multiple candidate features show mixed directions; no FDR-significant feature") else "List-level higher in human AD"
  ),
  evidence_class = c("Inferential longitudinal metabolite", "External meta-analysis",
                     "Published quantitative subtype signal", "MS1 candidate",
                     "Inferential longitudinal metabolite", "External meta-analysis",
                     "MS1 candidate", "External meta-analysis", "MS1 candidate",
                     "External meta-analysis", "External meta-analysis",
                     "Published quantitative subtype signal", "Not directly measured",
                     "MS1 exact-mass compatibility", "Inferential metabolite",
                     "Inferential protein abundance", "Inferential protein abundance",
                     "List-level plus MS1 candidates"),
  comparability_note = c(
    "Within one trauma cohort; repeated time points are not independent.",
    "AD versus control pooled peripheral literature.",
    "Subtype versus other AD subtypes, not AD versus control.",
    "Candidate feature; no FDR support.",
    "Within one trauma cohort; time-dependent direction.",
    "No overall KYN case-control difference; ratio and biomarker association are separate endpoints.",
    "Candidate feature; no FDR support.",
    "External CSF meta-analysis.",
    "Candidate feature; no FDR support.",
    "External CSF meta-analysis.",
    "External peripheral blood meta-analysis.",
    "Direct human brain metabolite signal, but subtype contrast.",
    "No direct trauma NAD pool measurement; cannot infer shared depletion.",
    "MS1 exact-mass only; no RT/MS2 confirmation and no group-level test.",
    "NAM is not equivalent to NAD+ pool.",
    "Protein abundance is not enzyme activity or NAD flux.",
    "Protein abundance is not enzyme activity or NAD flux.",
    "1-MNA list-level evidence and TgF MS1 features are not confirmed quantitative 1-MNA measurements."
  ),
  stringsAsFactors = FALSE
)

heterogeneity_summary <- data.frame(
  analyte_or_axis = c("L-tryptophan", "Kynurenine", "Kynurenic acid", "3-hydroxykynurenine",
                      "NAD+ pool", "Nicotinamide / 1-MNA", "NAMPT / HAAO proteins"),
  observed_pattern = c(
    "Lower in COMBAT and AD peripheral meta-analysis, but higher in Knight-C4/ROSMAP-C1 AD brain subtypes.",
    "Time-dependent COMBAT trajectory; external AD meta-analysis found no overall KYN group difference; plasma-CSF association is a separate endpoint.",
    "Opposite directions reported between AD CSF (higher) and peripheral blood (lower).",
    "Lower in AD CSF meta-analysis; TgF344 candidate direction is concordant but not FDR-significant.",
    "Lower in published human AD brain subtypes; trauma cohorts lack direct NAD+/NADH pool measurement; TgF344 C18 signal is MS1 exact-mass compatibility only.",
    "COMBAT nicotinamide is lower over several trauma time points; human 1-MNA evidence is list-level; TgF344 candidate features are chemically unconfirmed and directionally mixed.",
    "PAMPer NAMPT and HAAO protein abundance is higher; this does not establish enzyme activity, NAD pool change or flux."
  ),
  classification = c(
    "Disease/compartment/comparator-dependent direction",
    "Temporal and endpoint heterogeneity",
    "Compartment-opposite direction in external AD literature",
    "Directionally compatible evidence with different evidence tiers",
    "Insufficient direct cross-disease pool comparability",
    "Analyte identity and evidence-tier heterogeneity",
    "Protein-abundance signal; no direct matched AD enzyme-activity comparison"
  ),
  inference_limit = c(
    "No formal tissue-by-disease interaction can be estimated from these aggregate published and cohort-level summaries.",
    "Do not treat repeated COMBAT time points as independent observations or infer a global AD KYN increase.",
    "Do not infer CSF-to-blood transport or flux from opposing group directions.",
    "TgF344 feature is an MS1 candidate; no FDR significance.",
    "No common NAD+ depletion claim is supported.",
    "NAM, 1-MNA and trigonelline are distinct analytes; list-level signals are not quantitative metabolite measurements.",
    "Transcript/protein abundance is not equivalent to catalytic activity or pathway flux."
  ),
  stringsAsFactors = FALSE
)

# Compartment matrix includes only evidence with an explicit biological compartment.
compartment_matrix <- human_direction[
  human_direction$compartment != "Biochemical context" &
  human_direction$direction != "Not a disease direction", , drop = FALSE
]

# ---- 14. Global pathway context and provenance --------------------------------
global_pathway <- src[["S02_TraumaPathwayRank"]]
# Keep the unbiased screen visible: NAD+ core metabolism must not be represented
# as the top trauma-wide pathway.
global_pathway <- global_pathway[order(num(global_pathway$priority_rank)), , drop = FALSE]

input_provenance <- data.frame(
  input_label = input_labels,
  file = basename(input_paths),
  bytes = file.info(input_paths)$size,
  checksum_type = if (requireNamespace("openssl", quietly = TRUE)) "SHA-256" else "MD5 fallback",
  checksum = vapply(input_paths, sha256_file, character(1)),
  status = "FROZEN_INPUT",
  stringsAsFactors = FALSE
)

# ---- 15. QC checklist ----------------------------------------------------------
qcr <- list()
add_qc <- function(item, observed, pass, note) {
  qcr[[length(qcr) + 1L]] <<- data.frame(
    qc_item = item, observed = as.character(observed),
    status = if (isTRUE(pass)) "PASS" else "FAIL",
    note = note, stringsAsFactors = FALSE
  )
}
add_qc("All bundled input files present", paste0(length(input_paths) - length(missing_inputs), "/", length(input_paths)), length(missing_inputs) == 0,
       "Four frozen upstream input files were found.")
add_qc("Result3 supplementary sheets parsed", length(src),
       length(src) == 18, "Expected 18 extracted supplementary sheets.")
add_qc("COMBAT NAD-related contrasts", nrow(combat),
       nrow(combat) == 40, "Expected 4 analytes x 10 time points.")
add_qc("COMBAT q values within [0,1]",
       paste(sum(!is.na(combat$within_q_numeric)), "within-q values"),
       all(combat$within_q_numeric >= 0 & combat$within_q_numeric <= 1, na.rm = TRUE) &&
         all(combat$global_q_numeric >= 0 & combat$global_q_numeric <= 1, na.rm = TRUE),
       "Stored q values are checked, not recalculated from selected subsets.")
add_qc("PAMPer protein contrasts", nrow(pamper),
       nrow(pamper) == 12, "Expected 6 proteins x 2 time points.")
add_qc("TgF344 HILIC candidate features", nrow(tgf),
       nrow(tgf) == 12, "Expected 12 frozen candidate features.")
add_qc("TgF344 normalization direction concordance",
       paste0(sum(tgf$same_direction_recomputed, na.rm = TRUE), "/", nrow(tgf)),
       all(tgf$same_direction_recomputed == tgf$same_direction_source, na.rm = TRUE),
       "Recomputed direction concordance must match the frozen source flag.")
add_qc("Human AD external evidence rows", nrow(human_raw),
       nrow(human_raw) == 9, "Nine source-level external evidence rows retained.")
add_qc("Result4 robust gene models HC3", nrow(gene_models_hc3),
       nrow(gene_models_hc3) > 0, "Only HC3 inferential rows are used for the primary direction summary.")
add_qc("Result4 robust module models HC3", nrow(module_models_hc3),
       nrow(module_models_hc3) > 0, "Only HC3 inferential rows are used for the primary direction summary.")
add_qc("Stage4 gene category means matched", nrow(selected_gene_means),
       nrow(selected_gene_means) > 0 &&
         all(gene_models_hc3$model_key %in% selected_gene_means$model_key),
       "Every retained HC3 gene model must have corresponding category means.")
add_qc("Stage4 module category means matched", nrow(selected_module_means),
       nrow(selected_module_means) > 0 &&
         all(module_models_hc3$model_key %in% selected_module_means$model_key),
       "Every retained HC3 module model must have corresponding category means.")
add_qc("Candidate MIN20/MIN50 pairs", nrow(candidate_sensitivity),
       all(candidate_sensitivity$MIN20_MIN50_pair_valid),
       "Each candidate must have exactly one row at each sensitivity threshold.")
add_qc("Within-module correlation edges", nrow(within_edges),
       nrow(within_edges) == nrow(edge20) + nrow(edge50) &&
         all(within_edges$rho_numeric >= -1 & within_edges$rho_numeric <= 1, na.rm = TRUE),
       "Edge-level transcript co-variation remains distinct from biochemical reactions.")
add_qc("Within-module q values within [0,1]",
       nrow(within_edges),
       all(within_edges$FDR_global_numeric >= 0 & within_edges$FDR_global_numeric <= 1, na.rm = TRUE) &&
         all(within_edges$FDR_module_numeric >= 0 & within_edges$FDR_module_numeric <= 1, na.rm = TRUE),
       "Stored global and module-celltype FDR values are range-checked.")
add_qc("No direct trauma NAD pool claim",
       "COMBAT/PAMPer direct NAD+/NADH pool not measured",
       TRUE, "Direct NAD pool, NADH, NADP(H), enzyme activity and flux are not inferred.")
add_qc("MIN20/MIN50 independence boundary",
       "Same SEA-AD donor cohort",
       TRUE, "Thresholds are sensitivity analyses, not independent replications.")
add_qc("Unbiased trauma pathway ranking retained",
       paste0("NAD+ core metabolism rank ", global_pathway$priority_rank[global_pathway$pathway_name == "NAD+ core metabolism"]),
       any(global_pathway$pathway_name == "NAD+ core metabolism") &&
         any(global_pathway$pathway_name == "Amino acid metabolism"),
       "The global screen is retained before NAD-focused interpretation.")
qc <- do.call(rbind, qcr)
row.names(qc) <- NULL
qc_pass <- all(qc$status == "PASS")
write_csv_utf8(qc, file.path(OUTPUT_DIR, "17_Stage5_3_R_QC_Checklist.csv"))
writeLines(c("# Stage 5.3 R QC report", "",
  paste0("- R version: ", R.version.string),
  paste0("- Run time: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  paste0("- Overall QC: ", if (qc_pass) "PASS" else "FAIL"),
  "", apply(qc, 1, function(z) paste0("- **", z[["qc_item"]], "** — ",
      z[["observed"]], " [", z[["status"]], "]: ", z[["note"]]))
), file.path(OUTPUT_DIR, "Stage5_3_R_QC_Report.md"), useBytes = TRUE)
if (!qc_pass) {
  log_msg("QC FAILED. Stage 5.3 is not eligible for freeze. See 17_Stage5_3_R_QC_Checklist.csv.")
  stop("Stage 5.3 R QC failed. Correct the failed checks before freezing.", call. = FALSE)
}
log_msg("All ", nrow(qc), " R QC checks passed.")

# ---- 16. Figures --------------------------------------------------------------
save_plot_bundle <- function(plot, stem, width, height) {
  ggsave(file.path(OUTPUT_DIR, paste0(stem, ".pdf")), plot = plot,
         width = width, height = height, units = "in", device = "pdf", bg = "white")
  ggsave(file.path(OUTPUT_DIR, paste0(stem, ".png")), plot = plot,
         width = width, height = height, units = "in", dpi = 300, bg = "white")
  ggsave(file.path(OUTPUT_DIR, paste0(stem, ".tiff")), plot = plot,
         width = width, height = height, units = "in", dpi = 600,
         device = "tiff", compression = "lzw", bg = "white")
}

# A. Evidence direction/compartment map (explicitly descriptive, not pooled).
plot_dat <- comparison_matrix
plot_dat$direction_class <- ifelse(grepl("^Higher", plot_dat$direction), "Higher",
  ifelse(grepl("^Lower", plot_dat$direction), "Lower",
  ifelse(grepl("opposite|mixed|time-dependent|candidate features", plot_dat$direction, ignore.case = TRUE),
         "Mixed / context-dependent", "Not directly comparable / not measured")))
plot_dat$analyte <- factor(plot_dat$analyte,
  levels = rev(unique(plot_dat$analyte)))
plot_dat$compartment <- factor(plot_dat$compartment, levels = unique(plot_dat$compartment))
pA <- ggplot(plot_dat, aes(x = compartment, y = analyte, colour = direction_class)) +
  geom_point(size = 4, alpha = 0.9) +
  scale_colour_manual(values = c("Higher" = "#C65D4B", "Lower" = "#2B6F9C",
    "Mixed / context-dependent" = "#8A6BBE",
    "Not directly comparable / not measured" = "#8A929B")) +
  labs(title = "Cross-disease direction and compartment evidence",
       subtitle = "Evidence classes and comparators remain separate; no cross-study effect pooling",
       x = NULL, y = NULL, colour = "Direction") +
  theme_bw(base_size = 10) +
  theme(axis.text.x = element_text(angle = 28, hjust = 1),
        panel.grid.minor = element_blank(),
        legend.position = "bottom",
        plot.title = element_text(face = "bold"))
save_plot_bundle(pA, "Figure5_3A_Direction_Compartment_Map_R", 13, 8)

# B. COMBAT longitudinal estimates with frozen confidence intervals.
combat_plot <- combat
combat_plot$Metabolite <- factor(combat_plot$Metabolite,
  levels = c("L_Tryptophan", "Nicotinamide", "Kynurenine", "N__Formylkynurenine"))
combat_plot[["Time point"]] <- factor(combat_plot[["Time point"]], levels = time_levels)
pB <- ggplot(combat_plot, aes(x = `Time point`, y = Log2_estimate_numeric, group = Metabolite)) +
  geom_hline(yintercept = 0, linetype = 2, colour = "grey55") +
  geom_errorbar(aes(ymin = CI_lower_numeric, ymax = CI_upper_numeric),
                width = 0.14, colour = "#426B85") +
  geom_line(colour = "#426B85", linewidth = 0.65) +
  geom_point(aes(fill = within_FDR_significant), shape = 21, size = 2.7,
             colour = "#27485E", stroke = 0.4) +
  scale_fill_manual(values = c("FALSE" = "white", "TRUE" = "#D97757"),
                    labels = c("FALSE" = "Within-contrast q >= 0.05",
                               "TRUE" = "Within-contrast q < 0.05")) +
  facet_wrap(~ Metabolite, scales = "free_y", ncol = 2) +
  labs(title = "COMBAT longitudinal metabolite contrasts",
       subtitle = "Frozen log2 estimates and 95% CIs; repeated time points belong to one cohort",
       x = "Injury time point (Field reference)", y = "Log2 estimate",
       fill = "Within-contrast FDR") +
  theme_bw(base_size = 10) +
  theme(axis.text.x = element_text(angle = 35, hjust = 1),
        panel.grid.minor = element_blank(),
        strip.text = element_text(face = "bold"),
        plot.title = element_text(face = "bold"),
        legend.position = "bottom")
save_plot_bundle(pB, "Figure5_3B_COMBAT_Longitudinal_Trajectories_R", 12, 8)

# C. SEA-AD robust HC3 gene category means (same cohort across thresholds).
if (nrow(selected_gene_means)) {
  selected_gene_means$threshold <- factor(selected_gene_means$threshold, levels = c("MIN20", "MIN50"))
  selected_gene_means$pathology_level_label <- factor(
    selected_gene_means$pathology_level_label,
    levels = unique(selected_gene_means$pathology_level_label[order(selected_gene_means$pathology_level)])
  )
  selected_gene_means$facet_label <- paste(selected_gene_means$feature,
                                            selected_gene_means$analysis_celltype, sep = " | ")
  pC <- ggplot(selected_gene_means,
      aes(x = pathology_level_label, y = adjusted_mean, colour = threshold, group = threshold)) +
    geom_hline(yintercept = 0, linetype = 2, colour = "grey60") +
    geom_errorbar(aes(ymin = CI95_low, ymax = CI95_high),
                  width = 0.12, position = position_dodge(width = 0.35)) +
    geom_point(size = 2.5, position = position_dodge(width = 0.35)) +
    facet_wrap(~ facet_label, scales = "free_y") +
    scale_colour_manual(values = c("MIN20" = "#2B6F9C", "MIN50" = "#2C9A70")) +
    labs(title = "SEA-AD pathology-associated cell-type expression deltas",
         subtitle = "HC3 adjusted category means; MIN20/MIN50 are same-cohort sensitivity thresholds",
         x = "Pathology category", y = "Adjusted LEC-minus-HIP delta",
         colour = "Threshold") +
    theme_bw(base_size = 9) +
    theme(axis.text.x = element_text(angle = 30, hjust = 1),
          panel.grid.minor = element_blank(),
          strip.text = element_text(face = "bold", size = 8),
          legend.position = "bottom",
          plot.title = element_text(face = "bold"))
  save_plot_bundle(pC, "Figure5_3C_SEAAD_CellType_Pathology_Directions_R", 13, 8)
}

# S5.3A. TgF344-AD candidate normalization concordance.
pS1 <- ggplot(tgf, aes(x = logFC_PQN_numeric, y = logFC_Median_numeric,
                       colour = FDR_both_lt_0_05)) +
  geom_abline(intercept = 0, slope = 1, linetype = 2, colour = "grey50") +
  geom_hline(yintercept = 0, colour = "grey75") +
  geom_vline(xintercept = 0, colour = "grey75") +
  geom_point(size = 3) +
  geom_text(aes(label = feature_id), nudge_y = 0.045, size = 2.6, check_overlap = TRUE) +
  scale_colour_manual(values = c("FALSE" = "#397A9B", "TRUE" = "#B65D4A")) +
  labs(title = "TgF344-AD HILIC candidate direction across normalizations",
       subtitle = paste0(sum(tgf$same_direction_recomputed), "/", nrow(tgf),
                         " candidates direction-concordant; none FDR-significant under both normalizations"),
       x = "logFC (PQN)", y = "logFC (median normalization)",
       colour = "FDR < 0.05\nunder both") +
  theme_bw(base_size = 10) +
  theme(legend.position = "bottom", plot.title = element_text(face = "bold"))
save_plot_bundle(pS1, "FigureS5_3A_TgF344_Candidate_Directions_R", 9, 7)

# S5.3B. AD lipid context: peripheral class/feature group contrasts only.
lipid_plot <- lipid_context[lipid_context$analysis_level %in% c("Peripheral class", "Peripheral feature") &
                              !is.na(lipid_context$fold_change), , drop = FALSE]
if (nrow(lipid_plot)) {
  lipid_plot$log2FC <- log2(lipid_plot$fold_change)
  lipid_plot$feature <- factor(lipid_plot$feature,
    levels = lipid_plot$feature[order(lipid_plot$log2FC)])
  pS2 <- ggplot(lipid_plot, aes(x = log2FC, y = feature, colour = global_q < 0.05)) +
    geom_vline(xintercept = 0, linetype = 2, colour = "grey55") +
    geom_point(size = 2.7) +
    facet_wrap(~ compartment, scales = "free_y") +
    scale_colour_manual(values = c("FALSE" = "#7D8790", "TRUE" = "#2C7A68")) +
    labs(title = "AD peripheral lipid class and feature context",
         subtitle = "Adjacent metabolic context only; not direct NAD+ evidence",
         x = "log2 fold change (AD / HC)", y = NULL,
         colour = "Global q < 0.05") +
    theme_bw(base_size = 9) +
    theme(panel.grid.minor = element_blank(),
          axis.text.y = element_text(size = 7),
          strip.text = element_text(face = "bold"),
          legend.position = "bottom",
          plot.title = element_text(face = "bold"))
  save_plot_bundle(pS2, "FigureS5_3B_AD_Lipid_Compartment_Context_R", 10, 8)
}

# ---- 17. Export all tables, workbook, manifest and pending-freeze status ------
tables <- list(
  "01_COMBAT_Directions" = combat,
  "02_COMBAT_Summary" = combat_summary,
  "03_PAMPer_Directions" = pamper,
  "04_PAMPer_Summary" = pamper_summary,
  "05_HumanAD_Directions" = human_direction,
  "06_TgF_Candidates" = tgf,
  "07_TgF_Summary" = tgf_summary,
  "08_AD_Lipid_Context" = lipid_context,
  "09_R4_Gene_Summary" = r4_gene_summary,
  "10_R4_Module_Summary" = r4_module_summary,
  "11_R4_Gene_CategoryMeans" = selected_gene_means,
  "12_R4_Gene_Pairwise" = selected_gene_pairs,
  "13_R4_Module_CategoryMeans" = selected_module_means,
  "14_R4_Module_Pairwise" = selected_module_pairs,
  "15_R4_Candidate_Sensitivity" = candidate_sensitivity,
  "16_R4_WithinModule_Summary" = within_summary,
  "17_CrossDisease_Matrix" = comparison_matrix,
  "18_Heterogeneity_Summary" = heterogeneity_summary,
  "19_Compartment_Matrix" = compartment_matrix,
  "20_Evidence_Ledger" = evidence_ledger,
  "21_Global_Trauma_Pathway" = global_pathway,
  "22_R3_Module_Scores" = r3_module_scores,
  "23_R3_R4_Crosswalk" = r4_crosswalk,
  "24_R3_Evidence_Units" = r3_units,
  "25_Input_Provenance" = input_provenance,
  "26_QC_Checklist" = qc
)
for (nm in names(tables)) write_csv_utf8(tables[[nm]], file.path(OUTPUT_DIR, paste0(nm, ".csv")))

wb_path <- file.path(OUTPUT_DIR, "Stage5_3_R_Analysis_v1_0_2.xlsx")
sheet_names <- substr(names(tables), 1, 31)
sheet_names <- make.unique(sheet_names, sep = "_")
wb <- openxlsx::createWorkbook()
for (i in seq_along(tables)) {
  sh <- sheet_names[i]
  openxlsx::addWorksheet(wb, sh)
  openxlsx::writeDataTable(wb, sh, tables[[i]], withFilter = TRUE, tableStyle = "TableStyleMedium2")
  openxlsx::freezePane(wb, sh, firstRow = TRUE)
  openxlsx::setColWidths(wb, sh, cols = seq_len(max(1, ncol(tables[[i]]))), widths = "auto")
}
openxlsx::saveWorkbook(wb, wb_path, overwrite = TRUE)

# Reproducibility manifest and explicit pending-freeze marker.
manifest <- data.frame(
  item = c("analysis_stage", "script_version", "run_timestamp", "R_version",
           "openxlsx_version", "ggplot2_version", "input_count", "qc_checks",
           "qc_pass", "freeze_status", "upstream_models_refitted", "H5AD_reread",
           "pseudobulk_reextracted", "effect_pooling_performed"),
  value = c("Stage 5.3 Direction and Compartment Heterogeneity",
            "v1.0.2", format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
            R.version.string, as.character(packageVersion("openxlsx")),
            as.character(packageVersion("ggplot2")), length(input_paths),
            nrow(qc), qc_pass, "PENDING_USER_REVIEW",
            "No", "No", "No", "No"),
  stringsAsFactors = FALSE
)
write_csv_utf8(manifest, file.path(OUTPUT_DIR, "00_STAGE5_3_R_MANIFEST.csv"))
writeLines(c(
  "STAGE 5.3 R ANALYSIS STATUS: QC_PASS_PENDING_USER_REVIEW",
  paste0("QC checks passed: ", sum(qc$status == "PASS"), "/", nrow(qc)),
  "This is not yet the frozen manuscript result.",
  "Freeze only after the user reviews the R run log, QC report, and exported tables/figures."
), file.path(OUTPUT_DIR, "FREEZE_STATUS_PENDING_USER_REVIEW.txt"), useBytes = TRUE)

# Archive outputs (excluding the extracted source ZIP directory to keep the archive compact).
zip_path <- file.path(PROJECT_DIR, "Stage5_3_R_Analysis_Output_v1_0_2.zip")
out_files <- list.files(OUTPUT_DIR, recursive = TRUE, full.names = TRUE)
out_files <- out_files[!grepl(paste0(.Platform$file.sep, "_Stage4_frozen_extract", .Platform$file.sep), out_files)]
oldwd <- getwd()
setwd(OUTPUT_DIR)
relative_files <- out_files[!dir.exists(out_files)]
relative_files <- substring(relative_files, nchar(OUTPUT_DIR) + 2)
utils::zip(zipfile = zip_path, files = relative_files, flags = "-9")
setwd(oldwd)

log_msg("Stage 5.3 R analysis completed with QC PASS.")
log_msg("Freeze status remains PENDING_USER_REVIEW.")
log_msg("Output directory: ", OUTPUT_DIR)
log_msg("Output ZIP: ", zip_path)
log_msg("Review STAGE5_3_R_RUN_LOG.txt, Stage5_3_R_QC_Report.md and FREEZE_STATUS_PENDING_USER_REVIEW.txt.")
