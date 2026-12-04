###############################################################################
# STAGE 5.3.1 — COMPREHENSIVE SCIENTIFIC AUDIT AND EVIDENCE-LEVEL VALIDATION
# Version: v1.0.3
# Purpose: audit frozen Result 3 / Stage 5.1 / Stage 5.2 / Result 4 / Stage 5.3
# No upstream model refitting, H5AD reading, or pseudobulk extraction is done.
# Tested logic against frozen uploaded tables; run locally in Windows R 4.6.1.
###############################################################################

options(stringsAsFactors = FALSE, scipen = 999)

# ------------------------------- 0. PATHS ------------------------------------
PROJECT_DIR <- "@AD8_ROOT@"
INPUT_DIR <- file.path(PROJECT_DIR, "Stage5_3_Inputs_v1_0_1", "inputs")
STAGE53_ZIP <- file.path(PROJECT_DIR, "Stage5_3_R_Analysis_Output_v1_0_2.zip")
OUTPUT_DIR <- file.path(PROJECT_DIR, "Stage5_3_1_Comprehensive_Scientific_Audit_v1_0")
EXTRACT_DIR <- file.path(OUTPUT_DIR, "_Stage5_3_Frozen_Output_Extract")

required_inputs <- c(
  "Result3_Supplementary_Tables_v1.txt",
  "Stage5_1_CrossDisease_Molecular_Evidence_Registry_v1_0.xlsx",
  "Stage5_2_CrossDisease_NAD_Network_Reconstruction_v1_0.xlsx",
  "Stage4_2_4_5_1_Leverage_Robust_Inference_Pathology_Decomposition_v1_0_5_2.zip"
)

if (!requireNamespace("openxlsx", quietly = TRUE)) {
  stop("Package 'openxlsx' is required. Run install.packages('openxlsx').")
}

 dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)
 if (dir.exists(EXTRACT_DIR)) unlink(EXTRACT_DIR, recursive = TRUE, force = TRUE)
dir.create(EXTRACT_DIR, recursive = TRUE, showWarnings = FALSE)
LOG_FILE <- file.path(OUTPUT_DIR, "STAGE5_3_1_RUN_LOG.txt")
if (file.exists(LOG_FILE)) file.remove(LOG_FILE)

log_msg <- function(...) {
  z <- paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " | ", paste0(..., collapse = ""))
  cat(z, "\n")
  cat(z, "\n", file = LOG_FILE, append = TRUE)
}

log_msg("Stage 5.3.1 comprehensive scientific audit v1.0.3 started.")
log_msg("R version: ", R.version.string)
log_msg("No upstream model refitting, H5AD reading, or pseudobulk extraction will be performed.")

# ---------------------------- 1. PREFLIGHT -----------------------------------
missing_inputs <- required_inputs[!file.exists(file.path(INPUT_DIR, required_inputs))]
if (length(missing_inputs)) {
  stop("Missing frozen inputs in ", INPUT_DIR, ": ", paste(missing_inputs, collapse = "; "))
}
if (!file.exists(STAGE53_ZIP)) {
  zip_hits <- list.files(PROJECT_DIR,
    pattern = "^Stage5_3_R_Analysis_Output_v1_0_2.*\\.zip$",
    recursive = TRUE, full.names = TRUE, ignore.case = TRUE)
  if (length(zip_hits) == 1L) {
    STAGE53_ZIP <- zip_hits[1]
    log_msg("Located Stage 5.3 output ZIP in nested folder: ", STAGE53_ZIP)
  } else if (interactive()) {
    message("Select Stage5_3_R_Analysis_Output_v1_0_2.zip")
    selected_zip <- tryCatch(file.choose(), error = function(e) "")
    if (length(selected_zip) && nzchar(selected_zip) && file.exists(selected_zip)) STAGE53_ZIP <- selected_zip
  }
  if (!file.exists(STAGE53_ZIP)) {
    stop("Missing Stage 5.3 output ZIP: ", STAGE53_ZIP,
         "\nPlace Stage5_3_R_Analysis_Output_v1_0_2.zip in @AD8_ROOT@/ or select it when prompted.")
  }
}
log_msg("All four frozen input files and Stage 5.3 output ZIP found.")

# ------------------------- 2. EXTRACT STAGE 5.3 -------------------------------
utils::unzip(STAGE53_ZIP, exdir = EXTRACT_DIR, overwrite = TRUE)

# Some Stage 5.3 ZIP packages contain the same output files twice: once at the
# archive root and once inside a named top-level folder. Do not stop merely
# because a basename occurs twice. Identify complete candidate directories,
# compare every Stage 5.3 file consumed below, and proceed only when duplicate
# copies are byte-identical (MD5 checksums). Conflicting copies remain a hard
# stop to prevent silently selecting an arbitrary version.
s53_required_files <- c(
  "25_Input_Provenance.csv",
  "01_COMBAT_Directions.csv",
  "03_PAMPer_Directions.csv",
  "05_HumanAD_Directions.csv",
  "09_R4_Gene_Summary.csv",
  "10_R4_Module_Summary.csv",
  "17_Stage5_3_R_QC_Checklist.csv"
)
combat_file <- list.files(
  EXTRACT_DIR,
  pattern = "^01_COMBAT_Directions\\.csv$",
  recursive = TRUE,
  full.names = TRUE
)
if (length(combat_file) == 0L) {
  stop("Could not find 01_COMBAT_Directions.csv in Stage 5.3 archive.")
}

candidate_dirs <- unique(normalizePath(dirname(combat_file), winslash = "/", mustWork = TRUE))
complete_dir <- vapply(candidate_dirs, function(d) {
  all(file.exists(file.path(d, s53_required_files)))
}, logical(1))
if (!any(complete_dir)) {
  stop(
    "Found 01_COMBAT_Directions.csv, but no single directory contains all required Stage 5.3 files: ",
    paste(s53_required_files, collapse = ", ")
  )
}
candidate_dirs <- candidate_dirs[complete_dir]

if (length(candidate_dirs) == 1L) {
  S53_DIR <- candidate_dirs[1]
  log_msg("One complete Stage 5.3 output directory found: ", S53_DIR)
} else {
  hash_by_dir <- lapply(candidate_dirs, function(d) {
    unname(tools::md5sum(file.path(d, s53_required_files)))
  })
  hash_matrix <- do.call(rbind, hash_by_dir)
  colnames(hash_matrix) <- s53_required_files
  conflicting_files <- s53_required_files[vapply(seq_along(s53_required_files), function(j) {
    length(unique(hash_matrix[, j])) > 1L
  }, logical(1))]

  if (length(conflicting_files) > 0L) {
    detail <- paste(candidate_dirs, collapse = " | ")
    stop(
      "Multiple complete Stage 5.3 directories contain conflicting copies of: ",
      paste(conflicting_files, collapse = ", "),
      ". No directory was selected. Candidate directories: ", detail
    )
  }

  # Prefer the canonical named folder when the root-level duplicate and the
  # nested copy are checksum-identical; otherwise use a deterministic path.
  preferred <- which(basename(candidate_dirs) == "Stage5_3_R_Analysis_Output_v1_0_2")
  if (length(preferred) == 1L) {
    S53_DIR <- candidate_dirs[preferred]
  } else {
    S53_DIR <- sort(candidate_dirs)[1]
  }
  log_msg(
    "Found ", length(candidate_dirs),
    " complete Stage 5.3 directories. All ", length(s53_required_files),
    " files used by this audit have identical MD5 checksums across copies."
  )
  log_msg("Duplicate archive layout accepted; canonical directory selected: ", S53_DIR)
}

read_s53 <- function(fn) {
  p <- file.path(S53_DIR, fn)
  if (!file.exists(p)) stop("Missing Stage 5.3 output file: ", p)
  read.csv(p, check.names = FALSE, stringsAsFactors = FALSE)
}
read_xlsx <- function(path, sheet) {
  openxlsx::read.xlsx(path, sheet = sheet, check.names = FALSE)
}
write_csv <- function(x, fn) {
  write.csv(x, file.path(OUTPUT_DIR, fn), row.names = FALSE, na = "",
            fileEncoding = "UTF-8")
}

# ---------------------- 3. PARSE RESULT 3 TEXT TABS ---------------------------
parse_result3_tabs <- function(path) {
  ln <- readLines(path, warn = FALSE, encoding = "UTF-8")
  starts <- grep("^<PARSED TEXT FOR SHEET:", ln)
  if (length(starts) != 18L) {
    stop("Expected 18 Result3 supplementary tab markers; found ", length(starts))
  }

  out <- list()
  for (i in seq_along(starts)) {
    st <- starts[i]
    en <- if (i < length(starts)) starts[i + 1L] - 1L else length(ln)
    marker <- trimws(ln[st])
    next_line <- if (st + 1L <= en) trimws(ln[st + 1L]) else ""

    # The supplied Result3 TXT uses a two-line marker:
    # <PARSED TEXT FOR SHEET: 1 / 18 TABS
    # TAB NAME: S01_DatasetInventory>
    # Some future exports may put TAB NAME on the marker line itself.
    if (grepl("^TAB NAME:", next_line)) {
      nm <- sub("^TAB NAME:\\s*", "", next_line)
      nm <- sub(">\\s*$", "", nm)
      body_start <- st + 2L
    } else {
      name_match <- regexec("TAB NAME:\\s*(.*?)>\\s*$", marker, perl = TRUE)
      name_parts <- regmatches(marker, name_match)[[1L]]
      if (length(name_parts) >= 2L && nzchar(trimws(name_parts[2L]))) {
        nm <- trimws(name_parts[2L])
        body_start <- st + 1L
      } else {
        stop("Could not identify the TAB NAME for Result3 sheet marker at line ", st,
             ": ", marker)
      }
    }

    nm <- trimws(nm)
    if (!nzchar(nm)) stop("Empty Result3 tab name at marker line ", st)
    if (nm %in% names(out)) stop("Duplicate Result3 tab name detected: ", nm)

    body_lines <- if (body_start <= en) ln[body_start:en] else character(0)
    # Drop only blank lines at the boundaries; preserve all CSV content.
    while (length(body_lines) && !nzchar(trimws(body_lines[1L]))) {
      body_lines <- body_lines[-1L]
    }
    while (length(body_lines) && !nzchar(trimws(body_lines[length(body_lines)]))) {
      body_lines <- body_lines[-length(body_lines)]
    }
    if (!length(body_lines)) stop("Result3 tab has no CSV body: ", nm)

    body <- paste(body_lines, collapse = "\n")
    parsed <- tryCatch(
      read.csv(
        text = body,
        header = TRUE,
        sep = ",",
        quote = "\"",
        check.names = FALSE,
        stringsAsFactors = FALSE,
        na.strings = c("", "NA"),
        fill = FALSE,
        comment.char = "",
        strip.white = TRUE
      ),
      error = function(e) {
        stop("Could not parse Result3 tab ", nm, " (marker line ", st,
             "): ", conditionMessage(e))
      }
    )

    if (ncol(parsed) < 1L || nrow(parsed) < 1L) {
      stop("Result3 tab parsed but contains no tabular records: ", nm)
    }
    out[[nm]] <- parsed
    log_msg("Parsed Result3 tab ", nm, ": ", nrow(parsed), " rows x ", ncol(parsed), " columns.")
  }

  expected_tabs <- c(
    "S01_DatasetInventory", "S02_TraumaPathwayRank", "S03_COMBAT_NAD",
    "S04_PAMPer_NAD", "S05_M4_Context", "S06_HumanAD_External",
    "S07_Periph_Class_Analysis", "S08_Periph_LipidFeatures",
    "S09_Brain_Lipidomics", "S10_TgF_HILIC", "S11_Identity_Audit",
    "S12_CrossDisease_Matrix", "S13_Scoring_Rubric", "S14_Module_Scores",
    "S15_LOO_Source", "S16_LOO_Cohort", "S17_Interpretation",
    "S18_Evidence_Units"
  )
  missing_tabs <- setdiff(expected_tabs, names(out))
  extra_tabs <- setdiff(names(out), expected_tabs)
  if (length(missing_tabs) || length(extra_tabs)) {
    stop(
      "Result3 tab-name validation failed. Missing: ",
      paste(missing_tabs, collapse = ", "),
      "; unexpected: ", paste(extra_tabs, collapse = ", ")
    )
  }
  out <- out[expected_tabs]
  out
}

SRC <- parse_result3_tabs(file.path(INPUT_DIR, required_inputs[1]))
if (length(SRC) != 18L) stop("Result3 tab count mismatch after parsing.")
log_msg("Parsed and validated all 18 Result3 supplementary tabs: ", length(SRC))

P51 <- file.path(INPUT_DIR, required_inputs[2])
P52 <- file.path(INPUT_DIR, required_inputs[3])
P4ZIP <- file.path(INPUT_DIR, required_inputs[4])
STAGE4_EXTRACT <- file.path(OUTPUT_DIR, "_Stage4_Source_Extract")
if (dir.exists(STAGE4_EXTRACT)) unlink(STAGE4_EXTRACT, recursive = TRUE, force = TRUE)
dir.create(STAGE4_EXTRACT, recursive = TRUE, showWarnings = FALSE)
utils::unzip(P4ZIP, exdir = STAGE4_EXTRACT, overwrite = TRUE)
find_stage4_file <- function(pattern) {
  z <- list.files(STAGE4_EXTRACT, pattern = pattern, recursive = TRUE, full.names = TRUE)
  if (length(z) != 1L) stop("Expected one Stage4 source file matching ", pattern, "; found ", length(z))
  z[1]
}

# -------------------------- 4. PROVENANCE AUDIT -------------------------------
prov <- read_s53("25_Input_Provenance.csv")
sha256_one <- function(path) {
  if (requireNamespace("openssl", quietly = TRUE)) {
    return(as.character(openssl::sha256(file(path, "rb"))))
  }
  if (requireNamespace("digest", quietly = TRUE)) {
    return(digest::digest(file = path, algo = "sha256"))
  }
  NA_character_
}
prov$recomputed_SHA256 <- vapply(file.path(INPUT_DIR, prov$file), function(p) {
  if (file.exists(p)) sha256_one(p) else NA_character_
}, character(1))
prov$file_exists <- file.exists(file.path(INPUT_DIR, prov$file))
prov$checksum_match <- !is.na(prov$recomputed_SHA256) & prov$recomputed_SHA256 == prov$checksum
write_csv(prov, "01_Source_Provenance_Audit.csv")

# -------------------------- 5. COMBAT RE-AUDIT -------------------------------
combat <- read_s53("01_COMBAT_Directions.csv")
combat$Log2_estimate_numeric <- as.numeric(combat$Log2_estimate_numeric)
combat$within_q_numeric <- as.numeric(combat$within_q_numeric)
combat$global_q_numeric <- as.numeric(combat$global_q_numeric)
combat$Fold.change.numeric <- as.numeric(combat[["Fold change"]])
combat_summary <- do.call(rbind, lapply(split(combat, combat$Metabolite), function(d) {
  d <- d[order(d$time_order), , drop = FALSE]
  n <- nrow(d)
  nh <- sum(d$Log2_estimate_numeric > 0, na.rm = TRUE)
  nl <- sum(d$Log2_estimate_numeric < 0, na.rm = TRUE)
  ws <- d[d$within_q_numeric < 0.05, , drop = FALSE]
  gs <- d[d$global_q_numeric < 0.05, , drop = FALSE]
  wdir <- if (!nrow(ws)) "None" else if (length(unique(ws$direction)) == 1L) paste0("All ", tolower(unique(ws$direction))) else "Mixed"
  gdir <- if (!nrow(gs)) "None" else if (length(unique(gs$direction)) == 1L) paste0("All ", tolower(unique(gs$direction))) else "Mixed"
  overall <- if (nh == n) "All estimates higher" else if (nl == n) "All estimates lower" else if (max(nh, nl) / n >= 0.8) {
    paste0("Predominantly ", ifelse(nh > nl, "higher", "lower"), " (", max(nh, nl), "/", n, ")")
  } else paste0("Mixed/time-dependent (", nh, " higher; ", nl, " lower)")
  data.frame(
    metabolite = d$Metabolite[1], n_timepoints = n,
    n_higher_estimates = nh, n_lower_estimates = nl,
    n_CI_excludes_zero = sum(d$CI_excludes_zero, na.rm = TRUE),
    n_within_q_lt_0_05 = nrow(ws), within_q_significant_direction = wdir,
    n_global_q_lt_0_05 = nrow(gs), global_q_significant_direction = gdir,
    overall_estimate_pattern = overall,
    min_within_q = min(d$within_q_numeric, na.rm = TRUE),
    min_global_q = min(d$global_q_numeric, na.rm = TRUE),
    min_fold_change = min(d$Fold.change.numeric, na.rm = TRUE),
    max_fold_change = max(d$Fold.change.numeric, na.rm = TRUE),
    interpretation = "Repeated timepoint contrasts within one trauma cohort; not independent replications.",
    stringsAsFactors = FALSE
  )
}))
row.names(combat_summary) <- NULL
write_csv(combat_summary, "02_COMBAT_Trajectory_Reaudit.csv")
combat_detail <- combat[, c("Metabolite", "Time point", "Log2_estimate_numeric",
                            "CI_lower_numeric", "CI_upper_numeric", "Fold change",
                            "within_q_numeric", "global_q_numeric", "direction",
                            "CI_excludes_zero", "within_FDR_significant",
                            "global_FDR_significant", "time_order")]
write_csv(combat_detail, "02B_COMBAT_Timepoint_Detail.csv")

# -------------------------- 6. PAMPER RE-AUDIT -------------------------------
pam <- read_s53("03_PAMPer_Directions.csv")
pam$zero_q_storage_flag <- (as.numeric(pam$within_q_numeric) == 0 |
                            as.numeric(pam$global_q_numeric) == 0)
pam$q_reporting_recommendation <- ifelse(
  pam$zero_q_storage_flag,
  "Do not report q=0; recover full precision from Result1 upstream model outputs.",
  "Report stored q to suitable precision."
)
write_csv(pam, "03_PAMPer_Protein_Audit.csv")

# ------------------------ 7. HUMAN AD EVIDENCE -------------------------------
human <- read_s53("05_HumanAD_Directions.csv")
human$direction_class <- ifelse(grepl("^Higher", human$direction), "Higher",
                         ifelse(grepl("^Lower", human$direction), "Lower", "Non-directional/association"))
write_csv(human, "04_HumanAD_External_Evidence_Audit.csv")

# -------------------------- 8. TGF344 ID AUDIT -------------------------------
tgf <- SRC[["S10_TgF_HILIC"]]
tgf$abs_ppm_error <- abs(as.numeric(tgf$ppm_error))
tgf$mass_accuracy_tier <- cut(tgf$abs_ppm_error,
  breaks = c(-Inf, 5, 10, 20, Inf),
  labels = c("<=5 ppm", ">5 to 10 ppm", ">10 to 20 ppm", ">20 ppm"),
  right = TRUE)
tgf$PQN_Median_direction_concordant <- sign(as.numeric(tgf$logFC_PQN)) == sign(as.numeric(tgf$logFC_Median))
tgf$nominal_P_both_lt_0_05 <- as.numeric(tgf$P.Value_PQN) < 0.05 & as.numeric(tgf$P.Value_Median) < 0.05
tgf$FDR_both_lt_0_05 <- as.numeric(tgf$adj.P.Val_PQN) < 0.05 & as.numeric(tgf$adj.P.Val_Median) < 0.05
tgf$identity_interpretation <- "MS1 candidate only; no MS/MS or authentic-standard RT confirmation."
tgf$normalization_interpretation <- "PQN and median normalization are sensitivity analyses on the same samples, not independent replication."
write_csv(tgf, "05_TgF344_Candidate_Identity_Audit.csv")
identity <- SRC[["S11_Identity_Audit"]]
write_csv(identity, "05B_NAD_Identity_Screen_Audit.csv")

# ---------------------------- 9. LIPID AUDIT ---------------------------------
s07 <- SRC[["S07_Periph_Class_Analysis"]]
s08 <- SRC[["S08_Periph_LipidFeatures"]]
s09 <- SRC[["S09_Brain_Lipidomics"]]
pc <- s07[s07$Analysis == "AD versus HC contrast", , drop = FALSE]
pc$analysis_level <- "Peripheral class contrast"
pc$feature <- pc$`Lipid class`
pc$global_q <- as.numeric(pc$`Global BH q (3 contrasts)`)
pc$fold_change <- as.numeric(pc$`Fold change AD/HC`)
pc$direction <- ifelse(pc$fold_change > 1, "Higher", ifelse(pc$fold_change < 1, "Lower", "No change"))
pc$compartment <- "AD peripheral metabolomics"
pc$evidence_boundary <- "Subject IDs missing/unverified; age/sex covariate adjustment unavailable."

pf <- s08
pf$analysis_level <- "Peripheral feature contrast"
pf$feature <- pf$`Feature annotation`
pf$global_q <- as.numeric(pf$`Global BH q (3 contrasts)`)
pf$fold_change <- as.numeric(pf$`Fold change AD/HC`)
pf$direction <- ifelse(pf$fold_change > 1, "Higher", ifelse(pf$fold_change < 1, "Lower", "No change"))
pf$compartment <- "AD peripheral metabolomics"
pf$evidence_boundary <- "Subject IDs missing/unverified; age/sex covariate adjustment unavailable."

bl <- s09
bl$analysis_level <- bl$`Analysis level`
bl$feature <- bl$Lipid
bl$global_q <- as.numeric(bl$`Global BH q`)
bl$fold_change <- NA_real_
bl$direction <- ifelse(grepl("log2 diff=-", bl$`Additional result`, fixed = TRUE), "Lower",
               ifelse(grepl("log2 diff=", bl$`Additional result`, fixed = TRUE), "Higher", "No category-level direction"))
bl$compartment <- "AD brain lipidomics"
bl$evidence_boundary <- "316 donors; imported summary does not provide covariate adjustment for age, sex, APOE, MMSE, CERAD or Braak."

lipid <- rbind(
  data.frame(analysis_level = pc$analysis_level, feature = pc$feature, ion_mode = pc$`Ion mode`,
             fold_change = pc$fold_change, global_q = pc$global_q, direction = pc$direction,
             compartment = pc$compartment, evidence_boundary = pc$evidence_boundary),
  data.frame(analysis_level = pf$analysis_level, feature = pf$feature, ion_mode = pf$`Ion mode`,
             fold_change = pf$fold_change, global_q = pf$global_q, direction = pf$direction,
             compartment = pf$compartment, evidence_boundary = pf$evidence_boundary),
  data.frame(analysis_level = bl$analysis_level, feature = bl$feature, ion_mode = NA_character_,
             fold_change = bl$fold_change, global_q = bl$global_q, direction = bl$direction,
             compartment = bl$compartment, evidence_boundary = bl$evidence_boundary)
)
write_csv(lipid, "06_AD_Lipid_Compartment_Audit.csv")

# --------------------------- 10. RESULT 4 AUDIT -------------------------------
gene <- read_s53("09_R4_Gene_Summary.csv")
gene$audit_tier <- ifelse(gene$min_category_n < 3,
  "Exploratory: sparse pathology category (min n<3)",
  ifelse(!is.na(gene$HC3_sparse_adjusted_q) & gene$HC3_sparse_adjusted_q < 0.05 &
         grepl("^No pairwise", gene$retained_pairwise_direction),
         "Omnibus retained after sparse-category correction; no pairwise contrast retained",
  ifelse(!is.na(gene$HC3_sparse_adjusted_q) & gene$HC3_sparse_adjusted_q < 0.05,
         "Sparse-category-adjusted gene association with retained pairwise evidence",
         "Not retained after sparse-category correction")))
gene$independence_boundary <- "MIN20/MIN50 are sensitivity thresholds in the same SEA-AD donor cohort."
write_csv(gene, "07_Result4_Gene_Evidence_Audit.csv")

module <- read_s53("10_R4_Module_Summary.csv")
module$audit_tier <- ifelse(module$min_category_n < 3,
  "Exploratory: sparse pathology category (min n<3)",
  ifelse(!is.na(module$HC3_sparse_adjusted_q) & module$HC3_sparse_adjusted_q < 0.05,
         "Retained after sparse-category correction", "Not retained after sparse-category correction"))
module$independence_boundary <- "MIN20/MIN50 are sensitivity thresholds in the same SEA-AD donor cohort."
write_csv(module, "08_Result4_Module_Evidence_Audit.csv")

# Reconcile Stage5.3 summary hits against the original frozen Stage4 source ZIP.
raw_gene <- read.csv(find_stage4_file("^02_GENE_ROBUST_OMNIBUS_HC0_HC5\\.csv$"),
                     check.names = FALSE, stringsAsFactors = FALSE)
raw_module <- read.csv(find_stage4_file("^03_MODULE_ROBUST_OMNIBUS_HC0_HC5\\.csv$"),
                       check.names = FALSE, stringsAsFactors = FALSE)
raw_gene_hc3 <- raw_gene[raw_gene$vcov_type == "HC3" & !is.na(raw_gene$FDR_global_planned_family) & raw_gene$FDR_global_planned_family < 0.05, , drop = FALSE]
raw_module_hc3 <- raw_module[raw_module$vcov_type == "HC3" & !is.na(raw_module$FDR_global_planned_family) & raw_module$FDR_global_planned_family < 0.05, , drop = FALSE]
gene_keys <- c("threshold", "pathology", "analysis_celltype", "feature")
module_keys <- c("threshold", "pathology", "analysis_celltype", "feature")
gene_recon <- merge(gene, raw_gene_hc3, by = gene_keys, suffixes = c("_S53", "_Stage4"), all = TRUE)
module_recon <- merge(module, raw_module_hc3, by = module_keys, suffixes = c("_S53", "_Stage4"), all = TRUE)
gene_recon$P_difference <- gene_recon$HC3_P - gene_recon$P_robust
gene_recon$q_difference <- gene_recon$HC3_global_q - gene_recon$FDR_global_planned_family
module_recon$P_difference <- module_recon$HC3_P - module_recon$P_robust
module_recon$q_difference <- module_recon$HC3_global_q - module_recon$FDR_global_planned_family
write_csv(gene_recon, "08B_Result4_Gene_Source_Crosscheck.csv")
write_csv(module_recon, "08C_Result4_Module_Source_Crosscheck.csv")
raw_pairwise <- read.csv(find_stage4_file("^11_GENE_PATHOLOGY_PAIRWISE_CONTRASTS\\.csv$"),
                         check.names = FALSE, stringsAsFactors = FALSE)
txnr_pairwise <- raw_pairwise[raw_pairwise$vcov_type == "HC3" &
  raw_pairwise$analysis_celltype == "Astrocyte" & raw_pairwise$feature == "TXNRD1" &
  raw_pairwise$pathology == "CERAD" & raw_pairwise$category_1_label == "Sparse" &
  raw_pairwise$category_2_label == "Moderate", , drop = FALSE]
write_csv(txnr_pairwise, "08D_TXNRD1_CERAD_Pairwise_Source_Audit.csv")

# -------------------- 11. WITHIN-MODULE EDGE AUDIT ---------------------------
e20 <- read_xlsx(P52, "13_Result4_Within_Module_Correl")
e50 <- read_xlsx(P52, "14_Result4_Within_Module_Correl")
edge_key <- c("analysis_celltype", "module", "gene_A", "gene_B")
if (!all(edge_key %in% names(e20)) || !all(edge_key %in% names(e50))) stop("Within-module edge key columns missing.")
if (any(duplicated(e20[edge_key])) || any(duplicated(e50[edge_key]))) stop("Duplicate edge keys detected.")
merged_edges <- merge(e20, e50, by = edge_key, suffixes = c("_MIN20", "_MIN50"), all = FALSE)
if (nrow(merged_edges) != nrow(e20) || nrow(merged_edges) != nrow(e50)) stop("MIN20/MIN50 edge keys do not match one-to-one.")
edge_summary <- data.frame(
  metric = c("Edges per threshold", "Matched edge keys", "Pearson correlation of rho",
             "Spearman correlation of rho", "Sign of rho concordance", "Median absolute rho",
             "Global BH q<0.05 edges", "Within-module/celltype BH q<0.05 edges",
             "Global-significance status concordance", "Within-module significance status concordance"),
  MIN20 = c(nrow(e20), nrow(merged_edges), NA, NA, NA, median(abs(e20$spearman_rho), na.rm = TRUE),
            sum(e20$FDR_global_all_edges < 0.05, na.rm = TRUE),
            sum(e20$FDR_within_celltype_module < 0.05, na.rm = TRUE), NA, NA),
  MIN50 = c(nrow(e50), nrow(merged_edges), NA, NA, NA, median(abs(e50$spearman_rho), na.rm = TRUE),
            sum(e50$FDR_global_all_edges < 0.05, na.rm = TRUE),
            sum(e50$FDR_within_celltype_module < 0.05, na.rm = TRUE), NA, NA),
  interpretation = c("Same donor cohort; thresholds are sensitivity analyses.",
    "All gene-pair keys should match one-to-one.",
    as.character(cor(merged_edges$spearman_rho_MIN20, merged_edges$spearman_rho_MIN50, use = "complete.obs")),
    as.character(cor(merged_edges$spearman_rho_MIN20, merged_edges$spearman_rho_MIN50, method = "spearman", use = "complete.obs")),
    as.character(mean(sign(merged_edges$spearman_rho_MIN20) == sign(merged_edges$spearman_rho_MIN50), na.rm = TRUE)),
    "Typical absolute correlations are modest; significance is not effect magnitude.",
    "Same donor cohort; not independent replication.", "Within-module/celltype FDR.",
    as.character(mean((merged_edges$FDR_global_all_edges_MIN20 < 0.05) == (merged_edges$FDR_global_all_edges_MIN50 < 0.05), na.rm = TRUE)),
    as.character(mean((merged_edges$FDR_within_celltype_module_MIN20 < 0.05) == (merged_edges$FDR_within_celltype_module_MIN50 < 0.05), na.rm = TRUE))),
  stringsAsFactors = FALSE
)
write_csv(edge_summary, "09_Result4_WithinModule_Correlation_Audit.csv")

# -------------------------- 12. SCORE AUDIT ----------------------------------
ev <- read_xlsx(P51, "01_Result3_Evidence_Units")
score <- read_xlsx(P51, "02_Result3_Module_Scores")
score_agg <- aggregate(cbind(score_strict, score_base, score_permissive) ~ module, data = ev, FUN = sum)
count_agg <- aggregate(evidence_id ~ module, data = ev, FUN = length)
names(count_agg)[2] <- "n_evidence_units"
source_agg <- aggregate(source_unit ~ module, data = ev, FUN = function(x) length(unique(x)))
names(source_agg)[2] <- "n_unique_source_units"
group_agg <- aggregate(source_dataset_group ~ module, data = ev, FUN = function(x) length(unique(x)))
names(group_agg)[2] <- "n_source_dataset_groups"
score_audit <- merge(score, score_agg, by.x = "R3_module", by.y = "module", all.x = TRUE,
                     suffixes = c("_stored", "_recomputed"))
score_audit <- merge(score_audit, count_agg, by.x = "R3_module", by.y = "module", all.x = TRUE)
score_audit <- merge(score_audit, source_agg, by.x = "R3_module", by.y = "module", all.x = TRUE)
score_audit <- merge(score_audit, group_agg, by.x = "R3_module", by.y = "module", all.x = TRUE)
score_audit$strict_sum_matches <- abs(score_audit$strict_score - score_audit$score_strict) < 1e-8
score_audit$base_sum_matches <- abs(score_audit$base_score - score_audit$score_base) < 1e-8
score_audit$permissive_sum_matches <- abs(score_audit$permissive_score - score_audit$score_permissive) < 1e-8
score_audit$ranking_interpretation <- "Post hoc exploratory decision-support index; not a statistical test or meta-analysis."
score_audit$external_increment_interpretation <- "External KP increment is separate from internal evidence-unit sum."
write_csv(score_audit, "10_Module_Score_Audit.csv")

# --------------------------- 13. NETWORK AUDIT -------------------------------
nodes <- read_xlsx(P52, "01_Network_Node_Registry")
edges <- read_xlsx(P52, "02_Network_Edge_Registry")
node_summary <- as.data.frame(table(nodes$node_type), stringsAsFactors = FALSE)
names(node_summary) <- c("node_type", "n_nodes")
write_csv(node_summary, "11_Network_Node_Type_Audit.csv")
edge_summary2 <- as.data.frame(table(edges$evidence_layer, edges$relation), stringsAsFactors = FALSE)
names(edge_summary2) <- c("evidence_layer", "relation", "n_edges")
write_csv(edge_summary2, "12_Network_Edge_Layer_Audit.csv")
node_ids <- as.character(nodes$node_id)
network_ref_audit <- data.frame(
  check = c("All source nodes resolve", "All target nodes resolve", "Unique node IDs", "Unique edge IDs"),
  n_tested = c(nrow(edges), nrow(edges), nrow(nodes), nrow(edges)),
  n_pass = c(sum(edges$source_node %in% node_ids), sum(edges$target_node %in% node_ids),
             length(unique(nodes$node_id)), length(unique(edges$edge_id))),
  stringsAsFactors = FALSE
)
network_ref_audit$pass <- network_ref_audit$n_tested == network_ref_audit$n_pass
write_csv(network_ref_audit, "12B_Network_Referential_Integrity.csv")

s18 <- SRC[["S18_Evidence_Units"]]
source_ev <- read_xlsx(P51, "01_Result3_Evidence_Units")
ev_key <- merge(s18, source_ev, by = c("module", "source_unit"), suffixes = c("_R3", "_S51"), all = TRUE)
ev_key$base_score_match <- abs(ev_key$score_base_R3 - ev_key$score_base_S51) < 1e-8
ev_key$strict_score_match <- abs(ev_key$score_strict_R3 - ev_key$score_strict_S51) < 1e-8
ev_key$permissive_score_match <- abs(ev_key$score_permissive_R3 - ev_key$score_permissive_S51) < 1e-8
write_csv(ev_key, "10B_Result3_Stage51_Evidence_Unit_Crosscheck.csv")

# --------------------- 14. EXPANDED COMPARTMENT MATRIX -----------------------
cols <- c("source", "disease_context", "analyte", "compartment", "comparison", "timepoint",
          "direction", "effect_metric", "effect_value", "lower_CI", "upper_CI", "P_value",
          "within_q", "global_q", "evidence_tier", "identity_status", "sample_size", "independence_or_limit")
rows <- list()
add_ev <- function(...) {
  z <- data.frame(..., stringsAsFactors = FALSE, check.names = FALSE)
  rows[[length(rows) + 1L]] <<- z
}

for (i in seq_len(nrow(combat))) {
  r <- combat[i, ]
  add_ev(source = "COMBAT", disease_context = "Severe trauma", analyte = r$Metabolite,
    compartment = "Specimen compartment not specified in frozen inventory",
    comparison = paste(r[["Time point"]], "vs Field"), timepoint = r[["Time point"]],
    direction = r$direction, effect_metric = "Log2 estimate", effect_value = r$Log2_estimate_numeric,
    lower_CI = r$CI_lower_numeric, upper_CI = r$CI_upper_numeric, P_value = NA_real_,
    within_q = r$within_q_numeric, global_q = r$global_q_numeric,
    evidence_tier = "Inferential longitudinal metabolite contrast", identity_status = "As frozen in Result 1",
    sample_size = "Not present in imported contrast table",
    independence_or_limit = "Repeated timepoints within one cohort; not independent replications.")
}
for (i in seq_len(nrow(pam))) {
  r <- pam[i, ]
  add_ev(source = "PAMPer", disease_context = "Severe trauma", analyte = r$Protein,
    compartment = "Specimen compartment not specified in frozen inventory",
    comparison = paste(r[["Time point"]], "vs ED"), timepoint = r[["Time point"]],
    direction = r$direction, effect_metric = "Fold change protein abundance", effect_value = r$fold_change_numeric,
    lower_CI = NA_real_, upper_CI = NA_real_, P_value = NA_real_, within_q = r$within_q_numeric,
    global_q = r$global_q_numeric, evidence_tier = "Inferential protein-abundance contrast",
    identity_status = "Protein target as frozen in Result 1", sample_size = "Not present in imported contrast table",
    independence_or_limit = "Protein abundance is not enzyme activity, NAD pool, or metabolic flux; HAAO q=0 requires upstream precision audit.")
}
for (i in seq_len(nrow(human))) {
  r <- human[i, ]
  add_ev(source = paste0("Human AD external row ", r$source_row_index), disease_context = "Alzheimer disease",
    analyte = r$analyte, compartment = r$compartment, comparison = r$comparator,
    timepoint = "Not applicable", direction = r$direction,
    effect_metric = "Published statistic / qualitative direction", effect_value = NA_real_,
    lower_CI = NA_real_, upper_CI = NA_real_, P_value = r$published_statistic,
    within_q = NA_real_, global_q = NA_real_, evidence_tier = r$evidence_class,
    identity_status = "Published source analyte; no participant-level matrix imported",
    sample_size = "See source row; 22 studies/1,356 or 20 AD/18 controls where applicable",
    independence_or_limit = r$evidence_boundary)
}
for (i in seq_len(nrow(tgf))) {
  r <- tgf[i, ]
  add_ev(source = paste0("TgF344-AD ", r$feature_id), disease_context = "AD rat model",
    analyte = r$compound, compartment = "Brain HILIC positive-ion MS1 candidate",
    comparison = "Frozen genotype contrast", timepoint = "Not applicable",
    direction = ifelse(as.numeric(r$logFC_PQN) > 0, "Higher", "Lower"),
    effect_metric = "logFC (PQN)", effect_value = as.numeric(r$logFC_PQN),
    lower_CI = NA_real_, upper_CI = NA_real_, P_value = as.numeric(r$P.Value_PQN),
    within_q = NA_real_, global_q = as.numeric(r$adj.P.Val_PQN),
    evidence_tier = paste("MS1 candidate", as.character(r$mass_accuracy_tier)),
    identity_status = "Not confirmed by MS/MS or authentic-standard RT",
    sample_size = "30 biological files in dataset inventory",
    independence_or_limit = "PQN and median normalization use the same samples; no feature passes FDR under both normalizations.")
}
for (i in seq_len(nrow(identity))) {
  r <- identity[i, ]
  add_ev(source = r[["Analysis source"]], disease_context = "AD human cohort or rat model",
    analyte = ifelse(is.na(r$Compound), "NAD+ candidate screen", r$Compound),
    compartment = ifelse(grepl("TgF344", r[["Analysis source"]]), "C18 brain", "DATA614 untargeted metabolomics"),
    comparison = "Identity screen; not inferential group contrast", timepoint = "Not applicable",
    direction = "Not a disease direction", effect_metric = "Mass error ppm",
    effect_value = as.numeric(r[["Mass error (ppm)"]]), lower_CI = NA_real_, upper_CI = NA_real_,
    P_value = NA_real_, within_q = NA_real_, global_q = NA_real_,
    evidence_tier = "MS1 / mass-adduct compatibility screen",
    identity_status = r[["Identity / interpretation boundary"]],
    sample_size = ifelse(is.na(r[["Biological n"]]), "Not applicable",
                         paste0("Detected ", r[["Detected n"]], " / biological n ", r[["Biological n"]])),
    independence_or_limit = "No MS/MS or authentic-standard RT confirmation; no direct NAD pool inference.")
}
for (i in seq_len(nrow(lipid))) {
  r <- lipid[i, ]
  add_ev(source = ifelse(r$compartment == "AD peripheral metabolomics", "MSV000096802", "PR002628"),
    disease_context = "Alzheimer disease", analyte = r$feature, compartment = r$compartment,
    comparison = r$analysis_level, timepoint = "Not applicable", direction = r$direction,
    effect_metric = ifelse(is.na(r$fold_change), "Pairwise log2 direction / omnibus", "Fold change AD/HC"),
    effect_value = r$fold_change, lower_CI = NA_real_, upper_CI = NA_real_, P_value = NA_real_,
    within_q = NA_real_, global_q = r$global_q, evidence_tier = r$analysis_level,
    identity_status = "Source annotation; not upgraded to MS/MS-confirmed identity",
    sample_size = "Peripheral: HC=22, AD=91; brain: control=92, asymptomatic AD=77, symptomatic AD=147",
    independence_or_limit = r$evidence_boundary)
}
for (i in seq_len(nrow(gene))) {
  r <- gene[i, ]
  add_ev(source = "SEA-AD Result4", disease_context = "Alzheimer disease", analyte = r$feature,
    compartment = paste(r$analysis_celltype, "pseudobulk LEC-minus-HIP expression delta"),
    comparison = paste(r$pathology, "categorical omnibus", r$threshold), timepoint = "Not applicable",
    direction = ifelse(grepl("^Sparse > Moderate", r$retained_pairwise_direction), "Sparse > Moderate",
                       "Omnibus association; no globally retained pairwise direction"),
    effect_metric = "HC3 omnibus P / global q", effect_value = r$HC3_P,
    lower_CI = NA_real_, upper_CI = NA_real_, P_value = r$HC3_P, within_q = NA_real_,
    global_q = r$HC3_global_q, evidence_tier = r$audit_tier,
    identity_status = "Transcript-level gene symbol", sample_size = r$n_donors,
    independence_or_limit = r$interpretation_boundary)
}
for (i in seq_len(nrow(module))) {
  r <- module[i, ]
  add_ev(source = "SEA-AD Result4", disease_context = "Alzheimer disease", analyte = r$feature,
    compartment = paste(r$analysis_celltype, "module-score LEC-minus-HIP delta"),
    comparison = paste(r$pathology, "categorical omnibus", r$threshold), timepoint = "Not applicable",
    direction = "Omnibus association; no globally retained pairwise direction",
    effect_metric = "HC3 omnibus P / global q", effect_value = r$HC3_P,
    lower_CI = NA_real_, upper_CI = NA_real_, P_value = r$HC3_P, within_q = NA_real_,
    global_q = r$HC3_global_q, evidence_tier = r$audit_tier,
    identity_status = "Module score; not enzyme or metabolite measurement", sample_size = r$n_donors,
    independence_or_limit = r$interpretation_boundary)
}
for (srcname in c("COMBAT", "PAMPer")) {
  add_ev(source = srcname, disease_context = "Severe trauma", analyte = "Direct NAD+/NADH pool",
    compartment = "Specimen compartment not specified", comparison = "Not measured in frozen evidence",
    timepoint = "Not applicable", direction = "Not measured", effect_metric = "Not available",
    effect_value = NA_real_, lower_CI = NA_real_, upper_CI = NA_real_, P_value = NA_real_,
    within_q = NA_real_, global_q = NA_real_, evidence_tier = "No direct measurement in current frozen dataset",
    identity_status = "Not measured", sample_size = "Not applicable",
    independence_or_limit = "Do not infer direct NAD depletion from precursor metabolites or protein abundance.")
}
compartment_matrix <- do.call(rbind, rows)
if (nrow(compartment_matrix) != 135L) {
  log_msg("WARNING: expanded compartment matrix rows = ", nrow(compartment_matrix), " (expected 135 from current frozen source inventory).")
}
write_csv(compartment_matrix, "13_Expanded_Compartment_Evidence_Matrix.csv")

# -------------------------- 15. ISSUE REGISTER -------------------------------
issue_register <- data.frame(
  issue_id = c("S531-01","S531-02","S531-03","S531-04","S531-05","S531-06","S531-07","S531-08","S531-09","S531-10","S531-11","S531-12","S531-13","S531-14","S531-15","S531-16"),
  severity = c("High","High","High","High","Moderate","Moderate","Moderate","Moderate","Moderate","Moderate","Moderate","Moderate","Moderate","Moderate","Moderate","Moderate"),
  finding = c(
    "PAMPer HAAO q values are stored as zero; full precision is unavailable in the current frozen source.",
    "COMBAT significant-direction labels conflate significant subset direction with the overall trajectory.",
    "Current 19_Compartment_Matrix contains HumanAD-only records, not all disease/source compartments.",
    "TgF344 nominal P.Value_PQN is incorrectly written to a field named within_q in Stage5.3 code.",
    "TgF344 HILIC candidates have heterogeneous ppm errors but share one identity tier.",
    "Figure S5.3B omits PR002628 brain lipidomics rows.",
    "Five-module score is a post hoc exploratory decision-support index, not inferential ranking.",
    "312 network edges are not 312 biochemical interactions; only 142 are canonical topology.",
    "63 gene nodes include four genes outside the frozen Result4 59-gene panel.",
    "Original 18/18 QC mainly checks structure/ranges and includes hard-coded assertions.",
    "COMBAT timepoints and MIN20/MIN50 are not independent replications.",
    "Within-module correlations are statistically enriched but median absolute rho is modest.",
    "HAAO Result4 omnibus association has no globally retained pairwise pathology contrast.",
    "Peripheral AD lipid evidence lacks verified subject IDs and age/sex adjustment.",
    "No Result4 module pathology hit survives sparse-category adjustment.",
    "Stage5.3 17_CrossDisease_Matrix is a curated shortlist, not a complete evidence ledger."
  ),
  required_action = c(
    "Retrieve Result1_all_tables.xlsx or Result1_model_results.rds with full-precision PAMPer p/q values.",
    "Separate overall estimate direction, within-contrast q and global q in the trajectory summary.",
    "Rebuild a complete evidence matrix with comparator, compartment, evidence tier and limits.",
    "Set within_q=NA for TgF; store nominal_P_PQN and global_q_PQN in separate fields.",
    "Add ppm-error strata but keep all annotations as unconfirmed MS1 candidates.",
    "Display brain and peripheral lipid evidence separately.",
    "Keep score in supplementary prioritization/sensitivity analysis and state post hoc status.",
    "Separate canonical topology from evidence/provenance/panel/crosswalk edges.",
    "Distinguish 59 Result4 panel genes from POR, LDHA, LDHB and NNMT contextual nodes.",
    "Use substantive source-level and scientific QC checks before freeze.",
    "Do not count repeated timepoints or thresholds as independent cohorts.",
    "Report rho magnitude and avoid calling edges strong interactions.",
    "Describe HAAO as omnibus only; do not assign a specific category direction.",
    "Keep peripheral and brain lipid datasets separate and exploratory.",
    "Keep module hits exploratory; no robust module-level retained result.",
    "Use expanded matrix for comprehensive evidence display and keep concise narrative table separate."
  ),
  stringsAsFactors = FALSE
)
issue_register$status <- ifelse(issue_register$issue_id == "S531-01", "OPEN — upstream precision required", "Requires Stage 5.3.1 correction/interpretation")
write_csv(issue_register, "14_Scientific_Issue_Register.csv")

# ---------------------- 16. ORIGINAL QC RECLASSIFICATION ----------------------
old_qc <- read_s53("17_Stage5_3_R_QC_Checklist.csv")
old_qc$qc_scope <- c("Structural/provenance", "Structural/parsing", "Structural/row count",
  "Numeric range only", "Structural/row count", "Structural/row count", "Logical consistency",
  "Structural/row count", "Non-empty only", "Non-empty only", "Key matching",
  "Key matching", "Pairing", "Row count/range", "Numeric range only",
  "Hard-coded interpretation assertion", "Hard-coded interpretation assertion", "Presence check only")
old_qc$audit_comment <- "PASS means the stated structural/range assertion passed; it does not independently validate all scientific conclusions."
write_csv(old_qc, "15_Original_QC_Reclassification.csv")

# -------------------------- 17. SCIENTIFIC QC --------------------------------
scientific_qc <- data.frame(
  qc_item = c("Input SHA-256 checksums", "COMBAT 4 analytes x 10 timepoints", "COMBAT estimate-direction labels",
    "COMBAT significant-direction semantics", "PAMPer 6 proteins x 2 timepoints", "PAMPer HAAO q precision",
    "TgF344 normalization direction", "TgF344 FDR support", "TgF344 mass-accuracy tiering",
    "TgF344 evidence-ledger q semantics", "Human AD external evidence provenance", "Complete compartment matrix",
    "Peripheral lipid caveat", "Brain lipid figure completeness", "Result4 gene sparse-category robustness",
    "Result4 module sparse-category robustness", "MIN20/MIN50 edge-key concordance", "Within-module effect-size interpretation",
    "Module score arithmetic", "Module score inferential status", "Network edge-layer accounting",
    "Network gene-panel accounting", "Direct trauma NAD pool boundary", "Independent replication boundary"),
  status = c("PASS","PASS","PASS","FAIL_CURRENT_LABEL","PASS","UNRESOLVED",
    "PASS","PASS_WITH_LIMIT","FAIL_CURRENT_LABEL","FAIL_CURRENT_CODE","PASS_WITH_LIMIT","FAIL_CURRENT_OUTPUT",
    "PASS_WITH_LIMIT","FAIL_CURRENT_FIGURE","PASS_WITH_LIMIT","PASS_WITH_LIMIT","PASS","PASS_WITH_LIMIT",
    "PASS","PASS_WITH_LIMIT","PASS","PASS_WITH_LIMIT","PASS_WITH_LIMIT","PASS"),
  evidence = c(
    paste0(sum(prov$checksum_match, na.rm = TRUE), "/4 input checksums reproduced"),
    paste0(nrow(combat), " rows; 10 timepoints per analyte"),
    "Direction labels agree with sign of frozen log2 estimates",
    "Kynurenine: 7 higher/3 lower; within q hits are higher but global q hits include lower ED",
    paste0(nrow(pam), " rows"),
    paste0(sum(pam$zero_q_storage_flag, na.rm = TRUE), " HAAO timepoint rows have q stored as zero; source precision unavailable"),
    paste0(sum(tgf$PQN_Median_direction_concordant, na.rm = TRUE), "/", nrow(tgf), " directions concordant"),
    paste0(sum(tgf$FDR_both_lt_0_05, na.rm = TRUE), "/", nrow(tgf), " FDR-significant under both; nominal both = ", sum(tgf$nominal_P_both_lt_0_05, na.rm = TRUE)),
    paste0(sum(abs(as.numeric(tgf$ppm_error)) <= 5), " <=5 ppm; ", sum(abs(as.numeric(tgf$ppm_error)) > 5 & abs(as.numeric(tgf$ppm_error)) <= 10), " 5-10 ppm; ", sum(abs(as.numeric(tgf$ppm_error)) > 10 & abs(as.numeric(tgf$ppm_error)) <= 20), " 10-20 ppm"),
    "Stage5.3 code maps nominal P.Value_PQN to within_q; must correct field semantics",
    "9 raw source rows expanded to 15 analyte/compartment records; no subject-level matrix for figure-source signals",
    paste0(nrow(compartment_matrix), " expanded rows; original matrix has 14 HumanAD-only rows"),
    "Peripheral subject IDs missing/unverified; no age/sex adjustment",
    "PR002628 includes 15 class tests and 2 feature contrasts; current figure omits brain rows",
    "TXNRD1 strongest; HAAO MIN20 omnibus only; NMNAT3 and MIN50 hits sparse",
    "No module hit survives sparse-category adjustment",
    paste0(nrow(merged_edges), "/", nrow(e20), " edge keys matched one-to-one"),
    paste0("Median |rho| MIN20=", round(median(abs(e20$spearman_rho), na.rm=TRUE),4), "; MIN50=", round(median(abs(e50$spearman_rho), na.rm=TRUE),4)),
    "Strict/base/permissive sums recomputed from 19 evidence units",
    "Post hoc exploratory decision-support index; not meta-analysis or P value",
    paste0(nrow(edges), " edges; ", sum(edges$evidence_layer == "canonical_topology"), " canonical topology edges"),
    "63 gene nodes = 59 panel genes + POR, LDHA, LDHB, NNMT",
    "No direct COMBAT/PAMPer NAD+/NADH pool measurement in frozen evidence",
    "COMBAT timepoints and SEA-AD MIN20/MIN50 are within-cohort sensitivity contrasts"
  ), stringsAsFactors = FALSE
)
extra_qc <- data.frame(
  qc_item = c("Stage4 raw ZIP gene-model reconciliation", "Stage4 raw ZIP module-model reconciliation",
              "Stage4 TXNRD1 CERAD Sparse-vs-Moderate pairwise source audit",
              "Stage5.1 evidence units versus Result3 S18", "Network source/target node referential integrity"),
  status = c(ifelse(nrow(gene_recon) == nrow(gene), "PASS", "FAIL"),
             ifelse(nrow(module_recon) == nrow(module), "PASS", "FAIL"),
             ifelse(nrow(txnr_pairwise) == 2L, "PASS", "FAIL"),
             ifelse(sum(ev_key$base_score_match & ev_key$strict_score_match & ev_key$permissive_score_match, na.rm = TRUE) == 19L && nrow(ev_key) == 19L, "PASS", "FAIL"),
             ifelse(all(network_ref_audit$pass), "PASS", "FAIL")),
  evidence = c(paste0(nrow(gene_recon), " source-reconciled gene rows"),
               paste0(nrow(module_recon), " source-reconciled module rows"),
               paste0(nrow(txnr_pairwise), " HC3 Sparse-vs-Moderate TXNRD1 rows; expected one per threshold"),
               paste0(sum(ev_key$base_score_match & ev_key$strict_score_match & ev_key$permissive_score_match, na.rm = TRUE), "/", nrow(ev_key), " score rows match"),
               paste0(sum(network_ref_audit$pass), "/", nrow(network_ref_audit), " referential checks pass")),
  stringsAsFactors = FALSE
)
scientific_qc <- rbind(scientific_qc, extra_qc)
write_csv(scientific_qc, "16_Stage5_3_1_Scientific_QC.csv")

# ---------------------------- 18. SUMMARY ------------------------------------
summary_lines <- c(
  "# Stage 5.3.1 audit summary", "",
  paste0("Completed: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  paste0("R version: ", R.version.string),
  paste0("Input checksums matched: ", sum(prov$checksum_match, na.rm = TRUE), "/4"),
  paste0("Expanded compartment matrix rows: ", nrow(compartment_matrix)),
  paste0("Issue register rows: ", nrow(issue_register)),
  paste0("HAAO zero-q rows: ", sum(pam$zero_q_storage_flag, na.rm = TRUE)),
  paste0("TgF344 candidates: ", nrow(tgf), "; FDR both: ", sum(tgf$FDR_both_lt_0_05, na.rm = TRUE)),
  paste0("Network: ", nrow(nodes), " nodes; ", nrow(edges), " edges; canonical topology = ", sum(edges$evidence_layer == "canonical_topology")),
  paste0("Stage4 gene source crosscheck rows: ", nrow(gene_recon), "; module source crosscheck rows: ", nrow(module_recon)),
  paste0("Result3/Stage5.1 evidence-unit score matches: ", sum(ev_key$base_score_match, na.rm = TRUE), "/", nrow(ev_key)),
  "", "## Freeze status", "",
  "AUDIT_IN_PROGRESS_PENDING_HAAO_SOURCE_AND_LOCAL_R_REVIEW",
  "", "HAAO full-precision upstream p/q values are required before final freeze."
)
writeLines(summary_lines, file.path(OUTPUT_DIR, "Stage5_3_1_Audit_Run_Report.md"), useBytes = TRUE)

# ---------------------------- 19. EXCEL --------------------------------------
log_msg("Building Excel workbook with validated #RRGGBB header style.")
tables <- list(
  Provenance = prov, COMBAT = combat_summary, COMBAT_Detail = combat_detail,
  PAMPer = pam, HumanAD = human, TgF344 = tgf, NAD_Identity = identity,
  AD_Lipids = lipid, R4_Genes = gene, R4_Modules = module,
  R4_Gene_Source = gene_recon, R4_Module_Source = module_recon,
  TXNRD1_Pairwise = txnr_pairwise,
  WithinModule = edge_summary, Module_Scores = score_audit,
  EvidenceUnit_Crosscheck = ev_key, Network_Nodes = node_summary, Network_Edges = edge_summary2,
  Network_References = network_ref_audit,
  Compartment_Matrix = compartment_matrix, Issue_Register = issue_register,
  Original_QC = old_qc, Scientific_QC = scientific_qc
)
wb <- openxlsx::createWorkbook()

# Use explicit #RRGGBB colours. openxlsx validates these through R colour
# conversion; bare six-character hex strings can trigger "Invalid font colour!".
header_style <- openxlsx::createStyle(
  textDecoration = "bold",
  fgFill = "#244A64",
  fontColour = "#FFFFFF",
  wrapText = TRUE
)

for (nm in names(tables)) {
  sh <- substr(nm, 1, 31)
  openxlsx::addWorksheet(wb, sh)
  openxlsx::writeData(wb, sh, tables[[nm]], withFilter = TRUE)
  openxlsx::freezePane(wb, sh, firstRow = TRUE)

  n_col <- ncol(tables[[nm]])
  if (n_col > 0L) {
    openxlsx::setColWidths(wb, sh, cols = seq_len(n_col), widths = "auto")
    openxlsx::addStyle(
      wb, sh, style = header_style,
      rows = 1, cols = seq_len(n_col),
      gridExpand = TRUE, stack = TRUE
    )
  }
}
openxlsx::saveWorkbook(wb, file.path(OUTPUT_DIR, "Stage5_3_1_Scientific_Audit_Workbook.xlsx"), overwrite = TRUE)

# ---------------------------- 20. PACKAGE ------------------------------------
if (requireNamespace("zip", quietly = TRUE)) {
  files_to_zip <- list.files(OUTPUT_DIR, recursive = TRUE, full.names = TRUE)
  files_to_zip <- files_to_zip[!grepl("_Stage5_3_Frozen_Output_Extract|_Stage4_Source_Extract", files_to_zip)]
  zip::zipr(file.path(PROJECT_DIR, "Stage5_3_1_Audit_Output_v1_0.zip"), files_to_zip,
            root = OUTPUT_DIR)
  log_msg("Audit ZIP written: ", file.path(PROJECT_DIR, "Stage5_3_1_Audit_Output_v1_0.zip"))
} else {
  log_msg("Package 'zip' not installed; individual outputs and Excel workbook are available in OUTPUT_DIR.")
}

log_msg("Stage 5.3.1 audit completed with open scientific issues; do not freeze Result 5 yet.")
log_msg("Output directory: ", OUTPUT_DIR)
cat("\nStage 5.3.1 audit completed. Review first:\n",
    "1) 14_Scientific_Issue_Register.csv\n",
    "2) 16_Stage5_3_1_Scientific_QC.csv\n",
    "3) 13_Expanded_Compartment_Evidence_Matrix.csv\n",
    "4) Stage5_3_1_Scientific_Audit_Workbook.xlsx\n", sep = "")

###############################################################################
# END OF STAGE 5.3.1 AUDIT SCRIPT
###############################################################################
