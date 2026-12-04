###############################################################################
# RESULT 4 | STAGE 4.2.4.5 v1.0
# Comprehensive Categorical Pathology and Confounder-adjusted Network Validation
#
# PRIMARY PURPOSE
#   A. Re-test the complete 59-gene x 6-cell-type x 4-pathology family using
#      categorical pathology terms and HC3-robust joint Wald tests.
#      This removes the candidate-only restriction used in Stage 4.2.4.4.
#   B. Compare categorical omnibus tests with the frozen ordinal-trend models
#      from Stage 4.2.4.3.
#   C. Re-estimate within-module LEC-HIP delta coordination networks after
#      adjustment for age, sex, PMI and brain pH, with an additional ADNC-
#      adjusted sensitivity analysis.
#   D. Re-test frozen module scores using categorical pathology.
#
# BIOLOGICAL REPLICATE: donor.
# REGIONAL CONTRAST: delta = LEC - HIP.
# COHORT RESTRICTION: exact same-platform HIP/LEC pairs from Stage 4.2.4.3,
#   requiring 10xMultiome;GEX and 70%NeuN+,30%NeuN- in both regions.
# THRESHOLDS: MIN20 primary; MIN50 sensitivity.
#
# IMPORTANT INTERPRETATION LIMITS
#   - Categorical tests are omnibus associations, not causal effects.
#   - FDR is calculated across all successfully fitted tests in each defined
#     family; failed/skipped models are reported and are not silently removed.
#   - Network residual correlations are partial Pearson correlations, not
#     regulatory, causal, or protein-protein interactions.
#   - The ADNC-adjusted network is a sensitivity analysis and may remove
#     pathology-associated biological covariance.
#   - Transcript abundance is not NAD+ concentration, NAD+/NADH ratio,
#     enzyme activity, or metabolic flux.
#   - No H5AD is re-read and no pseudobulk extraction is repeated.
###############################################################################

options(stringsAsFactors = FALSE, scipen = 999)

# ------------------------------- USER PATHS ----------------------------------
ROOT <- "@AD8_ROOT@/Result4_CellType_BrainRegion_Contextualization"

PB_DIR <- file.path(
  ROOT, "Stage4_2_2_DonorLevel_Pseudobulk_NAD_Network_v1_0"
)
STAGE4242_DIR <- file.path(
  ROOT, "Stage4_2_4_2_Exact_Library_Contribution_and_Method_Confounding_v1_0_2"
)
STAGE4243_DIR <- file.path(
  ROOT, "Stage4_2_4_3_MethodAware_HIP_LEC_NAD_Neuropathology_Interaction_v1_0_1"
)
STAGE4244_DIR <- file.path(
  ROOT, "Stage4_2_4_4_Candidate_Signal_Robustness_Functional_Network_v1_0"
)
OUT_DIR <- file.path(
  ROOT, "Stage4_2_4_5_Comprehensive_Categorical_Pathology_ConfounderAdjusted_Network_v1_0"
)

GENE_PANEL_FILE <- "03_COMMON_NAD_GENE_PANEL_ACROSS_FOUR_REGIONS.csv"
PROFILE_FILE <- "06_EXACT_LIBRARY_PROFILE_BY_PSEUDOBULK_SAMPLE.csv"
EXPECTED_METHOD <- "10xMultiome;GEX"
EXPECTED_ENRICHMENT <- "70%NeuN+,30%NeuN-"
MIN_MODEL_N <- 20L
MIN_NETWORK_N <- 15L
MIN_PATHOLOGY_LEVELS <- 3L

PRIMARY_CELLTYPES <- c(
  "Astrocyte",
  "Immune subclass (Micro-PVM-containing taxonomy)",
  "Oligodendrocyte",
  "OPC",
  "Neuronal: Glutamatergic",
  "Neuronal: GABAergic"
)

PATHOLOGY_RAW_FIELDS <- c(
  ADNC = "ADNC_raw",
  Thal = "Thal_raw",
  Braak = "Braak_raw",
  CERAD = "CERAD_raw"
)

# -------------------------------- PACKAGES ------------------------------------
required_pkgs <- c("data.table", "sandwich", "ggplot2")
missing_pkgs <- required_pkgs[
  !vapply(required_pkgs, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_pkgs)) {
  stop(
    "Missing required R packages: ", paste(missing_pkgs, collapse = ", "),
    ". Install with install.packages(c('data.table','sandwich','ggplot2')).",
    call. = FALSE
  )
}

# ------------------------------- INITIALIZE ----------------------------------
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
LOG_FILE <- file.path(OUT_DIR, "00_EXECUTION_LOG.txt")
if (file.exists(LOG_FILE)) file.remove(LOG_FILE)

log_msg <- function(...) {
  z <- paste0(
    format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " | ",
    paste0(..., collapse = "")
  )
  cat(z, "\n")
  cat(z, "\n", file = LOG_FILE, append = TRUE)
}

stop_with_log <- function(...) {
  msg <- paste0(..., collapse = "")
  log_msg("STOP: ", msg)
  writeLines(
    c("STAGE 4.2.4.5 STOP REPORT", msg,
      paste0("Time: ", Sys.time())),
    file.path(OUT_DIR, "99_STAGE4_2_4_5_STOP_REPORT.txt"),
    useBytes = TRUE
  )
  stop(msg, call. = FALSE)
}

write_csv <- function(x, filename) {
  if (is.null(x) || length(x) == 0L) x <- data.table::data.table()
  x <- data.table::as.data.table(x)
  if (ncol(x) == 0L) {
    x <- data.table::data.table(STATUS = character(), NOTE = character())
  }
  data.table::fwrite(
    x, file.path(OUT_DIR, filename), na = "", bom = TRUE
  )
}

need_file <- function(path, label) {
  if (!file.exists(path)) stop_with_log(label, " not found: ", path)
  invisible(path)
}

fread_utf8 <- function(path) {
  data.table::fread(
    path, encoding = "UTF-8", data.table = TRUE,
    check.names = FALSE, showProgress = FALSE
  )
}

norm_chr <- function(x) {
  z <- trimws(as.character(x))
  z[is.na(z) | z == ""] <- NA_character_
  z
}
safe_num <- function(x) suppressWarnings(as.numeric(as.character(x)))

# ------------------------------ INPUT PATHS -----------------------------------
INPUTS <- c(
  gene_panel = file.path(PB_DIR, GENE_PANEL_FILE),
  exact_library_profile = file.path(STAGE4242_DIR, PROFILE_FILE),
  delta_min20 = file.path(STAGE4243_DIR,
    "03_PAIRED_DONOR_DELTA_EXPRESSION_MIN20.csv"),
  delta_min50 = file.path(STAGE4243_DIR,
    "04_PAIRED_DONOR_DELTA_EXPRESSION_MIN50.csv"),
  ordinal_min20 = file.path(STAGE4243_DIR,
    "06_NEUROPATHOLOGY_INTERACTION_HC3_MIN20.csv"),
  ordinal_min50 = file.path(STAGE4243_DIR,
    "07_NEUROPATHOLOGY_INTERACTION_HC3_MIN50.csv")
)
for (nm in names(INPUTS)) need_file(INPUTS[[nm]], nm)

OPTIONAL_INPUTS <- c(
  candidate_set = file.path(STAGE4244_DIR,
    "01_STAGE4_2_4_3_CANDIDATE_SET_WITH_FROZEN_MODULES.csv"),
  candidate_lodo_min20 = file.path(STAGE4244_DIR,
    "03_CANDIDATE_LODO_ROBUSTNESS_SUMMARY_MIN20.csv"),
  candidate_lodo_min50 = file.path(STAGE4244_DIR,
    "05_CANDIDATE_LODO_ROBUSTNESS_SUMMARY_MIN50.csv"),
  candidate_evidence = file.path(STAGE4244_DIR,
    "16_FINAL_CANDIDATE_ROBUSTNESS_EVIDENCE_MATRIX.csv"),
  module_ordinal_min20 = file.path(STAGE4244_DIR,
    "11_MODULE_SCORE_PATHOLOGY_ASSOCIATION_MIN20.csv"),
  module_ordinal_min50 = file.path(STAGE4244_DIR,
    "12_MODULE_SCORE_PATHOLOGY_ASSOCIATION_MIN50.csv")
)

log_msg("Stage 4.2.4.5 v1.0.1 started.")
log_msg("Output directory: ", OUT_DIR)
log_msg("No H5AD files will be read; no pseudobulk extraction will be repeated.")

# -------------------------------- LOAD INPUTS ---------------------------------
panel_raw <- fread_utf8(INPUTS[["gene_panel"]])
profile <- fread_utf8(INPUTS[["exact_library_profile"]])
d20 <- fread_utf8(INPUTS[["delta_min20"]])
d50 <- fread_utf8(INPUTS[["delta_min50"]])
ord20 <- fread_utf8(INPUTS[["ordinal_min20"]])
ord50 <- fread_utf8(INPUTS[["ordinal_min50"]])

required_panel <- c("gene_symbol", "module")
if (!all(required_panel %in% names(panel_raw))) {
  stop_with_log("Frozen gene panel must contain gene_symbol and module.")
}
panel <- unique(data.table::data.table(
  gene_symbol = norm_chr(panel_raw$gene_symbol),
  module = norm_chr(panel_raw$module)
))
panel <- panel[
  !is.na(gene_symbol) & !is.na(module) & gene_symbol != "" & module != ""
]
if (anyDuplicated(panel$gene_symbol)) {
  stop_with_log("Frozen gene-module map contains duplicate gene assignments.")
}
GENES <- sort(panel$gene_symbol)
MODULES <- sort(unique(panel$module))
if (length(GENES) != 59L || length(MODULES) != 6L) {
  stop_with_log(
    "Expected frozen 59-gene / 6-module panel; found ",
    length(GENES), " genes and ", length(MODULES), " modules."
  )
}

required_delta <- c(
  "threshold", "analysis_celltype", "donor_label", "gene_symbol",
  "delta_LEC_minus_HIP", "age", "sex", "PMI", "brain_pH",
  "ADNC_raw", "Thal_raw", "Braak_raw", "CERAD_raw"
)
validate_delta <- function(x, threshold_label) {
  miss <- setdiff(required_delta, names(x))
  if (length(miss)) {
    stop_with_log(threshold_label, " delta file missing: ",
                  paste(miss, collapse = " | "))
  }
  x[, `:=`(
    threshold = threshold_label,
    analysis_celltype = norm_chr(analysis_celltype),
    donor_label = norm_chr(donor_label),
    gene_symbol = norm_chr(gene_symbol),
    delta_LEC_minus_HIP = safe_num(delta_LEC_minus_HIP),
    age = safe_num(age), PMI = safe_num(PMI), brain_pH = safe_num(brain_pH),
    sex = norm_chr(sex), ADNC_raw = norm_chr(ADNC_raw),
    Thal_raw = norm_chr(Thal_raw), Braak_raw = norm_chr(Braak_raw),
    CERAD_raw = norm_chr(CERAD_raw)
  )]
  if (anyDuplicated(x[, .(analysis_celltype, donor_label, gene_symbol)])) {
    stop_with_log(threshold_label,
      " contains duplicate donor-celltype-gene rows.")
  }
  if (!setequal(unique(x$gene_symbol), GENES)) {
    stop_with_log(threshold_label,
      " gene set differs from frozen 59-gene panel.")
  }
  if (!all(PRIMARY_CELLTYPES %in% unique(x$analysis_celltype))) {
    stop_with_log(threshold_label,
      " is missing one or more prespecified cell types.")
  }
  if (any(!is.finite(x$delta_LEC_minus_HIP))) {
    stop_with_log(threshold_label,
      " contains non-finite paired delta expression values.")
  }
  meta_cols <- c("age", "sex", "PMI", "brain_pH", "ADNC_raw",
                 "Thal_raw", "Braak_raw", "CERAD_raw")
  key_meta <- unique(x[, c("analysis_celltype", "donor_label", meta_cols),
                       with = FALSE])
  for (v in meta_cols) {
    chk <- key_meta[, .(n_values = data.table::uniqueN(get(v), na.rm = FALSE)),
                    by = .(analysis_celltype, donor_label)]
    if (any(chk$n_values > 1L)) {
      stop_with_log(threshold_label,
        " donor-level metadata inconsistent across genes: ", v)
    }
  }
  x
}

d20 <- validate_delta(d20, "MIN20")
d50 <- validate_delta(d50, "MIN50")

# -------------------- EXACT SAME-METHOD COHORT RECONCILIATION -----------------
profile_required <- c(
  "donor_label", "region", "analysis_celltype",
  "library_method_profile", "enrichment_profile"
)
miss_prof <- setdiff(profile_required, names(profile))
if (length(miss_prof)) {
  stop_with_log("Exact library profile missing columns: ",
                paste(miss_prof, collapse = " | "))
}
profile[, `:=`(
  donor_label = norm_chr(donor_label),
  region = toupper(norm_chr(region)),
  analysis_celltype = norm_chr(analysis_celltype),
  library_method_profile = norm_chr(library_method_profile),
  enrichment_profile = norm_chr(enrichment_profile)
)]
profile_key <- unique(profile[, ..profile_required])
if (anyDuplicated(profile_key[, .(donor_label, region, analysis_celltype)])) {
  stop_with_log("Exact library profile has duplicated donor-region-celltype keys.")
}
validate_method_pairs <- function(x, threshold_label) {
  keys <- unique(x[, .(donor_label, analysis_celltype)])
  hip <- data.table::copy(keys); hip[, region := "HIP"]
  lec <- data.table::copy(keys); lec[, region := "LEC"]
  need <- data.table::rbindlist(list(hip, lec), use.names = TRUE)
  chk <- merge(
    need, profile_key,
    by = c("donor_label", "region", "analysis_celltype"),
    all.x = TRUE, sort = FALSE
  )
  if (nrow(chk) != nrow(need) || anyNA(chk$library_method_profile) ||
      anyNA(chk$enrichment_profile)) {
    stop_with_log(threshold_label,
      " delta donors cannot be reconciled to exact HIP/LEC library profiles.")
  }
  bad <- chk[
    library_method_profile != EXPECTED_METHOD |
      enrichment_profile != EXPECTED_ENRICHMENT
  ]
  if (nrow(bad)) {
    stop_with_log(threshold_label,
      " contains donor pairs outside the frozen same-method/enrichment rule: ",
      nrow(bad), " region-level records.")
  }
  data.table::data.table(
    threshold = threshold_label,
    n_donor_celltype_pairs = data.table::uniqueN(
      need[, .(donor_label, analysis_celltype)]
    ),
    n_region_records_checked = nrow(chk),
    expected_method = EXPECTED_METHOD,
    expected_enrichment = EXPECTED_ENRICHMENT,
    n_method_or_enrichment_mismatches = 0L,
    status = "PASS"
  )
}
method_qc <- data.table::rbindlist(list(
  validate_method_pairs(d20, "MIN20"),
  validate_method_pairs(d50, "MIN50")
), fill = TRUE)
write_csv(method_qc, "01_EXACT_METHOD_ENRICHMENT_RECONCILIATION.csv")
log_msg("Exact method/enrichment reconciliation PASS for MIN20 and MIN50.")

# ---------------------------- PATHOLOGY CODING -------------------------------
roman_to_integer <- function(x) {
  x <- toupper(trimws(as.character(x)))
  lut <- c("0" = 0, "I" = 1, "II" = 2, "III" = 3,
           "IV" = 4, "V" = 5, "VI" = 6)
  as.numeric(unname(lut[x]))
}

encode_pathology_score <- function(x, marker) {
  x <- trimws(as.character(x))
  if (marker == "ADNC") {
    lut <- c("Not AD" = 0, "Low" = 1, "Intermediate" = 2, "High" = 3)
    return(as.numeric(unname(lut[x])))
  }
  if (marker == "Thal") {
    out <- suppressWarnings(as.numeric(sub(
      "^.*?([0-5]).*$", "\\1", x, perl = TRUE
    )))
    out[!grepl("Thal", x, ignore.case = TRUE)] <- NA_real_
    return(out)
  }
  if (marker == "Braak") {
    token <- sub("^.*Braak[[:space:]]*", "", x, ignore.case = TRUE)
    return(roman_to_integer(token))
  }
  if (marker == "CERAD") {
    lut <- c("Absent" = 0, "Sparse" = 1, "Moderate" = 2, "Frequent" = 3)
    return(as.numeric(unname(lut[x])))
  }
  rep(NA_real_, length(x))
}

scale_if_variable <- function(x) {
  x <- safe_num(x)
  sx <- stats::sd(x, na.rm = TRUE)
  if (!is.finite(sx) || sx <= 0) return(NULL)
  as.numeric((x - mean(x, na.rm = TRUE)) / sx)
}

# Complete-case policy mirrors Stage 4.2.4.3: outcome, pathology, age, sex,
# PMI and brain pH must all be observed. Constant covariates are omitted.
prepare_model_data <- function(dat, outcome_col, marker) {
  raw_col <- unname(PATHOLOGY_RAW_FIELDS[[marker]])
  if (is.null(raw_col) || !raw_col %in% names(dat)) return(NULL)
  md <- data.frame(
    donor_label = as.character(dat$donor_label),
    outcome = safe_num(dat[[outcome_col]]),
    pathology_score = encode_pathology_score(dat[[raw_col]], marker),
    age_num = safe_num(dat$age),
    sex_factor = factor(as.character(dat$sex)),
    pmi_num = safe_num(dat$PMI),
    ph_num = safe_num(dat$brain_pH),
    stringsAsFactors = FALSE
  )
  md <- md[stats::complete.cases(md), , drop = FALSE]
  if (nrow(md)) md <- md[!duplicated(md$donor_label), , drop = FALSE]
  if (!nrow(md)) return(md)
  md$pathology_factor <- droplevels(factor(md$pathology_score))
  md$age_z <- scale_if_variable(md$age_num)
  md$pmi_z <- scale_if_variable(md$pmi_num)
  md$ph_z <- scale_if_variable(md$ph_num)
  md
}

build_categorical_formula <- function(md) {
  cov_terms <- character(0)
  if (!is.null(md$age_z) && any(is.finite(md$age_z))) cov_terms <- c(cov_terms, "age_z")
  if (nlevels(droplevels(md$sex_factor)) > 1L) cov_terms <- c(cov_terms, "sex_factor")
  if (!is.null(md$pmi_z) && any(is.finite(md$pmi_z))) cov_terms <- c(cov_terms, "pmi_z")
  if (!is.null(md$ph_z) && any(is.finite(md$ph_z))) cov_terms <- c(cov_terms, "ph_z")
  terms <- c("pathology_factor", cov_terms)
  list(
    formula = stats::as.formula(paste("outcome ~", paste(terms, collapse = " + "))),
    covariates = if (length(cov_terms)) paste(cov_terms, collapse = " + ") else "None"
  )
}

fit_categorical_hc3 <- function(dat, outcome_col, marker) {
  md <- prepare_model_data(dat, outcome_col, marker)
  empty <- list(
    status = "SKIPPED", reason = "Insufficient complete-case data.",
    n_donors = if (is.null(md)) 0L else nrow(md),
    n_pathology_levels = if (is.null(md) || !nrow(md)) 0L else
      data.table::uniqueN(md$pathology_score),
    min_category_n = NA_integer_, category_counts = NA_character_,
    df_num = NA_integer_, df_den = NA_integer_, F_HC3_joint = NA_real_,
    P_HC3_joint = NA_real_, covariates = NA_character_, design_rank = NA_integer_
  )
  if (is.null(md) || nrow(md) < MIN_MODEL_N) {
    empty$reason <- paste0("Complete-case donor n < ", MIN_MODEL_N, ".")
    return(empty)
  }
  counts <- table(md$pathology_factor)
  nlev <- length(counts)
  empty$n_donors <- as.integer(nrow(md))
  empty$n_pathology_levels <- as.integer(nlev)
  empty$min_category_n <- as.integer(min(counts))
  empty$category_counts <- paste(
    paste0(names(counts), "=", as.integer(counts)), collapse = " | "
  )
  if (nlev < MIN_PATHOLOGY_LEVELS) {
    empty$reason <- paste0("Observed pathology levels < ", MIN_PATHOLOGY_LEVELS, ".")
    return(empty)
  }
  if (!is.finite(stats::sd(md$outcome)) || stats::sd(md$outcome) == 0) {
    empty$reason <- "Outcome has zero variance."
    return(empty)
  }
  built <- build_categorical_formula(md)
  empty$covariates <- built$covariates
  design <- stats::model.matrix(built$formula, data = md)
  empty$design_rank <- as.integer(qr(design)$rank)
  if (qr(design)$rank < ncol(design)) {
    empty$reason <- "Rank-deficient categorical pathology/covariate design."
    return(empty)
  }
  fit <- tryCatch(stats::lm(built$formula, data = md), error = function(e) e)
  if (inherits(fit, "error")) {
    empty$reason <- conditionMessage(fit)
    return(empty)
  }
  vc <- tryCatch(sandwich::vcovHC(fit, type = "HC3"), error = function(e) NULL)
  if (is.null(vc)) {
    empty$reason <- "HC3 covariance estimation failed."
    return(empty)
  }
  b <- stats::coef(fit)
  idx <- grep("^pathology_factor", names(b))
  if (!length(idx)) {
    empty$reason <- "No categorical pathology coefficients."
    return(empty)
  }
  wald <- tryCatch({
    vv <- vc[idx, idx, drop = FALSE]
    bb <- b[idx]
    q <- length(idx)
    w <- as.numeric(t(bb) %*% solve(vv, bb))
    fstat <- w / q
    rdf <- stats::df.residual(fit)
    pval <- stats::pf(fstat, df1 = q, df2 = rdf, lower.tail = FALSE)
    c(F = fstat, p = pval, df1 = q, df2 = rdf)
  }, error = function(e) c(F = NA_real_, p = NA_real_, df1 = NA_real_, df2 = NA_real_))
  if (!is.finite(wald[["p"]])) {
    empty$reason <- "Joint HC3 Wald test failed."
    return(empty)
  }
  empty$status <- if (min(counts) < 3L) "SUCCESS_SPARSE_CATEGORY" else "SUCCESS"
  empty$reason <- if (min(counts) < 3L) {
    "Fitted; at least one observed pathology category has fewer than 3 donors."
  } else "Joint HC3 Wald test fitted."
  empty$df_num <- as.integer(wald[["df1"]])
  empty$df_den <- as.integer(wald[["df2"]])
  empty$F_HC3_joint <- as.numeric(wald[["F"]])
  empty$P_HC3_joint <- max(as.numeric(wald[["p"]]), .Machine$double.xmin)
  empty
}

add_fdr_gene <- function(x) {
  x[, `:=`(
    FDR_global_all_tests = NA_real_,
    FDR_global_by_pathology = NA_real_,
    FDR_within_celltype_pathology = NA_real_
  )]
  ok <- x$status %in% c("SUCCESS", "SUCCESS_SPARSE_CATEGORY") &
    is.finite(x$P_HC3_joint)
  if (any(ok)) {
    x[ok, FDR_global_all_tests := stats::p.adjust(P_HC3_joint, "BH"),
      by = "threshold"]
    x[ok, FDR_global_by_pathology := stats::p.adjust(P_HC3_joint, "BH"),
      by = .(threshold, pathology)]
    x[ok, FDR_within_celltype_pathology := stats::p.adjust(P_HC3_joint, "BH"),
      by = .(threshold, pathology, analysis_celltype)]
  }
  x
}

# ------------------- A. COMPREHENSIVE GENE-LEVEL TESTS ------------------------
run_gene_categorical <- function(dat, threshold_label) {
  out <- vector("list", length(PRIMARY_CELLTYPES) * length(GENES) *
                  length(PATHOLOGY_RAW_FIELDS))
  k <- 0L
  total <- length(out)
  for (ct in PRIMARY_CELLTYPES) {
    for (marker in names(PATHOLOGY_RAW_FIELDS)) {
      for (g in GENES) {
        k <- k + 1L
        sub <- dat[analysis_celltype == ct & gene_symbol == g]
        fit <- fit_categorical_hc3(sub, "delta_LEC_minus_HIP", marker)
        out[[k]] <- data.table::data.table(
          threshold = threshold_label,
          pathology_role = if (marker == "ADNC") "PRIMARY" else "SECONDARY",
          pathology = marker,
          analysis_celltype = ct,
          gene_symbol = g,
          module = panel[gene_symbol == g, module][1L],
          n_donors = as.integer(fit$n_donors),
          n_pathology_levels = as.integer(fit$n_pathology_levels),
          min_category_n = as.integer(fit$min_category_n),
          category_counts = as.character(fit$category_counts),
          df_num = as.integer(fit$df_num),
          df_den = as.integer(fit$df_den),
          F_HC3_joint = as.numeric(fit$F_HC3_joint),
          P_HC3_joint = as.numeric(fit$P_HC3_joint),
          covariates = as.character(fit$covariates),
          design_rank = as.integer(fit$design_rank),
          status = as.character(fit$status),
          reason = as.character(fit$reason)
        )
      }
    }
  }
  ans <- data.table::rbindlist(out, fill = TRUE)
  log_msg(threshold_label, " comprehensive categorical gene tests: ",
          k, " attempted.")
  add_fdr_gene(ans)
}

log_msg("Running complete categorical pathology family for MIN20.")
gene_cat20 <- run_gene_categorical(d20, "MIN20")
write_csv(gene_cat20, "02_COMPREHENSIVE_CATEGORICAL_GENE_PATHOLOGY_MIN20.csv")
log_msg("Running complete categorical pathology family for MIN50.")
gene_cat50 <- run_gene_categorical(d50, "MIN50")
write_csv(gene_cat50, "03_COMPREHENSIVE_CATEGORICAL_GENE_PATHOLOGY_MIN50.csv")
gene_cat_all <- data.table::rbindlist(list(gene_cat20, gene_cat50), fill = TRUE)
write_csv(gene_cat_all, "04_COMPREHENSIVE_CATEGORICAL_GENE_PATHOLOGY_COMBINED.csv")

# ---------------------- B. ORDINAL VS CATEGORICAL -----------------------------
ordinal_required <- c(
  "threshold", "pathology", "analysis_celltype", "gene_symbol", "PValue",
  "FDR_global_all_pathologies", "FDR_global_by_pathology",
  "FDR_within_celltype_pathology"
)
for (obj_nm in c("ord20", "ord50")) {
  obj <- get(obj_nm)
  miss <- setdiff(ordinal_required, names(obj))
  if (length(miss)) {
    stop_with_log(obj_nm, " ordinal model table missing: ",
                  paste(miss, collapse = " | "))
  }
}
ord_cols <- c(
  "threshold", "pathology", "analysis_celltype", "gene_symbol",
  "PValue", "FDR_global_all_pathologies", "FDR_global_by_pathology",
  "FDR_within_celltype_pathology"
)
ord_combined <- data.table::rbindlist(list(
  ord20[, ..ord_cols], ord50[, ..ord_cols]
), fill = TRUE)
setnames(ord_combined,
  c("PValue", "FDR_global_all_pathologies", "FDR_global_by_pathology",
    "FDR_within_celltype_pathology"),
  c("P_ordinal", "FDR_ordinal_global", "FDR_ordinal_by_pathology",
    "FDR_ordinal_within_celltype")
)
ordinal_beta_cols <- intersect(
  c("threshold", "pathology", "analysis_celltype", "gene_symbol",
    "beta_interaction_LECminusHIP_per_ordinal_step", "n_donors"),
  names(ord20)
)
if ("beta_interaction_LECminusHIP_per_ordinal_step" %in% names(ord20)) {
  beta_dt <- data.table::rbindlist(list(
    ord20[, ..ordinal_beta_cols], ord50[, ..ordinal_beta_cols]
  ), fill = TRUE)
  setnames(beta_dt, "beta_interaction_LECminusHIP_per_ordinal_step", "beta_ordinal")
  ord_combined <- merge(
    ord_combined, beta_dt[, .(threshold, pathology, analysis_celltype,
                              gene_symbol, beta_ordinal)],
    by = c("threshold", "pathology", "analysis_celltype", "gene_symbol"),
    all.x = TRUE
  )
}
ordinal_vs_cat <- merge(
  gene_cat_all, ord_combined,
  by = c("threshold", "pathology", "analysis_celltype", "gene_symbol"),
  all.x = TRUE, sort = FALSE
)
write_csv(ordinal_vs_cat, "05_ORDINAL_VS_CATEGORICAL_GENE_MODEL_COMPARISON.csv")

# -------------------- C. CATEGORICAL FROZEN MODULE SCORES ---------------------
make_module_scores <- function(dat, threshold_label) {
  dd <- data.table::copy(dat)
  dd[, delta_z := {
    xx <- safe_num(delta_LEC_minus_HIP)
    ss <- stats::sd(xx, na.rm = TRUE)
    if (!is.finite(ss) || ss <= 0) rep(NA_real_, .N) else
      (xx - mean(xx, na.rm = TRUE)) / ss
  }, by = .(analysis_celltype, gene_symbol)]
  dd <- merge(dd, panel, by = "gene_symbol", all = FALSE, sort = FALSE)
  scores <- dd[, .(
    module_score = if (all(!is.finite(delta_z))) NA_real_ else
      mean(delta_z[is.finite(delta_z)]),
    n_genes = as.integer(data.table::uniqueN(gene_symbol[is.finite(delta_z)])),
    age = age[1L], sex = sex[1L], PMI = PMI[1L], brain_pH = brain_pH[1L],
    ADNC_raw = ADNC_raw[1L], Thal_raw = Thal_raw[1L],
    Braak_raw = Braak_raw[1L], CERAD_raw = CERAD_raw[1L]
  ), by = .(threshold, analysis_celltype, donor_label, module)]
  scores[!is.finite(module_score), module_score := NA_real_]
  scores
}

run_module_categorical <- function(score_dt, threshold_label) {
  out <- list(); k <- 0L
  for (ct in PRIMARY_CELLTYPES) {
    for (mod in MODULES) {
      for (marker in names(PATHOLOGY_RAW_FIELDS)) {
        k <- k + 1L
        sub <- score_dt[analysis_celltype == ct & module == mod]
        fit <- fit_categorical_hc3(sub, "module_score", marker)
        out[[k]] <- data.table::data.table(
          threshold = threshold_label, analysis_celltype = ct,
          module = mod, pathology = marker,
          n_genes = if (nrow(sub)) as.integer(max(sub$n_genes, na.rm = TRUE)) else 0L,
          n_donors = as.integer(fit$n_donors),
          n_pathology_levels = as.integer(fit$n_pathology_levels),
          min_category_n = as.integer(fit$min_category_n),
          category_counts = as.character(fit$category_counts),
          df_num = as.integer(fit$df_num), df_den = as.integer(fit$df_den),
          F_HC3_joint = as.numeric(fit$F_HC3_joint),
          P_HC3_joint = as.numeric(fit$P_HC3_joint),
          covariates = as.character(fit$covariates),
          status = as.character(fit$status), reason = as.character(fit$reason)
        )
      }
    }
  }
  ans <- data.table::rbindlist(out, fill = TRUE)
  ans[, `:=`(
    FDR_global_all_modules = NA_real_,
    FDR_by_pathology = NA_real_,
    FDR_within_celltype_pathology = NA_real_
  )]
  ok <- ans$status %in% c("SUCCESS", "SUCCESS_SPARSE_CATEGORY") &
    is.finite(ans$P_HC3_joint)
  if (any(ok)) {
    ans[ok, FDR_global_all_modules := stats::p.adjust(P_HC3_joint, "BH")]
    ans[ok, FDR_by_pathology := stats::p.adjust(P_HC3_joint, "BH"),
        by = "pathology"]
    ans[ok, FDR_within_celltype_pathology := stats::p.adjust(
      P_HC3_joint, "BH"), by = .(analysis_celltype, pathology)]
  }
  ans
}

scores20 <- make_module_scores(d20, "MIN20")
scores50 <- make_module_scores(d50, "MIN50")
write_csv(scores20, "06_DONOR_LEVEL_FROZEN_MODULE_SCORES_MIN20.csv")
write_csv(scores50, "07_DONOR_LEVEL_FROZEN_MODULE_SCORES_MIN50.csv")
module_cat20 <- run_module_categorical(scores20, "MIN20")
module_cat50 <- run_module_categorical(scores50, "MIN50")
write_csv(module_cat20, "08_CATEGORICAL_MODULE_PATHOLOGY_MIN20.csv")
write_csv(module_cat50, "09_CATEGORICAL_MODULE_PATHOLOGY_MIN50.csv")
module_cat_all <- data.table::rbindlist(list(module_cat20, module_cat50), fill = TRUE)
write_csv(module_cat_all, "10_CATEGORICAL_MODULE_PATHOLOGY_COMBINED.csv")

# ---------------- D. CONFOUNDER-ADJUSTED WITHIN-MODULE NETWORK -----------------
# For each donor-level LEC-HIP gene-delta pair, residualize both genes against
# identical covariate design matrices and correlate the residuals. The resulting
# statistic is a partial Pearson correlation. The second adjusted model adds
# categorical ADNC as a sensitivity covariate.

build_network_covariates <- function(md, include_adnc = FALSE) {
  z <- data.frame(row_id = seq_len(nrow(md)))
  terms <- character(0)
  age_z <- scale_if_variable(md$age)
  if (!is.null(age_z)) { z$age_z <- age_z; terms <- c(terms, "age_z") }
  sex <- factor(as.character(md$sex))
  if (nlevels(droplevels(sex)) > 1L) {
    z$sex_factor <- sex; terms <- c(terms, "sex_factor")
  }
  pmi_z <- scale_if_variable(md$PMI)
  if (!is.null(pmi_z)) { z$pmi_z <- pmi_z; terms <- c(terms, "pmi_z") }
  ph_z <- scale_if_variable(md$brain_pH)
  if (!is.null(ph_z)) { z$ph_z <- ph_z; terms <- c(terms, "ph_z") }
  if (include_adnc) {
    adnc_score <- encode_pathology_score(md$ADNC_raw, "ADNC")
    if (all(is.finite(adnc_score)) && data.table::uniqueN(adnc_score) >= 2L) {
      z$ADNC_factor <- factor(adnc_score)
      terms <- c(terms, "ADNC_factor")
    } else {
      return(list(ok = FALSE, reason = "ADNC unavailable or invariant."))
    }
  }
  fml <- if (length(terms)) {
    stats::as.formula(paste("~", paste(terms, collapse = " + ")))
  } else stats::as.formula("~ 1")
  X <- stats::model.matrix(fml, data = z)
  list(ok = TRUE, X = X, terms = if (length(terms)) paste(terms, collapse = " + ") else "Intercept only")
}

partial_cor <- function(x, y, md, include_adnc = FALSE) {
  required <- c("age", "sex", "PMI", "brain_pH")
  if (include_adnc) required <- c(required, "ADNC_raw")
  dd <- data.frame(
    x = safe_num(x), y = safe_num(y),
    age = safe_num(md$age), sex = as.character(md$sex),
    PMI = safe_num(md$PMI), brain_pH = safe_num(md$brain_pH),
    ADNC_raw = as.character(md$ADNC_raw),
    stringsAsFactors = FALSE
  )
  keep <- stats::complete.cases(dd[, c("x", "y", required), drop = FALSE])
  dd <- dd[keep, , drop = FALSE]
  n <- nrow(dd)
  empty <- list(n = n, r = NA_real_, p = NA_real_, ci_low = NA_real_,
                ci_high = NA_real_, df = NA_integer_, n_covariate_df = NA_integer_,
                covariates = NA_character_, status = "SKIPPED",
                reason = "Insufficient complete-case donors.")
  if (n < MIN_NETWORK_N) return(empty)
  if (stats::sd(dd$x) == 0 || stats::sd(dd$y) == 0) {
    empty$reason <- "One or both gene deltas have zero variance."
    return(empty)
  }
  built <- build_network_covariates(dd, include_adnc)
  if (!isTRUE(built$ok)) { empty$reason <- built$reason; return(empty) }
  X <- built$X
  rank_x <- qr(X)$rank
  if (rank_x < ncol(X)) {
    empty$reason <- "Rank-deficient covariate design."
    return(empty)
  }
  df <- n - rank_x - 1L
  if (df <= 0L) {
    empty$reason <- "Non-positive partial-correlation degrees of freedom."
    return(empty)
  }
  rx <- tryCatch(stats::lm.fit(X, dd$x)$residuals, error = function(e) NULL)
  ry <- tryCatch(stats::lm.fit(X, dd$y)$residuals, error = function(e) NULL)
  if (is.null(rx) || is.null(ry) || stats::sd(rx) == 0 || stats::sd(ry) == 0) {
    empty$reason <- "Residual variance is zero or residualization failed."
    return(empty)
  }
  r <- suppressWarnings(stats::cor(rx, ry, method = "pearson"))
  if (!is.finite(r)) { empty$reason <- "Partial correlation is non-finite."; return(empty) }
  r <- max(min(r, 0.999999), -0.999999)
  tstat <- r * sqrt(df / (1 - r^2))
  pval <- 2 * stats::pt(-abs(tstat), df = df)
  zval <- atanh(r)
  se_z <- 1 / sqrt(max(df - 1L, 1L))
  list(
    n = n, r = r, p = max(pval, .Machine$double.xmin),
    ci_low = tanh(zval - 1.96 * se_z),
    ci_high = tanh(zval + 1.96 * se_z),
    df = as.integer(df), n_covariate_df = as.integer(rank_x - 1L),
    covariates = built$terms, status = "SUCCESS",
    reason = "Residual partial Pearson correlation fitted."
  )
}

run_network <- function(dat, threshold_label) {
  out <- list(); k <- 0L
  for (ct in PRIMARY_CELLTYPES) {
    for (mod in MODULES) {
      genes_mod <- panel[module == mod, gene_symbol]
      if (length(genes_mod) < 2L) next
      sub <- data.table::copy(dat[
        analysis_celltype == ct & gene_symbol %in% genes_mod
      ])
      if (!nrow(sub)) next
      wide <- data.table::dcast(
        sub, donor_label ~ gene_symbol,
        value.var = "delta_LEC_minus_HIP"
      )
      meta <- unique(sub[, .(
        donor_label, age, sex, PMI, brain_pH, ADNC_raw
      )])
      if (anyDuplicated(meta$donor_label)) {
        stop_with_log("Network metadata are not donor-unique for ", ct, "/", mod)
      }
      wide <- merge(wide, meta, by = "donor_label", all = FALSE, sort = FALSE)
      present <- intersect(genes_mod, names(wide))
      if (length(present) < 2L) next
      pairs <- utils::combn(present, 2L, simplify = FALSE)
      for (pr in pairs) {
        x <- safe_num(wide[[pr[[1L]]]])
        y <- safe_num(wide[[pr[[2L]]]])
        md <- wide[, .(age, sex, PMI, brain_pH, ADNC_raw)]

        # Unadjusted Spearman reference, reproducing Stage 4.2.4.4.
        ok_raw <- is.finite(x) & is.finite(y)
        n_raw <- sum(ok_raw)
        rho <- p_raw <- NA_real_
        raw_status <- "SKIPPED"
        if (n_raw >= MIN_NETWORK_N && stats::sd(x[ok_raw]) > 0 &&
            stats::sd(y[ok_raw]) > 0) {
          ctst <- tryCatch(suppressWarnings(stats::cor.test(
            x[ok_raw], y[ok_raw], method = "spearman", exact = FALSE
          )), error = function(e) NULL)
          if (!is.null(ctst)) {
            rho <- as.numeric(ctst$estimate)
            p_raw <- max(as.numeric(ctst$p.value), .Machine$double.xmin)
            raw_status <- "SUCCESS"
          }
        }
        k <- k + 1L
        out[[k]] <- data.table::data.table(
          threshold = threshold_label, adjustment_model = "Unadjusted_Spearman",
          analysis_celltype = ct, module = mod,
          gene_A = pr[[1L]], gene_B = pr[[2L]], n_donors = as.integer(n_raw),
          correlation = as.numeric(rho), PValue = as.numeric(p_raw),
          CI95_low = NA_real_, CI95_high = NA_real_,
          n_covariate_df = 0L, covariates = "None",
          status = raw_status, reason = if (raw_status == "SUCCESS") "Reference Spearman correlation." else "Insufficient donors or zero variance."
        )

        adj1 <- partial_cor(x, y, md, include_adnc = FALSE)
        k <- k + 1L
        out[[k]] <- data.table::data.table(
          threshold = threshold_label,
          adjustment_model = "Age_Sex_PMI_BrainPH_adjusted_partial_Pearson",
          analysis_celltype = ct, module = mod,
          gene_A = pr[[1L]], gene_B = pr[[2L]],
          n_donors = as.integer(adj1$n), correlation = as.numeric(adj1$r),
          PValue = as.numeric(adj1$p), CI95_low = as.numeric(adj1$ci_low),
          CI95_high = as.numeric(adj1$ci_high),
          n_covariate_df = as.integer(adj1$n_covariate_df),
          covariates = as.character(adj1$covariates),
          status = as.character(adj1$status), reason = as.character(adj1$reason)
        )

        adj2 <- partial_cor(x, y, md, include_adnc = TRUE)
        k <- k + 1L
        out[[k]] <- data.table::data.table(
          threshold = threshold_label,
          adjustment_model = "Age_Sex_PMI_BrainPH_plus_ADNC_adjusted_partial_Pearson",
          analysis_celltype = ct, module = mod,
          gene_A = pr[[1L]], gene_B = pr[[2L]],
          n_donors = as.integer(adj2$n), correlation = as.numeric(adj2$r),
          PValue = as.numeric(adj2$p), CI95_low = as.numeric(adj2$ci_low),
          CI95_high = as.numeric(adj2$ci_high),
          n_covariate_df = as.integer(adj2$n_covariate_df),
          covariates = as.character(adj2$covariates),
          status = as.character(adj2$status), reason = as.character(adj2$reason)
        )
      }
    }
  }
  ans <- data.table::rbindlist(out, fill = TRUE)
  ans[, `:=`(FDR_global_all_edges = NA_real_,
             FDR_within_celltype_module = NA_real_)]
  ok <- ans$status == "SUCCESS" & is.finite(ans$PValue)
  if (any(ok)) {
    ans[ok, FDR_global_all_edges := stats::p.adjust(PValue, "BH"),
        by = .(threshold, adjustment_model)]
    ans[ok, FDR_within_celltype_module := stats::p.adjust(PValue, "BH"),
        by = .(threshold, adjustment_model, analysis_celltype, module)]
  }
  ans
}

log_msg("Running within-module networks with demographic/technical and ADNC adjustment.")
network20 <- run_network(d20, "MIN20")
network50 <- run_network(d50, "MIN50")
write_csv(network20, "11_WITHIN_MODULE_NETWORK_CONFOUNDER_ADJUSTED_MIN20.csv")
write_csv(network50, "12_WITHIN_MODULE_NETWORK_CONFOUNDER_ADJUSTED_MIN50.csv")
network_all <- data.table::rbindlist(list(network20, network50), fill = TRUE)
write_csv(network_all, "13_WITHIN_MODULE_NETWORK_CONFOUNDER_ADJUSTED_COMBINED.csv")

# ------------------- E. MIN20/MIN50 NETWORK STABILITY -------------------------
net_adj <- network_all[adjustment_model != "Unadjusted_Spearman"]
net_stability <- merge(
  net_adj[threshold == "MIN20",
    .(adjustment_model, analysis_celltype, module, gene_A, gene_B,
      r_MIN20 = correlation, q_MIN20 = FDR_global_all_edges,
      n_MIN20 = n_donors, status_MIN20 = status)],
  net_adj[threshold == "MIN50",
    .(adjustment_model, analysis_celltype, module, gene_A, gene_B,
      r_MIN50 = correlation, q_MIN50 = FDR_global_all_edges,
      n_MIN50 = n_donors, status_MIN50 = status)],
  by = c("adjustment_model", "analysis_celltype", "module", "gene_A", "gene_B"),
  all = TRUE
)
net_stability[, `:=`(
  direction_concordant = ifelse(
    is.finite(r_MIN20) & is.finite(r_MIN50), sign(r_MIN20) == sign(r_MIN50), NA
  ),
  absolute_r_change = abs(r_MIN50 - r_MIN20),
  FDR_significant_both = is.finite(q_MIN20) & is.finite(q_MIN50) &
    q_MIN20 < 0.05 & q_MIN50 < 0.05
)]
write_csv(net_stability, "14_NETWORK_MIN20_MIN50_STABILITY.csv")

# ---------------------- F. CANDIDATE SIGNAL REVIEW ----------------------------
candidate_review <- data.table::data.table()
if (file.exists(OPTIONAL_INPUTS[["candidate_set"]])) {
  cand <- fread_utf8(OPTIONAL_INPUTS[["candidate_set"]])
  if (all(c("pathology", "analysis_celltype", "gene_symbol") %in% names(cand))) {
    cand <- unique(cand[, .(
      pathology = norm_chr(pathology),
      analysis_celltype = norm_chr(analysis_celltype),
      gene_symbol = norm_chr(gene_symbol),
      candidate_rank_MIN20 = if ("candidate_rank" %in% names(cand))
        safe_num(cand$candidate_rank) else NA_real_
    )])
    cand[, candidate_id := paste(pathology, analysis_celltype, gene_symbol, sep = " | ")]
    candidate_review <- data.table::rbindlist(lapply(c("MIN20", "MIN50"), function(thr) {
      gene_cat_all[threshold == thr &
        paste(pathology, analysis_celltype, gene_symbol, sep = " | ") %in% cand$candidate_id]
    }), fill = TRUE)
    if (nrow(candidate_review)) {
      candidate_review <- merge(candidate_review, cand,
        by = c("pathology", "analysis_celltype", "gene_symbol"), all.x = TRUE)
    }
    for (nm in c("candidate_lodo_min20", "candidate_lodo_min50")) {
      if (file.exists(OPTIONAL_INPUTS[[nm]])) {
        lodo <- fread_utf8(OPTIONAL_INPUTS[[nm]])
        if (all(c("pathology", "analysis_celltype", "gene_symbol") %in% names(lodo))) {
          if (nm == "candidate_lodo_min20") lodo[, threshold := "MIN20"]
          if (nm == "candidate_lodo_min50") lodo[, threshold := "MIN50"]
          keep <- intersect(c("threshold", "pathology", "analysis_celltype", "gene_symbol",
            "n_LODO_success", "direction_concordance", "n_LODO_sign_flips",
            "max_relative_beta_deviation", "worst_omitted_donor"), names(lodo))
          candidate_review <- merge(candidate_review, lodo[, ..keep],
            by = c("threshold", "pathology", "analysis_celltype", "gene_symbol"),
            all.x = TRUE)
        }
      }
    }
    if (file.exists(OPTIONAL_INPUTS[["candidate_evidence"]])) {
      ce <- fread_utf8(OPTIONAL_INPUTS[["candidate_evidence"]])
      keep <- intersect(c("threshold", "pathology", "analysis_celltype", "gene_symbol",
        "P_categorical_MIN20", "FDR_categorical_candidate_set_MIN20",
        "P_categorical_MIN50", "FDR_categorical_candidate_set_MIN50"), names(ce))
      if (all(c("threshold", "pathology", "analysis_celltype", "gene_symbol") %in% keep)) {
        ce2 <- ce[, ..keep]
        ce2[, threshold := as.character(threshold)]
        candidate_review <- merge(candidate_review, ce2,
          by = c("threshold", "pathology", "analysis_celltype", "gene_symbol"), all.x = TRUE)
      }
    }
    write_csv(candidate_review, "15_PREVIOUSLY_PRIORITIZED_CANDIDATE_REVIEW.csv")
  }
} else {
  log_msg("Optional Stage 4.2.4.4 candidate set not found; candidate review skipped.")
}

# ----------------------------- G. INPUT AUDIT --------------------------------
file_audit <- data.table::data.table(
  input_name = names(INPUTS),
  input_path = as.character(INPUTS),
  exists = file.exists(INPUTS),
  size_bytes = as.numeric(file.info(INPUTS)$size),
  modified = as.character(file.info(INPUTS)$mtime)
)
write_csv(file_audit, "00_INPUT_FILE_AUDIT.csv")

log_msg("Writing final input and cohort QC audits.")
cohort_qc <- data.table::rbindlist(
  lapply(list(MIN20 = d20, MIN50 = d50), function(x) {
    x[, .(
      n_delta_rows = .N,
      n_donors = data.table::uniqueN(donor_label),
      n_genes = data.table::uniqueN(gene_symbol),
      n_celltypes = data.table::uniqueN(analysis_celltype),
      median_nuclei_HIP = if ("n_nuclei_HIP" %in% names(x)) median(safe_num(n_nuclei_HIP), na.rm = TRUE) else NA_real_,
      median_nuclei_LEC = if ("n_nuclei_LEC" %in% names(x)) median(safe_num(n_nuclei_LEC), na.rm = TRUE) else NA_real_
    )]
  }),
  idcol = "threshold",
  fill = TRUE
)
write_csv(cohort_qc, "16_METHOD_MATCHED_COHORT_QC.csv")

# ----------------------------- H. FIGURES -------------------------------------
save_plot <- function(p, stem, width, height) {
  ggplot2::ggsave(file.path(OUT_DIR, paste0(stem, ".pdf")), p,
    width = width, height = height, units = "in", device = "pdf", bg = "white")
  ggplot2::ggsave(file.path(OUT_DIR, paste0(stem, ".png")), p,
    width = width, height = height, units = "in", dpi = 300, bg = "white")
  ggplot2::ggsave(file.path(OUT_DIR, paste0(stem, ".tiff")), p,
    width = width, height = height, units = "in", dpi = 600,
    compression = "lzw", bg = "white")
}

# Figure 4G: complete gene-level categorical pathology atlas (MIN20 primary).
plot_gene <- data.table::copy(gene_cat20)
plot_gene[, neglog10_q := -log10(pmax(FDR_global_all_tests, 1e-300))]
plot_gene[, significant_global := is.finite(FDR_global_all_tests) &
            FDR_global_all_tests < 0.05]
p_gene <- ggplot2::ggplot(plot_gene,
  ggplot2::aes(x = gene_symbol, y = analysis_celltype, fill = neglog10_q)) +
  ggplot2::geom_tile(color = "white", linewidth = 0.18) +
  ggplot2::geom_point(data = plot_gene[significant_global == TRUE],
    ggplot2::aes(x = gene_symbol, y = analysis_celltype),
    inherit.aes = FALSE, shape = 8, size = 1.25, color = "black") +
  ggplot2::facet_wrap(~ pathology, ncol = 2) +
  ggplot2::scale_fill_viridis_c(option = "C", name = expression(-log[10](q))) +
  ggplot2::labs(
    title = "Comprehensive categorical neuropathology associations across the NAD gene panel",
    subtitle = "MIN20; each tile is an HC3 joint Wald test for categorical pathology; stars denote global BH q < 0.05",
    x = NULL, y = NULL
  ) +
  ggplot2::theme_bw(base_size = 9) +
  ggplot2::theme(
    plot.title = ggplot2::element_text(face = "bold", size = 13),
    strip.text = ggplot2::element_text(face = "bold", size = 10),
    axis.text.x = ggplot2::element_text(angle = 90, hjust = 1, vjust = 0.5, size = 5.5),
    axis.text.y = ggplot2::element_text(size = 7),
    panel.grid = ggplot2::element_blank(),
    legend.position = "right"
  )
save_plot(p_gene, "Figure4G_Comprehensive_Categorical_Pathology_Gene_Atlas", 16, 9)

# Figure S4J: adjusted network strength and globally significant edge counts.
net_for_plot <- network_all[
  adjustment_model %in% c(
    "Age_Sex_PMI_BrainPH_adjusted_partial_Pearson",
    "Age_Sex_PMI_BrainPH_plus_ADNC_adjusted_partial_Pearson"
  ) & status == "SUCCESS"
]
net_summary <- net_for_plot[, .(
  n_edges = .N,
  n_global_q_lt_005 = sum(FDR_global_all_edges < 0.05, na.rm = TRUE),
  median_abs_partial_r = stats::median(abs(correlation), na.rm = TRUE)
), by = .(threshold, adjustment_model, analysis_celltype, module)]
write_csv(net_summary, "17_NETWORK_ADJUSTED_SUMMARY_BY_CELLTYPE_MODULE.csv")
p_net <- ggplot2::ggplot(net_summary,
  ggplot2::aes(x = module, y = analysis_celltype, fill = median_abs_partial_r)) +
  ggplot2::geom_tile(color = "white", linewidth = 0.3) +
  ggplot2::geom_text(ggplot2::aes(label = paste0(n_global_q_lt_005, "/", n_edges)), size = 2.5) +
  ggplot2::facet_grid(threshold ~ adjustment_model) +
  ggplot2::scale_fill_viridis_c(option = "B", name = "Median |partial r|") +
  ggplot2::labs(
    title = "Confounder-adjusted within-module NAD-network coordination",
    subtitle = "Cell labels show globally significant edges / successfully estimated edges",
    x = NULL, y = NULL
  ) +
  ggplot2::theme_bw(base_size = 8) +
  ggplot2::theme(
    plot.title = ggplot2::element_text(face = "bold", size = 12),
    axis.text.x = ggplot2::element_text(angle = 35, hjust = 1, size = 6),
    axis.text.y = ggplot2::element_text(size = 6),
    strip.text = ggplot2::element_text(size = 7, face = "bold"),
    panel.grid = ggplot2::element_blank()
  )
save_plot(p_net, "FigureS4J_Confounder_Adjusted_NAD_Network", 15, 8)

# Figure S4K: ordinal-trend and categorical-omnibus evidence comparison.
plot_compare <- ordinal_vs_cat[
  threshold == "MIN20" & is.finite(FDR_global_all_tests) &
    is.finite(FDR_ordinal_global)
]
plot_compare[, `:=`(
  neglog10_q_categorical = -log10(pmax(FDR_global_all_tests, 1e-300)),
  neglog10_q_ordinal = -log10(pmax(FDR_ordinal_global, 1e-300))
)]
p_compare <- ggplot2::ggplot(plot_compare,
  ggplot2::aes(x = neglog10_q_ordinal, y = neglog10_q_categorical,
               color = pathology)) +
  ggplot2::geom_point(alpha = 0.55, size = 1.25) +
  ggplot2::geom_vline(xintercept = -log10(0.05), linetype = 2, color = "grey40") +
  ggplot2::geom_hline(yintercept = -log10(0.05), linetype = 2, color = "grey40") +
  ggplot2::labs(
    title = "Ordinal-trend versus categorical neuropathology evidence",
    subtitle = "MIN20; both axes use global BH-adjusted q values",
    x = expression(-log[10](q[ordinal])),
    y = expression(-log[10](q[categorical])), color = "Pathology"
  ) +
  ggplot2::theme_bw(base_size = 10) +
  ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 12))
save_plot(p_compare, "FigureS4K_Ordinal_vs_Categorical_Pathology", 8.5, 7)

# Figure S4L: categorical module-level pathology associations (MIN20).
plot_module <- data.table::copy(module_cat20)
plot_module[, neglog10_q := -log10(pmax(FDR_global_all_modules, 1e-300))]
p_module <- ggplot2::ggplot(plot_module,
  ggplot2::aes(x = module, y = analysis_celltype, fill = neglog10_q)) +
  ggplot2::geom_tile(color = "white", linewidth = 0.3) +
  ggplot2::facet_wrap(~ pathology, ncol = 2) +
  ggplot2::scale_fill_viridis_c(option = "C", name = expression(-log[10](q))) +
  ggplot2::labs(
    title = "Categorical neuropathology associations of frozen NAD modules",
    subtitle = "MIN20; HC3 joint Wald tests; global BH correction across all module tests",
    x = NULL, y = NULL
  ) +
  ggplot2::theme_bw(base_size = 8) +
  ggplot2::theme(
    plot.title = ggplot2::element_text(face = "bold", size = 12),
    axis.text.x = ggplot2::element_text(angle = 35, hjust = 1, size = 6),
    axis.text.y = ggplot2::element_text(size = 6),
    strip.text = ggplot2::element_text(face = "bold"),
    panel.grid = ggplot2::element_blank()
  )
save_plot(p_module, "FigureS4L_Categorical_Module_Pathology", 13, 8)

# ----------------------------- I. FINAL SUMMARY -------------------------------
summarize_gene <- function(x) {
  data.table::data.table(
    threshold = unique(x$threshold)[1L],
    n_tests_attempted = as.integer(nrow(x)),
    n_tests_successful = as.integer(sum(x$status %in% c("SUCCESS", "SUCCESS_SPARSE_CATEGORY"))),
    n_tests_sparse_category = as.integer(sum(x$status == "SUCCESS_SPARSE_CATEGORY")),
    n_global_FDR_lt_005 = as.integer(sum(x$FDR_global_all_tests < 0.05, na.rm = TRUE)),
    n_pathology_FDR_lt_005 = as.integer(sum(x$FDR_global_by_pathology < 0.05, na.rm = TRUE)),
    n_celltype_pathology_FDR_lt_005 = as.integer(sum(x$FDR_within_celltype_pathology < 0.05, na.rm = TRUE)),
    minimum_global_FDR = if (any(is.finite(x$FDR_global_all_tests)))
      min(x$FDR_global_all_tests, na.rm = TRUE) else NA_real_
  )
}
gene_summary <- data.table::rbindlist(list(
  summarize_gene(gene_cat20), summarize_gene(gene_cat50)
), fill = TRUE)
module_summary <- module_cat_all[, .(
  n_tests_attempted = .N,
  n_tests_successful = sum(status %in% c("SUCCESS", "SUCCESS_SPARSE_CATEGORY")),
  n_global_FDR_lt_005 = sum(FDR_global_all_modules < 0.05, na.rm = TRUE),
  minimum_global_FDR = if (any(is.finite(FDR_global_all_modules)))
    min(FDR_global_all_modules, na.rm = TRUE) else NA_real_
), by = threshold]
network_summary <- network_all[
  adjustment_model != "Unadjusted_Spearman",
  .(
    n_edges_attempted = .N,
    n_edges_successful = sum(status == "SUCCESS"),
    n_global_FDR_lt_005 = sum(FDR_global_all_edges < 0.05, na.rm = TRUE),
    median_abs_correlation = stats::median(abs(correlation), na.rm = TRUE)
  ), by = .(threshold, adjustment_model)
]
# A tidy, fully interpretable summary is also written as separate tables.
write_csv(gene_summary, "18_GENE_CATEGORICAL_PATHOLOGY_SUMMARY.csv")
write_csv(module_summary, "19_MODULE_CATEGORICAL_PATHOLOGY_SUMMARY.csv")
write_csv(network_summary, "20_CONFOUNDER_ADJUSTED_NETWORK_SUMMARY.csv")

report_lines <- c(
  "STAGE 4.2.4.5 v1.0.1 — COMPREHENSIVE CATEGORICAL PATHOLOGY AND CONFOUNDER-ADJUSTED NETWORK VALIDATION",
  paste0("Completed: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  "",
  "FROZEN DESIGN",
  paste0("Genes: ", length(GENES)),
  paste0("Modules: ", length(MODULES)),
  paste0("Cell types: ", length(PRIMARY_CELLTYPES)),
  paste0("Pathology endpoints: ", paste(names(PATHOLOGY_RAW_FIELDS), collapse = ", ")),
  paste0("Expected gene-level test family per threshold: ",
         length(GENES) * length(PRIMARY_CELLTYPES) * length(PATHOLOGY_RAW_FIELDS)),
  paste0("Exact method: ", EXPECTED_METHOD),
  paste0("Exact enrichment: ", EXPECTED_ENRICHMENT),
  "Biological replicate: donor; regional outcome: LEC minus HIP.",
  "",
  "GENE-LEVEL CATEGORICAL PATHOLOGY RESULTS",
  paste(capture.output(print(gene_summary)), collapse = "\n"),
  "",
  "MODULE-LEVEL CATEGORICAL PATHOLOGY RESULTS",
  paste(capture.output(print(module_summary)), collapse = "\n"),
  "",
  "CONFOUNDER-ADJUSTED NETWORK RESULTS",
  paste(capture.output(print(network_summary)), collapse = "\n"),
  "",
  "MULTIPLE TESTING",
  "Gene-level global BH family: all successfully fitted gene x cell type x pathology tests within each threshold.",
  "Additional gene-level BH families: within pathology endpoint; within cell type x pathology endpoint.",
  "Module-level BH family: all successfully fitted module x cell type x pathology tests within each threshold.",
  "Network BH family: all successfully fitted edges within each threshold x adjustment model; local celltype-module families are also reported.",
  "",
  "INTERPRETATION LIMITS",
  "Categorical pathology tests are omnibus associations, not causal effects.",
  "Candidate-only categorical results from Stage 4.2.4.4 are not substituted for this complete-panel re-test.",
  "The same-platform restriction is verified against exact library profiles; method/enrichment factors are not re-entered as covariates because they are fixed by design.",
  "Network residual correlations are partial Pearson correlations after covariate adjustment, not causal or regulatory interactions.",
  "The additional ADNC adjustment is a sensitivity analysis and may remove disease-related biological covariance.",
  "No direct NAD+, NADH, NAD+/NADH ratio, enzyme activity or metabolic flux was measured.",
  "No H5AD was re-read and no pseudobulk extraction was repeated."
)
writeLines(report_lines, file.path(OUT_DIR, "21_STAGE4_2_4_5_FINAL_REPORT.txt"), useBytes = TRUE)

log_msg("Stage 4.2.4.5 v1.0.1 completed.")
log_msg("Output directory: ", OUT_DIR)
log_msg("Gene categorical models attempted: MIN20=", nrow(gene_cat20),
        "; MIN50=", nrow(gene_cat50), ".")
log_msg("Network edge-model rows: MIN20=", nrow(network20),
        "; MIN50=", nrow(network50), ".")
log_msg("Review 18_GENE_CATEGORICAL_PATHOLOGY_SUMMARY.csv, ",
        "20_CONFOUNDER_ADJUSTED_NETWORK_SUMMARY.csv and all model diagnostics before manuscript interpretation.")

writeLines(
  c("STAGE 4.2.4.5 COMPLETED", paste0("Time: ", Sys.time()),
    paste0("Output: ", OUT_DIR)),
  file.path(OUT_DIR, "99_STAGE4_2_4_5_COMPLETION.txt"),
  useBytes = TRUE
)
