###############################################################################
# RESULT 4 | STAGE 4.2.4.5.1 v1.0.5.2
# Leverage Diagnostics, Robust Inference and Pathology-category Effect Decomposition
#
# PURPOSE
#   1) Refit the complete frozen 59-gene x 6-cell-type x 4-pathology family
#      for MIN20 and MIN50, using the same donor-level LEC-HIP delta outcomes
#      and additive covariate design as Stage 4.2.4.5.
#   2) Diagnose leverage/influence at the donor level (hat values, Cook's D,
#      DFBETAS), explicitly identify observations behind HC3 warnings.
#   3) Compare HC0-HC5 sandwich covariance estimators. HC3 is retained as the
#      reference estimator; HC4/HC5 are leverage-sensitive robustness checks.
#   4) Decompose categorical pathology omnibus associations into covariate-
#      adjusted category means and all observed pairwise contrasts, without
#      collapsing pathology categories.
#   5) Repeat the same inference/decomposition for the six frozen module scores.
#   6) Perform targeted leave-one-flagged-donor-out checks for signals selected
#      by the prior full-family results or the current leverage-aware tests.
#
# BIOLOGICAL UNIT: donor. OUTCOME: LEC - HIP pseudobulk expression delta.
# v1.0.1 PATCHES:
#   - Avoid NSE-based unique(data.table[, .(analysis_celltype, pathology)])
#     in fixed-family grouping; construct grouping keys from explicit columns.
#   - Make prior-result deduplication and plot-selection keys explicit.
#   - Correct targeted LOO to use cached marker/outcome_col fields (the v1.0
#     checkpoint objects store marker, not pathology).
#   - Reuse the four v1.0 family checkpoints when input MD5 signatures match.
# v1.0.5.2 PATCHES:
#   - Correct the MIN20 module-level targeted LOO call to use MROB, not GROB.
#   - Validate an existing LOO cache against the exact prioritized
#     model_key x flagged-donor pairs expected from current robust results.
#   - Preserve an invalid legacy LOO cache before recomputing it.
#   - Write an explicit LOO cache validation audit table.
# NO H5AD READ; NO PSEUDOBULK RE-EXTRACTION.
#
# MULTIPLE TESTING:
#   Gene omnibus family: fixed planned n=1,416 per threshold and covariance type.
#   Module omnibus family: fixed planned n=144 per threshold and covariance type.
#   Pairwise contrast families use fixed maximum planned pair counts, including
#   contrasts not estimable because a category is absent or sparse.
#
# INTERPRETATION:
#   Categorical tests are omnibus associations, not ordinal trends or causal
#   effects. Adjusted category means are model-standardized estimates. Pairwise
#   contrasts are exploratory decomposition and do not establish progression.
#   Transcript abundance is not NAD+ concentration, NAD+/NADH ratio, enzyme
#   activity, or metabolic flux. A singleton pathology category is flagged as
#   intrinsically fragile even if a numerical estimate can be produced.
###############################################################################

options(stringsAsFactors = FALSE, scipen = 999)

# ------------------------------- USER PATHS ----------------------------------
ROOT <- "@AD8_ROOT@/Result4_CellType_BrainRegion_Contextualization"
PB_DIR <- file.path(ROOT, "Stage4_2_2_DonorLevel_Pseudobulk_NAD_Network_v1_0")
STAGE4243_DIR <- file.path(ROOT, "Stage4_2_4_3_MethodAware_HIP_LEC_NAD_Neuropathology_Interaction_v1_0_1")
STAGE4245_DIR <- file.path(ROOT, "Stage4_2_4_5_Comprehensive_Categorical_Pathology_ConfounderAdjusted_Network_v1_0")
OUT_DIR <- file.path(ROOT, "Stage4_2_4_5_1_Leverage_Robust_Inference_Pathology_Decomposition_v1_0")

GENE_PANEL_FILE <- file.path(PB_DIR, "03_COMMON_NAD_GENE_PANEL_ACROSS_FOUR_REGIONS.csv")
DELTA20_FILE <- file.path(STAGE4243_DIR, "03_PAIRED_DONOR_DELTA_EXPRESSION_MIN20.csv")
DELTA50_FILE <- file.path(STAGE4243_DIR, "04_PAIRED_DONOR_DELTA_EXPRESSION_MIN50.csv")
MODULE20_FILE <- file.path(STAGE4245_DIR, "06_DONOR_LEVEL_FROZEN_MODULE_SCORES_MIN20.csv")
MODULE50_FILE <- file.path(STAGE4245_DIR, "07_DONOR_LEVEL_FROZEN_MODULE_SCORES_MIN50.csv")
PREV_GENE20_FILE <- file.path(STAGE4245_DIR, "02_COMPREHENSIVE_CATEGORICAL_GENE_PATHOLOGY_MIN20.csv")
PREV_GENE50_FILE <- file.path(STAGE4245_DIR, "03_COMPREHENSIVE_CATEGORICAL_GENE_PATHOLOGY_MIN50.csv")
PREV_MOD20_FILE <- file.path(STAGE4245_DIR, "08_CATEGORICAL_MODULE_PATHOLOGY_MIN20.csv")
PREV_MOD50_FILE <- file.path(STAGE4245_DIR, "09_CATEGORICAL_MODULE_PATHOLOGY_MIN50.csv")
METHOD_AUDIT_FILE <- file.path(STAGE4245_DIR, "01_EXACT_METHOD_ENRICHMENT_RECONCILIATION.csv")

PRIMARY_CELLTYPES <- c(
  "Astrocyte",
  "Immune subclass (Micro-PVM-containing taxonomy)",
  "Oligodendrocyte",
  "OPC",
  "Neuronal: Glutamatergic",
  "Neuronal: GABAergic"
)
PATHOLOGY_RAW_FIELDS <- c(ADNC = "ADNC_raw", Thal = "Thal_raw",
                          Braak = "Braak_raw", CERAD = "CERAD_raw")
VCOV_TYPES <- c("HC0", "HC1", "HC2", "HC3", "HC4", "HC5")
PAIR_TYPES <- c("HC2", "HC3", "HC4")
MIN_MODEL_N <- 20L
MIN_PATHOLOGY_LEVELS <- 3L
PLANNED_GENE_TESTS <- 59L * 6L * 4L
PLANNED_MODULE_TESTS <- 6L * 6L * 4L
PAIR_COUNTS <- c(ADNC = 6L, Thal = 15L, Braak = 15L, CERAD = 6L)
PLANNED_GENE_PAIRS <- 59L * 6L * sum(PAIR_COUNTS)
PLANNED_MODULE_PAIRS <- 6L * 6L * sum(PAIR_COUNTS)

# ------------------------------- PACKAGES ------------------------------------
required_pkgs <- c("data.table", "sandwich", "ggplot2")
missing_pkgs <- required_pkgs[!vapply(required_pkgs, requireNamespace,
                                      logical(1), quietly = TRUE)]
if (length(missing_pkgs)) {
  stop("Missing packages: ", paste(missing_pkgs, collapse = ", "),
       ". Install with install.packages(c('data.table','sandwich','ggplot2')).",
       call. = FALSE)
}

# ------------------------------- INITIALIZE ----------------------------------
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
LOG_FILE <- file.path(OUT_DIR, "00_EXECUTION_LOG.txt")
if (file.exists(LOG_FILE)) file.remove(LOG_FILE)

log_msg <- function(...) {
  z <- paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " | ",
              paste0(..., collapse = ""))
  cat(z, "\n")
  cat(z, "\n", file = LOG_FILE, append = TRUE)
}
stop_log <- function(...) {
  z <- paste0(..., collapse = "")
  log_msg("STOP: ", z)
  writeLines(c("STAGE 4.2.4.5.1 STOP REPORT", z,
               paste("Time:", Sys.time())),
             file.path(OUT_DIR, "99_STOP_REPORT.txt"), useBytes = TRUE)
  stop(z, call. = FALSE)
}
need_file <- function(p, label) if (!file.exists(p)) stop_log(label, " not found: ", p)
fread_u <- function(p) data.table::fread(p, encoding = "UTF-8", data.table = TRUE,
                                          check.names = FALSE, showProgress = FALSE)
write_csv <- function(x, nm) {
  x <- data.table::as.data.table(x)
  if (ncol(x) == 0L) x <- data.table::data.table(STATUS = character(), NOTE = character())
  data.table::fwrite(x, file.path(OUT_DIR, nm), na = "", bom = TRUE)
}
norm_chr <- function(x) {
  z <- trimws(as.character(x)); z[is.na(z) | z == ""] <- NA_character_; z
}
safe_num <- function(x) suppressWarnings(as.numeric(as.character(x)))

log_msg("Stage 4.2.4.5.1 v1.0.5.2 started.")
log_msg("No H5AD read and no pseudobulk extraction will be repeated.")
log_msg("Output directory: ", OUT_DIR)

# -------------------------------- INPUT AUDIT --------------------------------
for (p in c(GENE_PANEL_FILE, DELTA20_FILE, DELTA50_FILE,
            MODULE20_FILE, MODULE50_FILE,
            PREV_GENE20_FILE, PREV_GENE50_FILE,
            PREV_MOD20_FILE, PREV_MOD50_FILE, METHOD_AUDIT_FILE)) need_file(p, basename(p))
method_audit <- fread_u(METHOD_AUDIT_FILE)
if (!all(c("status") %in% names(method_audit)) || any(method_audit$status != "PASS"))
  stop_log("Stage 4.2.4.5 exact method/enrichment audit is not PASS; stop before refitting.")

panel0 <- fread_u(GENE_PANEL_FILE)
if (!all(c("gene_symbol", "module") %in% names(panel0)))
  stop_log("Frozen panel must contain gene_symbol and module.")
panel <- unique(data.table::data.table(gene_symbol = norm_chr(panel0$gene_symbol),
                                       module = norm_chr(panel0$module)))
panel <- panel[!is.na(gene_symbol) & !is.na(module)]
if (anyDuplicated(panel$gene_symbol) || data.table::uniqueN(panel$gene_symbol) != 59L ||
    data.table::uniqueN(panel$module) != 6L)
  stop_log("Frozen panel does not match 59 unique genes / 6 modules.")
GENES <- sort(panel$gene_symbol)
MODULES <- sort(unique(panel$module))

required_delta <- c("analysis_celltype", "donor_label", "gene_symbol",
                    "delta_LEC_minus_HIP", "age", "sex", "PMI", "brain_pH",
                    "ADNC_raw", "Thal_raw", "Braak_raw", "CERAD_raw")
validate_delta <- function(x, label) {
  miss <- setdiff(required_delta, names(x))
  if (length(miss)) stop_log(label, " missing columns: ", paste(miss, collapse = ", "))
  x[, `:=`(analysis_celltype = norm_chr(analysis_celltype),
           donor_label = norm_chr(donor_label), gene_symbol = norm_chr(gene_symbol),
           delta_LEC_minus_HIP = safe_num(delta_LEC_minus_HIP),
           age = safe_num(age), PMI = safe_num(PMI), brain_pH = safe_num(brain_pH),
           sex = norm_chr(sex), ADNC_raw = norm_chr(ADNC_raw),
           Thal_raw = norm_chr(Thal_raw), Braak_raw = norm_chr(Braak_raw),
           CERAD_raw = norm_chr(CERAD_raw))]
  if (anyDuplicated(x[, .(analysis_celltype, donor_label, gene_symbol)]))
    stop_log(label, " has duplicated celltype-donor-gene rows.")
  if (!setequal(unique(x$gene_symbol), GENES))
    stop_log(label, " gene set differs from frozen 59-gene panel.")
  if (!all(PRIMARY_CELLTYPES %in% unique(x$analysis_celltype)))
    stop_log(label, " missing one or more frozen cell types.")
  if (any(!is.finite(x$delta_LEC_minus_HIP)))
    stop_log(label, " contains non-finite delta expression values.")
  x
}

d20 <- validate_delta(fread_u(DELTA20_FILE), "MIN20")
d50 <- validate_delta(fread_u(DELTA50_FILE), "MIN50")
s20 <- fread_u(MODULE20_FILE)
s50 <- fread_u(MODULE50_FILE)
prev_g20 <- fread_u(PREV_GENE20_FILE)
prev_g50 <- fread_u(PREV_GENE50_FILE)
prev_m20 <- fread_u(PREV_MOD20_FILE)
prev_m50 <- fread_u(PREV_MOD50_FILE)

required_score <- c("analysis_celltype", "donor_label", "module", "module_score",
                    "age", "sex", "PMI", "brain_pH", "ADNC_raw", "Thal_raw",
                    "Braak_raw", "CERAD_raw")
validate_scores <- function(x, label) {
  miss <- setdiff(required_score, names(x))
  if (length(miss)) stop_log(label, " missing columns: ", paste(miss, collapse = ", "))
  x[, `:=`(analysis_celltype = norm_chr(analysis_celltype),
           donor_label = norm_chr(donor_label), module = norm_chr(module),
           module_score = safe_num(module_score), age = safe_num(age),
           PMI = safe_num(PMI), brain_pH = safe_num(brain_pH), sex = norm_chr(sex),
           ADNC_raw = norm_chr(ADNC_raw), Thal_raw = norm_chr(Thal_raw),
           Braak_raw = norm_chr(Braak_raw), CERAD_raw = norm_chr(CERAD_raw))]
  if (!all(MODULES %in% unique(x$module))) stop_log(label, " missing frozen modules.")
  x
}
s20 <- validate_scores(s20, "Module scores MIN20")
s50 <- validate_scores(s50, "Module scores MIN50")

input_audit <- data.table::data.table(
  input = c("gene_panel", "delta_MIN20", "delta_MIN50", "module_scores_MIN20",
            "module_scores_MIN50", "previous_gene_MIN20", "previous_gene_MIN50",
            "previous_module_MIN20", "previous_module_MIN50", "exact_method_enrichment_audit"),
  path = c(GENE_PANEL_FILE, DELTA20_FILE, DELTA50_FILE, MODULE20_FILE, MODULE50_FILE,
           PREV_GENE20_FILE, PREV_GENE50_FILE, PREV_MOD20_FILE, PREV_MOD50_FILE, METHOD_AUDIT_FILE),
  exists = TRUE,
  rows = c(nrow(panel), nrow(d20), nrow(d50), nrow(s20), nrow(s50),
           nrow(prev_g20), nrow(prev_g50), nrow(prev_m20), nrow(prev_m50), nrow(method_audit))
)
write_csv(input_audit, "01_INPUT_AUDIT.csv")
log_msg("Inputs loaded: genes=", length(GENES), "; modules=", length(MODULES),
        "; MIN20 delta rows=", nrow(d20), "; MIN50 delta rows=", nrow(d50))

# ---------------------------- PATHOLOGY CODING -------------------------------
roman_to_integer <- function(x) {
  x <- toupper(trimws(as.character(x)))
  lut <- c("0" = 0, "I" = 1, "II" = 2, "III" = 3,
           "IV" = 4, "V" = 5, "VI" = 6)
  as.numeric(unname(lut[x]))
}
encode_pathology <- function(x, marker) {
  x <- trimws(as.character(x))
  if (marker == "ADNC") {
    lut <- c("Not AD" = 0, "Low" = 1, "Intermediate" = 2, "High" = 3)
    return(as.numeric(unname(lut[x])))
  }
  if (marker == "Thal") {
    out <- suppressWarnings(as.numeric(sub("^.*?([0-5]).*$", "\\1", x, perl = TRUE)))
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

# ----------------------------- MODEL BUILDING --------------------------------
prepare_md <- function(dat, outcome_col, marker, omit_donor = NULL) {
  raw_col <- unname(PATHOLOGY_RAW_FIELDS[[marker]])
  if (is.null(raw_col) || !raw_col %in% names(dat)) return(NULL)
  md <- data.frame(
    donor_label = as.character(dat$donor_label),
    outcome = safe_num(dat[[outcome_col]]),
    pathology_score = encode_pathology(dat[[raw_col]], marker),
    age_num = safe_num(dat$age), sex_factor = factor(as.character(dat$sex)),
    pmi_num = safe_num(dat$PMI), ph_num = safe_num(dat$brain_pH),
    stringsAsFactors = FALSE
  )
  if (!is.null(omit_donor)) md <- md[md$donor_label != omit_donor, , drop = FALSE]
  md <- md[stats::complete.cases(md), , drop = FALSE]
  if (nrow(md)) md <- md[!duplicated(md$donor_label), , drop = FALSE]
  if (!nrow(md)) return(md)
  md$sex_factor <- droplevels(md$sex_factor)
  md$pathology_factor <- droplevels(factor(md$pathology_score))
  md$age_z <- if (is.finite(stats::sd(md$age_num)) && stats::sd(md$age_num) > 0)
    as.numeric(scale(md$age_num)) else 0
  md$pmi_z <- if (is.finite(stats::sd(md$pmi_num)) && stats::sd(md$pmi_num) > 0)
    as.numeric(scale(md$pmi_num)) else 0
  md$ph_z <- if (is.finite(stats::sd(md$ph_num)) && stats::sd(md$ph_num) > 0)
    as.numeric(scale(md$ph_num)) else 0
  md
}

build_formula <- function(md) {
  terms <- "pathology_factor"
  if (length(unique(md$age_z)) > 1L) terms <- c(terms, "age_z")
  if (nlevels(droplevels(md$sex_factor)) > 1L) terms <- c(terms, "sex_factor")
  if (length(unique(md$pmi_z)) > 1L) terms <- c(terms, "pmi_z")
  if (length(unique(md$ph_z)) > 1L) terms <- c(terms, "ph_z")
  list(formula = stats::as.formula(paste("outcome ~", paste(terms, collapse = " + "))),
       covariates = if (length(terms) > 1L) paste(terms[-1L], collapse = " + ") else "None")
}

capture_vcov <- function(fit, type) {
  warns <- character(0); err <- NA_character_
  V <- withCallingHandlers(
    tryCatch(sandwich::vcovHC(fit, type = type),
             error = function(e) { err <<- conditionMessage(e); NULL }),
    warning = function(w) {
      warns <<- c(warns, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  list(V = V, warning = paste(unique(warns), collapse = " | "), error = err)
}

wald_from_vcov <- function(fit, V) {
  ans <- list(F = NA_real_, p = NA_real_, df_num = NA_integer_,
              df_den = NA_integer_, status = "COVARIANCE_UNAVAILABLE")
  if (is.null(V) || !is.matrix(V) || any(!is.finite(V))) return(ans)
  b <- stats::coef(fit)
  idx <- grep("^pathology_factor", names(b))
  if (!length(idx) || any(!is.finite(b[idx]))) {
    ans$status <- "PATHOLOGY_COEFFICIENT_UNAVAILABLE"; return(ans)
  }
  VV <- V[idx, idx, drop = FALSE]
  VV <- (VV + t(VV)) / 2
  ev <- tryCatch(eigen(VV, symmetric = TRUE, only.values = TRUE)$values,
                 error = function(e) NA_real_)
  if (any(!is.finite(ev)) || any(ev <= max(abs(ev), na.rm = TRUE) * 1e-10)) {
    ans$status <- "SINGULAR_OR_NON_POSITIVE_PATHOLOGY_COVARIANCE"; return(ans)
  }
  W <- tryCatch(as.numeric(t(b[idx]) %*% solve(VV, b[idx])),
                error = function(e) NA_real_)
  q <- length(idx); rdf <- stats::df.residual(fit)
  if (!is.finite(W) || W < 0 || rdf <= 0) {
    ans$status <- "WALD_STATISTIC_UNAVAILABLE"; return(ans)
  }
  fval <- W / q
  pval <- stats::pf(fval, df1 = q, df2 = rdf, lower.tail = FALSE)
  if (!is.finite(pval)) { ans$status <- "WALD_P_VALUE_UNAVAILABLE"; return(ans) }
  list(F = fval, p = max(pval, .Machine$double.xmin), df_num = as.integer(q),
       df_den = as.integer(rdf), status = "SUCCESS")
}

model_diagnostics <- function(fit, md, model_key) {
  n <- nrow(md); p <- length(stats::coef(fit))
  h <- tryCatch(stats::hatvalues(fit), error = function(e) rep(NA_real_, n))
  cd <- tryCatch(stats::cooks.distance(fit), error = function(e) rep(NA_real_, n))
  db <- tryCatch(stats::dfbetas(fit), error = function(e) NULL)
  dbmax <- if (is.null(db)) rep(NA_real_, n) else apply(abs(as.matrix(db)), 1, function(z)
    if (all(!is.finite(z))) NA_real_ else max(z[is.finite(z)]))
  hat_cut <- 2 * p / n
  cook_cut <- 4 / n
  dfb_cut <- 2 / sqrt(n)
  obs <- data.table::data.table(
    model_key = model_key, observation_index = seq_len(n), donor_label = md$donor_label,
    pathology_level = as.character(md$pathology_factor),
    leverage_hat = as.numeric(h), cooks_distance = as.numeric(cd),
    max_abs_DFBETAS = as.numeric(dbmax),
    flag_hat_2p_over_n = is.finite(h) & h > hat_cut,
    flag_cook_4_over_n = is.finite(cd) & cd > cook_cut,
    flag_DFBETAS_2_over_sqrt_n = is.finite(dbmax) & dbmax > dfb_cut
  )
  obs[, any_influence_flag := flag_hat_2p_over_n | flag_cook_4_over_n |
        flag_DFBETAS_2_over_sqrt_n]
  summary <- data.table::data.table(
    model_key = model_key, n_donors = n, design_parameters = p,
    max_leverage = if (any(is.finite(h))) max(h, na.rm = TRUE) else NA_real_,
    mean_leverage = if (any(is.finite(h))) mean(h, na.rm = TRUE) else NA_real_,
    leverage_cut_2p_over_n = hat_cut,
    n_leverage_above_2p_over_n = sum(obs$flag_hat_2p_over_n, na.rm = TRUE),
    max_cooks_distance = if (any(is.finite(cd))) max(cd, na.rm = TRUE) else NA_real_,
    cooks_cut_4_over_n = cook_cut,
    n_cooks_above_4_over_n = sum(obs$flag_cook_4_over_n, na.rm = TRUE),
    max_abs_DFBETAS = if (any(is.finite(dbmax))) max(dbmax, na.rm = TRUE) else NA_real_,
    DFBETAS_cut_2_over_sqrt_n = dfb_cut,
    n_DFBETAS_above_cut = sum(obs$flag_DFBETAS_2_over_sqrt_n, na.rm = TRUE)
  )
  list(summary = summary, observations = obs)
}

fit_model <- function(dat, outcome_col, marker, model_key, omit_donor = NULL) {
  md <- prepare_md(dat, outcome_col, marker, omit_donor)
  fail <- list(status = "SKIPPED", reason = "Insufficient complete-case data.",
               md = md, fit = NULL, covariates = NA_character_,
               n_donors = if (is.null(md)) 0L else nrow(md),
               n_levels = if (is.null(md) || !nrow(md)) 0L else
                 data.table::uniqueN(md$pathology_factor), min_category_n = NA_integer_,
               category_counts = NA_character_, diagnostics = NULL, vcovs = list(),
               robust = list())
  if (is.null(md) || nrow(md) < MIN_MODEL_N) {
    fail$reason <- paste0("Complete-case donor n < ", MIN_MODEL_N, "."); return(fail)
  }
  counts <- table(md$pathology_factor)
  fail$n_donors <- nrow(md); fail$n_levels <- length(counts)
  fail$min_category_n <- min(counts)
  fail$category_counts <- paste(paste0(names(counts), "=", as.integer(counts)), collapse = " | ")
  if (length(counts) < MIN_PATHOLOGY_LEVELS) {
    fail$reason <- "Observed pathology levels < 3."; return(fail)
  }
  if (!is.finite(stats::sd(md$outcome)) || stats::sd(md$outcome) <= 0) {
    fail$reason <- "Outcome has zero variance."; return(fail)
  }
  built <- build_formula(md)
  X <- stats::model.matrix(built$formula, data = md)
  if (qr(X)$rank < ncol(X)) {
    fail$reason <- "Rank-deficient design matrix."; return(fail)
  }
  fit <- tryCatch(stats::lm(built$formula, data = md), error = function(e) e)
  if (inherits(fit, "error")) {
    fail$reason <- conditionMessage(fit); return(fail)
  }
  dg <- model_diagnostics(fit, md, model_key)
  vcovs <- list(); robust <- list()
  for (tp in VCOV_TYPES) {
    cv <- capture_vcov(fit, tp)
    vcovs[[tp]] <- cv
    wt <- wald_from_vcov(fit, cv$V)
    robust[[tp]] <- data.table::data.table(
      model_key = model_key, vcov_type = tp, F_robust = wt$F,
      P_robust = wt$p, df_num = wt$df_num, df_den = wt$df_den,
      inference_status = wt$status, covariance_warning = cv$warning,
      covariance_error = cv$error
    )
  }
  list(status = "SUCCESS", reason = "Model fitted.", md = md, fit = fit,
       covariates = built$covariates, n_donors = nrow(md),
       n_levels = length(counts), min_category_n = min(counts),
       category_counts = fail$category_counts, diagnostics = dg,
       vcovs = vcovs, robust = robust)
}

# ---------------------- ADJUSTED CATEGORY MEANS/CONTRASTS --------------------
make_category_design <- function(obj) {
  fit <- obj$fit; md <- obj$md
  levs <- levels(md$pathology_factor)
  sex_levels <- levels(droplevels(md$sex_factor))
  sex_weights <- as.numeric(prop.table(table(md$sex_factor)))
  if (!length(sex_levels)) { sex_levels <- "Unknown"; sex_weights <- 1 }
  term_obj <- stats::delete.response(stats::terms(fit))
  out <- list()
  for (lv in levs) {
    nd <- data.frame(
      pathology_factor = factor(rep(lv, length(sex_levels)), levels = levs),
      age_z = rep(0, length(sex_levels)), pmi_z = rep(0, length(sex_levels)),
      ph_z = rep(0, length(sex_levels)),
      sex_factor = factor(sex_levels, levels = levels(md$sex_factor))
    )
    Xm <- tryCatch(stats::model.matrix(term_obj, data = nd,
                                       contrasts.arg = fit$contrasts,
                                       xlev = fit$xlevels), error = function(e) NULL)
    if (is.null(Xm)) return(NULL)
    cn <- names(stats::coef(fit))
    if (!all(cn %in% colnames(Xm))) return(NULL)
    Xm <- Xm[, cn, drop = FALSE]
    xbar <- as.numeric(crossprod(sex_weights, Xm))
    names(xbar) <- cn
    out[[lv]] <- xbar
  }
  out
}

pathology_label <- function(marker, level) {
  z <- as.character(level)
  if (marker == "ADNC") return(unname(c("0"="Not AD", "1"="Low", "2"="Intermediate", "3"="High")[z]))
  if (marker == "Thal") return(paste0("Thal ", z))
  if (marker == "Braak") return(paste0("Braak ", unname(c("0"="0", "1"="I", "2"="II", "3"="III", "4"="IV", "5"="V", "6"="VI")[z])))
  if (marker == "CERAD") return(unname(c("0"="Absent", "1"="Sparse", "2"="Moderate", "3"="Frequent")[z]))
  z
}

make_decomposition <- function(obj, model_key, threshold, model_class,
                                vcov_types = PAIR_TYPES) {
  if (obj$status != "SUCCESS") return(list(means = list(), pairs = list()))
  Xbar <- make_category_design(obj)
  if (is.null(Xbar)) return(list(means = list(), pairs = list()))
  means <- list(); pairs <- list(); km <- 0L; kp <- 0L
  levs <- names(Xbar); fit <- obj$fit; b <- stats::coef(fit)
  df <- stats::df.residual(fit); tcrit <- stats::qt(0.975, df)
  pair_idx <- utils::combn(seq_along(levs), 2)
  for (tp in vcov_types) {
    V <- obj$vcovs[[tp]]$V
    if (is.null(V) || any(!is.finite(V))) next
    for (lv in levs) {
      x <- Xbar[[lv]]
      est <- sum(x * b[names(x)])
      vv <- as.numeric(t(x) %*% V[names(x), names(x), drop = FALSE] %*% x)
      se <- if (is.finite(vv) && vv >= 0) sqrt(vv) else NA_real_
      km <- km + 1L
      means[[km]] <- data.table::data.table(
        model_key = model_key, model_class = model_class, threshold = threshold,
        vcov_type = tp, pathology_level = lv, pathology_level_label = pathology_label(sub("^.*\\|", "", model_key), lv), adjusted_mean = est,
        robust_SE = se, CI95_low = est - tcrit * se, CI95_high = est + tcrit * se,
        n_donors = obj$n_donors, min_category_n = obj$min_category_n,
        category_counts = obj$category_counts,
        reliability_flag = if (obj$min_category_n < 2L) "SINGLETON_CATEGORY_PRESENT" else
          if (obj$min_category_n < 3L) "SPARSE_CATEGORY_PRESENT" else "NO_CATEGORY_BELOW_3"
      )
    }
    for (jj in seq_len(ncol(pair_idx))) {
      a <- levs[pair_idx[1L, jj]]; z <- levs[pair_idx[2L, jj]]
      cc <- Xbar[[a]] - Xbar[[z]]
      est <- sum(cc * b[names(cc)])
      vv <- as.numeric(t(cc) %*% V[names(cc), names(cc), drop = FALSE] %*% cc)
      se <- if (is.finite(vv) && vv > 0) sqrt(vv) else NA_real_
      tt <- if (is.finite(se) && se > 0) est / se else NA_real_
      pp <- if (is.finite(tt)) 2 * stats::pt(abs(tt), df = df, lower.tail = FALSE) else NA_real_
      kp <- kp + 1L
      pairs[[kp]] <- data.table::data.table(
        model_key = model_key, model_class = model_class, threshold = threshold,
        pathology = sub("^.*\\|", "", model_key), vcov_type = tp,
        category_1 = a, category_2 = z, category_1_label = pathology_label(sub("^.*\\|", "", model_key), a),
        category_2_label = pathology_label(sub("^.*\\|", "", model_key), z), contrast = paste0(a, " - ", z),
        estimate_difference = est, robust_SE = se, statistic_t = tt,
        df = df, P_pairwise = pp,
        CI95_low = est - tcrit * se, CI95_high = est + tcrit * se,
        n_donors = obj$n_donors, min_category_n = obj$min_category_n,
        category_counts = obj$category_counts,
        reliability_flag = if (obj$min_category_n < 2L) "SINGLETON_CATEGORY_PRESENT" else
          if (obj$min_category_n < 3L) "SPARSE_CATEGORY_PRESENT" else "NO_CATEGORY_BELOW_3"
      )
    }
  }
  list(means = means, pairs = pairs)
}

# --------------------------- RESULT COLLECTION -------------------------------
gene_robust <- list(); module_robust <- list()
gene_diag <- list(); module_diag <- list()
gene_influence <- list(); module_influence <- list()
gene_warn <- list(); module_warn <- list()
gene_means <- list(); module_means <- list()
gene_pairs <- list(); module_pairs <- list()
selected_models <- list(); selected_keys <- character(0)
kg <- km <- kd_g <- kd_m <- ki_g <- ki_m <- kw_g <- kw_m <- 0L
kmean_g <- kmean_m <- kpair_g <- kpair_m <- 0L

run_family <- function(dat, class_label, threshold, outcome_col, features,
                       class_key_col) {
  out <- list(robust = list(), diag = list(), influence = list(), warnings = list(),
              means = list(), pairs = list(), objects = list())
  idx <- 0L
  total <- length(PRIMARY_CELLTYPES) * length(features) * length(PATHOLOGY_RAW_FIELDS)
  for (ct in PRIMARY_CELLTYPES) {
    for (feat in features) {
      for (marker in names(PATHOLOGY_RAW_FIELDS)) {
        idx <- idx + 1L
        sub <- if (class_label == "GENE") dat[analysis_celltype == ct & get(class_key_col) == feat] else
          dat[analysis_celltype == ct & get(class_key_col) == feat]
        key <- paste(class_label, threshold, ct, feat, marker, sep = "|")
        obj <- fit_model(sub, outcome_col, marker, key)
        if (obj$status == "SUCCESS") {
          out$diag[[length(out$diag) + 1L]] <- cbind(
            data.table::data.table(model_key = key, model_class = class_label, threshold = threshold,
                                   analysis_celltype = ct, feature = feat,
                                   pathology = marker, model_status = obj$status,
                                   model_reason = obj$reason, covariates = obj$covariates,
                                   n_pathology_levels = obj$n_levels,
                                   min_category_n = obj$min_category_n,
                                   category_counts = obj$category_counts), obj$diagnostics$summary[, -1L]
          )
          flagged <- obj$diagnostics$observations[any_influence_flag == TRUE]
          if (nrow(flagged)) {
            flagged[, `:=`(model_class = class_label, threshold = threshold,
                           analysis_celltype = ct, feature = feat, pathology = marker)]
            out$influence[[length(out$influence) + 1L]] <- flagged
          }
          for (tp in VCOV_TYPES) {
            rr <- data.table::copy(obj$robust[[tp]])
            rr[, `:=`(model_class = class_label, threshold = threshold,
                      analysis_celltype = ct, feature = feat, pathology = marker,
                      n_donors = obj$n_donors, n_pathology_levels = obj$n_levels,
                      min_category_n = obj$min_category_n,
                      category_counts = obj$category_counts,
                      covariates = obj$covariates,
                      reliability_flag = if (obj$min_category_n < 2L) "SINGLETON_CATEGORY_PRESENT" else
                        if (obj$min_category_n < 3L) "SPARSE_CATEGORY_PRESENT" else "NO_CATEGORY_BELOW_3")]
            out$robust[[length(out$robust) + 1L]] <- rr
            if (!is.na(rr$covariance_warning[1L]) && nzchar(rr$covariance_warning[1L])) {
              wtxt <- rr$covariance_warning[1L]
              hit <- regmatches(wtxt, regexpr("observation\\(s\\)[^0-9]*[0-9, ]+", wtxt, perl = TRUE))
              widx <- if (length(hit) && nzchar(hit)) suppressWarnings(as.integer(
                unlist(strsplit(gsub("[^0-9,]", "", hit), ",")))) else integer(0)
              widx <- widx[is.finite(widx) & widx >= 1L & widx <= nrow(obj$md)]
              wdon <- if (length(widx)) obj$md$donor_label[widx] else character(0)
              out$warnings[[length(out$warnings) + 1L]] <- data.table::data.table(
                model_key = key, model_class = class_label, threshold = threshold,
                analysis_celltype = ct, feature = feat, pathology = marker,
                vcov_type = tp, warning = wtxt,
                warning_observation_indices = paste(widx, collapse = ";"),
                warning_donor_labels = paste(wdon, collapse = ";"))
            }
          }
          dec <- make_decomposition(obj, key, threshold, class_label)
          if (length(dec$means)) out$means <- c(out$means, dec$means)
          if (length(dec$pairs)) out$pairs <- c(out$pairs, dec$pairs)
          # Retain object only if selected later; store compact essentials for now.
          out$objects[[key]] <- list(dat = sub, marker = marker, outcome_col = outcome_col,
                                     class_label = class_label, threshold = threshold,
                                     ct = ct, feat = feat,
                                     diagnostics = obj$diagnostics$observations,
                                     robust = obj$robust,
                                     n_donors = obj$n_donors,
                                     min_category_n = obj$min_category_n)
        } else {
          out$diag[[length(out$diag) + 1L]] <- data.table::data.table(
            model_key = key, model_class = class_label, threshold = threshold,
            analysis_celltype = ct, feature = feat, pathology = marker,
            model_status = obj$status, model_reason = obj$reason,
            n_donors = obj$n_donors, n_pathology_levels = obj$n_levels,
            min_category_n = obj$min_category_n,
            category_counts = obj$category_counts,
            design_parameters = NA_integer_, max_leverage = NA_real_,
            mean_leverage = NA_real_, leverage_cut_2p_over_n = NA_real_,
            n_leverage_above_2p_over_n = NA_integer_, max_cooks_distance = NA_real_,
            cooks_cut_4_over_n = NA_real_, n_cooks_above_4_over_n = NA_integer_,
            max_abs_DFBETAS = NA_real_, DFBETAS_cut_2_over_sqrt_n = NA_real_,
            n_DFBETAS_above_cut = NA_integer_)
          for (tp in VCOV_TYPES) out$robust[[length(out$robust) + 1L]] <-
            data.table::data.table(model_key = key, vcov_type = tp,
              F_robust = NA_real_, P_robust = NA_real_, df_num = NA_integer_,
              df_den = NA_integer_, inference_status = obj$reason,
              covariance_warning = NA_character_, covariance_error = NA_character_,
              model_class = class_label, threshold = threshold,
              analysis_celltype = ct, feature = feat, pathology = marker,
              n_donors = obj$n_donors, n_pathology_levels = obj$n_levels,
              min_category_n = obj$min_category_n,
              category_counts = obj$category_counts,
              covariates = NA_character_, reliability_flag = "MODEL_NOT_FITTED")
        }
        if (idx %% 100L == 0L) log_msg(class_label, " ", threshold, " models: ", idx, "/", total)
      }
    }
  }
  out
}

# Family-level checkpoints allow a rerun to resume completed blocks without
# repeating the model fits. Cache reuse is conditional on exact input MD5 match.
cache_inputs <- c(GENE_PANEL_FILE, DELTA20_FILE, DELTA50_FILE,
                  MODULE20_FILE, MODULE50_FILE, PREV_GENE20_FILE,
                  PREV_GENE50_FILE, PREV_MOD20_FILE, PREV_MOD50_FILE,
                  METHOD_AUDIT_FILE)
cache_signature <- unname(tools::md5sum(cache_inputs))
run_family_cached <- function(cache_name, ...) {
  cache_path <- file.path(OUT_DIR, cache_name)
  if (file.exists(cache_path)) {
    cached <- tryCatch(readRDS(cache_path), error = function(e) NULL)
    if (is.list(cached) && identical(cached$signature, cache_signature) &&
        is.list(cached$result) && all(c("robust", "diag", "influence", "warnings",
                                       "means", "pairs", "objects") %in% names(cached$result))) {
      log_msg("Reusing validated checkpoint: ", cache_name)
      return(cached$result)
    }
    log_msg("Checkpoint missing/invalid or input MD5 changed; recomputing: ", cache_name)
  }
  result <- run_family(...)
  saveRDS(list(signature = cache_signature, result = result), cache_path,
          compress = "xz")
  log_msg("Checkpoint saved: ", cache_name)
  result
}

log_msg("Running robust gene-level categorical models for MIN20.")
g20 <- run_family_cached("CHECKPOINT_GENE_MIN20_v1_0.rds", d20, "GENE", "MIN20", "delta_LEC_minus_HIP", GENES, "gene_symbol")
log_msg("Running robust gene-level categorical models for MIN50.")
g50 <- run_family_cached("CHECKPOINT_GENE_MIN50_v1_0.rds", d50, "GENE", "MIN50", "delta_LEC_minus_HIP", GENES, "gene_symbol")
log_msg("Running robust module-level categorical models for MIN20.")
m20 <- run_family_cached("CHECKPOINT_MODULE_MIN20_v1_0.rds", s20, "MODULE", "MIN20", "module_score", MODULES, "module")
log_msg("Running robust module-level categorical models for MIN50.")
m50 <- run_family_cached("CHECKPOINT_MODULE_MIN50_v1_0.rds", s50, "MODULE", "MIN50", "module_score", MODULES, "module")

bind_or_empty <- function(xs) if (length(xs)) data.table::rbindlist(xs, fill = TRUE) else data.table::data.table()
GROB <- bind_or_empty(c(g20$robust, g50$robust))
MROB <- bind_or_empty(c(m20$robust, m50$robust))
GDIAG <- bind_or_empty(c(g20$diag, g50$diag))
MDIAG <- bind_or_empty(c(m20$diag, m50$diag))

# ---------------- DIAGNOSTIC MODEL_KEY REPAIR v1.0.5.1 ----------------
# Older validated checkpoints may contain successful diagnostic rows
# without model_key because the upstream code used summary[, -1L].
# Reconstruct the exact frozen key from explicit metadata fields.

restore_diagnostic_model_key <- function(x, label = "diagnostic table") {
  if (is.null(x) || !nrow(x)) return(x)

  required <- c("model_class", "threshold", "analysis_celltype",
                "feature", "pathology")
  missing <- setdiff(required, names(x))
  if (length(missing)) {
    stop(label, " cannot reconstruct model_key; missing columns: ",
         paste(missing, collapse = ", "), call. = FALSE)
  }

  fields <- lapply(required, function(nm) as.character(x[[nm]]))
  bad <- Reduce(`|`, lapply(fields, function(z) is.na(z) | !nzchar(z)))
  if (any(bad)) {
    stop(label, ": key metadata contains missing/empty values; rows: ",
         paste(utils::head(which(bad), 10L), collapse = ", "),
         call. = FALSE)
  }

  expected <- paste(fields[[1L]], fields[[2L]], fields[[3L]],
                    fields[[4L]], fields[[5L]], sep = "|")

  if (!"model_key" %in% names(x)) {
    data.table::set(x, j = "model_key", value = expected)
  } else {
    observed <- as.character(x$model_key)
    missing_key <- is.na(observed) | !nzchar(observed)
    if (any(missing_key)) {
      data.table::set(x, i = which(missing_key), j = "model_key",
                      value = expected[missing_key])
    }
    observed <- as.character(x$model_key)
    mismatch <- !is.na(observed) & nzchar(observed) & observed != expected
    if (any(mismatch)) {
      stop(label, ": existing model_key conflicts with explicit metadata; rows: ",
           paste(utils::head(which(mismatch), 10L), collapse = ", "),
           call. = FALSE)
    }
  }

  if (anyNA(x$model_key) || any(!nzchar(x$model_key))) {
    stop(label, ": model_key restoration failed.", call. = FALSE)
  }
  x
}

GDIAG <- restore_diagnostic_model_key(GDIAG, "GDIAG")
MDIAG <- restore_diagnostic_model_key(MDIAG, "MDIAG")

log_msg("v1.0.5.2 GDIAG/MDIAG model_key restoration and validation passed.")
# ---------------- END DIAGNOSTIC MODEL_KEY REPAIR ----------------

GINF <- bind_or_empty(c(g20$influence, g50$influence))
MINF <- bind_or_empty(c(m20$influence, m50$influence))
GWARN <- bind_or_empty(c(g20$warnings, g50$warnings))
MWARN <- bind_or_empty(c(m20$warnings, m50$warnings))
GMEAN <- bind_or_empty(c(g20$means, g50$means))
MMEAN <- bind_or_empty(c(m20$means, m50$means))
GPAIR <- bind_or_empty(c(g20$pairs, g50$pairs))
MPAIR <- bind_or_empty(c(m20$pairs, m50$pairs))

# ---------------- DECOMPOSITION METADATA REPAIR v1.0.5.1 ----------------
# The cached v1.0 family objects contain model_key but their means/pairs
# tables do not contain analysis_celltype and feature. Restore these fields
# from the fixed model_key structure:
# CLASS | THRESHOLD | CELLTYPE | FEATURE | PATHOLOGY.
# This is metadata reconstruction only; estimates and P values are unchanged.

restore_decomposition_metadata <- function(x, label = "decomposition table") {
  if (is.null(x) || !nrow(x)) return(x)

  if (!"model_key" %in% names(x)) {
    stop(label, ": model_key is missing; cannot restore metadata.", call. = FALSE)
  }

  key_chr <- as.character(x$model_key)
  key_parts <- strsplit(key_chr, split = "|", fixed = TRUE)
  malformed <- lengths(key_parts) < 5L
  if (any(malformed)) {
    bad_examples <- paste(utils::head(key_chr[malformed], 5L), collapse = " ; ")
    stop(label, ": malformed model_key value(s): ", bad_examples, call. = FALSE)
  }

  recovered_celltype <- vapply(key_parts, function(z) z[[3L]], character(1))
  recovered_feature  <- vapply(key_parts, function(z) z[[4L]], character(1))

  if (anyNA(recovered_celltype) || any(!nzchar(recovered_celltype)) ||
      anyNA(recovered_feature) || any(!nzchar(recovered_feature))) {
    stop(label, ": model_key yielded empty celltype/feature metadata.", call. = FALSE)
  }

  restore_one <- function(tab, column, recovered) {
    if (!column %in% names(tab)) {
      data.table::set(tab, j = column, value = recovered)
    } else {
      old <- as.character(tab[[column]])
      missing <- is.na(old) | !nzchar(old)
      if (any(missing)) {
        data.table::set(tab, i = which(missing), j = column,
                        value = recovered[missing])
      }
      old2 <- as.character(tab[[column]])
      mismatch <- !is.na(old2) & nzchar(old2) & old2 != recovered
      if (any(mismatch)) {
        stop(label, ": existing ", column,
             " values conflict with model_key; refusing silent overwrite.",
             call. = FALSE)
      }
    }
    tab
  }

  x <- restore_one(x, "analysis_celltype", recovered_celltype)
  x <- restore_one(x, "feature", recovered_feature)

  if (anyNA(x$analysis_celltype) || any(!nzchar(x$analysis_celltype)) ||
      anyNA(x$feature) || any(!nzchar(x$feature))) {
    stop(label, ": metadata validation failed after restoration.", call. = FALSE)
  }
  x
}

GMEAN <- restore_decomposition_metadata(GMEAN, "GMEAN")
MMEAN <- restore_decomposition_metadata(MMEAN, "MMEAN")
GPAIR <- restore_decomposition_metadata(GPAIR, "GPAIR")
MPAIR <- restore_decomposition_metadata(MPAIR, "MPAIR")

required_decomp_cols <- c("analysis_celltype", "feature", "model_key")
for (nm in c("GMEAN", "MMEAN", "GPAIR", "MPAIR")) {
  obj <- get(nm, inherits = FALSE)
  if (nrow(obj)) {
    missing_cols <- setdiff(required_decomp_cols, names(obj))
    if (length(missing_cols)) {
      stop(nm, " still lacks required metadata columns: ",
           paste(missing_cols, collapse = ", "), call. = FALSE)
    }
  }
}

log_msg("v1.0.5.2 decomposition metadata restoration and validation passed.")

# ---------------- MEAN PATHOLOGY METADATA REPAIR v1.0.5.1 ----------------
# GMEAN/MMEAN model_key format: CLASS|THRESHOLD|CELLTYPE|FEATURE|PATHOLOGY.
# Figure S4O merges MMEAN and MROB using pathology; recover this metadata
# from the fifth model_key field. No statistical estimates are changed.

restore_mean_pathology <- function(x, label = "adjusted-mean table") {
  if (is.null(x) || !nrow(x)) return(x)
  if (!"model_key" %in% names(x)) {
    stop(label, ": model_key is missing; cannot restore pathology.",
         call. = FALSE)
  }

  keys <- strsplit(as.character(x$model_key), split = "|", fixed = TRUE)
  malformed <- lengths(keys) != 5L
  if (any(malformed)) {
    stop(label, ": malformed model_key at rows: ",
         paste(utils::head(which(malformed), 10L), collapse = ", "),
         call. = FALSE)
  }

  recovered <- vapply(keys, function(z) z[[5L]], character(1))
  if (anyNA(recovered) || any(!nzchar(recovered))) {
    stop(label, ": recovered pathology contains missing/empty values.",
         call. = FALSE)
  }

  if (!"pathology" %in% names(x)) {
    data.table::set(x, j = "pathology", value = recovered)
  } else {
    observed <- as.character(x$pathology)
    missing <- is.na(observed) | !nzchar(observed)
    if (any(missing)) {
      data.table::set(x, i = which(missing), j = "pathology",
                      value = recovered[missing])
    }
    observed <- as.character(x$pathology)
    mismatch <- !is.na(observed) & nzchar(observed) & observed != recovered
    if (any(mismatch)) {
      stop(label, ": pathology conflicts with model_key at rows: ",
           paste(utils::head(which(mismatch), 10L), collapse = ", "),
           call. = FALSE)
    }
  }

  if (anyNA(x$pathology) || any(!nzchar(as.character(x$pathology)))) {
    stop(label, ": pathology restoration validation failed.",
         call. = FALSE)
  }
  x
}

GMEAN <- restore_mean_pathology(GMEAN, "GMEAN")
MMEAN <- restore_mean_pathology(MMEAN, "MMEAN")
if (nrow(GMEAN)) stopifnot("pathology" %in% names(GMEAN))
if (nrow(MMEAN)) stopifnot("pathology" %in% names(MMEAN))
log_msg("v1.0.5.2 GMEAN/MMEAN pathology restoration and validation passed.")
# ---------------- END MEAN PATHOLOGY METADATA REPAIR ----------------

# ---------------- END DECOMPOSITION METADATA REPAIR ----------------


# Explicit grouping-key extraction avoids data.table NSE lookup failures
# observed in some Windows R sessions when unique() evaluates .(column_names).
unique_key_pairs <- function(dt, idx, col1, col2) {
  if (!length(idx)) return(data.table::data.table())
  a <- as.character(dt[[col1]][idx])
  b <- as.character(dt[[col2]][idx])
  z <- base::unique(data.frame(a = a, b = b, stringsAsFactors = FALSE))
  data.table::setnames(data.table::as.data.table(z), c("a", "b"), c(col1, col2))
}

unique_key_pairs_all <- function(dt, col1, col2) {
  if (!nrow(dt)) return(data.table::data.table())
  unique_key_pairs(dt, seq_len(nrow(dt)), col1, col2)
}

# -------------------------- FIXED-FAMILY FDR ---------------------------------
add_omnibus_fdr <- function(x, class_label) {
  if (!nrow(x)) return(x)
  x[, `:=`(FDR_global_planned_family = NA_real_,
           FDR_global_min_category_n_ge2 = NA_real_,
           FDR_global_min_category_n_ge3 = NA_real_,
           FDR_by_pathology_planned_family = NA_real_,
           FDR_within_celltype_pathology_planned_family = NA_real_)]
  planned <- if (class_label == "GENE") PLANNED_GENE_TESTS else PLANNED_MODULE_TESTS
  per_path <- if (class_label == "GENE") 59L * 6L else 6L * 6L
  per_ct_path <- if (class_label == "GENE") 59L else 6L
  groups <- unique_key_pairs_all(x, "threshold", "vcov_type")
  for (i in seq_len(nrow(groups))) {
    th <- groups$threshold[i]; tp <- groups$vcov_type[i]
    ii <- which(x$threshold == th & x$vcov_type == tp)
    x$FDR_global_planned_family[ii] <- stats::p.adjust(x$P_robust[ii], "BH", n = planned)
    eligible2 <- ii[is.finite(x$P_robust[ii]) & x$min_category_n[ii] >= 2L]
    eligible3 <- ii[is.finite(x$P_robust[ii]) & x$min_category_n[ii] >= 3L]
    x$FDR_global_min_category_n_ge2[eligible2] <- stats::p.adjust(x$P_robust[eligible2], "BH", n = planned)
    x$FDR_global_min_category_n_ge3[eligible3] <- stats::p.adjust(x$P_robust[eligible3], "BH", n = planned)
    for (pa in names(PATHOLOGY_RAW_FIELDS)) {
      jj <- ii[x$pathology[ii] == pa]
      x$FDR_by_pathology_planned_family[jj] <- stats::p.adjust(
        x$P_robust[jj], "BH", n = per_path)
    }
    ckeys <- unique_key_pairs(x, ii, "analysis_celltype", "pathology")
    for (j in seq_len(nrow(ckeys))) {
      jj <- ii[x$analysis_celltype[ii] == ckeys$analysis_celltype[j] &
                 x$pathology[ii] == ckeys$pathology[j]]
      x$FDR_within_celltype_pathology_planned_family[jj] <- stats::p.adjust(
        x$P_robust[jj], "BH", n = per_ct_path)
    }
  }
  x
}
log_msg("Applying fixed planned-family BH correction to gene omnibus results.")
GROB <- add_omnibus_fdr(GROB, "GENE")
log_msg("Applying fixed planned-family BH correction to module omnibus results.")
MROB <- add_omnibus_fdr(MROB, "MODULE")

# Pairwise fixed-family BH adjustment; contrasts that cannot be estimated remain NA.
add_pair_fdr <- function(x, class_label) {
  if (!nrow(x)) return(x)
  x[, `:=`(FDR_pairwise_global_planned_family = NA_real_,
           FDR_pairwise_global_min_category_n_ge3 = NA_real_,
           FDR_pairwise_by_pathology_planned_family = NA_real_,
           FDR_pairwise_within_celltype_pathology_planned_family = NA_real_)]
  planned <- if (class_label == "GENE") PLANNED_GENE_PAIRS else PLANNED_MODULE_PAIRS
  feature_n <- if (class_label == "GENE") 59L else 6L
  ct_n <- 6L
  gr <- unique_key_pairs_all(x, "threshold", "vcov_type")
  for (i in seq_len(nrow(gr))) {
    th <- gr$threshold[i]; tp <- gr$vcov_type[i]
    ii <- which(x$threshold == th & x$vcov_type == tp)
    x$FDR_pairwise_global_planned_family[ii] <- stats::p.adjust(
      x$P_pairwise[ii], "BH", n = planned)
    eligible3 <- ii[is.finite(x$P_pairwise[ii]) & x$min_category_n[ii] >= 3L]
    x$FDR_pairwise_global_min_category_n_ge3[eligible3] <- stats::p.adjust(
      x$P_pairwise[eligible3], "BH", n = planned)
    for (pa in names(PATHOLOGY_RAW_FIELDS)) {
      jj <- ii[x$pathology[ii] == pa]
      n_pair <- PAIR_COUNTS[[pa]]
      x$FDR_pairwise_by_pathology_planned_family[jj] <- stats::p.adjust(
        x$P_pairwise[jj], "BH", n = ct_n * feature_n * n_pair)
    }
    ckeys <- unique_key_pairs(x, ii, "analysis_celltype", "pathology")
    for (j in seq_len(nrow(ckeys))) {
      jj <- ii[x$analysis_celltype[ii] == ckeys$analysis_celltype[j] &
                 x$pathology[ii] == ckeys$pathology[j]]
      x$FDR_pairwise_within_celltype_pathology_planned_family[jj] <- stats::p.adjust(
        x$P_pairwise[jj], "BH", n = feature_n * PAIR_COUNTS[[ckeys$pathology[j]]])
    }
  }
  x
}
log_msg("Applying fixed planned-family BH correction to gene pairwise contrasts.")
GPAIR <- add_pair_fdr(GPAIR, "GENE")
log_msg("Applying fixed planned-family BH correction to module pairwise contrasts.")
MPAIR <- add_pair_fdr(MPAIR, "MODULE")

# Add prior v1.0.1 HC3 q-values for direct audit comparison.
if (nrow(GROB)) {
  oldg <- data.table::rbindlist(list(prev_g20, prev_g50), fill = TRUE)
  if (all(c("threshold", "pathology", "analysis_celltype", "gene_symbol",
            "FDR_global_all_tests") %in% names(oldg))) {
    oldg[, feature := as.character(gene_symbol)]
    oldg[, previous_v1_0_1_HC3_global_FDR := FDR_global_all_tests]
    if ("P_HC3_joint" %in% names(oldg)) oldg[, previous_v1_0_1_HC3_P := P_HC3_joint]
    else oldg[, previous_v1_0_1_HC3_P := NA_real_]
    if ("status" %in% names(oldg)) oldg[, previous_v1_0_1_status := status]
    else oldg[, previous_v1_0_1_status := NA_character_]
    oldg_cols <- c("threshold", "pathology", "analysis_celltype", "feature",
                   "previous_v1_0_1_HC3_global_FDR", "previous_v1_0_1_HC3_P",
                   "previous_v1_0_1_status")
    oldg <- data.table::as.data.table(base::unique(as.data.frame(
      oldg[, oldg_cols, with = FALSE])))
    GROB <- merge(GROB, oldg,
      by = c("threshold", "pathology", "analysis_celltype", "feature"),
      all.x = TRUE, sort = FALSE)
  }
}
if (nrow(MROB)) {
  oldm <- data.table::rbindlist(list(prev_m20, prev_m50), fill = TRUE)
  if (all(c("threshold", "pathology", "analysis_celltype", "module",
            "FDR_global_all_modules") %in% names(oldm))) {
    oldm[, feature := as.character(module)]
    oldm[, previous_v1_0_1_HC3_global_FDR := FDR_global_all_modules]
    if ("P_HC3_joint" %in% names(oldm)) oldm[, previous_v1_0_1_HC3_P := P_HC3_joint]
    else oldm[, previous_v1_0_1_HC3_P := NA_real_]
    if ("status" %in% names(oldm)) oldm[, previous_v1_0_1_status := status]
    else oldm[, previous_v1_0_1_status := NA_character_]
    oldm_cols <- c("threshold", "pathology", "analysis_celltype", "feature",
                   "previous_v1_0_1_HC3_global_FDR", "previous_v1_0_1_HC3_P",
                   "previous_v1_0_1_status")
    oldm <- data.table::as.data.table(base::unique(as.data.frame(
      oldm[, oldm_cols, with = FALSE])))
    MROB <- merge(MROB, oldm,
      by = c("threshold", "pathology", "analysis_celltype", "feature"),
      all.x = TRUE, sort = FALSE)
  }
}

# ---------------------------- TARGETED LOO -----------------------------------
# Refit after removing flagged donor(s) only for models that were prioritized by
# prior full-family HC3 q<0.10 or current HC3/HC4/HC5 planned-family q<0.10.
loo_rows <- list(); kl <- 0L
run_targeted_loo <- function(family_obj_list, robust_dt, class_label, th_label) {
  out <- list(); kk <- 0L
  if (!nrow(robust_dt)) return(out)
  r <- robust_dt[threshold == th_label & vcov_type %in% c("HC3", "HC4", "HC5")]
  selected <- unique(r[is.finite(FDR_global_planned_family) &
                         FDR_global_planned_family < 0.10, model_key])
  if ("previous_v1_0_1_HC3_global_FDR" %in% names(r)) {
    selected <- union(selected, unique(r[is.finite(previous_v1_0_1_HC3_global_FDR) &
      previous_v1_0_1_HC3_global_FDR < 0.10, model_key]))
  }
  if (!length(selected)) return(out)
  for (key in selected) {
    obj <- family_obj_list$objects[[key]]
    if (is.null(obj)) next
    # Recover the original subset and determine all influential donors from the
    # original full model diagnostics; if no donor crosses a rule, do not LOO.
    base_obj <- fit_model(obj$dat, obj$outcome_col, obj$marker, key)
    if (base_obj$status != "SUCCESS") next
    flagged <- base_obj$diagnostics$observations[any_influence_flag == TRUE]
    if (!nrow(flagged)) next
    for (don in flagged$donor_label) {
      loo <- fit_model(obj$dat, obj$outcome_col, obj$marker,
                       paste0(key, "|LOO|", don), omit_donor = don)
      if (loo$status != "SUCCESS") {
        kk <- kk + 1L
        out[[kk]] <- data.table::data.table(model_key = key, model_class = class_label,
          threshold = th_label, donor_removed = don, status = loo$status,
          reason = loo$reason, n_after = loo$n_donors,
          HC3_P_after = NA_real_, HC4_P_after = NA_real_)
      } else {
        p3 <- loo$robust$HC3$P_robust[1L]; p4 <- loo$robust$HC4$P_robust[1L]
        kk <- kk + 1L
        out[[kk]] <- data.table::data.table(model_key = key, model_class = class_label,
          threshold = th_label, donor_removed = don, status = "SUCCESS",
          reason = "Leave-one-flagged-donor-out refit.", n_after = loo$n_donors,
          HC3_P_after = p3, HC4_P_after = p4,
          min_category_n_after = loo$min_category_n,
          category_counts_after = loo$category_counts)
      }
    }
  }
  out
}
# Build the exact expected LOO model x donor set from the current prioritized
# robust-inference results and the already-computed influence tables. This allows
# cache reuse only when every expected flagged donor is present exactly once and
# no unplanned donor/model row is present.
empty_loo_pairs <- function() {
  data.table::data.table(
    model_key = character(), donor_removed = character(),
    model_class = character(), threshold = character()
  )
}

expected_loo_pairs <- function(robust_dt, influence_dt, class_label, th_label) {
  if (is.null(robust_dt) || !nrow(robust_dt) ||
      is.null(influence_dt) || !nrow(influence_dt)) {
    return(empty_loo_pairs())
  }

  r <- robust_dt[
    threshold == th_label & vcov_type %in% c("HC3", "HC4", "HC5")
  ]

  selected <- unique(r[
    is.finite(FDR_global_planned_family) &
      FDR_global_planned_family < 0.10,
    model_key
  ])

  if ("previous_v1_0_1_HC3_global_FDR" %in% names(r)) {
    selected <- union(
      selected,
      unique(r[
        is.finite(previous_v1_0_1_HC3_global_FDR) &
          previous_v1_0_1_HC3_global_FDR < 0.10,
        model_key
      ])
    )
  }

  if (!length(selected)) return(empty_loo_pairs())

  required_inf <- c("model_key", "donor_label")
  missing_inf <- setdiff(required_inf, names(influence_dt))
  if (length(missing_inf)) {
    stop("Influence table for ", class_label, " ", th_label,
         " lacks required columns: ", paste(missing_inf, collapse = ", "),
         call. = FALSE)
  }

  z <- unique(influence_dt[
    model_key %in% selected,
    .(model_key = as.character(model_key),
      donor_removed = as.character(donor_label))
  ])

  if (!nrow(z)) return(empty_loo_pairs())

  z[, `:=`(model_class = class_label, threshold = th_label)]
  data.table::setcolorder(
    z, c("model_key", "donor_removed", "model_class", "threshold")
  )
  z
}

expected_loo <- data.table::rbindlist(list(
  expected_loo_pairs(GROB, GINF, "GENE", "MIN20"),
  expected_loo_pairs(GROB, GINF, "GENE", "MIN50"),
  expected_loo_pairs(MROB, MINF, "MODULE", "MIN20"),
  expected_loo_pairs(MROB, MINF, "MODULE", "MIN50")
), use.names = TRUE, fill = TRUE)

validate_loo_cache <- function(x, expected) {
  required <- c("model_key", "donor_removed", "model_class",
                "threshold", "status", "HC3_P_after", "HC4_P_after")
  if (is.null(x) || !is.data.frame(x) && !data.table::is.data.table(x)) {
    return(list(valid = FALSE, reason = "LOO cache is not a data frame/table."))
  }
  missing <- setdiff(required, names(x))
  if (length(missing)) {
    return(list(valid = FALSE,
                reason = paste("LOO cache lacks columns:", paste(missing, collapse = ", "))))
  }
  if (anyNA(x$model_key) || anyNA(x$donor_removed) ||
      any(!nzchar(as.character(x$model_key))) ||
      any(!nzchar(as.character(x$donor_removed)))) {
    return(list(valid = FALSE, reason = "LOO cache contains missing model/donor keys."))
  }
  if (anyDuplicated(x[, .(model_key, donor_removed)])) {
    return(list(valid = FALSE, reason = "LOO cache contains duplicated model/donor rows."))
  }
  if (anyNA(x$status) || any(!x$status %in% c("SUCCESS", "SKIPPED"))) {
    return(list(valid = FALSE, reason = "LOO cache contains invalid status values."))
  }

  cols <- c("model_key", "donor_removed", "model_class", "threshold")
  actual_key <- data.table::copy(data.table::as.data.table(x)[, ..cols])
  expected_key <- data.table::copy(data.table::as.data.table(expected)[, ..cols])

  for (nm in cols) {
    actual_key[, (nm) := as.character(get(nm))]
    expected_key[, (nm) := as.character(get(nm))]
  }

  data.table::setorderv(actual_key, cols)
  data.table::setorderv(expected_key, cols)

  same <- nrow(actual_key) == nrow(expected_key) &&
    identical(as.data.frame(actual_key), as.data.frame(expected_key))

  if (!same) {
    missing_pairs <- data.table::fsetdiff(expected_key, actual_key)
    extra_pairs <- data.table::fsetdiff(actual_key, expected_key)
    return(list(
      valid = FALSE,
      reason = paste0(
        "LOO cache model/donor set mismatch; missing_pairs=", nrow(missing_pairs),
        "; extra_pairs=", nrow(extra_pairs), "."
      )
    ))
  }

  list(valid = TRUE, reason = "Exact expected model/donor set validated.")
}

loo_file <- file.path(OUT_DIR, "14_TARGETED_LEAVE_ONE_FLAGGED_DONOR_OUT.csv")
loo_cache_action <- "RECOMPUTED"
LOO <- NULL

if (file.exists(loo_file)) {
  cached_loo <- tryCatch(fread_u(loo_file), error = function(e) NULL)
  cache_check <- validate_loo_cache(cached_loo, expected_loo)

  if (isTRUE(cache_check$valid)) {
    LOO <- data.table::as.data.table(cached_loo)
    loo_cache_action <- "REUSED_AFTER_EXACT_PAIR_VALIDATION"
    log_msg("Reusing validated targeted LOO results: rows=", nrow(LOO))
  } else {
    log_msg("Existing LOO cache rejected: ", cache_check$reason)
    stale_file <- paste0(loo_file, ".stale_v1_0_5_2")
    if (!file.exists(stale_file)) {
      file.copy(loo_file, stale_file, overwrite = FALSE)
    }
  }
}

if (is.null(LOO)) {
  log_msg("Starting targeted leave-one-flagged-donor-out checks for prioritized models.")
  loo_rows <- c(
    run_targeted_loo(g20, GROB, "GENE", "MIN20"),
    run_targeted_loo(g50, GROB, "GENE", "MIN50"),
    run_targeted_loo(m20, MROB, "MODULE", "MIN20"),
    run_targeted_loo(m50, MROB, "MODULE", "MIN50")
  )
  LOO <- bind_or_empty(loo_rows)
  if (!nrow(LOO) && !ncol(LOO)) {
    LOO <- data.table::data.table(
      model_key = character(), model_class = character(),
      threshold = character(), donor_removed = character(),
      status = character(), reason = character(), n_after = integer(),
      HC3_P_after = numeric(), HC4_P_after = numeric(),
      min_category_n_after = integer(), category_counts_after = character()
    )
  }

  recompute_check <- validate_loo_cache(LOO, expected_loo)
  if (!isTRUE(recompute_check$valid)) {
    stop_log("Recomputed LOO results failed expected model/donor validation: ",
             recompute_check$reason)
  }
}

loo_audit <- data.table::data.table(
  analysis_version = "v1.0.5.2",
  cache_action = loo_cache_action,
  expected_model_donor_pairs = nrow(expected_loo),
  observed_model_donor_pairs = nrow(LOO),
  exact_pair_validation = TRUE,
  validation_note = "Exact model_key x flagged-donor set matched current robust results and influence tables."
)
write_csv(loo_audit, "21_TARGETED_LOO_CACHE_VALIDATION.csv")

# ------------------------------- WRITE TABLES -------------------------------
write_csv(GROB, "02_GENE_ROBUST_OMNIBUS_HC0_HC5.csv")
write_csv(MROB, "03_MODULE_ROBUST_OMNIBUS_HC0_HC5.csv")
write_csv(GDIAG, "04_GENE_MODEL_LEVERAGE_DIAGNOSTICS.csv")
write_csv(MDIAG, "05_MODULE_MODEL_LEVERAGE_DIAGNOSTICS.csv")
write_csv(GINF, "06_GENE_FLAGGED_INFLUENTIAL_DONORS.csv")
write_csv(MINF, "07_MODULE_FLAGGED_INFLUENTIAL_DONORS.csv")
write_csv(GWARN, "08_GENE_ROBUST_COVARIANCE_WARNINGS.csv")
write_csv(MWARN, "09_MODULE_ROBUST_COVARIANCE_WARNINGS.csv")
write_csv(GMEAN, "10_GENE_ADJUSTED_PATHOLOGY_CATEGORY_MEANS.csv")
write_csv(GPAIR, "11_GENE_PATHOLOGY_PAIRWISE_CONTRASTS.csv")
write_csv(MMEAN, "12_MODULE_ADJUSTED_PATHOLOGY_CATEGORY_MEANS.csv")
write_csv(MPAIR, "13_MODULE_PATHOLOGY_PAIRWISE_CONTRASTS.csv")
write_csv(LOO, "14_TARGETED_LEAVE_ONE_FLAGGED_DONOR_OUT.csv")

# Explicitly audit the 177 MIN50 gene and 18 MIN50 module HC3 failures reported
# by Stage 4.2.4.5, showing whether alternative sandwich estimators recover them.
if (nrow(GROB) && "previous_v1_0_1_status" %in% names(GROB)) {
  recg <- GROB[threshold == "MIN50" & previous_v1_0_1_status == "SKIPPED"]
  if (nrow(recg)) {
    recg_w <- data.table::dcast(recg,
      model_key + analysis_celltype + feature + pathology + min_category_n + category_counts ~
        vcov_type, value.var = "inference_status")
    write_csv(recg_w, "19_MIN50_PREVIOUS_GENE_FAILURE_RECOVERY_BY_VCOV.csv")
  }
}
if (nrow(MROB) && "previous_v1_0_1_status" %in% names(MROB)) {
  recm <- MROB[threshold == "MIN50" & previous_v1_0_1_status == "SKIPPED"]
  if (nrow(recm)) {
    recm_w <- data.table::dcast(recm,
      model_key + analysis_celltype + feature + pathology + min_category_n + category_counts ~
        vcov_type, value.var = "inference_status")
    write_csv(recm_w, "20_MIN50_PREVIOUS_MODULE_FAILURE_RECOVERY_BY_VCOV.csv")
  }
}

# ------------------------------- SUMMARIES -----------------------------------
summary_robust <- function(x, class_label) {
  if (!nrow(x)) return(data.table::data.table())
  x[, .(
    n_models_planned = if (class_label == "GENE") PLANNED_GENE_TESTS else PLANNED_MODULE_TESTS,
    n_models = .N,
    n_success = sum(inference_status == "SUCCESS" & is.finite(P_robust), na.rm = TRUE),
    n_failed = sum(!(inference_status == "SUCCESS" & is.finite(P_robust)), na.rm = TRUE),
    n_global_FDR_lt_005 = sum(FDR_global_planned_family < 0.05, na.rm = TRUE),
    min_global_FDR = if (any(is.finite(FDR_global_planned_family)))
      min(FDR_global_planned_family, na.rm = TRUE) else NA_real_,
    n_singleton_category_models = sum(reliability_flag == "SINGLETON_CATEGORY_PRESENT", na.rm = TRUE),
    n_covariance_warnings = sum(!is.na(covariance_warning) & nzchar(covariance_warning))
  ), by = .(model_class, threshold, vcov_type)]
}
ROBUST_SUM <- data.table::rbindlist(list(summary_robust(GROB, "GENE"),
                                         summary_robust(MROB, "MODULE")), fill = TRUE)
write_csv(ROBUST_SUM, "15_ROBUST_INFERENCE_SUMMARY.csv")

# HC3 vs HC4/HC5 concordance summary at model level.
if (nrow(GROB)) {
  wide <- data.table::dcast(GROB, model_key + threshold + analysis_celltype + feature + pathology ~
                              vcov_type, value.var = "FDR_global_planned_family")
  for (tp in c("HC2", "HC4", "HC5")) if (tp %in% names(wide)) {
    wide[, paste0("HC3_HC", substring(tp, 3), "_same_q05") :=
           (HC3 < 0.05) == (get(tp) < 0.05)]
  }
  write_csv(wide, "16_GENE_HC3_VS_LEVERAGE_AWARE_FDR_CONCORDANCE.csv")
}

# ------------------------------- FIGURES -------------------------------------
plot_save <- function(p, stem, width = 12, height = 8) {
  if (is.null(p)) return(invisible(NULL))
  ggplot2::ggsave(file.path(OUT_DIR, paste0(stem, ".png")), p,
                  width = width, height = height, dpi = 300, bg = "white")
  ggplot2::ggsave(file.path(OUT_DIR, paste0(stem, ".tiff")), p,
                  width = width, height = height, dpi = 600,
                  compression = "lzw", bg = "white")
  ggplot2::ggsave(file.path(OUT_DIR, paste0(stem, ".pdf")), p,
                  width = width, height = height, device = "pdf",
                  bg = "white")
}

# Figure 4H: leverage/influence landscape, one point per gene model.
if (nrow(GDIAG) && nrow(GROB)) {
  hdat <- merge(GDIAG[model_class == "GENE"],
                GROB[vcov_type == "HC3", .(model_key, FDR_global_planned_family)],
                by = "model_key", all.x = TRUE)
  hdat[, neglog10_q := -log10(pmax(FDR_global_planned_family, 1e-16))]
  # Plot only finite coordinates; inferential tables remain unchanged.
  hdat <- hdat[is.finite(max_leverage) & is.finite(neglog10_q)]
  p4h <- ggplot2::ggplot(hdat, ggplot2::aes(x = max_leverage,
      y = neglog10_q, colour = analysis_celltype)) +
    ggplot2::geom_point(alpha = 0.62, size = 1.8) +
    ggplot2::geom_hline(yintercept = -log10(0.05), linetype = 2,
                        colour = "grey35") +
    ggplot2::labs(title = "Donor-level leverage and categorical pathology inference",
      subtitle = "Gene-level models; HC3 planned-family BH-FDR; points with high leverage require caution",
      x = "Maximum hat value", y = expression(-log[10](q)), colour = "Cell type") +
    ggplot2::theme_classic(base_size = 11) +
    ggplot2::theme(legend.position = "bottom", plot.title = ggplot2::element_text(face = "bold"))
  plot_save(p4h, "Figure4H_Leverage_and_Robust_Inference_Landscape", 12, 8)
}

# Figure S4M: HC3 vs HC4 q-value comparison.
if (nrow(GROB)) {
  qwide <- data.table::dcast(GROB[vcov_type %in% c("HC3", "HC4")],
    model_key + threshold + analysis_celltype + feature + pathology ~ vcov_type,
    value.var = "FDR_global_planned_family")
  if (all(c("HC3", "HC4") %in% names(qwide))) {
    qwide[, HC3_plot := -log10(pmax(HC3, 1e-16))]
    qwide[, HC4_plot := -log10(pmax(HC4, 1e-16))]
    # Plot only models with both estimators available.
    qwide <- qwide[is.finite(HC3_plot) & is.finite(HC4_plot)]
    p4m <- ggplot2::ggplot(qwide, ggplot2::aes(x = HC3_plot, y = HC4_plot,
       colour = threshold)) + ggplot2::geom_point(alpha = 0.55, size = 1.7) +
       ggplot2::geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "grey35") +
       ggplot2::geom_hline(yintercept = -log10(0.05), linetype = 3) +
       ggplot2::geom_vline(xintercept = -log10(0.05), linetype = 3) +
       ggplot2::labs(title = "HC3 versus leverage-aware HC4 inference",
         subtitle = "Each point is a gene × cell type × pathology model; fixed planned-family BH correction",
         x = expression(-log[10](q[HC3])), y = expression(-log[10](q[HC4])),
         colour = "Threshold") + ggplot2::theme_classic(base_size = 11)
    plot_save(p4m, "FigureS4M_HC3_vs_HC4_Robust_Inference", 9, 8)
  }
}

# Figure S4N: top 25 HC4 pairwise contrasts by fixed-family q-value.
if (nrow(GPAIR)) {
  pp <- GPAIR[vcov_type == "HC4" & is.finite(FDR_pairwise_global_planned_family)]
  if (nrow(pp)) {
    data.table::setorder(pp, FDR_pairwise_global_planned_family)
    pp <- pp[seq_len(min(25L, nrow(pp)))]
    pp[, label := paste(feature, analysis_celltype, pathology,
                        paste0(category_1, " vs ", category_2), sep = " | ")]
    # Repeated labels can occur when the same contrast is represented
    # in more than one model row; make display labels unique before factor().
    pp[, label := make.unique(as.character(label), sep = " [duplicate ")]
    pp[, label := factor(label, levels = rev(unique(label)))]
    p4n <- ggplot2::ggplot(pp, ggplot2::aes(x = estimate_difference, y = label,
       xmin = CI95_low, xmax = CI95_high, colour = pathology)) +
       ggplot2::geom_vline(xintercept = 0, linetype = 2, colour = "grey40") +
       ggplot2::geom_errorbarh(height = 0.18) + ggplot2::geom_point(size = 2) +
       ggplot2::labs(title = "Top pathology-category contrasts (gene level)",
         subtitle = "HC4 robust covariance; ranked by conservative planned-family BH-FDR",
         x = "Adjusted LEC-HIP delta difference", y = NULL, colour = "Pathology") +
       ggplot2::theme_classic(base_size = 9) +
       ggplot2::theme(axis.text.y = ggplot2::element_text(size = 7))
    plot_save(p4n, "FigureS4N_Top_Pathology_Category_Contrasts", 13, 9)
  }
}

# Figure S4O: module-level adjusted means for robustly prioritized models.
if (nrow(MMEAN) && nrow(MROB)) {
  sigm0 <- MROB[vcov_type == "HC4" & FDR_global_planned_family < 0.10]
  sigm_cols <- c("threshold", "analysis_celltype", "feature", "pathology")
  sigm <- if (nrow(sigm0)) data.table::as.data.table(base::unique(as.data.frame(
    sigm0[, sigm_cols, with = FALSE]))) else data.table::data.table()
  if (nrow(sigm)) {
    mm <- merge(MMEAN[vcov_type == "HC4"], sigm,
      by = c("threshold", "analysis_celltype", "feature", "pathology"), all = FALSE)
    if (nrow(mm)) {
      mm[, panel := paste(analysis_celltype, feature, pathology, threshold, sep = " | ")]
      p4o <- ggplot2::ggplot(mm, ggplot2::aes(x = pathology_level, y = adjusted_mean,
        group = threshold, colour = threshold)) +
        ggplot2::geom_hline(yintercept = 0, linetype = 3, colour = "grey60") +
        ggplot2::geom_line() + ggplot2::geom_point(size = 2) +
        ggplot2::geom_errorbar(ggplot2::aes(ymin = CI95_low, ymax = CI95_high), width = 0.12) +
        ggplot2::facet_wrap(~panel, scales = "free_y") +
        ggplot2::labs(title = "Adjusted module scores across pathology categories",
          subtitle = "HC4 covariance; continuous covariates standardized at zero and sex standardized to observed distribution",
          x = "Observed pathology category code", y = "Adjusted module score", colour = "Threshold") +
        ggplot2::theme_classic(base_size = 9) +
        ggplot2::theme(strip.text = ggplot2::element_text(size = 7))
      plot_save(p4o, "FigureS4O_Adjusted_Module_Category_Means", 13, 9)
    }
  }
}

# ------------------------------- FINAL REPORT --------------------------------
count_summary <- function(x, class_label) {
  if (!nrow(x)) return(data.table::data.table())
  x[, .(n_model_vcov_rows = .N,
        n_success = sum(inference_status == "SUCCESS" & is.finite(P_robust), na.rm = TRUE),
        n_failure = sum(!(inference_status == "SUCCESS" & is.finite(P_robust)), na.rm = TRUE),
        n_q05 = sum(FDR_global_planned_family < 0.05, na.rm = TRUE),
        n_q05_min_category_n_ge3 = sum(FDR_global_min_category_n_ge3 < 0.05, na.rm = TRUE),
        min_q = if (any(is.finite(FDR_global_planned_family)))
          min(FDR_global_planned_family, na.rm = TRUE) else NA_real_),
    by = .(model_class, threshold, vcov_type)]
}

report <- c(
  "STAGE 4.2.4.5.1 — LEVERAGE DIAGNOSTICS, ROBUST INFERENCE AND PATHOLOGY-CATEGORY EFFECT DECOMPOSITION",
  paste("Completed:", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  "",
  "FROZEN DESIGN",
  paste("Genes:", length(GENES)), paste("Modules:", length(MODULES)),
  paste("Cell types:", length(PRIMARY_CELLTYPES)),
  "Pathology endpoints: ADNC, Thal, Braak, CERAD",
  "Regional outcome: donor-level LEC minus HIP expression delta",
  "Covariates: age, sex, PMI, brain pH (constant covariates omitted)",
  "No pathology categories were collapsed or merged.",
  "No H5AD was read; no pseudobulk was re-extracted.",
  "",
  "ROBUST INFERENCE",
  paste(capture.output(print(ROBUST_SUM)), collapse = "\n"),
  "",
  "LEVERAGE DIAGNOSTICS",
  paste("Gene models with at least one flagged donor:",
        if (nrow(GDIAG)) sum(GDIAG$model_class == "GENE" &
          (GDIAG$n_leverage_above_2p_over_n > 0 | GDIAG$n_cooks_above_4_over_n > 0 |
           GDIAG$n_DFBETAS_above_cut > 0), na.rm = TRUE) else 0),
  paste("Gene influential donor rows:", nrow(GINF)),
  paste("Module influential donor rows:", nrow(MINF)),
  paste("HC3/HC4/HC5 covariance warning records:", nrow(GWARN) + nrow(MWARN)),
  "",
  "PATHOLOGY CATEGORY DECOMPOSITION",
  paste("Gene adjusted-mean rows:", nrow(GMEAN)),
  paste("Gene pairwise contrast rows:", nrow(GPAIR)),
  paste("Module adjusted-mean rows:", nrow(MMEAN)),
  paste("Module pairwise contrast rows:", nrow(MPAIR)),
  paste("Targeted leave-one-flagged-donor-out rows:", nrow(LOO)),
  "",
  "INTERPRETATION LIMITS",
  "HC3 is the reference covariance estimator; HC4/HC5 are leverage-aware sensitivity estimators.",
  "HC0-HC5 estimates are compared; a singleton category remains intrinsically fragile.",
  "Pairwise contrasts are adjusted category comparisons, not evidence of monotonic progression.",
  "Fixed planned-family BH denominators count non-estimable tests conservatively.",
  "Expression associations do not measure NAD+ pool, NAD+/NADH ratio, enzyme activity or flux.",
  "A statistically robust association is not a causal or regulatory interaction."
)
writeLines(report, file.path(OUT_DIR, "17_STAGE4_2_4_5_1_FINAL_REPORT.txt"), useBytes = TRUE)
write_csv(data.table::rbindlist(list(count_summary(GROB, "GENE"),
                                    count_summary(MROB, "MODULE")), fill = TRUE),
          "18_FINAL_ROBUST_INFERENCE_COUNTS.csv")
writeLines(c("STAGE 4.2.4.5.1 COMPLETED",
             paste("Completed:", Sys.time()),
             "See 17_STAGE4_2_4_5_1_FINAL_REPORT.txt and CSV outputs."),
           file.path(OUT_DIR, "99_STAGE4_2_4_5_1_COMPLETION.txt"), useBytes = TRUE)
log_msg("Stage 4.2.4.5.1 v1.0.5.2 completed.")
log_msg("Output directory: ", OUT_DIR)
