###############################################################################
# RESULT 4 | STAGE 4.2.4.4 v1.0
# Candidate Signal Robustness and Functional Network Validation
#
# Purpose:
#   1) Leave-one-donor-out (LODO) robustness for all 40 Stage 4.2.4.3
#      top nominal neuropathology-interaction candidates.
#   2) Categorical pathology sensitivity models to assess the ordinal
#      linear-trend assumption.
#   3) Donor-level, pathway/module-level regional-delta scores using the
#      frozen 59-gene panel and its ORIGINAL module assignments.
#   4) Exploratory within-module correlation of donor-specific LEC-HIP
#      expression deltas. These are coordination edges, NOT causal/regulatory
#      or protein-interaction edges.
#
# Biological replicate: donor.
# Regional contrast: delta = LEC - HIP.
# No H5AD is re-read. No pseudobulk extraction is repeated.
###############################################################################

options(stringsAsFactors = FALSE, scipen = 999)

# ------------------------------- USER PATHS ----------------------------------

PB_DIR <- file.path(
  "@AD8_ROOT@/Result4_CellType_BrainRegion_Contextualization",
  "Stage4_2_2_DonorLevel_Pseudobulk_NAD_Network_v1_0"
)

STAGE4243_DIR <- file.path(
  "@AD8_ROOT@/Result4_CellType_BrainRegion_Contextualization",
  "Stage4_2_4_3_MethodAware_HIP_LEC_NAD_Neuropathology_Interaction_v1_0_1"
)

OUT_DIR <- file.path(
  "@AD8_ROOT@/Result4_CellType_BrainRegion_Contextualization",
  "Stage4_2_4_4_Candidate_Signal_Robustness_Functional_Network_v1_0"
)

GENE_PANEL_FILE <- "03_COMMON_NAD_GENE_PANEL_ACROSS_FOUR_REGIONS.csv"

INPUT_FILES <- c(
  min20_delta = file.path(
    STAGE4243_DIR, "03_PAIRED_DONOR_DELTA_EXPRESSION_MIN20.csv"
  ),
  min50_delta = file.path(
    STAGE4243_DIR, "04_PAIRED_DONOR_DELTA_EXPRESSION_MIN50.csv"
  ),
  min20_models = file.path(
    STAGE4243_DIR, "06_NEUROPATHOLOGY_INTERACTION_HC3_MIN20.csv"
  ),
  min50_models = file.path(
    STAGE4243_DIR, "07_NEUROPATHOLOGY_INTERACTION_HC3_MIN50.csv"
  ),
  top_candidates = file.path(
    STAGE4243_DIR, "14_MIN20_TOP_NOMINAL_INTERACTION_HITS.csv"
  ),
  gene_panel = file.path(PB_DIR, GENE_PANEL_FILE)
)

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

MIN_MODEL_N <- 20L
MIN_PATHOLOGY_LEVELS <- 3L
EXPECTED_GENES <- 59L

# ------------------------------- PACKAGES ------------------------------------

required_pkgs <- c("data.table", "sandwich", "lmtest", "ggplot2")
missing_pkgs <- required_pkgs[
  !vapply(required_pkgs, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_pkgs)) {
  stop(
    "Missing packages: ", paste(missing_pkgs, collapse = ", "),
    ". Install them with install.packages()."
  )
}

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
LOG_FILE <- file.path(OUT_DIR, "00_EXECUTION_LOG.txt")

log_msg <- function(...) {
  z <- paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " | ",
              paste0(..., collapse = ""))
  cat(z, "\n")
  cat(z, "\n", file = LOG_FILE, append = TRUE)
}

stop_with_log <- function(...) {
  log_msg("STOP: ", ...)
  stop(paste0(...), call. = FALSE)
}

write_csv <- function(x, filename) {
  if (is.null(x) || length(x) == 0L) {
    x <- data.table::data.table()
  }
  x <- data.table::as.data.table(x)
  if (ncol(x) == 0L) {
    x <- data.table::data.table(
      STATUS = character(), NOTE = character()
    )
  }
  data.table::fwrite(
    x, file.path(OUT_DIR, filename),
    na = "", bom = TRUE
  )
}

need_file <- function(x) {
  if (!file.exists(x)) stop_with_log("Required input file not found: ", x)
  invisible(x)
}

for (p in INPUT_FILES) need_file(p)

# ------------------------------ HELPERS --------------------------------------

norm_chr <- function(x) trimws(as.character(x))

roman_to_integer <- function(x) {
  x <- toupper(trimws(as.character(x)))
  lut <- c("0" = 0, "I" = 1, "II" = 2, "III" = 3,
           "IV" = 4, "V" = 5, "VI" = 6)
  unname(lut[x])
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
    token <- sub(
      "^.*Braak[[:space:]]*", "", x,
      ignore.case = TRUE
    )
    return(as.numeric(roman_to_integer(token)))
  }

  if (marker == "CERAD") {
    lut <- c("Absent" = 0, "Sparse" = 1, "Moderate" = 2, "Frequent" = 3)
    return(as.numeric(unname(lut[x])))
  }

  rep(NA_real_, length(x))
}

safe_num <- function(x) suppressWarnings(as.numeric(as.character(x)))

make_model_data <- function(dat, outcome_col, marker) {
  raw_col <- unname(PATHOLOGY_RAW_FIELDS[[marker]])
  if (is.null(raw_col) || !raw_col %in% names(dat)) {
    return(NULL)
  }

  out <- data.frame(
    donor_label = as.character(dat$donor_label),
    outcome = safe_num(dat[[outcome_col]]),
    pathology_score = encode_pathology_score(dat[[raw_col]], marker),
    age_num = safe_num(dat$age),
    sex_factor = factor(as.character(dat$sex)),
    pmi_num = safe_num(dat$PMI),
    ph_num = safe_num(dat$brain_pH),
    stringsAsFactors = FALSE
  )

  out <- out[stats::complete.cases(out), , drop = FALSE]
  if (nrow(out)) {
    out <- out[!duplicated(out$donor_label), , drop = FALSE]
  }
  out
}

build_covariates <- function(md) {
  md$age_z <- NA_real_
  md$pmi_z <- NA_real_
  md$ph_z <- NA_real_

  terms <- "pathology_score"

  add_scaled <- function(x, nm) {
    sx <- stats::sd(x, na.rm = TRUE)
    if (is.finite(sx) && sx > 0) {
      (x - mean(x, na.rm = TRUE)) / sx
    } else {
      NULL
    }
  }

  age_scaled <- add_scaled(md$age_num, "age_z")
  if (!is.null(age_scaled)) {
    md$age_z <- age_scaled
    terms <- c(terms, "age_z")
  }

  if (length(unique(md$sex_factor)) > 1L) {
    terms <- c(terms, "sex_factor")
  }

  pmi_scaled <- add_scaled(md$pmi_num, "pmi_z")
  if (!is.null(pmi_scaled)) {
    md$pmi_z <- pmi_scaled
    terms <- c(terms, "pmi_z")
  }

  ph_scaled <- add_scaled(md$ph_num, "ph_z")
  if (!is.null(ph_scaled)) {
    md$ph_z <- ph_scaled
    terms <- c(terms, "ph_z")
  }

  list(data = md, terms = terms)
}

fit_ordinal <- function(dat, outcome_col, marker) {
  md <- make_model_data(dat, outcome_col, marker)
  fail <- list(
    status = "SKIPPED",
    reason = "Insufficient complete-case data.",
    n = if (is.null(md)) 0L else nrow(md),
    n_levels = if (is.null(md)) 0L else
      data.table::uniqueN(md$pathology_score),
    beta = NA_real_, se = NA_real_, p = NA_real_,
    ci_low = NA_real_, ci_high = NA_real_,
    r_squared = NA_real_, max_cooks = NA_real_,
    max_cooks_donor = NA_character_
  )

  if (is.null(md) || nrow(md) < MIN_MODEL_N) return(fail)
  n_levels <- data.table::uniqueN(md$pathology_score)
  fail$n <- nrow(md)
  fail$n_levels <- n_levels

  if (n_levels < MIN_PATHOLOGY_LEVELS) {
    fail$reason <- "Fewer than three observed pathology levels."
    return(fail)
  }
  if (!is.finite(stats::sd(md$outcome)) ||
      stats::sd(md$outcome) == 0) {
    fail$reason <- "Outcome has zero variance."
    return(fail)
  }

  built <- build_covariates(md)
  md <- built$data
  fml <- stats::as.formula(
    paste("outcome ~", paste(built$terms, collapse = " + "))
  )
  design <- stats::model.matrix(fml, data = md)

  if (qr(design)$rank < ncol(design)) {
    fail$reason <- "Rank-deficient design matrix."
    return(fail)
  }

  fit <- tryCatch(stats::lm(fml, data = md), error = function(e) e)
  if (inherits(fit, "error")) {
    fail$reason <- conditionMessage(fit)
    return(fail)
  }

  vc <- tryCatch(sandwich::vcovHC(fit, type = "HC3"),
                 error = function(e) NULL)
  if (is.null(vc)) {
    fail$reason <- "HC3 covariance estimation failed."
    return(fail)
  }

  ct <- tryCatch(lmtest::coeftest(fit, vcov. = vc),
                 error = function(e) NULL)
  if (is.null(ct) || !"pathology_score" %in% rownames(ct)) {
    fail$reason <- "HC3 pathology coefficient unavailable."
    return(fail)
  }

  beta <- as.numeric(ct["pathology_score", 1])
  se <- as.numeric(ct["pathology_score", 2])
  pval <- as.numeric(ct["pathology_score", 4])
  if (is.finite(pval) && pval == 0) pval <- .Machine$double.xmin

  rdf <- stats::df.residual(fit)
  crit <- if (is.finite(rdf) && rdf > 0) stats::qt(0.975, rdf) else NA_real_
  cooks <- tryCatch(stats::cooks.distance(fit),
                    error = function(e) numeric(0))
  max_cooks <- NA_real_
  max_cooks_donor <- NA_character_
  if (length(cooks) && any(is.finite(cooks))) {
    im <- which.max(cooks)
    max_cooks <- as.numeric(cooks[im])
    max_cooks_donor <- md$donor_label[im]
  }

  list(
    status = "SUCCESS", reason = "Model fitted.",
    n = nrow(md), n_levels = n_levels,
    beta = beta, se = se, p = pval,
    ci_low = beta - crit * se,
    ci_high = beta + crit * se,
    r_squared = summary(fit)$r.squared,
    max_cooks = max_cooks,
    max_cooks_donor = max_cooks_donor
  )
}

fit_categorical <- function(dat, outcome_col, marker) {
  md <- make_model_data(dat, outcome_col, marker)
  empty <- list(
    status = "SKIPPED", reason = "Insufficient complete-case data.",
    n = if (is.null(md)) 0L else nrow(md),
    n_levels = if (is.null(md)) 0L else
      data.table::uniqueN(md$pathology_score),
    df_num = NA_integer_, F_HC3 = NA_real_, p_HC3 = NA_real_
  )
  if (is.null(md) || nrow(md) < MIN_MODEL_N) return(empty)

  md$pathology_factor <- factor(md$pathology_score)
  md$pathology_factor <- droplevels(md$pathology_factor)
  n_levels <- nlevels(md$pathology_factor)
  empty$n <- nrow(md)
  empty$n_levels <- n_levels
  if (n_levels < MIN_PATHOLOGY_LEVELS) {
    empty$reason <- "Fewer than three observed pathology levels."
    return(empty)
  }

  built <- build_covariates(md)
  md <- built$data
  cov_terms <- setdiff(built$terms, "pathology_score")
  terms <- c("pathology_factor", cov_terms)
  fml <- stats::as.formula(
    paste("outcome ~", paste(terms, collapse = " + "))
  )
  design <- stats::model.matrix(fml, data = md)
  if (qr(design)$rank < ncol(design)) {
    empty$reason <- "Rank-deficient categorical design matrix."
    return(empty)
  }

  fit <- tryCatch(stats::lm(fml, data = md), error = function(e) e)
  if (inherits(fit, "error")) {
    empty$reason <- conditionMessage(fit)
    return(empty)
  }
  vc <- tryCatch(sandwich::vcovHC(fit, type = "HC3"),
                 error = function(e) NULL)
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
    pval <- stats::pf(
      fstat, df1 = q, df2 = stats::df.residual(fit),
      lower.tail = FALSE
    )
    c(F = fstat, p = pval, df = q)
  }, error = function(e) c(F = NA_real_, p = NA_real_, df = NA_real_))

  list(
    status = if (is.finite(wald["p"])) "SUCCESS" else "HC3_WALD_FAILED",
    reason = if (is.finite(wald["p"])) "Joint HC3 Wald test fitted." else
      "Could not calculate joint HC3 Wald test.",
    n = nrow(md), n_levels = n_levels,
    df_num = as.integer(wald["df"]),
    F_HC3 = as.numeric(wald["F"]),
    p_HC3 = as.numeric(wald["p"])
  )
}

save_plot <- function(p, stem, width, height) {
  ggplot2::ggsave(
    file.path(OUT_DIR, paste0(stem, ".pdf")),
    p, width = width, height = height, units = "in",
    device = "pdf", bg = "white"
  )
  ggplot2::ggsave(
    file.path(OUT_DIR, paste0(stem, ".png")),
    p, width = width, height = height, units = "in",
    dpi = 300, bg = "white"
  )
  ggplot2::ggsave(
    file.path(OUT_DIR, paste0(stem, ".tiff")),
    p, width = width, height = height, units = "in",
    dpi = 600, compression = "lzw", bg = "white"
  )
}

# ------------------------------- LOAD INPUTS ---------------------------------

log_msg("Stage 4.2.4.4 v1.0 started.")
log_msg("Stage 4.2.2 gene panel: ", INPUT_FILES[["gene_panel"]])
log_msg("Stage 4.2.4.3 source: ", STAGE4243_DIR)
log_msg("Output: ", OUT_DIR)

panel_raw <- data.table::fread(
  INPUT_FILES[["gene_panel"]], showProgress = FALSE,
  encoding = "UTF-8"
)
if (!all(c("gene_symbol", "module") %in% names(panel_raw))) {
  stop_with_log(
    "Frozen Stage 4.2.2 gene panel must contain gene_symbol and module."
  )
}

panel <- unique(data.table::data.table(
  gene_symbol = norm_chr(panel_raw$gene_symbol),
  module = norm_chr(panel_raw$module)
))
panel <- panel[
  !is.na(gene_symbol) & gene_symbol != "" &
    !is.na(module) & module != ""
]
if (!nrow(panel)) stop_with_log("No usable gene-module assignments.")

d20 <- data.table::fread(
  INPUT_FILES[["min20_delta"]], showProgress = FALSE,
  encoding = "UTF-8"
)
d50 <- data.table::fread(
  INPUT_FILES[["min50_delta"]], showProgress = FALSE,
  encoding = "UTF-8"
)
m20 <- data.table::fread(
  INPUT_FILES[["min20_models"]], showProgress = FALSE,
  encoding = "UTF-8"
)
m50 <- data.table::fread(
  INPUT_FILES[["min50_models"]], showProgress = FALSE,
  encoding = "UTF-8"
)
candidates_raw <- data.table::fread(
  INPUT_FILES[["top_candidates"]], showProgress = FALSE,
  encoding = "UTF-8"
)

required_delta <- c(
  "threshold", "analysis_celltype", "donor_label", "gene_symbol",
  "delta_LEC_minus_HIP", "age", "sex", "PMI", "brain_pH",
  "ADNC_raw", "Thal_raw", "Braak_raw", "CERAD_raw"
)
for (nm in c("d20", "d50")) {
  obj <- get(nm)
  miss <- setdiff(required_delta, names(obj))
  if (length(miss)) {
    stop_with_log(nm, " missing columns: ", paste(miss, collapse = ", "))
  }
  if (anyDuplicated(obj[, .(
    analysis_celltype, donor_label, gene_symbol
  )])) {
    stop_with_log(nm, " contains duplicate donor-celltype-gene rows.")
  }
}

required_candidates <- c(
  "pathology", "analysis_celltype", "gene_symbol", "PValue"
)
miss_cand <- setdiff(required_candidates, names(candidates_raw))
if (length(miss_cand)) {
  stop_with_log(
    "Top candidate file missing: ", paste(miss_cand, collapse = ", ")
  )
}

genes20 <- sort(unique(norm_chr(d20$gene_symbol)))
genes50 <- sort(unique(norm_chr(d50$gene_symbol)))
if (length(genes20) != EXPECTED_GENES ||
    !setequal(genes20, genes50)) {
  stop_with_log(
    "Expected the same 59-gene panel in MIN20 and MIN50. Found MIN20=",
    length(genes20), ", MIN50=", length(genes50), "."
  )
}
if (!all(genes20 %in% panel$gene_symbol)) {
  stop_with_log(
    "Some Stage 4.2.4.3 genes are absent from the frozen gene-module map: ",
    paste(setdiff(genes20, panel$gene_symbol), collapse = ", ")
  )
}
if (!all(PRIMARY_CELLTYPES %in% unique(d20$analysis_celltype))) {
  stop_with_log("One or more prespecified cell types are missing from MIN20.")
}

if (!all(c("status", "FDR_global_all_pathologies",
           "FDR_global_by_pathology",
           "FDR_within_celltype_pathology") %in% names(m20))) {
  stop_with_log("MIN20 interaction model table lacks required FDR fields.")
}
if (!all(c("status", "FDR_global_all_pathologies",
           "FDR_global_by_pathology",
           "FDR_within_celltype_pathology") %in% names(m50))) {
  stop_with_log("MIN50 interaction model table lacks required FDR fields.")
}

candidates <- unique(data.table::data.table(
  pathology = norm_chr(candidates_raw$pathology),
  analysis_celltype = norm_chr(candidates_raw$analysis_celltype),
  gene_symbol = norm_chr(candidates_raw$gene_symbol),
  PValue_stage43 = safe_num(candidates_raw$PValue),
  beta_stage43 = if ("beta_interaction_LECminusHIP_per_ordinal_step" %in%
                     names(candidates_raw)) {
    safe_num(candidates_raw$beta_interaction_LECminusHIP_per_ordinal_step)
  } else NA_real_,
  FDR_global_stage43 = if ("FDR_global_all_pathologies" %in%
                           names(candidates_raw)) {
    safe_num(candidates_raw$FDR_global_all_pathologies)
  } else NA_real_,
  FDR_by_pathology_stage43 = if ("FDR_global_by_pathology" %in%
                                 names(candidates_raw)) {
    safe_num(candidates_raw$FDR_global_by_pathology)
  } else NA_real_,
  FDR_local_stage43 = if ("FDR_within_celltype_pathology" %in%
                          names(candidates_raw)) {
    safe_num(candidates_raw$FDR_within_celltype_pathology)
  } else NA_real_
))
candidates <- candidates[
  pathology %in% names(PATHOLOGY_RAW_FIELDS) &
    analysis_celltype %in% PRIMARY_CELLTYPES &
    gene_symbol %in% genes20
]
data.table::setorder(candidates, PValue_stage43)
candidates[, candidate_rank := seq_len(.N)]
candidates[, candidate_id := paste(
  pathology, analysis_celltype, gene_symbol, sep = " | "
)]
panel_one <- panel[, .(
  module = paste(sort(unique(module)), collapse = "; ")
), by = "gene_symbol"]
candidates <- merge(
  candidates, panel_one,
  by = "gene_symbol", all.x = TRUE
)

if (nrow(candidates) < 1L) {
  stop_with_log("No usable candidate rows found in Stage 4.2.4.3 top-hit file.")
}
write_csv(panel, "00A_FROZEN_STAGE4_2_2_GENE_MODULE_MAP.csv")

audit <- data.table::data.table(
  item = c(
    "MIN20 paired donor-gene-celltype rows",
    "MIN50 paired donor-gene-celltype rows",
    "MIN20 unique donors across cell types (not additive)",
    "MIN50 unique donors across cell types (not additive)",
    "Common NAD panel genes",
    "Frozen gene-module assignments",
    "Prespecified cell types",
    "Candidate interaction rows"
  ),
  value = c(
    nrow(d20), nrow(d50),
    data.table::uniqueN(d20$donor_label),
    data.table::uniqueN(d50$donor_label),
    length(genes20), nrow(panel),
    length(PRIMARY_CELLTYPES), nrow(candidates)
  )
)
write_csv(audit, "00_INPUT_AUDIT.csv")
write_csv(candidates, "01_STAGE4_2_4_3_CANDIDATE_SET_WITH_FROZEN_MODULES.csv")

log_msg(
  "Inputs validated: MIN20 rows=", nrow(d20),
  "; MIN50 rows=", nrow(d50),
  "; genes=", length(genes20),
  "; candidate rows=", nrow(candidates),
  "; frozen module labels=", data.table::uniqueN(panel$module), "."
)

# ----------------------- CANDIDATE LODO ROBUSTNESS ----------------------------

run_lodo <- function(delta_dt, threshold_label) {
  detailed <- list()
  summaries <- list()

  for (i in seq_len(nrow(candidates))) {
    cand <- candidates[i]
    marker <- cand$pathology
    ct <- cand$analysis_celltype
    gene <- cand$gene_symbol

    dat <- data.table::copy(delta_dt[
      analysis_celltype == ct & gene_symbol == gene
    ])
    if (!nrow(dat)) next

    full <- fit_ordinal(dat, "delta_LEC_minus_HIP", marker)
    reference_models <- if (threshold_label == "MIN20") m20 else m50
    reference_row <- reference_models[
      pathology == marker &
        analysis_celltype == ct &
        gene_symbol == gene
    ]
    beta_reference <- if (nrow(reference_row)) {
      safe_num(reference_row$beta_interaction_LECminusHIP_per_ordinal_step[1L])
    } else NA_real_
    full_row <- data.table::data.table(
      threshold = threshold_label,
      candidate_id = cand$candidate_id,
      pathology = marker,
      analysis_celltype = ct,
      gene_symbol = gene,
      module = cand$module,
      omitted_donor = "NONE_FULL_MODEL",
      fit_type = "FULL",
      status = full$status,
      n_donors = full$n,
      n_pathology_levels = full$n_levels,
      beta_stage43_reference = beta_reference,
      beta = full$beta,
      robust_SE_HC3 = full$se,
      PValue = full$p,
      CI95_low = full$ci_low,
      CI95_high = full$ci_high
    )
    detailed[[length(detailed) + 1L]] <- full_row

    donor_ids <- unique(as.character(dat$donor_label))
    loo_rows <- vector("list", length(donor_ids))
    for (j in seq_along(donor_ids)) {
      omit_id <- donor_ids[j]
      loo_dat <- dat[as.character(donor_label) != omit_id]
      loo <- fit_ordinal(loo_dat, "delta_LEC_minus_HIP", marker)
      loo_rows[[j]] <- data.table::data.table(
        threshold = threshold_label,
        candidate_id = cand$candidate_id,
        pathology = marker,
        analysis_celltype = ct,
        gene_symbol = gene,
        module = cand$module,
        omitted_donor = omit_id,
        fit_type = "LEAVE_ONE_DONOR_OUT",
        status = loo$status,
        n_donors = loo$n,
        n_pathology_levels = loo$n_levels,
        beta = loo$beta,
        robust_SE_HC3 = loo$se,
        PValue = loo$p,
        CI95_low = loo$ci_low,
        CI95_high = loo$ci_high
      )
    }
    loo_dt <- data.table::rbindlist(loo_rows, fill = TRUE)
    detailed[[length(detailed) + 1L]] <- loo_dt

    ok <- loo_dt[status == "SUCCESS" & is.finite(beta)]
    if (nrow(ok) && is.finite(full$beta)) {
      same_dir <- sign(ok$beta) == sign(full$beta)
      dev <- abs(ok$beta - full$beta)
      iworst <- which.max(dev)
      summaries[[length(summaries) + 1L]] <- data.table::data.table(
        threshold = threshold_label,
        candidate_id = cand$candidate_id,
        pathology = marker,
        analysis_celltype = ct,
        gene_symbol = gene,
        module = cand$module,
        candidate_rank_MIN20 = cand$candidate_rank,
        PValue_stage43 = cand$PValue_stage43,
        beta_stage43 = cand$beta_stage43,
        beta_stage43_threshold_reference = beta_reference,
        beta_full_recomputed = full$beta,
        beta_recompute_abs_difference = if (
          is.finite(beta_reference) && is.finite(full$beta)
        ) abs(beta_reference - full$beta) else NA_real_,
        full_model_P = full$p,
        full_model_n = full$n,
        n_LODO_attempted = length(donor_ids),
        n_LODO_success = nrow(ok),
        n_LODO_same_direction = sum(same_dir, na.rm = TRUE),
        direction_concordance = mean(same_dir, na.rm = TRUE),
        n_LODO_sign_flips = sum(!same_dir, na.rm = TRUE),
        beta_LODO_min = min(ok$beta, na.rm = TRUE),
        beta_LODO_max = max(ok$beta, na.rm = TRUE),
        max_absolute_beta_deviation = max(dev, na.rm = TRUE),
        max_relative_beta_deviation = if (abs(full$beta) > 1e-8) {
          max(dev, na.rm = TRUE) / abs(full$beta)
        } else NA_real_,
        worst_omitted_donor = ok$omitted_donor[iworst],
        worst_omission_beta = ok$beta[iworst],
        worst_omission_P = ok$PValue[iworst],
        fraction_LODO_P_lt_0_05 = mean(ok$PValue < 0.05, na.rm = TRUE),
        max_Cooks_distance_full = full$max_cooks,
        max_Cooks_donor_full = full$max_cooks_donor
      )
    } else {
      summaries[[length(summaries) + 1L]] <- data.table::data.table(
        threshold = threshold_label,
        candidate_id = cand$candidate_id,
        pathology = marker,
        analysis_celltype = ct,
        gene_symbol = gene,
        module = cand$module,
        candidate_rank_MIN20 = cand$candidate_rank,
        PValue_stage43 = cand$PValue_stage43,
        beta_stage43 = cand$beta_stage43,
        beta_stage43_threshold_reference = beta_reference,
        beta_full_recomputed = full$beta,
        beta_recompute_abs_difference = if (
          is.finite(beta_reference) && is.finite(full$beta)
        ) abs(beta_reference - full$beta) else NA_real_,
        full_model_P = full$p,
        full_model_n = full$n,
        n_LODO_attempted = length(donor_ids),
        n_LODO_success = nrow(ok),
        n_LODO_same_direction = NA_integer_,
        direction_concordance = NA_real_,
        n_LODO_sign_flips = NA_integer_,
        beta_LODO_min = NA_real_,
        beta_LODO_max = NA_real_,
        max_absolute_beta_deviation = NA_real_,
        max_relative_beta_deviation = NA_real_,
        worst_omitted_donor = NA_character_,
        worst_omission_beta = NA_real_,
        worst_omission_P = NA_real_,
        fraction_LODO_P_lt_0_05 = NA_real_,
        max_Cooks_distance_full = full$max_cooks,
        max_Cooks_donor_full = full$max_cooks_donor
      )
    }
  }

  list(
    detailed = data.table::rbindlist(detailed, fill = TRUE),
    summary = data.table::rbindlist(summaries, fill = TRUE)
  )
}

log_msg("Running candidate leave-one-donor-out models for MIN20.")
lodo20 <- run_lodo(d20, "MIN20")
write_csv(lodo20$detailed, "02_CANDIDATE_LEAVE_ONE_DONOR_OUT_DETAIL_MIN20.csv")
write_csv(lodo20$summary, "03_CANDIDATE_LODO_ROBUSTNESS_SUMMARY_MIN20.csv")

log_msg("Running candidate leave-one-donor-out models for MIN50.")
lodo50 <- run_lodo(d50, "MIN50")
write_csv(lodo50$detailed, "04_CANDIDATE_LEAVE_ONE_DONOR_OUT_DETAIL_MIN50.csv")
write_csv(lodo50$summary, "05_CANDIDATE_LODO_ROBUSTNESS_SUMMARY_MIN50.csv")

lodo_summary <- data.table::rbindlist(
  list(lodo20$summary, lodo50$summary), fill = TRUE
)
write_csv(lodo_summary, "06_CANDIDATE_LODO_ROBUSTNESS_SUMMARY_COMBINED.csv")

# ------------------ CATEGORICAL PATHOLOGY SENSITIVITY -------------------------

run_categorical_candidates <- function(delta_dt, threshold_label) {
  out <- list()
  for (i in seq_len(nrow(candidates))) {
    cand <- candidates[i]
    dat <- data.table::copy(delta_dt[
      analysis_celltype == cand$analysis_celltype &
        gene_symbol == cand$gene_symbol
    ])
    if (!nrow(dat)) next
    fit <- fit_categorical(dat, "delta_LEC_minus_HIP", cand$pathology)
    out[[length(out) + 1L]] <- data.table::data.table(
      threshold = threshold_label,
      candidate_id = cand$candidate_id,
      pathology = cand$pathology,
      analysis_celltype = cand$analysis_celltype,
      gene_symbol = cand$gene_symbol,
      module = cand$module,
      candidate_rank_MIN20 = cand$candidate_rank,
      n_donors = fit$n,
      n_pathology_levels = fit$n_levels,
      df_num = fit$df_num,
      F_HC3_joint = fit$F_HC3,
      P_HC3_joint = fit$p_HC3,
      status = fit$status,
      reason = fit$reason
    )
  }
  data.table::rbindlist(out, fill = TRUE)
}

log_msg("Running categorical pathology sensitivity models.")
cat20 <- run_categorical_candidates(d20, "MIN20")
cat50 <- run_categorical_candidates(d50, "MIN50")
cat20[, FDR_categorical_candidate_set := stats::p.adjust(P_HC3_joint, "BH")]
cat50[, FDR_categorical_candidate_set := stats::p.adjust(P_HC3_joint, "BH")]
cat20[, FDR_categorical_by_pathology_candidate_set := stats::p.adjust(
  P_HC3_joint, "BH"
), by = "pathology"]
cat50[, FDR_categorical_by_pathology_candidate_set := stats::p.adjust(
  P_HC3_joint, "BH"
), by = "pathology"]
write_csv(cat20, "07_CANDIDATE_CATEGORICAL_PATHOLOGY_SENSITIVITY_MIN20.csv")
write_csv(cat50, "08_CANDIDATE_CATEGORICAL_PATHOLOGY_SENSITIVITY_MIN50.csv")

# ------------------------- MODULE-LEVEL NETWORK SCORES ------------------------

make_module_scores <- function(delta_dt, threshold_label) {
  dd <- data.table::copy(delta_dt)
  dd[, threshold := threshold_label]

  # Standardize each gene before joining the frozen module map. This avoids
  # duplicate gene-module memberships changing a gene's donor-level z score.
  dd[, delta_z := {
    x <- safe_num(delta_LEC_minus_HIP)
    sx <- stats::sd(x, na.rm = TRUE)
    if (!is.finite(sx) || sx == 0) {
      rep(NA_real_, .N)
    } else {
      (x - mean(x, na.rm = TRUE)) / sx
    }
  }, by = .(analysis_celltype, gene_symbol)]

  dd <- merge(
    dd, panel, by = "gene_symbol",
    all = FALSE, allow.cartesian = TRUE
  )

  scores <- dd[, .(
    module_score = mean(delta_z, na.rm = TRUE),
    n_genes = data.table::uniqueN(gene_symbol),
    age = age[1L],
    sex = sex[1L],
    PMI = PMI[1L],
    brain_pH = brain_pH[1L],
    ADNC_raw = ADNC_raw[1L],
    Thal_raw = Thal_raw[1L],
    Braak_raw = Braak_raw[1L],
    CERAD_raw = CERAD_raw[1L]
  ), by = .(threshold, analysis_celltype, donor_label, module)]

  scores[!is.finite(module_score), module_score := NA_real_]
  scores
}

run_module_models <- function(score_dt, threshold_label) {
  out <- list()
  groups <- unique(score_dt[, .(analysis_celltype, module)])
  for (i in seq_len(nrow(groups))) {
    ct <- groups$analysis_celltype[i]
    mod <- groups$module[i]
    dat <- data.table::copy(score_dt[
      analysis_celltype == ct & module == mod
    ])
    for (marker in names(PATHOLOGY_RAW_FIELDS)) {
      fit <- fit_ordinal(dat, "module_score", marker)
      out[[length(out) + 1L]] <- data.table::data.table(
        threshold = threshold_label,
        analysis_celltype = ct,
        module = mod,
        pathology = marker,
        n_genes = if (nrow(dat)) max(dat$n_genes, na.rm = TRUE) else 0L,
        n_donors = fit$n,
        n_pathology_levels = fit$n_levels,
        beta_module_z_per_ordinal_step = fit$beta,
        robust_SE_HC3 = fit$se,
        CI95_low = fit$ci_low,
        CI95_high = fit$ci_high,
        PValue = fit$p,
        R_squared = fit$r_squared,
        status = fit$status,
        reason = fit$reason
      )
    }
  }
  ans <- data.table::rbindlist(out, fill = TRUE)
  ans[, FDR_global_all_modules := stats::p.adjust(PValue, "BH"),
      by = "threshold"]
  ans[, FDR_by_pathology := stats::p.adjust(PValue, "BH"),
      by = .(threshold, pathology)]
  ans[, FDR_within_celltype_module := stats::p.adjust(PValue, "BH"),
      by = .(threshold, analysis_celltype, pathology)]
  ans
}

log_msg("Building donor-level module scores from frozen Stage 4.2.2 module map.")
module_scores20 <- make_module_scores(d20, "MIN20")
module_scores50 <- make_module_scores(d50, "MIN50")
write_csv(module_scores20, "09_DONOR_LEVEL_FROZEN_MODULE_SCORES_MIN20.csv")
write_csv(module_scores50, "10_DONOR_LEVEL_FROZEN_MODULE_SCORES_MIN50.csv")

log_msg("Fitting module-level pathology association models.")
module_models20 <- run_module_models(module_scores20, "MIN20")
module_models50 <- run_module_models(module_scores50, "MIN50")
write_csv(module_models20, "11_MODULE_SCORE_PATHOLOGY_ASSOCIATION_MIN20.csv")
write_csv(module_models50, "12_MODULE_SCORE_PATHOLOGY_ASSOCIATION_MIN50.csv")

# ---------------- WITHIN-MODULE REGIONAL-DELTA COORDINATION NETWORK -----------

run_module_correlations <- function(delta_dt, threshold_label) {
  out <- list()
  for (ct in PRIMARY_CELLTYPES) {
    for (mod in unique(panel$module)) {
      genes_mod <- unique(panel[module == mod, gene_symbol])
      if (length(genes_mod) < 2L) next

      sub <- data.table::copy(delta_dt[
        analysis_celltype == ct & gene_symbol %in% genes_mod
      ])
      if (!nrow(sub)) next
      wide <- data.table::dcast(
        sub, donor_label ~ gene_symbol,
        value.var = "delta_LEC_minus_HIP"
      )
      present <- intersect(genes_mod, names(wide))
      if (length(present) < 2L) next
      pairs <- utils::combn(present, 2, simplify = FALSE)

      for (pr in pairs) {
        x <- safe_num(wide[[pr[1]]])
        y <- safe_num(wide[[pr[2]]])
        ok <- is.finite(x) & is.finite(y)
        n <- sum(ok)
        rho <- pval <- NA_real_
        if (n >= 15L && stats::sd(x[ok]) > 0 &&
            stats::sd(y[ok]) > 0) {
          ctst <- tryCatch(
            suppressWarnings(stats::cor.test(
              x[ok], y[ok], method = "spearman", exact = FALSE
            )),
            error = function(e) NULL
          )
          if (!is.null(ctst)) {
            rho <- unname(ctst$estimate)
            pval <- ctst$p.value
          }
        }
        out[[length(out) + 1L]] <- data.table::data.table(
          threshold = threshold_label,
          analysis_celltype = ct,
          module = mod,
          gene_A = pr[1],
          gene_B = pr[2],
          n_donors = n,
          spearman_rho = rho,
          PValue = pval
        )
      }
    }
  }

  ans <- data.table::rbindlist(out, fill = TRUE)
  if (!nrow(ans)) return(ans)
  ans[, FDR_global_all_edges := stats::p.adjust(PValue, "BH"),
      by = "threshold"]
  ans[, FDR_within_celltype_module := stats::p.adjust(PValue, "BH"),
      by = .(threshold, analysis_celltype, module)]
  ans
}

log_msg("Estimating within-module donor-level regional-delta correlations.")
cor20 <- run_module_correlations(d20, "MIN20")
cor50 <- run_module_correlations(d50, "MIN50")
write_csv(cor20, "13_WITHIN_MODULE_DELTA_CORRELATION_EDGES_MIN20.csv")
write_csv(cor50, "14_WITHIN_MODULE_DELTA_CORRELATION_EDGES_MIN50.csv")

cor_summary_one <- function(x) {
  if (!nrow(x)) return(data.table::data.table())
  x[, .(
    n_gene_pairs = .N,
    n_edges_FDR_global_lt_005 = sum(
      FDR_global_all_edges < 0.05, na.rm = TRUE
    ),
    n_edges_FDR_module_celltype_lt_005 = sum(
      FDR_within_celltype_module < 0.05, na.rm = TRUE
    ),
    median_abs_rho = stats::median(abs(spearman_rho), na.rm = TRUE),
    median_rho = stats::median(spearman_rho, na.rm = TRUE)
  ), by = .(threshold, analysis_celltype, module)]
}
cor_summary <- data.table::rbindlist(
  list(cor_summary_one(cor20), cor_summary_one(cor50)), fill = TRUE
)
write_csv(cor_summary, "15_WITHIN_MODULE_NETWORK_COHERENCE_SUMMARY.csv")

# ------------------------- INTEGRATED EVIDENCE MATRIX -------------------------

candidate_evidence <- merge(
  lodo_summary,
  cat20[, .(
    candidate_id, P_categorical_MIN20 = P_HC3_joint,
    FDR_categorical_candidate_set_MIN20 = FDR_categorical_candidate_set
  )],
  by = "candidate_id", all.x = TRUE
)
candidate_evidence <- merge(
  candidate_evidence,
  cat50[, .(
    candidate_id, P_categorical_MIN50 = P_HC3_joint,
    FDR_categorical_candidate_set_MIN50 = FDR_categorical_candidate_set
  )],
  by = "candidate_id", all.x = TRUE
)
candidate_evidence <- merge(
  candidate_evidence,
  m20[, .(
    pathology, analysis_celltype, gene_symbol,
    FDR_global_MIN20 = FDR_global_all_pathologies,
    FDR_by_pathology_MIN20 = FDR_global_by_pathology,
    FDR_local_MIN20 = FDR_within_celltype_pathology
  )],
  by = c("pathology", "analysis_celltype", "gene_symbol"),
  all.x = TRUE
)
candidate_evidence <- merge(
  candidate_evidence,
  m50[, .(
    pathology, analysis_celltype, gene_symbol,
    FDR_global_MIN50 = FDR_global_all_pathologies,
    FDR_by_pathology_MIN50 = FDR_global_by_pathology,
    FDR_local_MIN50 = FDR_within_celltype_pathology
  )],
  by = c("pathology", "analysis_celltype", "gene_symbol"),
  all.x = TRUE
)
write_csv(candidate_evidence, "16_FINAL_CANDIDATE_ROBUSTNESS_EVIDENCE_MATRIX.csv")

# ------------------------------- FIGURES -------------------------------------

# Figure 4F: top 20 candidate signals, MIN20 and MIN50 side-by-side.
plot_lodo <- data.table::copy(lodo_summary)
plot_lodo <- plot_lodo[candidate_rank_MIN20 <= 20L]
plot_lodo[, candidate_label := paste0(
  gene_symbol, " | ", analysis_celltype, " | ", pathology
)]
ord <- unique(
  plot_lodo[threshold == "MIN20"][order(candidate_rank_MIN20),
                                  candidate_label]
)
plot_lodo[, candidate_label := factor(
  candidate_label, levels = rev(ord)
)]

p_lodo <- ggplot2::ggplot(
  plot_lodo,
  ggplot2::aes(y = candidate_label, x = beta_full_recomputed)
) +
  ggplot2::geom_vline(xintercept = 0, linetype = 2, colour = "grey45") +
  ggplot2::geom_segment(
    ggplot2::aes(x = beta_LODO_min, xend = beta_LODO_max,
                 yend = candidate_label),
    linewidth = 1.0, colour = "#4C78A8", na.rm = TRUE
  ) +
  ggplot2::geom_point(size = 2.2, colour = "#D95F02", na.rm = TRUE) +
  ggplot2::facet_wrap(~threshold, ncol = 2) +
  ggplot2::labs(
    title = "Leave-one-donor-out robustness of leading neuropathology signals",
    subtitle = "Points: full-model estimate; horizontal ranges: estimates after omitting one donor at a time",
    x = "Regional interaction coefficient (LEC − HIP per pathology step)",
    y = NULL
  ) +
  ggplot2::theme_classic(base_size = 9) +
  ggplot2::theme(
    plot.title = ggplot2::element_text(face = "bold"),
    strip.background = ggplot2::element_rect(fill = "grey92", colour = NA),
    axis.text.y = ggplot2::element_text(size = 6)
  )
save_plot(p_lodo, "Figure4F_Candidate_LODO_Robustness", 13, 9)

# Figure S4G: module score effect heatmap.
mm_plot <- data.table::copy(module_models20)
mm_plot <- mm_plot[status == "SUCCESS" & is.finite(beta_module_z_per_ordinal_step)]
if (nrow(mm_plot)) {
  mm_plot[, row_label := paste(analysis_celltype, module, sep = " | ")]
  p_module <- ggplot2::ggplot(
    mm_plot,
    ggplot2::aes(
      x = pathology, y = row_label,
      fill = beta_module_z_per_ordinal_step
    )
  ) +
    ggplot2::geom_tile(colour = "white", linewidth = 0.35) +
    ggplot2::geom_text(
      ggplot2::aes(label = ifelse(
        is.finite(FDR_global_all_modules),
        paste0(sprintf("%.2f", beta_module_z_per_ordinal_step),
               "\nq=", sprintf("%.2f", FDR_global_all_modules)),
        sprintf("%.2f", beta_module_z_per_ordinal_step)
      )),
      size = 2.2
    ) +
    ggplot2::scale_fill_gradient2(
      low = "#3B6FB6", mid = "white", high = "#C44E52",
      midpoint = 0, name = "Module-score\nbeta"
    ) +
    ggplot2::labs(
      title = "Pathology associations of donor-level NAD-network module scores",
      subtitle = "Gene-wise regional deltas were standardized within cell type and gene before module aggregation",
      x = "Neuropathology endpoint", y = "Cell type | frozen gene module"
    ) +
    ggplot2::theme_minimal(base_size = 9) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold"),
      panel.grid = ggplot2::element_blank(),
      axis.text.y = ggplot2::element_text(size = 6)
    )
  save_plot(p_module, "FigureS4G_Frozen_Module_Score_Pathology_Associations",
            11, max(7, 0.23 * nrow(mm_plot)))
}

# Figure S4H: within-module delta-correlation coherence.
if (nrow(cor_summary)) {
  cs <- cor_summary[threshold == "MIN20" & is.finite(median_abs_rho)]
  if (nrow(cs)) {
    cs[, row_label := paste(analysis_celltype, module, sep = " | ")]
    p_cor <- ggplot2::ggplot(
      cs,
      ggplot2::aes(
        x = module, y = analysis_celltype,
        fill = median_abs_rho
      )
    ) +
      ggplot2::geom_tile(colour = "white", linewidth = 0.4) +
      ggplot2::geom_text(
        ggplot2::aes(label = paste0(
          "pairs=", n_gene_pairs,
          "\nq<.05=", n_edges_FDR_module_celltype_lt_005
        )),
        size = 2.4
      ) +
      ggplot2::scale_fill_viridis_c(
        option = "C", limits = c(0, 1),
        name = "Median |Spearman rho|"
      ) +
      ggplot2::labs(
        title = "Within-module coordination of donor-level regional expression deltas",
        subtitle = "Exploratory correlation summaries; edges are not causal or protein-interaction links",
        x = "Frozen gene module", y = "Cell type"
      ) +
      ggplot2::theme_minimal(base_size = 9) +
      ggplot2::theme(
        plot.title = ggplot2::element_text(face = "bold"),
        panel.grid = ggplot2::element_blank(),
        axis.text.x = ggplot2::element_text(angle = 25, hjust = 1)
      )
    save_plot(p_cor, "FigureS4H_Within_Module_Delta_Coordination",
              10, 6)
  }
}

# Figure S4I: ordinal trend coefficient vs categorical pathology omnibus P.
ord_cat <- data.table::copy(candidate_evidence)
ord_cat <- ord_cat[
  threshold == "MIN20" &
    is.finite(beta_full_recomputed) &
    is.finite(P_categorical_MIN20)
]
if (nrow(ord_cat)) {
  p_cat <- ggplot2::ggplot(
    ord_cat,
    ggplot2::aes(
      x = beta_full_recomputed,
      y = -log10(pmax(P_categorical_MIN20, .Machine$double.xmin)),
      colour = pathology
    )
  ) +
    ggplot2::geom_hline(yintercept = -log10(0.05),
                        linetype = 2, colour = "grey55") +
    ggplot2::geom_vline(xintercept = 0, linetype = 2, colour = "grey55") +
    ggplot2::geom_point(size = 2.2, alpha = 0.85) +
    ggplot2::labs(
      title = "Ordinal trend estimates and categorical pathology sensitivity",
      subtitle = "Categorical P values are joint HC3 Wald tests across pathology levels",
      x = "Ordinal interaction coefficient (LEC − HIP)",
      y = expression(-log[10]("categorical HC3 P")),
      colour = "Pathology"
    ) +
    ggplot2::theme_classic(base_size = 10) +
    ggplot2::theme(plot.title = ggplot2::element_text(face = "bold"))
  save_plot(p_cat, "FigureS4I_Ordinal_vs_Categorical_Pathology",
            8.5, 6)
}

# ------------------------------- REPORT --------------------------------------

n_candidate <- nrow(candidates)
n_lodo_success <- if (nrow(lodo_summary)) {
  sum(lodo_summary$n_LODO_success, na.rm = TRUE)
} else 0L
n_lodo_same <- if (nrow(lodo_summary)) {
  sum(lodo_summary$n_LODO_same_direction, na.rm = TRUE)
} else 0L
n_lodo_attempt <- if (nrow(lodo_summary)) {
  sum(lodo_summary$n_LODO_attempted, na.rm = TRUE)
} else 0L
n_module_global <- if (nrow(module_models20)) {
  sum(module_models20$FDR_global_all_modules < 0.05, na.rm = TRUE)
} else 0L
n_cat_global <- if (nrow(cat20)) {
  sum(cat20$FDR_categorical_candidate_set < 0.05, na.rm = TRUE)
} else 0L
n_edge_global <- if (nrow(cor20)) {
  sum(cor20$FDR_global_all_edges < 0.05, na.rm = TRUE)
} else 0L

report <- c(
  "STAGE 4.2.4.4 — CANDIDATE SIGNAL ROBUSTNESS AND FUNCTIONAL NETWORK VALIDATION",
  "Version: v1.0",
  paste0("Completed: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  "",
  "INPUTS",
  paste0("Stage 4.2.4.3 source: ", STAGE4243_DIR),
  paste0("Stage 4.2.2 frozen gene panel: ", INPUT_FILES[["gene_panel"]]),
  paste0("MIN20 paired rows: ", nrow(d20)),
  paste0("MIN50 paired rows: ", nrow(d50)),
  paste0("Common genes: ", length(genes20)),
  paste0("Frozen gene modules: ", paste(unique(panel$module), collapse = " | ")),
  paste0("Candidate interaction rows from Stage 4.2.4.3 top-hit file: ",
         n_candidate),
  "",
  "ANALYSES",
  "1. Leave-one-donor-out refitting of each top nominal candidate in MIN20 and MIN50.",
  "2. Categorical pathology sensitivity using a joint HC3 robust Wald test.",
  "3. Donor-level module scores based on the original frozen gene-module assignments.",
  "4. Exploratory within-module Spearman correlations of donor-level LEC-HIP deltas.",
  "",
  "SUMMARY COUNTS",
  paste0("Successful LODO omission fits across candidate x threshold summaries: ",
         n_lodo_success),
  paste0("Same-direction successful LODO fits: ", n_lodo_same),
  paste0("LODO fits attempted: ", n_lodo_attempt),
  paste0("MIN20 module models with global BH FDR < 0.05: ", n_module_global),
  paste0("MIN20 categorical candidate tests with global BH FDR < 0.05: ",
         n_cat_global),
  paste0("MIN20 within-module correlation edges with global BH FDR < 0.05: ",
         n_edge_global),
  "",
  "INTERPRETATION LIMITS",
  "- LODO is an influence/robustness analysis, not independent replication.",
  "- Categorical pathology tests assess sensitivity to the ordinal linear-trend assumption.",
  "- Module scores summarize the frozen gene sets; they are not metabolite measurements.",
  "- Delta correlations describe donor-level coordination of regional expression contrasts.",
  "- Correlation edges are not causal, regulatory, or protein-protein interactions.",
  "- No direct NAD+, NADH, NAD+/NADH ratio, enzyme activity, or metabolic flux is measured.",
  "- Categorical-model FDR is adjusted only across the Stage 4.2.4.3 top-nominal candidate set; it is not a genome-wide/global re-test.",
  "- Module and correlation FDR families are defined separately and must not be conflated with the original 1,416-gene-model family.",
  "",
  "PRIMARY OUTPUTS",
  "02-06: candidate LODO detailed and summary tables",
  "07-08: categorical pathology sensitivity",
  "09-12: module scores and module-pathology association",
  "13-15: within-module delta-correlation edges and coherence summary",
  "16: integrated candidate robustness evidence matrix",
  "Figure4F and FigureS4G-S4I: publication-oriented plots"
)
writeLines(report, file.path(OUT_DIR, "17_STAGE4_2_4_4_REPORT.txt"),
           useBytes = TRUE)

log_msg("Stage 4.2.4.4 v1.0 completed.")
log_msg("Output directory: ", OUT_DIR)
cat(
  "\nSTAGE 4.2.4.4 v1.0 COMPLETED.\n",
  "Review 17_STAGE4_2_4_4_REPORT.txt and 16_FINAL_CANDIDATE_ROBUSTNESS_EVIDENCE_MATRIX.csv.\n"
)
