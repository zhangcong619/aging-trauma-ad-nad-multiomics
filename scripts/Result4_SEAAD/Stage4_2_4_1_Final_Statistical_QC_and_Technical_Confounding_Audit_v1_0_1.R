###############################################################################
# RESULT 4 — STAGE 4.2.4.1 | v1.0.1
# Final Statistical Quality Control and Technical Confounding Audit
#
# Reuses ONLY frozen Stage 4.2.2 / 4.2.3 / 4.2.4 outputs and small ABC metadata.
# Does not read original H5AD, perform new cell clustering, or change old files.
# Biological replicate = donor. Comparisons are paired within donors.
#
# Main goals:
#   1. Reconcile 840 versus 792 (and 768) source/model rows, with exact keys.
#   2. Verify raw counts -> log2CPM and model-input identities.
#   3. Diagnose residuals, leverage, Cook's D and leave-one-donor-out effects.
#   4. Audit available technical covariates, region association, model rank.
#   5. Recalculate log-tail limma p values/FDR without reporting p = 0.
#   6. Export QC figures, tables, reproducible logs and conditional decision.
#
# CAUTIONS:
#  - Same donor cohort: validation across methods is NOT external replication.
#  - Technical covariate sensitivity is NOT batch-corrected discovery.
#  - Library_label is an identifier, NOT a verified sequencing-batch variable.
#  - Donor-level age, sex and pathology are absorbed by donor fixed effects.
#  - This is transcriptomic evidence, not an NAD+ biochemical measurement.
###############################################################################

options(stringsAsFactors = FALSE, scipen = 50)

BASE <- "@AD8_ROOT@/Result4_CellType_BrainRegion_Contextualization"
SRC22 <- file.path(BASE, "Stage4_2_2_DonorLevel_Pseudobulk_NAD_Network_v1_0")
SRC23 <- file.path(BASE, "Stage4_2_3_CellTypeSpecific_NAD_Network_AD_Pathology_v1_0")
SRC24 <- file.path(BASE, "Stage4_2_4_Independent_Statistical_Validation_v1_0")
ABC_ROOT <- "@ABC_ATLAS_ROOT@"
OUT <- file.path(BASE, "Stage4_2_4_1_Final_Statistical_QC_and_Technical_Confounding_Audit_v1_0")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

REGIONS <- c("HIP", "ITG", "LEC", "MTG")
PRIMARY <- c("Astrocyte", "Immune subclass (Micro-PVM-containing taxonomy)",
             "Oligodendrocyte", "OPC", "Neuronal: Glutamatergic",
             "Neuronal: GABAergic")
THRESHOLDS <- c(MIN20 = 20L, MIN50 = 50L)
CONTRASTS <- c("ITG_vs_HIP", "LEC_vs_HIP", "MTG_vs_HIP",
               "ITG_vs_LEC", "ITG_vs_MTG", "LEC_vs_MTG")
MAX_INFLUENTIAL_DONORS_PER_CELLTYPE <- 3L
MAX_QC_PLOT_POINTS <- 15000L

for (pk in c("data.table", "limma", "ggplot2")) {
  if (!requireNamespace(pk, quietly = TRUE)) {
    stop("Missing required package: ", pk,
         ". Install it with the appropriate CRAN/BiocManager installer.")
  }
}
LOG <- character()
logit <- function(...) {
  msg <- paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " | ",
                paste0(..., collapse = ""))
  LOG <<- c(LOG, msg)
  cat(msg, "\n")
}
savecsv <- function(x, name) {
  dt <- data.table::as.data.table(x)
  # Never produce an empty, headerless file that cannot be read back.
  if (ncol(dt) == 0L) {
    dt <- data.table::data.table(audit_status =
      "NO_RECORDS_IN_THIS_AUDIT_OUTPUT")
  }
  data.table::fwrite(dt, file.path(OUT, name), na = "", bom = TRUE)
}
readcsv <- function(folder, name, required = TRUE) {
  path <- file.path(folder, name)
  if (!file.exists(path)) {
    if (required) stop("Required input missing: ", path)
    return(NULL)
  }
  data.table::fread(path, check.names = FALSE, showProgress = FALSE)
}
put <- function(list_obj) data.table::rbindlist(list_obj, fill = TRUE, use.names = TRUE)
flags <- character()
flag <- function(msg) {
  flags <<- c(flags, msg)
  logit("REVIEW FLAG: ", msg)
}

logit("Stage 4.2.4.1 v1.0.1 started. Source outputs are read-only.")
# Detect a global function named 'log' that shadows base::log. We do not modify
# anything in the user's R environment: every calculation calls base::log.
shadow_log <- get0("log", envir = .GlobalEnv, inherits = FALSE)
if (!is.null(shadow_log) && !identical(shadow_log, base::log)) {
  logit("WARNING: A global object named 'log' masks base::log. ",
        "v1.0.1 explicitly uses base::log, so numeric p-values remain safe.")
}
stopifnot(isTRUE(all.equal(base::log(2), 0.6931471805599453,
                           tolerance = 1e-12)))
logit("Stage 4.2.2: ", SRC22)
logit("Stage 4.2.3: ", SRC23)
logit("Stage 4.2.4: ", SRC24)

panel <- readcsv(SRC22, "03_COMMON_NAD_GENE_PANEL_ACROSS_FOUR_REGIONS.csv")
GENES <- unique(as.character(panel$gene_symbol))
if (length(GENES) != 59L) {
  flag(paste0("Expected frozen 59-gene panel; observed ", length(GENES), "."))
}
raw20 <- readcsv(SRC22, "08_PSEUDOBULK_RAW_COUNTS_4REGION_COMPLETE_MIN20.csv")
log20 <- readcsv(SRC22, "09_PSEUDOBULK_LOG2CPM_4REGION_COMPLETE_MIN20.csv")
raw50 <- readcsv(SRC22, "10_PSEUDOBULK_RAW_COUNTS_4REGION_COMPLETE_MIN50.csv")
log50 <- readcsv(SRC22, "11_PSEUDOBULK_LOG2CPM_4REGION_COMPLETE_MIN50.csv")
meta_all <- readcsv(SRC22, "07_PSEUDOBULK_SAMPLE_METADATA_WITH_PATHOLOGY.csv")

# Frozen-source provenance audit, no mutation of source data.
source_paths <- c(
  file.path(SRC22, "03_COMMON_NAD_GENE_PANEL_ACROSS_FOUR_REGIONS.csv"),
  file.path(SRC22, "08_PSEUDOBULK_RAW_COUNTS_4REGION_COMPLETE_MIN20.csv"),
  file.path(SRC22, "09_PSEUDOBULK_LOG2CPM_4REGION_COMPLETE_MIN20.csv"),
  file.path(SRC22, "10_PSEUDOBULK_RAW_COUNTS_4REGION_COMPLETE_MIN50.csv"),
  file.path(SRC22, "11_PSEUDOBULK_LOG2CPM_4REGION_COMPLETE_MIN50.csv"),
  file.path(SRC24, "01_LIMMA_REGION_OMNIBUS_MIN20.csv"),
  file.path(SRC24, "02_LIMMA_REGION_PAIRWISE_MIN20.csv"),
  file.path(SRC24, "04_LIMMA_REGION_OMNIBUS_MIN50.csv"),
  file.path(SRC24, "05_LIMMA_REGION_PAIRWISE_MIN50.csv")
)
source_info <- file.info(source_paths)
source_provenance <- data.table::data.table(
  source_path = source_paths,
  file_size_bytes = as.numeric(source_info$size),
  modified_local = as.character(source_info$mtime),
  MD5 = unname(tools::md5sum(source_paths))
)
savecsv(source_provenance, "00_FROZEN_INPUT_FILES_AND_MD5.csv")

d24 <- list(
  MIN20 = list(omni = readcsv(SRC24, "01_LIMMA_REGION_OMNIBUS_MIN20.csv"),
               pair = readcsv(SRC24, "02_LIMMA_REGION_PAIRWISE_MIN20.csv"),
               diag = readcsv(SRC24, "03_LIMMA_MODEL_DIAGNOSTICS_MIN20.csv"),
               fried = readcsv(SRC24, "07_FRIEDMAN_REGION_OMNIBUS_MIN20.csv")),
  MIN50 = list(omni = readcsv(SRC24, "04_LIMMA_REGION_OMNIBUS_MIN50.csv"),
               pair = readcsv(SRC24, "05_LIMMA_REGION_PAIRWISE_MIN50.csv"),
               diag = readcsv(SRC24, "06_LIMMA_MODEL_DIAGNOSTICS_MIN50.csv"),
               fried = readcsv(SRC24, "10_FRIEDMAN_REGION_OMNIBUS_MIN50.csv"))
)
edge23 <- readcsv(SRC23, "06_REGION_PAIRWISE_EDGER_MIN20.csv", required = FALSE)

check_required <- function(d, names_need, label) {
  miss <- setdiff(names_need, names(d))
  if (length(miss)) stop(label, " is missing: ", paste(miss, collapse = ", "))
}
for (k in c("MIN20", "MIN50")) {
  for (x in list(if(k == "MIN20") raw20 else raw50,
                 if(k == "MIN20") log20 else log50)) {
    check_required(x, c("row_key", "donor_label", "analysis_celltype", "region",
                        "n_nuclei", "n_libraries", "total_umi", GENES), k)
  }
}

# ------------------- 1. Source, key, expression reconciliation ---------------
logit("1/6: source and sample-count reconciliation.")
account <- list()
key_qc <- list()
for (k in c("MIN20", "MIN50")) {
  dat <- if (k == "MIN20") log20 else log50
  raw <- if (k == "MIN20") raw20 else raw50
  threshold <- THRESHOLDS[[k]]
  tab <- dat[, .(n_rows = as.integer(.N), n_donors = as.integer(data.table::uniqueN(donor_label)),
                  n_regions = as.integer(data.table::uniqueN(region))),
             by = analysis_celltype]
  tab[, `:=`(threshold = k, is_primary = analysis_celltype %in% PRIMARY)]
  account[[k]] <- tab

  source_dups <- sum(duplicated(dat$row_key))
  raw_dups <- sum(duplicated(raw$row_key))
  same_keys <- setequal(dat$row_key, raw$row_key)
  raw_ord <- raw[match(dat$row_key, raw$row_key)]
  same_meta <- same_keys && identical(as.character(dat$row_key), as.character(raw_ord$row_key))
  max_deviation <- NA_real_
  if (same_meta) {
    # Stage4.2.2 defines log2CPM = base::log2(raw/total_umi*1e6 + 0.5).
    rawmat <- as.matrix(raw_ord[, ..GENES])
    logmat <- as.matrix(dat[, ..GENES])
    denom <- as.numeric(raw_ord$total_umi)
    expected <- base::log2(sweep(rawmat, 1, denom / 1e6, "/") + 0.5)
    max_deviation <- max(abs(expected - logmat), na.rm = TRUE)
  }
  observed_primary <- dat[analysis_celltype %in% PRIMARY]
  observed_primary <- observed_primary[as.numeric(n_nuclei) >= threshold]
  # Verify 4 observations per donor and cell type for included pairs.
  by_pair <- observed_primary[, .(n = .N, n_regions = data.table::uniqueN(region)),
                              by = .(donor_label, analysis_celltype)]
  invalid_pairs <- sum(by_pair$n != 4L | by_pair$n_regions != 4L)
  current_diag <- d24[[k]]$diag
  model_samples <- sum(as.numeric(current_diag[status == "SUCCESS", n_samples]), na.rm = TRUE)
  key_qc[[k]] <- data.table::data.table(
    threshold = k, source_log2cpm_rows = nrow(dat), source_raw_rows = nrow(raw),
    source_primary_rows = nrow(observed_primary),
    source_exploratory_rows = nrow(dat) - nrow(observed_primary),
    modeled_primary_rows = model_samples,
    raw_duplicate_row_keys = raw_dups, log_duplicate_row_keys = source_dups,
    matching_row_key_sets = same_keys,
    invalid_four_region_primary_donor_celltype_pairs = invalid_pairs,
    max_log2cpm_recalculation_error = max_deviation,
    primary_model_rows_equal = nrow(observed_primary) == model_samples
  )
  if (!same_keys || raw_dups > 0L || source_dups > 0L || invalid_pairs > 0L ||
      !isTRUE(nrow(observed_primary) == model_samples) ||
      !is.finite(max_deviation) || max_deviation > 1e-7) {
    flag(paste("Source/paired row integrity needs review:", k))
  }
}
row_counts <- put(account)
reconciliation <- put(key_qc)
savecsv(row_counts, "01_ROW_ACCOUNTING_BY_THRESHOLD_CELLTYPE.csv")
savecsv(reconciliation, "02_SOURCE_KEY_AND_NORMALIZATION_INTEGRITY.csv")

# ------------------- 2. Numeric p-value inventory ----------------------------
logit("2/6: numerical p-value audit and zero inventory.")
zero_rows <- list()
for (k in names(d24)) {
  for (analysis in c("omni", "pair", "fried")) {
    dat <- d24[[k]][[analysis]]
    pcol <- if (analysis == "fried") "PValue" else "P.Value"
    for (col in intersect(c(pcol, "FDR_global", "FDR_global_by_contrast"), names(dat))) {
      idx <- which(!is.na(dat[[col]]) & dat[[col]] == 0)
      if (length(idx)) {
        z <- data.table::copy(dat[idx])
        z[, `:=`(threshold = k, test_family = analysis, column_with_zero = col)]
        zero_rows[[length(zero_rows) + 1L]] <- z
      }
    }
  }
}
zero_raw <- if (length(zero_rows)) put(zero_rows) else data.table::data.table(
  threshold = character(), test_family = character(),
  column_with_zero = character(), gene_symbol = character(),
  source_audit_status = character()
)
savecsv(zero_raw, "03_REPORTED_ZERO_P_AND_FDR_AUDIT.csv")
logit("Exact zeros in frozen exported P/FDR columns: ", nrow(zero_raw),
      ". Empty audit table with named columns is expected when no zeros exist.")

# log BH operates in base::log(p) space, avoiding zero underflow in adjusted values.
log_bh <- function(logp) {
  v <- as.numeric(logp)
  out <- rep(NA_real_, length(v))
  # -Inf is a valid log-scale probability (an exact numerical underflow).
  # NA, NaN and +Inf are not valid probabilities.
  valid <- which(!is.na(v) & v <= 0)
  if (length(valid) == 0L) return(out)
  ord <- order(v[valid])
  if (length(ord) == 0L) return(out)
  ordered <- v[valid[ord]]
  m <- length(ordered)
  adjustment <- ordered + base::log(m) - base::log(seq_len(m))
  b <- pmin(0, rev(cummin(rev(adjustment))))
  if (length(b) != m) {
    stop("Internal log-space BH length mismatch; required=", m,
         ", got=", length(b), ". Check the resolved base::log function.")
  }
  out[valid[ord]] <- b
  out
}
# Fast numerical smoke test: prevents a second 12-model run reaching
# BH with a masked logarithm or empty replacement vector.
.test_p <- c(0.005, 0.02, 0.5)
.test_q <- base::exp(log_bh(base::log(.test_p)))
if (!isTRUE(all.equal(as.numeric(.test_q),
                      as.numeric(stats::p.adjust(.test_p, method = "BH")),
                      tolerance = 1e-12))) {
  stop("Log-space BH smoke test failed before model fitting.")
}
.test_with_na <- log_bh(c(base::log(0.02), NA_real_, -Inf))
if (length(.test_with_na) != 3L || !is.na(.test_with_na[2])) {
  stop("Log-space BH NA/-Inf boundary smoke test failed.")
}
logit("Numerical check passed: base::log and log-space BH adjustment.")

p_display <- function(logp) {
  ans <- rep(NA_character_, length(logp))
  ix <- which(!is.na(logp))
  ans[ix] <- vapply(logp[ix], function(p) {
    if (is.infinite(p) && p < 0) return("<1e-300 (below numerical resolution)")
    if (p <= base::log(1e-300)) return("<1e-300")
    formatC(exp(p), digits = 5, format = "e")
  }, character(1))
  ans
}

# ------------------- 3. Refit frozen limma + diagnostics ----------------------
logit("3/6: refitting exact paired limma design for diagnostics and log-tail p.")
refit_omni <- list()
refit_pair <- list()
model_qc <- list()
resid_sample <- list()
influence_gene <- list()
lodo_list <- list()
tech_assoc <- list()
tech_sensitivity <- list()
progress <- list()

# These covariates vary within donors and are not included in baseline model.
# Adjusting for them is a sensitivity analysis, not automatic batch correction.
TECH_COVARIATES <- c("log10_umi", "log10_nuclei")

build_pair <- function(input, cell, threshold) {
  d <- data.table::copy(input[get("analysis_celltype") == cell &
                              get("region") %in% REGIONS &
                              as.numeric(get("n_nuclei")) >= threshold])
  dd <- d[, .(n = .N, k = data.table::uniqueN(region)), by = donor_label]
  eligible <- dd[n == 4L & k == 4L, donor_label]
  d <- d[donor_label %in% eligible]
  if (!nrow(d)) return(d)
  if (anyDuplicated(d[, .(donor_label, region)])) stop("Duplicated paired rows: ", cell)
  d[, donor_label := factor(donor_label)]
  d[, region := factor(region, levels = REGIONS)]
  data.table::setorder(d, donor_label, region)
  d
}

contrasts_matrix <- function(design) limma::makeContrasts(
  ITG_vs_HIP = regionITG,
  LEC_vs_HIP = regionLEC,
  MTG_vs_HIP = regionMTG,
  ITG_vs_LEC = regionITG - regionLEC,
  ITG_vs_MTG = regionITG - regionMTG,
  LEC_vs_MTG = regionLEC - regionMTG,
  levels = design
)

for (k in names(THRESHOLDS)) {
  dat <- if (k == "MIN20") log20 else log50
  for (ct in PRIMARY) {
    logit("  ", k, " | ", ct)
    d <- build_pair(dat, ct, THRESHOLDS[[k]])
    prior_omni <- d24[[k]]$omni[get("analysis_celltype") == ct]
    tested <- intersect(GENES, unique(as.character(prior_omni$gene_symbol)))
    if (nrow(d) < 40L || length(tested) < 5L) {
      flag(paste("Insufficient paired design:", k, ct))
      next
    }
    x <- as.data.frame(d)
    design <- stats::model.matrix(~ donor_label + region, data = x)
    if (qr(design)$rank != ncol(design)) {
      flag(paste("Rank-deficient donor+region model:", k, ct))
      next
    }
    expr <- t(as.matrix(d[, ..tested])); storage.mode(expr) <- "double"
    rownames(expr) <- tested
    fit0 <- limma::lmFit(expr, design)
    fit_eb <- limma::eBayes(fit0, trend = TRUE, robust = TRUE)
    region_coef <- match(paste0("region", REGIONS[-1L]), colnames(design))
    omni <- limma::topTable(fit_eb, coef = region_coef, number = Inf,
                            adjust.method = "none", sort.by = "none")
    omni <- data.table::as.data.table(omni, keep.rownames = "gene_symbol")
    df2 <- fit_eb$df.total[match(omni$gene_symbol, rownames(fit0$coefficients))]
    omni[, log_p := stats::pf(pmax(F, 0), df1 = 3, df2 = df2,
                             lower.tail = FALSE, log.p = TRUE)]
    if (length(omni$log_p) != nrow(omni) || anyNA(omni$log_p) ||
        any(omni$log_p > 0)) {
      stop("Invalid moderated-F log-tail p values for ", k, " / ", ct)
    }
    omni[, `:=`(threshold = k, analysis_celltype = ct,
                df1 = 3L, df2 = as.numeric(df2))]
    refit_omni[[length(refit_omni) + 1L]] <- omni

    cm <- contrasts_matrix(design)
    fitc <- limma::eBayes(limma::contrasts.fit(fit0, cm),
                          trend = TRUE, robust = TRUE)
    for (cn in colnames(cm)) {
      ttab <- limma::topTable(fitc, coef = cn, number = Inf,
                              adjust.method = "none", sort.by = "none")
      ttab <- data.table::as.data.table(ttab, keep.rownames = "gene_symbol")
      df_t <- fitc$df.total[match(ttab$gene_symbol, rownames(fitc$coefficients))]
      logp <- base::log(2) + stats::pt(abs(ttab$t), df = df_t,
                                lower.tail = FALSE, log.p = TRUE)
      if (length(logp) != nrow(ttab) || anyNA(logp) ||
          any(logp > 0) || !is.numeric(logp)) {
        stop("Invalid moderated-t log-tail p vector for ", k, " / ", ct,
             " / ", cn, ". This would invalidate BH adjustment.")
      }
      ttab[, `:=`(threshold = k, analysis_celltype = ct,
                  contrast = cn, df2 = as.numeric(df_t),
                  log_p = pmin(0, logp))]
      refit_pair[[length(refit_pair) + 1L]] <- ttab
    }

    # Donor fixed effects: donor-level age/sex/PMI/AD status are collinear.
    model_qc[[length(model_qc) + 1L]] <- data.table::data.table(
      threshold = k, analysis_celltype = ct,
      n_donors = data.table::uniqueN(d$donor_label), n_samples = nrow(d),
      n_genes = length(tested), n_design_columns = ncol(design),
      design_rank = qr(design)$rank, residual_df = nrow(design) - ncol(design),
      design_condition_number = as.numeric(kappa(design)),
      limitation = "Donor-level pathology, sex, age and PMI absorbed by donor FE"
    )

    # OLS residuals from EXACT design of frozen limma: expression by sample.
    fitted <- fit0$coefficients %*% t(design)
    resid <- expr - fitted
    n <- ncol(expr); p <- ncol(design); rdf <- n - p
    Q <- qr.Q(qr(design))
    lev <- rowSums(Q ^ 2)
    gene_rss <- rowSums(resid ^ 2)
    sigma2 <- pmax(gene_rss / rdf, .Machine$double.eps)
    stud <- resid / (sqrt(sigma2) %o% sqrt(pmax(1 - lev, 1e-8)))
    cook <- sweep(resid ^ 2, 1L, sigma2, "/")
    cook <- sweep(cook, 2L,
                  lev / (p * pmax((1 - lev)^2, 1e-8)), "*")

    meta <- data.table::data.table(
      threshold = k, analysis_celltype = ct,
      donor_label = as.character(d$donor_label), region = as.character(d$region),
      row_key = as.character(d$row_key),
      n_nuclei = as.numeric(d$n_nuclei), total_umi = as.numeric(d$total_umi),
      leverage = as.numeric(lev),
      residual_rms_studentized = as.numeric(sqrt(colMeans(stud^2))),
      max_abs_studentized_residual = as.numeric(apply(abs(stud), 2L, max)),
      median_Cooks_D = as.numeric(apply(cook, 2L, stats::median)),
      max_Cooks_D = as.numeric(apply(cook, 2L, max)),
      fraction_genes_Cooks_gt_4_over_n = as.numeric(colMeans(cook > (4/n)))
    )
    resid_sample[[length(resid_sample) + 1L]] <- meta

    # Summary diagnostics by gene; report extremes, no binary outlier deletion.
    influence_gene[[length(influence_gene) + 1L]] <- data.table::data.table(
      threshold = k, analysis_celltype = ct,
      gene_symbol = rownames(expr),
      max_abs_studentized_residual = as.numeric(apply(abs(stud), 1L, max)),
      max_Cooks_D = as.numeric(apply(cook, 1L, max)),
      fraction_samples_Cooks_gt_4_over_n = as.numeric(rowMeans(cook > (4/n)))
    )

    # Paired technical covariates: normalized per cell type/threshold.
    d[, `:=`(log10_umi = base::log10(pmax(as.numeric(total_umi), 1)),
              log10_nuclei = base::log10(pmax(as.numeric(n_nuclei), 1)))]
    for (tech in TECH_COVARIATES) {
      tr <- stats::lm(stats::as.formula(paste0(tech, " ~ donor_label + region")),
                      data = as.data.frame(d))
      t0 <- stats::lm(stats::as.formula(paste0(tech, " ~ donor_label")),
                      data = as.data.frame(d))
      an <- stats::anova(t0, tr)
      p_region <- if (nrow(an) >= 2L) as.numeric(an$`Pr(>F)`[2]) else NA_real_
      tech_assoc[[length(tech_assoc) + 1L]] <- data.table::data.table(
        threshold = k, analysis_celltype = ct, covariate = tech,
        p_region_given_donor = p_region,
        median_by_HIP = as.numeric(stats::median(d[get("region") == "HIP", get(tech)])),
        median_by_ITG = as.numeric(stats::median(d[get("region") == "ITG", get(tech)])),
        median_by_LEC = as.numeric(stats::median(d[get("region") == "LEC", get(tech)])),
        median_by_MTG = as.numeric(stats::median(d[get("region") == "MTG", get(tech)])),
        interpretation = "Paired technical distribution check; not an AD effect"
      )
    }

    # Sensitivity estimates after continuous technical covariate adjustment.
    cov_variants <- list(DEPTH = "log10_umi", NUCLEI = "log10_nuclei",
                         BOTH = "log10_umi + log10_nuclei")
    for (variant in names(cov_variants)) {
      d2 <- data.table::copy(d)
      d2[, log10_umi := as.numeric(scale(log10_umi))]
      d2[, log10_nuclei := as.numeric(scale(log10_nuclei))]
      if (anyNA(d2$log10_umi) || anyNA(d2$log10_nuclei)) next
      des2 <- stats::model.matrix(
        stats::as.formula(paste("~ donor_label + region +", cov_variants[[variant]])),
        data = as.data.frame(d2)
      )
      qr2 <- qr(des2)
      if (qr2$rank < ncol(des2) || ncol(des2) > nrow(des2)-5L) {
        tech_sensitivity[[length(tech_sensitivity) + 1L]] <- data.table::data.table(
          threshold = k, analysis_celltype = ct, model = variant,
          status = "NOT_IDENTIFIABLE_OR_TOO_FEW_DF")
        next
      }
      ft2 <- limma::lmFit(expr, des2)
      b0 <- fit0$coefficients[, paste0("region", REGIONS[-1]), drop = FALSE]
      b1 <- ft2$coefficients[, paste0("region", REGIONS[-1]), drop = FALSE]
      tech_sensitivity[[length(tech_sensitivity) + 1L]] <- data.table::data.table(
        threshold = k, analysis_celltype = ct, model = variant,
        n_genes = length(tested), n_samples = nrow(d),
        partial_design_condition_number = as.numeric(kappa(des2)),
        mean_abs_logFC_shift = as.numeric(mean(abs(b1-b0))),
        median_abs_logFC_shift = as.numeric(stats::median(as.numeric(abs(b1-b0)))),
        direction_concordance = as.numeric(mean(sign(b0) == sign(b1))),
        Pearson_r = as.numeric(stats::cor(as.vector(b0), as.vector(b1))),
        status = "ESTIMABLE_EXPLORATORY_SENSITIVITY"
      )
    }

    # Leave out the 3 most influential donors by max Cook's D (MIN20 only).
    # Use fitted coefficients, not significance, as sensitivity endpoint.
    if (k == "MIN20") {
      donor_infl <- meta[, .(max_Cooks_D = max(max_Cooks_D)), by = donor_label]
      data.table::setorder(donor_infl, -max_Cooks_D)
      chosen <- head(donor_infl$donor_label, MAX_INFLUENTIAL_DONORS_PER_CELLTYPE)
      for (drop_donor in chosen) {
        keep_rows <- as.character(d$donor_label) != drop_donor
        dd <- droplevels(as.data.frame(d)[keep_rows, , drop = FALSE])
        des_drop <- stats::model.matrix(~ donor_label + region, data = dd)
        if (qr(des_drop)$rank < ncol(des_drop)) next
        est_drop <- limma::lmFit(expr[, keep_rows, drop = FALSE], des_drop)
        for (rcoef in paste0("region", REGIONS[-1L])) {
          original <- fit0$coefficients[, rcoef]
          revised <- est_drop$coefficients[, rcoef]
          lodo_list[[length(lodo_list) + 1L]] <- data.table::data.table(
            analysis_celltype = ct, excluded_donor = drop_donor,
            region_coefficient = rcoef,
            gene_symbol = rownames(expr), original_logFC = as.numeric(original),
            leave_one_donor_out_logFC = as.numeric(revised),
            abs_shift = as.numeric(abs(revised-original)),
            direction_preserved = sign(original) == sign(revised)
          )
        }
      }
    }
    logit("  Model finished: ", k, " | ", ct,
          " | genes=", length(tested), " | samples=", nrow(d))
    progress[[length(progress) + 1L]] <- data.table::data.table(
      threshold = k, analysis_celltype = ct, n_tested_genes = length(tested),
      n_model_rows = nrow(d), status = "SUCCESS")
    # Safe intermediate group-level output for diagnosing unexpected downstream
    # failures. These small RDS files are not used for automatic resume.
    checkpoint_name <- paste0("CHECKPOINT_", k, "_", sprintf("%02d", match(ct, PRIMARY)),
                              "_QC_MODEL.rds")
    saveRDS(list(threshold=k, celltype=ct, limma_omnibus=omni,
                 model_diagnostics=model_qc[[length(model_qc)]],
                 sample_diagnostics=meta),
            file.path(OUT, checkpoint_name), compress=TRUE)
  }
}

omni_refit <- put(refit_omni)
pair_refit <- put(refit_pair)
if (!nrow(omni_refit) || !nrow(pair_refit)) stop("No limma refits succeeded.")
omni_refit[, log_q_global := log_bh(log_p), by = threshold]
omni_refit[, log_q_within_celltype := log_bh(log_p),
             by = .(threshold, analysis_celltype)]
pair_refit[, log_q_global_by_contrast := log_bh(log_p),
             by = .(threshold, contrast)]
pair_refit[, log_q_within_celltype_contrast := log_bh(log_p),
             by = .(threshold, analysis_celltype, contrast)]
for (nm in c("omni_refit", "pair_refit")) {
  d <- get(nm)
  d[, `:=`(minus_log10_p = as.numeric(-log_p/base::log(10)),
            P_report = p_display(log_p))]
  if (nm == "omni_refit") {
    d[, `:=`(minus_log10_q_global = as.numeric(-log_q_global/base::log(10)),
              FDR_global_report = p_display(log_q_global))]
  } else {
    d[, `:=`(minus_log10_q_global_by_contrast = as.numeric(
       -log_q_global_by_contrast/base::log(10)),
       FDR_global_by_contrast_report = p_display(log_q_global_by_contrast))]
  }
  assign(nm, d)
}
savecsv(omni_refit, "04_RECOMPUTED_LIMMA_OMNIBUS_LOGTAIL_P_VALUES.csv")
savecsv(pair_refit, "05_RECOMPUTED_LIMMA_PAIRWISE_LOGTAIL_P_VALUES.csv")

# Validate re-computation against saved limma p where source p is nonzero.
reconcile <- list()
for (k in names(d24)) {
  for (family in c("omni", "pair")) {
    prior <- data.table::copy(d24[[k]][[family]])
    current <- if (family == "omni") omni_refit[threshold == k] else pair_refit[threshold == k]
    by_keys <- c("analysis_celltype", "gene_symbol")
    if (family == "pair") by_keys <- c(by_keys, "contrast")
    a <- merge(prior, current, by = by_keys, suffixes = c("_prior", "_refit"))
    if (!nrow(a)) next
    prior_p <- as.numeric(a[["P.Value_prior"]])
    nonzero <- prior_p > 0 & is.finite(prior_p)
    max_abs_log10 <- if (any(nonzero)) {
      max(abs(base::log10(prior_p[nonzero]) - a$log_p[nonzero]/base::log(10)), na.rm = TRUE)
    } else NA_real_
    reconcile[[length(reconcile)+1L]] <- data.table::data.table(
      threshold = k, family = family, prior_rows = nrow(prior),
      refit_rows = nrow(current), joined_rows = nrow(a),
      prior_zero_P = sum(prior_p == 0, na.rm = TRUE),
      nonzero_P_comparison_n = sum(nonzero),
      max_abs_log10_P_difference = max_abs_log10,
      reproduced_nonzero_p = is.finite(max_abs_log10) && max_abs_log10 < 0.03
    )
  }
}
rec <- put(reconcile)
savecsv(rec, "06_REFIT_VERSUS_FROZEN_LIMMA_P_RECONCILIATION.csv")
if (any(rec$joined_rows != rec$prior_rows) ||
    any(rec$reproduced_nonzero_p == FALSE, na.rm = TRUE)) {
  flag("Limma refit differs from frozen Stage 4.2.4 outputs; inspect reconciliation.")
}

# Friedman p = 0: reconstruct asymptotic chi-square tail from saved statistic.
fried_log <- list()
for (k in names(d24)) {
  fr <- data.table::copy(d24[[k]]$fried)
  if (!all(c("statistic", "df", "PValue") %in% names(fr))) next
  fr[, log_p_chisq := stats::pchisq(
    as.numeric(statistic), df = as.numeric(df),
    lower.tail = FALSE, log.p = TRUE)]
  fr[, `:=`(threshold = k,
            minus_log10_p_chisq = -log_p_chisq/base::log(10),
            P_chisq_report = p_display(log_p_chisq),
            log_q_chisq = log_bh(log_p_chisq),
            method_note = "ASYMPTOTIC_CHISQUARE_FROM_FROZEN_FRIEDMAN_STATISTIC")]
  fr[, FDR_chisq_report := p_display(log_q_chisq)]
  fried_log[[length(fried_log)+1L]] <- fr
}
if (length(fried_log)) savecsv(put(fried_log), "07_FRIEDMAN_ASYMPTOTIC_LOGTAIL_P_Q.csv")

# Do not invent edgeR p from incomplete QL F test degrees of freedom.
if (!is.null(edge23)) {
  edge_zero <- edge23[PValue == 0 | FDR_global_by_contrast == 0,
                      .(analysis_celltype, gene_symbol, contrast,
                        F, PValue, FDR_global_by_contrast)]
  if (nrow(edge_zero)) {
    edge_zero[, resolution := "NOT_RECOVERABLE_EXACTLY_FROM_SUMMARY; needs full edgeR model degrees of freedom"]
  }
  savecsv(edge_zero, "08_EDGER_ZERO_P_REQUIRING_MODEL_OBJECT.csv")
}

savecsv(put(model_qc), "09_DESIGN_RANK_RESIDUAL_DF_DIAGNOSTICS.csv")
savecsv(put(resid_sample), "10_SAMPLE_RESIDUAL_LEVERAGE_COOKS_DIAGNOSTICS.csv")
savecsv(put(influence_gene), "11_GENE_LEVEL_RESIDUAL_COOKS_DIAGNOSTICS.csv")
savecsv(put(lodo_list), "12_LEAVE_ONE_DONOR_OUT_EFFECT_SENSITIVITY.csv")
savecsv(put(tech_assoc), "13_PAIRED_REGION_SEQUENCING_DEPTH_AND_NUCLEI_QC.csv")
savecsv(put(tech_sensitivity), "14_CONTINUOUS_TECHNICAL_COVARIATE_EFFECT_SENSITIVITY.csv")
savecsv(put(progress), "15_MODEL_REANALYSIS_PROGRESS.csv")

# ------------------- 4. Library-level technical metadata ---------------------
logit("4/6: library metadata and design identifiability.")
lib <- readcsv(ABC_ROOT, "library.csv", required = FALSE)
lib_audit <- list()
lib_design <- list()
if (is.null(lib)) {
  flag("ABC library.csv not found; run/chemistry metadata cannot be assessed.")
  savecsv(data.table::data.table(status = "LIBRARY_CSV_ABSENT"),
          "16_LIBRARY_METADATA_AVAILABILITY.csv")
} else {
  wanted <- c("library_method", "enrichment_population", "cell_specimen_type",
              "barcoded_cell_sample_label")
  fields <- intersect(wanted, names(lib))
  savecsv(data.table::data.table(field = names(lib)),
          "16_LIBRARY_METADATA_AVAILABILITY.csv")
  needed <- c("donor_label", "region_of_interest_label", "library_label")
  if (!all(needed %in% names(lib))) {
    flag("ABC library.csv lacks donor/region/library link; batch audit incomplete.")
  } else {
    pairlib <- unique(lib[get("region_of_interest_label") %in% REGIONS])
    for (field in fields) {
      v <- as.character(pairlib[[field]])
      if (field == "barcoded_cell_sample_label") {
        # These are sample IDs, not run batch identifiers; do not include as
        # adjustable covariates.
        lib_audit[[length(lib_audit)+1L]] <- data.table::data.table(
          variable = field, region = "ALL", category = "IDENTIFIER_NOT_BATCH",
          n_libraries = data.table::uniqueN(pairlib$library_label),
          annotation = "Not a verified shared batch field")
        next
      }
      tab <- pairlib[, .(n_libraries = as.integer(.N),
                          n_donors = as.integer(data.table::uniqueN(donor_label))),
                     by = .(region = region_of_interest_label,
                            category = as.character(get(field)))]
      tab[, variable := field]
      lib_audit[[length(lib_audit)+1L]] <- tab
      # Collapse to unique donor-region categories (multi-libraries may differ)
      paircats <- pairlib[, .(values = paste(sort(unique(as.character(get(field)))),
                                              collapse = " ; ")),
                          by = .(donor_label, region_of_interest_label)]
      names(paircats)[names(paircats)=="region_of_interest_label"] <- "region"
      for (k in names(THRESHOLDS)) {
        dd <- if (k == "MIN20") log20 else log50
        ct_first <- PRIMARY[1]
        d <- build_pair(dd, ct_first, THRESHOLDS[[k]])
        # paired donor-region keys; no pseudoreplicated library row fitting
        a <- merge(unique(d[, .(donor_label = as.character(donor_label),
                                  region = as.character(region))]),
                   paircats, by = c("donor_label", "region"), all.x = TRUE)
        if (!nrow(a)) next
        a[, `:=`(donor_label = factor(donor_label),
                  region = factor(region, levels = REGIONS),
                  values = factor(values))]
        base_design <- stats::model.matrix(~ donor_label + region, data = a)
        identifiable <- FALSE
        reason <- "UNAVAILABLE_OR_CONSTANT"
        if (!anyNA(a$values) && data.table::uniqueN(a$values) > 1L) {
          augmented <- stats::model.matrix(~ donor_label + region + values, data = a)
          gain <- qr(augmented)$rank - qr(base_design)$rank
          identifiable <- gain > 0
          reason <- if (identifiable) "RANK_INCREASES; exploratory candidate" else
                    "COMPLETE_CONFOUNDING_WITH_DONOR_AND_REGION"
        }
        lib_design[[length(lib_design)+1L]] <- data.table::data.table(
          threshold = k, variable = field, n_donor_region = nrow(a),
          n_levels = data.table::uniqueN(a$values), identifiable = identifiable,
          interpretation = reason)
      }
    }
  }
}
if (length(lib_audit)) savecsv(put(lib_audit), "17_LIBRARY_FACTORS_BY_REGION_DESCRIPTIVE.csv")
if (length(lib_design)) savecsv(put(lib_design), "18_LIBRARY_FACTOR_MODEL_IDENTIFIABILITY.csv")

# ------------------- 5. Figures + QC editorial decision ----------------------
logit("5/6: QC visualizations and summary decision.")
plot_save <- function(p, stem, w = 11, h = 7) {
  tryCatch({
    ggplot2::ggsave(file.path(OUT, paste0(stem, ".pdf")), p,
                    width = w, height = h, units = "in", device = "pdf")
    ggplot2::ggsave(file.path(OUT, paste0(stem, ".png")), p,
                    width = w, height = h, units = "in", dpi = 300)
    ggplot2::ggsave(file.path(OUT, paste0(stem, ".tiff")), p,
                    width = w, height = h, units = "in", dpi = 600,
                    compression = "lzw")
  }, error = function(e) flag(paste("Figure export failed:", stem, conditionMessage(e))))
}

plot_theme <- ggplot2::theme_bw(base_size = 10) + ggplot2::theme(
  panel.grid.minor = ggplot2::element_blank(),
  strip.background = ggplot2::element_rect(fill = "#F0F3F7"),
  strip.text = ggplot2::element_text(face = "bold"),
  plot.title = ggplot2::element_text(face = "bold", size = 13),
  legend.position = "bottom")

qc_s <- put(resid_sample)
if (nrow(qc_s)) {
  p1 <- ggplot2::ggplot(qc_s, ggplot2::aes(x = base::log10(total_umi),
                                               y = max_abs_studentized_residual,
                                               colour = region)) +
    ggplot2::geom_point(alpha = 0.7, size = 1.35) +
    ggplot2::geom_hline(yintercept = 3, linetype = 2, colour = "#777777") +
    ggplot2::facet_grid(threshold ~ analysis_celltype, scales = "free_x") +
    ggplot2::labs(title = "Residual extremes versus transcriptomic library depth",
                  subtitle = "Paired limma fixed-donor design; threshold at |r| = 3 is diagnostic only",
                  x = "log10 total pseudobulk UMI", y = "Maximum absolute studentized residual") +
    plot_theme + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 40, hjust = 1))
  plot_save(p1, "FigureS4D_Residuals_vs_Sequencing_Depth", 16, 7)
}

if (nrow(qc_s)) {
  depths <- data.table::copy(qc_s)
  depths[, log10_umi := base::log10(total_umi)]
  p2 <- ggplot2::ggplot(depths, ggplot2::aes(x = region, y = log10_umi, fill = region)) +
    ggplot2::geom_boxplot(alpha = 0.8, outlier.shape = NA) +
    ggplot2::geom_point(position = ggplot2::position_jitter(width = 0.14),
                        size = 0.7, alpha = 0.38) +
    ggplot2::facet_grid(threshold ~ analysis_celltype) +
    ggplot2::labs(title = "Pseudobulk UMI depth by brain region and cell type",
                  subtitle = "Technical distribution audit, not an inferred biological effect",
                  x = "Brain region", y = "log10 full-transcriptome UMI") +
    plot_theme + ggplot2::theme(legend.position = "none")
  plot_save(p2, "FigureS4E_UMI_Technical_Distribution", 16, 7)
}

tech <- put(tech_sensitivity)
if (nrow(tech) && "status" %in% names(tech)) {
  ok <- tech[status == "ESTIMABLE_EXPLORATORY_SENSITIVITY"]
  # These are review thresholds, NOT hypothesis tests and not exclusion rules.
  if (nrow(ok) && any(ok$direction_concordance < 0.90 |
                      ok$median_abs_logFC_shift > 0.25, na.rm = TRUE)) {
    flag("Exploratory adjustment for technical covariates materially changes some regional effects; review Table 14.")
  }
  if (nrow(ok)) {
    p3 <- ggplot2::ggplot(ok, ggplot2::aes(x = model,
                                            y = median_abs_logFC_shift,
                                            fill = model)) +
      ggplot2::geom_col(width = 0.72) +
      ggplot2::facet_grid(threshold ~ analysis_celltype) +
      ggplot2::labs(title = "Sensitivity of regional estimates to technical covariates",
                    subtitle = "Median absolute change in region-vs-HIP effect; not a batch correction",
                    x = NULL, y = "Median absolute log2FC shift") +
      plot_theme + ggplot2::theme(legend.position = "none")
    plot_save(p3, "FigureS4F_Technical_Adjustment_Effect_Sensitivity", 16, 7)
  }
}

# Frozen method concordance figure, labeled as cross-method rather than cohort.
concord <- readcsv(SRC24, "13_EDGER_LIMMA_PAIRWISE_GENELEVEL_CONCORDANCE.csv", required = FALSE)
if (!is.null(concord) && all(c("logFC_edgeR", "logFC_limma", "contrast", "threshold") %in% names(concord))) {
  concord[, threshold := factor(threshold, levels = c("MIN20", "MIN50"))]
  p4 <- ggplot2::ggplot(concord, ggplot2::aes(x = logFC_edgeR,
                                                 y = logFC_limma,
                                                 colour = analysis_celltype)) +
    ggplot2::geom_abline(slope = 1, intercept = 0, linetype = 2,
                         colour = "grey55", linewidth = 0.4) +
    ggplot2::geom_point(alpha = 0.48, size = 0.75) +
    ggplot2::facet_grid(threshold ~ contrast, scales = "free") +
    ggplot2::labs(title = "Cross-method effect-size concordance",
                  subtitle = "edgeR versus limma on the same donors; not external replication",
                  x = "edgeR regional log2FC", y = "limma regional log2FC",
                  colour = "Cell population") + plot_theme
  plot_save(p4, "Figure4C_CrossMethod_Effect_Concordance_QC", 16, 7)
}

# Show threshold-specific proportions of gene tests supported by the methods.
summary_q <- list()
for (k in names(d24)) {
  o <- d24[[k]]$omni
  f <- d24[[k]]$fried
  summary_q[[length(summary_q)+1L]] <- data.table::data.table(
    threshold = k,
    method = c("limma", "Friedman"),
    n_tested = c(nrow(o), nrow(f)),
    n_FDR_below_005 = c(sum(o$FDR_global < 0.05, na.rm = TRUE),
                        sum(f$FDR_global < 0.05, na.rm = TRUE))
  )
}
method_summary <- put(summary_q)
savecsv(method_summary, "19_THRESHOLD_METHOD_HIT_SUMMARY.csv")
if (nrow(method_summary)) {
  method_summary[, pct := 100*n_FDR_below_005/n_tested]
  p5 <- ggplot2::ggplot(method_summary, ggplot2::aes(x = method, y = pct,
                                                       fill = threshold)) +
    ggplot2::geom_col(position = ggplot2::position_dodge(width = .7), width = .64) +
    ggplot2::geom_text(ggplot2::aes(label = paste0(n_FDR_below_005, "/", n_tested)),
                       position = ggplot2::position_dodge(width = .7),
                       vjust = -0.25, size = 3.5) +
    ggplot2::coord_cartesian(ylim = c(0, 110)) +
    ggplot2::labs(title = "Omnibus regional signals under two nuclei thresholds",
                  subtitle = "Descriptive fraction of matched gene-cell-type tests passing global FDR < 0.05",
                  x = NULL, y = "% gene-celltype tests") + plot_theme
  plot_save(p5, "FigureS4B_Omnibus_Threshold_Method_Summary", 8, 5)
}

# Verify prior nonparametric test column structure; output actual counts.
np <- list()
for (k in names(d24)) {
  d <- d24[[k]]$fried
  np[[length(np)+1L]] <- d[, .(
    n_tested = .N,
    n_FDR_significant = sum(FDR_global < 0.05, na.rm = TRUE),
    n_zero_P_in_export = sum(PValue == 0, na.rm = TRUE)),
    by = .(analysis_celltype)][, threshold := k]
}
np_df <- put(np)
savecsv(np_df, "20_FRIEDMAN_NONPARAMETRIC_THRESHOLD_SUMMARY.csv")
if (nrow(np_df)) {
  p6 <- ggplot2::ggplot(np_df, ggplot2::aes(x = analysis_celltype,
                                               y = n_FDR_significant,
                                               fill = threshold)) +
    ggplot2::geom_col(position = "dodge", width = 0.65) +
    ggplot2::facet_grid(. ~ threshold) +
    ggplot2::coord_flip() +
    ggplot2::labs(title = "Paired nonparametric sensitivity across cell populations",
                  subtitle = "Friedman omnibus FDR-significant tests for MIN20 and MIN50",
                  x = NULL, y = "Number of FDR-significant genes") + plot_theme
  plot_save(p6, "FigureS4C_Friedman_Sensitivity_by_Celltype", 12, 5)
}

# Important: no 'PASS' claim for absent batch ID or unidentifiable factors.
n_issues <- length(flags)
report <- c(
  "RESULT 4 | STAGE 4.2.4.1 — FINAL STATISTICAL QC & TECHNICAL CONFOUNDING AUDIT",
  paste0("Run date: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  "",
  "DATA AND COMPOSITION:",
  paste0("MIN20 source rows: ", nrow(log20)),
  paste0("MIN20 six primary cell-type rows: ", nrow(log20[analysis_celltype %in% PRIMARY])),
  paste0("MIN20 exploratory population rows: ", nrow(log20[!analysis_celltype %in% PRIMARY])),
  paste0("MIN50 source rows: ", nrow(log50)),
  paste0("Frozen target genes: ", length(GENES)),
  "",
  "MODEL VALIDATION:",
  "limma donor fixed effects + region; refit using same gene universe and eBayes settings.",
  "Residuals, leverage and Cook's D are calculated from the unmoderated OLS fit.",
  "LODO excludes up to three donors with the largest Cook's D in each cell type.",
  "LODO probes effect-size influence and is NOT a separate validation cohort.",
  "",
  "P-VALUE REPORTING:",
  "The log-tail survival probability of the moderated F/t statistics is recalculated.",
  "Benjamini-Hochberg q-values are recalculated in log space within frozen test families.",
  "Report '<1e-300' when necessary; never assert P = 0.",
  "Friedman p reconstruction uses an asymptotic chi-squared tail of the saved statistic.",
  "edgeR QL p-values cannot be exactly reconstructed from the supplied summary alone.",
  "",
  "TECHNICAL CONFOUNDING LIMITS:",
  "log10 pseudobulk depth and nuclei count are checked within donor and cell population.",
  "Technical-covariate adjustment is a sensitivity analysis, not definitive correction.",
  "Library method/enrichment annotations are audited if library.csv is available.",
  "Library_label/barcoded_cell_sample_label are IDs, NOT verified sequencing batch IDs.",
  "Without a shared run/chemistry/batch variable linked to pseudobulk samples,",
  "complete technical batch-confounding exclusion is NOT possible.",
  "The donor fixed-effect model absorbs donor-level age, sex, PMI and pathology.",
  "",
  paste0("Review flags: ", n_issues),
  if (length(flags)) paste0("- ", flags) else "- No source, design or refit discrepancy flagged.",
  "",
  "DECISION: CONDITIONAL. Do not freeze as technical-batch-validated unless",
  "true batch provenance is established or the limitation is explicitly stated.",
  "NAD-associated transcript expression is NOT direct NAD+/NADP(H) measurement."
)
writeLines(report, file.path(OUT, "21_STAGE4_2_4_1_QC_REPORT.txt"), useBytes = TRUE)
savecsv(data.table::data.table(
  decision = if (n_issues == 0) "PROVISIONALLY_ACCEPTABLE_AFTER_MANUAL_REVIEW" else "REVIEW_REQUIRED",
  n_review_flags = n_issues,
  batch_provenance_status = "NOT_ESTABLISHED_FROM_AVAILABLE_SAMPLE_METADATA",
  next_stage = "Review QC tables and actual batch provenance before freezing 4.2.4"
), "22_FINAL_QC_DECISION.csv")

# ------------------- 6. Reproducibility --------------------------------------
logit("6/6: writing logs and sessionInfo.")
writeLines(LOG, file.path(OUT, "23_EXECUTION_LOG.txt"), useBytes = TRUE)
capture.output(sessionInfo(), file = file.path(OUT, "24_R_SESSION_INFO.txt"))
logit("Stage 4.2.4.1 finished. Decision written to 22_FINAL_QC_DECISION.csv")
cat("\nOutput: ", OUT, "\n", sep = "")
###############################################################################
# END
###############################################################################
