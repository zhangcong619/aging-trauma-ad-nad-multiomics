###############################################################################
# RESULT 4 | STAGE 4.2.4 v1.0
# Independent statistical validation of cell-type-specific, brain-region
# NAD-associated expression remodeling.
#
# PURPOSE
#   Independently re-test the four-region paired effects reported in Stage
#   4.2.3 using donor-level log2CPM and limma empirical-Bayes linear models;
#   add distribution-free paired sensitivity analyses; and quantify agreement
#   with the original edgeR quasi-likelihood results.
#
# IMPORTANT DESIGN NOTES
#   1. This is an independent statistical-method validation, NOT an
#      independent-cohort replication. It uses the same ABC Atlas donors.
#   2. The primary cohort is the Stage 4.2.2 four-region complete-case set
#      with >=20 nuclei per donor x cell type x region.
#   3. >=50 nuclei is a prespecified sensitivity analysis. Donor counts may
#      differ by cell type and must be reported as observed.
#   4. The Stage 4.2.2 log2CPM values were calculated using full-transcriptome
#      total_umi and a 0.5 pseudocount. No TMM normalization is re-estimated
#      from the 59-gene target panel.
#   5. The limma model includes donor fixed effects and region effects.
#   6. Friedman and paired Wilcoxon tests are sensitivity analyses, not
#      substitutes for the primary paired limma model.
#   7. Expression changes do not directly measure NAD+ concentration,
#      NAD+/NADH ratio, enzyme activity, or metabolic flux.
###############################################################################

options(stringsAsFactors = FALSE, scipen = 999)

# ------------------------------- USER SETTINGS -------------------------------
BASE_DIR <- "@AD8_ROOT@/Result4_CellType_BrainRegion_Contextualization"

INPUT_DIR <- file.path(
  BASE_DIR,
  "Stage4_2_2_DonorLevel_Pseudobulk_NAD_Network_v1_0"
)

RESULT423_DIR <- file.path(
  BASE_DIR,
  "Stage4_2_3_CellTypeSpecific_NAD_Network_AD_Pathology_v1_0"
)

OUT_DIR <- file.path(
  BASE_DIR,
  "Stage4_2_4_Independent_Statistical_Validation_v1_0"
)

REGIONS <- c("HIP", "ITG", "LEC", "MTG")
THRESHOLDS <- c("MIN20", "MIN50")
MIN_NUCLEI <- c(MIN20 = 20L, MIN50 = 50L)

PRIMARY_CELLTYPES <- c(
  "Astrocyte",
  "Immune subclass (Micro-PVM-containing taxonomy)",
  "Oligodendrocyte",
  "OPC",
  "Neuronal: Glutamatergic",
  "Neuronal: GABAergic"
)

# ------------------------------- INITIALIZE ----------------------------------
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
LOG <- character(0)

log_msg <- function(...) {
  msg <- paste0(
    format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " | ",
    paste(..., collapse = "")
  )
  LOG <<- c(LOG, msg)
  cat(msg, "\n")
}

write_csv <- function(x, filename) {
  data.table::fwrite(
    data.table::as.data.table(x),
    file.path(OUT_DIR, filename),
    na = "",
    bom = TRUE
  )
}

stop_with_log <- function(...) {
  msg <- paste0(..., collapse = "")
  log_msg("STOP: ", msg)
  writeLines(LOG, file.path(OUT_DIR, "99_STAGE4_2_4_STOP_REPORT.txt"),
             useBytes = TRUE)
  stop(msg, call. = FALSE)
}

required_packages <- c("data.table", "limma", "ggplot2")
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages)) {
  stop(
    "Missing required R package(s): ", paste(missing_packages, collapse = ", "),
    "\nInstall with: install.packages('data.table'); ",
    "BiocManager::install('limma'); install.packages('ggplot2')"
  )
}

# ------------------------------- INPUT AUDIT ---------------------------------
if (!dir.exists(INPUT_DIR)) stop_with_log("Stage 4.2.2 input directory not found: ", INPUT_DIR)
if (!dir.exists(RESULT423_DIR)) stop_with_log("Stage 4.2.3 result directory not found: ", RESULT423_DIR)

required_input_files <- c(
  "03_COMMON_NAD_GENE_PANEL_ACROSS_FOUR_REGIONS.csv",
  "09_PSEUDOBULK_LOG2CPM_4REGION_COMPLETE_MIN20.csv",
  "11_PSEUDOBULK_LOG2CPM_4REGION_COMPLETE_MIN50.csv"
)
required_423_files <- c(
  "05_REGION_OMNIBUS_EDGER_MIN20.csv",
  "06_REGION_PAIRWISE_EDGER_MIN20.csv",
  "08_REGION_OMNIBUS_EDGER_MIN50_SENSITIVITY.csv",
  "09_REGION_PAIRWISE_EDGER_MIN50_SENSITIVITY.csv"
)
missing_input <- required_input_files[!file.exists(file.path(INPUT_DIR, required_input_files))]
missing_423 <- required_423_files[!file.exists(file.path(RESULT423_DIR, required_423_files))]
if (length(missing_input)) {
  stop_with_log(
    "Required Stage 4.2.2 file(s) missing. Reuse the existing Stage 4.2.2 output; ",
    "do not rerun H5AD extraction unless these files are genuinely absent:\n",
    paste(missing_input, collapse = "\n")
  )
}
if (length(missing_423)) {
  stop_with_log(
    "Required Stage 4.2.3 edgeR comparison file(s) missing:\n",
    paste(missing_423, collapse = "\n"),
    "\nConfirm that Stage 4.2.3 completed successfully."
  )
}

fread_input <- function(path) {
  data.table::fread(path, showProgress = FALSE, data.table = TRUE,
                    check.names = FALSE, encoding = "UTF-8")
}

common_gene_dt <- fread_input(file.path(INPUT_DIR, required_input_files[1]))
if (!all(c("gene_symbol", "module") %in% names(common_gene_dt))) {
  stop_with_log("Common gene panel file must contain gene_symbol and module.")
}
GENES <- unique(as.character(common_gene_dt$gene_symbol))
if (length(GENES) < 5L || anyNA(GENES) || any(!nzchar(GENES))) {
  stop_with_log("Invalid common gene panel in Stage 4.2.2.")
}

log_min20 <- fread_input(file.path(INPUT_DIR, required_input_files[2]))
log_min50 <- fread_input(file.path(INPUT_DIR, required_input_files[3]))

edgeR_omni_min20 <- fread_input(file.path(RESULT423_DIR, required_423_files[1]))
edgeR_pair_min20 <- fread_input(file.path(RESULT423_DIR, required_423_files[2]))
edgeR_omni_min50 <- fread_input(file.path(RESULT423_DIR, required_423_files[3]))
edgeR_pair_min50 <- fread_input(file.path(RESULT423_DIR, required_423_files[4]))

required_meta <- c("donor_label", "analysis_celltype", "region", "n_nuclei")
for (nm in c("log_min20", "log_min50")) {
  obj <- get(nm)
  missing_meta <- setdiff(required_meta, names(obj))
  missing_genes <- setdiff(GENES, names(obj))
  if (length(missing_meta) || length(missing_genes)) {
    stop_with_log(
      nm, " is missing required columns. Metadata missing: ",
      paste(missing_meta, collapse = ", "),
      "; genes missing: ", paste(missing_genes, collapse = ", ")
    )
  }
}

for (nm in c("edgeR_omni_min20", "edgeR_pair_min20",
             "edgeR_omni_min50", "edgeR_pair_min50")) {
  obj <- get(nm)
  needed <- c("gene_symbol", "analysis_celltype", "PValue")
  if (grepl("pair", nm)) needed <- c(needed, "contrast", "logFC", "FDR_global_by_contrast")
  if (grepl("omni", nm)) needed <- c(needed, "FDR_global", "F")
  miss <- setdiff(needed, names(obj))
  if (length(miss)) stop_with_log(nm, " missing columns: ", paste(miss, collapse = ", "))
}

# Validate expression values and normalize key metadata types.
for (g in GENES) {
  log_min20[, (g) := as.numeric(get(g))]
  log_min50[, (g) := as.numeric(get(g))]
}
if (any(!is.finite(unlist(log_min20[, ..GENES], use.names = FALSE)))) {
  stop_with_log("Non-finite values found in MIN20 log2CPM input.")
}
if (any(!is.finite(unlist(log_min50[, ..GENES], use.names = FALSE)))) {
  stop_with_log("Non-finite values found in MIN50 log2CPM input.")
}

input_audit <- data.table::data.table(
  item = c(
    "Stage 4.2.2 input directory",
    "Stage 4.2.3 comparison directory",
    "Common genes in Stage 4.2.2",
    "MIN20 log2CPM rows",
    "MIN50 log2CPM rows",
    "MIN20 unique donors",
    "MIN50 unique donors",
    "Regions represented in MIN20",
    "Regions represented in MIN50",
    "Primary cell types specified",
    "Validation model"
  ),
  value = c(
    INPUT_DIR,
    RESULT423_DIR,
    length(GENES),
    nrow(log_min20),
    nrow(log_min50),
    data.table::uniqueN(log_min20$donor_label),
    data.table::uniqueN(log_min50$donor_label),
    paste(sort(unique(log_min20$region)), collapse = ";"),
    paste(sort(unique(log_min50$region)), collapse = ";"),
    length(PRIMARY_CELLTYPES),
    "limma donor-fixed-effect model on Stage 4.2.2 log2CPM"
  )
)
write_csv(input_audit, "00_STAGE4_2_4_INPUT_AUDIT.csv")

log_msg("Stage 4.2.2 input: ", INPUT_DIR)
log_msg("Stage 4.2.3 comparison source: ", RESULT423_DIR)
log_msg("Common genes: ", length(GENES))
log_msg("MIN20 log2CPM rows: ", nrow(log_min20))
log_msg("MIN50 log2CPM rows: ", nrow(log_min50))
log_msg("No H5AD matrices will be reopened or reprocessed.")

# -------------------------- HELPER: PAIRED DATA -------------------------------
prepare_paired_data <- function(input_dt, celltype, threshold_label) {
  min_n <- unname(MIN_NUCLEI[threshold_label])
  d <- data.table::copy(input_dt)
  d <- d[get("analysis_celltype") == celltype]
  d <- d[get("region") %in% REGIONS]
  d[, n_nuclei_num := suppressWarnings(as.numeric(n_nuclei))]
  d <- d[is.finite(n_nuclei_num) & n_nuclei_num >= min_n]
  d[, donor_label := as.character(donor_label)]
  d[, region := as.character(region)]

  if (anyDuplicated(d[, .(donor_label, region)])) {
    stop("Duplicate donor-region row in ", threshold_label, " / ", celltype)
  }

  donor_coverage <- d[, .(
    n_rows = .N,
    n_regions = data.table::uniqueN(region)
  ), by = donor_label]
  eligible <- donor_coverage[n_rows == 4L & n_regions == 4L, donor_label]
  d <- d[donor_label %in% eligible]

  if (!nrow(d)) return(list(data = d, n_donors = 0L))
  d[, region := factor(region, levels = REGIONS)]
  d[, donor_label := factor(donor_label)]
  data.table::setorder(d, donor_label, region)

  n_donors <- data.table::uniqueN(d$donor_label)
  if (nrow(d) != n_donors * length(REGIONS)) {
    stop("Paired data are not balanced after filtering: ", threshold_label,
         " / ", celltype)
  }
  list(data = d, n_donors = n_donors)
}

# ------------------------ PRIMARY LIMMA ANALYSIS ------------------------------
run_limma_validation <- function(input_dt, edgeR_omni, threshold_label) {
  omni_list <- list()
  pair_list <- list()
  diag_list <- list()

  for (ct in PRIMARY_CELLTYPES) {
    log_msg("Limma model: ", threshold_label, " / ", ct)
    prep <- tryCatch(
      prepare_paired_data(input_dt, ct, threshold_label),
      error = function(e) e
    )
    if (inherits(prep, "error")) {
      diag_list[[length(diag_list) + 1L]] <- data.table::data.table(
        threshold = threshold_label, analysis_celltype = ct,
        n_donors = NA_integer_, n_samples = NA_integer_,
        status = paste0("DATA_ERROR: ", conditionMessage(prep))
      )
      next
    }
    d <- prep$data
    n_donors <- prep$n_donors
    if (n_donors < 10L) {
      diag_list[[length(diag_list) + 1L]] <- data.table::data.table(
        threshold = threshold_label, analysis_celltype = ct,
        n_donors = n_donors, n_samples = nrow(d),
        status = "SKIPPED_LT10_COMPLETE_DONORS"
      )
      next
    }

    # Use exactly the gene universe retained by the corresponding Stage 4.2.3
    # edgeR filterByExpr model, so the method comparison uses matched tests.
    tested <- unique(as.character(edgeR_omni[
      get("analysis_celltype") == ct, gene_symbol
    ]))
    genes_ct <- intersect(GENES, tested)
    if (length(genes_ct) < 5L) {
      diag_list[[length(diag_list) + 1L]] <- data.table::data.table(
        threshold = threshold_label, analysis_celltype = ct,
        n_donors = n_donors, n_samples = nrow(d),
        n_genes_tested = length(genes_ct),
        status = "SKIPPED_LT5_MATCHED_GENES"
      )
      next
    }

    expr <- t(as.matrix(d[, ..genes_ct]))
    storage.mode(expr) <- "double"
    if (any(!is.finite(expr))) {
      diag_list[[length(diag_list) + 1L]] <- data.table::data.table(
        threshold = threshold_label, analysis_celltype = ct,
        n_donors = n_donors, n_samples = nrow(d),
        n_genes_tested = length(genes_ct),
        status = "SKIPPED_NONFINITE_EXPRESSION"
      )
      next
    }

    design <- stats::model.matrix(
      ~ donor_label + region,
      data = as.data.frame(d)
    )
    if (qr(design)$rank < ncol(design)) {
      diag_list[[length(diag_list) + 1L]] <- data.table::data.table(
        threshold = threshold_label, analysis_celltype = ct,
        n_donors = n_donors, n_samples = nrow(d),
        n_genes_tested = length(genes_ct),
        status = "SKIPPED_RANK_DEFICIENT_DESIGN"
      )
      next
    }

    region_coef_names <- paste0("region", REGIONS[-1])
    region_coef <- match(region_coef_names, colnames(design))
    if (anyNA(region_coef) || length(region_coef) != 3L) {
      diag_list[[length(diag_list) + 1L]] <- data.table::data.table(
        threshold = threshold_label, analysis_celltype = ct,
        n_donors = n_donors, n_samples = nrow(d),
        n_genes_tested = length(genes_ct),
        status = "SKIPPED_REGION_COEFFICIENT_MISMATCH"
      )
      next
    }

    fit0 <- tryCatch(limma::lmFit(expr, design), error = function(e) e)
    if (inherits(fit0, "error")) {
      diag_list[[length(diag_list) + 1L]] <- data.table::data.table(
        threshold = threshold_label, analysis_celltype = ct,
        n_donors = n_donors, n_samples = nrow(d),
        n_genes_tested = length(genes_ct),
        status = paste0("LMFIT_ERROR: ", conditionMessage(fit0))
      )
      next
    }

    fit_eb <- tryCatch(
      limma::eBayes(fit0, trend = TRUE, robust = TRUE),
      error = function(e) e
    )
    if (inherits(fit_eb, "error")) {
      diag_list[[length(diag_list) + 1L]] <- data.table::data.table(
        threshold = threshold_label, analysis_celltype = ct,
        n_donors = n_donors, n_samples = nrow(d),
        n_genes_tested = length(genes_ct),
        status = paste0("EBAYES_ERROR: ", conditionMessage(fit_eb))
      )
      next
    }

    # Three-degree-of-freedom moderated F-test for any regional effect.
    omni <- tryCatch(
      limma::topTable(
        fit_eb, coef = region_coef, number = Inf,
        sort.by = "F", adjust.method = "none"
      ),
      error = function(e) e
    )
    if (inherits(omni, "error")) {
      diag_list[[length(diag_list) + 1L]] <- data.table::data.table(
        threshold = threshold_label, analysis_celltype = ct,
        n_donors = n_donors, n_samples = nrow(d),
        n_genes_tested = length(genes_ct),
        status = paste0("OMNIBUS_ERROR: ", conditionMessage(omni))
      )
      next
    }
    omni_dt <- data.table::as.data.table(omni, keep.rownames = "gene_symbol")
    if (!"P.Value" %in% names(omni_dt)) {
      diag_list[[length(diag_list) + 1L]] <- data.table::data.table(
        threshold = threshold_label, analysis_celltype = ct,
        n_donors = n_donors, n_samples = nrow(d),
        n_genes_tested = length(genes_ct),
        status = "OMNIBUS_OUTPUT_MISSING_PVALUE"
      )
      next
    }
    omni_dt[, `:=`(
      threshold = threshold_label,
      analysis_celltype = ct,
      n_donors = n_donors,
      n_samples = nrow(d),
      n_genes_tested = length(genes_ct)
    )]
    omni_list[[length(omni_list) + 1L]] <- omni_dt

    # Six prespecified pairwise region contrasts, all oriented first minus second.
    cm <- limma::makeContrasts(
      ITG_vs_HIP = regionITG,
      LEC_vs_HIP = regionLEC,
      MTG_vs_HIP = regionMTG,
      ITG_vs_LEC = regionITG - regionLEC,
      ITG_vs_MTG = regionITG - regionMTG,
      LEC_vs_MTG = regionLEC - regionMTG,
      levels = design
    )
    fit_c <- tryCatch(limma::contrasts.fit(fit0, cm), error = function(e) e)
    if (inherits(fit_c, "error")) {
      diag_list[[length(diag_list) + 1L]] <- data.table::data.table(
        threshold = threshold_label, analysis_celltype = ct,
        n_donors = n_donors, n_samples = nrow(d),
        n_genes_tested = length(genes_ct),
        status = paste0("CONTRASTS_FIT_ERROR: ", conditionMessage(fit_c))
      )
      next
    }
    fit_c <- limma::eBayes(fit_c, trend = TRUE, robust = TRUE)

    for (cn in colnames(cm)) {
      tt <- limma::topTable(
        fit_c, coef = cn, number = Inf,
        sort.by = "none", adjust.method = "none"
      )
      tt_dt <- data.table::as.data.table(tt, keep.rownames = "gene_symbol")
      tt_dt[, `:=`(
        threshold = threshold_label,
        analysis_celltype = ct,
        contrast = cn,
        n_donors = n_donors,
        n_samples = nrow(d),
        n_genes_tested = length(genes_ct)
      )]
      pair_list[[length(pair_list) + 1L]] <- tt_dt
    }

    diag_list[[length(diag_list) + 1L]] <- data.table::data.table(
      threshold = threshold_label,
      analysis_celltype = ct,
      n_donors = n_donors,
      n_samples = nrow(d),
      n_genes_input = length(GENES),
      n_genes_tested = length(genes_ct),
      residual_df = nrow(design) - ncol(design),
      status = "SUCCESS"
    )
  }

  omni_out <- if (length(omni_list)) data.table::rbindlist(omni_list, fill = TRUE) else data.table::data.table()
  pair_out <- if (length(pair_list)) data.table::rbindlist(pair_list, fill = TRUE) else data.table::data.table()
  diag_out <- if (length(diag_list)) data.table::rbindlist(diag_list, fill = TRUE) else data.table::data.table()

  if (nrow(omni_out)) {
    omni_out[, FDR_global := stats::p.adjust(P.Value, method = "BH")]
    omni_out[, FDR_within_celltype := stats::p.adjust(P.Value, method = "BH"),
             by = .(analysis_celltype)]
    data.table::setorder(omni_out, P.Value)
  }
  if (nrow(pair_out)) {
    pair_out[, FDR_global_by_contrast := stats::p.adjust(P.Value, method = "BH"),
             by = .(contrast)]
    pair_out[, FDR_within_celltype_contrast := stats::p.adjust(P.Value, method = "BH"),
             by = .(analysis_celltype, contrast)]
    data.table::setorder(pair_out, contrast, P.Value)
  }
  list(omnibus = omni_out, pairwise = pair_out, diagnostics = diag_out)
}

# -------------------- DISTRIBUTION-FREE PAIRED SENSITIVITY --------------------
run_nonparametric_sensitivity <- function(input_dt, edgeR_omni, threshold_label) {
  omni_list <- list()
  pair_list <- list()
  diag_list <- list()

  for (ct in PRIMARY_CELLTYPES) {
    prep <- tryCatch(
      prepare_paired_data(input_dt, ct, threshold_label),
      error = function(e) e
    )
    if (inherits(prep, "error")) {
      diag_list[[length(diag_list) + 1L]] <- data.table::data.table(
        threshold = threshold_label, analysis_celltype = ct,
        n_donors = NA_integer_, status = paste0("DATA_ERROR: ", conditionMessage(prep))
      )
      next
    }
    d <- prep$data
    n_donors <- prep$n_donors
    tested <- unique(as.character(edgeR_omni[
      get("analysis_celltype") == ct, gene_symbol
    ]))
    genes_ct <- intersect(GENES, tested)
    if (n_donors < 10L || length(genes_ct) < 5L) {
      diag_list[[length(diag_list) + 1L]] <- data.table::data.table(
        threshold = threshold_label, analysis_celltype = ct,
        n_donors = n_donors, n_genes_tested = length(genes_ct),
        status = "SKIPPED_INSUFFICIENT_DONORS_OR_GENES"
      )
      next
    }

    for (g in genes_ct) {
      w <- data.table::dcast(
        d[, .(donor_label, region = as.character(region), value = as.numeric(get(g)))],
        donor_label ~ region, value.var = "value"
      )
      if (!all(REGIONS %in% names(w))) next
      w <- w[stats::complete.cases(w[, ..REGIONS])]
      if (nrow(w) < 10L) next
      mat <- as.matrix(w[, ..REGIONS])
      storage.mode(mat) <- "double"
      fr <- tryCatch(stats::friedman.test(mat), error = function(e) NULL)
      if (!is.null(fr)) {
        omni_list[[length(omni_list) + 1L]] <- data.table::data.table(
          threshold = threshold_label,
          analysis_celltype = ct,
          gene_symbol = g,
          n_donors = nrow(w),
          statistic = as.numeric(fr$statistic),
          df = as.numeric(fr$parameter),
          PValue = as.numeric(fr$p.value)
        )
      }

      contrast_pairs <- list(
        ITG_vs_HIP = c("ITG", "HIP"),
        LEC_vs_HIP = c("LEC", "HIP"),
        MTG_vs_HIP = c("MTG", "HIP"),
        ITG_vs_LEC = c("ITG", "LEC"),
        ITG_vs_MTG = c("ITG", "MTG"),
        LEC_vs_MTG = c("LEC", "MTG")
      )
      for (cn in names(contrast_pairs)) {
        r1 <- contrast_pairs[[cn]][1]
        r2 <- contrast_pairs[[cn]][2]
        wt <- tryCatch(
          stats::wilcox.test(w[[r1]], w[[r2]], paired = TRUE,
                             exact = FALSE, correct = TRUE),
          error = function(e) NULL
        )
        if (is.null(wt)) next
        pair_list[[length(pair_list) + 1L]] <- data.table::data.table(
          threshold = threshold_label,
          analysis_celltype = ct,
          contrast = cn,
          gene_symbol = g,
          n_donors = nrow(w),
          median_paired_difference = stats::median(w[[r1]] - w[[r2]], na.rm = TRUE),
          statistic = as.numeric(wt$statistic),
          PValue = as.numeric(wt$p.value)
        )
      }
    }
    diag_list[[length(diag_list) + 1L]] <- data.table::data.table(
      threshold = threshold_label,
      analysis_celltype = ct,
      n_donors = n_donors,
      n_genes_tested = length(genes_ct),
      status = "SUCCESS"
    )
  }

  omni_out <- if (length(omni_list)) data.table::rbindlist(omni_list, fill = TRUE) else data.table::data.table()
  pair_out <- if (length(pair_list)) data.table::rbindlist(pair_list, fill = TRUE) else data.table::data.table()
  diag_out <- if (length(diag_list)) data.table::rbindlist(diag_list, fill = TRUE) else data.table::data.table()

  if (nrow(omni_out)) {
    omni_out[, FDR_global := stats::p.adjust(PValue, method = "BH")]
    omni_out[, FDR_within_celltype := stats::p.adjust(PValue, method = "BH"),
             by = .(analysis_celltype)]
    data.table::setorder(omni_out, PValue)
  }
  if (nrow(pair_out)) {
    pair_out[, FDR_global_by_contrast := stats::p.adjust(PValue, method = "BH"),
             by = .(contrast)]
    pair_out[, FDR_within_celltype_contrast := stats::p.adjust(PValue, method = "BH"),
             by = .(analysis_celltype, contrast)]
    data.table::setorder(pair_out, contrast, PValue)
  }
  list(omnibus = omni_out, pairwise = pair_out, diagnostics = diag_out)
}

# ------------------------------ RUN ANALYSES ---------------------------------
log_msg("Starting primary limma validation (MIN20).")
limma20 <- run_limma_validation(log_min20, edgeR_omni_min20, "MIN20")
write_csv(limma20$omnibus, "01_LIMMA_REGION_OMNIBUS_MIN20.csv")
write_csv(limma20$pairwise, "02_LIMMA_REGION_PAIRWISE_MIN20.csv")
write_csv(limma20$diagnostics, "03_LIMMA_MODEL_DIAGNOSTICS_MIN20.csv")

log_msg("Starting limma sensitivity validation (MIN50).")
limma50 <- run_limma_validation(log_min50, edgeR_omni_min50, "MIN50")
write_csv(limma50$omnibus, "04_LIMMA_REGION_OMNIBUS_MIN50.csv")
write_csv(limma50$pairwise, "05_LIMMA_REGION_PAIRWISE_MIN50.csv")
write_csv(limma50$diagnostics, "06_LIMMA_MODEL_DIAGNOSTICS_MIN50.csv")

log_msg("Starting Friedman/Wilcoxon paired sensitivity analyses (MIN20).")
np20 <- run_nonparametric_sensitivity(log_min20, edgeR_omni_min20, "MIN20")
write_csv(np20$omnibus, "07_FRIEDMAN_REGION_OMNIBUS_MIN20.csv")
write_csv(np20$pairwise, "08_WILCOXON_REGION_PAIRWISE_MIN20.csv")
write_csv(np20$diagnostics, "09_NONPARAMETRIC_DIAGNOSTICS_MIN20.csv")

log_msg("Starting Friedman/Wilcoxon paired sensitivity analyses (MIN50).")
np50 <- run_nonparametric_sensitivity(log_min50, edgeR_omni_min50, "MIN50")
write_csv(np50$omnibus, "10_FRIEDMAN_REGION_OMNIBUS_MIN50.csv")
write_csv(np50$pairwise, "11_WILCOXON_REGION_PAIRWISE_MIN50.csv")
write_csv(np50$diagnostics, "12_NONPARAMETRIC_DIAGNOSTICS_MIN50.csv")

# ------------------------ EDGE R / LIMMA CONCORDANCE --------------------------
compare_pairwise <- function(edge_dt, limma_dt, threshold_label) {
  if (!nrow(edge_dt) || !nrow(limma_dt)) return(data.table::data.table())
  e <- edge_dt[, .(
    analysis_celltype, contrast, gene_symbol,
    logFC_edgeR = as.numeric(logFC),
    P_edgeR = as.numeric(PValue),
    FDR_edgeR = as.numeric(FDR_global_by_contrast)
  )]
  l <- limma_dt[, .(
    analysis_celltype, contrast, gene_symbol,
    logFC_limma = as.numeric(logFC),
    P_limma = as.numeric(P.Value),
    FDR_limma = as.numeric(FDR_global_by_contrast)
  )]
  m <- merge(e, l, by = c("analysis_celltype", "contrast", "gene_symbol"), all = FALSE)
  if (!nrow(m)) return(data.table::data.table())
  m[, `:=`(
    threshold = threshold_label,
    edgeR_FDR_significant = FDR_edgeR < 0.05,
    limma_FDR_significant = FDR_limma < 0.05,
    direction_concordant = sign(logFC_edgeR) == sign(logFC_limma),
    absolute_logFC_difference = abs(logFC_edgeR - logFC_limma)
  )]
  m
}

compare_omnibus <- function(edge_dt, limma_dt, threshold_label) {
  if (!nrow(edge_dt) || !nrow(limma_dt)) return(data.table::data.table())
  e <- edge_dt[, .(
    analysis_celltype, gene_symbol,
    F_edgeR = as.numeric(F),
    P_edgeR = as.numeric(PValue),
    FDR_edgeR = as.numeric(FDR_global)
  )]
  l <- limma_dt[, .(
    analysis_celltype, gene_symbol,
    F_limma = as.numeric(F),
    P_limma = as.numeric(P.Value),
    FDR_limma = as.numeric(FDR_global)
  )]
  m <- merge(e, l, by = c("analysis_celltype", "gene_symbol"), all = FALSE)
  if (!nrow(m)) return(data.table::data.table())
  m[, `:=`(
    threshold = threshold_label,
    edgeR_FDR_significant = FDR_edgeR < 0.05,
    limma_FDR_significant = FDR_limma < 0.05
  )]
  m
}

pair_conc20 <- compare_pairwise(edgeR_pair_min20, limma20$pairwise, "MIN20")
pair_conc50 <- compare_pairwise(edgeR_pair_min50, limma50$pairwise, "MIN50")
omni_conc20 <- compare_omnibus(edgeR_omni_min20, limma20$omnibus, "MIN20")
omni_conc50 <- compare_omnibus(edgeR_omni_min50, limma50$omnibus, "MIN50")

pair_concordance <- data.table::rbindlist(list(pair_conc20, pair_conc50), fill = TRUE)
omnibus_concordance <- data.table::rbindlist(list(omni_conc20, omni_conc50), fill = TRUE)
write_csv(pair_concordance, "13_EDGER_LIMMA_PAIRWISE_GENELEVEL_CONCORDANCE.csv")
write_csv(omnibus_concordance, "14_EDGER_LIMMA_OMNIBUS_GENELEVEL_CONCORDANCE.csv")

pair_concordance_summary <- if (nrow(pair_concordance)) {
  pair_concordance[, {
    n_union <- sum(edgeR_FDR_significant | limma_FDR_significant)
    rho <- if (.N >= 3L && stats::sd(logFC_edgeR) > 0 && stats::sd(logFC_limma) > 0) {
      suppressWarnings(stats::cor(logFC_edgeR, logFC_limma,
                                  method = "spearman", use = "complete.obs"))
    } else NA_real_
    .(
      n_matched_gene_tests = .N,
      spearman_rho_effect = rho,
      direction_concordance_percent = 100 * mean(direction_concordant, na.rm = TRUE),
      edgeR_FDR_hits = sum(edgeR_FDR_significant, na.rm = TRUE),
      limma_FDR_hits = sum(limma_FDR_significant, na.rm = TRUE),
      both_FDR_hits = sum(edgeR_FDR_significant & limma_FDR_significant, na.rm = TRUE),
      edgeR_only_FDR_hits = sum(edgeR_FDR_significant & !limma_FDR_significant, na.rm = TRUE),
      limma_only_FDR_hits = sum(!edgeR_FDR_significant & limma_FDR_significant, na.rm = TRUE),
      FDR_hit_jaccard = if (n_union == 0L) NA_real_ else
        sum(edgeR_FDR_significant & limma_FDR_significant, na.rm = TRUE) / n_union,
      median_absolute_logFC_difference = stats::median(absolute_logFC_difference, na.rm = TRUE)
    )
  }, by = .(threshold, contrast)]
} else data.table::data.table()
write_csv(pair_concordance_summary, "15_EDGER_LIMMA_PAIRWISE_CONCORDANCE_SUMMARY.csv")

omnibus_concordance_summary <- if (nrow(omnibus_concordance)) {
  omnibus_concordance[, {
    n_union <- sum(edgeR_FDR_significant | limma_FDR_significant)
    .(
      n_matched_gene_tests = .N,
      edgeR_FDR_hits = sum(edgeR_FDR_significant, na.rm = TRUE),
      limma_FDR_hits = sum(limma_FDR_significant, na.rm = TRUE),
      both_FDR_hits = sum(edgeR_FDR_significant & limma_FDR_significant, na.rm = TRUE),
      edgeR_only_FDR_hits = sum(edgeR_FDR_significant & !limma_FDR_significant, na.rm = TRUE),
      limma_only_FDR_hits = sum(!edgeR_FDR_significant & limma_FDR_significant, na.rm = TRUE),
      FDR_hit_jaccard = if (n_union == 0L) NA_real_ else
        sum(edgeR_FDR_significant & limma_FDR_significant, na.rm = TRUE) / n_union
    )
  }, by = .(threshold)]
} else data.table::data.table()
write_csv(omnibus_concordance_summary, "16_EDGER_LIMMA_OMNIBUS_CONCORDANCE_SUMMARY.csv")

# ---------------------- NONPARAMETRIC METHOD COMPARISON -----------------------
nonparam_omni_summary <- data.table::rbindlist(list(
  if (nrow(np20$omnibus)) np20$omnibus[, .(
    threshold, analysis_celltype, gene_symbol, PValue, FDR_global
  )] else data.table::data.table(),
  if (nrow(np50$omnibus)) np50$omnibus[, .(
    threshold, analysis_celltype, gene_symbol, PValue, FDR_global
  )] else data.table::data.table()
), fill = TRUE)

nonparam_pair_summary <- data.table::rbindlist(list(
  if (nrow(np20$pairwise)) np20$pairwise[, .(
    threshold, analysis_celltype, contrast, gene_symbol,
    PValue, FDR_global_by_contrast
  )] else data.table::data.table(),
  if (nrow(np50$pairwise)) np50$pairwise[, .(
    threshold, analysis_celltype, contrast, gene_symbol,
    PValue, FDR_global_by_contrast
  )] else data.table::data.table()
), fill = TRUE)

# ------------------------------ FIGURES ---------------------------------------
if (nrow(pair_conc20)) {
  rho_labels <- pair_conc20[, .(
    rho = if (.N >= 3L && stats::sd(logFC_edgeR) > 0 && stats::sd(logFC_limma) > 0)
      suppressWarnings(stats::cor(logFC_edgeR, logFC_limma, method = "spearman"))
    else NA_real_
  ), by = contrast]
  rho_labels[, label := paste0("Spearman rho = ", ifelse(is.na(rho), "NA", sprintf("%.2f", rho)))]

  p_concordance <- ggplot2::ggplot(
    pair_conc20,
    ggplot2::aes(x = logFC_edgeR, y = logFC_limma,
                 colour = edgeR_FDR_significant & limma_FDR_significant)
  ) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey82", linewidth = 0.35) +
    ggplot2::geom_vline(xintercept = 0, colour = "grey82", linewidth = 0.35) +
    ggplot2::geom_abline(intercept = 0, slope = 1, linetype = 2,
                         colour = "grey35", linewidth = 0.45) +
    ggplot2::geom_point(alpha = 0.72, size = 1.55) +
    ggplot2::facet_wrap(~ contrast, ncol = 3, scales = "free") +
    ggplot2::geom_text(
      data = rho_labels,
      ggplot2::aes(x = -Inf, y = Inf, label = label),
      inherit.aes = FALSE, hjust = -0.05, vjust = 1.25,
      size = 3.0, colour = "grey25"
    ) +
    ggplot2::scale_colour_manual(
      values = c(`FALSE` = "#8A9AA8", `TRUE` = "#0072B2"),
      labels = c(`FALSE` = "Not significant in both", `TRUE` = "FDR < 0.05 in both"),
      name = "Cross-method status"
    ) +
    ggplot2::labs(
      title = "Independent effect-size validation of regional NAD-associated expression",
      subtitle = "Paired donor-fixed-effect limma versus Stage 4.2.3 edgeR; primary >=20-nuclei cohort",
      x = "edgeR log2 fold-change (first region minus second)",
      y = "limma log2 expression difference"
    ) +
    ggplot2::theme_classic(base_size = 11) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold", size = 13),
      strip.background = ggplot2::element_rect(fill = "#EEF2F5", colour = "grey65"),
      strip.text = ggplot2::element_text(face = "bold", size = 9),
      legend.position = "bottom",
      panel.spacing = grid::unit(1.0, "lines")
    )

  ggplot2::ggsave(file.path(OUT_DIR, "Figure4C_EdgeR_Limma_Effect_Concordance.pdf"),
                  p_concordance, width = 12, height = 8, device = "pdf")
  ggplot2::ggsave(file.path(OUT_DIR, "Figure4C_EdgeR_Limma_Effect_Concordance.png"),
                  p_concordance, width = 12, height = 8, dpi = 300, bg = "white")
  ggplot2::ggsave(file.path(OUT_DIR, "Figure4C_EdgeR_Limma_Effect_Concordance.tiff"),
                  p_concordance, width = 12, height = 8, dpi = 600,
                  compression = "lzw", bg = "white")
}

if (nrow(omnibus_concordance)) {
  omni_plot_dt <- data.table::copy(omnibus_concordance[threshold == "MIN20"])
  if (nrow(omni_plot_dt)) {
    omni_plot_dt[, status := data.table::fifelse(
      edgeR_FDR_significant & limma_FDR_significant, "Both methods",
      data.table::fifelse(edgeR_FDR_significant, "edgeR only",
        data.table::fifelse(limma_FDR_significant, "limma only", "Neither")
      )
    )]
    p_omni <- ggplot2::ggplot(
      omni_plot_dt,
      ggplot2::aes(x = gene_symbol, y = analysis_celltype, fill = status)
    ) +
      ggplot2::geom_tile(colour = "white", linewidth = 0.18) +
      ggplot2::scale_fill_manual(
        values = c("Both methods" = "#007F5F", "edgeR only" = "#E69F00",
                   "limma only" = "#56B4E9", "Neither" = "#E6E8EB"),
        drop = FALSE
      ) +
      ggplot2::labs(
        title = "Four-region omnibus significance: edgeR versus limma",
        subtitle = "Primary >=20-nuclei cohort; BH FDR controlled across genes and cell types",
        x = NULL, y = NULL, fill = "FDR status"
      ) +
      ggplot2::theme_minimal(base_size = 10) +
      ggplot2::theme(
        plot.title = ggplot2::element_text(face = "bold", size = 12),
        axis.text.x = ggplot2::element_text(angle = 60, hjust = 1, vjust = 1, size = 7),
        axis.text.y = ggplot2::element_text(size = 8),
        panel.grid = ggplot2::element_blank(),
        legend.position = "bottom"
      )
    ggplot2::ggsave(file.path(OUT_DIR, "FigureS4B_Omnibus_Method_Concordance.pdf"),
                    p_omni, width = 14, height = 5.5, device = "pdf")
    ggplot2::ggsave(file.path(OUT_DIR, "FigureS4B_Omnibus_Method_Concordance.png"),
                    p_omni, width = 14, height = 5.5, dpi = 300, bg = "white")
    ggplot2::ggsave(file.path(OUT_DIR, "FigureS4B_Omnibus_Method_Concordance.tiff"),
                    p_omni, width = 14, height = 5.5, dpi = 600,
                    compression = "lzw", bg = "white")
  }
}

# Count significant pairwise results across the three statistical approaches.
count_sig <- function(dt, method_name, fdr_col, threshold_label) {
  required <- c("threshold", "contrast", fdr_col)
  if (is.null(dt) || !nrow(dt) || !all(required %in% names(dt))) {
    return(data.table::data.table())
  }
  dt[get("threshold") == threshold_label, .(
    n_FDR_significant = sum(get(fdr_col) < 0.05, na.rm = TRUE)
  ), by = .(contrast)][, `:=`(threshold = threshold_label, method = method_name)]
}

sig_counts <- data.table::rbindlist(list(
  count_sig(edgeR_pair_min20[, .(threshold = "MIN20", contrast,
                                FDR_global_by_contrast)], "edgeR", "FDR_global_by_contrast", "MIN20"),
  count_sig(limma20$pairwise[, .(threshold = "MIN20", contrast,
                                FDR_global_by_contrast)], "limma", "FDR_global_by_contrast", "MIN20"),
  count_sig(np20$pairwise[, .(threshold = "MIN20", contrast,
                              FDR_global_by_contrast)], "Wilcoxon", "FDR_global_by_contrast", "MIN20"),
  count_sig(edgeR_pair_min50[, .(threshold = "MIN50", contrast,
                                FDR_global_by_contrast)], "edgeR", "FDR_global_by_contrast", "MIN50"),
  count_sig(limma50$pairwise[, .(threshold = "MIN50", contrast,
                                FDR_global_by_contrast)], "limma", "FDR_global_by_contrast", "MIN50"),
  count_sig(np50$pairwise[, .(threshold = "MIN50", contrast,
                              FDR_global_by_contrast)], "Wilcoxon", "FDR_global_by_contrast", "MIN50")
), fill = TRUE)
write_csv(sig_counts, "17_PAIRWISE_FDR_HIT_COUNTS_BY_METHOD.csv")

if (nrow(sig_counts)) {
  p_sig <- ggplot2::ggplot(
    sig_counts,
    ggplot2::aes(x = contrast, y = n_FDR_significant, fill = method)
  ) +
    ggplot2::geom_col(position = ggplot2::position_dodge(width = 0.78), width = 0.68) +
    ggplot2::facet_wrap(~ threshold, ncol = 1, scales = "free_y") +
    ggplot2::scale_fill_manual(values = c(edgeR = "#0072B2", limma = "#E69F00", Wilcoxon = "#009E73")) +
    ggplot2::labs(
      title = "FDR-significant regional contrasts across statistical methods",
      subtitle = "Global BH FDR < 0.05 within each contrast",
      x = NULL, y = "Number of significant gene-cell-type tests", fill = "Method"
    ) +
    ggplot2::theme_classic(base_size = 10) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold", size = 12),
      axis.text.x = ggplot2::element_text(angle = 35, hjust = 1),
      legend.position = "bottom",
      strip.background = ggplot2::element_rect(fill = "#EEF2F5", colour = "grey70"),
      strip.text = ggplot2::element_text(face = "bold")
    )
  ggplot2::ggsave(file.path(OUT_DIR, "FigureS4C_Nonparametric_Method_Sensitivity.pdf"),
                  p_sig, width = 10, height = 8, device = "pdf")
  ggplot2::ggsave(file.path(OUT_DIR, "FigureS4C_Nonparametric_Method_Sensitivity.png"),
                  p_sig, width = 10, height = 8, dpi = 300, bg = "white")
  ggplot2::ggsave(file.path(OUT_DIR, "FigureS4C_Nonparametric_Method_Sensitivity.tiff"),
                  p_sig, width = 10, height = 8, dpi = 600,
                  compression = "lzw", bg = "white")
}

# ------------------------------ FINAL SUMMARY --------------------------------
summary_rows <- data.table::rbindlist(list(
  data.table::data.table(
    analysis = "limma omnibus MIN20",
    n_tests = nrow(limma20$omnibus),
    n_global_FDR_lt_0_05 = if (nrow(limma20$omnibus)) sum(limma20$omnibus$FDR_global < 0.05, na.rm = TRUE) else 0L
  ),
  data.table::data.table(
    analysis = "limma omnibus MIN50",
    n_tests = nrow(limma50$omnibus),
    n_global_FDR_lt_0_05 = if (nrow(limma50$omnibus)) sum(limma50$omnibus$FDR_global < 0.05, na.rm = TRUE) else 0L
  ),
  data.table::data.table(
    analysis = "Friedman omnibus MIN20",
    n_tests = nrow(np20$omnibus),
    n_global_FDR_lt_0_05 = if (nrow(np20$omnibus)) sum(np20$omnibus$FDR_global < 0.05, na.rm = TRUE) else 0L
  ),
  data.table::data.table(
    analysis = "Friedman omnibus MIN50",
    n_tests = nrow(np50$omnibus),
    n_global_FDR_lt_0_05 = if (nrow(np50$omnibus)) sum(np50$omnibus$FDR_global < 0.05, na.rm = TRUE) else 0L
  )
), fill = TRUE)
write_csv(summary_rows, "18_STAGE4_2_4_SUMMARY.csv")

# Compact report with explicit limitations.
report <- c(
  "RESULT 4 | STAGE 4.2.4",
  "Independent Statistical Validation of Cell-type-specific and Brain-region NAD Network Remodeling",
  paste0("Generated: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  "",
  "DESIGN:",
  "- Primary: >=20 nuclei per donor x cell type x region; four-region complete donors.",
  "- Sensitivity: >=50 nuclei per donor x cell type x region; donor numbers may differ by cell type.",
  "- Six prespecified cell types and the common gene universe retained by Stage 4.2.3 edgeR filterByExpr.",
  "- Four regions: HIP, ITG, LEC and MTG.",
  "",
  "PRIMARY INDEPENDENT METHOD:",
  "- limma linear model on Stage 4.2.2 donor-level log2CPM.",
  "- Donor fixed effects plus region effects; empirical-Bayes moderation (trend=TRUE, robust=TRUE).",
  "- Three-degree-of-freedom moderated F-test for the four-region omnibus effect.",
  "- Six prespecified pairwise contrasts; first named region minus second named region.",
  "- BH FDR is controlled globally across tested genes and cell types for each omnibus/contrast family.",
  "",
  "DISTRIBUTION-FREE SENSITIVITY:",
  "- Friedman test for the four-region repeated-measures omnibus comparison.",
  "- Paired Wilcoxon signed-rank tests for the six pairwise region contrasts.",
  "- These tests are sensitivity analyses and are not independent cohort replication.",
  "",
  "CROSS-METHOD COMPARISON:",
  "- Effect-size correlation, direction concordance, FDR-hit overlap and Jaccard index compare limma with Stage 4.2.3 edgeR.",
  "- Stage 4.2.3 edgeR results are treated as the comparator, not as an external validation cohort.",
  "",
  "INTERPRETATION LIMITS:",
  "- The same ABC Atlas donors are used; this is independent statistical-method validation, not independent-cohort replication.",
  "- MIN50 is a threshold sensitivity analysis; it is not an independent cohort.",
  "- Transcript abundance is not NAD+ concentration, NAD+/NADH ratio, enzyme activity or metabolic flux.",
  "- No biological conclusion should be finalized until model diagnostics and cross-method concordance are reviewed.",
  "",
  "SUMMARY TABLE: 18_STAGE4_2_4_SUMMARY.csv",
  "PAIRWISE CONCORDANCE: 15_EDGER_LIMMA_PAIRWISE_CONCORDANCE_SUMMARY.csv",
  "OMNIBUS CONCORDANCE: 16_EDGER_LIMMA_OMNIBUS_CONCORDANCE_SUMMARY.csv"
)
writeLines(report, file.path(OUT_DIR, "19_STAGE4_2_4_REPORT.txt"), useBytes = TRUE)
writeLines(LOG, file.path(OUT_DIR, "20_EXECUTION_LOG.txt"), useBytes = TRUE)
capture.output(sessionInfo(), file = file.path(OUT_DIR, "21_R_SESSION_INFO.txt"))

log_msg("Stage 4.2.4 completed.")
writeLines(LOG, file.path(OUT_DIR, "20_EXECUTION_LOG.txt"), useBytes = TRUE)
cat("\nSTAGE 4.2.4 COMPLETED\n")
cat("Output directory: ", OUT_DIR, "\n")
cat("Summary: ", file.path(OUT_DIR, "18_STAGE4_2_4_SUMMARY.csv"), "\n")
