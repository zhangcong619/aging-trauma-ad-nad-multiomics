###############################################################################
# RESULT 2.4 | PR002628 HUMAN AD BRAIN LIPIDOME ANALYSIS
# Version: 1.1.1
#
# Purpose
#   1. Analyze 343 source-annotated brain lipid features.
#   2. Compare Control, Asymptomatic AD and Symptomatic AD.
#   3. Use 316 unique verified donors, subject to input audit checks.
#   4. Use source peak-area values with log2 transformation.
#   5. Retain missing values for available-case inference; no imputation.
#   6. Produce feature-level, lipid-class-level, QC, sensitivity and figure outputs.
#
# Input directory:
# @AD8_ROOT@/Data_Organized_By_Dataset_20261110_v2/AD_processed_PR002628
#
# Required files:
#   AD_processed_PR002628__source_matrix.csv.gz
#   AD_processed_PR002628__sample_map.csv
#   AD_processed_PR002628__sample_mask.csv
#   AD_processed_PR002628__feature_mask.csv
#   AD_processed_PR002628__source_annotation.csv
#   AD_processed_PR002628__primary_matrix.rds
#
# IMPORTANT:
#   - No age/sex/APOE/MMSE/CERAD/Braak adjustment is performed because those
#     validated covariates are not present in the supplied sample map.
#   - This lipidomics assay is not a direct NAD pool or metabolic-flux assay.
#   - Source annotation is retained as supplied; identities are not upgraded
#     to MS/MS-confirmed status.
###############################################################################

options(stringsAsFactors = FALSE, scipen = 999)

# ------------------------------- USER SETTINGS -------------------------------
DATA_ROOT <- "@AD8_ROOT@/Data_Organized_By_Dataset_20261110_v2"
INPUT_DIR <- file.path(DATA_ROOT, "AD_processed_PR002628")
RESULT_ROOT <- "@AD8_ROOT@/Result2_AD_Global_Metabolic_Remodeling"
OUT_DIR <- file.path(
  RESULT_ROOT,
  "Stage2_4_PR002628_Human_AD_Brain_Lipidomics_v1_1_1"
)

EXPECTED_GROUP_COUNTS <- c(
  "Control" = 92L,
  "Asymptomatic AD" = 77L,
  "Symptomatic AD" = 147L
)
GROUP_LEVELS <- names(EXPECTED_GROUP_COUNTS)
RUN_FIGURES <- TRUE

# -------------------------------- PACKAGES ------------------------------------
required_packages <- c("data.table", "ggplot2")
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages)) {
  stop(
    "Missing R packages: ", paste(missing_packages, collapse = ", "),
    "\nInstall them with:\ninstall.packages(c(",
    paste(sprintf('"%s"', missing_packages), collapse = ", "),
    "))"
  )
}
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})
set.seed(20261119)

# -------------------------------- OUTPUTS -------------------------------------
subdirs <- c(
  "00_INPUT_AUDIT", "01_FEATURE_LEVEL", "02_LIPID_CLASS_LEVEL",
  "03_FIGURES", "04_REPORT"
)
for (d in subdirs) {
  dir.create(file.path(OUT_DIR, d), recursive = TRUE, showWarnings = FALSE)
}
LOG_FILE <- file.path(OUT_DIR, "04_REPORT", "RUN_LOG.txt")
if (file.exists(LOG_FILE)) {
  file.rename(LOG_FILE, paste0(LOG_FILE, ".previous_", format(Sys.time(), "%Y%m%d_%H%M%S")))
}

log_msg <- function(...) {
  z <- paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " | ",
              paste(..., collapse = ""))
  cat(z, "\n")
  cat(z, "\n", file = LOG_FILE, append = TRUE)
}
write_dt <- function(x, path) fwrite(as.data.table(x), path, na = "")
need_file <- function(path) {
  if (!file.exists(path)) stop("Required input file is missing: ", path)
  path
}
as_flag <- function(x) {
  if (is.logical(x)) return(!is.na(x) & x)
  if (is.numeric(x)) return(!is.na(x) & x != 0)
  z <- tolower(trimws(as.character(x)))
  !is.na(z) & z %in% c("true", "t", "1", "yes", "y")
}
safe_median <- function(x) {
  if (!any(is.finite(x))) return(NA_real_)
  median(x[is.finite(x)])
}
safe_mean <- function(x) {
  if (!any(is.finite(x))) return(NA_real_)
  mean(x[is.finite(x)])
}
safe_sd <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) < 2L) return(NA_real_)
  sd(x)
}

# -------------------------- MATRIX / RDS UTILITIES ----------------------------
extract_matrix <- function(obj) {
  if (is.matrix(obj) || is.data.frame(obj)) return(as.matrix(obj))
  if (is.list(obj)) {
    candidates <- c("primary_matrix", "matrix", "X", "mat", "data")
    for (nm in candidates) {
      if (!is.null(obj[[nm]]) &&
          (is.matrix(obj[[nm]]) || is.data.frame(obj[[nm]]))) {
        return(as.matrix(obj[[nm]]))
      }
    }
    for (i in seq_along(obj)) {
      if (is.matrix(obj[[i]]) || is.data.frame(obj[[i]])) return(as.matrix(obj[[i]]))
    }
  }
  NULL
}
orient_to_samples <- function(M, sample_ids) {
  if (is.null(M) || is.null(rownames(M)) || is.null(colnames(M))) return(NULL)
  rh <- sum(rownames(M) %in% sample_ids)
  ch <- sum(colnames(M) %in% sample_ids)
  if (rh >= ch && rh >= 10L) return(M)
  if (ch > rh && ch >= 10L) return(t(M))
  NULL
}
audit_primary_rds <- function(rds_file, source_log2, sample_ids) {
  obj <- tryCatch(readRDS(rds_file), error = function(e) e)
  if (inherits(obj, "error")) {
    return(data.table(status = "RDS_READ_ERROR", detail = conditionMessage(obj)))
  }
  M <- orient_to_samples(extract_matrix(obj), sample_ids)
  if (is.null(M)) {
    return(data.table(
      status = "RDS_MATRIX_NOT_ORIENTABLE",
      detail = "Source peak-area matrix remains the primary analysis input."
    ))
  }
  suppressWarnings(storage.mode(M) <- "numeric")
  cs <- intersect(rownames(M), rownames(source_log2))
  cf <- intersect(colnames(M), colnames(source_log2))
  if (length(cs) < 10L || length(cf) < 10L) {
    return(data.table(
      status = "INSUFFICIENT_OVERLAP",
      n_common_samples = length(cs), n_common_features = length(cf)
    ))
  }
  A <- as.vector(M[cs, cf, drop = FALSE])
  B <- as.vector(source_log2[cs, cf, drop = FALSE])
  ok <- is.finite(A) & is.finite(B)
  A <- A[ok]
  B <- B[ok]
  data.table(
    status = "AUDIT_ONLY_NOT_USED_FOR_PRIMARY_SCALE_DECISION",
    n_common_samples = length(cs),
    n_common_features = length(cf),
    n_paired_values = length(A),
    pearson_r = if (length(A) > 2L) suppressWarnings(cor(A, B)) else NA_real_,
    median_abs_difference = if (length(A)) median(abs(A - B)) else NA_real_,
    rmse = if (length(A)) sqrt(mean((A - B)^2)) else NA_real_,
    rds_median = safe_median(A),
    source_log2_median = safe_median(B),
    detail = "RDS was audited; source peak-area matrix was used for primary log2 analysis."
  )
}

# -------------------------------- STATISTICS ----------------------------------
welch_omnibus <- function(y, g, levels_use) {
  ok <- is.finite(y) & !is.na(g)
  y <- y[ok]
  g <- droplevels(factor(g[ok], levels = levels_use))
  if (length(unique(g)) < 2L || any(table(g) < 2L)) {
    return(c(statistic = NA_real_, p = NA_real_))
  }
  fit <- tryCatch(oneway.test(y ~ g, var.equal = FALSE),
                  error = function(e) NULL)
  if (is.null(fit)) return(c(statistic = NA_real_, p = NA_real_))
  c(statistic = unname(fit$statistic), p = fit$p.value)
}
pairwise_welch <- function(y, g, g1, g0) {
  ok <- is.finite(y) & !is.na(g)
  y <- y[ok]
  g <- as.character(g[ok])
  x1 <- y[g == g1]
  x0 <- y[g == g0]
  base <- data.table(
    n_group1 = length(x1), n_group0 = length(x0),
    mean_group1 = safe_mean(x1), mean_group0 = safe_mean(x0),
    log2_difference = NA_real_, fold_change = NA_real_,
    ci95_low = NA_real_, ci95_high = NA_real_,
    statistic = NA_real_, df = NA_real_, p = NA_real_
  )
  if (length(x1) < 2L || length(x0) < 2L) return(base)
  d <- mean(x1) - mean(x0)
  tt <- tryCatch(t.test(x1, x0, var.equal = FALSE),
                 error = function(e) NULL)
  base[, `:=`(
    log2_difference = d,
    fold_change = 2^d,
    ci95_low = if (is.null(tt)) NA_real_ else unname(tt$conf.int[1]),
    ci95_high = if (is.null(tt)) NA_real_ else unname(tt$conf.int[2]),
    statistic = if (is.null(tt)) NA_real_ else unname(tt$statistic),
    df = if (is.null(tt)) NA_real_ else unname(tt$parameter),
    p = if (is.null(tt)) NA_real_ else tt$p.value
  )]
  base
}
run_feature_tests <- function(X, meta, group_levels, contrasts) {
  if (ncol(X) < 1L) stop("No features supplied to run_feature_tests().")
  g <- factor(meta$group[match(rownames(X), meta$sample_id)],
              levels = group_levels)
  omni_rows <- vector("list", ncol(X))
  kw_rows <- vector("list", ncol(X))

  for (j in seq_len(ncol(X))) {
    y <- as.numeric(X[, j])
    w <- welch_omnibus(y, g, group_levels)
    counts <- table(factor(g[is.finite(y)], levels = group_levels))
    omni_rows[[j]] <- data.table(
      feature = colnames(X)[j],
      n_total = sum(is.finite(y)),
      n_Control = as.integer(counts["Control"]),
      n_Asymptomatic_AD = as.integer(counts["Asymptomatic AD"]),
      n_Symptomatic_AD = as.integer(counts["Symptomatic AD"]),
      welch_F = unname(w["statistic"]),
      welch_p = unname(w["p"])
    )
    ok <- is.finite(y) & !is.na(g)
    kw <- tryCatch(kruskal.test(y[ok], g[ok]), error = function(e) NULL)
    kw_rows[[j]] <- data.table(
      feature = colnames(X)[j],
      kruskal_statistic = if (is.null(kw)) NA_real_ else unname(kw$statistic),
      kruskal_p = if (is.null(kw)) NA_real_ else kw$p.value
    )
  }

  omni <- rbindlist(omni_rows, fill = TRUE)
  omni[, q_BH := p.adjust(welch_p, method = "BH")]
  kw <- rbindlist(kw_rows, fill = TRUE)
  kw[, q_BH := p.adjust(kruskal_p, method = "BH")]

  pairs <- list()
  for (co in contrasts) {
    nm <- co[1]
    g1 <- co[2]
    g0 <- co[3]
    rr <- vector("list", ncol(X))
    for (j in seq_len(ncol(X))) {
      z <- pairwise_welch(as.numeric(X[, j]), g, g1, g0)
      z[, `:=`(feature = colnames(X)[j],
               comparison = nm, group1 = g1, group0 = g0)]
      setcolorder(z, c("feature", "comparison", "group1", "group0",
                       setdiff(names(z), c("feature", "comparison", "group1", "group0"))))
      rr[[j]] <- z
    }
    cr <- rbindlist(rr, fill = TRUE)
    cr[, q_BH := p.adjust(p, method = "BH")]
    pairs[[nm]] <- cr[order(p)]
  }

  pair_all <- rbindlist(pairs, fill = TRUE)
  pair_all[, q_BH_global_3_contrasts := p.adjust(p, method = "BH")]
  pair_names <- names(pairs)
  pairs <- lapply(pair_names, function(nm) {
    z <- copy(pairs[[nm]])
    qg <- pair_all[, .(feature, comparison, q_BH_global_3_contrasts)]
    merge(z, qg, by = c("feature", "comparison"), all.x = TRUE, sort = FALSE)[order(p)]
  })
  names(pairs) <- pair_names

  list(
    omnibus = omni[order(welch_p)],
    pairwise = pairs,
    kruskal = kw[order(kruskal_p)]
  )
}

# ----------------------------- CLASS-LEVEL SCORES -----------------------------
zscore_columns <- function(X) {
  X <- as.matrix(X)
  mu <- colMeans(X, na.rm = TRUE)
  ss <- apply(X, 2, sd, na.rm = TRUE)
  ss[!is.finite(ss) | ss == 0] <- NA_real_
  Z <- sweep(X, 2, mu, "-")
  Z <- sweep(Z, 2, ss, "/")
  Z[!is.finite(Z)] <- NA_real_
  Z
}
run_class_scores <- function(X, meta, annotation, group_levels, contrasts) {
  class_map <- unique(annotation[
    !is.na(Class) & nzchar(trimws(as.character(Class))),
    .(feature = Metabolite, class = as.character(Class))
  ])
  class_map <- class_map[feature %in% colnames(X)]
  classes <- sort(unique(class_map$class))
  if (!length(classes)) return(NULL)

  Z <- zscore_columns(X)
  score <- matrix(NA_real_, nrow = nrow(X), ncol = length(classes),
                  dimnames = list(rownames(X), classes))
  for (cl in classes) {
    ff <- class_map[class == cl, feature]
    ff <- intersect(ff, colnames(X))
    if (length(ff)) score[, cl] <- rowMeans(Z[, ff, drop = FALSE], na.rm = TRUE)
  }
  score[is.nan(score)] <- NA_real_
  res <- run_feature_tests(score, meta, group_levels, contrasts)
  list(score = score, tests = res, class_map = class_map)
}

# -------------------------------- FIGURES -------------------------------------
save_figures <- function(X, meta, tests, figure_dir) {
  dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

  # PCA: imputation is visualization-only; inferential models retain NA.
  xp <- X
  keep_pca <- rep(TRUE, ncol(xp))
  for (j in seq_len(ncol(xp))) {
    finite_j <- is.finite(xp[, j])
    if (!any(finite_j)) {
      keep_pca[j] <- FALSE
      next
    }
    med_j <- median(xp[finite_j, j])
    xp[!finite_j, j] <- med_j
    sd_j <- sd(xp[, j])
    if (!is.finite(sd_j) || sd_j <= 0) keep_pca[j] <- FALSE
  }
  xp <- xp[, keep_pca, drop = FALSE]

  if (nrow(xp) >= 4L && ncol(xp) >= 2L) {
    pc <- prcomp(xp, center = TRUE, scale. = TRUE)
    pct <- 100 * pc$sdev^2 / sum(pc$sdev^2)
    pd <- data.table(
      sample_id = rownames(pc$x), PC1 = pc$x[, 1], PC2 = pc$x[, 2],
      group = meta$group[match(rownames(pc$x), meta$sample_id)]
    )
    p <- ggplot(pd, aes(PC1, PC2, colour = group)) +
      geom_point(size = 2.3, alpha = 0.85) +
      labs(title = "PR002628 human AD brain lipidome PCA",
           x = sprintf("PC1 (%.1f%%)", pct[1]),
           y = sprintf("PC2 (%.1f%%)", pct[2]), colour = "Diagnosis") +
      theme_classic(base_size = 12)
    ggsave(file.path(figure_dir, "PR002628_PCA.png"),
           p, width = 7.5, height = 6, dpi = 400)
    ggsave(file.path(figure_dir, "PR002628_PCA.pdf"),
           p, width = 7.5, height = 6)
  } else {
    log_msg("PCA skipped; insufficient nonconstant features after visualization QC.")
  }

  for (nm in names(tests$pairwise)) {
    cr <- copy(tests$pairwise[[nm]])
    cr[, neglog10p := -log10(pmax(p, .Machine$double.xmin))]
    cr[, significant := !is.na(q_BH) & q_BH < 0.05]
    lab <- head(cr[order(p)]$feature, 10L)
    cr[, label := ifelse(feature %in% lab, feature, "")]
    p <- ggplot(cr, aes(log2_difference, neglog10p, colour = significant)) +
      geom_point(alpha = 0.75, size = 1.8) +
      geom_hline(yintercept = -log10(0.05), linetype = 2, colour = "grey50") +
      geom_text(aes(label = label), size = 2.6, check_overlap = TRUE,
                vjust = -0.5, show.legend = FALSE) +
      scale_colour_manual(values = c("FALSE" = "grey65", "TRUE" = "#B23A48")) +
      labs(title = paste("PR002628", nm),
           x = "Mean difference on log2 peak-area scale",
           y = "-log10(P)", colour = "BH q < 0.05") +
      theme_classic(base_size = 11)
    ggsave(file.path(figure_dir, paste0(nm, "_volcano.png")),
           p, width = 8, height = 6, dpi = 400)
    ggsave(file.path(figure_dir, paste0(nm, "_volcano.pdf")),
           p, width = 8, height = 6)
  }

  topf <- head(tests$omnibus[!is.na(welch_p)][order(welch_p)]$feature, 30L)
  topf <- intersect(topf, colnames(X))
  if (length(topf) >= 2L) {
    H <- zscore_columns(X[, topf, drop = FALSE])
    H[!is.finite(H)] <- 0
    ord <- order(factor(meta$group[match(rownames(H), meta$sample_id)],
                        levels = GROUP_LEVELS))
    H <- H[ord, , drop = FALSE]
    md <- meta[match(rownames(H), meta$sample_id)]
    long <- data.table(
      sample_id = rep(rownames(H), times = ncol(H)),
      feature = rep(colnames(H), each = nrow(H)),
      z = as.vector(H)
    )
    long[, sample_order := match(sample_id, rownames(H))]
    p <- ggplot(long, aes(x = feature, y = sample_order, fill = z)) +
      geom_tile() + scale_y_reverse() +
      labs(title = "PR002628 top 30 omnibus lipid features",
           x = NULL, y = "Samples ordered by diagnosis", fill = "Feature z") +
      theme_minimal(base_size = 9) +
      theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
            axis.text.y = element_blank(), axis.ticks.y = element_blank())
    ggsave(file.path(figure_dir, "PR002628_top30_heatmap.png"),
           p, width = 12, height = 9, dpi = 350)
    ggsave(file.path(figure_dir, "PR002628_top30_heatmap.pdf"),
           p, width = 12, height = 9)
  }
}

# -------------------------------- MAIN ANALYSIS --------------------------------
log_msg("STAGE 2.4 v1.1.1 STARTED")
log_msg("Input directory: ", INPUT_DIR)
log_msg("Output directory: ", OUT_DIR)
if (!dir.exists(INPUT_DIR)) stop("Input directory not found: ", INPUT_DIR)

matrix_file <- need_file(file.path(INPUT_DIR, "AD_processed_PR002628__source_matrix.csv.gz"))
sample_file <- need_file(file.path(INPUT_DIR, "AD_processed_PR002628__sample_map.csv"))
sample_mask_file <- need_file(file.path(INPUT_DIR, "AD_processed_PR002628__sample_mask.csv"))
feature_mask_file <- need_file(file.path(INPUT_DIR, "AD_processed_PR002628__feature_mask.csv"))
annotation_file <- need_file(file.path(INPUT_DIR, "AD_processed_PR002628__source_annotation.csv"))
primary_file <- need_file(file.path(INPUT_DIR, "AD_processed_PR002628__primary_matrix.rds"))

raw_dt <- fread(matrix_file, check.names = FALSE)
if (!"sample_id" %in% names(raw_dt)) stop("Source matrix lacks sample_id.")
raw_dt[, sample_id := as.character(sample_id)]
if (anyDuplicated(raw_dt$sample_id)) stop("Duplicate sample IDs in source matrix.")
features <- setdiff(names(raw_dt), "sample_id")
if (length(features) < 10L) stop("Too few features in PR002628 source matrix.")
Xraw_all <- as.matrix(raw_dt[, ..features])
suppressWarnings(storage.mode(Xraw_all) <- "numeric")
rownames(Xraw_all) <- raw_dt$sample_id

meta_all <- fread(sample_file, check.names = FALSE)
smask <- fread(sample_mask_file, check.names = FALSE)
required_meta <- c("sample_id", "group", "diagnosis", "subject_id", "subject_key_verified")
required_mask <- c("sample_id", "primary_keep", "is_technical_QC")
if (!all(required_meta %in% names(meta_all))) {
  stop("sample_map lacks one or more required fields: ",
       paste(setdiff(required_meta, names(meta_all)), collapse = ", "))
}
if (!all(required_mask %in% names(smask))) {
  stop("sample_mask lacks one or more required fields: ",
       paste(setdiff(required_mask, names(smask)), collapse = ", "))
}
meta_all[, sample_id := as.character(sample_id)]
smask[, sample_id := as.character(sample_id)]
if (anyDuplicated(meta_all$sample_id) || anyDuplicated(smask$sample_id)) {
  stop("Duplicate sample IDs in sample_map or sample_mask.")
}
if (!setequal(rownames(Xraw_all), meta_all$sample_id) ||
    !setequal(rownames(Xraw_all), smask$sample_id)) {
  stop("Source matrix, sample_map and sample_mask sample IDs do not match.")
}
meta_all <- meta_all[match(rownames(Xraw_all), sample_id)]
smask <- smask[match(rownames(Xraw_all), sample_id)]
if (anyNA(smask$primary_keep)) stop("Unmatched sample mask entries.")

if (!all(as_flag(meta_all$subject_key_verified))) {
  stop("At least one subject key is not verified; inspect sample_map before proceeding.")
}
if (anyNA(meta_all$subject_id) || uniqueN(meta_all$subject_id) != 316L) {
  stop("Expected 316 unique verified subject IDs in PR002628 sample_map.")
}
if (anyDuplicated(meta_all$subject_id)) {
  stop("Repeated subject IDs detected; this script assumes one biological sample per donor.")
}
if (!all(as.character(meta_all$group) == as.character(meta_all$diagnosis))) {
  stop("group and diagnosis fields disagree.")
}

keep <- as_flag(smask$primary_keep) & !as_flag(smask$is_technical_QC)
n_technical_qc_excluded <- sum(as_flag(smask$is_technical_QC))
n_mask_excluded <- sum(!as_flag(smask$primary_keep))
meta <- meta_all[keep]
Xraw <- Xraw_all[meta$sample_id, , drop = FALSE]
meta[, group := trimws(as.character(group))]

observed <- table(factor(meta$group, levels = GROUP_LEVELS))
if (!identical(as.integer(observed), as.integer(EXPECTED_GROUP_COUNTS))) {
  stop(
    "Unexpected PR002628 group counts after sample QC. Expected ",
    paste(names(EXPECTED_GROUP_COUNTS), EXPECTED_GROUP_COUNTS, sep = "=", collapse = "; "),
    "; observed ",
    paste(names(observed), as.integer(observed), sep = "=", collapse = "; ")
  )
}
if (uniqueN(meta$subject_id) != 316L || anyDuplicated(meta$subject_id)) {
  stop("After sample QC, the analysis set is not 316 unique donors.")
}

fm <- fread(feature_mask_file, check.names = FALSE)
required_fm <- c("feature", "primary_keep", "constant", "exact_duplicate_vector")
if (!all(required_fm %in% names(fm))) {
  stop("feature_mask lacks required fields: ",
       paste(setdiff(required_fm, names(fm)), collapse = ", "))
}
fm[, feature := as.character(feature)]
if (anyDuplicated(fm$feature) || !setequal(features, fm$feature)) {
  stop("Feature IDs are duplicated or do not match the source matrix.")
}
fm <- fm[match(features, feature)]

ann <- fread(annotation_file, check.names = FALSE)
required_ann <- c(
  "Metabolite", "metabolite_id", "refmet_name", "Class",
  "Calculated mass", "Base RT (min)", "Adduct"
)
if (!all(required_ann %in% names(ann))) {
  stop("source_annotation lacks expected chemistry fields: ",
       paste(setdiff(required_ann, names(ann)), collapse = ", "))
}
ann[, Metabolite := as.character(Metabolite)]
if (anyDuplicated(ann$Metabolite) || !setequal(features, ann$Metabolite)) {
  stop("Annotation feature IDs are duplicated or do not match source matrix.")
}
ann <- ann[match(features, Metabolite)]

n_nonpositive <- sum(!is.na(Xraw) & Xraw <= 0)
if (n_nonpositive > 0L) {
  log_msg("Converting ", n_nonpositive,
          " non-positive source peak-area values to NA before log2.")
  Xraw[!is.na(Xraw) & Xraw <= 0] <- NA_real_
}
Xlog2 <- log2(Xraw)
Xlog2[!is.finite(Xlog2)] <- NA_real_

# ------------------------------ INPUT AUDIT ----------------------------------
scale_audit <- data.table(
  n_source_samples = nrow(Xraw_all),
  n_analysis_samples = nrow(Xraw),
  n_technical_qc_excluded = n_technical_qc_excluded,
  n_mask_excluded = n_mask_excluded,
  n_features_source = ncol(Xraw),
  n_nonpositive_before_log2 = n_nonpositive,
  n_missing_after_log2 = sum(is.na(Xlog2)),
  source_min_positive = if (any(is.finite(Xraw))) min(Xraw, na.rm = TRUE) else NA_real_,
  source_median_positive = safe_median(as.vector(Xraw)),
  source_max_positive = if (any(is.finite(Xraw))) max(Xraw, na.rm = TRUE) else NA_real_,
  log2_median = safe_median(as.vector(Xlog2)),
  scale_decision = "Source peak-area values; log2 transformed; no undocumented normalization."
)
write_dt(scale_audit,
         file.path(OUT_DIR, "00_INPUT_AUDIT", "SOURCE_SCALE_AUDIT.csv"))

rds_audit <- audit_primary_rds(primary_file, Xlog2, meta$sample_id)
write_dt(rds_audit,
         file.path(OUT_DIR, "00_INPUT_AUDIT", "PRIMARY_RDS_VS_SOURCE_LOG2.csv"))

fm[, duplicate_flag := as_flag(exact_duplicate_vector)]
fm[, primary_flag := as_flag(primary_keep) & !as_flag(constant)]
if (any(fm$duplicate_flag)) {
  log_msg("Warning: duplicate-vector flags found; flagged vectors are excluded from primary analysis.")
}
primary_features <- fm[primary_flag & !duplicate_flag, feature]
if (length(primary_features) < 10L) stop("Too few primary features after feature QC.")
X <- Xlog2[, primary_features, drop = FALSE]
ann_use <- copy(ann[match(colnames(X), Metabolite)])
setnames(ann_use, "Metabolite", "feature")

write_dt(fm, file.path(OUT_DIR, "00_INPUT_AUDIT", "FEATURE_MASK_AUDIT.csv"))
write_dt(fm[fm$duplicate_flag == TRUE],
         file.path(OUT_DIR, "00_INPUT_AUDIT", "DUPLICATE_FEATURES_FLAGGED.csv"))
write_dt(ann, file.path(OUT_DIR, "00_INPUT_AUDIT", "FULL_SOURCE_CHEMICAL_ANNOTATION.csv"))

missing_feature <- data.table(
  feature = colnames(X),
  n_missing = colSums(is.na(X)),
  missing_fraction = colMeans(is.na(X))
)
missing_sample <- data.table(
  sample_id = rownames(X),
  group = meta$group[match(rownames(X), meta$sample_id)],
  n_missing = rowSums(is.na(X)),
  missing_fraction = rowMeans(is.na(X)),
  sample_median_log2 = apply(X, 1, safe_median),
  sample_mean_log2 = apply(X, 1, safe_mean)
)
write_dt(missing_feature,
         file.path(OUT_DIR, "00_INPUT_AUDIT", "FEATURE_MISSINGNESS.csv"))
write_dt(missing_sample,
         file.path(OUT_DIR, "00_INPUT_AUDIT", "SAMPLE_MISSINGNESS_AND_INTENSITY.csv"))

annotation_coverage <- data.table(
  field = c("metabolite_id", "refmet_name", "Class",
            "Calculated mass", "Base RT (min)", "Adduct"),
  n_nonmissing = c(
    sum(!is.na(ann$metabolite_id) & nzchar(as.character(ann$metabolite_id))),
    sum(!is.na(ann$refmet_name) & nzchar(as.character(ann$refmet_name))),
    sum(!is.na(ann$Class) & nzchar(as.character(ann$Class))),
    sum(is.finite(suppressWarnings(as.numeric(ann$`Calculated mass`)))),
    sum(is.finite(suppressWarnings(as.numeric(ann$`Base RT (min)`)))),
    sum(!is.na(ann$Adduct) & nzchar(as.character(ann$Adduct)))
  ),
  n_total = nrow(ann)
)
write_dt(annotation_coverage,
         file.path(OUT_DIR, "00_INPUT_AUDIT", "CHEMICAL_ANNOTATION_COVERAGE.csv"))

refmet_dup <- ann[
  duplicated(refmet_name) | duplicated(refmet_name, fromLast = TRUE),
  .(Metabolite, metabolite_id, refmet_name, Class,
    `Calculated mass`, `Base RT (min)`, Adduct)
]
write_dt(refmet_dup,
         file.path(OUT_DIR, "00_INPUT_AUDIT", "DUPLICATE_REFMET_LABELS_RETAINED.csv"))

# NAD-related annotation label screen only; this is not a direct NAD assay.
nad_screen <- ann[
  grepl("NAD|nicotinamide|nicotinic|NMN|riboside|NADH|NADP",
        paste(Metabolite, refmet_name), ignore.case = TRUE)
]
if (nrow(nad_screen)) {
  nad_screen[, interpretation := paste(
    "Annotation-label screen only; this lipidomics assay does not quantify",
    "NAD pools, NADH/NAD+ ratio or metabolic flux."
  )]
}
write_dt(nad_screen,
         file.path(OUT_DIR, "01_FEATURE_LEVEL", "NAD_RELATED_ANNOTATION_LABEL_SCREEN.csv"))

# ------------------------------ DIFFERENTIAL ---------------------------------
contrasts <- list(
  c("SymptomaticAD_vs_Control", "Symptomatic AD", "Control"),
  c("AsymptomaticAD_vs_Control", "Asymptomatic AD", "Control"),
  c("SymptomaticAD_vs_AsymptomaticAD", "Symptomatic AD", "Asymptomatic AD")
)
tests <- run_feature_tests(X, meta, GROUP_LEVELS, contrasts)

ann_small <- ann[, .(
  feature = Metabolite, metabolite_id, refmet_name, Class,
  calculated_mass = `Calculated mass`,
  retention_time_min = `Base RT (min)`, Adduct
)]
omni <- merge(tests$omnibus, ann_small, by = "feature",
              all.x = TRUE, sort = FALSE)
write_dt(omni,
         file.path(OUT_DIR, "01_FEATURE_LEVEL", "WELCH_OMNIBUS_FEATURES.csv"))
write_dt(tests$kruskal,
         file.path(OUT_DIR, "01_FEATURE_LEVEL", "KRUSKAL_WALLIS_SENSITIVITY.csv"))
for (nm in names(tests$pairwise)) {
  cr <- merge(tests$pairwise[[nm]], ann_small, by = "feature",
              all.x = TRUE, sort = FALSE)
  write_dt(cr, file.path(OUT_DIR, "01_FEATURE_LEVEL", paste0("WELCH_", nm, ".csv")))
}

desc <- rbindlist(lapply(GROUP_LEVELS, function(gr) {
  idx <- meta$group == gr
  data.table(
    feature = colnames(X),
    group = gr,
    n = colSums(is.finite(X[idx, , drop = FALSE])),
    mean_log2 = apply(X[idx, , drop = FALSE], 2, safe_mean),
    sd_log2 = apply(X[idx, , drop = FALSE], 2, safe_sd)
  )
}))
desc <- merge(desc, ann_small, by = "feature", all.x = TRUE, sort = FALSE)
write_dt(desc,
         file.path(OUT_DIR, "01_FEATURE_LEVEL", "FEATURE_GROUP_DESCRIPTIVES.csv"))

class_res <- run_class_scores(X, meta, ann, GROUP_LEVELS, contrasts)
if (!is.null(class_res)) {
  class_dir <- file.path(OUT_DIR, "02_LIPID_CLASS_LEVEL")
  write_dt(class_res$class_map,
           file.path(class_dir, "LIPID_CLASS_FEATURE_MAP.csv"))
  write_dt(as.data.table(class_res$score, keep.rownames = "sample_id"),
           file.path(class_dir, "SAMPLE_LEVEL_LIPID_CLASS_SCORES.csv"))
  write_dt(class_res$tests$omnibus,
           file.path(class_dir, "LIPID_CLASS_SCORE_WELCH_OMNIBUS.csv"))
  write_dt(class_res$tests$kruskal,
           file.path(class_dir, "LIPID_CLASS_SCORE_KRUSKAL_SENSITIVITY.csv"))
  for (nm in names(class_res$tests$pairwise)) {
    write_dt(class_res$tests$pairwise[[nm]],
             file.path(class_dir, paste0("LIPID_CLASS_SCORE_", nm, ".csv")))
  }
} else {
  log_msg("No usable source lipid classes; class-level analysis skipped.")
}

if (RUN_FIGURES) {
  save_figures(X, meta, tests, file.path(OUT_DIR, "03_FIGURES"))
}

# ----------------------------- SUMMARY / REPORT -------------------------------
group_summary <- data.table(
  group = GROUP_LEVELS,
  n_samples = as.integer(observed[GROUP_LEVELS])
)
write_dt(group_summary,
         file.path(OUT_DIR, "00_INPUT_AUDIT", "ANALYSIS_GROUP_COUNTS.csv"))

summary_table <- data.table(
  analysis = c("Feature-level Welch omnibus", "Feature-level Kruskal-Wallis"),
  n_features = c(ncol(X), ncol(X)),
  n_FDR_lt_0_05 = c(
    sum(tests$omnibus$q_BH < 0.05, na.rm = TRUE),
    sum(tests$kruskal$q_BH < 0.05, na.rm = TRUE)
  ),
  min_P = c(
    suppressWarnings(min(tests$omnibus$welch_p, na.rm = TRUE)),
    suppressWarnings(min(tests$kruskal$kruskal_p, na.rm = TRUE))
  ),
  min_FDR = c(
    suppressWarnings(min(tests$omnibus$q_BH, na.rm = TRUE)),
    suppressWarnings(min(tests$kruskal$q_BH, na.rm = TRUE))
  )
)
write_dt(summary_table,
         file.path(OUT_DIR, "04_REPORT", "PR002628_ANALYSIS_SUMMARY.csv"))

report <- c(
  "RESULT 2.4 | PR002628 HUMAN AD BRAIN LIPIDOME",
  paste("Generated:", Sys.time()),
  "",
  "Primary analysis:",
  "- 316 unique verified donors were required and checked.",
  "- Expected groups: Control=92, Asymptomatic AD=77, Symptomatic AD=147.",
  "- Source peak-area values were log2 transformed.",
  "- Feature-wise available-case analysis was used; no inferential imputation.",
  "- Welch one-way ANOVA and pairwise Welch t-tests were performed.",
  "- Kruskal-Wallis tests were retained as sensitivity analyses.",
  "- BH correction was performed within the omnibus family and each pairwise contrast.",
  "- An additional BH correction across all three pairwise contrast families was exported.",
  "- Source metabolite IDs, RefMet names, lipid classes, calculated masses,",
  "  retention times and adduct labels were retained as provided.",
  "",
  "Important limitations:",
  "- No age, sex, APOE, MMSE, CERAD or Braak covariate adjustment was performed",
  "  because these validated fields are not present in the supplied sample map.",
  "- This is a brain lipidomics assay, not a direct NAD+, NADH/NAD+ ratio or flux assay.",
  "- Duplicate RefMet labels were retained as separate source features.",
  "- Chemical identities are source annotations and are not upgraded to MS/MS-confirmed status.",
  "- Cross-dataset integration with DATA614 is a separate subsequent step.",
  "",
  "See 00_INPUT_AUDIT, 01_FEATURE_LEVEL, 02_LIPID_CLASS_LEVEL, 03_FIGURES and 04_REPORT."
)
writeLines(report, file.path(OUT_DIR, "04_REPORT", "STAGE2_4_REPORT.txt"))
writeLines(capture.output(sessionInfo()),
           file.path(OUT_DIR, "04_REPORT", "SESSION_INFO.txt"))
log_msg("STAGE 2.4 v1.1.1 COMPLETED")
log_msg("Output directory: ", OUT_DIR)
cat("\nSTAGE 2.4 completed.\nOutput: ", OUT_DIR, "\n")
###############################################################################
# END
###############################################################################
