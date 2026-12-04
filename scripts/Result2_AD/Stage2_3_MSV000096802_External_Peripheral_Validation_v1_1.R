###############################################################################
# RESULT 2.3 | MSV000096802 EXTERNAL PERIPHERAL METABOLOMICS VALIDATION
# Version: 1.1.0
#
# Purpose
#   1. Analyze positive and negative ion modes separately.
#   2. Exclude QC injections from disease-group inference.
#   3. Exclude exact duplicate abundance vectors from primary feature tests.
#   4. Retain duplicate-inclusive sensitivity analyses.
#   5. Use source intensity values with log2 transformation only.
#   6. Produce feature-level, class-level, sensitivity, QC and figure outputs.
#
# Input directory:
# @AD8_ROOT@/Data_Organized_By_Dataset_20261110_v2/AD_processed_MSV000096802
#
# Required files per ion mode:
#   AD_processed_MSV000096802__MSV000096802_pos__source_matrix.csv.gz
#   AD_processed_MSV000096802__MSV000096802_pos__sample_map.csv
#   AD_processed_MSV000096802__MSV000096802_pos__sample_mask.csv
#   AD_processed_MSV000096802__MSV000096802_pos__feature_mask.csv
#   AD_processed_MSV000096802__MSV000096802_pos__source_annotation.csv
#   AD_processed_MSV000096802__MSV000096802_pos__primary_matrix.rds
#   (same names with "neg" for negative mode)
#
# IMPORTANT:
#   - The validated sample map does not provide verified subject IDs.
#   - Results are sample/injection-level exploratory comparisons, not
#     participant-level independent inference.
#   - No age/sex adjustment is performed because validated covariates are absent.
#   - Source labels are not equivalent to MS/MS-confirmed chemical identities.
###############################################################################

options(stringsAsFactors = FALSE, scipen = 999)

# ------------------------------- USER SETTINGS -------------------------------
DATA_ROOT <- "@AD8_ROOT@/Data_Organized_By_Dataset_20261110_v2"
INPUT_DIR <- file.path(DATA_ROOT, "AD_processed_MSV000096802")
RESULT_ROOT <- "@AD8_ROOT@/Result2_AD_Global_Metabolic_Remodeling"
OUT_DIR <- file.path(
  RESULT_ROOT,
  "Stage2_3_MSV000096802_External_Peripheral_Validation_v1_1"
)

EXPECTED_GROUP_COUNTS <- c(HC = 22L, MCI = 45L, AD = 91L)
GROUP_LEVELS <- c("HC", "MCI", "AD")
RUN_FIGURES <- TRUE
RUN_DUPLICATE_SENSITIVITY <- TRUE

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
  "00_INPUT_AUDIT", "01_POSITIVE_MODE", "02_NEGATIVE_MODE",
  "03_CLASS_LEVEL", "04_FIGURES", "05_REPORT"
)
for (d in subdirs) {
  dir.create(file.path(OUT_DIR, d), recursive = TRUE, showWarnings = FALSE)
}
LOG_FILE <- file.path(OUT_DIR, "05_REPORT", "RUN_LOG.txt")
if (file.exists(LOG_FILE)) {
  file.rename(LOG_FILE, paste0(LOG_FILE, ".previous_", format(Sys.time(), "%Y%m%d_%H%M%S")))
}

log_msg <- function(...) {
  z <- paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " | ",
              paste(..., collapse = ""))
  cat(z, "\n")
  cat(z, "\n", file = LOG_FILE, append = TRUE)
}
write_dt <- function(x, path) {
  fwrite(as.data.table(x), path, na = "")
}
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
      if (is.matrix(obj[[i]]) || is.data.frame(obj[[i]])) {
        return(as.matrix(obj[[i]]))
      }
    }
  }
  NULL
}

orient_to_samples <- function(M, sample_ids) {
  if (is.null(M) || is.null(rownames(M)) || is.null(colnames(M))) return(NULL)
  row_hits <- sum(rownames(M) %in% sample_ids)
  col_hits <- sum(colnames(M) %in% sample_ids)
  min_hits <- min(5L, max(1L, floor(length(sample_ids) * 0.5)))
  if (row_hits >= col_hits && row_hits >= min_hits) return(M)
  if (col_hits > row_hits && col_hits >= min_hits) return(t(M))
  NULL
}

audit_primary_rds <- function(rds_file, source_log2, sample_ids, mode) {
  obj <- tryCatch(readRDS(rds_file), error = function(e) e)
  if (inherits(obj, "error")) {
    return(data.table(
      mode = mode, status = "RDS_READ_ERROR",
      detail = conditionMessage(obj)
    ))
  }

  M <- orient_to_samples(extract_matrix(obj), sample_ids)
  if (is.null(M)) {
    return(data.table(
      mode = mode, status = "RDS_MATRIX_NOT_ORIENTABLE",
      detail = "Source matrix remains the primary analysis input."
    ))
  }

  suppressWarnings(storage.mode(M) <- "numeric")
  common_samples <- intersect(rownames(M), rownames(source_log2))
  common_features <- intersect(colnames(M), colnames(source_log2))

  if (length(common_samples) < 5L || length(common_features) < 5L) {
    return(data.table(
      mode = mode, status = "INSUFFICIENT_OVERLAP",
      n_common_samples = length(common_samples),
      n_common_features = length(common_features),
      detail = "RDS retained for audit only."
    ))
  }

  A <- as.vector(M[common_samples, common_features, drop = FALSE])
  B <- as.vector(source_log2[common_samples, common_features, drop = FALSE])
  ok <- is.finite(A) & is.finite(B)
  A <- A[ok]
  B <- B[ok]

  data.table(
    mode = mode,
    status = "AUDIT_ONLY_NOT_USED_FOR_PRIMARY_SCALE_DECISION",
    n_common_samples = length(common_samples),
    n_common_features = length(common_features),
    n_paired_values = length(A),
    pearson_r = if (length(A) > 2L) suppressWarnings(cor(A, B)) else NA_real_,
    median_abs_difference = if (length(A)) median(abs(A - B)) else NA_real_,
    rmse = if (length(A)) sqrt(mean((A - B)^2)) else NA_real_,
    rds_median = safe_median(A),
    source_log2_median = safe_median(B),
    detail = "RDS was audited; documented source intensity table was used for primary log2 analysis."
  )
}

# ------------------------------- STATISTICS ----------------------------------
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
      n_HC = as.integer(counts["HC"]),
      n_MCI = as.integer(counts["MCI"]),
      n_AD = as.integer(counts["AD"]),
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
  omni[, welch_q_BH := p.adjust(welch_p, method = "BH")]
  kw <- rbindlist(kw_rows, fill = TRUE)
  kw[, kruskal_q_BH := p.adjust(kruskal_p, method = "BH")]

  pair_list <- list()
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
    pair_list[[nm]] <- cr[order(p)]
  }

  pair_all <- rbindlist(pair_list, fill = TRUE)
  pair_all[, q_BH_global_3_contrasts := p.adjust(p, method = "BH")]
  pair_names <- names(pair_list)
  pair_list <- lapply(pair_names, function(nm) {
    z <- copy(pair_list[[nm]])
    qg <- pair_all[, .(feature, comparison, q_BH_global_3_contrasts)]
    merge(z, qg, by = c("feature", "comparison"), all.x = TRUE, sort = FALSE)[order(p)]
  })
  names(pair_list) <- pair_names

  list(
    omnibus = omni[order(welch_p)],
    pairwise = pair_list,
    kruskal = kw[order(kruskal_p)]
  )
}

# -------------------------- LIPID CLASS UTILITIES -----------------------------
infer_msv_class <- function(x) {
  z <- tolower(trimws(as.character(x)))
  if (grepl("^ce\\(", z)) return("Cholesteryl ester")
  if (grepl("^cer\\(", z)) return("Ceramide")
  if (grepl("^dg\\(", z)) return("Diacylglycerol")
  if (grepl("^gb3", z)) return("Glycosphingolipid")
  if (grepl("^glccer", z)) return("Glucosylceramide")
  if (grepl("^laccer", z)) return("Lactosylceramide")
  if (grepl("^glcsph|sphingosine", z)) return("Sphingoid base")
  if (grepl("^lpc", z)) return("Lysophosphatidylcholine")
  if (grepl("^lpe", z)) return("Lysophosphatidylethanolamine")
  if (grepl("^lpa", z)) return("Lysophosphatidic acid")
  if (grepl("^lpi", z)) return("Lysophosphatidylinositol")
  if (grepl("^lps", z)) return("Lysophosphatidylserine")
  if (grepl("^pc", z)) return("Phosphatidylcholine")
  if (grepl("^pe", z)) return("Phosphatidylethanolamine")
  if (grepl("^pg", z)) return("Phosphatidylglycerol")
  if (grepl("^pi", z)) return("Phosphatidylinositol")
  if (grepl("^ps", z)) return("Phosphatidylserine")
  if (grepl("^sm", z)) return("Sphingomyelin")
  if (grepl("^tg", z)) return("Triacylglycerol")
  if (grepl("^mg", z)) return("Monoacylglycerol")
  if (grepl("carnitine", z)) return("Acylcarnitine")
  if (grepl("^ffa", z)) return("Free fatty acid")
  if (grepl("cholic acid|deoxycholic acid|lithocholic acid|ursodeoxycholic acid", z)) {
    return("Bile acid")
  }
  "Other/Unresolved"
}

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

run_class_scores <- function(X, meta, class_map, group_levels, contrasts, out_dir) {
  class_map <- unique(class_map[feature %in% colnames(X) & !is.na(class) & nzchar(class)])
  classes <- sort(unique(class_map$class))
  if (!length(classes)) {
    log_msg("No usable source-label lipid classes found for class-score analysis.")
    return(NULL)
  }

  Z <- zscore_columns(X)
  score <- matrix(NA_real_, nrow = nrow(X), ncol = length(classes),
                  dimnames = list(rownames(X), classes))
  for (cl in classes) {
    ff <- class_map[class == cl, feature]
    ff <- intersect(ff, colnames(X))
    if (length(ff)) score[, cl] <- rowMeans(Z[, ff, drop = FALSE], na.rm = TRUE)
  }
  score[is.nan(score)] <- NA_real_
  score_dt <- as.data.table(score, keep.rownames = "sample_id")
  write_dt(score_dt, file.path(out_dir, "SAMPLE_LEVEL_CLASS_SCORES.csv"))

  score_res <- run_feature_tests(score, meta, group_levels, contrasts)
  write_dt(score_res$omnibus, file.path(out_dir, "CLASS_SCORE_WELCH_OMNIBUS.csv"))
  write_dt(score_res$kruskal, file.path(out_dir, "CLASS_SCORE_KRUSKAL_SENSITIVITY.csv"))
  for (nm in names(score_res$pairwise)) {
    write_dt(score_res$pairwise[[nm]],
             file.path(out_dir, paste0("CLASS_SCORE_", nm, ".csv")))
  }
  invisible(list(score = score, tests = score_res))
}

# -------------------------------- FIGURES -------------------------------------
save_figures <- function(X, meta, tests, prefix, figure_dir) {
  dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
  g <- factor(meta$group[match(rownames(X), meta$sample_id)],
              levels = GROUP_LEVELS)

  # PCA: median imputation is for visualization only; inferential tests retain NA.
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
      group = as.character(g[match(rownames(pc$x), rownames(X))])
    )
    p <- ggplot(pd, aes(PC1, PC2, colour = group)) +
      geom_point(size = 2.3, alpha = 0.85) +
      labs(title = paste0(prefix, " PCA"),
           x = sprintf("PC1 (%.1f%%)", pct[1]),
           y = sprintf("PC2 (%.1f%%)", pct[2]), colour = "Group") +
      theme_classic(base_size = 12)
    ggsave(file.path(figure_dir, paste0(prefix, "_PCA.png")),
           p, width = 7.5, height = 6, dpi = 400)
    ggsave(file.path(figure_dir, paste0(prefix, "_PCA.pdf")),
           p, width = 7.5, height = 6)
  } else {
    log_msg(prefix, ": PCA skipped; insufficient nonconstant features.")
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
      labs(title = paste(prefix, nm),
           x = "Mean difference on log2 scale",
           y = "-log10(P)", colour = "BH q < 0.05") +
      theme_classic(base_size = 11)
    ggsave(file.path(figure_dir, paste0(prefix, "_", nm, "_volcano.png")),
           p, width = 8, height = 6, dpi = 400)
    ggsave(file.path(figure_dir, paste0(prefix, "_", nm, "_volcano.pdf")),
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
    long[, group := md$group[match(sample_id, md$sample_id)]]
    long[, sample_order := match(sample_id, rownames(H))]
    p <- ggplot(long, aes(x = feature, y = sample_order, fill = z)) +
      geom_tile() + scale_y_reverse() +
      labs(title = paste(prefix, "top 30 omnibus features"),
           x = NULL, y = "Samples ordered by diagnosis", fill = "Feature z") +
      theme_minimal(base_size = 9) +
      theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
            axis.text.y = element_blank(), axis.ticks.y = element_blank())
    ggsave(file.path(figure_dir, paste0(prefix, "_top30_heatmap.png")),
           p, width = 12, height = 9, dpi = 350)
    ggsave(file.path(figure_dir, paste0(prefix, "_top30_heatmap.pdf")),
           p, width = 12, height = 9)
  }
}

# ------------------------------- MAIN ANALYSIS --------------------------------
process_mode <- function(mode) {
  log_msg("========== Processing ", mode, " ion mode ==========")
  prefix <- paste0("MSV000096802_", mode)
  stem <- paste0("AD_processed_MSV000096802__MSV000096802_", mode, "__")

  source_file <- need_file(file.path(INPUT_DIR, paste0(stem, "source_matrix.csv.gz")))
  sample_file <- need_file(file.path(INPUT_DIR, paste0(stem, "sample_map.csv")))
  sample_mask_file <- need_file(file.path(INPUT_DIR, paste0(stem, "sample_mask.csv")))
  feature_mask_file <- need_file(file.path(INPUT_DIR, paste0(stem, "feature_mask.csv")))
  annotation_file <- need_file(file.path(INPUT_DIR, paste0(stem, "source_annotation.csv")))
  primary_file <- need_file(file.path(INPUT_DIR, paste0(stem, "primary_matrix.rds")))

  raw_dt <- fread(source_file, check.names = FALSE)
  if (!"sample_id" %in% names(raw_dt)) stop("source_matrix lacks sample_id: ", mode)
  raw_dt[, sample_id := as.character(sample_id)]
  if (anyDuplicated(raw_dt$sample_id)) stop("Duplicate sample IDs in source matrix: ", mode)
  feature_names <- setdiff(names(raw_dt), "sample_id")
  if (length(feature_names) < 10L) stop("Too few source features: ", mode)

  Xraw_all <- as.matrix(raw_dt[, ..feature_names])
  suppressWarnings(storage.mode(Xraw_all) <- "numeric")
  rownames(Xraw_all) <- raw_dt$sample_id

  meta_all <- fread(sample_file, check.names = FALSE)
  smask <- fread(sample_mask_file, check.names = FALSE)
  if (!all(c("sample_id", "group", "is_qc") %in% names(meta_all))) {
    stop("sample_map must contain sample_id, group and is_qc for ", mode)
  }
  if (!all(c("sample_id", "primary_keep") %in% names(smask))) {
    stop("sample_mask must contain sample_id and primary_keep for ", mode)
  }
  meta_all[, sample_id := as.character(sample_id)]
  smask[, sample_id := as.character(sample_id)]
  if (anyDuplicated(meta_all$sample_id) || anyDuplicated(smask$sample_id)) {
    stop("Duplicate sample IDs in sample_map or sample_mask: ", mode)
  }
  if (!setequal(rownames(Xraw_all), meta_all$sample_id) ||
      !setequal(rownames(Xraw_all), smask$sample_id)) {
    stop("Source matrix/sample_map/sample_mask sample IDs do not match: ", mode)
  }

  meta_all <- meta_all[match(rownames(Xraw_all), sample_id)]
  smask <- smask[match(rownames(Xraw_all), sample_id)]
  if (anyNA(smask$primary_keep)) stop("Unmatched sample mask entries: ", mode)

  keep_sample <- as_flag(smask$primary_keep) & !as_flag(meta_all$is_qc)
  n_qc_excluded <- sum(as_flag(meta_all$is_qc))
  n_mask_excluded <- sum(!as_flag(smask$primary_keep))
  meta <- meta_all[keep_sample]
  Xraw <- Xraw_all[meta$sample_id, , drop = FALSE]

  meta[, group := trimws(as.character(group))]
  observed <- table(factor(meta$group, levels = GROUP_LEVELS))
  if (!identical(as.integer(observed), as.integer(EXPECTED_GROUP_COUNTS))) {
    stop(
      "Unexpected disease-group counts for ", mode, ". Expected ",
      paste(names(EXPECTED_GROUP_COUNTS), EXPECTED_GROUP_COUNTS, sep = "=", collapse = "; "),
      "; observed ",
      paste(names(observed), as.integer(observed), sep = "=", collapse = "; ")
    )
  }

  fm <- fread(feature_mask_file, check.names = FALSE)
  required_fm <- c("feature", "primary_keep", "constant", "exact_duplicate_vector")
  if (!all(required_fm %in% names(fm))) {
    stop("feature_mask lacks required columns for ", mode)
  }
  fm[, feature := as.character(feature)]
  if (anyDuplicated(fm$feature) || !setequal(feature_names, fm$feature)) {
    stop("Feature mask IDs are duplicated or do not match source matrix: ", mode)
  }
  fm <- fm[match(feature_names, feature)]

  ann <- fread(annotation_file, check.names = FALSE)
  if (!"feature" %in% names(ann)) stop("source_annotation lacks feature: ", mode)
  ann[, feature := as.character(feature)]
  if (anyDuplicated(ann$feature) || !all(feature_names %in% ann$feature)) {
    stop("Annotation does not uniquely cover source features: ", mode)
  }
  ann <- ann[match(feature_names, feature)]

  n_nonpositive <- sum(!is.na(Xraw) & Xraw <= 0)
  if (n_nonpositive > 0L) {
    log_msg(mode, ": converting ", n_nonpositive,
            " non-positive source intensities to NA before log2.")
    Xraw[!is.na(Xraw) & Xraw <= 0] <- NA_real_
  }
  Xlog2 <- log2(Xraw)
  Xlog2[!is.finite(Xlog2)] <- NA_real_

  scale_audit <- data.table(
    mode = mode,
    n_source_samples = nrow(Xraw_all),
    n_primary_biological_samples = nrow(Xraw),
    n_qc_excluded = n_qc_excluded,
    n_mask_excluded = n_mask_excluded,
    n_source_features = ncol(Xraw),
    n_nonpositive_before_log2 = n_nonpositive,
    n_missing_after_log2 = sum(is.na(Xlog2)),
    source_min_positive = if (any(is.finite(Xraw))) min(Xraw, na.rm = TRUE) else NA_real_,
    source_median_positive = safe_median(as.vector(Xraw)),
    source_max_positive = if (any(is.finite(Xraw))) max(Xraw, na.rm = TRUE) else NA_real_,
    log2_median = safe_median(as.vector(Xlog2)),
    scale_decision = "Documented source intensity matrix; log2 transformed; no undocumented normalization."
  )
  write_dt(scale_audit,
           file.path(OUT_DIR, "00_INPUT_AUDIT",
                     paste0(mode, "_SOURCE_SCALE_AUDIT.csv")))

  rds_audit <- audit_primary_rds(
    primary_file, Xlog2, meta$sample_id, mode
  )
  write_dt(rds_audit,
           file.path(OUT_DIR, "00_INPUT_AUDIT",
                     paste0(mode, "_PRIMARY_RDS_VS_SOURCE_LOG2.csv")))

  feature_keep <- as_flag(fm$primary_keep) & !as_flag(fm$constant)
  duplicate_flag <- as_flag(fm$exact_duplicate_vector)
  primary_features <- fm$feature[feature_keep & !duplicate_flag]
  all_features <- fm$feature[feature_keep]
  if (length(primary_features) < 10L) {
    stop("Too few primary features after feature mask for ", mode)
  }

  Xmain <- Xlog2[, primary_features, drop = FALSE]
  Xall <- Xlog2[, all_features, drop = FALSE]

  write_dt(fm,
           file.path(OUT_DIR, "00_INPUT_AUDIT",
                     paste0(mode, "_FEATURE_MASK_AUDIT.csv")))
  write_dt(fm[duplicate_flag & feature_keep],
           file.path(OUT_DIR, "00_INPUT_AUDIT",
                     paste0(mode, "_EXACT_DUPLICATE_FEATURES_EXCLUDED_PRIMARY.csv")))

  sample_qc <- data.table(
    sample_id = rownames(Xmain),
    group = meta$group[match(rownames(Xmain), meta$sample_id)],
    n_missing = rowSums(is.na(Xmain)),
    missing_fraction = rowMeans(is.na(Xmain)),
    sample_median_log2 = apply(Xmain, 1, safe_median),
    sample_mean_log2 = apply(Xmain, 1, safe_mean),
    sample_sd_log2 = apply(Xmain, 1, safe_sd)
  )
  write_dt(sample_qc,
           file.path(OUT_DIR, "00_INPUT_AUDIT",
                     paste0(mode, "_SAMPLE_LEVEL_QC.csv")))

  contrasts <- list(
    c("AD_vs_HC", "AD", "HC"),
    c("MCI_vs_HC", "MCI", "HC"),
    c("AD_vs_MCI", "AD", "MCI")
  )
  tests <- run_feature_tests(Xmain, meta, GROUP_LEVELS, contrasts)
  out_mode <- file.path(
    OUT_DIR, if (mode == "pos") "01_POSITIVE_MODE" else "02_NEGATIVE_MODE"
  )

  write_dt(tests$omnibus, file.path(out_mode, "WELCH_OMNIBUS_PRIMARY.csv"))
  write_dt(tests$kruskal, file.path(out_mode, "KRUSKAL_WALLIS_SENSITIVITY.csv"))
  for (nm in names(tests$pairwise)) {
    write_dt(tests$pairwise[[nm]],
             file.path(out_mode, paste0("WELCH_", nm, ".csv")))
  }

  if (RUN_DUPLICATE_SENSITIVITY) {
    sens <- run_feature_tests(Xall, meta, GROUP_LEVELS, contrasts)
    write_dt(sens$omnibus,
             file.path(out_mode, "SENSITIVITY_ALL_FEATURES_WELCH_OMNIBUS.csv"))
    write_dt(sens$kruskal,
             file.path(out_mode, "SENSITIVITY_ALL_FEATURES_KRUSKAL_WALLIS.csv"))
    for (nm in names(sens$pairwise)) {
      write_dt(sens$pairwise[[nm]],
               file.path(out_mode, paste0("SENSITIVITY_ALL_FEATURES_", nm, ".csv")))
    }
  }

  desc <- rbindlist(lapply(GROUP_LEVELS, function(gr) {
    idx <- meta$group == gr
    data.table(
      feature = colnames(Xmain),
      group = gr,
      n = colSums(is.finite(Xmain[idx, , drop = FALSE])),
      mean_log2 = apply(Xmain[idx, , drop = FALSE], 2, safe_mean),
      sd_log2 = apply(Xmain[idx, , drop = FALSE], 2, safe_sd)
    )
  }))
  write_dt(desc, file.path(out_mode, "FEATURE_GROUP_DESCRIPTIVES.csv"))

  class_map <- data.table(
    feature = colnames(Xmain),
    class = vapply(colnames(Xmain), infer_msv_class, character(1)),
    annotation_source = "Inferred from source feature label; not independently MS/MS-confirmed"
  )
  write_dt(class_map, file.path(out_mode, "FEATURE_CLASS_MAPPING.csv"))

  class_out <- file.path(OUT_DIR, "03_CLASS_LEVEL", paste0(mode, "_CLASS"))
  dir.create(class_out, recursive = TRUE, showWarnings = FALSE)
  run_class_scores(Xmain, meta, class_map, GROUP_LEVELS, contrasts, class_out)

  label_text <- if ("feature" %in% names(ann)) ann$feature else feature_names
  nad_hits <- ann[
    grepl("NAD|nicotinamide|nicotinic|NMN|riboside|NADH|NADP|NR\\b",
          feature, ignore.case = TRUE)
  ]
  if (nrow(nad_hits)) {
    nad_hits[, interpretation := paste(
      "Source-label screen only; no direct NAD pool, NADH/NAD+ ratio",
      "or metabolic flux inference."
    )]
  }
  write_dt(nad_hits, file.path(out_mode, "NAD_RELATED_SOURCE_LABEL_SCREEN.csv"))

  if (RUN_FIGURES) {
    save_figures(Xmain, meta, tests, prefix,
                 file.path(OUT_DIR, "04_FIGURES", mode))
  }

  mode_summary <- data.table(
    mode = mode,
    n_source_samples = nrow(Xraw_all),
    n_primary_samples = nrow(Xmain),
    n_HC = sum(meta$group == "HC"),
    n_MCI = sum(meta$group == "MCI"),
    n_AD = sum(meta$group == "AD"),
    n_source_features = ncol(Xraw_all),
    n_primary_features = ncol(Xmain),
    n_duplicate_features_excluded = sum(duplicate_flag & feature_keep),
    n_omnibus_BH_lt_0_05 = sum(tests$omnibus$welch_q_BH < 0.05, na.rm = TRUE)
  )
  log_msg(mode, " completed: primary features=", ncol(Xmain),
          "; omnibus BH<0.05=", mode_summary$n_omnibus_BH_lt_0_05)
  list(summary = mode_summary, tests = tests)
}

# -------------------------------- RUN -----------------------------------------
log_msg("STAGE 2.3 v1.1.0 STARTED")
log_msg("Input directory: ", INPUT_DIR)
log_msg("Output directory: ", OUT_DIR)
log_msg("QC samples excluded from disease-group inference.")
log_msg("Subject IDs are unverified; no participant-level independence claim.")
log_msg("No covariate adjustment is performed.")
if (!dir.exists(INPUT_DIR)) stop("Input directory not found: ", INPUT_DIR)

res_pos <- process_mode("pos")
res_neg <- process_mode("neg")

combined <- rbind(res_pos$summary, res_neg$summary, fill = TRUE)
write_dt(combined, file.path(OUT_DIR, "00_INPUT_AUDIT", "BOTH_ION_MODES_SUMMARY.csv"))

report <- c(
  "RESULT 2.3 | MSV000096802 EXTERNAL PERIPHERAL METABOLOMICS",
  paste("Generated:", Sys.time()),
  "",
  "Primary analysis:",
  "- Positive and negative ion modes were analyzed separately.",
  "- QC injections were excluded using the validated sample map and sample mask.",
  "- Expected primary biological group counts: HC=22, MCI=45, AD=91 per ion mode.",
  "- Source intensity values were log2 transformed after non-positive values were set to NA.",
  "- No undocumented normalization or covariate adjustment was applied.",
  "- Welch one-way ANOVA and Kruskal-Wallis tests were performed at feature level.",
  "- Pairwise Welch t-tests: AD vs HC, MCI vs HC, and AD vs MCI.",
  "- BH correction was performed within each feature-level contrast; an additional",
  "  BH correction across all three pairwise contrast families was also exported.",
  "- Exact duplicate abundance vectors were excluded from primary inference.",
  "- Duplicate-inclusive sensitivity analyses were retained.",
  "",
  "Important limitations:",
  "- Subject IDs are missing/unverified; do not claim participant-level independence.",
  "- No age/sex covariates are available in the validated sample map.",
  "- Source feature labels are not independent MS/MS confirmation.",
  "- No direct NAD+, NADH/NAD+ ratio or metabolic flux is inferred.",
  "- A missing NAD-related source label is not evidence of biological absence.",
  "",
  "See 00_INPUT_AUDIT, mode-specific feature results, class-level results, figures and RUN_LOG.txt."
)
writeLines(report, file.path(OUT_DIR, "05_REPORT", "STAGE2_3_REPORT.txt"))
writeLines(capture.output(sessionInfo()),
           file.path(OUT_DIR, "05_REPORT", "SESSION_INFO.txt"))
log_msg("STAGE 2.3 v1.1.0 COMPLETED")
log_msg("Output directory: ", OUT_DIR)
cat("\nSTAGE 2.3 completed.\nOutput: ", OUT_DIR, "\n")
###############################################################################
# END
###############################################################################
