###############################################################################
# HILIC_HIP_POS_DIFFERENTIAL_ANALYSIS_v1.0.1.R
#
# Result 2 / TgF344-AD hippocampus / HILIC-HIP-positive
# Stage C: genotype, age and genotype-by-age differential analysis
#
# INPUT:
#   Corrected 5,236-feature review package:
#   HILIC_HIP_POS_QC_CORRECTED_5236_REVIEW_v1
#
# ANALYSIS:
#   2 x 2 factorial limma model in biological samples only.
#   WT vs TgF344-AD; 7M vs 22M.
#   Contrasts:
#     1) TgF344-AD vs WT at 7M
#     2) TgF344-AD vs WT at 22M
#     3) 22M vs 7M in WT
#     4) 22M vs 7M in TgF344-AD
#     5) genotype-by-age interaction
#
# SENSITIVITY:
#   Both median-scaled and PQN-normalized matrices are analyzed.
#   No single normalization method is silently declared definitive.
#
# SAFETY / SPEED:
#   - No mzXML, centWave, XCMS grouping, RT alignment or gap filling.
#   - No arbitrary imputation for limma; missing values remain NA.
#   - PCA visualization uses feature-wise median imputation only, documented.
#   - No pathway enrichment until chemical identities are annotated.
#   - Expected to run in seconds to a few minutes.
###############################################################################

options(stringsAsFactors = FALSE, scipen = 999)

# ================================ SETTINGS ====================================

INPUT_DIR <- "@AD8_ROOT@/HILIC_HIP_POS_QC_CORRECTED_5236_REVIEW_v1"

FEATURE_FILE <- file.path(
  INPUT_DIR, "01_FEATURE_SELECTION", "QC_PASS_FEATURE_LIST_5236.csv"
)
MANIFEST_FILE <- file.path(
  INPUT_DIR, "04_SAMPLE_METADATA", "SAMPLE_MANIFEST_36.csv"
)
MEDIAN_MATRIX_FILE <- file.path(
  INPUT_DIR, "03_NORMALIZATION_CANDIDATES", "MEDIAN_NORMALIZED_MATRIX_5236.csv"
)
PQN_MATRIX_FILE <- file.path(
  INPUT_DIR, "03_NORMALIZATION_CANDIDATES", "PQN_NORMALIZED_MATRIX_5236.csv"
)

OUT_DIR <- "@AD8_ROOT@/Result2_AD_Global_Metabolic_Remodeling/Stage1_3_2_2_1_Raw_MS_Processing_and_NAD_Targeted_Recovery_v1_2_3_ADMODEL_REPAIR/24_HILIC_HIP_POS_DIFFERENTIAL_ANALYSIS_v1_0"

# ================================ OUTPUTS =====================================

SUBDIRS <- c(
  "00_LOGS", "01_DESIGN_QC", "02_MEDIAN_SCALING",
  "03_PQN", "04_NORMALIZATION_SENSITIVITY",
  "05_PCA_QC", "90_REVIEW_PACKAGE"
)
invisible(lapply(file.path(OUT_DIR, SUBDIRS), dir.create,
                 recursive = TRUE, showWarnings = FALSE))
LOG_FILE <- file.path(OUT_DIR, "00_LOGS",
                      "HILIC_HIP_POS_DIFFERENTIAL_ANALYSIS_v1_0_RUN_LOG.txt")

# ================================ PACKAGES ====================================

pkgs <- c("data.table", "limma")
missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) {
  stop("Missing packages: ", paste(missing, collapse = ", "))
}
suppressPackageStartupMessages({
  library(data.table)
  library(limma)
})

# ================================ HELPERS =====================================

log_msg <- function(...) {
  msg <- paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
                " | ", paste(..., collapse = ""))
  cat(msg, "\n")
  cat(msg, "\n", file = LOG_FILE, append = TRUE)
}

assert_file <- function(p) {
  if (!file.exists(p)) stop("Missing input file: ", p)
}

read_matrix <- function(path, sample_codes) {
  d <- fread(path, check.names = FALSE)
  if (!"feature_id" %in% names(d)) stop("No feature_id column in ", path)
  if (anyDuplicated(d$feature_id)) stop("Duplicated feature_id in ", path)
  missing_samples <- setdiff(sample_codes, names(d))
  if (length(missing_samples)) {
    stop("Missing sample columns in ", basename(path), ": ",
         paste(missing_samples, collapse = ", "))
  }
  m <- as.matrix(d[, ..sample_codes])
  storage.mode(m) <- "numeric"
  rownames(m) <- as.character(d$feature_id)
  m[!is.finite(m) | m <= 0] <- NA_real_
  m
}

make_contrasts_safe <- function(design) {
  cn <- colnames(design)
  required <- c("genotypeTgF344_AD", "age22M", "genotypeTgF344_AD.age22M")
  if (!all(required %in% cn)) {
    stop("Unexpected design columns: ", paste(cn, collapse = ", "))
  }
  limma::makeContrasts(
    AD_vs_WT_7M = genotypeTgF344_AD,
    AD_vs_WT_22M = genotypeTgF344_AD + genotypeTgF344_AD.age22M,
    Age_22M_vs_7M_in_WT = age22M,
    Age_22M_vs_7M_in_AD = age22M + genotypeTgF344_AD.age22M,
    Genotype_by_Age_Interaction = genotypeTgF344_AD.age22M,
    levels = design
  )
}

fit_one_method <- function(mat, method_label, design, contrasts, annotation) {
  log_msg("Fitting limma model for ", method_label, ".")
  logmat <- log2(mat)

  # Keep NA values. limma estimates each feature from its observed samples.
  fit <- limma::lmFit(logmat, design)
  fit2 <- limma::contrasts.fit(fit, contrasts)
  fit2 <- limma::eBayes(fit2, trend = TRUE, robust = TRUE)

  out_list <- vector("list", ncol(contrasts))
  names(out_list) <- colnames(contrasts)

  for (cn in colnames(contrasts)) {
    tt <- limma::topTable(
      fit2, coef = cn, number = Inf,
      sort.by = "P", adjust.method = "BH"
    )
    tt$feature_id <- rownames(tt)
    tt <- merge(annotation, as.data.table(tt),
                by = "feature_id", all.y = TRUE, sort = FALSE)
    setorder(tt, P.Value)
    out_list[[cn]] <- tt

    out_path <- file.path(
      OUT_DIR,
      if (method_label == "MEDIAN_SCALING") "02_MEDIAN_SCALING" else "03_PQN",
      paste0(method_label, "_", cn, "_ALL_FEATURES.csv")
    )
    fwrite(tt, out_path)
  }

  summary <- rbindlist(lapply(names(out_list), function(cn) {
    z <- out_list[[cn]]
    data.table(
      normalization = method_label,
      contrast = cn,
      n_features_tested = nrow(z),
      n_FDR_lt_0_05 = sum(z$adj.P.Val < 0.05, na.rm = TRUE),
      n_FDR_lt_0_10 = sum(z$adj.P.Val < 0.10, na.rm = TRUE),
      min_P = suppressWarnings(min(z$P.Value, na.rm = TRUE)),
      min_FDR = suppressWarnings(min(z$adj.P.Val, na.rm = TRUE)),
      median_abs_logFC = median(abs(z$logFC), na.rm = TRUE)
    )
  }))
  list(fit = fit2, tables = out_list, summary = summary)
}

# ================================ PREFLIGHT ===================================

log_msg("Starting HILIC-HIP-positive differential analysis v1.0.1.")
log_msg("R=", getRversion(), " | limma=", packageVersion("limma"))

for (p in c(FEATURE_FILE, MANIFEST_FILE,
            MEDIAN_MATRIX_FILE, PQN_MATRIX_FILE)) assert_file(p)

features <- fread(FEATURE_FILE)
manifest <- fread(MANIFEST_FILE)

required_feature_cols <- c("feature_id", "mzmed", "rtmed")
if (length(setdiff(required_feature_cols, names(features)))) {
  stop("Feature list missing required annotation columns.")
}
required_manifest_cols <- c(
  "sample_code", "sample_type", "sample_group",
  "genotype", "age_months", "sex", "sample_index"
)
if (length(setdiff(required_manifest_cols, names(manifest)))) {
  stop("Sample manifest missing required columns.")
}

bio <- manifest[tolower(sample_type) == "biological"]
setorder(bio, sample_index)
if (nrow(bio) != 30L) stop("Expected 30 biological samples.")
if (uniqueN(bio$sample_code) != 30L) stop("Biological sample IDs are not unique.")

if (any(bio$sex != "Male")) {
  log_msg("WARNING: sex is not uniform; inspect manifest before interpreting.")
}

bio[, genotype := factor(genotype, levels = c("WT", "TgF344_AD"))]
bio[, age := factor(paste0(age_months, "M"), levels = c("7M", "22M"))]
if (anyNA(bio$genotype) || anyNA(bio$age)) {
  stop("Unexpected genotype or age labels.")
}

group_counts <- bio[, .N, by = .(genotype, age)]
write.csv(group_counts,
          file.path(OUT_DIR, "01_DESIGN_QC", "BIOLOGICAL_GROUP_COUNTS.csv"),
          row.names = FALSE)

design <- model.matrix(~ genotype * age, data = as.data.frame(bio))
colnames(design) <- make.names(colnames(design))
if (qr(design)$rank != ncol(design)) stop("Design matrix is not full rank.")
if ((nrow(design) - qr(design)$rank) < 5L) {
  stop("Residual degrees of freedom are too low.")
}
contrasts <- make_contrasts_safe(design)

write.csv(
  as.data.frame(bio),
  file.path(OUT_DIR, "01_DESIGN_QC", "BIOLOGICAL_SAMPLE_DESIGN.csv"),
  row.names = FALSE
)
write.csv(
  data.frame(sample_code = bio$sample_code, design, check.names = FALSE),
  file.path(OUT_DIR, "01_DESIGN_QC", "MODEL_DESIGN_MATRIX.csv"),
  row.names = FALSE
)
contrast_export <- as.data.frame(t(contrasts), check.names = FALSE)
contrast_export$contrast <- rownames(contrast_export)
contrast_export <- contrast_export[, c("contrast", setdiff(names(contrast_export), "contrast")),
                                   drop = FALSE]
write.csv(
  contrast_export,
  file.path(OUT_DIR, "01_DESIGN_QC", "CONTRAST_MATRIX.csv"),
  row.names = FALSE
)

sample_codes <- bio$sample_code
annotation <- as.data.table(features)
annotation[, feature_id := as.character(feature_id)]

log_msg(
  "Preflight passed: 5,236 QC-filtered features expected; biological samples=30; ",
  "group counts: ", paste(paste(group_counts$genotype, group_counts$age,
                                 group_counts$N, sep = "_"),
                           collapse = "; ")
)

median_mat_all <- read_matrix(MEDIAN_MATRIX_FILE, sample_codes)
pqn_mat_all <- read_matrix(PQN_MATRIX_FILE, sample_codes)

if (!setequal(rownames(median_mat_all), annotation$feature_id) ||
    !setequal(rownames(pqn_mat_all), annotation$feature_id)) {
  stop("Feature IDs do not match the corrected 5,236-feature list.")
}
median_mat <- median_mat_all[annotation$feature_id, , drop = FALSE]
pqn_mat <- pqn_mat_all[annotation$feature_id, , drop = FALSE]

# Remove features with fewer than 6 observed biological samples.
keep_median <- rowSums(is.finite(median_mat)) >= 6L
keep_pqn <- rowSums(is.finite(pqn_mat)) >= 6L
keep_common <- keep_median & keep_pqn
if (sum(keep_common) < 1000L) {
  stop("Too few features remain after the minimal observed-value check.")
}
median_mat <- median_mat[keep_common, , drop = FALSE]
pqn_mat <- pqn_mat[keep_common, , drop = FALSE]
annotation <- annotation[match(rownames(median_mat), annotation$feature_id)]

log_msg("Features tested after minimal observation check: ", nrow(median_mat))

# =============================== MODEL FITS ===================================

res_median <- fit_one_method(
  median_mat, "MEDIAN_SCALING", design, contrasts, annotation
)
res_pqn <- fit_one_method(
  pqn_mat, "PQN", design, contrasts, annotation
)

summary_all <- rbind(res_median$summary, res_pqn$summary)
fwrite(summary_all, file.path(OUT_DIR, "90_REVIEW_PACKAGE",
                              "DIFFERENTIAL_ANALYSIS_SUMMARY.csv"))

# ========================= NORMALIZATION SENSITIVITY ==========================

sens <- rbindlist(lapply(colnames(contrasts), function(cn) {
  a <- res_median$tables[[cn]][, .(feature_id, logFC_median = logFC,
                                  FDR_median = adj.P.Val, P_median = P.Value)]
  b <- res_pqn$tables[[cn]][, .(feature_id, logFC_PQN = logFC,
                                FDR_PQN = adj.P.Val, P_PQN = P.Value)]
  z <- merge(a, b, by = "feature_id")
  z[, `:=`(
    direction_concordant = sign(logFC_median) == sign(logFC_PQN),
    significant_median = FDR_median < 0.05,
    significant_PQN = FDR_PQN < 0.05
  )]
  data.table(
    contrast = cn,
    n_features_compared = nrow(z),
    Spearman_logFC = suppressWarnings(
      cor(z$logFC_median, z$logFC_PQN,
          method = "spearman", use = "complete.obs")
    ),
    Pearson_logFC = suppressWarnings(
      cor(z$logFC_median, z$logFC_PQN,
          method = "pearson", use = "complete.obs")
    ),
    direction_concordance_percent =
      mean(z$direction_concordant, na.rm = TRUE) * 100,
    significant_median_FDR05 = sum(z$significant_median, na.rm = TRUE),
    significant_PQN_FDR05 = sum(z$significant_PQN, na.rm = TRUE),
    significant_overlap_FDR05 =
      sum(z$significant_median & z$significant_PQN, na.rm = TRUE)
  )
}))
fwrite(sens, file.path(OUT_DIR, "04_NORMALIZATION_SENSITIVITY",
                       "NORMALIZATION_METHOD_SENSITIVITY_SUMMARY.csv"))

# Full feature-level comparison for each contrast.
for (cn in colnames(contrasts)) {
  a <- res_median$tables[[cn]][, .(
    feature_id, logFC_median = logFC,
    FDR_median = adj.P.Val, P_median = P.Value
  )]
  b <- res_pqn$tables[[cn]][, .(
    feature_id, logFC_PQN = logFC,
    FDR_PQN = adj.P.Val, P_PQN = P.Value
  )]
  z <- merge(a, b, by = "feature_id")
  z[, direction_concordant := sign(logFC_median) == sign(logFC_PQN)]
  fwrite(
    z,
    file.path(OUT_DIR, "04_NORMALIZATION_SENSITIVITY",
              paste0("FEATURE_LEVEL_NORMALIZATION_COMPARISON_", cn, ".csv"))
  )
}

# =============================== PCA QC =======================================

# PCA is descriptive only. Feature-wise median imputation is used only for PCA
# because prcomp cannot accept NA. It is NOT used for differential testing.
run_pca <- function(mat, method_label) {
  logmat <- log2(mat)
  for (i in seq_len(nrow(logmat))) {
    miss <- !is.finite(logmat[i, ])
    if (any(miss)) {
      obs <- logmat[i, !miss]
      if (!length(obs)) {
        logmat[i, ] <- 0
      } else {
        logmat[i, miss] <- median(obs)
      }
    }
  }
  pc <- prcomp(t(logmat), center = TRUE, scale. = FALSE)
  ve <- pc$sdev^2 / sum(pc$sdev^2)
  scores <- data.table(
    sample_code = rownames(pc$x),
    PC1 = pc$x[, 1],
    PC2 = pc$x[, 2],
    PC3 = pc$x[, 3]
  )
  scores <- merge(scores, bio[, .(
    sample_code, genotype, age, sample_group
  )], by = "sample_code", all.x = TRUE, sort = FALSE)
  fwrite(
    scores,
    file.path(OUT_DIR, "05_PCA_QC",
              paste0("PCA_SCORES_", method_label, ".csv"))
  )
  fwrite(
    data.table(
      PC = paste0("PC", seq_along(ve)),
      variance_explained = ve
    ),
    file.path(OUT_DIR, "05_PCA_QC",
              paste0("PCA_VARIANCE_", method_label, ".csv"))
  )
}
run_pca(median_mat, "MEDIAN_SCALING")
run_pca(pqn_mat, "PQN")

# =============================== FINAL ========================================

writeLines(
  c(
    "HILIC-HIP-POSITIVE DIFFERENTIAL ANALYSIS v1.0.1",
    paste0("Completed: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
    paste0("Biological samples: ", nrow(bio)),
    paste0("Features tested: ", nrow(median_mat)),
    "Model: log2 intensity ~ genotype * age",
    "QC samples excluded from differential testing.",
    "Missing values retained as NA for limma; no arbitrary imputation.",
    "PCA only: feature-wise median imputation for visualization.",
    "Both median scaling and PQN were analyzed as normalization sensitivities.",
    "No pathway enrichment: feature chemical identities are not yet established.",
    paste0("Output: ", OUT_DIR)
  ),
  file.path(OUT_DIR, "DIFFERENTIAL_ANALYSIS_v1_0_1_STATUS.txt")
)
file.copy(
  file.path(OUT_DIR, "DIFFERENTIAL_ANALYSIS_v1_0_1_STATUS.txt"),
  file.path(OUT_DIR, "90_REVIEW_PACKAGE",
            "DIFFERENTIAL_ANALYSIS_v1_0_1_STATUS.txt"),
  overwrite = TRUE
)
capture.output(sessionInfo(),
               file = file.path(OUT_DIR, "SESSION_INFO.txt"))

log_msg("COMPLETED. Features tested=", nrow(median_mat),
        "; contrasts=5; normalization methods=2.")
cat("\nDifferential analysis v1.0.1 completed.\nOutput:\n", OUT_DIR, "\n")
cat("Review package:\n", file.path(OUT_DIR, "90_REVIEW_PACKAGE"), "\n")

###############################################################################
# END
###############################################################################
