# =============================================================================
# RESULTS 2 | STAGE 1.3.1.3
# DATA614 INFLUENTIAL-SAMPLE AND ROBUST-NETWORK VALIDATION
# Version 1.0.0
#
# Purpose:
#   Extend the completed Stage 1.3.1.2 stability audit without repeating it.
#   Identify whether the frozen DATA614 correlation network and M01/M02
#   feature partition are sensitive to influential samples or correlation
#   estimator choice, and estimate feature-level module assignment stability.
#
# Analyses:
#   1) Import and audit the completed 212-sample LOO results from Stage 1.3.1.2.
#      The 212 LOO models are NOT rerun.
#   2) Profile all samples with M02 LOO Jaccard < 0.10, including diagnosis,
#      age, sex and within-diagnosis feature-level robust outlier summaries.
#   3) Compare Pearson, Spearman-on-residuals and Tukey-bisquare biweight
#      midcorrelation on the full cohort.
#   4) Recalculate only a small prespecified targeted omission set:
#      sample 72, 99, 133 and the five lowest-M02-Jaccard samples from the
#      imported LOO table. This is not a repeat of the 212-sample LOO analysis.
#   5) Perform diagnosis-stratified bootstrap, preserving Control/MCI/AD
#      sample counts (20/89/103), and estimate frozen-edge recurrence,
#      module Jaccard and feature-level module assignment probabilities.
#   6) Produce figures, audit tables, a final report and a run manifest.
#
# Explicit non-duplication:
#   - Does NOT rerun Stage 1.1 differential models.
#   - Does NOT rerun Stage 1.2 clinical/pathology or interaction models.
#   - Does NOT rerun Stage 1.3.1 feature selection or module-number selection.
#   - Does NOT rerun the 1,000 ordinary bootstrap replicates from Stage 1.3.1.2.
#   - Does NOT rerun the 212 full LOO analyses from Stage 1.3.1.2.
#   - Imports the existing LOO table and uses the frozen Stage 1.3.1 network
#     and module membership as the sole reference.
#
# Interpretation boundaries:
#   - A sample with low M02 LOO Jaccard is a module-influential sample, not
#     automatically a technical outlier or an invalid biological sample.
#   - Spearman is calculated on covariate-residualized feature values. It is
#     not presented as a formal partial-Spearman estimator.
#   - Biweight midcorrelation is a custom Tukey-bisquare robust correlation
#     applied to covariate-residualized feature values.
#   - Bootstrap edge recurrence is descriptive and is not a new BH-FDR test.
#   - Module clustering keeps k=2 fixed; it does not reselect the number of
#     modules. Modules remain exploratory correlation-based feature groups.
#   - Correlation does not establish biochemical flux, causality or reaction.
#
# Data:
#   @AD8_ROOT@/Data_Organized_By_Dataset_20261110_v2/AD_processed_DATA614/
#
# Frozen Stage 1.3.1 results:
#   @AD8_ROOT@/Result2_AD_Global_Metabolic_Remodeling/
#   Stage1_3_1_DATA614_Global_Feature_Network/
#
# Completed Stage 1.3.1.2 results:
#   @AD8_ROOT@/Result2_AD_Global_Metabolic_Remodeling/
#   Stage1_3_1_2_DATA614_Network_Module_Stability/
# =============================================================================

options(stringsAsFactors = FALSE, scipen = 999)

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

# ------------------------------- 1. SETTINGS ---------------------------------
STAGE_VERSION <- "1.0.2"
SEED <- suppressWarnings(as.integer(
  Sys.getenv("DATA614_S1313_SEED", "20261112")
))
if (length(SEED) != 1L || is.na(SEED)) {
  stop("DATA614_S1313_SEED must be a valid integer.")
}

BOOTSTRAP_B <- suppressWarnings(as.integer(
  Sys.getenv("DATA614_S1313_BOOTSTRAP_B", "1000")
))
if (length(BOOTSTRAP_B) != 1L || is.na(BOOTSTRAP_B) ||
    BOOTSTRAP_B < 100L) {
  stop("DATA614_S1313_BOOTSTRAP_B must be an integer >= 100.")
}

CHECKPOINT_EVERY <- suppressWarnings(as.integer(
  Sys.getenv("DATA614_S1313_CHECKPOINT_EVERY", "25")
))
if (length(CHECKPOINT_EVERY) != 1L || is.na(CHECKPOINT_EVERY) ||
    CHECKPOINT_EVERY < 1L) {
  stop("DATA614_S1313_CHECKPOINT_EVERY must be an integer >= 1.")
}

EDGE_RHO_THRESHOLD <- 0.60
M02_SENSITIVE_JACCARD_THRESHOLD <- 0.10
EXPECTED_N <- 212L
EXPECTED_FEATURES <- 607L
EXPECTED_GROUP_COUNTS <- c(Control = 20L, MCI = 89L, AD = 103L)
SAMPLE72_ID <- "72"
PRESPECIFIED_SAMPLE_IDS <- c("72", "99", "133")
TOP_N_TARGETED <- 5L

# ------------------------------- 2. PATHS -------------------------------------
DATA_ROOT <- "@AD8_ROOT@/Data_Organized_By_Dataset_20261110_v2"
RESULT_ROOT <- "@AD8_ROOT@/Result2_AD_Global_Metabolic_Remodeling"
DATA_DIR <- file.path(DATA_ROOT, "AD_processed_DATA614")

STAGE131_DIR <- file.path(
  RESULT_ROOT, "Stage1_3_1_DATA614_Global_Feature_Network"
)
STAGE1312_DIR <- file.path(
  RESULT_ROOT, "Stage1_3_1_2_DATA614_Network_Module_Stability"
)
OUT_DIR <- file.path(
  RESULT_ROOT, "Stage1_3_1_3_DATA614_Influential_Sample_Robust_Network_Validation"
)

DIRS <- c(
  "00_INPUT_AUDIT",
  "01_LOO_INFLUENCE",
  "02_SAMPLE_QC_OUTLIERS",
  "03_CORRELATION_METHODS",
  "04_TARGETED_OMISSION",
  "05_STRATIFIED_BOOTSTRAP",
  "06_FEATURE_MEMBERSHIP",
  "07_FIGURES",
  "08_REPORT",
  "09_CHECKPOINTS"
)
for (d in DIRS) {
  dir.create(file.path(OUT_DIR, d), recursive = TRUE, showWarnings = FALSE)
}

LOG_FILE <- file.path(OUT_DIR, "08_REPORT", "STAGE1_3_1_3_RUN_LOG.txt")
if (file.exists(LOG_FILE)) {
  cat("\n\n", file = LOG_FILE, append = TRUE)
}

log_msg <- function(...) {
  msg <- paste0(
    format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
    " | ",
    paste(..., collapse = "")
  )
  cat(msg, "\n")
  cat(msg, "\n", file = LOG_FILE, append = TRUE)
}

write_dt <- function(x, path) {
  data.table::fwrite(data.table::as.data.table(x), path, na = "")
}

read_required <- function(path, label) {
  if (!file.exists(path)) {
    stop("Required input file not found: ", label, "\nPath: ", path)
  }
  data.table::fread(path, data.table = TRUE, check.names = FALSE)
}

parse_flag <- function(x) {
  if (is.logical(x)) return(!is.na(x) & x)
  z <- tolower(trimws(as.character(x)))
  !is.na(z) & z %in% c("true", "t", "1", "yes", "y")
}

save_plot_all <- function(plot, stem, width = 10, height = 6) {
  fig_dir <- file.path(OUT_DIR, "07_FIGURES")
  ggplot2::ggsave(
    filename = file.path(fig_dir, paste0(stem, ".pdf")),
    plot = plot, width = width, height = height, units = "in"
  )
  ggplot2::ggsave(
    filename = file.path(fig_dir, paste0(stem, "_300dpi.png")),
    plot = plot, width = width, height = height, units = "in",
    dpi = 300, bg = "white"
  )
  ggplot2::ggsave(
    filename = file.path(fig_dir, paste0(stem, "_600dpi.tiff")),
    plot = plot, width = width, height = height, units = "in",
    dpi = 600, compression = "lzw", bg = "white"
  )
}

safe_mad_scale <- function(x) {
  x <- as.numeric(x)
  x <- x[is.finite(x)]
  if (length(x) < 3L) return(NA_real_)
  s1 <- stats::mad(x, center = stats::median(x), constant = 1.4826)
  if (is.finite(s1) && s1 > 1e-12) return(s1)
  s2 <- stats::IQR(x, na.rm = TRUE) / 1.349
  if (is.finite(s2) && s2 > 1e-12) return(s2)
  s3 <- stats::sd(x)
  if (is.finite(s3) && s3 > 1e-12) return(s3)
  NA_real_
}

robust_z_vector <- function(x, reference) {
  x <- as.numeric(x)
  reference <- as.numeric(reference)
  reference <- reference[is.finite(reference)]
  center <- if (length(reference)) stats::median(reference) else NA_real_
  scale_value <- safe_mad_scale(reference)
  if (!is.finite(center) || !is.finite(scale_value) || scale_value <= 0) {
    return(rep(NA_real_, length(x)))
  }
  (x - center) / scale_value
}

# -------------------------- 3. INPUT FILES ------------------------------------
matrix_file <- file.path(
  DATA_DIR, "AD_processed_DATA614__primary_matrix.rds"
)
sample_file <- file.path(
  DATA_DIR, "AD_processed_DATA614__sample_map.csv"
)
sample_mask_file <- file.path(
  DATA_DIR, "AD_processed_DATA614__sample_mask.csv"
)

frozen_cor_file <- file.path(
  STAGE131_DIR, "02_FEATURE_NETWORK",
  "DATA614_COVARIATE_ADJUSTED_CORRELATION_MATRIX.rds"
)
frozen_edges_file <- file.path(
  STAGE131_DIR, "02_FEATURE_NETWORK",
  "DATA614_SELECTED_NETWORK_EDGES_rho060_FDR05.csv"
)
frozen_membership_file <- file.path(
  STAGE131_DIR, "03_FEATURE_MODULES",
  "DATA614_FEATURE_MODULE_MEMBERSHIP.csv"
)
sample_profile_file <- file.path(
  STAGE131_DIR, "01_GLOBAL_FEATURE_PROFILE",
  "DATA614_SAMPLE_GLOBAL_PROFILE.csv"
)

loo_file <- file.path(
  STAGE1312_DIR, "03_LEAVE_ONE_OUT",
  "LEAVE_ONE_SAMPLE_OUT_STABILITY.csv"
)
loo_summary_file <- file.path(
  STAGE1312_DIR, "03_LEAVE_ONE_OUT",
  "LOO_GLOBAL_SUMMARY.csv"
)
sample72_audit_file <- file.path(
  STAGE1312_DIR, "05_SAMPLE72_AUDIT",
  "SAMPLE72_GLOBAL_AUDIT_SUMMARY.csv"
)
sample72_scores_file <- file.path(
  STAGE1312_DIR, "05_SAMPLE72_AUDIT",
  "SAMPLE72_CORRECTED_MODULE_SCORES.csv"
)

required_paths <- c(
  matrix_file, sample_file, frozen_cor_file, frozen_edges_file,
  frozen_membership_file, loo_file
)
missing_paths <- required_paths[!file.exists(required_paths)]
if (length(missing_paths)) {
  stop(
    "Required inputs are missing:\n",
    paste(missing_paths, collapse = "\n"),
    "\nPlease extract the completed Stage 1.3.1 and Stage 1.3.1.2 ZIP files ",
    "into the exact result directories shown above."
  )
}

log_msg("STAGE 1.3.1.3 STARTED")
log_msg("Version: ", STAGE_VERSION)
log_msg("Stratified bootstrap B: ", BOOTSTRAP_B)
log_msg("Seed: ", SEED)
log_msg("No Stage 1.1/1.2 models, ordinary bootstrap or full LOO models will be rerun.")

# ---------------------- 4. READ AND VALIDATE DATA ------------------------------
X <- as.matrix(readRDS(matrix_file))
storage.mode(X) <- "numeric"

if (is.null(rownames(X)) || is.null(colnames(X))) {
  stop("Primary matrix must contain sample row names and feature column names.")
}
rownames(X) <- as.character(rownames(X))
colnames(X) <- as.character(colnames(X))

if (anyDuplicated(rownames(X)) || anyDuplicated(colnames(X))) {
  stop("Duplicate sample IDs or feature IDs detected in the primary matrix.")
}
if (any(!is.finite(X))) {
  stop("Primary matrix contains missing or non-finite values.")
}
if (nrow(X) != EXPECTED_N || ncol(X) != EXPECTED_FEATURES) {
  stop(
    "Unexpected DATA614 dimensions. Expected 212 x 607; observed ",
    nrow(X), " x ", ncol(X), "."
  )
}
features <- colnames(X)

meta <- read_required(sample_file, "DATA614 sample_map")
if (!"sample_id" %in% names(meta)) {
  stop("sample_map has no sample_id column.")
}
meta[, sample_id := as.character(sample_id)]
if (anyDuplicated(meta$sample_id)) {
  stop("Duplicate sample IDs in sample_map.")
}
if (!setequal(rownames(X), meta$sample_id)) {
  stop("Primary matrix and sample_map sample IDs do not match exactly.")
}
meta <- meta[match(rownames(X), sample_id)]
if (!identical(meta$sample_id, rownames(X))) {
  stop("Sample order alignment failed.")
}

diag_col <- if ("Diagnostic" %in% names(meta)) {
  "Diagnostic"
} else if ("group" %in% names(meta)) {
  "group"
} else {
  stop("No Diagnostic/group column found in sample_map.")
}
diag_raw <- trimws(as.character(meta[[diag_col]]))
diag_norm <- gsub("[^a-z0-9]", "", tolower(diag_raw), perl = TRUE)

meta[, diagnosis_std := NA_character_]
meta[diag_norm %in% c("control", "hc", "healthycontrol", "normal"),
     diagnosis_std := "Control"]
meta[diag_norm %in% c("mci", "mildcognitiveimpairment"),
     diagnosis_std := "MCI"]
meta[diag_norm %in% c("ad", "alzheimersdisease", "alzheimerdisease"),
     diagnosis_std := "AD"]

if (anyNA(meta$diagnosis_std)) {
  bad <- unique(diag_raw[is.na(meta$diagnosis_std)])
  write_dt(
    data.table(unmapped_diagnosis = bad),
    file.path(OUT_DIR, "00_INPUT_AUDIT", "UNMAPPED_DIAGNOSIS_LABELS.csv")
  )
  stop("Unmapped diagnosis labels detected; see 00_INPUT_AUDIT.")
}

meta[, diagnosis_std := factor(
  diagnosis_std, levels = c("Control", "MCI", "AD")
)]
if (!all(c("Age", "Sex") %in% names(meta))) {
  stop("Age and Sex are required for covariate residualization.")
}
meta[, Age := suppressWarnings(as.numeric(Age))]
meta[, Sex := factor(trimws(as.character(Sex)))]
if (anyNA(meta$Age) || anyNA(meta$Sex)) {
  stop("Missing Age or Sex values detected.")
}
sex_levels <- levels(meta$Sex)

group_counts <- meta[, .N, by = diagnosis_std][order(diagnosis_std)]
group_counts_out <- copy(group_counts)
setnames(group_counts_out, "N", "observed_n")
expected_groups <- data.table(
  diagnosis_std = factor(
    names(EXPECTED_GROUP_COUNTS),
    levels = c("Control", "MCI", "AD")
  ),
  expected_n = as.integer(EXPECTED_GROUP_COUNTS)
)
group_check <- merge(
  expected_groups, group_counts_out,
  by = "diagnosis_std", all = TRUE, sort = FALSE
)
group_check[, matches_expected := expected_n == observed_n]
write_dt(
  group_check,
  file.path(OUT_DIR, "00_INPUT_AUDIT", "DIAGNOSIS_GROUP_COUNT_VALIDATION.csv")
)
if (anyNA(group_check$matches_expected) || !all(group_check$matches_expected)) {
  stop("Diagnosis counts do not match frozen DATA614 counts (20/89/103).")
}

sample_mask <- NULL
if (file.exists(sample_mask_file)) {
  sample_mask <- read_required(sample_mask_file, "DATA614 sample mask")
  if (!"sample_id" %in% names(sample_mask)) {
    stop("Sample mask exists but has no sample_id column.")
  }
  sample_mask[, sample_id := as.character(sample_id)]
  if (anyDuplicated(sample_mask$sample_id) ||
      !setequal(sample_mask$sample_id, meta$sample_id)) {
    stop("Sample mask IDs are duplicated or do not match the primary matrix.")
  }
  sample_mask <- sample_mask[match(meta$sample_id, sample_id)]
}

# ---------------------- 5. READ FROZEN NETWORK OBJECTS -------------------------
C_ref <- as.matrix(readRDS(frozen_cor_file))
storage.mode(C_ref) <- "numeric"
if (is.null(rownames(C_ref)) || is.null(colnames(C_ref))) {
  stop("Frozen correlation matrix lacks feature dimnames.")
}
rownames(C_ref) <- as.character(rownames(C_ref))
colnames(C_ref) <- as.character(colnames(C_ref))
if (!setequal(rownames(C_ref), features) ||
    !setequal(colnames(C_ref), features)) {
  stop("Frozen correlation matrix features do not match the 607 matrix features.")
}
C_ref <- C_ref[features, features, drop = FALSE]
if (any(!is.finite(C_ref))) {
  stop("Frozen correlation matrix contains non-finite values.")
}

edges <- read_required(frozen_edges_file, "Frozen selected network edges")
edge_required <- c(
  "feature_1", "feature_2", "rho_adjusted", "FDR_BH_all_pairs"
)
if (!all(edge_required %in% names(edges))) {
  stop("Frozen edge table lacks required columns.")
}
edges[, feature_1 := as.character(feature_1)]
edges[, feature_2 := as.character(feature_2)]
edges[, rho_adjusted := as.numeric(rho_adjusted)]
edges[, FDR_BH_all_pairs := as.numeric(FDR_BH_all_pairs)]
if (anyNA(edges$rho_adjusted)) {
  stop("Frozen edge correlations contain missing values.")
}
edge_i <- match(edges$feature_1, features)
edge_j <- match(edges$feature_2, features)
if (anyNA(edge_i) || anyNA(edge_j) || any(edge_i == edge_j)) {
  stop("Frozen edge table contains invalid feature pairs.")
}
edge_index <- cbind(edge_i, edge_j)

membership <- read_required(
  frozen_membership_file, "Frozen feature-module membership"
)
if (!all(c("feature_id", "module_id") %in% names(membership))) {
  stop("Frozen module membership requires feature_id and module_id.")
}
membership[, feature_id := as.character(feature_id)]
membership[, module_id := as.character(module_id)]
if (anyDuplicated(membership$feature_id) ||
    !setequal(membership$feature_id, features)) {
  stop("Frozen module membership must cover each feature exactly once.")
}
membership <- membership[match(features, feature_id)]
ref_module <- setNames(membership$module_id, membership$feature_id)
if (!all(c("M01", "M02") %in% unique(membership$module_id)) ||
    length(unique(membership$module_id)) != 2L) {
  stop("Expected exactly two frozen modules: M01 and M02.")
}
ref_module_sizes <- membership[, .N, by = module_id][order(module_id)]
write_dt(
  ref_module_sizes,
  file.path(OUT_DIR, "00_INPUT_AUDIT", "FROZEN_MODULE_SIZE_REFERENCE.csv")
)

loo <- read_required(loo_file, "Completed Stage 1.3.1.2 LOO table")
loo_required <- c(
  "omitted_sample_id", "omitted_diagnosis", "omitted_age",
  "omitted_sex", "status", "frozen_edge_retained_absrho060_fraction",
  "M01_jaccard", "M02_jaccard"
)
if (!all(loo_required %in% names(loo))) {
  stop("Completed LOO table lacks required columns.")
}
loo[, omitted_sample_id := as.character(omitted_sample_id)]
loo[, M02_jaccard := as.numeric(M02_jaccard)]
loo[, M01_jaccard := as.numeric(M01_jaccard)]
if (anyDuplicated(loo$omitted_sample_id) ||
    !setequal(loo$omitted_sample_id, meta$sample_id)) {
  stop("Imported LOO table must contain exactly one row for each of 212 samples.")
}
if (sum(loo$status == "SUCCESS", na.rm = TRUE) != EXPECTED_N) {
  stop("The completed LOO table does not contain 212 successful iterations.")
}

sample_profile <- NULL
if (file.exists(sample_profile_file)) {
  sample_profile <- read_required(sample_profile_file, "Stage 1.3.1 sample profile")
  if (!"sample_id" %in% names(sample_profile)) {
    stop("Stage 1.3.1 sample profile lacks sample_id.")
  }
  sample_profile[, sample_id := as.character(sample_id)]
  if (anyDuplicated(sample_profile$sample_id)) {
    stop("Duplicate sample IDs in Stage 1.3.1 sample profile.")
  }
}

# ------------------------ 6. CORE ANALYSIS FUNCTIONS ---------------------------
residualize_matrix <- function(X_sub, meta_sub, sex_levels_use) {
  md <- as.data.frame(meta_sub)
  md$diagnosis_std <- factor(
    as.character(md$diagnosis_std),
    levels = c("Control", "MCI", "AD")
  )
  md$Age <- as.numeric(md$Age)
  md$Sex <- factor(as.character(md$Sex), levels = sex_levels_use)

  if (anyNA(md$diagnosis_std) || anyNA(md$Age) || anyNA(md$Sex)) {
    stop("Missing diagnosis, age or sex in residualization subset.")
  }

  design <- stats::model.matrix(
    ~ diagnosis_std + Age + Sex,
    data = md
  )
  q_design <- qr(design, tol = 1e-10)
  if (q_design$rank < ncol(design)) {
    stop(
      "Residualization design is rank deficient: rank ",
      q_design$rank, " of ", ncol(design), "."
    )
  }

  R <- qr.resid(q_design, X_sub)
  R <- as.matrix(R)
  storage.mode(R) <- "numeric"
  colnames(R) <- colnames(X_sub)
  if (any(!is.finite(R))) {
    stop("Residualization generated non-finite values.")
  }
  list(residuals = R, design_rank = q_design$rank)
}

bicor_from_residuals <- function(R) {
  R <- as.matrix(R)
  p <- ncol(R)
  center <- apply(R, 2, stats::median)
  scale_value <- apply(R, 2, safe_mad_scale)

  U <- sweep(sweep(R, 2, center, "-"), 2, 9 * scale_value, "/")
  W <- (1 - U^2)^2
  W[!is.finite(U) | abs(U) >= 1] <- 0
  Z <- sweep(R, 2, center, "-") * W

  cross <- crossprod(Z)
  denom <- sqrt(outer(diag(cross), diag(cross)))
  C <- cross / denom
  C[!is.finite(C)] <- 0
  C[C > 1] <- 1
  C[C < -1] <- -1
  C <- (C + t(C)) / 2
  diag(C) <- 1
  dimnames(C) <- list(colnames(R), colnames(R))
  if (nrow(C) != p) stop("Biweight correlation matrix dimension error.")
  C
}

correlation_from_residuals <- function(R, method = "pearson") {
  if (method == "pearson") {
    C <- stats::cor(R, method = "pearson")
  } else if (method == "spearman") {
    C <- stats::cor(R, method = "spearman")
  } else if (method == "biweight") {
    C <- bicor_from_residuals(R)
  } else {
    stop("Unknown correlation method: ", method)
  }
  C <- as.matrix(C)
  C[!is.finite(C)] <- 0
  C <- (C + t(C)) / 2
  C[C > 1] <- 1
  C[C < -1] <- -1
  diag(C) <- 1
  dimnames(C) <- list(colnames(R), colnames(R))
  C
}

cluster_from_correlation <- function(C, k = 2L) {
  D <- (1 - C) / 2
  D[D < 0] <- 0
  D[D > 1] <- 1
  diag(D) <- 0
  hc <- stats::hclust(stats::as.dist(D), method = "average")
  cl <- stats::cutree(hc, k = k)
  names(cl) <- rownames(C)
  cl
}

match_cluster_to_frozen <- function(ref_labels, test_labels, feature_order) {
  ref <- as.character(ref_labels[feature_order])
  test <- as.character(test_labels[feature_order])
  test_ids <- sort(unique(test))
  ref_ids <- c("M01", "M02")

  if (anyNA(ref) || anyNA(test) || length(test_ids) != 2L) {
    return(list(
      aligned = setNames(rep(NA_character_, length(feature_order)), feature_order),
      jaccard = c(M01 = NA_real_, M02 = NA_real_),
      mapping = c("1" = NA_character_, "2" = NA_character_)
    ))
  }

  J <- matrix(
    0, nrow = 2, ncol = 2,
    dimnames = list(ref_ids, test_ids)
  )
  for (i in seq_along(ref_ids)) {
    for (j in seq_along(test_ids)) {
      a <- ref == ref_ids[i]
      b <- test == test_ids[j]
      denom <- sum(a | b)
      J[i, j] <- if (denom > 0) sum(a & b) / denom else NA_real_
    }
  }

  direct <- J["M01", test_ids[1]] + J["M02", test_ids[2]]
  swapped <- J["M01", test_ids[2]] + J["M02", test_ids[1]]
  if (is.finite(direct) && direct >= swapped) {
    map_values <- c("M01", "M02")
    jac <- c(
      M01 = J["M01", test_ids[1]],
      M02 = J["M02", test_ids[2]]
    )
  } else {
    map_values <- c("M02", "M01")
    jac <- c(
      M01 = J["M01", test_ids[2]],
      M02 = J["M02", test_ids[1]]
    )
  }
  mapping <- setNames(map_values, test_ids)
  aligned <- unname(mapping[test])
  names(aligned) <- feature_order
  list(aligned = aligned, jaccard = jac, mapping = mapping)
}

network_metrics <- function(C, method_label, ref_C = C_ref) {
  r <- as.numeric(C[edge_index])
  ref_r <- edges$rho_adjusted
  same_sign <- sign(r) == sign(ref_r)
  retained <- same_sign & abs(r) >= EDGE_RHO_THRESHOLD

  upper <- upper.tri(C)
  ref_upper <- ref_C[upper]
  test_upper <- C[upper]
  corr_upper <- suppressWarnings(
    stats::cor(test_upper, ref_upper, method = "spearman")
  )
  edge_spearman <- suppressWarnings(
    stats::cor(r, ref_r, method = "spearman")
  )
  module_raw <- cluster_from_correlation(C, k = 2L)
  module_match <- match_cluster_to_frozen(ref_module, module_raw, features)
  module_sizes <- table(factor(
    module_match$aligned, levels = c("M01", "M02")
  ))

  data.table(
    method = method_label,
    n_frozen_edges = length(r),
    frozen_edge_same_sign_fraction = mean(same_sign, na.rm = TRUE),
    frozen_edge_retained_absrho060_fraction = mean(retained, na.rm = TRUE),
    frozen_edge_spearman_rho = edge_spearman,
    median_abs_difference_on_frozen_edges = median(abs(r - ref_r), na.rm = TRUE),
    mean_abs_difference_on_all_pairs = mean(abs(test_upper - ref_upper), na.rm = TRUE),
    spearman_correlation_all_pairs_vs_frozen = corr_upper,
    n_all_pairs_absrho060 = sum(abs(test_upper) >= EDGE_RHO_THRESHOLD),
    M01_jaccard = unname(module_match$jaccard["M01"]),
    M02_jaccard = unname(module_match$jaccard["M02"]),
    M01_n_features = as.integer(module_sizes["M01"]),
    M02_n_features = as.integer(module_sizes["M02"])
  )
}

# ------------------ 7. REPRODUCE THE FROZEN PEARSON BASELINE -------------------
base_res <- residualize_matrix(X, meta, sex_levels)
C_pearson <- correlation_from_residuals(base_res$residuals, "pearson")
max_abs_diff <- max(abs(C_pearson - C_ref))
mean_abs_diff <- mean(abs(C_pearson - C_ref))

baseline_check <- data.table(
  n_samples = nrow(X),
  n_features = ncol(X),
  max_absolute_difference_vs_frozen_C = max_abs_diff,
  mean_absolute_difference_vs_frozen_C = mean_abs_diff,
  tolerance = 1e-6,
  reproduced_within_tolerance = max_abs_diff <= 1e-6
)
write_dt(
  baseline_check,
  file.path(OUT_DIR, "00_INPUT_AUDIT", "FROZEN_PEARSON_BASELINE_REPRODUCTION.csv")
)
if (max_abs_diff > 1e-6) {
  stop(
    "Pearson baseline does not reproduce frozen Stage 1.3.1 matrix. ",
    "Maximum absolute difference = ", signif(max_abs_diff, 8),
    ". Stop and investigate input alignment."
  )
}
log_msg("Frozen Pearson baseline reproduced; max abs difference = ",
        format(max_abs_diff, scientific = TRUE))

# ------------------ 8. IMPORT AND AUDIT COMPLETED LOO RESULTS ------------------
loo_audit <- merge(
  loo,
  meta[, .(
    sample_id,
    diagnosis_current = as.character(diagnosis_std),
    age_current = Age,
    sex_current = as.character(Sex)
  )],
  by.x = "omitted_sample_id",
  by.y = "sample_id",
  all.x = TRUE,
  sort = FALSE
)
if (anyNA(loo_audit$diagnosis_current)) {
  stop("LOO sample IDs could not be matched to current sample metadata.")
}
loo_audit[, diagnosis_matches := (
  as.character(omitted_diagnosis) == diagnosis_current
)]
loo_audit[, age_matches := (
  as.numeric(omitted_age) == age_current
)]
loo_audit[, sex_matches := (
  as.character(omitted_sex) == sex_current
)]
if (any(!loo_audit$diagnosis_matches, na.rm = TRUE) ||
    any(!loo_audit$age_matches, na.rm = TRUE) ||
    any(!loo_audit$sex_matches, na.rm = TRUE)) {
  stop("Imported LOO metadata does not match the current DATA614 sample map.")
}

loo_audit[, M02_sensitive := (
  is.finite(M02_jaccard) &
    M02_jaccard < M02_SENSITIVE_JACCARD_THRESHOLD
)]
loo_audit[, edge_influence_rank := frank(
  -frozen_edge_retained_absrho060_fraction,
  ties.method = "min"
)]
loo_audit[, M02_influence_rank := frank(
  M02_jaccard,
  ties.method = "min"
)]
setorder(loo_audit, M02_jaccard, frozen_edge_retained_absrho060_fraction)

write_dt(
  loo_audit,
  file.path(OUT_DIR, "01_LOO_INFLUENCE", "IMPORTED_LOO_INFLUENCE_ALL_212_SAMPLES.csv")
)
write_dt(
  loo_audit[M02_sensitive == TRUE],
  file.path(OUT_DIR, "01_LOO_INFLUENCE", "M02_SENSITIVE_SAMPLES_JACCARD_BELOW_0p10.csv")
)

loo_group_summary <- loo_audit[
  ,
  .(
    n_samples = .N,
    n_M02_sensitive = sum(M02_sensitive, na.rm = TRUE),
    fraction_M02_sensitive = mean(M02_sensitive, na.rm = TRUE),
    median_M02_jaccard = median(M02_jaccard, na.rm = TRUE),
    median_M01_jaccard = median(M01_jaccard, na.rm = TRUE),
    median_edge_retention = median(
      frozen_edge_retained_absrho060_fraction, na.rm = TRUE
    )
  ),
  by = diagnosis_current
][order(diagnosis_current)]

write_dt(
  loo_group_summary,
  file.path(OUT_DIR, "01_LOO_INFLUENCE", "M02_SENSITIVITY_BY_DIAGNOSIS.csv")
)

loo_distribution <- loo_audit[
  ,
  .(
    n = .N,
    median = median(M02_jaccard, na.rm = TRUE),
    q25 = as.numeric(stats::quantile(M02_jaccard, 0.25, na.rm = TRUE)),
    q75 = as.numeric(stats::quantile(M02_jaccard, 0.75, na.rm = TRUE)),
    minimum = min(M02_jaccard, na.rm = TRUE),
    maximum = max(M02_jaccard, na.rm = TRUE)
  ),
  by = .(diagnosis_current, M02_sensitive)
]
write_dt(
  loo_distribution,
  file.path(OUT_DIR, "01_LOO_INFLUENCE", "M02_JACCARD_DISTRIBUTION_BY_DIAGNOSIS.csv")
)

n_m02_sensitive <- sum(loo_audit$M02_sensitive, na.rm = TRUE)
log_msg("Imported completed LOO table; M02-sensitive samples (<0.10) = ",
        n_m02_sensitive, ". No LOO models rerun.")

# ---------------------- 9. SAMPLE-LEVEL OUTLIER AUDIT ---------------------------
sample_profile_current <- data.table(
  sample_id = meta$sample_id,
  diagnosis = as.character(meta$diagnosis_std),
  age = meta$Age,
  sex = as.character(meta$Sex),
  sample_median = apply(X, 1, stats::median),
  sample_mean = rowMeans(X),
  sample_sd = apply(X, 1, stats::sd),
  sample_min = apply(X, 1, min),
  sample_max = apply(X, 1, max),
  zero_fraction = rowMeans(X == 0),
  missing_fraction = rowMeans(!is.finite(X))
)

if (!is.null(sample_profile)) {
  profile_cols <- intersect(
    c("sample_id", "sample_median", "sample_mean", "sample_sd",
      "sample_missing_fraction"),
    names(sample_profile)
  )
  profile_check <- merge(
    sample_profile_current,
    sample_profile[, ..profile_cols],
    by = "sample_id",
    all = TRUE,
    suffixes = c("_recomputed", "_stage131")
  )
  write_dt(
    profile_check,
    file.path(OUT_DIR, "02_SAMPLE_QC_OUTLIERS", "SAMPLE_PROFILE_RECOMPUTATION_CHECK.csv")
  )
}

sensitive_ids <- loo_audit[M02_sensitive == TRUE, omitted_sample_id]
targeted_order <- loo_audit[order(M02_jaccard), omitted_sample_id]
targeted_top <- head(targeted_order, TOP_N_TARGETED)
targeted_ids <- unique(c(PRESPECIFIED_SAMPLE_IDS, targeted_top))
targeted_ids <- targeted_ids[targeted_ids %in% meta$sample_id]

# Feature-level robust outlier profile for each M02-sensitive sample.
# Each target is compared with the other samples in the same diagnosis group.
candidate_outlier_rows <- vector("list", length(sensitive_ids))
for (i in seq_along(sensitive_ids)) {
  sid <- sensitive_ids[i]
  target_row <- match(sid, meta$sample_id)
  grp <- as.character(meta$diagnosis_std[target_row])
  peer_rows <- which(
    as.character(meta$diagnosis_std) == grp &
      meta$sample_id != sid
  )
  if (length(peer_rows) < 5L) next

  X_peer <- X[peer_rows, , drop = FALSE]
  feature_center <- apply(X_peer, 2, stats::median)
  feature_scale <- apply(X_peer, 2, safe_mad_scale)
  z <- (as.numeric(X[target_row, ]) - feature_center) / feature_scale
  z[!is.finite(z)] <- NA_real_
  valid <- is.finite(z)

  candidate_outlier_rows[[i]] <- data.table(
    sample_id = sid,
    diagnosis = grp,
    age = meta$Age[target_row],
    sex = as.character(meta$Sex[target_row]),
    n_same_diagnosis_peers = length(peer_rows),
    n_features_valid_robust_z = sum(valid),
    n_features_abs_robust_z_ge_3 = sum(abs(z[valid]) >= 3),
    n_features_abs_robust_z_ge_4 = sum(abs(z[valid]) >= 4),
    median_abs_feature_robust_z = if (any(valid)) {
      median(abs(z[valid]))
    } else {
      NA_real_
    },
    maximum_abs_feature_robust_z = if (any(valid)) {
      max(abs(z[valid]))
    } else {
      NA_real_
    },
    sample_median = median(X[target_row, ]),
    sample_mean = mean(X[target_row, ]),
    sample_sd = sd(X[target_row, ])
  )
}
candidate_outlier_summary <- rbindlist(
  candidate_outlier_rows, fill = TRUE
)
if (nrow(candidate_outlier_summary)) {
  candidate_outlier_summary <- merge(
    candidate_outlier_summary,
    loo_audit[, .(
      sample_id = omitted_sample_id,
      M01_jaccard,
      M02_jaccard,
      frozen_edge_retained_absrho060_fraction
    )],
    by = "sample_id",
    all.x = TRUE
  )
  setorder(candidate_outlier_summary, M02_jaccard)
}
write_dt(
  candidate_outlier_summary,
  file.path(OUT_DIR, "02_SAMPLE_QC_OUTLIERS", "M02_SENSITIVE_SAMPLE_WITHIN_DIAGNOSIS_OUTLIER_AUDIT.csv")
)

# Detailed feature-level robust-z table for sample 72, 99 and 133.
detailed_target_ids <- intersect(
  unique(c(PRESPECIFIED_SAMPLE_IDS, targeted_top)),
  meta$sample_id
)
feature_outlier_list <- list()
for (sid in detailed_target_ids) {
  target_row <- match(sid, meta$sample_id)
  grp <- as.character(meta$diagnosis_std[target_row])
  peer_rows <- which(
    as.character(meta$diagnosis_std) == grp &
      meta$sample_id != sid
  )
  X_peer <- X[peer_rows, , drop = FALSE]
  feature_center <- apply(X_peer, 2, stats::median)
  feature_scale <- apply(X_peer, 2, safe_mad_scale)
  z <- (as.numeric(X[target_row, ]) - feature_center) / feature_scale
  z[!is.finite(z)] <- NA_real_
  feature_outlier_list[[sid]] <- data.table(
    sample_id = sid,
    diagnosis = grp,
    feature_id = features,
    target_value = as.numeric(X[target_row, ]),
    peer_median = feature_center,
    peer_robust_scale = feature_scale,
    robust_z_vs_same_diagnosis_peers = z
  )
}
feature_outlier_detail <- rbindlist(feature_outlier_list, fill = TRUE)
write_dt(
  feature_outlier_detail,
  file.path(OUT_DIR, "02_SAMPLE_QC_OUTLIERS", "TARGETED_SAMPLES_FEATURE_ROBUST_Z.csv")
)

# Sample-mask and technical metadata availability audit.
mask_audit <- data.table(
  source = "sample_map",
  field = names(meta),
  field_type = vapply(meta, function(z) paste(class(z), collapse = "/"), character(1))
)
if (!is.null(sample_mask)) {
  mask_audit <- rbind(
    mask_audit,
    data.table(
      source = "sample_mask",
      field = names(sample_mask),
      field_type = vapply(sample_mask, function(z) paste(class(z), collapse = "/"), character(1))
    ),
    fill = TRUE
  )
}
technical_pattern <- "batch|plate|run|injection|instrument|sequence|technical|qc|lot|acquisition"
technical_fields <- mask_audit[
  grepl(technical_pattern, field, ignore.case = TRUE)
]
if (!nrow(technical_fields)) {
  technical_fields <- data.table(
    source = "availability_check",
    field = "No explicit batch/run/injection/plate/QC field detected in sample_map or sample_mask",
    field_type = "Not available in current metadata"
  )
}
write_dt(
  technical_fields,
  file.path(OUT_DIR, "02_SAMPLE_QC_OUTLIERS", "TECHNICAL_METADATA_AVAILABILITY.csv")
)

if (!is.null(sample_mask)) {
  mask_fields_keep <- intersect(
    c("sample_id", "primary_keep", "is_technical_QC", "warning_only",
      "is_qc", "mask_reason", "reason", "qc_reason"),
    names(sample_mask)
  )
  if (length(mask_fields_keep) > 1L) {
    mask_flag_audit <- merge(
      data.table(sample_id = unique(c(sensitive_ids, PRESPECIFIED_SAMPLE_IDS))),
      sample_mask[, ..mask_fields_keep],
      by = "sample_id",
      all.x = TRUE,
      sort = FALSE
    )
    write_dt(
      mask_flag_audit,
      file.path(OUT_DIR, "02_SAMPLE_QC_OUTLIERS", "M02_SENSITIVE_AND_PRESPECIFIED_SAMPLE_MASK_FLAGS.csv")
    )
  }
}

# Cross-check the previously reported sample-72 audit, without changing its
# original classification or excluding it from the primary matrix.
if (file.exists(sample72_audit_file)) {
  old72 <- read_required(sample72_audit_file, "Previous sample 72 audit")
  new72 <- candidate_outlier_summary[sample_id == SAMPLE72_ID]
  if (nrow(old72) && nrow(new72)) {
    cross72 <- data.table(
      sample_id = SAMPLE72_ID,
      previous_n_AD_reference = if ("n_AD_reference_samples_excluding_sample72" %in% names(old72)) {
        old72$n_AD_reference_samples_excluding_sample72[1]
      } else {
        NA_integer_
      },
      recomputed_n_same_diagnosis_peers = new72$n_same_diagnosis_peers[1],
      previous_n_abs_robust_z_ge_3 = if ("n_AD_features_abs_robust_z_ge_3" %in% names(old72)) {
        old72$n_AD_features_abs_robust_z_ge_3[1]
      } else {
        NA_integer_
      },
      recomputed_n_abs_robust_z_ge_3 = new72$n_features_abs_robust_z_ge_3[1],
      previous_n_abs_robust_z_ge_4 = if ("n_AD_features_abs_robust_z_ge_4" %in% names(old72)) {
        old72$n_AD_features_abs_robust_z_ge_4[1]
      } else {
        NA_integer_
      },
      recomputed_n_abs_robust_z_ge_4 = new72$n_features_abs_robust_z_ge_4[1]
    )
    write_dt(
      cross72,
      file.path(OUT_DIR, "02_SAMPLE_QC_OUTLIERS", "SAMPLE72_PREVIOUS_AUDIT_CROSSCHECK.csv")
    )
  }
}

# -------------------- 10. CORRELATION METHOD COMPARISON -------------------------
method_names <- c("Pearson", "Spearman_residual_rank", "Biweight_midcorrelation")
method_matrices <- list(
  Pearson = C_pearson,
  Spearman_residual_rank = correlation_from_residuals(
    base_res$residuals, "spearman"
  ),
  Biweight_midcorrelation = correlation_from_residuals(
    base_res$residuals, "biweight"
  )
)

method_summary_list <- vector("list", length(method_names))
method_membership_list <- vector("list", length(method_names))
for (i in seq_along(method_names)) {
  method_name <- method_names[i]
  C_method <- method_matrices[[method_name]]
  method_summary_list[[i]] <- network_metrics(C_method, method_name)

  raw_cluster <- cluster_from_correlation(C_method, k = 2L)
  matched <- match_cluster_to_frozen(ref_module, raw_cluster, features)
  method_membership_list[[i]] <- data.table(
    method = method_name,
    feature_id = features,
    frozen_module = unname(ref_module[features]),
    method_module = unname(matched$aligned[features]),
    same_as_frozen = unname(matched$aligned[features]) ==
      unname(ref_module[features])
  )
}
method_summary <- rbindlist(method_summary_list, fill = TRUE)
method_membership <- rbindlist(method_membership_list, fill = TRUE)

write_dt(
  method_summary,
  file.path(OUT_DIR, "03_CORRELATION_METHODS", "CORRELATION_METHOD_NETWORK_AND_MODULE_COMPARISON.csv")
)
write_dt(
  method_membership,
  file.path(OUT_DIR, "03_CORRELATION_METHODS", "CORRELATION_METHOD_FEATURE_MODULE_ASSIGNMENTS.csv")
)

for (method_name in method_names) {
  saveRDS(
    method_matrices[[method_name]],
    file.path(
      OUT_DIR, "03_CORRELATION_METHODS",
      paste0("CORRELATION_MATRIX_", method_name, ".rds")
    )
  )
}

# ---------------------- 11. TARGETED SAMPLE OMISSION ----------------------------
# The 212-sample LOO results have already been completed. Only the prespecified
# three samples and five most M02-sensitive samples are recalculated here.
targeted_summary_rows <- list()
targeted_membership_rows <- list()
target_counter <- 0L

for (sid in targeted_ids) {
  omit_row <- match(sid, meta$sample_id)
  keep_rows <- setdiff(seq_len(nrow(X)), omit_row)
  X_sub <- X[keep_rows, , drop = FALSE]
  meta_sub <- meta[keep_rows]

  res_sub <- residualize_matrix(X_sub, meta_sub, sex_levels)
  for (method_name in method_names) {
    C_sub <- correlation_from_residuals(
      res_sub$residuals,
      if (method_name == "Pearson") "pearson" else
        if (method_name == "Spearman_residual_rank") "spearman" else "biweight"
    )
    met <- network_metrics(C_sub, method_name)
    target_counter <- target_counter + 1L

    loo_row <- loo_audit[omitted_sample_id == sid]
    met[, `:=`(
      omitted_sample_id = sid,
      omitted_diagnosis = as.character(meta$diagnosis_std[omit_row]),
      omitted_age = meta$Age[omit_row],
      omitted_sex = as.character(meta$Sex[omit_row]),
      is_prespecified_sample = sid %in% PRESPECIFIED_SAMPLE_IDS,
      original_LOO_M02_jaccard = loo_row$M02_jaccard[1],
      original_LOO_M01_jaccard = loo_row$M01_jaccard[1],
      original_LOO_edge_retention = loo_row$frozen_edge_retained_absrho060_fraction[1],
      n_remaining = length(keep_rows)
    )]
    targeted_summary_rows[[target_counter]] <- met

    raw_cluster <- cluster_from_correlation(C_sub, k = 2L)
    matched <- match_cluster_to_frozen(ref_module, raw_cluster, features)
    targeted_membership_rows[[target_counter]] <- data.table(
      omitted_sample_id = sid,
      method = method_name,
      feature_id = features,
      frozen_module = unname(ref_module[features]),
      omission_module = unname(matched$aligned[features]),
      same_as_frozen = unname(matched$aligned[features]) ==
        unname(ref_module[features])
    )
  }
  log_msg("Targeted omission completed for sample ", sid, ".")
}

targeted_summary <- rbindlist(targeted_summary_rows, fill = TRUE)
targeted_membership <- rbindlist(targeted_membership_rows, fill = TRUE)
write_dt(
  targeted_summary,
  file.path(OUT_DIR, "04_TARGETED_OMISSION", "TARGETED_SAMPLE_OMISSION_METHOD_COMPARISON.csv")
)
write_dt(
  targeted_membership,
  file.path(OUT_DIR, "04_TARGETED_OMISSION", "TARGETED_SAMPLE_OMISSION_FEATURE_ASSIGNMENTS.csv")
)

# -------------------- 12. DIAGNOSIS-STRATIFIED BOOTSTRAP -------------------------
# Each bootstrap draws with replacement within diagnosis groups and retains
# the original group sizes (Control=20, MCI=89, AD=103).
boot_checkpoint <- file.path(
  OUT_DIR, "09_CHECKPOINTS", "STRATIFIED_BOOTSTRAP_CHECKPOINT.rds"
)
boot_edge_same_sign <- matrix(
  NA, nrow = nrow(edges), ncol = BOOTSTRAP_B
)
boot_edge_retained <- matrix(
  NA, nrow = nrow(edges), ncol = BOOTSTRAP_B
)
boot_feature_code <- matrix(
  NA_integer_, nrow = length(features), ncol = BOOTSTRAP_B,
  dimnames = list(features, NULL)
)
boot_metric_list <- vector("list", BOOTSTRAP_B)
boot_status <- rep("NOT_RUN", BOOTSTRAP_B)
boot_next <- 1L

if (file.exists(boot_checkpoint)) {
  cp <- tryCatch(readRDS(boot_checkpoint), error = function(e) NULL)
  valid_cp <- !is.null(cp) &&
    identical(cp$version, STAGE_VERSION) &&
    identical(cp$B, BOOTSTRAP_B) &&
    identical(cp$seed, SEED) &&
    identical(cp$n_edges, nrow(edges)) &&
    identical(cp$features, features) &&
    identical(cp$sample_ids, rownames(X)) &&
    identical(cp$edge_key, paste(edges$feature_1, edges$feature_2, sep = "|")) &&
    identical(cp$frozen_module, unname(ref_module[features]))
  if (valid_cp) {
    boot_edge_same_sign <- cp$boot_edge_same_sign
    boot_edge_retained <- cp$boot_edge_retained
    boot_feature_code <- cp$boot_feature_code
    boot_metric_list <- cp$boot_metric_list
    boot_status <- cp$boot_status
    boot_next <- cp$next_b
    log_msg("Resuming stratified bootstrap from replicate ", boot_next, ".")
  } else {
    log_msg("Existing stratified bootstrap checkpoint did not match; starting fresh.")
  }
}

group_indices <- split(
  seq_len(nrow(meta)),
  factor(as.character(meta$diagnosis_std), levels = c("Control", "MCI", "AD"))
)
for (g in names(EXPECTED_GROUP_COUNTS)) {
  if (length(group_indices[[g]]) != EXPECTED_GROUP_COUNTS[[g]]) {
    stop("Unexpected diagnosis stratum size for ", g, ".")
  }
}

if (boot_next <= BOOTSTRAP_B) {
  for (b in seq.int(boot_next, BOOTSTRAP_B)) {
    set.seed(SEED + b)
    idx_by_group <- lapply(
      names(EXPECTED_GROUP_COUNTS),
      function(g) sample(
        group_indices[[g]],
        size = length(group_indices[[g]]),
        replace = TRUE
      )
    )
    idx <- unlist(idx_by_group, use.names = FALSE)

    one <- tryCatch({
      rb <- residualize_matrix(
        X[idx, , drop = FALSE],
        meta[idx],
        sex_levels
      )
      Cb <- correlation_from_residuals(rb$residuals, "pearson")

      edge_r <- as.numeric(Cb[edge_index])
      ref_r <- edges$rho_adjusted
      same_sign <- sign(edge_r) == sign(ref_r)
      retained <- same_sign & abs(edge_r) >= EDGE_RHO_THRESHOLD

      raw_cluster <- cluster_from_correlation(Cb, k = 2L)
      matched <- match_cluster_to_frozen(ref_module, raw_cluster, features)
      aligned <- matched$aligned

      feature_code <- ifelse(aligned == "M01", 1L,
                             ifelse(aligned == "M02", 2L, NA_integer_))
      module_sizes <- table(factor(
        aligned, levels = c("M01", "M02")
      ))

      list(
        same_sign = same_sign,
        retained = retained,
        feature_code = as.integer(feature_code),
        metric = data.table(
          bootstrap_id = b,
          status = "SUCCESS",
          n_Control = sum(meta$diagnosis_std[idx] == "Control"),
          n_MCI = sum(meta$diagnosis_std[idx] == "MCI"),
          n_AD = sum(meta$diagnosis_std[idx] == "AD"),
          design_rank = rb$design_rank,
          n_all_pairs_absrho060 = sum(abs(Cb[upper.tri(Cb)]) >= EDGE_RHO_THRESHOLD),
          frozen_edge_same_sign_fraction = mean(same_sign),
          frozen_edge_retained_absrho060_fraction = mean(retained),
          frozen_edge_spearman_rho = suppressWarnings(
            stats::cor(edge_r, ref_r, method = "spearman")
          ),
          M01_jaccard = unname(matched$jaccard["M01"]),
          M02_jaccard = unname(matched$jaccard["M02"]),
          M01_n_features = as.integer(module_sizes["M01"]),
          M02_n_features = as.integer(module_sizes["M02"]),
          error_message = NA_character_
        )
      )
    }, error = function(e) {
      list(
        same_sign = NULL,
        retained = NULL,
        feature_code = NULL,
        metric = data.table(
          bootstrap_id = b,
          status = "FAILED",
          n_Control = EXPECTED_GROUP_COUNTS[["Control"]],
          n_MCI = EXPECTED_GROUP_COUNTS[["MCI"]],
          n_AD = EXPECTED_GROUP_COUNTS[["AD"]],
          design_rank = NA_integer_,
          n_all_pairs_absrho060 = NA_integer_,
          frozen_edge_same_sign_fraction = NA_real_,
          frozen_edge_retained_absrho060_fraction = NA_real_,
          frozen_edge_spearman_rho = NA_real_,
          M01_jaccard = NA_real_,
          M02_jaccard = NA_real_,
          M01_n_features = NA_integer_,
          M02_n_features = NA_integer_,
          error_message = conditionMessage(e)
        )
      )
    })

    if (identical(one$metric$status, "SUCCESS")) {
      boot_edge_same_sign[, b] <- one$same_sign
      boot_edge_retained[, b] <- one$retained
      boot_feature_code[, b] <- one$feature_code
      boot_status[b] <- "SUCCESS"
    } else {
      boot_status[b] <- "FAILED"
    }
    boot_metric_list[[b]] <- one$metric

    if (b %% CHECKPOINT_EVERY == 0L || b == BOOTSTRAP_B) {
      cp_out <- list(
        version = STAGE_VERSION,
        B = BOOTSTRAP_B,
        seed = SEED,
        n_edges = nrow(edges),
        features = features,
        sample_ids = rownames(X),
        edge_key = paste(edges$feature_1, edges$feature_2, sep = "|"),
        frozen_module = unname(ref_module[features]),
        boot_edge_same_sign = boot_edge_same_sign,
        boot_edge_retained = boot_edge_retained,
        boot_feature_code = boot_feature_code,
        boot_metric_list = boot_metric_list,
        boot_status = boot_status,
        next_b = b + 1L
      )
      saveRDS(cp_out, boot_checkpoint)
      log_msg("Stratified bootstrap checkpoint saved at replicate ", b, ".")
    }
  }
}

boot_metrics <- rbindlist(boot_metric_list, fill = TRUE)
boot_success <- which(boot_status == "SUCCESS")
if (length(boot_success) < 0.90 * BOOTSTRAP_B) {
  stop(
    "Fewer than 90% of diagnosis-stratified bootstrap replicates succeeded. ",
    "Inspect 05_STRATIFIED_BOOTSTRAP and the checkpoint before interpretation."
  )
}
write_dt(
  boot_metrics,
  file.path(OUT_DIR, "05_STRATIFIED_BOOTSTRAP", "STRATIFIED_BOOTSTRAP_REPLICATE_METRICS.csv")
)

boot_global_summary <- data.table(
  requested_bootstrap = BOOTSTRAP_B,
  successful_bootstrap = length(boot_success),
  failed_bootstrap = BOOTSTRAP_B - length(boot_success),
  success_fraction = length(boot_success) / BOOTSTRAP_B,
  median_frozen_edge_same_sign_fraction = median(
    boot_metrics$frozen_edge_same_sign_fraction[
      boot_metrics$status == "SUCCESS"
    ],
    na.rm = TRUE
  ),
  median_frozen_edge_retained_absrho060_fraction = median(
    boot_metrics$frozen_edge_retained_absrho060_fraction,
    na.rm = TRUE
  ),
  median_M01_jaccard = median(boot_metrics$M01_jaccard, na.rm = TRUE),
  median_M02_jaccard = median(boot_metrics$M02_jaccard, na.rm = TRUE),
  q025_M01_jaccard = as.numeric(stats::quantile(
    boot_metrics$M01_jaccard, 0.025, na.rm = TRUE
  )),
  q975_M01_jaccard = as.numeric(stats::quantile(
    boot_metrics$M01_jaccard, 0.975, na.rm = TRUE
  )),
  q025_M02_jaccard = as.numeric(stats::quantile(
    boot_metrics$M02_jaccard, 0.025, na.rm = TRUE
  )),
  q975_M02_jaccard = as.numeric(stats::quantile(
    boot_metrics$M02_jaccard, 0.975, na.rm = TRUE
  ))
)
write_dt(
  boot_global_summary,
  file.path(OUT_DIR, "05_STRATIFIED_BOOTSTRAP", "STRATIFIED_BOOTSTRAP_GLOBAL_SUMMARY.csv")
)

boot_module_summary <- rbindlist(lapply(
  c("M01", "M02"),
  function(m) {
    v <- boot_metrics[[paste0(m, "_jaccard")]]
    data.table(
      module_id = m,
      n_valid_bootstrap = sum(is.finite(v)),
      median_jaccard = median(v, na.rm = TRUE),
      mean_jaccard = mean(v, na.rm = TRUE),
      percentile_2_5 = as.numeric(stats::quantile(v, 0.025, na.rm = TRUE)),
      percentile_97_5 = as.numeric(stats::quantile(v, 0.975, na.rm = TRUE)),
      fraction_jaccard_ge_0_50 = mean(v >= 0.50, na.rm = TRUE),
      fraction_jaccard_ge_0_80 = mean(v >= 0.80, na.rm = TRUE)
    )
  }
), fill = TRUE)
write_dt(
  boot_module_summary,
  file.path(OUT_DIR, "05_STRATIFIED_BOOTSTRAP", "STRATIFIED_BOOTSTRAP_MODULE_SUMMARY.csv")
)

ordinary_global_file <- file.path(
  STAGE1312_DIR, "01_BOOTSTRAP",
  "BOOTSTRAP_GLOBAL_STABILITY_SUMMARY.csv"
)
ordinary_module_file <- file.path(
  STAGE1312_DIR, "01_BOOTSTRAP",
  "BOOTSTRAP_MODULE_STABILITY_SUMMARY.csv"
)
if (file.exists(ordinary_global_file) && file.exists(ordinary_module_file)) {
  ordinary_global <- read_required(
    ordinary_global_file, "Completed ordinary bootstrap global summary"
  )
  ordinary_module <- read_required(
    ordinary_module_file, "Completed ordinary bootstrap module summary"
  )
  ordinary_vs_stratified <- merge(
    ordinary_module[, .(
      module_id,
      ordinary_bootstrap_median_jaccard = median_jaccard,
      ordinary_bootstrap_q025 = percentile_2.5,
      ordinary_bootstrap_q975 = percentile_97.5
    )],
    boot_module_summary[, .(
      module_id,
      stratified_bootstrap_median_jaccard = median_jaccard,
      stratified_bootstrap_q025 = percentile_2_5,
      stratified_bootstrap_q975 = percentile_97_5
    )],
    by = "module_id",
    all = TRUE
  )
  ordinary_vs_stratified[, median_jaccard_difference_stratified_minus_ordinary :=
    stratified_bootstrap_median_jaccard - ordinary_bootstrap_median_jaccard]
  ordinary_global_comparison <- data.table(
    metric = c(
      "Median frozen-edge retention",
      "Median M01 Jaccard",
      "Median M02 Jaccard"
    ),
    ordinary_bootstrap = c(
      ordinary_global$median_frozen_edge_retained_absrho060_fraction[1],
      ordinary_global$median_M01_jaccard[1],
      ordinary_global$median_M02_jaccard[1]
    ),
    diagnosis_stratified_bootstrap = c(
      boot_global_summary$median_frozen_edge_retained_absrho060_fraction[1],
      boot_global_summary$median_M01_jaccard[1],
      boot_global_summary$median_M02_jaccard[1]
    )
  )
  ordinary_global_comparison[, difference_stratified_minus_ordinary :=
    diagnosis_stratified_bootstrap - ordinary_bootstrap]
  write_dt(
    ordinary_vs_stratified,
    file.path(OUT_DIR, "05_STRATIFIED_BOOTSTRAP", "ORDINARY_VS_STRATIFIED_MODULE_BOOTSTRAP_COMPARISON.csv")
  )
  write_dt(
    ordinary_global_comparison,
    file.path(OUT_DIR, "05_STRATIFIED_BOOTSTRAP", "ORDINARY_VS_STRATIFIED_GLOBAL_BOOTSTRAP_COMPARISON.csv")
  )
}

valid_edge_retained <- boot_edge_retained[, boot_success, drop = FALSE]
valid_edge_sign <- boot_edge_same_sign[, boot_success, drop = FALSE]
edge_boot_summary <- data.table(
  feature_1 = edges$feature_1,
  feature_2 = edges$feature_2,
  frozen_rho = edges$rho_adjusted,
  frozen_FDR = edges$FDR_BH_all_pairs,
  n_valid_bootstrap = length(boot_success),
  same_sign_frequency = rowMeans(valid_edge_sign, na.rm = TRUE),
  retained_absrho060_frequency = rowMeans(valid_edge_retained, na.rm = TRUE)
)
setorder(edge_boot_summary, -retained_absrho060_frequency)
write_dt(
  edge_boot_summary,
  file.path(OUT_DIR, "05_STRATIFIED_BOOTSTRAP", "STRATIFIED_BOOTSTRAP_FROZEN_EDGE_RECURRENCE.csv")
)

# Feature-level module assignment probabilities, aligned to frozen M01/M02.
valid_feature_code <- boot_feature_code[, boot_success, drop = FALSE]
p_m01 <- rowMeans(valid_feature_code == 1L, na.rm = TRUE)
p_m02 <- rowMeans(valid_feature_code == 2L, na.rm = TRUE)
feature_membership_stability <- data.table(
  feature_id = features,
  frozen_module = unname(ref_module[features]),
  n_valid_bootstrap = rowSums(!is.na(valid_feature_code)),
  probability_M01 = p_m01,
  probability_M02 = p_m02,
  probability_same_as_frozen = ifelse(
    unname(ref_module[features]) == "M01", p_m01, p_m02
  ),
  assignment_stability = pmax(p_m01, p_m02, na.rm = TRUE)
)
feature_membership_stability[, stability_tier := fifelse(
  assignment_stability >= 0.80, "High (>=0.80)",
  fifelse(assignment_stability >= 0.60, "Moderate (0.60-0.79)",
          "Low (<0.60)")
)]
setorder(feature_membership_stability, frozen_module, -probability_same_as_frozen)
write_dt(
  feature_membership_stability,
  file.path(OUT_DIR, "06_FEATURE_MEMBERSHIP", "FEATURE_LEVEL_STRATIFIED_BOOTSTRAP_ASSIGNMENT_PROBABILITIES.csv")
)

feature_module_summary <- feature_membership_stability[
  ,
  .(
    n_features = .N,
    median_probability_same_as_frozen = median(
      probability_same_as_frozen, na.rm = TRUE
    ),
    q25_probability_same_as_frozen = as.numeric(stats::quantile(
      probability_same_as_frozen, 0.25, na.rm = TRUE
    )),
    q75_probability_same_as_frozen = as.numeric(stats::quantile(
      probability_same_as_frozen, 0.75, na.rm = TRUE
    )),
    n_high_stability_ge_0_80 = sum(
      probability_same_as_frozen >= 0.80, na.rm = TRUE
    ),
    n_moderate_stability_0_60_0_79 = sum(
      probability_same_as_frozen >= 0.60 &
        probability_same_as_frozen < 0.80, na.rm = TRUE
    ),
    n_low_stability_lt_0_60 = sum(
      probability_same_as_frozen < 0.60, na.rm = TRUE
    )
  ),
  by = frozen_module
]
write_dt(
  feature_module_summary,
  file.path(OUT_DIR, "06_FEATURE_MEMBERSHIP", "FEATURE_MODULE_ASSIGNMENT_STABILITY_SUMMARY.csv")
)

saveRDS(
  list(
    boot_metrics = boot_metrics,
    edge_boot_summary = edge_boot_summary,
    feature_membership_stability = feature_membership_stability,
    boot_status = boot_status
  ),
  file.path(OUT_DIR, "05_STRATIFIED_BOOTSTRAP", "STRATIFIED_BOOTSTRAP_SUMMARY_OBJECT.rds")
)

# ----------------------------- 13. FIGURES -------------------------------------
theme_journal <- ggplot2::theme_classic(base_size = 11) +
  ggplot2::theme(
    plot.title = ggplot2::element_text(face = "bold", size = 12),
    plot.subtitle = ggplot2::element_text(size = 9, colour = "grey30"),
    axis.title = ggplot2::element_text(size = 10),
    axis.text = ggplot2::element_text(size = 9, colour = "grey15"),
    strip.background = ggplot2::element_rect(
      fill = "grey94", colour = NA
    ),
    strip.text = ggplot2::element_text(face = "bold"),
    legend.title = ggplot2::element_text(face = "bold"),
    legend.position = "bottom"
  )

loo_plot_data <- copy(loo_audit)
loo_plot_data[, sample_order := as.integer(factor(
  omitted_sample_id,
  levels = loo_audit[order(as.integer(omitted_sample_id)), omitted_sample_id]
))]
loo_plot <- ggplot(
  loo_plot_data,
  aes(x = sample_order, y = M02_jaccard, colour = diagnosis_current)
) +
  geom_point(size = 1.7, alpha = 0.85) +
  geom_hline(
    yintercept = M02_SENSITIVE_JACCARD_THRESHOLD,
    linetype = "dashed", colour = "firebrick"
  ) +
  geom_point(
    data = loo_plot_data[omitted_sample_id %in% c("72", "99", "133")],
    shape = 21, fill = "white", size = 3, stroke = 1.0
  ) +
  geom_text(
    data = loo_plot_data[omitted_sample_id %in% c("72", "99", "133")],
    aes(label = omitted_sample_id),
    vjust = -0.9, size = 3, show.legend = FALSE
  ) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2)) +
  labs(
    title = "M02 leave-one-out sensitivity across the DATA614 cohort",
    subtitle = paste0(
      n_m02_sensitive, " samples have M02 Jaccard < ",
      M02_SENSITIVE_JACCARD_THRESHOLD,
      "; labels identify samples 72, 99 and 133"
    ),
    x = "Samples ordered by sample ID",
    y = "M02 Jaccard versus frozen membership",
    colour = "Diagnosis"
  ) +
  theme_journal
save_plot_all(
  loo_plot,
  "Figure_Stage1_3_1_3A_LOO_M02_Influence_Landscape",
  width = 10, height = 5.8
)

method_plot_data <- melt(
  method_summary,
  id.vars = "method",
  measure.vars = c(
    "frozen_edge_same_sign_fraction",
    "frozen_edge_retained_absrho060_fraction",
    "M01_jaccard",
    "M02_jaccard"
  ),
  variable.name = "metric",
  value.name = "value"
)
method_plot <- ggplot(
  method_plot_data,
  aes(x = method, y = value, colour = metric, group = metric)
) +
  geom_point(size = 3, position = position_dodge(width = 0.45)) +
  geom_line(position = position_dodge(width = 0.45), linewidth = 0.6) +
  coord_cartesian(ylim = c(0, 1)) +
  labs(
    title = "Correlation-estimator sensitivity of the frozen network",
    subtitle = "All methods use the same covariate-residualized feature matrix",
    x = NULL, y = "Agreement or retention metric", colour = "Metric"
  ) +
  theme_journal +
  theme(axis.text.x = element_text(angle = 15, hjust = 1))
save_plot_all(
  method_plot,
  "Figure_Stage1_3_1_3B_Correlation_Method_Comparison",
  width = 9.5, height = 5.8
)

boot_long <- melt(
  boot_metrics[status == "SUCCESS"],
  id.vars = "bootstrap_id",
  measure.vars = c("M01_jaccard", "M02_jaccard"),
  variable.name = "module_id",
  value.name = "jaccard"
)
boot_long[, module_id := sub("_jaccard", "", module_id)]
boot_plot <- ggplot(
  boot_long,
  aes(x = jaccard, fill = module_id, colour = module_id)
) +
  geom_density(alpha = 0.20, linewidth = 0.7) +
  facet_wrap(~ module_id, ncol = 1, scales = "free_y") +
  scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2)) +
  labs(
    title = "Diagnosis-stratified bootstrap module stability",
    subtitle = paste0(
      "Within-diagnosis resampling; fixed group sizes 20/89/103; ",
      length(boot_success), " successful replicates"
    ),
    x = "Jaccard similarity to frozen module membership",
    y = "Density"
  ) +
  theme_journal +
  theme(legend.position = "none")
save_plot_all(
  boot_plot,
  "Figure_Stage1_3_1_3C_Stratified_Bootstrap_Module_Stability",
  width = 7.5, height = 7
)

feature_prob_plot <- ggplot(
  feature_membership_stability,
  aes(
    x = probability_same_as_frozen,
    fill = frozen_module,
    colour = frozen_module
  )
) +
  geom_histogram(
    bins = 25, alpha = 0.25, position = "identity"
  ) +
  facet_wrap(~ frozen_module, ncol = 1, scales = "free_y") +
  geom_vline(xintercept = 0.80, linetype = "dashed") +
  scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2)) +
  labs(
    title = "Feature-level module assignment stability",
    subtitle = "Probability of retaining the frozen module assignment",
    x = "Bootstrap probability of frozen assignment",
    y = "Number of features"
  ) +
  theme_journal +
  theme(legend.position = "none")
save_plot_all(
  feature_prob_plot,
  "Figure_Stage1_3_1_3D_Feature_Module_Assignment_Probability",
  width = 7.5, height = 7
)

if (nrow(candidate_outlier_summary)) {
  outlier_plot <- ggplot(
    candidate_outlier_summary,
    aes(
      x = reorder(sample_id, median_abs_feature_robust_z),
      y = median_abs_feature_robust_z,
      fill = diagnosis
    )
  ) +
    geom_col(width = 0.72) +
    coord_flip() +
    labs(
      title = "Within-diagnosis robust feature outlier burden",
      subtitle = "M02-sensitive samples; each target is compared with peers in the same diagnosis group",
      x = "Sample ID",
      y = "Median absolute feature robust Z",
      fill = "Diagnosis"
    ) +
    theme_journal
  save_plot_all(
    outlier_plot,
    "Figure_Stage1_3_1_3E_M02_Sensitive_Sample_Outlier_Burden",
    width = 8.5, height = 8
  )
}

# ----------------------------- 14. FINAL REPORT -------------------------------
method_row <- function(x, method_name) {
  x[method == method_name]
}
pearson_row <- method_row(method_summary, "Pearson")
spearman_row <- method_row(method_summary, "Spearman_residual_rank")
biweight_row <- method_row(method_summary, "Biweight_midcorrelation")

sample72_row <- loo_audit[omitted_sample_id == SAMPLE72_ID]
sample99_row <- loo_audit[omitted_sample_id == "99"]
sample133_row <- loo_audit[omitted_sample_id == "133"]

report_lines <- c(
  "RESULTS 2 | STAGE 1.3.1.3",
  "DATA614 INFLUENTIAL-SAMPLE AND ROBUST-NETWORK VALIDATION",
  paste0("Version: ", STAGE_VERSION),
  paste0("Completed: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  "",
  "1. INPUT AND NON-DUPLICATION",
  paste0("Primary matrix: ", nrow(X), " samples x ", ncol(X), " features."),
  paste0(
    "Diagnosis counts: Control=", EXPECTED_GROUP_COUNTS[["Control"]],
    "; MCI=", EXPECTED_GROUP_COUNTS[["MCI"]],
    "; AD=", EXPECTED_GROUP_COUNTS[["AD"]], "."
  ),
  paste0(
    "Frozen Pearson matrix reproduced: ",
    baseline_check$reproduced_within_tolerance[1],
    "; maximum absolute difference=",
    signif(max_abs_diff, 6), "."
  ),
  "Stage 1.1 and Stage 1.2 models were not rerun.",
  "The completed 212-sample LOO table and ordinary bootstrap were imported, not repeated.",
  "",
  "2. IMPORTED LOO INFLUENCE",
  paste0(
    "Number of samples with M02 LOO Jaccard < ",
    M02_SENSITIVE_JACCARD_THRESHOLD, ": ", n_m02_sensitive, "."
  ),
  paste0(
    "Sample 72: M01 Jaccard=",
    if (nrow(sample72_row)) signif(sample72_row$M01_jaccard[1], 4) else "NA",
    "; M02 Jaccard=",
    if (nrow(sample72_row)) signif(sample72_row$M02_jaccard[1], 4) else "NA",
    "; frozen-edge retention=",
    if (nrow(sample72_row)) signif(sample72_row$frozen_edge_retained_absrho060_fraction[1], 4) else "NA",
    "."
  ),
  paste0(
    "Sample 99: M01 Jaccard=",
    if (nrow(sample99_row)) signif(sample99_row$M01_jaccard[1], 4) else "NA",
    "; M02 Jaccard=",
    if (nrow(sample99_row)) signif(sample99_row$M02_jaccard[1], 4) else "NA", "."
  ),
  paste0(
    "Sample 133: M01 Jaccard=",
    if (nrow(sample133_row)) signif(sample133_row$M01_jaccard[1], 4) else "NA",
    "; M02 Jaccard=",
    if (nrow(sample133_row)) signif(sample133_row$M02_jaccard[1], 4) else "NA", "."
  ),
  "",
  "3. CORRELATION ESTIMATOR COMPARISON",
  paste0(
    "Pearson frozen-edge retention=",
    signif(pearson_row$frozen_edge_retained_absrho060_fraction[1], 4),
    "; M01/M02 Jaccard=",
    signif(pearson_row$M01_jaccard[1], 4), "/",
    signif(pearson_row$M02_jaccard[1], 4), "."
  ),
  paste0(
    "Spearman-on-residuals frozen-edge retention=",
    signif(spearman_row$frozen_edge_retained_absrho060_fraction[1], 4),
    "; M01/M02 Jaccard=",
    signif(spearman_row$M01_jaccard[1], 4), "/",
    signif(spearman_row$M02_jaccard[1], 4), "."
  ),
  paste0(
    "Biweight midcorrelation frozen-edge retention=",
    signif(biweight_row$frozen_edge_retained_absrho060_fraction[1], 4),
    "; M01/M02 Jaccard=",
    signif(biweight_row$M01_jaccard[1], 4), "/",
    signif(biweight_row$M02_jaccard[1], 4), "."
  ),
  "",
  "4. DIAGNOSIS-STRATIFIED BOOTSTRAP",
  paste0(
    "Requested/successful/failed: ",
    BOOTSTRAP_B, "/", length(boot_success), "/",
    BOOTSTRAP_B - length(boot_success), "."
  ),
  paste0(
    "Median frozen-edge retention=",
    signif(boot_global_summary$median_frozen_edge_retained_absrho060_fraction[1], 4), "."
  ),
  paste0(
    "M01 Jaccard median (95% percentile interval)=",
    signif(boot_module_summary[module_id == "M01", median_jaccard], 4),
    " (",
    signif(boot_module_summary[module_id == "M01", percentile_2_5], 4),
    "-",
    signif(boot_module_summary[module_id == "M01", percentile_97_5], 4),
    ")."
  ),
  paste0(
    "M02 Jaccard median (95% percentile interval)=",
    signif(boot_module_summary[module_id == "M02", median_jaccard], 4),
    " (",
    signif(boot_module_summary[module_id == "M02", percentile_2_5], 4),
    "-",
    signif(boot_module_summary[module_id == "M02", percentile_97_5], 4),
    ")."
  ),
  if (exists("ordinary_global_comparison")) {
    paste0(
      "Ordinary-versus-stratified bootstrap comparison saved; M02 median Jaccard difference=",
      signif(
        ordinary_global_comparison[
          metric == "Median M02 Jaccard",
          difference_stratified_minus_ordinary
        ][1],
        4
      ),
      "."
    )
  } else {
    "Ordinary-versus-stratified bootstrap comparison unavailable; previous summary file not found."
  },
  "",
  "5. FEATURE-LEVEL MODULE ASSIGNMENT",
  paste0(
    "M01 features with >=0.80 frozen-assignment probability: ",
    feature_module_summary[frozen_module == "M01", n_high_stability_ge_0_80], "."
  ),
  paste0(
    "M02 features with >=0.80 frozen-assignment probability: ",
    feature_module_summary[frozen_module == "M02", n_high_stability_ge_0_80], "."
  ),
  "",
  "6. TECHNICAL METADATA LIMITATION",
  paste0(
    "Technical metadata fields detected: ",
    if (nrow(technical_fields) == 1L &&
        grepl("No explicit", technical_fields$field[1])) {
      "none in current sample_map/sample_mask."
    } else {
      paste(technical_fields$field, collapse = "; ")
    }
  ),
  "If batch/run/injection/QC metadata are unavailable, biological and technical causes of extreme profiles cannot be fully separated.",
  "",
  "7. INTERPRETATION",
  "M02-sensitive LOO samples are influence diagnostics, not automatic exclusions.",
  "No sample was removed from the primary analysis matrix.",
  "Spearman and biweight results are sensitivity estimators, not replacement primary analyses.",
  "Diagnosis-stratified bootstrap preserves the observed group sizes.",
  "M01/M02 remain exploratory correlation-based feature groups, not validated biochemical pathways.",
  "Correlation does not demonstrate metabolic flux, reaction direction or causality."
)
writeLines(
  report_lines,
  con = file.path(OUT_DIR, "08_REPORT", "STAGE1_3_1_3_FINAL_REPORT.txt"),
  useBytes = TRUE
)

# ----------------------------- 15. RUN MANIFEST -------------------------------
manifest_files <- list.files(
  OUT_DIR, recursive = TRUE, full.names = TRUE
)
manifest_files <- manifest_files[file.info(manifest_files)$isdir %in% FALSE]
manifest <- data.table(
  relative_path = substring(
    manifest_files,
    nchar(normalizePath(OUT_DIR, winslash = "/", mustWork = TRUE)) + 2L
  ),
  file_size_bytes = file.info(manifest_files)$size,
  modified_time = as.character(file.info(manifest_files)$mtime)
)
write_dt(
  manifest,
  file.path(OUT_DIR, "08_REPORT", "OUTPUT_MANIFEST.csv")
)

writeLines(
  capture.output(utils::sessionInfo()),
  con = file.path(OUT_DIR, "08_REPORT", "R_SESSION_INFO.txt"),
  useBytes = TRUE
)

run_config <- data.table(
  setting = c(
    "stage_version", "seed", "stratified_bootstrap_B",
    "checkpoint_every", "edge_rho_threshold",
    "M02_sensitive_Jaccard_threshold",
    "n_samples", "n_features", "n_frozen_edges",
    "n_M02_sensitive_samples", "targeted_omission_sample_ids",
    "ordinary_bootstrap_rerun", "full_LOO_rerun",
    "Stage1_1_or_Stage1_2_models_refitted"
  ),
  value = c(
    STAGE_VERSION, as.character(SEED), as.character(BOOTSTRAP_B),
    as.character(CHECKPOINT_EVERY), as.character(EDGE_RHO_THRESHOLD),
    as.character(M02_SENSITIVE_JACCARD_THRESHOLD),
    as.character(nrow(X)), as.character(ncol(X)),
    as.character(nrow(edges)), as.character(n_m02_sensitive),
    paste(targeted_ids, collapse = ";"),
    "FALSE", "FALSE", "FALSE"
  )
)
write_dt(
  run_config,
  file.path(OUT_DIR, "08_REPORT", "RUN_CONFIGURATION.csv")
)

log_msg("STAGE 1.3.1.3 COMPLETED")
log_msg("Output directory: ", OUT_DIR)
log_msg("M02-sensitive samples: ", n_m02_sensitive)
log_msg("Stratified bootstrap successful: ", length(boot_success), "/", BOOTSTRAP_B)
log_msg("No sample was removed from the primary DATA614 matrix.")
cat("\nSTAGE 1.3.1.3 COMPLETED\n")
cat("Output directory: ", OUT_DIR, "\n", sep = "")
cat("M02-sensitive samples: ", n_m02_sensitive, "\n", sep = "")
cat(
  "Stratified bootstrap: ", length(boot_success), "/",
  BOOTSTRAP_B, " successful\n", sep = ""
)
cat("No Stage 1.1/1.2 models or full 212-sample LOO models were rerun.\n")
