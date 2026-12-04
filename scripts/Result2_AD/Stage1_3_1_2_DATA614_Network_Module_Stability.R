# =============================================================================
# RESULTS 2 | STAGE 1.3.1.2
# DATA614 NETWORK AND FEATURE-MODULE STABILITY VALIDATION
# Version 1.0.0
#
# Purpose:
#   Validate the already frozen Stage 1.3.1 residual-correlation network and
#   the frozen two-cluster feature partition (M01/M02).
#
# Analyses:
#   1) Bootstrap network and module stability (default 500 resamples).
#   2) Edge-level recurrence for the 1,576 frozen selected edges.
#   3) Module membership Jaccard stability, with label matching.
#   4) Correlation-threshold sensitivity using the frozen all-pairs table.
#   5) Leave-one-sample-out (LOO) network and module stability (212 iterations).
#   6) Age 60-80 subset sensitivity (expected n=183; Control=17, MCI=83, AD=83).
#   7) Dedicated sample 72 QC, robust-outlier and LOO influence audit.
#
# Non-duplication:
#   - Does NOT rerun Stage 1.1 feature-level differential models.
#   - Does NOT rerun Stage 1.2 clinical-marker or interaction models.
#   - Does NOT redo Stage 1.3.1 feature selection or module-number selection.
#   - Uses frozen Stage 1.3.1 network, edge list and module membership as the
#     reference. Resampled/LOO/age-restricted correlations are computed only
#     to quantify stability against that frozen reference.
#
# Important interpretation:
#   - Bootstrap edge recurrence uses the prespecified |rho| >= 0.60 threshold
#     among the frozen 1,576 edges; no new BH significance claim is made for
#     bootstrap replicates.
#   - Bootstrap module stability fixes k=2 to assess the stability of the
#     already frozen M01/M02 partition; it does not reselect k.
#   - The original mean silhouette was approximately 0.139. Even if Jaccard
#     stability is acceptable, the clusters remain exploratory and must not
#     be described as validated biochemical pathways.
#   - Correlation networks represent feature co-variation, not biochemical
#     flux, causality or direct metabolic reactions.
#
# Data:
#   @AD8_ROOT@/Data_Organized_By_Dataset_20261110_v2/AD_processed_DATA614/
#
# Frozen Stage 1.3.1 results:
#   @AD8_ROOT@/Result2_AD_Global_Metabolic_Remodeling/
#   Stage1_3_1_DATA614_Global_Feature_Network/
# =============================================================================

options(stringsAsFactors = FALSE, scipen = 999)

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

# ------------------------------- 1. SETTINGS ---------------------------------
STABILITY_VERSION <- "1.0.2"
SEED <- 20261111L

# Default is 500 bootstrap resamples. Set an environment variable before
# running if 1,000 resamples are preferred:
# Sys.setenv(DATA614_STABILITY_BOOTSTRAP_B = "1000")
BOOTSTRAP_B <- suppressWarnings(as.integer(
  Sys.getenv("DATA614_STABILITY_BOOTSTRAP_B", "500")
))
if (length(BOOTSTRAP_B) != 1L || is.na(BOOTSTRAP_B) || BOOTSTRAP_B < 50L) {
  stop("DATA614_STABILITY_BOOTSTRAP_B must be an integer >= 50.")
}

# Set to FALSE only when a quick bootstrap-only run is explicitly intended.
RUN_LEAVE_ONE_OUT <- TRUE

EDGE_RHO_THRESHOLD <- 0.60
THRESHOLD_GRID <- c(0.40, 0.45, 0.50, 0.55, 0.60, 0.65, 0.70, 0.75, 0.80)
EXPECTED_N <- 212L
EXPECTED_FEATURES <- 607L
EXPECTED_AGE_N <- 183L
EXPECTED_AGE_COUNTS <- c(Control = 17L, MCI = 83L, AD = 83L)
SAMPLE72_ID <- "72"

# ------------------------------- 2. PATHS -------------------------------------
DATA_ROOT <- "@AD8_ROOT@/Data_Organized_By_Dataset_20261110_v2"
RESULT_ROOT <- "@AD8_ROOT@/Result2_AD_Global_Metabolic_Remodeling"
DATA_DIR <- file.path(DATA_ROOT, "AD_processed_DATA614")

STAGE131_DIR <- file.path(
  RESULT_ROOT, "Stage1_3_1_DATA614_Global_Feature_Network"
)
MODULE_CORRECTION_DIR <- file.path(
  RESULT_ROOT, "Stage1_3_1_ModuleScore_Correction"
)
OUT_DIR <- file.path(
  RESULT_ROOT, "Stage1_3_1_2_DATA614_Network_Module_Stability"
)

DIRS <- c(
  "00_INPUT_AUDIT",
  "01_BOOTSTRAP",
  "02_THRESHOLD_SENSITIVITY",
  "03_LEAVE_ONE_OUT",
  "04_AGE_60_80_SENSITIVITY",
  "05_SAMPLE72_AUDIT",
  "06_FIGURES",
  "07_REPORT",
  "08_CHECKPOINTS"
)
for (d in DIRS) {
  dir.create(file.path(OUT_DIR, d), recursive = TRUE, showWarnings = FALSE)
}

LOG_FILE <- file.path(OUT_DIR, "07_REPORT", "STAGE1_3_1_2_RUN_LOG.txt")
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

save_plot_all <- function(plot, stem, width = 10, height = 6) {
  fig_dir <- file.path(OUT_DIR, "06_FIGURES")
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

parse_flag <- function(x) {
  if (is.logical(x)) return(!is.na(x) & x)
  z <- tolower(trimws(as.character(x)))
  !is.na(z) & z %in% c("true", "t", "1", "yes", "y")
}

robust_z <- function(x, center, scale_value) {
  center <- rep_len(as.numeric(center), length(x))
  scale_value <- rep_len(as.numeric(scale_value), length(x))
  out <- rep(NA_real_, length(x))
  ok <- is.finite(x) & is.finite(center) &
    is.finite(scale_value) & scale_value > 0
  out[ok] <- (x[ok] - center[ok]) / scale_value[ok]
  out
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
frozen_all_pairs_file <- file.path(
  STAGE131_DIR, "02_FEATURE_NETWORK",
  "DATA614_ALL_PAIRWISE_RESIDUAL_CORRELATIONS.csv"
)
frozen_edges_file <- file.path(
  STAGE131_DIR, "02_FEATURE_NETWORK",
  "DATA614_SELECTED_NETWORK_EDGES_rho060_FDR05.csv"
)
frozen_membership_file <- file.path(
  STAGE131_DIR, "03_FEATURE_MODULES",
  "DATA614_FEATURE_MODULE_MEMBERSHIP.csv"
)
frozen_loadings_file <- file.path(
  STAGE131_DIR, "03_FEATURE_MODULES",
  "DATA614_MODULE_PC1_LOADINGS.csv"
)
frozen_silhouette_file <- file.path(
  STAGE131_DIR, "03_FEATURE_MODULES",
  "FEATURE_MODULE_SILHOUETTE_SELECTION.csv"
)
corrected_score_file <- file.path(
  MODULE_CORRECTION_DIR, "01_CORRECTED_SCORE_TABLES",
  "DATA614_CORRECTED_PROJECTED_MODULE_SCORES_WIDE.csv"
)

required_paths <- c(
  matrix_file, sample_file, frozen_cor_file, frozen_all_pairs_file,
  frozen_edges_file, frozen_membership_file, frozen_loadings_file
)
missing_paths <- required_paths[!file.exists(required_paths)]
if (length(missing_paths)) {
  stop(
    "One or more required inputs are missing:\n",
    paste(missing_paths, collapse = "\n"),
    "\nExtract the complete Stage1_3_1_DATA614_Global_Feature_Network.zip ",
    "into the expected result directory before running."
  )
}

log_msg("STAGE 1.3.1.2 STARTED")
log_msg("Bootstrap resamples: ", BOOTSTRAP_B)
log_msg("Leave-one-out enabled: ", RUN_LEAVE_ONE_OUT)
log_msg("Frozen Stage 1.3.1 results will be used as the reference.")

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
    "Unexpected DATA614 matrix dimensions. Expected 212 x 607; observed ",
    nrow(X), " x ", ncol(X), "."
  )
}

meta <- read_required(sample_file, "DATA614 sample_map")
if (!"sample_id" %in% names(meta)) stop("sample_map has no sample_id column.")
meta[, sample_id := as.character(sample_id)]
if (anyDuplicated(meta$sample_id)) stop("Duplicate sample IDs in sample_map.")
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
  stop("Unmapped diagnosis labels detected; see input audit.")
}

meta[, diagnosis_std := factor(
  diagnosis_std, levels = c("Control", "MCI", "AD")
)]
if (!all(c("Age", "Sex") %in% names(meta))) {
  stop("Age and Sex are required for the frozen residualization design.")
}
meta[, Age := suppressWarnings(as.numeric(Age))]
meta[, Sex := factor(trimws(as.character(Sex)))]
if (anyNA(meta$Age) || anyNA(meta$Sex)) {
  stop("Missing Age or Sex values detected.")
}
sex_levels <- levels(meta$Sex)

group_counts <- meta[, .N, by = diagnosis_std][order(diagnosis_std)]
expected_group_counts <- data.table(
  diagnosis_std = factor(
    c("Control", "MCI", "AD"),
    levels = c("Control", "MCI", "AD")
  ),
  expected_n = c(20L, 89L, 103L)
)
group_check <- merge(
  expected_group_counts, group_counts,
  by = "diagnosis_std", all = TRUE, sort = FALSE
)
setnames(group_check, "N", "observed_n")
group_check[, matches_expected := expected_n == observed_n]
if (anyNA(group_check$matches_expected) || !all(group_check$matches_expected)) {
  stop("Diagnosis counts do not match frozen DATA614 counts (20/89/103).")
}
write_dt(
  group_check,
  file.path(OUT_DIR, "00_INPUT_AUDIT", "DIAGNOSIS_GROUP_COUNT_VALIDATION.csv")
)

sample_mask <- NULL
if (file.exists(sample_mask_file)) {
  sample_mask <- data.table::fread(
    sample_mask_file, data.table = TRUE, check.names = FALSE
  )
  if (!"sample_id" %in% names(sample_mask)) {
    stop("Sample mask exists but has no sample_id column.")
  }
  sample_mask[, sample_id := as.character(sample_id)]
  if (anyDuplicated(sample_mask$sample_id)) {
    stop("Duplicate sample IDs in sample mask.")
  }
  if (!setequal(sample_mask$sample_id, meta$sample_id)) {
    stop("Sample mask IDs do not match the 212-sample primary matrix.")
  }
  sample_mask <- sample_mask[match(meta$sample_id, sample_id)]
  if ("primary_keep" %in% names(sample_mask)) {
    primary_keep <- parse_flag(sample_mask$primary_keep)
    if (!all(primary_keep)) {
      stop(
        "At least one matrix sample is not primary_keep in sample_mask. ",
        "Resolve the mismatch before stability analysis."
      )
    }
  }
}

# ---------------------- 5. READ FROZEN NETWORK OBJECTS -------------------------
C_ref <- as.matrix(readRDS(frozen_cor_file))
storage.mode(C_ref) <- "numeric"
if (is.null(rownames(C_ref)) || is.null(colnames(C_ref))) {
  stop("Frozen correlation matrix has no row/column feature names.")
}
rownames(C_ref) <- as.character(rownames(C_ref))
colnames(C_ref) <- as.character(colnames(C_ref))

features <- colnames(X)
if (!setequal(rownames(C_ref), features) ||
    !setequal(colnames(C_ref), features)) {
  stop("Frozen correlation matrix features do not match the 607 DATA614 features.")
}
C_ref <- C_ref[features, features, drop = FALSE]
if (any(!is.finite(C_ref))) stop("Frozen correlation matrix contains non-finite values.")

edges <- read_required(frozen_edges_file, "Frozen selected edge table")
edge_required <- c("feature_1", "feature_2", "rho_adjusted", "FDR_BH_all_pairs")
if (!all(edge_required %in% names(edges))) {
  stop("Frozen selected edge table lacks required columns.")
}
edges[, feature_1 := as.character(feature_1)]
edges[, feature_2 := as.character(feature_2)]
edges[, rho_adjusted := as.numeric(rho_adjusted)]
if (anyNA(edges$rho_adjusted)) stop("Missing frozen edge correlations.")
if (nrow(edges) != 1576L) {
  log_msg(
    "WARNING: frozen edge count differs from 1,576; observed ",
    nrow(edges), ". Continuing with the actual frozen edge list."
  )
}
edge_i <- match(edges$feature_1, features)
edge_j <- match(edges$feature_2, features)
if (anyNA(edge_i) || anyNA(edge_j)) {
  stop("Frozen edge table contains feature IDs absent from the primary matrix.")
}
edge_index <- cbind(edge_i, edge_j)
if (any(edge_i == edge_j)) stop("Self-edges found in frozen selected edge table.")

membership <- read_required(
  frozen_membership_file, "Frozen feature-module membership"
)
if (!all(c("feature_id", "module_id") %in% names(membership))) {
  stop("Frozen membership table must contain feature_id and module_id.")
}
membership[, feature_id := as.character(feature_id)]
membership[, module_id := as.character(module_id)]
if (anyDuplicated(membership$feature_id)) {
  stop("Duplicate feature IDs in frozen module membership.")
}
if (!setequal(membership$feature_id, features)) {
  stop("Frozen module membership does not cover exactly the 607 features.")
}
membership <- membership[match(features, feature_id)]
module_ids <- sort(unique(membership$module_id))
if (length(module_ids) != 2L) {
  stop(
    "This stability script is configured for the frozen two-module solution; ",
    "observed modules: ", paste(module_ids, collapse = ", ")
  )
}
if (!all(c("M01", "M02") %in% module_ids)) {
  stop("Expected frozen module labels M01 and M02.")
}
ref_module <- setNames(membership$module_id, membership$feature_id)

loadings <- read_required(
  frozen_loadings_file, "Frozen module PC1 loadings"
)
if (!all(c("feature_id", "module_id", "PC1_loading") %in% names(loadings))) {
  stop("Frozen loading table lacks feature_id/module_id/PC1_loading.")
}
loadings[, feature_id := as.character(feature_id)]
loadings[, module_id := as.character(module_id)]
loadings[, PC1_loading := as.numeric(PC1_loading)]
if (anyDuplicated(loadings$feature_id) ||
    !setequal(loadings$feature_id, features) ||
    any(!is.finite(loadings$PC1_loading))) {
  stop("Frozen PC1 loadings are incomplete, duplicated or non-finite.")
}

all_pairs <- read_required(
  frozen_all_pairs_file, "Frozen all-pairs residual correlation table"
)
all_pair_required <- c(
  "feature_1", "feature_2", "rho_adjusted", "P_value", "FDR_BH_all_pairs"
)
if (!all(all_pair_required %in% names(all_pairs))) {
  stop("Frozen all-pairs table lacks required columns.")
}
all_pairs[, feature_1 := as.character(feature_1)]
all_pairs[, feature_2 := as.character(feature_2)]
all_pairs[, rho_adjusted := as.numeric(rho_adjusted)]
all_pairs[, FDR_BH_all_pairs := as.numeric(FDR_BH_all_pairs)]
if (nrow(all_pairs) != choose(EXPECTED_FEATURES, 2)) {
  stop("Frozen all-pairs table does not contain all 183,921 feature pairs.")
}

silhouette_note <- NA_real_
if (file.exists(frozen_silhouette_file)) {
  sil_tab <- data.table::fread(frozen_silhouette_file)
  if (all(c("k", "mean_silhouette") %in% names(sil_tab))) {
    silhouette_note <- sil_tab[k == 2, mean_silhouette][1]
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
  rownames(R) <- NULL
  if (any(!is.finite(R))) {
    stop("Residualization generated non-finite values.")
  }
  list(residuals = R, design_rank = q_design$rank)
}

correlation_from_residuals <- function(R) {
  C <- stats::cor(R, method = "pearson", use = "pairwise.complete.obs")
  C <- as.matrix(C)
  C[!is.finite(C)] <- 0
  C <- (C + t(C)) / 2
  C[C > 1] <- 1
  C[C < -1] <- -1
  diag(C) <- 1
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

module_jaccard_matched <- function(ref_labels, test_labels, feature_order) {
  ref <- as.character(ref_labels[feature_order])
  test <- as.character(test_labels[feature_order])
  ref_ids <- c("M01", "M02")
  test_ids <- sort(unique(test))

  if (anyNA(ref) || anyNA(test) || length(test_ids) != 2L) {
    return(c(M01 = NA_real_, M02 = NA_real_))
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
    c(M01 = J["M01", test_ids[1]], M02 = J["M02", test_ids[2]])
  } else {
    c(M01 = J["M01", test_ids[2]], M02 = J["M02", test_ids[1]])
  }
}

edge_metrics_against_frozen <- function(C) {
  r <- as.numeric(C[edge_index])
  ref_r <- edges$rho_adjusted
  same_sign <- sign(r) == sign(ref_r)
  retained <- same_sign & abs(r) >= EDGE_RHO_THRESHOLD

  upper <- upper.tri(C)
  list(
    frozen_edge_rho = r,
    same_sign_fraction = mean(same_sign, na.rm = TRUE),
    retained_fraction = mean(retained, na.rm = TRUE),
    spearman_rho = suppressWarnings(
      stats::cor(r, ref_r, method = "spearman", use = "complete.obs")
    ),
    n_all_pairs_absrho060 = sum(abs(C[upper]) >= EDGE_RHO_THRESHOLD)
  )
}

# ------------------ 7. REBUILD BASE CORRELATION FOR VALIDATION ----------------
# This is an input/provenance check, not a new discovery analysis.
# The result must reproduce the frozen Stage 1.3.1 correlation matrix.
base_res <- residualize_matrix(X, meta, sex_levels)
C_rebuilt <- correlation_from_residuals(base_res$residuals)
max_abs_diff <- max(abs(C_rebuilt - C_ref))
mean_abs_diff <- mean(abs(C_rebuilt - C_ref))

base_validation <- data.table(
  n_samples = nrow(X),
  n_features = ncol(X),
  max_absolute_difference_vs_frozen_C = max_abs_diff,
  mean_absolute_difference_vs_frozen_C = mean_abs_diff,
  tolerance = 1e-6,
  reproduced_within_tolerance = max_abs_diff <= 1e-6,
  interpretation = if (max_abs_diff <= 1e-6) {
    "Reconstructed residual correlation matrix matches frozen Stage 1.3.1 matrix."
  } else {
    "Matrix differs from frozen reference; investigate input alignment/metadata before interpreting stability."
  }
)
write_dt(
  base_validation,
  file.path(OUT_DIR, "00_INPUT_AUDIT", "FROZEN_CORRELATION_REPRODUCTION_CHECK.csv")
)
if (max_abs_diff > 1e-6) {
  stop(
    "Reconstructed base correlation matrix differs from frozen reference. ",
    "Maximum absolute difference = ", signif(max_abs_diff, 6),
    ". Stability analysis stopped to avoid comparing non-identical baselines."
  )
}
log_msg("Frozen correlation reproduction passed; max abs difference = ",
        format(max_abs_diff, scientific = TRUE))

# Confirm that frozen module membership is reproducible from frozen C and k=2.
base_recluster <- cluster_from_correlation(C_ref, k = 2L)
base_membership_j <- module_jaccard_matched(
  ref_module, base_recluster, features
)
write_dt(
  data.table(
    module_id = names(base_membership_j),
    jaccard_vs_frozen_membership = as.numeric(base_membership_j),
    check = "Re-cut frozen correlation matrix at fixed k=2"
  ),
  file.path(OUT_DIR, "00_INPUT_AUDIT", "FROZEN_MODULE_REPRODUCTION_CHECK.csv")
)
if (any(!is.finite(base_membership_j)) || min(base_membership_j) < 0.999999) {
  stop("Frozen module membership could not be reproduced from the frozen correlation matrix.")
}

# ---------------------- 8. THRESHOLD SENSITIVITY -------------------------------
feature_index <- setNames(seq_along(features), features)
pair_i <- match(all_pairs$feature_1, features)
pair_j <- match(all_pairs$feature_2, features)
if (anyNA(pair_i) || anyNA(pair_j)) {
  stop("All-pairs table contains feature IDs absent from the primary matrix.")
}
all_pairs[, pair_key := paste(
  pmin(pair_i, pair_j), pmax(pair_i, pair_j), sep = ":"
)]

base_keys <- unique(all_pairs[
  !is.na(FDR_BH_all_pairs) &
    FDR_BH_all_pairs < 0.05 &
    abs(rho_adjusted) >= EDGE_RHO_THRESHOLD,
  pair_key
])

threshold_rows <- vector("list", length(THRESHOLD_GRID))
threshold_edge_sets <- vector("list", length(THRESHOLD_GRID))
for (i in seq_along(THRESHOLD_GRID)) {
  thr <- THRESHOLD_GRID[i]
  tab <- all_pairs[
    !is.na(FDR_BH_all_pairs) &
      FDR_BH_all_pairs < 0.05 &
      abs(rho_adjusted) >= thr
  ]
  keys <- unique(tab$pair_key)
  intersection_n <- length(intersect(keys, base_keys))
  union_n <- length(union(keys, base_keys))

  threshold_rows[[i]] <- data.table(
    abs_rho_threshold = thr,
    FDR_threshold = 0.05,
    n_edges = nrow(tab),
    n_positive_edges = sum(tab$rho_adjusted > 0),
    n_negative_edges = sum(tab$rho_adjusted < 0),
    median_abs_rho = if (nrow(tab)) median(abs(tab$rho_adjusted)) else NA_real_,
    jaccard_vs_frozen_rho060_network = if (union_n) intersection_n / union_n else NA_real_,
    interpretation = "Threshold sensitivity of the frozen all-pairs table; no model refitting"
  )
  threshold_edge_sets[[i]] <- keys
}
threshold_summary <- rbindlist(threshold_rows, fill = TRUE)
write_dt(
  threshold_summary,
  file.path(OUT_DIR, "02_THRESHOLD_SENSITIVITY", "THRESHOLD_SENSITIVITY_SUMMARY.csv")
)

# Save selected edge identities for each threshold for transparent auditing.
for (i in seq_along(THRESHOLD_GRID)) {
  thr <- THRESHOLD_GRID[i]
  tab <- all_pairs[
    !is.na(FDR_BH_all_pairs) &
      FDR_BH_all_pairs < 0.05 &
      abs(rho_adjusted) >= thr,
    .(feature_1, feature_2, rho_adjusted, P_value, FDR_BH_all_pairs)
  ]
  out_name <- paste0(
    "EDGES_FDR05_ABSRHO",
    gsub("\\.", "p", sprintf("%.2f", thr)),
    ".csv"
  )
  write_dt(
    tab,
    file.path(OUT_DIR, "02_THRESHOLD_SENSITIVITY", out_name)
  )
}

log_msg("Threshold sensitivity completed.")

# ------------------------ 9. BOOTSTRAP STABILITY --------------------------------
boot_checkpoint <- file.path(
  OUT_DIR, "08_CHECKPOINTS", "BOOTSTRAP_CHECKPOINT.rds"
)

boot_edge_cor <- matrix(
  NA_real_, nrow = nrow(edges), ncol = BOOTSTRAP_B
)
boot_jaccard <- matrix(
  NA_real_, nrow = BOOTSTRAP_B, ncol = 2,
  dimnames = list(NULL, c("M01", "M02"))
)
boot_metric_list <- vector("list", BOOTSTRAP_B)
boot_status <- rep("NOT_RUN", BOOTSTRAP_B)
boot_next <- 1L

if (file.exists(boot_checkpoint)) {
  cp <- tryCatch(readRDS(boot_checkpoint), error = function(e) NULL)
  if (!is.null(cp) &&
      identical(cp$version, STABILITY_VERSION) &&
      identical(cp$B, BOOTSTRAP_B) &&
      identical(cp$n_edges, nrow(edges)) &&
      identical(cp$seed, SEED)) {
    boot_edge_cor <- cp$boot_edge_cor
    boot_jaccard <- cp$boot_jaccard
    boot_metric_list <- cp$boot_metric_list
    boot_status <- cp$boot_status
    boot_next <- cp$next_b
    log_msg("Resuming bootstrap from replicate ", boot_next, ".")
  } else {
    log_msg("Existing bootstrap checkpoint does not match this run; starting fresh.")
  }
}

if (boot_next <= BOOTSTRAP_B) {
  for (b in seq.int(boot_next, BOOTSTRAP_B)) {
    set.seed(SEED + b)
    idx <- sample.int(nrow(X), size = nrow(X), replace = TRUE)

    one <- tryCatch({
      rb <- residualize_matrix(
        X[idx, , drop = FALSE],
        meta[idx],
        sex_levels
      )
      Cb <- correlation_from_residuals(rb$residuals)
      em <- edge_metrics_against_frozen(Cb)
      cb <- cluster_from_correlation(Cb, k = 2L)
      mj <- module_jaccard_matched(ref_module, cb, features)

      list(
        edge_rho = em$frozen_edge_rho,
        jaccard = mj,
        metric = data.table(
          bootstrap_id = b,
          status = "SUCCESS",
          design_rank = rb$design_rank,
          n_all_pairs_absrho060 = em$n_all_pairs_absrho060,
          frozen_edge_same_sign_fraction = em$same_sign_fraction,
          frozen_edge_retained_absrho060_fraction = em$retained_fraction,
          frozen_edge_spearman_rho = em$spearman_rho,
          M01_jaccard = unname(mj["M01"]),
          M02_jaccard = unname(mj["M02"]),
          mean_module_jaccard = mean(mj, na.rm = TRUE),
          error_message = NA_character_
        )
      )
    }, error = function(e) {
      list(
        edge_rho = rep(NA_real_, nrow(edges)),
        jaccard = c(M01 = NA_real_, M02 = NA_real_),
        metric = data.table(
          bootstrap_id = b,
          status = "FAILED",
          design_rank = NA_integer_,
          n_all_pairs_absrho060 = NA_integer_,
          frozen_edge_same_sign_fraction = NA_real_,
          frozen_edge_retained_absrho060_fraction = NA_real_,
          frozen_edge_spearman_rho = NA_real_,
          M01_jaccard = NA_real_,
          M02_jaccard = NA_real_,
          mean_module_jaccard = NA_real_,
          error_message = conditionMessage(e)
        )
      )
    })

    boot_edge_cor[, b] <- one$edge_rho
    boot_jaccard[b, ] <- one$jaccard[c("M01", "M02")]
    boot_metric_list[[b]] <- one$metric
    boot_status[b] <- one$metric$status[1]

    if (b %% 25L == 0L || b == BOOTSTRAP_B) {
      saveRDS(
        list(
          version = STABILITY_VERSION,
          B = BOOTSTRAP_B,
          n_edges = nrow(edges),
          seed = SEED,
          next_b = b + 1L,
          boot_edge_cor = boot_edge_cor,
          boot_jaccard = boot_jaccard,
          boot_metric_list = boot_metric_list,
          boot_status = boot_status
        ),
        boot_checkpoint
      )
      log_msg(
        "Bootstrap progress: ", b, "/", BOOTSTRAP_B,
        "; successful=", sum(boot_status == "SUCCESS"),
        "; failed=", sum(boot_status == "FAILED"), "."
      )
    }
  }
}

boot_metrics <- data.table::rbindlist(boot_metric_list, fill = TRUE)
boot_valid <- which(boot_status == "SUCCESS")
if (length(boot_valid) < max(30L, floor(0.80 * BOOTSTRAP_B))) {
  stop(
    "Too few successful bootstrap replicates: ", length(boot_valid),
    " of ", BOOTSTRAP_B, ". Inspect bootstrap errors."
  )
}

write_dt(
  boot_metrics,
  file.path(OUT_DIR, "01_BOOTSTRAP", "BOOTSTRAP_REPLICATE_NETWORK_MODULE_METRICS.csv")
)

edge_boot_valid <- boot_edge_cor[, boot_valid, drop = FALSE]
ref_edge_rho <- edges$rho_adjusted
edge_boot_summary <- data.table(
  feature_1 = edges$feature_1,
  feature_2 = edges$feature_2,
  rho_reference = ref_edge_rho,
  FDR_reference = edges$FDR_BH_all_pairs
)
edge_boot_summary[, bootstrap_rho_median := apply(
  edge_boot_valid, 1, median, na.rm = TRUE
)]
edge_boot_summary[, bootstrap_rho_2.5pct := apply(
  edge_boot_valid, 1, quantile, probs = 0.025, na.rm = TRUE, names = FALSE
)]
edge_boot_summary[, bootstrap_rho_97.5pct := apply(
  edge_boot_valid, 1, quantile, probs = 0.975, na.rm = TRUE, names = FALSE
)]
same_sign_frequency <- vapply(
  seq_len(nrow(edge_boot_valid)),
  function(i) mean(
    sign(edge_boot_valid[i, ]) == sign(ref_edge_rho[i]),
    na.rm = TRUE
  ),
  numeric(1)
)
retention_frequency <- vapply(
  seq_len(nrow(edge_boot_valid)),
  function(i) mean(
    sign(edge_boot_valid[i, ]) == sign(ref_edge_rho[i]) &
      abs(edge_boot_valid[i, ]) >= EDGE_RHO_THRESHOLD,
    na.rm = TRUE
  ),
  numeric(1)
)
edge_boot_summary[, same_sign_frequency := same_sign_frequency]
edge_boot_summary[, absrho060_retention_frequency := retention_frequency]
edge_boot_summary[, stability_band := fifelse(
  absrho060_retention_frequency >= 0.80, "High (>=0.80)",
  fifelse(absrho060_retention_frequency >= 0.50, "Moderate (0.50-0.79)",
          "Low (<0.50)")
)]
setorder(edge_boot_summary, -absrho060_retention_frequency)
write_dt(
  edge_boot_summary,
  file.path(OUT_DIR, "01_BOOTSTRAP", "FROZEN_EDGE_BOOTSTRAP_STABILITY.csv")
)

boot_module_jaccard <- data.table(
  bootstrap_id = boot_valid,
  M01_jaccard = boot_jaccard[boot_valid, "M01"],
  M02_jaccard = boot_jaccard[boot_valid, "M02"]
)
boot_module_jaccard[, mean_module_jaccard := rowMeans(
  .SD, na.rm = TRUE
), .SDcols = c("M01_jaccard", "M02_jaccard")]
write_dt(
  boot_module_jaccard,
  file.path(OUT_DIR, "01_BOOTSTRAP", "BOOTSTRAP_MODULE_JACCARD.csv")
)

module_boot_summary <- rbindlist(lapply(c("M01", "M02"), function(m) {
  v <- boot_module_jaccard[[paste0(m, "_jaccard")]]
  data.table(
    module_id = m,
    n_valid_bootstrap = sum(is.finite(v)),
    median_jaccard = median(v, na.rm = TRUE),
    mean_jaccard = mean(v, na.rm = TRUE),
    percentile_2.5 = quantile(v, 0.025, na.rm = TRUE, names = FALSE),
    percentile_97.5 = quantile(v, 0.975, na.rm = TRUE, names = FALSE),
    fraction_jaccard_ge_0.50 = mean(v >= 0.50, na.rm = TRUE),
    fraction_jaccard_ge_0.80 = mean(v >= 0.80, na.rm = TRUE)
  )
}), fill = TRUE)
write_dt(
  module_boot_summary,
  file.path(OUT_DIR, "01_BOOTSTRAP", "BOOTSTRAP_MODULE_STABILITY_SUMMARY.csv")
)

bootstrap_global_summary <- data.table(
  requested_bootstrap = BOOTSTRAP_B,
  successful_bootstrap = length(boot_valid),
  failed_bootstrap = BOOTSTRAP_B - length(boot_valid),
  success_fraction = length(boot_valid) / BOOTSTRAP_B,
  median_frozen_edge_same_sign_fraction = median(
    boot_metrics[status == "SUCCESS"]$frozen_edge_same_sign_fraction,
    na.rm = TRUE
  ),
  median_frozen_edge_retained_absrho060_fraction = median(
    boot_metrics[status == "SUCCESS"]$frozen_edge_retained_absrho060_fraction,
    na.rm = TRUE
  ),
  percentile_2.5_edge_retention = quantile(
    boot_metrics[status == "SUCCESS"]$frozen_edge_retained_absrho060_fraction,
    0.025, na.rm = TRUE, names = FALSE
  ),
  percentile_97.5_edge_retention = quantile(
    boot_metrics[status == "SUCCESS"]$frozen_edge_retained_absrho060_fraction,
    0.975, na.rm = TRUE, names = FALSE
  ),
  median_bootstrap_edges_absrho060 = median(
    boot_metrics[status == "SUCCESS"]$n_all_pairs_absrho060,
    na.rm = TRUE
  ),
  fraction_frozen_edges_with_retention_ge_0.80 = mean(
    edge_boot_summary$absrho060_retention_frequency >= 0.80,
    na.rm = TRUE
  ),
  median_M01_jaccard = median(boot_module_jaccard$M01_jaccard, na.rm = TRUE),
  median_M02_jaccard = median(boot_module_jaccard$M02_jaccard, na.rm = TRUE)
)
write_dt(
  bootstrap_global_summary,
  file.path(OUT_DIR, "01_BOOTSTRAP", "BOOTSTRAP_GLOBAL_STABILITY_SUMMARY.csv")
)

log_msg(
  "Bootstrap completed: successful ", length(boot_valid),
  "/", BOOTSTRAP_B, "."
)

# ---------------------- 10. LEAVE-ONE-SAMPLE-OUT -------------------------------
loo_file <- file.path(
  OUT_DIR, "03_LEAVE_ONE_OUT", "LEAVE_ONE_SAMPLE_OUT_STABILITY.csv"
)
loo_checkpoint <- file.path(
  OUT_DIR, "08_CHECKPOINTS", "LOO_CHECKPOINT.rds"
)

if (RUN_LEAVE_ONE_OUT) {
  loo_rows <- vector("list", nrow(X))
  loo_next <- 1L

  if (file.exists(loo_checkpoint)) {
    cp <- tryCatch(readRDS(loo_checkpoint), error = function(e) NULL)
    if (!is.null(cp) &&
        identical(cp$version, STABILITY_VERSION) &&
        identical(cp$n_samples, nrow(X))) {
      loo_rows <- cp$loo_rows
      loo_next <- cp$next_i
      log_msg("Resuming LOO from omission ", loo_next, ".")
    } else {
      log_msg("Existing LOO checkpoint does not match; starting fresh.")
    }
  }

  if (loo_next <= nrow(X)) {
    for (i in seq.int(loo_next, nrow(X))) {
      idx <- setdiff(seq_len(nrow(X)), i)
      sid <- meta$sample_id[i]

      one <- tryCatch({
        rr <- residualize_matrix(
          X[idx, , drop = FALSE],
          meta[idx],
          sex_levels
        )
        Cloo <- correlation_from_residuals(rr$residuals)
        em <- edge_metrics_against_frozen(Cloo)
        cl <- cluster_from_correlation(Cloo, k = 2L)
        mj <- module_jaccard_matched(ref_module, cl, features)

        data.table(
          omitted_sample_id = sid,
          omitted_diagnosis = as.character(meta$diagnosis_std[i]),
          omitted_age = meta$Age[i],
          omitted_sex = as.character(meta$Sex[i]),
          is_sample72 = sid == SAMPLE72_ID,
          status = "SUCCESS",
          n_remaining = length(idx),
          n_all_pairs_absrho060 = em$n_all_pairs_absrho060,
          frozen_edge_same_sign_fraction = em$same_sign_fraction,
          frozen_edge_retained_absrho060_fraction = em$retained_fraction,
          frozen_edge_spearman_rho = em$spearman_rho,
          M01_jaccard = unname(mj["M01"]),
          M02_jaccard = unname(mj["M02"]),
          mean_module_jaccard = mean(mj, na.rm = TRUE),
          error_message = NA_character_
        )
      }, error = function(e) {
        data.table(
          omitted_sample_id = sid,
          omitted_diagnosis = as.character(meta$diagnosis_std[i]),
          omitted_age = meta$Age[i],
          omitted_sex = as.character(meta$Sex[i]),
          is_sample72 = sid == SAMPLE72_ID,
          status = "FAILED",
          n_remaining = length(idx),
          n_all_pairs_absrho060 = NA_integer_,
          frozen_edge_same_sign_fraction = NA_real_,
          frozen_edge_retained_absrho060_fraction = NA_real_,
          frozen_edge_spearman_rho = NA_real_,
          M01_jaccard = NA_real_,
          M02_jaccard = NA_real_,
          mean_module_jaccard = NA_real_,
          error_message = conditionMessage(e)
        )
      })

      loo_rows[[i]] <- one

      if (i %% 10L == 0L || i == nrow(X)) {
        saveRDS(
          list(
            version = STABILITY_VERSION,
            n_samples = nrow(X),
            next_i = i + 1L,
            loo_rows = loo_rows
          ),
          loo_checkpoint
        )
        log_msg(
          "LOO progress: ", i, "/", nrow(X),
          "; successful=", sum(vapply(
            loo_rows, function(z) {
              !is.null(z) && identical(z$status[1], "SUCCESS")
            }, logical(1)
          )), "."
        )
      }
    }
  }

  loo_dt <- data.table::rbindlist(loo_rows, fill = TRUE)
  write_dt(loo_dt, loo_file)

  loo_summary <- data.table(
    n_requested = nrow(X),
    n_successful = sum(loo_dt$status == "SUCCESS"),
    n_failed = sum(loo_dt$status != "SUCCESS"),
    median_frozen_edge_retention = median(
      loo_dt[status == "SUCCESS"]$frozen_edge_retained_absrho060_fraction,
      na.rm = TRUE
    ),
    min_frozen_edge_retention = min(
      loo_dt[status == "SUCCESS"]$frozen_edge_retained_absrho060_fraction,
      na.rm = TRUE
    ),
    max_frozen_edge_retention = max(
      loo_dt[status == "SUCCESS"]$frozen_edge_retained_absrho060_fraction,
      na.rm = TRUE
    ),
    median_M01_jaccard = median(
      loo_dt[status == "SUCCESS"]$M01_jaccard, na.rm = TRUE
    ),
    median_M02_jaccard = median(
      loo_dt[status == "SUCCESS"]$M02_jaccard, na.rm = TRUE
    ),
    min_mean_module_jaccard = min(
      loo_dt[status == "SUCCESS"]$mean_module_jaccard, na.rm = TRUE
    )
  )
  write_dt(
    loo_summary,
    file.path(OUT_DIR, "03_LEAVE_ONE_OUT", "LOO_GLOBAL_SUMMARY.csv")
  )
} else {
  loo_dt <- NULL
  loo_summary <- NULL
  log_msg("LOO analysis skipped by user setting.")
}

# ---------------------- 11. AGE 60-80 SENSITIVITY ------------------------------
if ("age_overlap_60_80" %in% names(meta)) {
  age_mask <- parse_flag(meta$age_overlap_60_80)
} else {
  age_mask <- meta$Age >= 60 & meta$Age <= 80
}

age_meta <- copy(meta[age_mask])
age_X <- X[age_mask, , drop = FALSE]
age_group_counts <- age_meta[, .N, by = diagnosis_std][order(diagnosis_std)]
write_dt(
  age_group_counts,
  file.path(OUT_DIR, "04_AGE_60_80_SENSITIVITY", "AGE_60_80_GROUP_COUNTS.csv")
)

if (nrow(age_X) != EXPECTED_AGE_N) {
  stop(
    "Age 60-80 subset expected n=183 but observed n=", nrow(age_X),
    ". Check age_overlap_60_80 definition."
  )
}
age_count_vec <- setNames(
  age_group_counts$N,
  as.character(age_group_counts$diagnosis_std)
)
if (!all(age_count_vec[names(EXPECTED_AGE_COUNTS)] == EXPECTED_AGE_COUNTS)) {
  stop("Age 60-80 diagnosis counts do not match expected 17/83/83.")
}

age_res <- residualize_matrix(age_X, age_meta, sex_levels)
C_age <- correlation_from_residuals(age_res$residuals)
age_edge_metrics <- edge_metrics_against_frozen(C_age)
age_cluster <- cluster_from_correlation(C_age, k = 2L)
age_module_j <- module_jaccard_matched(ref_module, age_cluster, features)

saveRDS(
  C_age,
  file.path(OUT_DIR, "04_AGE_60_80_SENSITIVITY", "AGE_60_80_RESIDUAL_CORRELATION_MATRIX.rds")
)

age_summary <- data.table(
  subset = "Age 60-80",
  n_samples = nrow(age_X),
  n_Control = sum(age_meta$diagnosis_std == "Control"),
  n_MCI = sum(age_meta$diagnosis_std == "MCI"),
  n_AD = sum(age_meta$diagnosis_std == "AD"),
  n_all_pairs_absrho060 = age_edge_metrics$n_all_pairs_absrho060,
  frozen_edge_same_sign_fraction = age_edge_metrics$same_sign_fraction,
  frozen_edge_retained_absrho060_fraction = age_edge_metrics$retained_fraction,
  frozen_edge_spearman_rho = age_edge_metrics$spearman_rho,
  M01_jaccard = unname(age_module_j["M01"]),
  M02_jaccard = unname(age_module_j["M02"]),
  mean_module_jaccard = mean(age_module_j, na.rm = TRUE),
  sample72_included = SAMPLE72_ID %in% age_meta$sample_id
)
write_dt(
  age_summary,
  file.path(OUT_DIR, "04_AGE_60_80_SENSITIVITY", "AGE_60_80_NETWORK_MODULE_STABILITY.csv")
)

age_edge_cor <- as.numeric(C_age[edge_index])
age_edge_detail <- data.table(
  feature_1 = edges$feature_1,
  feature_2 = edges$feature_2,
  rho_full_reference = edges$rho_adjusted,
  rho_age_60_80 = age_edge_cor,
  same_sign = sign(edges$rho_adjusted) == sign(age_edge_cor),
  retained_same_sign_absrho060 =
    sign(edges$rho_adjusted) == sign(age_edge_cor) &
    abs(age_edge_cor) >= EDGE_RHO_THRESHOLD
)
write_dt(
  age_edge_detail,
  file.path(OUT_DIR, "04_AGE_60_80_SENSITIVITY", "FROZEN_EDGE_CORRELATIONS_AGE_60_80.csv")
)

# -------------------------- 12. SAMPLE 72 AUDIT --------------------------------
sample_profiles <- data.table(
  sample_id = rownames(X),
  sample_median = apply(X, 1, median),
  sample_mean = rowMeans(X),
  sample_sd = apply(X, 1, sd),
  sample_min = apply(X, 1, min),
  sample_max = apply(X, 1, max),
  zero_fraction = rowMeans(X == 0),
  missing_fraction = rowMeans(!is.finite(X))
)

s72_index <- match(SAMPLE72_ID, rownames(X))
if (is.na(s72_index)) stop("Sample 72 is not present in the primary matrix.")
s72_meta <- copy(meta[sample_id == SAMPLE72_ID])
if (nrow(s72_meta) != 1L) stop("Sample 72 metadata row is missing or duplicated.")

s72_profile <- sample_profiles[sample_id == SAMPLE72_ID]
# Exclude sample 72 from its own reference distributions so that the
# outlier audit is not attenuated by including the target sample in its peers.
peer_profiles <- sample_profiles[sample_id != SAMPLE72_ID]
all_median_center <- median(peer_profiles$sample_median)
all_median_mad <- mad(peer_profiles$sample_median, constant = 1.4826)
all_mean_center <- median(peer_profiles$sample_mean)
all_mean_mad <- mad(peer_profiles$sample_mean, constant = 1.4826)

ad_rows <- which(
  meta$diagnosis_std == "AD" &
    meta$sample_id != SAMPLE72_ID
)
X_ad <- X[ad_rows, , drop = FALSE]
ad_feature_median <- apply(X_ad, 2, median)
ad_feature_mad <- apply(X_ad, 2, mad, constant = 1.4826)
s72_values <- as.numeric(X[s72_index, ])
names(s72_values) <- features
s72_feature_robust_z <- robust_z(
  s72_values, ad_feature_median, ad_feature_mad
)

s72_feature_audit <- data.table(
  feature_id = features,
  sample72_value = s72_values,
  AD_median = as.numeric(ad_feature_median),
  AD_MAD_robust = as.numeric(ad_feature_mad),
  robust_z_vs_AD = as.numeric(s72_feature_robust_z)
)
s72_feature_audit[, abs_robust_z := abs(robust_z_vs_AD)]
setorder(s72_feature_audit, -abs_robust_z)
write_dt(
  s72_feature_audit,
  file.path(OUT_DIR, "05_SAMPLE72_AUDIT", "SAMPLE72_FEATURE_ROBUST_Z_VS_AD.csv")
)

valid_s72_z <- s72_feature_audit$robust_z_vs_AD[
  is.finite(s72_feature_audit$robust_z_vs_AD)
]

sample72_mask_fields <- data.table(
  primary_keep = NA,
  is_technical_QC = NA,
  warning_only = NA
)
if (!is.null(sample_mask)) {
  sm72 <- sample_mask[sample_id == SAMPLE72_ID]
  if (nrow(sm72) == 1L) {
    for (nm in intersect(
      c("primary_keep", "is_technical_QC", "warning_only"),
      names(sm72)
    )) {
      sample72_mask_fields[, (nm) := as.character(sm72[[nm]][1])]
    }
  }
}

s72_audit_summary <- data.table(
  sample_id = SAMPLE72_ID,
  diagnosis = as.character(s72_meta$diagnosis_std),
  age = s72_meta$Age,
  sex = as.character(s72_meta$Sex),
  age_60_80_flag = age_mask[s72_index],
  sample_median = s72_profile$sample_median,
  sample_mean = s72_profile$sample_mean,
  sample_sd = s72_profile$sample_sd,
  sample_min = s72_profile$sample_min,
  sample_max = s72_profile$sample_max,
  zero_fraction = s72_profile$zero_fraction,
  missing_fraction = s72_profile$missing_fraction,
  sample_median_robust_z_all_samples = robust_z(
    s72_profile$sample_median, all_median_center, all_median_mad
  ),
  sample_mean_robust_z_all_samples = robust_z(
    s72_profile$sample_mean, all_mean_center, all_mean_mad
  ),
  n_AD_reference_samples_excluding_sample72 = length(ad_rows),
  n_AD_features_with_valid_MAD = sum(is.finite(valid_s72_z)),
  n_AD_features_abs_robust_z_ge_3 = sum(abs(valid_s72_z) >= 3),
  n_AD_features_abs_robust_z_ge_4 = sum(abs(valid_s72_z) >= 4),
  median_abs_feature_robust_z_vs_AD = if (length(valid_s72_z)) {
    median(abs(valid_s72_z))
  } else {
    NA_real_
  },
  mask_primary_keep = sample72_mask_fields$primary_keep,
  mask_is_technical_QC = sample72_mask_fields$is_technical_QC,
  mask_warning_only = sample72_mask_fields$warning_only
)
write_dt(
  s72_audit_summary,
  file.path(OUT_DIR, "05_SAMPLE72_AUDIT", "SAMPLE72_GLOBAL_AUDIT_SUMMARY.csv")
)

# Preserve a concise feature-level list for manual review.
write_dt(
  head(s72_feature_audit[is.finite(robust_z_vs_AD)], 30L),
  file.path(OUT_DIR, "05_SAMPLE72_AUDIT", "SAMPLE72_TOP30_FEATURE_OUTLIERS_VS_AD.csv")
)

if (file.exists(corrected_score_file)) {
  s72_score <- data.table::fread(
    corrected_score_file, data.table = TRUE, check.names = FALSE
  )
  if ("sample_id" %in% names(s72_score)) {
    s72_score[, sample_id := as.character(sample_id)]
    write_dt(
      s72_score[sample_id == SAMPLE72_ID],
      file.path(OUT_DIR, "05_SAMPLE72_AUDIT", "SAMPLE72_CORRECTED_MODULE_SCORES.csv")
    )
  }
}

if (RUN_LEAVE_ONE_OUT && !is.null(loo_dt)) {
  write_dt(
    loo_dt[omitted_sample_id == SAMPLE72_ID],
    file.path(OUT_DIR, "05_SAMPLE72_AUDIT", "SAMPLE72_LEAVE_ONE_OUT_NETWORK_IMPACT.csv")
  )
}

log_msg(
  "Sample 72 audit completed; age=", s72_meta$Age,
  "; diagnosis=", as.character(s72_meta$diagnosis_std),
  "; age 60-80 included=", age_mask[s72_index], "."
)

# ----------------------------- 13. FIGURES -------------------------------------
# Figure A: recurrence of frozen selected edges across bootstrap resamples.
p_edge_boot <- ggplot(
  edge_boot_summary,
  aes(x = absrho060_retention_frequency)
) +
  geom_histogram(
    bins = 35, fill = "#2C7896", color = "white", linewidth = 0.25
  ) +
  geom_vline(
    xintercept = c(0.50, 0.80),
    linetype = c("dashed", "dotted"),
    color = c("#C58A2B", "#235B47"),
    linewidth = 0.8
  ) +
  labs(
    title = "Bootstrap recurrence of frozen network edges",
    subtitle = paste0(
      length(boot_valid), " successful resamples; same sign and |rho| >= ",
      EDGE_RHO_THRESHOLD
    ),
    x = "Bootstrap retention frequency",
    y = "Number of frozen edges"
  ) +
  theme_classic(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", color = "#17364A"),
    axis.text = element_text(color = "grey20")
  )
save_plot_all(p_edge_boot, "Figure_Stage1_3_1_2A_Bootstrap_Edge_Stability", 8.5, 5.5)

# Figure B: module membership Jaccard stability.
boot_j_long <- data.table::melt(
  boot_module_jaccard,
  id.vars = "bootstrap_id",
  measure.vars = c("M01_jaccard", "M02_jaccard"),
  variable.name = "module",
  value.name = "jaccard"
)
boot_j_long[, module := sub("_jaccard", "", module)]
p_module_boot <- ggplot(
  boot_j_long,
  aes(x = module, y = jaccard, fill = module)
) +
  geom_violin(trim = FALSE, alpha = 0.28, color = NA) +
  geom_boxplot(width = 0.20, outlier.shape = NA, alpha = 0.78) +
  geom_hline(yintercept = c(0.50, 0.80), linetype = c("dashed", "dotted"),
             color = c("#C58A2B", "#235B47")) +
  scale_fill_manual(values = c(M01 = "#2C7896", M02 = "#806BB0")) +
  coord_cartesian(ylim = c(0, 1)) +
  labs(
    title = "Bootstrap stability of frozen feature modules",
    subtitle = "Jaccard similarity after optimal label matching; k fixed at 2",
    x = NULL,
    y = "Jaccard similarity"
  ) +
  theme_classic(base_size = 12) +
  theme(
    legend.position = "none",
    plot.title = element_text(face = "bold", color = "#17364A")
  )
save_plot_all(p_module_boot, "Figure_Stage1_3_1_2B_Bootstrap_Module_Jaccard", 7.5, 5.5)

# Figure C: edge count under different frozen-table correlation thresholds.
p_threshold <- ggplot(
  threshold_summary,
  aes(x = abs_rho_threshold, y = n_edges)
) +
  geom_line(color = "#2C7896", linewidth = 1) +
  geom_point(color = "#2C7896", size = 2.5) +
  geom_vline(xintercept = EDGE_RHO_THRESHOLD, linetype = "dashed",
             color = "#C58A2B") +
  labs(
    title = "Correlation-threshold sensitivity of the frozen network",
    subtitle = "All-pairs table; BH-FDR < 0.05 retained at every threshold",
    x = "Absolute residual-correlation threshold",
    y = "Number of selected edges"
  ) +
  theme_classic(base_size = 12) +
  theme(plot.title = element_text(face = "bold", color = "#17364A"))
save_plot_all(p_threshold, "Figure_Stage1_3_1_2C_Threshold_Sensitivity", 8, 5.5)

# Figure D: leave-one-out edge and module stability; highlight sample 72.
if (RUN_LEAVE_ONE_OUT && !is.null(loo_dt)) {
  p_loo <- ggplot(
    loo_dt[status == "SUCCESS"],
    aes(
      x = mean_module_jaccard,
      y = frozen_edge_retained_absrho060_fraction,
      color = is_sample72
    )
  ) +
    geom_point(alpha = 0.72, size = 2.0) +
    scale_color_manual(
      values = c("FALSE" = "#477E9D", "TRUE" = "#C46B2E"),
      labels = c("FALSE" = "Other samples", "TRUE" = "Sample 72")
    ) +
    labs(
      title = "Leave-one-sample-out network stability",
      subtitle = "Each point represents omission of one sample",
      x = "Mean module-membership Jaccard",
      y = "Frozen-edge retention fraction",
      color = NULL
    ) +
    theme_classic(base_size = 12) +
    theme(
      plot.title = element_text(face = "bold", color = "#17364A"),
      legend.position = "bottom"
    )
  save_plot_all(p_loo, "Figure_Stage1_3_1_2D_Leave_One_Out_Stability", 8.5, 5.5)
}

# Figure E: full cohort versus age 60-80 subset.
age_compare <- data.table(
  analysis = c("Full cohort", "Age 60-80 subset"),
  frozen_edge_retention = c(
    1,
    age_summary$frozen_edge_retained_absrho060_fraction
  ),
  M01_jaccard = c(1, age_summary$M01_jaccard),
  M02_jaccard = c(1, age_summary$M02_jaccard)
)
age_compare_long <- data.table::melt(
  age_compare,
  id.vars = "analysis",
  variable.name = "metric",
  value.name = "value"
)
p_age <- ggplot(
  age_compare_long,
  aes(x = metric, y = value, fill = analysis)
) +
  geom_col(position = position_dodge(width = 0.72), width = 0.62) +
  scale_fill_manual(values = c(
    "Full cohort" = "#2C7896",
    "Age 60-80 subset" = "#C58A2B"
  )) +
  coord_cartesian(ylim = c(0, 1)) +
  labs(
    title = "Age-restricted sensitivity against the frozen full-cohort reference",
    subtitle = "Edge retention requires same sign and |rho| >= 0.60",
    x = NULL,
    y = "Similarity / retention",
    fill = NULL
  ) +
  theme_classic(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", color = "#17364A"),
    legend.position = "bottom"
  )
save_plot_all(p_age, "Figure_Stage1_3_1_2E_Age_60_80_Sensitivity", 8.5, 5.5)

# Figure F: sample 72 feature-wise robust z scores relative to the AD group.
if (length(valid_s72_z) > 0L) {
  p_s72 <- ggplot(
    data.table(robust_z_vs_AD = valid_s72_z),
    aes(x = robust_z_vs_AD)
  ) +
    geom_histogram(
      bins = 40, fill = "#806BB0", color = "white", linewidth = 0.25
    ) +
    geom_vline(xintercept = c(-3, 3), linetype = "dashed",
               color = "#C46B2E") +
    labs(
      title = "Sample 72: feature-wise robust deviation from the AD group",
      subtitle = "Robust z scores use the AD feature median and scaled MAD",
      x = "Robust z score versus AD",
      y = "Number of features"
    ) +
    theme_classic(base_size = 12) +
    theme(plot.title = element_text(face = "bold", color = "#17364A"))
  save_plot_all(p_s72, "Figure_Stage1_3_1_2F_Sample72_Feature_Outlier_Audit", 8.5, 5.5)
}

# ----------------------------- 14. FINAL REPORT -------------------------------
edge_stability_band_counts <- edge_boot_summary[
  ,
  .N,
  by = stability_band
][order(stability_band)]

loo_report_lines <- if (RUN_LEAVE_ONE_OUT && !is.null(loo_summary)) {
  c(
    paste0("LOO successful: ", loo_summary$n_successful),
    paste0("LOO failed: ", loo_summary$n_failed),
    paste0(
      "LOO frozen-edge retention median/range: ",
      signif(loo_summary$median_frozen_edge_retention, 4), " / ",
      signif(loo_summary$min_frozen_edge_retention, 4), " to ",
      signif(loo_summary$max_frozen_edge_retention, 4)
    ),
    paste0(
      "LOO module Jaccard medians M01/M02: ",
      signif(loo_summary$median_M01_jaccard, 4), " / ",
      signif(loo_summary$median_M02_jaccard, 4)
    )
  )
} else {
  "LOO analysis was not run."
}

s72_loo_text <- "Sample 72 LOO result unavailable."
if (RUN_LEAVE_ONE_OUT && !is.null(loo_dt)) {
  s72_loo <- loo_dt[omitted_sample_id == SAMPLE72_ID]
  if (nrow(s72_loo) == 1L) {
    s72_loo_text <- paste0(
      "Sample 72 LOO: edge retention=",
      signif(s72_loo$frozen_edge_retained_absrho060_fraction, 4),
      "; M01 Jaccard=", signif(s72_loo$M01_jaccard, 4),
      "; M02 Jaccard=", signif(s72_loo$M02_jaccard, 4),
      "; status=", s72_loo$status
    )
  }
}

report <- c(
  "RESULTS 2 | STAGE 1.3.1.2",
  "DATA614 NETWORK AND FEATURE-MODULE STABILITY VALIDATION",
  paste0("Version: ", STABILITY_VERSION),
  paste0("Completed: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  "",
  "1. FROZEN REFERENCE",
  paste0("Samples: ", nrow(X)),
  paste0("Features: ", ncol(X)),
  paste0("Frozen selected edges: ", nrow(edges)),
  paste0("M01 features: ", sum(membership$module_id == "M01")),
  paste0("M02 features: ", sum(membership$module_id == "M02")),
  paste0("Original k=2 mean silhouette: ", signif(silhouette_note, 4)),
  paste0("Reconstructed frozen correlation max abs difference: ",
         format(max_abs_diff, scientific = TRUE)),
  "",
  "2. BOOTSTRAP",
  paste0("Requested resamples: ", BOOTSTRAP_B),
  paste0("Successful resamples: ", length(boot_valid)),
  paste0(
    "Median frozen-edge retention (same sign and |rho|>=0.60): ",
    signif(bootstrap_global_summary$median_frozen_edge_retained_absrho060_fraction, 4)
  ),
  paste0(
    "95% bootstrap percentile range for edge retention: ",
    signif(bootstrap_global_summary$percentile_2.5_edge_retention, 4),
    " to ",
    signif(bootstrap_global_summary$percentile_97.5_edge_retention, 4)
  ),
  paste0(
    "Median module Jaccard M01/M02: ",
    signif(bootstrap_global_summary$median_M01_jaccard, 4),
    " / ",
    signif(bootstrap_global_summary$median_M02_jaccard, 4)
  ),
  "",
  "Edge stability bands:",
  paste(
    paste0(edge_stability_band_counts$stability_band, ": ",
           edge_stability_band_counts$N),
    collapse = "; "
  ),
  "",
  "3. CORRELATION-THRESHOLD SENSITIVITY",
  paste(
    paste0(
      sprintf("%.2f", threshold_summary$abs_rho_threshold),
      " -> ", threshold_summary$n_edges, " edges"
    ),
    collapse = "; "
  ),
  "",
  "4. LEAVE-ONE-SAMPLE-OUT",
  loo_report_lines,
  s72_loo_text,
  "",
  "5. AGE 60-80 SUBSET",
  paste0(
    "n=", age_summary$n_samples,
    "; Control=", age_summary$n_Control,
    "; MCI=", age_summary$n_MCI,
    "; AD=", age_summary$n_AD
  ),
  paste0(
    "Frozen-edge retention=", signif(
      age_summary$frozen_edge_retained_absrho060_fraction, 4
    )
  ),
  paste0(
    "Module Jaccard M01/M02=",
    signif(age_summary$M01_jaccard, 4), " / ",
    signif(age_summary$M02_jaccard, 4)
  ),
  paste0("Sample 72 included in age subset: ", age_summary$sample72_included),
  "",
  "6. SAMPLE 72 AUDIT",
  paste0("Age: ", s72_meta$Age, "; diagnosis: ",
         as.character(s72_meta$diagnosis_std),
         "; sex: ", as.character(s72_meta$Sex)),
  paste0(
    "Sample median/mean/SD: ",
    signif(s72_profile$sample_median, 4), " / ",
    signif(s72_profile$sample_mean, 4), " / ",
    signif(s72_profile$sample_sd, 4)
  ),
  paste0(
    "Robust z of sample median versus all samples: ",
    signif(s72_audit_summary$sample_median_robust_z_all_samples, 4)
  ),
  paste0(
    "AD reference samples excluding sample 72: ",
    s72_audit_summary$n_AD_reference_samples_excluding_sample72
  ),
  paste0(
    "Features with |robust z versus AD peers| >=3 / >=4: ",
    s72_audit_summary$n_AD_features_abs_robust_z_ge_3, " / ",
    s72_audit_summary$n_AD_features_abs_robust_z_ge_4
  ),
  paste0(
    "Sample mask primary_keep / technical_QC / warning_only: ",
    sample72_mask_fields$primary_keep, " / ",
    sample72_mask_fields$is_technical_QC, " / ",
    sample72_mask_fields$warning_only
  ),
  "",
  "7. INTERPRETATION LIMITS",
  "Bootstrap edge recurrence is a stability metric, not a bootstrap BH-significance test.",
  "Module Jaccard is conditional on fixed k=2 and does not validate biochemical identity.",
  "The original silhouette was low; modules remain exploratory feature clusters.",
  "Age 60-80 and LOO analyses are sensitivity analyses, not independent replication.",
  "Sample 72 is audited but is not automatically excluded.",
  "No Stage 1.1 or Stage 1.2 feature-level models were rerun."
)

writeLines(
  report,
  file.path(OUT_DIR, "07_REPORT", "STAGE1_3_1_2_FINAL_REPORT.txt"),
  useBytes = TRUE
)

config <- data.table(
  version = STABILITY_VERSION,
  seed = SEED,
  bootstrap_B = BOOTSTRAP_B,
  edge_rho_threshold = EDGE_RHO_THRESHOLD,
  threshold_grid = paste(THRESHOLD_GRID, collapse = ";"),
  leave_one_out = RUN_LEAVE_ONE_OUT,
  frozen_reference_dir = STAGE131_DIR,
  output_dir = OUT_DIR
)
write_dt(config, file.path(OUT_DIR, "07_REPORT", "RUN_CONFIGURATION.csv"))

manifest <- data.table(
  relative_path = c(
    "00_INPUT_AUDIT/FROZEN_CORRELATION_REPRODUCTION_CHECK.csv",
    "00_INPUT_AUDIT/FROZEN_MODULE_REPRODUCTION_CHECK.csv",
    "02_THRESHOLD_SENSITIVITY/THRESHOLD_SENSITIVITY_SUMMARY.csv",
    "01_BOOTSTRAP/BOOTSTRAP_REPLICATE_NETWORK_MODULE_METRICS.csv",
    "01_BOOTSTRAP/FROZEN_EDGE_BOOTSTRAP_STABILITY.csv",
    "01_BOOTSTRAP/BOOTSTRAP_MODULE_JACCARD.csv",
    "01_BOOTSTRAP/BOOTSTRAP_MODULE_STABILITY_SUMMARY.csv",
    "01_BOOTSTRAP/BOOTSTRAP_GLOBAL_STABILITY_SUMMARY.csv",
    "03_LEAVE_ONE_OUT/LEAVE_ONE_SAMPLE_OUT_STABILITY.csv",
    "04_AGE_60_80_SENSITIVITY/AGE_60_80_NETWORK_MODULE_STABILITY.csv",
    "05_SAMPLE72_AUDIT/SAMPLE72_GLOBAL_AUDIT_SUMMARY.csv",
    "05_SAMPLE72_AUDIT/SAMPLE72_FEATURE_ROBUST_Z_VS_AD.csv",
    "07_REPORT/STAGE1_3_1_2_FINAL_REPORT.txt"
  ),
  status = "expected output; see filesystem for completed run"
)
write_dt(manifest, file.path(OUT_DIR, "07_REPORT", "OUTPUT_MANIFEST.csv"))

log_msg("STAGE 1.3.1.2 COMPLETED")
log_msg("Output directory: ", OUT_DIR)
log_msg("Bootstrap successful: ", length(boot_valid), "/", BOOTSTRAP_B)
if (RUN_LEAVE_ONE_OUT && !is.null(loo_summary)) {
  log_msg("LOO successful: ", loo_summary$n_successful, "/", nrow(X))
}

cat("\nSTAGE 1.3.1.2 COMPLETED\n")
cat("Output directory: ", OUT_DIR, "\n", sep = "")
cat("\nBootstrap global summary:\n")
print(bootstrap_global_summary)
cat("\nModule bootstrap summary:\n")
print(module_boot_summary)
cat("\nThreshold sensitivity:\n")
print(threshold_summary)
cat("\nAge 60-80 sensitivity:\n")
print(age_summary)
cat("\nSample 72 audit:\n")
print(s72_audit_summary)
if (RUN_LEAVE_ONE_OUT && !is.null(loo_summary)) {
  cat("\nLOO summary:\n")
  print(loo_summary)
}
