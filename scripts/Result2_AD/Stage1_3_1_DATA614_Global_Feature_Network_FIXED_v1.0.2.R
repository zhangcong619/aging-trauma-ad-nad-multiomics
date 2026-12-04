# =============================================================================
# RESULTS 2 | STAGE 1.3.1
# DATA614 global feature architecture and NAD-related mass-compatibility screen
# Version 1.0.2 | diagnosis-label and heatmap-table compatibility fixes
#
# Scope:
#   1) Reuse frozen Stage 1.1 feature-level differential/clinical results.
#   2) Reuse frozen Stage 1.2 interaction results when available.
#   3) Build a diagnosis/age/sex-adjusted feature correlation network.
#   4) Derive data-driven feature modules and module eigenscores.
#   5) Summarize frozen evidence by module; do not refit 607 feature models.
#   6) Conduct an exploratory positive-ion m/z compatibility screen against
#      a small formula-based NAD / tryptophan-kynurenine reference list.
#
# Critical interpretation limits:
#   - DATA614 has 607 unresolved m/z-retention-time features.
#   - A mass match is NOT a chemical identification.
#   - No compound-level KEGG/Reactome enrichment is performed.
#   - Direct NAD+/NADH pool concentrations are not inferred.
#   - Cohort matrices are not pooled in this script.
#
# Input root:
#   @AD8_ROOT@/Data_Organized_By_Dataset_20261110_v2
# Output root:
#   @AD8_ROOT@/Result2_AD_Global_Metabolic_Remodeling
# =============================================================================

options(stringsAsFactors = FALSE, scipen = 999)

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

if (!requireNamespace("cluster", quietly = TRUE)) {
  stop("Package 'cluster' is required. Install it with install.packages('cluster').")
}

# ------------------------------- 1. PATHS -------------------------------------

DATA_ROOT <- "@AD8_ROOT@/Data_Organized_By_Dataset_20261110_v2"
RESULT_ROOT <- "@AD8_ROOT@/Result2_AD_Global_Metabolic_Remodeling"

DATA_DIR <- file.path(DATA_ROOT, "AD_processed_DATA614")

STAGE11_DIR <- file.path(
  RESULT_ROOT, "Stage1_1_DATA614_Differential_Analysis"
)
STAGE12_DIR <- file.path(
  RESULT_ROOT, "Stage1_2_DATA614_Clinical_Pathology_Association"
)
STAGE1221_DIR <- file.path(
  RESULT_ROOT, "Stage1_2_2_1_DATA614_TargetFeature_FloorValue_Audit"
)

OUT_DIR <- file.path(
  RESULT_ROOT, "Stage1_3_1_DATA614_Global_Feature_Network"
)

DIRS <- c(
  "00_INPUT_AUDIT",
  "01_GLOBAL_FEATURE_PROFILE",
  "02_FEATURE_NETWORK",
  "03_FEATURE_MODULES",
  "04_NAD_MASS_COMPATIBILITY",
  "05_FROZEN_EVIDENCE_INTEGRATION",
  "06_FIGURES",
  "07_REPORT"
)

for (d in DIRS) {
  dir.create(file.path(OUT_DIR, d), recursive = TRUE, showWarnings = FALSE)
}

LOG_FILE <- file.path(OUT_DIR, "07_REPORT", "STAGE1_3_1_RUN_LOG.txt")
log_msg <- function(...) {
  msg <- paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " | ",
                paste(..., collapse = ""))
  cat(msg, "\n")
  cat(msg, "\n", file = LOG_FILE, append = TRUE)
}

write_dt <- function(x, path) {
  data.table::fwrite(as.data.table(x), path, na = "")
}

read_csv_required <- function(path, label = basename(path)) {
  if (!file.exists(path)) {
    stop("Required file not found: ", label, "\nPath: ", path)
  }
  data.table::fread(path, data.table = TRUE, check.names = FALSE)
}

read_csv_optional <- function(path) {
  if (!file.exists(path)) return(NULL)
  data.table::fread(path, data.table = TRUE, check.names = FALSE)
}

save_plot_all <- function(plot, stem, width = 10, height = 7) {
  fig_dir <- file.path(OUT_DIR, "06_FIGURES")
  ggplot2::ggsave(
    filename = file.path(fig_dir, paste0(stem, ".pdf")),
    plot = plot, width = width, height = height, units = "in",
    device = "pdf", bg = "white"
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

log_msg("STAGE 1.3.1 STARTED")
log_msg("Data root: ", DATA_ROOT)
log_msg("Output: ", OUT_DIR)
log_msg("No 607-feature Stage 1.1 or Stage 1.2 models will be refitted.")

# ------------------------- 2. INPUT FILE VALIDATION ----------------------------

matrix_file <- file.path(DATA_DIR, "AD_processed_DATA614__primary_matrix.rds")
sample_file <- file.path(DATA_DIR, "AD_processed_DATA614__sample_map.csv")
sample_mask_file <- file.path(DATA_DIR, "AD_processed_DATA614__sample_mask.csv")
feature_mask_file <- file.path(DATA_DIR, "AD_processed_DATA614__feature_mask.csv")
annotation_file <- file.path(DATA_DIR, "AD_processed_DATA614__source_annotation.csv")

X <- as.matrix(readRDS(matrix_file))
storage.mode(X) <- "numeric"

if (is.null(rownames(X)) || is.null(colnames(X))) {
  stop("Primary matrix must contain sample row names and feature column names.")
}
rownames(X) <- as.character(rownames(X))
colnames(X) <- as.character(colnames(X))

meta <- read_csv_required(sample_file, "DATA614 sample_map")
if (!"sample_id" %in% names(meta)) {
  stop("sample_map has no 'sample_id' column.")
}
meta[, sample_id := as.character(sample_id)]

if (anyDuplicated(meta$sample_id)) {
  stop("Duplicate sample_id values detected in DATA614 sample_map.")
}
if (anyDuplicated(rownames(X))) {
  stop("Duplicate row names detected in DATA614 primary matrix.")
}
if (!setequal(rownames(X), meta$sample_id)) {
  missing_in_meta <- setdiff(rownames(X), meta$sample_id)
  missing_in_matrix <- setdiff(meta$sample_id, rownames(X))
  write_dt(
    data.table(
      mismatch_type = c(
        rep("matrix_sample_missing_from_map", length(missing_in_meta)),
        rep("map_sample_missing_from_matrix", length(missing_in_matrix))
      ),
      sample_id = c(missing_in_meta, missing_in_matrix)
    ),
    file.path(OUT_DIR, "00_INPUT_AUDIT", "SAMPLE_ID_ALIGNMENT_FAILURE.csv")
  )
  stop("Sample IDs do not match exactly. Matching by row order is prohibited.")
}

meta <- meta[match(rownames(X), sample_id)]
stopifnot(identical(meta$sample_id, rownames(X)))

# Diagnosis normalization: lowercase first, then remove punctuation/spacing.
diag_source_col <- if ("Diagnostic" %in% names(meta)) {
  "Diagnostic"
} else if ("group" %in% names(meta)) {
  "group"
} else {
  stop("No Diagnostic/group column found in sample_map.")
}

diag_raw <- trimws(as.character(meta[[diag_source_col]]))
diag_norm <- gsub("[^a-z0-9]", "", tolower(diag_raw), perl = TRUE)

# Preserve the original labels and their counts for a transparent audit.
raw_diag_counts <- data.table::as.data.table(table(
  raw_diagnosis = diag_raw,
  useNA = "ifany"
))
data.table::setnames(raw_diag_counts, "N", "n")
write_dt(
  raw_diag_counts,
  file.path(OUT_DIR, "00_INPUT_AUDIT", "DIAGNOSIS_LABEL_COUNTS_RAW.csv")
)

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
  stop("Unmapped diagnosis labels detected. See UNMAPPED_DIAGNOSIS_LABELS.csv.")
}

meta[, diagnosis_std := factor(
  diagnosis_std, levels = c("Control", "MCI", "AD")
)]

if (!"Age" %in% names(meta) || !"Sex" %in% names(meta)) {
  stop("Age and Sex are required for the prespecified residual correlation model.")
}
meta[, Age := suppressWarnings(as.numeric(Age))]
meta[, Sex := factor(trimws(as.character(Sex)))]

if (anyNA(meta$Age) || anyNA(meta$Sex)) {
  stop("Age or Sex contains missing values; resolve metadata before network analysis.")
}
if (nrow(X) != 212L || ncol(X) != 607L) {
  log_msg("WARNING: expected DATA614 matrix 212 x 607; observed ",
          nrow(X), " x ", ncol(X), ". Continuing only after ID validation.")
}

expected_counts <- c(Control = 20L, MCI = 89L, AD = 103L)
observed_counts <- table(meta$diagnosis_std)
count_check <- data.table(
  diagnosis = names(expected_counts),
  expected_n = as.integer(expected_counts),
  observed_n = as.integer(observed_counts[names(expected_counts)])
)
count_check[, matches_expected := expected_n == observed_n]
write_dt(count_check, file.path(
  OUT_DIR, "00_INPUT_AUDIT", "DIAGNOSIS_GROUP_COUNT_VALIDATION.csv"
))
if (!all(count_check$matches_expected)) {
  stop("DATA614 diagnosis counts differ from the frozen reference (20/89/103).")
}

sample_mask <- read_csv_optional(sample_mask_file)
feature_mask <- read_csv_optional(feature_mask_file)
annotation <- read_csv_required(annotation_file, "DATA614 source_annotation")

if (!is.null(sample_mask) && "sample_id" %in% names(sample_mask)) {
  sample_mask[, sample_id := as.character(sample_id)]
  if ("primary_keep" %in% names(sample_mask)) {
    sample_mask <- sample_mask[match(meta$sample_id, sample_id)]
    if (anyNA(sample_mask$sample_id)) {
      stop("sample_mask does not align to the 212 matrix samples.")
    }
    if (any(!sample_mask$primary_keep)) {
      log_msg("WARNING: sample_mask contains non-primary samples among matrix rows; ",
              "no sample will be removed automatically.")
    }
  }
}

if (!"feature" %in% names(annotation)) {
  stop("source_annotation has no 'feature' column.")
}
annotation[, feature := as.character(feature)]
if (!setequal(colnames(X), annotation$feature)) {
  stop("Feature IDs in matrix and source_annotation do not match exactly.")
}
annotation <- annotation[match(colnames(X), feature)]

if (!is.null(feature_mask) && "feature" %in% names(feature_mask)) {
  feature_mask[, feature := as.character(feature)]
  feature_mask <- feature_mask[match(colnames(X), feature)]
  if (anyNA(feature_mask$feature)) {
    stop("feature_mask does not align to the 607 matrix features.")
  }
}

if (any(!is.finite(X))) {
  log_msg("WARNING: non-finite values found in primary matrix: ",
          sum(!is.finite(X)))
}

# Record input provenance and do not remove warning-only samples.
input_audit <- data.table(
  item = c(
    "matrix_rows", "matrix_features", "matrix_missing_values",
    "sample_map_rows", "sample_id_exact_match", "diagnosis_source_column",
    "Control_n", "MCI_n", "AD_n", "sample_mask_present",
    "feature_mask_present", "annotation_rows"
  ),
  value = c(
    nrow(X), ncol(X), sum(is.na(X)), nrow(meta), TRUE, diag_source_col,
    observed_counts["Control"], observed_counts["MCI"], observed_counts["AD"],
    !is.null(sample_mask), !is.null(feature_mask), nrow(annotation)
  )
)
write_dt(input_audit, file.path(
  OUT_DIR, "00_INPUT_AUDIT", "STAGE1_3_1_INPUT_VALIDATION.csv"
))
write_dt(meta, file.path(
  OUT_DIR, "00_INPUT_AUDIT", "ALIGNED_DATA614_SAMPLE_METADATA.csv"
))
write_dt(annotation, file.path(
  OUT_DIR, "00_INPUT_AUDIT", "ALIGNED_DATA614_FEATURE_ANNOTATION.csv"
))

log_msg("Input validation passed: ", nrow(X), " samples x ",
        ncol(X), " features.")

# ---------------------- 3. FROZEN STAGE 1.1 / 1.2 INPUTS -----------------------

frozen_contrast_file <- file.path(
  STAGE11_DIR, "01_PRIMARY_DIFFERENTIAL", "ALL_CONTRASTS.csv"
)
frozen_contrasts <- read_csv_required(
  frozen_contrast_file, "Stage 1.1 ALL_CONTRASTS.csv"
)

required_contrast_cols <- c(
  "feature_id", "contrast", "logFC", "P.Value",
  "FDR_global_3_contrasts"
)
if (!all(required_contrast_cols %in% names(frozen_contrasts))) {
  stop("Frozen Stage 1.1 ALL_CONTRASTS.csv is missing required columns.")
}
if (uniqueN(frozen_contrasts$feature_id) != ncol(X)) {
  stop("Frozen Stage 1.1 contrast table does not cover all DATA614 features.")
}

clinical_markers <- c(
  "MMSE", "CSF_Amyloid", "CSF_Total_tau", "CSF_pTau"
)
clinical_list <- list()

for (marker in clinical_markers) {
  f <- file.path(
    STAGE11_DIR, "02_CLINICAL_ASSOCIATIONS",
    paste0(marker, "_ALL_FEATURES.csv")
  )
  tab <- read_csv_required(f, paste0("Stage 1.1 ", marker, " results"))
  if (!"feature_id" %in% names(tab)) {
    stop("Frozen clinical table lacks feature_id: ", marker)
  }
  tab[, marker := marker]
  clinical_list[[marker]] <- tab
}
frozen_clinical <- rbindlist(clinical_list, fill = TRUE)

# Stage 1.2 interaction results are read only; no interaction model is refitted.
interaction_list <- list()
for (marker in clinical_markers) {
  f <- file.path(
    STAGE12_DIR, "02_DIAGNOSIS_INTERACTION", marker,
    paste0(marker, "_INTERACTION_OMNIBUS_ALL_FEATURES.csv")
  )
  tab <- read_csv_optional(f)
  if (!is.null(tab) && "feature_id" %in% names(tab)) {
    tab[, marker := marker]
    interaction_list[[marker]] <- tab
  }
}
frozen_interactions <- if (length(interaction_list)) {
  rbindlist(interaction_list, fill = TRUE)
} else {
  NULL
}

target_floor_file <- file.path(
  STAGE1221_DIR, "04_ANNOTATION_AND_METADATA",
  "TARGET_FEATURE_MASK_ROWS.csv"
)
target_floor_audit <- read_csv_optional(target_floor_file)

write_dt(
  data.table(
    reference = c(
      "Stage1.1_all_contrasts",
      "Stage1.1_clinical_associations",
      "Stage1.2_interaction_results",
      "Stage1.2.2.1_target_floor_audit"
    ),
    loaded = c(
      TRUE, TRUE, !is.null(frozen_interactions),
      !is.null(target_floor_audit)
    ),
    action = c(
      "Read only; no model refit",
      "Read only; no model refit",
      "Read only; no model refit",
      "Read only; no model refit"
    )
  ),
  file.path(OUT_DIR, "00_INPUT_AUDIT", "FROZEN_STAGE_RESULTS_REUSE_AUDIT.csv")
)

log_msg("Frozen Stage 1.1 results imported. Feature-level models will not be rerun.")

# ----------------------- 4. GLOBAL FEATURE PROFILE -----------------------------

feature_mean <- colMeans(X, na.rm = TRUE)
feature_sd <- apply(X, 2, sd, na.rm = TRUE)
feature_mad <- apply(X, 2, mad, na.rm = TRUE)
feature_iqr <- apply(X, 2, IQR, na.rm = TRUE)
feature_missing <- colMeans(is.na(X))

feature_profile <- data.table(
  feature_id = colnames(X),
  mean_log2_intensity = as.numeric(feature_mean),
  sd_log2_intensity = as.numeric(feature_sd),
  mad_log2_intensity = as.numeric(feature_mad),
  iqr_log2_intensity = as.numeric(feature_iqr),
  missing_fraction = as.numeric(feature_missing)
)
feature_profile <- merge(
  feature_profile,
  annotation,
  by.x = "feature_id",
  by.y = "feature",
  all.x = TRUE,
  sort = FALSE
)
if (!is.null(feature_mask)) {
  feature_profile <- merge(
    feature_profile, feature_mask,
    by.x = "feature_id", by.y = "feature",
    all.x = TRUE, sort = FALSE
  )
}
write_dt(
  feature_profile,
  file.path(OUT_DIR, "01_GLOBAL_FEATURE_PROFILE",
            "DATA614_ALL_FEATURES_GLOBAL_PROFILE.csv")
)

sample_profile <- data.table(
  sample_id = rownames(X),
  diagnosis = as.character(meta$diagnosis_std),
  age = meta$Age,
  sex = as.character(meta$Sex),
  sample_median = apply(X, 1, median, na.rm = TRUE),
  sample_mean = rowMeans(X, na.rm = TRUE),
  sample_sd = apply(X, 1, sd, na.rm = TRUE),
  sample_missing_fraction = rowMeans(is.na(X))
)
write_dt(
  sample_profile,
  file.path(OUT_DIR, "01_GLOBAL_FEATURE_PROFILE",
            "DATA614_SAMPLE_GLOBAL_PROFILE.csv")
)

# -------------------- 5. COVARIATE-ADJUSTED FEATURE NETWORK --------------------

# Residualize each feature for diagnosis, age and sex before correlation.
# This avoids interpreting raw between-diagnosis shifts as feature co-regulation.
design <- model.matrix(~ diagnosis_std + Age + Sex, data = meta)
residual_matrix <- matrix(
  NA_real_, nrow = nrow(X), ncol = ncol(X),
  dimnames = dimnames(X)
)

for (j in seq_len(ncol(X))) {
  y <- as.numeric(X[, j])
  ok <- is.finite(y)
  if (sum(ok) <= ncol(design) + 5L) next
  fit <- lm.fit(x = design[ok, , drop = FALSE], y = y[ok])
  residual_matrix[ok, j] <- fit$residuals
}

resid_sd <- apply(residual_matrix, 2, sd, na.rm = TRUE)
network_features <- names(resid_sd)[is.finite(resid_sd) & resid_sd > 1e-10]

if (length(network_features) < 10L) {
  stop("Too few non-constant residual features for network analysis.")
}

R <- residual_matrix[, network_features, drop = FALSE]
cor_mat <- cor(R, use = "pairwise.complete.obs", method = "pearson")
cor_mat[!is.finite(cor_mat)] <- 0
diag(cor_mat) <- 1

finite_mat <- 1L * is.finite(R)
n_pair_mat <- crossprod(finite_mat)
upper_idx <- which(upper.tri(cor_mat), arr.ind = TRUE)

rho_vec <- cor_mat[upper_idx]
n_vec <- n_pair_mat[upper_idx]
df_vec <- pmax(n_vec - 2, 1)
rho_clip <- pmax(pmin(rho_vec, 0.999999999), -0.999999999)
t_vec <- abs(rho_clip) * sqrt(df_vec / pmax(1 - rho_clip^2, 1e-12))
p_vec <- 2 * pt(-t_vec, df = df_vec)
p_vec[n_vec < 5 | !is.finite(p_vec)] <- NA_real_
q_vec <- p.adjust(p_vec, method = "BH")

edge_all <- data.table(
  feature_1 = network_features[upper_idx[, 1]],
  feature_2 = network_features[upper_idx[, 2]],
  rho_adjusted = as.numeric(rho_vec),
  n_pair = as.integer(n_vec),
  P_value = as.numeric(p_vec),
  FDR_BH_all_pairs = as.numeric(q_vec)
)
write_dt(
  edge_all,
  file.path(OUT_DIR, "02_FEATURE_NETWORK",
            "DATA614_ALL_PAIRWISE_RESIDUAL_CORRELATIONS.csv")
)

EDGE_RHO_MIN <- 0.60
edge_selected <- edge_all[
  !is.na(FDR_BH_all_pairs) &
    FDR_BH_all_pairs < 0.05 &
    abs(rho_adjusted) >= EDGE_RHO_MIN
]
write_dt(
  edge_selected,
  file.path(OUT_DIR, "02_FEATURE_NETWORK",
            "DATA614_SELECTED_NETWORK_EDGES_rho060_FDR05.csv")
)
saveRDS(
  cor_mat,
  file.path(OUT_DIR, "02_FEATURE_NETWORK",
            "DATA614_COVARIATE_ADJUSTED_CORRELATION_MATRIX.rds")
)
write.csv(
  cor_mat,
  file.path(OUT_DIR, "02_FEATURE_NETWORK",
            "DATA614_COVARIATE_ADJUSTED_CORRELATION_MATRIX.csv"),
  row.names = TRUE
)

degree_tab <- data.table(feature_id = network_features, network_degree = 0L)
if (nrow(edge_selected) > 0L) {
  deg <- table(c(edge_selected$feature_1, edge_selected$feature_2))
  degree_tab[match(names(deg), feature_id), network_degree := as.integer(deg)]
}
write_dt(
  degree_tab,
  file.path(OUT_DIR, "02_FEATURE_NETWORK",
            "DATA614_FEATURE_NETWORK_DEGREE.csv")
)

network_summary <- data.table(
  n_network_features = length(network_features),
  n_possible_edges = nrow(edge_all),
  n_edges_FDR05_absrho060 = nrow(edge_selected),
  rho_threshold = EDGE_RHO_MIN,
  FDR_threshold = 0.05,
  residualization = "diagnosis + age + sex",
  correlation = "Pearson correlation of model residuals",
  interpretation = "Exploratory feature-level co-variation; not biochemical flux"
)
write_dt(
  network_summary,
  file.path(OUT_DIR, "02_FEATURE_NETWORK",
            "DATA614_NETWORK_SUMMARY.csv")
)

# --------------------------- 6. FEATURE MODULES --------------------------------

# Signed correlation distance: highly positive correlations are close;
# anticorrelated features are not automatically placed in the same module.
distance_matrix <- as.dist((1 - cor_mat) / 2)
hc <- hclust(distance_matrix, method = "average")

k_candidates <- 2:min(10L, length(network_features) - 1L)
silhouette_rows <- list()

for (k in k_candidates) {
  cl <- cutree(hc, k = k)
  sil <- tryCatch(
    cluster::silhouette(cl, distance_matrix),
    error = function(e) NULL
  )
  if (!is.null(sil)) {
    silhouette_rows[[length(silhouette_rows) + 1L]] <- data.table(
      k = k,
      mean_silhouette = mean(sil[, "sil_width"], na.rm = TRUE)
    )
  }
}

silhouette_table <- rbindlist(silhouette_rows, fill = TRUE)
if (nrow(silhouette_table) == 0L) {
  stop("Could not calculate silhouette scores for feature module selection.")
}
best_k <- silhouette_table[which.max(mean_silhouette), k]
module_raw <- cutree(hc, k = best_k)

module_levels <- sort(unique(module_raw))
module_lookup <- setNames(
  sprintf("M%02d", seq_along(module_levels)),
  as.character(module_levels)
)
module_id <- unname(module_lookup[as.character(module_raw)])

module_membership <- data.table(
  feature_id = names(module_raw),
  module_id = module_id
)
module_membership <- merge(
  module_membership, degree_tab,
  by = "feature_id", all.x = TRUE, sort = FALSE
)
module_membership[is.na(network_degree), network_degree := 0L]

write_dt(
  silhouette_table,
  file.path(OUT_DIR, "03_FEATURE_MODULES",
            "FEATURE_MODULE_SILHOUETTE_SELECTION.csv")
)
write_dt(
  module_membership,
  file.path(OUT_DIR, "03_FEATURE_MODULES",
            "DATA614_FEATURE_MODULE_MEMBERSHIP.csv")
)
saveRDS(
  list(hclust = hc, correlation = cor_mat, module_membership = module_membership),
  file.path(OUT_DIR, "03_FEATURE_MODULES",
            "DATA614_FEATURE_MODULE_OBJECT.rds")
)

# Calculate a PC1 module eigenscore for each sample.
module_score_list <- list()
loading_list <- list()

for (m in unique(module_membership$module_id)) {
  fids <- module_membership[module_id == m, feature_id]
  Z <- scale(R[, fids, drop = FALSE], center = TRUE, scale = TRUE)
  Z <- as.matrix(Z)
  Z[!is.finite(Z)] <- 0

  if (ncol(Z) == 1L) {
    score <- as.numeric(Z[, 1])
    loadings <- data.table(
      feature_id = fids,
      module_id = m,
      PC1_loading = 1
    )
    variance_explained <- 1
  } else {
    pc <- prcomp(Z, center = FALSE, scale. = FALSE)
    score <- as.numeric(pc$x[, 1])
    loading <- as.numeric(pc$rotation[, 1])
    if (sum(loading, na.rm = TRUE) < 0) {
      score <- -score
      loading <- -loading
    }
    loadings <- data.table(
      feature_id = fids,
      module_id = m,
      PC1_loading = loading
    )
    variance_explained <- (pc$sdev[1]^2) / sum(pc$sdev^2)
  }

  module_score_list[[m]] <- data.table(
    sample_id = rownames(X),
    module_id = m,
    module_eigengene = score
  )
  loading_list[[m]] <- loadings
  module_membership[
    module_id == m,
    PC1_variance_explained := variance_explained
  ]
}

module_scores_long <- rbindlist(module_score_list, fill = TRUE)
module_loadings <- rbindlist(loading_list, fill = TRUE)
module_scores_wide <- dcast(
  module_scores_long, sample_id ~ module_id,
  value.var = "module_eigengene"
)

write_dt(
  module_scores_long,
  file.path(OUT_DIR, "03_FEATURE_MODULES",
            "DATA614_MODULE_EIGENSCORES_LONG.csv")
)
write_dt(
  module_scores_wide,
  file.path(OUT_DIR, "03_FEATURE_MODULES",
            "DATA614_MODULE_EIGENSCORES_WIDE.csv")
)
write_dt(
  module_loadings,
  file.path(OUT_DIR, "03_FEATURE_MODULES",
            "DATA614_MODULE_PC1_LOADINGS.csv")
)
write_dt(
  module_membership,
  file.path(OUT_DIR, "03_FEATURE_MODULES",
            "DATA614_FEATURE_MODULE_MEMBERSHIP.csv")
)

# Module-level diagnosis contrasts are new aggregate analyses.
# No feature-level differential model is refitted.
linear_contrast <- function(fit, contrast_name) {
  b <- coef(fit)
  V <- tryCatch(vcov(fit), error = function(e) NULL)
  if (is.null(V) || any(!is.finite(b))) {
    return(data.table(
      contrast = contrast_name, estimate = NA_real_, SE = NA_real_,
      CI95_lower = NA_real_, CI95_upper = NA_real_, P_value = NA_real_
    ))
  }

  L <- rep(0, length(b))
  names(L) <- names(b)

  if (contrast_name == "MCI_vs_Control") {
    if (!"diagnosis_stdMCI" %in% names(b)) {
      return(data.table(
        contrast = contrast_name, estimate = NA_real_, SE = NA_real_,
        CI95_lower = NA_real_, CI95_upper = NA_real_, P_value = NA_real_
      ))
    }
    L["diagnosis_stdMCI"] <- 1
  } else if (contrast_name == "AD_vs_Control") {
    if (!"diagnosis_stdAD" %in% names(b)) {
      return(data.table(
        contrast = contrast_name, estimate = NA_real_, SE = NA_real_,
        CI95_lower = NA_real_, CI95_upper = NA_real_, P_value = NA_real_
      ))
    }
    L["diagnosis_stdAD"] <- 1
  } else if (contrast_name == "AD_vs_MCI") {
    if (!all(c("diagnosis_stdAD", "diagnosis_stdMCI") %in% names(b))) {
      return(data.table(
        contrast = contrast_name, estimate = NA_real_, SE = NA_real_,
        CI95_lower = NA_real_, CI95_upper = NA_real_, P_value = NA_real_
      ))
    }
    L["diagnosis_stdAD"] <- 1
    L["diagnosis_stdMCI"] <- -1
  }

  estimate <- sum(L * b)
  se <- sqrt(as.numeric(t(L) %*% V %*% L))
  df <- df.residual(fit)
  tval <- estimate / se
  pval <- 2 * pt(-abs(tval), df = df)
  crit <- qt(0.975, df = df)

  data.table(
    contrast = contrast_name,
    estimate = estimate,
    SE = se,
    CI95_lower = estimate - crit * se,
    CI95_upper = estimate + crit * se,
    P_value = pval
  )
}

module_model_rows <- list()
for (m in unique(module_scores_long$module_id)) {
  d <- merge(
    module_scores_long[module_id == m],
    meta[, .(sample_id, diagnosis_std, Age, Sex)],
    by = "sample_id", all.x = TRUE, sort = FALSE
  )
  fit <- lm(module_eigengene ~ diagnosis_std + Age + Sex, data = d)
  for (contrast_name in c(
    "MCI_vs_Control", "AD_vs_Control", "AD_vs_MCI"
  )) {
    z <- linear_contrast(fit, contrast_name)
    z[, module_id := m]
    z[, n := nrow(d)]
    module_model_rows[[length(module_model_rows) + 1L]] <- z
  }
}

module_diagnosis_results <- rbindlist(module_model_rows, fill = TRUE)
module_diagnosis_results[, FDR_BH_modules := p.adjust(P_value, method = "BH")]
write_dt(
  module_diagnosis_results,
  file.path(OUT_DIR, "03_FEATURE_MODULES",
            "DATA614_MODULE_DIAGNOSIS_ASSOCIATIONS.csv")
)

# -------------------- 7. FROZEN EVIDENCE BY MODULE ------------------------------

module_contrast <- merge(
  frozen_contrasts,
  module_membership[, .(feature_id, module_id)],
  by = "feature_id", all.x = TRUE, sort = FALSE
)

module_contrast_summary <- module_contrast[
  , .(
    n_features = .N,
    median_logFC = median(logFC, na.rm = TRUE),
    mean_logFC = mean(logFC, na.rm = TRUE),
    proportion_positive_logFC = mean(logFC > 0, na.rm = TRUE),
    min_nominal_P = min(P.Value, na.rm = TRUE),
    min_global_FDR = min(FDR_global_3_contrasts, na.rm = TRUE),
    n_global_FDR05 = sum(FDR_global_3_contrasts < 0.05, na.rm = TRUE)
  ),
  by = .(module_id, contrast)
]
write_dt(
  module_contrast_summary,
  file.path(OUT_DIR, "05_FROZEN_EVIDENCE_INTEGRATION",
            "MODULE_SUMMARY_OF_FROZEN_STAGE1_1_DIFFERENTIAL_RESULTS.csv")
)

clinical_merged <- merge(
  frozen_clinical,
  module_membership[, .(feature_id, module_id)],
  by = "feature_id", all.x = TRUE, sort = FALSE
)
clinical_summary <- clinical_merged[
  , .(
    n_features = .N,
    n_nominal_P05 = sum(P.Value < 0.05, na.rm = TRUE),
    n_FDR05 = sum(adj.P.Val < 0.05, na.rm = TRUE),
    min_nominal_P = min(P.Value, na.rm = TRUE),
    min_FDR = min(adj.P.Val, na.rm = TRUE),
    median_effect = median(logFC, na.rm = TRUE)
  ),
  by = .(module_id, marker)
]
write_dt(
  clinical_summary,
  file.path(OUT_DIR, "05_FROZEN_EVIDENCE_INTEGRATION",
            "MODULE_SUMMARY_OF_FROZEN_STAGE1_1_CLINICAL_RESULTS.csv")
)

if (!is.null(frozen_interactions)) {
  interaction_merged <- merge(
    frozen_interactions,
    module_membership[, .(feature_id, module_id)],
    by = "feature_id", all.x = TRUE, sort = FALSE
  )
  fdr_col <- if ("FDR_within_marker" %in% names(interaction_merged)) {
    "FDR_within_marker"
  } else if ("adj.P.Val" %in% names(interaction_merged)) {
    "adj.P.Val"
  } else {
    NA_character_
  }
  if (!is.na(fdr_col)) {
    interaction_summary <- interaction_merged[
      , .(
        n_features = .N,
        n_interaction_FDR05 = sum(get(fdr_col) < 0.05, na.rm = TRUE),
        min_interaction_FDR = min(get(fdr_col), na.rm = TRUE)
      ),
      by = .(module_id, marker)
    ]
    write_dt(
      interaction_summary,
      file.path(OUT_DIR, "05_FROZEN_EVIDENCE_INTEGRATION",
                "MODULE_SUMMARY_OF_FROZEN_STAGE1_2_INTERACTIONS.csv")
    )
  }
}

# ----------------------- 8. NAD-RELATED MASS SCREEN -----------------------------

# Neutral formula-based exact masses. This is a deliberately limited,
# hypothesis-generating reference list, not a full metabolome library.
# NAD+/NADH/NADP+/NADPH are listed as direct coenzymes but excluded from the
# generic neutral-adduct screen because phosphate/charge states are ambiguous.

nad_reference <- data.table(
  compound = c(
    "Nicotinamide",
    "Nicotinic acid",
    "Trigonelline",
    "Nicotinamide riboside",
    "Nicotinamide mononucleotide",
    "Tryptophan",
    "N-formylkynurenine",
    "Kynurenine",
    "3-Hydroxykynurenine",
    "Kynurenic acid",
    "Xanthurenic acid",
    "Quinolinic acid",
    "3-Hydroxyanthranilic acid",
    "Anthranilic acid",
    "NAD+",
    "NADH",
    "NADP+",
    "NADPH"
  ),
  formula = c(
    "C6H6N2O",
    "C6H5NO2",
    "C7H7NO2",
    "C11H15N2O5",
    "C11H15N2O8P",
    "C11H12N2O2",
    "C10H10N2O4",
    "C10H12N2O3",
    "C10H12N2O4",
    "C10H7NO3",
    "C10H7NO4",
    "C7H5NO4",
    "C7H7NO3",
    "C7H7NO2",
    "C21H27N7O14P2",
    "C21H29N7O14P2",
    "C21H28N7O17P3",
    "C21H30N7O17P3"
  ),
  pathway_role = c(
    "Nicotinamide salvage",
    "Preiss-Handler",
    "Nicotinate metabolism",
    "Nicotinamide salvage precursor",
    "NAD biosynthesis intermediate",
    "De novo NAD precursor",
    "Tryptophan-kynurenine pathway",
    "Tryptophan-kynurenine pathway",
    "Tryptophan-kynurenine pathway",
    "Tryptophan-kynurenine pathway",
    "Tryptophan-kynurenine pathway",
    "De novo NAD synthesis branch",
    "Tryptophan-kynurenine pathway",
    "Tryptophan-kynurenine pathway",
    "Direct NAD coenzyme",
    "Direct NAD coenzyme",
    "Direct NADP coenzyme",
    "Direct NADP coenzyme"
  ),
  screen_eligible = c(rep(TRUE, 14), rep(FALSE, 4)),
  screening_note = c(
    rep("Neutral formula mass screen only; no structural identification.", 14),
    rep("Not screened with generic neutral adduct assumptions; direct coenzyme charge/phosphate states require dedicated reference spectra.", 4)
  )
)

atomic_mass <- c(
  C = 12.00000000000,
  H = 1.00782503223,
  N = 14.00307400443,
  O = 15.99491461957,
  P = 30.97376199842,
  S = 31.97207117440
)

formula_mass <- function(formula) {
  tokens <- regmatches(
    formula,
    gregexpr("([A-Z][a-z]?)([0-9]*)", formula, perl = TRUE)
  )[[1]]
  if (length(tokens) == 0L || paste0(tokens, collapse = "") != formula) {
    return(NA_real_)
  }
  total <- 0
  for (tok in tokens) {
    element <- sub("^([A-Z][a-z]?).*$", "\\1", tok)
    count_txt <- sub("^[A-Z][a-z]?", "", tok)
    count <- ifelse(nchar(count_txt) == 0L, 1, as.numeric(count_txt))
    if (!element %in% names(atomic_mass)) return(NA_real_)
    total <- total + atomic_mass[element] * count
  }
  total
}

nad_reference[, neutral_exact_mass := vapply(formula, formula_mass, numeric(1))]
write_dt(
  nad_reference,
  file.path(OUT_DIR, "04_NAD_MASS_COMPATIBILITY",
            "NAD_RELATED_REFERENCE_LIBRARY.csv")
)

adduct_table <- data.table(
  adduct = c("[M+H]+", "[M+Na]+", "[M+NH4]+", "[M+K]+"),
  mass_delta = c(1.007276466621, 22.989218, 18.033823, 38.963158),
  charge = 1L
)

screen_library <- nad_reference[screen_eligible == TRUE]
screen_tmp <- data.table::copy(screen_library)
adduct_tmp <- data.table::copy(adduct_table)
screen_tmp[, join_key_stage131 := 1L]
adduct_tmp[, join_key_stage131 := 1L]
mass_candidates <- merge(
  screen_tmp, adduct_tmp,
  by = "join_key_stage131",
  allow.cartesian = TRUE,
  sort = FALSE
)
mass_candidates[, join_key_stage131 := NULL]
mass_candidates[, theoretical_mz := neutral_exact_mass + mass_delta]

if (!"reported_mass" %in% names(annotation)) {
  stop("source_annotation lacks reported_mass; cannot run m/z compatibility screen.")
}
if (!"retention_time" %in% names(annotation)) {
  annotation[, retention_time := NA_real_]
}
mass_features <- data.table(
  feature_id = annotation$feature,
  observed_mz = suppressWarnings(as.numeric(annotation$reported_mass)),
  retention_time = suppressWarnings(as.numeric(annotation$retention_time))
)
mass_features <- mass_features[is.finite(observed_mz)]

mass_match_list <- vector("list", nrow(mass_candidates))
for (i in seq_len(nrow(mass_candidates))) {
  ref <- mass_candidates[i]
  ppm <- (mass_features$observed_mz - ref$theoretical_mz) /
    ref$theoretical_mz * 1e6
  keep <- which(is.finite(ppm) & abs(ppm) <= 10)
  if (length(keep)) {
    mass_match_list[[i]] <- data.table(
      feature_id = mass_features$feature_id[keep],
      observed_mz = mass_features$observed_mz[keep],
      retention_time = mass_features$retention_time[keep],
      compound_candidate = ref$compound,
      formula = ref$formula,
      pathway_role = ref$pathway_role,
      adduct_assumption = ref$adduct,
      theoretical_mz = ref$theoretical_mz,
      ppm_error = ppm[keep],
      within_5ppm = abs(ppm[keep]) <= 5,
      evidence_class = "Mass-only compatibility; not a chemical identification"
    )
  }
}
mass_matches <- rbindlist(mass_match_list, fill = TRUE)

if (is.null(mass_matches) || nrow(mass_matches) == 0L) {
  mass_matches <- data.table(
    feature_id = character(),
    observed_mz = numeric(),
    retention_time = numeric(),
    compound_candidate = character(),
    formula = character(),
    pathway_role = character(),
    adduct_assumption = character(),
    theoretical_mz = numeric(),
    ppm_error = numeric(),
    within_5ppm = logical(),
    evidence_class = character()
  )
}

if (nrow(mass_matches) > 0L) {
  mass_matches <- merge(
    mass_matches,
    module_membership[, .(feature_id, module_id, network_degree)],
    by = "feature_id", all.x = TRUE, sort = FALSE
  )
  mass_matches <- merge(
    mass_matches,
    frozen_contrasts[, .(
      feature_id, contrast, logFC, P.Value, FDR_global_3_contrasts
    )],
    by = "feature_id", all.x = TRUE, sort = FALSE
  )
}

write_dt(
  mass_matches,
  file.path(OUT_DIR, "04_NAD_MASS_COMPATIBILITY",
            "DATA614_NAD_RELATED_MASS_MATCHES_WITHIN_10PPM.csv")
)
write_dt(
  mass_matches[within_5ppm == TRUE],
  file.path(OUT_DIR, "04_NAD_MASS_COMPATIBILITY",
            "DATA614_NAD_RELATED_MASS_MATCHES_WITHIN_5PPM.csv")
)

mass_summary <- data.table(
  n_reference_compounds_screened = nrow(screen_library),
  n_direct_coenzymes_not_screened = sum(!nad_reference$screen_eligible),
  n_DATA614_features_with_mz = nrow(mass_features),
  n_mass_matches_10ppm = nrow(mass_matches),
  n_unique_features_matched_10ppm = uniqueN(mass_matches$feature_id),
  n_matches_5ppm = if (nrow(mass_matches)) sum(mass_matches$within_5ppm) else 0L,
  mass_tolerance_ppm = 10,
  ion_mode_basis = "Dataset reported positive-mode features; individual source annotation does not assign ion mode per feature.",
  interpretation = "Exploratory m/z compatibility only; no compound identification or pathway enrichment."
)
write_dt(
  mass_summary,
  file.path(OUT_DIR, "04_NAD_MASS_COMPATIBILITY",
            "DATA614_NAD_MASS_SCREEN_SUMMARY.csv")
)

# ------------------------- 9. NAD CANDIDATE EVIDENCE ----------------------------

if (nrow(mass_matches) > 0L) {
  nad_evidence <- mass_matches[
    ,
    .(
      feature_id, observed_mz, retention_time, compound_candidate,
      formula, pathway_role, adduct_assumption, theoretical_mz,
      ppm_error, within_5ppm, module_id, network_degree,
      contrast, logFC, P.Value, FDR_global_3_contrasts,
      evidence_class
    )
  ]
} else {
  nad_evidence <- mass_matches
}
write_dt(
  nad_evidence,
  file.path(OUT_DIR, "05_FROZEN_EVIDENCE_INTEGRATION",
            "DATA614_NAD_CANDIDATE_EVIDENCE_WITH_FROZEN_RESULTS.csv")
)

# ------------------------------ 10. FIGURES ------------------------------------

# Figure 1: feature correlation heatmap for the 80 most connected / variable
# features. This is a feature-level network view, not a metabolite pathway map.
top_features <- degree_tab[order(-network_degree)]
top_ids <- head(top_features$feature_id, 80L)
if (length(top_ids) < 20L) {
  top_ids <- head(
    feature_profile[order(-sd_log2_intensity)]$feature_id,
    min(80L, nrow(feature_profile))
  )
}
top_ids <- intersect(top_ids, colnames(cor_mat))
heat_mat <- cor_mat[top_ids, top_ids, drop = FALSE]

# Build the heatmap table explicitly. This avoids version-dependent column
# names returned by as.data.table(as.table(...)).
if (is.null(rownames(heat_mat)) || is.null(colnames(heat_mat))) {
  stop("Correlation heatmap matrix has no feature names.")
}
if (nrow(heat_mat) == 0L || ncol(heat_mat) == 0L) {
  stop("Correlation heatmap matrix is empty; no features are available.")
}
heat_dt <- data.table::data.table(
  feature_1 = rep(rownames(heat_mat), times = ncol(heat_mat)),
  feature_2 = rep(colnames(heat_mat), each = nrow(heat_mat)),
  rho = as.numeric(as.vector(heat_mat))
)
heat_dt[, feature_1 := factor(feature_1, levels = top_ids)]
heat_dt[, feature_2 := factor(feature_2, levels = top_ids)]

p_heat <- ggplot(heat_dt, aes(x = feature_1, y = feature_2, fill = rho)) +
  geom_tile() +
  scale_fill_gradient2(
    low = "#356B9A", mid = "white", high = "#B45B4B",
    midpoint = 0, limits = c(-1, 1), name = "Residual\ncorrelation"
  ) +
  labs(
    title = "DATA614 covariate-adjusted feature correlation architecture",
    subtitle = "Top network-connected features; residualized for diagnosis, age and sex",
    x = NULL, y = NULL
  ) +
  theme_minimal(base_size = 9) +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 5),
    axis.text.y = element_text(size = 5),
    panel.grid = element_blank(),
    plot.title = element_text(face = "bold")
  )
save_plot_all(p_heat, "Figure_Stage1_3_1A_Feature_Correlation_Architecture",
              width = 11, height = 10)

# Figure 2: module eigenscores by diagnosis.
module_plot_data <- merge(
  module_scores_long,
  meta[, .(sample_id, diagnosis_std)],
  by = "sample_id", all.x = TRUE, sort = FALSE
)
p_module <- ggplot(
  module_plot_data,
  aes(x = diagnosis_std, y = module_eigengene, fill = diagnosis_std)
) +
  geom_violin(trim = FALSE, alpha = 0.22, color = NA) +
  geom_boxplot(width = 0.22, outlier.shape = NA, alpha = 0.65) +
  geom_jitter(width = 0.08, size = 0.7, alpha = 0.45) +
  facet_wrap(~ module_id, scales = "free_y", ncol = 4) +
  scale_fill_manual(values = c(
    Control = "#397C9B", MCI = "#D69A3A", AD = "#A95B68"
  )) +
  labs(
    title = "DATA614 feature-module eigenscores across diagnostic groups",
    subtitle = "Module scores derived from covariate-adjusted feature correlation clusters",
    x = NULL, y = "Module eigenscore"
  ) +
  theme_classic(base_size = 10) +
  theme(
    legend.position = "none",
    strip.background = element_rect(fill = "#EAF0F3", color = NA),
    strip.text = element_text(face = "bold"),
    plot.title = element_text(face = "bold")
  )
save_plot_all(p_module, "Figure_Stage1_3_1B_Module_Eigenscores",
              width = 11, height = max(6, 2.1 * ceiling(length(unique(module_id)) / 4)))

# Figure 3: m/z compatibility screen.
if (nrow(mass_matches) > 0L) {
  p_mass <- ggplot(
    mass_matches,
    aes(x = ppm_error, y = reorder(
      paste(compound_candidate, adduct_assumption, sep = " | "),
      ppm_error
    ), color = within_5ppm)
  ) +
    geom_vline(xintercept = 0, linetype = 2, color = "grey45") +
    geom_point(size = 2, alpha = 0.8) +
    scale_color_manual(
      values = c(`FALSE` = "#D58A32", `TRUE` = "#287B73"),
      labels = c(`FALSE` = "5-10 ppm", `TRUE` = "<=5 ppm"),
      name = "Mass error"
    ) +
    labs(
      title = "Exploratory NAD-related m/z compatibility screen",
      subtitle = "Positive-ion adduct assumptions; matches are not compound identifications",
      x = "Mass error (ppm)", y = NULL
    ) +
    theme_classic(base_size = 10) +
    theme(plot.title = element_text(face = "bold"))
} else {
  p_mass <- ggplot() +
    annotate(
      "text", x = 0, y = 0,
      label = "No candidate features matched the screened NAD-related reference list within 10 ppm",
      size = 4
    ) +
    xlim(-1, 1) + ylim(-1, 1) +
    labs(
      title = "Exploratory NAD-related m/z compatibility screen",
      subtitle = "No matches at the prespecified 10 ppm tolerance"
    ) +
    theme_void() +
    theme(plot.title = element_text(face = "bold"))
}
save_plot_all(p_mass, "Figure_Stage1_3_1C_NAD_Mass_Compatibility",
              width = 10, height = 6)

# Figure 4: frozen Stage 1.1 module-level effect landscape.
p_evidence <- ggplot(
  module_contrast_summary,
  aes(x = contrast, y = module_id, fill = median_logFC)
) +
  geom_tile(color = "white", linewidth = 0.5) +
  scale_fill_gradient2(
    low = "#356B9A", mid = "white", high = "#B45B4B",
    midpoint = 0, name = "Median\nlog2 effect"
  ) +
  labs(
    title = "Frozen Stage 1.1 differential evidence summarized by feature module",
    subtitle = "Feature-level models are reused; no differential models are refitted",
    x = NULL, y = NULL
  ) +
  theme_minimal(base_size = 10) +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(angle = 25, hjust = 1),
    plot.title = element_text(face = "bold")
  )
save_plot_all(p_evidence, "Figure_Stage1_3_1D_Frozen_Evidence_By_Module",
              width = 9, height = 6)

# ---------------------------- 11. FINAL REPORT ---------------------------------

n_modules <- uniqueN(module_membership$module_id)
n_features_unresolved <- if ("chemical_identity" %in% names(annotation)) {
  sum(tolower(as.character(annotation$chemical_identity)) == "unresolved",
      na.rm = TRUE)
} else {
  NA_integer_
}

report_lines <- c(
  "RESULTS 2 | STAGE 1.3.1",
  "DATA614 GLOBAL FEATURE ARCHITECTURE AND NAD-RELATED MASS COMPATIBILITY",
  paste0("Completed: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  "",
  "DATA",
  paste0("Samples: ", nrow(X)),
  paste0("Features: ", ncol(X)),
  paste0("Control: ", sum(meta$diagnosis_std == "Control")),
  paste0("MCI: ", sum(meta$diagnosis_std == "MCI")),
  paste0("AD: ", sum(meta$diagnosis_std == "AD")),
  paste0("Features chemically unresolved in annotation: ", n_features_unresolved),
  "",
  "REUSE / NON-DUPLICATION",
  "Stage 1.1 feature-level differential results were imported and summarized.",
  "Stage 1.1 clinical-marker results were imported and summarized.",
  "Stage 1.2 interaction results were imported when available.",
  "No 607-feature differential or clinical-marker model was refitted.",
  "No Stage 1.2.1 bootstrap, HC3 or leave-one-out analysis was repeated.",
  "No samples or features were removed by this script.",
  "",
  "FEATURE NETWORK",
  paste0("Network features: ", length(network_features)),
  paste0("Correlation modules: ", n_modules),
  paste0("Selected edges (|rho| >= ", EDGE_RHO_MIN,
         ", BH FDR < 0.05): ", nrow(edge_selected)),
  "Correlations were calculated from residuals after adjustment for diagnosis, age and sex.",
  "Network edges indicate feature co-variation, not biochemical flux.",
  "",
  "NAD-RELATED MASS COMPATIBILITY",
  paste0("Screened reference compounds: ", nrow(screen_library)),
  paste0("Mass-compatible feature matches within 10 ppm: ", nrow(mass_matches)),
  paste0("Unique DATA614 features matched: ", uniqueN(mass_matches$feature_id)),
  "The screen uses formula-derived theoretical m/z under positive-ion adduct assumptions.",
  "Mass-only compatibility does not establish chemical identity.",
  "Direct NAD+/NADH/NADP+/NADPH pools were not inferred or screened using generic neutral adduct assumptions.",
  "No compound-level pathway enrichment was performed.",
  "",
  "INTERPRETATION BOUNDARIES",
  "DATA614 source annotations do not identify the 607 m/z-retention-time features.",
  "No KEGG/Reactome metabolite enrichment is justified for unresolved features.",
  "Candidate mass matches require orthogonal confirmation (MS/MS, retention-time standards or an independently identified dataset).",
  "This stage is the DATA614 feature-level anchor only; independent cohorts remain separately analyzed.",
  "",
  "NEXT DATASETS IN THE FIXED SEQUENCE",
  "1. MSV000096802 positive and negative ion modes, analyzed separately.",
  "2. PR002628 human brain metabolomics, analyzed independently.",
  "3. MTBLS72 targeted plasma lipidomics, as supporting evidence.",
  "4. Allen Aging Brain and Brain Cell Metabolome as orthogonal molecular/cellular context.",
  "5. Cross-dataset chemical identity and evidence integration without raw-matrix pooling."
)

writeLines(
  report_lines,
  con = file.path(OUT_DIR, "07_REPORT", "STAGE1_3_1_FINAL_REPORT.txt"),
  useBytes = TRUE
)

writeLines(
  capture.output(sessionInfo()),
  con = file.path(OUT_DIR, "07_REPORT", "SESSION_INFO.txt"),
  useBytes = TRUE
)

# Output inventory.
all_files <- list.files(OUT_DIR, recursive = TRUE, full.names = TRUE)
manifest <- data.table(
  file = substring(all_files, nchar(OUT_DIR) + 2L),
  size_bytes = file.info(all_files)$size
)
write_dt(
  manifest,
  file.path(OUT_DIR, "07_REPORT", "STAGE1_3_1_OUTPUT_MANIFEST.csv")
)

log_msg("STAGE 1.3.1 COMPLETED")
log_msg("Modules: ", n_modules)
log_msg("Network edges: ", nrow(edge_selected))
log_msg("NAD mass matches <=10 ppm: ", nrow(mass_matches))
log_msg("Output directory: ", OUT_DIR)

cat("\nSTAGE 1.3.1 COMPLETED\n")
cat("Output directory: ", OUT_DIR, "\n", sep = "")
cat("Samples: ", nrow(X), "; features: ", ncol(X), "\n", sep = "")
cat("Feature modules: ", n_modules, "\n", sep = "")
cat("Selected network edges: ", nrow(edge_selected), "\n", sep = "")
cat("NAD-related mass matches <=10 ppm: ", nrow(mass_matches), "\n", sep = "")
