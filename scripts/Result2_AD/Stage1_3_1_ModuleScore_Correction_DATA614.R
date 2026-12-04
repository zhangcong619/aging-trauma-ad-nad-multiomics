# RESULTS 2 | STAGE 1.3.1 TARGETED CORRECTION
# Recalculate feature-cluster scores from the original DATA614 abundance matrix.
# This script does NOT rerun Stage 1.1/1.2 feature-level models, correlations,
# network construction, clustering, bootstrap analyses, or NAD mass screening.
# ASCII-only source for reliable Windows/RStudio execution.

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

# ------------------------------- 1. PATHS -------------------------------------
DATA_ROOT <- "@AD8_ROOT@/Data_Organized_By_Dataset_20261110_v2"
RESULT_ROOT <- "@AD8_ROOT@/Result2_AD_Global_Metabolic_Remodeling"

DATA_DIR <- file.path(DATA_ROOT, "AD_processed_DATA614")
STAGE131_DIR <- file.path(
  RESULT_ROOT, "Stage1_3_1_DATA614_Global_Feature_Network"
)
OUT_DIR <- file.path(
  RESULT_ROOT, "Stage1_3_1_ModuleScore_Correction"
)

DIRS <- c(
  "00_INPUT_AUDIT",
  "01_CORRECTED_SCORE_TABLES",
  "02_DIAGNOSIS_ASSOCIATIONS",
  "03_FIGURES",
  "04_REPORT"
)
for (d in DIRS) {
  dir.create(file.path(OUT_DIR, d), recursive = TRUE, showWarnings = FALSE)
}

LOG_FILE <- file.path(OUT_DIR, "04_REPORT", "RUN_LOG.txt")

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
  data.table::fwrite(as.data.table(x), path, na = "")
}

save_plot_all <- function(plot, stem, width = 10, height = 6) {
  fig_dir <- file.path(OUT_DIR, "03_FIGURES")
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

log_msg("STAGE 1.3.1 MODULE-SCORE CORRECTION STARTED")
log_msg("This script only recalculates projected module scores and their diagnosis associations.")

# ------------------------- 2. INPUT FILE VALIDATION ----------------------------
matrix_file <- file.path(
  DATA_DIR, "AD_processed_DATA614__primary_matrix.rds"
)
sample_file <- file.path(
  DATA_DIR, "AD_processed_DATA614__sample_map.csv"
)
membership_file <- file.path(
  STAGE131_DIR, "03_FEATURE_MODULES",
  "DATA614_FEATURE_MODULE_MEMBERSHIP.csv"
)
loading_file <- file.path(
  STAGE131_DIR, "03_FEATURE_MODULES",
  "DATA614_MODULE_PC1_LOADINGS.csv"
)
old_score_file <- file.path(
  STAGE131_DIR, "03_FEATURE_MODULES",
  "DATA614_MODULE_EIGENSCORES_WIDE.csv"
)

required_files <- c(
  matrix_file, sample_file, membership_file, loading_file
)
missing_files <- required_files[!file.exists(required_files)]
if (length(missing_files)) {
  stop(
    "Required input file(s) missing:\n",
    paste(missing_files, collapse = "\n")
  )
}

X <- as.matrix(readRDS(matrix_file))
storage.mode(X) <- "numeric"

if (is.null(rownames(X)) || is.null(colnames(X))) {
  stop("Primary matrix must contain sample row names and feature column names.")
}
rownames(X) <- as.character(rownames(X))
colnames(X) <- as.character(colnames(X))

meta <- data.table::fread(sample_file, data.table = TRUE, check.names = FALSE)
if (!"sample_id" %in% names(meta)) {
  stop("sample_map has no sample_id column.")
}
meta[, sample_id := as.character(sample_id)]

if (anyDuplicated(meta$sample_id)) {
  stop("Duplicate sample IDs detected in sample_map.")
}
if (anyDuplicated(rownames(X))) {
  stop("Duplicate sample IDs detected in primary matrix.")
}
if (!setequal(rownames(X), meta$sample_id)) {
  stop("Primary matrix sample IDs and sample_map sample IDs do not match exactly.")
}
meta <- meta[match(rownames(X), sample_id)]
if (!identical(meta$sample_id, rownames(X))) {
  stop("Sample alignment failed after matching.")
}

if (nrow(X) != 212L || ncol(X) != 607L) {
  stop(
    "Unexpected DATA614 dimensions. Expected 212 x 607; observed ",
    nrow(X), " x ", ncol(X), "."
  )
}
if (anyNA(X) || any(!is.finite(X))) {
  stop("Primary matrix contains missing or non-finite values.")
}

# ---------------------- 3. DIAGNOSIS AND COVARIATE AUDIT -----------------------
diag_col <- if ("Diagnostic" %in% names(meta)) {
  "Diagnostic"
} else if ("group" %in% names(meta)) {
  "group"
} else {
  stop("No Diagnostic or group column found in sample_map.")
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
  stop("Unmapped diagnosis labels detected. See audit output.")
}

meta[, diagnosis_std := factor(
  diagnosis_std, levels = c("Control", "MCI", "AD")
)]

if (!"Age" %in% names(meta) || !"Sex" %in% names(meta)) {
  stop("Age and Sex columns are both required for adjusted module-score models.")
}
meta[, Age := suppressWarnings(as.numeric(Age))]
meta[, Sex := factor(trimws(as.character(Sex)))]

if (anyNA(meta$Age) || anyNA(meta$Sex) || anyNA(meta$diagnosis_std)) {
  stop("Missing Age, Sex, or diagnosis values detected; no samples were dropped.")
}
if (nlevels(droplevels(meta$Sex)) < 1L) {
  stop("Sex has no usable levels.")
}

group_counts <- meta[, .N, by = diagnosis_std][order(diagnosis_std)]
expected <- data.table(
  diagnosis_std = factor(
    c("Control", "MCI", "AD"),
    levels = c("Control", "MCI", "AD")
  ),
  expected_n = c(20L, 89L, 103L)
)
group_check <- merge(
  expected, group_counts,
  by = "diagnosis_std", all = TRUE, sort = FALSE
)
setnames(group_check, "N", "observed_n")
group_check[, matches_expected := expected_n == observed_n]
if (anyNA(group_check$matches_expected) || !all(group_check$matches_expected)) {
  stop("Diagnosis counts do not match the frozen DATA614 design (20/89/103).")
}

write_dt(
  data.table(raw_diagnosis = diag_raw)[, .N, by = raw_diagnosis][order(-N)],
  file.path(OUT_DIR, "00_INPUT_AUDIT", "DIAGNOSIS_LABEL_COUNTS_RAW.csv")
)
write_dt(
  group_check,
  file.path(OUT_DIR, "00_INPUT_AUDIT", "DIAGNOSIS_GROUP_COUNT_VALIDATION.csv")
)

# A previous failed run may have left this file in the Stage 1.3.1 folder.
# It is recorded as stale if current label mapping and counts are valid.
stale_unmapped_file <- file.path(
  STAGE131_DIR, "00_INPUT_AUDIT", "UNMAPPED_DIAGNOSIS_LABELS.csv"
)
stale_audit <- data.table(
  file = stale_unmapped_file,
  exists_in_previous_stage_output = file.exists(stale_unmapped_file),
  current_mapping_valid = TRUE,
  current_group_counts_valid = TRUE,
  interpretation = if (file.exists(stale_unmapped_file)) {
    "Stale artifact from the earlier failed diagnosis-normalization run; not used."
  } else {
    "No stale unmapped-diagnosis artifact detected."
  }
)
write_dt(
  stale_audit,
  file.path(OUT_DIR, "00_INPUT_AUDIT", "STALE_DIAGNOSIS_FILE_AUDIT.csv")
)

log_msg(
  "Input validation passed: ", nrow(X), " samples x ", ncol(X),
  " features; Control=20, MCI=89, AD=103."
)

# -------------------------- 4. FROZEN MODULE INPUTS ----------------------------
membership <- data.table::fread(
  membership_file, data.table = TRUE, check.names = FALSE
)
loadings <- data.table::fread(
  loading_file, data.table = TRUE, check.names = FALSE
)

membership[, feature_id := as.character(feature_id)]
membership[, module_id := as.character(module_id)]
loadings[, feature_id := as.character(feature_id)]
loadings[, module_id := as.character(module_id)]
loadings[, PC1_loading := as.numeric(PC1_loading)]

if (!all(c("feature_id", "module_id") %in% names(membership))) {
  stop("Module membership file lacks required columns.")
}
if (!all(c("feature_id", "module_id", "PC1_loading") %in% names(loadings))) {
  stop("PC1 loading file lacks required columns.")
}
if (anyDuplicated(membership$feature_id) || anyDuplicated(loadings$feature_id)) {
  stop("Duplicate feature IDs detected in frozen module files.")
}
if (!setequal(membership$feature_id, colnames(X)) ||
    !setequal(loadings$feature_id, colnames(X))) {
  stop("Frozen module feature IDs do not match the 607 primary matrix features.")
}
if (!setequal(membership$feature_id, loadings$feature_id)) {
  stop("Membership and PC1 loading feature sets do not match.")
}
if (anyNA(loadings$PC1_loading) || any(!is.finite(loadings$PC1_loading))) {
  stop("Non-finite PC1 loading values detected.")
}

module_ids <- sort(unique(membership$module_id))
if (length(module_ids) < 1L) stop("No modules found in frozen membership table.")

module_size <- membership[, .N, by = module_id][order(module_id)]
write_dt(
  module_size,
  file.path(OUT_DIR, "00_INPUT_AUDIT", "FROZEN_MODULE_SIZE_AUDIT.csv")
)

# ------------------ 5. RECOMPUTE SCORES FROM ORIGINAL DATA ---------------------
# Important:
# The previous eigenscores were computed from feature residuals after removing
# diagnosis, age and sex. Those residual scores cannot be used to test diagnosis
# effects because diagnosis-associated mean differences were removed upstream.
#
# Here, frozen PC1 loadings are applied to the ORIGINAL DATA614 feature matrix.
# Features are standardized across all 212 samples, then projected using the
# frozen loadings. Age and sex are subsequently adjusted in the association model.
# The source matrix is used as stored; no additional log transform is applied.

feature_sd <- apply(X, 2, sd)
if (any(!is.finite(feature_sd)) || any(feature_sd <= 0)) {
  bad_features <- colnames(X)[!is.finite(feature_sd) | feature_sd <= 0]
  write_dt(
    data.table(feature_id = bad_features),
    file.path(OUT_DIR, "00_INPUT_AUDIT", "NONVARIABLE_FEATURES.csv")
  )
  stop("Constant or non-finite features detected; no features were silently removed.")
}

Z <- scale(X, center = TRUE, scale = TRUE)
Z <- as.matrix(Z)
if (any(!is.finite(Z))) stop("Feature standardization produced non-finite values.")

score_dt <- data.table(
  sample_id = rownames(X),
  diagnosis_std = as.character(meta$diagnosis_std),
  Age = meta$Age,
  Sex = as.character(meta$Sex)
)

score_audit_rows <- list()

for (mid in module_ids) {
  L <- loadings[module_id == mid]
  L <- L[match(membership[module_id == mid, feature_id], feature_id)]
  if (anyNA(L$PC1_loading)) {
    stop("Could not align loadings for module ", mid, ".")
  }

  feature_ids <- membership[module_id == mid, feature_id]
  idx <- match(feature_ids, colnames(Z))
  if (anyNA(idx)) stop("Missing matrix feature for module ", mid, ".")

  weight <- L$PC1_loading
  if (abs(sum(weight^2) - 1) > 1e-5) {
    stop("PC1 loadings for ", mid, " are not unit-normalized.")
  }

  projected <- as.numeric(Z[, idx, drop = FALSE] %*% weight)
  projected_sd <- sd(projected)
  if (!is.finite(projected_sd) || projected_sd <= 0) {
    stop("Projected score has zero or invalid variance for module ", mid, ".")
  }

  # Standardize the projected score to SD units across the complete cohort.
  score_sd <- as.numeric(scale(projected))
  score_name <- paste0(mid, "_projected_score_SD")
  score_dt[, (score_name) := score_sd]

  score_audit_rows[[mid]] <- data.table(
    module_id = mid,
    n_features = length(feature_ids),
    loading_sum_squares = sum(weight^2),
    projected_score_mean_before_standardization = mean(projected),
    projected_score_sd_before_standardization = projected_sd,
    projected_score_mean_after_standardization = mean(score_sd),
    projected_score_sd_after_standardization = sd(score_sd),
    score_source = "Original DATA614 primary matrix; feature-wise z scores",
    loading_source = "Frozen PC1 loadings from covariate-adjusted residual correlation clusters"
  )
}

score_audit <- rbindlist(score_audit_rows, fill = TRUE)
write_dt(
  score_audit,
  file.path(OUT_DIR, "00_INPUT_AUDIT", "CORRECTED_MODULE_SCORE_AUDIT.csv")
)
write_dt(
  score_dt,
  file.path(OUT_DIR, "01_CORRECTED_SCORE_TABLES", "DATA614_CORRECTED_PROJECTED_MODULE_SCORES_WIDE.csv")
)

score_long <- rbindlist(lapply(module_ids, function(mid) {
  score_name <- paste0(mid, "_projected_score_SD")
  data.table(
    sample_id = score_dt$sample_id,
    diagnosis_std = score_dt$diagnosis_std,
    module_id = mid,
    projected_score_SD = score_dt[[score_name]]
  )
}), fill = TRUE)
score_long[, diagnosis_std := factor(
  diagnosis_std, levels = c("Control", "MCI", "AD")
)]
write_dt(
  score_long,
  file.path(OUT_DIR, "01_CORRECTED_SCORE_TABLES", "DATA614_CORRECTED_PROJECTED_MODULE_SCORES_LONG.csv")
)

# ---------------- 6. AUDIT THE PREVIOUS RESIDUAL-BASED SCORES ------------------
if (file.exists(old_score_file)) {
  old_scores <- data.table::fread(
    old_score_file, data.table = TRUE, check.names = FALSE
  )
  old_scores[, sample_id := as.character(sample_id)]
  if (!anyDuplicated(old_scores$sample_id) &&
      setequal(old_scores$sample_id, score_dt$sample_id)) {
    old_scores <- old_scores[match(score_dt$sample_id, sample_id)]
    old_long <- rbindlist(lapply(module_ids, function(mid) {
      if (!mid %in% names(old_scores)) return(NULL)
      data.table(
        sample_id = old_scores$sample_id,
        diagnosis_std = as.character(meta$diagnosis_std),
        module_id = mid,
        old_residual_score = as.numeric(old_scores[[mid]])
      )
    }), fill = TRUE)

    old_audit <- old_long[
      ,
      .(
        n = .N,
        mean_old_residual_score = mean(old_residual_score, na.rm = TRUE),
        sd_old_residual_score = sd(old_residual_score, na.rm = TRUE)
      ),
      by = .(module_id, diagnosis_std)
    ]
    write_dt(
      old_audit,
      file.path(OUT_DIR, "00_INPUT_AUDIT", "OLD_RESIDUAL_SCORE_BY_DIAGNOSIS_AUDIT.csv")
    )
  }
}

# ------------------------ 7. HC3 ROBUST ASSOCIATIONS ---------------------------
# HC3 covariance is computed directly from the lm design matrix to avoid
# an additional package dependency.

hc3_vcov <- function(fit) {
  Xd <- model.matrix(fit)
  e <- as.numeric(residuals(fit))
  h <- as.numeric(hatvalues(fit))

  if (any(!is.finite(h)) || any(1 - h <= .Machine$double.eps)) {
    stop("Invalid leverage values in HC3 covariance calculation.")
  }

  XtX_inv <- solve(crossprod(Xd))
  adjusted_residual <- e / (1 - h)
  X_adj <- Xd * adjusted_residual
  meat <- crossprod(X_adj)
  V <- XtX_inv %*% meat %*% XtX_inv
  dimnames(V) <- list(colnames(Xd), colnames(Xd))
  V
}

contrast_result <- function(beta, V, contrast_name, weights, df) {
  L <- rep(0, length(beta))
  names(L) <- names(beta)
  for (nm in names(weights)) {
    if (!nm %in% names(L)) {
      stop("Required model coefficient not found: ", nm)
    }
    L[nm] <- weights[[nm]]
  }

  estimate <- sum(L * beta)
  variance <- as.numeric(t(L) %*% V %*% L)
  robust_se <- sqrt(max(variance, 0))
  if (!is.finite(robust_se) || robust_se <= 0) {
    stop("Invalid HC3 standard error for ", contrast_name, ".")
  }

  stat <- estimate / robust_se
  p <- 2 * pt(abs(stat), df = df, lower.tail = FALSE)
  crit <- qt(0.975, df = df)

  data.table(
    contrast = contrast_name,
    estimate_SD = estimate,
    robust_SE_HC3 = robust_se,
    CI95_lower = estimate - crit * robust_se,
    CI95_upper = estimate + crit * robust_se,
    statistic_t = stat,
    df_residual = df,
    P_HC3 = p
  )
}

omnibus_rows <- list()
contrast_rows <- list()
model_objects <- list()

for (mid in module_ids) {
  score_name <- paste0(mid, "_projected_score_SD")
  dat <- data.frame(
    score = score_dt[[score_name]],
    diagnosis_std = factor(
      score_dt$diagnosis_std,
      levels = c("Control", "MCI", "AD")
    ),
    Age = score_dt$Age,
    Sex = factor(score_dt$Sex)
  )

  fit <- lm(score ~ diagnosis_std + Age + Sex, data = dat)
  if (fit$rank != ncol(model.matrix(fit))) {
    stop("Rank-deficient diagnosis model for module ", mid, ".")
  }
  V <- hc3_vcov(fit)
  beta <- coef(fit)

  idx_mci <- match("diagnosis_stdMCI", names(beta))
  idx_ad <- match("diagnosis_stdAD", names(beta))
  if (is.na(idx_mci) || is.na(idx_ad)) {
    stop(
      "Could not locate diagnosis coefficients for module ", mid,
      ". Coefficients: ", paste(names(beta), collapse = ", ")
    )
  }

  idx <- c(idx_mci, idx_ad)
  b_diag <- beta[idx]
  V_diag <- V[idx, idx, drop = FALSE]
  wald <- as.numeric(t(b_diag) %*% solve(V_diag, b_diag))
  p_omnibus <- pchisq(wald, df = 2, lower.tail = FALSE)

  omnibus_rows[[mid]] <- data.table(
    module_id = mid,
    n_total = nrow(dat),
    n_Control = sum(dat$diagnosis_std == "Control"),
    n_MCI = sum(dat$diagnosis_std == "MCI"),
    n_AD = sum(dat$diagnosis_std == "AD"),
    HC3_Wald_chisq_2df = wald,
    HC3_omnibus_P = p_omnibus,
    residual_df = df.residual(fit),
    covariates = "Age + Sex"
  )

  contrast_rows[[paste0(mid, "_MCI")]] <- cbind(
    data.table(module_id = mid),
    contrast_result(
      beta, V, "MCI_vs_Control",
      c(diagnosis_stdMCI = 1), df.residual(fit)
    )
  )
  contrast_rows[[paste0(mid, "_AD")]] <- cbind(
    data.table(module_id = mid),
    contrast_result(
      beta, V, "AD_vs_Control",
      c(diagnosis_stdAD = 1), df.residual(fit)
    )
  )
  contrast_rows[[paste0(mid, "_AD_MCI")]] <- cbind(
    data.table(module_id = mid),
    contrast_result(
      beta, V, "AD_vs_MCI",
      c(diagnosis_stdAD = 1, diagnosis_stdMCI = -1),
      df.residual(fit)
    )
  )
  model_objects[[mid]] <- fit
}

omnibus_dt <- rbindlist(omnibus_rows, fill = TRUE)
omnibus_dt[, FDR_BH_omnibus_modules := p.adjust(HC3_omnibus_P, method = "BH")]
contrast_dt <- rbindlist(contrast_rows, fill = TRUE)
contrast_dt[, FDR_BH_pairwise_all_modules := p.adjust(P_HC3, method = "BH")]

write_dt(
  omnibus_dt,
  file.path(OUT_DIR, "02_DIAGNOSIS_ASSOCIATIONS", "DATA614_CORRECTED_MODULE_HC3_OMNIBUS.csv")
)
write_dt(
  contrast_dt,
  file.path(OUT_DIR, "02_DIAGNOSIS_ASSOCIATIONS", "DATA614_CORRECTED_MODULE_HC3_CONTRASTS.csv")
)

# ----------------------------- 8. FIGURE --------------------------------------
plot_long <- copy(score_long)
plot_long[, diagnosis_std := factor(
  diagnosis_std, levels = c("Control", "MCI", "AD")
)]
plot_long[, module_id := factor(module_id, levels = module_ids)]

p <- ggplot(
  plot_long,
  aes(x = diagnosis_std, y = projected_score_SD, fill = diagnosis_std)
) +
  geom_violin(trim = FALSE, alpha = 0.30, color = NA) +
  geom_boxplot(width = 0.18, outlier.shape = NA, alpha = 0.65) +
  geom_jitter(
    width = 0.09, height = 0,
    size = 1.45, alpha = 0.48, color = "grey25"
  ) +
  facet_wrap(~ module_id, scales = "fixed", nrow = 1) +
  scale_fill_manual(
    values = c(
      "Control" = "#4C91B5",
      "MCI" = "#D6A34A",
      "AD" = "#B56B7A"
    )
  ) +
  labs(
    title = "DATA614 projected feature-cluster scores across diagnostic groups",
    subtitle = paste(
      "Frozen loadings applied to the original feature matrix;",
      "HC3 models adjusted for age and sex"
    ),
    x = NULL,
    y = "Projected module score (SD units)"
  ) +
  theme_classic(base_size = 12) +
  theme(
    legend.position = "none",
    strip.background = element_rect(fill = "#EAF0F3", color = NA),
    strip.text = element_text(face = "bold", color = "#18364A"),
    plot.title = element_text(face = "bold", color = "#18364A"),
    axis.text = element_text(color = "grey20")
  )

save_plot_all(
  p,
  "Figure_Stage1_3_1E_Corrected_Module_Scores",
  width = 10, height = 5.4
)

# ------------------------------- 9. REPORT ------------------------------------
sil_file <- file.path(
  STAGE131_DIR, "03_FEATURE_MODULES",
  "FEATURE_MODULE_SILHOUETTE_SELECTION.csv"
)
silhouette_note <- "Not available"
if (file.exists(sil_file)) {
  sil <- fread(sil_file)
  if (all(c("k", "mean_silhouette") %in% names(sil))) {
    best <- sil[which.max(mean_silhouette)]
    silhouette_note <- paste0(
      "Best k=", best$k,
      "; mean silhouette=", format(best$mean_silhouette, digits = 4)
    )
  }
}

report_lines <- c(
  "RESULTS 2 | STAGE 1.3.1 TARGETED MODULE-SCORE CORRECTION",
  paste0("Completed: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  "",
  "PURPOSE",
  paste(
    "The previous module eigenscores were calculated from feature residuals",
    "after adjustment for diagnosis, age and sex. Testing those residual scores",
    "against diagnosis is not valid because diagnosis-associated mean",
    "differences were removed before score construction."
  ),
  "",
  "CORRECTION",
  paste(
    "Frozen PC1 loadings were applied to feature-wise standardized values",
    "from the original DATA614 primary matrix. Projected scores were then",
    "standardized across all 212 samples and tested using HC3 robust linear",
    "models adjusted for age and sex."
  ),
  "",
  "DATA",
  "Samples: 212",
  "Features: 607",
  "Control: 20",
  "MCI: 89",
  "AD: 103",
  "",
  "FROZEN CLUSTERING LIMITATION",
  silhouette_note,
  paste(
    "The cluster partition remains exploratory. It should not be described",
    "as a validated biochemical pathway or stable metabolite module without",
    "independent or resampling-based stability evidence."
  ),
  "",
  "NON-DUPLICATION",
  paste(
    "No Stage 1.1 feature-level differential models were rerun.",
    "No Stage 1.2 clinical-marker or interaction models were rerun.",
    "No correlation network or clustering was recomputed.",
    "Only module-score projection and module-level diagnosis association",
    "testing were performed."
  ),
  "",
  "INTERPRETATION",
  paste(
    "Module-score associations are exploratory and are not independent",
    "replication of the feature-level Stage 1.1 or Stage 1.2 findings."
  )
)
writeLines(
  report_lines,
  con = file.path(OUT_DIR, "04_REPORT", "STAGE1_3_1_MODULE_SCORE_CORRECTION_REPORT.txt"),
  useBytes = TRUE
)

manifest <- data.table(
  output = c(
    "DIAGNOSIS_LABEL_COUNTS_RAW.csv",
    "DIAGNOSIS_GROUP_COUNT_VALIDATION.csv",
    "CORRECTED_MODULE_SCORE_AUDIT.csv",
    "DATA614_CORRECTED_PROJECTED_MODULE_SCORES_WIDE.csv",
    "DATA614_CORRECTED_PROJECTED_MODULE_SCORES_LONG.csv",
    "DATA614_CORRECTED_MODULE_HC3_OMNIBUS.csv",
    "DATA614_CORRECTED_MODULE_HC3_CONTRASTS.csv",
    "Figure_Stage1_3_1E_Corrected_Module_Scores.pdf",
    "Figure_Stage1_3_1E_Corrected_Module_Scores_300dpi.png",
    "Figure_Stage1_3_1E_Corrected_Module_Scores_600dpi.tiff"
  ),
  status = "created by targeted module-score correction"
)
write_dt(
  manifest,
  file.path(OUT_DIR, "04_REPORT", "OUTPUT_MANIFEST.csv")
)

log_msg("STAGE 1.3.1 MODULE-SCORE CORRECTION COMPLETED")
log_msg("Corrected projected module scores: ", length(module_ids))
log_msg("No Stage 1.1/1.2 feature-level models were refitted.")
log_msg("Output directory: ", OUT_DIR)

cat("\nSTAGE 1.3.1 MODULE-SCORE CORRECTION COMPLETED\n")
cat("Output directory: ", OUT_DIR, "\n", sep = "")
cat("\nHC3 omnibus results:\n")
print(omnibus_dt)
cat("\nHC3 pairwise contrasts:\n")
print(contrast_dt)
