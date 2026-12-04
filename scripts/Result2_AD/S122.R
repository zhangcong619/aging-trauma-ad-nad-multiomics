###############################################################################
# RESULTS 2 | STAGE 1.2.2
# DATA614 MISSINGNESS AND INFLUENCE BIAS ASSESSMENT
# Version 1.0.1
#
# PRE-SPECIFIED TARGET:
#   Feature ID: 798.6596_8.208514
#   m/z: 798.6596
#   Retention time: 8.208514
#   Clinical marker: CSF Amyloid (pg/mL)
#
# PURPOSE:
#   Focused audit of the Stage 1.2 / Stage 1.2.1 target feature.
#   This script does NOT repeat the 607-feature discovery analysis.
#   It does NOT repeat the 2,000-replicate bootstrap or 198 leave-one-out fits.
#   Frozen Stage 1.2.1 influence and LOO files are imported and audited.
#
# NEW ANALYSES:
#   1. Audit the three prespecified high-influence Control samples:
#        193, 210, 212.
#   2. Audit all 14 CSF Amyloid-missing samples and compare them with
#      the 198 CSF-complete samples.
#   3. Test CSF missingness distribution by diagnosis (3 x 2 Fisher exact)
#      and AD versus non-AD (2 x 2 Fisher exact).
#   4. Compare target feature, age and MMSE between CSF-missing and
#      CSF-complete participants; report Wilcoxon and Cliff's delta.
#   5. Perform AD-only missingness comparison; MCI n=2 missing is descriptive.
#   6. Test whether target feature intensity is associated with CSF
#      missingness after adjustment for diagnosis, age and sex (HC3).
#   7. Refit only the single target-feature model for residual diagnostics.
#   8. Fit Huber M-estimation as a sensitivity analysis (no p-value claim).
#   9. Refit a prespecified sensitivity model excluding Control samples
#      193, 210 and 212 together; this is NOT the primary analysis.
#  10. Generate figures and a final audit report.
#
# INFERENCE BOUNDARIES:
#   - The original Stage 1.2 global FDR across four clinical markers remains
#     0.1009381. This script cannot change that result.
#   - Target selection occurred in the same DATA614 cohort.
#   - These are within-cohort diagnostics, not independent validation.
#   - The feature remains an unidentified m/z-RT signal.
#   - No metabolite identity, lipid identity, NAD identity or pathway is assigned.
#   - No sample is automatically removed from the primary analysis.
#   - No adjusted missingness logistic model is fitted because only 14 CSF
#     missing events are present and diagnosis cells are sparse.
#
# INPUT:
#   @AD8_ROOT@/Data_Organized_By_Dataset_20261110_v2/AD_processed_DATA614/
#   @AD8_ROOT@/Result2_AD_Global_Metabolic_Remodeling/
#       Stage1_2_1_DATA614_Targeted_Interaction_Validation/
#
# OUTPUT:
#   @AD8_ROOT@/Result2_AD_Global_Metabolic_Remodeling/
#       Stage1_2_2_DATA614_Missingness_Influence_Bias_Assessment/
#
# ASCII-only source for reliable Windows RStudio sourcing.
###############################################################################

options(stringsAsFactors = FALSE, scipen = 999, timeout = 600)

# ============================================================================
# 1. SETTINGS AND PATHS
# ============================================================================

DATA_DIR <- paste0(
  "@AD8_ROOT@/Data_Organized_By_Dataset_20261110_v2/",
  "AD_processed_DATA614"
)

RESULT_ROOT <- "@AD8_ROOT@/Result2_AD_Global_Metabolic_Remodeling"

STAGE1_2_1_DIR <- file.path(
  RESULT_ROOT,
  "Stage1_2_1_DATA614_Targeted_Interaction_Validation"
)

OUT_DIR <- file.path(
  RESULT_ROOT,
  "Stage1_2_2_DATA614_Missingness_Influence_Bias_Assessment"
)

PREFIX <- "AD_processed_DATA614"

TARGET_FEATURE <- "798.6596_8.208514"
TARGET_MZ <- 798.6596
TARGET_RT <- 8.208514
TARGET_MARKER_COLUMN <- "CSF Amyloid (pg/mL)"
CSF_COLUMNS <- c(
  "CSF Amyloid (pg/mL)",
  "CSF Total tau (pg/mL)",
  "CSF Phosphorylated tau (pg/mL)"
)

KEY_CONTROL_IDS <- c("193", "210", "212")
EXPECTED_N_ALL <- 212L
EXPECTED_N_CSF_COMPLETE <- 198L
EXPECTED_N_CSF_MISSING <- 14L

# Stage 1.2 discovery multiplicity results are frozen reference values.
STAGE1_2_WITHIN_MARKER_FDR <- 0.02523453
STAGE1_2_GLOBAL_FDR_4_MARKERS <- 0.1009381

# ============================================================================
# 2. PACKAGES
# ============================================================================

install_cran_if_missing <- function(pkg) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg, repos = "https://cloud.r-project.org")
  }
}

for (pkg in c("data.table", "ggplot2", "sandwich")) {
  install_cran_if_missing(pkg)
}

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(sandwich)
})

if (!requireNamespace("MASS", quietly = TRUE)) {
  stop(
    "Package MASS is required for Huber M-estimation. ",
    "Install it with install.packages('MASS') and rerun."
  )
}

# ============================================================================
# 3. OUTPUT FOLDERS
# ============================================================================

SUBDIRS <- c(
  "00_INPUT_AUDIT",
  "01_KEY_CONTROL_SAMPLE_AUDIT",
  "02_CSF_MISSINGNESS_AUDIT",
  "03_TARGET_FEATURE_MISSINGNESS_ASSOCIATION",
  "04_RESIDUAL_AND_HETEROSCEDASTICITY",
  "05_HUBER_ROBUST_REGRESSION",
  "06_PRE_SPECIFIED_INFLUENCE_SENSITIVITY",
  "07_FIGURES",
  "08_REPORT",
  "09_MODELS"
)

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

for (d in SUBDIRS) {
  dir.create(
    file.path(OUT_DIR, d),
    recursive = TRUE,
    showWarnings = FALSE
  )
}

# ============================================================================
# 4. HELPERS
# ============================================================================

read_csv_safe <- function(path) {
  if (!file.exists(path)) {
    stop("Required file not found: ", path)
  }
  data.table::fread(
    path,
    data.table = FALSE,
    check.names = FALSE,
    na.strings = c("", "NA", "NaN")
  )
}

write_csv <- function(x, path) {
  data.table::fwrite(
    as.data.frame(x),
    file = path,
    bom = TRUE,
    na = ""
  )
}

normalize_group <- function(x) {
  z <- tolower(trimws(as.character(x)))
  z <- gsub("[^a-z0-9]", "", z)

  out <- rep(NA_character_, length(z))
  out[z %in% c(
    "control", "healthycontrol", "normalcontrol", "nc", "hc"
  )] <- "Control"
  out[z %in% c(
    "mci", "mildcognitiveimpairment"
  )] <- "MCI"
  out[z %in% c(
    "ad", "alzheimersdisease", "alzheimerdisease", "alzheimer"
  )] <- "AD"

  if (anyNA(out)) {
    stop(
      "Unrecognized diagnosis values: ",
      paste(unique(x[is.na(out)]), collapse = ", ")
    )
  }
  out
}

normalize_sex <- function(x) {
  z <- tolower(trimws(as.character(x)))
  out <- rep(NA_character_, length(z))
  out[z %in% c("female", "f")] <- "Female"
  out[z %in% c("male", "m")] <- "Male"

  if (anyNA(out)) {
    stop(
      "Unrecognized sex values: ",
      paste(unique(x[is.na(out)]), collapse = ", ")
    )
  }
  out
}

normalize_apoe4 <- function(x) {
  z <- trimws(tolower(as.character(x)))
  out <- rep(NA_character_, length(z))

  yes_idx <- which(!is.na(z) & z == "yes")
  no_idx <- which(!is.na(z) & z == "no")

  if (length(yes_idx)) out[yes_idx] <- "Yes"
  if (length(no_idx)) out[no_idx] <- "No"

  unexpected_idx <- which(
    !is.na(z) & nzchar(z) & is.na(out)
  )
  unexpected <- unique(z[unexpected_idx])

  if (length(unexpected) > 0L) {
    stop(
      "Unexpected APOE4 coding. Expected Yes/No; observed: ",
      paste(unexpected, collapse = ", ")
    )
  }
  out
}

align_matrix_metadata <- function(X, meta) {
  X <- as.matrix(X)
  storage.mode(X) <- "numeric"

  if (is.null(rownames(X)) || is.null(colnames(X))) {
    stop("Primary matrix must have sample and feature dimnames.")
  }
  if (anyDuplicated(rownames(X))) {
    stop("Duplicated sample IDs in primary matrix.")
  }
  if (anyDuplicated(meta$sample_id)) {
    stop("Duplicated sample IDs in sample_map.")
  }
  if (!setequal(rownames(X), meta$sample_id)) {
    stop("Primary matrix and sample_map sample IDs do not match exactly.")
  }

  meta <- meta[
    match(rownames(X), meta$sample_id),
    ,
    drop = FALSE
  ]

  if (any(!is.finite(X))) {
    stop("Primary matrix contains non-finite values.")
  }

  list(X = X, meta = meta)
}

safe_wilcox <- function(x, y) {
  x <- x[is.finite(x)]
  y <- y[is.finite(y)]

  if (length(x) < 2L || length(y) < 2L) {
    return(list(
      p = NA_real_,
      estimate = NA_real_,
      lower = NA_real_,
      upper = NA_real_
    ))
  }

  wt <- tryCatch(
    suppressWarnings(
      wilcox.test(
        x = x,
        y = y,
        exact = FALSE,
        conf.int = TRUE
      )
    ),
    error = function(e) NULL
  )

  if (is.null(wt)) {
    return(list(
      p = NA_real_,
      estimate = NA_real_,
      lower = NA_real_,
      upper = NA_real_
    ))
  }

  est <- if (!is.null(wt$estimate)) {
    unname(wt$estimate[1])
  } else {
    NA_real_
  }

  ci <- if (!is.null(wt$conf.int)) {
    as.numeric(wt$conf.int)
  } else {
    c(NA_real_, NA_real_)
  }

  list(
    p = unname(wt$p.value),
    estimate = est,
    lower = if (length(ci) >= 1L) ci[1] else NA_real_,
    upper = if (length(ci) >= 2L) ci[2] else NA_real_
  )
}

cliffs_delta <- function(x, y) {
  x <- x[is.finite(x)]
  y <- y[is.finite(y)]
  if (length(x) == 0L || length(y) == 0L) return(NA_real_)

  d <- outer(x, y, "-")
  (sum(d > 0) - sum(d < 0)) / length(d)
}

summarize_numeric <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) == 0L) {
    return(c(
      n = 0, mean = NA, sd = NA, median = NA,
      q1 = NA, q3 = NA, min = NA, max = NA
    ))
  }
  c(
    n = length(x),
    mean = mean(x),
    sd = if (length(x) > 1L) sd(x) else NA_real_,
    median = median(x),
    q1 = unname(quantile(x, 0.25)),
    q3 = unname(quantile(x, 0.75)),
    min = min(x),
    max = max(x)
  )
}

safe_fisher <- function(tab) {
  tryCatch(
    fisher.test(tab),
    error = function(e) NULL
  )
}

scalar_or_na <- function(x) {
  if (is.null(x) || length(x) == 0L || !is.finite(as.numeric(x[1]))) {
    return(NA_real_)
  }
  as.numeric(x[1])
}

make_L <- function(coef_names, weights) {
  L <- setNames(rep(0, length(coef_names)), coef_names)
  for (nm in names(weights)) {
    if (!nm %in% coef_names) {
      stop("Required coefficient not found: ", nm)
    }
    L[nm] <- weights[[nm]]
  }
  L
}

hc3_model_summary <- function(fit, label) {
  V <- sandwich::vcovHC(fit, type = "HC3")
  b <- coef(fit)

  int_terms <- c("marker_z:groupMCI", "marker_z:groupAD")
  if (!all(int_terms %in% names(b))) {
    stop("Interaction coefficients are missing in model: ", label)
  }

  b_int <- b[int_terms]
  V_int <- V[int_terms, int_terms, drop = FALSE]
  W <- as.numeric(t(b_int) %*% solve(V_int, b_int))
  p_omnibus <- pchisq(W, df = 2, lower.tail = FALSE)

  contrast_weights <- list(
    Control_slope = c("marker_z" = 1),
    MCI_slope = c(
      "marker_z" = 1,
      "marker_z:groupMCI" = 1
    ),
    AD_slope = c(
      "marker_z" = 1,
      "marker_z:groupAD" = 1
    ),
    MCI_minus_Control = c("marker_z:groupMCI" = 1),
    AD_minus_Control = c("marker_z:groupAD" = 1),
    AD_minus_MCI = c(
      "marker_z:groupAD" = 1,
      "marker_z:groupMCI" = -1
    )
  )

  contrasts <- rbindlist(
    lapply(names(contrast_weights), function(nm) {
      L <- make_L(names(b), contrast_weights[[nm]])
      est <- sum(L * b)
      se <- sqrt(as.numeric(t(L) %*% V %*% L))
      z <- est / se

      data.frame(
        model = label,
        contrast = nm,
        estimate = est,
        robust_SE_HC3 = se,
        CI95_lower = est - qnorm(0.975) * se,
        CI95_upper = est + qnorm(0.975) * se,
        P_HC3_normal = 2 * pnorm(abs(z), lower.tail = FALSE),
        stringsAsFactors = FALSE
      )
    }),
    fill = TRUE
  )

  list(
    omnibus = data.frame(
      model = label,
      n = nobs(fit),
      HC3_Wald_chisq_2df = W,
      HC3_omnibus_P = p_omnibus,
      stringsAsFactors = FALSE
    ),
    contrasts = contrasts,
    covariance = V
  )
}

save_plot_all <- function(p, stem, width = 8, height = 6) {
  ggsave(
    paste0(stem, ".pdf"),
    plot = p,
    width = width,
    height = height,
    units = "in"
  )
  ggsave(
    paste0(stem, "_300dpi.png"),
    plot = p,
    width = width,
    height = height,
    units = "in",
    dpi = 300,
    bg = "white"
  )
  ggsave(
    paste0(stem, "_600dpi.tiff"),
    plot = p,
    width = width,
    height = height,
    units = "in",
    dpi = 600,
    compression = "lzw",
    bg = "white"
  )
}

# ============================================================================
# 5. LOAD DATA AND FROZEN STAGE 1.2.1 DIAGNOSTICS
# ============================================================================

cat("\nRESULTS 2 | STAGE 1.2.2 MISSINGNESS AND INFLUENCE BIAS ASSESSMENT\n")
cat("Started: ", format(Sys.time()), "\n", sep = "")

primary_file <- file.path(
  DATA_DIR,
  paste0(PREFIX, "__primary_matrix.rds")
)
sample_map_file <- file.path(
  DATA_DIR,
  paste0(PREFIX, "__sample_map.csv")
)
sample_mask_file <- file.path(
  DATA_DIR,
  paste0(PREFIX, "__sample_mask.csv")
)

frozen_influence_file <- file.path(
  STAGE1_2_1_DIR,
  "03_INFLUENCE_LOO",
  "INFLUENCE_DIAGNOSTICS_ALL_SAMPLES.csv"
)
frozen_loo_file <- file.path(
  STAGE1_2_1_DIR,
  "03_INFLUENCE_LOO",
  "LEAVE_ONE_OUT_ESTIMATES.csv"
)

required_files <- c(
  primary_file,
  sample_map_file,
  sample_mask_file,
  frozen_influence_file,
  frozen_loo_file
)
missing_files <- required_files[!file.exists(required_files)]

if (length(missing_files) > 0L) {
  stop(
    "Required input files are missing:\n",
    paste(missing_files, collapse = "\n")
  )
}

X <- as.matrix(readRDS(primary_file))
storage.mode(X) <- "numeric"

meta <- read_csv_safe(sample_map_file)
sample_mask <- read_csv_safe(sample_mask_file)
frozen_influence <- read_csv_safe(frozen_influence_file)
frozen_loo <- read_csv_safe(frozen_loo_file)

required_columns <- c(
  "sample_id", "Diagnostic", "Sex", "Age", "MMSE",
  TARGET_MARKER_COLUMN, "APOE4"
)
missing_columns <- setdiff(required_columns, names(meta))

if (length(missing_columns) > 0L) {
  stop(
    "sample_map is missing required columns: ",
    paste(missing_columns, collapse = ", ")
  )
}

meta$sample_id <- as.character(meta$sample_id)
meta$group <- normalize_group(meta$Diagnostic)
meta$Sex <- normalize_sex(meta$Sex)
meta$Age <- suppressWarnings(as.numeric(meta$Age))
meta$MMSE <- suppressWarnings(as.numeric(meta$MMSE))
meta$APOE4_normalized <- normalize_apoe4(meta$APOE4)

if (anyNA(meta$Age) || any(!is.finite(meta$Age))) {
  stop("Age must be complete and finite.")
}
if (anyNA(meta$MMSE) || any(!is.finite(meta$MMSE))) {
  stop("MMSE must be complete and finite.")
}

aligned <- align_matrix_metadata(X, meta)
X <- aligned$X
meta <- aligned$meta

if (!TARGET_FEATURE %in% colnames(X)) {
  stop("Target feature is absent from primary matrix: ", TARGET_FEATURE)
}
if (nrow(X) != EXPECTED_N_ALL) {
  warning(
    "Expected 212 samples; observed ", nrow(X),
    ". Continue only after checking the DATA614 provenance."
  )
}

# Validate the sample mask but retain warning-only samples in the primary set.
sample_mask$sample_id <- as.character(sample_mask$sample_id)
mask <- sample_mask[
  match(rownames(X), sample_mask$sample_id),
  ,
  drop = FALSE
]

if (anyNA(mask$sample_id)) {
  stop("Some matrix samples are absent from sample_mask.")
}
if (all(c("primary_keep", "is_technical_QC") %in% names(mask))) {
  if (any(!as.logical(mask$primary_keep)) ||
      any(as.logical(mask$is_technical_QC))) {
    stop("Primary matrix conflicts with sample_mask inclusion flags.")
  }
}

meta$warning_only <- if ("warning_only" %in% names(mask)) {
  as.logical(mask$warning_only)
} else {
  FALSE
}
meta$is_qc <- if ("is_qc" %in% names(meta)) {
  as.logical(meta$is_qc)
} else {
  FALSE
}

# Confirm the exact feature ID and parsed m/z-RT values.
feature_parts <- strsplit(TARGET_FEATURE, "_", fixed = TRUE)[[1]]
if (length(feature_parts) != 2L) {
  stop("Target feature ID does not match m/z_RT naming convention.")
}
parsed_mz <- suppressWarnings(as.numeric(feature_parts[1]))
parsed_rt <- suppressWarnings(as.numeric(feature_parts[2]))

if (!isTRUE(all.equal(parsed_mz, TARGET_MZ, tolerance = 1e-8)) ||
    !isTRUE(all.equal(parsed_rt, TARGET_RT, tolerance = 1e-8))) {
  stop("Parsed m/z or RT does not match the prespecified target.")
}

# Frozen influence and LOO files must describe the 198 CSF-complete cases.
frozen_influence$sample_id <- as.character(frozen_influence$sample_id)
frozen_loo$omitted_sample_id <- as.character(frozen_loo$omitted_sample_id)

if (nrow(frozen_influence) != EXPECTED_N_CSF_COMPLETE ||
    nrow(frozen_loo) != EXPECTED_N_CSF_COMPLETE) {
  stop(
    "Frozen Stage 1.2.1 influence/LOO files do not contain 198 rows."
  )
}
if (!setequal(
  frozen_influence$sample_id,
  frozen_loo$omitted_sample_id
)) {
  stop("Frozen influence and LOO sample IDs do not match.")
}

# ============================================================================
# 6. RECONSTRUCT THE ORIGINAL 198-SAMPLE TARGET MODEL
# ============================================================================

target_y_all <- as.numeric(X[, TARGET_FEATURE])
if (any(!is.finite(target_y_all))) {
  stop("Target feature contains non-finite values in the 212-sample matrix.")
}

amyloid_raw <- suppressWarnings(
  as.numeric(meta[[TARGET_MARKER_COLUMN]])
)
csf_missing <- !is.finite(amyloid_raw)

if (sum(csf_missing) != EXPECTED_N_CSF_MISSING) {
  warning(
    "Expected 14 CSF Amyloid-missing samples; observed ",
    sum(csf_missing), "."
  )
}

if (any(amyloid_raw[!csf_missing] <= 0)) {
  stop("CSF Amyloid has non-positive observed values; log2 is invalid.")
}

amyloid_log2 <- rep(NA_real_, length(amyloid_raw))
amyloid_log2[!csf_missing] <- log2(amyloid_raw[!csf_missing])

primary_keep <- !csf_missing &
  is.finite(meta$Age) &
  is.finite(meta$MMSE) &
  !is.na(meta$Sex) &
  !is.na(meta$group)

d_primary <- meta[primary_keep, , drop = FALSE]
d_primary$marker_log2 <- amyloid_log2[primary_keep]
d_primary$feature_y <- target_y_all[primary_keep]

# Freeze scaling exactly as in Stage 1.2.1: pooled CSF-complete cases.
marker_center <- mean(d_primary$marker_log2)
marker_scale <- sd(d_primary$marker_log2)
age_center <- mean(d_primary$Age)

if (!is.finite(marker_scale) || marker_scale <= 0) {
  stop("Invalid CSF Amyloid scaling parameter.")
}

d_primary$marker_z <- (
  d_primary$marker_log2 - marker_center
) / marker_scale
d_primary$Age10 <- (d_primary$Age - age_center) / 10
d_primary$group <- factor(
  d_primary$group,
  levels = c("Control", "MCI", "AD")
)
d_primary$Sex <- factor(
  d_primary$Sex,
  levels = c("Female", "Male")
)

if (nrow(d_primary) != EXPECTED_N_CSF_COMPLETE) {
  warning(
    "Expected 198 primary samples; observed ", nrow(d_primary), "."
  )
}

# The full 212-sample data are used for missingness comparisons.
d_all <- meta
d_all$feature_y <- target_y_all
d_all$csf_missing <- csf_missing
d_all$csf_status <- factor(
  ifelse(csf_missing, "Missing", "Observed"),
  levels = c("Observed", "Missing")
)
d_all$marker_log2 <- amyloid_log2

# ============================================================================
# 7. RECONSTRUCT AND VERIFY INFLUENCE DIAGNOSTICS
# ============================================================================

cat("\nReconstructing the single target-feature model for audit...\n")

fit_primary <- lm(
  feature_y ~ marker_z * group + Age10 + Sex,
  data = d_primary,
  na.action = na.fail
)

if (anyNA(coef(fit_primary))) {
  stop("Primary target model is rank deficient.")
}

recomputed_influence <- data.frame(
  sample_id = d_primary$sample_id,
  group = as.character(d_primary$group),
  Cook_distance = as.numeric(cooks.distance(fit_primary)),
  leverage = as.numeric(hatvalues(fit_primary)),
  studentized_residual = as.numeric(rstudent(fit_primary)),
  standardized_residual = as.numeric(rstandard(fit_primary)),
  stringsAsFactors = FALSE
)

recomputed_influence$Cook_flag_4_over_n <-
  recomputed_influence$Cook_distance > 4 / nrow(d_primary)
recomputed_influence$leverage_flag_2p_over_n <-
  recomputed_influence$leverage > (
    2 * length(coef(fit_primary)) / nrow(d_primary)
  )

frozen_compare <- merge(
  recomputed_influence,
  frozen_influence,
  by = "sample_id",
  suffixes = c("_recomputed", "_frozen")
)

if (nrow(frozen_compare) != nrow(d_primary)) {
  stop("Could not align recomputed and frozen influence diagnostics.")
}

influence_match <- data.frame(
  n_samples_compared = nrow(frozen_compare),
  max_abs_Cook_difference = max(abs(
    frozen_compare$Cook_distance_recomputed -
      frozen_compare$Cook_distance_frozen
  )),
  max_abs_leverage_difference = max(abs(
    frozen_compare$leverage_recomputed -
      frozen_compare$leverage_frozen
  )),
  stringsAsFactors = FALSE
)

write_csv(
  influence_match,
  file.path(OUT_DIR, "00_INPUT_AUDIT", "FROZEN_INFLUENCE_REPRODUCTION_CHECK.csv")
)

write_csv(
  recomputed_influence[
    order(-recomputed_influence$Cook_distance),
  ],
  file.path(
    OUT_DIR, "04_RESIDUAL_AND_HETEROSCEDASTICITY",
    "RECOMPUTED_TARGET_MODEL_INFLUENCE_DIAGNOSTICS.csv"
  )
)

# ============================================================================
# 8. INPUT PROVENANCE AND FULL SAMPLE-LEVEL AUDIT
# ============================================================================

group_counts <- as.data.frame(
  table(factor(
    meta$group,
    levels = c("Control", "MCI", "AD")
  ))
)
names(group_counts) <- c("diagnosis", "n")

write_csv(
  group_counts,
  file.path(OUT_DIR, "00_INPUT_AUDIT", "DIAGNOSIS_COUNTS_212.csv")
)

write_csv(
  data.frame(
    dataset = "DATA614",
    n_all_samples = nrow(X),
    n_features = ncol(X),
    n_CSF_complete = sum(!csf_missing),
    n_CSF_missing = sum(csf_missing),
    n_AD = sum(meta$group == "AD"),
    n_MCI = sum(meta$group == "MCI"),
    n_Control = sum(meta$group == "Control"),
    target_feature = TARGET_FEATURE,
    matrix_scale = "log2(source_matrix); no additional transformation",
    target_feature_transform = "None",
    CSF_Amyloid_transform = "log2 then pooled z-score among 198 complete cases",
    Stage1_2_1_influence_imported = TRUE,
    Stage1_2_1_LOO_imported = TRUE,
    full_607_feature_models_refitted = FALSE,
    full_198_LOO_refitted = FALSE,
    stringsAsFactors = FALSE
  ),
  file.path(OUT_DIR, "00_INPUT_AUDIT", "STAGE1_2_2_PROVENANCE.csv")
)

# Save a complete 212-sample audit table, retaining the original metadata fields.
sample_level <- meta
sample_level$CSF_Amyloid_missing <- csf_missing
sample_level$CSF_Amyloid_log2 <- amyloid_log2
sample_level$target_feature_id <- TARGET_FEATURE
sample_level$target_feature_log2_intensity <- target_y_all

write_csv(
  sample_level,
  file.path(
    OUT_DIR, "00_INPUT_AUDIT",
    "ALL_212_SAMPLES_CLINICAL_AND_TARGET_FEATURE.csv"
  )
)

missing_sample_table <- sample_level[
  csf_missing,
  ,
  drop = FALSE
]

write_csv(
  missing_sample_table,
  file.path(
    OUT_DIR, "00_INPUT_AUDIT",
    "ALL_CSF_MISSING_SAMPLE_RECORDS.csv"
  )
)

# ============================================================================
# 9. KEY CONTROL SAMPLES: 193, 210, 212
# ============================================================================

cat("\nAuditing prespecified high-influence Control samples...\n")

key_meta <- d_primary[
  d_primary$sample_id %in% KEY_CONTROL_IDS,
  ,
  drop = FALSE
]

if (nrow(key_meta) != length(KEY_CONTROL_IDS)) {
  stop("One or more prespecified Control samples are absent from the 198 cases.")
}
if (any(as.character(key_meta$group) != "Control")) {
  stop("At least one prespecified sample is not classified as Control.")
}

# Robust z scores are descriptive within the 20-person Control group.
control_data <- d_primary[
  d_primary$group == "Control",
  ,
  drop = FALSE
]

robust_z <- function(x, reference) {
  reference <- reference[is.finite(reference)]
  med <- median(reference)
  scale <- mad(reference, constant = 1.4826)
  if (!is.finite(scale) || scale <= 0) return(rep(NA_real_, length(x)))
  (x - med) / scale
}

key_meta$Age_robust_z_within_Control <- robust_z(
  key_meta$Age,
  control_data$Age
)
key_meta$CSF_Amyloid_log2_robust_z_within_Control <- robust_z(
  key_meta$marker_log2,
  control_data$marker_log2
)
key_meta$Target_feature_robust_z_within_Control <- robust_z(
  key_meta$feature_y,
  control_data$feature_y
)

key_meta$Age_Control_percentile <- ecdf(control_data$Age)(key_meta$Age)
key_meta$CSF_Amyloid_Control_percentile <- ecdf(
  control_data$marker_log2
)(key_meta$marker_log2)
key_meta$Target_feature_Control_percentile <- ecdf(
  control_data$feature_y
)(key_meta$feature_y)

key_influence <- frozen_influence[
  match(KEY_CONTROL_IDS, frozen_influence$sample_id),
  ,
  drop = FALSE
]
key_loo <- frozen_loo[
  match(KEY_CONTROL_IDS, frozen_loo$omitted_sample_id),
  ,
  drop = FALSE
]

if (anyNA(key_influence$sample_id) || anyNA(key_loo$omitted_sample_id)) {
  stop("Could not retrieve all key sample rows from frozen influence/LOO files.")
}

key_combined <- cbind(
  key_meta,
  key_influence[
    ,
    setdiff(names(key_influence), c("sample_id", "group")),
    drop = FALSE
  ],
  key_loo[
    ,
    setdiff(names(key_loo), "omitted_sample_id"),
    drop = FALSE
  ]
)

# Add changes relative to the original full-sample coefficient estimates.
primary_hc3 <- hc3_model_summary(
  fit_primary,
  "Primary_198_complete_cases_HC3"
)

full_estimates <- setNames(
  primary_hc3$contrasts$estimate,
  primary_hc3$contrasts$contrast
)

for (nm in names(full_estimates)) {
  if (nm %in% names(key_combined)) {
    key_combined[[paste0(nm, "_change_after_omission")]] <-
      key_combined[[nm]] - full_estimates[nm]
  }
}

write_csv(
  key_combined,
  file.path(
    OUT_DIR, "01_KEY_CONTROL_SAMPLE_AUDIT",
    "KEY_CONTROL_SAMPLES_193_210_212_FULL_AUDIT.csv"
  )
)

# Compare the key samples with Control-group distribution.
control_reference <- rbindlist(
  lapply(
    c("Age", "marker_log2", "feature_y"),
    function(v) {
      ss <- summarize_numeric(control_data[[v]])
      data.frame(
        variable = v,
        t(ss),
        stringsAsFactors = FALSE,
        check.names = FALSE
      )
    }
  ),
  fill = TRUE
)

write_csv(
  control_reference,
  file.path(
    OUT_DIR, "01_KEY_CONTROL_SAMPLE_AUDIT",
    "CONTROL_GROUP_REFERENCE_DISTRIBUTIONS.csv"
  )
)

# The three-sample omission is an explicitly labeled sensitivity only.
write_csv(
  key_combined[
    ,
    c(
      "sample_id", "group", "Age", "Sex", "MMSE",
      TARGET_MARKER_COLUMN, "marker_log2", "marker_z",
      "feature_y", "APOE4", "warning_only",
      "Cook_distance", "leverage",
      "Cook_flag_4_over_n", "leverage_flag_2p_over_n",
      "Control_slope", "MCI_slope", "AD_slope",
      "MCI_minus_Control", "AD_minus_Control", "AD_minus_MCI"
    ),
    drop = FALSE
  ],
  file.path(
    OUT_DIR, "01_KEY_CONTROL_SAMPLE_AUDIT",
    "KEY_CONTROL_SAMPLES_CORE_VARIABLES.csv"
  )
)

# ============================================================================
# 10. CSF MISSINGNESS AUDIT
# ============================================================================

cat("\nAuditing CSF missingness across all 212 participants...\n")

missing_by_group <- as.data.frame(
  table(
    Diagnosis = factor(
      meta$group,
      levels = c("Control", "MCI", "AD")
    ),
    CSF_status = factor(
      ifelse(csf_missing, "Missing", "Observed"),
      levels = c("Observed", "Missing")
    )
  )
)
names(missing_by_group) <- c("Diagnosis", "CSF_status", "n")

missing_by_group <- merge(
  missing_by_group,
  as.data.frame(
    table(factor(meta$group, levels = c("Control", "MCI", "AD")))
  ),
  by.x = "Diagnosis",
  by.y = "Var1",
  all.x = TRUE
)
names(missing_by_group)[names(missing_by_group) == "Freq"] <- "n_diagnosis_total"
missing_by_group$within_group_proportion <-
  missing_by_group$n / missing_by_group$n_diagnosis_total

write_csv(
  missing_by_group,
  file.path(
    OUT_DIR, "02_CSF_MISSINGNESS_AUDIT",
    "CSF_MISSINGNESS_COUNTS_BY_DIAGNOSIS.csv"
  )
)

tab_diag <- table(
  factor(meta$group, levels = c("Control", "MCI", "AD")),
  factor(
    ifelse(csf_missing, "Missing", "Observed"),
    levels = c("Observed", "Missing")
  )
)
fisher_diag <- safe_fisher(tab_diag)

tab_ad <- table(
  AD_status = factor(
    ifelse(meta$group == "AD", "AD", "Non_AD"),
    levels = c("Non_AD", "AD")
  ),
  CSF_status = factor(
    ifelse(csf_missing, "Missing", "Observed"),
    levels = c("Observed", "Missing")
  )
)
fisher_ad <- safe_fisher(tab_ad)

fisher_rows <- list()

if (!is.null(fisher_diag)) {
  fisher_rows[[length(fisher_rows) + 1L]] <- data.frame(
    comparison = "Diagnosis_3x2",
    statistic = scalar_or_na(fisher_diag$statistic),
    P_value = fisher_diag$p.value,
    odds_ratio = NA_real_,
    CI_lower = NA_real_,
    CI_upper = NA_real_,
    note = "Exact Fisher test; 3 diagnosis groups by CSF status.",
    stringsAsFactors = FALSE
  )
}

if (!is.null(fisher_ad)) {
  fisher_rows[[length(fisher_rows) + 1L]] <- data.frame(
    comparison = "AD_vs_non_AD_2x2",
    statistic = scalar_or_na(fisher_ad$statistic),
    P_value = fisher_ad$p.value,
    odds_ratio = if (!is.null(fisher_ad$estimate)) {
      unname(fisher_ad$estimate)
    } else {
      NA_real_
    },
    CI_lower = if (!is.null(fisher_ad$conf.int)) {
      unname(fisher_ad$conf.int[1])
    } else {
      NA_real_
    },
    CI_upper = if (!is.null(fisher_ad$conf.int)) {
      unname(fisher_ad$conf.int[2])
    } else {
      NA_real_
    },
    note = "Exact Fisher test; exploratory collapsed comparison.",
    stringsAsFactors = FALSE
  )
}

write_csv(
  rbindlist(fisher_rows, fill = TRUE),
  file.path(
    OUT_DIR, "02_CSF_MISSINGNESS_AUDIT",
    "CSF_MISSINGNESS_FISHER_TESTS.csv"
  )
)

# Verify whether all three CSF variables share identical missingness rows.
if (!all(CSF_COLUMNS %in% names(meta))) {
  stop("One or more CSF columns are absent from sample_map.")
}

csf_missing_matrix <- sapply(
  CSF_COLUMNS,
  function(nm) {
    z <- suppressWarnings(as.numeric(meta[[nm]]))
    !is.finite(z)
  }
)

missingness_concordance <- data.frame(
  all_three_CSF_markers_have_identical_missingness =
    all(apply(csf_missing_matrix, 1, function(z) {
      length(unique(z)) == 1L
    })),
  n_missing_Amyloid = sum(csf_missing_matrix[, 1]),
  n_missing_Total_tau = sum(csf_missing_matrix[, 2]),
  n_missing_pTau = sum(csf_missing_matrix[, 3]),
  n_missing_all_three = sum(rowSums(csf_missing_matrix) == 3L),
  n_missing_any_CSF = sum(rowSums(csf_missing_matrix) > 0L),
  stringsAsFactors = FALSE
)

write_csv(
  missingness_concordance,
  file.path(
    OUT_DIR, "02_CSF_MISSINGNESS_AUDIT",
    "CSF_CROSS_MARKER_MISSINGNESS_CONCORDANCE.csv"
  )
)

# Missingness comparisons: continuous variables.
continuous_vars <- c(
  "Age" = "Age",
  "MMSE" = "MMSE",
  "Target_feature_log2_intensity" = "feature_y"
)

continuous_rows <- list()

for (label in names(continuous_vars)) {
  v <- continuous_vars[[label]]
  x_missing <- d_all[[v]][csf_missing]
  x_observed <- d_all[[v]][!csf_missing]

  wt <- safe_wilcox(x_missing, x_observed)

  sm <- summarize_numeric(x_missing)
  so <- summarize_numeric(x_observed)

  continuous_rows[[length(continuous_rows) + 1L]] <- data.frame(
    variable = label,
    n_missing_group = length(x_missing[is.finite(x_missing)]),
    n_observed_group = length(x_observed[is.finite(x_observed)]),
    missing_mean = unname(sm["mean"]),
    missing_median = unname(sm["median"]),
    missing_q1 = unname(sm["q1"]),
    missing_q3 = unname(sm["q3"]),
    observed_mean = unname(so["mean"]),
    observed_median = unname(so["median"]),
    observed_q1 = unname(so["q1"]),
    observed_q3 = unname(so["q3"]),
    Hodges_Lehmann_missing_minus_observed = wt$estimate,
    HL_CI95_lower = wt$lower,
    HL_CI95_upper = wt$upper,
    Wilcoxon_P = wt$p,
    Cliffs_delta_missing_vs_observed = cliffs_delta(
      x_missing, x_observed
    ),
    stringsAsFactors = FALSE
  )
}

continuous_missingness <- rbindlist(continuous_rows, fill = TRUE)
continuous_missingness$BH_FDR_3_tests <- p.adjust(
  continuous_missingness$Wilcoxon_P,
  method = "BH"
)

write_csv(
  continuous_missingness,
  file.path(
    OUT_DIR, "02_CSF_MISSINGNESS_AUDIT",
    "MISSING_VS_COMPLETE_CONTINUOUS_COMPARISONS.csv"
  )
)

# Categorical comparisons: diagnosis, sex, and APOE4 among observed APOE4 data.
categorical_rows <- list()

categorical_vars <- c("group", "Sex", "APOE4_normalized")

for (v in categorical_vars) {
  valid <- !is.na(d_all[[v]])
  tab <- table(
    CSF_status = factor(
      d_all$csf_status[valid],
      levels = c("Observed", "Missing")
    ),
    Category = as.factor(d_all[[v]][valid])
  )

  ft <- safe_fisher(tab)

  categorical_rows[[length(categorical_rows) + 1L]] <- data.frame(
    variable = v,
    n_in_test = sum(tab),
    n_categories = ncol(tab),
    Fisher_P = if (!is.null(ft)) ft$p.value else NA_real_,
    test = if (ncol(tab) == 2L) {
      "Fisher exact"
    } else {
      "Fisher-Freeman-Halton exact"
    },
    stringsAsFactors = FALSE
  )

  tab_df <- as.data.frame(tab)
  write_csv(
    tab_df,
    file.path(
      OUT_DIR, "02_CSF_MISSINGNESS_AUDIT",
      paste0("MISSINGNESS_CROSSTAB_", v, ".csv")
    )
  )
}

write_csv(
  rbindlist(categorical_rows, fill = TRUE),
  file.path(
    OUT_DIR, "02_CSF_MISSINGNESS_AUDIT",
    "MISSING_VS_COMPLETE_CATEGORICAL_TESTS.csv"
  )
)

# APOE4 missingness itself, by CSF status.
apoe4_missing_table <- table(
  CSF_status = factor(
    d_all$csf_status,
    levels = c("Observed", "Missing")
  ),
  APOE4_status = factor(
    ifelse(is.na(d_all$APOE4_normalized), "APOE4_missing", "APOE4_observed"),
    levels = c("APOE4_observed", "APOE4_missing")
  )
)
apoe4_missing_fisher <- safe_fisher(apoe4_missing_table)

write_csv(
  as.data.frame(apoe4_missing_table),
  file.path(
    OUT_DIR, "02_CSF_MISSINGNESS_AUDIT",
    "APOE4_MISSINGNESS_BY_CSF_STATUS.csv"
  )
)

write_csv(
  data.frame(
    P_value = if (!is.null(apoe4_missing_fisher)) {
      apoe4_missing_fisher$p.value
    } else {
      NA_real_
    },
    note = "Exploratory Fisher exact test for APOE4 data availability.",
    stringsAsFactors = FALSE
  ),
  file.path(
    OUT_DIR, "02_CSF_MISSINGNESS_AUDIT",
    "APOE4_MISSINGNESS_FISHER_TEST.csv"
  )
)

# Within-diagnosis descriptive missingness; formal comparison only in AD.
within_group_rows <- list()

for (g in c("Control", "MCI", "AD")) {
  ii <- d_all$group == g
  miss_i <- ii & csf_missing
  obs_i <- ii & !csf_missing

  within_group_rows[[length(within_group_rows) + 1L]] <- data.frame(
    diagnosis = g,
    n_total = sum(ii),
    n_CSF_missing = sum(miss_i),
    n_CSF_observed = sum(obs_i),
    missing_rate = sum(miss_i) / sum(ii),
    target_mean_missing = if (sum(miss_i)) {
      mean(d_all$feature_y[miss_i])
    } else {
      NA_real_
    },
    target_mean_observed = if (sum(obs_i)) {
      mean(d_all$feature_y[obs_i])
    } else {
      NA_real_
    },
    stringsAsFactors = FALSE
  )
}

write_csv(
  rbindlist(within_group_rows, fill = TRUE),
  file.path(
    OUT_DIR, "02_CSF_MISSINGNESS_AUDIT",
    "WITHIN_DIAGNOSIS_MISSINGNESS_DESCRIPTIVES.csv"
  )
)

# AD-only missing versus observed comparisons.
ad_idx <- d_all$group == "AD"
ad_missing <- ad_idx & csf_missing
ad_observed <- ad_idx & !csf_missing

ad_feature_wilcox <- safe_wilcox(
  d_all$feature_y[ad_missing],
  d_all$feature_y[ad_observed]
)

ad_age_wilcox <- safe_wilcox(
  d_all$Age[ad_missing],
  d_all$Age[ad_observed]
)

ad_mmse_wilcox <- safe_wilcox(
  d_all$MMSE[ad_missing],
  d_all$MMSE[ad_observed]
)

write_csv(
  data.frame(
    comparison = c(
      "AD_target_feature",
      "AD_age",
      "AD_MMSE"
    ),
    n_missing = sum(ad_missing),
    n_observed = sum(ad_observed),
    Wilcoxon_P = c(
      ad_feature_wilcox$p,
      ad_age_wilcox$p,
      ad_mmse_wilcox$p
    ),
    HL_missing_minus_observed = c(
      ad_feature_wilcox$estimate,
      ad_age_wilcox$estimate,
      ad_mmse_wilcox$estimate
    ),
    HL_CI95_lower = c(
      ad_feature_wilcox$lower,
      ad_age_wilcox$lower,
      ad_mmse_wilcox$lower
    ),
    HL_CI95_upper = c(
      ad_feature_wilcox$upper,
      ad_age_wilcox$upper,
      ad_mmse_wilcox$upper
    ),
    interpretation = "Exploratory within-AD comparison; not a missing-data mechanism test.",
    stringsAsFactors = FALSE
  ),
  file.path(
    OUT_DIR, "02_CSF_MISSINGNESS_AUDIT",
    "AD_ONLY_MISSING_VS_OBSERVED_COMPARISON.csv"
  )
)

# ============================================================================
# 11. TARGET FEATURE ASSOCIATION WITH CSF MISSINGNESS
# ============================================================================

cat("\nTesting target feature association with CSF missingness...\n")

d_all$Age10_all <- (d_all$Age - mean(d_all$Age)) / 10
d_all$group <- factor(
  d_all$group,
  levels = c("Control", "MCI", "AD")
)
d_all$Sex <- factor(
  d_all$Sex,
  levels = c("Female", "Male")
)
d_all$csf_status <- factor(
  d_all$csf_status,
  levels = c("Observed", "Missing")
)

fit_missingness_feature <- lm(
  feature_y ~ csf_status + group + Age10_all + Sex,
  data = d_all,
  na.action = na.fail
)

V_missingness_feature <- sandwich::vcovHC(
  fit_missingness_feature,
  type = "HC3"
)

if (!"csf_statusMissing" %in% names(coef(fit_missingness_feature))) {
  stop("CSF missingness coefficient is absent from adjusted feature model.")
}

b_miss <- coef(fit_missingness_feature)["csf_statusMissing"]
se_miss <- sqrt(V_missingness_feature[
  "csf_statusMissing", "csf_statusMissing"
])
z_miss <- b_miss / se_miss

missingness_feature_result <- data.frame(
  model = "Target_feature ~ CSF_missingness + diagnosis + age + sex",
  n = nobs(fit_missingness_feature),
  beta_missing_vs_observed = unname(b_miss),
  robust_SE_HC3 = unname(se_miss),
  CI95_lower = unname(b_miss - qnorm(0.975) * se_miss),
  CI95_upper = unname(b_miss + qnorm(0.975) * se_miss),
  P_HC3_normal = 2 * pnorm(abs(z_miss), lower.tail = FALSE),
  note = paste(
    "Exploratory association; target feature is available for all 212 samples.",
    "Adjustment for diagnosis, age and sex does not establish the missingness mechanism."
  ),
  stringsAsFactors = FALSE
)

write_csv(
  missingness_feature_result,
  file.path(
    OUT_DIR, "03_TARGET_FEATURE_MISSINGNESS_ASSOCIATION",
    "TARGET_FEATURE_ASSOCIATION_WITH_CSF_MISSINGNESS_HC3.csv"
  )
)

capture.output(
  summary(fit_missingness_feature),
  file = file.path(
    OUT_DIR, "03_TARGET_FEATURE_MISSINGNESS_ASSOCIATION",
    "TARGET_FEATURE_MISSINGNESS_MODEL_SUMMARY.txt"
  )
)

# ============================================================================
# 12. RESIDUAL AND HETEROSCEDASTICITY DIAGNOSTICS
# ============================================================================

cat("\nRunning residual and heteroscedasticity diagnostics...\n")

resid_primary <- residuals(fit_primary)
fitted_primary <- fitted(fit_primary)
model_matrix <- model.matrix(fit_primary)

# Breusch-Pagan-style score test using the non-intercept design matrix.
Z <- model_matrix[
  ,
  colnames(model_matrix) != "(Intercept)",
  drop = FALSE
]

bp_result <- tryCatch({
  zdf <- as.data.frame(Z)
  names(zdf) <- paste0("z", seq_len(ncol(zdf)))
  aux_data <- data.frame(
    residual_squared = resid_primary^2,
    zdf,
    check.names = FALSE
  )
  aux_fit <- lm(residual_squared ~ ., data = aux_data)
  bp_stat <- nrow(d_primary) * summary(aux_fit)$r.squared
  bp_df <- max(1L, qr(Z)$rank)
  data.frame(
    test = "Breusch-Pagan-style score test",
    statistic = bp_stat,
    df = bp_df,
    P_value = pchisq(bp_stat, df = bp_df, lower.tail = FALSE),
    stringsAsFactors = FALSE
  )
}, error = function(e) {
  data.frame(
    test = "Breusch-Pagan-style score test",
    statistic = NA_real_,
    df = NA_real_,
    P_value = NA_real_,
    stringsAsFactors = FALSE
  )
})

fligner_result <- tryCatch(
  fligner.test(
    resid_primary,
    as.factor(d_primary$group)
  ),
  error = function(e) NULL
)

fligner_row <- data.frame(
  test = "Fligner-Killeen residual dispersion across diagnosis",
  statistic = if (!is.null(fligner_result)) {
    unname(fligner_result$statistic)
  } else {
    NA_real_
  },
  df = if (!is.null(fligner_result)) {
    unname(fligner_result$parameter)
  } else {
    NA_real_
  },
  P_value = if (!is.null(fligner_result)) {
    fligner_result$p.value
  } else {
    NA_real_
  },
  stringsAsFactors = FALSE
)

write_csv(
  rbindlist(list(bp_result, fligner_row), fill = TRUE),
  file.path(
    OUT_DIR, "04_RESIDUAL_AND_HETEROSCEDASTICITY",
    "HETEROSCEDASTICITY_TESTS.csv"
  )
)

residual_summary <- rbindlist(
  lapply(c("Control", "MCI", "AD"), function(g) {
    z <- resid_primary[d_primary$group == g]
    ss <- summarize_numeric(z)
    data.frame(
      group = g,
      t(ss),
      stringsAsFactors = FALSE,
      check.names = FALSE
    )
  }),
  fill = TRUE
)

write_csv(
  residual_summary,
  file.path(
    OUT_DIR, "04_RESIDUAL_AND_HETEROSCEDASTICITY",
    "RESIDUAL_SUMMARY_BY_DIAGNOSIS.csv"
  )
)

residual_data <- data.frame(
  sample_id = d_primary$sample_id,
  group = d_primary$group,
  fitted = fitted_primary,
  residual = resid_primary,
  standardized_residual = rstandard(fit_primary),
  studentized_residual = rstudent(fit_primary),
  leverage = hatvalues(fit_primary),
  Cook_distance = cooks.distance(fit_primary),
  stringsAsFactors = FALSE
)

residual_data$is_key_control <- residual_data$sample_id %in% KEY_CONTROL_IDS

write_csv(
  residual_data,
  file.path(
    OUT_DIR, "04_RESIDUAL_AND_HETEROSCEDASTICITY",
    "TARGET_MODEL_RESIDUALS_ALL_198.csv"
  )
)

# ============================================================================
# 13. HUBER ROBUST REGRESSION
# ============================================================================

cat("\nFitting Huber M-estimation sensitivity model...\n")

huber_fit <- tryCatch(
  MASS::rlm(
    feature_y ~ marker_z * group + Age10 + Sex,
    data = d_primary,
    maxit = 200,
    scale.est = "MAD"
  ),
  error = function(e) e
)

huber_status <- "FAILED"

if (!inherits(huber_fit, "error")) {
  huber_status <- if (isTRUE(huber_fit$converged)) {
    "SUCCESS"
  } else {
    "NOT_CONVERGED"
  }
  huber_coef <- coef(huber_fit)

  required_huber <- c(
    "marker_z",
    "marker_z:groupMCI",
    "marker_z:groupAD"
  )

  if (!all(required_huber %in% names(huber_coef)) ||
      anyNA(huber_coef[required_huber])) {
    huber_status <- "FAILED_RANK_DEFICIENT"
  }
}

if (huber_status == "SUCCESS") {
  huber_weights <- list(
    Control_slope = c("marker_z" = 1),
    MCI_slope = c(
      "marker_z" = 1,
      "marker_z:groupMCI" = 1
    ),
    AD_slope = c(
      "marker_z" = 1,
      "marker_z:groupAD" = 1
    ),
    MCI_minus_Control = c("marker_z:groupMCI" = 1),
    AD_minus_Control = c("marker_z:groupAD" = 1),
    AD_minus_MCI = c(
      "marker_z:groupAD" = 1,
      "marker_z:groupMCI" = -1
    )
  )

  huber_contrasts <- rbindlist(
    lapply(names(huber_weights), function(nm) {
      L <- make_L(names(huber_coef), huber_weights[[nm]])
      data.frame(
        model = "Huber_M_estimation",
        contrast = nm,
        estimate = sum(L * huber_coef),
        inferential_P_value = NA_real_,
        inferential_CI = NA_character_,
        stringsAsFactors = FALSE
      )
    }),
    fill = TRUE
  )

  write_csv(
    huber_contrasts,
    file.path(
      OUT_DIR, "05_HUBER_ROBUST_REGRESSION",
      "HUBER_ROBUST_SLOPES_AND_CONTRASTS.csv"
    )
  )

  capture.output(
    summary(huber_fit),
    file = file.path(
      OUT_DIR, "05_HUBER_ROBUST_REGRESSION",
      "HUBER_MODEL_SUMMARY.txt"
    )
  )
} else {
  write_csv(
    data.frame(
      status = huber_status,
      message = if (inherits(huber_fit, "error")) {
        conditionMessage(huber_fit)
      } else if (identical(huber_status, "NOT_CONVERGED")) {
        "Huber M-estimation did not converge within the specified iteration limit."
      } else {
        "Huber model returned aliased coefficients."
      },
      stringsAsFactors = FALSE
    ),
    file.path(
      OUT_DIR, "05_HUBER_ROBUST_REGRESSION",
      "HUBER_MODEL_STATUS.csv"
    )
  )
  huber_contrasts <- data.frame()
}

# ============================================================================
# 14. PRE-SPECIFIED SENSITIVITY: OMIT THE THREE HIGH-INFLUENCE CONTROLS
#
# This is a sensitivity analysis only. The primary model always retains all
# 198 CSF-complete samples. No sample is removed from the primary analysis.
# ============================================================================

cat("\nFitting prespecified three-Control omission sensitivity model...\n")

d_exclude_key <- d_primary[
  !d_primary$sample_id %in% KEY_CONTROL_IDS,
  ,
  drop = FALSE
]

d_exclude_key$group <- factor(
  as.character(d_exclude_key$group),
  levels = c("Control", "MCI", "AD")
)
d_exclude_key$Sex <- factor(
  as.character(d_exclude_key$Sex),
  levels = c("Female", "Male")
)

fit_exclude_key <- lm(
  feature_y ~ marker_z * group + Age10 + Sex,
  data = d_exclude_key,
  na.action = na.fail
)

exclude_key_hc3 <- hc3_model_summary(
  fit_exclude_key,
  "Sensitivity_omit_Control_193_210_212_HC3"
)

write_csv(
  exclude_key_hc3$omnibus,
  file.path(
    OUT_DIR, "06_PRE_SPECIFIED_INFLUENCE_SENSITIVITY",
    "OMIT_THREE_CONTROL_HC3_OMNIBUS.csv"
  )
)

write_csv(
  exclude_key_hc3$contrasts,
  file.path(
    OUT_DIR, "06_PRE_SPECIFIED_INFLUENCE_SENSITIVITY",
    "OMIT_THREE_CONTROL_HC3_CONTRASTS.csv"
  )
)

write_csv(
  data.frame(
    model = "Sensitivity_omit_Control_193_210_212",
    n = nrow(d_exclude_key),
    n_Control = sum(d_exclude_key$group == "Control"),
    n_MCI = sum(d_exclude_key$group == "MCI"),
    n_AD = sum(d_exclude_key$group == "AD"),
    omitted_samples = paste(KEY_CONTROL_IDS, collapse = ";"),
    primary_analysis_changed = FALSE,
    interpretation = "Post-diagnostic sensitivity only; not a replacement primary model.",
    stringsAsFactors = FALSE
  ),
  file.path(
    OUT_DIR, "06_PRE_SPECIFIED_INFLUENCE_SENSITIVITY",
    "OMIT_THREE_CONTROL_SAMPLE_AUDIT.csv"
  )
)

# ============================================================================
# 15. MODEL COMPARISON TABLE
# ============================================================================

primary_contrasts <- primary_hc3$contrasts
primary_contrasts$model <- "Primary_198_HC3"

exclude_contrasts <- exclude_key_hc3$contrasts

model_comparison <- rbindlist(
  list(
    primary_contrasts[
      ,
      c(
        "model", "contrast", "estimate", "robust_SE_HC3",
        "CI95_lower", "CI95_upper", "P_HC3_normal"
      ),
      drop = FALSE
    ],
    exclude_contrasts[
      ,
      c(
        "model", "contrast", "estimate", "robust_SE_HC3",
        "CI95_lower", "CI95_upper", "P_HC3_normal"
      ),
      drop = FALSE
    ],
    if (nrow(huber_contrasts) > 0L) {
      data.frame(
        model = huber_contrasts$model,
        contrast = huber_contrasts$contrast,
        estimate = huber_contrasts$estimate,
        robust_SE_HC3 = NA_real_,
        CI95_lower = NA_real_,
        CI95_upper = NA_real_,
        P_HC3_normal = NA_real_,
        stringsAsFactors = FALSE
      )
    } else {
      data.frame()
    }
  ),
  fill = TRUE
)

write_csv(
  model_comparison,
  file.path(
    OUT_DIR, "06_PRE_SPECIFIED_INFLUENCE_SENSITIVITY",
    "PRIMARY_HC3_HUBER_AND_OMIT3_MODEL_COMPARISON.csv"
  )
)

# ============================================================================
# 16. FIGURES
# ============================================================================

cat("\nGenerating Stage 1.2.2 figures...\n")

# Figure A: CSF missingness distribution by diagnosis.
plot_missing <- as.data.frame(tab_diag)
names(plot_missing) <- c("Diagnosis", "CSF_status", "n")

p_missing <- ggplot(
  plot_missing,
  aes(x = Diagnosis, y = n, fill = CSF_status)
) +
  geom_col(position = "fill", width = 0.68) +
  scale_fill_manual(
    values = c(
      "Observed" = "#2878A5",
      "Missing" = "#B44B55"
    )
  ) +
  scale_y_continuous(labels = function(x) paste0(round(100 * x), "%")) +
  labs(
    title = "CSF Amyloid availability across diagnosis groups",
    subtitle = "Missingness is concentrated in the AD group",
    x = NULL,
    y = "Proportion of participants",
    fill = "CSF status"
  ) +
  theme_classic(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold"),
    legend.position = "top"
  )

save_plot_all(
  p_missing,
  file.path(OUT_DIR, "07_FIGURES", "Figure_Stage1_2_2A_CSF_Missingness"),
  width = 7.5,
  height = 5.5
)

# Figure B: target feature by CSF availability.
p_feature_missing <- ggplot(
  d_all,
  aes(x = csf_status, y = feature_y, fill = csf_status)
) +
  geom_boxplot(
    width = 0.55,
    alpha = 0.65,
    outlier.shape = NA
  ) +
  geom_jitter(
    aes(color = group),
    width = 0.13,
    alpha = 0.65,
    size = 1.7
  ) +
  scale_fill_manual(
    values = c(
      "Observed" = "#2878A5",
      "Missing" = "#B44B55"
    )
  ) +
  scale_color_manual(
    values = c(
      "Control" = "#2878A5",
      "MCI" = "#D69A36",
      "AD" = "#B44B55"
    )
  ) +
  labs(
    title = "Target feature intensity by CSF Amyloid availability",
    subtitle = paste0(TARGET_FEATURE, "; all 212 samples"),
    x = NULL,
    y = "Target feature intensity (log2 scale)",
    fill = "CSF status",
    color = "Diagnosis"
  ) +
  theme_classic(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold"),
    legend.position = "top"
  )

save_plot_all(
  p_feature_missing,
  file.path(OUT_DIR, "07_FIGURES", "Figure_Stage1_2_2B_Feature_By_Missingness"),
  width = 7.5,
  height = 5.5
)

# Figure C: marker-feature scatter with the three key Control samples labeled.
p_key <- ggplot(
  d_primary,
  aes(x = marker_z, y = feature_y, color = group)
) +
  geom_point(size = 2.0, alpha = 0.72) +
  geom_smooth(
    method = "lm",
    formula = y ~ x,
    se = TRUE,
    linewidth = 0.8
  ) +
  geom_point(
    data = key_meta,
    aes(x = marker_z, y = feature_y),
    inherit.aes = FALSE,
    shape = 21,
    fill = "#FFFFFF",
    color = "#111111",
    size = 4,
    stroke = 1.1
  ) +
  geom_text(
    data = key_meta,
    aes(x = marker_z, y = feature_y, label = sample_id),
    inherit.aes = FALSE,
    nudge_y = 0.08,
    color = "#111111",
    size = 3.7
  ) +
  scale_color_manual(
    values = c(
      "Control" = "#2878A5",
      "MCI" = "#D69A36",
      "AD" = "#B44B55"
    )
  ) +
  labs(
    title = "Target feature and CSF Amyloid: influential Control samples",
    subtitle = "Samples 193, 210 and 212 are highlighted; all remain in the primary model",
    x = "CSF Amyloid (log2-transformed, pooled z-score)",
    y = "Target feature intensity (log2 scale)",
    color = "Diagnosis"
  ) +
  theme_classic(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold"),
    legend.position = "top"
  )

save_plot_all(
  p_key,
  file.path(OUT_DIR, "07_FIGURES", "Figure_Stage1_2_2C_Key_Control_Influence"),
  width = 8.5,
  height = 6.2
)

# Figure D: residual versus fitted, with key samples labeled.
p_resid <- ggplot(
  residual_data,
  aes(x = fitted, y = studentized_residual, color = group)
) +
  geom_hline(yintercept = 0, color = "grey45", linewidth = 0.5) +
  geom_hline(
    yintercept = c(-2, 2),
    color = "grey65",
    linetype = 2,
    linewidth = 0.45
  ) +
  geom_point(size = 1.9, alpha = 0.72) +
  geom_text(
    data = residual_data[
      residual_data$sample_id %in% KEY_CONTROL_IDS,
      ,
      drop = FALSE
    ],
    aes(label = sample_id),
    size = 3.5,
    nudge_y = 0.15,
    color = "#111111"
  ) +
  scale_color_manual(
    values = c(
      "Control" = "#2878A5",
      "MCI" = "#D69A36",
      "AD" = "#B44B55"
    )
  ) +
  labs(
    title = "Residual diagnostics for the targeted interaction model",
    subtitle = "Three prespecified high-influence Control samples are labeled",
    x = "Fitted target-feature intensity",
    y = "Studentized residual",
    color = "Diagnosis"
  ) +
  theme_classic(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold"),
    legend.position = "top"
  )

save_plot_all(
  p_resid,
  file.path(OUT_DIR, "07_FIGURES", "Figure_Stage1_2_2D_Residual_Diagnostics"),
  width = 8.5,
  height = 6
)

# Figure E: primary, Huber and omit-three estimates for group differences.
plot_model <- model_comparison[
  contrast %in% c("MCI_minus_Control", "AD_minus_Control"),
  ,
  drop = FALSE
]
plot_model$model <- factor(
  plot_model$model,
  levels = c(
    "Primary_198_HC3",
    "Sensitivity_omit_Control_193_210_212_HC3",
    "Huber_M_estimation"
  )
)

p_model <- ggplot(
  plot_model,
  aes(
    x = estimate,
    y = model,
    color = model
  )
) +
  geom_vline(xintercept = 0, linetype = 2, color = "grey50") +
  geom_point(size = 2.8, position = position_dodge(width = 0.35)) +
  geom_errorbar(
    aes(xmin = CI95_lower, xmax = CI95_upper),
    width = 0.16,
    position = position_dodge(width = 0.35),
    na.rm = TRUE
  ) +
  facet_wrap(~ contrast, scales = "free_x") +
  scale_color_manual(
    values = c(
      "Primary_198_HC3" = "#2878A5",
      "Sensitivity_omit_Control_193_210_212_HC3" = "#B44B55",
      "Huber_M_estimation" = "#D69A36"
    )
  ) +
  labs(
    title = "Targeted interaction estimates across robustness specifications",
    subtitle = "Huber estimates are point estimates only; no inferential CI is assigned",
    x = "Slope difference",
    y = NULL,
    color = "Model"
  ) +
  theme_classic(base_size = 10.5) +
  theme(
    plot.title = element_text(face = "bold"),
    legend.position = "bottom",
    axis.text.y = element_text(size = 8.5)
  )

save_plot_all(
  p_model,
  file.path(OUT_DIR, "07_FIGURES", "Figure_Stage1_2_2E_Model_Comparison"),
  width = 10,
  height = 5.5
)

# ============================================================================
# 17. SAVE MODEL OBJECTS
# ============================================================================

saveRDS(
  list(
    target_feature = TARGET_FEATURE,
    target_marker = TARGET_MARKER_COLUMN,
    d_primary = d_primary,
    d_all = d_all,
    primary_lm = fit_primary,
    primary_hc3 = primary_hc3,
    huber_fit = if (huber_status == "SUCCESS") huber_fit else NULL,
    fit_missingness_feature = fit_missingness_feature,
    fit_exclude_key = fit_exclude_key,
    exclude_key_hc3 = exclude_key_hc3,
    frozen_influence = frozen_influence,
    frozen_loo = frozen_loo,
    recomputed_influence = recomputed_influence,
    marker_center = marker_center,
    marker_scale = marker_scale,
    age_center = age_center,
    key_control_ids = KEY_CONTROL_IDS,
    stage1_2_within_marker_fdr = STAGE1_2_WITHIN_MARKER_FDR,
    stage1_2_global_fdr = STAGE1_2_GLOBAL_FDR_4_MARKERS
  ),
  file = file.path(
    OUT_DIR, "09_MODELS",
    "STAGE1_2_2_MISSINGNESS_INFLUENCE_BIAS_OBJECTS.rds"
  )
)

# ============================================================================
# 18. FINAL REPORT
# ============================================================================

diag_n <- table(
  factor(meta$group, levels = c("Control", "MCI", "AD")),
  factor(
    ifelse(csf_missing, "Missing", "Observed"),
    levels = c("Observed", "Missing")
  )
)

cook_flag_n <- sum(recomputed_influence$Cook_flag_4_over_n)
leverage_flag_n <- sum(recomputed_influence$leverage_flag_2p_over_n)

top_cook <- recomputed_influence[
  order(-recomputed_influence$Cook_distance),
  ,
  drop = FALSE
][1:min(10, nrow(recomputed_influence)), ]

report <- c(
  "RESULTS 2 | STAGE 1.2.2",
  "DATA614 MISSINGNESS AND INFLUENCE BIAS ASSESSMENT",
  paste0("Completed: ", format(Sys.time())),
  "",
  "PRE-SPECIFIED TARGET",
  paste0("Feature: ", TARGET_FEATURE),
  paste0("m/z: ", TARGET_MZ),
  paste0("Retention time: ", TARGET_RT),
  paste0("Clinical marker: ", TARGET_MARKER_COLUMN),
  "",
  "FROZEN STAGE 1.2 DISCOVERY BOUNDARY",
  paste0("Within-marker FDR: ", STAGE1_2_WITHIN_MARKER_FDR),
  paste0("Global FDR across four markers: ", STAGE1_2_GLOBAL_FDR_4_MARKERS),
  "The global FDR remains unchanged.",
  "",
  "SAMPLE COUNTS",
  paste0("All samples: ", nrow(meta)),
  paste0("CSF complete: ", sum(!csf_missing)),
  paste0("CSF missing: ", sum(csf_missing)),
  paste0("Control missing: ", diag_n["Control", "Missing"]),
  paste0("MCI missing: ", diag_n["MCI", "Missing"]),
  paste0("AD missing: ", diag_n["AD", "Missing"]),
  "",
  "INFLUENCE AUDIT",
  paste0("Cook's distance > 4/n: ", cook_flag_n),
  paste0("Leverage > 2p/n: ", leverage_flag_n),
  paste0(
    "Top Cook sample: ",
    top_cook$sample_id[1],
    " (Cook's D = ",
    signif(top_cook$Cook_distance[1], 5),
    ")"
  ),
  paste0(
    "Prespecified key Control samples: ",
    paste(KEY_CONTROL_IDS, collapse = ", ")
  ),
  "",
  "CSF MISSINGNESS",
  paste0(
    "Diagnosis 3x2 Fisher P: ",
    if (!is.null(fisher_diag)) signif(fisher_diag$p.value, 5) else "NA"
  ),
  paste0(
    "AD vs non-AD Fisher P: ",
    if (!is.null(fisher_ad)) signif(fisher_ad$p.value, 5) else "NA"
  ),
  paste0(
    "Target feature missing-vs-observed adjusted HC3 P: ",
    signif(missingness_feature_result$P_HC3_normal, 5)
  ),
  "",
  "PRIMARY TARGET MODEL",
  paste0(
    "HC3 omnibus P: ",
    signif(primary_hc3$omnibus$HC3_omnibus_P, 5)
  ),
  paste0(
    "MCI-Control slope difference: ",
    signif(primary_hc3$contrasts$estimate[
      primary_hc3$contrasts$contrast == "MCI_minus_Control"
    ], 5)
  ),
  paste0(
    "AD-Control slope difference: ",
    signif(primary_hc3$contrasts$estimate[
      primary_hc3$contrasts$contrast == "AD_minus_Control"
    ], 5)
  ),
  "",
  "HUBER ROBUST REGRESSION",
  paste0("Huber model status: ", huber_status),
  "",
  "THREE-CONTROL OMISSION SENSITIVITY",
  paste0("Sensitivity sample size: ", nrow(d_exclude_key)),
  paste0(
    "HC3 omnibus P after omitting 193/210/212: ",
    signif(exclude_key_hc3$omnibus$HC3_omnibus_P, 5)
  ),
  "",
  "INTERPRETATION BOUNDARIES",
  "No samples were removed from the primary model.",
  "The three-Control omission is a sensitivity analysis only.",
  "The frozen Stage 1.2.1 LOO and influence files were imported, not recomputed.",
  "No 607-feature discovery models were refitted.",
  "No 198-sample LOO series or 2,000-replicate bootstrap was repeated.",
  "Missingness tests do not establish MCAR, MAR or MNAR.",
  "No adjusted missingness logistic model was fitted because there are only 14 events.",
  "The target remains an unidentified m/z-RT feature.",
  "No metabolite identity, NAD identity, pathway or causal mechanism is assigned.",
  "",
  "OUTPUT FOLDERS",
  "00_INPUT_AUDIT/",
  "01_KEY_CONTROL_SAMPLE_AUDIT/",
  "02_CSF_MISSINGNESS_AUDIT/",
  "03_TARGET_FEATURE_MISSINGNESS_ASSOCIATION/",
  "04_RESIDUAL_AND_HETEROSCEDASTICITY/",
  "05_HUBER_ROBUST_REGRESSION/",
  "06_PRE_SPECIFIED_INFLUENCE_SENSITIVITY/",
  "07_FIGURES/",
  "08_REPORT/",
  "09_MODELS/"
)

writeLines(
  report,
  file.path(OUT_DIR, "08_REPORT", "STAGE1_2_2_FINAL_REPORT.txt"),
  useBytes = TRUE
)

capture.output(
  sessionInfo(),
  file = file.path(OUT_DIR, "08_REPORT", "SESSION_INFO.txt")
)

cat("\nSTAGE 1.2.2 COMPLETED\n")
cat("Target: ", TARGET_FEATURE, "\n", sep = "")
cat("Output: ", OUT_DIR, "\n", sep = "")
cat("\nCSF missingness by diagnosis:\n")
print(diag_n)
cat("\nPrimary HC3 target model:\n")
print(primary_hc3$omnibus)
print(primary_hc3$contrasts)
cat("\nCSF missingness Fisher tests:\n")
print(rbindlist(fisher_rows, fill = TRUE))
cat("\nTarget feature association with CSF missingness:\n")
print(missingness_feature_result)
cat("\nHuber status: ", huber_status, "\n", sep = "")
cat("\nThree-Control omission HC3 model:\n")
print(exclude_key_hc3$omnibus)
print(exclude_key_hc3$contrasts)
cat("\nAll outputs saved to: ", OUT_DIR, "\n", sep = "")
