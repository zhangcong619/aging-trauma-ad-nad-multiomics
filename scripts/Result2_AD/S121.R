###############################################################################
# RESULTS 2 | STAGE 1.2.1
# DATA614 TARGETED INTERACTION VALIDATION
# Version 1.0.1
#
# PRE-SPECIFIED TARGET:
#   Feature ID: 798.6596_8.208514
#   m/z: 798.6596
#   Retention time: 8.208514
#   Clinical marker: CSF Amyloid (pg/mL), log2 transformed and standardized
#
# PURPOSE:
#   Targeted within-cohort robustness assessment of the Stage 1.2 interaction.
#   This is NOT independent external validation.
#
# NEW ANALYSES:
#   1. Reconstruct the exact 198-sample complete-case analysis set.
#   2. Refit only the pre-specified target feature using HC3 robust covariance.
#   3. Estimate group-specific slopes and all pairwise slope differences.
#   4. Stratified bootstrap percentile CIs, preserving diagnosis-group sizes.
#   5. Leave-one-out influence analysis and Cook's-distance audit.
#   6. Sample 72 exclusion comparison.
#   7. APOE4 audit and same-sample comparison:
#        a. APOE4-complete subset, unadjusted
#        b. Same subset, APOE4-adjusted
#   8. CSF missingness and APOE4 distribution audits.
#   9. Compare targeted estimates with the frozen Stage 1.2 limma outputs.
#
# IMPORTANT INFERENCE BOUNDARIES:
#   - Stage 1.2 discovery FDR within CSF Amyloid = 0.0252.
#   - Stage 1.2 global FDR across four markers = 0.1009.
#   - Target selection occurred in the same DATA614 cohort.
#   - HC3/bootstrap/LOO are robustness analyses, not independent replication.
#   - The 607 matrix columns are unresolved m/z-RT features, not identified
#     metabolites. No chemical identity or pathway claim is made here.
#
# INPUT:
#   @AD8_ROOT@/Data_Organized_By_Dataset_20261110_v2/AD_processed_DATA614/
#   @AD8_ROOT@/Result2_AD_Global_Metabolic_Remodeling/
#       Stage1_2_DATA614_Clinical_Pathology_Association/
#
# OUTPUT:
#   @AD8_ROOT@/Result2_AD_Global_Metabolic_Remodeling/
#       Stage1_2_1_DATA614_Targeted_Interaction_Validation/
#
# ASCII-only script for reliable Windows RStudio source().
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

STAGE1_2_DIR <- file.path(
  RESULT_ROOT,
  "Stage1_2_DATA614_Clinical_Pathology_Association"
)

OUT_DIR <- file.path(
  RESULT_ROOT,
  "Stage1_2_1_DATA614_Targeted_Interaction_Validation"
)

PREFIX <- "AD_processed_DATA614"

TARGET_FEATURE <- "798.6596_8.208514"
TARGET_MZ <- 798.6596
TARGET_RT <- 8.208514
TARGET_MARKER_COLUMN <- "CSF Amyloid (pg/mL)"

BOOTSTRAP_REPLICATES <- 2000L
RANDOM_SEED <- 20261111L

set.seed(RANDOM_SEED)

# Stage 1.2 reference files.
STAGE1_2_PRIMARY_INTERACTION <- file.path(
  STAGE1_2_DIR,
  "02_DIAGNOSIS_INTERACTION",
  "CSF_Amyloid",
  "CSF_Amyloid_INTERACTION_OMNIBUS_ALL_FEATURES.csv"
)

STAGE1_2_PRIMARY_SLOPES <- file.path(
  STAGE1_2_DIR,
  "02_DIAGNOSIS_INTERACTION",
  "CSF_Amyloid",
  "CSF_Amyloid_GROUP_SLOPES_AND_SLOPE_DIFFERENCES.csv"
)

STAGE1_2_SAMPLE72_INTERACTION <- file.path(
  STAGE1_2_DIR,
  "03_SAMPLE72_SENSITIVITY",
  "CSF_Amyloid",
  "CSF_Amyloid_INTERACTION_OMNIBUS_ALL_FEATURES.csv"
)

STAGE1_2_APOE4_INTERACTION <- file.path(
  STAGE1_2_DIR,
  "04_APOE4_SENSITIVITY",
  "CSF_Amyloid",
  "CSF_Amyloid_INTERACTION_OMNIBUS_ALL_FEATURES.csv"
)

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

# ============================================================================
# 3. OUTPUT FOLDERS
# ============================================================================

SUBDIRS <- c(
  "00_INPUT_AUDIT",
  "01_HC3_TARGET_MODEL",
  "02_BOOTSTRAP",
  "03_INFLUENCE_LOO",
  "04_SAMPLE72_SENSITIVITY",
  "05_APOE4_AUDIT",
  "06_MISSINGNESS_AUDIT",
  "07_FIGURES",
  "08_TABLES",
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

normalize_apoe4_strict <- function(x) {
  # The Stage 0 dictionary documents exactly two non-missing values:
  # Yes and No. Do not infer allele dosage from undocumented encodings.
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

  meta$sample_id <- as.character(meta$sample_id)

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
    stop("Primary feature matrix contains non-finite values.")
  }

  list(X = X, meta = meta)
}

make_model_data <- function(X, meta, include_apoe4 = FALSE) {
  if (!TARGET_FEATURE %in% colnames(X)) {
    stop(
      "Target feature is absent from the frozen primary matrix: ",
      TARGET_FEATURE
    )
  }

  marker_raw <- suppressWarnings(
    as.numeric(meta[[TARGET_MARKER_COLUMN]])
  )

  if (any(marker_raw[is.finite(marker_raw)] <= 0)) {
    stop("CSF Amyloid has non-positive observed values; log2 is invalid.")
  }

  marker_log2 <- rep(NA_real_, length(marker_raw))
  ok_marker <- is.finite(marker_raw)
  marker_log2[ok_marker] <- log2(marker_raw[ok_marker])

  keep <- ok_marker &
    is.finite(meta$Age) &
    !is.na(meta$Sex) &
    !is.na(meta$group)

  d <- meta[keep, , drop = FALSE]
  d$marker_log2 <- marker_log2[keep]

  # Freeze the marker scaling from the primary 198-sample complete-case set.
  # Sensitivity subsets and bootstrap replicates use the same scaling.
  d$marker_z <- as.numeric(
    (d$marker_log2 - marker_center) / marker_scale
  )

  d$Age10 <- (d$Age - age_center) / 10
  d$group <- factor(
    d$group,
    levels = c("Control", "MCI", "AD")
  )
  d$Sex <- factor(
    d$Sex,
    levels = c("Female", "Male")
  )

  d$feature_y <- as.numeric(
    X[d$sample_id, TARGET_FEATURE]
  )

  if (include_apoe4) {
    d$APOE4_factor <- factor(
      normalize_apoe4_strict(d$APOE4),
      levels = c("No", "Yes")
    )
    d <- d[!is.na(d$APOE4_factor), , drop = FALSE]
  }

  d
}

fit_candidate_lm <- function(d, include_apoe4 = FALSE) {
  if (include_apoe4) {
    fit <- lm(
      feature_y ~ marker_z * group + Age10 + Sex + APOE4_factor,
      data = d,
      na.action = na.fail
    )
  } else {
    fit <- lm(
      feature_y ~ marker_z * group + Age10 + Sex,
      data = d,
      na.action = na.fail
    )
  }

  if (anyNA(coef(fit))) {
    stop("Model is rank deficient; at least one coefficient is aliased.")
  }

  fit
}

make_L <- function(coef_names, weights) {
  L <- setNames(rep(0, length(coef_names)), coef_names)
  for (nm in names(weights)) {
    if (!nm %in% coef_names) {
      stop("Required model coefficient not found: ", nm)
    }
    L[nm] <- weights[[nm]]
  }
  L
}

robust_contrast <- function(fit, V, weights, label) {
  b <- coef(fit)
  L <- make_L(names(b), weights)

  estimate <- sum(L * b)
  variance <- as.numeric(t(L) %*% V %*% L)
  se <- sqrt(max(variance, 0))

  if (!is.finite(se) || se <= 0) {
    return(data.frame(
      contrast = label,
      estimate = estimate,
      robust_SE_HC3 = NA_real_,
      CI95_lower = NA_real_,
      CI95_upper = NA_real_,
      P_HC3_normal = NA_real_,
      stringsAsFactors = FALSE
    ))
  }

  z <- estimate / se

  data.frame(
    contrast = label,
    estimate = estimate,
    robust_SE_HC3 = se,
    CI95_lower = estimate - qnorm(0.975) * se,
    CI95_upper = estimate + qnorm(0.975) * se,
    P_HC3_normal = 2 * pnorm(abs(z), lower.tail = FALSE),
    stringsAsFactors = FALSE
  )
}

extract_hc3 <- function(d, include_apoe4 = FALSE, label = "Primary") {
  fit <- fit_candidate_lm(d, include_apoe4)
  V <- sandwich::vcovHC(fit, type = "HC3")

  b <- coef(fit)
  int_terms <- c("marker_z:groupMCI", "marker_z:groupAD")

  if (!all(int_terms %in% names(b))) {
    stop(
      "Expected interaction coefficients are missing: ",
      paste(setdiff(int_terms, names(b)), collapse = ", ")
    )
  }

  b_int <- b[int_terms]
  V_int <- V[int_terms, int_terms, drop = FALSE]

  W <- as.numeric(
    t(b_int) %*% solve(V_int, b_int)
  )
  p_omnibus <- pchisq(W, df = 2, lower.tail = FALSE)

  contrasts <- list(
    Control_slope = c("marker_z" = 1),
    MCI_slope = c(
      "marker_z" = 1,
      "marker_z:groupMCI" = 1
    ),
    AD_slope = c(
      "marker_z" = 1,
      "marker_z:groupAD" = 1
    ),
    MCI_minus_Control = c(
      "marker_z:groupMCI" = 1
    ),
    AD_minus_Control = c(
      "marker_z:groupAD" = 1
    ),
    AD_minus_MCI = c(
      "marker_z:groupAD" = 1,
      "marker_z:groupMCI" = -1
    )
  )

  contrast_table <- rbindlist(
    lapply(names(contrasts), function(nm) {
      robust_contrast(fit, V, contrasts[[nm]], nm)
    }),
    fill = TRUE
  )

  group_counts <- table(
    factor(d$group, levels = c("Control", "MCI", "AD"))
  )

  omnibus <- data.frame(
    analysis = label,
    feature_id = TARGET_FEATURE,
    n_total = nrow(d),
    n_Control = unname(group_counts["Control"]),
    n_MCI = unname(group_counts["MCI"]),
    n_AD = unname(group_counts["AD"]),
    HC3_Wald_chisq_2df = W,
    HC3_omnibus_P = p_omnibus,
    residual_df = df.residual(fit),
    APOE4_adjusted = include_apoe4,
    stringsAsFactors = FALSE
  )

  list(
    fit = fit,
    V = V,
    omnibus = omnibus,
    contrasts = contrast_table,
    data = d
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
# 5. LOAD AND VERIFY INPUTS
# ============================================================================

cat("\nRESULTS 2 | STAGE 1.2.1 TARGETED INTERACTION VALIDATION\n")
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

if (!file.exists(primary_file) ||
    !file.exists(sample_map_file) ||
    !file.exists(sample_mask_file)) {
  stop("One or more DATA614 primary input files are missing.")
}

X <- as.matrix(readRDS(primary_file))
storage.mode(X) <- "numeric"

meta <- read_csv_safe(sample_map_file)
sample_mask <- read_csv_safe(sample_mask_file)

required_columns <- c(
  "sample_id", "Diagnostic", "Sex", "Age",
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

if (anyNA(meta$Age) || any(!is.finite(meta$Age))) {
  stop("Age must be complete and finite.")
}

if ("subject_key_verified" %in% names(meta)) {
  verified <- as.logical(meta$subject_key_verified)
  if (anyNA(verified) || !all(verified)) {
    stop("Subject-key verification failed.")
  }
}

aligned <- align_matrix_metadata(X, meta)
X <- aligned$X
meta <- aligned$meta

if (!TARGET_FEATURE %in% colnames(X)) {
  stop("Target feature not found in matrix: ", TARGET_FEATURE)
}

# Check the sample mask without excluding warning-only observations.
if (all(c("sample_id", "primary_keep", "is_technical_QC") %in%
        names(sample_mask))) {
  sample_mask$sample_id <- as.character(sample_mask$sample_id)
  mask <- sample_mask[
    match(rownames(X), sample_mask$sample_id),
    ,
    drop = FALSE
  ]

  if (anyNA(mask$sample_id) ||
      any(!as.logical(mask$primary_keep)) ||
      any(as.logical(mask$is_technical_QC))) {
    stop("Primary matrix conflicts with sample_mask.")
  }
}

# Candidate must be observed and non-constant.
target_all <- as.numeric(X[, TARGET_FEATURE])
if (any(!is.finite(target_all))) {
  stop("Target feature contains non-finite values.")
}
if (sd(target_all) <= 0) {
  stop("Target feature has zero variance.")
}

# Verify that the Stage 1.2 reference files exist.
required_refs <- c(
  STAGE1_2_PRIMARY_INTERACTION,
  STAGE1_2_PRIMARY_SLOPES,
  STAGE1_2_SAMPLE72_INTERACTION,
  STAGE1_2_APOE4_INTERACTION
)
missing_refs <- required_refs[!file.exists(required_refs)]
if (length(missing_refs) > 0L) {
  stop(
    "Required Stage 1.2 reference output(s) missing:\n",
    paste(missing_refs, collapse = "\n")
  )
}

ref_interaction <- read_csv_safe(STAGE1_2_PRIMARY_INTERACTION)
ref_slopes <- read_csv_safe(STAGE1_2_PRIMARY_SLOPES)
ref_sample72 <- read_csv_safe(STAGE1_2_SAMPLE72_INTERACTION)
ref_apoe4 <- read_csv_safe(STAGE1_2_APOE4_INTERACTION)

# Freeze scaling from the 198 primary CSF complete cases.
marker_raw_all <- suppressWarnings(
  as.numeric(meta[[TARGET_MARKER_COLUMN]])
)
marker_log2_all <- rep(NA_real_, length(marker_raw_all))
ok_marker_all <- is.finite(marker_raw_all)

if (any(marker_raw_all[ok_marker_all] <= 0)) {
  stop("Non-positive CSF Amyloid values detected.")
}

marker_log2_all[ok_marker_all] <- log2(marker_raw_all[ok_marker_all])
primary_keep <- ok_marker_all &
  is.finite(meta$Age) &
  !is.na(meta$Sex) &
  !is.na(meta$group)

marker_center <- mean(marker_log2_all[primary_keep])
marker_scale <- sd(marker_log2_all[primary_keep])
age_center <- mean(meta$Age[primary_keep])

if (!is.finite(marker_scale) || marker_scale <= 0) {
  stop("Invalid CSF Amyloid scaling parameter.")
}

# Build the 198-sample primary analysis set.
d_primary <- make_model_data(X, meta, include_apoe4 = FALSE)

if (nrow(d_primary) != 198L) {
  warning(
    "Expected 198 CSF complete cases; observed ",
    nrow(d_primary), ". Review missingness audit."
  )
}

expected_n <- c(Control = 20L, MCI = 87L, AD = 91L)
observed_n <- table(
  factor(d_primary$group, levels = names(expected_n))
)

if (!identical(as.integer(observed_n), as.integer(expected_n))) {
  warning("Diagnosis-specific CSF complete-case counts differ from 20/87/91.")
}

cat(
  "Primary target analysis set: ", nrow(d_primary),
  " samples; groups Control/MCI/AD = ",
  paste(as.integer(observed_n), collapse = "/"), "\n",
  sep = ""
)

# ============================================================================
# 6. INPUT AND TARGET AUDIT
# ============================================================================

feature_parts <- strsplit(TARGET_FEATURE, "_", fixed = TRUE)[[1]]
if (length(feature_parts) != 2L) {
  stop("Target feature ID does not match m/z_RT naming convention.")
}

parsed_mz <- suppressWarnings(as.numeric(feature_parts[1]))
parsed_rt <- suppressWarnings(as.numeric(feature_parts[2]))

if (!isTRUE(all.equal(parsed_mz, TARGET_MZ, tolerance = 1e-8)) ||
    !isTRUE(all.equal(parsed_rt, TARGET_RT, tolerance = 1e-8))) {
  stop("Parsed m/z or RT does not match the pre-specified target.")
}

target_summary <- rbindlist(
  lapply(c("Control", "MCI", "AD"), function(g) {
    z <- d_primary$feature_y[d_primary$group == g]
    data.frame(
      group = g,
      n = length(z),
      feature_mean_log2 = mean(z),
      feature_sd = sd(z),
      feature_median_log2 = median(z),
      feature_q1 = unname(quantile(z, 0.25)),
      feature_q3 = unname(quantile(z, 0.75)),
      stringsAsFactors = FALSE
    )
  }),
  fill = TRUE
)

write_csv(
  data.frame(
    target_feature = TARGET_FEATURE,
    m_z = parsed_mz,
    retention_time = parsed_rt,
    marker = TARGET_MARKER_COLUMN,
    n_primary = nrow(d_primary),
    marker_log2_center = marker_center,
    marker_log2_sd = marker_scale,
    age_center = age_center,
    matrix_scale = "log2(source_matrix); no additional transform",
    identity_status = "Unidentified m/z-RT feature",
    stringsAsFactors = FALSE
  ),
  file.path(OUT_DIR, "00_INPUT_AUDIT", "TARGET_AND_SCALING_AUDIT.csv")
)

write_csv(
  target_summary,
  file.path(OUT_DIR, "00_INPUT_AUDIT", "TARGET_FEATURE_SUMMARY_BY_GROUP.csv")
)

write_csv(
  d_primary[
    ,
    c(
      "sample_id", "group", "Age", "Sex",
      "marker_log2", "marker_z", "feature_y"
    ),
    drop = FALSE
  ],
  file.path(OUT_DIR, "00_INPUT_AUDIT", "TARGET_COMPLETE_CASE_SAMPLE_RECORD.csv")
)

# ============================================================================
# 7. PRIMARY TARGET MODEL WITH HC3 ROBUST COVARIANCE
# ============================================================================

cat("\nFitting pre-specified target model with HC3 covariance...\n")

primary_hc3 <- extract_hc3(
  d_primary,
  include_apoe4 = FALSE,
  label = "Primary_198_complete_cases_HC3"
)

write_csv(
  primary_hc3$omnibus,
  file.path(OUT_DIR, "01_HC3_TARGET_MODEL", "TARGET_HC3_OMNIBUS.csv")
)

write_csv(
  primary_hc3$contrasts,
  file.path(OUT_DIR, "01_HC3_TARGET_MODEL", "TARGET_HC3_SLOPES_AND_CONTRASTS.csv")
)

capture.output(
  summary(primary_hc3$fit),
  file = file.path(OUT_DIR, "01_HC3_TARGET_MODEL", "TARGET_OLS_MODEL_SUMMARY.txt")
)

capture.output(
  primary_hc3$V,
  file = file.path(OUT_DIR, "01_HC3_TARGET_MODEL", "TARGET_HC3_COVARIANCE.txt")
)

# ============================================================================
# 8. COMPARE WITH FROZEN STAGE 1.2 RESULTS
# ============================================================================

ref_primary_feature <- ref_interaction[
  as.character(ref_interaction$feature_id) == TARGET_FEATURE,
  ,
  drop = FALSE
]

ref_primary_slopes <- ref_slopes[
  as.character(ref_slopes$feature_id) == TARGET_FEATURE,
  ,
  drop = FALSE
]

ref_sample72_feature <- ref_sample72[
  as.character(ref_sample72$feature_id) == TARGET_FEATURE,
  ,
  drop = FALSE
]

ref_apoe4_feature <- ref_apoe4[
  as.character(ref_apoe4$feature_id) == TARGET_FEATURE,
  ,
  drop = FALSE
]

if (nrow(ref_primary_feature) != 1L) {
  stop("Expected exactly one target row in Stage 1.2 primary interaction table.")
}

comparison_rows <- list()

comparison_rows[[1]] <- data.frame(
  analysis = "Stage1_2_limma_primary",
  n = ref_primary_feature$n_total,
  interaction_beta_MCI_vs_Control =
    ref_primary_feature$interaction_beta_MCI_vs_Control,
  interaction_beta_AD_vs_Control =
    ref_primary_feature$interaction_beta_AD_vs_Control,
  interaction_P = ref_primary_feature$P.Value,
  interaction_FDR_within_marker = ref_primary_feature$FDR_within_marker,
  stringsAsFactors = FALSE
)

comparison_rows[[2]] <- data.frame(
  analysis = "Stage1_2_1_HC3_primary",
  n = nrow(d_primary),
  interaction_beta_MCI_vs_Control =
    primary_hc3$contrasts$estimate[
      primary_hc3$contrasts$contrast == "MCI_minus_Control"
    ],
  interaction_beta_AD_vs_Control =
    primary_hc3$contrasts$estimate[
      primary_hc3$contrasts$contrast == "AD_minus_Control"
    ],
  interaction_P = primary_hc3$omnibus$HC3_omnibus_P,
  interaction_FDR_within_marker = NA_real_,
  stringsAsFactors = FALSE
)

if (nrow(ref_sample72_feature) == 1L) {
  comparison_rows[[3]] <- data.frame(
    analysis = "Stage1_2_limma_exclude_Sample72",
    n = ref_sample72_feature$n_total,
    interaction_beta_MCI_vs_Control =
      ref_sample72_feature$interaction_beta_MCI_vs_Control,
    interaction_beta_AD_vs_Control =
      ref_sample72_feature$interaction_beta_AD_vs_Control,
    interaction_P = ref_sample72_feature$P.Value,
    interaction_FDR_within_marker = ref_sample72_feature$FDR_within_marker,
    stringsAsFactors = FALSE
  )
}

if (nrow(ref_apoe4_feature) == 1L) {
  comparison_rows[[4]] <- data.frame(
    analysis = "Stage1_2_limma_APOE4_adjusted",
    n = ref_apoe4_feature$n_total,
    interaction_beta_MCI_vs_Control =
      ref_apoe4_feature$interaction_beta_MCI_vs_Control,
    interaction_beta_AD_vs_Control =
      ref_apoe4_feature$interaction_beta_AD_vs_Control,
    interaction_P = ref_apoe4_feature$P.Value,
    interaction_FDR_within_marker = ref_apoe4_feature$FDR_within_marker,
    stringsAsFactors = FALSE
  )
}

write_csv(
  rbindlist(comparison_rows, fill = TRUE),
  file.path(OUT_DIR, "08_TABLES", "STAGE1_2_REFERENCE_COMPARISON.csv")
)

# ============================================================================
# 9. STRATIFIED BOOTSTRAP PERCENTILE CONFIDENCE INTERVALS
#
# Resample participants with replacement within each diagnosis group.
# Group sample sizes are held fixed. Marker scaling remains frozen at the
# original 198 complete-case values.
# ============================================================================
cat("\nRunning stratified bootstrap: ",
    BOOTSTRAP_REPLICATES, " replicates...\n", sep = "")

bootstrap_contrasts <- c(
  "Control_slope",
  "MCI_slope",
  "AD_slope",
  "MCI_minus_Control",
  "AD_minus_Control",
  "AD_minus_MCI"
)

bootstrap_weights <- list(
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

group_indices <- split(
  seq_len(nrow(d_primary)),
  d_primary$group,
  drop = TRUE
)

boot_matrix <- matrix(
  NA_real_,
  nrow = BOOTSTRAP_REPLICATES,
  ncol = length(bootstrap_contrasts),
  dimnames = list(NULL, bootstrap_contrasts)
)

for (b in seq_len(BOOTSTRAP_REPLICATES)) {
  idx <- unlist(
    lapply(group_indices, function(ii) {
      sample(ii, length(ii), replace = TRUE)
    }),
    use.names = FALSE
  )

  db <- d_primary[idx, , drop = FALSE]
  db$group <- factor(
    as.character(db$group),
    levels = c("Control", "MCI", "AD")
  )
  db$Sex <- factor(
    as.character(db$Sex),
    levels = c("Female", "Male")
  )

  fit_b <- tryCatch(
    lm(
      feature_y ~ marker_z * group + Age10 + Sex,
      data = db,
      na.action = na.fail
    ),
    error = function(e) NULL
  )

  if (is.null(fit_b)) next

  cb <- coef(fit_b)
  required_b <- c(
    "marker_z",
    "marker_z:groupMCI",
    "marker_z:groupAD"
  )

  if (!all(required_b %in% names(cb)) ||
      anyNA(cb[required_b])) {
    next
  }

  for (nm in bootstrap_contrasts) {
    L <- make_L(names(cb), bootstrap_weights[[nm]])
    boot_matrix[b, nm] <- sum(L * cb)
  }
}

boot_valid <- complete.cases(boot_matrix)
boot_valid_n <- sum(boot_valid)

if (boot_valid_n < 0.8 * BOOTSTRAP_REPLICATES) {
  warning(
    "Fewer than 80% of bootstrap replicates were valid: ",
    boot_valid_n, "/", BOOTSTRAP_REPLICATES
  )
}

boot_long <- as.data.frame(boot_matrix)
boot_long$replicate <- seq_len(nrow(boot_long))

write_csv(
  boot_long,
  file.path(OUT_DIR, "02_BOOTSTRAP", "STRATIFIED_BOOTSTRAP_ALL_REPLICATES.csv")
)

bootstrap_summary <- rbindlist(
  lapply(bootstrap_contrasts, function(nm) {
    z <- boot_matrix[, nm]
    z <- z[is.finite(z)]

    data.frame(
      contrast = nm,
      n_valid = length(z),
      bootstrap_median = if (length(z)) median(z) else NA_real_,
      percentile_CI95_lower =
        if (length(z)) unname(quantile(z, 0.025)) else NA_real_,
      percentile_CI95_upper =
        if (length(z)) unname(quantile(z, 0.975)) else NA_real_,
      stringsAsFactors = FALSE
    )
  }),
  fill = TRUE
)

write_csv(
  bootstrap_summary,
  file.path(OUT_DIR, "02_BOOTSTRAP", "STRATIFIED_BOOTSTRAP_CI_SUMMARY.csv")
)

write_csv(
  data.frame(
    requested_replicates = BOOTSTRAP_REPLICATES,
    valid_complete_replicates = boot_valid_n,
    invalid_replicates = BOOTSTRAP_REPLICATES - boot_valid_n,
    seed = RANDOM_SEED,
    resampling = "Stratified within Control/MCI/AD; group sizes preserved",
    interval = "Percentile 95% CI",
    stringsAsFactors = FALSE
  ),
  file.path(OUT_DIR, "02_BOOTSTRAP", "BOOTSTRAP_DIAGNOSTICS.csv")
)

# ============================================================================
# 10. LEAVE-ONE-OUT AND INFLUENCE ANALYSIS
# ============================================================================

cat("\nRunning leave-one-out influence analysis...\n")

fit_full <- primary_hc3$fit
n_primary <- nrow(d_primary)
p_model <- length(coef(fit_full))

cooks <- cooks.distance(fit_full)
leverage <- hatvalues(fit_full)
dfb <- dfbetas(fit_full)

influence_table <- data.frame(
  sample_id = d_primary$sample_id,
  group = d_primary$group,
  Cook_distance = as.numeric(cooks),
  leverage = as.numeric(leverage),
  Cook_flag_4_over_n = as.numeric(cooks) > 4 / n_primary,
  leverage_flag_2p_over_n = as.numeric(leverage) > 2 * p_model / n_primary,
  stringsAsFactors = FALSE
)

write_csv(
  influence_table[order(-influence_table$Cook_distance), ],
  file.path(OUT_DIR, "03_INFLUENCE_LOO", "INFLUENCE_DIAGNOSTICS_ALL_SAMPLES.csv")
)

loo_parameters <- c(
  "Control_slope",
  "MCI_slope",
  "AD_slope",
  "MCI_minus_Control",
  "AD_minus_Control",
  "AD_minus_MCI"
)

loo_weights <- bootstrap_weights

loo_full_estimates <- vapply(
  loo_parameters,
  function(nm) {
    b <- coef(fit_full)
    L <- make_L(names(b), loo_weights[[nm]])
    sum(L * b)
  },
  numeric(1)
)

loo_matrix <- matrix(
  NA_real_,
  nrow = n_primary,
  ncol = length(loo_parameters),
  dimnames = list(d_primary$sample_id, loo_parameters)
)

for (i in seq_len(n_primary)) {
  di <- d_primary[-i, , drop = FALSE]
  di$group <- factor(
    as.character(di$group),
    levels = c("Control", "MCI", "AD")
  )
  di$Sex <- factor(
    as.character(di$Sex),
    levels = c("Female", "Male")
  )

  fi <- tryCatch(
    lm(
      feature_y ~ marker_z * group + Age10 + Sex,
      data = di,
      na.action = na.fail
    ),
    error = function(e) NULL
  )

  if (is.null(fi)) next

  bi <- coef(fi)
  required_i <- c(
    "marker_z",
    "marker_z:groupMCI",
    "marker_z:groupAD"
  )

  if (!all(required_i %in% names(bi)) ||
      anyNA(bi[required_i])) {
    next
  }

  for (nm in loo_parameters) {
    L <- make_L(names(bi), loo_weights[[nm]])
    loo_matrix[i, nm] <- sum(L * bi)
  }
}

loo_df <- as.data.frame(loo_matrix)
loo_df$omitted_sample_id <- rownames(loo_matrix)

write_csv(
  loo_df,
  file.path(OUT_DIR, "03_INFLUENCE_LOO", "LEAVE_ONE_OUT_ESTIMATES.csv")
)

loo_summary <- rbindlist(
  lapply(loo_parameters, function(nm) {
    z <- loo_matrix[, nm]
    z <- z[is.finite(z)]
    delta <- z - loo_full_estimates[nm]

    worst_idx <- which.max(abs(delta))
    data.frame(
      contrast = nm,
      full_sample_estimate = unname(loo_full_estimates[nm]),
      n_valid_LOO = length(z),
      LOO_min = if (length(z)) min(z) else NA_real_,
      LOO_max = if (length(z)) max(z) else NA_real_,
      max_absolute_change = if (length(delta)) max(abs(delta)) else NA_real_,
      most_influential_omitted_sample =
        if (length(worst_idx)) rownames(loo_matrix)[worst_idx] else NA_character_,
      stringsAsFactors = FALSE
    )
  }),
  fill = TRUE
)

write_csv(
  loo_summary,
  file.path(OUT_DIR, "03_INFLUENCE_LOO", "LEAVE_ONE_OUT_SUMMARY.csv")
)

# ============================================================================
# 11. SAMPLE 72 TARGETED SENSITIVITY
# ============================================================================

cat("\nChecking Sample 72 sensitivity...\n")

sample72_present <- "72" %in% d_primary$sample_id

if (sample72_present) {
  d_no72 <- d_primary[
    d_primary$sample_id != "72",
    ,
    drop = FALSE
  ]

  sample72_hc3 <- extract_hc3(
    d_no72,
    include_apoe4 = FALSE,
    label = "Exclude_Sample72_HC3"
  )

  write_csv(
    sample72_hc3$omnibus,
    file.path(
      OUT_DIR, "04_SAMPLE72_SENSITIVITY",
      "SAMPLE72_EXCLUDED_HC3_OMNIBUS.csv"
    )
  )

  write_csv(
    sample72_hc3$contrasts,
    file.path(
      OUT_DIR, "04_SAMPLE72_SENSITIVITY",
      "SAMPLE72_EXCLUDED_HC3_CONTRASTS.csv"
    )
  )

  sample72_comparison <- merge(
    transform(
      primary_hc3$contrasts,
      estimate_primary = estimate
    )[, c("contrast", "estimate_primary",
          "robust_SE_HC3", "CI95_lower", "CI95_upper",
          "P_HC3_normal")],
    transform(
      sample72_hc3$contrasts,
      estimate_exclude72 = estimate
    )[, c("contrast", "estimate_exclude72",
          "robust_SE_HC3", "CI95_lower", "CI95_upper",
          "P_HC3_normal")],
    by = "contrast",
    suffixes = c("_primary", "_exclude72")
  )

  sample72_comparison$delta_estimate <-
    sample72_comparison$estimate_exclude72 -
    sample72_comparison$estimate_primary

  write_csv(
    sample72_comparison,
    file.path(
      OUT_DIR, "04_SAMPLE72_SENSITIVITY",
      "SAMPLE72_HC3_EFFECT_COMPARISON.csv"
    )
  )
} else {
  write_csv(
    data.frame(
      sample72_present_in_primary_complete_cases = FALSE,
      note = "Sample 72 was not in the CSF Amyloid complete-case analysis set."
    ),
    file.path(
      OUT_DIR, "04_SAMPLE72_SENSITIVITY",
      "SAMPLE72_SENSITIVITY_STATUS.csv"
    )
  )
}

# ============================================================================
# 12. APOE4 AUDIT AND SAME-SAMPLE COMPARISON
# ============================================================================

cat("\nAuditing APOE4 and fitting same-sample sensitivity models...\n")

meta$APOE4_normalized <- normalize_apoe4_strict(meta$APOE4)

apoe_audit <- as.data.frame(
  table(
    Diagnosis = factor(
      meta$group,
      levels = c("Control", "MCI", "AD")
    ),
    APOE4 = factor(
      meta$APOE4_normalized,
      levels = c("No", "Yes")
    ),
    useNA = "ifany"
  )
)

write_csv(
  apoe_audit,
  file.path(OUT_DIR, "05_APOE4_AUDIT", "APOE4_COUNTS_BY_DIAGNOSIS.csv")
)

apoe_csfcases <- d_primary
apoe_csfcases$APOE4_factor <- factor(
  normalize_apoe4_strict(
    meta$APOE4[match(apoe_csfcases$sample_id, meta$sample_id)]
  ),
  levels = c("No", "Yes")
)

apoe_complete <- !is.na(apoe_csfcases$APOE4_factor)
d_apoe_complete <- apoe_csfcases[apoe_complete, , drop = FALSE]

if (nrow(d_apoe_complete) < 30L) {
  stop("Too few APOE4-complete CSF cases for sensitivity analysis.")
}

# Model A: full 198-sample primary model already fitted above.
# Model B: unadjusted model restricted to exactly the APOE4-complete subset.
d_apoe_complete_base <- d_apoe_complete
fit_apoe_subset_base <- extract_hc3(
  d_apoe_complete_base,
  include_apoe4 = FALSE,
  label = "APOE4_complete_subset_unadjusted"
)

# Model C: same participants, with APOE4 added to the model.
d_apoe_complete_adjusted <- d_apoe_complete
d_apoe_complete_adjusted$APOE4 <- d_apoe_complete_adjusted$APOE4_factor
fit_apoe_adjusted <- extract_hc3(
  d_apoe_complete_adjusted,
  include_apoe4 = TRUE,
  label = "Same_APOE4_complete_subset_APOE4_adjusted"
)

write_csv(
  fit_apoe_subset_base$omnibus,
  file.path(
    OUT_DIR, "05_APOE4_AUDIT",
    "APOE4_COMPLETE_SUBSET_UNADJUSTED_OMNIBUS.csv"
  )
)

write_csv(
  fit_apoe_subset_base$contrasts,
  file.path(
    OUT_DIR, "05_APOE4_AUDIT",
    "APOE4_COMPLETE_SUBSET_UNADJUSTED_CONTRASTS.csv"
  )
)

write_csv(
  fit_apoe_adjusted$omnibus,
  file.path(
    OUT_DIR, "05_APOE4_AUDIT",
    "SAME_SUBSET_APOE4_ADJUSTED_OMNIBUS.csv"
  )
)

write_csv(
  fit_apoe_adjusted$contrasts,
  file.path(
    OUT_DIR, "05_APOE4_AUDIT",
    "SAME_SUBSET_APOE4_ADJUSTED_CONTRASTS.csv"
  )
)

apoe_model_compare <- rbindlist(
  list(
    data.frame(
      model = "A_Full_198_primary",
      n = nrow(d_primary),
      omnibus_P = primary_hc3$omnibus$HC3_omnibus_P,
      MCI_minus_Control = primary_hc3$contrasts$estimate[
        primary_hc3$contrasts$contrast == "MCI_minus_Control"
      ],
      AD_minus_Control = primary_hc3$contrasts$estimate[
        primary_hc3$contrasts$contrast == "AD_minus_Control"
      ]
    ),
    data.frame(
      model = "B_APOE4_complete_subset_unadjusted",
      n = nrow(d_apoe_complete_base),
      omnibus_P = fit_apoe_subset_base$omnibus$HC3_omnibus_P,
      MCI_minus_Control = fit_apoe_subset_base$contrasts$estimate[
        fit_apoe_subset_base$contrasts$contrast == "MCI_minus_Control"
      ],
      AD_minus_Control = fit_apoe_subset_base$contrasts$estimate[
        fit_apoe_subset_base$contrasts$contrast == "AD_minus_Control"
      ]
    ),
    data.frame(
      model = "C_Same_subset_APOE4_adjusted",
      n = nrow(d_apoe_complete_adjusted),
      omnibus_P = fit_apoe_adjusted$omnibus$HC3_omnibus_P,
      MCI_minus_Control = fit_apoe_adjusted$contrasts$estimate[
        fit_apoe_adjusted$contrasts$contrast == "MCI_minus_Control"
      ],
      AD_minus_Control = fit_apoe_adjusted$contrasts$estimate[
        fit_apoe_adjusted$contrasts$contrast == "AD_minus_Control"
      ]
    )
  ),
  fill = TRUE
)

write_csv(
  apoe_model_compare,
  file.path(
    OUT_DIR, "05_APOE4_AUDIT",
    "APOE4_SAME_SAMPLE_ADJUSTMENT_COMPARISON.csv"
  )
)

# ============================================================================
# 13. CSF MISSINGNESS AUDIT
# ============================================================================

cat("\nAuditing CSF missingness...\n")

csf_missing <- !is.finite(
  suppressWarnings(as.numeric(meta[[TARGET_MARKER_COLUMN]]))
)

missing_table <- table(
  factor(meta$group, levels = c("Control", "MCI", "AD")),
  factor(csf_missing, levels = c(FALSE, TRUE),
         labels = c("Observed", "Missing"))
)

missing_df <- as.data.frame(missing_table)
names(missing_df) <- c("Diagnosis", "CSF_status", "n")

write_csv(
  missing_df,
  file.path(
    OUT_DIR, "06_MISSINGNESS_AUDIT",
    "CSF_AMYLOID_MISSINGNESS_BY_DIAGNOSIS.csv"
  )
)

fisher_missing <- fisher.test(missing_table)

write_csv(
  data.frame(
    test = "Fisher exact test: CSF Amyloid missingness by diagnosis",
    P_value = fisher_missing$p.value,
    odds_ratio = if (!is.null(fisher_missing$estimate)) {
      unname(fisher_missing$estimate)
    } else {
      NA_real_
    },
    stringsAsFactors = FALSE
  ),
  file.path(
    OUT_DIR, "06_MISSINGNESS_AUDIT",
    "CSF_MISSINGNESS_FISHER_TEST.csv"
  )
)

# Verify whether all three CSF variables share exactly the same missing rows.
csf_columns <- c(
  "CSF Amyloid (pg/mL)",
  "CSF Total tau (pg/mL)",
  "CSF Phosphorylated tau (pg/mL)"
)

if (all(csf_columns %in% names(meta))) {
  csf_missing_matrix <- sapply(
    csf_columns,
    function(nm) !is.finite(suppressWarnings(as.numeric(meta[[nm]])))
  )

  identical_missing_rows <- all(
    apply(csf_missing_matrix, 1, function(z) length(unique(z)) == 1L)
  )

  write_csv(
    data.frame(
      all_three_CSF_markers_share_identical_missingness =
        identical_missing_rows,
      n_samples_missing_all_three =
        sum(rowSums(csf_missing_matrix) == length(csf_columns)),
      n_samples_missing_any =
        sum(rowSums(csf_missing_matrix) > 0),
      stringsAsFactors = FALSE
    ),
    file.path(
      OUT_DIR, "06_MISSINGNESS_AUDIT",
      "CSF_CROSS_MARKER_MISSINGNESS_CONCORDANCE.csv"
    )
  )
}

# ============================================================================
# 14. FIGURES
# ============================================================================

cat("\nGenerating targeted validation figures...\n")

# Figure A: feature versus transformed CSF Amyloid, stratified by diagnosis.
p_scatter <- ggplot(
  d_primary,
  aes(
    x = marker_z,
    y = feature_y,
    color = group
  )
) +
  geom_point(size = 2.0, alpha = 0.78) +
  geom_smooth(
    method = "lm",
    formula = y ~ x,
    se = TRUE,
    linewidth = 0.8
  ) +
  scale_color_manual(
    values = c(
      "Control" = "#2878A5",
      "MCI" = "#D69A36",
      "AD" = "#B44B55"
    )
  ) +
  labs(
    title = "Diagnosis-dependent association with CSF Amyloid",
    subtitle = paste0(
      TARGET_FEATURE,
      "; feature intensity is on the frozen log2 scale"
    ),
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
  p_scatter,
  file.path(OUT_DIR, "07_FIGURES", "Figure_Stage1_2_1A_Target_Scatter"),
  width = 8.5,
  height = 6.5
)

# Figure B: HC3 slope estimates and 95% CIs.
plot_slopes <- primary_hc3$contrasts[
  primary_hc3$contrasts$contrast %in%
    c("Control_slope", "MCI_slope", "AD_slope"),
  ,
  drop = FALSE
]

plot_slopes$group <- factor(
  c("Control", "MCI", "AD")[
    match(
      plot_slopes$contrast,
      c("Control_slope", "MCI_slope", "AD_slope")
    )
  ],
  levels = c("Control", "MCI", "AD")
)

p_forest <- ggplot(
  plot_slopes,
  aes(
    x = estimate,
    y = group,
    color = group
  )
) +
  geom_vline(xintercept = 0, linetype = 2, color = "grey55") +
  geom_errorbar(
    aes(xmin = CI95_lower, xmax = CI95_upper),
    width = 0.15,
    linewidth = 0.8
  ) +
  geom_point(size = 3) +
  scale_color_manual(
    values = c(
      "Control" = "#2878A5",
      "MCI" = "#D69A36",
      "AD" = "#B44B55"
    )
  ) +
  labs(
    title = "HC3-adjusted group-specific slopes",
    subtitle = "95% confidence intervals based on HC3 robust covariance",
    x = "Feature change per 1 SD higher transformed CSF Amyloid",
    y = NULL
  ) +
  theme_classic(base_size = 12) +
  theme(
    legend.position = "none",
    plot.title = element_text(face = "bold")
  )

save_plot_all(
  p_forest,
  file.path(OUT_DIR, "07_FIGURES", "Figure_Stage1_2_1B_HC3_Slopes"),
  width = 8,
  height = 4.8
)

# Figure C: bootstrap distributions for the three group-specific slopes.
boot_slope_long <- rbindlist(
  lapply(
    c("Control_slope", "MCI_slope", "AD_slope"),
    function(nm) {
      data.frame(
        contrast = nm,
        estimate = boot_matrix[, nm],
        stringsAsFactors = FALSE
      )
    }
  ),
  fill = TRUE
)

boot_slope_long <- boot_slope_long[
  is.finite(boot_slope_long$estimate),
  ,
  drop = FALSE
]

boot_slope_long$group <- factor(
  sub("_slope$", "", boot_slope_long$contrast),
  levels = c("Control", "MCI", "AD")
)

p_boot <- ggplot(
  boot_slope_long,
  aes(
    x = estimate,
    fill = group,
    color = group
  )
) +
  geom_density(alpha = 0.18, linewidth = 0.7) +
  geom_vline(xintercept = 0, linetype = 2, color = "grey50") +
  scale_fill_manual(
    values = c(
      "Control" = "#2878A5",
      "MCI" = "#D69A36",
      "AD" = "#B44B55"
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
    title = "Stratified bootstrap distributions of group-specific slopes",
    x = "Bootstrap slope estimate",
    y = "Density",
    fill = "Diagnosis",
    color = "Diagnosis"
  ) +
  theme_classic(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold"),
    legend.position = "top"
  )

save_plot_all(
  p_boot,
  file.path(OUT_DIR, "07_FIGURES", "Figure_Stage1_2_1C_Bootstrap_Slopes"),
  width = 8.5,
  height = 5.5
)

# Figure D: Cook's distance.
influence_table$sample_id <- factor(
  influence_table$sample_id,
  levels = influence_table$sample_id[
    order(influence_table$Cook_distance, decreasing = TRUE)
  ]
)

p_cook <- ggplot(
  influence_table,
  aes(
    x = sample_id,
    y = Cook_distance,
    color = group
  )
) +
  geom_point(size = 1.8, alpha = 0.8) +
  geom_hline(
    yintercept = 4 / n_primary,
    linetype = 2,
    color = "grey40"
  ) +
  scale_color_manual(
    values = c(
      "Control" = "#2878A5",
      "MCI" = "#D69A36",
      "AD" = "#B44B55"
    )
  ) +
  labs(
    title = "Influence diagnostics for the targeted interaction model",
    subtitle = "Dashed line: Cook's distance 4/n; flagged observations are reviewed, not automatically removed",
    x = "Samples ordered by Cook's distance",
    y = "Cook's distance",
    color = "Diagnosis"
  ) +
  theme_classic(base_size = 10) +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    legend.position = "top",
    plot.title = element_text(face = "bold")
  )

save_plot_all(
  p_cook,
  file.path(OUT_DIR, "07_FIGURES", "Figure_Stage1_2_1D_Influence"),
  width = 9,
  height = 5.5
)

# ============================================================================
# 15. SAVE MODEL OBJECTS
# ============================================================================

saveRDS(
  list(
    target_feature = TARGET_FEATURE,
    marker = TARGET_MARKER_COLUMN,
    primary_hc3 = primary_hc3,
    bootstrap_matrix = boot_matrix,
    bootstrap_summary = bootstrap_summary,
    loo_matrix = loo_matrix,
    sample72_hc3 = if (exists("sample72_hc3")) sample72_hc3 else NULL,
    apoe_subset_base = fit_apoe_subset_base,
    apoe_adjusted = fit_apoe_adjusted,
    marker_center = marker_center,
    marker_scale = marker_scale,
    age_center = age_center,
    random_seed = RANDOM_SEED
  ),
  file = file.path(
    OUT_DIR, "09_MODELS",
    "STAGE1_2_1_TARGETED_VALIDATION_OBJECTS.rds"
  )
)

# ============================================================================
# 16. FINAL SUMMARY AND REPORT
# ============================================================================

full_global_fdr <- 0.1009381
full_within_marker_fdr <- 0.02523453

primary_interaction_row <- primary_hc3$omnibus

report <- c(
  "RESULTS 2 | STAGE 1.2.1 TARGETED INTERACTION VALIDATION",
  paste0("Completed: ", format(Sys.time())),
  paste0("Target feature: ", TARGET_FEATURE),
  paste0("m/z: ", TARGET_MZ),
  paste0("Retention time: ", TARGET_RT),
  paste0("Primary complete-case n: ", nrow(d_primary)),
  "",
  "PREVIOUS STAGE 1.2 DISCOVERY RESULTS",
  paste0("Within-CSF-Amyloid FDR: ", full_within_marker_fdr),
  paste0("Global FDR across four markers: ", full_global_fdr),
  "The global FDR remains the primary multiplicity-aware discovery result.",
  "",
  "STAGE 1.2.1 HC3 ROBUST MODEL",
  paste0(
    "HC3 omnibus Wald chi-square: ",
    signif(primary_interaction_row$HC3_Wald_chisq_2df, 5)
  ),
  paste0(
    "HC3 omnibus P: ",
    signif(primary_interaction_row$HC3_omnibus_P, 5)
  ),
  "",
  "BOOTSTRAP",
  paste0("Requested replicates: ", BOOTSTRAP_REPLICATES),
  paste0("Valid replicates: ", boot_valid_n),
  "Intervals are stratified percentile bootstrap 95% CIs.",
  "",
  "INFLUENCE",
  paste0(
    "Samples with Cook's distance > 4/n: ",
    sum(influence_table$Cook_flag_4_over_n)
  ),
  paste0(
    "Samples with leverage > 2p/n: ",
    sum(influence_table$leverage_flag_2p_over_n)
  ),
  "",
  "APOE4",
  paste0("CSF complete cases with APOE4 observed: ", nrow(d_apoe_complete)),
  "The APOE4-adjusted model is compared with an unadjusted model on the exact same subset.",
  "",
  "INTERPRETATION BOUNDARIES",
  "This is targeted within-cohort robustness analysis, not independent external validation.",
  "HC3, bootstrap and leave-one-out analyses do not erase the original four-marker global FDR.",
  "The feature remains an unidentified m/z-RT signal.",
  "No lipid, metabolite, NAD or pathway identity is assigned.",
  "No causal interpretation is supported.",
  "",
  "OUTPUT FOLDERS",
  "00_INPUT_AUDIT/",
  "01_HC3_TARGET_MODEL/",
  "02_BOOTSTRAP/",
  "03_INFLUENCE_LOO/",
  "04_SAMPLE72_SENSITIVITY/",
  "05_APOE4_AUDIT/",
  "06_MISSINGNESS_AUDIT/",
  "07_FIGURES/",
  "08_TABLES/",
  "09_MODELS/"
)

writeLines(
  report,
  file.path(OUT_DIR, "STAGE1_2_1_FINAL_REPORT.txt"),
  useBytes = TRUE
)

capture.output(
  sessionInfo(),
  file = file.path(OUT_DIR, "SESSION_INFO.txt")
)

cat("\nSTAGE 1.2.1 COMPLETED\n")
cat("Target: ", TARGET_FEATURE, "\n", sep = "")
cat("Output: ", OUT_DIR, "\n", sep = "")
cat("\nHC3 omnibus result:\n")
print(primary_hc3$omnibus)
cat("\nHC3 slopes and contrasts:\n")
print(primary_hc3$contrasts)
cat("\nBootstrap summary:\n")
print(bootstrap_summary)
cat("\nAPOE4 same-sample comparison:\n")
print(apoe_model_compare)
