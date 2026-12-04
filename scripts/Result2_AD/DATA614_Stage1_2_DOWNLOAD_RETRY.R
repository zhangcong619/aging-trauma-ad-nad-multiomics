###############################################################################
# RESULTS 2 | STAGE 1.2
# DATA614 CLINICAL AND PATHOLOGICAL ASSOCIATION ANALYSIS
# Version 1.0.2
#
# DESIGN PRINCIPLE:
#   Stage 1.1 already fitted the pooled clinical-marker main-effect models:
#       feature ~ marker + age + sex + diagnosis
#   Those models are NOT refitted here.
#
#   Stage 1.2 imports the frozen Stage 1.1 clinical association table as a
#   reference, then performs NEW analyses:
#       1. Clinical phenotype distribution and missingness audit
#       2. Marker-by-diagnosis interaction tests across all 607 features
#       3. Diagnosis-specific marker slopes from the interaction models
#       4. Sample 72 exclusion sensitivity for interaction effects
#       5. APOE4-adjusted interaction sensitivity, when estimable
#       6. HC3 robust regression on Stage 1.1 pre-ranked candidate features
#       7. Exploratory MCI-to-AD progression logistic analysis, if eligible
#
# DATA614 audit facts:
#   212 independent samples / 212 verified subjects
#   AD = 103; MCI = 89; Control = 20
#   607 retained positive-mode m/z-retention-time features
#   Matrix scale = log2(source_matrix), exact element-wise match in Stage 0.3.1
#   MMSE: 212 observed
#   CSF Amyloid, Total tau, pTau: 198 observed each
#   APOE4: 209 observed
#   Progression status: 89 observed; progression time: 47 observed
#
# NO additional log2 transform or normalization is applied to the feature matrix.
# CSF marker values are log2 transformed to match Stage 1.1 marker handling.
# Higher/lower CSF A-beta values are not re-labelled as plaque burden here.
#
# INPUT:
#   @AD8_ROOT@/Data_Organized_By_Dataset_20261110_v2/AD_processed_DATA614/
#   @AD8_ROOT@/Result2_AD_Global_Metabolic_Remodeling/
#       Stage1_1_DATA614_Differential_Analysis/05_TABLES/
#           CLINICAL_ASSOCIATIONS_ALL.csv
#
# OUTPUT:
#   @AD8_ROOT@/Result2_AD_Global_Metabolic_Remodeling/
#       Stage1_2_DATA614_Clinical_Pathology_Association/
#
# ASCII-only source for Windows RStudio compatibility.
###############################################################################

options(stringsAsFactors = FALSE, scipen = 999, timeout = 600)

# ============================================================================
# 1. USER SETTINGS AND PATHS
# ============================================================================

DATA_DIR <- paste0(
  "@AD8_ROOT@/Data_Organized_By_Dataset_20261110_v2/",
  "AD_processed_DATA614"
)

RESULT_ROOT <- "@AD8_ROOT@/Result2_AD_Global_Metabolic_Remodeling"

STAGE1_1_DIR <- file.path(
  RESULT_ROOT,
  "Stage1_1_DATA614_Differential_Analysis"
)

STAGE1_1_CLINICAL_FILE <- file.path(
  STAGE1_1_DIR,
  "05_TABLES",
  "CLINICAL_ASSOCIATIONS_ALL.csv"
)

OUT_DIR <- file.path(
  RESULT_ROOT,
  "Stage1_2_DATA614_Clinical_Pathology_Association"
)

PREFIX <- "AD_processed_DATA614"

FDR_CUTOFF <- 0.05
BASELINE_CANDIDATE_N <- 20
INTERACTION_PLOT_TOP_N <- 3
ROBUST_MAX_CANDIDATES <- 20
MIN_GROUP_N_FOR_INTERACTION <- 5
MIN_PROGRESSION_CLASS_N <- 10
RANDOM_SEED <- 20261111

set.seed(RANDOM_SEED)

# ============================================================================
# 2. PACKAGE CHECK
# ============================================================================

install_cran_if_missing <- function(pkg) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg, repos = "https://cloud.r-project.org")
  }
}

install_bioc_if_missing <- function(pkg) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    if (!requireNamespace("BiocManager", quietly = TRUE)) {
      install.packages("BiocManager",
                       repos = "https://cloud.r-project.org")
    }
    BiocManager::install(pkg, ask = FALSE, update = FALSE)
  }
}

for (p in c("data.table", "ggplot2", "sandwich", "statmod")) {
  install_cran_if_missing(p)
}
install_bioc_if_missing("limma")

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(limma)
  library(sandwich)
})

# ============================================================================
# 3. OUTPUT FOLDERS AND LOGGING
# ============================================================================

OUT_SUBDIRS <- c(
  "00_INPUT_AUDIT",
  "01_CLINICAL_PHENOTYPE",
  "02_DIAGNOSIS_INTERACTION",
  "03_SAMPLE72_SENSITIVITY",
  "04_APOE4_SENSITIVITY",
  "05_HC3_CANDIDATE_ROBUSTNESS",
  "06_MCI_PROGRESSION_EXPLORATORY",
  "07_FIGURES",
  "08_TABLES",
  "09_MODELS"
)

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

for (d in OUT_SUBDIRS) {
  dir.create(
    file.path(OUT_DIR, d),
    recursive = TRUE,
    showWarnings = FALSE
  )
}

# Progress and warnings are printed to the RStudio console.
# A final report and sessionInfo file are written at the end.

# ============================================================================
# 4. HELPER FUNCTIONS
# ============================================================================

read_csv_safe <- function(path) {
  if (!file.exists(path)) {
    stop("Required CSV file not found: ", path)
  }
  data.table::fread(
    path,
    data.table = FALSE,
    check.names = FALSE,
    na.strings = c("", "NA", "NaN")
  )
}

write_csv <- function(x, path) {
  if (!is.null(x)) {
    data.table::fwrite(
      as.data.frame(x),
      file = path,
      bom = TRUE,
      na = ""
    )
  }
}

find_column <- function(df, candidates, required = TRUE) {
  normalize_name <- function(x) {
    tolower(gsub("[^a-z0-9]", "", x))
  }

  available <- normalize_name(names(df))
  wanted <- normalize_name(candidates)
  idx <- match(wanted, available)
  idx <- idx[!is.na(idx)]

  if (length(idx) == 0L) {
    if (required) {
      stop(
        "Cannot identify required metadata column. Candidates: ",
        paste(candidates, collapse = ", "),
        "\nAvailable columns: ",
        paste(names(df), collapse = ", ")
      )
    }
    return(NULL)
  }

  names(df)[idx[1]]
}

normalize_group <- function(x) {
  z <- tolower(trimws(as.character(x)))
  z <- gsub("[^a-z0-9]", "", z)

  out <- rep(NA_character_, length(z))

  out[z %in% c(
    "ad", "alzheimersdisease", "alzheimerdisease", "alzheimer"
  )] <- "AD"

  out[z %in% c(
    "mci", "mildcognitiveimpairment"
  )] <- "MCI"

  out[z %in% c(
    "control", "healthycontrol", "normalcontrol", "nc", "hc"
  )] <- "Control"

  if (anyNA(out)) {
    stop(
      "Unrecognized diagnosis labels: ",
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
  z <- tolower(trimws(as.character(x)))
  out <- rep(NA_character_, length(z))

  out[z %in% c(
    "no", "0", "noncarrier", "non-carrier", "negative"
  )] <- "No"

  out[z %in% c(
    "yes", "1", "carrier", "positive", "e4carrier"
  )] <- "Yes"

  # If numeric dosage 2 is present, it also means carrier.
  z_num <- suppressWarnings(as.numeric(z))
  out[is.finite(z_num) & z_num %in% c(1, 2)] <- "Yes"
  out[is.finite(z_num) & z_num == 0] <- "No"

  out
}

align_matrix_metadata <- function(X, meta, label = "matrix") {
  X <- as.matrix(X)
  storage.mode(X) <- "numeric"

  if (is.null(rownames(X)) || is.null(colnames(X))) {
    stop(label, " must have sample rownames and feature colnames.")
  }

  meta$sample_id <- as.character(meta$sample_id)

  if (anyDuplicated(rownames(X))) {
    stop(label, " has duplicated sample IDs.")
  }
  if (anyDuplicated(meta$sample_id)) {
    stop("Metadata contains duplicated sample IDs.")
  }

  if (!setequal(rownames(X), meta$sample_id)) {
    stop(
      label, " sample IDs do not exactly match sample_map. ",
      "Matrix-only: ",
      paste(head(setdiff(rownames(X), meta$sample_id), 10),
            collapse = ", "),
      "; metadata-only: ",
      paste(head(setdiff(meta$sample_id, rownames(X)), 10),
            collapse = ", ")
    )
  }

  meta <- meta[
    match(rownames(X), meta$sample_id),
    ,
    drop = FALSE
  ]

  if (any(!is.finite(X))) {
    stop(label, " contains missing or non-finite feature values.")
  }

  list(X = X, meta = meta)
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

marker_specs <- list(
  MMSE = list(
    column_candidates = c("MMSE"),
    stage1_label = "MMSE",
    transform = "none",
    interpretation = "Higher MMSE indicates better measured cognition."
  ),
  CSF_Amyloid = list(
    column_candidates = c("CSF Amyloid (pg/mL)", "CSF Amyloid"),
    stage1_label = "CSF_Amyloid",
    transform = "log2",
    interpretation = paste(
      "Measured CSF amyloid concentration; direction is retained as assayed.",
      "Do not automatically equate higher CSF concentration with greater",
      "brain plaque burden."
    )
  ),
  CSF_Total_tau = list(
    column_candidates = c("CSF Total tau (pg/mL)", "CSF Total tau"),
    stage1_label = "CSF_Total_tau",
    transform = "log2",
    interpretation = "Measured CSF total tau concentration."
  ),
  CSF_pTau = list(
    column_candidates = c(
      "CSF Phosphorylated tau (pg/mL)",
      "CSF Phosphorylated tau",
      "CSF pTau"
    ),
    stage1_label = "CSF_pTau",
    transform = "log2",
    interpretation = "Measured CSF phosphorylated tau concentration."
  )
)

transform_marker <- function(x, transform, label) {
  x <- suppressWarnings(as.numeric(x))

  if (transform == "log2") {
    if (any(x[is.finite(x)] <= 0)) {
      stop(
        "Non-positive values found in ", label,
        "; log2 transform is not valid without a prespecified offset."
      )
    }
    x <- log2(x)
  }

  x
}

# ============================================================================
# 5. LOAD AND VALIDATE DATA
# ============================================================================

cat("\nRESULTS 2 | STAGE 1.2\n")
cat("Started: ", format(Sys.time()), "\n", sep = "")
cat("Input: ", DATA_DIR, "\n", sep = "")
cat("Stage 1.1 reference: ", STAGE1_1_CLINICAL_FILE, "\n", sep = "")
cat("Output: ", OUT_DIR, "\n\n", sep = "")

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
feature_mask_file <- file.path(
  DATA_DIR,
  paste0(PREFIX, "__feature_mask.csv")
)

X <- readRDS(primary_file)
X <- as.matrix(X)
storage.mode(X) <- "numeric"

meta <- read_csv_safe(sample_map_file)
sample_mask <- read_csv_safe(sample_mask_file)
feature_mask <- read_csv_safe(feature_mask_file)

id_col <- find_column(meta, c("sample_id"))
diagnosis_col <- find_column(meta, c("Diagnostic", "group"))
age_col <- find_column(meta, c("Age"))
sex_col <- find_column(meta, c("Sex"))

meta$sample_id <- as.character(meta[[id_col]])
meta$group <- normalize_group(meta[[diagnosis_col]])
meta$Age <- suppressWarnings(as.numeric(meta[[age_col]]))
meta$Sex <- normalize_sex(meta[[sex_col]])

if (anyNA(meta$Age) || any(!is.finite(meta$Age))) {
  stop("Age must be complete and finite for the prespecified models.")
}

if ("subject_id" %in% names(meta)) {
  if (anyNA(meta$subject_id) || anyDuplicated(meta$subject_id)) {
    stop("subject_id is missing or duplicated; independence is not verified.")
  }
}

if ("subject_key_verified" %in% names(meta)) {
  verified <- as.logical(meta$subject_key_verified)
  if (anyNA(verified) || !all(verified)) {
    stop("Not all subject keys are verified.")
  }
}

if ("is_qc" %in% names(meta)) {
  is_qc <- as.logical(meta$is_qc)
  if (anyNA(is_qc) || any(is_qc)) {
    stop(
      "sample_map contains is_qc=TRUE or missing flags. ",
      "Reconcile sample_mask before Stage 1.2."
    )
  }
}

aligned <- align_matrix_metadata(X, meta, "DATA614 primary matrix")
X <- aligned$X
meta <- aligned$meta

# Check saved sample and feature masks without changing the frozen matrix.
if (all(c("sample_id", "primary_keep", "is_technical_QC") %in%
        names(sample_mask))) {
  sample_mask$sample_id <- as.character(sample_mask$sample_id)
  sample_mask$primary_keep <- as.logical(sample_mask$primary_keep)
  sample_mask$is_technical_QC <- as.logical(sample_mask$is_technical_QC)

  mm <- sample_mask[
    match(rownames(X), sample_mask$sample_id),
    ,
    drop = FALSE
  ]

  if (anyNA(mm$sample_id) ||
      any(!mm$primary_keep) ||
      any(mm$is_technical_QC)) {
    stop("Primary matrix conflicts with the saved sample mask.")
  }
}

if (all(c("feature", "primary_keep") %in% names(feature_mask))) {
  feature_mask$feature <- as.character(feature_mask$feature)
  feature_mask$primary_keep <- as.logical(feature_mask$primary_keep)

  fm <- feature_mask[
    match(colnames(X), feature_mask$feature),
    ,
    drop = FALSE
  ]

  if (anyNA(fm$feature) || any(!fm$primary_keep)) {
    stop("Primary matrix conflicts with the saved feature mask.")
  }
}

expected_groups <- c("AD", "MCI", "Control")
group_counts <- table(
  factor(meta$group, levels = expected_groups)
)

if (!identical(as.integer(group_counts), c(103L, 89L, 20L))) {
  warning(
    "Observed diagnosis counts differ from the audited 103/89/20. ",
    "See the input audit output."
  )
}

if (nrow(X) != 212L || ncol(X) != 607L) {
  warning("Primary matrix differs from audited 212 x 607 dimensions.")
}

if (!file.exists(STAGE1_1_CLINICAL_FILE)) {
  stop(
    "Frozen Stage 1.1 clinical association table is missing: ",
    STAGE1_1_CLINICAL_FILE,
    "\nStage 1.2 will not refit the Stage 1.1 main-effect models."
  )
}

stage1_reference <- read_csv_safe(STAGE1_1_CLINICAL_FILE)

required_ref <- c(
  "feature_id", "marker", "P.Value", "adj.P.Val", "logFC"
)
missing_ref <- setdiff(required_ref, names(stage1_reference))
if (length(missing_ref) > 0L) {
  stop(
    "Stage 1.1 reference table lacks required columns: ",
    paste(missing_ref, collapse = ", ")
  )
}

# Confirm the existing Stage 1.1 clinical reference contains all four markers.
expected_stage1_markers <- vapply(
  marker_specs, function(z) z$stage1_label, character(1)
)
missing_stage1_markers <- setdiff(
  expected_stage1_markers,
  unique(as.character(stage1_reference$marker))
)
if (length(missing_stage1_markers) > 0L) {
  stop(
    "Stage 1.1 reference is missing marker(s): ",
    paste(missing_stage1_markers, collapse = ", ")
  )
}

# Save provenance.
provenance <- data.frame(
  dataset = "DATA614",
  n_samples = nrow(X),
  n_features = ncol(X),
  n_AD = unname(group_counts["AD"]),
  n_MCI = unname(group_counts["MCI"]),
  n_Control = unname(group_counts["Control"]),
  matrix_scale = "log2(source_matrix), exact match confirmed in Stage 0.3.1",
  additional_feature_log2 = FALSE,
  additional_feature_normalization = FALSE,
  stage1_1_main_effect_models_refitted = FALSE,
  stage1_1_reference_file = STAGE1_1_CLINICAL_FILE,
  stringsAsFactors = FALSE
)

write_csv(
  provenance,
  file.path(OUT_DIR, "00_INPUT_AUDIT", "DATA_PROVENANCE.csv")
)

write_csv(
  data.frame(
    group = names(group_counts),
    n = as.integer(group_counts)
  ),
  file.path(OUT_DIR, "00_INPUT_AUDIT", "DIAGNOSIS_COUNTS.csv")
)

if ("warning_only" %in% names(sample_mask)) {
  warning_ids <- as.character(
    sample_mask$sample_id[
      !is.na(sample_mask$warning_only) &
        as.logical(sample_mask$warning_only)
    ]
  )
  write_csv(
    data.frame(
      warning_only_sample_id = warning_ids,
      retained_in_primary_matrix = warning_ids %in% rownames(X),
      primary_analysis_exclusion = FALSE,
      stringsAsFactors = FALSE
    ),
    file.path(
      OUT_DIR, "00_INPUT_AUDIT",
      "WARNING_ONLY_SAMPLES_RETAINED.csv"
    )
  )
}

# Save the frozen Stage 1.1 association table as a reference copy.
write_csv(
  stage1_reference,
  file.path(
    OUT_DIR, "00_INPUT_AUDIT",
    "STAGE1_1_FROZEN_CLINICAL_ASSOCIATION_REFERENCE.csv"
  )
)

cat("Validated matrix: ", nrow(X), " x ", ncol(X), "\n", sep = "")
cat("Stage 1.1 reference imported; original main-effect models will not be rerun.\n")

# ============================================================================
# 6. CLINICAL MARKER PREPARATION AND MISSINGNESS AUDIT
# ============================================================================

marker_data <- list()
marker_audit_rows <- list()
missingness_rows <- list()

for (marker_name in names(marker_specs)) {
  spec <- marker_specs[[marker_name]]
  marker_col <- find_column(
    meta,
    spec$column_candidates,
    required = TRUE
  )

  raw <- suppressWarnings(as.numeric(meta[[marker_col]]))
  transformed <- transform_marker(
    raw,
    spec$transform,
    marker_name
  )

  marker_data[[marker_name]] <- list(
    column = marker_col,
    raw = raw,
    transformed = transformed,
    transform = spec$transform
  )

  for (g in c("Control", "MCI", "AD")) {
    ii <- which(meta$group == g)
    ok <- ii[is.finite(raw[ii])]
    y <- raw[ok]
    yt <- transformed[ok]

    marker_audit_rows[[length(marker_audit_rows) + 1L]] <-
      data.frame(
        marker = marker_name,
        source_column = marker_col,
        transform = spec$transform,
        group = g,
        n_total = length(ii),
        n_observed = length(ok),
        n_missing = length(ii) - length(ok),
        raw_mean = if (length(y)) mean(y) else NA_real_,
        raw_sd = if (length(y) > 1L) sd(y) else NA_real_,
        raw_median = if (length(y)) median(y) else NA_real_,
        raw_q1 = if (length(y)) unname(quantile(y, 0.25)) else NA_real_,
        raw_q3 = if (length(y)) unname(quantile(y, 0.75)) else NA_real_,
        transformed_mean = if (length(yt)) mean(yt) else NA_real_,
        transformed_sd = if (length(yt) > 1L) sd(yt) else NA_real_,
        stringsAsFactors = FALSE
      )
  }

  # Force both observed and missing columns to exist even when a marker
  # has no missing values (or all values are missing).
  group_for_audit <- as.character(meta$group)
  group_for_audit[
    is.na(group_for_audit) | !nzchar(trimws(group_for_audit))
  ] <- "Unclassified"

  observed_group_levels <- unique(group_for_audit)
  preferred_group_levels <- c("Control", "MCI", "AD", "Unclassified")
  group_levels <- c(
    preferred_group_levels[
      preferred_group_levels %in% observed_group_levels
    ],
    setdiff(observed_group_levels, preferred_group_levels)
  )

  missing_flag <- !is.finite(raw)

  miss_tab <- table(
    factor(group_for_audit, levels = group_levels),
    factor(
      missing_flag,
      levels = c(FALSE, TRUE),
      labels = c("Observed", "Missing")
    )
  )

  if (sum(miss_tab) != nrow(meta)) {
    stop(
      "Clinical marker missingness audit failed to account for all samples: ",
      marker_name
    )
  }

  for (g in rownames(miss_tab)) {
    missingness_rows[[length(missingness_rows) + 1L]] <-
      data.frame(
        marker = marker_name,
        group = g,
        n_observed = as.integer(miss_tab[g, "Observed"]),
        n_missing = as.integer(miss_tab[g, "Missing"]),
        stringsAsFactors = FALSE
      )
  }
}

marker_summary <- rbindlist(marker_audit_rows, fill = TRUE)
marker_missingness <- rbindlist(missingness_rows, fill = TRUE)

write_csv(
  marker_summary,
  file.path(
    OUT_DIR, "01_CLINICAL_PHENOTYPE",
    "CLINICAL_MARKER_SUMMARY_BY_DIAGNOSIS.csv"
  )
)

write_csv(
  marker_missingness,
  file.path(
    OUT_DIR, "01_CLINICAL_PHENOTYPE",
    "CLINICAL_MARKER_MISSINGNESS_BY_DIAGNOSIS.csv"
  )
)

# Joint missingness patterns for the three CSF markers.
csf_names <- c("CSF_Amyloid", "CSF_Total_tau", "CSF_pTau")
csf_missing_pattern <- data.frame(
  sample_id = meta$sample_id,
  group = meta$group,
  Amyloid_missing = !is.finite(marker_data$CSF_Amyloid$raw),
  Total_tau_missing = !is.finite(marker_data$CSF_Total_tau$raw),
  pTau_missing = !is.finite(marker_data$CSF_pTau$raw),
  stringsAsFactors = FALSE
)

pattern_table <- as.data.frame(
  table(
    csf_missing_pattern$Amyloid_missing,
    csf_missing_pattern$Total_tau_missing,
    csf_missing_pattern$pTau_missing
  )
)
names(pattern_table) <- c(
  "Amyloid_missing", "Total_tau_missing",
  "pTau_missing", "n"
)

write_csv(
  pattern_table,
  file.path(
    OUT_DIR, "01_CLINICAL_PHENOTYPE",
    "CSF_JOINT_MISSINGNESS_PATTERN.csv"
  )
)

write_csv(
  csf_missing_pattern,
  file.path(
    OUT_DIR, "01_CLINICAL_PHENOTYPE",
    "CSF_MISSINGNESS_SAMPLE_RECORD.csv"
  )
)

# ============================================================================
# 7. CLINICAL MARKER GROUP DIFFERENCES AND CORRELATION
#    These are phenotype audits, not feature-level differential analyses.
# ============================================================================

group_test_rows <- list()
pairwise_rows <- list()

for (marker_name in names(marker_data)) {
  y <- marker_data[[marker_name]]$transformed
  keep <- is.finite(y) & !is.na(meta$group)

  d <- data.frame(
    y = y[keep],
    group = factor(
      meta$group[keep],
      levels = c("Control", "MCI", "AD")
    )
  )

  kw <- tryCatch(
    kruskal.test(y ~ group, data = d),
    error = function(e) NULL
  )

  group_test_rows[[length(group_test_rows) + 1L]] <-
    data.frame(
      marker = marker_name,
      n = nrow(d),
      statistic = if (!is.null(kw)) unname(kw$statistic) else NA_real_,
      df = if (!is.null(kw)) unname(kw$parameter) else NA_real_,
      P_value = if (!is.null(kw)) kw$p.value else NA_real_,
      stringsAsFactors = FALSE
    )

  pairs <- combn(c("Control", "MCI", "AD"), 2, simplify = FALSE)

  for (pair in pairs) {
    x1 <- d$y[d$group == pair[1]]
    x2 <- d$y[d$group == pair[2]]

    wt <- tryCatch(
      wilcox.test(x1, x2, exact = FALSE),
      error = function(e) NULL
    )

    pairwise_rows[[length(pairwise_rows) + 1L]] <-
      data.frame(
        marker = marker_name,
        group1 = pair[1],
        group2 = pair[2],
        n1 = length(x1),
        n2 = length(x2),
        P_value = if (!is.null(wt)) wt$p.value else NA_real_,
        stringsAsFactors = FALSE
      )
  }
}

group_tests <- rbindlist(group_test_rows, fill = TRUE)
group_tests$FDR_4_markers <- p.adjust(
  group_tests$P_value,
  method = "BH"
)

pairwise_tests <- rbindlist(pairwise_rows, fill = TRUE)
pairwise_tests$FDR_within_marker <- ave(
  pairwise_tests$P_value,
  pairwise_tests$marker,
  FUN = function(z) p.adjust(z, method = "BH")
)

write_csv(
  group_tests,
  file.path(
    OUT_DIR, "01_CLINICAL_PHENOTYPE",
    "CLINICAL_MARKER_KRUSKAL_WALLIS.csv"
  )
)

write_csv(
  pairwise_tests,
  file.path(
    OUT_DIR, "01_CLINICAL_PHENOTYPE",
    "CLINICAL_MARKER_PAIRWISE_WILCOX.csv"
  )
)

# Pairwise Spearman correlations between clinical markers.
correlation_rows <- list()

for (pair in combn(names(marker_data), 2, simplify = FALSE)) {
  x <- marker_data[[pair[1]]]$transformed
  y <- marker_data[[pair[2]]]$transformed
  keep <- is.finite(x) & is.finite(y)

  ct <- tryCatch(
    cor.test(x[keep], y[keep], method = "spearman", exact = FALSE),
    error = function(e) NULL
  )

  correlation_rows[[length(correlation_rows) + 1L]] <-
    data.frame(
      marker1 = pair[1],
      marker2 = pair[2],
      n = sum(keep),
      spearman_rho = if (!is.null(ct)) unname(ct$estimate) else NA_real_,
      P_value = if (!is.null(ct)) ct$p.value else NA_real_,
      stringsAsFactors = FALSE
    )
}

marker_correlations <- rbindlist(correlation_rows, fill = TRUE)
marker_correlations$FDR_all_pairs <- p.adjust(
  marker_correlations$P_value,
  method = "BH"
)

write_csv(
  marker_correlations,
  file.path(
    OUT_DIR, "01_CLINICAL_PHENOTYPE",
    "CLINICAL_MARKER_SPEARMAN_CORRELATIONS.csv"
  )
)

# ============================================================================
# 8. CLINICAL MARKER DISTRIBUTION FIGURE
# ============================================================================

plot_marker_rows <- list()

for (marker_name in names(marker_data)) {
  y <- marker_data[[marker_name]]$transformed
  keep <- is.finite(y)

  plot_marker_rows[[length(plot_marker_rows) + 1L]] <-
    data.frame(
      sample_id = meta$sample_id[keep],
      group = meta$group[keep],
      marker = marker_name,
      value = as.numeric(scale(y[keep])),
      stringsAsFactors = FALSE
    )
}

plot_marker_df <- rbindlist(plot_marker_rows, fill = TRUE)

p_marker_dist <- ggplot(
  plot_marker_df,
  aes(x = group, y = value, fill = group)
) +
  geom_boxplot(
    width = 0.62,
    alpha = 0.65,
    outlier.shape = NA
  ) +
  geom_jitter(
    width = 0.13,
    size = 1.3,
    alpha = 0.55
  ) +
  facet_wrap(~ marker, scales = "free_y", ncol = 2) +
  labs(
    title = "Clinical and CSF marker distributions across diagnosis groups",
    subtitle = "Values standardized within each marker for display only",
    x = NULL,
    y = "Within-marker standardized value"
  ) +
  theme_classic(base_size = 11) +
  theme(
    legend.position = "none",
    strip.background = element_rect(fill = "#EEF2F5", color = NA),
    strip.text = element_text(face = "bold"),
    axis.text.x = element_text(angle = 15, hjust = 1),
    plot.title = element_text(face = "bold")
  )

save_plot_all(
  p_marker_dist,
  file.path(
    OUT_DIR, "07_FIGURES",
    "Figure_Stage1_2A_Clinical_Marker_Distributions"
  ),
  width = 10,
  height = 7
)

# ============================================================================
# 9. INTERACTION MODEL
#
# NEW QUESTION:
#   Does the association between each clinical marker and each feature differ
#   across Control, MCI and AD?
#
# MODEL:
#   feature ~ marker_z * diagnosis + age + sex
#
# The pooled marker main-effect model from Stage 1.1 is NOT repeated.
# ============================================================================
run_interaction_model <- function(
    X,
    meta,
    marker_name,
    marker_spec,
    output_dir,
    exclude_sample_ids = character(0),
    include_apoe4 = FALSE,
    analysis_label = "Primary_interaction") {

  dir.create(
    output_dir,
    recursive = TRUE,
    showWarnings = FALSE
  )

  marker_col <- marker_data[[marker_name]]$column

  raw_marker <- suppressWarnings(
    as.numeric(meta[[marker_col]])
  )

  transformed_marker <- transform_marker(
    raw_marker,
    marker_spec$transform,
    marker_name
  )

  keep <- is.finite(transformed_marker) &
    is.finite(meta$Age) &
    !is.na(meta$Sex) &
    !is.na(meta$group)

  if (length(exclude_sample_ids) > 0L) {
    keep <- keep & !(meta$sample_id %in% exclude_sample_ids)
  }

  m <- meta[keep, , drop = FALSE]
  y_marker <- transformed_marker[keep]

  if (include_apoe4) {
    if (!"APOE4" %in% names(m)) {
      stop("APOE4 column is unavailable.")
    }
    m$APOE4_factor <- normalize_apoe4(m$APOE4)
    keep2 <- !is.na(m$APOE4_factor)
    m <- m[keep2, , drop = FALSE]
    y_marker <- y_marker[keep2]
    m$APOE4_factor <- factor(
      m$APOE4_factor,
      levels = c("No", "Yes")
    )
  }

  m$group <- factor(
    m$group,
    levels = c("Control", "MCI", "AD")
  )
  m$Sex <- factor(
    m$Sex,
    levels = c("Female", "Male")
  )

  counts <- table(m$group)

  if (any(counts < MIN_GROUP_N_FOR_INTERACTION)) {
    stop(
      "Insufficient group size for interaction model: ",
      paste(names(counts), counts, collapse = "; ")
    )
  }

  if (sd(y_marker) == 0 || !is.finite(sd(y_marker))) {
    stop("Clinical marker has zero or invalid variance: ", marker_name)
  }

  m$marker_z <- as.numeric(scale(y_marker))
  m$Age10 <- (m$Age - mean(m$Age)) / 10

  if (include_apoe4) {
    design <- model.matrix(
      ~ marker_z * group + Age10 + Sex + APOE4_factor,
      data = m
    )
  } else {
    design <- model.matrix(
      ~ marker_z * group + Age10 + Sex,
      data = m
    )
  }

  rownames(design) <- m$sample_id

  if (qr(design)$rank < ncol(design)) {
    stop(
      "Rank-deficient interaction design for ",
      marker_name, " / ", analysis_label
    )
  }

  Xcc <- X[m$sample_id, , drop = FALSE]

  if (!identical(rownames(Xcc), rownames(design))) {
    stop("Feature matrix and interaction design are misaligned.")
  }

  fit0 <- limma::lmFit(
    t(Xcc),
    design
  )

  fit_inter <- limma::eBayes(
    fit0,
    trend = TRUE,
    robust = TRUE
  )

  interaction_terms <- setdiff(
    grep("marker_z", colnames(design), value = TRUE),
    "marker_z"
  )

  term_mci <- interaction_terms[
    grepl("groupMCI", interaction_terms, fixed = TRUE)
  ]
  term_ad <- interaction_terms[
    grepl("groupAD", interaction_terms, fixed = TRUE)
  ]

  if (length(term_mci) != 1L || length(term_ad) != 1L) {
    stop(
      "Could not identify the two diagnosis interaction terms. Found: ",
      paste(interaction_terms, collapse = ", ")
    )
  }

  # Omnibus 2-df test of marker-by-diagnosis interaction.
  interaction_table <- limma::topTable(
    fit_inter,
    coef = interaction_terms,
    number = Inf,
    sort.by = "F",
    adjust.method = "BH"
  )

  interaction_table$feature_id <- rownames(interaction_table)
  interaction_table$marker <- marker_name
  interaction_table$analysis <- analysis_label
  interaction_table$n_total <- nrow(m)
  interaction_table$n_Control <- unname(counts["Control"])
  interaction_table$n_MCI <- unname(counts["MCI"])
  interaction_table$n_AD <- unname(counts["AD"])
  interaction_table$interaction_beta_MCI_vs_Control <-
    fit_inter$coefficients[
      match(interaction_table$feature_id,
            rownames(fit_inter$coefficients)),
      term_mci
    ]
  interaction_table$interaction_beta_AD_vs_Control <-
    fit_inter$coefficients[
      match(interaction_table$feature_id,
            rownames(fit_inter$coefficients)),
      term_ad
    ]
  interaction_table$FDR_within_marker <- interaction_table$adj.P.Val

  interaction_table <- interaction_table[
    order(interaction_table$P.Value),
    ,
    drop = FALSE
  ]

  write_csv(
    interaction_table,
    file.path(
      output_dir,
      paste0(marker_name, "_INTERACTION_OMNIBUS_ALL_FEATURES.csv")
    )
  )

  write_csv(
    interaction_table[
      !is.na(interaction_table$FDR_within_marker) &
        interaction_table$FDR_within_marker < FDR_CUTOFF,
      ,
      drop = FALSE
    ],
    file.path(
      output_dir,
      paste0(marker_name, "_INTERACTION_FDR_LT_0.05.csv")
    )
  )

  # Six contrasts: three group-specific slopes and three slope differences.
  contrast_names <- c(
    "Control_slope",
    "MCI_slope",
    "AD_slope",
    "MCI_minus_Control_slope",
    "AD_minus_Control_slope",
    "AD_minus_MCI_slope"
  )

  C <- matrix(
    0,
    nrow = ncol(design),
    ncol = length(contrast_names),
    dimnames = list(colnames(design), contrast_names)
  )

  C["marker_z", "Control_slope"] <- 1

  C["marker_z", "MCI_slope"] <- 1
  C[term_mci, "MCI_slope"] <- 1

  C["marker_z", "AD_slope"] <- 1
  C[term_ad, "AD_slope"] <- 1

  C[term_mci, "MCI_minus_Control_slope"] <- 1
  C[term_ad, "AD_minus_Control_slope"] <- 1

  C[term_ad, "AD_minus_MCI_slope"] <- 1
  C[term_mci, "AD_minus_MCI_slope"] <- -1

  fit_slopes <- limma::contrasts.fit(fit0, C)
  fit_slopes <- limma::eBayes(
    fit_slopes,
    trend = TRUE,
    robust = TRUE
  )

  slope_rows <- list()

  for (cn in contrast_names) {
    tt <- limma::topTable(
      fit_slopes,
      coef = cn,
      number = Inf,
      sort.by = "P",
      adjust.method = "BH"
    )

    tt$feature_id <- rownames(tt)
    idx <- match(
      tt$feature_id,
      rownames(fit_slopes$coefficients)
    )

    estimate <- fit_slopes$coefficients[idx, cn]
    se <- fit_slopes$stdev.unscaled[idx, cn] *
      sqrt(fit_slopes$s2.post[idx])

    df_total <- fit_slopes$df.total
    if (length(df_total) == 1L) {
      df_total <- rep(df_total, length(idx))
    } else {
      df_total <- df_total[idx]
    }

    crit <- qt(0.975, df = pmax(df_total, 1))

    tt$estimate <- estimate
    tt$SE <- se
    tt$CI95_lower <- estimate - crit * se
    tt$CI95_upper <- estimate + crit * se
    tt$marker <- marker_name
    tt$slope_contrast <- cn
    tt$analysis <- analysis_label
    tt$n_total <- nrow(m)
    tt$n_Control <- unname(counts["Control"])
    tt$n_MCI <- unname(counts["MCI"])
    tt$n_AD <- unname(counts["AD"])
    tt$FDR_within_contrast <- tt$adj.P.Val

    slope_rows[[cn]] <- tt
  }

  slope_all <- rbindlist(slope_rows, idcol = "contrast_id", fill = TRUE)

  write_csv(
    slope_all,
    file.path(
      output_dir,
      paste0(marker_name, "_GROUP_SLOPES_AND_SLOPE_DIFFERENCES.csv")
    )
  )

  write_csv(
    data.frame(
      marker = marker_name,
      analysis = analysis_label,
      n_total = nrow(m),
      n_Control = unname(counts["Control"]),
      n_MCI = unname(counts["MCI"]),
      n_AD = unname(counts["AD"]),
      design_columns = ncol(design),
      design_rank = qr(design)$rank,
      residual_df = nrow(design) - qr(design)$rank,
      APOE4_adjusted = include_apoe4,
      marker_transform = marker_spec$transform,
      marker_unit = "per 1 SD of transformed marker in pooled complete cases",
      stringsAsFactors = FALSE
    ),
    file.path(
      output_dir,
      paste0(marker_name, "_MODEL_DIAGNOSTICS.csv")
    )
  )

  saveRDS(
    list(
      interaction_fit = fit_inter,
      slope_fit = fit_slopes,
      design = design,
      contrasts = C,
      metadata = m,
      feature_ids = colnames(Xcc),
      marker = marker_name,
      analysis = analysis_label
    ),
    file.path(
      output_dir,
      paste0(marker_name, "_INTERACTION_MODEL.rds")
    )
  )

  list(
    interaction = interaction_table,
    slopes = slope_all,
    fit = fit_inter,
    slope_fit = fit_slopes,
    metadata = m,
    matrix = Xcc,
    design = design,
    interaction_terms = interaction_terms,
    term_mci = term_mci,
    term_ad = term_ad
  )
}

# ============================================================================
# 10. PRIMARY NEW ANALYSIS: MARKER-BY-DIAGNOSIS INTERACTIONS
# ============================================================================

cat("\nRunning new marker-by-diagnosis interaction models...\n")

primary_interaction <- list()

for (marker_name in names(marker_specs)) {
  cat("Interaction: ", marker_name, "\n", sep = "")

  marker_out <- file.path(
    OUT_DIR,
    "02_DIAGNOSIS_INTERACTION",
    marker_name
  )

  primary_interaction[[marker_name]] <- run_interaction_model(
    X = X,
    meta = meta,
    marker_name = marker_name,
    marker_spec = marker_specs[[marker_name]],
    output_dir = marker_out,
    exclude_sample_ids = character(0),
    include_apoe4 = FALSE,
    analysis_label = "Primary_marker_by_diagnosis_interaction"
  )
}

interaction_all <- rbindlist(
  lapply(names(primary_interaction), function(nm) {
    z <- primary_interaction[[nm]]$interaction
    z$marker <- nm
    z
  }),
  fill = TRUE
)

interaction_all$FDR_global_4_markers <- p.adjust(
  interaction_all$P.Value,
  method = "BH"
)

write_csv(
  interaction_all,
  file.path(
    OUT_DIR, "08_TABLES",
    "ALL_MARKERS_INTERACTION_OMNIBUS_2428_TESTS.csv"
  )
)

slopes_all <- rbindlist(
  lapply(names(primary_interaction), function(nm) {
    z <- primary_interaction[[nm]]$slopes
    z$marker <- nm
    z
  }),
  fill = TRUE
)

slopes_all$FDR_global_marker_group_contrasts <- p.adjust(
  slopes_all$P.Value,
  method = "BH"
)

write_csv(
  slopes_all,
  file.path(
    OUT_DIR, "08_TABLES",
    "ALL_MARKERS_GROUP_SPECIFIC_SLOPES.csv"
  )
)

# ============================================================================
# 11. INTERACTION PLOTS FOR TOP FEATURES
# ============================================================================

for (marker_name in names(primary_interaction)) {
  obj <- primary_interaction[[marker_name]]
  top_ids <- head(
    obj$interaction$feature_id[
      order(obj$interaction$P.Value)
    ],
    INTERACTION_PLOT_TOP_N
  )

  m <- obj$metadata
  Xcc <- obj$matrix

  marker_col <- marker_data[[marker_name]]$column
  marker_values <- transform_marker(
    suppressWarnings(as.numeric(m[[marker_col]])),
    marker_specs[[marker_name]]$transform,
    marker_name
  )

  plot_rows <- list()

  for (feature_id in top_ids) {
    plot_rows[[length(plot_rows) + 1L]] <- data.frame(
      sample_id = m$sample_id,
      marker_z = as.numeric(scale(marker_values)),
      feature_value = as.numeric(Xcc[, feature_id]),
      group = m$group,
      feature_id = feature_id,
      stringsAsFactors = FALSE
    )
  }

  plot_df <- rbindlist(plot_rows, fill = TRUE)

  p <- ggplot(
    plot_df,
    aes(
      x = marker_z,
      y = feature_value,
      color = group
    )
  ) +
    geom_point(size = 1.8, alpha = 0.7) +
    geom_smooth(
      method = "lm",
      formula = y ~ x,
      se = TRUE,
      linewidth = 0.65
    ) +
    facet_wrap(
      ~ feature_id,
      scales = "free_y",
      ncol = 1
    ) +
    labs(
      title = paste(marker_name, "by diagnosis interaction"),
      subtitle = "Top-ranked features by the 2-df interaction test",
      x = paste0(marker_name, " (transformed, pooled z-score)"),
      y = "Feature log2 intensity",
      color = "Diagnosis"
    ) +
    theme_classic(base_size = 11) +
    theme(
      plot.title = element_text(face = "bold"),
      strip.background = element_rect(fill = "#EEF2F5", color = NA),
      strip.text = element_text(face = "bold")
    )

  save_plot_all(
    p,
    file.path(
      OUT_DIR, "07_FIGURES",
      paste0("Figure_Stage1_2_Interaction_", marker_name)
    ),
    width = 8,
    height = 8
  )
}

# ============================================================================
# 12. SAMPLE 72 EXCLUSION SENSITIVITY
#    This is new for the interaction question; Stage 1.1 only excluded Sample
#    72 for its diagnosis-group differential models.
# ============================================================================

cat("\nRunning Sample 72 interaction sensitivity...\n")

sample72_id <- "72"
sample72_present <- sample72_id %in% meta$sample_id

sample72_results <- list()

if (sample72_present) {
  for (marker_name in names(marker_specs)) {
    out <- file.path(
      OUT_DIR,
      "03_SAMPLE72_SENSITIVITY",
      marker_name
    )

    sample72_results[[marker_name]] <- tryCatch(
      run_interaction_model(
        X = X,
        meta = meta,
        marker_name = marker_name,
        marker_spec = marker_specs[[marker_name]],
        output_dir = out,
        exclude_sample_ids = sample72_id,
        include_apoe4 = FALSE,
        analysis_label = "Exclude_Sample72_interaction_sensitivity"
      ),
      error = function(e) {
        cat(
          "Sample 72 sensitivity failed for ",
          marker_name, ": ", conditionMessage(e), "\n",
          sep = ""
        )
        NULL
      }
    )
  }
} else {
  cat("Sample 72 not present; sensitivity skipped.\n")
}

sample72_compare_rows <- list()

for (marker_name in names(primary_interaction)) {
  sens <- sample72_results[[marker_name]]
  if (is.null(sens)) next

  p0 <- primary_interaction[[marker_name]]$interaction
  p1 <- sens$interaction

  keep_cols <- c(
    "feature_id", "P.Value", "adj.P.Val",
    "interaction_beta_MCI_vs_Control",
    "interaction_beta_AD_vs_Control"
  )

  a <- p0[, keep_cols, drop = FALSE]
  b <- p1[, keep_cols, drop = FALSE]

  names(a)[-1] <- paste0(names(a)[-1], "_primary")
  names(b)[-1] <- paste0(names(b)[-1], "_exclude72")

  cmp <- merge(a, b, by = "feature_id", all = TRUE)
  cmp$marker <- marker_name

  cmp$delta_beta_MCI_vs_Control <-
    cmp$interaction_beta_MCI_vs_Control_exclude72 -
    cmp$interaction_beta_MCI_vs_Control_primary

  cmp$delta_beta_AD_vs_Control <-
    cmp$interaction_beta_AD_vs_Control_exclude72 -
    cmp$interaction_beta_AD_vs_Control_primary

  sample72_compare_rows[[marker_name]] <- cmp
}

if (length(sample72_compare_rows) > 0L) {
  sample72_compare <- rbindlist(
    sample72_compare_rows,
    fill = TRUE
  )

  write_csv(
    sample72_compare,
    file.path(
      OUT_DIR, "08_TABLES",
      "SAMPLE72_INTERACTION_EFFECT_COMPARISON.csv"
    )
  )
}

# ============================================================================
# 13. APOE4-ADJUSTED INTERACTION SENSITIVITY
# ============================================================================

cat("\nRunning APOE4-adjusted interaction sensitivity where estimable...\n")

apoe4_results <- list()

if ("APOE4" %in% names(meta)) {
  meta$APOE4_normalized <- normalize_apoe4(meta$APOE4)

  for (marker_name in names(marker_specs)) {
    out <- file.path(
      OUT_DIR,
      "04_APOE4_SENSITIVITY",
      marker_name
    )

    apoe4_results[[marker_name]] <- tryCatch(
      run_interaction_model(
        X = X,
        meta = meta,
        marker_name = marker_name,
        marker_spec = marker_specs[[marker_name]],
        output_dir = out,
        exclude_sample_ids = character(0),
        include_apoe4 = TRUE,
        analysis_label = "APOE4_adjusted_interaction_sensitivity"
      ),
      error = function(e) {
        cat(
          "APOE4 interaction sensitivity unavailable for ",
          marker_name, ": ", conditionMessage(e), "\n",
          sep = ""
        )
        NULL
      }
    )
  }
}

# ============================================================================
# 14. HC3 ROBUST REGRESSION ON PRE-RANKED STAGE 1.1 CANDIDATES
#
# This is a targeted robustness analysis, not a second discovery screen.
# Candidate features are selected from the frozen Stage 1.1 clinical table.
# HC3 standard errors are used for the candidate-level interaction models.
# ============================================================================

cat("\nRunning targeted HC3 candidate robustness...\n")

robust_rows <- list()

for (marker_name in names(marker_specs)) {
  stage1_label <- marker_specs[[marker_name]]$stage1_label

  ref <- stage1_reference[
    as.character(stage1_reference$marker) == stage1_label,
    ,
    drop = FALSE
  ]

  ref <- ref[order(ref$P.Value), , drop = FALSE]
  candidate_ids <- unique(head(
    as.character(ref$feature_id),
    ROBUST_MAX_CANDIDATES
  ))
  candidate_ids <- candidate_ids[candidate_ids %in% colnames(X)]

  marker_col <- marker_data[[marker_name]]$column
  marker_values <- transform_marker(
    suppressWarnings(as.numeric(meta[[marker_col]])),
    marker_specs[[marker_name]]$transform,
    marker_name
  )

  keep <- is.finite(marker_values) &
    is.finite(meta$Age) &
    !is.na(meta$Sex) &
    !is.na(meta$group)

  m <- meta[keep, , drop = FALSE]
  y_marker <- marker_values[keep]
  Xcc <- X[m$sample_id, , drop = FALSE]

  m$marker_z <- as.numeric(scale(y_marker))
  m$Age10 <- (m$Age - mean(m$Age)) / 10
  m$group <- factor(
    m$group,
    levels = c("Control", "MCI", "AD")
  )
  m$Sex <- factor(
    m$Sex,
    levels = c("Female", "Male")
  )

  for (feature_id in candidate_ids) {
    d <- m
    d$feature_y <- as.numeric(Xcc[, feature_id])

    fit <- tryCatch(
      lm(
        feature_y ~ marker_z * group + Age10 + Sex,
        data = d
      ),
      error = function(e) NULL
    )

    if (is.null(fit)) next

    b <- coef(fit)
    V <- tryCatch(
      sandwich::vcovHC(fit, type = "HC3"),
      error = function(e) NULL
    )

    if (is.null(V) || any(!is.finite(b))) next

    int_terms <- setdiff(
      grep("marker_z", names(b), value = TRUE),
      "marker_z"
    )
    term_mci <- int_terms[
      grepl("groupMCI", int_terms, fixed = TRUE)
    ]
    term_ad <- int_terms[
      grepl("groupAD", int_terms, fixed = TRUE)
    ]

    if (length(term_mci) != 1L || length(term_ad) != 1L) next

    # HC3 robust Wald test for the 2-df interaction.
    b_int <- b[c(term_mci, term_ad)]
    V_int <- V[c(term_mci, term_ad), c(term_mci, term_ad),
               drop = FALSE]

    interaction_p <- tryCatch({
      w <- as.numeric(
        t(b_int) %*% solve(V_int, b_int)
      )
      pchisq(w, df = 2, lower.tail = FALSE)
    }, error = function(e) NA_real_)

    # Robust group-specific slopes.
    slope_specs <- list(
      Control = c("marker_z"),
      MCI = c("marker_z", term_mci),
      AD = c("marker_z", term_ad)
    )

    slope_out <- list()

    for (g in names(slope_specs)) {
      L <- setNames(rep(0, length(b)), names(b))
      L[slope_specs[[g]]] <- 1

      estimate <- sum(L * b)
      se <- tryCatch(
        sqrt(as.numeric(t(L) %*% V %*% L)),
        error = function(e) NA_real_
      )

      p <- if (is.finite(se) && se > 0) {
        2 * pnorm(abs(estimate / se), lower.tail = FALSE)
      } else {
        NA_real_
      }

      slope_out[[g]] <- list(
        estimate = estimate,
        se = se,
        p = p
      )
    }

    robust_rows[[length(robust_rows) + 1L]] <-
      data.frame(
        marker = marker_name,
        feature_id = feature_id,
        stage1_1_reference_P = ref$P.Value[
          match(feature_id, ref$feature_id)
        ],
        stage1_1_reference_FDR = ref$adj.P.Val[
          match(feature_id, ref$feature_id)
        ],
        n = nrow(d),
        interaction_HC3_P = interaction_p,
        Control_slope = slope_out$Control$estimate,
        Control_slope_SE_HC3 = slope_out$Control$se,
        Control_slope_P_HC3 = slope_out$Control$p,
        MCI_slope = slope_out$MCI$estimate,
        MCI_slope_SE_HC3 = slope_out$MCI$se,
        MCI_slope_P_HC3 = slope_out$MCI$p,
        AD_slope = slope_out$AD$estimate,
        AD_slope_SE_HC3 = slope_out$AD$se,
        AD_slope_P_HC3 = slope_out$AD$p,
        stringsAsFactors = FALSE
      )
  }
}

if (length(robust_rows) > 0L) {
  robust_candidates <- rbindlist(robust_rows, fill = TRUE)
  robust_candidates[, BH_adjusted_P_within_selected_candidates :=
                      p.adjust(interaction_HC3_P, method = "BH"),
                    by = marker]

  write_csv(
    robust_candidates,
    file.path(
      OUT_DIR, "05_HC3_CANDIDATE_ROBUSTNESS",
      "STAGE1_1_PRERANKED_CANDIDATES_HC3_ROBUSTNESS.csv"
    )
  )
}

# ============================================================================
# 15. EXPLORATORY MCI-TO-AD PROGRESSION ANALYSIS
#
# Binary progression status is used only if enough MCI cases and controls
# exist. Progression time is NOT used for Cox analysis because only 47/89
# progression-time values were audited as present; censoring/follow-up times
# for non-progressors are not sufficiently established.
# ============================================================================

cat("\nChecking MCI progression endpoint...\n")

progression_col <- find_column(
  meta,
  c(
    "Progression to Alzheimer's Disease",
    "Progression to Alzheimer Disease",
    "Progression"
  ),
  required = FALSE
)

progression_time_col <- find_column(
  meta,
  c("Progression time (months)", "Progression time"),
  required = FALSE
)

progression_audit <- data.frame(
  progression_status_column = if (is.null(progression_col)) {
    NA_character_
  } else {
    progression_col
  },
  progression_time_column = if (is.null(progression_time_col)) {
    NA_character_
  } else {
    progression_time_col
  },
  n_MCI = sum(meta$group == "MCI"),
  n_MCI_status_observed = NA_integer_,
  n_progressed = NA_integer_,
  n_not_progressed = NA_integer_,
  n_MCI_time_observed = NA_integer_,
  survival_analysis_performed = FALSE,
  note = "No Cox model: censoring/follow-up time is not established for all MCI participants.",
  stringsAsFactors = FALSE
)

if (!is.null(progression_col)) {
  status_raw <- tolower(
    trimws(as.character(meta[[progression_col]]))
  )
  status_raw[is.na(meta[[progression_col]])] <- NA_character_

  status <- rep(NA_real_, length(status_raw))
  status[status_raw %in% c(
    "yes", "1", "true", "progressed"
  )] <- 1
  status[status_raw %in% c(
    "no", "0", "false", "not progressed", "not_progressed"
  )] <- 0

  unexpected <- unique(
    status_raw[!is.na(status_raw) & is.na(status)]
  )

  if (length(unexpected) > 0L) {
    cat(
      "Unrecognized progression labels; logistic analysis skipped: ",
      paste(unexpected, collapse = ", "),
      "\n",
      sep = ""
    )
  } else {
    mci_idx <- which(meta$group == "MCI" & !is.na(status))
    mci_status <- status[mci_idx]

    n_event <- sum(mci_status == 1)
    n_nonevent <- sum(mci_status == 0)

    progression_audit$n_MCI_status_observed <- length(mci_idx)
    progression_audit$n_progressed <- n_event
    progression_audit$n_not_progressed <- n_nonevent

    if (!is.null(progression_time_col)) {
      tval <- suppressWarnings(
        as.numeric(meta[[progression_time_col]][meta$group == "MCI"])
      )
      progression_audit$n_MCI_time_observed <- sum(is.finite(tval))
    }

    if (n_event >= MIN_PROGRESSION_CLASS_N &&
        n_nonevent >= MIN_PROGRESSION_CLASS_N) {

      m <- meta[mci_idx, , drop = FALSE]
      Xm <- X[m$sample_id, , drop = FALSE]
      m$progression_binary <- status[mci_idx]
      m$Age10 <- (m$Age - mean(m$Age)) / 10
      m$Sex <- factor(m$Sex, levels = c("Female", "Male"))

      logistic_rows <- vector("list", ncol(Xm))

      for (j in seq_len(ncol(Xm))) {
        feature_id <- colnames(Xm)[j]
        feature_z <- as.numeric(scale(Xm[, j]))

        if (any(!is.finite(feature_z)) || sd(feature_z) == 0) {
          next
        }

        d <- m
        d$feature_z <- feature_z

        fit <- suppressWarnings(
          tryCatch(
            glm(
              progression_binary ~ feature_z + Age10 + Sex,
              data = d,
              family = binomial(link = "logit"),
              control = glm.control(maxit = 100)
            ),
            error = function(e) NULL
          )
        )

        if (is.null(fit)) next

        sm <- summary(fit)$coefficients

        if (!"feature_z" %in% rownames(sm)) next

        beta <- sm["feature_z", "Estimate"]
        se <- sm["feature_z", "Std. Error"]
        p <- sm["feature_z", "Pr(>|z|)"]

        fitted_prob <- fitted(fit)
        possible_separation <- (
          !isTRUE(fit$converged) ||
            abs(beta) > 8 ||
            se > 5 ||
            any(fitted_prob < 1e-7 | fitted_prob > 1 - 1e-7)
        )

        logistic_rows[[j]] <- data.frame(
          feature_id = feature_id,
          n = nrow(d),
          n_progressed = n_event,
          n_not_progressed = n_nonevent,
          beta_per_feature_SD = beta,
          SE = se,
          OR_per_feature_SD = exp(beta),
          OR_CI95_lower = exp(beta - 1.96 * se),
          OR_CI95_upper = exp(beta + 1.96 * se),
          P_value = p,
          converged = isTRUE(fit$converged),
          possible_separation = possible_separation,
          stringsAsFactors = FALSE
        )
      }

      logistic_results <- rbindlist(
        Filter(Negate(is.null), logistic_rows),
        fill = TRUE
      )

      if (nrow(logistic_results) > 0L) {
        logistic_results$FDR_BH <- p.adjust(
          logistic_results$P_value,
          method = "BH"
        )

        write_csv(
          logistic_results[
            order(logistic_results$P_value),
            ,
            drop = FALSE
          ],
          file.path(
            OUT_DIR, "06_MCI_PROGRESSION_EXPLORATORY",
            "MCI_BINARY_PROGRESSION_ALL_FEATURES.csv"
          )
        )
      }
    } else {
      cat(
        "MCI progression logistic model skipped: fewer than ",
        MIN_PROGRESSION_CLASS_N,
        " participants in at least one outcome class.\n",
        sep = ""
      )
    }
  }
}

write_csv(
  progression_audit,
  file.path(
    OUT_DIR, "06_MCI_PROGRESSION_EXPLORATORY",
    "MCI_PROGRESSION_ENDPOINT_AUDIT.csv"
  )
)

# ============================================================================
# 16. FINAL INTERACTION SUMMARY
# ============================================================================

interaction_summary <- interaction_all[
  ,
  .(
    n_features = .N,
    n_FDR_within_marker = sum(FDR_within_marker < FDR_CUTOFF,
                              na.rm = TRUE),
    min_P = min(P.Value, na.rm = TRUE),
    min_FDR_within_marker = min(FDR_within_marker, na.rm = TRUE),
    min_FDR_global_4_markers = min(FDR_global_4_markers, na.rm = TRUE)
  ),
  by = marker
]

write_csv(
  interaction_summary,
  file.path(
    OUT_DIR, "08_TABLES",
    "INTERACTION_ANALYSIS_SUMMARY.csv"
  )
)

# Cross-reference interaction results with Stage 1.1 pooled main-effect hits.
baseline_top <- rbindlist(
  lapply(names(marker_specs), function(marker_name) {
    stage1_label <- marker_specs[[marker_name]]$stage1_label
    z <- stage1_reference[
      as.character(stage1_reference$marker) == stage1_label,
      ,
      drop = FALSE
    ]
    z <- z[order(z$P.Value), , drop = FALSE]
    z <- head(z, BASELINE_CANDIDATE_N)
    z$stage1_1_marker <- marker_name
    z
  }),
  fill = TRUE
)

interaction_top <- rbindlist(
  lapply(names(primary_interaction), function(marker_name) {
    z <- head(
      primary_interaction[[marker_name]]$interaction[
        order(primary_interaction[[marker_name]]$interaction$P.Value),
        ,
        drop = FALSE
      ],
      BASELINE_CANDIDATE_N
    )
    z$interaction_marker <- marker_name
    z
  }),
  fill = TRUE
)

candidate_overlap <- merge(
  unique(baseline_top[, c("feature_id", "stage1_1_marker")]),
  unique(interaction_top[, c("feature_id", "interaction_marker")]),
  by = "feature_id",
  all = TRUE
)

write_csv(
  baseline_top,
  file.path(
    OUT_DIR, "08_TABLES",
    "STAGE1_1_TOP20_REFERENCE_CANDIDATES.csv"
  )
)

write_csv(
  interaction_top,
  file.path(
    OUT_DIR, "08_TABLES",
    "STAGE1_2_TOP20_INTERACTION_CANDIDATES.csv"
  )
)

write_csv(
  candidate_overlap,
  file.path(
    OUT_DIR, "08_TABLES",
    "STAGE1_1_STAGE1_2_CANDIDATE_OVERLAP.csv"
  )
)

# ============================================================================
# 17. ANALYSIS REPORT AND SESSION INFO
# ============================================================================

report <- c(
  "RESULTS 2 - STAGE 1.2 DATA614 CLINICAL/PATHOLOGICAL ASSOCIATIONS",
  paste0("Generated: ", format(Sys.time())),
  paste0("Input directory: ", DATA_DIR),
  paste0("Stage 1.1 reference: ", STAGE1_1_CLINICAL_FILE),
  paste0("Output directory: ", OUT_DIR),
  "",
  "DATA",
  paste0("Samples: ", nrow(X)),
  paste0("Features: ", ncol(X)),
  paste0("AD: ", sum(meta$group == "AD")),
  paste0("MCI: ", sum(meta$group == "MCI")),
  paste0("Control: ", sum(meta$group == "Control")),
  "Feature matrix is already log2(source_matrix).",
  "No additional feature transformation or normalization was applied.",
  "",
  "NON-REPEATED ANALYSIS POLICY",
  "Stage 1.1 pooled marker main-effect models were imported, not refitted.",
  "The Stage 1.1 table was used only as a frozen reference and candidate-ranking source.",
  "",
  "NEW PRIMARY ANALYSIS",
  "Feature ~ transformed marker * diagnosis + age + sex.",
  "The primary new hypothesis is marker-by-diagnosis interaction.",
  "The interaction is tested with a 2-df moderated F test across all 607 features.",
  "BH-FDR is reported within each marker and globally across four markers.",
  "Group-specific slopes are extracted from the same interaction model.",
  "",
  "TRANSFORMS",
  "MMSE: untransformed, then standardized.",
  "CSF Amyloid, Total tau and pTau: log2 transformed, then standardized.",
  "CSF A-beta direction is retained as measured; no plaque-burden inversion is applied.",
  "",
  "SENSITIVITY",
  "Sample 72 exclusion: interaction model sensitivity.",
  "APOE4 adjustment: interaction model sensitivity where estimable.",
  "HC3 robust regression: limited to Stage 1.1 pre-ranked candidate features.",
  "HC3 candidate-set BH values are selection-conditioned exploratory summaries, not confirmatory FDR.",
  "",
  "MCI PROGRESSION",
  "Binary progression logistic analysis is exploratory and conditional on adequate event counts.",
  "No Cox model is fitted because progression-time completeness/censoring is not established.",
  "",
  "INTERPRETATION",
  "The 607 columns are unresolved m/z-retention-time features, not identified metabolites.",
  "No named-metabolite pathway enrichment is performed.",
  "Group-specific estimates in the Control group are exploratory because n is small.",
  "No causal inference is supported by these cross-sectional associations.",
  "",
  "KEY OUTPUTS",
  "01_CLINICAL_PHENOTYPE/",
  "02_DIAGNOSIS_INTERACTION/",
  "03_SAMPLE72_SENSITIVITY/",
  "04_APOE4_SENSITIVITY/",
  "05_HC3_CANDIDATE_ROBUSTNESS/",
  "06_MCI_PROGRESSION_EXPLORATORY/",
  "07_FIGURES/",
  "08_TABLES/",
  "09_MODELS/"
)

writeLines(
  report,
  file.path(OUT_DIR, "STAGE1_2_FINAL_REPORT.txt"),
  useBytes = TRUE
)

capture.output(
  sessionInfo(),
  file = file.path(OUT_DIR, "SESSION_INFO.txt")
)

cat("\nINTERACTION SUMMARY\n")
print(interaction_summary)
cat("\nSTAGE 1.2 COMPLETED\n")
cat("Output directory: ", OUT_DIR, "\n", sep = "")

# End of Stage 1.2 script.
