# =============================================================================
# RESULTS 2 | STAGE 1.3.2.1
# DATA614 CHEMICAL IDENTITY ANNOTATION AND MASS-SPECTROMETRIC QC
#
# Version: 1.0.5
# Encoding: ASCII-only
#
# PURPOSE
#   Re-audit chemical formula validity, exact-mass compatibility, adduct
#   plausibility, isotope relationships, co-eluting duplicate features, and
#   reference-library ambiguity for all 607 DATA614 features.
#
# SCIENTIFIC BOUNDARIES
#   1. Exact-mass compatibility is NOT confirmed metabolite identification.
#   2. Without reference RT and MS/MS evidence, all candidates remain
#      Level-4 exact-mass/adduct hypotheses.
#   3. Water-loss adducts are disabled unless a compound-specific
#      allow_dehydration=TRUE flag is explicitly supplied in the reference.
#   4. No feature is deleted, collapsed, or silently re-labelled.
#   5. The source annotation explicitly states that ion mode is not marked.
#      Positive/negative screens are provisional hypotheses, not verified
#      acquisition modes. A generic hyphen is never interpreted as negative.
#   6. Frozen Stage 1.1/1.2/1.3.1/1.3.1.3 models are NOT refitted.
#   7. COMBAT and PAMPer are not accessed; cross-disease integration remains
#      reserved for Result 3.
#
# INPUTS
#   @AD8_ROOT@/Data_Organized_By_Dataset_20261110_v2/AD_processed_DATA614/
#     AD_processed_DATA614__primary_matrix.rds
#     AD_processed_DATA614__sample_map.csv
#     AD_processed_DATA614__source_annotation.csv
#
#   Existing Stage 1.3.2 reference:
#     .../Stage1_3_2_DATA614_Global_Metabolic_Landscape_NAD_Network/
#       01_FEATURE_ANNOTATION/CURATED_REFERENCE_LIBRARY_USED.csv
#
# OUTPUT
#   .../Stage1_3_2_1_DATA614_Chemical_Identity_Annotation_QC_v1_0_5/
# =============================================================================

options(stringsAsFactors = FALSE, scipen = 999)

# ------------------------------- 1. PACKAGES ---------------------------------

required_packages <- c("data.table", "ggplot2")
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages) > 0L) {
  stop(
    "Install required packages first: ",
    paste(missing_packages, collapse = ", "),
    "\nRun install.packages(c(",
    paste(sprintf('\"%s\"', missing_packages), collapse = ", "),
    "))."
  )
}

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

# ------------------------------- 2. SETTINGS ---------------------------------

STAGE_VERSION <- "1.0.5"
EXPECTED_N_SAMPLES <- 212L
EXPECTED_N_FEATURES <- 607L
EXPECTED_GROUP_COUNTS <- c(Control = 20L, MCI = 89L, AD = 103L)

# Stage 1.3.2 carried positive mode as a provisional working assumption.
# The uploaded source_annotation explicitly says "not marked"; the phrase
# "607 positive-mode features in article" is a count-based note, not proof
# of acquisition polarity. All 607 features are screened in both modes.
PRIMARY_ION_MODE_ASSUMPTION <- tolower(
  Sys.getenv("DATA614_PRIMARY_ION_MODE_ASSUMPTION", "positive")
)
if (!PRIMARY_ION_MODE_ASSUMPTION %in% c("positive", "negative")) {
  stop("DATA614_PRIMARY_ION_MODE_ASSUMPTION must be 'positive' or 'negative'.")
}
SENSITIVITY_ION_MODE <- if (PRIMARY_ION_MODE_ASSUMPTION == "positive") {
  "negative"
} else {
  "positive"
}

PPM_PRIMARY <- 5
PPM_SENSITIVITY <- 10
ISOTOPE_PPM_TOLERANCE <- 10
FEATURE_PAIR_MZ_PPM_TOLERANCE <- 5
RT_TOLERANCES_MIN <- c(0.02, 0.05, 0.10)
RT_PAIR_MAX_MIN <- max(RT_TOLERANCES_MIN)
CORRELATION_SUPPORT_THRESHOLD <- 0.80
MIN_PAIRWISE_SAMPLES <- 30L
SEED <- 20261111L
set.seed(SEED)

# ------------------------------- 3. PATHS -------------------------------------

PROJECT_ROOT <- Sys.getenv("AD8_PROJECT_ROOT", unset = "@AD8_ROOT@")
DATA_ROOT <- file.path(
  PROJECT_ROOT, "Data_Organized_By_Dataset_20261110_v2"
)
RESULT_ROOT <- file.path(
  PROJECT_ROOT, "Result2_AD_Global_Metabolic_Remodeling"
)
DATA_DIR <- file.path(DATA_ROOT, "AD_processed_DATA614")

STAGE132_DIR <- file.path(
  RESULT_ROOT,
  "Stage1_3_2_DATA614_Global_Metabolic_Landscape_NAD_Network"
)
STAGE131_DIR <- file.path(
  RESULT_ROOT, "Stage1_3_1_DATA614_Global_Feature_Network"
)
STAGE1313_DIR <- file.path(
  RESULT_ROOT,
  "Stage1_3_1_3_DATA614_Influential_Sample_Robust_Network_Validation"
)

OUT_DIR <- file.path(
  RESULT_ROOT,
  "Stage1_3_2_1_DATA614_Chemical_Identity_Annotation_QC_v1_0_5"
)

OUTPUT_DIRS <- c(
  "00_INPUT_AUDIT",
  "01_FORMULA_AND_REFERENCE_QC",
  "02_MASS_MATCH_CANDIDATES",
  "03_NAD_RELATED_CANDIDATES",
  "04_ISOTOPE_AND_DUPLICATE_AUDIT",
  "05_FROZEN_MODULE_CONTEXT",
  "06_FIGURES",
  "07_REPORT",
  "08_OBJECTS"
)
for (d in OUTPUT_DIRS) {
  dir.create(file.path(OUT_DIR, d), recursive = TRUE, showWarnings = FALSE)
}

LOG_FILE <- file.path(
  OUT_DIR, "07_REPORT", "STAGE1_3_2_1_RUN_LOG.txt"
)
if (file.exists(LOG_FILE)) file.remove(LOG_FILE)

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
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  dt <- data.table::as.data.table(x)
  if (ncol(dt) == 0L) {
    dt <- data.table(status = character(0))
  }
  data.table::fwrite(dt, path, na = "")
  invisible(path)
}

read_required <- function(path, label = basename(path)) {
  if (length(path) != 1L || is.na(path) || !file.exists(path)) {
    stop("Required input not found: ", label, "\nPath: ", path)
  }
  data.table::fread(path, data.table = TRUE, check.names = FALSE)
}

read_optional <- function(path) {
  if (length(path) != 1L || is.na(path) ||
      !nzchar(path) || !file.exists(path)) {
    return(NULL)
  }
  data.table::fread(path, data.table = TRUE, check.names = FALSE)
}

find_col <- function(x, candidates) {
  nms <- names(x)
  idx <- match(tolower(candidates), tolower(nms), nomatch = 0L)
  idx <- idx[idx > 0L]
  if (length(idx) == 0L) return(NA_character_)
  nms[idx[1L]]
}

safe_numeric <- function(x) {
  suppressWarnings(as.numeric(as.character(x)))
}

safe_flag <- function(x, default = FALSE) {
  if (is.null(x) || length(x) == 0L) {
    return(rep(default, 0L))
  }
  z <- tolower(trimws(as.character(x)))
  out <- z %in% c("true", "t", "1", "yes", "y")
  out[is.na(z) | !nzchar(z)] <- default
  out
}

cross_join <- function(a, b) {
  aa <- data.table::copy(data.table::as.data.table(a))
  bb <- data.table::copy(data.table::as.data.table(b))
  aa[, .cross_key_internal := 1L]
  bb[, .cross_key_internal := 1L]
  ans <- merge(
    aa, bb, by = ".cross_key_internal",
    allow.cartesian = TRUE, sort = FALSE
  )
  ans[, .cross_key_internal := NULL]
  ans
}

save_plot_all <- function(plot, stem, width = 10, height = 7) {
  fig_dir <- file.path(OUT_DIR, "06_FIGURES")
  dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
  ggplot2::ggsave(
    file.path(fig_dir, paste0(stem, ".pdf")),
    plot = plot, width = width, height = height, units = "in"
  )
  ggplot2::ggsave(
    file.path(fig_dir, paste0(stem, "_300dpi.png")),
    plot = plot, width = width, height = height, units = "in",
    dpi = 300, bg = "white"
  )
  ggplot2::ggsave(
    file.path(fig_dir, paste0(stem, "_600dpi.tiff")),
    plot = plot, width = width, height = height, units = "in",
    dpi = 600, compression = "lzw", bg = "white"
  )
}

log_msg("STAGE 1.3.2.1 STARTED")
log_msg("Version: ", STAGE_VERSION)
log_msg("DATA614 input: ", DATA_DIR)
log_msg("Output: ", OUT_DIR)
log_msg("Primary ion-mode assumption: ", PRIMARY_ION_MODE_ASSUMPTION)
log_msg("Opposite-mode sensitivity screen: ", SENSITIVITY_ION_MODE)
log_msg("Raw source polarity labels are audit-only and do not override the frozen Stage 1.3.2 assumption.")
log_msg("No differential, clinical, interaction, or network models will be refitted.")

# -------------------------- 4. DATA614 INPUT AUDIT -----------------------------

matrix_file <- file.path(
  DATA_DIR, "AD_processed_DATA614__primary_matrix.rds"
)
sample_file <- file.path(
  DATA_DIR, "AD_processed_DATA614__sample_map.csv"
)
annotation_file <- file.path(
  DATA_DIR, "AD_processed_DATA614__source_annotation.csv"
)

X <- as.matrix(readRDS(matrix_file))
storage.mode(X) <- "numeric"

if (is.null(rownames(X)) || is.null(colnames(X))) {
  stop("Primary matrix must have sample row names and feature column names.")
}
rownames(X) <- as.character(rownames(X))
colnames(X) <- as.character(colnames(X))

meta <- read_required(sample_file, "DATA614 sample_map")
sample_id_col <- find_col(meta, c("sample_id", "sample"))
if (is.na(sample_id_col)) {
  stop("Could not identify sample_id in sample_map.")
}
meta[, sample_id_internal := as.character(get(sample_id_col))]
if (anyDuplicated(meta$sample_id_internal)) {
  stop("Duplicate sample IDs in sample_map.")
}
if (!setequal(rownames(X), meta$sample_id_internal)) {
  stop("Matrix row names and sample_map IDs do not match exactly.")
}
meta <- meta[match(rownames(X), sample_id_internal)]
stopifnot(identical(meta$sample_id_internal, rownames(X)))

annotation_raw <- read_required(
  annotation_file, "DATA614 source_annotation"
)
feature_col <- find_col(annotation_raw, c("feature", "feature_id"))
mz_col <- find_col(
  annotation_raw, c("reported_mass", "observed_mz", "mz", "m_z")
)
rt_col <- find_col(
  annotation_raw, c("retention_time", "rt_min", "retention_time_min", "rt")
)
identity_col <- find_col(
  annotation_raw, c("chemical_identity", "metabolite", "compound")
)
# Preserve each possible source field separately. The previous Stage 1.3.2
# audit established that feature-level ion mode is not verified in this
# source; a generic polarity-like field must not be treated as acquisition
# metadata. These values are audit-only.
ion_mode_col <- find_col(annotation_raw, c("ion_mode"))
polarity_col <- find_col(annotation_raw, c("polarity"))
ionization_mode_col <- find_col(annotation_raw, c("ionization_mode"))
stable_id_col <- find_col(
  annotation_raw, c("stable_chemical_id", "chemical_id", "compound_id")
)

if (is.na(feature_col)) {
  stop("source_annotation requires feature or feature_id.")
}
if (is.na(mz_col) && is.na(rt_col)) {
  stop("source_annotation has neither a mass nor retention-time field.")
}

annotation <- data.table(
  feature_id = as.character(annotation_raw[[feature_col]]),
  observed_mz = if (!is.na(mz_col)) {
    safe_numeric(annotation_raw[[mz_col]])
  } else {
    rep(NA_real_, nrow(annotation_raw))
  },
  rt_min = if (!is.na(rt_col)) {
    safe_numeric(annotation_raw[[rt_col]])
  } else {
    rep(NA_real_, nrow(annotation_raw))
  },
  original_chemical_identity = if (!is.na(identity_col)) {
    as.character(annotation_raw[[identity_col]])
  } else {
    rep(NA_character_, nrow(annotation_raw))
  },
  original_ion_mode = if (!is.na(ion_mode_col)) {
    as.character(annotation_raw[[ion_mode_col]])
  } else {
    rep(NA_character_, nrow(annotation_raw))
  },
  original_polarity = if (!is.na(polarity_col)) {
    as.character(annotation_raw[[polarity_col]])
  } else {
    rep(NA_character_, nrow(annotation_raw))
  },
  original_ionization_mode = if (!is.na(ionization_mode_col)) {
    as.character(annotation_raw[[ionization_mode_col]])
  } else {
    rep(NA_character_, nrow(annotation_raw))
  },
  stable_chemical_id = if (!is.na(stable_id_col)) {
    as.character(annotation_raw[[stable_id_col]])
  } else {
    rep(NA_character_, nrow(annotation_raw))
  }
)

if (anyNA(annotation$feature_id) ||
    any(!nzchar(annotation$feature_id)) ||
    anyDuplicated(annotation$feature_id)) {
  stop("Feature IDs in source_annotation are missing or duplicated.")
}
if (!setequal(annotation$feature_id, colnames(X))) {
  stop("source_annotation feature IDs do not match matrix columns.")
}
annotation <- annotation[match(colnames(X), feature_id)]
stopifnot(identical(annotation$feature_id, colnames(X)))

# Recover m/z and RT from feature IDs only when source fields are unavailable.
feature_parts <- strsplit(annotation$feature_id, "_", fixed = TRUE)
parsed_mz <- vapply(feature_parts, function(z) {
  if (length(z) >= 1L) safe_numeric(z[1L]) else NA_real_
}, numeric(1))
parsed_rt <- vapply(feature_parts, function(z) {
  if (length(z) >= 2L) safe_numeric(z[2L]) else NA_real_
}, numeric(1))

idx_mz <- which(!is.finite(annotation$observed_mz))
if (length(idx_mz) > 0L) {
  annotation[idx_mz, observed_mz := parsed_mz[idx_mz]]
}
idx_rt <- which(!is.finite(annotation$rt_min))
if (length(idx_rt) > 0L) {
  annotation[idx_rt, rt_min := parsed_rt[idx_rt]]
}

if (any(!is.finite(annotation$observed_mz)) ||
    any(!is.finite(annotation$rt_min))) {
  bad <- annotation[
    !is.finite(observed_mz) | !is.finite(rt_min),
    .(feature_id, observed_mz, rt_min)
  ]
  write_dt(
    bad,
    file.path(OUT_DIR, "00_INPUT_AUDIT", "FEATURES_WITH_MISSING_MZ_OR_RT.csv")
  )
  stop("m/z or RT could not be recovered for all features.")
}

if (!setequal(rownames(X), meta$sample_id_internal)) {
  stop("Sample alignment failed after ordering.")
}
if (!setequal(colnames(X), annotation$feature_id)) {
  stop("Feature alignment failed after ordering.")
}

# Interpret source mode-like text conservatively.
# The DATA614 source_annotation currently contains the literal note:
# "not marked; count equals 607 positive-mode features in article".
# This is NOT an acquisition-polarity record. In particular, the hyphen in
# "positive-mode" must never be interpreted as a negative-ion sign.
coalesce_nonempty <- function(...) {
  vals <- list(...)
  out <- rep(NA_character_, length(vals[[1L]]))
  for (v in vals) {
    vv <- trimws(as.character(v))
    use <- (is.na(out) | !nzchar(out)) & !is.na(vv) & nzchar(vv)
    out[use] <- vv[use]
  }
  out
}

mode_raw <- tolower(trimws(coalesce_nonempty(
  annotation$original_ion_mode,
  annotation$original_polarity,
  annotation$original_ionization_mode
)))

mode_norm <- rep(NA_character_, nrow(annotation))

# Explicitly detect non-documentation statements before searching for
# positive/negative words embedded in explanatory prose.
mode_not_documented <- !is.na(mode_raw) & grepl(
  "\\bnot\\s+(marked|specified|reported|documented|provided)\\b|\\bnot\\s+available\\b|\\bunreported\\b|\\bunspecified\\b|\\bunknown\\b",
  mode_raw,
  perl = TRUE
)

# Only explicit mode labels are normalized. A generic hyphen is NOT a
# negative-ion indicator. Negative mode requires an explicit word/token.
idx_both <- !mode_not_documented & !is.na(mode_raw) & grepl(
  "\\bboth\\b|\\bdual\\b|\\bpositive\\s*(and|/)\\s*negative\\b|\\bnegative\\s*(and|/)\\s*positive\\b",
  mode_raw,
  perl = TRUE
)

idx_pos <- !mode_not_documented & !idx_both & !is.na(mode_raw) & grepl(
  "\\bpositive\\b|\\bpos\\b|\\bESI\\s*\\+\\s*$|\\bAPCI\\s*\\+\\s*$|\\(\\s*\\+\\s*\\)|\\[\\s*\\+\\s*\\]",
  mode_raw,
  perl = TRUE
)

idx_neg <- !mode_not_documented & !idx_both & !is.na(mode_raw) & grepl(
  "\\bnegative\\b|\\bneg\\b|\\bESI\\s*-\\s*$|\\bAPCI\\s*-\\s*$|\\(\\s*-\\s*\\)|\\[\\s*-\\s*\\]",
  mode_raw,
  perl = TRUE
)

mode_norm[idx_pos] <- "positive"
mode_norm[idx_neg] <- "negative"
mode_norm[idx_both] <- "both"

mode_status <- rep("missing_or_unrecognized", nrow(annotation))
mode_status[mode_not_documented] <- "explicitly_not_marked"
mode_status[!mode_not_documented & !is.na(mode_norm)] <- "explicit_mode_label_in_source_text"

annotation[, source_ion_mode_normalized := mode_norm]
annotation[, source_ion_mode_status := mode_status]

# No feature-level acquisition record is present in the supplied source
# annotation. Therefore none of these values is treated as verified mode.
annotation[, ion_mode_documented := FALSE]
annotation[, analysis_ion_mode := PRIMARY_ION_MODE_ASSUMPTION]
annotation[, ion_mode_assignment :=
  paste0(
    "Provisional Stage 1.3.2 working assumption: ",
    PRIMARY_ION_MODE_ASSUMPTION,
    " (acquisition polarity unverified; both-mode screening required)"
  )]
annotation[, ion_mode_conflict := (
  !is.na(source_ion_mode_normalized) &
    source_ion_mode_normalized %in% c("positive", "negative") &
    source_ion_mode_normalized != PRIMARY_ION_MODE_ASSUMPTION
)]

if (nrow(X) != EXPECTED_N_SAMPLES ||
    ncol(X) != EXPECTED_N_FEATURES) {
  log_msg(
    "WARNING: expected ", EXPECTED_N_SAMPLES, " x ", EXPECTED_N_FEATURES,
    "; observed ", nrow(X), " x ", ncol(X), "."
  )
}

# Diagnosis source selection:
# 1. Prefer the original clinical field "Diagnostic".
# 2. Use "group" only if the original field is unavailable.
# 3. Audit "group" as an auxiliary field; do not require it to contain
#    standard diagnosis labels when "Diagnostic" is present.
diag_col <- if ("Diagnostic" %in% names(meta)) {
  "Diagnostic"
} else if ("group" %in% names(meta)) {
  "group"
} else {
  stop("DATA614 sample_map must contain 'Diagnostic' or 'group'.")
}

normalize_diagnosis <- function(x) {
  # IMPORTANT: lowercase BEFORE applying [a-z0-9].
  # Otherwise uppercase A-Z characters are deleted by the regex.
  dx_raw <- trimws(as.character(x))
  dx_lower <- tolower(dx_raw)
  dx <- gsub(
    "[^a-z0-9]", "", dx_lower, perl = TRUE
  )
  out <- rep(NA_character_, length(dx))
  out[dx %in% c("control", "hc", "healthycontrol", "normal")] <- "Control"
  out[dx %in% c("mci", "mildcognitiveimpairment")] <- "MCI"
  out[dx %in% c(
    "ad", "alzheimersdisease", "alzheimerdisease"
  )] <- "AD"
  out
}

# Self-test the three diagnosis labels documented in the DATA614 audit.
diagnosis_test_input <- c(
  "Alzheimer's Disease",
  "Mild Cognitive Impairment",
  "Control"
)
diagnosis_test_expected <- c("AD", "MCI", "Control")
diagnosis_test_observed <- normalize_diagnosis(diagnosis_test_input)

if (!identical(diagnosis_test_observed, diagnosis_test_expected)) {
  stop(
    "Diagnosis normalization self-test failed. Observed: ",
    paste(diagnosis_test_observed, collapse = "/")
  )
}

# Normalize the selected original clinical diagnosis field.
dx_std <- normalize_diagnosis(meta[[diag_col]])

# Save the source-to-standardized diagnosis crosswalk before validation.
diagnosis_source_crosswalk <- data.table(
  raw_diagnosis = as.character(meta[[diag_col]]),
  diagnosis_std = dx_std
)[
  , .N, by = .(raw_diagnosis, diagnosis_std)
][order(raw_diagnosis)]

write_dt(
  diagnosis_source_crosswalk,
  file.path(
    OUT_DIR, "00_INPUT_AUDIT",
    "DIAGNOSIS_SOURCE_CROSSWALK.csv"
  )
)

# Audit the auxiliary group field independently. Unrecognized group labels
# are recorded but are not allowed to invalidate a valid Diagnostic field.
if ("group" %in% names(meta)) {
  dx_group <- normalize_diagnosis(meta[["group"]])

  group_field_crosswalk <- data.table(
    group_raw = as.character(meta[["group"]]),
    group_normalized = dx_group
  )[
    , .N, by = .(group_raw, group_normalized)
  ][order(group_raw)]

  write_dt(
    group_field_crosswalk,
    file.path(
      OUT_DIR, "00_INPUT_AUDIT",
      "GROUP_FIELD_CROSSWALK.csv"
    )
  )

  # If group contains recognizable diagnosis labels, compare them with
  # Diagnostic. Unrecognized auxiliary codes remain an audit-only finding.
  if ("Diagnostic" %in% names(meta)) {
    dx_diagnostic <- normalize_diagnosis(meta[["Diagnostic"]])
    comparable <- !is.na(dx_group) & !is.na(dx_diagnostic)
    mismatch <- comparable & dx_group != dx_diagnostic

    if (any(mismatch)) {
      mismatch_table <- data.table(
        sample_id = as.character(meta$sample_id[mismatch]),
        Diagnostic_raw = as.character(meta[["Diagnostic"]][mismatch]),
        Diagnostic_standardized = dx_diagnostic[mismatch],
        group_raw = as.character(meta[["group"]][mismatch]),
        group_standardized = dx_group[mismatch]
      )

      write_dt(
        mismatch_table,
        file.path(
          OUT_DIR, "00_INPUT_AUDIT",
          "DIAGNOSIS_GROUP_MISMATCH.csv"
        )
      )

      stop(
        "Recognizable 'group' labels conflict with 'Diagnostic'. ",
        "See DIAGNOSIS_GROUP_MISMATCH.csv."
      )
    }
  }
}

# The original Diagnostic field must be fully interpretable. Do not silently
# replace missing/unknown clinical diagnoses with auxiliary group values.
if (anyNA(dx_std)) {
  bad <- unique(
    as.character(meta[[diag_col]])[is.na(dx_std)]
  )

  write_dt(
    data.table(unmapped_diagnosis = bad),
    file.path(
      OUT_DIR, "00_INPUT_AUDIT",
      "UNMAPPED_DIAGNOSIS_LABELS.csv"
    )
  )

  stop(
    "Unmapped original diagnosis labels detected; ",
    "see UNMAPPED_DIAGNOSIS_LABELS.csv."
  )
}

diagnosis_counts <- data.table(diagnosis = dx_std)[
  , .N, by = diagnosis
][order(match(diagnosis, c("Control", "MCI", "AD")))]

observed_group_counts <- setNames(
  diagnosis_counts$N, diagnosis_counts$diagnosis
)

for (grp in names(EXPECTED_GROUP_COUNTS)) {
  observed_n <- if (grp %in% names(observed_group_counts)) {
    as.integer(observed_group_counts[[grp]])
  } else {
    0L
  }

  if (observed_n != EXPECTED_GROUP_COUNTS[[grp]]) {
    stop(
      "DATA614 diagnosis count mismatch for ", grp,
      ": expected ", EXPECTED_GROUP_COUNTS[[grp]],
      ", observed ", observed_n, "."
    )
  }
}
log_msg(
  "Diagnosis normalization passed: Control/MCI/AD = ",
  paste(
    as.integer(observed_group_counts[c("Control", "MCI", "AD")]),
    collapse = "/"
  ),
  "; source field = ", diag_col, "."
)

feature_base <- annotation[, .(
  feature_id,
  observed_mz,
  rt_min,
  original_chemical_identity,
  original_ion_mode,
  original_polarity,
  original_ionization_mode,
  source_ion_mode_normalized,
  source_ion_mode_status,
  ion_mode_documented,
  analysis_ion_mode,
  ion_mode_assignment,
  ion_mode_conflict,
  stable_chemical_id
)]

write_dt(
  data.table(
    n_samples = nrow(X),
    n_features = ncol(X),
    expected_samples = EXPECTED_N_SAMPLES,
    expected_features = EXPECTED_N_FEATURES,
    m_z_min = min(feature_base$observed_mz),
    m_z_median = median(feature_base$observed_mz),
    m_z_max = max(feature_base$observed_mz),
    rt_min = min(feature_base$rt_min),
    rt_median = median(feature_base$rt_min),
    rt_max = max(feature_base$rt_min),
    n_ion_mode_documented = sum(feature_base$ion_mode_documented),
    n_ion_mode_assumed = sum(!feature_base$ion_mode_documented),
    n_source_mode_explicitly_not_marked = sum(
      feature_base$source_ion_mode_status == "explicitly_not_marked",
      na.rm = TRUE
    ),
    n_raw_mode_conflict_with_primary_assumption = sum(
      feature_base$ion_mode_conflict, na.rm = TRUE
    ),
    primary_ion_mode_assumption = PRIMARY_ION_MODE_ASSUMPTION,
    sensitivity_ion_mode = SENSITIVITY_ION_MODE,
    raw_mode_field_names = paste(
      na.omit(c(
        if (!is.na(ion_mode_col)) ion_mode_col,
        if (!is.na(polarity_col)) polarity_col,
        if (!is.na(ionization_mode_col)) ionization_mode_col
      )),
      collapse = ";"
    ),
    n_original_identity_unresolved = sum(
      is.na(feature_base$original_chemical_identity) |
        grepl(
          "unresolved|unknown|not identified",
          feature_base$original_chemical_identity,
          ignore.case = TRUE
        ),
      na.rm = TRUE
    )
  ),
  file.path(OUT_DIR, "00_INPUT_AUDIT", "DATA614_INPUT_VALIDATION.csv")
)
write_dt(
  feature_base,
  file.path(OUT_DIR, "00_INPUT_AUDIT", "ALIGNED_FEATURE_COORDINATES.csv")
)
write_dt(
  diagnosis_counts,
  file.path(OUT_DIR, "00_INPUT_AUDIT", "DIAGNOSIS_COUNTS.csv")
)
write_dt(
  feature_base[, .(
    n_features = .N,
    n_raw_mode_conflicts = sum(ion_mode_conflict, na.rm = TRUE),
    ion_mode_documented_n = sum(ion_mode_documented, na.rm = TRUE)
  ), by = .(
    source_ion_mode_normalized,
    analysis_ion_mode,
    ion_mode_assignment
  )],
  file.path(OUT_DIR, "00_INPUT_AUDIT", "ION_MODE_AUDIT.csv")
)
write_dt(
  feature_base[, .(
    n_features = .N
  ), by = .(
    original_ion_mode,
    original_polarity,
    original_ionization_mode,
    source_ion_mode_normalized,
    source_ion_mode_status,
    ion_mode_documented
  )],
  file.path(OUT_DIR, "00_INPUT_AUDIT", "ION_MODE_SOURCE_STATUS.csv")
)
write_dt(
  feature_base[
    ion_mode_conflict == TRUE,
    .(
      feature_id,
      original_ion_mode,
      original_polarity,
      original_ionization_mode,
      source_ion_mode_normalized,
      primary_assumption = analysis_ion_mode,
      interpretation = "Raw polarity-like label conflicts with frozen Stage 1.3.2 assumption; verify original acquisition record"
    )
  ],
  file.path(OUT_DIR, "00_INPUT_AUDIT", "ION_MODE_CONFLICT_REVIEW.csv")
)
write_dt(
  data.table(
    diagnosis_source_field = diag_col,
    diagnosis = c("Control", "MCI", "AD"),
    n = as.integer(
      observed_group_counts[c("Control", "MCI", "AD")]
    ),
    expected_n = as.integer(
      EXPECTED_GROUP_COUNTS[c("Control", "MCI", "AD")]
    )
  ),
  file.path(OUT_DIR, "00_INPUT_AUDIT", "DIAGNOSIS_COUNTS_VALIDATED.csv")
)

log_msg(
  "Input validation passed: ", nrow(X), " samples x ",
  ncol(X), " features; diagnosis counts Control/MCI/AD = ",
  paste(as.integer(observed_group_counts[c("Control", "MCI", "AD")]), collapse = "/"),
  "."
)
log_msg(
  "Provisional primary screening mode: ", PRIMARY_ION_MODE_ASSUMPTION,
  "; opposite-mode screening: ", SENSITIVITY_ION_MODE,
  "; acquisition polarity verified: ",
  sum(feature_base$ion_mode_documented), "/", nrow(feature_base),
  "; explicitly not marked in source annotation: ",
  sum(feature_base$source_ion_mode_status == "explicitly_not_marked", na.rm = TRUE),
  "; parsed source-label conflicts: ",
  sum(feature_base$ion_mode_conflict, na.rm = TRUE),
  "."
)

# ---------------------- 5. REFERENCE LIBRARY IMPORT ----------------------------

REFERENCE_FROM_STAGE132 <- file.path(
  STAGE132_DIR,
  "01_FEATURE_ANNOTATION",
  "CURATED_REFERENCE_LIBRARY_USED.csv"
)
CUSTOM_REFERENCE_FILE <- Sys.getenv(
  "DATA614_REFERENCE_LIBRARY_FILE",
  unset = file.path(DATA_DIR, "DATA614_custom_metabolite_reference.csv")
)

reference_parts <- list()
if (file.exists(REFERENCE_FROM_STAGE132)) {
  ref0 <- read_required(
    REFERENCE_FROM_STAGE132,
    "Frozen Stage 1.3.2 curated reference library"
  )
  ref0[, reference_source := if ("reference_source" %in% names(ref0)) {
    as.character(reference_source)
  } else {
    "Stage 1.3.2 frozen reference library"
  }]
  reference_parts[[length(reference_parts) + 1L]] <- ref0
}
custom_ref <- read_optional(CUSTOM_REFERENCE_FILE)
if (!is.null(custom_ref)) {
  custom_ref[, reference_source := "User-supplied expanded reference"]
  reference_parts[[length(reference_parts) + 1L]] <- custom_ref
}

if (length(reference_parts) == 0L) {
  stop(
    "No reference library found. Expected either:\n",
    REFERENCE_FROM_STAGE132, "\nor\n", CUSTOM_REFERENCE_FILE,
    "\nRun Stage 1.3.2 first or provide DATA614_custom_metabolite_reference.csv."
  )
}

reference <- data.table::rbindlist(
  reference_parts, use.names = TRUE, fill = TRUE
)

compound_col <- find_col(reference, c("compound", "metabolite", "name"))
formula_col <- find_col(reference, c("formula", "molecular_formula"))
if (is.na(compound_col) || is.na(formula_col)) {
  stop("Reference library must contain compound and formula columns.")
}
if (compound_col != "compound") {
  setnames(reference, compound_col, "compound")
}
if (formula_col != "formula") {
  setnames(reference, formula_col, "formula")
}

optional_reference_cols <- c(
  "pathway_primary", "pathway_secondary", "pathway_role", "aliases",
  "HMDB_ID", "KEGG_ID", "PubChem_CID", "reference_rt_min",
  "reference_rt_tolerance_min", "allow_dehydration",
  "allow_formate_adduct", "allow_acetate_adduct",
  "allow_chloride_adduct", "allow_sodium_deprotonation",
  "intrinsic_cation"
)
for (cc in optional_reference_cols) {
  if (!cc %in% names(reference)) reference[, (cc) := NA_character_]
}
if (!"reference_source" %in% names(reference)) {
  reference[, reference_source := "Unspecified reference source"]
}

for (cc in c(
  "compound", "formula", "pathway_primary", "pathway_secondary",
  "pathway_role", "aliases", "HMDB_ID", "KEGG_ID",
  "PubChem_CID", "reference_source"
)) {
  reference[, (cc) := trimws(as.character(get(cc)))]
}

reference[, allow_dehydration_flag := safe_flag(
  allow_dehydration, default = FALSE
)]
reference[, allow_formate_flag := safe_flag(
  allow_formate_adduct, default = FALSE
)]
reference[, allow_acetate_flag := safe_flag(
  allow_acetate_adduct, default = FALSE
)]
reference[, allow_chloride_flag := safe_flag(
  allow_chloride_adduct, default = FALSE
)]
reference[, allow_sodium_deprotonation_flag := safe_flag(
  allow_sodium_deprotonation, default = FALSE
)]
reference[, intrinsic_cation_flag := safe_flag(
  intrinsic_cation, default = FALSE
)]
# Retain the compound-specific intrinsic-cation handling from the previous
# Stage 1.3.2 workflow; do not generalize [M]+ to neutral compounds.
reference[
  tolower(compound) %in% c("nicotinamide riboside", "nr"),
  intrinsic_cation_flag := TRUE
]

# ------------------------- 6. FORMULA VALIDATION -------------------------------

atomic_mass <- c(
  C = 12.00000000000,
  H = 1.00782503223,
  N = 14.00307400443,
  O = 15.99491461957,
  P = 30.97376199842,
  S = 31.97207117440,
  F = 18.99840316273,
  Cl = 34.96885268200,
  Br = 78.91833760000,
  I = 126.90446800000,
  Na = 22.98976928200,
  K = 38.96370648640,
  Mg = 23.98504169700,
  Ca = 39.96259086300,
  Fe = 55.93493633000
)

parse_formula_one <- function(formula_text) {
  f <- gsub("[[:space:]]+", "", as.character(formula_text))
  if (length(f) == 0L || is.na(f) || !nzchar(f)) {
    return(list(
      formula_valid = FALSE,
      neutral_exact_mass = NA_real_,
      formula_DBE = NA_real_,
      n_C = NA_real_, n_H = NA_real_, n_N = NA_real_,
      n_O = NA_real_, n_halogen = NA_real_,
      formula_qc_status = "Missing formula",
      formula_qc_reason = "Formula is missing"
    ))
  }

  pattern <- "([A-Z][a-z]?)([0-9]*)"
  starts <- gregexpr(pattern, f, perl = TRUE)[[1L]]
  if (length(starts) == 1L && starts[1L] == -1L) {
    return(list(
      formula_valid = FALSE,
      neutral_exact_mass = NA_real_,
      formula_DBE = NA_real_,
      n_C = NA_real_, n_H = NA_real_, n_N = NA_real_,
      n_O = NA_real_, n_halogen = NA_real_,
      formula_qc_status = "Invalid formula syntax",
      formula_qc_reason = "No valid element/count tokens"
    ))
  }

  tokens <- regmatches(f, list(starts))[[1L]]
  if (paste(tokens, collapse = "") != f) {
    return(list(
      formula_valid = FALSE,
      neutral_exact_mass = NA_real_,
      formula_DBE = NA_real_,
      n_C = NA_real_, n_H = NA_real_, n_N = NA_real_,
      n_O = NA_real_, n_halogen = NA_real_,
      formula_qc_status = "Invalid formula syntax",
      formula_qc_reason = "Formula contains unsupported characters or groups"
    ))
  }

  elements <- sub(pattern, "\\1", tokens, perl = TRUE)
  count_text <- sub(pattern, "\\2", tokens, perl = TRUE)
  counts <- suppressWarnings(as.numeric(count_text))
  counts[is.na(counts) | counts == 0] <- 1

  if (any(!elements %in% names(atomic_mass))) {
    unsupported <- unique(elements[!elements %in% names(atomic_mass)])
    return(list(
      formula_valid = FALSE,
      neutral_exact_mass = NA_real_,
      formula_DBE = NA_real_,
      n_C = NA_real_, n_H = NA_real_, n_N = NA_real_,
      n_O = NA_real_, n_halogen = NA_real_,
      formula_qc_status = "Unsupported element",
      formula_qc_reason = paste(unsupported, collapse = ";")
    ))
  }

  element_counts <- setNames(rep(0, length(atomic_mass)), names(atomic_mass))
  for (i in seq_along(elements)) {
    element_counts[elements[i]] <- element_counts[elements[i]] + counts[i]
  }

  exact_mass <- sum(atomic_mass[elements] * counts)
  nC <- unname(element_counts["C"])
  nH <- unname(element_counts["H"])
  nN <- unname(element_counts["N"])
  nO <- unname(element_counts["O"])
  nX <- sum(element_counts[c("F", "Cl", "Br", "I")])
  dbe <- (2 * nC + 2 + nN - nH - nX) / 2

  if (!is.finite(exact_mass) || exact_mass <= 0) {
    qc_status <- "Invalid formula mass"
    qc_reason <- "Calculated neutral exact mass is non-positive or non-finite"
    valid <- FALSE
  } else if (dbe < -0.5) {
    qc_status <- "Formula requires review"
    qc_reason <- "Negative DBE is inconsistent with a conventional neutral organic formula"
    valid <- FALSE
  } else {
    qc_status <- "Syntactically valid"
    qc_reason <- "Formula parsed; DBE is not a structure confirmation"
    valid <- TRUE
  }

  list(
    formula_valid = valid,
    neutral_exact_mass = exact_mass,
    formula_DBE = dbe,
    n_C = nC, n_H = nH, n_N = nN,
    n_O = nO, n_halogen = nX,
    formula_qc_status = qc_status,
    formula_qc_reason = qc_reason
  )
}

formula_results <- data.table::rbindlist(
  lapply(reference$formula, parse_formula_one),
  fill = TRUE
)
# Recompute formula-derived fields without retaining duplicate old columns.
derived_formula_cols <- c(
  "neutral_exact_mass", "formula_DBE", "n_C", "n_H", "n_N",
  "n_O", "n_halogen", "formula_valid", "formula_qc_status",
  "formula_qc_reason"
)
for (cc in intersect(derived_formula_cols, names(reference))) {
  reference[, (cc) := NULL]
}
reference <- cbind(reference, formula_results)

reference[, formula_key := toupper(gsub("[[:space:]]+", "", formula))]
reference <- unique(
  reference,
  by = c("compound", "formula_key", "pathway_primary", "reference_source")
)

formula_qc <- reference[, .(
  compound, formula, neutral_exact_mass, formula_DBE,
  n_C, n_H, n_N, n_O, n_halogen,
  formula_valid, formula_qc_status, formula_qc_reason,
  reference_source
)]
write_dt(
  formula_qc,
  file.path(
    OUT_DIR, "01_FORMULA_AND_REFERENCE_QC",
    "REFERENCE_LIBRARY_FORMULA_QC.csv"
  )
)
write_dt(
  reference,
  file.path(
    OUT_DIR, "01_FORMULA_AND_REFERENCE_QC",
    "REFERENCE_LIBRARY_USED_WITH_FORMULA_QC.csv"
  )
)

reference_valid <- reference[
  formula_valid == TRUE &
    is.finite(neutral_exact_mass) &
    neutral_exact_mass > 0
]
if (nrow(reference_valid) == 0L) {
  stop("No chemically parseable reference formulas remain after formula QC.")
}

log_msg(
  "Reference library entries: ", nrow(reference),
  "; formula-valid entries: ", nrow(reference_valid),
  "; formula-invalid/review entries: ",
  nrow(reference) - nrow(reference_valid)
)

# ------------------------- 7. CHEMICALLY RESTRICTED ADDUCTS --------------------

PROTON_MASS <- 1.007276466621
ELECTRON_MASS <- 0.000548579909
WATER_MASS <- 18.010564684
SODIUM_ION_MASS <- 22.989218
POTASSIUM_ION_MASS <- 38.963158
AMMONIUM_ION_MASS <- 18.033823
CHLORIDE_ION_MASS <- 34.969402
FORMATE_ION_MASS <- 44.998203
ACETATE_ION_MASS <- 59.013853

adduct_definitions <- data.table(
  ion_mode = c(
    "positive", "positive", "positive", "positive",
    "positive", "positive", "negative", "negative",
    "negative", "negative", "negative", "negative",
    "negative", "negative"
  ),
  adduct = c(
    "[M+H]+", "[M+Na]+", "[M+K]+", "[M+NH4]+",
    "[M+2H]2+", "[M+3H]3+",
    "[M-H]-", "[M-2H]2-", "[M-3H]3-",
    "[M+Cl]-", "[M+HCOO]-", "[M+CH3COO]-",
    "[M+Na-2H]-", "[M+H-H2O]+"
  ),
  mass_shift = c(
    PROTON_MASS, SODIUM_ION_MASS, POTASSIUM_ION_MASS,
    AMMONIUM_ION_MASS, 2 * PROTON_MASS, 3 * PROTON_MASS,
    -PROTON_MASS, -2 * PROTON_MASS, -3 * PROTON_MASS,
    CHLORIDE_ION_MASS, FORMATE_ION_MASS, ACETATE_ION_MASS,
    SODIUM_ION_MASS - 2 * PROTON_MASS,
    PROTON_MASS - WATER_MASS
  ),
  charge_abs = c(1, 1, 1, 1, 2, 3, 1, 2, 3, 1, 1, 1, 1, 1),
  adduct_tier = c(
    "Common positive-mode hypothesis",
    "Common positive-mode hypothesis",
    "Common positive-mode hypothesis",
    "Mobile-phase-dependent hypothesis",
    "Common positive-mode hypothesis",
    "Common positive-mode hypothesis",
    "Common negative-mode hypothesis",
    "Common negative-mode hypothesis",
    "Common negative-mode hypothesis",
    "Conditional: chloride source required",
    "Conditional: formate source required",
    "Conditional: acetate source required",
    "Conditional: sodium and deprotonation chemistry",
    "Restricted: compound-specific dehydration evidence required"
  ),
  required_flag = c(
    "", "", "", "", "", "", "", "", "",
    "allow_chloride_flag", "allow_formate_flag",
    "allow_acetate_flag", "allow_sodium_deprotonation_flag",
    "allow_dehydration_flag"
  )
)

# Intrinsic [M]+ is permitted only for a reference entry explicitly flagged
# as an intrinsic cation (including the curated nicotinamide-riboside rule).
adduct_definitions <- data.table::rbindlist(
  list(
    adduct_definitions,
    data.table(
      ion_mode = "positive",
      adduct = "[M]+",
      mass_shift = -ELECTRON_MASS,
      charge_abs = 1,
      adduct_tier = "Compound-specific intrinsic cation",
      required_flag = "intrinsic_cation_flag"
    )
  ),
  use.names = TRUE,
  fill = TRUE
)

# The water-loss adduct is never applied by default. It is enabled only when
# a compound-specific reference flag is explicitly TRUE and the formula has O.
# This specifically prevents the prior chemically impossible Spermine
# [M+H-H2O]+ match because Spermine contains no oxygen.

# ------------------------- 8. MASS-COMPATIBLE SCREEN ---------------------------

empty_candidate_table <- function() {
  data.table(
    feature_id = character(),
    observed_mz = numeric(),
    rt_min = numeric(),
    original_chemical_identity = character(),
    original_ion_mode = character(),
    source_ion_mode_normalized = character(),
    source_ion_mode_status = character(),
    ion_mode_documented = logical(),
    analysis_ion_mode = character(),
    ion_mode_assignment = character(),
    compound = character(),
    formula = character(),
    formula_key = character(),
    neutral_exact_mass = numeric(),
    formula_DBE = numeric(),
    n_O = numeric(),
    pathway_primary = character(),
    pathway_secondary = character(),
    pathway_role = character(),
    aliases = character(),
    HMDB_ID = character(),
    KEGG_ID = character(),
    PubChem_CID = character(),
    reference_source = character(),
    adduct = character(),
    ion_mode = character(),
    charge_abs = numeric(),
    theoretical_mz = numeric(),
    ppm_error = numeric(),
    abs_ppm_error = numeric(),
    adduct_tier = character(),
    screen_label = character(),
    annotation_evidence = character(),
    identity_confirmed = logical(),
    reference_rt_available = logical(),
    rt_abs_difference_min = numeric(),
    rt_reference_compatible = logical()
  )
}

screen_candidates <- function(feature_table, mode, screen_label) {
  if (nrow(feature_table) == 0L) {
    return(empty_candidate_table())
  }

  ad <- adduct_definitions[ion_mode == mode]
  base <- cross_join(feature_table, reference_valid)
  joined <- cross_join(base, ad)

  allowed <- rep(TRUE, nrow(joined))
  has_flag <- !is.na(joined$required_flag) &
    nzchar(joined$required_flag)

  if (any(has_flag)) {
    idx <- which(has_flag)
    for (ii in idx) {
      flag_name <- joined$required_flag[ii]
      allowed[ii] <- if (flag_name %in% names(joined)) {
        isTRUE(joined[[flag_name]][ii])
      } else {
        FALSE
      }
    }
  }

  # Water-loss is additionally forbidden when the formula has no oxygen.
  water_loss_rows <- joined$adduct == "[M+H-H2O]+"
  if (any(water_loss_rows)) {
    allowed[water_loss_rows] <- allowed[water_loss_rows] &
      joined$n_O[water_loss_rows] >= 1
  }

  joined <- joined[allowed]
  if (nrow(joined) == 0L) return(empty_candidate_table())

  joined[, theoretical_mz := (
    neutral_exact_mass + mass_shift
  ) / charge_abs]
  joined <- joined[
    is.finite(theoretical_mz) & theoretical_mz > 0
  ]
  if (nrow(joined) == 0L) return(empty_candidate_table())
  joined[, ppm_error := (
    observed_mz - theoretical_mz
  ) / theoretical_mz * 1e6]
  joined[, abs_ppm_error := abs(ppm_error)]
  joined[, `:=`(
    screen_label = screen_label,
    annotation_evidence = "Level 4: exact-mass/adduct compatibility only",
    identity_confirmed = FALSE,
    reference_rt_available = FALSE,
    rt_abs_difference_min = NA_real_
  )]

  # Optional reference retention-time evidence, if supplied.
  if ("reference_rt_min" %in% names(joined)) {
    joined[, reference_rt_min_numeric := safe_numeric(reference_rt_min)]
    joined[, reference_rt_available :=
      is.finite(reference_rt_min_numeric)]
    joined[, rt_abs_difference_min := fifelse(
      reference_rt_available,
      abs(rt_min - reference_rt_min_numeric),
      NA_real_
    )]
    if ("reference_rt_tolerance_min" %in% names(joined)) {
      joined[, rt_reference_compatible := fifelse(
        reference_rt_available &
          is.finite(safe_numeric(reference_rt_tolerance_min)),
        rt_abs_difference_min <= safe_numeric(reference_rt_tolerance_min),
        NA
      )]
    } else {
      joined[, rt_reference_compatible := NA]
    }
  } else {
    joined[, rt_reference_compatible := NA]
  }

  joined[, .(
    feature_id, observed_mz, rt_min,
    original_chemical_identity, original_ion_mode,
    source_ion_mode_normalized, source_ion_mode_status,
    ion_mode_documented, analysis_ion_mode, ion_mode_assignment,
    compound, formula, formula_key, neutral_exact_mass,
    formula_DBE, n_O, pathway_primary, pathway_secondary,
    pathway_role, aliases, HMDB_ID, KEGG_ID, PubChem_CID,
    reference_source, adduct, ion_mode, charge_abs,
    theoretical_mz, ppm_error, abs_ppm_error,
    adduct_tier, screen_label, annotation_evidence,
    identity_confirmed, reference_rt_available,
    rt_abs_difference_min, rt_reference_compatible
  )]
}

feature_primary <- copy(feature_base)
feature_primary[, analysis_ion_mode := PRIMARY_ION_MODE_ASSUMPTION]
candidate_primary_parts <- list()
primary_features <- feature_primary[
  analysis_ion_mode == PRIMARY_ION_MODE_ASSUMPTION
]
candidate_primary_parts[[PRIMARY_ION_MODE_ASSUMPTION]] <- screen_candidates(
  primary_features,
  PRIMARY_ION_MODE_ASSUMPTION,
  paste0("Primary_assumption_", PRIMARY_ION_MODE_ASSUMPTION)
)
candidate_primary_all <- if (length(candidate_primary_parts) > 0L) {
  data.table::rbindlist(
    candidate_primary_parts, use.names = TRUE, fill = TRUE
  )
} else {
  empty_candidate_table()
}

# Opposite-mode sensitivity is run on the complete feature universe because
# source polarity-like fields are not verified acquisition metadata.
unknown_mode_features <- copy(feature_base)
sensitivity_mode <- SENSITIVITY_ION_MODE
unknown_mode_features[, analysis_ion_mode := sensitivity_mode]
unknown_mode_features[, ion_mode_assignment := paste0(
  "Opposite-mode sensitivity screen: ", sensitivity_mode,
  " (not verified by acquisition metadata)"
)]
candidate_sensitivity_all <- screen_candidates(
  unknown_mode_features,
  sensitivity_mode,
  paste0("Opposite_mode_sensitivity_", sensitivity_mode)
)

candidate_primary_5ppm <- candidate_primary_all[
  abs_ppm_error <= PPM_PRIMARY
]
candidate_primary_10ppm <- candidate_primary_all[
  abs_ppm_error <= PPM_SENSITIVITY
]
candidate_sensitivity_5ppm <- candidate_sensitivity_all[
  abs_ppm_error <= PPM_PRIMARY
]
candidate_sensitivity_10ppm <- candidate_sensitivity_all[
  abs_ppm_error <= PPM_SENSITIVITY
]

# Formula/isomer ambiguity is retained, not resolved by mass alone.
formula_ambiguity <- reference_valid[, .(
  n_reference_compounds_same_formula = uniqueN(compound),
  same_formula_compounds = paste(
    sort(unique(compound)), collapse = ";"
  )
), by = formula_key]

add_ambiguity <- function(tab) {
  if (nrow(tab) == 0L) return(tab)
  merge(
    tab, formula_ambiguity,
    by = "formula_key", all.x = TRUE, sort = FALSE
  )
}
candidate_primary_5ppm <- add_ambiguity(candidate_primary_5ppm)
candidate_primary_10ppm <- add_ambiguity(candidate_primary_10ppm)
candidate_sensitivity_5ppm <- add_ambiguity(candidate_sensitivity_5ppm)
candidate_sensitivity_10ppm <- add_ambiguity(candidate_sensitivity_10ppm)

write_dt(
  candidate_primary_5ppm,
  file.path(
    OUT_DIR, "02_MASS_MATCH_CANDIDATES",
    "PRIMARY_MODE_MASS_MATCH_CANDIDATES_5PPM.csv"
  )
)
write_dt(
  candidate_primary_10ppm,
  file.path(
    OUT_DIR, "02_MASS_MATCH_CANDIDATES",
    "PRIMARY_MODE_MASS_MATCH_CANDIDATES_10PPM.csv"
  )
)
write_dt(
  candidate_sensitivity_5ppm,
  file.path(
    OUT_DIR, "02_MASS_MATCH_CANDIDATES",
    "OPPOSITE_MODE_SENSITIVITY_CANDIDATES_5PPM.csv"
  )
)
write_dt(
  candidate_sensitivity_10ppm,
  file.path(
    OUT_DIR, "02_MASS_MATCH_CANDIDATES",
    "OPPOSITE_MODE_SENSITIVITY_CANDIDATES_10PPM.csv"
  )
)

# ------------------------- 9. NAD-RELATED CANDIDATES ---------------------------

nad_core_names <- tolower(c(
  "NAD", "NAD+", "NADH", "NADP", "NADP+", "NADPH",
  "NMN", "Nicotinamide mononucleotide",
  "Nicotinamide riboside", "NR",
  "Nicotinamide", "Nicotinic acid", "Niacin",
  "NaMN", "NaAD", "Quinolinic acid"
))

classify_nad_evidence <- function(compound, pathway_primary, pathway_secondary) {
  nm <- tolower(trimws(as.character(compound)))
  p1 <- tolower(ifelse(is.na(pathway_primary), "", pathway_primary))
  p2 <- tolower(ifelse(is.na(pathway_secondary), "", pathway_secondary))
  if (nm %in% nad_core_names ||
      grepl("^nad\\+?$|^nadh$|^nadp\\+?$|^nadph$", nm)) {
    return("Direct NAD cofactor or immediate NAD precursor candidate")
  }
  if (grepl("nicotinamide|nicotinate|nad\\+ biosynthesis|nad\\+ salvage", 
            paste(nm, p1, p2))) {
    return("NAD salvage / nicotinate pathway-associated candidate")
  }
  if (grepl(
    "tryptophan|kynurenine|quinolinic|de novo nad",
    paste(nm, p1, p2)
  )) {
    return("Tryptophan-kynurenine / de novo NAD pathway-associated candidate")
  }
  if (grepl("redox|glutathione|mitochond", paste(p1, p2))) {
    return("Related redox / mitochondrial context; not NAD-specific")
  }
  return("Not classified as NAD-related")
}

extract_nad <- function(tab) {
  if (nrow(tab) == 0L) return(tab)
  tab[, NAD_evidence_class := mapply(
    classify_nad_evidence,
    compound, pathway_primary, pathway_secondary,
    USE.NAMES = FALSE
  )]
  tab[NAD_evidence_class != "Not classified as NAD-related"]
}

nad_primary_5ppm <- extract_nad(candidate_primary_5ppm)
nad_primary_10ppm <- extract_nad(candidate_primary_10ppm)
nad_sensitivity_5ppm <- extract_nad(candidate_sensitivity_5ppm)
nad_sensitivity_10ppm <- extract_nad(candidate_sensitivity_10ppm)

write_dt(
  nad_primary_5ppm,
  file.path(
    OUT_DIR, "03_NAD_RELATED_CANDIDATES",
    "NAD_RELATED_PRIMARY_MODE_CANDIDATES_5PPM.csv"
  )
)
write_dt(
  nad_primary_10ppm,
  file.path(
    OUT_DIR, "03_NAD_RELATED_CANDIDATES",
    "NAD_RELATED_PRIMARY_MODE_CANDIDATES_10PPM.csv"
  )
)
write_dt(
  nad_sensitivity_5ppm,
  file.path(
    OUT_DIR, "03_NAD_RELATED_CANDIDATES",
    "NAD_RELATED_OPPOSITE_MODE_SENSITIVITY_5PPM.csv"
  )
)
write_dt(
  nad_sensitivity_10ppm,
  file.path(
    OUT_DIR, "03_NAD_RELATED_CANDIDATES",
    "NAD_RELATED_OPPOSITE_MODE_SENSITIVITY_10PPM.csv"
  )
)

# ----------------------- 10. REJECTED WATER-LOSS AUDIT -------------------------

water_loss_audit <- data.table()
water_ref <- reference_valid[
  n_O >= 0
]
if (nrow(water_ref) > 0L) {
  wb <- cross_join(feature_base, water_ref)
  wb[, theoretical_water_loss_mz := (
    neutral_exact_mass + PROTON_MASS - WATER_MASS
  )]
  wb[, water_loss_ppm_error := (
    observed_mz - theoretical_water_loss_mz
  ) / theoretical_water_loss_mz * 1e6]
  water_loss_audit <- wb[
    is.finite(water_loss_ppm_error) &
      is.finite(theoretical_water_loss_mz) &
      theoretical_water_loss_mz > 0 &
      abs(water_loss_ppm_error) <= PPM_SENSITIVITY &
      (
        allow_dehydration_flag == FALSE |
          n_O < 1
      )
  ]
  if (nrow(water_loss_audit) > 0L) {
    water_loss_audit[, `:=`(
      proposed_adduct = "[M+H-H2O]+",
      accepted_in_primary_screen = FALSE,
      rejection_reason = fifelse(
        n_O == 0,
        "Chemically impossible dehydration: reference formula contains no oxygen",
        "Not accepted without explicit compound-specific allow_dehydration=TRUE evidence"
      )
    )]
    water_loss_audit <- water_loss_audit[, .(
      feature_id, observed_mz, rt_min, compound, formula,
      n_O, neutral_exact_mass, theoretical_water_loss_mz,
      water_loss_ppm_error, proposed_adduct,
      accepted_in_primary_screen, rejection_reason
    )]
  }
}
if (nrow(water_loss_audit) == 0L) {
  water_loss_audit <- data.table(
    feature_id = character(),
    observed_mz = numeric(),
    rt_min = numeric(),
    compound = character(),
    formula = character(),
    n_O = numeric(),
    neutral_exact_mass = numeric(),
    theoretical_water_loss_mz = numeric(),
    water_loss_ppm_error = numeric(),
    proposed_adduct = character(),
    accepted_in_primary_screen = logical(),
    rejection_reason = character()
  )
}
write_dt(
  water_loss_audit,
  file.path(
    OUT_DIR, "04_ISOTOPE_AND_DUPLICATE_AUDIT",
    "REJECTED_UNSUPPORTED_WATER_LOSS_MATCHES.csv"
  )
)

# ------------------------- 11. ISOTOPE-PAIR AUDIT ------------------------------

isotope_defs <- data.table(
  isotope_label = c(
    "13C_M+1", "13C_M+2", "15N_M+1", "34S_M+2", "18O_M+2"
  ),
  neutral_mass_difference = c(
    1.00335483507,
    2 * 1.00335483507,
    0.99703489445,
    1.99579582960,
    2.00424499330
  )
)

feature_index <- match(feature_base$feature_id, colnames(X))
if (anyNA(feature_index)) stop("Feature matrix index alignment failed.")

pair_correlation <- function(feature_id_1, feature_id_2) {
  i1 <- match(feature_id_1, colnames(X))
  i2 <- match(feature_id_2, colnames(X))
  if (is.na(i1) || is.na(i2)) {
    return(list(rho = NA_real_, n = 0L))
  }
  a <- as.numeric(X[, i1])
  b <- as.numeric(X[, i2])
  ok <- is.finite(a) & is.finite(b)
  n_ok <- sum(ok)
  if (n_ok < MIN_PAIRWISE_SAMPLES) {
    return(list(rho = NA_real_, n = n_ok))
  }
  rho <- suppressWarnings(
    stats::cor(a[ok], b[ok], method = "spearman")
  )
  list(rho = as.numeric(rho), n = n_ok)
}

isotope_rows <- list()
if (nrow(feature_base) >= 2L) {
  fb <- copy(feature_base)
  setorder(fb, observed_mz)
  counter <- 0L

  for (i in seq_len(nrow(fb) - 1L)) {
    j_candidates <- which(
      seq_len(nrow(fb)) > i &
        (fb$observed_mz - fb$observed_mz[i]) <= 2.10
    )
    if (length(j_candidates) == 0L) next

    for (j in j_candidates) {
      delta_mz <- fb$observed_mz[j] - fb$observed_mz[i]
      rt_diff <- abs(fb$rt_min[j] - fb$rt_min[i])
      if (!is.finite(rt_diff) || rt_diff > RT_PAIR_MAX_MIN) next

      for (z in 1:3) {
        for (k in seq_len(nrow(isotope_defs))) {
          expected_delta <- isotope_defs$neutral_mass_difference[k] / z
          ppm_delta <- abs((delta_mz - expected_delta) /
                             expected_delta * 1e6)
          if (ppm_delta <= ISOTOPE_PPM_TOLERANCE) {
            corr <- pair_correlation(
              fb$feature_id[i], fb$feature_id[j]
            )
            counter <- counter + 1L
            isotope_rows[[counter]] <- data.table(
              lower_mz_feature = fb$feature_id[i],
              higher_mz_feature = fb$feature_id[j],
              lower_mz = fb$observed_mz[i],
              higher_mz = fb$observed_mz[j],
              observed_delta_mz = delta_mz,
              isotope_label = isotope_defs$isotope_label[k],
              assumed_charge = z,
              expected_delta_mz = expected_delta,
              isotope_delta_ppm_error = ppm_delta,
              rt_difference_min = rt_diff,
              rt_within_0.02_min = rt_diff <= 0.02,
              rt_within_0.05_min = rt_diff <= 0.05,
              rt_within_0.10_min = rt_diff <= 0.10,
              spearman_rho_across_samples = corr$rho,
              n_paired_samples = corr$n,
              correlation_support_ge_0.80 =
                is.finite(corr$rho) &&
                corr$rho >= CORRELATION_SUPPORT_THRESHOLD,
              interpretation =
                "Potential isotope relationship; not confirmed and not removed"
            )
          }
        }
      }
    }
  }
}
isotope_pairs <- if (length(isotope_rows) > 0L) {
  unique(rbindlist(isotope_rows, fill = TRUE))
} else {
  data.table(
    lower_mz_feature = character(),
    higher_mz_feature = character(),
    lower_mz = numeric(),
    higher_mz = numeric(),
    observed_delta_mz = numeric(),
    isotope_label = character(),
    assumed_charge = integer(),
    expected_delta_mz = numeric(),
    isotope_delta_ppm_error = numeric(),
    rt_difference_min = numeric(),
    rt_within_0.02_min = logical(),
    rt_within_0.05_min = logical(),
    rt_within_0.10_min = logical(),
    spearman_rho_across_samples = numeric(),
    n_paired_samples = integer(),
    correlation_support_ge_0.80 = logical(),
    interpretation = character()
  )
}
write_dt(
  isotope_pairs,
  file.path(
    OUT_DIR, "04_ISOTOPE_AND_DUPLICATE_AUDIT",
    "POTENTIAL_ISOTOPE_FEATURE_PAIRS.csv"
  )
)

# ----------------------- 12. ADDUCT-DUPLICATE AUDIT ----------------------------

adduct_duplicate_rows <- list()
candidate_for_pairs <- candidate_primary_5ppm
if (nrow(candidate_for_pairs) > 0L) {
  candidate_for_pairs <- unique(candidate_for_pairs[, .(
    feature_id, compound, adduct, ion_mode, observed_mz, rt_min,
    ppm_error, formula
  )])
  compounds_with_multiple_features <- candidate_for_pairs[
    , .(n_features = uniqueN(feature_id)), by = compound
  ][n_features >= 2L, compound]

  counter <- 0L
  for (cmp in compounds_with_multiple_features) {
    z <- candidate_for_pairs[compound == cmp]
    fids <- unique(z$feature_id)
    if (length(fids) < 2L) next
    pairs <- utils::combn(fids, 2L, simplify = FALSE)
    for (pp in pairs) {
      a <- z[feature_id == pp[1L]]
      b <- z[feature_id == pp[2L]]
      rt_a <- unique(a$rt_min)[1L]
      rt_b <- unique(b$rt_min)[1L]
      rt_diff <- abs(rt_a - rt_b)
      if (!is.finite(rt_diff) || rt_diff > RT_PAIR_MAX_MIN) next
      adducts_a <- paste(sort(unique(a$adduct)), collapse = ";")
      adducts_b <- paste(sort(unique(b$adduct)), collapse = ";")
      if (identical(adducts_a, adducts_b)) next
      corr <- pair_correlation(pp[1L], pp[2L])
      counter <- counter + 1L
      adduct_duplicate_rows[[counter]] <- data.table(
        compound = cmp,
        feature_id_1 = pp[1L],
        feature_id_2 = pp[2L],
        adducts_feature_1 = adducts_a,
        adducts_feature_2 = adducts_b,
        rt_difference_min = rt_diff,
        spearman_rho_across_samples = corr$rho,
        n_paired_samples = corr$n,
        correlation_support_ge_0.80 =
          is.finite(corr$rho) &&
          corr$rho >= CORRELATION_SUPPORT_THRESHOLD,
        interpretation =
          "Potential same-compound multi-adduct or duplicate-feature relationship; retain both pending raw-data review"
      )
    }
  }
}
adduct_duplicate_pairs <- if (length(adduct_duplicate_rows) > 0L) {
  rbindlist(adduct_duplicate_rows, fill = TRUE)
} else {
  data.table(
    compound = character(),
    feature_id_1 = character(),
    feature_id_2 = character(),
    adducts_feature_1 = character(),
    adducts_feature_2 = character(),
    rt_difference_min = numeric(),
    spearman_rho_across_samples = numeric(),
    n_paired_samples = integer(),
    correlation_support_ge_0.80 = logical(),
    interpretation = character()
  )
}
write_dt(
  adduct_duplicate_pairs,
  file.path(
    OUT_DIR, "04_ISOTOPE_AND_DUPLICATE_AUDIT",
    "POTENTIAL_ADDUCT_DUPLICATE_FEATURE_PAIRS.csv"
  )
)

# ----------------------- 13. NEAR-IDENTICAL MZ/RT PAIRS -------------------------

near_duplicate_rows <- list()
fb <- copy(feature_base)
setorder(fb, observed_mz)
counter <- 0L
if (nrow(fb) >= 2L) {
  for (i in seq_len(nrow(fb) - 1L)) {
    j_candidates <- which(
      seq_len(nrow(fb)) > i &
        ((fb$observed_mz - fb$observed_mz[i]) /
           fb$observed_mz[i] * 1e6) <= FEATURE_PAIR_MZ_PPM_TOLERANCE
    )
    if (length(j_candidates) == 0L) next
    for (j in j_candidates) {
      ppm_diff <- abs(
        (fb$observed_mz[j] - fb$observed_mz[i]) /
          mean(c(fb$observed_mz[j], fb$observed_mz[i])) * 1e6
      )
      rt_diff <- abs(fb$rt_min[j] - fb$rt_min[i])
      if (ppm_diff <= FEATURE_PAIR_MZ_PPM_TOLERANCE &&
          is.finite(rt_diff) && rt_diff <= RT_PAIR_MAX_MIN) {
        corr <- pair_correlation(
          fb$feature_id[i], fb$feature_id[j]
        )
        counter <- counter + 1L
        near_duplicate_rows[[counter]] <- data.table(
          feature_id_1 = fb$feature_id[i],
          feature_id_2 = fb$feature_id[j],
          mz_1 = fb$observed_mz[i],
          mz_2 = fb$observed_mz[j],
          mz_difference_ppm = ppm_diff,
          rt_1_min = fb$rt_min[i],
          rt_2_min = fb$rt_min[j],
          rt_difference_min = rt_diff,
          spearman_rho_across_samples = corr$rho,
          n_paired_samples = corr$n,
          correlation_support_ge_0.80 =
            is.finite(corr$rho) &&
            corr$rho >= CORRELATION_SUPPORT_THRESHOLD,
          interpretation =
            "Near-identical m/z and co-elution candidate; not automatically a duplicate"
        )
      }
    }
  }
}
near_duplicate_pairs <- if (length(near_duplicate_rows) > 0L) {
  rbindlist(near_duplicate_rows, fill = TRUE)
} else {
  data.table(
    feature_id_1 = character(),
    feature_id_2 = character(),
    mz_1 = numeric(),
    mz_2 = numeric(),
    mz_difference_ppm = numeric(),
    rt_1_min = numeric(),
    rt_2_min = numeric(),
    rt_difference_min = numeric(),
    spearman_rho_across_samples = numeric(),
    n_paired_samples = integer(),
    correlation_support_ge_0.80 = logical(),
    interpretation = character()
  )
}
write_dt(
  near_duplicate_pairs,
  file.path(
    OUT_DIR, "04_ISOTOPE_AND_DUPLICATE_AUDIT",
    "NEAR_IDENTICAL_MZ_RT_FEATURE_PAIRS.csv"
  )
)

# ----------------------- 14. FEATURE-LEVEL ANNOTATION QC ------------------------

summarize_candidates <- function(tab, suffix) {
  if (nrow(tab) == 0L) {
    out <- data.table(
      feature_id = character(),
      n_candidate_records = integer(),
      n_candidate_compounds = integer(),
      n_candidate_formulas = integer(),
      candidate_compounds = character(),
      candidate_adducts = character(),
      best_abs_ppm = numeric()
    )
    setnames(
      out,
      setdiff(names(out), "feature_id"),
      paste0(setdiff(names(out), "feature_id"), suffix)
    )
    return(out)
  }
  out <- tab[, .(
    n_candidate_records = .N,
    n_candidate_compounds = uniqueN(compound),
    n_candidate_formulas = uniqueN(formula),
    candidate_compounds = paste(
      sort(unique(compound)), collapse = ";"
    ),
    candidate_adducts = paste(
      sort(unique(adduct)), collapse = ";"
    ),
    best_abs_ppm = min(abs_ppm_error, na.rm = TRUE)
  ), by = "feature_id"]
  setnames(
    out,
    setdiff(names(out), "feature_id"),
    paste0(setdiff(names(out), "feature_id"), suffix)
  )
  out
}

feature_qc <- copy(feature_base)
sum5 <- summarize_candidates(candidate_primary_5ppm, "_5ppm")
sum10 <- summarize_candidates(candidate_primary_10ppm, "_10ppm")
sum_sens5 <- summarize_candidates(
  candidate_sensitivity_5ppm, "_opposite_mode_5ppm"
)
feature_qc <- merge(feature_qc, sum5, by = "feature_id", all.x = TRUE)
feature_qc <- merge(feature_qc, sum10, by = "feature_id", all.x = TRUE)
feature_qc <- merge(feature_qc, sum_sens5, by = "feature_id", all.x = TRUE)

count_cols <- grep("^n_candidate_", names(feature_qc), value = TRUE)
for (cc in count_cols) {
  set(feature_qc, which(is.na(feature_qc[[cc]])), cc, 0L)
}

feature_qc[, primary_annotation_status := fifelse(
  n_candidate_compounds_5ppm == 0L,
  "No reference match within 5 ppm",
  fifelse(
    n_candidate_compounds_5ppm == 1L &
      n_candidate_formulas_5ppm == 1L,
    "Single mass-compatible candidate; identity unconfirmed",
    "Multiple candidate compounds/formulas; ambiguous"
  )
)]

# Attach frozen M01/M02 and bootstrap context only; no model refitting.
module_file <- file.path(
  STAGE131_DIR, "03_FEATURE_MODULES",
  "DATA614_FEATURE_MODULE_MEMBERSHIP.csv"
)
module_membership <- read_optional(module_file)
if (!is.null(module_membership) &&
    all(c("feature_id", "module_id") %in% names(module_membership))) {
  module_membership[, feature_id := as.character(feature_id)]
  module_membership <- unique(module_membership[, .(
    feature_id, module_id
  )])
  if (anyDuplicated(module_membership$feature_id)) {
    stop("Frozen module membership has duplicate feature IDs.")
  }
  feature_qc <- merge(
    feature_qc, module_membership,
    by = "feature_id", all.x = TRUE, sort = FALSE
  )
  write_dt(
    module_membership,
    file.path(
      OUT_DIR, "05_FROZEN_MODULE_CONTEXT",
      "FROZEN_M01_M02_MEMBERSHIP_IMPORTED.csv"
    )
  )
} else {
  feature_qc[, module_id := NA_character_]
  log_msg("WARNING: frozen module membership unavailable; module fields left NA.")
}

boot_file <- file.path(
  STAGE1313_DIR, "06_FEATURE_MEMBERSHIP",
  "FEATURE_LEVEL_STRATIFIED_BOOTSTRAP_ASSIGNMENT_PROBABILITIES.csv"
)
boot_prob <- read_optional(boot_file)
if (!is.null(boot_prob) &&
    "feature_id" %in% names(boot_prob)) {
  boot_prob[, feature_id := as.character(feature_id)]
  for (cc in c(
    "probability_M01", "probability_M02",
    "probability_same_as_frozen", "frozen_module"
  )) {
    if (!cc %in% names(boot_prob)) {
      boot_prob[, (cc) := NA]
    }
  }
  boot_keep <- c(
    "feature_id", "probability_M01", "probability_M02",
    "probability_same_as_frozen", "frozen_module"
  )
  boot_prob <- unique(boot_prob[, ..boot_keep])
  if (anyDuplicated(boot_prob$feature_id)) {
    stop("Bootstrap assignment probability table has duplicate feature IDs.")
  }
  feature_qc <- merge(
    feature_qc, boot_prob,
    by = "feature_id", all.x = TRUE, sort = FALSE
  )
  feature_qc <- feature_qc[match(feature_base$feature_id, feature_id)]
} else {
  feature_qc[, `:=`(
    probability_M01 = NA_real_,
    probability_M02 = NA_real_,
    probability_same_as_frozen = NA_real_,
    frozen_module = NA_character_
  )]
  log_msg("WARNING: bootstrap module probabilities unavailable.")
  feature_qc <- feature_qc[match(feature_base$feature_id, feature_id)]
}

# Candidate counts are evidence inventory only, not statistical significance.
write_dt(
  feature_qc,
  file.path(
    OUT_DIR, "01_FORMULA_AND_REFERENCE_QC",
    "DATA614_FEATURE_CHEMICAL_IDENTITY_QC.csv"
  )
)

# NAD candidate feature summary, preserving all matching hypotheses.
nad_feature_summary <- if (nrow(nad_primary_5ppm) > 0L) {
  nad_primary_5ppm[, .(
    n_NAD_candidate_records = .N,
    n_NAD_candidate_compounds = uniqueN(compound),
    NAD_candidate_compounds = paste(
      sort(unique(compound)), collapse = ";"
    ),
    NAD_evidence_classes = paste(
      sort(unique(NAD_evidence_class)), collapse = ";"
    )
  ), by = "feature_id"]
} else {
  data.table(
    feature_id = character(),
    n_NAD_candidate_records = integer(),
    n_NAD_candidate_compounds = integer(),
    NAD_candidate_compounds = character(),
    NAD_evidence_classes = character()
  )
}
write_dt(
  nad_feature_summary,
  file.path(
    OUT_DIR, "03_NAD_RELATED_CANDIDATES",
    "NAD_RELATED_FEATURE_SUMMARY_5PPM.csv"
  )
)

# ----------------------- 15. MS/MS FILE AVAILABILITY ----------------------------

raw_spectra_dir <- Sys.getenv(
  "DATA614_RAW_SPECTRA_DIR",
  unset = DATA_DIR
)
spectra_patterns <- c(
  "\\.mzML$", "\\.mzXML$", "\\.mgf$", "\\.msp$",
  "\\.raw$", "\\.wiff$", "\\.d$", "\\.cdf$"
)
spectra_files <- if (dir.exists(raw_spectra_dir)) {
  list.files(
    raw_spectra_dir, recursive = TRUE, full.names = TRUE,
    all.files = FALSE
  )
} else {
  character(0)
}
if (length(spectra_files) > 0L) {
  spectra_files <- spectra_files[
    grepl(
      paste(spectra_patterns, collapse = "|"),
      spectra_files, ignore.case = TRUE
    )
  ]
}
msms_inventory <- if (length(spectra_files) > 0L) {
  data.table(
    file_path = normalizePath(
      spectra_files, winslash = "/", mustWork = FALSE
    ),
    extension = tolower(tools::file_ext(spectra_files)),
    file_size_bytes = file.info(spectra_files)$size,
    file_size_MB = file.info(spectra_files)$size / 1024^2,
    availability_status = "File present; spectral content not validated"
  )
} else {
  data.table(
    file_path = character(),
    extension = character(),
    file_size_bytes = numeric(),
    file_size_MB = numeric(),
    availability_status = character()
  )
}
write_dt(
  msms_inventory,
  file.path(
    OUT_DIR, "00_INPUT_AUDIT",
    "MSMS_AND_RAW_SPECTRA_FILE_AVAILABILITY.csv"
  )
)

# ----------------------- 16. FORMULA/ISOMER AMBIGUITY ---------------------------

candidate_ambiguity <- if (nrow(candidate_primary_10ppm) > 0L) {
  candidate_primary_10ppm[, .(
    n_candidate_records = .N,
    n_compounds = uniqueN(compound),
    n_formulas = uniqueN(formula),
    candidate_compounds = paste(
      sort(unique(compound)), collapse = ";"
    ),
    candidate_formulas = paste(
      sort(unique(formula)), collapse = ";"
    ),
    n_adduct_hypotheses = uniqueN(adduct)
  ), by = "feature_id"][order(-n_compounds, -n_candidate_records)]
} else {
  data.table(
    feature_id = character(),
    n_candidate_records = integer(),
    n_compounds = integer(),
    n_formulas = integer(),
    candidate_compounds = character(),
    candidate_formulas = character(),
    n_adduct_hypotheses = integer()
  )
}
write_dt(
  candidate_ambiguity,
  file.path(
    OUT_DIR, "02_MASS_MATCH_CANDIDATES",
    "FEATURE_LEVEL_FORMULA_AND_ISOMER_AMBIGUITY.csv"
  )
)

# ----------------------- 17. FIGURES --------------------------------------------

plot_data <- copy(feature_qc)
plot_data[, has_5ppm_candidate := n_candidate_records_5ppm > 0L]

p1 <- ggplot(
  plot_data,
  aes(x = rt_min, y = observed_mz, shape = has_5ppm_candidate)
) +
  geom_point(alpha = 0.72, size = 1.8, colour = "#1D6685") +
  scale_shape_manual(
    values = c(`FALSE` = 1, `TRUE` = 16),
    labels = c(`FALSE` = "No 5-ppm match", `TRUE` = "Mass-compatible candidate")
  ) +
  labs(
    x = "Retention time (min)",
    y = "Observed m/z",
    shape = NULL,
    title = "DATA614 feature coordinates and mass-compatible candidates"
  ) +
  theme_classic(base_size = 12) +
  theme(legend.position = "bottom")

save_plot_all(
  p1, "Figure_Stage1_3_2_1A_Feature_Mass_RT_Overview",
  width = 9, height = 6
)

mode_counts <- data.table(
  screen = c(
    "Primary 5 ppm", "Primary 10 ppm",
    "Opposite-mode sensitivity 5 ppm",
    "Opposite-mode sensitivity 10 ppm"
  ),
  candidate_records = c(
    nrow(candidate_primary_5ppm),
    nrow(candidate_primary_10ppm),
    nrow(candidate_sensitivity_5ppm),
    nrow(candidate_sensitivity_10ppm)
  ),
  unique_features = c(
    if (nrow(candidate_primary_5ppm)) uniqueN(candidate_primary_5ppm$feature_id) else 0L,
    if (nrow(candidate_primary_10ppm)) uniqueN(candidate_primary_10ppm$feature_id) else 0L,
    if (nrow(candidate_sensitivity_5ppm)) uniqueN(candidate_sensitivity_5ppm$feature_id) else 0L,
    if (nrow(candidate_sensitivity_10ppm)) uniqueN(candidate_sensitivity_10ppm$feature_id) else 0L
  )
)

p2 <- ggplot(
  mode_counts,
  aes(x = reorder(screen, candidate_records), y = candidate_records)
) +
  geom_col(fill = "#1D6685", width = 0.68) +
  coord_flip() +
  labs(
    x = NULL,
    y = "Candidate records",
    title = "Mass-match counts by ion-mode screen and tolerance"
  ) +
  theme_classic(base_size = 12)

save_plot_all(
  p2, "Figure_Stage1_3_2_1B_Mass_Match_QC",
  width = 9, height = 5
)

if (nrow(isotope_pairs) > 0L) {
  p3 <- ggplot(
    isotope_pairs,
    aes(
      x = rt_difference_min,
      y = isotope_delta_ppm_error,
      size = pmax(0, spearman_rho_across_samples),
      shape = isotope_label
    )
  ) +
    geom_point(alpha = 0.75, colour = "#6C4B8E") +
    geom_hline(
      yintercept = ISOTOPE_PPM_TOLERANCE,
      linetype = 2, colour = "grey50"
    ) +
    labs(
      x = "Absolute RT difference (min)",
      y = "Isotope spacing error (ppm)",
      size = "Spearman rho",
      shape = "Isotope hypothesis",
      title = "Potential isotope-pair audit"
    ) +
    theme_classic(base_size = 11)
  save_plot_all(
    p3, "Figure_Stage1_3_2_1C_Isotope_Pair_Audit",
    width = 9, height = 6
  )
}

# ----------------------- 18. SAVE OBJECTS ---------------------------------------

saveRDS(
  list(
    feature_base = feature_base,
    reference_library = reference,
    candidate_primary_5ppm = candidate_primary_5ppm,
    candidate_primary_10ppm = candidate_primary_10ppm,
    candidate_sensitivity_5ppm = candidate_sensitivity_5ppm,
    candidate_sensitivity_10ppm = candidate_sensitivity_10ppm,
    nad_primary_5ppm = nad_primary_5ppm,
    isotope_pairs = isotope_pairs,
    adduct_duplicate_pairs = adduct_duplicate_pairs,
    near_duplicate_pairs = near_duplicate_pairs,
    water_loss_audit = water_loss_audit,
    feature_qc = feature_qc
  ),
  file = file.path(
    OUT_DIR, "08_OBJECTS",
    "STAGE1_3_2_1_CHEMICAL_IDENTITY_QC_OBJECT.rds"
  )
)

# ----------------------- 19. FINAL REPORT ---------------------------------------

n_primary5_features <- if (nrow(candidate_primary_5ppm) > 0L) {
  uniqueN(candidate_primary_5ppm$feature_id)
} else 0L
n_primary10_features <- if (nrow(candidate_primary_10ppm) > 0L) {
  uniqueN(candidate_primary_10ppm$feature_id)
} else 0L
n_nad_features <- if (nrow(nad_primary_5ppm) > 0L) {
  uniqueN(nad_primary_5ppm$feature_id)
} else 0L

spermine_water_loss <- water_loss_audit[
  grepl("spermine", compound, ignore.case = TRUE)
]

report <- c(
  "STAGE 1.3.2.1 FINAL REPORT",
  "DATA614 Chemical Identity Annotation and Mass-Spectrometric QC",
  paste0("Version: ", STAGE_VERSION),
  paste0("Completed: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  "",
  "1. DATA INPUT",
  paste0("Samples: ", nrow(X)),
  paste0("Features: ", ncol(X)),
  paste0("Source ion mode verified from acquisition metadata: ",
         sum(feature_base$ion_mode_documented), " / ",
         nrow(feature_base), "."),
  paste0("Source annotation explicitly says mode not marked: ",
         sum(feature_base$source_ion_mode_status == "explicitly_not_marked", na.rm = TRUE),
         " / ", nrow(feature_base), "."),
  paste0("Provisional primary screening mode (not verified): ",
         PRIMARY_ION_MODE_ASSUMPTION),
  paste0("Opposite-mode screening (also provisional): ", SENSITIVITY_ION_MODE),
  paste0("Parsed explicit source-label conflicts: ",
         sum(feature_base$ion_mode_conflict, na.rm = TRUE)),
  paste0("Validated diagnosis counts Control/MCI/AD: ",
         paste(as.integer(observed_group_counts[c("Control", "MCI", "AD")]), collapse = "/")),
  "Raw ion_mode/polarity-like fields are retained for review but do not override the configured Stage 1.3.2 ion-mode assumption.",
  "",
  "2. REFERENCE LIBRARY AND FORMULA QC",
  paste0("Reference entries: ", nrow(reference)),
  paste0("Formula-valid entries: ", nrow(reference_valid)),
  paste0("Formula-invalid/review entries: ",
         nrow(reference) - nrow(reference_valid)),
  "Formula parsing and DBE checks are structural plausibility screens only.",
  "",
  "3. PROVISIONAL PRIMARY-ASSUMPTION MASS-MATCH SCREEN",
  paste0("5-ppm candidate records: ", nrow(candidate_primary_5ppm)),
  paste0("Unique features with 5-ppm candidates: ", n_primary5_features),
  paste0("10-ppm candidate records: ", nrow(candidate_primary_10ppm)),
  paste0("Unique features with 10-ppm candidates: ", n_primary10_features),
  "All mass-only candidates remain Level-4 hypotheses, not confirmed identities.",
  "",
  "4. OPPOSITE-MODE PROVISIONAL SCREEN",
  paste0("Sensitivity mode: ", sensitivity_mode),
  paste0("5-ppm sensitivity records: ", nrow(candidate_sensitivity_5ppm)),
  paste0("10-ppm sensitivity records: ", nrow(candidate_sensitivity_10ppm)),
  "Because acquisition polarity is unverified, primary and opposite-mode results are provisional screens and must not be treated as definitive mode-specific identities.",
  "",
  "5. NAD-RELATED CANDIDATES",
  paste0("Unique features with NAD-related 5-ppm candidates: ", n_nad_features),
  "Direct NAD cofactors, salvage precursors, de novo precursors, and related pathway candidates are separately classified.",
  "No NAD concentration or flux is inferred from exact-mass matching.",
  "",
  "6. ISOTOPE AND DUPLICATE AUDIT",
  paste0("Potential isotope feature-pair records: ", nrow(isotope_pairs)),
  paste0("Potential multi-adduct duplicate pairs: ", nrow(adduct_duplicate_pairs)),
  paste0("Near-identical m/z/RT feature pairs: ", nrow(near_duplicate_pairs)),
  paste0("Rejected unsupported water-loss matches: ", nrow(water_loss_audit)),
  paste0("Spermine water-loss hypotheses flagged: ", nrow(spermine_water_loss)),
  "No isotope, adduct, or duplicate feature was automatically removed.",
  "",
  "7. MS/MS AVAILABILITY",
  paste0("MS/MS/open-format files found: ", nrow(msms_inventory)),
  "File presence does not establish that spectra are suitable for identity confirmation.",
  "",
  "8. FROZEN ANALYSES",
  "Stage 1.1, Stage 1.2, Stage 1.3.1 and Stage 1.3.1.3 were not refitted.",
  "Frozen M01/M02 and bootstrap membership evidence were imported where available.",
  "COMBAT and PAMPer were not accessed; cross-disease integration remains Result 3.",
  "",
  "9. INTERPRETATION",
  "A mass-compatible candidate is not a confirmed metabolite.",
  "No Level 1 or Level 2 identification is claimed without authentic-standard/RT/MSMS evidence.",
  "Unmatched features remain in the 607-feature universe.",
  "Adduct and isotope pair flags are review annotations only.",
  "",
  "10. NEXT STEP",
  "Review formula QC, adduct plausibility, mode audit, isotope pairs, and raw-spectrum availability before updating the Stage 1.3.2 pathway analysis."
)

writeLines(
  report,
  file.path(OUT_DIR, "07_REPORT", "STAGE1_3_2_1_FINAL_REPORT.txt")
)

writeLines(
  capture.output(sessionInfo()),
  file.path(OUT_DIR, "07_REPORT", "R_SESSION_INFO.txt")
)

# ----------------------- 20. OUTPUT MANIFEST -----------------------------------

output_files <- list.files(
  OUT_DIR, recursive = TRUE, full.names = TRUE,
  all.files = FALSE
)
output_files <- output_files[
  !grepl("OUTPUT_MANIFEST\\.csv$", output_files)
]
manifest <- data.table(
  relative_path = substring(
    normalizePath(output_files, winslash = "/", mustWork = FALSE),
    nchar(normalizePath(OUT_DIR, winslash = "/", mustWork = FALSE)) + 2L
  ),
  file_size_bytes = file.info(output_files)$size,
  file_size_MB = file.info(output_files)$size / 1024^2,
  modified_time = as.character(file.info(output_files)$mtime)
)
write_dt(
  manifest,
  file.path(OUT_DIR, "07_REPORT", "OUTPUT_MANIFEST.csv")
)

log_msg("STAGE 1.3.2.1 COMPLETED")
log_msg("Primary 5-ppm unique candidate features: ", n_primary5_features)
log_msg("NAD-related candidate features: ", n_nad_features)
log_msg("Potential isotope pairs: ", nrow(isotope_pairs))
log_msg("Potential adduct duplicate pairs: ", nrow(adduct_duplicate_pairs))
log_msg("Near-identical m/z/RT pairs: ", nrow(near_duplicate_pairs))
log_msg("Output directory: ", OUT_DIR)

cat("\nSTAGE 1.3.2.1 COMPLETED\n")
cat("Primary 5-ppm unique candidate features: ", n_primary5_features, "\n", sep = "")
cat("NAD-related candidate features: ", n_nad_features, "\n", sep = "")
cat("Potential isotope pairs: ", nrow(isotope_pairs), "\n", sep = "")
cat("Potential adduct duplicate pairs: ", nrow(adduct_duplicate_pairs), "\n", sep = "")
cat("Near-identical m/z/RT pairs: ", nrow(near_duplicate_pairs), "\n", sep = "")
cat("Output directory: ", OUT_DIR, "\n", sep = "")
