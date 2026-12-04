###############################################################################
# Stage 1.3.2.2.1.5
# Aging-associated NAD Metabolic Remodeling in Brain
# Formal Young (3 months) vs Aged (25 months) comparison
#
# Version: 1.0.0
# Scope:
#   - Reuse completed Stage 1.3.2.2.1.4.1 EIC AUC and XCMS matrices.
#   - No mzML rereading, no XCMS reprocessing, no EIC re-extraction.
#   - EIC AUC is the primary relative-signal assay.
#   - XCMS and TIC-normalized EIC are sensitivity analyses.
#   - Zero values are treated as non-detection, not imputed.
###############################################################################

options(stringsAsFactors = FALSE, scipen = 999)

# ================================ 1. CONFIG ================================

PROJECT_ROOT <- "@AD8_ROOT@"
RESULT_ROOT <- file.path(
  PROJECT_ROOT,
  "Result2_AD_Global_Metabolic_Remodeling"
)

STAGE141_DIR <- file.path(
  RESULT_ROOT,
  paste0(
    "Stage1_3_2_2_1_4_1_Postrun_Blank_Correction_and_NAD_",
    "Candidate_Evidence_Consolidation_v1_0_1"
  )
)

OUT_DIR <- file.path(
  RESULT_ROOT,
  paste0(
    "Stage1_3_2_2_1_5_Aging_associated_NAD_",
    "Metabolic_Remodeling_in_Brain_v1_0"
  )
)

META_CANDIDATES <- c(
  file.path(
    RESULT_ROOT,
    "Stage1_3_2_2_1_2_RT_Alignment_Recovery_and_Feature_Level_NAD_QC_v1_0",
    "00_INPUT_AUDIT",
    "FIG1_SAMPLE_METADATA_USED.csv"
  ),
  file.path(
    RESULT_ROOT,
    "Stage1_3_2_2_1_Raw_MS_Processing_and_NAD_Targeted_Recovery_v1_1_1",
    "02_SAMPLE_METADATA",
    "ALL_SAMPLE_METADATA_WITH_RAW_HEADER.csv"
  )
)

AUC_FILE <- file.path(
  STAGE141_DIR,
  "05_INTENSITY_MATRICES",
  "FIG1_NAD_EIC_AUC_MATRIX_SAMPLE_BY_FEATURE.csv"
)

XCMS_FILE <- file.path(
  STAGE141_DIR,
  "05_INTENSITY_MATRICES",
  "FIG1_NAD_XCMS_INTENSITY_MATRIX_SAMPLE_BY_FEATURE.csv"
)

FEATURE_EVIDENCE_FILE <- file.path(
  STAGE141_DIR,
  "02_FEATURE_LEVEL_CONSOLIDATION",
  "FIG1_NAD_FEATURE_EVIDENCE_CONSOLIDATED.csv"
)

COMPOUND_EVIDENCE_FILE <- file.path(
  STAGE141_DIR,
  "03_COMPOUND_LEVEL_CONSOLIDATION",
  "FIG1_NAD_CANDIDATE_EVIDENCE_CONSOLIDATED_BY_COMPOUND.csv"
)

DIRECT_PAIR_FILE <- file.path(
  STAGE141_DIR,
  "04_ADDUCT_PAIR_CONSOLIDATION",
  "FIG1_DIRECT_NAD_REDOX_ADDUCT_PAIR_EVIDENCE.csv"
)

# Prespecified biological comparison
EXPECTED_N_YOUNG <- 10L
EXPECTED_N_AGED <- 10L
EXPECTED_YOUNG_AGE_MONTHS <- 3
EXPECTED_AGED_AGE_MONTHS <- 25

# Do not change after inspecting age-associated P values.
MIN_DETECTED_PER_GROUP_FOR_ABUNDANCE_TEST <- 8L
FDR_METHOD <- "BH"

# TIC normalization is sensitivity analysis only; not the primary result.
TIC_NORMALIZATION_FIELD <- "total_ms1_tic"

# ============================== 2. OUTPUT DIRS ==============================

DIRS <- c(
  "00_INPUT_AUDIT",
  "01_FEATURE_LEVEL",
  "02_COMPOUND_LEVEL",
  "03_ROBUSTNESS",
  "04_FIGURES",
  "05_REPORT"
)

for (d in DIRS) {
  dir.create(
    file.path(OUT_DIR, d),
    recursive = TRUE,
    showWarnings = FALSE
  )
}

LOG_FILE <- file.path(
  OUT_DIR,
  "05_REPORT",
  "STAGE15_RUN_LOG.txt"
)

log_msg <- function(...) {
  msg <- paste0(
    format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
    " | ",
    paste(..., collapse = "")
  )
  cat(msg, "\n")
  cat(msg, "\n", file = LOG_FILE, append = TRUE)
}

# ============================== 3. PACKAGES ================================

required_packages <- c("data.table", "ggplot2")
missing_packages <- required_packages[
  !vapply(
    required_packages,
    requireNamespace,
    logical(1),
    quietly = TRUE
  )
]

if (length(missing_packages)) {
  stop(
    "Missing packages: ",
    paste(missing_packages, collapse = ", "),
    ". Install with install.packages()."
  )
}

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

log_msg("Stage started: Stage 1.3.2.2.1.5 v1.0.0")
log_msg("R version: ", R.version.string)
log_msg("Stage141 input directory: ", STAGE141_DIR)
log_msg("Output directory: ", OUT_DIR)

# =========================== 4. INPUT DISCOVERY =============================

required_inputs <- c(
  AUC_FILE,
  XCMS_FILE,
  FEATURE_EVIDENCE_FILE,
  COMPOUND_EVIDENCE_FILE,
  DIRECT_PAIR_FILE
)

missing_inputs <- required_inputs[!file.exists(required_inputs)]

if (length(missing_inputs)) {
  stop(
    "Required Stage141 input files are missing:\n",
    paste(missing_inputs, collapse = "\n"),
    "\nCheck that Stage 1.3.2.2.1.4.1 v1.0.1 completed successfully."
  )
}

META_FILE <- META_CANDIDATES[file.exists(META_CANDIDATES)][1]

if (is.na(META_FILE) || !length(META_FILE)) {
  stop(
    "Could not locate the Stage 1.2 sample metadata file. Expected one of:\n",
    paste(META_CANDIDATES, collapse = "\n")
  )
}

log_msg("Metadata file: ", META_FILE)

# ============================ 5. READ INPUTS ================================

auc <- data.table::fread(AUC_FILE, data.table = TRUE, check.names = FALSE)
xcms <- data.table::fread(XCMS_FILE, data.table = TRUE, check.names = FALSE)
meta_all <- data.table::fread(
  META_FILE,
  data.table = TRUE,
  check.names = FALSE
)

feature_evidence <- data.table::fread(
  FEATURE_EVIDENCE_FILE,
  data.table = TRUE,
  check.names = FALSE
)

compound_evidence <- data.table::fread(
  COMPOUND_EVIDENCE_FILE,
  data.table = TRUE,
  check.names = FALSE
)

direct_pairs <- data.table::fread(
  DIRECT_PAIR_FILE,
  data.table = TRUE,
  check.names = FALSE
)

# ======================= 6. SAMPLE METADATA AUDIT ===========================

required_meta_cols <- c(
  "sample_id",
  "sample_type",
  "group",
  "age_months",
  "group_verified"
)

missing_meta_cols <- setdiff(required_meta_cols, names(meta_all))

if (length(missing_meta_cols)) {
  stop(
    "Metadata is missing required columns: ",
    paste(missing_meta_cols, collapse = ", ")
  )
}

meta <- copy(meta_all)

meta[, sample_id := as.character(sample_id)]
meta[, group := trimws(as.character(group))]
meta[, group_norm := fifelse(
  tolower(group) %in% c("aged", "old"),
  "Aged",
  fifelse(tolower(group) == "young", "Young", NA_character_)
)]

meta[, sample_type_norm := tolower(trimws(as.character(sample_type)))]

# Restrict to the steady-state Figure 1 brain biological cohort.
if ("experiment_id" %in% names(meta)) {
  meta <- meta[
    experiment_id == "FIG1_STEADY_STATE_NAD_METABOLOME"
  ]
}

if ("tissue" %in% names(meta)) {
  meta <- meta[tolower(as.character(tissue)) == "brain"]
}

meta <- meta[
  sample_type_norm %in% c("biological", "bio") &
    group_norm %in% c("Young", "Aged")
]

meta[, age_months := suppressWarnings(as.numeric(age_months))]

to_bool <- function(x) {
  tolower(trimws(as.character(x))) %in% c("true", "t", "1", "yes")
}

meta[, group_verified_bool := to_bool(group_verified)]

if (anyDuplicated(meta$sample_id)) {
  stop("Duplicate biological sample IDs in metadata.")
}

if (nrow(meta) != EXPECTED_N_YOUNG + EXPECTED_N_AGED) {
  stop(
    "Expected 20 biological samples but metadata contains ",
    nrow(meta),
    ". Do not proceed until sample mapping is reconciled."
  )
}

if (any(!meta$group_verified_bool)) {
  stop(
    "At least one sample has group_verified != TRUE. ",
    "Age-group inference is blocked until sample mapping is verified."
  )
}

if (sum(meta$group_norm == "Young") != EXPECTED_N_YOUNG ||
    sum(meta$group_norm == "Aged") != EXPECTED_N_AGED) {
  stop("Expected 10 Young and 10 Aged samples.")
}

if (any(meta$age_months[meta$group_norm == "Young"] !=
        EXPECTED_YOUNG_AGE_MONTHS) ||
    any(meta$age_months[meta$group_norm == "Aged"] !=
        EXPECTED_AGED_AGE_MONTHS)) {
  stop(
    "Age-month values do not match the prespecified 3-month vs 25-month design."
  )
}

if ("polarity_mode" %in% names(meta)) {
  pol <- unique(tolower(as.character(meta$polarity_mode)))
  if (length(pol) != 1L || pol != "positive") {
    stop("Unexpected polarity mode in biological sample metadata.")
  }
}

# The sample sheet does not encode sex. The original publication reports
# male C57BL/6J.Nia mice for the 3-month and 25-month cohort.
meta[, sex_in_sample_sheet := if ("sex" %in% names(meta)) {
  as.character(sex)
} else {
  NA_character_
}]

meta[, sex_from_original_publication := "Male"]
meta[, sex_annotation_source :=
  "McReynolds et al., Cell Systems 2021, STAR Methods: Animal use and care"]

setorder(meta, sample_id)

# ============================ 7. MATRIX AUDIT ==============================

if (!all(c("sample_id", "group") %in% names(auc)) ||
    !all(c("sample_id", "group") %in% names(xcms))) {
  stop("Both intensity matrices must contain sample_id and group columns.")
}

if (!TIC_NORMALIZATION_FIELD %in% names(meta_all)) {
  stop(
    "Metadata lacks the TIC normalization field: ",
    TIC_NORMALIZATION_FIELD
  )
}

auc[, sample_id := as.character(sample_id)]
xcms[, sample_id := as.character(sample_id)]

if (anyDuplicated(auc$sample_id) || anyDuplicated(xcms$sample_id)) {
  stop("Duplicate sample IDs found in an intensity matrix.")
}

if (nrow(auc) != 20L || nrow(xcms) != 20L) {
  stop("Expected exactly 20 rows in both intensity matrices.")
}

feature_cols_auc <- setdiff(names(auc), c("sample_id", "group"))
feature_cols_xcms <- setdiff(names(xcms), c("sample_id", "group"))

if (length(feature_cols_auc) != 54L) {
  stop("Expected 54 EIC AUC features; found ", length(feature_cols_auc))
}

if (!setequal(feature_cols_auc, feature_cols_xcms)) {
  stop("EIC and XCMS feature columns do not match.")
}

if (!setequal(auc$sample_id, meta$sample_id) ||
    !setequal(xcms$sample_id, meta$sample_id)) {
  stop("Sample IDs in matrices do not match the verified metadata.")
}

# Reorder all matrices to the verified metadata order.
setkey(meta, sample_id)
setkey(auc, sample_id)
setkey(xcms, sample_id)

auc <- auc[meta$sample_id]
xcms <- xcms[meta$sample_id]

if (!identical(auc$sample_id, meta$sample_id) ||
    !identical(xcms$sample_id, meta$sample_id)) {
  stop("Could not align matrix rows to metadata.")
}

# Matrix group labels are checked against the verified metadata.
meta_group <- meta$group_norm
if (any(as.character(auc$group) != meta_group) ||
    any(as.character(xcms$group) != meta_group)) {
  stop("Group labels in intensity matrices conflict with verified metadata.")
}

for (f in feature_cols_auc) {
  auc[[f]] <- suppressWarnings(as.numeric(auc[[f]]))
  xcms[[f]] <- suppressWarnings(as.numeric(xcms[[f]]))
}

if (any(vapply(auc[, ..feature_cols_auc], function(x) any(is.infinite(x)), logical(1))) ||
    any(vapply(xcms[, ..feature_cols_xcms], function(x) any(is.infinite(x)), logical(1)))) {
  stop("Infinite intensity values detected.")
}

log_msg(
  "Input audit passed | n=", nrow(meta),
  " | Young=", sum(meta$group_norm == "Young"),
  " | Aged=", sum(meta$group_norm == "Aged"),
  " | features=", length(feature_cols_auc)
)

# ======================== 8. METADATA AUDIT OUTPUT ==========================

meta_audit_cols <- intersect(
  c(
    "sample_id", "group", "group_norm", "age_months",
    "sex_in_sample_sheet", "sex_from_original_publication",
    "sex_annotation_source", "tissue", "experiment_id",
    "tracer", "chromatography", "processing_polarity",
    "polarity_mode", "group_verified", "group_verified_bool",
    "batch_id", "sample_number", "total_ms1_tic",
    "median_ms1_tic", "median_ms1_peaks", "metadata_source"
  ),
  names(meta)
)

meta_audit <- as.data.frame(meta[, ..meta_audit_cols])

data.table::fwrite(
  meta_audit,
  file.path(OUT_DIR, "00_INPUT_AUDIT", "STAGE15_VERIFIED_SAMPLE_METADATA.csv")
)

# ========================== 9. SAMPLE QC TESTS ==============================

safe_num <- function(x) suppressWarnings(as.numeric(as.character(x)))

qc_vars <- intersect(
  c("total_ms1_tic", "median_ms1_tic", "median_ms1_peaks"),
  names(meta)
)

qc_summary_list <- list()
qc_test_list <- list()

for (v in qc_vars) {
  z <- safe_num(meta[[v]])
  g <- meta$group_norm

  for (grp in c("Young", "Aged")) {
    zz <- z[g == grp]
    qc_summary_list[[length(qc_summary_list) + 1L]] <- data.table(
      variable = v,
      group = grp,
      n = sum(is.finite(zz)),
      mean = if (any(is.finite(zz))) mean(zz, na.rm = TRUE) else NA_real_,
      sd = if (sum(is.finite(zz)) > 1L) sd(zz, na.rm = TRUE) else NA_real_,
      median = if (any(is.finite(zz))) median(zz, na.rm = TRUE) else NA_real_,
      min = if (any(is.finite(zz))) min(zz, na.rm = TRUE) else NA_real_,
      max = if (any(is.finite(zz))) max(zz, na.rm = TRUE) else NA_real_
    )
  }

  ya <- z[g == "Aged"]
  yy <- z[g == "Young"]
  ok <- is.finite(ya) & is.finite(yy)

  p_welch <- NA_real_
  p_wilcox <- NA_real_

  if (sum(is.finite(ya)) >= 3L && sum(is.finite(yy)) >= 3L) {
    if (all(ya[is.finite(ya)] > 0) && all(yy[is.finite(yy)] > 0)) {
      p_welch <- tryCatch(
        t.test(log2(ya[is.finite(ya)]), log2(yy[is.finite(yy)]),
               var.equal = FALSE)$p.value,
        error = function(e) NA_real_
      )
      p_wilcox <- tryCatch(
        wilcox.test(log2(ya[is.finite(ya)]), log2(yy[is.finite(yy)]),
                    exact = FALSE)$p.value,
        error = function(e) NA_real_
      )
    } else {
      p_welch <- tryCatch(
        t.test(ya, yy, var.equal = FALSE)$p.value,
        error = function(e) NA_real_
      )
      p_wilcox <- tryCatch(
        wilcox.test(ya, yy, exact = FALSE)$p.value,
        error = function(e) NA_real_
      )
    }
  }

  qc_test_list[[length(qc_test_list) + 1L]] <- data.table(
    variable = v,
    aged_young_mean_ratio = if (all(is.finite(ya)) && all(is.finite(yy)) &&
                                mean(yy) != 0) mean(ya) / mean(yy) else NA_real_,
    welch_p = p_welch,
    wilcoxon_p = p_wilcox
  )
}

qc_summary <- rbindlist(qc_summary_list, fill = TRUE)
qc_tests <- rbindlist(qc_test_list, fill = TRUE)

fwrite(
  qc_summary,
  file.path(OUT_DIR, "00_INPUT_AUDIT", "STAGE15_SAMPLE_QC_GROUP_SUMMARY.csv")
)
fwrite(
  qc_tests,
  file.path(OUT_DIR, "03_ROBUSTNESS", "STAGE15_SAMPLE_QC_GROUP_TESTS.csv")
)

# ====================== 10. FEATURE-LEVEL STATISTICS ========================

calc_feature_stats <- function(mat, metadata, feature_ids,
                               assay_name = "EIC_AUC",
                               normalize_tic = FALSE) {
  g <- metadata$group_norm
  n_young <- sum(g == "Young")
  n_aged <- sum(g == "Aged")

  out <- vector("list", length(feature_ids))

  for (i in seq_along(feature_ids)) {
    fid <- feature_ids[i]
    x <- safe_num(mat[[fid]])

    if (normalize_tic) {
      tic <- safe_num(metadata[[TIC_NORMALIZATION_FIELD]])
      x <- x / (tic / 1e12)
    }

    det <- is.finite(x) & x > 0
    aged_det <- det & g == "Aged"
    young_det <- det & g == "Young"

    xa <- x[g == "Aged" & det]
    xy <- x[g == "Young" & det]

    n_da <- length(xa)
    n_dy <- length(xy)

    log2_fc <- fc <- ci_low <- ci_high <- NA_real_
    p_welch <- p_wilcox <- NA_real_
    gm_aged <- gm_young <- NA_real_
    med_aged <- med_young <- NA_real_

    if (n_da > 0L) gm_aged <- 2^mean(log2(xa))
    if (n_dy > 0L) gm_young <- 2^mean(log2(xy))
    if (n_da > 0L) med_aged <- median(xa)
    if (n_dy > 0L) med_young <- median(xy)

    if (n_da >= MIN_DETECTED_PER_GROUP_FOR_ABUNDANCE_TEST &&
        n_dy >= MIN_DETECTED_PER_GROUP_FOR_ABUNDANCE_TEST) {

      la <- log2(xa)
      ly <- log2(xy)

      tt <- tryCatch(
        t.test(la, ly, var.equal = FALSE),
        error = function(e) NULL
      )

      if (!is.null(tt)) {
        log2_fc <- mean(la) - mean(ly)
        fc <- 2^log2_fc
        ci_low <- unname(tt$conf.int[1])
        ci_high <- unname(tt$conf.int[2])
        p_welch <- tt$p.value
      }

      p_wilcox <- tryCatch(
        wilcox.test(la, ly, exact = FALSE)$p.value,
        error = function(e) NA_real_
      )
    }

    det_table <- matrix(
      c(
        n_da, n_aged - n_da,
        n_dy, n_young - n_dy
      ),
      nrow = 2,
      byrow = TRUE
    )

    p_detection <- tryCatch(
      fisher.test(det_table)$p.value,
      error = function(e) NA_real_
    )

    out[[i]] <- data.table(
      assay = assay_name,
      feature_id = fid,
      n_aged_total = n_aged,
      n_young_total = n_young,
      n_aged_detected = n_da,
      n_young_detected = n_dy,
      aged_detection_rate = n_da / n_aged,
      young_detection_rate = n_dy / n_young,
      geometric_mean_aged = gm_aged,
      geometric_mean_young = gm_young,
      median_aged_detected = med_aged,
      median_young_detected = med_young,
      log2FC_aged_vs_young = log2_fc,
      fold_change_aged_vs_young = fc,
      CI95_log2FC_low = ci_low,
      CI95_log2FC_high = ci_high,
      welch_p = p_welch,
      wilcoxon_p = p_wilcox,
      detection_fisher_p = p_detection,
      abundance_testable = is.finite(p_welch)
    )
  }

  ans <- rbindlist(out, fill = TRUE)

  # Conservative family: all 54 prespecified candidate features.
  ans[, welch_FDR_BH_54 := p.adjust(
    fifelse(is.na(welch_p), 1, welch_p),
    method = FDR_METHOD
  )]

  ans[, wilcoxon_FDR_BH_54 := p.adjust(
    fifelse(is.na(wilcoxon_p), 1, wilcoxon_p),
    method = FDR_METHOD
  )]

  ans[, detection_FDR_BH_54 := p.adjust(
    fifelse(is.na(detection_fisher_p), 1, detection_fisher_p),
    method = FDR_METHOD
  )]

  ans[]
}

eic_stats <- calc_feature_stats(
  auc, meta, feature_cols_auc,
  assay_name = "EIC_AUC_PRIMARY",
  normalize_tic = FALSE
)

xcms_stats <- calc_feature_stats(
  xcms, meta, feature_cols_auc,
  assay_name = "XCMS_SENSITIVITY",
  normalize_tic = FALSE
)

eic_tic_stats <- calc_feature_stats(
  auc, meta, feature_cols_auc,
  assay_name = "EIC_AUC_TIC_NORMALIZED_SENSITIVITY",
  normalize_tic = TRUE
)

fwrite(
  eic_stats,
  file.path(OUT_DIR, "01_FEATURE_LEVEL", "EIC_AUC_YOUNG_AGED_FEATURE_STATISTICS.csv")
)

fwrite(
  xcms_stats,
  file.path(OUT_DIR, "01_FEATURE_LEVEL", "XCMS_YOUNG_AGED_FEATURE_STATISTICS.csv")
)

fwrite(
  eic_tic_stats,
  file.path(OUT_DIR, "01_FEATURE_LEVEL", "EIC_AUC_TIC_NORMALIZED_SENSITIVITY.csv")
)

# ======================= 11. FEATURE ANNOTATION MERGE =======================

if (!"feature_id" %in% names(feature_evidence)) {
  stop("Feature evidence table has no feature_id column.")
}

feature_evidence[, feature_id := as.character(feature_id)]
eic_integrated <- merge(
  eic_stats,
  feature_evidence,
  by = "feature_id",
  all.x = TRUE,
  sort = FALSE
)

xcms_integrated <- merge(
  xcms_stats,
  feature_evidence,
  by = "feature_id",
  all.x = TRUE,
  sort = FALSE
)

fwrite(
  eic_integrated,
  file.path(OUT_DIR, "01_FEATURE_LEVEL", "EIC_AUC_FEATURE_STATISTICS_WITH_EVIDENCE.csv")
)

fwrite(
  xcms_integrated,
  file.path(OUT_DIR, "01_FEATURE_LEVEL", "XCMS_FEATURE_STATISTICS_WITH_EVIDENCE.csv")
)

# ====================== 12. COMPOUND-LEVEL SUMMARY ==========================

compound_rows <- list()

for (i in seq_len(nrow(compound_evidence))) {
  ids <- trimws(unlist(strsplit(
    as.character(compound_evidence$feature_ids[i]),
    ";",
    fixed = TRUE
  )))

  ss <- eic_stats[feature_id %in% ids]

  compound_rows[[length(compound_rows) + 1L]] <- data.table(
    compound_candidates = compound_evidence$compound_candidates[i],
    pathway_group = compound_evidence$pathway_group[i],
    compound_evidence_tier = compound_evidence$compound_evidence_tier[i],
    feature_ids = paste(ids, collapse = "; "),
    n_features = length(ids),
    n_features_abundance_testable = sum(ss$abundance_testable, na.rm = TRUE),
    n_features_aged_higher = sum(ss$log2FC_aged_vs_young > 0, na.rm = TRUE),
    n_features_aged_lower = sum(ss$log2FC_aged_vs_young < 0, na.rm = TRUE),
    n_features_FDR_lt_0_05 = sum(ss$welch_FDR_BH_54 < 0.05, na.rm = TRUE),
    minimum_feature_welch_p = if (any(is.finite(ss$welch_p))) {
      min(ss$welch_p, na.rm = TRUE)
    } else {
      NA_real_
    },
    minimum_feature_FDR = if (any(is.finite(ss$welch_FDR_BH_54))) {
      min(ss$welch_FDR_BH_54, na.rm = TRUE)
    } else {
      NA_real_
    },
    interpretation = compound_evidence$compound_interpretation[i]
  )
}

compound_summary <- rbindlist(compound_rows, fill = TRUE)

fwrite(
  compound_summary,
  file.path(OUT_DIR, "02_COMPOUND_LEVEL", "COMPOUND_LEVEL_DIRECTIONAL_SUMMARY.csv")
)

# =================== 13. PRESPECIFIED REDOX PAIR SUMMARY ====================

prespecified_pairs <- data.table(
  compound = c("NAD+", "NADH", "NADP+", "NADPH"),
  pathway_role = c(
    "Direct NAD redox pool",
    "Direct NAD redox pool",
    "Phosphorylated NAD redox pool",
    "Phosphorylated NAD redox pool"
  ),
  primary_feature = c("FT12073", "FT12094", "FT13109", "FT13135"),
  primary_adduct = "[M+H]+",
  supportive_feature = c("FT12364", "FT12387", "FT13386", "FT13416"),
  supportive_adduct = "[M+Na]+",
  prior_evidence_tier = c(
    "TIER_A_PRIMARY_DIRECT_NAD_POOL",
    "TIER_A_PRIMARY_DIRECT_NAD_POOL",
    "TIER_B_SUPPORTED_WITH_DISPLACED_BLANK_CAVEAT",
    "TIER_C_SIGNAL_PRESENT_SHAPE_LIMITED"
  )
)

lookup_feature <- function(fid) {
  z <- eic_stats[feature_id == fid]
  if (nrow(z) != 1L) {
    return(data.table(
      feature_id = fid,
      log2FC = NA_real_,
      fold_change = NA_real_,
      p = NA_real_,
      FDR = NA_real_,
      n_aged_detected = NA_integer_,
      n_young_detected = NA_integer_
    ))
  }

  data.table(
    feature_id = fid,
    log2FC = z$log2FC_aged_vs_young,
    fold_change = z$fold_change_aged_vs_young,
    p = z$welch_p,
    FDR = z$welch_FDR_BH_54,
    n_aged_detected = z$n_aged_detected,
    n_young_detected = z$n_young_detected
  )
}

pair_age_rows <- list()

for (i in seq_len(nrow(prespecified_pairs))) {
  p1 <- lookup_feature(prespecified_pairs$primary_feature[i])
  p2 <- lookup_feature(prespecified_pairs$supportive_feature[i])

  d1 <- sign(p1$log2FC)
  d2 <- sign(p2$log2FC)

  pair_age_rows[[i]] <- data.table(
    compound = prespecified_pairs$compound[i],
    pathway_role = prespecified_pairs$pathway_role[i],
    primary_feature = prespecified_pairs$primary_feature[i],
    primary_adduct = prespecified_pairs$primary_adduct[i],
    primary_fold_change = p1$fold_change,
    primary_log2FC = p1$log2FC,
    primary_welch_p = p1$p,
    primary_FDR = p1$FDR,
    supportive_feature = prespecified_pairs$supportive_feature[i],
    supportive_adduct = prespecified_pairs$supportive_adduct[i],
    supportive_fold_change = p2$fold_change,
    supportive_log2FC = p2$log2FC,
    supportive_welch_p = p2$p,
    supportive_FDR = p2$FDR,
    adduct_age_direction_concordant =
      is.finite(d1) && is.finite(d2) && d1 == d2,
    prior_evidence_tier = prespecified_pairs$prior_evidence_tier[i]
  )
}

pair_age_summary <- rbindlist(pair_age_rows, fill = TRUE)

# Add NMN's best-supported chromatographic feature as a separate candidate.
nmn_primary <- lookup_feature("FT05925")
nmn_row <- data.table(
  compound = "NMN",
  pathway_role = "NAD biosynthesis and salvage",
  primary_feature = "FT05925",
  primary_adduct = "[M+H]+",
  primary_fold_change = nmn_primary$fold_change,
  primary_log2FC = nmn_primary$log2FC,
  primary_welch_p = nmn_primary$p,
  primary_FDR = nmn_primary$FDR,
  supportive_feature = NA_character_,
  supportive_adduct = NA_character_,
  supportive_fold_change = NA_real_,
  supportive_log2FC = NA_real_,
  supportive_welch_p = NA_real_,
  supportive_FDR = NA_real_,
  adduct_age_direction_concordant = NA,
  prior_evidence_tier = "TIER_B_SUPPORTIVE_NAD_PATHWAY_CANDIDATE"
)

pair_age_summary <- rbind(pair_age_summary, nmn_row)

fwrite(
  pair_age_summary,
  file.path(OUT_DIR, "02_COMPOUND_LEVEL", "PRESPECIFIED_NAD_CANDIDATE_AGE_COMPARISON.csv")
)

# Join age statistics to all Stage141 direct NAD adduct pairs.
pair_source <- copy(direct_pairs)

if (nrow(pair_source)) {
  s1 <- eic_stats[, .(
    feature_id,
    log2FC_1 = log2FC_aged_vs_young,
    FC_1 = fold_change_aged_vs_young,
    p_1 = welch_p,
    FDR_1 = welch_FDR_BH_54
  )]

  s2 <- copy(s1)
  setnames(
    s2,
    c("feature_id", "log2FC_1", "FC_1", "p_1", "FDR_1"),
    c("feature_id_2", "log2FC_2", "FC_2", "p_2", "FDR_2")
  )

  pair_age_all <- merge(
    pair_source,
    s1,
    by.x = "feature_id_1",
    by.y = "feature_id",
    all.x = TRUE
  )

  pair_age_all <- merge(
    pair_age_all,
    s2,
    by = "feature_id_2",
    all.x = TRUE
  )

  pair_age_all[, age_direction_concordant :=
    is.finite(log2FC_1) & is.finite(log2FC_2) &
      sign(log2FC_1) == sign(log2FC_2)
  ]

  fwrite(
    pair_age_all,
    file.path(
      OUT_DIR,
      "02_COMPOUND_LEVEL",
      "DIRECT_NAD_REDOX_ADDUCT_PAIR_AGE_COMPARISON.csv"
    )
  )
}

# ====================== 14. LEAVE-ONE-OUT ROBUSTNESS ========================

loo_features <- c(
  "FT12073", "FT12364",
  "FT12094", "FT12387",
  "FT13109", "FT13386",
  "FT13135", "FT13416",
  "FT05925", "FT05926", "FT06503"
)

loo_rows <- list()
g <- meta$group_norm

for (fid in loo_features) {
  x <- safe_num(auc[[fid]])
  base_a <- x[g == "Aged" & is.finite(x) & x > 0]
  base_y <- x[g == "Young" & is.finite(x) & x > 0]

  if (length(base_a) < 2L || length(base_y) < 2L) next

  base_diff <- mean(log2(base_a)) - mean(log2(base_y))
  base_sign <- sign(base_diff)

  same_direction <- logical(length(x))
  loo_fc <- rep(NA_real_, length(x))

  for (j in seq_along(x)) {
    keep <- seq_along(x) != j
    xj <- x[keep]
    gj <- g[keep]

    aa <- xj[gj == "Aged" & is.finite(xj) & xj > 0]
    yy <- xj[gj == "Young" & is.finite(xj) & xj > 0]

    if (length(aa) >= 2L && length(yy) >= 2L) {
      dj <- mean(log2(aa)) - mean(log2(yy))
      same_direction[j] <- sign(dj) == base_sign
      loo_fc[j] <- 2^dj
    }
  }

  loo_rows[[length(loo_rows) + 1L]] <- data.table(
    feature_id = fid,
    full_dataset_fold_change = 2^base_diff,
    full_dataset_direction = ifelse(
      base_diff > 0, "Aged_higher",
      ifelse(base_diff < 0, "Aged_lower", "No_difference")
    ),
    leave_one_out_same_direction_n = sum(same_direction, na.rm = TRUE),
    leave_one_out_total_n = sum(is.finite(loo_fc)),
    leave_one_out_direction_stability =
      mean(same_direction[is.finite(loo_fc)], na.rm = TRUE),
    leave_one_out_min_fold_change =
      if (any(is.finite(loo_fc))) min(loo_fc, na.rm = TRUE) else NA_real_,
    leave_one_out_max_fold_change =
      if (any(is.finite(loo_fc))) max(loo_fc, na.rm = TRUE) else NA_real_
  )
}

loo_summary <- rbindlist(loo_rows, fill = TRUE)

fwrite(
  loo_summary,
  file.path(OUT_DIR, "03_ROBUSTNESS", "CORE_FEATURE_LEAVE_ONE_OUT_DIRECTION_STABILITY.csv")
)

# ==================== 15. EIC VS XCMS CONCORDANCE ==========================

concordance <- merge(
  eic_stats[, .(
    feature_id,
    EIC_log2FC = log2FC_aged_vs_young,
    EIC_p = welch_p,
    EIC_FDR = welch_FDR_BH_54
  )],
  xcms_stats[, .(
    feature_id,
    XCMS_log2FC = log2FC_aged_vs_young,
    XCMS_p = welch_p,
    XCMS_FDR = welch_FDR_BH_54
  )],
  by = "feature_id",
  all = TRUE
)

concordance[, both_testable :=
  is.finite(EIC_log2FC) & is.finite(XCMS_log2FC)
]

concordance[, direction_concordant :=
  both_testable & sign(EIC_log2FC) == sign(XCMS_log2FC)
]

n_both_testable <- sum(concordance$both_testable)
n_direction_concordant <- sum(concordance$direction_concordant, na.rm = TRUE)

effect_correlation <- if (n_both_testable >= 3L) {
  cor(
    concordance$EIC_log2FC[concordance$both_testable],
    concordance$XCMS_log2FC[concordance$both_testable],
    method = "pearson"
  )
} else {
  NA_real_
}

assay_concordance_summary <- data.table(
  n_features_both_testable = n_both_testable,
  n_features_same_direction = n_direction_concordant,
  direction_concordance_fraction =
    if (n_both_testable > 0) n_direction_concordant / n_both_testable else NA_real_,
  pearson_correlation_log2FC = effect_correlation
)

fwrite(
  concordance,
  file.path(OUT_DIR, "03_ROBUSTNESS", "EIC_VS_XCMS_FEATURE_EFFECT_CONCORDANCE.csv")
)

fwrite(
  assay_concordance_summary,
  file.path(OUT_DIR, "03_ROBUSTNESS", "EIC_VS_XCMS_CONCORDANCE_SUMMARY.csv")
)

# ================================ 16. FIGURES ===============================

# Figure 1: eight prespecified NAD redox features.
plot_features <- c(
  "FT12073", "FT12364",
  "FT12094", "FT12387",
  "FT13109", "FT13386",
  "FT13135", "FT13416"
)

plot_label_map <- data.table(
  feature_id = plot_features,
  compound = c(
    "NAD+", "NAD+",
    "NADH", "NADH",
    "NADP+", "NADP+",
    "NADPH", "NADPH"
  ),
  adduct = c(
    "[M+H]+", "[M+Na]+",
    "[M+H]+", "[M+Na]+",
    "[M+H]+", "[M+Na]+",
    "[M+H]+", "[M+Na]+"
  )
)

plot_long_list <- list()

for (fid in plot_features) {
  if (!fid %in% names(auc)) next

  plot_long_list[[length(plot_long_list) + 1L]] <- data.table(
    sample_id = meta$sample_id,
    group = factor(meta$group_norm, levels = c("Young", "Aged")),
    feature_id = fid,
    value = safe_num(auc[[fid]])
  )
}

plot_long <- rbindlist(plot_long_list, fill = TRUE)
plot_long <- merge(plot_long, plot_label_map, by = "feature_id", all.x = TRUE)
plot_long <- plot_long[is.finite(value) & value > 0]
plot_long[, log2_auc := log2(value)]
plot_long[, panel_label := paste(compound, feature_id, adduct, sep = " | ")]

p1 <- ggplot(
  plot_long,
  aes(x = group, y = log2_auc, fill = group)
) +
  geom_boxplot(
    width = 0.58,
    alpha = 0.25,
    outlier.shape = NA
  ) +
  geom_jitter(
    width = 0.12,
    height = 0,
    size = 1.8,
    alpha = 0.85
  ) +
  facet_wrap(~panel_label, scales = "free_y", ncol = 4) +
  labs(
    title = "Age-associated changes in NAD redox-pool candidate features",
    subtitle = "Positive-mode brain EIC AUC; log2-transformed relative signal",
    x = NULL,
    y = "log2(EIC AUC)"
  ) +
  theme_bw(base_size = 10) +
  theme(
    legend.position = "none",
    strip.text = element_text(size = 8),
    plot.title = element_text(face = "bold"),
    axis.text.x = element_text(angle = 0, hjust = 0.5)
  )

ggsave(
  file.path(OUT_DIR, "04_FIGURES", "FIG1_NAD_REDOX_FEATURE_YOUNG_AGED.pdf"),
  p1, width = 12, height = 8, device = "pdf"
)

ggsave(
  file.path(OUT_DIR, "04_FIGURES", "FIG1_NAD_REDOX_FEATURE_YOUNG_AGED.png"),
  p1, width = 12, height = 8, dpi = 300
)

# Figure 2: feature-level forest plot.
forest <- eic_integrated[
  abundance_testable == TRUE &
    is.finite(log2FC_aged_vs_young) &
    is.finite(CI95_log2FC_low) &
    is.finite(CI95_log2FC_high)
]

forest[, feature_label := ifelse(
  !is.na(compound_candidates) & nzchar(compound_candidates),
  paste0(feature_id, " | ", compound_candidates),
  feature_id
)]

forest[, FDR_class := fifelse(
  welch_FDR_BH_54 < 0.05,
  "FDR < 0.05",
  "FDR >= 0.05"
)]

p2 <- ggplot(
  forest,
  aes(
    x = log2FC_aged_vs_young,
    y = reorder(feature_label, log2FC_aged_vs_young)
  )
) +
  geom_vline(xintercept = 0, linetype = 2, linewidth = 0.4) +
  geom_segment(
    aes(
      x = CI95_log2FC_low,
      xend = CI95_log2FC_high,
      yend = reorder(feature_label, log2FC_aged_vs_young)
    ),
    linewidth = 0.45
  ) +
  geom_point(aes(shape = FDR_class), size = 1.8) +
  labs(
    title = "Age-associated effect estimates across candidate features",
    subtitle = "Aged versus Young; log2 fold change with 95% Welch confidence intervals",
    x = "log2 fold change (Aged / Young)",
    y = NULL,
    shape = NULL
  ) +
  theme_bw(base_size = 9) +
  theme(
    plot.title = element_text(face = "bold"),
    axis.text.y = element_text(size = 6.5),
    legend.position = "bottom"
  )

ggsave(
  file.path(OUT_DIR, "04_FIGURES", "FIG2_ALL_FEATURES_AGE_EFFECT_FOREST.pdf"),
  p2, width = 11, height = 13, device = "pdf"
)

ggsave(
  file.path(OUT_DIR, "04_FIGURES", "FIG2_ALL_FEATURES_AGE_EFFECT_FOREST.png"),
  p2, width = 11, height = 13, dpi = 300
)

# Figure 3: EIC and XCMS effect-size concordance.
p3 <- ggplot(
  concordance[both_testable == TRUE],
  aes(x = EIC_log2FC, y = XCMS_log2FC)
) +
  geom_hline(yintercept = 0, linetype = 2, linewidth = 0.35) +
  geom_vline(xintercept = 0, linetype = 2, linewidth = 0.35) +
  geom_abline(slope = 1, intercept = 0, linetype = 3, linewidth = 0.45) +
  geom_point(size = 2, alpha = 0.8) +
  geom_text(
    aes(label = feature_id),
    size = 2.2,
    nudge_y = 0.025,
    check_overlap = TRUE
  ) +
  labs(
    title = "Concordance between EIC AUC and XCMS age effects",
    subtitle = paste0(
      n_direction_concordant, "/", n_both_testable,
      " features show concordant directions"
    ),
    x = "EIC AUC log2 fold change",
    y = "XCMS intensity log2 fold change"
  ) +
  theme_bw(base_size = 10) +
  theme(plot.title = element_text(face = "bold"))

ggsave(
  file.path(OUT_DIR, "04_FIGURES", "FIG3_EIC_XCMS_EFFECT_CONCORDANCE.pdf"),
  p3, width = 8, height = 7, device = "pdf"
)

ggsave(
  file.path(OUT_DIR, "04_FIGURES", "FIG3_EIC_XCMS_EFFECT_CONCORDANCE.png"),
  p3, width = 8, height = 7, dpi = 300
)

# ============================== 17. REPORT ==================================

n_testable <- sum(eic_stats$abundance_testable, na.rm = TRUE)
n_fdr <- sum(eic_stats$welch_FDR_BH_54 < 0.05, na.rm = TRUE)

sig <- eic_integrated[
  welch_FDR_BH_54 < 0.05,
  .(
    feature_id,
    compound_candidates,
    log2FC_aged_vs_young,
    fold_change_aged_vs_young,
    welch_p,
    welch_FDR_BH_54,
    effective_prioritization_tier,
    corrected_blank_evidence_class,
    bio_shape_supported_n
  )
]

report_file <- file.path(
  OUT_DIR,
  "05_REPORT",
  "STAGE15_FINAL_REPORT.txt"
)

con <- file(report_file, open = "wt", encoding = "UTF-8")

writeLines(c(
  "Stage 1.3.2.2.1.5 - Aging-associated NAD Metabolic Remodeling in Brain",
  paste0("Generated: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  "",
  "DESIGN",
  "Young: 3 months, n=10",
  "Aged: 25 months, n=10",
  "Tissue: Brain",
  "Strain: C57BL/6J.Nia",
  "Sex: Male, sourced from the original publication methods; sex was not populated in the sample metadata sheet.",
  "Dataset: MSV000087933, Figure 1 steady-state NAD metabolome, positive ion mode.",
  "",
  "INPUT AND PROCESSING",
  paste0("Stage141 input: ", STAGE141_DIR),
  paste0("Metadata input: ", META_FILE),
  paste0("EIC features: ", length(feature_cols_auc)),
  "No mzML files were reread.",
  "No XCMS processing or EIC extraction was rerun.",
  "No numeric Blank subtraction was applied.",
  "No missing-value imputation was performed.",
  "",
  "STATISTICAL METHODS",
  "Primary assay: EIC AUC, positive signals only, log2-transformed.",
  "Primary test: two-sided Welch t-test on log2 signal.",
  "Sensitivity: Wilcoxon rank-sum test.",
  "Multiple testing: Benjamini-Hochberg adjustment across all 54 candidate features; untestable features were assigned p=1 for this conservative family.",
  "Detection: Fisher exact test on detected vs non-detected counts.",
  "Sensitivity assays: XCMS feature intensity and EIC AUC normalized by total MS1 TIC.",
  "No arbitrary pseudocounts were added to zero values.",
  "",
  "RESULT COUNTS",
  paste0("Features abundance-testable (>= ",
         MIN_DETECTED_PER_GROUP_FOR_ABUNDANCE_TEST,
         " detections in each group): ", n_testable, "/54"),
  paste0("Features with EIC AUC BH-FDR <0.05: ", n_fdr),
  paste0("EIC/XCMS direction concordance: ",
         n_direction_concordant, "/", n_both_testable),
  paste0("EIC/XCMS Pearson correlation of log2 fold changes: ",
         signif(effect_correlation, 4)),
  "",
  "FEATURES WITH EIC AUC BH-FDR <0.05"
), con)

if (nrow(sig)) {
  capture.output(print(as.data.frame(sig), row.names = FALSE), file = con)
} else {
  writeLines("None.", con)
}

writeLines(c(
  "",
  "SAMPLE QC",
  capture.output(print(as.data.frame(qc_tests), row.names = FALSE)),
  "",
  "INTERPRETATION LIMITATIONS",
  "1. This is a reanalysis of the same public cohort used in the source publication, not an independent biological replication.",
  "2. Intensities are relative MS signals, not absolute concentrations.",
  "3. Candidate identities remain MS1-level annotations; no MS2 or authentic-standard confirmation is available in this positive-mode dataset.",
  "4. NAD+ and NADH adduct pairs are not independent metabolites and are interpreted as within-compound supportive evidence.",
  "5. NADPH features may show strong age-associated signal changes but retain the Stage141 chromatographic-shape limitation; statistical significance does not upgrade chemical identity.",
  "6. Exact injection order was not available in the current sample metadata. The original study README states that young and aged samples from a tissue were run together; this reduces, but does not eliminate, possible run-order effects.",
  "7. No sex adjustment was performed because the source cohort is reported as male.",
  "8. This steady-state analysis cannot infer NAD metabolic flux.",
  "",
  "SOURCE-PUBLICATION CONTEXT",
  "McReynolds et al., Cell Systems (2021), DOI: 10.1016/j.cels.2021.09.001.",
  "The source paper reports age-associated increases of NADH and NADPH in brain. Directional agreement in this reanalysis is contextual concordance within the same cohort, not independent validation.",
  ""
), con)

close(con)

# ============================ 18. FILE MANIFEST ============================

all_outputs <- list.files(
  OUT_DIR,
  recursive = TRUE,
  full.names = TRUE,
  include.dirs = FALSE
)

all_outputs <- all_outputs[file.info(all_outputs)$isdir %in% FALSE]

manifest <- data.table(
  file = substring(
    all_outputs,
    nchar(OUT_DIR) + 2L
  ),
  size_bytes = file.info(all_outputs)$size,
  modified = as.character(file.info(all_outputs)$mtime)
)

fwrite(
  manifest,
  file.path(OUT_DIR, "05_REPORT", "OUTPUT_FILE_MANIFEST.csv")
)

writeLines(
  capture.output(sessionInfo()),
  file.path(OUT_DIR, "05_REPORT", "R_SESSION_INFO.txt")
)

log_msg(
  "Stage completed successfully | abundance-testable=", n_testable,
  " | EIC FDR<0.05=", n_fdr,
  " | EIC/XCMS direction concordance=",
  n_direction_concordant, "/", n_both_testable
)

cat("\nStage 1.3.2.2.1.5 completed successfully.\n")
cat("Output directory:\n", OUT_DIR, "\n")
cat("Primary report:\n", report_file, "\n")
###############################################################################
