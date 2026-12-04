###############################################################################
# Stage 1.3.2.2.1.3 - Post-run correction and output refinement
# Version: 1.0.1
#
# This script reads the existing v1.0 Stage 1.3.2.2.1.3 outputs only.
# It does NOT import mzML, run XCMS, realign RT, regroup peaks, or fill gaps.
#
# Corrections:
# 1) Removes blank matched-peak count as an RT-alignment failure criterion.
#    Blank samples naturally have lower chromatographic complexity.
# 2) Keeps RT-shift tail and median-shift flags as descriptive review flags.
# 3) Deduplicates adduct-pair annotations that represent the same feature pair
#    but have alternative isomer annotations.
# 4) Reports row counts and unique-feature counts separately for candidate tiers.
# 5) Splits primary (Tier 1+2) and exploratory (Tier 3) intensity matrices.
# 6) Clarifies that MS1 screening tiers are not MSI identification levels.
###############################################################################

options(stringsAsFactors = FALSE)

PROJECT_ROOT <- "@AD8_ROOT@"
RESULT_ROOT <- file.path(
  PROJECT_ROOT,
  "Result2_AD_Global_Metabolic_Remodeling"
)

OUT_DIR <- file.path(
  RESULT_ROOT,
  "Stage1_3_2_2_1_3_Blank_Alignment_Robustness_and_NAD_Candidate_Prioritization_v1_0"
)

CORR_DIR <- file.path(
  OUT_DIR,
  "06_POSTRUN_CORRECTION_v1_0_1"
)

DIRS <- c(
  "01_RT_REVIEW_CORRECTED",
  "02_CANDIDATE_TIER_COUNTS",
  "03_ADDUCT_PAIR_DEDUPLICATION",
  "04_SPLIT_INTENSITY_MATRICES",
  "05_REPORT"
)

for (d in DIRS) {
  dir.create(
    file.path(CORR_DIR, d),
    recursive = TRUE,
    showWarnings = FALSE
  )
}

LOG_FILE <- file.path(
  CORR_DIR,
  "05_REPORT",
  "STAGE1_3_2_2_1_3_POSTRUN_CORRECTION_LOG.txt"
)

log_msg <- function(...) {
  line <- paste0(
    format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
    " | ",
    paste(..., collapse = "")
  )
  cat(line, "\n")
  cat(line, "\n", file = LOG_FILE, append = TRUE)
}

if (!requireNamespace("data.table", quietly = TRUE)) {
  stop("Package data.table is required.")
}

read_required <- function(path, label) {
  if (!file.exists(path)) {
    stop("Missing input: ", label, " | ", path)
  }
  data.table::fread(
    path,
    data.table = FALSE,
    check.names = FALSE,
    na.strings = c("", "NA", "NaN")
  )
}

write_safe <- function(x, path) {
  data.table::fwrite(
    data.table::as.data.table(x),
    file = path,
    na = ""
  )
  invisible(path)
}

collapse_unique <- function(x, sep = "; ") {
  x <- as.character(x)
  x <- x[!is.na(x) & nzchar(trimws(x))]
  x <- unique(x)
  if (length(x) == 0L) return("")
  paste(x, collapse = sep)
}

# ========================= 1. INPUT VALIDATION ==============================

rt_file <- file.path(
  OUT_DIR,
  "01_RT_ALIGNMENT_ROBUSTNESS",
  "FIG1_RT_ALIGNMENT_ROBUSTNESS_BY_SAMPLE.csv"
)

tier_file <- file.path(
  OUT_DIR,
  "03_NAD_CANDIDATE_PRIORITIZATION",
  "FIG1_NAD_PATHWAY_CANDIDATES_TIERED.csv"
)

unique_file <- file.path(
  OUT_DIR,
  "03_NAD_CANDIDATE_PRIORITIZATION",
  "FIG1_NAD_UNIQUE_FEATURE_PRIORITY_SUMMARY.csv"
)

pair_file <- file.path(
  OUT_DIR,
  "03_NAD_CANDIDATE_PRIORITIZATION",
  "FIG1_NAD_POTENTIAL_ADDUCT_COELUTION_PAIRS.csv"
)

matrix_file <- file.path(
  OUT_DIR,
  "04_NAD_CANDIDATE_INTENSITIES",
  "FIG1_NAD_PRIORITIZED_FEATURE_INTENSITY_MATRIX.rds"
)

required <- c(
  rt_file,
  tier_file,
  unique_file,
  pair_file,
  matrix_file
)

if (!dir.exists(OUT_DIR)) {
  stop("Stage 1.3.2.2.1.3 output directory not found: ", OUT_DIR)
}
if (any(!file.exists(required))) {
  stop(
    "One or more required v1.0 output files are missing:\n",
    paste(required[!file.exists(required)], collapse = "\n")
  )
}

rt <- read_required(rt_file, "RT alignment robustness table")
tier <- read_required(tier_file, "NAD candidate tier table")
unique_features <- read_required(unique_file, "NAD unique-feature summary")
pairs <- read_required(pair_file, "Potential adduct-pair table")
candidate_matrix <- readRDS(matrix_file)

if (!is.matrix(candidate_matrix) || !is.numeric(candidate_matrix)) {
  stop("Prioritized feature intensity RDS is not a numeric matrix.")
}
if (is.null(rownames(candidate_matrix)) ||
    is.null(colnames(candidate_matrix))) {
  stop("Prioritized feature intensity matrix must have row/column names.")
}

rt_required <- c(
  "sample_id", "sample_type", "n_matched_chrom_peaks",
  "median_rt_shift_seconds", "median_absolute_rt_shift_seconds",
  "q95_absolute_rt_shift_seconds", "max_absolute_rt_shift_seconds"
)
tier_required <- c(
  "feature_id", "compound", "prioritization_tier",
  "abs_ppm_error", "biological_detection_fraction"
)
unique_required <- c(
  "feature_id", "prioritization_tier"
)
pair_required <- c(
  "feature_id_1", "feature_id_2", "compound",
  "rt_difference_seconds", "observed_mz_difference_da",
  "expected_na_h_difference_da"
)

for (nm in rt_required) {
  if (!nm %in% names(rt)) stop("RT table missing column: ", nm)
}
for (nm in tier_required) {
  if (!nm %in% names(tier)) stop("Tier table missing column: ", nm)
}
for (nm in unique_required) {
  if (!nm %in% names(unique_features)) {
    stop("Unique-feature table missing column: ", nm)
  }
}
for (nm in pair_required) {
  if (!nm %in% names(pairs)) stop("Adduct pair table missing column: ", nm)
}

log_msg(
  "Correction started | tier rows=", nrow(tier),
  " | unique candidate features=", length(unique(tier$feature_id)),
  " | candidate matrix=", nrow(candidate_matrix), "x", ncol(candidate_matrix)
)

# ========================= 2. RT FLAG CORRECTION ============================

# The number of chromatographic peaks matched in a blank is not directly
# comparable with a biological sample: blanks generally have lower signal
# and lower feature complexity. Therefore, matched-peak count is retained as
# descriptive information but is NOT used to flag RT alignment quality.

rt$sample_type <- as.character(rt$sample_type)
rt$median_absolute_rt_shift_seconds <- as.numeric(
  rt$median_absolute_rt_shift_seconds
)
rt$q95_absolute_rt_shift_seconds <- as.numeric(
  rt$q95_absolute_rt_shift_seconds
)
rt$n_matched_chrom_peaks <- as.numeric(rt$n_matched_chrom_peaks)

bio <- rt[tolower(rt$sample_type) != "blank", , drop = FALSE]
blank <- rt[tolower(rt$sample_type) == "blank", , drop = FALSE]

if (nrow(bio) != 20L || nrow(blank) != 2L) {
  stop(
    "Expected 20 biological samples and 2 blanks; found ",
    nrow(bio), " and ", nrow(blank), "."
  )
}

bio_q95_median <- median(
  bio$q95_absolute_rt_shift_seconds,
  na.rm = TRUE
)
bio_q95_mad <- mad(
  bio$q95_absolute_rt_shift_seconds,
  constant = 1.4826,
  na.rm = TRUE
)
bio_median_abs_median <- median(
  bio$median_absolute_rt_shift_seconds,
  na.rm = TRUE
)

q95_review_limit <- max(
  5 * bio_q95_median,
  bio_q95_median + 5 * bio_q95_mad,
  na.rm = TRUE
)
median_abs_review_limit <- 5 * bio_median_abs_median

rt$q95_review_limit_seconds_corrected <- q95_review_limit
rt$median_abs_review_limit_seconds_corrected <- median_abs_review_limit

rt$matched_peak_count_interpretation <-
  "Descriptive only; blank chromatographic complexity is lower and count is not used as an RT alignment failure criterion."

rt$rt_review_flag_corrected <- ifelse(
  tolower(rt$sample_type) == "blank",
  ifelse(
    rt$q95_absolute_rt_shift_seconds > q95_review_limit |
      rt$median_absolute_rt_shift_seconds > median_abs_review_limit,
    "BLANK_RT_SHIFT_DISTRIBUTION_REQUIRES_REVIEW",
    "BLANK_WITHIN_DESCRIPTIVE_REFERENCE_SCREEN"
  ),
  "BIOLOGICAL_REFERENCE_SAMPLE"
)

rt$rt_review_reason_corrected <- ""
blank_rows <- which(tolower(rt$sample_type) == "blank")

for (i in blank_rows) {
  reasons <- character(0)

  if (rt$q95_absolute_rt_shift_seconds[i] > q95_review_limit) {
    reasons <- c(
      reasons,
      "Q95 absolute RT shift exceeds descriptive review limit"
    )
  }
  if (rt$median_absolute_rt_shift_seconds[i] > median_abs_review_limit) {
    reasons <- c(
      reasons,
      "Median absolute RT shift exceeds descriptive review limit"
    )
  }

  if (length(reasons) == 0L) {
    reasons <- "No flag by descriptive shift screen; not proof of blank suitability."
  }

  rt$rt_review_reason_corrected[i] <- paste(reasons, collapse = "; ")
}

rt_summary <- data.frame(
  metric = c(
    "Biological median Q95 absolute RT shift (s)",
    "Biological MAD of Q95 absolute RT shift (s)",
    "Descriptive Q95 review limit (s)",
    "Biological median absolute RT shift (s)",
    "Descriptive median-absolute-shift review limit (s)",
    "Blank1 median absolute RT shift (s)",
    "Blank2 median absolute RT shift (s)",
    "Blank1 Q95 absolute RT shift (s)",
    "Blank2 Q95 absolute RT shift (s)",
    "Blank1 matched chromatographic peaks (descriptive only)",
    "Blank2 matched chromatographic peaks (descriptive only)"
  ),
  value = c(
    bio_q95_median,
    bio_q95_mad,
    q95_review_limit,
    bio_median_abs_median,
    median_abs_review_limit,
    blank$median_absolute_rt_shift_seconds[
      match("Blank1", blank$sample_id)
    ],
    blank$median_absolute_rt_shift_seconds[
      match("Blank2", blank$sample_id)
    ],
    blank$q95_absolute_rt_shift_seconds[
      match("Blank1", blank$sample_id)
    ],
    blank$q95_absolute_rt_shift_seconds[
      match("Blank2", blank$sample_id)
    ],
    blank$n_matched_chrom_peaks[
      match("Blank1", blank$sample_id)
    ],
    blank$n_matched_chrom_peaks[
      match("Blank2", blank$sample_id)
    ]
  ),
  interpretation = c(
    rep(
      "Within-batch descriptive reference; not instrument-validated acceptance criteria.",
      5
    ),
    rep(
      "Blank RT shift distribution requires review; this does not establish global alignment failure.",
      4
    ),
    rep(
      "Descriptive only; not used as a QC failure criterion.",
      2
    )
  ),
  stringsAsFactors = FALSE
)

write_safe(
  rt,
  file.path(
    CORR_DIR,
    "01_RT_REVIEW_CORRECTED",
    "FIG1_RT_ALIGNMENT_ROBUSTNESS_BY_SAMPLE_CORRECTED.csv"
  )
)
write_safe(
  rt_summary,
  file.path(
    CORR_DIR,
    "01_RT_REVIEW_CORRECTED",
    "FIG1_BLANK_RT_ALIGNMENT_REVIEW_SUMMARY_CORRECTED.csv"
  )
)

# ======================== 3. UNIQUE FEATURE TIER COUNTS =====================

tier_order <- c(
  "TIER_1_HIGH_MASS_ACCURACY_AND_PREVALENCE",
  "TIER_2_INTERMEDIATE_MASS_ACCURACY",
  "TIER_3_EXPLORATORY_MASS_MATCH",
  "HOLD_NO_BIOLOGICAL_DETECTION",
  "HOLD_LOW_BIOLOGICAL_PREVALENCE",
  "NOT_PRIORITIZED_MASS_ERROR_GT_20_PPM"
)

tier_rows <- data.frame(
  prioritization_tier = tier_order,
  n_match_rows = vapply(
    tier_order,
    function(z) sum(tier$prioritization_tier == z, na.rm = TRUE),
    integer(1)
  ),
  n_unique_features = vapply(
    tier_order,
    function(z) length(unique(
      tier$feature_id[tier$prioritization_tier == z]
    )),
    integer(1)
  ),
  stringsAsFactors = FALSE
)

tier_rows <- tier_rows[
  tier_rows$n_match_rows > 0 | tier_rows$n_unique_features > 0,
  ,
  drop = FALSE
]

tier_rows$interpretation <- ifelse(
  tier_rows$prioritization_tier ==
    "TIER_1_HIGH_MASS_ACCURACY_AND_PREVALENCE",
  "Primary MS1 screening tier: absolute ppm error <=5 and biological prevalence >=80%. Not MSI Level 1.",
  ifelse(
    tier_rows$prioritization_tier ==
      "TIER_2_INTERMEDIATE_MASS_ACCURACY",
    "Primary-supporting MS1 screening tier: absolute ppm error >5 to <=10 and biological prevalence >=80%.",
    ifelse(
      tier_rows$prioritization_tier ==
        "TIER_3_EXPLORATORY_MASS_MATCH",
      "Exploratory only: absolute ppm error >10 to <=20 and biological prevalence >=80%.",
      "Held from biological candidate intensity analysis."
    )
  )
)

write_safe(
  tier_rows,
  file.path(
    CORR_DIR,
    "02_CANDIDATE_TIER_COUNTS",
    "FIG1_NAD_TIER_COUNTS_ROWS_AND_UNIQUE_FEATURES.csv"
  )
)

# Cross-check unique feature table and matrix columns.
tier1_ids <- unique(
  unique_features$feature_id[
    unique_features$prioritization_tier ==
      "TIER_1_HIGH_MASS_ACCURACY_AND_PREVALENCE"
  ]
)
tier2_ids <- unique(
  unique_features$feature_id[
    unique_features$prioritization_tier ==
      "TIER_2_INTERMEDIATE_MASS_ACCURACY"
  ]
)
tier3_ids <- unique(
  unique_features$feature_id[
    unique_features$prioritization_tier ==
      "TIER_3_EXPLORATORY_MASS_MATCH"
  ]
)

primary_ids <- intersect(
  unique(c(tier1_ids, tier2_ids)),
  colnames(candidate_matrix)
)
exploratory_ids <- intersect(
  tier3_ids,
  colnames(candidate_matrix)
)

if (length(intersect(primary_ids, exploratory_ids)) > 0L) {
  stop("A feature was assigned to both primary and exploratory tiers.")
}

# ======================== 4. SPLIT INTENSITY MATRICES ======================

primary_matrix <- candidate_matrix[
  ,
  primary_ids,
  drop = FALSE
]
exploratory_matrix <- candidate_matrix[
  ,
  exploratory_ids,
  drop = FALSE
]

saveRDS(
  primary_matrix,
  file.path(
    CORR_DIR,
    "04_SPLIT_INTENSITY_MATRICES",
    "FIG1_NAD_PRIMARY_TIER1_TIER2_INTENSITY_MATRIX.rds"
  )
)
saveRDS(
  exploratory_matrix,
  file.path(
    CORR_DIR,
    "04_SPLIT_INTENSITY_MATRICES",
    "FIG1_NAD_EXPLORATORY_TIER3_INTENSITY_MATRIX.rds"
  )
)

write_safe(
  data.frame(
    sample_id = rownames(primary_matrix),
    primary_matrix,
    check.names = FALSE
  ),
  file.path(
    CORR_DIR,
    "04_SPLIT_INTENSITY_MATRICES",
    "FIG1_NAD_PRIMARY_TIER1_TIER2_INTENSITY_MATRIX.csv"
  )
)

write_safe(
  data.frame(
    sample_id = rownames(exploratory_matrix),
    exploratory_matrix,
    check.names = FALSE
  ),
  file.path(
    CORR_DIR,
    "04_SPLIT_INTENSITY_MATRICES",
    "FIG1_NAD_EXPLORATORY_TIER3_INTENSITY_MATRIX.csv"
  )
)

# ======================== 5. DEDUPLICATE ADDUCT PAIRS ======================

pairs$feature_pair_key <- vapply(
  seq_len(nrow(pairs)),
  function(i) {
    ids <- sort(c(
      as.character(pairs$feature_id_1[i]),
      as.character(pairs$feature_id_2[i])
    ))
    paste(ids, collapse = "||")
  },
  character(1)
)

pair_groups <- split(pairs, pairs$feature_pair_key)

unique_pair_rows <- lapply(pair_groups, function(d) {
  first <- d[1, , drop = FALSE]
  compounds <- unique(
    as.character(d$compound[
      !is.na(d$compound) & nzchar(trimws(d$compound))
    ])
  )

  first$compound_candidates <- paste(compounds, collapse = "; ")
  first$n_compound_annotations <- length(compounds)
  first$isomer_or_compound_ambiguity <- length(compounds) > 1L
  first$n_annotation_rows_collapsed <- nrow(d)

  first$observed_vs_expected_adduct_delta_error_mDa <-
    (
      as.numeric(first$observed_mz_difference_da) -
        as.numeric(first$expected_na_h_difference_da)
    ) * 1000

  first$interpretation_corrected <- if (length(compounds) > 1L) {
    paste(
      "One unique co-eluting feature pair has multiple alternative isomer annotations.",
      "These annotations are not independent confirmations."
    )
  } else {
    paste(
      "One unique candidate [M+H]+/[M+Na]+ feature pair.",
      "Supportive MS1 evidence only; not confirmatory identification."
    )
  }

  first
})

unique_pairs <- do.call(rbind, unique_pair_rows)
rownames(unique_pairs) <- NULL

write_safe(
  unique_pairs,
  file.path(
    CORR_DIR,
    "03_ADDUCT_PAIR_DEDUPLICATION",
    "FIG1_NAD_POTENTIAL_ADDUCT_COELUSION_UNIQUE_FEATURE_PAIRS.csv"
  )
)

pair_count_summary <- data.frame(
  metric = c(
    "Original adduct-pair annotation rows",
    "Unique feature pairs after deduplication",
    "Annotation rows collapsed as alternative isomer labels",
    "Unique pairs with more than one compound annotation"
  ),
  value = c(
    nrow(pairs),
    nrow(unique_pairs),
    nrow(pairs) - nrow(unique_pairs),
    sum(unique_pairs$isomer_or_compound_ambiguity)
  ),
  stringsAsFactors = FALSE
)

write_safe(
  pair_count_summary,
  file.path(
    CORR_DIR,
    "03_ADDUCT_PAIR_DEDUPLICATION",
    "FIG1_NAD_ADDUCT_PAIR_DEDUPLICATION_SUMMARY.csv"
  )
)

# ============================= 6. CORE NAD TABLE ===========================

core_compounds <- c(
  "NAD+", "NADH", "NADP+", "NADPH", "NMN", "NR", "NAM",
  "N1-Methylnicotinamide",
  "N1-Methyl-2-pyridone-5-carboxamide",
  "N1-Methyl-4-pyridone-3-carboxamide",
  "ADP-ribose"
)

core <- tier[
  tier$compound %in% core_compounds,
  ,
  drop = FALSE
]

write_safe(
  core,
  file.path(
    CORR_DIR,
    "02_CANDIDATE_TIER_COUNTS",
    "FIG1_CORE_NAD_PATHWAY_CANDIDATES_REVIEW.csv"
  )
)

# ============================== 7. SUMMARY ================================

summary <- data.frame(
  metric = c(
    "Aligned biological samples",
    "Aligned blank samples",
    "Aligned XCMS features",
    "NAD/pathway match rows",
    "Unique NAD/pathway candidate features",
    "Tier 1 unique features",
    "Tier 2 unique features",
    "Tier 3 unique features",
    "Held unique features",
    "Primary Tier 1+2 intensity matrix features",
    "Exploratory Tier 3 intensity matrix features",
    "Original adduct-pair annotation rows",
    "Unique adduct feature pairs",
    "Unique adduct pairs with isomer ambiguity",
    "Pooled QC present",
    "Pooled QC RSD estimable",
    "Age-group differential testing performed",
    "Feature deletion performed"
  ),
  value = c(
    20,
    2,
    NA,
    nrow(tier),
    length(unique(tier$feature_id)),
    length(tier1_ids),
    length(tier2_ids),
    length(tier3_ids),
    length(unique(
      tier$feature_id[
        grepl("^HOLD_", tier$prioritization_tier)
      ]
    )),
    ncol(primary_matrix),
    ncol(exploratory_matrix),
    nrow(pairs),
    nrow(unique_pairs),
    sum(unique_pairs$isomer_or_compound_ambiguity),
    FALSE,
    FALSE,
    FALSE,
    FALSE
  ),
  stringsAsFactors = FALSE
)

write_safe(
  summary,
  file.path(
    CORR_DIR,
    "05_REPORT",
    "FIG1_STAGE13_CORRECTED_SUMMARY.csv"
  )
)

report <- c(
  "Stage 1.3.2.2.1.3 - Post-run correction v1.0.1",
  paste0("Generated: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  "",
  "This correction reads existing v1.0 outputs only. No raw MS processing was rerun.",
  "",
  "RT REVIEW",
  paste0("Biological median Q95 absolute shift (s): ", round(bio_q95_median, 4)),
  paste0("Descriptive Q95 review limit (s): ", round(q95_review_limit, 4)),
  paste0("Biological median absolute shift (s): ", round(bio_median_abs_median, 4)),
  paste0("Descriptive median absolute shift review limit (s): ", round(median_abs_review_limit, 4)),
  paste0("Blank1 median absolute shift (s): ", round(blank$median_absolute_rt_shift_seconds[match("Blank1", blank$sample_id)], 4)),
  paste0("Blank2 median absolute shift (s): ", round(blank$median_absolute_rt_shift_seconds[match("Blank2", blank$sample_id)], 4)),
  paste0("Blank1 Q95 absolute shift (s): ", round(blank$q95_absolute_rt_shift_seconds[match("Blank1", blank$sample_id)], 4)),
  paste0("Blank2 Q95 absolute shift (s): ", round(blank$q95_absolute_rt_shift_seconds[match("Blank2", blank$sample_id)], 4)),
  "The matched chromatographic peak count is retained as descriptive information only and is not used as an RT failure criterion because blank chromatographic complexity is lower.",
  "The large blank RT-shift upper tails remain a review concern; they do not prove global RT alignment failure.",
  "",
  "CANDIDATE TIERS",
  paste0("Tier 1 unique features: ", length(tier1_ids)),
  paste0("Tier 2 unique features: ", length(tier2_ids)),
  paste0("Tier 3 unique features: ", length(tier3_ids)),
  paste0("Primary Tier 1+2 matrix features: ", ncol(primary_matrix)),
  paste0("Exploratory Tier 3 matrix features: ", ncol(exploratory_matrix)),
  "Tier labels are project-specific MS1 screening categories, not MSI identification levels.",
  "",
  "ADDUCT PAIR DEDUPLICATION",
  paste0("Original annotation rows: ", nrow(pairs)),
  paste0("Unique feature pairs: ", nrow(unique_pairs)),
  paste0("Pairs with multiple isomer/compound annotations: ", sum(unique_pairs$isomer_or_compound_ambiguity)),
  "The same feature pair assigned to two isomer names is one feature pair, not two independent confirmations.",
  "Observed-versus-expected sodium/proton mass-delta residuals are reported in mDa; they should be interpreted alongside individual precursor mass errors, not as standalone ppm acceptance criteria.",
  "",
  "LIMITATIONS",
  "1. Blank subtype remains unspecified in source metadata.",
  "2. Blank RT ratios remain provisional pending review of the underlying per-peak RT adjustment distributions.",
  "3. No pooled QC samples are available; pooled-QC RSD cannot be estimated.",
  "4. MS1 exact-mass compatibility is not confirmed chemical identity.",
  "5. Isomeric compounds remain unresolved without orthogonal evidence.",
  "6. No feature deletion, imputation, concentration estimation, NAD+/NADH ratio calculation, flux inference, or age-group differential testing was performed."
)

writeLines(
  report,
  con = file.path(
    CORR_DIR,
    "05_REPORT",
    "FIG1_STAGE13_CORRECTED_REPORT.txt"
  ),
  useBytes = TRUE
)

capture.output(
  sessionInfo(),
  file = file.path(
    CORR_DIR,
    "05_REPORT",
    "R_SESSION_INFO.txt"
  )
)

log_msg(
  "Correction completed | primary features=", ncol(primary_matrix),
  " | exploratory features=", ncol(exploratory_matrix),
  " | unique adduct pairs=", nrow(unique_pairs)
)
log_msg("No raw mzML/XCMS processing was performed.")
log_msg("Original v1.0 outputs were preserved.")
cat("\nPOST-RUN CORRECTION COMPLETED\n")
cat("Output: ", CORR_DIR, "\n")
###############################################################################
# END
###############################################################################
