# =============================================================================
# RESULT 2 | STAGE 1.3.2.2
# NAD-SPECIFIC METABOLIC EVIDENCE RECOVERY AND PATHWAY RECONSTRUCTION
#
# Version: 1.0.0
# Encoding: UTF-8
#
# PRIMARY PURPOSE
#   Recover NAD-related evidence across:
#     1) DATA614 human AD metabolomics (607 frozen features)
#     2) MSV000087933 aging mouse multi-tissue NAD metabolomics
#     3) MSV000097345 TgF344-AD model brain/CSF/plasma metabolomics
#     4) PLOS Biology 2024 human AD brain multi-omics supplementary data
#     5) 2019 human AD plasma/CSF tryptophan-kynurenine supplementary data
#
# STRICT SCIENTIFIC BOUNDARIES
#   - Does NOT refit Stage 1.1 differential models.
#   - Does NOT refit Stage 1.2 clinical/pathology/interaction models.
#   - Does NOT refit Stage 1.3.1 network or module models.
#   - Imports frozen DATA614 results as reference evidence only.
#   - Does NOT interpret an exact-mass match as confirmed chemical identity.
#   - DATA614 acquisition polarity is unverified; positive/negative adduct
#     screens are provisional mass-compatibility screens only.
#   - Does NOT infer NAD+ deficiency from lipid or generic nucleotide changes.
#   - Does NOT infer NAD+ concentration or flux from pathway-enzyme expression.
#   - M01 is retained as the high-stability module context; M02 remains an
#     exploratory candidate and is not discarded.
#   - COMBAT/PAMPer are deliberately excluded; they belong to Result 3.
#   - Missing/unmapped external files are audited and do not generate results.
#
# INPUT ROOTS (default)
#   @AD8_ROOT@/Data_Organized_By_Dataset_20261110_v2/
#     AD_processed_DATA614/
#     MSV000087933_NAD_Aging/
#     MSV000097345_TgF344_AD/
#     EXTERNAL_NAD_EVIDENCE/PLOS_Biology_2024/
#     EXTERNAL_NAD_EVIDENCE/AD_2019_Plasma_CSF_Kynurenine/
#
# OUTPUT
#   @AD8_ROOT@/Result2_AD_Global_Metabolic_Remodeling/
#     Stage1_3_2_2_NAD_Specific_Evidence_Recovery_and_Pathway_Reconstruction/
#
# REQUIRED PACKAGES
#   data.table, ggplot2
# OPTIONAL
#   readxl (for xlsx/xls files)
#
# USER CONFIGURATION
#   The script creates DATASET_IMPORT_CONFIG_TEMPLATE.csv on first run.
#   Automatic import is attempted only when sample IDs, quantitative values,
#   and group metadata can be mapped unambiguously. Otherwise, fill the
#   template and rerun. No undocumented group labels are guessed.
# =============================================================================

options(stringsAsFactors = FALSE, scipen = 999, warn = 1)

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

HAS_READXL <- requireNamespace("readxl", quietly = TRUE)

# ------------------------------- 2. SETTINGS ---------------------------------

STAGE_VERSION <- "1.0.0"
EXPECTED_DATA614_SAMPLES <- 212L
EXPECTED_DATA614_FEATURES <- 607L
EXPECTED_DATA614_GROUPS <- c(Control = 20L, MCI = 89L, AD = 103L)

PPM_THRESHOLDS <- c(5, 10, 20)
MIN_GROUP_N <- 3L
MAX_TABLE_FILES_PER_DATASET <- 300L
MAX_FILE_SIZE_MB_TO_IMPORT <- 1500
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

DATA614_DIR <- file.path(DATA_ROOT, "AD_processed_DATA614")
MSV_AGING_DIR <- file.path(DATA_ROOT, "MSV000087933_NAD_Aging")
MSV_AD_DIR <- file.path(DATA_ROOT, "MSV000097345_TgF344_AD")

EXTERNAL_ROOT <- file.path(DATA_ROOT, "EXTERNAL_NAD_EVIDENCE")
PLOS_DIR <- file.path(EXTERNAL_ROOT, "PLOS_Biology_2024")
KYN_DIR <- file.path(EXTERNAL_ROOT, "AD_2019_Plasma_CSF_Kynurenine")

STAGE132_DIR <- file.path(
  RESULT_ROOT, "Stage1_3_2_DATA614_Global_Metabolic_Landscape_NAD_Network"
)
STAGE1321_DIR <- file.path(
  RESULT_ROOT,
  "Stage1_3_2_1_DATA614_Chemical_Identity_Annotation_QC_v1_0_5"
)

OUT_DIR <- file.path(
  RESULT_ROOT,
  "Stage1_3_2_2_NAD_Specific_Evidence_Recovery_and_Pathway_Reconstruction"
)

OUTPUT_DIRS <- c(
  "00_INPUT_AUDIT",
  "01_CURATED_NAD_REFERENCE",
  "02_DATA614_NAD_RESCREEN",
  "03_MSV000087933_AGING",
  "04_MSV000097345_AD_MODEL",
  "05_HUMAN_AD_SUPPLEMENTARY_EVIDENCE",
  "06_INTEGRATED_NAD_PATHWAY_NETWORK",
  "07_FIGURES",
  "08_REPORT",
  "09_OBJECTS"
)
for (d in OUTPUT_DIRS) {
  dir.create(file.path(OUT_DIR, d), recursive = TRUE, showWarnings = FALSE)
}

LOG_FILE <- file.path(OUT_DIR, "08_REPORT", "STAGE1_3_2_2_RUN_LOG.txt")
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
  dt <- as.data.table(x)
  if (is.null(dim(dt)) || ncol(dt) == 0L) {
    dt <- data.table(status = character())
  }
  fwrite(dt, path, na = "")
  invisible(path)
}

write_empty <- function(path, columns) {
  z <- as.data.table(setNames(
    replicate(length(columns), character(), simplify = FALSE),
    columns
  ))
  write_dt(z, path)
}

read_csv_safe <- function(path) {
  if (is.null(path) || length(path) != 1L || is.na(path) ||
      !nzchar(path) || !file.exists(path)) return(NULL)
  tryCatch(
    fread(path, data.table = TRUE, check.names = FALSE, fill = TRUE),
    error = function(e) {
      log_msg("Could not read CSV: ", path, " | ", conditionMessage(e))
      NULL
    }
  )
}

find_col <- function(x, candidates) {
  if (is.null(x) || is.null(names(x))) return(NA_character_)
  nms <- names(x)
  idx <- match(tolower(candidates), tolower(nms), nomatch = 0L)
  idx <- idx[idx > 0L]
  if (!length(idx)) return(NA_character_)
  nms[idx[1L]]
}

safe_num <- function(x) {
  suppressWarnings(as.numeric(gsub(",", "", as.character(x), fixed = TRUE)))
}

norm_key <- function(x) {
  z <- tolower(trimws(as.character(x)))
  z[is.na(z)] <- ""
  gsub("[^a-z0-9]", "", z, perl = TRUE)
}

first_nonempty <- function(x) {
  x <- as.character(x)
  x <- x[!is.na(x) & nzchar(trimws(x))]
  if (!length(x)) NA_character_ else x[1L]
}

# ------------------------ 4. CURATED NAD REFERENCE ----------------------------

# Formulae are neutral-formula representations for exact-mass compatibility.
# Formula/adduct matches are Level-4 hypotheses unless supported by MS/MS,
# authentic standards, and appropriate retention-time evidence.
nad_ref <- data.table(
  compound = c(
    "NAD+", "NADH", "NADP+", "NADPH",
    "Nicotinamide mononucleotide", "Nicotinamide riboside",
    "Nicotinamide", "Nicotinic acid", "Nicotinic acid riboside",
    "Nicotinic acid mononucleotide", "Nicotinic acid adenine dinucleotide",
    "Quinolinic acid", "Tryptophan", "Kynurenine",
    "3-Hydroxykynurenine", "3-Hydroxyanthranilic acid",
    "Anthranilic acid", "Kynurenic acid", "Xanthurenic acid",
    "Picolinic acid", "1-Methylnicotinamide",
    "N1-Methyl-2-pyridone-5-carboxamide", "N1-Methyl-4-pyridone-3-carboxamide",
    "ADP-ribose", "Cyclic ADP-ribose", "Nicotinamide N-oxide",
    "Adenosine", "AMP", "ADP", "ATP"
  ),
  formula = c(
    "C21H27N7O14P2", "C21H29N7O14P2",
    "C21H28N7O17P3", "C21H30N7O17P3",
    "C11H15N2O8P", "C11H15N2O5",
    "C6H6N2O", "C6H5NO2", "C11H14NO6",
    "C11H14NO9P", "C21H26N6O15P2",
    "C7H5NO4", "C11H12N2O2", "C10H12N2O3",
    "C10H12N2O4", "C7H7NO3", "C7H7NO2",
    "C10H7NO3", "C10H7NO4", "C6H5NO2",
    "C7H8N2O", "C7H6N2O3", "C7H6N2O3",
    "C15H23N5O14P2", "C15H21N5O13P2", "C6H6N2O2",
    "C10H13N5O4", "C10H14N5O7P", "C10H15N5O10P2",
    "C10H16N5O13P3"
  ),
  pathway_primary = c(
    "NAD redox pool", "NAD redox pool", "NADP redox pool", "NADP redox pool",
    "NAD salvage synthesis", "NAD salvage synthesis",
    "NAD salvage synthesis / degradation", "Preiss-Handler pathway",
    "Preiss-Handler pathway", "Preiss-Handler pathway",
    "Preiss-Handler pathway / NAD synthesis",
    "Tryptophan-kynurenine de novo NAD synthesis",
    "Tryptophan-kynurenine de novo NAD synthesis",
    "Tryptophan-kynurenine de novo NAD synthesis",
    "Tryptophan-kynurenine de novo NAD synthesis",
    "Tryptophan-kynurenine de novo NAD synthesis",
    "Tryptophan-kynurenine de novo NAD synthesis",
    "Tryptophan-kynurenine branch metabolism",
    "Tryptophan-kynurenine branch metabolism",
    "Tryptophan-kynurenine branch metabolism",
    "NAD degradation / methylation",
    "NAD degradation / methylation",
    "NAD degradation / methylation",
    "NAD consumption / CD38-PARP products",
    "NAD consumption / CD38 products",
    "NAD salvage / oxidation-related",
    "Adjacent nucleotide context",
    "Adjacent nucleotide context",
    "Adjacent nucleotide context",
    "Adjacent nucleotide context"
  ),
  pathway_role = c(
    "oxidized cofactor", "reduced cofactor",
    "oxidized phosphorylated cofactor", "reduced phosphorylated cofactor",
    "direct salvage intermediate", "direct salvage precursor",
    "salvage substrate and degradation product", "Preiss-Handler precursor",
    "Preiss-Handler precursor", "Preiss-Handler intermediate",
    "Preiss-Handler intermediate", "de novo synthesis intermediate",
    "de novo synthesis substrate", "de novo synthesis intermediate",
    "de novo synthesis intermediate", "de novo synthesis intermediate",
    "kynurenine branch intermediate", "kynurenine branch product",
    "kynurenine branch product", "kynurenine branch product",
    "NAD degradation product", "NAD degradation product",
    "NAD degradation product", "NAD consumption product",
    "NAD consumption product", "related metabolite",
    "nucleotide context only", "nucleotide context only",
    "nucleotide context only", "nucleotide context only"
  ),
  evidence_class = c(
    "direct_NAD_metabolite", "direct_NAD_metabolite",
    "direct_NAD_metabolite", "direct_NAD_metabolite",
    "direct_NAD_pathway_metabolite", "direct_NAD_pathway_metabolite",
    "direct_NAD_pathway_metabolite", "direct_NAD_pathway_metabolite",
    "direct_NAD_pathway_metabolite", "direct_NAD_pathway_metabolite",
    "direct_NAD_pathway_metabolite", "de_novo_NAD_intermediate",
    "de_novo_NAD_intermediate", "de_novo_NAD_intermediate",
    "de_novo_NAD_intermediate", "de_novo_NAD_intermediate",
    "kynurenine_branch", "kynurenine_branch", "kynurenine_branch",
    "kynurenine_branch", "NAD_degradation", "NAD_degradation",
    "NAD_degradation", "NAD_consumption", "NAD_consumption",
    "NAD_related", "adjacent_nucleotide_context",
    "adjacent_nucleotide_context", "adjacent_nucleotide_context",
    "adjacent_nucleotide_context"
  ),
  synonyms = c(
    "nad;nad+;diphosphopyridine nucleotide;nicotinamide adenine dinucleotide",
    "nadh;reduced nad;dihydronicotinamide adenine dinucleotide",
    "nadp;nadp+;nicotinamide adenine dinucleotide phosphate",
    "nadph;reduced nadp",
    "nmn;beta-nmn;nicotinamide mononucleotide",
    "nr;nicotinamide riboside;beta-nicotinamide riboside",
    "nam;nicotinamide;niacinamide",
    "na;nicotinic acid;niacin",
    "nar;nicotinic acid riboside;nicotinate riboside",
    "namn;nicotinic acid mononucleotide;nicotinate mononucleotide",
    "naad;deamido nad;nicotinic acid adenine dinucleotide",
    "quinolinic acid;quinolinate;qa",
    "tryptophan;trp",
    "kynurenine;l-kynurenine;kyn",
    "3-hydroxykynurenine;3-hk",
    "3-hydroxyanthranilic acid;3-haa",
    "anthranilic acid;anthranilate",
    "kynurenic acid;kyna",
    "xanthurenic acid;xan",
    "picolinic acid;picolinate",
    "1-methylnicotinamide;1-mnam;me-nam",
    "2-py;2-pyridone-5-carboxamide;N1-methyl-2-pyridone-5-carboxamide",
    "4-py;4-pyridone-3-carboxamide;N1-methyl-4-pyridone-3-carboxamide",
    "adp-ribose;adenosine diphosphate ribose;adr",
    "cyclic adp-ribose;cadpr",
    "nicotinamide n-oxide;nam n-oxide",
    "adenosine",
    "amp;adenosine monophosphate",
    "adp;adenosine diphosphate",
    "atp;adenosine triphosphate"
  ),
  intrinsic_cation = c(
    FALSE, FALSE, FALSE, FALSE, FALSE, TRUE,
    FALSE, FALSE, FALSE, FALSE, FALSE,
    FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE,
    FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE,
    FALSE, FALSE, FALSE, FALSE, FALSE
  ),
  include_in_core_NAD_network = c(
    rep(TRUE, 26), rep(FALSE, 4)
  )
)

# Exact masses are calculated from monoisotopic atomic masses in the script.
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
  K = 38.96370648640
)
PROTON <- 1.007276466621
ELECTRON <- 0.000548579909
MASS_SHIFTS <- data.table(
  ion_mode = c(
    "positive", "positive", "positive", "positive", "positive",
    "negative", "negative", "negative", "negative", "negative"
  ),
  adduct = c(
    "[M+H]+", "[M+Na]+", "[M+NH4]+", "[M+K]+", "[M+2H]2+",
    "[M-H]-", "[M+Cl]-", "[M+FA-H]-", "[M+Ac-H]-", "[M-2H]2-"
  ),
  shift = c(
    PROTON, 22.989218, 18.033823, 38.963158, 2 * PROTON,
    -PROTON, 34.969402, 44.998203, 59.013853, -2 * PROTON
  ),
  charge = c(1, 1, 1, 1, 2, -1, -1, -1, -1, -2)
)

parse_formula_mass <- function(formula) {
  f <- gsub("[[:space:]]+", "", as.character(formula))
  if (is.na(f) || !nzchar(f)) return(NA_real_)
  pat <- "([A-Z][a-z]?)([0-9]*)"
  starts <- gregexpr(pat, f, perl = TRUE)[[1L]]
  if (length(starts) == 1L && starts[1L] == -1L) return(NA_real_)
  tokens <- regmatches(f, list(starts))[[1L]]
  if (paste(tokens, collapse = "") != f) return(NA_real_)
  elems <- sub(pat, "\\1", tokens, perl = TRUE)
  counts <- suppressWarnings(as.numeric(sub(pat, "\\2", tokens, perl = TRUE)))
  counts[is.na(counts) | counts == 0] <- 1
  if (any(!elems %in% names(atomic_mass))) return(NA_real_)
  sum(atomic_mass[elems] * counts)
}

nad_ref[, neutral_exact_mass := vapply(formula, parse_formula_mass, numeric(1))]
nad_ref[, formula_mass_status := ifelse(
  is.finite(neutral_exact_mass), "calculated", "formula_parse_failed"
)]
write_dt(
  nad_ref,
  file.path(OUT_DIR, "01_CURATED_NAD_REFERENCE", "NAD_METABOLITE_PATHWAY_REFERENCE.csv")
)

enzyme_ref <- data.table(
  gene_symbol = c(
    "NAMPT", "NMNAT1", "NMNAT2", "NMNAT3", "NMRK1", "NMRK2",
    "NAPRT", "QPRT", "KYNU", "HAAO", "AFMID", "NADSYN1",
    "CD38", "BST1", "PARP1", "PARP2", "SARM1", "NNMT",
    "NADK", "NADK2", "SIRT1", "SIRT2", "SIRT3"
  ),
  pathway_role = c(
    "NAM salvage rate-limiting enzyme", "NMN to NAD synthesis",
    "NMN to NAD synthesis", "NMN to NAD synthesis",
    "NR to NMN phosphorylation", "NR to NMN phosphorylation",
    "Preiss-Handler pathway", "Quinolinic acid to NaMN",
    "Kynurenine pathway", "Kynurenine pathway",
    "Kynurenine pathway", "NaAD to NAD synthesis",
    "NAD consumption and cADPR generation", "NAD glycohydrolase-related",
    "NAD consumption for PARylation", "NAD consumption for PARylation",
    "NAD cleavage and axon degeneration pathway",
    "Nicotinamide methylation", "NAD to NADP phosphorylation",
    "Mitochondrial NAD kinase", "NAD-dependent deacetylase",
    "NAD-dependent deacetylase", "Mitochondrial NAD-dependent deacetylase"
  ),
  pathway_group = c(
    "Salvage", "Salvage", "Salvage", "Salvage", "NR salvage", "NR salvage",
    "Preiss-Handler", "De novo", "De novo", "De novo", "De novo",
    "Preiss-Handler / terminal synthesis",
    "Consumption", "Consumption", "Consumption", "Consumption",
    "Consumption", "Degradation", "NADP synthesis", "NADP synthesis",
    "Sirtuin signaling", "Sirtuin signaling", "Sirtuin signaling"
  ),
  evidence_type = "enzyme_or_regulator_reference_only"
)
write_dt(
  enzyme_ref,
  file.path(OUT_DIR, "01_CURATED_NAD_REFERENCE", "NAD_PATHWAY_ENZYME_REFERENCE.csv")
)

# --------------------------- 5. MASS SCREEN HELPERS ----------------------------

cross_join <- function(a, b) {
  aa <- copy(as.data.table(a))
  bb <- copy(as.data.table(b))
  aa[, .cross_key_stage1322 := 1L]
  bb[, .cross_key_stage1322 := 1L]
  ans <- merge(
    aa, bb, by = ".cross_key_stage1322",
    allow.cartesian = TRUE, sort = FALSE
  )
  ans[, .cross_key_stage1322 := NULL]
  ans
}

screen_mass_candidates <- function(feature_dt, ppm_thresholds = PPM_THRESHOLDS) {
  if (is.null(feature_dt) || nrow(feature_dt) == 0L) {
    return(data.table())
  }
  required <- c("feature_id", "observed_mz")
  if (!all(required %in% names(feature_dt))) return(data.table())

  f <- copy(as.data.table(feature_dt))
  f[, observed_mz := safe_num(observed_mz)]
  f <- f[is.finite(observed_mz) & observed_mz > 0]
  if (!nrow(f)) return(data.table())

  ref <- nad_ref[is.finite(neutral_exact_mass)]
  # Both modes are screened because DATA614 polarity is not documented.
  grid <- cross_join(cross_join(f, ref), MASS_SHIFTS)
  grid[, theoretical_mz := fifelse(
    charge > 0,
    (neutral_exact_mass + shift) / abs(charge),
    (neutral_exact_mass + shift) / abs(charge)
  )]
  # Nicotinamide riboside is represented as a pre-existing cation [M]+.
  grid[
    compound == "Nicotinamide riboside" & adduct == "[M+H]+",
    theoretical_mz := neutral_exact_mass - ELECTRON
  ]
  grid[
    compound == "Nicotinamide riboside" & adduct == "[M+H]+",
    adduct := "[M]+ (intrinsic cation)"
  ]
  grid[, ppm_error := (observed_mz - theoretical_mz) /
         theoretical_mz * 1e6]
  grid[, abs_ppm_error := abs(ppm_error)]
  grid[, annotation_level := "Level 4: exact-mass/adduct compatibility hypothesis"]
  grid[, acquisition_mode_verified := FALSE]

  keep <- grid[abs_ppm_error <= max(ppm_thresholds)]
  if (!nrow(keep)) {
    return(data.table(
      feature_id = character(),
      compound = character(),
      pathway_primary = character(),
      evidence_class = character(),
      observed_mz = numeric(),
      theoretical_mz = numeric(),
      ppm_error = numeric(),
      abs_ppm_error = numeric(),
      ion_mode = character(),
      adduct = character(),
      charge = numeric(),
      annotation_level = character(),
      acquisition_mode_verified = logical()
    ))
  }
  keep[, formula_isomer_count := uniqueN(compound), by = .(feature_id, formula)]
  keep[, isomer_ambiguity := formula_isomer_count > 1L]
  keep[, ppm_band := fifelse(
    abs_ppm_error <= 5, "<=5 ppm",
    fifelse(abs_ppm_error <= 10, "5-10 ppm", "10-20 ppm")
  )]
  keep[order(abs_ppm_error)]
}

# ------------------------- 6. DATA614 FROZEN IMPORT ----------------------------

log_msg("STAGE 1.3.2.2 STARTED | Version ", STAGE_VERSION)
log_msg("DATA614 source: ", DATA614_DIR)
log_msg("MSV aging source: ", MSV_AGING_DIR)
log_msg("MSV AD model source: ", MSV_AD_DIR)
log_msg("Output: ", OUT_DIR)
log_msg("Frozen Stage 1.1/1.2/1.3.1/1.3.2 results will be imported only.")
log_msg("No original feature-level models will be refitted.")

feature_qc_file <- file.path(
  STAGE1321_DIR, "01_FORMULA_AND_REFERENCE_QC",
  "DATA614_FEATURE_CHEMICAL_IDENTITY_QC.csv"
)
feature_coord_file <- file.path(
  STAGE1321_DIR, "00_INPUT_AUDIT", "ALIGNED_FEATURE_COORDINATES.csv"
)
frozen_integrated_file <- file.path(
  STAGE132_DIR, "05_FROZEN_EVIDENCE_INTEGRATION",
  "DATA614_ALL_FEATURES_FROZEN_EVIDENCE_INTEGRATION.csv"
)
frozen_annotation_file <- file.path(
  STAGE132_DIR, "01_FEATURE_ANNOTATION",
  "ALL_607_FEATURES_ANNOTATION_AND_EVIDENCE.csv"
)
module_stability_file <- file.path(
  STAGE132_DIR, "05_FROZEN_EVIDENCE_INTEGRATION",
  "STAGE1313_MODULE_ASSIGNMENT_STABILITY_SUMMARY_IMPORTED.csv"
)
stage132_nad_file <- file.path(
  STAGE132_DIR, "04_NAD_NETWORK",
  "DATA614_NAD_RELATED_CANDIDATES_WITH_FROZEN_EVIDENCE_5PPM.csv"
)

# DATA614 primary inputs are required for this stage.
data614_matrix_file <- file.path(
  DATA614_DIR, "AD_processed_DATA614__primary_matrix.rds"
)
data614_sample_file <- file.path(
  DATA614_DIR, "AD_processed_DATA614__sample_map.csv"
)
data614_annotation_file <- file.path(
  DATA614_DIR, "AD_processed_DATA614__source_annotation.csv"
)

data614_status <- "not_processed"
data614_candidates <- data.table()
data614_feature_context <- data.table()
data614_mass_hits <- data.table()

if (all(file.exists(c(
  data614_matrix_file, data614_sample_file, data614_annotation_file
)))) {
  X614 <- as.matrix(readRDS(data614_matrix_file))
  storage.mode(X614) <- "numeric"
  meta614 <- fread(data614_sample_file, data.table = TRUE, check.names = FALSE)
  ann614 <- fread(data614_annotation_file, data.table = TRUE, check.names = FALSE)

  sid_col <- find_col(meta614, c("sample_id"))
  fid_col <- find_col(ann614, c("feature", "feature_id"))
  mz_col <- find_col(ann614, c("reported_mass", "observed_mz", "mz", "m_z"))
  rt_col <- find_col(ann614, c("retention_time", "rt_min", "retention_time_min", "rt"))

  if (is.na(sid_col) || is.na(fid_col) || is.na(mz_col)) {
    stop("DATA614 source files lack required sample_id/feature_id/mz fields.")
  }
  if (is.null(rownames(X614)) || is.null(colnames(X614))) {
    stop("DATA614 primary_matrix.rds must contain sample and feature dimnames.")
  }
  if (!setequal(rownames(X614), as.character(meta614[[sid_col]]))) {
    stop("DATA614 matrix sample IDs do not match sample_map.")
  }
  if (!setequal(colnames(X614), as.character(ann614[[fid_col]]))) {
    stop("DATA614 matrix feature IDs do not match source_annotation.")
  }

  coords614 <- data.table(
    feature_id = as.character(ann614[[fid_col]]),
    observed_mz = safe_num(ann614[[mz_col]]),
    rt_min = if (!is.na(rt_col)) safe_num(ann614[[rt_col]]) else NA_real_
  )
  coords614 <- coords614[match(colnames(X614), feature_id)]
  stopifnot(identical(coords614$feature_id, colnames(X614)))

  # Import Stage 1.3.2.1 chemical QC and Stage 1.3.2 frozen evidence.
  qc614 <- read_csv_safe(feature_qc_file)
  if (!is.null(qc614) && "feature_id" %in% names(qc614)) {
    data614_feature_context <- merge(
      coords614, qc614, by = "feature_id", all.x = TRUE, sort = FALSE
    )
  } else {
    data614_feature_context <- copy(coords614)
  }

  module_stability614 <- read_csv_safe(module_stability_file)
  if (!is.null(module_stability614)) {
    write_dt(
      module_stability614,
      file.path(
        OUT_DIR, "02_DATA614_NAD_RESCREEN",
        "FROZEN_MODULE_STABILITY_SUMMARY_IMPORTED_NO_REFIT.csv"
      )
    )
  }

  frozen614 <- read_csv_safe(frozen_integrated_file)
  if (!is.null(frozen614) && "feature_id" %in% names(frozen614)) {
    data614_feature_context <- merge(
      data614_feature_context, frozen614,
      by = "feature_id", all.x = TRUE, suffixes = c("", "_frozen"),
      sort = FALSE
    )
  }

  stage132_annotation <- read_csv_safe(frozen_annotation_file)
  if (!is.null(stage132_annotation) && "feature_id" %in% names(stage132_annotation)) {
    # Import only descriptive/pathway columns not already present.
    keep_cols <- intersect(
      c(
        "feature_id", "candidate_compounds_5ppm",
        "candidate_pathways_5ppm", "chemical_identity_status",
        "n_candidate_records_5ppm", "n_unique_compounds_5ppm"
      ),
      names(stage132_annotation)
    )
    stage132_annotation <- stage132_annotation[, ..keep_cols]
    data614_feature_context <- merge(
      data614_feature_context, stage132_annotation,
      by = "feature_id", all.x = TRUE,
      suffixes = c("", "_stage132"), sort = FALSE
    )
  }

  frozen_import_audit <- data.table(
    stage1321_feature_qc_found = file.exists(feature_qc_file),
    stage132_frozen_feature_evidence_found = file.exists(frozen_integrated_file),
    stage132_full_annotation_found = file.exists(frozen_annotation_file),
    stage1313_module_stability_summary_found = file.exists(module_stability_file),
    original_models_refitted = FALSE
  )
  write_dt(
    frozen_import_audit,
    file.path(
      OUT_DIR, "00_INPUT_AUDIT",
      "DATA614_FROZEN_EVIDENCE_IMPORT_AUDIT.csv"
    )
  )

  # Re-screen every DATA614 feature against an expanded NAD pathway library.
  # Both positive and negative adducts are screened; neither is verified mode.
  data614_mass_hits <- screen_mass_candidates(coords614)
  if (nrow(data614_mass_hits)) {
    for (ppm in PPM_THRESHOLDS) {
      z <- data614_mass_hits[abs_ppm_error <= ppm]
      write_dt(
        z,
        file.path(
          OUT_DIR, "02_DATA614_NAD_RESCREEN",
          paste0("DATA614_NAD_MASS_COMPATIBILITY_ALL_MODES_", ppm, "PPM.csv")
        )
      )
    }
    data614_candidates <- data614_mass_hits[abs_ppm_error <= 10]
  } else {
    for (ppm in PPM_THRESHOLDS) {
      write_empty(
        file.path(
          OUT_DIR, "02_DATA614_NAD_RESCREEN",
          paste0("DATA614_NAD_MASS_COMPATIBILITY_ALL_MODES_", ppm, "PPM.csv")
        ),
        c(
          "feature_id", "compound", "pathway_primary", "evidence_class",
          "observed_mz", "theoretical_mz", "ppm_error", "abs_ppm_error",
          "ion_mode", "adduct", "charge", "annotation_level"
        )
      )
    }
  }

  # Attach frozen module and clinical/pathology evidence without refitting.
  if (nrow(data614_candidates)) {
    context_cols <- intersect(
      c(
        "feature_id", "frozen_module", "module_id",
        "probability_same_as_frozen", "probability_M01", "probability_M02",
        "retention_tier_corrected", "network_degree",
        "FDR_AD_vs_Control", "FDR_AD_vs_MCI", "FDR_MCI_vs_Control",
        "MMSE_FDR_within_marker", "CSF_Amyloid_FDR_within_marker",
        "CSF_Total_tau_FDR_within_marker", "CSF_pTau_FDR_within_marker",
        "any_differential_FDR05", "any_clinical_FDR05_within_marker",
        "any_interaction_FDR05_within_marker"
      ),
      names(data614_feature_context)
    )
    ctx <- unique(data614_feature_context[, ..context_cols], by = "feature_id")
    data614_candidates <- merge(
      data614_candidates, ctx, by = "feature_id",
      all.x = TRUE, sort = FALSE
    )
    if (!"frozen_module" %in% names(data614_candidates)) {
      if ("module_id" %in% names(data614_candidates)) {
        data614_candidates[, frozen_module := as.character(module_id)]
      } else {
        data614_candidates[, frozen_module := NA_character_]
      }
    }
    for (cc in c("any_differential_FDR05",
                 "any_clinical_FDR05_within_marker",
                 "any_interaction_FDR05_within_marker")) {
      if (!cc %in% names(data614_candidates)) data614_candidates[, (cc) := NA]
    }
    data614_candidates[, module_interpretation := fifelse(
      frozen_module == "M01", "M01 high-stability context",
      fifelse(frozen_module == "M02", "M02 exploratory context",
              "module context unavailable")
    )]
    data614_candidates[, clinical_evidence_interpretation := fifelse(
      !is.na(any_differential_FDR05) & any_differential_FDR05,
      "At least one frozen differential result FDR<0.05",
      fifelse(
        !is.na(any_clinical_FDR05_within_marker) & any_clinical_FDR05_within_marker,
        "At least one frozen clinical association FDR<0.05 within marker",
        "No frozen FDR<0.05 flag; do not refit"
      )
    )]
    write_dt(
      data614_candidates[order(abs_ppm_error)],
      file.path(
        OUT_DIR, "02_DATA614_NAD_RESCREEN",
        "DATA614_NAD_CANDIDATES_WITH_FROZEN_EVIDENCE.csv"
      )
    )
  } else {
    write_empty(
      file.path(
        OUT_DIR, "02_DATA614_NAD_RESCREEN",
        "DATA614_NAD_CANDIDATES_WITH_FROZEN_EVIDENCE.csv"
      ),
      c("feature_id", "compound", "pathway_primary", "evidence_class")
    )
  }

  write_dt(
    data614_feature_context,
    file.path(
      OUT_DIR, "02_DATA614_NAD_RESCREEN",
      "DATA614_ALL_FEATURES_FROZEN_CONTEXT_IMPORTED.csv"
    )
  )

  # Keep M01 and M02 visible in the summary; do not filter M02 away.
  if (nrow(data614_candidates)) {
    module_summary <- data614_candidates[
      , .(
        n_candidate_records = .N,
        n_unique_features = uniqueN(feature_id),
        n_compounds = uniqueN(compound),
        compounds = paste(sort(unique(compound)), collapse = "; "),
        median_abs_ppm = median(abs_ppm_error, na.rm = TRUE)
      ),
      by = .(module_interpretation, pathway_primary, evidence_class)
    ]
  } else {
    module_summary <- data.table(
      module_interpretation = character(),
      pathway_primary = character(),
      evidence_class = character(),
      n_candidate_records = integer(),
      n_unique_features = integer(),
      n_compounds = integer(),
      compounds = character(),
      median_abs_ppm = numeric()
    )
  }
  write_dt(
    module_summary,
    file.path(
      OUT_DIR, "02_DATA614_NAD_RESCREEN",
      "DATA614_NAD_CANDIDATES_BY_MODULE_AND_PATHWAY.csv"
    )
  )

  data614_status <- "processed; frozen results imported; expanded mass screen completed"
  log_msg(
    "DATA614 validated: ", nrow(X614), " samples x ", ncol(X614),
    " features; expanded NAD mass hits within 10 ppm = ",
    nrow(data614_candidates), "."
  )
} else {
  data614_status <- "required DATA614 files missing"
  log_msg("WARNING: DATA614 primary inputs not found; DATA614 substage skipped.")
}

# ------------------------ 7. EXTERNAL DATA DISCOVERY ---------------------------

# All files are inventoried. Only tabular files are parsed. Raw vendor files
# (e.g., .raw) and mzML files are listed but are not peak-picked or quantified.
tabular_extensions <- c(
  "csv", "tsv", "txt", "tab", "mztab", "xlsx", "xls", "rds", "rda", "rdata"
)

is_tabular_path <- function(path) {
  tolower(tools::file_ext(path)) %in% tabular_extensions
}

file_inventory_one <- function(dataset_id, folder) {
  if (!dir.exists(folder)) {
    return(data.table(
      dataset_id = dataset_id, file_path = NA_character_,
      file_name = NA_character_, extension = NA_character_,
      size_mb = NA_real_, status = "directory_missing"
    ))
  }
  ff <- list.files(folder, recursive = TRUE, full.names = TRUE, all.files = FALSE)
  if (!length(ff)) {
    return(data.table(
      dataset_id = dataset_id, file_path = NA_character_,
      file_name = NA_character_, extension = NA_character_,
      size_mb = NA_real_, status = "directory_empty"
    ))
  }
  info <- file.info(ff)
  data.table(
    dataset_id = dataset_id,
    file_path = ff,
    file_name = basename(ff),
    extension = tolower(tools::file_ext(ff)),
    size_mb = round(info$size / 1024^2, 3),
    status = "found"
  )
}

# Extract only tabular members from zip files into the Stage output audit
# directory. Source archives are never modified.
extract_tabular_from_zips <- function(folder, dataset_id) {
  if (!dir.exists(folder)) return(character())
  zips <- list.files(folder, pattern = "\\.zip$", recursive = TRUE, full.names = TRUE)
  if (!length(zips)) return(character())
  dest <- file.path(OUT_DIR, "00_INPUT_AUDIT", "ZIP_TABLE_EXTRACTS", dataset_id)
  dir.create(dest, recursive = TRUE, showWarnings = FALSE)
  extracted <- character()
  for (zp in zips) {
    members <- tryCatch(unzip(zp, list = TRUE)$Name, error = function(e) character())
    if (!length(members)) next
    keep <- members[
      grepl("\\.(csv|tsv|txt|tab|mztab|xlsx|xls|rds|rda|rdata)$",
            members, ignore.case = TRUE)
    ]
    if (!length(keep)) next
    # Avoid extracting very large tabular payloads indiscriminately.
    keep <- head(keep, 100L)
    try(unzip(zp, files = keep, exdir = dest, overwrite = FALSE), silent = TRUE)
  }
  extracted <- list.files(dest, recursive = TRUE, full.names = TRUE)
  extracted[is_tabular_path(extracted)]
}

# Read a file into one or more data.tables.
object_to_tables <- function(obj, prefix = "object", depth = 0L) {
  out <- list()
  if (depth > 4L) return(out)
  if (is.matrix(obj) || is.data.frame(obj) || data.table::is.data.table(obj)) {
    d <- as.data.frame(obj, check.names = FALSE)
    if (is.matrix(obj) && !is.null(rownames(obj))) {
      d <- data.frame(feature_id = rownames(obj), d, check.names = FALSE)
    }
    out[[prefix]] <- as.data.table(d)
    return(out)
  }
  if (is.list(obj)) {
    nms <- names(obj)
    if (is.null(nms)) nms <- paste0("item", seq_along(obj))
    for (i in seq_along(obj)) {
      child <- object_to_tables(obj[[i]], paste(prefix, nms[i], sep = "__"), depth + 1L)
      if (length(child)) out <- c(out, child)
    }
  }
  out
}

read_any_file <- function(path) {
  ext <- tolower(tools::file_ext(path))
  out <- list()
  if (!file.exists(path)) return(out)
  size_mb <- file.info(path)$size / 1024^2
  if (is.finite(size_mb) && size_mb > MAX_FILE_SIZE_MB_TO_IMPORT) {
    log_msg("Skipped large table (> ", MAX_FILE_SIZE_MB_TO_IMPORT,
            " MB): ", path)
    return(out)
  }

  if (ext %in% c("csv", "tsv", "txt", "tab", "mztab")) {
    d <- tryCatch(
      fread(path, data.table = TRUE, check.names = FALSE, fill = TRUE),
      error = function(e) NULL
    )
    if (!is.null(d) && ncol(d) > 0L) out[[basename(path)]] <- d
  } else if (ext %in% c("xlsx", "xls") && HAS_READXL) {
    sheets <- tryCatch(readxl::excel_sheets(path), error = function(e) character())
    for (sh in sheets) {
      d <- tryCatch(
        as.data.table(readxl::read_excel(path, sheet = sh, .name_repair = "minimal")),
        error = function(e) NULL
      )
      if (!is.null(d) && ncol(d) > 0L) out[[paste0(basename(path), "::", sh)]] <- d
    }
  } else if (ext == "rds") {
    obj <- tryCatch(readRDS(path), error = function(e) NULL)
    if (!is.null(obj)) out <- object_to_tables(obj, basename(path))
  } else if (ext %in% c("rda", "rdata")) {
    env <- new.env(parent = emptyenv())
    ok <- tryCatch({
      load(path, envir = env)
      TRUE
    }, error = function(e) FALSE)
    if (ok) {
      for (nm in ls(env, all.names = TRUE)) {
        out <- c(out, object_to_tables(
          get(nm, envir = env), paste0(basename(path), "::", nm)
        ))
      }
    }
  }
  out
}

all_table_candidates <- function(folder, dataset_id) {
  if (!dir.exists(folder)) return(list())
  files <- list.files(folder, recursive = TRUE, full.names = TRUE)
  files <- files[is_tabular_path(files)]
  zip_extracted <- extract_tabular_from_zips(folder, dataset_id)
  files <- unique(c(files, zip_extracted))
  if (length(files) > MAX_TABLE_FILES_PER_DATASET) {
    log_msg(dataset_id, ": limiting table import to first ",
            MAX_TABLE_FILES_PER_DATASET, " candidate files.")
    files <- files[seq_len(MAX_TABLE_FILES_PER_DATASET)]
  }
  tables <- list()
  for (f in files) {
    z <- read_any_file(f)
    if (length(z)) {
      for (nm in names(z)) {
        key <- paste(f, nm, sep = "|||")
        tables[[key]] <- z[[nm]]
      }
    }
  }
  tables
}

# ---------------------- 8. DATASET CONFIGURATION -------------------------------

CONFIG_FILE <- file.path(
  OUT_DIR, "00_INPUT_AUDIT", "DATASET_IMPORT_CONFIG_TEMPLATE.csv"
)
config_template <- data.table(
  dataset_id = c("MSV000087933", "MSV000097345"),
  matrix_file = c("", ""),
  metadata_file = c("", ""),
  feature_annotation_file = c("", ""),
  sample_id_column = c("", ""),
  feature_id_column = c("", ""),
  value_column = c("", ""),
  orientation = c("auto", "auto"),
  group_column = c("", ""),
  age_column = c("", ""),
  tissue_column = c("", ""),
  genotype_column = c("", ""),
  group1_pattern = c("aged|old|25", "TgF344|transgenic|AD"),
  group2_pattern = c("young|3", "wild.?type|\\bWT\\b|control"),
  notes = c(
    "Aged vs young; preserve tissue-specific comparisons where metadata permit.",
    "TgF344-AD vs WT; stratify by tissue and age where metadata permit."
  )
)
if (!file.exists(CONFIG_FILE)) write_dt(config_template, CONFIG_FILE)
config <- read_csv_safe(CONFIG_FILE)
if (is.null(config)) config <- copy(config_template)

get_config_value <- function(dataset_id, field, default = "") {
  if (is.null(config) || !all(c("dataset_id", field) %in% names(config))) {
    return(default)
  }
  z <- config[toupper(as.character(config$dataset_id)) == toupper(as.character(dataset_id))]
  if (!nrow(z)) return(default)
  val <- as.character(z[[field]][1L])
  if (is.na(val) || !nzchar(trimws(val))) default else val
}

resolve_config_path <- function(dataset_id, field, folder) {
  val <- get_config_value(dataset_id, field, "")
  if (!nzchar(val)) return(NA_character_)
  if (file.exists(val)) return(normalizePath(val, winslash = "/", mustWork = TRUE))
  p <- file.path(folder, val)
  if (file.exists(p)) return(normalizePath(p, winslash = "/", mustWork = TRUE))
  NA_character_
}

# ------------------------- 9. DATASET TABLE SCORING -----------------------------

sample_id_candidates <- c(
  "sample_id", "sample", "sample_name", "sample name", "sampleid",
  "subject_id", "subject", "specimen_id", "specimen", "filename",
  "file_name", "raw_file", "run", "accession", "sample_accession"
)
feature_id_candidates <- c(
  "feature_id", "feature", "metabolite_id", "compound_id", "peak_id",
  "molecule_id", "variable_id", "metabolite", "compound", "name"
)
value_candidates <- c(
  "intensity", "abundance", "area", "peak_area", "peak area",
  "height", "normalized_intensity", "normalized abundance",
  "relative_abundance", "concentration", "value", "signal"
)
metadata_terms <- c(
  "group", "condition", "diagnosis", "disease", "genotype", "age",
  "age_months", "age_group", "tissue", "region", "sex", "treatment",
  "phenotype", "status", "model"
)

score_metadata_table <- function(d) {
  nms <- tolower(names(d))
  sid <- find_col(d, sample_id_candidates)
  if (is.na(sid)) return(-Inf)
  score <- 2
  score <- score + sum(metadata_terms %in% nms)
  if (any(grepl("age|month", nms))) score <- score + 2
  if (any(grepl("group|condition|genotype|diagnos|disease", nms))) score <- score + 3
  if (any(grepl("tissue|region|brain", nms))) score <- score + 1
  score
}

numeric_fraction <- function(d, cols) {
  if (!length(cols)) return(0)
  vals <- unlist(lapply(d[, ..cols], function(x) {
    suppressWarnings(as.numeric(as.character(x)))
  }), use.names = FALSE)
  if (!length(vals)) return(0)
  mean(is.finite(vals) | is.na(vals))
}

score_matrix_table <- function(d) {
  if (is.null(d) || nrow(d) < 4L || ncol(d) < 5L) return(-Inf)
  nms <- names(d)
  sid <- find_col(d, sample_id_candidates)
  fid <- find_col(d, feature_id_candidates)
  val <- find_col(d, value_candidates)

  # Long format: sample x feature x abundance.
  if (!is.na(sid) && !is.na(fid) && !is.na(val)) {
    return(200 + min(nrow(d), 100000) / 100000)
  }

  # Sample rows x numeric feature columns.
  if (!is.na(sid)) {
    meta_cols <- unique(c(
      sid,
      find_col(d, c("age", "age_months", "age_month", "age_group")),
      find_col(d, c("sex", "gender")),
      find_col(d, c("group", "condition", "diagnosis", "disease", "genotype")),
      find_col(d, c("tissue", "region")),
      find_col(d, c("treatment", "batch", "plate", "run"))
    ))
    meta_cols <- meta_cols[!is.na(meta_cols)]
    num_cols <- setdiff(nms, meta_cols)
    num_cols <- num_cols[vapply(d[, ..num_cols], function(x) {
      mean(!is.na(suppressWarnings(as.numeric(as.character(x))))) > 0.5
    }, logical(1))]
    if (length(num_cols) >= 4L) return(100 + min(length(num_cols), 1000) / 10)
  }

  # Feature rows x sample columns; first nonnumeric column is feature ID.
  nonnum <- nms[!vapply(d, function(x) {
    mean(!is.na(suppressWarnings(as.numeric(as.character(x))))) > 0.8
  }, logical(1))]
  num_cols <- setdiff(nms, nonnum)
  if (length(num_cols) >= 4L && length(nonnum) >= 1L) {
    return(100 + min(length(num_cols), 1000) / 10)
  }
  -Inf
}

# ------------------------- 10. MATRIX STANDARDIZATION --------------------------

make_numeric_matrix <- function(
    d, meta = NULL, dataset_id = "",
    orientation = "auto",
    sample_id_override = "",
    feature_id_override = "",
    value_override = ""
) {
  d <- as.data.table(copy(d))
  sid_col <- if (nzchar(sample_id_override) &&
                 sample_id_override %in% names(d)) {
    sample_id_override
  } else {
    find_col(d, sample_id_candidates)
  }
  fid_col <- if (nzchar(feature_id_override) &&
                 feature_id_override %in% names(d)) {
    feature_id_override
  } else {
    find_col(d, feature_id_candidates)
  }
  value_col <- if (nzchar(value_override) && value_override %in% names(d)) {
    value_override
  } else {
    find_col(d, value_candidates)
  }

  meta_ids <- character()
  if (!is.null(meta) && "sample_id_internal" %in% names(meta)) {
    meta_ids <- unique(as.character(meta$sample_id_internal))
  }

  # A matrix stored as an RDS object may be converted to a data.frame with
  # row names in a column named feature_id. Determine orientation by actual
  # sample-ID overlap before interpreting the first column as feature IDs.
  first_col <- names(d)[1L]
  first_values <- as.character(d[[first_col]])
  row_overlap <- if (length(meta_ids)) {
    sum(first_values %in% meta_ids, na.rm = TRUE)
  } else {
    0L
  }
  column_overlap <- if (length(meta_ids)) {
    sum(names(d) %in% meta_ids)
  } else {
    0L
  }

  if (orientation %in% c("auto", "sample_by_feature") &&
      row_overlap >= MIN_GROUP_N * 2L &&
      row_overlap >= column_overlap) {
    feature_cols <- setdiff(names(d), first_col)
    feature_cols <- feature_cols[vapply(d[, ..feature_cols], function(x) {
      mean(!is.na(suppressWarnings(as.numeric(as.character(x))))) > 0.5
    }, logical(1))]
    if (length(feature_cols) >= 4L) {
      mat <- as.matrix(as.data.frame(
        lapply(d[, ..feature_cols], safe_num), check.names = FALSE
      ))
      rownames(mat) <- first_values
      storage.mode(mat) <- "numeric"
      return(list(X = mat, orientation = "sample_by_feature_from_row_names"))
    }
  }

  # Long-format sample x feature x value data.
  if (orientation %in% c("auto", "long") &&
      !is.na(sid_col) && !is.na(fid_col) && !is.na(value_col)) {
    long <- d[, .(
      sample_id = as.character(get(sid_col)),
      feature_id = as.character(get(fid_col)),
      value = safe_num(get(value_col))
    )]
    long <- long[!is.na(sample_id) & nzchar(sample_id) &
                   !is.na(feature_id) & nzchar(feature_id)]
    if (nrow(long)) {
      wide <- dcast(
        long, sample_id ~ feature_id, value.var = "value",
        fun.aggregate = function(x) {
          if (all(is.na(x))) NA_real_ else mean(x, na.rm = TRUE)
        }
      )
      rn <- wide$sample_id
      wide[, sample_id := NULL]
      mat <- as.matrix(wide)
      storage.mode(mat) <- "numeric"
      rownames(mat) <- rn
      return(list(X = mat, orientation = "long_to_sample_by_feature"))
    }
  }

  # Explicit or automatic sample rows x feature columns.
  if (orientation %in% c("auto", "sample_by_feature") && !is.na(sid_col)) {
    sid <- as.character(d[[sid_col]])
    meta_like <- unique(c(
      sid_col,
      find_col(d, c("age", "age_months", "age_month", "age_group")),
      find_col(d, c("sex", "gender")),
      find_col(d, c("group", "condition", "diagnosis", "disease", "genotype")),
      find_col(d, c("tissue", "region")),
      find_col(d, c("treatment", "batch", "plate", "run")),
      find_col(d, c("sample_type", "sampletype", "qc", "is_qc"))
    ))
    meta_like <- meta_like[!is.na(meta_like)]
    feature_cols <- setdiff(names(d), meta_like)
    feature_cols <- feature_cols[vapply(d[, ..feature_cols], function(x) {
      mean(!is.na(suppressWarnings(as.numeric(as.character(x))))) > 0.5
    }, logical(1))]
    if (length(feature_cols) >= 4L && length(unique(sid)) == length(sid)) {
      mat <- as.matrix(as.data.frame(
        lapply(d[, ..feature_cols], safe_num), check.names = FALSE
      ))
      rownames(mat) <- sid
      storage.mode(mat) <- "numeric"
      return(list(X = mat, orientation = "sample_by_feature"))
    }
  }

  # Feature rows x sample columns; explicit orientation or automatic
  # recognition from sample IDs present in the metadata.
  id_col <- if (!is.na(fid_col)) fid_col else first_col
  sample_cols <- setdiff(names(d), id_col)
  sample_cols <- sample_cols[vapply(d[, ..sample_cols], function(x) {
    mean(!is.na(suppressWarnings(as.numeric(as.character(x))))) > 0.5
  }, logical(1))]
  if (orientation %in% c("auto", "feature_by_sample") &&
      length(sample_cols) >= 4L) {
    if (length(meta_ids)) {
      overlap <- sum(sample_cols %in% meta_ids)
      if (orientation == "auto" && overlap < MIN_GROUP_N * 2L) {
        return(NULL)
      }
    }
    fid <- as.character(d[[id_col]])
    mat0 <- as.matrix(as.data.frame(
      lapply(d[, ..sample_cols], safe_num), check.names = FALSE
    ))
    rownames(mat0) <- fid
    storage.mode(mat0) <- "numeric"
    mat <- t(mat0)
    return(list(X = mat, orientation = "feature_by_sample_transposed"))
  }

  NULL
}

# ----------------------- 11. METABOLITE NAME MATCHING --------------------------

expand_synonyms <- function(ref) {
  out <- list()
  for (i in seq_len(nrow(ref))) {
    terms <- unique(c(ref$compound[i], unlist(strsplit(
      as.character(ref$synonyms[i]), ";", fixed = TRUE
    ))))
    terms <- trimws(terms)
    terms <- terms[nzchar(terms)]
    out[[i]] <- data.table(
      compound = ref$compound[i],
      pathway_primary = ref$pathway_primary[i],
      pathway_role = ref$pathway_role[i],
      evidence_class = ref$evidence_class[i],
      include_in_core_NAD_network = ref$include_in_core_NAD_network[i],
      synonym = terms,
      synonym_norm = norm_key(terms)
    )
  }
  rbindlist(out, fill = TRUE)
}
synonym_ref <- expand_synonyms(nad_ref)

match_name_to_nad <- function(feature_id, identity) {
  txt <- ifelse(
    is.na(identity) | !nzchar(trimws(as.character(identity))),
    as.character(feature_id), as.character(identity)
  )
  txt <- as.character(txt)
  nk <- norm_key(txt)
  hits <- synonym_ref[synonym_norm == nk]

  if (!nrow(hits) && nzchar(nk)) {
    # Long chemical names may occur inside a longer table label.
    long_syn <- synonym_ref[nchar(synonym_norm) >= 6L]
    long_hit <- long_syn[vapply(
      synonym_norm, function(s) grepl(s, nk, fixed = TRUE), logical(1)
    )]

    # Short abbreviations are matched as complete alphanumeric tokens.
    # Thus NAD+ becomes token NAD, while NADH remains token NADH.
    tokens <- unlist(regmatches(
      txt,
      gregexpr("[A-Za-z0-9]+", txt, perl = TRUE)
    ), use.names = FALSE)
    token_norm <- unique(norm_key(tokens))
    if (length(tokens) >= 2L) {
      adjacent_tokens <- paste0(tokens[-length(tokens)], tokens[-1L])
      token_norm <- unique(c(token_norm, norm_key(adjacent_tokens)))
    }
    # NA, NR and QA are excluded from text-token matching because they are
    # common abbreviations for missing/not-reported/quality-assurance fields.
    # They can still match as exact standalone feature annotations above.
    short_syn <- synonym_ref[
      nchar(synonym_norm) <= 4L &
        !synonym_norm %in% c("na", "nr", "qa")
    ]
    short_hit <- short_syn[synonym_norm %in% token_norm]
    hits <- rbindlist(list(long_hit, short_hit), fill = TRUE)
  }

  if (!nrow(hits)) return(data.table())
  unique(hits[, .(
    compound, pathway_primary, pathway_role, evidence_class,
    include_in_core_NAD_network, matched_synonym = synonym
  )])
}

# ---------------------- 12. SUPPLEMENTARY TABLE EXTRACTION ---------------------

read_supplement_folder <- function(folder, dataset_id) {
  if (!dir.exists(folder)) return(list())
  all_table_candidates(folder, dataset_id)
}

extract_supplement_hits <- function(tables, dataset_id) {
  hits <- list()
  if (!length(tables)) return(data.table())
  idx <- 0L
  for (nm in names(tables)) {
    d <- as.data.table(tables[[nm]])
    if (!nrow(d) || !ncol(d)) next

    # First scan row contents (metabolite names commonly occupy the first column).
    for (i in seq_len(nrow(d))) {
      vals <- as.character(unlist(d[i], use.names = FALSE))
      vals <- vals[!is.na(vals) & nzchar(trimws(vals))]
      row_text <- paste(vals, collapse = " | ")
      if (!nzchar(row_text)) next
      mt <- match_name_to_nad(paste0(dataset_id, "_row_", i), row_text)
      if (nrow(mt)) {
        idx <- idx + 1L
        mt[, `:=`(
          dataset_id = dataset_id,
          source_table = nm,
          source_row = i,
          source_column = NA_character_,
          raw_row_text = row_text
        )]
        hits[[idx]] <- mt
      }
    }

    # Also scan column headers (some supplementary tables store each metabolite
    # as a separate column and only sample values in the rows).
    for (cc in names(d)) {
      mt <- match_name_to_nad(paste0(dataset_id, "_column_", cc), cc)
      if (nrow(mt)) {
        idx <- idx + 1L
        preview <- paste(
          head(as.character(d[[cc]]), 8L), collapse = " | "
        )
        mt[, `:=`(
          dataset_id = dataset_id,
          source_table = nm,
          source_row = 0L,
          source_column = cc,
          raw_row_text = preview
        )]
        hits[[idx]] <- mt
      }
    }
  }
  if (!length(hits)) return(data.table())
  rbindlist(hits, fill = TRUE)
}

# -------------------------- 13. DATASET ANALYSIS -------------------------------

choose_best_table <- function(tables, score_fun) {
  if (!length(tables)) return(NULL)
  scores <- vapply(tables, score_fun, numeric(1))
  if (!any(is.finite(scores))) return(NULL)
  best <- which.max(scores)
  list(name = names(tables)[best], data = tables[[best]], score = scores[best])
}

detect_age_group <- function(meta, age_col = NA_character_, group_col = NA_character_) {
  n <- nrow(meta)
  out <- rep(NA_character_, n)
  if (!is.na(group_col) && group_col %in% names(meta)) {
    g <- tolower(trimws(as.character(meta[[group_col]])))
    out[grepl("aged|old|25\\s*(m|month)|24\\s*(m|month)", g)] <- "Aged"
    out[grepl("young|3\\s*(m|month)|4\\s*(m|month)", g)] <- "Young"
  }
  if (!is.na(age_col) && age_col %in% names(meta)) {
    age_raw <- as.character(meta[[age_col]])
    age_num <- safe_num(gsub("[^0-9.]", "", age_raw))
    out[is.na(out) & is.finite(age_num) & age_num >= 20] <- "Aged"
    out[is.na(out) & is.finite(age_num) & age_num <= 6] <- "Young"
  }
  out
}

apply_group_patterns <- function(meta, source_cols, pattern1, pattern2,
                                 label1, label2) {
  out <- rep(NA_character_, nrow(meta))
  source_cols <- source_cols[!is.na(source_cols) & source_cols %in% names(meta)]
  if (!length(source_cols)) return(out)
  p1 <- if (nzchar(pattern1)) pattern1 else NA_character_
  p2 <- if (nzchar(pattern2)) pattern2 else NA_character_
  for (cc in source_cols) {
    raw <- tolower(trimws(as.character(meta[[cc]])))
    if (!is.na(p1)) {
      hit1 <- grepl(p1, raw, perl = TRUE)
      out[is.na(out) & hit1] <- label1
    }
    if (!is.na(p2)) {
      hit2 <- grepl(p2, raw, perl = TRUE)
      out[is.na(out) & hit2] <- label2
    }
  }
  out
}

detect_ad_model_group <- function(meta, genotype_col = NA_character_,
                                  group_col = NA_character_) {
  n <- nrow(meta)
  out <- rep(NA_character_, n)
  cols <- unique(c(genotype_col, group_col))
  cols <- cols[!is.na(cols) & cols %in% names(meta)]
  for (cc in cols) {
    g <- tolower(trimws(as.character(meta[[cc]])))
    is_ad <- grepl("tgf344|transgenic|\\bad\\b|transgene", g, perl = TRUE)
    is_wt <- grepl("wild.?type|\\bwt\\b|non.?transgenic|control", g, perl = TRUE)
    out[is.na(out) & is_ad] <- "TgF344_AD"
    out[is.na(out) & is_wt] <- "WT"
  }
  out
}

run_targeted_wilcox <- function(X, meta, feature_map, group_col,
                                group1, group2, stratify_cols = character(),
                                dataset_id = "") {
  if (is.null(X) || is.null(meta) || is.null(feature_map) ||
      !nrow(feature_map) || is.na(group_col) || !group_col %in% names(meta)) {
    return(data.table())
  }
  if (!all(rownames(X) %in% as.character(meta$sample_id_internal))) {
    return(data.table())
  }
  meta <- meta[match(rownames(X), sample_id_internal)]
  if (!identical(meta$sample_id_internal, rownames(X))) return(data.table())

  strata <- rep("Overall", nrow(meta))
  valid_strata <- stratify_cols[stratify_cols %in% names(meta)]
  if (length(valid_strata)) {
    strata <- do.call(
      paste,
      c(lapply(valid_strata, function(cc) {
        z <- as.character(meta[[cc]])
        z[is.na(z) | !nzchar(z)] <- "Unspecified"
        z
      }), sep = " | ")
    )
  }
  meta[, .stratum_internal := strata]
  meta[, .group_internal := as.character(get(group_col))]

  out <- list()
  k <- 0L
  for (st in unique(meta$.stratum_internal)) {
    ms <- meta[.stratum_internal == st]
    m1 <- ms[.group_internal == group1, sample_id_internal]
    m2 <- ms[.group_internal == group2, sample_id_internal]
    if (length(m1) < MIN_GROUP_N || length(m2) < MIN_GROUP_N) next

    for (fid in unique(feature_map$feature_id)) {
      if (!fid %in% colnames(X)) next
      a <- safe_num(X[m1, fid])
      b <- safe_num(X[m2, fid])
      a <- a[is.finite(a)]
      b <- b[is.finite(b)]
      if (length(a) < MIN_GROUP_N || length(b) < MIN_GROUP_N) next
      p <- tryCatch(
        suppressWarnings(wilcox.test(a, b, exact = FALSE)$p.value),
        error = function(e) NA_real_
      )
      med1 <- median(a)
      med2 <- median(b)
      log2fc <- if (all(c(a, b) > 0) && med1 > 0 && med2 > 0) {
        log2(med1 / med2)
      } else {
        NA_real_
      }
      fm <- feature_map[feature_id == fid]
      k <- k + 1L
      out[[k]] <- data.table(
        dataset_id = dataset_id,
        stratum = st,
        feature_id = fid,
        compound = paste(sort(unique(fm$compound)), collapse = "; "),
        pathway_primary = paste(sort(unique(fm$pathway_primary)), collapse = "; "),
        evidence_class = paste(sort(unique(fm$evidence_class)), collapse = "; "),
        group1 = group1,
        group2 = group2,
        n_group1 = length(a),
        n_group2 = length(b),
        median_group1 = med1,
        median_group2 = med2,
        median_difference_group1_minus_group2 = med1 - med2,
        log2_median_ratio_group1_vs_group2 = log2fc,
        wilcoxon_P = p,
        test_scope = "Targeted NAD-pathway features only; unadjusted exploratory comparison"
      )
    }
  }
  if (!length(out)) return(data.table())
  ans <- rbindlist(out, fill = TRUE)
  ans[, FDR_BH_within_dataset_stratum := p.adjust(wilcoxon_P, method = "BH"),
      by = .(dataset_id, stratum)]
  ans[, FDR_BH_all_targeted_tests := p.adjust(wilcoxon_P, method = "BH")]
  ans[]
}

process_msv_dataset <- function(dataset_id, folder, dataset_type) {
  log_msg("Starting external dataset audit: ", dataset_id)
  inventory <- file_inventory_one(dataset_id, folder)
  write_dt(
    inventory,
    file.path(
      OUT_DIR, "00_INPUT_AUDIT",
      paste0(dataset_id, "_FILE_INVENTORY.csv")
    )
  )

  if (!dir.exists(folder)) {
    return(list(
      status = "directory_missing",
      candidates = data.table(),
      differential = data.table(),
      file_inventory = inventory
    ))
  }

  tables <- all_table_candidates(folder, dataset_id)
  if (!length(tables)) {
    return(list(
      status = "no_importable_tabular_files",
      candidates = data.table(),
      differential = data.table(),
      file_inventory = inventory
    ))
  }

  # Allow explicit paths in the config template.
  matrix_path <- resolve_config_path(dataset_id, "matrix_file", folder)
  metadata_path <- resolve_config_path(dataset_id, "metadata_file", folder)
  annotation_path <- resolve_config_path(dataset_id, "feature_annotation_file", folder)

  matrix_obj <- NULL
  metadata_obj <- NULL
  annotation_obj <- NULL

  if (!is.na(matrix_path)) {
    matrix_tabs <- read_any_file(matrix_path)
    matrix_obj <- choose_best_table(matrix_tabs, score_matrix_table)
  } else {
    matrix_obj <- choose_best_table(tables, score_matrix_table)
  }

  if (!is.na(metadata_path)) {
    metadata_tabs <- read_any_file(metadata_path)
    metadata_obj <- choose_best_table(metadata_tabs, score_metadata_table)
  } else {
    metadata_obj <- choose_best_table(tables, score_metadata_table)
  }

  if (!is.na(annotation_path)) {
    annotation_tabs <- read_any_file(annotation_path)
    annotation_obj <- choose_best_table(annotation_tabs, function(d) {
      nms <- tolower(names(d))
      score <- 0
      if (any(grepl("feature|metabolite|compound|peak", nms))) score <- score + 3
      if (any(grepl("name|annotation|formula|mz|mass|hmdb|kegg", nms))) score <- score + 3
      score + min(nrow(d), 10000) / 10000
    })
  } else {
    annotation_obj <- choose_best_table(tables, function(d) {
      nms <- tolower(names(d))
      score <- 0
      if (any(grepl("feature|metabolite|compound|peak", nms))) score <- score + 3
      if (any(grepl("name|annotation|formula|mz|mass|hmdb|kegg", nms))) score <- score + 3
      score + min(nrow(d), 10000) / 10000
    })
  }

  audit <- data.table(
    dataset_id = dataset_id,
    n_tabular_objects = length(tables),
    selected_matrix_table = if (is.null(matrix_obj)) NA_character_ else matrix_obj$name,
    selected_matrix_score = if (is.null(matrix_obj)) NA_real_ else matrix_obj$score,
    selected_metadata_table = if (is.null(metadata_obj)) NA_character_ else metadata_obj$name,
    selected_metadata_score = if (is.null(metadata_obj)) NA_real_ else metadata_obj$score,
    selected_annotation_table = if (is.null(annotation_obj)) NA_character_ else annotation_obj$name,
    readxl_available = HAS_READXL
  )
  write_dt(
    audit,
    file.path(OUT_DIR, "00_INPUT_AUDIT",
              paste0(dataset_id, "_AUTOMATIC_TABLE_SELECTION_AUDIT.csv"))
  )

  if (is.null(matrix_obj) || is.null(metadata_obj)) {
    return(list(
      status = "matrix_or_metadata_not_unambiguously_detected",
      candidates = data.table(),
      differential = data.table(),
      file_inventory = inventory
    ))
  }

  meta <- copy(as.data.table(metadata_obj$data))
  sid_col <- get_config_value(dataset_id, "sample_id_column", "")
  if (!nzchar(sid_col) || !sid_col %in% names(meta)) {
    sid_col <- find_col(meta, sample_id_candidates)
  }
  if (is.na(sid_col) || !sid_col %in% names(meta)) {
    return(list(
      status = "sample_id_column_not_identified",
      candidates = data.table(),
      differential = data.table(),
      file_inventory = inventory
    ))
  }
  meta[, sample_id_internal := as.character(get(sid_col))]
  if (anyDuplicated(meta$sample_id_internal)) {
    return(list(
      status = "duplicate_sample_ids_in_metadata",
      candidates = data.table(),
      differential = data.table(),
      file_inventory = inventory
    ))
  }

  orientation_cfg <- get_config_value(dataset_id, "orientation", "auto")
  if (!orientation_cfg %in% c("auto", "sample_by_feature", "feature_by_sample", "long")) {
    orientation_cfg <- "auto"
  }
  mx <- make_numeric_matrix(
    matrix_obj$data, meta, dataset_id,
    orientation = orientation_cfg,
    sample_id_override = get_config_value(dataset_id, "sample_id_column", ""),
    feature_id_override = get_config_value(dataset_id, "feature_id_column", ""),
    value_override = get_config_value(dataset_id, "value_column", "")
  )
  if (is.null(mx)) {
    return(list(
      status = "quantitative_matrix_orientation_not_identified",
      candidates = data.table(),
      differential = data.table(),
      file_inventory = inventory
    ))
  }
  X <- mx$X
  storage.mode(X) <- "numeric"

  if (!setequal(rownames(X), meta$sample_id_internal)) {
    # Some sample rows may be excluded from the quantitative matrix, but
    # silent positional alignment is never permitted.
    common <- intersect(rownames(X), meta$sample_id_internal)
    if (length(common) < 2L * MIN_GROUP_N) {
      return(list(
        status = "matrix_metadata_sample_ids_do_not_align",
        candidates = data.table(),
        differential = data.table(),
        file_inventory = inventory
      ))
    }
    X <- X[common, , drop = FALSE]
    meta <- meta[match(common, sample_id_internal)]
  } else {
    meta <- meta[match(rownames(X), sample_id_internal)]
  }
  if (!identical(rownames(X), meta$sample_id_internal)) {
    return(list(
      status = "sample_alignment_failed",
      candidates = data.table(),
      differential = data.table(),
      file_inventory = inventory
    ))
  }

  # Extract feature annotations, if available.
  ann <- if (!is.null(annotation_obj)) copy(as.data.table(annotation_obj$data)) else data.table()
  fid_col <- get_config_value(dataset_id, "feature_id_column", "")
  if (!nzchar(fid_col) || !fid_col %in% names(ann)) {
    fid_col <- find_col(ann, feature_id_candidates)
  }
  identity_col <- find_col(
    ann, c(
      "metabolite_name", "compound_name", "refmet_name",
      "chemical_name", "annotation", "identified_name",
      "metabolite", "compound", "name"
    )
  )
  mz_col <- find_col(ann, c(
    "observed_mz", "mz", "m_z", "m/z", "mzmed", "mz_mean",
    "precursor_mz", "mass_to_charge"
  ))
  rt_col <- find_col(ann, c("retention_time", "rt", "rt_min", "retention_time_min"))

  fids <- colnames(X)
  feature_anno <- data.table(feature_id = fids, identity = fids)
  if (nrow(ann) && !is.na(fid_col) && fid_col %in% names(ann)) {
    add <- data.table(
      feature_id = as.character(ann[[fid_col]]),
      identity = if (!is.na(identity_col)) as.character(ann[[identity_col]]) else NA_character_,
      observed_mz = if (!is.na(mz_col)) safe_num(ann[[mz_col]]) else NA_real_,
      rt_min = if (!is.na(rt_col)) safe_num(ann[[rt_col]]) else NA_real_
    )
    feature_anno <- merge(feature_anno, add, by = "feature_id",
                          all.x = TRUE, sort = FALSE)
    feature_anno[, identity := fifelse(
      !is.na(identity) & nzchar(identity), identity, feature_id
    )]
  } else {
    feature_anno[, `:=`(observed_mz = NA_real_, rt_min = NA_real_)]
  }

  # Direct name matching against the curated NAD-pathway dictionary.
  name_matches <- list()
  kk <- 0L
  for (i in seq_len(nrow(feature_anno))) {
    mt <- match_name_to_nad(feature_anno$feature_id[i], feature_anno$identity[i])
    if (nrow(mt)) {
      kk <- kk + 1L
      mt[, feature_id := feature_anno$feature_id[i]]
      mt[, identity_source := "source metabolite annotation/name"]
      name_matches[[kk]] <- mt
    }
  }
  name_hits <- if (length(name_matches)) rbindlist(name_matches, fill = TRUE) else data.table()

  # Exact-mass screen only when an observed m/z field is actually present.
  mass_hits <- data.table()
  if ("observed_mz" %in% names(feature_anno) &&
      any(is.finite(feature_anno$observed_mz))) {
    mass_hits <- screen_mass_candidates(
      feature_anno[is.finite(observed_mz), .(feature_id, observed_mz)]
    )
    if (nrow(mass_hits)) {
      mass_hits[, identity_source := "mass/adduct compatibility; provisional mode"]
    }
  }

  candidate_map <- rbindlist(list(name_hits, mass_hits), fill = TRUE)
  if (nrow(candidate_map)) {
    candidate_map <- unique(candidate_map, by = c(
      "feature_id", "compound", "pathway_primary", "evidence_class",
      "identity_source"
    ))
  }

  # Determine comparison groups from explicitly named metadata fields.
  group_col_cfg <- get_config_value(dataset_id, "group_column", "")
  age_col_cfg <- get_config_value(dataset_id, "age_column", "")
  tissue_col_cfg <- get_config_value(dataset_id, "tissue_column", "")
  genotype_col_cfg <- get_config_value(dataset_id, "genotype_column", "")

  if (dataset_type == "aging") {
    group_col <- if (nzchar(group_col_cfg) && group_col_cfg %in% names(meta)) {
      group_col_cfg
    } else {
      find_col(meta, c("age_group", "group", "condition", "age_category", "cohort"))
    }
    age_col <- if (nzchar(age_col_cfg) && age_col_cfg %in% names(meta)) {
      age_col_cfg
    } else {
      find_col(meta, c("age_months", "age_month", "age", "age"))
    }
    meta$analysis_group <- detect_age_group(meta, age_col, group_col)
    p1 <- get_config_value(dataset_id, "group1_pattern", "aged|old|25")
    p2 <- get_config_value(dataset_id, "group2_pattern", "young|3")
    pattern_group <- apply_group_patterns(
      meta, c(group_col, age_col), p1, p2, "Aged", "Young"
    )
    meta[is.na(analysis_group), analysis_group := pattern_group[is.na(analysis_group)]]
    group1 <- "Aged"
    group2 <- "Young"
    stratify <- if (!is.na(tissue_col_cfg) && tissue_col_cfg %in% names(meta)) {
      tissue_col_cfg
    } else {
      z <- find_col(meta, c("tissue", "organ", "region", "tissue_type"))
      if (is.na(z)) character() else z
    }
  } else {
    genotype_col <- if (nzchar(genotype_col_cfg) && genotype_col_cfg %in% names(meta)) {
      genotype_col_cfg
    } else {
      find_col(meta, c("genotype", "group", "condition", "model", "disease", "phenotype"))
    }
    group_col <- if (nzchar(group_col_cfg) && group_col_cfg %in% names(meta)) {
      group_col_cfg
    } else {
      find_col(meta, c("group", "condition", "diagnosis", "disease", "genotype", "model"))
    }
    meta$analysis_group <- detect_ad_model_group(meta, genotype_col, group_col)
    p1 <- get_config_value(dataset_id, "group1_pattern", "TgF344|transgenic|AD")
    p2 <- get_config_value(dataset_id, "group2_pattern", "wild.?type|\\bWT\\b|control")
    pattern_group <- apply_group_patterns(
      meta, c(genotype_col, group_col), p1, p2, "TgF344_AD", "WT"
    )
    meta[is.na(analysis_group), analysis_group := pattern_group[is.na(analysis_group)]]
    group1 <- "TgF344_AD"
    group2 <- "WT"
    stratify <- character()
    tissue_col <- if (nzchar(tissue_col_cfg) && tissue_col_cfg %in% names(meta)) {
      tissue_col_cfg
    } else {
      find_col(meta, c("tissue", "brain_region", "region", "sample_type", "organ"))
    }
    age_col <- if (nzchar(age_col_cfg) && age_col_cfg %in% names(meta)) {
      age_col_cfg
    } else {
      find_col(meta, c("age_months", "age_month", "age", "timepoint", "time_point"))
    }
    if (!is.na(tissue_col)) stratify <- c(stratify, tissue_col)
    if (!is.na(age_col) && !identical(age_col, tissue_col)) stratify <- c(stratify, age_col)
  }

  group_counts <- meta[
    , .N, by = analysis_group
  ][order(analysis_group)]
  write_dt(
    group_counts,
    file.path(OUT_DIR, "00_INPUT_AUDIT",
              paste0(dataset_id, "_ANALYSIS_GROUP_COUNTS.csv"))
  )

  # Export complete feature matching table even if no test is possible.
  if (nrow(candidate_map)) {
    write_dt(
      candidate_map,
      file.path(
        OUT_DIR,
        if (dataset_type == "aging") "03_MSV000087933_AGING" else "04_MSV000097345_AD_MODEL",
        paste0(dataset_id, "_NAD_PATHWAY_FEATURE_CANDIDATES.csv")
      )
    )
  } else {
    write_empty(
      file.path(
        OUT_DIR,
        if (dataset_type == "aging") "03_MSV000087933_AGING" else "04_MSV000097345_AD_MODEL",
        paste0(dataset_id, "_NAD_PATHWAY_FEATURE_CANDIDATES.csv")
      ),
      c("feature_id", "compound", "pathway_primary", "evidence_class", "identity_source")
    )
  }

  # Targeted comparisons are only run when both comparison groups are
  # unambiguously assigned and the feature map contains candidate metabolites.
  differential <- data.table()
  if (nrow(candidate_map) && sum(meta$analysis_group == group1, na.rm = TRUE) >= MIN_GROUP_N &&
      sum(meta$analysis_group == group2, na.rm = TRUE) >= MIN_GROUP_N) {
    # Reduce multiple chemical hypotheses per feature for the targeted test;
    # retain all chemical hypotheses in the candidate table.
    test_map <- unique(candidate_map[, .(
      feature_id, compound, pathway_primary, evidence_class
    )], by = c("feature_id", "compound", "pathway_primary", "evidence_class"))
    meta[, analysis_group_internal := analysis_group]
    differential <- run_targeted_wilcox(
      X = X,
      meta = meta,
      feature_map = test_map,
      group_col = "analysis_group_internal",
      group1 = group1,
      group2 = group2,
      stratify_cols = stratify,
      dataset_id = dataset_id
    )
  }

  out_subdir <- if (dataset_type == "aging") {
    "03_MSV000087933_AGING"
  } else {
    "04_MSV000097345_AD_MODEL"
  }
  if (nrow(differential)) {
    write_dt(
      differential,
      file.path(OUT_DIR, out_subdir,
                paste0(dataset_id, "_NAD_TARGETED_GROUP_ASSOCIATIONS.csv"))
    )
  } else {
    write_empty(
      file.path(OUT_DIR, out_subdir,
                paste0(dataset_id, "_NAD_TARGETED_GROUP_ASSOCIATIONS.csv")),
      c(
        "dataset_id", "stratum", "feature_id", "compound", "pathway_primary",
        "evidence_class", "group1", "group2", "n_group1", "n_group2",
        "median_group1", "median_group2", "wilcoxon_P",
        "FDR_BH_within_dataset_stratum"
      )
    )
  }

  saveRDS(
    list(
      dataset_id = dataset_id,
      matrix = X,
      metadata = meta,
      feature_annotation = feature_anno,
      candidate_map = candidate_map,
      differential = differential,
      matrix_orientation = mx$orientation
    ),
    file.path(OUT_DIR, "09_OBJECTS", paste0(dataset_id, "_NAD_RECOVERY_OBJECT.rds"))
  )

  status <- if (nrow(candidate_map) && nrow(differential)) {
    "matrix and metadata mapped; targeted NAD pathway analysis completed"
  } else if (nrow(candidate_map)) {
    "NAD pathway candidates found; group comparison not completed or underpowered"
  } else {
    "matrix imported; no NAD pathway name/mass candidate recovered"
  }

  log_msg(
    dataset_id, ": ", status,
    "; samples=", nrow(X), "; features=", ncol(X),
    "; NAD candidate records=", nrow(candidate_map),
    "; targeted tests=", nrow(differential), "."
  )

  list(
    status = status,
    candidates = candidate_map,
    differential = differential,
    file_inventory = inventory
  )
}

# --------------------------- 14. RUN EXTERNAL DATASETS --------------------------

aging_result <- process_msv_dataset(
  "MSV000087933", MSV_AGING_DIR, "aging"
)
admodel_result <- process_msv_dataset(
  "MSV000097345", MSV_AD_DIR, "ad_model"
)

# -------------------------- 15. HUMAN SUPPLEMENTARY DATA ------------------------

# Optional supplementary files can be supplied by environment variables.
PLOS_FILE_ENV <- Sys.getenv("PLOS_AD_NAD_SUPPLEMENT_FILE", unset = "")
KYN_FILE_ENV <- Sys.getenv("AD_KYNURENINE_SUPPLEMENT_FILE", unset = "")

plos_tables <- if (nzchar(PLOS_FILE_ENV) && file.exists(PLOS_FILE_ENV)) {
  read_any_file(PLOS_FILE_ENV)
} else {
  read_supplement_folder(PLOS_DIR, "PLOS_Biology_2024")
}
kyn_tables <- if (nzchar(KYN_FILE_ENV) && file.exists(KYN_FILE_ENV)) {
  read_any_file(KYN_FILE_ENV)
} else {
  read_supplement_folder(KYN_DIR, "AD_2019_Plasma_CSF_Kynurenine")
}

plos_hits <- extract_supplement_hits(plos_tables, "PLOS_Biology_2024")
kyn_hits <- extract_supplement_hits(kyn_tables, "AD_2019_Plasma_CSF_Kynurenine")

if (nrow(plos_hits)) {
  write_dt(
    plos_hits,
    file.path(
      OUT_DIR, "05_HUMAN_AD_SUPPLEMENTARY_EVIDENCE",
      "PLOS_BIOLOGY_2024_NAD_RELATED_SUPPLEMENTARY_ROWS.csv"
    )
  )
} else {
  write_empty(
    file.path(
      OUT_DIR, "05_HUMAN_AD_SUPPLEMENTARY_EVIDENCE",
      "PLOS_BIOLOGY_2024_NAD_RELATED_SUPPLEMENTARY_ROWS.csv"
    ),
    c("dataset_id", "source_table", "source_row", "compound", "pathway_primary", "evidence_class")
  )
}
if (nrow(kyn_hits)) {
  write_dt(
    kyn_hits,
    file.path(
      OUT_DIR, "05_HUMAN_AD_SUPPLEMENTARY_EVIDENCE",
      "AD_2019_KYNURENINE_NAD_PATHWAY_SUPPLEMENTARY_ROWS.csv"
    )
  )
} else {
  write_empty(
    file.path(
      OUT_DIR, "05_HUMAN_AD_SUPPLEMENTARY_EVIDENCE",
      "AD_2019_KYNURENINE_NAD_PATHWAY_SUPPLEMENTARY_ROWS.csv"
    ),
    c("dataset_id", "source_table", "source_row", "compound", "pathway_primary", "evidence_class")
  )
}

# ------------------------- 16. EVIDENCE INTEGRATION -----------------------------

candidate_records <- list()

if (nrow(data614_candidates)) {
  z <- copy(data614_candidates)
  z[, dataset_id := "DATA614"]
  z[, evidence_source_type := "DATA614 exact-mass/adduct compatibility"]
  z[, evidence_strength := "Level 4 mass-compatibility hypothesis"]
  candidate_records[[length(candidate_records) + 1L]] <- z
}
if (nrow(aging_result$candidates)) {
  z <- copy(aging_result$candidates)
  z[, dataset_id := "MSV000087933"]
  z[, evidence_source_type := ifelse(
    identity_source == "source metabolite annotation/name",
    "source metabolite annotation", "exact-mass/adduct compatibility"
  )]
  z[, evidence_strength := ifelse(
    identity_source == "source metabolite annotation/name",
    "reported metabolite annotation; platform identification level requires source review",
    "Level 4 mass-compatibility hypothesis"
  )]
  candidate_records[[length(candidate_records) + 1L]] <- z
}
if (nrow(admodel_result$candidates)) {
  z <- copy(admodel_result$candidates)
  z[, dataset_id := "MSV000097345"]
  z[, evidence_source_type := ifelse(
    identity_source == "source metabolite annotation/name",
    "source metabolite annotation", "exact-mass/adduct compatibility"
  )]
  z[, evidence_strength := ifelse(
    identity_source == "source metabolite annotation/name",
    "reported metabolite annotation; platform identification level requires source review",
    "Level 4 mass-compatibility hypothesis"
  )]
  candidate_records[[length(candidate_records) + 1L]] <- z
}
if (nrow(plos_hits)) {
  z <- copy(plos_hits)
  z[, dataset_id := "PLOS_Biology_2024"]
  z[, evidence_source_type := "published supplementary row mention"]
  z[, evidence_strength := "published supplementary evidence; value extraction requires source-table interpretation"]
  candidate_records[[length(candidate_records) + 1L]] <- z
}
if (nrow(kyn_hits)) {
  z <- copy(kyn_hits)
  z[, dataset_id := "AD_2019_Plasma_CSF_Kynurenine"]
  z[, evidence_source_type := "published supplementary row mention"]
  z[, evidence_strength := "published supplementary evidence; value extraction requires source-table interpretation"]
  candidate_records[[length(candidate_records) + 1L]] <- z
}

if (length(candidate_records)) {
  candidate_master <- rbindlist(candidate_records, fill = TRUE)
  candidate_master[, compound := as.character(compound)]
  candidate_master[, pathway_primary := as.character(pathway_primary)]
  candidate_master[, evidence_class := as.character(evidence_class)]
  write_dt(
    candidate_master,
    file.path(
      OUT_DIR, "06_INTEGRATED_NAD_PATHWAY_NETWORK",
      "NAD_PATHWAY_CANDIDATE_MASTER_EVIDENCE_TABLE.csv"
    )
  )

  pathway_summary <- candidate_master[
    !is.na(pathway_primary) & nzchar(pathway_primary),
    .(
      n_evidence_records = .N,
      n_unique_compounds = uniqueN(compound),
      compounds = paste(sort(unique(compound)), collapse = "; "),
      n_independent_sources = uniqueN(dataset_id),
      evidence_sources = paste(sort(unique(dataset_id)), collapse = "; "),
      evidence_classes = paste(sort(unique(evidence_class)), collapse = "; "),
      source_types = paste(sort(unique(evidence_source_type)), collapse = "; ")
    ),
    by = pathway_primary
  ][order(-n_independent_sources, -n_unique_compounds)]
} else {
  candidate_master <- data.table()
  pathway_summary <- data.table(
    pathway_primary = character(),
    n_evidence_records = integer(),
    n_unique_compounds = integer(),
    compounds = character(),
    n_independent_sources = integer(),
    evidence_sources = character(),
    evidence_classes = character(),
    source_types = character()
  )
  write_empty(
    file.path(
      OUT_DIR, "06_INTEGRATED_NAD_PATHWAY_NETWORK",
      "NAD_PATHWAY_CANDIDATE_MASTER_EVIDENCE_TABLE.csv"
    ),
    c("dataset_id", "compound", "pathway_primary", "evidence_class",
      "evidence_source_type", "evidence_strength")
  )
}
write_dt(
  pathway_summary,
  file.path(
    OUT_DIR, "06_INTEGRATED_NAD_PATHWAY_NETWORK",
    "NAD_PATHWAY_EVIDENCE_INTEGRATION_SUMMARY.csv"
  )
)

# Add quantitative group-association evidence separately; do not conflate it
# with annotation or mass-compatibility evidence.
diff_records <- list()
if (nrow(aging_result$differential)) {
  diff_records[[length(diff_records) + 1L]] <- aging_result$differential
}
if (nrow(admodel_result$differential)) {
  diff_records[[length(diff_records) + 1L]] <- admodel_result$differential
}
if (length(diff_records)) {
  differential_master <- rbindlist(diff_records, fill = TRUE)
} else {
  differential_master <- data.table()
}
write_dt(
  differential_master,
  file.path(
    OUT_DIR, "06_INTEGRATED_NAD_PATHWAY_NETWORK",
    "NAD_TARGETED_EXTERNAL_DATASET_ASSOCIATIONS.csv"
  )
)

# Dataset availability/status table. "Not found" is not a negative biological result.
source_status <- data.table(
  source_id = c(
    "DATA614", "MSV000087933", "MSV000097345",
    "PLOS_Biology_2024", "AD_2019_Plasma_CSF_Kynurenine"
  ),
  source_role = c(
    "Human AD metabolomics; frozen clinical/pathology evidence imported",
    "Aging mouse multi-tissue NAD metabolism",
    "TgF344-AD model brain/CSF/plasma metabolomics",
    "Human AD brain multi-omics supplementary evidence",
    "Human AD plasma/CSF tryptophan-kynurenine supplementary evidence"
  ),
  source_directory = c(
    DATA614_DIR, MSV_AGING_DIR, MSV_AD_DIR, PLOS_DIR, KYN_DIR
  ),
  status = c(
    data614_status,
    aging_result$status,
    admodel_result$status,
    if (length(plos_tables)) "supplementary tables imported" else "supplementary files not found",
    if (length(kyn_tables)) "supplementary tables imported" else "supplementary files not found"
  ),
  n_candidate_records = c(
    nrow(data614_candidates),
    nrow(aging_result$candidates),
    nrow(admodel_result$candidates),
    nrow(plos_hits),
    nrow(kyn_hits)
  ),
  n_targeted_tests = c(
    0L, nrow(aging_result$differential), nrow(admodel_result$differential), 0L, 0L
  ),
  interpretation = c(
    "Frozen evidence imported; expanded mass-compatibility screen only; no model refitting",
    "Age-related targeted comparison only if matrix, metadata, groups, and NAD feature mapping were unambiguous",
    "TgF344-AD vs WT targeted comparison only if matrix, metadata, groups, and NAD feature mapping were unambiguous",
    "Published supplementary rows are extracted for review; do not infer a quantitative effect from a text mention",
    "Published supplementary rows are extracted for review; do not infer a quantitative effect from a text mention"
  )
)
write_dt(
  source_status,
  file.path(OUT_DIR, "00_INPUT_AUDIT", "NAD_EVIDENCE_SOURCE_STATUS.csv")
)

# ------------------------------- 17. FIGURES -----------------------------------

if (nrow(pathway_summary)) {
  p1 <- ggplot(
    pathway_summary,
    aes(x = reorder(pathway_primary, n_evidence_records),
        y = n_evidence_records)
  ) +
    geom_col() +
    coord_flip() +
    labs(
      x = NULL, y = "NAD-pathway evidence records",
      title = "Recovered NAD-related pathway evidence",
      subtitle = "Counts of candidate records; not a measure of NAD+ concentration or flux"
    ) +
    theme_bw(base_size = 11)
  ggsave(
    file.path(OUT_DIR, "07_FIGURES", "Figure_Stage1_3_2_2A_NAD_Pathway_Evidence.pdf"),
    p1, width = 10, height = 7
  )
  ggsave(
    file.path(OUT_DIR, "07_FIGURES", "Figure_Stage1_3_2_2A_NAD_Pathway_Evidence_300dpi.png"),
    p1, width = 10, height = 7, dpi = 300, bg = "white"
  )
}

if (nrow(data614_mass_hits)) {
  p2 <- ggplot(
    data614_mass_hits,
    aes(x = observed_mz, y = rt_min, colour = evidence_class)
  ) +
    geom_point(alpha = 0.8, size = 2) +
    labs(
      x = "Observed m/z", y = "Retention time (min)",
      title = "DATA614 NAD-pathway mass-compatible features",
      subtitle = "Both ion modes screened provisionally; exact-mass matches are Level-4 hypotheses"
    ) +
    theme_bw(base_size = 11)
  if (!"rt_min" %in% names(data614_mass_hits)) {
    p2 <- ggplot(data614_mass_hits, aes(x = observed_mz, y = abs_ppm_error,
                                        colour = evidence_class)) +
      geom_point() +
      labs(x = "Observed m/z", y = "Absolute mass error (ppm)") +
      theme_bw(base_size = 11)
  }
  ggsave(
    file.path(OUT_DIR, "07_FIGURES", "Figure_Stage1_3_2_2B_DATA614_NAD_Mass_Screen.pdf"),
    p2, width = 10, height = 7
  )
}

# ------------------------------ 18. FINAL REPORT -------------------------------

report_lines <- c(
  "STAGE 1.3.2.2 | NAD-SPECIFIC EVIDENCE RECOVERY AND PATHWAY RECONSTRUCTION",
  paste0("Version: ", STAGE_VERSION),
  paste0("Completed: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  "",
  "SCIENTIFIC SCOPE",
  "- Expanded NAD-related metabolite reference and pathway reconstruction.",
  "- DATA614 was re-screened by exact-mass/adduct compatibility across both provisional ion modes.",
  "- Frozen Stage 1.1/1.2/1.3.1/1.3.2 feature-level evidence was imported only.",
  "- MSV datasets were analysed only if their quantitative matrix, sample metadata, sample IDs,",
  "  group labels, and candidate feature identities could be mapped unambiguously.",
  "- Human supplementary tables were scanned for NAD-related metabolite/pathway rows.",
  "",
  "IMPORTANT INTERPRETATION LIMITS",
  "- No exact-mass match is a confirmed metabolite identification.",
  "- DATA614 acquisition polarity remains unverified.",
  "- A missing candidate in a dataset means it was not recovered under the available",
  "  annotations, mass coverage, adduct assumptions, and importable files; it does not",
  "  establish biological absence of NAD+ pathway abnormalities.",
  "- Generic nucleotide changes are contextual evidence, not direct NAD+ evidence.",
  "- Enzyme symbols are pathway references and are not evidence that those proteins",
  "  or transcripts were measured in these metabolomics datasets.",
  "- No NAD+ concentration, NAD+/NADH ratio, synthesis flux, or degradation flux is",
  "  inferred unless directly quantified by the source dataset.",
  "- COMBAT/PAMPer were not imported; cross-disease trauma integration remains Result 3.",
  "",
  "SOURCE STATUS"
)
for (i in seq_len(nrow(source_status))) {
  report_lines <- c(
    report_lines,
    paste0(
      source_status$source_id[i], ": ", source_status$status[i],
      " | candidate records=", source_status$n_candidate_records[i],
      " | targeted tests=", source_status$n_targeted_tests[i]
    )
  )
}
report_lines <- c(
  report_lines,
  "",
  "DATA614 CANDIDATE COUNTS",
  paste0("Expanded mass-compatible records <=20 ppm: ", nrow(data614_mass_hits)),
  paste0("Expanded mass-compatible records <=10 ppm: ",
         if (nrow(data614_mass_hits)) sum(data614_mass_hits$abs_ppm_error <= 10) else 0),
  paste0("Expanded mass-compatible records <=5 ppm: ",
         if (nrow(data614_mass_hits)) sum(data614_mass_hits$abs_ppm_error <= 5) else 0),
  "",
  "MODULE POLICY",
  "- M01 is labelled as a high-stability module context.",
  "- M02 is retained as an exploratory module context.",
  "- Neither module is used to claim chemical identity.",
  "",
  "NO REFITTING",
  "- Original DATA614 differential, clinical/pathology, interaction, and network models were not rerun.",
  "",
  "OUTPUT DIRECTORY",
  OUT_DIR
)
writeLines(report_lines, file.path(OUT_DIR, "08_REPORT", "STAGE1_3_2_2_FINAL_REPORT.txt"),
           useBytes = TRUE)

# ----------------------------- 19. MANIFEST ------------------------------------

all_outputs <- list.files(OUT_DIR, recursive = TRUE, full.names = TRUE)
all_outputs <- all_outputs[!dir.exists(all_outputs)]
manifest <- data.table(
  relative_path = substring(
    all_outputs, nchar(normalizePath(OUT_DIR, winslash = "/", mustWork = TRUE)) + 2L
  ),
  size_bytes = file.info(all_outputs)$size
)
write_dt(
  manifest,
  file.path(OUT_DIR, "08_REPORT", "OUTPUT_MANIFEST.csv")
)

saveRDS(
  list(
    version = STAGE_VERSION,
    NAD_reference = nad_ref,
    enzyme_reference = enzyme_ref,
    DATA614_candidates = data614_candidates,
    DATA614_feature_context = data614_feature_context,
    MSV000087933_status = aging_result$status,
    MSV000087933_candidates = aging_result$candidates,
    MSV000087933_differential = aging_result$differential,
    MSV000097345_status = admodel_result$status,
    MSV000097345_candidates = admodel_result$candidates,
    MSV000097345_differential = admodel_result$differential,
    PLOS_supplement_hits = plos_hits,
    Kynurenine_supplement_hits = kyn_hits,
    integrated_candidate_master = candidate_master,
    pathway_summary = pathway_summary,
    source_status = source_status
  ),
  file.path(OUT_DIR, "09_OBJECTS", "STAGE1_3_2_2_NAD_EVIDENCE_RECOVERY_OBJECT.rds")
)

capture.output(
  sessionInfo(),
  file = file.path(OUT_DIR, "08_REPORT", "R_SESSION_INFO.txt")
)

log_msg("STAGE 1.3.2.2 COMPLETED")
log_msg("Output directory: ", OUT_DIR)
log_msg("Source status table: 00_INPUT_AUDIT/NAD_EVIDENCE_SOURCE_STATUS.csv")
log_msg("Final report: 08_REPORT/STAGE1_3_2_2_FINAL_REPORT.txt")
log_msg("Reminder: mass compatibility and pathway evidence are not confirmed metabolite identification.")
