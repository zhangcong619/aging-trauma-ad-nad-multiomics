###############################################################################
# Stage 1.3.2.2.1.5.3
# Aging-associated NAD Metabolic Remodeling: Final Evidence Synthesis
# Version: v1.0.1 ASCII-safe encoding patch
#
# PURPOSE
#   Integrate saved outputs from Stage 1.5, Stage 1.5.1, Stage 1.5.2 v1.0.3,
#   and Stage 1.5.2 v1.0.4 into a final pathway-level evidence synthesis.
#
# IMPORTANT
#   - This is a saved-results integration stage.
#   - It does NOT read mzML files.
#   - It does NOT rerun XCMS, RT alignment, peak grouping, gap filling or EIC.
#   - All metabolite identities remain MS1-level candidate annotations.
#   - EIC AUC is not an absolute concentration.
#   - The relative EIC signal index is NOT a molar NADPH/NADP+ ratio.
#   - No redox potential, metabolic flux, enzyme activity or causality is inferred.
#
# INPUT ROOT
#   @AD8_ROOT@/Result2_AD_Global_Metabolic_Remodeling/
#
# OUTPUT
#   Stage1_3_2_2_1_5_3_Aging_associated_NAD_Metabolic_Remodeling_Final_Evidence_Synthesis_v1_0
###############################################################################

options(stringsAsFactors = FALSE, scipen = 999)

# ================================ 1. PACKAGES ================================
required_packages <- c("data.table", "ggplot2")
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages)) {
  stop("Install required package(s): ", paste(missing_packages, collapse = ", "))
}
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

# ================================= 2. CONFIG =================================
PROJECT_ROOT <- "@AD8_ROOT@"
RESULT_ROOT <- file.path(PROJECT_ROOT, "Result2_AD_Global_Metabolic_Remodeling")

STAGE15_DIR <- file.path(
  RESULT_ROOT,
  "Stage1_3_2_2_1_5_Aging_associated_NAD_Metabolic_Remodeling_in_Brain_v1_0"
)
STAGE151_DIR <- file.path(
  RESULT_ROOT,
  "Stage1_3_2_2_1_5_1_Targeted_NADPH_Chromatographic_Validation_v1_0_2"
)
STAGE152_V103_DIR <- file.path(
  RESULT_ROOT,
  "Stage1_3_2_2_1_5_2_NADPH_Redox_Pool_Integration_v1_0_3"
)
STAGE152_V104_DIR <- file.path(
  RESULT_ROOT,
  "Stage1_3_2_2_1_5_2_Quality_Restricted_NADPH_Redox_Index_Sensitivity_v1_0_4"
)

OUT_DIR <- file.path(
  RESULT_ROOT,
  "Stage1_3_2_2_1_5_3_Aging_associated_NAD_Metabolic_Remodeling_Final_Evidence_Synthesis_v1_0"
)

DIRS <- c(
  "00_INPUT_AUDIT", "01_FINAL_EVIDENCE", "02_PATHWAY_MODULES",
  "03_ROBUSTNESS", "04_FIGURES", "05_REPORT"
)
for (d in DIRS) dir.create(file.path(OUT_DIR, d), recursive = TRUE, showWarnings = FALSE)

LOG_FILE <- file.path(OUT_DIR, "05_REPORT", "STAGE153_RUN_LOG.txt")
if (file.exists(LOG_FILE)) file.remove(LOG_FILE)
log_msg <- function(...) {
  z <- paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " | ", paste(..., collapse = ""))
  cat(z, "\n", file = LOG_FILE, append = TRUE)
  message(z)
}

# ============================ 3. HELPER FUNCTIONS ============================
read_required <- function(root, relative, label = relative) {
  path <- file.path(root, relative)
  if (!file.exists(path)) stop("Required input missing: ", label, " | ", path)
  data.table::fread(path, data.table = TRUE, check.names = FALSE,
                    na.strings = c("", "NA", "NaN"))
}
write_csv <- function(x, relative) {
  path <- file.path(OUT_DIR, relative)
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  data.table::fwrite(as.data.table(x), path, na = "")
  invisible(path)
}
assert_cols <- function(x, cols, label) {
  miss <- setdiff(cols, names(x))
  if (length(miss)) stop(label, " missing columns: ", paste(miss, collapse = ", "))
}
fmt <- function(x, digits = 4) {
  if (!length(x) || is.na(x[1]) || !is.finite(as.numeric(x[1]))) return("NA")
  formatC(as.numeric(x[1]), format = "fg", digits = digits)
}

# ============================== 4. INPUT AUDIT ===============================
input_dirs <- list(
  Stage15 = STAGE15_DIR,
  Stage151 = STAGE151_DIR,
  Stage152_v103 = STAGE152_V103_DIR,
  Stage152_v104 = STAGE152_V104_DIR
)
missing_dirs <- names(input_dirs)[!vapply(input_dirs, dir.exists, logical(1))]
if (length(missing_dirs)) {
  stop("Missing required stage directory/directories: ", paste(missing_dirs, collapse = "; "),
       ". Ensure the four prior stage output folders are under ", RESULT_ROOT)
}

source_manifest <- data.table(
  source_name = c("Stage15 baseline", "Stage151 targeted validation",
                  "Stage152 v1.0.3 NADP(H) integration", "Stage152 v1.0.4 quality-restricted sensitivity"),
  source_directory = unlist(input_dirs),
  role = c("54-feature global candidate landscape and age effects",
           "NADP(H) chromatographic shape, Blank, adduct, isotope and ppm evidence",
           "NADP(H) feature integration and all-sample relative EIC index",
           "Strict dual-feature shape subset and leave-one-out sensitivity"),
  handling = "Saved outputs reused; no mzML or XCMS reprocessing"
)
write_csv(source_manifest, "00_INPUT_AUDIT/STAGE153_SOURCE_MANIFEST.csv")

# ================================ 5. LOAD DATA ================================
feat <- read_required(STAGE15_DIR,
  "01_FEATURE_LEVEL/EIC_AUC_FEATURE_STATISTICS_WITH_EVIDENCE.csv")
xcms <- read_required(STAGE15_DIR,
  "01_FEATURE_LEVEL/XCMS_FEATURE_STATISTICS_WITH_EVIDENCE.csv")
ticn <- read_required(STAGE15_DIR,
  "01_FEATURE_LEVEL/EIC_AUC_TIC_NORMALIZED_SENSITIVITY.csv")
compound <- read_required(STAGE15_DIR,
  "02_COMPOUND_LEVEL/COMPOUND_LEVEL_DIRECTIONAL_SUMMARY.csv")
prespec <- read_required(STAGE15_DIR,
  "02_COMPOUND_LEVEL/PRESPECIFIED_NAD_CANDIDATE_AGE_COMPARISON.csv")
pairs_direct <- read_required(STAGE15_DIR,
  "02_COMPOUND_LEVEL/DIRECT_NAD_REDOX_ADDUCT_PAIR_AGE_COMPARISON.csv")
loo <- read_required(STAGE15_DIR,
  "03_ROBUSTNESS/CORE_FEATURE_LEAVE_ONE_OUT_DIRECTION_STABILITY.csv")
concord <- read_required(STAGE15_DIR,
  "03_ROBUSTNESS/EIC_VS_XCMS_CONCORDANCE_SUMMARY.csv")
qc <- read_required(STAGE15_DIR,
  "03_ROBUSTNESS/STAGE15_SAMPLE_QC_GROUP_TESTS.csv")

shape151 <- read_required(STAGE151_DIR,
  "02_FEATURE_LEVEL/FEATURE_LEVEL_CHROMATOGRAPHIC_REASSESSMENT.csv")
adduct151 <- read_required(STAGE151_DIR,
  "03_ADDUCT_ISOTOPE/NADP_NADPH_ADDUCT_PAIR_COELUTION.csv")
isotope151 <- read_required(STAGE151_DIR,
  "03_ADDUCT_ISOTOPE/NADP_NADPH_M1_ISOTOPE_SUPPORT.csv")
blank151 <- read_required(STAGE151_DIR,
  "04_BLANK/FOUR_CANDIDATE_BLANK_AUDIT.csv")
ppm151 <- read_required(STAGE151_DIR,
  "02_FEATURE_LEVEL/EIC_AUC_5_10_20PPM_SENSITIVITY.csv")

age152 <- read_required(STAGE152_V103_DIR,
  "02_AGE_EFFECTS/AGE_ASSOCIATED_NADPH_REDOX_POOL_EFFECTS.csv")
index152 <- read_required(STAGE152_V103_DIR,
  "03_RELATIVE_SIGNAL_INDEX/PRIMARY_RELATIVE_EIC_SIGNAL_INDEX_GROUP_SUMMARY.csv")
indexppm152 <- read_required(STAGE152_V103_DIR,
  "03_RELATIVE_SIGNAL_INDEX/RELATIVE_EIC_SIGNAL_INDEX_PPM_SENSITIVITY.csv")

shape152 <- read_required(STAGE152_V104_DIR,
  "01_SAMPLE_LEVEL_AUDIT/CHROMATOGRAPHIC_SHAPE_SUPPORT_BY_FEATURE_AND_GROUP.csv")
blank152 <- read_required(STAGE152_V104_DIR,
  "01_SAMPLE_LEVEL_AUDIT/FOUR_CANDIDATE_BLANK_SIGNAL_SUMMARY.csv")
effects152v104 <- read_required(STAGE152_V104_DIR,
  "02_FEATURE_AGE_EFFECTS/FEATURE_AGE_EFFECTS_ALL_VS_FEATURE_SHAPE_SUPPORTED.csv")
index152v104 <- read_required(STAGE152_V104_DIR,
  "03_INDEX_SENSITIVITY/RELATIVE_EIC_INDEX_ALL_VS_STRICT_5_10_20PPM.csv")
loo152 <- read_required(STAGE152_V104_DIR,
  "03_INDEX_SENSITIVITY/RELATIVE_EIC_INDEX_LEAVE_ONE_OUT_SUMMARY.csv")

assert_cols(feat, c("feature_id", "compound_candidates", "pathway_group", "adducts",
                    "fold_change_aged_vs_young", "CI95_log2FC_low", "CI95_log2FC_high",
                    "welch_p", "welch_FDR_BH_54", "bio_shape_supported_n",
                    "corrected_blank_evidence_class", "feature_disposition"), "Stage15 EIC feature table")
assert_cols(xcms, c("feature_id", "fold_change_aged_vs_young", "welch_p", "welch_FDR_BH_54"), "Stage15 XCMS table")
assert_cols(ticn, c("feature_id", "fold_change_aged_vs_young", "welch_p", "welch_FDR_BH_54"), "Stage15 TIC-normalized table")

log_msg("Stage 1.5.3 started | Stage15 features=", nrow(feat),
        " | Stage151 targeted features=", nrow(shape151),
        " | Stage152 v1.0.4 index rows=", nrow(index152v104))

# ======================== 6. SELECTED FEATURE MATRIX =========================
selected_ids <- c(
  "FT12073", "FT12364", "FT12094", "FT12387", "FT13109", "FT13386", "FT13135", "FT13416",
  "FT00724", "FT00725", "FT00726", "FT00736", "FT00986", "FT01340", "FT01837", "FT02553",
  "FT02645", "FT03037", "FT03799", "FT05925", "FT05926", "FT06503", "FT06338", "FT06901",
  "FT10546", "FT10882", "FT00993", "FT00996", "FT01497", "FT01857", "FT02203"
)
selected <- feat[feature_id %chin% selected_ids]

xc <- xcms[, .(feature_id,
  XCMS_FC = fold_change_aged_vs_young,
  XCMS_P = welch_p,
  XCMS_FDR = welch_FDR_BH_54)]
tn <- ticn[, .(feature_id,
  TICnorm_FC = fold_change_aged_vs_young,
  TICnorm_P = welch_p,
  TICnorm_FDR = welch_FDR_BH_54)]
lo <- loo[, .(feature_id, leave_one_out_same_direction_n,
  leave_one_out_total_n, leave_one_out_direction_stability,
  leave_one_out_min_fold_change, leave_one_out_max_fold_change)]

# Preserve the complete 54-feature global candidate screen in the final package.
all54 <- copy(feat)
all54 <- merge(all54, xc, by = "feature_id", all.x = TRUE)
all54 <- merge(all54, tn, by = "feature_id", all.x = TRUE)
all54 <- merge(all54, lo, by = "feature_id", all.x = TRUE)
all54[, CI95_FC_low := 2^CI95_log2FC_low]
all54[, CI95_FC_high := 2^CI95_log2FC_high]
all54[, age_effect_FDR_significant := welch_FDR_BH_54 < 0.05]
all54[, age_effect_direction := fifelse(fold_change_aged_vs_young > 1, "Aged_higher",
  fifelse(fold_change_aged_vs_young < 1, "Aged_lower", "No_change"))]
write_csv(all54, "01_FINAL_EVIDENCE/ALL_54_FEATURE_FINAL_EVIDENCE.csv")
selected <- merge(selected, xc, by = "feature_id", all.x = TRUE)
selected <- merge(selected, tn, by = "feature_id", all.x = TRUE)
selected <- merge(selected, lo, by = "feature_id", all.x = TRUE)
selected[, CI95_FC_low := 2^CI95_log2FC_low]
selected[, CI95_FC_high := 2^CI95_log2FC_high]
selected[, age_effect_FDR_significant := welch_FDR_BH_54 < 0.05]
selected[, age_effect_direction := fifelse(fold_change_aged_vs_young > 1, "Aged_higher",
  fifelse(fold_change_aged_vs_young < 1, "Aged_lower", "No_change"))]
write_csv(selected, "01_FINAL_EVIDENCE/SELECTED_FEATURE_LEVEL_EVIDENCE.csv")

# ========================= 7. DIRECT REDOX POOLS =============================
redox_map <- data.table(
  feature_id = c("FT12073", "FT12364", "FT12094", "FT12387", "FT13109", "FT13386", "FT13135", "FT13416"),
  analyte = c("NAD+", "NAD+", "NADH", "NADH", "NADP+", "NADP+", "NADPH", "NADPH"),
  adduct_role = c("primary", "supporting adduct", "primary", "supporting adduct",
                  "primary", "supporting adduct", "primary", "supporting adduct")
)
redox <- merge(redox_map, selected, by = "feature_id", all.x = TRUE)
shape_keep <- shape151[, .(feature_id, shape_supported_Aged, shape_supported_Young,
                           final_chromatographic_assessment)]
redox <- merge(redox, shape_keep, by = "feature_id", all.x = TRUE)
iso_keep <- isotope151[, .(feature_id, n_bio_m1_signal_at_mono_apex,
                           n_bio_m1_apex_within_2s, median_m1_to_m0_ratio_at_apex)]
redox <- merge(redox, iso_keep, by = "feature_id", all.x = TRUE)
redox[, evidence_interpretation := fcase(
  feature_id == "FT12073", "NAD+ [M+H]+: repeated signal and strong shape support; no age-associated change.",
  feature_id == "FT12364", "NAD+ [M+Na]+: supportive adduct with coelution; no age-associated change.",
  feature_id == "FT12094", "NADH [M+H]+: shape-supported signal; age-up direction but not statistically significant after correction.",
  feature_id == "FT12387", "NADH [M+Na]+: strong shape support; nominal age-up signal, but FDR remains >0.05.",
  feature_id == "FT13109", "NADP+ [M+H]+: best-supported age-associated feature; 18/20 shape support, no tested Blank signal, FDR significant.",
  feature_id == "FT13386", "NADP+ [M+Na]+: secondary adduct; no shape support and one displaced broad-window Blank signal.",
  feature_id == "FT13135", "NADPH [M+H]+: large age-up EIC signal and FDR significance, but shape support limited to 8/20.",
  feature_id == "FT13416", "NADPH [M+Na]+: large age-up signal, but shape support is age-asymmetric (Aged 5/10; Young 0/10).",
  default = "Review feature-level evidence."
)]
redox[, analyte_order := match(analyte, c("NAD+", "NADH", "NADP+", "NADPH"))]
redox[, adduct_order := match(adduct_role, c("primary", "supporting adduct"))]
setorder(redox, analyte_order, adduct_order)
redox[, c("analyte_order", "adduct_order") := NULL]
write_csv(redox, "01_FINAL_EVIDENCE/DIRECT_NAD_REDOX_POOL_EVIDENCE.csv")

# ====================== 8. COMPOUND-LEVEL EVIDENCE ============================
compound[, age_effect_synthesis := fcase(
  compound_candidates == "NAD+", "No detectable age effect in either selected adduct; robust candidate presence, but direction is unstable around unity.",
  compound_candidates == "NADH", "Both selected adducts trend upward and are leave-one-out direction-stable; neither passes BH-FDR across 54 features.",
  compound_candidates == "NADP+", "The primary [M+H]+ feature increases 1.44-fold with BH-FDR=0.0118 and 18/20 shape support; sodium adduct is weak and has a displaced broad-Blank signal.",
  compound_candidates == "NADPH", "Both candidate adduct features show large age-up signals and BH-FDR significance, but chromatographic shape support is limited; the sodium adduct is age-asymmetric.",
  compound_candidates == "NMN", "Supportive MS1 evidence (notably FT05925) with good shape and no tested Blank signal; no age-associated difference after correction.",
  compound_candidates == "NR", "Exploratory precursor evidence; signal present but weak shape support and no age effect.",
  compound_candidates == "Nicotinic acid mononucleotide", "Supportive paired MS1 features with shape support and no tested Blank signal; no significant age effect.",
  compound_candidates == "ADP-ribose", "Supportive NAD-turnover candidates with shape support and no tested Blank signal; no significant age effect.",
  compound_candidates == "NAM", "Core-window Blank signal caveat; not suitable as clean primary evidence.",
  compound_candidates == "N1-Methylnicotinamide", "Repeated biological signal and shape support, but core-window Blank signal in both Blanks.",
  grepl("N1-Methyl-2-pyridone", compound_candidates), "Pyridone feature pair is compatible with NAD turnover but has core-Blank concerns and positional-isomer ambiguity.",
  compound_candidates == "Anthranilic acid", "Several age-up features pass BH-FDR, but core/displaced Blank evidence prevents treating this as clean de novo NAD-pathway evidence.",
  compound_candidates == "Tryptophan", "Adjacent pathway context only; broad-window Blank signal is displaced from the core RT window.",
  compound_candidates == "Kynurenine", "Insufficient mass/shape support and no corrected age effect.",
  compound_candidates == "3-Hydroxykynurenine", "Exploratory only; core-Blank concern and no corrected age effect.",
  compound_candidates %chin% c("Quinolinic acid", "3-Hydroxyanthranilic acid", "Kynurenic acid"), "No usable biological signal in the current positive-mode candidate screen.",
  default = "Exploratory mass-match or adjacent-pathway candidate; insufficient evidence for primary prioritization."
)]
compound[, final_evidence_tier := fcase(
  compound_candidates == "NAD+", "A - candidate identity support; no age effect",
  compound_candidates == "NADH", "A/B - candidate support; age trend not FDR-significant",
  compound_candidates == "NADP+", "B+ - strongest age-associated feature-level evidence; adduct caveat",
  compound_candidates == "NADPH", "B - strong statistical signal; chromatographic-shape limitation",
  compound_candidates %chin% c("NMN", "Nicotinic acid mononucleotide", "ADP-ribose"), "B - supportive candidate; no age effect",
  compound_candidates %chin% c("NR", "NAM", "N1-Methylnicotinamide") | grepl("N1-Methyl-2-pyridone", compound_candidates), "C - exploratory / Blank or shape caveat",
  default = "D - exploratory or insufficient candidate evidence"
)]
write_csv(compound, "01_FINAL_EVIDENCE/NAD_PATHWAY_COMPOUND_EVIDENCE.csv")

# =========================== 9. PATHWAY MODULES ===============================
module <- data.table(
  pathway_module = c("Direct NAD(H) pool", "Phosphorylated NAD pool",
    "NAD salvage / Preiss-Handler", "NAD turnover / degradation",
    "Tryptophan-kynurenine de novo context"),
  candidate_compounds = c("NAD+; NADH", "NADP+; NADPH",
    "NAM; NR; NMN; nicotinic acid; NaMN",
    "ADP-ribose; NAM; N1-methylnicotinamide; methyl-pyridones",
    "Tryptophan; kynurenine; anthranilate; 3-HK; 3-HAA; quinolinate"),
  chromatographic_support = c(
    "NAD+ pair: 20/20 and 19/20; NADH pair: 12/20 and 20/20",
    "NADP+ [M+H]+ 18/20; NADP+ [M+Na]+ 0/20; NADPH [M+H]+ 8/20; NADPH [M+Na]+ 5/20",
    "NMN FT05925 16/20; NaMN pair 15/20 and 14/20",
    "ADP-ribose FT10546 13/20 and FT10882 19/20; N1-MNA 20/20 but Blank caveat",
    "Tryptophan 15/20; anthranilate features 13-20/20; most downstream candidates lack shape support"),
  blank_evidence = c(
    "No core Blank signal for selected direct-pool features",
    "No core-window Blank signal; one displaced broad-window signal for NADP+ sodium adduct",
    "NMN and NaMN selected candidates have no tested Blank signal; NAM has core Blank caveats",
    "ADP-ribose clean in tested Blanks; NAM/N1-MNA/pyridone signals carry core Blank or isomer caveats",
    "Anthranilate has core/displaced Blank caveats; tryptophan broad-window displaced Blank"),
  age_effect_summary = c(
    "NAD+ FCapproximately1.00; NADH FC=1.23 and 1.32 (both FDR>0.05)",
    "NADP+ [M+H]+ FC=1.44, FDR=0.0118; NADPH [M+H]+ FC=2.25, FDR=1.87e-5",
    "No selected precursor feature passes BH-FDR; NMN FC=1.05, NaMN FC=1.10/1.23",
    "ADP-ribose FC=0.92/0.93; no FDR-significant age effect",
    "Anthranilate includes three FDR-significant features but is Blank-caveated; quinolinate/3-HAA not testable"),
  final_interpretation = c(
    "Good candidate-level evidence for pool presence; no convincing NAD+ age effect and only a non-FDR NADH upward trend.",
    "Main age-associated signal changes are concentrated in phosphorylated NAD-associated candidates; NADPH identity confidence is limited by shape.",
    "Selected precursor ions are detectable, but there is no coordinated age-associated shift in these precursor pools.",
    "Selected turnover candidates are detectable, but no age-associated turnover/flux change is established.",
    "Current candidate evidence does not support age-associated de novo NAD synthesis change."))
write_csv(module, "02_PATHWAY_MODULES/PATHWAY_MODULE_FINAL_SYNTHESIS.csv")

# =========================== 10. ROBUSTNESS TABLES ===========================
write_csv(ppm151, "03_ROBUSTNESS/NADP_NADPH_FEATURE_PPM_SENSITIVITY.csv")
write_csv(index152, "03_ROBUSTNESS/RELATIVE_EIC_INDEX_PRIMARY_10PPM.csv")
write_csv(index152v104, "03_ROBUSTNESS/RELATIVE_EIC_INDEX_ALL_VS_STRICT_5_10_20PPM.csv")
write_csv(loo152, "03_ROBUSTNESS/RELATIVE_EIC_INDEX_LEAVE_ONE_OUT_SUMMARY.csv")
write_csv(shape152, "03_ROBUSTNESS/QUALITY_RESTRICTED_SHAPE_SUPPORT.csv")
write_csv(blank152, "03_ROBUSTNESS/QUALITY_RESTRICTED_BLANK_SUMMARY.csv")

qc_total <- qc[variable == "total_ms1_tic"][1]
qc_median <- qc[variable == "median_ms1_tic"][1]
qc_peaks <- qc[variable == "median_ms1_peaks"][1]
con <- concord[1]
idx <- index152[1]
strict <- index152v104[ppm_tolerance == 10 & analysis_set == "STRICT_BOTH_FEATURES_SHAPE_SUPPORTED"][1]
loo_all <- loo152[analysis_set == "ALL_BIOLOGICAL_SAMPLES"][1]
loo_strict <- loo152[analysis_set == "STRICT_BOTH_FEATURES_SHAPE_SUPPORTED"][1]
robustness <- data.table(
  audit_item = c("Sample design", "Total MS1 TIC", "Median MS1 TIC", "Median MS1 peak count",
    "EIC/XCMS direction concordance", "TIC-normalized NADP+ FT13109", "TIC-normalized NADPH FT13135",
    "All-sample relative EIC index", "Strict shape subset", "All-sample leave-one-out",
    "Strict-subset leave-one-out", "5/10/20 ppm robustness", "Chemical identity", "Biochemical interpretation", "Independent replication"),
  observed_result = c(
    "Young=10; Aged=10; total=20",
    paste0("Aged/Young mean ratio=", fmt(qc_total$aged_young_mean_ratio,3), "; P=", fmt(qc_total$welch_p,4)),
    paste0("Aged/Young mean ratio=", fmt(qc_median$aged_young_mean_ratio,3), "; P=", fmt(qc_median$welch_p,4)),
    paste0("Aged/Young mean ratio=", fmt(qc_peaks$aged_young_mean_ratio,4), "; P=", fmt(qc_peaks$welch_p,4)),
    paste0(con$n_features_same_direction, "/", con$n_features_both_testable, " (", fmt(100*con$direction_concordance_fraction,1), "%); Pearson r=", fmt(con$pearson_correlation_log2FC,3)),
    paste0("FC=", fmt(ticn[feature_id=="FT13109"]$fold_change_aged_vs_young,3), "; FDR=", fmt(ticn[feature_id=="FT13109"]$welch_FDR_BH_54,4)),
    paste0("FC=", fmt(ticn[feature_id=="FT13135"]$fold_change_aged_vs_young,3), "; FDR=", fmt(ticn[feature_id=="FT13135"]$welch_FDR_BH_54,5)),
    paste0("FC contrast=", fmt(idx$Aged_vs_Young_fold_contrast_in_index,3), "; CI=", fmt(idx$fold_contrast_CI95_low,3), "-", fmt(idx$fold_contrast_CI95_high,3), "; P=", fmt(idx$Welch_P_exploratory,4)),
    paste0("Aged n=", strict$n_Aged, "; Young n=", strict$n_Young, "; FC=", fmt(strict$Aged_vs_Young_fold_contrast,3), "; Welch P=", fmt(strict$Welch_P_exploratory,4), "; Wilcoxon P=", fmt(strict$Wilcoxon_P_exploratory,4)),
    paste0("FC range=", fmt(loo_all$min_fold_contrast,3), "-", fmt(loo_all$max_fold_contrast,3)),
    paste0("FC range=", fmt(loo_strict$min_fold_contrast,3), "-", fmt(loo_strict$max_fold_contrast,3), "; P range=", fmt(loo_strict$min_Welch_P,4), "-", fmt(loo_strict$max_Welch_P,4)),
    "All-sample index FC: 1.585 / 1.562 / 1.562; strict subset: 2.279 / 2.259 / 2.259",
    "MS1 exact-mass, EIC, adduct and M+1 evidence only; no diagnostic MS/MS or authentic standard",
    "No absolute concentrations, molar redox ratios, redox potential, flux or enzyme activity inferred",
    "Same public cohort as source publication; not independent biological replication"),
  status = c("PASS", "CAUTION", "PASS", "PASS", "SUPPORTIVE", "SUPPORTIVE", "SUPPORTIVE",
    "EXPLORATORY", "LOW-N EXPLORATORY", "SUPPORTIVE", "LOW-N EXPLORATORY",
    "PASS WITH NOTE", "LIMITATION", "LIMITATION", "LIMITATION")
)
write_csv(robustness, "03_ROBUSTNESS/FINAL_ROBUSTNESS_AUDIT.csv")

# ================================ 11. FIGURES ================================
# Figure 1: forest plot for eight direct NAD(H)/NADP(H) ion features.
red_plot <- copy(redox)
red_plot[, label := paste(analyte, feature_id, adducts)]
red_plot[, order_id := match(feature_id, c("FT12073","FT12364","FT12094","FT12387","FT13109","FT13386","FT13135","FT13416"))]
red_plot[, label := factor(label, levels = label[order(order_id)])]
p1 <- ggplot(red_plot, aes(x = fold_change_aged_vs_young, y = label, colour = analyte)) +
  geom_vline(xintercept = 1, linetype = 2, linewidth = 0.4) +
  geom_errorbar(aes(xmin = CI95_FC_low, xmax = CI95_FC_high), orientation = "y", width = 0.18, linewidth = 0.6) +
  geom_point(size = 2.7) +
  scale_x_log10() +
  labs(title = "Age-associated effects across direct NAD(H) and NADP(H) candidate features",
       x = "Aged / Young EIC AUC fold contrast (95% CI; log scale)", y = NULL,
       caption = "MS1 candidate features; adducts are supporting ion features, not independent metabolite measurements. FDR adjusted across 54 candidates.") +
  theme_classic(base_size = 10) +
  theme(plot.title = element_text(face = "bold"), legend.position = "bottom")
ggsave(file.path(OUT_DIR,"04_FIGURES/FIG1_DIRECT_NAD_REDOX_FEATURE_AGE_EFFECTS.pdf"),p1,width=10,height=6)
ggsave(file.path(OUT_DIR,"04_FIGURES/FIG1_DIRECT_NAD_REDOX_FEATURE_AGE_EFFECTS.png"),p1,width=10,height=6,dpi=600)
ggsave(file.path(OUT_DIR,"04_FIGURES/FIG1_DIRECT_NAD_REDOX_FEATURE_AGE_EFFECTS.tiff"),p1,width=10,height=6,dpi=600,compression="lzw")

# Figure 2: relative EIC index sensitivity.
idx_plot <- copy(index152v104)
idx_plot[, analysis_label := fifelse(analysis_set == "ALL_BIOLOGICAL_SAMPLES", "All samples (10 vs 10)", "Strict shape subset (3 vs 4)")]
idx_plot[, ppm_label := factor(paste0(ppm_tolerance," ppm"), levels=c("5 ppm","10 ppm","20 ppm"))]
p2 <- ggplot(idx_plot, aes(x=Aged_vs_Young_fold_contrast, y=interaction(analysis_label,ppm_label,sep=" | "), colour=analysis_label)) +
  geom_vline(xintercept=1,linetype=2,linewidth=.4) +
  geom_errorbar(aes(xmin=fold_contrast_CI95_low,xmax=fold_contrast_CI95_high),orientation="y",width=.15) +
  geom_point(size=2.5) + scale_x_log10() +
  labs(title="Sensitivity of the NADPH-associated / NADP+-associated EIC signal index",
       x="Aged / Young contrast in uncalibrated relative EIC signal index (95% CI; log scale)",y=NULL,
       caption="Index = FT13135 [M+H]+ EIC AUC / FT13109 [M+H]+ EIC AUC. Not a molar NADPH/NADP+ ratio; strict subset is post-screened and low-n.") +
  theme_classic(base_size=9) + theme(plot.title=element_text(face="bold"),legend.position="none")
ggsave(file.path(OUT_DIR,"04_FIGURES/FIG2_RELATIVE_EIC_INDEX_PPM_AND_QUALITY_SENSITIVITY.pdf"),p2,width=9.5,height=5.5)
ggsave(file.path(OUT_DIR,"04_FIGURES/FIG2_RELATIVE_EIC_INDEX_PPM_AND_QUALITY_SENSITIVITY.png"),p2,width=9.5,height=5.5,dpi=600)
ggsave(file.path(OUT_DIR,"04_FIGURES/FIG2_RELATIVE_EIC_INDEX_PPM_AND_QUALITY_SENSITIVITY.tiff"),p2,width=9.5,height=5.5,dpi=600,compression="lzw")

# Figure 3: EIC, XCMS and TIC-normalized effects for primary direct pool candidates.
q <- selected[feature_id %chin% c("FT12073","FT12094","FT13109","FT13135"),
  .(feature_id, compound_candidates,
    `EIC AUC`=fold_change_aged_vs_young, XCMS=XCMS_FC, `TIC-normalized EIC`=TICnorm_FC)]
q_long <- melt(q,id.vars=c("feature_id","compound_candidates"),variable.name="assay",value.name="fold_change")
q_long[, feature_label := paste(compound_candidates,feature_id)]
p3 <- ggplot(q_long,aes(x=fold_change,y=feature_label,shape=assay,colour=assay)) +
  geom_vline(xintercept=1,linetype=2,linewidth=.4) + geom_point(size=2.8,position=position_dodge(width=.45)) +
  scale_x_log10() + labs(title="Cross-assay direction and magnitude for primary NAD-related features",
    x="Aged / Young fold contrast (log scale)",y=NULL,
    caption="Cross-assay concordance supports robustness of relative signal direction, not chemical identity or absolute quantification.") +
  theme_classic(base_size=10) + theme(plot.title=element_text(face="bold"),legend.position="bottom")
ggsave(file.path(OUT_DIR,"04_FIGURES/FIG3_CROSS_ASSAY_NAD_FEATURE_EFFECTS.pdf"),p3,width=8.5,height=5.5)
ggsave(file.path(OUT_DIR,"04_FIGURES/FIG3_CROSS_ASSAY_NAD_FEATURE_EFFECTS.png"),p3,width=8.5,height=5.5,dpi=600)
ggsave(file.path(OUT_DIR,"04_FIGURES/FIG3_CROSS_ASSAY_NAD_FEATURE_EFFECTS.tiff"),p3,width=8.5,height=5.5,dpi=600,compression="lzw")

# ================================ 12. REPORT ================================
report_lines <- c(
  "Stage 1.3.2.2.1.5.3 - Aging-associated NAD Metabolic Remodeling: Final Evidence Synthesis",
  paste0("Generated: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  "",
  "DESIGN: MSV000087933 positive-ion steady-state mouse brain; Young 3 months n=10; Aged 25 months n=10.",
  "GLOBAL SCREEN: 54 candidate features; 40 abundance-testable; six BH-FDR<0.05 in the original Stage15 output.",
  "",
  paste0("NAD+ primary feature FT12073 FC=",fmt(selected[feature_id=="FT12073"]$fold_change_aged_vs_young,3),
         "; FDR=",fmt(selected[feature_id=="FT12073"]$welch_FDR_BH_54,3),"."),
  paste0("NADH primary feature FT12094 FC=",fmt(selected[feature_id=="FT12094"]$fold_change_aged_vs_young,3),
         "; FDR=",fmt(selected[feature_id=="FT12094"]$welch_FDR_BH_54,3),"."),
  paste0("NADP+ primary feature FT13109 FC=",fmt(selected[feature_id=="FT13109"]$fold_change_aged_vs_young,3),
         "; FDR=",fmt(selected[feature_id=="FT13109"]$welch_FDR_BH_54,4),
         "; shape support=",selected[feature_id=="FT13109"]$bio_shape_supported_n,"/20."),
  paste0("NADPH primary feature FT13135 FC=",fmt(selected[feature_id=="FT13135"]$fold_change_aged_vs_young,3),
         "; FDR=",fmt(selected[feature_id=="FT13135"]$welch_FDR_BH_54,4),
         "; shape support=",selected[feature_id=="FT13135"]$bio_shape_supported_n,"/20."),
  "",
  "INTERPRETATION: selective age-associated remodeling of phosphorylated NAD-related MS1 signals; strongest chromatographic evidence for NADP+-associated FT13109; NADPH-associated signal is statistically strong but shape-limited.",
  "LIMITATIONS: MS1 candidate annotations only; EIC AUC is not absolute concentration; relative EIC index is not a molar redox ratio; no flux, redox potential, enzyme activity or causality inferred.",
  "This reanalysis uses the same public cohort as the source publication and is not independent replication.",
  "No mzML reading and no XCMS/EIC reprocessing were performed in this stage."
)
writeLines(report_lines,file.path(OUT_DIR,"05_REPORT/STAGE153_FINAL_REPORT.txt"),useBytes=TRUE)
writeLines(capture.output(sessionInfo()),file.path(OUT_DIR,"05_REPORT/R_SESSION_INFO.txt"),useBytes=TRUE)

# ================================ 13. MANIFEST ===============================
output_files <- list.files(OUT_DIR,recursive=TRUE,full.names=TRUE,include.dirs=FALSE)
manifest <- data.table(file=substring(output_files,nchar(OUT_DIR)+2L),size_bytes=file.info(output_files)$size)
fwrite(manifest,file.path(OUT_DIR,"05_REPORT/OUTPUT_FILE_MANIFEST.csv"))

log_msg("Stage completed.")
log_msg("Selected feature rows=",nrow(selected)," | direct redox feature rows=",nrow(redox),
        " | pathway module rows=",nrow(module))
log_msg("No mzML files were read; no XCMS or EIC processing was rerun.")
cat("\nStage 1.3.2.2.1.5.3 v1.0.1 completed.\nOutput directory:\n",OUT_DIR,"\n")
###############################################################################
# END OF SCRIPT
###############################################################################
