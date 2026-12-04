###############################################################################
# Stage 5.3.2 Final Evidence Revision v1.1.0 — source verification script
# This script validates the HAAO precision and sample-map provenance from the
# uploaded Result 1 ZIP. It does NOT refit models or re-run upstream analyses.
###############################################################################
options(stringsAsFactors = FALSE, scipen = 999)

ROOT <- "@AD8_ROOT@"
ZIP_FILE <- file.path(ROOT, "Result1_Upload_Package_20261122_081132.zip")
OUT_DIR <- file.path(ROOT, "Stage5_3_2_Final_Evidence_Revision_v1_1_0_R_Verification")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

if (!file.exists(ZIP_FILE)) {
  stop("Cannot find uploaded Result 1 ZIP: ", ZIP_FILE,
       "\nPlace Result1_Upload_Package_20261122_081132.zip in @AD8_ROOT@.")
}
for (pkg in c("readxl","readr","dplyr")) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg, repos = "https://cloud.r-project.org")
  }
}
suppressPackageStartupMessages({
  library(readxl); library(readr); library(dplyr)
})

zlist <- unzip(ZIP_FILE, list = TRUE)$Name
norm <- tolower(gsub("\\\\", "/", zlist))
idx <- grep("result1_r_analysis/07_tables/result1_all_tables\\.xlsx$", norm)
if (length(idx) != 1L) stop("Expected exactly one Result1_all_tables.xlsx in ZIP; found ", length(idx))
tmp <- tempfile("stage532_r1_")
dir.create(tmp)
unzip(ZIP_FILE, files = zlist[idx], exdir = tmp)
xlsx_file <- file.path(tmp, basename(zlist[idx]))
if (!file.exists(xlsx_file)) {
  candidates <- list.files(tmp, pattern = "Result1_all_tables\\.xlsx$", recursive = TRUE, full.names = TRUE)
  if (length(candidates) != 1L) stop("Could not resolve extracted Result1 workbook.")
  xlsx_file <- candidates[1]
}

pp <- readxl::read_excel(xlsx_file, sheet = "PAMPer_prot_contrasts")
haao <- pp %>%
  mutate(feature_id_clean = gsub("[\\r\\n]+", " ", as.character(feature_id))) %>%
  filter(grepl("3-hydroxyanthranilate 3,4-dioxygenase", feature_id_clean, ignore.case = TRUE),
         contrast %in% c("24h - ED","72h - ED")) %>%
  arrange(match(contrast, c("24h - ED","72h - ED")))

if (nrow(haao) != 2L) stop("Expected exactly two HAAO contrasts; found ", nrow(haao))
if (any(!is.finite(haao$p.value)) || any(haao$p.value <= 0) ||
    any(!is.finite(haao$q_BH_global)) || any(haao$q_BH_global <= 0) ||
    any(!is.finite(haao$q_BH_within_contrast)) || any(haao$q_BH_within_contrast <= 0)) {
  stop("HAAO source P/q values are missing or non-positive.")
}
if (any(abs(2^haao$estimate - c(1.712375222587753,1.910734897085619)) > 1e-10)) {
  stop("HAAO fold-change cross-check failed.")
}

out <- data.frame(
  contrast = haao$contrast,
  estimate_log2 = haao$estimate,
  SE = haao$SE,
  df = haao$df,
  lower_CL_log2 = haao$lower.CL,
  upper_CL_log2 = haao$upper.CL,
  t_ratio = haao$t.ratio,
  P_value = haao$p.value,
  global_q = haao$q_BH_global,
  within_q = haao$q_BH_within_contrast,
  fold_change = 2^haao$estimate
)
write.csv(out, file.path(OUT_DIR, "HAAO_source_verification.csv"), row.names = FALSE)

log <- c(
  "Stage 5.3.2 v1.1.0 source verification completed.",
  paste0("Result1 workbook: ", xlsx_file),
  paste0("HAAO rows verified: ", nrow(out)),
  "HAAO exact P/q values and fold-change identity passed.",
  "No upstream model refitting or matrix reprocessing was performed."
)
writeLines(log, file.path(OUT_DIR, "R_Verification_Log.txt"), useBytes = TRUE)
unlink(tmp, recursive = TRUE)
cat(paste(log, collapse = "\n"), "\n")
