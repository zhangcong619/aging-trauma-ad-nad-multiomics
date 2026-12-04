###############################################################################
# RESULT 6 | STAGE 6.6.3.2 v1.0.3
# Age-associated Cell-type and Immunometabolic Module Analysis
#
# ROOT-LEVEL EXECUTION:
# source("@AD8_ROOT@/Stage6_6_3_2_Age_Associated_Celltype_and_Immunometabolic_Module_Analysis_v1_0_3.R",
#        encoding = "UTF-8")
#
# DESIGN:
# A) GSE162806: reuses existing 4h sample-level cell-type score and proportion
#    exports. Donor is the inferential unit. n=10 (6 <55 y; 4 >=55 y).
#    Exploratory secondary analysis only; this is not independent validation.
# B) GSE11375: continuous-age analysis in 158 acute trauma patients aged 16-55.
#    Uses existing local GPL570 MAS5 series-matrix and annotation files (no GEO download).
#    Adjusts for sex and the two enrollment groups parsed from sample titles.
# C) Global pathway screen (Hallmark, Reactome, GO:BP) is performed before
#    targeted scoring of the frozen Result 4 59-gene / six-module map.
#
# RESTRICTIONS:
# - No H5AD/Seurat reprocessing and no pseudobulk re-extraction.
# - No cell-level inferential testing.
# - GSE162806 age findings are exploratory; all aged donors are male.
# - GSE11375 has no participants >55 y and is not an aged-vs-young validation.
# - GSE64711 is not re-modelled because its public patient/timepoint crosswalk
#   was not recovered in Stage 6.6.3.1.3.
###############################################################################

options(stringsAsFactors = FALSE, scipen = 999)
set.seed(20261125)

ROOT <- "@AD8_ROOT@"
R6 <- file.path(ROOT, "Result6_Aging_Associated_Modulation")
OUT <- file.path(
  R6,
  "Stage6_6_3_2_Age_Associated_Celltype_and_Immunometabolic_Module_Analysis_v1_0"
)

DIRS <- c(
  "00_logs", "00_cache",
  "01_GSE162806", "01_GSE162806/01_preflight",
  "01_GSE162806/02_celltype_score_age",
  "01_GSE162806/03_celltype_composition_age",
  "02_GSE11375", "02_GSE11375/01_preflight",
  "02_GSE11375/02_gene_age_association",
  "02_GSE11375/03_global_pathway_screen",
  "02_GSE11375/04_frozen59_module_projection",
  "03_cross_cohort", "04_figures", "05_reproducibility"
)
for (d in DIRS) {
  dir.create(file.path(OUT, d), recursive = TRUE, showWarnings = FALSE)
}

LOG <- file.path(OUT, "00_logs", "STAGE6_6_3_2_RUN_LOG.txt")
if (file.exists(LOG)) {
  LOG_BACKUP <- file.path(
    OUT, "00_logs",
    paste0("STAGE6_6_3_2_RUN_LOG_before_v1_0_3_",
           format(Sys.time(), "%Y%m%d_%H%M%S"), ".txt")
  )
  file.copy(LOG, LOG_BACKUP, overwrite = FALSE)
}
writeLines(character(0), LOG)

logg <- function(...) {
  s <- paste(
    format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
    paste0(..., collapse = ""),
    sep = " | "
  )
  message(s)
  cat(s, "\n", file = LOG, append = TRUE)
}
write_csv <- function(x, rel) {
  utils::write.csv(
    x, file.path(OUT, rel), row.names = FALSE, na = "",
    fileEncoding = "UTF-8"
  )
}
fail <- function(...) {
  msg <- paste0(..., collapse = "")
  logg("ERROR: ", msg)
  stop(msg, call. = FALSE)
}
read_csv_safe <- function(path) {
  if (!file.exists(path)) fail("Required input not found: ", path)
  utils::read.csv(
    path, check.names = FALSE, stringsAsFactors = FALSE,
    fileEncoding = "UTF-8-BOM"
  )
}
first_existing <- function(paths) {
  ok <- paths[file.exists(paths)]
  if (length(ok)) ok[1] else NA_character_
}
pick_col <- function(x, candidates, required = TRUE, label = "column") {
  hit <- candidates[candidates %in% names(x)]
  if (length(hit)) return(hit[1])
  if (required) fail("Could not identify required ", label, ". Tried: ",
                     paste(candidates, collapse = ", "),
                     ". Available: ", paste(names(x), collapse = ", "))
  NA_character_
}
norm_subject <- function(x) {
  z <- toupper(trimws(as.character(x)))
  m <- regmatches(z, regexpr("MM[0-9]+", z))
  m[m == ""] <- NA_character_
  m
}
is_4h <- function(x) {
  z <- tolower(gsub("[[:space:]]+", "", as.character(x)))
  n <- suppressWarnings(as.numeric(z))
  grepl("4h|4hr|4hour", z) | (!is.na(n) & n == 4)
}
perm_spearman_p <- function(x, y, B = 20000L) {
  ok <- is.finite(x) & is.finite(y)
  x <- x[ok]; y <- y[ok]
  if (length(x) < 5L || length(unique(x)) < 3L ||
      length(unique(y)) < 3L) return(NA_real_)
  obs <- suppressWarnings(stats::cor(x, y, method = "spearman"))
  if (!is.finite(obs)) return(NA_real_)
  pp <- replicate(B, {
    suppressWarnings(stats::cor(x, sample(y, length(y), replace = FALSE),
                                method = "spearman"))
  })
  (1 + sum(abs(pp) >= abs(obs), na.rm = TRUE)) / (B + 1)
}
safe_spearman <- function(x, y) {
  ok <- is.finite(x) & is.finite(y)
  if (sum(ok) < 5L || length(unique(x[ok])) < 3L ||
      length(unique(y[ok])) < 3L) return(NA_real_)
  suppressWarnings(stats::cor(x[ok], y[ok], method = "spearman"))
}
loo_rho_summary <- function(x, y, obs_rho) {
  n <- length(x)
  if (n < 6L || !is.finite(obs_rho)) {
    return(c(loo_min = NA_real_, loo_max = NA_real_,
             loo_same_sign = NA_real_))
  }
  rr <- vapply(seq_len(n), function(i) {
    safe_spearman(x[-i], y[-i])
  }, numeric(1))
  rr <- rr[is.finite(rr)]
  if (!length(rr)) {
    return(c(loo_min = NA_real_, loo_max = NA_real_,
             loo_same_sign = NA_real_))
  }
  c(
    loo_min = min(rr),
    loo_max = max(rr),
    loo_same_sign = mean(sign(rr) == sign(obs_rho))
  )
}
save_plot_all <- function(p, stem, width = 9, height = 5) {
  ggplot2::ggsave(
    file.path(OUT, "04_figures", paste0(stem, ".png")),
    p, width = width, height = height, dpi = 300, bg = "white"
  )
  ggplot2::ggsave(
    file.path(OUT, "04_figures", paste0(stem, ".pdf")),
    p, width = width, height = height, bg = "white"
  )
  ggplot2::ggsave(
    file.path(OUT, "04_figures", paste0(stem, ".tiff")),
    p, width = width, height = height, dpi = 600,
    compression = "lzw", bg = "white"
  )
}
hc3_age_effect <- function(y, design, coef_name = "age10") {
  ok <- is.finite(y) & apply(design, 1, function(z) all(is.finite(z)))
  y <- y[ok]
  X <- design[ok, , drop = FALSE]
  if (nrow(X) <= ncol(X) + 2L || qr(X)$rank < ncol(X)) {
    return(data.frame(
      estimate = NA_real_, se_HC3 = NA_real_, conf_low = NA_real_,
      conf_high = NA_real_, t_HC3 = NA_real_, p_HC3 = NA_real_,
      n = nrow(X), stringsAsFactors = FALSE
    ))
  }
  fit <- stats::lm.fit(X, y)
  beta <- fit$coefficients
  if (is.null(names(beta))) names(beta) <- colnames(X)
  if (!coef_name %in% names(beta)) {
    return(data.frame(
      estimate = NA_real_, se_HC3 = NA_real_, conf_low = NA_real_,
      conf_high = NA_real_, t_HC3 = NA_real_, p_HC3 = NA_real_,
      n = nrow(X), stringsAsFactors = FALSE
    ))
  }
  resid <- as.numeric(y - X %*% beta)
  qx <- qr(X)
  qmat <- qr.Q(qx)
  h <- rowSums(qmat^2)
  adj <- resid / pmax(1 - h, 1e-8)
  bread <- tryCatch(solve(crossprod(X)), error = function(e) NULL)
  if (is.null(bread)) {
    return(data.frame(
      estimate = NA_real_, se_HC3 = NA_real_, conf_low = NA_real_,
      conf_high = NA_real_, t_HC3 = NA_real_, p_HC3 = NA_real_,
      n = nrow(X), stringsAsFactors = FALSE
    ))
  }
  meat <- crossprod(X, X * (adj^2))
  V <- bread %*% meat %*% bread
  se <- sqrt(pmax(diag(V), 0))
  j <- match(coef_name, colnames(X))
  df <- nrow(X) - ncol(X)
  tval <- beta[j] / se[j]
  pval <- 2 * stats::pt(abs(tval), df = df, lower.tail = FALSE)
  crit <- stats::qt(0.975, df = df)
  data.frame(
    estimate = unname(beta[j]),
    se_HC3 = unname(se[j]),
    conf_low = unname(beta[j] - crit * se[j]),
    conf_high = unname(beta[j] + crit * se[j]),
    t_HC3 = unname(tval),
    p_HC3 = unname(pval),
    n = nrow(X),
    stringsAsFactors = FALSE
  )
}

logg("Stage 6.6.3.2 v1.0.3 started.")
logg("R: ", R.version.string)
logg("v1.0.3: retain the >=3 measurable-gene criterion per module; report ineligible modules without stopping. Local GEO and cached MSigDB only when available; reuse Branch A.")
logg("No H5AD/Seurat reprocessing and no pseudobulk re-extraction.")
logg("Primary design: GSE162806 donor-level 4h exploration + GSE11375 continuous-age analysis.")

# ------------------------------- PACKAGE GATE --------------------------------
required_packages <- c("limma", "msigdbr", "ggplot2")
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages)) {
  fail(
    "Missing required R packages: ", paste(missing_packages, collapse = ", "),
    ". Install limma with BiocManager and msigdbr/ggplot2 with install.packages(), ",
    "then rerun this script."
  )
}
suppressPackageStartupMessages({
  library(limma)
  library(ggplot2)
})

# ------------------------------- INPUT PATHS ---------------------------------
AUDIT312 <- file.path(
  R6, "Stage6_6_3_1_2_AgeField_Correction_and_DonorMapping_Audit_v1_0"
)
AUDIT313 <- file.path(
  R6,
  "Stage6_6_3_1_3_Public_Crosswalk_Recovery_and_Age_Analysis_Feasibility_v1_0_1"
)
SCORE_FILE <- file.path(
  R6, "GSE162806", "Result4_GSE162806_trauma_single_cell",
  "08_sample_level_celltype_score_summary.csv"
)
PROP_FILE <- file.path(
  R6, "GSE162806", "Result4_GSE162806_trauma_single_cell",
  "11_celltype_proportion_by_sample.csv"
)
DONOR_FILE <- first_existing(c(
  file.path(AUDIT313, "03_GSE162806",
            "01_GSE162806_PUBLIC_DONOR_AGE_CROSSWALK_CONFIRMED.csv"),
  file.path(AUDIT312, "03_GSE162806", "02_DONOR_AGE_MAPPING_REUSED.csv")
))
META113_FILE <- first_existing(c(
  file.path(AUDIT313, "02_GSE11375",
            "02_GSE11375_TRAUMA_SAMPLE_AGE_AUDIT.csv"),
  file.path(AUDIT312, "02_GSE11375",
            "01_GSE11375_SAMPLE_LEVEL_AGE_RECONSTRUCTION.csv")
))
MAP_FILE <- file.path(
  ROOT, "Stage5_4_CellType_CrossDisease_Convergence_v1_0",
  "00_frozen_inputs", "Result4_59Gene_Module_Map.csv"
)

for (f in c(SCORE_FILE, PROP_FILE, DONOR_FILE, META113_FILE, MAP_FILE)) {
  if (is.na(f) || !file.exists(f)) fail("Required input missing: ", f)
}
logg("GSE162806 score input: ", SCORE_FILE)
logg("GSE162806 proportion input: ", PROP_FILE)
logg("Donor age crosswalk: ", DONOR_FILE)
logg("GSE11375 age metadata: ", META113_FILE)
logg("Frozen Result4 module map: ", MAP_FILE)

# ============================================================================
# BRANCH A | GSE162806: DONOR-LEVEL 4h CELL-TYPE SCORE / COMPOSITION ANALYSIS
# ============================================================================
logg("Branch A started: GSE162806 existing 4h outputs.")

donor_raw <- read_csv_safe(DONOR_FILE)
donor_id_col <- pick_col(donor_raw, c("donor_id", "subject_id"), label = "donor ID")
donor_age_col <- pick_col(
  donor_raw, c("age_years_public", "age_years", "age"), label = "donor age"
)
donor_sex_col <- pick_col(
  donor_raw, c("sex_public", "sex"), required = FALSE, label = "donor sex"
)
donor <- data.frame(
  donor_id = norm_subject(donor_raw[[donor_id_col]]),
  age_years = suppressWarnings(as.numeric(donor_raw[[donor_age_col]])),
  sex = if (is.na(donor_sex_col)) NA_character_ else
    tolower(trimws(as.character(donor_raw[[donor_sex_col]]))),
  stringsAsFactors = FALSE
)
donor$age_group <- ifelse(
  donor$age_years < 55, "Young_under55", "Aged_55plus"
)
donor <- donor[!is.na(donor$donor_id), , drop = FALSE]
if (nrow(donor) != 10L || anyDuplicated(donor$donor_id) ||
    sum(donor$age_group == "Young_under55") != 6L ||
    sum(donor$age_group == "Aged_55plus") != 4L) {
  fail("GSE162806 donor age map does not match the frozen 10-donor / 6-young / 4-aged design.")
}
write_csv(donor, "01_GSE162806/01_preflight/01_CONFIRMED_DONOR_AGE_MAP_USED.csv")
sex_balance <- as.data.frame(table(donor$age_group, donor$sex), stringsAsFactors = FALSE)
write_csv(sex_balance, "01_GSE162806/01_preflight/02_AGE_BY_SEX_COUNTS.csv")
logg("GSE162806 donors=", nrow(donor),
     "; young=", sum(donor$age_group == "Young_under55"),
     "; aged=", sum(donor$age_group == "Aged_55plus"),
     "; aged donors all male=", all(donor$sex[donor$age_group == "Aged_55plus"] == "male"))

prepare_4h <- function(dat, label) {
  req <- c("subject_id", "timepoint", "condition", "celltype_broad")
  miss <- setdiff(req, names(dat))
  if (length(miss)) {
    fail(label, " missing required columns: ", paste(miss, collapse = ", "),
         ". Available columns: ", paste(names(dat), collapse = ", "))
  }
  dat$donor_id <- norm_subject(dat$subject_id)
  dat$timepoint_raw <- as.character(dat$timepoint)
  dat <- dat[dat$donor_id %in% donor$donor_id, , drop = FALSE]
  dat <- dat[is_4h(dat$timepoint_raw), , drop = FALSE]
  if (!nrow(dat)) fail(label, " contains no mapped 4h trauma donor rows.")
  dat$celltype_broad <- trimws(as.character(dat$celltype_broad))
  dat <- dat[!is.na(dat$celltype_broad) & nzchar(dat$celltype_broad), , drop = FALSE]
  present <- unique(dat$donor_id)
  missing_donors <- setdiff(donor$donor_id, present)
  if (length(missing_donors)) {
    fail(label, " does not contain all 10 donors at 4h. Missing: ",
         paste(missing_donors, collapse = ", "))
  }
  dat
}

score_assoc_cache <- file.path(
  OUT, "01_GSE162806/02_celltype_score_age/02_CELLTYPE_SCORE_AGE_ASSOCIATIONS.csv"
)
prop_assoc_cache <- file.path(
  OUT, "01_GSE162806/03_celltype_composition_age/03_CELLTYPE_COMPOSITION_AGE_ASSOCIATIONS.csv"
)
if (file.exists(score_assoc_cache) && file.exists(prop_assoc_cache)) {
  score_assoc <- read_csv_safe(score_assoc_cache)
  prop_assoc <- read_csv_safe(prop_assoc_cache)
  if (nrow(score_assoc) != 84L || nrow(prop_assoc) != 7L ||
      !all(c("score_name", "celltype", "spearman_rho_age") %in% names(score_assoc)) ||
      !all(c("celltype", "CLR_rho") %in% names(prop_assoc))) {
    fail("Branch A checkpoint differs from the reported 84 score / 7 composition tests; inspect existing CSVs. No automatic recomputation.")
  }
  logg("Branch A checkpoint found: reusing completed GSE162806 age-association tables.")
  logg("No donor-level score or composition analysis will be repeated.")
} else {
  fail("Completed Branch A checkpoint files are missing. Keep the v1.0 output folder and restore the two association CSVs; this continuation does not repeat Branch A.")
}

logg("Branch A completed. Score tests=", nrow(score_assoc),
     "; cell-type composition tests=", nrow(prop_assoc),
     "; all outputs are exploratory donor-level analyses.")

# ============================================================================
# BRANCH B | GSE11375: CONTINUOUS-AGE GLOBAL TRANSCRIPTOME / PATHWAY SCREEN
# ============================================================================
logg("Branch B started: GSE11375 continuous-age transcriptome analysis.")

meta113_raw <- read_csv_safe(META113_FILE)
gsm_col <- pick_col(meta113_raw, c("geo_accession", "gsm", "GSM"), label = "GSE11375 GSM")
title_col <- pick_col(meta113_raw, c("title", "sample_title"), label = "GSE11375 sample title")
age_col <- pick_col(meta113_raw, c("age_years", "age"), label = "GSE11375 age")
sex_col <- pick_col(meta113_raw, c("sex", "gender"), label = "GSE11375 sex")
group_col <- pick_col(
  meta113_raw, c("sample_group", "sample_class", "injury_group"),
  required = FALSE, label = "GSE11375 trauma/control group"
)
meta113_raw$geo_accession <- as.character(meta113_raw[[gsm_col]])
meta113_raw$title <- as.character(meta113_raw[[title_col]])
meta113_raw$age_years <- suppressWarnings(as.numeric(meta113_raw[[age_col]]))
meta113_raw$sex <- tolower(trimws(as.character(meta113_raw[[sex_col]])))
if (is.na(group_col)) {
  fail("GSE11375 metadata has no sample_group/sample_class field; cannot safely isolate trauma patients.")
}
meta113_raw$sample_group <- tolower(trimws(as.character(meta113_raw[[group_col]])))
meta113 <- meta113_raw[grepl("trauma|injury", meta113_raw$sample_group), , drop = FALSE]
meta113$group_code <- sub(
  "^group-([0-9]+).*", "\\1", meta113$title, ignore.case = TRUE
)
meta113$group_code[!grepl("^group-[0-9]+", meta113$title, ignore.case = TRUE)] <- NA_character_
meta113$sample_token <- sub("^.*-", "", meta113$title)
meta113$age10 <- (meta113$age_years - mean(meta113$age_years, na.rm = TRUE)) / 10

if (nrow(meta113) != 158L || anyDuplicated(meta113$geo_accession) ||
    anyNA(meta113$age_years) || min(meta113$age_years) != 16 ||
    max(meta113$age_years) != 55 || sum(meta113$age_years > 55) != 0L ||
    sum(meta113$age_years == 55) != 3L) {
  fail("GSE11375 trauma metadata no longer matches the frozen 158-patient, age 16-55 design.")
}
if (anyNA(meta113$group_code) || anyNA(meta113$sex)) {
  fail("GSE11375 group_code or sex is missing; inspect metadata before fitting.")
}
if (anyDuplicated(meta113$sample_token)) {
  fail("GSE11375 title-derived sample tokens are not unique; patient/sample independence requires review.")
}
write_csv(
  meta113[, c("geo_accession", "title", "sample_token", "age_years",
              "sex", "group_code", "sample_group")],
  "02_GSE11375/01_preflight/01_TRAUMA_SAMPLE_METADATA_USED.csv"
)
write_csv(
  as.data.frame(table(meta113$group_code, meta113$sex), stringsAsFactors = FALSE),
  "02_GSE11375/01_preflight/02_ENROLLMENT_GROUP_BY_SEX.csv"
)
logg("GSE11375 trauma samples=", nrow(meta113),
     "; age range=", min(meta113$age_years), "-", max(meta113$age_years),
     "; age==55=", sum(meta113$age_years == 55),
     "; age>55=", sum(meta113$age_years > 55),
     "; group levels=", paste(sort(unique(meta113$group_code)), collapse = ";"))

# Local-only GEO input; do not call getGEO or download.file.
LOCAL_GEO <- file.path(R6, "GSE11375")
GSE_MATRIX_FILE <- file.path(LOCAL_GEO, "GSE11375_series_matrix.txt.gz")
GPL_FILE <- file.path(LOCAL_GEO, "GPL570-55999.txt")
for (f in c(GSE_MATRIX_FILE, GPL_FILE)) {
  if (!file.exists(f)) fail("Missing local GEO input: ", f)
  logg("Local GEO input: ", f, "; bytes=", file.info(f)$size)
}
# The server Content-Length was reported in the previous download error.
if (file.info(GSE_MATRIX_FILE)$size != 31469351) {
  fail("Local series matrix size differs from the previously reported 31469351 bytes; inspect before analysis.")
}
read_geo_matrix_local <- function(path) {
  con <- gzfile(path, open = "rt")
  on.exit(close(con), add = TRUE)
  z <- withCallingHandlers(readLines(con, warn = FALSE),
      warning = function(w) stop(conditionMessage(w), call. = FALSE))
  beg <- which(trimws(z) == "!series_matrix_table_begin")
  end <- which(trimws(z) == "!series_matrix_table_end")
  if (length(beg) != 1L || length(end) != 1L || end <= beg + 1L)
    fail("Series matrix begin/end markers invalid or missing.")
  platform <- grep("^!Sample_platform_id\t", z[seq_len(beg - 1L)], value=TRUE)
  if (length(platform) != 1L) fail("Missing or ambiguous sample platform metadata.")
  pl <- gsub('"', '', strsplit(platform, "\t", fixed=TRUE)[[1]][-1], fixed=TRUE)
  if (length(pl) != 184L || any(pl != "GPL570")) fail("Unexpected platform metadata; expected 184 GPL570 samples.")
  tc <- textConnection(z[(beg+1L):(end-1L)])
  on.exit(close(tc), add=TRUE)
  tab <- utils::read.delim(tc,
      header=TRUE, check.names=FALSE, stringsAsFactors=FALSE, quote='"',
      comment.char="", fill=FALSE, na.strings=c("NA", "null", ""))
  if (nrow(tab) != 54675L || ncol(tab) != 185L || names(tab)[1] != "ID_REF")
    fail("Unexpected GPL570 matrix dimensions/header: ", nrow(tab), " x ", ncol(tab))
  ids <- as.character(tab[[1]])
  samples <- names(tab)[-1L]
  if (anyNA(ids) || anyDuplicated(ids) || anyDuplicated(samples) ||
      !all(grepl("^GSM[0-9]+$", samples))) fail("Invalid matrix probe IDs or GSM columns.")
  m <- as.matrix(tab[-1L]); suppressWarnings(storage.mode(m) <- "double")
  rownames(m) <- ids; colnames(m) <- samples
  m
}
emat_raw <- read_geo_matrix_local(GSE_MATRIX_FILE)
gsm_expr <- colnames(emat_raw)
logg("Local GSE11375 parsed: ", nrow(emat_raw), " probes x ", ncol(emat_raw), " samples; no GEO download.")
if (!all(meta113$geo_accession %in% gsm_expr)) fail("Some frozen trauma GSMs are absent from the local matrix.")
idx_meta <- match(gsm_expr, meta113_raw$geo_accession)
matched <- !is.na(idx_meta)
if (sum(matched) < 158L) {
  fail("Only ", sum(matched), " expression samples matched the GSE11375 metadata.")
}
meta_aligned <- meta113_raw[idx_meta[matched], , drop = FALSE]
emat_matched <- emat_raw[, matched, drop = FALSE]
meta_aligned$geo_accession <- as.character(meta_aligned[[gsm_col]])
trauma_keep <- grepl("trauma|injury", tolower(as.character(meta_aligned[[group_col]])))
emat_raw <- emat_matched[, trauma_keep, drop = FALSE]
meta_aligned <- meta_aligned[trauma_keep, , drop = FALSE]

# Explicitly align expression columns to the frozen 158-row trauma metadata order.
colnames(emat_raw) <- as.character(meta_aligned$geo_accession)
order_idx <- match(meta113$geo_accession, colnames(emat_raw))
if (anyNA(order_idx)) {
  fail("Could not align all 158 GSE11375 trauma GSMs to expression-matrix columns.")
}
emat_raw <- emat_raw[, order_idx, drop = FALSE]
meta_aligned <- meta_aligned[order_idx, , drop = FALSE]

if (ncol(emat_raw) != 158L ||
    !identical(as.character(meta_aligned$geo_accession), meta113$geo_accession)) {
  fail("Expression matrix did not resolve to the exact 158 trauma samples in the frozen metadata.")
}
if (any(!is.finite(emat_raw))) fail("Non-finite values detected in GSE11375 processed expression matrix.")
if (min(emat_raw, na.rm = TRUE) < 0) {
  fail("Unexpected negative values in GSE11375 MAS5 matrix; inspect scale before transformation.")
}
raw_q <- stats::quantile(
  as.numeric(emat_raw),
  probs = c(0, 0.01, 0.25, 0.5, 0.75, 0.99, 1),
  na.rm = TRUE, names = FALSE
)
if (raw_q[4] <= 20) {
  fail("GSE11375 GEO VALUE median is not on the expected positive MAS5 scale. ",
       "Do not auto-log-transform an unexpected matrix; inspect the GEO value scale.")
}
emat_log2 <- log2(emat_raw + 1)
log_q <- stats::quantile(
  as.numeric(emat_log2),
  probs = c(0, 0.01, 0.25, 0.5, 0.75, 0.99, 1),
  na.rm = TRUE, names = FALSE
)
write_csv(
  data.frame(
    quantile = c("min", "q01", "q25", "median", "q75", "q99", "max"),
    raw_MAS5 = raw_q,
    log2_MAS5_plus1 = log_q,
    transformation = "log2(VALUE_MAS5 + 1)",
    stringsAsFactors = FALSE
  ),
  "02_GSE11375/01_preflight/03_EXPRESSION_SCALE_AUDIT.csv"
)
logg("GSE11375 expression matrix: probes=", nrow(emat_log2),
     "; trauma samples=", ncol(emat_log2),
     "; transformation=log2(MAS5+1).")

# GPL570 annotation: use the public platform table and retain unambiguous
# one-symbol probes. For multi-probe genes, select the probe with the largest
# IQR across the 158 trauma arrays (predefined gene-level collapse rule).
# Parse the downloaded GEO annotation table; support comment/SOFT prefixes.
read_gpl_local <- function(path) {
  lines <- readLines(path, warn=FALSE)
  # GEO annotation files normally begin with #column descriptions followed by ID header.
  candidates <- grep('^("?ID"?)\t', lines, ignore.case=TRUE)
  if (length(candidates) != 1L) fail("Expected one ID header in GPL570 annotation; found ", length(candidates))
  h <- candidates[1L]
  e <- which(trimws(lines) == "!platform_table_end" & seq_along(lines) > h)
  last <- if (length(e)) e[1L]-1L else length(lines)
  use <- lines[h:last]
  use <- use[nzchar(trimws(use))]
  # Read only the probe and symbol fields. The rest of the annotation is not needed.
  header <- gsub('"', '', strsplit(use[1L], "\t", fixed=TRUE)[[1]], fixed=TRUE)
  norm <- tolower(gsub("[^a-zA-Z0-9]", "", header))
  id <- which(norm == "id")
  sym <- which(norm == "genesymbol")
  if (length(id) != 1L || length(sym) != 1L) fail("GPL570 annotation ID/Gene symbol columns ambiguous or missing: ", paste(header, collapse=" | "))
  # Preserve empty fields (including trailing ones) by appending a sentinel.
  fields <- strsplit(paste0(use[-1L], "\t__END__"), "\t", fixed=TRUE)
  valid <- lengths(fields) == length(header)+1L
  if (!all(valid)) fail("GPL570 annotation contains ", sum(!valid), " malformed rows; inspect file before mapping.")
  strip_quotes <- function(x) sub('^"(.*)"$', '\\1', x)
  out <- data.frame(ID=strip_quotes(vapply(fields, `[`, character(1), id)),
      `Gene symbol`=strip_quotes(vapply(fields, `[`, character(1), sym)), check.names=FALSE)
  if (anyNA(out$ID) || anyDuplicated(out$ID)) fail("Duplicate/missing GPL570 annotation probe IDs.")
  if (sum(out$ID %in% rownames(emat_log2)) < 50000L) fail("GPL570 annotation overlaps fewer than 50,000 matrix probes.")
  out
}
gpl_tbl <- read_gpl_local(GPL_FILE)
id_col <- "ID"
symbol_col <- "Gene symbol"
logg("Local GPL570 annotation parsed: ", nrow(gpl_tbl), " probe records.")
split_symbols <- function(x) {
  if (is.na(x) || !nzchar(trimws(as.character(x)))) return(character())
  z <- unlist(strsplit(toupper(as.character(x)), "///|;|\\||,", perl = TRUE))
  z <- trimws(z)
  z <- z[nzchar(z) & !z %in% c("---", "NA", "N/A")]
  unique(z)
}
sym_list <- lapply(gpl_tbl[[symbol_col]], split_symbols)
one_symbol <- vapply(sym_list, length, integer(1)) == 1L
ann <- data.frame(
  probe_id = as.character(gpl_tbl[[id_col]][one_symbol]),
  gene_symbol = vapply(sym_list[one_symbol], `[`, character(1), 1),
  stringsAsFactors = FALSE
)
ann <- ann[!duplicated(ann$probe_id), , drop = FALSE]
ann <- ann[ann$probe_id %in% rownames(emat_log2), , drop = FALSE]
if (nrow(ann) < 10000L) {
  fail("Only ", nrow(ann), " unambiguous GPL570 probes mapped; expected at least 10,000.")
}
probe_iqr <- apply(emat_log2[ann$probe_id, , drop = FALSE], 1, stats::IQR, na.rm = TRUE)
ann$probe_IQR <- as.numeric(probe_iqr[ann$probe_id])
ann <- ann[order(ann$gene_symbol, -ann$probe_IQR), , drop = FALSE]
gene_map <- ann[!duplicated(ann$gene_symbol), c("probe_id", "gene_symbol", "probe_IQR"),
                drop = FALSE]
gene_expr <- emat_log2[gene_map$probe_id, , drop = FALSE]
rownames(gene_expr) <- gene_map$gene_symbol
if (anyDuplicated(rownames(gene_expr)) || nrow(gene_expr) < 10000L) {
  fail("Gene-level expression matrix failed uniqueness/coverage checks.")
}
write_csv(
  data.frame(
    n_probes_raw = nrow(emat_log2),
    n_unambiguous_probes = nrow(ann),
    n_unique_genes = nrow(gene_expr),
    multi_probe_genes_collapsed = sum(table(ann$gene_symbol) > 1L),
    collapse_rule = "Highest probe IQR across 158 trauma arrays",
    stringsAsFactors = FALSE
  ),
  "02_GSE11375/01_preflight/04_PROBE_TO_GENE_COLLAPSE_AUDIT.csv"
)
write_csv(gene_map, "02_GSE11375/01_preflight/05_GPL570_GENE_LEVEL_PROBE_MAP.csv")

# Primary model: age per 10 years, adjusted for sex and the two enrollment
# groups encoded in the GEO titles. This is a continuous-age analysis only.
meta_model <- data.frame(
  gsm = meta113$geo_accession,
  age_years = meta113$age_years,
  age10 = meta113$age10,
  sex = factor(meta113$sex),
  group_code = factor(meta113$group_code),
  stringsAsFactors = FALSE
)
design <- stats::model.matrix(~ age10 + sex + group_code, data = meta_model)
if (qr(design)$rank < ncol(design)) {
  fail("GSE11375 age/sex/enrollment-group design matrix is rank deficient.")
}
contrast_age <- rep(0, ncol(design))
names(contrast_age) <- colnames(design)
contrast_age["age10"] <- 1
fit <- limma::lmFit(gene_expr, design)
fit <- limma::eBayes(fit, trend = TRUE, robust = TRUE)
gene_tab <- limma::topTable(
  fit, coef = "age10", number = Inf, sort.by = "P", adjust.method = "BH"
)
gene_tab$gene_symbol <- rownames(gene_tab)
gene_tab <- gene_tab[, c("gene_symbol", setdiff(names(gene_tab), "gene_symbol"))]
write_csv(
  gene_tab,
  "02_GSE11375/02_gene_age_association/01_GENOME_WIDE_AGE_ASSOCIATIONS_ADJUSTED.csv"
)

# Age-only sensitivity model.
design_age_only <- stats::model.matrix(~ age10, data = meta_model)
fit_age_only <- limma::lmFit(gene_expr, design_age_only)
fit_age_only <- limma::eBayes(fit_age_only, trend = TRUE, robust = TRUE)
gene_tab_age_only <- limma::topTable(
  fit_age_only, coef = "age10", number = Inf, sort.by = "P",
  adjust.method = "BH"
)
gene_tab_age_only$gene_symbol <- rownames(gene_tab_age_only)
gene_tab_age_only <- gene_tab_age_only[
  , c("gene_symbol", setdiff(names(gene_tab_age_only), "gene_symbol"))
]
write_csv(
  gene_tab_age_only,
  "02_GSE11375/02_gene_age_association/02_GENOME_WIDE_AGE_ASSOCIATIONS_AGE_ONLY_SENSITIVITY.csv"
)
write_csv(
  data.frame(
    model = c("Primary_adjusted", "Age_only_sensitivity"),
    formula = c(
      paste(deparse(stats::as.formula("~ age10 + sex + group_code")), collapse = ""),
      "~ age10"
    ),
    n_samples = ncol(gene_expr),
    age_range = paste(range(meta113$age_years), collapse = "-"),
    age_unit = "Per 10-year increase",
    stringsAsFactors = FALSE
  ),
  "02_GSE11375/02_gene_age_association/03_MODEL_SPECIFICATION.csv"
)

# --------------------------- GLOBAL PATHWAY SCREEN ---------------------------
# The screen is performed across all selected gene sets before targeted
# Result 4 / NAD-associated modules are inspected.
get_msig_collection <- function(collection, subcollection = NULL) {
  fml <- names(formals(msigdbr::msigdbr))
  args <- list(species = "Homo sapiens")
  if ("collection" %in% fml) {
    args$collection <- collection
  } else if ("category" %in% fml) {
    args$category <- collection
  } else {
    stop("Unsupported msigdbr API: collection/category argument not found.")
  }
  if (!is.null(subcollection)) {
    if ("subcollection" %in% fml) {
      args$subcollection <- subcollection
    } else if ("subcategory" %in% fml) {
      args$subcategory <- subcollection
    } else {
      stop("Unsupported msigdbr API: subcollection/subcategory argument not found.")
    }
  }
  do.call(msigdbr::msigdbr, args)
}
msig_specs <- list(
  list(collection = "H", subcollection = NULL, label = "Hallmark"),
  list(collection = "C2", subcollection = "CP:REACTOME", label = "Reactome"),
  list(collection = "C5", subcollection = "GO:BP", label = "GO_BP")
)
msig_parts <- list()
msig_status <- list()
for (sp in msig_specs) {
  msig_cache <- file.path(OUT, "00_cache", paste0("MSigDB_", sp$label, ".rds"))
  obj <- tryCatch(
    if (file.exists(msig_cache)) readRDS(msig_cache) else {
      z <- get_msig_collection(sp$collection, sp$subcollection)
      if (nrow(z) && all(c("gs_name", "gene_symbol") %in% names(z))) saveRDS(z, msig_cache)
      z
    },
    error = function(e) {
      logg("WARNING: MSigDB collection ", sp$label, " unavailable: ",
           conditionMessage(e))
      NULL
    }
  )
  if (!is.null(obj) && all(c("gs_name", "gene_symbol") %in% names(obj))) {
    obj$pathway_id <- paste(sp$label, as.character(obj$gs_name), sep = "::")
    obj$collection_label <- sp$label
    obj$gene_symbol <- toupper(trimws(as.character(obj$gene_symbol)))
    msig_parts[[sp$label]] <- obj[, c("pathway_id", "collection_label", "gene_symbol")]
    msig_status[[sp$label]] <- data.frame(
      collection = sp$label, retrieved = TRUE, n_rows = nrow(obj),
      status = "RETRIEVED", stringsAsFactors = FALSE
    )
  } else {
    msig_status[[sp$label]] <- data.frame(
      collection = sp$label, retrieved = FALSE, n_rows = 0L,
      status = "NOT_RETRIEVED", stringsAsFactors = FALSE
    )
  }
}
msig_status_df <- do.call(rbind, msig_status)
write_csv(msig_status_df, "02_GSE11375/03_global_pathway_screen/01_MSIGDB_COLLECTION_READINESS.csv")
collections_used <- paste(msig_status_df$collection[msig_status_df$retrieved], collapse = "; ")
if (!all(msig_status_df$retrieved)) fail("One or more of the three previously retrieved MSigDB collections are unavailable; do not silently change the global pathway test family.")
logg("Global pathway collections retrieved: ", collections_used)
msig_all <- do.call(rbind, msig_parts)
msig_all <- unique(msig_all)
gene_sets <- split(msig_all$gene_symbol, msig_all$pathway_id)
gene_sets <- lapply(gene_sets, unique)
gene_sets <- gene_sets[lengths(gene_sets) >= 10L & lengths(gene_sets) <= 500L]
gene_sets <- lapply(gene_sets, function(g) intersect(g, rownames(gene_expr)))
gene_sets <- gene_sets[lengths(gene_sets) >= 10L]
if (length(gene_sets) < 10L) fail("Fewer than 10 MSigDB gene sets mapped to the GSE11375 gene universe.")
gene_set_index <- lapply(gene_sets, function(g) match(g, rownames(gene_expr)))
gene_set_index <- lapply(gene_set_index, function(i) unique(i[!is.na(i)]))
cam <- limma::camera(
  y = gene_expr,
  index = gene_set_index,
  design = design,
  contrast = contrast_age,
  inter.gene.cor = 0.01
)
cam$pathway_id <- rownames(cam)
cam$collection <- sub("::.*$", "", cam$pathway_id)
cam$q_BH_global <- p.adjust(cam$PValue, method = "BH")
cam <- cam[order(cam$q_BH_global, cam$PValue), , drop = FALSE]
write_csv(
  cam,
  "02_GSE11375/03_global_pathway_screen/02_GLOBAL_HALLMARK_REACTOME_GOBP_CAMERA_RESULTS.csv"
)
top_path <- head(cam, 40)
write_csv(
  top_path,
  "02_GSE11375/03_global_pathway_screen/03_TOP40_GLOBAL_PATHWAYS.csv"
)

p3 <- ggplot2::ggplot(
  top_path,
  ggplot2::aes(x = -log10(pmax(PValue, 1e-300)),
               y = reorder(pathway_id, -log10(pmax(PValue, 1e-300))),
               color = Direction)
) +
  ggplot2::geom_point(size = 2.3) +
  ggplot2::geom_vline(xintercept = -log10(0.05), linetype = 2, color = "grey60") +
  ggplot2::labs(
    x = expression(-log[10](P)),
    y = NULL,
    color = "Direction",
    title = "GSE11375: global age-associated pathway screen",
    subtitle = paste0(collections_used, "; camera; BH across the combined pathway family")
  ) +
  ggplot2::theme_classic(base_size = 9) +
  ggplot2::theme(axis.text.y = ggplot2::element_text(size = 7))
save_plot_all(p3, "Figure6_6_3_2C_GSE11375_GlobalPathway_Age", 11, 9)

# ---------------------- FROZEN RESULT 4 SIX-MODULE PROJECTION ----------------
module_map_raw <- read_csv_safe(MAP_FILE)
map_gene_col <- pick_col(module_map_raw, c("gene_symbol"), label = "frozen 59-gene symbol")
map_module_col <- pick_col(
  module_map_raw, c("module_short", "module"), label = "frozen 59-gene module"
)
module_map <- data.frame(
  gene_symbol = toupper(trimws(as.character(module_map_raw[[map_gene_col]]))),
  module = trimws(as.character(module_map_raw[[map_module_col]])),
  stringsAsFactors = FALSE
)
module_map <- unique(module_map[
  !is.na(module_map$gene_symbol) & nzchar(module_map$gene_symbol) &
    !is.na(module_map$module) & nzchar(module_map$module),
  , drop = FALSE
])
if (nrow(module_map) != 59L || length(unique(module_map$gene_symbol)) != 59L ||
    length(unique(module_map$module)) != 6L) {
  fail("Frozen Result4 map must contain exactly 59 unique genes across six modules.")
}
# Explicit coverage audit: distinguish missing annotation, ambiguous-only probes,
# unambiguous probes absent from expression, and selected zero-variance genes.
# No aliases, substitute genes, or outcome-dependent probe selection are allowed.
module_map$mapped_to_GSE11375 <- module_map$gene_symbol %in% rownames(gene_expr)
module_map$selected_probe_id <- gene_map$probe_id[match(module_map$gene_symbol, gene_map$gene_symbol)]
module_map$n_platform_probes_any <- vapply(module_map$gene_symbol, function(g) {
  as.integer(sum(vapply(sym_list, function(x) g %in% x, logical(1))))
}, integer(1))
module_map$n_platform_probes_unambiguous <- vapply(module_map$gene_symbol, function(g) {
  as.integer(sum(vapply(sym_list, function(x) length(x) == 1L && identical(x, g), logical(1))))
}, integer(1))
# Compute variation on the same gene-level expression used in the global models.
gene_sd <- apply(gene_expr, 1, stats::sd, na.rm = TRUE)
module_map$selected_gene_sd <- unname(gene_sd[match(module_map$gene_symbol, names(gene_sd))])
module_map$scoreable <- module_map$mapped_to_GSE11375 &
  is.finite(module_map$selected_gene_sd) & module_map$selected_gene_sd > 0
module_map$coverage_status <- ifelse(module_map$scoreable, "SCOREABLE",
  ifelse(module_map$mapped_to_GSE11375, "SELECTED_GENE_ZERO_OR_NONFINITE_VARIANCE",
  ifelse(module_map$n_platform_probes_any == 0L, "NO_EXACT_PLATFORM_SYMBOL",
  ifelse(module_map$n_platform_probes_unambiguous == 0L, "AMBIGUOUS_PROBES_ONLY",
         "UNAMBIGUOUS_PROBES_NOT_RETAINED_IN_EXPRESSION"))))
write_csv(module_map, "02_GSE11375/04_frozen59_module_projection/01_FROZEN59_GENE_COVERAGE.csv")

# Retain the original >=3 scoreable-gene rule. Do not change gene membership.
# A small frozen module (<3 genes) cannot satisfy this rule even if fully mapped.
# Partial coverage >=3 is a measured-subset score, never a full-module score.
gene_keep <- is.finite(gene_sd) & gene_sd > 0
scoreable_targets <- intersect(module_map$gene_symbol[module_map$scoreable], rownames(gene_expr)[gene_keep])
gene_z <- gene_expr[scoreable_targets, , drop = FALSE]
if (nrow(gene_z)) gene_z <- t(scale(t(gene_z)))
modules <- sort(unique(module_map$module))
module_scores <- matrix(NA_real_, nrow=length(modules), ncol=ncol(gene_expr),
  dimnames=list(modules, colnames(gene_expr)))
module_coverage <- lapply(modules, function(m) {
  g <- module_map[module_map$module == m, , drop=FALSE]
  use <- g$gene_symbol[g$scoreable]
  n <- length(use)
  eligible <- n >= 3L
  status <- if (eligible) {
    if (n == nrow(g)) "ELIGIBLE_FULL_COVERAGE" else "ELIGIBLE_MEASURED_SUBSET"
  } else if (nrow(g) < 3L) "INELIGIBLE_FROZEN_MODULE_SIZE_LT3" else "INELIGIBLE_SCOREABLE_GENES_LT3"
  data.frame(module=m, n_genes_frozen=nrow(g), n_genes_mapped=sum(g$mapped_to_GSE11375),
    n_genes_measured=n, measured_gene_fraction=n/nrow(g),
    eligible_for_module_model=eligible, coverage_status=status,
    scoreable_genes=paste(use, collapse=";"),
    unscoreable_genes=paste(g$gene_symbol[!g$scoreable], collapse=";"),
    stringsAsFactors=FALSE)
})
module_coverage_df <- do.call(rbind, module_coverage)
for (i in seq_len(nrow(module_coverage_df))) {
  m <- module_coverage_df$module[i]
  use <- module_map$gene_symbol[module_map$module == m & module_map$scoreable]
  if (module_coverage_df$eligible_for_module_model[i]) {
    module_scores[m, ] <- colMeans(gene_z[use, , drop=FALSE])
  }
  logg("Frozen module ", m, ": ", length(use), "/", module_coverage_df$n_genes_frozen[i],
       " scoreable; ", module_coverage_df$coverage_status[i])
}
write_csv(module_coverage_df, "02_GSE11375/04_frozen59_module_projection/02_FROZEN59_MODULE_COVERAGE.csv")

# Keep every planned module in the result table, including non-estimable tests.
# BH uses the original planned family of six modules, including ineligible rows.
module_results <- lapply(seq_along(modules), function(i) {
  m <- modules[i]
  g <- module_coverage_df[i, , drop=FALSE]
  y <- as.numeric(module_scores[m, ])
  status <- g$coverage_status
  h <- data.frame(estimate=NA_real_, se_HC3=NA_real_, conf_low=NA_real_,
    conf_high=NA_real_, t_HC3=NA_real_, p_HC3=NA_real_, n=0L)
  if (g$eligible_for_module_model) {
    if (all(is.finite(y)) && is.finite(sd(y)) && sd(y)>0) {
      h <- hc3_age_effect(y, design, "age10")
      if (!all(is.finite(c(h$estimate,h$se_HC3,h$conf_low,h$conf_high,h$t_HC3,h$p_HC3))) || h$se_HC3<=0) {
        h[1, c("estimate","se_HC3","conf_low","conf_high","t_HC3","p_HC3")] <- NA_real_
        status <- "NOT_ESTIMABLE_HC3"
      }
    } else {
      status <- "NOT_ESTIMABLE_SCORE_VARIANCE_OR_NONFINITE"
    }
  }
  data.frame(module=m, n_genes_frozen=g$n_genes_frozen,
    n_genes_measured=g$n_genes_measured, measured_gene_fraction=g$measured_gene_fraction,
    coverage_status=g$coverage_status, model_status=status,
    score_definition="Mean within-gene Z score across scoreable frozen module genes",
    age_effect_per_10y=h$estimate, HC3_SE=h$se_HC3, CI95_low=h$conf_low,
    CI95_high=h$conf_high, t_HC3=h$t_HC3, P_HC3=h$p_HC3, n_samples=h$n,
    inference_status=if (is.finite(h$p_HC3)) "CONTINUOUS_AGE_ASSOCIATION_WITHIN_16_55Y_RANGE" else "NOT_TESTED_OR_NOT_ESTIMABLE",
    stringsAsFactors=FALSE)
})
module_results <- do.call(rbind, module_results)
module_results$q_BH_six_modules <- p.adjust(module_results$P_HC3, method="BH", n=6L)
write_csv(module_results, "02_GSE11375/04_frozen59_module_projection/03_FROZEN59_MODULE_AGE_ASSOCIATIONS.csv")

# Retain all 59 gene identities, even for non-estimable modules. Join in the
# original frozen order without introducing NA-key rows or replacing genes.
stopifnot(!anyDuplicated(gene_tab$gene_symbol))
idx <- match(module_map$gene_symbol, gene_tab$gene_symbol)
extra <- gene_tab[idx, setdiff(names(gene_tab), "gene_symbol"), drop=FALSE]
rownames(extra) <- NULL
rownames(module_map) <- NULL
target_gene_results <- cbind(module_map, extra)
target_gene_results$gene_test_status <- ifelse(!target_gene_results$mapped_to_GSE11375,
  "NOT_MAPPED", ifelse(!target_gene_results$scoreable, "ZERO_OR_NONFINITE_VARIANCE_REVIEW",
    ifelse(is.finite(target_gene_results$P.Value), "GENOME_WIDE_MODEL_ESTIMABLE", "NOT_ESTIMABLE")))
# Keep genome-wide BH from limma; no new selective gene-level significance claims.
stopifnot(nrow(target_gene_results)==59L)
write_csv(target_gene_results, "02_GSE11375/04_frozen59_module_projection/04_FROZEN59_GENE_AGE_ASSOCIATIONS.csv")

module_score_long <- do.call(rbind, lapply(seq_len(nrow(module_scores)), function(i) {
  data.frame(module=rownames(module_scores)[i], gsm=colnames(module_scores),
    score=as.numeric(module_scores[i, ]), coverage_status=module_coverage_df$coverage_status[i],
    stringsAsFactors=FALSE)
}))
module_score_long <- merge(module_score_long, meta_model, by="gsm", all.x=TRUE, sort=FALSE)
write_csv(module_score_long, "02_GSE11375/04_frozen59_module_projection/05_FROZEN59_MODULE_SAMPLE_SCORES.csv")

# Make all six modules visible, including NA rows; no placeholder numeric effect
# is assigned to an ineligible module. A text annotation shows coverage status.
plot_data <- module_results
plot_data$label <- paste0(plot_data$module, " (", plot_data$n_genes_measured, "/", plot_data$n_genes_frozen, ")")
plot_data$label <- factor(plot_data$label, levels=rev(plot_data$label))
est_plot <- plot_data[is.finite(plot_data$P_HC3), , drop=FALSE]
na_plot <- plot_data[!is.finite(plot_data$P_HC3), , drop=FALSE]
p4 <- ggplot2::ggplot(plot_data, ggplot2::aes(y=label)) +
  ggplot2::geom_vline(xintercept=0, linetype=2, color="grey55") +
  ggplot2::geom_errorbarh(data=est_plot, ggplot2::aes(x=age_effect_per_10y, xmin=CI95_low, xmax=CI95_high), height=0.18, linewidth=0.55) +
  ggplot2::geom_point(data=est_plot, ggplot2::aes(x=age_effect_per_10y), size=2.8, color="#315F78") +
  ggplot2::geom_text(data=na_plot, ggplot2::aes(x=0, label="Not estimable"), color="grey40", size=3.4) +
  ggplot2::scale_y_discrete(drop=FALSE) +
  ggplot2::labs(x="Module-score change per 10-year increase in age (HC3 95% CI)", y=NULL,
    subtitle="Scoreable/frozen genes in parentheses; age range 16–55 years") +
  ggplot2::theme_classic(base_size=11)
save_plot_all(p4, "Figure6_6_3_2D_GSE11375_Frozen59_Module_Age", 9, 5)
n_modules_estimable <- sum(is.finite(module_results$P_HC3))
logg("Frozen module projection: ", n_modules_estimable, "/6 estimable; ", sum(module_map$scoreable), "/59 scoreable genes. All six module rows retained.")

# ----------------------------- CROSS-COHORT GATE -----------------------------
cross_note <- c(
  "GSE162806 and GSE11375 were analysed separately; raw expression values were not pooled.",
  "GSE162806 is a previously used trauma-discovery cohort and its age analysis is a secondary exploratory reanalysis.",
  "GSE162806 existing cell-type score/proportion exports cover 4h only and contain 10 donors.",
  "GSE11375 is an independent acute trauma cohort with 158 patients aged 16-55 years; it cannot validate an >=55-year trauma phenotype.",
  "Cross-cohort concordance is interpreted only at the level of shared biological direction or matched frozen module labels where available.",
  "No age-related result is interpreted as causal, as a direct NAD+ concentration/flux measurement, or as proof of an age-by-disease interaction."
)
writeLines(cross_note, file.path(OUT, "03_cross_cohort", "CROSS_COHORT_INTERPRETATION_RULES.txt"))

# ------------------------------- FINAL SUMMARY -------------------------------
summary_rows <- data.frame(
  analysis = c(
    "GSE162806 donor-level score-age associations",
    "GSE162806 cell-type composition-age associations",
    "GSE11375 genome-wide continuous-age association",
    "GSE11375 global Hallmark/Reactome/GO:BP pathway screen",
    "GSE11375 frozen Result4 59-gene/six-module projection"
  ),
  n_tests = c(
    nrow(score_assoc),
    nrow(prop_assoc),
    nrow(gene_tab),
    nrow(cam),
    n_modules_estimable
  ),
  primary_unit = c(
    "Donor",
    "Donor",
    "Trauma patient/sample",
    "Gene set",
    "Trauma patient/sample"
  ),
  inferential_scope = c(
    "Exploratory; n=10; 4h only",
    "Exploratory compositional analysis; n=10; 4h only",
    "Continuous age 16-55 years; n=158",
    "Global selected gene-set family; BH across combined sets",
    "Targeted frozen modules after global screen; estimable tests only; planned family=6"
  ),
  stringsAsFactors = FALSE
)
write_csv(summary_rows, "03_cross_cohort/01_STAGE6_6_3_2_ANALYSIS_SUMMARY.csv")

report <- c(
  "STAGE 6.6.3.2 — AGE-ASSOCIATED CELL-TYPE AND IMMUNOMETABOLIC MODULE ANALYSIS",
  paste0("Completed: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  "",
  "GSE162806",
  paste0("Donors: ", nrow(donor), " (young=", sum(donor$age_group == "Young_under55"),
         "; aged=", sum(donor$age_group == "Aged_55plus"), ")."),
  "Existing sample-level exports were restricted to 4h and aggregated to one donor-level value per cell type/score.",
  paste0("Score-celltype associations: ", nrow(score_assoc), "."),
  paste0("Cell-type composition associations: ", nrow(prop_assoc), "."),
  "Continuous-age Spearman associations and male-only sensitivity were used; no multivariable sex-adjusted model was fitted because all aged donors were male.",
  "GSE162806 is a previously used trauma-discovery cohort; all age analyses are exploratory secondary analyses, not independent validation.",
  "",
  "GSE11375",
  paste0("Trauma patients: ", nrow(meta113), "; age range: ",
         min(meta113$age_years), "-", max(meta113$age_years), " years."),
  "The cohort contains no participants older than 55 years; age was modelled continuously, not as an aged-versus-young contrast.",
  "GSE11375 is bulk whole-blood leukocyte expression; age-associated signals cannot be localized to a specific cell type and may partly reflect leukocyte-composition shifts.",
  "GEO processed MAS5 values were log2-transformed as log2(VALUE+1).",
  "Primary gene model adjusted for sex and enrollment group parsed from GEO sample titles.",
  paste0("Mapped unique genes: ", nrow(gene_expr), "."),
  paste0("Global pathways screened: ", nrow(cam), "."),
  paste0("Frozen Result4 modules: ", n_modules_estimable, "/6 estimable; ", sum(module_map$scoreable), "/59 scoreable genes."),
  "The >=3 scoreable-gene requirement is unchanged; ineligible and non-estimable modules retain NA results. BH family size=6.",
  "Partial coverage scores represent measured subsets, not complete modules. No alias rescue or gene substitution was performed.",
  paste(capture.output(print(module_coverage_df[, c("module", "n_genes_frozen", "n_genes_measured", "coverage_status")], row.names=FALSE)), collapse="\n"),
  "",
  "INTERPRETATION",
  paste0("Global pathway screening collections: ", collections_used, "; targeted frozen Result4 modules were inspected afterwards."),
  "Transcriptomic module scores are molecular-state proxies and do not measure NAD+ concentration, NAD+/NADH ratio, enzyme activity or metabolic flux.",
  "GSE162806 donor n=10 and sex imbalance preclude confirmatory inference.",
  "GSE11375 provides continuous-age evidence only within ages 16-55 and cannot establish an older-adult trauma phenotype.",
  "No H5AD/Seurat reprocessing, pseudobulk re-extraction, cell-level inference, or GSE64711 patient-level model was performed."
)
writeLines(report, file.path(OUT, "03_cross_cohort", "STAGE6_6_3_2_FINAL_REPORT.txt"))

# Reproducibility manifest.
input_files <- c(SCORE_FILE, PROP_FILE, DONOR_FILE, META113_FILE, MAP_FILE, GSE_MATRIX_FILE, GPL_FILE, score_assoc_cache, prop_assoc_cache)
write_csv(
  data.frame(
    file = basename(input_files),
    path = input_files,
    bytes = file.info(input_files)$size,
    md5 = unname(tools::md5sum(input_files)),
    stringsAsFactors = FALSE
  ),
  "05_reproducibility/01_INPUT_FILE_MD5_MANIFEST.csv"
)
capture.output(utils::sessionInfo(), file = file.path(OUT, "00_logs", "SESSION_INFO.txt"))
logg("Stage 6.6.3.2 v1.0.3 completed.")
logg("Output directory: ", OUT)
logg("Final report: ", file.path(OUT, "03_cross_cohort", "STAGE6_6_3_2_FINAL_REPORT.txt"))
