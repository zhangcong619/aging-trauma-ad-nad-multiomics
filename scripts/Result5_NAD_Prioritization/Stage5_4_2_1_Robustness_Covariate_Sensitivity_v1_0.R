###############################################################################
# Stage 5.4.2.1 v1.0 | Robustness, Covariate Sensitivity and Independent
# Validation of NAD+-Related Cell-type Signatures
#
# Input: frozen Stage 5.4.2 v1.0.5 full raw-count matrix + metadata
# Root:  @AD8_ROOT@
# Run:   source("@AD8_ROOT@/Stage5_4_2_1_Robustness_Covariate_Sensitivity_v1_0.R",
#                encoding="UTF-8")
#
# This script DOES NOT:
#   - download or re-parse GEO files;
#   - refit or modify Result 4 / SEA-AD models;
#   - change the frozen 59-gene module map.
#
# Statistical design:
#   1) Donor-level edgeR robust quasi-likelihood (QL) models within each
#      sorted-cell class, with diagnosis + PMI as the primary model.
#   2) Complete-case / censored-age / sex / APOE4-negative sensitivity models.
#   3) Endothelial leave-one-donor-out influence analysis for the frozen 59 genes.
#   4) Donor-blocked limma-voom disease-effect interaction across cell classes.
#   5) Exploratory sorted-cell identity-marker panel check; NOT a purity assay.
###############################################################################

options(stringsAsFactors = FALSE, timeout = max(600, getOption("timeout")))

ROOT <- "@AD8_ROOT@"
INPUT_DIR <- file.path(ROOT, "Stage5_4_2_Independent_AD_Celltype_Validation_v1_0_5")
OUT <- file.path(ROOT, "Stage5_4_2_1_Robustness_Covariate_Sensitivity_v1_0")
D <- file.path(OUT, c(
  "00_QC", "01_robust_baseline", "02_covariate_sensitivity",
  "03_donor_influence", "04_cross_celltype", "05_cell_identity",
  "06_figures", "07_logs", "08_reports"
))
names(D) <- c("qc", "robust", "sensitivity", "influence",
              "cross", "identity", "figures", "logs", "reports")
for (dd in c(OUT, D)) dir.create(dd, recursive = TRUE, showWarnings = FALSE)

LOG <- file.path(D["logs"], "STAGE5_4_2_1_EXECUTION_LOG.txt")
logg <- function(...) {
  ss <- paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
               " | ", paste0(..., collapse = ""))
  cat(ss, "\n")
  cat(ss, "\n", file = LOG, append = TRUE)
}
write_csv <- function(x, f) {
  utils::write.csv(x, file = f, row.names = FALSE, na = "")
}
fail <- function(...) {
  logg("ERROR: ", ...)
  stop(paste0(..., collapse = ""), call. = FALSE)
}
safe_num <- function(x) suppressWarnings(as.numeric(as.character(x)))

logg("Stage 5.4.2.1 v1.0 started. ROOT=", ROOT)
logg("Input folder: ", INPUT_DIR)
logg("No GEO download/parser run. No Result4/SEA-AD refit.")

if (!requireNamespace("edgeR", quietly = TRUE))
  fail("Package edgeR is required. Install with BiocManager::install('edgeR').")
if (!requireNamespace("limma", quietly = TRUE))
  fail("Package limma is required. Install with BiocManager::install('limma').")

RDS_FILE <- file.path(INPUT_DIR, "01_processed",
                      "GSE125050_FULL_RAW_COUNTS_WITH_METADATA.rds")
MAP_AUDIT_FILE <- file.path(INPUT_DIR, "00_QC",
                           "05_FROZEN_59GENE_ENTREZ_MAPPING_AUDIT.csv")
BASELINE_FILE <- file.path(INPUT_DIR, "03_validation",
                           "01_FROZEN_59GENE_INDEPENDENT_AD_CONTROL_EFFECTS.csv")
FROZEN_MAP_FILE <- file.path(ROOT, "Stage5_4_CellType_CrossDisease_Convergence_v1_0",
                             "00_frozen_inputs", "Result4_59Gene_Module_Map.csv")

if (!file.exists(RDS_FILE)) fail("Missing Stage 5.4.2 v1.0.5 RDS: ", RDS_FILE)
if (!file.exists(MAP_AUDIT_FILE)) fail("Missing frozen 59-gene mapping audit: ", MAP_AUDIT_FILE)

# ---------------------------------------------------------------------------
# 1. Load and validate the exact frozen Stage 5.4.2 input.
# ---------------------------------------------------------------------------
obj <- readRDS(RDS_FILE)
if (!is.list(obj) || is.null(obj$counts) || is.null(obj$samples))
  fail("Input RDS must contain list elements named counts and samples.")

counts <- as.matrix(obj$counts)
storage.mode(counts) <- "integer"
samples <- as.data.frame(obj$samples, stringsAsFactors = FALSE)

required_meta <- c("GSM", "donor_id", "diagnosis", "cell_type")
missing_meta <- setdiff(required_meta, names(samples))
if (length(missing_meta))
  fail("Missing required metadata columns: ", paste(missing_meta, collapse = ", "))
if (is.null(colnames(counts)) || is.null(rownames(counts)))
  fail("Count matrix must have GSM column names and Entrez row names.")
if (ncol(counts) != nrow(samples))
  fail("Count matrix / metadata dimensions disagree: ", ncol(counts),
       " count columns vs ", nrow(samples), " metadata rows.")

samples$GSM <- as.character(samples$GSM)
samples$donor_id <- as.character(samples$donor_id)
samples$diagnosis <- trimws(as.character(samples$diagnosis))
samples$cell_type <- tolower(trimws(as.character(samples$cell_type)))
samples$diagnosis <- ifelse(tolower(samples$diagnosis) %in%
                              c("ad", "alzheimer", "alzheimers"), "AD",
                            ifelse(tolower(samples$diagnosis) %in%
                                     c("control", "ctrl", "hc"), "Control", NA_character_))
samples$cell_type <- ifelse(grepl("astro", samples$cell_type), "astrocyte",
                     ifelse(grepl("myeloid|microgl", samples$cell_type), "myeloid",
                     ifelse(grepl("endo", samples$cell_type), "endothelial",
                     ifelse(grepl("neuron", samples$cell_type), "neuron", NA_character_))))

idx <- match(colnames(counts), samples$GSM)
if (anyNA(idx)) fail("Some count-matrix GSM columns are absent from metadata.")
samples <- samples[idx, , drop = FALSE]
if (!identical(colnames(counts), samples$GSM))
  fail("Failed to align metadata to count-matrix column order.")
if (anyNA(samples$diagnosis) || anyNA(samples$cell_type))
  fail("Unmapped diagnosis/cell type labels in the frozen metadata.")
if (anyNA(samples$donor_id) || any(!nzchar(samples$donor_id)))
  fail("Missing donor IDs; donor-aware analyses cannot proceed.")
if (any(counts < 0, na.rm = TRUE) || any(!is.finite(counts)))
  fail("Raw count matrix contains negative or non-finite values.")
if (any(abs(counts - round(counts)) > 1e-6))
  fail("Count matrix contains non-integer values; edgeR raw-count model is unsafe.")

samples$sex <- if ("sex" %in% names(samples)) {
  ifelse(grepl("^f", samples$sex, ignore.case = TRUE), "Female",
         ifelse(grepl("^m", samples$sex, ignore.case = TRUE), "Male", NA_character_))
} else NA_character_
samples$sex <- factor(samples$sex, levels = c("Female", "Male"))

age_raw_col <- if ("age_raw" %in% names(samples)) "age_raw" else NA_character_
if (is.na(age_raw_col)) fail("Metadata lacks age_raw; censored-age sensitivity cannot be audited.")
samples$age_raw <- trimws(as.character(samples$age_raw))
samples$age_exact <- safe_num(samples$age_raw)
samples$age_gt90_flag <- ifelse(grepl("^>\\s*90", samples$age_raw), TRUE,
                                 ifelse(is.finite(samples$age_exact), FALSE, NA))
samples$age_gt90 <- factor(ifelse(samples$age_gt90_flag, ">90", "<=90"),
                           levels = c("<=90", ">90"))

if ("pmi" %in% names(samples)) {
  samples$pmi <- safe_num(samples$pmi)
} else if ("pmi_raw" %in% names(samples)) {
  samples$pmi <- safe_num(samples$pmi_raw)
} else {
  fail("Metadata lacks PMI/pmi_raw.")
}
if (any(!is.finite(samples$pmi)))
  fail("PMI is missing/non-finite in the frozen metadata; inspect before modeling.")

samples$apoe <- if ("apoe" %in% names(samples)) trimws(as.character(samples$apoe)) else NA_character_
apoe_clean <- gsub("\\s+", "", toupper(samples$apoe))
apoe_known <- !is.na(apoe_clean) & nzchar(apoe_clean)
apoe_carrier <- rep(NA_character_, nrow(samples))
apoe_carrier[apoe_known] <- ifelse(grepl("(^|/)4($|/)", apoe_clean[apoe_known]),
                                  "Carrier", "Non-carrier")
samples$apoe4_carrier <- factor(apoe_carrier,
                                levels = c("Non-carrier", "Carrier"))
samples$diagnosis <- factor(samples$diagnosis, levels = c("Control", "AD"))

if (nrow(samples) != 113L || length(unique(samples$donor_id)) != 42L)
  logg("WARNING: input structure differs from v1.0.5 expected 113 libraries / 42 donors: ",
       nrow(samples), " / ", length(unique(samples$donor_id)))
if (length(unique(samples$cell_type)) != 4L)
  fail("Expected four sorted cell classes; found: ",
       paste(sort(unique(samples$cell_type)), collapse = ", "))

map <- utils::read.csv(MAP_AUDIT_FILE, stringsAsFactors = FALSE, check.names = FALSE)
map$gene_symbol <- trimws(as.character(map$gene_symbol))
map$module <- as.character(map$module)
map$entrez_id <- as.character(map$entrez_id)
map$mapped_in_GSE125050 <- as.logical(map$mapped_in_GSE125050)
map <- map[!is.na(map$gene_symbol) & nzchar(map$gene_symbol), , drop = FALSE]
if (nrow(map) != 59L || length(unique(map$gene_symbol)) != 59L)
  fail("Frozen mapping audit does not contain exactly 59 unique genes.")
if (anyDuplicated(map$entrez_id))
  fail("Frozen 59-gene map contains duplicated Entrez IDs.")
if (sum(map$mapped_in_GSE125050, na.rm = TRUE) != 59L)
  fail("Expected all 59 frozen genes mapped in v1.0.5; found ",
       sum(map$mapped_in_GSE125050, na.rm = TRUE), ".")

if (file.exists(FROZEN_MAP_FILE)) {
  frozen <- utils::read.csv(FROZEN_MAP_FILE, stringsAsFactors = FALSE,
                            check.names = FALSE)
  if (all(c("gene_symbol", "module") %in% names(frozen))) {
    a <- sort(paste(map$gene_symbol, map$module, sep = "|"))
    b <- sort(paste(trimws(frozen$gene_symbol), as.character(frozen$module), sep = "|"))
    if (!identical(a, b))
      fail("v1.0.5 mapping audit does not match the frozen Result4 59-gene module map.")
  }
} else {
  logg("WARNING: frozen Result4 map file not found at expected path; using the v1.0.5 frozen mapping audit.")
}

logg("Input loaded: ", nrow(counts), " genes x ", ncol(counts),
     " GSM libraries; donors=", length(unique(samples$donor_id)),
     "; frozen genes=", nrow(map))
logg("Age >90 records=", sum(samples$age_gt90_flag %in% TRUE),
     " (kept as censored category; never imputed as exact age).")
logg("Known APOE4 carriers=", sum(samples$apoe4_carrier == "Carrier", na.rm = TRUE),
     "; control carriers=", sum(samples$apoe4_carrier == "Carrier" &
                                  samples$diagnosis == "Control", na.rm = TRUE))

# Input structure / donor overlap / covariate completeness audits.
donor_cell_key <- paste(samples$donor_id, samples$cell_type, sep = "__")
donor_cell_dup <- sum(duplicated(donor_cell_key))
donor_ncell <- tapply(samples$cell_type, samples$donor_id,
                      function(z) length(unique(z)))
input_audit <- data.frame(
  n_genes = nrow(counts),
  n_GSM_libraries = ncol(counts),
  n_donors = length(unique(samples$donor_id)),
  n_cell_types = length(unique(samples$cell_type)),
  n_repeated_donor_celltype_libraries = donor_cell_dup,
  n_donors_with_multiple_cell_types = sum(donor_ncell > 1),
  n_age_gt90_censored = sum(samples$age_gt90_flag %in% TRUE),
  n_age_exact = sum(is.finite(samples$age_exact)),
  n_sex_known = sum(!is.na(samples$sex)),
  n_APOE_known = sum(!is.na(samples$apoe4_carrier)),
  n_APOE4_carriers = sum(samples$apoe4_carrier == "Carrier", na.rm = TRUE),
  n_APOE4_carriers_in_control = sum(samples$apoe4_carrier == "Carrier" &
                                      samples$diagnosis == "Control", na.rm = TRUE),
  stringsAsFactors = FALSE
)
write_csv(input_audit, file.path(D["qc"], "01_INPUT_AND_DONOR_STRUCTURE_AUDIT.csv"))

cov_comp <- list()
for (ct in sort(unique(samples$cell_type))) {
  for (dx in c("Control", "AD")) {
    z <- samples[samples$cell_type == ct & samples$diagnosis == dx, , drop = FALSE]
    cov_comp[[length(cov_comp) + 1L]] <- data.frame(
      cell_type = ct, diagnosis = dx, n_GSM = nrow(z),
      n_donors = length(unique(z$donor_id)),
      n_age_exact = sum(is.finite(z$age_exact)),
      n_age_gt90 = sum(z$age_gt90_flag %in% TRUE),
      n_sex_known = sum(!is.na(z$sex)),
      n_APOE_known = sum(!is.na(z$apoe4_carrier)),
      n_APOE4_carrier = sum(z$apoe4_carrier == "Carrier", na.rm = TRUE),
      n_APOE4_noncarrier = sum(z$apoe4_carrier == "Non-carrier", na.rm = TRUE),
      n_PMI_known = sum(is.finite(z$pmi)),
      stringsAsFactors = FALSE
    )
  }
}
cov_comp <- do.call(rbind, cov_comp)
write_csv(cov_comp, file.path(D["qc"], "02_COVARIATE_COMPLETENESS_BY_CELLTYPE.csv"))

apoe_audit <- as.data.frame(table(samples$cell_type, samples$diagnosis,
                                  samples$apoe4_carrier, useNA = "ifany"),
                            stringsAsFactors = FALSE)
names(apoe_audit) <- c("cell_type", "diagnosis", "APOE4_status", "n")
write_csv(apoe_audit, file.path(D["qc"], "03_APOE4_OVERLAP_AUDIT.csv"))

# ---------------------------------------------------------------------------
# 2. Build one column per independent donor within each cell type.
#    Repeated donor x cell-type libraries, if present, are summed before modeling.
# ---------------------------------------------------------------------------
get_one_value <- function(x, field, donor, ctype) {
  x <- trimws(as.character(x))
  x <- unique(x[!is.na(x) & nzchar(x)])
  if (length(x) > 1L)
    fail("Conflicting ", field, " values within donor ", donor,
         " / cell type ", ctype, ": ", paste(x, collapse = " | "))
  if (!length(x)) NA_character_ else x[1L]
}

make_donor_data <- function(ctype) {
  raw <- samples[samples$cell_type == ctype, , drop = FALSE]
  donors <- unique(raw$donor_id)
  donor_meta <- vector("list", length(donors))
  donor_counts <- matrix(0, nrow = nrow(counts), ncol = length(donors),
                         dimnames = list(rownames(counts), donors))
  for (j in seq_along(donors)) {
    d <- donors[j]
    z <- raw[raw$donor_id == d, , drop = FALSE]
    donor_meta[[j]] <- data.frame(
      donor_id = d,
      diagnosis = get_one_value(z$diagnosis, "diagnosis", d, ctype),
      sex = get_one_value(z$sex, "sex", d, ctype),
      age_raw = get_one_value(z$age_raw, "age_raw", d, ctype),
      pmi = get_one_value(z$pmi, "PMI", d, ctype),
      apoe = get_one_value(z$apoe, "APOE", d, ctype),
      n_GSM_libraries_summed = nrow(z),
      stringsAsFactors = FALSE
    )
    donor_counts[, j] <- rowSums(counts[, z$GSM, drop = FALSE])
  }
  mm <- do.call(rbind, donor_meta)
  mm$diagnosis <- factor(mm$diagnosis, levels = c("Control", "AD"))
  mm$sex <- ifelse(grepl("^f", mm$sex, ignore.case = TRUE), "Female",
                   ifelse(grepl("^m", mm$sex, ignore.case = TRUE), "Male", NA_character_))
  mm$sex <- factor(mm$sex, levels = c("Female", "Male"))
  mm$age_exact <- safe_num(mm$age_raw)
  mm$age_gt90_flag <- ifelse(grepl("^>\\s*90", mm$age_raw), TRUE,
                             ifelse(is.finite(mm$age_exact), FALSE, NA))
  mm$age_gt90 <- factor(ifelse(mm$age_gt90_flag, ">90", "<=90"),
                        levels = c("<=90", ">90"))
  mm$pmi <- safe_num(mm$pmi)
  ap <- gsub("\\s+", "", toupper(mm$apoe))
  known <- !is.na(ap) & nzchar(ap)
  carrier <- rep(NA_character_, length(ap))
  carrier[known] <- ifelse(grepl("(^|/)4($|/)", ap[known]),
                           "Carrier", "Non-carrier")
  mm$apoe4_carrier <- factor(carrier, levels = c("Non-carrier", "Carrier"))
  if (anyNA(mm$diagnosis)) fail("Missing diagnosis after donor aggregation: ", ctype)
  list(counts = donor_counts, meta = mm, raw_meta = raw)
}

CELL_TYPES <- c("astrocyte", "myeloid", "endothelial", "neuron")
donor_data <- setNames(lapply(CELL_TYPES, make_donor_data), CELL_TYPES)

# Confirm independent donor counts and group sizes from the exact analysis input.
design_qc <- list()
for (ct in CELL_TYPES) {
  mm <- donor_data[[ct]]$meta
  design_qc[[ct]] <- data.frame(
    cell_type = ct,
    n_donors = nrow(mm),
    n_AD = sum(mm$diagnosis == "AD"),
    n_Control = sum(mm$diagnosis == "Control"),
    repeated_libraries_summed = sum(mm$n_GSM_libraries_summed - 1L),
    n_age_exact = sum(is.finite(mm$age_exact)),
    n_age_gt90 = sum(mm$age_gt90_flag %in% TRUE),
    n_sex_known = sum(!is.na(mm$sex)),
    n_APOE_known = sum(!is.na(mm$apoe4_carrier)),
    n_APOE4_noncarrier = sum(mm$apoe4_carrier == "Non-carrier", na.rm = TRUE),
    n_APOE4_carrier = sum(mm$apoe4_carrier == "Carrier", na.rm = TRUE),
    stringsAsFactors = FALSE
  )
}
write_csv(do.call(rbind, design_qc),
          file.path(D["qc"], "04_DONOR_LEVEL_CELLTYPE_DESIGN_QC.csv"))

# ---------------------------------------------------------------------------
# 3. Robust edgeR QL model helper.
# ---------------------------------------------------------------------------
fit_edger_robust <- function(cnt, mm, ctype, model_id, covars) {
  mm <- as.data.frame(mm, stringsAsFactors = FALSE)
  mm$diagnosis <- factor(mm$diagnosis, levels = c("Control", "AD"))
  if ("sex" %in% covars) mm$sex <- droplevels(factor(mm$sex, levels = c("Female", "Male")))
  if ("age_gt90" %in% covars)
    mm$age_gt90 <- droplevels(factor(mm$age_gt90, levels = c("<=90", ">90")))
  if ("apoe4_carrier" %in% covars)
    mm$apoe4_carrier <- droplevels(factor(mm$apoe4_carrier,
                                          levels = c("Non-carrier", "Carrier")))
  if ("pmi" %in% covars) mm$pmi <- safe_num(mm$pmi)
  if ("age_exact" %in% covars) mm$age_exact <- safe_num(mm$age_exact)

  needed <- unique(c("diagnosis", covars))
  cc <- stats::complete.cases(mm[, needed, drop = FALSE])
  mm <- mm[cc, , drop = FALSE]
  if (nrow(mm) < 8L) stop("Too few complete donors (n<8).")
  n_ad <- sum(mm$diagnosis == "AD")
  n_ctrl <- sum(mm$diagnosis == "Control")
  if (n_ad < 3L || n_ctrl < 3L)
    stop("Fewer than 3 donors in one diagnosis group: AD=", n_ad,
         "; Control=", n_ctrl, ".")
  if ("sex" %in% covars && nlevels(droplevels(mm$sex)) < 2L)
    stop("Sex has fewer than two observed levels.")
  if ("age_gt90" %in% covars && nlevels(droplevels(mm$age_gt90)) < 2L)
    stop("Censored-age indicator has fewer than two observed levels.")

  design_formula <- stats::reformulate(c("diagnosis", covars))
  design <- stats::model.matrix(design_formula, data = mm)
  rank <- qr(design)$rank
  residual_df <- nrow(design) - rank
  if (rank < ncol(design)) stop("Rank-deficient design matrix.")
  if (residual_df < 4L) stop("Residual degrees of freedom <4.")
  coef_idx <- which(colnames(design) == "diagnosisAD")
  if (length(coef_idx) != 1L) stop("diagnosisAD coefficient not estimable.")

  cnt_use <- cnt[, mm$donor_id, drop = FALSE]
  y <- edgeR::DGEList(counts = cnt_use)
  keep <- edgeR::filterByExpr(y, design = design)
  if (sum(keep) < 1000L) stop("Fewer than 1,000 genes retained by filterByExpr.")
  y <- y[keep, , keep.lib.sizes = FALSE]
  y <- edgeR::calcNormFactors(y, method = "TMM")
  y <- edgeR::estimateDisp(y, design = design, robust = TRUE)
  fit <- edgeR::glmQLFit(y, design = design, robust = TRUE)
  qlf <- edgeR::glmQLFTest(fit, coef = coef_idx)
  tab <- as.data.frame(edgeR::topTags(qlf, n = Inf, sort.by = "none")$table)
  tab$entrez_id <- rownames(tab)
  tab$PValue <- as.numeric(tab$PValue)
  tab$FDR_genomewide_within_celltype <- p.adjust(tab$PValue, method = "BH")
  tab$cell_type <- ctype
  tab$model_id <- model_id

  target <- merge(map, tab, by = "entrez_id", all.x = TRUE, sort = FALSE)
  target$cell_type <- ctype
  target$model_id <- model_id
  target$FDR_59gene_within_celltype <- NA_real_
  ok <- is.finite(target$PValue)
  target$FDR_59gene_within_celltype[ok] <-
    p.adjust(target$PValue[ok], method = "BH")

  audit <- data.frame(
    cell_type = ctype, model_id = model_id, status = "OK",
    n_donors = nrow(mm), n_AD = n_ad, n_Control = n_ctrl,
    covariates = paste(covars, collapse = "+"),
    design_rank = rank, design_columns = ncol(design),
    residual_df = residual_df, genes_tested = nrow(tab),
    common_dispersion = as.numeric(y$common.dispersion),
    robust_dispersion = TRUE, robust_QL = TRUE,
    stringsAsFactors = FALSE
  )
  list(full = tab, target = target, audit = audit)
}

# ---------------------------------------------------------------------------
# 4. Robust primary model + covariate sensitivity models.
# ---------------------------------------------------------------------------
MODEL_SPECS <- list(
  robust_primary = list(subset = "all", covars = "pmi",
                        description = "Robust edgeR QL; diagnosis + PMI"),
  unadjusted = list(subset = "all", covars = character(0),
                    description = "Robust edgeR QL; diagnosis only"),
  age_censored_indicator = list(subset = "all", covars = c("pmi", "age_gt90"),
                    description = "PMI + >90 censored-age indicator; sensitivity only"),
  age_exact_complete_case = list(subset = "age_exact", covars = c("pmi", "age_exact"),
                    description = "PMI + exact numeric age; excludes >90 censored records"),
  sex_complete_case = list(subset = "sex", covars = c("pmi", "sex"),
                    description = "PMI + sex; sex-complete donors only"),
  age_sex_complete_case = list(subset = "age_sex", covars = c("pmi", "age_exact", "sex"),
                    description = "PMI + exact age + sex; complete cases only"),
  apoe4_negative_subset = list(subset = "apoe4_negative", covars = "pmi",
                    description = "Known APOE4 non-carriers only; diagnosis + PMI")
)

subset_rows <- function(mm, key) {
  switch(key,
    all = rep(TRUE, nrow(mm)),
    age_exact = is.finite(mm$age_exact),
    sex = !is.na(mm$sex),
    age_sex = is.finite(mm$age_exact) & !is.na(mm$sex),
    apoe4_negative = !is.na(mm$apoe4_carrier) &
                       mm$apoe4_carrier == "Non-carrier",
    rep(FALSE, nrow(mm))
  )
}

sensitivity_list <- list()
audit_list <- list()
robust_primary <- list()

for (ct in CELL_TYPES) {
  dd <- donor_data[[ct]]
  for (model_id in names(MODEL_SPECS)) {
    spec <- MODEL_SPECS[[model_id]]
    keep <- subset_rows(dd$meta, spec$subset)
    mm <- dd$meta[keep, , drop = FALSE]
    logg("Fitting ", model_id, " | ", ct, " | n=", nrow(mm),
         " | AD=", sum(mm$diagnosis == "AD"),
         " | Control=", sum(mm$diagnosis == "Control"))
    ans <- tryCatch(
      fit_edger_robust(dd$counts[, mm$donor_id, drop = FALSE],
                       mm, ct, model_id, spec$covars),
      error = function(e) e
    )
    if (inherits(ans, "error")) {
      audit_list[[length(audit_list) + 1L]] <- data.frame(
        cell_type = ct, model_id = model_id, status = "SKIPPED_OR_FAILED",
        n_donors = nrow(mm),
        n_AD = sum(mm$diagnosis == "AD"),
        n_Control = sum(mm$diagnosis == "Control"),
        covariates = paste(spec$covars, collapse = "+"),
        design_rank = NA_integer_, design_columns = NA_integer_,
        residual_df = NA_integer_, genes_tested = NA_integer_,
        common_dispersion = NA_real_, robust_dispersion = TRUE,
        robust_QL = TRUE, message = conditionMessage(ans),
        stringsAsFactors = FALSE
      )
      logg("Model skipped/failed: ", model_id, " | ", ct,
           " | ", conditionMessage(ans))
      if (model_id == "robust_primary")
        fail("Primary robust model failed for ", ct, ": ", conditionMessage(ans))
      next
    }
    sensitivity_list[[length(sensitivity_list) + 1L]] <- ans$target
    audit_list[[length(audit_list) + 1L]] <- ans$audit
    if (model_id == "robust_primary") {
      robust_primary[[ct]] <- list(full = ans$full, target = ans$target, audit = ans$audit)
      write_csv(ans$target, file.path(D["robust"],
        paste0("ROBUST_PRIMARY_59GENE_", toupper(ct), ".csv")))
    }
    current_sens <- do.call(rbind, sensitivity_list)
    current_audit <- do.call(rbind, audit_list)
    write_csv(current_sens, file.path(D["sensitivity"],
                                     "02_ALL_SENSITIVITY_TARGET_EFFECTS.csv"))
    write_csv(current_audit, file.path(D["sensitivity"],
                                       "01_SENSITIVITY_MODEL_AUDIT.csv"))
  }
}

if (!length(sensitivity_list)) fail("No sensitivity models completed.")
sens_all <- do.call(rbind, sensitivity_list)
audit_all <- do.call(rbind, audit_list)
write_csv(sens_all, file.path(D["sensitivity"], "02_ALL_SENSITIVITY_TARGET_EFFECTS.csv"))
write_csv(audit_all, file.path(D["sensitivity"], "01_SENSITIVITY_MODEL_AUDIT.csv"))

# Compare robust primary effects against the original v1.0.5 non-robust primary output.
robust_all <- do.call(rbind, lapply(robust_primary, function(z) z$target))
write_csv(robust_all, file.path(D["robust"], "01_ROBUST_PRIMARY_59GENE_ALL_CELLTYPES.csv"))

if (file.exists(BASELINE_FILE)) {
  old <- utils::read.csv(BASELINE_FILE, stringsAsFactors = FALSE, check.names = FALSE)
  old$entrez_id <- as.character(old$entrez_id)
  new <- robust_all
  cmp <- merge(
    old[, intersect(c("entrez_id", "gene_symbol", "module", "cell_type",
                      "logFC", "PValue", "FDR_genomewide_within_celltype",
                      "FDR_59gene_x_celltype_exploratory"), names(old)), drop = FALSE],
    new[, intersect(c("entrez_id", "gene_symbol", "module", "cell_type",
                      "logFC", "PValue", "FDR_genomewide_within_celltype",
                      "FDR_59gene_within_celltype"), names(new)), drop = FALSE],
    by = c("entrez_id", "gene_symbol", "module", "cell_type"),
    all = TRUE, suffixes = c("_v105", "_robust")
  )
  cmp$delta_logFC_robust_minus_v105 <- cmp$logFC_robust - cmp$logFC_v105
  cmp$direction_concordant <- sign(cmp$logFC_robust) == sign(cmp$logFC_v105)
  write_csv(cmp, file.path(D["robust"], "02_ROBUST_VS_V105_EFFECT_COMPARISON.csv"))
}

cd38_sens <- sens_all[sens_all$gene_symbol == "CD38", , drop = FALSE]
write_csv(cd38_sens, file.path(D["sensitivity"], "03_CD38_ALL_MODEL_SENSITIVITY.csv"))

module_summary <- do.call(rbind, lapply(
  split(robust_all, interaction(robust_all$module, robust_all$cell_type, drop = TRUE)),
  function(z) data.frame(
    module = z$module[1], cell_type = z$cell_type[1],
    n_frozen_genes = nrow(z),
    n_tested = sum(is.finite(z$logFC)),
    n_nominal_P_lt_0_05 = sum(z$PValue < 0.05, na.rm = TRUE),
    n_target_FDR_lt_0_05 = sum(z$FDR_59gene_within_celltype < 0.05, na.rm = TRUE),
    n_genomewide_FDR_lt_0_05 = sum(z$FDR_genomewide_within_celltype < 0.05, na.rm = TRUE),
    median_logFC = if (any(is.finite(z$logFC))) median(z$logFC, na.rm = TRUE) else NA_real_,
    stringsAsFactors = FALSE
  )
))
write_csv(module_summary, file.path(D["robust"], "03_MODULE_LEVEL_DESCRIPTIVE_SUMMARY.csv"))

# APOE4 diagnostic: no carrier controls means conventional APOE4 adjustment lacks
# carrier-group overlap; the pre-specified non-carrier subset is used instead.
if (sum(samples$apoe4_carrier == "Carrier" & samples$diagnosis == "Control",
        na.rm = TRUE) == 0L) {
  logg("APOE4 model decision: no APOE4-carrier controls; no standard diagnosis+APOE4 adjustment fitted.")
}

# ---------------------------------------------------------------------------
# 5. Endothelial leave-one-donor-out influence analysis (all frozen 59 genes).
#    Each iteration re-estimates TMM, dispersion and robust QL on all genes.
#    Per-donor CSV checkpoints make this stage resumable.
# ---------------------------------------------------------------------------
endo <- donor_data[["endothelial"]]
full_endo_target <- robust_primary[["endothelial"]]$target
lodo_dir <- file.path(D["influence"], "per_donor_checkpoints")
dir.create(lodo_dir, recursive = TRUE, showWarnings = FALSE)
lodo_parts <- list()

for (i in seq_len(nrow(endo$meta))) {
  omitted <- as.character(endo$meta$donor_id[i])
  safe_id <- gsub("[^A-Za-z0-9_-]", "_", omitted)
  checkpoint <- file.path(lodo_dir, paste0("LODO_omit_", safe_id, ".csv"))
  if (file.exists(checkpoint)) {
    oldcp <- tryCatch(utils::read.csv(checkpoint, stringsAsFactors = FALSE,
                                      check.names = FALSE), error = function(e) NULL)
    if (!is.null(oldcp) && nrow(oldcp) > 0L &&
        all(oldcp$omitted_donor == omitted)) {
      lodo_parts[[length(lodo_parts) + 1L]] <- oldcp
      logg("Reused LODO checkpoint ", i, "/", nrow(endo$meta), ": ", omitted)
      next
    }
  }

  keep <- endo$meta$donor_id != omitted
  mm <- endo$meta[keep, , drop = FALSE]
  logg("LODO robust QL ", i, "/", nrow(endo$meta), " | omitted donor=", omitted)
  ans <- tryCatch(
    fit_edger_robust(endo$counts[, mm$donor_id, drop = FALSE],
                     mm, "endothelial", paste0("LODO_without_", safe_id), "pmi"),
    error = function(e) e
  )
  if (inherits(ans, "error")) {
    logg("LODO failed for ", omitted, ": ", conditionMessage(ans))
    next
  }
  z <- ans$target
  z$omitted_donor <- omitted
  ref <- full_endo_target[, c("entrez_id", "gene_symbol", "logFC"),
                          drop = FALSE]
  names(ref)[names(ref) == "logFC"] <- "full_model_logFC"
  z <- merge(z, ref, by = c("entrez_id", "gene_symbol"), all.x = TRUE,
             sort = FALSE)
  z$delta_logFC_vs_full <- z$logFC - z$full_model_logFC
  z$sign_concordant_vs_full <- ifelse(
    is.finite(z$logFC) & is.finite(z$full_model_logFC),
    sign(z$logFC) == sign(z$full_model_logFC), NA
  )
  write_csv(z, checkpoint)
  lodo_parts[[length(lodo_parts) + 1L]] <- z
  logg("LODO checkpoint saved: ", omitted)
  rm(ans)
  if (i %% 5L == 0L) invisible(gc())
}

if (length(lodo_parts)) {
  lodo_all <- do.call(rbind, lodo_parts)
  write_csv(lodo_all, file.path(D["influence"],
                               "01_ENDOTHELIAL_LODO_ALL_59GENES.csv"))
  lodo_summary <- do.call(rbind, lapply(
    split(lodo_all, lodo_all$gene_symbol),
    function(z) data.frame(
      gene_symbol = z$gene_symbol[1],
      module = z$module[1],
      full_model_logFC = z$full_model_logFC[1],
      n_LODO_fits = sum(is.finite(z$logFC)),
      sign_concordance_rate = if (any(!is.na(z$sign_concordant_vs_full)))
        mean(z$sign_concordant_vs_full, na.rm = TRUE) else NA_real_,
      median_LODO_logFC = if (any(is.finite(z$logFC))) median(z$logFC, na.rm = TRUE) else NA_real_,
      min_LODO_logFC = if (any(is.finite(z$logFC))) min(z$logFC, na.rm = TRUE) else NA_real_,
      max_LODO_logFC = if (any(is.finite(z$logFC))) max(z$logFC, na.rm = TRUE) else NA_real_,
      max_abs_delta_logFC = if (any(is.finite(z$delta_logFC_vs_full)))
        max(abs(z$delta_logFC_vs_full), na.rm = TRUE) else NA_real_,
      n_LODO_P_lt_0_05 = sum(z$PValue < 0.05, na.rm = TRUE),
      n_LODO_genomewide_FDR_lt_0_05 =
        sum(z$FDR_genomewide_within_celltype < 0.05, na.rm = TRUE),
      stringsAsFactors = FALSE
    )
  ))
  write_csv(lodo_summary, file.path(D["influence"],
                                   "02_ENDOTHELIAL_LODO_59GENE_SUMMARY.csv"))
  write_csv(lodo_all[lodo_all$gene_symbol == "CD38", , drop = FALSE],
            file.path(D["influence"], "03_ENDOTHELIAL_CD38_LODO_DETAIL.csv"))
} else {
  lodo_all <- data.frame()
  lodo_summary <- data.frame()
  logg("WARNING: no LODO fits completed.")
}

# ---------------------------------------------------------------------------
# 6. Donor-blocked cross-cell-type disease-effect interaction.
#    This tests whether the AD effect in endothelial cells differs from the
#    AD effect in astrocyte, myeloid or neuron samples from the same donors.
# ---------------------------------------------------------------------------
cross_status <- "NOT_RUN"
cross_error <- NA_character_
cross_results <- data.frame()
cross_audit <- data.frame()
tryCatch({
  joint_meta_list <- list()
  joint_count_list <- list()
  for (ct in CELL_TYPES) {
    dd <- donor_data[[ct]]
    mm <- dd$meta
    mm$cell_type <- ct
    mm$sample_key <- paste(ct, mm$donor_id, sep = "__")
    joint_meta_list[[ct]] <- mm
    cc <- dd$counts
    colnames(cc) <- mm$sample_key
    joint_count_list[[ct]] <- cc
  }
  joint_meta <- do.call(rbind, joint_meta_list)
  joint_counts <- do.call(cbind, joint_count_list)
  joint_meta <- joint_meta[match(colnames(joint_counts), joint_meta$sample_key), , drop = FALSE]
  if (anyNA(joint_meta$donor_id)) stop("Joint donor metadata alignment failed.")
  group_levels <- as.vector(outer(CELL_TYPES, c("Control", "AD"), paste, sep = "_"))
  joint_meta$group <- factor(paste(joint_meta$cell_type,
                                   as.character(joint_meta$diagnosis), sep = "_"),
                             levels = group_levels)
  joint_meta$pmi <- safe_num(joint_meta$pmi)
  if (anyNA(joint_meta$group) || any(!is.finite(joint_meta$pmi)))
    stop("Missing group/PMI in donor-blocked joint data.")
  design <- stats::model.matrix(~0 + group + pmi, data = joint_meta)
  colnames(design) <- sub("^group", "", colnames(design))
  if (qr(design)$rank < ncol(design)) stop("Rank-deficient joint group/PMI design.")

  y <- edgeR::DGEList(counts = joint_counts)
  keep <- edgeR::filterByExpr(y, design = design)
  y <- y[keep, , keep.lib.sizes = FALSE]
  y <- edgeR::calcNormFactors(y, method = "TMM")
  v0 <- limma::voom(y, design, plot = FALSE)
  corfit <- limma::duplicateCorrelation(v0, design, block = joint_meta$donor_id)
  if (!is.finite(corfit$consensus)) stop("Non-finite donor-block consensus correlation.")
  v <- limma::voom(y, design, plot = FALSE,
                   block = joint_meta$donor_id,
                   correlation = corfit$consensus)
  fit <- limma::lmFit(v, design,
                      block = joint_meta$donor_id,
                      correlation = corfit$consensus)
  cont <- limma::makeContrasts(
    endothelial_AD_vs_Control = endothelial_AD - endothelial_Control,
    endothelial_vs_astrocyte =
      (endothelial_AD - endothelial_Control) -
      (astrocyte_AD - astrocyte_Control),
    endothelial_vs_myeloid =
      (endothelial_AD - endothelial_Control) -
      (myeloid_AD - myeloid_Control),
    endothelial_vs_neuron =
      (endothelial_AD - endothelial_Control) -
      (neuron_AD - neuron_Control),
    levels = design
  )
  fit2 <- limma::eBayes(limma::contrasts.fit(fit, cont), robust = TRUE)
  cross_list <- list()
  for (nm in colnames(cont)) {
    tt <- limma::topTable(fit2, coef = nm, number = Inf, sort.by = "none")
    tt$entrez_id <- rownames(tt)
    tt$PValue <- tt$P.Value
    tt$FDR_genomewide <- tt$adj.P.Val
    tt$contrast <- nm
    tar <- merge(map, tt[, c("entrez_id", "logFC", "AveExpr", "t",
                             "PValue", "FDR_genomewide", "contrast")],
                 by = "entrez_id", all.x = TRUE, sort = FALSE)
    tar$FDR_59gene <- NA_real_
    ok <- is.finite(tar$PValue)
    tar$FDR_59gene[ok] <- p.adjust(tar$PValue[ok], method = "BH")
    cross_list[[nm]] <- tar
  }
  cross_results <- do.call(rbind, cross_list)
  cross_audit <- data.frame(
    status = "OK",
    n_GSM_or_donor_celltype_observations = nrow(joint_meta),
    n_unique_donors = length(unique(joint_meta$donor_id)),
    n_donors_with_multiple_celltypes =
      sum(tapply(joint_meta$cell_type, joint_meta$donor_id,
                 function(z) length(unique(z))) > 1),
    n_genes_tested = nrow(y),
    donor_block_consensus_correlation = corfit$consensus,
    covariate = "PMI",
    method = "limma-voom + duplicateCorrelation(donor) + robust eBayes",
    stringsAsFactors = FALSE
  )
  write_csv(cross_results, file.path(D["cross"],
                  "01_DONOR_BLOCKED_CROSS_CELLTYPE_TARGET_INTERACTIONS.csv"))
  write_csv(cross_audit, file.path(D["cross"],
                                  "02_DONOR_BLOCKED_MODEL_AUDIT.csv"))
  cross_status <- "OK"
  logg("Donor-blocked cross-celltype model complete; consensus correlation=",
       signif(corfit$consensus, 4))
  rm(y, v0, corfit, v, fit, cont, fit2)
  invisible(gc())
}, error = function(e) {
  cross_error <<- conditionMessage(e)
  logg("ERROR: donor-blocked cross-celltype model: ", cross_error)
  NULL
})

if (!identical(cross_status, "OK")) {
  cross_audit <- data.frame(status = "FAILED_OR_SKIPPED",
                            message = ifelse(is.na(cross_error), "Unknown error", cross_error),
                            stringsAsFactors = FALSE)
  write_csv(cross_audit, file.path(D["cross"], "02_DONOR_BLOCKED_MODEL_AUDIT.csv"))
  logg("WARNING: donor-blocked cross-celltype interaction did not complete.")
}

# ---------------------------------------------------------------------------
# 7. Exploratory endothelial sorted-cell identity-marker panel check.
#    This is an expression-based QC proxy, not a direct cell-purity estimate.
# ---------------------------------------------------------------------------
marker_status <- "SKIPPED"
score_df <- NULL
expr_df <- NULL
marker_summary <- data.frame()
marker_cor <- data.frame()
if (requireNamespace("AnnotationDbi", quietly = TRUE) &&
    requireNamespace("org.Hs.eg.db", quietly = TRUE)) {
  marker_panels <- list(
    Endothelial = c("PECAM1", "VWF", "KDR", "EMCN", "CLDN5", "CDH5", "RAMP2", "ESAM"),
    Astrocyte = c("GFAP", "AQP4", "ALDH1L1", "SLC1A3", "SLC1A2"),
    Myeloid = c("PTPRC", "LST1", "TYROBP", "AIF1", "CD68", "C1QA", "C1QB"),
    Neuronal = c("RBFOX3", "SNAP25", "MAP2", "SYT1", "NEFL", "TUBB3")
  )
  marker_map <- do.call(rbind, lapply(names(marker_panels), function(cl) {
    data.frame(marker_class = cl, gene_symbol = marker_panels[[cl]],
               stringsAsFactors = FALSE)
  }))
  ids <- AnnotationDbi::mapIds(org.Hs.eg.db::org.Hs.eg.db,
                               keys = unique(marker_map$gene_symbol),
                               keytype = "SYMBOL", column = "ENTREZID",
                               multiVals = "first")
  marker_map$entrez_id <- as.character(ids[marker_map$gene_symbol])
  marker_map$present_in_counts <- marker_map$entrez_id %in% rownames(counts)
  write_csv(marker_map, file.path(D["identity"], "01_MARKER_PANEL_ENTREZ_MAPPING.csv"))

  ed <- donor_data[["endothelial"]]
  yendo <- edgeR::DGEList(counts = ed$counts)
  yendo <- edgeR::calcNormFactors(yendo, method = "TMM")
  logcpm <- edgeR::cpm(yendo, log = TRUE, prior.count = 2,
                       normalized.lib.sizes = TRUE)
  marker_map2 <- marker_map[marker_map$present_in_counts &
                              !is.na(marker_map$entrez_id), , drop = FALSE]
  score_rows <- list()
  expression_rows <- list()
  for (cl in names(marker_panels)) {
    zmap <- marker_map2[marker_map2$marker_class == cl, , drop = FALSE]
    gids <- intersect(unique(zmap$entrez_id), rownames(logcpm))
    if (!length(gids)) next
    mmx <- logcpm[gids, , drop = FALSE]
    zz <- t(scale(t(mmx)))
    zz[!is.finite(zz)] <- NA_real_
    score <- colMeans(zz, na.rm = TRUE)
    score[!is.finite(score)] <- NA_real_
    score_rows[[cl]] <- data.frame(
      donor_id = ed$meta$donor_id,
      diagnosis = as.character(ed$meta$diagnosis),
      marker_class = cl, marker_score = as.numeric(score),
      n_markers_in_score = length(gids),
      stringsAsFactors = FALSE
    )
    for (g in gids) {
      sym <- zmap$gene_symbol[match(g, zmap$entrez_id)]
      expression_rows[[length(expression_rows) + 1L]] <- data.frame(
        donor_id = ed$meta$donor_id,
        diagnosis = as.character(ed$meta$diagnosis),
        marker_class = cl, gene_symbol = sym,
        entrez_id = g, logCPM = as.numeric(logcpm[g, ]),
        stringsAsFactors = FALSE
      )
    }
  }
  if (length(score_rows)) {
    score_df <- do.call(rbind, score_rows)
    expr_df <- do.call(rbind, expression_rows)
    write_csv(score_df, file.path(D["identity"],
                                  "02_ENDOTHELIAL_MARKER_SCORES_BY_DONOR.csv"))
    write_csv(expr_df, file.path(D["identity"],
                                 "03_ENDOTHELIAL_MARKER_GENE_EXPRESSION.csv"))
    score_stats <- list()
    cor_stats <- list()
    cd38_id <- map$entrez_id[map$gene_symbol == "CD38"][1]
    cd38_expr <- if (cd38_id %in% rownames(logcpm))
      as.numeric(logcpm[cd38_id, ]) else rep(NA_real_, ncol(logcpm))
    for (cl in unique(score_df$marker_class)) {
      z <- score_df[score_df$marker_class == cl, , drop = FALSE]
      p_w <- tryCatch(stats::wilcox.test(marker_score ~ diagnosis, data = z)$p.value,
                      error = function(e) NA_real_)
      score_stats[[cl]] <- data.frame(
        marker_class = cl,
        n_markers = unique(z$n_markers_in_score)[1],
        mean_score_AD = mean(z$marker_score[z$diagnosis == "AD"], na.rm = TRUE),
        mean_score_Control = mean(z$marker_score[z$diagnosis == "Control"], na.rm = TRUE),
        wilcox_P = p_w, stringsAsFactors = FALSE
      )
      ct <- tryCatch(stats::cor.test(cd38_expr, z$marker_score,
                                     method = "spearman", exact = FALSE),
                     error = function(e) NULL)
      cor_stats[[cl]] <- data.frame(
        marker_class = cl,
        spearman_rho = if (is.null(ct)) NA_real_ else unname(ct$estimate),
        PValue = if (is.null(ct)) NA_real_ else ct$p.value,
        n = sum(is.finite(cd38_expr) & is.finite(z$marker_score)),
        stringsAsFactors = FALSE
      )
    }
    marker_summary <- do.call(rbind, score_stats)
    marker_summary$FDR_four_marker_scores <- p.adjust(marker_summary$wilcox_P, "BH")
    marker_cor <- do.call(rbind, cor_stats)
    marker_cor$FDR_four_correlations <- p.adjust(marker_cor$PValue, "BH")
    write_csv(marker_summary, file.path(D["identity"],
                                        "04_MARKER_SCORE_GROUP_COMPARISON.csv"))
    write_csv(marker_cor, file.path(D["identity"],
                                    "05_CD38_MARKER_SCORE_CORRELATIONS.csv"))
    marker_status <- "OK"
  } else {
    logg("Marker panel skipped: no marker genes mapped to the endothelial count matrix.")
  }
} else {
  logg("Marker panel skipped: AnnotationDbi/org.Hs.eg.db not installed.")
}

# ---------------------------------------------------------------------------
# 8. Figures (descriptive; all estimates are data-derived).
# ---------------------------------------------------------------------------
if (requireNamespace("ggplot2", quietly = TRUE)) {
  gg <- asNamespace("ggplot2")

  # 8.1 CD38 covariate-sensitivity effect estimates.
  cd38_plot <- cd38_sens[is.finite(cd38_sens$logFC), , drop = FALSE]
  if (nrow(cd38_plot)) {
    cd38_plot$model_id <- factor(cd38_plot$model_id,
      levels = rev(names(MODEL_SPECS)))
    p1 <- ggplot2::ggplot(cd38_plot,
      ggplot2::aes(x = logFC, y = model_id, color = cell_type,
                   size = -log10(pmax(PValue, 1e-300)))) +
      ggplot2::geom_vline(xintercept = 0, linetype = "dashed",
                          linewidth = 0.35, color = "grey45") +
      ggplot2::geom_point(alpha = 0.9) +
      ggplot2::facet_wrap(~cell_type, nrow = 1, scales = "free_y") +
      ggplot2::labs(x = "CD38 AD vs Control log2 fold change",
                    y = NULL, size = "-log10(P)") +
      ggplot2::theme_classic(base_size = 10) +
      ggplot2::theme(legend.position = "bottom",
                     strip.background = ggplot2::element_blank())
    ggplot2::ggsave(file.path(D["figures"], "01_CD38_COVARIATE_SENSITIVITY.pdf"),
                    p1, width = 13, height = 5.2)
    ggplot2::ggsave(file.path(D["figures"], "01_CD38_COVARIATE_SENSITIVITY_300dpi.png"),
                    p1, width = 13, height = 5.2, dpi = 300)
  }

  # 8.2 Endothelial CD38 leave-one-donor-out influence.
  if (exists("lodo_all") && nrow(lodo_all)) {
    lp <- lodo_all[lodo_all$gene_symbol == "CD38" &
                     is.finite(lodo_all$logFC), , drop = FALSE]
    if (nrow(lp)) {
      full_cd38 <- unique(lp$full_model_logFC)[1]
      p2 <- ggplot2::ggplot(lp,
        ggplot2::aes(x = reorder(omitted_donor, logFC), y = logFC)) +
        ggplot2::geom_hline(yintercept = 0, linetype = "dashed",
                            linewidth = 0.35, color = "grey45") +
        ggplot2::geom_hline(yintercept = full_cd38, linetype = "dotted",
                            linewidth = 0.6) +
        ggplot2::geom_point(size = 2) +
        ggplot2::coord_flip() +
        ggplot2::labs(x = "Omitted donor", y = "Endothelial CD38 log2 fold change",
                      title = "Leave-one-donor-out influence analysis") +
        ggplot2::theme_classic(base_size = 10)
      ggplot2::ggsave(file.path(D["figures"], "02_ENDOTHELIAL_CD38_LODO.pdf"),
                      p2, width = 7.2, height = 8.2)
      ggplot2::ggsave(file.path(D["figures"], "02_ENDOTHELIAL_CD38_LODO_300dpi.png"),
                      p2, width = 7.2, height = 8.2, dpi = 300)
    }
  }

  # 8.3 Frozen 59-gene robust-primary effect landscape.
  hp <- robust_all[is.finite(robust_all$logFC), , drop = FALSE]
  if (nrow(hp)) {
    hp$gene_symbol <- factor(hp$gene_symbol,
                             levels = rev(unique(hp$gene_symbol[order(hp$module)])))
    p3 <- ggplot2::ggplot(hp,
      ggplot2::aes(x = cell_type, y = gene_symbol, fill = logFC)) +
      ggplot2::geom_tile(color = "white", linewidth = 0.2) +
      ggplot2::facet_grid(module ~ ., scales = "free_y", space = "free_y") +
      ggplot2::labs(x = NULL, y = NULL, fill = "log2FC",
                    title = "Frozen 59-gene independent AD effects") +
      ggplot2::theme_minimal(base_size = 9) +
      ggplot2::theme(panel.grid = ggplot2::element_blank(),
                     strip.text.y = ggplot2::element_text(angle = 0),
                     axis.text.y = ggplot2::element_text(size = 6))
    ggplot2::ggsave(file.path(D["figures"], "03_FROZEN_59GENE_ROBUST_EFFECT_HEATMAP.pdf"),
                    p3, width = 8.5, height = 12)
    ggplot2::ggsave(file.path(D["figures"], "03_FROZEN_59GENE_ROBUST_EFFECT_HEATMAP_300dpi.png"),
                    p3, width = 8.5, height = 12, dpi = 300)
  }

  # 8.4 Endothelial marker-score distributions.
  if (exists("score_df") && is.data.frame(score_df) && nrow(score_df)) {
    p4 <- ggplot2::ggplot(score_df,
      ggplot2::aes(x = diagnosis, y = marker_score, fill = diagnosis)) +
      ggplot2::geom_boxplot(width = 0.58, outlier.shape = NA, alpha = 0.55) +
      ggplot2::geom_jitter(width = 0.10, size = 1.7, alpha = 0.8) +
      ggplot2::facet_wrap(~marker_class, scales = "free_y") +
      ggplot2::labs(x = NULL, y = "Mean within-gene standardized logCPM",
                    title = "Sorted endothelial-cell identity-marker panels") +
      ggplot2::theme_classic(base_size = 10) +
      ggplot2::theme(legend.position = "none",
                     strip.background = ggplot2::element_blank())
    ggplot2::ggsave(file.path(D["figures"], "04_ENDOTHELIAL_MARKER_PANEL_SCORES.pdf"),
                    p4, width = 9, height = 5.2)
    ggplot2::ggsave(file.path(D["figures"], "04_ENDOTHELIAL_MARKER_PANEL_SCORES_300dpi.png"),
                    p4, width = 9, height = 5.2, dpi = 300)
  }

  # 8.5 Donor-blocked endothelial-vs-other-celltype contrasts.
  if (identical(cross_status, "OK") && nrow(cross_results)) {
    cp <- cross_results[cross_results$contrast != "endothelial_AD_vs_Control" &
                          is.finite(cross_results$logFC), , drop = FALSE]
    cp <- cp[cp$gene_symbol %in% c("CD38", "BST1", "SIRT1", "PARP15",
                                    "HAAO", "TXNRD1", "NAMPT", "NMNAT3",
                                    "PGD", "PRDX5"), , drop = FALSE]
    if (nrow(cp)) {
      p5 <- ggplot2::ggplot(cp,
        ggplot2::aes(x = logFC, y = contrast, color = FDR_genomewide < 0.05)) +
        ggplot2::geom_vline(xintercept = 0, linetype = "dashed",
                            linewidth = 0.35, color = "grey45") +
        ggplot2::geom_point(size = 2.3) +
        ggplot2::facet_wrap(~gene_symbol, scales = "free_y") +
        ggplot2::labs(x = "Difference in AD effect (log2 scale)",
                      y = NULL, color = "Genome-wide FDR <0.05") +
        ggplot2::theme_classic(base_size = 9) +
        ggplot2::theme(legend.position = "bottom",
                       strip.background = ggplot2::element_blank())
      ggplot2::ggsave(file.path(D["figures"], "05_DONOR_BLOCKED_CELLTYPE_INTERACTIONS.pdf"),
                      p5, width = 11, height = 6)
      ggplot2::ggsave(file.path(D["figures"], "05_DONOR_BLOCKED_CELLTYPE_INTERACTIONS_300dpi.png"),
                      p5, width = 11, height = 6, dpi = 300)
    }
  }
} else {
  logg("ggplot2 not installed; result tables will still be generated.")
}

# ---------------------------------------------------------------------------
# 9. Focused report and reproducibility record.
# ---------------------------------------------------------------------------
get_target_row <- function(df, gene, ct, model = NULL) {
  z <- df[df$gene_symbol == gene & df$cell_type == ct, , drop = FALSE]
  if (!is.null(model) && "model_id" %in% names(z))
    z <- z[z$model_id == model, , drop = FALSE]
  if (!nrow(z)) return(NULL)
  z[1, , drop = FALSE]
}
cd38_primary <- get_target_row(robust_all, "CD38", "endothelial")
cd38_lodo_sum <- if (exists("lodo_summary") && nrow(lodo_summary))
  lodo_summary[lodo_summary$gene_symbol == "CD38", , drop = FALSE] else data.frame()
cd38_cross <- if (identical(cross_status, "OK") && nrow(cross_results))
  cross_results[cross_results$gene_symbol == "CD38", , drop = FALSE] else data.frame()

report <- c(
  "Stage 5.4.2.1 — Robustness, Covariate Sensitivity and Independent Validation",
  paste0("Completed: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  "Dataset: GSE125050; postmortem superior frontal gyrus sorted-cell RNA-seq.",
  paste0("Input: ", RDS_FILE),
  paste0("Raw count matrix: ", nrow(counts), " genes x ", ncol(counts), " GSM libraries."),
  paste0("Independent donors: ", length(unique(samples$donor_id)), "."),
  paste0("Frozen module genes: ", nrow(map), "; all mapped in v1.0.5."),
  paste0("Donors represented in >1 cell type: ", sum(donor_ncell > 1), "."),
  paste0("Age >90 records: ", sum(samples$age_gt90_flag %in% TRUE),
         "; treated as censored category, never converted to exact numeric age."),
  paste0("Known APOE4 carriers: ", sum(samples$apoe4_carrier == "Carrier", na.rm = TRUE),
         "; control carriers: ",
         sum(samples$apoe4_carrier == "Carrier" & samples$diagnosis == "Control",
             na.rm = TRUE), "."),
  "APOE4 decision: no conventional diagnosis+APOE4 covariate model because no APOE4-carrier controls; APOE4-negative subset sensitivity was fitted.",
  "Primary robust model: donor-level edgeR robust quasi-likelihood; diagnosis + PMI; full-feature TMM normalization.",
  "Sensitivity models: unadjusted; censored-age indicator; exact-age complete cases; sex complete cases; joint age+sex complete cases; APOE4-negative subset.",
  "Endothelial influence: leave-one-donor-out robust edgeR QL; per-donor checkpoints.",
  paste0("Donor-blocked cross-celltype interaction status: ", cross_status, "."),
  paste0("Endothelial marker-panel status: ", marker_status,
         "; marker expression is an identity/QC proxy, not a direct purity measurement."),
  "",
  "ENDOTHELIAL CD38 — ROBUST PRIMARY MODEL"
)
if (!is.null(cd38_primary)) {
  report <- c(report,
    paste0("log2FC=", signif(cd38_primary$logFC, 5),
           "; P=", signif(cd38_primary$PValue, 5),
           "; genome-wide BH FDR=",
           signif(cd38_primary$FDR_genomewide_within_celltype, 5),
           "; 59-gene BH q=",
           signif(cd38_primary$FDR_59gene_within_celltype, 5)))
} else {
  report <- c(report, "CD38 endothelial robust-primary result unavailable.")
}
report <- c(report, "", "ENDOTHELIAL CD38 — LEAVE-ONE-DONOR-OUT")
if (nrow(cd38_lodo_sum)) {
  z <- cd38_lodo_sum[1, ]
  report <- c(report,
    paste0("LODO fits=", z$n_LODO_fits,
           "; sign-concordance rate=", signif(z$sign_concordance_rate, 4),
           "; median log2FC=", signif(z$median_LODO_logFC, 5),
           "; range=[", signif(z$min_LODO_logFC, 5), ", ",
           signif(z$max_LODO_logFC, 5), "]."))
} else {
  report <- c(report, "CD38 LODO summary unavailable; inspect LODO logs/checkpoints.")
}
report <- c(report, "", "INTERPRETATION LIMITS",
  "- A robust QL result remains an RNA-expression association, not a measurement of NAD+ concentration or CD38 enzymatic activity.",
  "- Age >90 is censored. Exact-age models exclude these records; the >90 indicator model is a sensitivity analysis with no AD donors in the >90 stratum.",
  "- APOE4 carriers occur only in AD in this cohort; APOE4-negative subset results are sensitivity analyses and may have low AD donor counts in some cell types.",
  "- Donor-blocked interaction tests compare AD effects across cell classes; they are not substitutes for within-cell-class edgeR models.",
  "- Sorted-cell marker panels cannot establish cell purity or prove cell-autonomous expression.",
  "- GSE125050 is SFG AD-vs-Control; it is not the same endpoint as SEA-AD pathology slopes or LEC-minus-HIP contrasts.",
  "- No Result 4 models, SEA-AD pseudobulk matrices, or frozen module assignments were refitted or altered."
)
writeLines(report, file.path(D["reports"], "STAGE5_4_2_1_ANALYSIS_REPORT.txt"))
capture.output(sessionInfo(), file = file.path(D["logs"], "SESSION_INFO.txt"))
logg("Stage 5.4.2.1 completed. Output directory: ", OUT)
logg("Primary and sensitivity tables, LODO checkpoints, donor-blocked contrasts, and QC reports saved.")
