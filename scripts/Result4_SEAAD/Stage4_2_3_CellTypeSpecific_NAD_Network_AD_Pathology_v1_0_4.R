###############################################################################
# RESULT 4 | STAGE 4.2.3 v1.0.4
# Cell-type-specific NAD network remodeling and AD neuropathology association
#
# SOURCE:
#   Stage4_2_2_DonorLevel_Pseudobulk_NAD_Network_v1_0/
#
# ANALYSIS COHORTS:
#   A. Four-region paired cohort:
#      33 donors shared by HIP, ITG, LEC and MTG.
#      Primary cell types: six prespecified populations.
#      >=20 nuclei per donor x celltype x region (primary).
#      >=50 nuclei (sensitivity).
#
#   B. Region-specific pathology cohorts:
#      Use all available donors within each region/cell type, after >=20 nuclei
#      filter. Donor numbers differ by region; models are fitted separately
#      within each region and cell type.
#
# METHODS:
#   - Region effect: edgeR quasi-likelihood GLM, donor fixed effect + region.
#   - Library-size offset: full-transcriptome total_umi from Stage 4.2.2.
#     No TMM normalization is applied to the 59-gene target panel alone.
#   - Pathology association: log2CPM ~ ordinal pathology trend + age + sex
#     + PMI + brain pH; HC3 heteroskedasticity-robust standard errors.
#   - FDR: global BH across tested genes/cell types/regions for each endpoint,
#     plus within celltype-region BH for interpretation.
#
# IMPORTANT:
#   Expression signatures are not NAD+ concentration or metabolic flux.
#   Immune subclass includes Micro-PVM taxonomy and is not pure microglia.
#   PARP-family members have heterogeneous catalytic activities; do not
#   interpret the entire PARP family as uniformly NAD-consuming.
###############################################################################

options(stringsAsFactors = FALSE, scipen = 999)

# ------------------------------- USER SETTINGS -------------------------------

INPUT_DIR <- file.path(
  "@AD8_ROOT@/Result4_CellType_BrainRegion_Contextualization",
  "Stage4_2_2_DonorLevel_Pseudobulk_NAD_Network_v1_0"
)

ABC_ROOT <- "@ABC_ATLAS_ROOT@"

OUT_DIR <- file.path(
  "@AD8_ROOT@/Result4_CellType_BrainRegion_Contextualization",
  "Stage4_2_3_CellTypeSpecific_NAD_Network_AD_Pathology_v1_0"
)

MIN_NUCLEI_PRIMARY <- 20L
MIN_NUCLEI_SENSITIVITY <- 50L
REGIONS <- c("HIP", "ITG", "LEC", "MTG")

PRIMARY_CELLTYPES <- c(
  "Astrocyte",
  "Immune subclass (Micro-PVM-containing taxonomy)",
  "Oligodendrocyte",
  "OPC",
  "Neuronal: Glutamatergic",
  "Neuronal: GABAergic"
)

# ------------------------------- INITIALIZE ----------------------------------

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
LOG <- character(0)

log_msg <- function(...) {
  msg <- paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " | ",
                paste(..., collapse = ""))
  LOG <<- c(LOG, msg)
  cat(msg, "\n")
}

write_csv <- function(x, file) {
  data.table::fwrite(
    data.table::as.data.table(x),
    file.path(OUT_DIR, file),
    na = "",
    bom = TRUE
  )
}

stop_with_log <- function(...) {
  msg <- paste0(..., collapse = "")
  log_msg("STOP: ", msg)
  writeLines(LOG, file.path(OUT_DIR, "99_STAGE4_2_3_STOP_REPORT.txt"),
             useBytes = TRUE)
  stop(msg, call. = FALSE)
}

required_packages <- c(
  "data.table", "edgeR", "limma", "ggplot2", "sandwich", "lmtest"
)
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages)) {
  stop(
    "Missing required R package(s): ",
    paste(missing_packages, collapse = ", "),
    "\nInstall with BiocManager::install(c('edgeR','limma')) and ",
    "install.packages(c('data.table','ggplot2','sandwich','lmtest'))."
  )
}

if (!dir.exists(INPUT_DIR)) stop("INPUT_DIR not found: ", INPUT_DIR)

required_files <- c(
  "00_PRE_SPECIFIED_64_GENE_NAD_PANEL.csv",
  "01_H5AD_SPARSE_MATRIX_PREFLIGHT.csv",
  "02_NAD_GENE_PANEL_VAR_AXIS_MAPPING_BY_REGION.csv",
  "03_COMMON_NAD_GENE_PANEL_ACROSS_FOUR_REGIONS.csv",
  "04_PSEUDOBULK_RAW_COUNTS_ALL_DONORS.csv",
  "06_PSEUDOBULK_LOG2CPM_ALL_DONORS.csv",
  "08_PSEUDOBULK_RAW_COUNTS_4REGION_COMPLETE_MIN20.csv",
  "10_PSEUDOBULK_RAW_COUNTS_4REGION_COMPLETE_MIN50.csv",
  "12_CELLTYPE_DONOR_COVERAGE_FOR_PSEUDOBULK.csv",
  "13_PAIRED_DONOR_AVAILABILITY_BY_CELLTYPE.csv"
)
missing_files <- required_files[
  !file.exists(file.path(INPUT_DIR, required_files))
]
if (length(missing_files)) {
  stop("Required Stage 4.2.2 file(s) missing:\n",
       paste(missing_files, collapse = "\n"))
}

log_msg("Input directory: ", INPUT_DIR)
log_msg("Output directory: ", OUT_DIR)
log_msg("Primary cell types: ", paste(PRIMARY_CELLTYPES, collapse = " | "))

# -------------------------------- LOAD INPUTS ---------------------------------

fread_input <- function(name) {
  data.table::fread(file.path(INPUT_DIR, name), showProgress = FALSE,
                    data.table = TRUE, check.names = FALSE)
}

panel64 <- fread_input("00_PRE_SPECIFIED_64_GENE_NAD_PANEL.csv")
mapping <- fread_input("02_NAD_GENE_PANEL_VAR_AXIS_MAPPING_BY_REGION.csv")
common_genes_dt <- fread_input("03_COMMON_NAD_GENE_PANEL_ACROSS_FOUR_REGIONS.csv")
raw_all <- fread_input("04_PSEUDOBULK_RAW_COUNTS_ALL_DONORS.csv")
log_all <- fread_input("06_PSEUDOBULK_LOG2CPM_ALL_DONORS.csv")
raw_min20 <- fread_input("08_PSEUDOBULK_RAW_COUNTS_4REGION_COMPLETE_MIN20.csv")
raw_min50 <- fread_input("10_PSEUDOBULK_RAW_COUNTS_4REGION_COMPLETE_MIN50.csv")
coverage_stage <- fread_input("12_CELLTYPE_DONOR_COVERAGE_FOR_PSEUDOBULK.csv")
paired_stage <- fread_input("13_PAIRED_DONOR_AVAILABILITY_BY_CELLTYPE.csv")

genes <- as.character(common_genes_dt$gene_symbol)
if (length(genes) < 1L || anyDuplicated(genes)) {
  stop_with_log("Common gene list is empty or duplicated.")
}
if (!all(c("gene_symbol", "module") %in% names(common_genes_dt))) {
  stop_with_log("Common gene table lacks gene_symbol/module.")
}

required_meta <- c(
  "donor_label", "analysis_celltype", "region", "n_nuclei",
  "total_umi", "row_key", "donor_age_value", "donor_sex", "PMI",
  "Brain pH", "Overall AD neuropathological Change", "Thal", "Braak",
  "CERAD score"
)
for (obj_name in c("raw_all", "log_all", "raw_min20", "raw_min50")) {
  obj <- get(obj_name)
  miss <- setdiff(required_meta, names(obj))
  if (length(miss)) {
    stop_with_log(obj_name, " missing metadata columns: ",
                  paste(miss, collapse = ", "))
  }
  miss_genes <- setdiff(genes, names(obj))
  if (length(miss_genes)) {
    stop_with_log(obj_name, " missing gene columns: ",
                  paste(miss_genes, collapse = ", "))
  }
}

if (anyDuplicated(raw_all$row_key) || anyDuplicated(log_all$row_key)) {
  stop_with_log("Duplicate row_key found in all-donor pseudobulk files.")
}
if (!setequal(raw_all$row_key, log_all$row_key)) {
  stop_with_log("Raw counts and log2CPM row_key sets differ.")
}
log_all <- log_all[match(raw_all$row_key, log_all$row_key)]
if (!identical(raw_all$row_key, log_all$row_key)) {
  stop_with_log("Could not align raw counts and log2CPM by row_key.")
}
if (nrow(raw_all) != nrow(log_all)) {
  stop_with_log("Raw counts and log2CPM row counts differ.")
}

# Convert count columns to numeric and validate raw integer counts.
for (g in genes) {
  raw_all[, (g) := as.numeric(get(g))]
  raw_min20[, (g) := as.numeric(get(g))]
  raw_min50[, (g) := as.numeric(get(g))]
  log_all[, (g) := as.numeric(get(g))]
}
count_values <- unlist(raw_all[, ..genes], use.names = FALSE)
if (anyNA(count_values) || any(!is.finite(count_values)) ||
    any(count_values < 0) ||
    any(abs(count_values - round(count_values)) > 1e-6)) {
  stop_with_log("Raw pseudobulk target counts contain NA, negative or non-integer values.")
}
if (any(!is.finite(unlist(log_all[, ..genes], use.names = FALSE)))) {
  stop_with_log("log2CPM matrix contains non-finite expression values.")
}
if (any(raw_all$total_umi <= 0) || any(!is.finite(raw_all$total_umi))) {
  stop_with_log("Invalid total_umi values in all-donor pseudobulk data.")
}
if (anyDuplicated(raw_min20$row_key) || anyDuplicated(raw_min50$row_key)) {
  stop_with_log("Duplicate row_key in paired min20/min50 data.")
}

# Source data audit.
audit <- data.table::data.table(
  item = c(
    "All-donor pseudobulk rows",
    "Unique donors represented across all regions",
    "Unique donor-region pairs",
    "Regions",
    "Pre-specified NAD panel genes",
    "Common genes mapped in all four regions",
    "Unmapped pre-specified genes",
    "Four-region common donors",
    "Primary cell types"
  ),
  value = c(
    nrow(raw_all),
    data.table::uniqueN(raw_all$donor_label),
    data.table::uniqueN(paste(raw_all$donor_label, raw_all$region, sep = "::")),
    paste(sort(unique(raw_all$region)), collapse = ";"),
    nrow(panel64),
    length(genes),
    nrow(panel64) - length(genes),
    data.table::uniqueN(raw_min20$donor_label),
    length(PRIMARY_CELLTYPES)
  )
)
write_csv(audit, "00_STAGE4_2_3_INPUT_AUDIT.csv")

# ------------------------- GENE ALIAS / FUNCTION AUDIT ------------------------

alias_candidates <- data.table::data.table(
  original_panel_symbol = c("PARP5A", "PARP5B", "PARP7", "PARP13", "GPX1"),
  candidate_current_symbol = c("TNKS", "TNKS2", "TIPARP", "ZC3HAV1", "GPX1"),
  nomenclature_note = c(
    "PARP5A is a historical synonym of TNKS",
    "PARP5B is a historical synonym of TNKS2",
    "PARP7 is a historical synonym of TIPARP",
    "PARP13 is also known as ZC3HAV1/ZAP; catalytic activity is inactive/absent in current PARP nomenclature",
    "No alternate symbol is assigned here; exact GPX1 availability requires checking the local gene registry"
  ),
  current_stage42_status = "NOT_IN_CURRENT_59_GENE_PSEUDOBULK_MATRIX",
  automatic_substitution = FALSE,
  extraction_status = "NOT_EXTRACTED; requires verified var-axis mapping and targeted count extraction"
)

gene_registry_path <- file.path(ABC_ROOT, "gene.csv")
if (file.exists(gene_registry_path)) {
  registry <- tryCatch(
    data.table::fread(gene_registry_path, showProgress = FALSE),
    error = function(e) NULL
  )
  if (!is.null(registry)) {
    reg_cols <- names(registry)
    symbol_candidates <- c("gene_symbol", "symbol", "gene_name", "gene_symbols")
    symbol_idx <- match(tolower(symbol_candidates), tolower(reg_cols))
    symbol_idx <- symbol_idx[!is.na(symbol_idx)]
    symbol_col <- if (length(symbol_idx)) reg_cols[symbol_idx[1]] else character(0)
    if (length(symbol_col)) {
      symbol_col <- symbol_col[1]
      registry[, registry_symbol_upper := toupper(trimws(as.character(get(symbol_col))))]
      alias_candidates[, registry_symbol_present :=
        candidate_current_symbol %in% registry$registry_symbol_upper]
      id_candidates <- c("gene_identifier", "gene_id", "ensembl_id", "feature_id")
      id_idx <- match(tolower(id_candidates), tolower(reg_cols))
      id_idx <- id_idx[!is.na(id_idx)]
      id_col <- if (length(id_idx)) reg_cols[id_idx[1]] else character(0)
      if (length(id_col)) {
        id_col <- id_col[1]
        alias_candidates[, candidate_gene_identifier := vapply(
          candidate_current_symbol,
          function(sy) {
            vals <- unique(as.character(
              registry[registry_symbol_upper == toupper(sy), get(id_col)]
            ))
            vals <- vals[!is.na(vals) & nzchar(vals)]
            if (length(vals)) paste(vals, collapse = ";") else NA_character_
          },
          character(1)
        )]
      }
    }
  }
}
if (!"registry_symbol_present" %in% names(alias_candidates)) {
  alias_candidates[, registry_symbol_present := NA]
}
if (!"candidate_gene_identifier" %in% names(alias_candidates)) {
  alias_candidates[, candidate_gene_identifier := NA_character_]
}
write_csv(alias_candidates, "01_UNMAPPED_GENE_ALIAS_AUDIT.csv")

# Functional annotation: avoid treating all PARP-family genes as equivalent
# catalytic NAD consumers.
functional_notes <- data.table::data.table(
  gene_symbol = genes,
  module = common_genes_dt$module[match(genes, common_genes_dt$gene_symbol)],
  functional_interpretation = NA_character_,
  interpretation_caution = NA_character_
)
functional_notes[gene_symbol %in% c("CD38", "BST1"),
  `:=`(
    functional_interpretation = "NAD glycohydrolase/ectoenzyme-associated",
    interpretation_caution = "Transcript abundance does not quantify NADase activity."
  )]
functional_notes[gene_symbol %in% paste0("SIRT", 1:7),
  `:=`(
    functional_interpretation = "NAD-dependent sirtuin family",
    interpretation_caution = "Expression does not establish enzyme activity or NAD availability."
  )]
functional_notes[grepl("^PARP", gene_symbol),
  `:=`(
    functional_interpretation = "PARP/ADP-ribosylation-associated family",
    interpretation_caution = "Catalytic activity differs across family members; do not assume uniform NAD consumption."
  )]
functional_notes[gene_symbol == "PARP13",
  `:=`(
    functional_interpretation = "ZC3HAV1/PARP13-associated RNA antiviral regulator",
    interpretation_caution = "Current nomenclature classifies PARP13 as catalytically inactive; not treated as an active NAD-consuming enzyme."
  )]
functional_notes[gene_symbol %in% c("ENPP1", "NT5E"),
  `:=`(
    functional_interpretation = "Extracellular nucleotide processing/purinergic metabolism",
    interpretation_caution = "Not interpreted as direct intracellular NAD biosynthesis."
  )]
functional_notes[is.na(functional_interpretation),
  `:=`(
    functional_interpretation = "NAD biosynthesis, transport or redox-context gene; see module annotation",
    interpretation_caution = "Transcript-level evidence only."
  )]
write_csv(functional_notes, "02_GENE_FUNCTIONAL_INTERPRETATION_AUDIT.csv")

# ------------------------ PRIMARY EXPRESSION LANDSCAPE ------------------------

raw_primary <- raw_all[
  analysis_celltype %in% PRIMARY_CELLTYPES &
  as.numeric(n_nuclei) >= MIN_NUCLEI_PRIMARY
]
log_primary <- log_all[
  analysis_celltype %in% PRIMARY_CELLTYPES &
  as.numeric(n_nuclei) >= MIN_NUCLEI_PRIMARY
]
if (!nrow(raw_primary)) stop_with_log("No primary cell-type samples pass >=20 nuclei.")

raw_long <- data.table::melt(
  raw_primary,
  id.vars = c("row_key", "donor_label", "analysis_celltype", "region",
              "n_nuclei", "total_umi"),
  measure.vars = genes,
  variable.name = "gene_symbol",
  value.name = "raw_count",
  variable.factor = FALSE
)
log_long <- data.table::melt(
  log_primary,
  id.vars = c("row_key", "donor_label", "analysis_celltype", "region",
              "n_nuclei", "total_umi"),
  measure.vars = genes,
  variable.name = "gene_symbol",
  value.name = "log2CPM",
  variable.factor = FALSE
)
expr_long <- merge(
  raw_long[, .(row_key, gene_symbol, raw_count)],
  log_long[, .(row_key, gene_symbol, log2CPM)],
  by = c("row_key", "gene_symbol"),
  all = FALSE,
  sort = FALSE
)
expr_meta <- unique(raw_primary[, .(
  row_key, donor_label, analysis_celltype, region, n_nuclei, total_umi
)])
expr_long <- merge(expr_long, expr_meta, by = "row_key", all.x = TRUE, sort = FALSE)
expr_long <- merge(
  expr_long,
  common_genes_dt[, .(gene_symbol, module)],
  by = "gene_symbol",
  all.x = TRUE,
  sort = FALSE
)

log_msg("Summarizing gene expression by module, gene, cell type and region.")

# Explicitly stabilize output column types across data.table groups.
# In particular, median(n_nuclei) can be returned as integer for some groups
# and double for others when the input nuclei count is integer-valued.
expression_landscape <- expr_long[, .(
  n_pseudobulk_samples = as.integer(.N),
  n_donors = as.integer(data.table::uniqueN(donor_label)),
  n_detected = as.integer(sum(raw_count > 0)),
  detection_rate_percent = as.numeric(100 * mean(raw_count > 0)),
  mean_log2CPM = as.numeric(mean(log2CPM, na.rm = TRUE)),
  median_log2CPM = as.numeric(stats::median(as.numeric(log2CPM), na.rm = TRUE)),
  sd_log2CPM = as.numeric(stats::sd(as.numeric(log2CPM), na.rm = TRUE)),
  mean_raw_count = as.numeric(mean(raw_count, na.rm = TRUE)),
  median_n_nuclei = as.numeric(stats::median(as.numeric(n_nuclei), na.rm = TRUE))
), by = .(module, gene_symbol, analysis_celltype, region)]
write_csv(expression_landscape, "03_GENE_EXPRESSION_LANDSCAPE_BY_CELLTYPE_REGION.csv")
log_msg("Expression landscape rows: ", nrow(expression_landscape))

# Module score: average gene-wise z-score of group mean log2CPM.
# It is a relative transcript signature, NOT pathway activity or NAD concentration.
group_gene_mean <- expression_landscape[, .(
  mean_log2CPM = mean(mean_log2CPM, na.rm = TRUE)
), by = .(module, gene_symbol, analysis_celltype, region)]
group_gene_mean[, gene_z := {
  sx <- stats::sd(mean_log2CPM, na.rm = TRUE)
  if (!is.finite(sx) || sx == 0) rep(0, .N) else
    (mean_log2CPM - mean(mean_log2CPM, na.rm = TRUE)) / sx
}, by = gene_symbol]

module_landscape <- group_gene_mean[, .(
  n_genes = as.integer(data.table::uniqueN(gene_symbol)),
  module_z_score = as.numeric(mean(gene_z, na.rm = TRUE)),
  median_gene_z = as.numeric(stats::median(as.numeric(gene_z), na.rm = TRUE))
), by = .(module, analysis_celltype, region)]
write_csv(module_landscape, "04_MODULE_RELATIVE_EXPRESSION_SIGNATURES.csv")

# ---------------------- FOUR-REGION PAIRED EDGE R MODELS ----------------------

run_region_models <- function(input_dt, threshold_label) {
  omnibus_list <- list()
  pairwise_list <- list()
  diag_list <- list()

  contrast_matrix <- NULL

  for (ct in PRIMARY_CELLTYPES) {
    nuclei_threshold <- if (threshold_label == "MIN20") {
      MIN_NUCLEI_PRIMARY
    } else {
      MIN_NUCLEI_SENSITIVITY
    }
    d <- data.table::copy(input_dt[
      analysis_celltype == ct &
      region %in% REGIONS &
      as.numeric(n_nuclei) >= nuclei_threshold
    ])

    if (!nrow(d)) next

    # Retain only donors with exactly one row in all four regions.
    donor_cov <- d[, .(
      n_rows = .N,
      n_regions = data.table::uniqueN(region)
    ), by = donor_label]
    eligible <- donor_cov[n_rows == 4L & n_regions == 4L, donor_label]
    d <- d[donor_label %in% eligible]
    d[, region_order_tmp := match(as.character(region), REGIONS)]
    data.table::setorder(d, donor_label, region_order_tmp)
    d[, region_order_tmp := NULL]

    n_donors <- data.table::uniqueN(d$donor_label)
    if (n_donors < 10L || nrow(d) != n_donors * 4L) {
      diag_list[[length(diag_list) + 1L]] <- data.table::data.table(
        threshold = threshold_label, analysis_celltype = ct,
        n_donors = n_donors, n_samples = nrow(d),
        status = "SKIPPED_INSUFFICIENT_OR_INCOMPLETE_PAIRED_DONORS"
      )
      next
    }

    d[, donor_label := factor(donor_label)]
    d[, region := factor(region, levels = REGIONS)]
    design <- stats::model.matrix(~ donor_label + region, data = d)
    if (qr(design)$rank < ncol(design)) {
      diag_list[[length(diag_list) + 1L]] <- data.table::data.table(
        threshold = threshold_label, analysis_celltype = ct,
        n_donors = n_donors, n_samples = nrow(d),
        status = "SKIPPED_RANK_DEFICIENT_DESIGN"
      )
      next
    }

    count_mat <- t(as.matrix(d[, ..genes]))
    storage.mode(count_mat) <- "numeric"
    libsize <- as.numeric(d$total_umi)

    y <- edgeR::DGEList(counts = count_mat, lib.size = libsize)
    y$samples$norm.factors <- 1
    keep <- edgeR::filterByExpr(
      y, design = design, min.count = 5, min.total.count = 15
    )
    n_keep <- sum(keep)
    if (n_keep < 5L) {
      diag_list[[length(diag_list) + 1L]] <- data.table::data.table(
        threshold = threshold_label, analysis_celltype = ct,
        n_donors = n_donors, n_samples = nrow(d),
        n_genes_tested = n_keep,
        status = "SKIPPED_TOO_FEW_EXPRESSED_GENES"
      )
      next
    }

    # Keep the full-transcriptome total_umi library sizes after target-gene
    # filtering. Do NOT recalculate TMM factors on this 59-gene panel.
    y <- y[keep, , keep.lib.sizes = TRUE]
    y$samples$norm.factors <- 1

    fit_obj <- tryCatch({
      y <- edgeR::estimateDisp(y, design, robust = TRUE)
      fit <- edgeR::glmQLFit(y, design, robust = TRUE)
      list(y = y, fit = fit)
    }, error = function(e) e)

    if (inherits(fit_obj, "error")) {
      diag_list[[length(diag_list) + 1L]] <- data.table::data.table(
        threshold = threshold_label, analysis_celltype = ct,
        n_donors = n_donors, n_samples = nrow(d),
        n_genes_tested = n_keep,
        status = paste0("MODEL_ERROR: ", conditionMessage(fit_obj))
      )
      next
    }

    fit <- fit_obj$fit
    region_coef <- grep("^region", colnames(design))
    if (length(region_coef) != 3L) {
      diag_list[[length(diag_list) + 1L]] <- data.table::data.table(
        threshold = threshold_label, analysis_celltype = ct,
        n_donors = n_donors, n_samples = nrow(d),
        n_genes_tested = n_keep,
        status = "SKIPPED_REGION_COEFFICIENTS_NOT_THREE"
      )
      next
    }

    omni_test <- edgeR::glmQLFTest(fit, coef = region_coef)
    omni_tab <- as.data.table(edgeR::topTags(
      omni_test, n = Inf, sort.by = "none"
    )$table, keep.rownames = "gene_symbol")
    omni_tab[, `:=`(
      threshold = threshold_label,
      analysis_celltype = ct,
      n_donors = n_donors,
      n_samples = nrow(d),
      n_genes_tested = n_keep
    )]
    omnibus_list[[length(omnibus_list) + 1L]] <- omni_tab

    cm <- limma::makeContrasts(
      ITG_vs_HIP = regionITG,
      LEC_vs_HIP = regionLEC,
      MTG_vs_HIP = regionMTG,
      ITG_vs_LEC = regionITG - regionLEC,
      ITG_vs_MTG = regionITG - regionMTG,
      LEC_vs_MTG = regionLEC - regionMTG,
      levels = design
    )

    for (cn in colnames(cm)) {
      test <- edgeR::glmQLFTest(fit, contrast = cm[, cn])
      tab <- as.data.table(edgeR::topTags(
        test, n = Inf, sort.by = "none"
      )$table, keep.rownames = "gene_symbol")
      tab[, `:=`(
        threshold = threshold_label,
        analysis_celltype = ct,
        contrast = cn,
        n_donors = n_donors,
        n_samples = nrow(d),
        n_genes_tested = n_keep
      )]
      pairwise_list[[length(pairwise_list) + 1L]] <- tab
    }

    diag_list[[length(diag_list) + 1L]] <- data.table::data.table(
      threshold = threshold_label,
      analysis_celltype = ct,
      n_donors = n_donors,
      n_samples = nrow(d),
      n_genes_input = length(genes),
      n_genes_tested = n_keep,
      residual_df = nrow(design) - ncol(design),
      status = "SUCCESS"
    )
  }

  omnibus <- if (length(omnibus_list)) {
    data.table::rbindlist(omnibus_list, fill = TRUE)
  } else data.table::data.table()

  pairwise <- if (length(pairwise_list)) {
    data.table::rbindlist(pairwise_list, fill = TRUE)
  } else data.table::data.table()

  diagnostics <- if (length(diag_list)) {
    data.table::rbindlist(diag_list, fill = TRUE)
  } else data.table::data.table()

  if (nrow(omnibus)) {
    omnibus[, FDR_global := stats::p.adjust(PValue, method = "BH")]
    omnibus[, FDR_within_celltype := stats::p.adjust(
      PValue, method = "BH"
    ), by = .(analysis_celltype)]
  }
  if (nrow(pairwise)) {
    pairwise[, FDR_global_by_contrast := stats::p.adjust(
      PValue, method = "BH"
    ), by = .(contrast)]
    pairwise[, FDR_within_celltype_contrast := stats::p.adjust(
      PValue, method = "BH"
    ), by = .(analysis_celltype, contrast)]
  }

  list(omnibus = omnibus, pairwise = pairwise, diagnostics = diagnostics)
}

log_msg("Starting paired four-region edgeR models at >=20 nuclei.")
region_min20 <- run_region_models(raw_min20, "MIN20")
write_csv(region_min20$omnibus, "05_REGION_OMNIBUS_EDGER_MIN20.csv")
write_csv(region_min20$pairwise, "06_REGION_PAIRWISE_EDGER_MIN20.csv")
write_csv(region_min20$diagnostics, "07_REGION_MODEL_DIAGNOSTICS_MIN20.csv")

log_msg("Starting paired four-region edgeR sensitivity models at >=50 nuclei.")
region_min50 <- run_region_models(raw_min50, "MIN50")
write_csv(region_min50$omnibus, "08_REGION_OMNIBUS_EDGER_MIN50_SENSITIVITY.csv")
write_csv(region_min50$pairwise, "09_REGION_PAIRWISE_EDGER_MIN50_SENSITIVITY.csv")
write_csv(region_min50$diagnostics, "10_REGION_MODEL_DIAGNOSTICS_MIN50.csv")

# ------------------------- PATHOLOGY SCORE ENCODING ---------------------------

roman_to_integer <- function(x) {
  x <- toupper(trimws(as.character(x)))
  lut <- c("0" = 0, "I" = 1, "II" = 2, "III" = 3,
           "IV" = 4, "V" = 5, "VI" = 6)
  unname(lut[x])
}

encode_pathology_score <- function(x, marker) {
  x <- trimws(as.character(x))
  if (marker == "ADNC") {
    lut <- c("Not AD" = 0, "Low" = 1, "Intermediate" = 2, "High" = 3)
    return(unname(lut[x]))
  }
  if (marker == "Thal") {
    out <- suppressWarnings(as.numeric(sub("^.*?([0-5]).*$", "\\1", x, perl = TRUE)))
    out[!grepl("Thal", x, ignore.case = TRUE)] <- NA_real_
    return(out)
  }
  if (marker == "Braak") {
    token <- sub("^.*Braak[[:space:]]*", "", x, ignore.case = TRUE)
    return(roman_to_integer(token))
  }
  if (marker == "CERAD") {
    lut <- c("Absent" = 0, "Sparse" = 1, "Moderate" = 2, "Frequent" = 3)
    return(unname(lut[x]))
  }
  rep(NA_real_, length(x))
}

pathology_fields <- c(
  ADNC = "Overall AD neuropathological Change",
  Thal = "Thal",
  Braak = "Braak",
  CERAD = "CERAD score"
)

scale_safe <- function(x) {
  x <- as.numeric(x)
  sx <- stats::sd(x, na.rm = TRUE)
  if (!is.finite(sx) || sx == 0) return(rep(0, length(x)))
  as.numeric((x - mean(x, na.rm = TRUE)) / sx)
}

log_msg("Starting AD neuropathology association models.")
log_msg("Pathology loop uses explicit ct_value/region_value scalars; no `..region` lookup.")
# -------------------------- PATHOLOGY ASSOCIATION -----------------------------

pathology_results <- list()
pathology_coverage <- list()
pathology_diagnostics <- list()

for (ct in PRIMARY_CELLTYPES) {
  for (region in REGIONS) {
    # Use uniquely named scalar values instead of the data.table `..` pronoun.
    # The `region` column is also present in log_primary, so the loop value
    # must have a distinct name to avoid NSE lookup ambiguity.
    ct_value <- as.character(ct)
    region_value <- as.character(region)

    log_msg("Pathology stratum: ", ct_value, " / ", region_value)

    d0 <- data.table::copy(log_primary[
      get("analysis_celltype") == ct_value &
      get("region") == region_value
    ])

    if (!nrow(d0)) next
    d0 <- d0[as.numeric(n_nuclei) >= MIN_NUCLEI_PRIMARY]
    if (!nrow(d0)) next
    if (anyDuplicated(d0$donor_label)) {
      stop_with_log("Duplicate donor within pathology stratum: ",
                    ct, " / ", region)
    }

    d0[, age_num := suppressWarnings(as.numeric(donor_age_value))]
    d0[, pmi_num := suppressWarnings(as.numeric(PMI))]
    d0[, ph_num := suppressWarnings(as.numeric(`Brain pH`))]
    sex_col <- if ("donor_sex" %in% names(d0)) "donor_sex" else "donor_gender"
    d0[, sex_factor := factor(get(sex_col))]

    for (marker in names(pathology_fields)) {
      marker_value <- as.character(marker)
      field <- pathology_fields[[marker_value]]
      d <- data.table::copy(d0)
      d[, pathology_score := encode_pathology_score(get(field), marker_value)]
      d <- d[!is.na(pathology_score) &
             is.finite(age_num) & is.finite(pmi_num) & is.finite(ph_num)]
      if (nrow(d) < 20L || data.table::uniqueN(d$pathology_score) < 3L) {
        pathology_diagnostics[[length(pathology_diagnostics) + 1L]] <-
          data.table::data.table(
            analysis_celltype = ct_value, region = region_value, pathology = marker_value,
            n = nrow(d), status = "SKIPPED_LOW_N_OR_FEWER_THAN_3_SCORE_LEVELS"
          )
        next
      }

      d[, age_z := scale_safe(age_num)]
      d[, pmi_z := scale_safe(pmi_num)]
      d[, ph_z := scale_safe(ph_num)]

      terms <- c("pathology_score")
      if (stats::sd(d$age_z) > 0) terms <- c(terms, "age_z")
      if (data.table::uniqueN(d$sex_factor) > 1L) terms <- c(terms, "sex_factor")
      if (stats::sd(d$pmi_z) > 0) terms <- c(terms, "pmi_z")
      if (stats::sd(d$ph_z) > 0) terms <- c(terms, "ph_z")
      fml <- stats::as.formula(paste("YVAL ~", paste(terms, collapse = " + ")))

      for (g in genes) {
        model_data <- data.frame(
          YVAL = as.numeric(d[[g]]),
          pathology_score = d$pathology_score,
          age_z = d$age_z,
          sex_factor = d$sex_factor,
          pmi_z = d$pmi_z,
          ph_z = d$ph_z
        )
        model_data <- model_data[stats::complete.cases(model_data), , drop = FALSE]
        if (nrow(model_data) < 20L ||
            stats::sd(model_data$pathology_score) == 0 ||
            stats::sd(model_data$YVAL) == 0) next

        fit <- tryCatch(stats::lm(fml, data = model_data), error = function(e) e)
        if (inherits(fit, "error")) next
        if (fit$rank < length(stats::coef(fit)) ||
            !("pathology_score" %in% names(stats::coef(fit))) ||
            is.na(stats::coef(fit)[["pathology_score"]])) next

        robust_vcov <- tryCatch(
          sandwich::vcovHC(fit, type = "HC3"),
          error = function(e) NULL
        )
        if (is.null(robust_vcov)) next
        ctst <- tryCatch(
          lmtest::coeftest(fit, vcov. = robust_vcov),
          error = function(e) NULL
        )
        if (is.null(ctst) || !("pathology_score" %in% rownames(ctst))) next

        beta <- as.numeric(ctst["pathology_score", 1])
        se <- as.numeric(ctst["pathology_score", 2])
        stat <- as.numeric(ctst["pathology_score", 3])
        pval <- as.numeric(ctst["pathology_score", 4])

        pathology_results[[length(pathology_results) + 1L]] <-
          data.table::data.table(
            pathology = marker,
            pathology_source_field = field,
            analysis_celltype = ct_value,
            region = region_value,
            gene_symbol = g,
            n_donors = nrow(model_data),
            beta_per_ordinal_step = beta,
            robust_SE_HC3 = se,
            statistic = stat,
            CI95_low = beta - 1.96 * se,
            CI95_high = beta + 1.96 * se,
            PValue = pval,
            R_squared = summary(fit)$r.squared,
            adjusted_R_squared = summary(fit)$adj.r.squared,
            covariates = paste(terms[-1], collapse = " + "),
            status = "SUCCESS"
          )
      }

      pathology_diagnostics[[length(pathology_diagnostics) + 1L]] <-
        data.table::data.table(
          analysis_celltype = ct_value,
          region = region_value,
          pathology = marker_value,
          n = nrow(d),
          n_pathology_levels = data.table::uniqueN(d$pathology_score),
          min_score = min(d$pathology_score),
          max_score = max(d$pathology_score),
          status = "MODEL_STRATUM_EVALUATED"
        )

      coverage_dt <- d[, .(n_donors = .N),
                       by = .(pathology_group = get(field))]
      coverage_dt[, analysis_celltype := ct_value]
      coverage_dt[, region := region_value]
      coverage_dt[, pathology := marker_value]
      pathology_coverage[[length(pathology_coverage) + 1L]] <- coverage_dt
    }
  }
}

path_res <- if (length(pathology_results)) {
  data.table::rbindlist(pathology_results, fill = TRUE)
} else data.table::data.table()

if (nrow(path_res)) {
  path_res[, FDR_global_by_pathology := stats::p.adjust(
    PValue, method = "BH"
  ), by = .(pathology)]
  path_res[, FDR_within_celltype_region := stats::p.adjust(
    PValue, method = "BH"
  ), by = .(pathology, analysis_celltype, region)]
  data.table::setorder(path_res, pathology, PValue)
}
write_csv(path_res, "11_AD_PATHOLOGY_ASSOCIATIONS_HC3.csv")

if (nrow(path_res)) {
  top_hits <- path_res[order(PValue)][seq_len(min(100L, nrow(path_res)))]
} else {
  top_hits <- data.table::data.table()
}
write_csv(top_hits, "12_AD_PATHOLOGY_TOP100_NOMINAL_HITS.csv")

path_cov <- if (length(pathology_coverage)) {
  data.table::rbindlist(pathology_coverage, fill = TRUE)
} else data.table::data.table()
write_csv(path_cov, "13_AD_PATHOLOGY_GROUP_COVERAGE.csv")

path_diag <- if (length(pathology_diagnostics)) {
  data.table::rbindlist(pathology_diagnostics, fill = TRUE)
} else data.table::data.table()
write_csv(path_diag, "14_AD_PATHOLOGY_MODEL_DIAGNOSTICS.csv")

# ----------------------- MIN20 / MIN50 ROBUSTNESS -----------------------------

robustness <- data.table::data.table()
if (nrow(region_min20$pairwise) && nrow(region_min50$pairwise)) {
  a <- region_min20$pairwise[
    , .(analysis_celltype, contrast, gene_symbol,
        logFC_min20 = logFC, P_min20 = PValue,
        FDR_min20 = FDR_global_by_contrast)
  ]
  b <- region_min50$pairwise[
    , .(analysis_celltype, contrast, gene_symbol,
        logFC_min50 = logFC, P_min50 = PValue,
        FDR_min50 = FDR_global_by_contrast)
  ]
  robustness <- merge(
    a, b,
    by = c("analysis_celltype", "contrast", "gene_symbol"),
    all = FALSE
  )
  robustness[, direction_concordant :=
    sign(logFC_min20) == sign(logFC_min50)]
  robustness[, absolute_effect_difference :=
    abs(logFC_min20 - logFC_min50)]
}
write_csv(robustness, "15_REGION_EFFECT_MIN20_MIN50_ROBUSTNESS.csv")

# ------------------------------- FIGURES --------------------------------------

library(ggplot2)

# Short labels for compact figure panels.
ct_short <- c(
  "Astrocyte" = "Astrocyte",
  "Immune subclass (Micro-PVM-containing taxonomy)" = "Immune/Micro-PVM",
  "Oligodendrocyte" = "Oligodendrocyte",
  "OPC" = "OPC",
  "Neuronal: Glutamatergic" = "Glutamatergic",
  "Neuronal: GABAergic" = "GABAergic"
)

expr_plot <- data.table::copy(expression_landscape)
expr_plot[, celltype_short := unname(ct_short[analysis_celltype])]
expr_plot[, celltype_region := paste(celltype_short, region, sep = " | ")]
x_levels <- as.vector(unlist(lapply(
  unname(ct_short[PRIMARY_CELLTYPES]),
  function(x) paste(x, REGIONS, sep = " | ")
)))
expr_plot[, celltype_region := factor(celltype_region, levels = x_levels)]
gene_levels <- common_genes_dt$gene_symbol
expr_plot[, gene_symbol := factor(gene_symbol, levels = rev(gene_levels))]
expr_plot[, gene_z := {
  sx <- stats::sd(mean_log2CPM, na.rm = TRUE)
  if (!is.finite(sx) || sx == 0) rep(0, .N) else
    (mean_log2CPM - mean(mean_log2CPM, na.rm = TRUE)) / sx
}, by = gene_symbol]

p1 <- ggplot(expr_plot, aes(x = celltype_region, y = gene_symbol, fill = gene_z)) +
  geom_tile(color = "white", linewidth = 0.12) +
  facet_grid(module ~ ., scales = "free_y", space = "free_y") +
  scale_fill_gradient2(low = "#3B6FB6", mid = "white", high = "#B33B3B",
                       midpoint = 0, name = "Gene-wise\nz-score") +
  labs(
    title = "Cell-type- and region-resolved NAD-associated expression",
    subtitle = "Mean log2CPM summarized across donor-level pseudobulk samples (>=20 nuclei)",
    x = NULL, y = NULL
  ) +
  theme_bw(base_size = 8) +
  theme(
    panel.grid = element_blank(),
    strip.background = element_rect(fill = "grey92", color = NA),
    strip.text.y = element_text(angle = 0, face = "bold", size = 7),
    axis.text.x = element_text(angle = 55, hjust = 1, vjust = 1, size = 6),
    axis.text.y = element_text(size = 5.5),
    legend.position = "right",
    plot.title = element_text(face = "bold", size = 11),
    plot.subtitle = element_text(size = 8)
  )
ggsave(file.path(OUT_DIR, "Figure4A_NAD_Gene_Expression_Landscape.pdf"),
       p1, width = 13.5, height = 12, units = "in", device = "pdf")
ggsave(file.path(OUT_DIR, "Figure4A_NAD_Gene_Expression_Landscape.png"),
       p1, width = 13.5, height = 12, units = "in", dpi = 300)
ggsave(file.path(OUT_DIR, "Figure4A_NAD_Gene_Expression_Landscape.tiff"),
       p1, width = 13.5, height = 12, units = "in", dpi = 600,
       compression = "lzw")

mod_plot <- data.table::copy(module_landscape)
mod_plot[, celltype_short := unname(ct_short[analysis_celltype])]
mod_plot[, celltype_region := paste(celltype_short, region, sep = " | ")]
mod_plot[, celltype_region := factor(celltype_region, levels = x_levels)]
p2 <- ggplot(mod_plot, aes(x = celltype_region, y = module, fill = module_z_score)) +
  geom_tile(color = "white", linewidth = 0.25) +
  scale_fill_gradient2(low = "#3B6FB6", mid = "white", high = "#B33B3B",
                       midpoint = 0, name = "Mean gene-wise\nz-score") +
  labs(
    title = "Relative NAD-network module expression signatures",
    subtitle = "Exploratory transcript-level scores; not biochemical pathway activity",
    x = NULL, y = NULL
  ) +
  theme_bw(base_size = 9) +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(angle = 55, hjust = 1, size = 7),
    axis.text.y = element_text(size = 8, face = "bold"),
    plot.title = element_text(face = "bold", size = 11),
    plot.subtitle = element_text(size = 8)
  )
ggsave(file.path(OUT_DIR, "Figure4B_NAD_Module_Expression_Signatures.pdf"),
       p2, width = 13, height = 5.5, units = "in", device = "pdf")
ggsave(file.path(OUT_DIR, "Figure4B_NAD_Module_Expression_Signatures.png"),
       p2, width = 13, height = 5.5, units = "in", dpi = 300)
ggsave(file.path(OUT_DIR, "Figure4B_NAD_Module_Expression_Signatures.tiff"),
       p2, width = 13, height = 5.5, units = "in", dpi = 600,
       compression = "lzw")

if (nrow(region_min20$omnibus)) {
  reg_plot <- data.table::copy(region_min20$omnibus)
  reg_plot[, neglog10FDR := -log10(pmax(FDR_global, 1e-12))]
  reg_plot[, gene_symbol := factor(gene_symbol, levels = rev(gene_levels))]
  reg_plot[, analysis_celltype := factor(analysis_celltype,
                                         levels = PRIMARY_CELLTYPES)]
  p3 <- ggplot(reg_plot, aes(x = analysis_celltype, y = gene_symbol,
                             fill = neglog10FDR)) +
    geom_tile(color = "white", linewidth = 0.15) +
    scale_fill_viridis_c(option = "C", name = expression(-log[10](FDR))) +
    labs(
      title = "Paired four-region effects across NAD-associated genes",
      subtitle = "edgeR quasi-likelihood omnibus test; donor included as a blocking factor",
      x = NULL, y = NULL
    ) +
    theme_bw(base_size = 8) +
    theme(
      panel.grid = element_blank(),
      axis.text.x = element_text(angle = 45, hjust = 1, size = 7),
      axis.text.y = element_text(size = 5.5),
      plot.title = element_text(face = "bold", size = 11),
      plot.subtitle = element_text(size = 8)
    )
  ggsave(file.path(OUT_DIR, "Figure4C_Paired_Region_Effects.pdf"),
         p3, width = 9, height = 11, units = "in", device = "pdf")
  ggsave(file.path(OUT_DIR, "Figure4C_Paired_Region_Effects.png"),
         p3, width = 9, height = 11, units = "in", dpi = 300)
  ggsave(file.path(OUT_DIR, "Figure4C_Paired_Region_Effects.tiff"),
         p3, width = 9, height = 11, units = "in", dpi = 600,
         compression = "lzw")
}

if (nrow(path_res)) {
  path_plot <- data.table::copy(path_res[order(PValue)][seq_len(min(40L, .N))])
  path_plot[, hit_label := paste(
    gene_symbol, analysis_celltype, region, pathology, sep = " | "
  )]
  path_plot[, hit_label := factor(hit_label, levels = rev(hit_label))]
  p4 <- ggplot(path_plot, aes(x = beta_per_ordinal_step, y = hit_label,
                              color = pathology)) +
    geom_vline(xintercept = 0, linetype = 2, color = "grey55") +
    geom_segment(aes(x = CI95_low, xend = CI95_high,
                     y = hit_label, yend = hit_label),
                 linewidth = 0.45) +
    geom_point(size = 1.8) +
    labs(
      title = "Top nominal NAD-gene associations with AD neuropathology",
      subtitle = "Adjusted ordinal trend models with HC3 robust confidence intervals; nominal ranking only",
      x = "Adjusted beta per one-category increase in pathology score",
      y = NULL
    ) +
    theme_bw(base_size = 8) +
    theme(
      panel.grid.minor = element_blank(),
      axis.text.y = element_text(size = 5.5),
      plot.title = element_text(face = "bold", size = 11),
      plot.subtitle = element_text(size = 8),
      legend.position = "top"
    )
  ggsave(file.path(OUT_DIR, "Figure4D_AD_Pathology_Association_TopHits.pdf"),
         p4, width = 11, height = 10, units = "in", device = "pdf")
  ggsave(file.path(OUT_DIR, "Figure4D_AD_Pathology_Association_TopHits.png"),
         p4, width = 11, height = 10, units = "in", dpi = 300)
  ggsave(file.path(OUT_DIR, "Figure4D_AD_Pathology_Association_TopHits.tiff"),
         p4, width = 11, height = 10, units = "in", dpi = 600,
         compression = "lzw")
}

if (nrow(robustness)) {
  p5 <- ggplot(robustness, aes(x = logFC_min20, y = logFC_min50)) +
    geom_hline(yintercept = 0, linetype = 2, color = "grey65") +
    geom_vline(xintercept = 0, linetype = 2, color = "grey65") +
    geom_point(aes(color = analysis_celltype), alpha = 0.75, size = 1.5) +
    geom_smooth(method = "lm", se = FALSE, color = "black", linewidth = 0.5) +
    facet_wrap(~ contrast, scales = "free") +
    labs(
      title = "Robustness of paired regional effects to nuclei threshold",
      subtitle = "Comparison of >=20 versus >=50 nuclei per donor-celltype-region",
      x = "log2 fold change (>=20 nuclei)",
      y = "log2 fold change (>=50 nuclei)",
      color = "Cell type"
    ) +
    theme_bw(base_size = 8) +
    theme(
      panel.grid.minor = element_blank(),
      strip.text = element_text(face = "bold", size = 7),
      legend.position = "bottom",
      plot.title = element_text(face = "bold", size = 11),
      plot.subtitle = element_text(size = 8)
    )
  ggsave(file.path(OUT_DIR, "FigureS4A_Region_Effect_Robustness.pdf"),
         p5, width = 12, height = 8, units = "in", device = "pdf")
  ggsave(file.path(OUT_DIR, "FigureS4A_Region_Effect_Robustness.png"),
         p5, width = 12, height = 8, units = "in", dpi = 300)
  ggsave(file.path(OUT_DIR, "FigureS4A_Region_Effect_Robustness.tiff"),
         p5, width = 12, height = 8, units = "in", dpi = 600,
         compression = "lzw")
}

# ------------------------------ FINAL SUMMARY --------------------------------

summary_rows <- data.table::data.table(
  metric = c(
    "Stage 4.2.2 all-donor pseudobulk rows",
    "Unique donors across all regional cohorts",
    "Four-region common donors",
    "Common genes analysed",
    "Primary cell types",
    "Paired region omnibus tests",
    "Paired region pairwise tests",
    "Pathology association tests",
    "Global FDR < 0.05 region omnibus hits",
    "Global FDR < 0.05 pathology hits"
  ),
  value = c(
    nrow(raw_all),
    data.table::uniqueN(raw_all$donor_label),
    data.table::uniqueN(raw_min20$donor_label),
    length(genes),
    length(PRIMARY_CELLTYPES),
    nrow(region_min20$omnibus),
    nrow(region_min20$pairwise),
    nrow(path_res),
    if (nrow(region_min20$omnibus)) sum(region_min20$omnibus$FDR_global < 0.05, na.rm = TRUE) else 0,
    if (nrow(path_res)) sum(path_res$FDR_global_by_pathology < 0.05, na.rm = TRUE) else 0
  )
)
write_csv(summary_rows, "16_STAGE4_2_3_SUMMARY.csv")

report <- c(
  "RESULT 4 | STAGE 4.2.3",
  "Cell-type-specific NAD Network Remodeling and AD Neuropathology Association",
  paste0("Generated: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  "",
  paste0("All-donor pseudobulk rows: ", nrow(raw_all)),
  paste0("Unique donors across regional cohorts: ", data.table::uniqueN(raw_all$donor_label)),
  paste0("Four-region common donors: ", data.table::uniqueN(raw_min20$donor_label)),
  paste0("Common NAD-associated genes analysed: ", length(genes), " / 64"),
  paste0("Primary cell types: ", paste(PRIMARY_CELLTYPES, collapse = "; ")),
  "",
  "COHORT DESIGN:",
  "1. Four-region paired region comparisons use the shared donors in the",
  "   Stage 4.2.2 min20/min50 paired count tables.",
  "2. AD pathology associations are fitted separately within each region",
  "   and cell type, using all available samples with >=20 nuclei.",
  "3. Regional donor counts differ; region-specific samples are not treated",
  "   as a single independent pooled cohort.",
  "",
  "REGION MODELS:",
  "edgeR quasi-likelihood GLMs with donor fixed effects and region terms.",
  "The full-transcriptome total_umi is used as the library-size offset.",
  "No TMM factors are estimated from the 59-gene target panel alone.",
  "",
  "PATHOLOGY MODELS:",
  "Separate HC3-robust linear trend models for ADNC, Thal, Braak and CERAD.",
  "Each model adjusts for age, sex, PMI and brain pH when estimable.",
  "FDR is controlled globally across gene x celltype x region tests within",
  "each pathology endpoint, and locally within celltype-region strata.",
  "",
  "GENE PANEL:",
  "59 genes shared across all four regions were analysed.",
  "Five original panel symbols remain unmapped in Stage 4.2.2 and are listed",
  "in 01_UNMAPPED_GENE_ALIAS_AUDIT.csv. Candidate aliases are not silently",
  "substituted and require confirmation plus targeted count extraction.",
  "Candidate nomenclature: PARP5A/TNKS, PARP5B/TNKS2, PARP7/TIPARP,",
  "PARP13/ZC3HAV1. These are nomenclature candidates, not extracted expression data.",
  "",
  "FUNCTIONAL INTERPRETATION:",
  "PARP-family genes have heterogeneous catalytic activities. PARP13/ZC3HAV1",
  "is not treated as a uniformly active NAD-consuming enzyme.",
  "Module scores are relative transcript-level signatures, not enzyme activity,",
  "NAD+ concentration, NAD+/NADH ratio or metabolic flux.",
  "",
  "PRIMARY CELL TYPES:",
  paste0(" - ", PRIMARY_CELLTYPES),
  "",
  "Review all model diagnostics and FDR-adjusted results before writing Results.",
  "A nominal association is not a confirmed finding.",
  "The direction and magnitude of effects, confidence intervals, sample size,",
  "and sensitivity analyses must be considered together."
)
writeLines(report, file.path(OUT_DIR, "17_STAGE4_2_3_REPORT.txt"), useBytes = TRUE)
writeLines(LOG, file.path(OUT_DIR, "18_EXECUTION_LOG.txt"), useBytes = TRUE)
capture.output(sessionInfo(), file = file.path(OUT_DIR, "19_R_SESSION_INFO.txt"))

cat("\nSTAGE 4.2.3 COMPLETED.\n")
cat("Output directory: ", OUT_DIR, "\n")
cat("Genes analysed: ", length(genes), "\n")
cat("Paired donors: ", data.table::uniqueN(raw_min20$donor_label), "\n")
cat("No causal or biochemical NAD+ inference is made from transcript abundance.\n")
###############################################################################
# END
###############################################################################
