###############################################################################
# RESULT 4 | STAGE 4.2.4.3 v1.0.1
# Method-aware regional NAD network validation and neuropathology interaction
#
# PRIMARY QUESTION
# Does AD neuropathology severity modify the same-platform regional difference
# in NAD/NADP/redox gene expression between hippocampus (HIP) and lateral
# entorhinal cortex (LEC), and is this interaction cell-type-specific?
#
# DESIGN
#   - Biological replicate: donor.
#   - Paired regional contrast: Delta = LEC - HIP within donor.
#   - Exact method requirement: 10xMultiome;GEX in BOTH regions.
#   - Exact enrichment requirement: 70%NeuN+,30%NeuN- in BOTH regions.
#   - Primary threshold: >=20 nuclei per donor x region x cell type.
#   - Sensitivity threshold: >=50 nuclei.
#   - Six prespecified primary cell types; 59 common NAD-panel genes.
#   - Primary pathology endpoint: Overall AD neuropathological Change (ADNC).
#   - Secondary pathology endpoints: Thal, Braak, CERAD.
#   - HC3 robust linear model:
#       (LEC - HIP) expression ~ ordinal pathology + age + sex + PMI + brain pH
#
# INTERPRETATION
#   The pathology coefficient is a difference-in-differences interaction:
#   change in the LEC-HIP expression contrast per one-category increase in
#   pathology score. It is NOT a causal effect and is NOT a direct NAD+
#   concentration, NAD+/NADH ratio, enzyme activity, or metabolic-flux measure.
#
# INPUTS
#   Stage 4.2.2:
#     03_COMMON_NAD_GENE_PANEL_ACROSS_FOUR_REGIONS.csv
#     06_PSEUDOBULK_LOG2CPM_ALL_DONORS.csv
#     07_PSEUDOBULK_SAMPLE_METADATA_WITH_PATHOLOGY.csv
#   Stage 4.2.4.2 v1.0.2:
#     06_EXACT_LIBRARY_PROFILE_BY_PSEUDOBULK_SAMPLE.csv
#     07_PSEUDOBULK_EXACT_LIBRARY_RECONCILIATION.csv
#     11_METHOD_MATCHED_HIP_LEC_LIMMA_RESULTS.csv
#
# NO H5AD is re-read. No pseudobulk extraction is repeated.
###############################################################################

options(stringsAsFactors = FALSE, scipen = 999)

# ------------------------------- USER PATHS ----------------------------------

PB_DIR <- file.path(
  "@AD8_ROOT@/Result4_CellType_BrainRegion_Contextualization",
  "Stage4_2_2_DonorLevel_Pseudobulk_NAD_Network_v1_0"
)

STAGE4242_DIR <- file.path(
  "@AD8_ROOT@/Result4_CellType_BrainRegion_Contextualization",
  "Stage4_2_4_2_Exact_Library_Contribution_and_Method_Confounding_v1_0_2"
)

OUT_DIR <- file.path(
  "@AD8_ROOT@/Result4_CellType_BrainRegion_Contextualization",
  "Stage4_2_4_3_MethodAware_HIP_LEC_NAD_Neuropathology_Interaction_v1_0_1"
)

PRIMARY_CELLTYPES <- c(
  "Astrocyte",
  "Immune subclass (Micro-PVM-containing taxonomy)",
  "Oligodendrocyte",
  "OPC",
  "Neuronal: Glutamatergic",
  "Neuronal: GABAergic"
)

REGIONS <- c("HIP", "LEC")
GENE_PANEL_FILE <- "03_COMMON_NAD_GENE_PANEL_ACROSS_FOUR_REGIONS.csv"
LOGCPM_FILE <- "06_PSEUDOBULK_LOG2CPM_ALL_DONORS.csv"
META_FILE <- "07_PSEUDOBULK_SAMPLE_METADATA_WITH_PATHOLOGY.csv"

PROFILE_FILE <- "06_EXACT_LIBRARY_PROFILE_BY_PSEUDOBULK_SAMPLE.csv"
RECON_FILE <- "07_PSEUDOBULK_EXACT_LIBRARY_RECONCILIATION.csv"
BASELINE_FILE <- "11_METHOD_MATCHED_HIP_LEC_LIMMA_RESULTS.csv"

EXPECTED_METHOD <- "10xMultiome;GEX"
EXPECTED_ENRICHMENT <- "70%NeuN+,30%NeuN-"
THRESHOLDS <- c(MIN20 = 20L, MIN50 = 50L)
MIN_MODEL_N <- 20L
MIN_PATHOLOGY_LEVELS <- 3L

PATHOLOGY_FIELDS <- c(
  ADNC = "Overall AD neuropathological Change",
  Thal = "Thal",
  Braak = "Braak",
  CERAD = "CERAD score"
)

COVARIATE_FIELDS <- c(
  "donor_age_value", "donor_sex", "PMI", "Brain pH"
)

# ------------------------------- INITIALIZE ----------------------------------

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
LOG_FILE <- file.path(OUT_DIR, "00_EXECUTION_LOG.txt")
if (file.exists(LOG_FILE)) file.remove(LOG_FILE)

log_msg <- function(...) {
  z <- paste0(
    format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " | ",
    paste(..., collapse = "")
  )
  cat(z, "\n")
  cat(z, "\n", file = LOG_FILE, append = TRUE)
}

write_csv <- function(x, filename) {
  if (is.null(x) || length(x) == 0L) {
    x <- data.table::data.table()
  }
  x <- data.table::as.data.table(x)
  if (ncol(x) == 0L) {
    x <- data.table::data.table(STATUS = character(), NOTE = character())
  }
  data.table::fwrite(
    x, file.path(OUT_DIR, filename),
    na = "", bom = TRUE
  )
}

stop_with_log <- function(...) {
  msg <- paste0(..., collapse = "")
  log_msg("STOP: ", msg)
  writeLines(
    c("STAGE 4.2.4.3 STOP REPORT", msg, paste0("Time: ", Sys.time())),
    file.path(OUT_DIR, "99_STAGE4_2_4_3_STOP_REPORT.txt"),
    useBytes = TRUE
  )
  stop(msg, call. = FALSE)
}

required_packages <- c("data.table", "sandwich", "lmtest", "ggplot2")
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages)) {
  stop_with_log(
    "Missing R packages: ", paste(missing_packages, collapse = ", "),
    ". Install data.table, sandwich, lmtest, and ggplot2 before running."
  )
}

need_file <- function(path) {
  if (!file.exists(path)) stop_with_log("Required input file not found: ", path)
  invisible(path)
}

input_paths <- c(
  gene_panel = file.path(PB_DIR, GENE_PANEL_FILE),
  log2cpm = file.path(PB_DIR, LOGCPM_FILE),
  sample_metadata = file.path(PB_DIR, META_FILE),
  exact_library_profile = file.path(STAGE4242_DIR, PROFILE_FILE),
  exact_reconciliation = file.path(STAGE4242_DIR, RECON_FILE),
  baseline_HIP_LEC = file.path(STAGE4242_DIR, BASELINE_FILE)
)
invisible(lapply(input_paths, need_file))

log_msg("Stage 4.2.4.3 v1.0 started.")
log_msg("Stage 4.2.2 input: ", PB_DIR)
log_msg("Stage 4.2.4.2 input: ", STAGE4242_DIR)
log_msg("Output: ", OUT_DIR)

# -------------------------------- HELPERS -------------------------------------

norm_chr <- function(x) {
  z <- trimws(as.character(x))
  z[is.na(z) | z == ""] <- NA_character_
  z
}

same_value <- function(a, b) {
  a <- as.character(a)
  b <- as.character(b)
  (is.na(a) & is.na(b)) | (!is.na(a) & !is.na(b) & a == b)
}

scale_safe <- function(x) {
  x <- as.numeric(x)
  sx <- stats::sd(x, na.rm = TRUE)
  if (!is.finite(sx) || sx == 0) return(rep(0, length(x)))
  as.numeric((x - mean(x, na.rm = TRUE)) / sx)
}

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
    out <- suppressWarnings(as.numeric(sub(
      "^.*?([0-5]).*$", "\\1", x, perl = TRUE
    )))
    out[!grepl("Thal", x, ignore.case = TRUE)] <- NA_real_
    return(out)
  }

  if (marker == "Braak") {
    token <- sub(
      "^.*Braak[[:space:]]*", "", x,
      ignore.case = TRUE
    )
    return(roman_to_integer(token))
  }

  if (marker == "CERAD") {
    lut <- c("Absent" = 0, "Sparse" = 1, "Moderate" = 2, "Frequent" = 3)
    return(unname(lut[x]))
  }

  rep(NA_real_, length(x))
}

save_plot <- function(p, stem, width, height) {
  ggplot2::ggsave(
    file.path(OUT_DIR, paste0(stem, ".pdf")),
    p, width = width, height = height, units = "in", device = "pdf"
  )
  ggplot2::ggsave(
    file.path(OUT_DIR, paste0(stem, ".png")),
    p, width = width, height = height, units = "in",
    dpi = 300, bg = "white"
  )
  ggplot2::ggsave(
    file.path(OUT_DIR, paste0(stem, ".tiff")),
    p, width = width, height = height, units = "in",
    dpi = 600, compression = "lzw", bg = "white"
  )
}

# ------------------------------- LOAD INPUTS ---------------------------------

log_msg("Loading Stage 4.2.2 and Stage 4.2.4.2 inputs.")

gene_panel <- data.table::fread(
  input_paths[["gene_panel"]], showProgress = FALSE
)
log_all <- data.table::fread(
  input_paths[["log2cpm"]], showProgress = FALSE,
  check.names = FALSE, encoding = "UTF-8"
)
meta_all <- data.table::fread(
  input_paths[["sample_metadata"]], showProgress = FALSE,
  check.names = FALSE, encoding = "UTF-8"
)
profiles <- data.table::fread(
  input_paths[["exact_library_profile"]], showProgress = FALSE,
  check.names = FALSE, encoding = "UTF-8"
)
recon <- data.table::fread(
  input_paths[["exact_reconciliation"]], showProgress = FALSE,
  check.names = FALSE, encoding = "UTF-8"
)
baseline <- data.table::fread(
  input_paths[["baseline_HIP_LEC"]], showProgress = FALSE,
  check.names = FALSE, encoding = "UTF-8"
)

if (!all(c("gene_symbol", "module") %in% names(gene_panel))) {
  stop_with_log("Common gene panel must contain gene_symbol and module.")
}
GENES <- unique(norm_chr(gene_panel$gene_symbol))
GENES <- GENES[!is.na(GENES)]
if (length(GENES) != 59L || anyDuplicated(GENES)) {
  stop_with_log(
    "Expected 59 unique common NAD-panel genes; found ",
    length(GENES), ". Do not silently change the frozen gene panel."
  )
}

KEY_COLS <- c("donor_label", "region", "analysis_celltype")
PATH_FIELDS <- unname(PATHOLOGY_FIELDS)
REQUIRED_META <- c(
  KEY_COLS, "n_nuclei", "n_libraries", "total_umi", "row_key",
  COVARIATE_FIELDS, PATH_FIELDS
)

missing_meta <- setdiff(REQUIRED_META, names(log_all))
if (length(missing_meta)) {
  stop_with_log(
    "Stage 4.2.2 log2CPM file lacks required metadata: ",
    paste(missing_meta, collapse = " | ")
  )
}
missing_genes <- setdiff(GENES, names(log_all))
if (length(missing_genes)) {
  stop_with_log(
    "Stage 4.2.2 log2CPM file lacks common genes: ",
    paste(missing_genes, collapse = " | ")
  )
}
if (anyDuplicated(log_all$row_key)) {
  stop_with_log("Duplicate row_key in Stage 4.2.2 all-donor log2CPM matrix.")
}
if (anyDuplicated(meta_all$row_key)) {
  stop_with_log("Duplicate row_key in Stage 4.2.2 pathology metadata.")
}
if (!setequal(log_all$row_key, meta_all$row_key)) {
  stop_with_log("Stage 4.2.2 log2CPM and pathology metadata row_key sets differ.")
}

# Confirm pathology and covariate values in the expression matrix agree with
# the separately exported Stage 4.2.2 sample-metadata file.
meta_check_fields <- c(
  KEY_COLS, "n_nuclei", "n_libraries", COVARIATE_FIELDS, PATH_FIELDS
)
meta_match <- meta_all[match(log_all$row_key, meta_all$row_key)]
meta_check <- data.table::rbindlist(lapply(meta_check_fields, function(v) {
  ok <- same_value(log_all[[v]], meta_match[[v]])
  data.table::data.table(
    field = v,
    n_compared = length(ok),
    n_exact_match = sum(ok),
    n_mismatch = sum(!ok),
    status = if (all(ok)) "PASS" else "FAIL"
  )
}), fill = TRUE)
write_csv(meta_check, "00_STAGE4_2_2_METADATA_CROSSCHECK.csv")
if (any(meta_check$n_mismatch > 0L)) {
  stop_with_log("Stage 4.2.2 log2CPM and metadata values do not agree.")
}

profile_required <- c(
  KEY_COLS, "library_labels_exact", "library_method_profile",
  "enrichment_profile", "n_libraries_obs", "n_nuclei_obs"
)
missing_profile <- setdiff(profile_required, names(profiles))
if (length(missing_profile)) {
  stop_with_log(
    "Stage 4.2.4.2 exact profile lacks required fields: ",
    paste(missing_profile, collapse = " | ")
  )
}
if (anyDuplicated(profiles[, ..KEY_COLS])) {
  stop_with_log("Duplicate donor-region-celltype key in exact library profiles.")
}
if (!all(c("group_present_both", "n_nuclei_match", "n_libraries_match") %in%
         names(recon))) {
  stop_with_log("Exact reconciliation file lacks required PASS/FAIL columns.")
}
if (anyNA(recon$group_present_both) ||
    anyNA(recon$n_nuclei_match) ||
    anyNA(recon$n_libraries_match) ||
    any(!recon$group_present_both) ||
    any(!recon$n_nuclei_match) ||
    any(!recon$n_libraries_match)) {
  stop_with_log(
    "Stage 4.2.4.2 exact library reconciliation contains mismatches. ",
    "Resolve Stage 4.2.4.2 before running this interaction analysis."
  )
}

# Exact sample-level reconciliation is repeated here as a defensive check.
merged <- merge(
  log_all,
  profiles[, ..profile_required],
  by = KEY_COLS, all.x = TRUE, sort = FALSE
)
if (nrow(merged) != nrow(log_all) ||
    anyNA(merged$library_method_profile) ||
    anyNA(merged$enrichment_profile)) {
  stop_with_log(
    "Not all Stage 4.2.2 pseudobulk rows have an exact Stage 4.2.4.2 profile."
  )
}
if (anyNA(merged$n_nuclei_obs) ||
    any(as.numeric(merged$n_nuclei) != as.numeric(merged$n_nuclei_obs))) {
  stop_with_log("n_nuclei differs between Stage 4.2.2 and exact H5AD profile.")
}
if (anyNA(merged$n_libraries_obs) ||
    any(as.numeric(merged$n_libraries) != as.numeric(merged$n_libraries_obs))) {
  stop_with_log("n_libraries differs between Stage 4.2.2 and exact H5AD profile.")
}

# Ensure the method/enrichment fields used below are exactly the intended
# normalized categories; no free-text regex inference is performed here.
merged[, `:=`(
  donor_label = norm_chr(donor_label),
  region = toupper(norm_chr(region)),
  analysis_celltype = norm_chr(analysis_celltype),
  library_method_profile = norm_chr(library_method_profile),
  enrichment_profile = norm_chr(enrichment_profile)
)]

# Confirm the Stage 4.2.4.2 baseline results have the expected structure.
baseline_required <- c(
  "threshold", "analysis_celltype", "contrast",
  "gene_symbol", "logFC", "P.Value"
)
if (!all(baseline_required %in% names(baseline))) {
  stop_with_log(
    "Stage 4.2.4.2 method-matched baseline result lacks required columns: ",
    paste(setdiff(baseline_required, names(baseline)), collapse = " | ")
  )
}
baseline <- baseline[contrast == "LEC_vs_HIP"]
if (!nrow(baseline)) {
  stop_with_log("Stage 4.2.4.2 baseline file contains no LEC_vs_HIP results.")
}

# Input audit
audit <- data.table::data.table(
  input_name = names(input_paths),
  input_path = as.character(input_paths),
  exists = file.exists(input_paths),
  n_rows = c(
    nrow(gene_panel), nrow(log_all), nrow(meta_all),
    nrow(profiles), nrow(recon), nrow(baseline)
  ),
  status = "PASS"
)
audit[input_name == "gene_panel",
      note := paste0("Frozen common gene panel: ", length(GENES), " genes")]
audit[input_name == "log2cpm",
      note := "All-donor log2CPM; no H5AD reprocessing"]
audit[input_name == "exact_library_profile",
      note := "Exact H5AD-derived library profile from Stage 4.2.4.2"]
audit[input_name == "exact_reconciliation",
      note := "All exact pseudobulk/library reconciliation flags must pass"]
write_csv(audit, "01_INPUT_AUDIT.csv")

log_msg(
  "Inputs validated: ", nrow(log_all), " pseudobulk rows; ",
  length(GENES), " genes; exact library reconciliation PASS."
)

# -------------------------- PAIRED HIP-LEC COHORT -----------------------------

META_FIELDS <- c(COVARIATE_FIELDS, PATH_FIELDS)

make_paired_cohort <- function(threshold_label, min_nuclei) {
  d0 <- data.table::copy(merged[
    analysis_celltype %in% PRIMARY_CELLTYPES &
      region %in% REGIONS
  ])

  # Retain only the prespecified identical platform and standard enrichment.
  d0 <- d0[
    library_method_profile == EXPECTED_METHOD &
      enrichment_profile == EXPECTED_ENRICHMENT &
      as.numeric(n_nuclei) >= min_nuclei
  ]

  pair_list <- list()
  flow_list <- list()
  delta_list <- list()
  pathology_dist_list <- list()

  for (ct in PRIMARY_CELLTYPES) {
    dct <- data.table::copy(d0[analysis_celltype == ct])
    hip <- data.table::copy(dct[region == "HIP"])
    lec <- data.table::copy(dct[region == "LEC"])

    if (anyDuplicated(hip$donor_label) || anyDuplicated(lec$donor_label)) {
      stop_with_log(
        "Duplicate donor within HIP or LEC for ", ct,
        " at ", threshold_label, "."
      )
    }

    n_pairs_available <- if (nrow(hip) && nrow(lec)) {
      nrow(merge(
        hip[, .(donor_label)], lec[, .(donor_label)],
        by = "donor_label", all = FALSE
      ))
    } else 0L

    flow_list[[length(flow_list) + 1L]] <- data.table::data.table(
      threshold = threshold_label,
      min_nuclei = min_nuclei,
      analysis_celltype = ct,
      n_HIP_samples_method_enrichment = nrow(hip),
      n_LEC_samples_method_enrichment = nrow(lec),
      n_HIP_donors = data.table::uniqueN(hip$donor_label),
      n_LEC_donors = data.table::uniqueN(lec$donor_label),
      n_complete_HIP_LEC_pairs = n_pairs_available
    )

    # A cell type may have no donor represented in both regions at this
    # threshold. Keep it in the flow table, but do not build zero-row
    # delta/pathology tables from scalar metadata values.
    if (n_pairs_available == 0L) {
      log_msg(
        "No complete same-method HIP-LEC pairs for ", ct,
        " at ", threshold_label, "; retaining flow record and skipping models."
      )
      next
    }

    keep_cols <- unique(c("donor_label", "n_nuclei", "n_libraries",
                          "total_umi", META_FIELDS, GENES))
    hip <- hip[, ..keep_cols]
    lec <- lec[, ..keep_cols]

    non_id <- setdiff(names(hip), "donor_label")
    data.table::setnames(
      hip, non_id, paste0(non_id, "_HIP")
    )
    data.table::setnames(
      lec, non_id, paste0(non_id, "_LEC")
    )

    pair <- merge(
      hip, lec, by = "donor_label",
      all = FALSE, sort = TRUE
    )

    # Every included donor must contribute exactly one sample from each region.
    if (anyDuplicated(pair$donor_label)) {
      stop_with_log("Duplicated donor after HIP-LEC pairing for ", ct, ".")
    }

    # Pathology and donor-level covariates must be identical across regions.
    for (v in META_FIELDS) {
      a <- pair[[paste0(v, "_HIP")]]
      b <- pair[[paste0(v, "_LEC")]]
      if (any(!same_value(a, b))) {
        bad <- pair$donor_label[!same_value(a, b)]
        stop_with_log(
          "Donor-level metadata mismatch between HIP and LEC for field ",
          v, " in ", ct, ": ", paste(bad, collapse = ", ")
        )
      }
    }

    pair[, `:=`(
      threshold = threshold_label,
      min_nuclei_threshold = min_nuclei,
      analysis_celltype = ct,
      n_nuclei_HIP = as.numeric(n_nuclei_HIP),
      n_nuclei_LEC = as.numeric(n_nuclei_LEC),
      n_donor_pairs = .N
    )]

    # Create donor-level paired differences for every frozen NAD-panel gene.
    for (g in GENES) {
      pair[, (paste0("DELTA__", g)) :=
             as.numeric(get(paste0(g, "_LEC"))) -
             as.numeric(get(paste0(g, "_HIP")))]
    }

    pair_list[[ct]] <- pair

    # Long paired-difference table (one row per donor x cell type x gene).
    for (g in GENES) {
      delta_list[[length(delta_list) + 1L]] <- data.table::data.table(
        threshold = threshold_label,
        analysis_celltype = ct,
        donor_label = pair$donor_label,
        gene_symbol = g,
        delta_LEC_minus_HIP = as.numeric(pair[[paste0("DELTA__", g)]]),
        n_nuclei_HIP = pair$n_nuclei_HIP,
        n_nuclei_LEC = pair$n_nuclei_LEC,
        age = suppressWarnings(as.numeric(pair[["donor_age_value_HIP"]])),
        sex = as.character(pair[["donor_sex_HIP"]]),
        PMI = suppressWarnings(as.numeric(pair[["PMI_HIP"]])),
        brain_pH = suppressWarnings(as.numeric(pair[["Brain pH_HIP"]])),
        ADNC_raw = as.character(pair[["Overall AD neuropathological Change_HIP"]]),
        Thal_raw = as.character(pair[["Thal_HIP"]]),
        Braak_raw = as.character(pair[["Braak_HIP"]]),
        CERAD_raw = as.character(pair[["CERAD score_HIP"]])
      )
    }

    # Donor-level pathology score coverage for each cell type/threshold.
    donor_path <- data.table::data.table(
      donor_label = pair$donor_label,
      age = suppressWarnings(as.numeric(pair[["donor_age_value_HIP"]])),
      sex = as.character(pair[["donor_sex_HIP"]]),
      PMI = suppressWarnings(as.numeric(pair[["PMI_HIP"]])),
      brain_pH = suppressWarnings(as.numeric(pair[["Brain pH_HIP"]]))
    )
    for (marker in names(PATHOLOGY_FIELDS)) {
      field <- PATHOLOGY_FIELDS[[marker]]
      raw_col <- paste0(field, "_HIP")
      donor_path[, `:=`(
        threshold = threshold_label,
        analysis_celltype = ct,
        pathology = marker,
        pathology_raw = as.character(pair[[raw_col]]),
        pathology_score = encode_pathology_score(
          as.character(pair[[raw_col]]), marker
        )
      )]
      pathology_dist_list[[length(pathology_dist_list) + 1L]] <-
        donor_path[, .(n_donors = .N),
                   by = .(
                     threshold, analysis_celltype, pathology,
                     pathology_raw, pathology_score
                   )]
      donor_path[, c(
        "threshold", "analysis_celltype", "pathology",
        "pathology_raw", "pathology_score"
      ) := NULL]
    }
  }

  list(
    pairs = pair_list,
    flow = data.table::rbindlist(flow_list, fill = TRUE),
    delta = data.table::rbindlist(delta_list, fill = TRUE),
    pathology_distribution = data.table::rbindlist(
      pathology_dist_list, fill = TRUE
    )
  )
}

log_msg("Constructing method-matched HIP-LEC pairs at >=20 nuclei.")
cohort20 <- make_paired_cohort("MIN20", THRESHOLDS[["MIN20"]])
log_msg("Constructing method-matched HIP-LEC pairs at >=50 nuclei.")
cohort50 <- make_paired_cohort("MIN50", THRESHOLDS[["MIN50"]])

flow_all <- data.table::rbindlist(
  list(cohort20$flow, cohort50$flow), fill = TRUE
)
write_csv(flow_all, "02_METHOD_MATCHED_HIP_LEC_COHORT_FLOW.csv")
write_csv(
  cohort20$delta,
  "03_PAIRED_DONOR_DELTA_EXPRESSION_MIN20.csv"
)
write_csv(
  cohort50$delta,
  "04_PAIRED_DONOR_DELTA_EXPRESSION_MIN50.csv"
)
write_csv(
  data.table::rbindlist(
    list(cohort20$pathology_distribution,
         cohort50$pathology_distribution),
    fill = TRUE
  ),
  "05_PATHOLOGY_SCORE_DISTRIBUTION.csv"
)

# ----------------------- PATHOLOGY INTERACTION MODELS -------------------------

fit_interaction_models <- function(cohort, threshold_label) {
  result_list <- list()
  diagnostic_list <- list()

  for (ct in PRIMARY_CELLTYPES) {
    pair <- data.table::copy(cohort$pairs[[ct]])
    if (is.null(pair) || !nrow(pair)) next

    for (marker in names(PATHOLOGY_FIELDS)) {
      field <- PATHOLOGY_FIELDS[[marker]]
      raw_col <- paste0(field, "_HIP")
      score <- encode_pathology_score(pair[[raw_col]], marker)

      for (g in GENES) {
        delta <- as.numeric(pair[[paste0("DELTA__", g)]])
        model_data <- data.frame(
          donor_label = as.character(pair$donor_label),
          delta = delta,
          pathology_score = as.numeric(score),
          age_num = suppressWarnings(as.numeric(
            pair[["donor_age_value_HIP"]]
          )),
          sex_factor = factor(pair[["donor_sex_HIP"]]),
          pmi_num = suppressWarnings(as.numeric(pair[["PMI_HIP"]])),
          ph_num = suppressWarnings(as.numeric(pair[["Brain pH_HIP"]]))
        )
        model_data <- model_data[stats::complete.cases(model_data), , drop = FALSE]

        status <- "SUCCESS"
        reason <- "Model fitted."
        beta <- se <- stat <- pval <- ci_low <- ci_high <- NA_real_
        r2 <- adj_r2 <- max_cook <- NA_real_
        n_influential <- NA_integer_
        max_cook_donor <- NA_character_
        spearman_rho <- spearman_p <- NA_real_
        residual_df <- NA_real_
        model_rank <- NA_integer_
        n_levels <- if (nrow(model_data)) {
          data.table::uniqueN(model_data$pathology_score)
        } else 0L

        if (nrow(model_data) < MIN_MODEL_N) {
          status <- "SKIPPED_LOW_N"
          reason <- paste0("Complete-case n < ", MIN_MODEL_N, ".")
        } else if (n_levels < MIN_PATHOLOGY_LEVELS) {
          status <- "SKIPPED_LOW_PATHOLOGY_VARIATION"
          reason <- paste0(
            "Fewer than ", MIN_PATHOLOGY_LEVELS,
            " observed ordinal pathology levels."
          )
        } else if (!is.finite(stats::sd(model_data$delta)) ||
                   stats::sd(model_data$delta) == 0) {
          status <- "SKIPPED_ZERO_DELTA_VARIANCE"
          reason <- "Paired expression difference has zero variance."
        } else {
          model_data$age_z <- scale_safe(model_data$age_num)
          model_data$pmi_z <- scale_safe(model_data$pmi_num)
          model_data$ph_z <- scale_safe(model_data$ph_num)

          terms <- "pathology_score"
          if (is.finite(stats::sd(model_data$age_z)) &&
              stats::sd(model_data$age_z) > 0) {
            terms <- c(terms, "age_z")
          }
          if (data.table::uniqueN(model_data$sex_factor) > 1L) {
            terms <- c(terms, "sex_factor")
          }
          if (is.finite(stats::sd(model_data$pmi_z)) &&
              stats::sd(model_data$pmi_z) > 0) {
            terms <- c(terms, "pmi_z")
          }
          if (is.finite(stats::sd(model_data$ph_z)) &&
              stats::sd(model_data$ph_z) > 0) {
            terms <- c(terms, "ph_z")
          }

          fml <- stats::as.formula(
            paste("delta ~", paste(terms, collapse = " + "))
          )
          design <- stats::model.matrix(fml, data = model_data)
          model_rank <- qr(design)$rank

          if (model_rank < ncol(design)) {
            status <- "SKIPPED_RANK_DEFICIENT"
            reason <- "Covariate-adjusted design matrix is rank deficient."
          } else {
            fit <- tryCatch(
              stats::lm(fml, data = model_data),
              error = function(e) e
            )

            if (inherits(fit, "error")) {
              status <- "MODEL_FIT_ERROR"
              reason <- conditionMessage(fit)
            } else {
              vc <- tryCatch(
                sandwich::vcovHC(fit, type = "HC3"),
                error = function(e) NULL
              )
              ctst <- if (!is.null(vc)) {
                tryCatch(
                  lmtest::coeftest(fit, vcov. = vc),
                  error = function(e) NULL
                )
              } else NULL

              if (is.null(ctst) ||
                  !("pathology_score" %in% rownames(ctst))) {
                status <- "HC3_INFERENCE_FAILED"
                reason <- "Could not obtain HC3 robust pathology coefficient."
              } else {
                beta <- as.numeric(ctst["pathology_score", 1])
                se <- as.numeric(ctst["pathology_score", 2])
                stat <- as.numeric(ctst["pathology_score", 3])
                pval <- as.numeric(ctst["pathology_score", 4])
                if (!is.finite(pval) || pval < 0) pval <- NA_real_
                if (is.finite(pval) && pval == 0) {
                  pval <- .Machine$double.xmin
                }

                residual_df <- stats::df.residual(fit)
                crit <- if (is.finite(residual_df) && residual_df > 0) {
                  stats::qt(0.975, df = residual_df)
                } else NA_real_
                ci_low <- beta - crit * se
                ci_high <- beta + crit * se
                r2 <- summary(fit)$r.squared
                adj_r2 <- summary(fit)$adj.r.squared

                cooks <- tryCatch(stats::cooks.distance(fit),
                                  error = function(e) numeric(0))
                if (length(cooks) && any(is.finite(cooks))) {
                  imax <- which.max(cooks)
                  max_cook <- as.numeric(cooks[imax])
                  max_cook_donor <- model_data$donor_label[imax]
                  n_influential <- sum(cooks > 4 / nrow(model_data),
                                       na.rm = TRUE)
                }

                sp <- tryCatch(
                  suppressWarnings(stats::cor.test(
                    model_data$delta,
                    model_data$pathology_score,
                    method = "spearman",
                    exact = FALSE
                  )),
                  error = function(e) NULL
                )
                if (!is.null(sp)) {
                  spearman_rho <- as.numeric(sp$estimate)
                  spearman_p <- as.numeric(sp$p.value)
                }
              }
            }
          }
        }

        diagnostic_list[[length(diagnostic_list) + 1L]] <-
          data.table::data.table(
            threshold = threshold_label,
            analysis_celltype = ct,
            pathology = marker,
            gene_symbol = g,
            n_donors_complete = nrow(model_data),
            n_pathology_levels = n_levels,
            model_rank = model_rank,
            residual_df = residual_df,
            max_Cooks_distance = max_cook,
            max_Cooks_donor = max_cook_donor,
            n_Cooks_gt_4_over_n = n_influential,
            status = status,
            reason = reason
          )

        if (status == "SUCCESS") {
          result_list[[length(result_list) + 1L]] <-
            data.table::data.table(
              threshold = threshold_label,
              pathology_role = if (marker == "ADNC") "PRIMARY" else "SECONDARY",
              pathology = marker,
              pathology_source_field = field,
              analysis_celltype = ct,
              gene_symbol = g,
              n_donors = nrow(model_data),
              n_pathology_levels = n_levels,
              beta_interaction_LECminusHIP_per_ordinal_step = beta,
              robust_SE_HC3 = se,
              statistic = stat,
              CI95_low = ci_low,
              CI95_high = ci_high,
              PValue = pval,
              Spearman_rho_unadjusted = spearman_rho,
              Spearman_P_unadjusted = spearman_p,
              mean_delta_LECminusHIP = mean(model_data$delta),
              median_delta_LECminusHIP = stats::median(model_data$delta),
              R_squared = r2,
              adjusted_R_squared = adj_r2,
              max_Cooks_distance = max_cook,
              max_Cooks_donor = max_cook_donor,
              n_Cooks_gt_4_over_n = n_influential,
              covariates = paste(terms[-1], collapse = " + "),
              status = "SUCCESS"
            )
        }
      }
    }
  }

  results <- if (length(result_list)) {
    data.table::rbindlist(result_list, fill = TRUE)
  } else data.table::data.table()

  if (nrow(results)) {
    # Strict global family: all successfully estimated genes x cell types x
    # four neuropathology endpoints within this threshold.
    results[, FDR_global_all_pathologies := stats::p.adjust(
      PValue, method = "BH"
    )]
    # Endpoint-wise family, matching the Stage 4.2.3 reporting convention.
    results[, FDR_global_by_pathology := stats::p.adjust(
      PValue, method = "BH"
    ), by = .(pathology)]
    # Cell-type-specific endpoint family.
    results[, FDR_within_celltype_pathology := stats::p.adjust(
      PValue, method = "BH"
    ), by = .(pathology, analysis_celltype)]
    data.table::setorder(results, pathology, PValue)
  }

  diagnostics <- if (length(diagnostic_list)) {
    data.table::rbindlist(diagnostic_list, fill = TRUE)
  } else data.table::data.table()

  list(results = results, diagnostics = diagnostics)
}

log_msg("Fitting HC3 neuropathology interaction models for MIN20.")
fit20 <- fit_interaction_models(cohort20, "MIN20")
log_msg("Fitting HC3 neuropathology interaction models for MIN50.")
fit50 <- fit_interaction_models(cohort50, "MIN50")

write_csv(fit20$results, "06_NEUROPATHOLOGY_INTERACTION_HC3_MIN20.csv")
write_csv(fit50$results, "07_NEUROPATHOLOGY_INTERACTION_HC3_MIN50.csv")
write_csv(
  data.table::rbindlist(
    list(fit20$diagnostics, fit50$diagnostics), fill = TRUE
  ),
  "08_INTERACTION_MODEL_DIAGNOSTICS.csv"
)

# -------------------------- MIN20 / MIN50 ROBUSTNESS --------------------------

robustness <- data.table::data.table()
if (nrow(fit20$results) && nrow(fit50$results)) {
  a <- fit20$results[, .(
    pathology, analysis_celltype, gene_symbol,
    beta_MIN20 = beta_interaction_LECminusHIP_per_ordinal_step,
    P_MIN20 = PValue,
    FDR_MIN20 = FDR_global_all_pathologies,
    n_MIN20 = n_donors
  )]
  b <- fit50$results[, .(
    pathology, analysis_celltype, gene_symbol,
    beta_MIN50 = beta_interaction_LECminusHIP_per_ordinal_step,
    P_MIN50 = PValue,
    FDR_MIN50 = FDR_global_all_pathologies,
    n_MIN50 = n_donors
  )]
  robustness <- merge(
    a, b,
    by = c("pathology", "analysis_celltype", "gene_symbol"),
    all = FALSE
  )
  robustness[, `:=`(
    direction_concordant = sign(beta_MIN20) == sign(beta_MIN50),
    absolute_beta_difference = abs(beta_MIN20 - beta_MIN50),
    FDR_significant_both = FDR_MIN20 < 0.05 & FDR_MIN50 < 0.05
  )]
}
write_csv(robustness, "09_MIN20_MIN50_INTERACTION_ROBUSTNESS.csv")

# ------------------- RECONCILIATION WITH STAGE 4.2.4.2 ------------------------

baseline_summary <- data.table::rbindlist(list(
  cohort20$delta[, .(
    threshold = "MIN20",
    mean_delta_LECminusHIP = mean(delta_LEC_minus_HIP, na.rm = TRUE),
    n_pairs = data.table::uniqueN(donor_label)
  ), by = .(analysis_celltype, gene_symbol)],
  cohort50$delta[, .(
    threshold = "MIN50",
    mean_delta_LECminusHIP = mean(delta_LEC_minus_HIP, na.rm = TRUE),
    n_pairs = data.table::uniqueN(donor_label)
  ), by = .(analysis_celltype, gene_symbol)]
), fill = TRUE)

base_check <- baseline[, .(
  threshold,
  analysis_celltype,
  gene_symbol,
  baseline_logFC_LEC_vs_HIP = as.numeric(logFC),
  baseline_P = as.numeric(P.Value),
  baseline_FDR = if ("FDR_global_six_celltypes" %in% names(baseline)) {
    as.numeric(FDR_global_six_celltypes)
  } else if ("adj.P.Val" %in% names(baseline)) {
    as.numeric(adj.P.Val)
  } else NA_real_,
  baseline_n_pairs = if ("n_donor_pairs" %in% names(baseline)) {
    as.numeric(n_donor_pairs)
  } else NA_real_
)]

baseline_reconciliation <- merge(
  baseline_summary, base_check,
  by = c("threshold", "analysis_celltype", "gene_symbol"),
  all = FALSE
)
if (nrow(baseline_reconciliation)) {
  baseline_reconciliation[, `:=`(
    direction_concordant =
      sign(mean_delta_LECminusHIP) == sign(baseline_logFC_LEC_vs_HIP),
    absolute_effect_difference =
      abs(mean_delta_LECminusHIP - baseline_logFC_LEC_vs_HIP)
  )]
}
write_csv(
  baseline_reconciliation,
  "10_STAGE4_2_4_2_BASELINE_EFFECT_RECONCILIATION.csv"
)

baseline_recon_summary <- if (nrow(baseline_reconciliation)) {
  baseline_reconciliation[, .(
    n_gene_celltype_pairs = .N,
    direction_concordance = mean(direction_concordant, na.rm = TRUE),
    median_absolute_effect_difference =
      stats::median(absolute_effect_difference, na.rm = TRUE),
    mean_absolute_effect_difference =
      mean(absolute_effect_difference, na.rm = TRUE),
    Pearson_r = if (.N >= 3L &&
                    stats::sd(mean_delta_LECminusHIP) > 0 &&
                    stats::sd(baseline_logFC_LEC_vs_HIP) > 0) {
      stats::cor(mean_delta_LECminusHIP,
                 baseline_logFC_LEC_vs_HIP,
                 use = "complete.obs")
    } else NA_real_,
    Spearman_rho = if (.N >= 3L) {
      suppressWarnings(stats::cor(
        mean_delta_LECminusHIP,
        baseline_logFC_LEC_vs_HIP,
        method = "spearman",
        use = "complete.obs"
      ))
    } else NA_real_
  ), by = .(threshold, analysis_celltype)]
} else data.table::data.table()
write_csv(
  baseline_recon_summary,
  "11_STAGE4_2_4_2_BASELINE_RECONCILIATION_SUMMARY.csv"
)

# ---------------------- PATHOLOGY SCORE CORRELATION --------------------------

pathology_cor <- data.table::data.table()
if (length(cohort20$pairs)) {
  nonempty_pairs <- cohort20$pairs[
    vapply(cohort20$pairs, function(z) !is.null(z) && nrow(z) > 0L, logical(1))
  ]
  anchor <- if (length(nonempty_pairs)) nonempty_pairs[[1L]] else NULL
  if (!is.null(anchor) && nrow(anchor)) {
    pdat <- data.frame(
      ADNC = encode_pathology_score(
        anchor[["Overall AD neuropathological Change_HIP"]], "ADNC"
      ),
      Thal = encode_pathology_score(anchor[["Thal_HIP"]], "Thal"),
      Braak = encode_pathology_score(anchor[["Braak_HIP"]], "Braak"),
      CERAD = encode_pathology_score(anchor[["CERAD score_HIP"]], "CERAD")
    )
    cm <- suppressWarnings(stats::cor(
      pdat, use = "pairwise.complete.obs", method = "spearman"
    ))
    pathology_cor <- data.table::as.data.table(
      as.data.frame(as.table(cm))
    )
    data.table::setnames(
      pathology_cor,
      c("Var1", "Var2", "Freq"),
      c("pathology_1", "pathology_2", "rho")
    )
  }
}
write_csv(pathology_cor, "12_PATHOLOGY_SCORE_SPEARMAN_CORRELATION.csv")

# ----------------------------- FDR SUMMARY ------------------------------------

all_results <- data.table::rbindlist(
  list(fit20$results, fit50$results), fill = TRUE
)
fdr_summary <- if (nrow(all_results)) {
  all_results[, .(
    n_tests = .N,
    n_FDR_global_all_lt_005 =
      sum(FDR_global_all_pathologies < 0.05, na.rm = TRUE),
    n_FDR_by_pathology_lt_005 =
      sum(FDR_global_by_pathology < 0.05, na.rm = TRUE),
    n_FDR_within_celltype_lt_005 =
      sum(FDR_within_celltype_pathology < 0.05, na.rm = TRUE),
    n_FDR_global_all_lt_010 =
      sum(FDR_global_all_pathologies < 0.10, na.rm = TRUE),
    minimum_P = min(PValue, na.rm = TRUE),
    minimum_FDR_global_all =
      min(FDR_global_all_pathologies, na.rm = TRUE),
    minimum_FDR_by_pathology =
      min(FDR_global_by_pathology, na.rm = TRUE)
  ), by = .(threshold, pathology, pathology_role)]
} else data.table::data.table()
write_csv(fdr_summary, "13_INTERACTION_FDR_SUMMARY.csv")

top_hits <- if (nrow(fit20$results)) {
  fit20$results[order(PValue), head(.SD, 10L), by = .(pathology)]
} else data.table::data.table()
write_csv(top_hits, "14_MIN20_TOP_NOMINAL_INTERACTION_HITS.csv")

# ------------------------------- FIGURES --------------------------------------

if (nrow(fit20$results)) {
  forest <- fit20$results[
    order(PValue), head(.SD, 8L), by = .(pathology)
  ]
  forest[, celltype_short := data.table::fifelse(
    analysis_celltype == "Immune subclass (Micro-PVM-containing taxonomy)",
    "Immune/Micro-PVM",
    data.table::fifelse(
      analysis_celltype == "Neuronal: Glutamatergic", "Glutamatergic",
      data.table::fifelse(
        analysis_celltype == "Neuronal: GABAergic", "GABAergic",
        analysis_celltype
      )
    )
  )]
  forest[, interaction_label := paste(
    gene_symbol, celltype_short, sep = " | "
  )]
  forest[, interaction_label := factor(
    interaction_label,
    levels = rev(unique(interaction_label))
  )]
  forest[, FDR_status := ifelse(
    FDR_global_all_pathologies < 0.05, "Global FDR < 0.05",
    "Not global FDR-significant"
  )]

  p_forest <- ggplot2::ggplot(
    forest,
    ggplot2::aes(
      x = beta_interaction_LECminusHIP_per_ordinal_step,
      y = interaction_label,
      colour = FDR_status
    )
  ) +
    ggplot2::geom_vline(
      xintercept = 0, linetype = 2,
      colour = "grey55", linewidth = 0.4
    ) +
    ggplot2::geom_segment(
      ggplot2::aes(
        x = CI95_low, xend = CI95_high,
        y = interaction_label, yend = interaction_label
      ),
      linewidth = 0.55
    ) +
    ggplot2::geom_point(size = 2.0) +
    ggplot2::facet_wrap(~ pathology, scales = "free_y", ncol = 2) +
    ggplot2::scale_colour_manual(values = c(
      "Global FDR < 0.05" = "#B2182B",
      "Not global FDR-significant" = "#4C78A8"
    )) +
    ggplot2::labs(
      title = "Neuropathology modifies the same-platform HIP–LEC NAD-gene contrast",
      subtitle = paste(
        "Top eight nominal interactions per pathology; Δ = LEC − HIP;",
        "HC3-adjusted models; exploratory ranking unless FDR-supported"
      ),
      x = "Change in (LEC − HIP) log2CPM per ordinal pathology step",
      y = NULL, colour = NULL
    ) +
    ggplot2::theme_bw(base_size = 9) +
    ggplot2::theme(
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major.y = ggplot2::element_blank(),
      strip.background = ggplot2::element_rect(
        fill = "grey92", colour = NA
      ),
      strip.text = ggplot2::element_text(face = "bold"),
      axis.text.y = ggplot2::element_text(size = 7),
      legend.position = "bottom",
      plot.title = ggplot2::element_text(face = "bold", size = 11),
      plot.subtitle = ggplot2::element_text(size = 8)
    )
  save_plot(
    p_forest,
    "Figure4E_HIP_LEC_Neuropathology_Interaction_Forest",
    width = 13.5, height = 10
  )

  heat <- data.table::copy(fit20$results)
  heat[, signed_log10FDR := sign(
    beta_interaction_LECminusHIP_per_ordinal_step
  ) * pmin(
    -log10(pmax(FDR_global_all_pathologies, 1e-300)), 6
  )]
  heat[, analysis_celltype := factor(
    analysis_celltype, levels = PRIMARY_CELLTYPES
  )]
  heat[, gene_symbol := factor(
    gene_symbol, levels = rev(GENES)
  )]

  p_heat <- ggplot2::ggplot(
    heat,
    ggplot2::aes(
      x = analysis_celltype, y = gene_symbol,
      fill = signed_log10FDR
    )
  ) +
    ggplot2::geom_tile(
      colour = "white", linewidth = 0.12
    ) +
    ggplot2::facet_wrap(~ pathology, ncol = 2) +
    ggplot2::scale_fill_gradient2(
      low = "#2166AC", mid = "white", high = "#B2182B",
      midpoint = 0, limits = c(-6, 6),
      name = "Signed -log10\n(global FDR)"
    ) +
    ggplot2::labs(
      title = "Cell-type-resolved neuropathology interaction map",
      subtitle = paste(
        "Colour sign indicates the direction of pathology-associated change",
        "in the LEC − HIP expression contrast"
      ),
      x = NULL, y = NULL
    ) +
    ggplot2::theme_bw(base_size = 7) +
    ggplot2::theme(
      panel.grid = ggplot2::element_blank(),
      strip.background = ggplot2::element_rect(
        fill = "grey92", colour = NA
      ),
      strip.text = ggplot2::element_text(face = "bold"),
      axis.text.x = ggplot2::element_text(
        angle = 45, hjust = 1, size = 6
      ),
      axis.text.y = ggplot2::element_text(size = 5.5),
      legend.position = "right",
      plot.title = ggplot2::element_text(face = "bold", size = 11),
      plot.subtitle = ggplot2::element_text(size = 8)
    )
  save_plot(
    p_heat,
    "FigureS4D_NAD_Neuropathology_Interaction_Heatmap",
    width = 14, height = 14
  )
}

if (nrow(robustness)) {
  p_robust <- ggplot2::ggplot(
    robustness,
    ggplot2::aes(
      x = beta_MIN20, y = beta_MIN50,
      colour = FDR_significant_both
    )
  ) +
    ggplot2::geom_hline(
      yintercept = 0, colour = "grey80", linewidth = 0.35
    ) +
    ggplot2::geom_vline(
      xintercept = 0, colour = "grey80", linewidth = 0.35
    ) +
    ggplot2::geom_abline(
      intercept = 0, slope = 1,
      linetype = 2, colour = "grey35"
    ) +
    ggplot2::geom_point(alpha = 0.75, size = 1.5) +
    ggplot2::facet_wrap(~ pathology, scales = "free") +
    ggplot2::scale_colour_manual(values = c(
      "FALSE" = "#7A8C99", "TRUE" = "#B2182B"
    )) +
    ggplot2::labs(
      title = "Sensitivity of neuropathology interaction estimates to nuclei threshold",
      subtitle = "MIN20 primary analysis versus MIN50 sensitivity analysis",
      x = "HC3 interaction coefficient (MIN20)",
      y = "HC3 interaction coefficient (MIN50)",
      colour = "FDR < 0.05\nin both"
    ) +
    ggplot2::theme_bw(base_size = 9) +
    ggplot2::theme(
      panel.grid.minor = ggplot2::element_blank(),
      legend.position = "bottom",
      plot.title = ggplot2::element_text(face = "bold", size = 11)
    )
  save_plot(
    p_robust,
    "FigureS4E_MIN20_MIN50_Interaction_Robustness",
    width = 11, height = 8
  )
}

if (nrow(baseline_reconciliation)) {
  p_base <- ggplot2::ggplot(
    baseline_reconciliation,
    ggplot2::aes(
      x = baseline_logFC_LEC_vs_HIP,
      y = mean_delta_LECminusHIP
    )
  ) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey80") +
    ggplot2::geom_vline(xintercept = 0, colour = "grey80") +
    ggplot2::geom_abline(
      intercept = 0, slope = 1,
      linetype = 2, colour = "grey35"
    ) +
    ggplot2::geom_point(alpha = 0.7, size = 1.5) +
    ggplot2::facet_grid(threshold ~ analysis_celltype, scales = "free") +
    ggplot2::labs(
      title = "Reconciliation with the Stage 4.2.4.2 paired limma contrast",
      subtitle = "Stage 4.2.4.3 donor-level mean difference versus prior limma logFC",
      x = "Stage 4.2.4.2 limma logFC (LEC vs HIP)",
      y = "Stage 4.2.4.3 mean paired difference (LEC − HIP)"
    ) +
    ggplot2::theme_bw(base_size = 7) +
    ggplot2::theme(
      panel.grid.minor = ggplot2::element_blank(),
      strip.text.x = ggplot2::element_text(size = 6),
      axis.text = ggplot2::element_text(size = 6),
      plot.title = ggplot2::element_text(face = "bold", size = 10)
    )
  save_plot(
    p_base,
    "FigureS4F_HIP_LEC_Baseline_Effect_Reconciliation",
    width = 16, height = 8
  )
}

# ------------------------------- REPORT ---------------------------------------

n_sig20 <- if (nrow(fit20$results)) {
  sum(fit20$results$FDR_global_all_pathologies < 0.05, na.rm = TRUE)
} else 0L
n_sig50 <- if (nrow(fit50$results)) {
  sum(fit50$results$FDR_global_all_pathologies < 0.05, na.rm = TRUE)
} else 0L

flow_lines <- if (nrow(flow_all)) {
  apply(as.data.frame(flow_all), 1, function(z) {
    paste0(
      z[["threshold"]], " | ", z[["analysis_celltype"]],
      " | HIP=", z[["n_HIP_samples_method_enrichment"]],
      " | LEC=", z[["n_LEC_samples_method_enrichment"]],
      " | paired=", z[["n_complete_HIP_LEC_pairs"]]
    )
  })
} else "No eligible paired samples."

report <- c(
  "RESULT 4 | STAGE 4.2.4.3 v1.0.1",
  "Method-aware Regional NAD Network Validation and Neuropathology Interaction Analysis",
  paste0("Run time: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  "",
  "PRIMARY DESIGN:",
  "Paired same-platform HIP versus LEC comparison.",
  paste0("Required method: ", EXPECTED_METHOD),
  paste0("Required enrichment: ", EXPECTED_ENRICHMENT),
  "Biological replicate: donor.",
  "Primary threshold: >=20 nuclei; sensitivity threshold: >=50 nuclei.",
  "Six prespecified primary cell types; 59 common NAD-panel genes.",
  "",
  "MODEL:",
  "Delta expression = LEC log2CPM - HIP log2CPM.",
  "Delta expression ~ ordinal pathology + age + sex + PMI + brain pH.",
  "HC3 heteroskedasticity-robust standard errors.",
  "ADNC is the primary pathology endpoint; Thal, Braak and CERAD are secondary.",
  "BH correction is reported across all pathology endpoints, within each endpoint,",
  "and within each celltype x endpoint family.",
  "",
  "INTERPRETATION:",
  "The pathology coefficient tests whether the LEC-HIP expression contrast",
  "changes with increasing neuropathology severity.",
  "This is an observational interaction, not a causal effect.",
  "Transcript abundance is not direct NAD+ concentration, NAD+/NADH ratio,",
  "enzyme activity, or metabolic flux.",
  "The immune subclass is Micro-PVM-containing and is not pure microglia.",
  "",
  "COHORT FLOW:",
  flow_lines,
  "",
  paste0("MIN20 successful interaction models: ", nrow(fit20$results)),
  paste0("MIN20 global FDR < 0.05: ", n_sig20),
  paste0("MIN50 successful interaction models: ", nrow(fit50$results)),
  paste0("MIN50 global FDR < 0.05: ", n_sig50),
  "",
  "KEY OUTPUTS:",
  "00_STAGE4_2_2_METADATA_CROSSCHECK.csv",
  "01_INPUT_AUDIT.csv",
  "02_METHOD_MATCHED_HIP_LEC_COHORT_FLOW.csv",
  "03_PAIRED_DONOR_DELTA_EXPRESSION_MIN20.csv",
  "04_PAIRED_DONOR_DELTA_EXPRESSION_MIN50.csv",
  "05_PATHOLOGY_SCORE_DISTRIBUTION.csv",
  "06_NEUROPATHOLOGY_INTERACTION_HC3_MIN20.csv",
  "07_NEUROPATHOLOGY_INTERACTION_HC3_MIN50.csv",
  "08_INTERACTION_MODEL_DIAGNOSTICS.csv",
  "09_MIN20_MIN50_INTERACTION_ROBUSTNESS.csv",
  "10_STAGE4_2_4_2_BASELINE_EFFECT_RECONCILIATION.csv",
  "11_STAGE4_2_4_2_BASELINE_RECONCILIATION_SUMMARY.csv",
  "12_PATHOLOGY_SCORE_SPEARMAN_CORRELATION.csv",
  "13_INTERACTION_FDR_SUMMARY.csv",
  "14_MIN20_TOP_NOMINAL_INTERACTION_HITS.csv",
  "",
  "FIGURES:",
  "Figure4E_HIP_LEC_Neuropathology_Interaction_Forest (PDF/PNG/TIFF)",
  "FigureS4D_NAD_Neuropathology_Interaction_Heatmap (PDF/PNG/TIFF)",
  "FigureS4E_MIN20_MIN50_Interaction_Robustness (PDF/PNG/TIFF)",
  "FigureS4F_HIP_LEC_Baseline_Effect_Reconciliation (PDF/PNG/TIFF)",
  "",
  "LIMITATIONS:",
  "The HIP-LEC analysis is method-matched but remains a single-atlas donor cohort.",
  "MIN50 is a threshold sensitivity analysis, not an independent replication.",
  "Pathology scores are ordinal; linear trend models assume a one-step score effect.",
  "Pathology endpoints are correlated and are reported separately with global FDR.",
  "ITG and MTG are not used for inferential method-adjusted interactions because",
  "the Stage 4.2.4.2 audit found region-method non-identifiability."
)

writeLines(
  report,
  file.path(OUT_DIR, "15_STAGE4_2_4_3_REPORT.txt"),
  useBytes = TRUE
)
writeLines(
  capture.output(utils::sessionInfo()),
  file.path(OUT_DIR, "16_R_SESSION_INFO.txt"),
  useBytes = TRUE
)

log_msg("Stage 4.2.4.3 v1.0.1 completed.")
log_msg("MIN20 successful models: ", nrow(fit20$results),
        "; global FDR < 0.05: ", n_sig20)
log_msg("MIN50 successful models: ", nrow(fit50$results),
        "; global FDR < 0.05: ", n_sig50)
log_msg("Output directory: ", OUT_DIR)

cat("\nSTAGE 4.2.4.3 v1.0 COMPLETED.\n")
cat("Review first:\n")
cat(file.path(OUT_DIR, "02_METHOD_MATCHED_HIP_LEC_COHORT_FLOW.csv"), "\n")
cat(file.path(OUT_DIR, "06_NEUROPATHOLOGY_INTERACTION_HC3_MIN20.csv"), "\n")
cat(file.path(OUT_DIR, "08_INTERACTION_MODEL_DIAGNOSTICS.csv"), "\n")
cat(file.path(OUT_DIR, "09_MIN20_MIN50_INTERACTION_ROBUSTNESS.csv"), "\n")
cat(file.path(OUT_DIR, "15_STAGE4_2_4_3_REPORT.txt"), "\n")
