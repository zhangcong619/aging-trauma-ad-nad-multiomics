# =============================================================================
# RESULT 4 | STAGE 4.2.4.2 v1.0.2
# Exact Library Contribution Mapping and Categorical Confounding Assessment
#
# Major corrections vs v1.0/v1.0.1:
#   1. Uses region_of_interest_label as the canonical region key.
#      Brain Region is checked for exact agreement. Free-text region names are
#      never used as the primary mapping key.
#   2. Reconstructs the exact contributing library_label set for each
#      donor x region x cell type from H5AD /obs only (no expression matrix).
#   3. Reconciles reconstructed n_nuclei and n_libraries against frozen
#      Stage 4.2.2 metadata before any statistical analysis.
#   4. Does not infer contributing libraries from donor-region library counts.
#   5. Tests whether library_method and enrichment_population are separately
#      estimable from donor and region. Rank-deficient/sparse models are not fit.
#   6. Runs a method-matched HIP-vs-LEC paired limma analysis because both
#      regions use 10xMultiome;GEX in the supplied ABC Atlas library.csv.
#   7. Runs enrichment sensitivity by excluding donors with non-standard
#      enrichment profiles from the complete four-region subset.
#
# No dense expression matrix is read from H5AD. The H5AD files are used only
# to read /obs/cell_label and /obs/library_label vectors.
#
# Run:
# source("@AD8_ROOT@/Stage4_2_4_2_Exact_Library_Contribution_and_Method_Confounding_v1_0_2.R",
#        encoding = "UTF-8")
# =============================================================================

options(stringsAsFactors = FALSE, scipen = 999)

suppressPackageStartupMessages({
  for (pkg in c("data.table", "rhdf5", "limma")) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      stop("Required package is missing: ", pkg,
           ". Install it before running this script.")
    }
  }
})

# ------------------------------- USER PATHS ----------------------------------

ABC_ROOT <- "@ABC_ATLAS_ROOT@"
H5AD_FILES <- c(
  HIP = file.path(ABC_ROOT, "HIP-10X-raw.h5ad"),
  ITG = file.path(ABC_ROOT, "ITG-10X-raw.h5ad"),
  LEC = file.path(ABC_ROOT, "LEC-10X-raw.h5ad"),
  MTG = file.path(ABC_ROOT, "MTG-10X-raw.h5ad")
)

MAPPING_DIR <- file.path(
  "@AD8_ROOT@/Result4_CellType_BrainRegion_Contextualization",
  "Stage4_2_1_1_SEAAD_CellToCluster_Annotation_Mapping_v1_1"
)
PB_DIR <- file.path(
  "@AD8_ROOT@/Result4_CellType_BrainRegion_Contextualization",
  "Stage4_2_2_DonorLevel_Pseudobulk_NAD_Network_v1_0"
)
OUT_DIR <- file.path(
  "@AD8_ROOT@/Result4_CellType_BrainRegion_Contextualization",
  "Stage4_2_4_2_Exact_Library_Contribution_and_Method_Confounding_v1_0_2"
)

REGIONS <- c("HIP", "ITG", "LEC", "MTG")
PRIMARY_CELLTYPES <- c(
  "Astrocyte",
  "Immune subclass (Micro-PVM-containing taxonomy)",
  "Oligodendrocyte",
  "OPC",
  "Neuronal: Glutamatergic",
  "Neuronal: GABAergic"
)
STANDARD_ENRICHMENT <- "70%NeuN+,30%NeuN-"

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
LOG_FILE <- file.path(OUT_DIR, "00_EXECUTION_LOG.txt")
DT <- data.table::data.table

log_msg <- function(...) {
  msg <- paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " | ",
                paste(..., collapse = ""))
  cat(msg, "\n")
  cat(msg, "\n", file = LOG_FILE, append = TRUE)
}
write_dt <- function(x, filename) {
  x <- data.table::as.data.table(x)
  if (ncol(x) == 0L) {
    x <- data.table::data.table(STATUS = character(), NOTE = character())
  }
  data.table::fwrite(x, file.path(OUT_DIR, filename), na = "")
}
need_file <- function(path) {
  if (!file.exists(path)) stop("Required input file not found: ", path)
  invisible(path)
}
norm_chr <- function(x) {
  x <- trimws(as.character(x))
  x[is.na(x) | x == ""] <- NA_character_
  x
}
norm_alias <- function(x) {
  x <- norm_chr(x)
  x <- sub("\\.0$", "", x)
  x
}
norm_enrichment <- function(x) {
  z <- norm_chr(x)
  z <- gsub("[[:space:]]+", "", z)
  z[z %in% c("70%NeuN+,30%NeuN-", "70%NeuN+,30%NeuN-")] <- STANDARD_ENRICHMENT
  z
}
collapse_unique <- function(x, sep = " | ") {
  x <- sort(unique(norm_chr(x)))
  x <- x[!is.na(x)]
  if (!length(x)) return(NA_character_)
  paste(x, collapse = sep)
}
make_method_profile <- function(x) collapse_unique(x, sep = " + ")
make_count_profile <- function(x) {
  x <- norm_chr(x)
  x <- x[!is.na(x)]
  if (!length(x)) return(NA_character_)
  tb <- sort(table(x), decreasing = FALSE)
  paste(paste0(names(tb), " [", as.integer(tb), " libraries]"),
        collapse = " + ")
}
norm_group <- function(x) {
  x <- gsub("^/+", "", x)
  sub("/+$", "", x)
}

read_h5ad_vector <- function(file, group, field, h5tab = NULL) {
  if (is.null(h5tab)) h5tab <- rhdf5::h5ls(file, recursive = TRUE)
  gn <- norm_group(h5tab$group)
  g <- norm_group(group)
  ix <- which(gn == g & h5tab$name == field)
  if (!length(ix)) stop("H5AD field not found: /", g, "/", field)
  otype <- as.character(h5tab$otype[ix[1]])
  path <- paste0("/", g, "/", field)
  if (otype == "H5I_DATASET") {
    return(norm_chr(unlist(rhdf5::h5read(file, path), use.names = FALSE)))
  }
  child_group <- paste0(g, "/", field)
  child_names <- h5tab$name[gn == child_group]
  if (all(c("codes", "categories") %in% child_names)) {
    codes <- as.integer(unlist(
      rhdf5::h5read(file, paste0(path, "/codes")), use.names = FALSE
    ))
    cats <- norm_chr(unlist(
      rhdf5::h5read(file, paste0(path, "/categories")), use.names = FALSE
    ))
    out <- rep(NA_character_, length(codes))
    ok <- !is.na(codes) & codes >= 0L & codes < length(cats)
    out[ok] <- cats[codes[ok] + 1L]
    return(out)
  }
  stop("Unsupported H5AD field encoding: /", g, "/", field)
}

# ------------------------------- INPUT CHECK ---------------------------------

log_msg("Stage 4.2.4.2 v1.0.2 started.")
library_file <- need_file(file.path(ABC_ROOT, "library.csv"))
membership_file <- need_file(file.path(ABC_ROOT, "cell_to_cluster_membership.csv"))
taxonomy_file <- need_file(file.path(MAPPING_DIR, "01_TAXONOMY_MAP_USED.csv"))
pb_meta_file <- need_file(file.path(PB_DIR, "07_PSEUDOBULK_SAMPLE_METADATA_WITH_PATHOLOGY.csv"))
expr20_file <- need_file(file.path(PB_DIR, "09_PSEUDOBULK_LOG2CPM_4REGION_COMPLETE_MIN20.csv"))
expr50_file <- need_file(file.path(PB_DIR, "11_PSEUDOBULK_LOG2CPM_4REGION_COMPLETE_MIN50.csv"))
gene_file <- need_file(file.path(PB_DIR, "03_COMMON_NAD_GENE_PANEL_ACROSS_FOUR_REGIONS.csv"))
for (r in REGIONS) need_file(H5AD_FILES[[r]])

# -------------------------- LOAD AND VALIDATE LIBRARY -------------------------

log_msg("Reading ABC Atlas library metadata.")
lib <- data.table::fread(library_file, showProgress = TRUE)
required_lib <- c(
  "library_label", "donor_label", "region_of_interest_label",
  "Brain Region", "region_of_interest_name",
  "library_method", "enrichment_population", "barcoded_cell_sample_label"
)
missing_lib <- setdiff(required_lib, names(lib))
if (length(missing_lib)) {
  stop("library.csv missing required fields: ", paste(missing_lib, collapse = ", "))
}
data.table::setnames(lib, "Brain Region", "Brain_Region")
lib[, `:=`(
  library_label = norm_chr(library_label),
  donor_label = norm_chr(donor_label),
  region_of_interest_label = toupper(norm_chr(region_of_interest_label)),
  Brain_Region = toupper(norm_chr(Brain_Region)),
  library_method = norm_chr(library_method),
  enrichment_population = norm_enrichment(enrichment_population),
  barcoded_cell_sample_label = norm_chr(barcoded_cell_sample_label)
)]
if (anyDuplicated(lib$library_label)) {
  stop("Duplicate library_label values in ABC Atlas library.csv.")
}
region_discordance <- lib[
  !is.na(region_of_interest_label) & !is.na(Brain_Region) &
    region_of_interest_label != Brain_Region
]
write_dt(region_discordance, "01_LIBRARY_REGION_CODE_DISCORDANCE.csv")
if (nrow(region_discordance)) {
  stop("region_of_interest_label and Brain Region disagree. Review file 01.")
}
lib4 <- lib[region_of_interest_label %in% REGIONS]
if (!nrow(lib4)) stop("No target-region library records found using region_of_interest_label.")

lib_region_summary <- lib4[, .(
  n_library_records = .N,
  n_unique_libraries = data.table::uniqueN(library_label),
  n_donors = data.table::uniqueN(donor_label)
), by = .(region = region_of_interest_label)]
write_dt(lib_region_summary, "02_RAW_LIBRARY_COUNTS_BY_REGION.csv")

method_region <- lib4[, .(
  n_libraries = data.table::uniqueN(library_label),
  n_donors = data.table::uniqueN(donor_label)
), by = .(region = region_of_interest_label, library_method)]
write_dt(method_region, "03_LIBRARY_METHOD_BY_REGION.csv")

enrich_region <- lib4[, .(
  n_libraries = data.table::uniqueN(library_label),
  n_donors = data.table::uniqueN(donor_label)
), by = .(region = region_of_interest_label, enrichment_population)]
write_dt(enrich_region, "04_ENRICHMENT_BY_REGION_CANONICAL.csv")

# ------------------------ LOAD MEMBERSHIP AND TAXONOMY ------------------------

log_msg("Loading cell-to-cluster membership (cell_label, cluster_alias).")
membership <- data.table::fread(
  membership_file,
  select = c("cell_label", "cluster_alias"),
  showProgress = TRUE
)
membership[, `:=`(
  cell_label = norm_chr(cell_label),
  cluster_alias = norm_alias(cluster_alias)
)]
membership <- unique(membership[!is.na(cell_label)])
if (anyDuplicated(membership$cell_label)) {
  stop("cell_to_cluster_membership.csv has duplicated cell_label values.")
}
log_msg("Membership rows after unique: ", nrow(membership))

taxonomy <- data.table::fread(taxonomy_file)
req_tax <- c("cluster_alias", "Class", "Subclass", "Supertype")
if (!all(req_tax %in% names(taxonomy))) {
  stop("Taxonomy map lacks required columns: ",
       paste(setdiff(req_tax, names(taxonomy)), collapse = ", "))
}
taxonomy[, cluster_alias := norm_alias(cluster_alias)]
taxonomy <- unique(taxonomy[, ..req_tax])
if (anyDuplicated(taxonomy$cluster_alias)) {
  stop("Taxonomy map has duplicated cluster_alias values.")
}

# ----------------------- EXACT LIBRARY CONTRIBUTION MAP -----------------------

map_one_region <- function(region) {
  file <- H5AD_FILES[[region]]
  log_msg("Reading H5AD obs only: ", region)
  h5tab <- rhdf5::h5ls(file, recursive = TRUE)
  cell_label <- read_h5ad_vector(file, "obs", "cell_label", h5tab)
  library_label <- read_h5ad_vector(file, "obs", "library_label", h5tab)
  if (length(cell_label) != length(library_label)) {
    stop(region, ": cell_label/library_label length mismatch.")
  }

  mi <- match(cell_label, membership$cell_label)
  if (anyNA(mi)) {
    stop(region, ": unmatched cell_label in membership: ", sum(is.na(mi)))
  }
  cluster_alias <- membership$cluster_alias[mi]

  li <- match(library_label, lib$library_label)
  if (anyNA(li)) {
    stop(region, ": unmatched library_label in library.csv: ", sum(is.na(li)))
  }
  donor_label <- lib$donor_label[li]
  lib_region <- lib$region_of_interest_label[li]
  if (anyNA(donor_label) || anyNA(lib_region)) {
    stop(region, ": missing donor/region after library metadata join.")
  }
  if (any(lib_region != region)) {
    bad <- unique(lib_region[lib_region != region])
    stop(region, ": H5AD/library region mismatch: ", paste(bad, collapse = ", "))
  }

  ai <- match(cluster_alias, taxonomy$cluster_alias)
  if (anyNA(ai)) {
    stop(region, ": unmatched cluster_alias in taxonomy: ", sum(is.na(ai)))
  }
  cls <- as.character(taxonomy$Class[ai])
  sub <- as.character(taxonomy$Subclass[ai])
  sup <- as.character(taxonomy$Supertype[ai])

  analysis_celltype <- rep(NA_character_, length(cell_label))
  analysis_celltype[!is.na(cls) & cls == "Neuronal: Glutamatergic"] <-
    "Neuronal: Glutamatergic"
  analysis_celltype[!is.na(cls) & cls == "Neuronal: GABAergic"] <-
    "Neuronal: GABAergic"
  analysis_celltype[!is.na(sub) & sub == "Astrocyte"] <- "Astrocyte"
  analysis_celltype[!is.na(sub) & sub == "Immune"] <-
    "Immune subclass (Micro-PVM-containing taxonomy)"
  analysis_celltype[!is.na(sub) & sub == "Oligodendrocyte"] <- "Oligodendrocyte"
  analysis_celltype[!is.na(sub) & sub == "OPC"] <- "OPC"
  analysis_celltype[!is.na(sub) & sub == "Endothelial"] <-
    "Endothelial (exploratory)"
  analysis_celltype[!is.na(sub) & sub == "VLMC & Perivascular"] <-
    "VLMC & Perivascular (exploratory)"

  obs <- data.table::data.table(
    cell_label = cell_label,
    library_label = library_label,
    donor_label = donor_label,
    region = region,
    analysis_celltype = analysis_celltype
  )
  group_obs <- obs[!is.na(analysis_celltype)]
  if (!nrow(group_obs)) stop(region, ": no selected cell types mapped.")

  contrib <- group_obs[, .(n_nuclei_from_library = .N),
                       by = .(donor_label, region, analysis_celltype, library_label)]
  contrib <- merge(
    contrib,
    lib[, .(library_label, library_method, enrichment_population,
            region_of_interest_name, barcoded_cell_sample_label)],
    by = "library_label", all.x = TRUE, sort = FALSE
  )
  if (anyNA(contrib$library_method) || anyNA(contrib$enrichment_population)) {
    stop(region, ": missing library method/enrichment after exact library join.")
  }

  summary <- contrib[, .(
    n_nuclei_obs = sum(n_nuclei_from_library),
    n_libraries_obs = data.table::uniqueN(library_label),
    library_labels_exact = paste(sort(unique(library_label)), collapse = " | "),
    library_method_profile = make_method_profile(library_method),
    library_method_counts = make_count_profile(library_method),
    n_library_method_levels = data.table::uniqueN(library_method),
    enrichment_profile = collapse_unique(enrichment_population, sep = " | "),
    enrichment_counts = make_count_profile(enrichment_population),
    n_enrichment_levels = data.table::uniqueN(enrichment_population)
  ), by = .(donor_label, region, analysis_celltype)]

  data.table::fwrite(
    contrib,
    file.path(OUT_DIR, paste0("CHECKPOINT_", region, "_LIBRARY_CONTRIBUTION_BY_SAMPLE.csv")),
    na = ""
  )
  data.table::fwrite(
    summary,
    file.path(OUT_DIR, paste0("CHECKPOINT_", region, "_EXACT_SAMPLE_LIBRARY_PROFILE.csv")),
    na = ""
  )
  log_msg(region, " | obs=", length(cell_label),
          " | selected-cell rows=", nrow(group_obs),
          " | pseudobulk groups=", nrow(summary))
  list(contrib = contrib, summary = summary)
}

region_results <- lapply(REGIONS, map_one_region)
names(region_results) <- REGIONS
library_contrib_all <- data.table::rbindlist(
  lapply(region_results, `[[`, "contrib"), fill = TRUE
)
sample_library_profile <- data.table::rbindlist(
  lapply(region_results, `[[`, "summary"), fill = TRUE
)
write_dt(library_contrib_all, "05_EXACT_LIBRARY_CONTRIBUTION_BY_PSEUDOBULK_SAMPLE.csv")
write_dt(sample_library_profile, "06_EXACT_LIBRARY_PROFILE_BY_PSEUDOBULK_SAMPLE.csv")

# -------------------- RECONCILE AGAINST FROZEN PSEUDOBULK ---------------------

log_msg("Reconciling exact H5AD-derived groups against Stage 4.2.2 metadata.")
pb_meta <- data.table::fread(pb_meta_file)
key_cols <- c("donor_label", "region", "analysis_celltype")
required_pb <- c(key_cols, "n_nuclei", "n_libraries")
if (!all(required_pb %in% names(pb_meta))) {
  stop("Stage 4.2.2 sample metadata lacks required columns.")
}
pb_meta[, `:=`(
  donor_label = norm_chr(donor_label),
  region = toupper(norm_chr(region)),
  analysis_celltype = norm_chr(analysis_celltype),
  n_nuclei_pb = as.numeric(n_nuclei),
  n_libraries_pb = as.numeric(n_libraries)
)]
if (anyDuplicated(pb_meta[, ..key_cols])) {
  stop("Stage 4.2.2 metadata has duplicate donor-region-celltype keys.")
}
recon <- merge(
  pb_meta[, c(key_cols, "row_key", "n_nuclei_pb", "n_libraries_pb"), with = FALSE],
  sample_library_profile,
  by = key_cols, all = TRUE, sort = FALSE
)
recon[, n_nuclei_match := !is.na(n_nuclei_pb) & !is.na(n_nuclei_obs) &
        n_nuclei_pb == n_nuclei_obs]
recon[, n_libraries_match := !is.na(n_libraries_pb) & !is.na(n_libraries_obs) &
        n_libraries_pb == n_libraries_obs]
recon[, group_present_both := !is.na(n_nuclei_pb) & !is.na(n_nuclei_obs)]
write_dt(recon, "07_PSEUDOBULK_EXACT_LIBRARY_RECONCILIATION.csv")

recon_summary <- recon[, .(
  n_metadata_groups = sum(!is.na(n_nuclei_pb)),
  n_reconstructed_groups = sum(!is.na(n_nuclei_obs)),
  n_groups_present_both = sum(group_present_both),
  n_n_nuclei_exact = sum(n_nuclei_match),
  n_n_libraries_exact = sum(n_libraries_match),
  n_any_mismatch = sum(!n_nuclei_match | !n_libraries_match)
), by = .(region)]
write_dt(recon_summary, "08_PSEUDOBULK_RECONCILIATION_SUMMARY.csv")

if (any(!recon$group_present_both) ||
    any(!recon$n_nuclei_match) ||
    any(!recon$n_libraries_match)) {
  log_msg("STOP: exact H5AD-derived sample groups do not fully reconcile with Stage 4.2.2.")
  stop("Exact library contribution reconciliation failed. Review files 07 and 08; no downstream models were run.")
}
log_msg("Exact pseudobulk reconciliation PASS: all donor-region-celltype groups matched.")

# ------------------------- LIBRARY METHOD SUPPORT ----------------------------

# Build threshold-specific complete four-region expression datasets and attach
# the exact library contribution profiles reconstructed above.
gene_panel <- data.table::fread(gene_file)
gene_col <- if ("gene_symbol" %in% names(gene_panel)) "gene_symbol" else names(gene_panel)[1]
gene_universe <- unique(norm_chr(gene_panel[[gene_col]]))
gene_universe <- gene_universe[!is.na(gene_universe)]
profile_cols <- c(
  key_cols, "library_labels_exact", "library_method_profile",
  "library_method_counts", "n_library_method_levels",
  "enrichment_profile", "enrichment_counts", "n_enrichment_levels",
  "n_libraries_obs", "n_nuclei_obs"
)
profiles <- sample_library_profile[, ..profile_cols]

expr_files <- list(
  MIN20 = expr20_file,
  MIN50 = expr50_file
)
complete_flag <- c(MIN20 = "complete_4region_min20",
                   MIN50 = "complete_4region_min50")

design_diagnostics <- list()
pair_support <- list()
hip_lec_results <- list()
enrichment_sensitivity <- list()
base_region_summaries <- list()

fit_base_four_region <- function(dat, genes) {
  md <- as.data.frame(dat)
  md$donor_label <- factor(md$donor_label)
  md$region <- factor(md$region, levels = REGIONS)
  design <- stats::model.matrix(~ donor_label + region, data = md)
  if (qr(design)$rank < ncol(design)) return(NULL)
  y <- t(as.matrix(dat[, ..genes]))
  storage.mode(y) <- "double"
  fit <- limma::lmFit(y, design)
  fit <- limma::eBayes(fit, trend = TRUE, robust = TRUE)
  required <- c("regionITG", "regionLEC", "regionMTG")
  if (!all(required %in% colnames(design))) return(NULL)
  contr <- limma::makeContrasts(
    HIP_vs_ITG = -regionITG,
    HIP_vs_LEC = -regionLEC,
    HIP_vs_MTG = -regionMTG,
    ITG_vs_LEC = regionITG - regionLEC,
    ITG_vs_MTG = regionITG - regionMTG,
    LEC_vs_MTG = regionLEC - regionMTG,
    levels = design
  )
  fitc <- limma::eBayes(limma::contrasts.fit(fit, contr),
                        trend = TRUE, robust = TRUE)
  out <- vector("list", ncol(contr))
  for (j in seq_len(ncol(contr))) {
    tt <- limma::topTable(fitc, coef = j, number = Inf, sort.by = "none")
    gene_names <- rownames(tt)
    data.table::setDT(tt)
    tt[, gene_symbol := gene_names]
    tt[, contrast := colnames(contr)[j]]
    out[[j]] <- tt
  }
  data.table::rbindlist(out, fill = TRUE)
}

for (threshold in names(expr_files)) {
  log_msg("Loading threshold expression matrix: ", threshold)
  expr <- data.table::fread(expr_files[[threshold]], showProgress = TRUE)
  req_expr <- c(key_cols, "row_key", complete_flag[[threshold]])
  if (!all(req_expr %in% names(expr))) {
    stop(threshold, " expression file missing fields: ",
         paste(setdiff(req_expr, names(expr)), collapse = ", "))
  }
  genes <- intersect(gene_universe, names(expr))
  if (length(genes) < 10L) stop(threshold, ": fewer than 10 common NAD genes in expression matrix.")
  expr[, `:=`(
    donor_label = norm_chr(donor_label),
    region = toupper(norm_chr(region)),
    analysis_celltype = norm_chr(analysis_celltype)
  )]
  expr2 <- merge(expr, profiles, by = key_cols, all.x = TRUE, sort = FALSE,
                 suffixes = c("", ".exact"))
  if (anyNA(expr2$library_method_profile)) {
    stop(threshold, ": some expression samples lack exact library contribution profiles.")
  }
  flag <- as.logical(expr2[[complete_flag[[threshold]]]])
  expr2 <- expr2[!is.na(flag) & flag]
  expr2 <- expr2[analysis_celltype %in% PRIMARY_CELLTYPES]
  expr2[, region := factor(region, levels = REGIONS)]
  expr2[, donor_label := factor(donor_label)]

  for (ct in PRIMARY_CELLTYPES) {
    d <- data.table::copy(expr2[analysis_celltype == ct])
    if (!nrow(d)) next
    n_donor <- data.table::uniqueN(d$donor_label)
    n_region <- data.table::uniqueN(d$region)
    region_per_donor <- d[, data.table::uniqueN(region), by = donor_label]$V1
    balanced <- n_region == 4L && all(region_per_donor == 4L)

    for (factor_name in c("library_method_profile", "enrichment_profile")) {
      factor_values <- norm_chr(d[[factor_name]])
      factor_values[is.na(factor_values)] <- "<MISSING>"
      d[, (factor_name) := factor(factor_values)]
      lev <- table(d[[factor_name]])
      md <- as.data.frame(d)
      md$donor_label <- factor(md$donor_label)
      md$region <- factor(md$region, levels = REGIONS)
      formula <- stats::as.formula(
        paste("~ donor_label + region +", factor_name)
      )
      design <- tryCatch(stats::model.matrix(formula, data = md),
                         error = function(e) NULL)
      if (is.null(design)) {
        rank <- NA_integer_
        ncol_design <- NA_integer_
        residual_df <- NA_integer_
        cond <- NA_real_
        status <- "MODEL_MATRIX_ERROR"
        reason <- "Could not construct design matrix."
      } else {
        rank <- qr(design)$rank
        ncol_design <- ncol(design)
        residual_df <- nrow(design) - rank
        cond <- tryCatch(kappa(design), error = function(e) NA_real_)
        min_level_n <- if (length(lev)) min(as.integer(lev)) else 0L
        if (!balanced) {
          status <- "NOT_BALANCED_FOUR_REGION_SET"
          reason <- "Donors do not each contribute all four regions."
        } else if (length(lev) < 2L) {
          status <- "NO_FACTOR_VARIATION"
          reason <- "Categorical factor has fewer than two observed levels."
        } else if (rank < ncol_design) {
          status <- "NOT_ESTIMABLE_RANK_DEFICIENT"
          reason <- "Factor is not separately estimable from donor and region."
        } else if (min_level_n < 5L) {
          status <- "SPARSE_FACTOR_LEVELS_REVIEW"
          reason <- "At least one factor level occurs in fewer than five pseudobulk samples."
        } else if (residual_df < 10L) {
          status <- "LOW_RESIDUAL_DF"
          reason <- "Residual degrees of freedom below 10."
        } else {
          status <- "ESTIMABLE_DESIGN"
          reason <- "Full-rank design with non-sparse factor levels."
        }
      }
      design_diagnostics[[length(design_diagnostics) + 1L]] <- data.table::data.table(
        threshold = threshold,
        analysis_celltype = ct,
        factor = factor_name,
        n_samples = nrow(d),
        n_donors = n_donor,
        n_regions = n_region,
        n_factor_levels = length(lev),
        factor_level_counts = paste(names(lev), as.integer(lev),
                                    sep = "=", collapse = " | "),
        min_factor_level_n = if (length(lev)) min(as.integer(lev)) else 0L,
        design_columns = ncol_design,
        design_rank = rank,
        residual_df = residual_df,
        condition_number = cond,
        status = status,
        reason = reason
      )
    }

    # Same-method support for each pair of brain regions.
    region_pairs <- list(
      c("HIP", "ITG"), c("HIP", "LEC"), c("HIP", "MTG"),
      c("ITG", "LEC"), c("ITG", "MTG"), c("LEC", "MTG")
    )
    for (rp in region_pairs) {
      sub <- d[as.character(region) %in% rp]
      wide <- data.table::dcast(
        sub, donor_label ~ region,
        value.var = "library_method_profile"
      )
      if (!all(rp %in% names(wide))) next
      a <- as.character(wide[[rp[1]]])
      b <- as.character(wide[[rp[2]]])
      pure_a <- !is.na(a) & !grepl(" \\+ ", a, fixed = FALSE)
      pure_b <- !is.na(b) & !grepl(" \\+ ", b, fixed = FALSE)
      same <- pure_a & pure_b & a == b
      pair_support[[length(pair_support) + 1L]] <- data.table::data.table(
        threshold = threshold,
        analysis_celltype = ct,
        region_pair = paste(rp, collapse = "_vs_"),
        n_donors_with_both_regions = nrow(wide),
        n_donors_same_pure_method = sum(same),
        shared_pure_method = if (any(same)) collapse_unique(a[same], sep = " | ") else NA_character_
      )
    }

    # Method-matched HIP vs LEC paired analysis. This is the only pair with
    # common, pure 10xMultiome;GEX support in the supplied library metadata.
    hl <- d[as.character(region) %in% c("HIP", "LEC") &
              library_method_profile == "10xMultiome;GEX" &
              enrichment_profile == STANDARD_ENRICHMENT]
    hl_donor <- hl[, .(
      n_rows = .N,
      n_regions = data.table::uniqueN(region)
    ), by = donor_label]
    keep_donors <- hl_donor[n_rows == 2L & n_regions == 2L, donor_label]
    hl <- hl[donor_label %in% keep_donors]
    if (length(keep_donors) >= 10L) {
      md <- as.data.frame(hl)
      md$donor_label <- factor(md$donor_label)
      md$region <- factor(as.character(md$region), levels = c("HIP", "LEC"))
      design_hl <- stats::model.matrix(~ donor_label + region, data = md)
      if (qr(design_hl)$rank == ncol(design_hl) &&
          "regionLEC" %in% colnames(design_hl)) {
        y <- t(as.matrix(hl[, ..genes]))
        storage.mode(y) <- "double"
        fit <- limma::lmFit(y, design_hl)
        fit <- limma::eBayes(fit, trend = TRUE, robust = TRUE)
        tt <- limma::topTable(fit, coef = "regionLEC",
                              number = Inf, sort.by = "none")
        gene_names <- rownames(tt)
        data.table::setDT(tt)
        tt[, gene_symbol := gene_names]
        tt[, `:=`(
          threshold = threshold,
          analysis_celltype = ct,
          contrast = "LEC_vs_HIP",
          n_donor_pairs = length(keep_donors),
          method = "10xMultiome;GEX",
          enrichment = STANDARD_ENRICHMENT
        )]
        hip_lec_results[[length(hip_lec_results) + 1L]] <- tt
      }
    }

    # Enrichment sensitivity: exclude entire donors if any of their four
    # regional pseudobulk samples has a non-standard/mixed enrichment profile.
    bad_donors <- d[
      enrichment_profile != STANDARD_ENRICHMENT |
        is.na(enrichment_profile),
      unique(as.character(donor_label))
    ]
    clean <- d[!as.character(donor_label) %in% bad_donors]
    if (length(bad_donors) > 0L && data.table::uniqueN(clean$donor_label) >= 10L) {
      base_all <- fit_base_four_region(d, genes)
      base_clean <- fit_base_four_region(clean, genes)
      if (!is.null(base_all) && !is.null(base_clean)) {
        setnames(base_all, c("logFC", "P.Value", "adj.P.Val"),
                 c("base_logFC", "base_P", "base_FDR"))
        setnames(base_clean, c("logFC", "P.Value", "adj.P.Val"),
                 c("clean_logFC", "clean_P", "clean_FDR"))
        comp <- merge(
          base_all[, .(gene_symbol, contrast, base_logFC, base_P, base_FDR)],
          base_clean[, .(gene_symbol, contrast, clean_logFC, clean_P, clean_FDR)],
          by = c("gene_symbol", "contrast"), all = FALSE
        )
        comp[, `:=`(
          threshold = threshold,
          analysis_celltype = ct,
          n_donors_all = n_donor,
          n_donors_after_exclusion = data.table::uniqueN(clean$donor_label),
          n_excluded_donors = length(bad_donors),
          excluded_donors = paste(sort(bad_donors), collapse = " | "),
          direction_concordant = sign(base_logFC) == sign(clean_logFC),
          abs_logFC_shift = abs(clean_logFC - base_logFC)
        )]
        enrichment_sensitivity[[length(enrichment_sensitivity) + 1L]] <- comp
      }
    }
  }
}

# ------------------------------- EXPORT ---------------------------------------

if (length(design_diagnostics)) {
  design_dt <- data.table::rbindlist(design_diagnostics, fill = TRUE)
} else {
  design_dt <- data.table::data.table()
}
write_dt(design_dt, "09_CATEGORICAL_DESIGN_IDENTIFIABILITY.csv")

if (length(pair_support)) {
  pair_support_dt <- data.table::rbindlist(pair_support, fill = TRUE)
} else {
  pair_support_dt <- data.table::data.table()
}
write_dt(pair_support_dt, "10_SAME_METHOD_REGION_PAIR_SUPPORT.csv")

if (length(hip_lec_results)) {
  hl_dt <- data.table::rbindlist(hip_lec_results, fill = TRUE)
  hl_dt[, FDR_celltype := stats::p.adjust(P.Value, method = "BH"),
        by = .(threshold, analysis_celltype)]
  hl_dt[, FDR_global_six_celltypes := stats::p.adjust(P.Value, method = "BH"),
        by = .(threshold)]
  hl_dt[, P_report := formatC(P.Value, format = "e", digits = 4)]
  hl_dt[, FDR_global_report := formatC(FDR_global_six_celltypes,
                                       format = "e", digits = 4)]
} else {
  hl_dt <- data.table::data.table()
}
write_dt(hl_dt, "11_METHOD_MATCHED_HIP_LEC_LIMMA_RESULTS.csv")

if (length(enrichment_sensitivity)) {
  enrich_sens_dt <- data.table::rbindlist(enrichment_sensitivity, fill = TRUE)
  enrich_summary <- enrich_sens_dt[, .(
    n_gene_contrasts = .N,
    direction_concordance = mean(direction_concordant, na.rm = TRUE),
    median_abs_logFC_shift = median(abs_logFC_shift, na.rm = TRUE),
    mean_abs_logFC_shift = mean(abs_logFC_shift, na.rm = TRUE),
    Pearson_r = suppressWarnings(cor(base_logFC, clean_logFC,
                                     use = "complete.obs"))
  ), by = .(threshold, analysis_celltype, contrast,
            n_donors_all, n_donors_after_exclusion, n_excluded_donors)]
} else {
  enrich_sens_dt <- data.table::data.table()
  enrich_summary <- data.table::data.table()
}
write_dt(enrich_sens_dt, "12_ENRICHMENT_DONOR_EXCLUSION_GENE_LEVEL.csv")
write_dt(enrich_summary, "13_ENRICHMENT_DONOR_EXCLUSION_SUMMARY.csv")

# Method profile and enrichment profile distributions among actual pseudobulk
# samples (not merely all library rows).
profile_distribution <- sample_library_profile[
  analysis_celltype %in% PRIMARY_CELLTYPES,
  .(n_pseudobulk_samples = .N,
    n_donors = data.table::uniqueN(donor_label)),
  by = .(region, analysis_celltype, library_method_profile,
         enrichment_profile)
]
write_dt(profile_distribution, "14_EXACT_METHOD_ENRICHMENT_PROFILE_DISTRIBUTION.csv")

# Final decision: do not claim full four-region platform adjustment if any
# primary-celltype design is rank deficient.
method_diag <- design_dt[factor == "library_method_profile"]
enrich_diag <- design_dt[factor == "enrichment_profile"]
method_nonestimable <- nrow(method_diag) > 0L &&
  any(method_diag$status == "NOT_ESTIMABLE_RANK_DEFICIENT")
enrich_sparse <- nrow(enrich_diag) > 0L &&
  any(enrich_diag$status == "SPARSE_FACTOR_LEVELS_REVIEW")
hl_available <- nrow(hl_dt) > 0L

final_decision <- data.table::data.table(
  stage = "Stage 4.2.4.2 v1.0.2",
  exact_h5ad_library_reconciliation = "PASS",
  library_method_full_four_region_adjustment =
    if (method_nonestimable) "NOT_IDENTIFIABLE_RANK_DEFICIENT" else "REVIEW_DESIGN_DIAGNOSTICS",
  enrichment_categorical_adjustment =
    if (enrich_sparse) "SPARSE_LEVELS; USE DONOR-EXCLUSION SENSITIVITY" else "REVIEW_DESIGN_DIAGNOSTICS",
  method_matched_HIP_vs_LEC =
    if (hl_available) "AVAILABLE_AND_ANALYZED" else "NOT_AVAILABLE",
  four_region_biological_interpretation =
    if (method_nonestimable) "REQUIRES_CAUTION; METHOD AND REGION CANNOT BE FULLY SEPARATED" else "REVIEW",
  recommendation =
    "Retain four-region results as descriptive/contextual unless supported by method-matched re-pseudobulk; use HIP-vs-LEC as the current same-platform regional contrast."
)
write_dt(final_decision, "15_STAGE4_2_4_2_FINAL_DECISION.csv")

report <- c(
  "RESULT 4 | STAGE 4.2.4.2 v1.0.2",
  "Exact Library Contribution Mapping and Categorical Confounding Assessment",
  paste0("Run date: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  "",
  "REGION KEY:",
  "region_of_interest_label is the canonical region code.",
  "Brain Region is required to agree with region_of_interest_label.",
  "region_of_interest_name is descriptive text and is not used as the primary key.",
  "",
  "EXACT MAPPING:",
  "H5AD /obs/cell_label and /obs/library_label were mapped through",
  "cell_to_cluster_membership.csv, taxonomy map, and ABC Atlas library.csv.",
  "The exact contributing library_label set was reconstructed for every",
  "donor x region x analysis_celltype pseudobulk group.",
  "n_nuclei and n_libraries were reconciled against frozen Stage 4.2.2 metadata.",
  "",
  "STATISTICAL INTERPRETATION:",
  "A full four-region library-method-adjusted model is not interpreted if",
  "library method is rank-deficient with donor and region.",
  "Sparse enrichment categories are not treated as stable adjusted estimates.",
  "HIP-vs-LEC is analyzed as a paired same-platform contrast only if both",
  "samples use pure 10xMultiome;GEX and standard 70/30 enrichment.",
  "",
  "LIMITATIONS:",
  "library_label is an identifier, not a verified sequencing batch variable.",
  "No batch correction is performed.",
  "This stage does not read H5AD expression matrices or re-create pseudobulk counts.",
  "Transcript abundance is not direct NAD+ metabolite or flux measurement.",
  "",
  "KEY OUTPUTS:",
  "05_EXACT_LIBRARY_CONTRIBUTION_BY_PSEUDOBULK_SAMPLE.csv",
  "06_EXACT_LIBRARY_PROFILE_BY_PSEUDOBULK_SAMPLE.csv",
  "07_PSEUDOBULK_EXACT_LIBRARY_RECONCILIATION.csv",
  "09_CATEGORICAL_DESIGN_IDENTIFIABILITY.csv",
  "10_SAME_METHOD_REGION_PAIR_SUPPORT.csv",
  "11_METHOD_MATCHED_HIP_LEC_LIMMA_RESULTS.csv",
  "12_ENRICHMENT_DONOR_EXCLUSION_GENE_LEVEL.csv",
  "13_ENRICHMENT_DONOR_EXCLUSION_SUMMARY.csv",
  "15_STAGE4_2_4_2_FINAL_DECISION.csv"
)
writeLines(report, file.path(OUT_DIR, "16_STAGE4_2_4_2_REPORT.txt"),
           useBytes = TRUE)

log_msg("Stage 4.2.4.2 v1.0.2 completed.")
log_msg("Output directory: ", OUT_DIR)
cat("\nSTAGE 4.2.4.2 v1.0.2 COMPLETED.\n")
cat("Review first:\n")
cat(file.path(OUT_DIR, "07_PSEUDOBULK_EXACT_LIBRARY_RECONCILIATION.csv"), "\n")
cat(file.path(OUT_DIR, "09_CATEGORICAL_DESIGN_IDENTIFIABILITY.csv"), "\n")
cat(file.path(OUT_DIR, "10_SAME_METHOD_REGION_PAIR_SUPPORT.csv"), "\n")
cat(file.path(OUT_DIR, "11_METHOD_MATCHED_HIP_LEC_LIMMA_RESULTS.csv"), "\n")
cat(file.path(OUT_DIR, "15_STAGE4_2_4_2_FINAL_DECISION.csv"), "\n")
