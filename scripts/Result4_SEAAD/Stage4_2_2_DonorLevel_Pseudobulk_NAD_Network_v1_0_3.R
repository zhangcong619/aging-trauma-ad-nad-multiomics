###############################################################################
# RESULT 4 | STAGE 4.2.2 v1.0.3
# Donor-level pseudobulk extraction of a pre-specified NAD/NADP gene panel
# across four SEA-AD Multiregion brain regions and selected cell populations.
#
# INPUT:
#   HIP-10X-raw.h5ad, ITG-10X-raw.h5ad, LEC-10X-raw.h5ad, MTG-10X-raw.h5ad
#   cell_to_cluster_membership.csv, library.csv, gene.csv
#   01_TAXONOMY_MAP_USED.csv from Stage 4.2.1.1
#
# DESIGN:
#   - Biological replicate = donor.
#   - Pseudobulk unit = donor x region x analysis cell type.
#   - Multiple libraries from one donor/region/cell type are aggregated.
#   - Primary cell types:
#       Astrocyte
#       Immune subclass (Micro-PVM-containing taxonomy; NOT pure microglia)
#       Oligodendrocyte
#       OPC
#       Neuronal: Glutamatergic
#       Neuronal: GABAergic
#   - Exploratory cell types:
#       Endothelial
#       VLMC & Perivascular
#   - Minimum nuclei thresholds: 20 (primary), 50 (sensitivity).
#   - The complete transcriptome UMI sum is used as the CPM denominator.
#   - Only the 64 pre-specified NAD/NADP/redox genes are retained as outcomes.
#
# SAFETY / DATA INTEGRITY:
#   - Reads sparse H5AD X in chunks; never densifies the full matrix.
#   - Supports CSR and CSC sparse matrices.
#   - Verifies matrix dimensions and samples stored values for nonnegative,
#     integer-like count behavior before pseudobulk extraction.
#   - Stops if X is dense, has an unknown sparse encoding, or sampled values
#     are not count-like. In that case, inspect layers / count source first.
#   - Region-level and chunk-level checkpoints allow restart without repeating
#     completed work.
#   - This stage extracts expression; it does NOT fit differential-expression
#     or pathology-association models.
###############################################################################

options(stringsAsFactors = FALSE, scipen = 999)

# ------------------------------- USER SETTINGS -------------------------------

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

OUT_DIR <- file.path(
  "@AD8_ROOT@/Result4_CellType_BrainRegion_Contextualization",
  "Stage4_2_2_DonorLevel_Pseudobulk_NAD_Network_v1_0"
)

# H5AD matrix source. Keep "/X" unless the preflight report establishes that
# raw counts are stored in a named layer instead.
MATRIX_PATH <- "/X"

# Chunk sizes control RAM. Reduce if Windows reports memory pressure.
CSR_CHUNK_CELLS <- 5000L
CSC_CHUNK_GENES <- 128L
CHECKPOINT_EVERY_N_CHUNKS <- 10L

MIN_NUCLEI_PRIMARY <- 20L
MIN_NUCLEI_SENSITIVITY <- 50L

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
  utils::write.csv(x, file.path(OUT_DIR, file), row.names = FALSE,
                   na = "", fileEncoding = "UTF-8")
}
norm_chr <- function(x) {
  x <- as.character(x)
  x <- trimws(x)
  x[x == ""] <- NA_character_
  x
}
norm_alias <- function(x) {
  x <- norm_chr(x)
  x <- sub("\\.0$", "", x)
  x
}
norm_group <- function(x) {
  x <- gsub("^/+", "", x)
  x <- sub("/+$", "", x)
  x
}
stop_with_log <- function(...) {
  msg <- paste0(..., collapse = "")
  log_msg("STOP: ", msg)
  writeLines(LOG, file.path(OUT_DIR, "99_STAGE4_2_2_STOP_REPORT.txt"),
             useBytes = TRUE)
  stop(msg, call. = FALSE)
}

if (!requireNamespace("rhdf5", quietly = TRUE)) {
  stop("Package rhdf5 is required. Install with BiocManager::install('rhdf5').")
}
if (!requireNamespace("data.table", quietly = TRUE)) {
  stop("Package data.table is required.")
}
if (!dir.exists(ABC_ROOT)) stop("ABC_ROOT not found: ", ABC_ROOT)
if (!dir.exists(MAPPING_DIR)) stop("MAPPING_DIR not found: ", MAPPING_DIR)

required_paths <- c(
  H5AD_FILES,
  file.path(ABC_ROOT, "cell_to_cluster_membership.csv"),
  file.path(ABC_ROOT, "library.csv"),
  file.path(ABC_ROOT, "gene.csv"),
  file.path(MAPPING_DIR, "01_TAXONOMY_MAP_USED.csv"),
  file.path(MAPPING_DIR, "09_ACTUAL_FOUR_REGION_COMPLETE_CASE_DONORS.csv")
)
missing_paths <- required_paths[!file.exists(required_paths)]
if (length(missing_paths)) {
  stop("Required input file(s) missing:\n", paste(missing_paths, collapse = "\n"))
}

log_msg("ABC root: ", ABC_ROOT)
log_msg("Mapping directory: ", MAPPING_DIR)
log_msg("Output directory: ", OUT_DIR)
log_msg("Matrix path: ", MATRIX_PATH)
log_msg("H5AD sparse shape: read from group attribute first; dataset fallback enabled.")
log_msg("HDF5 64-bit/unsigned sparse pointers: bit64conversion='double'.")
log_msg("Large sparse data arrays: HDF5 start/count hyperslab reads; no 32-bit R index vectors.")
log_msg("Sparse matrix will be read in chunks; no dense matrix is created.")

# -------------------------- PRE-SPECIFIED GENE PANEL -------------------------

gene_panel <- data.frame(
  gene_symbol = c(
    "IDO1","IDO2","TDO2","AFMID","KMO","KYNU","HAAO","QPRT","ACMSD","NADSYN1",
    "NAPRT","NAMPT","NMRK1","NMRK2","NMNAT1","NMNAT2","NMNAT3",
    "SLC25A51","SLC25A52",
    "NADK","NADK2",
    "CD38","BST1","SIRT1","SIRT2","SIRT3","SIRT4","SIRT5","SIRT6","SIRT7",
    "PARP1","PARP2","PARP3","PARP4","PARP5A","PARP5B","PARP6","PARP7",
    "PARP8","PARP9","PARP10","PARP11","PARP12","PARP13","PARP14","PARP15","PARP16",
    "ENPP1","NT5E",
    "NNT","GSR","G6PD","PGD","IDH1","IDH2","ME1","TXNRD1","TXNRD2",
    "GPX1","GPX3","GPX4","PRDX3","PRDX5","SOD2"
  ),
  module = c(
    rep("M1_DE_NOVO_TRP_KYNURENINE",10),
    rep("M2_PREISS_HANDLER_SALVAGE",7),
    rep("M3_MITOCHONDRIAL_NAD_TRANSPORT",2),
    rep("M4_NADP_SYNTHESIS",2),
    rep("M5_NAD_CONSUMPTION",28),
    rep("M6_REDOX_CONTEXT",15)
  ),
  stringsAsFactors = FALSE
)
gene_panel$gene_symbol_upper <- toupper(gene_panel$gene_symbol)
if (nrow(gene_panel) != 64L || anyDuplicated(gene_panel$gene_symbol)) {
  stop("Internal gene panel integrity check failed; expected 64 unique symbols.")
}
gene_panel <- data.table::as.data.table(gene_panel)
write_csv(gene_panel, "00_PRE_SPECIFIED_64_GENE_NAD_PANEL.csv")

PRIMARY_CELLTYPES <- c(
  "Astrocyte",
  "Immune subclass (Micro-PVM-containing taxonomy)",
  "Oligodendrocyte",
  "OPC",
  "Neuronal: Glutamatergic",
  "Neuronal: GABAergic"
)
EXPLORATORY_CELLTYPES <- c(
  "Endothelial (exploratory)",
  "VLMC & Perivascular (exploratory)"
)
ALL_CELLTYPES <- c(PRIMARY_CELLTYPES, EXPLORATORY_CELLTYPES)
REGIONS <- names(H5AD_FILES)

# ------------------------------- HDF5 HELPERS --------------------------------

h5_read_1d <- function(file, path, start1, n) {
  if (n <= 0) return(numeric(0))

  # Use an HDF5 hyperslab (start/count), not an R integer index vector.
  # The sparse `data` arrays in ITG/MTG exceed 2^31 elements, so their
  # 1-based offsets may exceed R's 32-bit integer range.
  # HDF5 hyperslab coordinates are passed as doubles and remain exact here
  # because all offsets are far below 2^53.
  start1 <- as.numeric(start1)
  n <- as.integer(n)

  out <- rhdf5::h5read(
    file = file,
    name = path,
    start = start1,
    count = n,
    bit64conversion = "double",
    drop = TRUE
  )
  as.vector(out)
}

h5_dataset_length <- function(h5tab, group, name) {
  gn <- norm_group(h5tab$group)
  ix <- which(gn == norm_group(group) & h5tab$name == name)
  if (!length(ix)) return(NA_real_)
  dm <- as.character(h5tab$dim[ix[1]])
  if (is.na(dm) || !nzchar(dm)) return(NA_real_)
  vals <- suppressWarnings(as.numeric(strsplit(dm, " x ", fixed = TRUE)[[1]]))
  if (!length(vals) || anyNA(vals)) return(NA_real_)
  prod(vals)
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

read_sparse_matrix_info <- function(file, matrix_path, h5tab, n_obs, n_var) {
  mp <- sub("/+$", "", matrix_path)
  if (!startsWith(mp, "/")) mp <- paste0("/", mp)
  group_norm <- norm_group(mp)

  parent <- sub("/[^/]+$", "", group_norm)
  leaf <- sub("^.*/", "", group_norm)
  if (!nzchar(parent)) parent <- ""

  direct <- which(norm_group(h5tab$group) == parent &
                  h5tab$name == leaf & h5tab$otype == "H5I_DATASET")
  if (length(direct)) {
    stop("Matrix ", mp, " is stored as a dense HDF5 dataset. ",
         "This script intentionally refuses to densify it.")
  }

  child_group <- group_norm
  child_names <- h5tab$name[norm_group(h5tab$group) == child_group]
  needed <- c("data", "indices", "indptr")
  if (!all(needed %in% child_names)) {
    stop("Matrix ", mp, " is not a supported sparse H5AD group. ",
         "Expected children: data, indices, indptr.")
  }

  # AnnData/H5AD sparse matrices commonly store `shape` as an HDF5
  # GROUP ATTRIBUTE (attrs[["shape"]]), not as a child dataset /X/shape.
  # Prefer the standard attribute representation; retain a dataset fallback
  # for nonstandard/legacy exports.
  attrs <- tryCatch(
    rhdf5::h5readAttributes(file, mp),
    error = function(e) list()
  )

  shape <- suppressWarnings(as.numeric(unlist(
    attrs[["shape"]], use.names = FALSE
  )))
  shape_source <- "group_attribute"

  if (length(shape) != 2L || anyNA(shape) ||
      any(!is.finite(shape)) || any(shape <= 0) ||
      any(abs(shape - round(shape)) > 0)) {
    shape <- tryCatch(
      suppressWarnings(as.numeric(unlist(
        rhdf5::h5read(file, paste0(mp, "/shape")),
        use.names = FALSE
      ))),
      error = function(e) numeric(0)
    )
    shape_source <- "shape_dataset_fallback"
  }

  if (length(shape) != 2L || anyNA(shape) ||
      any(!is.finite(shape)) || any(shape <= 0) ||
      any(abs(shape - round(shape)) > 0)) {
    attr_names <- if (length(attrs)) paste(names(attrs), collapse = ", ") else "(none)"
    stop(
      "Could not obtain a valid 2D sparse matrix shape from ", mp,
      ". HDF5 group attributes: ", attr_names,
      ". The script checked the standard `shape` group attribute and the ",
      "legacy ", mp, "/shape dataset fallback."
    )
  }
  shape <- as.numeric(round(shape))

  if (!identical(as.numeric(shape), as.numeric(c(n_obs, n_var)))) {
    stop("Matrix shape mismatch at ", mp, ": found ",
         paste(shape, collapse = " x "), "; expected ",
         n_obs, " x ", n_var, " (obs x var). ",
         "Shape source: ", shape_source, ".")
  }

  encoding <- tolower(as.character(attrs[["encoding-type"]]))
  if (!length(encoding) || is.na(encoding) || !nzchar(encoding)) {
    encoding <- "unknown"
  }

  nnz <- h5_dataset_length(h5tab, child_group, "data")
  ptr_len <- h5_dataset_length(h5tab, child_group, "indptr")
  if (is.na(nnz) || is.na(ptr_len)) {
    stop("Could not determine sparse data/indptr lengths for ", mp)
  }

  if (grepl("csr", encoding, fixed = TRUE)) {
    orientation <- "CSR"
  } else if (grepl("csc", encoding, fixed = TRUE)) {
    orientation <- "CSC"
  } else if (ptr_len == n_obs + 1) {
    orientation <- "CSR_INFERRED_FROM_INDPTR_LENGTH"
  } else if (ptr_len == n_var + 1) {
    orientation <- "CSC_INFERRED_FROM_INDPTR_LENGTH"
  } else {
    stop("Unknown sparse orientation for ", mp,
         "; encoding=", encoding, "; indptr length=", ptr_len)
  }

  if (orientation == "CSR_INFERRED_FROM_INDPTR_LENGTH") orientation <- "CSR"
  if (orientation == "CSC_INFERRED_FROM_INDPTR_LENGTH") orientation <- "CSC"

  expected_ptr <- if (orientation == "CSR") n_obs + 1 else n_var + 1
  if (ptr_len != expected_ptr) {
    stop("Sparse indptr length inconsistent with ", orientation,
         " orientation in ", mp)
  }

  data_path <- paste0(mp, "/data")
  sample_n <- as.integer(min(20000, nnz))
  sample_starts <- unique(as.numeric(c(
    1,
    max(1, floor(nnz / 2) - floor(sample_n / 2)),
    max(1, nnz - sample_n + 1)
  )))
  samples <- list()
  for (st in sample_starts) {
    take <- as.integer(min(sample_n, nnz - st + 1))
    if (take > 0) samples[[length(samples) + 1L]] <-
      as.numeric(h5_read_1d(file, data_path, st, take))
  }
  vals <- unlist(samples, use.names = FALSE)
  frac_noninteger <- if (length(vals)) {
    mean(abs(vals - round(vals)) > 1e-6)
  } else NA_real_
  min_value <- if (length(vals)) min(vals, na.rm = TRUE) else NA_real_
  max_value <- if (length(vals)) max(vals, na.rm = TRUE) else NA_real_
  negative_n <- if (length(vals)) sum(vals < -1e-8, na.rm = TRUE) else NA_integer_

  if (!length(vals) || is.na(frac_noninteger) ||
      frac_noninteger > 0 || min_value < -1e-8) {
    stop(
      "The sampled values in ", mp,
      " are not nonnegative integer-like raw counts. ",
      "fraction_noninteger=", frac_noninteger,
      "; min=", min_value,
      ". Do not pseudobulk-sum this matrix until the correct raw-count layer is identified."
    )
  }

  data.frame(
    matrix_path = mp,
    encoding_attribute = encoding,
    shape_source = shape_source,
    orientation = orientation,
    n_obs = n_obs,
    n_var = n_var,
    nnz = nnz,
    indptr_length = ptr_len,
    sampled_values = length(vals),
    sampled_fraction_noninteger = frac_noninteger,
    sampled_min = min_value,
    sampled_max = max_value,
    sampled_negative_n = negative_n,
    count_like_sample_check = TRUE,
    stringsAsFactors = FALSE
  )
}

# ---------------------------- VAR / GENE MAPPING ------------------------------

read_var_axis <- function(file, h5tab, n_var) {
  var_fields <- unique(h5tab$name[norm_group(h5tab$group) == "var"])
  var_attrs <- tryCatch(rhdf5::h5readAttributes(file, "/var"),
                        error = function(e) list())
  idx_attr <- var_attrs[["_index"]]
  if (is.null(idx_attr) || !length(idx_attr)) idx_attr <- "_index"
  idx_field <- as.character(idx_attr[1])

  candidate_fields <- unique(c(
    idx_field, "_index", "gene_identifier", "gene_id", "gene_ids",
    "feature_id", "feature_ids", "gene_symbol", "gene_symbols",
    "symbol", "gene_name", "gene_names", "feature_name"
  ))
  candidate_fields <- candidate_fields[candidate_fields %in% var_fields]

  values <- list()
  for (nm in candidate_fields) {
    v <- tryCatch(read_h5ad_vector(file, "var", nm, h5tab),
                  error = function(e) NULL)
    if (!is.null(v) && length(v) == n_var) values[[nm]] <- v
  }
  if (!length(values)) stop("No usable var-axis fields found in ", basename(file))
  list(values = values, fields = names(values), index_field = idx_field)
}

find_gene_column <- function(nms, candidates) {
  clean <- tolower(gsub("[^a-z0-9]", "", nms))
  cand <- tolower(gsub("[^a-z0-9]", "", candidates))
  ix <- match(cand, clean)
  ix <- ix[!is.na(ix)]
  if (!length(ix)) return(NA_character_)
  nms[ix[1]]
}

map_gene_panel_to_var <- function(region, var_axis, gene_registry) {
  reg_names <- names(gene_registry)
  symbol_col <- find_gene_column(
    reg_names, c("gene_symbol", "gene_symbols", "symbol", "gene_name")
  )
  id_col <- find_gene_column(
    reg_names, c("gene_identifier", "gene_id", "gene_ids",
                 "ensembl_id", "feature_id", "gene_identifier_version")
  )

  reg <- data.table::as.data.table(gene_registry)
  if (!is.na(symbol_col)) {
    reg[, symbol_upper_tmp := toupper(norm_chr(get(symbol_col)))]
  } else {
    reg[, symbol_upper_tmp := NA_character_]
  }

  var_values <- var_axis$values
  var_symbol_fields <- names(var_values)[
    tolower(gsub("[^a-z0-9]", "", names(var_values))) %in%
      c("genesymbol","genesymbols","symbol","genename","genenames","featurename")
  ]
  var_id_fields <- names(var_values)[
    tolower(gsub("[^a-z0-9]", "", names(var_values))) %in%
      c("geneidentifier","geneid","geneids","featureid","featureids","index")
  ]
  if (var_axis$index_field %in% names(var_values)) {
    var_id_fields <- unique(c(var_axis$index_field, var_id_fields))
  }
  # Some H5AD files expose the dataframe index as "_index".
  if ("_index" %in% names(var_values)) {
    var_id_fields <- unique(c("_index", var_id_fields))
  }

  out <- vector("list", nrow(gene_panel))
  for (i in seq_len(nrow(gene_panel))) {
    sym <- gene_panel$gene_symbol_upper[i]
    candidate_idx <- integer(0)
    method <- character(0)

    # Match symbols both in explicit symbol columns and in the H5AD var index.
    # Some AnnData exports store gene symbols directly as the dataframe index.
    direct_fields <- unique(c(var_symbol_fields, var_id_fields))
    for (sf in direct_fields) {
      v <- toupper(norm_chr(var_values[[sf]]))
      hit <- which(v == sym)
      if (length(hit)) {
        candidate_idx <- c(candidate_idx, hit)
        method <- c(method, rep(paste0("direct_symbol_or_index:", sf), length(hit)))
      }
    }

    if (!is.na(id_col) && !is.na(symbol_col)) {
      reg_ids <- norm_chr(reg[symbol_upper_tmp == sym, get(id_col)])
      reg_ids <- unique(reg_ids[!is.na(reg_ids)])
      if (length(reg_ids)) {
        for (idf in var_id_fields) {
          v <- norm_chr(var_values[[idf]])
          hit <- which(v %in% reg_ids)
          if (length(hit)) {
            candidate_idx <- c(candidate_idx, hit)
            method <- c(method, rep(paste0("registry_id:", idf), length(hit)))
          }
        }
      }
    }

    candidate_idx <- unique(candidate_idx)
    status <- if (length(candidate_idx) == 1L) "MAPPED" else
      if (length(candidate_idx) > 1L) "AMBIGUOUS" else "NOT_FOUND"

    vi <- if (length(candidate_idx) == 1L) candidate_idx[1] else NA_integer_
    vi_label <- NA_character_
    if (!is.na(vi)) {
      pref <- c(var_axis$index_field, "_index", var_id_fields, var_symbol_fields)
      pref <- unique(pref[pref %in% names(var_values)])
      if (length(pref)) vi_label <- norm_chr(var_values[[pref[1]]][vi])
    }

    out[[i]] <- data.frame(
      region = region,
      gene_symbol = gene_panel$gene_symbol[i],
      module = gene_panel$module[i],
      status = status,
      var_index_1based = vi,
      var_index_label = vi_label,
      mapping_evidence = if (length(method)) paste(unique(method), collapse = ";") else NA_character_,
      stringsAsFactors = FALSE
    )
  }
  data.table::rbindlist(out, fill = TRUE)
}

# ------------------------------ LOAD METADATA --------------------------------

log_msg("Loading membership, library and taxonomy metadata.")
membership <- data.table::fread(
  file.path(ABC_ROOT, "cell_to_cluster_membership.csv"),
  select = c("cell_label", "cluster_alias"),
  showProgress = TRUE
)
membership[, cell_label := norm_chr(cell_label)]
membership[, cluster_alias := norm_alias(cluster_alias)]
membership <- unique(membership[!is.na(cell_label)])
if (anyDuplicated(membership$cell_label)) {
  stop("cell_to_cluster_membership has duplicated cell_label values.")
}

library_meta <- data.table::fread(file.path(ABC_ROOT, "library.csv"),
                                  showProgress = FALSE)
required_lib <- c("library_label", "donor_label", "region_of_interest_label")
if (!all(required_lib %in% names(library_meta))) {
  stop("library.csv missing required columns: ",
       paste(setdiff(required_lib, names(library_meta)), collapse = ", "))
}
library_meta <- unique(library_meta[, ..required_lib])
library_meta[, library_label := norm_chr(library_label)]
library_meta[, donor_label := norm_chr(donor_label)]
library_meta[, region_of_interest_label := norm_chr(region_of_interest_label)]
if (anyDuplicated(library_meta$library_label)) {
  stop("library.csv contains duplicated library_label.")
}

taxonomy <- data.table::fread(
  file.path(MAPPING_DIR, "01_TAXONOMY_MAP_USED.csv"),
  showProgress = FALSE
)
if (!all(c("cluster_alias", "Class", "Subclass", "Supertype") %in% names(taxonomy))) {
  stop("01_TAXONOMY_MAP_USED.csv lacks required taxonomy columns.")
}
taxonomy[, cluster_alias := norm_alias(cluster_alias)]
taxonomy <- unique(taxonomy[, .(cluster_alias, Class, Subclass, Supertype)])
if (anyDuplicated(taxonomy$cluster_alias)) {
  stop("Taxonomy map has duplicated cluster_alias.")
}

gene_registry <- data.table::fread(file.path(ABC_ROOT, "gene.csv"),
                                   showProgress = FALSE)
complete_donor_file <- data.table::fread(
  file.path(MAPPING_DIR, "09_ACTUAL_FOUR_REGION_COMPLETE_CASE_DONORS.csv"),
  showProgress = FALSE
)
if (!"donor_label" %in% names(complete_donor_file)) {
  stop("Complete-case donor file lacks donor_label.")
}
known_common_donors <- unique(norm_chr(complete_donor_file$donor_label))

# --------------------------- PREFLIGHT ALL REGIONS ----------------------------

region_preflight <- list()
region_gene_maps <- list()
region_var_axes <- list()

for (region in REGIONS) {
  file <- H5AD_FILES[[region]]
  log_msg("Preflight matrix and var axis: ", region)
  h5tab <- rhdf5::h5ls(file, recursive = TRUE)

  # Save the H5AD object/layer inventory before validating X. If X is not
  # raw-count-like, this inventory lets us identify a possible counts layer.
  top_level <- unique(h5tab$name[norm_group(h5tab$group) == ""])
  write_csv(
    data.frame(region = region, top_level_object = top_level,
               stringsAsFactors = FALSE),
    paste0("CHECKPOINT_", region, "_H5AD_TOP_LEVEL_OBJECTS.csv")
  )
  layer_inventory <- h5tab[norm_group(h5tab$group) == "layers",
                           intersect(c("name", "otype", "dclass", "dim"), names(h5tab)),
                           drop = FALSE]
  if (!nrow(layer_inventory)) {
    layer_inventory <- data.frame(name = character(), otype = character(),
                                   dclass = character(), dim = character())
  }
  write_csv(layer_inventory, paste0("CHECKPOINT_", region, "_H5AD_LAYERS_INVENTORY.csv"))

  # obs / var sizes are read from metadata only.
  cell_label <- read_h5ad_vector(file, "obs", "cell_label", h5tab)
  n_obs <- length(cell_label)
  var_fields <- unique(h5tab$name[norm_group(h5tab$group) == "var"])
  var_attrs <- tryCatch(rhdf5::h5readAttributes(file, "/var"),
                        error = function(e) list())
  idx_attr <- var_attrs[["_index"]]
  idx_field <- if (!is.null(idx_attr) && length(idx_attr)) as.character(idx_attr[1]) else "_index"
  if (!idx_field %in% var_fields && "_index" %in% var_fields) idx_field <- "_index"
  if (!idx_field %in% var_fields) {
    stop_with_log("Cannot identify H5AD var index field for ", region,
                  ". var fields: ", paste(var_fields, collapse = " | "))
  }
  var_index_values <- read_h5ad_vector(file, "var", idx_field, h5tab)
  n_var <- length(var_index_values)

  matrix_info <- tryCatch(
    read_sparse_matrix_info(file, MATRIX_PATH, h5tab, n_obs, n_var),
    error = function(e) stop_with_log(region, " matrix preflight failed: ",
                                       conditionMessage(e))
  )
  matrix_info$region <- region
  region_preflight[[region]] <- matrix_info
  write_csv(matrix_info, paste0("CHECKPOINT_", region, "_MATRIX_PREFLIGHT.csv"))

  var_axis <- read_var_axis(file, h5tab, n_var)
  region_var_axes[[region]] <- var_axis
  gene_map <- map_gene_panel_to_var(region, var_axis, gene_registry)
  region_gene_maps[[region]] <- gene_map

  write_csv(gene_map, paste0("CHECKPOINT_", region, "_GENE_PANEL_MAPPING.csv"))
  log_msg(
    region, " | ", matrix_info$orientation,
    " | ", n_obs, " cells x ", n_var, " genes",
    " | nnz=", format(matrix_info$nnz, scientific = FALSE),
    " | mapped genes=", sum(gene_map$status == "MAPPED")
  )
  rm(h5tab, cell_label, var_index_values)
  gc(verbose = FALSE)
}

preflight_df <- data.table::rbindlist(region_preflight, fill = TRUE)
gene_map_all <- data.table::rbindlist(region_gene_maps, fill = TRUE)
write_csv(preflight_df, "01_H5AD_SPARSE_MATRIX_PREFLIGHT.csv")
write_csv(gene_map_all, "02_NAD_GENE_PANEL_VAR_AXIS_MAPPING_BY_REGION.csv")

mapped_by_region <- lapply(REGIONS, function(r) {
  region_gene_maps[[r]][status == "MAPPED", gene_symbol]
})
names(mapped_by_region) <- REGIONS
common_genes <- gene_panel$gene_symbol[
  gene_panel$gene_symbol %in% Reduce(intersect, mapped_by_region)
]
if (length(common_genes) < 40L) {
  stop_with_log(
    "Fewer than 40 pre-specified genes are mapped in all four regions (",
    length(common_genes), "). Review 02_NAD_GENE_PANEL_VAR_AXIS_MAPPING_BY_REGION.csv."
  )
}
write_csv(
  gene_panel[match(common_genes, gene_panel$gene_symbol), ],
  "03_COMMON_NAD_GENE_PANEL_ACROSS_FOUR_REGIONS.csv"
)
log_msg("Common genes across all four regions: ", length(common_genes),
        " / 64 pre-specified genes.")

# --------------------------- CELLTYPE METADATA MAP ---------------------------

make_region_cell_metadata <- function(region, file) {
  log_msg("Building cell-level metadata groups: ", region)
  h5tab <- rhdf5::h5ls(file, recursive = TRUE)
  cell_label <- read_h5ad_vector(file, "obs", "cell_label", h5tab)
  library_label <- read_h5ad_vector(file, "obs", "library_label", h5tab)
  if (length(cell_label) != length(library_label)) {
    stop("cell_label / library_label length mismatch in ", region)
  }

  mi <- match(cell_label, membership$cell_label)
  if (anyNA(mi)) {
    stop(region, ": unmatched cell_label in cell_to_cluster_membership: ",
         sum(is.na(mi)))
  }
  cluster_alias <- membership$cluster_alias[mi]

  li <- match(library_label, library_meta$library_label)
  if (anyNA(li)) {
    stop(region, ": unmatched library_label in library.csv: ",
         sum(is.na(li)))
  }
  donor_label <- library_meta$donor_label[li]
  region_label <- library_meta$region_of_interest_label[li]
  if (anyNA(donor_label)) stop(region, ": donor_label missing after library join.")
  if (any(region_label != region, na.rm = TRUE)) {
    bad <- unique(region_label[region_label != region & !is.na(region_label)])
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
  analysis_celltype[!is.na(sub) & sub == "Endothelial"] <- "Endothelial (exploratory)"
  analysis_celltype[!is.na(sub) & sub == "VLMC & Perivascular"] <-
    "VLMC & Perivascular (exploratory)"

  obs <- data.table::data.table(
    cell_row = seq_along(cell_label),
    cell_label = cell_label,
    library_label = library_label,
    donor_label = donor_label,
    region = region,
    source_Class = cls,
    source_Subclass = sub,
    source_Supertype = sup,
    analysis_celltype = analysis_celltype
  )

  observed_donors <- sort(unique(obs$donor_label))
  group_obs <- obs[!is.na(analysis_celltype)]
  if (!nrow(group_obs)) stop(region, ": no cells mapped to selected cell types.")

  group_obs[, group_id := .GRP, by = .(donor_label, region, analysis_celltype)]
  group_meta <- group_obs[, .(
    donor_label = donor_label[1],
    region = region[1],
    analysis_celltype = analysis_celltype[1],
    n_nuclei = as.numeric(.N),
    n_libraries = as.numeric(data.table::uniqueN(library_label))
  ), by = group_id]
  data.table::setorder(group_meta, group_id)

  group_id_vec <- integer(nrow(obs))
  group_id_vec[group_obs$cell_row] <- as.integer(group_obs$group_id)

  qc <- data.frame(
    region = region,
    n_obs = nrow(obs),
    n_membership_matched = length(cell_label),
    membership_match_rate = 1,
    n_library_matched = length(cell_label),
    library_match_rate = 1,
    n_taxonomy_matched = length(cell_label),
    taxonomy_match_rate = 1,
    n_selected_celltype_cells = nrow(group_obs),
    n_donors_actual = length(observed_donors),
    n_pseudobulk_groups = nrow(group_meta),
    stringsAsFactors = FALSE
  )

  list(
    group_meta = group_meta,
    group_id_vec = group_id_vec,
    observed_donors = observed_donors,
    qc = qc
  )
}

# --------------------------- SPARSE CHUNK READER -----------------------------

process_region_matrix <- function(region, file, matrix_info, group_info,
                                  target_gene_symbols, target_var_indices) {
  orientation <- matrix_info$orientation
  matrix_path <- matrix_info$matrix_path
  n_obs <- as.integer(matrix_info$n_obs)
  n_var <- as.integer(matrix_info$n_var)
  data_path <- paste0(matrix_path, "/data")
  indices_path <- paste0(matrix_path, "/indices")
  indptr_path <- paste0(matrix_path, "/indptr")

  log_msg("Reading sparse indptr for ", region, " (", orientation, ").")
  # The CSR indptr terminal value is the cumulative number of nonzeros.
  # ITG and MTG exceed 2^31, and AnnData stores these pointers as unsigned/
  # wide integer values. rhdf5's default integer conversion can turn values
  # outside signed 32-bit range into NA. Explicit double conversion is exact
  # for these offsets (< 2^53) and prevents the overflow.
  indptr_raw <- rhdf5::h5read(
    file = file,
    name = indptr_path,
    bit64conversion = "double",
    drop = TRUE
  )
  indptr <- as.numeric(unlist(indptr_raw, use.names = FALSE))
  expected_ptr <- if (orientation == "CSR") n_obs + 1L else n_var + 1L

  if (anyNA(indptr) || any(!is.finite(indptr))) {
    stop(
      region, ": indptr still contains NA/non-finite values after ",
      "bit64conversion='double'. Inspect HDF5 datatype and rhdf5 version."
    )
  }
  if (length(indptr) != expected_ptr ||
      indptr[1] != 0 ||
      any(diff(indptr) < 0) ||
      tail(indptr, 1) != as.numeric(matrix_info$nnz)) {
    stop(region, ": sparse indptr integrity check failed. ",
         "length=", length(indptr), "; expected=", expected_ptr,
         "; first=", indptr[1], "; terminal=", tail(indptr, 1),
         "; expected nnz=", matrix_info$nnz)
  }

  group_meta <- group_info$group_meta
  group_id_vec <- group_info$group_id_vec
  n_groups <- nrow(group_meta)
  n_genes <- length(target_gene_symbols)

  pb_sum <- matrix(0, nrow = n_groups, ncol = n_genes,
                   dimnames = list(NULL, target_gene_symbols))
  pb_total_umi <- numeric(n_groups)

  if (orientation == "CSR") {
    chunk_size <- CSR_CHUNK_CELLS
    n_units <- n_obs
  } else {
    chunk_size <- CSC_CHUNK_GENES
    n_units <- n_var
  }
  n_chunks <- ceiling(n_units / chunk_size)

  file_info <- file.info(file)
  file_size <- as.numeric(file_info$size)
  file_mtime <- as.numeric(file_info$mtime)
  checkpoint_file <- file.path(
    OUT_DIR, paste0("CHECKPOINT_", region, "_PSEUDOBULK_PROGRESS.rds")
  )

  next_chunk <- 1L
  if (file.exists(checkpoint_file)) {
    old <- tryCatch(readRDS(checkpoint_file), error = function(e) NULL)
    if (!is.null(old) &&
        identical(old$region, region) &&
        identical(old$file_size, file_size) &&
        identical(old$file_mtime, file_mtime) &&
        identical(old$n_groups, n_groups) &&
        identical(old$target_gene_symbols, target_gene_symbols) &&
        identical(old$orientation, orientation) &&
        identical(dim(old$pb_sum), dim(pb_sum))) {
      pb_sum <- old$pb_sum
      pb_total_umi <- old$pb_total_umi
      next_chunk <- as.integer(old$next_chunk)
      log_msg(region, ": resuming at chunk ", next_chunk, "/", n_chunks)
    } else {
      log_msg(region, ": old checkpoint did not match current inputs; restarting region.")
    }
  }

  if (next_chunk <= n_chunks) for (chunk_i in seq.int(next_chunk, n_chunks)) {
    if (orientation == "CSR") {
      i1 <- (chunk_i - 1L) * chunk_size + 1L
      i2 <- min(n_obs, chunk_i * chunk_size)
      chunk_n <- i2 - i1 + 1L
      ptr_chunk <- indptr[i1:(i2 + 1L)]
      row_nnz <- as.integer(diff(ptr_chunk))
      nnz_n <- sum(row_nnz)

      if (nnz_n > 0) {
        start0 <- ptr_chunk[1]
        vals <- as.numeric(h5_read_1d(file, data_path, start0 + 1, nnz_n))
        idx0 <- as.integer(h5_read_1d(file, indices_path, start0 + 1, nnz_n))
        row_local <- rep(seq_len(chunk_n), times = row_nnz)
        if (length(vals) != length(idx0) || length(vals) != length(row_local)) {
          stop(region, ": CSR chunk lengths do not agree at chunk ", chunk_i)
        }

        # Full-transcriptome UMI denominator for each pseudobulk group.
        row_tot_dt <- data.table::data.table(
          row_local = row_local, value = vals
        )[, .(umi = sum(value)), by = row_local]
        row_totals <- numeric(chunk_n)
        row_totals[row_tot_dt$row_local] <- row_tot_dt$umi
        gid_rows <- group_id_vec[i1:i2]
        total_dt <- data.table::data.table(
          gid = gid_rows, umi = row_totals
        )[gid > 0L, .(umi = sum(umi)), by = gid]
        if (nrow(total_dt)) {
          pb_total_umi[total_dt$gid] <-
            pb_total_umi[total_dt$gid] + total_dt$umi
        }

        # Pre-specified target genes only.
        gene_pos <- match(idx0 + 1L, target_var_indices)
        gid_nz <- gid_rows[row_local]
        keep <- !is.na(gene_pos) & gid_nz > 0L
        if (any(keep)) {
          target_dt <- data.table::data.table(
            gid = gid_nz[keep],
            gene = gene_pos[keep],
            value = vals[keep]
          )[, .(value = sum(value)), by = .(gid, gene)]
          ij <- cbind(target_dt$gid, target_dt$gene)
          pb_sum[ij] <- pb_sum[ij] + target_dt$value
        }
      }

    } else {
      j1 <- (chunk_i - 1L) * chunk_size + 1L
      j2 <- min(n_var, chunk_i * chunk_size)
      chunk_n <- j2 - j1 + 1L
      ptr_chunk <- indptr[j1:(j2 + 1L)]
      col_nnz <- as.integer(diff(ptr_chunk))
      nnz_n <- sum(col_nnz)

      if (nnz_n > 0) {
        start0 <- ptr_chunk[1]
        vals <- as.numeric(h5_read_1d(file, data_path, start0 + 1, nnz_n))
        row0 <- as.integer(h5_read_1d(file, indices_path, start0 + 1, nnz_n))
        col_local <- rep(seq_len(chunk_n), times = col_nnz)
        if (length(vals) != length(row0) || length(vals) != length(col_local)) {
          stop(region, ": CSC chunk lengths do not agree at chunk ", chunk_i)
        }
        row_idx <- row0 + 1L
        if (any(row_idx < 1L | row_idx > n_obs)) {
          stop(region, ": CSC row index out of range at chunk ", chunk_i)
        }
        gid_nz <- group_id_vec[row_idx]

        # Full-transcriptome UMI denominator.
        total_dt <- data.table::data.table(
          gid = gid_nz, value = vals
        )[gid > 0L, .(umi = sum(value)), by = gid]
        if (nrow(total_dt)) {
          pb_total_umi[total_dt$gid] <-
            pb_total_umi[total_dt$gid] + total_dt$umi
        }

        # Target gene counts.
        col_global <- j1 + col_local - 1L
        gene_pos <- match(col_global, target_var_indices)
        keep <- !is.na(gene_pos) & gid_nz > 0L
        if (any(keep)) {
          target_dt <- data.table::data.table(
            gid = gid_nz[keep],
            gene = gene_pos[keep],
            value = vals[keep]
          )[, .(value = sum(value)), by = .(gid, gene)]
          ij <- cbind(target_dt$gid, target_dt$gene)
          pb_sum[ij] <- pb_sum[ij] + target_dt$value
        }
      }
    }

    if (chunk_i %% 5L == 0L || chunk_i == n_chunks) {
      log_msg(region, " | chunk ", chunk_i, "/", n_chunks,
              " | progress ", sprintf("%.1f", 100 * chunk_i / n_chunks), "%")
    }

    if (chunk_i %% CHECKPOINT_EVERY_N_CHUNKS == 0L || chunk_i == n_chunks) {
      saveRDS(
        list(
          region = region,
          file_size = file_size,
          file_mtime = file_mtime,
          n_groups = n_groups,
          target_gene_symbols = target_gene_symbols,
          orientation = orientation,
          next_chunk = chunk_i + 1L,
          pb_sum = pb_sum,
          pb_total_umi = pb_total_umi
        ),
        checkpoint_file,
        compress = FALSE
      )
    }
    cleanup_names <- c(
      "vals", "idx0", "row_local", "row_tot_dt", "row_totals",
      "gid_rows", "gene_pos", "gid_nz", "keep", "target_dt",
      "total_dt", "row0", "col_local", "row_idx", "col_global",
      "col_nnz", "row_nnz", "ptr_chunk", "nnz_n", "start0",
      "i1", "i2", "j1", "j2", "chunk_n"
    )
    rm(list = intersect(cleanup_names, ls()))
    gc(verbose = FALSE)
  }

  if (any(pb_total_umi < 0) || any(!is.finite(pb_total_umi))) {
    stop(region, ": invalid pseudobulk total UMI values.")
  }
  if (any(abs(pb_sum - round(pb_sum)) > 1e-6)) {
    stop(region, ": pseudobulk target counts are not integer-like.")
  }

  list(
    region = region,
    group_meta = group_meta,
    counts = round(pb_sum),
    total_umi = pb_total_umi,
    matrix_info = matrix_info,
    file_size = file_size,
    file_mtime = file_mtime
  )
}

# ------------------------- EXTRACT REGION PSEUDOBULKS -------------------------

region_results <- list()
region_qc <- list()
region_donor_sets <- list()

for (region in REGIONS) {
  file <- H5AD_FILES[[region]]
  log_msg("Preparing pseudobulk metadata for ", region)
  group_info <- make_region_cell_metadata(region, file)
  region_donor_sets[[region]] <- group_info$observed_donors
  region_qc[[region]] <- group_info$qc

  gene_map <- region_gene_maps[[region]]
  gene_map <- gene_map[match(common_genes, gene_map$gene_symbol), ]
  if (anyNA(gene_map$var_index_1based) ||
      anyDuplicated(gene_map$var_index_1based)) {
    stop(region, ": common gene var indices are missing or duplicated.")
  }
  target_var_indices <- as.integer(gene_map$var_index_1based)

  result_file <- file.path(OUT_DIR, paste0("PSEUDOBULK_", region, "_RESULT.rds"))
  fi <- file.info(file)
  result_loaded <- FALSE

  if (file.exists(result_file)) {
    old_result <- tryCatch(readRDS(result_file), error = function(e) NULL)
    if (!is.null(old_result) &&
        identical(old_result$file_size, as.numeric(fi$size)) &&
        identical(old_result$file_mtime, as.numeric(fi$mtime)) &&
        identical(colnames(old_result$counts), common_genes) &&
        identical(old_result$region, region)) {
      log_msg(region, ": reusing completed region result checkpoint.")
      region_results[[region]] <- old_result
      result_loaded <- TRUE
    }
  }

  if (!result_loaded) {
    log_msg(region, ": starting chunked pseudobulk extraction.")
    res <- process_region_matrix(
      region = region,
      file = file,
      matrix_info = region_preflight[[region]],
      group_info = group_info,
      target_gene_symbols = common_genes,
      target_var_indices = target_var_indices
    )
    saveRDS(res, result_file, compress = FALSE)
    region_results[[region]] <- res
  }

  # Per-region checkpoint CSVs are written immediately after completion.
  res <- region_results[[region]]
  meta <- data.table::copy(res$group_meta)
  meta[, total_umi := as.numeric(res$total_umi)]
  meta[, region := region]
  counts_df <- as.data.frame(res$counts, check.names = FALSE)
  names(counts_df) <- common_genes
  region_table <- cbind(as.data.frame(meta), counts_df)
  write_csv(region_table, paste0("CHECKPOINT_", region, "_PSEUDOBULK_COUNTS.csv"))
  log_msg(region, ": pseudobulk groups=", nrow(meta),
          "; genes=", length(common_genes))
  rm(group_info, res, meta, counts_df, region_table)
  gc(verbose = FALSE)
}

# ----------------------------- COMBINE RESULTS -------------------------------

meta_parts <- list()
count_parts <- list()
for (region in REGIONS) {
  res <- region_results[[region]]
  meta <- data.table::copy(res$group_meta)
  meta[, total_umi := as.numeric(res$total_umi)]
  meta[, region := region]
  meta_parts[[region]] <- meta

  cdf <- as.data.frame(res$counts, check.names = FALSE)
  names(cdf) <- common_genes
  cdf <- data.table::as.data.table(cdf)
  cdf[, group_id := seq_len(nrow(cdf))]
  cdf[, region := region]
  count_parts[[region]] <- cdf
}
meta_all <- data.table::rbindlist(meta_parts, fill = TRUE)
counts_all <- data.table::rbindlist(count_parts, fill = TRUE)

# Use stable row key across metadata and count matrices.
meta_all[, row_key := paste(region, group_id, sep = "::")]
counts_all[, row_key := paste(region, group_id, sep = "::")]
data.table::setkey(meta_all, row_key)
data.table::setkey(counts_all, row_key)
if (!identical(meta_all$row_key, counts_all$row_key)) {
  stop("Metadata/count matrix row alignment check failed.")
}
counts_matrix <- as.matrix(counts_all[, ..common_genes])
storage.mode(counts_matrix) <- "numeric"

# Add full-transcriptome UMI-based CPM and log2CPM.
libsize <- as.numeric(meta_all$total_umi)
if (any(libsize <= 0 | !is.finite(libsize))) {
  stop("One or more pseudobulk groups have zero/invalid full-transcriptome UMI.")
}
cpm_matrix <- sweep(counts_matrix, 1, libsize / 1e6, "/")
log2cpm_matrix <- log2(cpm_matrix + 0.5)

# Recalculate four-region donor intersection from observed H5AD cell metadata.
common_donors_actual <- Reduce(intersect, region_donor_sets[REGIONS])
if (!setequal(common_donors_actual, known_common_donors)) {
  write_csv(
    data.frame(
      donor_label = union(common_donors_actual, known_common_donors),
      in_current_h5ad_intersection = union(common_donors_actual, known_common_donors) %in% common_donors_actual,
      in_stage4211_complete_case_file = union(common_donors_actual, known_common_donors) %in% known_common_donors
    ),
    "CHECKPOINT_DONOR_INTERSECTION_RECONCILIATION.csv"
  )
  stop("Current H5AD donor intersection differs from Stage 4.2.1.1 complete-case donor file.")
}
meta_all[, complete_four_region_donor := donor_label %in% common_donors_actual]

# Donor pathology / demographic metadata for downstream models.
donor_meta <- data.table::fread(file.path(ABC_ROOT, "donor.csv"),
                                showProgress = FALSE)
disease_meta <- data.table::fread(file.path(ABC_ROOT, "disease.csv"),
                                  showProgress = FALSE)
if (!"donor_label" %in% names(donor_meta) ||
    !"donor_label" %in% names(disease_meta)) {
  stop("donor.csv or disease.csv lacks donor_label.")
}
donor_meta[, donor_label := norm_chr(donor_label)]
disease_meta[, donor_label := norm_chr(donor_label)]
donor_meta <- unique(donor_meta)
disease_meta <- unique(disease_meta)
if (anyDuplicated(donor_meta$donor_label) ||
    anyDuplicated(disease_meta$donor_label)) {
  stop("donor.csv or disease.csv has multiple records per donor_label; ",
       "resolve metadata cardinality before merging.")
}
donor_meta_all <- merge(donor_meta, disease_meta, by = "donor_label",
                        all = TRUE, suffixes = c("_donor", "_disease"),
                        sort = FALSE)
meta_all <- merge(meta_all, donor_meta_all, by = "donor_label",
                  all.x = TRUE, sort = FALSE)

# Per-celltype four-region completeness, using >=20 and >=50 nuclei.
grid <- data.table::CJ(
  donor_label = common_donors_actual,
  analysis_celltype = ALL_CELLTYPES,
  region = REGIONS,
  unique = TRUE
)
observed_n <- meta_all[complete_four_region_donor == TRUE,
  .(donor_label, analysis_celltype, region, n_nuclei)
]
grid <- merge(grid, observed_n,
              by = c("donor_label", "analysis_celltype", "region"),
              all.x = TRUE, sort = FALSE)
grid[is.na(n_nuclei), n_nuclei := 0]
paired_flags <- grid[, .(
  n_regions_ge20 = sum(n_nuclei >= MIN_NUCLEI_PRIMARY),
  n_regions_ge50 = sum(n_nuclei >= MIN_NUCLEI_SENSITIVITY),
  complete_4region_min20 = all(n_nuclei >= MIN_NUCLEI_PRIMARY),
  complete_4region_min50 = all(n_nuclei >= MIN_NUCLEI_SENSITIVITY)
), by = .(donor_label, analysis_celltype)]
meta_all <- merge(meta_all, paired_flags,
                  by = c("donor_label", "analysis_celltype"),
                  all.x = TRUE, sort = FALSE)

# Re-align counts to metadata after merges (merge may reorder rows).
meta_all[, row_key := paste(region, group_id, sep = "::")]
data.table::setkey(meta_all, row_key)
data.table::setkey(counts_all, row_key)
counts_all <- counts_all[meta_all$row_key]
if (!identical(counts_all$row_key, meta_all$row_key)) {
  stop("Final metadata and count row alignment failed after pathology merge.")
}

# CPM/log2CPM rows in exactly the same order.
counts_matrix <- as.matrix(counts_all[, ..common_genes])
storage.mode(counts_matrix) <- "numeric"
libsize <- as.numeric(meta_all$total_umi)
cpm_matrix <- sweep(counts_matrix, 1, libsize / 1e6, "/")
log2cpm_matrix <- log2(cpm_matrix + 0.5)

# ------------------------------- FINAL TABLES --------------------------------

raw_all <- cbind(
  as.data.frame(meta_all),
  as.data.frame(counts_matrix, check.names = FALSE)
)
cpm_all <- cbind(
  as.data.frame(meta_all),
  as.data.frame(cpm_matrix, check.names = FALSE)
)
log2cpm_all <- cbind(
  as.data.frame(meta_all),
  as.data.frame(log2cpm_matrix, check.names = FALSE)
)

write_csv(raw_all, "04_PSEUDOBULK_RAW_COUNTS_ALL_DONORS.csv")
write_csv(cpm_all, "05_PSEUDOBULK_CPM_ALL_DONORS.csv")
write_csv(log2cpm_all, "06_PSEUDOBULK_LOG2CPM_ALL_DONORS.csv")
write_csv(as.data.frame(meta_all), "07_PSEUDOBULK_SAMPLE_METADATA_WITH_PATHOLOGY.csv")

paired20 <- meta_all[
  complete_four_region_donor == TRUE &
  complete_4region_min20 == TRUE &
  n_nuclei >= MIN_NUCLEI_PRIMARY
]
paired50 <- meta_all[
  complete_four_region_donor == TRUE &
  complete_4region_min50 == TRUE &
  n_nuclei >= MIN_NUCLEI_SENSITIVITY
]

subset_rows <- function(meta_subset, source_matrix, file_name) {
  if (!nrow(meta_subset)) {
    write_csv(data.frame(), file_name)
    return(invisible(NULL))
  }
  keys <- paste(meta_subset$region, meta_subset$group_id, sep = "::")
  ix <- match(keys, meta_all$row_key)
  if (anyNA(ix)) stop("Could not align paired subset to expression matrix.")
  out <- cbind(
    as.data.frame(meta_subset),
    as.data.frame(source_matrix[ix, , drop = FALSE], check.names = FALSE)
  )
  write_csv(out, file_name)
}
subset_rows(paired20, counts_matrix, "08_PSEUDOBULK_RAW_COUNTS_4REGION_COMPLETE_MIN20.csv")
subset_rows(paired20, log2cpm_matrix, "09_PSEUDOBULK_LOG2CPM_4REGION_COMPLETE_MIN20.csv")
subset_rows(paired50, counts_matrix, "10_PSEUDOBULK_RAW_COUNTS_4REGION_COMPLETE_MIN50.csv")
subset_rows(paired50, log2cpm_matrix, "11_PSEUDOBULK_LOG2CPM_4REGION_COMPLETE_MIN50.csv")

# Coverage summary by analysis cell type and brain region.
coverage_summary <- grid[, .(
  n_common_donors = data.table::uniqueN(donor_label),
  n_donors_ge20 = sum(n_nuclei >= MIN_NUCLEI_PRIMARY),
  n_donors_ge50 = sum(n_nuclei >= MIN_NUCLEI_SENSITIVITY),
  median_nuclei_per_donor = as.numeric(stats::median(as.numeric(n_nuclei))),
  total_nuclei = as.numeric(sum(n_nuclei))
), by = .(analysis_celltype, region)]
write_csv(coverage_summary, "12_CELLTYPE_DONOR_COVERAGE_FOR_PSEUDOBULK.csv")

paired_summary <- paired_flags[, .(
  n_common_donors = .N,
  n_complete_4region_min20 = sum(complete_4region_min20),
  n_complete_4region_min50 = sum(complete_4region_min50)
), by = .(analysis_celltype)]
write_csv(paired_summary, "13_PAIRED_DONOR_AVAILABILITY_BY_CELLTYPE.csv")

qc_df <- data.table::rbindlist(region_qc, fill = TRUE)
write_csv(qc_df, "14_CELL_METADATA_MAPPING_QC.csv")

# Gene mapping and module inventory for the common gene panel.
module_summary <- gene_panel[gene_symbol %in% common_genes,
  .(n_genes = .N),
  by = .(module)
]
write_csv(module_summary, "15_COMMON_GENE_COUNTS_BY_MODULE.csv")

# ------------------------------- FINAL REPORT --------------------------------

n_primary_complete <- paired_summary[
  analysis_celltype %in% PRIMARY_CELLTYPES,
  sum(n_complete_4region_min20)
]
report <- c(
  "RESULT 4 | STAGE 4.2.2 DONOR-LEVEL PSEUDOBULK NAD NETWORK EXTRACTION",
  paste0("Generated: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  "",
  paste0("Matrix path: ", MATRIX_PATH),
  paste0("Common pre-specified genes across four regions: ", length(common_genes), " / 64"),
  paste0("Four-region common donors: ", length(common_donors_actual)),
  paste0("Total pseudobulk donor-region-celltype groups: ", nrow(meta_all)),
  "",
  "The expression matrix was read as a sparse matrix in chunks.",
  "No dense full expression matrix was created.",
  "Raw count-like behavior was checked using sampled sparse data values.",
  "Full-transcriptome UMI totals were accumulated for each pseudobulk group",
  "and used as the CPM denominator; the denominator was not restricted to the",
  "NAD target gene panel.",
  "",
  "Primary cell types:",
  paste0(" - ", PRIMARY_CELLTYPES),
  "",
  "Exploratory cell types:",
  paste0(" - ", EXPLORATORY_CELLTYPES),
  "",
  "Immune subclass is described as Micro-PVM-containing taxonomy and is not",
  "renamed pure microglia.",
  "",
  "Pseudobulk unit = donor x brain region x analysis cell type.",
  "Multiple libraries from one donor-region-celltype were aggregated.",
  "Donor is the biological replicate; individual nuclei are not replicates.",
  "",
  "This stage performs expression extraction and CPM/log2CPM normalization.",
  "It does NOT fit differential-expression or AD-pathology association models.",
  "Do not interpret transcript abundance as NAD concentration or metabolic flux.",
  "",
  "Primary paired analysis threshold: >=20 nuclei per donor-celltype-region.",
  "Sensitivity threshold: >=50 nuclei per donor-celltype-region.",
  "",
  "Review 01_H5AD_SPARSE_MATRIX_PREFLIGHT.csv and",
  "02_NAD_GENE_PANEL_VAR_AXIS_MAPPING_BY_REGION.csv before downstream modeling.",
  "Then review 13_PAIRED_DONOR_AVAILABILITY_BY_CELLTYPE.csv to decide which",
  "cell types support four-region paired inference."
)
writeLines(report, file.path(OUT_DIR, "16_STAGE4_2_2_REPORT.txt"), useBytes = TRUE)
writeLines(LOG, file.path(OUT_DIR, "17_EXECUTION_LOG.txt"), useBytes = TRUE)
capture.output(sessionInfo(), file = file.path(OUT_DIR, "18_R_SESSION_INFO.txt"))

cat("\nSTAGE 4.2.2 COMPLETED.\n")
cat("Output directory: ", OUT_DIR, "\n")
cat("Common NAD panel genes: ", length(common_genes), "/64\n")
cat("No differential-expression model was fitted in this stage.\n")
###############################################################################
# END
###############################################################################
