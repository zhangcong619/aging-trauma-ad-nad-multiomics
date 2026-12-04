###############################################################################
# RESULT 4 | STAGE 4.2.1
# ABC Atlas: H5AD metadata, donor-region-cell-type coverage, and NAD gene-axis
# audit. This stage DOES NOT read the expression matrix X.
#
# Scientific design:
#   - Human ABC Atlas / SEA-AD reference, 4 locally available regions:
#       HIP, ITG, LEC, MTG
#   - Biological replicate = donor, not nucleus or library.
#   - Multiple libraries from the same donor-region are aggregated for
#     descriptive cell counts; they are not treated as independent donors.
#   - ABC Atlas "Micro-PVM" is retained as a combined annotation and is NOT
#     renamed pure microglia.
#   - This is a metadata/gene-axis readiness stage, not differential expression.
###############################################################################

options(stringsAsFactors = FALSE, scipen = 999)

# ----------------------------- CONFIGURATION --------------------------------

ABC_ROOT_CANDIDATES <- c(
  "@ABC_ATLAS_ROOT@",
  "@AD8_ROOT@/ABC Atlas",
  "@AD8_ROOT@/Data_Organized_By_Dataset_20261110_v2/ABC Atlas"
)

OUT_DIR <- "@AD8_ROOT@/Result4_CellType_BrainRegion_Contextualization/Stage4_2_1_ABC_Atlas_Metadata_and_NAD_Gene_Axis_v1_0"

REGION_FILES <- c(
  HIP = "HIP-10X-raw.h5ad",
  ITG = "ITG-10X-raw.h5ad",
  LEC = "LEC-10X-raw.h5ad",
  MTG = "MTG-10X-raw.h5ad"
)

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
clean_chr <- function(x) {
  # Convert HDF5/metadata values to character without constructing a NUL string.
  # Avoid a null-character escape that some R builds reject during parsing.
  x <- as.character(x)
  trimws(x)
}
first_existing <- function(x) {
  x <- x[file.exists(x)]
  if (!length(x)) return(NA_character_)
  x[1]
}

# ------------------------------ DEPENDENCIES --------------------------------

if (!requireNamespace("rhdf5", quietly = TRUE)) {
  stop("Package 'rhdf5' is required. Install it through BiocManager.")
}
if (!requireNamespace("data.table", quietly = TRUE)) {
  stop("Package 'data.table' is required for memory-efficient cell aggregation.")
}

ABC_ROOT <- first_existing(ABC_ROOT_CANDIDATES)
if (is.na(ABC_ROOT) || !dir.exists(ABC_ROOT)) {
  stop("ABC Atlas folder not found. Checked: ",
       paste(ABC_ROOT_CANDIDATES, collapse = " ; "))
}

required_files <- c(
  "donor.csv", "disease.csv", "library.csv", "gene.csv",
  "cluster.csv", "cluster_annotation_term.csv",
  "cluster_to_cluster_annotation_membership.csv"
)
missing_required <- required_files[!file.exists(file.path(ABC_ROOT, required_files))]
if (length(missing_required)) {
  stop("Missing required ABC metadata files: ",
       paste(missing_required, collapse = ", "))
}

log_msg("ABC Atlas root: ", ABC_ROOT)
log_msg("Output: ", OUT_DIR)
log_msg("Expression matrix X will NOT be read.")

# ------------------------------- LOAD SMALL TABLES --------------------------

read_csv_safe <- function(file) {
  utils::read.csv(file, check.names = FALSE, stringsAsFactors = FALSE,
                  fileEncoding = "UTF-8-BOM")
}
donor <- read_csv_safe(file.path(ABC_ROOT, "donor.csv"))
disease <- read_csv_safe(file.path(ABC_ROOT, "disease.csv"))
library <- read_csv_safe(file.path(ABC_ROOT, "library.csv"))
gene_registry <- read_csv_safe(file.path(ABC_ROOT, "gene.csv"))
cluster <- read_csv_safe(file.path(ABC_ROOT, "cluster.csv"))
ann_terms <- read_csv_safe(file.path(ABC_ROOT, "cluster_annotation_term.csv"))
ann_membership <- read_csv_safe(
  file.path(ABC_ROOT, "cluster_to_cluster_annotation_membership.csv")
)

# Normalized annotation map: one row per cluster_alias with Class/Subclass/Supertype.
ann_membership$cluster_alias <- as.character(ann_membership$cluster_alias)
make_level <- function(level_name) {
  z <- ann_membership[
    ann_membership$cluster_annotation_term_set_name == level_name,
    c("cluster_alias", "cluster_annotation_term_name"),
    drop = FALSE
  ]
  names(z)[2] <- level_name
  z <- z[!duplicated(z$cluster_alias), , drop = FALSE]
  z
}
ann_map <- Reduce(
  function(x, y) merge(x, y, by = "cluster_alias", all = TRUE),
  list(make_level("Class"), make_level("Subclass"), make_level("Supertype"))
)
write_csv(ann_map, "00_CLUSTER_ANNOTATION_MAP.csv")

# ---------------------------- NAD GENE PANEL --------------------------------

gene_panel <- data.frame(
  gene_symbol = c(
    # De novo tryptophan-kynurenine branch
    "IDO1","IDO2","TDO2","AFMID","KMO","KYNU","HAAO","QPRT","ACMSD","NADSYN1",
    # Preiss-Handler / salvage / NMN conversion
    "NAPRT","NAMPT","NMRK1","NMRK2","NMNAT1","NMNAT2","NMNAT3",
    # Mitochondrial NAD transport
    "SLC25A51","SLC25A52",
    # NADP synthesis
    "NADK","NADK2",
    # NAD-consuming enzymes
    "CD38","BST1","SIRT1","SIRT2","SIRT3","SIRT4","SIRT5","SIRT6","SIRT7",
    "PARP1","PARP2","PARP3","PARP4","PARP5A","PARP5B","PARP6","PARP7",
    "PARP8","PARP9","PARP10","PARP11","PARP12","PARP13","PARP14","PARP15","PARP16",
    "ENPP1","NT5E",
    # Redox context; not counted as NAD biosynthetic enzymes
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
gene_registry$gene_symbol_upper <- toupper(as.character(gene_registry$gene_symbol))
gene_panel <- merge(
  gene_panel,
  unique(gene_registry[, c("gene_symbol_upper","gene_identifier","feature_types","genome")]),
  by = "gene_symbol_upper", all.x = TRUE, sort = FALSE
)
gene_panel$in_ABC_gene_registry <- !is.na(gene_panel$gene_identifier)
write_csv(gene_panel, "01_PRE_SPECIFIED_NAD_GENE_PANEL_AND_REGISTRY_COVERAGE.csv")

# ---------------------------- H5AD UTILITIES --------------------------------

normalize_group <- function(x) {
  x <- gsub("^/+", "", x)
  x <- sub("/+$", "", x)
  x
}

read_h5ad_field <- function(file, h5tab, group_name, field_name) {
  group_norm <- normalize_group(h5tab$group)
  base <- normalize_group(group_name)
  path <- paste0(base, "/", field_name)

  direct <- which(group_norm == base & h5tab$name == field_name)
  if (length(direct)) {
    row <- h5tab[direct[1], , drop = FALSE]
    if (row$otype[1] == "H5I_DATASET") {
      x <- rhdf5::h5read(file, paste0("/", path))
      return(clean_chr(as.vector(x)))
    }
    if (row$otype[1] == "H5I_GROUP") {
      child_group <- group_norm == path
      child_names <- h5tab$name[child_group]
      if (all(c("codes","categories") %in% child_names)) {
        codes <- as.integer(rhdf5::h5read(file, paste0("/", path, "/codes")))
        cats <- clean_chr(rhdf5::h5read(file, paste0("/", path, "/categories")))
        out <- rep(NA_character_, length(codes))
        ok <- !is.na(codes) & codes >= 0L & codes < length(cats)
        out[ok] <- cats[codes[ok] + 1L]
        return(out)
      }
    }
  }
  NULL
}

list_group_fields <- function(h5tab, group_name) {
  group_norm <- normalize_group(h5tab$group)
  base <- normalize_group(group_name)
  z <- h5tab[group_norm == base, , drop = FALSE]
  unique(z$name)
}

get_obs_var_shape <- function(file, h5tab) {
  top <- h5tab[normalize_group(h5tab$group) == "" , , drop = FALSE]
  x_group <- h5tab[normalize_group(h5tab$group) == "X", , drop = FALSE]
  x_direct <- top[top$name == "X", , drop = FALSE]
  shape <- NA_character_
  matrix_type <- "UNKNOWN"

  if (nrow(x_group)) {
    if ("shape" %in% x_group$name) {
      sh <- tryCatch(rhdf5::h5read(file, "/X/shape"), error = function(e) NULL)
      if (!is.null(sh)) shape <- paste(as.integer(sh), collapse = " x ")
    }
    if (all(c("data","indices","indptr") %in% x_group$name)) {
      matrix_type <- "SPARSE_CSR_OR_CSC_GROUP"
    } else {
      matrix_type <- "HDF5_GROUP_OTHER"
    }
  } else if (nrow(x_direct)) {
    matrix_type <- "DENSE_DATASET"
    shape <- as.character(x_direct$dim[1])
  }
  data.frame(matrix_type = matrix_type, X_shape = shape,
             stringsAsFactors = FALSE)
}

# ------------------------- REGION FILE PROCESSING ----------------------------

all_schema <- list()
all_obs_schema <- list()
all_var_schema <- list()
all_obs_counts <- list()
all_gene_coverage <- list()
all_region_status <- list()

candidate_fields <- c(
  "library_label","barcoded_cell_sample_label","cluster_alias",
  "Class","Subclass","Supertype","donor_label","region_of_interest_label",
  "region_of_interest_name","sample_id","sample_name","ar_id",
  "Overall AD neuropathological Change","Thal","Braak","CERAD score",
  "Cognitive Status","APOE Genotype","Sex","donor_age_value","PMI","RIN",
  "Number of UMIs","Number of reads","doublet_score","gene_count"
)

for (region in names(REGION_FILES)) {
  fname <- REGION_FILES[[region]]
  fpath <- file.path(ABC_ROOT, fname)
  log_msg("Processing H5AD metadata only: ", fname)

  if (!file.exists(fpath)) {
    log_msg("WARNING missing H5AD: ", fpath)
    all_region_status[[length(all_region_status)+1L]] <- data.frame(
      region=region,file=fname,status="MISSING",n_obs=NA,n_var=NA,
      matrix_type=NA,X_shape=NA
    )
    next
  }

  h5tab <- tryCatch(rhdf5::h5ls(fpath, recursive = TRUE),
                    error = function(e) e)
  if (inherits(h5tab, "error")) {
    log_msg("H5LS ERROR: ", fname, " | ", conditionMessage(h5tab))
    all_region_status[[length(all_region_status)+1L]] <- data.frame(
      region=region,file=fname,status=paste("H5LS_ERROR:",conditionMessage(h5tab)),
      n_obs=NA,n_var=NA,matrix_type=NA,X_shape=NA
    )
    next
  }

  h5tab$group_norm <- normalize_group(h5tab$group)
  top_names <- unique(h5tab$name[h5tab$group_norm == ""])
  obs_fields <- list_group_fields(h5tab, "obs")
  var_fields <- list_group_fields(h5tab, "var")

  # Read only selected metadata fields, never /X.
  obs_keep <- intersect(candidate_fields, obs_fields)
  if (!length(obs_keep)) {
    obs_keep <- obs_fields[grepl(
      "library|sample|donor|region|cluster|supertype|subclass|patholog|APOE|cognitive|sex|age|PMI|RIN",
      obs_fields, ignore.case = TRUE
    )]
  }

  obs_values <- list()
  for (nm in obs_keep) {
    val <- tryCatch(read_h5ad_field(fpath, h5tab, "obs", nm),
                    error = function(e) {
                      log_msg("OBS FIELD ERROR ", fname, " / ", nm, " | ",
                              conditionMessage(e))
                      NULL
                    })
    if (!is.null(val)) obs_values[[nm]] <- val
  }

  n_obs <- if (length(obs_values)) length(obs_values[[1]]) else NA_integer_
  obs_len_check <- if (length(obs_values)) {
    lengths(obs_values)
  } else integer(0)
  if (length(obs_len_check) && length(unique(obs_len_check)) > 1L) {
    log_msg("WARNING inconsistent obs field lengths in ", fname)
  }

  # Read selected var fields only; still no expression matrix access.
  var_keep <- var_fields[grepl(
    "index|gene|feature|symbol|biotype|type|id",
    var_fields, ignore.case = TRUE
  )]
  var_values <- list()
  for (nm in var_keep) {
    val <- tryCatch(read_h5ad_field(fpath, h5tab, "var", nm),
                    error = function(e) NULL)
    if (!is.null(val)) var_values[[nm]] <- val
  }
  n_var <- if (length(var_values)) length(var_values[[1]]) else NA_integer_

  shape_info <- get_obs_var_shape(fpath, h5tab)

  all_schema[[length(all_schema)+1L]] <- data.frame(
    region=region,file=fname,file_size_GB=round(file.info(fpath)$size/1024^3,3),
    n_obs=n_obs,n_var=n_var,matrix_type=shape_info$matrix_type,
    X_shape=shape_info$X_shape,
    top_level_objects=paste(top_names,collapse=" | "),
    obs_fields=paste(obs_fields,collapse=" | "),
    var_fields=paste(var_fields,collapse=" | "),
    stringsAsFactors=FALSE
  )

  if (length(obs_fields)) {
    all_obs_schema[[length(all_obs_schema)+1L]] <- data.frame(
      region=region,file=fname,field=obs_fields,
      field_type=vapply(obs_fields,function(nm) {
        ix <- which(h5tab$group_norm=="obs" & h5tab$name==nm)
        if (length(ix)) h5tab$otype[ix[1]] else NA_character_
      },character(1)),
      stringsAsFactors=FALSE
    )
  }
  if (length(var_fields)) {
    all_var_schema[[length(all_var_schema)+1L]] <- data.frame(
      region=region,file=fname,field=var_fields,
      field_type=vapply(var_fields,function(nm) {
        ix <- which(h5tab$group_norm=="var" & h5tab$name==nm)
        if (length(ix)) h5tab$otype[ix[1]] else NA_character_
      },character(1)),
      stringsAsFactors=FALSE
    )
  }

  # Gene-axis presence: use var index/symbol fields and the ABC gene registry.
  var_index_candidates <- intersect(c("_index","gene_identifier","gene_id","gene_ids","feature_id"), names(var_values))
  var_symbol_candidates <- intersect(c("gene_symbol","gene_symbols","feature_name","symbol","gene_name","gene_names"), names(var_values))
  var_ids <- if (length(var_index_candidates)) clean_chr(var_values[[var_index_candidates[1]]]) else character(0)
  var_symbols <- if (length(var_symbol_candidates)) toupper(clean_chr(var_values[[var_symbol_candidates[1]]])) else character(0)

  for (g in seq_len(nrow(gene_panel))) {
    sym <- gene_panel$gene_symbol[g]
    reg_id <- gene_panel$gene_identifier[g]
    in_id <- !is.na(reg_id) && length(var_ids) && reg_id %in% var_ids
    in_sym <- (length(var_symbols) && gene_panel$gene_symbol_upper[g] %in% var_symbols) ||
              (length(var_ids) && gene_panel$gene_symbol_upper[g] %in% toupper(var_ids))
    all_gene_coverage[[length(all_gene_coverage)+1L]] <- data.frame(
      region=region,gene_symbol=sym,module=gene_panel$module[g],
      in_ABC_gene_registry=gene_panel$in_ABC_gene_registry[g],
      in_H5AD_var_by_gene_identifier=in_id,
      in_H5AD_var_by_symbol=in_sym,
      stringsAsFactors=FALSE
    )
  }

  # Build compact cell-level metadata frame for aggregation.
  if (length(obs_values) && n_obs > 0) {
    obs_dt <- data.table::as.data.table(obs_values)
    obs_dt[, source_region := region]

    # Best match to library.csv using exact matching rate.
    key_candidates <- intersect(
      c("library_label","barcoded_cell_sample_label"),
      names(obs_dt)
    )
    chosen_key <- NA_character_
    best_match <- -1
    for (k in key_candidates) {
      if (k %in% names(library)) {
        m <- match(clean_chr(obs_dt[[k]]), clean_chr(library[[k]]))
        rate <- mean(!is.na(m))
        if (rate > best_match) {
          best_match <- rate
          chosen_key <- k
        }
      }
    }

    if (!is.na(chosen_key) && best_match > 0) {
      lib_idx <- match(clean_chr(obs_dt[[chosen_key]]),
                       clean_chr(library[[chosen_key]]))
      obs_dt[, library_key_used := chosen_key]
      obs_dt[, library_match_rate := best_match]
      obs_dt[, donor_label_from_library := library$donor_label[lib_idx]]
      obs_dt[, region_from_library := library$region_of_interest_label[lib_idx]]
      obs_dt[, library_label_from_library := library$library_label[lib_idx]]
    } else {
      obs_dt[, library_key_used := NA_character_]
      obs_dt[, library_match_rate := 0]
      obs_dt[, donor_label_from_library := NA_character_]
      obs_dt[, region_from_library := NA_character_]
      obs_dt[, library_label_from_library := NA_character_]
    }

    # Prefer direct donor/region labels if present, while retaining the
    # library-derived values for audit.
    donor_col <- intersect(c("donor_label","Donor","donor"), names(obs_dt))
    if (length(donor_col)) {
      obs_dt[, donor_final := clean_chr(get(donor_col[1]))]
      obs_dt[is.na(donor_final) | donor_final=="", donor_final := donor_label_from_library]
    } else {
      obs_dt[, donor_final := donor_label_from_library]
    }

    region_col <- intersect(c("region_of_interest_label","Region","region"), names(obs_dt))
    if (length(region_col)) {
      obs_dt[, region_final := clean_chr(get(region_col[1]))]
      obs_dt[is.na(region_final) | region_final=="", region_final := region_from_library]
    } else {
      obs_dt[, region_final := region_from_library]
    }

    # Cell annotation: direct labels take precedence; otherwise map cluster_alias.
    if ("cluster_alias" %in% names(obs_dt)) {
      obs_dt[, cluster_alias_key := clean_chr(cluster_alias)]
      obs_dt[, cluster_alias_key := sub("\\.0$","",cluster_alias_key)]
      ann_idx <- match(obs_dt$cluster_alias_key, ann_map$cluster_alias)
      for (lv in c("Class","Subclass","Supertype")) {
        if (!lv %in% names(obs_dt)) {
          obs_dt[[lv]] <- ann_map[[lv]][ann_idx]
        } else {
          miss <- is.na(obs_dt[[lv]]) | obs_dt[[lv]]==""
          obs_dt[[lv]][miss] <- ann_map[[lv]][ann_idx[miss]]
        }
      }
    }

    # Normalize direct annotation column names.
    for (lv in c("Class","Subclass","Supertype")) {
      alt <- tolower(lv)
      if (!lv %in% names(obs_dt) && alt %in% names(obs_dt)) {
        data.table::setnames(obs_dt, alt, lv)
      }
    }

    # Keep only the compact fields required for coverage summaries.
    keep_cols <- intersect(
      c("library_label_from_library","donor_final","region_final",
        "Class","Subclass","Supertype","cluster_alias_key",
        "library_match_rate","source_region"),
      names(obs_dt)
    )
    compact <- unique(obs_dt[, ..keep_cols])

    # One row per library x cluster annotation; count cells without treating
    # nuclei as independent biological replicates.
    if (all(c("library_label_from_library","donor_final","region_final") %in% names(obs_dt)) &&
        any(c("Supertype","Subclass","Class") %in% names(obs_dt))) {
      count_keys <- intersect(
        c("library_label_from_library","donor_final","region_final",
          "Class","Subclass","Supertype","cluster_alias_key"),
        names(obs_dt)
      )
      cell_counts <- obs_dt[, .(n_nuclei=.N), by=count_keys]
      cell_counts[, h5ad_region := region]
      all_obs_counts[[length(all_obs_counts)+1L]] <- cell_counts
      # Region-level checkpoint protects completed work if a later H5AD fails.
      write_csv(cell_counts, paste0("CHECKPOINT_",region,"_CELL_COUNTS.csv"))
    } else {
      log_msg("WARNING: could not derive donor-region-celltype counts for ", fname,
              "; inspect obs field schema.")
    }

    # Audit donor/region disagreement and library match rate.
    all_region_status[[length(all_region_status)+1L]] <- data.frame(
      region=region,file=fname,status="METADATA_READ",
      n_obs=n_obs,n_var=n_var,matrix_type=shape_info$matrix_type,
      X_shape=shape_info$X_shape,
      library_key_used=ifelse(is.na(chosen_key),"NONE",chosen_key),
      library_match_rate=ifelse(best_match < 0,NA,best_match),
      n_donors=if ("donor_final" %in% names(obs_dt)) data.table::uniqueN(obs_dt$donor_final) else NA,
      n_libraries=if ("library_label_from_library" %in% names(obs_dt)) data.table::uniqueN(obs_dt$library_label_from_library) else NA,
      n_regions=if ("region_final" %in% names(obs_dt)) data.table::uniqueN(obs_dt$region_final) else NA,
      stringsAsFactors=FALSE
    )
    rm(obs_dt, compact)
    gc(verbose=FALSE)
  } else {
    all_region_status[[length(all_region_status)+1L]] <- data.frame(
      region=region,file=fname,status="OBS_NOT_READ",
      n_obs=n_obs,n_var=n_var,matrix_type=shape_info$matrix_type,
      X_shape=shape_info$X_shape,library_key_used=NA,
      library_match_rate=NA,n_donors=NA,n_libraries=NA,n_regions=NA,
      stringsAsFactors=FALSE
    )
  }

  rm(h5tab, obs_values, var_values)
  gc(verbose=FALSE)
  log_msg("Completed metadata audit: ", fname)
}

# ------------------------------- WRITE OUTPUTS -------------------------------

bind_list <- function(x, empty) if (length(x)) data.table::rbindlist(x, fill=TRUE) else empty

schema_df <- bind_list(all_schema, data.frame())
obs_schema_df <- bind_list(all_obs_schema, data.frame())
var_schema_df <- bind_list(all_var_schema, data.frame())
status_df <- bind_list(all_region_status, data.frame())
gene_cov_df <- bind_list(all_gene_coverage, data.frame())
cell_counts_df <- bind_list(all_obs_counts, data.frame())

write_csv(schema_df, "02_H5AD_REGION_SCHEMA_AND_MATRIX_SHAPE.csv")
write_csv(obs_schema_df, "03_H5AD_OBS_FIELD_SCHEMA.csv")
write_csv(var_schema_df, "04_H5AD_VAR_FIELD_SCHEMA.csv")
write_csv(status_df, "05_H5AD_REGION_READINESS_AND_LIBRARY_MATCH.csv")
write_csv(gene_cov_df, "06_NAD_GENE_COVERAGE_BY_REGION.csv")
write_csv(cell_counts_df, "07_CELL_COUNTS_BY_LIBRARY_DONOR_REGION_CELLTYPE.csv")

# Donor-region and pathology coverage from official metadata.
library$donor_label <- as.character(library$donor_label)
library$region_of_interest_label <- as.character(library$region_of_interest_label)
target_regions <- names(REGION_FILES)
lib_target <- library[library$region_of_interest_label %in% target_regions, , drop=FALSE]

donor_region <- unique(lib_target[, c("donor_label","region_of_interest_label")])
donor_region <- merge(donor_region, disease, by="donor_label", all.x=TRUE)
donor_region <- merge(
  donor_region,
  donor[, intersect(c("donor_label","donor_sex","donor_age_value","PMI","Brain pH"),names(donor)),
         drop=FALSE],
  by="donor_label", all.x=TRUE
)
write_csv(donor_region, "08_DONOR_REGION_PATHOLOGY_COVERAGE.csv")

region_summary <- data.table::as.data.table(lib_target)[,
  .(n_libraries=.N,n_donors=data.table::uniqueN(donor_label),
    n_barcoded_samples=data.table::uniqueN(barcoded_cell_sample_label)),
  by=.(region_of_interest_label)
]
write_csv(region_summary, "09_REGION_DONOR_LIBRARY_SUMMARY.csv")

region_sets <- lapply(target_regions, function(r) {
  unique(lib_target$donor_label[lib_target$region_of_interest_label==r])
})
names(region_sets) <- target_regions
common_donors <- if (length(region_sets)) Reduce(intersect, region_sets) else character(0)
common_df <- data.frame(
  donor_label=common_donors,
  complete_four_region=TRUE,
  stringsAsFactors=FALSE
)
common_df <- merge(common_df,disease,by="donor_label",all.x=TRUE)
common_df <- merge(common_df,
  donor[,intersect(c("donor_label","donor_sex","donor_age_value","PMI","Brain pH"),names(donor)),
        drop=FALSE],by="donor_label",all.x=TRUE)
write_csv(common_df,"10_FOUR_REGION_COMPLETE_CASE_DONORS.csv")

# Cell-type donor coverage: count donors with >=1 library and >=20 nuclei.
if (nrow(cell_counts_df)) {
  cdt <- data.table::as.data.table(cell_counts_df)
  if ("n_nuclei" %in% names(cdt) && "donor_final" %in% names(cdt)) {
    cov_keys <- intersect(c("h5ad_region","region_final","Class","Subclass","Supertype"),
                          names(cdt))
    # First aggregate across multiple libraries from the same donor-region-celltype.
    donor_cell_keys <- intersect(
      c("donor_final","region_final","Class","Subclass","Supertype"),
      names(cdt)
    )
    donor_cell <- cdt[, .(n_nuclei=sum(n_nuclei,na.rm=TRUE)),
                      by=donor_cell_keys]
    coverage_keys <- intersect(
      c("region_final","Class","Subclass","Supertype"),
      names(donor_cell)
    )
    donor_cov <- donor_cell[, .(
      n_donors_any=data.table::uniqueN(donor_final[!is.na(donor_final) & n_nuclei>0]),
      n_donors_ge20=data.table::uniqueN(donor_final[!is.na(donor_final) & n_nuclei>=20]),
      n_donors_ge50=data.table::uniqueN(donor_final[!is.na(donor_final) & n_nuclei>=50]),
      total_nuclei=sum(n_nuclei,na.rm=TRUE)
    ), by=coverage_keys]
    write_csv(donor_cov,"11_CELLTYPE_DONOR_COVERAGE_THRESHOLDS.csv")
  }
}

# Scientific guardrails and report.
report <- c(
  "RESULT 4 | STAGE 4.2.1 ABC ATLAS METADATA / GENE-AXIS AUDIT",
  paste0("Generated: ",format(Sys.time(),"%Y-%m-%d %H:%M:%S")),
  paste0("ABC root: ",ABC_ROOT),
  "",
  "This stage reads only H5AD metadata (.obs/.var) and gene-axis information.",
  "The expression matrix /X was not loaded or analyzed.",
  "No differential-expression model was fitted.",
  "",
  "Biological replicate is donor. Multiple libraries and nuclei are nested",
  "within donor-region-celltype and must not be treated as independent samples.",
  "",
  "ABC Atlas immune subclass includes Micro-PVM supertype labels. These are",
  "not to be relabeled as pure microglia. Preserve the exact annotation.",
  "",
  "The four-region paired cohort must be defined by the intersection of donors",
  "present in HIP, ITG, LEC and MTG, not by the total number of libraries.",
  "",
  "Gene coverage is not gene expression. Presence of a gene in the var axis",
  "does not establish expression, enzyme activity, NAD concentration or flux.",
  "",
  "Next stage after reviewing this audit:",
  "1. Confirm H5AD obs field mapping and library match rates.",
  "2. Confirm cell-type coverage by donor and region.",
  "3. Confirm NAD gene identifiers and var-axis matching.",
  "4. Only then design donor-level pseudobulk extraction and statistical models."
)
writeLines(report,file.path(OUT_DIR,"12_STAGE4_2_1_AUDIT_REPORT.txt"),useBytes=TRUE)
writeLines(LOG,file.path(OUT_DIR,"13_EXECUTION_LOG.txt"),useBytes=TRUE)
capture.output(sessionInfo(),file=file.path(OUT_DIR,"14_R_SESSION_INFO.txt"))

cat("\nSTAGE 4.2.1 COMPLETED.\n")
cat("Output: ",OUT_DIR,"\n")
cat("No expression matrix X loaded. No inferential analysis performed.\n")
###############################################################################
# END
###############################################################################
