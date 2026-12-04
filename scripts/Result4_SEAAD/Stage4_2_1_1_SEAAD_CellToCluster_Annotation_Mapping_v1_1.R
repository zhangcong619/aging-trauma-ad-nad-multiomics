###############################################################################
# RESULT 4 | STAGE 4.2.1.1 v1.1
# SEA-AD Multiregion H5AD cell-level taxonomy mapping (official data model)
#
# CORRECT JOIN CHAIN (per Allen ABC Atlas SEA-AD Multiregion tutorial):
#   H5AD obs cell_label + library_label
#       |
#       +-- cell_label --> cell_to_cluster_membership.csv --> cluster_alias
#       |                                      |
#       |                                      +--> cluster taxonomy:
#       |                                           Class / Subclass / Supertype
#       |
#       +-- library_label --> library.csv --> donor_label + region
#
# Important: cell_metadata.csv is a separate companion table and is NOT
# assumed to contain cluster_alias. The cell-to-cluster membership table
# carries that mapping.
#
# Reads H5AD .obs keys only. Never reads expression matrix /X.
# Biological replicate = donor, not nucleus or library.
###############################################################################

options(stringsAsFactors = FALSE, scipen = 999)

ABC_ROOT <- "@ABC_ATLAS_ROOT@"

H5AD_FILES <- c(
  HIP = file.path(ABC_ROOT, "HIP-10X-raw.h5ad"),
  ITG = file.path(ABC_ROOT, "ITG-10X-raw.h5ad"),
  LEC = file.path(ABC_ROOT, "LEC-10X-raw.h5ad"),
  MTG = file.path(ABC_ROOT, "MTG-10X-raw.h5ad")
)

# Set exact paths here only if automatic discovery is ambiguous.
CELL_TO_CLUSTER_OVERRIDE <- ""
LIBRARY_OVERRIDE <- ""
DONOR_OVERRIDE <- ""
DISEASE_OVERRIDE <- ""

PREVIOUS_STAGE_DIR <- file.path(
  "@AD8_ROOT@/Result4_CellType_BrainRegion_Contextualization",
  "Stage4_2_1_ABC_Atlas_Metadata_and_NAD_Gene_Axis_v1_0"
)

OUT_DIR <- file.path(
  "@AD8_ROOT@/Result4_CellType_BrainRegion_Contextualization",
  "Stage4_2_1_1_SEAAD_CellToCluster_Annotation_Mapping_v1_1"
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
stop_with_log <- function(msg) {
  log_msg("STOP: ", msg)
  writeLines(LOG, file.path(OUT_DIR, "99_EXECUTION_LOG_STOPPED.txt"),
             useBytes = TRUE)
  stop(msg, call. = FALSE)
}

# ------------------------------ PRECHECKS ------------------------------------

if (!requireNamespace("rhdf5", quietly = TRUE)) {
  stop("Package rhdf5 is required. Install with BiocManager::install('rhdf5').")
}
if (!requireNamespace("data.table", quietly = TRUE)) {
  stop("Package data.table is required.")
}
if (!dir.exists(ABC_ROOT)) stop("ABC_ROOT not found: ", ABC_ROOT)

missing_h5 <- H5AD_FILES[!file.exists(H5AD_FILES)]
if (length(missing_h5)) {
  stop("Missing H5AD files: ", paste(missing_h5, collapse = " ; "))
}

log_msg("ABC data root: ", ABC_ROOT)
log_msg("Output: ", OUT_DIR)
log_msg("H5AD expression matrix /X will NOT be read.")

# ---------------------- FIND OFFICIAL METADATA TABLES ------------------------

find_one_file <- function(override, pattern, required_cols, label,
                          preferred_regex = "SEA-AD-Multiregion") {
  if (nzchar(override)) {
    if (!file.exists(override)) stop(label, " override does not exist: ", override)
    candidates <- override
  } else {
    candidates <- list.files(
      ABC_ROOT, pattern = pattern, recursive = TRUE,
      full.names = TRUE, ignore.case = TRUE
    )
  }

  audit <- list()
  eligible <- character(0)
  for (f in candidates) {
    hdr <- tryCatch(
      names(data.table::fread(f, nrows = 0, showProgress = FALSE)),
      error = function(e) character(0)
    )
    ok <- all(required_cols %in% hdr)
    low <- tolower(gsub("\\\\", "/", f))
    score <- if (grepl(tolower(preferred_regex), low, fixed = TRUE)) 10L else 0L
    if (grepl("multiregion", low, fixed = TRUE)) score <- score + 5L
    if (grepl("20260711|20261031|20260630", low)) score <- score + 1L
    audit[[length(audit) + 1L]] <- data.frame(
      path = normalizePath(f, winslash = "/", mustWork = FALSE),
      eligible = ok, score = score,
      columns = paste(hdr, collapse = " | "),
      stringsAsFactors = FALSE
    )
    if (ok) eligible <- c(eligible, f)
  }
  audit_df <- if (length(audit)) do.call(rbind, audit) else
    data.frame(path=character(), eligible=logical(), score=integer(), columns=character())
  write_csv(audit_df, paste0("00_CANDIDATE_AUDIT_", gsub("[^A-Za-z0-9]+","_",label), ".csv"))

  if (!length(eligible)) {
    stop_with_log(
      paste0("Could not find ", label, " with columns ",
             paste(required_cols, collapse = ", "),
             ". See candidate audit CSV and check the SEA-AD Multiregion metadata download.")
    )
  }
  if (length(eligible) == 1L) {
    return(normalizePath(eligible[1], winslash = "/", mustWork = TRUE))
  }

  elig_paths <- normalizePath(eligible, winslash = "/", mustWork = TRUE)
  sub <- audit_df[match(elig_paths, audit_df$path), , drop = FALSE]
  best <- max(sub$score, na.rm = TRUE)
  best_paths <- sub$path[sub$score == best]
  if (length(best_paths) != 1L) {
    stop_with_log(
      paste0("Multiple ", label, " candidates are equally plausible. ",
             "Set the corresponding *_OVERRIDE variable. Candidates: ",
             paste(best_paths, collapse = " ; "))
    )
  }
  best_paths[1]
}

membership_file <- find_one_file(
  CELL_TO_CLUSTER_OVERRIDE,
  "^cell_to_cluster_membership\\.csv(\\.gz)?$",
  c("cell_label", "cluster_alias"),
  "cell_to_cluster_membership",
  "SEA-AD-Multiregion-taxonomy"
)

library_file <- find_one_file(
  LIBRARY_OVERRIDE,
  "^library\\.csv(\\.gz)?$",
  c("library_label", "donor_label", "region_of_interest_label"),
  "library",
  "SEA-AD-Multiregion-10X"
)

donor_file <- find_one_file(
  DONOR_OVERRIDE,
  "^donor\\.csv(\\.gz)?$",
  c("donor_label"),
  "donor",
  "SEA-AD-Multiregion-10X"
)

disease_candidates <- if (nzchar(DISEASE_OVERRIDE)) DISEASE_OVERRIDE else
  list.files(ABC_ROOT, pattern = "^disease\\.csv(\\.gz)?$",
             recursive = TRUE, full.names = TRUE, ignore.case = TRUE)
disease_file <- if (length(disease_candidates)) {
  if (nzchar(DISEASE_OVERRIDE)) {
    if (!file.exists(DISEASE_OVERRIDE)) stop("DISEASE_OVERRIDE not found.")
    DISEASE_OVERRIDE
  } else if (length(disease_candidates) == 1L) {
    disease_candidates[1]
  } else {
    sc <- grepl("SEA-AD-Multiregion-10X", disease_candidates, ignore.case = TRUE)
    if (sum(sc) == 1L) disease_candidates[sc][1] else NA_character_
  }
} else NA_character_

log_msg("cell_to_cluster_membership: ", membership_file)
log_msg("library metadata: ", library_file)
log_msg("donor metadata: ", donor_file)
log_msg("disease metadata: ", ifelse(is.na(disease_file), "NOT FOUND", disease_file))

# --------------------------- LOAD TAXONOMY -----------------------------------

ann_file <- file.path(PREVIOUS_STAGE_DIR, "00_CLUSTER_ANNOTATION_MAP.csv")
if (file.exists(ann_file)) {
  ann <- data.table::fread(ann_file, showProgress = FALSE)
} else {
  taxonomy_candidates <- list.files(
    ABC_ROOT, pattern = "^cluster_to_cluster_annotation_membership\\.csv(\\.gz)?$",
    recursive = TRUE, full.names = TRUE, ignore.case = TRUE
  )
  if (!length(taxonomy_candidates)) stop("No cluster taxonomy membership file found.")
  tx_path <- taxonomy_candidates[grepl("SEA-AD-Multiregion-taxonomy",
                                         taxonomy_candidates, ignore.case=TRUE)]
  if (length(tx_path) != 1L) {
    stop("Could not uniquely identify SEA-AD Multiregion cluster taxonomy file.")
  }
  tx <- data.table::fread(tx_path, showProgress = TRUE)
  req <- c("cluster_alias","cluster_annotation_term_set_name",
           "cluster_annotation_term_name")
  if (!all(req %in% names(tx))) stop("Taxonomy file missing required columns.")
  tx[, cluster_alias := norm_alias(cluster_alias)]
  ann <- data.table::dcast(
    tx,
    cluster_alias ~ cluster_annotation_term_set_name,
    value.var = "cluster_annotation_term_name",
    fun.aggregate = function(x) if (length(x)) x[1] else NA_character_
  )
}
ann <- data.table::as.data.table(ann)
if (!"cluster_alias" %in% names(ann)) stop("cluster_alias missing from taxonomy map.")
ann[, cluster_alias := norm_alias(cluster_alias)]
for (lv in c("Class","Subclass","Supertype")) {
  if (!lv %in% names(ann)) ann[, (lv) := NA_character_]
}
ann <- unique(ann[, .(cluster_alias, Class, Subclass, Supertype)])
if (anyDuplicated(ann$cluster_alias)) {
  stop("Taxonomy map has duplicate cluster_alias values.")
}
write_csv(ann, "01_TAXONOMY_MAP_USED.csv")

# -------------------------- LOAD MEMBERSHIP MAP -------------------------------

log_msg("Reading cell-to-cluster membership columns only.")
membership <- data.table::fread(
  membership_file,
  select = c("cell_label","cluster_alias"),
  showProgress = TRUE
)
membership[, cell_label := norm_chr(cell_label)]
membership[, cluster_alias := norm_alias(cluster_alias)]
membership <- membership[!is.na(cell_label)]
if (anyDuplicated(membership$cell_label)) {
  dup <- membership[duplicated(cell_label) |
                    duplicated(cell_label, fromLast = TRUE)]
  write_csv(dup[1:min(.N,10000L)], "02_DUPLICATE_CELL_LABEL_MEMBERSHIP_PREVIEW.csv")
  stop("cell_to_cluster_membership has duplicate cell_label values.")
}
data.table::setkey(membership, cell_label)
log_msg("Membership rows loaded: ", nrow(membership))

# -------------------------- LOAD LIBRARY / DONOR ------------------------------

lib <- data.table::fread(library_file, showProgress = FALSE)
lib <- unique(lib[, .(library_label, donor_label, region_of_interest_label)])
lib[, library_label := norm_chr(library_label)]
lib[, donor_label := norm_chr(donor_label)]
lib[, region_of_interest_label := norm_chr(region_of_interest_label)]
if (anyDuplicated(lib$library_label)) {
  dup <- lib[duplicated(library_label) |
             duplicated(library_label, fromLast = TRUE)]
  write_csv(dup, "03_DUPLICATE_LIBRARY_LABELS.csv")
  stop("Duplicate library_label in library.csv.")
}
data.table::setkey(lib, library_label)

donor <- data.table::fread(donor_file, showProgress = FALSE)
if (!"donor_label" %in% names(donor)) stop("donor.csv lacks donor_label.")
donor[, donor_label := norm_chr(donor_label)]
donor_keep <- intersect(c("donor_label","donor_sex","donor_age_value",
                          "PMI","Brain pH"), names(donor))
donor <- unique(donor[, ..donor_keep])
data.table::setkey(donor, donor_label)

disease <- NULL
if (!is.na(disease_file)) {
  disease <- data.table::fread(disease_file, showProgress = FALSE)
  if ("donor_label" %in% names(disease)) {
    disease[, donor_label := norm_chr(donor_label)]
    disease <- unique(disease)
    data.table::setkey(disease, donor_label)
  } else {
    disease <- NULL
  }
}

# ------------------------ READ H5AD OBS KEYS ONLY -----------------------------

read_h5ad_categorical <- function(file, field) {
  codes <- rhdf5::h5read(file, paste0("/obs/", field, "/codes"))
  cats <- rhdf5::h5read(file, paste0("/obs/", field, "/categories"))
  codes <- as.integer(unlist(codes, use.names = FALSE))
  cats <- norm_chr(unlist(cats, use.names = FALSE))
  out <- rep(NA_character_, length(codes))
  ok <- !is.na(codes) & codes >= 0L & codes < length(cats)
  out[ok] <- cats[codes[ok] + 1L]
  out
}

read_h5ad_obs_keys <- function(file) {
  cell_label <- rhdf5::h5read(file, "/obs/cell_label")
  cell_label <- norm_chr(unlist(cell_label, use.names = FALSE))
  library_label <- read_h5ad_categorical(file, "library_label")
  if (length(cell_label) != length(library_label)) {
    stop("cell_label and library_label lengths differ in ", basename(file))
  }
  if (anyNA(cell_label)) stop("Missing cell_label in ", basename(file))
  if (anyDuplicated(cell_label)) stop("Duplicate cell_label in ", basename(file))
  data.table::data.table(cell_label=cell_label, library_label=library_label)
}

# --------------------------- REGION MAPPING ----------------------------------

all_counts <- list()
all_match <- list()
donor_sets <- list()
donor_region_summary <- list()

for (region in names(H5AD_FILES)) {
  f <- H5AD_FILES[[region]]
  log_msg("Mapping region ", region, " | ", basename(f))
  obs <- read_h5ad_obs_keys(f)
  obs[, region_h5ad := region]

  # Exact cell_label -> cluster_alias mapping using official membership table.
  obs <- membership[obs, on = "cell_label"]

  obs[, cell_membership_match := !is.na(cluster_alias)]

  # library_label -> donor / region.
  obs <- lib[obs, on = "library_label"]
  obs[, library_match := !is.na(donor_label)]
  obs[, region_match := is.na(region_of_interest_label) |
        region_of_interest_label == region_h5ad]

  # cluster_alias -> Class / Subclass / Supertype.
  obs <- ann[obs, on = "cluster_alias"]
  obs[, taxonomy_match := !is.na(Supertype)]

  n <- nrow(obs)
  match_df <- data.frame(
    region=region,
    n_obs=n,
    n_membership_matched=sum(obs$cell_membership_match,na.rm=TRUE),
    membership_match_rate=mean(obs$cell_membership_match,na.rm=TRUE),
    n_library_matched=sum(obs$library_match,na.rm=TRUE),
    library_match_rate=mean(obs$library_match,na.rm=TRUE),
    n_taxonomy_matched=sum(obs$taxonomy_match,na.rm=TRUE),
    taxonomy_match_rate=mean(obs$taxonomy_match,na.rm=TRUE),
    n_donors_actual=data.table::uniqueN(obs$donor_label[!is.na(obs$donor_label)]),
    n_libraries_actual=data.table::uniqueN(obs$library_label[!is.na(obs$library_label)]),
    n_region_mismatch=sum(!obs$region_match,na.rm=TRUE),
    stringsAsFactors=FALSE
  )
  all_match[[length(all_match)+1L]] <- match_df

  if (any(!obs$cell_membership_match)) {
    write_csv(
      obs[!cell_membership_match, .(cell_label,library_label)][1:min(.N,10000L)],
      paste0("CHECKPOINT_",region,"_UNMATCHED_CELL_LABELS.csv")
    )
  }
  if (any(obs$cell_membership_match & !obs$taxonomy_match)) {
    write_csv(
      obs[cell_membership_match & !taxonomy_match,
          .(cluster_alias)][, .N, by=cluster_alias][order(-N)],
      paste0("CHECKPOINT_",region,"_UNMATCHED_CLUSTER_ALIASES.csv")
    )
  }

  cell_counts <- obs[!is.na(Supertype),
    .(n_nuclei=.N),
    by=.(library_label,donor_label,region_h5ad,Class,Subclass,Supertype)
  ]
  all_counts[[length(all_counts)+1L]] <- cell_counts
  write_csv(cell_counts,paste0("CHECKPOINT_",region,"_CELL_COUNTS.csv"))

  dset <- unique(obs$donor_label[!is.na(obs$donor_label)])
  donor_sets[[region]] <- dset
  donor_region_summary[[length(donor_region_summary)+1L]] <- data.frame(
    region=region,
    n_donors_actual_h5ad=length(dset),
    n_libraries_actual_h5ad=data.table::uniqueN(obs$library_label),
    stringsAsFactors=FALSE
  )

  log_msg(
    region," | observations=",n,
    " | membership_match=",sprintf("%.4f",match_df$membership_match_rate),
    " | taxonomy_match=",sprintf("%.4f",match_df$taxonomy_match_rate),
    " | actual donors=",match_df$n_donors_actual
  )
  rm(obs)
  gc(verbose=FALSE)
}

# ---------------------------- CONSOLIDATE ------------------------------------

match_all <- do.call(rbind,all_match)
counts_all <- data.table::rbindlist(all_counts,fill=TRUE)
donor_region_all <- do.call(rbind,donor_region_summary)

write_csv(match_all,"04_CELL_LABEL_MEMBERSHIP_TAXONOMY_MATCH_QC.csv")
write_csv(counts_all,"05_CELL_COUNTS_BY_LIBRARY_DONOR_REGION_CELLTYPE.csv")
write_csv(donor_region_all,"06_ACTUAL_H5AD_DONOR_LIBRARY_COUNTS_BY_REGION.csv")

# Aggregate libraries within each donor; donor is biological replicate.
donor_cell <- counts_all[, .(n_nuclei=sum(n_nuclei,na.rm=TRUE)),
  by=.(region_h5ad,donor_label,Class,Subclass,Supertype)]
write_csv(donor_cell,"07_DONOR_LEVEL_CELLTYPE_COUNTS.csv")

coverage <- donor_cell[, .(
  n_donors_any=data.table::uniqueN(donor_label[n_nuclei>0]),
  n_donors_ge20=data.table::uniqueN(donor_label[n_nuclei>=20]),
  n_donors_ge50=data.table::uniqueN(donor_label[n_nuclei>=50]),
  total_nuclei=sum(n_nuclei,na.rm=TRUE),
  median_nuclei_per_donor=median(n_nuclei,na.rm=TRUE)
),by=.(region_h5ad,Class,Subclass,Supertype)]
write_csv(coverage,"08_CELLTYPE_DONOR_COVERAGE_THRESHOLDS.csv")

# Four-region complete-case donors calculated from actual H5AD observations.
common_donors <- Reduce(intersect,donor_sets[names(H5AD_FILES)])
common_df <- data.table::data.table(
  donor_label=common_donors,
  complete_four_region_in_H5AD=TRUE
)
common_df <- merge(common_df,donor,by="donor_label",all.x=TRUE,sort=FALSE)
if (!is.null(disease)) {
  common_df <- merge(common_df,disease,by="donor_label",all.x=TRUE,sort=FALSE)
}
write_csv(common_df,"09_ACTUAL_FOUR_REGION_COMPLETE_CASE_DONORS.csv")

broad <- counts_all[, .(
  n_nuclei=sum(n_nuclei,na.rm=TRUE),
  n_libraries=data.table::uniqueN(library_label),
  n_donors=data.table::uniqueN(donor_label[!is.na(donor_label)])
),by=.(region_h5ad,Class,Subclass)]
write_csv(broad,"10_BROAD_CELLTYPE_COUNTS_BY_REGION.csv")

summary_df <- data.frame(
  metric=c("Total H5AD observations",
           "Cell-to-cluster membership rows loaded",
           "Taxonomy clusters",
           "Actual four-region complete-case donors",
           "Expression matrix X read",
           "Differential expression fitted"),
  value=c(sum(match_all$n_obs),nrow(membership),nrow(ann),
          length(common_donors),"NO","NO"),
  stringsAsFactors=FALSE
)
write_csv(summary_df,"11_STAGE4_2_1_1_SUMMARY.csv")

report <- c(
  "RESULT 4 | STAGE 4.2.1.1 v1.1 OFFICIAL SEA-AD CELL-TAXONOMY MAPPING",
  paste0("Generated: ",format(Sys.time(),"%Y-%m-%d %H:%M:%S")),
  paste0("cell_to_cluster_membership: ",membership_file),
  paste0("library: ",library_file),
  paste0("donor: ",donor_file),
  "",
  "The mapping follows the official SEA-AD Multiregion data model:",
  "H5AD cell_label -> cell_to_cluster_membership -> cluster_alias -> taxonomy;",
  "H5AD library_label -> library.csv -> donor_label and region.",
  "",
  paste0("Total H5AD observations: ",sum(match_all$n_obs)),
  paste0("Actual four-region complete-case donors: ",length(common_donors)),
  "",
  "H5AD expression matrix /X was not read.",
  "No differential-expression model was fitted.",
  "Donor is the biological replicate; nuclei/libraries are nested.",
  "Preserve Micro-PVM as the source annotation; do not relabel it pure microglia.",
  "Gene-axis presence does not establish expression, enzyme activity or NAD flux.",
  "",
  "Review 04_CELL_LABEL_MEMBERSHIP_TAXONOMY_MATCH_QC.csv first.",
  "Proceed to donor-level pseudobulk only if membership and taxonomy match rates",
  "are high and donor-level cell-type coverage supports the planned models."
)
writeLines(report,file.path(OUT_DIR,"12_STAGE4_2_1_1_REPORT.txt"),useBytes=TRUE)
writeLines(LOG,file.path(OUT_DIR,"13_EXECUTION_LOG.txt"),useBytes=TRUE)
capture.output(sessionInfo(),file=file.path(OUT_DIR,"14_R_SESSION_INFO.txt"))

cat("\nSTAGE 4.2.1.1 v1.1 COMPLETED.\n")
cat("Output: ",OUT_DIR,"\n")
cat("No H5AD expression matrix X loaded; no inferential analysis performed.\n")
###############################################################################
# END
###############################################################################
