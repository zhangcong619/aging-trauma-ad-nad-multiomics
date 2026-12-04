###############################################################################
# Stage 5.4.2 v1.0.5 | Independent AD cell-type validation | GSE125050
# FIX: explicitly parse and cache all 113 GSM files before constructing the full raw-count matrix
# Windows root: @AD8_ROOT@
# Usage: source("@AD8_ROOT@/Stage5_4_2_Independent_AD_Celltype_Validation_v1_0_5.R", encoding="UTF-8")
# NO SEA-AD H5AD reading, pseudobulk extraction or frozen Result4 refitting.
###############################################################################

options(stringsAsFactors = FALSE, timeout = max(600, getOption("timeout")))
ROOT <- "@AD8_ROOT@"
OLD <- file.path(ROOT, "Stage5_4_2_Independent_AD_Celltype_Validation_v1_0")
PREV <- file.path(ROOT, "Stage5_4_2_Independent_AD_Celltype_Validation_v1_0_1")
OUT <- file.path(ROOT, "Stage5_4_2_Independent_AD_Celltype_Validation_v1_0_5")
D <- file.path(OUT, c("00_QC", "01_processed", "02_differential", "03_validation", "04_figures", "05_logs", "06_metadata"))
names(D) <- c("qc", "processed", "de", "validation", "fig", "logs", "metadata")
for (dd in c(OUT, D, file.path(D["processed"], "per_GSM_cache")))
  dir.create(dd, recursive = TRUE, showWarnings = FALSE)
LOG <- file.path(D["logs"], "STAGE5_4_2_v1_0_5_EXECUTION_LOG.txt")
logg <- function(...) {
  ss <- paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " | ", paste0(..., collapse = ""))
  cat(ss, "\n"); cat(ss, "\n", file = LOG, append = TRUE)
}
write_csv <- function(x, f) utils::write.csv(x, file = f, row.names = FALSE, na = "")
fail <- function(...) { logg("ERROR: ", ...); stop(paste0(..., collapse = ""), call. = FALSE) }
logg("Stage 5.4.2 v1.0.5 started. ROOT=", ROOT)
logg("Existing v1.0 downloads are preserved. No Result4/SEA-AD refitting.")
logg("R: ", R.version.string)

# (1) Frozen gene set, not refitted
MAP_FILE <- file.path(ROOT, "Stage5_4_CellType_CrossDisease_Convergence_v1_0",
                      "00_frozen_inputs", "Result4_59Gene_Module_Map.csv")
if (!file.exists(MAP_FILE)) fail("Missing frozen Result4 map: ", MAP_FILE)
map <- utils::read.csv(MAP_FILE, check.names = FALSE, stringsAsFactors = FALSE)
if (!"gene_symbol" %in% names(map)) fail("Frozen map lacks gene_symbol.")
map$gene_symbol <- trimws(as.character(map$gene_symbol))
map <- map[!is.na(map$gene_symbol) & nzchar(map$gene_symbol), , drop = FALSE]
if (length(unique(map$gene_symbol)) != 59L) fail("Expected 59 unique frozen genes, found ", length(unique(map$gene_symbol)))
logg("Loaded frozen 59 genes from: ", MAP_FILE)

# (2) Look only in likely Stage 5.4.2 working directories. Do not scan huge @AD8_ROOT@ datasets.
children <- list.dirs(ROOT, recursive = FALSE, full.names = TRUE)
search_dirs <- unique(c(OLD, PREV, OUT, ROOT,
    children[grepl("Stage5_4_2|GSE125050|Result5", basename(children), ignore.case = TRUE)]))
search_dirs <- search_dirs[dir.exists(search_dirs)]
get_files <- function(ds, pattern) unique(unlist(lapply(ds, function(d) {
  tryCatch(list.files(d, pattern = pattern, recursive = d != ROOT,
                      full.names = TRUE, ignore.case = TRUE), error = function(e) character())
}), use.names = FALSE))
files <- get_files(search_dirs, "^GSM[0-9]+.*\\.tsv(\\.gz)?$")
files <- files[grepl("GSM356(18|19)[0-9]{2}", basename(files))]
if (length(files) < 113L) {
  archives <- get_files(search_dirs, "^GSE125050_RAW\\.tar$")
  if (length(archives)) {
    extract_dir <- file.path(OUT, "00_reused_GSE125050_extraction")
    dir.create(extract_dir, showWarnings = FALSE, recursive = TRUE)
    logg("Existing archive found (NO DOWNLOAD): ", archives[1])
    utils::untar(archives[1], exdir = extract_dir)
    files <- unique(c(files, list.files(extract_dir, pattern = "^GSM.*\\.tsv(\\.gz)?$",
                                    recursive = TRUE, full.names = TRUE)))
  }
}
if (!length(files)) fail("No extracted GSM*.tsv.gz found under Stage 5.4.2 folders. ",
                        "Please retain the v1.0 download/extraction folder under @AD8_ROOT@.")
files <- files[!duplicated(sub("^(GSM[0-9]+).*", "\\1", basename(files)))]
files <- files[grepl("^GSM[0-9]+", basename(files))]
file_gsm <- sub("^(GSM[0-9]+).*", "\\1", basename(files))
if (length(unique(file_gsm)) != 113L) fail("Expected 113 unique GSM expression files; found ",
                                          length(unique(file_gsm)), ". Check old extraction location.")
files <- files[order(file_gsm)]
file_gsm <- file_gsm[order(file_gsm)]
logg("Reusing ", length(files), " unique GSE125050 expression files; no raw tar download.")

# (3) Retrieve/reuse GEO SOFT metadata, donor information kept separate from GSM IDs.
if (!requireNamespace("GEOquery", quietly = TRUE)) fail("Install GEOquery: BiocManager::install('GEOquery')")
meta_file <- file.path(D["metadata"], "GSE125050_sample_metadata.csv")
meta_candidates <- c(
  meta_file,
  file.path(PREV, "06_metadata", "GSE125050_sample_metadata.csv"),
  file.path(OLD, "06_metadata", "GSE125050_sample_metadata.csv")
)
meta_candidates <- meta_candidates[file.exists(meta_candidates)]
if (length(meta_candidates)) {
  meta_source <- meta_candidates[1]
  meta <- utils::read.csv(meta_source, check.names = FALSE, stringsAsFactors = FALSE)
  if (!identical(normalizePath(meta_source, winslash = "/", mustWork = TRUE),
                 normalizePath(meta_file, winslash = "/", mustWork = FALSE))) {
    file.copy(meta_source, meta_file, overwrite = TRUE)
  }
  logg("Reusing cached GEO metadata: ", meta_source)
} else {
  getGSE <- tryCatch(GEOquery::getGEO("GSE125050", GSEMatrix = FALSE, getGPL = FALSE,
                                      destdir = D["metadata"]),
                     error = function(e) fail("Unable to load GEO metadata: ", conditionMessage(e)))
  gsml <- GEOquery::GSMList(getGSE)
  get_characteristic <- function(m, key) {
    ch <- unlist(m[grepl("^characteristics_ch1", names(m), ignore.case = TRUE)],
                 use.names = FALSE)
    ch <- trimws(as.character(ch))
    hit <- grep(paste0("^", key, "\\s*:"), ch, ignore.case = TRUE)
    if (!length(hit)) return(NA_character_)
    trimws(sub("^[^:]+:", "", ch[hit[1]]))
  }
  rows <- lapply(names(gsml), function(g) {
    m <- GEOquery::Meta(gsml[[g]])
    title <- as.character(m$title[1])
    donor <- get_characteristic(m, "inventory_patient_id")
    diagnosis <- get_characteristic(m, "diagnosis")
    ctype <- get_characteristic(m, "cell type")
    if (is.na(donor)) donor <- sub("^([^ ]+).*", "\\1", title)
    if (is.na(diagnosis)) diagnosis <- if (grepl("\\bControl\\b", title, ignore.case = TRUE)) "Control" else if (grepl("\\bAD\\b", title)) "AD" else NA_character_
    if (is.na(ctype)) ctype <- tail(strsplit(title, " +")[[1]], 1)
    data.frame(GSM = g, title = title, donor_id = donor,
               diagnosis = diagnosis, cell_type = tolower(ctype),
               sex = get_characteristic(m, "sex"),
               age_raw = get_characteristic(m, "expired_age"),
               pmi_raw = get_characteristic(m, "pmi"),
               apoe = get_characteristic(m, "apoe"),
               stringsAsFactors = FALSE)
  })
  meta <- do.call(rbind, rows)
  write_csv(meta, meta_file)
}
meta$GSM <- as.character(meta$GSM)
meta$diagnosis <- ifelse(tolower(trimws(meta$diagnosis)) %in% c("ad", "alzheimer", "alzheimers"), "AD",
                         ifelse(tolower(trimws(meta$diagnosis)) %in% c("control", "ctrl", "hc"), "Control", NA_character_))
meta$cell_type <- tolower(trimws(meta$cell_type))
meta$cell_type <- ifelse(grepl("myeloid|microgl", meta$cell_type), "myeloid", meta$cell_type)
meta$cell_type <- ifelse(grepl("astro", meta$cell_type), "astrocyte", meta$cell_type)
meta$cell_type <- ifelse(grepl("endo", meta$cell_type), "endothelial", meta$cell_type)
meta$cell_type <- ifelse(grepl("neuron", meta$cell_type), "neuron", meta$cell_type)
meta$sex <- ifelse(grepl("^f", meta$sex, ignore.case = TRUE), "Female",
                   ifelse(grepl("^m", meta$sex, ignore.case = TRUE), "Male", NA_character_))
meta$pmi <- suppressWarnings(as.numeric(meta$pmi_raw))
# Strictly do not transform >90 into a falsely precise age.
meta$age <- suppressWarnings(as.numeric(meta$age_raw))
meta$file <- files[match(meta$GSM, file_gsm)]
write_csv(meta, file.path(D["qc"], "01_GEO_METADATA_WITH_LOCAL_FILES.csv"))
if (nrow(meta) != 113L || anyNA(meta$file)) fail("GEO sample metadata/file mismatch: n=", nrow(meta),
                                                 "; missing files=", sum(is.na(meta$file)))
if (anyNA(meta$diagnosis) || any(!meta$cell_type %in% c("myeloid", "endothelial", "astrocyte", "neuron")))
  fail("Unmapped GEO diagnosis/cell type. See 00_QC/01_GEO_METADATA_WITH_LOCAL_FILES.csv")
if (anyNA(meta$donor_id) || any(!nzchar(meta$donor_id))) fail("Missing donor ID; cannot run donor-level validation")
dups <- duplicated(paste(meta$donor_id, meta$cell_type))
if (any(dups)) {
  write_csv(meta[duplicated(paste(meta$donor_id, meta$cell_type)) |
                   duplicated(paste(meta$donor_id, meta$cell_type), fromLast = TRUE), , drop = FALSE],
            file.path(D["qc"], "01b_REPLICATE_LIBRARIES_SAME_DONOR_CELLTYPE.csv"))
  logg("Detected ", sum(dups), " repeated donor x cell-type libraries; raw counts will be SUMMED ",
       "within donor x cell type before model fitting, not treated as independent donors.")
}
logg("GEO metadata validated: 113 samples; donors=", length(unique(meta$donor_id)),
     "; 4 sorted cell classes. Donor and GSM are distinct IDs.")

# (4) GSE125050-specific GEO supplementary-file parser.
# Actual files begin with annotation lines and then the three-column header:
#   #ID_REF=ID in platform
#   #VALUE=Size-factor-adjusted RPKM (nRPKM)
#   #count=Number of reads uniquely aligning to gene model
#   ID_REF<TAB>VALUE<TAB>count
# GEO confirms that ID_REF contains Entrez Gene IDs. VALUE is nRPKM;
# v1.0.5 explicitly calls this parser for every GSM and stores validated RDS caches.
# count is the integer raw-read count and is the only input to edgeR.
raw_preview_path <- file.path(D["qc"], "02_FIRST_GSM_RAW_PREVIEW.txt")
parse_gsm <- function(fp, gsm) {
  open_con <- function() {
    if (grepl("\\.gz$", fp, ignore.case = TRUE)) gzfile(fp, "rt") else file(fp, "rt")
  }

  # Read original text lines first. Do NOT pass annotation lines through read.table()
  # before identifying the real tab-delimited header.
  con <- open_con()
  lines <- tryCatch(readLines(con, warn = FALSE), finally = close(con))
  if (!length(lines)) fail("Empty expression file: ", gsm, " | ", fp)
  lines <- sub("\r$", "", lines)
  lines[1L] <- sub("^\ufeff", "", lines[1L])

  preview <- utils::head(lines, 30L)
  if (identical(gsm, "GSM3561843")) {
    writeLines(preview, raw_preview_path, useBytes = TRUE)
  }

  # Lowercase BEFORE removing punctuation; otherwise uppercase ID_REF and VALUE are erased.
  normalize_fields <- function(z) {
    gsub("[^a-z0-9]", "", tolower(trimws(sub("^\ufeff", "", as.character(z)))))
  }

  # Detect the header by splitting the ORIGINAL line on literal tabs.
  # Expected GEO header for this series: ID_REF<TAB>VALUE<TAB>count.
  n_scan <- min(100L, length(lines))
  header_candidates <- integer(0)
  header_fields_list <- vector("list", n_scan)
  header_norm_list <- vector("list", n_scan)

  for (i in seq_len(n_scan)) {
    fields_i <- strsplit(lines[i], "\t", fixed = TRUE)[[1]]
    norm_i <- normalize_fields(fields_i)
    header_fields_list[[i]] <- fields_i
    header_norm_list[[i]] <- norm_i

    has_id <- any(norm_i %in% c("idref", "entrez", "entrezid",
                                "entrezgeneid", "gene", "geneid",
                                "geneidentifier", "id"))
    has_count <- any(norm_i %in% c("count", "counts", "rawcount",
                                   "rawcounts", "rawreads", "readcount",
                                   "readcounts", "readscounts", "numreads",
                                   "uniquegenecount", "uniquegenecounts"))
    has_value <- any(norm_i %in% c("value", "nrpkm", "rpkm", "tpm", "fpkm"))

    if (has_id && has_count && has_value) header_candidates <- c(header_candidates, i)
  }

  if (!length(header_candidates)) {
    diagnostic <- paste(utils::head(lines, 12L), collapse = "\n")
    fail("Could not identify a tab-delimited ID_REF / VALUE / count header in ",
         gsm, ". Raw first lines:\n", diagnostic)
  }

  # Prefer a row with all three recognized fields; the first such row is the header.
  hdr_row <- header_candidates[1L]
  hdr_original <- trimws(as.character(header_fields_list[[hdr_row]]))
  hdr <- header_norm_list[[hdr_row]]

  # Recover generic GEO column descriptions from the annotation lines above the header.
  annotation <- list()
  if (hdr_row > 1L) {
    pre <- lines[seq_len(hdr_row - 1L)]
    for (ln in pre) {
      if (grepl("^[[:space:]]*#", ln)) {
        body <- sub("^[[:space:]]*#[[:space:]]*", "", ln)
        eq <- regexpr("=", body, fixed = TRUE)[1L]
        if (!is.na(eq) && eq > 0L) {
          key_raw <- substr(body, 1L, eq - 1L)
          value_raw <- substr(body, eq + 1L, nchar(body))
          key <- normalize_fields(key_raw)
          annotation[[key]] <- trimws(value_raw)
        }
      }
    }
  }

  first <- function(tokens) {
    hit <- which(hdr %in% tokens)
    if (length(hit)) hit[1L] else NA_integer_
  }
  ig <- first(c("idref", "entrez", "entrezid", "entrezgeneid",
                "gene", "geneid", "geneidentifier", "id"))
  ic <- first(c("count", "counts", "rawcount", "rawcounts", "rawreads",
                "readcount", "readcounts", "readscounts", "numreads",
                "uniquegenecount", "uniquegenecounts"))
  ir <- first(c("nrpkm", "rpkm", "tpm", "fpkm"))
  value_idx <- first("value")
  value_annotation <- annotation[["value"]]

  if (is.na(ir) && !is.na(value_idx) &&
      length(value_annotation) == 1L &&
      grepl("nrpkm|rpkm|tpm|fpkm", value_annotation, ignore.case = TRUE)) {
    ir <- value_idx
  }
  if (anyNA(c(ig, ic, ir))) {
    fail("Unsafe column identification in ", gsm,
         ". Header=", paste(hdr_original, collapse = " | "),
         "; VALUE annotation=",
         if (length(value_annotation)) value_annotation else "<missing>")
  }
  if (length(unique(c(ig, ic, ir))) != 3L) {
    fail("Gene/count/nRPKM columns overlap in ", gsm,
         "; header=", paste(hdr_original, collapse = " | "))
  }

  # Read only the expression rows AFTER the identified header.
  # Explicit character import avoids type coercion before ID/count validation.
  data_start <- hdr_row + 1L
  if (data_start > length(lines)) fail("No expression rows after header in ", gsm)
  data_lines <- lines[seq.int(data_start, length(lines))]
  data_lines <- data_lines[nzchar(trimws(data_lines))]
  if (length(data_lines) < 1000L) {
    fail("Too few nonblank data lines after header in ", gsm, ": ", length(data_lines))
  }

  data_con <- textConnection(data_lines, open = "r")
  dat <- tryCatch(
    utils::read.delim(data_con, header = FALSE, sep = "\t",
      quote = "", comment.char = "", fill = FALSE,
      col.names = paste0("C", seq_along(hdr_original)),
      colClasses = "character", row.names = NULL,
      check.names = FALSE, stringsAsFactors = FALSE,
      na.strings = c("", "NA"), strip.white = TRUE),
    finally = close(data_con)
  )

  if (ncol(dat) != length(hdr_original)) {
    fail("Parsed column count differs from detected header in ", gsm,
         ": data=", ncol(dat), "; header=", length(hdr_original))
  }

  ids <- trimws(as.character(dat[[ig]]))
  ct <- suppressWarnings(as.numeric(gsub(",", "", as.character(dat[[ic]]))))
  nr <- suppressWarnings(as.numeric(gsub(",", "", as.character(dat[[ir]]))))
  keep <- grepl("^[0-9]+$", ids) & is.finite(ct) & ct >= 0

  if (sum(keep) < 1000L) {
    fail("Too few numeric Entrez-ID/raw-count rows in ", gsm, ": ", sum(keep),
         "; header=", paste(hdr_original, collapse = " | "))
  }
  if (any(abs(ct[keep] - round(ct[keep])) > 1e-5)) {
    fail("Noninteger values in raw-count column for ", gsm,
         "; edgeR count model unsafe")
  }
  if (all(!is.finite(nr[keep]))) {
    fail("nRPKM VALUE column is nonnumeric/empty in ", gsm)
  }

  df <- data.frame(entrez_id = ids[keep], count = as.numeric(ct[keep]),
                   nrpkm = as.numeric(nr[keep]), stringsAsFactors = FALSE)

  n_duplicate_ids <- sum(duplicated(df$entrez_id))
  if (n_duplicate_ids) {
    count_agg <- stats::aggregate(count ~ entrez_id, df, sum)
    nrpkm_agg <- stats::aggregate(nrpkm ~ entrez_id, df,
      function(z) if (all(!is.finite(z))) NA_real_ else mean(z, na.rm = TRUE))
    df <- merge(count_agg, nrpkm_agg, by = "entrez_id", sort = FALSE)
  }

  audit <- data.frame(
    GSM = gsm, file = basename(fp), header_row = hdr_row,
    header_fields = paste(hdr_original, collapse = " | "),
    max_columns = length(hdr_original),
    observed_widths = as.character(length(hdr_original)),
    gene_column = hdr_original[ig],
    gene_annotation = if (length(annotation[["idref"]])) annotation[["idref"]] else NA_character_,
    count_column = hdr_original[ic],
    count_annotation = if (length(annotation[["count"]])) annotation[["count"]] else NA_character_,
    nRPKM_column = hdr_original[ir],
    nRPKM_annotation = if (length(value_annotation)) value_annotation else NA_character_,
    rows_retained = sum(keep), duplicate_Entrez_rows = n_duplicate_ids,
    genes_counted = nrow(df), library_counts = sum(df$count),
    nRPKM_nonmissing = sum(is.finite(df$nrpkm)),
    stringsAsFactors = FALSE
  )

  list(expr = df, audit = audit)
}

# (4b) REQUIRED EXECUTION: parse all 113 GSM files and populate a fresh cache.
# v1.0.2 defined parse_gsm() but omitted this execution loop. Never inherit
# expr_cache from the user's global R environment.
cache_dir <- file.path(D["processed"], "per_GSM_cache")
dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
expr_cache <- vector("list", nrow(meta))
audit_cache <- vector("list", nrow(meta))
names(expr_cache) <- meta$GSM
names(audit_cache) <- meta$GSM

valid_expr_cache <- function(z) {
  is.list(z) &&
    identical(z$parser_version, "1.0.5") &&
    is.data.frame(z$expr) &&
    all(c("entrez_id", "count", "nrpkm") %in% names(z$expr)) &&
    nrow(z$expr) >= 1000L &&
    is.data.frame(z$audit) &&
    nrow(z$audit) == 1L
}

for (i in seq_len(nrow(meta))) {
  gsm <- as.character(meta$GSM[i])
  fp <- as.character(meta$file[i])
  cache_file <- file.path(cache_dir, paste0(gsm, "_parsed_v1_0_5.rds"))
  cached <- NULL

  if (file.exists(cache_file)) {
    cached <- tryCatch(readRDS(cache_file), error = function(e) NULL)
  }

  if (valid_expr_cache(cached)) {
    obj <- cached
    logg("Reused parsed cache ", i, "/", nrow(meta), ": ", gsm,
         " | genes=", nrow(obj$expr))
  } else {
    if (is.null(cached) && file.exists(cache_file)) {
      logg("Invalid/incomplete cache will be rebuilt: ", gsm)
    } else {
      logg("Parsing ", i, "/", nrow(meta), ": ", gsm)
    }
    obj0 <- parse_gsm(fp, gsm)
    obj <- list(parser_version = "1.0.5",
                expr = obj0$expr,
                audit = obj0$audit)
    saveRDS(obj, cache_file, compress = "gzip")
    logg("Parsed and cached ", gsm, " | genes=", nrow(obj$expr),
         " | raw library counts=", format(sum(obj$expr$count), scientific = FALSE))
  }

  expr_cache[[i]] <- obj$expr
  audit_cache[[i]] <- obj$audit

  if (i %% 10L == 0L || i == nrow(meta)) {
    logg("GSM parsing checkpoint: ", i, "/", nrow(meta),
         " | successfully parsed/cached=", sum(vapply(expr_cache, function(z)
           is.data.frame(z) && nrow(z) >= 1000L, logical(1))))
  }
}

n_parsed <- sum(vapply(expr_cache, function(z)
  is.data.frame(z) && nrow(z) >= 1000L, logical(1)))
if (n_parsed != nrow(meta)) {
  fail("GSM parsing incomplete: ", n_parsed, "/", nrow(meta),
       ". Full matrix construction is blocked.")
}
parse_audit <- do.call(rbind, audit_cache)
if (is.null(parse_audit) || nrow(parse_audit) != nrow(meta)) {
  fail("Per-GSM parsing audit does not contain exactly ", nrow(meta), " rows.")
}
write_csv(parse_audit, file.path(D["qc"], "03_GSE125050_GSM_FILE_PARSE_AUDIT.csv"))
logg("All GSM files parsed/cached successfully: ", n_parsed, "/", nrow(meta),
     "; median genes/file=", stats::median(parse_audit$genes_counted),
     "; minimum genes/file=", min(parse_audit$genes_counted),
     "; maximum genes/file=", max(parse_audit$genes_counted))


# (5) Build FULL gene-count matrix (TMM requires all genes, not 59 cherry-picked genes).
all_id <- sort(unique(unlist(lapply(expr_cache, function(z) z$entrez_id), use.names = FALSE)))
if (!length(all_id) || anyNA(all_id) || any(!nzchar(all_id))) {
  fail("Parsed GSM cache contains no valid Entrez IDs; refusing to create an empty count matrix.")
}
count_mat <- matrix(0, nrow = length(all_id), ncol = nrow(meta),
                    dimnames = list(all_id, meta$GSM))
for (i in seq_along(expr_cache)) {
  tt <- expr_cache[[i]]
  count_mat[match(tt$entrez_id, all_id), i] <- tt$count
}
meta$library_counts <- colSums(count_mat)
if (nrow(count_mat) < 1000L || ncol(count_mat) != nrow(meta) ||
    any(!is.finite(meta$library_counts)) || any(meta$library_counts <= 0)) {
  fail("Full raw-count matrix failed structural QC: ",
       nrow(count_mat), " genes x ", ncol(count_mat), " samples.")
}
write_csv(meta, file.path(D["qc"], "04_SAMPLE_AND_DONOR_QC.csv"))
saveRDS(list(counts = count_mat, samples = meta),
        file.path(D["processed"], "GSE125050_FULL_RAW_COUNTS_WITH_METADATA.rds"), compress = "gzip")
logg("Full raw-count matrix: ", nrow(count_mat), " genes x ", ncol(count_mat), " sorted-cell GSM samples.")

# (6) Freeze exact HGNC Symbol -> Entrez mappings; explicitly audit missing genes.
symbol_col <- grep("^gene_symbol$", names(map), ignore.case = TRUE)[1]
map$entrez_id <- NA_character_
existing_entrez <- grep("^(entrez_id|entrezid|ncbi_gene_id)$", names(map), ignore.case = TRUE)
if (length(existing_entrez)) map$entrez_id <- as.character(map[[existing_entrez[1]]])
if (anyNA(map$entrez_id) || any(!nzchar(map$entrez_id))) {
  if (!requireNamespace("org.Hs.eg.db", quietly = TRUE) ||
      !requireNamespace("AnnotationDbi", quietly = TRUE)) {
    write_csv(map, file.path(D["qc"], "05_FROZEN_59GENE_NEEDS_ENTREZ_ANNOTATION.csv"))
    fail("Gene IDs are Entrez; install once: BiocManager::install(c('org.Hs.eg.db','AnnotationDbi')). ",
         "Parsed GSM caches will be reused on rerun.")
  }
  annotation <- AnnotationDbi::mapIds(org.Hs.eg.db::org.Hs.eg.db,
      keys = unique(map$gene_symbol), keytype = "SYMBOL", column = "ENTREZID", multiVals = "first")
  missing <- is.na(map$entrez_id) | !nzchar(map$entrez_id)
  map$entrez_id[missing] <- as.character(annotation[map$gene_symbol[missing]])
}
map$mapped_in_GSE125050 <- !is.na(map$entrez_id) & map$entrez_id %in% all_id
write_csv(map, file.path(D["qc"], "05_FROZEN_59GENE_ENTREZ_MAPPING_AUDIT.csv"))
logg("Frozen targets mapped to GSE counts: ", sum(map$mapped_in_GSE125050), "/", nrow(map))
if (sum(map$mapped_in_GSE125050) < 20L) fail("Too few target genes mapped. Review Entrez mapping audit.")

# (7) Sample-level, sorted-cell-class-specific AD vs Control edgeR QL.
# GSE125050 is sorted-cell RNA-seq, NOT single-cell RNA-seq.
# Technical libraries are summed by donor and cell class before modeling.
if (!requireNamespace("edgeR", quietly = TRUE))
  fail("Install edgeR once: BiocManager::install('edgeR'); all GSM caches are retained")
models <- list(); fit_audit <- list()
for (ctype in c("astrocyte", "myeloid", "endothelial", "neuron")) {
  subset_idx <- which(meta$cell_type == ctype)
  raw_mm <- meta[subset_idx, , drop = FALSE]
  donors <- unique(raw_mm$donor_id)
  if (any(vapply(split(raw_mm$diagnosis, raw_mm$donor_id),
                 function(z) length(unique(z)) != 1L, logical(1))))
    fail("Conflicting diagnosis labels across repeated libraries in ", ctype)
  # Sum raw counts across technical/within-donor libraries BEFORE normalization.
  # Each donor, not each GSM, is one independent statistical unit.
  mm <- raw_mm[match(donors, raw_mm$donor_id), , drop = FALSE]
  donor_counts <- matrix(0, nrow = nrow(count_mat), ncol = length(donors),
                         dimnames = list(rownames(count_mat), donors))
  for (j in seq_along(donors)) {
    donor_gsms <- raw_mm$GSM[raw_mm$donor_id == donors[j]]
    donor_counts[, j] <- rowSums(count_mat[, donor_gsms, drop = FALSE])
  }
  if (min(table(factor(mm$diagnosis, levels = c("Control", "AD")))) < 3L) {
    logg("Skipping ", ctype, ": fewer than 3 independent donors in one group")
    next
  }
  mm$diagnosis <- factor(mm$diagnosis, levels = c("Control", "AD"))
  design_terms <- "diagnosis"
  # Only use fully observed covariates; do not invent age for >90 metadata.
  if (all(!is.na(mm$sex)) && length(unique(mm$sex)) > 1L) design_terms <- c(design_terms, "sex")
  if (all(is.finite(mm$pmi)) && stats::sd(mm$pmi) > 0) design_terms <- c(design_terms, "pmi")
  if (all(is.finite(mm$age)) && stats::sd(mm$age) > 0) design_terms <- c(design_terms, "age")
  build_design <- function(t) stats::model.matrix(stats::as.formula(paste("~", paste(t, collapse = "+"))), mm)
  design <- build_design(design_terms)
  # Drop optional covariates when the group contrast is not estimable.
  while ((qr(design)$rank < ncol(design) || nrow(design) - ncol(design) < 4L) && length(design_terms) > 1L) {
    design_terms <- head(design_terms, -1)
    design <- build_design(design_terms)
  }
  if (qr(design)$rank < ncol(design) || nrow(design) - ncol(design) < 4L)
    fail("Insufficient degrees of freedom for ", ctype)
  co <- grep("^diagnosisAD$", colnames(design), value = TRUE)
  if (length(co) != 1L) fail("AD contrast absent from design for ", ctype)
  y <- edgeR::DGEList(counts = donor_counts)
  keep <- edgeR::filterByExpr(y, design = design)
  y <- y[keep, , keep.lib.sizes = FALSE]
  y <- edgeR::calcNormFactors(y, method = "TMM")
  y <- edgeR::estimateDisp(y, design)
  fit <- edgeR::glmQLFit(y, design, robust = FALSE)
  qlf <- edgeR::glmQLFTest(fit, coef = co)
  full <- edgeR::topTags(qlf, n = Inf, sort.by = "none")$table
  full$entrez_id <- rownames(full)
  full$cell_type <- ctype
  full$PValue <- as.numeric(full$PValue)
  full$FDR_genomewide_within_celltype <- p.adjust(full$PValue, "BH")
  write_csv(full, file.path(D["de"], paste0("GSE125050_", toupper(ctype), "_FULL_EDGE_R_QL.csv")))
  models[[ctype]] <- full
  fit_audit[[ctype]] <- data.frame(cell_type = ctype, n_GSM_libraries = nrow(raw_mm), n_donors = nrow(mm),
          n_AD = sum(mm$diagnosis == "AD"), n_Control = sum(mm$diagnosis == "Control"),
          unique_donors = length(unique(mm$donor_id)), covariates = paste(design_terms, collapse = "+"),
          genes_tested = nrow(full), dispersion_common = y$common.dispersion,
          stringsAsFactors = FALSE)
  logg("edgeR QL complete: ", ctype, " | n=", nrow(mm), " | genes=", nrow(full),
       " | adjusted terms=", paste(design_terms, collapse = "+"))
}
if (!length(models)) fail("No eligible cell-class models")
write_csv(do.call(rbind, fit_audit), file.path(D["qc"], "06_AD_CONTROL_CELLCLASS_DESIGN_QC.csv"))

# (8) Explicit target-only extraction; correct global-vs-candidate BH labels.
full_all <- do.call(rbind, models)
results <- merge(map, full_all, by = "entrez_id", all.x = TRUE, sort = FALSE)
if (!"PValue" %in% names(results)) fail("No P values in extracted gene results")
results$FDR_59gene_x_celltype_exploratory <- NA_real_
ok <- is.finite(results$PValue)
results$FDR_59gene_x_celltype_exploratory[ok] <- p.adjust(results$PValue[ok], method = "BH")
write_csv(results, file.path(D["validation"], "01_FROZEN_59GENE_INDEPENDENT_AD_CONTROL_EFFECTS.csv"))
priority <- c("HAAO", "TXNRD1", "PGD", "PRDX5", "NAMPT", "KYNU", "NMNAT3")
write_csv(results[results$gene_symbol %in% priority, , drop = FALSE],
          file.path(D["validation"], "02_HAAO_TXNRD1_NAD_REDOX_PRIORITY_EFFECTS.csv"))

# (9) Ready-to-review plots (descriptive estimates, not mechanistic replication).
if (requireNamespace("ggplot2", quietly = TRUE)) {
  plotdat <- results[results$gene_symbol %in% priority & is.finite(results$logFC), , drop = FALSE]
  if (nrow(plotdat)) {
    plotdat$cell_type <- factor(plotdat$cell_type,
                       levels = c("myeloid", "astrocyte", "endothelial", "neuron"))
    p <- ggplot2::ggplot(plotdat, ggplot2::aes(x = gene_symbol, y = logFC, color = cell_type)) +
      ggplot2::geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.35, color = "grey45") +
      ggplot2::geom_point(size = 2.1) +
      ggplot2::facet_wrap(~cell_type, nrow = 1, scales = "free_y") +
      ggplot2::coord_flip() + ggplot2::theme_classic(base_size = 11) +
      ggplot2::theme(legend.position = "none", strip.background = ggplot2::element_blank()) +
      ggplot2::labs(x = NULL, y = "AD vs Control: edgeR log2 fold change")
    ggplot2::ggsave(file.path(D["fig"], "Stage5_4_2_External_AD_Target_LogFC.pdf"), p,
                    width = 13, height = 4.8, units = "in")
    ggplot2::ggsave(file.path(D["fig"], "Stage5_4_2_External_AD_Target_LogFC_300dpi.png"), p,
                    width = 13, height = 4.8, units = "in", dpi = 300)
  }
}

# (10) Restrained report; don't confuse external AD effects with region-delta replication.
q <- results[is.finite(results$FDR_genomewide_within_celltype), , drop = FALSE]
n_sig <- sum(q$FDR_genomewide_within_celltype < 0.05, na.rm = TRUE)
report <- c(
  "Stage 5.4.2 independent AD cell-type validation — v1.0.5",
  paste("Completed:", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  "Dataset: GSE125050, postmortem superior frontal gyrus sorted-cell RNA-seq",
  "Primary model: edgeR quasi-likelihood, raw counts, full-feature TMM normalization",
  "Reference: AD vs Control within sorted astrocyte, myeloid, endothelial, and neuron classes",
  paste("Input GSM samples:", ncol(count_mat)),
  paste("Independent donors:", length(unique(meta$donor_id))),
  paste("Frozen genes:", nrow(map)),
  paste("Mapped frozen genes:", sum(map$mapped_in_GSE125050)),
  "GEO file columns: ID_REF=Entrez Gene ID; VALUE=nRPKM; count=raw uniquely aligned reads.",
  paste("Selected effects with within-celltype whole-transcriptome BH q<0.05:", n_sig),
  "NOTE: A gene x cell-type target-set BH q value is exploratory and NOT genome-wide FDR.",
  "NOTE: Sorted CD11b+ myeloid cells are not equivalent to SEA-AD Micro-PVM subclasses.",
  "NOTE: This dataset is SFG AD vs control, NOT SEA-AD LEC-minus-HIP or pathology slope.",
  "NOTE: Directional replication of Stage5.4 findings requires explicit endpoint harmonization.",
  "NOTE: >90 recorded ages were NOT converted to precise numeric ages.",
  "No Result4/SEA-AD pseudobulk/refit performed; raw archives retained."
)
writeLines(report, file.path(D["validation"], "03_ANALYSIS_REPORT.txt"), useBytes = TRUE)
logg("COMPLETE. Frozen target effects: ", nrow(results),
       "; target rows with transcriptome-wide within-celltype BH<0.05: ", n_sig)
logg("Output: ", OUT)
