###############################################################################
# Stage 5.4.3 v1.0.3 — Independent AD Cohort Replication and Evidence Integration
# ROOT-LEVEL WINDOWS VERSION
# source("@AD8_ROOT@/Stage5_4_3_Independent_AD_Cohort_Replication_v1_0_3.R",
#        encoding="UTF-8")
#
# NEW: GSE157827 prefrontal-cortex snRNA-seq (21 independent donors).
# OPTIONAL: GSE138852 entorhinal-cortex donor-resolved pseudobulk ONLY.
# FROZEN: GSE125050 Stage5.4.2.x effects; Result4 59-gene definitions.
#
# NO SEA-AD H5AD read, no Result4 refit, no new wet experiments.
# Reference-informed annotation is explicitly marked exploratory unless a
# verified independent cell-label mapping is supplied. No nuclei-as-donors.
###############################################################################

options(stringsAsFactors=FALSE, timeout=max(1200L, getOption("timeout",60L)))
ROOT <- "@AD8_ROOT@"
OUT <- file.path(ROOT,"Stage5_4_3_Independent_AD_Cohort_Replication_v1_0_3")
DAT <- file.path(ROOT,"Data_Organized_By_Dataset_20261110_v2")
DIRS <- file.path(OUT,c("00_preflight","01_GSE157827_downloads","02_GSE157827_donor_pseudobulk",
                        "03_GSE157827_DE","04_GSE138852_optional","05_evidence_integration",
                        "06_figures","07_reports","08_logs"))
names(DIRS) <- c("preflight","downloads","pseudobulk","gse157","gse138","integrate","figures","reports","logs")
for(d in c(OUT,DIRS)) dir.create(d,recursive=TRUE,showWarnings=FALSE)
LOG <- file.path(DIRS["logs"],"STAGE5_4_3_EXECUTION_LOG.txt")
logg <- function(...) {
  s <- paste0(format(Sys.time(),"%Y-%m-%d %H:%M:%S")," | ",paste0(...,collapse=""))
  cat(s,"\n");cat(s,"\n",file=LOG,append=TRUE)
}
writef <- function(d,path) utils::write.csv(d,path,row.names=FALSE,na="")
stopg <- function(...) {logg("ERROR: ",...); stop(paste0(...,collapse=""),call.=FALSE)}

# Settings. Downloads individual compressed 10x files, one GSM at a time.
# This cohort has ~1.2 GB of total GEO supplementary counts (NOT raw FASTQ).
# GEOquery metadata may return HTTP403; v1.0.3 has an official 21-sample fallback.
AUTO_DOWNLOAD_GSE157827 <- TRUE
MIN_GENES_PER_NUCLEUS <- 200L
MIN_UMI_PER_NUCLEUS <- 300L
MAX_MT_PERCENT <- 10
MIN_NUCLEI_PER_DONOR_CELLTYPE <- 20L
MIN_DONORS_PER_DIAGNOSIS <- 5L
# Candidate cell-type labels are inferred from non-target marker genes unless
# a donor-and-barcode-resolved annotation CSV is supplied here.
EXTERNAL_LABELS_FILE <- file.path(ROOT,"GSE157827","GSE157827_verified_cell_labels.csv")
EXTERNAL_LABELS_VERIFIED <- FALSE # change ONLY after independent source audit
# Optional GSE138852 donor-resolved count matrix; DO NOT use pooled 10x run as donor.
GSE138852_PSEUDOBULK <- file.path(ROOT,"GSE138852",
                                  "GSE138852_donor_celltype_pseudobulk.rds")

for(pkg in c("Matrix","edgeR"))
  if(!requireNamespace(pkg,quietly=TRUE))
    stopg("Required R package not installed: ",pkg,
          ". Use BiocManager::install() for Bioconductor packages.")
logg("Stage5.4.3 v1.0.3 initiated. Input freeze and donor integrity enforced.")

# 1. Frozen gene set and previous-result evidence
MAP_FILE <- file.path(ROOT,"Stage5_4_CellType_CrossDisease_Convergence_v1_0",
                      "00_frozen_inputs","Result4_59Gene_Module_Map.csv")
MAP_AUDIT <- file.path(ROOT,"Stage5_4_2_Independent_AD_Celltype_Validation_v1_0_5",
                       "00_QC","05_FROZEN_59GENE_ENTREZ_MAPPING_AUDIT.csv")
REF_FILE <- file.path(ROOT,"Stage5_4_2_1_Robustness_Covariate_Sensitivity_v1_0",
                      "01_robust_baseline","01_ROBUST_PRIMARY_59GENE_ALL_CELLTYPES.csv")
SENS_FILE <- file.path(ROOT,"Stage5_4_2_2_DonorOutlier_FilterHarmonization_BST1_v1_0",
                       "03_fixed_filter_models","03_CD38_BST1_MODEL_COMPARISON.csv")
FROZEN_FILES <- c(MAP_FILE,MAP_AUDIT,REF_FILE,SENS_FILE)
if(any(!file.exists(FROZEN_FILES)))
  stopg("Frozen inputs missing. Place prior Stage 5.4/5.4.2.x results in @AD8_ROOT@: ",
        paste(FROZEN_FILES[!file.exists(FROZEN_FILES)],collapse=" | "))
map <- read.csv(MAP_AUDIT,check.names=FALSE)
base <- read.csv(REF_FILE,check.names=FALSE)
sens <- read.csv(SENS_FILE,check.names=FALSE)
original_map <- read.csv(MAP_FILE,check.names=FALSE)
map$gene_symbol <- trimws(map$gene_symbol)
map$entrez_id <- as.character(map$entrez_id)
if(nrow(map)!=59L || length(unique(map$gene_symbol))!=59L || anyNA(map$entrez_id))
  stopg("Frozen 59-gene map incomplete.")
if(!identical(sort(map$gene_symbol),sort(trimws(original_map$gene_symbol))))
  stopg("Frozen Result4 map mismatch with GSE125050 gene map.")
if(!all(c("gene_symbol","module","logFC","PValue","cell_type") %in% names(base)))
  stopg("GSE125050 robust baseline columns changed. Inspect frozen Stage5.4.2.1.")
map$module <- as.character(map$module)
writef(map,file.path(DIRS["preflight"],"01_FROZEN_59GENE_MAP.csv"))
md5 <- as.character(tools::md5sum(FROZEN_FILES))
writef(data.frame(file=FROZEN_FILES,md5=md5),
       file.path(DIRS["preflight"],"02_FROZEN_INPUT_HASHES.csv"))
base$cell_type <- tolower(base$cell_type)
base$gene_symbol <- as.character(base$gene_symbol)
sens$gene_symbol <- as.character(sens$gene_symbol)
if(all(c("model_id","filter_id","forced_target_diagnostic") %in% names(sens))) {
  psel <- sens$model_id=="full_PMI" & sens$filter_id=="primary_CPM1_n3" &
    !as.logical(sens$forced_target_diagnostic)
  sens <- sens[which(psel),,drop=FALSE]
}
if(nrow(sens)!=2L || !setequal(sens$gene_symbol,c("CD38","BST1")))
  stopg("Could not uniquely isolate non-forced primary-filter CD38/BST1 results.")
logg("Frozen 59 genes and GSE125050 robustness classifications validated.")

# 2. Cohort registry and the GSE138852 pooled-donor caveat
cohorts <- data.frame(
 accession=c("GSE157827","GSE138852","GSE125050","SEA-AD"),
 region=c("Prefrontal cortex","Entorhinal cortex","Superior frontal gyrus",
          "MTG / LEC-HIP, endpoint-dependent"),
 source=c("21-donor snRNA-seq (GEO)","12-donor snRNA-seq, multiple donors per 10x run",
          "Sorted-cell RNA-seq","Frozen Result4 context"),
 role=c("New donor-pseudobulk candidate replication",
        "Optional ONLY with verified cell-to-donor demultiplexing",
        "Prior independent AD-vs-Control effect reference",
        "Contextual pathology associations, NOT a matched AD-vs-Control effect"),
 url=c("https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE157827",
       "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE138852",
       "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE125050",
       "https://portal.brain-map.org/explore/seattle-alzheimers-disease")
)
writef(cohorts,file.path(DIRS["preflight"],"03_COHORT_SOURCE_AND_ENDPOINT_REGISTRY.csv"))

# 3. GSE157827 accession metadata — robust offline fallback.
# NCBI GEO official GSE157827 Series page explicitly lists these 21 GSM/title
# pairs (12 AD + 9 normal controls). The sample-level filenames follow the
# official naming pattern verified for GSM4775561, GSM4775562, GSM4775581.
# We never derive diagnosis from unverified free text, and we never invent raw
# expression data. An actual supplementary file must download/pass triplet QC.
# Source: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE157827
# Access verified 2026-11-23; study updated 2023-08-02.
METAFILE <- file.path(DIRS["preflight"],"04_GSE157827_GEO_METADATA.csv")
manifest <- data.frame(
  GSM=paste0("GSM",4775561:4775581),
  title=c("AD1","AD2","AD4","AD5","AD6","AD8","AD9",
          "AD10","AD13","AD19","AD20","AD21",
          "NC3","NC7","NC11","NC12","NC14","NC15",
          "NC16","NC17","NC18"),
  stringsAsFactors=FALSE
)
manifest$donor_id <- manifest$GSM
manifest$diagnosis <- ifelse(grepl("^AD",manifest$title),"AD","Control")
make_geo_url <- function(gsm,title,kind) {
  # Official GEO per-Sample supplemental file URL pattern. Filenames are
  # inferred from the official sample title + observed 10x triplet convention
  # and must be verified by successful remote retrieval and reading.
  base <- paste0("https://ftp.ncbi.nlm.nih.gov/geo/samples/",
                 sub("[0-9]{3}$","nnn",gsm),"/",gsm,"/suppl/")
  paste0(base,gsm,"_",title,"_",kind)
}
manifest$supplementary_urls <- vapply(seq_len(nrow(manifest)), function(i) {
  paste(vapply(c("barcodes.tsv.gz","features.tsv.gz","matrix.mtx.gz"),
    function(z) make_geo_url(manifest$GSM[i],manifest$title[i],z),character(1)),
    collapse=";")
}, character(1))
manifest$metadata_source <- "NCBI_GEO_GSE157827_OFFICIAL_SERIES_SAMPLE_LIST"
manifest$filename_provenance <- "Filename pattern inferred; requires actual NCBI retrieval and 10x QC"
if (file.exists(METAFILE)) {
  cached <- tryCatch(read.csv(METAFILE,stringsAsFactors=FALSE,check.names=FALSE),
                     error=function(e)e)
  if(inherits(cached,"error"))
    stopg("Could not read cached metadata: ",conditionMessage(cached))
  req <- c("GSM","title","donor_id","diagnosis","supplementary_urls")
  if(!all(req %in% names(cached)))
    stopg("Existing metadata checkpoint is structurally incomplete. Required fields: ",
          paste(req,collapse=","),"; file=",METAFILE)
  meta <- cached[match(manifest$GSM,cached$GSM),,drop=FALSE]
  if(anyNA(meta$GSM)) stopg("Cached metadata does not contain the exact 21 official GSM accessions.")
  if(!identical(as.character(meta$title),manifest$title) ||
     !identical(as.character(meta$diagnosis),manifest$diagnosis) ||
     anyNA(meta$supplementary_urls))
    stopg("Cached sample mapping differs from the NCBI official Series list; refuse silent remapping.")
  logg("Reusing 21-sample metadata checkpoint with official GSM/title verification.")
} else {
  meta <- manifest
  writef(meta,METAFILE)
  logg("NCBI GEO metadata endpoint HTTP 403 bypassed using frozen official 21-sample accession manifest.")
}
if(nrow(meta)!=21L || length(unique(meta$GSM))!=21L ||
   anyNA(meta$diagnosis) || sum(meta$diagnosis=="AD")!=12L ||
   sum(meta$diagnosis=="Control")!=9L || anyDuplicated(meta$title) ||
   !setequal(meta$GSM,manifest$GSM))
  stopg("GSE157827 metadata integrity failed: expected 21 GSMs, 12 AD and 9 controls.")
writef(data.frame(
  accession="GSE157827", n_samples=nrow(meta),
  n_AD=sum(meta$diagnosis=="AD"),n_control=sum(meta$diagnosis=="Control"),
  source="NCBI official GSE157827 sample-list accession snapshot",
  source_url="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE157827",
  note="GEOquery getGEO not required; all downloaded 10x files independently validated",
  stringsAsFactors=FALSE),
  file.path(DIRS["preflight"],"04B_GSE157827_METADATA_SOURCE_AUDIT.csv"))

# 4. Download per-GSM count files, resume from per-GSM/checkpoint files.
fixurl <- function(u) {
 u <- trimws(u)
 u <- sub("^ftp://ftp.ncbi.nlm.nih.gov", "https://ftp.ncbi.nlm.nih.gov", u)
 u
}
# Optional local archive fallback for users who manually downloaded GSE157827_RAW.tar.
ARCHIVE_CANDIDATES <- unique(c(
 file.path(ROOT,"GSE157827_RAW.tar"),
 file.path(ROOT,"GSE157827","GSE157827_RAW.tar"),
 file.path(DAT,"GSE157827","GSE157827_RAW.tar"),
 file.path(DAT,"GSE157827_RAW.tar"),
 file.path(OUT,"01_GSE157827_downloads","GSE157827_RAW.tar"),
 file.path(ROOT,"Stage5_4_3_Independent_AD_Cohort_Replication_v1_0",
           "01_GSE157827_downloads","GSE157827_RAW.tar"),
 file.path(ROOT,"Stage5_4_3_Independent_AD_Cohort_Replication_v1_0_1",
           "01_GSE157827_downloads","GSE157827_RAW.tar"),
 file.path(ROOT,"GSE157827_RAW","GSE157827_RAW.tar")
))
ARCHIVE_CANDIDATES <- ARCHIVE_CANDIDATES[file.exists(ARCHIVE_CANDIDATES)]
ARCHIVE_MEMBERS <- NULL
if(length(ARCHIVE_CANDIDATES)) {
  logg("Local full GEO supplementary archive detected: ",ARCHIVE_CANDIDATES[1])
  ARCHIVE_MEMBERS <- tryCatch(utils::untar(ARCHIVE_CANDIDATES[1],list=TRUE),
                              error=function(e){logg("Tar listing failed: ",conditionMessage(e));NULL})
}

# v1.0.3: fail-fast, resumable GEO download manager.
# The 403 on metadata and the 20-minute failure on ~53MB GSM4775561
# are network-transfer problems, NOT proof of missing GEO data.
# IMPORTANT: this function is executed ONLY when local files/tar are absent.
DOWNLOAD_PREFLIGHT_LOG <- file.path(DIRS["preflight"],
                                    "05_GSE157827_TRANSFER_AUDIT.csv")
transfer_rows <- list()
record_transfer <- function(gsm, kind, source, status, file, note="") {
  transfer_rows[[length(transfer_rows)+1L]] <<- data.frame(
    time=format(Sys.time(),"%Y-%m-%d %H:%M:%S"),
    GSM=as.character(gsm), kind=kind, source=source,
    status=status, file=as.character(file), note=as.character(note),
    stringsAsFactors=FALSE)
  writef(do.call(rbind,transfer_rows),DOWNLOAD_PREFLIGHT_LOG)
}

valid_gzip_file <- function(path, kind) {
  if(!file.exists(path)) return(FALSE)
  n <- file.info(path)$size
  min_size <- if(kind=="matrix") 1000000 else if(kind=="features") 10000 else 1000
  if(is.na(n) || n<min_size) return(FALSE)
  con <- file(path,"rb")
  sig <- tryCatch(readBin(con,what="raw",n=2L),error=function(e)raw(0))
  close(con)
  identical(as.integer(sig),c(31L,139L))
}

# A GEO RAW.tar is ~1.2GB. Extract it ONCE, not once per 10x file.
# Without this, 63 per-file untar() calls may re-scan the whole large TAR 63 times.
ARCHIVE_EXTRACT_DIR <- file.path(DIRS["downloads"],"_GSE157827_RAW_extracted")
# Prior v1.0.2 already extracted all 63 compressed 10x files successfully.
# Reuse them in-place; do not re-extract the 1.22 GB official tar.
ARCHIVE_REUSE_DIRS <- unique(c(
  file.path(ROOT,"Stage5_4_3_Independent_AD_Cohort_Replication_v1_0_2",
            "01_GSE157827_downloads","_GSE157827_RAW_extracted"),
  ARCHIVE_EXTRACT_DIR
))
ARCHIVE_EXTRACT_INDEX <- NULL
ensure_archive_extracted <- function() {
  if(!length(ARCHIVE_CANDIDATES) || !length(ARCHIVE_MEMBERS)) return(FALSE)
  if(!is.null(ARCHIVE_EXTRACT_INDEX)) return(TRUE)
  all_urls <- unlist(strsplit(as.character(meta$supplementary_urls),";",fixed=TRUE))
  expected <- unique(basename(all_urls))
  if(length(expected)!=63L)
    stopg("Expected 63 unique GEO 10x files in manifest; found ",length(expected))
  member_bases <- basename(ARCHIVE_MEMBERS)
  if(!all(expected %in% member_bases)) {
    absent <- setdiff(expected,member_bases)
    stopg("Official GEO RAW.tar does not contain all 63 expected files. First missing: ",
          paste(utils::head(absent,4L),collapse=", "),
          ". Check if the archive download is complete and belongs to GSE157827.")
  }
  existing <- unique(unlist(lapply(ARCHIVE_REUSE_DIRS, function(dd) {
    if(dir.exists(dd)) list.files(dd,recursive=TRUE,full.names=TRUE)
    else character(0)
  }),use.names=FALSE))
  existing <- existing[file.exists(existing)]
  # Preserve v1.0.2 precedence, but distinguish duplicate basenames from corruption.
  index <- setNames(existing[!duplicated(basename(existing))],
                    basename(existing[!duplicated(basename(existing))]))
  ok <- all(vapply(expected,function(nm){
    fn <- if(nm %in% names(index)) index[[nm]] else NULL
    if(is.null(fn)) return(FALSE)
    kind <- if(grepl("_matrix\\.mtx\\.gz$",nm)) "matrix" else
            if(grepl("_features\\.tsv\\.gz$",nm)) "features" else "barcodes"
    valid_gzip_file(fn,kind)
  },logical(1)))
  if(!ok) {
    logg("Extracting GEO RAW.tar ONCE: ",ARCHIVE_CANDIDATES[1],
         " (63 small/large compressed files; no per-file 1.2GB TAR rescan)")
    dir.create(ARCHIVE_EXTRACT_DIR,recursive=TRUE,showWarnings=FALSE)
    utils::untar(ARCHIVE_CANDIDATES[1],exdir=ARCHIVE_EXTRACT_DIR)
    existing <- list.files(ARCHIVE_EXTRACT_DIR,recursive=TRUE,full.names=TRUE)
    index <- setNames(existing,basename(existing))
  } else {
    logg("Reusing already extracted complete GEO RAW.tar cache.")
  }
  for(nm in expected){
    fn <- if(nm %in% names(index)) index[[nm]] else NULL
    kind <- if(grepl("_matrix\\.mtx\\.gz$",nm)) "matrix" else
            if(grepl("_features\\.tsv\\.gz$",nm)) "features" else "barcodes"
    if(is.null(fn) || !valid_gzip_file(fn,kind))
      stopg("Missing/incomplete file after GEO RAW.tar extraction: ",nm)
  }
  ARCHIVE_EXTRACT_INDEX <<- index
  logg("Official GEO RAW.tar extraction indexed: ",length(expected),
       " validated gzip headers; reusing local paths without duplicate copy.")
  TRUE
}

CURL_BIN <- Sys.which("curl.exe")
if(!nzchar(CURL_BIN)) CURL_BIN <- Sys.which("curl")
# "curl.exe" ships with modern Windows, and uses HTTP range resume (-C -).
# If missing, do not silently start another ~20-minute download.file() call.
curl_preflight <- function(url, gsm) {
  if(!nzchar(CURL_BIN)) return(FALSE)
  header_file <- file.path(DIRS["logs"],paste0(gsm,"_GEO_HEAD_HEADERS.txt"))
  args <- c("--head","--location","--fail","--silent","--show-error",
            "--connect-timeout","12","--max-time","25",
            "--output",shQuote(header_file),
            "--write-out","%{http_code}",shQuote(url))
  result <- suppressWarnings(tryCatch(
    system2(CURL_BIN,args=args,stdout=TRUE,stderr=FALSE),
    error=function(e)e))
  if(inherits(result,"error")) {
    logg("GEO connection preflight error for ",gsm,": ",conditionMessage(result))
    return(FALSE)
  }
  rc <- attr(result,"status")
  if(is.null(rc)) rc <- 0L
  last <- if(length(result)) tail(result,1L) else ""
  # Accept any 2xx status; redirects have already been followed by -L.
  ok <- as.integer(rc)==0L && grepl("2[0-9]{2}$",trimws(last))
  logg("GEO connection preflight: ",gsm," curl_exit=",rc,
       "; HTTP=",if(nzchar(last)) last else "unavailable",
       "; connected=",ok)
  ok
}

download_with_resume <- function(url, path, gsm, kind) {
  if(!nzchar(CURL_BIN)) {
    record_transfer(gsm,kind,"NCBI_GEO", "CURL_NOT_FOUND",path,
                    "Install/use Windows curl.exe or download GSE157827_RAW.tar in a browser")
    stopg("Windows curl.exe not available. Please place the official GSE157827_RAW.tar in @AD8_ROOT@/ ",
          "or the matching GSM 10x triplets in @AD8_ROOT@/GSE157827/<GSM>/.")
  }
  if(!curl_preflight(url,gsm)) {
    record_transfer(gsm,kind,"NCBI_GEO", "HEAD_PREFLIGHT_FAILED",path,
                    "Connection blocked or timed out in <=25 seconds; no large download attempted")
    stopg("NCBI GEO file transfer preflight failed (HEAD blocked/timeout) for ",gsm,
          ". Official file EXISTS on GEO: ",basename(url),
          ". DO NOT retry 20-minute R downloads. Browser-download the official ",
          "GSE157827_RAW.tar (about 1.2 GB) to @AD8_ROOT@/GSE157827_RAW.tar, or ",
          "put all 3 sample files under @AD8_ROOT@/GSE157827/",gsm,"/. ",
          "See 00_preflight/05_GSE157827_TRANSFER_AUDIT.csv.")
  }
  part <- paste0(path,".part")
  existing <- if(file.exists(part)) file.info(part)$size else 0
  if(is.na(existing)) existing <- 0
  logg("Downloading with resume: ",gsm," ",kind,
       " | previous partial bytes=",existing,
       " | connect timeout=20s | low-speed abort <2 KB/s for 75s")
  stderr_file <- file.path(DIRS["logs"],paste0(gsm,"_",kind,"_curl.stderr.txt"))
  stdout_file <- file.path(DIRS["logs"],paste0(gsm,"_",kind,"_curl.stdout.txt"))
  args <- c("--fail","--location","--retry","2","--retry-delay","3",
            "--connect-timeout","20","--speed-limit","2048",
            "--speed-time","75","--max-time","1500",
            "--continue-at","-","--output",shQuote(part),
            "--write-out","HTTP=%{http_code} BYTES=%{size_download}",shQuote(url))
  rc <- suppressWarnings(tryCatch(system2(CURL_BIN,args=args,
        stdout=stdout_file,stderr=stderr_file),error=function(e)e))
  if(inherits(rc,"error")) rc <- 999L
  if(!is.numeric(rc) || length(rc)!=1L || is.na(rc)) rc <- 999L
  if(rc==0L && valid_gzip_file(part,kind)) {
    if(file.exists(path)) unlink(path)
    if(!file.rename(part,path)) {
      record_transfer(gsm,kind,"NCBI_GEO","RENAME_FAILED",path,
                      "Download completed but cannot rename .part")
      stopg("Download succeeded but cannot finalize ",path)
    }
    record_transfer(gsm,kind,"NCBI_GEO","DOWNLOADED_AND_GZIP_HEADER_OK",path,
                    paste("curl exit",rc,"; bytes",file.info(path)$size))
    return(invisible(TRUE))
  }
  partial <- if(file.exists(part)) file.info(part)$size else 0
  record_transfer(gsm,kind,"NCBI_GEO","DOWNLOAD_FAILED",path,
                  paste("curl exit",rc,"; saved partial bytes",partial,
                        "; see",stderr_file))
  stopg("GEO supplementary transfer did not complete for ",gsm," ",basename(url),
        "; curl exit=",rc,"; partial bytes preserved=",partial,
        ". If repeated, obtain the official GSE157827_RAW.tar through the browser ",
        "and save at @AD8_ROOT@/GSE157827_RAW.tar. No need to redownload metadata or ",
        "reanalyze GSE125050. Curl error details: ",stderr_file)
}

get_sample_paths <- function(row){
  urls <- strsplit(as.character(row$supplementary_urls),";",fixed=TRUE)[[1]]
  # vapply(character input) auto-names output by the URL. Remove those names:
  # otherwise c(matrix = named_url) becomes "matrix.https://..." and fs["matrix"] is NA.
  urls <- unname(unique(vapply(urls,fixurl,character(1),USE.NAMES=FALSE)))
  urls <- urls[grepl("^https://ftp.ncbi.nlm.nih.gov/geo/",urls)]
  get_one <- function(suffix){
    hits <- urls[grepl(paste0("_",suffix,"\\.(tsv|mtx)(\\.gz)?$"),
                       basename(urls),ignore.case=TRUE)]
    if(length(hits)!=1L) return(NA_character_)
    unname(hits[[1L]])
  }
  u <- c(matrix=get_one("matrix"),features=get_one("features"),
         barcodes=get_one("barcodes"))
  if(is.na(u["features"])) u["features"] <- get_one("genes")
  expected_kinds <- c("matrix","features","barcodes")
  if (!identical(names(u),expected_kinds))
    stopg("Internal 10x file key error for ",row$GSM,
          "; got names=",paste(names(u),collapse="|"),
          "; expected matrix|features|barcodes. Refusing unsafe indexing.")
  if(anyNA(u) || any(!nzchar(u))) stopg("GEO 10x triplet URLs incomplete for ",row$GSM,
                     ": ",paste(basename(urls),collapse=";"))
  gsm <- as.character(row$GSM)
  dest <- file.path(DIRS["downloads"],gsm)
  dir.create(dest,recursive=TRUE,showWarnings=FALSE)
  # Explicitly preserve the three canonical names through file.path().
  p <- setNames(unname(file.path(dest,basename(unname(u)))), names(u))
  for(j in seq_along(u)) {
    kind <- names(u)[j]
    if(valid_gzip_file(p[j],kind)) {
      record_transfer(gsm,kind,"previous_v1.0.3","REUSED_VALID_GZIP_HEADER",p[j])
      next
    }
    local_dirs <- c(
      file.path(ROOT,"GSE157827"),file.path(ROOT,"GSE157827",gsm),
      file.path(ROOT,"GSE157827_RAW"),file.path(ROOT,"GSE157827_RAW",gsm),
      file.path(DAT,"GSE157827"),file.path(DAT,"GSE157827_PFC"),
      file.path(ROOT,"Stage5_4_3_Independent_AD_Cohort_Replication_v1_0_1",
                "01_GSE157827_downloads",gsm),
      file.path(ROOT,"Stage5_4_3_Independent_AD_Cohort_Replication_v1_0",
                "01_GSE157827_downloads",gsm))
    local_hits <- file.path(local_dirs,basename(u[j]))
    local_hits <- local_hits[vapply(local_hits,valid_gzip_file,logical(1),kind=kind)]
    if(length(local_hits)) {
      logg("Reusing existing 10x file: ",local_hits[1])
      if(!file.copy(local_hits[1],p[j],overwrite=TRUE))
        stopg("Cannot copy local 10x file: ",local_hits[1])
      record_transfer(gsm,kind,"LOCAL_FILE","REUSED",p[j],local_hits[1])
      next
    }
    # Reuse the once-extracted official GEO TAR, if present.
    if(length(ARCHIVE_CANDIDATES) && length(ARCHIVE_MEMBERS)) {
      ensure_archive_extracted()
      hit <- ARCHIVE_EXTRACT_INDEX[[basename(u[j])]]
      if(!is.null(hit) && valid_gzip_file(hit,kind)) {
        logg("Using file from once-extracted GEO RAW.tar: ",basename(hit))
        p[j] <- hit
        record_transfer(gsm,kind,"LOCAL_OFFICIAL_TAR","REUSED_EXTRACTED",hit)
        next
      }
      stopg("Expected GEO RAW.tar member missing after extraction: ",basename(u[j]))
    }
    if(!AUTO_DOWNLOAD_GSE157827)
      stopg("Missing sample file with AUTO_DOWNLOAD=FALSE: ",p[j])
    download_with_resume(u[j],p[j],gsm,kind)
  }
  if(!identical(names(p),c("matrix","features","barcodes")))
    stopg("Internal path names lost for ",gsm,
          ": ",paste(names(p),collapse="|"))
  if(anyNA(p) || any(!nzchar(p)) || any(!file.exists(p)))
    stopg("Unusable 10x file paths for ",gsm,": ",paste(p,collapse=" | "))
  if(!all(vapply(seq_along(p),function(j)valid_gzip_file(unname(p[j]),names(p)[j]),logical(1))))
    stopg("10x file failed gzip/size validation just before reading: ",gsm)
  p
}

# 5. Non-target marker annotation for GSE157827 snRNA-seq.
# It is an independent exploratory annotation, NOT original-author labels.
marker_panels <- list(
 astrocyte=c("ALDH1L1","AQP4","SLC1A3","SLC1A2","GJA1","GFAP"),
 myeloid=c("P2RY12","TMEM119","CX3CR1","TYROBP","C1QA","AIF1"),
 endothelial=c("PECAM1","CLDN5","VWF","FLT1","RAMP2","ESAM"),
 neuron=c("RBFOX3","SNAP25","SYT1","MAP2","GRIN1","SLC17A7"),
 oligodendrocyte=c("MBP","MOG","PLP1","MOBP","MAG"),
 opc=c("PDGFRA","VCAN","CSPG4","OLIG1","OLIG2"),
 mural=c("RGS5","PDGFRB","ABCC9","KCNJ8","ACTA2")
)
# Remove ALL frozen targets from annotation markers to prevent circular evidence.
marker_panels <- lapply(marker_panels,function(z)setdiff(z,map$gene_symbol))
if(any(vapply(marker_panels,length,integer(1))<3L))
  stopg("Too few independent markers after frozen-target exclusion.")

ext_labels <- NULL
if(file.exists(EXTERNAL_LABELS_FILE)) {
  ext_labels <- read.csv(EXTERNAL_LABELS_FILE,stringsAsFactors=FALSE)
  if(!all(c("GSM","barcode","cell_type") %in% names(ext_labels)))
    stopg("External label CSV requires GSM, barcode, cell_type.")
  ext_labels$GSM <- as.character(ext_labels$GSM)
  ext_labels$barcode <- as.character(ext_labels$barcode)
  if(anyDuplicated(paste(ext_labels$GSM,ext_labels$barcode)))
    stopg("External barcode labels have duplicate GSM+barcode pairs.")
  logg("External label CSV found; status=",if(EXTERNAL_LABELS_VERIFIED) "VERIFIED" else "UNVERIFIED")
}
label_one <- function(mat, gene_symbols, barcodes, gsm){
  classes <- names(marker_panels)
  if(!is.null(ext_labels)) {
    ix <- which(ext_labels$GSM==gsm)
    label <- rep("unassigned",length(barcodes))
    if(length(ix)) {
      mm <- match(barcodes,ext_labels$barcode[ix])
      mapped <- !is.na(mm)
      label[mapped] <- tolower(as.character(ext_labels$cell_type[ix[mm[mapped]]]))
      label <- gsub("^microglia$|^microglial$|^macrophage$","myeloid",label)
      label <- gsub("^endothelial cells$|^endothelial cell$","endothelial",label)
      label <- gsub("^astrocytes$","astrocyte",label)
      label <- gsub("^neurons$|^excitatory$|^inhibitory$","neuron",label)
      label[!label %in% classes] <- "unassigned"
    }
    return(list(label=label,source=if(EXTERNAL_LABELS_VERIFIED) "verified_external_annotations" else
                                  "unverified_external_annotations",scores=NULL))
  }
  # Fast sparse marker log(CPM+1) classification, no target genes used.
  lib <- Matrix::colSums(mat)
  score <- matrix(-Inf,nrow=ncol(mat),ncol=length(classes),
                  dimnames=list(NULL,classes))
  detect <- matrix(0L,nrow=ncol(mat),ncol=length(classes))
  for(k in seq_along(classes)){
    ids <- which(gene_symbols %in% marker_panels[[classes[k]]])
    if(length(ids)<3L) next
    mm <- mat[ids,,drop=FALSE]
    norm <- mm %*% Matrix::Diagonal(x=1e4/pmax(lib,1))
    score[,k] <- Matrix::colMeans(log1p(norm))
    detect[,k] <- Matrix::colSums(mm>0)
  }
  winner <- max.col(score,ties.method="first")
  best <- score[cbind(seq_len(nrow(score)),winner)]
  sec <- apply(score,1L,function(z)sort(z,decreasing=TRUE)[2])
  hit <- detect[cbind(seq_len(nrow(score)),winner)]
  label <- classes[winner]
  is_eligible <- is.finite(best) & is.finite(sec) & hit>=2L &
    best>=0.20 & (best-sec)>=0.10
  label[!is_eligible] <- "unassigned"
  list(label=label,source="marker_inferred_exploratory",scores=score)
}

validate_scalar_path <- function(path,kind) {
  if(length(path)!=1L || is.na(path) || !is.character(path) || !nzchar(path))
    stopg("Invalid ",kind," path before 10x read: expected one nonempty character filepath; ",
          "received length=",length(path)," names=",paste(names(path),collapse="|"),
          ". Check get_sample_paths() key preservation.")
  path <- unname(path)
  if(!file.exists(path)) stopg("Missing ",kind," file: ",path)
  if(!valid_gzip_file(path,if(kind=="matrix") "matrix" else if(kind=="features") "features" else "barcodes"))
    stopg("Invalid/incomplete ",kind," gzip file: ",path)
  path
}
read_tsv <- function(path,kind="tsv") {
  path <- validate_scalar_path(path,kind)
  cc <- if(grepl("\\.gz$",path,ignore.case=TRUE)) gzfile(path,"rt") else file(path,"rt")
  on.exit(close(cc))
  utils::read.delim(cc,header=FALSE,sep="\t",quote="",comment.char="",
                    stringsAsFactors=FALSE,check.names=FALSE)
}
read_mtx <- function(path) {
  path <- validate_scalar_path(path,"matrix")
  cc <- if(grepl("\\.gz$",path,ignore.case=TRUE)) gzfile(path,"rt") else file(path,"rt")
  on.exit(close(cc))
  Matrix::readMM(cc)
}
PB_CKPT <- file.path(DIRS["pseudobulk"],"per_GSM_checkpoints")
dir.create(PB_CKPT,recursive=TRUE,showWarnings=FALSE)
# An annotation/quality-control change must invalidate earlier donor checkpoints.
annotation_signature <- if(is.null(ext_labels)) {
  paste0("marker_v1.0|",paste(vapply(marker_panels,paste,character(1),collapse=","),collapse=";"),
         "|",MIN_GENES_PER_NUCLEUS,"|",MIN_UMI_PER_NUCLEUS,"|",MAX_MT_PERCENT)
} else {
  paste0("external_",as.character(tools::md5sum(EXTERNAL_LABELS_FILE)),
         "|verified=",isTRUE(EXTERNAL_LABELS_VERIFIED),
         "|",MIN_GENES_PER_NUCLEUS,"|",MIN_UMI_PER_NUCLEUS,"|",MAX_MT_PERCENT)
}
process_one <- function(row){
  gsm <- as.character(row$GSM)
  ck <- file.path(PB_CKPT,paste0(gsm,"_pseudobulk_v1_0_3.rds"))
  if(file.exists(ck)) {
    z <- tryCatch(readRDS(ck),error=function(e)NULL)
    if(is.list(z) && identical(z$checkpoint_version,"5.4.3_v1_0_3") &&
       identical(z$annotation_signature,annotation_signature) &&
       identical(z$GSM,gsm) && is.matrix(z$counts)) {
      logg("Reused donor pseudobulk checkpoint: ",gsm)
      return(z)
    }
  }
  fs <- get_sample_paths(row)
  if(!identical(names(fs),c("matrix","features","barcodes")))
    stopg("10x path-key mismatch for ",gsm,": ",paste(names(fs),collapse="|"))
  logg("Validated 10x file paths for ",gsm,
       " | matrix=",basename(fs[["matrix"]]),
       " | features=",basename(fs[["features"]]),
       " | barcodes=",basename(fs[["barcodes"]]))
  logg("Reading 10x matrix for ",gsm)
  mat <- read_mtx(fs[["matrix"]])
  features <- read_tsv(fs[["features"]],"features")
  bars <- read_tsv(fs[["barcodes"]],"barcodes")
  if(nrow(mat)!=nrow(features) || ncol(mat)!=nrow(bars))
    stopg("10x feature/barcode/count dimensions mismatch: ",gsm)
  symbols <- as.character(if(ncol(features)>=2L) features[[2]] else features[[1]])
  symbols <- trimws(symbols)
  if(ncol(features)>=3L) {
    isgene <- grepl("Gene Expression",as.character(features[[3]]),ignore.case=TRUE)
    mat <- mat[isgene,,drop=FALSE]
    symbols <- symbols[isgene]
  }
  if(sum(symbols %in% unlist(marker_panels))<20L)
    stopg("Marker features not found in ",gsm,"; inspect feature ID convention before proceeding.")
  barcodes <- as.character(bars[[1]])
  lib <- Matrix::colSums(mat)
  nfeat <- Matrix::colSums(mat>0)
  mt <- grepl("^MT-",symbols)
  fracmt <- if(any(mt)) 100*Matrix::colSums(mat[mt,,drop=FALSE])/pmax(lib,1) else rep(NA_real_,length(lib))
  pass <- lib>=MIN_UMI_PER_NUCLEUS & nfeat>=MIN_GENES_PER_NUCLEUS
  if(any(mt)) pass <- pass & (fracmt<=MAX_MT_PERCENT)
  mat <- mat[,pass,drop=FALSE]
  barcodes <- barcodes[pass]
  if(ncol(mat)<100L) stopg("Too few nuclei after QC: ",gsm,", n=",ncol(mat))
  lbl <- label_one(mat,symbols,barcodes,gsm)
  label <- lbl$label
  keep_types <- names(marker_panels)
  cts <- intersect(keep_types,unique(label))
  if(!length(cts)) stopg("No reliably labeled cell classes in ",gsm)
  pb <- matrix(0,nrow=nrow(mat),ncol=length(cts),dimnames=list(NULL,cts))
  for(i in seq_along(cts))pb[,i] <- Matrix::rowSums(mat[,label==cts[i],drop=FALSE])
  # Collapse non-unique symbols after pseudobulk, NOT by densifying the snRNA matrix.
  valid <- !is.na(symbols) & nzchar(symbols)
  pb <- rowsum(pb[valid,,drop=FALSE],group=symbols[valid],reorder=TRUE)
  counts_per_ct <- vapply(cts,function(x)sum(label==x),integer(1))
  qc <- data.frame(GSM=gsm,diagnosis=as.character(row$diagnosis),
                   nuclei_before=nrow(bars),
                   nuclei_after_QC=ncol(mat),
                   nuclei_assigned=sum(label!="unassigned"),
                   marker_label_source=lbl$source,
                   cell_type=cts,n_nuclei=as.integer(counts_per_ct),
                   stringsAsFactors=FALSE)
  z <- list(checkpoint_version="5.4.3_v1_0_3",GSM=gsm,
            annotation_signature=annotation_signature,
            diagnosis=as.character(row$diagnosis),counts=pb,qc=qc,
            annotation_source=lbl$source)
  saveRDS(z,ck,compress="gzip")
  logg("Saved ",gsm," donor checkpoint: QC nuclei=",ncol(mat),
       "; assigned=",sum(label!="unassigned"),"; endothelial=",
       sum(label=="endothelial"))
  z
}

pbs <- vector("list",nrow(meta))
for(i in seq_len(nrow(meta))) {
  logg("GSE157827 donor ",i,"/",nrow(meta),": ",meta$GSM[i])
  pbs[[i]] <- process_one(meta[i,,drop=FALSE])
  if(i%%3L==0L || i==nrow(meta)) {
    logg("Checkpoint progress ",i,"/",nrow(meta))
    invisible(gc())
  }
}
names(pbs) <- meta$GSM
qctab <- do.call(rbind,lapply(pbs,`[[`,"qc"))
writef(qctab,file.path(DIRS["pseudobulk"],"01_GSE157827_NUCLEI_AND_CELLTYPE_QC.csv"))
writef(data.frame(cohort="GSE157827",
                  cell_type_annotation_source=paste(unique(qctab$marker_label_source),collapse=";"),
                  independently_verified=isTRUE(EXTERNAL_LABELS_VERIFIED) && !is.null(ext_labels),
                  limitation=if(isTRUE(EXTERNAL_LABELS_VERIFIED) && !is.null(ext_labels))
                    "External annotation independently verified; check donor-label provenance"
                    else "Marker-based candidate cell types are provisional; do not claim definitive cell-type replication",
                  stringsAsFactors=FALSE),
       file.path(DIRS["pseudobulk"],"00_CELLTYPE_ANNOTATION_PROVENANCE.csv"))
writef(as.data.frame(table(qctab$diagnosis,qctab$cell_type),stringsAsFactors=FALSE),
       file.path(DIRS["pseudobulk"],"02_GSE157827_CELLCLASS_COUNT_AUDIT.csv"))

# 6. Construct donor pseudobulk count matrix and run edgeR QL, no nuclei pseudoreplication.
# Even if a cell class is eligible, it remains exploratory until label-source audit.
allcelltypes <- c("astrocyte","myeloid","endothelial","neuron")
map_target <- map[,c("gene_symbol","module","entrez_id"),drop=FALSE]
fit_pseudobulk <- function(pbs, cohort, eligible_types=allcelltypes,
                           min_cells=MIN_NUCLEI_PER_DONOR_CELLTYPE) {
  allres <- list(); aud <- list(); ct_count <- 0L
  for(ct in eligible_types) {
    items <- lapply(pbs,function(z){
      if(!ct %in% colnames(z$counts)) return(NULL)
      q <- z$qc[z$qc$cell_type==ct,,drop=FALSE]
      if(nrow(q)!=1L || q$n_nuclei<min_cells) return(NULL)
      list(donor_id=z$GSM,diagnosis=z$diagnosis,
           gene=rownames(z$counts),counts=as.numeric(z$counts[,ct]),
           n_nuclei=q$n_nuclei,annotation_source=z$annotation_source)
    })
    items <- Filter(Negate(is.null),items)
    n_ad <- sum(vapply(items,function(z)z$diagnosis=="AD",logical(1)))
    n_ctrl <- sum(vapply(items,function(z)z$diagnosis=="Control",logical(1)))
    if(n_ad<MIN_DONORS_PER_DIAGNOSIS || n_ctrl<MIN_DONORS_PER_DIAGNOSIS) {
      aud[[length(aud)+1L]] <- data.frame(cohort=cohort,cell_type=ct,
        status="INELIGIBLE_TOO_FEW_DONORS",n_AD=n_ad,n_Control=n_ctrl,
        genes_tested=NA_integer_,note="Donors, not nuclei, are replicates")
      logg(cohort," ",ct," not eligible: AD=",n_ad,", Control=",n_ctrl)
      next
    }
    gene_ids <- sort(unique(unlist(lapply(items,`[[`,"gene"),use.names=FALSE)))
    x <- matrix(0,nrow=length(gene_ids),ncol=length(items),
                dimnames=list(gene_ids,rep("",length(items))))
    # Explicit column assignment avoids copying thousands of dense snRNA columns.
    colnames(x) <- vapply(items,function(z)z$donor_id,character(1))
    for(j in seq_along(items)){
      ix <- match(items[[j]]$gene,gene_ids)
      x[ix,j] <- items[[j]]$counts
    }
    mm <- data.frame(donor_id=colnames(x),
      diagnosis=factor(vapply(items,function(z)z$diagnosis,character(1)),
                       levels=c("Control","AD")),
      n_nuclei=vapply(items,function(z)z$n_nuclei,numeric(1)),
      annotation_source=vapply(items,function(z)z$annotation_source,character(1)),
      stringsAsFactors=FALSE)
    if(anyDuplicated(mm$donor_id)) stopg("Duplicate donors in ",cohort," ",ct)
    if(any(x!=round(x)) || any(x<0)) stopg("Non-integer or negative pseudobulk counts.")
    ds <- model.matrix(~diagnosis,mm)
    if(qr(ds)$rank!=ncol(ds)) stopg("Rank deficient ",cohort," ",ct)
    y <- edgeR::DGEList(counts=x)
    keep <- edgeR::filterByExpr(y,design=ds)
    if(sum(keep)<500L) {
      aud[[length(aud)+1L]] <- data.frame(cohort=cohort,cell_type=ct,
        status="INELIGIBLE_LOW_EXPRESSION",n_AD=n_ad,n_Control=n_ctrl,
        genes_tested=sum(keep),note="Too few genes with sufficient counts")
      next
    }
    y <- edgeR::calcNormFactors(y[keep,,keep.lib.sizes=FALSE])
    fit <- tryCatch({
      y <- edgeR::estimateDisp(y,ds,robust=TRUE)
      edgeR::glmQLFit(y,ds,robust=TRUE)
    },error=function(e)e)
    if(inherits(fit,"error")) {
      aud[[length(aud)+1L]] <- data.frame(cohort=cohort,cell_type=ct,
        status="MODEL_FAILED",n_AD=n_ad,n_Control=n_ctrl,
        genes_tested=sum(keep),note=conditionMessage(fit))
      next
    }
    tt <- edgeR::topTags(edgeR::glmQLFTest(fit,coef="diagnosisAD"),
                         n=Inf,sort.by="none")$table
    tt$gene_symbol <- rownames(tt)
    t <- merge(map_target,as.data.frame(tt),by="gene_symbol",all.x=TRUE,sort=FALSE)
    t$cohort <- cohort; t$cell_type <- ct
    t$n_AD <- n_ad;t$n_Control <- n_ctrl
    t$annotation_source <- paste(unique(mm$annotation_source),collapse=";")
    t$FDR_within_celltype_genomewide <- t$FDR
    t$BH_within_59genes_celltype <- NA_real_
    ok <- is.finite(t$PValue)
    t$BH_within_59genes_celltype[ok] <- p.adjust(t$PValue[ok],method="BH")
    allres[[length(allres)+1L]] <- t
    aud[[length(aud)+1L]] <- data.frame(cohort=cohort,cell_type=ct,
      status="MODEL_COMPLETED",n_AD=n_ad,n_Control=n_ctrl,
      genes_tested=nrow(tt),note=paste("Donor-level QL, marker source:",
                                      paste(unique(mm$annotation_source),collapse=";")))
    ct_count <- ct_count+1L
    writef(t,file.path(DIRS[if(cohort=="GSE157827")"gse157" else "gse138"],
               paste0(cohort,"_",toupper(ct),"_FROZEN_59GENE_EFFECTS.csv")))
    logg(cohort," ",ct," QL completed; donors=",nrow(mm),
         " genes tested=",nrow(tt))
  }
  aa <- if(length(aud)) do.call(rbind,aud) else data.frame()
  out <- if(length(allres)) do.call(rbind,allres) else data.frame()
  if(nrow(out)){
    out$BH_global_59gene_by_celltype <- NA_real_
    ix <- is.finite(out$PValue)
    out$BH_global_59gene_by_celltype[ix] <- p.adjust(out$PValue[ix],method="BH")
  }
  list(results=out,audit=aa)
}

res157 <- fit_pseudobulk(pbs,"GSE157827")
writef(res157$audit,file.path(DIRS["gse157"],"01_MODEL_ELIGIBILITY_AND_DONOR_COUNTS.csv"))
if(nrow(res157$results))
  writef(res157$results,file.path(DIRS["gse157"],"02_ALL_FROZEN_59GENE_AD_EFFECTS.csv"))

# 7. GSE138852 — accept ONLY an independently donor-demultiplexed object.
# Expected RDS: list(counts = geneSymbol x donor-celltype column matrix,
#                    samples = data.frame(sample_id,donor_id,diagnosis,cell_type,n_nuclei))
# No raw-file automatic processing: 2 donors / 10x run need source-provenance mapping.
res138 <- list(results=data.frame(),audit=data.frame())
if(file.exists(GSE138852_PSEUDOBULK)) {
  z <- readRDS(GSE138852_PSEUDOBULK)
  req <- c("counts","samples","donor_demultiplex_provenance")
  if(!all(req %in% names(z)))
    stopg("GSE138852 RDS lacks explicit donor-demultiplex provenance, counts or samples.")
  if(!is.character(z$donor_demultiplex_provenance) ||
     !nzchar(z$donor_demultiplex_provenance[1]))
    stopg("GSE138852 source-demultiplex provenance empty. Reject pooled-run donor guessing.")
  mat <- as.matrix(z$counts); mm <- as.data.frame(z$samples)
  if(!all(c("sample_id","donor_id","diagnosis","cell_type","n_nuclei") %in% names(mm)))
    stopg("GSE138852 sample metadata incomplete.")
  mm$sample_id <- as.character(mm$sample_id)
  mm$donor_id <- as.character(mm$donor_id)
  if(anyNA(match(colnames(mat),mm$sample_id)) || anyDuplicated(mm$sample_id))
    stopg("GSE138852 donor-celltype IDs ambiguous.")
  mm <- mm[match(colnames(mat),mm$sample_id),,drop=FALSE]
  if(anyDuplicated(paste(mm$donor_id,mm$cell_type)))
    stopg("GSE138852 has duplicate donor-celltype entries. Aggregate upstream with audit.")
  if(any(tapply(as.character(mm$diagnosis),mm$donor_id,
                function(v)length(unique(v))>1L)))
    stopg("GSE138852 diagnosis conflicts across cells of the same donor.")
  if(any(mat<0) || any(mat!=round(mat)))stopg("GSE138852 requires integer raw counts.")
  # If IDs look like Entrez IDs, re-map to frozen symbols only when strict mapping exists.
  if(all(grepl("^[0-9]+$",rownames(mat)))) {
    if(!requireNamespace("AnnotationDbi",quietly=TRUE) ||
       !requireNamespace("org.Hs.eg.db",quietly=TRUE))
      stopg("GSE138852 Entrez IDs require org.Hs.eg.db / AnnotationDbi mapping.")
    sy <- AnnotationDbi::mapIds(org.Hs.eg.db::org.Hs.eg.db,
       keys=rownames(mat),keytype="ENTREZID",column="SYMBOL",multiVals="first")
    ok <- !is.na(sy) & nzchar(sy)
    mat <- rowsum(mat[ok,,drop=FALSE],group=as.character(sy[ok]),reorder=TRUE)
  }
  # Convert generic donor-celltype columns into per-donor checkpoint objects.
  pseudo138 <- lapply(unique(mm$donor_id),function(d){
    ind <- which(mm$donor_id==d)
    x <- mat[,ind,drop=FALSE]
    colnames(x) <- tolower(as.character(mm$cell_type[ind]))
    if(anyDuplicated(colnames(x)))stopg("Duplicated GSE138852 cell type.")
    list(GSM=d,diagnosis=as.character(mm$diagnosis[ind[1]]),
         counts=x,annotation_source="externally_demultiplexed_needs_provenance_audit",
         qc=data.frame(cell_type=colnames(x),
                       n_nuclei=as.integer(mm$n_nuclei[ind])))
  })
  res138 <- fit_pseudobulk(pseudo138,"GSE138852")
  writef(res138$audit,file.path(DIRS["gse138"],"01_DONOR_RESOLVED_ELIGIBILITY_AUDIT.csv"))
  if(nrow(res138$results))
    writef(res138$results,file.path(DIRS["gse138"],"02_ALL_FROZEN_59GENE_AD_EFFECTS.csv"))
  writeLines(z$donor_demultiplex_provenance,
             file.path(DIRS["gse138"],"00_DONOR_PROVENANCE_AS_SUPPLIED.txt"))
} else {
  writef(data.frame(cohort="GSE138852",status="NOT_TESTED_DONOR_IDENTITY_UNRESOLVED",
    reason="6 pooled 10x runs represent 12 people; a run is NOT a donor",
    required_file=GSE138852_PSEUDOBULK),
    file.path(DIRS["gse138"],"00_GSE138852_DONOR_RESOLUTION_GATE.csv"))
  logg("GSE138852 untested: donor-resolved author/demultiplexed pseudobulk unavailable.")
}

# 8. Evidence integration: 59-gene matched cell-class contrasts only.
# GSE125050 is a frozen sorted-cell baseline; Stage5.4.2.2 supersedes its
# CD38/BST1 interpretive grade, not the raw model estimates.
ref <- base[,c("gene_symbol","module","cell_type","logFC","PValue",
              "FDR_genomewide_within_celltype"),drop=FALSE]
names(ref) <- c("gene_symbol","module","cell_type","reference_logFC",
                "reference_P","reference_genomewide_FDR")
ref$reference_evidence_class <- ifelse(ref$gene_symbol=="CD38" &
  ref$cell_type=="endothelial","OUTLIER_DEPENDENT_EXPLORATORY",
  ifelse(ref$gene_symbol=="BST1" & ref$cell_type=="endothelial",
         "DIRECTION_STABLE_CANDIDATE_ONLY","FROZEN_AD_VS_CONTROL_REFERENCE"))
ref$reference_source <- "GSE125050_sorted_SFG_edgeR_PMI_robust_Stage5.4.2.1"
# Update CD38/BST1 effects to frozen Stage5.4.2.2 fixed-filter estimates;
# keep all other 59-gene estimates from the frozen Stage5.4.2.1 baseline.
ref$reference_59gene_q <- NA_real_
for (k in seq_len(nrow(sens))) {
  kk <- which(ref$gene_symbol==sens$gene_symbol[k] & ref$cell_type=="endothelial")
  if(length(kk)!=1L) stopg("GSE125050 harmonized target alignment failed: ",sens$gene_symbol[k])
  if(!isTRUE(as.logical(sens$filter_pass_predeclared[k])) ||
     !isTRUE(as.logical(sens$tested[k])))
    stopg("Selected GSE125050 fixed-filter target is not an eligible test: ",sens$gene_symbol[k])
  ref$reference_logFC[kk] <- as.numeric(sens$logFC[k])
  ref$reference_P[kk] <- as.numeric(sens$PValue[k])
  ref$reference_genomewide_FDR[kk] <- as.numeric(sens$BH_within_fitted_universe[k])
  ref$reference_59gene_q[kk] <- as.numeric(sens$BH_within_59_frozen[k])
  ref$reference_source[kk] <- "GSE125050_harmonized_primary_filter_Stage5.4.2.2"
}
ref$reference_reliability_note <- ifelse(ref$reference_evidence_class==
 "OUTLIER_DEPENDENT_EXPLORATORY","CD38 driven by donor 11-105; effect collapses on deletion",
 ifelse(ref$reference_evidence_class=="DIRECTION_STABLE_CANDIDATE_ONLY",
        "BST1 direction stable; genomewide FDR not < 0.05",
        "See original Stage5.4.2.1 model/filter QC"))
writef(ref,file.path(DIRS["integrate"],"01_FROZEN_GSE125050_REFERENCE_LEDGER.csv"))

new_all <- list()
for(z in list(res157$results,res138$results))
  if(is.data.frame(z) && nrow(z))new_all[[length(new_all)+1L]] <- z
if(length(new_all)) {
  new <- do.call(rbind,new_all)
  # Exact same broad class and gene, no assumption of region/endpoint equivalence.
  out <- merge(ref,new,by=c("gene_symbol","module","cell_type"),all.x=TRUE,
               sort=FALSE)
  out$direction_match <- ifelse(is.finite(out$reference_logFC) &
                  is.finite(out$logFC),
                  sign(out$reference_logFC)==sign(out$logFC),NA)
  out$new_nominal_P_lt_0p05 <- ifelse(is.finite(out$PValue),out$PValue<0.05,NA)
  out$new_BH_genomewide_lt_0p05 <- ifelse(
    is.finite(out$FDR_within_celltype_genomewide),
    out$FDR_within_celltype_genomewide<0.05,NA)
  out$replication_grade <- "NOT_TESTED_IN_NEW_COHORT"
  tested <- is.finite(out$logFC) & is.finite(out$PValue)
  out$replication_grade[tested] <- "DIRECTIONAL_DISCORDANCE_OR_UNRESOLVED"
  out$replication_grade[tested & out$direction_match] <- "DIRECTION_CONCORDANT_ONLY"
  out$replication_grade[tested & out$direction_match &
        out$new_nominal_P_lt_0p05] <- "NOMINAL_CANDIDATE_CONCORDANCE"
  out$replication_grade[tested & out$direction_match &
        out$new_BH_genomewide_lt_0p05] <- "GENOMEWIDE_CONCORDANCE_EXPLORATORY"
  invalid_ref <- out$reference_evidence_class=="OUTLIER_DEPENDENT_EXPLORATORY" & tested
  out$replication_grade[invalid_ref] <- paste0("CD38_OUTLIER_REFERENCE__",
                                               out$replication_grade[invalid_ref])
  if(!EXTERNAL_LABELS_VERIFIED) {
    use <- out$cohort=="GSE157827" & tested
    use[is.na(use)] <- FALSE
    out$replication_grade[use] <- paste0("PROVISIONAL_CELL_LABELS__",
                                         out$replication_grade[use])
  }
  out$endpoint_warning <- "New AD-vs-Control pseudobulk in PFC/EC, comparator sorted SFG; no equivalence to SEA-AD MTG pathology or LEC-HIP gradient"
  writef(out,file.path(DIRS["integrate"],"02_MATCHED_GENE_CELLTYPE_REPLICATION_LEDGER.csv"))
  rc <- out[tested,,drop=FALSE]
  if(nrow(rc)) {
    combos <- split(rc,interaction(rc$gene_symbol,rc$cell_type,drop=TRUE))
    summary <- do.call(rbind,lapply(combos,function(zz)
      data.frame(gene_symbol=zz$gene_symbol[1],module=zz$module[1],
                 cell_type=zz$cell_type[1],n_new_cohorts_tested=length(unique(zz$cohort)),
                 n_direction_concordant=sum(zz$direction_match,na.rm=TRUE),
                 n_new_nominal_P=sum(zz$new_nominal_P_lt_0p05,na.rm=TRUE),
                 n_new_genomewide_BH=sum(zz$new_BH_genomewide_lt_0p05,na.rm=TRUE),
                 evidence_grade_reference=zz$reference_evidence_class[1],
                 stringsAsFactors=FALSE)))
    writef(summary,file.path(DIRS["integrate"],
                        "03_GENE_BY_CELLTYPE_MULTICOHORT_DIRECTION_SUMMARY.csv"))
  }
  # A descriptive module score, with no invalid comparison of non-equivalent
  # effect sizes or pooling of significant genes across heterogeneous cohorts.
  module <- do.call(rbind,lapply(split(out,
     interaction(out$module,out$cell_type,out$cohort,drop=TRUE)),function(z)
       data.frame(module=z$module[1],cell_type=z$cell_type[1],
                  cohort=if(all(is.na(z$cohort))) "UNAVAILABLE" else z$cohort[which(!is.na(z$cohort))[1]],
                  n_matched_tested=sum(is.finite(z$logFC)),
                  n_direction_match=sum(z$direction_match,na.rm=TRUE),
                  n_new_BH_lt0p05=sum(z$new_BH_genomewide_lt_0p05,na.rm=TRUE),
                  note="Descriptive; not a module-wide enrichment test",
                  stringsAsFactors=FALSE)))
  writef(module,file.path(DIRS["integrate"],"04_MODULE_DESCRIPTIVE_REPLICATION_AUDIT.csv"))
} else {
  out <- ref
  writef(data.frame(status="NO_ELIGIBLE_NEW_COHORT_MODELS",
    reason="No new pseudobulk cell type passed donor and annotation/model gates"),
    file.path(DIRS["integrate"],"02_NO_NEW_REPLICATION_CLAIMS.csv"))
}

# 9. SEA-AD pathologies are not statistically interchangeable with AD-control.
# Store context provenance without fabricating matching estimates.
result4_context <- data.frame(
  source="Result4 SEA-AD, frozen",subject="59-gene NAD-related modules",
  endpoint="Donor-level pathology associations / LEC-minus-HIP gradients",
  integration="Contextual triangulation only; NEVER direct AD-vs-Control replication",
  input_map=MAP_FILE,stringsAsFactors=FALSE)
writef(result4_context,file.path(DIRS["integrate"],
                              "05_RESULT4_SEAAD_ENDPOINT_BOUNDARY.csv"))

# 10. Figures: new cohort gene x celltype effect heatmap and concordance diagram.
if(requireNamespace("ggplot2",quietly=TRUE) && exists("new") && nrow(new)) {
  gg <- asNamespace("ggplot2")
  q <- new[is.finite(new$logFC),,drop=FALSE]
  if(nrow(q)) {
    q$gene_symbol <- factor(q$gene_symbol,levels=rev(unique(map$gene_symbol)))
    p <- ggplot2::ggplot(q,ggplot2::aes(x=cell_type,y=gene_symbol,fill=logFC))+
      ggplot2::geom_tile(color="white",linewidth=.15)+
      ggplot2::facet_grid(module~cohort,scales="free_y",space="free_y")+
      ggplot2::scale_fill_gradient2(low="#386A9A",mid="white",high="#B55252",midpoint=0)+
      ggplot2::labs(x=NULL,y=NULL,fill="AD log2FC")+
      ggplot2::theme_minimal(base_size=9)+
      ggplot2::theme(panel.grid=ggplot2::element_blank(),
                     axis.text.y=ggplot2::element_text(size=6))
    ggplot2::ggsave(file.path(DIRS["figures"],"01_NEW_AD_COHORT_59GENE_HEATMAP.pdf"),p,
                    width=11,height=14,limitsize=FALSE)
    ggplot2::ggsave(file.path(DIRS["figures"],"01_NEW_AD_COHORT_59GENE_HEATMAP_300dpi.png"),p,
                    width=11,height=14,dpi=300,limitsize=FALSE)
  }
}

# 11. Execution record and scientific caution.
report <- c(
 "Stage 5.4.3 v1.0.3 — Independent AD Cohort Replication and Evidence Integration",
 paste("Completed:",format(Sys.time(),"%Y-%m-%d %H:%M:%S")),
 "Primary new cohort: GSE157827, 21 PFC donors (12 AD; 9 Control).",
 paste("Cell-type annotation:",if(!is.null(ext_labels))
       if(EXTERNAL_LABELS_VERIFIED) "Externally verified" else "Externally provided, unverified"
       else "Marker-inferred; exploratory, not author validated"),
 paste("GSE157827 eligible modeled cell types:",
       if(nrow(res157$audit))paste(res157$audit$cell_type[res157$audit$status=="MODEL_COMPLETED"],collapse=",") else "none"),
 paste("GSE138852:",if(file.exists(GSE138852_PSEUDOBULK))
       "Donor resolved input was inspected" else "NOT TESTED; original multiplexed run != unique donor"),
 "GSE125050: frozen effect reference; CD38 endothelial is outlier-dependent.",
 "GSE125050 BST1 endothelial: candidate-direction stability, not genomewide FDR support.",
 "SEA-AD: frozen pathology-associated evidence is contextual only, not AD/Control replication.",
 "All new tests use unique donors, not single nuclei as independent observations.",
 "Model p values conditional on expressed genes. Candidate BH and genomewide BH labeled separately.",
 "DO NOT CLAIM REPLICATION if marker-only cell annotations have not been independently verified.",
 "No pooled effect-size meta-analysis across unlike assays, brain regions or endpoints.",
 "No result is evidence of NAD+ abundance, NAD+ enzyme activity or post-trauma AD causality."
)
writeLines(report,file.path(DIRS["reports"],"STAGE5_4_3_SCIENTIFIC_REPORT.txt"))
capture.output(sessionInfo(),file=file.path(DIRS["logs"],"SESSION_INFO.txt"))
logg("Stage 5.4.3 v1.0.3 finished. Output: ",OUT)
