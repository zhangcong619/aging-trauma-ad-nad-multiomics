###############################################################################
# HILIC_HIP_POS_STAGE_C3_TARGETED_RAW_EIC_VALIDATION_v1.0.1.R
#
# Purpose:
#   Targeted MS1 extracted-ion chromatogram (EIC) review for the C2 candidates
#   and 11 shared genotype-by-age interaction features.
#
# IMPORTANT SOURCE LIMITATION:
#   The supplied 36-file scan-header audit found n_MS2 = 0 in every mzXML file.
#   Therefore this script performs MS1 raw chromatogram validation only.
#   It cannot perform MS/MS spectral confirmation. No MS2 is fabricated or
#   inferred from MS1 data.
#
# Runtime strategy:
#   - No XCMS peak detection, grouping, alignment, gap filling, or differential
#     modelling.
#   - Each mzXML is opened once.
#   - Only scans within target RT windows are decoded.
#   - One checkpoint is saved per raw file. Re-source to resume.
#   - Default targets are a bounded panel (C2 leads + 11 interactions).
###############################################################################

options(stringsAsFactors = FALSE)
suppressPackageStartupMessages({
  library(data.table)
  library(mzR)
})

# ------------------------------ USER SETTINGS -------------------------------
REPAIR_ROOT <- paste0(
  "@AD8_ROOT@/Result2_AD_Global_Metabolic_Remodeling/",
  "Stage1_3_2_2_1_Raw_MS_Processing_and_NAD_Targeted_Recovery_v1_2_3_ADMODEL_REPAIR"
)
MAPPING_FILE <- file.path(
  REPAIR_ROOT, "15_HILIC_HIP_POS_READINESS_AUDIT_v1_0_1",
  "HILIC_HIP_FILE_TO_WORKBOOK_MAPPING_v1_0_1.csv"
)
SCAN_AUDIT_SUMMARY <- file.path(
  REPAIR_ROOT, "16_HILIC_HIP_POS_SCAN_HEADER_AUDIT_v1_0",
  "SCAN_HEADER_FILE_SUMMARY.csv"
)
OUT_DIR <- file.path(REPAIR_ROOT, "19_HILIC_HIP_POS_STAGE_C3_TARGETED_EIC_v1_0")
CHECKPOINT_DIR <- file.path(OUT_DIR, "00_CHECKPOINTS")
EIC_DIR <- file.path(OUT_DIR, "01_EIC_TRACES")
PLOT_DIR <- file.path(OUT_DIR, "02_EIC_PLOTS")
LOG_DIR <- file.path(OUT_DIR, "03_LOGS")

# Use a narrow RT window to avoid full-file peak-array extraction.
RT_HALF_WINDOW_SEC <- 15
MZ_TOLERANCE_PPM <- 5
# If peaks fall just outside a feature's group RT, this can be increased to 20.
# Do not change unless the initial EICs indicate a justified RT offset.
MAX_FILES_PER_RUN <- Inf  # set e.g. 4 for a short pilot; resume by sourcing again
STOP_ON_FIRST_FILE_ERROR <- TRUE

dir.create(CHECKPOINT_DIR, recursive=TRUE, showWarnings=FALSE)
dir.create(EIC_DIR, recursive=TRUE, showWarnings=FALSE)
dir.create(PLOT_DIR, recursive=TRUE, showWarnings=FALSE)
dir.create(LOG_DIR, recursive=TRUE, showWarnings=FALSE)
LOG_FILE <- file.path(LOG_DIR, "STAGE_C3_TARGETED_EIC_RUN_LOG.txt")

log_msg <- function(...) {
  s <- paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " | ",
              paste(..., collapse=""))
  cat(s, "\n")
  cat(s, "\n", file=LOG_FILE, append=TRUE)
}
safe_name <- function(x) gsub("[^A-Za-z0-9_-]+", "_", x)

# --------------------------- TARGET PANEL ------------------------------------
# m/z and RT are taken from the supplied C2 feature tables.
# These are feature-centroid coordinates, not confirmed compound identities.
targets <- data.table(
  feature_id = c(
    "FT04261",
    "FT11231","FT11075","FT11480","FT11333",
    "FT07498","FT09721","FT01631","FT01632",
    "FT02735","FT06007","FT08411","FT11186","FT11574",
    "FT11579","FT11721","FT11726","FT11889","FT12044","FT12198"
  ),
  mz = c(
    209.091139,
    538.517706,520.506879,566.547740,548.537881,
    305.246051,411.248841,123.054935,123.054911,
    160.132536,258.241541,345.093161,533.338643,577.364741,
    577.866396,599.377891,599.879515,621.892385,643.403807,665.416516
  ),
  rt_sec = c(
    770.308,
    70.37635,70.32570,70.12800,70.12810,
    70.11590,73.43775,453.072,117.646,
    87.0657,228.834,714.406,610.333,651.927,651.7435,672.477,672.509,693.854,715.078,737.823
  ),
  target_group = c(
    "Kynurenine_candidate",
    "Ceramide_parent_candidate","Ceramide_dehydration_candidate",
    "Ceramide_parent_candidate","Ceramide_dehydration_candidate",
    "FFA_ambiguous_candidate","LPA_candidate","NAM_candidate","NAM_candidate",
    "Age_interaction","Age_interaction","Age_interaction","Age_interaction",
    "Age_interaction","Age_interaction","Age_interaction","Age_interaction",
    "Age_interaction","Age_interaction","Age_interaction"
  ),
  note = c(
    "C2 kynurenine-like exact-mass candidate; AD age effect exploratory",
    "Possible Cer d18:1/16:0 [M+H]+",
    "Possible dehydration-related ion; verify coelution with FT11231",
    "Possible Cer d18:1/18:0 [M+H]+; weaker mass match",
    "Possible dehydration-related ion; verify coelution with FT11480",
    "Ambiguous oleate [M+Na]+ versus arachidonate [M+H]+",
    "Exploratory LPA 16:0 mass candidate",
    "NAM [M+H]+ candidate; not significant in primary contrasts",
    "NAM [M+H]+ candidate; not significant in primary contrasts",
    "Interaction feature; no C2 targeted-library match",
    "Interaction feature; no C2 targeted-library match",
    "Interaction feature; no C2 targeted-library match",
    "Interaction feature; no C2 targeted-library match",
    "Interaction feature; possible z=2 isotope-like pair with FT11579",
    "Interaction feature; possible z=2 isotope-like pair with FT11574",
    "Interaction feature; possible z=2 isotope-like pair with FT11726",
    "Interaction feature; possible z=2 isotope-like pair with FT11721",
    "Interaction feature; no C2 targeted-library match",
    "Interaction feature; no C2 targeted-library match",
    "Interaction feature; no C2 targeted-library match"
  )
)
# RT/mz values for the 11 interaction candidates are carried forward from
# the frozen C1 candidate table. They are feature-centroid coordinates.
C1_INTERACTION_FILE <- file.path(
  REPAIR_ROOT, "19_HILIC_HIP_POS_STAGE_C3_TARGETED_EIC_v1_0",
  "INPUT_11_SHARED_INTERACTION_FEATURES.csv"
)
if (file.exists(C1_INTERACTION_FILE)) {
  c1i <- fread(C1_INTERACTION_FILE)
  ix <- match(targets$feature_id, c1i$feature_id)
  take <- !is.na(ix)
  targets$rt_sec[take] <- c1i$rtmed[ix[take]]
  targets$mz[take] <- c1i$mzmed[ix[take]]
}
# Known RTs are required for EIC extraction. The user can place the C1 table
# at INPUT_11_SHARED_INTERACTION_FEATURES.csv to populate all remaining RTs.
targets <- targets[is.finite(rt_sec) & rt_sec > 0 & is.finite(mz) & mz > 0]
fwrite(targets, file.path(OUT_DIR, "TARGET_PANEL_USED.csv"))

# --------------------------- INPUT VALIDATION --------------------------------
if (!file.exists(MAPPING_FILE)) {
  stop("Mapping file not found: ", MAPPING_FILE,
       "\nSet REPAIR_ROOT/MAPPING_FILE to the actual local paths.")
}
mapping <- fread(MAPPING_FILE)
required <- c("file_path","file_name","sample_code","sample_type_workbook",
              "genotype","age_months","sex","final_polarity")
miss <- setdiff(required, names(mapping))
if (length(miss)) stop("Mapping file missing columns: ", paste(miss,collapse=","))
mapping <- mapping[final_polarity=="positive" & sample_type_workbook %in%
                      c("Biological","QC")]
mapping[, file_exists_now := file.exists(file_path)]
if (nrow(mapping) != 36L) {
  stop("Expected 36 mapped positive-mode files; found ", nrow(mapping),
       ". No raw file was opened.")
}
if (any(!mapping$file_exists_now)) {
  fwrite(mapping[!file_exists_now], file.path(OUT_DIR,"MISSING_RAW_FILES.csv"))
  stop(sum(!mapping$file_exists_now),
       " mapped raw mzXML files are missing. No raw file was opened.")
}
if (nrow(targets)==0L) stop("No target with a valid m/z and RT remains.")

# The existing scan-header audit documented zero MS2 scans in all 36 files.
# Read and independently confirm this summary before starting.
if (file.exists(SCAN_AUDIT_SUMMARY)) {
  scan_sum <- fread(SCAN_AUDIT_SUMMARY)
  if (!("n_ms2" %in% names(scan_sum))) stop("Scan audit summary lacks n_ms2.")
  if (nrow(scan_sum) != 36L || any(scan_sum$n_ms2 > 0, na.rm=TRUE)) {
    stop("The stored scan audit is not the expected 36-file MS1-only audit. ",
         "Review it before proceeding.")
  }
  log_msg("Confirmed existing scan-header audit: 36 files; total MS2 scans=",
          sum(scan_sum$n_ms2,na.rm=TRUE))
} else {
  log_msg("WARNING: scan-header summary not found. Existing project record ",
          "states 36 files had zero MS2 scans; this script will not claim MS/MS.")
}

# --------------------------- CORE EXTRACTION ---------------------------------
extract_one_file <- function(map_row) {
  file <- as.character(map_row$file_path[[1]])
  stem <- tools::file_path_sans_ext(basename(file))
  checkpoint <- file.path(CHECKPOINT_DIR,paste0(safe_name(stem),"_DONE.rds"))
  out_csv <- file.path(EIC_DIR,paste0(safe_name(stem),"__TARGETED_EIC.csv"))

  # Reuse only a fully written output whose raw-file fingerprint is unchanged.
  if (isTRUE(file.exists(checkpoint)) && isTRUE(file.exists(out_csv))) {
    old <- tryCatch(readRDS(checkpoint),error=function(e) NULL)
    fi <- file.info(file)
    if (!is.null(old) && isTRUE(is.finite(old$size)) &&
        isTRUE(is.finite(old$mtime)) &&
        identical(as.numeric(old$size),as.numeric(fi$size)) &&
        identical(as.numeric(old$mtime),as.numeric(fi$mtime))) {
      log_msg("SKIP unchanged completed file: ",basename(file))
      return(list(status="SKIPPED",file=basename(file),
                  n_scans=old$n_scans,n_points=old$n_points))
    }
  }

  current_stage <- "OPEN_MZXML"
  current_scan <- NA_integer_
  completed_ok <- FALSE
  on.exit({
    if (!completed_ok) {
      log_msg("ABORT CONTEXT | file=",basename(file),
              " | stage=",current_stage,
              " | scan=",ifelse(is.na(current_scan),"NA",as.character(current_scan)))
    }
  },add=TRUE)
  log_msg("OPEN ",basename(file)," | sample=",as.character(map_row$sample_code[[1]]))
  t0 <- Sys.time()

  ms <- tryCatch(
    mzR::openMSfile(file, backend="pwiz"),
    error=function(e) stop("OPEN_MZXML failed: ",conditionMessage(e))
  )
  on.exit(try(mzR::close(ms),silent=TRUE),add=TRUE)

  current_stage <- "READ_SCAN_HEADER"
  hdr0 <- tryCatch(
    mzR::header(ms),
    error=function(e) stop("READ_SCAN_HEADER failed: ",conditionMessage(e))
  )
  hdr <- as.data.table(hdr0)
  rm(hdr0)

  if (!all(c("msLevel","retentionTime") %in% names(hdr))) {
    stop("READ_SCAN_HEADER: required fields msLevel/retentionTime are absent.")
  }

  current_stage <- "NORMALIZE_SCAN_HEADER"
  hdr[, scan_index := seq_len(.N)]
  hdr[, rt_sec := suppressWarnings(as.numeric(retentionTime))]
  hdr[, ms_level_num := suppressWarnings(as.numeric(as.character(msLevel)))]

  # Explicitly remove missing/non-finite header values before any logical
  # subsetting. This prevents NA from entering a later if()/i condition.
  ms1_idx <- which(
    !is.na(hdr$ms_level_num) &
      hdr$ms_level_num == 1 &
      is.finite(hdr$rt_sec)
  )
  if (length(ms1_idx) == 0L) {
    stop("NORMALIZE_SCAN_HEADER: no finite MS1 scan retention times.")
  }
  ms1 <- hdr[ms1_idx]

  current_stage <- "BUILD_TARGET_SCAN_MAP"
  scan_target_list <- vector("list",nrow(targets))
  for (j in seq_len(nrow(targets))) {
    target_rt <- suppressWarnings(as.numeric(targets$rt_sec[j]))
    if (!is.finite(target_rt)) next
    idx <- which(
      is.finite(ms1$rt_sec) &
        abs(ms1$rt_sec-target_rt) <= RT_HALF_WINDOW_SEC
    )
    if (length(idx)) {
      scan_target_list[[j]] <- data.table(
        scan_index=ms1$scan_index[idx],
        rt_sec=ms1$rt_sec[idx],
        feature_id=as.character(targets$feature_id[j])
      )
    }
  }
  st <- rbindlist(scan_target_list,use.names=TRUE,fill=TRUE)

  if (nrow(st) == 0L) {
    log_msg("No MS1 scans intersect target RT windows in ",basename(file))
    completed_ok <- TRUE
    return(list(status="NO_TARGET_RT_SCANS",file=basename(file),
                n_scans=0L,n_points=0L))
  }

  scan_idx <- sort(unique(as.integer(st$scan_index)))
  active <- split(as.character(st$feature_id),as.character(st$scan_index))
  eic_rows <- vector("list",length(scan_idx))

  current_stage <- "TARGETED_PEAK_ARRAY_EXTRACTION"
  for (k in seq_along(scan_idx)) {
    si <- scan_idx[[k]]
    current_scan <- as.integer(si)
    feat_ids <- active[[as.character(si)]]

    if (is.null(feat_ids) || length(feat_ids) == 0L) next
    feat_ids <- unique(as.character(feat_ids))

    # mzR::peaks() normally returns a list of two-column matrices.
    # Normalize defensively because some builds may return a matrix directly.
    pk_obj <- tryCatch(
      mzR::peaks(ms,scans=as.integer(si)),
      error=function(e) {
        stop("mzR::peaks failed at scan ",si,": ",conditionMessage(e))
      }
    )

    if (is.null(pk_obj) || length(pk_obj) == 0L) next

    if (is.list(pk_obj) && !is.data.frame(pk_obj)) {
      if (length(pk_obj) == 0L) next
      pk <- pk_obj[[1L]]
    } else {
      pk <- pk_obj
    }
    rm(pk_obj)

    if (is.null(pk) || length(pk) == 0L) next

    pk_mat <- tryCatch(
      as.matrix(pk),
      error=function(e) stop("Could not convert peaks at scan ",si,
                             " to matrix: ",conditionMessage(e))
    )
    if (length(dim(pk_mat)) != 2L || ncol(pk_mat) < 2L) {
      stop("Unexpected peak-array shape at scan ",si,
           "; expected a two-column m/z-intensity matrix.")
    }
    if (nrow(pk_mat) == 0L) next

    pk_dt <- data.table(
      mz=suppressWarnings(as.numeric(pk_mat[,1L])),
      intensity=suppressWarnings(as.numeric(pk_mat[,2L]))
    )
    # Drop invalid peak coordinates/intensities before filtering.
    pk_dt <- pk_dt[is.finite(mz) & is.finite(intensity)]
    if (nrow(pk_dt) == 0L) next

    one <- lapply(feat_ids,function(fid) {
      ti <- targets[feature_id==fid]
      if (nrow(ti) == 0L) return(NULL)

      target_mz <- suppressWarnings(as.numeric(ti$mz[[1L]]))
      target_rt <- suppressWarnings(as.numeric(ti$rt_sec[[1L]]))
      if (!is.finite(target_mz) || !is.finite(target_rt)) return(NULL)

      tol <- target_mz*MZ_TOLERANCE_PPM/1e6
      q <- pk_dt[
        is.finite(mz) &
          mz >= (target_mz-tol) &
          mz <= (target_mz+tol)
      ]
      nq <- nrow(q)
      has_points <- isTRUE(nq > 0L)

      data.table(
        file_name=basename(file),
        sample_code=as.character(map_row$sample_code[[1L]]),
        sample_type=as.character(map_row$sample_type_workbook[[1L]]),
        genotype=as.character(map_row$genotype[[1L]]),
        age_months=suppressWarnings(as.numeric(map_row$age_months[[1L]])),
        sex=as.character(map_row$sex[[1L]]),
        feature_id=fid,
        target_group=as.character(ti$target_group[[1L]]),
        target_mz=target_mz,
        target_rt_sec=target_rt,
        scan_index=as.integer(si),
        rt_sec=as.numeric(hdr$rt_sec[si]),
        n_centroid_points=as.integer(nq),
        eic_intensity=if (has_points) sum(q$intensity,na.rm=TRUE) else 0,
        max_matched_intensity=if (has_points) max(q$intensity,na.rm=TRUE) else 0
      )
    })
    eic_rows[[k]] <- rbindlist(one,fill=TRUE)

    if (k %% 250L == 0L) {
      log_msg("  ",basename(file)," | targeted scans ",
              k,"/",length(scan_idx))
    }
  }

  current_stage <- "WRITE_PER_FILE_EIC"
  eic <- rbindlist(eic_rows,fill=TRUE)
  if (nrow(eic) == 0L) {
    stop("WRITE_PER_FILE_EIC: no EIC rows were generated.")
  }
  data.table::fwrite(eic,out_csv)

  fi <- file.info(file)
  saveRDS(
    list(size=as.numeric(fi$size),mtime=as.numeric(fi$mtime),
         n_scans=length(scan_idx),n_points=nrow(eic),
         completed=as.character(Sys.time())),
    checkpoint
  )

  log_msg("DONE ",basename(file)," | selected_scans=",length(scan_idx),
          " | EIC_rows=",nrow(eic)," | elapsed_min=",
          round(as.numeric(difftime(Sys.time(),t0,units="mins")),2))

  completed_ok <- TRUE
  list(status="DONE",file=basename(file),
       n_scans=length(scan_idx),n_points=nrow(eic))
}

# --------------------------- RUN WITH CHECKPOINTS ----------------------------
log_msg("Stage C3 targeted MS1 EIC extraction v1.0.1 HOTFIX started.")
log_msg("Targets=",nrow(targets)," | RT half-window=",RT_HALF_WINDOW_SEC,
        " sec | m/z tolerance=",MZ_TOLERANCE_PPM," ppm.")
log_msg("No XCMS processing will be performed. MS/MS confirmation is unavailable ",
        "because the existing scan audit reports zero MS2 scans.")

run_rows <- list()
n_run <- min(nrow(mapping),MAX_FILES_PER_RUN)
for (i in seq_len(n_run)) {
  res <- tryCatch(extract_one_file(mapping[i]),
                  error=function(e) {
                    call_txt <- if (is.null(conditionCall(e))) {
                      "<no condition call>"
                    } else {
                      paste(deparse(conditionCall(e)),collapse=" ")
                    }
                    log_msg("ERROR ",mapping$file_name[i]," | ",
                            conditionMessage(e)," | call=",call_txt)
                    list(status="ERROR",file=mapping$file_name[i],
                         error=conditionMessage(e),error_call=call_txt)
                  })
  run_rows[[i]] <- as.data.table(res)
  fwrite(rbindlist(run_rows,fill=TRUE),
         file.path(OUT_DIR,"TARGETED_EIC_FILE_PROGRESS.csv"))
  if (identical(res$status,"ERROR") && STOP_ON_FIRST_FILE_ERROR) {
    stop("Stopped after first file error. Completed files are checkpointed; ",
         "fix the reported issue and re-source to resume.")
  }
}
progress <- rbindlist(run_rows,fill=TRUE)
log_msg("Run segment finished. Files processed/skipped=",nrow(progress),
        " | successful statuses=",sum(progress$status %in% c("DONE","SKIPPED")))
cat("\nStage C3 targeted EIC segment finished.\nOutput: ",OUT_DIR,
    "\nRe-source this script to resume remaining files.\n",sep="")

# --------------------------- FINAL AGGREGATION -------------------------------
# This section runs only when all 36 per-file EIC CSVs exist.
eic_files <- list.files(EIC_DIR,pattern="__TARGETED_EIC\\.csv$",full.names=TRUE)
if (length(eic_files)==36L) {
  all_eic <- rbindlist(lapply(eic_files,fread),fill=TRUE)
  fwrite(all_eic,file.path(OUT_DIR,"ALL_36_FILES_TARGETED_EIC.csv"))
  # Per-sample target summary: presence, max intensity and integrated intensity.
  sample_summary <- all_eic[,.(n_scans=.N,
      scans_with_signal=sum(eic_intensity>0,na.rm=TRUE),
      max_eic=max(eic_intensity,na.rm=TRUE),
      sum_eic=sum(eic_intensity,na.rm=TRUE)),
      by=.(feature_id,target_group,target_mz,target_rt_sec,file_name,
           sample_code,sample_type,genotype,age_months,sex)]
  fwrite(sample_summary,file.path(OUT_DIR,"TARGETED_EIC_SAMPLE_SUMMARY.csv"))

  # Draw compact per-feature chromatogram panels; no inferential p-values.
  suppressPackageStartupMessages(library(ggplot2))
  for (fid in unique(all_eic$feature_id)) {
    d <- all_eic[feature_id==fid]
    p <- ggplot(d,aes(x=rt_sec,y=eic_intensity,group=file_name)) +
      geom_line(alpha=.55,linewidth=.35) +
      facet_wrap(~genotype+age_months,ncol=2,scales="free_y") +
      labs(title=paste0(fid," targeted MS1 EIC"),
           subtitle=paste0("m/z ",unique(d$target_mz),
             " ± ",MZ_TOLERANCE_PPM," ppm; target RT ",
             unique(d$target_rt_sec)," s; MS/MS unavailable (0 MS2 scans)"),
           x="Retention time (s)",y="Summed centroid intensity") +
      theme_bw(base_size=9)
    ggsave(file.path(PLOT_DIR,paste0(fid,"__EIC.png")),p,
           width=8,height=5,dpi=180)
  }

  # A clear run-level report.
  report <- c(
    "HILIC-HIP-POS Stage C.3 targeted raw chromatogram validation",
    paste0("Completed: ",format(Sys.time(),"%Y-%m-%d %H:%M:%S")),
    paste0("Raw files with EIC outputs: ",length(eic_files),"/36"),
    paste0("Target features included: ",length(unique(all_eic$feature_id))),
    paste0("m/z tolerance: ",MZ_TOLERANCE_PPM," ppm"),
    paste0("RT half-window: ",RT_HALF_WINDOW_SEC," sec"),
    "",
    "MS/MS STATUS:",
    "The supplied scan-header audit recorded zero MS2 scans in all 36 mzXML files.",
    "Therefore this run validates MS1 extracted-ion chromatograms only.",
    "No MS/MS spectra or fragment-ion identities can be reported.",
    "",
    "Interpretation:",
    "EIC signal presence and peak shape are technical evidence only.",
    "They do not establish compound identity or statistical group differences.",
    "Inspect EIC plots and per-sample summaries before promoting any candidate."
  )
  writeLines(report,file.path(OUT_DIR,"STAGE_C3_REPORT.txt"),useBytes=TRUE)
  log_msg("ALL 36 FILES COMPLETE. Final EIC aggregation and plots written.")
}
