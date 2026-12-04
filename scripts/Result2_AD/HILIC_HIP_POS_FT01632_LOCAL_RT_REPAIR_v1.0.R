###############################################################################
# HILIC_HIP_POS_FT01632_LOCAL_RT_REPAIR_v1.0.R
#
# BOUNDED TASK:
#   Re-extract ONLY FT01632 (m/z 123.054911) from the original 36 HILIC-HIP+
#   mzXML files over a wider RT interval to determine whether the prior EIC
#   window was truncated at its left boundary.
#
# NO XCMS:
#   No peak detection, grouping, alignment, gap filling, normalization,
#   differential modelling, or reprocessing of other features.
#
# IMPORTANT:
#   This is MS1-only. The existing scan-header audit found zero MS2 scans.
###############################################################################

options(stringsAsFactors = FALSE)
suppressPackageStartupMessages({
  library(data.table)
  library(mzR)
})

# ------------------------------ PATHS ----------------------------------------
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

OUT_DIR <- file.path(
  REPAIR_ROOT, "20_HILIC_HIP_POS_FT01632_LOCAL_RT_REPAIR_v1_0"
)
EIC_DIR <- file.path(OUT_DIR, "01_EIC_TRACES")
CENTROID_DIR <- file.path(OUT_DIR, "02_MATCHED_CENTROIDS")
CHECKPOINT_DIR <- file.path(OUT_DIR, "00_CHECKPOINTS")
PLOT_DIR <- file.path(OUT_DIR, "03_PLOTS")
LOG_DIR <- file.path(OUT_DIR, "04_LOGS")

dir.create(EIC_DIR, recursive=TRUE, showWarnings=FALSE)
dir.create(CENTROID_DIR, recursive=TRUE, showWarnings=FALSE)
dir.create(CHECKPOINT_DIR, recursive=TRUE, showWarnings=FALSE)
dir.create(PLOT_DIR, recursive=TRUE, showWarnings=FALSE)
dir.create(LOG_DIR, recursive=TRUE, showWarnings=FALSE)

LOG_FILE <- file.path(LOG_DIR, "FT01632_LOCAL_RT_REPAIR_RUN_LOG.txt")

# ------------------------------ TARGET ---------------------------------------
TARGET_FEATURE <- "FT01632"
TARGET_MZ <- 123.054911
ORIGINAL_TARGET_RT_SEC <- 117.646

# Previous extraction used [102.646, 132.646] sec.
# The prior uploaded data showed the maximum at the first scan in all 36 files.
# Expand substantially earlier and retain sufficient post-target coverage.
RT_MIN_SEC <- max(0, ORIGINAL_TARGET_RT_SEC - 60)  # 57.646 sec
RT_MAX_SEC <- ORIGINAL_TARGET_RT_SEC + 30          # 147.646 sec

MZ_TOLERANCE_PPM_PRIMARY <- 5
MZ_TOLERANCE_PPM_SENSITIVITY <- 10

# Re-source to resume. Completed files are skipped only if raw size/mtime and
# the extraction settings in the checkpoint are unchanged.
MAX_FILES_PER_RUN <- Inf
STOP_ON_FIRST_FILE_ERROR <- TRUE

log_msg <- function(...) {
  msg <- paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " | ",
                paste(..., collapse=""))
  cat(msg, "\n")
  cat(msg, "\n", file=LOG_FILE, append=TRUE)
}
safe_name <- function(x) gsub("[^A-Za-z0-9_-]+", "_", x)

SETTINGS_SIGNATURE <- paste(
  TARGET_FEATURE, TARGET_MZ, ORIGINAL_TARGET_RT_SEC,
  RT_MIN_SEC, RT_MAX_SEC,
  MZ_TOLERANCE_PPM_PRIMARY, MZ_TOLERANCE_PPM_SENSITIVITY,
  sep="|"
)

# ------------------------------ PREFLIGHT ------------------------------------
if (!file.exists(MAPPING_FILE)) {
  stop("Mapping file not found: ", MAPPING_FILE)
}

mapping <- fread(MAPPING_FILE)
required <- c(
  "file_path","file_name","sample_code","sample_type_workbook",
  "genotype","age_months","sex","final_polarity"
)
missing_cols <- setdiff(required, names(mapping))
if (length(missing_cols)) {
  stop("Mapping file is missing columns: ",
       paste(missing_cols, collapse=", "))
}

mapping <- mapping[
  !is.na(final_polarity) &
    final_polarity == "positive" &
    !is.na(sample_type_workbook) &
    sample_type_workbook %in% c("Biological","QC")
]

mapping[, file_exists_now := file.exists(file_path)]

if (nrow(mapping) != 36L) {
  stop("Expected 36 positive-mode biological/QC files; found ", nrow(mapping))
}
if (any(!mapping$file_exists_now)) {
  fwrite(mapping[!file_exists_now],
         file.path(OUT_DIR,"MISSING_RAW_FILES.csv"))
  stop("Missing raw mzXML files: ", sum(!mapping$file_exists_now))
}

if (file.exists(SCAN_AUDIT_SUMMARY)) {
  scan_audit <- fread(SCAN_AUDIT_SUMMARY)
  if (!("n_ms2" %in% names(scan_audit))) {
    stop("Scan-header summary has no n_ms2 field.")
  }
  if (nrow(scan_audit) != 36L ||
      any(is.na(scan_audit$n_ms2)) ||
      any(scan_audit$n_ms2 > 0)) {
    stop("Existing scan audit is not the expected 36-file MS1-only audit.")
  }
  log_msg("Confirmed scan audit: 36 files; total MS2 scans=",
          sum(scan_audit$n_ms2))
} else {
  log_msg("WARNING: scan-header summary not found; this workflow remains MS1-only.")
}

target_info <- data.table(
  feature_id=TARGET_FEATURE,
  target_mz=TARGET_MZ,
  original_target_rt_sec=ORIGINAL_TARGET_RT_SEC,
  rt_min_sec=RT_MIN_SEC,
  rt_max_sec=RT_MAX_SEC,
  mz_tolerance_primary_ppm=MZ_TOLERANCE_PPM_PRIMARY,
  mz_tolerance_sensitivity_ppm=MZ_TOLERANCE_PPM_SENSITIVITY
)
fwrite(target_info,file.path(OUT_DIR,"FT01632_REPAIR_PARAMETERS.csv"))

log_msg("Preflight passed: 36 files; biological=",
        sum(mapping$sample_type_workbook=="Biological"),
        "; QC=",sum(mapping$sample_type_workbook=="QC"))
log_msg("Target=",TARGET_FEATURE," | m/z=",TARGET_MZ,
        " | RT interval=",RT_MIN_SEC,"-",RT_MAX_SEC,
        " sec | primary tolerance=",MZ_TOLERANCE_PPM_PRIMARY," ppm.")
log_msg("Only FT01632 will be extracted. No XCMS processing.")

# ------------------------------ ONE FILE -------------------------------------
extract_one_file <- function(map_row) {
  raw_file <- as.character(map_row$file_path[[1L]])
  sample_code <- as.character(map_row$sample_code[[1L]])
  file_stem <- tools::file_path_sans_ext(basename(raw_file))

  eic_csv <- file.path(EIC_DIR,paste0(safe_name(file_stem),"__FT01632_EIC.csv"))
  centroid_csv <- file.path(
    CENTROID_DIR,paste0(safe_name(file_stem),"__FT01632_MATCHED_CENTROIDS.csv")
  )
  checkpoint <- file.path(
    CHECKPOINT_DIR,paste0(safe_name(file_stem),"_FT01632_DONE.rds")
  )

  raw_info <- file.info(raw_file)
  if (file.exists(checkpoint) && file.exists(eic_csv) &&
      file.exists(centroid_csv)) {
    old <- tryCatch(readRDS(checkpoint),error=function(e) NULL)
    if (!is.null(old) &&
        identical(as.numeric(old$raw_size),as.numeric(raw_info$size)) &&
        identical(as.numeric(old$raw_mtime),as.numeric(raw_info$mtime)) &&
        identical(as.character(old$settings_signature),SETTINGS_SIGNATURE)) {
      log_msg("SKIP unchanged completed file: ",basename(raw_file))
      return(list(
        status="SKIPPED",file=basename(raw_file),
        sample_code=sample_code,n_scans=old$n_scans,
        n_matched_centroids=old$n_matched_centroids
      ))
    }
  }

  stage <- "OPEN_MZXML"
  scan_now <- NA_integer_
  completed_ok <- FALSE
  on.exit({
    if (!completed_ok) {
      log_msg("ABORT CONTEXT | file=",basename(raw_file),
              " | stage=",stage,
              " | scan=",ifelse(is.na(scan_now),"NA",as.character(scan_now)))
    }
  },add=TRUE)

  log_msg("OPEN ",basename(raw_file)," | sample=",sample_code)
  t0 <- Sys.time()

  ms <- mzR::openMSfile(raw_file,backend="pwiz")
  on.exit(try(mzR::close(ms),silent=TRUE),add=TRUE)

  stage <- "READ_HEADER"
  hdr <- as.data.table(mzR::header(ms))
  if (!all(c("msLevel","retentionTime") %in% names(hdr))) {
    stop("Header lacks msLevel and/or retentionTime.")
  }

  stage <- "FILTER_MS1_SCANS"
  hdr[, scan_index := seq_len(.N)]
  hdr[, ms_level_num := suppressWarnings(as.numeric(as.character(msLevel)))]
  hdr[, rt_sec := suppressWarnings(as.numeric(retentionTime))]

  selected <- which(
    !is.na(hdr$ms_level_num) &
      hdr$ms_level_num == 1 &
      is.finite(hdr$rt_sec) &
      hdr$rt_sec >= RT_MIN_SEC &
      hdr$rt_sec <= RT_MAX_SEC
  )

  if (length(selected) < 10L) {
    stop("Fewer than 10 MS1 scans found in the requested RT interval.")
  }

  selected_scans <- as.integer(hdr$scan_index[selected])
  selected_rts <- as.numeric(hdr$rt_sec[selected])

  tol5 <- TARGET_MZ*MZ_TOLERANCE_PPM_PRIMARY/1e6
  tol10 <- TARGET_MZ*MZ_TOLERANCE_PPM_SENSITIVITY/1e6

  eic_list <- vector("list",length(selected_scans))
  centroid_list <- vector("list",length(selected_scans))

  stage <- "EXTRACT_TARGETED_MS1_CENTROIDS"
  for (k in seq_along(selected_scans)) {
    scan_now <- selected_scans[[k]]
    rt_now <- selected_rts[[k]]

    pk_obj <- mzR::peaks(ms,scans=scan_now)
    if (is.null(pk_obj) || length(pk_obj)==0L) {
      pk_mat <- matrix(numeric(0),ncol=2L)
    } else if (is.list(pk_obj) && !is.data.frame(pk_obj)) {
      pk_mat <- as.matrix(pk_obj[[1L]])
    } else {
      pk_mat <- as.matrix(pk_obj)
    }

    if (length(dim(pk_mat)) != 2L || ncol(pk_mat) < 2L) {
      stop("Unexpected mzR::peaks return shape at scan ",scan_now)
    }

    if (nrow(pk_mat)>0L) {
      peak_dt <- data.table(
        observed_mz=suppressWarnings(as.numeric(pk_mat[,1L])),
        intensity=suppressWarnings(as.numeric(pk_mat[,2L]))
      )
      peak_dt <- peak_dt[
        is.finite(observed_mz) & is.finite(intensity) & intensity >= 0
      ]
    } else {
      peak_dt <- data.table(
        observed_mz=numeric(),intensity=numeric()
      )
    }

    match5 <- peak_dt[
      observed_mz >= TARGET_MZ-tol5 &
        observed_mz <= TARGET_MZ+tol5
    ]
    match10 <- peak_dt[
      observed_mz >= TARGET_MZ-tol10 &
        observed_mz <= TARGET_MZ+tol10
    ]

    sum5 <- if (nrow(match5)>0L) sum(match5$intensity,na.rm=TRUE) else 0
    max5 <- if (nrow(match5)>0L) max(match5$intensity,na.rm=TRUE) else 0
    max5_mz <- if (nrow(match5)>0L) {
      match5$observed_mz[which.max(match5$intensity)]
    } else NA_real_
    max5_ppm <- if (is.finite(max5_mz)) {
      (max5_mz-TARGET_MZ)/TARGET_MZ*1e6
    } else NA_real_

    sum10 <- if (nrow(match10)>0L) sum(match10$intensity,na.rm=TRUE) else 0
    max10 <- if (nrow(match10)>0L) max(match10$intensity,na.rm=TRUE) else 0

    eic_list[[k]] <- data.table(
      file_name=basename(raw_file),
      sample_code=sample_code,
      sample_type=as.character(map_row$sample_type_workbook[[1L]]),
      genotype=as.character(map_row$genotype[[1L]]),
      age_months=suppressWarnings(as.numeric(map_row$age_months[[1L]])),
      sex=as.character(map_row$sex[[1L]]),
      feature_id=TARGET_FEATURE,
      target_mz=TARGET_MZ,
      original_target_rt_sec=ORIGINAL_TARGET_RT_SEC,
      scan_index=scan_now,
      rt_sec=rt_now,
      n_centroids_5ppm=as.integer(nrow(match5)),
      eic_sum_5ppm=sum5,
      eic_max_5ppm=max5,
      max_centroid_mz_5ppm=max5_mz,
      max_centroid_ppm_error=max5_ppm,
      n_centroids_10ppm=as.integer(nrow(match10)),
      eic_sum_10ppm=sum10,
      eic_max_10ppm=max10
    )

    if (nrow(match5)>0L) {
      centroid_list[[k]] <- data.table(
        file_name=basename(raw_file),
        sample_code=sample_code,
        sample_type=as.character(map_row$sample_type_workbook[[1L]]),
        genotype=as.character(map_row$genotype[[1L]]),
        age_months=suppressWarnings(as.numeric(map_row$age_months[[1L]])),
        scan_index=scan_now,
        rt_sec=rt_now,
        feature_id=TARGET_FEATURE,
        target_mz=TARGET_MZ,
        observed_mz=match5$observed_mz,
        ppm_error=(match5$observed_mz-TARGET_MZ)/TARGET_MZ*1e6,
        intensity=match5$intensity
      )
    }

    if (k %% 100L == 0L) {
      log_msg("  ",sample_code," | scans ",k,"/",length(selected_scans))
    }
  }

  stage <- "WRITE_FILE_OUTPUTS"
  eic <- rbindlist(eic_list,use.names=TRUE,fill=TRUE)
  centroids <- rbindlist(centroid_list,use.names=TRUE,fill=TRUE)
  if (ncol(centroids)==0L) {
    centroids <- data.table(
      file_name=character(),sample_code=character(),sample_type=character(),
      genotype=character(),age_months=numeric(),scan_index=integer(),
      rt_sec=numeric(),feature_id=character(),target_mz=numeric(),
      observed_mz=numeric(),ppm_error=numeric(),intensity=numeric()
    )
  }

  if (nrow(eic)==0L) stop("No EIC rows produced.")
  fwrite(eic,eic_csv)
  fwrite(centroids,centroid_csv)

  saveRDS(
    list(
      raw_size=as.numeric(raw_info$size),
      raw_mtime=as.numeric(raw_info$mtime),
      settings_signature=SETTINGS_SIGNATURE,
      n_scans=nrow(eic),
      n_matched_centroids=nrow(centroids),
      completed=as.character(Sys.time())
    ),
    checkpoint
  )

  log_msg("DONE ",basename(raw_file),
          " | scans=",nrow(eic),
          " | matched_centroids_5ppm=",nrow(centroids),
          " | elapsed_min=",
          round(as.numeric(difftime(Sys.time(),t0,units="mins")),2))

  completed_ok <- TRUE
  list(
    status="DONE",file=basename(raw_file),sample_code=sample_code,
    n_scans=nrow(eic),n_matched_centroids=nrow(centroids)
  )
}

# ------------------------------ RUN ------------------------------------------
log_msg("FT01632 local RT repair started.")
run_results <- list()
n_to_run <- min(nrow(mapping),MAX_FILES_PER_RUN)

for (i in seq_len(n_to_run)) {
  result <- tryCatch(
    extract_one_file(mapping[i]),
    error=function(e) {
      call_text <- if (is.null(conditionCall(e))) {
        "<no condition call>"
      } else paste(deparse(conditionCall(e)),collapse=" ")
      log_msg("ERROR ",mapping$file_name[i]," | ",
              conditionMessage(e)," | call=",call_text)
      list(
        status="ERROR",file=mapping$file_name[i],
        sample_code=mapping$sample_code[i],
        error=conditionMessage(e),error_call=call_text
      )
    }
  )
  run_results[[i]] <- as.data.table(result)
  fwrite(rbindlist(run_results,fill=TRUE),
         file.path(OUT_DIR,"FT01632_FILE_PROGRESS.csv"))

  if (identical(result$status,"ERROR") && STOP_ON_FIRST_FILE_ERROR) {
    stop("Stopped after first file error. Completed files are checkpointed; ",
         "correct the reported issue and re-source to resume.")
  }
}

log_msg("Run segment finished: files=",length(run_results),
        " | DONE/SKIPPED=",
        sum(vapply(run_results,function(x) x$status %in% c("DONE","SKIPPED"),
                   logical(1))))

# ------------------------------ FINAL AGGREGATION ----------------------------
eic_files <- list.files(EIC_DIR,pattern="__FT01632_EIC\\.csv$",
                        full.names=TRUE)
centroid_files <- list.files(
  CENTROID_DIR,pattern="__FT01632_MATCHED_CENTROIDS\\.csv$",
  full.names=TRUE
)

if (length(eic_files)==36L) {
  all_eic <- rbindlist(lapply(eic_files,fread),use.names=TRUE,fill=TRUE)
  all_centroids <- if (length(centroid_files)>0L) {
    rbindlist(lapply(centroid_files,fread),use.names=TRUE,fill=TRUE)
  } else data.table()

  fwrite(all_eic,file.path(OUT_DIR,"ALL_36_FILES_FT01632_WIDE_RT_EIC.csv"))
  fwrite(all_centroids,
         file.path(OUT_DIR,"ALL_36_FILES_FT01632_MATCHED_CENTROIDS.csv"))

  sample_summary <- all_eic[
    order(rt_sec),
    {
      y <- eic_sum_5ppm
      n <- length(y)
      apex_i <- which.max(y)
      edge_n <- min(5L,n)
      left_edge_median <- median(y[seq_len(edge_n)],na.rm=TRUE)
      right_edge_median <- median(tail(y,edge_n),na.rm=TRUE)
      peak_max <- max(y,na.rm=TRUE)
      .(
        n_scans=n,
        scans_with_5ppm_signal=sum(n_centroids_5ppm>0L,na.rm=TRUE),
        scans_with_10ppm_signal=sum(n_centroids_10ppm>0L,na.rm=TRUE),
        apex_rt_sec=rt_sec[apex_i],
        apex_delta_from_original_rt_sec=rt_sec[apex_i]-ORIGINAL_TARGET_RT_SEC,
        apex_scan_position=apex_i,
        apex_at_first_or_last_3_scans=(apex_i<=3L || apex_i>=(n-2L)),
        max_eic_5ppm=peak_max,
        median_first_5_scans=left_edge_median,
        median_last_5_scans=right_edge_median,
        left_edge_to_max_ratio=left_edge_median/peak_max,
        right_edge_to_max_ratio=right_edge_median/peak_max,
        observed_mz_at_apex=max_centroid_mz_5ppm[apex_i],
        ppm_error_at_apex=max_centroid_ppm_error[apex_i],
        median_abs_ppm_error=median(abs(max_centroid_ppm_error),na.rm=TRUE)
      )
    },
    by=.(file_name,sample_code,sample_type,genotype,age_months,sex)
  ]

  fwrite(sample_summary,
         file.path(OUT_DIR,"FT01632_PER_SAMPLE_WIDE_RT_SUMMARY.csv"))

  # PDF with one page per sample; inspect whether the full peak is bracketed.
  pdf(file.path(PLOT_DIR,"FT01632_ALL_36_SAMPLES_WIDE_RT_EIC.pdf"),
      width=8.5,height=5.5,onefile=TRUE)
  for (sid in unique(all_eic$sample_code)) {
    dd <- all_eic[sample_code==sid][order(rt_sec)]
    plot(
      dd$rt_sec,dd$eic_sum_5ppm,type="l",lwd=1,
      xlab="Retention time (s)",
      ylab="Summed centroid intensity within ±5 ppm",
      main=paste0("FT01632 | ",sid," | wide RT EIC"),
      sub=paste0("Original RT=",ORIGINAL_TARGET_RT_SEC,
                 " s; extraction=",RT_MIN_SEC,"–",RT_MAX_SEC," s")
    )
    abline(v=ORIGINAL_TARGET_RT_SEC,lty=2,col="blue")
    abline(v=dd$rt_sec[which.max(dd$eic_sum_5ppm)],lty=3,col="red")
    legend("topright",
           legend=c("Original target RT","Observed EIC apex"),
           lty=c(2,3),col=c("blue","red"),bty="n",cex=.8)
  }
  dev.off()

  # A compact across-sample apex summary.
  apex_summary <- sample_summary[
    ,
    .(
      n_samples=.N,
      median_apex_rt_sec=median(apex_rt_sec,na.rm=TRUE),
      q1_apex_rt_sec=quantile(apex_rt_sec,.25,na.rm=TRUE),
      q3_apex_rt_sec=quantile(apex_rt_sec,.75,na.rm=TRUE),
      n_apex_at_boundary=sum(apex_at_first_or_last_3_scans,na.rm=TRUE),
      median_left_edge_ratio=median(left_edge_to_max_ratio,na.rm=TRUE),
      median_right_edge_ratio=median(right_edge_to_max_ratio,na.rm=TRUE),
      median_abs_ppm_error=median(median_abs_ppm_error,na.rm=TRUE)
    ),
    by=.(sample_type)
  ]
  fwrite(apex_summary,
         file.path(OUT_DIR,"FT01632_APEX_ALIGNMENT_SUMMARY.csv"))

  n_boundary <- sum(sample_summary$apex_at_first_or_last_3_scans,na.rm=TRUE)
  report <- c(
    "HILIC-HIP-POS FT01632 local RT repair",
    paste0("Completed: ",format(Sys.time(),"%Y-%m-%d %H:%M:%S")),
    paste0("Raw files with wide-RT EIC outputs: ",length(eic_files),"/36"),
    paste0("Target: ",TARGET_FEATURE,"; m/z=",TARGET_MZ),
    paste0("Original target RT: ",ORIGINAL_TARGET_RT_SEC," sec"),
    paste0("Expanded RT interval: ",RT_MIN_SEC," to ",RT_MAX_SEC," sec"),
    paste0("Primary m/z tolerance: ±",MZ_TOLERANCE_PPM_PRIMARY," ppm"),
    paste0("Sensitivity m/z tolerance: ±",MZ_TOLERANCE_PPM_SENSITIVITY," ppm"),
    paste0("Samples whose apex remains at a window boundary: ",
           n_boundary,"/",nrow(sample_summary)),
    "",
    "Interpretation rule:",
    "If the apex is still within the first/last three scans, the chromatographic",
    "peak remains truncated and its RT is unresolved.",
    "If the apex is internal and both edge-to-apex ratios are low, the expanded",
    "trace is more consistent with a fully bracketed peak; review the PDF traces.",
    "Observed m/z and ppm errors are provided from the actual matched centroids.",
    "",
    "This is MS1 EIC validation only. No MS2 scans were available in the",
    "previous 36-file scan-header audit. No compound identity is confirmed.",
    "No XCMS or differential analysis was rerun."
  )
  writeLines(report,file.path(OUT_DIR,"FT01632_LOCAL_RT_REPAIR_REPORT.txt"),
             useBytes=TRUE)

  log_msg("ALL 36 FILES COMPLETE. FT01632 wide-RT outputs and PDF written.")
} else {
  log_msg("Partial run: ",length(eic_files),"/36 file EIC outputs currently exist.")
}

cat("\nFT01632 local RT repair run segment finished.\n",
    "Output directory:\n",OUT_DIR,"\n",
    "Re-source to resume if interrupted.\n",sep="")
