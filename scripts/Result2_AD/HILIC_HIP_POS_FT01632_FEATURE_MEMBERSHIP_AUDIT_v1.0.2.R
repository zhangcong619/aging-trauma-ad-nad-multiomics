###############################################################################
# HILIC_HIP_POS_FT01632_FEATURE_MEMBERSHIP_AUDIT_v1.0.2.R
#
# Purpose:
#   Resolve whether the FT01632 raw-MS1 EIC apex near 98.8 s corresponds to
#   the XCMS grouped feature FT01632 whose exported rtmed was 117.646 s.
#
# Critical pipeline fact:
#   HILIC_HIP_POS_XCMS_FULL_v1.0.2.R sets
#       DO_OBIWARP_ALIGNMENT <- FALSE
#   Therefore this HILIC-HIP-positive feature table is RAW_RT, not Obiwarp-
#   adjusted RT. Do NOT apply an RT correction map or rerun Obiwarp here.
#
# This script is READ-ONLY with respect to the XCMS object:
#   - loads the existing grouped RAWRT XCMSnExp RDS;
#   - reads featureDefinitions() and chromPeaks();
#   - exports only FT01632 membership and nearby same-mass peaks;
#   - optionally joins the existing FT01632 C3 EIC apex summaries.
#
# It does NOT:
#   - open/reprocess mzXML files;
#   - run findChromPeaks(), adjustRtime(), groupChromPeaks(), fillChromPeaks();
#   - rerun EIC extraction, differential statistics, or pathway analysis.
###############################################################################

options(stringsAsFactors = FALSE, scipen = 999)

suppressPackageStartupMessages({
  library(data.table)
  library(xcms)
  library(MSnbase)
})

# ------------------------------- PATHS ----------------------------------------
REPAIR_DIR <- file.path(
  "@AD8_ROOT@",
  "Result2_AD_Global_Metabolic_Remodeling",
  "Stage1_3_2_2_1_Raw_MS_Processing_and_NAD_Targeted_Recovery_v1_2_3_ADMODEL_REPAIR"
)

XCMS_DIR <- file.path(REPAIR_DIR, "18_HILIC_HIP_POS_XCMS_FULL_v1_0")
GROUPED_RDS <- file.path(
  XCMS_DIR, "03_COMBINED_OBJECTS",
  "HILIC_HIP_POS_ALL36_GROUPED_RAWRT.rds"
)

MAPPING_FILE <- file.path(
  REPAIR_DIR, "16_HILIC_HIP_POS_SCAN_HEADER_AUDIT_v1_0",
  "INPUT_MAPPING_SNAPSHOT.csv"
)

C3_DIR <- file.path(
  REPAIR_DIR, "20_HILIC_HIP_POS_FT01632_LOCAL_RT_REPAIR_v1_0"
)
C3_SAMPLE_SUMMARY <- file.path(
  C3_DIR, "FT01632_PER_SAMPLE_WIDE_RT_SUMMARY.csv"
)

OUT_DIR <- file.path(
  REPAIR_DIR, "21_HILIC_HIP_POS_FT01632_FEATURE_MEMBERSHIP_AUDIT_v1_0"
)
dir.create(OUT_DIR, recursive=TRUE, showWarnings=FALSE)

LOG_FILE <- file.path(OUT_DIR, "FT01632_FEATURE_MEMBERSHIP_AUDIT_LOG.txt")

TARGET_FEATURE <- "FT01632"
TARGET_MZ <- 123.054911
MZ_WINDOW_PPM <- 10
RT_INSPECTION_MIN <- 90
RT_INSPECTION_MAX <- 125
EIC_APEX_EXPECTED_SEC <- 98.8
FEATURE_RT_REPORTED_SEC <- 117.646

log_msg <- function(...) {
  z <- paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " | ",
              paste(..., collapse=""))
  cat(z, "\n")
  cat(z, "\n", file=LOG_FILE, append=TRUE)
}

# ------------------------------- PREFLIGHT ------------------------------------
if (!file.exists(GROUPED_RDS)) {
  stop(
    "Existing grouped RAWRT XCMSnExp object not found:\n", GROUPED_RDS,
    "\nDo not rerun XCMS. Confirm that ALIGN_GROUP completed and that the ",
    "GROUPED_RAWRT RDS is present."
  )
}
if (!file.exists(MAPPING_FILE)) {
  stop("Validated sample mapping file not found: ", MAPPING_FILE)
}
if (!startsWith(as.character(packageVersion("xcms")), "4.10")) {
  stop("This read-only audit expects xcms 4.10.x; installed version is ",
       as.character(packageVersion("xcms")))
}

mapping <- fread(MAPPING_FILE)

# The authoritative scan-header audit snapshot uses the original workbook
# field name "sample_type_workbook"; the XCMS manifest later renames it to
# "sample_type". Normalize that field here without modifying the source CSV.
if (!("sample_type" %in% names(mapping)) &&
    ("sample_type_workbook" %in% names(mapping))) {
  mapping[, sample_type := as.character(sample_type_workbook)]
}

needed_map <- c("sample_code","file_name","sample_type","genotype","age_months","sex")
missing_map <- setdiff(needed_map,names(mapping))
if (length(missing_map)) {
  stop(
    "Mapping snapshot missing fields after schema normalization: ",
    paste(missing_map,collapse=", "),
    ". Available fields: ", paste(names(mapping),collapse=", ")
  )
}

log_msg("Starting v1.0.2; loading existing grouped RAWRT XCMS object; no processing will run.")
xdata <- readRDS(GROUPED_RDS)

if (!methods::is(xdata,"XCMSnExp")) {
  stop("Grouped RDS is not an XCMSnExp object. Class: ",
       paste(class(xdata),collapse="/"))
}
if (!xcms::hasFeatures(xdata,msLevel=1L)) {
  stop("Grouped XCMS object has no MS1 feature definitions.")
}
if (isTRUE(xcms::hasAdjustedRtime(xdata))) {
  stop(
    "Unexpected: grouped RAWRT object reports adjusted retention times. ",
    "Stop and inspect object provenance; do not assume raw RT."
  )
}

# Confirm sample order using the XCMS object's own fileNames.
object_files <- basename(MSnbase::fileNames(xdata))
map_idx <- match(tolower(object_files),tolower(as.character(mapping$file_name)))
if (anyNA(map_idx) || anyDuplicated(map_idx)) {
  stop("Could not uniquely map XCMS file order to INPUT_MAPPING_SNAPSHOT.csv.")
}
mapping <- mapping[map_idx]
if (nrow(mapping)!=36L) stop("Expected 36 mapped samples; found ",nrow(mapping))

log_msg("Preflight passed: 36 samples; hasAdjustedRtime=FALSE.")

# -------------------------- FEATURE DEFINITION --------------------------------
fd <- as.data.frame(xcms::featureDefinitions(xdata))
if (is.null(rownames(fd))) {
  stop("featureDefinitions has no row names; cannot identify FT01632 safely.")
}
feature_ids <- as.character(rownames(fd))
hit_idx <- which(feature_ids==TARGET_FEATURE)

if (length(hit_idx)!=1L) {
  # Export nearest candidates for diagnosis; do not silently select by guess.
  if (all(c("mzmed","rtmed") %in% names(fd))) {
    fd$mz_delta_ppm <- (as.numeric(fd$mzmed)-TARGET_MZ)/TARGET_MZ*1e6
    near <- fd[
      is.finite(fd$mz_delta_ppm) &
        abs(fd$mz_delta_ppm)<=50 &
        is.finite(as.numeric(fd$rtmed)) &
        abs(as.numeric(fd$rtmed)-FEATURE_RT_REPORTED_SEC)<=30,
      ,drop=FALSE
    ]
    near$feature_id <- rownames(near)
    fwrite(as.data.table(near[,!vapply(near,is.list,logical(1)),drop=FALSE]),
           file.path(OUT_DIR,"NEARBY_FEATURES_IF_FT01632_NOT_FOUND.csv"))
  }
  stop("Expected exactly one feature row named FT01632; found ",length(hit_idx))
}
fi <- hit_idx[[1L]]
fd_row <- fd[fi,,drop=FALSE]
fd_row$feature_id <- TARGET_FEATURE

# Export scalar feature definition fields only.
scalar_cols <- !vapply(fd_row,is.list,logical(1))
fd_scalar <- fd_row[,scalar_cols,drop=FALSE]
setDT(fd_scalar)
setcolorder(fd_scalar,c("feature_id",setdiff(names(fd_scalar),"feature_id")))
fwrite(fd_scalar,file.path(OUT_DIR,"FT01632_FEATURE_DEFINITION_RAWRT.csv"))

if (!("peakidx" %in% names(fd))) {
  stop(
    "The grouped XCMS featureDefinitions object has no peakidx column. ",
    "Cannot prove which chromatographic peaks form FT01632."
  )
}
member_idx <- suppressWarnings(as.integer(unlist(fd$peakidx[[fi]],use.names=FALSE)))
member_idx <- member_idx[is.finite(member_idx) & member_idx>=1L]
if (!length(member_idx)) {
  stop("FT01632 has an empty peakidx membership vector.")
}

# --------------------------- CHROMPEAK MEMBERSHIP ------------------------------
cp <- as.data.table(xcms::chromPeaks(xdata,msLevel=1L))
if (!nrow(cp)) stop("No chromatographic peaks found in grouped XCMS object.")
cp[, chrom_peak_row := .I]

if (max(member_idx)>nrow(cp)) {
  stop("FT01632 peakidx exceeds chromPeaks row count; object indexing mismatch.")
}
member <- copy(cp[member_idx])
member[, feature_id := TARGET_FEATURE]
member[, sample_code := as.character(mapping$sample_code[as.integer(sample)])]
member[, sample_type := as.character(mapping$sample_type[as.integer(sample)])]
member[, genotype := as.character(mapping$genotype[as.integer(sample)])]
member[, age_months := suppressWarnings(as.numeric(mapping$age_months[as.integer(sample)]))]
member[, sex := as.character(mapping$sex[as.integer(sample)])]
setcolorder(member,c("feature_id","sample_code","sample_type","genotype",
                     "age_months","sex","chrom_peak_row",
                     setdiff(names(member),c("feature_id","sample_code","sample_type",
                                              "genotype","age_months","sex","chrom_peak_row"))))
fwrite(member,file.path(OUT_DIR,"FT01632_GROUPED_MEMBER_CHROMPEAKS.csv"))

# ---------------------- ALL SAME-MASS PEAKS NEAR BOTH RTs -----------------------
if (!("mz" %in% names(cp)) || !("rt" %in% names(cp)) || !("sample" %in% names(cp))) {
  stop("chromPeaks lacks one or more required columns: mz, rt, sample.")
}
cp[, ppm_error_vs_target := (as.numeric(mz)-TARGET_MZ)/TARGET_MZ*1e6]
cp[, sample_code := as.character(mapping$sample_code[as.integer(sample)])]
cp[, sample_type := as.character(mapping$sample_type[as.integer(sample)])]
cp[, genotype := as.character(mapping$genotype[as.integer(sample)])]
cp[, age_months := suppressWarnings(as.numeric(mapping$age_months[as.integer(sample)]))]
cp[, is_FT01632_member := chrom_peak_row %in% member_idx]

same_mass <- cp[
  is.finite(ppm_error_vs_target) &
    abs(ppm_error_vs_target)<=MZ_WINDOW_PPM &
    is.finite(as.numeric(rt)) &
    as.numeric(rt)>=RT_INSPECTION_MIN &
    as.numeric(rt)<=RT_INSPECTION_MAX
]
fwrite(same_mass,
       file.path(OUT_DIR,"SAME_MASS_CHROMPEAKS_90_125_SEC_ALL_SAMPLES.csv"))

# -------------------------- JOIN C3 EIC APEX ----------------------------------
if (file.exists(C3_SAMPLE_SUMMARY)) {
  c3 <- fread(C3_SAMPLE_SUMMARY)
  if (!all(c("sample_code","apex_rt_sec") %in% names(c3))) {
    stop("C3 per-sample summary lacks sample_code/apex_rt_sec.")
  }

  # For each sample, find the FT01632 member peak closest to the C3 raw EIC apex.
  member_join <- merge(
    member,
    c3[,.(sample_code,apex_rt_sec,apex_intensity=max_eic_5ppm,
          eic_apex_ppm_error=ppm_error_at_apex)],
    by="sample_code",all.x=TRUE,sort=FALSE
  )
  member_join[, delta_member_peak_to_eic_apex_sec :=
                as.numeric(rt)-as.numeric(apex_rt_sec)]
  fwrite(member_join,
         file.path(OUT_DIR,"FT01632_MEMBER_PEAKS_JOINED_TO_C3_EIC.csv"))

  # Per-sample summary of membership vs the EIC apex.
  per_sample <- member_join[
    ,
    .(
      n_FT01632_member_peaks=.N,
      member_rt_median_sec=median(as.numeric(rt),na.rm=TRUE),
      member_rt_min_sec=min(as.numeric(rt),na.rm=TRUE),
      member_rt_max_sec=max(as.numeric(rt),na.rm=TRUE),
      member_mz_median=median(as.numeric(mz),na.rm=TRUE),
      member_apex_nearest_to_EIC_sec=as.numeric(rt[which.min(abs(delta_member_peak_to_eic_apex_sec))]),
      nearest_member_minus_EIC_apex_sec=as.numeric(
        delta_member_peak_to_eic_apex_sec[which.min(abs(delta_member_peak_to_eic_apex_sec))]
      ),
      any_member_within_3s_of_EIC_apex=any(
        abs(delta_member_peak_to_eic_apex_sec)<=3,na.rm=TRUE
      ),
      eic_apex_rt_sec=as.numeric(apex_rt_sec[1L]),
      eic_apex_intensity=as.numeric(apex_intensity[1L])
    ),
    by=.(sample_code,sample_type,genotype,age_months)
  ]
  fwrite(per_sample,file.path(OUT_DIR,"FT01632_SAMPLE_LEVEL_MEMBERSHIP_VS_EIC.csv"))
} else {
  log_msg("C3 per-sample summary not found; membership outputs exported without C3 join.")
}

# ----------------------------- SUMMARY REPORT ---------------------------------
feature_mz <- if ("mzmed" %in% names(fd_row)) as.numeric(fd_row$mzmed) else NA_real_
feature_rt <- if ("rtmed" %in% names(fd_row)) as.numeric(fd_row$rtmed) else NA_real_
member_rt_median <- median(as.numeric(member$rt),na.rm=TRUE)
member_rt_range <- range(as.numeric(member$rt),na.rm=TRUE)
member_mz_median <- median(as.numeric(member$mz),na.rm=TRUE)

n_member_around_98 <- sum(abs(as.numeric(member$rt)-EIC_APEX_EXPECTED_SEC)<=3,na.rm=TRUE)
n_member_around_118 <- sum(abs(as.numeric(member$rt)-FEATURE_RT_REPORTED_SEC)<=3,na.rm=TRUE)
n_same_mass_98 <- sum(abs(as.numeric(same_mass$rt)-EIC_APEX_EXPECTED_SEC)<=3,na.rm=TRUE)
n_same_mass_118 <- sum(abs(as.numeric(same_mass$rt)-FEATURE_RT_REPORTED_SEC)<=3,na.rm=TRUE)
n_same_mass_98_member <- sum(
  abs(as.numeric(same_mass$rt)-EIC_APEX_EXPECTED_SEC)<=3 &
    same_mass$is_FT01632_member,na.rm=TRUE
)
n_same_mass_118_member <- sum(
  abs(as.numeric(same_mass$rt)-FEATURE_RT_REPORTED_SEC)<=3 &
    same_mass$is_FT01632_member,na.rm=TRUE
)

report <- c(
  "HILIC-HIP-POS FT01632 feature-membership audit",
  paste0("Completed: ",format(Sys.time(),"%Y-%m-%d %H:%M:%S")),
  paste0("Grouped object: ",GROUPED_RDS),
  "Pipeline provenance: HILIC_HIP_POS_XCMS_FULL_v1.0.2.R",
  "DO_OBIWARP_ALIGNMENT = FALSE; feature RTs are RAW_RT, not Obiwarp-adjusted.",
  "No raw mzXML was opened. No XCMS operation that changes the object was run.",
  "",
  paste0("Feature ID: ",TARGET_FEATURE),
  paste0("Feature mzmed: ",feature_mz),
  paste0("Feature rtmed: ",feature_rt),
  paste0("Feature membership peak count: ",length(member_idx)),
  paste0("Median RT of member chromPeaks: ",round(member_rt_median,4)),
  paste0("Range RT of member chromPeaks: ",
         paste(round(member_rt_range,4),collapse=" to ")),
  paste0("Median m/z of member chromPeaks: ",round(member_mz_median,6)),
  "",
  paste0("Member peaks within ±3 sec of raw EIC apex (~98.8 s): ",n_member_around_98),
  paste0("Member peaks within ±3 sec of reported feature RT (117.646 s): ",n_member_around_118),
  paste0("All same-mass XCMS peaks within ±10 ppm and 90-125 s: ",nrow(same_mass)),
  paste0("Same-mass peaks within ±3 sec of 98.8 s: ",n_same_mass_98),
  paste0("Same-mass peaks within ±3 sec of 117.646 s: ",n_same_mass_118),
  paste0("Among those, FT01632 member peaks near 98.8 s: ",n_same_mass_98_member),
  paste0("Among those, FT01632 member peaks near 117.646 s: ",n_same_mass_118_member),
  "",
  "Decision guide:",
  "A. If FT01632 member chromPeaks cluster near 117.646 s, but the C3 EIC apex",
  "   is near 98.8 s and same-mass peaks near 98.8 s are NOT FT01632 members,",
  "   then the 98.8-s EIC peak is a separate co-isobaric chromatographic signal;",
  "   FT01632 remains the feature at ~117.646 s and C3's global-window apex",
  "   must not be used to relabel it.",
  "B. If FT01632 member chromPeaks cluster near 98.8 s, then the exported",
  "   feature rtmed / row mapping is inconsistent and must be investigated.",
  "C. If FT01632 member peaks occur in both regions, inspect per-sample",
  "   multiplicity and feature membership; do not collapse them into one identity.",
  "",
  "This audit determines feature-to-peak membership only. It does not confirm",
  "nicotinamide identity. MS2 scans were absent in the scan-header audit."
)
writeLines(report,file.path(OUT_DIR,"FT01632_FEATURE_MEMBERSHIP_AUDIT_REPORT.txt"),
           useBytes=TRUE)

log_msg("Audit complete. Feature membership exported. No reprocessing performed.")
cat("\nCompleted. Output directory:\n",OUT_DIR,"\n",sep="")
