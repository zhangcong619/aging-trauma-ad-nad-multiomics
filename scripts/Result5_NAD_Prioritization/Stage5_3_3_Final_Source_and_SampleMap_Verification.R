# Stage 5.3.3 — Result 1 source and sample-map validation
# No model refitting, raw matrix processing, H5AD reading or pseudobulk extraction.
options(stringsAsFactors=FALSE, scipen=999)
ROOT <- "@AD8_ROOT@"
ZIP_FILE <- file.path(ROOT,"Result1_Upload_Package_20261122_081132.zip")
OUT_DIR <- file.path(ROOT,"Stage5_3_3_Final_Verification")
dir.create(OUT_DIR,recursive=TRUE,showWarnings=FALSE)
if (!file.exists(ZIP_FILE)) stop("Missing Result1_Upload_Package_20261122_081132.zip in @AD8_ROOT@")
if (!requireNamespace("readxl",quietly=TRUE)) install.packages("readxl",repos="https://cloud.r-project.org")
suppressPackageStartupMessages(library(readxl))
z <- unzip(ZIP_FILE,list=TRUE)$Name
zn <- tolower(gsub("\\\\","/",z))
pick <- function(pattern) {
  h <- which(grepl(pattern,zn))
  if(length(h)!=1L) stop("Expected one ZIP entry for pattern: ",pattern,"; found ",length(h))
  z[h]
}
read_zip_csv <- function(pattern) {
  f <- pick(pattern)
  read.csv(unz(ZIP_FILE,f),check.names=FALSE,stringsAsFactors=FALSE)
}
# Read the primary Result 1 workbook.
xlsx_entry <- pick("result1_r_analysis/07_tables/result1_all_tables\\.xlsx$")
tmp <- tempfile("stage533_");dir.create(tmp)
unzip(ZIP_FILE,files=xlsx_entry,exdir=tmp)
xlsx_file <- list.files(tmp,pattern="Result1_all_tables\\.xlsx$",recursive=TRUE,full.names=TRUE)[1]
pp <- read_excel(xlsx_file,sheet="PAMPer_prot_contrasts")
pp$feature_clean <- gsub("[\\r\\n]+"," ",as.character(pp$feature_id))
sel <- grepl("3-hydroxyanthranilate|Nicotinamide phosphoribosyltransferase|ADP-ribosyl cyclase/cyclic ADP-ribose hydrolase [12]|sirtuin-2|Kynureninase",
             pp$feature_clean,ignore.case=TRUE) & pp$contrast %in% c("24h - ED","72h - ED")
prot <- as.data.frame(pp[sel,])
if(nrow(prot)!=12L) stop("Expected 12 selected PAMPer protein contrasts; found ",nrow(prot))
prot$fold_change <- 2^prot$estimate
if(any(!is.finite(prot$p.value)) || any(prot$p.value<=0) ||
   any(prot$q_BH_global<=0) || any(prot$q_BH_within_contrast<=0))
  stop("Missing/zero P or q values in selected PAMPer protein contrasts.")
haao <- prot[grepl("3-hydroxyanthranilate",prot$feature_clean,ignore.case=TRUE),]
haao <- haao[match(c("24h - ED","72h - ED"),haao$contrast),]
if(nrow(haao)!=2L || max(abs(haao$fold_change-c(1.712375222587753,1.910734897085619)))>1e-10)
  stop("HAAO fold-change source validation failed.")
# Sample-map checks.
combat_map <- read_zip_csv("combat_processed__14__sample_map\\.csv$")
pamper_met <- read_zip_csv("pamper_processed__sample_map\\.csv$")
pamper_p12 <- read_zip_csv("pamper_processed__12__sample_map\\.csv$")
pamper_p19 <- read_zip_csv("pamper_processed__19__sample_map\\.csv$")
pamper_p26 <- read_zip_csv("pamper_processed__26__sample_map\\.csv$")
pair <- read_zip_csv("result1_r_analysis/01_input_validation/pamper_proteomics_subject_timepoint_pairing_audit\\.csv$")
qc_flag <- as.character(pamper_p19$qc_flag)
checks <- data.frame(
  check=c("COMBAT map rows","COMBAT unique subject IDs","PAMPer metabolomics map rows",
          "PAMPer metabolomics verified subject IDs","PAMPer metabolomics unique participant tokens",
          "PAMPer SOMA __12 rows","PAMPer SOMA __19 rows","PAMPer __12/__19 shared sample IDs",
          "PAMPer __19 PASS rows","PAMPer __19 FLAG rows","PAMPer subjects with 3 timepoints"),
  observed=c(nrow(combat_map),length(unique(na.omit(combat_map$subject_id))),
             nrow(pamper_met),sum(!is.na(pamper_met$subject_id) & nzchar(trimws(as.character(pamper_met$subject_id)))),
             length(unique(trimws(as.character(pamper_met$participant_token))[!is.na(pamper_met$participant_token) & nzchar(trimws(as.character(pamper_met$participant_token)))])),
             nrow(pamper_p12),nrow(pamper_p19),
             length(intersect(as.character(pamper_p12$sample_id),as.character(pamper_p19$sample_id))),
             sum(toupper(qc_flag)=="PASS",na.rm=TRUE),sum(toupper(qc_flag)=="FLAG",na.rm=TRUE),
             sum(pair$n_distinct_timepoints==3,na.rm=TRUE))
)
write.csv(prot,file.path(OUT_DIR,"PAMPer_Protein_FullPrecision_Verified.csv"),row.names=FALSE)
write.csv(checks,file.path(OUT_DIR,"Sample_Map_Verification_Summary.csv"),row.names=FALSE)
log <- c("Stage 5.3.3 source verification completed.",
         paste("Result1 workbook:",xlsx_file),
         paste("PAMPer protein contrasts:",nrow(prot)),
         paste("HAAO exact fold changes:",paste(signif(haao$fold_change,10),collapse=", ")),
         paste("COMBAT map rows:",nrow(combat_map)),
         paste("PAMPer metabolomics rows:",nrow(pamper_met)),
         paste("PAMPer metabolomics verified subject IDs:",sum(!is.na(pamper_met$subject_id) & nzchar(trimws(as.character(pamper_met$subject_id))))),
         paste("PAMPer __19 PASS/FLAG:",sum(toupper(qc_flag)=="PASS",na.rm=TRUE),"/",sum(toupper(qc_flag)=="FLAG",na.rm=TRUE)),
         "No upstream model refitting or raw-data reprocessing was performed.")
writeLines(log,file.path(OUT_DIR,"R_Verification_Log.txt"))
unlink(tmp,recursive=TRUE)
cat(paste(log,collapse="\\n"),"\\n")
