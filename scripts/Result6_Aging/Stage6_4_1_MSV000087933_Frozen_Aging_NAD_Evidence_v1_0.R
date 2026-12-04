# ============================================================================
# Result 6 | Stage 6.4.1 v1.0
# Frozen Young-versus-Aged brain NAD-associated MS1 evidence consolidation
# Copy this script to @AD8_ROOT@ and execute:
# source("@AD8_ROOT@/Stage6_4_1_MSV000087933_Frozen_Aging_NAD_Evidence_v1_0.R", encoding="UTF-8")
#
# INPUTS: saved Result 2 Stage1.5.3 NAD candidate evidence (54 features)
#         and Stage1.5.1 verified sample-level metadata (20 bio + 2 blanks).
# NO raw mzML, XCMS, new inferential tests, new metabolite identifications.
# No claim of absolute NAD concentrations or a NADPH/NADP+ molar ratio.
# ============================================================================
options(stringsAsFactors=FALSE, scipen=999)
ROOT <- "@AD8_ROOT@"
R2 <- file.path(ROOT, "Result2_AD_Global_Metabolic_Remodeling")
SRC153 <- file.path(R2, "Stage1_3_2_2_1_5_3_Aging_associated_NAD_Metabolic_Remodeling_Final_Evidence_Synthesis_v1_0")
SRC151 <- file.path(R2, "Stage1_3_2_2_1_5_1_Targeted_NADPH_Chromatographic_Validation_v1_0_2")
OUT <- file.path(ROOT, "Result6_Aging_Associated_Modulation", "Stage6_4_1_MSV000087933_Frozen_Aging_NAD_Evidence_v1_0")
for (d in c("00_audit", "01_age_candidate_evidence", "02_figures", "03_report")) {
  dir.create(file.path(OUT, d), recursive=TRUE, showWarnings=FALSE)
}
LOG <- file.path(OUT, "03_report", "STAGE6_4_1_EXECUTION_LOG.txt")
if (file.exists(LOG)) file.remove(LOG)
logmsg <- function(...) {
  msg <- paste(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), paste0(..., collapse=""), sep=" | ")
  cat(msg, "\n")
  cat(msg, "\n", file=LOG, append=TRUE)
}
writecsv <- function(x, directory, filename) {
  utils::write.csv(as.data.frame(x), file=file.path(OUT, directory, filename),
                   row.names=FALSE, na="", fileEncoding="UTF-8")
}
stopmsg <- function(...) {
  logmsg("STOP: ", ...)
  writeLines(paste0(..., collapse=""), file.path(OUT,"03_report","STOP_REPORT.txt"))
  stop(paste0(..., collapse=""), call.=FALSE)
}
read_required <- function(path) {
  if (!file.exists(path)) stopmsg("Required frozen source missing: ", path,
    ". Extract the completed Result2 Stage1.5.3 and Stage1.5.1 output folders under @AD8_ROOT@/Result2_AD_Global_Metabolic_Remodeling/.")
  utils::read.csv(path, check.names=FALSE, stringsAsFactors=FALSE, fileEncoding="UTF-8")
}
num <- function(x) suppressWarnings(as.numeric(as.character(x)))
require_fields <- function(x, names_needed, label) {
  miss <- setdiff(names_needed, names(x))
  if (length(miss)) stopmsg(label, " missing columns: ", paste(miss,collapse=", "))
}

logmsg("Stage6.4.1 initiated. Saved evidence only; no XCMS or new inferential fitting.")
files <- c(
  all54 = file.path(SRC153,"01_FINAL_EVIDENCE","ALL_54_FEATURE_FINAL_EVIDENCE.csv"),
  redox = file.path(SRC153,"01_FINAL_EVIDENCE","DIRECT_NAD_REDOX_POOL_EVIDENCE.csv"),
  compound = file.path(SRC153,"01_FINAL_EVIDENCE","NAD_PATHWAY_COMPOUND_EVIDENCE.csv"),
  modules = file.path(SRC153,"02_PATHWAY_MODULES","PATHWAY_MODULE_FINAL_SYNTHESIS.csv"),
  qc = file.path(SRC153,"03_ROBUSTNESS","FINAL_ROBUSTNESS_AUDIT.csv"),
  mouse_samples = file.path(SRC151,"01_SAMPLE_LEVEL","TARGETED_EIC_SAMPLE_METRICS.csv")
)
manifest <- data.frame(source_name=names(files),path=unname(files),exists=file.exists(files),
                       size_bytes=as.numeric(file.info(files)$size), stringsAsFactors=FALSE)
writecsv(manifest,"00_audit","01_FROZEN_INPUT_MANIFEST.csv")
if (!all(manifest$exists)) stopmsg("One or more exact frozen source files are missing; see 00_audit/01_FROZEN_INPUT_MANIFEST.csv")
all54 <- read_required(files[["all54"]])
redox <- read_required(files[["redox"]])
compounds <- read_required(files[["compound"]])
modules <- read_required(files[["modules"]])
qc <- read_required(files[["qc"]])
samp <- read_required(files[["mouse_samples"]])
require_fields(all54,c("feature_id","compound_candidates","fold_change_aged_vs_young",
  "welch_p","welch_FDR_BH_54","CI95_log2FC_low","CI95_log2FC_high",
  "bio_shape_supported_n","corrected_blank_evidence_class","feature_disposition"),"ALL_54")
require_fields(redox,c("feature_id","analyte","fold_change_aged_vs_young",
  "welch_FDR_BH_54","CI95_log2FC_low","CI95_log2FC_high"),"DIRECT_REDOX")
require_fields(samp,c("sample_id","sample_type","group"),"SAMPLE_METRICS")
if (nrow(all54)!=54L || anyDuplicated(all54$feature_id))
  stopmsg("Frozen candidate family must contain exactly 54 unique features; observed ",nrow(all54))
expected_redox <- c("FT12073","FT12364","FT12094","FT12387","FT13109","FT13386","FT13135","FT13416")
if (!setequal(as.character(redox$feature_id),expected_redox) || nrow(redox)!=8L)
  stopmsg("Eight direct-pool candidate feature identities do not match the frozen registry.")
if (!all(redox$feature_id %in% all54$feature_id))
  stopmsg("Redox candidates are not completely contained in the 54-feature registry.")

# Count biological SAMPLES, not repeated sample-feature EIC rows.
smap <- unique(data.frame(sample_id=as.character(samp$sample_id),
                          sample_type=trimws(as.character(samp$sample_type)),
                          group=trimws(as.character(samp$group)),stringsAsFactors=FALSE))
if (anyDuplicated(smap$sample_id))
  stopmsg("One or more sample IDs have contradictory sample-type or age-group metadata.")
bio <- smap[smap$sample_type=="Biological",,drop=FALSE]
blank <- smap[smap$sample_type=="Blank",,drop=FALSE]
counts <- table(factor(bio$group, levels=c("Young","Aged")))
if (nrow(bio)!=20L || nrow(blank)!=2L || any(as.integer(counts)!=10L) ||
    any(!bio$group %in% c("Young","Aged")))
  stopmsg("Sample gate failed: expected Young=10, Aged=10, Blank=2; observed Young=",
          counts[["Young"]],", Aged=",counts[["Aged"]],", Blank=",nrow(blank))
writecsv(smap,"00_audit","02_VERIFIED_SAMPLE_GROUPS.csv")

# Quantitative effects remain those frozen in Result2 Stage1.5.3.
for (cn in c("fold_change_aged_vs_young","welch_p","welch_FDR_BH_54",
             "CI95_log2FC_low","CI95_log2FC_high","bio_shape_supported_n")) {
  if (cn %in% names(all54)) all54[[cn]] <- num(all54[[cn]])
  if (cn %in% names(redox)) redox[[cn]] <- num(redox[[cn]])
}
n_testable <- sum(is.finite(all54$welch_p))
n_fdr <- sum(is.finite(all54$welch_FDR_BH_54) & all54$welch_FDR_BH_54<0.05)
# Audit historical numbers rather than silently changing the Result2 conclusion.
if (n_testable!=40L || n_fdr!=6L) {
  writecsv(data.frame(observed_testable=n_testable,expected_testable=40L,
                      observed_FDR=n_fdr,expected_FDR=6L),
           "00_audit","03_FROZEN_DISCOVERY_COUNT_DISCREPANCY.csv")
  stopmsg("Frozen Result2 candidate-family count differs from the recorded baseline: testable=",
          n_testable,", FDR_hits=",n_fdr,"; investigate source version before Result6 synthesis.")
}
redox$analyte <- as.character(redox$analyte)
redox <- redox[match(expected_redox,redox$feature_id),,drop=FALSE]
redox$log2FC <- log2(redox$fold_change_aged_vs_young)
redox$FDR05_within_54_candidates <- is.finite(redox$welch_FDR_BH_54) & redox$welch_FDR_BH_54<0.05
redox$evidence_boundary <- ifelse(redox$feature_id=="FT13109",
  "Strongest age-associated NADP+ compatible ion; 18/20 shape support; still MS1 only",
  ifelse(redox$feature_id=="FT13135",
  "Age-associated NADPH-compatible ion; chromatographic shape support only 8/20",
  ifelse(redox$analyte=="NAD+",
  "NAD+ compatible ion; no corrected age difference in frozen candidate screen",
  "Supporting MS1 ion; check adduct, blank and peak-shape limitations")))
redox$identity_confidence <- "MS1 candidate only; no authentic standard or diagnostic MS/MS established"
writecsv(redox,"01_age_candidate_evidence","01_DIRECT_REDOX_MS1_CANDIDATE_EVIDENCE.csv")
writecsv(all54,"01_age_candidate_evidence","02_ALL_54_FROZEN_CANDIDATES.csv")
writecsv(compounds,"01_age_candidate_evidence","03_COMPOUND_LEVEL_QUALIFICATIONS.csv")
writecsv(modules,"01_age_candidate_evidence","04_PATHWAY_LEVEL_QUALIFICATIONS.csv")
writecsv(qc,"00_audit","04_QUALITY_SENSITIVITY_SOURCE_AUDIT.csv")

# Two manuscript-safe statistical figures from frozen data only.
save_three <- function(stem,fun,w=10,h=6.2) {
  targets <- c(pdf=file.path(OUT,"02_figures",paste0(stem,".pdf")),
               png=file.path(OUT,"02_figures",paste0(stem,"_300dpi.png")),
               tiff=file.path(OUT,"02_figures",paste0(stem,"_600dpi.tiff")))
  for (ext in names(targets)) {
    if (ext=="pdf") grDevices::pdf(targets[[ext]],width=w,height=h,useDingbats=FALSE)
    if (ext=="png") grDevices::png(targets[[ext]],width=w,height=h,units="in",res=300,bg="white")
    if (ext=="tiff") grDevices::tiff(targets[[ext]],width=w,height=h,units="in",res=600,
                                    compression="lzw",bg="white")
    tryCatch(fun(), finally=grDevices::dev.off())
  }
}
plot_redox <- function() {
  old <- par(no.readonly=TRUE);on.exit(par(old),add=TRUE)
  par(mar=c(4.5,10.5,3.0,1.6),family="sans")
  y <- rev(seq_len(nrow(redox)))
  lim <- range(c(redox$CI95_log2FC_low,redox$CI95_log2FC_high,0),finite=TRUE)
  pad <- max(0.18,diff(lim)*0.10)
  lim <- lim+c(-pad,pad)
  plot(NA,xlim=lim,ylim=c(.4,8.8),xlab="Aged vs Young log2 fold contrast (95% CI)",
       ylab="",yaxt="n",bty="n",main="NAD-associated mouse-brain MS1 features | frozen evidence")
  abline(v=0,lty=2,col="#9AA8B2",lwd=1.2)
  abline(h=seq(.5,8.5,1),col="#EFF2F4",lwd=.7)
  cols <- c("NAD+"="#405C78","NADH"="#748EAA","NADP+"="#008A85","NADPH"="#C77D50")
  col <- cols[redox$analyte]
  segments(redox$CI95_log2FC_low,y,redox$CI95_log2FC_high,y,col=col,lwd=2.3)
  points(redox$log2FC,y,pch=ifelse(redox$FDR05_within_54_candidates,19,21),
         bg=ifelse(redox$FDR05_within_54_candidates,col,"white"),col=col,cex=1.45,lwd=1.65)
  axis(2,at=y,labels=paste0(redox$analyte,"  |  ",redox$feature_id),las=1,cex.axis=.9,tick=FALSE)
  mtext("BH q values calculated within the frozen 54-feature candidate family (40 testable).",side=1,line=3.25,cex=.72,col="#526779")
  legend("topright",bty="n",legend=c("FDR < 0.05","Not FDR significant"),pch=c(19,21),pt.bg=c("#008A85","white"),col="#405C78",cex=.82)
}
save_three("01_DIRECT_NAD_POOL_EVIDENCE",plot_redox,10,5.8)
plot_family <- function() {
  old<-par(no.readonly=TRUE);on.exit(par(old),add=TRUE)
  par(mar=c(4.5,4.5,3.0,1.2),family="sans")
  x<-log2(all54$fold_change_aged_vs_young)
  q<-all54$welch_FDR_BH_54
  ok<-is.finite(x)&is.finite(q)&q>0
  if(sum(ok)<3L){plot.new();text(.5,.5,"Insufficient testable features for display");return(invisible(NULL))}
  y<--log10(q[ok]);x<-x[ok]
  ids<-as.character(all54$feature_id[ok]);is_redox<-ids%in%expected_redox
  plot(x,y,pch=ifelse(is_redox,19,21),bg=ifelse(is_redox,"#008A85","#C7D4DD"),
       col=ifelse(is_redox,"#006F71","#758B99"),cex=ifelse(is_redox,1.2,.84),
       xlab="Aged vs Young log2 fold contrast",ylab="-log10(BH q)",bty="n",
       main="Frozen 54-feature MS1 candidate screen | 40 testable")
  abline(h=-log10(.05),lty=2,col="#AD6173")
  abline(v=0,lty=3,col="#9AA8B2")
  id_labs<-which(is_redox)
  if(length(id_labs)) text(x[id_labs],y[id_labs],labels=ids[id_labs],pos=3,cex=.58,col="#315C67")
  mtext("Chemical identity remains candidate-level; q values are not omics-wide across 14,902 features.",side=1,line=3.15,cex=.70,col="#526779")
}
save_three("02_CANDIDATE_FAMILY_EVIDENCE_LANDSCAPE",plot_family,8.5,5.9)

# No cross-species effect pooling or causal claims.
base_q <- function(id) {
  ix<-match(id,redox$feature_id)
  if (is.na(ix)) return("NA")
  formatC(redox$welch_FDR_BH_54[ix],format="fg",digits=5)
}
base_fc <- function(id) {
  ix<-match(id,redox$feature_id)
  if (is.na(ix)) return("NA")
  formatC(redox$fold_change_aged_vs_young[ix],format="fg",digits=4)
}
report <- c(
  "RESULT 6 | Stage 6.4.1 | Frozen MSV000087933 aging-brain candidate evidence",
  paste0("Completed: ",format(Sys.time(),"%Y-%m-%d %H:%M:%S")),
  "Source: Result2 Stage1.5.3 frozen synthesis + Stage1.5.1 verified EIC sample metadata.",
  "Design: steady-state positive-ion mouse brain; 10 Young, 10 Aged biological samples; 2 blanks.",
  paste0("Candidate family: 54 MS1 features, ",n_testable," testable, ",n_fdr," FDR-significant within 54-candidate family."),
  paste0("NAD+ primary FT12073: aged/young FC=",base_fc("FT12073"),"; BH q=",base_q("FT12073"),"."),
  paste0("NADH primary FT12094: aged/young FC=",base_fc("FT12094"),"; BH q=",base_q("FT12094"),"."),
  paste0("NADP+ primary FT13109: aged/young FC=",base_fc("FT13109"),"; BH q=",base_q("FT13109"),"; 18/20 shape support reported in frozen record."),
  paste0("NADPH-associated FT13135: aged/young FC=",base_fc("FT13135"),"; BH q=",base_q("FT13135"),"; only 8/20 shape support."),
  "Interpretation: phosphorylated NAD-associated MS1 candidates show age-related signal changes; chemical identity unconfirmed.",
  "Evidence boundaries: NAD(H) molar pools, NADPH/NADP+ molar ratio, enzyme activity, flux and causality NOT established.",
  "The 54 candidate-family FDR is not an untargeted 14,902-feature-wide FDR.",
  "These biological samples belong to the same public study reused in Result2: not independent replication.",
  "A Young-versus-Aged mouse contrast is NOT a human Age-by-Disease interaction.",
  "No XCMS, MS/MS, raw EIC, feature test, or post hoc chemical reassignment repeated here."
)
writeLines(report,file.path(OUT,"03_report","STAGE6_4_1_SCIENTIFIC_SUMMARY.txt"),useBytes=TRUE)
writeLines("COMPLETE",file.path(OUT,"03_report","RUN_STATUS.txt"),useBytes=TRUE)
logmsg("COMPLETE Stage6.4.1; verified Young=10 Aged=10 Blank=2; 54 candidates; ",n_testable,
       " testable; ",n_fdr," significant within 54-candidate BH family. Output: ",OUT)
