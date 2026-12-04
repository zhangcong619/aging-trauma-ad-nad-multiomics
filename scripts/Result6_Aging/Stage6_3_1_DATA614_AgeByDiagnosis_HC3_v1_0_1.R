# ============================================================================
# Result 6 | Stage 6.3.1  DATA614 age-by-diagnosis interaction
# Version 1.0.1 | 2026-11-23  (syntax repair; unchanged primary HC3 specification)
# Primary: donor/sample-level 212 x 607 frozen metabolite feature matrix.
# NO re-estimation of frozen feature networks, no cross-disease meta-analysis.
# Conservative HC3 robust omnibus interaction test + predeclared sensitivity.
# Source directly from @AD8_ROOT@/ after copying this script to @AD8_ROOT@/.
# ============================================================================
options(stringsAsFactors = FALSE, scipen = 999)
ROOT <- "@AD8_ROOT@"
DATA_DIR <- file.path(ROOT,"Data_Organized_By_Dataset_20261110_v2","AD_processed_DATA614")
OUT <- file.path(ROOT,"Result6_Aging_Associated_Modulation","Stage6_3_1_DATA614_AgeByDiagnosis_HC3_v1_0_1")
for (nm in c("00_input_gate","01_primary_all607","02_sensitivity","03_frozen_module_scores","04_figures","05_report"))
  dir.create(file.path(OUT,nm),recursive=TRUE,showWarnings=FALSE)
LOG <- file.path(OUT,"05_report","EXECUTION_LOG.txt")
writeLines(character(),LOG)
logit <- function(...) {
  s<-paste(format(Sys.time(),"%Y-%m-%d %H:%M:%S"),"|",paste0(...,collapse=""))
  cat(s,"\n");cat(s,"\n",file=LOG,append=TRUE)
}
write_csv <- function(x,path) utils::write.csv(x,path,row.names=FALSE,na="")
stop_audit <- function(message) {
  writeLines(paste("BLOCKED",message,sep="\n"),file.path(OUT,"05_report","RUN_STATUS.txt"))
  logit("BLOCKED: ",message)
  stop(message,call.=FALSE)
}
parse_dx <- function(x) {
 z<-gsub("[^a-z0-9]","",tolower(trimws(as.character(x))))
 out<-rep(NA_character_,length(z))
 out[z %in% c("control","hc","healthycontrol","normal") ]<-"Control"
 out[z %in% c("mci","mildcognitiveimpairment") ]<-"MCI"
 out[z %in% c("ad","alzheimersdisease","alzheimerdisease") ]<-"AD"
 out
}
as_true <- function(x) {
 if(is.logical(x)) return(!is.na(x)&x)
 z<-tolower(trimws(as.character(x)))
 !is.na(z)&z %in% c("true","t","1","yes","y")
}
require_existing <- function(path) if (!file.exists(path)) stop_audit(paste("Required frozen input missing:",path))
logit("Stage 6.3.1 v1.0.1 start; frozen DATA614 identity gate, then HC3 interaction models")
mpath<-file.path(DATA_DIR,"AD_processed_DATA614__primary_matrix.rds")
spath<-file.path(DATA_DIR,"AD_processed_DATA614__sample_map.csv")
for(p in c(mpath,spath))require_existing(p)
X<-readRDS(mpath)
X<-as.matrix(X)
if (!is.numeric(X)) stop_audit("Primary RDS matrix is not numeric; no automatic coercion allowed.")
if(!identical(dim(X),c(212L,607L))) stop_audit(paste("Expected 212x607; observed",paste(dim(X),collapse="x")))
if(is.null(rownames(X))||is.null(colnames(X)))stop_audit("Matrix requires sample rownames and feature colnames")
rownames(X)<-as.character(rownames(X));colnames(X)<-as.character(colnames(X))
if(anyDuplicated(rownames(X))||anyDuplicated(colnames(X)))stop_audit("Duplicate sample or feature identifier")
if(any(!is.finite(X)))stop_audit("Non-finite matrix entry; investigate preprocessing provenance")
meta<-utils::read.csv(spath,check.names=FALSE,stringsAsFactors=FALSE,fileEncoding="UTF-8-BOM")
required<-c("sample_id","subject_id","Age","Sex")
if(!all(required %in% names(meta)))stop_audit("Sample map missing sample_id, subject_id, Age or Sex")
meta$sample_id<-as.character(meta$sample_id)
if(nrow(meta)!=212L || anyNA(meta$sample_id) || anyDuplicated(meta$sample_id))stop_audit("Sample map must contain exactly 212 unique nonmissing sample IDs")
if(!setequal(meta$sample_id,rownames(X)))stop_audit("Metabolomics matrix and sample_map do not have identical sample-ID sets")
meta<-meta[match(rownames(X),meta$sample_id),,drop=FALSE]
if(!identical(meta$sample_id,rownames(X)))stop_audit("Sample order matching failed")
if (anyNA(meta$subject_id) || anyDuplicated(as.character(meta$subject_id))) {
 stop_audit("Expected 212 unique subject IDs; study potential longitudinal/nonindependent samples before fitting")
}
if("subject_key_verified" %in% names(meta)) {
 if(!all(as_true(meta$subject_key_verified)))stop_audit("Some subject_key_verified flags are false or missing")
}
if("is_qc" %in% names(meta)) {
 if(any(as_true(meta$is_qc)))stop_audit("QC samples in frozen 212 rows; do not silently remove")
}
dx_col<-if("Diagnostic" %in% names(meta))"Diagnostic" else if("group" %in% names(meta))"group" else NA_character_
if(is.na(dx_col))stop_audit("Missing Diagnostic/group column")
meta$diagnosis<-parse_dx(meta[[dx_col]])
if(anyNA(meta$diagnosis))stop_audit(paste("Unmapped diagnosis:",paste(unique(meta[[dx_col]][is.na(meta$diagnosis)]),collapse=",")))
meta$diagnosis<-factor(meta$diagnosis,levels=c("Control","MCI","AD"))
counts<-table(meta$diagnosis)
if(!identical(as.integer(counts),c(20L,89L,103L)))stop_audit("Frozen DATA614 group counts not 20 Control/89 MCI/103 AD")
meta$Age<-suppressWarnings(as.numeric(as.character(meta$Age)))
if(any(!is.finite(meta$Age)))stop_audit("Missing/non-numeric age in frozen sample_map")
meta$Sex<-factor(trimws(as.character(meta$Sex)))
if(anyNA(meta$Sex)||nlevels(meta$Sex)<2L)stop_audit("Sex covariate missing or single level")
meta$Age10<-(meta$Age-70)/10
# Confirm the frozen aligned metadata, without substituting metadata provenance.
align_files<-c(
 file.path(ROOT,"Result2_AD_Global_Metabolic_Remodeling","Stage1_3_1_DATA614_Global_Feature_Network","00_INPUT_AUDIT","ALIGNED_DATA614_SAMPLE_METADATA.csv"),
 file.path(ROOT,"Result2_AD_Global_Metabolic_Remodeling","Stage1_3_2_DATA614_Global_Metabolic_Landscape_NAD_Network","00_INPUT_AUDIT","ALIGNED_DATA614_SAMPLE_MAP.csv")
)
audit<-data.frame(source=c("primary_matrix_to_primary_sample_map",basename(align_files)),n=212L,matched_ids=c(TRUE,NA,NA),age_match=c(TRUE,NA,NA),diagnosis_match=c(TRUE,NA,NA),stringsAsFactors=FALSE)
for(i in seq_along(align_files)){
 p<-align_files[i]
 if(!file.exists(p)) next
 z<-utils::read.csv(p,stringsAsFactors=FALSE,check.names=FALSE,fileEncoding="UTF-8-BOM")
 if(!"sample_id" %in% names(z)||anyDuplicated(as.character(z$sample_id)))next
 zz<-z[match(meta$sample_id,as.character(z$sample_id)),,drop=FALSE]
 audit$matched_ids[i+1]<-nrow(z)==212L && !anyNA(zz$sample_id) && identical(as.character(zz$sample_id),meta$sample_id)
 if(isTRUE(audit$matched_ids[i+1])){
  if("Age" %in% names(zz)) {
   aa <- suppressWarnings(as.numeric(as.character(zz$Age)))
   audit$age_match[i+1] <- !anyNA(aa) && identical(aa,as.numeric(meta$Age))
  } else {
   logit("Optional aligned metadata has no Age column; age cross-check unavailable: ",p)
  }
  dx2<-if("Diagnostic" %in% names(zz))"Diagnostic" else if("group" %in% names(zz))"group" else NA_character_
  if(!is.na(dx2)) {
   dd<-parse_dx(zz[[dx2]])
   audit$diagnosis_match[i+1]<-!anyNA(dd) && identical(dd,as.character(meta$diagnosis))
  } else {
   logit("Optional aligned metadata has no diagnostic column; diagnosis cross-check unavailable: ",p)
  }
 }
}
write_csv(audit,file.path(OUT,"00_input_gate","01_SOURCE_CROSSWALK.csv"))
if(any(audit$matched_ids==FALSE,na.rm=TRUE)||any(audit$age_match==FALSE,na.rm=TRUE)||any(audit$diagnosis_match==FALSE,na.rm=TRUE))stop_audit("Inconsistent frozen aligned metadata detected")
meta_export<-data.frame(sample_id=meta$sample_id,subject_id=as.character(meta$subject_id),diagnosis=meta$diagnosis,Age=meta$Age,Sex=meta$Sex)
write_csv(meta_export,file.path(OUT,"00_input_gate","02_VERIFIED_SAMPLE_ORDER.csv"))
by_age<-do.call(rbind,lapply(split(meta,meta$diagnosis),function(z)data.frame(diagnosis=as.character(z$diagnosis[1]),n=nrow(z),min_age=min(z$Age),q25=unname(quantile(z$Age,.25)),median_age=median(z$Age),q75=unname(quantile(z$Age,.75)),max_age=max(z$Age),n_60_80=sum(z$Age>=60&z$Age<=80),n_unique_ages=length(unique(z$Age)))))
write_csv(by_age,file.path(OUT,"00_input_gate","03_DIAGNOSIS_AGE_DISTRIBUTIONS.csv"))
logit("Identity verified 212/212; 607/607 features; diagnosis n Control=20 MCI=89 AD=103")
# Predeclare non-extrapolation age overlap and a second influence sensitivity.
AGE_OVERLAP<-c(60,80)
SEED<-20261123L
# Wald omnibus test for the two disease-specific age-slope interaction terms.
# F approximation = Wald chi-square / 2 with denominator df n-p (HC3).
fit_hc3 <- function(Y,md,analysis_id) {
 D<-stats::model.matrix(~ diagnosis * Age10 + Sex,data=md)
 if(qr(D)$rank<ncol(D))stop_audit(paste(analysis_id,"design rank deficient"))
 term<-grep(":Age10$|^Age10:diagnosis",colnames(D))
 if(length(term)!=2L)stop_audit(paste(analysis_id,"could not identify two interaction columns",paste(colnames(D),collapse=",")))
 age_term<-which(colnames(D)=="Age10")
 if(length(age_term)!=1L)stop_audit("Missing Age10 main term in design")
 invXX<-tryCatch(solve(crossprod(D)),error=function(e)stop_audit(conditionMessage(e)))
 B<-invXX%*%crossprod(D,Y)
 H<-rowSums((D%*%invXX)*D)
 if(any(H>=1-1e-8))stop_audit(paste(analysis_id,"HC3 leverage >=1"))
 E<-Y-D%*%B
 n<-nrow(D);p<-ncol(D);nf<-ncol(Y)
 results<-vector("list",nf)
 for(j in seq_len(nf)) {
  u<-as.numeric(E[,j]/(1-H))
  V<-invXX%*%crossprod(D,D*(u*u))%*%invXX
  iv<-V[term,term,drop=FALSE];vv<-as.numeric(B[term,j]); W<-NA_real_
  if(all(is.finite(iv)) && det(iv)>1e-14 && all(is.finite(vv))) W<-drop(t(vv)%*%solve(iv,vv))
  p_omni<-if(is.finite(W))stats::pf(max(0,W)/2,2,n-p,lower.tail=FALSE) else NA_real_
  c0<-rep(0,ncol(D));c0[age_term]<-1
  c1<-c0;c1[term[1]]<-1
  c2<-c0;c2[term[2]]<-1
  sl<-lapply(list(c0,c1,c2),function(cvec){b<-sum(cvec*B[,j]);se<-sqrt(max(0,drop(t(cvec)%*%V%*%cvec)));c(b=b,se=se,lower=b-stats::qt(.975,n-p)*se,upper=b+stats::qt(.975,n-p)*se)})
  eff<-rbind(sl[[1]],sl[[2]],sl[[3]])
  results[[j]]<-data.frame(feature_id=colnames(Y)[j],analysis_id=analysis_id,n=n,n_control=sum(md$diagnosis=="Control"),n_mci=sum(md$diagnosis=="MCI"),n_ad=sum(md$diagnosis=="AD"),wald_F=W/2,df_num=2,df_denom=n-p,P_age_by_diagnosis=p_omni,
   slope_control_decade=eff[1,1],slope_control_lower95=eff[1,3],slope_control_upper95=eff[1,4],
   slope_mci_decade=eff[2,1],slope_mci_lower95=eff[2,3],slope_mci_upper95=eff[2,4],
   slope_ad_decade=eff[3,1],slope_ad_lower95=eff[3,3],slope_ad_upper95=eff[3,4],
   delta_slope_mci_vs_control=vv[1],delta_slope_ad_vs_control=vv[2],
   leverage_max=max(H),stringsAsFactors=FALSE)
 }
 z<-do.call(rbind,results)
 z$BH_FDR_607<-stats::p.adjust(z$P_age_by_diagnosis,method="BH")
 z$nominal_p05<-is.finite(z$P_age_by_diagnosis)&z$P_age_by_diagnosis<.05
 z$FDR_q05<-is.finite(z$BH_FDR_607)&z$BH_FDR_607<.05
 z[order(z$P_age_by_diagnosis,na.last=TRUE),,drop=FALSE]
}
primary<-fit_hc3(X,meta,"primary_212")
write_csv(primary,file.path(OUT,"01_primary_all607","01_AGE_BY_DIAGNOSIS_HC3_607FEATURES.csv"))
writeLines("COMPLETED_PRIMARY_212",file.path(OUT,"05_report","RUN_STATUS.txt"))
logit("Primary HC3 fit completed; nominal p<0.05: ",sum(primary$nominal_p05),"; FDR q<0.05: ",sum(primary$FDR_q05))
sens_list<-list()
idx<-which(meta$Age>=AGE_OVERLAP[1]&meta$Age<=AGE_OVERLAP[2])
if(length(idx)>0L&&min(table(meta$diagnosis[idx]))>=10L && length(unique(meta$Age[idx]))>5L) {
 sens_list$overlap60_80<-fit_hc3(X[idx,,drop=FALSE],droplevels(meta[idx,,drop=FALSE]),"overlap_age60_80")
 write_csv(sens_list$overlap60_80,file.path(OUT,"02_sensitivity","01_AGE60_80_HC3_607FEATURES.csv"))
 logit("Common age 60-80 sensitivity completed; n=",length(idx),"; FDR hits=",sum(sens_list$overlap60_80$FDR_q05))
} else logit("Common age-window sensitivity not estimable; thresholds not met")
omit<-which(meta$sample_id=="72")
if(length(omit)==1L) {
 ii<-setdiff(seq_len(nrow(meta)),omit)
 sens_list$exclude72<-fit_hc3(X[ii,,drop=FALSE],droplevels(meta[ii,,drop=FALSE]),"exclude_sample72")
 write_csv(sens_list$exclude72,file.path(OUT,"02_sensitivity","02_EXCLUDE_SAMPLE72_HC3_607FEATURES.csv"))
 logit("Predeclared sample72 sensitivity completed; FDR hits=",sum(sens_list$exclude72$FDR_q05))
}
merged<-primary[,c("feature_id","P_age_by_diagnosis","BH_FDR_607","delta_slope_mci_vs_control","delta_slope_ad_vs_control")]
names(merged)<-c("feature_id","P_primary","q_primary","delta_MCI_primary","delta_AD_primary")
for(nm in names(sens_list)) {
 s<-sens_list[[nm]][,c("feature_id","P_age_by_diagnosis","BH_FDR_607","delta_slope_mci_vs_control","delta_slope_ad_vs_control")]
 names(s)<-c("feature_id",paste0("P_",nm),paste0("q_",nm),paste0("delta_MCI_",nm),paste0("delta_AD_",nm))
 merged<-merge(merged,s,by="feature_id",all.x=TRUE,sort=FALSE)
}
write_csv(merged,file.path(OUT,"02_sensitivity","03_PRIMARY_VS_SENSITIVITY_COMPARISON.csv"))
# Frozen corrected module scores: do not recompute or reselect modules.
score_file<-file.path(ROOT,"Result2_AD_Global_Metabolic_Remodeling","Stage1_3_1_ModuleScore_Correction","01_CORRECTED_SCORE_TABLES","DATA614_CORRECTED_PROJECTED_MODULE_SCORES_WIDE.csv")
score_status<-"NOT_AVAILABLE"
if(file.exists(score_file)) {
 tryCatch({
  z<-utils::read.csv(score_file,check.names=FALSE,stringsAsFactors=FALSE)
  if(!"sample_id" %in% names(z))stop("missing sample_id")
  z$sample_id<-as.character(z$sample_id)
  if(anyDuplicated(z$sample_id)||!setequal(z$sample_id,meta$sample_id))stop("score sample IDs do not match 212 primary samples")
  score_cols<-intersect(c("M01","M02"),names(z))
  if(length(score_cols)!=2L){
    candidates<-grep("^(M01|M02)(_|$)",names(z),value=TRUE)
    stop(paste("Module columns not directly identified as M01/M02; available candidates:",paste(candidates,collapse=",")))
  }
  zz<-as.matrix(z[match(meta$sample_id,z$sample_id),score_cols,drop=FALSE])
  storage.mode(zz)<-"numeric"
  if(any(!is.finite(zz))) stop("nonfinite frozen module scores")
  mod<-fit_hc3(zz,meta,"frozen_module_scores_212")
  mod$BH_FDR_607<-NULL
  mod$BH_FDR_2modules<-stats::p.adjust(mod$P_age_by_diagnosis,"BH")
  mod$FDR_q05<-mod$BH_FDR_2modules<.05
  write_csv(mod,file.path(OUT,"03_frozen_module_scores","01_FROZEN_M01_M02_AGE_DIAGNOSIS.csv"))
  score_status<<-"ANALYZED_FROZEN_M01_M02"
  logit("Optional frozen module scores fitted (2 modules; BH within 2).")
 },error=function(e){
  score_status<<-paste("SKIPPED:",conditionMessage(e))
  logit("Frozen module-score step skipped safely: ",conditionMessage(e))
 })
}
writeLines(score_status,file.path(OUT,"03_frozen_module_scores","00_MODULE_SCORE_STATUS.txt"))
# Plots for internal QA and potential supplemental figures. No significance embellishment.
if(requireNamespace("ggplot2",quietly=TRUE)) {
  library(ggplot2)
  p<-ggplot2::ggplot(meta,ggplot2::aes(x=Age,fill=diagnosis))+ggplot2::geom_histogram(binwidth=5,boundary=0,position="identity",alpha=.5,color="white")+ggplot2::facet_wrap(~diagnosis,nrow=1)+ggplot2::theme_bw(base_size=11)+ggplot2::labs(title="DATA614 | age coverage by diagnosis",subtitle="Frozen 212 samples; common-support sensitivity restricted to age 60–80",y="Samples",x="Age (years)")
  ggplot2::ggsave(file.path(OUT,"04_figures","01_AGE_SUPPORT.pdf"),p,width=10.5,height=3.6)
  ggplot2::ggsave(file.path(OUT,"04_figures","01_AGE_SUPPORT_300dpi.png"),p,width=10.5,height=3.6,dpi=300)
  z<-primary[seq_len(min(15L,nrow(primary))),,drop=FALSE]
  z$rank<-seq_len(nrow(z));z$feature_id<-factor(z$feature_id,levels=rev(z$feature_id))
  p2<-ggplot2::ggplot(z,ggplot2::aes(x=-log10(pmax(BH_FDR_607,.Machine$double.xmin)),y=feature_id))+ggplot2::geom_point(size=2.2,color="#2c7f84")+ggplot2::geom_vline(xintercept=-log10(.05),linetype="dashed",color="#c65c48")+ggplot2::theme_bw(base_size=10)+ggplot2::labs(title="DATA614 | top 15 age × diagnosis interactions",subtitle="Exploratory ranking across 607 features; BH correction applied to omnibus 2-df HC3 Wald tests",x="-log10(BH FDR q)",y="Frozen feature ID")
  ggplot2::ggsave(file.path(OUT,"04_figures","02_TOP_AGE_INTERACTIONS.pdf"),p2,width=10,height=5.3)
  ggplot2::ggsave(file.path(OUT,"04_figures","02_TOP_AGE_INTERACTIONS_300dpi.png"),p2,width=10,height=5.3,dpi=300)
}
summary<-data.frame(primary_n=nrow(meta),n_frozen_features=ncol(X),n_nominal_p05=sum(primary$nominal_p05),n_BH_q05=sum(primary$FDR_q05),n_overlap_60_80=length(idx),n_overlap_60_80_control=sum(meta$diagnosis[idx]=="Control"),n_overlap_60_80_mci=sum(meta$diagnosis[idx]=="MCI"),n_overlap_60_80_ad=sum(meta$diagnosis[idx]=="AD"),module_score_status=score_status,interpretation="Age-by-diagnosis interaction in processed metabolic feature abundance; NOT an aging causal effect or NAD-specific mechanism",stringsAsFactors=FALSE)
write_csv(summary,file.path(OUT,"05_report","01_PRIMARY_SUMMARY.csv"))
notes<-c(
 "Stage 6.3.1 | DATA614 age-by-diagnosis interaction; frozen 212x607 feature matrix",
 "Primary model: feature abundance ~ diagnosis * ((Age-70)/10) + Sex; HC3 sandwich Wald 2df F approximation; BH over 607 omnibus tests.",
 "Sensitivity: common-support age 60-80; drop pre-specified sample 72; BH independently within each sensitivity family.",
 "Slope estimates are per decade and expressed in frozen processed matrix units, NOT log2 fold changes unless that matrix scale is explicitly validated.",
 "The control group contains only 20 samples; lack of age overlap outside 60-80 prevents generalizing slopes to unobserved control ages.",
 "The Results 2 M01/M02 feature clusters are exploratory co-variation clusters, not validated NAD biochemical pathway annotations.",
 "Do not select only nominally significant features as confirmatory findings; report all null and sensitivity results.",
 "No SEA-AD, COMBAT, PAMPer, or mouse data are read/fitted by this script.",
 "No features, data, networks or module membership from Results 1-5 are modified."
)
writeLines(notes,file.path(OUT,"05_report","02_INTERPRETATION_BOUNDARIES.txt"))
writeLines("COMPLETE",file.path(OUT,"05_report","RUN_STATUS.txt"))
logit("COMPLETE | primary omnibus FDR hits=",sum(primary$FDR_q05)," | outputs: ",OUT)
