# ============================================================================
# RESULT 6 | Stage 6.3.2 v1.0
# SEA-AD donor-level age-by-pathology effect-modification: three frozen targets
#
# Run (place this script at @AD8_ROOT@/):
# source("@AD8_ROOT@/Stage6_3_2_SEAAD_AgeByPathology_Targeted_HC3_v1_0.R", encoding="UTF-8")
#
# Primary: MIN20 | Sensitivity: MIN50 (same donor cohort, NOT replication).
# Targets: TXNRD1 / Astrocyte / CERAD; HAAO / Immune / CERAD;
#          NMNAT3 / Glutamatergic neuron / Braak.
# Outcome: matched donor LEC-minus-HIP pseudobulk expression delta.
# Model: delta ~ age_decade * pathology_ordinal + sex + PMI + brain_pH.
# The ordinal-by-age interaction is exploratory and presumes linear step effects.
# Strict eligibility gates for complete-case n, pathology sparsity, age range,
# full-rank design, robust covariance and donor influence are documented.
# There is no H5AD read, pseudobulk regeneration or 59-gene screen.
# Base R only. All output written to a new Stage 6 folder.
# ============================================================================

options(stringsAsFactors=FALSE, scipen=999)
ROOT <- "@AD8_ROOT@"
R4 <- file.path(ROOT,"Result4_CellType_BrainRegion_Contextualization")
SRC <- file.path(R4,"Stage4_2_4_3_MethodAware_HIP_LEC_NAD_Neuropathology_Interaction_v1_0_1")
IN20 <- file.path(SRC,"03_PAIRED_DONOR_DELTA_EXPRESSION_MIN20.csv")
IN50 <- file.path(SRC,"04_PAIRED_DONOR_DELTA_EXPRESSION_MIN50.csv")
OUT <- file.path(ROOT,"Result6_Aging_Associated_Modulation",
                 "Stage6_3_2_SEAAD_AgeByPathology_Targeted_HC3_v1_0")
for(d in c("00_audit","01_primary_MIN20","02_sensitivity_MIN50","03_influence",
           "04_figures","05_report")) dir.create(file.path(OUT,d),recursive=TRUE,showWarnings=FALSE)
LOG <- file.path(OUT,"05_report","EXECUTION_LOG.txt")
if(file.exists(LOG)) file.remove(LOG)
logmsg <- function(...) {
  z <- paste(format(Sys.time(),"%Y-%m-%d %H:%M:%S"), paste0(...,collapse=""),sep=" | ")
  cat(z,"\n"); cat(z,"\n",file=LOG,append=TRUE)
}
writecsv <- function(x,subdir,name) {
  utils::write.csv(as.data.frame(x),file.path(OUT,subdir,name),row.names=FALSE,na="",fileEncoding="UTF-8")
}
stopmsg <- function(...) { logmsg("STOP: ",...); stop(paste0(...,collapse=""),call.=FALSE) }

TARGET <- data.frame(
 target_id=c("TXNRD1_Astrocyte_CERAD","HAAO_Immune_CERAD","NMNAT3_Glut_Braak"),
 gene_symbol=c("TXNRD1","HAAO","NMNAT3"),
 analysis_celltype=c("Astrocyte",
  "Immune subclass (Micro-PVM-containing taxonomy)","Neuronal: Glutamatergic"),
 pathology=c("CERAD","CERAD","Braak"), stringsAsFactors=FALSE)
writecsv(TARGET,"00_audit","00_PRESPECIFIED_TARGETS.csv")

read_csv <- function(p) {
  if(!file.exists(p)) stopmsg("Required Result4 input absent: ",p)
  utils::read.csv(p,check.names=FALSE,stringsAsFactors=FALSE,fileEncoding="UTF-8")
}
norm <- function(x) { x<-trimws(as.character(x));x[x==""|is.na(x)]<-NA_character_;x }
num <- function(x) suppressWarnings(as.numeric(as.character(x)))

parse_cerad <- function(x) {
  z<-tolower(norm(x)); z<-gsub("^cerad[ :_-]*","",z)
  lookup<-c(absent=0,sparse=1,moderate=2,frequent=3,"0"=0,"1"=1,"2"=2,"3"=3)
  out<-as.numeric(unname(lookup[z]));out[is.na(z)]<-NA_real_;out
}
parse_braak <- function(x) {
  z<-toupper(norm(x));z<-sub("^.*BRAAK[[:space:]:_-]*","",z,perl=TRUE)
  z<-gsub("[[:space:]].*$","",z,perl=TRUE)
  lookup<-c("0"=0,"I"=1,"II"=2,"III"=3,"IV"=4,"V"=5,"VI"=6,
            "1"=1,"2"=2,"3"=3,"4"=4,"5"=5,"6"=6)
  out<-as.numeric(unname(lookup[z]));out[is.na(z)]<-NA_real_;out
}
required<-c("analysis_celltype","donor_label","gene_symbol","delta_LEC_minus_HIP",
            "age","sex","PMI","brain_pH","CERAD_raw","Braak_raw")
logmsg("START Stage6.3.2. Donor-level input only; primary MIN20, sensitivity MIN50.")
load_delta<-function(path,threshold) {
  z<-read_csv(path)
  missing<-setdiff(required,names(z))
  if(length(missing)) stopmsg(threshold," required fields absent: ",paste(missing,collapse=", "))
  for(k in c("analysis_celltype","donor_label","gene_symbol","sex","CERAD_raw","Braak_raw")) z[[k]]<-norm(z[[k]])
  for(k in c("delta_LEC_minus_HIP","age","PMI","brain_pH")) z[[k]]<-num(z[[k]])
  if(anyDuplicated(z[,c("analysis_celltype","donor_label","gene_symbol")]))
    stopmsg(threshold," duplicate donor-celltype-gene records: stop (do not aggregate).")
  if(any(!is.finite(z$delta_LEC_minus_HIP)))
    stopmsg(threshold," non-finite outcome present: stop.")
  logmsg(threshold," rows=",nrow(z)," unique donors=",length(unique(z$donor_label)))
  z
}
D20<-load_delta(IN20,"MIN20")
D50<-load_delta(IN50,"MIN50")
writecsv(data.frame(threshold=c("MIN20","MIN50"),input=c(IN20,IN50),
 rows=c(nrow(D20),nrow(D50)),unique_donors=c(length(unique(D20$donor_label)),length(unique(D50$donor_label)))),
 "00_audit","01_INPUT_PROVENANCE.csv")

# Donor metadata consistency is checked across target rows; no age imputation.
meta_audit<-function(dat,tag) {
  a<-dat[,c("donor_label","age","sex","PMI","brain_pH","CERAD_raw","Braak_raw")]
  nconf<-vapply(split(a,a$donor_label),function(g){
    any(vapply(g[-1L],function(x) length(unique(x[!is.na(x)]))>1L,logical(1)))
  },logical(1))
  z<-data.frame(threshold=tag,n_donors=length(nconf),n_conflicting_donors=sum(nconf))
  writecsv(z,"00_audit",paste0("02_",tag,"_METADATA_CONSISTENCY.csv"))
  if(any(nconf)) stopmsg(tag," inconsistent donor metadata; donor IDs: ",paste(names(nconf)[nconf],collapse=", "))
}
meta_audit(D20,"MIN20");meta_audit(D50,"MIN50")

# Base R HC3. No dependency on sandwich or other packages.
hc3<-function(fit) {
  X<-stats::model.matrix(fit); e<-stats::residuals(fit)
  h<-stats::hatvalues(fit)
  if(any(!is.finite(h))||any((1-h)<1e-8)) stop("HC3 undefined: extreme leverage")
  Xw<-X*as.numeric(e/(1-h))
  A<-solve(crossprod(X))
  V<-A%*%crossprod(Xw)%*%A
  dimnames(V)<-list(colnames(X),colnames(X));V
}
blank <- function(tag,id,reason,n=NA_integer_,counts="",range=NA_real_,npar=NA_integer_){
  data.frame(threshold=tag,target_id=id,status="SKIPPED",reason=reason,
    n_complete=n,n_categories=NA_integer_,min_category_n=NA_integer_,category_counts=counts,
    age_range_years=range,design_parameters=npar,df_residual=NA_integer_,
    beta_age_by_pathology=NA_real_,SE_HC3=NA_real_,CI95_lower=NA_real_,CI95_upper=NA_real_,
    t_HC3=NA_real_,P_interaction=NA_real_,max_leverage=NA_real_,max_CooksD=NA_real_,
    n_flagged_donors=NA_integer_,sex_adjusted=NA, stringsAsFactors=FALSE)
}

# Gating: tiny pathology strata invalidate an age-by-pathology comparison.
# Below eligibility thresholds are not claimed as universal inferential rules.
fit_one<-function(all,tar,tag,omit=NULL,save_donors=TRUE){
  z<-all[!is.na(all$gene_symbol)&!is.na(all$analysis_celltype)&
          all$gene_symbol==tar$gene_symbol&all$analysis_celltype==tar$analysis_celltype,,drop=FALSE]
  if(!is.null(omit)) z<-z[z$donor_label!=omit,,drop=FALSE]
  if(!nrow(z))return(list(result=blank(tag,tar$target_id,"Target not found in frozen delta table",n=0),influence=NULL))
  score<-if(tar$pathology=="CERAD")parse_cerad(z$CERAD_raw) else parse_braak(z$Braak_raw)
  bad<-which(!is.na(z[[paste0(tar$pathology,"_raw")]]) & is.na(score))
  if(length(bad)) return(list(result=blank(tag,tar$target_id,"Unmapped pathology labels; see source data",n=nrow(z)),influence=NULL))
  d<-data.frame(donor_label=z$donor_label,outcome=z$delta_LEC_minus_HIP,
                age=z$age,sex=z$sex,pmi=z$PMI,ph=z$brain_pH,
                pathology_score=score,stringsAsFactors=FALSE)
  d<-d[stats::complete.cases(d),,drop=FALSE]
  if(anyDuplicated(d$donor_label)) stopmsg("Unexpected duplicate donor for ",tag," ",tar$target_id)
  counts<-table(d$pathology_score)
  ctext<-paste(paste0(names(counts),":",as.integer(counts)),collapse="; ")
  range_age<-if(nrow(d))diff(range(d$age)) else NA_real_
  prefix<-function(reason)list(result=blank(tag,tar$target_id,reason,nrow(d),ctext,range_age),influence=NULL)
  if(nrow(d)<20L)return(prefix("Fewer than 20 complete-case donors"))
  if(length(counts)<3L)return(prefix("Fewer than 3 represented pathology categories"))
  if(min(counts)<3L)return(prefix("Sparse pathology category: fewer than 3 donors"))
  if(!is.finite(range_age)||range_age<15)return(prefix("Age range <15 years"))
  if(length(unique(d$sex))<2L)return(prefix("Cannot adjust sex: only one represented level"))
  if(any(!is.finite(d$pmi))||any(!is.finite(d$ph)))return(prefix("Non-finite covariates"))
  if(stats::sd(d$outcome)<=0||stats::sd(d$pmi)<=0||stats::sd(d$ph)<=0)return(prefix("Zero variation in required outcome/covariate"))
  # Ordinal-step approximation only. Center age and pathology for interpretability.
  d$age_decade<-(d$age-mean(d$age))/10
  d$path_c<-d$pathology_score-mean(d$pathology_score)
  d$sex<-factor(d$sex)
  d$pmi_z<-as.numeric(scale(d$pmi))
  d$ph_z<-as.numeric(scale(d$ph))
  form<-outcome~age_decade*path_c+sex+pmi_z+ph_z
  mm<-stats::model.matrix(form,data=d)
  p<-ncol(mm)
  if(qr(mm)$rank<p)return(prefix("Rank-deficient design matrix"))
  if(nrow(d)-p<12)return(prefix("Residual df <12 for interaction model"))
  fit<-tryCatch(stats::lm(form,data=d),error=function(e)e)
  if(inherits(fit,"error"))return(prefix(paste("lm failed:",conditionMessage(fit))))
  V<-tryCatch(hc3(fit),error=function(e)e)
  if(inherits(V,"error"))return(prefix(paste("HC3 unavailable:",conditionMessage(V))))
  beta<-stats::coef(fit)
  term<-"age_decade:path_c"
  if(!term%in%names(beta))return(prefix("Interaction coefficient absent"))
  se<-sqrt(V[term,term]);rdf<-stats::df.residual(fit)
  if(!is.finite(se)||se<=0)return(prefix("Non-positive robust SE"))
  tval<-beta[term]/se
  pv<-2*stats::pt(abs(tval),df=rdf,lower.tail=FALSE)
  half<-stats::qt(.975,df=rdf)*se
  h<-as.numeric(stats::hatvalues(fit));cd<-as.numeric(stats::cooks.distance(fit))
  flagged<-which((is.finite(h)&h>2*p/nrow(d))|(is.finite(cd)&cd>4/nrow(d)))
  res<-data.frame(threshold=tag,target_id=tar$target_id,status="SUCCESS",reason="Eligible ordinal interaction model",
    n_complete=nrow(d),n_categories=length(counts),min_category_n=min(counts),category_counts=ctext,
    age_range_years=range_age,design_parameters=p,df_residual=rdf,
    beta_age_by_pathology=as.numeric(beta[term]),SE_HC3=se,
    CI95_lower=as.numeric(beta[term]-half),CI95_upper=as.numeric(beta[term]+half),
    t_HC3=as.numeric(tval),P_interaction=as.numeric(pv),max_leverage=max(h),
    max_CooksD=max(cd),n_flagged_donors=length(flagged),sex_adjusted=TRUE,stringsAsFactors=FALSE)
  infl<-data.frame(threshold=tag,target_id=tar$target_id,
     donor_label=d$donor_label,age=d$age,pathology_score=d$pathology_score,
     leverage=h,CooksD=cd,flag_high_leverage=h>2*p/nrow(d),
     flag_high_cooks=cd>4/nrow(d),stringsAsFactors=FALSE)
  if(!save_donors)infl<-NULL
  list(result=res,influence=infl)
}

run_threshold<-function(dat,tag,subdir){
  rr<-vector("list",nrow(TARGET));ii<-list()
  for(i in seq_len(nrow(TARGET))){
    one<-fit_one(dat,TARGET[i,],tag)
    rr[[i]]<-one$result
    if(!is.null(one$influence))ii[[length(ii)+1L]]<-one$influence
    logmsg(tag," ",TARGET$target_id[i],": ",one$result$status,
      "; n=",one$result$n_complete,"; p=",one$result$P_interaction,
      "; ",one$result$reason)
  }
  out<-do.call(rbind,rr)
  # FDR family contains all three pre-selected targets, including skipped tests
  # assigned p=1 before adjustment; skipped target q remains NA.
  pin<-out$P_interaction
  fullp<-ifelse(is.finite(pin),pin,1)
  q<-stats::p.adjust(fullp,method="BH")
  out$BH_q_3targets<-ifelse(is.finite(pin),q,NA_real_)
  out$FDR_q05<-!is.na(out$BH_q_3targets)&out$BH_q_3targets<.05
  writecsv(out,subdir,paste0("01_",tag,"_TARGET_INTERACTIONS_HC3.csv"))
  allin<-if(length(ii))do.call(rbind,ii) else
   data.frame(threshold=character(),target_id=character(),donor_label=character(),age=numeric(),
      pathology_score=numeric(),leverage=numeric(),CooksD=numeric(),
      flag_high_leverage=logical(),flag_high_cooks=logical())
  writecsv(allin,"03_influence",paste0("01_",tag,"_DONOR_INFLUENCE.csv"))
  list(results=out,influence=allin)
}
P<-run_threshold(D20,"MIN20","01_primary_MIN20")
S<-run_threshold(D50,"MIN50","02_sensitivity_MIN50")

# Targeted leave-one-flagged-donor-out checks; never use LOO p values as primary.
loo<-list()
for(i in seq_len(nrow(TARGET))){
  id<-TARGET$target_id[i]
  if(P$results$status[i]!="SUCCESS")next
  inf<-P$influence[P$influence$target_id==id,,drop=FALSE]
  flags<-inf[inf$flag_high_leverage|inf$flag_high_cooks,,drop=FALSE]
  if(!nrow(flags))next
  flags<-flags[order(-flags$CooksD),,drop=FALSE]
  flags<-head(flags,6)
  for(j in seq_len(nrow(flags))){
    om<-flags$donor_label[j]
    o<-fit_one(D20,TARGET[i,],"MIN20_LOO",omit=om,save_donors=FALSE)
    row<-o$result
    row$omitted_donor<-om
    loo[[length(loo)+1L]]<-row
  }
}
LOO<-if(length(loo))do.call(rbind,loo) else
 data.frame(threshold=character(),target_id=character(),status=character(),omitted_donor=character())
writecsv(LOO,"03_influence","02_TARGETED_FLAGGED_DONOR_LOO.csv")

# Create simple vector figures from actual fitted results. Panel labels are
# provisional; do not interpret as standalone inferential evidence.
plot_target<-function(){
  a<-P$results;b<-S$results
  a$threshold<-"MIN20";b$threshold<-"MIN50"
  both<-rbind(a,b)
  names<-c(TXNRD1_Astrocyte_CERAD="TXNRD1 / astrocyte / CERAD",
           HAAO_Immune_CERAD="HAAO / immune / CERAD",
           NMNAT3_Glut_Braak="NMNAT3 / glut neuron / Braak")
  plot_fun<-function(){
   graphics::par(mar=c(5,13,3,2))
   ok<-which(both$status=="SUCCESS"&is.finite(both$beta_age_by_pathology))
   if(!length(ok)){
    graphics::plot.new();graphics::text(.5,.6,"No targeted age-by-pathology models passed the prespecified gates",cex=1.1)
    graphics::text(.5,.42,"See model-readiness CSV; absence of results is not evidence of no age effects",cex=.85)
    return(invisible(NULL))
   }
   dd<-both[ok,,drop=FALSE]
   yt<-rev(seq_len(nrow(dd)))
   lo<-min(c(0,dd$CI95_lower));hi<-max(c(0,dd$CI95_upper));
   pad<-max((hi-lo)*.12,.1)
   graphics::plot(NA,xlim=c(lo-pad,hi+pad),ylim=c(.5,nrow(dd)+.5),
       yaxt="n",xlab="Age x ordinal pathology coefficient (regional-delta units per 10 y per stage)",
       ylab="",main="SEA-AD targeted age-by-pathology models (HC3)")
   graphics::abline(v=0,lty=2,col="#777777")
   graphics::axis(2,at=yt,labels=paste(unname(names[dd$target_id]),dd$threshold,sep=" | "),las=1,cex.axis=.78)
   cc<-ifelse(dd$threshold=="MIN20","#267D87","#A26A42")
   graphics::segments(dd$CI95_lower,yt,dd$CI95_upper,yt,col=cc,lwd=2)
   graphics::points(dd$beta_age_by_pathology,yt,pch=19,col=cc,cex=1.25)
  }
  grDevices::pdf(file.path(OUT,"04_figures","01_TARGETED_AGE_PATHOLOGY_HC3.pdf"),width=12,height=5.7,useDingbats=FALSE)
  plot_fun();grDevices::dev.off()
  grDevices::png(file.path(OUT,"04_figures","01_TARGETED_AGE_PATHOLOGY_HC3_300dpi.png"),
                 width=12,height=5.7,units="in",res=300)
  plot_fun();grDevices::dev.off()
  grDevices::tiff(file.path(OUT,"04_figures","01_TARGETED_AGE_PATHOLOGY_HC3_600dpi.tiff"),
                  width=12,height=5.7,units="in",res=600,compression="lzw")
  plot_fun();grDevices::dev.off()
}
plot_target()

writecsv(rbind(P$results,S$results),"05_report","01_ALL_MODEL_GATE_AND_HC3_SUMMARY.csv")
notes<-c(
 "RESULT 6 - Stage 6.3.2 SEA-AD targeted age x pathology (v1.0)",
 paste("Completed:",as.character(Sys.time())),
 "Source: frozen Result4 donor-level LEC-minus-HIP delta MIN20 / MIN50 CSV.",
 "No raw h5ad/pseudobulk read; no new wet-lab data.",
 "Only three prespecified marker x celltype x pathology analyses.",
 "Analysis unit: donor. MIN20 and MIN50 are sensitivity thresholds of the SAME donors.",
 "Age-decades x pathology ordinal score is a linear-trend approximation, NOT the original categorical contrast.",
 "Interpretation gates: >=20 donors, >=3 pathology categories, min category n>=3, age range>=15 years,",
 "full rank, residual df>=12, nondegenerate HC3; otherwise SKIPPED, never p=0.",
 "Adjustment: sex, PMI and brain pH. If a required covariate cannot be fitted, skip the model.",
 "Primary BH: three planned MIN20 models (skipped ones counted at p=1). MIN50 sensitivity separate.",
 "Flagged-donor omissions are diagnostics only; significance emerging only after an omission is not primary evidence.",
 "Any sensitivity-only FDR association is exploratory and does not override a nonsignificant primary.",
 "Do not infer enzymatic activity, NAD pool, flux, longitudinal dynamics, or causal trauma-AD relationship.",
 "Do not claim any positive age effect unless supported by actual output and its robustness audit."
)
writeLines(notes,file.path(OUT,"05_report","02_INTERPRETATION_RULES.txt"),useBytes=TRUE)
writeLines("COMPLETE",file.path(OUT,"05_report","RUN_STATUS.txt"))
logmsg("COMPLETE Stage6.3.2; MIN20 models passed: ",sum(P$results$status=="SUCCESS"),
       "; MIN50 models passed: ",sum(S$results$status=="SUCCESS"))
