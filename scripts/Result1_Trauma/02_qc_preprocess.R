# Stage1 deterministic QC only: no disease-effect, correlation or enrichment models.
options(stringsAsFactors=FALSE, warn=1)
suppressPackageStartupMessages({library(data.table);library(digest);library(jsonlite)})
args<-commandArgs(trailingOnly=TRUE); S<-normalizePath(if(length(args)) args[1] else 'stage1',winslash='/')
out<-function(p) file.path(S,p)
cfg<-fromJSON(out('00_admin/config.json'));stopifnot(!cfg$run_disease_effects,!cfg$impute_primary);set.seed(cfg$seed)
wr<-function(x,p) {dir.create(dirname(out(p)),recursive=TRUE,showWarnings=FALSE);fwrite(x,out(p),na='NA',bom=TRUE)}
readm<-function(tag) {path<-out(paste0('01_processed/',tag,'/source_matrix.csv.gz'));hdr<-c('sample_id',fromJSON(out(paste0('01_processed/',tag,'/feature_ids.json'))));d<-fread(path,check.names=FALSE,strip.white=FALSE,data.table=FALSE,colClasses=list(character=1,numeric=seq.int(2,length(hdr))));stopifnot(length(hdr)==ncol(d));names(d)<-hdr;ids<-as.character(d[[1]]);x<-as.matrix(d[,-1,drop=FALSE]);storage.mode(x)<-'double';rownames(x)<-ids;x}
meta<-function(tag) read.csv(out(paste0('01_processed/',tag,'/sample_map.csv')),check.names=FALSE)
dir.create(out('05_tables'),showWarnings=FALSE);dir.create(out('04_figures/supplementary'),recursive=TRUE,showWarnings=FALSE)
capture.output(sessionInfo(),file=out('00_admin/R_sessionInfo.txt'))
p<-c('data.table','digest','jsonlite','readxl','ggplot2','R.utils');wr(data.frame(package=p,version=sapply(p,function(z)as.character(packageVersion(z)))),'00_admin/R_package_versions.csv')
reg<-fread(out('00_admin/assay_registry.csv')); summaries<-list();flows<-list();gates<-list();pipeline<-list();dists<-list();lod<-list()
for(tag in reg$assay) {
 cat('QC',tag,'\n'); x<-readm(tag);m<-meta(tag);stopifnot(identical(rownames(x),as.character(m$sample_id)))
 nr<-nrow(x);nc<-ncol(x); finite<-is.finite(x);nonmissing<-colSums(finite);zero<-colSums(x==0,na.rm=TRUE);neg<-colSums(x<0,na.rm=TRUE)
 q<-apply(x,2,quantile,probs=c(0,.25,.5,.75,1),na.rm=TRUE,names=FALSE);iqr<-q[4,]-q[2,]
 constant<-apply(x,2,function(v)length(unique(v[is.finite(v)]))<=1)
 floor_n<-colSums(sweep(x,2,q[1,],FUN='=='),na.rm=TRUE)
 hashes<-vapply(seq_len(nc),function(j)digest(x[,j],algo='xxhash64'),character(1));dup<-duplicated(hashes);dup_group<-match(hashes,unique(hashes))
 # Verify actual vectors for every hash collision; hashes never alone justify identity.
 for(j in which(dup)){k<-match(hashes[j],hashes);stopifnot(identical(x[,j],x[,k]))}
 quality<-data.frame(feature=colnames(x),n_samples=nr,nonmissing=nonmissing,missing_n=nr-nonmissing,missing_fraction=(nr-nonmissing)/nr,zero_n=zero,negative_n=neg,min=q[1,],q1=q[2,],median=q[3,],q3=q[4,],max=q[5,],mean=colMeans(x,na.rm=TRUE),sd=apply(x,2,sd,na.rm=TRUE),minimum_pileup_n=floor_n,minimum_pileup_fraction=floor_n/nr,constant=constant,exact_duplicate_vector=dup,vector_equivalence_group=dup_group,check.names=FALSE,row.names=NULL)
 wr(quality,paste0('05_tables/',tag,'_feature_QC.csv'))
 med<-apply(x,1,median,na.rm=TRUE);scale<-mad(med,na.rm=TRUE);robust<-if(is.finite(scale)&&scale>0)(med-median(med,na.rm=TRUE))/scale else rep(NA_real_,nr)
 if(tag=='Allen_metrics'){med<-rep(NA_real_,nr);robust<-rep(NA_real_,nr)} # incomparable metric units: no across-metric median interpretation
 sq<-data.frame(sample_id=rownames(x),missing_fraction=rowMeans(!finite),zero_fraction=rowMeans(x==0,na.rm=TRUE),negative_n=rowSums(x<0,na.rm=TRUE),median=med,robust_median_z=robust,warning_only=rowMeans(!finite)>cfg$sample_missing_warning_fraction|(!is.na(robust)&abs(robust)>cfg$sample_median_MAD_warning))
 wr(sq,paste0('05_tables/',tag,'_sample_QC.csv'))
 summaries[[tag]]<-data.frame(assay=tag,samples=nr,features=nc,missing_cells=sum(!finite),zeros=sum(zero),negative_cells=sum(neg),constant_features=sum(constant),duplicate_vectors=sum(dup),floor_ge20=sum(floor_n/nr>=.2),sample_warnings=sum(sq$warning_only),original_unit=reg$unit[reg$assay==tag])
 isqc<-if('is_qc'%in%names(m)) as.logical(m$is_qc) else rep(FALSE,nr)
 groups<-if('group'%in%names(m))m$group else rep('unspecified',nr)
 sample_keep<-!isqc;feature_keep<-!constant&nonmissing/nr>=cfg$feature_min_observed_fraction; y<-x; y[!finite]<-NA_real_;sensitivity_keep<-feature_keep
 role<-reg$role[reg$assay==tag]; status<-'Conditional Go';reason<-'QC prepared; only models within frozen metadata scope';variant<-'primary';tf<-'log2 positive source values';source_available<-finite
 savev<-function(mat,name,rows=rep(TRUE,nrow(mat)),cols=rep(TRUE,ncol(mat)),note='') {
  z<-mat[rows,cols,drop=FALSE];file<-paste0('01_processed/',tag,'/',name,'.rds');saveRDS(z,out(file),compress='gzip',version=3)
  pipeline[[length(pipeline)+1]]<<-data.frame(assay=tag,variant=name,samples=nrow(z),features=ncol(z),missing_cells=sum(is.na(z)),file=file,interpretation=note)
 }
 if(grepl('^COMBAT_',tag)) {
  threshold<-if(grepl('proteomics',tag)) x<=cfg$COMBAT_protein_invalid_at_or_below else x<cfg$COMBAT_metabolite_lower_bound
  cens<-!finite|threshold;y[cens]<-NA_real_;feature_keep<-colMeans(!is.na(y))>=cfg$feature_min_observed_fraction & !constant
  tf<-'log2 source-threshold valid intensities; no imputation'
  alt<-x;alt[!finite|x<=0]<-NA_real_;altkeep<-colMeans(!is.na(alt))>=cfg$feature_min_observed_fraction & !constant
  savev(log2(alt),'sensitivity_nonpositive_only_log2',cols=altkeep,note='source threshold relaxed to <=0; no imputation')
  lod[[tag]]<-data.frame(assay=tag,feature=colnames(x),raw_negative_n=neg,raw_zero_n=zero,source_threshold_censored_n=colSums(cens),nonpositive_censored_n=colSums(!finite|x<=0),primary_keep=feature_keep,sensitivity_keep=altkeep)
  wr(lod[[tag]],paste0('05_tables/',tag,'_threshold_comparison.csv'))
  censor_reason<-data.frame(sample_id=rep(rownames(x),nc),feature=rep(colnames(x),each=nr),source_value=as.vector(x),reason=as.vector(ifelse(!finite,'missing_or_nonfinite',ifelse(x<0,'negative_invalid',ifelse(x==0,'zero_source_LOD',ifelse(threshold,'positive_below_source_threshold','observed'))))))
  wr(censor_reason[censor_reason$reason!='observed',],paste0('05_tables/',tag,'_censored_cells.csv'))
  # Faithful source pipeline retained only as legacy method comparison.
  trauma<-m$group=='trauma';hc<-m$group=='HC';leg<-x
  if(grepl('proteomics',tag)) {
   tk<-apply(x[trauma,,drop=FALSE],2,sd)!=0
   leg[x<=cfg$COMBAT_protein_invalid_at_or_below|!finite]<-NA_real_;tk<-tk&colMeans(is.na(leg[trauma,,drop=FALSE]))<=.95
   leg<-leg[,tk,drop=FALSE]
   for(j in seq_len(ncol(leg))){v<-leg[trauma,j];if(anyNA(v)){v[is.na(v)]<-.2*min(v,na.rm=TRUE);leg[trauma,j]<-v}}
   # The source Rmd computes HC minima across columns for EACH ROW.
   for(i in which(hc)){v<-leg[i,];if(anyNA(v)){if(all(is.na(v)))stop('All missing HC legacy row');v[is.na(v)]<-.2*min(v,na.rm=TRUE);leg[i,]<-v}}
   note<-'Legacy author code: trauma per-feature min*.2; HC per-row cross-feature min*.2; not recommended primary'
  } else {
   leg[x<cfg$COMBAT_metabolite_lower_bound|!finite]<-NA_real_;tk<-colSums(leg[trauma,,drop=FALSE],na.rm=TRUE)!=0;leg<-leg[,tk,drop=FALSE]
   for(whichgroup in list(which(trauma),which(hc)))for(j in seq_len(ncol(leg))){v<-leg[whichgroup,j];v[is.na(v)]<-min(v,na.rm=TRUE)/5;v[v<100]<-100;leg[whichgroup,j]<-v}
   # Original code replaces group-all-missing Inf by minimum across combined HC+trauma.
   for(j in seq_len(ncol(leg)))if(any(is.infinite(leg[,j])))leg[is.infinite(leg[,j]),j]<-min(leg[is.finite(leg[,j]),j])
   note<-'Legacy source per-feature min/5 separately trauma and HC, clamp >=100, replace Inf by combined-group minimum; no effect estimates'
  }
  savev(leg,'legacy_author_processing',note=note)
 }
 if(tag=='PAMPer_metabolomics') {
  feature_keep<-!constant;sample_keep<-rep(TRUE,nr);sensitivity_keep<-feature_keep&floor_n/nr<cfg$floor_sensitivity_fraction
  savev(log2(x),'sensitivity_no_floor_log2',cols=sensitivity_keep,note='exclude features with >=20% minimum-value pile-up')
  savev(log2(x),'sensitivity_unambiguous_times_log2',rows=as.logical(m$sensitivity_sample_eligible),cols=feature_keep,note='exclude all 10 duplicate-token-time observations and 2 missing-time observations; participant key still unverified')
  status<-'No-Go repeated models; descriptive prepared';reason<-'195 trauma prefix tokens not independently validated; 5 duplicated token-time groups retained, no arbitrary averaging'
 }
 if(grepl('^PAMPer_proteomics',tag)) {
  if(grepl('Non-Normalized',tag)){sample_keep<-rep(FALSE,nr);status<-'source_QC_only';reason<-'not primary normalization; raw RFU retained';variant<-'no_analysis'}
  else{
   sample_keep<-m$qc_flag=='PASS';feature_keep<-apply(x[sample_keep,,drop=FALSE],2,function(v)length(unique(v[is.finite(v)]))>1)
   savev(log2(x),'sensitivity_all_rows_log2',cols=!constant,note='all PASS+FLAG sample rows; FLAG is not a feature status')
   if(grepl('Timepoint',tag)){variant<-'sensitivity_timepoint_normalized';reason<-'alternative source processing only; not independent replication'}
  }
 }
 if(tag=='DATA614'){
  sensitivity_keep<-feature_keep&floor_n/nr<cfg$floor_sensitivity_fraction;savev(log2(x),'sensitivity_no_floor_log2',cols=sensitivity_keep,note='exclude minimum pile-up >=20%')
  savev(log2(x),'sensitivity_age60_80_log2',rows=as.logical(m$age_overlap_60_80),cols=feature_keep,note='AD/HC contrast later restricted to respective groups; MCI retained and labelled')
 }
 if(grepl('^MSV',tag)) {
  qcmean<-colMeans(x[isqc,,drop=FALSE],na.rm=TRUE);qcsd<-apply(x[isqc,,drop=FALSE],2,sd,na.rm=TRUE);cv<-qcsd/qcmean;qc_n<-colSums(is.finite(x[isqc,,drop=FALSE]));base<-colMeans(is.finite(x[!isqc,,drop=FALSE]))>=cfg$feature_min_observed_fraction & !constant
  feature_keep<-base&qc_n>=cfg$MSV_QC_min_finite&qcmean>0&is.finite(cv)&cv<=cfg$MSV_primary_CV;sensitivity_keep<-base&qc_n>=cfg$MSV_QC_min_finite&qcmean>0&is.finite(cv)&cv<=cfg$MSV_sensitivity_CV
  wr(data.frame(feature=colnames(x),n_QC=qc_n,QC_mean=qcmean,QC_sd=qcsd,QC_CV=cv,primary_CV30=feature_keep,sensitivity_CV20=sensitivity_keep),paste0('05_tables/',tag,'_QC_CV.csv'))
  savev(log2(x),'sensitivity_CV20_log2',rows=!isqc,cols=sensitivity_keep,note='predefined stringent QC CV<=20%, no QC rows in disease matrix')
  reason<-'conditional supportive cohort; independence vs DATA614 unresolved; no age/sex'
 }
 if(grepl('^Allen_RNA',tag)){
  raw<-if(tag=='Allen_RNA_unnormalized')x else readm('Allen_RNA_unnormalized');stopifnot(identical(dimnames(raw),dimnames(x)))
  normalized<-if(tag=='Allen_RNA_normalized')x else readm('Allen_RNA_normalized')
  normconstant<-apply(normalized,2,function(v)length(unique(v[is.finite(v)]))<=1)
  feature_keep<-colMeans(raw>cfg$Allen_uncorrected_FPKM_threshold,na.rm=TRUE)>=cfg$Allen_min_expression_fraction & !normconstant;tf<-'log2(FPKM+1); common uncorrected-expression filter';y<-log2(x+1)
  if(tag=='Allen_RNA_unnormalized')variant<-'sensitivity_uncorrected'
  reason<-'verified donor-region linkage; no repeated RIN/batch correction; original age categories retained'
 }
 if(tag=='Allen_metrics'){
  tf<-'identity; column-specific units; available-case';feature_keep<-!constant;reason<-'clinical measurements retain available-case n; no uniform transform'
  iso<-which(colnames(x)=='isoprostane_pg_per_mg');if(length(iso))wr(data.frame(sample_id=rownames(x),available=is.finite(x[,iso])),'05_tables/Allen_isoprostane_available_mask.csv')
 }
 if(tag=='PR002628')savev(x,'sensitivity_source_scale',cols=feature_keep,note='raw peak-area scale, no imputation')
 if(!grepl('^Allen_',tag)){y[y<=0]<-NA_real_;y<-log2(y)}
 if(variant!='no_analysis')savev(y,paste0(variant,'_matrix'),rows=sample_keep,cols=feature_keep,note=paste(tf,role,sep='; '))
 wr(data.frame(feature=colnames(x),primary_keep=feature_keep,constant=constant,missing_fraction_after_threshold=colMeans(is.na(y)),exact_duplicate_vector=dup,vector_equivalence_group=dup_group,minimum_pileup_fraction=floor_n/nr),paste0('01_processed/',tag,'/feature_mask.csv'))
 wr(data.frame(sample_id=rownames(x),primary_keep=sample_keep,is_technical_QC=isqc,warning_only=sq$warning_only),paste0('01_processed/',tag,'/sample_mask.csv'))
 subject_verified<-as.logical(m$subject_key_verified);subj<-as.character(m$subject_id)
 for(g in unique(groups)){
  ix<-groups==g;eligible<-ix&sample_keep;known<-all(subject_verified[ix])
  flows[[length(flows)+1]]<-data.frame(assay=tag,group=g,source_observations=sum(ix),technical_QC=sum(ix&isqc),biological_observations=sum(ix&!isqc),verified_participants=if(known)length(unique(subj[ix]))else NA_integer_,retained_observations=sum(eligible),retained_verified_participants=if(known)length(unique(subj[eligible]))else NA_integer_,participant_count_status=if(known)'explicit source key'else'not established',brain_regions=if('structure_acronym'%in%names(m))length(unique(m$structure_acronym[ix]))else NA_integer_)
 }
 gates[[tag]]<-data.frame(assay=tag,analysis_scope=role,status=status,reason=reason,source_samples=nr,primary_samples=sum(sample_keep),source_features=nc,primary_features=if(variant=='no_analysis')0 else sum(feature_keep))
 # Deterministic evenly spaced value subset for QC distribution illustration only.
 ix<-unique(round(seq(1,length(y),length.out=min(length(y),50000))));yy<-as.vector(y)[ix];yy<-yy[is.finite(yy)]
 if(length(yy)&&tag!='Allen_metrics')dists[[tag]]<-yy
 rm(x,y);gc(FALSE)
}
wr(rbindlist(summaries),'05_tables/QC_summary.csv');wr(rbindlist(flows),'00_admin/sample_flow.csv');wr(rbindlist(gates),'00_admin/readiness_by_assay.csv');wr(rbindlist(pipeline),'00_admin/processed_matrix_registry.csv')
# Recompute QC comparisons from source matrices; scientific interpretation remains assay-specific.
qc<-rbindlist(summaries)
short<-function(s){s<-gsub('PAMPer_proteomics_SOMA_','PAMPer protein ',s);s<-gsub('COMBAT_proteomics','COMBAT protein',s);s<-gsub('_metabolomics',' metabolite',s);s<-gsub('MSV000096802_','MSV lipid ',s);s<-gsub('_',' ',s);s}
drawqc<-function(){
 par(mar=c(5,14,4,2));barplot(t(as.matrix(qc[,.(missing_cells,zeros,negative_cells)]))/(rep(qc$samples*qc$features,each=3)),horiz=TRUE,names.arg=short(qc$assay),las=1,col=c('#557C93','#C89B3C','#B84C4C'),xlim=c(0,.4),cex.names=.8,xlab='Fraction of original matrix cells',main='Stage1 source QC: missing / zero / negative');legend('topright',legend=c('Missing/nonfinite','Zero','Negative'),fill=c('#557C93','#C89B3C','#B84C4C'),cex=.75,bg='white')
}
pdf(out('04_figures/supplementary/QC_overview.pdf'),width=12,height=7);drawqc();dev.off()
png(out('04_figures/supplementary/QC_overview.png'),width=3600,height=2100,res=300);drawqc();dev.off()
pdf(out('04_figures/supplementary/Assay_distribution_diagnostics.pdf'),width=10,height=8);par(mfrow=c(3,2),mar=c(4,4,3,1));for(tag in names(dists)){hist(dists[[tag]],breaks=60,main=short(tag),cex.main=.8,xlab='Frozen transformation scale',col='#648CA3',border='white')};dev.off()
cat('QC AND PREPROCESSING COMPLETE; NO DISEASE EFFECT MODELS RUN\n')
