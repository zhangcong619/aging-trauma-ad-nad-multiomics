options(stringsAsFactors=FALSE)
suppressPackageStartupMessages({library(data.table);library(digest);library(jsonlite)})
args<-commandArgs(trailingOnly=TRUE);S<-normalizePath(args[1],winslash='/');mode<-if(length(args)>1)args[2]else'check'
p<-fread(file.path(S,'00_admin/processed_matrix_registry.csv'));rows<-list()
for(i in seq_len(nrow(p))){v<-p[i];cat('VALIDATE',v$assay,v$variant,'\n');x<-readRDS(file.path(S,v$file));stopifnot(nrow(x)==v$samples,ncol(x)==v$features,sum(is.na(x))==v$missing_cells,!any(is.infinite(x)),!anyDuplicated(rownames(x)),!anyDuplicated(colnames(x)))
 tag<-v$assay;m<-fread(file.path(S,'01_processed',tag,'sample_map.csv'),strip.white=FALSE);f<-fread(file.path(S,'01_processed',tag,'feature_mask.csv'),strip.white=FALSE)
 stopifnot(all(rownames(x)%in%as.character(m$sample_id)),all(colnames(x)%in%f$feature))
 if(grepl('^MSV',tag))stopifnot(!any(m$is_qc[match(rownames(x),m$sample_id)]))
 if(v$variant=='primary_matrix'||grepl('sensitivity_(uncorrected|timepoint_normalized)_matrix',v$variant)){
  sm<-fread(file.path(S,'01_processed',tag,'sample_mask.csv'));stopifnot(identical(rownames(x),as.character(sm$sample_id[sm$primary_keep])),identical(colnames(x),as.character(f$feature[f$primary_keep])))
 }
 rows[[i]]<-data.frame(assay=tag,variant=v$variant,file=v$file,samples=nrow(x),features=ncol(x),nonfinite_excluding_NA=sum(!is.finite(x)&!is.na(x)),semantic_sha256=digest(x,algo='sha256'),valid=TRUE)
}
d<-rbindlist(rows);baseline<-file.path(S,'07_logs/matrix_semantic_baseline.csv')
if(mode=='baseline')fwrite(d,baseline)else{b<-fread(baseline);stopifnot(identical(d$file,b$file));d$repeat_match<-d$semantic_sha256==b$semantic_sha256;stopifnot(all(d$repeat_match));fwrite(d,file.path(S,'07_logs/matrix_reproducibility.csv'))}
fwrite(d,file.path(S,'07_logs/processed_matrix_validation.csv'))
cat(nrow(d),'processed matrices validated; mode',mode,'\n')
