# Stage 6.6.3.2.3 v1.0. Original barcode audit and targeted pseudobulk.
# No downloads, no reclustering, no refitting the frozen GSE11375 bulk analysis.
options(stringsAsFactors=FALSE,scipen=999)
set.seed(20261125)
ROOT <- Sys.getenv('AD8_ROOT','@AD8_ROOT@'); R6 <- file.path(ROOT,'Result6_Aging_Associated_Modulation')
PREV <- file.path(R6,'Stage6_6_3_2_2_Age_by_Injury_Interaction_and_Targeted_NAD_Recovery_v1_0')
OLD <- file.path(R6,'Stage6_6_3_2_Age_Associated_Celltype_and_Immunometabolic_Module_Analysis_v1_0')
OUT <- file.path(R6,'Stage6_6_3_2_3_Original_Barcode_and_Targeted_NAD_Pseudobulk_v1_0')
for(d in c('00_logs','01_identity','02_pseudobulk','03_age','04_longitudinal','05_integration','06_cache')) dir.create(file.path(OUT,d),recursive=TRUE,showWarnings=FALSE)
LOG <- file.path(OUT,'00_logs','RUN_LOG.txt')
logg <- function(...) {s<-paste(format(Sys.time(),'%Y-%m-%d %H:%M:%S'),paste0(...,collapse=''),sep=' | ');message(s);cat(s,'\n',file=LOG,append=TRUE)}
need <- function(x,msg) if(!isTRUE(x)) stop(msg,call.=FALSE)
readf <- function(f) {need(file.exists(f),paste('Missing:',f));read.csv(f,check.names=FALSE,fileEncoding='UTF-8-BOM')}
writef <- function(x,f) write.csv(x,file.path(OUT,f),row.names=FALSE,na='',fileEncoding='UTF-8')
clean <- function(x) trimws(as.character(x)); num<-function(x) suppressWarnings(as.numeric(as.character(x)))
openf <- function(f) if(grepl('\\.gz$',f,ignore.case=TRUE)) gzfile(f,'rt') else file(f,'rt')
untok <- function(x) sub('^"(.*)"$','\\1',trimws(x))
key <- function(x) sort(paste(x$gene_symbol,x$module,sep='::'))
logg('Stage 6.6.3.2.3 started; original headers first; GSE11375 frozen.')
# Source files from the completed preceding stage, not newly chosen gene sets.
MP<-file.path(PREV,'05_modules','00_FROZEN59_VALIDATED_MAP.csv'); panel<-readf(MP)
need(all(c('gene_symbol','module')%in%names(panel)),'Panel schema invalid')
panel$gene_symbol<-toupper(clean(panel$gene_symbol)); panel$module<-clean(panel$module)
mods<-split(panel$gene_symbol,panel$module); need(nrow(panel)==59L&&!anyDuplicated(panel$gene_symbol)&&identical(as.integer(lengths(mods)),c(10L,7L,2L,2L,24L,14L)),'Frozen panel mismatch')
DP<-file.path(OLD,'01_GSE162806','01_preflight','01_CONFIRMED_DONOR_AGE_MAP_USED.csv');don<-readf(DP)
need(all(c('donor_id','age_years','sex')%in%names(don)),'Donor map invalid');don$age_years<-num(don$age_years);don$sex<-tolower(clean(don$sex));don$sex[don$sex=='m']<-'male';don$sex[don$sex=='f']<-'female'
ids<-c('MM3001','MM3005','MM3008','MM3009','MM3012','MM3015','MM3016','MM3020','MM3038','MM3040');need(nrow(don)==10&&!anyDuplicated(don$donor_id)&&setequal(don$donor_id,ids)&&all(is.finite(don$age_years))&&sum(don$age_years>=55)==4&&all(don$sex%in%c('male','female')),'Donor age/sex gate failed')
# Age map is reused from upstream; primary-source clinical verification remains a publication requirement.
GP<-file.path(PREV,'06_celltype','02_PUBLIC_GEO_SAMPLE_METADATA.csv');geo<-readf(GP)
need(all(c('gsm','title','metadata')%in%names(geo)),'GEO metadata missing')
geo<-geo[grepl('^MM[0-9]+_(4h|24h|72h|Ctrl)$',geo$title),,drop=FALSE]
geo$donor_id<-sub('_.*$','',geo$title);geo$timepoint<-sub('^.*_','',geo$title);geo$condition<-ifelse(geo$timepoint=='Ctrl','Control','Trauma')
need(nrow(geo)==38L&&!anyDuplicated(geo$gsm)&&!anyDuplicated(geo$title)&&setequal(geo$donor_id,ids),'Expected 38 unique human GEO samples')
need(all(vapply(seq_len(nrow(geo)),function(i) grepl(paste0(geo$donor_id[i],'_aggr.txt.gz'),geo$metadata[i],fixed=TRUE),logical(1))),'GEO aggregate filename not corroborated')
need(all(vapply(seq_len(nrow(geo)),function(i) grepl(paste0('group: ',if(geo$timepoint[i]=='4h') '<4h' else geo$timepoint[i]),geo$metadata[i],fixed=TRUE),logical(1))),'GEO group metadata disagrees with title')
geo$source_url<-paste0('https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=',geo$gsm);writef(geo,'01_identity/01_PUBLIC_38_LIBRARY_REFERENCE.csv');writef(panel,'01_identity/02_FROZEN59_MAP.csv');writef(don,'01_identity/03_DONOR_AGE_MAP.csv')
loc<-readf(file.path(PREV,'06_celltype','01_RAW_MATRIX_LOCATOR.csv'));mloc<-readf(file.path(PREV,'06_celltype','03_HEADER_METADATA_AUDIT.csv'))
need(nrow(loc)==10&&!anyDuplicated(loc$donor_id)&&setequal(loc$donor_id,ids)&&nrow(mloc)==10&&!anyDuplicated(mloc$donor_id),'Prior locator invalid')
# Header split preserves empty leading field; raw data rows will be scanned numerically.
tokens<-function(s,sep) {if(sep==' ') return(untok(strsplit(trimws(s),'[[:space:]]+')[[1]])); x<-strsplit(paste0(s,sep,'__STAGE_END__'),sep,fixed=TRUE)[[1]];untok(head(x,-1L))}
header<-function(f){con<-openf(f);on.exit(close(con));a<-readLines(con,n=2L,warn=FALSE);need(length(a)==2L,'Empty matrix');sep<-if(grepl('\t',a[1],fixed=TRUE)) '\t' else if(grepl(',',a[1],fixed=TRUE)) ',' else ' ';h<-tokens(a[1],sep);v<-tokens(a[2],sep);bc<-if(length(v)==length(h)+1L) h else if(length(v)==length(h)) h[-1L] else stop('Header/row dimension mismatch');need(length(bc)>0&&!anyDuplicated(bc)&&all(nzchar(bc)),'Invalid or duplicate raw barcodes');list(bc=bc,sep=sep)}
# Match only explicit GEO sample title or GSM at end of ORIGINAL raw column name.
# Never infer GEM suffix order, or use a time label appended only to metadata.
identify<-function(bc,g){out<-rep(NA_character_,length(bc));amb<-rep(FALSE,length(bc));for(i in seq_len(nrow(g))){
 hit<-grepl(paste0('(^|[_.:-])',g$title[i],'$'),bc,ignore.case=TRUE)|grepl(paste0('(^|[_.:-])',g$gsm[i],'$'),bc,ignore.case=TRUE)
 amb<-amb|(hit&!is.na(out)&out!=g$gsm[i]);out[hit]<-g$gsm[i]};out[amb]<-NA_character_;out}
# Match full raw_barcode exactly, or through a unique R make.names transformation.
# No dropping GEM indices or donor/time labels. Alternative mappings must agree.
matchmd<-function(bc,md,id){need('raw_barcode'%in%names(md),'Metadata lacks raw_barcode'); b<-clean(md$raw_barcode);need(!anyNA(b)&&!anyDuplicated(b)&&all(nzchar(b)),'Missing/duplicated metadata raw_barcode');need(length(b)==length(bc),'Metadata/matrix cell count differs');
 exact<-match(bc,b); if(!anyNA(exact))return(list(index=exact,rule='EXACT_RAW_BARCODE'))
 a<-make.names(bc,unique=FALSE);d<-make.names(b,unique=FALSE);need(!anyDuplicated(a)&&!anyDuplicated(d),'make.names collision');ix<-match(a,d);need(!anyNA(ix),'No bijective full-barcode match');list(index=ix,rule='BIJECTIVE_MAKE_NAMES')}
allowed<-c('T_cells','B_cells','NK_cells','Monocytes','Dendritic_cells','Platelets','Plasma_cells')
# Audit all headers before expensive streaming. Preserve complete raw names even on failure.
audit<-function(id){f<-loc$path[match(id,loc$donor_id)];mf<-mloc$metadata_path[match(id,mloc$donor_id)];need(length(f)==1&&!is.na(f)&&file.exists(f),'Raw matrix missing');need(basename(f)%in%c(paste0('GSE162806_',id,'_aggr.txt'),paste0('GSE162806_',id,'_aggr.txt.gz')),'Unexpected matrix basename');h<-header(f);bc<-h$bc;g<-geo[geo$donor_id==id,];gsm<-identify(bc,g);tp<-g$timepoint[match(gsm,g$gsm)];
 # Export literal unmodified header names, independently of metadata.
 z<-data.frame(donor_id=id,column_index=seq_along(bc),original_barcode=bc,explicit_gsm=gsm,verified_timepoint=tp,gem_number_hint=ifelse(grepl('[.-][0-9]+(_|$)',bc),sub('^.*?[.-]([0-9]+)(_.*)?$','\\1',bc,perl=TRUE),NA_character_))
 writef(z,paste0('01_identity/RAW_HEADER_',id,'.csv'))
 tt<-as.data.frame(table(timepoint=tp,useNA='ifany'));tt$donor_id<-id;writef(tt,paste0('01_identity/LIBRARY_COUNTS_',id,'.csv'))
 md<-readf(mf);need(all(c('raw_barcode','subject_id','celltype_broad','nCount_RNA','nFeature_RNA')%in%names(md)),'Metadata schema missing identity/QC fields');mi<-matchmd(bc,md,id);md<-md[mi$index,,drop=FALSE];need(all(clean(md$subject_id)==id),'Metadata donor mismatch');ct<-clean(md$celltype_broad);need(all(!is.na(ct)&ct%in%allowed),'Unrecognized/missing broad cell type');
 z$metadata_raw_barcode<-md$raw_barcode;z$match_rule<-mi$rule;z$prior_timepoint<-if('timepoint'%in%names(md)) clean(md$timepoint) else NA_character_;z$celltype<-ct;writef(z,paste0('01_identity/CELL_MATCH_',id,'.csv'))
 need(!anyNA(gsm)&&setequal(unique(gsm),g$gsm),'Original headers do not explicitly cover all expected GEO libraries; no timepoint assignment by guess')
 need(all(is.finite(num(md$nCount_RNA)))&&all(is.finite(num(md$nFeature_RNA))),'Missing prior count QC')
 list(f=f,mf=mf,h=h,md=md,gsm=gsm,tp=tp,ct=ct,n=length(bc),rule=mi$rule)
}
A<-list();S<-list();for(id in ids){q<-tryCatch(audit(id),error=function(e)e);if(inherits(q,'error')){S[[id]]<-data.frame(donor_id=id,status='BLOCKED',detail=conditionMessage(q));logg(id,': ',conditionMessage(q))}else{A[[id]]<-q;S[[id]]<-data.frame(donor_id=id,status='HEADER_IDENTITY_PASS',detail=paste(q$n,'cells;',q$rule));logg(id,': ',q$n,' cells; full GEO library coverage; ',q$rule)}}
writef(do.call(rbind,S),'01_identity/04_HEADER_IDENTITY_STATUS.csv')
# Fail closed globally if any donor has unresolved library identity. Audit-only mode is optional.
status<-function(s){writef(data.frame(stage='6.6.3.2.3',status=s,header_pass=length(A),expected_donors=10),'00_logs/STAGE_STATUS.csv');capture.output(sessionInfo(),file=file.path(OUT,'00_logs','SESSION_INFO.txt'));logg('Status: ',s)}
main<-function(){
 if(length(A)!=10L){status('BLOCKED_LIBRARY_OR_BARCODE_IDENTITY');return(invisible(NULL))}
 if(Sys.getenv('AD8_BARCODE_AUDIT_ONLY','0')=='1'){status('HEADER_AUDIT_COMPLETE_EXTRACTION_NOT_RUN');return(invisible(NULL))}
 # One donor at a time; retain only per-cell QC totals and 59 x library-celltype sums.
 extract<-function(id,a){sig<-unname(tools::md5sum(c(a$f,a$mf,MP,DP,GP)));need(!anyNA(sig),'Input hash failed');writef(data.frame(path=c(a$f,a$mf,MP,DP,GP),md5=sig),paste0('02_pseudobulk/INPUT_MD5_',id,'.csv'));cp<-file.path(OUT,'06_cache',paste0(id,'.rds'));if(file.exists(cp)){o<-readRDS(cp);if(identical(o$signature,sig)&&identical(o$version,'1.0')&&is.data.frame(o$data)&&nrow(o$data)>0){writef(o$qc,paste0('02_pseudobulk/QC_',id,'.csv'));logg('Reusing verified checkpoint ',id);return(o$data)}}
 n<-a$n;groups<-sort(unique(paste(a$gsm,a$ct,sep='::')));grp<-match(paste(a$gsm,a$ct,sep='::'),groups);ng<-length(groups);ncell<-tabulate(grp,nbins=ng);tot<-numeric(n);feat<-integer(n);target<-matrix(NA_real_,59,ng,dimnames=list(panel$gene_symbol,groups));seen<-character();nr<-0L
 con<-openf(a$f);on.exit(close(con));invisible(readLines(con,n=1L,warn=FALSE));sep<-a$h$sep
 repeat{lines<-withCallingHandlers(readLines(con,n=64L,warn=FALSE),warning=function(w)stop(conditionMessage(w)));if(!length(lines))break
 for(line in lines){p<-if(sep==' ') regexpr('[[:space:]]+',line) else regexpr(sep,line,fixed=TRUE);need(p[1]>0,'Missing row delimiter');gene<-toupper(untok(substr(line,1L,p[1]-1L)));need(nzchar(gene),'Empty gene symbol');valstr<-substring(line,p[1]+attr(p,'match.length'))
 vals<-scan(text=valstr,what=double(),sep=if(sep==' ') '' else sep,quiet=TRUE,blank.lines.skip=FALSE,comment.char='');need(length(vals)==n&&all(is.finite(vals)&vals>=0&vals==floor(vals)),'Matrix row width or integer UMI check failed');tot<-tot+vals;feat<-feat+as.integer(vals>0);nr<-nr+1L
 if(gene%in%panel$gene_symbol){need(!gene%in%seen,paste('Duplicate target gene:',gene));seen<-c(seen,gene);target[gene,]<-as.numeric(rowsum(matrix(vals,ncol=1L),grp,reorder=TRUE))}
 };if(nr%%2048L==0L)logg(id,': scanned ',nr,' gene rows')}
 need(nr>=10000L&&length(seen)>0&&all(tot>0),'Incomplete count matrix');
 qc<-data.frame(donor_id=id,n_cells=n,n_gene_rows=nr,n_target_genes=length(seen),nCount_exact=sum(tot==num(a$md$nCount_RNA)),nFeature_exact=sum(feat==num(a$md$nFeature_RNA)),max_abs_count_difference=max(abs(tot-num(a$md$nCount_RNA))),max_abs_feature_difference=max(abs(feat-num(a$md$nFeature_RNA))))
 writef(qc,paste0('02_pseudobulk/QC_',id,'.csv'));need(qc$nCount_exact==n&&qc$nFeature_exact==n,'Original UMI/feature totals do not reproduce previous annotation QC; review provenance before using annotations')
 libtot<-as.numeric(rowsum(matrix(tot,ncol=1),grp,reorder=TRUE));parts<-strsplit(groups,'::',fixed=TRUE)
 dat<-do.call(rbind,lapply(seq_len(ng),function(i){gsm<-parts[[i]][1];ct<-parts[[i]][2];data.frame(donor_id=id,gsm=gsm,timepoint=geo$timepoint[match(gsm,geo$gsm)],condition=geo$condition[match(gsm,geo$gsm)],celltype=ct,gene_symbol=panel$gene_symbol,n_cells=ncell[i],library_total=libtot[i],gene_present=panel$gene_symbol%in%seen,gene_count=target[,i],log_expression=log2(1+1e6*target[,i]/libtot[i]),source_object=a$f)}))
 saveRDS(list(version='1.0',signature=sig,data=dat,qc=qc),paste0(cp,'.part'));if(file.exists(cp))unlink(cp);need(file.rename(paste0(cp,'.part'),cp),'Checkpoint rename failed');logg(id,': pseudobulk recovered; ',length(seen),'/59 targets');dat}
 Z<-list();E<-list();for(id in ids){q<-tryCatch(extract(id,A[[id]]),error=function(e)e);if(inherits(q,'error')){E[[id]]<-data.frame(donor_id=id,status='BLOCKED',detail=conditionMessage(q));logg(id,': ',conditionMessage(q))}else{Z[[id]]<-q;E[[id]]<-data.frame(donor_id=id,status='RECOVERED',detail='Counts and annotation QC verified')}}
 writef(do.call(rbind,E),'02_pseudobulk/01_RECOVERY_STATUS.csv');if(length(Z))writef(do.call(rbind,Z),'02_pseudobulk/02_TARGET_COUNTS_LOGCPM.csv');if(length(Z)!=10L){status('PARTIAL_RECOVERY_NO_INFERENCE');return(invisible(NULL))}
 z<-do.call(rbind,Z);need(!anyDuplicated(z[c('donor_id','gsm','celltype','gene_symbol')]),'Duplicate pseudobulk key');writef(unique(z[c('donor_id','gsm','timepoint','condition','celltype','n_cells','library_total')]),'02_pseudobulk/03_LIBRARY_CELLTYPE_COUNTS.csv')
 # Frozen inference families: 7 cell types x 59 genes or 6 modules, per threshold/contrast.
 # No control ages assigned from paired trauma donor: control profiles are distinct people.
 # 4h age association and within-trauma 24h-4h / 72h-4h changes; no age-by-injury claim.
 Bperm<-9999L;perm_cache<-new.env(parent=emptyenv());assoc<-function(age,y){ok<-is.finite(age)&is.finite(y);age<-age[ok];y<-y[ok];empty<-c(rho=NA_real_,P=NA_real_,loo_sign=NA_real_);if(length(age)<6L||sum(age<55)<2L||sum(age>=55)<2L||sd(y)==0||sd(age)==0)return(empty);r<-cor(age,y,method='spearman');aa<-rank(age);bb<-rank(y);aa<-aa-mean(aa);bb<-bb-mean(bb);nn<-length(aa);kk<-as.character(nn);if(!exists(kk,envir=perm_cache,inherits=FALSE))assign(kk,replicate(Bperm,sample.int(nn)),envir=perm_cache);ixp<-get(kk,envir=perm_cache,inherits=FALSE);p<-as.numeric(crossprod(aa,matrix(bb[ixp],nrow=nn)))/sqrt(sum(aa^2)*sum(bb^2));loo<-vapply(seq_along(age),function(i)suppressWarnings(cor(age[-i],y[-i],method='spearman')),numeric(1));c(rho=r,P=(1+sum(abs(p)>=abs(r)-1e-12))/(Bperm+1),loo_sign=if(all(is.finite(loo)))mean(sign(loo)==sign(r))else NA_real_)}
 # The same measured gene set is used at both visits; paired change defined on logCPM scale.
 makeY<-function(ct,tp,th){d<-z[z$celltype==ct&z$timepoint==tp&z$condition=='Trauma'&z$n_cells>=th,];y<-matrix(NA_real_,59,length(ids),dimnames=list(panel$gene_symbol,ids));if(nrow(d))y[cbind(match(d$gene_symbol,panel$gene_symbol),match(d$donor_id,ids))]<-d$log_expression;y}
 dd<-don[match(ids,don$donor_id),];R<-list();G<-list();V<-list();C<-list();bulkfile<-file.path(PREV,'09_cache','bulk_complete.rds');bulk<-if(file.exists(bulkfile))tryCatch(readRDS(bulkfile),error=function(e)NULL)else NULL
 for(th in c(20L,50L))for(ct in allowed){base<-makeY(ct,'4h',th);for(contrast in c('4h','24h_minus_4h','72h_minus_4h')){
 y<-if(contrast=='4h')base else makeY(ct,sub('_minus_4h','',contrast),th)-base
 ds<-which(colSums(is.finite(y))>0);d<-dd[ds,,drop=FALSE];y<-y[,ds,drop=FALSE];ok<-if(length(ds)>=2L)rowSums(is.finite(y))==length(ds)&apply(y,1,sd)>0 else rep(FALSE,59);ok[is.na(ok)]<-FALSE
 for(g in panel$gene_symbol){a<-if(ok[match(g,panel$gene_symbol)])assoc(d$age_years,y[g,])else c(rho=NA_real_,P=NA_real_,loo_sign=NA_real_);G[[length(G)+1L]]<-data.frame(threshold=th,celltype=ct,contrast=contrast,gene_symbol=g,n_donors=length(ds),n_young=sum(d$age_years<55),n_aged=sum(d$age_years>=55),as.list(a))}
 for(m in names(mods)){genes<-intersect(mods[[m]],rownames(y)[ok]);eligible<-length(genes)>=3L&&length(genes)/length(mods[[m]])>=.5&&length(ds)>=6&&sum(d$age_years<55)>=2&&sum(d$age_years>=55)>=2;a<-am<-ax<-c(rho=NA_real_,P=NA_real_,loo_sign=NA_real_)
 if(eligible){v<-colMeans(t(scale(t(y[genes,,drop=FALSE]))));a<-assoc(d$age_years,v);ix<-d$sex=='male';am<-assoc(d$age_years[ix],v[ix]);ix<-d$donor_id!='MM3040';ax<-assoc(d$age_years[ix],v[ix]);V[[length(V)+1L]]<-data.frame(threshold=th,celltype=ct,contrast=contrast,module=m,donor_id=d$donor_id,age_years=d$age_years,score=v)
 # Cross-cohort only acute 4h association; same exact genes and separate scaling.
 if(contrast=='4h'&&!is.null(bulk)&&is.matrix(bulk$bulk)&&is.data.frame(bulk$meta)&&all(c('age10','sex','group_code','geo_accession')%in%names(bulk$meta))&&ncol(bulk$bulk)==158L&&nrow(bulk$meta)==158L&&identical(colnames(bulk$bulk),as.character(bulk$meta$geo_accession))){B<-bulk$bulk;common<-intersect(genes,rownames(B));common<-common[vapply(common,function(g)all(is.finite(B[g,]))&&sd(B[g,])>0,logical(1))];if(length(common)>=3&&length(common)/length(mods[[m]])>=.5){w<-colMeans(t(scale(t(B[common,,drop=FALSE]))));u<-colMeans(t(scale(t(y[common,,drop=FALSE]))));fit<-lm(w~age10+sex+group_code,data=bulk$meta);be<-unname(coef(fit)['age10']);rho<-cor(d$age_years,u,method='spearman');C[[length(C)+1L]]<-data.frame(threshold=th,celltype=ct,module=m,genes=paste(common,collapse=';'),cell_n=length(ds),bulk_n=158,cell_rho=rho,bulk_beta=be,direction_match=sign(rho)==sign(be),status='DESCRIPTIVE_NOT_INDEPENDENT_REPLICATION')}}}
 R[[length(R)+1L]]<-data.frame(threshold=th,celltype=ct,contrast=contrast,module=m,n_donors=length(ds),n_young=sum(d$age_years<55),n_aged=sum(d$age_years>=55),n_genes=length(genes),genes=paste(genes,collapse=';'),eligible=eligible,rho=a[1],P=a[2],loo_sign=a[3],male_rho=am[1],male_P=am[2],exclude_MM3040_rho=ax[1],exclude_MM3040_P=ax[2])}
 }}
 r<-do.call(rbind,R);g<-do.call(rbind,G);for(nm in c('P','male_P','exclude_MM3040_P'))r[[paste0('q_',nm)]]<-ave(r[[nm]],interaction(r$threshold,r$contrast),FUN=function(v)p.adjust(v,'BH',n=42L));g$q<-ave(g$P,interaction(g$threshold,g$contrast),FUN=function(v)p.adjust(v,'BH',n=413L));writef(r[r$contrast=='4h',],'03_age/01_MODULE_ASSOCIATIONS.csv');writef(g[g$contrast=='4h',],'03_age/02_GENE_ASSOCIATIONS.csv');writef(r[r$contrast!='4h',],'04_longitudinal/01_PAIRED_CHANGE_MODULE_ASSOCIATIONS.csv');writef(g[g$contrast!='4h',],'04_longitudinal/02_PAIRED_CHANGE_GENE_ASSOCIATIONS.csv');if(length(V))writef(do.call(rbind,V),'03_age/03_DONOR_MODULE_SCORES.csv');if(length(C))writef(do.call(rbind,C),'05_integration/01_EXACT_SHARED_GENE_DIRECTION.csv')else writef(data.frame(status='NO_VERIFIED_ALIGNED_BULK_COMPARISON_OR_ELIGIBLE_MODULE'),'05_integration/01_EXACT_SHARED_GENE_DIRECTION.csv')
 status('COMPLETE_EXPLORATORY_TRAUMA_AGE_AND_PAIRED_CHANGE')
}
tryCatch(main(),error=function(e){logg('ERROR: ',conditionMessage(e));status('BLOCKED_RUNTIME_REVIEW');stop(conditionMessage(e),call.=FALSE)})
