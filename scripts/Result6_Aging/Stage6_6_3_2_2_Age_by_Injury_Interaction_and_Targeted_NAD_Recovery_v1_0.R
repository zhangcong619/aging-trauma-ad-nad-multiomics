# Stage 6.6.3.2.2 v1.0 | interaction validation and targeted recovery
# No GEO downloads, no H5AD/Seurat reading. Previous output remains unchanged.
options(stringsAsFactors=FALSE, scipen=999)
set.seed(20261125)
ROOT <- Sys.getenv("AD8_ROOT", "@AD8_ROOT@")
R6 <- file.path(ROOT,"Result6_Aging_Associated_Modulation")
PREV <- file.path(R6,"Stage6_6_3_2_Age_Associated_Celltype_and_Immunometabolic_Module_Analysis_v1_0")
PREV1 <- file.path(R6,"Stage6_6_3_2_1_Robustness_Validation_and_Celltype_NAD_Remodeling_v1_0_1")
OUT <- file.path(R6,"Stage6_6_3_2_2_Age_by_Injury_Interaction_and_Targeted_NAD_Recovery_v1_0")
for(d in c("00_logs","01_identity","02_genes","03_pathways","04_drivers","05_modules","06_celltype","07_integration","08_figures","09_cache","06_celltype/checkpoints")) dir.create(file.path(OUT,d),recursive=TRUE,showWarnings=FALSE)
LOG <- file.path(OUT,"00_logs","RUN_LOG.txt")
logg <- function(...) { z<-paste(format(Sys.time(),"%Y-%m-%d %H:%M:%S"),paste0(...,collapse=""),sep=" | "); message(z); cat(z,"\n",file=LOG,append=TRUE) }
fail <- function(...) {logg("ERROR: ",...);stop(paste0(...,collapse=""),call.=FALSE)}
write_csv <- function(x,rel) utils::write.csv(x,file.path(OUT,rel),row.names=FALSE,na="",fileEncoding="UTF-8")
readf <- function(f) {if(!file.exists(f)) fail("Missing: ",f); read.csv(f,check.names=FALSE,fileEncoding="UTF-8-BOM")}
need <- function(x,msg) if(!isTRUE(x)) fail(msg)
clean <- function(x) trimws(as.character(x))
num <- function(x) suppressWarnings(as.numeric(as.character(x)))
logg("Stage 6.6.3.2.2 v1.0 started; no GEO download.")


bulk_branch <- function(){
META <- file.path(R6,"Stage6_6_3_1_2_AgeField_Correction_and_DonorMapping_Audit_v1_0","02_GSE11375","01_GSE11375_SAMPLE_LEVEL_AGE_RECONSTRUCTION.csv")
MATRIX <- file.path(R6,"GSE11375","GSE11375_series_matrix.txt.gz")
GPL <- file.path(R6,"GSE11375","GPL570-55999.txt")
MAP <- file.path(ROOT,"Stage5_4_CellType_CrossDisease_Convergence_v1_0","00_frozen_inputs","Result4_59Gene_Module_Map.csv")
OLDPATH <- file.path(PREV1,"03_pathways","age_by_injury_overlap.csv")
OLDGENE <- file.path(PREV1,"02_genes","age_by_injury_overlap.csv")
DONOR <- file.path(PREV,"01_GSE162806","01_preflight","01_CONFIRMED_DONOR_AGE_MAP_USED.csv")
msfiles <- file.path(PREV,"00_cache",paste0("MSigDB_",c("Hallmark","Reactome","GO_BP"),".rds"))
inputs <- c(META,MATRIX,GPL,MAP,OLDPATH,OLDGENE,DONOR,msfiles)
need(all(file.exists(inputs)),paste("Missing frozen inputs:",paste(inputs[!file.exists(inputs)],collapse=" | ")))
write_csv(data.frame(path=inputs,bytes=file.info(inputs)$size,md5=unname(tools::md5sum(inputs))),"00_logs/INPUT_MANIFEST.csv")
  signature <- unname(tools::md5sum(c(inputs,file.path(PREV1,"05_modules","00_FROZEN59_VALIDATED_MAP.csv"))))
  cache <- file.path(OUT,"09_cache","bulk_complete.rds")
  if(file.exists(cache)) { obj<-readRDS(cache); if(identical(obj$signature,signature) && identical(obj$version,"1.0") && all(file.exists(file.path(OUT,obj$required)))) {logg("Bulk checkpoint verified; skipping completed models.");return(obj)} }
  for(pkg in c("limma","statmod")) if(!requireNamespace(pkg,quietly=TRUE)) fail("Missing package: ",pkg)
# Verify the exact local files used in v1.0.3.
need(identical(unname(tools::md5sum(c(MATRIX,GPL,MAP))),c("5e17af547201087ef41981a416876a87","3119915916d8279ffe4951a64fc7eae2","17ec37022297838483419b7a3c339876")),"Local matrix, GPL or map differs from archived Stage 6.6.3.2 manifest.")
# Validate the frozen panel before expensive work. Resolve both supported schema
# variants against the previously exported 59-gene membership (not its effects).
# The earlier GSE11375 association statistics are invalid, but the frozen panel
# membership is independent of sample identity and was not reselected.
f <- readf(MAP)
write_csv(data.frame(column=names(f),class=vapply(f,function(x) paste(class(x),collapse=";"),character(1)),n_nonmissing=vapply(f,function(x) sum(!is.na(x)),integer(1))),"00_logs/FROZEN_MAP_COLUMN_SCHEMA.csv")
need("gene_symbol" %in% names(f), "Frozen map lacks gene_symbol; inspect FROZEN_MAP_COLUMN_SCHEMA.csv")
module_candidates <- intersect(c("module_short","module"),names(f))
need(length(module_candidates)>0L,paste("Frozen map lacks module_short/module. Available:",paste(names(f),collapse=" | ")))
ref_path <- file.path(PREV1,"05_modules","00_FROZEN59_VALIDATED_MAP.csv")
ref <- readf(ref_path)
write_csv(data.frame(path=ref_path,md5=unname(tools::md5sum(ref_path))),"00_logs/FROZEN_MAP_REFERENCE_HASH.csv")
need(all(c("gene_symbol","module") %in% names(ref)),"Archived frozen panel membership schema invalid")
make_panel <- function(genes, modules) {
  data.frame(gene_symbol=toupper(clean(genes)),module=clean(modules),stringsAsFactors=FALSE)
}
valid_panel <- function(z) {
  nrow(z)==59L && all(!is.na(z$gene_symbol)&nzchar(z$gene_symbol)) &&
    all(!is.na(z$module)&nzchar(z$module)) && !anyDuplicated(z$gene_symbol) &&
    length(unique(z$module))==6L
}
ref_panel <- unique(make_panel(ref$gene_symbol,ref$module))
need(valid_panel(ref_panel),"Archived frozen panel is not 59 unique genes / 6 modules")
key <- function(z) sort(paste(z$gene_symbol,z$module,sep="::"))
choices <- lapply(module_candidates,function(nm) unique(make_panel(f[["gene_symbol"]],f[[nm]])))
matched_cols <- vapply(choices,function(z) valid_panel(z)&&identical(key(z),key(ref_panel)),logical(1))
need(any(matched_cols),"Frozen panel columns do not reproduce archived gene-module assignments; no automatic reassignment allowed")
chosen <- which(matched_cols)[1L]
panel <- choices[[chosen]]
mods <- split(panel$gene_symbol,panel$module)
expected_n <- c(10L,7L,2L,2L,24L,14L)
need(identical(as.integer(lengths(mods)),expected_n),"Unexpected frozen module sizes; inspect map before proceeding")
write_csv(panel,"05_modules/00_FROZEN59_VALIDATED_MAP.csv")
write_csv(data.frame(module=names(mods),n_frozen=as.integer(lengths(mods))),"05_modules/00_FROZEN_MODULE_SIZE_AUDIT.csv")
write_csv(data.frame(candidate_column=module_candidates,matches_archived_panel=matched_cols,selected=seq_along(module_candidates)==chosen),"00_logs/FROZEN_MAP_FIELD_RESOLUTION.csv")
logg("Frozen panel gate passed: 59 genes / 6 modules; source column=",module_candidates[chosen],"; assignments match archived panel.")
m <- readf(META)
need(all(c("geo_accession","title","age_years","sex","sample_group","final_disposition") %in% names(m)),"Metadata schema mismatch")
need(nrow(m)==184L && !anyDuplicated(m$geo_accession),"Expected 184 unique GSMs")
m$old_class <- m$sample_group
m$injury <- ifelse(grepl("^group-[12]-pt-t[0-9]+$",m$title),"Trauma",ifelse(grepl("^group-[12]-ctl-c[0-9]+$",m$title),"Control",NA_character_))
m$patient_token <- sub("^.*-", "",m$title)
m$group_code <- factor(sub("^group-([12])-.*$","\\1",m$title))
m$sex <- factor(tolower(clean(m$sex)))
m$age_years <- num(m$age_years)
need(!anyNA(m$injury) && !anyDuplicated(m$patient_token) && sum(m$injury=="Trauma")==158L && sum(m$injury=="Control")==26L,"Title-based cohort identity gate failed")
need(all(is.finite(m$age_years)) && all(m$sex %in% c("female","male")),"Age/sex incomplete")
# Independently compare accession/title/age/sex with raw local GEO header.
con <- gzfile(MATRIX,"rt"); hdr <- character(); repeat {line <- readLines(con,n=1L,warn=FALSE); if(!length(line)||trimws(line)=="!series_matrix_table_begin") break; hdr<-c(hdr,line)}; close(con)
field <- function(key) {z<-hdr[startsWith(hdr,paste0(key,"\t"))]; lapply(z,function(a) {v<-strsplit(a,"\t",fixed=TRUE)[[1]][-1];sub('^"(.*)"$','\\1',v)})}
g <- field("!Sample_geo_accession"); tt<-field("!Sample_title"); cc<-field("!Sample_characteristics_ch1")
need(length(g)==1L && length(tt)==1L && length(g[[1]])==184L && length(tt[[1]])==184L && !anyDuplicated(g[[1]]),"Raw GEO header identity gate failed")
ii<-match(m$geo_accession,g[[1]]); need(!anyNA(ii),"GEO metadata missing GSM")
get_field <- function(pattern) {hits<-lapply(cc,function(v) {if(length(v)!=184L) fail("Malformed GEO characteristics row"); ifelse(grepl(pattern,v,ignore.case=TRUE,perl=TRUE),sub(pattern,"\\1",v,ignore.case=TRUE,perl=TRUE),NA_character_)}); if(!length(hits)) return(rep(NA_character_,184)); a<-do.call(cbind,hits); apply(a,1,function(v){u<-unique(na.omit(v)); if(length(u)==1L) u else NA_character_})}
raw_age<-num(get_field("^age\\s*:\\s*([0-9]+(?:\\.[0-9]+)?)\\s*$")); raw_sex<-tolower(get_field("^(?:gender|sex)\\s*:\\s*(female|male)\\s*$"))
m$raw_title<-tt[[1]][ii]; m$raw_age<-raw_age[ii]; m$raw_sex<-raw_sex[ii]
m$identity_ok<-!is.na(m$raw_age)&!is.na(m$raw_sex)&m$title==m$raw_title&m$age_years==m$raw_age&as.character(m$sex)==m$raw_sex
write_csv(m,"01_identity/01_ALL184_CORRECTED_IDENTITY_AUDIT.csv")
write_csv(as.data.frame(table(m$injury,m$old_class)),"01_identity/02_OLD_VS_CORRECTED_CLASS.csv")
need(all(m$identity_ok),"Raw GEO title/age/sex disagreement; inspect identity audit before any inference")
m$injury<-factor(m$injury,levels=c("Control","Trauma"))
write_csv(do.call(rbind,lapply(split(m,m$injury),function(z)data.frame(group=as.character(z$injury[1]),n=nrow(z),min_age=min(z$age_years),max_age=max(z$age_years),mean_age=mean(z$age_years),sd_age=sd(z$age_years),n_age55=sum(z$age_years==55)))),"01_identity/03_CORRECTED_AGE_SUMMARY.csv")
write_csv(as.data.frame(table(m$injury,m$group_code,m$sex)),"01_identity/04_GROUP_SEX_BALANCE.csv")
logg("Identity gate passed; corrected 158 trauma, 26 controls.")

read_geo_matrix_local <- function(path) {
  con <- gzfile(path, open = "rt")
  on.exit(close(con), add = TRUE)
  z <- withCallingHandlers(readLines(con, warn = FALSE),
      warning = function(w) stop(conditionMessage(w), call. = FALSE))
  beg <- which(trimws(z) == "!series_matrix_table_begin")
  end <- which(trimws(z) == "!series_matrix_table_end")
  if (length(beg) != 1L || length(end) != 1L || end <= beg + 1L)
    fail("Series matrix begin/end markers invalid or missing.")
  platform <- grep("^!Sample_platform_id\t", z[seq_len(beg - 1L)], value=TRUE)
  if (length(platform) != 1L) fail("Missing or ambiguous sample platform metadata.")
  pl <- gsub('"', '', strsplit(platform, "\t", fixed=TRUE)[[1]][-1], fixed=TRUE)
  if (length(pl) != 184L || any(pl != "GPL570")) fail("Unexpected platform metadata; expected 184 GPL570 samples.")
  tc <- textConnection(z[(beg+1L):(end-1L)])
  on.exit(close(tc), add=TRUE)
  tab <- utils::read.delim(tc,
      header=TRUE, check.names=FALSE, stringsAsFactors=FALSE, quote='"',
      comment.char="", fill=FALSE, na.strings=c("NA", "null", ""))
  if (nrow(tab) != 54675L || ncol(tab) != 185L || names(tab)[1] != "ID_REF")
    fail("Unexpected GPL570 matrix dimensions/header: ", nrow(tab), " x ", ncol(tab))
  ids <- as.character(tab[[1]])
  samples <- names(tab)[-1L]
  if (anyNA(ids) || anyDuplicated(ids) || anyDuplicated(samples) ||
      !all(grepl("^GSM[0-9]+$", samples))) fail("Invalid matrix probe IDs or GSM columns.")
  m <- as.matrix(tab[-1L]); suppressWarnings(storage.mode(m) <- "double")
  rownames(m) <- ids; colnames(m) <- samples
  m
}
read_gpl_local <- function(path) {
  lines <- readLines(path, warn=FALSE)
  # GEO annotation files normally begin with #column descriptions followed by ID header.
  candidates <- grep('^("?ID"?)\t', lines, ignore.case=TRUE)
  if (length(candidates) != 1L) fail("Expected one ID header in GPL570 annotation; found ", length(candidates))
  h <- candidates[1L]
  e <- which(trimws(lines) == "!platform_table_end" & seq_along(lines) > h)
  last <- if (length(e)) e[1L]-1L else length(lines)
  use <- lines[h:last]
  use <- use[nzchar(trimws(use))]
  # Read only the probe and symbol fields. The rest of the annotation is not needed.
  header <- gsub('"', '', strsplit(use[1L], "\t", fixed=TRUE)[[1]], fixed=TRUE)
  norm <- tolower(gsub("[^a-zA-Z0-9]", "", header))
  id <- which(norm == "id")
  sym <- which(norm == "genesymbol")
  if (length(id) != 1L || length(sym) != 1L) fail("GPL570 annotation ID/Gene symbol columns ambiguous or missing: ", paste(header, collapse=" | "))
  # Preserve empty fields (including trailing ones) by appending a sentinel.
  fields <- strsplit(paste0(use[-1L], "\t__END__"), "\t", fixed=TRUE)
  valid <- lengths(fields) == length(header)+1L
  if (!all(valid)) fail("GPL570 annotation contains ", sum(!valid), " malformed rows; inspect file before mapping.")
  strip_quotes <- function(x) sub('^"(.*)"$', '\\1', x)
  out <- data.frame(ID=strip_quotes(vapply(fields, `[`, character(1), id)),
      `Gene symbol`=strip_quotes(vapply(fields, `[`, character(1), sym)), check.names=FALSE)
  if (anyNA(out$ID) || anyDuplicated(out$ID)) fail("Duplicate/missing GPL570 annotation probe IDs.")
  if (sum(out$ID %in% rownames(emat_log2)) < 50000L) fail("GPL570 annotation overlaps fewer than 50,000 matrix probes.")
  out
}
split_symbols <- function(x) {
  if (is.na(x) || !nzchar(trimws(as.character(x)))) return(character())
  z <- unlist(strsplit(toupper(as.character(x)), "///|;|\\||,", perl = TRUE))
  z <- trimws(z)
  z <- z[nzchar(z) & !z %in% c("---", "NA", "N/A")]
  unique(z)
}
hc3_age_effect <- function(y, design, coef_name = "age10") {
  ok <- is.finite(y) & apply(design, 1, function(z) all(is.finite(z)))
  y <- y[ok]
  X <- design[ok, , drop = FALSE]
  if (nrow(X) <= ncol(X) + 2L || qr(X)$rank < ncol(X)) {
    return(data.frame(
      estimate = NA_real_, se_HC3 = NA_real_, conf_low = NA_real_,
      conf_high = NA_real_, t_HC3 = NA_real_, p_HC3 = NA_real_,
      n = nrow(X), stringsAsFactors = FALSE
    ))
  }
  fit <- stats::lm.fit(X, y)
  beta <- fit$coefficients
  if (is.null(names(beta))) names(beta) <- colnames(X)
  if (!coef_name %in% names(beta)) {
    return(data.frame(
      estimate = NA_real_, se_HC3 = NA_real_, conf_low = NA_real_,
      conf_high = NA_real_, t_HC3 = NA_real_, p_HC3 = NA_real_,
      n = nrow(X), stringsAsFactors = FALSE
    ))
  }
  resid <- as.numeric(y - X %*% beta)
  qx <- qr(X)
  qmat <- qr.Q(qx)
  h <- rowSums(qmat^2)
  adj <- resid / pmax(1 - h, 1e-8)
  bread <- tryCatch(solve(crossprod(X)), error = function(e) NULL)
  if (is.null(bread)) {
    return(data.frame(
      estimate = NA_real_, se_HC3 = NA_real_, conf_low = NA_real_,
      conf_high = NA_real_, t_HC3 = NA_real_, p_HC3 = NA_real_,
      n = nrow(X), stringsAsFactors = FALSE
    ))
  }
  meat <- crossprod(X, X * (adj^2))
  V <- bread %*% meat %*% bread
  se <- sqrt(pmax(diag(V), 0))
  j <- match(coef_name, colnames(X))
  df <- nrow(X) - ncol(X)
  tval <- beta[j] / se[j]
  pval <- 2 * stats::pt(abs(tval), df = df, lower.tail = FALSE)
  crit <- stats::qt(0.975, df = df)
  data.frame(
    estimate = unname(beta[j]),
    se_HC3 = unname(se[j]),
    conf_low = unname(beta[j] - crit * se[j]),
    conf_high = unname(beta[j] + crit * se[j]),
    t_HC3 = unname(tval),
    p_HC3 = unname(pval),
    n = nrow(X),
    stringsAsFactors = FALSE
  )
}


emat_raw<-read_geo_matrix_local(MATRIX)
need(setequal(colnames(emat_raw),m$geo_accession),"Expression GSM mismatch")
emat_raw<-emat_raw[,m$geo_accession,drop=FALSE]
need(all(is.finite(emat_raw)) && min(emat_raw)>=0 && median(emat_raw)>20,"Unexpected expression scale")
emat_log2<-log2(emat_raw+1); rm(emat_raw); gc()
gpl_tbl<-read_gpl_local(GPL)


ss<-lapply(gpl_tbl[["Gene symbol"]],split_symbols); ok<-lengths(ss)==1L
ann<-data.frame(probe_id=gpl_tbl$ID[ok],gene_symbol=vapply(ss[ok],`[`,character(1),1L))
ann<-ann[ann$probe_id %in% rownames(emat_log2),,drop=FALSE]
tr<-which(m$injury=="Trauma"); tm<-droplevels(m[tr,]); tm$age10<-(tm$age_years-mean(tm$age_years))/10
# Probe selection is age-blind and based on corrected trauma arrays only.
ann$iqr<-apply(emat_log2[ann$probe_id,tr,drop=FALSE],1,IQR); ann<-ann[order(ann$gene_symbol,-ann$iqr,ann$probe_id),]
pm<-ann[!duplicated(ann$gene_symbol),]; Xall<-emat_log2[pm$probe_id,,drop=FALSE]; rownames(Xall)<-pm$gene_symbol
S<-rowsum(emat_log2[ann$probe_id,,drop=FALSE],ann$gene_symbol,reorder=TRUE); counts<-table(ann$gene_symbol); S<-S/as.numeric(counts[rownames(S)]); Xmean<-S[rownames(Xall),,drop=FALSE]
write_csv(pm,"02_genes/01_CORRECTED_PROBE_MAP.csv")
# Freeze same pathway family from prior RDS caches, not online database.
coll<-c("Hallmark","Reactome","GO_BP"); sets<-list()
for(i in seq_along(coll)){a<-readRDS(msfiles[i]); need(all(c("gs_name","gene_symbol") %in% names(a)),"MSigDB cache invalid"); ss<-split(toupper(clean(a$gene_symbol)),paste(coll[i],a$gs_name,sep="::"));sets<-c(sets,lapply(ss,unique))}
sets<-sets[lengths(sets)>=10L & lengths(sets)<=500L]; sets<-lapply(sets,intersect,y=rownames(Xall)); sets<-sets[lengths(sets)>=10L]
oldp<-readf(OLDPATH); need(setequal(names(sets),oldp$pathway_id) && length(sets)==6455L,"Pathway family differs from prior 6455 tests")
idx<-lapply(sets,match,table=rownames(Xall)); need(all(lengths(idx)>0L),"Pathway index failure")

# Primary design must reproduce the previous corrected interaction exactly.
m$age10 <- (m$age_years-mean(m$age_years))/10
lo <- max(tapply(m$age_years,m$injury,min)); hi <- min(tapply(m$age_years,m$injury,max))
jj <- which(m$age_years>=lo & m$age_years<=hi); mm <- droplevels(m[jj,]); Y <- Xall[,jj,drop=FALSE]
need(length(jj)==178L && sum(mm$injury=="Control")==26L && lo==17 && hi==54,"Interaction cohort no longer matches baseline")
write_csv(mm,"01_identity/06_INTERACTION_SAMPLE_SET.csv")
makeD <- function(z,male=FALSE) model.matrix(if(male) ~age10*injury+group_code else ~age10*injury+sex+group_code,droplevels(z))
D <- makeD(mm); ci <- "age10:injuryTrauma"
need(qr(D)$rank==ncol(D) && ci %in% colnames(D),"Primary interaction design rank failure")
contr <- function(D,type){v<-setNames(rep(0,ncol(D)),colnames(D)); if(type %in% c("control","trauma"))v["age10"]<-1;if(type %in% c("interaction","trauma"))v[ci]<-1;v}
fit_all <- function(Y,D,tag){
 need(qr(D)$rank==ncol(D)&&nrow(D)==ncol(Y),paste("Rank failure",tag)); f<-limma::lmFit(Y,D); C<-sapply(c("control","trauma","interaction"),function(k)contr(D,k)); ff<-limma::eBayes(limma::contrasts.fit(f,C),trend=TRUE,robust=TRUE)
 ans<-do.call(rbind,lapply(seq_len(ncol(C)),function(i){t<-limma::topTable(ff,coef=i,number=Inf,sort.by="none",confint=TRUE); t$gene_symbol<-rownames(t);t$contrast<-colnames(C)[i];t}));write_csv(ans,paste0("02_genes/",tag,"_SLOPES.csv"));ans}
# Exact reproduction guard: compares all archived interaction coefficients and P values.
primary<-fit_all(Y,D,"primary"); ip<-primary[primary$contrast=="interaction",]; oldg<-readf(OLDGENE); j<-match(ip$gene_symbol,oldg$gene_symbol)
need(!anyNA(j)&&nrow(ip)==nrow(oldg)&&max(abs(ip$logFC-oldg$logFC[j]))<1e-7&&max(abs(ip$P.Value-oldg$P.Value[j]))<1e-5,"Previous corrected interaction could not be reproduced; stop rather than change baseline.")
logg("Interaction baseline reproduced; n=178; 21813-gene family.")
cam<-function(Y,D,cor,tag,type="interaction"){
 z<-limma::camera(Y,idx,design=D,contrast=unname(contr(D,type)),inter.gene.cor=cor,allow.neg.cor=FALSE,sort=FALSE);z$pathway_id<-rownames(z);z$q<-p.adjust(z$PValue,"BH",n=length(idx));z$model<-tag;write_csv(z,paste0("03_pathways/",tag,".csv"));z}
P<-list();P$fixed_001<-cam(Y,D,.01,"fixed_001"); k<-match(P$fixed_001$pathway_id,oldp$pathway_id);need(!anyNA(k)&&max(abs(P$fixed_001$PValue-oldp$PValue[k]))<1e-5,"Archived CAMERA interaction mismatch")
P$fixed_005<-cam(Y,D,.05,"fixed_005"); P$fixed_010<-cam(Y,D,.10,"fixed_010");P$estimated_cor<-cam(Y,D,NA_real_,"estimated_cor")
z<-limma::cameraPR(ip$t[match(rownames(Y),ip$gene_symbol)],idx,use.ranks=TRUE,inter.gene.cor=.01,sort=FALSE);z$pathway_id<-rownames(z);z$q<-p.adjust(z$PValue,"BH",n=length(idx));z$model<-"rank_cameraPR";write_csv(z,"03_pathways/rank_cameraPR.csv");P$rank_cameraPR<-z
P$mean_probe<-cam(Xmean[,jj,drop=FALSE],D,.01,"mean_probe");invisible(fit_all(Xmean[,jj,drop=FALSE],D,"mean_probe"))
# Keep common support as primary; full range and narrower support are sensitivities.
subsets<-list(full_range=seq_len(nrow(m)),restricted_20_50=which(m$age_years>=20&m$age_years<=50),male_overlap=jj[mm$sex=="male"])
for(tag in names(subsets)){
 i<-subsets[[tag]]; ss<-droplevels(m[i,]); DD<-makeD(ss,tag=="male_overlap"); if(qr(DD)$rank<ncol(DD)||!ci%in%colnames(DD)){logg("Nonestimable sensitivity: ",tag);next}
 P[[tag]]<-cam(Xall[,i,drop=FALSE],DD,.01,tag);invisible(fit_all(Xall[,i,drop=FALSE],DD,tag));write_csv(ss,paste0("01_identity/",tag,"_samples.csv"))
}
for(type in c("control","trauma")) invisible(cam(Y,D,NA_real_,paste0(type,"_slope_estimated_cor"),type))
wide<-data.frame(pathway_id=names(sets));for(k in names(P)){z<-P[[k]];i<-match(wide$pathway_id,z$pathway_id);wide[[paste0(k,"_q")]]<-z$q[i];wide[[paste0(k,"_direction")]]<-z$Direction[i]}
wide$correlation_robust<-with(wide,fixed_001_q<.05 & fixed_005_q<.05 & estimated_cor_q<.05 & fixed_001_direction==fixed_005_direction & fixed_001_direction==estimated_cor_direction)
wide$multi_method_robust<-with(wide,correlation_robust & mean_probe_q<.05 & fixed_001_direction==mean_probe_direction)
write_csv(wide,"03_pathways/ALL_INTERACTION_ROBUSTNESS.csv")
write_csv(do.call(rbind,lapply(names(P),function(k)data.frame(model=k,n_test=nrow(P[[k]]),n_q05=sum(P[[k]]$q<.05,na.rm=TRUE)))),"03_pathways/MODEL_HIT_COUNTS.csv")
# Prespecified biological themes plus archived top 10 pathways, explicitly post-discovery.
focus<-unique(c(head(oldp$pathway_id[order(oldp$q,oldp$PValue)],10),names(sets)[grepl("HALLMARK_OXIDATIVE_PHOSPHORYLATION$|HALLMARK_GLYCOLYSIS$|NEUTROPHIL_DEGRANULATION$|ATP_SYNTHESIS_COUPLED_ELECTRON_TRANSPORT$|NADH.*UBIQUINONE|NAD.*BIOSYNTHETIC_PROCESS$",names(sets))]));focus<-intersect(focus,names(sets));
write_csv(wide[match(focus,wide$pathway_id),],"04_drivers/FOCUS_PATHWAY_ROBUSTNESS.csv")
# Score-level inference is a separate test (not equivalent to competitive CAMERA).
# Freeze gene standardization across primary 178 samples for all LOO runs.
Z<-t(scale(t(Y))); Z[!is.finite(Z)]<-NA_real_
scores<-list(); membership<-list(); for(k in focus){g<-intersect(sets[[k]],rownames(Z));g<-g[rowSums(!is.finite(Z[g,,drop=FALSE]))==0];if(length(g)>=10){scores[[paste0("PATH::",k)]]<-colMeans(Z[g,,drop=FALSE]);membership[[paste0("PATH::",k)]]<-g}}
for(k in names(mods)){g<-intersect(mods[[k]],rownames(Z));g<-g[rowSums(!is.finite(Z[g,,drop=FALSE]))==0];if(length(g)>=3&&length(g)/length(mods[[k]])>=.5){scores[[paste0("MODULE::",k)]]<-colMeans(Z[g,,drop=FALSE]);membership[[paste0("MODULE::",k)]]<-g}}
for(k in oldg$gene_symbol[oldg$adj.P.Val<.05]){scores[[paste0("GENE::",k)]]<-as.numeric(Y[k,]);membership[[paste0("GENE::",k)]]<-k}
# Robust covariance for arbitrary slope contrasts.
hc3<-function(y,D,v){ if(qr(D)$rank<ncol(D)||nrow(D)<=ncol(D)+2)return(c(beta=NA,se=NA,low=NA,high=NA,p=NA));f<-lm.fit(D,y);h<-rowSums(qr.Q(qr(D))^2);if(any(h>=1-1e-8))return(c(beta=NA,se=NA,low=NA,high=NA,p=NA));A<-solve(crossprod(D));V<-A%*%crossprod(D,D*(f$residuals/(1-h))^2)%*%A;b<-sum(v*f$coefficients);se<-sqrt(max(0,drop(t(v)%*%V%*%v)));df<-nrow(D)-ncol(D);cc<-qt(.975,df);c(beta=b,se=se,low=b-cc*se,high=b+cc*se,p=if(se>0)2*pt(-abs(b/se),df) else NA_real_)}
rr<-list(); ll<-list(); di<-list();ctrl<-which(mm$injury=="Control");hh<-rowSums(qr.Q(qr(D))^2)
write_csv(data.frame(gsm=mm$geo_accession,injury=mm$injury,age=mm$age_years,leverage=hh,flag=hh>2*ncol(D)/nrow(D)),"04_drivers/DESIGN_LEVERAGE.csv")
for(k in names(scores)){
 y<-scores[[k]];for(type in c("control","trauma","interaction")){r<-hc3(y,D,contr(D,type));rr[[length(rr)+1L]]<-data.frame(feature=k,contrast=type,n=nrow(D),n_genes=length(membership[[k]]),genes=paste(membership[[k]],collapse=";"),as.list(r))}
 f<-lm.fit(D,y); mse<-sum(f$residuals^2)/(nrow(D)-ncol(D)); cook<-f$residuals^2/(ncol(D)*mse)*hh/(1-hh)^2;di[[length(di)+1L]]<-data.frame(feature=k,gsm=mm$geo_accession,injury=mm$injury,age=mm$age_years,leverage=hh,cooks=cook,flag=cook>4/nrow(D))
 for(i in sort(unique(c(ctrl,which(hh>2*ncol(D)/nrow(D)|cook>4/nrow(D)))))){d<-D[-i,,drop=FALSE];r<-hc3(y[-i],d,contr(D,"interaction"));ll[[length(ll)+1L]]<-data.frame(feature=k,excluded_gsm=mm$geo_accession[i],excluded_injury=mm$injury[i],as.list(r))}
}
rr<-do.call(rbind,rr);rr$family<-sub("::.*$","",rr$feature);rr$q<-NA_real_;for(f in unique(rr$family))for(cn in unique(rr$contrast)){i<-which(rr$family==f&rr$contrast==cn);rr$q[i]<-p.adjust(rr$p[i],"BH",n=if(f=="MODULE")6 else length(i))};write_csv(rr,"04_drivers/FOCUS_HC3_GROUP_SLOPES.csv")
ll<-do.call(rbind,ll);write_csv(ll,"04_drivers/FOCUS_CONTROL_AND_INFLUENTIAL_LOO.csv");write_csv(do.call(rbind,di),"04_drivers/FOCUS_COOKS_DISTANCE.csv")
sm<-do.call(rbind,lapply(split(ll,ll$feature),function(z){a<-rr$beta[rr$feature==z$feature&rr$contrast=="interaction"];ok<-is.finite(z$beta);data.frame(feature=z$feature[1],n_deletions=nrow(z),n_estimable=sum(ok),min_beta=if(any(ok))min(z$beta[ok])else NA,max_beta=if(any(ok))max(z$beta[ok])else NA,sign_retention=if(any(ok))mean(sign(z$beta[ok])==sign(a))else NA)}));write_csv(sm,"04_drivers/FOCUS_LOO_SUMMARY.csv")
# Compact shared-gene bulk expression cache for the cell branch. No whole transcriptome cached.
B<-Xall[intersect(panel$gene_symbol,rownames(Xall)),tr,drop=FALSE];bm<-droplevels(m[tr,]);bm$age10<-(bm$age_years-mean(bm$age_years))/10
required<-c("03_pathways/ALL_INTERACTION_ROBUSTNESS.csv","04_drivers/FOCUS_LOO_SUMMARY.csv","04_drivers/FOCUS_HC3_GROUP_SLOPES.csv","02_genes/primary_SLOPES.csv")
obj<-list(version="1.0",signature=signature,required=required,bulk=B,meta=bm,panel=panel);saveRDS(obj,paste0(cache,".part"));if(file.exists(cache))unlink(cache);need(file.rename(paste0(cache,".part"),cache),"Bulk checkpoint rename failed")
# Visual QC only: no figure heading, PDF/PNG/TIFF publication-resolution exports.
tryCatch({
  draw<-function(){v<-readf(file.path(OUT,"03_pathways","MODEL_HIT_COUNTS.csv"));par(mar=c(5,11,1,2));barplot(rev(v$n_q05),names.arg=rev(v$model),horiz=TRUE,las=1,col="#477D8D",border=NA,xlab="Pathways with BH q < 0.05",cex.names=.9)}
  for(ext in c("pdf","png","tiff")){f<-file.path(OUT,"08_figures",paste0("01_interaction_pathway_robustness.",ext));if(ext=="pdf")pdf(f,width=9,height=5)else if(ext=="png")png(f,width=9,height=5,units="in",res=300)else tiff(f,width=9,height=5,units="in",res=600,compression="lzw");tryCatch(draw(),finally=dev.off())}
},error=function(e)logg("Optional figure error: ",conditionMessage(e)))
logg("Bulk interaction branch complete; checkpoint saved.");obj
}
# -----------------------------------------------------------------------------
# Cell branch: direct barcode recovery only after independent library identity.
# CellRanger aggr files combine the patient's timepoints AND matched control.
# No suffix-to-time assignment by ordering, no reuse of unverified 4h labels.
# -----------------------------------------------------------------------------
cell_branch <- function(bulk){
 panel<-readf(file.path(PREV1,"05_modules","00_FROZEN59_VALIDATED_MAP.csv"));mods<-split(panel$gene_symbol,panel$module)
 need(nrow(panel)==59L&&!anyDuplicated(panel$gene_symbol)&&identical(as.integer(lengths(mods)),c(10L,7L,2L,2L,24L,14L)),"Frozen panel invalid")
 don<-readf(file.path(PREV,"01_GSE162806","01_preflight","01_CONFIRMED_DONOR_AGE_MAP_USED.csv"));need(nrow(don)==10L&&!anyDuplicated(don$donor_id)&&all(is.finite(don$age_years)),"Donor age crosswalk invalid")
 ddir<-file.path(R6,"GSE162806"); meta_dir<-file.path(ddir,"Result4_GSE162806_trauma_single_cell")
 ff<-list.files(ROOT,recursive=TRUE,full.names=TRUE);ff<-ff[!startsWith(ff,OUT)]
 # Search exact GEO filenames and exact uncompressed equivalents, not arbitrary matrices.
 candidates<-lapply(don$donor_id,function(id){n<-paste0("GSE162806_",id,"_aggr.txt");ff[basename(ff)%in%c(n,paste0(n,".gz"))]});names(candidates)<-don$donor_id
 manifest<-do.call(rbind,lapply(don$donor_id,function(id){v<-candidates[[id]];if(!length(v))v<-NA_character_;data.frame(donor_id=id,path=v,bytes=ifelse(is.na(v),NA_real_,file.info(v)$size),url=paste0("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE162nnn/GSE162806/suppl/GSE162806_",id,"_aggr.txt.gz"))}));write_csv(manifest,"06_celltype/01_RAW_MATRIX_LOCATOR.csv")
 # Public GEO SOFT audit, preserve all sample descriptions and characteristics.
 soft<-file.path(ddir,"GSE162806_family.soft.gz"); geo<-data.frame(gsm=character(),title=character(),metadata=character());
 if(file.exists(soft)){con<-gzfile(soft,"rt");txt<-readLines(con,warn=FALSE);close(con);starts<-grep("^\\^SAMPLE = GSM",txt);if(length(starts)){ends<-c(starts[-1]-1L,length(txt));geo<-do.call(rbind,lapply(seq_along(starts),function(i){s<-txt[starts[i]:ends[i]];data.frame(gsm=sub("^\\^SAMPLE = ","",s[1]),title=paste(sub("^!Sample_title = ","",grep("^!Sample_title = ",s,value=TRUE)),collapse=";"),metadata=paste(grep("^!Sample_(characteristics_ch1|description|supplementary_file|source_name_ch1) = ",s,value=TRUE),collapse=" | "))}))}}
 write_csv(geo,"06_celltype/02_PUBLIC_GEO_SAMPLE_METADATA.csv")
 # Metadata and matrix header diagnostics. No inference from suffix frequency.
 clean_tokens<-function(x)sub('^"(.*)"$','\\1',trimws(x))
 getheader<-function(f){con<-if(grepl("\\.gz$",f))gzfile(f,"rt")else file(f,"rt");on.exit(close(con));a<-readLines(con,n=2L,warn=FALSE);need(length(a)==2L,"Missing matrix header/data row");sep<-if(grepl("\t",a[1]))"\t"else if(grepl(",",a[1]))","else " ";tok<-function(x)if(sep==" ")strsplit(trimws(x),"[[:space:]]+")[[1]]else strsplit(paste0(x,sep,"__END__"),sep,fixed=TRUE)[[1]][-length(strsplit(paste0(x,sep,"__END__"),sep,fixed=TRUE)[[1]])]; h<-clean_tokens(tok(a[1]));b<-tok(a[2]);if(length(b)==length(h)+1L)bc<-h else if(length(b)==length(h))bc<-h[-1L] else stop("Matrix header length differs from first data row");need(length(bc)>0&&!anyDuplicated(bc)&&all(nzchar(bc)),"Invalid cell barcode header");list(bc=bc,sep=sep)}
 suffix<-function(x)ifelse(grepl("-[0-9]+$",x),sub("^.*-([0-9]+)$","\\1",x),NA_character_)
 hdrs<-list();mds<-list(); aud<-list(); sx<-list(); raw_paths<-character();
 for(id in don$donor_id){
  mf<-file.path(meta_dir,paste0("cell_metadata_scores_",id,".csv"));v<-candidates[[id]]
  # Identical duplicate files may be resolved by hash; differing copies block.
  if(length(v)>1L){hs<-unname(tools::md5sum(v));if(length(unique(hs))==1L)v<-v[1L]}
  if(file.exists(mf)){md<-readf(mf);mds[[id]]<-md;write_csv(data.frame(column=names(md),example=vapply(md,function(z)paste(head(as.character(z),3),collapse=" | "),character(1))),paste0("06_celltype/SCHEMA_",id,".csv"))}else md<-NULL
  if(length(v)==1L){h<-tryCatch(getheader(v),error=function(e){logg("Header failure ",id,": ",conditionMessage(e));NULL});if(!is.null(h)){hdrs[[id]]<-h;raw_paths[id]<-v;t<-as.data.frame(table(suffix(h$bc),useNA="ifany"),stringsAsFactors=FALSE);names(t)<-c("barcode_suffix","n_matrix_cells");t$donor_id<-id;sx[[id]]<-t}}
  aud[[id]]<-data.frame(donor_id=id,n_raw_candidates=length(candidates[[id]]),header_ok=!is.null(hdrs[[id]]),metadata_exists=!is.null(md),n_metadata=if(is.null(md))NA_integer_ else nrow(md),n_matrix_cells=if(is.null(hdrs[[id]]))NA_integer_ else length(hdrs[[id]]$bc),metadata_path=mf)
 }
 write_csv(do.call(rbind,aud),"06_celltype/03_HEADER_METADATA_AUDIT.csv")
 if(length(sx))write_csv(do.call(rbind,sx),"06_celltype/04_BARCODE_SUFFIX_COUNTS_UNASSIGNED.csv")
 # Explicit independently verified public library mapping; never auto-fill.
 # Each row maps a donor's aggr suffix to a GEO GSM with documented provenance.
 CW<-file.path(ROOT,"Stage6_6_3_2_2_GSE162806_verified_library_crosswalk.csv")
 template<-data.frame(donor_id=character(),barcode_suffix=character(),gsm=character(),timepoint=character(),condition=character(),source_url=character(),verification_note=character())
 write_csv(template,"06_celltype/05_LIBRARY_CROSSWALK_TEMPLATE.csv")
 if(!file.exists(CW)){return(if(length(hdrs)!=10L)"BLOCKED_RAW_MATRICES_AND_LIBRARY_CROSSWALK" else "BLOCKED_NO_VERIFIED_LIBRARY_CROSSWALK")}
 cw<-readf(CW);need(all(names(template)%in%names(cw))&&nrow(cw)>0,"Crosswalk empty or schema invalid")
 for(n in names(template))cw[[n]]<-clean(cw[[n]])
 need(all(!is.na(cw$source_url)&grepl("^https?://",cw$source_url)&!is.na(cw$verification_note)&nzchar(cw$verification_note)),"Mapping must have public evidence and verification notes")
 need(all(cw$donor_id%in%don$donor_id)&&all(cw$timepoint%in%c("Control","4h","24h","72h"))&&all(cw$condition%in%c("Trauma","Control"))&&all((cw$timepoint=="Control")== (cw$condition=="Control")),"Invalid timepoint/condition")
 need(!anyDuplicated(cw[c("donor_id","barcode_suffix")])&&!anyDuplicated(cw$gsm)&&all(grepl("^GSM[0-9]+$",cw$gsm)),"Duplicate or invalid library mapping")
 need(nrow(geo)>0&&all(cw$gsm%in%geo$gsm),"Public GEO sample metadata missing or mapping has unknown GSM")
 # Validate title's donor and timepoint against local GEO; user-provided source must document suffix itself.
 gg<-geo[match(cw$gsm,geo$gsm),];title<-tolower(gg$title)
 tp<-ifelse(grepl("ctrl|control|healthy",title),"Control",ifelse(grepl("72\\s*(h|hr)|72h",title),"72h",ifelse(grepl("24\\s*(h|hr)|24h",title),"24h",ifelse(grepl("(^|[^0-9])4\\s*(h|hr)|<4h",title),"4h",NA_character_))))
 # If metadata titles do not encode time, stop and review the exported GEO metadata.
 need(all(!is.na(tp)&tp==cw$timepoint)&&all(mapply(function(t,id)grepl(tolower(id),t,fixed=TRUE),title,cw$donor_id)),"GSM title does not independently match crosswalk donor/timepoint; inspect public GEO metadata")
 write_csv(cbind(cw,geo_title=gg$title),"06_celltype/06_LIBRARY_CROSSWALK_USED.csv")
 if(length(hdrs)!=10L||length(mds)!=10L)return("BLOCKED_RAW_MATRIX_OR_METADATA_MISSING")
 # Stream count matrix by gene; sum full-transcriptome library denominator and only 59 numerators.
 # No dense full matrix, no clustering or reannotation. Original cell annotations are transferred by exact full barcode.
 recover<-function(id){
  md<-mds[[id]];h<-hdrs[[id]];bc<-h$bc; path<-raw_paths[[id]]; ss<-suffix(bc);cc<-cw[cw$donor_id==id,];ii<-match(ss,cc$barcode_suffix)
  need(!anyNA(ii)&&sum(cc$timepoint=="4h")==1L,"Not all matrix barcode libraries mapped, or 4h library not unique")
  need("celltype_broad"%in%names(md)&&"subject_id"%in%names(md),"Existing annotation lacks cell type or subject")
  need(all(clean(md$subject_id)==id),"Metadata subject mismatch")
  cols<-intersect(c("barcode","cell_barcode","cell_id","cell","cell_name","cell_label","Cell","Barcode","rownames","X",""),names(md));matches<-lapply(cols,function(n){v<-clean(md[[n]]);if(!anyDuplicated(v)&&all(v%in%bc))v else NULL});valid<-which(!vapply(matches,is.null,logical(1)));need(length(valid)>0,"No exact full-barcode match in metadata; do not strip barcode suffix or guess")
  if(length(valid)>1L)need(all(vapply(matches[valid],function(v)identical(v,matches[[valid[1]]]),logical(1))),"Ambiguous metadata barcode fields")
  mbar<-matches[[valid[1]]]; mi<-match(mbar,bc); lib<-cc$timepoint[ii[mi]];ct<-clean(md$celltype_broad)
  write_csv(as.data.frame(table(prior_timepoint=if("timepoint"%in%names(md))md$timepoint else rep("UNAVAILABLE",nrow(md)),verified_library_timepoint=lib,celltype=ct,useNA="ifany")),paste0("06_celltype/ANNOTATION_TIMEPOINT_AUDIT_",id,".csv"))
  keep<-lib=="4h" & !is.na(ct)&nzchar(ct);need(any(keep),"No exact annotated 4h cells")
  sel<-mi[keep];ct<-ct[keep]; types<-sort(unique(ct)); ncell<-as.numeric(table(factor(ct,levels=types))); grp<-match(ct,types);n<-length(bc)
  mf<-file.path(meta_dir,paste0("cell_metadata_scores_",id,".csv"));sig<-unname(tools::md5sum(c(path,mf,CW,soft,file.path(PREV1,"05_modules","00_FROZEN59_VALIDATED_MAP.csv"))))
  cp<-file.path(OUT,"06_celltype","checkpoints",paste0(id,".rds"));if(file.exists(cp)){obj<-readRDS(cp);if(identical(obj$sig,sig)){logg("Cell checkpoint reused: ",id);return(obj$data)}}
  con<-if(grepl("\\.gz$",path))gzfile(path,"rt")else file(path,"rt");on.exit(close(con));invisible(readLines(con,n=1L)); totals<-numeric(length(types)); A<-matrix(0,59,length(types),dimnames=list(panel$gene_symbol,types));seen<-character(); nrows<-0L
  repeat{lines<-withCallingHandlers(readLines(con,n=64L,warn=FALSE),warning=function(w)stop(conditionMessage(w)));if(!length(lines))break
    for(line in lines){v<-if(h$sep==" ")strsplit(trimws(line),"[[:space:]]+")[[1]]else strsplit(line,h$sep,fixed=TRUE)[[1]];need(length(v)==n+1L,"Unexpected matrix row length");g<-toupper(clean_tokens(v[1]));vals<-num(v[sel+1L]);need(all(is.finite(vals)&vals>=0&abs(vals-round(vals))<1e-7),"Deposited values are not nonnegative integer counts for selected cells");s<-as.numeric(rowsum(matrix(vals,ncol=1L),grp,reorder=TRUE));totals<-totals+s;nrows<-nrows+1L;if(g%in%panel$gene_symbol){need(!g%in%seen,"Duplicate frozen gene symbol in count matrix; mapping ambiguous");seen<-c(seen,g);A[g,]<-s}}
  }
  need(nrows>=10000L&&all(totals>0)&&length(seen)>0,"Incomplete matrix or no frozen genes")
  out<-do.call(rbind,lapply(seq_along(types),function(i)data.frame(donor_id=id,celltype=types[i],gene_symbol=panel$gene_symbol,timepoint="4h",condition="Trauma",n_cells=ncell[i],library_total=totals[i],gene_present=panel$gene_symbol%in%seen,gene_count=ifelse(panel$gene_symbol%in%seen,A[,i],NA),log_expression=ifelse(panel$gene_symbol%in%seen,log2(1+1e6*A[,i]/totals[i]),NA),expression_scale="log2(1+CPM) from deposited aggr UMI counts",source_object=path)))
  saveRDS(list(sig=sig,data=out),paste0(cp,".part"));if(file.exists(cp))unlink(cp);need(file.rename(paste0(cp,".part"),cp),"Cell checkpoint rename failed");logg("Targeted extraction complete: ",id,"; 4h annotated cells=",sum(keep),"; measured genes=",length(seen));out
 }
 dat<-list();stat<-list();for(id in don$donor_id){a<-tryCatch(recover(id),error=function(e){logg("Cell recovery blocked ",id,": ",conditionMessage(e));structure(list(message=conditionMessage(e)),class="recovery_error")});if(inherits(a,"recovery_error"))stat[[id]]<-data.frame(donor_id=id,status="BLOCKED",detail=a$message)else{dat[[id]]<-a;stat[[id]]<-data.frame(donor_id=id,status="RECOVERED",detail="Verified library mapping and exact cell barcode")}}
 write_csv(do.call(rbind,stat),"06_celltype/07_DONOR_RECOVERY_STATUS.csv");if(length(dat))write_csv(do.call(rbind,dat),"06_celltype/08_TARGETED_COUNT_AND_LOGCPM.csv");if(length(dat)!=10L)return("PARTIAL_RECOVERY_NO_INFERENCE")
 z<-do.call(rbind,dat);cts<-sort(unique(z$celltype));need(length(cts)==7L,"Unexpected broad cell type count; review annotations")
 assoc<-function(age,y){if(length(age)<6||!is.finite(sd(y))||sd(y)==0||sd(age)==0)return(c(rho=NA_real_,p=NA_real_,loo=NA_real_));r<-cor(age,y,method="spearman");a<-rank(age);b<-rank(y);p<-replicate(9999L,cor(a,sample(b)));l<-sapply(seq_along(age),function(i)suppressWarnings(cor(age[-i],y[-i],method="spearman")));c(rho=r,p=(1+sum(abs(p)>=abs(r)-1e-12))/10000,loo=mean(sign(l)==sign(r),na.rm=TRUE))}
 result<-list(); gene_result<-list();score_out<-list(); cross<-list();
 for(th in c(20L,50L))for(ct in cts){
  zz<-z[z$celltype==ct&z$n_cells>=th,];ds<-sort(unique(zz$donor_id));dd<-don[match(ds,don$donor_id),];y<-matrix(NA_real_,59,length(ds),dimnames=list(panel$gene_symbol,ds));if(nrow(zz))y[cbind(match(zz$gene_symbol,panel$gene_symbol),match(zz$donor_id,ds))]<-zz$log_expression
  ok<-rowSums(!is.finite(y))==0;if(length(ds)>=2)ok<-ok&is.finite(apply(y,1,sd))&apply(y,1,sd)>0 else ok[]<-FALSE
  eligible_n<-length(ds)>=6&&sum(dd$age_years<55)>=2&&sum(dd$age_years>=55)>=2
  for(g in panel$gene_symbol){a<-if(eligible_n&&ok[match(g,panel$gene_symbol)])assoc(dd$age_years,y[g,])else c(rho=NA,p=NA,loo=NA);gene_result[[length(gene_result)+1L]]<-data.frame(threshold=th,celltype=ct,gene_symbol=g,n_donors=length(ds),as.list(a))}
  for(k in names(mods)){
   g<-intersect(mods[[k]],rownames(y)[ok]);eligible<-eligible_n&&length(g)>=3L&&length(g)/length(mods[[k]])>=.5;a<-am<-ax<-c(rho=NA,p=NA,loo=NA)
   if(eligible){v<-colMeans(t(scale(t(y[g,,drop=FALSE]))));a<-assoc(dd$age_years,v);ii<-which(tolower(dd$sex)=="male");am<-assoc(dd$age_years[ii],v[ii]);ii<-which(dd$donor_id!="MM3040");ax<-assoc(dd$age_years[ii],v[ii]);score_out[[length(score_out)+1L]]<-data.frame(threshold=th,celltype=ct,module=k,donor_id=ds,age=dd$age_years,score=v)}
   result[[length(result)+1L]]<-data.frame(threshold=th,celltype=ct,module=k,n_donors=length(ds),n_genes=length(g),genes=paste(g,collapse=";"),eligible=eligible,rho=a[1],P=a[2],loo_sign=a[3],male_rho=am[1],male_P=am[2],exclude_MM3040_rho=ax[1],exclude_MM3040_P=ax[2])
   # Compare precisely the same genes in both cohorts, recomputing both scores.
   if(!is.null(bulk)&&eligible){B<-bulk$bulk;common<-intersect(g,rownames(B));if(length(common))common<-common[apply(B[common,,drop=FALSE],1,sd)>0];if(length(common)>=3&&length(common)/length(mods[[k]])>=.5){v<-colMeans(t(scale(t(y[common,,drop=FALSE]))));w<-colMeans(t(scale(t(B[common,,drop=FALSE]))));d<-bulk$meta;fit<-lm(w~age10+sex+group_code,data=d);rho<-cor(dd$age_years,v,method="spearman");be<-unname(coef(fit)["age10"]);cross[[length(cross)+1L]]<-data.frame(threshold=th,celltype=ct,module=k,genes=paste(common,collapse=";"),n_genes=length(common),cell_n=length(ds),bulk_n=nrow(d),cell_rho=rho,bulk_beta=be,direction_match=sign(rho)==sign(be),status="DESCRIPTIVE_NOT_REPLICATION")}}
  }
 }
 a<-do.call(rbind,result);a$q<-ave(a$P,a$threshold,FUN=function(v)p.adjust(v,"BH",n=42L));write_csv(a,"06_celltype/09_MODULE_AGE_ASSOCIATIONS.csv");b<-do.call(rbind,gene_result);b$q<-ave(b$p,b$threshold,FUN=function(v)p.adjust(v,"BH",n=59L*7L));write_csv(b,"06_celltype/10_GENE_AGE_ASSOCIATIONS.csv");if(length(score_out))write_csv(do.call(rbind,score_out),"06_celltype/11_DONOR_SCORES.csv");if(length(cross))write_csv(do.call(rbind,cross),"07_integration/EXACT_SHARED_GENE_DIRECTION.csv")
 "COMPLETE_EXPLORATORY_4H_ONLY"
}
# Branches are independent: keep bulk outputs if cell inputs are unavailable.
bulk<-tryCatch(bulk_branch(),error=function(e){logg("BULK BLOCKED: ",conditionMessage(e));NULL})
cell_status<-tryCatch(cell_branch(bulk),error=function(e){logg("CELL BLOCKED: ",conditionMessage(e));paste0("BLOCKED: ",conditionMessage(e))})
write_csv(data.frame(branch=c("GSE11375_interaction","GSE162806_targeted_recovery"),status=c(if(is.null(bulk))"BLOCKED_OR_INCOMPLETE"else "COMPLETE",cell_status)),"07_integration/STAGE_STATUS.csv")
writeLines(c("GSE11375: observational interaction, no causal age modification claim; limited controls and missing clinical/cell composition covariates.","Competitive CAMERA and score-based HC3 answer different questions. Focused follow-up is not independent discovery.","GSE162806: aggr combines serial trauma and healthy-control libraries; prior 4h labels are unverified until independently mapped. Never infer time from suffix order.","NAD transcripts and normalized counts do not measure NAD concentration, enzyme activity or flux.","Shared-gene direction comparison is descriptive, not an independent validation of an identical biological compartment."),file.path(OUT,"07_integration","INTERPRETATION_LIMITS.txt"))
capture.output(sessionInfo(),file=file.path(OUT,"00_logs","SESSION_INFO.txt"));logg("Stage 6.6.3.2.2 finished; bulk=",if(is.null(bulk))"BLOCKED"else "COMPLETE","; cell=",cell_status)
