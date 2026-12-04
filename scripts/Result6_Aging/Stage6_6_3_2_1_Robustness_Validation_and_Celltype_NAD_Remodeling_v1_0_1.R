# Stage 6.6.3.2.1 v1.0.1 | correction + robustness + conditional cell-type NAD projection
# No GEO downloads, no H5AD/Seurat reading. Previous output remains unchanged.
options(stringsAsFactors=FALSE, scipen=999)
set.seed(20261125)
ROOT <- Sys.getenv("AD8_ROOT", "@AD8_ROOT@")
R6 <- file.path(ROOT,"Result6_Aging_Associated_Modulation")
PREV <- file.path(R6,"Stage6_6_3_2_Age_Associated_Celltype_and_Immunometabolic_Module_Analysis_v1_0")
OUT <- file.path(R6,"Stage6_6_3_2_1_Robustness_Validation_and_Celltype_NAD_Remodeling_v1_0_1")
for(d in c("00_logs","01_identity","02_genes","03_pathways","04_drivers","05_modules","06_celltype","07_integration","08_figures","09_cache")) dir.create(file.path(OUT,d),recursive=TRUE,showWarnings=FALSE)
LOG <- file.path(OUT,"00_logs","RUN_LOG.txt")
logg <- function(...) { z<-paste(format(Sys.time(),"%Y-%m-%d %H:%M:%S"),paste0(...,collapse=""),sep=" | "); message(z); cat(z,"\n",file=LOG,append=TRUE) }
fail <- function(...) {logg("ERROR: ",...);stop(paste0(...,collapse=""),call.=FALSE)}
write_csv <- function(x,rel) utils::write.csv(x,file.path(OUT,rel),row.names=FALSE,na="",fileEncoding="UTF-8")
readf <- function(f) {if(!file.exists(f)) fail("Missing: ",f); read.csv(f,check.names=FALSE,fileEncoding="UTF-8-BOM")}
need <- function(x,msg) if(!isTRUE(x)) fail(msg)
clean <- function(x) trimws(as.character(x))
num <- function(x) suppressWarnings(as.numeric(as.character(x)))
logg("Stage 6.6.3.2.1 v1.0.1 started. Old GSE11375 inference superseded by cohort identity correction.")
for(pkg in c("limma","statmod")) if(!requireNamespace(pkg,quietly=TRUE)) fail("Missing package: ",pkg)
META <- file.path(R6,"Stage6_6_3_1_2_AgeField_Correction_and_DonorMapping_Audit_v1_0","02_GSE11375","01_GSE11375_SAMPLE_LEVEL_AGE_RECONSTRUCTION.csv")
MATRIX <- file.path(R6,"GSE11375","GSE11375_series_matrix.txt.gz")
GPL <- file.path(R6,"GSE11375","GPL570-55999.txt")
MAP <- file.path(ROOT,"Stage5_4_CellType_CrossDisease_Convergence_v1_0","00_frozen_inputs","Result4_59Gene_Module_Map.csv")
OLDPATH <- file.path(PREV,"02_GSE11375","03_global_pathway_screen","02_GLOBAL_HALLMARK_REACTOME_GOBP_CAMERA_RESULTS.csv")
OLDGENE <- file.path(PREV,"02_GSE11375","02_gene_age_association","01_GENOME_WIDE_AGE_ASSOCIATIONS_ADJUSTED.csv")
DONOR <- file.path(PREV,"01_GSE162806","01_preflight","01_CONFIRMED_DONOR_AGE_MAP_USED.csv")
msfiles <- file.path(PREV,"00_cache",paste0("MSigDB_",c("Hallmark","Reactome","GO_BP"),".rds"))
inputs <- c(META,MATRIX,GPL,MAP,OLDPATH,OLDGENE,DONOR,msfiles)
need(all(file.exists(inputs)),paste("Missing frozen inputs:",paste(inputs[!file.exists(inputs)],collapse=" | ")))
write_csv(data.frame(path=inputs,bytes=file.info(inputs)$size,md5=unname(tools::md5sum(inputs))),"00_logs/INPUT_MANIFEST.csv")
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
ref_path <- file.path(PREV,"02_GSE11375","04_frozen59_module_projection","01_FROZEN59_GENE_COVERAGE.csv")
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
runfit<-function(Y,D,coef,tag){need(qr(D)$rank==ncol(D) && nrow(D)==ncol(Y),paste("Rank/design failure",tag)); f<-limma::eBayes(limma::lmFit(Y,D),trend=TRUE,robust=TRUE); tab<-limma::topTable(f,coef=coef,number=Inf,sort.by="none"); tab$gene_symbol<-rownames(tab);write_csv(tab,paste0("02_genes/",tag,".csv"));tab}
camfun<-function(Y,D,coef,cor,tag){v<-as.numeric(colnames(D)==coef); z<-limma::camera(Y,idx,design=D,contrast=v,inter.gene.cor=cor,allow.neg.cor=FALSE,sort=FALSE); z$pathway_id<-rownames(z);z$q<-p.adjust(z$PValue,"BH",n=length(idx));z$model<-tag; write_csv(z,paste0("03_pathways/",tag,".csv"));z}
D<-model.matrix(~age10+sex+group_code,tm); X<-Xall[,tr,drop=FALSE]
base<-runfit(X,D,"age10","corrected_primary"); oldg<-readf(OLDGENE); jg<-match(base$gene_symbol,oldg$gene_symbol); write_csv(data.frame(gene_symbol=base$gene_symbol,corrected_logFC=base$logFC,corrected_P=base$P.Value,corrected_q=base$adj.P.Val,old_invalid_logFC=oldg$logFC[jg],old_invalid_P=oldg$P.Value[jg],old_invalid_q=oldg$adj.P.Val[jg]),"02_genes/CORRECTED_VS_OLD_INVALID_GENE_EFFECTS.csv"); P<-list(); P$corrected_primary<-camfun(X,D,"age10",.01,"corrected_primary")
logg("Corrected primary model complete; starting correlation and probe sensitivities.")
P$fixed_005<-camfun(X,D,"age10",.05,"fixed_005")
P$estimated_cor<-camfun(X,D,"age10",NA_real_,"estimated_cor")
# Rank-based competitive gene-set test, same family, not independent replication.
rr<-base$t[match(rownames(X),base$gene_symbol)]; need(all(is.finite(rr)),"Nonfinite moderated t statistics")
z<-limma::cameraPR(rr,idx,use.ranks=TRUE,inter.gene.cor=.01,sort=FALSE);z$pathway_id<-rownames(z);z$q<-p.adjust(z$PValue,"BH",n=length(idx));z$model<-"rank_cameraPR";write_csv(z,"03_pathways/rank_cameraPR.csv");P$rank_cameraPR<-z
alt<-runfit(Xmean[,tr,drop=FALSE],D,"age10","mean_probe");P$mean_probe<-camfun(Xmean[,tr,drop=FALSE],D,"age10",.01,"mean_probe")
Da<-model.matrix(~age10,tm); aa<-runfit(X,Da,"age10","age_only");P$age_only<-camfun(X,Da,"age10",.01,"age_only")
mi<-which(tm$sex=="male"); DM<-model.matrix(~age10+group_code,droplevels(tm[mi,])); ma<-runfit(X[,mi,drop=FALSE],DM,"age10","male_only");P$male_only<-camfun(X[,mi,drop=FALSE],DM,"age10",.01,"male_only")
# Explicit age-by-injury interaction in overlapping observed age range only.
m$age10<-(m$age_years-mean(m$age_years))/10
lo<-max(tapply(m$age_years,m$injury,min));hi<-min(tapply(m$age_years,m$injury,max)); jj<-which(m$age_years>=lo&m$age_years<=hi); mm<-droplevels(m[jj,]);DI<-model.matrix(~age10*injury+sex+group_code,mm); ci<-"age10:injuryTrauma"
interaction_fit<-runfit(Xall[,jj,drop=FALSE],DI,ci,"age_by_injury_overlap");P$age_by_injury_overlap<-camfun(Xall[,jj,drop=FALSE],DI,ci,.01,"age_by_injury_overlap")
write_csv(data.frame(age_min=lo,age_max=hi,n_trauma=sum(mm$injury=="Trauma"),n_control=sum(mm$injury=="Control")),"01_identity/05_INTERACTION_OVERLAP.csv")
# All 6455 pathways, comparison with invalidated result explicitly labelled.
wide<-data.frame(pathway_id=oldp$pathway_id,old_invalid_q=oldp$q_BH_global,old_invalid_direction=oldp$Direction)
for(k in names(P)){v<-P[[k]];j<-match(wide$pathway_id,v$pathway_id);wide[[paste0(k,"_q")]]<-v$q[j];wide[[paste0(k,"_direction")]]<-v$Direction[j]}
wide$corrected_primary_hit<-wide$corrected_primary_q<.05
wide$robust_same_direction<-with(wide,corrected_primary_hit & estimated_cor_q<.05 & mean_probe_q<.05 & estimated_cor_direction==corrected_primary_direction & mean_probe_direction==corrected_primary_direction)
write_csv(wide,"03_pathways/ALL_PATHWAYS_ROBUSTNESS_AND_OLD_INVALID_COMPARISON.csv")
write_csv(do.call(rbind,lapply(names(P),function(k)data.frame(model=k,n_test=nrow(P[[k]]),n_q05=sum(P[[k]]$q<.05,na.rm=TRUE)))),"03_pathways/MODEL_HIT_COUNTS.csv")
# Focus pathways defined by archived hits and biological families, not new significance.
focus<-unique(c(oldp$pathway_id[oldp$q_BH_global<.05],names(sets)[grepl("NAD.?BIOSYNTH|NAD.?METABOL|NICOTINAMIDE|KYNURENINE|NEUTROPHIL_DEGRANULATION|HALLMARK_OXIDATIVE_PHOSPHORYLATION|HALLMARK_GLYCOLYSIS",names(sets))],head(wide$pathway_id[order(wide$corrected_primary_q)],30L)))
focus<-intersect(focus,names(sets));write_csv(wide[match(focus,wide$pathway_id),],"04_drivers/FOCUS_PATHWAYS.csv")
if(length(focus)>1){pairs<-combn(focus,2); ov<-lapply(seq_len(ncol(pairs)),function(i){a<-sets[[pairs[1,i]]];b<-sets[[pairs[2,i]]];data.frame(a=pairs[1,i],b=pairs[2,i],n_shared=length(intersect(a,b)),jaccard=length(intersect(a,b))/length(union(a,b)))});write_csv(do.call(rbind,ov),"04_drivers/PATHWAY_JACCARD.csv")}
dr<-do.call(rbind,lapply(focus,function(k){v<-base[match(sets[[k]],base$gene_symbol),];v$pathway_id<-k;v$rank_abs_t<-rank(-abs(v$t),ties.method="min");v}));write_csv(dr,"04_drivers/FOCUS_GENE_EFFECTS_NOT_CAUSAL_DRIVERS.csv")
# Frozen modules: no reselection; same >=3-gene rule and >=50% coverage.
# panel and mods were validated before any expression-model fitting.


score_modules<-function(Y,model,meta,D,coef){
 res<-lapply(names(mods),function(k){g<-mods[[k]];use<-intersect(g,rownames(Y));if(length(use)) use<-use[apply(Y[use,,drop=FALSE],1,sd)>0];eligible<-length(use)>=3L&&length(use)/length(g)>=.5; h<-if(eligible) hc3_age_effect(colMeans(t(scale(t(Y[use,,drop=FALSE])))),D,coef) else data.frame(estimate=NA_real_,se_HC3=NA_real_,conf_low=NA_real_,conf_high=NA_real_,t_HC3=NA_real_,p_HC3=NA_real_,n=ncol(Y));data.frame(model=model,module=k,n_frozen=length(g),n_measured=length(use),genes=paste(use,collapse=";"),eligible=eligible,h) });z<-do.call(rbind,res);z$q<-p.adjust(z$p_HC3,"BH",n=6);z}
M<-rbind(score_modules(X,"corrected_primary",tm,D,"age10"),score_modules(Xmean[,tr,drop=FALSE],"mean_probe",tm,D,"age10"),score_modules(X[,mi,drop=FALSE],"male_only",tm[mi,],DM,"age10"),score_modules(Xall[,jj,drop=FALSE],"age_by_injury_overlap",mm,DI,ci))
write_csv(M,"05_modules/FROZEN_MODULE_HC3_ALL_MODELS.csv")
fg<-merge(panel,base,by="gene_symbol",all.x=TRUE,sort=FALSE);fg$q_frozen59<-p.adjust(fg$P.Value,"BH",n=59);write_csv(fg,"05_modules/FROZEN59_CORRECTED_GENE_RESULTS.csv")

# Audit plots; not final manuscript panels. No figure titles above panels.
fig <- function(stem, draw, w=9,h=5){
 for(ext in c("pdf","png","tiff")){
  path<-file.path(OUT,"08_figures",paste0(stem,".",ext));
  if(ext=="pdf") grDevices::pdf(path,width=w,height=h) else if(ext=="png") grDevices::png(path,width=w,height=h,units="in",res=300) else grDevices::tiff(path,width=w,height=h,units="in",res=600,compression="lzw")
  tryCatch(draw(),finally=grDevices::dev.off())
 }
}
fig("01_pathway_model_hit_counts",function(){vv<-vapply(P,function(z)sum(z$q<.05,na.rm=TRUE),numeric(1));par(mar=c(5,12,1,2));barplot(rev(vv),horiz=TRUE,las=1,col="#46778B",border=NA,xlab="Pathways with global BH q < 0.05",cex.names=.8)})
fig("02_corrected_primary_module_effects",function(){v<-M[M$model=="corrected_primary" & is.finite(M$estimate)&is.finite(M$conf_low)&is.finite(M$conf_high),];par(mar=c(5,15,1,2));if(!nrow(v)){plot.new();text(.5,.5,"No estimable modules");return(invisible(NULL))}; yy<-seq_len(nrow(v));plot(v$estimate,yy,xlim=range(c(0,v$conf_low,v$conf_high)),ylim=c(.5,nrow(v)+.5),yaxt="n",ylab="",xlab="Module score difference per 10 years (HC3 95% CI)",pch=19,col="#46778B");axis(2,at=yy,labels=v$module,las=1,cex.axis=.75);abline(v=0,lty=2,col="grey50");segments(v$conf_low,yy,v$conf_high,yy,col="#46778B",lwd=2)})

# Cache audit: never infer matrix identity from filename. Optional explicit standardized export.
logg("Bulk robustness complete; auditing local GSE162806 caches.")
allf<-list.files(ROOT,recursive=TRUE,full.names=TRUE); allf<-allf[!startsWith(allf,OUT)]; hit<-grepl("GSE162806|core.?myeloid|pseudobulk|MM300[1589]|MM301[256]|MM3020|MM3038|MM3040",allf,ignore.case=TRUE)&grepl("\\.(rds|rda|rdata|csv|tsv|h5ad|h5|mtx|gz|zip)$",allf,ignore.case=TRUE); ff<-allf[hit]; write_csv(data.frame(path=ff,bytes=file.info(ff)$size),"06_celltype/01_CACHE_INVENTORY.csv")
don<-readf(DONOR); need(nrow(don)==10L&&!anyDuplicated(don$donor_id),"Donor map invalid")
# Only a provenance-reviewed export with a single donor/celltype/gene row is accepted.
CF<-file.path(ROOT,"Stage6_6_3_2_1_GSE162806_verified_4h_expression.csv")
status<-"BLOCKED_NO_VERIFIED_EXPRESSION_EXPORT"; cross<-data.frame(status=status)
if(file.exists(CF) && nrow(readf(CF))>0L) {
 cdat<-readf(CF); req<-c("donor_id","celltype","gene_symbol","timepoint","condition","n_cells","log_expression","expression_scale","source_object")
 need(all(req %in% names(cdat)),"Verified expression export schema missing fields")
 cdat$gene_symbol<-toupper(clean(cdat$gene_symbol)); cdat$donor_id<-clean(cdat$donor_id);cdat$celltype<-clean(cdat$celltype);cdat$n_cells<-num(cdat$n_cells);cdat$log_expression<-num(cdat$log_expression)
 need(all(cdat$donor_id %in% don$donor_id) && all(cdat$timepoint=="4h") && all(tolower(cdat$condition)=="trauma") && all(is.finite(cdat$log_expression))&&all(is.finite(cdat$n_cells)&cdat$n_cells>=0)&&length(unique(cdat$expression_scale))==1L&&all(nzchar(cdat$source_object)),"Cell expression export identity/scale gate failed")
 need(!anyDuplicated(cdat[c("donor_id","celltype","gene_symbol")]),"Duplicate donor-celltype-gene rows")
 need(all(vapply(split(cdat$n_cells,interaction(cdat$donor_id,cdat$celltype,drop=TRUE)),function(v) length(unique(v))==1L,logical(1))),"Cell count inconsistent within donor-celltype")
 need(all(!is.na(cdat$celltype)&nzchar(cdat$celltype)) && all(!is.na(cdat$expression_scale)&nzchar(cdat$expression_scale)),"Missing cell type or expression scale")
 cdat<-cdat[cdat$gene_symbol %in% panel$gene_symbol,];need(nrow(cdat)>0,"No frozen genes in verified export")
 cts<-sort(unique(cdat$celltype)); out<-list(); sc<-list();
 assoc<-function(age,y){if(length(age)<6||sd(age)==0||sd(y)==0)return(c(rho=NA,p=NA,loo_fraction=NA));r<-cor(age,y,method="spearman");ar<-rank(age);yr<-rank(y);pp<-replicate(9999L,cor(ar,sample(yr)));loo<-sapply(seq_along(age),function(i) suppressWarnings(cor(age[-i],y[-i],method="spearman")));c(rho=r,p=(1+sum(abs(pp)>=abs(r)-1e-12))/10000,loo_fraction=mean(sign(loo)==sign(r),na.rm=TRUE))}
 for(th in c(20,50))for(ct in cts)for(k in names(mods)){
  # Same genes as bulk primary for direct comparison; full intended coverage reported.
  g<-intersect(mods[[k]],rownames(X)); if(length(g)) g<-g[apply(X[g,,drop=FALSE],1,sd)>0]; zz<-cdat[cdat$celltype==ct&cdat$n_cells>=th&cdat$gene_symbol %in% g,];
  ds<-sort(unique(zz$donor_id)); y<-matrix(NA_real_,length(g),length(ds),dimnames=list(g,ds));if(nrow(zz))y[cbind(match(zz$gene_symbol,g),match(zz$donor_id,ds))]<-zz$log_expression
  keep<-if(nrow(y)) colSums(!is.finite(y))==0 else rep(FALSE,ncol(y));y<-y[,keep,drop=FALSE];ds<-colnames(y);dd<-don[match(ds,don$donor_id),];
  elig<-length(g)>=3&&length(g)/length(mods[[k]])>=.5&&length(ds)>=6&&sum(dd$age_years<55)>=2&&sum(dd$age_years>=55)>=2&&all(is.finite(apply(y,1,sd)) & apply(y,1,sd)>0)
  r<-rm<-rx<-c(rho=NA,p=NA,loo_fraction=NA);if(elig){v<-colMeans(t(scale(t(y)))); r<-assoc(dd$age_years,v); im<-which(dd$sex=="male");rm<-assoc(dd$age_years[im],v[im]);ix<-which(dd$donor_id!="MM3040");rx<-assoc(dd$age_years[ix],v[ix]);sc[[length(sc)+1]]<-data.frame(threshold=th,celltype=ct,module=k,donor_id=ds,score=v,age=dd$age_years)}
  out[[length(out)+1]]<-data.frame(threshold=th,celltype=ct,module=k,n_donors=length(ds),n_genes=length(g),genes=paste(g,collapse=";"),eligible=elig,rho=r[1],P=r[2],loo_fraction=r[3],male_rho=rm[1],male_P=rm[2],exclude_MM3040_rho=rx[1],exclude_MM3040_P=rx[2])
 }
 z<-do.call(rbind,out);z$q<-ave(z$P,z$threshold,FUN=function(v)p.adjust(v,"BH",n=length(cts)*6));write_csv(z,"06_celltype/02_FROZEN_MATCHED_MODULE_ASSOCIATIONS.csv");if(length(sc))write_csv(do.call(rbind,sc),"06_celltype/03_DONOR_MODULE_SCORES.csv")
 cross<-merge(z,M[M$model=="corrected_primary",c("module","estimate","q","genes")],by="module",suffixes=c("_cell","_bulk"));cross$direction_match<-ifelse(cross$eligible&is.finite(cross$rho)&is.finite(cross$estimate)&cross$genes_cell==cross$genes_bulk,sign(cross$rho)==sign(cross$estimate),NA); status<-"EXPLORATORY_MATCHED_MODULES_ONLY"
}
write_csv(cross,"07_integration/MATCHED_MODULE_DIRECTION_LEDGER.csv")
writeLines(c(paste("GSE162806 status:",status),"No inferred donor IDs; no substitute score sets; no raw single-cell reprocessing.","Same-gene module comparison is descriptive; bulk and PBMC cell-type measures are not equivalent.","GSE11375 title-based corrected results supersede all earlier GSE11375 inference.","Age-by-injury interaction is observational; only ages in common support; no adjustment for unavailable injury severity or leukocyte fractions.","GSE11375 and other Glue Grant cohorts may overlap; not automatically independent from GSE36809.","No transcriptomic score measures NAD concentration, enzyme activity or flux."),file.path(OUT,"07_integration/STATUS.txt"))
if(file.exists(CF)) write_csv(data.frame(path=CF,md5=unname(tools::md5sum(CF))),"06_celltype/04_VERIFIED_EXPORT_HASH.csv")
capture.output(sessionInfo(),file=file.path(OUT,"00_logs","SESSION_INFO.txt")); logg("Stage 6.6.3.2.1 v1.0.1 completed. Cell-type branch status: ",status)
