###############################################################################
# Stage 5.4.2.2 — Donor-level CD38 Outlier Diagnostics,
# Expression Filtering Harmonization and BST1 Validation | v1.0
#
# Run at root: source("@AD8_ROOT@/Stage5_4_2_2_DonorOutlier_FilterHarmonization_BST1_v1_0.R",
#                     encoding = "UTF-8")
#
# FROZEN INPUT: Stage5_4_2_Independent_AD_Celltype_Validation_v1_0_5
# OPTIONAL COMPARATOR: Stage5_4_2_1_Robustness_Covariate_Sensitivity_v1_0
# No GEO download, no GSM parsing, no SEA-AD/Result4 re-fitting.
###############################################################################

options(stringsAsFactors = FALSE)
ROOT <- "@AD8_ROOT@"
IN0 <- file.path(ROOT,"Stage5_4_2_Independent_AD_Celltype_Validation_v1_0_5")
IN1 <- file.path(ROOT,"Stage5_4_2_1_Robustness_Covariate_Sensitivity_v1_0")
OUT <- file.path(ROOT,"Stage5_4_2_2_DonorOutlier_FilterHarmonization_BST1_v1_0")
DIR <- file.path(OUT,c("00_input_audit","01_donor_expression","02_filter_harmonization",
                       "03_fixed_filter_models","04_lodo","05_diagnostic_figures",
                       "06_reports","07_logs","08_checkpoints"))
names(DIR) <- c("audit","expression","filters","models","lodo","figures",
                 "report","logs","cache")
for (p in c(OUT, DIR)) dir.create(p,recursive=TRUE,showWarnings=FALSE)
LOG <- file.path(DIR["logs"],"STAGE5_4_2_2_EXECUTION_LOG.txt")
write_csv <- function(x,f) utils::write.csv(x,f,row.names=FALSE,na="")
logg <- function(...) {
  s <- paste(format(Sys.time(),"%Y-%m-%d %H:%M:%S"),paste0(...,collapse=""),sep=" | ")
  cat(s,"\n"); cat(s,"\n",file=LOG,append=TRUE)
}
stopg <- function(...) {logg("FATAL: ",...);stop(paste0(...,collapse=""),call.=FALSE)}
maybe_num <- function(x) suppressWarnings(as.numeric(as.character(x)))
read_csv <- function(f) utils::read.csv(f,check.names=FALSE,stringsAsFactors=FALSE)
if (!requireNamespace("edgeR",quietly=TRUE)) stopg("Required Bioconductor package edgeR is unavailable")
logg("Stage 5.4.2.2 v1.0 started; ROOT=",ROOT)
logg("No GEO downloads or raw-file parsing; reading frozen v1.0.5 RDS only")

# 1. Strict input validation. The source is the frozen, complete matrix (not 59 genes).
RDS_IN <- file.path(IN0,"01_processed","GSE125050_FULL_RAW_COUNTS_WITH_METADATA.rds")
MAP_IN <- file.path(IN0,"00_QC","05_FROZEN_59GENE_ENTREZ_MAPPING_AUDIT.csv")
PRIOR1 <- file.path(IN1,"02_covariate_sensitivity","02_ALL_SENSITIVITY_TARGET_EFFECTS.csv")
PRIOR_LODO <- file.path(IN1,"03_donor_influence","01_ENDOTHELIAL_LODO_ALL_59GENES.csv")
PRIOR_MARKER <- file.path(IN1,"05_cell_identity","02_ENDOTHELIAL_MARKER_SCORES_BY_DONOR.csv")
if (!file.exists(RDS_IN) || !file.exists(MAP_IN))
  stopg("Missing frozen v1.0.5 RDS or 59-gene mapping audit; inspect ",IN0)
obj <- readRDS(RDS_IN)
if (!is.list(obj) || !all(c("counts","samples") %in% names(obj)))
  stopg("Frozen RDS must contain named list elements 'counts' and 'samples'")
counts <- as.matrix(obj$counts)
meta <- as.data.frame(obj$samples,stringsAsFactors=FALSE)
if (!all(c("GSM","donor_id","diagnosis","cell_type","age_raw","sex","apoe") %in% names(meta)))
  stopg("Frozen metadata is missing one of GSM/donor_id/diagnosis/cell_type/age_raw/sex/apoe")
if (is.null(rownames(counts)) || is.null(colnames(counts)) ||
    anyDuplicated(rownames(counts)) || anyDuplicated(colnames(counts)))
  stopg("Count matrix gene/GSM row and column labels missing or duplicated")
if (anyNA(counts) || any(!is.finite(counts)) || any(counts<0) ||
    any(abs(counts-round(counts))>1e-6)) stopg("Invalid raw count matrix")
if (nrow(counts)!=30727L || ncol(counts)!=113L)
  stopg("Frozen full-count matrix dimensions unexpectedly changed: ",
        nrow(counts)," x ",ncol(counts))
if (nrow(meta)!=ncol(counts) || anyDuplicated(meta$GSM)) stopg("Metadata/GSM mismatch")
idx <- match(colnames(counts),as.character(meta$GSM))
if (anyNA(idx)) stopg("Some frozen GSMs absent from metadata")
meta <- meta[idx,,drop=FALSE]
if (!identical(as.character(meta$GSM),colnames(counts))) stopg("GSM ordering mismatch")
meta$donor_id <- trimws(as.character(meta$donor_id))
meta$cell_type <- tolower(trimws(as.character(meta$cell_type)))
meta$diagnosis <- factor(as.character(meta$diagnosis),levels=c("Control","AD"))
meta$sex <- factor(ifelse(grepl("^f",meta$sex,ignore.case=TRUE),"Female",
                          ifelse(grepl("^m",meta$sex,ignore.case=TRUE),"Male",NA_character_)),
                   levels=c("Female","Male"))
meta$age_exact <- maybe_num(meta$age_raw)
meta$pmi <- if ("pmi" %in% names(meta)) maybe_num(meta$pmi) else
  if ("pmi_raw" %in% names(meta)) maybe_num(meta$pmi_raw) else NA_real_
if (anyNA(meta$diagnosis) || anyNA(meta$cell_type) || anyNA(meta$donor_id) ||
    any(!is.finite(meta$pmi))) stopg("Diagnosis/cell/donor/PMI has missing values")
meta$apoe_raw <- trimws(as.character(meta$apoe))
meta$apoe4 <- ifelse(is.na(meta$apoe_raw) | !nzchar(meta$apoe_raw), NA_character_,
                     ifelse(grepl("4",meta$apoe_raw),"Carrier","Non-carrier"))
map <- read_csv(MAP_IN)
if (!all(c("gene_symbol","module","entrez_id") %in% names(map))) stopg("Frozen gene map schema changed")
map$entrez_id <- as.character(map$entrez_id)
if (nrow(map)!=59L || anyDuplicated(map$gene_symbol) || anyDuplicated(map$entrez_id))
  stopg("Expected exactly 59 unique frozen gene/Entrez pairs")
if (!all(map$entrez_id %in% rownames(counts))) stopg("Some frozen IDs not in RDS matrix")
gene_ids <- setNames(map$entrez_id,map$gene_symbol)
if (!all(c("CD38","BST1") %in% names(gene_ids)) ||
    !identical(gene_ids[["CD38"]],"952") || !identical(gene_ids[["BST1"]],"683"))
  stopg("CD38/BST1 frozen Entrez mapping differs from expected 952/683; stop before testing")
# Do not modify the frozen Result4 module annotations.
write_csv(map,file.path(DIR["audit"],"01_FROZEN_59GENE_MAP_USED.csv"))
write_csv(data.frame(input_file=c(RDS_IN,MAP_IN),
                     md5=as.character(tools::md5sum(c(RDS_IN,MAP_IN))),
                     stringsAsFactors=FALSE),
          file.path(DIR["audit"],"00_INPUT_MD5_PROVENANCE.csv"))

# 2. Donor-level aggregation (one independent observation per donor/cell type).
end_idx <- which(meta$cell_type=="endothelial")
em <- meta[end_idx,,drop=FALSE]
if (length(end_idx)!=27L) stopg("Expected 27 endothelial GSM libraries, got ",length(end_idx))
ids <- unique(em$donor_id)
if (length(ids)!=27L) stopg("Expected 27 distinct endothelial donors, got ",length(ids))
end_counts <- matrix(0, nrow=nrow(counts), ncol=length(ids),
                     dimnames=list(rownames(counts),ids))
dm <- vector("list",length(ids))
for (j in seq_along(ids)) {
  d <- ids[j]; which_d <- which(em$donor_id==d)
  z <- em[which_d,,drop=FALSE]
  get_unique <- function(x,label) {
    x <- unique(as.character(x[!is.na(x)]))
    if(length(x)>1L) stopg("Conflicting ",label," for donor ",d)
    if(!length(x)) return(NA_character_)
    x[[1]]
  }
  dm[[j]] <- data.frame(donor_id=d,GSM=paste(z$GSM,collapse=";"),
       diagnosis=get_unique(z$diagnosis,"diagnosis"),
       sex=get_unique(z$sex,"sex"), age_raw=get_unique(z$age_raw,"age_raw"),
       pmi=maybe_num(get_unique(z$pmi,"PMI")),
       apoe_raw=get_unique(z$apoe_raw,"APOE"),
       apoe4=get_unique(z$apoe4,"APOE4"),n_libraries=nrow(z),
       stringsAsFactors=FALSE)
  end_counts[,j] <- rowSums(counts[,end_idx[which_d],drop=FALSE])
}
donor <- do.call(rbind,dm)
donor$diagnosis <- factor(donor$diagnosis,levels=c("Control","AD"))
donor$sex <- factor(donor$sex,levels=c("Female","Male"))
donor$age_exact <- maybe_num(donor$age_raw)
if (sum(donor$diagnosis=="AD")!=10L || sum(donor$diagnosis=="Control")!=17L)
  stopg("Expected 10 AD / 17 Control endothelial donors")
if (!("11-105" %in% donor$donor_id)) stopg("Key donor 11-105 absent")
if (!identical(as.character(donor$diagnosis[donor$donor_id=="11-105"]),"AD"))
  stopg("Unexpected diagnosis of 11-105")
if (any(colSums(end_counts)<=0)) stopg("One or more donor columns has zero library counts")
logg("Frozen inputs validated: 30727 genes x 113 libraries, 59 frozen genes")
logg("Endothelial analysis: 27 donors (AD=10, Control=17); 11-105 present")
write_csv(donor,file.path(DIR["audit"],"02_ENDOTHELIAL_DONOR_METADATA.csv"))
write_csv(data.frame(metric=c("source_GSM","source_genes","source_donors",
             "endothelial_donors","endothelial_AD","endothelial_Control",
             "endothelial_missing_sex","endothelial_APOE4_carriers"),
       value=c(ncol(counts),nrow(counts),length(unique(meta$donor_id)),
               nrow(donor),sum(donor$diagnosis=="AD"),sum(donor$diagnosis=="Control"),
               sum(is.na(donor$sex)),sum(donor$apoe4=="Carrier",na.rm=TRUE))),
          file.path(DIR["audit"],"03_ANALYSIS_DIMENSION_AND_MISSINGNESS_AUDIT.csv"))

# 3. Donor-resolved raw counts, raw CPM, TMM-adjusted logCPM, group detection.
E <- edgeR::DGEList(counts=end_counts)
E <- edgeR::calcNormFactors(E,method="TMM")
raw_cpm <- edgeR::cpm(end_counts,lib.size=colSums(end_counts),log=FALSE)
norm_cpm <- edgeR::cpm(E,log=FALSE,normalized.lib.sizes=TRUE)
norm_lcpm <- edgeR::cpm(E,log=TRUE,prior.count=2,normalized.lib.sizes=TRUE)

# Default fixed independent filtering uses the FULL 27-donor cohort, with no
# design-matrix dependence. Never adapt the filter after seeing CD38 significance.
# Gene detectable if CPM >= X in at least N donors WITHIN EITHER group.
filter_specs <- data.frame(filter_id=c("permissive_CPM0p5_n3",
                                      "primary_CPM1_n3",
                                      "strict_CPM1_n5"),
  CPM_threshold=c(0.5,1,1),min_donors_per_group=c(3L,3L,5L),stringsAsFactors=FALSE)
filter_masks <- list()
filter_summary <- list()
ctrl_cols <- which(donor$diagnosis=="Control")
ad_cols <- which(donor$diagnosis=="AD")
for (i in seq_len(nrow(filter_specs))) {
  spec <- filter_specs[i,]
  det <- raw_cpm>=spec$CPM_threshold
  pass_ctrl <- rowSums(det[,ctrl_cols,drop=FALSE])>=spec$min_donors_per_group
  pass_ad <- rowSums(det[,ad_cols,drop=FALSE])>=spec$min_donors_per_group
  keep <- (pass_ctrl|pass_ad) & (rowSums(end_counts)>0)
  names(keep) <- rownames(end_counts)
  filter_masks[[spec$filter_id]] <- keep
  filter_summary[[i]] <- data.frame(
    filter_id=spec$filter_id, CPM_threshold=spec$CPM_threshold,
    minimum_donors_per_group=spec$min_donors_per_group,
    n_genes_passing=sum(keep),n_genes_failing=sum(!keep),
    CD38_pass=unname(keep[gene_ids[["CD38"]]]),
    BST1_pass=unname(keep[gene_ids[["BST1"]]]),stringsAsFactors=FALSE)
}
filter_summary <- do.call(rbind,filter_summary)
write_csv(filter_summary,file.path(DIR["filters"],"01_FROZEN_COHORT_FILTER_DEFINITIONS.csv"))
if (any(filter_summary$n_genes_passing<1000L)) stopg("Fixed filtering retains <1000 genes; inspect source counts")

# Frozen 59-gene audit under each predeclared threshold: no cherry picking.
filter_59 <- do.call(rbind,lapply(filter_specs$filter_id,function(f) {
  z <- map
  z$filter_id <- f
  z$passes_fixed_threshold <- as.logical(filter_masks[[f]][z$entrez_id])
  z$detected_AD_CPM1 <- rowSums(raw_cpm[z$entrez_id,ad_cols,drop=FALSE]>=1)
  z$detected_Control_CPM1 <- rowSums(raw_cpm[z$entrez_id,ctrl_cols,drop=FALSE]>=1)
  z$sum_raw_counts <- rowSums(end_counts[z$entrez_id,,drop=FALSE])
  z
}))
write_csv(filter_59,file.path(DIR["filters"],"03_FROZEN_59GENE_EXPRESSION_FILTER_LEDGER.csv"))

expression_rows <- list()
for (sym in c("CD38","BST1")) {
  id <- gene_ids[[sym]]
  z <- donor
  z$gene_symbol <- sym
  z$entrez_id <- id
  z$raw_counts <- as.numeric(end_counts[id,])
  z$raw_CPM <- as.numeric(raw_cpm[id,])
  z$TMM_CPM <- as.numeric(norm_cpm[id,])
  z$TMM_log2CPM <- as.numeric(norm_lcpm[id,])
  z$library_counts <- as.numeric(colSums(end_counts))
  z$TMM_factor <- as.numeric(E$samples$norm.factors)
  z$CPM_ge_0p5 <- z$raw_CPM>=0.5
  z$CPM_ge_1 <- z$raw_CPM>=1
  z$flag_11_105 <- z$donor_id=="11-105"
  z$rank_descending_TMM_CPM <- rank(-z$TMM_CPM,ties.method="min")
  z$raw_count_fraction_of_gene_total <- if(sum(z$raw_counts)>0)
    z$raw_counts/sum(z$raw_counts) else NA_real_
  med <- stats::median(z$TMM_log2CPM)
  mad <- stats::mad(z$TMM_log2CPM,constant=1.4826)
  z$robust_z_log2CPM <- if (is.finite(mad) && mad>0)
    (z$TMM_log2CPM-med)/mad else NA_real_
  expression_rows[[sym]] <- z
}
expr <- do.call(rbind,expression_rows)
write_csv(expr,file.path(DIR["expression"],"01_CD38_BST1_INDIVIDUAL_DONOR_COUNTS_CPM.csv"))

# Univariate donor influence is descriptive, not a formal 'outlier exclusion' rule.
group_summary <- list()
for(sym in c("CD38","BST1")) {
  z <- expr[expr$gene_symbol==sym,,drop=FALSE]
  for(dx in c("Control","AD")) {
    w <- z[z$diagnosis==dx,,drop=FALSE]
    group_summary[[length(group_summary)+1L]] <- data.frame(
      gene_symbol=sym,diagnosis=dx,n_donors=nrow(w),
      n_raw_count_positive=sum(w$raw_counts>0),
      n_CPM_ge_0p5=sum(w$CPM_ge_0p5),n_CPM_ge_1=sum(w$CPM_ge_1),
      median_raw_counts=median(w$raw_counts),max_raw_counts=max(w$raw_counts),
      median_TMM_CPM=median(w$TMM_CPM),
      median_TMM_log2CPM=median(w$TMM_log2CPM),
      stringsAsFactors=FALSE)
  }
}
write_csv(do.call(rbind,group_summary),
  file.path(DIR["expression"],"02_CD38_BST1_GROUP_DETECTION_SUMMARY.csv"))

# Exact sex deletion audit; distinguish donor removal from sex-covariate adjustment.
sex_missing <- donor[is.na(donor$sex),c("donor_id","GSM","diagnosis","apoe_raw",
                                      "age_raw","pmi","sex"),drop=FALSE]
sex_missing$influence_donor_11_105 <- sex_missing$donor_id=="11-105"
write_csv(sex_missing,file.path(DIR["audit"],"04_SEX_MISSING_DONORS_AND_11_105.csv"))
if(file.exists(PRIOR_MARKER)) {
  mark <- read_csv(PRIOR_MARKER)
  if(all(c("donor_id","marker_class","marker_score") %in% names(mark))) {
    mark <- mark[mark$marker_class=="Endothelial",c("donor_id","marker_score"),drop=FALSE]
    names(mark)[2] <- "endothelial_marker_zscore_panel"
    expr <- merge(expr,mark,by="donor_id",all.x=TRUE,sort=FALSE)
    write_csv(expr,file.path(DIR["expression"],"01_CD38_BST1_INDIVIDUAL_DONOR_COUNTS_CPM.csv"))
    logg("Reused independent Stage5.4.2.1 endothelial marker score for descriptive QC")
  }
}

# Inspect filterByExpr decisions from earlier dynamic designs for explanation.
fb_rows <- list()
for (mid in c("intercept_diagnosis_only","diagnosis_PMI",
              "sex_complete_diagnosis_PMI")) {
  km <- if (mid=="sex_complete_diagnosis_PMI") !is.na(donor$sex) else
    rep(TRUE,nrow(donor))
  dm1 <- donor[km,,drop=FALSE]
  dd <- droplevels(dm1$diagnosis)
  design <- if(mid=="intercept_diagnosis_only")
    stats::model.matrix(~diagnosis,data=data.frame(diagnosis=dd)) else
    stats::model.matrix(~diagnosis+pmi,data=dm1)
  yy <- edgeR::DGEList(counts=end_counts[,dm1$donor_id,drop=FALSE])
  keep_dyn <- edgeR::filterByExpr(yy,design=design)
  names(keep_dyn) <- rownames(end_counts)
  fb_rows[[mid]] <- data.frame(model_id=mid,n_donors=nrow(dm1),
       genes_pass_dynamic=sum(keep_dyn),
       gene_symbol=c("CD38","BST1"),
       pass_dynamic=unname(keep_dyn[gene_ids[c("CD38","BST1")]]),
       pass_fixed_primary=unname(filter_masks[["primary_CPM1_n3"]]
                                      [gene_ids[c("CD38","BST1")]]),
       stringsAsFactors=FALSE)
}
write_csv(do.call(rbind,fb_rows),
  file.path(DIR["filters"],"02_PRIOR_DYNAMIC_VS_HARMONIZED_FILTER_AUDIT.csv"))

# 4. Pre-specified donor subsets and models. Same fixed filter across every fit.
models <- list(
  full_PMI=list(keep=rep(TRUE,nrow(donor)),sex=FALSE),
  full_diagnosis_only=list(keep=rep(TRUE,nrow(donor)),sex=FALSE,ignore_PMI=TRUE),
  omit_11_105_PMI=list(keep=donor$donor_id!="11-105",sex=FALSE),
  sex_complete_PMI_no_sex=list(keep=!is.na(donor$sex),sex=FALSE),
  sex_complete_PMI_with_sex=list(keep=!is.na(donor$sex),sex=TRUE),
  APOE4_noncarriers_PMI=list(keep=!is.na(donor$apoe4) & donor$apoe4=="Non-carrier",sex=FALSE)
)

fit_fixed <- function(model_id, selected, fixed_mask, forced=FALSE,
                      fit_universe_id="primary_CPM1_n3") {
  mm <- donor[selected,,drop=FALSE]
  mm$diagnosis <- droplevels(factor(mm$diagnosis,levels=c("Control","AD")))
  nAD <- sum(mm$diagnosis=="AD"); nCTRL <- sum(mm$diagnosis=="Control")
  if(nAD<3 || nCTRL<3) stop("Group size <3 (AD=",nAD,", Control=",nCTRL,")")
  with_sex <- isTRUE(models[[model_id]]$sex)
  no_pmi <- isTRUE(models[[model_id]]$ignore_PMI)
  if(with_sex && anyNA(mm$sex)) stop("Sex-adjusted model has missing sex")
  if(with_sex && nlevels(droplevels(mm$sex))<2) stop("Only one observed sex level")
  formula <- if(no_pmi) ~diagnosis else if(with_sex)
    ~diagnosis+pmi+sex else ~diagnosis+pmi
  des <- stats::model.matrix(formula,data=mm)
  if(qr(des)$rank!=ncol(des)) stop("Design rank deficient")
  rdf <- nrow(mm)-ncol(des)
  if(rdf<4L) stop("Residual df<4")
  coef_idx <- which(colnames(des)=="diagnosisAD")
  if(length(coef_idx)!=1L) stop("Diagnosis coefficient missing")

  # Prespecified full-cohort gene mask; does NOT vary across donor subsets or designs.
  mask <- fixed_mask
  if(forced) mask[gene_ids[c("CD38","BST1")]] <- TRUE
  if(sum(mask)<1000L) stop("Fixed universe has <1000 features")
  cnt <- end_counts[mask,mm$donor_id,drop=FALSE]
  y <- edgeR::DGEList(counts=cnt)
  y <- edgeR::calcNormFactors(y,method="TMM")
  # Exclude genes that have zero total counts in this subset: they cannot
  # be estimated, irrespective of the frozen full-cohort filter.
  positive <- rowSums(y$counts)>0
  if(any(!positive)) {
    y <- y[positive,,keep.lib.sizes=FALSE]
    y <- edgeR::calcNormFactors(y,method="TMM")
  }
  y <- edgeR::estimateDisp(y,design=des,robust=TRUE)
  qfit <- edgeR::glmQLFit(y,design=des,robust=TRUE)
  test <- edgeR::glmQLFTest(qfit,coef=coef_idx)
  tt <- as.data.frame(edgeR::topTags(test,n=Inf,sort.by="none")$table)
  tt$entrez_id <- rownames(tt)
  tt$BH_within_fitted_universe <- stats::p.adjust(tt$PValue,method="BH")
  tar <- merge(map,tt[,c("entrez_id","logFC","logCPM","PValue",
                          "BH_within_fitted_universe"),drop=FALSE],
               by="entrez_id",all.x=TRUE,sort=FALSE)
  tar$filter_pass_predeclared <- as.logical(fixed_mask[tar$entrez_id])
  tar$included_by_force <- forced & !tar$filter_pass_predeclared
  tar$model_id <- model_id
  tar$filter_id <- fit_universe_id
  tar$forced_target_diagnostic <- forced
  tar$n_donors <- nrow(mm)
  tar$n_AD <- nAD;tar$n_Control <- nCTRL
  tar$tested <- is.finite(tar$PValue)
  tar$BH_within_59_frozen <- NA_real_
  ok <- which(tar$tested & tar$filter_pass_predeclared)
  if(length(ok)) tar$BH_within_59_frozen[ok] <-
    stats::p.adjust(tar$PValue[ok],method="BH")
  # Preserve explicit non-testability; do NOT turn NA into P=1 or "not significant".
  summary <- data.frame(model_id=model_id,filter_id=fit_universe_id,
    forced_target_diagnostic=forced,n_donors=nrow(mm),n_AD=nAD,n_Control=nCTRL,
    design=paste(deparse(formula),collapse=""),
    n_design_coefficients=ncol(des),residual_df=rdf,
    genes_in_fixed_full_cohort_universe=sum(fixed_mask),
    genes_fitted=nrow(tt),common_dispersion=y$common.dispersion,
    pass_CD38=as.logical(fixed_mask[gene_ids[["CD38"]]]),
    pass_BST1=as.logical(fixed_mask[gene_ids[["BST1"]]]),
    note=if(forced) "Exploratory: force-target inclusion; not validation if predeclared filter fails"
         else "Prespecified fixed full-cohort filter; inferential primary/sensitivity",
    stringsAsFactors=FALSE)
  list(target=tar,summary=summary)
}

# Do NOT cache failed models as successes. Existing success CSVs are reused.
all_models <- list(); model_audits <- list()
run_one <- function(mid,subset_sel,filter_id,force) {
  mask <- filter_masks[[filter_id]]
  label <- paste(mid,filter_id,if(force) "forced" else "fixed",sep="__")
  fp <- file.path(DIR["cache"],paste0("FIT_",label,".rds"))
  if(file.exists(fp)) {
    obj <- tryCatch(readRDS(fp),error=function(e) NULL)
    if(is.list(obj) && all(c("target","summary") %in% names(obj)) &&
       nrow(obj$target)==59L && nrow(obj$summary)==1L &&
       identical(as.character(obj$summary$model_id),mid)) {
      logg("Reusing fit checkpoint ",label)
      return(obj)
    }
  }
  logg("Fitting ",label," | donors=",sum(subset_sel),
       " | AD=",sum(donor$diagnosis[subset_sel]=="AD"),
       " | Control=",sum(donor$diagnosis[subset_sel]=="Control"))
  ans <- tryCatch(fit_fixed(mid,subset_sel,mask,force,filter_id),error=function(e)e)
  if(inherits(ans,"error")) {
    err <- conditionMessage(ans)
    logg("MODEL_FAILED ",label,": ",err)
    write_csv(data.frame(model_id=mid,filter_id=filter_id,forced_target_diagnostic=force,
                         error=err,stringsAsFactors=FALSE),
      file.path(DIR["models"],paste0("FAILED_",label,".csv")))
    return(NULL)
  }
  saveRDS(ans,fp,compress="gzip")
  ans
}

# Full fit for three predeclared expression thresholds (no outcome-driven threshold tuning).
for(filt in filter_specs$filter_id) {
  key <- paste("full_PMI",filt,"fixed",sep="__")
  ans <- run_one("full_PMI",models$full_PMI$keep,filt,FALSE)
  if(!is.null(ans)) {
    all_models[[key]] <- ans$target
    model_audits[[key]] <- ans$summary
  }
}
# Primary harmonized filter in all donor-removal and covariate scenarios.
for(mid in names(models)) {
  if(mid=="full_PMI") next
  key <- paste(mid,"primary_CPM1_n3","fixed",sep="__")
  ans <- run_one(mid,models[[mid]]$keep,"primary_CPM1_n3",FALSE)
  if(!is.null(ans)) {
    all_models[[key]] <- ans$target;model_audits[[key]] <- ans$summary
  }
}
# Optional, explicitly exploratory forced inclusion of BOTH targets, with the SAME
# non-target fixed feature universe. Prevents "no test" from being mistaken for null.
for(mid in c("full_PMI","full_diagnosis_only","omit_11_105_PMI",
             "sex_complete_PMI_no_sex","sex_complete_PMI_with_sex",
             "APOE4_noncarriers_PMI")) {
  key <- paste(mid,"primary_CPM1_n3","forced",sep="__")
  ans <- run_one(mid,models[[mid]]$keep,"primary_CPM1_n3",TRUE)
  if(!is.null(ans)) {
    all_models[[key]] <- ans$target;model_audits[[key]] <- ans$summary
  }
}
if(!length(all_models)) stopg("No fixed-filter models completed")
model_all <- do.call(rbind,all_models)
model_qc <- do.call(rbind,model_audits)
write_csv(model_all,file.path(DIR["models"],"01_ALL_FIXED_FILTER_MODELS_59GENE.csv"))
write_csv(model_qc,file.path(DIR["models"],"02_DESIGN_AND_TESTED_UNIVERSE_AUDIT.csv"))
focus <- model_all[model_all$gene_symbol %in% c("CD38","BST1"),,drop=FALSE]
write_csv(focus,file.path(DIR["models"],"03_CD38_BST1_MODEL_COMPARISON.csv"))
# A baseline independent filter success is required before reporting FDR as validation.
primary_fixed <- focus[focus$model_id=="full_PMI" &
                       focus$filter_id=="primary_CPM1_n3" &
                       !focus$forced_target_diagnostic,,drop=FALSE]
if(nrow(primary_fixed)!=2L) stopg("Primary fixed model did not return both target audit rows")

# 5. LODO on the SAME predeclared full-cohort filter, with recovery checkpoints.
# Each refit estimates its own TMM factors and dispersion but NEVER refilters genes
# based on the remaining donor composition. Primary LODO includes all 27 donors.
lodo_result <- list()
for(i in seq_len(nrow(donor))) {
  omit_id <- donor$donor_id[i]
  # Temporarily register model name for fit_fixed(), preserving explicit no-sex PMI.
  mid <- paste0("LODO_",gsub("[^A-Za-z0-9-]","_",omit_id))
  models[[mid]] <- list(sex=FALSE,ignore_PMI=FALSE)
  select <- donor$donor_id!=omit_id
  label <- paste(mid,"primary_CPM1_n3","fixed",sep="__")
  ans <- run_one(mid,select,"primary_CPM1_n3",FALSE)
  if(!is.null(ans)) {
    zz <- ans$target[ans$target$gene_symbol %in% c("CD38","BST1"),,drop=FALSE]
    zz$omitted_donor <- omit_id
    lodo_result[[omit_id]] <- zz
  }
  models[[mid]] <- NULL
  if(i%%5L==0L) {
    logg("LODO checkpoint ",i,"/",nrow(donor))
    invisible(gc())
  }
}
if(length(lodo_result)) {
  lodo <- do.call(rbind,lodo_result)
  write_csv(lodo,file.path(DIR["lodo"],"01_CD38_BST1_HARMONIZED_FILTER_LODO.csv"))
  lodo_qc <- list()
  for(sym in c("CD38","BST1")) {
    z <- lodo[lodo$gene_symbol==sym,,drop=FALSE]
    f <- primary_fixed[primary_fixed$gene_symbol==sym,,drop=FALSE]
    test <- is.finite(z$logFC)
    lodo_qc[[sym]] <- data.frame(gene_symbol=sym,
      passes_primary_filter=f$filter_pass_predeclared,
      n_donor_deletions=nrow(z),n_tested=sum(test),
      direction_concordance=if(any(test)&&is.finite(f$logFC))
        mean(sign(z$logFC[test])==sign(f$logFC)) else NA_real_,
      median_logFC=if(any(test))median(z$logFC[test]) else NA_real_,
      min_logFC=if(any(test))min(z$logFC[test]) else NA_real_,
      max_logFC=if(any(test))max(z$logFC[test]) else NA_real_,
      n_fitted_universe_FDR_lt0p05=sum(z$BH_within_fitted_universe<0.05,na.rm=TRUE),
      stringsAsFactors=FALSE)
  }
  write_csv(do.call(rbind,lodo_qc),
      file.path(DIR["lodo"],"02_CD38_BST1_HARMONIZED_LODO_SUMMARY.csv"))
}
# Prior LODO results are retained solely as comparison (different filter rules).
if(file.exists(PRIOR_LODO)) {
  old <- read_csv(PRIOR_LODO)
  old <- old[old$gene_symbol %in% c("CD38","BST1"),,drop=FALSE]
  write_csv(old,file.path(DIR["lodo"],"03_PRIOR_DYNAMIC_FILTER_LODO_REFERENCE.csv"))
}
if(file.exists(PRIOR1)) {
  old <- read_csv(PRIOR1)
  old <- old[old$cell_type=="endothelial" &
             old$gene_symbol %in% c("CD38","BST1"),,drop=FALSE]
  write_csv(old,file.path(DIR["models"],"04_PRIOR_STAGE5421_DYNAMIC_FILTER_REFERENCE.csv"))
}

# 6. Additional negative control for generic donor/sample effects:
# Correlations of target counts/logCPM with library size, PMI, marker score.
diag_cor <- list()
for(sym in c("CD38","BST1")) {
  z <- expr[expr$gene_symbol==sym,,drop=FALSE]
  predictors <- c("library_counts","pmi","age_exact")
  if("endothelial_marker_zscore_panel" %in% names(z))
    predictors <- c(predictors,"endothelial_marker_zscore_panel")
  for(pred in predictors) {
    v <- maybe_num(z[[pred]])
    complete <- is.finite(z$TMM_log2CPM) & is.finite(v)
    tt <- if(sum(complete)>=5L && length(unique(v[complete]))>2L)
      tryCatch(suppressWarnings(stats::cor.test(z$TMM_log2CPM[complete],
                          v[complete],method="spearman",exact=FALSE)),error=function(e)NULL)
    else NULL
    diag_cor[[length(diag_cor)+1L]] <- data.frame(gene_symbol=sym,predictor=pred,
      n_complete=sum(complete),spearman_rho=if(is.null(tt)) NA_real_ else unname(tt$estimate),
      PValue=if(is.null(tt))NA_real_ else tt$p.value,stringsAsFactors=FALSE)
  }
}
diag_cor <- do.call(rbind,diag_cor)
diag_cor$BH_within_diagnostic_correlations <- p.adjust(diag_cor$PValue,"BH")
write_csv(diag_cor,file.path(DIR["expression"],"03_CD38_BST1_EXPRESSION_TECHNICAL_CORRELATIONS.csv"))

# 7. Publication-quality DIAGNOSTIC figures (not a claim of cell autonomy).
save_plot <- function(plot,base,width=10,height=6) {
  if(!requireNamespace("ggplot2",quietly=TRUE)) return(invisible(NULL))
  variants <- list(
    list(suffix=".pdf",args=list()),
    list(suffix="_300dpi.png",args=list(dpi=300)),
    list(suffix="_600dpi.tiff",args=list(dpi=600,compression="lzw"))
  )
  for(v in variants) {
    f <- file.path(DIR["figures"],paste0(base,v$suffix))
    tryCatch(do.call(ggplot2::ggsave,c(list(filename=f,plot=plot,
      width=width,height=height,units="in"),v$args)),
      error=function(e) logg("Figure export warning: ",basename(f)," | ",conditionMessage(e)))
  }
  invisible(NULL)
}
if(requireNamespace("ggplot2",quietly=TRUE)) {
  library(ggplot2)
  pal <- c(Control="#447C91",AD="#C26B50")
  # Donor-resolved expression. High-leverage donor explicitly labeled.
  p1 <- ggplot(expr,aes(x=diagnosis,y=TMM_log2CPM,color=diagnosis))+
    geom_boxplot(width=0.45,outlier.shape=NA,alpha=0.2)+
    geom_jitter(width=0.12,height=0,size=2.2,alpha=0.72)+
    geom_point(data=expr[expr$flag_11_105,,drop=FALSE],shape=21,
               fill="#F5CF65",color="#222222",size=4.2,stroke=1.2)+
    facet_wrap(~gene_symbol,scales="free_y",nrow=1)+
    scale_color_manual(values=pal)+
    theme_classic(base_size=12)+
    theme(legend.position="none",strip.background=element_blank())+
    labs(x=NULL,y="TMM-normalized log2 CPM (prior count = 2)",
         title="Independent endothelial donor expression: CD38 and BST1",
         subtitle="Gold outline denotes donor 11-105; values are donor-level RNA expression")
  save_plot(p1,"01_CD38_BST1_DONOR_EXPRESSION",10,5.5)
  # Raw-count zero/detection audit.
  p2 <- ggplot(expr,aes(x=reorder(donor_id,TMM_CPM),y=TMM_CPM,fill=diagnosis))+
    geom_col(width=0.75)+facet_wrap(~gene_symbol,ncol=1,scales="free_y")+
    scale_fill_manual(values=pal)+coord_flip()+theme_classic(base_size=10)+
    labs(x="Donor",y="TMM-adjusted CPM",fill="Diagnosis",
         title="Detection and relative expression distribution by donor")
  save_plot(p2,"02_CD38_BST1_CPM_DONOR_RANK",9,11)
  # Filter status rather than significance alone.
  filters_long <- do.call(rbind,lapply(seq_len(nrow(filter_specs)),function(i) {
    z <- filter_specs[i,]
    data.frame(filter_id=z$filter_id,gene_symbol=c("CD38","BST1"),
      passes=as.logical(filter_masks[[z$filter_id]][gene_ids[c("CD38","BST1")]]),
      stringsAsFactors=FALSE)
  }))
  p3 <- ggplot(filters_long,aes(x=filter_id,y=gene_symbol,fill=passes))+
    geom_tile(color="white",linewidth=1)+
    geom_text(aes(label=ifelse(passes,"Testable","Filtered out")),size=3.7)+
    scale_fill_manual(values=c("TRUE"="#95BEB5","FALSE"="#E7C8B0"),drop=FALSE)+
    theme_minimal(base_size=12)+theme(panel.grid=element_blank(),legend.position="none")+
    labs(x=NULL,y=NULL,title="Predefined expression-detection filters")
  save_plot(p3,"03_CD38_BST1_HARMONIZED_FILTER_STATUS",10,3)
  # Effect comparison, separate exploratory forced inclusion using open-circle markers.
  cp <- focus[focus$filter_id=="primary_CPM1_n3" & is.finite(focus$logFC),,drop=FALSE]
  if(nrow(cp)) {
    cp$model_id <- factor(cp$model_id,levels=rev(unique(cp$model_id)))
    p4 <- ggplot(cp,aes(x=logFC,y=model_id,color=gene_symbol,
                         shape=forced_target_diagnostic))+
      geom_vline(xintercept=0,linetype="dashed",color="grey55")+
      geom_point(size=2.7,position=position_dodge(width=0.45))+
      scale_shape_manual(values=c("FALSE"=16,"TRUE"=1))+
      theme_classic(base_size=10)+theme(legend.position="bottom")+
      labs(x="AD vs Control log2FC",y=NULL,
           title="Same-filter model comparison: CD38 and BST1",
           subtitle="Hollow circles are forced-target diagnostic fits, not validation",
           shape="Forced inclusion",color="Gene")
    save_plot(p4,"04_CD38_BST1_FIXED_FILTER_MODEL_EFFECTS",11,6)
  }
  if(exists("lodo") && nrow(lodo)) {
    lp <- lodo[is.finite(lodo$logFC),,drop=FALSE]
    if(nrow(lp)) {
      p5 <- ggplot(lp,aes(x=reorder(omitted_donor,logFC),y=logFC,color=gene_symbol))+
        geom_hline(yintercept=0,linetype="dashed",color="grey55")+
        geom_point(size=2)+facet_wrap(~gene_symbol,nrow=1,scales="free_y")+
        coord_flip()+theme_classic(base_size=10)+
        labs(x="Omitted donor",y="AD vs Control log2FC",
             title="Leave-one-donor-out under a frozen gene-filter universe")
      save_plot(p5,"05_CD38_BST1_FIXED_FILTER_LODO",11,9)
    }
  }
}

# 8. Explicit, machine-readable evidence classification: no significance inflation.
class_list <- list()
for(sym in c("CD38","BST1")) {
  zz <- primary_fixed[primary_fixed$gene_symbol==sym,,drop=FALSE]
  filt_pass <- isTRUE(zz$filter_pass_predeclared[1])
  fdr <- if(filt_pass) zz$BH_within_fitted_universe[1] else NA_real_
  p <- if(filt_pass) zz$PValue[1] else NA_real_
  l <- if(exists("lodo")) lodo[lodo$gene_symbol==sym,,drop=FALSE] else data.frame()
  stable <- if(nrow(l) && filt_pass && is.finite(zz$logFC[1])) {
    all(is.finite(l$logFC)) && all(sign(l$logFC)==sign(zz$logFC[1]))
  } else NA
  class_list[[sym]] <- data.frame(
    gene_symbol=sym,pass_predeclared_primary_filter=filt_pass,
    full_model_logFC=zz$logFC[1],PValue=p,
    BH_fitted_universe=as.numeric(fdr),
    LODO_direction_all_consistent=stable,
    interpretation=if(!filt_pass) "UNTESTABLE under primary independent expression threshold; forced-in P is exploratory only"
    else if(is.finite(fdr) && fdr<0.05 && isTRUE(stable))
      "Passes filter and fitted-universe BH; stable LODO direction; review covariate and counts before validation"
    else if(isTRUE(stable)) "Candidate-level direction stability only; not genome-wide validated"
    else "Insufficient stability or unestimable LODO results",
    stringsAsFactors=FALSE)
}
evidence <- do.call(rbind,class_list)
write_csv(evidence,file.path(DIR["report"],"01_CD38_BST1_EVIDENCE_CLASSIFICATION.csv"))

cd38_n <- expr[expr$gene_symbol=="CD38" & expr$donor_id=="11-105",,drop=FALSE]
report <- c(
  "Stage 5.4.2.2 v1.0 — CD38 donor diagnostics / harmonized filtering / BST1 validation",
  paste("Completed:",format(Sys.time(),"%Y-%m-%d %H:%M:%S")),
  paste("Frozen input:",RDS_IN),
  "Scope: postmortem SFG sorted endothelial-cell RNA-seq, GSE125050; AD vs Control.",
  "No Result4 re-fitting; no SEA-AD pseudobulk extraction; no new GSM data parsing.",
  paste("Donors:",nrow(donor),"; AD:",sum(donor$diagnosis=="AD"),
        "; Controls:",sum(donor$diagnosis=="Control")),
  paste("Donor 11-105 raw CD38 counts:",cd38_n$raw_counts,
        "; TMM CPM:",signif(cd38_n$TMM_CPM,5),
        "; TMM log2CPM:",signif(cd38_n$TMM_log2CPM,5)),
  paste("Donors with missing sex:",paste(donor$donor_id[is.na(donor$sex)],collapse=", ")),
  "", "PREFROZEN FILTER DEFINITIONS (determined on ALL 27 donors, held unchanged):"
)
for(i in seq_len(nrow(filter_summary))) {
  z <- filter_summary[i,]
  report <- c(report,paste(z$filter_id,": retained ",z$n_genes_passing,
       " genes; CD38 passes=",z$CD38_pass,"; BST1 passes=",z$BST1_pass,sep=""))
}
report <- c(report,"", "PRIMARY HARMONIZED MODEL (CPM>=1 in >=3 donors per either diagnosis group):")
for(i in seq_len(nrow(evidence))) {
  z <- evidence[i,]
  report <- c(report,paste0(z$gene_symbol,": ",z$interpretation,
    "; log2FC=",if(is.finite(z$full_model_logFC))signif(z$full_model_logFC,5) else "NA",
    "; P=",if(is.finite(z$PValue))signif(z$PValue,5) else "UNTESTABLE",
    "; fitted-universe FDR=",if(is.finite(z$BH_fitted_universe))
      signif(z$BH_fitted_universe,5) else "UNTESTABLE"))
}
report <- c(report,"", "CD38/BST1 MODEL ESTIMATES (same fixed filter; exploratory forced fits labelled):")
for (i in seq_len(nrow(focus))) {
  z <- focus[i,]
  if (z$filter_id != "primary_CPM1_n3") next
  report <- c(report,paste0(z$gene_symbol," | ",z$model_id,
    " | forced=",z$forced_target_diagnostic,
    " | pass_original_filter=",z$filter_pass_predeclared,
    " | AD/Control=",z$n_AD,"/",z$n_Control,
    " | logFC=",if(is.finite(z$logFC))signif(z$logFC,4) else "NA",
    " | P=",if(is.finite(z$PValue))signif(z$PValue,4) else "NOT_TESTED"))
}
if(exists("lodo_qc") && length(lodo_qc)) {
  report <- c(report,"", "HARMONIZED LEAVE-ONE-DONOR-OUT (27 expected):")
  for(sym in names(lodo_qc)) {
    z <- lodo_qc[[sym]]
    report <- c(report,paste0(sym,": n tested=",z$n_tested,
      "; sign-concordance=",if(is.finite(z$direction_concordance))
       signif(z$direction_concordance,3) else "NOT_ESTIMABLE",
      "; range logFC=",if(is.finite(z$min_logFC))signif(z$min_logFC,4) else "NA",
      " to ",if(is.finite(z$max_logFC))signif(z$max_logFC,4) else "NA"))
  }
}
report <- c(report,"", "MANDATORY INTERPRETATION LIMITS:",
  "1. Primary inference is restricted to genes passing the prespecified full-cohort expression threshold.",
  "2. If CD38/BST1 fails the filter, forced-in edgeR estimates are exploratory diagnostic fits, NEVER independent validation.",
  "3. Gene filtering is fixed across subsets. TMM and dispersion are re-estimated within each model by design.",
  "4. Sex-complete PMI-only and sex-complete PMI+sex models have identical donors; their difference isolates covariate adjustment.",
  "5. Full cohort versus sex-complete PMI-only conflates removal of multiple donors, whereas full versus exclude11-105 isolates that donor deletion.",
  "6. A zero/low-expression pattern and leverage of donor11-105 cannot be used to declare data error without independent technical evidence.",
  "7. Marker panel correlations are descriptive: cannot establish purity or cell autonomy.",
  "8. No RNA result establishes NAD+ flux, metabolite abundance, or enzyme activity.",
  "9. GSE125050 SFG diagnosis effects do not directly validate SEA-AD LEC-HIP pathology effects."
)
writeLines(report,file.path(DIR["report"],"02_STAGE5_4_2_2_SCIENTIFIC_SUMMARY.txt"),useBytes=TRUE)
capture.output(sessionInfo(),file=file.path(DIR["logs"],"SESSION_INFO.txt"))
logg("Stage 5.4.2.2 finished; all tables and checkpoints in ",OUT)
