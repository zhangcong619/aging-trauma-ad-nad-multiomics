###############################################################################
# Stage 5.4 v1.0.1 — Cell-type-resolved cross-disease molecular convergence
# ROOT-LEVEL EXECUTION VERSION for Windows / RStudio.
#
# Save this file directly in @AD8_ROOT@/ as:
#   @AD8_ROOT@/Stage5_4_CellType_CrossDisease_Convergence_v1_0.R
#
# Run exactly:
# source("@AD8_ROOT@/Stage5_4_CellType_CrossDisease_Convergence_v1_0.R",
#        encoding = "UTF-8")
#
# Input handling:
# 1) Uses the frozen inputs in:
#    @AD8_ROOT@/Stage5_4_CellType_CrossDisease_Convergence_v1_0/00_frozen_inputs
# 2) If that folder is missing, automatically extracts ONLY 00_frozen_inputs
#    from Stage5_4_CellType_CrossDisease_Convergence_Package_v1_0.zip in @AD8_ROOT@.
# 3) Also accepts the seven required CSV files placed directly in @AD8_ROOT@.
#
# Outputs are written to:
#   @AD8_ROOT@/Stage5_4_CellType_CrossDisease_Convergence_v1_0/07_local_R_reproduction
#
# No H5AD reading, no pseudobulk re-extraction, and no refitting of frozen
# Result 4 models. New analyses are the same-donor cross-cell-type associations
# and the frozen-omics assay-identity coverage audit.
###############################################################################
options(stringsAsFactors = FALSE, scipen = 999)

ROOT <- "@AD8_ROOT@"
STAGE_DIR <- file.path(ROOT, "Stage5_4_CellType_CrossDisease_Convergence_v1_0")
OUT <- file.path(STAGE_DIR, "07_local_R_reproduction")
dir.create(STAGE_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

required_files <- c(
  "paired_delta_MIN20.csv",
  "paired_delta_MIN50.csv",
  "Result4_59Gene_Module_Map.csv",
  "COMBAT_prot_omnibus.csv",
  "COMBAT_prot_contrasts.csv",
  "PAMPer_prot_omnibus.csv",
  "PAMPer_prot_contrasts.csv"
)

# Locate a complete input directory without depending on the R working directory.
candidate_input_dirs <- c(
  file.path(STAGE_DIR, "00_frozen_inputs"),
  file.path(ROOT, "00_frozen_inputs"),
  file.path(ROOT, "inputs"),
  ROOT
)
has_all_inputs <- function(d) {
  dir.exists(d) && all(file.exists(file.path(d, required_files)))
}
valid_dirs <- candidate_input_dirs[vapply(candidate_input_dirs, has_all_inputs, logical(1))]

# If the frozen inputs have not yet been extracted, extract only those files
# from the original Stage 5.4 package ZIP in @AD8_ROOT@.
if (length(valid_dirs) == 0L) {
  package_zip <- file.path(ROOT, "Stage5_4_CellType_CrossDisease_Convergence_Package_v1_0.zip")
  if (file.exists(package_zip)) {
    zip_index <- utils::unzip(package_zip, list = TRUE)$Name
    zip_index_norm <- zip_index
    input_members <- zip_index[grepl(
      "^Stage5_4_CellType_CrossDisease_Convergence_v1_0/00_frozen_inputs/[^/]+\\.csv$",
      zip_index_norm, ignore.case = TRUE
    )]
    if (length(input_members) < length(required_files)) {
      stop(
        "The Stage 5.4 ZIP was found, but its frozen-input CSV files are incomplete. ",
        "Please re-download Stage5_4_CellType_CrossDisease_Convergence_Package_v1_0.zip."
      )
    }
    utils::unzip(package_zip, files = input_members, exdir = ROOT, overwrite = FALSE)
    message("Extracted frozen Stage 5.4 inputs from: ", package_zip)
  }
  valid_dirs <- candidate_input_dirs[vapply(candidate_input_dirs, has_all_inputs, logical(1))]
}

if (length(valid_dirs) == 0L) {
  stop(
    "Stage 5.4 input files are unavailable. Expected either the folder ",
    "'@AD8_ROOT@/Stage5_4_CellType_CrossDisease_Convergence_v1_0/00_frozen_inputs' ",
    "or the complete ZIP '@AD8_ROOT@/Stage5_4_CellType_CrossDisease_Convergence_Package_v1_0.zip'."
  )
}

IN <- valid_dirs[1]
message("Stage 5.4 input directory: ", normalizePath(IN, winslash = "/", mustWork = TRUE))
message("Stage 5.4 output directory: ", normalizePath(OUT, winslash = "/", mustWork = TRUE))
readf <- function(f) utils::read.csv(file.path(IN,f), check.names=FALSE,
                                      stringsAsFactors=FALSE, fileEncoding="UTF-8-BOM")
writef <- function(d,f) utils::write.csv(d,file.path(OUT,f),row.names=FALSE,
                                         fileEncoding="UTF-8")
log_file <- file.path(OUT, "STAGE5_4_EXECUTION_LOG.txt")
if(file.exists(log_file)) file.remove(log_file)
logg <- function(...) {
  msg <- paste(format(Sys.time(),"%Y-%m-%d %H:%M:%S"), paste(...,collapse=""),sep=" | ")
  cat(msg,"\n")
  cat(msg,"\n",file=log_file,append=TRUE)
}
logg("Stage 5.4 v1.0.1 started; ROOT=", ROOT, "; INPUT=", IN,
     "; no H5AD, no pseudobulk extraction, no refitting of frozen Result 4.")
min20 <- readf("paired_delta_MIN20.csv"); min50 <- readf("paired_delta_MIN50.csv")
genes <- readf("Result4_59Gene_Module_Map.csv")
stopifnot(nrow(min20)==11682L, nrow(genes)==59L,
          length(unique(min20$donor_label))==33L,
          all(c("threshold","analysis_celltype","donor_label","gene_symbol",
                "delta_LEC_minus_HIP","age","sex","PMI","brain_pH","CERAD_raw") %in% names(min20)))

immune <- "Immune subclass (Micro-PVM-containing taxonomy)"
astro <- "Astrocyte"
pairs <- data.frame(pair_id=c("P01","P02","P03","P04","P05","P06"),
  gene_A=c("HAAO","HAAO","HAAO","KYNU","IDO1","NAMPT"),
  cell_A=immune,
  gene_B=c("TXNRD1","GPX4","NAMPT","TXNRD1","TXNRD1","TXNRD1"),
  cell_B=astro,
  priority=c("PRIMARY",rep("SECONDARY",5)),stringsAsFactors=FALSE)

makepair <- function(df, a, ca, b, cb) {
  a1 <- df[df$gene_symbol==a & df$analysis_celltype==ca,]
  b1 <- df[df$gene_symbol==b & df$analysis_celltype==cb,]
  aa <- data.frame(donor_label=a1$donor_label,x=a1$delta_LEC_minus_HIP,
    age=a1$age,sex=a1$sex,PMI=a1$PMI,brain_pH=a1$brain_pH,
    CERAD=a1$CERAD_raw,stringsAsFactors=FALSE)
  bb <- data.frame(donor_label=b1$donor_label,y=b1$delta_LEC_minus_HIP,
    stringsAsFactors=FALSE)
  x <- merge(aa,bb,by="donor_label",all=FALSE,sort=TRUE)
  if (anyDuplicated(x$donor_label)) stop("Duplicate donor ID in paired celltype expression")
  x <- x[stats::complete.cases(x),]
  for (v in c("x","y","age","PMI","brain_pH")) x[[v]] <- as.numeric(x[[v]])
  x
}

# HC3 normal approximation agrees with the statsmodels HC3 computation.
fit_HC3 <- function(d, cerad=FALSE) {
  if(nrow(d)<15L || stats::sd(d$x)==0 || stats::sd(d$y)==0) return(rep(NA_real_,5))
  d$x <- as.numeric(scale(d$x)); d$y <- as.numeric(scale(d$y))
  d$sex <- factor(d$sex)
  d$age <- as.numeric(scale(d$age))
  d$PMI <- as.numeric(scale(d$PMI))
  d$brain_pH <- as.numeric(scale(d$brain_pH))
  if(cerad) {
    d$CERAD_ordinal <- match(d$CERAD,c("Absent","Sparse","Moderate","Frequent"))-1L
    fm <- stats::lm(y ~ x + age + sex + PMI + brain_pH + CERAD_ordinal,data=d)
  } else {
    fm <- stats::lm(y ~ x + age + sex + PMI + brain_pH,data=d)
  }
  X <- stats::model.matrix(fm)
  if(qr(X)$rank<ncol(X)) return(rep(NA_real_,5))
  e <- stats::residuals(fm);h <- stats::hatvalues(fm)
  if(any(1-h<1e-10))return(rep(NA_real_,5))
  XtXi <- solve(crossprod(X))
  hc3 <- XtXi %*% crossprod(X,X*as.numeric((e/(1-h))^2)) %*% XtXi
  idx <- match("x",colnames(X))
  beta <- unname(stats::coef(fm)[idx]);se <- sqrt(hc3[idx,idx])
  pv <- 2*stats::pnorm(-abs(beta/se))
  c(beta=beta,se_HC3=se,p_HC3=pv,ci_low=beta-1.959963985*se,
    ci_high=beta+1.959963985*se)
}

rho_and_p <- function(x,y) {
  rho <- suppressWarnings(stats::cor(x,y,method="spearman"))
  n <- length(x)
  if(!is.finite(rho) || abs(rho)>=1) return(c(rho=rho,p=ifelse(abs(rho)>=1,0,NA_real_)))
  tt <- rho*sqrt((n-2)/(1-rho^2))
  c(rho=unname(rho),p=2*stats::pt(-abs(tt),df=n-2))
}

set.seed(20261123)
rows <- list();primary_dat <- list();loo_rows <- list();kk <- 0L
for (th in c("MIN20","MIN50")) {
  df <- if(th=="MIN20") min20 else min50
  for (j in seq_len(nrow(pairs))) {
    pp <- pairs[j,]
    dat <- makepair(df,pp$gene_A,pp$cell_A,pp$gene_B,pp$cell_B)
    n <- nrow(dat)
    if(n<15) stop("Insufficient paired donors: ",th,"/",pp$pair_id)
    result <- rho_and_p(dat$x,dat$y)
    boot <- replicate(2000L, {
      idx <- sample.int(n,n,replace=TRUE)
      suppressWarnings(stats::cor(dat$x[idx],dat$y[idx],method="spearman"))
    })
    boot <- boot[is.finite(boot)]
    ci <- stats::quantile(boot,c(.025,.975),na.rm=TRUE,names=FALSE)
    loo <- vapply(seq_len(n),function(i){
      suppressWarnings(stats::cor(dat$x[-i],dat$y[-i],method="spearman"))
    },numeric(1))
    adj <- fit_HC3(dat,FALSE);adj_C <- fit_HC3(dat,TRUE)
    kk <- kk+1L
    rows[[kk]] <- data.frame(threshold=th,pair_id=pp$pair_id,role=pp$priority,
       gene_A=pp$gene_A,cell_type_A=pp$cell_A,
       gene_B=pp$gene_B,cell_type_B=pp$cell_B,n_paired_donors=n,
       raw_spearman_rho=unname(result["rho"]),raw_spearman_p=unname(result["p"]),
       bootstrap_ci_lower=ci[1],bootstrap_ci_upper=ci[2],
       bootstrap_success=length(boot),LODO_rho_min=min(loo),LODO_rho_max=max(loo),
       HC3_standardized_beta=unname(adj["beta"]),HC3_standardized_SE=unname(adj["se_HC3"]),
       HC3_P=unname(adj["p_HC3"]),HC3_CI_low=unname(adj["ci_low"]),
       HC3_CI_high=unname(adj["ci_high"]),
       HC3_with_ordinal_CERAD_P=unname(adj_C["p_HC3"]),
       independence_note="Same SEA-AD donors; MIN20/MIN50 are sensitivity thresholds",
       stringsAsFactors=FALSE)
    if(pp$pair_id=="P01") {
      dat$threshold <- th;primary_dat[[th]] <- dat
      loo_rows[[th]] <- data.frame(threshold=th,omitted_donor=dat$donor_label,
                                  rho_after_omission=loo,stringsAsFactors=FALSE)
    }
  }
}
res <- do.call(rbind,rows)
for (th in unique(res$threshold)) {
  ind <- which(res$threshold==th)
  res$raw_spearman_q_BH_6_pairs[ind] <- p.adjust(res$raw_spearman_p[ind],method="BH")
  res$HC3_q_BH_6_pairs[ind] <- p.adjust(res$HC3_P[ind],method="BH")
}
writef(res,"01_CrossCellType_DonorLevel_Associations_R.csv")
writef(do.call(rbind,primary_dat),"02_HAAO_TXNRD1_PairedDonor_Data_R.csv")
writef(do.call(rbind,loo_rows),"03_HAAO_TXNRD1_LeaveOneDonorOut_R.csv")
logg("Paired-donor primary MIN20 n=",nrow(primary_dat$MIN20))
# Base R equivalent of R pipe avoided for compatibility: log primary summary below.
logg("Primary rho MIN20=",signif(res$raw_spearman_rho[res$threshold=="MIN20" & res$pair_id=="P01"],5))
logg("Primary rho MIN50=",signif(res$raw_spearman_rho[res$threshold=="MIN50" & res$pair_id=="P01"],5))

# STRICT protein-name mappings; no approximation, no broad pathway-as-protein matching.
combat <- readf("COMBAT_prot_omnibus.csv")
pamper <- readf("PAMPer_prot_omnibus.csv")
combat_c <- readf("COMBAT_prot_contrasts.csv")
pamper_c <- readf("PAMPer_prot_contrasts.csv")
stopifnot(nrow(combat)==457L,nrow(pamper)==1305L,nrow(genes)==59L)
fixname <- function(x) tolower(gsub("[[:space:]]+"," ",trimws(x)))
alias <- c(HAAO="3-hydroxyanthranilate 3,4-dioxygenase",
  KYNU="Kynureninase",NAMPT="Nicotinamide phosphoribosyltransferase",
  CD38="ADP-ribosyl cyclase/cyclic ADP-ribose hydrolase 1",
  BST1="ADP-ribosyl cyclase/cyclic ADP-ribose hydrolase 2",
  SIRT2="NAD-dependent protein deacetylase sirtuin-2",
  PRDX5="Peroxiredoxin-5, mitochondrial",
  PGD="6-phosphogluconate dehydrogenase, decarboxylating")
covered <- vector("list",nrow(genes));effects <- list();ie <- 0L
for (i in seq_len(nrow(genes))) {
  gene <- genes$gene_symbol[i]
  ci <- which(fixname(combat$feature_id)==fixname(gene))
  pname <- if(gene %in% names(alias)) unname(alias[gene]) else NA_character_
  pi <- if(!is.na(pname)) which(fixname(pamper$feature_id)==fixname(pname)) else integer(0)
  if(length(ci)>1L || length(pi)>1L)stop("Ambiguous protein identity mapping: ",gene)
  cc <- length(ci)==1L;pc <- length(pi)==1L
  covered[[i]] <- data.frame(gene_symbol=gene,module=genes$module[i],
    COMBAT_measured=cc,PAMPer_measured=pc,
    COMBAT_feature_id=if(cc)combat$feature_id[ci] else "",
    PAMPer_feature_id=if(pc)pamper$feature_id[pi] else "",
    coverage_class=if(cc && pc) "both" else if(cc)"COMBAT_only" else if(pc)"PAMPer_only" else "no_strict_name_match",
    source_note="Frozen Result1_all_tables.xlsx; direct assay feature ID match only",stringsAsFactors=FALSE)
  for (src in c("COMBAT","PAMPer")) {
    if((src=="COMBAT" && !cc) || (src=="PAMPer" && !pc))next
    feat <- if(src=="COMBAT")combat$feature_id[ci] else pamper$feature_id[pi]
    tab <- if(src=="COMBAT")combat_c else pamper_c
    tt <- tab[fixname(tab$feature_id)==fixname(feat),]
    for (k in seq_len(nrow(tt))) {
      ie <- ie+1L
      est <- as.numeric(tt$estimate[k]);qG <- as.numeric(tt$q_BH_global[k]);qW <- as.numeric(tt$q_BH_within_contrast[k])
      effects[[ie]] <- data.frame(gene_symbol=gene,module=genes$module[i],dataset=src,
        feature_id=feat,contrast=tt$contrast[k],estimate_log2=est,fold_change=2^est,
        global_BH_q=qG,within_BH_q=qW,both_FDR=(qG<0.05 && qW<0.05),stringsAsFactors=FALSE)
    }
  }
}
coverage <- do.call(rbind,covered)
writef(coverage,"05_Result4_59Gene_Trauma_Proteomics_Strict_Coverage_R.csv")
writef(do.call(rbind,effects),"06_Strictly_Mapped_Trauma_Protein_Contrasts_R.csv")
stopifnot(sum(coverage$COMBAT_measured)==1L,
          sum(coverage$PAMPer_measured)==8L,
          sum(coverage$coverage_class!="no_strict_name_match")==9L)
logg("Direct matched trauma protein gene coverage 9/59 (COMBAT 1, PAMPer 8).")

# Minimal QC / reproducibility report; R script does not assert independent AD validation.
qc <- data.frame(check=c("MIN20 donor input","MIN20 donors","Cross-celltype comparisons",
  "Primary n MIN20","Primary n MIN50","Significant six-pair BH results",
  "Result4 core gene panel","COMBAT proteomics features","PAMPer SomaScan features",
  "Strict assay-identity gene union","Independent external AD cohorts"),
  observed=c(nrow(min20),length(unique(min20$donor_label)),6,
  nrow(primary_dat$MIN20),nrow(primary_dat$MIN50),
  sum(res$raw_spearman_q_BH_6_pairs<0.05 | res$HC3_q_BH_6_pairs<0.05),
  nrow(genes),nrow(combat),nrow(pamper),
  sum(coverage$coverage_class!="no_strict_name_match"),0),
  expected=c(11682,33,6,33,31,0,59,457,1305,9,0),stringsAsFactors=FALSE)
qc$status <- ifelse(qc$observed==qc$expected,"PASS","FAIL")
writef(qc,"10_Stage5_4_R_QC.csv")
if(any(qc$status!="PASS"))stop("Stage 5.4 source audit QC failure; inspect 10_Stage5_4_R_QC.csv")
logg("Completed; no significant cross-cell-type HAAO-TXNRD1 coordination; external AD datasets not yet analysed.")
logg("All reproduction tables saved under: ", OUT)
