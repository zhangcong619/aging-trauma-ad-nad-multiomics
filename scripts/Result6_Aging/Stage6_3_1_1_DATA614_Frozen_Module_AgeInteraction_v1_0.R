# Result 6 | Stage 6.3.1.1 | Frozen DATA614 M01/M02 age-by-diagnosis
# Read-only follow-up. Does not refit 607 features, rebuild modules, or infer NAD identity.
# Place THIS file in @AD8_ROOT@ and source from RStudio.
options(stringsAsFactors = FALSE, scipen = 999)
ROOT <- "@AD8_ROOT@"
TAG <- "Stage6_3_1_1_DATA614_Frozen_Module_AgeInteraction_v1_0"
OUT <- file.path(ROOT, "Result6_Aging_Associated_Modulation", TAG)
for (d in c("00_input_audit", "01_primary", "02_sensitivity", "03_figures", "04_report")) {
  dir.create(file.path(OUT, d), recursive = TRUE, showWarnings = FALSE)
}
LOG <- file.path(OUT, "04_report", "EXECUTION_LOG.txt")
log_message <- function(...) {
  line <- paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " | ", paste(..., collapse = ""))
  cat(line, "\n"); cat(line, "\n", file = LOG, append = TRUE)
}
write_table <- function(x, subdir, filename) {
  write.csv(x, file.path(OUT, subdir, filename), row.names = FALSE, na = "")
}
score_path <- file.path(ROOT, "Result2_AD_Global_Metabolic_Remodeling",
  "Stage1_3_1_ModuleScore_Correction", "01_CORRECTED_SCORE_TABLES",
  "DATA614_CORRECTED_PROJECTED_MODULE_SCORES_WIDE.csv")
prior <- file.path(ROOT, "Result6_Aging_Associated_Modulation",
  "Stage6_3_1_DATA614_AgeByDiagnosis_HC3_v1_0_1")
order_path <- file.path(prior, "00_input_gate", "02_VERIFIED_SAMPLE_ORDER.csv")
prior_result <- file.path(prior, "01_primary_all607", "01_AGE_BY_DIAGNOSIS_HC3_607FEATURES.csv")
for (p in c(score_path, order_path, prior_result)) {
  if (!file.exists(p)) stop("Required frozen input missing: ", p)
}
log_message("START | Reuse ONLY the frozen corrected M01/M02 scores; primary 607-feature HC3 is not rerun")
score <- read.csv(score_path, check.names = FALSE)
meta <- read.csv(order_path, check.names = FALSE)
feature_result <- read.csv(prior_result, check.names = FALSE)
score_cols <- c("M01_projected_score_SD", "M02_projected_score_SD")
required_score <- c("sample_id", "diagnosis_std", "Age", "Sex", score_cols)
required_meta <- c("sample_id", "diagnosis", "Age", "Sex")
if (!all(required_score %in% names(score))) {
  stop("Frozen corrected score file lacks: ", paste(setdiff(required_score, names(score)), collapse = ", "))
}
if (!all(required_meta %in% names(meta))) stop("Stage 6.3.1 verified sample order has unexpected columns")
if (nrow(score) != 212 || nrow(meta) != 212 || nrow(feature_result) != 607) {
  stop("Frozen dimensions are not 212 scores / 212 verified samples / 607 feature results")
}
score$sample_id <- as.character(score$sample_id)
meta$sample_id <- as.character(meta$sample_id)
if (anyDuplicated(score$sample_id) || anyDuplicated(meta$sample_id) ||
    !setequal(score$sample_id, meta$sample_id)) stop("Sample ID audit FAILED")
score <- score[match(meta$sample_id, score$sample_id), , drop = FALSE]
if (!identical(score$sample_id, meta$sample_id)) stop("Sample matching FAILED")
if (!all(is.finite(as.numeric(score$Age))) || !all(is.finite(as.numeric(meta$Age))) ||
    !isTRUE(all.equal(as.numeric(score$Age), as.numeric(meta$Age), tolerance = 1e-10))) {
  stop("Score age does not match verified Stage 6.3.1 age")
}
if (!identical(as.character(score$diagnosis_std), as.character(meta$diagnosis))) {
  stop("Score diagnosis does not match verified Stage 6.3.1 diagnosis")
}
if (!identical(tolower(trimws(as.character(score$Sex))),
               tolower(trimws(as.character(meta$Sex))))) {
  stop("Score sex does not match verified Stage 6.3.1 sex")
}
if (!all(is.finite(as.matrix(score[, score_cols, drop = FALSE])))) {
  stop("Missing or non-finite corrected module scores")
}
if (anyNA(feature_result$BH_FDR_607)) stop("Frozen 607-feature FDR summary is incomplete")
write_table(data.frame(check = c("sample_id", "Age", "diagnosis", "Sex", "primary_607", "module_column_names"),
    result = c("212/212 exact", "212/212 exact", "212/212 exact", "212/212 exact",
               sprintf("%s BH q<0.05; min q=%.6f", sum(feature_result$BH_FDR_607 < 0.05), min(feature_result$BH_FDR_607)),
               paste(score_cols, collapse = "; "))),
    "00_input_audit", "01_FROZEN_SOURCE_CROSSWALK.csv")
meta$diagnosis <- factor(as.character(meta$diagnosis), levels = c("Control", "MCI", "AD"))
meta$Sex <- factor(as.character(meta$Sex))
meta$Age <- as.numeric(meta$Age)
if (anyNA(meta$diagnosis) || anyNA(meta$Sex) || anyNA(meta$Age)) stop("Verified model covariates incomplete")
if (!identical(as.integer(table(meta$diagnosis)), c(20L, 89L, 103L))) stop("Group counts mismatch")
meta$age10 <- (meta$Age - 70) / 10
for (nm in score_cols) meta[[nm]] <- as.numeric(score[[nm]])
score_audit <- data.frame(module_id = c("M01", "M02"),
 n = nrow(score), mean = sapply(score_cols, function(x) mean(score[[x]])),
 sd = sapply(score_cols, function(x) sd(score[[x]])))
if (any(abs(score_audit$mean) > 0.001) || any(abs(score_audit$sd - 1) > 0.001)) {
  stop("Corrected module scores do not have the frozen cohort SD-scale properties")
}
write_table(score_audit, "00_input_audit", "02_FROZEN_SCORE_AUDIT.csv")

hc3_vcov <- function(fit) {
  M <- model.matrix(fit)
  if (fit$rank != ncol(M)) stop("Rank-deficient model")
  h <- as.numeric(hatvalues(fit)); e <- as.numeric(residuals(fit))
  if (any(!is.finite(h)) || any(h >= 1 - 1e-10)) stop("HC3 leverage invalid")
  inv <- solve(crossprod(M))
  u <- e / (1 - h)
  S <- crossprod(M * u)
  V <- inv %*% S %*% inv
  dimnames(V) <- list(colnames(M), colnames(M))
  V
}
lincom <- function(beta, V, names_and_weights, df) {
  L <- setNames(rep(0, length(beta)), names(beta))
  if (!all(names(names_and_weights) %in% names(beta))) stop("Required coefficient absent")
  L[names(names_and_weights)] <- as.numeric(names_and_weights)
  est <- sum(L * beta)
  se2 <- as.numeric(t(L) %*% V %*% L)
  if (!is.finite(se2) || se2 <= 0) stop("Invalid robust contrast variance")
  se <- sqrt(se2); crit <- qt(.975, df)
  c(estimate = est, lower95 = est - crit * se, upper95 = est + crit * se,
    SE_HC3 = se, P = 2 * pt(abs(est / se), df, lower.tail = FALSE))
}
fit_module <- function(sub, module_col, cohort_name) {
  dat <- data.frame(score = sub[[module_col]], diagnosis = droplevels(sub$diagnosis),
    age10 = sub$age10, Sex = droplevels(sub$Sex))
  dat$diagnosis <- factor(as.character(dat$diagnosis), levels = c("Control", "MCI", "AD"))
  fit <- lm(score ~ diagnosis * age10 + Sex, data = dat)
  V <- hc3_vcov(fit); b <- coef(fit); df <- df.residual(fit)
  terms <- c("diagnosisMCI:age10", "diagnosisAD:age10")
  if (!all(terms %in% names(b))) stop("Age-by-diagnosis coefficient names not found")
  bi <- b[terms]
  Vi <- V[terms, terms, drop = FALSE]
  W <- as.numeric(t(bi) %*% solve(Vi, bi))
  F_val <- W / 2
  P_val <- pf(F_val, 2, df, lower.tail = FALSE)
  slopes <- list(
    Control = lincom(b, V, c(age10 = 1), df),
    MCI = lincom(b, V, c(age10 = 1, `diagnosisMCI:age10` = 1), df),
    AD = lincom(b, V, c(age10 = 1, `diagnosisAD:age10` = 1), df))
  out <- data.frame(analysis = cohort_name, module_id = base::sub("_projected_score_SD", "", module_col,
     fixed = TRUE), n = nrow(dat), n_control = sum(dat$diagnosis == "Control"),
     n_mci = sum(dat$diagnosis == "MCI"), n_ad = sum(dat$diagnosis == "AD"),
     HC3_F = F_val, df_num = 2, df_denom = df, P_interaction = P_val,
     slope_control_SD_per_decade = slopes$Control["estimate"],
     slope_mci_SD_per_decade = slopes$MCI["estimate"],
     slope_ad_SD_per_decade = slopes$AD["estimate"],
     max_leverage = max(hatvalues(fit)), row.names = NULL)
  tab <- do.call(rbind, lapply(names(slopes), function(g) {
    x <- slopes[[g]]
    data.frame(analysis = cohort_name,
      module_id = base::sub("_projected_score_SD", "", module_col, fixed = TRUE),
      diagnosis = g, n = sum(dat$diagnosis == g),
      estimate_SD_per_decade = unname(x["estimate"]),
      CI95_lower = unname(x["lower95"]), CI95_upper = unname(x["upper95"]),
      P_slope_exploratory = unname(x["P"]))
  }))
  list(omnibus = out, slopes = tab)
}
subs <- list(primary_212 = meta,
  common_age60_80 = meta[meta$Age >= 60 & meta$Age <= 80, , drop = FALSE],
  omit_sample72 = meta[as.character(meta$sample_id) != "72", , drop = FALSE])
if (nrow(subs$common_age60_80) != 183 || nrow(subs$omit_sample72) != 211) {
  stop("Sensitivity sample count differs from frozen 183/211")
}
fit_rows <- list(); slope_rows <- list()
for (a in names(subs)) {
  for (nm in score_cols) {
    r <- fit_module(subs[[a]], nm, a)
    fit_rows[[paste(a, nm)]] <- r$omnibus
    slope_rows[[paste(a, nm)]] <- r$slopes
    log_message(a, " | ", nm, " | P=", signif(r$omnibus$P_interaction, 5))
  }
}
omni <- do.call(rbind, fit_rows)
slopes <- do.call(rbind, slope_rows)
omni$BH_FDR_2modules <- NA_real_
for (a in unique(omni$analysis)) {
  i <- omni$analysis == a
  omni$BH_FDR_2modules[i] <- p.adjust(omni$P_interaction[i], method = "BH")
}
omni$FDR_q05 <- omni$BH_FDR_2modules < 0.05
omni <- omni[order(match(omni$analysis, names(subs)), omni$module_id), ]
write_table(omni[omni$analysis == "primary_212", ], "01_primary", "01_FROZEN_MODULE_HC3_OMNIBUS.csv")
write_table(slopes[slopes$analysis == "primary_212", ], "01_primary", "02_MODULE_AGE_SLOPES_HC3.csv")
write_table(omni[omni$analysis != "primary_212", ], "02_sensitivity", "01_SENSITIVITY_HC3_OMNIBUS.csv")
write_table(slopes[slopes$analysis != "primary_212", ], "02_sensitivity", "02_SENSITIVITY_HC3_SLOPES.csv")
write_table(omni, "04_report", "01_ALL_MODEL_SUMMARY.csv")

# Optional plotting: failure to draw does not alter inferential result.
if (requireNamespace("ggplot2", quietly = TRUE)) {
  tryCatch({
    library(ggplot2)
    p <- ggplot(slopes, aes(x = estimate_SD_per_decade, y = diagnosis, color = diagnosis)) +
      geom_vline(xintercept = 0, color = "grey70", linetype = "dashed") +
      geom_errorbarh(aes(xmin = CI95_lower, xmax = CI95_upper), height = .13, linewidth = .6) +
      geom_point(size = 2.5) + facet_grid(module_id ~ analysis) +
      scale_color_manual(values = c(Control = "#3580A3", MCI = "#BE8A32", AD = "#9C5984")) +
      labs(x = "Age slope (projected-score SD per decade; HC3 95% CI)", y = NULL,
        subtitle = "Exploratory M01/M02 feature clusters, not NAD-specific biochemical pathways") +
      theme_bw(base_size = 10) + theme(legend.position = "none",
        strip.background = element_rect(fill = "#ECF0F5"), panel.grid.minor = element_blank())
    ggplot2::ggsave(file.path(OUT, "03_figures", "01_MODULE_AGE_SLOPES.pdf"),
      p, width = 12, height = 5, units = "in")
    ggplot2::ggsave(file.path(OUT, "03_figures", "01_MODULE_AGE_SLOPES_300dpi.png"),
      p, width = 12, height = 5, units = "in", dpi = 300, bg = "white")
    ggplot2::ggsave(file.path(OUT, "03_figures", "01_MODULE_AGE_SLOPES_600dpi.tiff"),
      p, width = 12, height = 5, units = "in", dpi = 600, compression = "lzw", bg = "white")
  }, error = function(e) log_message("PLOT WARNING (models completed): ", conditionMessage(e)))
} else log_message("No ggplot2 detected: plots skipped; CSV results available")
report <- c(
  "RESULT6 STAGE 6.3.1.1 | Frozen DATA614 M01/M02 age x diagnosis",
  paste0("Completed: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  "The primary 607-feature interaction screen had 0/607 features at BH q<0.05.",
  "These two projected-score tests were specified as exploratory follow-up analyses of frozen feature clusters.",
  "Scores are derived from the same 212 DATA614 samples, not an independent validation cohort.",
  "Clustering used covariate-adjusted residual correlations but these corrected scores are projections of original abundance.",
  "Module M01/M02 are feature co-variation clusters, NOT directly annotated NAD biochemical pathways.",
  "HC3 age x diagnosis tests are 2-df Wald F approximations; BH applied across 2 tests per analysis.",
  "Sensitivity 60-80 uses a subset of the same cohort; dropping sample 72 is an influence check.",
  "No module score is causal, flux-based, or direct NAD+ quantification.",
  "See 01_ALL_MODEL_SUMMARY.csv for FDR-adjusted results."
)
writeLines(report, file.path(OUT, "04_report", "02_INTERPRETATION_BOUNDARIES.txt"))
writeLines("COMPLETE", file.path(OUT, "04_report", "RUN_STATUS.txt"))
log_message("COMPLETE | Module follow-up, primary / overlap / sample72 sensitivity")
