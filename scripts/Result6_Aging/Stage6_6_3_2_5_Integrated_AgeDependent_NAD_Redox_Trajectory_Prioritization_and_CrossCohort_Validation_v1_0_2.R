# ============================================================================
# Stage 6.6.3.2.5 v1.0.2
# Integrated Age-dependent NAD+-Redox Trajectory Prioritization and
# Cross-cohort Validation
#
# Purpose:
#   Integrate frozen donor-level longitudinal GSE162806 results (Stage 6.6.3.2.4),
#   acute-phase cell-type age associations (Stage 6.6.3.2.3), corrected GSE11375
#   bulk age effects and age-by-injury effects (Stages 6.6.3.2.1/2), and the
#   frozen Result 5.1 module/candidate context plus full Result4 robust HC3 gene/module
#   model evidence (sheets 04/05), when the workbook is available.
#
# Important:
#   - No raw expression matrix is re-read.
#   - No upstream model is refit.
#   - No effect-size meta-analysis is performed across different compartments.
#   - Cross-cohort comparisons are directional/descriptive only.
#   - Result 5 decision-support scores are not meta-analytic statistics.
#   - Expression/protein abundance is not NAD concentration, enzyme activity,
#     redox ratio, or metabolic flux.
# ============================================================================

options(stringsAsFactors = FALSE, scipen = 999)
set.seed(20261125)

ROOT <- Sys.getenv("AD8_ROOT", unset = "@AD8_ROOT@")
R6 <- file.path(ROOT, "Result6_Aging_Associated_Modulation")

P21 <- file.path(R6, "Stage6_6_3_2_1_Robustness_Validation_and_Celltype_NAD_Remodeling_v1_0_1")
P22 <- file.path(R6, "Stage6_6_3_2_2_Age_by_Injury_Interaction_and_Targeted_NAD_Recovery_v1_0")
P23 <- file.path(R6, "Stage6_6_3_2_3_Original_Barcode_and_Targeted_NAD_Pseudobulk_v1_0")
P24 <- file.path(R6, "Stage6_6_3_2_4_DonorAware_Longitudinal_DE_AgeModified_NAD_Trajectories_v1_0")
OUT <- file.path(R6, "Stage6_6_3_2_5_Integrated_AgeDependent_NAD_Redox_Trajectory_Prioritization_and_CrossCohort_Validation_v1_0_2")

DIRS <- c("00_logs", "01_source_audit", "02_gene_evidence", "03_module_evidence",
          "04_cross_cohort", "05_prior_result5_context", "06_prioritization",
          "07_figures", "08_interpretation")
for (d in DIRS) dir.create(file.path(OUT, d), recursive = TRUE, showWarnings = FALSE)
LOG <- file.path(OUT, "00_logs", "RUN_LOG.txt")

logg <- function(...) {
  s <- paste(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), paste0(..., collapse = ""), sep = " | ")
  message(s)
  cat(s, "\n", file = LOG, append = TRUE)
}
need <- function(x, msg) if (!isTRUE(x)) stop(msg, call. = FALSE)
clean <- function(x) trimws(as.character(x))
num <- function(x) suppressWarnings(as.numeric(as.character(x)))
readf <- function(f) {
  need(file.exists(f), paste("Missing required input:", f))
  read.csv(f, check.names = FALSE, fileEncoding = "UTF-8-BOM")
}
writef <- function(x, rel) {
  f <- file.path(OUT, rel)
  dir.create(dirname(f), recursive = TRUE, showWarnings = FALSE)
  write.csv(x, f, row.names = FALSE, na = "", fileEncoding = "UTF-8")
  invisible(f)
}
md5one <- function(f) {
  z <- tryCatch(unname(tools::md5sum(f)), error = function(e) NA_character_)
  as.character(z)
}
sign_match <- function(a, b) {
  a <- num(a); b <- num(b)
  ifelse(is.finite(a) & is.finite(b) & a != 0 & b != 0, sign(a) == sign(b), NA)
}
collapse_unique <- function(x) {
  x <- unique(clean(x)); x <- x[!is.na(x) & nzchar(x)]
  if (!length(x)) "" else paste(x, collapse = ";")
}
first_finite <- function(x) {
  x <- num(x); x <- x[is.finite(x)]
  if (!length(x)) NA_real_ else x[1]
}
min_finite <- function(x) {
  x <- num(x); x <- x[is.finite(x)]
  if (!length(x)) NA_real_ else min(x)
}
bh_fixed <- function(p, n_planned) {
  p <- num(p); out <- rep(NA_real_, length(p)); ok <- is.finite(p)
  if (any(ok)) out[ok] <- p.adjust(p[ok], method = "BH", n = n_planned)
  out
}

status <- function(s, detail = "") {
  writef(data.frame(stage = "6.6.3.2.5 v1.0.2", status = s, detail = detail,
                    primary_cohorts = "GSE11375;GSE162806",
                    primary_celltypes = "T_cells;B_cells;NK_cells;Monocytes",
                    thresholds = "MIN20;MIN50"), "00_logs/STAGE_STATUS.csv")
  capture.output(sessionInfo(), file = file.path(OUT, "00_logs", "SESSION_INFO.txt"))
  logg("Stage status: ", s, if (nzchar(detail)) paste0(" | ", detail) else "")
}

tryCatch({
  logg("Stage 6.6.3.2.5 v1.0.2 started.")
  logg("Frozen-output integration only; no expression matrix read and no model refitting.")

  # ---- 1. Required frozen inputs ---------------------------------------------
  f <- c(
    P21_gene = file.path(P21, "05_modules", "FROZEN59_CORRECTED_GENE_RESULTS.csv"),
    P21_module = file.path(P21, "05_modules", "FROZEN_MODULE_HC3_ALL_MODELS.csv"),
    P21_panel = file.path(P21, "05_modules", "00_FROZEN59_VALIDATED_MAP.csv"),
    P22_interaction_gene = file.path(P22, "02_genes", "primary_SLOPES.csv"),
    P23_panel = file.path(P23, "01_identity", "02_FROZEN59_MAP.csv"),
    P23_acute_gene = file.path(P23, "03_age", "02_GENE_ASSOCIATIONS.csv"),
    P23_acute_module = file.path(P23, "03_age", "01_MODULE_ASSOCIATIONS.csv"),
    P23_age_map = file.path(P23, "01_identity", "03_DONOR_AGE_MAP.csv"),
    P24_paired_gene = file.path(P24, "02_paired_DE", "01_PRIMARY_GENE_PAIRED_DE.csv"),
    P24_paired_module = file.path(P24, "02_paired_DE", "03_PRIMARY_MODULE_PAIRED_DE.csv"),
    P24_age_gene = file.path(P24, "03_age_modification", "01_PRIMARY_GENE_AGE_MODIFIED_TRAJECTORIES.csv"),
    P24_age_module = file.path(P24, "03_age_modification", "02_PRIMARY_MODULE_AGE_MODIFIED_TRAJECTORIES.csv"),
    P24_key_trajectory = file.path(P24, "04_trajectories", "03_KEY_GENE_DONOR_TRAJECTORIES.csv"),
    P24_pair_audit = file.path(P24, "01_audit", "PAIRED_DONOR_SETS.csv")
  )
  missing <- names(f)[!file.exists(f)]
  need(!length(missing), paste("Required frozen inputs missing:", paste(missing, collapse = "; "),
                               ". Do not substitute older or invalidated outputs."))
  input_audit <- data.frame(input_id = names(f), path = unname(f), bytes = as.numeric(file.info(f)$size),
                            md5 = vapply(unname(f), md5one, character(1)), stringsAsFactors = FALSE)
  writef(input_audit, "01_source_audit/REQUIRED_INPUT_MANIFEST.csv")

  # ---- 2. Read and validate frozen panel -------------------------------------
  bulk_gene <- readf(f["P21_gene"])
  bulk_module <- readf(f["P21_module"])
  panel21 <- readf(f["P21_panel"])
  panel23 <- readf(f["P23_panel"])
  interaction <- readf(f["P22_interaction_gene"])
  acute_gene <- readf(f["P23_acute_gene"])
  acute_module <- readf(f["P23_acute_module"])
  donor_age <- readf(f["P23_age_map"])
  paired_gene <- readf(f["P24_paired_gene"])
  paired_module <- readf(f["P24_paired_module"])
  age_gene <- readf(f["P24_age_gene"])
  age_module <- readf(f["P24_age_module"])
  key_trajectory <- readf(f["P24_key_trajectory"])
  pair_audit <- readf(f["P24_pair_audit"])

  panel21$gene_symbol <- toupper(clean(panel21$gene_symbol)); panel23$gene_symbol <- toupper(clean(panel23$gene_symbol))
  panel21$module <- clean(panel21$module); panel23$module <- clean(panel23$module)
  need(nrow(panel21) == 59L && nrow(panel23) == 59L, "Frozen panel must contain exactly 59 genes in both source stages.")
  need(!anyDuplicated(panel21$gene_symbol) && !anyDuplicated(panel23$gene_symbol), "Duplicate gene symbols in frozen 59-gene map.")
  panel21 <- panel21[order(panel21$gene_symbol), ]; panel23 <- panel23[order(panel23$gene_symbol), ]
  need(identical(panel21$gene_symbol, panel23$gene_symbol) && identical(panel21$module, panel23$module),
       "Stage 6.6.3.2.1 and 6.6.3.2.3 frozen 59-gene maps differ.")
  expected_modules <- c("M1_DE_NOVO_TRP_KYNURENINE", "M2_PREISS_HANDLER_SALVAGE",
                        "M3_MITOCHONDRIAL_NAD_TRANSPORT", "M4_NADP_SYNTHESIS",
                        "M5_NAD_CONSUMPTION", "M6_REDOX_CONTEXT")
  module_sizes <- table(factor(panel21$module, levels = expected_modules))
  need(identical(as.integer(module_sizes), c(10L, 7L, 2L, 2L, 24L, 14L)),
       "Frozen six-module sizes changed; expected 10/7/2/2/24/14.")
  writef(data.frame(module = names(module_sizes), n_frozen_genes = as.integer(module_sizes)),
         "01_source_audit/FROZEN_MODULE_SIZE_AUDIT.csv")

  # ---- 3. GSE11375 age-only and age-by-injury effects -------------------------
  need(all(c("gene_symbol", "module", "logFC", "P.Value", "q_frozen59") %in% names(bulk_gene)),
       "GSE11375 frozen 59-gene age table schema mismatch.")
  bulk_gene$gene_symbol <- toupper(clean(bulk_gene$gene_symbol))
  need(nrow(bulk_gene) == 59L && !anyDuplicated(bulk_gene$gene_symbol),
       "GSE11375 corrected age table must have 59 unique genes.")
  bulk_gene <- bulk_gene[, c("gene_symbol", "module", "logFC", "P.Value", "q_frozen59")]
  names(bulk_gene) <- c("gene_symbol", "module", "GSE11375_trauma_age_beta_per10y",
                        "GSE11375_trauma_age_P", "GSE11375_trauma_age_q59")
  need(all(c("gene_symbol", "contrast", "logFC", "P.Value", "adj.P.Val") %in% names(interaction)),
       "GSE11375 primary_SLOPES schema mismatch.")
  interaction$gene_symbol <- toupper(clean(interaction$gene_symbol))
  int_gene_source <- interaction[clean(interaction$contrast) == "interaction", , drop = FALSE]
  int_gene_source <- int_gene_source[!duplicated(int_gene_source$gene_symbol), , drop = FALSE]
  int_idx <- match(panel21$gene_symbol, int_gene_source$gene_symbol)
  interaction_coverage <- data.frame(gene_symbol = panel21$gene_symbol,
                                     present_in_GSE11375_age_by_injury = !is.na(int_idx),
                                     stringsAsFactors = FALSE)
  writef(interaction_coverage, "01_source_audit/GSE11375_59_GENE_AGE_BY_INJURY_COVERAGE.csv")
  need(sum(!is.na(int_idx)) >= 50L,
       "Fewer than 50/59 frozen genes map to GSE11375 age-by-injury interaction results; inspect coverage audit.")
  int_gene <- data.frame(
    gene_symbol = panel21$gene_symbol,
    GSE11375_age_by_injury_beta_per10y = num(int_gene_source$logFC[int_idx]),
    GSE11375_age_by_injury_P = num(int_gene_source$P.Value[int_idx]),
    GSE11375_age_by_injury_q_global = num(int_gene_source$adj.P.Val[int_idx]),
    stringsAsFactors = FALSE
  )

  # ---- 4. GSE162806 acute (<4h) age associations ------------------------------
  req_acute <- c("threshold", "celltype", "contrast", "gene_symbol", "n_donors", "rho", "P", "q")
  need(all(req_acute %in% names(acute_gene)), "GSE162806 acute gene association schema mismatch.")
  acute_gene$gene_symbol <- toupper(clean(acute_gene$gene_symbol))
  acute_gene$celltype <- clean(acute_gene$celltype)
  primary_ct <- c("T_cells", "B_cells", "NK_cells", "Monocytes")
  acute <- acute_gene[acute_gene$threshold == 20 & clean(acute_gene$contrast) == "4h" &
                        acute_gene$celltype %in% primary_ct, , drop = FALSE]
  need(nrow(acute) > 0L, "No MIN20 acute-phase GSE162806 gene age associations found.")
  acute <- acute[, c("celltype", "gene_symbol", "n_donors", "rho", "P", "q")]
  names(acute) <- c("celltype", "gene_symbol", "GSE162806_acute_n_donors",
                   "GSE162806_acute_age_rho", "GSE162806_acute_age_P", "GSE162806_acute_age_q")
  need(!anyDuplicated(acute[c("celltype", "gene_symbol")]), "Duplicate acute celltype-gene rows.")

  # ---- 5. Stage 6.6.3.2.4 paired and age-modified results ---------------------
  paired_gene$gene_symbol <- toupper(clean(paired_gene$gene_symbol))
  age_gene$gene_symbol <- toupper(clean(age_gene$gene_symbol))
  paired_module$module <- clean(paired_module$module); age_module$module <- clean(age_module$module)
  paired_gene$celltype <- clean(paired_gene$celltype); age_gene$celltype <- clean(age_gene$celltype)
  paired_gene$contrast <- clean(paired_gene$contrast); age_gene$contrast <- clean(age_gene$contrast)
  paired_module$celltype <- clean(paired_module$celltype); age_module$celltype <- clean(age_module$celltype)
  paired_module$contrast <- clean(paired_module$contrast); age_module$contrast <- clean(age_module$contrast)
  paired_gene <- paired_gene[paired_gene$analysis_scope == "PRIMARY" & paired_gene$celltype %in% primary_ct, , drop = FALSE]
  age_gene <- age_gene[age_gene$analysis_scope == "PRIMARY" & age_gene$celltype %in% primary_ct, , drop = FALSE]
  paired_module <- paired_module[paired_module$analysis_scope == "PRIMARY" & paired_module$celltype %in% primary_ct, , drop = FALSE]
  age_module <- age_module[age_module$analysis_scope == "PRIMARY" & age_module$celltype %in% primary_ct, , drop = FALSE]
  need(setequal(unique(paired_gene$threshold), c(20, 50)) && setequal(unique(age_gene$threshold), c(20, 50)),
       "Stage 6.6.3.2.4 MIN20/MIN50 gene outputs missing.")
  need(setequal(unique(paired_gene$contrast), c("24h_minus_4h", "72h_minus_4h", "72h_minus_24h")),
       "Stage 6.6.3.2.4 paired contrasts changed.")
  need(!anyDuplicated(paired_gene[c("threshold", "celltype", "contrast", "gene_symbol")]),
       "Duplicate primary gene-paired result keys in Stage 6.6.3.2.4.")
  need(!anyDuplicated(age_gene[c("threshold", "celltype", "contrast", "gene_symbol")]),
       "Duplicate primary gene age-modifier result keys in Stage 6.6.3.2.4.")
  need(!anyDuplicated(paired_module[c("threshold", "celltype", "contrast", "module")]),
       "Duplicate primary module-paired result keys in Stage 6.6.3.2.4.")
  need(!anyDuplicated(age_module[c("threshold", "celltype", "contrast", "module")]),
       "Duplicate primary module age-modifier result keys in Stage 6.6.3.2.4.")
  for (th in c(20, 50)) {
    need(sum(paired_gene$threshold == th) == 708L && sum(age_gene$threshold == th) == 708L,
         paste("Expected 708 planned gene rows at threshold", th))
    need(sum(paired_module$threshold == th) == 72L && sum(age_module$threshold == th) == 72L,
         paste("Expected 72 planned module rows at threshold", th))
  }
  need(all(paired_gene$gene_symbol %in% panel21$gene_symbol), "Stage 6.6.3.2.4 contains genes outside the frozen 59-gene panel.")

  # Recompute planned-family BH for Wilcoxon and HC3 p-values, which were not
  # supplied as adjusted columns in Stage 6.6.3.2.4. Each threshold has 708
  # planned primary gene tests (4 cell types x 59 genes x 3 contrasts).
  paired_gene$q_paired_wilcox_recalc <- NA_real_
  age_gene$q_age_HC3_recalc <- NA_real_
  for (th in c(20, 50)) {
    ii <- which(paired_gene$threshold == th)
    paired_gene$q_paired_wilcox_recalc[ii] <- bh_fixed(paired_gene$P_paired_wilcox[ii], 4L * 59L * 3L)
    jj <- which(age_gene$threshold == th)
    age_gene$q_age_HC3_recalc[jj] <- bh_fixed(age_gene$P_age_HC3[jj], 4L * 59L * 3L)
  }
  paired_module$q_paired_wilcox_recalc <- NA_real_
  age_module$q_age_HC3_recalc <- NA_real_
  for (th in c(20, 50)) {
    ii <- which(paired_module$threshold == th)
    paired_module$q_paired_wilcox_recalc[ii] <- bh_fixed(paired_module$P_paired_wilcox[ii], 4L * 6L * 3L)
    jj <- which(age_module$threshold == th)
    age_module$q_age_HC3_recalc[jj] <- bh_fixed(age_module$P_age_HC3[jj], 4L * 6L * 3L)
  }

  # Check MIN20/MIN50 direction and parametric-FDR concordance for each
  # celltype x contrast x gene. These are sensitivity thresholds, not cohorts.
  g20 <- paired_gene[paired_gene$threshold == 20, , drop = FALSE]
  g50 <- paired_gene[paired_gene$threshold == 50, , drop = FALSE]
  sens <- merge(g20[, c("celltype", "contrast", "gene_symbol", "mean_delta_logCPM", "q_paired_t_primary", "P_paired_wilcox", "q_paired_wilcox_recalc")],
                g50[, c("celltype", "contrast", "gene_symbol", "mean_delta_logCPM", "q_paired_t_primary", "P_paired_wilcox", "q_paired_wilcox_recalc")],
                by = c("celltype", "contrast", "gene_symbol"), suffixes = c("_MIN20", "_MIN50"), all = TRUE)
  sens$MIN20_MIN50_same_direction <- sign_match(sens$mean_delta_logCPM_MIN20, sens$mean_delta_logCPM_MIN50)
  sens$paired_t_FDR_both_thresholds <- sens$q_paired_t_primary_MIN20 < 0.05 & sens$q_paired_t_primary_MIN50 < 0.05
  sens$Wilcoxon_nominal_both_thresholds <- sens$P_paired_wilcox_MIN20 < 0.05 & sens$P_paired_wilcox_MIN50 < 0.05
  sens$Wilcoxon_FDR_both_thresholds <- sens$q_paired_wilcox_recalc_MIN20 < 0.05 & sens$q_paired_wilcox_recalc_MIN50 < 0.05
  writef(sens, "02_gene_evidence/MIN20_MIN50_GENE_SENSITIVITY_CONCORDANCE.csv")

  # ---- 6. Integrated gene evidence ledger ------------------------------------
  # The Stage6.6.3.2.4 age-modification CSV is the same frozen row-level
  # result table with age fields retained. Import only its separately
  # recalculated HC3-family q-value to avoid duplicate/suffixed columns.
  age_hc3_gene <- age_gene[, c("threshold", "celltype", "contrast", "gene_symbol", "q_age_HC3_recalc")]
  need(!anyDuplicated(age_hc3_gene[c("threshold", "celltype", "contrast", "gene_symbol")]),
       "Duplicate Stage6.6.3.2.4 gene age-modification keys.")
  g <- merge(paired_gene, age_hc3_gene,
             by = c("threshold", "celltype", "contrast", "gene_symbol"),
             all.x = TRUE, sort = FALSE)
  # Restore sensitivity fields to each threshold row.
  g <- merge(g, sens[, c("celltype", "contrast", "gene_symbol", "MIN20_MIN50_same_direction",
                         "paired_t_FDR_both_thresholds", "Wilcoxon_nominal_both_thresholds",
                         "Wilcoxon_FDR_both_thresholds")],
             by = c("celltype", "contrast", "gene_symbol"), all.x = TRUE, sort = FALSE)
  g <- merge(g, acute, by = c("celltype", "gene_symbol"), all.x = TRUE, sort = FALSE)
  g <- merge(g, bulk_gene, by = "gene_symbol", all.x = TRUE, sort = FALSE)
  g <- merge(g, int_gene, by = "gene_symbol", all.x = TRUE, sort = FALSE)
  g$baseline_age_direction_match <- sign_match(g$GSE162806_acute_age_rho, g$GSE11375_trauma_age_beta_per10y)
  g$age_modified_trajectory_direction_match <- sign_match(g$age_beta_per_10y, g$GSE11375_age_by_injury_beta_per10y)
  g$longitudinal_paired_t_FDR <- num(g$q_paired_t_primary) < 0.05
  g$longitudinal_Wilcoxon_nominal <- num(g$P_paired_wilcox) < 0.05
  g$longitudinal_Wilcoxon_FDR_recalculated <- num(g$q_paired_wilcox_recalc) < 0.05
  g$age_modifier_nominal_dual_method <- num(g$P_age_permutation) < 0.05 & num(g$P_age_HC3) < 0.05 &
    num(g$age_beta_HC3_low) * num(g$age_beta_HC3_high) > 0
  g$age_modifier_FDR_permutation <- num(g$q_age_perm_primary) < 0.05
  g$age_modifier_FDR_HC3_recalculated <- num(g$q_age_HC3_recalc) < 0.05
  g$age_modifier_sensitivity_direction_consistent <-
    num(g$LOO_same_sign) >= 0.8 & sign_match(g$age_beta_per_10y, g$male_age_beta_per_10y) %in% TRUE &
    sign_match(g$age_beta_per_10y, g$exclude_MM3040_beta_per_10y) %in% TRUE
  g$GSE11375_trauma_age_nominal <- num(g$GSE11375_trauma_age_P) < 0.05
  g$GSE11375_trauma_age_FDR59 <- num(g$GSE11375_trauma_age_q59) < 0.05
  g$GSE11375_age_injury_nominal <- num(g$GSE11375_age_by_injury_P) < 0.05
  g$GSE11375_age_injury_FDR_global <- num(g$GSE11375_age_by_injury_q_global) < 0.05
  g$gene_module <- panel21$module[match(g$gene_symbol, panel21$gene_symbol)]
  writef(g, "02_gene_evidence/01_INTEGRATED_GENE_EVIDENCE_LEDGER.csv")

  # ---- 7. Module-level evidence ledger ---------------------------------------
  need(all(c("model", "module", "estimate", "p_HC3", "q", "conf_low", "conf_high") %in% names(bulk_module)),
       "GSE11375 module HC3 table schema mismatch.")
  bulk_module$module <- clean(bulk_module$module)
  bulk_age_module <- bulk_module[clean(bulk_module$model) == "corrected_primary", , drop = FALSE]
  bulk_int_module <- bulk_module[clean(bulk_module$model) == "age_by_injury_overlap", , drop = FALSE]
  bulk_age_module <- bulk_age_module[, c("module", "estimate", "p_HC3", "q", "conf_low", "conf_high")]
  names(bulk_age_module) <- c("module", "GSE11375_module_trauma_age_beta_per10y", "GSE11375_module_trauma_age_P_HC3",
                              "GSE11375_module_trauma_age_q6", "GSE11375_module_trauma_age_CI_low", "GSE11375_module_trauma_age_CI_high")
  bulk_int_module <- bulk_int_module[, c("module", "estimate", "p_HC3", "q", "conf_low", "conf_high")]
  names(bulk_int_module) <- c("module", "GSE11375_module_age_by_injury_beta_per10y", "GSE11375_module_age_by_injury_P_HC3",
                              "GSE11375_module_age_by_injury_q6", "GSE11375_module_age_by_injury_CI_low", "GSE11375_module_age_by_injury_CI_high")
  need(nrow(bulk_age_module) == 6L && nrow(bulk_int_module) == 6L,
       "GSE11375 module age or age-by-injury table must contain all six frozen modules.")

  # The frozen Stage 6.6.3.2.3 module-association export stores the
  # BH-adjusted age-association column as q_P (not q; the gene table uses q).
  # Normalize that source-specific name explicitly and preserve the original
  # value without recalculating or altering any p/q statistics.
  req_acute_module <- c("threshold", "celltype", "contrast", "module", "n_donors",
                        "n_genes", "eligible", "rho", "P")
  need(all(req_acute_module %in% names(acute_module)),
       paste0("GSE162806 acute module association schema mismatch. Required: ",
              paste(req_acute_module, collapse = ", "), "; observed: ",
              paste(names(acute_module), collapse = ", ")))
  acute_module_q_source <- if ("q_P" %in% names(acute_module)) {
    "q_P"
  } else if ("q" %in% names(acute_module)) {
    "q"
  } else {
    NA_character_
  }
  need(!is.na(acute_module_q_source),
       paste0("GSE162806 acute module association adjusted-P column missing. ",
              "Expected q_P (current frozen source schema) or q; observed: ",
              paste(names(acute_module), collapse = ", ")))
  acute_module$module <- clean(acute_module$module)
  acute_module$celltype <- clean(acute_module$celltype)
  acute_m <- acute_module[acute_module$threshold == 20 & clean(acute_module$contrast) == "4h" &
                            acute_module$celltype %in% primary_ct, , drop = FALSE]
  acute_m <- acute_m[, c("celltype", "module", "n_donors", "n_genes", "eligible", "rho", "P",
                          acute_module_q_source), drop = FALSE]
  names(acute_m) <- c("celltype", "module", "GSE162806_acute_n_donors", "GSE162806_acute_n_genes",
                     "GSE162806_acute_module_eligible", "GSE162806_acute_age_rho", "GSE162806_acute_age_P", "GSE162806_acute_age_q")
  acute_m$GSE162806_acute_age_q <- num(acute_m$GSE162806_acute_age_q)
  writef(data.frame(source_file = basename(f["P23_acute_module"]),
                    source_q_column = acute_module_q_source,
                    standardized_output_column = "GSE162806_acute_age_q",
                    n_source_rows = nrow(acute_module), n_selected_MIN20_primary_rows = nrow(acute_m),
                    note = "Source adjusted-P values retained unchanged; q_P is the frozen Stage 6.6.3.2.3 module-table field."),
         "01_source_audit/ACUTE_MODULE_Q_COLUMN_MAPPING.csv")
  logg("Acute module adjusted-P field mapped: ", acute_module_q_source,
       " -> GSE162806_acute_age_q; selected rows=", nrow(acute_m))

  age_hc3_module <- age_module[, c("threshold", "celltype", "contrast", "module", "q_age_HC3_recalc")]
  need(!anyDuplicated(age_hc3_module[c("threshold", "celltype", "contrast", "module")]),
       "Duplicate Stage6.6.3.2.4 module age-modification keys.")
  m <- merge(paired_module, age_hc3_module,
             by = c("threshold", "celltype", "contrast", "module"),
             all.x = TRUE, sort = FALSE)
  m <- merge(m, acute_m, by = c("celltype", "module"), all.x = TRUE, sort = FALSE)
  m <- merge(m, bulk_age_module, by = "module", all.x = TRUE, sort = FALSE)
  m <- merge(m, bulk_int_module, by = "module", all.x = TRUE, sort = FALSE)
  m$baseline_module_direction_match <- sign_match(m$GSE162806_acute_age_rho, m$GSE11375_module_trauma_age_beta_per10y)
  m$trajectory_module_direction_match <- sign_match(m$age_beta_per_10y, m$GSE11375_module_age_by_injury_beta_per10y)
  m$module_paired_t_FDR <- num(m$q_paired_t_primary) < 0.05
  m$module_Wilcoxon_nominal <- num(m$P_paired_wilcox) < 0.05
  m$module_Wilcoxon_FDR_recalculated <- num(m$q_paired_wilcox_recalc) < 0.05
  m$module_age_modifier_nominal_dual_method <- num(m$P_age_permutation) < 0.05 & num(m$P_age_HC3) < 0.05 &
    num(m$age_beta_HC3_low) * num(m$age_beta_HC3_high) > 0
  m$module_age_modifier_FDR <- num(m$q_age_perm_primary) < 0.05
  writef(m, "03_module_evidence/01_INTEGRATED_MODULE_EVIDENCE_LEDGER.csv")

  # ---- 8. Cross-cohort directional concordance summaries --------------------
  # Direction-only comparisons: bulk whole blood vs PBMC cell-type pseudobulk.
  # No pooled effect sizes, meta-analysis, or replication p-values are calculated.
  base_cc <- merge(acute, bulk_gene, by = "gene_symbol", all = FALSE, sort = FALSE)
  base_cc$gene_module <- panel21$module[match(base_cc$gene_symbol, panel21$gene_symbol)]
  base_cc$contrast <- "acute_baseline"
  base_cc$comparison_type <- "Baseline age direction: GSE11375 trauma slope vs GSE162806 acute (<4h) cell-type rho"
  base_cc$bulk_direction <- sign(num(base_cc$GSE11375_trauma_age_beta_per10y))
  base_cc$cell_direction <- sign(num(base_cc$GSE162806_acute_age_rho))
  base_cc$direction_match <- sign_match(base_cc$GSE162806_acute_age_rho, base_cc$GSE11375_trauma_age_beta_per10y)
  traj_cc <- g[g$threshold == 20, , drop = FALSE]
  traj_cc$comparison_type <- paste0("Age-modified trajectory direction: GSE11375 age x injury slope vs GSE162806 ", traj_cc$contrast, " age slope")
  traj_cc$bulk_direction <- sign(num(traj_cc$GSE11375_age_by_injury_beta_per10y))
  traj_cc$cell_direction <- sign(num(traj_cc$age_beta_per_10y))
  traj_cc$direction_match <- sign_match(traj_cc$age_beta_per_10y, traj_cc$GSE11375_age_by_injury_beta_per10y)
  keep_cc <- c("comparison_type", "celltype", "contrast", "gene_symbol", "gene_module",
               "GSE11375_trauma_age_beta_per10y", "GSE11375_trauma_age_P", "GSE11375_trauma_age_q59",
               "GSE162806_acute_age_rho", "GSE162806_acute_age_P", "GSE162806_acute_age_q",
               "GSE11375_age_by_injury_beta_per10y", "GSE11375_age_by_injury_P", "GSE11375_age_by_injury_q_global",
               "age_beta_per_10y", "P_age_permutation", "q_age_perm_primary", "P_age_HC3",
               "bulk_direction", "cell_direction", "direction_match")
  base_cc_out <- base_cc[, intersect(keep_cc, names(base_cc)), drop = FALSE]
  traj_cc_out <- traj_cc[, intersect(keep_cc, names(traj_cc)), drop = FALSE]
  all_cc_cols <- unique(c(names(base_cc_out), names(traj_cc_out)))
  for (nm in setdiff(all_cc_cols, names(base_cc_out))) base_cc_out[[nm]] <- NA
  for (nm in setdiff(all_cc_cols, names(traj_cc_out))) traj_cc_out[[nm]] <- NA
  base_cc_out <- base_cc_out[, all_cc_cols, drop = FALSE]
  traj_cc_out <- traj_cc_out[, all_cc_cols, drop = FALSE]
  cross_long <- rbind(base_cc_out, traj_cc_out)
  writef(cross_long, "04_cross_cohort/01_GENE_DIRECTIONAL_CONCORDANCE_LEDGER.csv")

  # Explicit grouping avoids a test that assumes genes are independent.
  sum_rows <- list(); si <- 0L
  for (ct in primary_ct) {
    for (mod in expected_modules) {
      for (kind in c("baseline", "trajectory")) {
        if (kind == "baseline") {
          x <- base_cc[base_cc$celltype == ct & base_cc$gene_module == mod, , drop = FALSE]
          contrast_label <- "acute_baseline"
        } else {
          x <- traj_cc[traj_cc$celltype == ct & traj_cc$gene_module == mod, , drop = FALSE]
          contrast_label <- "all_longitudinal_contrasts_separately_listed_in_ledger"
        }
        ok <- !is.na(x$direction_match)
        si <- si + 1L
        sum_rows[[si]] <- data.frame(comparison = kind, celltype = ct, module = mod,
          contrast_scope = contrast_label, n_compared = sum(ok),
          n_same_direction = sum(x$direction_match[ok] %in% TRUE),
          proportion_same_direction = if (sum(ok)) mean(x$direction_match[ok] %in% TRUE) else NA_real_,
          genes_compared = collapse_unique(x$gene_symbol[ok]),
          interpretation = "Descriptive sign concordance only; different compartments/designs; genes are not independent replicates.",
          stringsAsFactors = FALSE)
      }
    }
  }
  writef(do.call(rbind, sum_rows), "04_cross_cohort/02_DIRECTION_CONCORDANCE_SUMMARY.csv")

  # Module-level cross-cohort direction summary; baseline is counted once per
  # celltype/module, while trajectory comparisons remain separated by contrast.
  module_cc_rows <- list(); mi <- 0L
  m20_cc <- m[m$threshold == 20, , drop = FALSE]
  for (ct in primary_ct) {
    for (mod in expected_modules) {
      for (kind in c("baseline", "trajectory")) {
        if (kind == "baseline") {
          x <- m20_cc[m20_cc$celltype == ct & m20_cc$module == mod & m20_cc$contrast == "24h_minus_4h", , drop = FALSE]
          vv <- x$baseline_module_direction_match
          contrast_label <- "acute_baseline"
        } else {
          x <- m20_cc[m20_cc$celltype == ct & m20_cc$module == mod, , drop = FALSE]
          vv <- x$trajectory_module_direction_match
          contrast_label <- "24h_minus_4h;72h_minus_4h;72h_minus_24h"
        }
        ok <- !is.na(vv)
        mi <- mi + 1L
        module_cc_rows[[mi]] <- data.frame(comparison = kind, celltype = ct, module = mod,
          contrast_scope = contrast_label, n_compared = sum(ok),
          n_same_direction = sum(vv[ok] %in% TRUE),
          proportion_same_direction = if (sum(ok)) mean(vv[ok] %in% TRUE) else NA_real_,
          n_genes_used = if (nrow(x)) first_finite(x$n_genes_used) else NA_real_,
          interpretation = "Descriptive module-score direction only; no cross-cohort effect-size pooling.",
          stringsAsFactors = FALSE)
      }
    }
  }
  writef(do.call(rbind, module_cc_rows), "04_cross_cohort/03_MODULE_DIRECTION_CONCORDANCE_SUMMARY.csv")

  # ---- 9. Optional frozen Result 5.1 context import ---------------------------
  # Result 5.1 is the frozen module/evidence registry. Later Stage 5.3.3 v1.2.0
  # was explicitly marked REVISED DRAFT - NOT FROZEN in its Run_Summary and is
  # therefore not imported as a frozen evidence source here.
  stage51_hits <- list.files(ROOT, pattern = "^Stage5_1_CrossDisease_Molecular_Evidence_Registry_v1_0(\\([0-9]+\\))?\\.xlsx$",
                             recursive = TRUE, full.names = TRUE, ignore.case = FALSE)
  stage51_path <- NA_character_; stage51_status <- "NOT_FOUND_OPTIONAL"
  stage51_module_context <- data.frame()
  stage51_candidate_context <- data.frame()
  stage51_gene_robust <- data.frame()
  stage51_module_robust <- data.frame()
  robust_gene_context <- data.frame()
  robust_module_context <- data.frame()
  stage51_evidence_context <- data.frame()
  stage51_crosswalk <- data.frame()
  stage51_md5 <- NA_character_
  if (length(stage51_hits)) {
    hh <- vapply(stage51_hits, md5one, character(1))
    if (length(unique(hh[!is.na(hh)])) == 1L) {
      stage51_path <- stage51_hits[1]; stage51_md5 <- md5one(stage51_path)
      reader <- if (requireNamespace("readxl", quietly = TRUE)) "readxl" else if (requireNamespace("openxlsx", quietly = TRUE)) "openxlsx" else "NONE"
      if (reader == "NONE") {
        stage51_status <- "FOUND_BUT_NO_READXL_OR_OPENXLSX"
      } else {
        read_sheet <- function(path, sheet) {
          if (reader == "readxl") {
            as.data.frame(readxl::read_excel(path, sheet = sheet))
          } else {
            as.data.frame(openxlsx::read.xlsx(path, sheet = sheet, check.names = FALSE))
          }
        }
        expected_sheets <- c("01_Result3_Evidence_Units", "02_Result3_Module_Scores",
                             "03_Result4_Candidate_Robustness",
                             "04_Result4_Robust_Gene_Models_H",
                             "05_Result4_Robust_Module_Models",
                             "09_R3_R4_Module_Crosswalk",
                             "10_Integrated_Module_Context")
        sheet_names <- if (reader == "readxl") readxl::excel_sheets(stage51_path) else openxlsx::getSheetNames(stage51_path)
        if (!all(expected_sheets %in% sheet_names)) {
          stage51_status <- "FOUND_BUT_REQUIRED_SHEETS_MISSING"
        } else {
          stage51_evidence_context <- read_sheet(stage51_path, "01_Result3_Evidence_Units")
          stage51_scores <- read_sheet(stage51_path, "02_Result3_Module_Scores")
          stage51_candidate_context <- read_sheet(stage51_path, "03_Result4_Candidate_Robustness")
          stage51_gene_robust <- read_sheet(stage51_path, "04_Result4_Robust_Gene_Models_H")
          stage51_module_robust <- read_sheet(stage51_path, "05_Result4_Robust_Module_Models")
          stage51_crosswalk <- read_sheet(stage51_path, "09_R3_R4_Module_Crosswalk")
          stage51_module_context <- read_sheet(stage51_path, "10_Integrated_Module_Context")
          need(all(c("R3_or_R4_module", "R4_module", "mapping_strength", "interpretation_boundary") %in% names(stage51_crosswalk)),
               "Stage5.1 Result3-to-Result4 crosswalk schema mismatch.")
          need(all(c("threshold", "pathology", "analysis_celltype", "feature", "vcov_type",
                     "inference_status", "min_category_n", "FDR_global_min_category_n_ge3") %in% names(stage51_gene_robust)),
               "Stage5.1 robust gene-model sheet schema mismatch.")
          need(all(c("threshold", "pathology", "analysis_celltype", "feature", "vcov_type",
                     "inference_status", "min_category_n", "FDR_global_min_category_n_ge3") %in% names(stage51_module_robust)),
               "Stage5.1 robust module-model sheet schema mismatch.")
          writef(stage51_evidence_context, "05_prior_result5_context/00_RESULT3_EVIDENCE_UNITS.csv")
          writef(stage51_scores, "05_prior_result5_context/00_RESULT3_MODULE_SCORES.csv")
          writef(stage51_crosswalk, "05_prior_result5_context/03_RESULT3_RESULT4_MODULE_CROSSWALK.csv")
          writef(stage51_module_context, "05_prior_result5_context/04_RESULT5_INTEGRATED_MODULE_CONTEXT.csv")
          writef(stage51_gene_robust, "05_prior_result5_context/06_RESULT4_ROBUST_GENE_MODELS_HC3_SOURCE.csv")
          writef(stage51_module_robust, "05_prior_result5_context/07_RESULT4_ROBUST_MODULE_MODELS_HC3_SOURCE.csv")
          stage51_status <- "IMPORTED_FROZEN_RESULT5_1_CONTEXT"
        }
      }
    } else {
      stage51_status <- "AMBIGUOUS_MULTIPLE_NONIDENTICAL_COPIES_NOT_IMPORTED"
    }
  }
  writef(data.frame(stage5_1_path = stage51_path, md5 = stage51_md5, status = stage51_status,
                    note = "Frozen Result5.1 context plus full Result4 robust HC3 gene/module model sheets 04/05; Stage5.3.3 revised draft not imported."),
         "05_prior_result5_context/RESULT5_1_IMPORT_STATUS.csv")

  # Canonical Result4 -> Result3 module crosswalk frozen in Stage5.1/5.2.
  module_map <- data.frame(
    module = expected_modules,
    R3_module = c("M2_Trp_Kyn", "M1_Salvage_NAM", NA_character_, "M4_Redox_context",
                  "M3_NAD_consumption", "M4_Redox_context"),
    crosswalk_strength = c("Strong pathway-level correspondence", "Strong pathway-level correspondence",
                           "No exact Result3 counterpart; retain as Result4-only context",
                           "Partial correspondence", "Strong pathway-level correspondence",
                           "Partial correspondence"),
    stringsAsFactors = FALSE
  )
  if (stage51_status == "IMPORTED_FROZEN_RESULT5_1_CONTEXT") {
    need(all(c("R3_module", "base_score", "strict_score", "permissive_score", "base_rank") %in% names(stage51_scores)),
         "Stage5.1 Result3 module score sheet schema mismatch.")
    need(all(c("module", "source_unit") %in% names(stage51_evidence_context)),
         "Stage5.1 Result3 evidence-unit sheet schema mismatch.")
    need(all(c("gene_symbol", "pathology", "analysis_celltype", "FDR_global_MIN20", "FDR_global_MIN50",
               "FDR_categorical_candidate_set_MIN20", "FDR_categorical_candidate_set_MIN50") %in% names(stage51_candidate_context)),
         "Stage5.1 Result4 candidate robustness sheet schema mismatch.")
    stage51_evidence_context$module <- clean(stage51_evidence_context$module)
    ev_split <- split(stage51_evidence_context, stage51_evidence_context$module)
    ev_sum <- do.call(rbind, lapply(names(ev_split), function(k) {
      x <- ev_split[[k]]
      data.frame(R3_module = k, n_evidence_rows = nrow(x), n_unique_source_units = length(unique(clean(x$source_unit))),
                 source_units = collapse_unique(x$source_unit), stringsAsFactors = FALSE)
    }))
    stage51_scores$R3_module <- clean(stage51_scores$R3_module)
    stage51_module_context$R3_module <- clean(stage51_module_context$R3_module)
    writef(ev_sum, "05_prior_result5_context/05_RESULT3_EVIDENCE_UNIT_COUNTS.csv")
    module_context <- merge(module_map, stage51_scores, by = "R3_module", all.x = TRUE, sort = FALSE)
    module_context <- merge(module_context, stage51_module_context, by = "R3_module", all.x = TRUE,
                            suffixes = c("_score", "_integrated"), sort = FALSE)

    # Full Result4 robust HC3 models (sheets 04/05) are separate from the
    # 19-gene selected-candidate table (sheet 03). Retain only global BH support
    # that also survives the minimum-category-n >= 3 restriction.
    summarise_r4_robust <- function(dat) {
      x <- dat
      x <- x[toupper(clean(x$vcov_type)) == "HC3" &
               toupper(clean(x$inference_status)) == "SUCCESS", , drop = FALSE]
      x$feature_key <- toupper(clean(x$feature))
      x$threshold_key <- toupper(clean(x$threshold))
      x$min_category_n_num <- num(x$min_category_n)
      x$q_ge3 <- num(x$FDR_global_min_category_n_ge3)
      x$robust_q_ge3_pass <- is.finite(x$q_ge3) & x$q_ge3 < 0.05 &
        is.finite(x$min_category_n_num) & x$min_category_n_num >= 3
      x <- x[nzchar(x$feature_key), , drop = FALSE]
      sp <- split(x, x$feature_key)
      if (!length(sp)) return(data.frame())
      do.call(rbind, lapply(names(sp), function(k) {
        z <- sp[[k]]
        z20 <- z[z$threshold_key == "MIN20", , drop = FALSE]
        z50 <- z[z$threshold_key == "MIN50", , drop = FALSE]
        hit20 <- z20[z20$robust_q_ge3_pass %in% TRUE, , drop = FALSE]
        hit50 <- z50[z50$robust_q_ge3_pass %in% TRUE, , drop = FALSE]
        data.frame(
          feature = k,
          R4_robust_model_rows_HC3 = nrow(z),
          R4_robust_q_ge3_sig_MIN20 = nrow(hit20),
          R4_robust_q_ge3_sig_MIN50 = nrow(hit50),
          R4_robust_min_q_ge3_MIN20 = min_finite(z20$q_ge3),
          R4_robust_min_q_ge3_MIN50 = min_finite(z50$q_ge3),
          R4_robust_celltypes = collapse_unique(c(hit20$analysis_celltype, hit50$analysis_celltype)),
          R4_robust_pathologies = collapse_unique(c(hit20$pathology, hit50$pathology)),
          R4_robust_evidence_tiers = collapse_unique(c(hit20$evidence_tier, hit50$evidence_tier)),
          stringsAsFactors = FALSE
        )
      }))
    }
    robust_gene_context <- summarise_r4_robust(stage51_gene_robust)
    names(robust_gene_context)[names(robust_gene_context) == "feature"] <- "gene_symbol"
    robust_module_context <- summarise_r4_robust(stage51_module_robust)
    writef(robust_gene_context, "05_prior_result5_context/08_RESULT4_ROBUST_GENE_CONTEXT_SUMMARY.csv")
    writef(robust_module_context, "05_prior_result5_context/09_RESULT4_ROBUST_MODULE_CONTEXT_SUMMARY.csv")
    if (nrow(robust_module_context)) {
      module_context <- merge(module_context, robust_module_context, by.x = "module", by.y = "feature",
                              all.x = TRUE, sort = FALSE)
    }
    writef(module_context, "05_prior_result5_context/01_FROZEN_RESULT5_MODULE_CONTEXT.csv")

    cc <- stage51_candidate_context
    cc$gene_symbol <- toupper(clean(cc$gene_symbol))
    cc$pathology <- clean(cc$pathology); cc$analysis_celltype <- clean(cc$analysis_celltype)
    cc$module <- clean(cc$module)
    cc$FDR_global_MIN20 <- num(cc$FDR_global_MIN20); cc$FDR_global_MIN50 <- num(cc$FDR_global_MIN50)
    cc$FDR_categorical_candidate_set_MIN20 <- num(cc$FDR_categorical_candidate_set_MIN20)
    cc$FDR_categorical_candidate_set_MIN50 <- num(cc$FDR_categorical_candidate_set_MIN50)
    cc_split <- split(cc, cc$gene_symbol)
    candidate_gene <- do.call(rbind, lapply(names(cc_split), function(k) {
      x <- cc_split[[k]]
      data.frame(gene_symbol = k, R4_selected_candidate = TRUE, R4_candidate_rows = nrow(x),
        R4_candidate_modules = collapse_unique(x$module), R4_candidate_celltypes = collapse_unique(x$analysis_celltype),
        R4_candidate_pathologies = collapse_unique(x$pathology),
        R4_global_q_sig_MIN20 = sum(x$FDR_global_MIN20 < 0.05, na.rm = TRUE),
        R4_global_q_sig_MIN50 = sum(x$FDR_global_MIN50 < 0.05, na.rm = TRUE),
        R4_candidate_set_q_sig_MIN20 = sum(x$FDR_categorical_candidate_set_MIN20 < 0.05, na.rm = TRUE),
        R4_candidate_set_q_sig_MIN50 = sum(x$FDR_categorical_candidate_set_MIN50 < 0.05, na.rm = TRUE),
        R4_min_global_q_MIN20 = if (any(is.finite(x$FDR_global_MIN20))) min(x$FDR_global_MIN20, na.rm = TRUE) else NA_real_,
        R4_min_global_q_MIN50 = if (any(is.finite(x$FDR_global_MIN50))) min(x$FDR_global_MIN50, na.rm = TRUE) else NA_real_,
        stringsAsFactors = FALSE)
    }))
    if (nrow(robust_gene_context)) {
      candidate_gene <- merge(candidate_gene, robust_gene_context, by = "gene_symbol",
                              all = TRUE, sort = FALSE)
    }
    if (!"R4_selected_candidate" %in% names(candidate_gene)) candidate_gene$R4_selected_candidate <- FALSE
    candidate_gene$R4_selected_candidate[is.na(candidate_gene$R4_selected_candidate)] <- FALSE
    for (nm in c("R4_candidate_rows", "R4_global_q_sig_MIN20", "R4_global_q_sig_MIN50",
                 "R4_candidate_set_q_sig_MIN20", "R4_candidate_set_q_sig_MIN50",
                 "R4_robust_model_rows_HC3", "R4_robust_q_ge3_sig_MIN20", "R4_robust_q_ge3_sig_MIN50")) {
      if (!nm %in% names(candidate_gene)) candidate_gene[[nm]] <- 0
      candidate_gene[[nm]][is.na(candidate_gene[[nm]])] <- 0
    }
    for (nm in c("R4_candidate_modules", "R4_candidate_celltypes", "R4_candidate_pathologies",
                 "R4_robust_celltypes", "R4_robust_pathologies", "R4_robust_evidence_tiers")) {
      if (!nm %in% names(candidate_gene)) candidate_gene[[nm]] <- ""
      candidate_gene[[nm]][is.na(candidate_gene[[nm]])] <- ""
    }
    writef(candidate_gene, "05_prior_result5_context/02_RESULT4_CANDIDATE_GENE_CONTEXT.csv")
  } else {
    module_context <- module_map
    candidate_gene <- data.frame(gene_symbol = character(), R4_selected_candidate = logical())
    writef(module_context, "05_prior_result5_context/01_FROZEN_RESULT5_MODULE_CONTEXT.csv")
    writef(candidate_gene, "05_prior_result5_context/02_RESULT4_CANDIDATE_GENE_CONTEXT.csv")
  }

  # ---- 10. Gene-level prioritization -----------------------------------------
  if (nrow(candidate_gene)) g <- merge(g, candidate_gene, by = "gene_symbol", all.x = TRUE, sort = FALSE)
  if (!"R4_selected_candidate" %in% names(g)) g$R4_selected_candidate <- FALSE
  g$R4_selected_candidate[is.na(g$R4_selected_candidate)] <- FALSE
  for (nm in c("R4_candidate_modules", "R4_candidate_celltypes", "R4_candidate_pathologies")) {
    if (!nm %in% names(g)) g[[nm]] <- ""
  }
  for (nm in c("R4_min_global_q_MIN20", "R4_min_global_q_MIN50")) {
    if (!nm %in% names(g)) g[[nm]] <- NA_real_
  }
  for (nm in c("R4_global_q_sig_MIN20", "R4_global_q_sig_MIN50",
               "R4_candidate_set_q_sig_MIN20", "R4_candidate_set_q_sig_MIN50",
               "R4_robust_model_rows_HC3", "R4_robust_q_ge3_sig_MIN20", "R4_robust_q_ge3_sig_MIN50")) {
    if (!nm %in% names(g)) g[[nm]] <- 0
    g[[nm]][is.na(g[[nm]])] <- 0
  }
  for (nm in c("R4_robust_min_q_ge3_MIN20", "R4_robust_min_q_ge3_MIN50")) {
    if (!nm %in% names(g)) g[[nm]] <- NA_real_
  }
  for (nm in c("R4_robust_celltypes", "R4_robust_pathologies", "R4_robust_evidence_tiers")) {
    if (!nm %in% names(g)) g[[nm]] <- ""
    g[[nm]][is.na(g[[nm]])] <- ""
  }
  g$R4_global_q_sig_any <- (num(g$R4_global_q_sig_MIN20) > 0 | num(g$R4_global_q_sig_MIN50) > 0 |
                              num(g$R4_robust_q_ge3_sig_MIN20) > 0 | num(g$R4_robust_q_ge3_sig_MIN50) > 0)
  g$R4_candidate_set_q_sig_any <- (num(g$R4_candidate_set_q_sig_MIN20) > 0 | num(g$R4_candidate_set_q_sig_MIN50) > 0)

  # One row per gene; evidence domains are counted once per gene, not once per
  # repeated cell type/time contrast. This is a transparent prioritization aid,
  # not a p-value, posterior probability, or combined inferential score.
  gene_split <- split(g, g$gene_symbol)
  gene_priority <- do.call(rbind, lapply(names(gene_split), function(k) {
    x <- gene_split[[k]]
    x20 <- x[x$threshold == 20, , drop = FALSE]
    x50 <- x[x$threshold == 50, , drop = FALSE]
    age_nom <- x20$age_modifier_nominal_dual_method %in% TRUE
    age_sens <- x20$age_modifier_sensitivity_direction_consistent %in% TRUE
    long_both <- x20$paired_t_FDR_both_thresholds %in% TRUE & x20$MIN20_MIN50_same_direction %in% TRUE &
      x20$Wilcoxon_nominal_both_thresholds %in% TRUE
    base_rows <- x20[x20$contrast == "24h_minus_4h", , drop = FALSE]
    base_match <- base_rows$baseline_age_direction_match %in% TRUE
    traj_match <- x20$age_modified_trajectory_direction_match %in% TRUE
    cross_cohort_convergent <- sum(base_match, na.rm = TRUE) >= 2L && sum(traj_match, na.rm = TRUE) >= 4L
    bulk_age_nom <- any(num(x$GSE11375_trauma_age_P) < 0.05, na.rm = TRUE)
    bulk_int_nom <- any(num(x$GSE11375_age_by_injury_P) < 0.05, na.rm = TRUE)
    r4_global <- any(num(x$R4_global_q_sig_MIN20) > 0 | num(x$R4_global_q_sig_MIN50) > 0 |
                       num(x$R4_robust_q_ge3_sig_MIN20) > 0 | num(x$R4_robust_q_ge3_sig_MIN50) > 0,
                     na.rm = TRUE)
    r4_local <- any(num(x$R4_candidate_set_q_sig_MIN20) > 0 | num(x$R4_candidate_set_q_sig_MIN50) > 0, na.rm = TRUE)
    r4_selected <- any(x$R4_selected_candidate %in% TRUE)
    if (any(age_nom & age_sens, na.rm = TRUE)) {
      priority <- "AGE_MODIFIER_NOMINAL_SENSITIVITY_CONSISTENT"
    } else if (any(long_both, na.rm = TRUE)) {
      priority <- "LONGITUDINAL_DE_FDR_PARAMETRIC_WITH_WILCOX_NOMINAL_SUPPORT"
    } else if (cross_cohort_convergent) {
      priority <- "CROSS_COHORT_DIRECTIONAL_ONLY"
    } else if (r4_global) {
      priority <- "PRIOR_RESULT4_GLOBAL_FDR_CONTEXT_ONLY"
    } else if (r4_local || r4_selected) {
      priority <- "PRIOR_RESULT4_SELECTED_CANDIDATE_CONTEXT_ONLY"
    } else {
      priority <- "NO_CONVERGENT_PRIORITY_SIGNAL"
    }
    domains <- c(any(age_nom & age_sens, na.rm = TRUE), any(long_both, na.rm = TRUE),
                 cross_cohort_convergent, r4_global)
    data.frame(gene_symbol = k,
      module = panel21$module[match(k, panel21$gene_symbol)],
      priority_class = priority,
      n_longitudinal_parametric_FDR_both_thresholds = sum(long_both, na.rm = TRUE),
      n_longitudinal_Wilcoxon_nominal_both_thresholds = sum(x20$Wilcoxon_nominal_both_thresholds %in% TRUE, na.rm = TRUE),
      n_longitudinal_Wilcoxon_FDR_both_thresholds = sum(x20$Wilcoxon_FDR_both_thresholds %in% TRUE, na.rm = TRUE),
      n_age_modifier_nominal_dual_method = sum(age_nom, na.rm = TRUE),
      n_age_modifier_nominal_sensitivity_consistent = sum(age_nom & age_sens, na.rm = TRUE),
      n_age_modifier_FDR = sum(x20$age_modifier_FDR_permutation %in% TRUE | x20$age_modifier_FDR_HC3_recalculated %in% TRUE, na.rm = TRUE),
      n_baseline_direction_matches = sum(base_match, na.rm = TRUE),
      n_trajectory_direction_matches = sum(traj_match, na.rm = TRUE),
      GSE11375_trauma_age_beta_per10y = first_finite(x$GSE11375_trauma_age_beta_per10y),
      GSE11375_trauma_age_P = first_finite(x$GSE11375_trauma_age_P),
      GSE11375_trauma_age_q59 = first_finite(x$GSE11375_trauma_age_q59),
      GSE11375_age_by_injury_beta_per10y = first_finite(x$GSE11375_age_by_injury_beta_per10y),
      GSE11375_age_by_injury_P = first_finite(x$GSE11375_age_by_injury_P),
      GSE11375_age_by_injury_q_global = first_finite(x$GSE11375_age_by_injury_q_global),
      GSE11375_trauma_age_nominal = bulk_age_nom, GSE11375_age_injury_nominal = bulk_int_nom,
      R4_selected_candidate = r4_selected, R4_global_FDR_context = r4_global,
      R4_candidate_set_only_context = r4_local,
      R4_candidate_modules = collapse_unique(x$R4_candidate_modules),
      R4_candidate_celltypes = collapse_unique(x$R4_candidate_celltypes),
      R4_candidate_pathologies = collapse_unique(x$R4_candidate_pathologies),
      R4_min_global_q_MIN20 = first_finite(x$R4_min_global_q_MIN20),
      R4_min_global_q_MIN50 = first_finite(x$R4_min_global_q_MIN50),
      R4_robust_model_rows_HC3 = max(num(x$R4_robust_model_rows_HC3), na.rm = TRUE),
      R4_robust_q_ge3_sig_MIN20 = max(num(x$R4_robust_q_ge3_sig_MIN20), na.rm = TRUE),
      R4_robust_q_ge3_sig_MIN50 = max(num(x$R4_robust_q_ge3_sig_MIN50), na.rm = TRUE),
      R4_robust_min_q_ge3_MIN20 = first_finite(x$R4_robust_min_q_ge3_MIN20),
      R4_robust_min_q_ge3_MIN50 = first_finite(x$R4_robust_min_q_ge3_MIN50),
      R4_robust_celltypes = collapse_unique(x$R4_robust_celltypes),
      R4_robust_pathologies = collapse_unique(x$R4_robust_pathologies),
      R4_robust_evidence_tiers = collapse_unique(x$R4_robust_evidence_tiers),
      n_supporting_evidence_domains = sum(domains),
      stringsAsFactors = FALSE)
  }))
  if (stage51_status == "IMPORTED_FROZEN_RESULT5_1_CONTEXT" &&
      all(c("module", "base_score_score", "base_rank_score", "Result5_provisional_position") %in% names(module_context))) {
    mc_gene <- module_context[, c("module", "base_score_score", "base_rank_score", "Result5_provisional_position"), drop = FALSE]
    if (!anyDuplicated(mc_gene$module)) {
      gene_priority <- merge(gene_priority, mc_gene, by = "module", all.x = TRUE, sort = FALSE)
    }
  }
  gene_priority <- gene_priority[order(-gene_priority$n_supporting_evidence_domains,
                                       match(gene_priority$priority_class,
                                         c("AGE_MODIFIER_NOMINAL_SENSITIVITY_CONSISTENT",
                                           "LONGITUDINAL_DE_FDR_PARAMETRIC_WITH_WILCOX_NOMINAL_SUPPORT",
                                           "CROSS_COHORT_DIRECTIONAL_ONLY",
                                           "PRIOR_RESULT4_GLOBAL_FDR_CONTEXT_ONLY",
                                           "PRIOR_RESULT4_SELECTED_CANDIDATE_CONTEXT_ONLY",
                                           "NO_CONVERGENT_PRIORITY_SIGNAL")),
                                       gene_priority$gene_symbol), ]
  gene_priority$exploratory_priority_rank <- seq_len(nrow(gene_priority))
  writef(data.frame(priority_class = c("AGE_MODIFIER_NOMINAL_SENSITIVITY_CONSISTENT",
                                      "LONGITUDINAL_DE_FDR_PARAMETRIC_WITH_WILCOX_NOMINAL_SUPPORT",
                                      "CROSS_COHORT_DIRECTIONAL_ONLY",
                                      "PRIOR_RESULT4_GLOBAL_FDR_CONTEXT_ONLY",
                                      "PRIOR_RESULT4_SELECTED_CANDIDATE_CONTEXT_ONLY",
                                      "NO_CONVERGENT_PRIORITY_SIGNAL"),
                    definition = c("Nominal permutation and HC3 evidence with CI excluding zero and LOO/sex/MM3040 direction sensitivity; not age-modifier FDR significant.",
                                   "Paired-t BH q<0.05 in MIN20 and MIN50 with same direction and nominal Wilcoxon support; Wilcoxon BH remains separately reported.",
                                   "One or more descriptive same-direction cross-cohort comparisons; not independent replication or meta-analysis.",
                                   "Prior Result4 candidate table contains global-FDR evidence for the gene; this is contextual, not new Stage6 evidence.",
                                   "Prior Result4 selected-candidate/candidate-set context only; do not describe local q as global FDR.",
                                   "No convergent priority criterion met in the current frozen evidence."),
                    interpretation = "Exploratory ranking labels only; not validated biomarkers, posterior probabilities, or causal evidence."),
         "06_prioritization/00_EVIDENCE_TIER_DEFINITIONS.csv")
  writef(gene_priority, "06_prioritization/01_GENE_PRIORITY_RANKING.csv")

  # Focus-gene ledger: previous stage candidates + selected R4 genes, but retain
  # all 59 in the full evidence ledger and ranking.
  focus_genes <- c("NAMPT", "BST1", "PARP1", "PARP3", "PARP8", "PARP10", "PARP15",
                   "TXNRD1", "TXNRD2", "PRDX3", "PRDX5", "GPX3", "SOD2", "SIRT3",
                   "SIRT5", "NADSYN1", "NAPRT", "NMRK1", "G6PD", "ME1", "KYNU", "HAAO",
                   "ACMSD", "NMNAT3")
  focus_genes <- intersect(focus_genes, panel21$gene_symbol)
  writef(g[g$gene_symbol %in% focus_genes, ], "06_prioritization/02_FOCUS_GENE_EVIDENCE_ROWS.csv")

  # ---- 11. Module-level prioritization ---------------------------------------
  module_split <- split(m[m$threshold == 20, , drop = FALSE], m[m$threshold == 20, "module"])
  module_priority <- do.call(rbind, lapply(names(module_split), function(k) {
    x <- module_split[[k]]
    map <- module_map[match(k, module_map$module), , drop = FALSE]
    data.frame(module = k, R3_module = map$R3_module, crosswalk_strength = map$crosswalk_strength,
      n_module_paired_t_FDR = sum(x$module_paired_t_FDR %in% TRUE, na.rm = TRUE),
      n_module_Wilcoxon_nominal = sum(x$module_Wilcoxon_nominal %in% TRUE, na.rm = TRUE),
      n_module_Wilcoxon_FDR = sum(x$module_Wilcoxon_FDR_recalculated %in% TRUE, na.rm = TRUE),
      n_module_age_modifier_nominal = sum(x$module_age_modifier_nominal_dual_method %in% TRUE, na.rm = TRUE),
      n_module_age_modifier_FDR = sum(x$module_age_modifier_FDR %in% TRUE, na.rm = TRUE),
      n_baseline_direction_matches = sum(x$baseline_module_direction_match[x$contrast == "24h_minus_4h"] %in% TRUE, na.rm = TRUE),
      n_trajectory_direction_matches = sum(x$trajectory_module_direction_match %in% TRUE, na.rm = TRUE),
      n_testable_rows = sum(x$status == "TESTED", na.rm = TRUE),
      stringsAsFactors = FALSE)
  }))
  context_cols <- intersect(c("module", "base_score_score", "base_rank_score", "strict_score_score",
                              "permissive_score_score", "Result5_provisional_position", "n_unique_source_units",
                              "source_units", "R4_robust_model_rows_HC3", "R4_robust_q_ge3_sig_MIN20",
                              "R4_robust_q_ge3_sig_MIN50", "R4_robust_min_q_ge3_MIN20",
                              "R4_robust_min_q_ge3_MIN50", "R4_robust_celltypes",
                              "R4_robust_pathologies", "R4_robust_evidence_tiers"), names(module_context))
  if (length(context_cols) > 1L) {
    mc <- module_context[, context_cols, drop = FALSE]
    if (!anyDuplicated(mc$module)) module_priority <- merge(module_priority, mc, by = "module", all.x = TRUE, sort = FALSE)
  }
  writef(module_priority, "06_prioritization/03_MODULE_PRIORITY_RANKING.csv")

  # ---- 12. Summary counts and source audit -----------------------------------
  sum_gene <- do.call(rbind, lapply(c(20, 50), function(th) {
    x <- paired_gene[paired_gene$threshold == th, , drop = FALSE]
    y <- age_gene[age_gene$threshold == th, , drop = FALSE]
    data.frame(threshold = th, n_primary_gene_rows = nrow(x),
      paired_t_FDR_q05 = sum(num(x$q_paired_t_primary) < 0.05, na.rm = TRUE),
      paired_Wilcoxon_nominal_P05 = sum(num(x$P_paired_wilcox) < 0.05, na.rm = TRUE),
      paired_Wilcoxon_recalculated_BH_q05 = sum(num(x$q_paired_wilcox_recalc) < 0.05, na.rm = TRUE),
      age_permutation_BH_q05 = sum(num(y$q_age_perm_primary) < 0.05, na.rm = TRUE),
      age_HC3_recalculated_BH_q05 = sum(num(y$q_age_HC3_recalc) < 0.05, na.rm = TRUE),
      stringsAsFactors = FALSE)
  }))
  writef(sum_gene, "00_logs/GENE_AND_AGE_MODIFIER_HIT_COUNTS.csv")
  module_sum <- do.call(rbind, lapply(c(20, 50), function(th) {
    x <- paired_module[paired_module$threshold == th, , drop = FALSE]
    y <- age_module[age_module$threshold == th, , drop = FALSE]
    data.frame(threshold = th, n_primary_module_rows = nrow(x),
      paired_t_FDR_q05 = sum(num(x$q_paired_t_primary) < 0.05, na.rm = TRUE),
      paired_Wilcoxon_nominal_P05 = sum(num(x$P_paired_wilcox) < 0.05, na.rm = TRUE),
      paired_Wilcoxon_recalculated_BH_q05 = sum(num(x$q_paired_wilcox_recalc) < 0.05, na.rm = TRUE),
      age_permutation_BH_q05 = sum(num(y$q_age_perm_primary) < 0.05, na.rm = TRUE),
      stringsAsFactors = FALSE)
  }))
  writef(module_sum, "00_logs/MODULE_HIT_COUNTS.csv")

  # Donor/threshold/source integrity summary.
  need(nrow(donor_age) == 10L && !anyDuplicated(donor_age$donor_id), "GSE162806 donor-age map must contain 10 unique donors.")
  writef(pair_audit, "01_source_audit/P24_PAIRED_DONOR_SETS.csv")
  key_summary <- aggregate(donor_id ~ timepoint + celltype + gene_symbol, data = key_trajectory,
                           FUN = function(x) length(unique(x)))
  names(key_summary)[names(key_summary) == "donor_id"] <- "n_donors_with_key_gene_trajectory"
  writef(key_summary, "01_source_audit/P24_KEY_GENE_TRAJECTORY_COVERAGE.csv")
  writef(data.frame(n_donors = nrow(donor_age), n_young_under55 = sum(num(donor_age$age_years) < 55),
                    n_aged_55plus = sum(num(donor_age$age_years) >= 55),
                    n_female = sum(tolower(clean(donor_age$sex)) == "female"),
                    n_male = sum(tolower(clean(donor_age$sex)) == "male"),
                    note = "Donor-level sample size; age/sex distribution is imbalanced and sex-adjusted age effects are not inferred here."),
         "01_source_audit/GSE162806_DONOR_AGE_BALANCE.csv")
  writef(data.frame(stage = c("6.6.3.2.1", "6.6.3.2.2", "6.6.3.2.3", "6.6.3.2.4", "Result5.1"),
                    source = c("GSE11375 corrected 59-gene age-only + module HC3", "GSE11375 age-by-injury gene slopes",
                               "GSE162806 acute <4h cell-type age associations + frozen 59 map",
                               "GSE162806 donor-paired DE + age-modified trajectories", stage51_status),
                    role = c("Bulk age association", "Bulk age x injury interaction", "Acute cell-type baseline", "Longitudinal response and age modification", "Prior cross-disease context"),
                    stringsAsFactors = FALSE), "01_source_audit/SOURCE_ROLE_REGISTER.csv")

  n_r4_gene_robust_hits <- if (nrow(robust_gene_context)) {
    sum(num(robust_gene_context$R4_robust_q_ge3_sig_MIN20) > 0 |
          num(robust_gene_context$R4_robust_q_ge3_sig_MIN50) > 0, na.rm = TRUE)
  } else NA_integer_
  n_r4_module_robust_hits <- if (nrow(robust_module_context)) {
    sum(num(robust_module_context$R4_robust_q_ge3_sig_MIN20) > 0 |
          num(robust_module_context$R4_robust_q_ge3_sig_MIN50) > 0, na.rm = TRUE)
  } else NA_integer_

  # ---- 13. Exploratory figures (not final manuscript panels) -----------------
  fig <- function(stem, draw, width = 11, height = 7) {
    for (ext in c("pdf", "png", "tiff")) {
      path <- file.path(OUT, "07_figures", paste0(stem, ".", ext))
      if (ext == "pdf") {
        grDevices::pdf(path, width = width, height = height, useDingbats = FALSE)
      } else if (ext == "png") {
        grDevices::png(path, width = width, height = height, units = "in", res = 300)
      } else {
        grDevices::tiff(path, width = width, height = height, units = "in", res = 600, compression = "lzw")
      }
      tryCatch(draw(), finally = grDevices::dev.off())
    }
  }
  fig("01_Focus_Gene_AgeModified_Trajectory_Forest", function() {
    x <- g[g$threshold == 20 & g$gene_symbol %in% focus_genes &
             (num(g$P_age_permutation) < 0.05 | num(g$P_age_HC3) < 0.05 | g$gene_symbol %in% c("BST1", "NAMPT")) &
             !is.na(g$gene_symbol) & !is.na(g$celltype) & !is.na(g$contrast) &
             nzchar(clean(g$gene_symbol)) & nzchar(clean(g$celltype)) & nzchar(clean(g$contrast)) &
             is.finite(num(g$age_beta_per_10y)) & is.finite(num(g$age_beta_HC3_low)) &
             is.finite(num(g$age_beta_HC3_high)), , drop = FALSE]
    if (!nrow(x)) { plot.new(); text(.5, .5, "No estimable focus-gene age-modified trajectories"); return(invisible(NULL)) }
    x <- x[order(x$gene_symbol, x$celltype, x$contrast), , drop = FALSE]
    lab <- paste(x$gene_symbol, x$celltype, x$contrast, sep = " | ")
    yy <- rev(seq_len(nrow(x)))
    par(mar = c(5, 18, 1, 2), cex.axis = 0.8)
    xr <- range(c(0, x$age_beta_HC3_low, x$age_beta_HC3_high), finite = TRUE)
    plot(x$age_beta_per_10y, yy, xlim = xr, ylim = c(0, nrow(x) + 1), yaxt = "n", ylab = "",
         xlab = "Age slope of paired expression change per 10 years (HC3 95% CI)", pch = 19, cex = 0.65)
    axis(2, at = yy, labels = lab, las = 1, cex.axis = 0.58)
    abline(v = 0, lty = 2, col = "grey50")
    segments(x$age_beta_HC3_low, yy, x$age_beta_HC3_high, yy, lwd = 1.4)
  }, width = 13, height = 10)
  fig("02_CrossCohort_Direction_Concordance", function() {
    x <- readf(file.path(OUT, "04_cross_cohort", "02_DIRECTION_CONCORDANCE_SUMMARY.csv"))
    x <- x[x$comparison %in% c("baseline", "trajectory") & x$n_compared > 0, , drop = FALSE]
    if (!nrow(x)) { plot.new(); text(.5, .5, "No comparable directional pairs"); return(invisible(NULL)) }
    x$label <- paste(x$module, x$celltype, x$comparison, sep = " | ")
    x <- x[order(x$module, x$celltype, x$comparison), ]
    par(mar = c(5, 20, 1, 2), cex.axis = 0.75)
    yy <- rev(seq_len(nrow(x)))
    plot(x$proportion_same_direction, yy, xlim = c(0, 1), ylim = c(0, nrow(x) + 1), yaxt = "n",
         xlab = "Proportion of same-direction genes (descriptive only)", ylab = "", pch = 19)
    axis(2, at = yy, labels = x$label, las = 1, cex.axis = 0.48)
    abline(v = 0.5, lty = 2, col = "grey50")
  }, width = 14, height = 12)
  fig("03_Module_Evidence_Summary", function() {
    x <- module_priority
    par(mar = c(5, 14, 1, 2), cex.axis = 0.8)
    yy <- seq_len(nrow(x))
    plot(x$n_module_paired_t_FDR, yy, xlim = c(0, max(1, x$n_module_paired_t_FDR, na.rm = TRUE) + 1),
         ylim = c(0.5, nrow(x) + 0.5), yaxt = "n", ylab = "", xlab = "Number of celltype x contrast module tests with paired-t BH q < 0.05", pch = 19)
    axis(2, at = yy, labels = x$module, las = 1)
    abline(v = 0, lty = 2, col = "grey50")
  }, width = 10, height = 6)

  # ---- 14. Interpretation boundaries and completion --------------------------
  limits <- c(
    "Stage 6.6.3.2.5 v1.0.2 is an integration/prioritization stage; no expression model was refit.",
    "GSE162806 has 10 trauma donors (8 at 72h); donor, not cell, is the inferential unit.",
    "MIN20 and MIN50 are thresholds within the same cohort, not independent replication cohorts.",
    "Stage 6.6.3.2.4 paired-t q-values and recalculated Wilcoxon q-values are reported separately. A parametric-only FDR signal must not be described as method-robust if Wilcoxon BH does not support it.",
    "Age-modified trajectory results are exploratory; age-permutation q and HC3-recalculated q are retained separately.",
    "GSE11375 bulk whole-blood age slopes, GSE11375 age-by-injury interactions, GSE162806 acute cell-type associations, and GSE162806 paired-change age slopes are different estimands and compartments.",
    "Cross-cohort sign concordance is descriptive only. No pooled effect size, meta-analysis, or cross-cohort replication p-value is calculated.",
    "The frozen Result5.1 module score is a transparent decision-support index, not a meta-analysis, p-value, posterior probability, or causal estimate.",
    "Result4 candidate-set/local FDR and global FDR are kept distinct; candidate-set significance is not global significance across all planned models.",
    "Result4 robust gene/module context is imported from Stage5.1 sheets 04/05; robust gene hits require HC3 global BH q<0.05 after minimum-category-n >=3 restriction.",
    "Result5.3.3 v1.2.0 was marked REVISED DRAFT - NOT FROZEN in its Run_Summary and is not imported as frozen evidence.",
    "Gene expression/protein abundance does not establish NAD+ concentration, NAD+/NADH or NADP+/NADPH ratio, enzyme activity, consumption rate, or metabolic flux.",
    "The age distribution in GSE162806 is small and sex-imbalanced; do not interpret sex-stratified sensitivity analyses as independent confirmation.",
    "All priority labels are transparent exploratory evidence tiers, not validated biomarkers or causal mechanisms."
  )
  writeLines(limits, file.path(OUT, "08_interpretation", "INTERPRETATION_LIMITS.txt"), useBytes = TRUE)
  writef(data.frame(stage = "6.6.3.2.5 v1.0.2", status = "COMPLETE_INTEGRATED_EXPLORATORY_PRIORITIZATION",
                    n_frozen_genes = 59L, n_modules = 6L,
                    n_GSE162806_trauma_donors = nrow(donor_age),
                    n_primary_celltypes = length(primary_ct),
                    result5_1_context = stage51_status,
                    n_R4_robust_gene_hits_min_category_n_ge3 = n_r4_gene_robust_hits,
                    n_R4_robust_module_hits_min_category_n_ge3 = n_r4_module_robust_hits,
                    note = "Cross-cohort sign concordance is descriptive; Result4 robust HC3 gene/module context imported; no meta-analysis or model refitting."),
         "00_logs/RESULT_SUMMARY.csv")
  status("COMPLETE_INTEGRATED_EXPLORATORY_PRIORITIZATION",
         "Frozen 59-gene evidence ledger, module ledger, cross-cohort directional concordance and transparent prioritization completed.")
  logg("Stage 6.6.3.2.5 v1.0.2 completed successfully.")
}, error = function(e) {
  logg("ERROR: ", conditionMessage(e))
  try(status("ERROR", conditionMessage(e)), silent = TRUE)
  stop(e)
})
