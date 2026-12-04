# ============================================================================
# Stage 6.6.3.2.4 v1.0
# Donor-aware Longitudinal Differential Expression and Age-modified NAD+ Trajectories
#
# Uses the verified Stage 6.6.3.2.3 targeted pseudobulk table.
# No raw matrix re-reading, no GEO download, no reclustering, no reannotation.
# Primary unit of inference: donor. Ctrl samples are excluded from trauma
# longitudinal contrasts; no age is imputed to control libraries.
# Base R only.
# ============================================================================

options(stringsAsFactors = FALSE, scipen = 999)
set.seed(20261125)

ROOT <- Sys.getenv("AD8_ROOT", unset = "@AD8_ROOT@")
R6 <- file.path(ROOT, "Result6_Aging_Associated_Modulation")
PREV <- file.path(R6, "Stage6_6_3_2_3_Original_Barcode_and_Targeted_NAD_Pseudobulk_v1_0")
OUT <- file.path(R6, "Stage6_6_3_2_4_DonorAware_Longitudinal_DE_AgeModified_NAD_Trajectories_v1_0")

DIRS <- c("00_logs", "01_audit", "02_paired_DE", "03_age_modification",
          "04_trajectories", "05_sensitivity", "06_figures")
for (d in DIRS) dir.create(file.path(OUT, d), recursive = TRUE, showWarnings = FALSE)
LOG <- file.path(OUT, "00_logs", "RUN_LOG.txt")

logg <- function(...) {
  s <- paste(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), paste0(..., collapse = ""), sep = " | ")
  message(s)
  cat(s, "\n", file = LOG, append = TRUE)
}
need <- function(x, msg) if (!isTRUE(x)) stop(msg, call. = FALSE)
readf <- function(f) {
  need(file.exists(f), paste("Missing input:", f))
  read.csv(f, check.names = FALSE, fileEncoding = "UTF-8-BOM")
}
writef <- function(x, rel) {
  f <- file.path(OUT, rel)
  dir.create(dirname(f), recursive = TRUE, showWarnings = FALSE)
  write.csv(x, f, row.names = FALSE, na = "", fileEncoding = "UTF-8")
  invisible(f)
}
clean <- function(x) trimws(as.character(x))
num <- function(x) suppressWarnings(as.numeric(as.character(x)))

status <- function(s, detail = "") {
  writef(data.frame(stage = "6.6.3.2.4", status = s, detail = detail,
                    primary_celltypes = "T_cells;B_cells;NK_cells;Monocytes",
                    contrasts = "24h_minus_4h;72h_minus_4h;72h_minus_24h",
                    thresholds = "MIN20;MIN50"), "00_logs/STAGE_STATUS.csv")
  capture.output(sessionInfo(), file = file.path(OUT, "00_logs", "SESSION_INFO.txt"))
  logg("Stage status: ", s, if (nzchar(detail)) paste0(" | ", detail) else "")
}

tryCatch({
  logg("Stage 6.6.3.2.4 v1.0 started.")
  logg("Primary inference is donor-level paired change; no cell-level pseudoreplication.")
  logg("GSE11375 is frozen; no bulk refitting and no GEO download.")

  # ---- 1. Frozen inputs and schema validation --------------------------------
  PSEUDO <- file.path(PREV, "02_pseudobulk", "02_TARGET_COUNTS_LOGCPM.csv")
  PANEL <- file.path(PREV, "01_identity", "02_FROZEN59_MAP.csv")
  DONOR <- file.path(PREV, "01_identity", "03_DONOR_AGE_MAP.csv")
  GEO <- file.path(PREV, "01_identity", "01_PUBLIC_38_LIBRARY_REFERENCE.csv")

  need(file.exists(PSEUDO) && file.exists(PANEL) && file.exists(DONOR) && file.exists(GEO),
       "Stage 6.6.3.2.3 frozen outputs are incomplete. Do not rebuild or substitute inputs.")
  input_paths <- c(PSEUDO, PANEL, DONOR, GEO)
  input_md5 <- unname(tools::md5sum(input_paths))
  need(all(!is.na(input_md5)), "Unable to calculate input MD5 hashes.")
  writef(data.frame(input = basename(input_paths), path = input_paths, md5 = input_md5),
         "01_audit/INPUT_MD5.csv")

  z <- readf(PSEUDO)
  panel <- readf(PANEL)
  don <- readf(DONOR)
  geo <- readf(GEO)

  req_z <- c("donor_id", "gsm", "timepoint", "condition", "celltype", "gene_symbol",
             "n_cells", "library_total", "gene_present", "gene_count", "log_expression")
  need(all(req_z %in% names(z)), "Pseudobulk table schema does not match Stage 6.6.3.2.3.")
  need(all(c("gene_symbol", "module") %in% names(panel)), "Frozen 59-gene map schema invalid.")
  need(all(c("donor_id", "age_years", "sex") %in% names(don)), "Donor age map schema invalid.")
  need(all(c("gsm", "donor_id", "timepoint", "condition") %in% names(geo)), "GEO library map schema invalid.")

  z$donor_id <- clean(z$donor_id); z$gsm <- clean(z$gsm)
  z$timepoint <- clean(z$timepoint); z$condition <- clean(z$condition)
  z$celltype <- clean(z$celltype); z$gene_symbol <- toupper(clean(z$gene_symbol))
  z$n_cells <- num(z$n_cells); z$library_total <- num(z$library_total)
  z$gene_count <- num(z$gene_count); z$log_expression <- num(z$log_expression)
  if (is.character(z$gene_present)) z$gene_present <- tolower(z$gene_present) %in% c("true", "t", "1", "yes")
  z$gene_present <- as.logical(z$gene_present)

  panel$gene_symbol <- toupper(clean(panel$gene_symbol)); panel$module <- clean(panel$module)
  mods <- split(panel$gene_symbol, panel$module)
  expected_module_sizes <- c(10L, 7L, 2L, 2L, 24L, 14L)
  need(nrow(panel) == 59L && !anyDuplicated(panel$gene_symbol), "Frozen panel must contain 59 unique genes.")
  need(identical(as.integer(lengths(mods)), expected_module_sizes), "Frozen six-module membership differs from Stage 6.6.3.2.3.")
  need(all(c("M1_DE_NOVO_TRP_KYNURENINE", "M2_PREISS_HANDLER_SALVAGE",
             "M3_MITOCHONDRIAL_NAD_TRANSPORT", "M4_NADP_SYNTHESIS",
             "M5_NAD_CONSUMPTION", "M6_REDOX_CONTEXT") %in% names(mods)),
       "Frozen module names do not match the expected six-module panel.")

  don$donor_id <- clean(don$donor_id); don$age_years <- num(don$age_years)
  don$sex <- tolower(clean(don$sex))
  don$age_group <- ifelse(don$age_years < 55, "Young_under55", "Aged_55plus")
  expected_donors <- c("MM3001", "MM3005", "MM3008", "MM3009", "MM3012",
                       "MM3015", "MM3016", "MM3020", "MM3038", "MM3040")
  need(nrow(don) == 10L && !anyDuplicated(don$donor_id) && setequal(don$donor_id, expected_donors),
       "Expected ten unique donor age records.")
  need(all(is.finite(don$age_years)) && all(don$sex %in% c("male", "female")),
       "Invalid donor age or sex values.")

  need(all(z$donor_id %in% expected_donors), "Unexpected donor ID in pseudobulk data.")
  need(all(z$gene_symbol %in% panel$gene_symbol), "Pseudobulk table contains genes outside the frozen 59-gene panel.")
  need(all(z$timepoint %in% c("4h", "24h", "72h", "Ctrl")), "Unexpected timepoint in pseudobulk data.")
  need(all(z$condition[z$timepoint == "Ctrl"] == "Control") &&
       all(z$condition[z$timepoint != "Ctrl"] == "Trauma"), "Condition/timepoint labels are inconsistent.")
  need(!anyDuplicated(z[c("donor_id", "gsm", "celltype", "gene_symbol")]),
       "Duplicate donor-library-celltype-gene rows detected.")
  need(all(is.finite(z$n_cells) & z$n_cells >= 0) && all(is.finite(z$library_total) & z$library_total > 0),
       "Invalid cell count or library total.")

  # Verify exact library identity against the frozen GEO crosswalk.
  geo$gsm <- clean(geo$gsm); geo$donor_id <- clean(geo$donor_id)
  geo$timepoint <- clean(geo$timepoint); geo$condition <- clean(geo$condition)
  z_geo <- merge(unique(z[c("gsm", "donor_id", "timepoint", "condition")]),
                 geo[c("gsm", "donor_id", "timepoint", "condition")],
                 by = "gsm", suffixes = c("_data", "_geo"), all.x = TRUE)
  need(nrow(z_geo) > 0 && !anyNA(z_geo$donor_id_geo) &&
       all(z_geo$donor_id_data == z_geo$donor_id_geo) &&
       all(z_geo$timepoint_data == z_geo$timepoint_geo) &&
       all(z_geo$condition_data == z_geo$condition_geo),
       "Pseudobulk GSM/donor/timepoint does not match the verified GEO crosswalk.")

  # Recalculate the stored logCPM+1 expression to catch table corruption.
  idx_expr <- which(z$gene_present & is.finite(z$gene_count) & is.finite(z$log_expression))
  recalc <- log2(1 + 1e6 * z$gene_count[idx_expr] / z$library_total[idx_expr])
  max_expr_diff <- if (length(idx_expr)) max(abs(recalc - z$log_expression[idx_expr])) else Inf
  need(is.finite(max_expr_diff) && max_expr_diff < 1e-7,
       "Stored log_expression does not reproduce log2(1+CPM); input integrity gate failed.")
  z$log_expression[!z$gene_present] <- NA_real_
  z$log_expression[!is.finite(z$log_expression)] <- NA_real_

  # Trauma longitudinal analyses only. Ctrl libraries are retained in the audit,
  # but are never treated as paired pre-injury samples or assigned donor age.
  trauma <- z[z$condition == "Trauma" & z$timepoint %in% c("4h", "24h", "72h"), , drop = FALSE]
  tp_donors <- lapply(c("4h", "24h", "72h"), function(tp) unique(trauma$donor_id[trauma$timepoint == tp]))
  names(tp_donors) <- c("4h", "24h", "72h")
  need(length(tp_donors$`4h`) == 10L && length(tp_donors$`24h`) == 10L && length(tp_donors$`72h`) == 8L,
       "Expected 10 donors at 4h, 10 at 24h and 8 at 72h in the frozen trauma pseudobulk.")
  missing_72 <- setdiff(tp_donors$`4h`, tp_donors$`72h`)
  need(setequal(missing_72, c("MM3005", "MM3015")),
       "The frozen Stage 6.6.3.2.3 72h missing-donor pattern changed; review inputs before inference.")
  writef(data.frame(timepoint = names(tp_donors), n_donors = vapply(tp_donors, length, integer(1)),
                    donors = vapply(tp_donors, function(x) paste(sort(x), collapse = ";"), character(1))),
         "01_audit/TIMEPOINT_DONOR_COVERAGE.csv")
  writef(data.frame(donor_missing_72h = missing_72), "01_audit/DONORS_WITHOUT_72H.csv")
  writef(data.frame(n_control_libraries_excluded = length(unique(z$gsm[z$timepoint == "Ctrl"])),
                    control_samples_used_in_trauma_longitudinal_models = 0L,
                    note = "Ctrl libraries are not treated as pre-injury samples; donor age is not imputed to Ctrl."),
         "01_audit/CONTROL_LIBRARY_EXCLUSION.csv")

  # ---- 2. Sample-level eligibility and reusable matrices ---------------------
  primary_ct <- c("T_cells", "B_cells", "NK_cells", "Monocytes")
  secondary_ct <- c("Plasma_cells", "Platelets")
  all_ct <- c(primary_ct, secondary_ct, "Dendritic_cells")
  thresholds <- c(20L, 50L)
  contrasts <- data.frame(contrast = c("24h_minus_4h", "72h_minus_4h", "72h_minus_24h"),
                          tp1 = c("4h", "4h", "24h"), tp2 = c("24h", "72h", "72h"),
                          stringsAsFactors = FALSE)
  genes <- panel$gene_symbol
  donor_meta <- don[match(expected_donors, don$donor_id), , drop = FALSE]

  sample_info <- unique(trauma[c("donor_id", "gsm", "timepoint", "celltype", "n_cells", "library_total")])
  eligibility <- do.call(rbind, lapply(thresholds, function(th) {
    q <- sample_info
    q$threshold <- th
    q$eligible <- q$n_cells >= th
    q
  }))
  eligibility$age_years <- donor_meta$age_years[match(eligibility$donor_id, donor_meta$donor_id)]
  eligibility$age_group <- donor_meta$age_group[match(eligibility$donor_id, donor_meta$donor_id)]
  writef(eligibility, "01_audit/SAMPLE_CELLTYPE_ELIGIBILITY.csv")

  meas <- aggregate(gene_present ~ timepoint + celltype + gene_symbol, data = trauma,
                    FUN = function(x) sum(as.logical(x), na.rm = TRUE))
  names(meas)[names(meas) == "gene_present"] <- "n_donor_libraries_with_feature"
  writef(meas, "01_audit/GENE_FEATURE_MEASURABILITY.csv")

  build_matrix <- function(ct, tp, th) {
    q <- trauma[trauma$celltype == ct & trauma$timepoint == tp & trauma$n_cells >= th, , drop = FALSE]
    if (!nrow(q)) return(list(samples = data.frame(), Y = matrix(numeric(0), 0, 0)))
    sm <- unique(q[c("donor_id", "gsm", "timepoint", "n_cells", "library_total")])
    sm <- sm[order(sm$donor_id), , drop = FALSE]
    Y <- matrix(NA_real_, nrow = length(genes), ncol = nrow(sm),
                dimnames = list(genes, sm$donor_id))
    gi <- match(q$gene_symbol, genes); si <- match(q$donor_id, sm$donor_id)
    val <- q$log_expression
    val[!q$gene_present] <- NA_real_
    Y[cbind(gi, si)] <- val
    list(samples = sm, Y = Y)
  }

  # ---- 3. Statistical helpers -------------------------------------------------
  BPERM <- 9999L
  perm_cache <- new.env(parent = emptyenv())
  get_perm <- function(n) {
    key <- as.character(n)
    if (!exists(key, envir = perm_cache, inherits = FALSE)) {
      assign(key, replicate(BPERM, sample.int(n)), envir = perm_cache)
    }
    get(key, envir = perm_cache, inherits = FALSE)
  }
  perm_spearman <- function(age, y) {
    ok <- is.finite(age) & is.finite(y)
    age <- age[ok]; y <- y[ok]; n <- length(age)
    if (n < 6L || length(unique(age)) < 3L || length(unique(y)) < 3L) return(c(rho = NA_real_, p = NA_real_))
    ar <- rank(age, ties.method = "average"); yr <- rank(y, ties.method = "average")
    ar <- ar - mean(ar); yr <- yr - mean(yr)
    den <- sqrt(sum(ar^2) * sum(yr^2))
    if (!is.finite(den) || den <= 0) return(c(rho = NA_real_, p = NA_real_))
    r0 <- sum(ar * yr) / den
    pm <- get_perm(n)
    rp <- as.numeric(crossprod(ar, matrix(yr[pm], nrow = n))) / den
    p <- (1 + sum(abs(rp) >= abs(r0) - 1e-12)) / (BPERM + 1)
    c(rho = r0, p = p)
  }
  hc3_slope <- function(age, y) {
    ok <- is.finite(age) & is.finite(y)
    age <- age[ok] / 10; y <- y[ok]; n <- length(y)
    if (n < 5L || length(unique(age)) < 3L) return(c(beta = NA, se = NA, lo = NA, hi = NA, p = NA))
    X <- cbind(Intercept = 1, age10 = age)
    if (qr(X)$rank < 2L) return(c(beta = NA, se = NA, lo = NA, hi = NA, p = NA))
    fit <- lm.fit(X, y); b <- fit$coefficients
    e <- as.numeric(fit$residuals)
    bread <- tryCatch(solve(crossprod(X)), error = function(e) NULL)
    if (is.null(bread)) return(c(beta = NA, se = NA, lo = NA, hi = NA, p = NA))
    h <- rowSums((X %*% bread) * X)
    den <- pmax(1 - h, 1e-8)
    u2 <- (e / den)^2
    meat <- crossprod(X, X * u2)
    V <- bread %*% meat %*% bread
    se <- sqrt(max(0, V[2, 2])); df <- n - 2L
    if (!is.finite(se) || se <= 0) return(c(beta = unname(b[2]), se = se, lo = NA, hi = NA, p = NA))
    tt <- unname(b[2]) / se
    crit <- qt(0.975, df)
    c(beta = unname(b[2]), se = se, lo = unname(b[2]) - crit * se,
      hi = unname(b[2]) + crit * se, p = 2 * pt(-abs(tt), df))
  }
  safe_t <- function(x) {
    x <- x[is.finite(x)]
    if (length(x) < 3L || sd(x) == 0) return(NA_real_)
    tryCatch(t.test(x, mu = 0)$p.value, error = function(e) NA_real_)
  }
  safe_w <- function(x) {
    x <- x[is.finite(x)]
    if (length(x) < 3L || all(x == 0)) return(if (length(x) >= 3L && all(x == 0)) 1 else NA_real_)
    tryCatch(suppressWarnings(wilcox.test(x, mu = 0, exact = FALSE, correct = FALSE)$p.value),
             error = function(e) NA_real_)
  }
  age_allowed <- function(age) {
    length(age) >= 6L && sum(age < 55) >= 2L && sum(age >= 55) >= 2L
  }
  age_stats <- function(ids, delta) {
    d <- donor_meta[match(ids, donor_meta$donor_id), , drop = FALSE]
    ok <- is.finite(delta) & is.finite(d$age_years)
    ids <- ids[ok]; delta <- delta[ok]; d <- d[ok, , drop = FALSE]
    empty <- list(n = length(ids), n_young = sum(d$age_years < 55), n_aged = sum(d$age_years >= 55),
                  rho = NA, p_perm = NA, beta = NA, beta_se = NA, beta_lo = NA, beta_hi = NA,
                  p_hc3 = NA, loo_sign = NA, male_beta = NA, male_p_perm = NA,
                  exclude_MM3040_beta = NA, exclude_MM3040_p_perm = NA)
    if (!age_allowed(d$age_years)) return(empty)
    sp <- perm_spearman(d$age_years, delta)
    hc <- hc3_slope(d$age_years, delta)
    loo <- vapply(seq_along(delta), function(i) {
      if (length(delta) - 1L < 5L) return(NA_real_)
      suppressWarnings(cor(d$age_years[-i], delta[-i], method = "spearman"))
    }, numeric(1))
    male <- d$sex == "male"
    ms <- if (sum(male) >= 6L) perm_spearman(d$age_years[male], delta[male]) else c(rho = NA, p = NA)
    mh <- if (sum(male) >= 6L) hc3_slope(d$age_years[male], delta[male]) else c(beta = NA, se = NA, lo = NA, hi = NA, p = NA)
    ex <- d$donor_id != "MM3040"
    es <- if (sum(ex) >= 6L) perm_spearman(d$age_years[ex], delta[ex]) else c(rho = NA, p = NA)
    eh <- if (sum(ex) >= 6L) hc3_slope(d$age_years[ex], delta[ex]) else c(beta = NA, se = NA, lo = NA, hi = NA, p = NA)
    list(n = length(ids), n_young = sum(d$age_years < 55), n_aged = sum(d$age_years >= 55),
         rho = unname(sp["rho"]), p_perm = unname(sp["p"]), beta = unname(hc["beta"]),
         beta_se = unname(hc["se"]), beta_lo = unname(hc["lo"]), beta_hi = unname(hc["hi"]),
         p_hc3 = unname(hc["p"]), loo_sign = if (all(is.finite(loo))) mean(sign(loo) == sign(sp["rho"])) else NA_real_,
         male_beta = unname(mh["beta"]), male_p_perm = unname(ms["p"]),
         exclude_MM3040_beta = unname(eh["beta"]), exclude_MM3040_p_perm = unname(es["p"]))
  }

  # ---- 4. Paired gene-level DE and age-modified trajectories ------------------
  gene_rows <- list(); module_rows <- list(); pair_rows <- list()
  gene_i <- 0L; module_i <- 0L; pair_i <- 0L
  module_score_rows <- list(); score_i <- 0L
  thresholds <- as.integer(thresholds)

  for (th in thresholds) {
    logg("Starting MIN", th, " paired donor-level analyses.")
    for (ct in all_ct) {
      mats <- lapply(c("4h", "24h", "72h"), function(tp) build_matrix(ct, tp, th))
      names(mats) <- c("4h", "24h", "72h")
      for (k in seq_len(nrow(contrasts))) {
        con <- contrasts[k, ]
        a <- mats[[con$tp1]]; b <- mats[[con$tp2]]
        d_ids <- intersect(a$samples$donor_id, b$samples$donor_id)
        d_ids <- sort(d_ids)
        ai <- match(d_ids, a$samples$donor_id); bi <- match(d_ids, b$samples$donor_id)
        if (length(d_ids)) {
          pair_i <- pair_i + 1L
          pair_rows[[pair_i]] <- data.frame(threshold = th, celltype = ct, contrast = con$contrast,
                                            n_paired_donors = length(d_ids), paired_donors = paste(d_ids, collapse = ";"),
                                            n_young = sum(donor_meta$age_group[match(d_ids, donor_meta$donor_id)] == "Young_under55"),
                                            n_aged = sum(donor_meta$age_group[match(d_ids, donor_meta$donor_id)] == "Aged_55plus"))
        }

        # Gene-specific paired differences; feature-absent values remain NA, never zero-imputed.
        for (g in genes) {
          x <- if (length(d_ids)) a$Y[g, ai] else numeric(0)
          y <- if (length(d_ids)) b$Y[g, bi] else numeric(0)
          ok <- is.finite(x) & is.finite(y)
          ids_g <- d_ids[ok]; delta <- y[ok] - x[ok]
          n <- length(delta)
          pt <- safe_t(delta); pw <- safe_w(delta)
          ci <- if (n >= 3L && sd(delta) > 0) tryCatch(t.test(delta)$conf.int, error = function(e) c(NA, NA)) else c(NA, NA)
          age <- age_stats(ids_g, delta)
          gene_i <- gene_i + 1L
          gene_rows[[gene_i]] <- data.frame(threshold = th, celltype = ct, analysis_scope = if (ct %in% primary_ct) "PRIMARY" else if (ct %in% secondary_ct) "EXPLORATORY" else "LOW_COVERAGE",
            contrast = con$contrast, gene_symbol = g, n_pairs = n, paired_donors = paste(ids_g, collapse = ";"),
            mean_delta_logCPM = if (n) mean(delta) else NA_real_, median_delta_logCPM = if (n) median(delta) else NA_real_,
            sd_delta_logCPM = if (n > 1L) sd(delta) else NA_real_, ci95_low = ci[1], ci95_high = ci[2],
            P_paired_t = pt, P_paired_wilcox = pw,
            n_young = age$n_young, n_aged = age$n_aged, age_rho = age$rho, P_age_permutation = age$p_perm,
            age_beta_per_10y = age$beta, age_beta_HC3_SE = age$beta_se, age_beta_HC3_low = age$beta_lo,
            age_beta_HC3_high = age$beta_hi, P_age_HC3 = age$p_hc3, LOO_same_sign = age$loo_sign,
            male_age_beta_per_10y = age$male_beta, P_male_age_permutation = age$male_p_perm,
            exclude_MM3040_beta_per_10y = age$exclude_MM3040_beta,
            P_exclude_MM3040_age_permutation = age$exclude_MM3040_p_perm,
            status = if (n >= 6L) "TESTED" else "INSUFFICIENT_PAIRED_DONORS", stringsAsFactors = FALSE)
        }

        # Module scores: use the same measurable genes in every donor and both visits.
        for (m in names(mods)) {
          mg <- mods[[m]]
          if (!length(d_ids)) {
            common <- character(0)
          } else {
            common <- mg[vapply(mg, function(g) all(is.finite(a$Y[g, ai])) && all(is.finite(b$Y[g, bi])), logical(1))]
          }
          if (length(common) >= 3L && length(common) / length(mg) >= 0.5 && length(d_ids) >= 3L) {
            vv <- cbind(a$Y[common, ai, drop = FALSE], b$Y[common, bi, drop = FALSE])
            sds <- apply(vv, 1, sd)
            keep <- is.finite(sds) & sds > 0
            common <- common[keep]
            if (length(common) >= 3L && length(common) / length(mg) >= 0.5) {
              vv <- vv[keep, , drop = FALSE]
              mu <- rowMeans(vv); sds <- apply(vv, 1, sd)
              zz <- sweep(sweep(vv, 1, mu, "-"), 1, sds, "/")
              nD <- length(d_ids)
              score1 <- colMeans(zz[, seq_len(nD), drop = FALSE])
              score2 <- colMeans(zz[, nD + seq_len(nD), drop = FALSE])
              delta <- as.numeric(score2 - score1)
              names(delta) <- d_ids
            } else delta <- rep(NA_real_, length(d_ids))
          } else {
            common <- character(0); delta <- rep(NA_real_, length(d_ids))
          }
          ok <- is.finite(delta); ids_m <- d_ids[ok]; dm <- delta[ok]; n <- length(dm)
          pt <- safe_t(dm); pw <- safe_w(dm)
          ci <- if (n >= 3L && sd(dm) > 0) tryCatch(t.test(dm)$conf.int, error = function(e) c(NA, NA)) else c(NA, NA)
          age <- age_stats(ids_m, dm)
          module_i <- module_i + 1L
          module_rows[[module_i]] <- data.frame(threshold = th, celltype = ct,
            analysis_scope = if (ct %in% primary_ct) "PRIMARY" else if (ct %in% secondary_ct) "EXPLORATORY" else "LOW_COVERAGE",
            contrast = con$contrast, module = m, n_genes_used = length(common), genes_used = paste(common, collapse = ";"),
            n_pairs = n, paired_donors = paste(ids_m, collapse = ";"),
            mean_delta_module_z = if (n) mean(dm) else NA_real_, median_delta_module_z = if (n) median(dm) else NA_real_,
            ci95_low = ci[1], ci95_high = ci[2], P_paired_t = pt, P_paired_wilcox = pw,
            n_young = age$n_young, n_aged = age$n_aged, age_rho = age$rho, P_age_permutation = age$p_perm,
            age_beta_per_10y = age$beta, age_beta_HC3_SE = age$beta_se, age_beta_HC3_low = age$beta_lo,
            age_beta_HC3_high = age$beta_hi, P_age_HC3 = age$p_hc3, LOO_same_sign = age$loo_sign,
            male_age_beta_per_10y = age$male_beta, P_male_age_permutation = age$male_p_perm,
            exclude_MM3040_beta_per_10y = age$exclude_MM3040_beta,
            P_exclude_MM3040_age_permutation = age$exclude_MM3040_p_perm,
            status = if (length(common) >= 3L && length(common) / length(mg) >= 0.5 && n >= 6L) "TESTED" else "MODULE_COVERAGE_OR_DONOR_GATE_FAILED",
            stringsAsFactors = FALSE)
          if (n) {
            for (j in seq_along(ids_m)) {
              score_i <- score_i + 1L
              dmrow <- donor_meta[match(ids_m[j], donor_meta$donor_id), , drop = FALSE]
              module_score_rows[[score_i]] <- data.frame(threshold = th, celltype = ct, contrast = con$contrast,
                module = m, donor_id = ids_m[j], age_years = dmrow$age_years, age_group = dmrow$age_group,
                sex = dmrow$sex, delta_module_z = dm[j], genes_used = paste(common, collapse = ";"))
            }
          }
        }
      }
    }
  }

  gene_res <- do.call(rbind, gene_rows)
  module_res <- do.call(rbind, module_rows)
  pair_res <- if (length(pair_rows)) do.call(rbind, pair_rows) else data.frame()
  module_scores <- if (length(module_score_rows)) do.call(rbind, module_score_rows) else data.frame()

  # BH families are predeclared: primary four cell types x 59 genes x 3 contrasts;
  # secondary plasma/platelets are a separate exploratory family.
  gene_res$q_paired_t_primary <- NA_real_; gene_res$q_age_perm_primary <- NA_real_
  gene_res$q_paired_t_secondary <- NA_real_; gene_res$q_age_perm_secondary <- NA_real_
  for (th in thresholds) {
    ip <- which(gene_res$threshold == th & gene_res$analysis_scope == "PRIMARY")
    is <- which(gene_res$threshold == th & gene_res$analysis_scope == "EXPLORATORY")
    if (length(ip)) {
      gene_res$q_paired_t_primary[ip] <- p.adjust(gene_res$P_paired_t[ip], "BH", n = length(primary_ct) * 59L * nrow(contrasts))
      gene_res$q_age_perm_primary[ip] <- p.adjust(gene_res$P_age_permutation[ip], "BH", n = length(primary_ct) * 59L * nrow(contrasts))
    }
    if (length(is)) {
      gene_res$q_paired_t_secondary[is] <- p.adjust(gene_res$P_paired_t[is], "BH", n = length(secondary_ct) * 59L * nrow(contrasts))
      gene_res$q_age_perm_secondary[is] <- p.adjust(gene_res$P_age_permutation[is], "BH", n = length(secondary_ct) * 59L * nrow(contrasts))
    }
  }
  module_res$q_paired_t_primary <- NA_real_; module_res$q_age_perm_primary <- NA_real_
  module_res$q_paired_t_secondary <- NA_real_; module_res$q_age_perm_secondary <- NA_real_
  for (th in thresholds) {
    ip <- which(module_res$threshold == th & module_res$analysis_scope == "PRIMARY")
    is <- which(module_res$threshold == th & module_res$analysis_scope == "EXPLORATORY")
    if (length(ip)) {
      module_res$q_paired_t_primary[ip] <- p.adjust(module_res$P_paired_t[ip], "BH", n = length(primary_ct) * 6L * nrow(contrasts))
      module_res$q_age_perm_primary[ip] <- p.adjust(module_res$P_age_permutation[ip], "BH", n = length(primary_ct) * 6L * nrow(contrasts))
    }
    if (length(is)) {
      module_res$q_paired_t_secondary[is] <- p.adjust(module_res$P_paired_t[is], "BH", n = length(secondary_ct) * 6L * nrow(contrasts))
      module_res$q_age_perm_secondary[is] <- p.adjust(module_res$P_age_permutation[is], "BH", n = length(secondary_ct) * 6L * nrow(contrasts))
    }
  }

  writef(gene_res[gene_res$analysis_scope == "PRIMARY", ], "02_paired_DE/01_PRIMARY_GENE_PAIRED_DE.csv")
  writef(gene_res[gene_res$analysis_scope == "EXPLORATORY", ], "02_paired_DE/02_SECONDARY_GENE_PAIRED_DE.csv")
  writef(module_res[module_res$analysis_scope == "PRIMARY", ], "02_paired_DE/03_PRIMARY_MODULE_PAIRED_DE.csv")
  writef(module_res[module_res$analysis_scope == "EXPLORATORY", ], "02_paired_DE/04_SECONDARY_MODULE_PAIRED_DE.csv")
  writef(pair_res, "01_audit/PAIRED_DONOR_SETS.csv")
  writef(module_scores, "04_trajectories/01_PAIRED_MODULE_DELTA_SCORES.csv")

  writef(gene_res[gene_res$analysis_scope == "PRIMARY", ], "03_age_modification/01_PRIMARY_GENE_AGE_MODIFIED_TRAJECTORIES.csv")
  writef(module_res[module_res$analysis_scope == "PRIMARY", ], "03_age_modification/02_PRIMARY_MODULE_AGE_MODIFIED_TRAJECTORIES.csv")
  writef(gene_res[gene_res$analysis_scope == "EXPLORATORY", ], "05_sensitivity/01_SECONDARY_GENE_AGE_MODIFICATION.csv")
  writef(module_res[module_res$analysis_scope == "EXPLORATORY", ], "05_sensitivity/02_SECONDARY_MODULE_AGE_MODIFICATION.csv")

  # ---- 5. Donor-level three-timepoint module trajectories --------------------
  traj_rows <- list(); ti <- 0L
  for (th in thresholds) for (ct in all_ct) {
    m4 <- build_matrix(ct, "4h", th); m24 <- build_matrix(ct, "24h", th); m72 <- build_matrix(ct, "72h", th)
    ids3 <- Reduce(intersect, list(m4$samples$donor_id, m24$samples$donor_id, m72$samples$donor_id))
    ids3 <- sort(ids3)
    if (length(ids3) < 6L) next
    i4 <- match(ids3, m4$samples$donor_id); i24 <- match(ids3, m24$samples$donor_id); i72 <- match(ids3, m72$samples$donor_id)
    for (m in names(mods)) {
      mg <- mods[[m]]
      common <- mg[vapply(mg, function(g) all(is.finite(m4$Y[g, i4])) && all(is.finite(m24$Y[g, i24])) && all(is.finite(m72$Y[g, i72])), logical(1))]
      if (length(common) < 3L || length(common) / length(mg) < 0.5) next
      vv <- cbind(m4$Y[common, i4, drop = FALSE], m24$Y[common, i24, drop = FALSE], m72$Y[common, i72, drop = FALSE])
      sds <- apply(vv, 1, sd); keep <- is.finite(sds) & sds > 0
      common <- common[keep]; vv <- vv[keep, , drop = FALSE]
      if (length(common) < 3L || length(common) / length(mg) < 0.5) next
      mu <- rowMeans(vv); sds <- apply(vv, 1, sd)
      zz <- sweep(sweep(vv, 1, mu, "-"), 1, sds, "/")
      n3 <- length(ids3)
      sc <- rbind(`4h` = colMeans(zz[, seq_len(n3), drop = FALSE]),
                  `24h` = colMeans(zz[, n3 + seq_len(n3), drop = FALSE]),
                  `72h` = colMeans(zz[, 2L * n3 + seq_len(n3), drop = FALSE]))
      for (j in seq_along(ids3)) for (tp in rownames(sc)) {
        dm <- donor_meta[match(ids3[j], donor_meta$donor_id), , drop = FALSE]
        ti <- ti + 1L
        traj_rows[[ti]] <- data.frame(threshold = th, celltype = ct, module = m,
          donor_id = ids3[j], age_years = dm$age_years, age_group = dm$age_group,
          sex = dm$sex, timepoint = tp, module_z_score = sc[tp, j],
          n_genes_used = length(common), genes_used = paste(common, collapse = ";"))
      }
    }
  }
  trajectories <- if (length(traj_rows)) do.call(rbind, traj_rows) else data.frame()
  writef(trajectories, "04_trajectories/02_DONOR_MODULE_TRAJECTORIES_4H_24H_72H.csv")

  # Key candidate genes, preserving donor/timepoint values and cell-count thresholds.
  key_genes <- c("BST1", "NAMPT", "SIRT3", "SIRT5", "PARP6", "PARP10", "PARP12",
                 "NADSYN1", "IDO1", "SOD2", "NMNAT3", "TXNRD2", "CD38", "SLC25A51")
  kg <- trauma[trauma$gene_symbol %in% key_genes & trauma$celltype %in% all_ct, , drop = FALSE]
  kg$age_years <- donor_meta$age_years[match(kg$donor_id, donor_meta$donor_id)]
  kg$age_group <- donor_meta$age_group[match(kg$donor_id, donor_meta$donor_id)]
  kg <- kg[order(kg$celltype, kg$gene_symbol, kg$timepoint, kg$donor_id), , drop = FALSE]
  writef(kg, "04_trajectories/03_KEY_GENE_DONOR_TRAJECTORIES.csv")

  # Compact summary of paired-test counts and q-value hits, separated by threshold.
  sum_rows <- list(); si <- 0L
  for (th in thresholds) for (scope in c("PRIMARY", "EXPLORATORY")) {
    gg <- gene_res[gene_res$threshold == th & gene_res$analysis_scope == scope, , drop = FALSE]
    mm <- module_res[module_res$threshold == th & module_res$analysis_scope == scope, , drop = FALSE]
    si <- si + 1L
    sum_rows[[si]] <- data.frame(threshold = th, scope = scope,
      gene_tests_attempted = nrow(gg), gene_paired_t_q05 = sum(gg$q_paired_t_primary < 0.05 | gg$q_paired_t_secondary < 0.05, na.rm = TRUE),
      gene_age_perm_q05 = sum(gg$q_age_perm_primary < 0.05 | gg$q_age_perm_secondary < 0.05, na.rm = TRUE),
      module_tests_attempted = nrow(mm), module_paired_t_q05 = sum(mm$q_paired_t_primary < 0.05 | mm$q_paired_t_secondary < 0.05, na.rm = TRUE),
      module_age_perm_q05 = sum(mm$q_age_perm_primary < 0.05 | mm$q_age_perm_secondary < 0.05, na.rm = TRUE))
  }
  writef(do.call(rbind, sum_rows), "00_logs/RESULT_SUMMARY.csv")

  # Exploratory PDF: donor-level module profiles. Not a publication-ready figure.
  pdf(file.path(OUT, "06_figures", "Exploratory_Donor_Module_Trajectories.pdf"), width = 8.5, height = 6.5)
  for (ct in primary_ct) for (m in names(mods)[c(1, 2, 5, 6)]) {
    q <- trajectories[trajectories$threshold == 20 & trajectories$celltype == ct & trajectories$module == m, , drop = FALSE]
    if (!nrow(q)) next
    plot(NA, xlim = c(1, 3), ylim = range(q$module_z_score, finite = TRUE),
         xaxt = "n", xlab = "Trauma sampling time", ylab = "Module score (gene-wise z mean)",
         main = paste(ct, m, "MIN20"))
    axis(1, at = 1:3, labels = c("4h", "24h", "72h"))
    for (id in unique(q$donor_id)) {
      qi <- q[q$donor_id == id, , drop = FALSE]
      qi <- qi[match(c("4h", "24h", "72h"), qi$timepoint), , drop = FALSE]
      if (all(is.finite(qi$module_z_score))) {
        cc <- if (qi$age_group[1] == "Aged_55plus") "firebrick3" else "steelblue4"
        lines(1:3, qi$module_z_score, type = "b", pch = 16, col = cc)
      }
    }
    legend("topright", legend = c("Young <55", "Aged ≥55"), col = c("steelblue4", "firebrick3"),
           lty = 1, pch = 16, bty = "n", cex = 0.8)
  }
  dev.off()

  # Final integrity summary.
  writef(data.frame(input_rows = nrow(z), trauma_rows = nrow(trauma),
    n_donors = length(unique(trauma$donor_id)), n_genes = length(unique(z$gene_symbol)),
    n_celltypes = length(unique(trauma$celltype)), n_trauma_libraries = length(unique(trauma$gsm)),
    n_4h_donors = length(tp_donors$`4h`), n_24h_donors = length(tp_donors$`24h`),
    n_72h_donors = length(tp_donors$`72h`), n_missing_72h_donors = length(missing_72),
    max_log_expression_recalculation_difference = max_expr_diff,
    n_primary_celltypes = length(primary_ct), n_contrasts = nrow(contrasts),
    n_permutations = BPERM, controls_used = 0L), "01_audit/FINAL_INPUT_AND_MODEL_AUDIT.csv")

  status("COMPLETE_DONOR_AWARE_LONGITUDINAL_EXPLORATORY",
         "Paired donor-level DE and age-modified trajectories completed; exploratory, not causal.")
  logg("Stage 6.6.3.2.4 completed successfully.")

}, error = function(e) {
  logg("ERROR: ", conditionMessage(e))
  try(status("BLOCKED_RUNTIME_REVIEW", conditionMessage(e)), silent = TRUE)
  stop(conditionMessage(e), call. = FALSE)
})
