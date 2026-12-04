###############################################################################
# RESULT 1 — RESUME AFTER LMM FITTING (v1.0.2)
#
# Use this file ONLY in the existing R session in which Sections 1–11 have
# already completed and the following objects remain in the Environment:
# combat_met, combat_prot, pamper_prot, pamper_met,
# combat_met_results, combat_prot_results, pamper_prot_results,
# pamper_met_descriptive, timepoint_counts, audit.
#
# This file does NOT refit any feature-wise mixed models.
###############################################################################

needed_objects <- c(
  "combat_met", "combat_prot", "pamper_prot", "pamper_met",
  "combat_met_results", "combat_prot_results", "pamper_prot_results",
  "pamper_met_descriptive", "timepoint_counts", "audit",
  "OUTPUT_ROOT", "required_packages"
)
missing_objects <- needed_objects[
  !vapply(needed_objects, exists, logical(1), inherits = TRUE)
]
if (length(missing_objects) > 0L) {
  stop(
    "Cannot resume: required objects are missing from the current R session: ",
    paste(missing_objects, collapse = ", "),
    ". Do not run this resume file in a fresh R session."
  )
}

# Preserve fitted model objects before figure/table generation.
dir.create(
  file.path(OUTPUT_ROOT, "08_model_objects"),
  recursive = TRUE,
  showWarnings = FALSE
)
save(
  combat_met, combat_prot, pamper_prot, pamper_met,
  combat_met_results, combat_prot_results, pamper_prot_results,
  pamper_met_descriptive, timepoint_counts, audit,
  file = file.path(
    OUTPUT_ROOT, "08_model_objects",
    "Result1_intermediate_workspace_after_LMM.RData"
  )
)
message("Saved intermediate workspace. No models will be refitted.")

# 12. FIGURE GENERATION FOR LMM RESULTS
# =============================================================================

save_ggplot_formats <- function(plot, stem, width = 10, height = 7) {
  pdf_path <- file.path(OUTPUT_ROOT, "06_figures", paste0(stem, ".pdf"))
  ggsave(pdf_path, plot, width = width, height = height)

  if (SAVE_PNG) {
    ggsave(
      file.path(OUTPUT_ROOT, "06_figures", paste0(stem, ".png")),
      plot, width = width, height = height, dpi = PNG_DPI
    )
  }

  if (SAVE_TIFF) {
    ggsave(
      file.path(OUTPUT_ROOT, "06_figures", paste0(stem, ".tiff")),
      plot, width = width, height = height, dpi = TIFF_DPI,
      compression = "lzw"
    )
  }
}

make_lmm_figures <- function(results, dataset, assay, contrast_reference,
                             stem_prefix) {

  omni <- results$omnibus
  con <- results$contrasts
  means <- results$means

  if (nrow(omni) == 0L) return(invisible(NULL))

  # Volcano-like plot of omnibus timepoint association.
  volcano <- omni %>%
    mutate(
      neglog10_q = -log10(pmax(q_BH, .Machine$double.xmin)),
      significant = q_BH < 0.05
    )

  p_volcano <- ggplot(
    volcano,
    aes(x = F_timepoint, y = neglog10_q)
  ) +
    geom_point(aes(alpha = significant), size = 1.5, na.rm = TRUE) +
    scale_alpha_manual(values = c(`FALSE` = 0.45, `TRUE` = 0.9)) +
    theme_bw(base_size = 10) +
    labs(
      title = paste(dataset, assay, "global timepoint effects"),
      x = "F statistic for omnibus timepoint effect",
      y = expression(-log[10]("BH-adjusted q"))
    ) +
    theme(legend.position = "none")

  save_ggplot_formats(
    p_volcano,
    paste0(stem_prefix, "_omnibus_timepoint_associations"),
    width = 8, height = 6
  )

  # Resolve plotting timepoint levels OUTSIDE dplyr::mutate().
  # This avoids data-mask name resolution accidentally shadowing the
  # make_lmm_figures() function argument `dataset`.
  level_key <- if (identical(dataset, "COMBAT")) {
    "COMBAT"
  } else if (identical(dataset, "PAMPer") &&
             identical(assay, "proteomics")) {
    "PAMPer_proteomics"
  } else if (identical(dataset, "PAMPer") &&
             identical(assay, "metabolomics")) {
    "PAMPer_metabolomics"
  } else {
    NA_character_
  }

  plot_time_levels <- if (is.na(level_key)) {
    character()
  } else {
    time_levels_for(level_key)
  }

  if (length(plot_time_levels) == 0L) {
    stop("No plotting timepoint levels defined for dataset=", dataset,
         ", assay=", assay)
  }

  # Top feature trajectory panels from model-estimated marginal means.
  if (!is.null(means) && nrow(means) > 0L) {
    top_ids <- omni %>%
      filter(!is.na(q_BH)) %>%
      arrange(q_BH, p_timepoint) %>%
      slice_head(n = N_TOP_TRAJECTORY) %>%
      pull(internal_feature_id)

    traj <- means %>%
      filter(internal_feature_id %in% top_ids) %>%
      mutate(
        timepoint = factor(
          as.character(timepoint),
          levels = plot_time_levels
        )
      )

    if (nrow(traj) > 0L) {
      p_traj <- ggplot(
        traj,
        aes(x = timepoint, y = emmean, group = 1)
      ) +
        geom_line(linewidth = 0.45, colour = "grey35") +
        geom_point(size = 1.5) +
        geom_errorbar(
          aes(ymin = lower.CL, ymax = upper.CL),
          width = 0.15, linewidth = 0.35
        ) +
        facet_wrap(~ feature_id, scales = "free_y", ncol = 3) +
        theme_bw(base_size = 9) +
        labs(
          title = paste(dataset, assay, "top temporal features"),
          subtitle = paste0(
            "Model-estimated marginal means; reference category: ",
            contrast_reference
          ),
          x = "Timepoint",
          y = "Estimated marginal mean"
        ) +
        theme(
          axis.text.x = element_text(angle = 35, hjust = 1),
          strip.text = element_text(size = 7),
          plot.title = element_text(face = "bold")
        )

      save_ggplot_formats(
        p_traj,
        paste0(stem_prefix, "_top_feature_trajectories"),
        width = 12, height = 9
      )

      # Heatmap of estimated marginal means for the most significant features.
      hm <- traj %>%
        select(internal_feature_id, timepoint, emmean) %>%
        distinct() %>%
        pivot_wider(
          names_from = timepoint,
          values_from = emmean
        ) %>%
        as.data.frame()

      rownames(hm) <- hm$internal_feature_id
      hm$internal_feature_id <- NULL
      hm <- as.matrix(hm)

      if (nrow(hm) >= 2L && ncol(hm) >= 2L) {
        row_sd <- apply(hm, 1, sd, na.rm = TRUE)
        keep <- is.finite(row_sd) & row_sd > 0
        hm <- hm[keep, , drop = FALSE]

        if (nrow(hm) >= 2L) {
          z <- t(scale(t(hm)))
          z[!is.finite(z)] <- NA_real_
          z <- z[stats::complete.cases(z), , drop = FALSE]

          if (nrow(z) >= 2L) {
          pdf(
            file.path(
              OUTPUT_ROOT, "06_figures",
              paste0(stem_prefix, "_top_feature_heatmap.pdf")
            ),
            width = 10, height = 8
          )
          pheatmap::pheatmap(
            z,
            cluster_rows = TRUE,
            cluster_cols = FALSE,
            na_col = "grey90",
            main = paste(dataset, assay, "top feature timepoint heatmap"),
            fontsize = 7
          )
          dev.off()
          }
        }
      }
    }
  }

  # Contrast plot: effect estimates against the designated reference.
  if (!is.null(con) && nrow(con) > 0L) {
    con_ref <- con %>%
      filter(reference_timepoint == contrast_reference)

    if ("q_BH_within_contrast" %in% names(con_ref)) {
      con_ref$q_plot <- con_ref$q_BH_within_contrast
    } else if ("q_BH_global" %in% names(con_ref)) {
      con_ref$q_plot <- con_ref$q_BH_global
    } else {
      con_ref$q_plot <- NA_real_
    }

    con_ref$neglog10_q <- -log10(
      pmax(con_ref$q_plot, .Machine$double.xmin)
    )

    if (nrow(con_ref) > 0L) {
      p_con <- ggplot(
        con_ref,
        aes(x = estimate, y = neglog10_q)
      ) +
        geom_point(aes(alpha = q_plot < 0.05), size = 1.4, na.rm = TRUE) +
        geom_vline(xintercept = 0, linetype = 2, colour = "grey50") +
        scale_alpha_manual(values = c(`FALSE` = 0.45, `TRUE` = 0.9)) +
        theme_bw(base_size = 10) +
        labs(
          title = paste(dataset, assay, "contrasts versus", contrast_reference),
          x = "Estimated difference from reference",
          y = expression(-log[10]("BH-adjusted q"))
        ) +
        theme(legend.position = "none")

      save_ggplot_formats(
        p_con,
        paste0(stem_prefix, "_contrasts_vs_", contrast_reference),
        width = 8, height = 6
      )
    }
  }

  invisible(NULL)
}

make_lmm_figures(
  combat_met_results, "COMBAT", "metabolomics", "HC",
  "Figure_R1_COMBAT_metabolomics"
)

make_lmm_figures(
  combat_prot_results, "COMBAT", "proteomics", "HC",
  "Figure_R1_COMBAT_proteomics"
)

make_lmm_figures(
  pamper_prot_results, "PAMPer", "proteomics", "ED",
  "Figure_R1_PAMPer_proteomics"
)

# =============================================================================
# 13. RESULT 1 SUMMARY TABLES
# =============================================================================

count_significant <- function(x) {
  if (is.null(x) || nrow(x) == 0L || !"q_BH" %in% names(x)) return(NA_integer_)
  sum(x$q_BH < 0.05, na.rm = TRUE)
}

result_summary <- bind_rows(
  data.frame(
    dataset = "COMBAT",
    assay = "metabolomics",
    n_observations = nrow(combat_met$matrix),
    n_features = ncol(combat_met$matrix),
    n_subjects = n_distinct(combat_met$metadata$subject_id),
    n_features_modelled = nrow(combat_met_results$omnibus),
    n_features_q05 = count_significant(combat_met_results$omnibus),
    analysis_type = "Repeated-measures LMM",
    stringsAsFactors = FALSE
  ),
  data.frame(
    dataset = "COMBAT",
    assay = "proteomics",
    n_observations = nrow(combat_prot$matrix),
    n_features = ncol(combat_prot$matrix),
    n_subjects = n_distinct(combat_prot$metadata$subject_id),
    n_features_modelled = nrow(combat_prot_results$omnibus),
    n_features_q05 = count_significant(combat_prot_results$omnibus),
    analysis_type = "Repeated-measures LMM",
    stringsAsFactors = FALSE
  ),
  data.frame(
    dataset = "PAMPer",
    assay = "proteomics",
    n_observations = nrow(pamper_prot$matrix),
    n_features = ncol(pamper_prot$matrix),
    n_subjects = n_distinct(pamper_prot$metadata$subject_id),
    n_features_modelled = nrow(pamper_prot_results$omnibus),
    n_features_q05 = count_significant(pamper_prot_results$omnibus),
    analysis_type = "Independent longitudinal validation LMM",
    stringsAsFactors = FALSE
  ),
  data.frame(
    dataset = "PAMPer",
    assay = "metabolomics",
    n_observations = nrow(pamper_met$matrix),
    n_features = ncol(pamper_met$matrix),
    n_subjects = NA_integer_,
    n_features_modelled = 0L,
    n_features_q05 = NA_integer_,
    analysis_type = paste(
      "Descriptive only; patient-level identity not independently verified"
    ),
    stringsAsFactors = FALSE
  )
)

write_csv_safe(
  result_summary,
  file.path(OUTPUT_ROOT, "07_tables", "Result1_overall_summary.csv")
)

# Combine major result tables into one workbook.
wb <- openxlsx::createWorkbook()

add_sheet <- function(wb, sheet, data) {
  openxlsx::addWorksheet(wb, sheet)
  openxlsx::writeData(wb, sheet, as.data.frame(data))
  openxlsx::freezePane(wb, sheet, firstRow = TRUE)
  openxlsx::setColWidths(
    wb, sheet, cols = seq_len(max(1, ncol(as.data.frame(data)))),
    widths = "auto"
  )
}

safe_sheet_data <- function(x, label) {
  if (is.null(x) || ncol(as.data.frame(x)) == 0L) {
    return(data.frame(note = paste("No rows available for", label)))
  }
  as.data.frame(x)
}

add_sheet(wb, "Overall_summary", safe_sheet_data(result_summary, "overall summary"))
add_sheet(wb, "Sample_counts", safe_sheet_data(timepoint_counts, "sample counts"))
add_sheet(wb, "Input_audit", safe_sheet_data(audit, "input audit"))
add_sheet(wb, "COMBAT_met_omnibus",
          safe_sheet_data(combat_met_results$omnibus, "COMBAT metabolomics omnibus"))

add_sheet(wb, "COMBAT_met_contrasts",
          safe_sheet_data(combat_met_results$contrasts, "COMBAT metabolomics contrasts"))
add_sheet(wb, "COMBAT_prot_omnibus",
          safe_sheet_data(combat_prot_results$omnibus, "COMBAT proteomics omnibus"))
add_sheet(wb, "COMBAT_prot_contrasts",
          safe_sheet_data(combat_prot_results$contrasts, "COMBAT proteomics contrasts"))
add_sheet(wb, "PAMPer_prot_omnibus",
          safe_sheet_data(pamper_prot_results$omnibus, "PAMPer proteomics omnibus"))
add_sheet(wb, "PAMPer_prot_contrasts",
          safe_sheet_data(pamper_prot_results$contrasts, "PAMPer proteomics contrasts"))
add_sheet(
  wb, "PAMPer_met_descriptive",
  safe_sheet_data(pamper_met_descriptive$summary, "PAMPer metabolomics descriptive summary")
)

openxlsx::saveWorkbook(
  wb,
  file.path(OUTPUT_ROOT, "07_tables", "Result1_all_tables.xlsx"),
  overwrite = TRUE
)

# =============================================================================
# 14. SAVE MODEL RESULTS AND REPRODUCIBILITY INFORMATION
# =============================================================================

saveRDS(
  list(
    COMBAT_metabolomics = combat_met_results,
    COMBAT_proteomics = combat_prot_results,
    PAMPer_proteomics = pamper_prot_results,
    PAMPer_metabolomics_descriptive = pamper_met_descriptive
  ),
  file.path(OUTPUT_ROOT, "08_model_objects", "Result1_model_results.rds")
)

capture.output(
  sessionInfo(),
  file = file.path(OUTPUT_ROOT, "00_logs", "R_sessionInfo.txt")
)

# Save package versions.
package_versions <- data.frame(
  package = required_packages,
  version = vapply(
    required_packages,
    function(p) as.character(utils::packageVersion(p)),
    character(1)
  ),
  stringsAsFactors = FALSE
)

write_csv_safe(
  package_versions,
  file.path(OUTPUT_ROOT, "00_logs", "R_package_versions.csv")
)

# Save script checksum if this script is saved to disk.
script_path <- tryCatch(
  normalizePath(sys.frame(1)$ofile, winslash = "/", mustWork = FALSE),
  error = function(e) NA_character_
)

if (!is.na(script_path) && file.exists(script_path)) {
  writeLines(
    paste0("Script: ", script_path, "\nSHA256: ", sha256_file(script_path)),
    con = file.path(OUTPUT_ROOT, "00_logs", "script_SHA256.txt")
  )
}

log_message("RESULT 1 SCRIPT COMPLETED SUCCESSFULLY.")
log_message("Results directory: ", OUTPUT_ROOT)

cat(
  "\nRESULT 1 analysis completed.\n",
  "Please inspect the following first:\n",
  "1) 07_tables/Result1_overall_summary.csv\n",
  "2) 01_input_validation/Result1_input_matrix_audit.csv\n",
  "3) 00_logs/Result1_execution_log.txt\n",
  "4) 06_figures/\n",
  sep = ""
)

###############################################################################
# END OF SCRIPT
###############################################################################
