###
# analysis_template.R
#
# GO enrichment of DESeq2 Wald results and WGCNA modules with GOfeR, followed
# by combined output tables and figures.
###
setwd("/path/to/working/directory")

# Clear environment, graphics, and console. Collect garbage
{
  rm(list = ls())
  graphics.off()
  cat("\014")
  gc()
}

# Load libraries
library(gofer)

################################################################################
# Setup
################################################################################
{
  # Inputs
  deseq2_dir      <- "/path/to/DESeq2_results"
  kme_dir         <- "/path/to/kME_matrices"
  annotation_file <- "/path/to/GO_annotations.tsv"
  go_file         <- NULL   # NULL: download the current go.obo
  config_file     <- NULL   # NULL: no config file; see write_config()

  # kME matrices: one per network, named by network
  kme_files <- c(AOB = file.path(kme_dir, "AOB", "kME_matrix_AOB.tsv"),
                 MOE = file.path(kme_dir, "MOE", "kME_matrix_MOE.tsv"),
                 MeA = file.path(kme_dir, "MeA", "kME_matrix_MeA.tsv"),
                 NAc = file.path(kme_dir, "NAc", "kME_matrix_NAc.tsv"),
                 OB  = file.path(kme_dir, "OB",  "kME_matrix_OB.tsv"),
                 VNO = file.path(kme_dir, "VNO", "kME_matrix_VNO.tsv"))

  # Outputs
  out_deseq2  <- "gofer_Results/DESeq2"
  out_modules <- "gofer_Results/Modules"
  out_tables  <- "gofer_Results/Tables"
  out_figures <- "gofer_Results/Figures"
  out_rds     <- "gofer_Results"   # used only by the optional saveRDS() lines

  # Analysis
  cpus               <- NULL   # NULL: all physical cores
  namespaces         <- "BP,MF,CC"   # GO namespaces tested; figures show BP
  score_methods      <- "mwu,fisher,pr"
  module_methods     <- "signed_kme_mwu"
  report_fdr         <- 0.05
  min_genes          <- 5
  max_genes_fraction <- 0.1
  pr_seed            <- 1

  # Term reduction
  reduce_methods       <- "ic"
  similarity_threshold <- 0.4

  # Figures
  fig_dpi        <- 600
  fig_top_terms  <- 10
  fig_top_themes <- 10
  fig_colors     <- list(color_up   = "#B2182B",
                         color_down = "#2166AC",
                         dots_colors = "viridis")

  # Table, method, direction and network shown in the detailed figures
  focal_table     <- "F_VNO_WALD_DE"
  focal_method    <- "mwu"
  focal_direction <- "up"
  focal_network   <- "AOB"

  dir.create(out_tables,  showWarnings = FALSE, recursive = TRUE)
  dir.create(out_figures, showWarnings = FALSE, recursive = TRUE)
}

################################################################################
# Run GOfeR on the DESeq2 tables
#
# Every file in deseq2_dir is one table, named after the file.
################################################################################
{
  res_deseq2 <- enrich_scores(deseq2_dir, annotation_file,
                              config               = config_file,
                              go_file              = go_file,
                              namespace            = namespaces,
                              methods              = score_methods,
                              report_fdr           = report_fdr,
                              min_genes            = min_genes,
                              max_genes_fraction   = max_genes_fraction,
                              pr_seed              = pr_seed,
                              reduce_methods       = reduce_methods,
                              similarity_threshold = similarity_threshold,
                              cpus                 = cpus,
                              output_dir           = out_deseq2)

  # Optional: keep the result object for later sessions
  #saveRDS(res_deseq2, file.path(out_rds, "gofer_DESeq2.rds"))
}

################################################################################
# Run GOfeR on the WGCNA modules
#
# One kME matrix per network. Networks take the names given in kme_files.
################################################################################
{
  res_modules <- enrich_modules(as.list(kme_files), annotation_file,
                                config               = config_file,
                                go_file              = go_file,
                                namespace            = namespaces,
                                module_methods       = module_methods,
                                report_fdr           = report_fdr,
                                min_genes            = min_genes,
                                max_genes_fraction   = max_genes_fraction,
                                pr_seed              = pr_seed,
                                reduce_methods       = reduce_methods,
                                similarity_threshold = similarity_threshold,
                                cpus                 = cpus,
                                output_dir           = out_modules)

  # Optional: keep the result object for later sessions
  #saveRDS(res_modules, file.path(out_rds, "gofer_Modules.rds"))
}

################################################################################
# Tables: DESeq2
#
# Tables without rows (nothing significant) are not written.
################################################################################
{
  # Number of significant terms per table, method and direction
  deseq2_summary <- summary(res_deseq2)
  write.table(deseq2_summary, file.path(out_tables, "DESeq2_summary.tsv"),
              sep = "\t", quote = FALSE, row.names = FALSE)

  # Significant terms of all tables in one long table
  deseq2_long <- significant_terms(res_deseq2)
  if (nrow(deseq2_long) > 0) {
    deseq2_long$multifunctionality <- signif(deseq2_long$multifunctionality, 4)
    deseq2_long$p_value            <- signif(deseq2_long$p_value, 4)
    deseq2_long$fdr                <- signif(deseq2_long$fdr, 4)
    write.table(deseq2_long, file.path(out_tables, "DESeq2_significant_terms.tsv"),
                sep = "\t", quote = FALSE, row.names = FALSE)

    # FDR of every term significant in at least one table: terms of all
    # namespaces in rows, table|method|direction in columns
    deseq2_wide <- unique(deseq2_long[, c("namespace", "term_id", "term_name")])
    deseq2_wide <- deseq2_wide[order(deseq2_wide$namespace, deseq2_wide$term_id), ]
    for (k in results(res_deseq2)) {
      deseq2_wide[[k]] <- NA_real_
      for (ns in unique(deseq2_wide$namespace)) {
        tab  <- results(res_deseq2, k, namespace = ns)
        rows <- deseq2_wide$namespace == ns
        deseq2_wide[[k]][rows] <- signif(tab$fdr[match(deseq2_wide$term_id[rows], tab$term_id)], 4)
      }
    }
    write.table(deseq2_wide, file.path(out_tables, "DESeq2_term_fdr_matrix.tsv"),
                sep = "\t", quote = FALSE, row.names = FALSE, na = "")
  }

  # Themes of all tables in one long table
  deseq2_themes <- all_themes(res_deseq2)
  if (nrow(deseq2_themes) > 0) {
    deseq2_themes$min_fdr <- signif(deseq2_themes$min_fdr, 4)
    write.table(deseq2_themes, file.path(out_tables, "DESeq2_themes.tsv"),
                sep = "\t", quote = FALSE, row.names = FALSE)
  }
}

################################################################################
# Tables: modules
################################################################################
{
  # Number of significant terms per module
  modules_summary <- summary(res_modules)
  write.table(modules_summary, file.path(out_tables, "Modules_summary.tsv"),
              sep = "\t", quote = FALSE, row.names = FALSE)

  # Significant terms of all modules in one long table
  modules_long <- significant_terms(res_modules)
  if (nrow(modules_long) > 0) {
    modules_long$multifunctionality <- signif(modules_long$multifunctionality, 4)
    modules_long$p_value            <- signif(modules_long$p_value, 4)
    modules_long$fdr                <- signif(modules_long$fdr, 4)
    write.table(modules_long, file.path(out_tables, "Modules_significant_terms.tsv"),
                sep = "\t", quote = FALSE, row.names = FALSE)
  }

  # Themes of all modules in one long table
  modules_themes <- all_themes(res_modules)
  if (nrow(modules_themes) > 0) {
    modules_themes$min_fdr <- signif(modules_themes$min_fdr, 4)
    write.table(modules_themes, file.path(out_tables, "Modules_themes.tsv"),
                sep = "\t", quote = FALSE, row.names = FALSE)
  }

  # Recurrence: number of modules in which each term is significant, one
  # table per namespace and network
  for (ns in unique(modules_summary$namespace)) {
    for (network in recurrence(res_modules, namespace = ns)) {
      write.table(recurrence(res_modules, network, namespace = ns),
                  file.path(out_tables, paste0("Modules_recurrence_", network, "_", ns, ".tsv")),
                  sep = "\t", quote = FALSE, row.names = FALSE)
    }
  }
}

################################################################################
# Figures: DESeq2
#
# Figures show namespace BP; add namespace = "MF" or namespace = c("BP", "MF", "CC")
# to a plot call for other namespaces. A figure is skipped when its tables
# have no significant terms.
################################################################################
{
  # Dot plot of all tables, one per method that was run
  for (method in unique(deseq2_summary$method)) {
    plot_dots(res_deseq2, "*", method, top_terms = fig_top_terms,
              file = file.path(out_figures, paste0("DESeq2_dots_", method, ".png")),
              dpi = fig_dpi, colors = fig_colors)
  }

  # Theme dot plot of all tables for the focal method
  if (nrow(deseq2_themes) > 0 && focal_method %in% deseq2_themes$method) {
    plot_theme_dots(res_deseq2, "*", focal_method, top_themes = fig_top_themes,
                    file = file.path(out_figures, paste0("DESeq2_theme_dots_", focal_method, ".png")),
                    dpi = fig_dpi, colors = fig_colors)
  }

  # Focal table: all methods and directions
  if (focal_table %in% deseq2_summary$table) {
    plot_dots(res_deseq2, focal_table, top_terms = fig_top_terms,
              file = file.path(out_figures, paste0(focal_table, "_dots.png")),
              dpi = fig_dpi, colors = fig_colors)
  } else {
    message("Focal table '", focal_table, "' is not among the DESeq2 tables; focal figures skipped")
  }

  # Focal table, method and direction: dendrogram, GO graph, theme graph
  focal_key  <- paste(focal_table, focal_method, focal_direction, sep = "|")
  focal_stem <- file.path(out_figures, paste(focal_table, focal_method, focal_direction, sep = "_"))
  if (focal_key %in% results(res_deseq2)) {
    plot_dendrogram(res_deseq2, focal_table, focal_method, focal_direction,
                    file = paste0(focal_stem, "_dendrogram.png"), dpi = fig_dpi, colors = fig_colors)
    plot_go_graph(res_deseq2, focal_table, focal_method, focal_direction, top_terms = fig_top_terms,
                  file = paste0(focal_stem, "_graph.png"), dpi = fig_dpi, colors = fig_colors)
    if (nrow(deseq2_themes) > 0) {
      plot_theme_graph(res_deseq2, focal_table, focal_method, focal_direction, top_themes = fig_top_themes,
                       file = paste0(focal_stem, "_theme_graph.png"), dpi = fig_dpi, colors = fig_colors)
    }
  } else {
    message("No result table '", focal_key, "'; dendrogram and graphs skipped")
  }
}

################################################################################
# Figures: modules
################################################################################
{
  # Dot plot and theme dot plot of all modules in the focal network, one per
  # module method that was run
  if (focal_network %in% modules_summary$network) {
    for (method in unique(modules_summary$method)) {
      plot_dots(res_modules, focal_network, "*", method, top_terms = fig_top_terms,
                file = file.path(out_figures, paste0("Modules_", focal_network, "_", method, "_dots.png")),
                dpi = fig_dpi, colors = fig_colors)
      if (nrow(modules_themes) > 0) {
        plot_theme_dots(res_modules, focal_network, "*", method, top_themes = fig_top_themes,
                        file = file.path(out_figures, paste0("Modules_", focal_network, "_", method, "_theme_dots.png")),
                        dpi = fig_dpi, colors = fig_colors)
      }
    }
  } else {
    message("Focal network '", focal_network, "' is not among the networks; module figures skipped")
  }
}

stop_workers()
