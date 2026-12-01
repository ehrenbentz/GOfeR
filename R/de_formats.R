## Column names of the result tables of common differential expression
## programs. edgeR has no signed test statistic, so its genes are ranked by
## the signed p-value.
.de_presets <- list(
    deseq2 = list(fold_change_column = "log2FoldChange", wald_column = "stat",
                  pvalue_column = "pvalue", fisher_column = "padj"),
    edger  = list(fold_change_column = "logFC", wald_column = NULL,
                  pvalue_column = "PValue", fisher_column = "FDR"),
    limma  = list(fold_change_column = "logFC", wald_column = "t",
                  pvalue_column = "P.Value", fisher_column = "adj.P.Val"))

.de_format_names <- c(deseq2 = "DESeq2", edger = "edgeR", limma = "limma", custom = "not recognized")

## Format of a table from its column names.
.detect_format <- function(tab) {
    n <- names(tab)
    if ("log2FoldChange" %in% n) return("deseq2")
    if ("P.Value" %in% n) return("limma")
    if ("PValue" %in% n) return("edger")
    "custom"
}

## Settings of one score table: column names from the format of the table
## where the column options are not set, and the gene score when score_type
## is not set (pvalue for enriched; otherwise the signed test statistic when
## the table has one, and the signed p-value when it has none).
.table_settings <- function(tab, s, label) {
    fmt <- if (s$de_format == "auto") .detect_format(tab) else s$de_format
    preset <- if (fmt == "custom") list() else .de_presets[[fmt]]
    for (key in c("fold_change_column", "wald_column", "pvalue_column", "fisher_column")) {
        if (is.null(s[[key]])) s[key] <- list(preset[[key]])
    }
    if (is.null(s$score_type)) {
        if (s$test_direction == "enriched") {
            s$score_type <- "pvalue"
        } else {
            w <- s$wald_column
            signed <- !is.null(w) && w %in% names(tab) &&
                any(suppressWarnings(as.numeric(tab[[w]])) < 0, na.rm = TRUE)
            s$score_type <- if (signed) "wald" else "signed_pvalue"
        }
    }
    if (any(s$methods %in% c("mwu", "pr")))
        .log(label, ": table format ", .de_format_names[[fmt]], "; genes ranked by ",
             switch(s$score_type,
                    wald = paste0("the test statistic (column ", s$wald_column, ")"),
                    signed_pvalue = paste0("-log10(", s$pvalue_column, ") with the sign of ", s$fold_change_column),
                    pvalue = paste0("-log10(", s$pvalue_column, ")"),
                    log2foldchange = paste0("the fold change (column ", s$fold_change_column, ")"),
                    pval_signedlog2fc = paste0("-log10(", s$pvalue_column, ") x ", s$fold_change_column),
                    raw = paste0("column ", s$score_column)))
    s$format <- fmt
    s
}
