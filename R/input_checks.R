## Checks of inputs and settings. Problems that make a run impossible stop
## with a message that names the input, what was found and what to change;
## conditions that allow a run but usually point to a mistake give a warning,
## which is also written to the log.

.warn <- function(...) {
    msg <- paste0(...)
    .log("WARNING: ", msg)
    warning(msg, call. = FALSE)
    invisible(NULL)
}

.show_some <- function(x, n = 5) {
    x <- unique(x)
    paste0(paste0("'", utils::head(x, n), "'", collapse = ", "), if (length(x) > n) ", ...")
}

## Settings that depend on the system or on each other.
.check_environment <- function(s) {
    if (!(s$report_fdr > 0 && s$report_fdr <= 1)) stop("report_fdr must be in (0, 1]", call. = FALSE)
    graphs <- intersect(s$plots, c("graph", "theme_graph"))
    if (length(graphs) && !(requireNamespace("Rgraphviz", quietly = TRUE) && requireNamespace("graph", quietly = TRUE)))
        stop("plots = ", paste(graphs, collapse = ", "), " needs the Bioconductor package Rgraphviz. ",
             "Install it with BiocManager::install(\"Rgraphviz\"), or remove these figures from the option plots.",
             call. = FALSE)
    missing_ns <- setdiff(s$plot_namespaces, s$namespace)
    if (length(s$plots) && length(missing_ns) && !length(intersect(s$plot_namespaces, s$namespace)))
        .warn("No figures will be written: plot_namespaces (", paste(s$plot_namespaces, collapse = ", "),
              ") is not among the namespaces tested (", paste(s$namespace, collapse = ", "), ")")
    cores <- parallel::detectCores()
    if (!is.null(s$cpus) && !is.na(cores) && s$cpus > cores)
        .warn("cpus = ", s$cpus, " is more than the ", cores, " cores of this computer")
    invisible(NULL)
}

.check_output_dir <- function(out_dir) {
    if (!dir.exists(out_dir) || file.access(out_dir, 2) != 0)
        stop("The output directory '", out_dir, "' cannot be created or written to. ",
             "Check the path and its permissions, or set output_dir.", call. = FALSE)
    invisible(NULL)
}

## A score table after reading: gene IDs in the column gene.
.check_score_table <- function(tab, label) {
    if (nrow(tab) == 0) stop("Score table '", label, "' has no rows", call. = FALSE)
    if (ncol(tab) < 2)
        stop("Score table '", label, "' has only one column. Expected gene IDs (row names or first column) ",
             "and result columns; check the column separator of the file (tab, comma or space).", call. = FALSE)
    bad <- is.na(tab$gene) | !nzchar(trimws(tab$gene))
    if (any(bad)) stop("Score table '", label, "': ", sum(bad), " rows have no gene ID", call. = FALSE)
    if (nrow(tab) > 10 && identical(tab$gene, as.character(seq_len(nrow(tab)))))
        .warn("Score table '", label, "': the gene IDs are the numbers 1 to ", nrow(tab),
              ". The table was probably written without its gene IDs; write it with row names, ",
              "or put the gene IDs in the first column.")
    invisible(NULL)
}

## Gene scores of one table.
.check_scores <- function(value, label, what) {
    n <- sum(!is.na(value))
    if (n == 0) stop("'", label, "': no gene has a value for ", what, call. = FALSE)
    if (any(is.infinite(value)))
        .warn("'", label, "': ", sum(is.infinite(value)), " genes have an infinite ", what,
              "; they are ranked at the ends of the gene list")
    if (n < 100)
        .warn("'", label, "': only ", n, " genes have a ", what,
              ". Enrichment tests need the results of all tested genes, not only the significant ones.")
    invisible(NULL)
}

## Gene and GO ID columns of the annotations.
.check_annotation_pairs <- function(gene, tokens, source) {
    if (!length(gene)) stop("The annotations (", source, ") are empty", call. = FALSE)
    ids <- unlist(tokens, use.names = FALSE)
    if (mean(startsWith(gene, "GO:")) > 0.5)
        stop("The annotations (", source, ") have GO IDs in the first column. Expected the gene ID first, ",
             "then the GO terms of the gene: gene1<TAB>GO:0000001;GO:0000002", call. = FALSE)
    if (!any(startsWith(ids, "GO:")))
        stop("No GO IDs found in the annotations (", source, "). Expected one gene per line, the gene ID, a tab ",
             "and the GO terms separated by semicolons: gene1<TAB>GO:0000001;GO:0000002. First entry found: '",
             gene[1], "' with '", paste(utils::head(tokens[[1]], 3), collapse = ";"), "'", call. = FALSE)
    invisible(NULL)
}

## Changes to gene IDs that would make more of them match the annotations.
.id_hint <- function(ids, ann_ids) {
    base <- sum(ids %in% ann_ids)
    changes <- list(
        "differ only in upper and lower case" = function(x) toupper(x),
        "differ by a version suffix such as '.1'" = function(x) sub("\\.[0-9]+$", "", x),
        "differ by a prefix such as 'gene:' or 'gene-'" = function(x) sub("^[A-Za-z]+[:|-]", "", x),
        "differ by spaces or quotation marks" = function(x) gsub("[\"' ]", "", x))
    for (what in names(changes)) {
        f <- changes[[what]]
        if (sum(f(ids) %in% f(ann_ids)) > max(base * 2, base + 0.1 * length(ids)))
            return(paste0(" The IDs of the two inputs seem to ", what, "."))
    }
    ""
}

## Share of scored genes found in the annotations of the namespace.
.check_id_match <- function(gene_ids, ann_ids, label) {
    matched <- sum(gene_ids %in% ann_ids)
    examples <- paste0(" Gene IDs in '", label, "': ", .show_some(gene_ids, 3), ". Gene IDs in the annotations: ",
                       .show_some(ann_ids, 3), ".")
    if (matched == 0)
        stop("None of the ", length(gene_ids), " gene IDs of '", label, "' are in the annotations.",
             examples, .id_hint(gene_ids, ann_ids),
             " Both inputs must use the same gene IDs.", call. = FALSE)
    if (matched / length(gene_ids) < 0.1)
        .warn("Only ", matched, " of the ", length(gene_ids), " gene IDs of '", label,
              "' are in the annotations of this namespace.", examples, .id_hint(gene_ids, ann_ids))
    invisible(NULL)
}

## A kME matrix: module column, kME columns and their values.
.check_kme_table <- function(tab, s, net) {
    if (nrow(tab) == 0) stop("kME matrix '", net, "' has no rows", call. = FALSE)
    if (!s$module_column %in% names(tab))
        stop("kME matrix '", net, "' has no column '", s$module_column, "' with the module of each gene. ",
             "Name that column with the option module_column. Columns: ",
             paste(utils::head(names(tab), 8), collapse = ", "), if (ncol(tab) > 8) ", ...", call. = FALSE)
    kme_cols <- names(tab)[startsWith(names(tab), s$kme_prefix)]
    if (!length(kme_cols))
        stop("kME matrix '", net, "' has no columns starting with '", s$kme_prefix, "'. Expected one column per ",
             "module named ", s$kme_prefix, "<module>; set the option kme_prefix if the columns have another prefix. ",
             "Columns: ", paste(utils::head(names(tab), 8), collapse = ", "), if (ncol(tab) > 8) ", ...", call. = FALSE)
    bad <- is.na(tab$gene) | !nzchar(trimws(tab$gene))
    if (any(bad)) stop("kME matrix '", net, "': ", sum(bad), " rows have no gene ID", call. = FALSE)
    if (anyDuplicated(tab$gene))
        .warn("kME matrix '", net, "': ", sum(duplicated(tab$gene)),
              " gene IDs occur more than once; each row is analyzed as a separate gene")
    for (col in kme_cols) {
        v <- suppressWarnings(as.numeric(tab[[col]]))
        if (any(is.na(v) & !is.na(tab[[col]])))
            stop("kME matrix '", net, "': column '", col, "' is not numeric", call. = FALSE)
        if (any(abs(v) > 1 + 1e-8, na.rm = TRUE))
            stop("kME matrix '", net, "': column '", col, "' has values outside -1 to 1, so it does not hold kME ",
                 "(correlations with a module eigengene)", call. = FALSE)
    }
    modules <- setdiff(unique(as.character(tab[[s$module_column]])), s$exclude_modules)
    without <- setdiff(modules, substring(kme_cols, nchar(s$kme_prefix) + 1))
    if (length(without))
        .warn("kME matrix '", net, "': no kME column for module(s) ", .show_some(without),
              "; these modules are not tested")
    invisible(NULL)
}
