#' Results of a GOfeR run
#'
#' Holds the results of every GO namespace of a run. Each namespace has its
#' result tables, a summary, the genes of significant categories and, after
#' term reduction, its themes. Accessors return plain data frames, which can
#' be viewed with \code{View()} in RStudio.
#'
#' @slot runs Named list with one element per GO namespace (BP, MF, CC).
#'   Each holds the result tables of that namespace. Score runs: one table
#'   per score table, method and direction. Module runs: one table per
#'   network, module and method.
#' @slot settings All option values of the run.
#' @slot info Type of run, GO release and output directory.
#' @exportClass goferResult
methods::setClass("goferResult", slots = c(runs = "list", settings = "list", info = "list"))

## Results of one GO namespace: result tables (one multiple-testing family
## each), summary, genes of the significant categories, the settings with
## this namespace and its output directory, and run information (themes,
## recurrence tables, annotation statistics).
methods::setClass("goferRun",
    slots = c(results = "list", summary = "data.frame", category_genes = "data.frame",
              settings = "list", info = "list"))

## Namespace shown when none is given: the first of plot_namespaces that was
## run, or the first namespace of the run.
.default_namespace <- function(x) {
    preferred <- intersect(x@settings$plot_namespaces, names(x@runs))
    if (length(preferred)) preferred[1] else names(x@runs)[1]
}

.check_namespaces <- function(x, namespace) {
    namespace <- toupper(trimws(unlist(strsplit(namespace, ","))))
    missing <- setdiff(namespace, names(x@runs))
    if (length(missing))
        stop("Namespace ", paste(missing, collapse = ", "), " is not in this result. Available: ",
             paste(names(x@runs), collapse = ", "), call. = FALSE)
    namespace
}

## Results of one namespace.
.run <- function(x, namespace = NULL) {
    if (methods::is(x, "goferRun")) return(x)
    if (is.null(namespace)) namespace <- .default_namespace(x)
    namespace <- .check_namespaces(x, namespace)
    if (length(namespace) != 1) stop("This function takes one namespace", call. = FALSE)
    x@runs[[namespace]]
}

## Results of several namespaces as a named list; NULL: all.
.runs <- function(x, namespace = NULL) {
    if (is.null(namespace)) return(x@runs)
    x@runs[.check_namespaces(x, namespace)]
}

## Data frames of several namespaces in one, with a leading namespace column.
.stack_namespaces <- function(runs, fn) {
    out <- lapply(names(runs), function(ns) {
        df <- fn(runs[[ns]])
        if (is.null(df) || !nrow(df)) return(NULL)
        cbind(namespace = ns, df)
    })
    out <- do.call(rbind, out)
    if (is.null(out)) return(data.frame())
    rownames(out) <- NULL
    out
}

methods::setMethod("show", "goferResult", function(object) {
    s <- .stack_namespaces(object@runs, function(r) r@summary)
    cat("goferResult (", object@info$mode, ")\n", sep = "")
    cat("  GO release:", object@info$go_version, " namespaces:", paste(names(object@runs), collapse = ", "), "\n")
    cat("  Result tables:", sum(lengths(lapply(object@runs, function(r) r@results))), "\n")
    cat("  Output directory:", object@info$output_dir, "\n")
    cat("  Significant terms at FDR <= ", object@settings$report_fdr, ": ",
        paste(vapply(names(object@runs), function(ns) paste0(ns, " ", sum(object@runs[[ns]]@summary$n_significant)),
                     character(1)), collapse = ", "), "\n", sep = "")
    cat("  First rows of summary(x):\n")
    print(utils::head(s, 10), row.names = FALSE)
    cat("  Accessors: results(), summary(), significant_terms(), themes(), all_themes(), term_genes(),",
        if (identical(object@info$mode, "modules")) "recurrence()," else NULL, "settings()\n")
    cat("  results(), themes() and the figures show namespace ", .default_namespace(object),
        " unless namespace = is given\n", sep = "")
    invisible(object)
})

#' Accessors for goferResult objects
#'
#' Every result table is one multiple-testing family. Score runs: one table
#' per namespace, score table, method and direction. Module runs: one table
#' per namespace, network, module and method.
#'
#' @param x,object A \code{goferResult}.
#' @param ... For \code{results()}: the parts of a table name in order
#'   (score runs: table, method, direction; module runs: network, module,
#'   method). Fewer parts return all matching tables combined, with a
#'   \code{family} column. No parts: the names of all tables.
#' @param namespace GO namespace: \code{"BP"}, \code{"MF"} or \code{"CC"}.
#'   \code{results()} and \code{recurrence()} take one namespace; the
#'   default is the first namespace of the option \code{plot_namespaces}
#'   (BP). \code{significant_terms()} and \code{category_genes()} take one
#'   or more; the default is all namespaces of the run.
#' @param table For \code{recurrence()}: the network; NULL lists networks.
#' @param fdr For \code{significant_terms()}: significance cutoff. Default:
#'   \code{report_fdr} of the run.
#' @return A data frame, or the names of the available tables.
#'   \code{summary()}: one row per result table of every namespace.
#'   \code{significant_terms()}: the significant terms of every result
#'   table in one data frame, with the namespace and the parts of the table
#'   name as leading columns (no rows when nothing is significant).
#' @examples
#' ext <- system.file("example_data", package = "gofer")
#' res <- enrich_scores(file.path(ext, "example_DESeq2_results.tsv"),
#'                      file.path(ext, "example_GO_annotations.tsv"),
#'                      cpus = 1, use_cache = FALSE, output_dir = file.path(tempdir(), "example_accessors"))
#' summary(res)
#' results(res)
#' head(results(res, "example_DESeq2_results", "mwu", "down"))
#' head(results(res, "example_DESeq2_results", "mwu", "down", namespace = "CC"))
#' both <- results(res, "example_DESeq2_results", "mwu")
#' table(both$family)
#' head(significant_terms(res))
#' @name goferResult-accessors
NULL

.run_results <- function(x, parts) {
    if (length(parts) == 0) return(names(x@results))
    key <- paste(parts, collapse = "|")
    if (key %in% names(x@results)) return(x@results[[key]])
    keys <- names(x@results)[startsWith(names(x@results), paste0(key, "|"))]
    if (!length(keys))
        stop("No result table '", key, "'. Available: ", paste(names(x@results), collapse = ", "), call. = FALSE)
    out <- lapply(keys, function(k) cbind(family = k, x@results[[k]]))
    cols <- unique(unlist(lapply(out, names)))
    out <- lapply(out, function(df) { df[setdiff(cols, names(df))] <- NA; df[cols] })
    do.call(rbind, out)
}

#' @rdname goferResult-accessors
#' @export
results <- function(x, ..., namespace = NULL) .run_results(.run(x, namespace), c(...))

## Parts of result table names as columns.
.key_columns <- function(keys, mode) {
    parts <- do.call(rbind, strsplit(keys, "|", fixed = TRUE))
    if (is.null(parts)) parts <- matrix(character(0), 0, 3)
    out <- as.data.frame(parts, stringsAsFactors = FALSE)
    names(out) <- (if (mode == "scores") c("table", "method", "direction") else c("network", "module", "method"))[seq_len(ncol(out))]
    out
}

.run_significant_terms <- function(x, fdr) {
    shown <- c("term_id", "term_name", "level", "n_genes", "multifunctionality", "p_value", "fdr")
    out <- lapply(names(x@results), function(k) {
        df <- x@results[[k]]
        df <- df[!is.na(df$fdr) & df$fdr <= fdr, intersect(shown, names(df)), drop = FALSE]
        if (!nrow(df)) return(NULL)
        cbind(.key_columns(rep(k, nrow(df)), x@info$mode), df)
    })
    do.call(rbind, out)
}

#' @rdname goferResult-accessors
#' @export
significant_terms <- function(x, fdr = NULL, namespace = NULL) {
    if (is.null(fdr)) fdr <- x@settings$report_fdr
    .stack_namespaces(.runs(x, namespace), function(r) .run_significant_terms(r, fdr))
}

#' @rdname goferResult-accessors
#' @export
methods::setMethod("summary", "goferResult", function(object, ...) {
    .stack_namespaces(object@runs, function(r) r@summary)
})

#' @rdname goferResult-accessors
#' @export
category_genes <- function(x, namespace = NULL) {
    .stack_namespaces(.runs(x, namespace), function(r) r@category_genes)
}

#' @rdname goferResult-accessors
#' @export
settings <- function(x) x@settings

#' @rdname goferResult-accessors
#' @export
recurrence <- function(x, table = NULL, namespace = NULL) {
    rec <- .run(x, namespace)@info$recurrence
    if (is.null(rec)) stop("Recurrence tables exist only for module runs", call. = FALSE)
    if (is.null(table)) return(names(rec))
    rec[[table]]
}
