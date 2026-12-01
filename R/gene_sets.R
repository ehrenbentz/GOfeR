## Inputs besides GO annotations: gene information, user-defined gene sets
## and gene lists.

## Gene information: a file or data frame with gene IDs in the first column
## and any further columns (symbol, protein name, description).
.read_gene_info <- function(x) {
    if (is.null(x)) return(NULL)
    if (is.character(x) && length(x) == 1) {
        if (!file.exists(x)) stop("Gene information file '", x, "' does not exist", call. = FALSE)
        x <- .read_score_file(x)
    } else if (is.data.frame(x)) {
        x <- as.data.frame(x, check.names = FALSE, stringsAsFactors = FALSE)
        names(x)[1] <- "gene"
    } else {
        stop("gene_info must be a file or a data frame with gene IDs in the first column", call. = FALSE)
    }
    if (ncol(x) < 2)
        stop("gene_info has only one column. Expected gene IDs in the first column and at least one more ",
             "column, for example a gene symbol or description; check the column separator.", call. = FALSE)
    x$gene <- trimws(as.character(x$gene))
    if (anyDuplicated(x$gene)) {
        .warn("gene_info: ", sum(duplicated(x$gene)), " gene IDs occur more than once; the first row of each is used")
        x <- x[!duplicated(x$gene), , drop = FALSE]
    }
    clash <- intersect(names(x)[-1], c("term_id", "term_name", "fdr", "score", "rank", "significant", "kME", "module_member"))
    names(x)[match(clash, names(x))] <- paste0("info_", clash)
    rownames(x) <- NULL
    x
}

## Gene information columns placed after the gene column of a table.
.add_gene_info <- function(tab, gene_info) {
    if (is.null(gene_info) || !nrow(tab)) return(tab)
    add <- gene_info[match(tab$gene, gene_info$gene), setdiff(names(gene_info), c("gene", names(tab))), drop = FALSE]
    pos <- match("gene", names(tab))
    out <- cbind(tab[seq_len(pos)], add, tab[-seq_len(pos)])
    rownames(out) <- NULL
    out
}

## User-defined gene sets: a GMT file (set name, description, genes;
## tab-separated), a file or data frame with a set column and a gene column,
## or a named list of gene ID vectors. Returned in the form of propagated GO
## annotations (genes x sets), with a flat stand-in for the ontology: every
## set is its own term, without levels or relations.
.read_gene_sets <- function(x) {
    if (is.null(x)) return(NULL)
    if (is.character(x) && length(x) == 1) {
        if (!file.exists(x)) stop("Gene set file '", x, "' does not exist", call. = FALSE)
        lines <- readLines(x, warn = FALSE)
        lines <- lines[nzchar(trimws(lines)) & !startsWith(lines, "#")]
        fields <- strsplit(lines, "\t", fixed = TRUE)
        if (grepl("\\.gmt$", x, ignore.case = TRUE) || max(lengths(fields)) > 2) {
            sets <- stats::setNames(lapply(fields, function(f) f[-seq_len(2)]), vapply(fields, `[`, character(1), 1))
        } else {
            if (any(lengths(fields) < 2))
                stop("Gene set file '", x, "': expected a GMT file (set name, description, genes; tab-separated) ",
                     "or two tab-separated columns (set, gene)", call. = FALSE)
            tab <- do.call(rbind, fields)
            if (tolower(tab[1, 2]) %in% c("gene", "genes", "gene_id", "geneid")) tab <- tab[-1, , drop = FALSE]
            sets <- split(tab[, 2], factor(tab[, 1], levels = unique(tab[, 1])))
        }
    } else if (is.data.frame(x)) {
        if (ncol(x) < 2) stop("A gene set data frame needs a set column and a gene column", call. = FALSE)
        sets <- split(as.character(x[[2]]), factor(as.character(x[[1]]), levels = unique(as.character(x[[1]]))))
    } else if (is.list(x)) {
        sets <- lapply(x, as.character)
    } else {
        stop("gene_sets must be a GMT file, a two-column file or data frame (set, gene), or a named list", call. = FALSE)
    }
    if (is.null(names(sets)) || any(!nzchar(names(sets)))) stop("Every gene set needs a name", call. = FALSE)
    if (anyDuplicated(names(sets)))
        stop("Gene set names must be unique: ", .show_some(names(sets)[duplicated(names(sets))]), call. = FALSE)
    sets <- lapply(sets, function(g) unique(trimws(g[!is.na(g) & nzchar(trimws(g))])))
    empty <- lengths(sets) == 0
    if (all(empty)) stop("The gene sets hold no genes", call. = FALSE)
    sets <- sets[!empty]
    ids <- names(sets)
    genes <- unique(unlist(sets, use.names = FALSE))
    G <- Matrix::sparseMatrix(i = match(unlist(sets, use.names = FALSE), genes),
                              j = rep(seq_along(sets), lengths(sets)), x = 1,
                              dims = c(length(genes), length(sets)), dimnames = list(genes, ids))
    list(genes = genes, G = methods::as(G, "CsparseMatrix"), stats = list(), all_genes = TRUE,
         obo = list(current = ids, term_name = stats::setNames(ids, ids), namespace = "SETS",
                    data_version = "user-defined gene sets"),
         hier = list(level = stats::setNames(rep(NA_integer_, length(ids)), ids)))
}

.read_gene_ids <- function(x, what) {
    if (is.character(x) && length(x) == 1 && file.exists(x)) {
        x <- readLines(x, warn = FALSE)
        x <- sub("[\t,;].*$", "", x)
    }
    if (!is.character(x)) stop(what, " must be gene IDs or a file with one gene ID per line", call. = FALSE)
    x <- unique(trimws(x[!is.na(x)]))
    x[nzchar(x)]
}

#' GO enrichment of gene lists
#'
#' Fisher's exact test for one or more lists of genes against a background,
#' for genes selected by any criterion (for example a cluster, a QTL
#' interval or the significant genes of another analysis). Each list is
#' compared with the other genes of the background.
#'
#' @param genes Gene IDs: a character vector, a file with one gene ID per
#'   line, or a named list of these for several gene lists.
#' @param annotations Gene-to-GO annotations (see
#'   \code{\link{enrich_scores}}). NULL with \code{gene_sets}: only the
#'   user-defined gene sets are tested.
#' @param background The genes the lists were selected from: a character
#'   vector or a file with one gene ID per line. NULL: all genes of the
#'   annotations (and of \code{gene_sets}). A background of all annotated
#'   genes is too large when only part of them could have been selected,
#'   for example the genes expressed in a tissue.
#' @param ... Options as \code{key = value}; see \code{\link{write_config}}.
#' @param config Optional configuration file.
#' @return A \code{goferResult} with one result table per namespace and gene
#'   list (method \code{fisher}, direction \code{enriched}).
#' @examples
#' ext <- system.file("example_data", package = "gofer")
#' kme <- read.delim(file.path(ext, "example_kME_matrix.tsv"))
#' res <- enrich_genes(list(blue = kme$gene_id[kme$module_color == "blue"]),
#'                     file.path(ext, "example_GO_annotations.tsv"),
#'                     background = kme$gene_id, namespace = "BP", cpus = 1, use_cache = FALSE,
#'                     output_dir = file.path(tempdir(), "example_gene_list"))
#' head(results(res, "blue", "fisher", "enriched"))
#' @export
enrich_genes <- function(genes, annotations = NULL, background = NULL, ..., config = NULL) {
    lists <- if (is.list(genes)) genes else list(gene_list = genes)
    if (is.null(names(lists)) || any(!nzchar(names(lists)))) stop("Every gene list needs a name", call. = FALSE)
    lists <- lapply(stats::setNames(names(lists), names(lists)),
                    function(nm) .read_gene_ids(lists[[nm]], paste0("Gene list '", nm, "'")))
    if (is.null(background)) {
        background <- unique(c(if (!is.null(annotations)) .annotation_pairs(annotations)$gene,
                               .read_gene_sets(list(...)$gene_sets)$genes))
    } else {
        background <- .read_gene_ids(background, "background")
    }
    if (!length(background)) stop("The background holds no genes", call. = FALSE)
    tables <- lapply(names(lists), function(nm) {
        g <- lists[[nm]]
        if (!length(g)) stop("Gene list '", nm, "' is empty", call. = FALSE)
        outside <- setdiff(g, background)
        if (length(outside) == length(g))
            stop("None of the genes of '", nm, "' are in the background. Gene list: ", .show_some(g, 3),
                 ". Background: ", .show_some(background, 3), ".", .id_hint(g, background), call. = FALSE)
        if (length(outside))
            warning("Gene list '", nm, "': ", length(outside), " of ", length(g),
                    " genes are not in the background and are left out", call. = FALSE)
        data.frame(gene = background, .set = as.numeric(!background %in% g))
    })
    names(tables) <- names(lists)
    enrich_scores(tables, annotations, methods = "fisher", fisher_column = ".set", threshold = 0.5, ...,
                  config = config)
}

## User-defined gene sets for the genes of one table. Every gene of the
## table belongs to the universe: a gene in none of the sets is a
## non-member of each set.
.sets_for_genes <- function(sets, gene_ids, label) {
    found <- sets$genes %in% gene_ids
    if (!any(found))
        stop("None of the genes of the gene sets are in '", label, "'. Gene sets: ", .show_some(sets$genes, 3),
             ". '", label, "': ", .show_some(gene_ids, 3), ".", .id_hint(sets$genes, gene_ids), call. = FALSE)
    .log(label, ": ", sum(found), " of ", length(found), " genes of the gene sets are in the table")
    other <- setdiff(unique(gene_ids), sets$genes)
    zero <- Matrix::sparseMatrix(i = integer(0), j = integer(0), x = numeric(0),
                                 dims = c(length(other), ncol(sets$G)), dimnames = list(other, colnames(sets$G)))
    sets$G <- methods::as(rbind(sets$G, zero), "CsparseMatrix")
    sets$genes <- c(sets$genes, other)
    sets$all_genes <- FALSE
    sets
}
