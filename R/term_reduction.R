## Term reduction: the significant terms of one result table (one
## multiple-testing family) are grouped into themes. No p-value is changed
## and no theme is named after its most significant term.

## Lowest GO level of a term that can define a theme.
.theme_min_level <- function(s) {
    if (!is.null(s$theme_min_level)) return(s$theme_min_level)
    if (!is.null(s$min_level)) return(s$min_level)
    3L
}

## Genes annotated to each term in the whole annotation table (after
## propagation), for the information content of terms.
.term_gene_counts <- function(ann) {
    n <- Matrix::colSums(ann$G)
    n[n > 0]
}

## Wang et al. (2007) similarity. The S-value of an ancestor t of term A is
## the largest product of edge weights along a path from A to t
## (S_A(A) = 1); sim(A, B) = sum over common ancestors of S_A + S_B, divided
## by the sum of all S-values of A and of B. Ancestors are visited from the
## deepest level upward, so every term is final before its parents are
## updated.
.wang_similarity <- function(idx, hier) {
    n_all <- length(hier$level)
    par_rows <- vector("list", n_all)
    sp <- split(seq_len(nrow(hier$edges)), hier$edges$child)
    par_rows[as.integer(names(sp))] <- sp
    anc_t <- methods::as(Matrix::t(hier$ancestors[idx, , drop = FALSE]), "CsparseMatrix")
    sv <- numeric(n_all)
    ii <- vector("list", length(idx)); jj <- ii; xx <- ii
    for (k in seq_along(idx)) {
        anc <- anc_t@i[seq.int(anc_t@p[k] + 1, anc_t@p[k + 1])] + 1L
        anc <- anc[order(-hier$level[anc])]
        sv[idx[k]] <- 1
        for (t in anc) {
            rows <- par_rows[[t]]
            if (is.null(rows)) next
            p <- hier$edges$parent[rows]
            sv[p] <- pmax(sv[p], hier$edges$weight[rows] * sv[t])
        }
        ii[[k]] <- rep(k, length(anc)); jj[[k]] <- anc; xx[[k]] <- sv[anc]
        sv[anc] <- 0
    }
    S <- Matrix::sparseMatrix(i = unlist(ii), j = unlist(jj), x = unlist(xx),
                              dims = c(length(idx), n_all))
    ind <- S
    ind@x[] <- 1
    num <- as.matrix(S %*% Matrix::t(ind))
    num <- num + t(num)
    total <- Matrix::rowSums(S)
    num / outer(total, total, "+")
}

## Similarity from information content, IC(t) = -log(genes annotated to t /
## annotated genes): Lin = 2 IC(MICA) / (IC(a) + IC(b)), where MICA is the
## most informative common ancestor; Schlicker relevance = Lin x
## (1 - p(MICA)). Only ancestors at min_level or deeper count as common
## ancestors, so two terms that share only broader terms have similarity 0.
.ic_similarity <- function(idx, hier, ic, measure, min_level = 0) {
    anc_t <- methods::as(Matrix::t(hier$ancestors[idx, , drop = FALSE]), "CsparseMatrix")
    ic_common <- ic
    if (min_level > 0) ic_common[hier$level < min_level] <- 0
    mica <- .mica_ic(anc_t@p, anc_t@i, ic_common)
    denom <- outer(ic[idx], ic[idx], "+")
    sim <- ifelse(denom > 0, 2 * mica / denom, 0)
    if (measure == "rel") sim <- sim * (1 - exp(-mica))
    diag(sim) <- 1
    sim
}

.union_genes <- function(term_ids, gene_sets) {
    length(unique(unlist(gene_sets[term_ids], use.names = FALSE)))
}

## Themes of one family by semantic clustering (wang, ic): complete linkage
## on 1 - similarity, cut so that every pair in a theme reaches the
## similarity threshold. Two terms without a common ancestor at
## theme_min_level or deeper have similarity 0 and are never grouped. A
## theme is named after the most specific ancestor at that level or deeper
## shared by all its members (fewest descendants; ties by GO ID), or after
## its medoid (member with the highest mean similarity to the others) when
## the members share none.
.cluster_themes <- function(sig, method, ont, n_desc, gene_sets, ic, s) {
    obo <- ont$obo; hier <- ont$hier
    idx <- match(sig$term_id, obo$current)
    min_level <- .theme_min_level(s)
    allowed <- hier$level >= min_level
    if (method == "wang") {
        sim <- .wang_similarity(idx, hier)
        anc_ok <- hier$ancestors[idx, allowed, drop = FALSE]
        sim[as.matrix(Matrix::tcrossprod(anc_ok)) == 0] <- 0
        diag(sim) <- 1
    } else {
        sim <- .ic_similarity(idx, hier, ic, s$ic_measure, min_level)
    }
    n <- length(idx)
    cl <- if (n == 1) 1L else stats::cutree(stats::hclust(stats::as.dist(1 - sim), method = "complete"),
                                             h = 1 - s$similarity_threshold)
    anc <- hier$ancestors[idx, , drop = FALSE]
    rows <- list(); mem <- list()
    for (g in sort(unique(cl))) {
        m <- which(cl == g)
        mean_sim <- if (length(m) > 1) (rowSums(sim[m, m, drop = FALSE]) - 1) / (length(m) - 1) else 1
        med <- m[order(-mean_sim, sig$term_id[m])][1]
        common <- which(Matrix::colSums(anc[m, , drop = FALSE]) == length(m) & allowed)
        named_by <- if (length(common)) "common_ancestor" else "medoid"
        term <- if (length(common)) common[order(n_desc[common], obo$current[common])][1] else idx[med]
        rows[[g]] <- data.frame(
            theme_name = unname(obo$term_name[obo$current[term]]),
            n_terms = length(m),
            n_genes = .union_genes(sig$term_id[m], gene_sets),
            min_fdr = min(sig$fdr[m]),
            theme_term_id = obo$current[term],
            theme_term_level = unname(hier$level[term]),
            named_by = named_by,
            medoid_id = sig$term_id[med],
            medoid_name = sig$term_name[med])
        mem[[g]] <- data.frame(cluster = g, term_id = sig$term_id[m], term_name = sig$term_name[m],
                               n_genes = sig$n_genes[m], fdr = sig$fdr[m],
                               similarity_to_medoid = sim[m, med])
    }
    themes <- do.call(rbind, rows)
    themes$cluster <- sort(unique(cl))
    themes <- themes[order(-themes$n_terms, -themes$n_genes, themes$theme_term_id), , drop = FALSE]
    themes$theme_id <- sprintf("T%03d", seq_len(nrow(themes)))
    members <- do.call(rbind, mem)
    members$theme_id <- themes$theme_id[match(members$cluster, themes$cluster)]
    members$theme_name <- themes$theme_name[match(members$cluster, themes$cluster)]
    members <- members[order(members$theme_id, members$fdr, members$term_id),
                       c("theme_id", "theme_name", "term_id", "term_name", "n_genes", "fdr", "similarity_to_medoid")]
    themes <- themes[, c("theme_id", "theme_name", "n_terms", "n_genes", "min_fdr", "theme_term_id",
                         "theme_term_level", "named_by", "medoid_id", "medoid_name")]
    rownames(themes) <- NULL; rownames(members) <- NULL
    list(themes = themes, members = members)
}

## Themes of one family by GO slim mapping: every significant term is
## assigned to each term of the subset among its ancestors (or itself); the
## root is not used; terms without such an ancestor form the theme "other".
.slim_themes <- function(sig, ont, gene_sets, s) {
    obo <- ont$obo; hier <- ont$hier
    available <- sort(unique(obo$subsets$subset))
    slim <- intersect(obo$subsets$term[obo$subsets$subset == s$slim_subset], obo$current)
    slim <- slim[hier$level[slim] > 0]
    if (!length(slim))
        stop("GO subset '", s$slim_subset, "' has no terms in namespace ", obo$namespace,
             " of the GO file. Subsets in the file: ", paste(available, collapse = ", "), call. = FALSE)
    idx <- match(sig$term_id, obo$current)
    hit <- methods::as(hier$ancestors[idx, match(slim, obo$current), drop = FALSE], "TsparseMatrix")
    members <- data.frame(theme_id = slim[hit@j + 1], term = hit@i + 1)
    none <- setdiff(seq_along(idx), members$term)
    if (length(none)) members <- rbind(members, data.frame(theme_id = "other", term = none))
    members$theme_name <- ifelse(members$theme_id == "other", "other", unname(obo$term_name[members$theme_id]))
    members$term_id <- sig$term_id[members$term]
    members$term_name <- sig$term_name[members$term]
    members$n_genes <- sig$n_genes[members$term]
    members$fdr <- sig$fdr[members$term]
    by_theme <- split(members, members$theme_id)
    themes <- do.call(rbind, lapply(by_theme, function(m) data.frame(
        theme_id = m$theme_id[1], theme_name = m$theme_name[1], n_terms = nrow(m),
        n_genes = .union_genes(m$term_id, gene_sets), min_fdr = min(m$fdr))))
    themes <- themes[order(themes$theme_id == "other", -themes$n_terms, -themes$n_genes, themes$theme_id), , drop = FALSE]
    members <- members[order(match(members$theme_id, themes$theme_id), members$fdr, members$term_id),
                       c("theme_id", "theme_name", "term_id", "term_name", "n_genes", "fdr")]
    rownames(themes) <- NULL; rownames(members) <- NULL
    list(themes = themes, members = members)
}

.result_ontology <- function(x) {
    s <- x@settings
    if (identical(s$namespace, "SETS"))
        stop("User-defined gene sets have no hierarchy; themes and GO graphs apply to GO namespaces only",
             call. = FALSE)
    if (!file.exists(x@info$go_file))
        stop("GO file of this result not found: '", x@info$go_file, "'", call. = FALSE)
    ont <- .cached_ontology(x@info$go_file, s$namespace, s$propagate_part_of, s$use_cache)
    if (!identical(ont$obo$data_version, x@info$go_version))
        warning("The GO file has changed since this result was computed (", x@info$go_version,
                " then, ", ont$obo$data_version, " now)", call. = FALSE)
    ont
}

.gene_sets_by_table <- function(x) {
    cg <- x@category_genes
    if (!nrow(cg)) return(list())
    lapply(split(cg, cg$table), function(d) stats::setNames(strsplit(d$genes, ";", fixed = TRUE), d$term_id))
}

.family_stem <- function(key, s) {
    parts <- strsplit(key, "|", fixed = TRUE)[[1]]
    if (!is.null(s$output_prefix)) parts <- c(s$output_prefix, parts)
    paste(c(parts, s$namespace), collapse = "_")
}

.reduce_object <- function(x, bp = NULL) {
    s <- x@settings
    ont <- .result_ontology(x)
    n_desc <- Matrix::colSums(ont$hier$ancestors)
    ic <- rep(0, length(ont$obo$current))
    names(ic) <- ont$obo$current
    known <- intersect(names(x@info$term_gene_counts), ont$obo$current)
    ic[known] <- -log(x@info$term_gene_counts[known] / x@info$n_annotated_genes)
    gene_sets <- .gene_sets_by_table(x)
    themes <- x@info$themes
    if (is.null(themes)) themes <- list()
    keys <- names(x@results)[vapply(x@results, function(df) any(!is.na(df$fdr) & df$fdr <= s$report_fdr), logical(1))]
    done <- .par_map(keys, .reduce_one, x = x, ont = ont, n_desc = n_desc, gene_sets = gene_sets, ic = ic, bp = bp)
    for (i in seq_along(keys)) {
        for (m in names(done[[i]])) themes[[paste(keys[i], m, sep = "|")]] <- done[[i]][[m]]
    }
    .log("Term reduction (", paste(s$reduce_methods, collapse = ", "), "): ", length(keys),
         " result tables with significant terms",
         if (any(s$reduce_methods %in% c("wang", "ic"))) paste0("; themes defined at GO level ", .theme_min_level(s), " or deeper"))
    x@info$themes <- themes
    x
}

## Themes of the significant terms of one result table, by method; the theme
## files are written here.
.reduce_one <- function(key, x, ont, n_desc, gene_sets, ic) {
    s <- x@settings
    df <- x@results[[key]]
    sig <- df[!is.na(df$fdr) & df$fdr <= s$report_fdr, , drop = FALSE]
    if (!all(sig$term_id %in% ont$obo$current))
        stop("Result terms are missing from the GO file '", x@info$go_file, "'", call. = FALSE)
    gs <- gene_sets[[strsplit(key, "|", fixed = TRUE)[[1]][1]]]
    out <- list()
    for (m in s$reduce_methods) {
        out[[m]] <- if (m == "slim") .slim_themes(sig, ont, gs, s)
                    else .cluster_themes(sig, m, ont, n_desc, gs, ic, s)
        stem <- file.path(s$output_dir, "THEMES", toupper(m), .family_stem(key, s))
        .write_tsv(out[[m]]$themes, paste0(stem, "_", m, "_themes.tsv"))
        .write_tsv(out[[m]]$members, paste0(stem, "_", m, "_theme_members.tsv"))
    }
    out
}

## Options given to a function that works on an existing result: checked
## like run options and merged into the settings of the result.
.update_settings <- function(x, args) {
    s <- x@settings
    .check_option_names(names(args))
    for (key in names(args)) s[key] <- list(.coerce_option(key, args[[key]], "function argument"))
    x@settings <- s
    x
}

.post_process <- function(x, bp = NULL) {
    s <- x@settings
    if (isTRUE(s$write_gene_tables)) .write_gene_tables(x, bp)
    if (length(s$reduce_methods)) x <- .reduce_object(x, bp)
    if (length(s$plots) && s$namespace %in% s$plot_namespaces) .plot_object(x, bp)
    x
}

#' Group significant terms into themes
#'
#' Reduces the significant terms (FDR <= \code{report_fdr}) of every result
#' table to themes. No p-value is changed, and themes are not named after
#' their most significant term. The same step runs inside
#' \code{\link{enrich_scores}} and \code{\link{enrich_modules}} when
#' \code{reduce_methods} is set.
#'
#' \describe{
#'   \item{wang}{Semantic similarity from the GO graph (Wang et al. 2007;
#'     is_a 0.8, part_of 0.6). Independent of the annotations.}
#'   \item{ic}{Semantic similarity from the information content of terms in
#'     the annotation table of the run (\code{ic_measure}: Schlicker
#'     relevance or Lin).}
#'   \item{slim}{Mapping to the terms of a GO subset (\code{slim_subset});
#'     a term can belong to several themes.}
#' }
#' For wang and ic, terms are clustered by complete linkage, so every pair
#' of terms in a theme has a similarity of at least
#' \code{similarity_threshold}. Broad terms do not define themes: two terms
#' are grouped only if they share an ancestor at GO level
#' \code{theme_min_level} or deeper (default: \code{min_level}, or 3 when
#' \code{min_level} is not set), and a theme is named after the most
#' specific such ancestor shared by all its members (\code{theme_term_id};
#' \code{named_by} is \code{common_ancestor}). When the members share
#' none, the theme is named after its medoid, the member most similar to
#' the other members (\code{named_by} is \code{medoid}).
#'
#' @param x A \code{goferResult}.
#' @param reduce_methods One or more of \code{"wang"}, \code{"ic"},
#'   \code{"slim"}.
#' @param ... Further options (\code{similarity_threshold},
#'   \code{theme_min_level}, \code{ic_measure}, \code{slim_subset},
#'   \code{report_fdr}).
#' @return The \code{goferResult} with themes added; see
#'   \code{\link{themes}}. Theme and member tables are written to the
#'   \code{THEMES} folder of the output directory.
#' @examples
#' ext <- system.file("example_data", package = "gofer")
#' res <- enrich_scores(file.path(ext, "example_DESeq2_results.tsv"),
#'                      file.path(ext, "example_GO_annotations.tsv"),
#'                      cpus = 1, use_cache = FALSE, report_fdr = 0.1,
#'                      output_dir = file.path(tempdir(), "example_themes"))
#' res <- reduce_terms(res, "wang")
#' themes(res)
#' head(themes(res, "example_DESeq2_results", "mwu", "down", "wang"))
#' @export
reduce_terms <- function(x, reduce_methods = c("wang", "ic", "slim"), ...) {
    args <- c(list(reduce_methods = reduce_methods), list(...))
    x <- .update_settings(x, args)
    bp <- .make_bpparam(x@settings$cpus, x@settings$backend)
    on.exit(if (methods::is(bp, "MulticoreParam") && BiocParallel::bpisup(bp)) BiocParallel::bpstop(bp), add = TRUE)
    x@runs <- lapply(x@runs, function(r) {
        if (identical(r@settings$namespace, "SETS")) return(r)
        r <- .update_settings(r, args)
        r@settings$output_dir <- r@info$output_dir
        .reduce_object(r, bp)
    })
    x
}

.theme_table <- function(x, parts, what) {
    th <- x@info$themes
    if (is.null(th)) stop("No themes in this result; run reduce_terms() first", call. = FALSE)
    if (!length(parts)) return(names(th))
    key <- paste(parts, collapse = "|")
    if (!key %in% names(th))
        stop("No themes for '", key, "'. Available: ", paste(names(th), collapse = ", "), call. = FALSE)
    th[[key]][[what]]
}

#' Themes of a goferResult
#'
#' @param x A \code{goferResult} with themes (see \code{\link{reduce_terms}}).
#' @param ... The name of a result table (as in \code{\link{results}})
#'   followed by the reduction method, for example
#'   \code{"F_VNO", "mwu", "up", "wang"}. No arguments: the names of all
#'   theme tables.
#' @param namespace GO namespace. \code{themes()} and \code{theme_members()}
#'   take one (default: the first of the option \code{plot_namespaces});
#'   \code{all_themes()} takes one or more (default: all).
#' @param method For \code{all_themes()}: the reduction method. Default:
#'   the first method of the run.
#' @return \code{themes()}: one row per theme. \code{theme_members()}: one
#'   row per significant term with its theme. \code{all_themes()}: the
#'   themes of every result table in one data frame, with the parts of the
#'   table name as leading columns (no rows when there are no themes).
#' @examples
#' ext <- system.file("example_data", package = "gofer")
#' res <- enrich_scores(file.path(ext, "example_DESeq2_results.tsv"),
#'                      file.path(ext, "example_GO_annotations.tsv"),
#'                      cpus = 1, use_cache = FALSE, report_fdr = 0.1, reduce_methods = "slim",
#'                      output_dir = file.path(tempdir(), "example_themes2"))
#' head(theme_members(res, "example_DESeq2_results", "mwu", "down", "slim"))
#' @export
themes <- function(x, ..., namespace = NULL) .theme_table(.run(x, namespace), c(...), "themes")

#' @rdname themes
#' @export
theme_members <- function(x, ..., namespace = NULL) .theme_table(.run(x, namespace), c(...), "members")

#' @rdname themes
#' @export
all_themes <- function(x, method = NULL, namespace = NULL) {
    runs <- .runs(x, namespace)
    if (!length(unlist(lapply(runs, function(r) names(r@info$themes))))) return(data.frame())
    method <- .theme_method(runs, method)
    .stack_namespaces(runs, function(r) {
        th <- r@info$themes
        keys <- names(th)[sub("^.*\\|", "", names(th)) == method]
        out <- lapply(keys, function(k) {
            t <- th[[k]]$themes
            if (is.null(t) || !nrow(t)) return(NULL)
            cbind(.key_columns(rep(sub("\\|[^|]*$", "", k), nrow(t)), r@info$mode), reduction = method, t)
        })
        do.call(rbind, out)
    })
}
