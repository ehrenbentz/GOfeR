## Gene-level tables: the genes of significant terms with the values the
## test used.

## Universe genes of one score table with their score and the fold change,
## statistic and p-value columns of the input table.
.gene_table <- function(design, tab, s, fisher = FALSE) {
    out <- data.frame(gene = design$genes)
    if (fisher) out$significant <- design$values <= s$threshold else out$score <- design$values
    extra <- intersect(as.character(c(s$fold_change_column, s$wald_column, s$pvalue_column, s$fisher_column)), names(tab))
    extra <- extra[!startsWith(extra, ".")]
    if (length(extra)) out <- cbind(out, tab[match(design$genes, tab$gene), extra, drop = FALSE])
    rownames(out) <- NULL
    out
}

## All universe genes of one result table with the values the test used.
## Score runs with mwu or pr: score and rank in the direction of the test
## (1 = strongest). Score runs with fisher: significance. Module runs: kME
## to the module, its rank and module membership.
.ranked_genes <- function(x, parts) {
    if (x@info$mode == "scores") {
        fisher <- parts[2] == "fisher"
        genes <- x@info$gene_data[[paste0(parts[1], if (fisher) "|fisher" else "|score")]]
        if (!fisher) {
            v <- if (parts[3] == "down") -genes$score else if (parts[3] == "two_sided") abs(genes$score) else genes$score
            genes$rank <- rank(-v, ties.method = "min")
        }
        return(genes)
    }
    gd <- x@info$gene_data[[parts[1]]]
    out <- data.frame(gene = gd$gene)
    out$module_member <- gd[[paste0("member|", parts[2])]]
    kme <- gd[[paste0(x@settings$kme_prefix, parts[2])]]
    if (!is.null(kme)) {
        if (startsWith(parts[3], "unsigned")) kme <- abs(kme)
        out$kME <- kme
        out$rank <- rank(-kme, ties.method = "min")
    }
    out
}

## Term IDs from IDs or names of one result table.
.term_ids <- function(res, terms, key) {
    by_name <- match(terms, res$term_name)
    named <- !terms %in% res$term_id & !is.na(by_name)
    terms[named] <- res$term_id[by_name[named]]
    unknown <- setdiff(terms, res$term_id)
    if (length(unknown)) stop("Not a term of result table '", key, "': ", .show_some(unknown), call. = FALSE)
    terms
}

## Genes of the given terms of one result table (default: its significant
## terms), terms sorted by FDR and genes by rank.
.run_term_genes <- function(x, key, terms = NULL, members_only = FALSE) {
    if (!key %in% names(x@results))
        stop("No result table '", key, "'. Available: ", paste(names(x@results), collapse = ", "), call. = FALSE)
    res <- x@results[[key]]
    parts <- strsplit(key, "|", fixed = TRUE)[[1]]
    terms <- if (is.null(terms)) res$term_id[!is.na(res$fdr) & res$fdr <= x@settings$report_fdr] else .term_ids(res, terms, key)
    cg <- x@category_genes
    cg <- cg[cg$table == parts[1] & cg$term_id %in% terms, , drop = FALSE]
    not_stored <- setdiff(terms, cg$term_id)
    if (length(not_stored))
        stop("Genes are kept only for terms significant at report_fdr (", x@settings$report_fdr,
             ") in at least one result table of '", parts[1], "'. Not kept: ", .show_some(not_stored), call. = FALSE)
    if (!nrow(cg)) return(data.frame())

    genes <- .ranked_genes(x, parts)
    if (members_only && !is.null(genes$module_member)) genes <- genes[genes$module_member, , drop = FALSE]
    sets <- strsplit(cg$genes, ";", fixed = TRUE)
    info <- res[match(cg$term_id, res$term_id), c("term_id", "term_name", "fdr")]
    out <- lapply(seq_along(sets), function(i) {
        g <- genes[genes$gene %in% sets[[i]], , drop = FALSE]
        if (!nrow(g)) return(NULL)
        first <- if (!is.null(g$rank)) g$rank else if (!is.null(g$significant)) !g$significant else !g$module_member
        g <- g[order(first), , drop = FALSE]
        cbind(info[rep(i, nrow(g)), , drop = FALSE], g)
    })
    out <- do.call(rbind, out)
    if (is.null(out)) return(data.frame())
    out <- out[order(out$fdr, out$term_id), , drop = FALSE]
    .add_gene_info(out, x@info$gene_info)
}

## One file per result table with significant terms. Module runs: the module
## members among the genes of each term.
.write_gene_tables <- function(x, bp = NULL) {
    s <- x@settings
    keys <- names(x@results)[vapply(x@results, function(df) any(!is.na(df$fdr) & df$fdr <= s$report_fdr), logical(1))]
    n <- sum(unlist(.par_map(keys, .write_gene_table, x = x, bp = bp)))
    .log("Gene tables of significant terms: ", n, " files in '", file.path(s$output_dir, "GENE_TABLES"), "'")
    invisible(NULL)
}

## Gene table of one result table; TRUE when a file was written.
.write_gene_table <- function(key, x) {
    tab <- .run_term_genes(x, key, members_only = TRUE)
    if (!nrow(tab)) return(FALSE)
    .write_tsv(tab, file.path(x@settings$output_dir, "GENE_TABLES",
                              paste0(.family_stem(key, x@settings), "_term_genes.tsv")))
    TRUE
}

#' Genes of significant terms
#'
#' The genes behind the significant terms of one result table, with the
#' values the test used. The same tables are written to the
#' \code{GENE_TABLES} folder of each namespace during a run (option
#' \code{write_gene_tables}).
#'
#' Score runs with mwu or pr: every universe gene annotated to the term
#' with its \code{score} (the value genes were ranked by), its \code{rank}
#' among all universe genes in the direction of the test (1 is the gene that
#' contributes most to the term) and the fold change, statistic and p-value
#' columns of the input table. Score runs with fisher: every universe gene
#' of the term, the significant genes first.
#'
#' Module runs: every universe gene of the term with its kME to the module,
#' the rank of that kME among all genes and whether the gene is a member of
#' the module. The files written during a run hold the module members only.
#' When module membership is not given, the column is left out and the
#' files hold all genes of each term. For fisher on membership alone, the
#' table has no kME and lists the members first.
#'
#' With the option \code{gene_info} (a file or data frame with gene IDs in
#' the first column), its further columns, for example gene symbol and
#' protein name, follow the gene ID.
#'
#' Genes are kept for terms that are significant at \code{report_fdr} in at
#' least one result table of the score table or network.
#'
#' @param x A \code{goferResult}.
#' @param ... The parts of the name of one result table (score runs: table,
#'   method, direction; module runs: network, module, method).
#' @param terms GO IDs or term names. Default: all significant terms of the
#'   result table.
#' @param namespace GO namespace. Default: the first of the option
#'   \code{plot_namespaces} (BP).
#' @return A data frame with one row per term and gene, terms sorted by FDR
#'   and genes by rank; no rows when the table has no significant terms.
#' @examples
#' ext <- system.file("example_data", package = "gofer")
#' res <- enrich_scores(file.path(ext, "example_DESeq2_results.tsv"),
#'                      file.path(ext, "example_GO_annotations.tsv"),
#'                      gene_info = file.path(ext, "example_gene_info.tsv"),
#'                      namespace = "BP", cpus = 1, use_cache = FALSE,
#'                      output_dir = file.path(tempdir(), "example_term_genes"))
#' head(term_genes(res, "example_DESeq2_results", "mwu", "up"))
#' term_genes(res, "example_DESeq2_results", "mwu", "up", terms = "DNA replication")
#' @export
term_genes <- function(x, ..., terms = NULL, namespace = NULL) {
    .run_term_genes(.run(x, namespace), .one_key(x, c(...)), terms)
}

## Name of one result table from its parts.
.one_key <- function(x, parts) {
    if (length(parts) != 3 && !(length(parts) == 1 && grepl("|", parts, fixed = TRUE)))
        stop("Give the name of one result table: ",
             if (x@info$mode == "scores") "table, method, direction" else "network, module, method", call. = FALSE)
    paste(parts, collapse = "|")
}

## Rank plot of one result table: one row per term with a tick at the rank
## of each of its genes among all genes, a diamond at their median rank, and
## a strip with the gene score along the ranking.
.ranks_plot <- function(x, key, top_terms, fdr, file, dpi, title = NULL, cols = .plot_colours(x@settings),
                        terms = NULL) {
    parts <- strsplit(key, "|", fixed = TRUE)[[1]]
    scores <- x@info$mode == "scores"
    if ((if (scores) parts[2] else parts[3]) == "fisher")
        stop("Rank plots show a ranked gene list (mwu and pr); fisher does not rank genes", call. = FALSE)
    res <- x@results[[key]]
    if (is.null(res)) stop("No result table '", key, "'", call. = FALSE)
    sel <- if (is.null(terms)) utils::head(res$term_id[!is.na(res$fdr) & res$fdr <= fdr], top_terms) else .term_ids(res, terms, key)
    if (!length(sel)) return(invisible(NULL))
    tg <- .run_term_genes(x, key, sel)
    all <- .ranked_genes(x, parts)
    value <- if (scores) all$score else all$kME
    N <- nrow(all)

    info <- res[match(sel, res$term_id), c("term_id", "term_name", "fdr")]
    info <- info[order(info$fdr, info$term_id), ]
    info$y <- rev(seq_len(nrow(info)))
    info$n <- as.integer(table(factor(tg$term_id, levels = info$term_id)))
    info$median <- vapply(info$term_id, function(id) stats::median(tg$rank[tg$term_id == id]), numeric(1))
    info$note <- paste0(info$n, " genes, FDR ", formatC(info$fdr, format = "g", digits = 2))
    tg$y <- info$y[match(tg$term_id, info$term_id)]

    n_bins <- min(400, N)
    bin <- pmin(n_bins, ceiling(rank(all$rank, ties.method = "first") / N * n_bins))
    strip <- data.frame(x = (sort(unique(bin)) - 0.5) * N / n_bins, score = as.numeric(tapply(value, bin, mean)))
    limit <- stats::quantile(abs(value), 0.98, na.rm = TRUE)
    strip$score <- pmax(pmin(strip$score, limit), -limit)
    direction <- if (scores) parts[3] else "enriched"
    tick_col <- unname(cols$direction[direction])
    x_label <- if (!scores) "Gene rank by kME (1 = highest kME to the module)"
               else paste0("Gene rank (1 = ", c(up = "most up-regulated", down = "most down-regulated",
                                               enriched = "strongest difference",
                                               two_sided = "strongest difference")[[direction]], ")")
    p <- ggplot2::ggplot() +
        ggplot2::geom_tile(data = strip, ggplot2::aes(x = .data$x, y = 0, fill = .data$score, colour = .data$score),
                           width = N / n_bins, height = 0.5, linewidth = 0.1) +
        ggplot2::scale_colour_gradient2(low = cols$direction[["down"]], mid = "grey96", high = cols$direction[["up"]],
                                        midpoint = 0, limits = c(-limit, limit), guide = "none") +
        ggplot2::geom_segment(data = tg, ggplot2::aes(x = .data$rank, xend = .data$rank,
                                                      y = .data$y - 0.36, yend = .data$y + 0.36),
                              colour = tick_col, alpha = 0.6, linewidth = 0.25) +
        ggplot2::geom_point(data = info, ggplot2::aes(x = .data$median, y = .data$y),
                            shape = 23, size = 1.7, fill = "white", colour = "black", stroke = 0.4) +
        ggplot2::geom_text(data = info, ggplot2::aes(x = N * 1.015, y = .data$y, label = .data$note),
                           hjust = 0, size = 2.2, colour = "grey25") +
        ggplot2::scale_fill_gradient2(low = cols$direction[["down"]], mid = "grey96", high = cols$direction[["up"]],
                                      midpoint = 0, limits = c(-limit, limit),
                                      name = if (scores) "Gene score" else "kME") +
        ggplot2::scale_y_continuous(breaks = c(0, info$y), labels = c(if (scores) "gene score" else "kME",
                                                                      .shorten(info$term_name, 52)),
                                    expand = ggplot2::expansion(add = 0.35)) +
        ggplot2::scale_x_continuous(limits = c(0, N * 1.31), breaks = pretty(c(1, N), 5)[pretty(c(1, N), 5) <= N],
                                    expand = ggplot2::expansion(mult = c(0.005, 0))) +
        ggplot2::labs(x = x_label, y = NULL, title = title) +
        ggplot2::theme_bw(base_size = 8) +
        ggplot2::theme(panel.grid = ggplot2::element_blank(),
                       axis.text.y = ggplot2::element_text(colour = "black"),
                       axis.ticks.y = ggplot2::element_blank(),
                       plot.title = ggplot2::element_text(size = 9), plot.title.position = "plot",
                       legend.key.height = ggplot2::unit(0.14, "in"), legend.key.width = ggplot2::unit(0.12, "in"))
    if (!is.null(file)) {
        .open_png(file, 7.2, 1.15 + 0.3 * nrow(info) + if (is.null(title)) 0 else 0.25, dpi)
        print(p)
        grDevices::dev.off()
    } else {
        print(p)
    }
    invisible(p)
}

#' Rank plot of the genes of significant terms
#'
#' For one result table of a ranking test (mwu or pr), shows where the genes
#' of each term fall in the ranked gene list. Each row is a term; every tick
#' is one gene of the term at its rank among all genes, and the diamond
#' marks the median rank of the term's genes. The strip at the bottom shows
#' the gene score along the ranking (the kME for modules). Ticks crowded
#' toward the left are the genes that make the term significant.
#'
#' @inheritParams gofer-plots
#' @param ... The parts of the name of one result table (score runs: table,
#'   method, direction; module runs: network, module, method).
#' @param terms GO IDs or term names to show. Default: the most significant
#'   terms of the result table.
#' @param top_terms Number of terms shown when \code{terms} is not given.
#'   Default: the option \code{ranks_top_terms}.
#' @return Invisibly, the ggplot object; NULL when the table has no
#'   significant terms.
#' @examples
#' ext <- system.file("example_data", package = "gofer")
#' res <- enrich_scores(file.path(ext, "example_DESeq2_results.tsv"),
#'                      file.path(ext, "example_GO_annotations.tsv"),
#'                      namespace = "BP", cpus = 1, use_cache = FALSE,
#'                      output_dir = file.path(tempdir(), "example_ranks"))
#' plot_term_ranks(res, "example_DESeq2_results", "mwu", "up")
#' @export
plot_term_ranks <- function(x, ..., terms = NULL, namespace = NULL, top_terms = NULL, fdr = NULL, file = NULL,
                            dpi = NULL, title = NULL, colors = list()) {
    s <- .update_settings(x, colors)@settings
    key <- .one_key(x, c(...))
    if (is.null(fdr)) fdr <- s$report_fdr
    .each_namespace(.plot_runs(x, namespace), file, function(r, f) {
        auto <- .auto_title(r@settings$namespace, key, "Gene ranks of the top terms", fdr)
        .ranks_plot(r, key, if (is.null(top_terms)) s$ranks_top_terms else top_terms, fdr, f,
                    if (is.null(dpi)) s$plot_dpi else dpi, title = .resolve_title(title, auto),
                    cols = .plot_colours(s), terms = terms)
    })
}
