#' GO enrichment of WGCNA co-expression modules
#'
#' Tests GO categories for every module of one or more WGCNA networks. Each
#' module is its own multiple-testing family. Methods (option
#' \code{module_methods}): \code{fisher} (module membership),
#' \code{signed_kme_mwu} and \code{unsigned_kme_mwu} (Mann-Whitney U on the
#' signed or absolute kME of all genes, upward), \code{signed_kme_pr} and
#' \code{unsigned_kme_pr} (average precision on the same rankings). A
#' recurrence table per network counts the modules in which each term is
#' significant.
#'
#' @section kME values:
#' \code{kme} holds the kME of every gene of the network to every module, in
#' one of these forms:
#' \itemize{
#'   \item A kME matrix (file or data frame): gene IDs in the first column or
#'     in the row names (the output of \code{WGCNA::signedKME()} can be passed
#'     as it is) and one kME column per module, named \code{kME<module>},
#'     \code{kME_<module>}, \code{kME.<module>}, \code{kME-<module>} or by
#'     the module alone.
#'   \item A directory with one file per module, each with gene IDs in the
#'     first column and kME in the second. The module is named by the column
#'     header (\code{kMEblue}, or headers that differ between the files),
#'     otherwise by the file name (\code{kME_blue.tsv}, \code{blue.tsv}).
#'     Every file must hold all genes of the network, not only the members
#'     of its module, because the kME tests rank all genes.
#'   \item A directory of kME matrices, or a named vector or list of the
#'     forms above: one network each.
#' }
#'
#' @section Module membership:
#' The module of each gene is needed for \code{fisher} only. With it, the kME
#' tests also report the number of module members, and gene tables mark the
#' members. It is taken from \code{modules}, else from the column
#' \code{module_color} of a kME matrix (option \code{module_column}).
#' \code{modules} takes one of these forms, each holding all genes of the
#' network:
#' \itemize{
#'   \item A file or data frame with gene IDs in the first column and the
#'     module of each gene in the second.
#'   \item A directory with one file per module, each with gene IDs in the
#'     first column and 1 (member) or 0 in the second. A gene can be a member
#'     of several modules.
#'   \item A named list of these for several networks, with the names of the
#'     networks of \code{kme}.
#' }
#' With \code{module_methods = "fisher"}, \code{kme} can be NULL; the genes
#' of \code{modules} are then the genes of the network.
#'
#' @param kme kME values (see the section kME values), or NULL for
#'   \code{fisher} on module membership alone.
#' @param annotations Gene-to-GO annotations (see \code{\link{enrich_scores}}).
#' @param modules Optional module membership (see the section Module
#'   membership).
#' @param ... Options as \code{key = value}; see \code{\link{write_config}}.
#' @param config Optional configuration file.
#' @return A \code{goferResult} object. Result tables have the columns
#'   described in \code{\link{enrich_scores}}, with \code{module} and
#'   \code{module_members} added; \code{summary()} has one row per module
#'   and method.
#' @examples
#' ext <- system.file("example_data", package = "gofer")
#' res <- enrich_modules(file.path(ext, "example_kME_matrix.tsv"),
#'                       file.path(ext, "example_GO_annotations.tsv"),
#'                       cpus = 1, use_cache = FALSE, output_dir = file.path(tempdir(), "example_modules"))
#' res
#' head(results(res, "example_kME_matrix", "turquoise", "signed_kme_mwu"))
#' @export
enrich_modules <- function(kme = NULL, annotations = NULL, modules = NULL, ..., config = NULL) {
    .run_namespaces(list(...), config, "modules",
                    function(run) .modules_one_namespace(kme, annotations, run, modules),
                    has_go = !is.null(annotations))
}

## Modules tested in the GO namespace of one run.
.modules_one_namespace <- function(kme, annotations, run, membership = NULL) {
    s <- run$s
    ann <- if (is.null(run$ann)) .cached_annotations(annotations, run) else run$ann
    if (.no_annotations(ann, run)) return(NULL)
    tables <- .module_inputs(kme, membership, s)
    meths <- s$module_methods
    results <- list(); pr_families <- list(); designs <- list(); module_info <- list(); mf_cor <- list(); gene_data <- list()
    jobs <- list()

    for (net in names(tables)) {
        std <- .standard_kme_table(tables[[net]]$tab, s, net, tables[[net]]$member)
        tab <- std$tab
        modules <- setdiff(std$modules, s$exclude_modules)
        if (!length(modules))
            stop("Every module of '", net, "' is listed in exclude_modules", call. = FALSE)
        d <- .build_design(tab$gene, seq_len(nrow(tab)), ann, run$hier, s, net)
        rows <- d$values
        designs[[net]] <- d
        gd <- data.frame(gene = d$genes, tab[rows, if (std$has_kme) paste0(s$kme_prefix, modules), drop = FALSE],
                         check.names = FALSE)
        if (!is.null(std$member)) {
            members <- as.data.frame(std$member[rows, modules, drop = FALSE])
            names(members) <- paste0("member|", modules)
            gd <- cbind(gd, members)
        }
        gene_data[[net]] <- gd
        base <- .base_columns(d, run$obo)
        for (m in modules) {
            k <- if (std$has_kme) tab[[paste0(s$kme_prefix, m)]][rows]
            if (anyNA(k)) stop("Missing kME values for module '", m, "' in '", net, "'", call. = FALSE)
            member <- if (is.null(std$member)) rep(NA, length(rows)) else unname(std$member[rows, m])
            jobs[[paste0(net, "|", m)]] <- list(net = net, module = m, k = k, member = member, base = base)
        }
    }
    done <- .par_map(jobs, .module_tests, designs = designs, s = s, bp = run$bp)
    for (key0 in names(done)) {
        module_info[[key0]] <- done[[key0]]$info
        results <- c(results, done[[key0]]$results)
        mf_cor <- c(mf_cor, done[[key0]]$mf_cor)
        pr_families <- c(pr_families, done[[key0]]$pr_families)
    }

    if (length(pr_families)) {
        pv <- .pr_families(pr_families, s, run$bp)
        for (fk in names(pr_families)) {
            f <- pr_families[[fk]]
            df <- f$base
            df$average_precision <- f$ap
            df$null_exceedances <- pv[[fk]]$exceedances
            df$null_resamples <- pv[[fk]]$resamples
            df$p_value <- pv[[fk]]$p
            df$p_value_method <- pv[[fk]]$method
            results[[fk]] <- .finish_family(df, designs[[f$network]], s)
        }
    }

    key_parts <- do.call(rbind, strsplit(names(results), "|", fixed = TRUE))
    results <- results[order(match(key_parts[, 1], names(tables)), match(key_parts[, 3], meths))]

    summary_rows <- list(); sig_terms <- list()
    for (key in names(results)) {
        parts <- strsplit(key, "|", fixed = TRUE)[[1]]
        net <- parts[1]; m <- parts[2]; meth <- parts[3]
        df <- results[[key]]
        prefix <- if (is.null(s$output_prefix)) net else paste0(s$output_prefix, "_", net)
        .write_tsv(df, file.path(s$output_dir, "MODULES", net, toupper(meth),
                                 paste0(prefix, "_", m, "_", meth, "_", s$namespace, ".tsv")))
        sig <- !is.na(df$fdr) & df$fdr <= s$report_fdr
        summary_rows[[key]] <- data.frame(network = net, module = m,
                                          module_members = module_info[[paste0(net, "|", m)]]$members,
                                          method = meth, n_tests = nrow(df), n_universe = .first(df$n_universe),
                                          n_significant = sum(sig), fdr_cutoff = s$report_fdr,
                                          mf_correlation = .first(mf_cor[[key]]))
        sig_terms[[net]] <- union(sig_terms[[net]], df$term_id[sig])
    }
    summary <- do.call(rbind, unname(summary_rows))
    .write_tsv(summary, file.path(s$output_dir, paste0("summary_modules_", s$namespace, ".tsv")))

    recurrence <- list()
    for (net in names(tables)) {
        rec <- .base_columns(designs[[net]], run$obo)
        mods <- unique(vapply(names(results)[startsWith(names(results), paste0(net, "|"))],
                              function(k) strsplit(k, "|", fixed = TRUE)[[1]][2], character(1)))
        for (meth in meths) {
            keys <- paste0(net, "|", mods, "|", meth)
            sig <- vapply(keys, function(k) {
                df <- results[[k]]
                q <- df$fdr[match(rec$term_id, df$term_id)]
                !is.na(q) & q <= s$report_fdr
            }, logical(nrow(rec)))
            sig <- matrix(sig, nrow = nrow(rec))
            rec[[paste0(meth, "_n_modules")]] <- rowSums(sig)
            hit <- which(sig, arr.ind = TRUE)
            hit_mods <- character(nrow(rec))
            if (nrow(hit)) {
                joined <- tapply(mods[hit[, 2]], hit[, 1], paste, collapse = ";")
                hit_mods[as.integer(names(joined))] <- joined
            }
            rec[[paste0(meth, "_modules")]] <- hit_mods
        }
        n_cols <- paste0(meths, "_n_modules")
        rec <- rec[rowSums(rec[, n_cols, drop = FALSE]) > 0, , drop = FALSE]
        rec <- rec[order(-rec[[n_cols[1]]], rec$term_id), , drop = FALSE]
        recurrence[[net]] <- rec
        prefix <- if (is.null(s$output_prefix)) net else paste0(s$output_prefix, "_", net)
        .write_tsv(rec, file.path(s$output_dir, "MODULES", net, paste0(prefix, "_recurrence_", s$namespace, ".tsv")))
    }

    term_genes <- list()
    for (net in names(sig_terms)) {
        tg <- .term_genes(designs[[net]], sig_terms[[net]])
        prefix <- if (is.null(s$output_prefix)) net else paste0(s$output_prefix, "_", net)
        if (isTRUE(s$write_gene_lists) && nrow(tg))
            .write_tsv(tg, file.path(s$output_dir, "GENE_LISTS",
                                     paste0(prefix, "_significant_term_genes_", s$namespace, ".tsv")))
        if (nrow(tg)) term_genes[[net]] <- data.frame(table = net, tg)
    }
    gene_lists <- do.call(rbind, unname(term_genes))
    .log("Done: ", length(module_info), " modules in ", length(tables), " network(s); ",
         sum(summary$n_significant), " significant terms at FDR <= ", s$report_fdr, " in ",
         sum(summary$n_significant > 0), " of ", nrow(summary), " result tables")

    res <- methods::new("goferRun", results = results, summary = summary,
                 category_genes = if (is.null(gene_lists)) data.frame() else gene_lists,
                 settings = s,
                 info = list(go_file = run$go_file, go_version = run$obo$data_version,
                             term_gene_counts = .term_gene_counts(ann),
                             n_annotated_genes = length(ann$genes),
                             annotation_stats = ann$stats, mode = "modules", gene_data = gene_data, gene_info = run$gene_info,
                             recurrence = recurrence, output_dir = normalizePath(s$output_dir)))
    .post_process(res, run$bp)
}

## Tests of one module: result tables of fisher and the kME MWU tests, and
## precision-recall families (tested later for all modules together).
.module_tests <- function(job, designs, s) {
    meths <- s$module_methods
    net <- job$net
    m <- job$module
    k <- job$k
    member <- job$member
    d <- designs[[net]]
    base <- job$base
    key0 <- paste0(net, "|", m)
    results <- list(); mf_cor <- list(); pr_families <- list()
    mbase <- base
    mbase$module <- rep(m, nrow(base))
    mbase$module_members <- rep(sum(member), nrow(base))
    if ("fisher" %in% meths) {
        fr <- .fisher_tests(d$membership, member)
        df <- mbase
        df$n_module_genes <- fr$sig_genes
        df$enrichment_ratio <- fr$enrichment_ratio
        df$odds_ratio <- fr$odds_ratio
        df$p_value <- fr$pval
        results[[paste0(key0, "|fisher")]] <- .finish_family(df, d, s)
        mf_cor[[paste0(key0, "|fisher")]] <- .mf_correlation(member, d$gene_mf)
    }
    for (mm in intersect(c("signed_kme_mwu", "unsigned_kme_mwu"), meths)) {
        v <- if (mm == "signed_kme_mwu") k else abs(k)
        res <- .mwu_tests(d$membership, v, "greater")
        df <- mbase
        df$delta_rank <- res$delta_rank
        df$p_value <- res$greater
        results[[paste0(key0, "|", mm)]] <- .finish_family(df, d, s)
        mf_cor[[paste0(key0, "|", mm)]] <- .mf_correlation(v, d$gene_mf)
    }
    for (pm in intersect(c("signed_kme_pr", "unsigned_kme_pr"), meths)) {
        v <- if (pm == "signed_kme_pr") k else abs(k)
        mf_cor[[paste0(key0, "|", pm)]] <- .mf_correlation(v, d$gene_mf)
        pr_families[[paste0(key0, "|", pm)]] <- list(
            ap = .average_precision(d$membership, v), sizes = d$sizes,
            n_universe = d$n_universe, base = mbase, network = net)
    }
    list(info = list(network = net, module = m, members = sum(member)), results = results, mf_cor = mf_cor,
         pr_families = pr_families)
}
