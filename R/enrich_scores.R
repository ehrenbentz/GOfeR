## Directions tested for mwu and pr. A score type given by the user must fit
## the direction: signed scores for up and down, an unsigned score for
## enriched. Without one, the score is chosen for each table from its format
## (see .table_settings).
.score_plan <- function(s) {
    d <- s$test_direction
    if (!is.null(s$score_type)) {
        signed <- s$score_type %in% .signed_score_types
        if (signed && d == "enriched")
            stop("score_type ", s$score_type, " is signed; test_direction enriched needs an unsigned score (pvalue)", call. = FALSE)
        if (!signed && d != "enriched")
            stop("score_type pvalue is unsigned; test_direction ", d, " needs a signed score (wald or signed_pvalue)", call. = FALSE)
    }
    s$directions <- if (d == "both") c("up", "down") else d
    s
}

.check_common <- function(s) {
    if (s$min_genes < 1) stop("min_genes must be >= 1", call. = FALSE)
    if (!is.null(s$max_genes) && s$max_genes < s$min_genes)
        stop("max_genes cannot be smaller than min_genes", call. = FALSE)
    if (!is.null(s$max_genes_fraction) && !(s$max_genes_fraction > 0 && s$max_genes_fraction <= 1))
        stop("max_genes_fraction must be in (0, 1], or NULL", call. = FALSE)
    if (!is.null(s$min_level) && !is.null(s$max_level) && s$min_level > s$max_level)
        stop("min_level cannot be greater than max_level", call. = FALSE)
    if (!is.null(s$theme_min_level) && s$theme_min_level < 0)
        stop("theme_min_level must be >= 0, or NULL", call. = FALSE)
    if (!(s$similarity_threshold > 0 && s$similarity_threshold <= 1))
        stop("similarity_threshold must be in (0, 1]", call. = FALSE)
    if (!(s$cluster_cut_height > 0 && s$cluster_cut_height < 1))
        stop("cluster_cut_height must be between 0 and 1", call. = FALSE)
    if (!is.null(s$cpus) && s$cpus < 1) stop("cpus must be >= 1, or NULL", call. = FALSE)
    .plot_colours(s)
    if (s$pr_resamples < 1000) stop("pr_resamples must be >= 1000", call. = FALSE)
    if (s$pr_max_resamples < s$pr_resamples)
        stop("pr_max_resamples must be >= pr_resamples", call. = FALSE)
    if (s$pr_tail_size < 10 || s$pr_tail_size >= s$pr_resamples)
        stop("pr_tail_size must be >= 10 and smaller than pr_resamples", call. = FALSE)
    for (key in c("namespace", "universe", "output_dir", "backend", "propagate_part_of",
                  "reduce_redundancy", "retain_go_obo", "write_gene_lists", "use_cache")) {
        if (is.null(s[[key]])) stop("Option '", key, "' cannot be NULL", call. = FALSE)
    }
}

## Runs one function per GO namespace and collects the results. Settings,
## log, workers and the GO file are shared by the namespaces; each namespace
## gets its own ontology, its own subfolder of the output directory and its
## own result object. Namespaces without annotated genes are skipped.
.run_namespaces <- function(call_args, config, applies, one_namespace, has_go = TRUE) {
    objects <- list()
    for (key in c("gene_info", "gene_sets")) {
        value <- call_args[[key]]
        if (is.null(value) || (is.character(value) && length(value) == 1)) next
        objects[[key]] <- value
        call_args[[key]] <- "(R object)"
    }
    resolved <- .resolve_settings(call_args, config)
    s <- resolved$settings
    origin <- resolved$origin
    .check_option_mode(names(call_args), applies)
    if (is.null(s$pr_seed)) {
        s$pr_seed <- sample.int(1e6, 1)
        origin["pr_seed"] <- "drawn from R's random number generator"
    }
    .check_common(s)
    if (is.null(s$theme_min_level)) {
        s$theme_min_level <- if (is.null(s$min_level)) 3L else s$min_level
        origin["theme_min_level"] <- if (is.null(s$min_level)) "default (min_level is not set)" else "min_level"
    }
    .check_environment(s)
    if (applies == "scores") s <- .score_plan(s)
    out_dir <- s$output_dir
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
    .check_output_dir(out_dir)
    .log_env$file <- file.path(out_dir, "run_log.txt")
    file.create(.log_env$file)
    on.exit(.log_env$file <- NULL, add = TRUE)
    .log("GOfeR ", as.character(utils::packageVersion("gofer")), "; output directory '",
         normalizePath(out_dir), "'")
    bp <- .make_bpparam(s$cpus, s$backend)
    .log("Workers: ", BiocParallel::bpnworkers(bp), " (", class(bp)[1], ")")
    on.exit(if (methods::is(bp, "MulticoreParam") && BiocParallel::bpisup(bp)) BiocParallel::bpstop(bp),
            add = TRUE)
    gene_info <- .read_gene_info(if (is.null(objects$gene_info)) s$gene_info else objects$gene_info)
    sets <- .read_gene_sets(if (is.null(objects$gene_sets)) s$gene_sets else objects$gene_sets)
    if (!has_go && is.null(sets))
        stop("Nothing to test: give annotations (gene-to-GO), gene_sets, or both", call. = FALSE)
    if (!is.null(gene_info))
        .log("Gene information: ", nrow(gene_info), " genes; columns ", paste(names(gene_info)[-1], collapse = ", "))
    go_file <- if (has_go) .ensure_go_obo(s$go_file, s$retain_go_obo) else NULL
    go_version <- if (has_go) "not read" else "not used (gene sets only)"
    write_settings <- function() {
        header <- c("GOfeR settings of this run", "",
                    paste0("GOfeR version: ", as.character(utils::packageVersion("gofer"))),
                    paste0("Date: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
                    if (has_go) paste0("GO file: ", normalizePath(go_file), " (data-version ", go_version, ")")
                    else "GO file: not used (gene sets only)",
                    "This file can be passed back as config = to repeat the run.")
        writeLines(.render_settings(s, origin, applies = applies, header = header),
                   file.path(out_dir, "settings.txt"))
        .log("Settings written to '", file.path(out_dir, "settings.txt"), "'")
    }
    on.exit(write_settings(), add = TRUE, after = FALSE)

    runs <- list()
    for (ns in if (has_go) s$namespace else character(0)) {
        .log("Namespace ", ns)
        ont <- .cached_ontology(go_file, ns, s$propagate_part_of, s$use_cache)
        go_version <- ont$obo$data_version
        s_ns <- s
        s_ns$namespace <- ns
        s_ns$output_dir <- file.path(out_dir, ns)
        res <- one_namespace(list(s = s_ns, origin = origin, bp = bp, obo = ont$obo, hier = ont$hier,
                                  go_file = go_file, applies = applies, gene_info = gene_info))
        if (!is.null(res)) runs[[ns]] <- res
    }
    if (has_go && !length(runs))
        stop("The annotations hold no GO terms of the namespaces tested (",
             paste(s$namespace, collapse = ", "), ")", call. = FALSE)
    if (!is.null(sets)) {
        .log("User-defined gene sets: ", ncol(sets$G), " sets with ", length(sets$genes), " genes")
        s_ns <- s
        s_ns$namespace <- "SETS"
        s_ns$output_dir <- file.path(out_dir, "SETS")
        s_ns$plot_namespaces <- "SETS"
        s_ns$plots <- intersect(s$plots, c("dots", "dendrogram", "ranks"))
        s_ns["min_level"] <- list(NULL)
        s_ns["max_level"] <- list(NULL)
        s_ns["reduce_methods"] <- list(NULL)
        res <- one_namespace(list(s = s_ns, origin = origin, bp = bp, obo = sets$obo, hier = sets$hier,
                                  go_file = go_file, applies = applies, gene_info = gene_info, ann = sets))
        if (!is.null(res)) runs[["SETS"]] <- res
    }
    methods::new("goferResult", runs = runs, settings = s,
                 info = list(mode = applies, go_file = go_file, go_version = go_version,
                             output_dir = normalizePath(out_dir)))
}

## TRUE (with a log line) when no gene has a term in the namespace of a run.
.no_annotations <- function(ann, run) {
    if (length(ann$genes)) return(FALSE)
    .log("No gene is annotated to a term of namespace ", run$s$namespace, "; namespace skipped")
    TRUE
}

## Columns shared by every result table.
.base_columns <- function(design, obo) {
    data.frame(term_id = design$term_ids,
               term_name = unname(obo$term_name[design$term_ids]),
               level = design$level,
               n_genes = design$sizes,
               multifunctionality = .term_multifunctionality(design))
}

## Completes one family (one multiple-testing correction): FDR, universe
## size, merged terms; rows without a p-value are dropped. Column order:
## term columns, statistics, p-value, FDR, universe counts. Sorted by FDR,
## p-value and term.
.finish_family <- function(df, design, s) {
    df <- df[!is.na(df$p_value), , drop = FALSE]
    df$fdr <- .bh(df$p_value)
    df$n_universe <- rep(design$n_universe, nrow(df))
    if (isTRUE(s$reduce_redundancy)) df$merged_terms <- design$merged[match(df$term_id, design$term_ids)]
    last <- intersect(c("p_value", "p_value_method", "fdr", "n_universe", "n_sig_universe", "merged_terms"), names(df))
    df <- df[, c(setdiff(names(df), last), last), drop = FALSE]
    df <- df[order(df$fdr, df$p_value, df$term_id), , drop = FALSE]
    rownames(df) <- NULL
    df
}

## For each listed term, all universe genes annotated to it.
.term_genes <- function(design, terms) {
    rows <- which(design$term_ids %in% terms)
    if (length(rows) == 0) return(data.frame(term = character(0), genes = character(0)))
    sub <- methods::as(design$membership[rows, , drop = FALSE], "TsparseMatrix")
    genes <- tapply(design$genes[sub@j + 1], sub@i + 1, function(g) paste(sort(unique(g)), collapse = ";"))
    data.frame(term_id = design$term_ids[rows][as.integer(names(genes))], genes = unname(as.character(genes)))
}

#' GO enrichment of gene score tables
#'
#' Tests GO categories for enrichment in one or more tables of gene scores,
#' for example DESeq2 results. The GO namespaces of the option
#' \code{namespace} (default: BP, MF and CC) are tested one after another,
#' and each is written to its own subfolder of \code{output_dir}. Every option has a default; a config file
#' (see \code{\link{write_config}}) overrides the defaults, and options given
#' as arguments override the config file. All result tables, the settings of
#' the run and a log are written to \code{output_dir}.
#'
#' @param scores A file, a directory of files, a data frame, a DESeqResults
#'   object, or a named list of these. Gene IDs are taken from the row names
#'   (DESeqResults, or tables written with \code{write.table}) or from the
#'   first column.
#' @param annotations Gene-to-GO annotations: a file with lines
#'   \code{gene <TAB> GO:...;GO:...}, or a data frame with a gene column and
#'   a GO column of the same form.
#' @param ... Options as \code{key = value}; see \code{\link{write_config}}
#'   for the full list.
#' @param config Optional configuration file.
#' @return A \code{goferResult} object (see \code{\link{goferResult-class}}).
#' @section Result tables:
#' One table per score table, method and direction, each its own
#' multiple-testing family (Benjamini-Hochberg \code{fdr}). Shared columns:
#' \code{term_id}, \code{term_name}, \code{level} (longest path from the
#' root), \code{n_genes} (universe genes in the term),
#' \code{multifunctionality}, \code{p_value}, \code{fdr} and
#' \code{n_universe}. Method columns: \code{delta_rank} (mwu; mean rank of
#' the term's genes minus mean rank of the other genes),
#' \code{n_sig_genes}, \code{enrichment_ratio}, \code{odds_ratio} and
#' \code{n_sig_universe} (fisher), \code{average_precision},
#' \code{null_exceedances}, \code{null_resamples} and
#' \code{p_value_method} (pr).
#' @section Input formats:
#' Result tables of DESeq2, edgeR and limma are recognized by their column
#' names (option \code{de_format}), which sets the columns for the fold
#' change, the test statistic, the p-value and the adjusted p-value. Genes
#' are ranked by the signed test statistic where the table has one (DESeq2
#' \code{stat}, limma \code{t}) and by -log10(p) with the sign of the fold
#' change where it has none (edgeR, DESeq2 likelihood ratio tests). Tables
#' of any other origin work with the column options
#' (\code{pvalue_column}, \code{fold_change_column}, \code{wald_column},
#' \code{fisher_column}) or with \code{score_type = "raw"} and
#' \code{score_column}.
#' @section Fisher's exact test:
#' The significant set is the genes with \code{fisher_column} (default: the
#' adjusted p-value column of the format, \code{padj} for DESeq2) at or below \code{threshold}. Genes without a value in that
#' column are not part of the Fisher universe, so with \code{padj} the
#' genes removed by DESeq2 independent filtering are left out and the
#' Fisher universe can be smaller than the universe of mwu and pr.
#' \code{fisher_column = "pvalue"} thresholds raw p-values.
#' @section Multifunctionality:
#' Genes annotated to many terms can produce enrichment of many terms
#' whatever the experiment (Gillis and Pavlidis 2011). Each universe gene
#' gets a multifunctionality score, the sum over its tested terms of
#' 1 / (genes in the term x genes outside it), ranked and scaled to (0, 1].
#' The column \code{multifunctionality} of a result table is the mean of
#' that rank over the genes of the term (about 0.5 for a random gene set).
#' The column \code{mf_correlation} of \code{summary()} is the Spearman
#' correlation between the gene scores of the test and gene
#' multifunctionality; values far from 0 mean that the ranking itself
#' favours multifunctional genes. Both are diagnostics; no p-value is
#' adjusted.
#' @examples
#' ext <- system.file("example_data", package = "gofer")
#' res <- enrich_scores(file.path(ext, "example_DESeq2_results.tsv"),
#'                      file.path(ext, "example_GO_annotations.tsv"),
#'                      methods = "mwu,fisher", cpus = 1, use_cache = FALSE,
#'                      output_dir = file.path(tempdir(), "example_scores"))
#' res
#' head(results(res, "example_DESeq2_results", "mwu", "up"))
#' @export
enrich_scores <- function(scores, annotations = NULL, ..., config = NULL) {
    .run_namespaces(list(...), config, "scores",
                    function(run) .scores_one_namespace(scores, annotations, run),
                    has_go = !is.null(annotations))
}

## Score tables tested in the GO namespace of one run.
.scores_one_namespace <- function(scores, annotations, run) {
    s <- run$s
    directions <- s$directions
    if ("fisher" %in% s$methods && !(s$threshold > 0 && s$threshold <= 1))
        stop("threshold must be in (0, 1]", call. = FALSE)
    if (identical(s$score_type, "raw") && is.null(s$score_column))
        stop("score_type raw requires score_column", call. = FALSE)

    ann <- if (is.null(run$ann)) .cached_annotations(annotations, run) else run$ann
    if (.no_annotations(ann, run)) return(NULL)
    tables <- .collect_score_tables(scores)
    results <- list(); pr_families <- list(); designs <- list(); mf_cor <- list(); gene_data <- list()
    run_w <- run
    run_w$bp <- NULL
    done <- .par_map(names(tables), .score_table, tables = tables, ann = ann, run = run_w, bp = run$bp)
    for (p in done) {
        results <- c(results, p$results)
        pr_families <- c(pr_families, p$pr_families)
        designs <- c(designs, p$designs)
        mf_cor <- c(mf_cor, p$mf_cor)
        gene_data <- c(gene_data, p$gene_data)
    }

    if (length(pr_families)) {
        pv <- .pr_families(pr_families, s, run$bp)
        for (k in names(pr_families)) {
            f <- pr_families[[k]]
            df <- f$base
            df$average_precision <- f$ap
            df$null_exceedances <- pv[[k]]$exceedances
            df$null_resamples <- pv[[k]]$resamples
            df$p_value <- pv[[k]]$p
            df$p_value_method <- pv[[k]]$method
            results[[k]] <- .finish_family(df, designs[[f$design_key]], s)
        }
    }

    key_parts <- do.call(rbind, strsplit(names(results), "|", fixed = TRUE))
    results <- results[order(match(key_parts[, 1], names(tables)), match(key_parts[, 2], s$methods))]

    summary_rows <- list(); sig_terms <- list()
    for (key in names(results)) {
        parts <- strsplit(key, "|", fixed = TRUE)[[1]]
        tab_name <- parts[1]; method <- parts[2]; dir <- parts[3]
        prefix <- if (is.null(s$output_prefix)) tab_name else paste0(s$output_prefix, "_", tab_name)
        df <- results[[key]]
        .write_tsv(df, file.path(s$output_dir, toupper(method), toupper(dir),
                                 paste0(prefix, "_", method, "_", dir, "_", s$namespace, ".tsv")))
        summary_rows[[key]] <- data.frame(table = tab_name, method = method, direction = dir,
                                          n_tests = nrow(df), n_universe = .first(df$n_universe),
                                          n_significant = sum(df$fdr <= s$report_fdr, na.rm = TRUE),
                                          fdr_cutoff = s$report_fdr,
                                          mf_correlation = .first(mf_cor[[key]]))
        sig_terms[[tab_name]] <- union(sig_terms[[tab_name]], df$term_id[!is.na(df$fdr) & df$fdr <= s$report_fdr])
    }
    term_genes <- list()
    for (tab_name in names(sig_terms)) {
        d <- designs[[paste0(tab_name, "|score")]]
        df <- designs[[paste0(tab_name, "|fisher")]]
        tg <- if (is.null(d)) .term_genes(df, sig_terms[[tab_name]]) else .term_genes(d, sig_terms[[tab_name]])
        if (!is.null(d) && !is.null(df))
            tg <- rbind(tg, .term_genes(df, setdiff(sig_terms[[tab_name]], tg$term_id)))
        prefix <- if (is.null(s$output_prefix)) tab_name else paste0(s$output_prefix, "_", tab_name)
        if (isTRUE(s$write_gene_lists) && nrow(tg))
            .write_tsv(tg, file.path(s$output_dir, "GENE_LISTS",
                                     paste0(prefix, "_significant_term_genes_", s$namespace, ".tsv")))
        if (nrow(tg)) term_genes[[tab_name]] <- data.frame(table = tab_name, tg)
    }
    gene_lists <- do.call(rbind, unname(term_genes))
    summary <- do.call(rbind, unname(summary_rows))
    .write_tsv(summary, file.path(s$output_dir, paste0("summary_", s$namespace, ".tsv")))
    .log("Done: ", length(results), " result tables; ", sum(summary$n_significant), " significant terms at FDR <= ",
         s$report_fdr, " in ", sum(summary$n_significant > 0), " of them")

    res <- methods::new("goferRun", results = results, summary = summary,
                 category_genes = if (is.null(gene_lists)) data.frame() else gene_lists,
                 settings = s,
                 info = list(go_file = run$go_file, go_version = run$obo$data_version,
                             term_gene_counts = .term_gene_counts(ann),
                             n_annotated_genes = length(ann$genes),
                             annotation_stats = ann$stats, mode = "scores", gene_data = gene_data, gene_info = run$gene_info,
                             output_dir = normalizePath(s$output_dir)))
    .post_process(res, run$bp)
}

## Tests of one score table: result tables, precision-recall families
## (tested later for all tables together), designs, multifunctionality
## correlations and gene data.
.score_table <- function(tab_name, tables, ann, run) {
    s <- run$s
    directions <- s$directions
    results <- list(); pr_families <- list(); designs <- list(); mf_cor <- list(); gene_data <- list()
    prefix <- if (is.null(s$output_prefix)) tab_name else paste0(s$output_prefix, "_", tab_name)
    st <- .table_settings(tables[[tab_name]], s, tab_name)
    gs <- .gene_scores(tables[[tab_name]], st, tab_name)
    if (nrow(gs$duplicated)) {
        .write_tsv(gs$duplicated, file.path(s$output_dir, "DUPLICATED_GENE_IDS",
                                            paste0(prefix, "_duplicated_gene_ids.tsv")))
        .log(tab_name, ": ", nrow(gs$duplicated), " gene IDs occur on more than one row; ",
             "each row is analyzed as a separate gene")
    }

    if (any(s$methods %in% c("mwu", "pr"))) {
        ok <- !is.na(gs$value)
        if (st$score_type %in% c("wald", "raw") && all(gs$value[ok] >= 0))
            stop("All ", st$score_type, " scores in '", tab_name, "' are >= 0, so they carry no direction ",
                 "(DESeq2 LRT results have an unsigned stat column). Use score_type signed_pvalue, ",
                 "or test_direction enriched with score_type pvalue.", call. = FALSE)
        d <- .build_design(gs$gene[ok], gs$value[ok], ann, run$hier, s, tab_name)
        designs[[paste0(tab_name, "|score")]] <- d
        gene_data[[paste0(tab_name, "|score")]] <- .gene_table(d, tables[[tab_name]], st)
        base <- .base_columns(d, run$obo)
        if ("mwu" %in% s$methods) {
            if (isTRUE(s$two_sided)) {
                res <- .mwu_tests(d$membership, d$values, "two.sided")
                df <- base
                df$direction <- ifelse(res$delta_rank > 0, "up", ifelse(res$delta_rank < 0, "down", "none"))
                df$delta_rank <- res$delta_rank
                df$p_value <- res$two.sided
                results[[paste0(tab_name, "|mwu|two_sided")]] <- .finish_family(df, d, s)
                mf_cor[[paste0(tab_name, "|mwu|two_sided")]] <- .mf_correlation(abs(d$values), d$gene_mf)
            } else {
                alts <- c(up = "greater", down = "less", enriched = "greater")[directions]
                res <- .mwu_tests(d$membership, d$values, unique(unname(alts)))
                for (dir in directions) {
                    df <- base
                    df$delta_rank <- res$delta_rank
                    df$p_value <- res[[alts[[dir]]]]
                    results[[paste0(tab_name, "|mwu|", dir)]] <- .finish_family(df, d, s)
                    mf_cor[[paste0(tab_name, "|mwu|", dir)]] <-
                        .mf_correlation(if (dir == "down") -d$values else d$values, d$gene_mf)
                }
            }
        }
        if ("pr" %in% s$methods) {
            for (dir in directions) {
                v <- if (dir == "down") -d$values else d$values
                ap <- .average_precision(d$membership, v)
                mf_cor[[paste0(tab_name, "|pr|", dir)]] <- .mf_correlation(v, d$gene_mf)
                pr_families[[paste0(tab_name, "|pr|", dir)]] <- list(
                    ap = ap, sizes = d$sizes, n_universe = d$n_universe, base = base,
                    design_key = paste0(tab_name, "|score"))
            }
        }
    }
    if ("fisher" %in% s$methods) {
        ok <- !is.na(gs$pvalue)
        d <- .build_design(gs$gene[ok], gs$pvalue[ok], ann, run$hier, s, paste0(tab_name, " (fisher)"))
        designs[[paste0(tab_name, "|fisher")]] <- d
        gene_data[[paste0(tab_name, "|fisher")]] <- .gene_table(d, tables[[tab_name]], st, fisher = TRUE)
        significant <- d$values <= s$threshold
        .log(tab_name, " (fisher): ", sum(significant), " of ", length(significant), " universe genes ",
             if (identical(st$fisher_column, ".set")) "are in the gene list"
             else paste0("with ", st$fisher_column, " <= ", s$threshold))
        mf_cor[[paste0(tab_name, "|fisher|enriched")]] <- .mf_correlation(significant, d$gene_mf)
        df <- .base_columns(d, run$obo)
        if (sum(significant) == 0 || sum(significant) == length(significant)) {
            if (length(d$term_ids)) .log(tab_name, ": fisher not possible (all genes in one class)")
            df$p_value <- rep(NA_real_, nrow(df))
        } else {
            fr <- .fisher_tests(d$membership, significant)
            df$n_sig_genes <- fr$sig_genes
            df$enrichment_ratio <- fr$enrichment_ratio
            df$odds_ratio <- fr$odds_ratio
            df$p_value <- fr$pval
            df$n_sig_universe <- rep(sum(significant), nrow(df))
        }
        results[[paste0(tab_name, "|fisher|enriched")]] <- .finish_family(df, d, s)
    }
    list(results = results, pr_families = pr_families, designs = designs, mf_cor = mf_cor, gene_data = gene_data)
}
