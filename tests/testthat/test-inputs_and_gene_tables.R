ext <- system.file("example_data", package = "gofer")
ann <- file.path(ext, "example_GO_annotations.tsv")
deseq2 <- gofer:::.read_score_file(file.path(ext, "example_DESeq2_results.tsv"))

run <- function(tab, dir, ...) {
    enrich_scores(tab, ann, namespace = "BP", cpus = 1, reduce_methods = NULL, plots = NULL,
                  output_dir = file.path(tempdir(), dir), ...)
}

test_that("limma and edgeR tables are recognized and give the DESeq2 results", {
    limma <- data.frame(gene = deseq2$gene, logFC = deseq2$log2FoldChange, AveExpr = log2(deseq2$baseMean),
                        t = deseq2$stat, P.Value = deseq2$pvalue, adj.P.Val = p.adjust(deseq2$pvalue, "BH"))
    edger <- data.frame(gene = deseq2$gene, logFC = deseq2$log2FoldChange, logCPM = log2(deseq2$baseMean),
                        LR = deseq2$stat^2, PValue = deseq2$pvalue, FDR = p.adjust(deseq2$pvalue, "BH"))
    expect_equal(gofer:::.detect_format(deseq2), "deseq2")
    expect_equal(gofer:::.detect_format(limma), "limma")
    expect_equal(gofer:::.detect_format(edger), "edger")
    ref <- results(run(deseq2, "test_fmt_deseq2", methods = "mwu,fisher", fisher_column = "pvalue"), "scores", "mwu", "up")
    lim <- run(limma, "test_fmt_limma", methods = "mwu,fisher")
    expect_equal(results(lim, "scores", "mwu", "up")$p_value, ref$p_value)
    expect_equal(results(lim, "scores", "fisher", "enriched")$n_sig_universe[1],
                 sum(limma$adj.P.Val[limma$gene %in% gofer:::.annotation_pairs(ann)$gene] <= 0.05))
    edg <- run(edger, "test_fmt_edger", methods = "mwu,fisher")
    e <- results(edg, "scores", "mwu", "up")
    expect_gt(cor(log(e$p_value[match(ref$term_id, e$term_id)]), log(ref$p_value)), 0.999)
    expect_true(any(grepl("table format edgeR; genes ranked by -log10\\(PValue\\) with the sign of logFC",
                          readLines(file.path(tempdir(), "test_fmt_edger", "run_log.txt")))))
    ## a column option overrides the format
    forced <- run(deseq2, "test_fmt_forced", methods = "mwu", score_type = "signed_pvalue")
    expect_equal(nrow(results(forced, "scores", "mwu", "up")), nrow(ref))
})

test_that("tables of unknown format need column options", {
    custom <- data.frame(id = deseq2$gene, effect = deseq2$log2FoldChange, z = deseq2$stat, p = deseq2$pvalue)
    expect_error(run(custom, "test_fmt_custom"), "not recognized as DESeq2, edgeR or limma")
    res <- run(custom, "test_fmt_custom2", wald_column = "z")
    expect_gt(nrow(results(res, "scores", "mwu", "up")), 0)
    raw <- run(custom, "test_fmt_custom3", score_type = "raw", score_column = "effect")
    expect_gt(nrow(results(raw, "scores", "mwu", "up")), 0)
    ## an unsigned statistic (likelihood ratio test) is replaced by the signed p-value
    lrt <- deseq2
    lrt$stat <- lrt$stat^2
    expect_true(any(grepl("with the sign of log2FoldChange",
                          capture.output(invisible(run(lrt, "test_fmt_lrt")), type = "message"))))
})

test_that("gene tables give the genes of significant terms with their rank", {
    res <- enrich_scores(deseq2, ann, namespace = "BP", cpus = 1, methods = "mwu,fisher", plots = NULL,
                         output_dir = file.path(tempdir(), "test_gene_tables"))
    up <- results(res, "scores", "mwu", "up")
    tg <- term_genes(res, "scores", "mwu", "up")
    expect_setequal(unique(tg$term_id), up$term_id[up$fdr <= 0.05])
    top <- up$term_id[1]
    one <- term_genes(res, "scores", "mwu", "up", terms = top)
    expect_equal(nrow(one), up$n_genes[1])
    expect_false(is.unsorted(one$rank))
    universe <- deseq2$gene %in% gofer:::.annotation_pairs(ann)$gene & !is.na(deseq2$stat)
    expect_equal(one$rank, unname(rank(-deseq2$stat[universe], ties.method = "min")[match(one$gene, deseq2$gene[universe])]))
    expect_equal(one$stat, deseq2$stat[match(one$gene, deseq2$gene)])
    down <- term_genes(res, "scores", "mwu", "down", terms = top)
    expect_equal(down$rank + one$rank[match(down$gene, one$gene)], rep(sum(universe) + 1, nrow(down)))
    expect_equal(term_genes(res, "scores", "mwu", "up", terms = up$term_name[1]), one)
    fi <- term_genes(res, "scores", "fisher", "enriched")
    f <- results(res, "scores", "fisher", "enriched")
    expect_equal(sum(fi$significant[fi$term_id == f$term_id[1]]), f$n_sig_genes[1])
    expect_error(term_genes(res, "scores", "mwu", "up", terms = setdiff(up$term_id, category_genes(res)$term_id)[1]),
                 "significant at report_fdr")
    expect_error(term_genes(res, "scores", "mwu"), "name of one result table")
    files <- list.files(file.path(tempdir(), "test_gene_tables", "BP", "GENE_TABLES"))
    expect_true("scores_mwu_up_BP_term_genes.tsv" %in% files)
})

test_that("module gene tables give kME and membership", {
    kme <- read.delim(file.path(ext, "example_kME_matrix.tsv"))
    res <- enrich_modules(file.path(ext, "example_kME_matrix.tsv"), ann, namespace = "BP", cpus = 1, plots = NULL,
                          output_dir = file.path(tempdir(), "test_gene_tables_modules"))
    tg <- term_genes(res, "example_kME_matrix", "turquoise", "signed_kme_mwu")
    expect_true(all(c("gene", "module_member", "kME", "rank") %in% names(tg)))
    expect_equal(tg$kME, kme$kMEturquoise[match(tg$gene, kme$gene_id)])
    expect_equal(tg$module_member, kme$module_color[match(tg$gene, kme$gene_id)] == "turquoise")
    written <- read.delim(file.path(tempdir(), "test_gene_tables_modules", "BP", "GENE_TABLES",
                                    "example_kME_matrix_turquoise_signed_kme_mwu_BP_term_genes.tsv"))
    expect_true(all(written$module_member))
    expect_equal(nrow(written), sum(tg$module_member))
})

test_that("input problems are reported with their cause", {
    quiet <- function(dir, ...) run(deseq2, dir, ...)
    ## gene IDs that do not match
    other <- deseq2
    other$gene <- toupper(other$gene)
    expect_error(run(other, "test_err_ids"), "differ only in upper and lower case")
    other$gene <- paste0(deseq2$gene, ".1")
    expect_error(run(other, "test_err_ids2"), "version suffix")
    other$gene <- paste0("x", seq_len(nrow(deseq2)))
    expect_error(run(other, "test_err_ids3"), "None of the 2000 gene IDs")
    few <- deseq2
    few$gene[-(1:150)] <- paste0("x", seq_len(nrow(few) - 150))
    expect_warning(run(few, "test_warn_ids"), "Only [0-9]+ of the 2000 gene IDs")
    ## score tables
    expect_error(run(deseq2[0, ], "test_err_empty"), "has no rows")
    numbered <- deseq2
    numbered$gene <- as.character(seq_len(nrow(numbered)))
    expect_error(expect_warning(run(numbered, "test_err_numbered"), "written without its gene IDs"), "None of the")
    expect_warning(run(deseq2[1:60, ], "test_warn_few"), "only 60 genes")
    ## annotations
    swapped <- data.frame(go = "GO:0006260", gene = deseq2$gene)
    expect_error(enrich_scores(deseq2, swapped, cpus = 1, output_dir = file.path(tempdir(), "test_err_ann")),
                 "GO IDs in the first column")
    no_go <- data.frame(gene = deseq2$gene, go = "kinase")
    expect_error(enrich_scores(deseq2, no_go, cpus = 1, output_dir = file.path(tempdir(), "test_err_ann2")),
                 "No GO IDs found")
    ## settings
    expect_error(quiet("test_err_fdr", report_fdr = 5), "report_fdr")
    ## kME matrices
    kme <- read.delim(file.path(ext, "example_kME_matrix.tsv"))
    mod <- function(k, dir, ...) enrich_modules(k, ann, namespace = "BP", cpus = 1, reduce_methods = NULL, plots = NULL,
                                                output_dir = file.path(tempdir(), dir), ...)
    renamed <- kme
    names(renamed)[2] <- "module"
    expect_error(mod(renamed, "test_err_kme"), "option module_column")
    expect_gt(length(results(mod(renamed, "test_ok_kme", module_column = "module"))), 0)
    not_kme <- kme
    not_kme$kMEblue <- not_kme$kMEblue * 10
    expect_error(mod(not_kme, "test_err_kme2"), "outside -1 to 1")
    no_prefix <- kme
    names(no_prefix) <- sub("^kME", "MM.", names(no_prefix))
    expect_error(mod(no_prefix, "test_err_kme3"), "option kme_prefix")
    missing_col <- kme[, names(kme) != "kMEbrown"]
    expect_warning(mod(missing_col, "test_warn_kme"), "no kME column for module\\(s\\) 'brown'")
})
