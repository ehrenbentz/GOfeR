ext <- system.file("example_data", package = "gofer")
ann <- file.path(ext, "example_GO_annotations.tsv")
de_file <- file.path(ext, "example_DESeq2_results.tsv")
info_file <- file.path(ext, "example_gene_info.tsv")
gmt_file <- file.path(ext, "example_gene_sets.gmt")
kme_file <- file.path(ext, "example_kME_matrix.tsv")
de <- gofer:::.read_score_file(de_file)
out <- function(dir) file.path(tempdir(), dir)

test_that("gene information is added to the gene tables", {
    res <- enrich_scores(de_file, ann, namespace = "BP", cpus = 1, reduce_methods = NULL, plots = NULL,
                         gene_info = info_file, output_dir = out("test_gene_info"))
    tg <- term_genes(res, "example_DESeq2_results", "mwu", "up")
    info <- read.delim(info_file)
    expect_equal(names(tg)[4:6], c("gene", "symbol", "description"))
    expect_equal(tg$symbol, info$symbol[match(tg$gene, info$gene_id)])
    written <- read.delim(file.path(out("test_gene_info"), "BP", "GENE_TABLES",
                                    "example_DESeq2_results_mwu_up_BP_term_genes.tsv"))
    expect_true(all(c("symbol", "description") %in% names(written)))
    ## a data frame gives the same table; genes without information get NA
    res2 <- enrich_scores(de_file, ann, namespace = "BP", cpus = 1, reduce_methods = NULL, plots = NULL,
                          gene_info = info[1:1000, ], output_dir = out("test_gene_info2"))
    tg2 <- term_genes(res2, "example_DESeq2_results", "mwu", "up")
    expect_equal(tg2$gene, tg$gene)
    expect_true(anyNA(tg2$symbol))
    expect_error(enrich_scores(de_file, ann, gene_info = "no_such_file.tsv", output_dir = out("test_gene_info3")),
                 "does not exist")
    expect_error(enrich_scores(de_file, ann, gene_info = info[, 1, drop = FALSE], output_dir = out("test_gene_info4")),
                 "only one column")
})

test_that("gene sets are read from GMT files, two-column tables and lists", {
    gmt <- gofer:::.read_gene_sets(gmt_file)
    expect_equal(ncol(gmt$G), 20)
    lines <- strsplit(readLines(gmt_file), "\t")
    first <- lines[[1]][-(1:2)]
    expect_setequal(gmt$genes[gmt$G[, lines[[1]][1]] > 0], first)
    as_list <- stats::setNames(lapply(lines, function(f) f[-(1:2)]), vapply(lines, `[`, "", 1))
    expect_equal(gofer:::.read_gene_sets(as_list)$G, gmt$G)
    long <- data.frame(set = rep(names(as_list), lengths(as_list)), gene = unlist(as_list))
    expect_equal(gofer:::.read_gene_sets(long)$G, gmt$G)
    two_col <- tempfile(fileext = ".tsv")
    write.table(long, two_col, sep = "\t", quote = FALSE, row.names = FALSE)
    expect_equal(gofer:::.read_gene_sets(two_col)$G, gmt$G)
    expect_error(gofer:::.read_gene_sets(list(c("a", "b"))), "needs a name")
    expect_error(gofer:::.read_gene_sets(list(a = "x", a = "y")), "unique")
})

test_that("gene sets are tested like GO terms on all genes of the table", {
    res <- enrich_scores(de_file, ann, namespace = "BP", cpus = 1, methods = "mwu,fisher", fisher_column = "pvalue",
                         plots = "dots,ranks", gene_sets = gmt_file, output_dir = out("test_sets"))
    expect_equal(names(res@runs), c("BP", "SETS"))
    r <- results(res, "example_DESeq2_results", "mwu", "up", namespace = "SETS")
    expect_equal(nrow(r), 20)
    expect_true(all(r$n_universe == nrow(de)))
    expect_equal(r$term_id[1], "EXAMPLE_CELL_CYCLE")
    expect_lt(r$fdr[1], 1e-6)
    ## the p-value is that of a Mann-Whitney U test of the set against all other genes
    set_genes <- strsplit(readLines(gmt_file)[1], "\t")[[1]][-(1:2)]
    ref <- stats::wilcox.test(de$stat[de$gene %in% set_genes], de$stat[!de$gene %in% set_genes],
                              alternative = "greater", exact = FALSE)$p.value
    expect_equal(r$p_value[1], ref, tolerance = 1e-6)
    f <- results(res, "example_DESeq2_results", "fisher", "enriched", namespace = "SETS")
    row <- f[f$term_id == "EXAMPLE_CELL_CYCLE", ]
    sig <- de$gene[which(de$pvalue <= 0.05)]
    scored <- de$gene[!is.na(de$pvalue)]
    ref <- stats::fisher.test(table(factor(scored %in% set_genes, c(TRUE, FALSE)), factor(scored %in% sig, c(TRUE, FALSE))),
                              alternative = "greater")$p.value
    expect_equal(row$p_value, ref, tolerance = 1e-8)
    expect_true(file.exists(file.path(out("test_sets"), "SETS", "FIGURES", "RANKS",
                                      "example_DESeq2_results_mwu_up_SETS_ranks.png")))
    expect_true(file.exists(file.path(out("test_sets"), "BP", "FIGURES", "RANKS",
                                      "example_DESeq2_results_mwu_up_BP_ranks.png")))
    expect_false(dir.exists(file.path(out("test_sets"), "SETS", "THEMES")))
    expect_error(plot_go_graph(res, "example_DESeq2_results", "mwu", namespace = "SETS"), "no hierarchy")
    ## themes of the GO namespaces are kept by reduce_terms
    reduced <- reduce_terms(res, "ic")
    expect_null(reduced@runs$SETS@info$themes)
    expect_gt(nrow(all_themes(reduced, "ic", namespace = "BP")), 0)
})

test_that("gene sets run without GO annotations, also for modules", {
    res <- enrich_scores(de_file, gene_sets = gmt_file, cpus = 1, output_dir = out("test_sets_only"))
    expect_equal(names(res@runs), "SETS")
    expect_equal(results(res, "example_DESeq2_results", "mwu", "up")$term_id[1], "EXAMPLE_CELL_CYCLE")
    expect_true(any(grepl("GO file: not used", readLines(file.path(out("test_sets_only"), "settings.txt")))))
    mod <- enrich_modules(kme_file, gene_sets = gmt_file, cpus = 1, output_dir = out("test_sets_modules"))
    expect_equal(results(mod, "example_kME_matrix", "blue", "signed_kme_mwu")$term_id[1], "EXAMPLE_IMMUNE")
    expect_error(enrich_scores(de_file, output_dir = out("test_nothing")), "Nothing to test")
    expect_error(enrich_scores(de_file, gene_sets = list(a = paste0("x", 1:10), b = paste0("y", 1:10)), cpus = 1,
                               output_dir = out("test_sets_ids")), "None of the genes of the gene sets")
})

test_that("rank plots are drawn for ranking tests only", {
    res <- enrich_scores(de_file, ann, namespace = "BP", cpus = 1, methods = "mwu,fisher", reduce_methods = NULL,
                         plots = NULL, output_dir = out("test_ranks"))
    f <- file.path(out("test_ranks"), "ranks.png")
    p <- plot_term_ranks(res, "example_DESeq2_results", "mwu", "up", top_terms = 3, file = f)
    expect_s3_class(p, "ggplot")
    expect_true(file.exists(f))
    expect_s3_class(plot_term_ranks(res, "example_DESeq2_results", "mwu", "down", terms = "synapse assembly",
                                    file = file.path(out("test_ranks"), "one.png")), "ggplot")
    expect_error(plot_term_ranks(res, "example_DESeq2_results", "fisher", "enriched"), "does not rank genes")
    ## ranks follow the direction of the test
    up <- term_genes(res, "example_DESeq2_results", "mwu", "up")
    expect_equal(up$rank, rank(-de$stat[de$gene %in% gofer:::.annotation_pairs(ann)$gene],
                               ties.method = "min")[match(up$gene, de$gene[de$gene %in% gofer:::.annotation_pairs(ann)$gene])])
})

test_that("gene lists are tested against a background", {
    kme <- read.delim(kme_file)
    blue <- kme$gene_id[kme$module_color == "blue"]
    res <- enrich_genes(list(blue = blue), ann, background = kme$gene_id, namespace = "BP", cpus = 1,
                        reduce_methods = NULL, plots = NULL, output_dir = out("test_gene_list"))
    r <- results(res, "blue", "fisher", "enriched")
    annotated <- intersect(kme$gene_id, gofer:::.annotation_pairs(ann)$gene)
    expect_equal(r$n_universe[1], length(annotated))
    expect_equal(r$n_sig_universe[1], length(intersect(blue, annotated)))
    cg <- category_genes(res)
    term <- strsplit(cg$genes[cg$term_id == r$term_id[1]][1], ";")[[1]]
    ref <- stats::fisher.test(table(factor(annotated %in% term, c(TRUE, FALSE)), factor(annotated %in% blue, c(TRUE, FALSE))),
                              alternative = "greater")$p.value
    expect_equal(r$p_value[1], ref, tolerance = 1e-8)
    ## the same result as the module test with fisher
    mod <- enrich_modules(kme_file, ann, namespace = "BP", cpus = 1, module_methods = "fisher", reduce_methods = NULL,
                          plots = NULL, output_dir = out("test_gene_list_mod"))
    m <- results(mod, "example_kME_matrix", "blue", "fisher")
    expect_equal(r$p_value, m$p_value[match(r$term_id, m$term_id)])
    ## a smaller background changes the universe; genes outside it are dropped with a warning
    expect_warning(small <- enrich_genes(blue, ann, background = kme$gene_id[1:1500], namespace = "BP", cpus = 1,
                                         reduce_methods = NULL, plots = NULL, output_dir = out("test_gene_list2")),
                   "not in the background")
    expect_lt(results(small, "gene_list", "fisher", "enriched")$n_universe[1], r$n_universe[1])
    ids <- tempfile()
    writeLines(blue, ids)
    from_file <- enrich_genes(ids, ann, background = kme$gene_id, namespace = "BP", cpus = 1, reduce_methods = NULL,
                              plots = NULL, output_dir = out("test_gene_list3"))
    expect_equal(results(from_file, "gene_list", "fisher", "enriched")$p_value, r$p_value)
    expect_error(enrich_genes(c("a", "b"), ann, background = kme$gene_id, output_dir = out("test_gene_list4")),
                 "None of the genes")
})
