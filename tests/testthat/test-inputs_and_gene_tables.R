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
    expect_equal(names(tg)[4:7], c("gene", "module_member", "kME", "rank"))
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
    expect_error(mod(renamed, "test_err_kme", module_methods = "fisher"), "option module_column")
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

test_that("kME matrices are read with any header style and without a module column", {
    kme <- read.delim(file.path(ext, "example_kME_matrix.tsv"))
    mod <- function(k, dir, ...) enrich_modules(k, ann, namespace = "BP", cpus = 1, reduce_methods = NULL, plots = NULL,
                                                output_dir = file.path(tempdir(), dir), ...)
    ref <- mod(kme, "test_kme_ref", module_methods = "signed_kme_mwu,fisher")
    ref_p <- results(ref, "modules", "blue", "signed_kme_mwu")$p_value
    for (style in c("kME_", "kME.", "kME-", "KME_", "")) {
        styled <- kme
        names(styled) <- sub("^kME", style, names(styled))
        res <- mod(styled, paste0("test_kme_style_", match(style, c("kME_", "kME.", "kME-", "KME_", ""))),
                   module_methods = "signed_kme_mwu,fisher")
        expect_equal(names(res@runs$BP@results), names(ref@runs$BP@results))
        expect_equal(results(res, "modules", "blue", "signed_kme_mwu")$p_value, ref_p)
        expect_equal(results(res, "modules", "blue", "fisher")$p_value, results(ref, "modules", "blue", "fisher")$p_value)
    }
    ## without the module column: kME tests run, fisher does not
    bare <- kme[, names(kme) != "module_color"]
    res <- mod(bare, "test_kme_no_module")
    expect_equal(results(res, "modules", "blue", "signed_kme_mwu")$p_value, ref_p)
    expect_true(all(is.na(summary(res)$module_members)))
    tg <- term_genes(res, "modules", "blue", "signed_kme_mwu")
    expect_false("module_member" %in% names(tg))
    expect_gt(nrow(tg), 0)
    expect_error(mod(bare, "test_kme_no_module2", module_methods = "fisher"), "fisher needs the module of each gene")
    ## the output of signedKME: genes in the row names, also when written with write.table
    wgcna <- data.frame(kme[, startsWith(names(kme), "kME")], row.names = kme$gene_id)
    expect_equal(results(mod(wgcna, "test_kme_rownames"), "modules", "blue", "signed_kme_mwu")$p_value, ref_p)
    f <- file.path(tempdir(), "wgcna_kme.txt")
    write.table(wgcna, f, sep = "\t", quote = FALSE)
    expect_equal(results(mod(f, "test_kme_rownames_file"), "wgcna_kme", "blue", "signed_kme_mwu")$p_value, ref_p)
    csv <- file.path(tempdir(), "kme_matrix.csv")
    write.csv(kme, csv, row.names = FALSE)
    expect_equal(results(mod(csv, "test_kme_csv"), "kme_matrix", "blue", "signed_kme_mwu")$p_value, ref_p)
    ## module names that do not agree
    numbered <- kme
    names(numbered)[3:5] <- c("kME1", "kME2", "kME3")
    expect_error(mod(numbered, "test_kme_numbered"), "module names must agree")
})

test_that("kME and membership are read from one file per module", {
    kme <- read.delim(file.path(ext, "example_kME_matrix.tsv"))
    mods <- c("turquoise", "blue", "brown")
    mod <- function(k, dir, ...) enrich_modules(k, ann, namespace = "BP", cpus = 1, reduce_methods = NULL, plots = NULL,
                                                output_dir = file.path(tempdir(), dir), ...)
    ref <- mod(kme, "test_pm_ref", module_methods = "signed_kme_mwu,fisher")
    ref_mwu <- results(ref, "modules", "blue", "signed_kme_mwu")
    ref_fisher <- results(ref, "modules", "blue", "fisher")

    ## kME: files named by module, without header, genes in another order
    kme_dir <- file.path(tempdir(), "net_a")
    dir.create(kme_dir, showWarnings = FALSE)
    for (m in mods) {
        one <- kme[sample(nrow(kme)), c("gene_id", paste0("kME", m))]
        write.table(one, file.path(kme_dir, paste0("kME_", m, ".tsv")), sep = "\t", quote = FALSE,
                    row.names = FALSE, col.names = FALSE)
    }
    res <- mod(kme_dir, "test_pm_kme")
    expect_setequal(names(res@runs$BP@results), paste0("net_a|", mods, "|signed_kme_mwu"))
    got <- results(res, "net_a", "blue", "signed_kme_mwu")
    expect_equal(got$p_value[match(ref_mwu$term_id, got$term_id)], ref_mwu$p_value)
    ## headers with the module name win over the file names
    hdr_dir <- file.path(tempdir(), "net_b")
    dir.create(hdr_dir, showWarnings = FALSE)
    for (i in seq_along(mods))
        write.csv(kme[, c("gene_id", paste0("kME", mods[i]))], file.path(hdr_dir, paste0("file", i, ".csv")), row.names = FALSE)
    expect_equal(names(mod(hdr_dir, "test_pm_hdr")@runs$BP@results), paste0("net_b|", mods, "|signed_kme_mwu"))
    ## one file of one module
    single <- mod(file.path(kme_dir, "kME_blue.tsv"), "test_pm_single")
    expect_equal(names(single@runs$BP@results), "kME_blue|blue|signed_kme_mwu")
    ## files with the module members only are refused
    part_dir <- file.path(tempdir(), "net_c")
    dir.create(part_dir, showWarnings = FALSE)
    for (m in mods)
        write.table(kme[kme$module_color == m, c("gene_id", paste0("kME", m))], file.path(part_dir, paste0(m, ".tsv")),
                    sep = "\t", quote = FALSE, row.names = FALSE)
    expect_error(mod(part_dir, "test_pm_part"), "must hold the kME of all genes")

    ## membership: one table, with and without header
    table_file <- file.path(tempdir(), "membership.tsv")
    write.table(kme[, c("gene_id", "module_color")], table_file, sep = "\t", quote = FALSE, row.names = FALSE)
    res <- mod(kme_dir, "test_pm_mem", modules = table_file, module_methods = "signed_kme_mwu,fisher")
    got <- results(res, "net_a", "blue", "fisher")
    expect_equal(got$p_value[match(ref_fisher$term_id, got$term_id)], ref_fisher$p_value)
    expect_equal(summary(res)$module_members, summary(ref)$module_members[match(summary(res)$module, summary(ref)$module)])
    write.table(kme[, c("gene_id", "module_color")], table_file, sep = "\t", quote = FALSE, row.names = FALSE,
                col.names = FALSE)
    only <- enrich_modules(annotations = ann, modules = table_file, module_methods = "fisher", namespace = "BP",
                           cpus = 1, reduce_methods = NULL, plots = NULL, output_dir = file.path(tempdir(), "test_pm_only"))
    got <- results(only, "membership", "blue", "fisher")
    expect_equal(got$p_value[match(ref_fisher$term_id, got$term_id)], ref_fisher$p_value)
    tg <- term_genes(only, "membership", "blue", "fisher")
    expect_true("module_member" %in% names(tg) && !"kME" %in% names(tg))
    expect_error(enrich_modules(annotations = ann, modules = table_file, namespace = "BP",
                                output_dir = file.path(tempdir(), "test_pm_only2")), "needs kME values")

    ## membership: one 0/1 file per module; a gene can be in two modules
    mem_dir <- file.path(tempdir(), "members")
    dir.create(mem_dir, showWarnings = FALSE)
    for (m in mods)
        write.table(data.frame(gene = kme$gene_id, member = as.integer(kme$module_color == m)),
                    file.path(mem_dir, paste0(m, ".txt")), sep = "\t", quote = FALSE, row.names = FALSE)
    res <- enrich_modules(annotations = ann, modules = mem_dir, module_methods = "fisher", namespace = "BP",
                          cpus = 1, reduce_methods = NULL, plots = NULL, output_dir = file.path(tempdir(), "test_pm_01"))
    got <- results(res, "members", "blue", "fisher")
    expect_equal(got$p_value[match(ref_fisher$term_id, got$term_id)], ref_fisher$p_value)
    both <- kme$module_color == "blue" | seq_len(nrow(kme)) <= 20
    write.table(data.frame(gene = kme$gene_id, member = as.integer(both)), file.path(mem_dir, "blue.txt"),
                sep = "\t", quote = FALSE, row.names = FALSE)
    res <- mod(kme_dir, "test_pm_overlap", modules = mem_dir, module_methods = "fisher")
    s <- summary(res)
    expect_equal(s$module_members[s$module == "blue"], sum(both[kme$gene_id %in% gofer:::.annotation_pairs(ann)$gene]))
    ## module names of the two inputs must agree
    file.rename(file.path(mem_dir, mods, fsep = "/") |> paste0(".txt"), file.path(mem_dir, paste0("set", 1:3, ".txt")))
    expect_error(mod(kme_dir, "test_pm_names", modules = mem_dir, module_methods = "fisher"), "module names must agree")
})

test_that("options of the other kind of run are refused", {
    expect_error(enrich_modules(file.path(ext, "example_kME_matrix.tsv"), ann, methods = "pr",
                                output_dir = file.path(tempdir(), "test_mode1")),
                 "module_methods = \"signed_kme_pr\"")
    expect_error(enrich_scores(file.path(ext, "example_DESeq2_results.tsv"), ann, module_methods = "fisher",
                               output_dir = file.path(tempdir(), "test_mode2")),
                 "apply to enrich_modules")
})

test_that("runs on several workers give the results of a serial run", {
    de <- gofer:::.read_score_file(file.path(ext, "example_DESeq2_results.tsv"))
    rev <- de
    rev$stat <- rev(rev$stat)
    sc <- function(dir, ...) enrich_scores(list(a = de, b = rev), ann, namespace = "BP", methods = "mwu,fisher",
                                           plots = "dots,ranks", output_dir = file.path(tempdir(), dir), ...)
    one <- sc("test_par_1", cpus = 1)
    two <- sc("test_par_2", cpus = 2)
    expect_equal(two@runs$BP@results, one@runs$BP@results)
    expect_equal(two@runs$BP@info$themes, one@runs$BP@info$themes)
    files <- function(dir) sort(list.files(file.path(tempdir(), dir), recursive = TRUE))
    expect_equal(files("test_par_2"), files("test_par_1"))
    md <- function(dir) summary(m1 <- enrich_modules(file.path(ext, "example_kME_matrix.tsv"), ann, namespace = "BP",
                                                     module_methods = "fisher,signed_kme_mwu", plots = NULL,
                                                     output_dir = file.path(tempdir(), dir),
                                                     cpus = if (dir == "test_par_m1") 1 else 2))
    expect_equal(md("test_par_m2"), md("test_par_m1"))
    expect_true(any(grepl("Workers: 2", readLines(file.path(tempdir(), "test_par_2", "run_log.txt")))))
})
