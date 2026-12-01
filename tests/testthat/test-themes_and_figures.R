ext <- system.file("example_data", package = "gofer")
ann <- file.path(ext, "example_GO_annotations.tsv")

run <- function(dir, ...) {
    enrich_scores(file.path(ext, "example_DESeq2_results.tsv"), ann, namespace = "BP",
                  cpus = 1, report_fdr = 0.1, output_dir = file.path(tempdir(), dir), ...)
}

test_that("Wang similarity of a small graph matches the definition", {
    ## root <- a <- b (is_a), root <- c (is_a)
    hier <- list(level = c(0, 1, 2, 1),
                 edges = data.frame(child = c(2L, 3L, 4L), parent = c(1L, 2L, 1L), weight = 0.8),
                 ancestors = Matrix::sparseMatrix(i = c(1, 2, 2, 3, 3, 3, 4, 4), j = c(1, 1, 2, 1, 2, 3, 1, 4),
                                                  x = 1, dims = c(4, 4)))
    sim <- gofer:::.wang_similarity(c(2L, 3L, 4L), hier)
    ## S_a = {a 1, root 0.8}; S_b = {b 1, a 0.8, root 0.64}; S_c = {c 1, root 0.8}
    expect_equal(sim[1, 2], ((1 + 0.8) + (0.8 + 0.64)) / (1.8 + 2.44))
    expect_equal(sim[1, 3], (0.8 + 0.8) / (1.8 + 1.8))
    expect_equal(diag(sim), c(1, 1, 1))
})

test_that("information content similarity uses the most informative common ancestor", {
    anc <- Matrix::sparseMatrix(i = c(1, 2, 2, 3, 3, 3, 4, 4), j = c(1, 1, 2, 1, 2, 3, 1, 4), x = 1, dims = c(4, 4))
    ic <- c(0, 1, 2, 1.5)
    sim <- gofer:::.ic_similarity(c(2L, 3L, 4L), list(ancestors = anc), ic, "lin")
    expect_equal(sim[1, 2], 2 * 1 / (1 + 2))
    expect_equal(sim[1, 3], 0)
    rel <- gofer:::.ic_similarity(c(2L, 3L, 4L), list(ancestors = anc), ic, "rel")
    expect_equal(rel[1, 2], 2 * 1 / (1 + 2) * (1 - exp(-1)))
    ## the only common ancestor of a and b at level 1 or deeper is a; none at level 2
    deep <- gofer:::.ic_similarity(c(2L, 3L, 4L), list(ancestors = anc, level = c(0, 1, 2, 1)), ic, "lin", min_level = 2)
    expect_equal(deep[1, 2], 0)
    expect_equal(diag(deep), c(1, 1, 1))
})

test_that("broad terms do not define themes", {
    res <- run("test_theme_level", reduce_methods = "wang,ic", theme_min_level = 4)
    ont <- gofer:::.result_ontology(gofer:::.run(res))
    hier <- ont$hier
    for (key in themes(res)) {
        parts <- strsplit(key, "|", fixed = TRUE)[[1]]
        th <- themes(res, parts)
        mem <- theme_members(res, parts)
        expect_true(all(th$named_by %in% c("common_ancestor", "medoid")))
        expect_true(all(th$theme_term_level[th$named_by == "common_ancestor"] >= 4))
        expect_true(all(th$theme_term_id[th$named_by == "medoid"] == th$medoid_id[th$named_by == "medoid"]))
        ## every pair of members shares an ancestor at level 4 or deeper
        for (id in th$theme_id[th$n_terms > 1]) {
            a <- hier$ancestors[match(mem$term_id[mem$theme_id == id], ont$obo$current), hier$level >= 4, drop = FALSE]
            expect_true(all(as.matrix(Matrix::tcrossprod(a)) > 0))
        }
    }
    expect_equal(settings(res)$theme_min_level, 4L)
    expect_equal(settings(run("test_theme_level_default"))$theme_min_level, 3L)
    expect_equal(settings(run("test_theme_level_min", min_level = 5))$theme_min_level, 5L)
    all <- all_themes(res, "ic")
    expect_true(all(c("table", "method", "direction", "reduction", "theme_name") %in% names(all)))
    expect_equal(nrow(all), sum(vapply(themes(res)[grepl("ic$", themes(res))],
                                       function(k) nrow(themes(res, strsplit(k, "|", fixed = TRUE)[[1]])), numeric(1))))
})

test_that("term reduction assigns every significant term and writes tables", {
    res <- run("test_reduce", reduce_methods = "wang,ic,slim")
    down <- results(res, "example_DESeq2_results", "mwu", "down")
    sig <- down$term_id[down$fdr <= 0.1]
    expect_gt(length(sig), 3)
    for (m in c("wang", "ic")) {
        mem <- theme_members(res, "example_DESeq2_results", "mwu", "down", m)
        th  <- themes(res, "example_DESeq2_results", "mwu", "down", m)
        expect_setequal(mem$term_id, sig)
        expect_false(anyDuplicated(mem$term_id) > 0)
        expect_equal(sum(th$n_terms), length(sig))
        expect_true(all(mem$similarity_to_medoid >= 0.4 - 1e-12))
    }
    expect_setequal(unique(theme_members(res, "example_DESeq2_results", "mwu", "down", "slim")$term_id), sig)
    expect_true(file.exists(file.path(tempdir(), "test_reduce", "BP", "THEMES", "WANG",
                                      "example_DESeq2_results_mwu_down_BP_wang_themes.tsv")))
    one <- reduce_terms(res, "wang", similarity_threshold = 0.99)
    expect_gte(nrow(themes(one, "example_DESeq2_results", "mwu", "down", "wang")),
               nrow(themes(res, "example_DESeq2_results", "mwu", "down", "wang")))
    expect_error(reduce_terms(res, "slim", slim_subset = "nope"), "Subsets in the file")
})

test_that("figures are written", {
    res <- run("test_plots", plots = "dots,dendrogram", plot_dpi = 72)
    fig <- file.path(tempdir(), "test_plots", "BP", "FIGURES")
    expect_true(file.exists(file.path(fig, "DOTS", "example_DESeq2_results_BP_dots.png")))
    expect_true(file.exists(file.path(fig, "DENDROGRAM", "example_DESeq2_results_mwu_BP_dendrogram.png")))
    skip_if_not_installed("Rgraphviz")
    f <- file.path(tempdir(), "graph.png")
    plot_go_graph(res, "example_DESeq2_results", "mwu", file = f, dpi = 72, top_terms = 3)
    expect_gt(file.size(f), 1000)
    plot_go_graph(res, "example_DESeq2_results", "mwu", file = f, dpi = 72, title = FALSE)
    plot_go_graph(res, "example_DESeq2_results", "mwu", file = f, dpi = 72, title = "My title")
    expect_equal(gofer:::.auto_title("BP", results(res), "Top terms", 0.1),
                 "Top terms: example_DESeq2_results, mwu (GO BP, FDR <= 0.1)")
    expect_null(gofer:::.resolve_title(FALSE, "x"))
    expect_equal(gofer:::.resolve_title(NULL, "x"), "x")
    expect_error(plot_dots(res, "nope"), "No result table matches")
})

test_that("colour options are checked and used", {
    expect_error(run("test_bad_colour", color_up = "notacolour"), "is not a colour")
    expect_error(run("test_bad_palette", dots_colors = "notapalette"), "dots_colors")
    res <- run("test_colours", plots = "dots", plot_dpi = 72, color_up = "darkorange", dots_colors = "white,black")
    cols <- gofer:::.plot_colours(settings(res))
    expect_equal(unname(cols$direction["up"]), "darkorange")
    expect_equal(cols$dots, c("white", "black"))
    f <- file.path(tempdir(), "dend_col.png")
    plot_dendrogram(res, "example_DESeq2_results", "mwu", file = f, dpi = 72, colors = list(color_down = "#00FF00"))
    expect_true(file.exists(f))
})

test_that("theme figures are written", {
    res <- run("test_theme_plots", reduce_methods = "ic,slim", plots = "theme_dots", plot_dpi = 72)
    fig <- file.path(tempdir(), "test_theme_plots", "BP", "FIGURES", "THEME_DOTS")
    expect_true(file.exists(file.path(fig, "example_DESeq2_results_BP_ic_theme_dots.png")))
    expect_true(file.exists(file.path(fig, "example_DESeq2_results_BP_slim_theme_dots.png")))
    rows <- gofer:::.theme_rows(gofer:::.run(res), results(res)[1:2], "ic")
    expect_true(all(rows$n_terms >= 1))
    expect_error(plot_theme_dots(res, "example_DESeq2_results", method = "wang"), "No themes from method")
    skip_if_not_installed("Rgraphviz")
    f <- file.path(tempdir(), "theme_graph.png")
    plot_theme_graph(res, "example_DESeq2_results", "mwu", method = "slim", file = f, dpi = 72)
    expect_gt(file.size(f), 1000)
})
