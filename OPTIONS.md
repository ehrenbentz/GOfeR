# GOfeR options

Every option can be given as a function argument (`enrich_scores(..., methods = "mwu,fisher")`)
or in a configuration file (`config = "gofer_config.txt"`). `write_config()` writes a
configuration file with every option, its default and its description. Lists are given as
comma-separated values; `NULL` means not set.

Precedence: built-in defaults < configuration file < function arguments.

"Used by" names the functions an option applies to; options marked all apply to
`enrich_scores()`, `enrich_modules()` and `enrich_genes()`.

## Basic options

| Option | Default | Used by | Description |
| --- | --- | --- | --- |
| `output_dir` | `gofer_results` | all | Output directory, created inside the working directory unless an absolute path is given |
| `output_prefix` | `NULL` | all | Prefix of result file names. NULL: the name of each score table or kME matrix |
| `namespace` | `BP, MF, CC` | all | GO namespaces tested, comma-separated: BP (biological process), MF (molecular function), CC (cellular component). Each namespace is tested on its own and written to its own subfolder of the output directory. Choices: BP, MF, CC |
| `plot_namespaces` | `BP` | all | Namespaces for which the figures of the option plots are written during the run, comma-separated. The first one is also the namespace shown by results(), themes() and the plot functions when no namespace is given. Choices: BP, MF, CC |
| `gene_info` | `NULL` | all | Optional gene information file (tab- or comma-separated, with a header): gene IDs in the first column and any further columns, for example gene symbol and protein name. These columns are added to the gene tables. NULL: none |
| `gene_sets` | `NULL` | all | Optional user-defined gene sets, tested like GO terms but without a hierarchy and written to the subfolder SETS: a GMT file (set name, description, genes; tab-separated; the format of MSigDB and Reactome downloads) or a file with two tab-separated columns (set, gene). The gene IDs must be those of the score tables or kME matrices. Every gene of a table belongs to the universe of these tests. NULL: none |
| `methods` | `mwu` | `enrich_scores()`, `enrich_genes()` | Tests for score tables, comma-separated: mwu (Mann-Whitney U on ranks), fisher (Fisher's exact test on genes with fisher_column <= threshold), pr (average precision with a resampled null). Choices: mwu, fisher, pr |
| `module_methods` | `signed_kme_mwu` | `enrich_modules()` | Tests for modules, comma-separated: fisher (module membership), signed_kme_mwu, signed_kme_pr, unsigned_kme_mwu, unsigned_kme_pr. Signed kME tests are for signed and signed hybrid networks; unsigned kME (\|kME\|) tests are valid only for unsigned networks, because they rank genes that follow the inverted eigengene together with genes that follow the eigengene. Choices: fisher, signed_kme_mwu, unsigned_kme_mwu, signed_kme_pr, unsigned_kme_pr |
| `test_direction` | `both` | `enrich_scores()`, `enrich_genes()` | mwu and pr direction. both: UP and DOWN, each corrected separately. up / down: one of the two. enriched: one test toward high unsigned scores, regardless of direction. Choices: both, up, down, enriched |
| `de_format` | `auto` | `enrich_scores()`, `enrich_genes()` | Program that produced the score tables: deseq2, edger or limma. It sets the column names for the fold change, the test statistic, the p-value and the adjusted p-value (DESeq2: log2FoldChange, stat, pvalue, padj. edgeR: logFC, PValue, FDR. limma: logFC, t, P.Value, adj.P.Val). auto: recognized from the column names of each table. The column options below override single columns. Choices: auto, deseq2, edger, limma |
| `score_type` | `NULL` | `enrich_scores()`, `enrich_genes()` | Gene score for mwu and pr. NULL: for up and down the signed test statistic (wald) when the table has one, otherwise signed_pvalue (edgeR, DESeq2 likelihood ratio tests); pvalue for enriched. wald: test statistic (signed). signed_pvalue: -log10(p) * sign(log2FC). log2foldchange. pval_signedlog2fc: -log10(p) * log2FC. pvalue: -log10(p), unsigned. raw: score_column as given (signed). Choices: wald, signed_pvalue, log2foldchange, pval_signedlog2fc, pvalue, raw |
| `threshold` | `0.05` | `enrich_scores()`, `enrich_genes()` | fisher: genes with fisher_column <= threshold form the significant set |
| `fisher_column` | `NULL` | `enrich_scores()`, `enrich_genes()` | fisher: column the threshold is applied to. NULL: the adjusted p-value column of de_format (padj, FDR or adj.P.Val); genes without an adjusted p-value (NA, as set by DESeq2 independent filtering) are not part of the Fisher universe. Give the raw p-value column to threshold raw p-values |
| `min_genes` | `5` | all | Smallest GO category tested (number of genes in the universe) |
| `max_genes_fraction` | `0.1` | all | Largest GO category tested, as a fraction of the annotated scored genes. NULL: no limit |
| `cpus` | `NULL` | all | Worker processes. With more than 1, the tests of the score tables or modules, the precision-recall null, gene tables, term reduction and figures run in parallel. NULL: all physical cores |
| `report_fdr` | `0.05` | all | FDR used for the summary table and the module recurrence table (results are not filtered) |
| `reduce_methods` | `ic` | all | Term reduction: group the significant terms of every result table into themes, comma-separated methods. wang: semantic similarity from the GO graph. ic: semantic similarity from the information content of the annotations. slim: GO slim mapping. NULL: no reduction. Choices: wang, ic, slim |
| `plots` | `dots, theme_dots` | all | Figures written to the FIGURES folder of the output directory (PNG), comma-separated: dots (dot plot of the top terms per test), dendrogram (significant terms clustered by shared genes), graph (significant terms in the GO hierarchy; needs the Rgraphviz package), theme_dots (dot plot of the themes from reduce_methods), theme_graph (themes in the GO hierarchy; needs Rgraphviz), ranks (mwu and pr: positions of the genes of the top terms in the ranked gene list). NULL: none. Choices: dots, dendrogram, graph, theme_dots, theme_graph, ranks |

## Advanced options

| Option | Default | Used by | Description |
| --- | --- | --- | --- |
| `pvalue_column` | `NULL` | `enrich_scores()`, `enrich_genes()` | P-value column of the score types pvalue, signed_pvalue and pval_signedlog2fc (mwu and pr). NULL: from de_format |
| `fold_change_column` | `NULL` | `enrich_scores()`, `enrich_genes()` | Fold-change column. NULL: from de_format |
| `wald_column` | `NULL` | `enrich_scores()`, `enrich_genes()` | Signed test statistic column (score_type wald). NULL: from de_format (stat for DESeq2, t for limma, none for edgeR) |
| `score_column` | `NULL` | `enrich_scores()`, `enrich_genes()` | Score column for score_type raw |
| `respect_independent_filtering` | `FALSE` | `enrich_scores()`, `enrich_genes()` | Drop genes with NA in any pvalue or padj column (DESeq2 independent filtering) |
| `two_sided` | `FALSE` | `enrich_scores()`, `enrich_genes()` | mwu: one two-sided test per category instead of one-sided tests |
| `universe` | `annotated` | all | Background genes. annotated: all scored genes with a GO annotation in the namespace. retained: scored genes in at least one tested category. Choices: annotated, retained |
| `propagate_part_of` | `TRUE` | all | Propagate annotations through part_of relationships in addition to is_a |
| `go_file` | `NULL` | all | GO ontology in OBO format. NULL: go.obo in the user cache directory of the package. Downloaded if missing and replaced by the current release when older than 30 days (see retain_go_obo) |
| `retain_go_obo` | `FALSE` | all | TRUE: use an existing go_file whatever its age |
| `min_level` | `NULL` | all | Lowest GO level tested (longest path from the root; root = 0) |
| `max_level` | `NULL` | all | Highest GO level tested |
| `max_genes` | `NULL` | all | Largest GO category tested, as a number of genes. With max_genes_fraction the smaller limit applies |
| `reduce_redundancy` | `FALSE` | all | Merge categories that share most of their genes (complete linkage on 1 - shared / larger) |
| `cluster_cut_height` | `0.25` | all | Dissimilarity at or below which categories are merged (reduce_redundancy TRUE) |
| `pr_resamples` | `100000` | all | Random gene sets per category size for the average-precision null (first stage) |
| `pr_max_resamples` | `1000000` | all | Adaptive resampling: category sizes with an observed value below pr_min_exceedances get ten times as many random sets, repeated up to this number |
| `pr_seed` | `1` | all | Seed of the random gene sets; the same seed gives the same p-values on every system and for any cpus or backend. NULL: a seed drawn from R's random number generator, so set.seed() before the run fixes it; the seed used is written to settings.txt |
| `pr_min_exceedances` | `10` | all | Observed values with fewer random sets at or above them are resampled further (pr_max_resamples); beyond that the p-value comes from the generalized Pareto tail |
| `pr_tail_size` | `250` | all | Number of largest null values per category size used to fit the generalized Pareto tail |
| `similarity_threshold` | `0.4` | all | reduce_methods wang and ic: terms are grouped by complete linkage so that every pair in a theme has at least this similarity (0 to 1) |
| `theme_min_level` | `NULL` | all | reduce_methods wang and ic: lowest GO level of the term that defines a theme. Two terms are grouped only if they share an ancestor at this level or deeper, and a theme is named after the most specific such ancestor shared by all its members (after its medoid when there is none). NULL: min_level, or 3 when min_level is not set |
| `ic_measure` | `rel` | all | reduce_methods ic: rel (Schlicker relevance) or lin (Lin). Choices: rel, lin |
| `slim_subset` | `goslim_generic` | all | reduce_methods slim: GO subset defined in the GO file (subsetdef lines), for example goslim_generic, goslim_pir, goslim_drosophila |
| `ranks_top_terms` | `8` | all | plots ranks: most significant terms shown per result table |
| `dots_top_terms` | `10` | all | plots dots and theme_dots: most significant terms (themes) shown per test (reduced automatically when more than dots_max_terms rows result) |
| `dots_max_terms` | `60` | all | plots dots and theme_dots: largest number of rows in one dot plot |
| `dendrogram_top_terms` | `40` | all | plots dendrogram: largest number of significant terms shown |
| `graph_top_terms` | `10` | all | plots graph and theme_graph: most significant terms (themes) shown with all their ancestors (heavy border); other significant terms among the ancestors are filled as well |
| `graph_edge_labels` | `TRUE` | all | plots graph: print the relation (is_a, part_of) on every edge |
| `graph_term_ids` | `TRUE` | all | plots graph: print the GO ID in every box |
| `color_up` | `#B2182B` | all | Figure colour of UP results (graph fill ramps from white to this colour with significance; dendrogram labels) |
| `color_down` | `#2166AC` | all | Figure colour of DOWN results |
| `color_enriched` | `#D7301F` | all | Figure colour of results without direction (enriched, two-sided, Fisher, modules) |
| `color_is_a` | `#555555` | all | plots graph: colour of is_a edges (solid) |
| `color_part_of` | `#2166AC` | all | plots graph: colour of part_of edges (dashed) |
| `dots_colors` | `viridis` | all | plots dots: colour scale from low to high significance; the name of an R colour palette (see grDevices::hcl.pals(), for example viridis, inferno, Reds) or two or more comma-separated colours (names or #RRGGBB) |
| `plot_dpi` | `600` | all | Resolution of the PNG figures |
| `module_column` | `module_color` | `enrich_modules()` | Column holding the module of each gene, in a kME matrix or in a membership table with more than two columns. Membership is needed for fisher; without it the kME tests report no module members |
| `kme_prefix` | `kME` | `enrich_modules()` | Prefix of the kME columns; the module name follows the prefix, directly or after _ . or - (kMEblue, kME_blue, kME.blue, kME-blue). When no column has the prefix, every column other than the gene and module columns is read as one module named by its header |
| `exclude_modules` | `grey` | `enrich_modules()` | Modules not tested, comma-separated (exact names). NULL: test all |
| `use_cache` | `TRUE` | all | Keep the parsed ontology and propagated annotations in the user cache directory of the package, so later runs with the same files skip parsing |
| `write_gene_tables` | `TRUE` | all | Write, for every result table with significant terms, the genes of each significant term with the values the test used: score and rank (mwu, pr), significance (fisher), or kME of the module members (modules) |
| `write_gene_lists` | `TRUE` | all | Write, for every term significant in a result table, all universe genes annotated to it (term, semicolon-separated genes) |
| `backend` | `auto` | all | Parallel backend. auto: forked workers on Linux and macOS, separate R sessions on Windows. multicore, snow, serial. Choices: auto, multicore, snow, serial |

