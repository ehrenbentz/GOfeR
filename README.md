# GOfeR: Gene Ontology Functional Enrichment in R

GOfeR tests Gene Ontology terms for enrichment in differential expression results and in co-expression modules (WGCNA kME matrices). It works with any organism for which you have gene-to-GO annotations.

- **Tests:** Mann-Whitney U on ranked genes (`mwu`), Fisher's exact test on significant genes or gene lists (`fisher`), and average precision with a resampled null (`pr`).
- **Namespaces:** BP, MF and CC are each tested separately. The current `go.obo` is downloaded automatically.
- **Themes:** significant terms are grouped into themes by semantic similarity (`ic`, `wang`) or GO slim mapping (`slim`).
- **Gene tables:** the genes behind each significant term, with optional gene symbols and descriptions.
- **Gene sets:** user-defined gene sets, for example MSigDB Hallmark or Reactome GMT files, are tested like GO terms.
- **Figures:** dot plots, theme dot plots, term dendrograms, GO graphs and gene rank plots, written as PNG files.

Status: in development (0.99.0), tested on Linux.

## Installation

```r
install.packages("BiocManager")
BiocManager::install("ehrenbentz/GOfeR", dependencies = TRUE, build_vignettes = TRUE)
```

`dependencies = TRUE` also installs the optional packages (knitr, rmarkdown, Rgraphviz), and `build_vignettes = TRUE` builds the vignettes. Building takes a few minutes.

GOfeR contains C++ code, so a compiler is required: Rtools on Windows, or the Xcode command line tools on macOS (`xcode-select --install`).
## Quick start

### Differential expression results

```r
library(gofer)

res <- enrich_scores(
  "DESeq2_results/",                # a file, a directory of files, a DESeqResults object or a data frame
  "GO_annotations.tsv",             # gene ID <TAB> GO IDs separated by semicolons
  output_dir      = "gofer_results",
  methods         = "mwu",              # mwu, fisher, pr; several as "mwu,fisher"
  test_direction  = "both",             # both (up and down), up, down, enriched
  threshold       = 0.05,               # fisher: genes with adjusted p-value <= threshold are significant
  namespace       = "BP,MF,CC",         # GO namespaces tested
  plots           = "dots,theme_dots",  # dots, theme_dots, dendrogram, graph, theme_graph, ranks; NULL for none
  plot_namespaces = "BP",               # namespaces with figures
  reduce_methods  = "ic",               # ic, wang, slim; NULL for none
  report_fdr      = 0.05,               # FDR cutoff for significant terms
  min_genes       = 5,                  # smallest GO term tested
  min_level       = NULL,               # lowest GO level tested; NULL for all
  cpus            = 4                   # worker processes; NULL for all cores
)
```

### Co-expression modules

```r
res <- enrich_modules(
  "kME_matrix.tsv",                 # a kME matrix, or a directory of per-module kME files
  "GO_annotations.tsv",
  output_dir      = "gofer_modules",
  module_methods  = "signed_kme_mwu",   # fisher, signed_kme_mwu, signed_kme_pr, unsigned_kme_mwu, unsigned_kme_pr
  namespace       = "BP,MF,CC",
  plots           = "dots,theme_dots",
  plot_namespaces = "BP",
  reduce_methods  = "ic",
  report_fdr      = 0.05,
  min_genes       = 5,
  min_level       = NULL,
  exclude_modules = "grey",             # modules not tested
  cpus            = 4
)

# Fisher's exact test from module membership alone (gene ID <TAB> module)
res_fisher <- enrich_modules(annotations = "GO_annotations.tsv",
                             modules = "module_membership.tsv",
                             module_methods = "fisher")
```

### Gene lists

```r
res_list <- enrich_genes(my_genes, "GO_annotations.tsv",
                         background = all_expressed_genes)
```

### Results

```r
res
summary(res)
significant_terms(res)
results(res, "DESeq2_results", "mwu", "up")
term_genes(res, "DESeq2_results", "mwu", "up")
plot_dots(res, file = "dots.png")
```

Tables, figures, `settings.txt` and `run_log.txt` are written to `output_dir`, with one subfolder per namespace. The values shown are the defaults, except `cpus`. All options: [OPTIONS.md](OPTIONS.md).

## Input files

| Input | Format |
|---|---|
| GO annotations | One gene per line: gene ID, a tab, GO IDs separated by semicolons |
| DE results | DESeq2, edgeR or limma tables are recognized automatically; other tables need column options |
| kME values | A matrix with gene ID and one kME column per module (`kMEblue`, `kME_blue`, `kME.blue`, `kME-blue` or `blue`; the output of `WGCNA::signedKME()` works as it is), or a directory with one file per module (gene ID, kME). Every file holds all genes |
| Module membership (`modules`, needed for `fisher` only) | A column `module_color` in the kME matrix, a file with gene ID and module, or a directory with one file per module (gene ID, 1 or 0) |
| Gene information (optional, `gene_info`) | Gene ID in the first column, then any columns such as symbol and description |
| Gene sets (optional, `gene_sets`) | GMT file, or two columns: set and gene |

Example files are in `system.file("example_data", package = "gofer")`.

## Options

Options are given as function arguments or in a configuration file:

```r
write_config("gofer_config.txt")   # every option with its default and description
res <- enrich_scores(scores, annotations, config = "gofer_config.txt")
```

**[Full list of options](OPTIONS.md)** with defaults and descriptions.

A copy of the default configuration file is in `system.file("default_config", package = "gofer")` ([view on GitHub](inst/default_config/gofer_config.txt)), and an analysis script template is in `system.file("scripts", package = "gofer")` ([view on GitHub](inst/scripts/analysis_template.R)).

## Documentation

Each method has a standalone vignette with a complete analysis:

```r
browseVignettes("gofer")
```

| Vignette | Content |
|---|---|
| `DE_results_MWU` | MWU on differential expression results |
| `DE_results_Fisher` | Fisher's exact test on differentially expressed genes and gene lists |
| `DE_results_PR` | Precision-recall on differential expression results |
| `modules_MWU` | MWU on module kME |
| `modules_Fisher` | Fisher's exact test on module membership |
| `modules_PR` | Precision-recall on module kME |

## License

GPL-3
