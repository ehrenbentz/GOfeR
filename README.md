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

```r
library(gofer)

# Differential expression results: a file, a directory of files,
# a DESeqResults object, a data frame, or a named list of these
res <- enrich_scores("DESeq2_results/", "GO_annotations.tsv",
                     methods = "mwu", output_dir = "gofer_results")

# Co-expression modules: a kME matrix
res_modules <- enrich_modules("kME_matrix.tsv", "GO_annotations.tsv",
                              output_dir = "gofer_modules")

# Fisher's exact test from module membership alone (gene ID, module)
res_fisher <- enrich_modules(annotations = "GO_annotations.tsv",
                             modules = "module_membership.tsv",
                             module_methods = "fisher")

# A gene list against a background
res_list <- enrich_genes(my_genes, "GO_annotations.tsv",
                         background = all_expressed_genes)

res
results(res, "DESeq2_results", "mwu", "up")
significant_terms(res)
term_genes(res, "DESeq2_results", "mwu", "up")
plot_dots(res, file = "dots.png")
```

Tables, figures, `settings.txt` and `run_log.txt` are written to `output_dir`, with one subfolder per namespace.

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

A copy of the default configuration file is in `system.file("default_config", package = "gofer")`, and an analysis script template is in `system.file("scripts", package = "gofer")`.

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
