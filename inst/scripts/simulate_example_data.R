###
# simulate_example_data.R
#
# Writes the simulated example data in inst/example_data. The data are not from
# any organism: 2,000 made-up genes are annotated to real GO terms of the
# three namespaces, and differential expression results and a kME matrix are
# simulated so that some groups of terms are enriched.
#
#   example_GO_annotations.tsv
#                            gene <TAB> GO terms separated by semicolons
#                            (biological process, molecular function and
#                            cellular component); 100 genes have no annotation
#   example_DESeq2_results.tsv       one comparison in the format of a DESeq2 result
#                            table: cell cycle and DNA genes shifted up,
#                            neuron genes shifted down, and 15 heat stress
#                            and protein folding genes strongly up
#   example_kME_matrix.tsv          a signed kME matrix of three modules: turquoise
#                            (cell cycle and DNA), blue (immune) and brown
#                            (mitochondrial respiration); other genes grey
#   example_gene_info.tsv    gene ID, made-up gene symbol and description
#   example_gene_sets.gmt    user-defined gene sets in GMT format: one set per
#                            group of genes and 15 random sets
###
setwd("/path/to/GOfeR")

# Clear environment, graphics, and console. Collect garbage
{
  rm(list = ls())
  graphics.off()
  cat("\014")
  gc()
}

################################################################################
# Setup
################################################################################
{
  out_dir <- "inst/example_data"
  n_genes <- 2000
  n_unannotated <- 100
  set.seed(20261124)

  # Groups of related GO Biological Process terms
  cell_cycle <- c("GO:0000070",   # mitotic sister chromatid segregation
                  "GO:0006260",   # DNA replication
                  "GO:0006281",   # DNA repair
                  "GO:0007059",   # chromosome segregation
                  "GO:0000281",   # mitotic cytokinesis
                  "GO:0006270",   # DNA replication initiation
                  "GO:0007052",   # mitotic spindle organization
                  "GO:0000724")   # double-strand break repair via homologous recombination
  neuron     <- c("GO:0007411",   # axon guidance
                  "GO:0007416",   # synapse assembly
                  "GO:0016358",   # dendrite development
                  "GO:0007269",   # neurotransmitter secretion
                  "GO:0048813",   # dendrite morphogenesis
                  "GO:0050808",   # synapse organization
                  "GO:0007409",   # axonogenesis
                  "GO:0099175")   # regulation of postsynapse organization
  heat       <- c("GO:0009408",   # response to heat
                  "GO:0006457",   # protein folding
                  "GO:0034605")   # cellular response to heat
  immune     <- c("GO:0006954",   # inflammatory response
                  "GO:0045087",   # innate immune response
                  "GO:0006935",   # chemotaxis
                  "GO:0030593")   # neutrophil chemotaxis
  respiration <- c("GO:0006119",  # oxidative phosphorylation
                   "GO:0006120",  # mitochondrial electron transport, NADH to ubiquinone
                   "GO:0042773",  # ATP synthesis coupled electron transport
                   "GO:0032543",  # mitochondrial translation
                   "GO:0006099")  # tricarboxylic acid cycle
  background <- c("GO:0006412", "GO:0000398", "GO:0006096", "GO:0001525", "GO:0006629",
                  "GO:0006631", "GO:0016042", "GO:0006511", "GO:0016567", "GO:0006886",
                  "GO:0015031", "GO:0006897", "GO:0016192", "GO:0030198", "GO:0007165",
                  "GO:0007186", "GO:0000165", "GO:0007169", "GO:0016055", "GO:0007219",
                  "GO:0006915", "GO:0008284", "GO:0008285", "GO:0045944", "GO:0000122",
                  "GO:0006355", "GO:0016310", "GO:0006468", "GO:0055085", "GO:0006811",
                  "GO:0006814", "GO:0006813", "GO:0006816", "GO:0030001", "GO:0006974",
                  "GO:0001666", "GO:0042593", "GO:0007507", "GO:0001501", "GO:0001889",
                  "GO:0001822", "GO:0007517", "GO:0006520", "GO:0006325", "GO:0006338",
                  "GO:0031047")

  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
}

################################################################################
# Genes and their groups
################################################################################
{
  genes <- sprintf("gene%04d", seq_len(n_genes))
  order_drawn <- sample(n_genes)
  cell_cycle_genes  <- genes[order_drawn[1:140]]
  neuron_genes      <- genes[order_drawn[141:280]]
  heat_genes        <- genes[order_drawn[281:310]]
  immune_genes      <- genes[order_drawn[311:410]]
  respiration_genes <- genes[order_drawn[411:490]]
  unannotated_genes <- genes[order_drawn[(n_genes - n_unannotated + 1):n_genes]]
}

################################################################################
# Biological process annotations: every gene gets one to three background
# terms, and the genes of a group one to three terms of that group as well
################################################################################
{
  pick <- function(terms) sample(terms, sample(1:3, 1))
  annotation <- lapply(genes, function(g) pick(background))
  names(annotation) <- genes
  for (g in cell_cycle_genes)  annotation[[g]] <- c(annotation[[g]], pick(cell_cycle))
  for (g in neuron_genes)      annotation[[g]] <- c(annotation[[g]], pick(neuron))
  for (g in heat_genes)        annotation[[g]] <- c(annotation[[g]], pick(heat))
  for (g in immune_genes)      annotation[[g]] <- c(annotation[[g]], pick(immune))
  for (g in respiration_genes) annotation[[g]] <- c(annotation[[g]], pick(respiration))
}

################################################################################
# Differential expression results in the format of DESeq2
################################################################################
{
  stat <- rnorm(n_genes)
  names(stat) <- genes
  stat[cell_cycle_genes] <- stat[cell_cycle_genes] + 0.9
  stat[neuron_genes]     <- stat[neuron_genes] - 0.8
  strong_heat <- heat_genes[1:15]
  stat[strong_heat] <- rnorm(15, mean = 6, sd = 1)

  lfcSE <- runif(n_genes, 0.15, 0.5)
  base_mean <- exp(rnorm(n_genes, mean = 6, sd = 1.5))
  pvalue <- 2 * pnorm(-abs(stat))

  # Genes with the lowest mean counts receive no adjusted p-value, as with
  # the independent filtering of DESeq2
  filtered <- base_mean < quantile(base_mean, 0.1)
  padj <- rep(NA_real_, n_genes)
  padj[!filtered] <- p.adjust(pvalue[!filtered], method = "BH")

  deseq2 <- data.frame(baseMean = base_mean,
                       log2FoldChange = stat * lfcSE,
                       lfcSE = lfcSE,
                       stat = stat,
                       pvalue = pvalue,
                       padj = padj,
                       row.names = genes)
  deseq2 <- deseq2[order(deseq2$pvalue), ]
  write.table(signif(deseq2, 6), file.path(out_dir, "example_DESeq2_results.tsv"),
              sep = "\t", quote = FALSE)
}

################################################################################
# kME matrix of three modules
#
# Module members have a kME between 0.55 and 0.95 to their module. Other
# genes have a kME near 0, raised by 0.25 for the genes of the module's
# group that were not assigned to it.
################################################################################
{
  module_genes <- list(
    turquoise = c(sample(cell_cycle_genes, 90),  sample(setdiff(genes, cell_cycle_genes), 110)),
    blue      = c(sample(immune_genes, 70),      sample(setdiff(genes, immune_genes), 90)),
    brown     = c(sample(respiration_genes, 50), sample(setdiff(genes, respiration_genes), 60)))
  module_group <- list(turquoise = cell_cycle_genes, blue = immune_genes, brown = respiration_genes)

  module_color <- rep("grey", n_genes)
  names(module_color) <- genes
  for (m in names(module_genes)) {
    free <- module_genes[[m]][module_color[module_genes[[m]]] == "grey"]
    module_color[free] <- m
  }

  kme <- data.frame(gene_id = genes, module_color = unname(module_color))
  for (m in names(module_genes)) {
    k <- rnorm(n_genes, mean = 0, sd = 0.2)
    names(k) <- genes
    related <- setdiff(module_group[[m]], genes[module_color == m])
    k[related] <- k[related] + 0.25
    members <- genes[module_color == m]
    k[members] <- runif(length(members), 0.55, 0.95)
    kme[[paste0("kME", m)]] <- round(pmin(pmax(k, -0.99), 0.99), 4)
  }
  write.table(kme, file.path(out_dir, "example_kME_matrix.tsv"),
              sep = "\t", quote = FALSE, row.names = FALSE)
}

################################################################################
# Molecular function and cellular component annotations
#
# Every gene gets one background term of each namespace, and the genes of a
# group one or two terms of that group in each namespace. The annotation file
# holds the terms of all three namespaces.
################################################################################
{
  function_terms <- list(
    cell_cycle  = c("GO:0003678",    # DNA helicase activity
                    "GO:0008017",    # microtubule binding
                    "GO:0003684"),   # damaged DNA binding
    neuron      = c("GO:0005244",    # voltage-gated monoatomic ion channel activity
                    "GO:0008066",    # glutamate receptor activity
                    "GO:0005509"),   # calcium ion binding
    heat        = c("GO:0051082",    # unfolded protein binding
                    "GO:0031072"),   # heat shock protein binding
    immune      = c("GO:0005125",    # cytokine activity
                    "GO:0008009"),   # chemokine activity
    respiration = c("GO:0008137",    # NADH dehydrogenase (ubiquinone) activity
                    "GO:0009055",    # electron transfer activity
                    "GO:0003735"))   # structural constituent of ribosome
  component_terms <- list(
    cell_cycle  = c("GO:0005694",    # chromosome
                    "GO:0000776",    # kinetochore
                    "GO:0005819"),   # spindle
    neuron      = c("GO:0045202",    # synapse
                    "GO:0030424",    # axon
                    "GO:0030425"),   # dendrite
    heat        = c("GO:0101031",    # protein folding chaperone complex
                    "GO:0005788"),   # endoplasmic reticulum lumen
    immune      = c("GO:0005615",    # extracellular space
                    "GO:0009897"),   # external side of plasma membrane
    respiration = c("GO:0005743",    # mitochondrial inner membrane
                    "GO:0005759",    # mitochondrial matrix
                    "GO:0045271"))   # respiratory chain complex I
  function_background  <- c("GO:0005524", "GO:0046872", "GO:0003723", "GO:0004672", "GO:0003700",
                            "GO:0004842", "GO:0008270", "GO:0003924", "GO:0016491", "GO:0004252",
                            "GO:0008233", "GO:0016887", "GO:0004930", "GO:0003729", "GO:0019901",
                            "GO:0042803", "GO:0003682", "GO:0008289", "GO:0015293", "GO:0016757")
  component_background <- c("GO:0005634", "GO:0005829", "GO:0005886", "GO:0005794", "GO:0005783",
                            "GO:0005576", "GO:0005654", "GO:0005856", "GO:0005764", "GO:0005768",
                            "GO:0005730", "GO:0005777", "GO:0016607", "GO:0005925", "GO:0005802",
                            "GO:0031965", "GO:0005813", "GO:0016324", "GO:0005911", "GO:0031012")

  group_genes <- list(cell_cycle = cell_cycle_genes, neuron = neuron_genes, heat = heat_genes,
                      immune = immune_genes, respiration = respiration_genes)
  for (g in genes) {
    annotation[[g]] <- c(annotation[[g]], sample(function_background, 1), sample(component_background, 1))
  }
  for (group in names(group_genes)) {
    for (g in group_genes[[group]]) {
      annotation[[g]] <- c(annotation[[g]],
                           sample(function_terms[[group]], sample(1:2, 1)),
                           sample(component_terms[[group]], sample(1:2, 1)))
    }
  }

  annotated <- setdiff(genes, unannotated_genes)
  annotation_lines <- paste0(annotated, "\t",
                             vapply(annotation[annotated], paste, character(1), collapse = ";"))
  writeLines(annotation_lines, file.path(out_dir, "example_GO_annotations.tsv"))
}


################################################################################
# Gene information and user-defined gene sets
# Symbols and descriptions are made up from the group of each gene. Each group
# set holds 70% of the genes of the group and a few other genes.
################################################################################
{
  gene_group <- rep("other", length(genes))
  names(gene_group) <- genes
  gene_group[cell_cycle_genes]  <- "cell_cycle"
  gene_group[neuron_genes]      <- "neuron"
  gene_group[heat_genes]        <- "heat"
  gene_group[immune_genes]      <- "immune"
  gene_group[respiration_genes] <- "respiration"

  symbol_prefix <- c(cell_cycle = "Ccy", neuron = "Nrn", heat = "Hsp", immune = "Imm",
                     respiration = "Mrc", other = "Gen")
  group_description <- c(cell_cycle = "simulated cell cycle and DNA maintenance protein",
                         neuron = "simulated neuronal protein",
                         heat = "simulated heat shock protein",
                         immune = "simulated immune signalling protein",
                         respiration = "simulated mitochondrial respiration protein",
                         other = "simulated protein")
  gene_number <- sub("gene", "", genes)
  gene_info <- data.frame(gene_id = genes,
                          symbol = paste0(symbol_prefix[gene_group], gene_number),
                          description = paste0(group_description[gene_group], " ", gene_number))
  write.table(gene_info, file.path(out_dir, "example_gene_info.tsv"), sep = "\t", quote = FALSE,
              row.names = FALSE)

  gene_sets <- list()
  for (group in names(group_genes)) {
    members <- group_genes[[group]]
    gene_sets[[paste0("EXAMPLE_", toupper(group))]] <-
      c(sample(members, round(0.7 * length(members))), sample(setdiff(genes, members), 5))
  }
  for (i in 1:15) {
    gene_sets[[sprintf("EXAMPLE_RANDOM_%02d", i)]] <- sample(genes, sample(20:60, 1))
  }
  gmt_lines <- paste0(names(gene_sets), "\t", "simulated gene set", "\t",
                      vapply(gene_sets, paste, character(1), collapse = "\t"))
  writeLines(gmt_lines, file.path(out_dir, "example_gene_sets.gmt"))
}
