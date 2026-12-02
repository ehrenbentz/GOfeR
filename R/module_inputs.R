## Inputs of module runs: kME values and module membership of one or more
## networks, each given as one table or as one file per module.

.list_files <- function(dir) {
    files <- sort(list.files(dir, full.names = TRUE))
    files[!startsWith(basename(files), ".") & !dir.exists(files)]
}

## A table file with or without a header row. A file with two columns whose
## first line holds a number in the second field has no header; its columns
## are named gene and value, and the attribute no_header is set.
.read_module_file <- function(path) {
    first <- readLines(path, n = 1, warn = FALSE)
    if (!length(first) || !nzchar(trimws(first))) stop("File '", path, "' is empty", call. = FALSE)
    sep <- "\t"
    for (cand in c("\t", ",", " ")) if (grepl(cand, first, fixed = TRUE)) { sep <- cand; break }
    fields <- gsub("^\"|\"$", "", strsplit(first, sep, fixed = TRUE)[[1]])
    if (length(fields) == 2 && !is.na(suppressWarnings(as.numeric(fields[2])))) {
        tab <- .read_without_header(path, sep)
        attr(tab, "no_header") <- TRUE
        return(tab)
    }
    tab <- .read_score_file(path)
    attr(tab, "sep") <- sep
    tab
}

.read_without_header <- function(path, sep) {
    tab <- utils::read.table(path, sep = sep, header = FALSE, quote = "\"", comment.char = "",
                             stringsAsFactors = FALSE, col.names = c("gene", "value"))
    tab$gene <- as.character(tab$gene)
    tab
}

## Module names of files that hold one module each. The headers of the value
## columns are used when they carry the kME prefix followed by a name
## (kMEblue, kME_blue), or when they all differ (blue, brown); otherwise the
## file names, without the kME prefix at their start or end (kME_blue.tsv,
## blue_kME.tsv).
.module_names <- function(files, headers, prefix) {
    n <- nchar(prefix)
    strip_start <- function(x) {
        hit <- !is.na(x) & startsWith(tolower(x), tolower(prefix))
        x[hit] <- sub("^[ _.-]+", "", substring(x[hit], n + 1))
        x
    }
    with_prefix <- !is.na(headers) & startsWith(tolower(headers), tolower(prefix))
    from_header <- strip_start(headers)
    if (all(with_prefix) && all(nzchar(from_header[with_prefix])) && !anyDuplicated(from_header)) return(from_header)
    if (length(files) > 1 && !anyNA(headers) && !anyDuplicated(headers)) return(headers)
    stems <- tools::file_path_sans_ext(basename(files))
    out <- strip_start(stems)
    for (sep in c("_", ".", "-", " ")) {
        hit <- endsWith(tolower(out), paste0(sep, tolower(prefix)))
        out[hit] <- substring(out[hit], 1, nchar(out[hit]) - n - 1)
    }
    out[!nzchar(out)] <- stems[!nzchar(out)]
    if (anyDuplicated(out))
        stop("The files do not give one name per module: ", .show_some(out[duplicated(out)]), call. = FALSE)
    out
}

## Files of one directory with their value-column headers, and the check
## that they hold the same genes.
.read_module_files <- function(dir, what, why) {
    files <- .list_files(dir)
    if (!length(files)) stop("Directory '", dir, "' contains no files", call. = FALSE)
    tabs <- lapply(files, .read_module_file)
    list(files = files, tabs = tabs, columns = vapply(tabs, ncol, integer(1)),
         headers = vapply(tabs, function(t) if (isTRUE(attr(t, "no_header"))) NA_character_ else names(t)[2],
                          character(1)),
         check_genes = function() {
             genes <- tabs[[1]]$gene
             for (i in seq_along(tabs)) {
                 g <- tabs[[i]]$gene
                 if (anyDuplicated(g))
                     stop(what, " file '", basename(files[i]), "': ", sum(duplicated(g)),
                          " gene IDs occur more than once", call. = FALSE)
                 if (!setequal(g, genes))
                     stop(what, " files of '", dir, "' do not hold the same genes: '", basename(files[i]), "' has ",
                          length(g), " genes, of which ", sum(g %in% genes), " are among the ", length(genes),
                          " genes of '", basename(files[1]), "'. ", why, call. = FALSE)
             }
             genes
         })
}

## kME values of a directory: files with two columns (gene ID, kME) are the
## modules of one network; files with more columns are one kME matrix
## (network) each.
.read_kme_dir <- function(dir, s) {
    r <- .read_module_files(dir, "kME",
        paste0("Every kME file must hold the kME of all genes of the network, not only of the members of its ",
               "module, because the kME tests rank all genes."))
    stems <- tools::file_path_sans_ext(basename(r$files))
    if (all(r$columns >= 3)) return(list(networks = stats::setNames(r$tabs, stems)))
    if (any(r$columns != 2))
        stop("Directory '", dir, "' holds files of different kinds. Expected either one file per module with two ",
             "columns (gene ID, kME), or one kME matrix per network with a column per module. Columns per file: ",
             paste0(basename(r$files), " ", r$columns, collapse = ", "), call. = FALSE)
    genes <- r$check_genes()
    modules <- .module_names(r$files, r$headers, s$kme_prefix)
    tab <- data.frame(gene = genes)
    for (i in seq_along(modules)) tab[[paste0(s$kme_prefix, modules[i])]] <- r$tabs[[i]][[2]][match(genes, r$tabs[[i]]$gene)]
    list(modules = tab)
}

## kME tables by network (NULL without kME input): a kME matrix (file or
## data frame), a directory of kME matrices (one network each), a directory
## with one kME file per module (one network), or a named vector or list of
## files, such directories and data frames (one network each).
.collect_kme_tables <- function(kme, s) {
    if (is.null(kme)) return(NULL)
    if (is.character(kme) && length(kme) == 1 && dir.exists(kme)) {
        d <- .read_kme_dir(kme, s)
        if (!is.null(d$networks)) return(d$networks)
        return(stats::setNames(list(d$modules), basename(normalizePath(kme))))
    }
    if (is.character(kme)) {
        missing <- kme[!file.exists(kme)]
        if (length(missing)) stop("kME file(s) not found: ", paste(missing, collapse = ", "), call. = FALSE)
        kme <- stats::setNames(as.list(unname(kme)), .file_labels(kme))
    } else if (is.data.frame(kme)) {
        kme <- list(modules = kme)
    }
    if (is.null(names(kme))) names(kme) <- rep("", length(kme))
    unnamed <- !nzchar(names(kme))
    names(kme)[unnamed] <- paste0("network_", which(unnamed))
    lapply(stats::setNames(names(kme), names(kme)), function(net) {
        x <- kme[[net]]
        if (is.character(x) && dir.exists(x)) {
            d <- .read_kme_dir(x, s)
            if (is.null(d$modules))
                stop("Directory '", x, "' holds kME matrices of several networks; give it alone as the kME input, ",
                     "or name its files one by one", call. = FALSE)
            return(d$modules)
        }
        if (is.character(x)) {
            tab <- .read_module_file(x)
            if (isTRUE(attr(tab, "no_header"))) names(tab)[2] <- paste0(s$kme_prefix, .module_names(x, NA_character_, s$kme_prefix))
            return(tab)
        }
        x <- as.data.frame(x, check.names = FALSE)
        first <- x[[1]]
        if (is.numeric(first) && any(first != round(first), na.rm = TRUE)) {
            if (identical(rownames(x), as.character(seq_len(nrow(x)))))
                stop("kME matrix '", net, "' has no gene IDs: expected them in the first column or in the row names",
                     call. = FALSE)
            return(data.frame(gene = rownames(x), x, check.names = FALSE, row.names = NULL))
        }
        names(x)[1] <- "gene"
        x$gene <- as.character(x$gene)
        x
    })
}

## Membership matrix (genes x modules, logical) from the module of each
## gene. Genes without a module are members of none.
.label_membership <- function(labels) {
    labels <- trimws(as.character(labels))
    labels[!nzchar(labels)] <- NA
    modules <- unique(labels[!is.na(labels)])
    member <- outer(labels, modules, "==")
    member[is.na(member)] <- FALSE
    colnames(member) <- modules
    member
}

## Module membership of one network: a file or data frame with gene IDs in
## the first column and the module of each gene in the second (or in
## module_column when there are more columns), or a directory with one file
## per module holding gene IDs and 1 (member) or 0.
.read_membership <- function(x, label, s) {
    if (is.character(x) && length(x) == 1 && dir.exists(x)) {
        r <- .read_module_files(x, "Membership",
            "Every membership file must hold all genes of the network, with 1 for the members of its module and 0 for the other genes.")
        if (any(r$columns < 2)) stop("Membership files need two columns: gene ID and 1 (member) or 0", call. = FALSE)
        genes <- r$check_genes()
        modules <- .module_names(r$files, r$headers, s$kme_prefix)
        member <- matrix(FALSE, length(genes), length(modules), dimnames = list(NULL, modules))
        for (i in seq_along(modules)) {
            v <- toupper(trimws(as.character(r$tabs[[i]][[2]])))
            if (!all(v %in% c("0", "1", "TRUE", "FALSE")))
                stop("Membership file '", basename(r$files[i]), "': the second column must be 1 (member) or 0, found ",
                     .show_some(setdiff(v, c("0", "1", "TRUE", "FALSE")), 3), ". A table with the module of each gene ",
                     "is given as a single file, not in a directory.", call. = FALSE)
            member[, i] <- (v %in% c("1", "TRUE"))[match(genes, r$tabs[[i]]$gene)]
        }
        return(list(genes = genes, member = member))
    }
    if (is.character(x) && length(x) == 1) {
        if (!file.exists(x)) stop("Membership file '", x, "' does not exist", call. = FALSE)
        tab <- .read_module_file(x)
        if (!isTRUE(attr(tab, "no_header")) && ncol(tab) == 2 && names(tab)[2] %in% tab[[2]])
            tab <- .read_without_header(x, attr(tab, "sep"))
    } else if (is.data.frame(x)) {
        tab <- as.data.frame(x, check.names = FALSE, stringsAsFactors = FALSE)
        names(tab)[1] <- "gene"
        tab$gene <- as.character(tab$gene)
    } else {
        stop("Module membership '", label, "' must be a file, a directory of files or a data frame", call. = FALSE)
    }
    if (ncol(tab) < 2) stop("Module membership '", label, "' needs two columns: gene ID and module", call. = FALSE)
    column <- if (ncol(tab) == 2) 2 else match(s$module_column, names(tab))
    if (is.na(column))
        stop("Module membership '", label, "' has several columns and none is named '", s$module_column,
             "'. Name the column with the module of each gene with the option module_column. Columns: ",
             paste(utils::head(names(tab), 8), collapse = ", "), call. = FALSE)
    if (anyDuplicated(tab$gene))
        stop("Module membership '", label, "': ", sum(duplicated(tab$gene)), " gene IDs occur more than once", call. = FALSE)
    list(genes = tab$gene, member = .label_membership(tab[[column]]))
}

.collect_memberships <- function(modules, s) {
    if (is.null(modules)) return(NULL)
    if (is.data.frame(modules)) {
        modules <- list(modules = modules)
    } else if (is.character(modules)) {
        modules <- stats::setNames(as.list(unname(modules)), .file_labels(modules))
    }
    if (is.null(names(modules)) || any(!nzchar(names(modules))))
        stop("Module membership of several networks must be given as a named list", call. = FALSE)
    lapply(stats::setNames(names(modules), names(modules)), function(net) .read_membership(modules[[net]], net, s))
}

## kME table and membership matrix of every network. With both inputs, the
## genes of the kME table are the genes of the network.
.module_inputs <- function(kme, modules, s) {
    tabs <- .collect_kme_tables(kme, s)
    mem <- .collect_memberships(modules, s)
    if (is.null(tabs) && is.null(mem))
        stop("Give kME values (kme), module membership (modules), or both", call. = FALSE)
    if (is.null(tabs)) return(lapply(mem, function(m) list(tab = data.frame(gene = m$genes), member = m$member)))
    if (is.null(mem)) return(lapply(tabs, function(tab) list(tab = tab, member = NULL)))
    if (length(mem) == 1 && length(tabs) == 1) names(mem) <- names(tabs)
    if (!setequal(names(mem), names(tabs)))
        stop("kme and modules name different networks: ", paste(names(tabs), collapse = ", "), " and ",
             paste(names(mem), collapse = ", "), ". Give both as lists with the same names.", call. = FALSE)
    lapply(stats::setNames(names(tabs), names(tabs)), function(net) {
        tab <- tabs[[net]]
        m <- mem[[net]]
        idx <- match(tab$gene, m$genes)
        if (all(is.na(idx)))
            stop("None of the genes of the kME values of '", net, "' are in its module membership. kME: ",
                 .show_some(tab$gene, 3), ". Membership: ", .show_some(m$genes, 3), ".",
                 .id_hint(tab$gene, m$genes), call. = FALSE)
        if (anyNA(idx))
            .warn(net, ": ", sum(is.na(idx)), " of ", length(idx), " genes with kME are not in the module membership ",
                  "and are counted as members of no module")
        if (any(!m$genes %in% tab$gene))
            .warn(net, ": ", sum(!m$genes %in% tab$gene), " genes of the module membership have no kME and are left out")
        member <- m$member[idx, , drop = FALSE]
        member[is.na(idx), ] <- FALSE
        list(tab = tab, member = member)
    })
}

## One network in standard form: the table with column gene and one column
## kme_prefix + module per module with kME, the modules, and the membership
## matrix (NULL when not known). kME columns are recognized by the prefix
## (any case) with or without a separator before the module name (kMEblue,
## kME_blue, kME.blue, kME-blue); when no column has the prefix, every other
## column is one module named by its header (blue). Membership comes from
## the argument, else from module_column of the table. kME is needed for the
## kME tests and membership for fisher.
.standard_kme_table <- function(tab, s, net, member = NULL) {
    if (nrow(tab) == 0) stop("Module input '", net, "' has no rows", call. = FALSE)
    columns <- paste0("Columns: ", paste(utils::head(names(tab), 8), collapse = ", "), if (ncol(tab) > 8) ", ...")
    expected <- paste0("Expected one column per module named ", s$kme_prefix, "<module> (also ", s$kme_prefix,
                       "_<module>, ", s$kme_prefix, ".<module>, ", s$kme_prefix, "-<module>) or named by the ",
                       "module alone; set the option kme_prefix if the columns have another prefix. ")
    bad <- is.na(tab$gene) | !nzchar(trimws(tab$gene))
    if (any(bad)) stop("Module input '", net, "': ", sum(bad), " rows have no gene ID", call. = FALSE)
    if (anyDuplicated(tab$gene))
        .warn("kME matrix '", net, "': ", sum(duplicated(tab$gene)),
              " gene IDs occur more than once; each row is analyzed as a separate gene")

    if (is.null(member) && s$module_column %in% names(tab)) member <- .label_membership(tab[[s$module_column]])
    other <- setdiff(names(tab), c("gene", s$module_column))
    kme_methods <- setdiff(s$module_methods, "fisher")
    if (!length(other) && length(kme_methods))
        stop("module_methods ", paste(kme_methods, collapse = ", "), " needs kME values, and '", net,
             "' has module membership only. With membership alone use module_methods = \"fisher\".", call. = FALSE)
    if (is.null(member) && "fisher" %in% s$module_methods)
        stop("module_methods fisher needs the module of each gene, and kME matrix '", net, "' has no column '",
             s$module_column, "'. Name that column with the option module_column, or give the membership with ",
             "the argument modules. ", columns, call. = FALSE)

    modules <- character(0)
    if (length(other)) {
        kme_cols <- other[startsWith(tolower(other), tolower(s$kme_prefix))]
        if (length(kme_cols)) {
            modules <- sub("^[ _.-]+", "", substring(kme_cols, nchar(s$kme_prefix) + 1))
        } else {
            not_numeric <- other[!vapply(other, function(col) is.numeric(tab[[col]]), logical(1))]
            if (length(not_numeric))
                stop("kME matrix '", net, "' has no columns starting with '", s$kme_prefix, "', and its columns ",
                     "cannot all be read as kME columns named by module because ", .show_some(not_numeric),
                     " is not numeric (a column with the module of each gene is named with the option ",
                     "module_column). ", expected, columns, call. = FALSE)
            kme_cols <- other
            modules <- other
        }
        if (any(!nzchar(modules)) || anyDuplicated(modules))
            stop("kME matrix '", net, "': the kME columns do not give one name per module (",
                 .show_some(kme_cols), "). ", expected, call. = FALSE)
        for (col in kme_cols) {
            v <- suppressWarnings(as.numeric(tab[[col]]))
            if (any(is.na(v) & !is.na(tab[[col]])))
                stop("kME matrix '", net, "': column '", col, "' is not numeric", call. = FALSE)
            if (any(abs(v) > 1 + 1e-8, na.rm = TRUE))
                stop("kME matrix '", net, "': column '", col, "' has values outside -1 to 1, so it does not hold kME ",
                     "(correlations with a module eigengene)", call. = FALSE)
        }
        names(tab)[match(kme_cols, names(tab))] <- paste0(s$kme_prefix, modules)
        .log(net, ": ", length(modules), " kME columns (", .show_some(kme_cols, 3), ")")
    }
    if (!is.null(member)) {
        assigned <- colnames(member)
        .log(net, ": module membership of ", nrow(member), " genes in ", length(assigned), " modules (",
             .show_some(assigned, 3), ")")
        if (length(modules)) {
            if (!any(modules %in% assigned))
                stop("'", net, "': none of the modules with kME (", .show_some(modules),
                     ") is among the modules of the membership (", .show_some(assigned),
                     "). The module names must agree; set the option kme_prefix if the kME columns have a prefix ",
                     "other than '", s$kme_prefix, "'.", call. = FALSE)
            without <- setdiff(setdiff(assigned, s$exclude_modules), modules)
            if (length(without))
                .warn("kME matrix '", net, "': no kME column for module(s) ", .show_some(without),
                      "; these modules are not tested")
            no_members <- setdiff(modules, assigned)
            if (length(no_members)) {
                add <- matrix(FALSE, nrow(member), length(no_members), dimnames = list(NULL, no_members))
                member <- cbind(member, add)
            }
        } else {
            modules <- assigned
        }
    } else {
        .log(net, ": the module of each gene is not given; module membership is not known, so module_members ",
             "is NA and gene tables hold all genes of a term")
    }
    list(tab = tab[, c("gene", if (length(other)) paste0(s$kme_prefix, modules)), drop = FALSE],
         modules = modules, member = member, has_kme = length(other) > 0)
}
