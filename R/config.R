## Configuration files: one option per line, "key = value", '#' starts a
## comment line. Values: TRUE / FALSE, numbers, text, comma-separated lists,
## NULL for not set.

.read_config <- function(path) {
    if (!file.exists(path)) stop("Config file '", path, "' does not exist", call. = FALSE)
    lines <- readLines(path, warn = FALSE)
    keys <- .option_keys()
    values <- list()
    for (n in seq_along(lines)) {
        line <- trimws(lines[n])
        if (!nzchar(line) || startsWith(line, "#")) next
        if (!grepl("=", line, fixed = TRUE))
            stop("Config file '", path, "', line ", n, ": expected 'key = value'", call. = FALSE)
        key  <- trimws(sub("=.*$", "", line))
        text <- trimws(sub("^[^=]*=", "", line))
        key  <- gsub("-", "_", key, fixed = TRUE)
        if (!key %in% keys)
            tryCatch(.check_option_names(key), error = function(e)
                stop("Config file '", path, "', line ", n, ": ", conditionMessage(e), call. = FALSE))
        if (key %in% names(values))
            stop("Config file '", path, "', line ", n, ": option '", key, "' is given twice", call. = FALSE)
        values[key] <- list(.coerce_option(key, text, paste0("config file line ", n)))
    }
    values
}

## Defaults < config file < arguments of the call. Returns the settings and
## where each value came from. A config file line that repeats the default
## leaves the origin at "default".
.resolve_settings <- function(call_args, config) {
    settings <- .default_settings()
    origin <- stats::setNames(rep("default", length(settings)), names(settings))
    if (!is.null(config)) {
        cfg <- .read_config(config)
        for (key in names(cfg)) {
            if (identical(.format_value(cfg[[key]]), .format_value(settings[[key]]))) next
            settings[key] <- list(cfg[[key]])
            origin[key] <- paste0("config file '", basename(config), "'")
        }
    }
    if (length(call_args) && (is.null(names(call_args)) || any(!nzchar(names(call_args)))))
        stop("Options must be given as name = value, for example methods = \"mwu,fisher\"", call. = FALSE)
    .check_option_names(names(call_args))
    for (key in names(call_args)) {
        settings[key] <- list(.coerce_option(key, call_args[[key]], "function argument"))
        origin[key] <- "function argument"
    }
    list(settings = settings, origin = origin)
}

## Stops on names that are not options, with the closest option names.
## Options given as arguments must apply to the kind of run; an option of
## the other kind would be ignored.
.check_option_mode <- function(given, applies) {
    other <- given[vapply(given, function(key) !.option(key)$applies %in% c("both", applies), logical(1))]
    if (!length(other)) return(invisible(NULL))
    if (applies == "modules") {
        hint <- if ("methods" %in% other)
            paste0(" The tests of modules are chosen with module_methods: ",
                   paste(.option("module_methods")$choices, collapse = ", "),
                   " (for example module_methods = \"signed_kme_pr\").")
        else ""
        stop("Option(s) ", paste(other, collapse = ", "), " apply to enrich_scores(), not to enrich_modules().",
             hint, call. = FALSE)
    }
    hint <- if ("module_methods" %in% other)
        paste0(" The tests of score tables are chosen with methods: ",
               paste(.option("methods")$choices, collapse = ", "), ".")
    else ""
    stop("Option(s) ", paste(other, collapse = ", "), " apply to enrich_modules(), not to enrich_scores().",
         hint, call. = FALSE)
}

.check_option_names <- function(given) {
    keys <- .option_keys()
    unknown <- setdiff(given, keys)
    if (!length(unknown)) return(invisible(NULL))
    hints <- vapply(unknown, function(u) {
        near <- keys[utils::adist(u, keys, ignore.case = TRUE)[1, ] <= max(2, nchar(u) %/% 3)]
        if (length(near)) paste0(u, " (did you mean ", paste(near, collapse = " or "), "?)") else u
    }, character(1))
    stop("Unknown option(s): ", paste(hints, collapse = ", "),
         ". write_config() lists all options.", call. = FALSE)
}

.wrap_comment <- function(text) {
    paste0("# ", strwrap(text, width = 76))
}

.render_settings <- function(settings, origin = NULL, applies = c("scores", "modules"), header = character(0)) {
    opts <- .options()
    width <- max(nchar(.option_keys())) + 1
    out <- if (length(header)) paste0("# ", header) else character(0)
    for (section in c("basic", "advanced")) {
        out <- c(out, "", strrep("#", 70),
                 paste0("# ", if (section == "basic") "Basic options" else "Advanced options"),
                 strrep("#", 70))
        for (opt in opts) {
            if (opt$section != section) next
            if (!(opt$applies == "both" || opt$applies %in% applies)) next
            out <- c(out, "", .wrap_comment(opt$help))
            if (!is.null(origin))
                out <- c(out, paste0("# [set by: ", origin[[opt$key]], "; default: ",
                                     .format_value(opt$default), "]"))
            out <- c(out, paste0(formatC(opt$key, width = -width), "= ",
                                 .format_value(settings[[opt$key]])))
        }
    }
    c(out, "")
}

#' Write the default configuration file
#'
#' Writes a configuration file with every option at its default value and a
#' description of each option. Edit the values and pass the file to
#' \code{enrich_scores()} or \code{enrich_modules()} with \code{config =}.
#' Precedence: defaults < config file < function arguments.
#'
#' @param path File to write.
#' @return \code{path}, invisibly.
#' @examples
#' f <- file.path(tempdir(), "gofer_config.txt")
#' write_config(f)
#' head(readLines(f), 20)
#' @export
write_config <- function(path = "gofer_config.txt") {
    header <- c("GOfeR configuration file", "",
                "One option per line: key = value. Lines starting with '#' are comments.",
                "TRUE / FALSE for switches; comma-separated values for lists; NULL for not set.",
                "Precedence: built-in defaults < this file < arguments of the function call.")
    writeLines(.render_settings(.default_settings(), header = header), path)
    invisible(path)
}
