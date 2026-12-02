## Logging, parallel backend, multiple testing, table writing.

.log_env <- new.env(parent = emptyenv())

.log <- function(...) {
    line <- paste0(format(Sys.time(), "%H:%M:%S"), "  ", paste0(...))
    if (isTRUE(.log_env$collect)) {
        .log_env$lines <- c(.log_env$lines, line)
        return(invisible(line))
    }
    .log_line(line)
}

## Writes one finished log line to the console and the log file.
.log_line <- function(line) {
    message(line)
    if (!is.null(.log_env$file)) write(line, file = .log_env$file, append = TRUE)
    invisible(line)
}

## cpus NULL: all physical cores. backend auto: forked workers on Linux and
## macOS, separate R sessions on Windows. Separate-session workers are kept
## for the rest of the R session once started, so later runs with the same
## number of workers do not start them again (see stop_workers()).
.worker_env <- new.env(parent = emptyenv())

.make_bpparam <- function(cpus, backend) {
    n <- cpus
    if (is.null(n)) {
        n <- parallel::detectCores(logical = FALSE)
        if (is.na(n)) n <- parallel::detectCores()
        if (is.na(n)) n <- 1L
    }
    if (n <= 1 || backend == "serial") return(BiocParallel::SerialParam())
    if (backend == "snow" || (backend == "auto" && .Platform$OS.type == "windows")) {
        bp <- .worker_env$snow
        if (!is.null(bp) && BiocParallel::bpisup(bp) && BiocParallel::bpnworkers(bp) == n) return(bp)
        stop_workers()
        ## Workers are new R sessions; they get the library paths of this
        ## session through R_LIBS so that they load the same gofer.
        bp <- BiocParallel::SnowParam(workers = n, type = "SOCK")
        old_libs <- Sys.getenv("R_LIBS", unset = NA)
        Sys.setenv(R_LIBS = paste(.libPaths(), collapse = .Platform$path.sep))
        on.exit(if (is.na(old_libs)) Sys.unsetenv("R_LIBS") else Sys.setenv(R_LIBS = old_libs), add = TRUE)
        BiocParallel::bpstart(bp)
        .worker_env$snow <- bp
        return(bp)
    }
    BiocParallel::MulticoreParam(workers = n)
}

#' Stop the worker sessions kept by GOfeR
#'
#' On Windows (or with \code{backend = "snow"}) GOfeR starts separate R
#' sessions as workers the first time a run needs them and keeps them for
#' later runs in the same R session. They end with the R session; this
#' function ends them earlier.
#'
#' @return \code{NULL}, invisibly.
#' @examples
#' stop_workers()
#' @export
stop_workers <- function() {
    bp <- .worker_env$snow
    if (!is.null(bp) && BiocParallel::bpisup(bp)) BiocParallel::bpstop(bp)
    .worker_env$snow <- NULL
    invisible(NULL)
}

.bh <- function(p) {
    out <- rep(NA_real_, length(p))
    ok <- !is.na(p)
    out[ok] <- stats::p.adjust(p[ok], method = "BH")
    out
}

.first <- function(x) if (length(x)) x[1] else NA

## Tab-separated table; numbers that are not whole numbers are written with
## four significant digits.
.write_tsv <- function(df, path) {
    dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
    cols <- lapply(df, function(x) {
        if (is.double(x) && any(is.finite(x) & x != round(x))) x <- signif(x, 4)
        y <- as.character(x)
        y[is.na(x)] <- "NA"
        if (is.character(x)) y <- gsub("\t", " ", y, fixed = TRUE)
        y
    })
    lines <- if (nrow(df)) do.call(paste, c(unname(cols), sep = "\t")) else character(0)
    writeLines(c(paste(names(df), collapse = "\t"), lines), path)
}

## Starts separate-session workers (snow) that are not running.
.start_workers <- function(bp) {
    if (is.null(bp) || !methods::is(bp, "SnowParam") || methods::is(bp, "MulticoreParam") ||
        BiocParallel::bpisup(bp)) return(invisible(bp))
    t0 <- proc.time()[["elapsed"]]
    BiocParallel::bpstart(bp)
    .log("Workers: ", BiocParallel::bpnworkers(bp), " (", class(bp)[1], "), started in ",
         round(proc.time()[["elapsed"]] - t0, 1), " s")
    invisible(bp)
}

## Data shared by all elements of a parallel call, read by forked workers
## from the memory they inherit.
.par_env <- new.env(parent = emptyenv())

## Applies FUN to every element of X, on the workers of bp when X has more
## than one element and bp is not serial. FUN is a package function, called
## as FUN(element, ...). Forked workers (multicore) are started for each
## call and inherit the arguments in ...; separate-session workers (snow)
## receive them with each task. The log lines and warnings of each element
## are passed on in the order of X, and the first error stops with its own
## message, as in a serial run.
.par_map <- function(X, FUN, ..., bp) {
    if (length(X) <= 1 || is.null(bp) || methods::is(bp, "SerialParam")) return(lapply(X, FUN, ...))
    if (methods::is(bp, "MulticoreParam")) {
        if (BiocParallel::bpisup(bp)) BiocParallel::bpstop(bp)
        .par_env$shared <- list(...)
        on.exit({
            .par_env$shared <- NULL
            if (BiocParallel::bpisup(bp)) BiocParallel::bpstop(bp)
        }, add = TRUE)
        BiocParallel::bpstart(bp)
        out <- BiocParallel::bplapply(X, .par_worker, .f = FUN, BPPARAM = bp)
    } else {
        .start_workers(bp)
        out <- BiocParallel::bplapply(X, .par_worker, .f = FUN, .args = list(...), BPPARAM = bp)
    }
    lapply(out, function(o) {
        for (line in o$log) .log_line(line)
        for (w in o$warnings) warning(w, call. = FALSE)
        if (!is.null(o$error)) stop(o$error, call. = FALSE)
        o$value
    })
}

.par_worker <- function(.x, .f, .args = NULL) {
    if (is.null(.args)) .args <- .par_env$shared
    .log_env$collect <- TRUE
    .log_env$lines <- character(0)
    .log_env$file <- NULL
    on.exit(.log_env$collect <- FALSE, add = TRUE)
    warnings <- character(0)
    error <- NULL
    value <- tryCatch(
        withCallingHandlers(do.call(.f, c(list(.x), .args)),
                            warning = function(w) {
                                warnings <<- c(warnings, conditionMessage(w))
                                invokeRestart("muffleWarning")
                            },
                            message = function(m) invokeRestart("muffleMessage")),
        error = function(e) {
            error <<- conditionMessage(e)
            NULL
        })
    list(value = value, log = .log_env$lines, warnings = warnings, error = error)
}
