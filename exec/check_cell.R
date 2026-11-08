#!/usr/bin/env Rscript
## check_cell.R --- check one or more cells before their first sweep.
##
## Usage:
##   Rscript exec/check_cell.R --cell <id>[,<id>...] [--cells-file FILE]
##       [--methods-file FILE] [--fit] [--S 200]
##
##   --cell a,b         the cells to check: built-in ids, or ids of the
##                      cells file
##   --cells-file FILE  register the `model_entry()` cells of FILE first
##                      (`read_cells()`)
##   --methods-file FILE  check the `method_entry()` methods of FILE
##                      (`read_methods()`) as well, so the method table
##                      has a row for each one
##   --fit              also compile the programs and run the short-fit
##                      checks; without it nothing is compiled or fitted
##   --S N              draws of the short fit, default 200
##
## The report of each cell lists every check with its status (OK, WARN,
## FAIL), its message and, for WARN and FAIL, the fix; then the method
## ids that can run on the cell, and why the others cannot.
##
## Exit status:
##
##   0  every cell passed (WARN rows are allowed)
##   1  a check failed, or the cells file or the methods file cannot be
##      read
##   2  usage error
##
## The script defines its functions first and runs at the end, unless
## `LB_SOURCING_FOR_TEST` is TRUE in the calling environment.

.cc_sourcing <- isTRUE(tryCatch(get("LB_SOURCING_FOR_TEST", inherits = TRUE),
                                error = function(e) FALSE))

if (!.cc_sourcing) {
  options(loobench.root = ".")
  suppressPackageStartupMessages(devtools::load_all(".", quiet = TRUE))
  invisible(lb_load_dev_deps())
}

CC_USAGE <- paste(
  "usage: Rscript exec/check_cell.R --cell <id>[,<id>...] [--cells-file FILE]",
  "         [--methods-file FILE] [--fit] [--S 200]",
  "exit status: 0 every cell passed, 1 a check failed, 2 usage error",
  sep = "\n")

CC_VALUE_FLAGS <- c("--cell", "--cells-file", "--methods-file", "--S")
CC_SWITCHES    <- c("--fit", "--help")

## Parse the command line. `--flag=value` and `--flag value` are the
## same. Returns a list, or stops with a usage message.
cc_args <- function(argv) {
  argv <- as.character(argv)
  norm <- character(0)
  for (a in argv) {
    if (grepl("^--[A-Za-z-]+=", a)) norm <- c(norm, sub("=.*$", "", a), sub("^[^=]*=", "", a))
    else norm <- c(norm, a)
  }
  flags <- grep("^--", norm, value = TRUE)
  unknown <- setdiff(flags, c(CC_VALUE_FLAGS, CC_SWITCHES))
  if (length(unknown))
    stop(sprintf("check_cell.R: unknown flag(s): %s\n%s",
                 paste(unknown, collapse = ", "), CC_USAGE))
  val <- function(f) {
    i <- match(f, norm)
    if (is.na(i)) return(NA_character_)
    if (i == length(norm)) stop(sprintf("check_cell.R: %s needs a value\n%s", f, CC_USAGE))
    norm[[i + 1L]]
  }
  cells <- val("--cell")
  if (!("--help" %in% norm) && (is.na(cells) || !nzchar(cells)))
    stop(sprintf("check_cell.R: --cell is required\n%s", CC_USAGE))
  S <- suppressWarnings(as.integer(val("--S")))
  list(cells = if (is.na(cells)) character(0)
               else Filter(nzchar, strsplit(cells, "[,+[:space:];]+")[[1L]]),
       cells_file = val("--cells-file"),
       methods_file = val("--methods-file"),
       fit = "--fit" %in% norm,
       S = if (is.na(S)) 200L else S,
       help = "--help" %in% norm)
}

## Check every requested cell; print each report. Returns the exit status.
cc_run <- function(a) {
  if (!is.na(a$cells_file)) .lb_push_cells(read_cells(a$cells_file))
  ## The methods of a methods file: `check_cell()` registers them for
  ## its own call, so the method table lists each one with `available`
  ## and `reason`.
  my <- if (!is.na(a$methods_file)) read_methods(a$methods_file) else NULL
  ## `--S` is the draw count of the short fit, over 4 chains.
  res <- lapply(a$cells, function(id)
    check_cell(id, methods = my, fit = a$fit, chains = 4L,
               iter_sampling = max(1L, a$S %/% 4L)))
  for (r in res) print(r)
  ok <- vapply(res, function(r) isTRUE(r$ok), logical(1))
  lb_log("check_cell.R: %d of %d cell(s) passed%s", sum(ok), length(ok),
         if (all(ok)) "" else sprintf("; FAILED: %s",
                                      paste(a$cells[!ok], collapse = ", ")))
  if (all(ok)) 0L else 1L
}

if (!.cc_sourcing) {
  .a <- tryCatch(cc_args(commandArgs(trailingOnly = TRUE)),
                 error = function(e) { cat(conditionMessage(e), "\n", sep = ""); NULL })
  if (is.null(.a)) quit(status = 2L)
  if (isTRUE(.a$help)) {
    cat(CC_USAGE, "\n", sep = "")
    quit(status = 0L)
  }
  .status <- tryCatch(cc_run(.a), error = function(e) {
    lb_log("check_cell.R: FAILED: %s", gsub("[\r\n]+", " ", conditionMessage(e)))
    1L
  })
  quit(status = as.integer(.status))
}
