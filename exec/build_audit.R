#!/usr/bin/env Rscript
## build_audit.R --- build the unified audit table and render the report.
##
## One command builds the table, the report and the drift table:
##
##   audit_table()      -> <out>/audit_table.rds
##   audit_report_md()  -> <out>/audit_report.md
##   reference_drift()  -> <out>/reference_drift_table.rds   (--drift)
##
## Every rule is in `R/audit.R` and `R/audit_report.R`. This script
## only parses flags, calls them, writes the files and decides the exit
## status.
##
## Usage:
##   Rscript exec/build_audit.R [--root DIR] [--out DIR] [--cells a,b,...]
##       [--methods a,b,...] [--S 4000] [--ref-S 16000] [--drift]
##       [--md FILE] [--dry-run] [--quiet] [--cells-file FILE]
##       [--methods-file FILE]
##
## Flags, all optional:
##
##   --root DIR     results root, default `lb_config()$refs_root`
##   --out DIR      output directory, default the root
##   --cells a,b    cells to score, default every registry cell that
##                  declares a reference (the three `verbagg_m*` cells
##                  declare none, so they are not requested)
##   --methods a,b  methods to score, default every method the sweeps
##                  carry
##   --S N[,N...]   method draw count(s), default 4000; a list (`4000,16000`
##                  or `4000+16000`, the form `sbatch --export` needs)
##                  writes one table with the rows of every S
##   --ref-S N      reference draw count, default 16000 (the canonical
##                  reference S)
##   --drift        also write `reference_drift_table.rds` and add the
##                  drift section to the report
##   --md FILE      report path, default `<out>/audit_report.md`
##   --arm-priority t,u  tags preferred before the default `LB_ARM_PRIORITY`
##                  when several arms carry a method; `pred` scores the
##                  bias-predictor validation arms (20 reps)
##   --dry-run      plan and render, write nothing under `--out`
##   --quiet        no per-cell progress lines
##   --cells-file FILE  register the `model_entry()` cells of FILE
##                  (`read_cells()`) before anything else, so
##                  `--cells` can name them and the default cell set
##                  includes those that declare a reference
##   --methods-file FILE  register the `method_entry()` methods of FILE
##                  (`read_methods()`), so the audit scores them next to
##                  the built-in methods, each with its own `flag` rule.
##                  The entries add their ids to the scored set;
##                  `--methods` restricts it. With both flags the audit
##                  scores the ids of `--methods` and the methods of the
##                  file
##
## Exit status:
##
##   0  every requested cell produced rows
##   2  PARTIAL: at least one requested cell produced no row (no
##      reference, or no sweep on disk), and the table is not empty
##   1  the table is empty, or the build raised
##
## `--dry-run` runs the same code path and writes into a temporary
## directory instead of `--out`, so the dry run also tests the write
## path. Nothing appears under `--out`.
##
## Every `.rds` goes through `safe_saveRDS()`, which refuses to follow a
## symlink and refuses to write inside a protected tree. The table keeps
## its `provenance` attribute, and the script prints it.
##
## The script defines its functions first and runs `ba_run()` at the end,
## unless `LB_SOURCING_FOR_TEST` is TRUE in the calling environment
## (`tests/testthat/test-audit-report.R`).

.lb_sourcing <- isTRUE(tryCatch(get("LB_SOURCING_FOR_TEST", inherits = TRUE),
                                error = function(e) FALSE))

if (!.lb_sourcing) {
  options(loobench.root = ".")
  suppressPackageStartupMessages(devtools::load_all(".", quiet = TRUE))
}

## ── Small helpers ──────────────────────────────────────────────────────

`%or%` <- function(a, b)
  if (is.null(a) || length(a) == 0L || is.na(a[[1L]])) b else a

BA_USAGE <- paste(
  "usage: Rscript exec/build_audit.R [--root DIR] [--out DIR] [--cells a,b]",
  "         [--methods a,b] [--S 4000] [--ref-S 16000] [--drift]",
  "         [--md FILE] [--dry-run] [--quiet] [--arm-priority tag,tag]",
  "         [--cells-file FILE] [--methods-file FILE]",
  "exit status: 0 every requested cell scored, 2 some cell skipped, 1 empty",
  sep = "\n")

## `a,b`, `a+b`, `a;b` and `a b` all separate ids. `sbatch --export`
## needs the `+` form, and the Makefile uses it.
ba_split_ids <- function(x) {
  if (is.null(x) || !length(x) || is.na(x[[1L]]) || !nzchar(x[[1L]]))
    return(NULL)
  out <- strsplit(as.character(x[[1L]]), "[,+[:space:];]+")[[1L]]
  out <- out[nzchar(out)]
  if (!length(out)) NULL else out
}

ba_int <- function(x, flag) {
  v <- suppressWarnings(as.integer(x))
  if (length(v) != 1L || is.na(v))
    stop(sprintf("build_audit.R: %s must be an integer, got '%s'", flag, x))
  v
}

ba_args <- function(args) {
  get1 <- function(flag, default) {
    i <- match(flag, args)
    if (is.na(i) || i == length(args)) default else args[[i + 1L]]
  }
  root <- get1("--root", lb_config()$refs_root)
  list(root = root,
       out = get1("--out", root),
       cells = ba_split_ids(get1("--cells", NA_character_)),
       methods = ba_split_ids(get1("--methods", NA_character_)),
       ## `--S 4000,16000` scores each method S and writes one table.
       S = vapply(strsplit(as.character(get1("--S", 4000L)), "[,+]")[[1L]],
                  ba_int, integer(1), flag = "--S", USE.NAMES = FALSE),
       ref_S = ba_int(get1("--ref-S", 16000L), "--ref-S"),
       drift = "--drift" %in% args,
       md = get1("--md", NA_character_),
       dry_run = "--dry-run" %in% args,
       quiet = "--quiet" %in% args,
       arm_priority = ba_split_ids(get1("--arm-priority", NA_character_)),
       cells_file = get1("--cells-file", NA_character_),
       methods_file = get1("--methods-file", NA_character_))
}

## The `methods` argument of the build: the ids of `--methods` and the
## entries of `--methods-file`, in one list.
## `.lb_audit_methods_arg()` reads that form as `build_audit()` does:
## the ids restrict the scored set, the entries add their methods to it.
## Without `--methods-file` the value is the ids alone (`NULL` without
## `--methods`), which keeps the meaning of a character vector.
ba_methods <- function(a) {
  if (is.null(a$methods_file) || is.na(a$methods_file)) return(a$methods)
  my <- read_methods(a$methods_file)
  out <- c(as.list(a$methods), unname(my))
  attr(out, "file") <- attr(my, "file")
  out
}

## The script's names for the package functions (`R/audit_build.R`);
## `tests/testthat/test-audit-report.R` sources this file and calls them.
ba_default_cells <- function() .lb_audit_default_cells()
ba_run <- function(...) .lb_build_audit(...)

if (!.lb_sourcing) {
  .argv <- commandArgs(trailingOnly = TRUE)
  if ("--help" %in% .argv) {
    cat(BA_USAGE, "\n", sep = "")
    quit(status = 0L)
  }
  .a <- ba_args(.argv)
  .res <- tryCatch({
    if (!is.na(.a$cells_file)) .lb_push_cells(read_cells(.a$cells_file))
    ## The methods of the caller are registered for the whole build, as
    ## `build_audit()` registers them; `.ma$ids` is the restriction.
    .ma <- .lb_audit_methods_arg(ba_methods(.a), "build_audit.R")
    ba_run(root = .a$root, out = .a$out, cells = .a$cells,
           methods = .ma$ids, S = .a$S, ref_S = .a$ref_S,
           drift = .a$drift, md = .a$md, dry_run = .a$dry_run,
           quiet = .a$quiet, arm_priority = .a$arm_priority)
    },
    error = function(e) {
      lb_log("build_audit.R: FAILED: %s", gsub("[\r\n]+", " ",
                                               conditionMessage(e)))
      list(status = 1L)
    })
  quit(status = as.integer(.res$status))
}
