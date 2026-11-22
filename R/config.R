## config.R --- runtime settings, logging, and package-file lookup.
##
## The package reads every environment variable in this file and nowhere
## else. `R/worker.R` and the estimator modules do not call
## `Sys.getenv()`. Methods are registry entries. Only locations and the
## site name come from the environment.

## ── Settings ──────────────────────────────────────────────────────────

#' Runtime settings
#'
#' Resolves the settings the package needs from the environment,
#' with the defaults listed under the return value. Call it once and
#' pass the result down; never read `Sys.getenv()` in worker or
#' estimator code.
#'
#' @return A list with
#'   \describe{
#'     \item{`protected_roots`}{directories that loobench must never
#'       write into, e.g. a read-only results tree of another project.
#'       From `LOOBENCH_PROTECTED_ROOTS`, a `:`-separated list; empty
#'       parts are dropped and each part is path-expanded. Default
#'       `character(0)`. [safe_saveRDS()] and [write_sweep_manifest()]
#'       refuse a destination inside one of them.}
#'     \item{`refs_root`}{results root, the directory of all sweep
#'       directories, from `REFS_ROOT`, default `refs_loobench`. Never
#'       `refs/`.}
#'     \item{`site`}{`local` or the name of a built-in site, from `LOOBENCH_SITE`,
#'       default `local`.}
#'     \item{`site_dir`}{a directory of site files `<name>.R`, from
#'       `LOOBENCH_SITE_DIR`, path-expanded; default `""` (none). A
#'       file there is a built-in site: `--site <name>` and
#'       `read_site("<name>")` find it, before the files in
#'       `inst/sites/`.}
#'     \item{`site_file`}{a site file ([read_site()]) for
#'       `exec/run_sweep.R` when no `--site` or `--site-file` is given,
#'       from `LOOBENCH_SITE_FILE`, path-expanded; default `""` (none).
#'       Setting it together with `LOOBENCH_SITE` is an error in
#'       `exec/run_sweep.R`.}
#'     \item{`daemon_log_dir`}{directory for the stdout and stderr of
#'       the SLURM daemons, from `LOOBENCH_DAEMON_LOG_DIR`, default
#'       `logs/daemons` (relative to the master's working directory,
#'       the package root). Each daemon writes
#'       `<daemon_log_dir>/<job_name>/<jobid>.out`. `""` turns the logs
#'       off: SLURM then writes `slurm-<jobid>.out` in the working
#'       directory, and the daemon's own output is discarded. On a
#'       cluster with a small home quota, a directory on the scratch
#'       file system keeps the logs out of that quota; they use one
#'       inode for each daemon job.}
#'   }
#' @export
#' @examples
#' cfg <- lb_config()
#' cfg$refs_root
lb_config <- function() {
  list(
    protected_roots    = .lb_split_roots(Sys.getenv("LOOBENCH_PROTECTED_ROOTS", "")),
    refs_root          = Sys.getenv("REFS_ROOT", "refs_loobench"),
    site               = Sys.getenv("LOOBENCH_SITE", "local"),
    ## The value of `LOOBENCH_SITE` as it is: `""` when the variable is
    ## not set. `site` applies the default, so it cannot say whether the
    ## variable is set, and two callers need that
    ## (`parse_sweep_args()`, `lb_doctor()`).
    site_env           = Sys.getenv("LOOBENCH_SITE", ""),
    site_file          = path.expand(Sys.getenv("LOOBENCH_SITE_FILE", "")),
    site_dir           = path.expand(Sys.getenv("LOOBENCH_SITE_DIR", "")),
    ## The account name that `squeue -u` and `scancel -u` take, and the
    ## CmdStan path of the environment (`lb_doctor()`); `""` when
    ## neither is set.
    user               = Sys.getenv("USER", ""),
    cmdstan            = path.expand(Sys.getenv("CMDSTAN", "")),
    ## A source checkout of `posterior` (`POSTERIOR_DIR`); `""` uses the
    ## installed package.
    posterior_dir      = path.expand(Sys.getenv("POSTERIOR_DIR", "")),
    ## `iwmm` (topipa/iwmm) runs the expectation-only moment matching of
    ## `brute_mm` (`R/est_bridge.R`). It is not on CRAN, so the
    ## daemons `load_all()` a checkout (`IWMM_DIR`); `""` uses an
    ## installed copy. `brute_mm` stops with an error when the package is
    ## not available on a daemon.
    iwmm_dir           = path.expand(Sys.getenv("IWMM_DIR", "")),
    daemon_log_dir     = path.expand(Sys.getenv("LOOBENCH_DAEMON_LOG_DIR",
                                                "logs/daemons")))
}

## `a:b::c` -> c("a", "b", "c"), path-expanded; "" -> character(0).
.lb_split_roots <- function(x) {
  parts <- strsplit(x, ":", fixed = TRUE)[[1L]]
  parts <- parts[nzchar(parts)]
  if (!length(parts)) return(character(0))
  path.expand(parts)
}

#' Load the development dependencies from source
#'
#' The `posterior` development source must be loaded before anything
#' else, because it installs under a name that a CRAN copy could shadow.
#' This loads it (and `iwmm`) with `devtools::load_all()` from the paths
#' in [lb_config()], skipping a path that does not exist (a plain
#' `library()` then applies later). Call it once at the start of every
#' `exec/` script and inside the worker on a daemon.
#'
#' It loads the checkouts with `export_imports = FALSE`: the functions
#' that a dependency imports stay inside its namespace and are not put on
#' the search path, where they could mask base functions in every
#' script. The exports of the packages stay attached.
#'
#' @param quiet passed to `devtools::load_all()`.
#' @return Invisibly, a named logical vector: which sources were loaded.
#' @export
lb_load_dev_deps <- function(quiet = TRUE) {
  dirs <- .lb_dev_dep_dirs(lb_config())
  loaded <- vapply(names(dirs), function(nm) {
    d <- dirs[[nm]]
    if (!file.exists(file.path(d, "DESCRIPTION"))) return(FALSE)
    devtools::load_all(d, quiet = quiet, export_imports = FALSE)
    TRUE
  }, logical(1))
  invisible(loaded)
}

## The source commit of each checkout that `lb_load_dev_deps()` loads,
## for the sweep manifest and the run_sweep banner. The manifest records
## the commit of each checkout (iwmm included) that a sweep used.
##
##   deployed copy (cluster)      first line of `.lb_source_sha`, which
##                                the deploy step writes after a
##                                verified copy
##   git checkout                 short HEAD SHA; "-dirty" when a
##                                tracked file differs from HEAD
##   neither                      "unknown"
##   no DESCRIPTION               NA (the installed package is used)
##
## The stamp comes first. A deployed copy can hold a stale `.git` from an
## old clone: rsync excludes `.git`, so `--delete` never removes it. Git
## then reports the HEAD of that clone with "-dirty", not the deployed
## commit.
.lb_dev_dep_sources <- function(cfg = lb_config()) {
  vapply(.lb_dev_dep_dirs(cfg), .lb_source_sha, character(1))
}

## The development checkouts, by package name; the one list that
## `lb_load_dev_deps()`, `.lb_dev_dep_sources()` and `METHOD_DEV_DEPS`
## follow.
.lb_dev_dep_dirs <- function(cfg = lb_config())
  c(posterior = cfg$posterior_dir, iwmm = cfg$iwmm_dir)

.lb_source_sha <- function(dir) {
  if (!file.exists(file.path(dir, "DESCRIPTION"))) return(NA_character_)
  stamp <- file.path(dir, ".lb_source_sha")
  if (file.exists(stamp)) {
    ln <- trimws(readLines(stamp, n = 1L, warn = FALSE))
    if (length(ln) && nzchar(ln)) return(ln)
  }
  if (file.exists(file.path(dir, ".git"))) {
    sha <- .lb_git_out(dir, c("rev-parse", "--short=12", "HEAD"))
    if (length(sha) && is.null(attr(sha, "status")) && nzchar(sha[[1L]])) {
      st <- .lb_git_out(dir, c("status", "--porcelain", "--untracked-files=no"))
      flag <- if (!is.null(attr(st, "status"))) "-status-unknown" else
        if (length(st)) "-dirty" else ""
      return(paste0(sha[[1L]], flag))
    }
  }
  "unknown"
}

## The stdout lines of `git -C dir <args>`; character(0) when git is
## missing. A non-zero exit keeps R's "status" attribute.
.lb_git_out <- function(dir, args) {
  suppressWarnings(tryCatch(
    system2("git", c("-C", shQuote(dir), args), stdout = TRUE, stderr = FALSE),
    error = function(e) character(0)))
}

## The development checkouts that a set of methods calls: the
## `dev_deps` of their registry entries, a composite through its
## components. Unknown ids contribute nothing.
.lb_methods_dev_deps <- function(methods) {
  ids <- unique(unlist(lapply(methods, function(m) {
    e <- .lb_find_method(m)
    if (is.null(e)) character(0)
    else if (identical(e$kind, "composite")) c(m, e$components) else m
  }), use.names = FALSE))
  sort(unique(unlist(lapply(ids, function(m) .lb_find_method(m)$dev_deps),
                     use.names = FALSE)))
}

## Output of one rep in a sweep directory: the per-rep file
## `<cell>_rep<NNN>.rds` or the checkpoint directory
## `<cell>_rep<NNN>_folds`. The resume checks of a launch use it to see
## whether a directory already holds output. A sidecar
## (`<cell>_rep<NNN>_ij.rds`, `<cell>_rep<NNN>_fitdiag.rds`) is not
## output of this kind: the pattern ends at `.rds` after the digits.
LB_REP_OUTPUT_PATTERN <- "_rep[0-9]+(\\.rds|_folds)$"

## A launch into a directory that already holds output, compared with
## the commits of the checkouts that the cell's methods call. Returns
## `list(error, warning)`, each NULL or one message:
##
##   * error: the manifest of the directory records another commit of a
##     declared checkout. A resume would mix two versions in one
##     directory.
##   * warning: the manifest records no commit for a declared checkout,
##     so the version of the existing output is not known. The launch
##     continues, and its manifest records the commit for later launches.
##
## `current` is `.lb_dev_dep_sources()` of this launch.
lb_dev_dep_conflict <- function(dir, cell, methods, current) {
  none <- list(error = NULL, warning = NULL)
  deps <- .lb_methods_dev_deps(methods)
  if (!length(deps) || !dir.exists(dir)) return(none)
  if (!length(list.files(dir, pattern = LB_REP_OUTPUT_PATTERN))) return(none)
  mf <- file.path(dir, "_sweep_manifest.json")
  old <- if (file.exists(mf))
           tryCatch(jsonlite::read_json(mf, simplifyVector = TRUE),
                    error = function(e) NULL)
  rec <- old$dev_deps %||% list()
  val <- function(x, k) {
    v <- x[[k]]
    if (is.null(v) || !length(v) || is.na(v[[1L]])) NA_character_ else as.character(v[[1L]])
  }
  unknown <- Filter(function(k) is.null(rec[[k]]), deps)
  differ <- Filter(function(k) !is.null(rec[[k]]) &&
                     !identical(val(rec, k), val(current, k)), deps)
  out <- none
  if (length(differ))
    out$error <- sprintf(paste0("%s: %s already holds output made with another ",
                                "commit of %s. A resume would mix two versions in ",
                                "one directory; use another tag."),
                         cell, dir,
                         paste(sprintf("%s %s -> %s", differ,
                                       vapply(differ, function(k) val(rec, k), character(1)),
                                       vapply(differ, function(k) val(current, k), character(1))),
                               collapse = "; "))
  if (length(unknown))
    out$warning <- sprintf(paste0("%s: the manifest of %s records no commit of %s; ",
                                  "the version of its existing output is not known"),
                           cell, dir, paste(unknown, collapse = ", "))
  out
}

## ── Logging ───────────────────────────────────────────────────────────

#' Log a formatted line
#'
#' The package's only formatted-output call: `cat(sprintf(...))` with a
#' `[loobench] ` prefix and a trailing newline.
#'
#' @param fmt `sprintf()` format string.
#' @param ... values for `fmt`.
#' @return `invisible(NULL)`, called for the side effect.
#' @export
#' @examples
#' lb_log("fitting %s rep %d", "sleep", 1L)
lb_log <- function(fmt, ...) {
  cat(sprintf("[loobench] %s\n", sprintf(fmt, ...)))
  invisible(NULL)
}

## ── Package files ─────────────────────────────────────────────────────

#' Path to a file shipped in `inst/`
#'
#' `system.file()` when the package is installed; the source-tree
#' `inst/` path when it is not (`devtools::load_all()` from a directory
#' other than the package root, `Rscript tools/*.R`). The source root is
#' `getOption("loobench.root", ".")`, so a script that runs elsewhere can
#' point at the checkout without a path-finding dependency.
#'
#' The path is returned whether or not it exists: callers guard with
#' `file.exists()` and report the resolved path in the error.
#'
#' @param ... path components below `inst/`, e.g. `"stan"`,
#'   `"sleep_brms_w.stan"`.
#' @return A single file path.
#' @export
#' @examples
#' lb_path("manifest", "sweeps.csv")
lb_path <- function(...) {
  p <- system.file(..., package = "loobench")
  if (nzchar(p)) return(p)
  file.path(getOption("loobench.root", "."), "inst", ...)
}
