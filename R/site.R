## site.R --- SLURM site definitions: `site_entry()`, `read_site()` and
## the built-in sites.
##
## A site says how a daemon job starts on one cluster: the `#SBATCH`
## lines beyond the job size, the shell lines that make R and CmdStan
## available, the R library, the CmdStan path and the per-job temporary
## directory. `.lb_cluster_preamble()` (`R/cluster.R`) turns a site into
## the sbatch preamble of every daemon.
##
## The built-in sites are the site files `<name>.R` in the directory
## `LOOBENCH_SITE_DIR` and below `inst/sites/` of the checkout, read with
## the same reader as a user's site file. The package ships none: a user
## or a checkout adds the files of its own clusters. A site file can take
## values from the environment (`Sys.getenv()`). The site `local` has no
## file: it runs the daemons on this machine and needs no preamble.

## The directories of the built-in sites, in the order of the lookup.
.lb_site_dirs <- function() {
  d <- c(lb_config()$site_dir, lb_path("sites"))
  d[nzchar(d) & dir.exists(d)]
}

## The built-in site names: one per file `<name>.R` in `.lb_site_dirs()`.
.lb_builtin_sites <- function() {
  f <- unlist(lapply(.lb_site_dirs(), list.files, pattern = "\\.R$"),
              use.names = FALSE)
  sort(unique(sub("\\.R$", "", f)))
}

## The file of a built-in site: the first directory that has it.
.lb_site_path <- function(name) {
  f <- file.path(.lb_site_dirs(), paste0(name, ".R"))
  f[file.exists(f)][1L]
}

## The site names that need no site file: the built-in sites and
## `local`.
.lb_sweep_sites <- function() c(.lb_builtin_sites(), "local")

#' Describe a SLURM site
#'
#' A site says how loobench starts a daemon job on one SLURM cluster.
#' [cluster_config_for()] turns it into the sbatch preamble of each
#' daemon. Write it in a site file and read it with [read_site()], or
#' make it in R and pass it as `site` to [run_sweep()].
#'
#' The preamble of a daemon has, in this order:
#'
#' 1. `#SBATCH` lines: `--job-name`, `--account` and `--partition` when
#'    they are not `""`, `--time`, `--mem`, `--cpus-per-task`,
#'    `--output` (the daemon log), then one line per `extra_sbatch`
#'    value;
#' 2. `set -e -o pipefail`;
#' 3. the `shell_setup` lines;
#' 4. `export R_LIBS=<rlibs>` when `rlibs` is not `""`;
#' 5. one thread each for BLAS and OpenMP, and the walltime-guard switch;
#' 6. the locations of [lb_config()], `CMDSTAN` when a path is set,
#'    and `LOOBENCH_SITE=<name>`;
#' 7. when `tmpdir` is not `""`: `export TMPDIR=<tmpdir>`, `mkdir -p`,
#'    and traps that remove the directory when the job ends, also on
#'    SIGTERM.
#'
#' @param name Site name: a letter, then letters, digits, `_`, `.` or
#'   `-`. The daemons see it as `LOOBENCH_SITE`. `"local"` is reserved.
#' @param shell_setup Shell lines that the job runs before R starts,
#'   one line per element. They make R and CmdStan available on a
#'   compute node, for example `"source /etc/profile"` and a
#'   `"module load ..."` line. The job runs them with `/bin/sh`.
#' @param account,partition SLURM `--account` and `--partition`; `""`
#'   gives no line.
#' @param extra_sbatch Further `sbatch` options, one per element, for
#'   example `"--qos=normal"`. Each element gives one `#SBATCH` line.
#' @param rlibs The R library tree of the daemons (`R_LIBS`); `""` gives
#'   no line.
#' @param cmdstan The CmdStan path of the daemons (`CMDSTAN`); `""`
#'   leaves the choice to cmdstanr. The `cmdstan` argument of
#'   [run_sweep()] takes precedence.
#' @param tmpdir A per-job temporary directory, for example
#'   `"/tmp/${USER}_${SLURM_JOB_ID}"`. The shell expands it when the job
#'   starts, so give it without quotes. `""` keeps the `TMPDIR` that
#'   SLURM gives. Use it on a cluster where SLURM does not give a per-job
#'   `TMPDIR`: the fits write cache files there.
#' @return An object of class `lb_site`.
#' @seealso [read_site()], [cluster_config_for()]
#' @export
#' @examples
#' s <- site_entry("mycluster",
#'                 shell_setup = c("source /etc/profile", "module load r"),
#'                 account = "myproject", partition = "batch",
#'                 extra_sbatch = "--qos=normal")
#' s
site_entry <- function(name, shell_setup = character(0), account = "",
                       partition = "", extra_sbatch = character(0), rlibs = "",
                       cmdstan = "", tmpdir = "") {
  one <- function(x, what) {
    if (!is.character(x) || length(x) != 1L || is.na(x))
      stop(sprintf("site_entry(): %s must be one string", what), call. = FALSE)
    if (grepl("[\r\n]", x))
      stop(sprintf("site_entry(): %s must not contain a line break", what),
           call. = FALSE)
    x
  }
  lines <- function(x, what) {
    if (is.null(x)) return(character(0))
    if (!is.character(x) || anyNA(x))
      stop(sprintf("site_entry(): %s must be a character vector", what), call. = FALSE)
    if (any(grepl("[\r\n]", x)))
      stop(sprintf("site_entry(): %s: one line per element, without line breaks",
                   what), call. = FALSE)
    x
  }
  name <- one(name, "name")
  if (!grepl("^[A-Za-z][A-Za-z0-9_.-]*$", name))
    stop(paste0("site_entry(): name must start with a letter and have only ",
                "letters, digits, '_', '.' and '-'"), call. = FALSE)
  if (identical(name, "local"))
    stop(paste0("site_entry(): the name \"local\" is reserved for daemons on ",
                "this machine; choose another name"), call. = FALSE)
  for (f in c("account", "partition")) {
    v <- one(get(f), f)
    if (grepl("[[:space:]]", v))
      stop(sprintf("site_entry(): %s must not contain white space", f), call. = FALSE)
  }
  extra_sbatch <- lines(extra_sbatch, "extra_sbatch")
  bad <- extra_sbatch[!startsWith(extra_sbatch, "-")]
  if (length(bad))
    stop(sprintf(paste0("site_entry(): extra_sbatch: give sbatch options such as ",
                        "\"--qos=normal\", without \"#SBATCH\"; got %s"),
                 paste(shQuote(bad), collapse = ", ")), call. = FALSE)
  structure(list(name = name, shell_setup = lines(shell_setup, "shell_setup"),
                 account = account, partition = partition,
                 extra_sbatch = extra_sbatch, rlibs = one(rlibs, "rlibs"),
                 cmdstan = one(cmdstan, "cmdstan"), tmpdir = one(tmpdir, "tmpdir")),
            class = "lb_site")
}

#' Read a site file
#'
#' A site file is R code that assigns a [site_entry()] result to `site`.
#' It runs in an environment that has the base R functions and
#' [site_entry()], and nothing else. `Sys.getenv()` is a base function,
#' so a site file can take a value from the environment.
#'
#' The built-in sites are the site files `<name>.R` in the directory
#' `LOOBENCH_SITE_DIR` ([lb_config()]) and in `inst/sites/` of the
#' package source; `read_site("<name>")` reads one. The package ships
#' no built-in site. `inst/examples/site_slurm.R` is an example site
#' file.
#'
#' @param path Path of the site file, or the name of a built-in site.
#' @return An object of class `lb_site` (see [site_entry()]), with the
#'   attribute `file` (the absolute path of the site file).
#' @seealso [site_entry()], [run_sweep()]
#' @export
#' @examples
#' read_site(lb_path("examples", "site_slurm.R"))
#' f <- tempfile(fileext = ".R")
#' writeLines(c('site <- site_entry("mycluster",',
#'              '  shell_setup = c("source /etc/profile", "module load r"),',
#'              '  account = "myproject")'), f)
#' read_site(f)$account
read_site <- function(path) {
  if (!is.character(path) || length(path) != 1L || is.na(path) || !nzchar(path))
    stop("read_site(): path must be one file path or a built-in site name",
         call. = FALSE)
  if (path %in% .lb_builtin_sites() && !file.exists(path))
    path <- .lb_site_path(path)
  if (!file.exists(path))
    stop(sprintf("read_site(): site file not found: %s", path), call. = FALSE)
  path <- normalizePath(path, mustWork = TRUE)
  env <- new.env(parent = baseenv())
  assign("site_entry", site_entry, envir = env)
  tryCatch(sys.source(path, envir = env, keep.source = FALSE),
           error = function(e)
             stop(sprintf("site file %s: %s", path, conditionMessage(e)),
                  call. = FALSE))
  s <- get0("site", envir = env, inherits = FALSE)
  if (!inherits(s, "lb_site"))
    stop(sprintf("site file %s: the file must assign a site_entry() result to `site`",
                 path), call. = FALSE)
  attr(s, "file") <- path
  s
}

## The `site` argument of the sweep functions and of
## `cluster_config_for()`: a site name (`.lb_sweep_sites()`) or an
## `lb_site` object. Returns the name and the site object; the object is
## NULL for `local` and for an unchecked built-in name (it is read when
## the preamble is built, so an environment override set later still
## applies).
#' @noRd
.lb_site_arg <- function(site, who = "site") {
  if (inherits(site, "lb_site")) return(list(name = site$name, def = site))
  sites <- .lb_sweep_sites()
  if (is.character(site) && length(site) == 1L && !is.na(site) &&
      site %in% sites)
    return(list(name = site, def = NULL))
  got <- if (is.character(site) && length(site) == 1L) sprintf("'%s'", site)
         else sprintf("an object of class %s", class(site)[1L])
  stop(sprintf("%s must be one of %s, or a site_entry() / read_site() result; got %s",
               who, paste(sites, collapse = ", "), got), call. = FALSE)
}

#' @export
print.lb_site <- function(x, ...) {
  show <- function(v) if (!length(v)) "-" else if (length(v) == 1L && !nzchar(v)) "-"
                      else paste(v, collapse = "\n               ")
  cat(sprintf("loobench site: %s\n", x$name))
  if (!is.null(attr(x, "file"))) cat(sprintf("  file         %s\n", attr(x, "file")))
  for (f in c("account", "partition", "extra_sbatch", "shell_setup", "rlibs",
              "cmdstan", "tmpdir"))
    cat(sprintf("  %-12s %s\n", f, show(x[[f]])))
  invisible(x)
}
