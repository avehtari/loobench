## cluster.R --- the sbatch preamble every daemon runs and the bootstrap
## expression every task runs first.
##
## A method is a registry entry (`R/registry_methods.R`), so a daemon needs
## no method setting from the environment. What a daemon does need is
## the locations of [lb_config()], and the preamble exports those. With
## no method flags, a flag that is not exported to a SLURM daemon (and
## so has no effect there, without an error) cannot occur.
##
## The site values (account, partition, shell lines, R library, CmdStan,
## temporary directory) are a site entry (`R/site.R`). A built-in site
## is a site file `inst/sites/<name>.R` of the checkout; it reads its
## environment overrides itself.
##
## `Sys.getenv()` outside `R/config.R`: this file is the one documented
## exception, for the daemon's own SLURM identity ([slurm_job_id()],
## [daemon_end_time()], [wallguard_selfcancel()]). Nothing here reads a
## method setting from the environment: methods are registry data.

## The site entry of a `site` argument: an `lb_site` object as it is, a
## built-in name through its site file. `local` has no preamble.
#' @noRd
.lb_site_def <- function(site) {
  s <- .lb_site_arg(site)
  if (!is.null(s$def)) return(s$def)
  if (identical(s$name, "local"))
    stop("the site local runs the daemons on this machine and has no sbatch preamble",
         call. = FALSE)
  read_site(s$name)
}

## ── Preamble ──────────────────────────────────────────────────────────

## One `export` line per entry of a named character vector, dropping
## empty values. Values are quoted, so a path with a space stays intact.
.lb_export_lines <- function(vals, indent = "  ") {
  vals <- vals[nzchar(vals) & !is.na(vals)]
  if (!length(vals)) return("")
  paste(sprintf("%sexport %s=%s", indent, names(vals), shQuote(vals)),
        collapse = "\n")
}

## The environment a daemon needs to resolve the same paths as the
## master: the locations of `lb_config()` plus the site name, plus
## CMDSTAN when one is pinned and the master's `R_LIBS_USER` when set.
## The protected roots are joined with ":" (the `LOOBENCH_PROTECTED_ROOTS`
## syntax); with none set the value is "" and `.lb_export_lines()` drops
## the line. This is the whole export block: a method is a registry
## entry, so no method flag is exported (see the file header).
.lb_config_exports <- function(site, cmdstan = "", r_libs_user = NULL) {
  cfg <- lb_config()
  if (is.null(r_libs_user)) r_libs_user <- Sys.getenv("R_LIBS_USER", "")
  c(CMDSTAN            = cmdstan,
    R_LIBS_USER        = r_libs_user,
    LOOBENCH_PROTECTED_ROOTS = paste(cfg$protected_roots, collapse = ":"),
    POSTERIOR_DIR      = cfg$posterior_dir,
    IWMM_DIR           = cfg$iwmm_dir,
    REFS_ROOT          = cfg$refs_root,
    LOOBENCH_SITE      = site)
}

#' The sbatch preamble of one site
#'
#' The body of [cluster_config_for()], separated so it can be inspected
#' and tested without `mirai`. The line order is in [site_entry()]. The
#' site gives the `#SBATCH` account, partition and extra lines, the
#' shell setup lines, `R_LIBS`, `CMDSTAN` and the temporary directory.
#'
#' The temporary directory block (a site with `tmpdir`): a per-job `TMPDIR` with an
#' EXIT `trap` that removes it (per-rep cache files otherwise fill the
#' `/home` quota) and logs one `[job] removed` line. A TERM `trap` exits
#' the shell, so the EXIT trap also runs when SLURM or the walltime
#' guard (`.lb_retire_daemon()`) ends the job with SIGTERM; `dash` would
#' otherwise skip it. A site without a per-job `/tmp` container keeps
#' the directory on the node when the trap is skipped.
#'
#' Every site sets the three BLAS/OpenMP thread variables to 1 (a
#' multi-threaded BLAS deadlocks inside moment matching). Every site
#' also sets `WALLGUARD_SELFCANCEL=1`. With it, the walltime guard of
#' the worker cancels its own daemon, so that SIGKILL does not stop a
#' task. Only the sbatch template sets that variable, never a local
#' daemon. Thus a master that hosts daemons inside its own allocation
#' can never cancel itself.
#'
#' @param site The name of a built-in site, or a [site_entry()] object.
#' @param job_name SLURM `--job-name`. `count_slurm_jobs()` counts by it,
#'   so it must be unique per concurrent sweep.
#' @param time,mem,cpus SLURM `--time` (`"HH:MM:SS"`), `--mem`, and
#'   `--cpus-per-task`.
#' @param runtime Runtime options. `runtime$cmdstan` overrides the site's
#'   CmdStan path, `runtime$r_libs_user` the master's `R_LIBS_USER`.
#' @param output SLURM `--output` path of the daemon log (see
#'   `.lb_daemon_log_path()`), or `""` for no `--output` line (SLURM's
#'   default `slurm-<jobid>.out` in the working directory).
#' @param role `"daemon"` (one SLURM job per daemon) or `"allocation"`
#'   (one job that runs the master and its local daemons,
#'   [sweep_job_script()]). The allocation role adds `--nodes=1` and
#'   `--ntasks=1`, exports `LOOBENCH_SITE=local` and does not set
#'   `WALLGUARD_SELFCANCEL`: the local daemons inherit the environment
#'   of the job, and a daemon must never cancel the allocation of its
#'   own master.
#' @return A single string, the sbatch preamble.
#' @noRd
.lb_cluster_preamble <- function(site, job_name, time, mem, cpus,
                                 runtime = list(), output = "",
                                 role = c("daemon", "allocation")) {
  role <- match.arg(role)
  daemon <- identical(role, "daemon")
  sd <- .lb_site_def(site)
  cmdstan <- runtime$cmdstan
  if (is.null(cmdstan)) cmdstan <- sd$cmdstan
  exports <- .lb_export_lines(.lb_config_exports(if (daemon) sd$name else "local",
                                                 cmdstan, runtime$r_libs_user))
  cpus <- as.integer(cpus)
  has_output <- length(output) == 1L && !is.na(output) && nzchar(output)
  ## Every directive comes before the first command: sbatch ignores a
  ## directive after it.
  sbatch <- c(sprintf("#SBATCH --job-name=%s", job_name),
              if (nzchar(sd$account)) sprintf("#SBATCH --account=%s", sd$account),
              if (nzchar(sd$partition)) sprintf("#SBATCH --partition=%s", sd$partition),
              if (!daemon) c("#SBATCH --nodes=1", "#SBATCH --ntasks=1"),
              sprintf("#SBATCH --time=%s", time),
              sprintf("#SBATCH --mem=%s", mem),
              sprintf("#SBATCH --cpus-per-task=%d", cpus),
              if (has_output) sprintf("#SBATCH --output=%s", output),
              if (length(sd$extra_sbatch)) paste("#SBATCH", sd$extra_sbatch))
  setup <- c("set -e -o pipefail",
             sd$shell_setup,
             if (nzchar(sd$rlibs)) sprintf("export R_LIBS=%s", shQuote(sd$rlibs)),
             "export OMP_NUM_THREADS=1",
             "export OPENBLAS_NUM_THREADS=1",
             "export MKL_NUM_THREADS=1",
             "export OMP_PROC_BIND=false",
             "export GOMP_CPU_AFFINITY=",
             if (daemon) "export WALLGUARD_SELFCANCEL=1")
  ## `tmpdir` is not quoted: the shell expands `${USER}` and
  ## `${SLURM_JOB_ID}` when the job starts.
  tmp <- if (nzchar(sd$tmpdir))
    c(sprintf("export TMPDIR=%s", sd$tmpdir),
      "mkdir -p $TMPDIR",
      "trap 'rm -rf $TMPDIR; echo \"[job] removed $TMPDIR\"' EXIT",
      "trap 'exit 143' TERM")
  indent <- function(x) paste0("  ", x, "\n", collapse = "")
  ## The export lines carry their own indent; with no export the line
  ## stays empty.
  paste0("\n", indent(sbatch), indent(setup), exports, "\n",
         if (length(tmp)) indent(tmp) else "")
}

#' The SLURM `--output` path of the daemons of one sweep
#'
#' `<log_dir>/<job_name>/%j.out`, with `log_dir` made absolute against
#' the master's working directory, so the path does not depend on where
#' `sbatch` runs. The directory is created here: SLURM does not create
#' it, and a job whose `--output` directory is missing fails at start
#' without any log. When the directory cannot be created, or the path
#' has white space (`#SBATCH` has no quoting), the result is `""`. The
#' daemons then start without a log; the launch does not fail.
#'
#' A daemon task that fails reports one line to the master. The cause,
#' for example the compiler output above cmdstanr's "An error occured
#' during compilation!", is on the daemon's stdout. `mirai` discards
#' that output unless the daemon is launched with `output = TRUE`
#' (`.lb_respawn_tick()`). These logs keep it.
#'
#' @param job_name SLURM `--job-name`.
#' @param log_dir [lb_config()]`$daemon_log_dir`; `""` turns the logs off.
#' @return A single string, the `--output` value or `""`.
#' @noRd
.lb_daemon_log_path <- function(job_name, log_dir = lb_config()$daemon_log_dir) {
  if (length(log_dir) != 1L || is.na(log_dir) || !nzchar(log_dir)) return("")
  d <- file.path(log_dir, job_name)
  ## Checked twice: here, so no directory is created for a path that is
  ## then refused, and after normalizePath(), which adds the working
  ## directory to a relative path.
  has_space <- function(p) {
    if (!grepl("[[:space:]]", p)) return(FALSE)
    lb_log("daemon logs off: the path has white space: %s", p)
    TRUE
  }
  if (has_space(d)) return("")
  if (!dir.exists(d)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
  if (!dir.exists(d)) {
    lb_log("daemon logs off: cannot create %s", d)
    return("")
  }
  ## normalizePath() makes a path absolute only when it exists, hence
  ## after the dir.create().
  d <- normalizePath(d)
  if (has_space(d)) return("")
  file.path(d, "%j.out")
}

## ── Cluster config ────────────────────────────────────────────────────

#' `mirai` cluster configuration of one site
#'
#' The SLURM sites return a `mirai::cluster_config()` whose `options` is
#' the preamble of `.lb_cluster_preamble()`: `mirai` wraps it in an
#' `sbatch` heredoc, so every daemon is one SLURM job that starts in that
#' environment. `"local"` returns `NULL`, which is the master's signal to
#' host daemons in process with `mirai::daemons(n)`. Only `--test` and
#' short checks on this machine use it. Long sweeps run on a cluster.
#'
#' `time`, `mem` and `cpus` come from the cell's `resources` field
#' (`MODEL_REGISTRY`) or from the CLI. A running sweep can change them:
#' an edit of the controls file rebuilds the configuration through this
#' function, and the next `launch_remote()` submits with the new
#' options. Daemons that are already connected keep the old options
#' until they stop.
#'
#' @param site `"local"`, the name of a built-in site, or a [site_entry()] /
#'   [read_site()] object.
#' @param job_name SLURM `--job-name`; `count_slurm_jobs()` counts by it.
#' @param time SLURM walltime `"HH:MM:SS"`.
#' @param mem SLURM `--mem`, e.g. `"16G"`.
#' @param cpus SLURM `--cpus-per-task`.
#' @param runtime Runtime options; `runtime$cmdstan` and
#'   `runtime$r_libs_user` are read here.
#' @param log_dir Directory of the daemon logs, default
#'   [lb_config()]`$daemon_log_dir`. The SLURM sites create
#'   `<log_dir>/<job_name>/` and send each daemon's output to
#'   `<jobid>.out` there. `""` turns the logs off.
#' @return A `mirai::cluster_config()` list, or `NULL` for `"local"`.
#' @export
#' @examples
#' is.null(cluster_config_for("local", "lb", "04:00:00", "16G", 4L))
#' ex <- read_site(lb_path("examples", "site_slurm.R"))
#' cfg <- cluster_config_for(ex, "lb", "04:00:00", "16G", 4L, log_dir = "")
#' grepl("module load r", cfg$args[[1L]], fixed = TRUE)
#' my <- site_entry("mycluster", shell_setup = "module load r",
#'                  account = "myproject")
#' cfg <- cluster_config_for(my, "lb", "04:00:00", "16G", 4L, log_dir = "")
#' grepl("--account=myproject", cfg$args[[1L]], fixed = TRUE)
cluster_config_for <- function(site,
                               job_name = "loobench", time = "04:00:00",
                               mem = "16G", cpus = 4L, runtime = list(),
                               log_dir = lb_config()$daemon_log_dir) {
  s <- .lb_site_arg(site, "cluster_config_for(): site")
  if (is.null(s$def) && identical(s$name, "local")) return(NULL)
  mirai::cluster_config(
    command = "sbatch",
    options = .lb_cluster_preamble(s$def %||% s$name, job_name, time, mem, cpus,
                                   runtime,
                                   output = .lb_daemon_log_path(job_name, log_dir)))
}

## ── The daemon's own SLURM identity ───────────────────────────────────

#' The SLURM job id of the process that calls this
#'
#' `""` outside SLURM, so every caller does nothing outside a SLURM job.
#' Both spellings are read: SLURM sets `SLURM_JOB_ID`, and some job
#' scripts use `SLURM_JOBID`.
#'
#' It is in `R/cluster.R` because this file is the one documented
#' `Sys.getenv()` exception of the package (see the file header).
#' `R/master.R` and `R/worker.R` must not read the environment. A daemon
#' is the only process that knows its own job id, so the value is passed
#' from here into `runtime`, never the other way round.
#'
#' @return A single string; `""` when this process is not a SLURM job.
#' @export
#' @examples
#' nzchar(slurm_job_id())
slurm_job_id <- function() {
  id <- Sys.getenv("SLURM_JOB_ID", "")
  if (!nzchar(id)) id <- Sys.getenv("SLURM_JOBID", "")
  as.character(id)[1L]
}

#' The SLURM end time of this daemon's job, resolved once per process
#'
#' [run_task_on_daemon()] calls this before every task and passes the
#' result as `runtime$slurm_end_time`; `.lb_slurm_time_left()`
#' (`R/worker.R`) also reads through it, so no daemon calls `squeue`
#' per fold. An `squeue -j` call before every fold of every daemon
#' (~280 daemons) loads the SLURM controller. Each call blocks its fold
#' until the SLURM controller answers (up to 653 s when the SLURM
#' controller is loaded).
#'
#' Resolution: `SLURM_JOB_END_TIME` from the environment (epoch
#' seconds, exported by SLURM >= 23.02); else one `squeue -h -j <id>
#' -o %e` call with a `timeout`; else `NA_real_`, which is not cached,
#' so the next task tries again. A finite value is cached in
#' `globalenv()` under `.lb_daemon_end_time`.
#'
#' The cache is in `globalenv()` and not in a package environment: the
#' task bootstrap calls `devtools::load_all()` on every task
#' ([daemon_setup_expr()]), and each call builds a new namespace, so a
#' package environment would hold the value for one task only. The
#' global environment of the daemon stays for the whole process.
#'
#' @param job_id SLURM job id as a string; `""` or `NULL` skips the
#'   `squeue` branch.
#' @param squeue_cmd `squeue` executable; a test double in the tests.
#' @param timeout Seconds before the `squeue` call counts as failed.
#' @param cache Use and fill the per-process cache.
#' @return Epoch seconds of the job end, or `NA_real_`.
#' @export
#' @examples
#' daemon_end_time(job_id = "", cache = FALSE)   # NA outside SLURM
daemon_end_time <- function(job_id = Sys.getenv("SLURM_JOB_ID", ""),
                            squeue_cmd = "squeue", timeout = 120,
                            cache = TRUE) {
  if (isTRUE(cache)) {
    hit <- get0(".lb_daemon_end_time", envir = globalenv(), inherits = FALSE)
    if (is.numeric(hit) && length(hit) == 1L && is.finite(hit)) return(hit)
  }
  end <- NA_real_
  env_end <- Sys.getenv("SLURM_JOB_END_TIME", "")
  if (nzchar(env_end)) end <- suppressWarnings(as.numeric(env_end))
  jid <- if (is.null(job_id)) "" else trimws(as.character(job_id)[1L])
  if (!is.finite(end) && nzchar(jid)) {
    out <- tryCatch(
      suppressWarnings(system2(squeue_cmd, c("-h", "-j", jid, "-o", "%e"),
                               stdout = TRUE, stderr = FALSE,
                               timeout = timeout)),
      error = function(e) character(0))
    ts <- if (length(out)) trimws(out[[1L]]) else ""
    if (nzchar(ts) && !identical(ts, "N/A")) end <- .lb_epoch(ts)
  }
  if (isTRUE(cache) && is.finite(end))
    assign(".lb_daemon_end_time", end, envir = globalenv())
  if (is.finite(end)) end else NA_real_
}

#' Is daemon self-cancel enabled for this process?
#'
#' `WALLGUARD_SELFCANCEL=1` is set by the sbatch preamble
#' (`.lb_cluster_preamble()`) and by
#' nothing else, so it is true only inside a daemon that `mirai`
#' submitted as its own SLURM job. A master that hosts local daemons in
#' its own allocation can therefore never cancel itself. For this reason
#' it is an environment variable, not a runtime option.
#'
#' [run_task_on_daemon()] reads it as the default of
#' `runtime$wallguard_selfcancel`. An explicit runtime value takes
#' precedence; the tests use it to test the path without a SLURM job.
#'
#' @return `TRUE` or `FALSE`.
#' @export
#' @examples
#' wallguard_selfcancel()
wallguard_selfcancel <- function() {
  identical(Sys.getenv("WALLGUARD_SELFCANCEL", ""), "1")
}

## ── Daemon bootstrap ──────────────────────────────────────────────────

#' The expression every task evaluates before it runs
#'
#' Streaming dispatch means a daemon can join the pool at any time, so
#' `mirai::everywhere()` reaches only the daemons that are connected when
#' it runs. Every package load therefore happens inside the task function,
#' on every task, idempotently. This returns that bootstrap as a language
#' object; the master sends it through `.args` and the task wrapper
#' `eval()`s it in the daemon's global environment.
#'
#' The three steps are the steps of the `exec/` scripts, in the same
#' order: `options(loobench.root = ...)` so [lb_path()] resolves
#' `inst/` in a source tree, `devtools::load_all()` of the package, then
#' [lb_load_dev_deps()] for the `posterior` and `iwmm` source
#' checkouts.
#'
#' The fourth step is a version assertion. A daemon that loaded another
#' `posterior` than the master must fail the task with an error. Without
#' the check, an older `posterior` on the cluster (e.g. 1.6.1, without
#' `gpdfit`) gives different results without an error.
#' Copy the master's checkouts to the cluster after each change; this
#' check finds a copy that was missed.
#'
#' @param pkg_dir Package directory on the daemon, e.g.
#'   `/path/to/loobench`.
#' @param posterior_version The master's `posterior` version. Defaults to
#'   the version loaded in the master's session. `NULL` disables the
#'   check; use that only where `posterior` is not installed.
#' @return A language object (a `{` call).
#' @export
#' @examples
#' e <- daemon_setup_expr("/path/to/loobench", "1.7.1")
#' is.call(e)
daemon_setup_expr <- function(pkg_dir,
                              posterior_version = .lb_posterior_version()) {
  pkg_dir <- as.character(pkg_dir)[1L]
  want <- if (is.null(posterior_version)) NULL else
    as.character(posterior_version)[1L]
  bquote({
    options(loobench.root = .(pkg_dir))
    suppressPackageStartupMessages(
      devtools::load_all(.(pkg_dir), quiet = TRUE))
    lb_load_dev_deps()
    .lb_want_posterior <- .(want)
    if (!is.null(.lb_want_posterior)) {
      .lb_have_posterior <- as.character(utils::packageVersion("posterior"))
      if (!identical(.lb_have_posterior, .lb_want_posterior))
        stop(sprintf(paste0("daemon loaded posterior %s, master has %s. ",
                            "The dev checkouts differ: copy the master's ",
                            "checkouts to the cluster and relaunch."),
                     .lb_have_posterior, .lb_want_posterior))
    }
  })
}

## The master's own posterior version, or NULL when it is not installed
## (so a bootstrap built on a machine without posterior omits the check
## instead of failing at build time).
.lb_posterior_version <- function() {
  tryCatch(as.character(utils::packageVersion("posterior")),
           error = function(e) NULL)
}
