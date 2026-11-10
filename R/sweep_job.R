## sweep_job.R --- a job script that runs one sweep inside one SLURM
## allocation: the master and its daemons are processes of the same job
## (`--site local`).
##
## Use it on a cluster where the compute nodes cannot open a TCP
## connection to the login node, or where the number of jobs per user
## is small. The site entry gives the cluster part of the script (the
## `#SBATCH` account, partition and extra lines, the shell setup lines,
## `R_LIBS`, `CMDSTAN`, the temporary directory), through the same
## preamble code as the SLURM daemons (`.lb_cluster_preamble()`, role
## "allocation"). The script is written on the login node, where R
## runs: a static job script cannot read an R site file before its own
## shell setup has made R available.

## The run_sweep.R flags that the job script sets itself.
.LB_JOB_OWN_FLAGS <- c("--site", "--site-file", "--workers")

#' Write a job script that runs one sweep in one SLURM allocation
#'
#' The job runs `exec/run_sweep.R` with `--site local`: the master and
#' `workers` daemons share one allocation of `workers * cpus_per_worker
#' + 1` cores (one core for the master). The site gives the cluster
#' part of the script; see [site_entry()]. Submit the script with
#' `sbatch`. When the job ends before the sweep, submit it again: the
#' sweep resumes.
#'
#' The script has, in this order: the `#SBATCH` lines (job name,
#' account, partition, `--nodes=1`, `--ntasks=1`, time, memory, cores,
#' log file, the extra lines of the site); the shell setup lines of the
#' site; `R_LIBS`; one thread for BLAS and OpenMP; the locations of
#' [lb_config()] in this R session (the development checkouts, the
#' results root), `CMDSTAN` and `LOOBENCH_SITE=local`; the temporary
#' directory of the site; then `cd` to the package directory and the
#' `Rscript exec/run_sweep.R` call. The last log line is `EXIT=<status>`
#' (0 complete, 1 failed, 2 partial).
#'
#' @param site `"cluster"` (a built-in site), or a [site_entry()] /
#'   [read_site()] object.
#' @param sweep_args The flags of `exec/run_sweep.R`, one element per
#'   word, for example `c("--cells-file", "/p/cells.R", "--models",
#'   "mymodel", "--methods", "headline")`. `--site`, `--site-file` and
#'   `--workers` are set by the script and are refused here. The script
#'   receives the flags as they are given, and the job runs in
#'   `pkg_dir`, so it resolves the value of a file flag (`--cells-file`,
#'   `--methods-file`) there. Give an absolute path for a file outside
#'   that directory.
#' @param workers Number of local daemons.
#' @param mem SLURM `--mem` of the whole job, for example `"72G"`: about
#'   `workers` times the `mem` of the cell, plus a few GB for the
#'   master.
#' @param time SLURM `--time`, `"HH:MM:SS"` or `"D-HH:MM:SS"`.
#' @param cpus_per_worker Cores of one daemon: the `cpus` of the cell
#'   (the chains of one fit run in parallel).
#' @param job_name SLURM `--job-name`.
#' @param file Path of the script to write, or `NULL` to only return it.
#' @param pkg_dir The package directory that the job runs in.
#' @param log_dir Directory of the job log (`<log_dir>/<job_name>_<jobid>.log`);
#'   a relative path is relative to `pkg_dir`. It is created here,
#'   because SLURM does not create it.
#' @param cmdstan CmdStan path for the job; `NULL` takes the site's.
#' @return The script as one string, invisibly when `file` is given.
#' @seealso [site_entry()], [run_sweep()]
#' @export
#' @examples
#' my <- site_entry("mycluster", shell_setup = "module load r",
#'                  account = "myproject")
#' txt <- sweep_job_script(my, c("--models", "sleep", "--methods", "psis",
#'                                "--test"),
#'                         workers = 2, mem = "8G", time = "01:00:00",
#'                         pkg_dir = tempdir(), log_dir = tempdir())
#' cat(txt)
sweep_job_script <- function(site, sweep_args, workers, mem, time,
                             cpus_per_worker = 4L, job_name = "lbsweep",
                             file = NULL, pkg_dir = .lb_pkg_dir(),
                             log_dir = "logs", cmdstan = NULL) {
  s <- .lb_site_arg(site, "sweep_job_script(): site")
  if (is.null(s$def) && identical(s$name, "local"))
    stop(paste0("sweep_job_script(): give a SLURM site (a site_entry() or ",
                "a built-in site such as \"cluster\"); the job itself runs the daemons ",
                "locally"), call. = FALSE)
  sweep_args <- as.character(sweep_args)
  if (!length(sweep_args) || anyNA(sweep_args))
    stop("sweep_job_script(): sweep_args must give the run_sweep.R flags", call. = FALSE)
  flags <- sub("=.*$", "", sweep_args[startsWith(sweep_args, "--")])
  own <- intersect(flags, .LB_JOB_OWN_FLAGS)
  if (length(own))
    stop(sprintf("sweep_job_script(): %s: the job script sets these itself",
                 paste(own, collapse = ", ")), call. = FALSE)
  int1 <- function(x, what) {
    v <- suppressWarnings(as.integer(x))
    if (length(v) != 1L || is.na(v) || v < 1L)
      stop(sprintf("sweep_job_script(): %s must be one integer >= 1", what), call. = FALSE)
    v
  }
  workers <- int1(workers, "workers")
  cpus_per_worker <- int1(cpus_per_worker, "cpus_per_worker")
  for (v in list(list(mem, "mem"), list(time, "time"), list(job_name, "job_name")))
    if (!is.character(v[[1L]]) || length(v[[1L]]) != 1L || is.na(v[[1L]]) ||
        !nzchar(v[[1L]]) || grepl("[[:space:]]", v[[1L]]))
      stop(sprintf("sweep_job_script(): %s must be one word", v[[2L]]), call. = FALSE)
  pkg_dir <- normalizePath(pkg_dir, mustWork = FALSE)
  if (!.lb_is_absolute_path(log_dir)) log_dir <- file.path(pkg_dir, log_dir)
  if (grepl("[[:space:]]", log_dir))
    stop("sweep_job_script(): the log directory has white space; #SBATCH has no quoting",
         call. = FALSE)
  if (!dir.exists(log_dir)) dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)
  if (!dir.exists(log_dir))
    stop(sprintf("sweep_job_script(): cannot create the log directory %s", log_dir),
         call. = FALSE)
  log_dir <- normalizePath(log_dir)

  sd <- .lb_site_def(s$def %||% s$name)
  cmdstan <- cmdstan %||% sd$cmdstan
  pre <- .lb_cluster_preamble(sd, job_name, time, mem, workers * cpus_per_worker + 1L,
                              runtime = list(cmdstan = cmdstan),
                              output = file.path(log_dir, "%x_%j.log"),
                              role = "allocation")
  pre <- sub("^[[:space:]]+", "", strsplit(pre, "\n", fixed = TRUE)[[1L]])
  pre <- pre[nzchar(pre)]
  call <- c(shQuote(sweep_args), "--site", "local", "--workers", workers,
            if (nzchar(cmdstan) && !("--cmdstan" %in% sweep_args))
              c("--cmdstan", shQuote(cmdstan)))
  body <- c(
    sprintf("cd %s", shQuote(pkg_dir)),
    "echo \"host  : $(hostname)\"",
    "echo \"job   : ${SLURM_JOB_ID} (${SLURM_CPUS_PER_TASK} cores)\"",
    "echo \"start : $(date)\"",
    ## run_sweep.R exits 1 or 2 to report a sweep result; `set -e` would end the job
    ## before the EXIT line, so the status is captured.
    "rc=0",
    paste("Rscript --no-save exec/run_sweep.R", paste(call, collapse = " "), "|| rc=$?"),
    "echo \"end   : $(date)\"",
    "echo \"EXIT=$rc\"",
    "exit $rc")
  txt <- paste0(paste(c("#!/bin/bash",
                        sprintf("# sweep job for site %s, written by loobench::sweep_job_script()",
                                sd$name),
                        pre, body), collapse = "\n"), "\n")
  if (is.null(file)) return(txt)
  writeLines(txt, file, sep = "")
  Sys.chmod(file, "0755")
  lb_log("job script %s: submit it with sbatch %s", file, file)
  invisible(txt)
}
