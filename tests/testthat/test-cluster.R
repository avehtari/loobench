## test-cluster.R --- sbatch preambles, site constants, daemon bootstrap.
##
## No cluster and no CmdStan: a preamble is a string and the bootstrap is
## a language object, so both are checked by inspection. The package
## builds them outside `mirai::cluster_config()` for this reason: their
## check needs no job submission.

## Method env-flag prefixes that must not appear in a preamble: a method
## is selected by its registry entry, never by an environment variable.
flag_tokens <- c("MIXIS_", "BF_INT", "LAPLACE_ISC", "BB_IJ", "K_GWGPD",
                 "PDB_BF_MM", "INTBRIDGE_BBMM")

cluster_preamble <- function(runtime = list()) {
  .lb_cluster_preamble("cluster", "lbtest", "04:00:00", "16G", 4L, runtime)
}

test_that("the cluster preamble carries the canonical module line", {
  p <- cluster_preamble()
  expect_true(grepl(
    "module --ignore_cache load cluster/2025.1-gcc scicomp-r-env fftw/3.3.10",
    p, fixed = TRUE))
  expect_true(grepl("source /etc/profile", p, fixed = TRUE))
  expect_true(grepl("set -e -o pipefail", p, fixed = TRUE))
  expect_true(grepl("#SBATCH --job-name=lbtest", p, fixed = TRUE))
  expect_true(grepl("#SBATCH --time=04:00:00", p, fixed = TRUE))
  expect_true(grepl("#SBATCH --mem=16G", p, fixed = TRUE))
  expect_true(grepl("#SBATCH --cpus-per-task=4", p, fixed = TRUE))
})

test_that("the module line is identical to exec/smoke_fit.sbatch", {
  ## The login node and the batch nodes must load the same modules. A
  ## difference causes failures that are slow to diagnose. Both files
  ## use one string.
  sbatch <- test_path("..", "..", "exec", "smoke_fit.sbatch")
  skip_if_not(file.exists(sbatch), "exec/smoke_fit.sbatch not found")
  line <- grep("^module ", readLines(sbatch, warn = FALSE), value = TRUE)
  expect_length(line, 1L)
  expect_true(grepl(trimws(line), cluster_preamble(), fixed = TRUE))
})

test_that("the cluster preamble sets TMPDIR per job and cleans it up", {
  p <- cluster_preamble()
  expect_true(grepl("export TMPDIR=/tmp/${USER}_${SLURM_JOB_ID}", p,
                    fixed = TRUE))
  expect_true(grepl("mkdir -p $TMPDIR", p, fixed = TRUE))
  expect_true(grepl("trap 'rm -rf $TMPDIR; echo \"[job] removed $TMPDIR\"' EXIT",
                    p, fixed = TRUE))
  ## SIGTERM (SLURM time limit, the walltime guard's scancel) must reach
  ## the EXIT trap in every /bin/sh: dash skips it without a TERM trap.
  lines <- trimws(strsplit(p, "\n", fixed = TRUE)[[1L]])
  expect_true("trap 'exit 143' TERM" %in% lines)
  expect_gt(which(lines == "trap 'exit 143' TERM"),
            grep("EXIT$", lines))
})

test_that("the preamble's traps clean TMPDIR on SIGTERM under /bin/sh", {
  ## The trap lines run in a real /bin/sh: a child sleeps, the process
  ## group gets SIGTERM, and the EXIT trap must remove the directory.
  skip_on_os("windows")
  skip_if_not(nzchar(Sys.which("setsid")), "setsid not available")
  skip_if_not(file.exists("/bin/kill"), "/bin/kill not available")
  p <- cluster_preamble()
  lines <- trimws(strsplit(p, "\n", fixed = TRUE)[[1L]])
  traps <- lines[startsWith(lines, "trap ")]
  d <- file.path(withr::local_tempdir(), "job_tmp")
  dir.create(d)
  script <- file.path(dirname(d), "job.sh")
  writeLines(c(sprintf("TMPDIR=%s", shQuote(d)), traps, "sleep 30"), script)
  out <- file.path(dirname(d), "out.txt")
  pid_file <- file.path(dirname(d), "pid")
  system2("sh", c("-c", shQuote(sprintf("setsid sh %s > %s 2>&1 & echo $! > %s",
                                        script, out, pid_file))))
  Sys.sleep(1)
  pid <- as.integer(readLines(pid_file))
  ## A negative id signals the whole process group, as SLURM does.
  ## `/bin/kill`, not the shell builtin (dash's has no `--`) and not
  ## tools::pskill() (it refuses a negative id).
  expect_identical(system2("/bin/kill", c("-s", "TERM", "--", paste0("-", pid))), 0L)
  for (i in 1:50) { if (!dir.exists(d)) break; Sys.sleep(0.1) }
  expect_false(dir.exists(d))
  expect_true(any(grepl("[job] removed", readLines(out), fixed = TRUE)))
})

test_that("both preambles pin the BLAS/OpenMP threads and the wallguard", {
  for (p in list(cluster_preamble(),
                 .lb_cluster_preamble(lb_test_site(), "lbtest", "04:00:00", "16G",
                                      4L))) {
    expect_true(grepl("export OMP_NUM_THREADS=1", p, fixed = TRUE))
    expect_true(grepl("export OPENBLAS_NUM_THREADS=1", p, fixed = TRUE))
    expect_true(grepl("export MKL_NUM_THREADS=1", p, fixed = TRUE))
    expect_true(grepl("export WALLGUARD_SELFCANCEL=1", p, fixed = TRUE))
  }
})

test_that("the preamble exports the lb_config() locations", {
  p <- cluster_preamble()
  for (v in c("POSTERIOR_DIR", "IWMM_DIR", "REFS_ROOT", "LOOBENCH_SITE"))
    expect_true(grepl(sprintf("export %s=", v), p, fixed = TRUE))
  expect_false(grepl("BRIDGESAMPLING_DIR", p, fixed = TRUE))
  cfg <- lb_config()
  expect_true(grepl(cfg$posterior_dir, p, fixed = TRUE))
})

test_that("a non-default IWMM_DIR reaches the daemons", {
  withr::local_envvar(IWMM_DIR = "/opt/src/iwmm checkout")
  ex <- .lb_config_exports("cluster")
  expect_identical(ex[["IWMM_DIR"]], "/opt/src/iwmm checkout")
  expect_true(grepl("export IWMM_DIR='/opt/src/iwmm checkout'", cluster_preamble(),
                    fixed = TRUE))
  expect_true(grepl("export IWMM_DIR='/opt/src/iwmm checkout'",
                    .lb_cluster_preamble(lb_test_site(), "lbtest", "04:00:00", "16G", 4L),
                    fixed = TRUE))
})

test_that("LOOBENCH_PROTECTED_ROOTS is parsed and exported only when set", {
  old <- Sys.getenv("LOOBENCH_PROTECTED_ROOTS", unset = NA)
  on.exit(if (is.na(old)) Sys.unsetenv("LOOBENCH_PROTECTED_ROOTS") else
    Sys.setenv(LOOBENCH_PROTECTED_ROOTS = old), add = TRUE)

  Sys.unsetenv("LOOBENCH_PROTECTED_ROOTS")
  expect_identical(lb_config()$protected_roots, character(0))
  expect_identical(lb_protected_roots(), character(0))
  expect_false(grepl("LOOBENCH_PROTECTED_ROOTS", cluster_preamble(),
                     fixed = TRUE))

  ## Empty parts are dropped and `~` is expanded.
  Sys.setenv(LOOBENCH_PROTECTED_ROOTS = "/data/a::~/b:")
  roots <- c("/data/a", path.expand("~/b"))
  expect_identical(lb_config()$protected_roots, roots)
  expect_identical(lb_protected_roots(), roots)
  expect_true(grepl(sprintf("export LOOBENCH_PROTECTED_ROOTS=%s",
                            shQuote(paste(roots, collapse = ":"))),
                    cluster_preamble(), fixed = TRUE))

  ## safe_saveRDS() refuses a destination inside a root by default.
  d <- tempfile("protected_")
  dir.create(d)
  Sys.setenv(LOOBENCH_PROTECTED_ROOTS = d)
  expect_error(safe_saveRDS(1, file.path(d, "x.rds")), "protected tree")
})

test_that("no method env flag is exported", {
  p <- c(cluster_preamble(),
         .lb_cluster_preamble(lb_test_site(), "lbtest", "04:00:00", "16G", 4L))
  for (tok in flag_tokens)
    expect_false(any(grepl(paste0("export ", tok), p, fixed = TRUE)),
                 info = tok)
})

test_that("CMDSTAN is exported only when a path is set", {
  old <- Sys.getenv("CLUSTER_CMDSTAN", unset = NA)
  on.exit(if (is.na(old)) Sys.unsetenv("CLUSTER_CMDSTAN") else
    Sys.setenv(CLUSTER_CMDSTAN = old), add = TRUE)
  Sys.unsetenv("CLUSTER_CMDSTAN")
  expect_false(grepl("export CMDSTAN=", cluster_preamble(), fixed = TRUE))

  p <- cluster_preamble(list(cmdstan = "/scratch/user/cmdstan-a"))
  expect_true(grepl("export CMDSTAN='/scratch/user/cmdstan-a'", p,
                    fixed = TRUE))

  ## The site constant is the other route.
  Sys.setenv(CLUSTER_CMDSTAN = "/scratch/user/cmdstan-env")
  expect_equal(read_site("cluster")$cmdstan, "/scratch/user/cmdstan-env")
  expect_true(grepl("export CMDSTAN='/scratch/user/cmdstan-env'",
                    cluster_preamble(), fixed = TRUE))
})

test_that("R_LIBS_USER is passed through when the master has one", {
  p <- cluster_preamble(list(r_libs_user = "/home/user/R/x86_64/4.5"))
  expect_true(grepl("export R_LIBS_USER='/home/user/R/x86_64/4.5'", p,
                    fixed = TRUE))
  expect_false(grepl("export R_LIBS_USER=", cluster_preamble(list(
    r_libs_user = "")), fixed = TRUE))
})

test_that("the cluster preamble keeps its site differences", {
  skip_if_no_site("cluster")
  old <- c(acc = Sys.getenv("CLUSTER_ACCOUNT", unset = NA),
           part = Sys.getenv("CLUSTER_PARTITION", unset = NA))
  on.exit({
    if (is.na(old[["acc"]])) Sys.unsetenv("CLUSTER_ACCOUNT") else
      Sys.setenv(CLUSTER_ACCOUNT = old[["acc"]])
    if (is.na(old[["part"]])) Sys.unsetenv("CLUSTER_PARTITION") else
      Sys.setenv(CLUSTER_PARTITION = old[["part"]])
  }, add = TRUE)
  Sys.unsetenv("CLUSTER_ACCOUNT")
  Sys.unsetenv("CLUSTER_PARTITION")

  sd <- read_site("cluster")
  expect_true(nzchar(sd$account))
  expect_equal(sd$partition, "small")

  p <- .lb_cluster_preamble("cluster", "lbtest", "04:00:00", "16G", 4L)
  expect_true(grepl(paste0("#SBATCH --account=", sd$account), p, fixed = TRUE))
  expect_true(grepl("#SBATCH --partition=small", p, fixed = TRUE))
  expect_true(grepl("export CSC_ENV_INIT_NON_INTERACTIVE=yes", p,
                    fixed = TRUE))
  expect_true(grepl("module purge", p, fixed = TRUE))
  expect_true(grepl("module load r-env", p, fixed = TRUE))
  expect_true(grepl("unset LD_PRELOAD", p, fixed = TRUE))
  expect_true(grepl("export R_LIBS=", p, fixed = TRUE))
  expect_true(grepl("export CMDSTAN=", p, fixed = TRUE))
  ## SLURM provides TMPDIR there, so it is not overridden.
  expect_false(grepl("export TMPDIR=", p, fixed = TRUE))
  ## Cluster's module line must not appear in the HPC preamble.
  expect_false(grepl("scicomp-r-env", p, fixed = TRUE))
})

test_that("a site file can take its values from the environment", {
  f <- withr::local_tempfile(fileext = ".R")
  writeLines(c('site <- site_entry("envsite", shell_setup = "module load r",',
               '  account = Sys.getenv("LB_TEST_ACCOUNT", "default_acct"))'), f)
  expect_equal(read_site(f)$account, "default_acct")
  withr::local_envvar(LB_TEST_ACCOUNT = "project_9999999")
  expect_equal(read_site(f)$account, "project_9999999")
  expect_true(grepl("#SBATCH --account=project_9999999",
                    .lb_cluster_preamble(read_site(f), "j", "01:00:00", "8G", 1L),
                    fixed = TRUE))
})

test_that("cluster_config_for wraps the preamble for sbatch", {
  cfg <- cluster_config_for("cluster", "lbtest", "04:00:00", "16G", 4L)
  expect_type(cfg, "list")
  txt <- paste(unlist(cfg$args), collapse = "\n")
  expect_true(grepl("sbatch", txt, fixed = TRUE))
  expect_true(grepl("scicomp-r-env", txt, fixed = TRUE))
  expect_true(grepl("#SBATCH --job-name=lbtest", txt, fixed = TRUE))
})

test_that("the preamble sends the daemon output to the log path", {
  for (site in list("cluster", lb_test_site())) {
    p <- .lb_cluster_preamble(site, "lbtest", "04:00:00", "16G", 4L,
                              output = "/x/logs/daemons/lbtest/%j.out")
    lines <- trimws(strsplit(p, "\n", fixed = TRUE)[[1L]])
    out_at <- which(lines == "#SBATCH --output=/x/logs/daemons/lbtest/%j.out")
    expect_length(out_at, 1L)
    ## sbatch reads directives only before the first command.
    expect_lt(out_at, which(lines == "set -e -o pipefail"))
    expect_true(any(lines == "#SBATCH --cpus-per-task=4"))
    ## No output path: no --output line, SLURM's default applies.
    p0 <- .lb_cluster_preamble(site, "lbtest", "04:00:00", "16G", 4L)
    expect_false(grepl("--output", p0, fixed = TRUE))
  }
})

test_that("the daemon log path is absolute and its directory exists", {
  d <- new_tempdir()
  withr::local_dir(d)
  out <- .lb_daemon_log_path("lbtest", "logs/daemons")
  expect_identical(basename(out), "%j.out")
  expect_true(dir.exists(dirname(out)))
  expect_identical(dirname(out),
                   normalizePath(file.path(d, "logs", "daemons", "lbtest")))
  expect_identical(.lb_daemon_log_path("lbtest", ""), "")
  ## White space: #SBATCH has no quoting, so no log rather than a
  ## broken directive.
  expect_output(sp <- .lb_daemon_log_path("lb test", "logs"), "daemon logs off")
  expect_identical(sp, "")
  expect_false(dir.exists(file.path(d, "logs", "lb test")))
  ## cluster_config_for() builds the directory and the directive.
  cfg <- cluster_config_for("cluster", "lbcfg", "01:00:00", "8G", 2L,
                            log_dir = file.path(d, "dl"))
  txt <- paste(unlist(cfg$args), collapse = "\n")
  expect_true(dir.exists(file.path(d, "dl", "lbcfg")))
  expect_true(grepl(paste0("#SBATCH --output=",
                           normalizePath(file.path(d, "dl", "lbcfg")), "/%j.out"),
                    txt, fixed = TRUE))
  cfg0 <- cluster_config_for("cluster", "lbcfg", "01:00:00", "8G", 2L, log_dir = "")
  expect_false(grepl("--output", paste(unlist(cfg0$args), collapse = "\n"),
                     fixed = TRUE))
})

test_that("the local site has no cluster config", {
  expect_null(cluster_config_for("local", "lbtest", "04:00:00", "16G", 4L))
  expect_error(cluster_config_for("othercluster"), "site must be one of")
})

test_that("the daemon reads its own job id and self-cancel flag", {
  ## The only two environment reads of the daemon path, and they are
  ## here because `R/cluster.R` is the documented `Sys.getenv()`
  ## exception. `R/master.R::.lb_retire_daemon()` uses both as defaults.
  old <- c(jid = Sys.getenv("SLURM_JOB_ID", unset = NA),
           jid2 = Sys.getenv("SLURM_JOBID", unset = NA),
           wg = Sys.getenv("WALLGUARD_SELFCANCEL", unset = NA))
  restore <- function(var, v) if (is.na(v)) Sys.unsetenv(var) else
    do.call(Sys.setenv, stats::setNames(list(v), var))
  on.exit({
    restore("SLURM_JOB_ID", old[["jid"]])
    restore("SLURM_JOBID", old[["jid2"]])
    restore("WALLGUARD_SELFCANCEL", old[["wg"]])
  }, add = TRUE)

  Sys.unsetenv("SLURM_JOB_ID"); Sys.unsetenv("SLURM_JOBID")
  Sys.unsetenv("WALLGUARD_SELFCANCEL")
  expect_identical(slurm_job_id(), "")
  expect_false(wallguard_selfcancel())

  Sys.setenv(SLURM_JOBID = "111")
  expect_identical(slurm_job_id(), "111")     # SLURM's deprecated name
  Sys.setenv(SLURM_JOB_ID = "222")
  expect_identical(slurm_job_id(), "222")     # SLURM's own takes precedence

  ## Only the sbatch preamble sets the flag, and it sets exactly "1".
  Sys.setenv(WALLGUARD_SELFCANCEL = "1")
  expect_true(wallguard_selfcancel())
  Sys.setenv(WALLGUARD_SELFCANCEL = "0")
  expect_false(wallguard_selfcancel())
  ## The preamble that sets it is the SLURM one, never "local".
  expect_true(grepl("export WALLGUARD_SELFCANCEL=1", cluster_preamble(),
                    fixed = TRUE))
  expect_null(cluster_config_for("local", "lbtest", "04:00:00", "16G", 4L))
})

test_that("daemon_setup_expr is a language object that bootstraps the daemon", {
  e <- daemon_setup_expr("~/src/loobench", "1.7.1")
  expect_true(is.call(e))
  txt <- paste(deparse(e), collapse = " ")
  expect_true(grepl("options(loobench.root", txt, fixed = TRUE))
  expect_true(grepl("devtools::load_all", txt, fixed = TRUE))
  expect_true(grepl("~/src/loobench", txt, fixed = TRUE))
  expect_true(grepl("lb_load_dev_deps()", txt, fixed = TRUE))
  expect_true(grepl("packageVersion(\"posterior\")", txt, fixed = TRUE))
  expect_true(grepl("1.7.1", txt, fixed = TRUE))
})

test_that("the bootstrap fails loudly on an un-synced posterior", {
  ## A daemon on another posterior version than the master must stop.
  ## Evaluate only the check half here, so no package is loaded by the
  ## test.
  have <- as.character(utils::packageVersion("posterior"))
  chk <- function(want) {
    if (!identical(have, want))
      stop(sprintf("daemon loaded posterior %s, master has %s", have, want))
    TRUE
  }
  expect_error(chk("0.0.1"), "master has 0.0.1")
  expect_true(chk(have))
  ## The generated expression carries the master's version by default.
  txt <- paste(deparse(daemon_setup_expr(".")), collapse = " ")
  expect_true(grepl(have, txt, fixed = TRUE))
})

test_that("daemon_setup_expr can omit the version check", {
  txt <- paste(deparse(daemon_setup_expr(".", NULL)), collapse = " ")
  expect_true(grepl("devtools::load_all", txt, fixed = TRUE))
  expect_true(grepl("NULL", txt, fixed = TRUE))
})
