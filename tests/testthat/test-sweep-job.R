## test-sweep-job.R --- the job script of one sweep in one allocation
## (`sweep_job_script()`). No cluster: the script is a string, and bash
## checks its syntax.

job_site <- function()
  site_entry("mycluster", shell_setup = c("source /etc/profile", "module load r"),
             account = "myproject", partition = "batch",
             extra_sbatch = "--qos=normal", rlibs = "/p/R",
             cmdstan = "/p/cmdstan", tmpdir = "/tmp/${USER}_${SLURM_JOB_ID}")

test_that("the job script has the site, the size and the sweep call", {
  d <- withr::local_tempdir()
  f <- file.path(d, "sweep.sh")
  args <- c("--cells-file", "/p/my cells.R", "--models", "m1", "--methods", "headline")
  capture.output(sweep_job_script(job_site(), args, workers = 4, mem = "72G",
                                  time = "24:00:00", file = f, pkg_dir = d,
                                  log_dir = "logs"))
  expect_true(file.exists(f))
  expect_true(file.access(f, 1L) == 0L)
  l <- readLines(f)
  expect_identical(l[[1L]], "#!/bin/bash")
  sb <- l[startsWith(l, "#SBATCH")]
  expect_identical(sb, c(
    "#SBATCH --job-name=lbsweep", "#SBATCH --account=myproject",
    "#SBATCH --partition=batch", "#SBATCH --nodes=1", "#SBATCH --ntasks=1",
    "#SBATCH --time=24:00:00", "#SBATCH --mem=72G", "#SBATCH --cpus-per-task=17",
    sprintf("#SBATCH --output=%s/%%x_%%j.log", normalizePath(file.path(d, "logs"))),
    "#SBATCH --qos=normal"))
  expect_true(dir.exists(file.path(d, "logs")))
  ## Every directive before the first command; no indent.
  first_cmd <- match("set -e -o pipefail", l)
  expect_true(all(which(startsWith(l, "#SBATCH")) < first_cmd))
  expect_false(any(startsWith(l, " ")))
  at <- match(c("source /etc/profile", "module load r", "export R_LIBS='/p/R'",
                "export TMPDIR=/tmp/${USER}_${SLURM_JOB_ID}",
                sprintf("cd %s", shQuote(normalizePath(d)))), l)
  expect_false(anyNA(at))
  expect_identical(at, sort(at))
  ## The local daemons inherit the job environment: no self-cancel, site local.
  expect_false(any(grepl("WALLGUARD_SELFCANCEL", l, fixed = TRUE)))
  expect_true("export LOOBENCH_SITE='local'" %in% l)
  expect_true("export CMDSTAN='/p/cmdstan'" %in% l)
  run <- grep("exec/run_sweep.R", l, value = TRUE, fixed = TRUE)
  expect_length(run, 1L)
  expect_identical(run, paste(
    "Rscript --no-save exec/run_sweep.R '--cells-file' '/p/my cells.R' '--models' 'm1'",
    "'--methods' 'headline' --site local --workers 4 --cmdstan '/p/cmdstan' || rc=$?"))
  expect_identical(utils::tail(l, 2L), c("echo \"EXIT=$rc\"", "exit $rc"))
  skip_if(!nzchar(Sys.which("bash")), "bash not found")
  expect_identical(system2("bash", c("-n", f)), 0L)
})

test_that("the job script refuses its own flags and a local site", {
  d <- withr::local_tempdir()
  ok <- function(...) sweep_job_script(job_site(), ..., mem = "8G", time = "01:00:00",
                                       pkg_dir = d, log_dir = d)
  expect_error(ok(c("--models", "m", "--site", "testslurm"), workers = 1), "--site")
  expect_error(ok(c("--models", "m", "--workers=3"), workers = 1), "--workers")
  expect_error(ok(c("--models", "m", "--site-file", "x"), workers = 1), "--site-file")
  expect_error(ok(c("--models", "m"), workers = 0), "workers")
  expect_error(sweep_job_script("local", c("--models", "m"), 1, "8G", "01:00:00",
                                pkg_dir = d, log_dir = d), "SLURM site")
  expect_error(sweep_job_script(job_site(), c("--models", "m"), 1, "8 G", "01:00:00",
                                pkg_dir = d, log_dir = d), "mem must be one word")
})

test_that("the job script passes --cells-file and --methods-file unchanged", {
  ## The job runs `cd pkg_dir`, so both paths are absolute here. The
  ## script quotes each word and changes none of them.
  d <- withr::local_tempdir()
  txt <- sweep_job_script(job_site(),
                          c("--cells-file", "/p/cells.R", "--models", "mysleep",
                            "--methods", "psis,is_raw",
                            "--methods-file", "/p/methods.R"),
                          workers = 2, mem = "16G", time = "04:00:00",
                          pkg_dir = d, log_dir = d)
  run <- grep("exec/run_sweep.R", strsplit(txt, "\n", fixed = TRUE)[[1L]],
              value = TRUE, fixed = TRUE)
  expect_length(run, 1L)
  expect_true(grepl("'--methods-file' '/p/methods.R'", run, fixed = TRUE))
  expect_true(grepl("'--cells-file' '/p/cells.R'", run, fixed = TRUE))
  expect_true(grepl("'--methods' 'psis,is_raw'", run, fixed = TRUE))
})

test_that("a built-in site gives its own setup and the run's cmdstan", {
  d <- withr::local_tempdir()
  withr::local_envvar(LB_TEST_SITE_CMDSTAN = NA)
  txt <- sweep_job_script("testslurm", c("--models", "sleep", "--methods", "psis"),
                          workers = 2, mem = "40G", time = "02:00:00",
                          pkg_dir = d, log_dir = d)
  l <- strsplit(txt, "\n", fixed = TRUE)[[1L]]
  expect_true(any(grepl("module load r/4.5 cmdstan", l, fixed = TRUE)))
  expect_true("#SBATCH --cpus-per-task=9" %in% l)
  expect_false(any(grepl("CMDSTAN", l, fixed = TRUE)))
  expect_false(any(grepl("--cmdstan", l, fixed = TRUE)))
  txt2 <- sweep_job_script("testslurm", c("--models", "sleep", "--methods", "psis"),
                           workers = 2, mem = "40G", time = "02:00:00",
                           pkg_dir = d, log_dir = d, cmdstan = "/x/cs")
  expect_true(grepl("--cmdstan '/x/cs'", txt2, fixed = TRUE))
})
