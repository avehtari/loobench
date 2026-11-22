## test-launcher.R --- `exec/run_sweep_launch.sh` always gives run_sweep.R
## a site.
##
## run_sweep.R takes `LOOBENCH_SITE`, else `local`, when no `--site` is
## given. The launcher starts a master in tmux on a login node, where
## local daemons would run the sweep on the login node, so it adds a
## site. The tests run the launcher with stub `tmux` and `pgrep`: the
## stub records the command of the tmux session and starts nothing.

## Absolute: one test changes the working directory.
LAUNCHER <- normalizePath(testthat::test_path("..", "..", "exec", "run_sweep_launch.sh"),
                          mustWork = FALSE)

## Run the launcher with `sweep_args`; return its exit status, its output
## and the command line that the tmux session would run.
launch_with_stubs <- function(sweep_args, site = "mycluster", site_file = NA,
                              manifest = NULL, master = NULL,
                              daemon_log_dir = NA, shell_setup = NA,
                              launch_env = NULL, launch_env_var = NA,
                              precheck = NA, site_dir = NA,
                              skip_slurm_check = "1") {
  d <- withr::local_tempdir()
  bin <- file.path(d, "bin")
  dir.create(bin)
  pkg <- file.path(d, "pkg")
  dir.create(file.path(pkg, "exec"), recursive = TRUE)
  file.create(file.path(pkg, "exec", "run_sweep.R"))
  ## `launch_env`: the lines of `exec/launch_env.sh` of the package tree.
  if (!is.null(launch_env))
    writeLines(launch_env, file.path(pkg, "exec", "launch_env.sh"))
  ## `manifest`: the lines of `inst/manifest/sweeps.csv` of the package
  ## tree, for a `--manifest-row` launch.
  if (!is.null(manifest)) {
    dir.create(file.path(pkg, "inst", "manifest"), recursive = TRUE)
    writeLines(manifest, file.path(pkg, "inst", "manifest", "sweeps.csv"))
  }
  writeLines(c("#!/bin/sh",
               "case \"$1\" in",
               "  has-session) [ -f \"$STUB_DIR/started\" ] ;;",
               "  new-session) printf '%s\\n' \"$@\" > \"$STUB_DIR/args\"",
               "               touch \"$STUB_DIR/started\" ;;",
               "esac"),
             file.path(bin, "tmux"))
  ## `master`: the command line of one running run_sweep.R master, as
  ## `ps -o args=` would print it; NULL for none.
  if (is.null(master)) {
    writeLines(c("#!/bin/sh", "exit 1"), file.path(bin, "pgrep"))
    writeLines(c("#!/bin/sh", "exit 1"), file.path(bin, "ps"))
  } else {
    writeLines(c("#!/bin/sh", "echo 4242"), file.path(bin, "pgrep"))
    writeLines(c("#!/bin/sh",
                 "case \"$2\" in comm=) echo R ;; *) echo '%s' ;; esac" |>
                   sprintf(master)),
               file.path(bin, "ps"))
  }
  Sys.chmod(file.path(bin, c("tmux", "pgrep", "ps")), "0755")
  withr::local_envvar(PATH = paste(bin, Sys.getenv("PATH"), sep = ":"),
                      STUB_DIR = d, LOOBENCH_DIR = pkg,
                      LOOBENCH_SKIP_SLURM_CHECK = skip_slurm_check,
                      LOOBENCH_SHELL_SETUP = shell_setup, LOOBENCH_PRECHECK = precheck,
                      LOOBENCH_LAUNCH_ENV = launch_env_var,
                      LOOBENCH_SITE_DIR = site_dir,
                      POSTERIOR_DIR = NA, IWMM_DIR = NA,
                      LOOBENCH_SITE = site, LOOBENCH_SITE_FILE = site_file,
                      LOOBENCH_DAEMON_LOG_DIR = daemon_log_dir)
  out <- suppressWarnings(system2("bash", c(LAUNCHER, "lbtest", "--", sweep_args),
                                  stdout = TRUE, stderr = TRUE))
  args_file <- file.path(d, "args")
  list(status = attr(out, "status") %||% 0L, out = out,
       inner = if (file.exists(args_file))
                 paste(readLines(args_file), collapse = "\n") else "")
}

skip_launcher <- function() {
  skip_on_os("windows")
  skip_if(!nzchar(Sys.which("bash")), "bash not found")
  skip_if_not(file.exists(LAUNCHER))
}

test_that("the launcher passes LOOBENCH_DAEMON_LOG_DIR to the session", {
  skip_launcher()
  args <- c("--models", "sleep", "--methods", "psis")
  ## A session of a running tmux server gets the server environment, so
  ## the launcher sets the variable, keeps "" (logs off), and unsets it.
  r <- launch_with_stubs(args, daemon_log_dir = "/a b/daemons")
  expect_equal(r$status, 0L, info = paste(r$out, collapse = "\n"))
  expect_true(grepl("export LOOBENCH_DAEMON_LOG_DIR=/a\\ b/daemons;",
                    r$inner, fixed = TRUE))
  r <- launch_with_stubs(args, daemon_log_dir = "")
  expect_true(grepl("export LOOBENCH_DAEMON_LOG_DIR='';", r$inner, fixed = TRUE))
  r <- launch_with_stubs(args)
  expect_true(grepl("unset LOOBENCH_DAEMON_LOG_DIR;", r$inner, fixed = TRUE))
  expect_false(grepl("export LOOBENCH_DAEMON_LOG_DIR", r$inner, fixed = TRUE))
})

test_that("the launcher adds --site from LOOBENCH_SITE when no site is given", {
  skip_launcher()
  r <- launch_with_stubs(c("--models", "sleep", "--methods", "psis"),
                         site = "mycluster")
  expect_equal(r$status, 0L, info = paste(r$out, collapse = "\n"))
  expect_true(grepl("exec/run_sweep.R --models sleep --methods psis --site mycluster",
                    r$inner, fixed = TRUE))
  expect_true(any(grepl("added --site mycluster", r$out, fixed = TRUE)))
})

test_that("the launcher stops when no site is given", {
  skip_launcher()
  r <- launch_with_stubs(c("--models", "sleep", "--methods", "psis"), site = NA)
  expect_equal(r$status, 2L)
  expect_true(any(grepl("no site", r$out, fixed = TRUE)))
  expect_identical(r$inner, "")
})

test_that("the launcher runs LOOBENCH_SHELL_SETUP before tmux and in the session", {
  skip_launcher()
  withr::local_envvar(LB_TEST_SETUP_MARK = NA)
  r <- launch_with_stubs(c("--models", "sleep", "--methods", "psis", "--site", "x"),
                         shell_setup = "export LB_TEST_SETUP_MARK=1")
  expect_equal(r$status, 0L, info = paste(r$out, collapse = "\n"))
  ## The setup ends with a line break before the next command.
  expect_true(grepl("set -o pipefail; export LB_TEST_SETUP_MARK=1\ncd ", r$inner,
                    fixed = TRUE))
  expect_true(grepl("export LOOBENCH_SHELL_SETUP=", r$inner, fixed = TRUE))
})

test_that("the launcher sources exec/launch_env.sh; the environment wins over it", {
  skip_launcher()
  args <- c("--models", "sleep", "--methods", "psis")
  env <- c(': "${LOOBENCH_SITE:=fromfile}"', "export LOOBENCH_SITE")
  r <- launch_with_stubs(args, site = NA, launch_env = env)
  expect_equal(r$status, 0L, info = paste(r$out, collapse = "\n"))
  expect_true(grepl("--site fromfile", r$inner, fixed = TRUE))
  r <- launch_with_stubs(args, site = "fromenv", launch_env = env)
  expect_true(grepl("--site fromenv", r$inner, fixed = TRUE))
  ## LOOBENCH_LAUNCH_ENV names the file instead.
  f <- withr::local_tempfile(fileext = ".sh")
  writeLines("LOOBENCH_SITE=other", f)
  r <- launch_with_stubs(args, site = NA, launch_env = env, launch_env_var = f)
  expect_true(grepl("--site other", r$inner, fixed = TRUE))
})

test_that("LOOBENCH_PRECHECK runs before a launch", {
  skip_launcher()
  args <- c("--models", "sleep", "--methods", "psis")
  d <- withr::local_tempdir()
  stub <- function(nm, status, mode = "0755") {
    f <- file.path(d, nm)
    writeLines(c("#!/bin/sh", sprintf("exit %d", status)), f)
    Sys.chmod(f, mode)
    f
  }
  r <- launch_with_stubs(args, precheck = stub("idle", 0L))
  expect_equal(r$status, 0L, info = paste(r$out, collapse = "\n"))
  expect_true(any(grepl("precheck: no run_sweep master running", r$out, fixed = TRUE)))
  r <- launch_with_stubs(args, precheck = stub("busy", 1L))
  expect_equal(r$status, 0L, info = paste(r$out, collapse = "\n"))
  expect_true(any(grepl("a run_sweep master is already running", r$out, fixed = TRUE)))
  r <- launch_with_stubs(args, precheck = stub("noexec", 0L, "0644"))
  expect_true(any(grepl("LOOBENCH_PRECHECK is not an executable file", r$out,
                        fixed = TRUE)))
  ## Without the variable there is no precheck line.
  r <- launch_with_stubs(args)
  expect_false(any(grepl("precheck", r$out, fixed = TRUE)))
})

test_that("the session exports each setting that is set and unsets the others", {
  skip_launcher()
  r <- launch_with_stubs(c("--models", "sleep", "--methods", "psis"),
                         shell_setup = "true", site_dir = "rel/sites")
  expect_equal(r$status, 0L, info = paste(r$out, collapse = "\n"))
  expect_true(grepl("export LOOBENCH_SHELL_SETUP=true;", r$inner, fixed = TRUE))
  expect_true(grepl("export LOOBENCH_SITE=mycluster;", r$inner, fixed = TRUE))
  for (v in c("POSTERIOR_DIR", "IWMM_DIR", "LOOBENCH_PRECHECK", "LOOBENCH_SITE_FILE"))
    expect_true(grepl(sprintf("unset %s;", v), r$inner, fixed = TRUE), info = v)
  ## A relative site directory becomes absolute; a leading `~/` is the home.
  expect_true(grepl("export LOOBENCH_SITE_DIR=/[^ ]*/rel/sites;", r$inner))
  r <- launch_with_stubs(c("--models", "sleep", "--methods", "psis"),
                         site_dir = "~/sites")
  expect_true(grepl(sprintf("export LOOBENCH_SITE_DIR=%s/sites;", Sys.getenv("HOME")),
                    r$inner, fixed = TRUE))
})

test_that("the launcher stops on a machine without sbatch", {
  skip_launcher()
  skip_if(nzchar(Sys.which("sbatch")), "sbatch is on the PATH")
  r <- launch_with_stubs(c("--models", "sleep", "--methods", "psis"),
                         skip_slurm_check = NA)
  expect_equal(r$status, 2L)
  expect_true(any(grepl("no 'sbatch' on the PATH", r$out, fixed = TRUE)))
  expect_identical(r$inner, "")
})

test_that("the guard refuses a second master on the same cell, S and tag", {
  skip_launcher()
  running <- "Rscript exec/run_sweep.R --models sleep,voice --methods psis --S 4000 --tag t1"
  r <- launch_with_stubs(c("--models", "sleep", "--methods", "brute", "--S", "4000",
                           "--tag", "t1"), master = running)
  expect_equal(r$status, 4L, info = paste(r$out, collapse = "\n"))
  expect_identical(r$inner, "")
  ## No --S on the new line: the guard stays on.
  r <- launch_with_stubs(c("--models", "voice", "--methods", "psis"), master = running)
  expect_equal(r$status, 4L, info = paste(r$out, collapse = "\n"))
})

test_that("the guard lets a master on another S or tag of the same cell start", {
  skip_launcher()
  running <- "Rscript exec/run_sweep.R --models sleep,voice --methods psis --S 4000 --tag t1"
  for (a in list(c("--S", "16000", "--tag", "t1"), c("--S", "4000", "--tag", "t2"))) {
    r <- launch_with_stubs(c("--models", "sleep", "--methods", "psis", a),
                           master = running)
    expect_equal(r$status, 0L, info = paste(r$out, collapse = "\n"))
    expect_true(any(grepl("another --S or --tag", r$out, fixed = TRUE)))
  }
})

test_that("the launcher takes the site from LOOBENCH_SITE", {
  skip_launcher()
  r <- launch_with_stubs(c("--models", "sleep", "--methods", "psis"), site = "local")
  expect_equal(r$status, 0L, info = paste(r$out, collapse = "\n"))
  expect_true(grepl("--methods psis --site local", r$inner, fixed = TRUE))
})

test_that("the launcher keeps a given --site and a --test run unchanged", {
  skip_launcher()
  r <- launch_with_stubs(c("--models", "sleep", "--methods", "psis", "--site", "local"))
  expect_equal(r$status, 0L, info = paste(r$out, collapse = "\n"))
  expect_equal(lengths(regmatches(r$inner, gregexpr("--site", r$inner, fixed = TRUE))),
               1L)
  expect_true(grepl("--site local", r$inner, fixed = TRUE))

  r <- launch_with_stubs(c("--models", "sleep", "--methods", "psis", "--test"))
  expect_equal(r$status, 0L, info = paste(r$out, collapse = "\n"))
  expect_false(grepl("--site", r$inner, fixed = TRUE))
})

test_that("the launcher keeps a given --site-file and adds no --site", {
  skip_launcher()
  r <- launch_with_stubs(c("--models", "sleep", "--methods", "psis",
                           "--site-file", "/x/site.R"), site = "mycluster")
  expect_equal(r$status, 0L, info = paste(r$out, collapse = "\n"))
  expect_true(grepl("--site-file /x/site.R", r$inner, fixed = TRUE))
  expect_false(grepl("--site ", r$inner, fixed = TRUE))
})

test_that("the launcher passes --methods-file to run_sweep.R unchanged", {
  skip_launcher()
  ## The tmux session runs in LOOBENCH_DIR, so the caller gives an
  ## absolute path; the launcher changes no argument of run_sweep.R.
  r <- launch_with_stubs(c("--models", "sleep", "--methods", "psis,is_raw",
                           "--methods-file", "/p/methods.R", "--site", "mycluster"))
  expect_equal(r$status, 0L, info = paste(r$out, collapse = "\n"))
  expect_true(grepl("--methods-file /p/methods.R --site mycluster",
                    r$inner, fixed = TRUE))
  ## `printf %q` escapes the comma of a list value; run_sweep.R reads
  ## `psis\,is_raw` as the two ids.
  expect_true(grepl("--methods psis\\,is_raw", r$inner, fixed = TRUE))
})

test_that("a --manifest-row launch reads the manifest of the package tree", {
  skip_launcher()
  ## The duplicate-master guard needs the cell of the row. It reads
  ## `$LOOBENCH_DIR/inst/manifest/sweeps.csv`, so a launch from another
  ## working directory finds the file.
  r <- launch_with_stubs(c("--manifest-row", "2", "--site", "mycluster"),
                         manifest = c('"cell","methods","S","reps"',
                                      '"sleep","psis",4000,100',
                                      '"roaches","psis",4000,100'))
  expect_equal(r$status, 0L, info = paste(r$out, collapse = "\n"))
  expect_true(any(grepl("cells from manifest row 2: roaches", r$out,
                        fixed = TRUE)))
  expect_true(grepl("--manifest-row 2 --site mycluster", r$inner, fixed = TRUE))
})

test_that("the launcher passes LOOBENCH_SITE_FILE as an absolute --site-file", {
  skip_launcher()
  d <- withr::local_tempdir()
  f <- file.path(d, "site.R")
  writeLines('site <- site_entry("x")', f)
  withr::local_dir(d)
  r <- launch_with_stubs(c("--models", "sleep", "--methods", "psis"), site = NA,
                         site_file = "site.R")
  expect_equal(r$status, 0L, info = paste(r$out, collapse = "\n"))
  expect_true(grepl(paste("--site-file", normalizePath(f)), r$inner, fixed = TRUE))
  expect_false(grepl("--site ", r$inner, fixed = TRUE))
  ## Both variables set, or a missing file: the launcher stops, nothing starts.
  r <- launch_with_stubs(c("--models", "sleep", "--methods", "psis"),
                         site = "mycluster", site_file = f)
  expect_equal(r$status, 2L)
  expect_true(any(grepl("both set", r$out, fixed = TRUE)))
  expect_identical(r$inner, "")
  r <- launch_with_stubs(c("--models", "sleep", "--methods", "psis"),
                         site = NA, site_file = file.path(d, "none.R"))
  expect_equal(r$status, 2L)
  expect_true(any(grepl("not found", r$out, fixed = TRUE)))
})
