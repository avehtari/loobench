## test-launcher-queue.R --- `exec/run_queue_launch.sh` always names the
## state file of the queue.
##
## The process guard of the launcher finds a running queue by the
## `--state <path>` words of its argument list, and `stop` reads the
## same list. A queue whose argument list has no `--state` word uses the
## default state file, and the guard counts it for that file. Two queues
## on one state file submit every row twice. The tests run the launcher with
## stub `tmux`, `pgrep`, `ps`, `kill` and `Rscript` scripts first on the
## PATH: they record what the launcher would start or signal, and they
## start and signal nothing.
##
## Limit of the stubs: `kill` is a shell builtin, so a PATH stub cannot
## replace the `kill -TERM` of `stop --confirm`. The tests therefore run
## `stop` without `--confirm`, which is a listing mode.

QUEUE_LAUNCHER <- normalizePath(testthat::test_path("..", "..", "exec",
                                                    "run_queue_launch.sh"),
                                mustWork = FALSE)

## The state file that `exec/run_queue.R` writes when its command line
## has no `--state` flag.
QUEUE_STATE_DEFAULT <- "refs_loobench/_queue/state.csv"

## The argument list of one stub queue process, as `ps -o args=` prints
## it. `--state <path>` is the form the launcher writes, `--state=<path>`
## the form of a queue started by hand, and `state = NULL` a queue whose
## argument list has no `--state` word.
##
## `cwd` is the working directory of the process, which the launcher
## reads with `readlink /proc/<pid>/cwd` to resolve a relative state
## path: `"@pkg"` is the package tree of the launch, `"@other"` another
## tree, and `NULL` is a pid that the process table does not hold.
queue_proc <- function(pid, state = NULL, eq = FALSE, comm = "R",
                       cwd = NULL) {
  flag <- if (is.null(state)) ""
          else if (eq) paste0(" --state=", state)
          else paste0(" --state ", state)
  list(pid = as.integer(pid), comm = comm, cwd = cwd,
       args = paste0("/usr/lib/R/bin/exec/R --no-echo --no-restore",
                     " --file=exec/run_queue.R --args", flag,
                     " --poll-sec 120"))
}

## Run the launcher with `mode` (a subcommand, or nothing for a launch)
## and `queue_args` after `--`; return its exit status, its output, the
## command line that the tmux session would run, and what the stubs
## recorded. `procs` is a list of [queue_proc()] entries: the `pgrep`
## stub prints their pids, and the `ps` stub answers `-o comm=` and
## `-o args=` for each pid. The `tmux` stub starts nothing, the
## `Rscript` stub records a call that must not happen, and the `kill`
## stub records its arguments and signals nothing.
queue_launch_with_stubs <- function(queue_args = character(0),
                                    queue_dir = NA, procs = list(),
                                    mode = character(0),
                                    daemon_log_dir = NA,
                                    site = "mycluster", site_file = NA) {
  d <- withr::local_tempdir()
  bin <- file.path(d, "bin")
  dir.create(bin)
  pkg <- file.path(d, "pkg")
  other <- file.path(d, "other")
  dir.create(other)
  dir.create(file.path(pkg, "exec"), recursive = TRUE)
  file.create(file.path(pkg, "exec", "run_queue.R"))
  file.create(file.path(pkg, "exec", "run_sweep_launch.sh"))
  writeLines(c("#!/bin/sh",
               "case \"$1\" in",
               "  has-session) [ -f \"$STUB_DIR/started\" ] ;;",
               "  new-session) printf '%s\\n' \"$@\" > \"$STUB_DIR/args\"",
               "               touch \"$STUB_DIR/started\" ;;",
               "  kill-session) rm -f \"$STUB_DIR/started\" ;;",
               "esac"),
             file.path(bin, "tmux"))
  ## Only the run_queue.R pattern has processes. The run_sweep.R pattern
  ## counts the masters, and the stub reports none of them.
  writeLines(c("#!/bin/sh",
               "case \"$*\" in",
               "  *run_queue*) cat \"$STUB_DIR/pids\" 2>/dev/null ;;",
               "esac",
               "exit 0"),
             file.path(bin, "pgrep"))
  writeLines(c("#!/bin/sh",
               "f=\"$STUB_DIR/proc.$4\"",
               "case \"$2\" in",
               "  comm=) sed -n 1p \"$f\" 2>/dev/null ;;",
               "  args=) sed -n 2p \"$f\" 2>/dev/null ;;",
               "esac",
               "exit 0"),
             file.path(bin, "ps"))
  for (nm in c("kill", "Rscript"))
    writeLines(c("#!/bin/sh",
                 sprintf("printf '%%s\\n' \"$@\" >> \"$STUB_DIR/%s\"", nm)),
               file.path(bin, nm))
  ## The launcher reads the working directory of a queue process with
  ## `readlink /proc/<pid>/cwd`. The stub answers that path from a file
  ## per pid, and a pid with no file is a pid that the process table
  ## does not hold. Every other path goes to the real readlink.
  rl <- unname(Sys.which("readlink"))
  if (!nzchar(rl)) rl <- "/bin/readlink"
  writeLines(c("#!/bin/sh",
               "case \"$1\" in",
               "  /proc/*/cwd)",
               "    p=${1#/proc/}; p=${p%/cwd}",
               "    if [ -f \"$STUB_DIR/cwd.$p\" ]; then",
               "      cat \"$STUB_DIR/cwd.$p\"; exit 0",
               "    fi",
               "    exit 1 ;;",
               "esac",
               sprintf("exec %s \"$@\"", rl)),
             file.path(bin, "readlink"))
  Sys.chmod(file.path(bin, c("tmux", "pgrep", "ps", "kill", "Rscript",
                             "readlink")), "0755")
  for (p in procs) {
    writeLines(c(p$comm %||% "R", p$args),
               file.path(d, sprintf("proc.%d", as.integer(p$pid))))
    if (!is.null(p$cwd))
      writeLines(switch(p$cwd, "@pkg" = pkg, "@other" = other, p$cwd),
                 file.path(d, sprintf("cwd.%d", as.integer(p$pid))))
  }
  if (length(procs))
    writeLines(vapply(procs, function(p) as.character(as.integer(p$pid)),
                      character(1)),
               file.path(d, "pids"))
  withr::local_envvar(PATH = paste(bin, Sys.getenv("PATH"), sep = ":"),
                      STUB_DIR = d, LOOBENCH_DIR = pkg,
                      LOOBENCH_SKIP_SLURM_CHECK = "1",
                      LOOBENCH_SHELL_SETUP = NA, LOOBENCH_PRECHECK = NA,
                      LOOBENCH_LAUNCH_ENV = NA, LOOBENCH_SITE_DIR = NA,
                      POSTERIOR_DIR = NA, IWMM_DIR = NA,
                      LOOBENCH_SITE = site, LOOBENCH_SITE_FILE = site_file,
                      LOOBENCH_QUEUE_SESSION = "lbqtest",
                      LOOBENCH_QUEUE_DIR = queue_dir,
                      LOOBENCH_DAEMON_LOG_DIR = daemon_log_dir)
  out <- suppressWarnings(system2(
    "bash", c(QUEUE_LAUNCHER, mode,
              if (length(queue_args)) c("--", queue_args)),
    stdout = TRUE, stderr = TRUE))
  args_file <- file.path(d, "args")
  list(status = attr(out, "status") %||% 0L, out = out,
       inner = if (file.exists(args_file))
                 paste(readLines(args_file), collapse = "\n") else "",
       started = file.exists(file.path(d, "started")))
}

skip_queue_launcher <- function() {
  skip_on_os("windows")
  skip_if(!nzchar(Sys.which("bash")), "bash not found")
  skip_if_not(file.exists(QUEUE_LAUNCHER))
}

test_that("the queue launcher is valid bash", {
  skip_queue_launcher()
  out <- suppressWarnings(system2("bash", c("-n", QUEUE_LAUNCHER),
                                  stdout = TRUE, stderr = TRUE))
  expect_equal(attr(out, "status") %||% 0L, 0L,
               info = paste(out, collapse = "\n"))
})

test_that("the queue launcher passes LOOBENCH_DAEMON_LOG_DIR to the session", {
  skip_queue_launcher()
  ## The child sweep launchers read the variable from the queue session.
  r <- queue_launch_with_stubs(daemon_log_dir = "/a b/daemons")
  expect_equal(r$status, 0L, info = paste(r$out, collapse = "\n"))
  expect_true(grepl("export LOOBENCH_DAEMON_LOG_DIR=/a\\ b/daemons;",
                    r$inner, fixed = TRUE))
  r <- queue_launch_with_stubs(daemon_log_dir = "")
  expect_true(grepl("export LOOBENCH_DAEMON_LOG_DIR='';", r$inner, fixed = TRUE))
  r <- queue_launch_with_stubs()
  expect_true(grepl("unset LOOBENCH_DAEMON_LOG_DIR;", r$inner, fixed = TRUE))
  expect_false(grepl("export LOOBENCH_DAEMON_LOG_DIR", r$inner, fixed = TRUE))
})

test_that("the queue launcher passes the site of the environment to run_queue.R", {
  skip_on_os("windows")
  r <- queue_launch_with_stubs()
  expect_equal(r$status, 0L, info = paste(r$out, collapse = "\n"))
  expect_true(grepl("--site mycluster", r$inner, fixed = TRUE))
  ## A given --site stays; no second one is added.
  r <- queue_launch_with_stubs(c("--site", "local"))
  expect_equal(lengths(regmatches(r$inner, gregexpr("--site", r$inner, fixed = TRUE))), 1L)
  ## LOOBENCH_SITE_FILE becomes an absolute --site-file.
  d <- withr::local_tempdir()
  f <- file.path(d, "site.R")
  writeLines('site <- site_entry("x")', f)
  r <- queue_launch_with_stubs(site = NA, site_file = f)
  expect_equal(r$status, 0L, info = paste(r$out, collapse = "\n"))
  expect_true(grepl(paste("--site-file", normalizePath(f)), r$inner, fixed = TRUE))
  ## The session exports each setting that is set and unsets the others.
  for (v in c("POSTERIOR_DIR", "IWMM_DIR", "LOOBENCH_PRECHECK", "LOOBENCH_SHELL_SETUP"))
    expect_true(grepl(sprintf("unset %s;", v), r$inner, fixed = TRUE), info = v)
  ## No site at all: the launcher stops before tmux.
  r <- queue_launch_with_stubs(site = NA)
  expect_equal(r$status, 2L)
  expect_true(any(grepl("no site", r$out, fixed = TRUE)))
  expect_false(r$started)
})

test_that("a launch with the default arguments names the state file", {
  skip_queue_launcher()
  r <- queue_launch_with_stubs()
  expect_equal(r$status, 0L, info = paste(r$out, collapse = "\n"))
  expect_true(grepl(paste("Rscript exec/run_queue.R --state",
                          "refs_loobench/_queue/state.csv"),
                    r$inner, fixed = TRUE))
})

test_that("the state path of the launch follows LOOBENCH_QUEUE_DIR", {
  skip_queue_launcher()
  ## A second queue runs on its own state file. The path that the guard
  ## compares and the path that the R process writes must be the same
  ## one.
  r <- queue_launch_with_stubs(queue_dir = "refs_loobench/_queue_ij")
  expect_equal(r$status, 0L, info = paste(r$out, collapse = "\n"))
  expect_true(grepl("--state refs_loobench/_queue_ij/state.csv", r$inner,
                    fixed = TRUE))
})

test_that("--state=<path> is read as --state <path>", {
  skip_queue_launcher()
  ## Another state file than the one of the guard: the launch stops, in
  ## both forms of the flag.
  r <- queue_launch_with_stubs("--state=x.csv")
  expect_equal(r$status, 2L, info = paste(r$out, collapse = "\n"))
  expect_true(any(grepl("--state argument must be", r$out, fixed = TRUE)))
  expect_identical(r$inner, "")
  expect_equal(queue_launch_with_stubs(c("--state", "x.csv"))$status, 2L)

  ## The accepted path in the `=` form reaches run_queue.R as two words,
  ## and the launcher adds no second `--state` next to it.
  ok <- queue_launch_with_stubs("--state=refs_loobench/_queue/state.csv")
  expect_equal(ok$status, 0L, info = paste(ok$out, collapse = "\n"))
  expect_true(grepl("--state refs_loobench/_queue/state.csv", ok$inner,
                    fixed = TRUE))
  expect_equal(lengths(regmatches(ok$inner, gregexpr("--state", ok$inner,
                                                     fixed = TRUE))), 1L)
})

test_that("the other queue arguments reach run_queue.R unchanged", {
  skip_queue_launcher()
  r <- queue_launch_with_stubs(c("--rows", "1:3", "--max-masters", "2"))
  expect_equal(r$status, 0L, info = paste(r$out, collapse = "\n"))
  expect_true(grepl("--rows 1:3 --max-masters 2", r$inner, fixed = TRUE))
  expect_true(grepl("--state refs_loobench/_queue/state.csv", r$inner,
                    fixed = TRUE))
})

## ── the process guard ─────────────────────────────────────────────────

test_that("a queue on the same state file refuses a launch, in both flag forms", {
  skip_queue_launcher()
  ## Two queues on one state.csv submit every row twice. The guard reads
  ## the argument list of each run_queue.R process, so both forms of the
  ## flag must match.
  for (eq in c(FALSE, TRUE)) {
    r <- queue_launch_with_stubs(
      procs = list(queue_proc(4711, QUEUE_STATE_DEFAULT, eq = eq)))
    expect_equal(r$status, 4L, info = paste(r$out, collapse = "\n"))
    expect_true(any(grepl(sprintf("already uses %s", QUEUE_STATE_DEFAULT),
                          r$out, fixed = TRUE)))
    expect_true(any(grepl("(pid 4711", r$out, fixed = TRUE)))
    ## Nothing is started: the tmux stub records no session.
    expect_false(r$started)
    expect_identical(r$inner, "")
  }
})

test_that("a queue on another state file does not refuse a launch", {
  skip_queue_launcher()
  ## A second queue with its own state file (LOOBENCH_QUEUE_DIR) runs at
  ## the same time. The guard refuses a second queue on one state file
  ## and nothing else; the worker caps of the two add up, and the
  ## launcher says so.
  r <- queue_launch_with_stubs(
    procs = list(queue_proc(4712, "refs_loobench/_queue_ij/state.csv")))
  expect_equal(r$status, 0L, info = paste(r$out, collapse = "\n"))
  expect_true(any(grepl("different state file", r$out, fixed = TRUE)))
  expect_true(any(grepl("(pid 4712", r$out, fixed = TRUE)))
  expect_true(r$started)
  expect_true(grepl("--state refs_loobench/_queue/state.csv", r$inner,
                    fixed = TRUE))
})

test_that("a relative state path of the package tree refuses a launch", {
  skip_queue_launcher()
  ## One file has many spellings. The guard resolves the `--state` value
  ## of the process against the working directory of that process, and
  ## compares absolute paths.
  rel <- "./refs_loobench/_queue/../_queue/state.csv"
  r <- queue_launch_with_stubs(
    procs = list(queue_proc(4721, rel, cwd = "@pkg")))
  expect_equal(r$status, 4L, info = paste(r$out, collapse = "\n"))
  expect_true(any(grepl("(pid 4721", r$out, fixed = TRUE)))
  expect_false(r$started)
  expect_identical(r$inner, "")
  ## The `=` form of the flag resolves the same way.
  r_eq <- queue_launch_with_stubs(
    procs = list(queue_proc(4721, rel, eq = TRUE, cwd = "@pkg")))
  expect_equal(r_eq$status, 4L, info = paste(r_eq$out, collapse = "\n"))
})

test_that("the same relative state path in another tree does not refuse", {
  skip_queue_launcher()
  ## The text of the two paths is the same, the files are not: the
  ## process runs in another package tree and writes the state file of
  ## that tree.
  rel <- "./refs_loobench/_queue/../_queue/state.csv"
  r <- queue_launch_with_stubs(
    procs = list(queue_proc(4722, rel, cwd = "@other")))
  expect_equal(r$status, 0L, info = paste(r$out, collapse = "\n"))
  expect_true(any(grepl("different state file", r$out, fixed = TRUE)))
  expect_true(any(grepl("(pid 4722", r$out, fixed = TRUE)))
  expect_true(r$started)
  expect_true(grepl("--state refs_loobench/_queue/state.csv", r$inner,
                    fixed = TRUE))
  ## A process in another tree without the flag writes the default state
  ## file of that tree, which is another file as well.
  r2 <- queue_launch_with_stubs(
    procs = list(queue_proc(4723, cwd = "@other")))
  expect_equal(r2$status, 0L, info = paste(r2$out, collapse = "\n"))
  expect_true(any(grepl("different state file", r2$out, fixed = TRUE)))
})

test_that("status lists every queue process", {
  skip_queue_launcher()
  st <- queue_launch_with_stubs(
    mode = "status",
    procs = list(queue_proc(4711, QUEUE_STATE_DEFAULT),
                 queue_proc(4712, "refs_loobench/_queue_ij/state.csv")))
  expect_equal(st$status, 0L, info = paste(st$out, collapse = "\n"))
  expect_true(any(grepl("queue pid(s): 4711 4712", st$out, fixed = TRUE)))
  expect_true(any(grepl("lbqtest (absent)", st$out, fixed = TRUE)))
  ## `status` reads; it starts and stops nothing.
  expect_false(st$started)
})

test_that("stop names the queue of this state file and not the other one", {
  skip_queue_launcher()
  ## `stop` without `--confirm` is a listing: it must show which pid it
  ## would stop. The other queue keeps its own state file and is
  ## reported on a separate line.
  sp <- queue_launch_with_stubs(
    mode = "stop",
    procs = list(queue_proc(4711, QUEUE_STATE_DEFAULT),
                 queue_proc(4712, "refs_loobench/_queue_ij/state.csv")))
  expect_equal(sp$status, 0L, info = paste(sp$out, collapse = "\n"))
  mine <- grep("queue pid(s) :", sp$out, fixed = TRUE, value = TRUE)
  expect_length(mine, 1L)
  expect_true(grepl("4711", mine, fixed = TRUE))
  expect_false(grepl("4712", mine, fixed = TRUE))
  others <- grep("all queue pids:", sp$out, fixed = TRUE, value = TRUE)
  expect_length(others, 1L)
  expect_true(grepl("4712", others, fixed = TRUE))
  ## The masters are left alone, and the listing signals nothing.
  expect_true(any(grepl("run_sweep.R process(es), untouched", sp$out,
                        fixed = TRUE)))
  expect_true(any(grepl("dry run", sp$out, fixed = TRUE)))
  expect_false(sp$started)
})

test_that("a queue without the --state flag uses the default state file", {
  skip_queue_launcher()
  ## `exec/run_queue.R` writes refs_loobench/_queue/state.csv when its
  ## command line has no `--state` flag, so such a process is a user of
  ## that file.
  r <- queue_launch_with_stubs(procs = list(queue_proc(4713)))
  expect_equal(r$status, 4L, info = paste(r$out, collapse = "\n"))
  expect_true(any(grepl(sprintf("already uses %s", QUEUE_STATE_DEFAULT),
                        r$out, fixed = TRUE)))
  expect_true(any(grepl("(pid 4713", r$out, fixed = TRUE)))
  expect_false(r$started)
  expect_identical(r$inner, "")

  ## A launch on another state file is a different queue: the process
  ## without the flag does not refuse it.
  r2 <- queue_launch_with_stubs(queue_dir = "refs_loobench/_queue_ij",
                                procs = list(queue_proc(4713)))
  expect_equal(r2$status, 0L, info = paste(r2$out, collapse = "\n"))
  expect_true(grepl("--state refs_loobench/_queue_ij/state.csv", r2$inner,
                    fixed = TRUE))
  expect_true(any(grepl("different state file", r2$out, fixed = TRUE)))
  expect_true(any(grepl("(pid 4713", r2$out, fixed = TRUE)))
})

test_that("the launcher and the queue script name one default state file", {
  sh <- readLines(testthat::test_path("..", "..", "exec", "run_queue_launch.sh"))
  r <- readLines(testthat::test_path("..", "..", "exec", "run_queue.R"))
  expect_true(any(grepl("QUEUE_STATE_DEFAULT='refs_loobench/_queue/state.csv'",
                        sh, fixed = TRUE)))
  expect_true(any(grepl('file.path("refs_loobench", "_queue", "state.csv")',
                        r, fixed = TRUE)))
})
