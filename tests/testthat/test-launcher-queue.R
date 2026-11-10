## test-launcher-queue.R --- `exec/run_queue_launch.sh` always names the
## state file of the queue.
##
## The process guard of the launcher finds a running queue by the
## `--state <path>` words of its argument list, and `stop --confirm`
## reads the same list. A queue started without the flag is invisible to
## both: a second launch then starts a second queue on one state file,
## and every row is submitted twice. The tests run the launcher with
## stub `tmux` and `pgrep`: the stub records the command of the tmux
## session and starts nothing.

QUEUE_LAUNCHER <- normalizePath(testthat::test_path("..", "..", "exec",
                                                    "run_queue_launch.sh"),
                                mustWork = FALSE)

## Run the launcher with `queue_args` after `--`; return its exit
## status, its output and the command line that the tmux session would
## run.
queue_launch_with_stubs <- function(queue_args = character(0),
                                    queue_dir = NA) {
  d <- withr::local_tempdir()
  bin <- file.path(d, "bin")
  dir.create(bin)
  pkg <- file.path(d, "pkg")
  dir.create(file.path(pkg, "exec"), recursive = TRUE)
  file.create(file.path(pkg, "exec", "run_queue.R"))
  file.create(file.path(pkg, "exec", "run_sweep_launch.sh"))
  writeLines(c("#!/bin/sh",
               "case \"$1\" in",
               "  has-session) [ -f \"$STUB_DIR/started\" ] ;;",
               "  new-session) printf '%s\\n' \"$@\" > \"$STUB_DIR/args\"",
               "               touch \"$STUB_DIR/started\" ;;",
               "esac"),
             file.path(bin, "tmux"))
  writeLines(c("#!/bin/sh", "exit 1"), file.path(bin, "pgrep"))
  Sys.chmod(file.path(bin, c("tmux", "pgrep")), "0755")
  withr::local_envvar(PATH = paste(bin, Sys.getenv("PATH"), sep = ":"),
                      STUB_DIR = d, LOOBENCH_DIR = pkg,
                      LOOBENCH_SKIP_MODULES = "1",
                      LOOBENCH_QUEUE_SESSION = "lbqtest",
                      LOOBENCH_QUEUE_DIR = queue_dir)
  out <- suppressWarnings(system2(
    "bash", c(QUEUE_LAUNCHER, if (length(queue_args)) c("--", queue_args)),
    stdout = TRUE, stderr = TRUE))
  args_file <- file.path(d, "args")
  list(status = attr(out, "status") %||% 0L, out = out,
       inner = if (file.exists(args_file))
                 paste(readLines(args_file), collapse = "\n") else "")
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
