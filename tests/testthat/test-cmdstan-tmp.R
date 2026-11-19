## test-cmdstan-tmp.R --- the removal of CmdStan temporary files at the
## end of a task (`.lb_cmdstan_tmp_files()`, `.lb_cmdstan_tmp_cleanup()`,
## `run_task()` in `R/worker.R`). No CmdStan, no fit: the files are
## written by hand with the names that cmdstanr uses.

## The names that cmdstanr writes to `tempdir()`.
CMDSTAN_NAMES <- c(
  "sleep_brms-202611190930-1-4f2a9c.csv",
  "sleep_brms-202611190930-01-4f2a9c.csv",
  "sleep_brms-202611190930-4-4f2a9c-stdout.txt",
  "sleep_brms-202611190930-1-4f2a9c_config.json",
  "sleep_brms-202611190930-1-4f2a9c_metric.json",
  "sleep_brms-diagnostic-202611190930-2-0a1b2c3.csv",
  "sleep_brms-profile-202611190930-3-abcdef.csv",
  "fittedParams-202611190930-1-123abc.csv",
  "standata-1a2b3c4d.json",
  "init-5e6f7a8b_1.json",
  "inv_metric-1-9c8d7e.json")
## Names that must stay: other files, cmdstanr's per-model files, and
## near misses of the pattern.
OTHER_NAMES <- c("data.csv", "notes.txt", "fold0001.rds",
                 "model-1234.json.bak", "sleep_brms-2026-1-abc.csv",
                 "sleep_brms", "model-1a2b.hpp", "file1a2b.json",
                 "sleep_brms-20261119093-1-4f2a9c.csv")

test_that("the pattern matches the cmdstanr names and nothing else", {
  d <- withr::local_tempdir()
  file.create(file.path(d, c(CMDSTAN_NAMES, OTHER_NAMES)))
  dir.create(file.path(d, "loobench_stan"))
  dir.create(file.path(d, "loobench_stan_ab12"))
  file.create(file.path(d, "loobench_stan", "standata-in-subdir.json"))
  expect_setequal(basename(.lb_cmdstan_tmp_files(d)), CMDSTAN_NAMES)
})

test_that("the cleanup removes only the files that are new", {
  d <- withr::local_tempdir()
  old <- file.path(d, CMDSTAN_NAMES[1:2])
  file.create(old)
  before <- .lb_cmdstan_tmp_files(d)
  new_files <- file.path(d, CMDSTAN_NAMES[-(1:2)])
  file.create(c(new_files, file.path(d, OTHER_NAMES)))
  utils::capture.output(n <- .lb_cmdstan_tmp_cleanup(before, d))
  expect_identical(n, length(new_files))
  expect_true(all(file.exists(old)))
  expect_false(any(file.exists(new_files)))
  expect_true(all(file.exists(file.path(d, OTHER_NAMES))))
  utils::capture.output(n0 <- .lb_cmdstan_tmp_cleanup(before, d))
  expect_identical(n0, 0L)
})

## A stub adapter and estimator that write cmdstanr-named files to
## `tempdir()`, as a fit and a generated-quantities pass do. `made`
## collects the paths. `fail` makes the estimator raise.
tmp_runtime <- function(made, fail = FALSE) {
  tmp <- tempdir()
  adapter <- list(
    load_data = function(spec) list(data = data.frame(y = 1:2)),
    fit_full = function(spec, rep_id, sampling, data = NULL) {
      f <- file.path(tmp, "lbtest-202611190931-1-bbbbbb.csv")
      file.create(f)
      made$files <- c(made$files, f)
      structure(list(fit = NULL, model = NULL, standata = list(N = 2L),
                     draws = NULL, log_lik = NULL, diag = list(),
                     meta = list(cell = spec$id, rep_id = as.integer(rep_id),
                                 target = "full", S = 200L, seed = 1L)),
                class = "lb_bundle")
    },
    n_obs = function(spec, data) 2L)
  est <- function(ad, spec, full, fold, config, rep_id, sampling, memo) {
    f <- file.path(tmp, sprintf("standata-lbtest%d.json", as.integer(fold)))
    file.create(f)
    made$files <- c(made$files, f)
    ## The files of the task exist while the task runs.
    stopifnot(all(file.exists(made$files)))
    if (fail) stop("stub failure")
    list(elpd_psis = -1, mcse_psis = 0.1, k_psis = 0.3)
  }
  list(adapter = adapter, estimators = list(psis = est))
}

test_that("run_task removes the CmdStan files of its own fits", {
  out <- withr::local_tempdir()
  ## A file of an earlier fit, written before the task.
  old <- file.path(tempdir(), "lbtest-202611190930-1-aaaaaa.csv")
  file.create(old)
  made <- new.env()
  made$files <- character(0)
  withr::defer(unlink(c(old, made$files)))
  utils::capture.output(run_task(
    resolve_model("sleep"), "psis", rep_id = 1L, fold_set = 1:2, out_dir = out,
    sampling = list(chains = 4L, iter_sampling = 50L),
    runtime = tmp_runtime(made)))
  expect_length(made$files, 3L)
  expect_false(any(file.exists(made$files)))
  expect_true(file.exists(old))
  ## The rep-level fits are dropped with their files.
  expect_length(ls(.lb_rep_fit_cache, all.names = TRUE), 0L)
})

test_that("run_task removes the CmdStan files also when a fold fails", {
  out <- withr::local_tempdir()
  made <- new.env()
  made$files <- character(0)
  withr::defer(unlink(made$files))
  utils::capture.output(expect_error(run_task(
    resolve_model("sleep"), "psis", rep_id = 1L, fold_set = 1:2, out_dir = out,
    sampling = list(chains = 4L, iter_sampling = 50L),
    runtime = tmp_runtime(made, fail = TRUE)), class = "lb_task_error"))
  expect_gt(length(made$files), 0L)
  expect_false(any(file.exists(made$files)))
})
