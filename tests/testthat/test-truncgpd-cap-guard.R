## test-truncgpd-cap-guard.R --- the finite-sample cap of the truncGPD
## fields as a sweep setting: the manifest field `truncgpd_cap` and the
## resume check (`lb_truncgpd_cap_conflict()`, `R/sweep_cli.R`). Nothing
## here fits a model.

## A sweep directory with one done rep, the columns `cols` and a
## manifest. `cap` is the recorded cap, or NULL for a manifest without
## the field.
cap_dir <- function(cap = NULL, cols = c("elpd_psis", "bias_jensen_truncgpd_psis"),
                    env = parent.frame()) {
  d <- withr::local_tempdir(.local_envir = env)
  df <- data.frame(rep_id = 1L, fold = 1L)
  for (cc in cols) df[[cc]] <- -1
  saveRDS(df, file.path(d, "sleep_rep001.rds"))
  args <- list(cells = "sleep", methods = "psis", S = 400L, reps = 1L,
               root = d, site = "local")
  if (!is.null(cap)) args$truncgpd_cap <- cap
  write_sweep_manifest(d, args)
  d
}

test_that("the default cap is q95", {
  expect_identical(LB_TRUNCGPD_DEFAULT_CAP, "q95")
})

test_that("a resume into output of another cap stops", {
  ## A manifest without the field holds output of the cap `S^k`.
  err <- lb_truncgpd_cap_conflict(cap_dir(), "sleep")$error
  expect_false(is.null(err))
  expect_match(err, "cap rule s_pow_k; this code uses q95", fixed = TRUE)
  expect_match(err, "another tag", fixed = TRUE)
  ## The same cap continues.
  expect_null(lb_truncgpd_cap_conflict(cap_dir("q95"), "sleep")$error)
  expect_match(lb_truncgpd_cap_conflict(cap_dir("q90"), "sleep")$error,
               "cap rule q90", fixed = TRUE)
  ## No truncGPD column, no output or no directory: no stop.
  expect_null(lb_truncgpd_cap_conflict(cap_dir(cols = "elpd_mixis"), "sleep")$error)
  empty <- withr::local_tempdir()
  expect_null(lb_truncgpd_cap_conflict(empty, "sleep")$error)
  expect_null(lb_truncgpd_cap_conflict(file.path(empty, "none"), "sleep")$error)
})

test_that("the cap reaches the manifest of a dry run", {
  root <- withr::local_tempdir()
  capture.output(res <- run_sweep("sleep", methods = "psis", reps = 2,
                                  allow_reduced_reps = TRUE, site = "local",
                                  root = root, dry_run = TRUE))
  m <- jsonlite::read_json(file.path(res$cells$dir, "_sweep_manifest.json"),
                           simplifyVector = TRUE)
  expect_identical(m$truncgpd_cap, "q95")
})
