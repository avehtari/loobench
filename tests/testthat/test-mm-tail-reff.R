## test-mm-tail-reff.R --- the moment-matching tail rule as a sweep
## setting: the registry config, the manifest record
## (`lb_sweep_method_settings()`) and the resume check
## (`lb_mm_tail_conflict()`, `R/sweep_cli.R`). Nothing here fits a model
## and nothing runs moment matching; `test-est-mm.R` covers the rule
## itself.

## A sweep directory with one done rep, output of one method and a
## manifest. `settings` is the `method_settings` record, or NULL for a
## manifest without one.
tail_dir <- function(settings = NULL, column = "elpd_psis_mm",
                     env = parent.frame()) {
  d <- withr::local_tempdir(.local_envir = env)
  df <- data.frame(rep_id = 1L, fold = 1L, mcse_psis = 0.1)
  df[[column]] <- -1
  saveRDS(df, file.path(d, "sleep_rep001.rds"))
  args <- list(cells = "sleep", methods = "psis_mm", S = 400L, reps = 1L,
               root = d, site = "local")
  if (!is.null(settings)) args$method_settings <- settings
  write_sweep_manifest(d, args)
  d
}

test_that("every moment-matching method declares the tail rule", {
  ids <- c("psis_mm", "psis_mm_int_an", "psis_mm_int_qu", "psis_mm_int_la")
  for (id in ids)
    expect_identical(METHOD_REGISTRY[[id]]$config$tail_reff, "one", info = id)
  expect_identical(LB_MM_DEFAULTS$tail_reff, "one")
  expect_identical(.lb_mm_config(list())$tail_reff, "one")
  expect_identical(.lb_mm_config(list(tail_reff = "ess"))$tail_reff, "ess")
  ## The ids with the setting come from the registry config.
  expect_identical(.lb_tail_reff_ids(c("psis", "psis_mm", "mixis")), "psis_mm")
  expect_setequal(.lb_tail_reff_ids(ids), ids)
  expect_length(.lb_tail_reff_ids(c("psis", "no_such_method")), 0L)
  ## `--config psis_mm.tail_reff=ess` is a legal patch, so the key must
  ## be in the registry config.
  expect_identical(lb_parse_config("psis_mm.tail_reff=ess"),
                   list(psis_mm = list(tail_reff = "ess")))
})

test_that("the manifest records the tail rule of each MM method of the cell", {
  expect_null(lb_sweep_method_settings(c("psis", "mixis"), NULL))
  rec <- lb_sweep_method_settings(c("psis", "psis_mm"), NULL)
  expect_identical(names(rec), "psis_mm")
  expect_identical(rec$psis_mm$tail_reff, "one")
  ## The `--config` patch of the launch is the effective value.
  patched <- lb_sweep_method_settings("psis_mm",
                                      list(psis_mm = list(tail_reff = "ess")))
  expect_identical(patched$psis_mm$tail_reff, "ess")
  ## A patch of another method does not change this one.
  other <- lb_sweep_method_settings(c("psis_mm", "psis_mm_int_an"),
                                    list(psis_mm_int_an =
                                           list(tail_reff = "ess")))
  expect_identical(other$psis_mm$tail_reff, "one")
  expect_identical(other$psis_mm_int_an$tail_reff, "ess")
  expect_identical(.lb_method_tail_reff("psis_mm"), "one")

  ## The field reaches the manifest file of a dry run.
  root <- withr::local_tempdir()
  capture.output(res <- run_sweep("sleep", methods = c("psis", "psis_mm"),
                                  reps = 2, allow_reduced_reps = TRUE,
                                  site = "local", root = root, dry_run = TRUE))
  m <- jsonlite::read_json(file.path(res$cells$dir, "_sweep_manifest.json"),
                           simplifyVector = TRUE)
  expect_identical(names(m$method_settings), "psis_mm")
  expect_identical(m$method_settings$psis_mm$tail_reff, "one")
  ## A sweep without an MM method records no settings.
  capture.output(res2 <- run_sweep("sleep", methods = "psis", reps = 2,
                                   allow_reduced_reps = TRUE, site = "local",
                                   root = root, dry_run = TRUE))
  m2 <- jsonlite::read_json(file.path(res2$cells$dir, "_sweep_manifest.json"))
  expect_null(m2$method_settings)
})

test_that("a resume with another tail rule stops and names both values", {
  ## A manifest without the record holds output of the `ess` rule, so
  ## the default `one` does not resume it.
  d <- tail_dir()
  err <- lb_mm_tail_conflict(d, "sleep", "psis_mm", NULL)$error
  expect_false(is.null(err))
  expect_match(err, "psis_mm (ess in the directory, one in this launch)",
               fixed = TRUE)
  expect_match(err, "--config psis_mm.tail_reff=ess", fixed = TRUE)
  expect_match(err, "another tag", fixed = TRUE)
  ## The rule of the directory continues it.
  expect_null(lb_mm_tail_conflict(d, "sleep", "psis_mm",
                                  list(psis_mm = list(tail_reff = "ess")))$error)

  ## A manifest that records the rule: the same value continues, the
  ## other one stops.
  d_one <- tail_dir(lb_sweep_method_settings("psis_mm", NULL))
  expect_null(lb_mm_tail_conflict(d_one, "sleep", "psis_mm", NULL)$error)
  err2 <- lb_mm_tail_conflict(d_one, "sleep", "psis_mm",
                              list(psis_mm = list(tail_reff = "ess")))$error
  expect_match(err2, "psis_mm (one in the directory, ess in this launch)",
               fixed = TRUE)

  ## An integrated MM method is checked by its own column.
  d_int <- tail_dir(column = "elpd_psis_mm_int_an")
  expect_match(lb_mm_tail_conflict(d_int, "sleep_group", "psis_mm_int_an",
                                   NULL)$error,
               "psis_mm_int_an (ess in the directory", fixed = TRUE)
  ## Two methods in one message.
  d_both <- tail_dir(column = "elpd_psis_mm")
  saveRDS(data.frame(rep_id = 1L, fold = 1L, elpd_psis_mm = -1,
                     elpd_psis_mm_int_an = -1),
          file.path(d_both, "sleep_rep001.rds"))
  both <- lb_mm_tail_conflict(d_both, "sleep",
                              c("psis_mm", "psis_mm_int_an"), NULL)$error
  expect_match(both, "psis_mm (ess", fixed = TRUE)
  expect_match(both, "psis_mm_int_an (ess", fixed = TRUE)
})

test_that("a directory without moment-matching output does not stop a launch", {
  ## No MM method in the launch.
  d <- tail_dir()
  expect_null(lb_mm_tail_conflict(d, "sleep", c("psis", "mixis"), NULL)$error)
  ## MM in the launch, no MM column in the output.
  d_psis <- tail_dir(column = "elpd_psis")
  expect_null(lb_mm_tail_conflict(d_psis, "sleep", "psis_mm", NULL)$error)
  ## An empty directory, and a directory that does not exist.
  empty <- withr::local_tempdir()
  expect_null(lb_mm_tail_conflict(empty, "sleep", "psis_mm", NULL)$error)
  expect_null(lb_mm_tail_conflict(file.path(empty, "no_such_dir"), "sleep",
                                  "psis_mm", NULL)$error)
})

test_that("run_sweep stops on a resume with another tail rule", {
  root <- withr::local_tempdir()
  d <- resume_dir_for(resolve_model("sleep"), 400L, "mm", root = root)
  dir.create(d, recursive = TRUE)
  saveRDS(data.frame(rep_id = 1L, fold = 1L, elpd_psis_mm = -1),
          file.path(d, "sleep_rep001.rds"))
  write_sweep_manifest(d, list(cells = "sleep", methods = "psis_mm", S = 400L,
                               reps = 1L, root = root, site = "local"))
  ## `smoke = TRUE` runs at S = 400, the S of the directory above.
  sweep_args <- function(...)
    list(methods = "psis_mm", smoke = TRUE, tag = "mm", root = root,
         site = "local", dry_run = TRUE, ...)
  expect_error(
    capture.output(do.call(run_sweep, c(list("sleep"), sweep_args()))),
    "another moment-matching tail rule")
  ## The rule of the directory runs, also through `--config`.
  out <- capture.output(
    res <- do.call(run_sweep,
                   c(list("sleep"),
                     sweep_args(config = "psis_mm.tail_reff=ess"))))
  expect_identical(res$status, "dry run")
  expect_true(any(grepl("psis_mm.tail_reff=ess", out, fixed = TRUE)))
})
