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
  ids <- c("psis_mm", "psis_mm_int_an", "psis_mm_int_qu", "psis_mm_int_la",
           "psis_mm_int_la_isc")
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

test_that("a bad tail rule stops the launch and the estimator", {
  ## At the `--config` parser, before any task runs.
  for (bad in c("ESS", "One", "1", "TRUE"))
    expect_error(lb_parse_config(sprintf("psis_mm.tail_reff=%s", bad)),
                 "takes \"one\" or \"ess\"", fixed = TRUE)
  expect_error(lb_parse_config("psis_mm.tail_reff=ESS"),
               "method 'psis_mm' key 'tail_reff'", fixed = TRUE)
  ## The same check on a `config` list of `run_sweep()`.
  expect_error(lb_check_config(list(psis_mm = list(tail_reff = "ESS")),
                               "run_sweep(config=)"),
               "run_sweep(config=): method 'psis_mm' key 'tail_reff' takes",
               fixed = TRUE)
  expect_error(lb_check_config(list(psis_mm = list(tail_reff = 1))),
               "not 1", fixed = TRUE)
  expect_identical(lb_check_config(list(psis_mm = list(tail_reff = "ess"))),
                   list(psis_mm = list(tail_reff = "ess")))
  ## At the estimator: the MM call runs inside a tryCatch, so the value
  ## must stop the configuration step.
  for (bad in list("ESS", 1, NA_character_, c("one", "ess"), NULL))
    expect_error(.lb_mm_config(list(tail_reff = bad)),
                 "tail_reff must be \"one\" or \"ess\"", fixed = TRUE)
  expect_identical(.lb_mm_config(list(tail_reff = "ess"))$tail_reff, "ess")
  ## And in the MM copy itself, the last check before a PSIS step.
  expect_error(.lb_loo_moment_match(NULL, NULL, tail_reff = "ESS"),
               "is not known")
  ## A sweep with the bad value stops before it writes.
  expect_error(run_sweep("sleep", methods = "psis_mm", smoke = TRUE,
                         site = "local", dry_run = TRUE,
                         config = list(psis_mm = list(tail_reff = "ESS"))),
               "takes \"one\" or \"ess\"", fixed = TRUE)
})

test_that("a relaunch of other methods keeps the records of the output", {
  ## The real manifest write path: `lb_sweep_carry_records()` before
  ## `write_sweep_manifest()`, as `.lb_run_sweep_args()` calls it. No
  ## dry run and no fit.
  root <- withr::local_tempdir()
  spec <- resolve_model("sleep")
  d <- resume_dir_for(spec, 400L, "carry", root = root)
  dir.create(d, recursive = TRUE)
  my <- read_methods(local_methods_file(IS_RAW))
  saveRDS(data.frame(rep_id = 1L, fold = 1L, elpd_psis = -1, elpd_psis_mm = -1,
                     elpd_is_raw = -1),
          file.path(d, "sleep_rep001.rds"))
  write_manifest <- function(methods, user_methods = list()) {
    entry <- list(cells = "sleep", methods = methods, S = 400L, reps = 1L,
                  root = root, site = "local",
                  method_settings = lb_sweep_method_settings(methods, NULL),
                  user_methods = lb_sweep_user_methods(user_methods, methods))
    write_sweep_manifest(d, lb_sweep_carry_records(d, entry))
  }
  ## Launch 1: the moment-matching method and the user method.
  write_manifest(c("psis_mm", "is_raw"), my)
  ## Launch 2: `psis` only. The records of the output stay.
  write_manifest("psis")
  m <- jsonlite::read_json(file.path(d, "_sweep_manifest.json"),
                           simplifyVector = TRUE)
  expect_identical(m$method_settings$psis_mm$tail_reff, "one")
  expect_identical(m$user_methods$is_raw$estimate_md5,
                   .lb_method_md5(my$is_raw))
  ## So the two guards still stop a launch with another definition.
  expect_match(lb_mm_tail_conflict(d, "sleep", "psis_mm",
                                   list(psis_mm = list(tail_reff = "ess")))$error,
               "psis_mm (one in the directory, ess in this launch)",
               fixed = TRUE)
  other <- my
  other$is_raw$estimate <- function(ad, spec, full, fold, config, rep_id,
                                    sampling, memo) list()
  expect_match(lb_user_method_conflict(d, "sleep", "is_raw", other)$error,
               "another definition of method is_raw", fixed = TRUE)
  ## A record of a method whose column the output does not hold is not
  ## carried: nothing claims that output.
  write_sweep_manifest(d, lb_sweep_carry_records(
    d, list(cells = "sleep", methods = "psis", S = 400L, reps = 1L,
            root = root, site = "local",
            method_settings = list(psis_mm_int_an =
                                     list(tail_reff = "ess")))))
  m2 <- jsonlite::read_json(file.path(d, "_sweep_manifest.json"),
                            simplifyVector = TRUE)
  expect_setequal(names(m2$method_settings), c("psis_mm", "psis_mm_int_an"))
  write_sweep_manifest(d, lb_sweep_carry_records(
    d, list(cells = "sleep", methods = "psis", S = 400L, reps = 1L,
            root = root, site = "local")))
  m3 <- jsonlite::read_json(file.path(d, "_sweep_manifest.json"),
                            simplifyVector = TRUE)
  expect_identical(names(m3$method_settings), "psis_mm")
})

test_that("the headline keyword triggers the tail-rule guard", {
  ## `headline` resolves `psis_mm` on a LOO cell, so a launch that
  ## names no method also meets the guard.
  root <- withr::local_tempdir()
  d <- resume_dir_for(resolve_model("sleep"), 400L, "hl", root = root)
  dir.create(d, recursive = TRUE)
  saveRDS(data.frame(rep_id = 1L, fold = 1L, elpd_psis_mm = -1),
          file.path(d, "sleep_rep001.rds"))
  ## The sampler record of the launch, so the tail-rule check is the
  ## first one that fires (`sleep` runs at 18 significant digits).
  write_sweep_manifest(d, list(cells = "sleep", methods = "psis_mm", S = 400L,
                               reps = 1L, root = root, site = "local",
                               sampler = sampling_for("sleep", 400L),
                               method_settings =
                                 list(psis_mm = list(tail_reff = "ess"))))
  expect_true("psis_mm" %in% resolve_methods("headline", resolve_model("sleep")))
  expect_error(
    capture.output(run_sweep("sleep", methods = "headline", smoke = TRUE,
                             tag = "hl", root = root, site = "local",
                             dry_run = TRUE)),
    "another moment-matching tail rule")
  ## With the rule of the directory the same launch continues.
  capture.output(res <- run_sweep("sleep", methods = "headline", smoke = TRUE,
                                  tag = "hl", root = root, site = "local",
                                  dry_run = TRUE,
                                  config = "psis_mm.tail_reff=ess"))
  expect_identical(res$status, "dry run")
})

# ── The audit side: which tail rule produced a scored row ─────────────

## One rep of an arm that carries `psis` and `psis_mm`.
tail_arm_rep <- function(cell, rep_id, err = 0) {
  audit_toy_frame(cell, rep_id, 400L,
                  elpd_psis = AUDIT_BASE, mcse_psis = 0.1, k_psis = 0.2,
                  elpd_psis_mm = AUDIT_BASE + err / length(AUDIT_FOLDS),
                  mcse_psis_mm = 0.1, k_psis_mm = 0.2,
                  mm_psis_mm_applied = FALSE)
}

## A results root with one arm per entry of `rules`: the name is the
## tag, the value the recorded tail rule, `NA` for a manifest without a
## record.
tail_audit_root <- function(rules = list(mm = "one"), cells = "sleep",
                            root = new_tempdir()) {
  for (cell in cells) {
    for (r in 1:3)
      audit_write_rep(root, cell, 1600L, audit_ref_rep(cell, r), "ref")
    for (tag in names(rules)) {
      d <- NULL
      for (r in 1:3)
        d <- audit_write_rep(root, cell, 400L, tail_arm_rep(cell, r), tag)
      entry <- list(cells = cell, methods = "psis_mm", S = 400L, reps = 3L,
                    root = root, site = "local")
      if (!is.na(rules[[tag]]))
        entry$method_settings <- list(psis_mm = list(tail_reff = rules[[tag]]))
      write_sweep_manifest(d, entry)
    }
  }
  root
}

test_that("the audit records the tail rule of a scored row", {
  root <- tail_audit_root(list(mm = "one"))
  out <- utils::capture.output(
    tbl <- audit_table(root, cells = "sleep", S = 400L, ref_S = 1600L))
  expect_true("psis_mm" %in% tbl$method)
  prov <- attr(tbl, "provenance")$method_settings
  expect_identical(names(prov), c("cell", "method", "arm", "tail_reff"))
  expect_equal(nrow(prov), 1L)
  expect_identical(prov$cell, "sleep")
  expect_identical(prov$method, "psis_mm")
  expect_identical(prov$arm, "mm")
  expect_identical(prov$tail_reff, "one")
  ## One rule: no warning.
  expect_length(grep("tail rules", out), 0L)
  ## A manifest without the record belongs to the `ess` rule.
  root2 <- tail_audit_root(list(mm = NA))
  utils::capture.output(
    tbl2 <- audit_table(root2, cells = "sleep", S = 400L, ref_S = 1600L))
  expect_identical(attr(tbl2, "provenance")$method_settings$tail_reff, "ess")
  ## A table without a moment-matching row records nothing.
  utils::capture.output(
    tbl3 <- audit_table(root, cells = "sleep", methods = "psis", S = 400L,
                        ref_S = 1600L))
  expect_null(attr(tbl3, "provenance")$method_settings)
})

test_that("the audit warns when two arms or two cells mix the tail rules", {
  ## Two arms of one cell, two rules. `mm` comes first in
  ## `LB_ARM_PRIORITY`, so it scores the row.
  root <- tail_audit_root(list(mm = "one", pmm = NA))
  out <- utils::capture.output(
    tbl <- audit_table(root, cells = "sleep", S = 400L, ref_S = 1600L))
  said <- grep("two moment-matching tail rules in one cell", out, value = TRUE)
  expect_length(said, 1L)
  expect_match(said, "psis_mm", fixed = TRUE)
  expect_match(said, "arm mm: one", fixed = TRUE)
  expect_match(said, "arm pmm: ess", fixed = TRUE)
  prov <- attr(tbl, "provenance")$method_settings
  expect_identical(prov$arm, "mm")
  expect_identical(prov$tail_reff, "one")

  ## Two cells, one rule each: the rows of the method are not
  ## comparable across the cells.
  root2 <- tail_audit_root(list(mm = "one"), cells = "sleep")
  tail_audit_root(list(mm = NA), cells = "roaches_p", root = root2)
  out2 <- utils::capture.output(
    tbl2 <- audit_table(root2, cells = c("sleep", "roaches_p"), S = 400L,
                        ref_S = 1600L))
  said2 <- grep("two moment-matching tail rules in one audit", out2,
                value = TRUE)
  expect_length(said2, 1L)
  expect_match(said2, "sleep/mm: one", fixed = TRUE)
  expect_match(said2, "roaches_p/mm: ess", fixed = TRUE)
  prov2 <- attr(tbl2, "provenance")$method_settings
  expect_setequal(prov2$cell, c("sleep", "roaches_p"))
  expect_setequal(prov2$tail_reff, c("one", "ess"))
})

test_that("run_sweep stops on a resume with another tail rule", {
  root <- withr::local_tempdir()
  d <- resume_dir_for(resolve_model("sleep"), 400L, "mm", root = root)
  dir.create(d, recursive = TRUE)
  saveRDS(data.frame(rep_id = 1L, fold = 1L, elpd_psis_mm = -1),
          file.path(d, "sleep_rep001.rds"))
  write_sweep_manifest(d, list(cells = "sleep", methods = "psis_mm", S = 400L,
                               reps = 1L, root = root, site = "local",
                               ## The sampler of the launch, so the
                               ## tail-rule check fires first.
                               sampler = sampling_for("sleep", 400L)))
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
