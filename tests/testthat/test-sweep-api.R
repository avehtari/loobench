## test-sweep-api.R --- the R interface of a sweep: plan_sweep() and
## run_sweep() (`R/sweep.R`). Plans and dry runs only: nothing is fitted.
## (`local_user_project()` is in `helper-user-project.R`.)

test_that("plan_sweep gives S from chains and iter_sampling", {
  pl <- plan_sweep("sleep", methods = "psis", reps = 2, allow_reduced_reps = TRUE)
  expect_s3_class(pl, "lb_sweep_plan")
  d <- as.data.frame(pl)
  expect_identical(d$cell, "sleep")
  expect_identical(d$S, 4000L)
  expect_identical(d$folds, 144L)
  expect_identical(pl$args$sampler_patch, NULL)
  expect_output(print(pl), "sleep", fixed = TRUE)
  expect_identical(as.data.frame(plan_sweep("sleep", "psis", reps = 2,
                                            allow_reduced_reps = TRUE,
                                            iter_sampling = 500))$S, 2000L)
  p2 <- plan_sweep("sleep", "psis", reps = 2, allow_reduced_reps = TRUE,
                   chains = 2, iter_sampling = 2000, iter_warmup = 300)
  expect_identical(as.data.frame(p2)$S, 4000L)
  expect_identical(p2$args$sampler_patch$chains, 2L)
  expect_identical(p2$args$sampler_patch$iter_warmup, 300L)
  expect_identical(lb_cell_sampler(p2$args, p2$plan$cells$sleep)$iter_sampling, 2000L)
})

test_that("smoke, reference and reduced reps follow the script's rules", {
  sm <- plan_sweep("sleep", "psis", smoke = TRUE)
  expect_identical(as.data.frame(sm)$S, 400L)
  expect_identical(sm$args$reps, 1L)
  expect_true(sm$args$test)
  ## A reference sweep uses the cell's reference S, unless iter_sampling is
  ## given.
  expect_identical(as.data.frame(plan_sweep("sleep", "reference"))$S, 16000L)
  expect_identical(as.data.frame(plan_sweep("sleep", "reference",
                                            iter_sampling = 1000))$S, 4000L)
  expect_error(plan_sweep("sleep", "psis", reps = 2), "allow_reduced_reps")
  expect_error(plan_sweep("sleep", "psis", site = "nowhere"), "site must be one of")
  expect_error(plan_sweep("sleep", "psis", thin = 2), "thin")
  expect_identical(plan_sweep("sleep", "psis", metric = "dense_e")$args$sampler_patch$extra,
                   list(metric = "dense_e"))
})

test_that("plan_sweep and run_sweep take user cells and leave no state", {
  proj <- local_user_project()
  my <- read_cells(file.path(proj, "cells.R"))
  pl <- plan_sweep(my$mysleep_group, methods = "headline", smoke = TRUE)
  expect_identical(as.data.frame(pl)$folds, 18L)
  expect_true(grepl("psis_int_an", as.data.frame(pl)$methods))
  expect_identical(registry_ids(), names(MODEL_REGISTRY))
  ## A list from read_cells(): both cells.
  expect_identical(as.data.frame(plan_sweep(my, "psis_mm", smoke = TRUE))$cell,
                   c("mysleep", "mysleep_group"))

  out <- capture.output(res <- run_sweep(my, methods = "psis_mm", site = "local",
                                         smoke = TRUE, dry_run = TRUE))
  expect_s3_class(res, "lb_sweep_result")
  expect_identical(res$status, "dry run")
  expect_identical(res$exit_status, 0L)
  expect_identical(registry_ids(), names(MODEL_REGISTRY))
  dir_g <- res$cells$dir[res$cells$cell == "mysleep_group"]
  m <- jsonlite::read_json(file.path(dir_g, "_sweep_manifest.json"))
  expect_identical(m$user_cell$entry$id, "mysleep_group")
  expect_identical(m$user_cell$file, file.path(proj, "cells.R"))
  expect_identical(m$sampler$iter_sampling, 100L)
  expect_identical(m$sampler$chains, 4L)
  expect_output(print(res), "dry run", fixed = TRUE)
  expect_identical(as.data.frame(res)$cell, c("mysleep", "mysleep_group"))
})

test_that("the daemons get the package root, not its inst/ directory", {
  withr::local_options(loobench.root = NULL)
  d <- .lb_pkg_dir()
  expect_true(file.exists(file.path(d, "DESCRIPTION")))
  expect_false(identical(basename(d), "inst"))
  withr::local_options(loobench.root = "/some/tree")
  expect_identical(.lb_pkg_dir(), normalizePath("/some/tree", mustWork = FALSE))
})
