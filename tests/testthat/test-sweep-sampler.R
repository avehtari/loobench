## test-sweep-sampler.R --- the sampler settings of a sweep
## (`R/sweep_sampler.R`): the patch, its merge on the daemon, the
## arguments that reach `$sample()`, the manifest record and the resume
## check. Nothing here fits a model.

test_that("the patch keeps the given settings and refuses the reserved ones", {
  expect_null(.lb_sampler_patch())
  p <- .lb_sampler_patch(chains = 2, iter_warmup = 500, adapt_delta = 0.9,
                          max_treedepth = 12, sig_figs = 18,
                          extra = list(metric = "dense_e"))
  expect_identical(p$chains, 2L)
  expect_identical(p$iter_warmup, 500L)
  expect_identical(p$adapt_delta, 0.9)
  expect_identical(p$extra, list(metric = "dense_e"))
  expect_error(.lb_sampler_patch(chains = 0), "chains must be one integer")
  expect_error(.lb_sampler_patch(chains = 2.5), "chains must be one integer")
  expect_error(.lb_sampler_patch(adapt_delta = 1), "adapt_delta must be")
  expect_error(.lb_sampler_patch(sig_figs = 19), "sig_figs must be")
  expect_error(.lb_sampler_patch(extra = list(thin = 2)), "thin")
  expect_error(.lb_sampler_patch(extra = list(seed = 1)), "cannot be set")
  expect_error(.lb_sampler_patch(extra = list(1)), "must be named")
  expect_identical(lb_sampler_label(NULL), "-")
  expect_match(lb_sampler_label(p), "chains=2", fixed = TRUE)
  expect_match(lb_sampler_label(p), "metric=dense_e", fixed = TRUE)
})

test_that("the daemon's sampler is the cell's sampler with the patch, at S", {
  expect_identical(.lb_sampling_with_patch("sleep", 4000L), sampling_for("sleep", 4000L))
  s <- .lb_sampling_with_patch("sleep", 4000L, .lb_sampler_patch(chains = 2))
  expect_identical(s$chains, 2L)
  expect_identical(s$iter_sampling, 2000L)
  ## A cell's registry value stays unless the patch sets it.
  s <- .lb_sampling_with_patch("mcycle_gp-accel_gp", 4000L,
                               .lb_sampler_patch(iter_warmup = 300))
  expect_identical(s$adapt_delta, 0.99)
  expect_identical(s$iter_warmup, 300L)
  s <- .lb_sampling_with_patch("mcycle_gp-accel_gp", 4000L,
                               .lb_sampler_patch(adapt_delta = 0.9,
                                                  extra = list(metric = "dense_e")))
  expect_identical(s$adapt_delta, 0.9)
  expect_identical(s$extra, list(metric = "dense_e"))
  expect_error(.lb_sampling_with_patch("sleep", 4000L, .lb_sampler_patch(chains = 3)),
               "not a multiple of chains")
})

test_that("fit_one_target passes the other $sample() arguments", {
  ## A fake model: `$sample()` reports the names of its arguments.
  m <- new.env()
  m$sample <- function(...) stop(paste(sort(names(list(...))), collapse = ","))
  class(m) <- "CmdStanModel"
  sp <- .lb_sampling_with_patch("sleep", 400L,
                                .lb_sampler_patch(extra = list(metric = "dense_e")))
  expect_error(fit_one_target(m, list(), sp, seed = 1L, init = "random"),
               "metric", fixed = TRUE)
  ## Without `extra` the argument is not there.
  expect_error(fit_one_target(m, list(), sampling_for("sleep", 400L), seed = 1L,
                              init = "random"),
               "^((?!metric).)*$", perl = TRUE)
})

test_that("a daemon builds its sampler from the patch in the runtime", {
  testthat::local_mocked_bindings(run_task = function(spec, sampling, ...) sampling)
  task <- list(cell = "sleep", methods = "psis", rep_id = 1L, fold_set = 1L,
               out_dir = tempdir())
  s <- run_task_on_daemon(task, pkg_dir = ".",
                          runtime = list(S = 4000L,
                                         sampler_patch = .lb_sampler_patch(chains = 2,
                                                                             iter_warmup = 300)))
  expect_identical(s$chains, 2L)
  expect_identical(s$iter_sampling, 2000L)
  expect_identical(s$iter_warmup, 300L)
  ## Without a patch: the cell's sampler at S.
  s <- run_task_on_daemon(task, pkg_dir = ".", runtime = list(S = 4000L))
  attr(s, "worker_task_wall_sec") <- NULL
  expect_identical(s, sampling_for("sleep", 4000L))
})

test_that("the manifest records the sampler, and a resume with another one stops", {
  a <- parse_sweep_args(c("--models", "sleep", "--methods", "psis", "--reps", "2",
                          "--allow-reduced-reps", "--site", "local"))
  p <- .lb_plan_sweep_args(a, fold_count = function(spec) 144L)
  cl <- p$cells$sleep
  rec <- lb_sweep_manifest_entry(a, p, cl, 1:2)$sampler
  expect_identical(rec, sampling_for("sleep", 4000L))
  a2 <- a
  a2$sampler_patch <- .lb_sampler_patch(iter_warmup = 300)
  expect_identical(lb_sweep_manifest_entry(a2, p, cl, 1:2)$sampler$iter_warmup, 300L)

  d <- withr::local_tempdir()
  ## No output yet: any sampler may start there.
  expect_null(lb_sampler_conflict(d, "sleep", 4000L, lb_cell_sampler(a2, cl)))
  saveRDS(data.frame(fold = 1L), file.path(d, "sleep_rep001.rds"))
  ## A manifest without a sampler record counts as the cell's default.
  expect_null(lb_sampler_conflict(d, "sleep", 4000L, lb_cell_sampler(a, cl)))
  m <- lb_sampler_conflict(d, "sleep", 4000L, lb_cell_sampler(a2, cl))
  expect_match(m, "iter_warmup 1000 -> 300", fixed = TRUE)
  expect_match(m, "another tag", fixed = TRUE)
  ## With a recorded sampler, the same settings resume.
  write_sweep_manifest(d, lb_sweep_manifest_entry(a2, p, cl, 1:2))
  expect_null(lb_sampler_conflict(d, "sleep", 4000L, lb_cell_sampler(a2, cl)))
  expect_match(lb_sampler_conflict(d, "sleep", 4000L, lb_cell_sampler(a, cl)),
               "iter_warmup 300 -> 1000", fixed = TRUE)
  ## The banner names the patch.
  expect_true(any(grepl("^  sampler = iter_warmup=300$", lb_sweep_banner_lines(a2, p))))
})

test_that("a dry run stops where the launch would stop on another sampler", {
  root <- withr::local_tempdir()
  pl <- plan_sweep("sleep", "psis", smoke = TRUE, iter_warmup = 300, root = root)
  cl <- pl$plan$cells$sleep
  d <- resume_dir_for(cl$spec, cl$S, "", root = root)
  dir.create(d, recursive = TRUE)
  write_sweep_manifest(d, lb_sweep_manifest_entry(pl$args, pl$plan, cl, 1L))
  saveRDS(data.frame(fold = 1L), file.path(d, "sleep_rep001.rds"))
  ## The dry run writes into a temporary root, but it checks the real one.
  expect_error(capture.output(run_sweep("sleep", "psis", smoke = TRUE, root = root,
                                        site = "local", dry_run = TRUE)),
               "other sampler settings")
  capture.output(res <- run_sweep("sleep", "psis", smoke = TRUE, iter_warmup = 300,
                                  site = "local", root = root, dry_run = TRUE))
  expect_identical(res$status, "dry run")
  ## Nothing was written into the real root.
  expect_identical(sort(list.files(d)), c("_sweep_manifest.json", "sleep_rep001.rds"))
})
