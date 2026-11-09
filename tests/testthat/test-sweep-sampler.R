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

# ── The CSV precision of a cholesky_factor_corr cell ──────────────────

## A Stan program whose `parameters` block holds `body`.
chol_stan_file <- function(body, env = parent.frame()) {
  f <- withr::local_tempfile(fileext = ".stan", .local_envir = env)
  writeLines(c("data { int<lower=0> N; }", "parameters {", body, "}",
               "model { target += 0; }"), f)
  f
}

test_that("a cholesky_factor_corr parameter is read from the Stan source", {
  expect_true(.lb_stan_has_cholesky_corr(
    chol_stan_file("  cholesky_factor_corr[3] L_1;")))
  expect_true(.lb_stan_has_cholesky_corr(
    chol_stan_file("  array[2] cholesky_factor_corr[3] L;")))
  expect_false(.lb_stan_has_cholesky_corr(
    chol_stan_file("  corr_matrix[3] Omega;\n  real mu;")))
  ## A comment does not declare a parameter, and the scope is the
  ## `parameters` block: that is what `unconstrain_draws()` reads.
  expect_false(.lb_stan_has_cholesky_corr(
    chol_stan_file("  real mu; // cholesky_factor_corr[2] L;")))
  f <- withr::local_tempfile(fileext = ".stan")
  writeLines(c("parameters { real mu; }",
               "generated quantities { cholesky_factor_corr[2] L; }"), f)
  expect_false(.lb_stan_has_cholesky_corr(f))
  expect_false(.lb_stan_has_cholesky_corr(file.path(tempdir(), "no_such.stan")))
  ## The generated brms program of a cell, read through the registry.
  expect_true(.lb_stan_has_cholesky_corr(lb_path("stan", "sleep_brms_w.stan")))
  expect_true(.lb_cell_has_cholesky_corr(resolve_model("sleep_group")))
  expect_false(.lb_cell_has_cholesky_corr(resolve_model("roaches")))
  ## A cell without a program answers FALSE and does not stop. The
  ## `programs` of `sleep_group` declare the type as well, so both
  ## fields have to go.
  spec <- resolve_model("sleep_group")
  spec$stan <- NULL
  spec$programs <- NULL
  expect_false(.lb_cell_has_cholesky_corr(spec))
})

test_that("the block parser ends a block that opens and closes on one line", {
  lines <- c("data { int N; }", "parameters { real mu; }",
             "generated quantities { cholesky_factor_corr[2] L; }")
  expect_identical(.lb_stan_block(lines, "data"), lines[[1L]])
  expect_identical(.lb_stan_block(lines, "parameters"), lines[[2L]])
  expect_identical(.lb_stan_block(lines, "generated quantities"), lines[[3L]])
  expect_length(.lb_stan_block(lines, "model"), 0L)
  ## A multi-line block still ends at its own closing brace.
  multi <- c("parameters {", "  real mu;", "  real<lower=0> s;", "}",
             "model { target += 0; }")
  expect_identical(.lb_stan_block(multi, "parameters"), multi[1:4])
  ## So the one-line `parameters` block of a program whose generated
  ## quantities declare the type reads as FALSE.
  f <- withr::local_tempfile(fileext = ".stan")
  writeLines(lines, f)
  expect_false(.lb_stan_has_cholesky_corr(f))
})

test_that("the detection reads every program of the cell", {
  ## A cell whose base program has no such parameter and whose `mixis`
  ## program has one: a fit of that program reads the draws back, so
  ## the cell is under the rule.
  d <- withr::local_tempdir()
  writeLines(c("parameters {", "  real mu;", "}", "model { target += 0; }"),
             file.path(d, "base.stan"))
  writeLines(c("parameters {", "  cholesky_factor_corr[3] L_1;", "}",
               "model { target += 0; }"), file.path(d, "mix.stan"))
  plain <- model_entry("chol_probe", class = "stan", fold_kind = "loo",
                       family = "gaussian", data = file.path(d, "data.rds"),
                       stan = file.path(d, "base.stan"))
  expect_false(.lb_cell_has_cholesky_corr(plain))
  expect_null(sampling_for(plain)$sig_figs)
  with_mix <- plain
  with_mix$programs <- list(mixis = file.path(d, "mix.stan"))
  expect_true(.lb_cell_has_cholesky_corr(with_mix))
  expect_identical(sampling_for(with_mix)$sig_figs, LB_SIG_FIGS_CHOLESKY)
  ## Every built-in cell: the answer is the union over its programs, and
  ## the cells of the rule are the ones whose programs declare the type.
  for (id in registry_ids()) {
    spec <- resolve_model(id)
    files <- as.character(c(spec$stan %||% character(0),
                            unlist(spec$programs %||% list(),
                                   use.names = FALSE)))
    hit <- any(vapply(files, function(r)
      .lb_stan_has_cholesky_corr(.lb_cell_path(spec, r)), logical(1)))
    expect_identical(.lb_cell_has_cholesky_corr(spec), hit, info = id)
  }
})

test_that("a cholesky_factor_corr cell writes 18 significant digits", {
  chol_cells <- c("sleep", "sleep_t", "sleep_group", "sleep_t_group",
                  "gcse_n_group", "pupil_group", "pupil_sigma_group",
                  "verbagg_group", "bangladesh_group")
  for (id in chol_cells) {
    expect_true(.lb_cell_has_cholesky_corr(resolve_model(id)), info = id)
    expect_identical(sampling_for(id, 4000L)$sig_figs, LB_SIG_FIGS_CHOLESKY,
                     info = id)
  }
  ## Every other cell keeps its own value: `student_r2d2` declares 18
  ## in its registry entry, the rest declare none.
  rest <- setdiff(registry_ids(), chol_cells)
  sf <- vapply(rest, function(id)
    as.integer(sampling_for(id, 4000L)$sig_figs %||% NA_integer_), integer(1))
  expect_identical(names(sf)[!is.na(sf)], "student_r2d2")
  ## An explicit value wins, from the sweep argument and from the flag.
  expect_identical(
    .lb_sampling_with_patch("sleep_group", 400L,
                            .lb_sampler_patch(sig_figs = 10))$sig_figs, 10L)
  expect_identical(lb_sampling_override("sleep_group", 400L, 12L)$sig_figs, 12L)
  ## The manifest records the effective value.
  a <- parse_sweep_args(c("--models", "sleep_group", "--methods", "psis",
                          "--reps", "2", "--allow-reduced-reps",
                          "--site", "local"))
  p <- .lb_plan_sweep_args(a, fold_count = function(spec) 18L)
  expect_identical(
    lb_sweep_manifest_entry(a, p, p$cells$sleep_group, 1:2)$sampler$sig_figs,
    18L)
  root <- withr::local_tempdir()
  capture.output(res <- run_sweep("sleep_group", methods = "psis", reps = 2,
                                  allow_reduced_reps = TRUE, site = "local",
                                  root = root, dry_run = TRUE))
  m <- jsonlite::read_json(file.path(res$cells$dir, "_sweep_manifest.json"),
                           simplifyVector = TRUE)
  expect_identical(as.integer(m$sampler$sig_figs), 18L)
})

test_that("a directory of 8-digit output of such a cell stops a resume", {
  a <- parse_sweep_args(c("--models", "sleep_group", "--methods", "psis",
                          "--reps", "2", "--allow-reduced-reps",
                          "--site", "local"))
  p <- .lb_plan_sweep_args(a, fold_count = function(spec) 18L)
  cl <- p$cells$sleep_group
  a8 <- a
  a8$sampler_patch <- .lb_sampler_patch(sig_figs = 8)
  dir_of <- function(sampler = NULL) {
    d <- withr::local_tempdir(.local_envir = parent.frame(2L))
    saveRDS(data.frame(fold = 1L), file.path(d, "sleep_group_rep001.rds"))
    entry <- list(cells = "sleep_group", methods = "psis", S = 4000L,
                  reps = 2L, root = d, site = "local")
    if (!is.null(sampler)) entry$sampler <- sampler
    write_sweep_manifest(d, entry)
    d
  }
  ## A recorded sampler without `sig_figs` is output of the CmdStan
  ## default, and so is a manifest without a sampler record.
  old <- sampling_for("sleep_group", 4000L)
  old$sig_figs <- NULL
  for (d in list(dir_of(old), dir_of())) {
    m <- lb_sampler_conflict(d, "sleep_group", 4000L, lb_cell_sampler(a, cl))
    expect_match(m, "sig_figs 8 -> 18", fixed = TRUE)
    expect_match(m, "another tag", fixed = TRUE)
    ## The message does not offer the 8 digits of the directory: new
    ## reps at that precision fail. It names what CmdStan does instead.
    expect_no_match(m, "settings of the directory", fixed = TRUE)
    expect_match(m, "cholesky_corr_free when the CSV has 8 digits",
                 fixed = TRUE)
    expect_match(m, "CmdStan 2.39 has no such check", fixed = TRUE)
    ## An explicit `sig_figs = 8` is the caller's own choice, and it
    ## still resumes: the launch warns (`.lb_run_sweep_args()`).
    expect_null(lb_sampler_conflict(d, "sleep_group", 4000L,
                                    lb_cell_sampler(a8, cl)))
  }
  ## A cell whose registry entry declares the precision: a manifest
  ## without a sampler record holds output of that value, so the
  ## resume continues.
  ar <- parse_sweep_args(c("--models", "student_r2d2", "--methods", "psis",
                           "--reps", "2", "--allow-reduced-reps",
                           "--site", "local"))
  pr <- .lb_plan_sweep_args(ar, fold_count = function(spec) 407L)
  dr <- withr::local_tempdir()
  saveRDS(data.frame(fold = 1L), file.path(dr, "student_r2d2_rep001.rds"))
  write_sweep_manifest(dr, list(cells = "student_r2d2", methods = "psis",
                                S = 4000L, reps = 2L, root = dr,
                                site = "local"))
  expect_identical(.lb_cell_registry_sig_figs("student_r2d2"), 18L)
  expect_null(lb_sampler_conflict(dr, "student_r2d2", 4000L,
                                  lb_cell_sampler(ar, pr$cells$student_r2d2)))
  ## A launch of that cell at another precision still stops, and the
  ## cell has no `cholesky_factor_corr` parameter, so the message keeps
  ## the second way out.
  ar8 <- ar
  ar8$sampler_patch <- .lb_sampler_patch(sig_figs = 8)
  m_r <- lb_sampler_conflict(dr, "student_r2d2", 4000L,
                             lb_cell_sampler(ar8, pr$cells$student_r2d2))
  expect_match(m_r, "sig_figs 18 -> 8", fixed = TRUE)
  expect_match(m_r, "the settings of the directory (sig_figs = 18)",
               fixed = TRUE)
  ## A directory that this version wrote resumes.
  d_new <- dir_of(lb_cell_sampler(a, cl))
  expect_null(lb_sampler_conflict(d_new, "sleep_group", 4000L,
                                  lb_cell_sampler(a, cl)))
  ## A cell without the parameter is not affected.
  ar <- parse_sweep_args(c("--models", "roaches", "--methods", "psis",
                           "--reps", "2", "--allow-reduced-reps",
                           "--site", "local"))
  pr <- .lb_plan_sweep_args(ar, fold_count = function(spec) 262L)
  dr <- withr::local_tempdir()
  saveRDS(data.frame(fold = 1L), file.path(dr, "roaches_rep001.rds"))
  write_sweep_manifest(dr, list(cells = "roaches", methods = "psis",
                                S = 4000L, reps = 2L, root = dr,
                                site = "local"))
  expect_null(lb_sampler_conflict(dr, "roaches", 4000L,
                                  lb_cell_sampler(ar, pr$cells$roaches)))
})

test_that("a launch below 18 digits on such a cell logs a warning", {
  root <- withr::local_tempdir()
  sweep <- function(cell, ...)
    capture.output(run_sweep(cell, methods = "psis", reps = 2,
                             allow_reduced_reps = TRUE, site = "local",
                             root = root, dry_run = TRUE, ...))
  said <- grep("WARNING sig_figs", sweep("sleep_group", sig_figs = 8),
               value = TRUE)
  expect_length(said, 1L)
  expect_match(said, "sleep_group has a cholesky_factor_corr", fixed = TRUE)
  expect_match(said, "sig_figs = 8", fixed = TRUE)
  expect_match(said, "18 digits are needed", fixed = TRUE)
  ## No line at the default of the cell, and none for a cell without
  ## the parameter.
  expect_length(grep("WARNING sig_figs", sweep("sleep_group")), 0L)
  expect_length(grep("WARNING sig_figs", sweep("roaches", sig_figs = 8)), 0L)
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
  ## A manifest without a sampler record counts as the cell's default,
  ## except for the precision: the record is the only statement of it,
  ## and `sleep` raises it to 18 (`LB_SIG_FIGS_CHOLESKY`), so that
  ## resume stops on `sig_figs` alone.
  expect_match(lb_sampler_conflict(d, "sleep", 4000L, lb_cell_sampler(a, cl)),
               "sig_figs 8 -> 18", fixed = TRUE)
  a_sf <- a
  a_sf$sampler_patch <- .lb_sampler_patch(sig_figs = 8)
  expect_null(lb_sampler_conflict(d, "sleep", 4000L, lb_cell_sampler(a_sf, cl)))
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
