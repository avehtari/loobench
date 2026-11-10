## test-check-cell.R --- `check_cell()` steps 1 and 2, the method table,
## and `exec/check_cell.R`. Nothing here compiles or fits a model.
## (`local_user_project()` is in `helper-user-project.R`.)

cc_row <- function(r, check) r$checks[r$checks$check == check, , drop = FALSE]

## Run `check_cell(spec)`; the named check has `status`, and its message
## or fix matches `pattern`.
cc_expect <- function(spec, check, status, pattern, fixed = FALSE) {
  r <- check_cell(spec)
  row <- cc_row(r, check)
  expect_identical(row$status, status, info = check)
  expect_match(paste(row$message, row$fix), pattern, fixed = fixed, info = check)
  invisible(r)
}

test_that("built-in cells and a user cell pass steps 1 and 2", {
  for (id in c("sleep", "sleep_group", "Mh_data-Mh_model")) {
    r <- check_cell(id)
    expect_true(r$ok, info = id)
  }
  proj <- local_user_project()
  my <- read_cells(file.path(proj, "cells.R"))
  r <- check_cell(my$mysleep_group)
  expect_true(r$ok)
  expect_identical(cc_row(r, "LOGO groups")$status, "ok")
  expect_identical(cc_row(r, "reference")$status, "warn")   # the user cell has none
  m <- r$methods
  expect_true(all(c("psis", "mixis_bal", "psis_int_an", "mixis_bal_int_an") %in%
                    m$method[m$available]))
  expect_identical(m$reason[m$method == "psis_int_qu"], "mode qu not in integration")
  expect_identical(m$reason[m$method == "psis_marg"], "fold kind logo not supported")
  expect_output(print(r), "check_cell(mysleep_group): OK", fixed = TRUE)
})

test_that("an unknown cell id fails with the registration fix", {
  r <- check_cell("no_such_cell")
  expect_false(r$ok)
  expect_match(r$checks$fix, "read_cells", fixed = TRUE)
  expect_output(print(r), "FAIL")
})

test_that("step 1 names the fix of each entry defect", {
  proj <- local_user_project()
  my <- read_cells(file.path(proj, "cells.R"))
  g <- my$mysleep_group

  ## Class stan with LOGO passes step 1; step 2 checks its group vector.
  s <- g; s$class <- "stan"
  cc_expect(s, "class and fold kind", "ok", "stan / logo", fixed = TRUE)

  s <- g; s$programs$intpsi <- "stan/x.stan"
  cc_expect(s, "programs roles", "fail", "unknown programs role")

  s <- g; s$adapter_opts$mixis_mode <- "none"
  cc_expect(s, "mixture program", "fail", "set adapter_opts")

  s <- g; s$programs$mixis <- NULL
  cc_expect(s, "mixture program", "fail", "programs$mixis is missing", fixed = TRUE)

  ## No mixture program at all: a warning, and the MixIS methods leave
  ## the "headline" set.
  s <- g; s$programs$mixis <- NULL; s$adapter_opts$mixis_mode <- "none"
  r <- cc_expect(s, "mixture program", "warn", "do not run")
  expect_true(r$ok)
  expect_identical(r$methods$reason[r$methods$method == "mixis_bal"],
                   "needs a mixture program (adapter_opts$mixis_mode)")
  expect_false(any(c("mixis", "mixis_bal", "mixis_int_an") %in%
                     resolve_methods("headline", s)))

  s <- g; s$programs$int <- NULL
  cc_expect(s, "integration", "warn", "integrated methods do not run")

  s <- g; s$integration <- character(0)
  cc_expect(s, "integration", "fail", "set integration")

  s <- g; s$reference <- ref_entry("psis_marg")
  cc_expect(s, "reference", "fail", "not valid on")
})

test_that("step 2 names the fix of each file, data and program defect", {
  proj <- local_user_project()
  my <- read_cells(file.path(proj, "cells.R"))
  g <- my$mysleep_group
  d <- readRDS(file.path(proj, "data/mysleep.rds"))

  s <- g; s$data <- "data/none.rds"
  r <- cc_expect(s, "files", "fail", file.path(proj, "data/none.rds"), fixed = TRUE)
  expect_false(any(r$checks$check == "data"))     # later checks do not run

  saveRDS(list(formula = d$formula), file.path(proj, "data/nodf.rds"))
  s <- g; s$data <- "data/nodf.rds"
  cc_expect(s, "data", "fail", "list with $data", fixed = TRUE)

  s <- g; s$group_col <- "patient"
  cc_expect(s, "data", "fail", "group_col patient")

  ## The grouping factor of the formula is not group_col.
  s <- g; s$group_col <- "Days"
  cc_expect(s, "LOGO groups", "fail", "J_1")

  d2 <- d
  d2$formula <- Reaction ~ Days + (Days | Subject) + (1 | Days)
  saveRDS(d2, file.path(proj, "data/twogroups.rds"))
  s <- g; s$data <- "data/twogroups.rds"
  cc_expect(s, "one grouping factor", "fail", "second grouping")

  src <- readLines(file.path(proj, "stan/mysleep_w.stan"))
  writeLines(sub("weights", "wts", src), file.path(proj, "stan/now.stan"))
  s <- g; s$stan <- "stan/now.stan"
  cc_expect(s, "programs", "fail", "no data variable `weights`", fixed = TRUE)

  mix <- readLines(file.path(proj, "stan/mysleep_group_wm.stan"))
  writeLines(gsub("mixis", "mixflag", mix), file.path(proj, "stan/noflag.stan"))
  s <- g; s$programs$mixis <- "stan/noflag.stan"
  cc_expect(s, "programs", "fail", "no data flag `mixis`", fixed = TRUE)

  ## A mixture term the balanced patch cannot change.
  writeLines(gsub("log_sum_exp(-log_lik_g_cond)", "log_sum_exp(- log_lik_g_cond)",
                  mix, fixed = TRUE), file.path(proj, "stan/odd.stan"))
  s <- g; s$programs$mixis <- "stan/odd.stan"
  cc_expect(s, "programs", "fail", "spelled differently")
  cc_expect(s, "programs", "fail", "USER_GUIDE.md §5.4", fixed = TRUE)

  ## The integrate-loo program does not emit a declared mode. With one
  ## mode, `log_lik_g` is that mode; with two, each needs its variable
  ## (`log_lik_g_qu` for qu).
  s <- g; s$integration <- c("an", "qu")
  cc_expect(s, "programs", "fail", "mode \"qu\" is not available", fixed = TRUE)

  ## A stan cell whose data list has no weights.
  sd <- readRDS(lb_path(resolve_model("Mh_data-Mh_model")$data))
  sd$weights <- NULL
  saveRDS(sd, file.path(proj, "data/mh_noweights.rds"))
  ## As a user entry (own id), its relative paths would be relative to
  ## the working directory, so the program is given as an absolute path.
  s <- resolve_model("Mh_data-Mh_model"); s$id <- "mh_noweights"
  s$stan <- lb_path(s$stan)
  s$data <- file.path(proj, "data/mh_noweights.rds")
  cc_expect(s, "data", "fail", "no `weights` vector", fixed = TRUE)
})

test_that("class stan LOGO: step 2 checks the group vector and the programs", {
  proj <- withr::local_tempdir()
  file.copy(list.files(lb_path("examples", "myproject"), full.names = TRUE), proj,
            recursive = TRUE)
  my <- read_cells(file.path(proj, "cells.R"))
  g <- my$co2_stan_group
  r <- check_cell(g)
  expect_true(r$ok)
  expect_match(cc_row(r, "data")$message, "G = 12 groups (plant)", fixed = TRUE)
  expect_match(cc_row(r, "programs")$message, "groups: plant", fixed = TRUE)

  d <- readRDS(file.path(proj, "data/co2_stan.rds"))
  with_data <- function(name, x) {
    saveRDS(x, file.path(proj, "data", name))
    s <- g; s$data <- file.path("data", name); s
  }
  x <- d; x$plant <- NULL
  cc_expect(with_data("nogroup.rds", x), "data", "fail", "not an element")
  x <- d; x$plant <- x$plant + 0.5
  cc_expect(with_data("halfgroup.rds", x), "data", "fail", "integer vector")
  x <- d; x$plant <- x$plant[-1]
  cc_expect(with_data("shortgroup.rds", x), "data", "fail", "has 83 value(s)", fixed = TRUE)
  x <- d; x$plant[x$plant == 12L] <- 13L
  cc_expect(with_data("gapgroup.rds", x), "data", "fail", "every value 1 to G")

  ## The folds use `grp`, but the programs sum the groups of `plant`.
  x <- d; x$grp <- x$plant
  s <- with_data("grp.rds", x); s$group_col <- "grp"
  cc_expect(s, "programs", "fail", "declares no data variable `grp`", fixed = TRUE)
})

test_that("the comparisons of the fit steps accept the identities and reject others", {
  set.seed(20261011)
  ll <- matrix(stats::rnorm(40, -3), 10, 4)
  expect_true(.lb_cc_close(1:3 + 1e-9, 1:3)$ok)
  expect_false(.lb_cc_close(c(1, 2, 3.1), 1:3)$ok)
  expect_false(.lb_cc_close(c(1, NA, 3), 1:3)$ok)
  expect_true(.lb_cc_const_diff(c(5, 6, 7) + 100, c(5, 6, 7))$ok)
  expect_false(.lb_cc_const_diff(c(5, 6, 7.5), c(5, 6, 7))$ok)
  expect_equal(.lb_cc_mix_term(ll), log(rowSums(exp(-ll))))
  a <- .lb_cc_alpha(4)
  expect_length(unique(a), 4L)
  expect_equal(.lb_cc_mix_term(ll, log(a)),
               log(rowSums(sweep(exp(-ll), 2L, a, "*"))))
  ## A fold order that differs between the target and the weights
  ## changes the balanced term, so the check sees it.
  expect_false(.lb_cc_close(.lb_cc_mix_term(ll[, 4:1], log(a)),
                            .lb_cc_mix_term(ll, log(a)))$ok)
})

test_that("a compile error stops check_cell at step 3", {
  ## `compile_model()` is replaced: nothing is compiled or fitted.
  testthat::local_mocked_bindings(
    compile_model = function(stan_file, include_dir = NULL, cache = TRUE)
      stop("Semantic error in 'x.stan', line 3: Identifier 'mu' not in scope."))
  r <- check_cell("sleep", fit = TRUE)
  expect_false(r$ok)
  row <- cc_row(r, "compile base")
  expect_identical(row$status, "fail")
  expect_match(row$message, "not in scope", fixed = TRUE)
  expect_false(any(r$checks$step >= 4L))
})

## A stub adapter for the fit steps: no Stan, no fit. `log_density()`
## fails, so the step-4 call outside a check must still report.
cc_stub_adapter <- function(n = 4L) {
  list(stan_source = function(spec, role, data) "stub.stan",
       load_data = function(spec) list(),
       n_obs = function(spec, data) n,
       fit_full = function(spec, rep_id, sampling, data)
         list(meta = list(S = 20L), log_lik = matrix(-1, 5L, n)),
       unconstrain = function(fit) matrix(0, 5L, 2L),
       log_density = function(fit, upars) stop("log_prob fails on the draws"))
}

test_that("the guard of a prepare call adds a row only on an error", {
  expect_null(.lb_cc_guard(5L, "mixture data", function() 1L, "fix it"))
  row <- .lb_cc_guard(5L, "mixture data", function() stop("no mixture target"),
                      "fix it")
  expect_identical(row$status, "fail")
  expect_identical(row$step, 5L)
  expect_identical(row$check, "mixture data")
  expect_match(row$message, "no mixture target", fixed = TRUE)
  expect_identical(row$fix, "fix it")
  ## A guarded call writes its results into the caller's variables.
  outer <- NULL
  expect_null(.lb_cc_guard(5L, "mixture data", function() {
    outer <<- list(a = 1)
    outer$mixis <<- 0L
  }, "fix it"))
  expect_identical(outer, list(a = 1, mixis = 0L))
})

test_that("a failing log density of step 4 is a fail row with a fix", {
  spec <- resolve_model("sleep")
  ## No mixture program and no other program: steps 5 and 6 do not run.
  spec$adapter_opts$mixis_mode <- "none"
  spec$programs <- NULL
  testthat::local_mocked_bindings(
    adapter_for = function(class) cc_stub_adapter(),
    compile_model = function(stan_file, include_dir = NULL, cache = TRUE) "model",
    n_folds = function(spec, data = NULL, ...) 4L,
    sampling_for = function(spec, S, ...) list())
  rows <- .lb_cc_fit(spec, list(chains = 1L, iter_warmup = 5L,
                                iter_sampling = 5L))
  bad <- rows[rows$status == "fail", , drop = FALSE]
  expect_identical(nrow(bad), 1L)
  expect_match(bad$message, "log_prob fails on the draws", fixed = TRUE)
  expect_true(nzchar(bad$fix))
  expect_identical(bad$step, 4L)
})

test_that("a method table that fails is a fail row, and a headline error names itself", {
  ## The reason of every built-in id carries the error of the headline
  ## set, so the table never reports it as a cell restriction.
  testthat::local_mocked_bindings(
    resolve_methods = function(...) stop("the headline set fails"))
  tbl <- .lb_cc_methods(resolve_model("sleep"))
  expect_true(any(grepl("the headline set fails", tbl$reason, fixed = TRUE)))
  expect_false(any(tbl$reason == "excluded by methods_supported"))

  ## An error of the whole table is a fail row of the report.
  testthat::local_mocked_bindings(
    .lb_method_set = function() stop("the method set fails"))
  r <- check_cell("sleep")
  expect_false(r$ok)
  expect_null(r$methods)
  row <- cc_row(r, "method table")
  expect_identical(row$status, "fail")
  expect_match(row$message, "the method set fails", fixed = TRUE)
  expect_true(nzchar(row$fix))
})

test_that("check_cell takes several cells and gives data frames", {
  proj <- local_user_project()
  my <- read_cells(file.path(proj, "cells.R"))
  rr <- check_cell(c("sleep", "sleep_group"))
  expect_s3_class(rr, "lb_cell_checks")
  s <- summary(rr)
  expect_identical(s$cell, c("sleep", "sleep_group"))
  expect_true(all(s$ok))
  expect_true(all(s$n_fail == 0L))
  d <- as.data.frame(rr)
  expect_true(all(c("cell", "step", "check", "status") %in% names(d)))
  expect_output(print(rr), "check_cell(sleep_group): OK", fixed = TRUE)
  ## The list of read_cells(): both user cells, no state left behind.
  s2 <- summary(check_cell(my))
  expect_identical(s2$cell, c("mysleep", "mysleep_group"))
  expect_identical(registry_ids(), names(MODEL_REGISTRY))
  ## One cell: one lb_cell_check with its own data frames.
  r1 <- check_cell("sleep")
  expect_s3_class(r1, "lb_cell_check")
  expect_identical(nrow(summary(r1)), 1L)
  expect_identical(unique(as.data.frame(r1)$cell), "sleep")
})

test_that("exec/check_cell.R parses its flags and returns the exit status", {
  env <- new.env(parent = globalenv())
  assign("LB_SOURCING_FOR_TEST", TRUE, envir = env)
  sys.source(testthat::test_path("..", "..", "exec", "check_cell.R"), envir = env)
  a <- env$cc_args(c("--cell", "sleep,sleep_group", "--S=100"))
  expect_identical(a$cells, c("sleep", "sleep_group"))
  expect_identical(a$S, 100L)
  expect_false(a$fit)
  expect_true(env$cc_args(c("--cell", "sleep", "--fit"))$fit)
  expect_error(env$cc_args(c("--cell", "sleep", "--nope")), "unknown flag")
  expect_error(env$cc_args(character(0)), "--cell is required")

  proj <- local_user_project()
  old_cells <- .lb_user_cells()
  withr::defer(.lb_pop_cells(old_cells))
  out <- capture.output(st <- env$cc_run(env$cc_args(
    c("--cells-file", file.path(proj, "cells.R"), "--cell", "mysleep,mysleep_group"))))
  expect_identical(st, 0L)
  expect_true(any(grepl("check_cell(mysleep): OK", out, fixed = TRUE)))
  out <- capture.output(st <- env$cc_run(env$cc_args(c("--cell", "no_such_cell"))))
  expect_identical(st, 1L)
})

test_that("exec/check_cell.R checks the methods of a --methods-file", {
  ## `IS_RAW` and `local_methods_file()` are in `helper-user-methods.R`.
  env <- new.env(parent = globalenv())
  assign("LB_SOURCING_FOR_TEST", TRUE, envir = env)
  sys.source(testthat::test_path("..", "..", "exec", "check_cell.R"), envir = env)
  f <- local_methods_file(IS_RAW)
  a <- env$cc_args(c("--cell", "sleep", "--methods-file", f))
  expect_identical(a$methods_file, f)
  expect_true(is.na(env$cc_args(c("--cell", "sleep"))$methods_file))
  expect_error(env$cc_args(c("--cell", "sleep", "--methods-file")),
               "needs a value")

  out <- capture.output(st <- env$cc_run(a))
  expect_identical(st, 0L)
  expect_true(any(grepl("is_raw", out, fixed = TRUE)))
  ## The registration ends with each check_cell() call.
  expect_null(.lb_find_method("is_raw"))
  ## A missing methods file names the path; the main body turns the
  ## error into exit status 1, as it does for a cells file.
  expect_error(env$cc_run(env$cc_args(c("--cell", "sleep",
                                        "--methods-file", "/no/such/file.R"))),
               "methods file not found: /no/such/file.R", fixed = TRUE)
})
