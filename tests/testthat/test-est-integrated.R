## test-est-integrated.R --- the integrated methods.
##
## Every integrated method needs CmdStan: `psis_int_*` run
## the integrate-loo program's generated quantities on the full fit's
## draws, `psis_marg` fits `poisson_vi_integrate.stan`, and the two `marg`
## bridge methods fit `<cell>_marginal_w.stan` twice per fold. So this
## file covers the parts that do not need a compiler:
##
##   1. resolution: which Stan file, which integration mode, which Stan
##      variable, which quadrature nodes and tolerances, for every cell
##      that has an integration field;
##   2. the post-GQ arithmetic on a synthetic S x n_folds matrix: the
##      integrated PSIS columns are `psis_elpd_fold()`;
##   3. the Laplace approximation of mode `la` on a Gaussian integrand,
##      where it is exact;
##   4. the estimators, called through a pre-seeded memo, so the tests
##      check the column contract and the fold indexing without
##      a fit;
##   5. the refusal: every estimator must name the missing fit object
##      when the bundle is draws-only.

# ── Helpers ────────────────────────────────────────────────────────────

## A bundle whose `$fit` is a stub: enough for `.lb_int_require_fit()`
## and for `.lb_n_chains()`, never enough to run Stan.
lb_int_bundle <- function(S = 800L, n_chains = 4L, log_lik = NULL,
                          cell = "sleep") {
  draws <- posterior::as_draws_matrix(matrix(stats::rnorm(S * 2L), S, 2L,
                                             dimnames = list(NULL,
                                                             c("a", "b"))))
  b <- fit_bundle(fit = list(num_chains = function() n_chains), model = NULL,
                  standata = list(N = 1L), draws = draws, log_lik = log_lik,
                  diag = list(init_kind = "random", n_divergent = 0,
                              n_max_treedepth = 0, min_ebfmi = 1.2),
                  meta = list(cell = cell, rep_id = 1L, target = "full",
                              S = S, seed = 1L))
  b
}

## A plausible integrated log-likelihood matrix: a per-fold level plus a
## heavy tail, so the PSIS smoothing and the GPD fit both have an effect.
lb_int_matrix <- function(S = 800L, n = 6L, seed = 20260921L) {
  set.seed(seed)
  m <- matrix(0, S, n)
  for (j in seq_len(n))
    m[, j] <- -2 - 0.3 * j + stats::rt(S, df = 4) * (0.2 + 0.1 * j)
  m
}

lb_sampling <- list(chains = 4L)

# ── 1. Resolution ──────────────────────────────────────────────────────

test_that("the integration modes of every cell match the registry", {
  ## `integration_modes()` reads the Stan source; `spec$integration` is
  ## the registry's claim. They must agree on every LOGO cell, which is
  ## what makes `config$mode` a safe selector.
  for (id in registry_ids()) {
    spec <- resolve_model(id)
    if (!length(spec$integration)) next
    expect_identical(integration_modes(spec), spec$integration, info = id)
  }
})

test_that("a LOO cell inherits the integration mode of its LOGO twin", {
  ## A LOO cell without its own mode takes the mode of its `_group` twin.
  ## The mode names the memo key, so it is derived and not invented.
  expect_identical(integration_modes("sleep"), "an")
  expect_identical(integration_modes("sleep_t"), "qu")
  expect_identical(integration_modes("nabiximols"), "qu")
  for (id in c("sleep", "sleep_t", "nabiximols")) {
    r <- integration_resolve(id)
    expect_identical(r$variable, "log_lik", info = id)
    expect_identical(r$per, "obs", info = id)
  }
})

test_that("sleep_t resolves to the GH variant, at 120 nodes, with its own tolerances", {
  ## `inst/manifest/README.md`: sleep_t uses
  ## `sleep_t_brms_integrate_loo_gh.stan`; there is no plain
  ## `sleep_t_brms_integrate_loo.stan`.
  r <- integration_resolve("sleep_t")
  expect_identical(basename(r$stan), "sleep_t_brms_integrate_loo_gh.stan")
  expect_identical(r$gh_nodes, 120L)
  ## The 120 nodes are inside the Stan file (`int n_gh = 120;` in
  ## transformed data, with the closed-form rule from
  ## `gauss_hermite.stanfunctions`), so no `gh_x` / `gh_w` is passed.
  expect_false(r$gh_in_data)
  expect_false(any(c("gh_x", "gh_w", "n_gh") %in% names(r$controls)))
  ## The nested integrand needs the tuned pair, not the generic 1e-6
  ## (more than 20 min per fold).
  expect_equal(r$controls$integrate_1d_reltol, 1e-4)
  expect_equal(r$controls$inner_integrate_1d_reltol, 1e-5)
  expect_identical(r$controls$integrate_1d_max_depth, 15L)
})

test_that("sleep_t_group shares the LOO twin's file and tolerances", {
  ## The `_group` strip is `basename_for_cell()`, and the override is
  ## keyed by it, so a re-tune of one cell also applies to its twin.
  a <- integration_resolve("sleep_t")
  b <- integration_resolve("sleep_t_group")
  expect_identical(a$stan, b$stan)
  expect_equal(a$controls, b$controls)
  expect_identical(b$variable, "log_lik_g")
  expect_identical(b$per, "group")
  expect_identical(b$mode, "qu")
})

test_that("gcse_bb_group is the dual-variant cell and needs an explicit mode", {
  expect_identical(integration_modes("gcse_bb_group"), c("qu", "la"))
  expect_identical(integration_resolve("gcse_bb_group", "qu")$variable,
                   "log_lik_g_qu")
  expect_identical(integration_resolve("gcse_bb_group", "la")$variable,
                   "log_lik_g_la")
  expect_error(integration_resolve("gcse_bb_group"), "2 integration modes")
  expect_error(integration_resolve("gcse_bb_group", "an"), "not available")
  ## Its program takes the 1-D quadrature tolerance and the embedded
  ## Laplace controls, because it emits both variants from one fit.
  ## The dual program takes the GH-80 nodes of the `qu` branch from the
  ## data and the Laplace controls of the `la` branch.
  ctl <- integration_resolve("gcse_bb_group", "la")$controls
  expect_setequal(names(ctl), c("n_gh", "gh_x", "gh_w", "tolerance", "solver"))
  expect_identical(ctl$n_gh, 80L)
  expect_equal(ctl$tolerance, 1e-6)
  expect_identical(ctl$solver, 1L)
})

test_that("the controls are exactly the ones the program declares", {
  ## Only the controls that the program declares are passed.
  ## nabiximols: moment-matched GH-80. The program takes
  ## its nodes from the data and no `integrate_1d` tolerance.
  nab <- integration_resolve("nabiximols")
  expect_identical(basename(nab$stan), "nabiximols_brms_integrate_loo_gh.stan")
  expect_setequal(names(nab$controls), c("n_gh", "gh_x", "gh_w"))
  expect_identical(nab$controls$n_gh, 80L)
  expect_equal(sum(nab$controls$gh_w), sqrt(pi), tolerance = 1e-12)
  expect_identical(integration_resolve("nabiximols_group")$controls$n_gh, 80L)
  ## verbagg is the embedded-Laplace cell: no quadrature tolerance at all.
  expect_setequal(names(integration_resolve("verbagg_group")$controls),
                  c("tolerance", "solver"))
  ## bangladesh is the nested-quadrature + Laplace cell.
  expect_setequal(names(integration_resolve("bangladesh_group")$controls),
                  c("integrate_1d_reltol", "inner_integrate_1d_reltol",
                    "integrate_1d_max_depth", "tolerance", "solver"))
  ## The gaussian analytic cells need no control at all.
  expect_length(integration_resolve("sleep_group")$controls, 0L)
  expect_length(integration_resolve("gcse_n_group")$controls, 0L)
})

test_that("the pupil cells resolve to their marginal programs", {
  a <- integration_resolve("pupil_group", role = "marg")
  expect_identical(basename(a$stan), "pupil_group_marginal_w.stan")
  expect_identical(a$variable, "log_lik_g")
  expect_length(a$controls, 0L)
  b <- integration_resolve("pupil_sigma_group", role = "marg")
  expect_identical(basename(b$stan), "pupil_sigma_group_marginal_w.stan")
  expect_identical(b$variable, "log_lik_g")
  ## The AGH rule is inside the Stan file, but its NODES come from the
  ## standata; 15 nodes (registry `marg_gh_nodes`).
  expect_true(b$gh_in_data)
  expect_identical(b$gh_nodes, 15L)
  expect_identical(b$controls$n_gh, 15L)
  expect_length(b$controls$gh_x, 15L)
  expect_length(b$controls$gh_w, 15L)
  ## Physicists' convention, closed-form weights: `sum(w) = sqrt(pi)`.
  expect_equal(sum(b$controls$gh_w), sqrt(pi), tolerance = 1e-12)
  gh <- gauss_hermite(15L, probabilists = FALSE)
  expect_equal(b$controls$gh_x, gh$nodes, tolerance = 1e-14)
  expect_equal(b$controls$gh_w, gh$weights, tolerance = 1e-14)
  ## Their integrate-loo programs are a different role and a different
  ## file; `pupil_sigma`'s also takes the nodes.
  expect_identical(basename(integration_resolve("pupil_sigma_group")$stan),
                   "pupil_sigma_brms_integrate_loo.stan")
  expect_identical(integration_resolve("pupil_sigma_group")$controls$n_gh, 15L)
})

test_that("roaches resolves to the integrated-PSIS program and its own data", {
  r <- integration_resolve("roaches", role = "marg")
  expect_identical(basename(r$stan), "poisson_vi_integrate.stan")
  expect_identical(r$variable, "log_lik")
  expect_setequal(names(r$controls), "integrate_1d_reltol")
  ## The integrate-loo program of roaches runs on the draws of the cell's
  ## own fits; its varying intercept is per-observation, so it emits
  ## `log_lik` only, with 1-D quadrature.
  ri <- integration_resolve("roaches", role = "int")
  expect_identical(basename(ri$stan), "roaches_brms_integrate_loo.stan")
  expect_identical(ri$variable, "log_lik")
  expect_identical(ri$mode, "qu")
  expect_setequal(names(ri$controls), "integrate_1d_reltol")
  ## The `psis_marg` tolerance: the same integrand stops at 1e-6.
  expect_equal(ri$controls$integrate_1d_reltol, 1e-4)
  ## generate_quantities() pairs the fitted parameters by name, so the
  ## parameters block must equal that of the fitted program.
  pars <- function(f) {
    l <- .lb_stan_block(.lb_stan_lines(lb_path("stan", f)), "parameters")
    l <- trimws(sub("//.*$", "", l))
    l[nzchar(l)]
  }
  expect_identical(pars("roaches_brms_integrate_loo.stan"),
                   pars("roaches_brms_w.stan"))
  df <- readRDS(lb_path(resolve_model("roaches")$adapter_opts$marg_data))
  sd <- intpsis_standata(df, 1e-4)
  expect_identical(sd$N, 262L)
  expect_identical(sd$P, 3L)
  expect_identical(colnames(sd$X), c("sqrt_roach1", "treatment", "senior"))
  expect_equal(sd$offsett, log(df$exposure2))
  expect_equal(sd$integrate_1d_reltol, 1e-4)
  expect_equal(sd$X[, "sqrt_roach1"], sqrt(df$roach1), ignore_attr = TRUE)
  expect_error(intpsis_standata(df[, c("y", "senior")]), "missing")
})

test_that("a cell without an integrated program fails with the roles it has", {
  expect_error(integration_resolve("student_r2d2"), "declares no programs")
  expect_error(integration_resolve("sleep", role = "marg"),
               "it has mixis, int")
})

test_that("the Stan source parser finds the declarations it is asked for", {
  expect_setequal(stan_log_lik_vars(lb_path("stan", "sleep_brms_integrate_loo.stan")),
                  c("log_lik", "log_lik_g"))
  expect_setequal(stan_log_lik_vars(lb_path("stan", "gcse_bb_brms_integrate_loo.stan")),
                  c("log_lik_g_qu", "log_lik_g_la"))
  expect_setequal(stan_log_lik_vars(lb_path("stan", "poisson_vi_integrate.stan")),
                  "log_lik")
  d <- stan_data_vars(lb_path("stan", "pupil_sigma_group_marginal_w.stan"))
  expect_true(all(c("N", "Y", "X", "J_2", "Z_2_sigma_1", "n_gh", "gh_x",
                    "gh_w", "subj_w") %in% d))
  ## `transformed data` must not be mistaken for `data`.
  expect_false("gh_logw" %in% d)
})

test_that("the mode -> variable map keys suffixed and unsuffixed variants", {
  ## The dual-variant keys, and the unsuffixed variant as the cell's
  ## declared mode.
  expect_identical(.lb_llg_spec(c("log_lik_g_qu", "log_lik_g_la")),
                   list(qu = "log_lik_g_qu", la = "log_lik_g_la"))
  expect_identical(.lb_llg_spec("log_lik_g", "la"), list(la = "log_lik_g"))
  expect_identical(.lb_llg_spec(c("log_lik_g_qu", "log_lik_g")),
                   list(qu = "log_lik_g_qu", an = "log_lik_g"))
  expect_identical(.lb_llg_spec("log_lik"), list())
})

test_that("marginal_standata leaves one group out through subj_w", {
  ## The marginal programs never drop rows: N, X, Y and J_1 are
  ## identical between the full fit and every fold refit, which is what
  ## makes the two parameter spaces match.
  spec <- resolve_model("pupil_group")
  ad <- adapter_base(list(standata = function(spec, data, train_idx = NULL)
    list(N = 10L, N_1 = 4L, Y = seq_len(10L))))
  res <- integration_resolve(spec, role = "marg")
  full <- marginal_standata(ad, spec, NULL, res)
  expect_equal(full$subj_w, rep(1, 4L))
  expect_equal(full$weights, rep(1, 10L))
  fold <- marginal_standata(ad, spec, NULL, res, fold = 3L)
  expect_equal(fold$subj_w, c(1, 1, 0, 1))
  expect_equal(fold$Y, full$Y)
  expect_error(marginal_standata(ad, spec, NULL, res, fold = 9L), "outside 1:4")
})

# ── 2. The post-GQ arithmetic ──────────────────────────────────────────

test_that("the integrated PSIS columns ARE psis_elpd_fold, exactly", {
  ## The integrated family uses the `est_psis.R` convention
  ## (`METHODS.md` §1.4, §8.1): PSIS at `r_eff = 1` for the
  ## tail length, then the influence MCSE and the loo-package variant.
  ## The package has one PSIS recipe, and this test checks that by
  ## identity, not by tolerance. Every integrated method
  ## (`psis_marg`, `psis_int_*`) calls `.lb_int_psis_fold()`, so
  ## this covers all of them.
  m <- lb_int_matrix(S = 800L, n = 6L)
  for (g in seq_len(ncol(m))) {
    got <- .lb_int_psis_fold(m[, g], n_chains = 4L)
    ref <- psis_elpd_fold(m[, g], n_chains = 4L)
    expect_identical(got$elpd, as.numeric(ref$elpd),
                     info = sprintf("fold %d elpd", g))
    expect_identical(got$mcse, as.numeric(ref$mcse),
                     info = sprintf("fold %d mcse", g))
    expect_identical(got$k, as.numeric(ref$k),
                     info = sprintf("fold %d k", g))
    expect_identical(got$mcse_reff1, as.numeric(ref$mcse_reff1),
                     info = sprintf("fold %d mcse_reff1", g))
    expect_identical(got$mcse_loopkg, as.numeric(ref$mcse_loopkg),
                     info = sprintf("fold %d mcse_loopkg", g))
    expect_identical(got$r_eff_lik, as.numeric(ref$r_eff_lik),
                     info = sprintf("fold %d r_eff_lik", g))
    ## `r_eff` is the ESS ratio of the influence series that divides
    ## `mcse`, and `r_eff_lik` the per-obs likelihood ESS ratio of
    ## `mcse_loopkg`. Both are finite scalars in [1e-3, 1].
    for (nm in c("r_eff", "r_eff_lik"))
      expect_true(is.finite(got[[nm]]) && got[[nm]] >= 1e-3 && got[[nm]] <= 1,
                  info = sprintf("fold %d %s", g, nm))
    expect_identical(got$r_eff, as.numeric(ref$r_eff),
                     info = sprintf("fold %d r_eff", g))
  }
})

test_that("the integrated family and est_psis agree by construction", {
  ## The two paths are one path. A difference can only come from an
  ## intentional edit of `.lb_int_psis_fold()`.
  m <- lb_int_matrix(S = 800L, n = 2L)
  int <- .lb_int_psis_fold(m[, 1L], n_chains = 4L)
  psis <- psis_elpd_fold(m[, 1L], n_chains = 4L)
  expect_identical(int$mcse, as.numeric(psis$mcse))
  expect_identical(int$elpd, as.numeric(psis$elpd))
  expect_identical(int$k, as.numeric(psis$k))
})

# ── 3. The Laplace approximation of mode `la` ──────────────────────────

test_that("a Gaussian integrand gives its exact normalising constant", {
  ## Laplace is exact for a quadratic log integrand, which is what mode
  ## `an` computes in closed form on the gaussian cells.
  s <- matrix(c(1.3, 0.4, 0.4, 0.8), 2, 2)
  f <- function(b) {
    b <- as.matrix(b)
    -0.5 * rowSums((b %*% solve(s)) * b)
  }
  got <- laplace_marginal(f, c(0.2, -0.1), 2L)
  expect_equal(got$log_marginal, log(2 * pi) + 0.5 * log(det(s)),
               tolerance = 1e-6)
  expect_equal(got$mode, c(0, 0), tolerance = 1e-5)
})

# ── 4. The estimators, through a pre-seeded memo ───────────────────────

test_that("est_psis_int_an on a LOO cell reports the PSIS columns", {
  ## The GQ pass is what needs CmdStan; its result is an S x n_folds
  ## matrix in the memo, so seeding the memo exercises everything after
  ## the compiler.
  m <- lb_int_matrix(S = 800L, n = 6L)
  memo <- memo_new()
  assign("integrated_log_lik_an", m, envir = memo)     # sleep: mode "an"
  full <- lb_int_bundle()
  out <- est_psis_int_an(adapter_base(), resolve_model("sleep"), full, 4L, list(),
                    1L, lb_sampling, memo)
  expect_identical(names(out), method_columns("psis_int_an"))
  ref <- .lb_int_psis_fold(m[, 4L], n_chains = 4L)
  expect_equal(out$elpd_psis_int_an, ref$elpd, tolerance = 1e-12)
  expect_equal(out$mcse_psis_int_an, ref$mcse, tolerance = 1e-12)
  expect_equal(out$k_psis_int_an, ref$k, tolerance = 1e-12)
  ## The cell-total IJ MCSE of the whole memoized matrix
  ## (`METHODS.md` §10.7).
  lo <- suppressWarnings(loo::loo(m, r_eff = 1, save_psis = TRUE))
  expect_true(is.finite(out$mcse_psis_int_an_ij))
  expect_equal(out$mcse_psis_int_an_ij, ij_total_mcse(m, lo, n_chains = 4L),
               tolerance = 1e-12)
})

test_that("the integrated IJ column is one per-rep scalar on every fold", {
  m <- lb_int_matrix(S = 800L, n = 6L)
  memo <- memo_new()
  assign("integrated_log_lik_an", m, envir = memo)
  full <- lb_int_bundle()
  vals <- vapply(c(1L, 3L, 6L), function(k)
    est_psis_int_an(adapter_base(), resolve_model("sleep"), full, k, list(), 1L,
               lb_sampling, memo)$mcse_psis_int_an_ij, numeric(1))
  expect_true(all(is.finite(vals)))
  expect_identical(vals[[2L]], vals[[1L]])
  expect_identical(vals[[3L]], vals[[1L]])
  ## Cell-level keys stay after a fold purge.
  expect_true(memo_has(memo, "ij_mcse_psis_int_an"))
  memo_purge_fold(memo, 3L)
  expect_true(memo_has(memo, "ij_mcse_psis_int_an"))
  expect_true(memo_has(memo, "ij_loo_psis_int_an"))
})

test_that("the psis_int methods read the mode's memo slot", {
  ## Two modes, two slots, two answers from one fold: this is what the
  ## `integrated_log_lik_<mode>` key gives on a dual-variant cell.
  qu <- lb_int_matrix(S = 800L, n = 5L, seed = 1L)
  la <- qu + 0.25                                    # a constant Laplace bias
  memo <- memo_new()
  assign("integrated_log_lik_qu", qu, envir = memo)
  assign("integrated_log_lik_la", la, envir = memo)
  spec <- resolve_model("gcse_bb_group")
  full <- lb_int_bundle(cell = "gcse_bb_group")
  a <- est_psis_int_qu(adapter_base(), spec, full, 2L,
                       METHOD_REGISTRY$psis_int_qu$config, 1L, lb_sampling, memo)
  b <- est_psis_int_la(adapter_base(), spec, full, 2L,
                       METHOD_REGISTRY$psis_int_la$config, 1L, lb_sampling, memo)
  expect_identical(names(a), method_columns("psis_int_qu"))
  expect_identical(names(b), method_columns("psis_int_la"))
  ## PSIS is equivariant under a per-fold constant shift of the
  ## integrand: elpd moves by the shift, k is unchanged.
  expect_equal(b$elpd_psis_int_la - a$elpd_psis_int_qu, 0.25,
               tolerance = 1e-8)
  expect_equal(b$k_psis_int_la, a$k_psis_int_qu, tolerance = 1e-8)
  ## Each variant's cell-total IJ runs on its own memo slot, so each id
  ## gets its own `ij_*` keys. (The two values agree here, because the
  ## IJ is also equivariant under a per-fold constant shift: the weights
  ## and `ll - elpd` are both unchanged.)
  expect_true(is.finite(a$mcse_psis_int_qu_ij))
  expect_true(is.finite(b$mcse_psis_int_la_ij))
  lo_qu <- suppressWarnings(loo::loo(qu, r_eff = 1, save_psis = TRUE))
  lo_la <- suppressWarnings(loo::loo(la, r_eff = 1, save_psis = TRUE))
  expect_equal(a$mcse_psis_int_qu_ij, ij_total_mcse(qu, lo_qu, n_chains = 4L),
               tolerance = 1e-12)
  expect_equal(b$mcse_psis_int_la_ij, ij_total_mcse(la, lo_la, n_chains = 4L),
               tolerance = 1e-12)
  expect_true(memo_has(memo, "ij_mcse_psis_int_qu"))
  expect_true(memo_has(memo, "ij_mcse_psis_int_la"))
  ## An unsupported mode on this cell is refused, not silently rerouted.
  expect_error(est_psis_int_an(adapter_base(), spec, full, 2L, list(), 1L,
                               lb_sampling, memo), "not available")
})

test_that("est_psis_int_an runs on the analytic cells", {
  m <- lb_int_matrix(S = 800L, n = 4L)
  memo <- memo_new()
  assign("integrated_log_lik_an", m, envir = memo)
  out <- est_psis_int_an(adapter_base(), resolve_model("pupil_group"),
                         lb_int_bundle(cell = "pupil_group"), 1L, list(), 1L,
                         lb_sampling, memo)
  expect_identical(names(out), method_columns("psis_int_an"))
  expect_true(is.finite(out$elpd_psis_int_an))
})

test_that("the integrated GQ passes the CSV precision of the cell", {
  ## The pass transforms the given draws back to the unconstrained
  ## space, so the precision of the cell must reach it. The model is
  ## mocked: no compiler and no CmdStan.
  seen <- NULL
  n_folds <- 18L
  fake_model <- list(generate_quantities = function(...) {
    a <- list(...)
    seen <<- a$sig_figs
    m <- matrix(-1, 4L, n_folds,
                dimnames = list(NULL, sprintf("log_lik_g[%d]", 1:n_folds)))
    list(draws = function(variable, format = "matrix")
      posterior::as_draws_matrix(m))
  })
  testthat::local_mocked_bindings(compile_model = function(...) fake_model)
  ad <- adapter_base(list(
    load_data = function(spec) list(data = data.frame(Subject = rep(1:18, 2))),
    standata = function(spec, data, train_idx = NULL) list(N = 36L, N_1 = 18L)))
  b <- lb_int_bundle(S = 4L, cell = "sleep_group")
  ll <- integrated_log_lik(ad, "sleep_group", b, 2L, memo = memo_new())
  expect_length(ll, 4L)
  ## `sleep_group` has a `cholesky_factor_corr` parameter.
  expect_identical(seen, LB_SIG_FIGS_CHOLESKY)
  expect_identical(.lb_gq_sig_figs("sleep_group"), LB_SIG_FIGS_CHOLESKY)
  ## A cell without such a parameter passes no precision, and so does
  ## an unknown cell and an absent one.
  expect_null(.lb_gq_sig_figs("gcse_bb_group"))
  expect_null(.lb_gq_sig_figs("no_such_cell"))
  expect_null(.lb_gq_sig_figs(NULL))
  expect_null(.lb_gq_sig_figs(character(0)))
})

test_that("a fold outside the matrix is an error, not a wrapped index", {
  m <- lb_int_matrix(S = 400L, n = 3L)
  memo <- memo_new()
  assign("integrated_log_lik_an", m, envir = memo)
  expect_error(integrated_log_lik(adapter_base(), "sleep", lb_int_bundle(),
                                  9L, memo = memo), "outside 1:3")
})

test_that("est_psis_marg reads the fold column of its own fit", {
  m <- lb_int_matrix(S = 800L, n = 7L)
  fit_b <- lb_int_bundle(cell = "roaches", log_lik = m)
  memo <- memo_new()
  assign("intpsis_fit", fit_b, envir = memo)
  out <- est_psis_marg(adapter_base(), resolve_model("roaches"),
                     lb_int_bundle(cell = "roaches"), 5L,
                     METHOD_REGISTRY$psis_marg$config, 1L, lb_sampling, memo)
  expect_identical(names(out), method_columns("psis_marg"))
  ref <- .lb_int_psis_fold(m[, 5L], n_chains = 4L)
  expect_equal(out$elpd_psis_marg, ref$elpd, tolerance = 1e-12)
  expect_equal(out$k_psis_marg, ref$k, tolerance = 1e-12)
  expect_equal(METHOD_REGISTRY$psis_marg$config$reltol, 1e-4)
})

test_that("est_mlbridge_marg differences two marginal log marginal likelihoods", {
  ## The estimate is `logml_full - logml_fold`, with the two bridge runs
  ## independent, so their MCSEs add in quadrature.
  memo <- memo_new()
  assign("marginal_fit_full", lb_int_bundle(cell = "pupil_group"), envir = memo)
  assign("marginal_fit_fold3", lb_int_bundle(cell = "pupil_group"), envir = memo)
  assign("marginal_logml_full_fold3", list(logml = -1000.5, mcse_logml = 0.03),
         envir = memo)
  assign("marginal_logml_fold3", list(logml = -1124.75, mcse_logml = 0.04),
         envir = memo)
  out <- est_mlbridge_marg(adapter_base(), resolve_model("pupil_group"),
                         lb_int_bundle(cell = "pupil_group"), 3L, list(), 1L,
                         lb_sampling, memo)
  expect_identical(names(out), method_columns("mlbridge_marg"))
  expect_equal(out$elpd_mlbridge_marg, 124.25, tolerance = 1e-12)
  expect_equal(out$mcse_mlbridge_marg, sqrt(0.03^2 + 0.04^2), tolerance = 1e-12)
})

test_that("est_mlbridge_marg is NA when a log marginal likelihood is not finite", {
  ## A failed bridge run is NA, never an error and never a silent zero.
  memo <- memo_new()
  assign("marginal_fit_full", lb_int_bundle(), envir = memo)
  assign("marginal_fit_fold1", lb_int_bundle(), envir = memo)
  assign("marginal_logml_full_fold1", list(logml = -10, mcse_logml = 0.02),
         envir = memo)
  assign("marginal_logml_fold1",
         list(logml = NA_real_, mcse_logml = NA_real_, error = "not converged"),
         envir = memo)
  out <- est_mlbridge_marg(adapter_base(), resolve_model("pupil_group"),
                         lb_int_bundle(), 1L, list(), 1L, lb_sampling, memo)
  expect_true(is.na(out$elpd_mlbridge_marg))
  expect_true(is.na(out$mcse_mlbridge_marg))
})

test_that("est_cvbridge_marg bridges the two marginal posteriors through est_bridge.R", {
  ## `cvbridge_marg` is `cvbridge` run on the marginal posteriors, so it
  ## calls `R/est_bridge.R` and carries no bridge of its own. The
  ## adapter here is pure R: `unconstrain()` returns the draws and
  ## `log_density()` a quadratic, which is all the Meng-Wong iteration
  ## needs.
  ## The call is direct, so the helper's absence is a load-time error,
  ## not a skip.
  expect_true(is.function(.lb_cvbridge_run))
  expect_true(is.function(.lb_cvbridge_mmall_run))
  set.seed(5L)
  s <- 600L
  u_full <- matrix(stats::rnorm(s * 2L), s, 2L, dimnames = list(NULL, c("a", "b")))
  u_fold <- matrix(stats::rnorm(s * 2L, 0.3), s, 2L, dimnames = list(NULL, c("a", "b")))
  ## Two Gaussian targets whose log normalizing constants differ by 0.5,
  ## so `elpd = log Z_full - log Z_fold` is known.
  ld <- function(mu, shift) function(bundle, upars) {
    u <- as.matrix(upars)
    -0.5 * rowSums(sweep(u, 2L, mu, "-")^2) + shift
  }
  full_b <- lb_int_bundle(S = s, cell = "pupil_group")
  fold_b <- lb_int_bundle(S = s, cell = "pupil_group")
  ad <- adapter_base(list(
    unconstrain = function(bundle, draws = NULL)
      if (identical(bundle$meta$target, "fold")) u_fold else u_full,
    log_density = function(bundle, upars)
      if (identical(bundle$meta$target, "fold"))
        ld(c(0.3, 0.3), 0.5)(bundle, upars) else ld(c(0, 0), 0)(bundle, upars)))
  fold_b$meta$target <- "fold"
  memo <- memo_new()
  assign("marginal_fit_full", full_b, envir = memo)
  assign("marginal_fit_fold2", fold_b, envir = memo)
  out <- est_cvbridge_marg(ad, resolve_model("pupil_sigma_group"), full_b, 2L,
                        METHOD_REGISTRY$cvbridge_marg$config, 1L, lb_sampling,
                        memo)
  expect_identical(names(out), method_columns("cvbridge_marg"))
  ## elpd = -(log Z_fold - log Z_full) = -0.5 up to bridge MC error,
  ## which is ~0.03 nat at S = 600 per side.
  expect_lt(abs(out$elpd_cvbridge_marg + 0.5), 0.1)
  expect_type(out$mm_cvbridge_marg_applied, "logical")
  expect_false(out$mm_cvbridge_marg_applied)             # a clean bridge
  ## The gap of the plain component, as `gap_cvbridge` (the audit flag input).
  bb <- .lb_cvbridge_run(full_b, fold_b, ad)
  expect_equal(out$gap_cvbridge_marg, as.numeric(bb$gap))
  expect_true(is.finite(out$gap_cvbridge_marg))

  ## With the registry config the rescue is
  ## off, so the flag is FALSE whatever the bridge did. Run the bridge
  ## trust rule with a config that would flag every fold (`mcse_gate = 0`)
  ## and check that the registry config still does not.
  cfg_open <- utils::modifyList(METHOD_REGISTRY$cvbridge_marg$config,
                               list(mcse_gate = 0, gap_wide = 0))
  memo2 <- memo_new()
  assign("marginal_fit_full", full_b, envir = memo2)
  assign("marginal_fit_fold2", fold_b, envir = memo2)
  open <- est_cvbridge_marg(ad, resolve_model("pupil_sigma_group"), full_b, 2L,
                        cfg_open, 1L, lb_sampling, memo2)
  expect_true(open$mm_cvbridge_marg_applied)
  ## The MM component of this synthetic pair is a pure translation of a
  ## Gaussian, so it estimates the same log-Z ratio.
  expect_lt(abs(open$elpd_cvbridge_marg + 0.5), 0.2)
})

test_that("the cvbridge_marg rescue gate comes from config, and is off on the reference", {
  ## The bridge trust rule reads its thresholds from the method config,
  ## so a registry entry can change them. The defaults are the 0.3 / 50
  ## of `est_bridge.R`.
  expect_identical(LB_INTBRIDGE_DEFAULTS$mcse_gate, 0.3)
  expect_identical(LB_INTBRIDGE_DEFAULTS$gap_wide, 50)
  expect_null(LB_INTBRIDGE_DEFAULTS$mm_gate_mcse)
  expect_identical(METHOD_REGISTRY$cvbridge_marg$config$mcse_gate, Inf)
  expect_identical(METHOD_REGISTRY$cvbridge_marg$config$gap_wide, Inf)
  ## `Inf` on both thresholds is read as "rescue off", so even a failed
  ## plain bridge does not select the MM component: on
  ## `pupil_sigma_group` the MM component is the one the reference policy
  ## rejects (`METHODS.md` §8.12, `REFERENCES.md` §4.5: cross-rep sd 10.7
  ## against 0.83).
  ## A fold log density of NA is the simplest input that makes the plain
  ## bridge fail (a non-finite log-ratio).
  set.seed(9L)
  s <- 400L
  u_full <- matrix(stats::rnorm(s * 2L), s, 2L,
                   dimnames = list(NULL, c("a", "b")))
  u_fold <- u_full + 60
  full_b <- lb_int_bundle(S = s, cell = "pupil_sigma_group")
  fold_b <- lb_int_bundle(S = s, cell = "pupil_sigma_group")
  fold_b$meta$target <- "fold"
  ad <- adapter_base(list(
    unconstrain = function(bundle, draws = NULL)
      if (identical(bundle$meta$target, "fold")) u_fold else u_full,
    log_density = function(bundle, upars) {
      u <- as.matrix(upars)
      if (identical(bundle$meta$target, "fold")) return(rep(NA_real_, nrow(u)))
      -0.5 * rowSums(u^2)
    }))
  memo <- memo_new()
  assign("marginal_fit_full", full_b, envir = memo)
  assign("marginal_fit_fold1", fold_b, envir = memo)
  out <- est_cvbridge_marg(ad, resolve_model("pupil_sigma_group"), full_b, 1L,
                        METHOD_REGISTRY$cvbridge_marg$config, 1L, lb_sampling,
                        memo)
  expect_identical(names(out), method_columns("cvbridge_marg"))
  expect_false(out$mm_cvbridge_marg_applied)
  ## The plain bridge failed, so the reported value is NA. That is the
  ## purpose of the `Inf` thresholds: a failed reference must be visible.
  ## The rejected component must not replace it.
  expect_true(is.na(out$elpd_cvbridge_marg))
})

test_that("the marginal fit retry gate is finite unconstrained draws", {
  ## Attempt 1 (default seed) gives one `Inf` unconstrained value, so
  ## attempt 2 refits with `base_seed + seed_step`.
  calls <- list()
  set.seed(3L)
  s <- 400L
  u_full <- matrix(stats::rnorm(s * 2L), s, 2L, dimnames = list(NULL, c("a", "b")))
  u_fold <- matrix(stats::rnorm(s * 2L, 0.2), s, 2L, dimnames = list(NULL, c("a", "b")))
  local_mocked_bindings(
    fit_marginal = function(ad, spec, rep_id, sampling, data = NULL,
                            fold = NULL, seed = NULL) {
      calls[[length(calls) + 1L]] <<- list(fold = fold, seed = seed)
      b <- lb_int_bundle(S = s, cell = "pupil_sigma_group")
      b$meta$target <- if (is.null(fold)) "full" else "fold"
      b$meta$bad <- !is.null(fold) && is.null(seed)
      b
    })
  ad <- adapter_base(list(
    unconstrain = function(bundle, draws = NULL) {
      u <- if (identical(bundle$meta$target, "fold")) u_fold else u_full
      if (isTRUE(bundle$meta$bad)) u[2L, 1L] <- Inf
      u
    },
    log_density = function(bundle, upars) {
      mu <- if (identical(bundle$meta$target, "fold")) 0.2 else 0
      -0.5 * rowSums((as.matrix(upars) - mu)^2)
    }))
  memo <- memo_new()
  out <- est_cvbridge_marg(ad, resolve_model("pupil_sigma_group"),
                           lb_int_bundle(cell = "pupil_sigma_group"), 3L,
                           METHOD_REGISTRY$cvbridge_marg$config, 1L,
                           lb_sampling, memo)
  expect_true(is.finite(out$elpd_cvbridge_marg))
  ## full (attempt 1), fold attempt 1, fold attempt 2
  expect_length(calls, 3L)
  expect_null(calls[[1L]]$fold)
  expect_null(calls[[2L]]$seed)
  expect_identical(calls[[3L]]$seed,
                   as.integer(seed_for("pupil_sigma_group", 1L, 3L) +
                                LB_INTBRIDGE_DEFAULTS$seed_step))
  expect_true(memo_has(memo, "marginal_fit_full"))
  expect_true(memo_has(memo, "marginal_fit_fold3"))
  expect_false(isTRUE(memo_get(memo, "marginal_fit_fold3", function() NULL)$meta$bad))
  ## Every attempt non-finite: an error that names the fit and the count.
  expect_error(.lb_marginal_fit(
    adapter_base(list(unconstrain = function(bundle, draws = NULL)
      matrix(Inf, 2L, 2L))),
    "pupil_sigma_group", 1L, lb_sampling, 3L, 2L),
    "fold0003 failed after 2 attempts.*non-finite unconstrained")
})

test_that("cvbridge_marg carries no bridge of its own", {
  ## The package has one Meng-Wong iteration (`METHODS.md` §6).
  ## There is no name-resolution layer (`.lb_int_bridge_fn` plus
  ## `.lb_int_bridge_call`); the call is direct.
  ns <- ls(asNamespace("loobench"), all.names = TRUE)
  expect_false(".lb_int_bridge_fn" %in% ns)
  expect_false(".lb_int_bridge_call" %in% ns)
  expect_false(".LB_BRIDGE_CORE_NAMES" %in% ns)
  expect_false(".LB_BRIDGE_MM_NAMES" %in% ns)
  ## `est_cvbridge_marg()` names the three `est_bridge.R` helpers it calls,
  ## and nothing that iterates.
  body_txt <- paste(deparse(body(est_cvbridge_marg)), collapse = " ")
  expect_match(body_txt, "\\.lb_cvbridge_run\\(")
  expect_match(body_txt, "\\.lb_cvbridge_mmall_run\\(")
  expect_match(body_txt, "\\.lb_bridge_suspect\\(")
  expect_false(grepl("maxiter", body_txt, fixed = TRUE))
})

# ── 5. The refusal ─────────────────────────────────────────────────────

test_that("every integrated estimator refuses a bundle without a fit", {
  ## A stripped fixture (`R/fixtures.R`) has `fit = NULL`, and none of
  ## these methods can run on one: the message must say so, instead of
  ## failing inside cmdstanr with a compile error.
  draws <- posterior::as_draws_matrix(matrix(stats::rnorm(20L), 10L, 2L))
  full <- fit_bundle(fit = NULL, model = NULL, standata = list(N = 2L),
                     draws = draws, log_lik = NULL,
                     diag = list(init_kind = "random", n_divergent = 0,
                                 n_max_treedepth = 0, min_ebfmi = 1.2),
                     meta = list(cell = "sleep", rep_id = 1L, target = "full",
                                 S = 10L, seed = 1L))
  cases <- list(
    list(f = est_psis_int_an, cell = "sleep", cfg = list()),
    list(f = est_psis_int_an, cell = "sleep_group", cfg = list()),
    list(f = est_psis_int_la, cell = "verbagg_group", cfg = list()),
    list(f = est_psis_int_qu, cell = "nabiximols_group", cfg = list()),
    list(f = est_psis_marg, cell = "roaches", cfg = list()),
    list(f = est_mlbridge_marg, cell = "pupil_group", cfg = list()),
    list(f = est_cvbridge_marg, cell = "pupil_sigma_group", cfg = list()))
  for (cs in cases) {
    b <- full
    b$meta$cell <- cs$cell
    expect_error(cs$f(adapter_base(), resolve_model(cs$cell), b, 1L, cs$cfg,
                      1L, lb_sampling, memo_new()),
                 "fit = NULL", info = cs$cell)
  }
})

test_that("the GQ refusal names the program it cannot run", {
  ## Same refusal from the adapter side, for a caller that reaches
  ## `integrated_log_lik()` directly with an empty memo.
  draws <- posterior::as_draws_matrix(matrix(stats::rnorm(20L), 10L, 2L))
  b <- fit_bundle(NULL, NULL, list(N = 2L), draws, NULL,
                  diag = list(init_kind = "random", n_divergent = 0,
                              n_max_treedepth = 0, min_ebfmi = 1.2),
                  meta = list(cell = "sleep", rep_id = 1L, target = "full",
                              S = 10L, seed = 1L))
  expect_error(integrated_log_lik(adapter_base(), "sleep", b, 1L,
                                  memo = memo_new()),
               "sleep_brms_integrate_loo.stan")
})

test_that("the rep-level fit cache keeps one entry per slot", {
  clear_rep_fit_cache()
  n <- 0L
  mk <- function() function() {
    n <<- n + 1L
    n
  }
  expect_equal(.lb_rep_fit("s", "rep1", mk()), 1L)
  expect_equal(.lb_rep_fit("s", "rep1", mk()), 1L)     # hit
  expect_equal(.lb_rep_fit("s", "rep2", mk()), 2L)     # evicted
  expect_equal(.lb_rep_fit("s", "rep1", mk()), 3L)     # and back again
  clear_rep_fit_cache()
  expect_equal(.lb_rep_fit("s", "rep1", mk()), 4L)
})

test_that("the GQ pass of a fold refit selects the group of the fold", {
  ## sleep_t declares `int_group`: a LOO fold selects the subject of its
  ## observation, a LOGO fold its own subject.
  sd <- list(J_1 = c(1L, 1L, 2L, 2L, 3L), int_group = 0L)
  r_t <- integration_resolve("sleep_t", role = "int")
  expect_identical(.lb_int_select_group(sd, r_t, 4L)$int_group, 2L)
  expect_identical(.lb_int_select_group(sd, r_t, NULL)$int_group, 0L)
  r_tg <- integration_resolve("sleep_t_group", role = "int")
  expect_identical(.lb_int_select_group(sd, r_tg, 3L)$int_group, 3L)
  ## The default 0 (every subject) reaches the program through the
  ## controls.
  expect_identical(r_t$controls$int_group, 0L)
  ## A program without `int_group` gets no such field.
  r_s <- integration_resolve("sleep", role = "int")
  expect_null(.lb_int_select_group(list(J_1 = 1:3), r_s, 2L)$int_group)
  expect_null(r_s$controls$int_group)
})
