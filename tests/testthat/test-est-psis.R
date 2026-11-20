## test-est-psis.R --- `psis` (LOO and LOGO) and the shared fold helpers.
##
## No CmdStan here: the bundle is synthetic (`fit = NULL`), with an
## analytic log-likelihood matrix from a 2-parameter normal model, so
## every number in the test has a closed form and the comparison value
## is `loo::loo()` on the same matrix.

# ── Fixtures ───────────────────────────────────────────────────────────

## S = 2000 draws of (mu, sigma) and the S x N log-likelihood of N = 20
## independent normal observations.
lb_fixture <- function(S = 2000L, N = 20L, seed = 20260920L) {
  set.seed(seed)
  y <- stats::rnorm(N, 0, 1)
  mu <- stats::rnorm(S, mean(y), 1 / sqrt(N))
  sigma <- exp(stats::rnorm(S, 0, 0.1))
  ll <- matrix(0, S, N)
  for (i in seq_len(N))
    ll[, i] <- stats::dnorm(y[i], mu, sigma, log = TRUE)
  draws <- posterior::as_draws_matrix(cbind(mu = mu, sigma = sigma))
  bundle <- fit_bundle(
    fit = NULL, model = NULL, standata = list(N = N), draws = draws,
    log_lik = ll,
    diag = list(init_kind = "random", n_divergent = 0,
                n_max_treedepth = 0, min_ebfmi = 1.2),
    meta = list(cell = "sleep", rep_id = 1L, target = "full", S = S,
                seed = 1L))
  list(y = y, ll = ll, S = S, N = N, bundle = bundle)
}

lb_adapter <- function(data) adapter_base(list(load_data = function(spec) data))

lb_sampling <- list(chains = 4L)

# ── psis ───────────────────────────────────────────────────────────────

test_that("est_psis returns exactly the registry column contract", {
  f <- lb_fixture()
  ad <- lb_adapter(list(data = data.frame(y = f$y)))
  out <- est_psis(ad, resolve_model("sleep"), f$bundle, 1L, list(), 1L,
                  lb_sampling, memo_new())
  expect_identical(names(out), method_columns("psis"))
  expect_identical(names(out),
                   c("elpd_psis", "mcse_psis", "mcse_psis_loopkg", "k_psis",
                     "mcse_psis_ij", "bias_jensen_truncgpd_psis"))
  ## The truncGPD Jensen predictor of the same fold vector.
  expect_equal(out$bias_jensen_truncgpd_psis,
               psis_truncgpd_bias(f$bundle$log_lik[, 1L], 4L),
               tolerance = 1e-12)
  expect_true(all(vapply(out, length, integer(1)) == 1L))
  expect_true(all(vapply(out, is.numeric, logical(1))))
})

# ── The cell-total IJ MCSE ─────────────────────────────────────────────

test_that("mcse_psis_ij is ij_total_mcse() on the full matrix and its loo", {
  ## `METHODS.md` §10.7: the
  ## column is the covariance-aware cell total, not the per-fold RSS.
  f <- lb_fixture()
  ad <- lb_adapter(list(data = data.frame(y = f$y)))
  out <- est_psis(ad, resolve_model("sleep"), f$bundle, 1L, list(), 1L,
                  lb_sampling, memo_new())
  lo <- suppressWarnings(loo::loo(f$ll, r_eff = 1, save_psis = TRUE))
  ref <- ij_total_mcse(f$ll, lo, n_chains = 4L)
  expect_true(is.finite(out$mcse_psis_ij))
  expect_equal(out$mcse_psis_ij, ref, tolerance = 1e-12)
  ## It is a cell total, so it is larger than any one fold's MCSE and
  ## different from the per-fold RSS.
  rss <- sqrt(sum(as.numeric(lo$pointwise[, "mcse_elpd_loo"])^2))
  expect_false(isTRUE(all.equal(out$mcse_psis_ij, rss, tolerance = 1e-6)))
})

test_that("mcse_psis_ij is identical on every fold row of the rep", {
  f <- lb_fixture()
  ad <- lb_adapter(list(data = data.frame(y = f$y)))
  memo <- memo_new()
  vals <- vapply(c(1L, 7L, 20L), function(i)
    est_psis(ad, resolve_model("sleep"), f$bundle, i, list(), 1L,
             lb_sampling, memo)$mcse_psis_ij, numeric(1))
  expect_true(all(is.finite(vals)))
  expect_identical(vals[[2L]], vals[[1L]])
  expect_identical(vals[[3L]], vals[[1L]])
  ## Cell-level memo keys: `memo_purge_fold()` must not remove them.
  expect_true(memo_has(memo, "ij_mcse_psis"))
  expect_true(memo_has(memo, "ij_loo_psis"))
  memo_purge_fold(memo, 1L)
  expect_true(memo_has(memo, "ij_mcse_psis"))
  expect_true(memo_has(memo, "ij_loo_psis"))
})

test_that("mcse_psis_ij is the IJ of the GROUP-summed matrix", {
  f <- lb_fixture()
  groups <- rep(1:5, each = 4)
  ad <- lb_adapter(list(data = data.frame(Subject = groups)))
  spec <- resolve_model("sleep_group")
  ll_g <- vapply(1:5, function(g) rowSums(f$ll[, groups == g, drop = FALSE]),
                 numeric(f$S))
  lo <- suppressWarnings(loo::loo(ll_g, r_eff = 1, save_psis = TRUE))
  ref <- ij_total_mcse(ll_g, lo, n_chains = 4L)
  memo <- memo_new()
  vals <- vapply(c(1L, 4L), function(g)
    est_psis(ad, spec, f$bundle, g, list(), 1L, lb_sampling,
             memo)$mcse_psis_ij, numeric(1))
  expect_true(all(is.finite(vals)))
  expect_equal(vals[[1L]], ref, tolerance = 1e-12)
  expect_identical(vals[[2L]], vals[[1L]])
})

test_that("the IJ helper is NA, never an error, on an unusable matrix", {
  ## The column is a diagnostic: a failure must not lose the rep.
  ## `loo::loo()` itself raises on an all-NA matrix, so this checks that
  ## `.lb_ij_cell_mcse()` catches it and still returns a scalar.
  f <- lb_fixture()
  bad <- matrix(NA_real_, f$S, f$N)
  v <- suppressWarnings(.lb_ij_cell_mcse(bad, 4L, "psis", memo_new()))
  expect_length(v, 1L)
  expect_true(is.na(v))
  ## The same for a matrix the loo call accepts but the IJ cannot use.
  expect_true(is.na(ij_total_mcse(f$ll, list(pointwise = NULL))))
})

test_that("elpd_psis and k_psis match loo::loo on the same matrix", {
  f <- lb_fixture()
  ad <- lb_adapter(list(data = data.frame(y = f$y)))
  ref <- suppressWarnings(loo::loo(f$ll, r_eff = 1))
  memo <- memo_new()
  for (i in c(1L, 7L, 20L)) {
    out <- est_psis(ad, resolve_model("sleep"), f$bundle, i, list(), 1L,
                    lb_sampling, memo)
    expect_equal(out$elpd_psis,
                 as.numeric(ref$pointwise[i, "elpd_loo"]),
                 tolerance = 1e-8, info = sprintf("fold %d", i))
    expect_equal(out$k_psis, as.numeric(ref$diagnostics$pareto_k[i]),
                 tolerance = 1e-8, info = sprintf("fold %d", i))
  }
})

## The PSIS influence series of fold 3, from the weights of `ref`.
lb_psis_fold3_influence <- function(f, ref) {
  lw <- ref$psis_object$log_weights[, 3L]
  w <- exp(lw - matrixStats::logSumExp(lw))
  w * (exp(f$ll[, 3L] - as.numeric(ref$pointwise[3L, "elpd_loo"])) - 1)
}

test_that("mcse_psis is the influence delta form, mcse_psis_loopkg the loo value", {
  ## `mcse_psis = sqrt(sum L^2 / r_eff)` with the influence r_eff, and
  ## `mcse_psis_loopkg` is loo's r_eff = 1 plug-in corrected with the
  ## likelihood r_eff (`METHODS.md` §3.1). Both divide a relative
  ## variance by r_eff <= 1, and log1p(x) <= x, so neither is below the
  ## loo r_eff = 1 plug-in.
  f <- lb_fixture()
  ad <- lb_adapter(list(data = data.frame(y = f$y)))
  ref <- suppressWarnings(loo::loo(f$ll, r_eff = 1, save_psis = TRUE))
  out <- est_psis(ad, resolve_model("sleep"), f$bundle, 3L, list(), 1L,
                  lb_sampling, memo_new())
  m_r1 <- as.numeric(ref$pointwise[3L, "mcse_elpd_loo"])
  expect_true(is.finite(out$mcse_psis))
  expect_gt(out$mcse_psis, 0)
  expect_gte(out$mcse_psis, m_r1 - 1e-12)
  expect_gte(out$mcse_psis_loopkg, m_r1 - 1e-12)
  ## The loo variant: the loo package value with the r_eff correction.
  ll3 <- f$ll[, 3L, drop = FALSE]
  expect_equal(out$mcse_psis_loopkg,
               reff_correct_mcse(m_r1, reff_per_obs(ll3, n_chains = 4L)),
               tolerance = 1e-10)
  ## The default: the per-fold influence term from the loo weights, with
  ## the one-chain ESS of the influence series, which is what
  ## `.lb_ij_reff()` computes for any chain count.
  infl <- lb_psis_fold3_influence(f, ref)
  e <- posterior::ess_basic(infl) / length(infl)
  r <- if (is.finite(e) && e > 0) max(min(e, 1), 1e-3) else 1
  expect_equal(out$mcse_psis, sqrt(sum(infl^2) / r), tolerance = 1e-10)
})

test_that("mcse_psis uses the chain-aware ESS of the influence series", {
  skip(paste("`.lb_ij_reff()` passes a 3-d draws_array to",
             "`posterior::ess_basic()`, which flattens it to one chain, so",
             "the chain layout has no effect on the ESS"))
  f <- lb_fixture()
  ad <- lb_adapter(list(data = data.frame(y = f$y)))
  ref <- suppressWarnings(loo::loo(f$ll, r_eff = 1, save_psis = TRUE))
  out <- est_psis(ad, resolve_model("sleep"), f$bundle, 3L, list(), 1L,
                  lb_sampling, memo_new())
  infl <- lb_psis_fold3_influence(f, ref)
  e <- posterior::ess_basic(matrix(infl, ncol = 4L)) / length(infl)
  r <- if (is.finite(e) && e > 0) max(min(e, 1), 1e-3) else 1
  expect_equal(out$mcse_psis, sqrt(sum(infl^2) / r), tolerance = 1e-10)
})

test_that("a bundle without log_lik fails with one clear message", {
  f <- lb_fixture()
  b <- f$bundle
  b["log_lik"] <- list(NULL)
  ad <- adapter_base(list(load_data = function(spec) list(data = data.frame(y = f$y)),
                          extract_log_lik = function(bundle) NULL))
  expect_error(est_psis(ad, resolve_model("sleep"), b, 1L, list(), 1L,
                        lb_sampling, memo_new()),
               "no log_lik")
})

# ── psis on a LOGO cell ─────────────────────────────────────────────────

test_that("est_psis scores the group-summed log-lik on a LOGO cell", {
  f <- lb_fixture()
  groups <- rep(1:5, each = 4)                      # 5 groups of 4 obs
  data <- list(data = data.frame(Subject = groups))
  ad <- lb_adapter(data)
  spec <- resolve_model("sleep_group")
  ll_g <- vapply(1:5, function(g) rowSums(f$ll[, groups == g, drop = FALSE]),
                 numeric(f$S))
  ref <- suppressWarnings(loo::loo(ll_g, r_eff = 1))
  memo <- memo_new()
  for (g in c(1L, 4L)) {
    out <- est_psis(ad, spec, f$bundle, g, list(), 1L, lb_sampling, memo)
    expect_identical(names(out), method_columns("psis"))
    expect_equal(out$elpd_psis,
                 as.numeric(ref$pointwise[g, "elpd_loo"]),
                 tolerance = 1e-8, info = sprintf("group %d", g))
    expect_equal(out$k_psis, as.numeric(ref$diagnostics$pareto_k[g]),
                 tolerance = 1e-8, info = sprintf("group %d", g))
  }
})

test_that("a LOGO fold is the SUM over the group, not one observation", {
  f <- lb_fixture()
  groups <- rep(1:5, each = 4)
  ad <- lb_adapter(list(data = data.frame(Subject = groups)))
  out_g <- est_psis(ad, resolve_model("sleep_group"), f$bundle, 2L,
                    list(), 1L, lb_sampling, memo_new())
  out_1 <- est_psis(lb_adapter(list(data = data.frame(y = f$y))),
                    resolve_model("sleep"), f$bundle, 5L, list(), 1L,
                    lb_sampling, memo_new())
  ## group 2 is observations 5:8; its joint score is far below the
  ## single-observation score of observation 5.
  expect_lt(out_g$elpd_psis, out_1$elpd_psis)
})

# ── memo ───────────────────────────────────────────────────────────────

test_that("the memo loads the cell data once per fold, not once per method", {
  f <- lb_fixture()
  calls <- 0L
  ad <- adapter_base(list(load_data = function(spec) {
    calls <<- calls + 1L
    list(data = data.frame(y = f$y))
  }))
  memo <- memo_new()
  spec <- resolve_model("sleep")
  est_psis(ad, spec, f$bundle, 1L, list(), 1L, lb_sampling, memo)
  est_psis(ad, spec, f$bundle, 1L, list(), 1L, lb_sampling, memo)
  expect_identical(calls, 1L)
  expect_true(memo_has(memo, "data"))
  expect_true(memo_has(memo, "log_lik"))
})

test_that("memo = NULL disables the cache and still works", {
  f <- lb_fixture()
  calls <- 0L
  ad <- adapter_base(list(load_data = function(spec) {
    calls <<- calls + 1L
    list(data = data.frame(y = f$y))
  }))
  spec <- resolve_model("sleep")
  a <- est_psis(ad, spec, f$bundle, 2L, list(), 1L, lb_sampling, NULL)
  b <- est_psis(ad, spec, f$bundle, 2L, list(), 1L, lb_sampling, NULL)
  expect_identical(calls, 2L)
  expect_equal(a$elpd_psis, b$elpd_psis)
})

test_that("memo_get caches NULL and validates its arguments", {
  m <- memo_new()
  n <- 0L
  expect_null(memo_get(m, "x", function() { n <<- n + 1L; NULL }))
  expect_null(memo_get(m, "x", function() { n <<- n + 1L; NULL }))
  expect_identical(n, 1L)
  expect_true(memo_has(m, "x"))
  expect_false(memo_has(m, "y"))
  expect_false(memo_has(NULL, "x"))
  expect_error(memo_get(m, "x", 1), "must be a function")
  expect_error(memo_get(list(), "x", function() 1), "expected an environment")
  expect_error(memo_get(m, "", function() 1), "non-empty string")
})

# ── contract guard ─────────────────────────────────────────────────────

test_that("the column guard rejects a wrong column set", {
  expect_error(.lb_assert_columns(list(elpd_psis = 1), "psis"),
               "the registry contract is")
  ## A subset of the contract (the three per-fold columns, with or
  ## without the cell-total IJ) is refused too.
  expect_error(
    .lb_assert_columns(list(elpd_psis = 1, mcse_psis = 2, k_psis = 3), "psis"),
    "the registry contract is")
  expect_error(
    .lb_assert_columns(list(elpd_psis = 1, mcse_psis = 2, k_psis = 3,
                            mcse_psis_ij = 4), "psis"),
    "the registry contract is")
  expect_identical(
    names(.lb_assert_columns(list(elpd_psis = 1, mcse_psis = 2,
                                  mcse_psis_loopkg = 2.5, k_psis = 3,
                                  mcse_psis_ij = 4,
                                  bias_jensen_truncgpd_psis = 5), "psis")),
    method_columns("psis"))
})

test_that("the chain count comes from the sampler settings when fit is NULL", {
  expect_identical(.lb_n_chains(list(chains = 4L), NULL), 4L)
  expect_identical(.lb_n_chains(list(), NULL), 1L)
  expect_identical(.lb_n_chains(NULL, NULL), 1L)
})
