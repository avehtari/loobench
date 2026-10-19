## test-regression-mixis.R --- stored-value regression tests for the
## `mixis` / `mixis_bal` arithmetic: `.lb_mixis_terms()` (weights, common
## term and elpd), `.lb_mixis_balanced_alpha()` and `.lb_mixis_mcse()`.
##
## Input: a synthetic chain-stacked log-likelihood matrix from a fixed
## seed. Each test compares with `_expected/mixis.rds` (relative
## tolerance 1e-10). See `helper-regression.R` and
## `_expected/make_expected.R`.

REG_MODULE <- "mixis"

## S divisible by 4 (4 chains). The magnitudes keep `exp(-l_common)`
## inside double precision; the underflow case is a separate test. One
## fold has a heavier tail, so that the weights are not all alike.
rg_mixis_ll <- function(S = 400L, N = 8L, seed = 20260921L) {
  set.seed(seed)
  ll <- matrix(stats::rnorm(S * N, mean = -1.2, sd = 0.6), S, N)
  ll[, N] <- stats::rnorm(S, mean = -4, sd = 1.4)
  ll
}

# ── Weight construction ────────────────────────────────────────────────

test_that("the alpha-weighted and the plain elpd have the stored values", {
  ll <- rg_mixis_ll()
  la <- log(c(1, 2, 0.5, 4, 0.1, 1, 3, 0.7))
  expect_regression(.lb_mixis_terms(ll, la)$elpd, REG_MODULE, "elpd_alpha")
  expect_regression(.lb_mixis_terms(ll)$elpd, REG_MODULE, "elpd_plain")
  ## alpha = 1 is the plain estimator.
  expect_equal(.lb_mixis_terms(ll, rep(0, ncol(ll)))$elpd,
               .lb_mixis_terms(ll)$elpd, tolerance = 1e-12)
})

test_that("the common term with alpha has the stored values", {
  ll <- rg_mixis_ll()
  la <- log(seq(0.2, 1.6, length.out = ncol(ll)))
  tm <- .lb_mixis_terms(ll, la)
  expect_regression(tm$l_common, REG_MODULE, "l_common_alpha")
  ## The common term is log sum_k alpha_k / p(y_k | theta_s).
  expect_equal(tm$l_common,
               as.numeric(matrixStats::rowLogSumExps(sweep(-ll, 2, la, "+"))),
               tolerance = 1e-12)
})

# ── Balanced alpha ─────────────────────────────────────────────────────

test_that("balanced alpha has the stored values", {
  set.seed(7)
  e <- stats::rnorm(12, -2, 3)
  a <- .lb_mixis_balanced_alpha(e)
  expect_regression(a, REG_MODULE, "balanced_alpha")
  ## The best-predicted fold gets weight 1; no weight is larger.
  expect_equal(max(a), 1, tolerance = 1e-12)
  expect_true(all(a > 0 & a <= 1))
  ## A missing pilot elpd is ignored.
  expect_equal(.lb_mixis_balanced_alpha(c(e, NA_real_))[seq_along(e)], a,
               tolerance = 1e-12)
  expect_error(.lb_mixis_balanced_alpha(numeric(0)), "PSIS pilot")
})

# ── MCSE ───────────────────────────────────────────────────────────────

test_that("the per-fold MCSE has the stored values", {
  ll <- rg_mixis_ll()
  tm <- .lb_mixis_terms(ll)
  v <- exp(tm$log_w)
  for (n_ch in c(1L, 4L))
    expect_regression(.lb_mixis_mcse(tm$l_common, v, n_ch), REG_MODULE,
                      sprintf("mcse_plain_chains%d", n_ch))
})

test_that("the alpha-weighted MCSE has the stored values", {
  ll <- rg_mixis_ll()
  la <- log(.lb_mixis_balanced_alpha(seq(-3, 0, length.out = ncol(ll))))
  tm <- .lb_mixis_terms(ll, la)
  v <- exp(tm$log_w)
  expect_regression(.lb_mixis_mcse(tm$l_common, v, 4L), REG_MODULE,
                    "mcse_alpha_chains4")
})

test_that("the MCSE stays finite when exp(-l_common) underflows", {
  ## `exp(-l_common)` underflows to 0 once `l_common > 745`. The MCSE
  ## uses a shifted common term, so the value does not change and the
  ## underflow case is computable.
  ll <- rg_mixis_ll()
  base <- .lb_mixis_terms(ll)
  tm <- .lb_mixis_terms(ll - 900)
  v <- exp(tm$log_w)
  expect_true(all(tm$l_common > 745))
  expect_true(all(exp(-tm$l_common) == 0))
  mine <- .lb_mixis_mcse(tm$l_common, v, 4L)
  expect_true(all(is.finite(mine)))
  ## A constant added to every log-likelihood does not change the weights, so
  ## the MCSE is the one of the unshifted problem.
  expect_equal(v, exp(base$log_w), tolerance = 1e-12)
  expect_equal(mine, .lb_mixis_mcse(base$l_common, exp(base$log_w), 4L),
               tolerance = 1e-12)
  expect_regression(mine, REG_MODULE, "mcse_underflow_chains4")
})
