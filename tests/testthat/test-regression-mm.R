## test-regression-mm.R --- stored-value regression tests for the r_eff
## and MCSE helpers behind the `psis_mm` columns:
## `reff_per_obs()` and `reff_correct_mcse(na_on_fail = FALSE)`.
##
## Input: the log-likelihood matrix of a 2-parameter normal model with
## synthetic draws from a fixed seed. Each test compares with
## `_expected/mm.rds` (relative tolerance 1e-10). See
## `helper-regression.R` and `_expected/make_expected.R`.

REG_MODULE <- "mm"

## A well-behaved normal model: every k_psis is well below 0.7.
rg_mm_ll <- function(S = 2000L, N = 20L, seed = 20260920L) {
  set.seed(seed)
  y <- stats::rnorm(N, 0, 1)
  mu <- stats::rnorm(S, mean(y), 1 / sqrt(N))
  sigma <- exp(stats::rnorm(S, 0, 0.1))
  ll <- matrix(0, S, N)
  for (i in seq_len(N))
    ll[, i] <- stats::dnorm(y[i], mu, sigma, log = TRUE)
  ll
}

test_that("reff_per_obs gives the stored values on the normal model", {
  ll <- rg_mm_ll()
  for (n_ch in c(4L, 1L)) {
    r <- reff_per_obs(ll, n_ch)
    expect_length(r, ncol(ll))
    expect_regression(r, REG_MODULE, sprintf("reff_per_obs_chains%d", n_ch))
  }
})

test_that("reff_correct_mcse (MM convention) gives the stored values", {
  ## `na_on_fail = FALSE`: a zero, negative or NA input stays unchanged.
  m <- c(0.001, 0.01, 0.1, 0.25, 0.5, 1, 2, 0, -1, NA_real_)
  for (re in c(1, 0.9, 0.5, 0.1, 1e-3)) {
    got <- reff_correct_mcse(m, re, na_on_fail = FALSE)
    expect_identical(got[8:10], m[8:10], info = sprintf("r_eff = %g", re))
    expect_regression(got, REG_MODULE, sprintf("reff_correct_reff%g", re))
  }
})
