## test-regression-predictors.R --- stored-value regression tests for the
## bias predictors and bounds: `brute_p_max()`, `truncgpd_mcse()`
## with the hybrid bound `.lb_hybrid_bound()`, `psis_truncgpd_bias()` and
## `mixis_jensen_bias()`.
##
## Input: a synthetic log-likelihood matrix with light and heavy tails,
## so that the truncGPD fit sees k < 0.5, 0.5 < k < 1 and k > 1. Each
## test compares with `_expected/predictors.rds` (relative tolerance
## 1e-10). See `helper-regression.R` and `_expected/make_expected.R`.

REG_MODULE <- "predictors"

## Chain-stacked draws (4 chains of 500).
rg_pred_loglik <- function(S = 2000L, seed = 20261007L) {
  set.seed(seed)
  cbind(stats::rnorm(S, -2, 0.3),
        stats::rnorm(S, -1, 1.2),
        -abs(stats::rt(S, df = 1.5)) - 3,
        log(stats::runif(S)) * 4 - 1,
        stats::rnorm(S, -6, 2.5))
}

# ── 1. The physical bound ──────────────────────────────────────────────

test_that("brute_p_max gives the stored bound for every family", {
  fams <- list(NULL, "bernoulli", "binomial", "beta_binomial", "cumulative",
               "poisson", "negbinomial", "gaussian", "student", "categorical",
               "weibull")
  ys <- c(0, 1, 3, 17, NA, Inf)
  sig <- list(NULL, NA_real_, -1, 0, 0.05, 0.4, 2.5)
  got <- numeric(0)
  for (fam in fams) for (y in ys) for (s in sig) for (n_g in c(1L, 3L)) {
    v <- brute_p_max(fam, y, sigma_min = s, n_g = n_g)
    expect_length(v, 1L)
    got <- c(got, as.numeric(v))
  }
  expect_length(got, 924L)
  expect_regression(got, REG_MODULE, "p_max_grid")
  ## Values with a closed form.
  expect_identical(brute_p_max("poisson", 0), 1)
  expect_equal(brute_p_max("poisson", 4), stats::dpois(4, 4))
  expect_equal(brute_p_max("gaussian", 1.3, sigma_min = 0.5),
               1 / (0.5 * sqrt(2 * pi)))
  expect_identical(brute_p_max("gaussian", 1.3), Inf)
})

test_that("truncgpd_mcse with the hybrid bound gives the stored values", {
  ll <- rg_pred_loglik()
  fields <- c("mcse_truncgpd", "bias_jensen_truncgpd", "k_truncgpd",
              "mcse_truncgpd_hybrid", "bias_jensen_truncgpd_hybrid")
  for (i in seq_len(ncol(ll))) {
    p_max_full <- exp(max(ll[, i]) + 0.4)
    for (p_max in c(Inf, 1, 0.5)) {
      alt <- .lb_hybrid_bound(p_max, p_max_full)
      out <- truncgpd_mcse(ll[, i], p_max = p_max, p_max_alt = alt)
      expect_regression(lapply(out[fields], as.numeric), REG_MODULE,
                        sprintf("hybrid_col%d_pmax%g", i, p_max))
    }
  }
})

# ── 2. The PSIS truncGPD Jensen bias predictor ─────────────────────────

test_that("psis_truncgpd_bias gives the stored predictor", {
  ll <- rg_pred_loglik()
  ## The `psis_bias_chains<n>` keys hold the likelihood-ESS variant
  ## (`reff = "lik"`); the `_infl` keys hold the default.
  for (n_ch in c(4L, 1L, 3L)) {
    for (re in c("lik", "infl")) {
      got <- vapply(seq_len(ncol(ll)),
                    function(i) psis_truncgpd_bias(ll[, i], n_chains = n_ch,
                                                   reff = re),
                    numeric(1))
      key <- sprintf("psis_bias_chains%d%s", n_ch,
                     if (re == "lik") "" else "_infl")
      expect_regression(got, REG_MODULE, key)
    }
  }
  ## PSIS-LOO is -log mean(r), so its Jensen bias is positive.
  expect_true(all(psis_truncgpd_bias(ll[, 2], 4L) > 0))
  expect_true(is.na(psis_truncgpd_bias(c(ll[-1, 1], NA), 4L)))
})

# ── 3. The MixIS Jensen bias predictor ─────────────────────────────────

test_that("mixis_jensen_bias gives the stored predictor", {
  ll <- rg_pred_loglik()
  alphas <- list(plain = NULL, alpha = c(0, -0.3, -2, -0.1, -4))
  for (an in names(alphas)) {
    terms <- .lb_mixis_terms(ll, alphas[[an]])
    v <- exp(terms$log_w)
    for (n_ch in c(4L, 1L)) {
      got <- mixis_jensen_bias(v, terms$l_common, n_chains = n_ch)
      expect_regression(got[c("plug_in", "common", "bias")], REG_MODULE,
                        sprintf("mixis_bias_%s_chains%d", an, n_ch))
      expect_equal(got$bias, got$plug_in + got$common, tolerance = 0)
    }
  }
  ## A constant column has no Monte Carlo error: 0, not NA.
  set.seed(1L)
  v0 <- cbind(rep(1, 400), stats::rexp(400))
  expect_identical(mixis_jensen_bias(v0, stats::rnorm(400), 4L)$plug_in[1], 0)
})
