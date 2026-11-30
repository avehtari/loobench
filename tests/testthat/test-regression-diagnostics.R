## test-regression-diagnostics.R --- stored-value regression tests for the
## `R/diagnostics.R` functions: `truncgpd_mcse()`, `psis_elpd_fold()`,
## `reff_per_obs()`, `reff_correct_mcse()`, `ij_total_mcse()`,
## `mixis_total_mcse()`, `mm_gate_diagnostics()` and `coalesce_k_f()`.
##
## Input: a synthetic S x N log-likelihood matrix with folds of different
## difficulty, from one fixed seed. Each test compares with
## `_expected/diagnostics.rds` (relative tolerance 1e-10). See
## `helper-regression.R` and `_expected/make_expected.R`.

REG_MODULE <- "diagnostics"

## The synthetic input. Five folds: benign, moderate, heavy tail, skewed
## and heaviest tail.
rg_diag_ll <- function() {
  set.seed(20260920)
  ## Two length-4000 log-weight vectors come first in the seed stream of
  ## `test-diagnostics.R`. Draw them too, so that the matrix is the same.
  stats::rt(4000L, df = 3)
  stats::rnorm(4000L, 0, 0.5)
  s_ll <- 2000L
  ll <- matrix(NA_real_, s_ll, 5L)
  ll[, 1] <- stats::rnorm(s_ll, -2.0, 0.4)
  ll[, 2] <- stats::rnorm(s_ll, -1.5, 1.0)
  ll[, 3] <- -abs(stats::rt(s_ll, df = 4)) - 1
  ll[, 4] <- stats::rnorm(s_ll, -3.0, 0.2) - stats::rexp(s_ll, 2)
  ll[, 5] <- -exp(stats::rnorm(s_ll, 0, 0.7))
  ll
}

# ── truncgpd_mcse ──────────────────────────────────────────────────────

test_that("truncgpd_mcse gives the stored truncGPD block", {
  ll <- rg_diag_ll()
  cases <- list(
    list(p_max = Inf, p_max_alt = NULL),
    list(p_max = 1, p_max_alt = NULL),
    list(p_max = 1, p_max_alt = 0.05),
    list(p_max = Inf, p_max_alt = 0.5),
    list(p_max = 1e-3, p_max_alt = NULL),
    list(p_max = 0.5, p_max_alt = 0.05, soft = TRUE))
  for (i in seq_len(ncol(ll))) {
    for (j in seq_along(cases)) {
      cs <- cases[[j]]
      out <- truncgpd_mcse(ll[, i], p_max = cs$p_max, p_max_alt = cs$p_max_alt,
                           p_max_soft = isTRUE(cs$soft))
      expect_regression(out, REG_MODULE,
                        sprintf("truncgpd_fold%d_case%d", i, j))
    }
  }
})

test_that("truncgpd_mcse gives the stored fields of the s_pow_k rule", {
  ## The rule `s_pow_k` caps at `S^k`. Its eight fields keep the values
  ## of the main fields under that cap.
  ll <- rg_diag_ll()
  cases <- list(
    list(p_max = Inf, p_max_alt = NULL),
    list(p_max = 1, p_max_alt = 0.05),
    list(p_max = Inf, p_max_alt = 0.5))
  for (i in seq_len(ncol(ll))) {
    for (j in seq_along(cases)) {
      cs <- cases[[j]]
      out <- truncgpd_mcse(ll[, i], p_max = cs$p_max, p_max_alt = cs$p_max_alt,
                           caps = "s_pow_k")
      expect_regression(out[grep("_s_pow_k$", names(out))], REG_MODULE,
                        sprintf("truncgpd_spowk_fold%d_case%d", i, j))
    }
  }
})

test_that("truncgpd_mcse gives the stored block on the PSIS ratios", {
  ## The PSIS-LOO caller fits the truncGPD to the raw importance
  ## log-ratios, `-log_lik`, with `p_max = Inf`.
  ll <- rg_diag_ll()
  for (i in seq_len(ncol(ll))) {
    out <- truncgpd_mcse(-ll[, i], p_max = Inf, p_max_alt = NULL)
    expect_regression(out, REG_MODULE, sprintf("truncgpd_ratio_fold%d", i))
  }
})

# ── psis_elpd_fold ─────────────────────────────────────────────────────

test_that("psis_elpd_fold gives the stored values, per fold and per matrix", {
  ll <- rg_diag_ll()
  ## The `psis_fold<i>` and `psis_matrix` keys hold the loo variant
  ## (`mcse_loopkg`, `r_eff_lik`) under the names `mcse`, `r_eff`; the
  ## `_infl` keys hold the default.
  loo_fields <- function(d)
    list(elpd = d$elpd, k = d$k, mcse_reff1 = d$mcse_reff1,
         mcse = d$mcse_loopkg, r_eff = d$r_eff_lik)
  for (i in seq_len(ncol(ll))) {
    out <- psis_elpd_fold(ll[, i], n_chains = 4L)
    expect_regression(loo_fields(out), REG_MODULE, sprintf("psis_fold%d", i))
    expect_regression(out[c("mcse", "r_eff")], REG_MODULE,
                      sprintf("psis_fold%d_infl", i))
  }
  ## The matrix form returns the same vectors in one call.
  all_f <- psis_elpd_fold(ll, n_chains = 4L)
  expect_regression(loo_fields(all_f), REG_MODULE, "psis_matrix")
  expect_regression(all_f[c("mcse", "r_eff")], REG_MODULE, "psis_matrix_infl")
  per <- vapply(seq_len(ncol(ll)), function(i)
    psis_elpd_fold(ll[, i], n_chains = 4L)$elpd, numeric(1))
  expect_equal(all_f$elpd, per, tolerance = 1e-12)
})

test_that("reff_per_obs gives the stored relative efficiencies", {
  ll <- rg_diag_ll()
  for (n_ch in c(1L, 4L))
    expect_regression(reff_per_obs(ll, n_chains = n_ch), REG_MODULE,
                      sprintf("reff_per_obs_chains%d", n_ch))
})

test_that("reff_correct_mcse gives the stored values for both conventions", {
  m <- c(0.05, 0.3, 1.2, NA_real_, 0, -1)
  r <- c(0.9, 0.5, 0.1, 0.5, 0.5, 0.5)
  ## `na_on_fail = FALSE` (MM convention) keeps a bad input unchanged.
  keep <- reff_correct_mcse(m, r, na_on_fail = FALSE)
  expect_regression(keep, REG_MODULE, "reff_correct_keep")
  ## `na_on_fail = TRUE` (PSIS convention) gives NA on a bad plug-in.
  psis_style <- reff_correct_mcse(m, r, na_on_fail = TRUE)
  expect_regression(psis_style, REG_MODULE, "reff_correct_na")
  expect_equal(psis_style[1:3], keep[1:3], tolerance = 1e-12)
  expect_true(all(is.na(psis_style[4:6])))
})

# ── ij_total_mcse ──────────────────────────────────────────────────────

test_that("ij_total_mcse gives the stored IJ cell totals", {
  ll <- rg_diag_ll()
  lo <- suppressWarnings(loo::loo(ll, r_eff = 1, save_psis = TRUE))
  for (n_ch in c(1L, 2L, 4L))
    expect_regression(ij_total_mcse(ll, lo, n_ch), REG_MODULE,
                      sprintf("ij_total_chains%d", n_ch))
  expect_gt(ij_total_mcse(ll, lo, 4L), 0)
})

# ── mixis_total_mcse ───────────────────────────────────────────────────

test_that("mixis_total_mcse gives the stored joint cell totals", {
  ll <- rg_diag_ll()
  l_common <- matrixStats::rowLogSumExps(-ll)
  v <- exp(-ll - l_common)
  for (n_ch in c(1L, 2L, 4L))
    expect_regression(mixis_total_mcse(l_common, v, n_ch), REG_MODULE,
                      sprintf("mixis_total_chains%d", n_ch))
  expect_gt(mixis_total_mcse(l_common, v, 4L), 0)
})

# ── mm_gate_diagnostics and coalesce_k_f ───────────────────────────────

test_that("mm_gate_diagnostics gives the stored k_F and ess", {
  ll <- rg_diag_ll()
  ps <- suppressWarnings(loo::psis(-ll, r_eff = 1))
  lw <- as.matrix(stats::weights(ps, log = TRUE, normalize = TRUE))
  ## Every (weights, log_lik) pair is a valid case. On the diagonal the
  ## summand `w * lik` is nearly constant and the GPD fit returns NA; the
  ## off-diagonal pairs give a summand that does not cancel.
  k_f <- k_f0 <- ess <- matrix(NA_real_, ncol(ll), ncol(ll))
  for (i in seq_len(ncol(ll))) {
    for (j in seq_len(ncol(ll))) {
      out <- mm_gate_diagnostics(lw_before = lw[, i], lw_after = lw[, i],
                                 log_lik = ll[, j], n_chains = 4L)
      k_f[i, j] <- out$k_F
      k_f0[i, j] <- out$k_F_iter0
      ess[i, j] <- out$ess
    }
  }
  expect_regression(k_f, REG_MODULE, "mm_gate_k_F")
  expect_regression(k_f0, REG_MODULE, "mm_gate_k_F_iter0")
  expect_regression(ess, REG_MODULE, "mm_gate_ess")
  ## The comparison is not only NA against NA.
  expect_gt(sum(is.finite(k_f)), 10L)
  expect_true(all(is.na(vapply(seq_len(ncol(ll)), function(i)
    mm_gate_diagnostics(NULL, lw[, i], ll[, i])$k_F, numeric(1)))))
})

test_that("coalesce_k_f gives the stored values and is used by the gate", {
  a <- c(0.3, NA_real_, 1.2, NA_real_)
  b <- c(0.9, 0.45, 0.8, NA_real_)
  expect_regression(coalesce_k_f(a, b), REG_MODULE, "coalesce_vector")
  expect_regression(coalesce_k_f(a, 0.6), REG_MODULE, "coalesce_scalar")
  ## A weight vector too short for a GPD fit gives an NA k_F, which the
  ## truncGPD k replaces.
  lw <- rep(-log(100), 100)
  ll_i <- rep(-1, 100)
  out <- mm_gate_diagnostics(lw, lw, ll_i, k_truncgpd = 0.42)
  expect_equal(out$k_F, 0.42, tolerance = 1e-12)
})
