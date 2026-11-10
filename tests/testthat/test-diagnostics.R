## test-diagnostics.R --- the functions of `R/diagnostics.R`: Pareto-k,
## truncGPD MCSE, the IJ and MixIS cell totals, and the diagnostics of
## the post-MM check (`mm_gate_diagnostics()`).
##
## The tests run on synthetic inputs with a fixed seed: a length-4000
## heavy-tailed log-weight vector and a small S by N log-likelihood
## matrix. They check conventions, guards for degenerate input, and
## stored literal values.

## Synthetic fixtures, one seed for the whole file.
fixtures <- local({
  set.seed(20260920)
  s_draws <- 4000L
  ## heavy-tailed log weights (Pareto-k around 0.5 to 2)
  lw_heavy <- as.numeric(rt(s_draws, df = 3))
  lw_mild <- as.numeric(rnorm(s_draws, 0, 0.5))
  ## small S x N log-likelihood matrix with folds of different difficulty
  s_ll <- 2000L
  n_fold <- 5L
  ll <- matrix(NA_real_, s_ll, n_fold)
  ll[, 1] <- rnorm(s_ll, -2.0, 0.4)                    # benign
  ll[, 2] <- rnorm(s_ll, -1.5, 1.0)                    # moderate
  ll[, 3] <- -abs(rt(s_ll, df = 4)) - 1                # heavy tail
  ll[, 4] <- rnorm(s_ll, -3.0, 0.2) - rexp(s_ll, 2)    # skewed
  ll[, 5] <- -exp(rnorm(s_ll, 0, 0.7))                 # very heavy tail
  ## a log-likelihood vector of the same length as the log-weight vectors
  ll_long <- as.numeric(rnorm(s_draws, -2.0, 0.5))
  list(s_draws = s_draws, lw_heavy = lw_heavy, lw_mild = lw_mild,
       ll = ll, ll_long = ll_long, s_ll = s_ll, n_fold = n_fold,
       n_chains = 4L)
})

# ── pareto_k ─────────────────────────────────────────────────────────

test_that("pareto_k uses the canonical convention", {
  x <- exp(fixtures$lw_heavy - max(fixtures$lw_heavy))
  ref <- suppressWarnings(posterior::pareto_khat(x, r_eff = 1, tail = "right"))
  ref <- if (is.list(ref)) as.numeric(ref$khat) else as.numeric(ref)
  expect_equal(pareto_k(x), ref, tolerance = 1e-12)
  ## the log-weight path is the same quantity
  expect_equal(pareto_k(fixtures$lw_heavy, are_log_weights = TRUE), ref,
               tolerance = 1e-12)
  ## a location shift of the log weights does not move it
  expect_equal(pareto_k(fixtures$lw_heavy + 17, are_log_weights = TRUE), ref,
               tolerance = 1e-12)
})

test_that("pareto_k degrades to NA instead of raising", {
  expect_true(is.na(pareto_k(numeric(0))))
  expect_true(is.na(pareto_k(c(1, NA, 3))))
  expect_true(is.na(pareto_k(c(1, Inf))))
  expect_true(is.na(pareto_k(rep(0, 100))))
})

# ── .lb_es_ess_chains ────────────────────────────────────────────────

test_that(".lb_es_ess_chains reshapes by chain and returns NA on a failure", {
  set.seed(31L)
  x <- as.numeric(stats::rnorm(800))
  ## Four chains: the chain-major matrix form.
  expect_equal(.lb_es_ess_chains(x, 4L),
               as.numeric(posterior::ess_mean(matrix(x, 200L, 4L))),
               tolerance = 1e-12)
  ## A chain count that does not divide the length: one chain.
  one <- as.numeric(posterior::ess_mean(x))
  expect_equal(.lb_es_ess_chains(x, 3L), one, tolerance = 1e-12)
  expect_equal(.lb_es_ess_chains(x, 1L), one, tolerance = 1e-12)
  expect_equal(.lb_es_ess_chains(x, 0L), one, tolerance = 1e-12)
  ## A chain count that is NA, and an input the ESS cannot take.
  expect_true(is.na(.lb_es_ess_chains(x, NA_integer_)))
  expect_true(is.na(.lb_es_ess_chains(character(3), 1L)))
})

# ── reff_correct_mcse ────────────────────────────────────────────────

test_that("reff_correct_mcse keeps its accuracy at a small plug-in", {
  ## The correction is the log-normal moment match. For a small `m` the
  ## limit is `m / sqrt(r_eff)`. A form that subtracts 1 from `exp(m^2)`
  ## loses every digit of `m^2` below the resolution of 1.
  m <- 1e-9
  for (re in c(1, 0.9, 0.5, 0.1))
    expect_equal(reff_correct_mcse(m, re), m / sqrt(re), tolerance = 1e-9,
                 info = sprintf("r_eff = %g", re))
  ## The convention that keeps a bad plug-in gives the same value.
  expect_equal(reff_correct_mcse(m, 0.5, na_on_fail = FALSE),
               m / sqrt(0.5), tolerance = 1e-9)
  ## Typical values stay at the moment-match value.
  for (mi in c(0.1, 1)) for (re in c(0.5, 1))
    expect_equal(reff_correct_mcse(mi, re),
                 sqrt(log(1 + (exp(mi^2) - 1) / re)), tolerance = 1e-12,
                 info = sprintf("m = %g, r_eff = %g", mi, re))
})

# ── truncgpd_mcse ────────────────────────────────────────────────────

test_that("truncgpd_mcse guards degenerate input", {
  out <- truncgpd_mcse(rnorm(20))
  expect_true(all(is.na(unlist(out))))
  expect_true(is.na(truncgpd_mcse(c(rnorm(99), NA))$mcse_truncgpd))
  ## the hybrid fields stay NA when no second bound is supplied
  out2 <- truncgpd_mcse(fixtures$ll[, 1], y_max = 1)
  expect_true(is.na(out2$mcse_truncgpd_hybrid))
  expect_true(is.na(out2$tau_eff_hybrid))
  expect_false(is.na(out2$mcse_truncgpd))
})

# ── ij_total_mcse ────────────────────────────────────────────────────

test_that("ij_total_mcse returns NA instead of raising", {
  ll <- fixtures$ll
  lo <- suppressWarnings(loo::loo(ll, r_eff = 1))     # no save_psis
  expect_true(is.na(ij_total_mcse(ll, lo, 4L)))
  expect_true(is.na(ij_total_mcse(ll, list(), 4L)))
})

# ── mixis_total_mcse ─────────────────────────────────────────────────

test_that("mixis_total_mcse is NA on a non-finite input", {
  ll <- fixtures$ll
  l_common <- matrixStats::rowLogSumExps(-ll)
  v <- exp(-ll - l_common)
  bad <- l_common
  bad[3L] <- NA_real_
  expect_true(is.na(mixis_total_mcse(bad, v, 4L)))
  bad_v <- v
  bad_v[2L, 2L] <- Inf
  expect_true(is.na(mixis_total_mcse(l_common, bad_v, 4L)))
})

# ── The two MCSE helpers shared with R/est_bridge.R ───────────────────

## STORED-VALUE TEST. `R/diagnostics.R` holds the single definitions of
## `.lb_mcse_log_mean_exp()` and `.lb_ij_reff()`; `R/est_bridge.R` and
## `R/worker.R` call them. The literals below are their values on this
## fixed synthetic input, printed to 17 significant digits. A change in
## either function shows up here as a number, not as a silent drift.
test_that(".lb_mcse_log_mean_exp reproduces the pinned values", {
  set.seed(4242L)
  ll <- as.numeric(stats::rnorm(2000, -2, 0.7))
  expect_equal(.lb_mcse_log_mean_exp(ll, 4L), 0.017251666442907713,
               tolerance = 1e-15)
  expect_equal(.lb_mcse_log_mean_exp(ll, 1L), 0.017689570967818563,
               tolerance = 1e-15)
  ## The chain count matters: it enters through the ESS of the log-likelihood.
  expect_false(isTRUE(all.equal(.lb_mcse_log_mean_exp(ll, 4L),
                                .lb_mcse_log_mean_exp(ll, 1L))))
  ## A chain count that does not divide S falls back to one chain.
  expect_equal(.lb_mcse_log_mean_exp(ll, 3L), .lb_mcse_log_mean_exp(ll, 1L),
               tolerance = 1e-15)
  expect_true(is.na(.lb_mcse_log_mean_exp(c(1, NA, 3), 1L)))
  expect_true(is.na(.lb_mcse_log_mean_exp(numeric(0), 1L)))
})

test_that(".lb_mcse_log_mean_exp does not change under a constant shift", {
  ## A fold of a large LOGO group can have an elpd far below -354, where
  ## exp() of the log-likelihood underflows.
  set.seed(1L)
  z <- stats::rnorm(4000, 0, 1.5)
  m0 <- .lb_mcse_log_mean_exp(z, 4L)
  for (s in c(-360, -372, -700, -2000, 700))
    expect_equal(.lb_mcse_log_mean_exp(z + s, 4L), m0, tolerance = 1e-10,
                 info = sprintf("shift %g", s))
})

test_that(".lb_dup_mcse_weighted_lme gives the uniform-weight value for equal weights", {
  ## The two weight cases of the shared loo Eq. 6 formula: `w = NULL`
  ## is the uniform case of `.lb_mcse_log_mean_exp()`, and a weight
  ## vector of S equal values is the same estimand through the
  ## importance-sampling arithmetic of `.lb_mcse_iwmm()`.
  set.seed(11L)
  ll <- as.numeric(stats::rnorm(1000, -2, 0.7))
  w <- rep(1 / length(ll), length(ll))
  expect_equal(.lb_dup_mcse_weighted_lme(ll, NULL, 4L),
               .lb_mcse_log_mean_exp(ll, 4L), tolerance = 1e-15)
  expect_equal(.lb_dup_mcse_weighted_lme(ll, w, 4L),
               .lb_mcse_log_mean_exp(ll, 4L), tolerance = 1e-12)
  ## A weighted call keeps the shift invariance of the uniform one.
  expect_equal(.lb_dup_mcse_weighted_lme(ll - 600, w, 4L),
               .lb_dup_mcse_weighted_lme(ll, w, 4L), tolerance = 1e-10)
  ## A degenerate input is NA and not a number: every log value -Inf,
  ## and weights that sum to zero.
  expect_true(is.na(.lb_dup_mcse_weighted_lme(rep(-Inf, 10L), NULL, 1L)))
  expect_true(is.na(.lb_dup_mcse_weighted_lme(ll, rep(0, length(ll)), 1L)))
})

test_that(".lb_ij_reff reproduces the pinned values", {
  set.seed(99L)
  x <- as.numeric(stats::rnorm(800))
  expect_equal(.lb_ij_reff(x, 4L), 0.83165341536488735, tolerance = 1e-15)
  expect_equal(.lb_ij_reff(x, 1L), 0.83165341536488735, tolerance = 1e-15)
  ## A chain count that does not divide the length is NA, not a guess.
  expect_true(is.na(.lb_ij_reff(x, 3L)))
  expect_true(is.na(.lb_ij_reff(x, NA_integer_)))
  expect_true(is.na(.lb_ij_reff(x, 0L)))
})

test_that("ij_total_mcse reproduces the pinned values with .lb_ij_reff", {
  ## `ij_total_mcse()` calls the shared helper for its ESS block. The
  ## literals are stored values on a fixed input.
  set.seed(7L)
  m <- matrix(stats::rnorm(1000 * 3, -2, 0.6), 1000, 3)
  lo <- suppressWarnings(loo::loo(m, r_eff = 1, save_psis = TRUE))
  expect_equal(ij_total_mcse(m, lo, 4L), 0.03909104340933757,
               tolerance = 1e-15)
  expect_equal(ij_total_mcse(m, lo, 1L), 0.03909104340933757,
               tolerance = 1e-15)
  ## The helper produces the correction that it applies. The literal is
  ## the stored value of a monotone series under four chains.
  expect_equal(.lb_ij_reff(seq_len(1000), 4L), 0.001183529490230221,
               tolerance = 1e-12)
})

# ── mm_gate_diagnostics ──────────────────────────────────────────────

test_that("k_F uses the exponentiated summand, not the log summand", {
  ## The recipe fits the GPD to `a = exp(log_w + log_lik - max)`.
  ## Passing the log-scale vector directly to `pareto_khat` fits a
  ## different quantity, and the log-weight path of `posterior` is a
  ## third one (it avoids the underflow of `exp`).  The three can differ
  ## by 0.06 on a heavy fold, so `k_F` must use this recipe.
  ll <- fixtures$ll
  ps <- suppressWarnings(loo::psis(-ll, r_eff = 1))
  lw <- as.matrix(stats::weights(ps, log = TRUE, normalize = TRUE))
  i <- 3L                                   # weights of a heavy-tail fold
  j <- 1L                                   # log-lik of a benign fold
  lwf <- lw[, i] + ll[, j]
  exp_recipe <- pareto_k(exp(lwf - max(lwf)))
  expect_true(is.finite(exp_recipe))
  new <- mm_gate_diagnostics(lw_before = NULL, lw_after = lw[, i],
                             log_lik = ll[, j])
  expect_equal(new$k_F, exp_recipe, tolerance = 1e-12)
  ## Passing the log-scale vector with the default flag fits the GPD to
  ## the log values.  That is a different quantity.
  expect_false(isTRUE(all.equal(pareto_k(lwf), exp_recipe,
                               tolerance = 1e-12)))
  ## The log-weight path of `posterior` is the same quantity while `exp`
  ## does not underflow, which is the case here.  It differs from the
  ## exp recipe when the summand spans more than ~745 nats, so it is
  ## not a replacement for `k_F`.
  expect_equal(pareto_k(lwf, are_log_weights = TRUE), exp_recipe,
               tolerance = 1e-12)
})

test_that("k_w is the weights-side Pareto-k of the post-MM log weights", {
  lw <- fixtures$lw_heavy
  ll_i <- fixtures$ll_long
  out <- mm_gate_diagnostics(lw_before = NULL, lw_after = lw, log_lik = ll_i)
  expect_equal(out$k_w, pareto_k(lw, are_log_weights = TRUE),
               tolerance = 1e-12)
  expect_true(is.na(out$k_F_iter0))
  ## the moment-matched weights have the lighter tail
  tame <- mm_gate_diagnostics(lw_before = lw, lw_after = fixtures$lw_mild,
                              log_lik = ll_i)
  expect_lt(tame$k_w, out$k_w)
})

test_that("mm_gate_diagnostics guards bad input", {
  out <- mm_gate_diagnostics(NULL, c(1, NA, 3), rnorm(3))
  expect_true(all(is.na(unlist(out))))
  out2 <- mm_gate_diagnostics(NULL, rnorm(100), rnorm(99))
  expect_false(is.na(out2$k_w))
  expect_true(is.na(out2$k_F))
})
