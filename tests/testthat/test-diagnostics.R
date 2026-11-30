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

test_that("the likelihood tail fits survive ties of exp(ll) at the bound 1", {
  ## A held-out Bernoulli observation with a large linear predictor:
  ## ll = -log1p(exp(-eta)) is above -1e-16 in about a fifth of the
  ## draws, so the whole right tail of exp(ll - max(ll)) is 1 in double
  ## precision.
  set.seed(20261129)
  eta <- stats::rnorm(4000L, 30, 8)
  ll <- -log1p(exp(-eta))
  lik <- exp(ll - max(ll))
  expect_gt(sum(lik == 1), 300L)
  expect_true(is.na(pareto_k(lik)))
  ## Near 0, exp(ll) - exp(l_u) equals ll - l_u to about 1e-16
  ## relative, so the fit on ll is the high-accuracy value of the fit
  ## on the likelihood.
  k <- .lb_pareto_k_lik(ll)
  expect_true(is.finite(k) && k < 0)
  expect_equal(k, pareto_k(ll), tolerance = 1e-8)
  ## A second bound from `exp()` of a log value in the tail is 1 in double
  ## precision here (`.lb_bound_dist()`), so the hybrid fields equal the
  ## physical ones.
  tg <- truncgpd_mcse(ll, p_max = 1, p_max_alt = exp(max(ll)))
  expect_equal(tg$k_truncgpd, k, tolerance = 1e-8)
  expect_true(is.finite(tg$mcse_truncgpd) && tg$mcse_truncgpd > 0)
  expect_identical(tg$mcse_truncgpd_hybrid, tg$mcse_truncgpd)
  ## The MCSE is near the plain MCSE of a light tail.
  expect_equal(tg$mcse_truncgpd, .lb_mcse_log_mean_exp(ll, 1L), tolerance = 0.05)
  ## Every draw tied: the MCSE of log mean exp(ll) is sd(ll) / sqrt(S),
  ## because exp(ll) = 1 + ll to about 1e-16 relative.
  eta_all <- stats::rnorm(4000L, 60, 3)
  ll_all <- -log1p(exp(-eta_all))
  expect_true(all(exp(ll_all - max(ll_all)) == 1))
  tg_all <- truncgpd_mcse(ll_all, p_max = 1)
  expect_equal(tg_all$mcse_truncgpd, stats::sd(ll_all) / sqrt(4000),
               tolerance = 0.1)
  ## Without ties, the fit is the fit on exp(ll - max(ll)).
  for (i in seq_len(fixtures$n_fold)) {
    x <- fixtures$ll[, i]
    expect_equal(.lb_pareto_k_lik(x), pareto_k(exp(x - max(x))),
                 tolerance = 1e-12, info = sprintf("fold %d", i))
  }
})

test_that(".lb_exceed_log gives exp(l - l_max) - exp(l_u - l_max) in each regime", {
  ## Near 0: the high-accuracy value of exp(-1e-18) - exp(-1e-17) is
  ## 9e-18 (the second-order terms are below 1e-34).
  expect_equal(.lb_exceed_log(-1e-18, -1e-17, 0), 9e-18, tolerance = 1e-14)
  ## Below the threshold the value is negative.
  expect_equal(.lb_exceed_log(-2e-17, -1e-17, 0), -1e-17, tolerance = 1e-14)
  ## Both sides of the switch at l - l_u = 1 agree with the plain value.
  for (d in c(1 - 1e-9, 1, 1 + 1e-9, 5)) {
    expect_equal(.lb_exceed_log(-3 + d, -3, 0), exp(-3 + d) - exp(-3),
                 tolerance = 1e-14, info = sprintf("d = %g", d))
  }
  expect_identical(.lb_exceed_log(Inf, -1, 0), Inf)
  expect_equal(.lb_exceed_log(-Inf, -1, 0), -exp(-1))
  ## exp(l_u - l_max) underflows to 0: the plain value.
  expect_equal(.lb_exceed_log(-700, -800, 0), exp(-700))
  ## The bound distance: Inf for p = Inf, the plain value for p <= 0.
  expect_identical(.lb_bound_dist(Inf, -1, 0), Inf)
  expect_equal(.lb_bound_dist(0, -1, 0), -exp(-1))
  ## exp(-l_max) (1 - exp(l_u)) = 1e-17 to about 1e-17 relative.
  expect_equal(.lb_bound_dist(1, -1e-17, -1e-20), 1e-17, tolerance = 1e-12)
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
  out2 <- truncgpd_mcse(fixtures$ll[, 1], p_max = 1)
  expect_true(is.na(out2$mcse_truncgpd_hybrid))
  expect_true(is.na(out2$tau_eff_hybrid))
  expect_false(is.na(out2$mcse_truncgpd))
})

test_that("truncgpd_mcse gives an all-NA row with fewer than five exceedances", {
  ## The GPD needs five positive exceedances over the threshold. A
  ## constant vector has none, and a vector with a spread of thousands
  ## of nat has fewer than five: `exp()` of the other draws is 0.
  expect_true(all(is.na(unlist(truncgpd_mcse(rep(0, 100))))))
  set.seed(99L)
  far <- 2800 * as.numeric(stats::rnorm(4000L))
  expect_true(all(is.na(unlist(truncgpd_mcse(far, p_max = Inf)))))
  ## A fit that raises is caught, and the row is the same all-NA row.
  testthat::local_mocked_bindings(
    gpdfit = function(...) stop("gpdfit failed"), .package = "loo")
  expect_true(all(is.na(unlist(truncgpd_mcse(fixtures$ll_long, p_max = 1)))))
})

test_that("truncgpd_mcse keeps its values at a moderate k", {
  ## STORED-VALUE TEST. The literals are the values of this fixed input,
  ## printed to 17 significant digits. The tail moments are computed on
  ## the log scale; at a `k` where every power of `tau_eff` is
  ## representable the result is the same number.
  set.seed(777L)
  ll <- as.numeric(stats::rnorm(2000L, -1.5, 1.0))
  ## The largest value of `ll` is 2.06, so the hard bound 1 is below the
  ## largest draw, and the largest draw replaces it.
  phys <- truncgpd_mcse(ll, p_max = 1)
  hyb <- truncgpd_mcse(ll, p_max = Inf, p_max_alt = 0.25, caps = "s_pow_k")
  expect_identical(phys$truncation_source, "largest draw (hard bound violated)")
  expect_equal(phys$k_truncgpd, 0.46038313660700997, tolerance = 1e-10)
  expect_equal(phys$mcse_truncgpd, 0.029248235626671729, tolerance = 1e-10)
  expect_equal(phys$bias_jensen_higher_truncgpd, -0.00042725631654161799,
               tolerance = 1e-10)
  ## The cap sets the hybrid value: `tau_M` for the main field, `S^k` for
  ## the `s_pow_k` rule.
  expect_equal(hyb$mcse_truncgpd_hybrid, 0.036482538258488212,
               tolerance = 1e-10)
  expect_equal(hyb$mcse_truncgpd_hybrid_s_pow_k, 0.036001388681549604,
               tolerance = 1e-10)
})

test_that("truncgpd_mcse with cap rules keeps the default fields", {
  set.seed(777L)
  ll <- as.numeric(stats::rnorm(2000L, -1.5, 1.0))
  for (args in list(list(p_max = 1), list(p_max = Inf, p_max_alt = 0.25),
                    list(p_max = Inf))) {
    base <- do.call(truncgpd_mcse, c(list(ll), args))
    all4 <- do.call(truncgpd_mcse, c(list(ll), args,
                                     list(caps = LB_TRUNCGPD_CAPS)))
    expect_length(base, 17L)
    expect_length(all4, 17L + 8L * 4L)
    expect_identical(all4[names(base)], base)
    ## The `q95` rule repeats the main fields, whose cap is `tau_M`; only
    ## the cap name in `truncation_source` differs.
    for (f in c("mcse_truncgpd", "bias_jensen_truncgpd", "tau_eff",
                "mcse_truncgpd_hybrid", "bias_jensen_truncgpd_hybrid",
                "tau_eff_hybrid"))
      expect_identical(all4[[paste0(f, "_q95")]], base[[f]], info = f)
    for (f in c("truncation_source", "truncation_source_hybrid"))
      expect_identical(all4[[paste0(f, "_q95")]], sub("^tau_M", "q95", base[[f]]),
                       info = f)
  }
  ## The all-NA row has the same names.
  expect_named(truncgpd_mcse(rnorm(20), caps = LB_TRUNCGPD_CAPS), names(all4))
  expect_error(truncgpd_mcse(ll, caps = "x95"), "unknown cap rule")
  expect_error(truncgpd_mcse(ll, caps = c("q95", "q95")), "distinct")
})

test_that("the q95 cap is the 0.95 quantile of the largest tail draw", {
  ## S = 4000 gives M = 189 and the q95 cap (1 - 0.95^(1/189))^(-k) =
  ## 3685^k: 61, 314 and 1621 at k = 0.5, 0.7 and 0.9.
  log_n <- truncgpd_cap_log_n("q95", 4000, 189L)
  expect_equal(exp(log_n), 3685.19, tolerance = 1e-5)
  expect_equal(round(exp(c(0.5, 0.7, 0.9) * log_n)), c(61, 314, 1621))
  expect_equal(round(exp(c(0.5, 0.7, 0.9) * truncgpd_cap_log_n("q90", 4000, 189L))),
               c(42, 190, 848))
  expect_equal(round(exp(c(0.5, 0.7, 0.9) * truncgpd_cap_log_n("q99", 4000, 189L))),
               c(137, 982, 7029))
  expect_identical(truncgpd_cap_log_n("s_pow_k", 4000, 189L), log(4000))
  ## With no physical bound the cap sets the truncation point.
  set.seed(3L)
  ll <- -0.7 * log(stats::runif(4000L))
  d <- truncgpd_mcse(ll, p_max = Inf, caps = "q95")
  expect_equal(d$tau_eff_q95, 3685.19^d$k_truncgpd, tolerance = 1e-5)
  expect_identical(d$truncation_source_q95, "q95 (no physical bound)")
  expect_equal(d$bias_jensen_truncgpd_q95, -d$mcse_truncgpd_q95^2 / 2,
               tolerance = 1e-12)
  ## The main fields use the same cap, `tau_M`.
  expect_equal(d$tau_eff, 3685.19^d$k_truncgpd, tolerance = 1e-5)
  expect_identical(d$truncation_source, "tau_M (no physical bound)")
  ## The `s_pow_k` rule caps at `S^k`.
  d_s <- truncgpd_mcse(ll, p_max = Inf, caps = "s_pow_k")
  expect_equal(d_s$tau_eff_s_pow_k, 4000^d_s$k_truncgpd, tolerance = 1e-12)
  expect_identical(d_s$truncation_source_s_pow_k, "S^k (no physical bound)")
})

test_that("a cap rule uses the same bounds as the main fields", {
  set.seed(3L)
  ll <- -0.7 * log(stats::runif(4000L))
  d0 <- truncgpd_mcse(ll, caps = "q90")
  k <- d0$k_truncgpd
  n90 <- exp(truncgpd_cap_log_n("q90", 4000, 189L))
  ## The bound on `exp(log_lik)` that gives the truncation point `tau`.
  p_at <- function(tau)
    d0$threshold_u + exp(max(ll)) * (tau - 1) * d0$sigma_truncgpd / k
  n95 <- exp(truncgpd_cap_log_n("q95", 4000, 189L))
  tau_mid <- sqrt(n90^k * n95^k)     # between the q90 and the q95 cap
  tau_low <- 0.5 * n90^k             # below both caps
  ## Physical bound `tau_mid`, hybrid bound `tau_low`.
  d <- truncgpd_mcse(ll, p_max = p_at(tau_mid), p_max_alt = p_at(tau_low),
                     caps = "q90")
  expect_identical(d$truncation_source, "physical (p_max informative)")
  expect_equal(d$tau_eff, tau_mid, tolerance = 1e-8)
  expect_identical(d$truncation_source_q90, "q90 (p_max too loose)")
  expect_equal(d$tau_eff_q90, n90^k, tolerance = 1e-8)
  expect_identical(d$truncation_source_hybrid_q90, "physical (p_max informative)")
  expect_equal(d$tau_eff_hybrid_q90, tau_low, tolerance = 1e-8)
  expect_equal(d$mcse_truncgpd_hybrid_q90, d$mcse_truncgpd_hybrid,
               tolerance = 1e-12)
  expect_gt(d$mcse_truncgpd, d$mcse_truncgpd_q90)
  ## No hybrid bound: the hybrid fields of the rule are NA.
  d2 <- truncgpd_mcse(ll, p_max = p_at(tau_mid), caps = "q90")
  expect_true(is.na(d2$mcse_truncgpd_hybrid_q90))
  expect_true(is.na(d2$truncation_source_hybrid_q90))
  expect_identical(d2$mcse_truncgpd_q90, d$mcse_truncgpd_q90)
  ## Rules that do not name one level in (0, 1) stop.
  for (bad in c("q5", "q00", "q900", "q", "q95x", paste0("q", strrep("9", 20L))))
    expect_error(truncgpd_mcse(ll, caps = bad), "unknown cap rule", info = bad)
})

test_that("a bound below the largest draw follows the hard, soft and hybrid rules", {
  set.seed(2L)
  ll <- -0.6 * log(stats::runif(4000L))
  p_draw <- exp(max(ll))
  at_max <- truncgpd_mcse(ll, p_max = p_draw, caps = "q90")
  expect_identical(at_max$truncation_source, "physical (p_max informative)")
  no_bound <- truncgpd_mcse(ll, caps = "q90")
  ## The bound at the largest draw truncates below the cap.
  expect_lt(at_max$mcse_truncgpd, no_bound$mcse_truncgpd)
  ## Below the largest draw: above the GPD threshold (0.05, 0.5, 1 nat
  ## below the largest draw) and below it (4 nat).
  for (off in c(0.05, 0.5, 1, 4)) {
    p <- exp(max(ll) - off)
    info <- sprintf("off = %g", off)
    ## Hard: the largest draw replaces the bound. These gaps are above
    ## the rounding tolerance, so the source says "violated".
    h <- truncgpd_mcse(ll, p_max = p, caps = "q90")
    expect_equal(h$mcse_truncgpd, at_max$mcse_truncgpd, tolerance = 1e-12,
                 info = info)
    expect_equal(h$tau_eff, at_max$tau_eff, tolerance = 1e-12, info = info)
    expect_identical(h$truncation_source, "largest draw (hard bound violated)",
                     info = info)
    expect_equal(h$mcse_truncgpd_q90, at_max$mcse_truncgpd_q90,
                 tolerance = 1e-12, info = info)
    src90 <- at_max$truncation_source_q90
    want90 <- if (identical(src90, "physical (p_max informative)"))
      "largest draw (hard bound violated)"
    else paste0(src90, "; hard bound violated")
    expect_identical(h$truncation_source_q90, want90, info = info)
    ## Soft: the bound is dropped, and the cap applies.
    s <- truncgpd_mcse(ll, p_max = p, p_max_soft = TRUE, caps = "q90")
    expect_equal(s$mcse_truncgpd, no_bound$mcse_truncgpd, tolerance = 1e-12,
                 info = info)
    expect_identical(s$truncation_source, "tau_M (soft bound below draw)",
                     info = info)
    expect_identical(s$truncation_source_q90, "q90 (soft bound below draw)",
                     info = info)
    ## Hybrid below the draw, physical bound above it: the hybrid branch
    ## uses the physical bound.
    a <- truncgpd_mcse(ll, p_max = 2 * p_draw, p_max_alt = p)
    ref <- truncgpd_mcse(ll, p_max = 2 * p_draw)
    expect_equal(a$mcse_truncgpd_hybrid, ref$mcse_truncgpd, tolerance = 1e-12,
                 info = info)
    expect_identical(a$truncation_source_hybrid,
                     paste0(ref$truncation_source, "; hybrid bound below draw"),
                     info = info)
    ## Both below the draw: the hybrid branch follows the physical rule.
    b <- truncgpd_mcse(ll, p_max = p, p_max_alt = p, p_max_soft = TRUE)
    expect_equal(b$mcse_truncgpd_hybrid, no_bound$mcse_truncgpd,
                 tolerance = 1e-12, info = info)
    expect_identical(b$truncation_source_hybrid,
                     "tau_M (soft bound below draw); hybrid bound below draw",
                     info = info)
  }
  ## A soft bound at the largest draw truncates the tail.
  expect_equal(truncgpd_mcse(ll, p_max = p_draw, p_max_soft = TRUE)$mcse_truncgpd,
               at_max$mcse_truncgpd, tolerance = 1e-12)
  ## A hard bound 1e-10 nat below the draw: rounding, not violated.
  r <- truncgpd_mcse(ll, p_max = exp(max(ll) - 1e-10))
  expect_identical(r$truncation_source, "largest draw (hard bound below draw)")
  expect_equal(r$mcse_truncgpd, at_max$mcse_truncgpd, tolerance = 1e-12)
  ## An outlying largest draw: the cap is below it and sets `tau_eff`,
  ## and the reason is appended to the cap source.
  ll_out <- c(ll[-1], max(ll) + 8)
  o <- truncgpd_mcse(ll_out, p_max = exp(max(ll)))
  expect_identical(truncgpd_mcse(ll_out, p_max = exp(max(ll_out)))$truncation_source,
                   "tau_M (p_max too loose)")
  expect_identical(o$truncation_source,
                   "tau_M (p_max too loose); hard bound violated")
  ## `.lb_bf_vector_stats()`: a soft bound below the draw is left out of
  ## the hybrid bound, so the full-data bound above the draw is used.
  st <- .lb_bf_vector_stats(ll, 1L, p_max = exp(max(ll) - 1),
                            p_max_full = 1.2 * p_draw, p_max_soft = TRUE)
  want <- truncgpd_mcse(ll, p_max_alt = 1.2 * p_draw)$mcse_truncgpd_hybrid
  ## The full-data bound sets `tau_eff`: the value is below the capped one.
  expect_lt(want, no_bound$mcse_truncgpd)
  expect_equal(st$mcse_truncgpd_hybrid_sdiv, want, tolerance = 1e-12)
  st_h <- .lb_bf_vector_stats(ll, 1L, p_max = exp(max(ll) - 1),
                              p_max_full = 2 * p_draw)
  expect_equal(st_h$mcse_truncgpd_hybrid_sdiv, at_max$mcse_truncgpd,
               tolerance = 1e-12)
  ## A bound that is not finite and positive is not replaced.
  for (p in c(0, -1, NA_real_, -Inf)) {
    d <- truncgpd_mcse(ll, p_max = p, p_max_alt = p)
    expect_false(grepl("below", d$truncation_source),
                 info = sprintf("p_max = %s", format(p)))
    expect_true(is.na(d$mcse_truncgpd_hybrid), info = sprintf("p = %s", format(p)))
  }
  expect_error(truncgpd_mcse(ll, p_max_soft = NA), "p_max_soft")
})

test_that("the gaussian bound of an adapter is marked soft", {
  p_g <- .lb_dup_fold_p_bound("gaussian", 1:2, y_at = function(i) 0,
                              sigma_min_at = function(i) 0.5)
  expect_true(isTRUE(attr(p_g, "p_max_soft")))
  p_b <- .lb_dup_fold_p_bound("bernoulli", 1:2, y_at = function(i) 1,
                              sigma_min_at = function(i) NULL)
  expect_null(attr(p_b, "p_max_soft"))
  ## No residual SD: no bound, and no mark.
  p_n <- .lb_dup_fold_p_bound("gaussian", 1L, y_at = function(i) 0,
                              sigma_min_at = function(i) NULL)
  expect_identical(p_n, Inf)
  ## `.lb_bf_bounds()` carries the mark as `p_max_soft`.
  ad <- list(p_bound = function(bundle, obs) p_g)
  bd <- .lb_bf_bounds(ad, NULL, NULL, 1:2, NULL, 1L, NULL, "test")
  expect_identical(bd$p_max_soft, TRUE)
  expect_equal(bd$p_max, as.numeric(p_g))
  ad$p_bound <- function(bundle, obs) p_b
  expect_identical(.lb_bf_bounds(ad, NULL, NULL, 1:2, NULL, 1L, NULL,
                                 "test")$p_max_soft, FALSE)
  ## The memo record of an integrated brute-force method keeps the mark.
  memo <- new.env()
  .lb_memo_draws_record(memo, "brute_int_an", 1L, stats::rnorm(5), 4L,
                        bd$p_max, 2, bd$p_max_soft)
  expect_identical(get("draws_brute_int_an_fold1", envir = memo)$p_max_soft,
                   TRUE)
})

test_that("psis_truncgpd_bias with cap rules keeps the default value", {
  set.seed(5L)
  ll <- 0.6 * log(stats::runif(4000L))
  base <- psis_truncgpd_bias(ll, n_chains = 4L)
  all4 <- psis_truncgpd_bias(ll, n_chains = 4L, caps = LB_TRUNCGPD_CAPS)
  expect_length(base, 1L)
  expect_named(all4, LB_TRUNCGPD_CAPS)
  expect_identical(all4[["q95"]], base)
  expect_true(all(is.finite(all4)))
  expect_identical(psis_truncgpd_bias(c(NA, ll), caps = "q95"),
                   c(q95 = NA_real_))
})

test_that("psis_truncgpd_bias(reff = \"lik\") gives the likelihood-ESS value", {
  ## The likelihood variant divides by `ESS_mean(exp(ll - max ll)) / S`
  ## by chains, clamped to [1e-3, 1]; computed here independently.
  set.seed(5L)
  ll <- -2 + 0.9 * as.numeric(stats::arima.sim(list(ar = 0.7), 4000L))
  lik <- exp(ll - max(ll))
  r_lik <- posterior::ess_mean(matrix(lik, ncol = 4L)) / length(ll)
  r_lik <- max(min(r_lik, 1), 1e-3)
  b <- truncgpd_mcse(-ll, p_max = Inf)$bias_jensen_truncgpd
  expect_equal(psis_truncgpd_bias(ll, 4L, reff = "lik"), -b / r_lik,
               tolerance = 1e-12)
  ## The default divides by the influence r_eff of the PSIS estimate.
  r_infl <- psis_elpd_fold(ll, n_chains = 4L)$r_eff
  expect_equal(psis_truncgpd_bias(ll, 4L), -b / r_infl, tolerance = 1e-12)
  ## Weights passed by the caller give the same value as the internal fit.
  lw <- as.numeric(stats::weights(suppressWarnings(loo::psis(-ll, r_eff = 1)),
                                  log = TRUE, normalize = TRUE))
  expect_equal(psis_truncgpd_bias(ll, 4L, log_weights = lw),
               psis_truncgpd_bias(ll, 4L), tolerance = 1e-14)
})

# ── PSIS per-fold MCSE ───────────────────────────────────────────────

## Two log-likelihood columns with a chain-major layout of 4 chains. In
## column 1 the first chain has a shifted mean, so the chain-aware ESS
## differs from the ESS of the whole series as one chain.
rg_psis_infl_case <- function() {
  set.seed(21L)
  S <- 4000L
  ll1 <- -1 + 0.8 * as.numeric(stats::arima.sim(list(ar = 0.6), S))
  ll1[seq_len(S / 4L)] <- ll1[seq_len(S / 4L)] + 0.5
  ll <- cbind(ll1, stats::rnorm(S, -3, 1.6))
  infl <- lapply(1:2, function(i) {
    ## Independent computation from a separate PSIS fit.
    lw <- as.numeric(stats::weights(suppressWarnings(loo::psis(-ll[, i], r_eff = 1)),
                                    log = TRUE, normalize = TRUE))
    w <- exp(lw)
    elpd <- matrixStats::logSumExp(lw + ll[, i])
    w * (exp(ll[, i] - elpd) - 1)
  })
  list(S = S, n_chains = 4L, ll = ll, infl = infl)
}

rg_clip <- function(e) if (is.finite(e) && e > 0) max(min(e, 1), 1e-3) else 1

test_that("psis_elpd_fold mcse is sqrt(sum L^2 / r_eff) with the chain-aware ESS", {
  ## The expected r_eff is `ess_basic()` of the influence series as an
  ## iterations x chains matrix.
  cs <- rg_psis_infl_case()
  S <- cs$S
  ll <- cs$ll
  d <- psis_elpd_fold(ll, n_chains = cs$n_chains)
  for (i in 1:2) {
    infl <- cs$infl[[i]]
    r <- rg_clip(posterior::ess_basic(matrix(infl, ncol = cs$n_chains)) / S)
    expect_equal(d$mcse[i], sqrt(sum(infl^2) / r), tolerance = 1e-10,
                 info = sprintf("fold %d", i))
    expect_equal(d$r_eff[i], r, tolerance = 1e-10, info = sprintf("fold %d", i))
  }
  ## The chain layout has an effect: on column 1 (shifted first chain)
  ## the one-chain ESS of the same series differs by more than 1 %.
  r1 <- posterior::ess_basic(cs$infl[[1L]]) / S
  expect_gt(abs(r1 - d$r_eff[1L]) / d$r_eff[1L], 0.01)
  ## The loo variant is loo's r_eff = 1 plug-in, corrected with the
  ## likelihood r_eff.
  expect_equal(d$mcse_loopkg,
               reff_correct_mcse(d$mcse_reff1, reff_per_obs(ll, 4L)),
               tolerance = 1e-14)
  expect_equal(d$r_eff_lik, reff_per_obs(ll, 4L), tolerance = 1e-14)
})

test_that("ij_total_mcse of one fold equals the fold mcse at r_eff = 1", {
  ## A chain count that does not divide S: `ij_total_mcse()` uses
  ## r_eff = 1, and the fold MCSE uses the one-chain ESS. A negatively
  ## autocorrelated series has an ESS above S, so the fold r_eff is
  ## clipped to 1 and the two agree.
  set.seed(22L)
  ll <- matrix(-2 + 1.2 * as.numeric(stats::arima.sim(list(ar = -0.5), 4001L)),
               ncol = 1L)
  d <- psis_elpd_fold(ll, n_chains = 4L)
  expect_equal(d$r_eff, 1)
  expect_equal(ij_total_mcse(ll, d$psis_loo, n_chains = 4L), d$mcse,
               tolerance = 1e-10)
  ## The non-dividing chain count is the one-chain value, not r_eff = 1.
  x <- -2 + as.numeric(stats::arima.sim(list(ar = 0.7), 4001L))
  expect_identical(.lb_infl_mcse(x, n_chains = 4L),
                   .lb_infl_mcse(x, n_chains = 1L))
  expect_lt(.lb_infl_mcse(x, n_chains = 4L)$r_eff, 1)
  ## With an r_eff inside (1e-3, 1) the clip has no effect, and the two
  ## also agree.
  ll2 <- matrix(-2 + as.numeric(stats::arima.sim(list(ar = 0.7), 4000L)),
                ncol = 1L)
  d2 <- psis_elpd_fold(ll2, n_chains = 4L)
  expect_lt(d2$r_eff, 1)
  expect_equal(ij_total_mcse(ll2, d2$psis_loo, n_chains = 4L), d2$mcse,
               tolerance = 1e-10)
})

test_that("truncgpd_mcse is finite at a large k with no physical bound", {
  ## With `p_max = Inf` the truncation point is the finite-sample cap
  ## `tau_eff = tau_M = n^k`, `n = 1 / (1 - 0.95^(1/M))` (3685 at
  ## `S = 4000`). Above about `k = 43`, `n^(2k)` is above the largest
  ## double, and above about `k = 86.4` so is `n^k`.
  ## `mcse_log` is a ratio of one degree in the summand, so it stays
  ## moderate and must be finite.
  set.seed(99L)
  z <- as.numeric(stats::rnorm(4000L))
  out <- lapply(c(207, 345), function(s) truncgpd_mcse(s * z, p_max = Inf))
  ks <- vapply(out, function(d) as.numeric(d$k_truncgpd), numeric(1))
  expect_gt(ks[[1L]], 60)
  expect_gt(ks[[2L]], 100)
  for (d in out) {
    expect_true(is.finite(d$mcse_truncgpd))
    expect_true(is.finite(d$bias_jensen_truncgpd))
    expect_equal(d$bias_jensen_truncgpd, -d$mcse_truncgpd^2 / 2,
                 tolerance = 1e-12)
    ## The third and fourth moments take the same scale, so the
    ## higher-order fields are finite too.
    expect_true(is.finite(d$bias_jensen_higher_truncgpd))
    expect_true(is.finite(d$skew_corr_truncgpd))
    expect_true(is.finite(d$kurt_corr_truncgpd))
  }
  ## `tau_eff = n^k` is above the largest double at `k = 103` and is
  ## reported as `Inf`; no field is derived from it.
  expect_true(is.finite(out[[1L]]$tau_eff))
  expect_identical(out[[2L]]$tau_eff, Inf)
  ## The value follows the closed form of the cap. For `k > 1` and
  ## `tau_eff = n^k` the truncated tail has
  ## `var / mean^2 = (k-1)^2 n (1 - 1/n) / (2k-1) - 1` up to a term of
  ## order `n^(1-k)`, and the tail-dominated total gives
  ## `mcse_log = sqrt((ratio + 1 - p) / (p S))` with `p = M / S`.
  cap_mcse <- function(k, S = 4000) {
    m <- max(as.integer(min(floor(0.2 * S), floor(3 * sqrt(S)))), 5L)
    p <- m / S
    n <- 1 / (1 - 0.95^(1 / m))
    ratio <- (k - 1)^2 * n * (1 - 1 / n) / (2 * k - 1) - 1
    sqrt((ratio + 1 - p) / (p * S))
  }
  for (i in seq_along(out))
    expect_equal(out[[i]]$mcse_truncgpd, cap_mcse(ks[[i]]), tolerance = 1e-3,
                 info = sprintf("k = %g", ks[[i]]))
  ## The same form holds where both the plain and the log-scale moments
  ## are representable, and the values increase with k.
  mod <- truncgpd_mcse(140 * z, p_max = Inf)
  expect_gt(mod$k_truncgpd, 40)
  expect_equal(mod$mcse_truncgpd, cap_mcse(mod$k_truncgpd), tolerance = 1e-3)
  expect_lt(mod$mcse_truncgpd, out[[1L]]$mcse_truncgpd)
  expect_lt(out[[1L]]$mcse_truncgpd, out[[2L]]$mcse_truncgpd)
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
  ## The log-normal variant (loo Eq. 6).
  expect_equal(.lb_mcse_log_mean_exp(ll, 4L, form = "lognormal"),
               0.017251666442907713, tolerance = 1e-15)
  expect_equal(.lb_mcse_log_mean_exp(ll, 1L, form = "lognormal"),
               0.017689570967818563, tolerance = 1e-15)
  ## The chain count matters: it enters through the ESS of the log-likelihood.
  expect_false(isTRUE(all.equal(.lb_mcse_log_mean_exp(ll, 4L, form = "lognormal"),
                                .lb_mcse_log_mean_exp(ll, 1L, form = "lognormal"))))
  ## The default delta form. On these independent draws the influence
  ## r_eff is above 1 and is clipped to 1.
  expect_equal(.lb_mcse_log_mean_exp(ll, 4L), 0.017821490584492464,
               tolerance = 1e-15)
  g <- exp(ll - max(ll))
  expect_equal(.lb_mcse_log_mean_exp(ll, 4L),
               sqrt(sum((g - mean(g))^2) / (length(g) * mean(g))^2),
               tolerance = 1e-12)
  ## A chain count that does not divide S falls back to one chain.
  for (form in c("delta", "lognormal"))
    expect_equal(.lb_mcse_log_mean_exp(ll, 3L, form = form),
                 .lb_mcse_log_mean_exp(ll, 1L, form = form),
                 tolerance = 1e-15, info = form)
  expect_true(is.na(.lb_mcse_log_mean_exp(c(1, NA, 3), 1L)))
  expect_true(is.na(.lb_mcse_log_mean_exp(numeric(0), 1L)))
})

test_that("the delta form of .lb_mcse_log_mean_exp uses the influence r_eff", {
  ## An autocorrelated series has r_eff < 1, so the delta form is the
  ## r_eff = 1 value divided by sqrt(r_eff) of the influence series.
  set.seed(4243L)
  ll <- -2 + 0.7 * as.numeric(stats::arima.sim(list(ar = 0.8), 2000))
  g <- exp(ll - max(ll))
  infl <- (g / mean(g) - 1) / length(g)
  r <- .lb_ij_reff(infl, 4L)
  expect_lt(r, 1)
  expect_equal(.lb_mcse_log_mean_exp(ll, 4L), sqrt(sum(infl^2) / r),
               tolerance = 1e-12)
  expect_equal(.lb_mcse_log_mean_exp(ll, 4L), 0.096713530390437313,
               tolerance = 1e-12)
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
               .lb_mcse_log_mean_exp(ll, 4L, form = "lognormal"),
               tolerance = 1e-15)
  expect_equal(.lb_dup_mcse_weighted_lme(ll, w, 4L),
               .lb_mcse_log_mean_exp(ll, 4L, form = "lognormal"),
               tolerance = 1e-12)
  ## The same two weight cases agree for the delta form.
  expect_equal(.lb_infl_mcse(ll, w, 4L)$mcse,
               .lb_mcse_log_mean_exp(ll, 4L), tolerance = 1e-12)
  expect_true(is.na(.lb_infl_mcse(ll, rep(0, length(ll)), 1L)$mcse))
  expect_true(is.na(.lb_infl_mcse(rep(-Inf, 10L), NULL, 1L)$mcse))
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
  ## The chain count enters the ESS: four chains and one chain differ.
  expect_equal(.lb_ij_reff(x, 4L), 0.84553748017907338, tolerance = 1e-15)
  expect_equal(.lb_ij_reff(x, 1L), 0.83165341536488735, tolerance = 1e-15)
  expect_equal(.lb_ij_reff(x, 4L),
               posterior::ess_basic(matrix(x, ncol = 4L)) / length(x),
               tolerance = 1e-15)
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
  expect_equal(ij_total_mcse(m, lo, 4L), 0.038673798420995192,
               tolerance = 1e-15)
  expect_equal(ij_total_mcse(m, lo, 1L), 0.03909104340933757,
               tolerance = 1e-15)
  ## The helper produces the correction that it applies. The literals are
  ## the stored values of a monotone series under four chains and one
  ## chain.
  expect_equal(.lb_ij_reff(seq_len(1000), 4L), 0.004226315053841921,
               tolerance = 1e-12)
  expect_equal(.lb_ij_reff(seq_len(1000), 1L), 0.001183529490230221,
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

test_that(".lb_infl_mcse with split sums the variance over the two halves", {
  ## Two halves with different distributions, as after the split step of
  ## moment matching. Each half has independent draws.
  set.seed(11)
  S <- 4000L
  lw <- c(stats::rnorm(S / 2, 0, 0.3), stats::rnorm(S / 2, 0.5, 0.3))
  ll <- c(stats::rnorm(S / 2, -1, 0.5), stats::rnorm(S / 2, -2, 0.5))
  w <- exp(lw - max(lw))
  w <- w / sum(w)
  g <- exp(ll - max(ll))
  L <- w * (g / sum(w * g) - 1)
  rel <- function(x, n_ch) {
    e <- posterior::ess_basic(matrix(x, ncol = n_ch)) / length(x)
    max(min(e, 1), 1e-3)
  }
  half <- seq_len(S / 2)
  var_split <- function(n_ch)
    sum((L[half] - mean(L[half]))^2) / rel(L[half], n_ch) +
      sum((L[-half] - mean(L[-half]))^2) / rel(L[-half], n_ch)
  ## Four chains: each half has two chains.
  out <- .lb_infl_mcse(ll, n_chains = 4L, log_w = lw, split = TRUE)
  v4 <- var_split(2L)
  expect_equal(out$mcse, sqrt(v4), tolerance = 1e-12)
  expect_equal(out$c2, sum(L^2), tolerance = 1e-12)
  expect_equal(out$r_eff, max(min(sum(L^2) / v4, 1), 1e-3), tolerance = 1e-12)
  ## Without split, the by-chain ESS counts the difference of the half
  ## means as between-chain variance and gives a relESS near the clip.
  plain <- .lb_infl_mcse(ll, n_chains = 4L, log_w = lw)
  expect_lt(plain$r_eff, 0.01)
  expect_lt(out$mcse, plain$mcse / 10)
  ## An odd chain count puts the half boundary inside a chain: each half
  ## counts as one chain.
  expect_equal(.lb_infl_mcse(ll, n_chains = 5L, log_w = lw, split = TRUE)$mcse,
               sqrt(var_split(1L)), tolerance = 1e-12)
  ## The relESS of the truncGPD paths is the same clipped value.
  expect_equal(.lb_truncgpd_rel_ess(ll, 4L, log_w = lw, split = TRUE),
               out$r_eff, tolerance = 1e-12)
  ## An odd draw count splits at floor(S/2), as loo and iwmm do; each
  ## half counts as one chain.
  infl_of <- function(ll, lw) {
    w <- exp(lw - max(lw))
    w <- w / sum(w)
    g <- exp(ll - max(ll))
    w * (g / sum(w * g) - 1)
  }
  var_of <- function(L, h, n_ch)
    sum((L[h] - mean(L[h]))^2) / rel(L[h], n_ch) +
      sum((L[-h] - mean(L[-h]))^2) / rel(L[-h], n_ch)
  Lo <- infl_of(ll[-1L], lw[-1L])
  expect_equal(.lb_infl_mcse(ll[-1L], n_chains = 1L, log_w = lw[-1L],
                             split = TRUE)$mcse,
               sqrt(var_of(Lo, seq_len((S - 1L) %/% 2L), 1L)),
               tolerance = 1e-12)
  ## A zero weight gives zero influence; the draw stays in its half.
  lw0 <- lw
  lw0[c(1L, S)] <- -Inf
  L0 <- infl_of(ll, lw0)
  expect_identical(L0[c(1L, S)], c(0, 0))
  expect_equal(.lb_infl_mcse(ll, n_chains = 4L, log_w = lw0, split = TRUE)$mcse,
               sqrt(var_of(L0, half, 2L)), tolerance = 1e-12)
})
