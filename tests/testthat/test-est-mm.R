## test-est-mm.R --- `psis_mm`.
##
## The moment-matching path needs a CmdStanMCMC object (unconstrained
## draws, `log_prob()`, `constrain_variables()`), so it cannot run
## locally. This file therefore covers four things:
##   1. the no-MM path end to end on a synthetic bundle (`fit = NULL`),
##      where the contract is "report PSIS, applied = FALSE";
##   2. the refusal: a fold that needs MM must fail with a message that
##      names the missing fit object, and must not return PSIS silently;
##   3. the pure pieces: threshold arithmetic, the truncGPD fallback of
##      k_F, the Stan name flattener;
##   4. the loo call itself (`.lb_mm_run_loo()`) on a closure-based
##      normal model without Stan: `k_F` pairs the post-MM weights with
##      the log-likelihood at the same draws.

# ── Fixtures ───────────────────────────────────────────────────────────

## Well-behaved: 2-parameter normal model, every k_psis well below 0.7.
lb_fixture <- function(S = 2000L, N = 20L, seed = 20260920L) {
  set.seed(seed)
  y <- stats::rnorm(N, 0, 1)
  mu <- stats::rnorm(S, mean(y), 1 / sqrt(N))
  sigma <- exp(stats::rnorm(S, 0, 0.1))
  ll <- matrix(0, S, N)
  for (i in seq_len(N))
    ll[, i] <- stats::dnorm(y[i], mu, sigma, log = TRUE)
  list(y = y, ll = ll, S = S, N = N, bundle = lb_bundle_of(ll, mu, sigma))
}

## Difficult: a wide posterior and one outlier observation, so the last
## fold has k_psis far above the 0.7 threshold and MM must run.
lb_fixture_hard <- function(S = 2000L, N = 20L, seed = 4242L) {
  set.seed(seed)
  y <- c(stats::rnorm(N - 1L, 0, 1), 6)
  mu <- stats::rnorm(S, 0, 0.2)
  sigma <- exp(stats::rnorm(S, 0, 0.35))
  ll <- matrix(0, S, N)
  for (i in seq_len(N))
    ll[, i] <- stats::dnorm(y[i], mu, sigma, log = TRUE)
  list(y = y, ll = ll, S = S, N = N, bundle = lb_bundle_of(ll, mu, sigma))
}

lb_bundle_of <- function(ll, mu, sigma) {
  draws <- posterior::as_draws_matrix(cbind(mu = mu, sigma = sigma))
  fit_bundle(fit = NULL, model = NULL, standata = list(N = ncol(ll)),
             draws = draws, log_lik = ll,
             diag = list(init_kind = "random", n_divergent = 0,
                         n_max_treedepth = 0, min_ebfmi = 1.2),
             meta = list(cell = "sleep", rep_id = 1L, target = "full",
                         S = nrow(ll), seed = 1L))
}

lb_adapter <- function(y) adapter_base(list(
  load_data = function(spec) list(data = data.frame(y = y))))

lb_sampling <- list(chains = 4L)

lb_k_psis <- function(ll, i) {
  l <- suppressWarnings(loo::loo(ll, r_eff = 1))
  as.numeric(l$diagnostics$pareto_k[i])
}

# ── The no-MM path ─────────────────────────────────────────────────────

test_that("est_psis_mm returns the registry columns and reports PSIS when MM does not fire", {
  f <- lb_fixture()
  expect_lt(lb_k_psis(f$ll, 1L), 0.7)                 # fixture assumption
  ad <- lb_adapter(f$y)
  spec <- resolve_model("sleep")
  memo <- memo_new()
  out <- est_psis_mm(ad, spec, f$bundle, 1L, list(), 1L, lb_sampling, memo)
  expect_identical(names(out), method_columns("psis_mm"))
  expect_false(out$mm_psis_mm_applied)
  expect_true(is.na(out$k_w_psis_mm))
  expect_true(is.na(out$k_F_psis_mm))
  expect_true(is.na(out$bias_jensen_truncgpd_psis_mm))
  ## The reported estimate and diagnostic are plain PSIS.
  psis <- est_psis(ad, spec, f$bundle, 1L, list(), 1L, lb_sampling, memo)
  expect_equal(out$elpd_psis_mm, psis$elpd_psis, tolerance = 1e-10)
  expect_equal(out$mcse_psis_mm, psis$mcse_psis, tolerance = 1e-10)
  expect_equal(out$mcse_psis_mm_loopkg, psis$mcse_psis_loopkg, tolerance = 1e-10)
  expect_equal(out$k_psis_mm, psis$k_psis, tolerance = 1e-10)
})

test_that("a second psis_mm call on the fold reuses the memoized run", {
  f <- lb_fixture()
  ad <- lb_adapter(f$y)
  spec <- resolve_model("sleep")
  memo <- memo_new()
  a <- est_psis_mm(ad, spec, f$bundle, 3L, list(), 1L, lb_sampling, memo)
  b <- est_psis_mm(ad, spec, f$bundle, 3L, list(), 1L, lb_sampling, memo)
  expect_length(grep("^psis_mm_fold", ls(memo)), 1L)
  expect_identical(a$elpd_psis_mm, b$elpd_psis_mm)
})

# ── The refusal ────────────────────────────────────────────────────────

test_that("a fold that needs MM fails loudly when the bundle has no fit", {
  f <- lb_fixture_hard()
  expect_gt(lb_k_psis(f$ll, f$N), 0.7)                # fixture assumption
  ad <- lb_adapter(f$y)
  spec <- resolve_model("sleep")
  expect_error(est_psis_mm(ad, spec, f$bundle, f$N, list(), 1L, lb_sampling,
                           memo_new()),
               "fit is NULL")
})

test_that("raising the gate above the fold's k turns the same fold into a no-op", {
  ## Same fold as above; `config$k_threshold` is the only difference, so
  ## this checks that the threshold, not the data, decides whether MM
  ## runs.
  f <- lb_fixture_hard()
  out <- est_psis_mm(lb_adapter(f$y), resolve_model("sleep"), f$bundle, f$N,
                     list(k_threshold = 100), 1L, lb_sampling, memo_new())
  expect_false(out$mm_psis_mm_applied)
  expect_true(is.finite(out$elpd_psis_mm))
})

# ── Threshold arithmetic ───────────────────────────────────────────────

test_that("the MM firing rule is loo's rule: k_psis > k_threshold", {
  expect_true(.lb_mm_fired(0.71, 0.7))
  expect_false(.lb_mm_fired(0.7, 0.7))               # strict, as in loo
  expect_false(.lb_mm_fired(0.2, 0.7))
  expect_false(.lb_mm_fired(NA_real_, 0.7))
  expect_false(.lb_mm_fired(Inf, 0.7))
})

test_that("k_max is the NA-tolerant max of k_w and k_F", {
  expect_equal(.lb_mm_kmax(0.3, 1.2), 1.2)
  expect_equal(.lb_mm_kmax(1.2, 0.3), 1.2)
  expect_equal(.lb_mm_kmax(0.4, NA_real_), 0.4)
  expect_true(is.na(.lb_mm_kmax(NA_real_, NA_real_)))
})

test_that("the reported k is the diagnostic of the estimator that was used", {
  fired <- list(status = "fired", k_w = 0.3, k_F = 1.2,
                base = list(k = 2.5))
  expect_equal(.lb_mm_reported_k(fired), 1.2)
  for (st in c("not_fired", "failed")) {
    r <- list(status = st, k_w = NA_real_, k_F = NA_real_,
              base = list(k = 0.42))
    expect_equal(.lb_mm_reported_k(r), 0.42, info = st)
  }
})

test_that("the MM config defaults are k 0.7 and 30 iterations", {
  expect_equal(LB_MM_DEFAULTS$k_threshold, 0.7)      # MM trigger
  expect_equal(LB_MM_DEFAULTS$max_iters, 30L)
  expect_true(LB_MM_DEFAULTS$split)
  expect_true(LB_MM_DEFAULTS$cov)
  expect_equal(.lb_mm_config(list(max_iters = 5L))$max_iters, 5L)
  expect_equal(.lb_mm_config(list(max_iters = 5L))$k_threshold, 0.7)
  expect_null(LB_MM_DEFAULTS$loo_kf)
  expect_equal(.lb_mm_config(NULL)$k_threshold, 0.7)
})

# ── k_F and the post-MM weights ────────────────────────────────────────

test_that("the post-MM weights are the smoothed, normalised PSIS weights", {
  f <- lb_fixture()
  p <- psis_elpd_fold(f$ll[, 1L], n_chains = 4L)
  lw <- .lb_mm_log_weights(p$psis_loo, 1L)
  expect_length(lw, f$S)
  expect_equal(matrixStats::logSumExp(lw), 0, tolerance = 1e-8)
  expect_null(.lb_mm_log_weights(list(), 1L))
  expect_null(.lb_mm_log_weights(p$psis_loo, 2L))    # no such fold
})

test_that("k_F is self-healed with the truncGPD estimate", {
  ## `posterior::pareto_khat()` returns NA on the near-constant `w * lik`
  ## of a PSIS-LOO-regime fold (22 % to 83 % of the folds where MM runs).
  ## The post-MM check must therefore return the truncGPD k.
  f <- lb_fixture()
  p <- psis_elpd_fold(f$ll[, 1L], n_chains = 4L)
  lw <- .lb_mm_log_weights(p$psis_loo, 1L)
  raw <- mm_gate_diagnostics(NULL, lw, f$ll[, 1L])$k_F
  expect_true(is.na(raw))
  healed <- .lb_mm_gate(lw, f$ll[, 1L], 4L)$k_F
  expect_true(is.finite(healed))
  expect_equal(healed, truncgpd_mcse(lw + f$ll[, 1L], p_max = Inf)$k_truncgpd,
               tolerance = 1e-12)
})

test_that("the gate is NA, never an error, on a missing or mis-sized weight vector", {
  f <- lb_fixture()
  expect_true(is.na(.lb_mm_gate(NULL, f$ll[, 1L], 4L)$k_F))
  expect_true(is.na(.lb_mm_gate(rep(-1, 10L), f$ll[, 1L], 4L)$k_F))
})

# ── k_F pairs the post-MM weights with the post-MM log-likelihood ──────

test_that("the log-lik selection matches loo's elpd identity or returns NULL", {
  set.seed(11)
  S <- 100L
  lw <- stats::rnorm(S)
  lw <- lw - matrixStats::logSumExp(lw)
  ll_a <- stats::rnorm(S, -2)
  ll_b <- stats::rnorm(S, -3)
  elpd_b <- matrixStats::logSumExp(lw + ll_b)
  expect_identical(.lb_mm_select_loglik(list(ll_a, ll_b), lw, elpd_b), ll_b)
  expect_identical(.lb_mm_select_loglik(list(ll_b, ll_a), lw, elpd_b), ll_b)
  ## The original-draws candidate matches when no MM step was accepted.
  elpd_a <- matrixStats::logSumExp(lw + ll_a)
  expect_identical(.lb_mm_select_loglik(list(ll_a, ll_b), lw, elpd_a), ll_a)
  ## No match, wrong length, missing weights, non-finite elpd: NULL.
  expect_null(.lb_mm_select_loglik(list(ll_a, ll_b), lw, elpd_b + 1e-6))
  expect_null(.lb_mm_select_loglik(list(ll_b[-1L]), lw, elpd_b))
  expect_null(.lb_mm_select_loglik(list(ll_b), NULL, elpd_b))
  expect_null(.lb_mm_select_loglik(list(ll_b), lw, NA_real_))
})

## Normal mean model, sigma = 1, flat prior, exact posterior draws. The
## last observation is an outlier, so its fold has k_psis > 0.7 and MM
## runs. The test closure records the last unconstrained draws that loo
## evaluates: with `split = TRUE` these are the split draws.
lb_mm_toy <- function(seed, n, outlier, S = 4000L, cfg = .lb_mm_config(list())) {
  set.seed(seed)
  y <- c(stats::rnorm(n - 1L), outlier)
  mu <- stats::rnorm(S, mean(y), 1 / sqrt(n))
  ll_orig <- stats::dnorm(y[n], mu, 1, log = TRUE)
  p <- psis_elpd_fold(ll_orig, n_chains = 1L)
  last <- NULL
  run <- suppressWarnings(.lb_mm_run_loo(
    x = NULL, psis_loo = p$psis_loo, upars = cbind(mu = mu),
    ll_fold = ll_orig,
    log_prob_fun = function(u) stats::dnorm(u[, 1L], mean(y), 1 / sqrt(n),
                                            log = TRUE),
    ll_upars_fun = function(u) {
      last <<- u
      stats::dnorm(y[n], u[, 1L], 1, log = TRUE)
    },
    cfg = cfg, n_chains = 1L))
  list(p = p, run = run, mu = mu, ll_orig = ll_orig,
       ll_split = stats::dnorm(y[n], last[, 1L], 1, log = TRUE),
       upars_split = last[, 1L])
}

test_that("the loo MM copy equals loo with tail_reff = 'ess' and differs with 'one'", {
  ## MCMC-like draws (AR(1), 4 chains) so that r_eff_i < 1 and the two
  ## tail rules differ.
  set.seed(77)
  n <- 8L
  y <- c(stats::rnorm(n - 1L), 6)
  S <- 4000L
  ar <- function(m) as.numeric(stats::filter(stats::rnorm(m), 0.8, method = "recursive"))
  z <- unlist(lapply(1:4, function(ch) ar(S / 4)))
  z <- (z - mean(z)) / stats::sd(z)
  upars <- matrix(mean(y) + z / sqrt(n), ncol = 1L, dimnames = list(NULL, "mu"))
  ll_of <- function(u, i) stats::dnorm(y[i], u[, 1], 1, log = TRUE)
  lp_of <- function(u) vapply(u[, 1], function(m) sum(stats::dnorm(y, m, 1, log = TRUE)) +
                                stats::dnorm(m, 0, 10, log = TRUE), numeric(1))
  llm <- vapply(seq_len(n), function(i) ll_of(upars, i), numeric(S))
  lo <- suppressWarnings(loo::loo(llm, r_eff = 1, save_psis = TRUE))
  args <- list(x = NULL, loo = lo, post_draws = function(x, ...) upars,
               log_lik_i = function(x, i, ...) ll_of(upars, i),
               unconstrain_pars = function(x, pars, ...) pars,
               log_prob_upars = function(x, upars, ...) lp_of(upars),
               log_lik_i_upars = function(x, upars, i, ...) ll_of(upars, i),
               max_iters = 30L, k_threshold = 0.5, split = TRUE, cov = TRUE)
  ref <- suppressWarnings(do.call(loo::loo_moment_match.default, c(args, cores = 1L)))
  ess <- suppressWarnings(do.call(.lb_loo_moment_match, c(args, tail_reff = "ess")))
  one <- suppressWarnings(do.call(.lb_loo_moment_match, c(args, tail_reff = "one")))
  expect_identical(ess$pointwise, ref$pointwise)
  expect_identical(ess$diagnostics$pareto_k, ref$diagnostics$pareto_k)
  expect_identical(ess$psis_object$log_weights, ref$psis_object$log_weights)
  expect_true(n %in% which(lo$diagnostics$pareto_k > 0.5))
  ## MM accepted at least one transformation on the outlier fold.
  expect_lt(ref$diagnostics$pareto_k[n], lo$diagnostics$pareto_k[n])
  ## The other branches of the transformation loop: no covariance step,
  ## no split, the iteration limit, and a log density that fails on its
  ## second call (the try-error branch).
  fail_second <- function() {
    calls <- 0L
    function(x, upars, ...) {
      calls <<- calls + 1L
      if (calls == 2L) stop("log density failed")
      lp_of(upars)
    }
  }
  variants <- list(cov = list(cov = FALSE), split = list(split = FALSE),
                   iters = list(max_iters = 1L), fail = NULL)
  for (v in names(variants)) {
    a <- utils::modifyList(args, variants[[v]] %||% list())
    a_ref <- a
    a_cp <- a
    if (v == "fail") {
      a_ref$log_prob_upars <- fail_second()
      a_cp$log_prob_upars <- fail_second()
    }
    r <- suppressWarnings(do.call(loo::loo_moment_match.default, c(a_ref, cores = 1L)))
    e <- suppressWarnings(do.call(.lb_loo_moment_match, c(a_cp, tail_reff = "ess")))
    expect_identical(e$pointwise, r$pointwise, info = v)
    expect_identical(e$diagnostics$pareto_k, r$diagnostics$pareto_k, info = v)
  }
  expect_false(isTRUE(all.equal(one$pointwise[n, "elpd_loo"], ref$pointwise[n, "elpd_loo"],
                                tolerance = 1e-12)))
  expect_error(.lb_loo_moment_match(NULL, lo, args$post_draws, args$log_lik_i,
                                    args$unconstrain_pars, args$log_prob_upars,
                                    args$log_lik_i_upars, tail_reff = "x"),
               "not known")
})

test_that("the MM copy equals loo on two parameters with the covariance step", {
  ## Two parameters, so `shift_and_cov()` is a candidate transform
  ## (S >= 10 * npars), and AR(1) draws, so r_eff_i < 1.
  set.seed(91)
  n <- 10L
  y <- c(stats::rnorm(n - 1L), 7)
  S <- 2000L
  ar <- function(m, rho)
    as.numeric(stats::filter(stats::rnorm(m), rho, method = "recursive"))
  std <- function(x) (x - mean(x)) / stats::sd(x)
  mu <- mean(y) + std(unlist(lapply(1:4, function(ch) ar(S / 4, 0.7)))) / sqrt(n)
  lsig <- 0.2 * std(unlist(lapply(1:4, function(ch) ar(S / 4, 0.5))))
  upars <- cbind(mu = mu, log_sigma = lsig)
  ll_of <- function(u, i) stats::dnorm(y[i], u[, 1], exp(u[, 2]), log = TRUE)
  lp_of <- function(u) vapply(seq_len(nrow(u)), function(s)
    sum(stats::dnorm(y, u[s, 1], exp(u[s, 2]), log = TRUE)) +
      stats::dnorm(u[s, 1], 0, 10, log = TRUE) +
      stats::dnorm(u[s, 2], 0, 1, log = TRUE) + u[s, 2], numeric(1))
  llm <- vapply(seq_len(n), function(i) ll_of(upars, i), numeric(S))
  lo <- suppressWarnings(loo::loo(llm, r_eff = 1, save_psis = TRUE))
  args <- list(x = NULL, loo = lo, post_draws = function(x, ...) upars,
               log_lik_i = function(x, i, ...) ll_of(upars, i),
               unconstrain_pars = function(x, pars, ...) pars,
               log_prob_upars = function(x, upars, ...) lp_of(upars),
               log_lik_i_upars = function(x, upars, i, ...) ll_of(upars, i),
               max_iters = 30L, k_threshold = 0.5, split = TRUE, cov = TRUE)
  ref <- suppressWarnings(do.call(loo::loo_moment_match.default,
                                  c(args, cores = 1L)))
  ess <- suppressWarnings(do.call(.lb_loo_moment_match,
                                  c(args, tail_reff = "ess")))
  one <- suppressWarnings(do.call(.lb_loo_moment_match,
                                  c(args, tail_reff = "one")))
  expect_identical(ess$pointwise, ref$pointwise)
  expect_identical(ess$diagnostics$pareto_k, ref$diagnostics$pareto_k)
  expect_identical(ess$psis_object$log_weights, ref$psis_object$log_weights)
  ## MM ran on at least one fold and improved its k.
  worst <- which.max(lo$diagnostics$pareto_k)
  expect_gt(lo$diagnostics$pareto_k[worst], 0.5)
  expect_lt(ref$diagnostics$pareto_k[worst], lo$diagnostics$pareto_k[worst])
  ## The two tail rules differ on that fold.
  expect_false(isTRUE(all.equal(one$pointwise[worst, "elpd_loo"],
                                ref$pointwise[worst, "elpd_loo"],
                                tolerance = 1e-12)))
})

test_that("k_F uses the log-lik at the draws behind the post-MM weights", {
  t <- lb_mm_toy(seed = 1L, n = 6L, outlier = 14)
  S <- length(t$mu)
  expect_gt(t$p$k, 0.7)                               # MM runs
  ## The split draws: rows 1..S/2 transformed, rows S/2+1..S original.
  half <- seq_len(S / 2L)
  expect_true(all(t$upars_split[half] != t$mu[half]))
  expect_identical(t$upars_split[-half], t$mu[-half])
  ## (a) the selected log-likelihood reproduces loo's moment-matched elpd.
  elpd_mm <- as.numeric(t$run$mm$pointwise[1L, "elpd_loo"])
  expect_lt(abs(matrixStats::logSumExp(t$run$lw_post + t$run$ll_post) -
                  elpd_mm), 1e-8)
  expect_identical(t$run$ll_post, t$ll_split)
  ## The original-draws log-likelihood does not satisfy the identity.
  expect_gt(abs(matrixStats::logSumExp(t$run$lw_post + t$ll_orig) - elpd_mm),
            1e-3)
  ## (b) k_F is the post-MM check on (post-MM weights, split-draw
  ## log-likelihood).
  expect_equal(t$run$k_F, .lb_mm_gate(t$run$lw_post, t$ll_split, 1L)$k_F,
               tolerance = 1e-12)
  expect_equal(t$run$k_w, as.numeric(t$run$mm$diagnostics$pareto_k[1L]))
  ## (c) on this fold k_F is at most 0.7. With the original-draws
  ## log-likelihood, k_F is above 0.7.
  expect_lte(t$run$k_F, 0.7)
  expect_gt(.lb_mm_gate(t$run$lw_post, t$ll_orig, 1L)$k_F, 0.7)
})

test_that("the post-MM Jensen term comes from the truncGPD fit at the paired draws", {
  t <- lb_mm_toy(seed = 1L, n = 6L, outlier = 14)
  tg <- truncgpd_mcse(t$run$lw_post + t$ll_split, p_max = Inf)
  b <- -as.numeric(tg$bias_jensen_truncgpd)
  ## PSIS sign convention: + mcse_tg^2 / (2 r_eff).
  ## The `_wlik` variant: r_eff = ESS(w lik) / S.
  ess <- mm_gate_diagnostics(NULL, t$run$lw_post, t$ll_split)$ess
  r_wlik <- max(min(ess / length(t$ll_split), 1), 1e-3)
  expect_equal(t$run$bias_tg_wlik, b / r_wlik, tolerance = 1e-12)
  ## The default: the r_eff of the influence series of the post-MM
  ## weighted estimate, computed here independently.
  infl_reff <- function(lw, ll, n_ch) {
    w <- exp(lw - max(lw))
    w <- w / sum(w)
    g <- exp(ll - max(ll))
    L <- w * (g / sum(w * g) - 1)
    e <- posterior::ess_basic(matrix(L, ncol = n_ch)) / length(L)
    if (is.finite(e) && e > 0) max(min(e, 1), 1e-3) else 1
  }
  ## The toy fold ends with the split step, so the relESS comes from the
  ## two halves of the influence series (one chain each, as `n_chains` is
  ## 1).
  expect_true(t$run$split)
  w <- exp(t$run$lw_post - max(t$run$lw_post))
  w <- w / sum(w)
  g <- exp(t$ll_split - max(t$ll_split))
  L <- w * (g / sum(w * g) - 1)
  half <- seq_len(length(L) / 2L)
  rel1 <- function(x) {
    e <- posterior::ess_basic(matrix(x, ncol = 1L)) / length(x)
    max(min(e, 1), 1e-3)
  }
  v <- sum((L[half] - mean(L[half]))^2) / rel1(L[half]) +
    sum((L[-half] - mean(L[-half]))^2) / rel1(L[-half])
  r_split <- max(min(sum(L^2) / v, 1), 1e-3)
  expect_gt(t$run$bias_tg, 0)
  expect_equal(t$run$bias_tg, b / r_split, tolerance = 1e-12)
  ## Without `r_infl`, `.lb_mm_gate()` uses the by-chain form without
  ## halves. This checks that path: with 4 chains the chain layout enters
  ## the influence r_eff.
  g4 <- .lb_mm_gate(t$run$lw_post, t$ll_split, 4L)
  expect_equal(g4$bias_tg, b / infl_reff(t$run$lw_post, t$ll_split, 4L),
               tolerance = 1e-12)
  ess4 <- mm_gate_diagnostics(NULL, t$run$lw_post, t$ll_split, n_chains = 4L)$ess
  expect_equal(g4$bias_tg_wlik,
               b / max(min(ess4 / length(t$ll_split), 1), 1e-3),
               tolerance = 1e-12)
  expect_equal(t$run$k_F, .lb_mm_gate(t$run$lw_post, t$ll_split, 1L)$k_F,
               tolerance = 1e-12)
  ## On its NA path, the post-MM check returns the term as NA, never an
  ## error.
  expect_true(is.na(.lb_mm_gate(NULL, t$ll_split, 1L)$bias_tg))
  expect_true(is.na(.lb_mm_gate(NULL, t$ll_split, 1L)$bias_tg_wlik))
  expect_true(is.na(.lb_mm_post_gate(t$run$lw_post, NULL, 1L)$bias_tg))
})

test_that("the MM run reports whether the fold ends with the split step", {
  t <- lb_mm_toy(seed = 1L, n = 6L, outlier = 14)
  expect_true(t$run$split)
  expect_identical(attr(t$run$mm, "lb_split_done"), TRUE)
  ## Without split, every draw is transformed and the flag is FALSE.
  f <- lb_mm_toy(seed = 1L, n = 6L, outlier = 14,
                 cfg = .lb_mm_config(list(split = FALSE)))
  expect_false(f$run$split)
  expect_false(any(f$upars_split == f$mu))
  ## MM runs on the fold, but no transformation is accepted (the log
  ## density fails after its first call): no split step. The `try()` of
  ## the loo copy prints the error message; that output is expected.
  set.seed(1L)
  n <- 6L
  y <- c(stats::rnorm(n - 1L), 14)
  mu <- stats::rnorm(4000L, mean(y), 1 / sqrt(n))
  ll <- stats::dnorm(y[n], mu, 1, log = TRUE)
  p <- psis_elpd_fold(ll, n_chains = 1L)
  calls <- 0L
  r <- suppressWarnings(.lb_mm_run_loo(
    x = NULL, psis_loo = p$psis_loo, upars = cbind(mu = mu), ll_fold = ll,
    log_prob_fun = function(u) {
      calls <<- calls + 1L
      if (calls >= 2L) stop("log density failed")
      stats::dnorm(u[, 1L], mean(y), 1 / sqrt(n), log = TRUE)
    },
    ll_upars_fun = function(u) stats::dnorm(y[n], u[, 1L], 1, log = TRUE),
    cfg = .lb_mm_config(list()), n_chains = 1L))
  expect_gt(p$k, 0.7)
  expect_false(r$split)
  expect_identical(attr(r$mm, "lb_split_done"), FALSE)
  ## The split flag changes the influence relESS of the Jensen term.
  ## `k_F` and the `_wlik` variant do not use the halves.
  g_plain <- .lb_mm_post_gate(t$run$lw_post, t$run$ll_post, 4L)
  g_split <- .lb_mm_post_gate(t$run$lw_post, t$run$ll_post, 4L, split = TRUE)
  expect_identical(g_split$k_F, g_plain$k_F)
  expect_identical(g_split$bias_tg_wlik, g_plain$bias_tg_wlik)
  expect_lt(abs(g_split$bias_tg), abs(g_plain$bias_tg))
})

# ── The cell-total IJ terms ────────────────────────────────────────────

test_that("with ij_mcse and no MM fold, the psis_mm IJ total is the psis IJ total", {
  f <- lb_fixture()
  ad <- lb_adapter(f$y)
  spec <- resolve_model("sleep")
  memo <- memo_new()
  outs <- lapply(seq_len(f$N), function(i)
    est_psis_mm(ad, spec, f$bundle, i, list(ij_mcse = TRUE), 1L, lb_sampling,
                memo))
  expect_false(any(vapply(outs, `[[`, logical(1), "mm_psis_mm_applied")))
  terms <- lapply(outs, function(o) attr(o, "ij_terms")$psis_mm)
  ## Each fold gives a length-S series that sums to 0, without split.
  for (t in terms) {
    expect_length(t$L2, f$S)
    expect_lt(abs(sum(t$L2)), 1e-12)
    expect_identical(t$l1ss, 0)
    expect_false(t$split)
  }
  rec <- .lb_ij_total_from_terms(terms, f$N, 4L)
  expect_true(rec$complete)
  expect_identical(rec$n_split, 0L)
  psis <- est_psis(ad, spec, f$bundle, 1L, list(), 1L, lb_sampling, memo)
  expect_equal(rec$ij_total_mcse, psis$mcse_psis_ij, tolerance = 1e-8)
  ## One fold alone: the total is the fold MCSE, up to the clip of the
  ## fold relESS at 1.
  L <- terms[[1L]]$L2
  r1 <- .lb_ij_reff(L, 4L)
  one <- .lb_ij_total_from_terms(terms[1L], 1L, 4L)$ij_total_mcse
  expect_equal(one, sqrt(sum(L^2) / r1), tolerance = 1e-12)
  expect_equal(outs[[1L]]$mcse_psis_mm, sqrt(sum(L^2) / min(r1, 1)),
               tolerance = 1e-12)
  ## Without ij_mcse the row carries no terms.
  plain <- est_psis_mm(ad, spec, f$bundle, 1L, list(), 1L, lb_sampling, memo)
  expect_null(attr(plain, "ij_terms"))
})

test_that("the IJ terms of a split MM fold give its fold MCSE", {
  t <- lb_mm_toy(seed = 1L, n = 6L, outlier = 14)
  expect_true(t$run$split)
  inf <- .lb_infl_mcse(t$run$ll_post, n_chains = 1L, log_w = t$run$lw_post,
                       split = TRUE, keep_infl = TRUE)
  ## `keep_infl` does not change the MCSE.
  plain <- .lb_infl_mcse(t$run$ll_post, n_chains = 1L, log_w = t$run$lw_post,
                         split = TRUE)
  expect_identical(inf$mcse, plain$mcse)
  expect_lt(abs(sum(inf$infl)), 1e-12)
  r <- list(status = "fired", base = list(infl = rep(0, length(inf$infl))),
            mm = list(infl = inf$infl, split = TRUE))
  tm <- .lb_mm_ij_terms(r)
  expect_true(tm$split)
  expect_identical(tm$L2, inf$infl)
  rec <- .lb_ij_total_from_terms(list(tm), 1L, 1L)
  expect_equal(rec$ij_total_mcse, inf$mcse, tolerance = 1e-12)
  expect_identical(rec$n_split, 1L)
  expect_identical(rec$note, "split by halves")
  ## A fold that did not fire uses the PSIS series; a fired fold without
  ## a series gives no term.
  r$status <- "not_fired"
  expect_false(.lb_mm_ij_terms(r)$split)
  expect_null(.lb_mm_ij_terms(list(status = "fired", mm = list(infl = NULL))))
})

test_that("a fold run where MM fires keeps the post-MM series and the split flag", {
  ## The model of `lb_mm_toy()`, through `.lb_mm_fold_run()`: the source
  ## and the loo check are stubs, and the MM call itself runs.
  set.seed(1L)
  n <- 6L
  y <- c(stats::rnorm(n - 1L), 14)
  mu <- stats::rnorm(4000L, mean(y), 1 / sqrt(n))
  ll <- stats::dnorm(y[n], mu, 1, log = TRUE)
  local_mocked_bindings(
    .lb_mm_source = function(...) list(
      log_lik = ll, gate_finite = FALSE,
      closures = function() list(
        log_prob = function(u) stats::dnorm(u[, 1L], mean(y), 1 / sqrt(n),
                                            log = TRUE),
        ll_upars = function(u) stats::dnorm(y[n], u[, 1L], 1, log = TRUE),
        n_inf = function() 0L, n_err = function() 0L,
        first_err = function() NA_character_)),
    .lb_loo_mm_check = function() invisible(TRUE))
  ad <- list(unconstrain = function(full) cbind(mu = mu))
  run_fold <- function(cfg)
    suppressWarnings(.lb_mm_fold_run(ad, resolve_model("sleep"),
                                     list(fit = "stub"), 1L, cfg,
                                     list(chains = 1L), memo_new(),
                                     "est_psis_mm"))
  r <- run_fold(.lb_mm_config(list(ij_mcse = TRUE)))
  expect_identical(r$status, "fired")
  expect_true(r$mm$split)
  t <- lb_mm_toy(seed = 1L, n = 6L, outlier = 14)
  want <- .lb_infl_mcse(t$run$ll_post, n_chains = 1L, log_w = t$run$lw_post,
                        split = TRUE, keep_infl = TRUE)
  expect_equal(r$mm$infl, want$infl, tolerance = 1e-12)
  expect_equal(r$mm$mcse, want$mcse, tolerance = 1e-12)
  ## The pre-MM series is the PSIS influence of the fold.
  expect_length(r$base$infl, length(ll))
  expect_lt(abs(sum(r$base$infl)), 1e-12)
  tm <- .lb_mm_ij_terms(r)
  expect_true(tm$split)
  expect_identical(tm$L2, r$mm$infl)
  ## Without ij_mcse the run has no pre-MM series, and the fold MCSE is
  ## the same.
  r0 <- run_fold(.lb_mm_config(list()))
  expect_null(r0$base$infl)
  expect_identical(r0$mm$mcse, r$mm$mcse)
})

test_that("the psis_mm config accepts ij_mcse, and it needs all folds", {
  cfg <- lb_parse_config("psis_mm.ij_mcse=TRUE")
  expect_true(cfg$psis_mm$ij_mcse)
  entry <- METHOD_REGISTRY$psis_mm
  expect_false(.lb_needs_all_folds(entry))
  entry$config <- utils::modifyList(entry$config, cfg$psis_mm)
  expect_true(.lb_needs_all_folds(entry))
})

test_that("one split term makes the rep total use the variance by halves", {
  set.seed(5)
  S <- 400L
  a <- stats::rnorm(S) * 1e-3
  a <- a - mean(a)
  ## A term whose halves have different means, as after the split step.
  b <- c(rep(0.002, S / 2L), rep(-0.002, S / 2L)) + stats::rnorm(S) * 1e-3
  b <- b - mean(b)
  ta <- list(L2 = a, l1ss = 0, split = FALSE)
  tb <- list(L2 = b, l1ss = 0, split = TRUE)
  rec <- .lb_ij_total_from_terms(list(ta, tb), 2L, 4L)
  expect_true(rec$complete)
  expect_identical(rec$n_split, 1L)
  expect_equal(rec$ij_total_mcse, sqrt(.lb_split_infl_var(a + b, 4L)),
               tolerance = 1e-12)
  ## Without the split flag the by-chain ESS counts the half means as
  ## variance between chains, and the total is larger.
  tb$split <- FALSE
  rec0 <- .lb_ij_total_from_terms(list(ta, tb), 2L, 4L)
  expect_identical(rec0$n_split, 0L)
  expect_gt(rec0$ij_total_mcse, rec$ij_total_mcse)
})

# ── Stan parameter names ───────────────────────────────────────────────

test_that("constrained parameters flatten to Stan's own column names", {
  cv <- list(sigma = 3, b = c(1, 2, 3), L = matrix(1:4, 2, 2))
  flat <- .lb_flatten_pars(cv)
  expect_identical(names(flat),
                   c("sigma", "b[1]", "b[2]", "b[3]",
                     "L[1,1]", "L[2,1]", "L[1,2]", "L[2,2]"))
  ## Column-major: the values follow Stan's CSV order.
  expect_equal(unname(flat), c(3, 1, 2, 3, 1, 2, 3, 4))
  expect_error(.lb_flatten_pars(list(1, 2)), "named list")
})
