## test-bridge-normal.R --- `.lb_normal_proposal()`,
## `.lb_normal_bridge_logml()` (R/bridge_normal.R) and the proposal-seed
## retry of `.lb_marginal_logml()` (R/est_integrated.R).
##
## The target is an unnormalized 3-d normal with a known normalizing
## constant, behind a stub adapter: `unconstrain()` returns the draws and
## `log_density()` the analytic log density. No Stan.

bn_target <- function(seed, S = 4000L, const = 2.5) {
  mu <- c(0.5, -1, 2)
  sig <- matrix(c(1.0, 0.3, 0.1,
                  0.3, 0.8, 0.2,
                  0.1, 0.2, 1.4), 3L, 3L)
  set.seed(seed)
  u <- sweep(matrix(stats::rnorm(S * 3L), S, 3L) %*% chol(sig), 2L, mu, "+")
  colnames(u) <- c("a", "b", "c")
  prec <- solve(sig)
  lp <- function(x) {
    d <- sweep(as.matrix(x), 2L, mu, "-")
    const - 0.5 * rowSums((d %*% prec) * d)
  }
  list(bundle = list(u = u, fit = TRUE), lp = lp,
       log_z = const + 0.5 * (3 * log(2 * pi) + log(det(sig))))
}

bn_adapter <- function(tg, log_density = NULL)
  adapter_base(list(
    unconstrain = function(bundle, draws = NULL) bundle$u,
    log_density = log_density %||% function(bundle, upars) tg$lp(upars)))

test_that("the normal bridge recovers a known log marginal likelihood", {
  for (s in 1:5) {
    tg <- bn_target(s)
    out <- .lb_normal_bridge_logml(tg$bundle, bn_adapter(tg), 4L, 100L + s)
    expect_true(is.finite(out$logml))
    expect_true(is.finite(out$mcse_logml) && out$mcse_logml > 0)
    expect_lt(abs(out$logml - tg$log_z), 4 * out$mcse_logml)
    expect_true(out$converged)
    expect_identical(out$n_neg_inf, 0L)
  }
})

test_that("the normal bridge MCSE agrees with the spread over replications", {
  res <- t(vapply(1:50, function(s) {
    tg <- bn_target(1000L + s, S = 2000L)
    o <- .lb_normal_bridge_logml(tg$bundle, bn_adapter(tg), 4L, 5000L + s)
    c(o$logml, o$mcse_logml)
  }, numeric(2)))
  ratio <- stats::sd(res[, 1L]) / mean(res[, 2L])
  expect_gt(ratio, 0.7)
  expect_lt(ratio, 1.4)
})

test_that("the proposal is seeded and leaves the caller's RNG unchanged", {
  tg <- bn_target(7L)
  ad <- bn_adapter(tg)
  set.seed(99L)
  before <- .Random.seed
  a <- .lb_normal_bridge_logml(tg$bundle, ad, 4L, 321L)
  expect_identical(.Random.seed, before)
  b <- .lb_normal_bridge_logml(tg$bundle, ad, 4L, 321L)
  expect_identical(a$logml, b$logml)
  c2 <- .lb_normal_bridge_logml(tg$bundle, ad, 4L, 322L)
  expect_false(identical(a$logml, c2$logml))
})

test_that("a proposal draw whose log density fails counts as -Inf", {
  ## The whole-matrix call fails, so the rows are evaluated one by one;
  ## a row with a > 2 fails (NA). The target is then truncated, so only
  ## finiteness and the count are checked.
  tg <- bn_target(8L)
  ld <- function(bundle, upars) {
    x <- as.matrix(upars)
    if (nrow(x) > 1L) stop("one draw per call")
    if (x[1L, 1L] > 2) stop("outside the support")
    tg$lp(x)
  }
  tg$bundle$u <- tg$bundle$u[tg$bundle$u[, 1L] <= 2, , drop = FALSE]
  tg$bundle$u <- tg$bundle$u[seq_len(4L * (nrow(tg$bundle$u) %/% 4L)), ]
  out <- .lb_normal_bridge_logml(tg$bundle, bn_adapter(tg, ld), 4L, 11L)
  expect_true(is.finite(out$logml))
  expect_gt(out$n_neg_inf, 0L)
})

test_that("the proposal floors the eigenvalues of a singular covariance", {
  set.seed(9L)
  x <- stats::rnorm(500)
  u <- cbind(a = x, b = 2 * x, c = stats::rnorm(500))
  pr <- .lb_normal_proposal(u, 1L, 100L)
  expect_gte(pr$n_floored, 1L)
  expect_identical(dim(pr$draws), c(100L, 3L))
  expect_true(all(is.finite(pr$log_density(pr$draws))))
})

test_that("a non-finite log marginal likelihood is retried with the next proposal seed", {
  seeds <- integer(0)
  local_mocked_bindings(.lb_normal_bridge_logml = function(bundle, ad, n_chains,
                                                           seed, cfg = list(), ...) {
    seeds <<- c(seeds, seed)
    if (length(seeds) == 1L) list(logml = NA_real_, mcse_logml = NA_real_,
                                  error = "not converged")
    else list(logml = -5, mcse_logml = 0.1, error = NA_character_)
  })
  cfg <- LB_INTBRIDGE_DEFAULTS
  base <- seed_for("pupil_group", 2L, 4L) + cfg$bridge_seed_offset
  out <- .lb_marginal_logml(adapter_base(), "pupil_group", "fold0004",
                            list(fit = TRUE), list(chains = 4L), 2L, base, cfg)
  expect_identical(out$logml, -5)
  expect_identical(seeds, as.integer(c(base, base + cfg$seed_step)))
})

test_that("each fold bridges the full fit with its own proposal seed", {
  ## A shared full-fit estimate would add its proposal error G times to
  ## the cell total; per-fold seeds make those errors independent.
  calls <- list()
  local_mocked_bindings(.lb_normal_bridge_logml = function(bundle, ad, n_chains,
                                                           seed, cfg = list(), ...) {
    calls[[length(calls) + 1L]] <<- list(which = bundle$which, seed = seed)
    list(logml = if (identical(bundle$which, "full")) -100 else -110,
         mcse_logml = 0.01, error = NA_character_)
  })
  memo <- memo_new()
  assign("marginal_fit_full", list(fit = TRUE, which = "full"), envir = memo)
  for (f in 1:2)
    assign(sprintf("marginal_fit_fold%d", f), list(fit = TRUE, which = "fold"),
           envir = memo)
  cfg <- LB_INTBRIDGE_DEFAULTS
  for (f in 1:2) {
    out <- est_mlbridge_marg(adapter_base(), resolve_model("pupil_group"),
                             list(fit = TRUE), f, list(), 3L,
                             list(chains = 4L), memo)
    expect_equal(out$elpd_mlbridge_marg, 10)
    expect_equal(out$mcse_mlbridge_marg, sqrt(2) * 0.01)
  }
  seeds <- vapply(calls, `[[`, numeric(1), "seed")
  which <- vapply(calls, `[[`, character(1), "which")
  sf <- vapply(1:2, function(f) seed_for("pupil_group", 3L, f), numeric(1))
  expect_identical(which, c("full", "fold", "full", "fold"))
  expect_equal(seeds, c(sf[1] + cfg$bridge_full_seed_offset,
                        sf[1] + cfg$bridge_seed_offset,
                        sf[2] + cfg$bridge_full_seed_offset,
                        sf[2] + cfg$bridge_seed_offset))
  ## Both estimates are fold keys, so the memo purge of a fold removes them.
  expect_true(memo_has(memo, "marginal_logml_full_fold2"))
  memo_purge_fold(memo, 2L)
  expect_false(memo_has(memo, "marginal_logml_full_fold2"))
  expect_false(memo_has(memo, "marginal_logml_fold2"))
})

# ── The hybrid (score-matching) proposal ───────────────────────────────

## A Gaussian target N(mu, sig) with its scores -P (x - mu).
bn_gauss <- function(p, rho = 0.5) {
  sig <- rho^abs(outer(seq_len(p), seq_len(p), "-"))
  list(mu = seq_len(p) / p, sig = sig, prec = solve(sig))
}
bn_draws <- function(g, n, seed) {
  set.seed(seed)
  sweep(matrix(stats::rnorm(n * nrow(g$sig)), n) %*% chol(g$sig), 2L, g$mu, "+")
}
bn_scores <- function(g, x) -sweep(x, 2L, g$mu) %*% g$prec
## KL(N(0, a) || N(0, b)): how far a covariance estimate is from the truth.
bn_kl <- function(a, b) {
  m <- solve(b, a)
  0.5 * (sum(diag(m)) - nrow(a) - as.numeric(determinant(m)$modulus))
}

test_that("the matrix geometric mean has its defining properties", {
  a <- diag(c(4, 1, 9))
  b <- diag(c(1, 16, 1))
  expect_equal(.lb_geometric_mean_psd(a, b), diag(c(2, 4, 3)), tolerance = 1e-10)
  g <- bn_gauss(4)
  expect_equal(.lb_geometric_mean_psd(g$sig, g$sig), g$sig, tolerance = 1e-10)
  s2 <- 2 * g$sig + diag(4)
  ab <- .lb_geometric_mean_psd(g$sig, s2)
  expect_equal(ab, .lb_geometric_mean_psd(s2, g$sig), tolerance = 1e-8)
  expect_equal(ab, t(ab), tolerance = 1e-12)
  ## A # B is the solution X of X A^(-1) X = B.
  expect_equal(ab %*% solve(g$sig) %*% ab, s2, tolerance = 1e-8)
})

test_that("the score-matching covariance estimates the covariance", {
  g <- bn_gauss(5)
  x <- bn_draws(g, 20000L, 1L)
  sc <- .lb_score_covariance(bn_scores(g, x))
  expect_identical(sc$n_used, 20000L)
  expect_lt(max(abs(sc$sigma - g$sig)), 0.05)
  ## Too few finite rows: no estimate.
  gr <- bn_scores(g, x[1:5, ])
  expect_null(.lb_score_covariance(gr))
  gr <- bn_scores(g, x[1:50, ])
  gr[1:46, 1] <- NA
  expect_null(.lb_score_covariance(gr))
})

test_that("the hybrid covariance is closer to the truth with few draws", {
  ## p = 20 parameters, 40 proposal-fit draws: the regime the hybrid
  ## proposal is for.
  g <- bn_gauss(20)
  kl <- t(vapply(1:20, function(s) {
    x <- bn_draws(g, 40L, 100L + s)
    smp <- .lb_normal_proposal(x, 1L, 10L)
    hyb <- .lb_normal_proposal(x, 1L, 10L, grads = bn_scores(g, x),
                               proposal_fit = "hybrid")
    expect_identical(hyb$combiner, "geometric")
    expect_identical(hyb$n_gradients_used, 40L)
    c(bn_kl(smp$sigma, g$sig), bn_kl(hyb$sigma, g$sig))
  }, numeric(2)))
  expect_lt(mean(kl[, 2]), 0.5 * mean(kl[, 1]))
})

test_that("the hybrid bridge recovers the log marginal likelihood, and falls back without gradients", {
  tg <- bn_target(21L)
  mu <- c(0.5, -1, 2)
  prec <- solve(matrix(c(1.0, 0.3, 0.1, 0.3, 0.8, 0.2, 0.1, 0.2, 1.4), 3L, 3L))
  ad <- adapter_base(list(
    unconstrain = function(bundle, draws = NULL) bundle$u,
    log_density = function(bundle, upars) tg$lp(upars),
    grad_log_density = function(bundle, upars)
      -sweep(as.matrix(upars), 2L, mu) %*% prec))
  out <- .lb_normal_bridge_logml(tg$bundle, ad, 4L, 31L, proposal_fit = "hybrid")
  expect_identical(out$combiner, "geometric")
  expect_identical(out$n_gradients_used, 2000L)
  expect_lt(abs(out$logml - tg$log_z), 4 * out$mcse_logml)
  ## Gradients that fail on every row: the sample covariance is used.
  ad_bad <- adapter_base(list(
    unconstrain = function(bundle, draws = NULL) bundle$u,
    log_density = function(bundle, upars) tg$lp(upars),
    grad_log_density = function(bundle, upars)
      matrix(NA_real_, nrow(upars), ncol(upars))))
  fb <- .lb_normal_bridge_logml(tg$bundle, ad_bad, 4L, 31L, proposal_fit = "hybrid")
  expect_identical(fb$combiner, "none")
  expect_identical(fb$logml,
                   .lb_normal_bridge_logml(tg$bundle, ad_bad, 4L, 31L)$logml)
})

test_that("the base adapter's grad_log_density calls grad_log_prob per row", {
  calls <- list()
  fit <- list(grad_log_prob = function(unconstrained_variables, jacobian = TRUE) {
    calls[[length(calls) + 1L]] <<- jacobian
    if (unconstrained_variables[1L] > 5) stop("outside")
    -2 * unconstrained_variables
  })
  u <- matrix(c(1, 2, 9, 3, 4, 5), 3L, 2L, dimnames = list(NULL, c("a", "b")))
  g <- adapter_base()$grad_log_density(list(fit = fit), u)
  expect_identical(dim(g), c(3L, 2L))
  expect_identical(colnames(g), c("a", "b"))
  expect_equal(g[1:2, ], -2 * u[1:2, ])
  expect_true(all(is.na(g[3L, ])))
  expect_true(all(unlist(calls)))
  one <- adapter_base()$grad_log_density(list(fit = fit), u[, 1L, drop = FALSE])
  expect_identical(dim(one), c(3L, 1L))
  expect_error(adapter_base()$grad_log_density(list(fit = NULL), u), "no fit object")
})

test_that("mlbridge_marg passes proposal_fit from its config", {
  seen <- character(0)
  local_mocked_bindings(.lb_normal_bridge_logml = function(bundle, ad, n_chains,
                                                           seed, cfg = list(),
                                                           proposal_fit = "sample") {
    seen <<- c(seen, proposal_fit)
    list(logml = -1, mcse_logml = 0.01, error = NA_character_)
  })
  memo <- memo_new()
  assign("marginal_fit_full", list(fit = TRUE), envir = memo)
  assign("marginal_fit_fold1", list(fit = TRUE), envir = memo)
  est_mlbridge_marg(adapter_base(), resolve_model("pupil_group"), list(fit = TRUE),
                    1L, list(proposal_fit = "hybrid"), 1L, list(chains = 4L), memo)
  expect_identical(seen, c("hybrid", "hybrid"))
  expect_identical(LB_INTBRIDGE_DEFAULTS$proposal_fit, "sample")
})
