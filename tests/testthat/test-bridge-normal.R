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
                                                           seed, cfg = list()) {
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
                                                           seed, cfg = list()) {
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
