## test-est-mm-int.R --- `psis_mm_int_<mode>` on LOGO and LOO cells.
##
## The integrated MM path needs CmdStan in two places: the integrate-loo
## generated quantities ([integrated_log_lik_upars()]) and `log_prob()`.
## This file replaces both with closures on a one-parameter normal toy:
##   1. `.lb_log_density_mm()` maps a Stan domain exception to `-Inf`
##      and lets every other error propagate;
##   2. the log density and the log-likelihood closure share one `-Inf`
##      mask;
##   3. `loo::loo_moment_match.default()` accepts `-Inf` from
##      `log_prob_upars` and returns a finite elpd;
##   4. the estimators: a fold whose MM throws passes through to the
##      plain integrated PSIS value, the other folds keep MM, the MCSE is
##      loo's, and the columns are the registry contract.

# ── Fixture ────────────────────────────────────────────────────────────

## The toy: a normal mean model with sigma = 1. The posterior of `mu`
## is `N(mean(y), 1 / sqrt(n))` truncated at `mean + 1.5 sd`, and the
## draws are exact. Unconstrained = constrained. The log density throws
## a Stan-style domain exception at and above the bound, so a
## moment-matching step that moves draws past the bound produces `-Inf`
## rows. Folds 5 and 6 are outliers; at `k_threshold = 0.3` MM fires on
## them and on no other fold.
LBMI_Y <- c(0.1, -0.2, 0.3, -0.4, 5, 7)
LBMI_M <- mean(LBMI_Y)
LBMI_SD <- 1 / sqrt(length(LBMI_Y))
LBMI_B <- LBMI_M + 1.5 * LBMI_SD
LBMI_EXC <- "Exception: lkj_corr_cholesky_lpdf: Random variable[2] is 0, but must be positive!"
LBMI_CFG <- utils::modifyList(METHOD_REGISTRY$psis_mm_int_an$config,
                              list(k_threshold = 0.3))

lbmi_draws <- function(S = 1000L, seed = 20261010L) {
  set.seed(seed)
  mu <- stats::rnorm(4L * S, LBMI_M, LBMI_SD)
  mu[mu < LBMI_B][seq_len(S)]
}

lbmi_ll <- function(y, u) stats::dnorm(y, u, 1, log = TRUE)

lbmi_matrix <- function(mu) vapply(LBMI_Y, function(y) lbmi_ll(y, mu),
                                   numeric(length(mu)))

lbmi_log_density <- function(u) {
  u <- as.matrix(u)[, 1L]
  if (any(u >= LBMI_B)) stop(LBMI_EXC)
  stats::dnorm(u, LBMI_M, LBMI_SD, log = TRUE)
}

lbmi_adapter <- function(mu) adapter_base(list(
  unconstrain = function(bundle, draws = NULL) cbind(mu = mu),
  log_density = function(bundle, upars) lbmi_log_density(upars)))

## A bundle whose `$fit` is a stub: enough for `.lb_int_require_fit()`
## and for `.lb_n_chains()`, never enough to run Stan.
lbmi_bundle <- function(S, cell = "pupil_group", n_chains = 4L) {
  draws <- posterior::as_draws_matrix(matrix(stats::rnorm(S * 2L), S, 2L,
                                             dimnames = list(NULL,
                                                             c("a", "b"))))
  fit_bundle(fit = list(num_chains = function() n_chains), model = NULL,
             standata = list(N = 1L), draws = draws, log_lik = NULL,
             diag = list(init_kind = "random", n_divergent = 0,
                         n_max_treedepth = 0, min_ebfmi = 1.2),
             meta = list(cell = cell, rep_id = 1L, target = "full", S = S,
                         seed = 1L))
}

## The log-likelihood at unconstrained rows, `fill` where the mask is
## FALSE.
lbmi_ll_at <- function(fold, fill = 0) function(u, mask = NULL) {
  v <- lbmi_ll(LBMI_Y[fold], as.matrix(u)[, 1L])
  if (!is.null(mask)) v[!mask] <- fill
  v
}

## TRUE for the matrix of loo's split step: the second half of the rows
## are the original draws, the first half are not.
lbmi_is_split <- function(u, mu) {
  h <- seq.int(length(mu) %/% 2L + 1L, length(mu))
  identical(u[h], mu[h]) && !identical(u, mu)
}

## The mock of [integrated_log_lik_upars()]. `fail_fold` throws a
## non-Stan error in the split step. loo wraps each iteration step in
## `try()` and rejects a step that throws, but it does not wrap the split
## step, so the MM run of that fold fails. Every call is recorded in
## `rec`.
lbmi_ll_upars_mock <- function(rec, mu, fail_fold = NA_integer_) {
  function(ad, spec, bundle, fold, mode = NULL, role = "int") {
    fold <- as.integer(fold)
    f <- lbmi_ll_at(fold)
    function(upars, mask = NULL) {
      u <- as.matrix(upars)[, 1L]
      rec$calls <- c(rec$calls, list(list(fold = fold, u = u, mask = mask)))
      if (identical(fold, as.integer(fail_fold)) && lbmi_is_split(u, mu))
        stop("generate_quantities: CmdStan run failed")
      f(upars, mask)
    }
  }
}

lbmi_memo <- function(m) {
  memo <- memo_new()
  assign("integrated_log_lik_an", m, envir = memo)
  memo
}

lbmi_sampling <- list(chains = 4L)

# ── 1. The log density maps a Stan exception to -Inf ───────────────────

test_that(".lb_log_density_mm maps a Stan exception to -Inf and counts it", {
  ad <- lbmi_adapter(0)
  u <- cbind(mu = c(0.2, LBMI_B + 0.1, -0.3, LBMI_B + 2))
  lp <- .lb_log_density_mm(ad, NULL, u)
  expect_length(lp, 4L)
  expect_identical(as.numeric(lp[c(2L, 4L)]), c(-Inf, -Inf))
  expect_equal(as.numeric(lp[c(1L, 3L)]),
               stats::dnorm(c(0.2, -0.3), LBMI_M, LBMI_SD, log = TRUE),
               tolerance = 1e-14)
  expect_identical(attr(lp, "n_inf"), 2L)
  ## No exception: the count is 0.
  expect_identical(attr(.lb_log_density_mm(ad, NULL, u[c(1L, 3L), ,
                                                       drop = FALSE]),
                        "n_inf"), 0L)
})

test_that(".lb_log_density_mm lets every other error propagate", {
  ad <- adapter_base(list(log_density = function(bundle, upars)
    stop("log_density: the bundle has no fit object (draws-only bundle)")))
  expect_error(.lb_log_density_mm(ad, NULL, cbind(mu = 0)),
               "draws-only bundle")
})

# ── 2. The two closures share one mask ─────────────────────────────────

test_that("the log-lik closure receives the mask of the log density", {
  ad <- lbmi_adapter(0)
  n_ld <- 0L
  ad$log_density <- function(bundle, upars) {
    n_ld <<- n_ld + 1L
    lbmi_log_density(upars)
  }
  seen <- list()
  ll_at <- function(u, mask = NULL) {
    seen[[length(seen) + 1L]] <<- mask
    lbmi_ll_at(6L)(u, mask)
  }
  cl <- .lb_mm_int_closures(ad, NULL, ll_at)
  u1 <- cbind(mu = c(LBMI_M, LBMI_B + 1, LBMI_M - 0.5))
  u2 <- cbind(mu = c(LBMI_B + 1, LBMI_B + 2, LBMI_M))
  lp1 <- cl$log_prob(u1)
  cl$log_prob(u2)
  expect_identical(cl$n_inf(), 3L)
  ## The log-likelihood call on u1 comes after the log density of u2, as
  ## in the split step of loo. The cache still holds u1, so no new
  ## log-density evaluation runs.
  n_before <- n_ld
  ll1 <- cl$ll_upars(u1)
  expect_identical(n_ld, n_before)
  expect_identical(seen[[1L]], is.finite(lp1))
  expect_identical(ll1[2L], 0)
  expect_equal(ll1[c(1L, 3L)], lbmi_ll(LBMI_Y[6L], c(LBMI_M, LBMI_M - 0.5)),
               tolerance = 1e-14)
  ## A matrix that is not in the cache gets its own mask, and the count
  ## does not change.
  cl$ll_upars(cbind(mu = c(LBMI_B + 5, LBMI_M)))
  expect_identical(seen[[2L]], c(FALSE, TRUE))
  expect_identical(cl$n_inf(), 3L)
})

# ── 3. loo accepts -Inf from log_prob_upars ────────────────────────────

lbmi_run <- function(mu, m, fold, fill = 0) {
  p <- psis_elpd_fold(m[, fold], n_chains = 4L)
  cl <- .lb_mm_int_closures(lbmi_adapter(mu), NULL, lbmi_ll_at(fold, fill))
  run <- suppressWarnings(.lb_mm_run_loo(
    x = NULL, psis_loo = p$psis_loo, upars = cbind(mu = mu),
    ll_fold = m[, fold], log_prob_fun = cl$log_prob,
    ll_upars_fun = cl$ll_upars, cfg = .lb_mm_config(LBMI_CFG), n_chains = 4L,
    gate_finite = TRUE))
  list(p = p, run = run, n_inf = cl$n_inf())
}

test_that("loo_moment_match accepts -Inf log densities and gives a finite elpd", {
  mu <- lbmi_draws()
  m <- lbmi_matrix(mu)
  a <- lbmi_run(mu, m, 6L)
  expect_gt(a$p$k, 0.7)                                # MM runs
  expect_gt(a$n_inf, 0L)                               # the bound is hit
  expect_true(is.finite(a$run$mm$pointwise[1L, "elpd_loo"]))
  expect_true(is.finite(a$run$mm$pointwise[1L, "mcse_elpd_loo"]))
  expect_false(isTRUE(all.equal(a$run$mm$pointwise[1L, "elpd_loo"],
                                a$p$elpd)))
  expect_lt(a$run$k_w, 0.7)
  ## The value at the masked rows has zero weight: another fill value
  ## gives the same elpd.
  b <- lbmi_run(mu, m, 6L, fill = -1000)
  expect_identical(b$run$mm$pointwise[1L, "elpd_loo"],
                   a$run$mm$pointwise[1L, "elpd_loo"])
})

test_that("the integrated gate fits k_F on the finite-weight draws", {
  set.seed(1)
  x <- stats::rnorm(1000L)
  ll <- stats::rnorm(1000L, -3)
  lw <- x - matrixStats::logSumExp(x)
  lw[1:200] <- -Inf
  lw <- lw - matrixStats::logSumExp(lw)
  keep <- is.finite(lw)
  ## A zero weight makes the full post-MM check NA; the integrated
  ## post-MM check drops it.
  expect_true(is.na(.lb_mm_post_gate(lw, ll, 4L, FALSE)$k_F))
  g <- .lb_mm_post_gate(lw, ll, 4L, TRUE)
  expect_true(is.finite(g$k_F))
  expect_equal(g$k_F, .lb_mm_gate(lw[keep], ll[keep], 1L)$k_F,
               tolerance = 1e-14)
  ## The Jensen term uses the truncGPD fit of the finite-weight draws and
  ## the relESS of all draws with the chain layout: a zero weight gives
  ## zero influence. Autocorrelated draws give a relESS below 1, so the
  ## relESS of all draws with 4 chains and that of the finite-weight
  ## draws with one chain differ.
  set.seed(2)
  ar <- function(m)
    as.numeric(stats::filter(stats::rnorm(m), 0.9, method = "recursive"))
  xa <- unlist(lapply(1:4, function(ch) ar(250L)))
  lla <- -3 + 0.5 * unlist(lapply(1:4, function(ch) ar(250L)))
  lwa <- xa - matrixStats::logSumExp(xa)
  lwa[1:100] <- -Inf
  lwa <- lwa - matrixStats::logSumExp(lwa)
  ka <- is.finite(lwa)
  ga <- .lb_mm_post_gate(lwa, lla, 4L, TRUE)
  ba <- as.numeric(truncgpd_mcse(lwa[ka] + lla[ka],
                                 p_max = Inf)$bias_jensen_truncgpd)
  expect_equal(ga$bias_tg, -ba / .lb_truncgpd_rel_ess(lla, 4L, log_w = lwa),
               tolerance = 1e-12)
  expect_false(isTRUE(all.equal(
    ga$bias_tg, -ba / .lb_truncgpd_rel_ess(lla[ka], 1L, log_w = lwa[ka]))))
  ## With every weight finite the two rules are the same call.
  lw2 <- x - matrixStats::logSumExp(x)
  expect_identical(.lb_mm_post_gate(lw2, ll, 4L, TRUE),
                   .lb_mm_post_gate(lw2, ll, 4L, FALSE))
  expect_true(is.na(.lb_mm_post_gate(lw2, NULL, 4L, TRUE)$k_F))
})

# ── 4. The estimators ──────────────────────────────────────────────────

test_that("a fold whose MM throws passes through to integrated PSIS", {
  mu <- lbmi_draws()
  m <- lbmi_matrix(mu)
  rec <- new.env()
  rec$calls <- list()
  local_mocked_bindings(integrated_log_lik_upars =
                          lbmi_ll_upars_mock(rec, mu, fail_fold = 5L))
  ad <- lbmi_adapter(mu)
  spec <- resolve_model("pupil_group")
  full <- lbmi_bundle(length(mu))
  memo <- lbmi_memo(m)
  folds <- seq_along(LBMI_Y)
  out <- lapply(folds, function(f) suppressWarnings(
    est_psis_mm_int_an(ad, spec, full, f, LBMI_CFG, 1L, lbmi_sampling, memo)))
  ref <- lapply(folds, function(f)
    est_psis_int_an(ad, spec, full, f, METHOD_REGISTRY$psis_int_an$config,
                    1L, lbmi_sampling, memo))
  applied <- vapply(out, function(o) o$mm_psis_mm_int_an_applied, logical(1))
  expect_identical(applied, c(rep(FALSE, 5L), TRUE))
  k_plain <- vapply(ref, function(o) o$k_psis_int_an, numeric(1))
  expect_identical(k_plain > LBMI_CFG$k_threshold, c(rep(FALSE, 4L), TRUE, TRUE))
  ## Not fired (folds 1 to 4) and failed (fold 5): exactly psis_int_an.
  for (f in 1:5) {
    info <- sprintf("fold %d", f)
    expect_identical(out[[f]]$elpd_psis_mm_int_an, ref[[f]]$elpd_psis_int_an,
                     info = info)
    expect_identical(out[[f]]$mcse_psis_mm_int_an, ref[[f]]$mcse_psis_int_an,
                     info = info)
    expect_identical(out[[f]]$k_psis_mm_int_an, ref[[f]]$k_psis_int_an,
                     info = info)
    expect_true(is.na(out[[f]]$k_w_psis_mm_int_an), info = info)
  }
  expect_true(any(vapply(rec$calls, function(cl) identical(cl$fold, 5L),
                         logical(1))))
  ## The MM fold: finite values, the mapped draws counted, every mask that
  ## the log-likelihood closure received equal to "below the bound".
  o6 <- out[[6L]]
  expect_true(is.finite(o6$elpd_psis_mm_int_an))
  expect_false(identical(o6$elpd_psis_mm_int_an, ref[[6L]]$elpd_psis_int_an))
  expect_true(is.finite(o6$mcse_psis_mm_int_an))
  expect_true(is.finite(o6$k_w_psis_mm_int_an))
  expect_gt(o6$n_lp_inf_psis_mm_int_an, 0L)
  expect_identical(out[[1L]]$n_lp_inf_psis_mm_int_an, 0L)
  calls6 <- Filter(function(cl) identical(cl$fold, 6L), rec$calls)
  expect_gt(length(calls6), 0L)
  for (cl in calls6) expect_identical(cl$mask, cl$u < LBMI_B)
  ## The conditional and the integrated runs never share a memo key.
  keys <- ls(memo)
  expect_length(grep("^psis_mm_int_an_fold[0-9]+_", keys), length(folds))
  expect_length(grep("^psis_mm_fold", keys), 0L)
})

test_that("psis_mm maps a Stan exception of the log density to -Inf too", {
  mu <- lbmi_draws()
  m <- lbmi_matrix(mu)
  ## The log-likelihood throws at a draw on or above the bound, as the
  ## generated quantities can: the mask must keep such draws out.
  ad <- adapter_base(list(
    load_data = function(spec) list(data = data.frame(y = LBMI_Y)),
    unconstrain = function(bundle, draws = NULL) cbind(mu = mu),
    log_density = function(bundle, upars) lbmi_log_density(upars),
    log_lik_upars = function(bundle, obs) function(u) {
      u <- as.matrix(u)[, 1L]
      if (any(u >= LBMI_B)) stop("generate_quantities: invalid parameter")
      lbmi_ll(LBMI_Y[obs], u)
    }))
  full <- lbmi_bundle(length(mu), cell = "sleep")
  full$log_lik <- m
  spec <- resolve_model("sleep")
  cfg <- utils::modifyList(METHOD_REGISTRY$psis_mm$config,
                           list(k_threshold = 0.3))
  memo <- memo_new()
  r6 <- suppressWarnings(.lb_mm_fold(ad, spec, full, 6L, .lb_mm_config(cfg),
                                     lbmi_sampling, memo))
  ## Without the map, the exception ends the MM run of the fold.
  expect_identical(r6$status, "fired")
  expect_gt(r6$n_lp_inf, 0L)
  out <- suppressWarnings(est_psis_mm(ad, spec, full, 6L, cfg, 1L,
                                      lbmi_sampling, memo))
  expect_true(out$mm_psis_mm_applied)
  expect_true(is.finite(out$elpd_psis_mm))
  expect_true(is.finite(out$k_w_psis_mm))
  expect_false(identical(out$elpd_psis_mm, r6$base$elpd))
  ## A fold below the threshold reports PSIS, as before.
  out1 <- est_psis_mm(ad, spec, full, 1L, cfg, 1L, lbmi_sampling, memo)
  expect_false(out1$mm_psis_mm_applied)
  expect_identical(out1$elpd_psis_mm,
                   psis_elpd_fold(m[, 1L], n_chains = 4L)$elpd)

  ## Another error in a closure makes the fold a failed MM: the PSIS
  ## value with applied = FALSE, also where loo rejects only the step.
  ad$log_lik_upars <- function(bundle, obs) function(u)
    stop("constrain_variables: failed")
  r <- suppressWarnings(.lb_mm_fold(ad, spec, full, 6L, .lb_mm_config(cfg),
                                    lbmi_sampling, memo_new()))
  expect_identical(r$status, "failed")
})

test_that("the post-MM mcse is NA when no log-likelihood pairs with the weights", {
  ## Without a paired log-likelihood the influence series is not known.
  ## The default MCSE is then NA, and the loo variant stays finite.
  mu <- lbmi_draws()
  m <- lbmi_matrix(mu)
  rec <- new.env()
  rec$calls <- list()
  local_mocked_bindings(integrated_log_lik_upars = lbmi_ll_upars_mock(rec, mu),
                        .lb_mm_select_loglik = function(...) NULL)
  out <- suppressWarnings(est_psis_mm_int_an(
    lbmi_adapter(mu), resolve_model("pupil_group"), lbmi_bundle(length(mu)),
    6L, LBMI_CFG, 1L, lbmi_sampling, lbmi_memo(m)))
  expect_true(out$mm_psis_mm_int_an_applied)
  expect_true(is.finite(out$elpd_psis_mm_int_an))
  expect_true(is.na(out$mcse_psis_mm_int_an))
  expect_true(is.finite(out$mcse_psis_mm_int_an_loopkg))
  expect_true(is.na(out$k_F_psis_mm_int_an))
  ## The post-MM Jensen term needs the paired log-likelihood too.
  expect_true(is.na(out$bias_jensen_truncgpd_psis_mm_int_an))
  expect_true(is.na(out$bias_jensen_truncgpd_psis_mm_int_an_wlik))
})

test_that("the _loopkg MCSE is loo's mcse_elpd_loo, the default the influence form", {
  mu <- lbmi_draws()
  m <- lbmi_matrix(mu)
  rec <- new.env()
  rec$calls <- list()
  mock <- lbmi_ll_upars_mock(rec, mu)
  local_mocked_bindings(integrated_log_lik_upars = mock)
  ad <- lbmi_adapter(mu)
  out <- suppressWarnings(est_psis_mm_int_an(
    ad, resolve_model("pupil_group"), lbmi_bundle(length(mu)), 6L,
    LBMI_CFG, 1L, lbmi_sampling, lbmi_memo(m)))
  expect_true(out$mm_psis_mm_int_an_applied)
  ## The same loo call by hand, on the same closures and with the same
  ## log-likelihood shift: the fold's largest finite value, added back
  ## to the elpd (see `.lb_mm_source()`).
  p <- psis_elpd_fold(m[, 6L], n_chains = 4L)
  shift <- max(m[is.finite(m[, 6L]), 6L])
  seen <- list()
  mm_by_hand <- function(sh) {
    cl <- .lb_mm_int_closures(ad, NULL, mock(ad, NULL, NULL, 6L))
    seen <<- list(m[, 6L] - sh)
    suppressWarnings(loo::loo_moment_match.default(
      x = NULL, loo = p$psis_loo,
      post_draws = function(x, ...) cbind(mu = mu),
      log_lik_i = function(x, i, ...) m[, 6L] - sh,
      unconstrain_pars = function(x, pars, ...) cbind(mu = mu),
      log_prob_upars = function(x, upars, ...) cl$log_prob(upars),
      log_lik_i_upars = function(x, upars, i, ...) {
        ll <- cl$ll_upars(upars) - sh
        seen[[length(seen) + 1L]] <<- ll
        ll
      },
      max_iters = 30L, k_threshold = LBMI_CFG$k_threshold, split = TRUE,
      cov = TRUE, cores = 1L))
  }
  mm <- mm_by_hand(shift)
  expect_identical(out$elpd_psis_mm_int_an,
                   unname(mm$pointwise[1L, "elpd_loo"]) + shift)
  expect_identical(out$mcse_psis_mm_int_an_loopkg,
                   unname(mm$pointwise[1L, "mcse_elpd_loo"]))
  ## The default: the delta form of the influence series of the post-MM
  ## weights and the log-likelihood at the same draws. The fold ends with
  ## the split step (MM lowered k), so the variance is summed over the
  ## two halves of the draws.
  expect_lt(unname(mm$diagnostics$pareto_k[1L]), p$k)
  lw_post <- .lb_mm_log_weights(mm, 1L)
  ll_post <- .lb_mm_select_loglik(seen, lw_post,
                                  unname(mm$pointwise[1L, "elpd_loo"]))
  expect_false(is.null(ll_post))
  n_ch <- .lb_n_chains(lbmi_sampling, lbmi_bundle(length(mu)))
  expect_equal(out$mcse_psis_mm_int_an,
               .lb_infl_mcse(ll_post, n_chains = n_ch, log_w = lw_post,
                             split = TRUE)$mcse,
               tolerance = 1e-12)
  expect_lt(out$mcse_psis_mm_int_an,
            .lb_infl_mcse(ll_post, n_chains = n_ch, log_w = lw_post)$mcse)
  expect_true(is.finite(out$mcse_psis_mm_int_an))
  expect_identical(out$k_w_psis_mm_int_an,
                   as.numeric(mm$diagnostics$pareto_k[1L]))
  ## The shift changes nothing beyond rounding: the unshifted call gives
  ## the same values to 1e-3.
  mm0 <- mm_by_hand(0)
  expect_equal(out$elpd_psis_mm_int_an, unname(mm0$pointwise[1L, "elpd_loo"]),
               tolerance = 1e-8)
  expect_equal(out$mcse_psis_mm_int_an_loopkg,
               unname(mm0$pointwise[1L, "mcse_elpd_loo"]), tolerance = 1e-3)
})

test_that("the shift keeps the MM MCSE finite when exp(log_lik) underflows", {
  ## A group log-likelihood far below -745 makes exp() underflow to 0; loo's
  ## relative_eff(exp(log_lik)) is then NA, and so is its MM MCSE.
  mu <- lbmi_draws()
  m <- lbmi_matrix(mu) - 2000
  rec <- new.env()
  rec$calls <- list()
  base_mock <- lbmi_ll_upars_mock(rec, mu)
  local_mocked_bindings(integrated_log_lik_upars = function(...) {
    f <- base_mock(...)
    function(u, mask = NULL) f(u, mask) - 2000
  })
  out <- suppressWarnings(est_psis_mm_int_an(
    lbmi_adapter(mu), resolve_model("pupil_group"), lbmi_bundle(length(mu)),
    6L, LBMI_CFG, 1L, lbmi_sampling, lbmi_memo(m)))
  expect_true(out$mm_psis_mm_int_an_applied)
  expect_true(is.finite(out$elpd_psis_mm_int_an))
  expect_true(is.finite(out$mcse_psis_mm_int_an))
})

test_that("each integrated MM estimator returns its registry columns", {
  ## Well-behaved columns, so no fold fires: the values are those of the
  ## plain integrated method, and no CmdStan or mock is needed.
  set.seed(7)
  S <- 800L
  m <- matrix(stats::rnorm(S * 5L, -2, 0.05), S, 5L)
  cases <- list(
    list(id = "psis_mm_int_an", plain = "psis_int_an", cell = "pupil_group",
         slot = "integrated_log_lik_an"),
    list(id = "psis_mm_int_qu", plain = "psis_int_qu", cell = "gcse_bb_group",
         slot = "integrated_log_lik_qu"),
    list(id = "psis_mm_int_la", plain = "psis_int_la", cell = "gcse_bb_group",
         slot = "integrated_log_lik_la"),
    list(id = "psis_mm_int_an", plain = "psis_int_an", cell = "sleep",
         slot = "integrated_log_lik_an"))
  for (cs in cases) {
    memo <- memo_new()
    assign(cs$slot, m, envir = memo)
    spec <- resolve_model(cs$cell)
    full <- lbmi_bundle(S, cell = cs$cell)
    est <- get(sprintf("est_%s", cs$id), mode = "function")
    out <- est(adapter_base(), spec, full, 2L, METHOD_REGISTRY[[cs$id]]$config,
               1L, lbmi_sampling, memo)
    expect_identical(names(out), method_columns(cs$id), info = cs$id)
    expect_false(out[[sprintf("mm_%s_applied", cs$id)]], info = cs$id)
    expect_identical(out[[sprintf("n_lp_inf_%s", cs$id)]], 0L, info = cs$id)
    plain <- get(sprintf("est_%s", cs$plain), mode = "function")(
      adapter_base(), spec, full, 2L, METHOD_REGISTRY[[cs$plain]]$config, 1L,
      lbmi_sampling, memo)
    expect_identical(out[[sprintf("elpd_%s", cs$id)]],
                     plain[[sprintf("elpd_%s", cs$plain)]], info = cs$id)
    expect_identical(out[[sprintf("k_%s", cs$id)]],
                     plain[[sprintf("k_%s", cs$plain)]], info = cs$id)
  }
})

test_that("with ij_mcse and no MM fold, the integrated MM IJ total is the psis_int IJ total", {
  set.seed(7)
  S <- 800L
  m <- matrix(stats::rnorm(S * 5L, -2, 0.05), S, 5L)
  for (cs in list(list(id = "psis_mm_int_an", plain = "psis_int_an",
                       slot = "integrated_log_lik_an", cell = "pupil_group"),
                  list(id = "psis_mm_int_qu", plain = "psis_int_qu",
                       slot = "integrated_log_lik_qu",
                       cell = "gcse_bb_group"))) {
    memo <- memo_new()
    assign(cs$slot, m, envir = memo)
    spec <- resolve_model(cs$cell)
    full <- lbmi_bundle(S, cell = cs$cell)
    est <- get(sprintf("est_%s", cs$id), mode = "function")
    cfg <- utils::modifyList(METHOD_REGISTRY[[cs$id]]$config,
                             list(ij_mcse = TRUE))
    outs <- lapply(1:5, function(f)
      est(adapter_base(), spec, full, f, cfg, 1L, lbmi_sampling, memo))
    terms <- lapply(outs, function(o) attr(o, "ij_terms")[[cs$id]])
    expect_identical(names(attr(outs[[1L]], "ij_terms")), cs$id, info = cs$id)
    for (t in terms) {
      expect_length(t$L2, S)
      expect_lt(abs(sum(t$L2)), 1e-12)
      expect_false(t$split)
    }
    n_ch <- .lb_n_chains(lbmi_sampling, full)
    rec <- .lb_ij_total_from_terms(terms, 5L, n_ch)
    expect_true(rec$complete, info = cs$id)
    plain <- get(sprintf("est_%s", cs$plain), mode = "function")(
      adapter_base(), spec, full, 1L, METHOD_REGISTRY[[cs$plain]]$config, 1L,
      lbmi_sampling, memo)
    expect_equal(rec$ij_total_mcse,
                 plain[[sprintf("mcse_%s_ij", cs$plain)]], tolerance = 1e-8,
                 info = cs$id)
    ## Without ij_mcse the row carries no terms.
    o0 <- est(adapter_base(), spec, full, 1L, METHOD_REGISTRY[[cs$id]]$config,
              1L, lbmi_sampling, memo)
    expect_null(attr(o0, "ij_terms"))
  }
})

test_that("a fired integrated MM fold gives split IJ terms equal to its fold MCSE", {
  mu <- lbmi_draws()
  m <- lbmi_matrix(mu)
  rec <- new.env()
  rec$calls <- list()
  local_mocked_bindings(integrated_log_lik_upars = lbmi_ll_upars_mock(rec, mu))
  cfg <- utils::modifyList(LBMI_CFG, list(ij_mcse = TRUE))
  out <- suppressWarnings(est_psis_mm_int_an(
    lbmi_adapter(mu), resolve_model("pupil_group"), lbmi_bundle(length(mu)),
    6L, cfg, 1L, lbmi_sampling, lbmi_memo(m)))
  expect_true(out$mm_psis_mm_int_an_applied)
  tm <- attr(out, "ij_terms")$psis_mm_int_an
  expect_true(tm$split)
  expect_length(tm$L2, length(mu))
  expect_lt(abs(sum(tm$L2)), 1e-10)
  n_ch <- .lb_n_chains(lbmi_sampling, lbmi_bundle(length(mu)))
  one <- .lb_ij_total_from_terms(list(tm), 1L, n_ch)
  expect_identical(one$note, "split by halves")
  expect_equal(one$ij_total_mcse, out$mcse_psis_mm_int_an, tolerance = 1e-12)
})

test_that("the integrated MM configs accept ij_mcse, and it needs all folds", {
  for (id in c("psis_mm_int_an", "psis_mm_int_qu", "psis_mm_int_la",
               "psis_mm_int_la_isc")) {
    entry <- METHOD_REGISTRY[[id]]
    expect_false(entry$config$ij_mcse, info = id)
    expect_false(.lb_needs_all_folds(entry), info = id)
    cfg <- lb_parse_config(sprintf("%s.ij_mcse=TRUE", id))
    entry$config <- utils::modifyList(entry$config, cfg[[id]])
    expect_true(.lb_needs_all_folds(entry), info = id)
  }
})

test_that("the integrated MM estimators refuse a draws-only bundle", {
  full <- lbmi_bundle(100L)
  full$fit <- NULL
  expect_error(est_psis_mm_int_an(adapter_base(), resolve_model("pupil_group"),
                                  full, 1L, list(), 1L, lbmi_sampling,
                                  memo_new()),
               "fit = NULL")
  expect_error(est_psis_mm_int_an(adapter_base(), resolve_model("sleep"), full, 1L,
                                  list(), 1L, lbmi_sampling, memo_new()),
               "fit = NULL")
})

test_that("the registry entries carry the mode and the MM configuration", {
  for (md in c("an", "qu", "la")) {
    e <- METHOD_REGISTRY[[sprintf("psis_mm_int_%s", md)]]
    expect_identical(e$config$mode, md)
    expect_identical(e$fold_kinds, c("loo", "logo"))
    expect_identical(e$requires_program, "int")
    expect_equal(e$config[c("k_threshold", "max_iters", "split", "cov")],
                 list(k_threshold = 0.7, max_iters = 30L, split = TRUE,
                      cov = TRUE))
  }
  ## sleep (LOO) integrates mode `an` only.
  expect_true("psis_mm_int_an" %in% resolve_methods("headline",
                                                    resolve_model("sleep")))
  expect_false("psis_mm_int_qu" %in% resolve_methods("headline",
                                                     resolve_model("sleep")))
  expect_false("psis_mm_int_la" %in%
                 resolve_methods("headline", resolve_model("sleep_group")))
})

test_that("the integrated closures record an error before they re-raise it", {
  ## loo wraps each MM iteration step in try(): without this record, a
  ## failing log-likelihood closure makes MM do nothing, with no error.
  ad <- adapter_base(list(log_density = function(bundle, upars)
    rep(0, nrow(as.matrix(upars)))))
  ll_at <- function(u, mask = NULL) stop("Mismatch between model and fitted_parameters")
  cl <- .lb_mm_int_closures(ad, NULL, ll_at)
  u <- matrix(0, 3, 2)
  expect_equal(cl$n_err(), 0L)
  expect_error(cl$ll_upars(u), "Mismatch")
  expect_error(cl$ll_upars(u), "Mismatch")
  expect_equal(cl$n_err(), 2L)
  expect_match(cl$first_err(), "Mismatch")
  expect_equal(cl$log_prob(u), c(0, 0, 0))
  expect_equal(cl$n_err(), 2L)
})

test_that(".lb_gq_fitted_params gives Stan's column names for the GQ header", {
  ## `.lb_flatten_pars()` names a length-1 vector `b`; Stan names it
  ## `b[1]`. CmdStan's standalone GQ refuses the shorter name.
  fit <- list(metadata = function() list(variables = c(
    "lp__", "b[1]", "Intercept", "L[1,1]", "L[2,1]", "L[1,2]", "L[2,2]",
    "r[1]", "r[2]")))
  con <- matrix(1:16, nrow = 2,
                dimnames = list(NULL, c("b", "Intercept", "L[1,1]", "L[2,1]",
                                        "L[1,2]", "L[2,2]", "r[1]", "r[2]")))
  out <- .lb_gq_fitted_params(fit, con, c("b", "Intercept", "L"))
  expect_equal(posterior::variables(out),
               c("b[1]", "Intercept", "L[1,1]", "L[2,1]", "L[1,2]", "L[2,2]"))
  expect_equal(unname(as.numeric(out[, "b[1]"])), c(1, 2))
  expect_error(.lb_gq_fitted_params(fit, con, "nothing"), "none of the")
  bad <- con[, -1L, drop = FALSE]
  colnames(bad)[1L] <- "b"
  expect_error(.lb_gq_fitted_params(fit, cbind(bad, b = 0), c("b", "Intercept")),
               "has 2 constrained columns")
})

# ── 5. psis_mm_int_la_isc: MM on the corrected column ──────────────────

## The mock of [isc_log_lik_upars()]: the toy log-likelihood of the fold,
## or `ll_fun(fold)` when given. Every closure call is recorded in `rec`
## with the fold, the ISC configuration and the rows.
lbmi_isc_upars_mock <- function(rec, ll_fun = lbmi_ll_at) {
  function(ad, spec, bundle, fold, config = list(), seed = NULL) {
    fold <- as.integer(fold)
    f <- ll_fun(fold)
    function(upars, mask = NULL) {
      rec$calls <- c(rec$calls, list(list(fold = fold, config = config,
                                          u = as.matrix(upars)[, 1L])))
      f(upars, mask)
    }
  }
}

test_that("psis_mm_int_la_isc runs MM on the corrected matrix of psis_int_la_isc", {
  mu <- lbmi_draws()
  m <- lbmi_matrix(mu)
  rec <- new.env()
  rec$calls <- list()
  local_mocked_bindings(
    isc_log_lik_upars = lbmi_isc_upars_mock(rec),
    integrated_log_lik_upars = function(...)
      stop("the isc source must not call the integrate-loo program"))
  ad <- lbmi_adapter(mu)
  spec <- resolve_model("gcse_bb_group")
  full <- lbmi_bundle(length(mu), cell = "gcse_bb_group")
  memo <- memo_new()
  assign("isc_log_lik", m, envir = memo)
  cfg <- utils::modifyList(METHOD_REGISTRY$psis_mm_int_la_isc$config,
                           list(k_threshold = 0.3))
  folds <- seq_along(LBMI_Y)
  out <- lapply(folds, function(f) suppressWarnings(
    est_psis_mm_int_la_isc(ad, spec, full, f, cfg, 1L, lbmi_sampling, memo)))
  ref <- lapply(folds, function(f)
    est_psis_int_la_isc(ad, spec, full, f, METHOD_REGISTRY$psis_int_la_isc$config,
                        1L, lbmi_sampling, memo))
  for (o in out)
    expect_identical(names(o), method_columns("psis_mm_int_la_isc"))
  applied <- vapply(out, function(o) o$mm_psis_mm_int_la_isc_applied,
                    logical(1))
  expect_identical(applied, c(rep(FALSE, 4L), TRUE, TRUE))
  ## Not fired: exactly psis_int_la_isc on the same matrix.
  for (f in 1:4) {
    info <- sprintf("fold %d", f)
    expect_identical(out[[f]]$elpd_psis_mm_int_la_isc,
                     ref[[f]]$elpd_psis_int_la_isc, info = info)
    expect_identical(out[[f]]$mcse_psis_mm_int_la_isc,
                     ref[[f]]$mcse_psis_int_la_isc, info = info)
    expect_identical(out[[f]]$k_psis_mm_int_la_isc,
                     ref[[f]]$k_psis_int_la_isc, info = info)
  }
  ## Fired: finite post-MM values, another elpd, the ISC closure of the
  ## fold with the registry ISC configuration.
  for (f in 5:6) {
    o <- out[[f]]
    expect_true(is.finite(o$elpd_psis_mm_int_la_isc))
    expect_false(identical(o$elpd_psis_mm_int_la_isc,
                           ref[[f]]$elpd_psis_int_la_isc))
    expect_true(is.finite(o$k_w_psis_mm_int_la_isc))
    expect_true(is.finite(o$mcse_psis_mm_int_la_isc))
  }
  expect_setequal(unique(vapply(rec$calls, function(cl) cl$fold, integer(1))),
                  5:6)
  for (cl in rec$calls)
    expect_identical(cl$config, .lb_isc_config(list()))
  ## MM starts from the closure at the original rows.
  for (f in 5:6) {
    first <- Filter(function(cl) identical(cl$fold, f), rec$calls)[[1L]]
    expect_identical(first$u, mu, info = sprintf("fold %d", f))
  }
  keys <- ls(memo)
  expect_length(grep("^psis_mm_int_la_isc_fold[0-9]+_", keys), length(folds))
  expect_length(grep("^psis_mm_int_la_fold", keys), 0L)
})

test_that("psis_mm_int_la_isc refuses a cell without an ISC shell and a draws-only bundle", {
  full <- lbmi_bundle(100L)
  expect_error(est_psis_mm_int_la_isc(adapter_base(),
                                      resolve_model("pupil_group"), full, 1L,
                                      list(), 1L, lbmi_sampling, memo_new()),
               "not available on cell")
  full$fit <- NULL
  expect_error(est_psis_mm_int_la_isc(adapter_base(),
                                      resolve_model("gcse_bb_group"), full, 1L,
                                      list(), 1L, lbmi_sampling, memo_new()),
               "fit = NULL")
  expect_error(isc_log_lik_upars(adapter_base(), "gcse_bb_group", full, 1L),
               "fit is NULL")
  ## An ISC field in the MM config, and a shell without the group
  ## selector.
  full <- lbmi_bundle(100L, cell = "gcse_bb_group")
  expect_error(est_psis_mm_int_la_isc(adapter_base(),
                                      resolve_model("gcse_bb_group"), full, 1L,
                                      list(mis = 32L), 1L, lbmi_sampling,
                                      memo_new()),
               "config\\$mis is an ISC field")
  expect_error(est_psis_mm_int_la_isc(adapter_base(),
                                      resolve_model("verbagg_m1_group"), full,
                                      1L, list(), 1L, lbmi_sampling,
                                      memo_new()),
               "does not declare isc_group")
})

test_that("psis_mm_int_la_isc makes no MM step when the start k is low", {
  ## The closure gives well-behaved values for fold 6 at every row: the
  ## start k is below the threshold, MM makes no step, and the reported
  ## values are the PSIS values of the start call on the original scale.
  mu <- lbmi_draws()
  m <- lbmi_matrix(mu)
  rec <- new.env()
  rec$calls <- list()
  calm <- function(fold) function(u, mask = NULL) {
    v <- lbmi_ll(0, as.matrix(u)[, 1L]) - 1000
    if (!is.null(mask)) v[!mask] <- 0
    v
  }
  local_mocked_bindings(isc_log_lik_upars = lbmi_isc_upars_mock(rec, calm))
  memo <- memo_new()
  assign("isc_log_lik", m, envir = memo)
  cfg <- utils::modifyList(METHOD_REGISTRY$psis_mm_int_la_isc$config,
                           list(k_threshold = 0.3, ij_mcse = TRUE))
  out <- suppressWarnings(est_psis_mm_int_la_isc(
    lbmi_adapter(mu), resolve_model("gcse_bb_group"),
    lbmi_bundle(length(mu), cell = "gcse_bb_group"), 6L, cfg, 1L,
    lbmi_sampling, memo))
  start <- psis_elpd_fold(calm(6L)(cbind(mu = mu)), n_chains = 4L)
  expect_lt(start$k, 0.3)
  expect_true(out$mm_psis_mm_int_la_isc_applied)
  expect_length(rec$calls, 1L)
  expect_equal(out$elpd_psis_mm_int_la_isc, start$elpd, tolerance = 1e-10)
  expect_equal(out$k_w_psis_mm_int_la_isc, start$k, tolerance = 1e-10)
  ## The IJ terms come from the start call (the per-group pass at about
  ## -1000, where exp() underflows without the shift), not from the
  ## first pass in `m`; one fold alone gives its fold MCSE.
  tm <- attr(out, "ij_terms")$psis_mm_int_la_isc
  expect_length(tm$L2, length(mu))
  expect_lt(abs(sum(tm$L2)), 1e-10)
  first <- .lb_infl_mcse(m[, 6L], n_chains = 4L,
                         log_w = .lb_psis_fold_log_weights(
                           psis_elpd_fold(m[, 6L], n_chains = 4L)),
                         keep_infl = TRUE)$infl
  expect_false(isTRUE(all.equal(tm$L2, first)))
  ## One fold alone: the total is the fold MCSE up to the clip of the
  ## fold relESS at 1.
  expect_false(tm$split)
  r1 <- .lb_ij_reff(tm$L2, 4L)
  one <- .lb_ij_total_from_terms(list(tm), 1L, 4L)
  expect_equal(one$ij_total_mcse, sqrt(sum(tm$L2^2) / r1), tolerance = 1e-12)
  expect_equal(out$mcse_psis_mm_int_la_isc,
               sqrt(sum(tm$L2^2) / min(r1, 1)), tolerance = 1e-10)
})

test_that("isc_log_lik_upars corrects the held-out group with the full-fit seed", {
  rec <- new.env()
  local_mocked_bindings(
    n_folds = function(spec, data) 3L,
    isc_standata = function(spec, config, base_standata) {
      rec$standata_group <- config$isc_group
      list()
    },
    .lb_isc_compile = function(path, spec, who, bundle_kind) "model",
    .lb_constrain_draws = function(fit, upars) {
      rec$rows <- nrow(upars)
      upars
    },
    .lb_isc_upars_params = function(fit, con, pars, spec) con,
    .lb_isc_run_gq = function(model, fp_draws, n_chains, sd, cfg, seed,
                              debias, spec, nf, who) {
      rec$seed <- seed
      rec$debias <- debias
      rec$group <- cfg$isc_group
      ## Column g holds 10 * g plus the row value.
      sweep(matrix(fp_draws[, 1L], nrow(fp_draws), nf), 2L, 10 * seq_len(nf),
            "+")
    })
  ad <- adapter_base(list(load_data = function(spec) list(),
                          standata = function(spec, data, train_idx = NULL)
                            list()))
  full <- lbmi_bundle(10L, cell = "gcse_bb_group")
  f <- isc_log_lik_upars(ad, "gcse_bb_group", full, 2L)
  expect_identical(rec$standata_group, 2L)
  v <- f(cbind(mu = c(0.5, 1, 2)), mask = c(TRUE, FALSE, TRUE))
  expect_identical(v, c(20.5, 0, 22))
  expect_identical(rec$rows, 2L)
  expect_identical(rec$group, 2L)
  expect_identical(rec$debias, "log")
  expect_identical(rec$seed,
                   as.integer(seed_for(resolve_model("gcse_bb_group"), 1L,
                                       "full")))
  expect_identical(f(cbind(mu = 1), mask = FALSE), 0)
  expect_error(f(cbind(mu = c(1, 2)), mask = TRUE), "mask has length 1")
  expect_error(isc_log_lik_upars(ad, "gcse_bb_group", full, 4L),
               "outside 1:3")
})

test_that("the full-fit ISC pass has one memo key per configuration", {
  def <- .lb_isc_config(list())
  expect_identical(.lb_isc_full_key(def), "isc_log_lik")
  k32 <- .lb_isc_full_key(.lb_isc_config(list(mis = 32L)))
  expect_match(k32, "^isc_log_lik_cfg_32_")
  expect_false(grepl("fold", k32))
  expect_false(identical(k32, .lb_isc_full_key(.lb_isc_config(list(r = 4L)))))
})

test_that(".lb_isc_upars_params gives the shell's parameter order", {
  ## The fit has the latents `r_1_1` as transformed parameters after the
  ## parameters; the shell declares them as parameters, in its own order.
  fit <- list(metadata = function() list(variables = c(
    "lp__", "b[1]", "Intercept", "z_1[1,1]", "z_1[1,2]", "r_1_1[1]",
    "r_1_1[2]")))
  con <- matrix(1:12, nrow = 2,
                dimnames = list(NULL, c("b", "Intercept", "z_1[1,1]",
                                        "z_1[1,2]", "r_1_1[1]", "r_1_1[2]")))
  spec <- resolve_model("gcse_bb_group")
  out <- .lb_isc_upars_params(fit, con, c("Intercept", "r_1_1", "b"), spec)
  expect_identical(posterior::variables(out),
                   c("Intercept", "r_1_1[1]", "r_1_1[2]", "b[1]"))
  expect_equal(unname(as.numeric(out[, "r_1_1[2]"])), c(11, 12))
  expect_error(.lb_isc_upars_params(fit, con, c("Intercept", "sd_1"), spec),
               "no values for sd_1")
})
