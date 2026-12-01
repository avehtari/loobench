## test-regression-bridge.R --- stored-value regression tests for the
## bridge and brute-force estimators: `.lb_bb_core()`,
## `.lb_mm_mean_transform()`, `est_cvbridge()`, `est_cvbridge_mmall()`,
## `.lb_ij_total_from_terms()`, `est_brute()`,
## `.lb_mcse_log_mean_exp()`, `.lb_mcse_iwmm()`, `.lb_iwmm_k()` and
## `est_brute_mm()`.
##
## Each test computes the output on a fixed input and compares it with
## `_expected/bridge.rds` (relative tolerance 1e-10). See
## `helper-regression.R` and `_expected/make_expected.R`.
##
## Inputs: a synthetic pair of 3-d normals with known normalizing
## constants, behind a stub `CmdStanMCMC` that has `$unconstrain_draws()`,
## `$log_prob()` and `$num_chains()`; and the sleep fixture for
## `est_brute()`.

REG_MODULE <- "bridge"

# ── Synthetic analytic pair ────────────────────────────────────────────

## An unnormalized 3-d normal with a stub `CmdStanMCMC`.
rg_norm_fit <- function(mu, Sigma, S = 4000L, n_chains = 4L, const = 0,
                        seed = 1L) {
  set.seed(seed)
  p <- length(mu)
  u <- matrix(stats::rnorm(S * p), S, p) %*% chol(Sigma)
  u <- sweep(u, 2L, mu, "+")
  colnames(u) <- sprintf("theta%d", seq_len(p))
  prec <- solve(Sigma)
  lp <- function(x) {
    d <- as.numeric(x) - mu
    const - 0.5 * sum(d * (prec %*% d))
  }
  fit <- list(
    unconstrain_draws = function(draws = NULL, format = NULL)
      posterior::as_draws_matrix(u),
    log_prob = function(unconstrained_variables, jacobian = TRUE)
      lp(unconstrained_variables),
    num_chains = function() n_chains)
  class(fit) <- "CmdStanMCMC"
  list(fit = fit, upars = u, n_chains = n_chains)
}

rg_norm_bundle <- function(nf, target = "full", log_lik = NULL) {
  draws <- posterior::as_draws_matrix(nf$upars)
  fit_bundle(fit = nf$fit, model = NULL, standata = list(N = 1L),
             draws = draws, log_lik = log_lik,
             diag = list(init_kind = "random", n_divergent = 0,
                         n_max_treedepth = 0, min_ebfmi = 1.2),
             meta = list(cell = "sleep", rep_id = 1L, target = target,
                         S = posterior::ndraws(draws), seed = 1L))
}

## The fold posterior is shifted and slightly wider than the full-data
## posterior, as a leave-one-out posterior is.
rg_pair <- function(S = 4000L, shift = 0.35) {
  sig_f <- matrix(c(1.0, 0.3, 0.1,
                    0.3, 0.8, 0.2,
                    0.1, 0.2, 1.4), 3L, 3L)
  sig_l <- matrix(c(1.2, 0.25, 0.1,
                    0.25, 0.9, 0.15,
                    0.1, 0.15, 1.5), 3L, 3L)
  list(full = rg_norm_fit(c(0, 1, -0.5), sig_f, S = S, const = 3.5,
                          seed = 11L),
       fold = rg_norm_fit(c(0, 1, -0.5) + shift, sig_l, S = S, const = -2.25,
                          seed = 12L))
}

## An adapter whose `fit_fold()` returns a prepared bundle, so no
## sampler runs.
rg_pair_adapter <- function(fold_bundle, n_obs = 4L, log_lik_upars = NULL) {
  ov <- list(
    load_data = function(spec) list(data = data.frame(i = seq_len(n_obs))),
    fit_fold = function(spec, rep_id, fold, sampling, data = NULL) fold_bundle)
  if (!is.null(log_lik_upars)) ov$log_lik_upars <- log_lik_upars
  adapter_base(ov)
}

rg_sampling4 <- list(chains = 4L)

## A normal likelihood of one held-out observation `y` with mean `u[, 1]`
## and scale `exp(u[, 2])`.
rg_toy_loglik <- function(u, y) stats::dnorm(y, u[, 1L], exp(u[, 2L]),
                                             log = TRUE)

# ── 1. The bridge core ─────────────────────────────────────────────────

test_that(".lb_bb_core gives the stored bridge estimate and influences", {
  set.seed(7L)
  ## A visible mean gap and a wide spread, so that the iteration takes
  ## several steps and the ESS corrections have an effect.
  l1 <- stats::rnorm(3000, 1.2, 0.8)
  l2 <- stats::rnorm(2500, -0.4, 1.1)
  out <- .lb_bb_core(l1, l2, return_influence = TRUE)
  expect_regression(out$elpd, REG_MODULE, "core_elpd")
  ## `core_mcse` holds the log-normal form; `core_mcse_delta` the default.
  expect_regression(out$mcse_lognormal, REG_MODULE, "core_mcse")
  expect_regression(out$mcse, REG_MODULE, "core_mcse_delta")
  expect_regression(out$gap, REG_MODULE, "core_gap")
  expect_regression(out$tier_gap, REG_MODULE, "core_tier_gap")
  expect_regression(as.integer(out$n_iter), REG_MODULE, "core_n_iter")
  expect_regression(out$ess_numi, REG_MODULE, "core_ess_numi")
  expect_regression(out$ess_deni, REG_MODULE, "core_ess_deni")
  expect_regression(out$influence$L1, REG_MODULE, "core_influence_L1")
  expect_regression(out$influence$L2, REG_MODULE, "core_influence_L2")
  ## Both influence vectors sum to zero by construction.
  expect_equal(sum(out$influence$L1), 0, tolerance = 1e-8)
  expect_equal(sum(out$influence$L2), 0, tolerance = 1e-8)
})

test_that("a disjoint pair does not converge and gives NA with the disjoint tier", {
  ## The log-scale iteration is defined at any gap, but without overlap
  ## it does not reach the fixed point; the tier is a diagnostic.
  set.seed(3L)
  l1 <- stats::rnorm(500, 900, 1)
  l2 <- stats::rnorm(500, 0, 1)
  out <- .lb_bb_core(l1, l2)
  expect_true(is.na(out$elpd))
  expect_identical(out$tier_gap, "disjoint")
  expect_match(out$error, "not converged")
  expect_true(.lb_bridge_suspect(out, LB_BRIDGE_DEFAULTS))
  expect_regression(out$gap, REG_MODULE, "disjoint_gap")
})

# ── 2. The MM-mean proposal ────────────────────────────────────────────

test_that(".lb_mm_mean_transform gives the stored translation", {
  p <- rg_pair(S = 500L)
  tr <- .lb_mm_mean_transform(p$full$upars, p$fold$upars)
  expect_regression(tr$delta, REG_MODULE, "mm_mean_delta")
  expect_identical(tr$log_jac, 0)
  expect_regression(tr$forward(p$full$upars), REG_MODULE, "mm_mean_forward")
  expect_regression(tr$backward(p$fold$upars), REG_MODULE, "mm_mean_backward")
  ## A translation onto the target mean: the shifted proposal and the
  ## target have the same mean.
  expect_equal(colMeans(tr$forward(p$full$upars)), colMeans(p$fold$upars),
               tolerance = 1e-12)
})

# ── 3. est_cvbridge / est_cvbridge_mmall end to end ────────────────────

test_that("est_cvbridge and est_cvbridge_mmall give the stored rows", {
  p <- rg_pair(S = 2000L)
  full <- rg_norm_bundle(p$full)
  fold <- rg_norm_bundle(p$fold, target = 1L)
  ad <- rg_pair_adapter(fold)
  spec <- resolve_model("sleep")
  memo <- memo_new()
  bb <- est_cvbridge(ad, spec, full, 1L, list(), 1L, rg_sampling4, memo)
  mm <- est_cvbridge_mmall(ad, spec, full, 1L, list(), 1L, rg_sampling4, memo)
  expect_identical(names(bb), method_columns("cvbridge"))
  expect_identical(names(mm), method_columns("cvbridge_mmall"))
  expect_regression(as.list(bb), REG_MODULE, "est_cvbridge")
  expect_regression(as.list(mm), REG_MODULE, "est_cvbridge_mmall")
  ## On this clean pair the plain bridge is good, so no rescue.
  expect_false(mm$mm_cvbridge_mmall_applied)
})

# ── 4. The rep-level IJ assembly ───────────────────────────────────────

test_that(".lb_ij_total_from_terms gives the stored cell-total MCSE", {
  set.seed(21L)
  terms <- lapply(1:3, function(i) {
    l2 <- stats::rnorm(400)
    list(L2 = l2 - mean(l2), l1ss = 0.01 * i)
  })
  rec <- .lb_ij_total_from_terms(terms, n_folds = 3L, n_chains_full = 4L)
  expect_true(rec$complete)
  expect_identical(rec$n_fold_ij, 3L)
  expect_regression(rec$ij_total_mcse, REG_MODULE, "ij_total_mcse")
  ## The documented assembly: shared part over r_eff plus the refit part.
  psi <- Reduce(`+`, lapply(terms, `[[`, "L2"))
  rp <- .lb_ij_reff(psi, 4L)
  if (!is.finite(rp) || rp <= 0) rp <- 1
  mine <- sqrt(sum(psi^2) / rp + sum(vapply(terms, `[[`, numeric(1), "l1ss")))
  expect_equal(rec$ij_total_mcse, mine, tolerance = 1e-12)
})

# ── 5. brute on the sleep fixture ────────────────────────────────

test_that("est_brute gives the stored rows on the sleep fixture", {
  path <- reg_fixture_path("sleep", 1000)
  skip_if_not(file.exists(path),
              "sleep fixture not fetched; see tests/fixtures/README.md")
  fx <- load_fixture(path)
  spec <- resolve_model("sleep")
  ## The brms adapter's physical bound, so that the truncGPD columns get
  ## a finite `p_max`.
  ad <- adapter_base(list(
    load_data = function(spec) list(data = data.frame(i = seq_len(fx$n_obs))),
    fit_fold = function(spec, rep_id, fold, sampling, data = NULL)
      fx$folds[[as.character(fold)]],
    p_bound = function(bundle, obs_idx) .lb_brms_p_bound(bundle, obs_idx)))
  for (f in 1:3) {
    out <- est_brute(ad, spec, fx$full, f, list(), fx$rep_id,
                           fx$sampling, memo_new())
    expect_identical(names(out), method_columns("brute"))
    expect_regression(as.list(out), REG_MODULE,
                      sprintf("est_brute_sleep_fold%d", f))
  }
})

test_that(".lb_mcse_log_mean_exp gives the stored MCSEs", {
  set.seed(5L)
  lls <- list(stats::rnorm(2000, -3, 0.4),
              stats::rnorm(2000, -1, 1.5),
              -abs(stats::rt(2000, df = 2.5)) - 2)
  ## The `mcse_lme_*` keys hold the log-normal form, the
  ## `mcse_lme_delta_*` keys the default delta form.
  for (i in seq_along(lls)) {
    for (n_ch in c(4L, 1L)) {
      expect_regression(.lb_mcse_log_mean_exp(lls[[i]], n_ch,
                                              form = "lognormal"),
                        REG_MODULE, sprintf("mcse_lme_case%d_chains%d", i, n_ch))
      expect_regression(.lb_mcse_log_mean_exp(lls[[i]], n_ch), REG_MODULE,
                        sprintf("mcse_lme_delta_case%d_chains%d", i, n_ch))
    }
  }
  expect_true(is.na(.lb_mcse_log_mean_exp(c(1, NA, 3), 1L)))
  expect_true(is.na(.lb_mcse_log_mean_exp(numeric(0), 1L)))
})

# ── 6. brute_mmraw ──────────────────────────────────────────────────

test_that(".lb_mcse_iwmm and .lb_iwmm_k give the stored values", {
  skip_if_not_installed("iwmm")
  p <- rg_pair(S = 800L)
  y <- 1.4
  ll_at <- function(upars) rg_toy_loglik(as.matrix(upars), y)
  lp <- function(draws, ...) apply(as.matrix(draws), 1L, function(x)
    p$fold$fit$log_prob(unconstrained_variables = x))
  ## `moment_match(split = TRUE)` draws random numbers: fix the seed.
  set.seed(101L)
  res <- iwmm::moment_match(
    p$fold$upars, log_prob_prop_fun = lp,
    expectation_fun = function(draws, ...) matrix(ll_at(draws), ncol = 1L),
    log_expectation_fun = TRUE, k_threshold = 0.5, cov_transform = TRUE,
    split = TRUE)
  expect_regression(.lb_mcse_iwmm(res, ll_at, 4L, form = "lognormal"),
                    REG_MODULE, "mcse_iwmm")
  expect_regression(.lb_mcse_iwmm(res, ll_at, 4L), REG_MODULE,
                    "mcse_iwmm_delta")
  ## `res` comes from the split step, so the production form is the one
  ## with `split = TRUE`. On this toy the halves differ little, so the two
  ## values are close; test-est-bridge.R checks the split form on halves
  ## that differ.
  expect_regression(.lb_mcse_iwmm(res, ll_at, 4L, split = TRUE), REG_MODULE,
                    "mcse_iwmm_delta_split")
  expect_regression(.lb_iwmm_k(res, "pareto_k"), REG_MODULE, "iwmm_k")
  expect_regression(.lb_iwmm_k(res, "pareto_kf"), REG_MODULE, "iwmm_kf")
  expect_regression(log(as.numeric(res$expectation)), REG_MODULE,
                    "iwmm_log_expectation")
})

test_that(".lb_mcse_iwmm does not change under a constant shift", {
  set.seed(7L)
  s_draws <- 4000L
  ll <- rnorm(s_draws, -2, 1.5)
  res <- list(draws = matrix(rnorm(2L * s_draws), s_draws, 2L),
              log_weights = rnorm(s_draws, 0, 0.3))
  m0 <- .lb_mcse_iwmm(res, function(d) ll, 4L)
  expect_true(is.finite(m0) && m0 > 0)
  ## A fold with an elpd far below -354: exp() underflows without the
  ## rescaling.
  for (s in c(-400, -800, 300))
    expect_equal(.lb_mcse_iwmm(res, function(d) ll + s, 4L), m0,
                 tolerance = 1e-10, label = sprintf("shift %g", s))
  res_w <- res
  res_w$log_weights <- res$log_weights - 900
  expect_equal(.lb_mcse_iwmm(res_w, function(d) ll, 4L), m0, tolerance = 1e-10)
  expect_true(is.na(.lb_mcse_iwmm(res, function(d) c(NA, ll[-1L]), 4L)))
})

test_that("est_brute_mm gives the stored row", {
  skip_if_not_installed("iwmm")
  p <- rg_pair(S = 800L)
  y <- 1.4
  ll_mat <- matrix(rg_toy_loglik(p$fold$upars, y), ncol = 1L)
  fold <- rg_norm_bundle(p$fold, target = 1L, log_lik = ll_mat)
  ## The full bundle has its log-likelihood, so that the hybrid bound is
  ## finite.
  full <- rg_norm_bundle(p$full,
                         log_lik = matrix(rg_toy_loglik(p$full$upars, y),
                                          ncol = 1L))
  ad <- rg_pair_adapter(fold, n_obs = 1L,
                        log_lik_upars = function(bundle, obs_idx)
                          function(upars, sum_obs = TRUE)
                            rg_toy_loglik(as.matrix(upars), y))
  spec <- resolve_model("sleep")
  ## `bias_gate = -1`: `|bias| > -1` holds for every finite predictor, so
  ## the moment-matching step always runs.
  cfg <- list(bias_gate = -1)
  set.seed(202L)
  out <- est_brute_mm(ad, spec, full, 1L, cfg, 1L, rg_sampling4,
                      memo_new())
  expect_identical(names(out), method_columns("brute_mm"))
  expect_true(is.finite(out$bias_jensen_truncgpd_brute_mmraw))
  expect_regression(as.list(out), REG_MODULE, "est_brute_mm")
  ## The relESS column of the post-MM pair is `(mcse_sdiv / mcse)^2`.
  expect_true(is.finite(out$rel_ess_truncgpd_brute_mmraw))
  expect_equal(out$rel_ess_truncgpd_brute_mmraw,
               (out$mcse_truncgpd_brute_mmraw_sdiv / out$mcse_truncgpd_brute_mmraw)^2,
               tolerance = 1e-12)
})

test_that("the estimators write the fold IJ MCSE of their component", {
  ## `mcse_<id>_ijfold` equals the one-fold IJ total of the IJ terms that
  ## `ij_mcse = TRUE` attaches, and it does not depend on `ij_mcse`.
  p <- rg_pair(S = 2000L)
  full <- rg_norm_bundle(p$full)
  fold <- rg_norm_bundle(p$fold, target = 1L)
  ad <- rg_pair_adapter(fold)
  spec <- resolve_model("sleep")
  n_full <- .lb_n_chains(rg_sampling4, full)
  bb1 <- est_cvbridge(ad, spec, full, 1L, list(ij_mcse = TRUE), 1L,
                      rg_sampling4, memo_new())
  bb0 <- est_cvbridge(ad, spec, full, 1L, list(), 1L, rg_sampling4, memo_new())
  terms <- attr(bb1, "ij_terms")
  for (id in c("cvbridge", "cvbridge_mmall")) {
    tot <- .lb_ij_total_from_terms(list(terms[[id]]), 1L, n_full)
    col <- sprintf("mcse_%s_ijfold", id)
    got <- if (id == "cvbridge") bb1[[col]] else
      est_cvbridge_mmall(ad, spec, full, 1L, list(ij_mcse = TRUE), 1L,
                         rg_sampling4, memo_new())[[col]]
    expect_equal(got, tot$ij_total_mcse, tolerance = 1e-12, info = id)
  }
  expect_equal(bb0$mcse_cvbridge_ijfold, bb1$mcse_cvbridge_ijfold,
               tolerance = 1e-12)
})
