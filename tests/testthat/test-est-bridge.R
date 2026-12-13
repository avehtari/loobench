## test-est-bridge.R --- `cvbridge`, `cvbridge_mmall`, `brute` and
## `brute_mmraw`.
##
## 1. Synthetic analytic pair. Two 3-d normals with known normalizing
##    constants represent the full-data and the fold posterior. A
##    stub `CmdStanMCMC` exposes `$unconstrain_draws()`, `$log_prob()`
##    and `$num_chains()`, which is the interface that
##    `adapter_base()$log_density()` uses. So `est_cvbridge()` runs with
##    no CmdStan and no compile, and `elpd` has a closed form
##    (`log Z_full - log Z_fold`).
##
## 2. The sleep fixture. `est_brute()` on folds 1 to 3 is the
##    log-mean-exp of the fold refit's held-out log-likelihood.
##
## Not tested here: `est_cvbridge` on a fixture. A fixture is
## draws-only (`fit = NULL`) and the bridge needs `log_prob()` at draws
## the sampler did not make, on both fits. The test asserts that this path
## fails with a clear message; the bridge on real fits needs CmdStan.

# ── Synthetic analytic pair ────────────────────────────────────────────

## An unnormalized 3-d normal with a stub `CmdStanMCMC`. `log_z` is the
## exact log normalizing constant, so the bridge has an analytic target.
lb_norm_fit <- function(mu, Sigma, S = 4000L, n_chains = 4L, const = 0,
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
  list(fit = fit, upars = u, n_chains = n_chains,
       log_z = const + 0.5 * (p * log(2 * pi) + log(det(Sigma))))
}

lb_norm_bundle <- function(nf, target = "full", log_lik = NULL) {
  draws <- posterior::as_draws_matrix(nf$upars)
  fit_bundle(fit = nf$fit, model = NULL, standata = list(N = 1L),
             draws = draws, log_lik = log_lik,
             diag = list(init_kind = "random", n_divergent = 0,
                         n_max_treedepth = 0, min_ebfmi = 1.2),
             meta = list(cell = "sleep", rep_id = 1L, target = target,
                         S = posterior::ndraws(draws), seed = 1L))
}

## The pair the bridge tests use: the fold posterior is shifted and
## slightly wider, as a leave-one-out posterior is.
lb_pair <- function(S = 4000L, shift = 0.35) {
  sig_f <- matrix(c(1.0, 0.3, 0.1,
                    0.3, 0.8, 0.2,
                    0.1, 0.2, 1.4), 3L, 3L)
  sig_l <- matrix(c(1.2, 0.25, 0.1,
                    0.25, 0.9, 0.15,
                    0.1, 0.15, 1.5), 3L, 3L)
  list(full = lb_norm_fit(c(0, 1, -0.5), sig_f, S = S, const = 3.5, seed = 11L),
       fold = lb_norm_fit(c(0, 1, -0.5) + shift, sig_l, S = S, const = -2.25,
                          seed = 12L))
}

## An adapter whose `fit_fold()` returns a prepared bundle, so no
## sampler runs. `load_data()` returns a one-column frame of the right
## height, which is all `fold_obs()` reads for a LOO cell.
lb_pair_adapter <- function(fold_bundle, n_obs = 4L, log_lik_upars = NULL) {
  ov <- list(
    load_data = function(spec) list(data = data.frame(i = seq_len(n_obs))),
    fit_fold = function(spec, rep_id, fold, sampling, data = NULL) fold_bundle)
  if (!is.null(log_lik_upars)) ov$log_lik_upars <- log_lik_upars
  adapter_base(ov)
}

lb_sampling4 <- list(chains = 4L)

# ── 1. The bridge core ─────────────────────────────────────────────────

test_that(".lb_bb_core recovers the analytic log-Z ratio", {
  p <- lb_pair(S = 4000L)
  lp_full <- function(u) apply(u, 1L, function(x)
    p$full$fit$log_prob(unconstrained_variables = x))
  lp_fold <- function(u) apply(u, 1L, function(x)
    p$fold$fit$log_prob(unconstrained_variables = x))
  q22 <- lp_full(p$full$upars)
  q11 <- lp_fold(p$fold$upars)
  q21 <- lp_fold(p$full$upars)
  q12 <- lp_full(p$fold$upars)
  r <- .lb_bb_core(q11 - q12, q21 - q22)
  truth <- p$full$log_z - p$fold$log_z
  expect_true(is.finite(r$mcse) && r$mcse > 0)
  expect_lt(abs(r$elpd - truth), 5 * r$mcse)
  expect_identical(r$tier_gap, "ok")
  expect_true(r$converged)
})

## A frozen copy of the linear-scale iteration that `.lb_bb_core()` used
## before the log-scale form: `exp(l - lstar)`, drop of non-finite terms
## in the first `drop_t` iterations, error after. The log-scale core must
## give the same estimate wherever this one is finite.
lb_bb_core_linear <- function(l1, l2, tol = 1e-7, maxiter = 1000L,
                              drop_t = 3L) {
  lstar <- stats::median(l1)
  ess <- function(x) {
    v <- tryCatch(as.numeric(posterior::ess_mean(x)),
                  error = function(e) length(x))
    if (!is.finite(v) || v <= 0) length(x) else v
  }
  e1 <- ess(l1)
  e2 <- ess(l2)
  s1 <- e1 / (e1 + e2)
  s2 <- e2 / (e1 + e2)
  fail <- function(t) list(elpd = NA_real_, mcse = NA_real_, n_iter = t)
  r <- 1
  n_iter <- 0L
  for (t in seq_len(maxiter)) {
    n_iter <- t
    numi <- exp(l2 - lstar) / (s1 * exp(l2 - lstar) + s2 * r)
    deni <- 1 / (s1 * exp(l1 - lstar) + s2 * r)
    okn <- is.finite(numi)
    okd <- is.finite(deni)
    if (t <= drop_t) {
      r_new <- mean(numi[okn]) / mean(deni[okd])
    } else {
      if (!all(okn) || !all(okd)) return(fail(t))
      r_new <- mean(numi) / mean(deni)
    }
    if (!is.finite(r_new) || r_new <= 0) return(fail(t))
    if (abs(log(r_new) - log(r)) < tol) {
      r <- r_new
      break
    }
    r <- r_new
  }
  en <- ess(numi)
  ed <- ess(deni)
  mn <- mean(numi)
  md <- mean(deni)
  ## Each side's relative variance divided by its own draw count.
  var_r <- (mn^2 / md^2) *
    (stats::var(numi) / en / mn^2 + stats::var(deni) / ed / md^2)
  list(elpd = -(log(r) + lstar), mcse = sqrt(log(1 + var_r / r^2)),
       n_iter = n_iter)
}

test_that("the log-scale core equals the linear-scale core on finite cases", {
  set.seed(41L)
  cases <- list(
    list(l1 = stats::rnorm(3000, 1.2, 0.8), l2 = stats::rnorm(2500, -0.4, 1.1)),
    list(l1 = stats::rnorm(2000, 5, 2), l2 = stats::rnorm(2000, -5, 3)),
    list(l1 = 2 + stats::rt(3000, 3), l2 = -2 + 1.5 * stats::rt(3000, 3)),
    list(l1 = stats::rnorm(1000, 20, 4), l2 = stats::rnorm(1500, -20, 6)))
  n_conv <- 0L
  for (cs in cases) for (shift in c(0, 700, -700)) {
    l1 <- cs$l1 + shift
    l2 <- cs$l2 + shift
    new <- .lb_bb_core(l1, l2)
    old <- lb_bb_core_linear(l1, l2)
    expect_true(is.finite(old$elpd))
    if (old$n_iter < 1000L) {
      n_conv <- n_conv + 1L
      ## A common shift c of both log-ratios moves elpd by -c, in both cores.
      expect_equal(new$elpd, old$elpd, tolerance = 1e-12)
      ## The copy of the linear-scale core has the log-normal MCSE
      ## form with the expected derivative (`mean(d)`). It differs from
      ## the log-normal form of `mcse_meand` by the rounding of
      ## log(1 + x) against log1p(x).
      expect_equal(sqrt(log1p(new$mcse_meand^2)), old$mcse, tolerance = 1e-9)
      ## The default MCSE is the delta form of the same relative
      ## variance: mcse^2 = expm1(mcse_lognormal^2).
      expect_equal(new$mcse, sqrt(expm1(new$mcse_lognormal^2)),
                   tolerance = 1e-12)
      expect_gte(new$mcse, new$mcse_lognormal)
      expect_identical(as.integer(new$n_iter), as.integer(old$n_iter))
    } else {
      ## The linear core reported a value without convergence; the
      ## log-scale core reports NA.
      expect_true(is.na(new$elpd))
      expect_match(new$error, "not converged")
    }
  }
  expect_gte(n_conv, 6L)
})

test_that("the log-scale core is finite where the linear-scale core overflowed", {
  ## Three proposal-side log-ratios more than 709 nats above `lstar`:
  ## `exp()` overflows, the linear core drops them in iterations 1 to 3
  ## and then fails. The log-scale terms are bounded by 1 / s1.
  set.seed(42L)
  l1 <- stats::rnorm(2000)
  l2 <- c(stats::rnorm(1997), 800, 850, 900)
  old <- lb_bb_core_linear(l1, l2)
  expect_true(is.na(old$elpd))
  new <- .lb_bb_core(l1, l2)
  expect_true(is.finite(new$elpd))
  expect_true(is.finite(new$mcse))
  expect_identical(new$n_drop_numi, 0L)
})

test_that("the log-scale core accepts l2 = -Inf and rejects other non-finite input", {
  set.seed(43L)
  l1 <- stats::rnorm(2000, 0.5, 1)
  l2 <- stats::rnorm(2000, -0.5, 1)
  base <- .lb_bb_core(l1, l2)
  l2_inf <- l2
  l2_inf[c(3L, 70L, 1500L)] <- -Inf
  out <- .lb_bb_core(l1, l2_inf)
  expect_true(is.finite(out$elpd))
  expect_true(is.na(out$error))
  ## Three zero terms out of 2000 move the estimate by about 3 / 2000
  ## of the numerator mean, far less than 0.05 nat.
  expect_lt(abs(out$elpd - base$elpd), 0.05)
  bad <- l2
  bad[5L] <- NaN
  expect_match(.lb_bb_core(l1, bad)$error, "non-finite log-ratio")
  bad[5L] <- Inf
  expect_match(.lb_bb_core(l1, bad)$error, "non-finite log-ratio")
  bad <- l1
  bad[5L] <- -Inf
  expect_match(.lb_bb_core(bad, l2)$error, "non-finite log-ratio")
})

test_that("n_chains1 and iid2 change only the ESS rule", {
  set.seed(44L)
  l1 <- stats::rnorm(4000, 1, 1)
  l2 <- stats::rnorm(3000, 0, 1)
  def <- .lb_bb_core(l1, l2)
  expect_identical(.lb_bb_core(l1, l2, n_chains1 = 1L, iid2 = FALSE), def)
  iid <- .lb_bb_core(l1, l2, iid2 = TRUE)
  expect_identical(iid$ess_numi, 3000L)
  ch <- .lb_bb_core(l1, l2, n_chains1 = 4L)
  expect_true(is.finite(ch$elpd))
  expect_equal(.lb_bb_ess(l1, 4L),
               as.numeric(posterior::ess_mean(matrix(l1, ncol = 4L))))
  expect_identical(.lb_bb_ess(c(1, 1, 1)), 3L)
})

# ── 2. The MM-mean proposal ────────────────────────────────────────────

test_that("a parameter-dimension mismatch names the weights = 0 trick", {
  expect_error(.lb_mm_mean_transform(matrix(0, 4, 3), matrix(0, 4, 2)),
               "weights = 0 trick")
})

# ── 3. est_cvbridge / est_cvbridge_mmall end to end ────────────────────

test_that("the bridge run is shared: one fold refit, six log_prob passes", {
  p <- lb_pair(S = 400L)
  full <- lb_norm_bundle(p$full)
  fold <- lb_norm_bundle(p$fold, target = 1L)
  refits <- 0L
  ad <- adapter_base(list(
    load_data = function(spec) list(data = data.frame(i = 1:4)),
    fit_fold = function(spec, rep_id, fold_id, sampling, data = NULL) {
      refits <<- refits + 1L
      fold
    }))
  spec <- resolve_model("sleep")
  memo <- memo_new()
  est_cvbridge(ad, spec, full, 2L, list(), 1L, lb_sampling4, memo)
  est_cvbridge_mmall(ad, spec, full, 2L, list(), 1L, lb_sampling4, memo)
  expect_identical(refits, 1L)
  expect_true(memo_has(memo, "fold_refit_2"))
})

test_that("a draws-only bundle fails with one message naming the fit", {
  p <- lb_pair(S = 200L)
  full <- lb_norm_bundle(p$full)
  fold <- lb_norm_bundle(p$fold, target = 1L)
  spec <- resolve_model("sleep")
  full_nofit <- full
  full_nofit$fit <- NULL
  expect_error(est_cvbridge(lb_pair_adapter(fold), spec, full_nofit, 1L, list(),
                           1L, lb_sampling4, memo_new()),
               "full-data bundle has no fit object")
  fold_nofit <- fold
  fold_nofit$fit <- NULL
  expect_error(est_cvbridge(lb_pair_adapter(fold_nofit), spec, full, 1L, list(),
                           1L, lb_sampling4, memo_new()),
               "fold bundle has no fit object")
})

test_that("the rescue gate is the {mcse, gap} pair of REFERENCES.md §2.3", {
  cfg <- .lb_bridge_config(list())
  ok <- list(elpd = -2, mcse = 0.05, gap = 3)
  expect_false(.lb_bridge_suspect(ok, cfg))
  expect_true(.lb_bridge_suspect(utils::modifyList(ok, list(elpd = NA_real_)), cfg))
  expect_true(.lb_bridge_suspect(utils::modifyList(ok, list(mcse = 0.3)), cfg))
  expect_true(.lb_bridge_suspect(utils::modifyList(ok, list(gap = 50.1)), cfg))
  expect_false(.lb_bridge_suspect(utils::modifyList(ok, list(gap = 50)), cfg))
  ## A failed bridge (all NA) always rescues.
  expect_true(.lb_bridge_suspect(.lb_bridge_err("boom"), cfg))
})

test_that("the bridge trust rule reads the delta MCSE, not the log-normal one", {
  ## A fold whose delta MCSE is at or above 0.3 and whose log-normal MCSE
  ## is below 0.3: the estimator rule and the audit rule both flag it.
  ## The `mean(d)` form gives the needed MCSE size on these draws; the
  ## test concerns the column that the rule reads, not the form.
  set.seed(4L)
  l1 <- stats::rnorm(70, 4, 2)
  l2 <- stats::rnorm(70, -4, 2)
  bb <- suppressWarnings(.lb_bb_core(l1, l2, mcse_form = "mean_d"))
  expect_gte(bb$mcse, 0.3)
  expect_lt(bb$mcse_lognormal, 0.3)
  expect_lte(bb$gap, 50)
  expect_true(is.finite(bb$elpd))
  expect_true(.lb_bridge_suspect(bb, LB_BRIDGE_DEFAULTS))
  df <- data.frame(elpd_cvbridge = bb$elpd, mcse_cvbridge = bb$mcse,
                   mcse_cvbridge_lognormal = bb$mcse_lognormal,
                   gap_cvbridge = bb$gap)
  expect_true(.lb_cvbridge_mm_suspect(df, gate = 0.3, gap_wide = 50))
  ## With the log-normal value in the MCSE column the audit rule would
  ## not fire.
  df$mcse_cvbridge <- bb$mcse_lognormal
  expect_false(.lb_cvbridge_mm_suspect(df, gate = 0.3, gap_wide = 50))
})

# ── 3b. The bridge entry points that R/est_integrated.R calls ──────────

test_that("the cvbridge_marg seam gets the same numbers as est_cvbridge", {
  ## `est_cvbridge_marg()` calls
  ## `.lb_cvbridge_run()` / `.lb_cvbridge_mmall_run()` directly. There
  ## is no name-resolution layer (`.lb_int_bridge_fn()` plus
  ## `.lb_int_bridge_call()`, matching arguments against `formals()`):
  ## this test checks that those names are absent, and checks the two
  ## exported-to-the-package entry points.
  ns <- ls(asNamespace("loobench"), all.names = TRUE)
  expect_true(".lb_cvbridge_run" %in% ns)
  expect_true(".lb_cvbridge_mmall_run" %in% ns)
  expect_false(".lb_int_bridge_fn" %in% ns)
  expect_false(".lb_int_bridge_call" %in% ns)
  expect_false(".LB_BRIDGE_CORE_NAMES" %in% ns)
  p <- lb_pair(S = 600L)
  full <- lb_norm_bundle(p$full)
  fold <- lb_norm_bundle(p$fold, target = 1L)
  ad <- lb_pair_adapter(fold)
  a <- .lb_cvbridge_run(full, fold, ad)
  b <- .lb_cvbridge_mmall_run(full, fold, ad, mm_mode = "mean")
  spec <- resolve_model("sleep")
  memo <- memo_new()
  bb <- est_cvbridge(ad, spec, full, 1L, list(), 1L, lb_sampling4, memo)
  bm <- est_cvbridge_mmall(ad, spec, full, 1L, list(), 1L, lb_sampling4, memo)
  expect_equal(a$elpd, bb$elpd_cvbridge, tolerance = 1e-12)
  expect_equal(a$mcse, bb$mcse_cvbridge, tolerance = 1e-12)
  expect_equal(a$gap, bb$gap_cvbridge, tolerance = 1e-12)
  expect_equal(b$elpd, bm$elpd_cvbridge_mmall, tolerance = 1e-12)
  expect_equal(b$mcse, bm$mcse_cvbridge_mmall, tolerance = 1e-12)
  ## The log-normal variant columns, and the delta relation of the pair.
  expect_equal(a$mcse_lognormal, bb$mcse_cvbridge_lognormal, tolerance = 1e-12)
  expect_equal(b$mcse_lognormal, bm$mcse_cvbridge_mmall_lognormal,
               tolerance = 1e-12)
  expect_equal(bb$mcse_cvbridge, sqrt(expm1(bb$mcse_cvbridge_lognormal^2)),
               tolerance = 1e-12)
  expect_error(.lb_cvbridge_mmall_run(full, fold, ad, mm_mode = "cov"),
               "is not implemented")
})

test_that("the MM bridge direction maps a Stan domain exception to -Inf", {
  ## The MM translation moves a draw of the full fit past a parameter
  ## boundary of the fold target. Stan raises a domain exception there.
  ## The plain direction evaluates the same two targets at the original
  ## draws, so it stays finite.
  p <- lb_pair(S = 600L)
  thr <- max(c(p$full$upars[, 1L], p$fold$upars[, 1L])) + 0.01
  base_lp <- p$fold$fit$log_prob
  p$fold$fit$log_prob <- function(unconstrained_variables, jacobian = TRUE) {
    if (unconstrained_variables[1L] > thr)
      stop("Exception: normal_lpdf: Scale parameter is 0, but must be positive!")
    base_lp(unconstrained_variables, jacobian)
  }
  full <- lb_norm_bundle(p$full)
  fold <- lb_norm_bundle(p$fold, target = 1L)
  ad <- lb_pair_adapter(fold)
  expect_true(is.finite(.lb_cvbridge_run(full, fold, ad)$elpd))
  mm <- .lb_cvbridge_mmall_run(full, fold, ad, mm_mode = "mean")
  expect_true(is.finite(mm$elpd))
  expect_true(is.finite(mm$mcse))
  ## An error that is not a domain exception reaches the caller.
  p$fold$fit$log_prob <- function(unconstrained_variables, jacobian = TRUE) {
    if (unconstrained_variables[1L] > thr) stop("log density failed")
    base_lp(unconstrained_variables, jacobian)
  }
  fold2 <- lb_norm_bundle(p$fold, target = 1L)
  expect_error(.lb_cvbridge_mmall_run(full, fold2, lb_pair_adapter(fold2),
                                      mm_mode = "mean"),
               "log density failed")
})

# ── 4. The IJ per-fold terms ───────────────────────────────────────────

test_that("config$ij_mcse attaches per-fold IJ terms for both arms", {
  p <- lb_pair(S = 400L)
  full <- lb_norm_bundle(p$full)
  fold <- lb_norm_bundle(p$fold, target = 1L)
  ad <- lb_pair_adapter(fold)
  spec <- resolve_model("sleep")
  off <- est_cvbridge(ad, spec, full, 1L, list(), 1L, lb_sampling4, memo_new())
  expect_null(attr(off, "ij_terms"))
  on <- est_cvbridge(ad, spec, full, 1L, list(ij_mcse = TRUE), 1L, lb_sampling4,
                    memo_new())
  tm <- attr(on, "ij_terms")
  expect_identical(names(tm), c("cvbridge", "cvbridge_mmall", "cvbridge_mm"))
  expect_identical(length(tm$cvbridge$L2), 400L)
  expect_true(is.finite(tm$cvbridge$l1ss) && tm$cvbridge$l1ss > 0)
  ## The columns are untouched by the flag.
  expect_identical(names(on), method_columns("cvbridge"))
  expect_equal(on$elpd_cvbridge, off$elpd_cvbridge, tolerance = 1e-12)
})

test_that("the cvbridge_mm IJ terms follow the bridge trust rule", {
  p <- lb_pair(S = 400L)
  full <- lb_norm_bundle(p$full)
  fold <- lb_norm_bundle(p$fold, target = 1L)
  ad <- lb_pair_adapter(fold)
  spec <- resolve_model("sleep")
  run <- function(cfg) {
    out <- est_cvbridge(ad, spec, full, 1L, cfg, 1L, lb_sampling4, memo_new())
    list(out = out, tm = attr(out, "ij_terms"))
  }
  ## The fixture fold is clean: the composite takes the plain terms.
  clean <- run(list(ij_mcse = TRUE))
  expect_false(.lb_bridge_suspect(list(elpd = clean$out$elpd_cvbridge,
                                       mcse = clean$out$mcse_cvbridge,
                                       gap = clean$out$gap_cvbridge),
                                  .lb_bridge_config(list())))
  ## The selected terms, plus the `rescued` field that records the
  ## choice for a reader of the sidecar.
  expect_identical(clean$tm$cvbridge_mm[c("L2", "l1ss")], clean$tm$cvbridge)
  expect_identical(clean$tm$cvbridge_mm$rescued, FALSE)
  ## A gate of 0 makes every fold suspect: the composite takes the MM terms.
  resc <- run(list(ij_mcse = TRUE, mcse_gate = 0))
  expect_identical(resc$tm$cvbridge_mm[c("L2", "l1ss")],
                   resc$tm$cvbridge_mmall)
  expect_identical(resc$tm$cvbridge_mm$rescued, TRUE)
  expect_false(identical(resc$tm$cvbridge_mmall, resc$tm$cvbridge))
  ## The two plain records carry no choice.
  expect_null(resc$tm$cvbridge$rescued)
})

test_that("config$ij_draws keeps the per-draw record of both components", {
  p <- lb_pair(S = 400L)
  full <- lb_norm_bundle(p$full)
  fold <- lb_norm_bundle(p$fold, target = 1L)
  ad <- lb_pair_adapter(fold)
  spec <- resolve_model("sleep")
  run <- function(cfg)
    est_cvbridge(ad, spec, full, 1L, cfg, 1L, lb_sampling4, memo_new())
  base <- run(list(ij_mcse = TRUE))
  on <- run(list(ij_mcse = TRUE, ij_draws = TRUE))
  tb <- attr(base, "ij_terms")
  tm <- attr(on, "ij_terms")
  ## Without the key there is no record.
  expect_null(tb$cvbridge$draws)
  expect_null(tb$cvbridge_mmall$draws)
  ## The columns and the terms of the total do not change.
  expect_equal(unclass(on), unclass(base), ignore_attr = TRUE)
  for (id in names(tm))
    expect_identical(tm[[id]][c("L2", "l1ss")], tb[[id]][c("L2", "l1ss")])
  ## The composite is a copy of one component and keeps no record.
  expect_null(tm$cvbridge_mm$draws)
  for (id in c("cvbridge", "cvbridge_mmall")) {
    d <- tm[[id]]$draws
    expect_identical(names(d), c("l1", "l2", "n_chains_loo", "delta",
                                 "batch"))
    expect_length(d$l1, 400L)
    expect_length(d$l2, 400L)
    expect_identical(d$n_chains_loo, 4L)
    ## The inputs give the terms again: a reader can recompute them.
    re <- .lb_ij_fold_terms(.lb_bb_core(d$l1, d$l2, return_influence = TRUE),
                            d$n_chains_loo)
    expect_equal(re$L2, tm[[id]]$L2, tolerance = 1e-12)
    expect_equal(re$l1ss, tm[[id]]$l1ss, tolerance = 1e-12)
  }
  ## The plain component has no shift; the MM component has one per
  ## unconstrained parameter.
  expect_null(tm$cvbridge$draws$delta)
  expect_length(tm$cvbridge_mmall$draws$delta, ncol(ad$unconstrain(full)))
  expect_false(identical(tm$cvbridge$draws$l2, tm$cvbridge_mmall$draws$l2))
})

test_that(".lb_ij_fold_terms keeps the record only on request", {
  set.seed(58L)
  l1 <- stats::rnorm(300, 1, 0.5)
  l2 <- stats::rnorm(500, -1, 0.6)
  r <- .lb_bb_core(l1, l2, return_influence = TRUE)
  off <- .lb_ij_fold_terms(r, 2L)
  on <- .lb_ij_fold_terms(r, 2L, draws = TRUE)
  expect_identical(names(off), c("L2", "l1ss"))
  expect_identical(on[c("L2", "l1ss")], off)
  expect_identical(on$draws$l1, l1)
  expect_identical(on$draws$l2, l2)
  expect_identical(on$draws$n_chains_loo, 2L)
  expect_null(on$draws$delta)
  expect_null(.lb_ij_fold_terms(.lb_bridge_err("x"), 2L, draws = TRUE))
})

test_that("the MM block-shift record repeats the MM inputs per block", {
  p <- lb_pair(S = 400L)
  full <- lb_norm_bundle(p$full)
  fold <- lb_norm_bundle(p$fold, target = 1L)
  ad <- lb_pair_adapter(fold)
  qs <- .lb_bridge_qs(ad, full, fold)
  mm <- .lb_bridge_arm_mm(qs, list(), TRUE)
  expect_null(mm$batch)
  ## One block is the whole MM procedure: the inputs of the estimate.
  b1 <- .lb_mm_batch_inputs(qs, 1L)
  expect_equal(b1$l1, mm$influence$l1, tolerance = 1e-12)
  expect_equal(b1$l2, mm$influence$l2, tolerance = 1e-12)
  expect_equal(b1$delta[1L, ], mm$delta, tolerance = 1e-12)
  ## Eight blocks: block k has the shift of the means of block k.
  b8 <- .lb_mm_batch_inputs(qs, 8L)
  expect_identical(b8$K, 8L)
  expect_identical(b8$blocks_full, rep(50L, 8L))
  expect_identical(dim(b8$delta), c(8L, ncol(qs$upars_full)))
  k3 <- 101:150
  d3 <- colMeans(qs$upars_loo[k3, , drop = FALSE]) -
    colMeans(qs$upars_full[k3, , drop = FALSE])
  expect_equal(unname(b8$delta[3L, ]), unname(d3), tolerance = 1e-12)
  u <- sweep(qs$upars_full[k3, , drop = FALSE], 2L, d3, "+")
  expect_equal(b8$l2[k3], qs$lp_loo(u) - qs$q22[k3], tolerance = 1e-10)
  expect_false(isTRUE(all.equal(b8$l2, b1$l2)))
  expect_error(.lb_mm_batch_inputs(qs, 300L), "too few draws")
  ## Through the estimator: the MM record has the blocks, the plain one
  ## has none, and the estimate does not change.
  run <- function(cfg)
    est_cvbridge(ad, resolve_model("sleep"), full, 1L, cfg, 1L,
                 lb_sampling4, memo_new())
  on <- run(list(ij_mcse = TRUE, ij_draws = TRUE))
  off <- run(list(ij_mcse = TRUE))
  tm <- attr(on, "ij_terms")
  t0 <- attr(off, "ij_terms")
  bt <- tm$cvbridge_mmall$draws$batch
  expect_identical(names(bt), sprintf("K%d", LB_IJ_DRAWS_BATCHES))
  expect_identical(unname(vapply(bt, `[[`, integer(1), "K")),
                   LB_IJ_DRAWS_BATCHES)
  expect_null(tm$cvbridge$draws$batch)
  expect_equal(unclass(on), unclass(off), ignore_attr = TRUE)
  ## The IJ terms of the totals do not change.
  for (id in names(tm))
    expect_identical(tm[[id]][c("L2", "l1ss")], t0[[id]][c("L2", "l1ss")])
})

## A bridge pair without a fit: normal log densities in two dimensions,
## with different draw counts on the two sides.
lb_fake_qs <- function(n1, n2, fail_after = Inf) {
  withr::local_seed(61L)
  lp <- function(mu) function(u) -0.5 * rowSums(sweep(u, 2L, mu)^2)
  calls <- 0L
  lp_full <- lp(c(0, 0))
  lp_loo <- lp(c(0.3, -0.2))
  up_full <- matrix(stats::rnorm(2 * n2), n2, 2,
                    dimnames = list(NULL, c("a", "b")))
  up_loo <- sweep(matrix(stats::rnorm(2 * n1), n1, 2,
                         dimnames = list(NULL, c("a", "b"))), 2L,
                  c(0.3, -0.2), "+")
  list(upars_full = up_full, upars_loo = up_loo, lp_full = lp_full,
       lp_loo = lp_loo, lp_loo_mm = lp_loo,
       lp_full_mm = function(u) {
         calls <<- calls + 1L
         if (calls > fail_after) stop("stub log density failure")
         lp_full(u)
       },
       q22 = lp_full(up_full), q11 = lp_loo(up_loo), error = NULL)
}

test_that("the block-shift record handles unequal sides and failures", {
  qs <- lb_fake_qs(n1 = 403L, n2 = 400L)
  b <- .lb_mm_batch_inputs(qs, 4L)
  expect_identical(b$blocks_loo, c(100L, 101L, 101L, 101L))
  expect_identical(b$blocks_full, rep(100L, 4L))
  expect_length(b$l1, 403L)
  expect_length(b$l2, 400L)
  ## Block 2 of the refit side: draws 101 to 201, shifted back by the
  ## shift of block 2.
  i1 <- 101:201
  i2 <- 101:200
  d2 <- colMeans(qs$upars_loo[i1, ]) - colMeans(qs$upars_full[i2, ])
  expect_equal(b$delta[2L, ], d2, tolerance = 1e-12)
  expect_equal(b$l1[i1],
               qs$q11[i1] - qs$lp_full(sweep(qs$upars_loo[i1, ], 2L, d2)),
               tolerance = 1e-12)
  ## A log density that fails in the block passes: no record for that
  ## block count, the estimate stays. The main MM pass makes one call.
  q2 <- lb_fake_qs(n1 = 403L, n2 = 400L, fail_after = 1L)
  r_ok <- .lb_bridge_arm_mm(lb_fake_qs(403L, 400L), list(), TRUE,
                            batches = c(4L, 8L))
  out <- utils::capture.output(
    r_f <- .lb_bridge_arm_mm(q2, list(), TRUE, batches = c(4L, 8L)))
  expect_true(any(grepl("block-shift record K = 4 not made", out)))
  expect_true(any(grepl("block-shift record K = 8 not made", out)))
  expect_identical(names(r_ok$batch), c("K4", "K8"))
  expect_length(r_f$batch, 0L)
  expect_equal(r_f$elpd, r_ok$elpd, tolerance = 1e-12)
  ## The sidecar names a component with missing block-shift records.
  rec <- function(b) list(cvbridge_mmall = list(draws = list(l1 = 1,
                                                             batch = b)))
  side_of <- function(b1, b2)
    .lb_ij_draws_sidecar(list(`1` = rec(b1), `2` = rec(b2)),
                         list(id = "x"), 1L, 400L, 2L, 1:2, 4L)
  side <- side_of(r_ok$batch, list())
  expect_identical(names(side$methods), "cvbridge_mmall")
  expect_identical(side$incomplete, "cvbridge_mmall batch 1/2 folds")
  ## The same block count missing on every fold, and every block count
  ## missing on every fold, are noted too; complete records give no note.
  k4 <- r_ok$batch["K4"]
  expect_identical(side_of(k4, k4)$incomplete,
                   "cvbridge_mmall batch 0/2 folds")
  expect_identical(side_of(list(), list())$incomplete,
                   "cvbridge_mmall batch 0/2 folds")
  expect_length(side_of(r_ok$batch, r_ok$batch)$incomplete, 0L)
  expect_length(side_of(NULL, NULL)$incomplete, 0L)
})

# ── 5. brute: the sleep fixture ──────────────────────────────────

## `fixture_path()` defaults to `tests/fixtures`, which is relative to
## the package root; `test_dir()` runs in `tests/testthat`. Resolve it
## through `test_path()`, or every fixture test skips silently.
lb_fixture_dir <- function() {
  d <- testthat::test_path("..", "fixtures")
  if (dir.exists(d)) d else file.path("tests", "fixtures")
}

lb_sleep_fixture_path <- fixture_path("sleep", 1000, dir = lb_fixture_dir())

test_that("est_brute is log-mean-exp of the fold refit's log_lik", {
  skip_if_not(file.exists(lb_sleep_fixture_path),
              "sleep fixture not fetched; see tests/fixtures/README.md")
  fx <- load_fixture(lb_sleep_fixture_path)
  spec <- resolve_model("sleep")
  ad <- adapter_base(list(
    load_data = function(spec) list(data = data.frame(i = seq_len(fx$n_obs))),
    fit_fold = function(spec, rep_id, fold, sampling, data = NULL)
      fx$folds[[as.character(fold)]]))
  for (f in 1:3) {
    fb <- fx$folds[[as.character(f)]]
    obs <- fx$fold_obs[[as.character(f)]]
    expect_identical(as.integer(obs), as.integer(f))       # LOO fold id
    ll <- as.numeric(fb$log_lik[, obs])
    want <- matrixStats::logSumExp(ll) - log(length(ll))
    out <- est_brute(ad, spec, fx$full, f, list(), fx$rep_id,
                           fx$sampling, memo_new())
    expect_identical(names(out), method_columns("brute"))
    expect_equal(out$elpd_brute, want, tolerance = 1e-14,
                 info = sprintf("fold %d", f))
    expect_true(is.finite(out$mcse_brute) && out$mcse_brute > 0)
    ## The three diagnostic columns (`METHODS.md` §7.1, §10.2).
    ## `k_brute` is the Pareto-k of the raw held-out likelihood;
    ## the truncGPD pair is the Pareto-corrected MCSE and the
    ## leading-order Jensen bias, which is negative by construction
    ## (`bias = -mcse_log^2 / 2`).
    expect_equal(out$k_brute, pareto_k(exp(ll - max(ll))),
                 tolerance = 1e-12, info = sprintf("fold %d k", f))
    expect_true(is.finite(out$mcse_truncgpd_brute) &&
                  out$mcse_truncgpd_brute > 0,
                info = sprintf("fold %d mcse_truncgpd", f))
    expect_true(out$bias_jensen_truncgpd_brute < 0,
                info = sprintf("fold %d bias_jensen", f))
    expect_equal(out$bias_jensen_truncgpd_brute,
                 -out$mcse_truncgpd_brute^2 / 2, tolerance = 1e-12,
                 info = sprintf("fold %d bias identity", f))
  }
})

test_that("a drop-rows fold bundle is refused, not silently mis-indexed", {
  ## A fold bundle that drops the held-out rows renumbers the log_lik
  ## columns; reading `obs` from them would return a neighbor's score.
  S <- 200L
  draws <- posterior::as_draws_matrix(matrix(stats::rnorm(S * 2), S, 2))
  sd <- list(N = 3L)
  attr(sd, "lb_train_idx") <- c(2L, 3L, 4L)
  fold <- fit_bundle(NULL, NULL, sd, draws, matrix(stats::rnorm(S * 3), S, 3),
                     diag = list(init_kind = "random", n_divergent = 0,
                                 n_max_treedepth = 0, min_ebfmi = 1.2),
                     meta = list(cell = "phase3", rep_id = 1L, target = 1L,
                                 S = S, seed = 1L))
  ad <- adapter_base(list(
    load_data = function(spec) list(N = 4L, y = stats::rnorm(4)),
    n_obs = function(spec, data) 4L,
    fit_fold = function(spec, rep_id, f, sampling, data = NULL) fold))
  expect_error(est_brute(ad, resolve_model("phase3"), fold, 1L, list(),
                               1L, lb_sampling4, memo_new()),
               "dropped the held-out rows")
})

# ── 6. brute_mmraw: the IWMM parts ──────────────────────────────────

## A one-parameter normal likelihood at unconstrained rows: the held-out
## observation `y` with mean `u[, 1]` and scale `exp(u[, 2])`. Used as
## both the bundle's `log_lik` column and the `log_lik_upars` closure, so
## the two are consistent by construction.
lb_toy_loglik <- function(u, y) stats::dnorm(y, u[, 1L], exp(u[, 2L]),
                                             log = TRUE)

test_that("a fold where the moment-matching trigger does not fire passes through to brute", {
  p <- lb_pair(S = 800L)
  y <- 1.4
  ll_mat <- matrix(lb_toy_loglik(p$fold$upars, y), ncol = 1L)
  fold <- lb_norm_bundle(p$fold, target = 1L, log_lik = ll_mat)
  full <- lb_norm_bundle(p$full)
  ## No `log_lik_upars` member: if the trigger fired, the call would fail.
  ad <- lb_pair_adapter(fold, n_obs = 1L)
  spec <- resolve_model("sleep")
  memo <- memo_new()
  bf <- est_brute(ad, spec, full, 1L, list(), 1L, lb_sampling4, memo)
  ## Both trigger thresholds at Inf switch the MM rescue off: the trigger
  ## fires on no fold.
  mm <- est_brute_mm(ad, spec, full, 1L,
                     list(bias_gate = Inf, k_gate = Inf), 1L,
                     lb_sampling4, memo)
  expect_false(mm$mm_brute_mm_applied)
  expect_identical(mm$elpd_brute_mm, bf$elpd_brute)
  expect_identical(mm$elpd_brute_mmraw, bf$elpd_brute)
  expect_identical(mm$mcse_brute_mmraw, bf$mcse_brute)
  ## No MM ran, so the post-MM truncGPD columns are NA (a
  ## passthrough row carries none); the audit composes these folds from
  ## the `brute` columns.
  expect_true(is.na(mm$bias_jensen_truncgpd_brute_mmraw))
  expect_true(is.na(mm$mcse_truncgpd_brute_mmraw))
  expect_true(is.na(mm$k_truncgpd_brute_mmraw))
  expect_true(is.na(mm$rel_ess_truncgpd_brute_mmraw))
  ## The relESS column of `brute` is `(mcse_sdiv / mcse)^2`.
  expect_true(is.finite(bf$rel_ess_truncgpd_brute))
  expect_equal(bf$rel_ess_truncgpd_brute,
               (bf$mcse_truncgpd_brute_sdiv / bf$mcse_truncgpd_brute)^2,
               tolerance = 1e-12)
  ## The passthrough reports the pre-MM diagnostic.
  expect_equal(mm$k_brute_mmraw, .lb_bf_fold(ad, spec, 1L, 1L,
                                                lb_sampling4, memo)$k,
               tolerance = 1e-12)
})

test_that("brute_mm uses the relESS by halves after the iwmm split step", {
  p <- lb_pair(S = 800L)
  y <- 1.4
  ll_mat <- matrix(lb_toy_loglik(p$fold$upars, y), ncol = 1L)
  fold <- lb_norm_bundle(p$fold, target = 1L, log_lik = ll_mat)
  full <- lb_norm_bundle(p$full,
                         log_lik = matrix(lb_toy_loglik(p$full$upars, y),
                                          ncol = 1L))
  ad <- lb_pair_adapter(fold, n_obs = 1L,
                        log_lik_upars = function(bundle, obs_idx)
                          function(upars, sum_obs = TRUE)
                            lb_toy_loglik(as.matrix(upars), y))
  spec <- resolve_model("sleep")
  ## A fixed result of the split step: the two halves of the draws come
  ## from two proposals (shifted means, different weights), so their mean
  ## influences differ.
  S <- nrow(p$fold$upars)
  half2 <- seq_len(S)[-seq_len(S / 2)]
  draws <- p$fold$upars
  draws[, 2L] <- 0.1 * draws[, 2L]
  draws[half2, 1L] <- draws[half2, 1L] + 1.5
  set.seed(5L)
  lw <- c(stats::rnorm(S / 2, 0, 0.2), stats::rnorm(S / 2, 0.8, 0.2))
  lw <- lw - matrixStats::logSumExp(lw)
  ll <- lb_toy_loglik(draws, y)
  res <- list(draws = draws, log_weights = lw,
              expectation = exp(matrixStats::logSumExp(lw + ll)),
              diagnostics = list(pareto_k = 0.3, pareto_kf = 0.3))
  ll_at <- function(u) lb_toy_loglik(as.matrix(u), y)
  run_with <- function(split) {
    testthat::local_mocked_bindings(
      .lb_iwmm_run = function(...) list(res = res, split = split,
                                        error = NA_character_))
    est_brute_mm(ad, spec, full, 1L, list(bias_gate = -1), 1L,
                 lb_sampling4, memo_new())
  }
  sp <- run_with(TRUE)
  no <- run_with(FALSE)
  expect_equal(sp$mcse_brute_mmraw,
               .lb_mcse_iwmm(res, ll_at, 4L, split = TRUE), tolerance = 1e-12)
  expect_equal(no$mcse_brute_mmraw, .lb_mcse_iwmm(res, ll_at, 4L),
               tolerance = 1e-12)
  expect_lt(sp$mcse_brute_mmraw, no$mcse_brute_mmraw)
  expect_equal(sp$rel_ess_truncgpd_brute_mmraw,
               .lb_truncgpd_rel_ess(ll, 4L, log_w = lw, split = TRUE),
               tolerance = 1e-12)
  expect_gt(sp$rel_ess_truncgpd_brute_mmraw, no$rel_ess_truncgpd_brute_mmraw)
  ## The elpd and the log-normal variant do not depend on the split flag.
  expect_identical(sp$elpd_brute_mmraw, no$elpd_brute_mmraw)
  expect_identical(sp$mcse_brute_mmraw_lognormal, no$mcse_brute_mmraw_lognormal)
})

test_that(".lb_iwmm_run reports the accepted split value", {
  skip_if_not_installed("iwmm")
  p <- lb_pair(S = 800L)
  y <- 1.4
  ll_at <- function(u) lb_toy_loglik(as.matrix(u), y)
  lp <- function(draws, ...) apply(as.matrix(draws), 1L, function(x)
    p$fold$fit$log_prob(unconstrained_variables = x))
  cfg <- list(k_threshold = 0.5, cov_transform = TRUE, split = c(TRUE, FALSE))
  set.seed(101L)
  expect_true(.lb_iwmm_run(p$fold$upars, lp, ll_at, cfg)$split)
  cfg$split <- FALSE
  set.seed(101L)
  r <- .lb_iwmm_run(p$fold$upars, lp, ll_at, cfg)
  expect_false(is.null(r$res))
  expect_false(r$split)
})

test_that("the memoized brute-force fold keeps its bounds for the draws sidecar", {
  p <- lb_pair(S = 800L)
  y <- 1.4
  ll_fold <- matrix(lb_toy_loglik(p$fold$upars, y), ncol = 1L)
  ll_full <- matrix(lb_toy_loglik(p$full$upars, y), ncol = 1L)
  fold_b <- lb_norm_bundle(p$fold, target = 1L, log_lik = ll_fold)
  full <- lb_norm_bundle(p$full, log_lik = ll_full)
  ad <- adapter_base(list(
    load_data = function(spec) list(data = data.frame(i = 1L)),
    fit_fold = function(spec, rep_id, fold, sampling, data = NULL) fold_b,
    p_bound = function(bundle, obs) 0.7))
  spec <- resolve_model("sleep")
  memo <- memo_new()
  est_brute(ad, spec, full, 1L, list(), 1L, lb_sampling4, memo)
  r <- get("brute_fold1", envir = memo)
  expect_equal(r$p_max, 0.7)
  expect_equal(r$p_max_full, exp(max(ll_full)))
  d <- .lb_fold_draws(ad, spec, full, 1L, memo, 4L)
  expect_equal(d$log_lik_full, as.numeric(ll_full))
  expect_equal(d$brute$log_lik, as.numeric(ll_fold))
  expect_equal(d$brute$p_max, 0.7)
  expect_equal(d$brute$p_max_full, exp(max(ll_full)))
  ## The hybrid bound of the stored values gives the stored predictor:
  ## the plain-S fit is the `_sdiv` value, and the relESS of the stored
  ## log-likelihood gives the default value.
  tg <- truncgpd_mcse(d$brute$log_lik, p_max = d$brute$p_max,
                      p_max_alt = .lb_hybrid_bound(d$brute$p_max,
                                                   d$brute$p_max_full))
  expect_equal(tg$bias_jensen_truncgpd_hybrid,
               r$bias_truncgpd_hybrid_sdiv, tolerance = 1e-12)
  expect_equal(tg$bias_jensen_truncgpd_hybrid /
                 .lb_truncgpd_rel_ess(d$brute$log_lik, r$n_chains),
               r$bias_truncgpd_hybrid, tolerance = 1e-12)
})

test_that("the moment-matching trigger reads the two stored columns", {
  ## The trigger (`METHODS.md` §7.2):
  ##   fire <=> |bias_jensen_truncgpd_brute_hybrid| > 1 OR k_brute > 1
  ## A trigger on `k > 0.7` alone is not used: it fires unnecessarily on
  ## the `0.7 < k <= 1` folds the truncGPD correction quantifies as safe.
  cfg <- .lb_bf_config(list())
  expect_equal(cfg$bias_gate, 1)
  expect_equal(cfg$k_gate, 1)
  ## The bias input is the hybrid-bound predictor (`METHODS.md` §10.2);
  ## the physical one is ignored.
  base <- function(bias, k) list(bias_truncgpd_hybrid = bias,
                                 bias_truncgpd = -99, k = k)
  ## Neither condition: no fire, also at k = 0.9, where a trigger on
  ## `k > 0.7` alone would fire.
  expect_false(.lb_bf_mm_trigger(base(-0.2, 0.9), cfg))
  expect_false(.lb_bf_mm_trigger(base(-0.99, 0.99), cfg))
  ## The bias condition alone, at a low k.
  expect_true(.lb_bf_mm_trigger(base(-1.01, 0.1), cfg))
  ## It is on the absolute value: the predictor is normally negative.
  expect_true(.lb_bf_mm_trigger(base(1.5, 0.1), cfg))
  ## The k condition alone, at a small bias. This is the condition that
  ## escalates extreme-tail folds independently of the predictor, whose
  ## magnitude is only rank-reliable at extreme k.
  expect_true(.lb_bf_mm_trigger(base(-0.01, 1.01), cfg))
  ## Neither threshold is inclusive.
  expect_false(.lb_bf_mm_trigger(base(-1, 1), cfg))
  ## A missing input contributes FALSE on its own side; both missing
  ## never fires, and the plain brute value is then reported.
  expect_true(.lb_bf_mm_trigger(base(NA_real_, 2), cfg))
  expect_true(.lb_bf_mm_trigger(base(-3, NA_real_), cfg))
  expect_false(.lb_bf_mm_trigger(base(NA_real_, NA_real_), cfg))
  expect_false(.lb_bf_mm_trigger(base(NULL, NULL), cfg))
  ## The two test settings the file uses.
  expect_true(.lb_bf_mm_trigger(base(-0.01, 0.01),
                                .lb_bf_config(list(bias_gate = -1))))
  expect_false(.lb_bf_mm_trigger(base(-99, 99),
                                 .lb_bf_config(list(bias_gate = Inf,
                                                    k_gate = Inf))))
  ## `loo_kf` is not a `brute_mmraw` registry parameter; it is
  ## this module's default and only the post-MM check uses it.
  expect_equal(cfg$loo_kf, 0.7)
})

## An autocorrelated held-out log-likelihood vector of 4 chain-major
## chains: relESS about 0.65, a hybrid ESS bias below -1 and an `_sdiv`
## bias above -1.
lb_relss_case <- function() {
  set.seed(1L)
  ll <- 2.8 * as.numeric(stats::arima.sim(list(ar = 0.97), 4000L))
  list(ll = ll, p_max_full = 2 * exp(max(ll)))
}

test_that("the brute truncGPD pair divides by S relESS; _sdiv divides by S", {
  cs <- lb_relss_case()
  st <- .lb_bf_vector_stats(cs$ll, 4L, p_max = Inf, p_max_full = cs$p_max_full)
  ## relESS, computed independently: the by-chain ESS of the likelihood
  ## values (the influence of a plain mean is linear in them), clipped.
  g <- exp(cs$ll - max(cs$ll))
  r <- posterior::ess_basic(matrix(g, ncol = 4L)) / length(g)
  r <- max(min(r, 1), 1e-3)
  expect_equal(st$rel_ess, r, tolerance = 1e-10)
  expect_lt(r, 1)
  ## The default MCSE is the `_sdiv` MCSE times 1 / sqrt(relESS), and the
  ## default bias is the `_sdiv` bias divided by relESS.
  expect_equal(st$mcse_truncgpd_hybrid, st$mcse_truncgpd_hybrid_sdiv / sqrt(r),
               tolerance = 1e-12)
  expect_equal(st$bias_truncgpd_hybrid, st$bias_truncgpd_hybrid_sdiv / r,
               tolerance = 1e-12)
  expect_equal(st$mcse_truncgpd, st$mcse_truncgpd_sdiv / sqrt(r),
               tolerance = 1e-12)
  expect_equal(st$bias_truncgpd, st$bias_truncgpd_sdiv / r, tolerance = 1e-12)
  ## The relESS column of a method: `(mcse_sdiv / mcse)^2`.
  cols <- .lb_bf_int_columns(st, "brute_int_an")
  expect_equal(cols$rel_ess_truncgpd_brute_int_an, r, tolerance = 1e-10)
  for (b in c("", "_hybrid"))
    expect_equal(cols$rel_ess_truncgpd_brute_int_an,
                 (cols[[sprintf("mcse_truncgpd_brute_int_an%s_sdiv", b)]] /
                    cols[[sprintf("mcse_truncgpd_brute_int_an%s", b)]])^2,
                 tolerance = 1e-12)
  ## The `_sdiv` pair is the plain-S truncGPD pair, and the default pair
  ## is `truncgpd_mcse(r_eff = relESS)`.
  hb <- .lb_hybrid_bound(Inf, cs$p_max_full)
  d1 <- truncgpd_mcse(cs$ll, p_max = Inf, p_max_alt = hb)
  dr <- truncgpd_mcse(cs$ll, p_max = Inf, p_max_alt = hb, r_eff = r)
  expect_identical(st$mcse_truncgpd_hybrid_sdiv, d1$mcse_truncgpd_hybrid)
  expect_identical(st$bias_truncgpd_hybrid_sdiv, d1$bias_jensen_truncgpd_hybrid)
  expect_equal(st$mcse_truncgpd_hybrid, dr$mcse_truncgpd_hybrid, tolerance = 1e-12)
  expect_equal(st$bias_truncgpd_hybrid, dr$bias_jensen_truncgpd_hybrid,
               tolerance = 1e-12)
  ## `r_eff` changes no other field.
  expect_identical(dr$k_truncgpd, d1$k_truncgpd)
  expect_identical(dr$tau_eff_hybrid, d1$tau_eff_hybrid)
  expect_identical(dr$bias_jensen_higher_truncgpd_hybrid,
                   d1$bias_jensen_higher_truncgpd_hybrid)
  expect_error(truncgpd_mcse(cs$ll, r_eff = 0), "r_eff")
  ## A chain count that does not divide S gives one chain.
  expect_equal(.lb_truncgpd_rel_ess(cs$ll[-1L], 4L),
               .lb_truncgpd_rel_ess(cs$ll[-1L], 1L), tolerance = 1e-15)
})

test_that("the moment-matching trigger reads the ESS bias, not the _sdiv bias", {
  ## On this fold only the ESS bias is beyond the bias gate. With the k
  ## condition off, the trigger fires on the bias condition alone.
  cs <- lb_relss_case()
  st <- .lb_bf_vector_stats(cs$ll, 4L, p_max = Inf, p_max_full = cs$p_max_full)
  expect_lt(st$bias_truncgpd_hybrid, -1)
  expect_gt(st$bias_truncgpd_hybrid_sdiv, -1)
  cfg <- .lb_bf_config(list(k_gate = Inf))
  expect_true(.lb_bf_mm_trigger(st, cfg))
  ## The same fold with the `_sdiv` value in the default field does not
  ## fire.
  st_s <- utils::modifyList(st, list(bias_truncgpd_hybrid =
                                       st$bias_truncgpd_hybrid_sdiv))
  expect_false(.lb_bf_mm_trigger(st_s, cfg))
  ## The audit re-derivation reads the default column of a frame.
  df <- data.frame(bias_jensen_truncgpd_brute_hybrid = st$bias_truncgpd_hybrid,
                   bias_jensen_truncgpd_brute_hybrid_sdiv =
                     st$bias_truncgpd_hybrid_sdiv,
                   k_brute = 0.5)
  expect_true(.lb_au_brute_mm_trigger(df)$fired)
  expect_null(METHOD_REGISTRY$brute_mm$config$loo_kf)
  expect_null(METHOD_REGISTRY$brute_mm$config$mm_gate)
})

test_that("the brute_mm gate is trigger AND post-MM safety", {
  cfg <- .lb_bf_config(list())
  fired <- function(k_w, k_F) list(status = "fired", k_w = k_w, k_F = k_F,
                                   base = list(k = 3))
  expect_true(.lb_bf_mm_applied(fired(0.9, 0.4), cfg))
  ## The transform did not make the tail lighter: revert (on roaches, such
  ## a fold can be off by -13 nat).
  expect_false(.lb_bf_mm_applied(fired(0.9, 1.31), cfg))
  expect_false(.lb_bf_mm_applied(fired(0.9, NA_real_), cfg))
  expect_false(.lb_bf_mm_applied(list(status = "not_fired",
                                      base = list(k = 0.2)), cfg))
  expect_false(.lb_bf_mm_applied(list(status = "failed",
                                      base = list(k = 3)), cfg))
  ## The reported k: max(k_w, k_F) when MM ran, the pre-MM k otherwise.
  expect_equal(.lb_bf_mm_reported_k(fired(0.9, 1.31)), 1.31)
  expect_equal(.lb_bf_mm_reported_k(fired(0.9, NA_real_)), 0.9)
  expect_equal(.lb_bf_mm_reported_k(list(status = "not_fired",
                                         base = list(k = 0.2))), 0.2)
})

# ── The d_check fold MCSE ───────────────────────────────────────────────

test_that("the d_check MCSE is the IJ fold variance of the bridge", {
  ## With the ESS correction of each side, `mcse^2` equals the IJ
  ## variance from the influences of `.lb_bridge_influence()`; the
  ## factor (S - 1) / S comes from `var()` against a plain sum of squares.
  set.seed(51L)
  cases <- list(
    list(l1 = stats::rnorm(3000, 1.2, 0.8), l2 = stats::rnorm(2500, -0.4, 1.1)),
    list(l1 = stats::rnorm(2000, 3, 2), l2 = stats::rnorm(2000, -3, 2.5)))
  for (cs in cases) {
    r <- .lb_bb_core(cs$l1, cs$l2, return_influence = TRUE)
    inf <- r$influence
    n2 <- length(inf$L2)
    n1 <- length(inf$L1)
    ij <- sum(inf$L1^2) * n1 / (n1 - 1) * n1 / r$ess_deni +
      sum(inf$L2^2) * n2 / (n2 - 1) * n2 / r$ess_numi
    expect_equal(r$mcse^2, ij, tolerance = 1e-6)
    expect_equal(r$mcse, r$mcse_meand / r$dcheck_ratio, tolerance = 1e-12)
    expect_true(is.finite(r$mcse))
    expect_equal(r$mcse, sqrt(expm1(r$mcse_lognormal^2)), tolerance = 1e-12)
  }
})

test_that("the d_check ratio is near 1 for exact densities and positive", {
  set.seed(52L)
  lt <- function(x) stats::dnorm(x, 0.3, 1.1, log = TRUE)
  lp <- function(x) stats::dnorm(x, 0, 1, log = TRUE)
  xf <- stats::rnorm(4000, 0.3, 1.1)
  xp <- stats::rnorm(4000)
  r <- .lb_bb_core(lt(xf) - lp(xf), lt(xp) - lp(xp))
  expect_equal(r$dcheck_ratio, 1, tolerance = 0.02)
  ## The ratio is above `s2 mean(numi^2 / e2) / mean(deni)` > 0, because
  ## `s2 r deni <= 1` on every draw: an NA MCSE needs a numerical failure.
  ratios <- vapply(1:20, function(k) {
    r <- suppressWarnings(.lb_bb_core(stats::rnorm(50, 3, 3),
                                      stats::rnorm(50, -3, 3)))
    if (is.finite(r$elpd)) r$dcheck_ratio else NA_real_
  }, numeric(1))
  expect_true(any(is.finite(ratios)))
  expect_true(all(ratios[is.finite(ratios)] > 0))
})

test_that("an l2 = -Inf draw keeps the d_check form", {
  ## The moment-matched direction maps a boundary draw to `l2 = -Inf`;
  ## the draw adds 0 to the numerator and to the first ratio term.
  set.seed(54L)
  l1 <- stats::rnorm(2000, 1, 1)
  l2 <- stats::rnorm(2000, -1, 1.2)
  l2[1:5] <- -Inf
  r <- .lb_bb_core(l1, l2, return_influence = TRUE)
  expect_true(is.finite(r$elpd))
  expect_true(is.finite(r$dcheck_ratio))
  expect_gt(r$dcheck_ratio, 0)
  expect_true(is.finite(r$mcse))
  expect_equal(r$mcse, r$mcse_meand / r$dcheck_ratio, tolerance = 1e-12)
})

test_that("each side's variance is divided by its own draw count", {
  ## A hand computation with unequal draw counts: the ESS of each side
  ## is read back from the result, so the check is the formula
  ## var(numi) / (ESS(numi) mean(numi)^2) + var(deni) / (ESS(deni) mean(deni)^2).
  set.seed(55L)
  l1 <- stats::rnorm(3000, 1.2, 0.8)
  l2 <- stats::rnorm(1200, -0.4, 1.1)
  r <- .lb_bb_core(l1, l2)
  lstar <- stats::median(l1)
  ## Recompute numi and deni at the fixed point on the linear scale.
  e1 <- .lb_bb_ess(l1)
  e2 <- .lb_bb_ess(l2)
  w1 <- e1 / (e1 + e2)
  w2 <- e2 / (e1 + e2)
  rr <- exp(-r$elpd - lstar)
  numi <- exp(l2 - lstar) / (w1 * exp(l2 - lstar) + w2 * rr)
  deni <- 1 / (w1 * exp(l1 - lstar) + w2 * rr)
  v <- stats::var(numi) / (r$ess_numi * mean(numi)^2) +
    stats::var(deni) / (r$ess_deni * mean(deni)^2)
  expect_equal(r$mcse_meand, sqrt(v), tolerance = 1e-5)
})

test_that("mcse_form = mean_d keeps the expected-derivative MCSE", {
  set.seed(53L)
  l1 <- stats::rnorm(1500, 1, 1)
  l2 <- stats::rnorm(1500, -1, 1.3)
  a <- .lb_bb_core(l1, l2)
  b <- .lb_bb_core(l1, l2, mcse_form = "mean_d")
  expect_equal(b$mcse, a$mcse_meand, tolerance = 1e-12)
  expect_equal(b$elpd, a$elpd, tolerance = 1e-14)
  expect_error(.lb_bb_core(l1, l2, mcse_form = "other"))
})

test_that("a fold without a d_check MCSE is flagged by the trust rules", {
  cfg <- LB_BRIDGE_DEFAULTS
  ok <- list(elpd = -2, mcse = 0.05, gap = 3, dcheck_ratio = 1.01)
  expect_false(.lb_bridge_suspect(ok, cfg))
  ## No `d_check` MCSE: the core returns NA, which the rule flags.
  expect_true(.lb_bridge_suspect(utils::modifyList(ok, list(mcse = NA_real_,
                                                            dcheck_ratio = NA_real_)),
                                 cfg))
  df <- data.frame(elpd_cvbridge = c(-2, -2, -2, -2),
                   mcse_cvbridge = 0.05, gap_cvbridge = 3,
                   dcheck_ratio_cvbridge = c(1.01, NA, -0.2, 0))
  expect_identical(.lb_cvbridge_mm_suspect(df, gate = 0.3, gap_wide = 50),
                   c(FALSE, TRUE, TRUE, TRUE))
  fl <- .lb_au_flag_bridge(df, "elpd_cvbridge", "mcse_cvbridge",
                           "gap_cvbridge", 0.3, 50, "dcheck_ratio_cvbridge")
  expect_identical(fl$fired, c(FALSE, TRUE, TRUE, TRUE))
  expect_match(fl$rule, "dcheck_ratio_cvbridge > 0", fixed = TRUE)
  ## The gate reads the default (d_check) MCSE: a fold whose
  ## expected-derivative MCSE is below the gate and whose d_check MCSE is
  ## above it is suspect.
  bb <- list(elpd = -2, mcse = 0.31, mcse_meand = 0.29, gap = 3,
             dcheck_ratio = 0.29 / 0.31)
  expect_true(.lb_bridge_suspect(bb, cfg))
  ## A frame without the ratio column: this term does not apply.
  old <- df[, c("elpd_cvbridge", "mcse_cvbridge", "gap_cvbridge")]
  expect_identical(.lb_cvbridge_mm_suspect(old, gate = 0.3, gap_wide = 50),
                   rep(FALSE, 4L))
  fl_old <- .lb_au_flag_bridge(old, "elpd_cvbridge", "mcse_cvbridge",
                               "gap_cvbridge", 0.3, 50, "dcheck_ratio_cvbridge")
  expect_identical(fl_old$fired, rep(FALSE, 4L))
})

test_that("the fold variance is NA without a valid d_check ratio", {
  ## `.lb_bb_var_logml()` is the one place that chooses the variance.
  for (rho in list(NA_real_, 0, -1, Inf, NaN)) {
    expect_true(is.na(.lb_bb_var_logml(0.01, rho, "d_check")))
    expect_equal(.lb_bb_var_logml(0.01, rho, "mean_d"), 0.01)
  }
  expect_equal(.lb_bb_var_logml(0.01, 1.01, "d_check"), 0.01 / 1.01^2)
  expect_equal(.lb_bb_var_logml(0.01, 1.01, "mean_d"), 0.01)
})

test_that("the audit rules flag a finite value with a non-finite MCSE", {
  ## The worker rule `.lb_bridge_suspect()` flags such a fold, so the
  ## re-derivation and the audit %flag do too.
  df <- data.frame(elpd_cvbridge = c(-2, -2, NA), mcse_cvbridge = c(0.05, NA, NA),
                   gap_cvbridge = 3, dcheck_ratio_cvbridge = c(1.01, 1.01, NA))
  expect_identical(.lb_cvbridge_mm_suspect(df, gate = 0.3, gap_wide = 50),
                   c(FALSE, TRUE, TRUE))
  fl <- .lb_au_flag_bridge(df, "elpd_cvbridge", "mcse_cvbridge",
                           "gap_cvbridge", 0.3, 50, "dcheck_ratio_cvbridge")
  expect_identical(fl$fired, c(FALSE, TRUE, TRUE))
  expect_match(fl$rule, "!is.finite(mcse_cvbridge)", fixed = TRUE)
  fl2 <- .lb_au_flag_bridge2(df, "elpd_cvbridge", "mcse_cvbridge", 0.3)
  expect_identical(fl2$fired, c(FALSE, TRUE, TRUE))
  expect_true(.lb_bridge_suspect(list(elpd = -2, mcse = NA_real_, gap = 3),
                                 LB_BRIDGE_DEFAULTS))
})

test_that("the fold IJ MCSE is the one-fold IJ cell total", {
  ## `.lb_ij_fold_mcse()` must equal the IJ total of a cell with one fold
  ## (`.lb_ij_total_from_terms()`). Different chain counts and lengths of
  ## the two sides, and autocorrelated draws, so that a swap of the chain
  ## counts changes the value.
  set.seed(56L)
  ar1 <- function(n, phi) as.numeric(stats::filter(stats::rnorm(n), phi,
                                                   method = "recursive"))
  l1 <- 1 + 0.3 * ar1(3000, 0.8)
  l2 <- -1 + 0.4 * ar1(4000, 0.8)
  r <- .lb_bb_core(l1, l2, return_influence = TRUE)
  m <- .lb_ij_fold_mcse(r, n_chains_loo = 2L, n_chains_full = 4L)
  tot <- .lb_ij_total_from_terms(list(.lb_ij_fold_terms(r, 2L)), 1L,
                                 n_chains_full = 4L)
  expect_true(tot$complete)
  expect_equal(m, tot$ij_total_mcse, tolerance = 1e-12)
  sw <- .lb_ij_fold_mcse(r, n_chains_loo = 4L, n_chains_full = 2L)
  expect_false(isTRUE(all.equal(m, sw, tolerance = 1e-8)))
  expect_true(is.na(.lb_ij_fold_mcse(.lb_bridge_err("x"), 4L, 4L)))
})

test_that("the fold IJ MCSE has the d_check form", {
  ## Independent draws and a ratio far from 1: the fold IJ MCSE follows
  ## the d_check MCSE, not the expected-derivative one.
  set.seed(57L)
  l1 <- stats::rnorm(3000, 1.2, 0.8)
  l2 <- stats::rnorm(2500, -0.4, 1.1)
  r <- .lb_bb_core(l1, l2, return_influence = TRUE)
  expect_gt(abs(r$dcheck_ratio - 1), 0.05)
  m <- .lb_ij_fold_mcse(r, n_chains_loo = 1L, n_chains_full = 1L)
  expect_lt(abs(m / r$mcse - 1), 0.03)
  expect_gt(abs(m / r$mcse_meand - 1), 0.05)
})
