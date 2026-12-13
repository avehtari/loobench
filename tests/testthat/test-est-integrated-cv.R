## test-est-integrated-cv.R --- integrated brute force, integrated MixIS
## and the integrated CV bridge (R/est_integrated_cv.R). No CmdStan: the
## memo is the documented
## injection point, so the tests put the fold refit, the mixture fit and
## the integrated matrices there and no fit or generated-quantities pass
## runs.

SAMP_INT <- list(chains = 4L, iter_sampling = 50L)   # S = 200

## Put a value in the memo: `memo_get()` stores what `compute` returns.
inject <- function(memo, key, value) invisible(memo_get(memo, key, function() value))

int_matrix <- function(S, nf, seed) {
  set.seed(seed)
  matrix(stats::rnorm(S * nf, mean = -20, sd = 1.5), S, nf)
}

test_that("brute_int_<mode> is log mean exp of the fold's integrated column", {
  spec <- resolve_model("sleep_group")
  nf <- 18L
  m <- int_matrix(200L, nf, 1)
  memo <- memo_new()
  inject(memo, "fold_refit_3", list(fit = "live", meta = list(rep_id = 1L)))
  inject(memo, "int_gq_fold3_an", m)
  out <- est_brute_int_an(adapter_for("brms"), spec, NULL, 3L,
                                list(), 1L, SAMP_INT, memo)
  expect_identical(names(out), method_columns("brute_int_an"))
  expect_equal(out$elpd_brute_int_an,
               matrixStats::logSumExp(m[, 3]) - log(200))
  ## The same five statistics as plain brute force on the same vector.
  st <- .lb_bf_vector_stats(m[, 3], 4L)
  expect_equal(out$mcse_brute_int_an, st$mcse)
  expect_equal(out$k_brute_int_an, st$k)
  ## The truncGPD shape: the k of the audit flag rule (`AUDIT.md` §3.2).
  expect_equal(out$k_truncgpd_brute_int_an, st$k_truncgpd)
  expect_true(is.finite(out$k_truncgpd_brute_int_an))
})

test_that("cvbridge_int_<mode> bridges the fold and full integrated columns", {
  spec <- resolve_model("sleep_group")
  m_fold <- int_matrix(200L, 18L, 11)
  m_full <- int_matrix(200L, 18L, 12)
  memo <- memo_new()
  inject(memo, "fold_refit_3", list(fit = "live", meta = list(rep_id = 1L)))
  inject(memo, "int_gq_fold3_an", m_fold)
  inject(memo, "integrated_log_lik_an", m_full)
  ## The memo holds both matrices, so no generated-quantities pass runs.
  local_mocked_bindings(.lb_integrated_gq = function(...)
    stop("unexpected generated-quantities pass"))
  out <- est_cvbridge_int_an(adapter_for("brms"), spec, list(fit = "live"), 3L,
                             list(), 1L, SAMP_INT, memo)
  expect_identical(names(out), method_columns("cvbridge_int_an"))
  bb <- .lb_bb_core(-m_fold[, 3], -m_full[, 3], .lb_bridge_config(list()))
  expect_equal(out$elpd_cvbridge_int_an, bb$elpd)
  expect_equal(out$mcse_cvbridge_int_an, bb$mcse)
  expect_equal(out$gap_cvbridge_int_an, bb$gap)
})

test_that("cvbridge_int_<mode> gives the elpd of a Gaussian marginal pair", {
  ## Fold posterior N(0, 1) and log M(theta) = c0 - (theta - mu)^2 / 2:
  ## the full posterior is N(mu / 2, 1 / 2), and
  ## elpd = log int N(theta; 0, 1) M(theta) dtheta
  ##      = c0 + log(sqrt(2 pi)) + log N(mu; 0, sqrt(2)).
  set.seed(20261129)
  S <- 4000L
  c0 <- -2
  mu <- 1
  log_m <- function(th) c0 - (th - mu)^2 / 2
  th_fold <- stats::rnorm(S, 0, 1)
  th_full <- stats::rnorm(S, mu / 2, sqrt(1 / 2))
  want <- c0 + 0.5 * log(2 * pi) + stats::dnorm(mu, 0, sqrt(2), log = TRUE)
  memo <- memo_new()
  inject(memo, "fold_refit_1", list(fit = "live", meta = list(rep_id = 1L)))
  inject(memo, "int_gq_fold1_an", matrix(log_m(th_fold), S, 1L))
  inject(memo, "integrated_log_lik_an", matrix(log_m(th_full), S, 1L))
  out <- est_cvbridge_int_an(adapter_for("brms"), resolve_model("sleep_group"),
                             list(fit = "live"), 1L, list(), 1L,
                             list(chains = 4L, iter_sampling = 1000L), memo)
  expect_lt(abs(out$elpd_cvbridge_int_an - want), 5 * out$mcse_cvbridge_int_an)
  expect_lt(out$mcse_cvbridge_int_an, 0.05)
})

test_that("the integrated bridge leaves out and counts non-finite draws", {
  m_fold <- int_matrix(200L, 18L, 13)
  m_full <- int_matrix(200L, 18L, 14)
  m_fold[1L, 2L] <- NA_real_
  m_full[5L, 2L] <- -Inf
  run <- function(mf) {
    memo <- memo_new()
    inject(memo, "fold_refit_2", list(fit = "live", meta = list(rep_id = 1L)))
    inject(memo, "int_gq_fold2_an", mf)
    inject(memo, "integrated_log_lik_an", m_full)
    est_cvbridge_int_an(adapter_for("brms"), resolve_model("sleep_group"),
                        list(fit = "live"), 2L, list(), 1L, SAMP_INT, memo)
  }
  out <- run(m_fold)
  bb <- .lb_bb_core(-m_fold[-1L, 2L], -m_full[-5L, 2L], .lb_bridge_config(list()))
  expect_equal(out$elpd_cvbridge_int_an, bb$elpd)
  expect_identical(out$n_lp_inf_cvbridge_int_an, 2)
  ## A side with no finite draw gives NA columns and no error.
  m_fold[, 2L] <- NaN
  out <- run(m_fold)
  expect_true(is.na(out$elpd_cvbridge_int_an))
  expect_true(is.na(out$mcse_cvbridge_int_an))
  ## 200 fold draws and the full-fit draw 5.
  expect_identical(out$n_lp_inf_cvbridge_int_an, 201)
})

## The estimate of `cvbridge_int_an` on fold `f` of two injected
## matrices, with the given config.
run_cvb_int <- function(m_fold, m_full, f, config) {
  memo <- memo_new()
  inject(memo, sprintf("fold_refit_%d", f), list(fit = "live", meta = list(rep_id = 1L)))
  inject(memo, sprintf("int_gq_fold%d_an", f), m_fold)
  inject(memo, "integrated_log_lik_an", m_full)
  est_cvbridge_int_an(adapter_for("brms"), resolve_model("sleep_group"),
                      list(fit = "live"), f, config, 1L, SAMP_INT, memo)
}

test_that("config$ij_mcse attaches the IJ terms of the integrated bridge", {
  m_fold <- int_matrix(200L, 18L, 21)
  m_full <- int_matrix(200L, 18L, 22)
  off <- run_cvb_int(m_fold, m_full, 3L, list())
  expect_null(attr(off, "ij_terms"))
  on <- run_cvb_int(m_fold, m_full, 3L, list(ij_mcse = TRUE))
  tm <- attr(on, "ij_terms")
  expect_identical(names(tm), "cvbridge_int_an")
  ## The terms of `.lb_ij_fold_terms()` on the same bridge.
  bb <- .lb_bb_core(-m_fold[, 3], -m_full[, 3], .lb_bridge_config(list()),
                    return_influence = TRUE)
  want <- .lb_ij_fold_terms(bb, SAMP_INT$chains)
  expect_equal(tm$cvbridge_int_an$L2, want$L2)
  expect_equal(tm$cvbridge_int_an$l1ss, want$l1ss)
  expect_identical(length(tm$cvbridge_int_an$L2), 200L)
  ## The columns do not change with the flag.
  expect_identical(names(on), method_columns("cvbridge_int_an"))
  expect_equal(unlist(on), unlist(off), tolerance = 1e-12)
})

test_that("a left-out draw has a zero IJ term at its index", {
  m_fold <- int_matrix(200L, 18L, 23)
  m_full <- int_matrix(200L, 18L, 24)
  m_fold[7L, 2L] <- NA_real_
  m_full[5L, 2L] <- -Inf
  on <- run_cvb_int(m_fold, m_full, 2L, list(ij_mcse = TRUE))
  tm <- attr(on, "ij_terms")$cvbridge_int_an
  bb <- .lb_bb_core(-m_fold[-7L, 2L], -m_full[-5L, 2L], .lb_bridge_config(list()),
                    return_influence = TRUE)
  ## The full-fit side keeps the length and the index of the full-fit draws.
  expect_identical(length(tm$L2), 200L)
  expect_identical(tm$L2[5L], 0)
  expect_equal(tm$L2[-5L], bb$influence$L2)
  ## The fold side: the sum of squares of the finite draws (a zero adds
  ## nothing), divided by the r_eff of the zero-filled series.
  expect_length(tm$l1ss, 1L)
  expect_gt(tm$l1ss, 0)
  l1 <- numeric(200L)
  l1[-7L] <- bb$influence$L1
  r1 <- .lb_ij_reff(l1, SAMP_INT$chains)
  expect_equal(tm$l1ss, sum(bb$influence$L1^2) / (if (is.finite(r1) && r1 > 0) r1 else 1))
  expect_identical(on$n_lp_inf_cvbridge_int_an, 2)
})

test_that("the integrated bridges accept ij_mcse, it needs all folds, the audit reads it", {
  for (id in c("cvbridge_int_an", "cvbridge_int_qu", "cvbridge_int_la")) {
    entry <- METHOD_REGISTRY[[id]]
    expect_false(entry$config$ij_mcse, info = id)
    expect_false(.lb_needs_all_folds(entry), info = id)
    cfg <- lb_parse_config(sprintf("%s.ij_mcse=TRUE", id))
    entry$config <- utils::modifyList(entry$config, cfg[[id]])
    expect_true(.lb_needs_all_folds(entry), info = id)
    expect_true(id %in% .LB_MCSE_SIDECAR, info = id)
  }
})

test_that("the rep-level IJ total aligns the zero-filled full-fit terms", {
  S <- 200L
  m_fold <- int_matrix(S, 18L, 25)
  m_full <- int_matrix(S, 18L, 26)
  ## Three folds; folds 1 and 2 leave out the full-fit draws 5 and 9.
  m_full[5L, 1L] <- NA_real_
  m_full[9L, 2L] <- -Inf
  terms <- lapply(1:3, function(f)
    attr(run_cvb_int(m_fold, m_full, f, list(ij_mcse = TRUE)), "ij_terms")$cvbridge_int_an)
  rec <- .lb_ij_total_from_terms(terms, 3L, SAMP_INT$chains)
  expect_true(rec$complete)
  expect_identical(rec$n_draws, S)
  ## The same total from influence vectors built here.
  psi <- numeric(S)
  refit <- 0
  for (f in 1:3) {
    ok2 <- is.finite(m_full[, f])
    bb <- .lb_bb_core(-m_fold[, f], -m_full[ok2, f], .lb_bridge_config(list()),
                      return_influence = TRUE)
    l2 <- numeric(S)
    l2[ok2] <- bb$influence$L2
    psi <- psi + l2
    r1 <- .lb_ij_reff(bb$influence$L1, SAMP_INT$chains)
    refit <- refit + sum(bb$influence$L1^2) / (if (is.finite(r1) && r1 > 0) r1 else 1)
  }
  rp <- .lb_ij_reff(psi, SAMP_INT$chains)
  want <- sqrt(sum(psi^2) / (if (is.finite(rp) && rp > 0) rp else 1) + refit)
  expect_equal(rec$ij_total_mcse, want)
  ## A fold whose side has no finite draw attaches no terms: the total is NA.
  m_fold[, 3L] <- NaN
  t3 <- attr(run_cvb_int(m_fold, m_full, 3L, list(ij_mcse = TRUE)),
             "ij_terms")$cvbridge_int_an
  expect_null(t3)
  terms[3L] <- list(t3)
  bad <- .lb_ij_total_from_terms(terms, 3L, SAMP_INT$chains)
  expect_false(bad$complete)
  expect_true(is.na(bad$ij_total_mcse))
  expect_match(bad$note, "2 of 3 folds")
})

test_that("a fold with more than 1 % left-out draws logs one line", {
  m_fold <- int_matrix(200L, 18L, 27)
  m_full <- int_matrix(200L, 18L, 28)
  ## 2 of 400 draws (0.5 %): no line.
  m_full[1:2, 4L] <- NA_real_
  expect_silent(run_cvb_int(m_fold, m_full, 4L, list()))
  ## 6 of 400 draws (1.5 %): a line, with the IJ remark only under ij_mcse.
  m_full[3:6, 4L] <- NA_real_
  expect_output(run_cvb_int(m_fold, m_full, 4L, list()),
                "cvbridge_int_an fold 4: 6 of 400 draws left out of the bridge$")
  expect_output(run_cvb_int(m_fold, m_full, 4L, list(ij_mcse = TRUE)),
                "their IJ terms are 0")
})

test_that("cvbridge_int_<mode> runs when named, with the mode of the cell", {
  ro <- resolve_model("roaches")
  expect_identical(resolve_methods("cvbridge_int_qu", ro), "cvbridge_int_qu")
  expect_false("cvbridge_int_qu" %in% resolve_methods("headline", ro))
  expect_error(resolve_methods("cvbridge_int_an", ro))
})

test_that("brute_int refuses a mode the cell does not support", {
  memo <- memo_new()
  inject(memo, "fold_refit_1", list(fit = "live"))
  expect_error(est_brute_int_la(adapter_for("brms"), "sleep_group", NULL,
                                      1L, list(), 1L, SAMP_INT, memo))
})

test_that("brute_marg reads the fold's column of the marginal fold fit", {
  spec <- resolve_model("pupil_group")
  m <- int_matrix(200L, 20L, 2)
  memo <- memo_new()
  ## The fold marginal fit is under the key that `cvbridge_marg` and
  ## `mlbridge_marg` also read.
  inject(memo, "marginal_fit_fold5", list(fit = "live", log_lik_g = m))
  out <- est_brute_marg(adapter_for("brms"), spec, NULL, 5L, list(),
                               1L, SAMP_INT, memo)
  expect_equal(out$elpd_brute_marg,
               matrixStats::logSumExp(m[, 5]) - log(200))
  expect_identical(names(out), method_columns("brute_marg"))
  ## No bound: the physical pair has `p_max = Inf` and is the audit
  ## predictor (negative, a downward Jensen bias); the hybrid pair is NA.
  st <- .lb_bf_vector_stats(m[, 5], 4L)
  expect_equal(out$bias_jensen_truncgpd_brute_marg, st$bias_truncgpd)
  expect_lte(out$bias_jensen_truncgpd_brute_marg, 0)
  expect_true(is.na(out$bias_jensen_truncgpd_brute_marg_hybrid))
  expect_equal(out$k_truncgpd_brute_marg, st$k_truncgpd)
})

test_that("brute_marg and mlbridge_marg make one fold fit in either order", {
  ## Both methods read the fold marginal fit under one memo key, so the
  ## method order inside a task does not add a fit.
  spec <- resolve_model("pupil_group")
  m <- int_matrix(200L, 20L, 4)
  n_fit <- 0L
  local_mocked_bindings(
    fit_marginal = function(ad, spec, rep_id, sampling, data = NULL,
                            fold = NULL, seed = NULL, ...) {
      n_fit <<- n_fit + 1L
      list(fit = TRUE, log_lik_g = m,
           which = if (is.null(fold)) "full" else "fold")
    },
    .lb_normal_bridge_logml = function(bundle, ad, n_chains, seed,
                                       cfg = list(), ...)
      list(logml = if (identical(bundle$which, "full")) -100 else -110,
           mcse_logml = 0.01, error = NA_character_))
  ad <- adapter_base(list(
    unconstrain = function(bundle, draws = NULL) matrix(0, 4L, 2L)))
  run <- list(
    brute = function(memo)
      est_brute_marg(ad, spec, list(fit = TRUE), 5L, list(), 1L, SAMP_INT,
                     memo),
    bridge = function(memo)
      est_mlbridge_marg(ad, spec, list(fit = TRUE), 5L, list(), 1L, SAMP_INT,
                        memo))
  for (order in list(c("brute", "bridge"), c("bridge", "brute"))) {
    n_fit <- 0L
    memo <- memo_new()
    for (step in order) run[[step]](memo)
    ## One full fit and one fold fit, in both orders.
    expect_identical(n_fit, 2L, info = paste(order, collapse = " then "))
    expect_true(memo_has(memo, "marginal_fit_fold5"))
    expect_false(memo_has(memo, "marginal_fold5"))
  }
})

test_that("mixis_int_<mode> is the MixIS closed form on the integrated matrix", {
  spec <- resolve_model("sleep_group")
  nf <- 18L
  m <- int_matrix(200L, nf, 3)
  memo <- memo_new()
  inject(memo, "mixture_fit", list(fit = "live", meta = list(rep_id = 1L)))
  inject(memo, "int_gq_mix_an", m)
  out <- est_mixis_int_an(adapter_for("brms"), spec, NULL, 4L, list(), 1L,
                          SAMP_INT, memo)
  expect_identical(names(out), method_columns("mixis_int_an"))
  want <- .lb_mixis_terms(m, NULL)$elpd[4]
  expect_equal(out$elpd_mixis_int_an, want)
  ## The conditional `mixis` of the same rep has its own core and is not
  ## overwritten by the integrated one.
  expect_true(memo_has(memo, "mixis_core_int_an"))
  expect_false(memo_has(memo, "mixis_core"))
})

test_that("mixis_bal_int_<mode> uses the balanced pilot alpha and the balanced fit", {
  spec <- resolve_model("sleep_group")
  nf <- 18L
  m <- int_matrix(200L, nf, 4)
  pilot <- seq(-30, -20, length.out = nf)
  memo <- memo_new()
  inject(memo, "psis_pilot_elpd", pilot)
  inject(memo, "mixture_fit_bal", list(fit = "live", meta = list(rep_id = 1L)))
  inject(memo, "int_gq_mix_bal_an", m)
  out <- est_mixis_bal_int_an(adapter_for("brms"), spec, NULL, 2L, list(), 1L,
                              SAMP_INT, memo)
  la <- log(.lb_mixis_balanced_alpha(pilot))
  expect_equal(out$elpd_mixis_bal_int_an, .lb_mixis_terms(m, la)$elpd[2])
})

test_that("a balanced fit made with another alpha stops the estimator", {
  ## The weights must use the alpha of the Stan target that produced the
  ## draws. `fit_mixture()` records it in `meta$alpha`.
  spec <- resolve_model("sleep_group")
  nf <- 18L
  m <- int_matrix(200L, nf, 4)
  pilot <- seq(-30, -20, length.out = nf)
  a <- .lb_mixis_balanced_alpha(pilot)
  run <- function(fit_alpha) {
    memo <- memo_new()
    inject(memo, "psis_pilot_elpd", pilot)
    inject(memo, "mixture_fit_bal",
           list(fit = "live", meta = list(rep_id = 1L, alpha = fit_alpha)))
    inject(memo, "int_gq_mix_bal_an", m)
    est_mixis_bal_int_an(adapter_for("brms"), spec, NULL, 2L, list(), 1L,
                         SAMP_INT, memo)
  }
  expect_equal(run(a)$elpd_mixis_bal_int_an,
               .lb_mixis_terms(m, log(a))$elpd[2])
  expect_error(run(rev(a)), "another alpha")
  expect_error(run(a[-1]), "another alpha")

  ## A mismatch drops the cached fit, so that a retry refits it.
  slot <- "mix_bal:sleep_group"
  withr::defer(if (exists(slot, envir = .lb_rep_fit_cache, inherits = FALSE))
                 rm(list = slot, envir = .lb_rep_fit_cache))
  assign(slot, list(key = "1|x", value = "stale"), envir = .lb_rep_fit_cache)
  expect_error(.lb_mixis_check_alpha(list(meta = list(alpha = rev(a))), a, spec,
                                     1L, "est_test"), "another alpha")
  expect_false(exists(slot, envir = .lb_rep_fit_cache, inherits = FALSE))
  ## Without a recorded alpha the bundle is taken as it is.
  expect_true(.lb_mixis_check_alpha(list(meta = list(rep_id = 1L)), a, spec,
                                    1L, "est_test"))
})

test_that("the integrated ids resolve only on cells with the mode", {
  expect_true("mixis_int_an" %in% resolve_methods("headline", resolve_model("sleep_group")))
  expect_false("mixis_int_qu" %in% resolve_methods("headline", resolve_model("sleep_group")))
  gb <- resolve_methods("headline", resolve_model("gcse_bb_group"))
  expect_true(all(c("mixis_int_qu", "mixis_int_la_isc", "brute_int_qu") %in% gb))
  ## The plain Laplace id is a comparison: not in headline.
  expect_false("mixis_int_la" %in% gb)
  expect_false("mixis_int_an" %in% gb)
  ## LOO cells: brute_marg and the ISC ids are LOGO only; the integrated
  ## PSIS, brute-force and MixIS ids run with the mode of the cell.
  hl <- resolve_methods("headline", resolve_model("sleep"))
  expect_false("brute_marg" %in% hl)
  expect_true(all(c("psis_int_an", "psis_mm_int_an", "brute_int_an") %in% hl))
  expect_false(any(c("psis_int_qu", "psis_int_la", "brute_int_qu") %in% hl))
  sp <- resolve_model("sleep")
  expect_identical(resolve_methods(c("mixis_int_an", "mixis_bal_int_an"), sp),
                   c("mixis_int_an", "mixis_bal_int_an"))
  expect_true(all(c("mixis_int_an", "mixis_bal_int_an") %in% hl))
  expect_false(any(c("mixis_int_qu", "mixis_bal_int_la") %in% hl))
  expect_error(resolve_methods("mixis_int_la_isc", sp), "not valid on cell")
  hq <- resolve_methods("headline", resolve_model("sleep_t"))
  expect_true(all(c("mixis_int_qu", "mixis_bal_int_qu") %in% hq))
  expect_false(any(c("mixis_int_an", "mixis_bal_int_an") %in% hq))
  expect_true("brute_int_qu" %in% resolve_methods("headline", resolve_model("roaches")))
})

## ── The draws sidecar of the integrated methods ───────────────────────

test_that("the integrated brute-force estimators keep their per-draw input", {
  spec <- resolve_model("sleep_group")
  m <- int_matrix(200L, 18L, 5)
  memo <- memo_new()
  inject(memo, "fold_refit_3", list(fit = "live", meta = list(rep_id = 1L)))
  inject(memo, "int_gq_fold3_an", m)
  out <- est_brute_int_an(adapter_for("brms"), spec, NULL, 3L, list(), 1L,
                          SAMP_INT, memo)
  r <- get("draws_brute_int_an_fold3", envir = memo)
  expect_equal(r$log_lik, m[, 3])
  expect_identical(r$n_chains, 4L)
  ## The stored values give the stored columns again, with both bounds.
  st <- .lb_bf_vector_stats(r$log_lik, r$n_chains, p_max = r$p_max,
                            p_max_full = r$p_max_full)
  expect_equal(out$bias_jensen_truncgpd_brute_int_an, st$bias_truncgpd)
  expect_equal(out$mcse_truncgpd_brute_int_an, st$mcse_truncgpd)
  expect_equal(out$bias_jensen_truncgpd_brute_int_an_hybrid,
               st$bias_truncgpd_hybrid)
  ## The record is a fold entry: the purge after the checkpoint drops it.
  memo_purge_fold(memo, 3L)
  expect_false(memo_has(memo, "draws_brute_int_an_fold3"))

  memo2 <- memo_new()
  m2 <- int_matrix(200L, 20L, 6)
  inject(memo2, "marginal_fit_fold5", list(fit = "live", log_lik_g = m2))
  est_brute_marg(adapter_for("brms"), resolve_model("pupil_group"), NULL, 5L,
                 list(), 1L, SAMP_INT, memo2)
  r2 <- get("draws_brute_marg_fold5", envir = memo2)
  expect_equal(r2$log_lik, m2[, 5])
  expect_identical(r2$p_max, Inf)
  expect_true(is.na(r2$p_max_full))
})

test_that("the draws record and sidecar carry the integrated matrices", {
  spec <- resolve_model("sleep_group")
  S <- 200L
  nf <- 3L
  ll_full <- int_matrix(S, nf, 7)
  m_an <- int_matrix(S, nf, 8)
  m_bf <- int_matrix(S, nf, 9)
  local_mocked_bindings(
    .lb_fold_log_lik = function(ad, spec, full, fold, memo, who = NULL)
      list(log_lik = ll_full[, fold]))
  recs <- lapply(seq_len(nf), function(f) {
    memo <- memo_new()
    inject(memo, "integrated_log_lik_an", m_an)
    .lb_memo_draws_record(memo, "brute_int_an", f, m_bf[, f], 4L, 2, 3)
    ## The record of another fold is not this fold's.
    .lb_memo_draws_record(memo, "brute_int_an", f + 10L, m_bf[, 1], 4L)
    .lb_fold_draws(NULL, spec, NULL, f, memo, 4L)
  })
  expect_equal(recs[[2]]$int$an, m_an[, 2])
  expect_equal(recs[[2]]$brute_int$brute_int_an$log_lik, m_bf[, 2])
  expect_null(recs[[2]]$brute)
  side <- .lb_draws_sidecar(recs, spec, 1L, S)
  expect_equal(side$log_lik_full, ll_full)
  expect_equal(side$int$an, m_an)
  expect_equal(side$brute_int$brute_int_an$log_lik, m_bf)
  expect_identical(side$brute_int$brute_int_an$n_chains, rep(4L, nf))
  expect_equal(side$brute_int$brute_int_an$p_max, rep(2, nf))
  expect_equal(side$brute_int$brute_int_an$p_max_full, rep(3, nf))

  ## A record without the draws of the plain sweep keeps the old form.
  plain <- lapply(seq_len(nf), function(f)
    .lb_fold_draws(NULL, spec, NULL, f, memo_new(), 4L))
  side0 <- .lb_draws_sidecar(plain, spec, 1L, S)
  expect_null(side0$int)
  expect_null(side0$brute_int)

  ## An entry that is missing in one fold, or has another draw count, is
  ## left out; the other blocks stay.
  bad <- recs
  bad[[2]]$int <- NULL
  quiet <- capture.output(s1 <- .lb_draws_sidecar(bad, spec, 1L, S))
  expect_null(s1$int)
  expect_equal(s1$brute_int$brute_int_an$log_lik, m_bf)
  expect_equal(s1$log_lik_full, ll_full)
  bad <- recs
  bad[[1]]$int$an <- m_an[1:150, 1]
  quiet <- capture.output(s3 <- .lb_draws_sidecar(bad, spec, 1L, S))
  expect_null(s3$int)
  expect_equal(s3$brute_int$brute_int_an$log_lik, m_bf)
  ## A refit with fewer draws (a failed chain): padded with NA, not
  ## recycled, and `n_draws` gives the count.
  bad <- recs
  bad[[3]]$brute_int$brute_int_an$log_lik <- m_bf[1:150, 3]
  quiet <- capture.output(s2 <- .lb_draws_sidecar(bad, spec, 1L, S))
  b2 <- s2$brute_int$brute_int_an
  expect_identical(b2$n_draws, c(S, S, 150L))
  expect_equal(b2$log_lik[1:150, 3], m_bf[1:150, 3])
  expect_true(all(is.na(b2$log_lik[151:S, 3])))
  expect_equal(b2$log_lik[, 1:2], m_bf[, 1:2])
  expect_equal(s2$int$an, m_an)
  bad <- lapply(recs, function(r) {
    r$brute <- list(log_lik = m_bf[, r$fold], n_chains = 4L, p_max = 1,
                    p_max_full = 1)
    r
  })
  bad[[2]]$brute$log_lik <- m_bf[1:150, 2]
  s4 <- .lb_draws_sidecar(bad, spec, 1L, S)
  expect_identical(s4$brute$n_draws, c(S, 150L, S))
  expect_true(all(is.na(s4$brute$log_lik[151:S, 2])))
})

test_that("the purge of fold 1 keeps the draws records of folds 10 and 11", {
  memo <- memo_new()
  for (f in c(1L, 10L, 11L))
    .lb_memo_draws_record(memo, "brute_int_an", f, rnorm(5), 4L)
  memo_purge_fold(memo, 1L)
  expect_false(memo_has(memo, "draws_brute_int_an_fold1"))
  expect_true(memo_has(memo, "draws_brute_int_an_fold10"))
  expect_true(memo_has(memo, "draws_brute_int_an_fold11"))
})

test_that("brute_int_<mode> on a LOO cell reads the column of the held-out observation", {
  spec <- resolve_model("sleep")
  m <- int_matrix(200L, 144L, 11)
  memo <- memo_new()
  inject(memo, "fold_refit_5", list(fit = "live", meta = list(rep_id = 1L)))
  inject(memo, "int_gq_fold5_an", m)
  out <- est_brute_int_an(adapter_for("brms"), spec, NULL, 5L, list(), 1L,
                          SAMP_INT, memo)
  expect_identical(names(out), method_columns("brute_int_an"))
  expect_equal(out$elpd_brute_int_an, matrixStats::logSumExp(m[, 5]) - log(200))
  st <- .lb_bf_vector_stats(m[, 5], 4L)
  expect_equal(out$mcse_brute_int_an, st$mcse)
  expect_equal(out$k_brute_int_an, st$k)
  expect_equal(get("draws_brute_int_an_fold5", envir = memo)$log_lik, m[, 5])
})

test_that("mixis_int_<mode> on a LOO cell is the closed form on the S x N matrix", {
  spec <- resolve_model("sleep")
  m <- int_matrix(200L, 144L, 12)
  memo <- memo_new()
  inject(memo, "mixture_fit", list(fit = "live", meta = list(rep_id = 1L)))
  inject(memo, "int_gq_mix_an", m)
  out <- est_mixis_int_an(adapter_for("brms"), spec, NULL, 7L, list(), 1L,
                          SAMP_INT, memo)
  expect_identical(names(out), method_columns("mixis_int_an"))
  expect_equal(out$elpd_mixis_int_an, .lb_mixis_terms(m, NULL)$elpd[7])
  ## The same value by hand: with w_s = 1 / sum_j exp(-m[s, j]),
  ## elpd_i = log mean(w) - log mean(w exp(-m[, i])).
  w <- 1 / rowSums(exp(-m))
  expect_equal(out$elpd_mixis_int_an,
               log(mean(w)) - log(mean(w * exp(-m[, 7]))), tolerance = 1e-10)
  ## A matrix with the wrong number of columns stops the estimator.
  memo2 <- memo_new()
  inject(memo2, "mixture_fit", list(fit = "live", meta = list(rep_id = 1L)))
  inject(memo2, "int_gq_mix_an", m[, 1:18])
  expect_error(est_mixis_int_an(adapter_for("brms"), spec, NULL, 7L, list(), 1L,
                                SAMP_INT, memo2), "144 folds")
})
