## test-est-mixis.R --- `mixis` / `mixis_bal`, and the adapter members
## they need (`fit_mixture()`, `mixture_target()`, `log_lik_upars()`).
##
## The mixture proposal is a second MCMC run, so no test here fits or
## compiles a model. Each path to `compile_model()` stops before the
## call, and each test names the point. The file covers four things:
##   1. the pure arithmetic: weights, the absence of smoothing, the
##      common-u Pareto-k, the MCSE and its guards;
##   2. the estimators end to end on the sleep and sleep_group fixtures,
##      with a synthetic "mixture" bundle (the fixtures hold no mixture
##      fit), for the exact column set and finite values;
##   3. the refusal: no mixture fit in the memo and no way to make one
##      must fail with a message that names the mixture fit;
##   4. `mixture_target()` dispatch per cell, and the alpha patch of a
##      Stan source.

# ── Synthetic draws ────────────────────────────────────────────────────

## Chain-stacked mixture draws: S divisible by 4, so the per-chain MCSE
## path runs. The magnitudes keep `exp(-l_common)` well inside double
## precision, so the unshifted formulas written out below agree with the
## package exactly; the underflow regime is tested separately below.
lb_mixis_fixture <- function(S = 400L, N = 8L, seed = 20260921L) {
  set.seed(seed)
  ll <- matrix(stats::rnorm(S * N, mean = -1.2, sd = 0.6), S, N)
  ## One fold with a heavier tail, so the Pareto-k column has a heavy
  ## tail to measure and the weights are not all alike.
  ll[, N] <- stats::rnorm(S, mean = -4, sd = 1.4)
  list(ll = ll, S = S, N = N)
}

lb_mixis_sampling <- list(chains = 4L)

# ── Weight construction ────────────────────────────────────────────────

test_that("the mixis closed form at alpha = 1 is the log-sum-exp formula", {
  f <- lb_mixis_fixture()
  tm <- .lb_mixis_terms(f$ll)
  ## The closed form, written out.
  l_common <- matrixStats::rowLogSumExps(-f$ll)
  log_w <- -f$ll - l_common
  elpd <- as.numeric(matrixStats::logSumExp(-l_common) -
                       matrixStats::colLogSumExps(log_w))
  expect_equal(tm$l_common, l_common, tolerance = 1e-12)
  expect_equal(tm$log_w, log_w, tolerance = 1e-12)
  expect_equal(tm$elpd, elpd, tolerance = 1e-12)
})

test_that("the weights are a per-draw simplex, with and without alpha", {
  ## `sum_i v_{s,i} = 1` per draw is the property that makes the
  ## self-normalized ratio cancel (`METHODS.md` §5).
  f <- lb_mixis_fixture()
  for (la in list(NULL, log(c(1, 2, 0.5, 4, 0.1, 1, 3, 0.7)))) {
    v <- exp(.lb_mixis_terms(f$ll, la)$log_w)
    expect_equal(unname(rowSums(v)), rep(1, f$S), tolerance = 1e-12)
  }
})

test_that("mixis applies NO Pareto smoothing and no truncation", {
  ## The elpd is built from the RAW log weights: `elpd_i` is exactly
  ## `log mean(u) - log mean(v_i)`, up to the stabilizing shift.
  f <- lb_mixis_fixture()
  tm <- .lb_mixis_terms(f$ll)
  shift <- max(-tm$l_common)
  raw <- vapply(seq_len(f$N), function(i)
    log(mean(exp(-tm$l_common - shift))) - log(mean(exp(tm$log_w[, i]))),
    numeric(1))
  expect_equal(tm$elpd - raw, rep(shift, f$N), tolerance = 1e-12)
  ## A smoothed variant would move the heavy-tailed fold; this checks that
  ## the module never sends the mixture weights through PSIS.
  po <- suppressWarnings(loo::psis(tm$log_w, r_eff = 1))
  lw <- unclass(stats::weights(po, log = TRUE, normalize = TRUE))
  norm_raw <- tm$log_w[, f$N] - matrixStats::logSumExp(tm$log_w[, f$N])
  expect_false(isTRUE(all.equal(as.numeric(lw[, f$N]), as.numeric(norm_raw),
                                tolerance = 1e-6)))
})

# ── The per-rep common-u Pareto-k ──────────────────────────────────────

test_that("k_mixis_common is the right-tail Pareto-k of the shifted u", {
  ## `pareto_khat(u, r_eff = 1, tail = "right")` on the shifted
  ## `u = exp(-(l_common - min(l_common)))`.
  f <- lb_mixis_fixture()
  tm <- .lb_mixis_terms(f$ll)
  u <- exp(-(tm$l_common - min(tm$l_common)))
  expect_equal(.lb_mixis_k_common(tm$l_common), pareto_k(u),
               tolerance = 1e-12)
  ## It goes through [pareto_k()], which is the canonical convention:
  ## `r_eff = 1`, right tail, on the RAW weights
  ## (`METHODS.md` §10.1). A left-tail fit of
  ## the same `u` is a different number, and the two must not be mixed.
  expect_false(isTRUE(all.equal(pareto_k(u), pareto_k(u, tail = "left"),
                                tolerance = 1e-6)))
})

test_that("k_mixis_common is shift-invariant and survives the underflow", {
  ## The Pareto-k of the upper tail is invariant under `u -> c u`, so the
  ## `min(l_common)` shift preserves the value. Without it, `exp(-l_common)`
  ## underflows to 0 for every draw once `l_common > 745` (the roaches
  ## regime), and the diagnostic is NA in the cells that need it.
  f <- lb_mixis_fixture()
  base <- .lb_mixis_terms(f$ll)
  hot <- .lb_mixis_terms(f$ll - 900)            # l_common ~ +900
  expect_true(all(hot$l_common > 745))
  expect_true(all(exp(-hot$l_common) == 0))
  expect_equal(.lb_mixis_k_common(hot$l_common),
               .lb_mixis_k_common(base$l_common), tolerance = 1e-12)
  expect_true(is.finite(.lb_mixis_k_common(hot$l_common)))
  ## Degenerate input is NA, never an error.
  bad <- base$l_common
  bad[1L] <- NA_real_
  expect_true(is.na(.lb_mixis_k_common(bad)))
  expect_true(is.na(.lb_mixis_k_common(numeric(0))))
})

# ── The joint cell-total MCSE ──────────────────────────────────────────

test_that("mixis_total_mcse is the joint influence-function MCSE, to 1e-12", {
  ## The joint MCSE written out on the unshifted `u = exp(-l_common)`:
  ## the ESS-corrected SD of `n * infl_u - sum_i infl_v_i`.
  direct_total <- function(l_common_mix, mixis_w, n_chains = 1L) {
    s <- nrow(mixis_w)
    n <- ncol(mixis_w)
    u <- exp(-l_common_mix)
    mean_u <- mean(u)
    mean_v <- colMeans(mixis_w)
    infl_u <- (u - mean_u) / mean_u
    infl_v <- sweep(mixis_w, 2, mean_v, "/") - 1
    phi_total <- n * infl_u - rowSums(infl_v)
    var_phi <- stats::var(phi_total)
    iter_per_chain <- s %/% n_chains
    ess_phi <- if (n_chains > 1L)
      as.numeric(posterior::ess_mean(matrix(phi_total, nrow = iter_per_chain,
                                            ncol = n_chains)))
    else as.numeric(posterior::ess_mean(phi_total))
    sqrt(var_phi / ess_phi)
  }
  f <- lb_mixis_fixture()
  tm <- .lb_mixis_terms(f$ll)
  v <- exp(tm$log_w)
  for (n_ch in c(1L, 4L))
    expect_equal(mixis_total_mcse(tm$l_common, v, n_ch),
                 direct_total(tm$l_common, v, n_ch),
                 tolerance = 1e-12, info = sprintf("n_chains = %d", n_ch))
  ## The balanced variant is the same helper on the alpha terms.
  la <- log(.lb_mixis_balanced_alpha(seq(-3, 0, length.out = f$N)))
  tb <- .lb_mixis_terms(f$ll, la)
  vb <- exp(tb$log_w)
  expect_equal(mixis_total_mcse(tb$l_common, vb, 4L),
               direct_total(tb$l_common, vb, 4L), tolerance = 1e-12)
})

test_that("the joint cell total is NOT the per-fold RSS", {
  ## The column is necessary because the per-fold MCSEs are correlated
  ## through the common term, so the RSS understates the joint total
  ## (`METHODS.md` §10.6, §10.7).
  f <- lb_mixis_fixture()
  tm <- .lb_mixis_terms(f$ll)
  v <- exp(tm$log_w)
  tot <- mixis_total_mcse(tm$l_common, v, 4L)
  rss <- sqrt(sum(.lb_mixis_mcse(tm$l_common, v, 4L)^2, na.rm = TRUE))
  expect_true(is.finite(tot))
  expect_true(is.finite(rss))
  expect_false(isTRUE(all.equal(tot, rss, tolerance = 1e-6)))
})

test_that("a degenerate mixture gives NA for every fold, never a plausible number", {
  ## A `mcycle_gp-accel_gp` shape: one observation's
  ## log-likelihood near -1e84 on the mixture draws. Without the guard the
  ## ratio cancels to exactly 0 for every other fold and to -1.9e84 for
  ## that one.
  f <- lb_mixis_fixture()
  ok <- .lb_mixis_terms(f$ll)
  expect_false(ok$degenerate)
  expect_true(all(is.finite(ok$elpd)))
  bad <- f$ll
  bad[, ncol(bad)] <- -1e84
  tb <- .lb_mixis_terms(bad)
  expect_true(tb$degenerate)
  expect_true(all(is.na(tb$elpd)))
  ## The guard also covers a non-finite common term.
  inf <- f$ll
  inf[1L, 1L] <- -Inf
  expect_true(.lb_mixis_terms(inf)$degenerate)
  ## Normal cells stay far below the bound: roaches reaches ~1150.
  big <- f$ll - 1150
  expect_false(.lb_mixis_terms(big)$degenerate)
  expect_equal(.lb_mixis_terms(big)$elpd, ok$elpd - 1150, tolerance = 1e-8)
})

test_that("mixis_total_mcse is NA on a non-finite input, and guards its shape", {
  f <- lb_mixis_fixture()
  tm <- .lb_mixis_terms(f$ll)
  v <- exp(tm$log_w)
  bad <- tm$l_common
  bad[1L] <- NA_real_
  expect_true(is.na(mixis_total_mcse(bad, v, 4L)))
  bad2 <- v
  bad2[1L, 1L] <- NA_real_
  expect_true(is.na(mixis_total_mcse(tm$l_common, bad2, 4L)))
  ## `u` is shifted by `min(l_common)` before `exp()`: the unshifted form
  ## `exp(-l_common)` underflows to 0 once `l_common > 745` (the roaches
  ## regime), and the shift is value-preserving because `u` enters only
  ## through `(u - mean u) / mean u`. The total is therefore finite there and
  ## equals the unshifted value where both exist.
  under <- .lb_mixis_terms(f$ll - 900)
  expect_true(all(under$l_common > 745))
  tot_under <- mixis_total_mcse(under$l_common, exp(under$log_w), 4L)
  expect_true(is.finite(tot_under))
  ## `.lb_mixis_terms(f$ll - 900)` shifts every l_common by the same
  ## constant and leaves log_w unchanged, so the total must not move.
  expect_equal(tot_under, mixis_total_mcse(tm$l_common, v, 4L),
               tolerance = 1e-10)
  expect_error(mixis_total_mcse(tm$l_common, as.numeric(v[, 1L]), 4L),
               "must be a matrix")
  expect_error(mixis_total_mcse(tm$l_common[-1L], v, 4L), "length\\(l_common\\)")
  expect_error(mixis_total_mcse(tm$l_common, v, 7L), "not divisible")
})

test_that("the MCSE is NA, never an error, on degenerate input", {
  f <- lb_mixis_fixture()
  tm <- .lb_mixis_terms(f$ll)
  bad <- tm$l_common
  bad[1L] <- NA_real_
  expect_true(all(is.na(.lb_mixis_mcse(bad, exp(tm$log_w), 4L))))
  ## A draw count that does not divide by the chain count falls back to
  ## one chain instead of raising.
  expect_length(.lb_mixis_mcse(tm$l_common, exp(tm$log_w), 7L), f$N)
  expect_error(.lb_mixis_mcse(tm$l_common[-1L], exp(tm$log_w), 4L),
               "l_common has")
})

# ── The common-u ESS of one rep ────────────────────────────────────────

## `u_s = 1 / m_s` with `m_s = exp(l_common[s])`, so `u` is
## `exp(-l_common)` up to a constant. Both ESS values are invariant
## under `u -> c u`.

test_that("the common-u MCMC ESS is ess_mean over the chains of u", {
  set.seed(42L)
  n_chains <- 4L
  s_draws <- 400L
  l_common <- stats::rnorm(s_draws, mean = 20, sd = 0.4)
  got <- .lb_mixis_ess_u(l_common, n_chains)
  u <- exp(-(l_common - min(l_common)))
  ## The draws are chain-stacked, so column j of the matrix is chain j.
  ref <- as.numeric(posterior::ess_mean(
    matrix(u, nrow = s_draws %/% n_chains, ncol = n_chains)))
  expect_equal(got$ess_u_mcmc, ref)
  ## One chain is a different value, so the reshape is not cosmetic.
  expect_false(isTRUE(all.equal(got$ess_u_mcmc,
                               .lb_mixis_ess_u(l_common, 1L)$ess_u_mcmc)))
  ## A draw count not divisible by the chain count gives NA: the chain
  ## boundaries are unknown. The Kish ESS does not use them and stays.
  odd <- .lb_mixis_ess_u(l_common, 3L)
  expect_true(is.na(odd$ess_u_mcmc))
  expect_equal(odd$ess_u_kish, .lb_mixis_ess_u(l_common, 1L)$ess_u_kish)
})

test_that("the common-u Kish ESS is 1 / sum(w^2) of the normalized weights", {
  set.seed(43L)
  l_common <- stats::rnorm(500L, mean = -5, sd = 1.5)
  got <- .lb_mixis_ess_u(l_common, 1L)
  u <- exp(-(l_common - min(l_common)))
  w <- u / sum(u)
  expect_equal(got$ess_u_kish, 1 / sum(w^2))
  expect_true(got$ess_u_kish > 0 && got$ess_u_kish <= length(l_common))
  ## Equal weights give the nominal draw count.
  flat <- .lb_mixis_ess_u(rep(3, 100L), 1L)
  expect_equal(flat$ess_u_kish, 100)
})

test_that("both ESS values are invariant under a shift of l_common", {
  set.seed(44L)
  l_common <- stats::rnorm(200L, mean = 0, sd = 0.8)
  a <- .lb_mixis_ess_u(l_common, 2L)
  ## A shift of `l_common` scales `u` by a constant. The log-space Kish
  ## ESS also survives a shift that would underflow `exp(-l_common)`.
  b <- .lb_mixis_ess_u(l_common + 800, 2L)
  expect_equal(a$ess_u_mcmc, b$ess_u_mcmc)
  expect_equal(a$ess_u_kish, b$ess_u_kish)
  expect_true(is.finite(b$ess_u_kish))
})

test_that("the balanced variant reports the ESS of its alpha-shifted weights", {
  set.seed(45L)
  ll <- matrix(stats::rnorm(200L * 3L, -1, 0.5), nrow = 200L)
  log_alpha <- log(c(0.2, 1, 0.6))
  terms <- .lb_mixis_terms(ll, log_alpha)
  got <- .lb_mixis_ess_u(terms$l_common, 1L)
  ## The same quantity from the fold matrix alone: `l_common` holds the
  ## `log alpha` shift, so the weights are the balanced ones.
  lcom <- matrixStats::rowLogSumExps(sweep(-ll, 2L, log_alpha, "+"))
  lw <- -lcom - matrixStats::logSumExp(-lcom)
  expect_equal(terms$l_common, lcom)
  expect_equal(got$ess_u_kish, exp(-matrixStats::logSumExp(2 * lw)))
  ## The unbalanced weights of the same matrix differ.
  expect_false(isTRUE(all.equal(
    got$ess_u_kish, .lb_mixis_ess_u(.lb_mixis_terms(ll)$l_common, 1L)$ess_u_kish)))
})

test_that("a non-finite l_common gives NA, not a number", {
  got <- .lb_mixis_ess_u(c(1, 2, Inf), 1L)
  expect_true(is.na(got$ess_u_mcmc))
  expect_true(is.na(got$ess_u_kish))
  expect_true(is.na(.lb_mixis_ess_u(numeric(0), 1L)$ess_u_kish))
})

test_that("the sidecar record carries the registry id of the variant", {
  expect_identical(.lb_mixis_method_id(list(balanced = FALSE)), "mixis")
  expect_identical(.lb_mixis_method_id(list(balanced = TRUE)), "mixis_bal")
  expect_identical(.lb_mixis_method_id(list(balanced = FALSE, int_mode = "an")),
                   "mixis_int_an")
  expect_identical(.lb_mixis_method_id(list(balanced = TRUE, int_mode = "an")),
                   "mixis_bal_int_an")
  ## The ISC variants: the `int_mode` value `la_isc` gives the two
  ## registry ids of the corrected methods.
  expect_identical(.lb_mixis_method_id(list(balanced = FALSE,
                                            int_mode = LB_MIXIS_INT_ISC)),
                   "mixis_int_la_isc")
  expect_identical(.lb_mixis_method_id(list(balanced = TRUE,
                                            int_mode = LB_MIXIS_INT_ISC)),
                   "mixis_bal_int_la_isc")
  for (id in c("mixis", "mixis_bal", "mixis_int_an", "mixis_bal_int_an",
               "mixis_int_la_isc", "mixis_bal_int_la_isc"))
    expect_false(is.null(METHOD_REGISTRY[[id]]), info = id)

  rec <- .lb_mixis_ess_u_record("mixis", stats::rnorm(100L), 1L, FALSE, "test")
  expect_identical(rec$method, "mixis")
  expect_true(is.finite(rec$ess_u_mcmc))
  expect_true(is.finite(rec$ess_u_kish))
  ## A degenerate rep reports NA, as its elpd and its Pareto-k do.
  deg <- .lb_mixis_ess_u_record("mixis_bal", stats::rnorm(100L), 1L, TRUE,
                                "test")
  expect_identical(deg$method, "mixis_bal")
  expect_true(is.na(deg$ess_u_mcmc))
  expect_true(is.na(deg$ess_u_kish))
})

test_that("the balanced mixture fit takes the mix seed plus the offset", {
  ## `fit_mixture()` and the ISC generated-quantities pass of
  ## `mixis_int_la_isc` read one function, so a pass and the fit whose
  ## draws it corrects cannot take different seeds. The offset keeps the
  ## two fits of one rep apart and stays inside the cell's seed block.
  expect_identical(.lb_mixture_seed("sleep", 1L, FALSE),
                   seed_for("sleep", 1L, "mix"))
  expect_identical(.lb_mixture_seed("sleep", 1L, TRUE),
                   seed_for("sleep", 1L, "mix") + 1000000L)
  expect_identical(LB_SEED_MIX_BAL, 1000000L)
  ## The default is the standard mixture.
  expect_identical(.lb_mixture_seed("sleep", 1L),
                   seed_for("sleep", 1L, "mix"))
  ## The offset plus the largest other term stays inside the block, so
  ## no cell's mixture seed reaches the next cell's block.
  expect_lt(LB_SEED_MIX_BAL + 2000000L + 999L, LB_SEED_CELL_BLOCK)
  ## Another cell and another rep take the same offset.
  expect_identical(.lb_mixture_seed("gcse_bb_group", 7L, TRUE),
                   seed_for("gcse_bb_group", 7L, "mix") + 1000000L)
})

# ── The estimators on a fixture ────────────────────────────────────────

## The fixtures hold no mixture fit (`tests/fixtures/README.md`), and
## fitting one needs CmdStan. The tests use the full-fit bundle as the
## "mixture" bundle. They test the arithmetic and the data flow; the
## resulting number is not a mixis estimate.
## `fixture_path()` is relative to the package root; `test_dir()` runs
## from `tests/testthat`, so resolve both.
lb_mixis_fixture_file <- function(cell, S = 1000L) {
  rel <- sprintf("%s_S%d.rds", cell, as.integer(S))
  p <- tryCatch(testthat::test_path("..", "fixtures", rel),
                error = function(e) NA_character_)
  if (!is.na(p) && file.exists(p)) return(p)
  fixture_path(cell, S)
}

lb_mixis_memo <- function(fx, key = "mixture_fit") {
  mix <- fx$full
  mix$meta$target <- "mix"
  memo <- memo_new()
  memo_get(memo, key, function() mix)
  memo
}

## elpd and MCSE must be finite on every checked fold; the Pareto-k is a
## GPD fit and can be NA on a single fold, so the test checks it
## across the rep instead.
lb_expect_mixis_row <- function(out, core, id) {
  expect_identical(names(out), method_columns(id))
  expect_true(is.finite(out[[sprintf("elpd_%s", id)]]))
  expect_true(is.finite(out[[sprintf("mcse_%s", id)]]))
  expect_true(is.numeric(out[[sprintf("k_%s", id)]]))
  ## The per-rep common-u Pareto-k (`METHODS.md` §10.6).
  expect_true(is.finite(out[[sprintf("k_%s_common", id)]]))
  expect_identical(out[[sprintf("k_%s_common", id)]], as.numeric(core$k_common))
  ## The per-rep joint cell-total MCSE, also one scalar per rep.
  expect_true(is.finite(out[[sprintf("mcse_%s_total", id)]]))
  expect_identical(out[[sprintf("mcse_%s_total", id)]],
                   as.numeric(core$mcse_total))
  ## The per-fold Jensen bias predictor: finite on every
  ## fold, and its fold sum is the plug-in sum plus n_folds times the
  ## common-u term.
  expect_true(all(is.finite(core$bias)))
  expect_true(is.finite(out[[sprintf("bias_jensen_%s", id)]]))
  expect_true(any(core$bias > 0))
  expect_true(out[[sprintf("bias_jensen_%s", id)]] %in% core$bias)
  expect_true(all(is.finite(core$elpd)))
  expect_true(any(is.finite(core$mcse)))
  expect_true(any(is.finite(core$k)))
}

test_that("est_mixis returns the registry columns and finite values (LOO)", {
  path <- lb_mixis_fixture_file("sleep")
  skip_if_not(file.exists(path), "fixture not fetched; see tests/fixtures/README.md")
  fx <- load_fixture(path)
  ad <- adapter_for("brms")
  spec <- resolve_model("sleep")
  memo <- lb_mixis_memo(fx)
  out <- est_mixis(ad, spec, fx$full, 1L, METHOD_REGISTRY$mixis$config, 1L,
                   lb_mixis_sampling, memo)
  ## The core is a per-rep object: every fold of the rep reads it.
  expect_true(memo_has(memo, "mixis_core"))
  ## The common-u ESS of the rep is a memo entry under a fold-free key.
  ## It reaches the fit-diagnostic sidecar, never a column.
  expect_true(memo_has(memo, "mixis_ess_u"))
  ess <- get("mixis_ess_u", envir = memo)
  expect_identical(ess$method, "mixis")
  expect_true(is.finite(ess$ess_u_mcmc))
  expect_true(is.finite(ess$ess_u_kish))
  expect_false(any(grepl("ess_u", names(out))))
  core <- get("mixis_core", envir = memo)
  lb_expect_mixis_row(out, core, "mixis")
  expect_equal(core$n_folds, fx$n_folds)
  expect_null(core$alpha)
  out2 <- est_mixis(ad, spec, fx$full, 2L, METHOD_REGISTRY$mixis$config, 1L,
                    lb_mixis_sampling, memo)
  expect_equal(out2$elpd_mixis, core$elpd[2L], tolerance = 1e-12)
  expect_false(isTRUE(all.equal(out$elpd_mixis, out2$elpd_mixis)))
  ## `k_mixis_common` is per rep: one scalar, computed once through the
  ## memo, repeated on every fold row. `k_mixis` is per fold and moves.
  expect_true(memo_has(memo, "mixis_k_common"))
  expect_length(core$k_common, 1L)
  expect_identical(out2$k_mixis_common, out$k_mixis_common)
  expect_false(isTRUE(all.equal(out$k_mixis, out2$k_mixis)))
  ## `mcse_mixis_total` is the same kind of per-rep scalar: computed
  ## once in the core, repeated on every fold row, and different from
  ## the per-fold `mcse_mixis`.
  expect_length(core$mcse_total, 1L)
  expect_identical(out2$mcse_mixis_total, out$mcse_mixis_total)
  expect_true(is.finite(out$mcse_mixis_total))
  expect_false(isTRUE(all.equal(out$mcse_mixis_total, out$mcse_mixis)))
})

test_that("est_mixis sums the group's observations on a LOGO cell", {
  path <- lb_mixis_fixture_file("sleep_group")
  skip_if_not(file.exists(path), "fixture not fetched; see tests/fixtures/README.md")
  fx <- load_fixture(path)
  ad <- adapter_for("brms")
  spec <- resolve_model("sleep_group")
  memo <- lb_mixis_memo(fx)
  out <- est_mixis(ad, spec, fx$full, 3L, METHOD_REGISTRY$mixis$config, 1L,
                   lb_mixis_sampling, memo)
  lb_expect_mixis_row(out, get("mixis_core", envir = memo), "mixis")
  ## The fold matrix is the group-summed log-likelihood that the `_wm.stan`
  ## programs emit as `log_lik_g_cond`.
  data <- ad$load_data(spec)
  mat <- .lb_mixis_fold_matrix(ad, spec, fx$full, data, "test", "mixture")
  expect_equal(ncol(mat), n_folds(spec, data))
  expect_lt(ncol(mat), ncol(fx$full$log_lik))   # folds are groups, not obs
  obs <- fold_obs(spec, data, 3L)
  expect_equal(mat[, 3L], rowSums(fx$full$log_lik[, obs, drop = FALSE]),
               tolerance = 1e-12)
})

test_that("est_mixis_bal uses its own mixture fit and its own columns", {
  path <- lb_mixis_fixture_file("sleep")
  skip_if_not(file.exists(path), "fixture not fetched; see tests/fixtures/README.md")
  fx <- load_fixture(path)
  ad <- adapter_for("brms")
  spec <- resolve_model("sleep")
  memo <- lb_mixis_memo(fx, key = "mixture_fit_bal")
  out <- est_mixis_bal(ad, spec, fx$full, 1L, METHOD_REGISTRY$mixis_bal$config,
                       1L, lb_mixis_sampling, memo)
  core <- get("mixis_core_bal", envir = memo)
  lb_expect_mixis_row(out, core, "mixis_bal")
  ## The balanced alpha comes from the PSIS pilot on the FULL fit, which
  ## needs no extra fit.
  expect_true(memo_has(memo, "psis_pilot_elpd"))
  e <- get("psis_pilot_elpd", envir = memo)
  expect_length(e, fx$n_folds)
  expect_equal(core$alpha, .lb_mixis_balanced_alpha(e), tolerance = 1e-12)
  ## Standard mixis does not read the balanced memo entry.
  expect_false(memo_has(memo, "mixture_fit"))
})

test_that("the balanced and the standard arm differ on the same draws", {
  ## Same "mixture" draws, two alphas: the balanced elpd must not equal
  ## the standard one, or the alpha never reached the estimator.
  path <- lb_mixis_fixture_file("sleep")
  skip_if_not(file.exists(path), "fixture not fetched; see tests/fixtures/README.md")
  fx <- load_fixture(path)
  ad <- adapter_for("brms")
  spec <- resolve_model("sleep")
  std <- est_mixis(ad, spec, fx$full, 5L, METHOD_REGISTRY$mixis$config, 1L,
                   lb_mixis_sampling, lb_mixis_memo(fx))
  bal <- est_mixis_bal(ad, spec, fx$full, 5L, METHOD_REGISTRY$mixis_bal$config,
                       1L, lb_mixis_sampling,
                       lb_mixis_memo(fx, "mixture_fit_bal"))
  expect_false(isTRUE(all.equal(std$elpd_mixis, bal$elpd_mixis_bal)))
})

# ── The refusal ────────────────────────────────────────────────────────

test_that("a missing mixture fit fails with a message that names it", {
  ## `adapter_base()` has no `standata()`, so `fit_mixture()` fails
  ## before it compiles anything. Each real failure here has this form:
  ## no mixture fit in the memo, and no way to make one.
  spec <- resolve_model("sleep")
  ad <- adapter_base(list(load_data = function(spec)
    readRDS(lb_path(resolve_model(spec)$data))))
  full <- fit_bundle(
    fit = NULL, model = NULL, standata = list(N = 180L),
    draws = posterior::as_draws_matrix(matrix(0, 4L, 1L,
                                              dimnames = list(NULL, "mu"))),
    log_lik = matrix(-1, 4L, 180L),
    diag = list(init_kind = "random", n_divergent = 0,
                n_max_treedepth = 0, min_ebfmi = 1.2),
    meta = list(cell = "sleep", rep_id = 1L, target = "full", S = 4L,
                seed = 1L))
  expect_null(full$fit)
  err <- tryCatch(est_mixis(ad, spec, full, 1L, list(balanced = FALSE), 1L,
                            lb_mixis_sampling, memo_new()),
                  error = conditionMessage)
  expect_match(err, "mixture-proposal fit")
  expect_match(err, "mixture_fit")
  expect_match(err, "not implemented")          # the underlying cause
})

test_that("a NULL memo entry is refused, not silently used", {
  memo <- memo_new()
  memo_get(memo, "mixture_fit", function() NULL)
  expect_error(est_mixis(adapter_base(), resolve_model("sleep"), NULL, 1L,
                         list(), 1L, lb_mixis_sampling, memo),
               "holds NULL")
})

# ── The mixture fit is per rep, not per fold ───────────────────────────

## A counting stub: `fit_mixture()` returns a trivial bundle and records
## how many times it ran. No CmdStan, no data, no Stan program.
lb_counting_adapter <- function(counter) adapter_base(list(
  fit_mixture = function(spec, rep_id, sampling, data = NULL, alpha = NULL) {
    counter$n <- counter$n + 1L
    list(tag = "mix", rep_id = as.integer(rep_id), alpha = alpha,
         meta = list(cell = resolve_model(spec)$id, target = "mix"))
  }))

test_that("the mixture fit is cached per (cell, rep), across per-fold memos", {
  ## `mixture_fit` / `mixture_fit_bal` are not memo entries: the worker
  ## makes one memo per fold, so a memo entry would refit the mixture on
  ## every fold. They are in the process
  ## cache `.lb_rep_fit()`, keyed by `(cell, rep_id, "mix"/"mix_bal")`.
  clear_rep_fit_cache()
  on.exit(clear_rep_fit_cache(), add = TRUE)
  counter <- new.env(parent = emptyenv())
  counter$n <- 0L
  ad <- lb_counting_adapter(counter)
  spec <- resolve_model("sleep")
  cfg <- list(balanced = FALSE)
  fit <- function(rep_id, memo)
    .lb_mixis_fit(ad, spec, cfg, rep_id, lb_mixis_sampling, NULL, NULL, memo,
                  "test")
  ## Two new memos, same rep: one fit.
  a <- fit(1L, memo_new())
  b <- fit(1L, memo_new())
  expect_identical(counter$n, 1L)
  expect_identical(a, b)
  ## A `NULL` memo (the documented way to call an estimator outside
  ## `run_task()`) uses the same cache.
  expect_identical(fit(1L, NULL), a)
  expect_identical(counter$n, 1L)
  ## The next rep evicts and refits, exactly once.
  c2 <- fit(2L, memo_new())
  expect_identical(counter$n, 2L)
  expect_identical(c2$rep_id, 2L)
  expect_identical(fit(2L, memo_new()), c2)
  expect_identical(counter$n, 2L)
  ## The balanced mixture is a different slot, so it is a second fit and it
  ## does not evict the standard one.
  bal <- .lb_mixis_fit(ad, spec, list(balanced = TRUE), 2L, lb_mixis_sampling,
                       NULL, c(0.5, 1), memo_new(), "test")
  expect_identical(counter$n, 3L)
  expect_equal(bal$alpha, c(0.5, 1))
  expect_identical(fit(2L, memo_new()), c2)
  expect_identical(counter$n, 3L)
  ## Another cell is another slot again.
  .lb_mixis_fit(ad, resolve_model("sleep_group"), cfg, 2L, lb_mixis_sampling,
                NULL, NULL, memo_new(), "test")
  expect_identical(counter$n, 4L)
  ## `clear_rep_fit_cache()` is what the worker calls between reps.
  clear_rep_fit_cache()
  fit(2L, memo_new())
  expect_identical(counter$n, 5L)
})

test_that("a mixture bundle in the memo still takes precedence over the cache", {
  ## The documented injection point: the fixture-based tests above put a
  ## bundle in the memo, and no fit runs.
  clear_rep_fit_cache()
  on.exit(clear_rep_fit_cache(), add = TRUE)
  counter <- new.env(parent = emptyenv())
  counter$n <- 0L
  ad <- lb_counting_adapter(counter)
  memo <- memo_new()
  injected <- list(tag = "injected")
  memo_get(memo, "mixture_fit", function() injected)
  got <- .lb_mixis_fit(ad, resolve_model("sleep"), list(balanced = FALSE), 1L,
                       lb_mixis_sampling, NULL, NULL, memo, "test")
  expect_identical(got, injected)
  expect_identical(counter$n, 0L)
  ## Nothing went into the process cache, so a later fold that
  ## does not inject still fits.
  .lb_mixis_fit(ad, resolve_model("sleep"), list(balanced = FALSE), 1L,
                lb_mixis_sampling, NULL, NULL, memo_new(), "test")
  expect_identical(counter$n, 1L)
})

test_that("`balanced` is the method identity, not a caller switch", {
  ad <- adapter_base()
  expect_error(est_mixis(ad, resolve_model("sleep"), NULL, 1L,
                         list(balanced = TRUE), 1L, lb_mixis_sampling,
                         memo_new()),
               "est_mixis_bal")
  expect_error(est_mixis_bal(ad, resolve_model("sleep"), NULL, 1L,
                             list(balanced = FALSE), 1L, lb_mixis_sampling,
                             memo_new()),
               "identity")
})

test_that("the registry entries reach the MixIS estimators", {
  for (id in c("mixis", "mixis_bal")) {
    e <- METHOD_REGISTRY[[id]]
    expect_identical(e$needs, if (id == "mixis_bal") "mixture_fit_bal" else "mixture_fit",
                     info = id)
    expect_identical(e$columns,
                     sprintf(c("elpd_%s", "mcse_%s", "k_%s", "k_%s_common",
                               "mcse_%s_total", "bias_jensen_%s"), id),
                     info = id)
    expect_true(is.function(get(sprintf("est_%s", id))), info = id)
  }
  expect_false(isTRUE(METHOD_REGISTRY$mixis$config$balanced))
  expect_true(isTRUE(METHOD_REGISTRY$mixis_bal$config$balanced))
})

# ── Adapter: the Stan program of the mixture ───────────────────────────

test_that("mixture_target picks the declared source per cell", {
  ## separate_stan: the cell ships a second program.
  for (cell in c("sleep", "sleep_group")) {
    tg <- mixture_target(cell)
    expect_identical(tg$mode, "separate_stan", info = cell)
    expect_identical(basename(tg$stan_file),
                     basename(resolve_model(cell)$programs$mixis), info = cell)
    expect_identical(tg$standata_patch, list(mixis = 1L), info = cell)
    expect_false(tg$alpha_patch, info = cell)
  }
  expect_identical(basename(mixture_target("sleep")$stan_file),
                   "sleep_brms_wm.stan")
  expect_identical(basename(mixture_target("sleep_group")$stan_file),
                   "sleep_group_wm.stan")
  ## data_flag: base and mixture are one program.
  tg <- mixture_target("voice")
  expect_identical(tg$mode, "data_flag")
  expect_identical(basename(tg$stan_file), "voice_horseshoe_w.stan")
  tg <- mixture_target("Mh_data-Mh_model")
  expect_identical(tg$mode, "data_flag")
  ## No `mixture_stan` declared, so it falls back to the base program.
  expect_identical(basename(tg$stan_file),
                   basename(resolve_model("Mh_data-Mh_model")$stan))
  expect_identical(tg$standata_patch, list(mixis = 1L))
})

test_that("a cell with no mixture program refuses, it does not NA-pad", {
  err <- tryCatch(mixture_target("verbagg_m1_group"), error = conditionMessage)
  expect_match(err, "mixis_mode")
  expect_match(err, "psis_int_la")               # what the cell does support
})

test_that("alpha turns the target into the balanced one", {
  a <- c(1, 0.5, 0.25)
  tg <- mixture_target("sleep", a)
  expect_true(tg$alpha_patch)
  expect_equal(tg$standata_patch$mixis_alpha, a)
  expect_identical(tg$standata_patch$mixis, 1L)
  expect_error(mixture_target("sleep", c(1, -1)), "non-negative")
  expect_error(mixture_target("sleep", c(1, NA)), "non-negative")
})

test_that("every mixis-capable cell resolves to an existing Stan file", {
  ids <- Filter(function(id)
    !identical(resolve_model(id)$adapter_opts$mixis_mode %||% "none", "none"),
    registry_ids())
  expect_gt(length(ids), 20L)
  for (id in ids) expect_true(file.exists(mixture_target(id)$stan_file),
                              info = id)
  ## The three `verbagg_m*` cells are the only ones without a mixture
  ## program.
  expect_identical(setdiff(registry_ids(), ids),
                   c("verbagg_m1_group", "verbagg_m2_group", "verbagg_m3_group"))
})

# ── Adapter: the alpha patch of a Stan source ─────────────────────────

test_that("the alpha patch adds mixis_alpha and tilts the mixture term", {
  ## The alpha patch of the Stan source (`METHODS.md` §5.2), on the LOO
  ## and the LOGO shape: the dimension of `mixis_alpha` is read from the
  ## declaration of the variable inside `log_sum_exp(-.)`, so it is `N`
  ## for a LOO program and `N_1` for a LOGO one.
  cases <- list(c(cell = "sleep", var = "log_lik", dim = "N"),
                c(cell = "sleep_group", var = "log_lik_g_cond", dim = "N_1"))
  for (cs in cases) {
    src <- mixture_target(cs[["cell"]])$stan_file
    orig <- readLines(src)
    patched <- .lb_alpha_stan_source(src)
    expect_length(patched, length(orig) + 1L)
    decl <- sprintf("  vector<lower=0>[%s] mixis_alpha;  // per-fold MixIS weights",
                    cs[["dim"]])
    ## The declaration is in the data block, right after the flag.
    flag <- grep("int<lower=0,\\s*upper=1>\\s*mixis;", patched)
    expect_identical(patched[flag[1L] + 1L], decl, info = cs[["cell"]])
    tilt <- sprintf("log_sum_exp(log(mixis_alpha) - %s)", cs[["var"]])
    expect_true(any(grepl(tilt, patched, fixed = TRUE)), info = cs[["cell"]])
    expect_false(any(grepl(sprintf("log_sum_exp(-%s)", cs[["var"]]), patched,
                           fixed = TRUE)), info = cs[["cell"]])
    ## Nothing else changed: every new line is an alpha line.
    expect_true(all(grepl("mixis_alpha", setdiff(patched, orig), fixed = TRUE)),
                info = cs[["cell"]])
  }
})

test_that("the alpha patch passes log(mixis_alpha) to the stable mixis_term form", {
  ## roaches writes the likelihood and the mixture term as one
  ## `mixis_term(log_lik, rep_vector(0.0, N))` call.
  src <- mixture_target("roaches")$stan_file
  orig <- readLines(src)
  expect_true(any(grepl("mixis_term(log_lik, rep_vector(0.0, N))", orig, fixed = TRUE)))
  patched <- .lb_alpha_stan_source(src)
  expect_length(patched, length(orig) + 1L)
  flag <- grep("int<lower=0,\\s*upper=1>\\s*mixis;", patched)
  expect_identical(patched[flag[1L] + 1L],
                   "  vector<lower=0>[N] mixis_alpha;  // per-fold MixIS weights")
  expect_true(any(grepl("mixis_term(log_lik, log(mixis_alpha))", patched, fixed = TRUE)))
  expect_false(any(grepl("rep_vector(0.0, N))", patched, fixed = TRUE)))
  expect_true(all(grepl("mixis_alpha", setdiff(patched, orig), fixed = TRUE)))
  ## The function definition itself is not touched.
  expect_identical(grep("real mixis_term", patched, value = TRUE),
                   grep("real mixis_term", orig, value = TRUE))
  ## Two calls on different vectors are refused, not patched to one name.
  tmp <- tempfile(fileext = ".stan")
  writeLines(c("data { int N; int<lower=0,upper=1> mixis; }",
               "model { vector[N] log_lik; vector[N] other;",
               "  target += mixis_term(log_lik, rep_vector(0.0, N));",
               "  target += mixis_term(other, rep_vector(0.0, N)); }"), tmp)
  expect_error(.lb_alpha_stan_source(tmp), "different vectors")
  ## Both forms in one program are refused; a comment does not count.
  writeLines(c("data { int N; int<lower=0,upper=1> mixis; }",
               "model { vector[N] log_lik;",
               "  // not log_sum_exp(-log_lik)",
               "  target += mixis_term(log_lik, rep_vector(0.0, N));",
               "  target += log_sum_exp(-log_lik); }"), tmp)
  expect_error(.lb_alpha_stan_source(tmp), "both")
})

test_that("a source without a mixture term or without the flag is refused", {
  tmp <- tempfile(fileext = ".stan")
  writeLines(c("data { int N; }", "model { target += 0; }"), tmp)
  expect_error(.lb_alpha_stan_source(tmp), "mixture term")
  writeLines(c("data { int N; vector[N] log_lik; }",
               "model { target += log_sum_exp(-log_lik); }"), tmp)
  expect_error(.lb_alpha_stan_source(tmp), "mixis")
})

test_that("the patched file is written once and reused", {
  src <- mixture_target("sleep")$stan_file
  a <- .lb_alpha_stan_file(src)
  expect_true(file.exists(a))
  expect_identical(basename(a), "balpha_sleep_brms_wm.stan")
  before <- file.mtime(a)
  b <- .lb_alpha_stan_file(src)
  expect_identical(a, b)
  expect_identical(file.mtime(b), before)
  expect_identical(readLines(a), .lb_alpha_stan_source(src))
})

# ── Adapter: the mixture members ──────────────────────────────────────

test_that("both adapters carry fit_mixture and log_lik_upars", {
  for (cls in c("brms", "stan")) {
    ad <- adapter_for(cls)
    expect_true(is.function(ad$fit_mixture), info = cls)
    expect_true(is.function(ad$log_lik_upars), info = cls)
    ## The internal member is the overridden one, not the base.
    expect_true(is.function(ad$internal_member("log_lik_upars")), info = cls)
  }
})

test_that("log_lik_upars refuses a draws-only bundle with a useful message", {
  b <- fit_bundle(
    fit = NULL, model = NULL, standata = list(N = 2L),
    draws = posterior::as_draws_matrix(matrix(0, 2L, 1L,
                                              dimnames = list(NULL, "mu"))),
    log_lik = NULL,
    diag = list(init_kind = "random", n_divergent = 0,
                n_max_treedepth = 0, min_ebfmi = 1.2),
    meta = list(cell = "sleep", rep_id = 1L, target = "full", S = 2L,
                seed = 1L))
  expect_error(adapter_for("brms")$log_lik_upars(b, 1L), "no fit object")
  expect_error(adapter_for("stan")$log_lik_upars(b, 1L), "no fit object")
  ## A stan bundle also needs the model: the generated-quantities block
  ## evaluates log_lik at the perturbed draws.
  b$fit <- structure(list(), class = "CmdStanMCMC")
  expect_error(adapter_for("stan")$log_lik_upars(b, 1L), "CmdStanModel")
})

test_that("fit_mixture validates alpha against the fold count before fitting", {
  ## The check runs before `standata()`, so the message is about alpha
  ## and nothing is compiled.
  ad <- adapter_base(list(load_data = function(spec)
    readRDS(lb_path(resolve_model(spec)$data))))
  spec <- resolve_model("sleep")
  data <- ad$load_data(spec)
  expect_error(ad$fit_mixture(spec, 1L, lb_mixis_sampling, data,
                              alpha = rep(1, 3L)),
               "alpha has 3 entries")
  ## A cell with no mixture program never reaches the fit either.
  expect_error(ad$fit_mixture(resolve_model("verbagg_m1_group"), 1L,
                              lb_mixis_sampling,
                              list(data = data.frame(id = 1:2))),
               "mixis_mode")
})

test_that("the mixture seed differs from the full fit and from the standard mixture", {
  ## `seed_for(spec, rep, "mix")` is the alpha = 1 mixture. The balanced
  ## fit is a different fit of the same rep and gets its own seed, inside
  ## the cell's seed block.
  s_full <- seed_for("sleep", 1L, "full")
  s_mix <- seed_for("sleep", 1L, "mix")
  s_bal <- s_mix + 1000000L
  expect_false(s_mix == s_full)
  expect_false(s_bal == s_mix)
  ## Still inside this cell's block, so it collides with no other cell.
  expect_lt(s_bal - (s_full - 1L), LB_SEED_CELL_BLOCK)
})
