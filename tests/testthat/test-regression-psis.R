## test-regression-psis.R --- stored-value regression tests for
## `est_psis()` on the fixture bundles (sleep, Mh_data-Mh_model,
## sleep_group), and for `psis_elpd_fold()` on the sleep log-likelihood
## matrix.
##
## The fixtures are not in git (`tests/fixtures/README.md`); without them
## these tests skip. Each test compares with `_expected/psis.rds`
## (relative tolerance 1e-10). See `helper-regression.R` and
## `_expected/make_expected.R`.

REG_MODULE <- "psis"

rg_fixture_or_skip <- function(cell, S = 1000) {
  path <- reg_fixture_path(cell, S)
  skip_if_not(file.exists(path),
              sprintf("%s fixture not fetched; see tests/fixtures/README.md",
                      basename(path)))
  load_fixture(path)
}

## The chain count of a fixture.
rg_fixture_chains <- function(fx) {
  n <- attr(fx$full$draws, "nchains")
  as.integer(n %||% fx$sampling$chains %||% 1L)
}

# ── sleep: brms / loo / psis ───────────────────────────────────────────

test_that("est_psis gives the stored rows on the sleep fixture", {
  fx <- rg_fixture_or_skip("sleep")
  spec <- resolve_model("sleep")
  ad <- adapter_base(list(
    load_data = function(spec) list(data = data.frame(i = seq_len(fx$n_obs)))))
  expect_identical(ncol(fx$full$log_lik), as.integer(fx$n_obs))
  memo <- memo_new()
  for (f in 1:3) {
    out <- est_psis(ad, spec, fx$full, f, list(), fx$rep_id, fx$sampling, memo)
    expect_identical(names(out), method_columns("psis"))
    expect_regression(as.list(out), REG_MODULE, sprintf("est_psis_sleep_fold%d", f))
  }
})

test_that("psis_elpd_fold on one column equals the whole-matrix call (sleep)", {
  ## PSIS is independent per fold, so an estimator can score one column
  ## at a time.
  fx <- rg_fixture_or_skip("sleep")
  ll <- fx$full$log_lik
  n_ch <- rg_fixture_chains(fx)
  whole <- suppressWarnings(loo::loo(ll, r_eff = 1))
  for (f in 1:3) {
    one <- psis_elpd_fold(ll[, f], n_chains = n_ch)
    expect_identical(as.numeric(one$elpd),
                     as.numeric(whole$pointwise[f, "elpd_loo"]))
    expect_identical(as.numeric(one$k),
                     as.numeric(whole$diagnostics$pareto_k[f]))
    ## The stored key holds the loo variant (`mcse_loopkg`, `r_eff_lik`)
    ## under the names `mcse`, `r_eff`; the `_infl` key the default.
    loo_vals <- list(elpd = one$elpd, k = one$k, mcse_reff1 = one$mcse_reff1,
                     mcse = one$mcse_loopkg, r_eff = one$r_eff_lik)
    expect_regression(loo_vals, REG_MODULE,
                      sprintf("psis_elpd_fold_sleep_fold%d", f))
    expect_regression(one[c("mcse", "r_eff")], REG_MODULE,
                      sprintf("psis_elpd_fold_sleep_fold%d_infl", f))
  }
})

# ── Mh_data-Mh_model: stan / loo / psis ────────────────────────────────

test_that("est_psis gives the stored rows on the Mh stan fixture", {
  fx <- rg_fixture_or_skip("Mh_data-Mh_model")
  spec <- resolve_model("Mh_data-Mh_model")
  expect_identical(spec$class, "stan")
  ad <- adapter_base(list(
    load_data = function(spec) list(N = as.integer(fx$n_obs),
                                    weights = rep(1, fx$n_obs))))
  memo <- memo_new()
  for (f in 1:3) {
    out <- est_psis(ad, spec, fx$full, f, list(), fx$rep_id, fx$sampling, memo)
    expect_identical(names(out), method_columns("psis"))
    expect_regression(as.list(out), REG_MODULE, sprintf("est_psis_Mh_fold%d", f))
  }
})

# ── sleep_group: brms / logo / psis ───────────────────────────────

test_that("est_psis gives the stored rows on the sleep_group fixture", {
  fx <- rg_fixture_or_skip("sleep_group")
  spec <- resolve_model("sleep_group")
  j1 <- as.integer(fx$full$standata$J_1)
  expect_identical(length(j1), as.integer(fx$n_obs))
  data <- list(data = stats::setNames(
    data.frame(g = sprintf("g%03d", j1), stringsAsFactors = FALSE),
    spec$group_col))
  ad <- adapter_base(list(load_data = function(spec) data))
  ## Fold g holds the observations of group level g.
  for (f in 1:3)
    expect_identical(as.integer(fold_obs(spec, data, f)),
                     as.integer(which(j1 == f)),
                     info = sprintf("fold %d membership", f))
  memo <- memo_new()
  for (f in 1:3) {
    out <- est_psis(ad, spec, fx$full, f, list(), fx$rep_id, fx$sampling,
                    memo)
    expect_identical(names(out), method_columns("psis"))
    expect_regression(as.list(out), REG_MODULE,
                      sprintf("est_psis_sleep_group_fold%d", f))
  }
})
