## test-memo.R --- the per-fold cache (`R/memo.R`).
##
## `memo_purge_fold()` exists because one memo per task keeps the fold
## refit and the bridge intermediates of every fold. A 16G row then runs
## out of memory. The tests check the key convention that the purge
## uses (`fold_refit_<f>` and `...fold<f>` followed by `_` or the
## end of the key).

# ── Accessors ──────────────────────────────────────────────────────────

test_that("memo_get computes once and memo_has sees it", {
  m <- memo_new()
  n <- 0L
  f <- function() { n <<- n + 1L; "v" }
  expect_false(memo_has(m, "x"))
  expect_identical(memo_get(m, "x", f), "v")
  expect_identical(memo_get(m, "x", f), "v")
  expect_equal(n, 1L)
  expect_true(memo_has(m, "x"))
})

test_that("a NULL memo disables the cache", {
  n <- 0L
  f <- function() { n <<- n + 1L; NULL }
  expect_null(memo_get(NULL, "x", f))
  expect_null(memo_get(NULL, "x", f))
  expect_equal(n, 2L)
  expect_false(memo_has(NULL, "x"))
})

# ── Purge ──────────────────────────────────────────────────────────────

fill_memo <- function() {
  m <- memo_new()
  keys <- c("data", "log_lik", "isc_log_lik", "intpsis_fit",
            "marginal_bridge_full", "psis_pilot_elpd",
            "integrated_log_lik_mixture", "mixis_core", "mixis_core_bal",
            "mixis_k_common", "mixis_ess_u", "mixis_ess_u_bal",
            "mixture_fit", "mixture_fit_bal",
            "fold_refit_3", "fold_refit_31", "fold_refit_13",
            "bridge_fold3_ij0", "bridge_fold3_ij1", "bridge_fold31_ij0",
            "brute_fold3", "brute_fold13",
            "brute_mm_fold3_b1_g0_k0.700000",
            "psis_mm_fold3_k0.700000_i30_s1_c1",
            "psis_mm_fold30_k0.700000_i30_s1_c1",
            "marginal_bridge_fold3", "marginal_bridge_fold33")
  for (k in keys) memo_get(m, k, function() k)
  m
}

test_that("memo_purge_fold removes every key of that fold and nothing else", {
  m <- fill_memo()
  before <- ls(m)
  gone <- memo_purge_fold(m, 3L)
  expect_setequal(gone, c("fold_refit_3", "bridge_fold3_ij0",
                          "bridge_fold3_ij1", "brute_fold3",
                          "brute_mm_fold3_b1_g0_k0.700000",
                          "psis_mm_fold3_k0.700000_i30_s1_c1",
                          "marginal_bridge_fold3"))
  expect_setequal(ls(m), setdiff(before, gone))
  ## Folds 13, 30, 31, 33 share digits with 3 and must stay.
  expect_true(memo_has(m, "fold_refit_31"))
  expect_true(memo_has(m, "fold_refit_13"))
  expect_true(memo_has(m, "bridge_fold31_ij0"))
  expect_true(memo_has(m, "brute_fold13"))
  expect_true(memo_has(m, "psis_mm_fold30_k0.700000_i30_s1_c1"))
  expect_true(memo_has(m, "marginal_bridge_fold33"))
  ## Cell-level entries are untouched.
  for (k in c("data", "log_lik", "isc_log_lik", "intpsis_fit",
              "marginal_bridge_full", "psis_pilot_elpd",
              "integrated_log_lik_mixture", "mixis_core", "mixis_core_bal",
              "mixis_k_common", "mixis_ess_u", "mixis_ess_u_bal",
              "mixture_fit", "mixture_fit_bal"))
    expect_true(memo_has(m, k), info = k)
})

test_that("memo_purge_fold on a fold with no entries is a no-op", {
  m <- fill_memo()
  before <- ls(m)
  expect_identical(memo_purge_fold(m, 99L), character(0))
  expect_identical(ls(m), before)
})

test_that("memo_purge_fold accepts a NULL memo and rejects bad input", {
  expect_identical(memo_purge_fold(NULL, 1L), character(0))
  expect_error(memo_purge_fold(list(), 1L), "expected an environment")
  expect_error(memo_purge_fold(memo_new(), c(1L, 2L)), "single integer")
  expect_error(memo_purge_fold(memo_new(), NA), "single integer")
})
