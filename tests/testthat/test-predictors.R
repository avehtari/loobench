## test-predictors.R --- the bounds of the bias predictors: the hybrid
## bound, and the per-cell physical bound `y_bound()` of the two
## adapters.

# ── 1. The hybrid bound ────────────────────────────────────────────────

test_that("the hybrid bound is min(physical, full-data) or NA", {
  expect_identical(.lb_hybrid_bound(1, 0.25), 0.25)
  expect_identical(.lb_hybrid_bound(0.1, 0.25), 0.1)
  expect_identical(.lb_hybrid_bound(Inf, 3), 3)
  expect_identical(.lb_hybrid_bound(1, NA_real_), NA_real_)
  expect_identical(.lb_hybrid_bound(1, Inf), NA_real_)
  expect_identical(.lb_hybrid_bound(1, 0), NA_real_)
  expect_identical(.lb_hybrid_bound(1, NULL), NA_real_)
})

# ── 2. The adapters' physical bounds ───────────────────────────────────

## A draws-only bundle with the members `y_bound()` reads.
lb_pred_bundle <- function(cell, standata, draws = NULL, family = NULL) {
  if (!is.null(family)) attr(standata, "lb_family_name") <- family
  list(standata = standata, draws = draws, meta = list(cell = cell))
}

test_that("adapter_stan()$y_bound is the per-cell likelihood upper bound", {
  yb <- adapter_stan()$y_bound
  set.seed(3L)
  sig <- stats::rgamma(400, 4, 8)
  ## phase2a, poisson: dpois(y_i, y_i), 1 at y = 0.
  b <- lb_pred_bundle("phase2a", list(y = c(0, 3, 7)))
  expect_identical(yb(b, 1L), 1)
  expect_equal(yb(b, 2L), stats::dpois(3, 3))
  ## phase3, gaussian: the soft bound from the fold refit's `sigma`.
  b <- lb_pred_bundle("phase3", list(y = c(0.3, -1)),
                      draws = posterior::as_draws_matrix(cbind(sigma = sig)))
  expect_equal(yb(b, 2L),
               1 / (unname(stats::quantile(sig, 0.05)) * sqrt(2 * pi)))
  ## The binomial / bernoulli posteriordb cells: 1 (`.pdb_family_y_max`).
  for (id in c("Mh_data-Mh_model", "Mtbh_data-Mtbh_model",
               "Mth_data-Mth_model", "lsat_data-lsat_model"))
    expect_identical(yb(lb_pred_bundle(id, list(y = 1)), 1L), 1, info = id)
  ## mcycle_gp: its program has no `sigma` variable, so `Inf`.
  b <- lb_pred_bundle("mcycle_gp-accel_gp", list(Y = c(1, 2)),
                      draws = posterior::as_draws_matrix(cbind(Intercept = sig)))
  expect_identical(yb(b, 1L), Inf)
})

test_that("adapter_brms()$y_bound is per observation, multiplied over a group", {
  yb <- adapter_brms()$y_bound
  set.seed(4L)
  sig <- stats::rgamma(400, 4, 8)
  smin <- unname(stats::quantile(sig, 0.05))
  ## LOO gaussian: one observation.
  b <- lb_pred_bundle("sleep", list(Y = c(1, 2, 3)),
                      draws = posterior::as_draws_matrix(cbind(sigma = sig)),
                      family = "gaussian")
  expect_equal(yb(b, 2L), 1 / (smin * sqrt(2 * pi)))
  ## LOGO: the product of the per-observation bounds (n_g = 1 each).
  expect_equal(yb(b, 1:3), (1 / (smin * sqrt(2 * pi)))^3)
  ## Count family: no sigma needed.
  b <- lb_pred_bundle("roaches", list(Y = c(0, 4, 2)), family = "poisson")
  expect_equal(yb(b, c(2L, 3L)), stats::dpois(4, 4) * stats::dpois(2, 2))
  expect_identical(yb(b, 1L), 1)
  ## Bounded families.
  b <- lb_pred_bundle("gcse_bb_group", list(Y = c(3, 4)),
                      family = "beta_binomial")
  expect_identical(yb(b, 1:2), 1)
  ## voice: the hand-coded program; the Bernoulli bound 1.
  expect_identical(yb(lb_pred_bundle("voice", list(y = c(0, 1))), 2L), 1)
  ## A gaussian bundle without sigma draws: the fallback `Inf`.
  b <- lb_pred_bundle("sleep", list(Y = c(1, 2)), family = "gaussian")
  expect_identical(yb(b, 1L), Inf)
})
