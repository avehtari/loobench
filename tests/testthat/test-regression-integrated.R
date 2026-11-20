## test-regression-integrated.R --- stored-value regression tests for the
## integrated methods: the post-GQ PSIS step `.lb_int_psis_fold()` and
## `.lb_int_reff()`, and the Laplace approximation of mode `la`:
## `group_log_lik_latent()`, `laplace_log_integrand()`,
## `laplace_marginal()` and `fd_hessian()`.
##
## Inputs are synthetic, from fixed seeds; no Stan run. Each test
## compares with `_expected/integrated.rds` (relative tolerance 1e-10).
## See `helper-regression.R` and `_expected/make_expected.R`.

REG_MODULE <- "integrated"

## An integrated log-likelihood matrix: a level per fold plus a heavy tail, so
## that the PSIS smoothing and the GPD fit both have an effect.
rg_int_matrix <- function(S = 800L, n = 6L, seed = 20260921L) {
  set.seed(seed)
  m <- matrix(0, S, n)
  for (j in seq_len(n))
    m[, j] <- -2 - 0.3 * j + stats::rt(S, df = 4) * (0.2 + 0.1 * j)
  m
}

# ── 1. The post-GQ arithmetic ──────────────────────────────────────────

test_that(".lb_int_psis_fold gives the stored per-fold PSIS values", {
  m <- rg_int_matrix(S = 800L, n = 6L)
  for (g in seq_len(ncol(m))) {
    got <- .lb_int_psis_fold(m[, g], n_chains = 4L)
    ## The `int_psis_fold<g>` key holds the loo variant under the name
    ## `mcse`; the `_infl` key holds the default.
    expect_regression(list(elpd = got$elpd, k = got$k,
                           mcse_reff1 = got$mcse_reff1, mcse = got$mcse_loopkg),
                      REG_MODULE, sprintf("int_psis_fold%d", g))
    expect_regression(got[c("mcse", "r_eff")], REG_MODULE,
                      sprintf("int_psis_fold%d_infl", g))
    ## Both MCSEs divide a relative variance by r_eff <= 1, and
    ## log1p(x) <= x, so neither is smaller than the r_eff = 1 plug-in.
    ## The relative 1e-12 allows for the last bit.
    expect_gte(got$mcse, got$mcse_reff1 * (1 - 1e-12))
    expect_gte(got$mcse_loopkg, got$mcse_reff1 * (1 - 1e-12))
  }
  ## With `r_eff = 1` the elpd and k are the ones of `loo::loo()`.
  lo <- suppressWarnings(loo::loo(m, r_eff = 1))
  expect_equal(vapply(seq_len(ncol(m)), function(g)
    .lb_int_psis_fold(m[, g], n_chains = 4L)$elpd, numeric(1)),
    as.numeric(lo$pointwise[, "elpd_loo"]), tolerance = 1e-10)
})

test_that(".lb_int_reff gives the stored r_eff and NULL when not defined", {
  m <- rg_int_matrix(S = 800L, n = 6L)
  r <- .lb_int_reff(m, 4L)
  expect_length(r, 6L)
  expect_regression(r, REG_MODULE, "int_reff_chains4")
  ## `relative_eff()` needs `S %% n_chains == 0`.
  expect_null(.lb_int_reff(m, 3L))
  expect_null(.lb_int_reff(m, NA_integer_))
})

# ── 2. The Laplace approximation of mode `la` ──────────────────────────

rg_la_case <- function(family, m1, seed = 7L) {
  set.seed(seed)
  ng <- 8L
  zg <- cbind(1, stats::rnorm(ng))[, seq_len(m1), drop = FALSE]
  kcov <- if (m1 == 1L) matrix(0.7, 1, 1)
          else matrix(c(0.9, 0.25, 0.25, 0.4), 2, 2)
  mu_fix <- stats::rnorm(ng, 0.2, 0.5)
  if (identical(family, "bernoulli"))
    list(family = family, m1 = m1, Kcov = kcov, mu_fix = mu_fix, Zg = zg,
         Yg = stats::rbinom(ng, 1, 0.5), Tg = rep(NA_real_, ng), cutp = NA_real_)
  else if (identical(family, "beta_binomial"))
    list(family = family, m1 = m1, Kcov = kcov, mu_fix = mu_fix, Zg = zg,
         Yg = stats::rbinom(ng, 20L, 0.4), Tg = rep(20, ng), cutp = 6.5)
  else
    list(family = family, m1 = m1, Kcov = kcov, mu_fix = mu_fix, Zg = zg,
         Yg = sample.int(3L, ng, replace = TRUE), Tg = rep(NA_real_, ng),
         cutp = c(-0.8, 0.9))
}

rg_la_cases <- function()
  list(rg_la_case("bernoulli", 2L), rg_la_case("beta_binomial", 1L),
       rg_la_case("cumulative", 1L))

test_that("group_log_lik_latent gives the stored values for three families", {
  for (cs in rg_la_cases()) {
    set.seed(11L)
    b <- matrix(stats::rnorm(20L * cs$m1, 0, 0.6), 20L, cs$m1)
    got <- group_log_lik_latent(b, cs$mu_fix, cs$Zg, cs$Yg, cs$Tg, cs$cutp,
                                cs$family)
    expect_regression(got, REG_MODULE, sprintf("group_ll_%s", cs$family))
  }
})

test_that("laplace_log_integrand gives the stored values", {
  for (cs in list(rg_la_case("bernoulli", 2L), rg_la_case("cumulative", 1L))) {
    f <- laplace_log_integrand(cs$Kcov, cs$mu_fix, cs$Zg, cs$Yg, cs$Tg,
                               cs$cutp, cs$family)
    set.seed(3L)
    b <- matrix(stats::rnorm(30L * cs$m1, 0, 0.5), 30L, cs$m1)
    expect_regression(as.numeric(f(b)), REG_MODULE,
                      sprintf("log_integrand_%s", cs$family))
  }
})

test_that("laplace_marginal gives the stored mode, Hessian and value", {
  for (cs in rg_la_cases()) {
    got <- laplace_marginal(laplace_log_integrand(cs$Kcov, cs$mu_fix, cs$Zg,
                                                  cs$Yg, cs$Tg, cs$cutp,
                                                  cs$family),
                            rep(0.1, cs$m1), cs$m1)
    expect_true(got$converged, info = cs$family)
    expect_regression(got[c("mode", "hessian", "sigma", "log_marginal")],
                      REG_MODULE, sprintf("laplace_%s", cs$family))
    ## sigma is the inverse of the negative Hessian.
    expect_equal(got$sigma, solve(-got$hessian), tolerance = 1e-8,
                 info = cs$family)
  }
})

test_that("fd_hessian gives the stored central difference", {
  f <- function(x) -0.5 * (2 * x[1]^2 + 3 * x[2]^2 + x[1] * x[2]) + 0.1 * x[1]^3
  x <- c(0.3, -0.2)
  expect_regression(fd_hessian(f, x), REG_MODULE, "fd_hessian_cubic")
  ## Exact for a quadratic, up to the truncation error of the step.
  g <- function(x) -0.5 * (2 * x[1]^2 + 3 * x[2]^2 + x[1] * x[2])
  expect_equal(fd_hessian(g, x), matrix(c(-2, -0.5, -0.5, -3), 2, 2),
               tolerance = 1e-6)
})
