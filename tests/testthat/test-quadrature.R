## test-quadrature.R --- Gauss-Hermite rule and CCD design.
##
## The R rule must equal the Stan rule of
## `inst/stan/gauss_hermite.stanfunctions` node for node and weight for
## weight.  The tests do not compile Stan, so the Stan side is checked
## two ways:
##
##   1. an independent, literal transcription of the Stan `gh_rule` loop,
##      written out in this file;
##   2. the Golub-Welsch construction of `statmod::gauss.quad` and
##      `statmod::gauss.quad.prob`, when statmod is installed.
##
## A third check reads the Stan source as text. It asserts that the two
## expressions that the transcription depends on are still there. Then
## an edit of the Stan side that makes the Stan rule and the R rule
## differ causes a test failure.

# ── Literal transcription of gauss_hermite.stanfunctions ─────────────

stan_log_hermite_abs <- function(x, m) {
  if (m == 0) return(0.0)
  hm1 <- 1.0
  h <- 2 * x
  ls <- 0.0
  if (m >= 2) {
    for (k in 1:(m - 1)) {
      hn <- 2 * x * h - 2 * k * hm1
      hm1 <- h
      h <- hn
      if (abs(h) > 1e100) {
        h <- h * 1e-100
        hm1 <- hm1 * 1e-100
        ls <- ls + 100 * log(10.0)
      }
    }
  }
  ls + log(abs(h))
}

stan_gh_rule <- function(n) {
  jm <- matrix(0.0, n, n)
  if (n > 1) {
    for (i in 1:(n - 1)) {
      bsub <- sqrt(i / 2.0)
      jm[i, i + 1] <- bsub
      jm[i + 1, i] <- bsub
    }
  }
  x <- sort(eigen(jm, symmetric = TRUE)$values)      # eigenvalues_sym: ascending
  lc <- (n - 1) * log(2.0) + lgamma(n + 1) + 0.5 * log(pi) - 2 * log(n)
  lw <- vapply(x, function(xk) lc - 2 * stan_log_hermite_abs(xk, n - 1),
               numeric(1))
  cbind(x = x, lw = lw)
}

# ── Gauss-Hermite: shape and convention ──────────────────────────────

test_that("probabilists' weights sum to 1 and nodes are symmetric", {
  for (n in c(1L, 2L, 5L, 12L, 25L, 40L)) {
    gh <- gauss_hermite(n)
    expect_length(gh$nodes, n)
    expect_length(gh$weights, n)
    expect_equal(sum(gh$weights), 1, tolerance = 1e-13)
    expect_equal(gh$nodes, -rev(gh$nodes), tolerance = 1e-12)
    expect_equal(gh$weights, rev(gh$weights), tolerance = 1e-12)
    expect_true(all(diff(gh$nodes) > 0))
    expect_equal(gh$weights, exp(gh$log_weights))
  }
})

test_that("physicists' weights sum to sqrt(pi)", {
  for (n in c(1L, 5L, 40L, 120L)) {
    gh <- gauss_hermite(n, probabilists = FALSE)
    expect_equal(sum(gh$weights), sqrt(pi), tolerance = 1e-12)
    expect_equal(gh$nodes, -rev(gh$nodes), tolerance = 1e-12)
  }
})

test_that("the rule integrates x^2 under N(0, 1) to 1e-10 for n = 5..40", {
  for (n in 5:40) {
    gh <- gauss_hermite(n)
    expect_equal(sum(gh$weights * gh$nodes^2), 1, tolerance = 1e-10,
                 info = sprintf("n = %d", n))
    expect_equal(sum(gh$weights * gh$nodes^4), 3, tolerance = 1e-10,
                 info = sprintf("n = %d", n))
    expect_equal(sum(gh$weights * gh$nodes), 0, tolerance = 1e-10,
                 info = sprintf("n = %d", n))
  }
})

test_that("n = 120 works and the moment test with teeth passes", {
  gh <- gauss_hermite(120L)
  expect_length(gh$nodes, 120L)
  expect_true(all(is.finite(gh$weights)))
  expect_equal(sum(gh$weights), 1, tolerance = 1e-12)
  expect_equal(sum(gh$weights * gh$nodes^2), 1, tolerance = 1e-10)
  ## `sum(w) == sqrt(pi)` cannot detect noise weights; the m = n-1 moment
  ## test can.  Eigenvector weights read 1.0e+00 here.
  ph <- gauss_hermite(120L, probabilists = FALSE)
  expect_lt(gh_moment_rel_err(ph$nodes, ph$log_weights), 1e-10)
  for (n in c(40L, 60L, 80L, 120L)) {
    p <- gauss_hermite(n, probabilists = FALSE)
    expect_lt(gh_moment_rel_err(p$nodes, p$log_weights), 1e-10)
  }
})

test_that("the moment test is finite for a rule with one node", {
  ## At n = 1 the node is 0 and the moment order m is 0, so the term
  ## `2 * m * log(abs(x))` is `0 * -Inf`. The m = 0 term is 0.
  r <- gh_rule_phys(1L)
  err <- gh_moment_rel_err(r$x, r$lw)
  expect_true(is.finite(err))
  expect_lt(err, 1e-12)
  p1 <- gauss_hermite(1L, probabilists = FALSE)
  expect_lt(gh_moment_rel_err(p1$nodes, p1$log_weights), 1e-12)
})

test_that("mu and sigma shift and scale the probabilists' rule", {
  gh <- gauss_hermite(20L, mu = -1.5, sigma = 2.25)
  expect_equal(sum(gh$weights), 1, tolerance = 1e-13)
  expect_equal(sum(gh$weights * gh$nodes), -1.5, tolerance = 1e-10)
  expect_equal(sum(gh$weights * (gh$nodes + 1.5)^2), 2.25^2, tolerance = 1e-10)
})

test_that("gauss_hermite rejects invalid arguments", {
  expect_error(gauss_hermite(0L), "integer >= 1")
  expect_error(gauss_hermite(5L, sigma = 0), "positive")
  expect_error(gauss_hermite(5L, mu = 1, probabilists = FALSE),
               "probabilists")
})

# ── Gauss-Hermite: identity with the Stan implementation ─────────────

test_that("the rule equals the transcribed Stan gh_rule", {
  for (n in c(1L, 2L, 5L, 20L, 40L, 64L, 120L)) {
    ref <- stan_gh_rule(n)
    gh <- gauss_hermite(n, probabilists = FALSE)
    expect_equal(gh$nodes, unname(ref[, "x"]), tolerance = 1e-14,
                 info = sprintf("n = %d", n))
    expect_equal(gh$log_weights, unname(ref[, "lw"]), tolerance = 1e-14,
                 info = sprintf("n = %d", n))
    ## The probabilists' rule is the same object, rescaled.
    ghp <- gauss_hermite(n)
    expect_equal(ghp$nodes, sqrt(2) * unname(ref[, "x"]), tolerance = 1e-14)
    expect_equal(ghp$log_weights, unname(ref[, "lw"]) - 0.5 * log(pi),
                 tolerance = 1e-14)
  }
})

test_that("the Stan source carries the expressions of the R transcription", {
  f <- system.file("stan", "gauss_hermite.stanfunctions", package = "loobench")
  skip_if_not(nzchar(f) && file.exists(f), "gauss_hermite.stanfunctions missing")
  src <- paste(readLines(f, warn = FALSE), collapse = "\n")
  expect_true(grepl("real bsub = sqrt(i / 2.0);", src, fixed = TRUE))
  expect_true(grepl("2 * x * h - 2 * k * hm1", src, fixed = TRUE))
  expect_true(grepl("lgamma(n + 1) + 0.5 * log(pi())", src, fixed = TRUE))
  expect_true(grepl("- 2 * log(n)", src, fixed = TRUE))
  expect_true(grepl("eigenvalues_sym(J)", src, fixed = TRUE))
})

test_that("the rule equals the Golub-Welsch construction of statmod", {
  skip_if_not_installed("statmod")
  for (n in c(5L, 20L, 40L, 120L)) {
    sm <- statmod::gauss.quad(n, kind = "hermite")
    ph <- gauss_hermite(n, probabilists = FALSE)
    expect_equal(ph$nodes, sm$nodes, tolerance = 1e-12,
                 info = sprintf("n = %d", n))
    expect_equal(ph$weights / sm$weights, rep(1, n), tolerance = 1e-10,
                 info = sprintf("n = %d", n))
    sp <- statmod::gauss.quad.prob(n, dist = "normal")
    gh <- gauss_hermite(n)
    expect_equal(gh$nodes, sp$nodes, tolerance = 1e-12)
    expect_equal(gh$weights, sp$weights, tolerance = 1e-12)
  }
})

# ── Node reuse and the product rule ──────────────────────────────────

test_that("gauss_hermite_cached returns the identical rule", {
  a <- gauss_hermite_cached(120L)
  b <- gauss_hermite_cached(120L)
  expect_identical(a, b)
  expect_identical(a, gauss_hermite(120L))
  ## a different key is a different rule
  expect_false(identical(gauss_hermite_cached(120L, mu = 1), a))
  expect_identical(gauss_hermite_cached(40L, probabilists = FALSE),
                   gauss_hermite(40L, probabilists = FALSE))
})

test_that("gh_product builds the tensor rule", {
  g <- gh_product(2L, 7L)
  expect_equal(dim(g$z), c(49L, 2L))
  expect_equal(g$n, 49L)
  expect_equal(sum(g$omega), 1, tolerance = 1e-12)
  expect_equal(sum(g$omega * g$z[, 1]^2), 1, tolerance = 1e-10)
  expect_equal(sum(g$omega * g$z[, 1]^2 * g$z[, 2]^2), 1, tolerance = 1e-10)
  g1 <- gh_product(1L, 5L)
  expect_equal(as.numeric(g1$z), gauss_hermite(5L)$nodes)
  expect_error(gh_product(0L, 5L), "integer >= 1")
})

# ── CCD design ───────────────────────────────────────────────────────

test_that("ccd_n_points is 1 + 2^d + 2d on the full factorial", {
  for (d in 1:9) {
    expect_equal(ccd_n_points(d), 1L + 2L^d + 2L * d, info = sprintf("d = %d", d))
    expect_equal(nrow(ccd_unit_design(d)), ccd_n_points(d))
    expect_equal(ncol(ccd_unit_design(d)), d)
  }
  ## Beyond d = 9 the default is the resolution-V fraction.
  expect_equal(ccd_n_points(10L), 1L + 2L^7 + 20L)
  expect_equal(ccd_n_points(10L, "full"), 1L + 2L^10 + 20L)
  expect_equal(ccd_n_points(12L), 1L + 2L^8 + 24L)
  expect_error(ccd_n_points(0L))
  expect_error(ccd_n_points(121L))
})

test_that("the unit design has a center, +-1 factorial rows and star rows", {
  d <- 4L
  u <- ccd_unit_design(d)
  expect_equal(u[1, ], rep(0, d))
  fac <- u[2:(1L + 2L^d), , drop = FALSE]
  expect_true(all(abs(fac) == 1))
  star <- u[(2L + 2L^d):nrow(u), , drop = FALSE]
  expect_equal(nrow(star), 2L * d)
  expect_equal(sort(unique(as.numeric(star))), c(-sqrt(d), 0, sqrt(d)))
  ## every non-center row is on the sphere of squared radius d
  expect_equal(rowSums(u[-1, ]^2), rep(d, nrow(u) - 1L), tolerance = 1e-12)
})

test_that("ccd_design weights are exact in mass and second moments", {
  for (d in c(1L, 2L, 3L, 5L)) {
    ccd <- ccd_design(d)
    expect_equal(ccd$n, ccd_n_points(d))
    expect_equal(dim(ccd$z), c(ccd_n_points(d), d))
    expect_equal(ccd$f0, 1.1)
    m <- ccd_moments(ccd$z, ccd$omega)
    expect_equal(unname(m["mass"]), 1, tolerance = 1e-12)
    expect_equal(unname(m["m2_diag_min"]), 1, tolerance = 1e-12)
    expect_equal(unname(m["m2_diag_max"]), 1, tolerance = 1e-12)
    expect_lt(unname(m["m1_max"]), 1e-12)
    expect_lt(unname(m["m2_off_max"]), 1e-12)
    expect_equal(unname(ccd$delta[1]), 1)
  }
})

test_that("the cc5 rule is degree-4 exact on the full factorial", {
  for (d in c(2L, 3L, 5L)) {
    cc5 <- ccd_design(d, rule = "cc5")
    expect_equal(cc5$f0, sqrt((d + 2) / d))
    m <- ccd_moments(cc5$z, cc5$omega)
    expect_equal(unname(m["mass"]), 1, tolerance = 1e-12)
    expect_equal(unname(m["m2_diag_min"]), 1, tolerance = 1e-12)
    expect_equal(unname(m["m4_pure"]), 3, tolerance = 1e-12)
    expect_equal(unname(m["m4_cross"]), 1, tolerance = 1e-12)
    expect_lt(unname(m["m3_max"]), 1e-12)
  }
  ## At d = 1 the cc5 rule is the 3-point Gauss-Hermite rule.  The
  ## factorial block and the star block coincide there (both are at
  ## +-f0), so the 5 design rows give only 3 distinct nodes and their
  ## weights add.
  cc1 <- ccd_design(1L, rule = "cc5")
  z1 <- round(as.numeric(cc1$z), 12)
  w1 <- vapply(split(cc1$omega, z1), sum, numeric(1))
  gh3 <- gauss_hermite(3L)
  expect_equal(as.numeric(names(w1)), gh3$nodes, tolerance = 1e-12)
  expect_equal(unname(w1), gh3$weights, tolerance = 1e-12)
})

test_that("the radius weighting agrees with gp_ia on an unscaled design", {
  for (d in c(2L, 4L)) {
    a <- ccd_design(d, weights = "ccd")
    b <- ccd_design(d, weights = "radius")
    expect_equal(a$omega, b$omega, tolerance = 1e-12)
  }
})
