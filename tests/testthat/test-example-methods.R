## test-example-methods.R --- the example methods file of the
## documentation (`inst/examples/methods/is_raw.R`) reads and runs.

test_that("the example methods file gives the raw importance-sampling elpd", {
  path <- lb_path("examples/methods/is_raw.R")
  skip_if_not(file.exists(path), "inst/examples/methods/is_raw.R missing")
  my <- read_methods(path)
  expect_identical(names(my), "is_raw")
  e <- my$is_raw
  expect_identical(e$family, "user")
  expect_false(e$headline)
  expect_null(e$flag)
  fx <- user_fixture(S = 4000L)
  for (f in 1:3) {
    out <- e$estimate(fx$ad, "sleep", fx$bundle, f, list(), 1L,
                      list(chains = 4L), memo_new())
    expect_identical(names(out), e$columns)
    ll <- fx$ll[, f]
    expect_equal(out$elpd_is_raw, -log(mean(exp(-ll))), tolerance = 1e-10)
    expect_true(is.finite(out$mcse_is_raw) && out$mcse_is_raw > 0)
    expect_true(is.finite(out$k_is_raw))
    ## The model is well posed, so raw IS and PSIS agree to a few MCSE.
    ps <- psis_elpd_fold(ll, n_chains = 4L)
    expect_lt(abs(out$elpd_is_raw - ps$elpd), 5 * out$mcse_is_raw)
  }
})
