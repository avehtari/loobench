## helper-regression.R --- stored-value regression checks for the
## `test-regression-*.R` files.
##
## Each regression test computes an estimator output on a fixed input and
## compares it with the value stored in `_expected/<module>.rds`. The
## stored values come from `_expected/make_expected.R`, which runs the
## same test files in record mode: then `expect_regression()` saves the
## computed value instead of comparing it. So the test file is the only
## place that defines the inputs and the calls.
##
## Options:
##   loobench.regression_record  an environment. When set, record mode is
##                               on and values go into it.
##   loobench.regression_dir     the directory of the stored values.
##                               Default `_expected` next to this file.

reg_expected_dir <- function() {
  d <- getOption("loobench.regression_dir")
  if (!is.null(d)) return(d)
  testthat::test_path("_expected")
}

reg_record_env <- function() {
  e <- getOption("loobench.regression_record")
  if (is.environment(e)) e else NULL
}

reg_expected <- function(module) {
  path <- file.path(reg_expected_dir(), sprintf("%s.rds", module))
  if (!file.exists(path)) return(NULL)
  readRDS(path)
}

## Element-wise comparison. Returns a character vector of mismatches.
## Numbers: relative tolerance `tol` per element. The denominator has a
## floor of 1e-8 times the largest absolute value of the vector, so an
## element that is a cancellation result near zero does not need more
## precision than its neighbors. NA, NaN and Inf positions must agree.
## Other types (character, logical, NULL) must be identical.
reg_diff <- function(got, want, tol, where = "") {
  if (is.null(want)) {
    if (is.null(got)) return(character(0))
    return(sprintf("%s: expected NULL", where))
  }
  if (is.list(want)) {
    if (!is.list(got)) return(sprintf("%s: expected a list", where))
    if (!identical(names(got), names(want)) || length(got) != length(want))
      return(sprintf("%s: names differ: got [%s], want [%s]", where,
                     paste(names(got), collapse = ","),
                     paste(names(want), collapse = ",")))
    out <- lapply(seq_along(want), function(i) {
      nm <- if (is.null(names(want))) sprintf("[[%d]]", i)
            else sprintf("$%s", names(want)[i])
      reg_diff(got[[i]], want[[i]], tol, paste0(where, nm))
    })
    return(unlist(out, use.names = FALSE))
  }
  if (is.numeric(want) && !is.factor(want)) {
    if (!is.numeric(got)) return(sprintf("%s: expected a number", where))
    if (length(got) != length(want))
      return(sprintf("%s: length %d, want %d", where, length(got),
                     length(want)))
    if (!identical(dim(got), dim(want)))
      return(sprintf("%s: dimensions differ", where))
    g <- as.numeric(got)
    w <- as.numeric(want)
    if (!identical(is.na(g), is.na(w)))
      return(sprintf("%s: NA positions differ", where))
    ok <- is.na(w)
    inf <- !ok & is.infinite(w)
    if (any(inf & g != w)) return(sprintf("%s: Inf positions differ", where))
    fin <- !ok & !inf
    if (!any(fin)) return(character(0))
    if (any(!is.finite(g[fin]))) return(sprintf("%s: non-finite value", where))
    scale <- max(abs(w[fin]))
    den <- pmax(abs(w[fin]), 1e-8 * scale)
    rel <- ifelse(den > 0, abs(g[fin] - w[fin]) / den, abs(g[fin]))
    if (all(rel <= tol)) return(character(0))
    i <- which.max(rel)
    return(sprintf("%s: max relative difference %.3g at element %d (got %.17g, want %.17g)",
                   where, rel[i], which(fin)[i], g[fin][i], w[fin][i]))
  }
  if (identical(got, want)) character(0)
  else sprintf("%s: values differ", where)
}

## Compare `got` with the stored value `key` of `module`. In record mode,
## store `got` instead.
expect_regression <- function(got, module, key, tol = 1e-10) {
  rec <- reg_record_env()
  if (!is.null(rec)) {
    if (is.null(rec[[module]])) rec[[module]] <- list()
    if (!is.null(rec[[module]][[key]]))
      stop(sprintf("expect_regression: key %s/%s recorded twice", module, key))
    rec[[module]][[key]] <- list(value = got)
    testthat::succeed()
    return(invisible(got))
  }
  stored <- reg_expected(module)
  if (is.null(stored) || is.null(stored[[key]])) {
    testthat::fail(sprintf("no stored value for %s/%s; run make_expected.R",
                           module, key))
    return(invisible(got))
  }
  bad <- reg_diff(got, stored[[key]]$value, tol, key)
  testthat::expect(length(bad) == 0L,
                   sprintf("regression %s/%s:\n%s", module, key,
                           paste(utils::head(bad, 5L), collapse = "\n")))
  invisible(got)
}

## The fixture directory, from `tests/testthat` or the package root.
reg_fixture_path <- function(cell, S = 1000) {
  d <- testthat::test_path("..", "fixtures")
  if (!dir.exists(d)) d <- file.path("tests", "fixtures")
  fixture_path(cell, S, dir = d)
}
