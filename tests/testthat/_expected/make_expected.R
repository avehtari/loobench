## make_expected.R --- write the stored values of the regression tests
## `tests/testthat/test-regression-*.R` to `tests/testthat/_expected/`.
##
## WHEN TO RUN: only after a deliberate change of an estimator or a
## diagnostic that changes its output. Document the change (what changed,
## why, and the size of the change) before you run this script. Do not
## run it to make a failing regression test pass without that record:
## a failing test means that an output changed.
##
## Run from the package root:
##   Rscript tests/testthat/_expected/make_expected.R [module ...]
## With no argument, all modules are written. The fixture tests need
## `tests/fixtures/*_S1000.rds` (see `tests/fixtures/README.md`); the
## script stops if a test skips, so a stored file is never incomplete.
##
## HOW IT WORKS: the script runs each test file in RECORD mode (option
## `loobench.regression_record`). In this mode `expect_regression()`
## stores the computed value instead of comparing it. So the inputs and
## the calls are defined only in the test files.

MODULES <- c("bridge", "diagnostics", "integrated", "isc", "mixis", "mm",
             "predictors", "psis")

args <- commandArgs(trailingOnly = TRUE)
modules <- if (length(args)) args else MODULES
bad <- setdiff(modules, MODULES)
if (length(bad)) stop(sprintf("unknown module: %s", paste(bad, collapse = ", ")))

test_dir <- file.path("tests", "testthat")
out_dir <- file.path(test_dir, "_expected")
if (!file.exists("DESCRIPTION") || !dir.exists(out_dir))
  stop("run this script from the package root")

devtools::load_all(".", quiet = TRUE)

for (m in modules) {
  rec <- new.env(parent = emptyenv())
  old <- options(loobench.regression_record = rec)
  res <- as.data.frame(testthat::test_file(
    file.path(test_dir, sprintf("test-regression-%s.R", m)),
    reporter = "silent", stop_on_failure = FALSE))
  options(old)
  n_bad <- sum(res$failed) + sum(res$error) + sum(res$skipped)
  if (n_bad > 0)
    stop(sprintf("module %s: %d failed, %d error, %d skipped; nothing written",
                 m, sum(res$failed), sum(res$error), sum(res$skipped)))
  vals <- rec[[m]]
  if (is.null(vals) || !length(vals))
    stop(sprintf("module %s: no value recorded", m))
  ## Write to a temporary file first, then replace the stored file.
  path <- file.path(out_dir, sprintf("%s.rds", m))
  tmp <- tempfile(fileext = ".rds")
  saveRDS(vals, tmp)
  if (!file.copy(tmp, path, overwrite = TRUE))
    stop(sprintf("could not write %s", path))
  unlink(tmp)
  cat(sprintf("%-12s %4d values  %8d bytes  %s\n", m, length(vals),
              file.size(path), path))
}
