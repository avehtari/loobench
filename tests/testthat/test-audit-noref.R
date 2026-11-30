## test-audit-noref.R --- the audit of a cell without a reference
## (`audit_table_noref()`, the `noref` part of `build_audit()` and its
## report section), on synthetic per-rep files (`helper-audit.R`).

EXAMPLE <- lb_path("examples", "myproject")

## The example cell `cars_lm` without its reference, registered for the
## calling test, with three reps of synthetic per-rep files at S = 400.
noref_cars <- function(root, env = parent.frame()) {
  e <- read_cells(file.path(EXAMPLE, "cells.R"))$cars_lm
  e$reference <- NULL
  local_cells(list(cars_lm = e), env = env)
  for (r in 1:3) audit_write_rep(root, "cars_lm", 400L, audit_method_rep("cars_lm", r))
  e
}

test_that("a cell without a reference gets elpd, its SE and the paired differences", {
  root <- new_tempdir()
  noref_cars(root)
  capture.output(tab <- audit_table_noref(root, cells = "cars_lm", S = 400L))
  expect_false(any(c("tot_bias", "tot_rmse", "verdict", "diag_OK",
                     "ref", "ref_sd") %in% names(tab)))
  expect_true(all(c("tot_bias_pred", "rmse_pred") %in% names(tab)))
  ## The count of the records left out of the predicted bias is the last
  ## column here too; no method of this cell has a predictor column.
  expect_identical(names(tab)[[ncol(tab)]], "n_bias_pred_dropped_folds")
  expect_true(all(is.na(tab$n_bias_pred_dropped_folds)))
  expect_true(all(is.na(tab$declared_ref)))
  p <- tab[tab$method == "psis", ]
  m <- tab[tab$method == "mixis", ]
  b <- tab[tab$method == "cvbridge_mm", ]
  ## Totals: sum(AUDIT_BASE) + AUDIT_*_ERR per rep (four folds of err / 4);
  ## the bridge: sum(AUDIT_BASE) + 4 * AUDIT_MET_OFFSET (no rescue).
  bridge_err <- 4 * AUDIT_MET_OFFSET
  expect_equal(p$elpd, sum(AUDIT_BASE) + mean(AUDIT_PSIS_ERR))
  expect_equal(m$elpd, sum(AUDIT_BASE) + mean(AUDIT_MIXIS_ERR))
  expect_equal(p$tot_sd, stats::sd(AUDIT_PSIS_ERR))
  expect_equal(p$elpd_se, stats::sd(AUDIT_PSIS_ERR) / sqrt(3))
  ## The base is the method expected to be most accurate: cvbridge_mm.
  expect_identical(unique(tab$base), "cvbridge_mm")
  expect_equal(b$diff, 0)
  expect_true(is.na(b$diff_se))
  expect_equal(m$diff, mean(AUDIT_MIXIS_ERR) - mean(bridge_err))
  ## Same arm, so the SE is paired over the reps.
  expect_equal(m$diff_se, stats::sd(AUDIT_MIXIS_ERR - bridge_err) / sqrt(3))
  expect_equal(p$diff_se, stats::sd(AUDIT_PSIS_ERR - bridge_err) / sqrt(3))
  expect_equal(m$sd_vs_psis, stats::sd(AUDIT_MIXIS_ERR) / stats::sd(AUDIT_PSIS_ERR))
})

test_that("the base order: bridges, brute force, balanced MixIS, PSIS family, psis last", {
  expect_identical(.lb_noref_base(c("psis", "mixis", "cvbridge", "brute")), "cvbridge")
  expect_identical(.lb_noref_base(c("psis", "mixis_bal", "brute_int_an", "brute")),
                   "brute_int_an")
  ## The integrated CV bridge comes after `cvbridge` and before brute force.
  expect_identical(.lb_noref_base(c("psis", "brute_int_qu", "cvbridge_int_qu")),
                   "cvbridge_int_qu")
  expect_identical(.lb_noref_base(c("cvbridge_int_qu", "cvbridge")), "cvbridge")
  expect_identical(.lb_noref_base(c("psis", "psis_mm", "mixis")), "psis_mm")
  expect_identical(.lb_noref_base(c("mixis", "psis")), "mixis")
  expect_identical(.lb_noref_base("psis"), "psis")
})

test_that("build_audit() reports a cell without a reference in its own section", {
  root <- new_tempdir()
  e <- noref_cars(root)
  capture.output(res <- build_audit(list(e), root = root, S = 400L, ref_S = 1600L,
                                    dry_run = TRUE, quiet = TRUE))
  expect_identical(res$status, 0L)
  expect_null(res$table)
  expect_identical(unique(res$noref$cell), "cars_lm")
  expect_true(file.exists(res$noref_rds))
  expect_true(is.na(res$out_rds))
  md <- res$markdown
  expect_true("## Audit without a reference" %in% md)
  expect_true("### cars_lm" %in% md)
  expect_true(any(grepl("Base method of `diff`: `cvbridge_mm`", md, fixed = TRUE)))
  ## No realized bias, RMSE, verdict or diag_OK column (`rmse_pred` is
  ## the method's own prediction).
  expect_false(any(grepl("verdict|diag_OK|\\| *rmse\\||\\| *bias\\|", md[grepl("^\\|", md)])))
  expect_true(all(nchar(md) <= 100L))
  expect_output(print(res), "without a reference: .* cars_lm")
})

test_that("a cell whose declared reference has no value is reported without one, status 2", {
  root <- new_tempdir()
  ## The example cell as shipped: reference `brute`. The synthetic reps
  ## have no `brute` column, so the reference value is missing.
  e <- read_cells(file.path(EXAMPLE, "cells.R"))$cars_lm
  local_cells(list(cars_lm = e))
  for (r in 1:3) audit_write_rep(root, "cars_lm", 400L, audit_method_rep("cars_lm", r))
  capture.output(res <- build_audit(list(cars_lm = e), root = root, S = 400L,
                                    ref_S = 1600L, dry_run = TRUE, quiet = TRUE))
  expect_identical(res$status, 2L)
  expect_identical(res$ref_missing, "cars_lm")
  expect_identical(res$skipped, "cars_lm")
  expect_null(res$table)
  expect_identical(unique(res$noref$declared_ref), "brute")
  expect_true(any(grepl("declares the reference `brute`, but its value",
                        res$markdown, fixed = TRUE)))
})

test_that("build_audit reports a cell with no row next to a cell without a reference", {
  root <- new_tempdir()
  ## `cars_lm` has reps and no reference; `sleep` declares a reference
  ## and has no sweep, so the table of the cells with a reference is
  ## NULL and the line of `sleep` gets no rows.
  e <- noref_cars(root)
  out <- capture.output(res <- build_audit(list("sleep", e), root = root,
                                           S = 400L, ref_S = 1600L,
                                           dry_run = TRUE))
  expect_identical(res$status, 2L)
  expect_identical(res$skipped, "sleep")
  expect_null(res$table)
  expect_identical(unique(res$noref$cell), "cars_lm")
  expect_true(any(grepl("sleep .*skipped, no row", out)))
})

test_that("a cell line without rows reads as skipped", {
  expect_match(.lb_audit_cell_line("sleep", NULL), "skipped, no row")
  expect_match(.lb_audit_noref_line("sleep", NULL), "skipped, no row")
  empty <- data.frame(cell = character(0), tot_bias = numeric(0),
                      diag_OK = character(0), ref = character(0),
                      stringsAsFactors = FALSE)
  expect_match(.lb_audit_cell_line("sleep", empty), "skipped, no row")
})

test_that("a cell with a reference gives the same table with or without a no-reference cell", {
  root <- audit_toy_root()
  e <- noref_cars(root)
  capture.output({
    a <- build_audit(c("sleep"), root = root, S = 400L, ref_S = 1600L,
                     dry_run = TRUE, quiet = TRUE)
    b <- build_audit(list("sleep", e), root = root, S = 400L, ref_S = 1600L,
                     dry_run = TRUE, quiet = TRUE)
  })
  expect_identical(b$status, 0L)
  expect_equal(as.data.frame(b), as.data.frame(a), ignore_attr = TRUE)
  ## The report keeps every line of the reference part and adds the
  ## section of the cell without a reference.
  drop_time <- function(x) x[!startsWith(x, "- report generated") &
                               !startsWith(x, "- table built at")]
  ma <- drop_time(a$markdown)
  mb <- drop_time(b$markdown)
  expect_true(all(ma %in% mb))
  expect_true("## Audit without a reference" %in% mb)
  expect_false("## Audit without a reference" %in% ma)
})
