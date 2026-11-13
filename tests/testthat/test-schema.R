## test-schema.R --- per-fold column contract (`GLOSSARY.md` §3).

test_that("schema_for is key columns plus estimator columns", {
  sch <- schema_for(c("psis", "mixis"))
  expect_true(all(KEY_COLUMNS %in% sch))
  expect_true(all(c("elpd_psis", "mcse_psis", "k_psis",
                    "elpd_mixis", "mcse_mixis", "k_mixis") %in% sch))
  expect_equal(sch, unique(sch))
})

test_that("the MixIS schema carries no sidecar quantity", {
  ## The fit diagnostics and the common-u ESS of a rep live in
  ## `<cell>_rep<NNN>_fitdiag.rds`. A column for them would change
  ## `schema_for()`, and `task_done()` would count every stored rep as
  ## not done, so the queue would re-run it.
  for (id in c("mixis", "mixis_bal", "mixis_int_an", "mixis_bal_int_an")) {
    sch <- schema_for(id)
    expect_identical(sch, unique(c(KEY_COLUMNS, method_columns(id))), info = id)
    expect_identical(method_columns(id),
                     sprintf(c("elpd_%s", "mcse_%s", "k_%s", "k_%s_common",
                               "mcse_%s_total", "bias_jensen_%s"), id),
                     info = id)
    expect_false(any(grepl("ess_u|rhat|ess_bulk|ess_tail|fitdiag", sch)),
                 info = id)
  }
  expect_identical(KEY_COLUMNS,
                   c("cell", "rep_id", "fold", "S", "fit_full_n_divergent",
                     "fit_full_n_max_treedepth", "fit_full_min_ebfmi",
                     "fit_full_init_kind", "fit_mix_init_kind"))
})

test_that("schema_for excludes composite columns", {
  sch <- schema_for(c("psis", "cvbridge_mm"))
  expect_false("elpd_cvbridge_mm" %in% sch)
  ## the composite's components are required
  expect_true(all(c("elpd_psis", "elpd_cvbridge", "elpd_cvbridge_mmall",
                    "mm_cvbridge_mmall_applied") %in% sch))
})

test_that("schema_for of a composite equals that of its components", {
  expect_equal(schema_for("cvbridge_mm"),
               schema_for(c("cvbridge", "cvbridge_mmall")))
})

test_that("check_schema reports missing columns", {
  full <- as.data.frame(setNames(as.list(rep(NA_real_,
                                             length(schema_for("psis")))),
                                 schema_for("psis")),
                        stringsAsFactors = FALSE)
  expect_equal(check_schema(full, "psis"), character(0))

  missing_one <- full[, setdiff(names(full), "k_psis"), drop = FALSE]
  expect_equal(check_schema(missing_one, "psis"), "k_psis")

  expect_true(length(check_schema(data.frame(cell = "sleep"), "psis")) > 1)
  expect_equal(check_schema(NULL, "psis"), schema_for("psis"))
})

test_that("assert_schema passes quietly-ish on a complete frame", {
  cols <- schema_for("psis")
  df <- as.data.frame(setNames(as.list(rep(NA_real_, length(cols))), cols),
                      stringsAsFactors = FALSE)
  expect_output(ok <- assert_schema(df, "psis", ctx = "rep001 fold1"),
                "\\[schema\\] OK")
  expect_true(ok)
})

test_that("assert_schema writes a marker and returns FALSE without erroring", {
  out_dir <- file.path(tempdir(), "assert_schema_test")
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  marker <- file.path(out_dir, "_SCHEMA_VIOLATION.txt")
  if (file.exists(marker)) unlink(marker)

  df <- data.frame(cell = "sleep", rep_id = 1L, fold = 1L,
                   stringsAsFactors = FALSE)
  expect_output(ok <- assert_schema(df, "psis", ctx = "sleep rep001 fold1",
                                    out_dir = out_dir),
                "\\[schema\\] VIOLATION")
  expect_false(ok)
  expect_true(file.exists(marker))
  txt <- paste(readLines(marker), collapse = "\n")
  expect_match(txt, "elpd_psis")
  unlink(out_dir, recursive = TRUE)
})

test_that("assert_schema never stops, even on bad input", {
  expect_output(ok <- assert_schema(data.frame(x = 1), "not_a_method"),
                "VIOLATION")
  expect_false(ok)
})

test_that("bind_method_rows makes one row and errors on duplicates", {
  row <- bind_method_rows(list(list(elpd_psis = -1.5, k_psis = 0.3),
                               list(elpd_mixis = -1.4)))
  expect_s3_class(row, "data.frame")
  expect_equal(nrow(row), 1L)
  expect_equal(names(row), c("elpd_psis", "k_psis", "elpd_mixis"))
  expect_equal(row$elpd_mixis, -1.4)

  expect_error(bind_method_rows(list(list(elpd_psis = -1),
                                     list(elpd_psis = -2))),
               "duplicate column")
  expect_error(bind_method_rows(list()), "no method returned")
  expect_error(bind_method_rows(list(list(1))), "fully named")
  expect_error(bind_method_rows(list(list(elpd_psis = c(1, 2)))), "non-scalar")
})

test_that("bind_method_rows harvests the ij_terms sidecar onto the row", {
  ## `est_cvbridge(config$ij_mcse = TRUE)` attaches per-fold IJ terms as an
  ## attribute, because a fold contributes a length-S influence vector.
  ## `as.data.frame()` drops attributes, so the bind collects them.
  ## Otherwise each worker must collect them first. A worker that does
  ## not collect them builds an incomplete cell total without an error.
  between <- list(elpd_cvbridge = -1.5, mcse_cvbridge = 0.02,
                  gap_cvbridge = 3)
  attr(between, "ij_terms") <- list(
    cvbridge = list(L2 = c(0.5, -0.5), l1ss = 0.25),
    cvbridge_mmall = list(L2 = c(0.1, -0.1), l1ss = 0.5))
  psis <- list(elpd_psis = -1.4)
  df <- bind_method_rows(list(between, psis))
  expect_equal(names(df), c("elpd_cvbridge", "mcse_cvbridge", "gap_cvbridge",
                            "elpd_psis"))
  tm <- attr(df, "ij_terms")
  expect_identical(names(tm), c("cvbridge", "cvbridge_mmall"))
  expect_identical(tm$cvbridge$L2, c(0.5, -0.5))
  expect_identical(tm$cvbridge_mmall$l1ss, 0.5)
  ## Two methods may each contribute terms; the names stay the method ids.
  other <- list(elpd_mlbridge_marg = -2)
  attr(other, "ij_terms") <- list(mlbridge_marg = list(L2 = 1, l1ss = 0.1))
  tm2 <- attr(bind_method_rows(list(between, other)), "ij_terms")
  expect_identical(names(tm2),
                   c("cvbridge", "cvbridge_mmall", "mlbridge_marg"))
  ## No attribute when no method attached one: that is every selection
  ## without `ij_mcse`.
  expect_null(attr(bind_method_rows(list(psis)), "ij_terms"))
  ## A malformed sidecar is an error; the bind does not carry it.
  bad <- list(elpd_psis = -1)
  attr(bad, "ij_terms") <- list(list(L2 = 1))
  expect_error(bind_method_rows(list(bad)), "named by method id")
})

test_that("est_cvbridge's ij_terms attribute survives bind_method_rows", {
  ## The end-to-end shape, without a fit: the attribute `est_cvbridge()`
  ## sets and the attribute the bound row carries are the same object.
  terms <- list(cvbridge = list(L2 = stats::rnorm(8), l1ss = 0.3),
                cvbridge_mmall = list(L2 = stats::rnorm(8), l1ss = 0.4))
  row <- setNames(as.list(rep(NA_real_, length(method_columns("cvbridge")))),
                  method_columns("cvbridge"))
  attr(row, "ij_terms") <- terms
  df <- bind_method_rows(list(row))
  expect_identical(attr(df, "ij_terms"), terms)
  expect_equal(check_schema(df, "cvbridge"),
               setdiff(schema_for("cvbridge"), names(df)))
})

test_that("bind_method_rows keeps the column names as given", {
  ## `as.data.frame()` renames a name that is not a syntactic R name
  ## (`check.names`), so `mcse_my_k-hat` would become `mcse_my_k.hat`
  ## and the per-fold frame would miss the declared column.
  row <- bind_method_rows(list(list(elpd_my = -1, `mcse_my_k-hat` = 0.4)))
  expect_identical(names(row), c("elpd_my", "mcse_my_k-hat"))
  expect_equal(row[["mcse_my_k-hat"]], 0.4)
  ## A syntactic name is unchanged.
  expect_identical(names(bind_method_rows(list(list(elpd_my = -1)))),
                   "elpd_my")
})

test_that("bind_method_rows keeps strings as strings and NULL as NA", {
  row <- bind_method_rows(list(list(la_isc_engine_used = "stan"),
                               list(k_psis = NULL)))
  expect_type(row$la_isc_engine_used, "character")
  expect_true(is.na(row$k_psis))
})

test_that("a bound row of the headline LOO methods satisfies its schema", {
  ids <- c("psis", "psis_mm", "mixis")
  key <- setNames(as.list(rep(NA, length(KEY_COLUMNS))), KEY_COLUMNS)
  rows <- c(list(key),
            lapply(ids, function(id)
              setNames(as.list(rep(NA_real_, length(method_columns(id)))),
                       method_columns(id))))
  df <- bind_method_rows(rows)
  expect_equal(check_schema(df, ids), character(0))
})
