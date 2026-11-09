## test-audit-user-methods.R --- the audit of a user method
## (`R/audit.R`, `R/audit_build.R`, `R/check_cell.R`): the three forms of
## the `flag` field, the `methods` argument of the audit functions, the
## provenance record and the comparison with the sweep manifest.
##
## Everything is synthetic: no fit, no CmdStan. The reference arm and the
## `psis` arm come from `helper-audit.R` (`audit_ref_rep()`,
## `audit_method_rep()`, `audit_write_rep()`, `AUDIT_BASE`); the example
## method and the methods file come from `helper-user-methods.R`
## (`IS_RAW`, `local_methods_file()`). Read both helpers first.

## Pareto-k of the `is_raw` arm, per rep and fold. Three of the twelve
## records are above 0.7, so the default rule gives 25 %.
IS_RAW_K <- list(`1` = c(0.1, 0.2, 0.3, 0.4),
                 `2` = c(0.1, 0.9, 0.2, 0.3),
                 `3` = c(0.8, 0.9, 0.1, 0.2))
## A second diagnostic column of the same method: six of the twelve
## records are above 0.7, so a rule on it gives 50 %.
IS_RAW_K_TAIL <- list(`1` = c(0.9, 0.9, 0.1, 0.1),
                      `2` = c(0.8, 0.1, 0.1, 0.1),
                      `3` = c(0.9, 0.9, 0.9, 0.1))
## Cell-total error of each rep against the reference level; the mean is
## 0, so `tot_bias` is 0 and the verdict is `OK`.
IS_RAW_ERR <- c(0.5, 0, -0.5)

IS_RAW_COLS <- c("elpd_is_raw", "mcse_is_raw", "k_is_raw", "k_is_raw_tail")

## One rep of the `is_raw` arm: the key columns and the columns of the
## method, one row per fold.
is_raw_rep <- function(rep_id, S = 400L) {
  n <- length(AUDIT_FOLDS)
  key <- list(cell = "sleep", rep_id = rep(as.integer(rep_id), n),
              fold = as.integer(AUDIT_FOLDS), S = rep(as.integer(S), n),
              fit_full_n_divergent = rep(0, n),
              fit_full_n_max_treedepth = rep(0, n),
              fit_full_min_ebfmi = rep(1.2, n),
              fit_full_init_kind = rep("random", n),
              fit_mix_init_kind = rep(NA_character_, n))
  ## The key set of a real per-rep file, so a change of the contract
  ## breaks this fixture.
  stopifnot(identical(names(key), KEY_COLUMNS))
  df <- as.data.frame(key, stringsAsFactors = FALSE)
  df$elpd_is_raw <- AUDIT_BASE + IS_RAW_ERR[[rep_id]] / n
  df$mcse_is_raw <- 0.1
  df$k_is_raw <- IS_RAW_K[[as.character(rep_id)]]
  df$k_is_raw_tail <- IS_RAW_K_TAIL[[as.character(rep_id)]]
  df
}

## A results root of the cell `sleep` with three arms at three reps: the
## reference (`ref`, S = 1600), the built-in methods (`fast`) and the
## user method (`is_raw`).
user_audit_root <- function() {
  root <- new_tempdir()
  invisible(lapply(1:3, function(r) {
    audit_write_rep(root, "sleep", 1600L, audit_ref_rep("sleep", r), "ref")
    audit_write_rep(root, "sleep", 400L, audit_method_rep("sleep", r), "fast")
    audit_write_rep(root, "sleep", 400L, is_raw_rep(r), "is_raw")
  }))
  root
}

## The example methods file with another `flag` argument and, when
## `columns` is given, another column set. `flag_text` is the R source
## of the value.
is_raw_file <- function(flag_text = "NULL", columns = NULL,
                        env = parent.frame()) {
  lines <- sub('flag = "k_is_raw"', sprintf("flag = %s", flag_text), IS_RAW,
               fixed = TRUE)
  if (!is.null(columns))
    lines <- sub('c("elpd_is_raw", "mcse_is_raw", "k_is_raw")',
                 sprintf("c(%s)", paste(sprintf('"%s"', columns),
                                        collapse = ", ")),
                 lines, fixed = TRUE)
  local_methods_file(lines, env)
}

## An entry of the same method with the given `flag`, without a methods
## file. The audit reads columns, so no test calls the estimator.
is_raw_entry <- function(flag = NULL, columns = IS_RAW_COLS) {
  method_entry("is_raw", columns = columns, needs = "log_lik", flag = flag,
               estimate = function(ad, spec, full, fold, config, rep_id,
                                   sampling, memo)
                 stats::setNames(as.list(rep(0, length(columns))), columns))
}

## Register entries for one test.
local_user_methods <- function(entries, env = parent.frame()) {
  old <- .lb_push_methods(entries)
  withr::defer(.lb_pop_methods(old), envir = env)
  invisible(entries)
}

## The audit of the toy root, with the log lines it prints.
audit_with_log <- function(root, methods, cells = "sleep") {
  tbl <- NULL
  out <- utils::capture.output(
    tbl <- audit_table(root, cells = cells, methods = methods, S = 400L,
                       ref_S = 1600L))
  list(tbl = tbl, out = out)
}

# ── The default rule, form (iii): `k_<id> > 0.7` ──────────────────────

test_that("the audit scores a user method arm next to psis", {
  root <- user_audit_root()
  f <- is_raw_file()
  my <- read_methods(f)
  r <- audit_with_log(root, my)
  tbl <- r$tbl

  expect_true(all(c("psis", "is_raw") %in% tbl$method))
  row <- tbl[tbl$method == "is_raw", ]
  expect_equal(nrow(row), 1L)
  ## The arm of the row is the tag directory of the sweep.
  expect_equal(row$arm, "is_raw")
  expect_equal(row$n_reps, 3L)
  expect_equal(row$n_folds, length(AUDIT_FOLDS))
  ## Same cell, same reference, same reference arm as the `psis` row.
  expect_equal(row$ref, tbl$ref[tbl$method == "psis"])
  expect_equal(row$ref_S, 1600L)
  expect_equal(row$tot_bias, 0, tolerance = 1e-9)
  expect_equal(row$verdict, "OK")
  ## The entry has `flag = NULL` and the frame has `k_is_raw`, so the
  ## rule is the default one.
  expect_equal(row$flag_rule, "k_is_raw > 0.7")
  expect_equal(row$pct_flagged, 25)
  expect_false(row$hostile_override)
  ## A user method has no bias predictor.
  expect_true(is.na(row$tot_bias_pred))
  expect_true(is.na(row$rmse_pred))
  ## The MCSE is the per-fold RSS of `mcse_is_raw`.
  expect_equal(row$mcse_source, "rss")
  expect_equal(row$tot_mcse, sqrt(4 * 0.1^2), tolerance = 1e-9)

  ## The provenance names the method, its digest and its file.
  prov <- attr(tbl, "provenance")
  expect_identical(prov$user_methods, "is_raw")
  expect_identical(names(prov$user_methods_md5), "is_raw")
  expect_identical(prov$user_methods_md5[["is_raw"]],
                   .lb_method_md5(my$is_raw))
  expect_identical(prov$methods_file, attr(my, "file"))
  ## Entries alone do not restrict the scored set.
  expect_identical(prov$methods, "all present")
  ## The registration ends with the call.
  expect_null(.lb_find_method("is_raw"))
  expect_identical(.lb_user_methods(), list())
})

test_that("without the entry the user method has no row", {
  root <- user_audit_root()
  tbl <- audit_table(root, cells = "sleep", S = 400L, ref_S = 1600L)
  expect_false("is_raw" %in% tbl$method)
  expect_true("psis" %in% tbl$method)
  prov <- attr(tbl, "provenance")
  expect_identical(prov$user_methods, character(0))
  expect_identical(prov$methods_file, NA_character_)
  ## A character `methods` restricts the scored set.
  only <- audit_table(root, cells = "sleep", methods = "psis", S = 400L,
                      ref_S = 1600L)
  expect_identical(only$method, "psis")
  expect_identical(attr(only, "provenance")$methods, "psis")
})

test_that("the audit names a method column that no entry describes", {
  root <- user_audit_root()
  tbl <- NULL
  out <- utils::capture.output(
    tbl <- audit_table(root, cells = "sleep", S = 400L, ref_S = 1600L))
  expect_false("is_raw" %in% tbl$method)
  ## One line per cell and id, with the column, the cell and the way to
  ## score the method.
  said <- grep("neither built in nor given", out, value = TRUE)
  expect_length(said, 1L)
  expect_match(said, "elpd_is_raw", fixed = TRUE)
  expect_match(said, "sleep", fixed = TRUE)
  expect_match(said, "--methods-file", fixed = TRUE)
  ## With the entry of the method there is no such line.
  r <- audit_with_log(root, read_methods(is_raw_file()))
  expect_length(grep("neither built in nor given", r$out), 0L)
  expect_true("is_raw" %in% r$tbl$method)
})

test_that("an id in `methods` restricts the set and an entry adds its id", {
  root <- user_audit_root()
  my <- read_methods(is_raw_file())
  tbl <- audit_table(root, cells = "sleep", methods = list("psis", my$is_raw),
                     S = 400L, ref_S = 1600L)
  expect_setequal(tbl$method, c("psis", "is_raw"))
  expect_identical(attr(tbl, "provenance")$methods, c("psis", "is_raw"))
})

test_that("a frame without the diagnostic column gives no %flag", {
  root <- new_tempdir()
  invisible(lapply(1:3, function(r) {
    audit_write_rep(root, "sleep", 1600L, audit_ref_rep("sleep", r), "ref")
    d <- is_raw_rep(r)
    audit_write_rep(root, "sleep", 400L,
                    d[, setdiff(names(d), c("k_is_raw", "k_is_raw_tail")),
                      drop = FALSE], "is_raw")
  }))
  my <- read_methods(is_raw_file(columns = c("elpd_is_raw", "mcse_is_raw")))
  tbl <- audit_table(root, cells = "sleep", methods = my, S = 400L,
                     ref_S = 1600L)
  row <- tbl[tbl$method == "is_raw", ]
  expect_equal(nrow(row), 1L)
  expect_true(is.na(row$pct_flagged))
  expect_true(is.na(row$flag_rule))
  expect_identical(row$diag_OK, "N/A")
})

# ── Form (i): a column name ───────────────────────────────────────────

test_that("a `flag` column name gives the rule of that column", {
  root <- user_audit_root()
  my <- read_methods(is_raw_file(flag_text = '"k_is_raw_tail"',
                                 columns = IS_RAW_COLS))
  expect_identical(my$is_raw$flag, "k_is_raw_tail")
  tbl <- audit_table(root, cells = "sleep", methods = my, S = 400L,
                     ref_S = 1600L)
  row <- tbl[tbl$method == "is_raw", ]
  expect_equal(row$flag_rule, "k_is_raw_tail > 0.7")
  expect_equal(row$pct_flagged, 50)

  ## A column that the frame does not carry gives no %flag.
  gone <- is_raw_entry(flag = "k_is_raw_gone",
                       columns = c(IS_RAW_COLS, "k_is_raw_gone"))
  tbl2 <- audit_table(root, cells = "sleep", methods = gone, S = 400L,
                      ref_S = 1600L)
  row2 <- tbl2[tbl2$method == "is_raw", ]
  expect_true(is.na(row2$pct_flagged))
  expect_true(is.na(row2$flag_rule))
})

# ── Form (ii): a function of the per-fold frame ───────────────────────

test_that("a `flag` function gives its own rule, numerator and denominator", {
  root <- user_audit_root()
  src <- paste0("function(df) list(fired = df$k_is_raw > 0.3, ",
                "keep = df$fold > 2, rule = \"k_is_raw > 0.3 on folds 3-4\")")
  my <- read_methods(is_raw_file(flag_text = src))
  expect_true(is.function(my$is_raw$flag))
  tbl <- audit_table(root, cells = "sleep", methods = my, S = 400L,
                     ref_S = 1600L)
  row <- tbl[tbl$method == "is_raw", ]
  expect_equal(row$flag_rule, "k_is_raw > 0.3 on folds 3-4")
  ## Six counted records (folds 3 and 4 of three reps), one of them
  ## fired (rep 1, fold 4).
  expect_equal(row$pct_flagged, 100 / 6, tolerance = 1e-9)
})

test_that("a `flag` function without a rule text gets the default text", {
  d <- is_raw_rep(1L)
  entry <- is_raw_entry(flag = function(df)
    list(fired = df$k_is_raw > 0.3, keep = rep(TRUE, nrow(df))))
  local_user_methods(list(is_raw = entry))
  f <- .lb_flag_fired(d, "is_raw")
  expect_identical(f$rule, "flag function of is_raw")
  expect_equal(.lb_flag_rate(d, "is_raw")$pct, 25)
})

test_that("NA in `fired` is not fired and NA in `keep` is not counted", {
  d <- is_raw_rep(1L)
  entry <- is_raw_entry(flag = function(df)
    list(fired = c(NA, TRUE, FALSE, TRUE), keep = c(TRUE, TRUE, NA, FALSE),
         rule = "my rule"))
  local_user_methods(list(is_raw = entry))
  f <- .lb_flag_fired(d, "is_raw")
  expect_identical(f$fired, c(FALSE, TRUE, FALSE, TRUE))
  expect_identical(f$keep, c(TRUE, TRUE, FALSE, FALSE))
  expect_identical(f$rule, "my rule")
  ## Two counted records, one of them fired.
  expect_equal(.lb_flag_rate(d, "is_raw")$pct, 50)
})

test_that("a flag function that fails leaves the row without a %flag", {
  root <- user_audit_root()
  entry <- is_raw_entry(flag = function(df) stop("no diagnostic here"))
  r <- audit_with_log(root, entry)
  row <- r$tbl[r$tbl$method == "is_raw", ]
  ## The row is scored; only the flag is missing.
  expect_equal(nrow(row), 1L)
  expect_equal(row$tot_bias, 0, tolerance = 1e-9)
  expect_true(is.na(row$pct_flagged))
  expect_true(is.na(row$flag_rule))
  expect_identical(row$diag_OK, "N/A")
  said <- grep("flag function", r$out, value = TRUE)
  expect_true(length(said) >= 1L)
  expect_true(all(grepl("is_raw", said)))
  expect_true(any(grepl("no diagnostic here", said, fixed = TRUE)))
})

test_that("a flag function with the wrong result length leaves no %flag", {
  root <- user_audit_root()
  entry <- is_raw_entry(flag = function(df)
    list(fired = TRUE, keep = TRUE, rule = "one value for every record"))
  r <- audit_with_log(root, entry)
  row <- r$tbl[r$tbl$method == "is_raw", ]
  expect_equal(nrow(row), 1L)
  expect_true(is.na(row$pct_flagged))
  expect_true(is.na(row$flag_rule))
  said <- grep("flag function", r$out, value = TRUE)
  expect_true(length(said) >= 1L)
  expect_true(any(grepl("logical of length 4", said, fixed = TRUE)))

  ## A result that is not a list, and a rule that is not one string, are
  ## the same case.
  d <- is_raw_rep(1L)
  for (fl in list(function(df) "fired",
                  function(df) list(fired = rep(TRUE, nrow(df)),
                                    keep = rep(TRUE, nrow(df)),
                                    rule = c("a", "b")))) {
    old <- .lb_push_methods(list(is_raw = is_raw_entry(flag = fl)))
    out <- utils::capture.output(fr <- .lb_flag_rate(d, "is_raw"))
    .lb_pop_methods(old)
    expect_true(is.na(fr$pct))
    expect_true(is.na(fr$rule))
    expect_true(any(grepl("flag function", out)))
  }
})

test_that("the flag result is read by exact name", {
  ## `$` matches a list name partially, so `$keep` would return an
  ## element named `keeper`.
  d <- is_raw_rep(1L)
  entry <- is_raw_entry(flag = function(df)
    list(fired = df$k_is_raw > 0.3, keeper = rep(TRUE, nrow(df))))
  local_user_methods(list(is_raw = entry))
  out <- utils::capture.output(fr <- .lb_flag_rate(d, "is_raw"))
  expect_true(is.na(fr$pct))
  expect_true(is.na(fr$rule))
  expect_true(any(grepl("returned no list with `fired` and `keep`", out,
                        fixed = TRUE)))
})

# ── The cell-total MCSE field (`mcse_total`) ──────────────────────────

## Per-rep cell-total MCSE of the `is_raw` arm. Every value differs
## from the per-fold RSS (0.2 = sqrt(4 * 0.1^2)), so the two sources
## give different numbers.
IS_RAW_TOTAL <- c(0.4, 0.5, 0.6)

## A results root whose `is_raw` arm also carries `mcse_is_raw_total`:
## one value per rep, repeated on every fold row of that rep.
user_total_root <- function(values = IS_RAW_TOTAL) {
  root <- new_tempdir()
  invisible(lapply(1:3, function(r) {
    audit_write_rep(root, "sleep", 1600L, audit_ref_rep("sleep", r), "ref")
    d <- is_raw_rep(r)
    d$mcse_is_raw_total <- values[[r]]
    audit_write_rep(root, "sleep", 400L, d, "is_raw")
  }))
  root
}

## The `is_raw` entry with the cell-total column, named in `mcse_total`
## or left out of it.
is_raw_total_entry <- function(mcse_total = "mcse_is_raw_total") {
  cols <- c(IS_RAW_COLS, "mcse_is_raw_total")
  method_entry("is_raw", columns = cols, needs = "log_lik",
               mcse_total = mcse_total,
               estimate = function(ad, spec, full, fold, config, rep_id,
                                   sampling, memo)
                 stats::setNames(as.list(rep(0, length(cols))), cols))
}

test_that("mcse_total is the cell-total MCSE of the user method row", {
  root <- user_total_root()
  e <- is_raw_total_entry()
  row <- with(audit_with_log(root, e), tbl[tbl$method == "is_raw", ])
  expect_equal(nrow(row), 1L)
  expect_equal(row$mcse_source, "total")
  ## One scalar per rep, then the mean over reps (`score_vs_reference()`).
  expect_equal(row$tot_mcse, mean(IS_RAW_TOTAL), tolerance = 1e-12)
  ## Not the RSS of the four per-fold MCSEs of 0.1.
  expect_false(isTRUE(all.equal(row$tot_mcse, sqrt(4 * 0.1^2))))
  ## The rest of the row is the row of any user method.
  expect_equal(row$tot_bias, 0, tolerance = 1e-9)
  expect_equal(row$pct_flagged, 25)
  expect_true(is.na(row$tot_bias_pred))

  ## Per rep: the value of the column, taken once and never summed over
  ## folds.
  local_user_methods(list(is_raw = e))
  d <- is_raw_rep(2L)
  d$mcse_is_raw_total <- IS_RAW_TOTAL[[2L]]
  agg <- aggregate_per_rep(d, "is_raw")
  expect_identical(agg$mcse_source, "total")
  expect_equal(agg$mcse_total, IS_RAW_TOTAL[[2L]])
})

test_that("the audit falls back to the RSS without a usable mcse_total column", {
  rss <- sqrt(4 * 0.1^2)
  ## The column is in every rep and `NA` in every row.
  na_row <- with(audit_with_log(user_total_root(rep(NA_real_, 3L)),
                                is_raw_total_entry()),
                 tbl[tbl$method == "is_raw", ])
  expect_equal(na_row$mcse_source, "rss")
  expect_equal(na_row$tot_mcse, rss, tolerance = 1e-9)

  ## The arm does not carry the column at all.
  gone <- with(audit_with_log(user_audit_root(), is_raw_total_entry()),
               tbl[tbl$method == "is_raw", ])
  expect_equal(gone$mcse_source, "rss")
  expect_equal(gone$tot_mcse, rss, tolerance = 1e-9)

  ## The column is there and the entry does not name it.
  unused <- with(audit_with_log(user_total_root(), is_raw_total_entry(NULL)),
                 tbl[tbl$method == "is_raw", ])
  expect_equal(unused$mcse_source, "rss")
  expect_equal(unused$tot_mcse, rss, tolerance = 1e-9)

  ## One rep without a finite value: that rep takes the RSS, and the
  ## sources of the reps are joined.
  mixed <- with(audit_with_log(user_total_root(c(0.4, NA_real_, 0.6)),
                               is_raw_total_entry()),
                tbl[tbl$method == "is_raw", ])
  expect_equal(mixed$mcse_source, "total+rss")
  expect_equal(mixed$tot_mcse, mean(c(0.4, rss, 0.6)), tolerance = 1e-9)
})

test_that("the mcse_total lookup reads the entry, also for a derived row", {
  ## A derived row is scored from the columns of its component, so the
  ## lookup must read the entry and not a list of estimator ids.
  d <- is_raw_rep(1L)
  d$elpd_d1 <- d$elpd_is_raw
  d$mcse_d1 <- 0.2
  d$mcse_d1_total <- 0.75
  cols <- c("elpd_d1", "mcse_d1", "mcse_d1_total")
  with_entry <- method_entry("d1", kind = "derived", components = "is_raw",
                             columns = cols, mcse_total = "mcse_d1_total")
  old <- .lb_push_methods(list(d1 = with_entry))
  mc <- .lb_rep_mcse(d, "d1", NULL)
  .lb_pop_methods(old)
  expect_identical(mc$source, "total")
  expect_equal(mc$value, 0.75)

  ## The same frame without the field: the per-fold RSS of `mcse_d1`.
  plain <- method_entry("d1", kind = "derived", components = "is_raw",
                        columns = cols)
  old2 <- .lb_push_methods(list(d1 = plain))
  mc2 <- .lb_rep_mcse(d, "d1", NULL)
  .lb_pop_methods(old2)
  expect_identical(mc2$source, "rss")
  expect_equal(mc2$value, sqrt(4 * 0.2^2), tolerance = 1e-12)
  expect_null(.lb_find_method("d1"))
})

# ── The sweep manifest of the arm ─────────────────────────────────────

test_that("the audit warns when the manifest records another definition", {
  root <- user_audit_root()
  my <- read_methods(is_raw_file())
  d <- resume_dir_for(resolve_model("sleep"), 400L, tag = "is_raw",
                      root = root)
  manifest <- function(recs)
    write_sweep_manifest(d, list(cells = "sleep", methods = "is_raw",
                                 S = 400L, reps = 3L, root = root,
                                 site = "local", user_methods = recs),
                         dev_deps = character(0))

  ## No manifest: the estimator of the output is not known.
  none <- audit_with_log(root, my)
  warn <- grep("audit WARNING", none$out, value = TRUE)
  expect_length(warn, 1L)
  expect_match(warn, "records no definition of method is_raw", fixed = TRUE)
  expect_match(warn, "sleep", fixed = TRUE)
  expect_match(warn, "S400_is_raw", fixed = TRUE)

  ## The manifest of a sweep that ran another estimator under the id.
  other <- my
  other$is_raw$estimate <- function(ad, spec, full, fold, config, rep_id,
                                    sampling, memo) list()
  manifest(lb_sweep_user_methods(other, "is_raw"))
  differ <- audit_with_log(root, my)
  warn2 <- grep("audit WARNING", differ$out, value = TRUE)
  expect_length(warn2, 1L)
  expect_match(warn2, "ran with another definition", fixed = TRUE)
  expect_match(warn2, "is_raw", fixed = TRUE)
  expect_match(warn2, substr(.lb_method_md5(my$is_raw), 1L, 8L), fixed = TRUE)
  ## The audit warns and scores the row anyway.
  expect_true("is_raw" %in% differ$tbl$method)

  ## The same definition gives no warning, and an arm without a user
  ## method column is never compared.
  manifest(lb_sweep_user_methods(my, "is_raw"))
  same <- audit_with_log(root, my)
  expect_length(grep("audit WARNING", same$out), 0L)
  expect_true("is_raw" %in% same$tbl$method)
})

# ── A derived audit row of a user method ──────────────────────────────

## One rep of an `is_raw` arm that also carries the columns of the
## derived row `is_raw_psis`: a second estimate of every fold, 0.25 nat
## above the first one, with its own per-rep cell-total MCSE.
is_raw_derived_rep <- function(rep_id, total = 0.3) {
  d <- is_raw_rep(rep_id)
  n <- length(AUDIT_FOLDS)
  d$elpd_is_raw_psis <- d$elpd_is_raw + 0.25 / n
  d$mcse_is_raw_psis <- 0.2
  d$mcse_is_raw_psis_total <- total
  d
}

## A results root whose `is_raw` arm carries both column sets, next to
## the reference arm and the built-in arm of `user_audit_root()`.
derived_audit_root <- function() {
  root <- new_tempdir()
  invisible(lapply(1:3, function(r) {
    audit_write_rep(root, "sleep", 1600L, audit_ref_rep("sleep", r), "ref")
    audit_write_rep(root, "sleep", 400L, audit_method_rep("sleep", r), "fast")
    audit_write_rep(root, "sleep", 400L, is_raw_derived_rep(r), "is_raw")
  }))
  root
}

## The estimator that writes both column sets, and the derived row of
## the second set. `...` holds further `method_entry()` arguments of the
## derived entry.
is_raw_derived_entries <- function(..., with_total = TRUE) {
  dcols <- c("elpd_is_raw_psis", "mcse_is_raw_psis")
  if (with_total) dcols <- c(dcols, "mcse_is_raw_psis_total")
  cols <- c(IS_RAW_COLS, dcols)
  list(method_entry("is_raw", columns = cols, needs = "log_lik",
                    flag = "k_is_raw",
                    estimate = function(ad, spec, full, fold, config, rep_id,
                                        sampling, memo)
                      stats::setNames(as.list(rep(0, length(cols))), cols)),
       method_entry("is_raw_psis", kind = "derived", components = "is_raw",
                    columns = dcols, ...))
}

test_that("the audit scores a derived row of a user method", {
  root <- derived_audit_root()
  r <- audit_with_log(root,
                      is_raw_derived_entries(
                        mcse_total = "mcse_is_raw_psis_total"))
  tbl <- r$tbl
  expect_true(all(c("psis", "is_raw", "is_raw_psis") %in% tbl$method))
  row <- tbl[tbl$method == "is_raw_psis", ]
  expect_equal(nrow(row), 1L)
  expect_equal(row$arm, "is_raw")
  expect_equal(row$n_reps, 3L)
  expect_equal(row$n_folds, length(AUDIT_FOLDS))
  ## Its own `elpd_` column: the second estimate is 0.25 nat above the
  ## reference, and the estimator row keeps its own bias of 0.
  expect_equal(row$tot_bias, 0.25, tolerance = 1e-9)
  expect_equal(tbl$tot_bias[tbl$method == "is_raw"], 0, tolerance = 1e-9)
  ## The `mcse_total` column of the derived entry.
  expect_equal(row$mcse_source, "total")
  expect_equal(row$tot_mcse, 0.3, tolerance = 1e-12)
  ## No `flag` and no `k_is_raw_psis` column: the Pareto-k of the
  ## component gives the rule.
  expect_equal(row$flag_rule, "k_is_raw > 0.7")
  expect_equal(row$pct_flagged, 25)
  ## A derived row of a user method has no bias predictor either.
  expect_true(is.na(row$tot_bias_pred))
  expect_true(is.na(row$rmse_pred))
  ## The provenance names both entries.
  prov <- attr(tbl, "provenance")
  expect_identical(prov$user_methods, c("is_raw", "is_raw_psis"))
  expect_null(.lb_find_method("is_raw_psis"))

  ## Without `mcse_total`, the row takes the RSS of its own per-fold
  ## MCSE column.
  plain <- audit_with_log(root, is_raw_derived_entries(with_total = FALSE))
  prow <- plain$tbl[plain$tbl$method == "is_raw_psis", ]
  expect_equal(prow$mcse_source, "rss")
  expect_equal(prow$tot_mcse, sqrt(4 * 0.2^2), tolerance = 1e-9)
  ## A `flag` column that the frame does not carry gives no %flag.
  flagged <- audit_with_log(root,
                            is_raw_derived_entries(flag = "mcse_is_raw_psis"))
  frow <- flagged$tbl[flagged$tbl$method == "is_raw_psis", ]
  expect_equal(frow$flag_rule, "mcse_is_raw_psis > 0.7")
  expect_equal(frow$pct_flagged, 0)
})

test_that("the derived columns of a given component are no unknown method", {
  root <- derived_audit_root()
  ## Without any entry both ids are named, one line each.
  out <- utils::capture.output(
    tbl <- audit_table(root, cells = "sleep", S = 400L, ref_S = 1600L))
  said <- grep("neither built in nor given", out, value = TRUE)
  expect_length(said, 2L)
  expect_true(any(grepl("elpd_is_raw\\b", said)))
  expect_true(any(grepl("elpd_is_raw_psis", said, fixed = TRUE)))
  expect_false(any(c("is_raw", "is_raw_psis") %in% tbl$method))

  ## With the estimator entry alone, `elpd_is_raw_psis` is a column of
  ## that method, so no line names it. The row is not scored, because
  ## the call gives no entry of the derived row.
  r <- audit_with_log(root, is_raw_derived_entries()[[1L]])
  expect_length(grep("neither built in nor given", r$out), 0L)
  expect_true("is_raw" %in% r$tbl$method)
  expect_false("is_raw_psis" %in% r$tbl$method)
})

test_that("check_cell lists the estimator and not its derived row", {
  my <- is_raw_derived_entries()
  r <- check_cell("sleep", methods = my)
  expect_true("is_raw" %in% r$methods$method)
  expect_false("is_raw_psis" %in% r$methods$method)
  expect_output(print(r), "is_raw")
  expect_null(.lb_find_method("is_raw_psis"))
})

# ── The audit without a reference ─────────────────────────────────────

test_that("audit_table_noref takes the same `methods` argument", {
  root <- user_audit_root()
  my <- read_methods(is_raw_file())
  tbl <- NULL
  utils::capture.output(
    tbl <- audit_table_noref(root, cells = "sleep", methods = my, S = 400L))
  row <- tbl[tbl$method == "is_raw", ]
  expect_equal(nrow(row), 1L)
  expect_equal(row$arm, "is_raw")
  expect_equal(row$elpd, sum(AUDIT_BASE), tolerance = 1e-9)
  expect_equal(row$pct_flagged, 25)
  expect_equal(row$flag_rule, "k_is_raw > 0.7")
  expect_true(is.na(row$tot_bias_pred))
  prov <- attr(tbl, "provenance")
  expect_identical(prov$user_methods, "is_raw")
  expect_identical(prov$methods_file, attr(my, "file"))
  ## An id restricts the scored set here too.
  tbl2 <- NULL
  utils::capture.output(
    tbl2 <- audit_table_noref(root, cells = "sleep", S = 400L,
                              methods = list("psis", my$is_raw)))
  expect_setequal(tbl2$method, c("psis", "is_raw"))
  expect_null(.lb_find_method("is_raw"))
})

# ── build_audit ───────────────────────────────────────────────────────

test_that("build_audit scores a user method and records it", {
  root <- user_audit_root()
  my <- read_methods(is_raw_file())
  res <- NULL
  utils::capture.output(
    res <- build_audit(cells = "sleep", root = root, methods = my, S = 400L,
                       ref_S = 1600L, dry_run = TRUE, quiet = TRUE))
  tbl <- as.data.frame(res)
  expect_true("is_raw" %in% tbl$method)
  row <- tbl[tbl$method == "is_raw", ]
  expect_equal(row$pct_flagged, 25)
  expect_equal(row$flag_rule, "k_is_raw > 0.7")
  prov <- attr(res$table, "provenance")
  expect_identical(prov$user_methods, "is_raw")
  expect_identical(prov$methods_file, attr(my, "file"))
  ## The build prints the digest of the method it scores.
  line <- .lb_audit_provenance_lines(prov)
  expect_true(any(grepl("user methods = is_raw@", line)))
  ## The report has the row of the method.
  expect_true(any(grepl("is_raw", res$markdown)))
  expect_null(.lb_find_method("is_raw"))
})

# ── check_cell ────────────────────────────────────────────────────────

test_that("check_cell lists a user method in its method table", {
  my <- read_methods(is_raw_file())
  r <- check_cell("sleep", methods = my)
  m <- r$methods[r$methods$method == "is_raw", ]
  expect_equal(nrow(m), 1L)
  expect_true(m$available)
  expect_identical(m$reason, "")
  ## The report and the summaries work with the extra row.
  expect_output(print(r), "is_raw")
  expect_equal(summary(r)$methods, sum(r$methods$available))
  expect_true(nrow(as.data.frame(r)) > 0L)
  ## One entry, not in a list, is also accepted.
  r2 <- check_cell("sleep", methods = my$is_raw)
  expect_true("is_raw" %in% r2$methods$method)
  ## The registration ends with the call.
  expect_null(.lb_find_method("is_raw"))

  ## Method ids are refused: the table already lists every built-in
  ## estimator.
  expect_error(check_cell("sleep", methods = "psis"), "not method ids")
  expect_error(check_cell("sleep", methods = c("psis", "mixis")),
               "not method ids")
  expect_error(check_cell("sleep", methods = list("psis", my$is_raw)),
               "are method ids")
  expect_null(.lb_find_method("is_raw"))
})

# ── exec/build_audit.R --methods-file ─────────────────────────────────

## The script sourced with its main body switched off, as in
## `test-audit-report.R`.
ba_env <- function() {
  e <- new.env(parent = globalenv())
  assign("LB_SOURCING_FOR_TEST", TRUE, envir = e)
  sys.source(testthat::test_path("..", "..", "exec", "build_audit.R"), envir = e)
  e
}

test_that("build_audit.R --methods-file adds the methods, --methods restricts", {
  ba <- ba_env()
  f <- is_raw_file()
  my <- read_methods(f)
  expect_true(is.na(ba$ba_args(character(0))$methods_file))
  expect_identical(ba$ba_args(c("--methods-file", f))$methods_file, f)
  ## Without the flag the value is the ids alone.
  expect_identical(ba$ba_methods(ba$ba_args(c("--methods", "psis,mixis"))),
                   c("psis", "mixis"))
  expect_null(ba$ba_methods(ba$ba_args(character(0))))

  ## The flag alone: one entry, no restriction of the scored set.
  m1 <- ba$ba_methods(ba$ba_args(c("--methods-file", f)))
  expect_identical(attr(m1, "file"), attr(my, "file"))
  ma1 <- .lb_audit_methods_arg(m1, "build_audit.R")
  withr::defer(.lb_pop_methods(ma1$old))
  expect_null(ma1$ids)
  expect_identical(names(ma1$entries), "is_raw")
  expect_identical(.lb_find_method("is_raw")$id, "is_raw")
  .lb_pop_methods(ma1$old)

  ## Both flags: the ids of `--methods` and the ids of the file.
  m2 <- ba$ba_methods(ba$ba_args(c("--methods", "psis", "--methods-file", f)))
  ma2 <- .lb_audit_methods_arg(m2, "build_audit.R")
  withr::defer(.lb_pop_methods(ma2$old))
  expect_identical(ma2$ids, c("psis", "is_raw"))
  expect_identical(names(ma2$entries), "is_raw")
  .lb_pop_methods(ma2$old)
  expect_null(.lb_find_method("is_raw"))

  ## The restriction and the entries score the same rows as the audit of
  ## the toy root, so the script and `build_audit()` agree.
  root <- user_audit_root()
  tbl <- audit_table(root, cells = "sleep", methods = m2, S = 400L, ref_S = 1600L)
  expect_setequal(tbl$method, c("psis", "is_raw"))

  ## A missing file names the path; the main body turns the error into
  ## exit status 1.
  expect_error(ba$ba_methods(list(methods = NULL, methods_file = "/no/such/file.R")),
               "methods file not found: /no/such/file.R", fixed = TRUE)
})

test_that("build_audit.R --help lists --methods-file", {
  skip_if_not(nzchar(Sys.which("Rscript")), "Rscript not available")
  root <- testthat::test_path("..", "..")
  skip_if_not(file.exists(file.path(root, "exec", "build_audit.R")))
  withr::local_dir(root)
  out <- suppressWarnings(system2("Rscript", c("exec/build_audit.R", "--help"),
                                  stdout = TRUE, stderr = TRUE))
  txt <- paste(out, collapse = "\n")
  expect_identical(attr(out, "status") %||% 0L, 0L, info = txt)
  expect_true(grepl("--methods-file FILE", txt, fixed = TRUE))
})

test_that("check_cell reports a user method that the cell cannot run", {
  logo <- method_entry("is_raw_logo", fold_kinds = "logo",
                       columns = c("elpd_is_raw_logo", "mcse_is_raw_logo"),
                       estimate = function(ad, spec, full, fold, config,
                                           rep_id, sampling, memo) list())
  r <- check_cell("sleep", methods = list(logo))
  m <- r$methods[r$methods$method == "is_raw_logo", ]
  expect_equal(nrow(m), 1L)
  expect_false(m$available)
  expect_match(m$reason, "fold kind loo")
})
