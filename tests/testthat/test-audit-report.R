## test-audit-report.R --- `R/audit_report.R` and `exec/build_audit.R`
## (`AUDIT.md` §1.6 and §6).
##
## The table under test comes from `audit_table()` on the synthetic
## sweep tree of `helper-audit.R`, so the renderer is checked against
## the real column set and not against a hand-written frame.
##
## `exec/build_audit.R` is sourced with `LB_SOURCING_FOR_TEST <- TRUE`,
## which skips its main body, as `test-run-sweep-args.R` does for
## `exec/run_sweep.R`. The sourcing environment's parent is
## `globalenv()`, not `emptyenv()`: the sourced functions must still find
## the package functions on the search path.

lb_audit_cli_env <- local({
  env <- new.env(parent = globalenv())
  assign("LB_SOURCING_FOR_TEST", TRUE, envir = env)
  sys.source(testthat::test_path("..", "..", "exec", "build_audit.R"),
             envir = env)
  env
})

# ── Helpers ────────────────────────────────────────────────────────────

## The toy audit table: two cells, two methods, four rows.
ar_toy_table <- function(root) {
  audit_table(root = root, cells = c("sleep", "roaches_p"),
              methods = c("psis", "mixis"), S = 400L, ref_S = 1600L)
}

## The body rows of the audit tables: a markdown row whose first cell is
## an integer `S`. This excludes the rule rows, the header rows, the
## prose tables (`column meanings`, the two rubrics) and the drift
## tables, whose first cell is a cell id.
ar_body_rows <- function(md) {
  ln <- grep("^\\|", md, value = TRUE)
  ln <- ln[!grepl("^\\|[-: |]+\\|$", ln)]
  f <- lapply(strsplit(sub("\\|$", "", sub("^\\|", "", ln)), "|", fixed = TRUE),
              trimws)
  Filter(function(r) grepl("^[0-9]+$", r[[1L]]), f)
}

## The method labels (id plus any footnote marker) of one `### <cell>`
## block.
ar_cell_methods <- function(md, cell) {
  i <- which(md == sprintf("### %s", cell))
  if (length(i) != 1L)
    stop(sprintf("ar_cell_methods(): %d block(s) for %s", length(i), cell))
  ends <- grep("^###|^---$", md)
  ends <- ends[ends > i]
  j <- if (length(ends)) min(ends) else length(md) + 1L
  vapply(ar_body_rows(md[i:(j - 1L)]), function(r) r[[2L]], character(1))
}

ar_markers <- function(x)
  sort(unique(unlist(regmatches(x, gregexpr("\\[[0-9]+\\]", x)))))

## Rows that force footnotes 1 to 3, built from a real row so that every
## column and every type is the one the renderer gets from a real sweep.
ar_with_marked_rows <- function(tab) {
  extra <- do.call(rbind, lapply(c("mixis_bal", "brute", "mlbridge_marg"),
                                 function(m) {
    r <- tab[1L, , drop = FALSE]
    r$method <- m
    r$mcse_source <- "ij"
    r
  }))
  out <- rbind(tab, extra)
  attr(out, "provenance") <- attr(tab, "provenance")
  out
}

# ── 1. Line width ──────────────────────────────────────────────────────

test_that("every line of the report is at most 100 characters", {
  root <- audit_toy_root()
  tab <- ar_toy_table(root)
  drift <- reference_drift(root = root, cells = c("sleep", "roaches_p"),
                           S_low = 400L, S_high = 1600L)
  md <- audit_report_md(ar_with_marked_rows(tab), drift = drift)

  expect_type(md, "character")
  too_long <- md[nchar(md) > 100L]
  ## Compared as a sentence, so a failure prints the offending line.
  expect_identical(paste(too_long, collapse = "\n"), "")
  ## The table rows are the ones the fixed widths protect; at least one
  ## of them must exist, or the check above is vacuous.
  expect_gt(length(ar_body_rows(md)), 0L)
})

test_that("a long cell id and a long method id do not widen a line", {
  root <- audit_toy_root()
  tab <- ar_toy_table(root)
  tab$method[[1L]] <- "brute_mm"
  tab$verdict[[1L]] <- "high-sd"
  tab$diag_OK[[1L]] <- "high-sd-noflag"
  tab$ref[[1L]] <- "cvbridge_mmall@S16000"
  md <- audit_report_md(tab)
  expect_identical(paste(md[nchar(md) > 100L], collapse = "\n"), "")
  ## Nothing is truncated: the long id is still readable.
  expect_true(any(grepl("brute_mm", md, fixed = TRUE)))
  expect_true(any(grepl("high-sd-noflag", md, fixed = TRUE)))
})

# ── 2. The header names the provenance ─────────────────────────────────

test_that("the header prints the provenance stamp of the table", {
  root <- audit_toy_root()
  tab <- ar_toy_table(root)
  md <- audit_report_md(tab)

  expect_identical(md[[1L]], "# Method audit report (LOO + LOGO)")
  expect_true(any(grepl("results tree", md, fixed = TRUE)))
  expect_true(any(grepl(basename(root), md, fixed = TRUE)))
  expect_true(any(grepl("loobench version", md, fixed = TRUE)))
  expect_true(any(grepl("method S: 400", md, fixed = TRUE)))
  expect_true(any(grepl("reference S: 1600", md, fixed = TRUE)))

  ## A table with no stamp still renders, and says the stamp is absent.
  bare <- tab
  attr(bare, "provenance") <- NULL
  expect_true(any(grepl("NOT RECORDED", audit_report_md(bare), fixed = TRUE)))

  ## `title` overrides the default.
  expect_identical(audit_report_md(tab, title = "gate 7")[[1L]], "# gate 7")
})

# ── 3. One row per (cell, method) ──────────────────────────────────────

test_that("each (cell, method) appears once in each of the two tables", {
  root <- audit_toy_root()
  tab <- ar_toy_table(root)
  md <- audit_report_md(tab)

  expect_identical(sort(unique(tab$cell)), sort(c("roaches_p", "sleep")))
  for (cell in unique(tab$cell)) {
    got <- ar_cell_methods(md, cell)
    want <- sort(tab$method[tab$cell == cell])
    ## Two tables per cell, so each method id appears exactly twice.
    expect_identical(sort(unique(got)), want)
    expect_identical(as.integer(table(got)), rep(2L, length(want)))
  }
  ## The split is the fold kind, which is registry data.
  expect_true(any(grepl("^## LOO audit", md)))
  expect_true(any(grepl("^## LOGO-CV audit", md)))
})

test_that("the per-cell header carries the reference, its sd and the folds", {
  root <- audit_toy_root()
  md <- audit_report_md(ar_toy_table(root))
  head <- grep("^Reference: ", md, value = TRUE)
  expect_length(head, 2L)
  expect_true(any(grepl("`cvbridge_mm@S1600`", head, fixed = TRUE)))
  expect_true(any(grepl("`cvbridge@S1600`", head, fixed = TRUE)))
  expect_true(all(grepl("folds: 4", head, fixed = TRUE)))
})

# ── 4. Footnote markers ────────────────────────────────────────────────

test_that("the markers used in the body are exactly the ones defined", {
  root <- audit_toy_root()
  md <- audit_report_md(ar_with_marked_rows(ar_toy_table(root)))

  i <- which(md == "## Footnotes")
  expect_length(i, 1L)
  used <- ar_markers(md[seq_len(i - 1L)])
  defined <- ar_markers(grep("^- \\[[0-9]+\\]", md[i:length(md)], value = TRUE))
  expect_gt(length(used), 0L)
  expect_identical(used, defined)

  ## The four footnote markers of `AUDIT.md` §6; three are forced here,
  ## and `[4]` comes from the `rss` rows the toy sweep produces.
  expect_true(all(c("[1]", "[2]", "[3]") %in% used))
  expect_true(any(grepl("mixis_bal[1]", md, fixed = TRUE)))
  expect_true(any(grepl("brute[2]", md, fixed = TRUE)))
  expect_true(any(grepl("mlbridge_marg[3]", md, fixed = TRUE)))
})

test_that("the report marks a row whose predicted bias is a partial sum", {
  root <- audit_toy_root()
  tab <- ar_toy_table(root)
  tab$mcse_source <- "ij"
  tab$tot_bias_pred[[1L]] <- -0.5
  tab$n_bias_pred_dropped_folds <- c(3L, NA_integer_, NA_integer_, NA_integer_)
  md <- audit_report_md(tab)
  expect_true(any(grepl(sprintf("%s[6]", tab$method[[1L]]), md, fixed = TRUE)))
  ## The footnote is wrapped over several lines, so it is read as one
  ## sentence. The row has 3 reps and 4 folds.
  flat <- paste(trimws(md), collapse = " ")
  expect_true(grepl("sum over the folds with a finite predictor", flat,
                    fixed = TRUE))
  expect_true(grepl("3 fold record(s) of the marked row(s)", flat, fixed = TRUE))
  ## No record left out: no marker and no footnote.
  tab$n_bias_pred_dropped_folds <- c(0L, NA_integer_, NA_integer_, NA_integer_)
  expect_false(any(grepl("[6]", audit_report_md(tab), fixed = TRUE)))
})

test_that("the report marks a brute row that has no predicted bias", {
  root <- audit_toy_root()
  tab <- ar_toy_table(root)
  tab$mcse_source <- "ij"
  tab$method[[1L]] <- "brute"
  tab$tot_bias_pred[[1L]] <- NA_real_
  tab$n_bias_pred_dropped_folds <- NA_integer_
  md <- audit_report_md(tab)
  expect_true(any(grepl("brute[2][7]", md, fixed = TRUE)))
  flat <- paste(trimws(md), collapse = " ")
  expect_true(grepl("p_max = Inf", flat, fixed = TRUE))
  ## With a predicted bias the row keeps marker [2] only.
  tab$tot_bias_pred[[1L]] <- -0.5
  md2 <- audit_report_md(tab)
  expect_true(any(grepl("brute[2]", md2, fixed = TRUE)))
  expect_false(any(grepl("[7]", md2, fixed = TRUE)))
})

test_that("a table without the dropped-record columns renders", {
  ## Every footnote reads its column through `.lb_ar_col()`, so a table
  ## that carries neither count column still renders, and the markers of
  ## the two counts are absent.
  root <- audit_toy_root()
  tab <- ar_toy_table(root)
  tab$mcse_source <- "ij"
  tab <- tab[, setdiff(names(tab), c("n_mcse_dropped_reps",
                                     "n_bias_pred_dropped_folds")),
             drop = FALSE]
  expect_false("n_mcse_dropped_reps" %in% names(tab))
  md <- audit_report_md(tab)
  expect_type(md, "character")
  expect_false(any(grepl("[5]", md, fixed = TRUE)))
  expect_false(any(grepl("[6]", md, fixed = TRUE)))
  expect_false(any(grepl("n_mcse_dropped_reps", md, fixed = TRUE)))
  ## The roxygen example of `audit_report_md()` is such a table.
  ex <- data.frame(cell = "sleep", class = "brms", fold_kind = "loo",
                   S = 4000L, method = "psis", ref = "cvbridge_mm@S16000",
                   n_reps = 100L, n_folds = 144L, tot_bias = 1.22,
                   tot_sd = 0.51, tot_mcse = 0.5, mcse_source = "ij",
                   pct_flagged = 2.2, verdict = "borderline",
                   diag_OK = "YES", stringsAsFactors = FALSE)
  expect_type(audit_report_md(ex), "character")
})

test_that("a report with no accepted change has no footnote section", {
  root <- audit_toy_root()
  tab <- ar_toy_table(root)
  ## `psis` takes the IJ cell total and `mixis` its own joint total, so
  ## no row is an accepted change once `rss` is removed.
  tab$mcse_source <- "ij"
  md <- audit_report_md(tab)
  expect_false(any(md == "## Footnotes"))
  expect_identical(ar_markers(md), character(0))
})

# ── 5. The drift section ───────────────────────────────────────────────

test_that("a NULL drift argument omits the drift section", {
  root <- audit_toy_root()
  tab <- ar_toy_table(root)
  expect_false(any(audit_report_md(tab) == "## Reference drift"))

  drift <- reference_drift(root = root, cells = c("sleep", "roaches_p"),
                           S_low = 400L, S_high = 1600L)
  md <- audit_report_md(tab, drift = drift)
  expect_true(any(md == "## Reference drift"))
  expect_true(any(grepl("sqrt(S) OK", md, fixed = TRUE)))
  ## The drift table is split on the shared key `cell`, so each cell
  ## appears in two drift rows.
  expect_equal(sum(grepl("^\\|sleep ", md)), 2L)
})

# ── 6. Purity ──────────────────────────────────────────────────────────

test_that("audit_report_md writes no file", {
  root <- audit_toy_root()
  tab <- ar_toy_table(root)
  before <- sort(list.files(root, recursive = TRUE))
  d <- withr::local_tempdir()
  withr::with_dir(d, {
    md <- audit_report_md(tab)
    expect_type(md, "character")
  })
  expect_identical(list.files(d, recursive = TRUE, all.files = TRUE,
                              no.. = TRUE), character(0))
  expect_identical(sort(list.files(root, recursive = TRUE)), before)
})

test_that("audit_report_md refuses an empty table and a table with no cell", {
  expect_error(audit_report_md(data.frame()), "non-empty data.frame")
  expect_error(audit_report_md(data.frame(method = "psis")),
               "lacks column")
})

# ── 7. exec/build_audit.R ──────────────────────────────────────────────

test_that("ba_args fills the documented defaults", {
  a <- lb_audit_cli_env$ba_args(character(0))
  expect_identical(a$root, lb_config()$refs_root)
  expect_identical(a$out, a$root)
  expect_null(a$cells)
  expect_null(a$methods)
  expect_identical(a$S, 4000L)
  expect_identical(a$ref_S, 16000L)
  expect_false(a$drift)
  expect_false(a$dry_run)
  expect_false(a$quiet)

  b <- lb_audit_cli_env$ba_args(c("--root", "r", "--cells", "sleep,roaches_p",
                                  "--methods", "psis+mixis", "--S", "400",
                                  "--ref-S", "1600", "--drift", "--dry-run",
                                  "--quiet"))
  expect_identical(b$cells, c("sleep", "roaches_p"))
  expect_identical(b$methods, c("psis", "mixis"))
  expect_identical(b$S, 400L)
  expect_identical(b$ref_S, 1600L)
  expect_identical(b$out, "r")
  expect_true(b$drift && b$dry_run && b$quiet)
})

test_that("the default cell set is every registry cell with a reference", {
  cells <- lb_audit_cli_env$ba_default_cells()
  expect_true(all(c("sleep", "roaches_p", "pupil_group") %in% cells))
  ## The three `verbagg_m*` cells declare no reference, so
  ## they are not requested and cannot make the exit status 2 permanently.
  expect_false(any(grepl("^verbagg_m[0-9]_group$", cells)))
})

test_that("--S takes a list and ba_run binds one table over the S values", {
  expect_identical(lb_audit_cli_env$ba_args(c("--S", "4000,16000"))$S,
                   c(4000L, 16000L))
  expect_identical(lb_audit_cli_env$ba_args(c("--S", "4000+16000"))$S,
                   c(4000L, 16000L))
  expect_error(lb_audit_cli_env$ba_args(c("--S", "4000,x")), "must be an integer")

  root <- audit_toy_root()
  res1 <- res2 <- NULL
  invisible(capture.output({
    res1 <- lb_audit_cli_env$ba_run(root = root, cells = "sleep",
                                    methods = c("psis", "mixis"), S = 400L,
                                    ref_S = 1600L, dry_run = TRUE, quiet = TRUE)
    ## The toy root has only the reference arm at S = 1600, so that S adds
    ## no row; the table equals the single-S one and the provenance lists
    ## both S values.
    res2 <- lb_audit_cli_env$ba_run(root = root, cells = "sleep",
                                    methods = c("psis", "mixis"),
                                    S = c(400L, 1600L), ref_S = 1600L,
                                    dry_run = TRUE, quiet = TRUE)
  }))
  expect_identical(res2$status, 0L)
  expect_equal(as.data.frame(res2$table), as.data.frame(res1$table),
               ignore_attr = TRUE)
  expect_identical(attr(res2$table, "provenance")$S, c(400L, 1600L))
})

test_that("build_audit() is the R interface of the same build", {
  root <- audit_toy_root()
  out <- new_tempdir()
  res <- NULL
  invisible(capture.output(
    res <- build_audit(c("sleep", "roaches_p"), root = root, out = out,
                       methods = c("psis", "mixis"), S = 400L, ref_S = 1600L,
                       dry_run = TRUE, quiet = TRUE)))
  expect_s3_class(res, "lb_audit_result")
  expect_identical(res$status, 0L)
  expect_equal(nrow(as.data.frame(res)), 4L)
  expect_identical(summary(res)$cell, c("sleep", "roaches_p"))
  expect_output(print(res), "audit: complete", fixed = TRUE)
  ## A dry run writes nothing under `out`.
  expect_length(list.files(out), 0L)
})

test_that("build_audit.R --dry-run writes nothing and returns status 0", {
  root <- audit_toy_root()
  out <- new_tempdir()
  res <- NULL
  invisible(capture.output(
    res <- lb_audit_cli_env$ba_run(root = root, out = out,
                                   cells = c("sleep", "roaches_p"),
                                   methods = c("psis", "mixis"),
                                   S = 400L, ref_S = 1600L, dry_run = TRUE,
                                   quiet = TRUE)))
  expect_identical(res$status, 0L)
  expect_true(res$dry_run)
  expect_equal(nrow(res$table), 4L)
  expect_gt(length(res$markdown), 50L)
  ## Nothing under --out. The write path still ran, into a scratch tree.
  expect_identical(list.files(out, recursive = TRUE, all.files = TRUE,
                              no.. = TRUE), character(0))
  expect_true(file.exists(res$out_rds))
  expect_false(startsWith(res$out_rds, normalizePath(out)))
})

test_that("build_audit.R writes the table, the report and the drift table", {
  root <- audit_toy_root()
  out <- new_tempdir()
  res <- NULL
  invisible(capture.output(
    res <- lb_audit_cli_env$ba_run(root = root, out = out,
                                   cells = c("sleep", "roaches_p"),
                                   methods = c("psis", "mixis"),
                                   S = 400L, ref_S = 1600L, drift = TRUE,
                                   quiet = TRUE)))
  expect_identical(res$status, 0L)
  expect_true(file.exists(file.path(out, "audit_table.rds")))
  expect_true(file.exists(file.path(out, "audit_report.md")))
  expect_true(file.exists(file.path(out, "reference_drift_table.rds")))

  ## The provenance attribute stays after the write.
  back <- readRDS(file.path(out, "audit_table.rds"))
  prov <- attr(back, "provenance")
  expect_type(prov, "list")
  expect_identical(prov$root, root)
  expect_identical(prov$ref_S, 1600L)

  md <- readLines(file.path(out, "audit_report.md"))
  expect_identical(md, res$markdown)
  expect_true(any(md == "## Reference drift"))
  expect_identical(paste(md[nchar(md) > 100L], collapse = "\n"), "")
})

test_that("--md moves the report and a skipped cell gives status 2", {
  root <- audit_toy_root()
  out <- new_tempdir()
  md_path <- file.path(new_tempdir(), "report.md")
  res <- NULL
  invisible(capture.output(
    res <- lb_audit_cli_env$ba_run(root = root, out = out,
                                   cells = c("sleep", "pupil_group"),
                                   methods = "psis", S = 400L, ref_S = 1600L,
                                   md = md_path, quiet = TRUE)))
  ## `pupil_group` has no sweep in the toy root: PARTIAL, not failure.
  expect_identical(res$status, 2L)
  expect_identical(res$skipped, "pupil_group")
  expect_identical(res$scored, "sleep")
  expect_true(file.exists(md_path))
  expect_false(file.exists(file.path(out, "audit_report.md")))
})

test_that("an empty audit table gives status 1 and writes nothing", {
  root <- new_tempdir()
  out <- new_tempdir()
  res <- NULL
  invisible(capture.output(
    res <- lb_audit_cli_env$ba_run(root = root, out = out, cells = "sleep",
                                   methods = "psis", S = 400L, ref_S = 1600L,
                                   quiet = TRUE)))
  expect_identical(res$status, 1L)
  expect_null(res$table)
  expect_identical(list.files(out, recursive = TRUE, all.files = TRUE,
                              no.. = TRUE), character(0))
})
