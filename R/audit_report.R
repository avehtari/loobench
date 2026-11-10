## audit_report.R --- render the unified audit table as markdown.
##
## The input is the one table that `audit_table()` returns (AUDIT.md).
##
## The renderer is a library function. `audit_report_md()` takes the
## table and returns the lines; `exec/build_audit.R` writes them. Nothing
## in this file touches the file system, so the tests check the layout
## without a results tree.
##
## Layout
##
## 1. The header prints the `attr(tbl, "provenance")` of the table.
## 2. The full set of 18 columns on one markdown row is 123 characters.
##    A table line is capped at 100 characters, so each cell block is two
##    tables with the shared key `(S, method)`: accuracy first, then the
##    diagnostic columns.
## 3. The LOO / LOGO split comes from `fold_kind`, which is registry
##    data.
##
## A row whose scoring rule needs a remark carries a footnote marker in
## the method cell. The report defines each marker once, at its end, and
## lists only the markers that the body uses.

# ── Fixed column widths ────────────────────────────────────────────────
#
# The widths are fixed and do not come from `format()` on the data, so a
# long method id or verdict cannot make a line longer than 100
# characters. The comments state the sums: re-check them for a new column.

## Accuracy table: 83 characters of cells + 10 pipes = 93.
.LB_AR_W_A <- c(S = 5L, method = 26L, reps = 4L, bias = 8L, bias_pred = 9L,
                sd = 7L, se = 7L, rmse = 7L, verdict = 10L)

## Diagnostic table: 84 + 9 = 93.
.LB_AR_W_B <- c(S = 5L, method = 26L, mcse = 8L, `mcse/sd` = 7L,
                mcse_high = 9L, rmse_pred = 9L, `%flag` = 6L, diag_OK = 14L)

## Drift tables: 71 + 7 = 78 and 72 + 7 = 79.
.LB_AR_W_D1 <- c(cell = 20L, ref = 22L, `n_lo/n_hi` = 9L, sd_lo = 7L,
                 sd_hi = 7L, ratio = 6L)
.LB_AR_W_D2 <- c(cell = 20L, delta = 8L, se_delta = 8L, z = 6L,
                 ratio_trim = 10L, verdict = 20L)

## The tables of a cell without a reference: 74 + 9 = 83 and 89 + 10 = 99.
.LB_AR_W_NA <- c(S = 5L, method = 26L, reps = 4L, elpd = 10L, se = 7L,
                 sd = 7L, diff = 8L, diff_se = 7L)
.LB_AR_W_NB <- c(S = 5L, method = 26L, mcse = 8L, `mcse/sd` = 7L,
                 mcse_high = 9L, bias_pred = 9L, rmse_pred = 9L, `%flag` = 6L,
                 sd_vs_psis = 10L)

## The hard cap on a line of the report, in characters.
.LB_AR_MAX_WIDTH <- 100L

## Right-aligned columns, by header name.
.LB_AR_NUMERIC <- c("S", "reps", "bias", "bias_pred", "sd", "se", "rmse",
                    "mcse", "mcse/sd", "rmse_pred", "%flag", "n_lo/n_hi",
                    "sd_lo", "sd_hi", "ratio", "delta", "se_delta", "z",
                    "ratio_trim", "elpd", "diff", "diff_se", "sd_vs_psis")

## A missing value, in ASCII: the line-length check counts characters,
## and a multi-byte dash makes `formatC()` pad by bytes.
.LB_AR_NA <- "-"

# ── The footnotes ──────────────────────────────────────────────────────
#
# One entry per scoring rule that needs a remark in the report. `test`
# decides which rows carry the marker; `text` is the definition that is
# printed once at the end. The position in the list is the marker number.

.LB_AR_FOOTNOTES <- list(
  list(
    test = function(tab) as.character(tab$method) %in% "mixis_bal",
    text = paste0("`mixis_bal` is scored with ",
                  "`max(k_mixis_bal, k_mixis_bal_common) > 0.7`, ",
                  "the same rule as `mixis`.")),
  list(
    test = function(tab) as.character(tab$method) %in%
      c("brute", "brute_mm"),
    text = paste0("The `brute` flag is the dangerous-fold ",
                  "rule `k_truncgpd_brute > 0.7 & ",
                  "abs(bias_jensen_truncgpd_brute_hybrid) > 1`. ",
                  "A per-rep file written before these columns existed ",
                  "has neither column and uses `k_brute > 0.7 & ",
                  "abs(bias_jensen_truncgpd_brute) > 1` (`y_max = Inf`); ",
                  "the row's `flag_rule` says which rule ran.")),
  list(
    test = function(tab) as.character(tab$method) %in% "mlbridge_marg",
    text = paste0("`mlbridge_marg` uses the two-term predicate ",
                  "`!is.finite(elpd_mlbridge_marg) | mcse_mlbridge_marg >= 0.3`. ",
                  "There is no cross-density gap term, because the ",
                  "method declares no gap column.")),
  list(
    test = function(tab) {
      src <- as.character(.lb_ar_col(tab, "mcse_source", NA_character_))
      !is.na(src) & src == "rss"
    },
    text = paste0("`mcse` is the per-fold RSS (`mcse_source = \"rss\"`), ",
                  "not a cell total. The method declares no cell-total ",
                  "MCSE column, or the column is all-NA in every rep. ",
                  "The RSS drops the positive cross-fold covariance, so ",
                  "`mcse/sd` can read low.")),
  list(
    test = function(tab) {
      v <- suppressWarnings(as.numeric(
        .lb_ar_col(tab, "n_mcse_dropped_reps")))
      !is.na(v) & v > 0
    },
    text = paste0("In some reps a fold with a finite elpd has a non-finite ",
                  "MCSE (`n_mcse_dropped_reps` > 0). The RSS leaves that ",
                  "fold out, so `mcse` understates the cell-total MCSE.")),
  list(
    test = function(tab) {
      v <- suppressWarnings(as.integer(
        .lb_ar_col(tab, "n_bias_pred_dropped_folds", NA_integer_)))
      !is.na(v) & v > 0
    },
    ## The count is per row, so the text is built from the marked rows.
    text = function(tab) {
      v <- suppressWarnings(as.integer(
        .lb_ar_col(tab, "n_bias_pred_dropped_folds", NA_integer_)))
      hit <- !is.na(v) & v > 0
      sprintf(paste0("`bias_pred` of a marked row is a sum over the folds ",
                     "with a finite predictor. %d fold record(s) of the ",
                     "marked row(s) have no finite predictor, so they ",
                     "are not in the sum. The column ",
                     "`n_bias_pred_dropped_folds` of the audit table gives ",
                     "the count of each row."),
              sum(v[hit]))
    }),
  list(
    test = function(tab) {
      m <- as.character(.lb_ar_col(tab, "method", NA_character_))
      bp <- suppressWarnings(as.numeric(.lb_ar_col(tab, "tot_bias_pred")))
      !is.na(m) & !is.finite(bp) &
        (m %in% c("brute", "brute_mm", "brute_mmraw") |
           grepl("^brute_int_", m))
    },
    text = paste0("This row has no predicted bias. The `brute` family reads ",
                  "the truncated-GPD predictor of the `_hybrid` columns ",
                  "(`brute_mm` and `brute_mmraw` read the post-MM column ",
                  "first), and `bias_pred` is `-` when the arm holds no ",
                  "finite value in the columns that the method reads. The ",
                  "physical column `bias_jensen_truncgpd_brute` ",
                  "(`y_max = Inf`) is a different predictor, and the audit ",
                  "does not read it in its place.")))

## The marker string of each row, plus the marker ids the body uses.
#' @noRd
.lb_ar_marks <- function(tab) {
  n <- nrow(tab)
  if (!n) return(list(label = character(0), used = integer(0)))
  hit <- vapply(.LB_AR_FOOTNOTES, function(f) {
    v <- tryCatch(as.logical(f$test(tab)), error = function(e) rep(FALSE, n))
    v[is.na(v)] <- FALSE
    v
  }, logical(n))
  hit <- matrix(hit, nrow = n)
  label <- vapply(seq_len(n), function(i)
    paste0(sprintf("[%d]", which(hit[i, ])), collapse = ""), character(1))
  list(label = label, used = which(vapply(seq_len(ncol(hit)),
                                          function(j) any(hit[, j]),
                                          logical(1))))
}

# ── Small formatting helpers ───────────────────────────────────────────

## A column of the table, or an all-default vector when it is absent,
## so a table without that column still renders.
#' @noRd
.lb_ar_col <- function(tab, nm, default = NA_real_) {
  if (nm %in% names(tab)) tab[[nm]] else rep(default, nrow(tab))
}

#' @noRd
.lb_ar_pad <- function(x, w, right = FALSE) {
  x <- as.character(x)
  x[is.na(x)] <- .LB_AR_NA
  x <- substr(x, 1L, w)
  formatC(x, width = if (isTRUE(right)) w else -w)
}

## Vectorized over rows: every argument is one padded column.
#' @noRd
.lb_ar_line <- function(...)
  do.call(paste, c(list(""), list(...), list(""), list(sep = "|")))

## The alignment rule, at the same width as the column.
#' @noRd
.lb_ar_rule <- function(w) {
  nm <- names(w)
  lapply(seq_along(w), function(i)
    if (nm[[i]] %in% .LB_AR_NUMERIC) paste0(strrep("-", w[[i]] - 1L), ":")
    else strrep("-", w[[i]]))
}

#' @noRd
.lb_ar_header <- function(w) {
  nm <- names(w)
  cells <- lapply(seq_along(w), function(i)
    .lb_ar_pad(nm[[i]], w[[i]], right = nm[[i]] %in% .LB_AR_NUMERIC))
  c(do.call(.lb_ar_line, cells), do.call(.lb_ar_line, .lb_ar_rule(w)))
}

#' @noRd
.lb_ar_num <- function(x, w, digits = 2L) {
  v <- suppressWarnings(as.numeric(x))
  out <- vapply(v, function(u) {
    if (!is.finite(u)) return(.LB_AR_NA)
    s <- sprintf("%.*f", digits, u)
    ## A huge value must not widen the column; fall back to %g.
    if (nchar(s) > w) s <- sprintf("%.*g", max(2L, w - 5L), u)
    s
  }, character(1), USE.NAMES = FALSE)
  .lb_ar_pad(out, w, right = TRUE)
}

#' @noRd
.lb_ar_int <- function(x, w) {
  v <- suppressWarnings(as.integer(x))
  .lb_ar_pad(ifelse(is.na(v), .LB_AR_NA, as.character(v)), w, right = TRUE)
}

## A percentage with one decimal; `0` stays `0`.
#' @noRd
.lb_ar_pct <- function(x, w) {
  v <- suppressWarnings(as.numeric(x))
  out <- vapply(v, function(u) {
    if (!is.finite(u)) return(.LB_AR_NA)
    if (u == 0) return("0")
    sprintf("%.1f%%", u)
  }, character(1), USE.NAMES = FALSE)
  .lb_ar_pad(out, w, right = TRUE)
}

## `Y` for TRUE, blank for FALSE.
#' @noRd
.lb_ar_bool <- function(x, w) {
  v <- suppressWarnings(as.logical(x))
  .lb_ar_pad(ifelse(is.na(v), .LB_AR_NA, ifelse(v, "Y", "")), w)
}

## The last pass before the return: re-wrap a prose line that is longer
## than the cap. A table line (it starts with `|`) stays as it is: its
## width is fixed, and a wrap breaks the table. A table line that is too
## long must show in the tests.
#' @noRd
.lb_ar_fit_width <- function(lines) {
  unlist(lapply(lines, function(ln) {
    if (nchar(ln) <= .LB_AR_MAX_WIDTH || startsWith(ln, "|")) return(ln)
    strwrap(ln, width = .LB_AR_MAX_WIDTH - 2L, initial = "", prefix = "  ")
  }), use.names = FALSE)
}

## `table(diag_OK)` as one line.
#' @noRd
.lb_ar_tally <- function(x) {
  x <- as.character(x)
  x[is.na(x)] <- "N/A"
  if (!length(x)) return("(no rows)")
  t <- table(x)
  paste(sprintf("%s %d", names(t), as.integer(t)), collapse = " \u00b7 ")
}

## Registry order first, then anything else alphabetically. The order is
## registry data, not a list in this file.
#' @noRd
.lb_ar_cell_order <- function(cells) {
  cells <- unique(as.character(cells))
  known <- tryCatch(intersect(registry_ids(), cells),
                    error = function(e) character(0))
  c(known, sort(setdiff(cells, known)))
}

# ── The two per-cell tables ────────────────────────────────────────────

#' @noRd
.lb_ar_table_a <- function(sub) {
  w <- .LB_AR_W_A
  body <- .lb_ar_line(
    .lb_ar_int(.lb_ar_col(sub, "S"), w[["S"]]),
    .lb_ar_pad(sub$.mark_label, w[["method"]]),
    .lb_ar_int(.lb_ar_col(sub, "n_reps"), w[["reps"]]),
    .lb_ar_num(.lb_ar_col(sub, "tot_bias"), w[["bias"]]),
    .lb_ar_num(.lb_ar_col(sub, "tot_bias_pred"), w[["bias_pred"]]),
    .lb_ar_num(.lb_ar_col(sub, "tot_sd"), w[["sd"]]),
    .lb_ar_num(.lb_ar_col(sub, "tot_se"), w[["se"]], digits = 3L),
    .lb_ar_num(.lb_ar_col(sub, "tot_rmse"), w[["rmse"]]),
    .lb_ar_pad(.lb_ar_col(sub, "verdict", NA_character_), w[["verdict"]]))
  c(.lb_ar_header(w), body)
}

#' @noRd
.lb_ar_table_b <- function(sub) {
  w <- .LB_AR_W_B
  body <- .lb_ar_line(
    .lb_ar_int(.lb_ar_col(sub, "S"), w[["S"]]),
    .lb_ar_pad(sub$.mark_label, w[["method"]]),
    .lb_ar_num(.lb_ar_col(sub, "tot_mcse"), w[["mcse"]]),
    .lb_ar_num(.lb_ar_col(sub, "mcse_vs_sd"), w[["mcse/sd"]]),
    .lb_ar_bool(.lb_ar_col(sub, "mcse_high", NA), w[["mcse_high"]]),
    .lb_ar_num(.lb_ar_col(sub, "rmse_pred"), w[["rmse_pred"]]),
    .lb_ar_pct(.lb_ar_col(sub, "pct_flagged"), w[["%flag"]]),
    .lb_ar_pad(.lb_ar_col(sub, "diag_OK", NA_character_), w[["diag_OK"]]))
  c(.lb_ar_header(w), body)
}

## One `### <cell>` block: the reference header line, the annotations,
## then the two tables.
#' @noRd
.lb_ar_cell_block <- function(sub) {
  ref <- unique(as.character(.lb_ar_col(sub, "ref", NA_character_)))
  ref <- ref[!is.na(ref)]
  ref_label <- if (!length(ref)) .LB_AR_NA else paste(ref, collapse = " / ")

  rsd <- suppressWarnings(as.numeric(.lb_ar_col(sub, "ref_sd")))
  rsd <- rsd[is.finite(rsd)]
  ref_sd_label <- if (length(rsd)) sprintf(" (cross-rep sd=%.2f)", rsd[[1L]])
                  else ""

  folds <- unique(suppressWarnings(as.integer(.lb_ar_col(sub, "n_folds"))))
  folds <- folds[!is.na(folds)]
  folds_label <- if (!length(folds)) .LB_AR_NA
                 else if (length(folds) == 1L) as.character(folds)
                 else sprintf("%s (varies)", paste(folds, collapse = "/"))

  cls <- unique(as.character(.lb_ar_col(sub, "class", NA_character_)))
  cls <- cls[!is.na(cls)]

  head <- sprintf("Reference: `%s`%s \u00b7 folds: %s%s", ref_label, ref_sd_label,
                  folds_label,
                  if (length(cls)) sprintf(" \u00b7 class: %s", cls[[1L]]) else "")

  ann <- character(0)
  dang <- suppressWarnings(as.integer(
    .lb_ar_col(sub, "n_dangerous_brute_folds")))
  dang <- dang[!is.na(dang)]
  if (length(dang) && dang[[1L]] > 0L)
    ann <- c(ann, sprintf(paste0("- %d dangerous `brute` fold(s): ",
                                 "the records that the `brute` flag ",
                                 "rule fires on (largest arm)"),
                          dang[[1L]]))
  ho <- suppressWarnings(as.logical(.lb_ar_col(sub, "hostile_override", NA)))
  if (any(ho, na.rm = TRUE))
    ann <- c(ann, paste0("- the cell-level PSIS-hostility override raised ",
                         "`%flag` on at least one row"))

  sub <- sub[order(suppressWarnings(as.integer(.lb_ar_col(sub, "S"))),
                   as.character(sub$method)), , drop = FALSE]
  c(sprintf("### %s", sub$cell[[1L]]), "", head, "", ann,
    if (length(ann)) "" else NULL,
    .lb_ar_table_a(sub), "", .lb_ar_table_b(sub), "")
}

## One `## <title>` section: the tally, the intro, the notes, then one
## block per cell in registry order.
#' @noRd
.lb_ar_section <- function(tab, title, intro = NULL, notes = NULL) {
  out <- c("---", "", sprintf("## %s", title), "")
  if (!nrow(tab))
    return(c(out, "*(no row of the table has this fold kind)*", ""))
  out <- c(out,
           sprintf("- rows: %d \u00b7 cells: %d", nrow(tab),
                   length(unique(tab$cell))),
           sprintf("- `diag_OK` tally: %s",
                   .lb_ar_tally(.lb_ar_col(tab, "diag_OK", NA_character_))),
           "")
  if (length(intro)) out <- c(out, intro, "")
  if (length(notes)) out <- c(out, "Notes:", "", sprintf("- %s", notes), "")
  for (cell in .lb_ar_cell_order(tab$cell))
    out <- c(out, .lb_ar_cell_block(tab[tab$cell == cell, , drop = FALSE]))
  out
}

# ── The drift section ──────────────────────────────────────────────────

#' @noRd
.lb_ar_drift_section <- function(drift) {
  w1 <- .LB_AR_W_D1
  w2 <- .LB_AR_W_D2
  d <- drift[order(as.character(drift$cell)), , drop = FALSE]
  n_label <- sprintf("%s/%s",
                     .lb_ar_col(d, "n_S4000", NA_integer_),
                     .lb_ar_col(d, "n_S16000", NA_integer_))
  t1 <- c(.lb_ar_header(w1),
          .lb_ar_line(
            .lb_ar_pad(d$cell, w1[["cell"]]),
            .lb_ar_pad(.lb_ar_col(d, "ref", NA_character_), w1[["ref"]]),
            .lb_ar_pad(n_label, w1[["n_lo/n_hi"]], right = TRUE),
            .lb_ar_num(.lb_ar_col(d, "sd_S4000"), w1[["sd_lo"]], digits = 3L),
            .lb_ar_num(.lb_ar_col(d, "sd_S16000"), w1[["sd_hi"]], digits = 3L),
            .lb_ar_num(.lb_ar_col(d, "ratio"), w1[["ratio"]])))
  t2 <- c(.lb_ar_header(w2),
          .lb_ar_line(
            .lb_ar_pad(d$cell, w2[["cell"]]),
            .lb_ar_num(.lb_ar_col(d, "delta_ref_value"), w2[["delta"]]),
            .lb_ar_num(.lb_ar_col(d, "se_delta"), w2[["se_delta"]],
                       digits = 3L),
            .lb_ar_num(.lb_ar_col(d, "z"), w2[["z"]], digits = 1L),
            .lb_ar_num(.lb_ar_col(d, "ratio_trim"), w2[["ratio_trim"]]),
            .lb_ar_pad(.lb_ar_col(d, "verdict", NA_character_),
                       w2[["verdict"]])))
  c("---", "", "## Reference drift", "",
    sprintf("- rows: %d", nrow(d)), "",
    "Does the cross-rep SD of the cell-total reference shrink by the",
    "`sqrt(S)` factor? `lo` is the method arm, `hi` the reference arm. A",
    "`ratio` near 1 together with a significant shift is the finite-S bias",
    "signature. A `ratio` near 2 with a shift is a different finding.",
    "", "The same arm is used on both S arms, because a rescued arm's SD is",
    "not comparable with an unrescued one's.", "",
    "This table is split the same way as the per-cell tables, with the",
    "shared key `cell`.", "",
    t1, "", t2, "")
}

# ── The section of the cells without a reference ───────────────────────

## One `### <cell>` block of [audit_table_noref()] rows.
#' @noRd
.lb_ar_noref_block <- function(sub) {
  sub <- sub[order(suppressWarnings(as.integer(.lb_ar_col(sub, "S"))),
                   as.character(sub$method)), , drop = FALSE]
  folds <- unique(suppressWarnings(as.integer(.lb_ar_col(sub, "n_folds"))))
  folds <- folds[!is.na(folds)]
  base <- unique(as.character(.lb_ar_col(sub, "base", NA_character_)))
  base <- base[!is.na(base)]
  head <- sprintf("Base method of `diff`: `%s` \u00b7 folds: %s \u00b7 class: %s",
                  if (length(base)) base[[1L]] else .LB_AR_NA,
                  if (length(folds)) paste(folds, collapse = "/") else .LB_AR_NA,
                  as.character(sub$class[[1L]]))
  dang <- suppressWarnings(as.integer(.lb_ar_col(sub, "n_dangerous_brute_folds")))
  dang <- dang[!is.na(dang)]
  ann <- if (length(dang) && dang[[1L]] > 0L)
    sprintf(paste0("- %d dangerous `brute` fold(s): the records that the ",
                   "`brute` flag rule fires on (largest arm)"), dang[[1L]])
  else character(0)
  dref <- unique(as.character(.lb_ar_col(sub, "declared_ref", NA_character_)))
  dref <- dref[!is.na(dref)]
  if (length(dref))
    ann <- c(sprintf(paste0("- the cell declares the reference `%s`, but its value ",
                            "is missing or unusable in this results tree"), dref[[1L]]),
             ann)
  wa <- .LB_AR_W_NA
  ta <- c(.lb_ar_header(wa), .lb_ar_line(
    .lb_ar_int(.lb_ar_col(sub, "S"), wa[["S"]]),
    .lb_ar_pad(sub$method, wa[["method"]]),
    .lb_ar_int(.lb_ar_col(sub, "n_reps"), wa[["reps"]]),
    .lb_ar_num(.lb_ar_col(sub, "elpd"), wa[["elpd"]]),
    .lb_ar_num(.lb_ar_col(sub, "elpd_se"), wa[["se"]], digits = 3L),
    .lb_ar_num(.lb_ar_col(sub, "tot_sd"), wa[["sd"]]),
    .lb_ar_num(.lb_ar_col(sub, "diff"), wa[["diff"]]),
    .lb_ar_num(.lb_ar_col(sub, "diff_se"), wa[["diff_se"]], digits = 3L)))
  wb <- .LB_AR_W_NB
  tb <- c(.lb_ar_header(wb), .lb_ar_line(
    .lb_ar_int(.lb_ar_col(sub, "S"), wb[["S"]]),
    .lb_ar_pad(sub$method, wb[["method"]]),
    .lb_ar_num(.lb_ar_col(sub, "tot_mcse"), wb[["mcse"]]),
    .lb_ar_num(.lb_ar_col(sub, "mcse_vs_sd"), wb[["mcse/sd"]]),
    .lb_ar_bool(.lb_ar_col(sub, "mcse_high", NA), wb[["mcse_high"]]),
    .lb_ar_num(.lb_ar_col(sub, "tot_bias_pred"), wb[["bias_pred"]]),
    .lb_ar_num(.lb_ar_col(sub, "rmse_pred"), wb[["rmse_pred"]]),
    .lb_ar_pct(.lb_ar_col(sub, "pct_flagged"), wb[["%flag"]]),
    .lb_ar_num(.lb_ar_col(sub, "sd_vs_psis"), wb[["sd_vs_psis"]])))
  c(sprintf("### %s", sub$cell[[1L]]), "", head, "", ann,
    if (length(ann)) "" else NULL, ta, "", tb, "")
}

#' @noRd
.lb_ar_noref_section <- function(noref) {
  out <- c("---", "", "## Audit without a reference", "",
           sprintf("- rows: %d \u00b7 cells: %d", nrow(noref), length(unique(noref$cell))),
           "",
           "These cells declare no reference (`reference = NULL`), or their",
           "reference value is missing or unusable (the block says so), so the",
           "report gives no realized bias, RMSE, verdict or `diag_OK`. `elpd` is",
           "the mean over the runs of the cell-total elpd, `se` its standard error",
           "and `sd` the cross-run SD. `diff` is `elpd` minus the `elpd` of the",
           "base method, the method of the cell that is expected to be most",
           "accurate (the CV bridges first, then brute force, balanced MixIS and",
           "the PSIS family). `diff_se` is paired over the runs when both methods",
           "come from the same fits. A `diff` that is large against `diff_se`",
           "shows that at least one of the two methods is biased; without a",
           "reference it does not show which. `bias_pred` and `rmse_pred` are the",
           "method's own predictions.",
           "")
  for (cell in .lb_ar_cell_order(noref$cell))
    out <- c(out, .lb_ar_noref_block(noref[noref$cell == cell, , drop = FALSE]))
  out
}

# ── Static sections ────────────────────────────────────────────────────

#' @noRd
.lb_ar_header_section <- function(tab, title, prov) {
  out <- c(sprintf("# %s", title), "",
           sprintf("- report generated: %s",
                   format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")))
  if (is.list(prov)) {
    out <- c(out,
             sprintf("- results tree: `%s`",
                     as.character(prov$root %||% NA_character_)),
             sprintf("- table built at: %s",
                     format(prov$built_at %||% NA)),
             sprintf("- loobench version: %s",
                     as.character(prov$package %||% NA_character_)),
             sprintf("- method S: %s \u00b7 reference S: %s",
                     as.character(prov$S %||% NA_integer_),
                     as.character(prov$ref_S %||% NA_integer_)),
             sprintf("- methods requested: %s",
                     paste(as.character(prov$methods %||% "all present"),
                           collapse = ", ")))
  } else {
    out <- c(out, paste0("- provenance: NOT RECORDED. The table carries no ",
                         "`provenance` attribute, so the tree it was built",
                         " from is unknown."))
  }
  c(out,
    sprintf("- rows: %d \u00b7 cells: %d \u00b7 methods: %d", nrow(tab),
            length(unique(tab$cell)), length(unique(tab$method))),
    sprintf("- `diag_OK` tally: %s",
            .lb_ar_tally(.lb_ar_col(tab, "diag_OK", NA_character_))),
    "")
}

#' @noRd
.lb_ar_convention_section <- function() {
  ## The thresholds of the bridge trust rule come from the method
  ## config, so the text and the rule cannot disagree.
  cfg <- METHOD_REGISTRY$cvbridge$config
  c("## Reference convention", "",
    "The reference of each cell is registry DATA (`spec$reference`), never",
    "a cell name in the code. Every reference runs at S = 16000; the `ref`",
    "column tags the arm that was read, so a same-S fallback is visible.",
    "",
    "- `cvbridge_mm` is the default: `elpd_cvbridge` where the bridge trust",
    "  rule accepts the fold, else `elpd_cvbridge_mmall`. The rule is",
    sprintf("  `!is.finite(elpd_cvbridge) | mcse_cvbridge >= %g | gap_cvbridge > %g`.",
            cfg$mcse_gate, cfg$gap_wide),
    "- `roaches` uses `psis_marg`: the conditional bridge has a known",
    "  `log_lik` offset on that cell.",
    "- `roaches_p` and `phase3` use the plain `cvbridge` arm, with no",
    "  rescue.",
    "- `phase2a` uses `cvbridge_mmall` on every fold.",
    "- `pupil_group` uses `mlbridge_marg`; `pupil_sigma_group` uses",
    "  `cvbridge_marg`, whose MM rescue is off by construction.",
    "- `elpd_between_mm_diag` and `elpd_between_mm_cov` are dropped. The",
    "  `tier_*` and `khat_*` suspect predicate is dropped too.",
    "- A method that IS the cell's reference, or a component of a",
    "  composite reference, carries no method row on that cell.",
    "- The three `verbagg_m*` cells declare no reference, so they carry no",
    "  row at all.",
    "")
}

#' @noRd
.lb_ar_columns_section <- function() {
  c("## Column meanings", "",
    "The 18 columns on one markdown row would be 123 characters. The",
    "cap is 100 characters, so each cell has TWO tables with the",
    "shared key `(S, method)`: accuracy first, then the diagnostic",
    "columns. `-` means the value is absent by design or not computable.",
    "",
    "| column | meaning |",
    "|---|---|",
    "| `S` | method draw count; the reference arm is tagged in `ref` |",
    "| `method` | `METHOD_REGISTRY` id, with any footnote marker |",
    "| `reps` | reps that produced a finite cell-total error |",
    "| `bias` | `mean_r(sum_f (elpd_method - elpd_ref_bar))`, in nats |",
    "| `bias_pred` | the method's own predicted total bias, in nats |",
    "| `sd` | cross-rep SD of the cell-total error |",
    "| `se` | `sd / sqrt(reps)` |",
    "| `rmse` | `sqrt(mean_r(err^2))`, realised |",
    "| `verdict` | the rules below, applied to `abs(bias)` |",
    "| `mcse` | cell-total MCSE of one rep, averaged over reps |",
    "| `mcse/sd` | 1 means the per-rep MCSE matches the cross-rep SD |",
    "| `mcse_high` | `Y` when `mcse > 1` nat; a self-certification flag |",
    "| `rmse_pred` | `sqrt(bias_pred^2 + mcse^2)`, the trust-gate value |",
    "| `%flag` | share of records where the primary diagnostic fires |",
    "| `diag_OK` | the rubric below |",
    "",
    "The reference is the per-fold MEAN OVER REPS, never the same-rep",
    "value. Method and reference use independent MCMC seeds, so pairing",
    "would only add the reference's own noise to `sd`, `se` and `rmse`.",
    "")
}

#' @noRd
.lb_ar_verdict_section <- function() {
  c("## Verdict rules", "",
    "| `abs(bias)` in nats | verdict | modifier |",
    "|---|---|---|",
    "| `< 1` | `OK` | downgraded to `high-sd` when `sd > 1` |",
    "| `1` to `< 2` | `borderline` | \u2014 |",
    "| `>= 2` | `BAD` | \u2014 |",
    "",
    "## `diag_OK` interpretation", "",
    "| code | meaning |",
    "|---|---|",
    "| `YES` | correct silence, or a flag on a method with real error |",
    "| `TP` | justified variance warning: flag, small bias, `sd > 1` |",
    "| `FP` | over-cautious: flag, small bias, small `sd`, own `mcse > 1` |",
    "| `high-sd-noflag` | no flag, small bias, but `sd > 1` |",
    "| `NO` | silent failure: no flag and `abs(bias) >= 2`. The bad case. |",
    "| `N/A` | the method has no per-fold diagnostic, or `bias` is `NA` |",
    "",
    "One `diag_OK` rule for every cell class.",
    "")
}

## The text of one footnote. A `text` field that is a function of the
## table builds the text from the marked rows, so a count can be in it.
#' @noRd
.lb_ar_footnote_text <- function(i, tab) {
  tx <- .LB_AR_FOOTNOTES[[i]]$text
  if (is.function(tx))
    tx <- tryCatch(tx(tab), error = function(e) NA_character_)
  as.character(tx)[[1L]]
}

#' @noRd
.lb_ar_footnote_section <- function(used, tab) {
  if (!length(used)) return(character(0))
  c("---", "", "## Footnotes", "",
    "Each marker in a method cell points to a remark on the scoring",
    "rule of that row. Only the markers that this report uses are",
    "listed.", "",
    vapply(used, function(i)
      sprintf("- [%d] %s", i, .lb_ar_footnote_text(i, tab)), character(1)),
    "")
}

# ── The public renderer ────────────────────────────────────────────────

#' Render the unified audit table as a markdown report
#'
#' Renders the one table that [audit_table()] returns (AUDIT.md). The
#' function is pure: it reads `tbl` and returns lines, and it writes no
#' file. `exec/build_audit.R` writes the result.
#'
#' # Sections
#'
#' 1. header, with the `provenance` attribute of `tbl`;
#' 2. reference convention;
#' 3. column meanings;
#' 4. verdict rules and `diag_OK` interpretation;
#' 5. LOO audit, one subsection per cell;
#' 6. LOGO-CV audit, one subsection per cell;
#' 7. reference drift, only when `drift` is given;
#' 8. footnotes, only the markers the body uses.
#'
#' # Line width
#'
#' Every table line is at most 100 characters. The 18 columns on one row
#' would be 123, so each cell block is two tables with the shared key
#' `(S, method)`. The widths are fixed, so a long method id or verdict
#' cannot widen a line.
#'
#' # Footnote markers
#'
#' A marker such as `[1]` after a method id points to a remark on the
#' scoring rule: the `mixis_bal` flag rule, the `brute` flag
#' columns, the two-term `mlbridge_marg` predicate, a row whose `mcse`
#' is the per-fold RSS, a row whose MCSE left out a fold, a row whose
#' `bias_pred` is a sum over part of the folds, and a `brute` row with
#' no `bias_pred`. The definitions are printed once, at the end.
#'
#' @param tbl An audit table from [audit_table()]. Needs `cell` and
#'   `method`; every other column is padded when absent.
#' @param drift Optional drift table from [reference_drift()]. `NULL`
#'   omits the drift section.
#' @param title Report title; `NULL` uses the default.
#' @param noref Optional table from [audit_table_noref()]: the cells
#'   without a reference, in a section of their own. With `noref` and an
#'   empty `tbl`, the report has only that section.
#' @return A character vector of markdown lines.
#' @export
#' @examples
#' tbl <- data.frame(cell = "sleep", class = "brms", fold_kind = "loo",
#'                   S = 4000L, method = "psis", ref = "cvbridge_mm@S16000",
#'                   n_reps = 100L, n_folds = 144L, tot_bias = 1.22,
#'                   tot_sd = 0.51, tot_mcse = 0.5, mcse_source = "ij",
#'                   pct_flagged = 2.2, verdict = "borderline",
#'                   diag_OK = "YES", stringsAsFactors = FALSE)
#' cat(audit_report_md(tbl), sep = "\n")
audit_report_md <- function(tbl, drift = NULL, title = NULL, noref = NULL) {
  has_noref <- is.data.frame(noref) && nrow(noref) > 0L
  ## Only cells without a reference: the header and their section.
  if (has_noref && (!is.data.frame(tbl) || !nrow(tbl))) {
    title <- title %||% "Method audit report (cells without a reference)"
    head <- .lb_ar_header_section(noref, title, attr(noref, "provenance"))
    head <- head[!startsWith(head, "- `diag_OK` tally")]
    return(.lb_ar_fit_width(c(head, .lb_ar_noref_section(noref))))
  }
  if (!is.data.frame(tbl) || !nrow(tbl))
    stop("audit_report_md(): `tbl` must be a non-empty data.frame")
  miss <- setdiff(c("cell", "method"), names(tbl))
  if (length(miss))
    stop(sprintf("audit_report_md(): `tbl` lacks column(s): %s",
                 paste(miss, collapse = ", ")))
  if (!is.null(drift) && (!is.data.frame(drift) || !nrow(drift)))
    stop("audit_report_md(): `drift` must be NULL or a non-empty data.frame")

  title <- title %||% "Method audit report (LOO + LOGO)"
  prov <- attr(tbl, "provenance")
  mk <- .lb_ar_marks(tbl)
  tbl$.mark_label <- paste0(as.character(tbl$method), mk$label)

  fk <- as.character(.lb_ar_col(tbl, "fold_kind", NA_character_))
  loo <- tbl[!is.na(fk) & fk == "loo", , drop = FALSE]
  logo <- tbl[!is.na(fk) & fk == "logo", , drop = FALSE]
  rest <- tbl[is.na(fk) | !(fk %in% c("loo", "logo")), , drop = FALSE]

  out <- c(.lb_ar_header_section(tbl, title, prov),
           .lb_ar_convention_section(),
           .lb_ar_columns_section(),
           .lb_ar_verdict_section(),
           .lb_ar_section(
             loo, "LOO audit",
             intro = c("Every cell whose `fold_kind` is `loo`: the brms cells,",
                       "the Stan cells and the posteriordb cells. One rule set",
                       "for all of them."),
             notes = c(paste0("`kfold10` is not in the registry, so the ",
                              "classical K-fold bias is not reported here."),
                       paste0("A method with fewer than two usable reps is ",
                              "skipped, and the skip is logged by ",
                              "`audit_table()`."))),
           .lb_ar_section(
             logo, "LOGO-CV audit",
             intro = c("Every cell whose `fold_kind` is `logo`. The split is",
                       "derived from the registry, not from a second input",
                       "file."),
             notes = c(paste0("`cvbridge` and `cvbridge_mmall` are scored ",
                              "against a reference that mixes them per fold, ",
                              "so their bias is partly tautological."),
                       paste0("On the two pupil cells the conditional CV bridge ",
                              "is cross-density disjoint, which is why ",
                              "the reference is an integrated arm."))))
  if (nrow(rest))
    out <- c(out, .lb_ar_section(
      rest, "Other fold kinds",
      intro = "Rows whose `fold_kind` is neither `loo` nor `logo`."))
  if (has_noref) out <- c(out, .lb_ar_noref_section(noref))
  if (!is.null(drift)) out <- c(out, .lb_ar_drift_section(drift))
  .lb_ar_fit_width(c(out, .lb_ar_footnote_section(mk$used, tbl)))
}
