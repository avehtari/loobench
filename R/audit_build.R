## audit_build.R --- build the audit table, the report and the drift table.
##
## `build_audit()` is the R interface; `exec/build_audit.R` parses its
## flags and calls `.lb_build_audit()`. Every rule is in `R/audit.R`
## and `R/audit_report.R`; this file builds, writes and reports.

## The first non-empty, non-NA value.
`%or%` <- function(a, b)
  if (is.null(a) || length(a) == 0L || is.na(a[[1L]])) b else a

## The default cell set: every registry cell that declares a reference.
## A cell with `reference = NULL` has no reference value to score
## against, so the default set does not request it. Otherwise the exit
## status is always 2.
#' @noRd
.lb_audit_default_cells <- function() {
  Filter(function(id)
    !is.null(tryCatch(resolve_model(id)$reference, error = function(e) NULL)),
    registry_ids())
}

## The provenance stamp as log lines. The build prints the stamp, and the
## written table also carries it.
#' @noRd
.lb_audit_provenance_lines <- function(prov) {
  if (!is.list(prov))
    return("provenance: NOT RECORDED on the table")
  c(sprintf("provenance: root = %s", as.character(prov$root %or% "?")),
    sprintf("provenance: built_at = %s", format(prov$built_at %or% NA)),
    sprintf("provenance: package = %s", as.character(prov$package %or% "?")),
    sprintf("provenance: S = %s, ref_S = %s",
            as.character(prov$S %or% NA), as.character(prov$ref_S %or% NA)),
    sprintf("provenance: methods = %s",
            paste(as.character(prov$methods %or% "all present"),
                  collapse = ",")),
    ## The user methods, with the digest of each estimator, so that the
    ## build log names the definition that the audit scores.
    if (length(prov$user_methods))
      sprintf("provenance: user methods = %s (file %s)",
              paste(sprintf("%s@%s", names(prov$user_methods_md5),
                            substr(prov$user_methods_md5, 1L, 8L)),
                    collapse = ","),
              as.character(prov$methods_file %or% "none")))
}

## One line per requested cell. Short cells only, so the line stays
## inside 100 characters (the width of a typical editor frame).
#' @noRd
.lb_audit_cell_line <- function(cell, sub) {
  if (is.null(sub) || !nrow(sub))
    return(sprintf("%-20.20s   skipped, no row", cell))
  ab <- abs(suppressWarnings(as.numeric(sub$tot_bias)))
  ab <- ab[is.finite(ab)]
  worst <- if (length(ab)) max(ab) else NA_real_
  bad <- sum(!is.na(sub$diag_OK) & sub$diag_OK == "NO")
  ## `NO` is the count of silent failures: no flag and `abs(bias) >= 2`.
  sprintf("%-20.20s %3d methods  ref %-22.22s  max|bias| %6s  NO %d",
          cell, nrow(sub), as.character(sub$ref[[1L]]),
          if (is.finite(worst)) sprintf("%.2f", worst) else "-", bad)
}

## The line of a cell without a reference: the base method of `diff`
## and the largest `abs(diff) / diff_se`.
#' @noRd
.lb_audit_noref_line <- function(cell, sub) {
  if (is.null(sub) || !nrow(sub))
    return(sprintf("%-20.20s   skipped, no row", cell))
  z <- abs(suppressWarnings(as.numeric(sub$diff) / as.numeric(sub$diff_se)))
  z <- z[is.finite(z)]
  dref <- as.character(sub$declared_ref[[1L]])
  sprintf("%-20.20s %3d methods  %s; base %-14.14s  max|diff/se| %6s",
          cell, nrow(sub), if (is.na(dref)) "no reference" else "ref missing",
          as.character(sub$base[[1L]]),
          if (length(z)) sprintf("%.1f", max(z)) else "-")
}

## `writeLines()` follows a symlink, so the symlink guard of
## `safe_saveRDS()` is applied by hand: unlink a symlink at the
## destination and refuse if it is still a symlink.
#' @noRd
.lb_write_lines_safe <- function(lines, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  link <- suppressWarnings(Sys.readlink(path))
  if (!is.na(link) && nzchar(link)) unlink(path)
  link2 <- suppressWarnings(Sys.readlink(path))
  if (!is.na(link2) && nzchar(link2))
    stop(sprintf("build_audit.R: %s is still a symlink after unlink", path))
  writeLines(lines, path)
  path
}

## ── The steps of a build ───────────────────────────────────────────────

## One table per method S, bound into one table; the provenance of the
## first is kept with `S` set to the full vector.
#' @noRd
.lb_au_bind_S <- function(parts, S) {
  parts <- Filter(Negate(is.null), parts)
  if (!length(parts)) return(NULL)
  prov <- attr(parts[[1L]], "provenance")
  out <- do.call(rbind, parts)
  rownames(out) <- NULL
  if (is.list(prov)) prov$S <- S
  attr(out, "provenance") <- prov
  out
}

## The two audit tables of a build, each over every method S: the cells
## with a reference ([audit_table()]) and the cells without one
## ([audit_table_noref()]).
##
## A cell that declares a reference but has no usable reference value is
## reported without a reference and stays in `ref_missing`, because its
## audit against the reference is not done.
#' @noRd
.lb_au_build_tables <- function(root, ref_cells, noref_cells, methods, S,
                                ref_S, arm_priority, log) {
  tab <- if (length(ref_cells)) .lb_au_bind_S(lapply(S, function(s)
    audit_table(root = root, cells = ref_cells, methods = methods, S = s,
                ref_S = ref_S, arm_priority = arm_priority)), S)
  if (!is.null(tab) && !nrow(tab)) tab <- NULL
  noref_tab <- if (length(noref_cells)) .lb_au_bind_S(lapply(S, function(s)
    audit_table_noref(root = root, cells = noref_cells, methods = methods,
                      S = s, arm_priority = arm_priority)), S)
  ref_missing <- character(0)
  no_row <- setdiff(ref_cells, as.character(tab$cell))
  if (length(no_row))
    ref_missing <- Filter(function(c)
      isFALSE(.lb_reference_usable(root, c, S[[1L]], ref_S)), no_row)
  if (length(ref_missing)) {
    log("build_audit.R: reference missing or unusable, reported without a reference: %s",
        paste(ref_missing, collapse = ", "))
    fb <- .lb_au_bind_S(lapply(S, function(s)
      audit_table_noref(root = root, cells = ref_missing, methods = methods,
                        S = s, arm_priority = arm_priority)), S)
    if (!is.null(fb)) {
      prov <- attr(noref_tab %||% fb, "provenance")
      noref_tab <- rbind(noref_tab, fb)
      rownames(noref_tab) <- NULL
      attr(noref_tab, "provenance") <- prov
    }
  }
  list(tab = tab, noref = noref_tab, ref_missing = ref_missing)
}

## One progress line per requested cell: the line of the audit against
## a reference, or the line of the audit without one for a cell that has
## no reference or no reference value.
#' @noRd
.lb_au_build_cell_lines <- function(cells, noref_cells, ref_missing, tab,
                                    noref_tab, log) {
  for (c in cells)
    log("%s", if (c %in% c(noref_cells, ref_missing))
                .lb_audit_noref_line(c, noref_tab[noref_tab$cell == c, ,
                                                  drop = FALSE])
              else .lb_audit_cell_line(c, tab[tab$cell == c, , drop = FALSE]))
  invisible(NULL)
}

## The reference drift table of the cells with a reference, or NULL.
#' @noRd
.lb_au_build_drift <- function(root, ref_cells, S, ref_S, drift) {
  if (!isTRUE(drift) || !length(ref_cells)) return(NULL)
  tab <- reference_drift(root = root, cells = ref_cells, S_low = S[[1L]],
                         S_high = ref_S)
  if (!is.null(tab) && nrow(tab)) return(tab)
  lb_log("build_audit.R: no cell produced a drift row; the drift table is skipped")
  NULL
}

## Write the tables and the report under `dest`. Every `.rds` goes
## through `safe_saveRDS()`, which refuses to follow a symlink and
## refuses to write inside a protected tree.
#' @noRd
.lb_au_build_write <- function(tab, noref_tab, drift_tab, lines, dest, md) {
  rds <- NA_character_
  if (!is.null(tab))
    rds <- safe_saveRDS(tab, file.path(dest, "audit_table.rds"))
  noref_rds <- NA_character_
  if (!is.null(noref_tab))
    noref_rds <- safe_saveRDS(noref_tab,
                              file.path(dest, "audit_noref_table.rds"))
  md_path <- .lb_write_lines_safe(lines, md)
  drift_rds <- NA_character_
  if (!is.null(drift_tab))
    drift_rds <- safe_saveRDS(drift_tab,
                              file.path(dest, "reference_drift_table.rds"))
  list(rds = rds, noref_rds = noref_rds, drift_rds = drift_rds, md = md_path)
}

## The closing log block: the provenance stamp, one line per file
## written, and the counts. These lines are not quiet: a build always
## states what it wrote.
#' @noRd
.lb_au_build_log <- function(tab, noref_tab, drift_tab, paths, lines, cells,
                             scored, skipped) {
  prov <- attr(tab %||% noref_tab, "provenance")
  for (ln in .lb_audit_provenance_lines(prov)) lb_log("%s", ln)
  if (!is.na(paths$rds))
    lb_log("wrote %s (%d row(s), %d column(s), provenance kept: %s)",
           paths$rds, nrow(tab), ncol(tab),
           if (is.list(attr(readRDS(paths$rds), "provenance"))) "yes" else "NO")
  if (!is.na(paths$noref_rds))
    lb_log("wrote %s (%d row(s), cells without a reference)", paths$noref_rds,
           nrow(noref_tab))
  lb_log("wrote %s (%d line(s))", paths$md, length(lines))
  if (!is.na(paths$drift_rds))
    lb_log("wrote %s (%d row(s))", paths$drift_rds, nrow(drift_tab))
  n_rows <- (if (is.null(tab)) 0L else nrow(tab)) +
    (if (is.null(noref_tab)) 0L else nrow(noref_tab))
  lb_log("cells scored %d/%d, skipped %d, rows %d, methods %d",
         length(scored), length(cells), length(skipped), n_rows,
         length(unique(c(as.character(tab$method),
                         as.character(noref_tab$method)))))
  if (length(skipped))
    lb_log("skipped: %s", paste(skipped, collapse = ", "))
  invisible(NULL)
}

## ── Entry point ────────────────────────────────────────────────────────

#' @noRd
.lb_build_audit <- function(root = lb_config()$refs_root,
                   out = NULL,
                   cells = NULL,
                   methods = NULL,
                   S = 4000L,
                   ref_S = 16000L,
                   drift = FALSE,
                   md = NULL,
                   dry_run = FALSE,
                   quiet = FALSE,
                   arm_priority = NULL) {
  out <- out %or% root
  ## `--arm-priority pred` puts the named tags before the default order
  ## (for a validation audit of the 20-rep `pred` arms).
  arm_priority <- unique(c(arm_priority, LB_ARM_PRIORITY))
  cells <- cells %or% .lb_audit_default_cells()
  md <- md %or% file.path(out, "audit_report.md")
  if (!length(cells))
    stop("build_audit.R: no cell requested and the registry declares none")

  ## A dry run redirects every write into a scratch tree. It takes the
  ## same code path as the real run.
  dest <- out
  md_dest <- md
  if (isTRUE(dry_run)) {
    dest <- file.path(tempfile("lb-audit-dry-"), "out")
    md_dest <- file.path(dest, basename(md))
  }

  log <- function(fmt, ...) if (!isTRUE(quiet)) lb_log(fmt, ...)
  log("build_audit.R: root = %s", root)
  log("build_audit.R: out = %s%s", out,
      if (isTRUE(dry_run)) " (DRY RUN; writes go to a temporary tree)" else "")
  S <- as.integer(S)
  log("build_audit.R: %d cell(s) requested at S = %s, reference S = %d",
      length(cells), paste(S, collapse = ","), as.integer(ref_S))

  ## A requested cell that declares no reference goes to the audit
  ## without a reference ([audit_table_noref()]). An id that does not
  ## resolve stays with the cells with a reference, so `audit_table()`
  ## reports its usual error.
  no_ref <- vapply(cells, function(c) {
    s <- tryCatch(resolve_model(c), error = function(e) NULL)
    !is.null(s) && is.null(s$reference)
  }, logical(1))
  ref_cells <- cells[!no_ref]
  noref_cells <- cells[no_ref]
  if (length(noref_cells))
    log("build_audit.R: %d cell(s) without a reference: %s", length(noref_cells),
        paste(noref_cells, collapse = ", "))

  ## A cell whose reference value is missing or unusable goes to
  ## `ref_missing`, and stays in `skipped` (status 2).
  built <- .lb_au_build_tables(root, ref_cells, noref_cells, methods, S,
                               ref_S, arm_priority, log)
  tab <- built$tab
  noref_tab <- built$noref
  ref_missing <- built$ref_missing
  if (is.null(tab) && is.null(noref_tab)) {
    lb_log("build_audit.R: the audit table is EMPTY; nothing was written")
    return(invisible(list(status = 1L, table = NULL, noref = NULL, drift = NULL,
                          markdown = character(0), out_rds = NA_character_,
                          noref_rds = NA_character_,
                          drift_rds = NA_character_, md = NA_character_,
                          cells = cells, scored = character(0),
                          skipped = cells, dry_run = isTRUE(dry_run))))
  }

  scored <- setdiff(intersect(cells, unique(c(as.character(tab$cell),
                                               as.character(noref_tab$cell)))),
                    ref_missing)
  skipped <- setdiff(cells, scored)
  .lb_au_build_cell_lines(cells, noref_cells, ref_missing, tab, noref_tab, log)

  drift_tab <- .lb_au_build_drift(root, ref_cells, S, ref_S, drift)

  lines <- audit_report_md(tab, drift = drift_tab, noref = noref_tab)

  paths <- .lb_au_build_write(tab, noref_tab, drift_tab, lines, dest, md_dest)
  .lb_au_build_log(tab, noref_tab, drift_tab, paths, lines, cells, scored,
                   skipped)

  status <- if (length(skipped)) 2L else 0L
  invisible(list(status = status, table = tab, noref = noref_tab,
                 drift = drift_tab, markdown = lines, out_rds = paths$rds,
                 noref_rds = paths$noref_rds, drift_rds = paths$drift_rds,
                 md = paths$md, cells = cells, scored = scored,
                 skipped = skipped, ref_missing = ref_missing,
                 dry_run = isTRUE(dry_run)))
}

#' Build the audit of finished sweeps
#'
#' Scores every requested cell against its reference: one row per
#' (cell, method) at each method draw count `S`, with the bias, the
#' spread, the MCSE, the flag rate, the verdict and `diag_OK`
#' (`AUDIT.md`). Writes `audit_table.rds` and `audit_report.md` under
#' `out`, and with `drift = TRUE` also `reference_drift_table.rds`.
#'
#' A requested cell that declares no reference (`reference = NULL`)
#' gets the audit without a reference ([audit_table_noref()]): elpd,
#' MCSE, diagnostics and the differences between methods, no bias. Its
#' rows are in `noref` and `audit_noref_table.rds`, and in their own
#' section of the report.
#'
#' @param cells `NULL` (every built-in cell that declares a reference),
#'   or built-in ids, [model_entry()] objects, or a list of them (for
#'   example the result of [read_cells()]).
#' @param root Results root of the sweeps.
#' @param out Output directory; default `root`.
#' @param methods `NULL` (every method on disk), method ids,
#'   [method_entry()] objects, or a list of ids and entries (for example
#'   the result of [read_methods()]). The call registers an entry, so
#'   the audit scores that method with the built-in ones, under its own
#'   `flag` rule (AUDIT.md §3.2). Ids restrict the scored set; entries
#'   alone do not. The audit skips a user method whose columns are on
#'   disk when this argument does not give its entry. The provenance of
#'   the table records the ids, the md5 of each `estimate` function and
#'   the methods file.
#' @param S Method draw count(s); several give one table.
#' @param ref_S Reference draw count.
#' @param drift Also build the reference drift table.
#' @param md Report path; default `<out>/audit_report.md`.
#' @param arm_priority Tags preferred before the default arm order when
#'   several arms carry a method.
#' @param dry_run Build and render, but write into a temporary
#'   directory.
#' @param quiet No progress lines.
#' @return An object of class `lb_audit_result`: `status` (0 every cell
#'   scored, 2 some cell skipped, 1 empty table), `table` (the audit
#'   table), `noref` (the table of the cells without a reference, or
#'   `NULL`), `drift`, `markdown` (the report lines), the paths written,
#'   `scored` and `skipped`. [as.data.frame()] gives the table.
#' @export
build_audit <- function(cells = NULL, root = lb_config()$refs_root, out = NULL,
                        methods = NULL, S = 4000L, ref_S = 16000L, drift = FALSE,
                        md = NULL, arm_priority = NULL, dry_run = FALSE,
                        quiet = FALSE) {
  ids <- NULL
  if (!is.null(cells)) {
    ca <- .lb_cells_arg(cells, "build_audit()")
    old <- .lb_push_cells(ca$entries)
    on.exit(.lb_pop_cells(old), add = TRUE)
    ids <- ca$ids
  }
  ## Register the user methods for the whole build, so every table of
  ## every S uses the same method set.
  ma <- .lb_audit_methods_arg(methods, "build_audit()")
  on.exit(.lb_pop_methods(ma$old), add = TRUE)
  res <- .lb_build_audit(root = root, out = out, cells = ids, methods = ma$ids,
                         S = S, ref_S = ref_S, drift = drift, md = md,
                         dry_run = dry_run, quiet = quiet,
                         arm_priority = arm_priority)
  structure(res, class = "lb_audit_result")
}

#' @export
as.data.frame.lb_audit_result <- function(x, ...)
  x$table %||% data.frame()

#' @export
summary.lb_audit_result <- function(object, ...) {
  data.frame(cell = c(object$scored, object$skipped),
             scored = c(rep(TRUE, length(object$scored)),
                        rep(FALSE, length(object$skipped))),
             stringsAsFactors = FALSE)
}

#' @export
print.lb_audit_result <- function(x, ...) {
  lbl <- switch(as.character(x$status), "0" = "complete", "2" = "partial",
                "1" = "empty", "unknown")
  n <- if (is.null(x$table)) 0L else nrow(x$table)
  cat(sprintf("audit: %s (%d row(s); cells scored %d, skipped %d)%s\n", lbl, n,
              length(x$scored), length(x$skipped),
              if (isTRUE(x$dry_run)) " [dry run]" else ""))
  if (!is.null(x$noref))
    cat(sprintf("  without a reference: %d row(s), cells %s\n", nrow(x$noref),
                paste(unique(x$noref$cell), collapse = ", ")))
  if (length(x$skipped))
    cat(sprintf("  skipped: %s\n", paste(x$skipped, collapse = ", ")))
  for (p in c(x$out_rds, x$noref_rds, x$md, x$drift_rds))
    if (!is.null(p) && !is.na(p)) cat(sprintf("  wrote %s\n", p))
  invisible(x)
}

