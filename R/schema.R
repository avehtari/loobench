## schema.R --- the per-fold column contract, derived from METHOD_REGISTRY.
##
## A method is a registry id and the entry declares its columns, so the
## schema comes from the registry and has no hand-written list.
##
## The check runs after the save, because a check before the save can
## discard a good rep. It prints on every fold. It leaves a marker file
## that stays after the log is deleted. It does not call `stop()`: the
## master wraps `on_task_complete` in a tryCatch, which would catch and
## hide a stop here.

# ── Key columns ────────────────────────────────────────────────────────

#' Key columns of every per-fold frame
#'
#' The identity of the row and the full-fit sampler diagnostics that
#' are necessary to interpret a rep (GLOSSARY.md §3.1). Present for
#' every method selection.
#'
#' @format Character vector.
#' @export
## Two init columns: the full fit and the mixture fit can each fall back
## from Pathfinder on their own. Without the second column, a fallback
## on the mixture fit is not visible.
## `fit_mix_init_kind` is NA when the task ran no mixture fit.
KEY_COLUMNS <- c("cell", "rep_id", "fold", "S",
                 "fit_full_n_divergent", "fit_full_n_max_treedepth",
                 "fit_full_min_ebfmi", "fit_full_init_kind", "fit_mix_init_kind")

# ── Derivation ─────────────────────────────────────────────────────────

#' Required columns for a method selection
#'
#' [KEY_COLUMNS] plus the `columns` of every estimator the selection
#' resolves to. The function excludes composite (`hyb_*`) columns: the
#' worker writes the components and the diagnostic that selects between
#' them, and `compose_hybrids()` fills the composite column at assembly.
#'
#' @param ids Character vector of method ids (composites allowed;
#'   [resolve_methods()] expands them to their components).
#' @return Character vector of required column names, without
#'   duplicates, key columns first.
#' @export
#' @examples
#' schema_for(c("psis", "mixis"))
schema_for <- function(ids) {
  est <- resolve_methods(ids)
  cols <- unlist(lapply(est, method_columns), use.names = FALSE)
  unique(c(KEY_COLUMNS, cols))
}

#' Which required columns are missing from a frame?
#'
#' @param df A data.frame (usually one per-fold row).
#' @param ids Character vector of method ids, as passed to [schema_for()].
#' @return Character vector of missing column names; empty means the
#'   contract holds.
#' @export
#' @examples
#' check_schema(data.frame(cell = "sleep"), "psis")
check_schema <- function(df, ids) {
  need <- schema_for(ids)
  if (!is.data.frame(df)) return(need)
  setdiff(need, names(df))
}

#' Assert the per-fold column contract (non-fatal)
#'
#' Prints `[schema] OK ...` or `[schema] VIOLATION ...` and, on a
#' violation with `out_dir` given, appends the message to
#' `<out_dir>/_SCHEMA_VIOLATION.txt`. Call it after the save of the fold
#' checkpoint. It signals no error, for a violation or for a malformed
#' argument. Thus a call from inside the master's tryCatch cannot hide
#' an error or destroy data.
#'
#' @param df A data.frame (one per-fold row).
#' @param ids Character vector of method ids, as passed to [schema_for()].
#' @param ctx Context string added to the printed line (cell / rep / fold).
#' @param out_dir Optional sweep directory for the marker file.
#' @return `invisible(TRUE)` when the contract holds, `invisible(FALSE)`
#'   otherwise.
#' @export
#' @examples
#' assert_schema(data.frame(cell = "sleep"), "psis", ctx = "rep001 fold1")
assert_schema <- function(df, ids, ctx = "", out_dir = NULL) {
  ctx_s <- if (is.character(ctx) && length(ctx) == 1L && nzchar(ctx))
    paste0(" ", ctx) else ""
  miss <- tryCatch(check_schema(df, ids),
                   error = function(e) sprintf("<check failed: %s>",
                                               conditionMessage(e)))
  if (!length(miss)) {
    cat(sprintf("[schema] OK%s (%d cols)\n", ctx_s, ncol(df)))
    return(invisible(TRUE))
  }
  msg <- sprintf("[schema] VIOLATION%s: %d required column(s) missing: %s",
                 ctx_s, length(miss), paste(miss, collapse = ", "))
  cat(sprintf("%s\n", msg))
  if (!is.null(out_dir) && length(out_dir) == 1L && dir.exists(out_dir))
    try(cat(sprintf("%s\n%s\n", format(Sys.time()), msg),
            file = file.path(out_dir, "_SCHEMA_VIOLATION.txt"), append = TRUE),
        silent = TRUE)
  invisible(FALSE)
}

# ── Row assembly ───────────────────────────────────────────────────────

#' Bind one fold's per-method results into a single row
#'
#' Each element of `rows` is the named list one estimator returned. The
#' union must have unique names. When two methods write the same column,
#' one result overwrites the other without a warning, so a duplicate is
#' a fatal error.
#'
#' # The `ij_terms` sidecar
#'
#' A per-fold value that is not a scalar cannot be a column. The
#' covariance-aware IJ cell-total MCSE has such a value. With
#' `config$ij_mcse = TRUE`, an estimator attaches its per-fold IJ terms
#' as the `"ij_terms"` attribute of its returned list (`psis_mm`,
#' `psis_mm_int_<m>`, `cvbridge_int_<m>`). For example, `est_cvbridge()`
#' attaches the terms of both CV-bridge methods and of their
#' `cvbridge_mm` composite. A fold
#' contributes a length-S influence vector, and the rep-level step sums
#' it per draw before squaring (`.lb_ij_fold_terms()`,
#' `R/est_bridge.R`).
#'
#' `rbind()` and `as.data.frame()` drop attributes, so this function
#' collects every `ij_terms` attribute of its inputs into
#' `attr(<result>, "ij_terms")`, a named list keyed by method id. The
#' worker reads it from the bound row and does not collect the
#' attributes itself (a missed one gives an incomplete IJ total without
#' an error). The attribute is absent (`NULL`) when no method attached
#' one, which is the case for every selection without `ij_mcse`.
#'
#' @param rows List of named lists (or one-row data.frames) of scalars.
#'   `NULL` elements are dropped; `NULL` values become `NA`.
#' @return A one-row data.frame (`stringsAsFactors = FALSE`), with an
#'   `"ij_terms"` attribute when any input carried one.
#' @export
#' @examples
#' bind_method_rows(list(list(elpd_psis = -1), list(elpd_mixis = -2)))
bind_method_rows <- function(rows) {
  if (!is.list(rows))
    stop("bind_method_rows(): `rows` must be a list of named lists")
  rows <- Filter(Negate(is.null), rows)
  if (!length(rows))
    stop("bind_method_rows(): no method returned any column")

  ## Collect the non-scalar sidecar before building the frame.
  ij <- do.call(c, lapply(rows, function(r) attr(r, "ij_terms")))
  if (!is.null(ij) && (!is.list(ij) || is.null(names(ij)) ||
                         any(!nzchar(names(ij)))))
    stop(paste0("bind_method_rows(): an `ij_terms` attribute is not a list ",
                "named by method id"))

  parts <- lapply(seq_along(rows), function(i) {
    r <- rows[[i]]
    if (is.data.frame(r)) r <- as.list(r)
    if (!is.list(r) || is.null(names(r)) || any(!nzchar(names(r))))
      stop(sprintf("bind_method_rows(): element %d is not a fully named list", i))
    lapply(r, function(v) if (is.null(v) || !length(v)) NA else v)
  })

  nms <- unlist(lapply(parts, names), use.names = FALSE)
  dup <- unique(nms[duplicated(nms)])
  if (length(dup))
    stop(sprintf("bind_method_rows(): duplicate column(s) across methods: %s",
                 paste(dup, collapse = ", ")))

  vals <- unlist(parts, recursive = FALSE)
  long <- names(vals)[vapply(vals, length, integer(1)) != 1L]
  if (length(long))
    stop(sprintf("bind_method_rows(): non-scalar value(s): %s",
                 paste(long, collapse = ", ")))
  ## `check.names = FALSE`: the column names are the `columns` of the
  ## method entries, and the audit reads them by name. The default would
  ## rename a name that is not a syntactic R name. A user method cannot
  ## declare such a name ([read_methods()] refuses it).
  out <- as.data.frame(vals, stringsAsFactors = FALSE, check.names = FALSE)
  if (!is.null(ij)) attr(out, "ij_terms") <- ij
  out
}
