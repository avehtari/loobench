## id_alias.R --- read result files that hold old method ids.
##
## A per-rep file, a fold checkpoint or an IJ sidecar can hold an old
## method id and the old column names of that id. Such files are inputs
## and the layer does not rewrite them. Every reader of these files calls
## [.lb_read_frame()] (or [lb_alias_ij()] for a sidecar), so the code
## after the reader sees only the new names.
##
## The maps are two tracked tables in `inst/manifest/`:
##
##   method_id_map.csv   old_id, new_id, kind, scope, stage
##   column_map.csv      old, new, old_id, new_id, scope, stage
##
## A maintainer tool builds each row from the registry that holds the
## old ids; the tables are committed. The layer applies a map until no old name is
## left, so a name that changed in two stages gets its last form.
## The layer only renames and does not write a file.

.lb_alias_cache <- new.env(parent = emptyenv())

## Method ids that must never appear in either map table.
##
## The predecessor project has methods under these names, and they are a
## DIFFERENT estimator: one constant shift per group, from the mean of
## the per-draw correction evaluated at the posterior draws. The
## loobench methods `brute_int_la_isc`, `mixis_int_la_isc` and
## `mixis_bal_int_la_isc` correct every draw of the fold refit or of the
## mixture fit. A rename row would line the two up as one method, and
## the audit would compare two estimators under one id.
##
## `mixis_int_la_isc` is the same name in both projects. So no row can
## tell the two apart, and a rename row for it would also rename the
## columns of loobench's own method. The layer therefore maps none of
## these names: a frame keeps the name it carries, and the reader of a
## predecessor frame must select the method itself.
#' @noRd
.LB_ID_MAP_FORBIDDEN <- c("brute_force_int_la_isc", "mixis_int_bal_la_isc",
                          "mixis_int_la_isc")

## The refusal, at the one reader of both tables. A row that names one of
## the ids above is a defect of the table and not of the frame, so it
## stops every caller at once.
#' @noRd
.lb_check_id_map <- function(m, name) {
  cols <- intersect(c("old_id", "new_id"), names(m))
  bad <- intersect(unique(unlist(m[cols], use.names = FALSE)),
                   .LB_ID_MAP_FORBIDDEN)
  if (length(bad))
    stop(sprintf(paste0("the id map %s names %s. The predecessor project uses ",
                        "these names for a DIFFERENT estimator: one constant ",
                        "shift per group. The loobench ISC methods correct ",
                        "every draw, so no row may map the two onto one id. ",
                        "Remove the row(s)."),
                 name, paste(bad, collapse = ", ")))
  m
}

## One map table, read once per session.
#' @noRd
.lb_read_map <- function(name) {
  if (!is.null(.lb_alias_cache[[name]])) return(.lb_alias_cache[[name]])
  path <- lb_path("manifest", name)
  if (!file.exists(path))
    stop(sprintf("the id map %s is not found (looked at %s)", name, path))
  m <- utils::read.csv(path, stringsAsFactors = FALSE,
                       colClasses = "character")
  .lb_check_id_map(m, name)
  assign(name, m, envir = .lb_alias_cache)
  m
}

#' Old and new method ids
#'
#' The table of the method ids that changed. Readers outside loobench
#' use it to read audit tables and per-rep files of both forms.
#'
#' @return A data frame with the columns `old_id`, `new_id`, `kind`
#'   (`"rename"`), `scope` (`"all"`, or the fold kind the row applies
#'   to) and `stage` (the step of the change).
#' @export
#' @examples
#' head(method_id_map())
method_id_map <- function() .lb_read_map("method_id_map.csv")

#' Old and new column names
#'
#' The table of the per-rep columns whose names changed with a method
#' id.
#'
#' @return A data frame with the columns `old`, `new`, `old_id`,
#'   `new_id`, `scope` and `stage`.
#' @export
#' @examples
#' head(column_id_map())
column_id_map <- function() .lb_read_map("column_map.csv")

## The rows of a map that apply to a frame of one fold kind and one
## integration mode. A scope is "all", a fold kind, or "mode:<m>". A
## NULL argument keeps none of the rows of that kind of scope.
#' @noRd
.lb_map_rows <- function(m, fold_kind = NULL, mode = NULL) {
  keep <- m$scope == "all"
  if (!is.null(fold_kind)) keep <- keep | m$scope == fold_kind
  if (!is.null(mode)) keep <- keep | m$scope == sprintf("mode:%s", mode)
  m[keep, , drop = FALSE]
}

## Apply one old -> new lookup until no old name is left.
#' @noRd
.lb_map_names <- function(x, old, new) {
  for (i in seq_len(8L)) {
    hit <- match(x, old)
    if (!any(!is.na(hit))) return(x)
    x[!is.na(hit)] <- new[hit[!is.na(hit)]]
  }
  stop(sprintf("the id map does not end for: %s",
               paste(x[!is.na(match(x, old))], collapse = ", ")))
}

#' New method ids of a vector of ids
#'
#' An old id becomes its new id; any other value stays the same.
#'
#' @param ids Character vector of method ids.
#' @param fold_kind Optional fold kind (`"loo"` or `"logo"`) for the
#'   rows that apply to one fold kind only.
#' @param mode Optional integration mode of the cell (`"an"`, `"qu"`,
#'   `"la"`) for the rows that depend on it: an old `intloo` becomes
#'   `psis_int_<mode>`.
#' @return Character vector of the same length.
#' @export
#' @examples
#' lb_new_method_ids(c("psis", "between"))
#' lb_new_method_ids("intloo", "loo", "qu")
lb_new_method_ids <- function(ids, fold_kind = NULL, mode = NULL) {
  if (!length(ids)) return(as.character(ids))
  m <- .lb_map_rows(method_id_map(), fold_kind, mode)
  .lb_map_names(as.character(ids), m$old_id, m$new_id)
}

## The fold kind and the integration mode of a cell, for the map rows
## of one scope. `cell` is a cell id or an entry; an unknown cell gives
## NULLs.
#' @noRd
.lb_cell_scope <- function(cell) {
  spec <- tryCatch(resolve_model(cell), error = function(e) NULL)
  if (is.null(spec)) return(list(fold_kind = NULL, mode = NULL))
  list(fold_kind = spec$fold_kind,
       mode = tryCatch(.lb_declared_mode(spec), error = function(e) NULL))
}

## The scope of a frame: from `spec`, else from its `cell` column.
#' @noRd
.lb_frame_scope <- function(df, spec = NULL) {
  if (!is.null(spec)) return(.lb_cell_scope(spec))
  cell <- if ("cell" %in% names(df)) unique(as.character(df$cell)) else NULL
  if (length(cell) != 1L || is.na(cell)) return(list(fold_kind = NULL, mode = NULL))
  .lb_cell_scope(cell)
}

#' Read a per-fold frame under the new column names
#'
#' Renames the old columns of a per-rep or fold-checkpoint frame, and
#' the method keys of its `"ij_terms"` attribute. A frame without old
#' names comes back unchanged.
#'
#' @param df A per-fold data frame.
#' @param spec Optional cell id or registry entry; it selects the rows of
#'   the map that apply to one fold kind.
#' @return `df` with the new names. The other attributes stay.
#' @export
#' @examples
#' lb_alias_frame(data.frame(elpd_between = -1.2, mcse_between = 0.01))
lb_alias_frame <- function(df, spec = NULL) {
  if (!is.data.frame(df)) return(df)
  sc <- .lb_frame_scope(df, spec)
  m <- .lb_map_rows(column_id_map(), sc$fold_kind, sc$mode)
  nm <- names(df)
  new_nm <- .lb_map_names(nm, m$old, m$new)
  moved <- new_nm != nm
  if (any(moved)) {
    clash <- intersect(new_nm[moved], nm[!moved])
    if (length(clash))
      stop(sprintf(paste0("the frame has a column under its old and its new ",
                          "name: %s"), paste(clash, collapse = ", ")))
    names(df) <- new_nm
  }
  tm <- attr(df, "ij_terms")
  if (is.list(tm) && length(tm))
    attr(df, "ij_terms") <- .lb_alias_terms(tm, sc)
  .lb_compose_old_brute_mm(df)
}

## A file with the old ids can hold the `brute` columns and the
## unchecked `*_brute_mmraw` columns without the checked `*_brute_mm`
## columns. This function composes the checked columns with the
## composite rule of the old ids: the MM value where
## `mm_brute_mm_applied`, the `brute` value elsewhere
## ([.lb_brute_mm_applied()]). This is the only place where the layer
## adds a column.
#' @noRd
.lb_compose_old_brute_mm <- function(df) {
  nm <- names(df)
  need <- c("elpd_brute", "mcse_brute", "k_brute", "elpd_brute_mmraw",
            "mcse_brute_mmraw", "k_brute_mmraw")
  if ("elpd_brute_mm" %in% nm || !all(need %in% nm)) return(df)
  ap <- .lb_brute_mm_applied(df)$applied
  pick <- function(mm, plain) ifelse(ap, .lb_num_col(df, mm), .lb_num_col(df, plain))
  df$elpd_brute_mm <- pick("elpd_brute_mmraw", "elpd_brute")
  df$mcse_brute_mm <- pick("mcse_brute_mmraw", "mcse_brute")
  df$k_brute_mm <- pick("k_brute_mmraw", "k_brute")
  if (!("mm_brute_mm_applied" %in% nm)) df$mm_brute_mm_applied <- ap
  df
}

## A list keyed by method id: new keys, and a new `method` field where a
## record has one. `sc` is a scope from [.lb_cell_scope()].
#' @noRd
.lb_alias_terms <- function(tm, sc = list()) {
  if (is.null(names(tm))) return(tm)
  names(tm) <- lb_new_method_ids(names(tm), sc$fold_kind, sc$mode)
  lapply(tm, function(r) {
    if (is.list(r) && is.character(r$method))
      r$method <- lb_new_method_ids(r$method, sc$fold_kind, sc$mode)
    r
  })
}

#' Read an IJ sidecar under the new method ids
#'
#' @param side An IJ sidecar list (`<cell>_rep<NNN>_ij.rds`), or `NULL`.
#' @return `side` with new method keys in `terms`.
#' @export
#' @examples
#' lb_alias_ij(list(terms = list(between = list(method = "between"))))
lb_alias_ij <- function(side) {
  if (!is.list(side) || !is.list(side$terms)) return(side)
  sc <- if (is.character(side$cell) && length(side$cell) == 1L)
    .lb_cell_scope(side$cell) else list()
  side$terms <- .lb_alias_terms(side$terms, sc)
  side
}

## `readRDS()` of a per-rep file or a fold checkpoint, then
## [lb_alias_frame()]. A list with a `rows` frame gets the map on
## `rows`. Every reader of these files calls this function.
#' @noRd
.lb_read_frame <- function(path, spec = NULL) {
  obj <- readRDS(path)
  if (is.data.frame(obj)) return(lb_alias_frame(obj, spec))
  if (is.list(obj) && is.data.frame(obj$rows))
    obj$rows <- lb_alias_frame(obj$rows, spec)
  obj
}
