## registry_user.R --- cells defined outside the package.
##
## A user describes a model with `model_entry()`, in R or in an R file
## that `read_cells()` reads, and passes the entries to the functions as
## an argument (`cells = ...`). The built-in registry `MODEL_REGISTRY`
## does not change, and there is no session state:
##
##   * inside one call, the given entries are registered in this process
##     (`.lb_push_cells()`, restored by `.lb_pop_cells()` on exit), so
##     that `resolve_model()` and `registry_ids()` find them;
##   * a sweep sends the entries to its daemons in the task runtime
##     (`runtime$cells`), and `run_task_on_daemon()` registers them
##     there before it resolves the task's cell.
##
## A user entry whose id is also a built-in id is an error, so an id
## always means one entry.

## The user cells registered in this process, a list keyed by id.
.lb_user_cache <- new.env(parent = emptyenv())

#' @noRd
.lb_user_cells <- function()
  get0("cells", envir = .lb_user_cache, inherits = FALSE) %||% list()

## Register `entries` (a named list of checked user entries) for the
## caller. Returns the previous state for `.lb_pop_cells()`. An id that
## is already registered with another entry is an error.
#' @noRd
.lb_push_cells <- function(entries) {
  old <- .lb_user_cells()
  new <- old
  for (id in names(entries)) {
    if (!is.null(new[[id]]) && !identical(new[[id]], entries[[id]]))
      stop(sprintf("cell %s: two different model_entry() objects with this id", id),
           call. = FALSE)
    new[[id]] <- entries[[id]]
  }
  assign("cells", new, envir = .lb_user_cache)
  invisible(old)
}

#' @noRd
.lb_pop_cells <- function(old) {
  assign("cells", old %||% list(), envir = .lb_user_cache)
  invisible(NULL)
}

## One cell by id: the built-in registry first, then the registered user
## cells. NULL when neither has it.
#' @noRd
.lb_find_cell <- function(id) {
  if (!is.character(id) || length(id) != 1L || is.na(id)) return(NULL)
  MODEL_REGISTRY[[id]] %||% .lb_user_cells()[[id]]
}

#' @noRd
.lb_is_entry <- function(x)
  is.list(x) && !is.null(x$id) && !is.null(x$class) && !is.null(x$fold_kind)

#' Read a cells file
#'
#' A cells file is R code that assigns a list of [model_entry()]
#' results to `cells`. It runs in a new environment that holds
#' [model_entry()], `ref_entry()`, [SAMPLING_DEFAULTS] and the
#' `RESOURCES_*` constants. The parent of that environment is
#' `baseenv()`, so the file also sees every name of the base package.
#' It sees no other name of loobench.
#'
#' The base package holds `system()`, `file()` and `unlink()`, so a
#' cells file runs R code with the rights of the user. Read a cells file
#' from another person before you use it.
#'
#' Rules for the file:
#'
#' * each element of `cells` is a [model_entry()] result;
#' * an id starts with a letter and has only letters, digits, `_`,
#'   `.` and `-` (it names the directory of the cell in the results root);
#' * ids are unique, and no id is also a built-in cell id;
#' * when `cells` has names, each name equals the id of its entry.
#'
#' File paths in an entry (`data`, `stan`, the `programs` values, a path
#' in `adapter_opts`) are absolute, or relative to the directory of the
#' cells file. The master and every daemon must see them at the same
#' absolute path.
#'
#' @param path Path of the cells file.
#' @return A named list of [model_entry()] objects, keyed by id, with
#'   the attribute `file` (the absolute path of the cells file). Pass it,
#'   or elements of it, as the `cells` argument of [check_cell()] and the
#'   other functions.
#' @export
#' @examples
#' f <- tempfile(fileext = ".R")
#' writeLines(c('cells <- list(model_entry("mysleep", "brms", "loo",',
#'              '  "gaussian", "extdata/sleep_brms.rds",',
#'              '  "stan/sleep_brms_w.stan"))'), f)
#' my <- read_cells(f)
#' names(my)
read_cells <- function(path) {
  if (!is.character(path) || length(path) != 1L || is.na(path) || !nzchar(path))
    stop("read_cells(): path must be one file path", call. = FALSE)
  if (!file.exists(path))
    stop(sprintf("read_cells(): cells file not found: %s", path), call. = FALSE)
  path <- normalizePath(path, mustWork = TRUE)
  cells <- .lb_read_cells_file(path)
  attr(cells, "file") <- path
  cells
}

## The `cells` argument of the public functions: one built-in id, a
## character vector of ids, one model_entry(), or a list of entries
## and/or ids (for example the result of `read_cells()`). Returns the ids
## in order and the user entries (checked, keyed by id; built-in entries
## passed as objects count as their id).
#' @noRd
.lb_cells_arg <- function(cells, who = "cells") {
  items <- if (is.character(cells)) as.list(cells)
           else if (.lb_is_entry(cells)) list(cells)
           else if (is.list(cells)) cells
           else stop(sprintf("%s: give cell ids, a model_entry() or a list of them", who),
                     call. = FALSE)
  if (!length(items)) stop(sprintf("%s: no cell given", who), call. = FALSE)
  ids <- character(0)
  entries <- list()
  for (i in seq_along(items)) {
    x <- items[[i]]
    if (is.character(x) && length(x) == 1L && !is.na(x)) {
      ids <- c(ids, resolve_model(x)$id)
      next
    }
    if (!.lb_is_entry(x))
      stop(sprintf("%s: element %d is neither a cell id nor a model_entry()", who, i),
           call. = FALSE)
    if (identical(x, MODEL_REGISTRY[[x$id]])) {
      ids <- c(ids, x$id)
      next
    }
    entries[[length(entries) + 1L]] <- x
    ids <- c(ids, x$id)
  }
  dup <- unique(ids[duplicated(ids)])
  if (length(dup))
    stop(sprintf("%s: cell id(s) given twice: %s", who, paste(dup, collapse = ", ")),
         call. = FALSE)
  if (length(entries)) entries <- .lb_check_user_cells(entries, who)
  list(ids = ids, entries = entries)
}

## Evaluate a cells file and return its checked cells, keyed by id.
#' @noRd
.lb_read_cells_file <- function(path) {
  path <- normalizePath(path, mustWork = TRUE)
  ns <- topenv(environment())
  env <- new.env(parent = baseenv())
  share <- c("model_entry", "ref_entry", "SAMPLING_DEFAULTS",
             grep("^RESOURCES_", ls(ns, all.names = TRUE), value = TRUE))
  for (nm in share) assign(nm, get(nm, envir = ns), envir = env)
  ## A renamed constant stops with an error that gives its current name.
  old <- get(".LB_OLD_RESOURCE_NAMES", envir = ns)
  for (nm in names(old)) local({
    from <- nm
    to <- old[[nm]]
    makeActiveBinding(from, function() stop(sprintf(
      "%s is now %s (the field `sbatch` is now `resources`)", from, to),
      call. = FALSE), env)
  })
  tryCatch(sys.source(path, envir = env, keep.source = FALSE),
           error = function(e)
             stop(sprintf("cells file %s: %s", path, conditionMessage(e)),
                  call. = FALSE))
  if (!exists("cells", envir = env, inherits = FALSE))
    stop(sprintf(paste0("cells file %s: the file must assign a list of ",
                        "model_entry() results to `cells`"), path), call. = FALSE)
  .lb_check_user_cells(get("cells", envir = env, inherits = FALSE),
                       sprintf("cells file %s", path), base_dir = dirname(path))
}

## The rules of `read_cells()`, applied to a list of user entries.
## `base_dir`: the directory that relative paths are relative to; for a
## cells file its directory. Without it an entry keeps its own
## `base_dir`, else it gets the current working directory.
#' @noRd
.lb_check_user_cells <- function(cells, where, base_dir = NULL) {
  if (!is.list(cells) || !length(cells))
    stop(sprintf("%s: `cells` must be a non-empty list of model_entry() results",
                 where), call. = FALSE)
  need <- c("id", "class", "fold_kind", "data", "stan", "resources")
  nms <- names(cells) %||% rep("", length(cells))
  ids <- vapply(seq_along(cells), function(i) {
    e <- cells[[i]]
    if (!is.list(e) || !all(need %in% names(e)))
      stop(sprintf("%s: element %d of `cells` is not a model_entry() result",
                   where, i), call. = FALSE)
    id <- e$id
    if (!is.character(id) || length(id) != 1L || is.na(id) ||
        !grepl("^[A-Za-z][A-Za-z0-9_.-]*$", id))
      stop(sprintf(paste0("%s: element %d has an invalid id; an id starts with a ",
                          "letter and has only letters, digits, '_', '.' and '-'"),
                   where, i), call. = FALSE)
    if (nzchar(nms[[i]]) && !identical(nms[[i]], id))
      stop(sprintf("%s: element named '%s' has the id '%s'; use the same value",
                   where, nms[[i]], id), call. = FALSE)
    id
  }, character(1))
  dup <- unique(ids[duplicated(ids)])
  if (length(dup))
    stop(sprintf("%s: duplicate id(s): %s", where, paste(dup, collapse = ", ")),
         call. = FALSE)
  clash <- intersect(ids, names(MODEL_REGISTRY))
  if (length(clash))
    stop(sprintf("%s: id(s) %s are built-in cells; choose other ids", where,
                 paste(clash, collapse = ", ")), call. = FALSE)
  ## A relative file path of a user cell is relative to `base_dir`
  ## (`.lb_cell_path()`); absolute, so that a daemon resolves the same
  ## file.
  for (i in seq_along(cells)) {
    b <- base_dir %||% cells[[i]]$base_dir %||% getwd()
    cells[[i]]$base_dir <- normalizePath(b, mustWork = FALSE)
  }
  stats::setNames(cells, ids)
}

## The file of one cell field (`data`, `stan`, an `programs` value, a
## path in `adapter_opts`):
##   * an absolute path (or one that starts with `~`) as it is;
##   * a relative path of a user cell: relative to its `base_dir`;
##   * a relative path of a built-in cell: below `inst/` (`lb_path()`).
## The result is returned whether or not the file exists; the caller
## checks and names the cell in its error.
#' @noRd
.lb_cell_path <- function(spec, rel) {
  rel <- as.character(rel)
  if (.lb_is_absolute_path(rel)) return(path.expand(rel))
  base <- spec$base_dir
  if (is.character(base) && length(base) == 1L && nzchar(base))
    return(file.path(base, rel))
  lb_path(rel)
}

## Absolute on Unix (`/`, `~`) or Windows (`C:/`, `C:\`, `\\server`).
#' @noRd
.lb_is_absolute_path <- function(p)
  length(p) == 1L && !is.na(p) && grepl("^(/|~|[A-Za-z]:[/\\\\]|\\\\\\\\)", p)
