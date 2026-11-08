## registry_user_methods.R --- methods defined outside the package.
##
## A user describes an estimator with `method_entry()` and passes the
## entry to the functions as an argument. The built-in registry
## `METHOD_REGISTRY` does not change, and there is no session state:
##
##   * inside one call, the given entries are registered in this process
##     (`.lb_push_methods()`, restored by `.lb_pop_methods()` on exit),
##     so that `resolve_methods()`, `method_ids()` and the audit find
##     them;
##   * a sweep sends the entries to its daemons in the task runtime,
##     which registers them there before it runs the methods of a fold.
##
## The pattern is the one of `R/registry_user.R` for cells. A user entry
## whose id is also a built-in id is an error, so an id always means one
## entry. A user method never joins the `"headline"` keyword
## (`.headline_ids()`): the caller names its id.
##
## `.lb_method_set()` keeps the built-in ids first, so every list that a
## caller sees stays in registry order.

## The user methods registered in this process, a list keyed by id.
.lb_user_method_cache <- new.env(parent = emptyenv())

#' @noRd
.lb_user_methods <- function()
  get0("methods", envir = .lb_user_method_cache, inherits = FALSE) %||% list()

## Register `entries` (a named list of user method entries) for the
## caller. Returns the previous state for `.lb_pop_methods()`. A
## built-in id, and an id that is already registered with another entry,
## are errors.
#' @noRd
.lb_push_methods <- function(entries) {
  old <- .lb_user_methods()
  if (is.null(entries) || !length(entries)) return(invisible(old))
  if (!is.list(entries) || is.null(names(entries)) || any(!nzchar(names(entries))))
    stop("push methods: `entries` must be a list named by method id",
         call. = FALSE)
  new <- old
  for (id in names(entries)) {
    if (id %in% names(METHOD_REGISTRY))
      stop(sprintf("method %s: this id is a built-in method; choose another id", id),
           call. = FALSE)
    if (!is.null(new[[id]]) && !identical(new[[id]], entries[[id]]))
      stop(sprintf("method %s: two different method_entry() objects with this id", id),
           call. = FALSE)
    new[[id]] <- entries[[id]]
  }
  assign("methods", new, envir = .lb_user_method_cache)
  invisible(old)
}

#' @noRd
.lb_pop_methods <- function(old) {
  assign("methods", old %||% list(), envir = .lb_user_method_cache)
  invisible(NULL)
}

## One method by id: the built-in registry first, then the registered
## user methods. NULL when neither has it.
#' @noRd
.lb_find_method <- function(id) {
  if (!is.character(id) || length(id) != 1L || is.na(id)) return(NULL)
  METHOD_REGISTRY[[id]] %||% .lb_user_methods()[[id]]
}

## Every method this process can run: the built-in registry, then the
## registered user methods.
#' @noRd
.lb_method_set <- function() c(METHOD_REGISTRY, .lb_user_methods())
