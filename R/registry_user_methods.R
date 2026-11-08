## registry_user_methods.R --- methods defined outside the package.
##
## A user describes an estimator with `method_entry()`, in R or in a
## methods file that `read_methods()` reads, and passes the entries to
## the functions as an argument (`methods = ...`). The built-in registry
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
  ## The methods file of the entries stays on the registered list, so
  ## that the provenance of an audit table can name it. The file of this
  ## push wins; without one, the file of the previous state stays.
  f <- attr(entries, "file") %||% attr(old, "file")
  if (!is.null(f)) attr(new, "file") <- f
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

## The ids of the registered user methods, `character(0)` without any.
#' @noRd
.lb_user_method_ids <- function()
  names(.lb_user_methods()) %||% character(0)

## The methods file of the registered user methods, or NA when the
## entries were made in an R session.
#' @noRd
.lb_user_methods_file <- function()
  attr(.lb_user_methods(), "file") %||% NA_character_

## The digest of the `estimate` function of every registered user
## method, named by id (`character(0)` without any). The provenance of
## an audit table records it, so the table says which estimator produced
## its user method rows.
#' @noRd
.lb_user_method_md5s <- function()
  vapply(.lb_user_methods(), .lb_method_md5, character(1))

#' @noRd
.lb_is_method_entry <- function(x) inherits(x, "loobench_method")

# ── The digest of a method definition ─────────────────────────────────

## The md5 of a text, through a temporary file. The value is a function
## of the characters only, so two hosts and two R sessions give the same
## digest for the same text.
#' @noRd
.lb_text_md5 <- function(txt) {
  f <- tempfile("lb_md5")
  on.exit(unlink(f), add = TRUE)
  con <- file(f, open = "wb")
  writeBin(charToRaw(paste(as.character(txt), collapse = "\n")), con)
  close(con)
  unname(tools::md5sum(f))
}

## The md5 of the `estimate` function of a method entry: the text of its
## formals and its body, and nothing else. The sweep manifest records
## the value, and a resume with another digest under the same id stops
## (`lb_user_method_conflict()`).
##
## The environment of the function is not part of the digest: it holds
## the other objects of the methods file, and a comparison of two
## environments is not defined. `removeSource()` and the `deparse()`
## control drop the source reference and the formatting of the reading
## session, so the digest does not depend on `keep.source`. NA when the
## entry has no `estimate` function.
#' @noRd
.lb_method_md5 <- function(entry) {
  fn <- (entry %||% list())$estimate
  if (!is.function(fn)) return(NA_character_)
  fn <- utils::removeSource(fn)
  ctl <- c("keepInteger", "keepNA")
  .lb_text_md5(c(deparse(formals(fn), control = ctl),
                 deparse(body(fn), control = ctl)))
}

# ── The methods file ──────────────────────────────────────────────────

## The names a methods file sees, besides the base R functions:
## `method_entry()` and the helper set that an estimator needs. The file
## reaches any other package with `pkg::fun`, and no internal function
## of loobench.
.LB_METHOD_FILE_SHARE <- c("method_entry", "fold_log_lik", "fold_n_chains",
                           "psis_elpd_fold", "memo_get", "fold_obs",
                           "ij_total_mcse", "truncgpd_mcse")

#' Read a methods file
#'
#' A methods file is R code that assigns a list of [method_entry()]
#' results to `methods`. It runs in an environment that has the base R
#' functions, [method_entry()] and the helpers an estimator needs
#' ([fold_log_lik()], [fold_n_chains()], [psis_elpd_fold()],
#' [memo_get()], [fold_obs()], [ij_total_mcse()], [truncgpd_mcse()]),
#' and nothing else. The file calls another package with `pkg::fun`.
#'
#' Rules for the file:
#'
#' * each element of `methods` is a [method_entry()] result with
#'   `kind = "estimator"` and an `estimate` function;
#' * an id starts with a letter and has only letters, digits and `_`
#'   (the id is part of every column name of the method);
#' * ids are unique, and no id is a built-in method id, a method
#'   selection keyword (`"headline"`, `"reference"`) or an old id of
#'   [method_id_map()];
#' * every column is `<prefix><id>` or starts with `<prefix><id>_` for a
#'   prefix of [METHOD_COLUMN_PREFIXES], and `elpd_<id>` and
#'   `mcse_<id>` are both there;
#' * `family` is `"user"` (the default of [method_entry()]) and
#'   `dev_deps` is empty;
#' * when `methods` has names, each name equals the id of its entry.
#'
#' The `estimate` function has the estimator contract
#' `(ad, spec, full, fold, config, rep_id, sampling, memo)` and returns
#' a named list of scalars whose names are exactly `columns`, in order.
#' `headline` is `FALSE` on every entry: the keyword `"headline"` keeps
#' the built-in methods, and a user method runs when the caller names
#' its id.
#'
#' @param path Path of the methods file.
#' @return A named list of [method_entry()] objects, keyed by id, with
#'   the attribute `file` (the absolute path of the methods file). Pass
#'   it, or elements of it, as the `methods` argument of the public
#'   functions.
#' @export
#' @examples
#' f <- tempfile(fileext = ".R")
#' writeLines(c(
#'   'est_is_raw <- function(ad, spec, full, fold, config, rep_id,',
#'   '                       sampling, memo) {',
#'   '  ll <- fold_log_lik(ad, spec, full, fold, memo)',
#'   '  d <- psis_elpd_fold(ll, n_chains = fold_n_chains(sampling, full))',
#'   '  m <- max(-ll)',
#'   '  list(elpd_is_raw = -m - log(mean(exp(-ll - m))),',
#'   '       mcse_is_raw = as.numeric(d$mcse), k_is_raw = as.numeric(d$k))',
#'   '}',
#'   'methods <- list(method_entry("is_raw", estimate = est_is_raw,',
#'   '  columns = c("elpd_is_raw", "mcse_is_raw", "k_is_raw"),',
#'   '  needs = "log_lik", flag = "k_is_raw",',
#'   '  description = "Raw importance sampling, no Pareto smoothing"))'), f)
#' my <- read_methods(f)
#' names(my)
read_methods <- function(path) {
  if (!is.character(path) || length(path) != 1L || is.na(path) || !nzchar(path))
    stop("read_methods(): path must be one file path", call. = FALSE)
  if (!file.exists(path))
    stop(sprintf("read_methods(): methods file not found: %s", path),
         call. = FALSE)
  path <- normalizePath(path, mustWork = TRUE)
  methods <- .lb_read_methods_file(path)
  attr(methods, "file") <- path
  methods
}

## Evaluate a methods file and return its checked methods, keyed by id.
#' @noRd
.lb_read_methods_file <- function(path) {
  path <- normalizePath(path, mustWork = TRUE)
  ns <- topenv(environment())
  env <- new.env(parent = baseenv())
  ## `removeSource()`: the environment of the file is the environment of
  ## its estimators, and a sweep sends those functions to its daemons.
  ## A source reference of a package function carries the text of its
  ## whole file, which makes one entry about a megabyte.
  for (nm in .LB_METHOD_FILE_SHARE)
    assign(nm, utils::removeSource(get(nm, envir = ns)), envir = env)
  tryCatch(sys.source(path, envir = env, keep.source = FALSE),
           error = function(e)
             stop(sprintf("methods file %s: %s", path, conditionMessage(e)),
                  call. = FALSE))
  if (!exists("methods", envir = env, inherits = FALSE))
    stop(sprintf(paste0("methods file %s: the file must assign a list of ",
                        "method_entry() results to `methods`"), path),
         call. = FALSE)
  .lb_check_user_methods(get("methods", envir = env, inherits = FALSE),
                         sprintf("methods file %s", path))
}

## Does `nm` carry the method id after one of the legal prefixes?
## `<prefix><id>` is the column itself, `<prefix><id>_<suffix>` a variant
## of it, so no column of a user method is a column of another method.
#' @noRd
.lb_method_column_ok <- function(nm, id) {
  any(vapply(METHOD_COLUMN_PREFIXES, function(p)
    identical(nm, paste0(p, id)) || startsWith(nm, paste0(p, id, "_")),
    logical(1)))
}

## The rules of `read_methods()`, applied to a list of user entries.
## `where` names the source in every message (a methods file, or the
## argument of a public function). Returns the entries keyed by id, with
## `headline = FALSE`.
#' @noRd
.lb_check_user_methods <- function(methods, where) {
  if (.lb_is_method_entry(methods))
    stop(sprintf(paste0("%s: `methods` is one method_entry() result; wrap it ",
                        "in list()"), where), call. = FALSE)
  if (!is.list(methods) || !length(methods))
    stop(sprintf("%s: `methods` must be a non-empty list of method_entry() results",
                 where), call. = FALSE)
  nms <- names(methods) %||% rep("", length(methods))
  ids <- vapply(seq_along(methods), function(i) {
    e <- methods[[i]]
    if (!.lb_is_method_entry(e))
      stop(sprintf("%s: element %d of `methods` is not a method_entry() result",
                   where, i), call. = FALSE)
    id <- e$id
    if (!is.character(id) || length(id) != 1L || is.na(id) ||
        !grepl("^[A-Za-z][A-Za-z0-9_]*$", id))
      stop(sprintf(paste0("%s: element %d has an invalid id; a method id starts ",
                          "with a letter and has only letters, digits and '_', ",
                          "because the id is part of every column name"),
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
  clash <- intersect(ids, names(METHOD_REGISTRY))
  if (length(clash))
    stop(sprintf("%s: id(s) %s are built-in methods; choose other ids", where,
                 paste(clash, collapse = ", ")), call. = FALSE)
  kw <- intersect(ids, .LB_METHOD_KEYWORDS)
  if (length(kw))
    stop(sprintf(paste0("%s: id(s) %s are method selection keywords; choose ",
                        "other ids"), where, paste(kw, collapse = ", ")),
         call. = FALSE)
  ## An old id of the id map reads as its new id in every result file
  ## (`lb_new_method_ids()`), so it cannot name a method of its own.
  old <- intersect(ids, as.character(method_id_map()$old_id))
  if (length(old))
    stop(sprintf(paste0("%s: id(s) %s are old ids of built-in methods ",
                        "(method_id_map()); choose other ids"), where,
                 paste(old, collapse = ", ")), call. = FALSE)

  for (i in seq_along(methods)) {
    e <- methods[[i]]
    id <- ids[[i]]
    if (!identical(e$kind, "estimator"))
      stop(sprintf(paste0("%s: method %s has kind '%s'; a user method is an ",
                          "estimator (a composite and a derived row are built ",
                          "in)"), where, id, e$kind %||% "?"), call. = FALSE)
    if (!is.function(e$estimate))
      stop(sprintf("%s: method %s needs an `estimate` function", where, id),
           call. = FALSE)
    if (!identical(e$family, "user"))
      stop(sprintf(paste0("%s: method %s has family '%s'; a user method has ",
                          "family \"user\" (the default of method_entry())"),
                   where, id, e$family %||% "?"), call. = FALSE)
    if (length(e$dev_deps))
      stop(sprintf(paste0("%s: method %s declares `dev_deps` (%s); a user ",
                          "method calls installed packages only"), where, id,
                   paste(e$dev_deps, collapse = ", ")), call. = FALSE)
    bad <- Filter(function(nm) !.lb_method_column_ok(nm, id), e$columns)
    if (length(bad))
      stop(sprintf(paste0("%s: method %s has column(s) %s without its id; ",
                          "a column is <prefix>%s or <prefix>%s_<suffix>, ",
                          "with a prefix of METHOD_COLUMN_PREFIXES"),
                   where, id, paste(bad, collapse = ", "), id, id),
           call. = FALSE)
    need <- sprintf(c("elpd_%s", "mcse_%s"), id)
    miss <- setdiff(need, e$columns)
    if (length(miss))
      stop(sprintf(paste0("%s: method %s has no column %s; the audit reads ",
                          "elpd_%s and mcse_%s by name"), where, id,
                   paste(miss, collapse = " and "), id, id), call. = FALSE)
    ## A user method runs when the caller names its id.
    e$headline <- FALSE
    methods[[i]] <- e
  }
  ## The id rule does not exclude every shared name: the id `psis_ij`
  ## gives `mcse_psis_ij`, a column of `psis`. A column must not be a
  ## column of a built-in method (also the `mm_<id>_applied` column of a
  ## composite) or of another user method.
  builtin <- unlist(lapply(METHOD_REGISTRY, function(e) {
    if (identical(e$kind, "composite"))
      c(e$columns, sprintf("mm_%s_applied", e$id))
    else e$columns
  }), use.names = FALSE)
  user_cols <- unlist(lapply(methods, function(e) e$columns), use.names = FALSE)
  taken <- unique(c(intersect(user_cols, builtin),
                    user_cols[duplicated(user_cols)]))
  if (length(taken))
    stop(sprintf(paste0("%s: column(s) %s are also columns of another method; ",
                        "choose another method id"), where,
                 paste(taken, collapse = ", ")), call. = FALSE)
  stats::setNames(methods, ids)
}

## The `methods` argument of the public functions: a character vector of
## method ids and keywords, one method_entry(), or a list of entries
## and/or ids (for example the result of `read_methods()`). Returns the
## ids in order and the user entries (checked, keyed by id; built-in
## entries passed as objects count as their id).
#' @noRd
.lb_methods_arg <- function(methods, who = "methods") {
  items <- if (is.character(methods)) as.list(methods)
           else if (.lb_is_method_entry(methods)) list(methods)
           else if (is.list(methods)) methods
           else stop(sprintf("%s: give method ids, a method_entry() or a list of them",
                             who), call. = FALSE)
  if (!length(items)) stop(sprintf("%s: no method given", who), call. = FALSE)
  ids <- character(0)
  entries <- list()
  for (i in seq_along(items)) {
    x <- items[[i]]
    ## An id or a keyword; `resolve_methods()` checks it against the
    ## method set of the call, which has the entries given here.
    if (is.character(x) && length(x) == 1L && !is.na(x)) {
      ids <- c(ids, x)
      next
    }
    if (!.lb_is_method_entry(x))
      stop(sprintf("%s: element %d is neither a method id nor a method_entry()",
                   who, i), call. = FALSE)
    if (identical(x, METHOD_REGISTRY[[x$id]])) {
      ids <- c(ids, x$id)
      next
    }
    entries[[length(entries) + 1L]] <- x
    ids <- c(ids, x$id)
  }
  dup <- unique(ids[duplicated(ids)])
  if (length(dup))
    stop(sprintf("%s: method id(s) given twice: %s", who,
                 paste(dup, collapse = ", ")), call. = FALSE)
  if (length(entries)) entries <- .lb_check_user_methods(entries, who)
  list(ids = ids, entries = entries)
}

## The `methods` argument of a public function, registered for the rest
## of the call. It must run before `resolve_methods()` and
## `lb_parse_config()` see the ids: both check an id against the method
## set of this process. The caller restores the previous state with
## `on.exit(.lb_pop_methods(<result>$old), add = TRUE)`, so the set is
## empty again after the call, also after an error.
##
## `entries` keeps the attribute `file` of a `read_methods()` result, so
## that the sweep manifest can record the methods file.
#' @noRd
.lb_register_methods_arg <- function(methods, who = "methods") {
  ma <- .lb_methods_arg(methods, who)
  src <- if (is.list(methods) && !.lb_is_method_entry(methods))
           attr(methods, "file") else NULL
  if (length(ma$entries) && !is.null(src)) attr(ma$entries, "file") <- src
  ma$old <- .lb_push_methods(ma$entries)
  ma
}

## The `methods` argument of the audit functions ([audit_table()],
## [audit_table_noref()], [build_audit()]), registered for the rest of
## the call.
##
## A character vector, and `NULL`, keep their meaning: the ids restrict
## the scored set, `NULL` scores every method that the per-rep files
## carry. A `method_entry()`, or a list of them (a `read_methods()`
## result), is registered here, so that the audit finds the columns, the
## `flag` rule and the MCSE of the method. Entries alone do not restrict
## the scored set: they add their ids to the methods of the frames. A
## named id restricts it, as a character vector does.
##
## Returns `list(ids, entries, old)`. `ids` is the restriction (`NULL`
## for "every method present"). The caller restores the method set with
## `on.exit(.lb_pop_methods(<result>$old), add = TRUE)`.
#' @noRd
.lb_audit_methods_arg <- function(methods, who = "methods") {
  if (is.null(methods) || is.character(methods))
    return(list(ids = methods, entries = list(), old = .lb_user_methods()))
  ma <- .lb_register_methods_arg(methods, who)
  named <- setdiff(ma$ids, names(ma$entries))
  list(ids = if (length(named)) ma$ids else NULL, entries = ma$entries,
       old = ma$old)
}
