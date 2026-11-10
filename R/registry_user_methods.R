## registry_user_methods.R --- methods defined outside the package.
##
## A user describes an estimator with `method_entry()`, in R or in a
## methods file that `read_methods()` reads, and passes the entries to
## the functions as an argument (`methods = ...`). The built-in registry
## `METHOD_REGISTRY` does not change, and no state stays after a call:
##
##   * inside one call, the given entries are registered in this process
##     (`.lb_push_methods()`, restored by `.lb_pop_methods()` on exit),
##     so that `resolve_methods()`, `method_ids()` and the audit find
##     them;
##   * a sweep sends the entries to its daemons in the task runtime,
##     which registers them there before it runs the methods of a fold.
##
## `R/registry_user.R` follows the same pattern for cells. A user entry
## whose id is also a built-in id is an error, so an id always means one
## entry. The `"headline"` keyword (`.headline_ids()`) selects built-in
## methods only; a user method runs when the caller names its id.
##
## `.lb_method_set()` keeps the built-in ids first, so every list of
## methods stays in registry order.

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
    if (!is.null(new[[id]]) && !.lb_same_method_entry(new[[id]], entries[[id]]))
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

## The methods file of the registered user methods, or NA for entries
## that a session builds. The attribute of the registered list comes
## first; without it, the attribute of the entries gives the path
## (`.lb_methods_list_file()`).
#' @noRd
.lb_user_methods_file <- function()
  .lb_methods_list_file(.lb_user_methods()) %||% NA_character_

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

## The md5 of a text, through a temporary file. The value depends on the
## characters only, so two hosts and two R sessions give the same digest
## for the same text.
#' @noRd
.lb_text_md5 <- function(txt) {
  f <- tempfile("lb_md5")
  on.exit(unlink(f), add = TRUE)
  con <- file(f, open = "wb")
  writeBin(charToRaw(paste(as.character(txt), collapse = "\n")), con)
  close(con)
  unname(tools::md5sum(f))
}

## The deparse control of a method definition. `.lb_deparse_def()`
## removes the source reference first, so the text is the code and not
## the layout of the file.
.LB_METHOD_DEPARSE <- c("keepInteger", "keepNA", "niceNames")

#' @noRd
.lb_deparse_def <- function(x) {
  if (is.function(x)) x <- utils::removeSource(x)
  deparse(x, control = .LB_METHOD_DEPARSE)
}

## Is `env` the environment of a methods file? `.lb_read_methods_file()`
## sets the attribute on the environment it evaluates the file in.
#' @noRd
.lb_is_methods_file_env <- function(env)
  is.environment(env) && isTRUE(attr(env, "lb_methods_file_env"))

## The md5 of the definition of a method: the text of the formals and
## the body of its `estimate` function, and, for an estimator of a
## methods file, the text of every other object of that file. The sweep
## manifest records the value, and a resume with another digest under
## the same id stops (`lb_user_method_conflict()`).
##
## A methods file holds the helper functions and the constants of its
## estimators in one environment. A change of a helper body or of a
## constant changes the numbers, so those objects are part of the
## digest: every object of the environment, sorted by name, except
## `methods` (the list of the entries) and the shared names
## (`.LB_METHOD_FILE_SHARE`, which the package provides).
##
## For an entry that a session builds, the digest covers the `estimate`
## function alone. The environment of that function can be any
## environment of the session, so a value that the estimator reads from
## there stays outside the digest; `.lb_same_method_entry()` compares
## those values.
##
## The digest is the md5 of a text, so two hosts and two sessions give
## the same value for one R version and one locale. `deparse()` output
## can change between R versions. NA when the entry has no `estimate`
## function.
#' @noRd
.lb_method_md5 <- function(entry) {
  fn <- (entry %||% list())$estimate
  if (!is.function(fn)) return(NA_character_)
  fn <- utils::removeSource(fn)
  txt <- c(.lb_deparse_def(formals(fn)), .lb_deparse_def(body(fn)))
  env <- environment(fn)
  if (.lb_is_methods_file_env(env)) {
    nms <- setdiff(ls(env, all.names = TRUE),
                   c("methods", .LB_METHOD_FILE_SHARE))
    for (nm in sort(nms, method = "radix"))
      txt <- c(txt, nm, .lb_deparse_def(get(nm, envir = env, inherits = FALSE)))
  }
  .lb_text_md5(txt)
}

## Are two method entries the same definition?
##
## A sweep sends its entries to the daemons in the task runtime, and a
## daemon deserializes that runtime once per task. The entries of two
## tasks are therefore copies with their own environments, and
## `identical()` compares the environment of a closure by address, so it
## reports two copies as different. Two entries are the same definition
## when all three hold:
##
##   * `identical(ignore.environment = TRUE)`: every field agrees, and
##     so does the text of every function;
##   * the digests of the `estimate` functions agree
##     (`.lb_method_md5()`);
##   * the objects of the environment of `estimate` agree.
##
## Two definitions whose estimators have the same text, but read
## different values from their environments, still differ.
#' @noRd
.lb_same_method_entry <- function(a, b) {
  if (identical(a, b)) return(TRUE)
  if (!identical(a, b, ignore.environment = TRUE)) return(FALSE)
  if (!identical(.lb_method_md5(a), .lb_method_md5(b))) return(FALSE)
  identical(.lb_method_env_objects(a), .lb_method_env_objects(b),
            ignore.environment = TRUE)
}

## The objects of the environment of the `estimate` function of an
## entry, sorted by name. An empty list when `estimate` is not a
## function, or when its environment has a name (a package namespace,
## the global environment, `baseenv()`): R keeps one such environment
## per process, and a copy of an entry points at the same one.
#' @noRd
.lb_method_env_objects <- function(entry) {
  fn <- (entry %||% list())$estimate
  if (!is.function(fn)) return(list())
  env <- environment(fn)
  if (!is.environment(env) || nzchar(environmentName(env))) return(list())
  as.list(env, all.names = TRUE, sorted = TRUE)
}

# ── The methods file ──────────────────────────────────────────────────

## The names a methods file sees, besides the names of the base package:
## `method_entry()` and the helper set that an estimator needs. The file
## calls another package with `pkg::fun`. It sees no internal function
## of loobench. The base package gives it file and process access, so a
## methods file runs with the rights of the user.
##
## Two helpers serve an estimator that does not work on the per-fold
## log-likelihood of the cell's own program: `integrated_log_lik()` for
## the integrated fold log-likelihood of the `int` program, and
## `n_folds()` for the fold count of the cell.
.LB_METHOD_FILE_SHARE <- c("method_entry", "fold_log_lik", "fold_n_chains",
                           "psis_elpd_fold", "memo_get", "fold_obs",
                           "ij_total_mcse", "truncgpd_mcse",
                           "integrated_log_lik", "n_folds")

#' Read a methods file
#'
#' A methods file is R code that assigns a list of [method_entry()]
#' results to `methods`. It runs in a new environment that holds
#' [method_entry()] and the helpers an estimator needs
#' ([fold_log_lik()], [fold_n_chains()], [psis_elpd_fold()],
#' [memo_get()], [fold_obs()], [ij_total_mcse()], [truncgpd_mcse()],
#' [integrated_log_lik()], [n_folds()]). The parent of that environment
#' is `baseenv()`, so the file also sees every name of the base package.
#' It sees no other name of loobench. The file calls another package
#' with `pkg::fun`.
#'
#' The base package holds `system()`, `file()` and `unlink()`, so a
#' methods file runs R code with the rights of the user. Read a methods
#' file from another person before you use it.
#'
#' Rules for the file:
#'
#' * each element of `methods` is a [method_entry()] result. An
#'   estimator has `kind = "estimator"` and an `estimate` function; a
#'   derived audit row has `kind = "derived"` (below);
#' * an id starts with a letter and has only letters, digits and `_`
#'   (the id is part of every column name of the method);
#' * ids are unique, and no id is a built-in method id, a method
#'   selection keyword (`"headline"`, `"reference"`) or an old id of
#'   [method_id_map()];
#' * every column is `<prefix><id>` or starts with `<prefix><id>_` for a
#'   prefix of [METHOD_COLUMN_PREFIXES], and `elpd_<id>` and
#'   `mcse_<id>` are both there (a derived row needs `elpd_<id>`);
#' * every column name is a syntactic R name (`make.names(x) == x`),
#'   because it becomes a column name of the per-fold frame;
#' * `family` is `"user"` (the default of [method_entry()]) and
#'   `dev_deps` is empty;
#' * when `methods` has names, each name equals the id of its entry.
#'
#' The `estimate` function has the estimator contract
#' `(ad, spec, full, fold, config, rep_id, sampling, memo)` and returns
#' a named list of scalars whose names are exactly `columns`, in order.
#' `headline` is `FALSE` on every entry: the keyword `"headline"` selects
#' built-in methods only, and a user method runs when the caller names
#' its id.
#'
#' A derived audit row is a second estimate that one estimator writes in
#' its own columns. The audit scores it as a row of its own, and no
#' sweep runs it. Its rules are `kind = "derived"`, exactly one id in
#' `components` (an estimator of the same list), no `estimate` and no
#' `needs`, and columns that its component also declares, with at least
#' `elpd_<id>`. The `flag` and `mcse_total` fields work as for an
#' estimator; without a `flag` and without a `k_<id>` column, the audit
#' takes the `k_<component>` column. The row takes the scope of its
#' component: its `classes` and `fold_kinds` become the values that both
#' entries have, and without its own `requires_program` it takes the one
#' of the component. A sweep that gets this list runs
#' the estimators of it, so `methods = read_methods(path)` runs the
#' estimator and the audit scores both rows.
#'
#' @param path Path of the methods file.
#' @return A named list of [method_entry()] objects, keyed by id, with
#'   the attribute `file` (the absolute path of the methods file). Each
#'   entry also carries that path in its own attribute `methods_file`,
#'   so a subset of the list (`my["is_raw"]`) and a list built by hand
#'   (`c(list("psis"), my)`) still name the file. Pass the list, or
#'   elements of it, as the `methods` argument of the public functions.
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
  ## The path is on the list and on every entry, so a subset
  ## (`my["is_raw"]`) and a list built by hand (`c(list("psis"), my)`)
  ## keep the attribute of the entry. The sweep manifest and the
  ## provenance of an audit table read it.
  methods <- lapply(methods, function(e) {
    attr(e, "methods_file") <- path
    e
  })
  attr(methods, "file") <- path
  methods
}

## The methods file of one entry (`read_methods()` sets the attribute),
## or NULL for an entry that a session builds.
#' @noRd
.lb_method_entry_file <- function(entry) {
  f <- attr(entry, "methods_file")
  if (is.null(f) || !length(f) || is.na(f[[1L]])) return(NULL)
  as.character(f[[1L]])
}

## The methods file of a list of entries: the attribute of the list
## (a `read_methods()` result), else the attribute of the entries when
## they all name one file. NULL when no entry names a file, and when
## the entries come from two files.
#' @noRd
.lb_methods_list_file <- function(entries) {
  f <- attr(entries, "file")
  if (!is.null(f) && length(f) && !is.na(f[[1L]])) return(as.character(f[[1L]]))
  fs <- unique(unlist(lapply(entries %||% list(), .lb_method_entry_file)))
  if (length(fs) == 1L) fs else NULL
}

## Evaluate a methods file and return its checked methods, keyed by id.
#' @noRd
.lb_read_methods_file <- function(path) {
  path <- normalizePath(path, mustWork = TRUE)
  ns <- topenv(environment())
  ## The parent is `baseenv()`: the file sees the shared names below and
  ## every name of the base package, and no other name of loobench. The
  ## base package gives it file and process access.
  env <- new.env(parent = baseenv())
  ## Mark the environment as a methods-file environment
  ## (`.lb_is_methods_file_env()`). The digest of an estimator of this
  ## file covers the other objects of this environment, the helper
  ## functions and the constants of the file (`.lb_method_md5()`). The
  ## mark is an attribute, so the file does not see it.
  attr(env, "lb_methods_file_env") <- TRUE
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

  ## The estimators of this list. A derived row names one of them in
  ## `components`, so the whole set is checked in one call.
  est_ids <- ids[vapply(methods, function(e) identical(e$kind, "estimator"),
                        logical(1))]
  for (i in seq_along(methods)) {
    e <- methods[[i]]
    id <- ids[[i]]
    derived <- identical(e$kind, "derived")
    if (!derived && !identical(e$kind, "estimator"))
      stop(sprintf(paste0("%s: method %s has kind '%s'; a user method is an ",
                          "estimator or a derived audit row (a composite is ",
                          "built in)"), where, id, e$kind %||% "?"),
           call. = FALSE)
    if (!derived && !is.function(e$estimate))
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
    ## The column reaches the per-fold frame as given
    ## (`bind_method_rows()`), and every reader selects it by name.
    nonsyn <- e$columns[make.names(e$columns) != e$columns]
    if (length(nonsyn))
      stop(sprintf(paste0("%s: method %s has column(s) %s that are not ",
                          "syntactic R names; the suffix of a column has ",
                          "only letters, digits, '.' and '_'"),
                   where, id, paste(nonsyn, collapse = ", ")), call. = FALSE)
    ## A derived row is a second estimate that one estimator writes in
    ## its own columns. The audit scores it; no sweep runs it.
    if (derived) {
      comp <- as.character(e$components %||% character(0))
      if (length(comp) != 1L)
        stop(sprintf(paste0("%s: derived row %s needs exactly one id in ",
                            "`components`: the estimator that writes its ",
                            "columns"), where, id), call. = FALSE)
      if (!(comp %in% est_ids))
        stop(sprintf(paste0("%s: derived row %s names the component %s, which ",
                            "is not a user estimator of this list; give the ",
                            "estimator and its derived row(s) together"),
                     where, id, comp), call. = FALSE)
      ce <- methods[[match(comp, ids)]]
      extra <- setdiff(e$columns, ce$columns)
      if (length(extra))
        stop(sprintf(paste0("%s: derived row %s has column(s) %s that method ",
                            "%s does not write; the columns of a derived row ",
                            "are columns of its component"),
                     where, id, paste(extra, collapse = ", "), comp),
             call. = FALSE)
      ## The columns of a derived row exist only on the cells where its
      ## component runs. The row therefore takes the scope of the
      ## component: the classes and fold kinds of both, and the program
      ## role of the component.
      for (fld in c("classes", "fold_kinds")) {
        keep <- intersect(e[[fld]], ce[[fld]])
        if (!length(keep))
          stop(sprintf(paste0("%s: derived row %s: %s %s; component %s: %s ",
                              "%s; no common value"),
                       where, id, fld, paste(e[[fld]], collapse = ", "), comp,
                       fld, paste(ce[[fld]], collapse = ", ")), call. = FALSE)
        e[[fld]] <- keep
      }
      if (!is.null(e$requires_program) && !is.null(ce$requires_program) &&
          !identical(e$requires_program, ce$requires_program))
        stop(sprintf(paste0("%s: derived row %s requires program \"%s\" and ",
                            "method %s requires \"%s\"; omit the field on the ",
                            "derived row"),
                     where, id, e$requires_program, comp, ce$requires_program),
             call. = FALSE)
      ## `list()` keeps a NULL element, as `method_entry()` writes it;
      ## `e$requires_program <- NULL` would remove the element.
      e["requires_program"] <- list(e$requires_program %||% ce$requires_program)
    }
    need <- if (derived) sprintf("elpd_%s", id)
            else sprintf(c("elpd_%s", "mcse_%s"), id)
    miss <- setdiff(need, e$columns)
    if (length(miss))
      stop(sprintf(paste0("%s: method %s has no column %s; the audit reads ",
                          "elpd_%s and mcse_%s by name"), where, id,
                   paste(miss, collapse = " and "), id, id), call. = FALSE)
    ## `"headline"` selects built-in methods only; the caller names a
    ## user method by id.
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
  ## A derived row writes no column of its own: every column of it is a
  ## column of its component (checked above), so it is not a clash.
  user_cols <- unlist(lapply(Filter(function(e) !identical(e$kind, "derived"),
                                    methods),
                             function(e) e$columns), use.names = FALSE)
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
##
## A repeated id appears once, at its first position, as in
## `resolve_methods()`: `methods = c("psis", "psis")` runs `psis` once,
## and an id given both as a string and as its entry names one method.
## Two different entries under one id are an error
## (`.lb_check_user_methods()`).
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
    ## The same entry under the same id twice names one method; two
    ## different ones are an error (`.lb_check_user_methods()`).
    same <- Filter(function(y) identical(y$id, x$id) &&
                     .lb_same_method_entry(y, x), entries)
    if (!length(same)) entries[[length(entries) + 1L]] <- x
    ## A derived audit row is registered and selects nothing: no sweep
    ## runs it, and the audit scores it from the columns of its
    ## component. So a whole `read_methods()` list selects its
    ## estimators. A caller who names the id of a derived row as a
    ## string still gets the refusal of `resolve_methods()`.
    if (!identical(x$kind, "derived")) ids <- c(ids, x$id)
  }
  if (length(entries)) entries <- .lb_check_user_methods(entries, who)
  list(ids = unique(ids), entries = entries)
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
  ## Without the attribute of the list (a subset of a `read_methods()`
  ## result, or a list built by hand), the entries name the file
  ## themselves.
  if (is.null(src)) src <- .lb_methods_list_file(ma$entries)
  if (length(ma$entries) && !is.null(src)) attr(ma$entries, "file") <- src
  ma$old <- .lb_push_methods(ma$entries)
  ma
}

## The `methods` argument of the audit functions ([audit_table()],
## [audit_table_noref()], [build_audit()]), registered for the rest of
## the call.
##
## A character vector restricts the scored set to its ids; `NULL` scores
## every method that the per-rep files carry. This function registers a
## `method_entry()`, or a list of them (a `read_methods()` result), so
## that the audit finds the columns, the `flag` rule and the MCSE of the
## method. Entries alone do not restrict the scored set: they add their
## ids to the methods of the frames. A named id restricts it, as a
## character vector does.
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
