## check_cell.R --- check a cell before its first sweep.
##
## `check_cell()` checks a new cell (a built-in id, or a user
## `model_entry()`, for example from `read_cells()`) in steps. A step
## that fails stops the steps after it, because they depend on it. The
## report then names the failure and its fix.
##
##   1 entry      the registry entry: class and fold kind, the programs
##                roles, the mixture program declaration, the integration
##                modes, the reference method
##   2 files      every file exists; the data has the fields of its
##                class; the programs declare what loobench reads
##                (weights, log_lik, the mixis flag, the mixture term,
##                the integrated log-likelihood variables); LOGO folds are the
##                `J_1` groups
##   3-6          compile and short-fit checks (`fit = TRUE`; see the
##                second part of this file)
##   methods      which method ids can run on the cell, and why not
##
## Steps 1, 2 and the method table compile nothing and fit nothing.

# ── Result records ────────────────────────────────────────────────────

## One row of the report: a step number, a check name, a status
## (`ok`, `warn`, `fail`), a message and, for warn and fail, the fix.
#' @noRd
.lb_cc_item <- function(step, check, status, message = "", fix = "")
  data.frame(step = as.integer(step), check = check, status = status,
             message = message, fix = fix, stringsAsFactors = FALSE)

## Run `fun()`; an error becomes a `fail` row with the error message.
## `fun()` returns NULL (ok, with `ok_message`) or a row.
#' @noRd
.lb_cc_try <- function(step, check, fun, fix, ok_message = "") {
  r <- tryCatch(fun(), error = function(e) e)
  if (inherits(r, "error"))
    return(.lb_cc_item(step, check, "fail", conditionMessage(r), fix))
  if (is.data.frame(r)) return(r)
  .lb_cc_item(step, check, "ok", if (is.character(r)) r else ok_message)
}

## Run `fun()` for its side effect only. Returns NULL when it succeeds,
## and a `fail` row with the error message when it fails. It is for a
## call that prepares a step and reports no row of its own, so a
## successful run adds nothing to the report.
#' @noRd
.lb_cc_guard <- function(step, check, fun, fix) {
  tryCatch({
    fun()
    NULL
  }, error = function(e) .lb_cc_item(step, check, "fail", conditionMessage(e), fix))
}

# ── Step 1: the entry ─────────────────────────────────────────────────

#' @noRd
.lb_cc_entry <- function(spec) {
  out <- list()
  add <- function(...) out[[length(out) + 1L]] <<- .lb_cc_item(1L, ...)
  logo <- identical(spec$fold_kind, "logo")

  add("class and fold kind", "ok", sprintf("%s / %s", spec$class, spec$fold_kind))

  roles <- names(spec$programs %||% list())
  bad <- setdiff(roles, METHOD_PROGRAM_ROLES)
  if (length(bad))
    add("programs roles", "fail",
        sprintf("unknown programs role(s): %s", paste(bad, collapse = ", ")),
        sprintf("name each program by one of the roles %s",
                paste(METHOD_PROGRAM_ROLES, collapse = ", ")))
  else
    add("programs roles", "ok", if (length(roles)) paste(roles, collapse = ", ") else "none")

  mode <- spec$adapter_opts$mixis_mode %||% "none"
  has_mix <- "mixis" %in% roles
  if (!mode %in% c("none", "separate_stan", "data_flag"))
    add("mixture program", "fail", sprintf("unknown adapter_opts$mixis_mode \"%s\"", mode),
        "use \"separate_stan\" (programs$mixis), \"data_flag\" (mixis flag in the base program) or \"none\"")
  else if (has_mix && !identical(mode, "separate_stan"))
    add("mixture program", "fail",
        sprintf("programs$mixis is declared, but adapter_opts$mixis_mode is \"%s\"", mode),
        "set adapter_opts = list(mixis_mode = \"separate_stan\")")
  else if (identical(mode, "separate_stan") && !has_mix)
    add("mixture program", "fail",
        "adapter_opts$mixis_mode is \"separate_stan\", but programs$mixis is missing",
        "add programs = list(mixis = \"<file>\"), or set mixis_mode = \"none\"")
  else if (identical(mode, "none"))
    add("mixture program", "warn",
        "no mixture program: mixis, mixis_bal and the mixis_int_* methods do not run",
        "add a mixture program as programs$mixis (mixis_mode is then \"separate_stan\" by default)")
  else
    add("mixture program", "ok", mode)

  has_int <- "int" %in% roles
  if (length(spec$integration) && !has_int)
    add("integration", "warn",
        sprintf("integration = %s, but no programs$int: the integrated methods do not run",
                paste(spec$integration, collapse = ",")),
        "add the integrate-loo program as programs$int, or remove integration")
  else if (has_int && !length(spec$integration))
    add("integration", "fail", "programs$int is declared, but integration is empty",
        "set integration to the modes that the program emits (an, qu, la)")
  else
    add("integration", "ok",
        if (length(spec$integration)) paste(spec$integration, collapse = ",") else "none")

  if (is.null(spec$reference))
    add("reference", "warn", "no reference method: the audit cannot score bias for this cell",
        "set reference = ref_entry(\"<method id>\")")
  else {
    r <- tryCatch(resolve_methods(spec$reference$method, spec), error = function(e) e)
    if (inherits(r, "error"))
      add("reference", "fail", conditionMessage(r),
          "choose a reference method that can run on this cell (see the method table)")
    else
      add("reference", "ok", sprintf("%s at S = %d", paste(spec$reference$method, collapse = ","),
                                     as.integer(spec$reference$S %||% 16000L)))
  }
  do.call(rbind, out)
}

# ── Step 2: files, data and program declarations ──────────────────────

## The files of a cell, named by the field that holds them.
#' @noRd
.lb_cc_cell_files <- function(spec) {
  f <- c(data = spec$data, stan = spec$stan)
  is <- unlist(spec$programs %||% list())
  if (length(is)) f <- c(f, stats::setNames(is, paste0("programs$", names(is))))
  for (k in c("marg_data", "mixture_stan")) {
    v <- spec$adapter_opts[[k]]
    if (!is.null(v)) f <- c(f, stats::setNames(v, paste0("adapter_opts$", k)))
  }
  f
}

#' @noRd
.lb_cc_files <- function(spec) {
  out <- list()
  add <- function(row) out[[length(out) + 1L]] <<- row
  files <- .lb_cc_cell_files(spec)
  paths <- vapply(names(files), function(k) .lb_cell_path(spec, files[[k]]), character(1))
  missing <- !file.exists(paths)
  if (any(missing)) {
    add(.lb_cc_item(2L, "files", "fail",
                    sprintf("not found: %s", paste(sprintf("%s = %s", names(paths)[missing],
                                                           paths[missing]), collapse = "; ")),
                    "fix the path; a relative path in a cells file is relative to the cells file"))
    return(do.call(rbind, out))
  }
  add(.lb_cc_item(2L, "files", "ok", sprintf("%d file(s) found", length(paths))))

  ad <- adapter_for(spec$class)
  data <- NULL
  add(.lb_cc_try(2L, "data", function() {
    data <<- ad$load_data(spec)
    .lb_cc_data(spec, data)
  }, "write the data in the form of its class (USER_GUIDE.md \u00a75.2)"))
  if (any(vapply(out, function(r) identical(r$status, "fail"), logical(1))))
    return(do.call(rbind, out))

  sd <- NULL
  add(.lb_cc_try(2L, "standata", function() {
    sd <<- ad$standata(spec, data, train_idx = NULL)
    w <- spec$adapter_opts$weights_var %||% "weights"
    n <- n_folds(spec, data)
    if (is.null(sd[[w]]))
      stop(sprintf("the Stan data has no `%s` vector", w))
    sprintf("%d observation(s), %d fold(s)", length(sd[[w]]), as.integer(n))
  }, "a fold sets weights to 0: the data and the program need the weights vector"))
  gq <- identical(spec$class, "brms") && .lb_brms_gq_path(spec, data)
  if (gq && !is.null(sd) && identical(spec$fold_kind, "logo"))
    ## The generated-quantities path: any number of grouping factors; one
    ## of them must give the fold order.
    add(.lb_cc_try(2L, "LOGO groups", function() {
      gi <- group_index(spec, data)
      ks <- Filter(function(k) identical(as.integer(sd[[sprintf("J_%d", k)]]), gi), 1:9)
      if (!length(ks))
        stop("no brms group index J_k is the fold order sort(unique(group_col))")
      sprintf("%d group(s), fold f = J_%d group f", length(unique(gi)), ks[[1L]])
    }, "group_col must be a grouping factor of the formula"))
  if (identical(spec$class, "brms") && !is.null(sd) && !gq) {
    add(.lb_cc_try(2L, "one grouping factor", function() {
      fam <- .lb_family_name(spec, data)
      .lb_check_single_grouping(
        sd, has_sigma_re = .lb_dup_has_sigma_re(sd, fam, spec$adapter_opts))
      "at most one grouping factor on mu"
    }, paste0("the R rebuild supports one grouping factor on mu (plus a sigma random ",
              "effect); set adapter_opts = list(log_lik = \"gq\") for more")))
    if (identical(spec$fold_kind, "logo"))
      add(.lb_cc_try(2L, "LOGO groups", function() {
        if (!identical(as.integer(sd$J_1), group_index(spec, data)))
          stop("brms J_1 is not the fold order sort(unique(group_col))")
        if (!identical(as.integer(sd$N_1), as.integer(n_folds(spec, data))))
          stop(sprintf("N_1 = %d, but the cell has %d groups", as.integer(sd$N_1),
                       as.integer(n_folds(spec, data))))
        sprintf("%d group(s), fold f = J_1 group f", as.integer(sd$N_1))
      }, "the grouping factor of the formula must be group_col"))
  }
  add(.lb_cc_try(2L, "programs", function() .lb_cc_programs(spec, data),
                 "follow the program rules of USER_GUIDE.md \u00a75.3 to \u00a75.5"))
  do.call(rbind, out)
}

## The data of one cell has the fields of its class. Returns a message.
#' @noRd
.lb_cc_data <- function(spec, data) {
  if (identical(spec$class, "brms")) {
    if (!is.list(data) || !is.data.frame(data$data))
      stop("a brms cell needs an .rds list with $data (a data frame)")
    if (!isFALSE(spec$adapter_opts$uses_brms) && is.null(data$formula))
      stop("the brms data list has no $formula")
    fam <- .lb_family_name(spec, data)
    gq <- .lb_brms_gq_path(spec, data)
    if (!isFALSE(spec$adapter_opts$uses_brms) && !gq) brms_log_lik_fun(fam)
    if (identical(spec$fold_kind, "logo") && !spec$group_col %in% names(data$data))
      stop(sprintf("group_col %s is not a column of $data", spec$group_col))
    return(sprintf("brms data, %d row(s), family %s, log_lik from %s", nrow(data$data),
                   fam, if (gq) "generated quantities" else "the R rebuild"))
  }
  if (!is.list(data) || is.data.frame(data))
    stop("a stan cell needs an .rds Stan data list")
  if (is.null(data$weights))
    stop("the Stan data list has no `weights` vector")
  if (identical(spec$fold_kind, "logo")) {
    g <- data[[spec$group_col]]
    if (is.null(g))
      stop(sprintf("group_col %s is not an element of the Stan data list", spec$group_col))
    if (!is.numeric(g) || anyNA(g) || any(g != round(g)))
      stop(sprintf("group_col %s must be an integer vector without NA", spec$group_col))
    if (length(g) != length(data$weights))
      stop(sprintf("group_col %s has %d value(s), but weights has %d", spec$group_col,
                   length(g), length(data$weights)))
    n_g <- max(g)
    if (min(g) < 1 || !setequal(unique(g), seq_len(n_g)))
      stop(sprintf("group_col %s must use every value 1 to G = %d (fold g = value g)",
                   spec$group_col, as.integer(n_g)))
    return(sprintf("Stan data list, N = %d, G = %d groups (%s)", length(data$weights),
                   as.integer(n_g), spec$group_col))
  }
  sprintf("Stan data list, N = %d", length(data$weights))
}

## The declarations the programs need. Returns a message.
#' @noRd
.lb_cc_programs <- function(spec, data = NULL) {
  base <- .lb_cell_path(spec, spec$stan)
  w <- spec$adapter_opts$weights_var %||% "weights"
  if (!w %in% stan_data_vars(base))
    stop(sprintf("the base program %s declares no data variable `%s`", basename(base), w))
  if (identical(spec$class, "stan") && !"log_lik" %in% stan_log_lik_vars(base))
    stop(sprintf("the base program %s declares no `log_lik` (generated quantities)",
                 basename(base)))
  msg <- sprintf("base: %s", w)
  ## Class brms, generated-quantities path: loobench must be able to copy
  ## the likelihood into `log_lik`, and the mixture program must emit
  ## `log_lik` itself (no R rebuild on this path).
  if (identical(spec$class, "brms") && !is.null(data) && .lb_brms_gq_path(spec, data)) {
    tryCatch(.lb_loglik_stan_source(base), error = function(e)
      stop(sprintf("log_lik from the generated quantities: %s", conditionMessage(e)),
           call. = FALSE))
    msg <- c(msg, "log_lik: generated quantities")
    mixp <- spec$programs$mixis
    if (!is.null(mixp)) {
      mixp <- .lb_cell_path(spec, mixp)
      gqd <- .lb_stan_decls(.lb_stan_block(.lb_stan_lines(mixp), "generated quantities"))
      if (!"log_lik" %in% gqd)
        stop(sprintf(paste0("the mixture program %s declares no `log_lik` in its ",
                            "generated quantities; on the generated-quantities path ",
                            "loobench reads the log-likelihood from it"), basename(mixp)))
    }
  }
  mode <- spec$adapter_opts$mixis_mode %||% "none"
  if (!identical(mode, "none")) {
    mix <- mixture_target(spec)$stan_file
    if (!"mixis" %in% stan_data_vars(mix))
      stop(sprintf("the mixture program %s declares no data flag `mixis`", basename(mix)))
    ## The balanced patch must apply: it finds the mixture term by its
    ## exact form.
    tryCatch(.lb_alpha_stan_source(mix), error = function(e)
      stop(sprintf(paste0("the mixture program %s has no mixture term of the form ",
                          "`log_sum_exp(-<v>)` or `mixis_term(<v>, rep_vector(0.0, <n>))`, ",
                          "where <v> is the declared vector of the ",
                          "fold log-likelihoods (for example `log_lik`); write the term ",
                          "exactly in this form (USER_GUIDE.md \u00a75.4). Detail: %s"),
                   basename(mix), conditionMessage(e)), call. = FALSE))
    msg <- c(msg, "mixture: mixis flag and term")
  }
  if ("int" %in% names(spec$programs %||% list())) {
    modes <- if (identical(spec$fold_kind, "logo")) spec$integration else list(NULL)
    for (m in modes) integration_resolve(spec, m, "int")
    msg <- c(msg, sprintf("intloo: %s",
                          if (length(spec$integration)) paste(spec$integration, collapse = ",")
                          else "log_lik"))
  }
  ## Class stan, LOGO: a program that sums the log-likelihood per group
  ## must take the groups from the same data vector as the folds.
  if (identical(spec$class, "stan") && identical(spec$fold_kind, "logo")) {
    progs <- spec$programs %||% list()
    for (r in intersect(c("mixis", "int"), names(progs))) {
      p <- .lb_cell_path(spec, progs[[r]])
      if (!spec$group_col %in% stan_data_vars(p))
        stop(sprintf(paste0("the %s program %s declares no data variable `%s`; ",
                            "it must sum the log-likelihood per group with group_col"),
                     r, basename(p), spec$group_col))
    }
    msg <- c(msg, sprintf("groups: %s", spec$group_col))
  }
  paste(msg, collapse = "; ")
}

# ── The method table ──────────────────────────────────────────────────

## Every estimator id: can it run on the cell, and why not.
#' @noRd
.lb_cc_methods <- function(spec) {
  reg <- .lb_method_set()
  est <- Filter(function(id) identical(reg[[id]]$kind, "estimator"), names(reg))
  ## An error of the "headline" set is reported in the reason of every
  ## built-in id with `headline = TRUE`, so no such id reads as excluded
  ## by `methods_supported`.
  h <- tryCatch(resolve_methods("headline", spec), error = function(e) e)
  head_err <- if (inherits(h, "error")) conditionMessage(h) else NA_character_
  head <- if (inherits(h, "error")) character(0) else h
  reason <- vapply(est, function(id) {
    e <- reg[[id]]
    role <- e$requires_program %||% NULL
    if (!spec$class %in% e$classes)
      return(sprintf("class %s not supported", spec$class))
    if (!spec$fold_kind %in% e$fold_kinds)
      return(sprintf("fold kind %s not supported", spec$fold_kind))
    if (!is.null(role) && !role %in% names(spec$programs %||% list()))
      return(sprintf("needs programs$%s", role))
    if (!.method_program_for(id, spec))
      return(sprintf("mode %s not in integration", e$config$mode %||% "?"))
    if (!.method_mixture_for(id, spec))
      return("needs a mixture program (adapter_opts$mixis_mode)")
    if (!.method_isc_group_for(id, spec))
      return("needs isc_group in the ISC shell")
    ## A built-in method with `headline = FALSE` (the plain Laplace ids)
    ## runs when a sweep names it, unless the cell's `methods_supported`
    ## list leaves it out; column `headline` shows that it is not a default.
    if (!is.null(METHOD_REGISTRY[[id]]) && isFALSE(e$headline)) {
      sup <- .lb_supported_ids(spec)
      return(if (length(sup) && !id %in% sup) "excluded by methods_supported"
             else "")
    }
    ## The "headline" keyword lists the built-in methods only, so the
    ## `methods_supported` subset of the cell applies to those ids.
    if (!is.null(METHOD_REGISTRY[[id]]) && !id %in% head)
      return(if (is.na(head_err)) "excluded by methods_supported"
             else sprintf("the headline set does not resolve: %s", head_err))
    ""
  }, character(1))
  data.frame(method = est, available = !nzchar(reason), reason = reason,
             headline = est %in% head,
             stringsAsFactors = FALSE, row.names = NULL)
}

## The `methods` argument of `check_cell()`: `NULL`, one
## `method_entry()`, or a list of them. Returns the checked entries,
## keyed by id, for `.lb_push_methods()`.
##
## This argument refuses a method id. The method table lists every
## estimator of the method set with `available` and `reason`, so it
## already covers every built-in id. An id here changes nothing, and a
## caller could read it as a selection of methods.
#' @noRd
.lb_cc_methods_arg <- function(methods) {
  if (is.null(methods)) return(list())
  if (is.character(methods))
    stop(paste0("check_cell(): `methods` takes method_entry() objects (for ",
                "example the result of read_methods()), not method ids. The ",
                "method table lists every built-in estimator of the cell."),
         call. = FALSE)
  ma <- .lb_methods_arg(methods, "check_cell()")
  ids <- setdiff(ma$ids, names(ma$entries))
  if (length(ids))
    stop(sprintf(paste0("check_cell(): `methods` element(s) %s are method ids; ",
                        "give method_entry() objects only. The method table ",
                        "lists every built-in estimator of the cell."),
                 paste(ids, collapse = ", ")), call. = FALSE)
  ma$entries
}

# ── The entry point ───────────────────────────────────────────────────

#' Check a cell before its first sweep
#'
#' Runs the checks of one cell in steps and reports each check with a
#' status (`ok`, `warn`, `fail`), a message and, for `warn` and `fail`,
#' the fix. A step that fails stops the steps after it.
#'
#' * Step 1, the entry: class and fold kind, the `programs` roles, the
#'   mixture program declaration, the integration modes, the reference
#'   method.
#' * Step 2, the files: every file exists; the data has the fields of
#'   its class; the Stan data has the weights vector; one grouping
#'   factor (brms); fold `f` is `J_1` group `f` (brms LOGO); the
#'   programs declare the weights, `log_lik` (class `stan`), the `mixis`
#'   flag and a mixture term that the balanced patch can change, and the
#'   integrated log-likelihood variables of the declared modes.
#' * Steps 3 to 6 (`fit = TRUE`): compile and short-fit checks.
#' * The method table: every estimator id, available or not, and why.
#'
#' Steps 1, 2 and the method table compile nothing and fit nothing.
#'
#' @param cells A built-in cell id, a [model_entry()] object, or several
#'   of them (a character vector or a list, for example the result of
#'   [read_cells()]).
#' @param methods User methods: one [method_entry()] object, or
#'   a list of them (for example the result of [read_methods()]).
#'   `NULL` checks the built-in methods only. The call registers each
#'   entry, so the method table gets a row for every estimator with
#'   `available` and `reason`. A derived audit row
#'   (`kind = "derived"`) gets no row: it runs on no cell, and the audit
#'   scores it from the columns of its component. The argument refuses a
#'   method id: the table already lists every built-in estimator. No
#'   step runs an estimator, also with `fit = TRUE`: the steps compile
#'   the programs of the cell and check the log-density identities.
#' @param fit Also run the compile and short-fit steps.
#' @param chains,iter_warmup,iter_sampling Arguments of cmdstanr
#'   `$sample()` for the short fit (`fit = TRUE`).
#' @return For one cell, an object of class `lb_cell_check`: a list with
#'   `cell`, `ok` (no `fail` row), `checks` (a data frame with `step`,
#'   `check`, `status`, `message`, `fix`) and `methods` (a data frame
#'   with `method`, `available`, `reason`, `headline`; `headline` is
#'   `TRUE` when the keyword `"headline"` selects the id on this cell).
#'   For several cells, a named
#'   list of them with class `lb_cell_checks`. Both print as reports;
#'   [as.data.frame()] gives one row per check and `summary()` one row
#'   per cell.
#' @export
#' @examples
#' r <- check_cell("sleep")
#' r$ok
#' summary(check_cell(c("sleep", "sleep_group")))
check_cell <- function(cells, methods = NULL, fit = FALSE, chains = 4L,
                       iter_warmup = 200L, iter_sampling = 50L) {
  um <- .lb_cc_methods_arg(methods)
  ca <- tryCatch(.lb_cells_arg(cells, "check_cell()"), error = function(e) e)
  if (inherits(ca, "error")) {
    checks <- .lb_cc_item(1L, "cell id", "fail", conditionMessage(ca),
                          "give a built-in id or a model_entry() (see read_cells())")
    return(.lb_cc_result(if (is.character(cells)) cells[[1L]] else "?", checks, NULL))
  }
  sampler <- list(chains = as.integer(chains), iter_warmup = as.integer(iter_warmup),
                  iter_sampling = as.integer(iter_sampling))
  oldm <- .lb_push_methods(um)
  on.exit(.lb_pop_methods(oldm), add = TRUE)
  old <- .lb_push_cells(ca$entries)
  on.exit(.lb_pop_cells(old), add = TRUE)
  res <- lapply(ca$ids, function(id) .lb_check_one(resolve_model(id), fit, sampler))
  if (length(res) == 1L) return(res[[1L]])
  structure(stats::setNames(res, ca$ids), class = "lb_cell_checks")
}

## The steps of one cell; a step that fails stops the steps after it.
#' @noRd
.lb_check_one <- function(spec, fit, sampler) {
  steps <- list(function() .lb_cc_entry(spec), function() .lb_cc_files(spec))
  if (isTRUE(fit)) steps <- c(steps, list(function() .lb_cc_fit(spec, sampler)))
  checks <- NULL
  for (st in steps) {
    rows <- st()
    checks <- rbind(checks, rows)
    if (any(rows$status == "fail")) break
  }
  ## The method table follows the steps, so an error in it reports as
  ## step 7. The result then has the checks and no method table.
  mt <- tryCatch(.lb_cc_methods(spec), error = function(e) e)
  if (inherits(mt, "error")) {
    fix <- paste0("the method set must resolve; check the method_entry() ",
                  "objects of `methods`")
    checks <- rbind(checks, .lb_cc_item(7L, "method table", "fail",
                                        conditionMessage(mt), fix))
    mt <- NULL
  }
  .lb_cc_result(spec$id, checks, mt)
}

#' @export
as.data.frame.lb_cell_check <- function(x, ...)
  cbind(cell = x$cell, x$checks, stringsAsFactors = FALSE)

#' @export
summary.lb_cell_check <- function(object, ...) {
  s <- object$checks$status
  data.frame(cell = object$cell, ok = isTRUE(object$ok), n_ok = sum(s == "ok"),
             n_warn = sum(s == "warn"), n_fail = sum(s == "fail"),
             methods = if (is.null(object$methods)) NA_integer_
                       else sum(object$methods$available),
             headline = if (is.null(object$methods$headline)) NA_integer_
                        else sum(object$methods$headline),
             stringsAsFactors = FALSE)
}

#' @export
as.data.frame.lb_cell_checks <- function(x, ...)
  do.call(rbind, lapply(x, as.data.frame))

#' @export
summary.lb_cell_checks <- function(object, ...)
  do.call(rbind, lapply(object, summary))

#' @export
print.lb_cell_checks <- function(x, ...) {
  for (r in x) print(r)
  invisible(x)
}

#' @noRd
.lb_cc_result <- function(id, checks, methods) {
  structure(list(cell = id, ok = !any(checks$status == "fail"), checks = checks,
                 methods = methods), class = "lb_cell_check")
}

#' @export
print.lb_cell_check <- function(x, ...) {
  cat(sprintf("check_cell(%s): %s\n", x$cell, if (isTRUE(x$ok)) "OK" else "FAIL"))
  for (i in seq_len(nrow(x$checks))) {
    r <- x$checks[i, ]
    cat(sprintf("  %-4s step %d  %-22s %s\n", toupper(r$status), r$step, r$check, r$message))
    if (!identical(r$status, "ok") && nzchar(r$fix))
      cat(sprintf("                  fix: %s\n", r$fix))
  }
  if (!is.null(x$methods)) {
    m <- x$methods
    hl <- if (is.null(m$headline)) m$available else m$available & m$headline
    cat(sprintf("  methods in headline (%d): %s\n", sum(hl),
                paste(m$method[hl], collapse = ", ")))
    named <- m$available & !hl
    if (any(named))
      cat(sprintf("  available when named (%d): %s\n", sum(named),
                  paste(m$method[named], collapse = ", ")))
    na <- m[!m$available, , drop = FALSE]
    for (i in seq_len(nrow(na)))
      cat(sprintf("    not available: %-22s %s\n", na$method[i], na$reason[i]))
  }
  invisible(x)
}

# ── Steps 3 to 6: compile and short fits (`fit = TRUE`) ────────────────
##
## The comparisons are pure functions (below), so the tests run them
## without Stan. Every log density is evaluated at the same unconstrained
## draws of the short base fit. The evaluation uses the fit object of the
## program and data in question (`ad$log_density()`). The short fit of
## that program only provides the fit object.
##
##   4  lp(full data) - lp(fold 1 held out) = log-likelihood of fold 1
##   5  lp(mixture, mixis = 0) - lp(base)   = a constant
##      lp(mixture, mixis = 1) - lp(mixis 0) = logSumExp_j(-ll_j)
##      lp(alpha copy)         - lp(mixis 0) = logSumExp_j(log a_j - ll_j)
##   6  the integrated log-likelihood has one finite column per fold

## Relative tolerance of the log-density identities. The identities are
## exact in the model; the short fits write 18 significant digits.
LB_CC_TOL <- 1e-6

#' @noRd
.lb_cc_close <- function(x, y, tol = LB_CC_TOL) {
  x <- as.numeric(x); y <- as.numeric(y)
  err <- abs(x - y) / (1 + abs(y))
  list(ok = length(x) == length(y) && all(is.finite(err)) && max(err) <= tol,
       max_err = if (length(err)) max(err) else NA_real_)
}

## `a - b` is the same number on every draw (within `tol`).
#' @noRd
.lb_cc_const_diff <- function(a, b, tol = LB_CC_TOL) {
  d <- as.numeric(a) - as.numeric(b)
  dev <- abs(d - stats::median(d)) / (1 + abs(as.numeric(b)))
  list(ok = all(is.finite(dev)) && max(dev) <= tol,
       max_err = if (length(dev)) max(dev) else NA_real_)
}

## The mixture term at each draw: logSumExp_j(log_alpha_j - ll_j).
#' @noRd
.lb_cc_mix_term <- function(llf, log_alpha = NULL) {
  llf <- as.matrix(llf)
  la <- if (is.null(log_alpha)) rep(0, ncol(llf)) else as.numeric(log_alpha)
  matrixStats::rowLogSumExps(sweep(-llf, 2L, la, "+"))
}

## A test alpha with a different weight on every fold, so a fold order
## that differs between the Stan target and the weights shows.
#' @noRd
.lb_cc_alpha <- function(nf) exp(seq(-1, 1, length.out = nf))

## The rows of one step: `add()` appends a row block, `failed()` reports
## a `fail` row in this step, and `rows()` binds the blocks.
#' @noRd
.lb_cc_acc <- function() {
  out <- list()
  list(add = function(row) out[[length(out) + 1L]] <<- row,
       failed = function()
         any(vapply(out, function(r) any(r$status == "fail"), logical(1))),
       rows = function() do.call(rbind, out))
}

## The compile and short-fit steps. Each step is one function below, and
## the state they share is one environment. A step that produces a
## `fail` row stops the steps after it, because they depend on it.
#' @noRd
.lb_cc_fit <- function(spec, sampler) {
  st <- new.env(parent = emptyenv())
  st$spec <- spec
  st$sampler <- sampler
  st$ad <- adapter_for(spec$class)
  st$data <- st$ad$load_data(spec)
  st$nf <- as.integer(n_folds(spec, st$data))
  st$mode <- spec$adapter_opts$mixis_mode %||% "none"
  st$roles <- spec$programs %||% list()
  out <- NULL
  for (step in list(.lb_cc_fit_compile, .lb_cc_fit_draws,
                    .lb_cc_fit_mixture, .lb_cc_fit_int)) {
    rows <- step(st)
    out <- rbind(out, rows)
    if (!is.null(rows) && any(rows$status == "fail")) break
  }
  out
}

## Step 3: every program compiles.
## The base program as the fits use it: on the brms
## generated-quantities path, the copy with `log_lik`.
#' @noRd
.lb_cc_fit_compile <- function(st) {
  a <- .lb_cc_acc()
  g <- .lb_cc_guard(3L, "program list", function() {
    st$base_src <- st$ad$stan_source(st$spec, "base", st$data)
    st$progs <- c(base = as.character(st$base_src))
    if (!identical(st$mode, "none"))
      st$progs <- c(st$progs, mixis = mixture_target(st$spec)$stan_file)
    for (r in setdiff(names(st$roles), "mixis"))
      st$progs <- c(st$progs,
                    stats::setNames(.lb_cell_path(st$spec, st$roles[[r]]), r))
  }, "every program of the cell needs a readable Stan file")
  if (!is.null(g)) {
    a$add(g)
    return(a$rows())
  }
  progs <- st$progs
  for (k in names(progs))
    a$add(.lb_cc_try(3L, sprintf("compile %s", k), function() {
      compile_model(progs[[k]],
                    include_dir = if (identical(k, "base"))
                      attr(st$base_src, "lb_include_dir"))
      basename(progs[[k]])
    }, "fix the Stan error that the message shows"))
  if (!identical(st$mode, "none"))
    a$add(.lb_cc_try(3L, "compile alpha copy", function() {
      compile_model(.lb_alpha_stan_file(progs[["mixis"]]),
                    include_dir = dirname(progs[["mixis"]]))
      "balanced mixture program"
    }, "the balanced patch of the mixture term must compile"))
  a$rows()
}

## Step 4: a short base fit and one fold.
#' @noRd
.lb_cc_fit_draws <- function(st) {
  a <- .lb_cc_acc()
  ## The short fit: the cell's sampler with the given chains and
  ## iterations, and 18 significant digits so that the identities below
  ## hold to rounding error.
  samp <- sampling_for(st$spec, st$sampler$chains * st$sampler$iter_sampling)
  samp$chains <- st$sampler$chains
  samp$iter_warmup <- st$sampler$iter_warmup
  samp$iter_sampling <- st$sampler$iter_sampling
  samp$sig_figs <- 18L
  st$short <- utils::modifyList(samp, list(chains = 1L, iter_warmup = 50L,
                                           iter_sampling = 20L))
  a$add(.lb_cc_try(4L, "short fit", function() {
    st$full <- st$ad$fit_full(st$spec, rep_id = 1L, sampling = samp,
                              data = st$data)
    sprintf("S = %d", as.integer(st$full$meta$S))
  }, "the base program must sample; see the Stan message"))
  if (a$failed()) return(a$rows())
  n <- as.integer(st$ad$n_obs(st$spec, st$data))
  a$add(.lb_cc_try(4L, "log_lik", function() {
    ll <- st$full$log_lik
    if (is.null(ll) || ncol(ll) != n)
      stop(sprintf("log_lik has %s column(s), the data has %d observations",
                   if (is.null(ll)) "no" else ncol(ll), n))
    bad <- sum(!is.finite(ll))
    if (bad) stop(sprintf("log_lik has %d non-finite value(s)", bad))
    sprintf("%d draw(s) x %d observation(s)", nrow(ll), ncol(ll))
  }, "log_lik must have one finite column per observation"))
  if (a$failed()) return(a$rows())
  g <- .lb_cc_guard(4L, "log density at the draws", function() {
    st$up <- st$ad$unconstrain(st$full)
    idx <- unique(round(seq(1, nrow(st$up),
                            length.out = min(20L, nrow(st$up)))))
    st$up <- st$up[idx, , drop = FALSE]
    st$lp_base <- st$ad$log_density(st$full, st$up)
    st$llf <- .lb_mixis_fold_matrix(st$ad, st$spec, st$full, st$data,
                                    "check_cell",
                                    "short-fit")[idx, , drop = FALSE]
  }, paste0("the program must give its log density and the fold log-lik at ",
            "the unconstrained draws of the fit"))
  if (!is.null(g)) {
    a$add(g)
    return(a$rows())
  }
  a$add(.lb_cc_try(4L, "zero weight", function() {
    fold <- st$ad$fit_fold(st$spec, rep_id = 1L, fold = 1L,
                           sampling = st$short, data = st$data)
    cmp <- .lb_cc_close(st$lp_base - st$ad$log_density(fold, st$up),
                        st$llf[, 1L])
    if (!cmp$ok)
      stop(sprintf(paste0("lp(full) - lp(fold 1 out) is not the log-lik of fold 1 ",
                          "(largest relative error %.3g)"), cmp$max_err))
    sprintf("lp(full) - lp(fold 1 out) = log-lik of fold 1 (error %.1e)", cmp$max_err)
  }, "a weight of 0 must remove exactly the observation's log-lik from the target"))
  if (a$failed()) return(a$rows())
  ## Class brms, generated-quantities path: moment matching runs the
  ## generated quantities again at moved draws; at the draws themselves
  ## they must give the log-likelihood of the fit.
  if (identical(st$spec$class, "brms") && .lb_brms_gq_path(st$spec, st$data))
    a$add(.lb_cc_try(4L, "log_lik at given draws", function() {
      f <- st$ad$log_lik_upars(st$full, fold_obs(st$spec, st$data, 1L))
      cmp <- .lb_cc_close(f(st$up), st$llf[, 1L])
      if (!cmp$ok)
        stop(sprintf(paste0("the generated quantities at the unconstrained draws do not ",
                            "give the log-lik of fold 1 (largest relative error %.3g)"),
                     cmp$max_err))
      sprintf("generated quantities at the draws = log-lik of fold 1 (error %.1e)",
              cmp$max_err)
    }, "the copied likelihood must reproduce log_lik at given draws"))
  a$rows()
}

## Step 5: the mixture program.
#' @noRd
.lb_cc_fit_mixture <- function(st) {
  if (identical(st$mode, "none")) return(NULL)
  a <- .lb_cc_acc()
  g <- .lb_cc_guard(5L, "mixture data", function() {
    st$tgt <- mixture_target(st$spec)
    st$sd0 <- utils::modifyList(st$ad$standata(st$spec, st$data,
                                               train_idx = NULL),
                                st$tgt$standata_patch)
    st$sd0$mixis <- 0L
  }, "the mixture program and its Stan data must be available")
  if (!is.null(g)) {
    a$add(g)
    return(a$rows())
  }
  sd1 <- st$sd0
  sd1$mixis <- 1L
  alpha <- .lb_cc_alpha(st$nf)
  sda <- sd1
  sda$mixis_alpha <- alpha
  ## The short fits only provide the fit object; their draws are not
  ## used. `seed_for()` knows the targets "full", "mix" and fold ids,
  ## so the three fits take fixed offsets from the "mix" seed.
  seed_of <- c(mix0 = 11L, mix1 = 12L, mixa = 13L)
  lp_at <- function(model, sd, label) {
    b <- fit_one_target(model, sd, st$short,
                        seed_for(st$spec, 1L, "mix") + seed_of[[label]],
                        label = sprintf("%s check %s", st$spec$id, label))
    st$ad$log_density(b, st$up)
  }
  m <- NULL
  g <- .lb_cc_guard(5L, "mixture model", function()
    m <<- compile_model(st$tgt$stan_file),
    "the mixture program must compile")
  if (!is.null(g)) {
    a$add(g)
    return(a$rows())
  }
  lp0 <- NULL
  a$add(.lb_cc_try(5L, "mixis = 0", function() {
    lp0 <<- lp_at(m, st$sd0, "mix0")
    cmp <- .lb_cc_const_diff(lp0, st$lp_base)
    if (!cmp$ok)
      stop(sprintf(paste0("with mixis = 0 the mixture program's log density is not the ",
                          "base program's plus a constant (largest deviation %.3g)"),
                   cmp$max_err))
    sprintf("same log density as the base program (deviation %.1e)", cmp$max_err)
  }, "with mixis = 0 the mixture program must have the target of the base program"))
  if (a$failed()) return(a$rows())
  a$add(.lb_cc_try(5L, "mixis = 1", function() {
    cmp <- .lb_cc_close(lp_at(m, sd1, "mix1") - lp0, .lb_cc_mix_term(st$llf))
    if (!cmp$ok)
      stop(sprintf(paste0("the mixis = 1 term is not log_sum_exp(-log_lik) of the folds ",
                          "(largest relative error %.3g)"), cmp$max_err))
    sprintf("term = log_sum_exp(-fold log-lik) (error %.1e)", cmp$max_err)
  }, paste0("with mixis = 1 add target += log_sum_exp(-log_lik) over the folds ",
            "(LOGO: the group sums of log_lik)")))
  if (a$failed()) return(a$rows())
  a$add(.lb_cc_try(5L, "balanced alpha", function() {
    ma <- compile_model(.lb_alpha_stan_file(st$tgt$stan_file),
                        include_dir = dirname(st$tgt$stan_file))
    cmp <- .lb_cc_close(lp_at(ma, sda, "mixa") - lp0,
                        .lb_cc_mix_term(st$llf, log(alpha)))
    if (!cmp$ok)
      stop(sprintf(paste0("the balanced term does not weight fold j by alpha_j ",
                          "(largest relative error %.3g)"), cmp$max_err))
    sprintf("alpha_j weights fold j (error %.1e)", cmp$max_err)
  }, "the j-th element of the mixture term must be fold j"))
  a$rows()
}

## Step 6: the integrate-loo program.
#' @noRd
.lb_cc_fit_int <- function(st) {
  if (!("int" %in% names(st$roles))) return(NULL)
  a <- .lb_cc_acc()
  modes <- if (identical(st$spec$fold_kind, "logo")) st$spec$integration
           else list(NULL)
  for (md in modes)
    a$add(.lb_cc_try(6L, sprintf("intloo %s", md %||% "log_lik"), function() {
      res <- integration_resolve(st$spec, md, "int")
      g <- .lb_integrated_gq(st$ad, st$spec, st$full, res)
      bad <- sum(!is.finite(g))
      if (ncol(g) != st$nf)
        stop(sprintf("%d column(s) for %d fold(s)", ncol(g), st$nf))
      if (bad) stop(sprintf("%d non-finite value(s) in %s", bad, res$variable))
      sprintf("%s: %d draw(s) x %d fold(s), all finite", res$variable, nrow(g),
              ncol(g))
    }, "the integrate-loo program must emit one finite value per fold and draw"))
  a$rows()
}
