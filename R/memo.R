## memo.R --- the per-fold cache the estimators of one fold share.
##
## Every estimator takes a `memo` and reads its shared intermediates
## through it. The fold's data load, log-likelihood extraction, fold
## refit, mixture fit and moment-matching run happen once per fold, not
## once per method. For example, `brute` and `brute_mm` share one refit
## of the training set.
##
## The memo is an environment. R copies a list passed to an estimator,
## so a value cached inside one estimator is not visible to the next.

# ── Constructor ────────────────────────────────────────────────────────

#' Create an empty memo
#'
#' The cache `run_task()` builds once per fold and gives to every
#' estimator of that fold.
#'
#' @return An empty environment with no parent scope, so a lookup cannot
#'   find the caller's variables.
#' @export
#' @examples
#' m <- memo_new()
#' memo_has(m, "log_lik")
memo_new <- function() new.env(parent = emptyenv())

# ── Accessors ──────────────────────────────────────────────────────────

#' Is a key cached?
#'
#' @param memo A [memo_new()] environment, or `NULL` (no cache: always
#'   `FALSE`).
#' @param key Cache key, a single string.
#' @return `TRUE` or `FALSE`.
#' @export
#' @examples
#' m <- memo_new()
#' memo_get(m, "x", function() 1)
#' memo_has(m, "x")
memo_has <- function(memo, key) {
  if (is.null(memo)) return(FALSE)
  .lb_memo_check(memo, key)
  exists(key, envir = memo, inherits = FALSE)
}

#' Cached value, computed on first use
#'
#' Returns the value stored under `key`. On the first call it evaluates
#' `compute()` and stores the result, including when that result is
#' `NULL`: an environment stores `NULL` as a value, so a cell whose Stan
#' program emits no `log_lik` is computed once, not once per method.
#'
#' `memo = NULL` disables the cache and evaluates `compute()` every
#' time. That is the documented way to call an estimator outside
#' `run_task()`.
#'
#' @inheritParams memo_has
#' @param compute A function of no arguments, evaluated at most once.
#' @return The cached value.
#' @export
#' @examples
#' m <- memo_new()
#' memo_get(m, "data", function() list(n = 3))
#' memo_get(m, "data", function() stop("not reached"))
memo_get <- function(memo, key, compute) {
  if (!is.function(compute))
    stop("memo_get(): `compute` must be a function of no arguments")
  if (is.null(memo)) return(compute())
  .lb_memo_check(memo, key)
  if (exists(key, envir = memo, inherits = FALSE))
    return(get(key, envir = memo, inherits = FALSE))
  value <- compute()
  assign(key, value, envir = memo)
  value
}

#' Drop the entries of one fold
#'
#' `run_task()` builds one memo per task. Every per-fold estimator
#' keys its intermediates by the fold id: `fold_refit_<f>`,
#' `bridge_fold<f>_ij<b>_d<b>`, `brute_fold<f>`,
#' `brute_mm_fold<f>_...`, `psis_mm_fold<f>_...`,
#' `psis_mm_int_<mode>_fold<f>_...`, `marginal_fit_fold<f>`,
#' `marginal_logml_fold<f>`, `marginal_logml_full_fold<f>`,
#' `draws_<id>_fold<f>`.
#' A fold refit at `S = 16000` is a `CmdStanMCMC` object with its
#' draws, and the bridge intermediates of the same fold are of the same
#' size. When kept for every fold of a 97-fold task, they use all memory
#' of a 16G daemon after 4 to 7 folds (`OUT_OF_MEMORY`).
#' The worker calls this after it has written the fold's checkpoint.
#'
#' Cell-level entries (`data`, `log_lik`, `isc_log_lik`, `intpsis_fit`,
#' `marginal_fit_full`, `psis_pilot_elpd`,
#' `integrated_log_lik_*`,
#' `mixis_core*`, `mixis_k_common*`, `mixis_ess_u*`, `mixture_fit*`)
#' carry no fold id and stay.
#'
#' @inheritParams memo_has
#' @param fold The fold id, a single integer.
#' @return The removed keys, invisibly.
#' @export
#' @examples
#' m <- memo_new()
#' memo_get(m, "data", function() 1)
#' memo_get(m, "fold_refit_3", function() 2)
#' memo_get(m, "bridge_fold3_ij0_d0", function() 3)
#' memo_get(m, "bridge_fold31_ij0_d0", function() 4)
#' memo_purge_fold(m, 3L)
#' ls(m)
memo_purge_fold <- function(memo, fold) {
  if (is.null(memo)) return(invisible(character(0)))
  if (!is.environment(memo))
    stop(sprintf("memo: expected an environment from memo_new(), got %s",
                 paste(class(memo), collapse = "/")))
  f <- suppressWarnings(as.integer(fold))
  if (length(f) != 1L || is.na(f))
    stop("memo_purge_fold(): `fold` must be a single integer")
  keys <- ls(memo, all.names = TRUE)
  hit <- keys[grepl(sprintf("^fold_refit_%d$", f), keys) |
              grepl(sprintf("fold%d(_|$)", f), keys)]
  if (length(hit)) rm(list = hit, envir = memo)
  invisible(hit)
}

#' @noRd
.lb_memo_check <- function(memo, key) {
  if (!is.environment(memo))
    stop(sprintf("memo: expected an environment from memo_new(), got %s",
                 paste(class(memo), collapse = "/")))
  if (!is.character(key) || length(key) != 1L || !nzchar(key))
    stop("memo: `key` must be a single non-empty string")
  invisible(TRUE)
}
