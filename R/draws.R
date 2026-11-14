## draws.R --- the draws sidecar of a sweep with `keep_draws = TRUE`.
##
## The per-rep frame keeps one row of summaries per fold. A diagnostic of
## the per-draw values (for example another finite-sample cap of
## `truncgpd_mcse()`) then needs a new sweep. With `keep_draws = TRUE`
## (`--keep-draws`) the sweep also keeps the per-draw values:
##
##   1. `run_task()` stores the record of `.lb_fold_draws()` as the
##      attribute `"draws"` of each fold checkpoint;
##   2. `assemble_per_rep(keep_draws = TRUE)` collects the records of
##      every fold into `<cell>_rep<NNN>_draws.rds`
##      ([draws_sidecar_path()]) before it prunes the checkpoints. If it
##      cannot write the sidecar, it keeps the checkpoints. The per-rep
##      file does not change: the attribute is removed before the folds
##      are bound.
##
## The sidecar holds:
##
##   cell, rep_id, S, n_chains   the rep and the full-fit chain count
##   folds                       1:n_folds
##   log_lik_full                S x n_folds: the held-out log-likelihood
##                               at the full-fit draws (LOO: one
##                               observation; LOGO: the group sum)
##   brute                       NULL, or the `brute` values of each fold:
##     log_lik                   S x n_folds: the held-out log-likelihood
##                               at the fold-refit draws
##     n_chains                  the fold-refit chain counts
##     p_max, p_max_full         the physical bound and the full-data
##                               bound of `truncgpd_mcse()`; the hybrid
##                               bound is `.lb_hybrid_bound(p_max, p_max_full)`
##
## The draws are in the order of the fit, chain after chain. Size per
## rep: 8 S n_folds bytes per matrix (34 MB for 262 folds at S = 16000,
## 128 MB for 1000 folds), twice that with `brute`.

## The record of one fold, from the task memo. The full-fit vector comes
## from `.lb_fold_log_lik()` (memoized cell-level matrix); the `brute`
## part is the memoized `.lb_bf_fold()` result, when `brute` ran in the
## task. The function computes no new fit.
#' @noRd
.lb_fold_draws <- function(ad, spec, full, fold, memo, n_chains) {
  f <- .lb_fold_log_lik(ad, spec, full, fold, memo, who = "keep_draws")
  key <- sprintf("brute_fold%s", format(fold))
  bf <- if (is.environment(memo) && exists(key, envir = memo, inherits = FALSE))
          get(key, envir = memo, inherits = FALSE)
  list(fold = as.integer(fold), n_chains = as.integer(n_chains),
       log_lik_full = as.numeric(f$log_lik),
       brute = if (!is.null(bf))
         list(log_lik = as.numeric(bf$log_lik),
              n_chains = as.integer(bf$n_chains %||% NA_integer_),
              p_max = as.numeric(bf$p_max %||% NA_real_),
              p_max_full = as.numeric(bf$p_max_full %||% NA_real_)))
}

## The sidecar object from the per-fold records `recs` (fold order,
## `NULL` for a fold without draws). NULL and a log line when a record
## is missing, a fold id is out of order, or the draw counts differ.
#' @noRd
.lb_draws_sidecar <- function(recs, spec, rep_id, S) {
  nf <- length(recs)
  why <- function(msg) {
    lb_log("[assemble] %s rep %d: draws sidecar not written, %s", spec$id,
           rep_id, msg)
    NULL
  }
  miss <- which(vapply(recs, is.null, logical(1)))
  if (length(miss))
    return(why(sprintf("%d of %d fold(s) have no draws (fold %d first)",
                       length(miss), nf, miss[[1L]])))
  folds <- vapply(recs, function(r) as.integer(r$fold %||% NA_integer_),
                  integer(1))
  if (!identical(folds, seq_len(nf)))
    return(why("the fold ids of the records are not 1..n_folds"))
  len <- vapply(recs, function(r) length(r$log_lik_full), integer(1))
  if (length(unique(len)) != 1L)
    return(why("the draw counts differ between folds"))
  has_bf <- vapply(recs, function(r) !is.null(r$brute), logical(1))
  brute <- NULL
  if (any(has_bf)) {
    if (!all(has_bf))
      return(why(sprintf("%d of %d fold(s) have no brute-force draws",
                         sum(!has_bf), nf)))
    brute <- list(
      log_lik = do.call(cbind, lapply(recs, function(r) r$brute$log_lik)),
      n_chains = vapply(recs, function(r) r$brute$n_chains, integer(1)),
      p_max = vapply(recs, function(r) r$brute$p_max, numeric(1)),
      p_max_full = vapply(recs, function(r) r$brute$p_max_full, numeric(1)))
  }
  list(cell = spec$id, rep_id = as.integer(rep_id), S = as.integer(S),
       n_chains = recs[[1L]]$n_chains, folds = folds,
       log_lik_full = do.call(cbind, lapply(recs, function(r) r$log_lik_full)),
       brute = brute, created = Sys.time())
}

## Write the draws sidecar of a rep from the `"draws"` records of its
## fold checkpoints (`recs`, fold order). An existing file is replaced:
## the checkpoints are the newer state. Returns TRUE when the sidecar is
## written and FALSE otherwise, with a log line; the caller then keeps
## the checkpoints, which hold the only copy of the draws. A failure is
## not an error, as for the fit-diagnostic sidecar: the per-rep file is
## the result of the sweep and must not depend on the sidecar.
#' @noRd
.lb_write_draws_sidecar <- function(recs, S, out_dir, spec, rep_id) {
  path <- draws_sidecar_path(out_dir, spec, rep_id)
  ok <- tryCatch({
    side <- .lb_draws_sidecar(recs, spec, rep_id, S)
    if (is.null(side)) FALSE else {
      safe_saveRDS(side, path)
      lb_log("[assemble] %s rep %d: draws sidecar, %d fold(s) x %d draws%s -> %s",
             spec$id, rep_id, length(side$folds), nrow(side$log_lik_full),
             if (is.null(side$brute)) "" else " (with brute force)", path)
      TRUE
    }
  }, error = function(e) {
    lb_log("[assemble] %s rep %d: draws sidecar not written (%s)", spec$id,
           rep_id, conditionMessage(e))
    FALSE
  })
  ## A sidecar of an earlier launch does not match these checkpoints. It
  ## is removed, so that a later assembly does not take it as written
  ## and prune the checkpoints.
  if (!isTRUE(ok) && file.exists(path)) {
    unlink(path)
    lb_log("[assemble] %s rep %d: the older draws sidecar was removed; checkpoints kept",
           spec$id, rep_id)
  }
  invisible(ok)
}
