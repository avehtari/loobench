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
##                               at the fold-refit draws; a refit with
##                               fewer draws is padded with NA
##     n_draws                   the draw count of each fold refit (the
##                               first n_draws rows of its column)
##     n_chains                  the fold-refit chain counts (requested)
##     p_max, p_max_full         the physical bound and the full-data
##                               bound of `truncgpd_mcse()`; the hybrid
##                               bound is `.lb_hybrid_bound(p_max, p_max_full)`
##     p_max_soft                TRUE where `p_max` is an estimated
##                               (gaussian, student) bound; NA where the
##                               fold record does not have the field
##                               (a checkpoint of an older launch). A
##                               reader then takes the flag from the
##                               family.
##   int                         NULL, or a list named by integration
##                               mode: S x n_folds, the integrated
##                               held-out log-likelihood at the full-fit
##                               draws (the input of `psis_int_<mode>`
##                               and `psis_mm_int_<mode>`)
##   brute_int                   NULL, or a list named by method id
##                               (`brute_int_<mode>`, `brute_int_la_isc`,
##                               `brute_marg`), each with the fields of
##                               `brute`: the integrated held-out
##                               log-likelihood at the draws of the
##                               method's refit
##
## `psis_int_la_isc` reads the cell-level `isc_log_lik` matrix, not an
## `integrated_log_lik_<mode>` matrix, so the sidecar does not keep its
## input.
##
## The draws are in the order of the fit, chain after chain. Size per
## rep: 8 S n_folds bytes per matrix (34 MB for 262 folds at S = 16000,
## 128 MB for 1000 folds), one matrix more for each `brute`, `int` and
## `brute_int` entry. Example: a LOO cell with 1000 folds at S = 16000
## and three `int` modes keeps 4 matrices, 512 MB per rep before
## compression.

## The record of one fold, from the task memo. The full-fit vector comes
## from `.lb_fold_log_lik()` (memoized cell-level matrix); the `brute`
## part is the memoized `.lb_bf_fold()` result, when `brute` ran in the
## task. `int` holds the fold column of each memoized
## `integrated_log_lik_<mode>` matrix, and `brute_int` the records of
## [.lb_memo_draws_record()]. The function computes no new fit.
#' @noRd
.lb_fold_draws <- function(ad, spec, full, fold, memo, n_chains) {
  f <- .lb_fold_log_lik(ad, spec, full, fold, memo, who = "keep_draws")
  fold <- as.integer(fold)
  key <- sprintf("brute_fold%d", fold)
  bf <- if (is.environment(memo) && exists(key, envir = memo, inherits = FALSE))
          get(key, envir = memo, inherits = FALSE)
  keys <- if (is.environment(memo)) ls(memo, all.names = TRUE) else character(0)
  ik <- grep("^integrated_log_lik_", keys, value = TRUE)
  int <- lapply(ik, function(k) {
    m <- get(k, envir = memo, inherits = FALSE)
    if (is.matrix(m) && ncol(m) >= fold) as.numeric(m[, fold])
  })
  names(int) <- sub("^integrated_log_lik_", "", ik)
  int <- Filter(Negate(is.null), int)
  pat <- sprintf("^draws_(.+)_fold%d$", fold)
  bk <- grep(pat, keys, value = TRUE)
  brute_int <- lapply(bk, function(k) get(k, envir = memo, inherits = FALSE))
  names(brute_int) <- sub(pat, "\\1", bk)
  list(fold = fold, n_chains = as.integer(n_chains),
       log_lik_full = as.numeric(f$log_lik),
       brute = if (!is.null(bf))
         list(log_lik = as.numeric(bf$log_lik),
              n_chains = as.integer(bf$n_chains %||% NA_integer_),
              p_max = as.numeric(bf$p_max %||% NA_real_),
              p_max_full = as.numeric(bf$p_max_full %||% NA_real_),
              p_max_soft = as.logical(bf$p_max_soft %||% NA)),
       int = if (length(int)) int,
       brute_int = if (length(brute_int)) brute_int)
}

## Keep the per-draw input of an integrated brute-force method in the
## memo, under `draws_<id>_fold<f>`, for [.lb_fold_draws()]. The fields
## are those of the `brute` part of the record. The estimators write the
## entry also without `keep_draws`; `memo_purge_fold()` removes it with
## the other entries of the fold, so `run_task()` keeps one per fold at
## most. A caller that reuses one memo over many folds without the purge
## keeps one S-vector per fold.
#' @noRd
.lb_memo_draws_record <- function(memo, id, fold, log_lik, n_chains,
                                  p_max = Inf, p_max_full = NA_real_,
                                  p_max_soft = FALSE) {
  if (!is.environment(memo)) return(invisible(NULL))
  assign(sprintf("draws_%s_fold%d", id, as.integer(fold)),
         list(log_lik = as.numeric(log_lik), n_chains = as.integer(n_chains),
              p_max = as.numeric(p_max), p_max_full = as.numeric(p_max_full),
              p_max_soft = isTRUE(p_max_soft)),
         envir = memo)
  invisible(NULL)
}

## The sidecar object from the per-fold records `recs` (fold order,
## `NULL` for a fold without draws). NULL and a log line when a record
## is missing, a fold id is out of order, or the draw counts of
## `log_lik_full` differ. An incomplete `int` or `brute_int` entry is
## left out (log line) and does not stop the sidecar. The refit blocks
## (`brute`, `brute_int`) are padded with NA; `n_draws` gives the count.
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
  ## A refit can have fewer draws than the others (a chain that failed),
  ## while `n_chains` is the requested count. `cbind()` would recycle the
  ## shorter vector, so the refit blocks are padded with NA to the longest
  ## vector, and `n_draws` holds the count of each fold. The draws of a
  ## fold are its first `n_draws` rows.
  same_len <- function(vs, n = length(vs[[1L]]))
    all(vapply(vs, length, integer(1)) == n)
  bind_bf <- function(parts) {
    vs <- lapply(parts, function(b) as.numeric(b$log_lik))
    n <- vapply(vs, length, integer(1))
    list(log_lik = vapply(vs, function(v) c(v, rep(NA_real_, max(n) - length(v))),
                          numeric(max(n))),
         n_draws = n,
         n_chains = vapply(parts, function(b) as.integer(b$n_chains), integer(1)),
         p_max = vapply(parts, function(b) as.numeric(b$p_max), numeric(1)),
         p_max_full = vapply(parts, function(b) as.numeric(b$p_max_full), numeric(1)),
         p_max_soft = vapply(parts, function(b) as.logical(b$p_max_soft %||% NA)[1L],
                             logical(1)))
  }
  has_bf <- vapply(recs, function(r) !is.null(r$brute), logical(1))
  brute <- NULL
  if (any(has_bf)) {
    if (!all(has_bf))
      return(why(sprintf("%d of %d fold(s) have no brute-force draws",
                         sum(!has_bf), nf)))
    brute <- bind_bf(lapply(recs, function(r) r$brute))
  }
  ## `int` and `brute_int`: an entry that is not in every fold is left out
  ## with a log line; the other blocks are kept. Such an entry comes from
  ## a resume over checkpoints of an earlier launch that did not keep it.
  ## An `int` matrix comes from the full fit, so its draw count is that of
  ## `log_lik_full`; an entry with another count is left out too.
  entry <- function(part, id, n = NULL) {
    vs <- lapply(recs, function(r) {
      e <- r[[part]][[id]]
      if (identical(part, "brute_int")) e$log_lik else e
    })
    nm <- sprintf("%s %s", part, id)
    if (any(vapply(vs, is.null, logical(1)))) {
      lb_log("[assemble] %s rep %d: draws sidecar without %s (missing in %d of %d fold(s))",
             spec$id, rep_id, nm, sum(vapply(vs, is.null, logical(1))), nf)
      return(NULL)
    }
    if (!is.null(n) && !same_len(vs, n)) {
      lb_log("[assemble] %s rep %d: draws sidecar without %s (draw counts differ)",
             spec$id, rep_id, nm)
      return(NULL)
    }
    if (identical(part, "brute_int"))
      bind_bf(lapply(recs, function(r) r$brute_int[[id]]))
    else do.call(cbind, vs)
  }
  ids <- function(part) sort(unique(unlist(lapply(recs, function(r) names(r[[part]])))))
  collect <- function(part, n = NULL) {
    out <- stats::setNames(lapply(ids(part), function(id) entry(part, id, n)),
                           ids(part))
    out <- Filter(Negate(is.null), out)
    if (length(out)) out
  }
  list(cell = spec$id, rep_id = as.integer(rep_id), S = as.integer(S),
       n_chains = recs[[1L]]$n_chains, folds = folds,
       log_lik_full = do.call(cbind, lapply(recs, function(r) r$log_lik_full)),
       brute = brute, int = collect("int", n = len[[1L]]),
       brute_int = collect("brute_int"), created = Sys.time())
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
      extra <- c(if (!is.null(side$brute)) "brute",
                 if (length(side$int)) sprintf("int_%s", names(side$int)),
                 names(side$brute_int))
      lb_log("[assemble] %s rep %d: draws sidecar, %d fold(s) x %d draws%s -> %s",
             spec$id, rep_id, length(side$folds), nrow(side$log_lik_full),
             if (length(extra)) sprintf(" (with %s)", paste(extra, collapse = ", "))
             else "", path)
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
