## worker.R --- the one worker. One task is one (cell, rep, fold batch).
##
## A class or mode difference is a registry field, and a runtime option
## is an entry of the `runtime` list.
##
## The purity criterion (enforced by
## `tests/testthat/test-worker-purity.R`): this file must not branch on
## the cell id, on a model family, on a model name or on the fold kind,
## and it must not read the process environment. Each such branch is an
## undeclared registry field. Runtime options arrive in `runtime`; the
## environment is read once, in `R/config.R`.
##
## What the worker persists, and where:
##
##   fold checkpoint  <out_dir>/<cell>_rep<NNN>_folds/fold<NNNN>.rds  1 row
##   IJ sidecar       <out_dir>/<cell>_rep<NNN>_ij.rds                1 list
##   per-rep file     <out_dir>/<cell>_rep<NNN>.rds    (assemble_per_rep)
##
## A fold in which any method failed persists nothing. A persisted error
## row would make the next attempt find the checkpoint and skip the
## fold, and the rep would carry the error row for the rest of the sweep.

# ── Runtime options ────────────────────────────────────────────────────

#' Walltime-guard defaults
#'
#' The `runtime$wallguard` options of [run_task()]. `margin` multiplies
#' the fold wall-time estimate of the task; `buffer_sec` is added to it.
#'
#' Two fields exist for the first fold of a task, which has no measured
#' fold wall time of its own:
#'
#' * `prior_sec` is the fold wall-time estimate used until this task has
#'   timed a fold. With `0`, the default, the first fold is guarded by
#'   `buffer_sec` alone. A sweep whose per-fold wall time is known from a
#'   smoke test sets it. A new daemon then declines a task that it
#'   cannot finish, and SIGKILL does not stop it in the middle of
#'   fold 1.
#' * `always_accept_frac` is the anti-deadlock rule that makes
#'   `prior_sec` safe to raise. A daemon that still has at least this
#'   fraction of its own allocation (`runtime$time`) left never declines
#'   its first fold: no daemon of the pool has more time, so every
#'   daemon would decline the fold. Set to `0` to disable.
#'
#' @format Named list with `enabled`, `margin`, `buffer_sec`,
#'   `prior_sec` and `always_accept_frac`.
#' @export
LB_WALLGUARD_DEFAULTS <- list(enabled = TRUE, margin = 1.25, buffer_sec = 300,
                              prior_sec = 0, always_accept_frac = 0.8)

## One non-negative finite number from a user-supplied option, or the
## package default of that field.
#' @noRd
.lb_wg_num <- function(x, field, min = 0) {
  v <- suppressWarnings(as.numeric(x))
  if (length(v) != 1L || !is.finite(v) || v < min)
    return(as.numeric(LB_WALLGUARD_DEFAULTS[[field]]))
  v
}

#' @noRd
.lb_wallguard_opts <- function(runtime) {
  ## `[["wallguard"]]`, never `$wallguard`. `$` partial-matches on a
  ## list, so `runtime$wallguard` returns the `wallguard_selfcancel`
  ## flag that `R/master.R::run_task_on_daemon()` puts in the same
  ## runtime list. `modifyList()` then stops with "is.list(val) is not
  ## TRUE" on every task of every SLURM sweep.
  wg <- utils::modifyList(LB_WALLGUARD_DEFAULTS,
                          (runtime %||% list())[["wallguard"]] %||% list())
  list(enabled = isTRUE(wg$enabled),
       margin = .lb_wg_num(wg$margin, "margin", min = 1),
       buffer_sec = .lb_wg_num(wg$buffer_sec, "buffer_sec"),
       prior_sec = .lb_wg_num(wg$prior_sec, "prior_sec"),
       always_accept_frac = .lb_wg_num(wg$always_accept_frac,
                                       "always_accept_frac"))
}

## Seconds of the daemon's own SLURM allocation, from `runtime$time`
## ("HH:MM:SS", the `--time` of the sbatch preamble). `NA_real_` when the
## master sent no walltime, which disables the `always_accept_frac` rule.
#' @noRd
.lb_runtime_walltime_sec <- function(runtime) {
  runtime <- runtime %||% list()
  v <- runtime$time %||% runtime$walltime
  if (is.null(v) || !length(v)) return(NA_real_)
  tryCatch(.lb_walltime_ms(v) / 1000, error = function(e) NA_real_)
}

## Epoch seconds from a POSIXct, a number, or an ISO-8601 string.
#' @noRd
.lb_epoch <- function(x) {
  if (is.null(x) || !length(x)) return(NA_real_)
  x <- x[[1L]]
  if (inherits(x, "POSIXt")) return(as.numeric(x))
  v <- suppressWarnings(as.numeric(x))
  if (is.finite(v)) return(v)
  v <- suppressWarnings(as.numeric(as.POSIXct(as.character(x),
                                              format = "%Y-%m-%dT%H:%M:%S")))
  if (is.finite(v)) v else NA_real_
}

#' Seconds of SLURM walltime left, or `NA_real_` outside SLURM
#'
#' Resolution chain, from `runtime` entries (the worker does not read
#' the environment):
#'
#' 1. `runtime$slurm_end_time`: epoch seconds, a `POSIXct`, or an
#'    ISO-8601 string. The master reads the job end time once and sends
#'    it to the daemon, so no daemon calls `squeue` in a loop.
#' 2. one `squeue -h -j <runtime$slurm_job_id> -o %e` call.
#' 3. `NA_real_`: no job id, no `squeue`, or an unparseable answer. A
#'    non-finite result disables the guard: a daemon that cannot read
#'    its job end time accepts the task.
#'
#' @param runtime The `runtime` list of [run_task()].
#' @param now Reference time; only the tests pass it.
#' @return Seconds until the SLURM job ends, or `NA_real_`.
#' @noRd
.lb_slurm_time_left <- function(runtime = list(), now = Sys.time()) {
  runtime <- runtime %||% list()
  end <- .lb_epoch(runtime$slurm_end_time)
  if (is.finite(end)) return(end - as.numeric(now))
  jid <- runtime$slurm_job_id
  if (is.null(jid) || !length(jid) || !nzchar(as.character(jid)[1L]))
    return(NA_real_)
  ## Through the per-process cache, never a `squeue` per fold: a master
  ## that passes only the job id (no end time) must not make every fold
  ## query the SLURM controller.
  end <- daemon_end_time(job_id = as.character(jid)[1L])
  if (is.finite(end)) end - as.numeric(now) else NA_real_
}

## The decline decision, as a reason string or NULL (accept).
##
## `walls` holds the fold wall times of this task, so the estimate of the
## next fold is the running mean of the folds already done. The first
## fold is guarded by `wg$prior_sec` (0 by default) plus `buffer_sec`.
## Thus a task that starts with no time left declines before it fits
## anything.
##
## The fresh-daemon rule. A task carries no fold history across the
## daemon boundary: every task starts with `walls = numeric(0)`, so
## every first fold is judged on the prior alone. If that prior exceeded
## the walltime of a new daemon, every daemon of the pool would decline
## every task. The master would requeue each one `REQUEUE_MAX_TRIES`
## times per attempt, and the sweep would use all `MAX_ATTEMPTS`
## without computing one fold. The guard therefore never declines the
## first fold of a daemon that still holds at least
## `always_accept_frac` of its own allocation: there is no daemon with
## more time to send the task to. With the default `prior_sec = 0` this
## rule has no effect (the estimate is 300 s). It prevents the deadlock
## when a sweep sets a nonzero per-fold prior.
#' @noRd
.lb_wallguard_reason <- function(wg, walls, runtime, now = Sys.time()) {
  if (!isTRUE(wg$enabled)) return(NULL)
  left <- .lb_slurm_time_left(runtime, now)
  if (!is.finite(left)) return(NULL)
  fresh <- !length(walls)
  mean_wall <- if (fresh) wg$prior_sec else mean(walls)
  est <- wg$margin * mean_wall + wg$buffer_sec
  if (left >= est) return(NULL)
  if (fresh && wg$always_accept_frac > 0) {
    total <- .lb_runtime_walltime_sec(runtime)
    if (is.finite(total) && total > 0 &&
        left >= wg$always_accept_frac * total)
      return(NULL)
  }
  sprintf(paste0("%.0f s walltime left < %.0f s needed (%s fold %.0f s ",
                 "x %.2f + %.0f s buffer; %d fold(s) timed)"),
          left, est, if (fresh) "prior" else "mean", mean_wall, wg$margin,
          wg$buffer_sec, length(walls))
}

#' @noRd
.lb_condition <- function(class, message, ...) {
  structure(c(list(message = message, call = NULL), list(...)),
            class = c(class, "error", "condition"))
}

# ── Task set-up ────────────────────────────────────────────────────────

## The registry entries of the task, with the two runtime overrides
## applied. `runtime$estimators` and `runtime$config` are documented on
## [run_task()]; the first is test-only, the second is how the CLI turns
## a method parameter on without editing the registry.
#' @noRd
.lb_task_entries <- function(ids, runtime) {
  runtime <- runtime %||% list()
  est_ovr <- runtime$estimators %||% list()
  cfg_ovr <- runtime$config %||% list()
  if (!is.list(est_ovr) || !is.list(cfg_ovr))
    stop("run_task(): runtime$estimators and runtime$config must be lists")
  out <- lapply(ids, function(id) {
    e <- .lb_find_method(id)
    fn <- est_ovr[[id]]
    if (!is.null(fn)) {
      if (!is.function(fn))
        stop(sprintf("run_task(): runtime$estimators$%s is not a function", id))
      e$estimate <- fn
    }
    cf <- cfg_ovr[[id]]
    if (!is.null(cf)) {
      if (!is.list(cf))
        stop(sprintf("run_task(): runtime$config$%s is not a list", id))
      e$config <- utils::modifyList(e$config %||% list(), cf)
    }
    e
  })
  names(out) <- ids
  out
}

## `runtime$adapter` is the test-only injection point: it replaces
## `adapter_for(spec$class)` so the worker can be tested without
## CmdStan. Production callers never set it.
#' @noRd
.lb_task_adapter <- function(spec, runtime) {
  ad <- (runtime %||% list())$adapter
  if (is.null(ad)) return(adapter_for(spec$class))
  if (!is.list(ad) || !is.function(ad$fit_full) || !is.function(ad$load_data))
    stop("run_task(): runtime$adapter must be an adapter list (see adapter_base())")
  ad
}

## A method needs every fold of the rep in one task when it declares
## `"all_folds"`, and when its configuration asks for the covariance-aware
## IJ cell total: that total sums a length-S influence vector per fold
## before squaring, so a subset gives a plausible number with no visible
## sign that it is wrong (`.lb_ij_fold_terms()`, `R/est_bridge.R`).
#' @noRd
.lb_needs_all_folds <- function(entry) {
  "all_folds" %in% (entry$needs %||% character(0)) ||
    isTRUE((entry$config %||% list())$ij_mcse)
}

#' @noRd
.lb_check_fold_set <- function(fold_set, nf, spec) {
  fs <- suppressWarnings(as.integer(fold_set))
  if (!length(fs) || anyNA(fs))
    stop(sprintf("run_task(%s): fold_set must be a non-empty integer vector",
                 spec$id))
  if (anyDuplicated(fs))
    stop(sprintf("run_task(%s): fold_set has duplicate fold(s): %s", spec$id,
                 paste(unique(fs[duplicated(fs)]), collapse = ", ")))
  bad <- fs[fs < 1L | fs > nf]
  if (length(bad))
    stop(sprintf("run_task(%s): fold(s) %s outside 1:%d", spec$id,
                 paste(bad, collapse = ", "), nf))
  fs
}

## Post-warmup draw count of this task, for the `S` key column. The
## sampler settings are authoritative (the master derived them from the
## `--S` of the sweep); a bundle without them uses its own meta.
#' @noRd
.lb_task_S <- function(full, sampling) {
  s <- sampling %||% list()
  v <- suppressWarnings(as.integer(s$chains) * as.integer(s$iter_sampling))
  if (length(v) == 1L && !is.na(v) && v > 0L) return(v)
  v <- suppressWarnings(as.integer((full$meta %||% list())$S))
  if (length(v) == 1L && !is.na(v)) return(v)
  NA_integer_
}

## `fit_mix_init_kind` is NA unless this task ran a mixture fit. Two
## places hold one: the memo, which is the documented injection point of
## `.lb_mixis_fit()`, and the process-level rep cache, which normally
## holds the fit (slots `mix:<cell>` and `mix_bal:<cell>`,
## `R/adapter_integrated.R`). The slot prefix is the key, not the cell.
#' @noRd
.lb_mix_init_kind <- function(memo) {
  for (key in c("mixture_fit", "mixture_fit_bal")) {
    if (!memo_has(memo, key)) next
    init <- memo_get(memo, key, function() NULL)$diag$init_kind
    if (!is.null(init) && length(init)) return(as.character(init)[1L])
  }
  for (slot in ls(.lb_rep_fit_cache, all.names = TRUE)) {
    if (!grepl("^mix(_bal)?:", slot)) next
    hit <- get0(slot, envir = .lb_rep_fit_cache, inherits = FALSE)
    init <- hit$value$diag$init_kind
    if (!is.null(init) && length(init)) return(as.character(init)[1L])
  }
  NA_character_
}

## [KEY_COLUMNS] for one fold, in registry order.
#' @noRd
.lb_key_row <- function(spec, rep_id, fold, S, full, memo) {
  d <- full$diag %||% list()
  data.frame(cell = spec$id,
             rep_id = as.integer(rep_id),
             fold = as.integer(fold),
             S = as.integer(S),
             fit_full_n_divergent = as.integer(d$n_divergent %||% NA_integer_),
             fit_full_n_max_treedepth =
               as.integer(d$n_max_treedepth %||% NA_integer_),
             fit_full_min_ebfmi = as.numeric(d$min_ebfmi %||% NA_real_),
             fit_full_init_kind = as.character(d$init_kind %||% NA_character_),
             fit_mix_init_kind = .lb_mix_init_kind(memo),
             stringsAsFactors = FALSE)
}

## Check the result of a user method against its contract: a named list
## whose names are exactly the `columns` of the entry, in order. The
## message names the method, the names it returns and the contract. The
## caller runs this inside the `tryCatch()` of the method, so a wrong
## name set fails the fold, as an error of the estimator does:
## `run_task()` writes no checkpoint for the fold, continues with the
## next fold and fails after its last fold.
#' @noRd
.lb_check_user_out <- function(out, entry) {
  got <- if (is.list(out)) names(out) else NULL
  if (identical(as.character(got), as.character(entry$columns))) return(invisible(out))
  stop(sprintf(paste0("method %s returned the name(s) %s; an estimator returns ",
                      "a named list of scalars whose names are exactly its ",
                      "columns (%s), in order"),
               entry$id, if (length(got)) paste(got, collapse = ", ") else "none",
               paste(entry$columns, collapse = ", ")), call. = FALSE)
}

## Every method of one fold, each in its own tryCatch. One failing method
## must not hide the other nine: the loop records and continues, and the
## caller decides what to do with `errors` (`run_task()` writes no
## checkpoint for the fold, continues with the next fold and fails the
## task after its last fold).
#' @noRd
.lb_fold_rows <- function(entries, ad, spec, full, fold, rep_id, sampling,
                          memo) {
  rows <- list()
  errors <- list()
  for (id in names(entries)) {
    e <- entries[[id]]
    out <- tryCatch({
      r <- e$estimate(ad, spec, full, fold, e$config, rep_id, sampling, memo)
      ## Check a user method here, before the fold checkpoint: a wrong
      ## name set would reach the per-rep file and the audit as a
      ## missing or an unknown column. A built-in estimator checks
      ## itself (`.lb_assert_columns()`).
      if (is.null(METHOD_REGISTRY[[id]])) .lb_check_user_out(r, e)
      r
    }, error = function(err)
         .lb_condition("lb_method_error", conditionMessage(err)))
    if (inherits(out, "lb_method_error")) {
      lb_log("[task] %s rep %d fold %d %s: %s", spec$id, as.integer(rep_id),
             as.integer(fold), id, conditionMessage(out))
      errors[[length(errors) + 1L]] <- list(fold = as.integer(fold),
                                            method = id,
                                            message = conditionMessage(out))
      next
    }
    rows[[id]] <- out
  }
  list(rows = rows, errors = errors)
}

# ── The rep-level IJ total ─────────────────────────────────────────────

## The assembly half of the covariance-aware IJ cell-total MCSE. The
## per-fold half is `.lb_ij_fold_terms()`
## in `R/est_bridge.R`, which documents this step:
##
##   psi    <- Reduce(`+`, lapply(terms, `[[`, "L2"))
##   shared <- sum(psi^2) / reff(psi, n_chains_full)
##   refit  <- sum(vapply(terms, `[[`, numeric(1), "l1ss"))
##   total  <- sqrt(shared + refit)
##
## It refuses a partial total. `ij_total_mcse` is `NA_real_` unless every
## fold of the rep contributed a term of the same length; the record
## keeps `n_fold_ij` and `complete` so the audit sees why. A total built
## from a subset is a plausible number with no visible sign that it is
## wrong.
#' @noRd
.lb_ij_total_from_terms <- function(terms, n_folds, n_chains_full = 1L) {
  terms <- Filter(function(t) !is.null(t) && !is.null(t$L2), terms)
  rec <- list(n_folds = as.integer(n_folds), n_fold_ij = length(terms),
              n_draws = NA_integer_, ij_total_mcse = NA_real_,
              complete = FALSE, note = NA_character_)
  if (!length(terms)) {
    rec$note <- "no fold attached IJ terms"
    return(rec)
  }
  lens <- vapply(terms, function(t) length(t$L2), integer(1))
  rec$n_draws <- as.integer(lens[[1L]])
  if (length(unique(lens)) != 1L) {
    rec$note <- sprintf("fold influence lengths differ: %s",
                        paste(sort(unique(lens)), collapse = ", "))
    return(rec)
  }
  if (length(terms) != as.integer(n_folds)) {
    rec$note <- sprintf("%d of %d folds attached IJ terms", length(terms),
                        as.integer(n_folds))
    return(rec)
  }
  psi <- Reduce(`+`, lapply(terms, `[[`, "L2"))
  rpsi <- .lb_ij_reff(psi, n_chains_full)
  shared <- if (is.finite(rpsi) && rpsi > 0) sum(psi^2) / rpsi else sum(psi^2)
  refit <- sum(vapply(terms, function(t) as.numeric(t$l1ss), numeric(1)))
  rec$ij_total_mcse <- sqrt(shared + refit)
  rec$complete <- TRUE
  rec$note <- if (is.finite(rpsi) && rpsi > 0) "r_eff corrected"
              else "r_eff unavailable, uncorrected"
  rec
}

## The sidecar object: one record per method that attached terms.
## `harvest` is keyed by fold; each element is the `"ij_terms"` attribute
## of that fold's bound row, a list keyed by method id
## ([bind_method_rows()]).
#' @noRd
.lb_ij_sidecar <- function(harvest, spec, rep_id, S, n_folds, folds,
                           n_chains_full) {
  ids <- unique(unlist(lapply(harvest, names), use.names = FALSE))
  recs <- lapply(ids, function(id) {
    terms <- lapply(harvest, function(h) h[[id]])
    c(list(method = id),
      .lb_ij_total_from_terms(terms, n_folds, n_chains_full))
  })
  names(recs) <- ids
  list(cell = spec$id, rep_id = as.integer(rep_id), S = as.integer(S),
       n_folds = as.integer(n_folds), folds = as.integer(folds),
       n_chains_full = as.integer(n_chains_full), terms = recs,
       created = Sys.time())
}

## One line for the per-method error records of `.lb_fold_rows()`: the
## first `max_n` records, each message cut to `width` characters. The
## master copies the task error into its log, so the line stays short.
#' @noRd
.lb_error_summary <- function(errors, max_n = 3L, width = 200L) {
  txt <- vapply(errors, function(e)
    sprintf("fold %d %s: %s", as.integer(e$fold), e$method,
            substr(e$message, 1L, width)), character(1))
  if (length(txt) > max_n)
    txt <- c(txt[seq_len(max_n)], sprintf("%d more", length(txt) - max_n))
  paste(txt, collapse = "; ")
}

## "2, 5, 9" for a few fold ids; the first `max_n` and a count beyond.
#' @noRd
.lb_fold_list <- function(folds, max_n = 10L) {
  folds <- as.integer(folds)
  if (length(folds) <= max_n) return(paste(folds, collapse = ", "))
  sprintf("%s, ... (%d more)", paste(folds[seq_len(max_n)], collapse = ", "),
          length(folds) - max_n)
}

# ── The task ───────────────────────────────────────────────────────────

#' Run one task: one rep, one batch of folds, every selected method
#'
#' The one worker of the package. A task is
#' `(cell, rep_id, fold_set)`: the master partitions the folds with
#' [partition_folds()] and never mixes reps in a task, so this function
#' runs the full fit once and shares it, plus one memo, with every fold
#' of the batch.
#'
#' # What it persists
#'
#' One checkpoint per fold, [fold_ckpt_path()], written with
#' [safe_saveRDS()]. Nothing else. A fold in which any method raised is
#' not written: the error is logged as
#' `[task] <cell> rep <r> fold <f> <id>: <msg>`, and the task continues
#' with the next fold, so one failed fold does not cost the folds after
#' it. After the last fold, a task with a failed fold stops with a
#' condition of class `lb_task_error` (fields `fold`, the first failed
#' fold, `folds_failed`, `folds_done`, `folds_skipped` and `errors`), so
#' the master counts one failure and requeues the folds that have no
#' checkpoint. A resume would skip a persisted error row, and the rep
#' would keep that error row for the rest of the sweep.
#'
#' [assert_schema()] runs after the save and never stops
#' (`R/schema.R`): a check before the save can discard a good rep.
#'
#' # Resume
#'
#' A fold whose checkpoint exists and passes [check_schema()] is skipped,
#' and its `"ij_terms"` attribute is harvested from the stored frame, so
#' a resumed task can still complete the rep-level IJ total.
#'
#' # The IJ sidecar
#'
#' When any selected method needs every fold of the rep (`needs` contains
#' `"all_folds"`, or its `config$ij_mcse` is `TRUE`), `fold_set` must
#' cover the whole rep; a partial set is an error, raised before the full
#' fit. After the loop the per-fold IJ terms are combined into
#' `<out_dir>/<cell>_rep<NNN>_ij.rds`, only when no fold failed: the
#' total needs every fold, and the requeued task writes it after its
#' resume has harvested the stored terms. See `.lb_ij_fold_terms()` in
#' `R/est_bridge.R`.
#'
#' # Walltime guard
#'
#' Before each fold that has work to do, the expected fold wall time (the
#' running mean of this task's folds, times `margin`, plus `buffer_sec`)
#' is compared with the SLURM walltime left. If the fold cannot finish,
#' the task stops with a condition of class `lb_walltime` and leaves no
#' partial checkpoint, so the master can requeue the remaining folds on a
#' new daemon with its full walltime. Outside SLURM the guard has no
#' effect.
#'
#' @param spec Cell id or [model_entry()] registry entry.
#' @param methods Character vector of method ids. The master resolves
#'   them; [resolve_methods()] is called again here, so keywords and
#'   composites are also accepted.
#' @param rep_id Rep index.
#' @param fold_set Integer fold ids of this task, within
#'   `1:n_folds(spec, data)`.
#' @param out_dir The sweep directory, from [resume_dir_for()].
#' @param sampling Sampler settings, from [sampling_for()].
#' @param runtime Named list of operational options. None of them is a
#'   method parameter (method parameters are in [METHOD_REGISTRY]):
#'   \describe{
#'     \item{`wallguard`}{overrides of [LB_WALLGUARD_DEFAULTS]:
#'       `enabled`, `margin`, `buffer_sec`.}
#'     \item{`slurm_end_time`}{epoch seconds, `POSIXct` or ISO-8601
#'       string of this job's end; read by `.lb_slurm_time_left()`.}
#'     \item{`slurm_job_id`}{used for one `squeue` call when
#'       `slurm_end_time` is absent.}
#'     \item{`config`}{named by method id; merged into the registry
#'       `config` of that method. This is how a sweep turns
#'       `cvbridge$ij_mcse` on without editing the registry.}
#'     \item{`adapter`}{Test only. Replaces `adapter_for(spec$class)`.}
#'     \item{`estimators`}{Test only. Named by method id; replaces that
#'       entry's `estimate` function.}
#'   }
#' @return Invisibly, a list with `cell`, `rep_id`, `folds_done`,
#'   `folds_skipped`, `errors` and `wall_sec`.
#' @seealso [assemble_per_rep()], [task_done()]
#' @export
run_task <- function(spec, methods, rep_id, fold_set, out_dir, sampling,
                     runtime = list()) {
  t0 <- Sys.time()
  spec <- resolve_model(spec)
  rep_id <- suppressWarnings(as.integer(rep_id))
  if (length(rep_id) != 1L || is.na(rep_id))
    stop(sprintf("run_task(%s): rep_id must be a single integer", spec$id))
  if (!is.character(out_dir) || length(out_dir) != 1L || !nzchar(out_dir))
    stop(sprintf("run_task(%s): out_dir must be a single path", spec$id))
  runtime <- runtime %||% list()
  if (!is.list(runtime))
    stop(sprintf("run_task(%s): runtime must be a list", spec$id))

  ## One task is one rep, so the rep-level fits of the previous task are
  ## no longer needed (`clear_rep_fit_cache()`, up to four CmdStanMCMC
  ## objects in memory, 250 MB at S = 16000).
  clear_rep_fit_cache()

  methods <- resolve_methods(methods, spec)
  if (!length(methods))
    stop(sprintf("run_task(%s): no method to run", spec$id))
  entries <- .lb_task_entries(methods, runtime)
  ad <- .lb_task_adapter(spec, runtime)

  ## One memo for the folds of this task. Every per-fold memo key is
  ## qualified by the fold id (`fold_refit_<f>`, `bridge_fold<f>`, ...),
  ## and the rep-level fits are in the process cache, so sharing the
  ## memo only shares what is cell-level: the data, the S x N
  ## log-likelihood matrix, the integrated generated-quantities pass.
  memo <- memo_new()
  data <- memo_get(memo, "data", function() ad$load_data(spec))
  nf <- n_folds(spec, data)
  fold_set <- .lb_check_fold_set(fold_set, nf, spec)

  need_all <- names(entries)[vapply(entries, .lb_needs_all_folds, logical(1))]
  if (length(need_all) && !identical(sort(fold_set), seq_len(nf)))
    stop(sprintf(paste0("run_task(%s): method(s) %s need every fold of the rep ",
                        "in ONE task (needs \"all_folds\" or config$ij_mcse), ",
                        "but fold_set has %d of %d folds. Dispatch the rep with ",
                        "batch_size >= %d."),
                 spec$id, paste(need_all, collapse = ", "), length(fold_set),
                 nf, nf))

  lb_log("[task] %s rep %d: %d fold(s) of %d, %d method(s): %s", spec$id,
         rep_id, length(fold_set), nf, length(methods),
         paste(methods, collapse = " "))

  full <- ad$fit_full(spec, rep_id = rep_id, sampling = sampling, data = data)
  S <- .lb_task_S(full, sampling)
  n_chains_full <- .lb_n_chains(sampling, full)

  wg <- .lb_wallguard_opts(runtime)
  walls <- numeric(0)
  folds_done <- integer(0)
  folds_skipped <- integer(0)
  folds_failed <- integer(0)
  errors <- list()
  harvest <- list()

  for (fold in fold_set) {
    ckpt <- fold_ckpt_path(out_dir, spec, rep_id, fold)
    ctx <- sprintf("%s rep%03d fold%d", spec$id, rep_id, fold)

    ## Resume. The stored frame keeps the `"ij_terms"` attribute, so a
    ## skipped fold still contributes to the rep-level IJ total.
    if (file.exists(ckpt)) {
      old <- tryCatch(.lb_read_frame(ckpt, spec), error = function(e) NULL)
      if (is.data.frame(old) && !length(check_schema(old, methods))) {
        harvest[[as.character(fold)]] <- attr(old, "ij_terms")
        folds_skipped <- c(folds_skipped, fold)
        lb_log("[task] %s: checkpoint complete, skipped", ctx)
        next
      }
      lb_log("[task] %s: checkpoint incomplete, recomputing", ctx)
    }

    reason <- .lb_wallguard_reason(wg, walls, runtime)
    if (!is.null(reason)) {
      ## The message starts with the class name, and the condition keeps
      ## the class. `mirai` delivers a failed task to the master as a
      ## `miraiError`, which is the message text alone: the class is
      ## lost at the daemon boundary, so a master that matched only the
      ## class would count every walltime decline as a task failure.
      ## `R/master.R::.LB_WALLTIME_TOKEN` matches this one token; keep
      ## the two identical. "WALLGUARD" stays in the text for the human
      ## reading a daemon log, and is not what the master matches.
      ## A failed fold before the decline stays pending: the master
      ## requeues every fold without a checkpoint, the failed one too.
      msg <- sprintf("lb_walltime: WALLGUARD %s rep %d: %s; %d fold(s) left%s",
                     spec$id, rep_id, reason,
                     length(fold_set) - length(folds_done) - length(folds_skipped) -
                       length(folds_failed),
                     if (length(folds_failed))
                       sprintf(", %d failed", length(folds_failed)) else "")
      lb_log("[task] %s", msg)
      stop(.lb_condition("lb_walltime", msg, cell = spec$id, rep_id = rep_id,
                         folds_done = folds_done, folds_skipped = folds_skipped,
                         folds_failed = folds_failed,
                         folds_remaining = fold_set[fold_set >= fold],
                         wall_sec = as.numeric(difftime(Sys.time(), t0,
                                                        units = "secs"))))
    }

    t_fold <- Sys.time()
    res <- .lb_fold_rows(entries, ad, spec, full, fold, rep_id, sampling, memo)
    ## A failed method: nothing is persisted for this fold, the error is
    ## recorded, and the task continues. The task fails after its last
    ## fold (below), so the master requeues this fold alone.
    if (length(res$errors)) {
      errors <- c(errors, res$errors)
      folds_failed <- c(folds_failed, fold)
      lb_log("[task] %s: FAILED, no checkpoint, continuing: %s", ctx,
             .lb_error_summary(res$errors))
      memo_purge_fold(memo, fold)
      next
    }

    ## `unname()`: `bind_method_rows()` collects the `"ij_terms"`
    ## attributes with `do.call(c, ...)`, which prefixes the names of a
    ## named input list ("cvbridge" -> "cvbridge.cvbridge"). The sidecar
    ## must stay keyed by method id alone.
    row <- bind_method_rows(unname(res$rows))
    ij <- attr(row, "ij_terms")
    ## `cbind()` on data frames drops attributes, so the sidecar is
    ## harvested from the bound row first and put back on the frame.
    df <- cbind(.lb_key_row(spec, rep_id, fold, S, full, memo), row)
    if (!is.null(ij)) {
      attr(df, "ij_terms") <- ij
      harvest[[as.character(fold)]] <- ij
    }
    safe_saveRDS(df, ckpt)
    assert_schema(df, methods, ctx = ctx, out_dir = out_dir)
    walls <- c(walls, as.numeric(difftime(Sys.time(), t_fold, units = "secs")))
    folds_done <- c(folds_done, fold)
    ## The fold is on disk: its fold refit, bridge and MM intermediates
    ## are no longer needed. Without this purge a 97-fold task at
    ## S = 16000 grows past 16G after 4 to 7 folds (memo_purge_fold()).
    ## The heap figure in the log shows a new leak in a smoke test.
    memo_purge_fold(memo, fold)
    heap_mb <- sum(gc(full = FALSE)[, 2L])
    lb_log("[task] %s: %.0f s, R heap %.0f MB", ctx, walls[length(walls)],
           heap_mb)
  }

  wall <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  if (length(folds_failed)) {
    if (length(need_all))
      lb_log("[task] %s rep %d: IJ sidecar not written, %d fold(s) failed",
             spec$id, rep_id, length(folds_failed))
    msg <- sprintf(paste0("run_task(%s): rep %d: %d of %d fold(s) failed (%s), ",
                          "%d computed, %d skipped: %s"),
                   spec$id, rep_id, length(folds_failed), length(fold_set),
                   .lb_fold_list(folds_failed), length(folds_done),
                   length(folds_skipped), .lb_error_summary(errors))
    lb_log("[task] %s", msg)
    stop(.lb_condition("lb_task_error", msg, cell = spec$id, rep_id = rep_id,
                       fold = folds_failed[[1L]], folds_failed = folds_failed,
                       errors = errors, folds_done = folds_done,
                       folds_skipped = folds_skipped, wall_sec = wall))
  }

  if (length(need_all)) {
    side <- .lb_ij_sidecar(harvest, spec, rep_id, S, nf, fold_set,
                           n_chains_full)
    path <- ij_sidecar_path(out_dir, spec, rep_id)
    safe_saveRDS(side, path)
    for (r in side$terms)
      lb_log("[task] %s rep %d ij %s: mcse=%s (%d/%d folds, %s)", spec$id,
             rep_id, r$method,
             if (is.finite(r$ij_total_mcse)) sprintf("%.6g", r$ij_total_mcse)
             else "NA", r$n_fold_ij, r$n_folds, r$note)
  }

  wall <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  lb_log("[task] %s rep %d: %d fold(s) computed, %d skipped, %.1f s", spec$id,
         rep_id, length(folds_done), length(folds_skipped), wall)
  invisible(list(cell = spec$id, rep_id = rep_id, folds_done = folds_done,
                 folds_skipped = folds_skipped, errors = errors,
                 wall_sec = wall))
}

# ── Assembly ───────────────────────────────────────────────────────────

#' Assemble one rep's fold checkpoints into the per-rep file
#'
#' Every fold of a rep must satisfy the same [schema_for()] contract, so a
#' column mismatch between folds is a defect and an error that names the
#' fold. Padding to the column union instead would give a per-rep file
#' whose columns depend on which folds took which code path.
#'
#' Idempotent: a per-rep file that already has `n_folds` rows is left
#' alone.
#'
#' @param out_dir The sweep directory, from [resume_dir_for()].
#' @param spec Cell id or registry entry.
#' @param rep_id Rep index.
#' @param n_folds Fold count of the cell, from [n_folds()].
#' @param columns Optional character vector: the sweep's schema
#'   (`schema_for(methods)`). When given, every fold is checked for these
#'   columns and subset to them, so a sweep can resume from the
#'   checkpoints of an earlier sweep with more methods. When `NULL`, all
#'   folds must have an identical column set.
#' @param remove_ckpts Delete the `<cell>_rep<NNN>_folds/` directory
#'   after a successful write. The directory is removed only after the
#'   per-rep file has been read back from disk with `n_folds` rows
#'   (`.lb_prune_ckpts()`); anything else keeps the checkpoints and logs
#'   why. This saves inodes on the cluster file system: the largest
#'   cells write 1000 folds x 100 reps, and `/scratch` is capped at
#'   about 1 M inodes. The prune never deletes the only copy of the
#'   work. The IJ sidecar `<cell>_rep<NNN>_ij.rds` is next to the
#'   directory, not in it, and stays after the prune.
#' @return Invisibly, the path of the per-rep file.
#' @export
assemble_per_rep <- function(out_dir, spec, rep_id, n_folds,
                             columns = NULL, remove_ckpts = FALSE) {
  spec <- resolve_model(spec)
  rep_id <- suppressWarnings(as.integer(rep_id))
  nf <- suppressWarnings(as.integer(n_folds))
  if (length(nf) != 1L || is.na(nf) || nf < 1L)
    stop(sprintf("assemble_per_rep(%s): n_folds must be a positive integer",
                 spec$id))
  out <- per_rep_path(out_dir, spec, rep_id)
  paths <- vapply(seq_len(nf),
                  function(f) fold_ckpt_path(out_dir, spec, rep_id, f),
                  character(1))
  if (file.exists(out)) {
    ## Row count and, with `columns`, every `elpd_*` column: a per-rep
    ## file with the right length but another method set is rebuilt
    ## from the checkpoints, not kept.
    if (.lb_per_rep_ok(out, nf, columns)) {
      lb_log("[assemble] %s rep %d: already assembled (%d rows)", spec$id,
             rep_id, nf)
      ## A rep assembled by an earlier launch that kept its checkpoints
      ## still uses inodes on the cluster file system. Prune them here, but
      ## only when the directory is complete: a partial one means a task
      ## is writing into it now, and this function must not delete it.
      if (isTRUE(remove_ckpts) && all(file.exists(paths)))
        .lb_prune_ckpts(dirname(paths[[1L]]), out, spec, rep_id, nf)
      return(invisible(out))
    }
  }

  gone <- which(!file.exists(paths))
  if (length(gone))
    stop(sprintf("assemble_per_rep(%s rep %d): %d of %d fold checkpoint(s) missing: %s",
                 spec$id, rep_id, length(gone), nf,
                 paste(gone, collapse = ", ")))

  rows <- lapply(seq_len(nf), function(f) {
    rd <- tryCatch(.lb_read_frame(paths[[f]], spec), error = function(e) NULL)
    if (!is.data.frame(rd) || nrow(rd) != 1L)
      stop(sprintf("assemble_per_rep(%s rep %d): fold %d checkpoint is not a one-row data.frame",
                   spec$id, rep_id, f))
    rd
  })

  stored <- vapply(rows, function(r) as.integer(r$fold %||% NA_integer_),
                   integer(1))
  dup <- unique(stored[duplicated(stored)])
  if (length(dup))
    stop(sprintf("assemble_per_rep(%s rep %d): duplicate fold id(s) in the checkpoints: %s",
                 spec$id, rep_id, paste(dup, collapse = ", ")))
  wrong <- which(stored != seq_len(nf))
  if (length(wrong))
    stop(sprintf("assemble_per_rep(%s rep %d): fold %d's checkpoint carries fold id %s",
                 spec$id, rep_id, wrong[[1L]], format(stored[wrong[[1L]]])))

  ## Truncated: the master calls this from its poll loop, and a stub
  ## checkpoint, or one of another method set, can be missing a hundred
  ## columns at once.
  or_none <- function(x) {
    if (!length(x)) return("-")
    if (length(x) > 8L)
      return(sprintf("%s, ... (%d more)", paste(x[1:8], collapse = ", "),
                     length(x) - 8L))
    paste(x, collapse = ", ")
  }
  if (!is.null(columns)) {
    ## A sweep's per-rep file carries exactly the sweep's schema. A fold
    ## checkpoint written by an earlier sweep with more methods (e.g.
    ## `--test` with the headline set, then a sweep of a subset) is a
    ## valid resume source: subset it. A missing column stays an error:
    ## that fold was computed without the method.
    for (f in seq_len(nf)) {
      miss <- setdiff(columns, names(rows[[f]]))
      if (length(miss))
        stop(sprintf(paste0("assemble_per_rep(%s rep %d): fold %d lacks %d ",
                            "column(s) of the sweep schema: %s"),
                     spec$id, rep_id, f, length(miss), or_none(miss)))
      rows[[f]] <- rows[[f]][, columns, drop = FALSE]
    }
  } else {
    ref <- names(rows[[1L]])
    for (f in seq_len(nf)) {
      if (identical(names(rows[[f]]), ref)) next
      stop(sprintf(paste0("assemble_per_rep(%s rep %d): fold %d has a different ",
                          "column set than fold 1 (extra: %s; missing: %s)"),
                   spec$id, rep_id, f,
                   or_none(setdiff(names(rows[[f]]), ref)),
                   or_none(setdiff(ref, names(rows[[f]])))))
    }
  }

  df <- do.call(rbind, rows)
  rownames(df) <- NULL
  safe_saveRDS(df, out)
  lb_log("[assemble] %s rep %d: %d fold(s) x %d column(s) -> %s", spec$id,
         rep_id, nrow(df), ncol(df), out)
  if (isTRUE(remove_ckpts))
    .lb_prune_ckpts(dirname(paths[[1L]]), out, spec, rep_id, nf)
  invisible(out)
}

## Remove a rep's fold-checkpoint directory, but only after the per-rep
## file has been read back from disk with `n_folds` rows.
##
## The checkpoints are the only copy of work that cost daemon hours, and
## a write near a results tree cannot be reverted. `safe_saveRDS()`
## writes through a temporary file and renames, so a truncated per-rep
## file is not expected; the read-back checks that assumption. The
## re-read costs one `readRDS()` per rep. If the per-rep file is bad, the
## rep is not lost: the checkpoint directory stays, and one log line
## reports it.
##
## Returns TRUE when the directory was removed.
#' @noRd
.lb_prune_ckpts <- function(ckpt_dir, out, spec, rep_id, nf) {
  if (!dir.exists(ckpt_dir)) return(invisible(FALSE))
  back <- suppressWarnings(tryCatch(readRDS(out), error = function(e) NULL))
  if (!is.data.frame(back) || nrow(back) != nf) {
    lb_log(paste0("[assemble] %s rep %d: re-read of the per-rep file gave %s, ",
                  "expected %d row(s); checkpoints KEPT"), spec$id, rep_id,
           if (is.data.frame(back)) sprintf("%d row(s)", nrow(back))
           else "no data.frame", nf)
    return(invisible(FALSE))
  }
  n <- length(list.files(ckpt_dir, pattern = "^fold[0-9]+\\.rds$"))
  unlink(ckpt_dir, recursive = TRUE)
  if (dir.exists(ckpt_dir)) {
    lb_log("[assemble] %s rep %d: could not remove %s", spec$id, rep_id,
           ckpt_dir)
    return(invisible(FALSE))
  }
  lb_log("[assemble] %s rep %d: pruned %d fold checkpoint(s) (%s)", spec$id,
         rep_id, n, basename(ckpt_dir))
  invisible(TRUE)
}

#' Is this rep's work already on disk?
#'
#' The master's `task_done` predicate, re-evaluated at the start of every
#' outer attempt so a completion by another daemon is picked up. TRUE
#' when the per-rep file exists with `n_folds` rows, or when every fold
#' checkpoint of the rep exists.
#'
#' The per-rep file alone is sufficient, so progressive pruning is safe:
#' [assemble_per_rep()] with `remove_ckpts = TRUE` deletes
#' the `_folds/` directory during the sweep, and a resume that saw only
#' the checkpoints would recompute every pruned rep.
#'
#' With `columns` (the sweep schema), the per-rep file counts only when
#' it also carries every `elpd_*` column of it: a file written by a sweep
#' of other methods is not this sweep's result. A diagnostic column
#' (`k_*`, `mcse_*`, `bias_jensen_*`) does not count, so a resume does
#' not recompute a rep that lacks one.
#'
#' @inheritParams assemble_per_rep
#' @return `TRUE` or `FALSE`.
#' @export
task_done <- function(out_dir, spec, rep_id, n_folds, columns = NULL) {
  spec <- resolve_model(spec)
  rep_id <- suppressWarnings(as.integer(rep_id))
  nf <- suppressWarnings(as.integer(n_folds))
  if (length(nf) != 1L || is.na(nf) || nf < 1L) return(FALSE)
  if (.lb_per_rep_ok(per_rep_path(out_dir, spec, rep_id), nf, columns))
    return(TRUE)
  .lb_ckpts_ok(vapply(seq_len(nf),
                      function(f) fold_ckpt_path(out_dir, spec, rep_id, f),
                      character(1)), columns)
}

## Is the per-rep file at `path` a finished rep: a readable data.frame
## with `n_folds` rows and, when `columns` (the sweep schema) is given,
## every `elpd_*` column of it? The one definition for the worker's
## `task_done()`, the master's `.lb_task_done()`, the "already
## assembled" test of `assemble_per_rep()` and the sweep summary, so
## that they cannot disagree about what "done" means.
##
## Only the `elpd_*` columns count. A file written for another method
## set lacks the `elpd_*` column of a method of this sweep, so the rep
## is recomputed. A file that lacks a diagnostic column (`k_*`,
## `mcse_*`, `bias_jensen_*`) of a method's declaration has every
## `elpd_*` column; it stays done, and the audit reads the absent
## diagnostic as missing. A check against the full schema would
## recompute every such rep at the next resume.
#' @noRd
.lb_per_rep_ok <- function(path, n_folds, columns = NULL) {
  nf <- suppressWarnings(as.integer(n_folds))
  if (length(nf) != 1L || is.na(nf) || !file.exists(path)) return(FALSE)
  df <- tryCatch(.lb_read_frame(path), error = function(e) NULL)
  need <- grep("^elpd_", as.character(columns), value = TRUE)
  is.data.frame(df) && nrow(df) == nf && all(need %in% names(df))
}

## Do the fold checkpoints at `paths` count as done for a method set
## with schema `columns`? Every file must exist, and the first one must
## have every `elpd_*` column of the set. A directory that holds
## checkpoints of another method set then does not count as done. Only
## the first file is read: a resume check reads one file per task, not
## one per fold.
#' @noRd
.lb_ckpts_ok <- function(paths, columns = NULL) {
  if (!length(paths) || !all(file.exists(paths))) return(FALSE)
  need <- grep("^elpd_", as.character(columns), value = TRUE)
  if (!length(need)) return(TRUE)
  obj <- tryCatch(.lb_read_frame(paths[[1L]]), error = function(e) NULL)
  df <- if (is.data.frame(obj)) obj else if (is.list(obj)) obj$rows
  is.data.frame(df) && all(need %in% names(df))
}
