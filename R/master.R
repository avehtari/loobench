## master.R --- task construction and the SLURM dispatch loop.
##
## Each part of the robustness code guards against one failure mode
## of a SLURM sweep:
##
##   * streaming dispatch, all package loading inside the task.
##     `mirai::everywhere()` reaches only the daemons connected at that
##     time, and a wait-for-all barrier can deadlock under SLURM queueing.
##   * `count_slurm_jobs()` counts PENDING + RUNNING, never
##     `mirai::status()$connections`. The connection count omits pending
##     jobs, and the master then submits too many.
##   * `launch_remote()` adds daemons until the pool has its size;
##     `daemons(n)` would reset the daemons that already run.
##   * the launch condition is `n_progress > 0 || n_slurm == 0`, so an
##     attempt that starts with no daemon can start new daemons.
##     `n_progress` counts finished tasks and walltime declines that
##     wrote a fold, so a sweep whose tasks run longer than a daemon can
##     still grow its pool.
##   * two-sided pool sizing: grow by `LAUNCH_CHUNK` per tick, shrink
##     only after two ticks and only in groups of <= 20, >= 30 s apart.
##     A bulk `scancel` acts before `squeue` shows the change: the
##     master submits again and then cancels daemons that just started.
##   * outer retry loop re-reads completion from disk between attempts,
##     so a task that SLURM killed at its walltime is run again.
##   * in-attempt requeue of the remaining folds of a failed or
##     walltime-declined task; a task whose methods need `all_folds`
##     keeps its full fold set instead. Without the requeue, the folds
##     of a killed task wait for the next outer attempt.
##   * a task counts as done only when its checkpoints exist; the worker
##     never persists an error row, so resume cannot "validate" a
##     failure.
##   * the controls file is re-read every respawn tick, into an env with
##     `parent = baseenv()` (with `emptyenv()`, `<-` in the file fails).
##
## There is one sweep-directory convention, [resume_dir_for()], and the
## batch size follows from method cost.

## ── Constants ─────────────────────────────────────────────────────────

## Slow methods: how many tasks one rep is cut into when the caller
## names no batch size. `ceiling(n_folds / 8)` folds per task keeps a
## task within a 12 h walltime for every cell of the registry, and
## keeps the task count low enough that the `mirai_map` dispatch
## overhead is negligible. The per-task walltime must fit in the SLURM
## walltime (otherwise SLURM kills the task and no result is saved), so
## a cell whose smoke test shows otherwise overrides it with
## `--batch-size`.
.LB_SLOW_TASKS_PER_REP <- 8L

## Keys the live controls file may set (a whitelist: the master drops an
## unsupported edit without a message).
.LB_CONTROLS_KEYS <- c("SBATCH_TIME", "SBATCH_MEM", "SBATCH_CPUS",
                       "N_WORKERS", "MARGIN_FACTOR", "MAX_ATTEMPTS",
                       "RESPAWN_INTERVAL_SEC", "REQUEUE_MAX_TRIES",
                       "LAUNCH_CHUNK")

## ── Time helpers ──────────────────────────────────────────────────────

## "HH:MM:SS" -> integer milliseconds.
.lb_walltime_ms <- function(s) {
  parts <- suppressWarnings(as.integer(strsplit(as.character(s), ":")[[1L]]))
  if (length(parts) != 3L || anyNA(parts))
    stop(sprintf("walltime format HH:MM:SS expected, got: %s", s))
  (parts[1L] * 3600L + parts[2L] * 60L + parts[3L]) * 1000L
}

## Seconds -> "HH:MM:SS".
.lb_fmt_dur <- function(s) {
  s <- round(as.numeric(s))
  if (!is.finite(s)) return("--:--:--")
  sprintf("%02d:%02d:%02d", s %/% 3600, (s %% 3600) %/% 60, s %% 60)
}

## ── One line per condition ────────────────────────────────────────────

## The keys that `.lb_sw_log_once()` has already logged. A sweep repeats
## a condition on every rep and on every poll tick, so a line per
## occurrence would fill the log. One line per key and process is
## enough to diagnose it.
.lb_sw_logged <- new.env(parent = emptyenv())

## Log `msg` the first time `key` occurs in this process. The message is
## passed as a value, never as a format string: it can contain a `%`.
#' @noRd
.lb_sw_log_once <- function(key, msg) {
  if (!is.null(get0(key, envir = .lb_sw_logged, inherits = FALSE)))
    return(invisible(FALSE))
  assign(key, TRUE, envir = .lb_sw_logged)
  lb_log("%s", msg)
  invisible(TRUE)
}

## The per-fold column set of a task's methods, with `ok`: is it known?
##
## [schema_for()] resolves the ids in the registry of this process, so it
## fails for an id that this process does not know: a user method whose
## registration has ended, or a task frame that another process built.
## `columns = NULL` means "no column check" for every reader of a
## per-rep file, so a failed schema must not turn into `NULL`: a
## per-rep file of another method set with the right row count would
## then count as this task's result. The done checks read `ok` and
## count the work as not done, so the worker recomputes it and writes
## the columns of this sweep. The message is logged once per method set.
#' @noRd
.lb_sw_task_columns <- function(methods, ctx = "") {
  ids <- as.character(methods %||% character(0))
  cols <- tryCatch(schema_for(ids), error = function(e) {
    .lb_sw_log_once(
      paste0("schema:", paste(ids, collapse = ",")),
      sprintf(paste0("schema: the method set {%s}%s does not resolve here ",
                     "(%s); its work counts as not done"),
              paste(ids, collapse = ","),
              if (nzchar(ctx)) sprintf(" of %s", ctx) else "",
              conditionMessage(e)))
    NULL
  })
  list(ok = !is.null(cols), columns = cols)
}

## "<cell> rep <n>", the context of a log line about one task.
#' @noRd
.lb_sw_task_ctx <- function(task)
  sprintf("%s rep %s", as.character(task$cell %||% "?"),
          format(task$rep_id %||% NA))

## ── Task construction ─────────────────────────────────────────────────

## Folds per task. Three rules, in this order:
##   1. a method that needs "all_folds" forces one task per rep, whatever
##      the caller asked for (the IJ cell-total is accumulated across
##      folds inside one task; a split rep yields a partial total);
##   2. an explicit `batch_size` takes precedence next;
##   3. otherwise: every method fast -> one task per rep (a fast method
##      has no expensive per-fold work, so one task per rep runs the
##      per-rep work once: the full fit, a mixture fit, an ISC pass); any
##      slow method -> `runtime$batch_size`, else `ceiling(n_folds / 8)`.
## The entries are read through the worker's `.lb_task_entries()`, so the
## master sees the same methods the daemon will: `runtime$config` turns
## `cvbridge$ij_mcse` on without a registry edit, and that makes the
## method all-folds. The predicate is the worker's
## `.lb_needs_all_folds()` for the same reason. If the two disagreed,
## the master would build eight tasks per rep and `run_task()` would
## refuse every one of them.
.lb_batch_size <- function(spec, ids, nf, batch_size, runtime) {
  entries <- .lb_task_entries(ids, runtime)
  all_folds <- vapply(entries, .lb_needs_all_folds, logical(1))
  if (any(all_folds)) {
    if (!is.null(batch_size) && as.integer(batch_size) < nf)
      lb_log("%s: %s needs all_folds; batch_size %d -> %d (one task per rep)",
             spec$id, paste(names(entries)[all_folds], collapse = ","),
             as.integer(batch_size), nf)
    return(max(1L, nf))
  }
  if (!is.null(batch_size)) return(as.integer(batch_size))
  if (all(vapply(entries, function(e) identical(e$cost, "fast"), logical(1))))
    return(max(1L, nf))
  if (!is.null(runtime$batch_size)) return(as.integer(runtime$batch_size))
  max(1L, as.integer(ceiling(nf / .LB_SLOW_TASKS_PER_REP)))
}

## Whether any method of this task needs every fold of the rep in one task.
##
## The same predicate `.lb_batch_size()` builds the tasks with, applied
## to a task that already exists. The requeue path needs it: such a task
## must keep its full fold set when it is re-dispatched, and
## `run_task()` refuses a partial one.
##
## `runtime` is the master's own `st$RUNTIME`, so a sweep that turned
## `cvbridge$ij_mcse` on through `runtime$config` is seen here too. Any
## error (an unknown method id, a registry that is not loaded) means
## "not an all-folds task".
#' @noRd
.lb_task_needs_all_folds <- function(task, runtime = list()) {
  ids <- as.character(task$methods %||% character(0))
  if (!length(ids)) return(FALSE)
  isTRUE(tryCatch(
    any(vapply(.lb_task_entries(ids, runtime), .lb_needs_all_folds,
               logical(1))),
    error = function(e) FALSE))
}

## An empty task frame with the right columns and column types, so that
## `nrow()`, `rbind()` and the dispatch loop behave with zero tasks.
.lb_empty_tasks <- function() {
  df <- data.frame(task_id = integer(0), cell = character(0),
                   rep_id = integer(0), out_dir = character(0),
                   n_folds = integer(0), stringsAsFactors = FALSE)
  df$fold_set <- list()
  df$methods <- list()
  df[c("task_id", "cell", "rep_id", "fold_set", "out_dir", "n_folds",
       "methods")]
}

## One task as a plain list (a 1-row data.frame with list columns is
## awkward to read; every internal consumer takes this shape).
.lb_task_at <- function(tasks, i) {
  list(task_id = tasks$task_id[[i]], cell = tasks$cell[[i]],
       rep_id = tasks$rep_id[[i]], fold_set = tasks$fold_set[[i]],
       out_dir = tasks$out_dir[[i]], n_folds = tasks$n_folds[[i]],
       methods = tasks$methods[[i]])
}

## Checkpoint paths of one task's folds.
.lb_ckpt_paths <- function(task) {
  spec <- resolve_model(task$cell)
  vapply(as.integer(task$fold_set),
         function(f) fold_ckpt_path(task$out_dir, spec, task$rep_id, f),
         character(1))
}

## The folds of a task that are not yet on disk. An in-attempt requeue
## re-dispatches these only, so a task that stopped with 17 of 18 folds
## written costs one fold on the retry, not eighteen. Checkpoints count
## by the rule of `.lb_ckpts_ok()`: when the first existing one lacks an
## `elpd_*` column of the task's methods, the directory holds another
## method set, and every fold of the task is pending. The worker then
## recomputes each fold whose checkpoint fails its schema check. Only
## one file is read per call.
.lb_pending_folds <- function(task) {
  if (!length(task$fold_set)) return(integer(0))
  folds <- as.integer(task$fold_set)
  paths <- .lb_ckpt_paths(task)
  have <- file.exists(paths)
  if (!any(have)) return(folds)
  sc <- .lb_sw_task_columns(task$methods, .lb_sw_task_ctx(task))
  if (!sc$ok || !.lb_ckpts_ok(paths[have][1L], sc$columns)) return(folds)
  folds[!have]
}

#' Is a task complete on disk?
#'
#' The persisted-result rule: completion is a property of
#' the results tree, never of what `mirai` returned. Three ways a task is
#' complete, checked in this order:
#'
#' 1. the rep's assembled `.rds` exists with `n_folds` rows and every
#'    `elpd_*` column of the task's methods (its fold checkpoints may
#'    have been pruned to save inodes on the cluster file system);
#' 2. the worker's `task_done()` says so for a whole-rep task, when
#'    `R/worker.R` is loaded;
#' 3. every fold checkpoint of the task's `fold_set` exists, and the first
#'    one has every `elpd_*` column of the task's methods
#'    (`.lb_ckpts_ok()`): checkpoints of another method set are not done.
#'
#' A persisted error row cannot block resume: `run_task()` writes no
#' checkpoint for a fold whose estimator failed, so a file
#' on disk is a result, not a recorded failure.
#'
#' A task whose method set does not resolve in this process is not
#' complete: without the columns, the files on disk cannot be compared
#' with this task's method set (`.lb_sw_task_columns()`).
#'
#' @param task One task, as [.lb_task_at()] returns it.
#' @return `TRUE` or `FALSE`.
#' @noRd
.lb_task_done <- function(task) {
  spec <- resolve_model(task$cell)
  ## A per-rep file counts only with the task's row count and the
  ## `elpd_*` columns of its methods (`.lb_per_rep_ok()`); a short file
  ## or one of another method set is recomputed, not skipped. A method
  ## set that does not resolve here gives no columns, and the task is
  ## not done (`.lb_sw_task_columns()`).
  sc <- .lb_sw_task_columns(task$methods, .lb_sw_task_ctx(task))
  if (!sc$ok) return(FALSE)
  cols <- sc$columns
  if (.lb_per_rep_ok(per_rep_path(task$out_dir, spec, task$rep_id),
                     task$n_folds, cols))
    return(TRUE)
  fn <- get0("task_done", envir = topenv(environment()), mode = "function",
             inherits = FALSE)
  if (!is.null(fn) && length(task$fold_set) >= task$n_folds &&
      isTRUE(tryCatch(fn(task$out_dir, spec, task$rep_id, task$n_folds,
                         columns = cols),
                      error = function(e) FALSE)))
    return(TRUE)
  length(task$fold_set) > 0L && .lb_ckpts_ok(.lb_ckpt_paths(task), cols)
}

.lb_done_mask <- function(tasks) {
  if (!nrow(tasks)) return(logical(0))
  vapply(seq_len(nrow(tasks)),
         function(i) .lb_task_done(.lb_task_at(tasks, i)), logical(1))
}

## ── Progressive assembly and pruning ──────────────────────────────────
##
## A two-week sweep of the largest cells writes 1000 folds x 100 reps of
## one-row `.rds` files per cell. A scratch file system with an inode
## quota (for example about 1 M inodes) is often nearly full. A sweep that assembles only
## at the end uses all inodes of the tree long before all bytes, and every
## daemon then fails with "cannot open the connection". Per-rep cache
## files on `/home` fail the same way when they fill its space quota.
##
## The master therefore assembles each rep when its folds are all on disk
## and deletes the `_folds/` directory then: peak inode use becomes
## "reps in progress", not "reps in the sweep". Three invariants make it
## safe to do this from the poll loop:
##
##   1. a rep is assembled only when no task of that rep is still out
##      (`collected`), so nothing is writing into the directory;
##   2. the directory is deleted only after the per-rep file has been
##      read back with `n_folds` rows (`.lb_prune_ckpts()`);
##   3. `task_done()` accepts the per-rep file alone, so a pruned rep
##      resumes as complete instead of being recomputed.
##
## The IJ sidecar `<cell>_rep<NNN>_ij.rds` is next to the directory,
## not in it, and stays.

## Are all `n_folds` checkpoints of this rep on disk? One directory
## listing first: the poll loop asks this for every rep of the sweep on
## every tick, and `file.exists()` on 1000 paths x 100 reps takes time.
#' @noRd
.lb_ckpts_complete <- function(out_dir, spec, rep_id, n_folds) {
  dir <- dirname(fold_ckpt_path(out_dir, spec, rep_id, 1L))
  if (!dir.exists(dir)) return(FALSE)
  if (length(list.files(dir, pattern = "^fold[0-9]+\\.rds$")) < n_folds)
    return(FALSE)
  all(file.exists(vapply(seq_len(n_folds),
                         function(f) fold_ckpt_path(out_dir, spec, rep_id, f),
                         character(1))))
}

## One entry per (out_dir, cell, rep) of a task frame: everything
## `assemble_per_rep()` needs, plus `rows`, the frame rows that belong to
## the rep. `build_tasks()` carries all of it (`out_dir`, `n_folds` and
## the cell's resolved `methods`), so nothing extra goes through
## `runtime`.
#' @noRd
.lb_assembly_index <- function(tasks) {
  if (!is.data.frame(tasks) || !nrow(tasks)) return(list())
  key <- paste(tasks$out_dir, tasks$cell, tasks$rep_id, sep = "\r")
  lapply(unique(key), function(k) {
    rows <- which(key == k)
    i <- rows[[1L]]
    list(key = k, cell = tasks$cell[[i]],
         rep_id = as.integer(tasks$rep_id[[i]]),
         out_dir = tasks$out_dir[[i]],
         n_folds = as.integer(tasks$n_folds[[i]]),
         ## The sweep's schema, so a checkpoint written by an earlier
         ## sweep with more methods is subset rather than refused
         ## (assemble_per_rep `columns`). A method id the registry does
         ## not know is not a reason to skip the assembly: use "all folds
         ## equal" instead, and log the method set once
         ## (`.lb_sw_task_columns()`).
         columns = .lb_sw_task_columns(
           tasks$methods[[i]],
           sprintf("%s rep %s", tasks$cell[[i]],
                   format(tasks$rep_id[[i]])))$columns,
         rows = rows)
  })
}

## Assemble and prune every rep of `index` that is ready. It does not
## raise an error: it logs an assembly error, keeps the checkpoints, and
## retries the rep on the next tick up to `st$ASSEMBLE_MAX_TRIES`. A rep
## that keeps failing is left to the post-dispatch pass of
## `exec/run_sweep.R` and to the user; its work stays intact on disk.
##
## `collected` is the attempt's collection mask over the same frame the
## index was built from; `NULL` means "every task of this frame has
## resolved" (the final pass).
#' @noRd
.lb_assemble_ready <- function(st, index, collected = NULL) {
  if (!isTRUE(st$ASSEMBLE) || !length(index)) return(0L)
  n <- 0L
  for (it in index) {
    if (!is.null(get0(it$key, envir = st$assembled, inherits = FALSE))) next
    if (!is.null(collected) && !all(collected[it$rows])) next
    spec <- tryCatch(resolve_model(it$cell), error = function(e) NULL)
    if (is.null(spec)) {
      assign(it$key, "unknown cell", envir = st$assembled)
      ## One line per cell: a sweep of 100 reps would print 100 of them.
      .lb_sw_log_once(
        paste0("unknown_cell:", it$cell),
        sprintf(paste0("assemble %s: the registry of this process does not ",
                       "know this cell; its reps are not assembled"),
                it$cell))
      next
    }
    if (!file.exists(per_rep_path(it$out_dir, spec, it$rep_id)) &&
        !.lb_ckpts_complete(it$out_dir, spec, it$rep_id, it$n_folds))
      next
    ok <- tryCatch({
      assemble_per_rep(it$out_dir, spec, it$rep_id, it$n_folds,
                       columns = it$columns,
                       remove_ckpts = isTRUE(st$REMOVE_CKPTS),
                       keep_draws = isTRUE(st$KEEP_DRAWS))
      TRUE
    }, error = function(e) {
      lb_log("assemble %s rep %d: %s (checkpoints kept)", it$cell, it$rep_id,
             conditionMessage(e))
      FALSE
    })
    if (ok) {
      assign(it$key, TRUE, envir = st$assembled)
      st$n_assembled <- st$n_assembled + 1L
      n <- n + 1L
      next
    }
    k <- (get0(it$key, envir = st$assemble_fail, inherits = FALSE) %||% 0L) + 1L
    assign(it$key, k, envir = st$assemble_fail)
    if (k >= st$ASSEMBLE_MAX_TRIES) {
      assign(it$key, "failed", envir = st$assembled)
      lb_log(paste0("assemble %s rep %d: %d failed attempt(s), not retried ",
                    "again in this launch; the fold checkpoints are intact"),
             it$cell, it$rep_id, k)
    }
  }
  n
}

## ── Heartbeat ─────────────────────────────────────────────────────────

## Name of the file an external watcher stats. One per sweep directory.
.LB_HEARTBEAT_FILE <- "_master_heartbeat"

## Write `<out_dir>/_master_heartbeat` for every sweep directory of the
## sweep, atomically (temp file + rename), so a watcher never reads a
## half-written file.
##
## A master can stop while its daemons continue to run.
## Causes are an ssh disconnect outside tmux, an OOM in the master, or an
## R crash. The queue then looks busy with zero throughput until
## `idletime` expires on every daemon. The log file is not a reliable
## signal: a healthy master that waits on long tasks prints nothing for
## an hour. The heartbeat is reliable: an mtime older than a few poll
## intervals means that the master stopped. It costs one rename per tick.
#' @noRd
.lb_write_heartbeat <- function(st, fields = list()) {
  dirs <- st$OUT_DIRS
  if (!length(dirs)) return(invisible(FALSE))
  base <- list(time = format(Sys.time(), "%Y-%m-%dT%H:%M:%S"),
               epoch = sprintf("%.0f", as.numeric(Sys.time())),
               pid = Sys.getpid(), job_name = st$JOB_NAME, site = st$SITE,
               elapsed = .lb_fmt_dur(proc.time()[["elapsed"]] -
                                       (st$master_start_time %||% NA_real_)))
  all_fields <- c(base, fields)
  lines <- vapply(names(all_fields),
                  function(k) sprintf("%s=%s", k,
                                      paste(as.character(all_fields[[k]]),
                                            collapse = ",")),
                  character(1), USE.NAMES = FALSE)
  for (d in dirs) {
    if (!dir.exists(d)) next
    tmp <- tempfile(pattern = paste0(.LB_HEARTBEAT_FILE, "."), tmpdir = d)
    ## The heartbeat is never fatal: a sweep continues without it. A
    ## write that fails is logged once per sweep directory, so the
    ## operator can see why the watcher reports a stopped master, and
    ## the log of a two-week sweep keeps one line per directory.
    tryCatch({
      suppressWarnings(writeLines(lines, tmp))
      if (!file.rename(tmp, file.path(d, .LB_HEARTBEAT_FILE))) unlink(tmp)
    }, error = function(e) {
      unlink(tmp)
      .lb_sw_log_once(paste0("heartbeat:", d),
                      sprintf("heartbeat: cannot write in %s: %s", d,
                              conditionMessage(e)))
    })
  }
  invisible(TRUE)
}

#' Build the task list of a sweep
#'
#' One task is `(cell, rep_id, fold_set)`, the unit of work of the
#' per-fold checkpoint architecture: a task writes one checkpoint per
#' fold as it goes, so a SLURM walltime SIGKILL loses at most the fold
#' that is running. What a task contains follows from the registries
#' alone.
#'
#' Fold count comes from the cell's data through [n_folds()], the batch
#' size from the cost of the resolved methods (see below), the sweep
#' directory from [resume_dir_for()]: one convention for every class.
#'
#' # Batch size
#'
#' * any method that needs every fold in one task forces one task per
#'   rep, whatever `batch_size` says: the IJ cell total sums a length-`S`
#'   influence vector per fold before squaring, so a split rep gives a
#'   plausible number with no visible sign that it is wrong. The
#'   predicate is the worker's, and it reads `runtime$config`: a sweep
#'   that turns `cvbridge$ij_mcse` on through the CLI gets one task per
#'   rep without a registry edit;
#' * an explicit `batch_size` takes precedence next;
#' * all methods `cost = "fast"` gives one task per rep;
#' * any slow method gives `runtime$batch_size`, or
#'   `ceiling(n_folds / 8)` folds per task.
#'
#' # Resume
#'
#' Tasks that are already complete on disk are dropped, unless
#' `resume = FALSE`. `task_id` is assigned before the filter, so a task
#' keeps its id across a resumed launch and the logs of two attempts
#' refer to the same work.
#'
#' @param cells Character vector of cell ids.
#' @param methods Method ids, or the [resolve_methods()] keywords
#'   `"headline"` / `"reference"`; resolved per cell.
#' @param reps Number of reps (rep ids `1:reps`) when length 1, otherwise
#'   the explicit vector of rep ids.
#' @param rep_ids The rep ids, as a vector of any length; when given it
#'   replaces `reps`. Use it for a single rep id: `reps = 63` means reps
#'   1 to 63.
#' @param batch_size Folds per task, or `NULL` for the rule above.
#' @param root Results root, default `lb_config()$refs_root`.
#' @param S Total post-warmup draws; part of the sweep directory path.
#' @param tag Optional suffix of the sweep directory.
#' @param runtime Runtime options; `runtime$batch_size` is read here.
#' @param resume Drop tasks that are already complete on disk.
#' @return A data.frame with one row per task and the columns `task_id`,
#'   `cell`, `rep_id`, `fold_set` (list of integer vectors), `out_dir`,
#'   `n_folds`, `methods` (list of character vectors).
#' @export
#' @examples
#' \dontrun{
#' build_tasks("sleep", "psis", reps = 2, root = tempdir(), S = 400)
#' }
build_tasks <- function(cells, methods, reps = 100L, batch_size = NULL,
                        root = lb_config()$refs_root, S = 4000L, tag = "",
                        runtime = list(), resume = TRUE, rep_ids = NULL) {
  if (!length(cells)) stop("build_tasks(): `cells` is empty")
  if (!length(methods)) stop("build_tasks(): `methods` is empty")
  ## `rep_ids` is unambiguous; `reps` of length 1 is a count, so a single
  ## rep id passed as `reps` (for example 63) would mean reps 1 to 63.
  rep_ids <- if (!is.null(rep_ids)) as.integer(rep_ids)
             else if (length(reps) == 1L) seq_len(as.integer(reps))
             else as.integer(reps)
  if (!length(rep_ids) || anyNA(rep_ids))
    stop("build_tasks(): `reps` must be a count or a vector of rep ids")
  S <- as.integer(S)

  rows <- list()
  task_id <- 0L
  for (cell in cells) {
    spec <- resolve_model(cell)
    ids <- resolve_methods(methods, spec)
    if (!length(ids)) {
      lb_log("%s: no method of {%s} resolves on this cell; skipped",
             spec$id, paste(methods, collapse = ","))
      next
    }
    nf <- as.integer(n_folds(spec, adapter_for(spec$class)$load_data(spec)))
    bs <- .lb_batch_size(spec, ids, nf, batch_size, runtime)
    fold_sets <- partition_folds(nf, bs)
    out_dir <- resume_dir_for(spec, S, tag, root)
    for (r in rep_ids) for (b in seq_along(fold_sets)) {
      task_id <- task_id + 1L
      rows[[length(rows) + 1L]] <- list(
        task_id = task_id, cell = spec$id, rep_id = as.integer(r),
        fold_set = as.integer(fold_sets[[b]]), out_dir = out_dir,
        n_folds = nf, methods = ids)
    }
    lb_log("%s: %d folds x %d reps, batch_size=%d -> %d tasks (%s)",
           spec$id, nf, length(rep_ids), bs,
           length(rep_ids) * length(fold_sets), paste(ids, collapse = ","))
  }
  if (!length(rows)) return(.lb_empty_tasks())

  tasks <- data.frame(
    task_id = vapply(rows, `[[`, integer(1), "task_id"),
    cell    = vapply(rows, `[[`, character(1), "cell"),
    rep_id  = vapply(rows, `[[`, integer(1), "rep_id"),
    out_dir = vapply(rows, `[[`, character(1), "out_dir"),
    n_folds = vapply(rows, `[[`, integer(1), "n_folds"),
    stringsAsFactors = FALSE)
  tasks$fold_set <- lapply(rows, `[[`, "fold_set")
  tasks$methods <- lapply(rows, `[[`, "methods")
  tasks <- tasks[c("task_id", "cell", "rep_id", "fold_set", "out_dir",
                   "n_folds", "methods")]

  if (isTRUE(resume)) {
    done <- .lb_done_mask(tasks)
    if (any(done))
      lb_log("resume: %d of %d tasks already complete on disk",
             sum(done), length(done))
    tasks <- tasks[!done, , drop = FALSE]
  }
  rownames(tasks) <- NULL
  tasks
}

## ── Sweep manifest and controls path ──────────────────────────────────

#' Path of the live controls file of a sweep
#'
#' One file per launch, in the sweep directory. `tag` is the SLURM job
#' name, so two concurrent sweeps of the same cell do not share a
#' controls file (and do not share a `count_slurm_jobs()` count).
#'
#' @param out_dir Sweep directory, from [resume_dir_for()].
#' @param tag Job name or other launch tag; may be empty.
#' @return A file path.
#' @export
#' @examples
#' master_controls_path("refs_loobench/sleep/S4000", "sleep")
master_controls_path <- function(out_dir, tag = "") {
  tag <- if (length(tag) && nzchar(tag)) paste0("_", tag) else ""
  file.path(out_dir, sprintf("master_controls%s.R", tag))
}

#' Write the sweep manifest
#'
#' `_sweep_manifest.json` records what a sweep resolved to:
#' cells, methods, `S`, reps, root, site, the package git SHA, the
#' `posterior` version and the source commit of each development
#' checkout (`dev_deps`: `posterior`, `iwmm`), so the
#' effective configuration of a finished sweep can be read back from the
#' sweep directory.
#'
#' The file is written through a temporary file and renamed, and the
#' destination is refused inside a protected tree, like [safe_saveRDS()].
#'
#' @param dir Directory to write into; created if missing.
#' @param args Named list of resolved settings. Give at least `cells`,
#'   `methods`, `S`, `reps`, `root` and `site`.
#' @param git_sha Git SHA of the package checkout, or `NULL`.
#' @param dev_deps Named character vector: the source commit of each
#'   development checkout. `NULL` reads them from the directories in
#'   [lb_config()] (a git SHA, or the `.lb_source_sha` stamp that
#'   the deploy step writes; `NA` when the directory does not exist).
#' @return The path written, invisibly.
#' @export
#' @examples
#' d <- tempfile(); dir.create(d)
#' write_sweep_manifest(d, list(cells = "sleep", methods = "psis", S = 400,
#'                              reps = 1, root = d, site = "local"))
write_sweep_manifest <- function(dir, args = list(), git_sha = NULL,
                                 dev_deps = NULL) {
  if (!dir.exists(dir)) dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  real_dir <- tryCatch(normalizePath(dir, mustWork = TRUE),
                       error = function(e) dir)
  path <- file.path(real_dir, "_sweep_manifest.json")
  hit <- Filter(function(p) .lb_path_inside(path, p), lb_protected_roots())
  if (length(hit))
    stop(sprintf("write_sweep_manifest: refusing to write inside %s", hit[[1L]]))
  expected <- c("cells", "methods", "S", "reps", "root", "site")
  missing <- setdiff(expected, names(args))
  if (length(missing))
    lb_log("sweep manifest: no %s recorded", paste(missing, collapse = ", "))
  payload <- c(
    list(created = format(Sys.time(), "%Y-%m-%dT%H:%M:%S"),
         package_version = as.character(utils::packageVersion("loobench")),
         git_sha = if (is.null(git_sha)) NA_character_ else
           as.character(git_sha),
         posterior_version = .lb_posterior_version() %||% NA_character_,
         dev_deps = as.list(dev_deps %||% .lb_dev_dep_sources())),
    args)
  tmp <- tempfile(pattern = "_sweep_manifest.", tmpdir = real_dir)
  ## A write that fails leaves no temporary file in the sweep directory.
  written <- FALSE
  on.exit(if (!written) unlink(tmp), add = TRUE)
  jsonlite::write_json(payload, tmp, auto_unbox = TRUE, pretty = TRUE,
                       null = "null", na = "null")
  if (!file.rename(tmp, path))
    stop(sprintf("write_sweep_manifest: could not rename into %s", path))
  written <- TRUE
  invisible(path)
}

## ── Live controls file ────────────────────────────────────────────────

## Write the controls file at each launch. The command line is the
## launch's statement of the sizing, so the launch values replace an
## existing file. If a file kept from an earlier launch (or edited during
## it) stayed, it would take precedence on the first respawn check
## ("CONTROL CHANGE" back to the old values), and a relaunch with other
## values would run with the old ones. Each old value that differs is
## logged as a WARNING. A live edit during this launch still takes effect
## on the next respawn check; to keep it across a relaunch, pass it on
## the command line.
.lb_write_initial_controls <- function(path, st) {
  if (is.null(path)) return(invisible(FALSE))
  if (file.exists(path)) {
    old <- .lb_read_controls(path)
    diff <- character(0)
    for (k in names(old)) {
      new <- st[[k]]
      if (is.null(new)) next
      same <- if (is.numeric(old[[k]]) && is.numeric(new))
        isTRUE(abs(as.numeric(old[[k]]) - as.numeric(new)) < 1e-9)
      else identical(as.character(old[[k]]), as.character(new))
      if (!same) diff <- c(diff, sprintf("%s %s -> %s", k, format(old[[k]]), format(new)))
    }
    if (length(diff))
      lb_log(paste0("WARNING controls: an earlier launch's file is replaced; ",
                    "the command line takes precedence: %s (%s)"),
             paste(diff, collapse = "; "), path)
  }
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  writeLines(c(
    "# master_controls.R --- live-tunable controls (auto-generated).",
    "# Edit and save; the master re-reads it on the next respawn check.",
    "# A new launch rewrites this file with its command-line values.",
    "#",
    "# SBATCH_TIME / SBATCH_MEM / SBATCH_CPUS / N_WORKERS take effect for",
    "# NEW daemons launched through launch_remote(); daemons that are",
    "# already attached keep their original settings until they stop.",
    "# The others take effect on the next respawn check.",
    "#",
    "# Raising N_WORKERS by a large step is safe: LAUNCH_CHUNK bounds the",
    "# submissions per tick, so the pool grows in steps of at most that size.",
    "",
    sprintf("SBATCH_TIME    <- %s", deparse(st$SBATCH_TIME)),
    sprintf("SBATCH_MEM     <- %s", deparse(st$SBATCH_MEM)),
    sprintf("SBATCH_CPUS    <- %dL", st$SBATCH_CPUS),
    sprintf("N_WORKERS      <- %dL", st$N_WORKERS),
    sprintf("MARGIN_FACTOR  <- %.3f", st$MARGIN_FACTOR),
    sprintf("MAX_ATTEMPTS   <- %dL", st$MAX_ATTEMPTS),
    sprintf("RESPAWN_INTERVAL_SEC <- %dL", st$RESPAWN_INTERVAL_SEC),
    sprintf("REQUEUE_MAX_TRIES <- %dL", st$REQUEUE_MAX_TRIES),
    sprintf("LAUNCH_CHUNK   <- %dL", st$LAUNCH_CHUNK)), path)
  lb_log("controls: wrote %s", path)
  invisible(TRUE)
}

## Read the controls file into an isolated environment
## (`.lb_dup_source_file()`, `R/registry_user.R`: the parent is
## `baseenv()`, never `emptyenv()`, because with an empty parent even
## `<-` fails to resolve and the master drops every edit without a
## message). The file gets no shared name. A parse error keeps the
## in-memory values.
.lb_read_controls <- function(path) {
  if (is.null(path) || !file.exists(path)) return(NULL)
  env <- tryCatch(
    .lb_dup_source_file(path,
                        keep_source = getOption("keep.source")),
    error = function(e) {
      lb_log("controls: PARSE ERROR (keeping old values): %s",
             conditionMessage(e))
      NULL
    })
  if (is.null(env)) return(NULL)
  vals <- as.list(env)
  vals[intersect(names(vals), .LB_CONTROLS_KEYS)]
}

## Why a control value is not usable, as one message; NULL when it is.
## A character key takes one non-empty string.
#' @noRd
.lb_sw_bad_chr <- function(v) {
  if (!is.character(v) || length(v) != 1L) return("expected one string")
  if (is.na(v) || !nzchar(v)) return("expected a non-empty string")
  NULL
}

## The same for an integer key: one finite whole number, `min_val` or
## more.
#' @noRd
.lb_sw_bad_int <- function(v, min_val) {
  if (!is.numeric(v) || length(v) != 1L) return("expected one number")
  if (!is.finite(v)) return("expected a finite number")
  if (!isTRUE(v == trunc(v))) return("expected a whole number")
  if (v < min_val) return(sprintf("expected %d or more", as.integer(min_val)))
  NULL
}

## Apply controls to the state env. Returns TRUE when an SBATCH_* key
## changed, i.e. when the cluster configuration was rebuilt for the next
## launch_remote().
##
## The file is edited by hand while the sweep runs, so every value is
## checked before it is used. A value that the master cannot run with is
## logged as "CONTROL REJECTED" and the value in use stays; the function
## signals no error, because it runs inside the poll loop and an error
## there would stop the sweep.
##
## The name is not `.lb_apply_controls`: `R/adapter_integrated.R` owns that name
## for "merge the integration controls into a standata list". Both are
## in one namespace, `R/` is collated alphabetically, and this file sorts
## after `adapter_integrated.R`, so a master definition of that name
## would replace the other. Every `marginal_standata()` /
## `intloo_standata()` call would then return `invisible(FALSE)` instead
## of a Stan data list. One symbol has one meaning:
## `tests/testthat/test-no-duplicate-symbols.R` rejects a duplicate.
.lb_apply_control_vals <- function(st, vals) {
  if (is.null(vals) || !length(vals)) return(invisible(FALSE))
  rebuild <- FALSE
  ## The function runs at each respawn check. A rejected value is logged
  ## once and not again while the file keeps the same value.
  if (is.null(st$CONTROL_REJECTED)) st$CONTROL_REJECTED <- list()
  reject <- function(var, v, msg) {
    key <- paste(format(v), collapse = " ")
    if (identical(st$CONTROL_REJECTED[[var]], key)) return(invisible(FALSE))
    st$CONTROL_REJECTED[[var]] <- key
    lb_log("%s", msg)
    invisible(TRUE)
  }
  for (var in c("SBATCH_TIME", "SBATCH_MEM")) {
    v <- vals[[var]]
    if (is.null(v)) next
    bad <- .lb_sw_bad_chr(v)
    ## `.lb_walltime_ms()` stops on a value that is not "HH:MM:SS". It
    ## runs before the state changes, so a rejected walltime leaves
    ## SBATCH_TIME and SBATCH_TIME_MS as they are.
    ms <- NA_integer_
    if (is.null(bad) && identical(var, "SBATCH_TIME")) {
      ms <- tryCatch(.lb_walltime_ms(v), error = function(e) NA_integer_)
      if (!is.finite(ms)) bad <- "expected the walltime format HH:MM:SS"
    }
    if (!is.null(bad)) {
      reject(var, v, sprintf("CONTROL REJECTED: %s: %s; keeping %s", var, bad,
                             paste(format(st[[var]]), collapse = " ")))
      next
    }
    st$CONTROL_REJECTED[[var]] <- NULL
    if (identical(v, st[[var]])) next
    lb_log("CONTROL CHANGE: %s: %s -> %s", var, st[[var]], v)
    st[[var]] <- v
    if (identical(var, "SBATCH_TIME")) st$SBATCH_TIME_MS <- as.integer(ms)
    rebuild <- TRUE
  }
  ## The smallest value of each integer key. Zero is a value for
  ## REQUEUE_MAX_TRIES only: with it an attempt sends no task again, and
  ## the outer attempt stays the retry. Zero in any other key would stop
  ## the master (no daemon, no attempt, no launch), and a
  ## RESPAWN_INTERVAL_SEC of zero would call `squeue` on every poll tick.
  min_int <- c(SBATCH_CPUS = 1L, N_WORKERS = 1L, MAX_ATTEMPTS = 1L,
               RESPAWN_INTERVAL_SEC = 1L, REQUEUE_MAX_TRIES = 0L,
               LAUNCH_CHUNK = 1L)
  for (var in names(min_int)) {
    v <- vals[[var]]
    if (is.null(v)) next
    bad <- .lb_sw_bad_int(v, min_int[[var]])
    if (!is.null(bad)) {
      reject(var, v, sprintf("CONTROL REJECTED: %s: %s; keeping %d", var, bad,
                             st[[var]]))
      next
    }
    st$CONTROL_REJECTED[[var]] <- NULL
    if (as.integer(v) == st[[var]]) next
    lb_log("CONTROL CHANGE: %s: %d -> %d", var, st[[var]], as.integer(v))
    st[[var]] <- as.integer(v)
    if (identical(var, "SBATCH_CPUS")) rebuild <- TRUE
  }
  v <- vals[["MARGIN_FACTOR"]]
  if (!is.null(v)) {
    bad <- if (!is.numeric(v) || length(v) != 1L) "expected one number"
           else if (!is.finite(v)) "expected a finite number"
           else if (v <= 0) "expected a positive number"
    if (!is.null(bad))
      reject("MARGIN_FACTOR", v,
             sprintf("CONTROL REJECTED: MARGIN_FACTOR: %s; keeping %.3f", bad,
                     st$MARGIN_FACTOR))
    else if (abs(v - st$MARGIN_FACTOR) > 1e-9) {
      lb_log("CONTROL CHANGE: MARGIN_FACTOR: %.3f -> %.3f", st$MARGIN_FACTOR,
             as.numeric(v))
      st$MARGIN_FACTOR <- as.numeric(v)
    }
  }
  if (rebuild && !is.null(st$config)) {
    st$config <- cluster_config_for(st$RUNTIME$site_def %||% st$SITE,
                                    st$JOB_NAME, st$SBATCH_TIME,
                                    st$SBATCH_MEM, st$SBATCH_CPUS,
                                    st$RUNTIME)
    lb_log("CONTROL CHANGE: cluster config rebuilt (applies to new daemons)")
  }
  invisible(rebuild)
}

## ── SLURM pool arithmetic ─────────────────────────────────────────────

#' Count my own SLURM jobs of one job name
#'
#' PENDING + RUNNING + COMPLETING, through `squeue -u $USER -n <name>`.
#' Never `mirai::status()$connections`, which counts only daemons that
#' are already connected and therefore ignores this master's own PENDING
#' jobs. The master then submits too many daemons during pool start-up.
#' Masters started at the same time submit too many through the same
#' `squeue` delay.
#'
#' Returns `NA` when `squeue` is absent, exits non-zero or exceeds
#' `timeout` seconds. A failure must not read as `0`. On `0` the respawn
#' loop launches the full deficit, on every failed call. A slow
#' `slurmctld` then grows a 24-daemon pool to about twice its size.
#' Every consumer skips an `NA` tick (`.lb_respawn_tick()`,
#' `.lb_stall_update()`).
#'
#' @param job_name SLURM `--job-name` of this sweep.
#' @param squeue_cmd `squeue` executable; a test double in the tests.
#' @param timeout Seconds before the call counts as failed.
#' @return Integer count, or `NA_integer_`.
#' @noRd
count_slurm_jobs <- function(job_name, squeue_cmd = "squeue", timeout = 60) {
  out <- tryCatch(
    suppressWarnings(
      system2(squeue_cmd,
              args = c("-u", lb_config()$user, "-n", job_name,
                       "--noheader", "--format=%i"),
              stdout = TRUE, stderr = FALSE, timeout = timeout)),
    error = function(e) NULL)
  if (is.null(out) || !is.character(out)) return(NA_integer_)
  status <- attr(out, "status")
  if (!is.null(status) && !identical(as.integer(status), 0L)) return(NA_integer_)
  length(out[nzchar(out)])
}

#' Cancel some of this master's PENDING jobs
#'
#' Never cancels a RUNNING job: it can be writing fold checkpoints, and
#' it stops by itself through `idletime`. `--state=PENDING` makes SLURM
#' re-check the state at cancel time. This prevents a cancel of a job
#' that changes from PENDING to RUNNING between the `squeue` and the
#' `scancel`. Without it, a bulk cancel can kill daemons that have just
#' started real work. The caller cancels at most `CANCEL_BATCH` per call
#' and waits `CANCEL_INTERVAL_SEC` between calls (`runtime$cancel_batch`,
#' `runtime$cancel_interval_sec`).
#'
#' The exit status of `scancel` decides the return value: a call that
#' failed cancelled nothing, so the count is 0 and the failure is
#' logged. The caller reports the count, and a count that is always 0
#' says that the pool cannot be shrunk on this site.
#'
#' @return The number of job ids that `scancel` accepted; 0 when the
#'   call failed.
#' @noRd
scancel_excess_pending <- function(job_name, n_cancel, squeue_cmd = "squeue",
                                   scancel_cmd = "scancel") {
  n_cancel <- as.integer(n_cancel)
  if (is.na(n_cancel) || n_cancel <= 0L) return(0L)
  ids <- tryCatch(
    suppressWarnings(
      system2(squeue_cmd,
              args = c("-u", lb_config()$user, "-n", job_name,
                       "-t", "PENDING", "--noheader", "--format=%i"),
              stdout = TRUE, stderr = FALSE)),
    error = function(e) character(0),
    warning = function(w) character(0))
  ids <- ids[nzchar(ids)]
  if (!length(ids)) return(0L)
  to_cancel <- ids[seq_len(min(length(ids), n_cancel))]
  status <- tryCatch(
    suppressWarnings(
      system2(scancel_cmd, args = c("--state=PENDING", to_cancel),
              stdout = FALSE, stderr = FALSE)),
    error = function(e) conditionMessage(e))
  code <- suppressWarnings(as.integer(status))
  if (length(code) != 1L || is.na(code) || code != 0L) {
    lb_log("scancel FAILED (%s, %d id(s)): %s; the pool was not shrunk",
           scancel_cmd, length(to_cancel),
           paste(format(status), collapse = " "))
    return(0L)
  }
  length(to_cancel)
}

## The worker-side wall time of one finished task, in seconds, for the soft
## walltime of the next daemons (`compute_launch_args()`). It is the
## attribute `worker_task_wall_sec` that `run_task_on_daemon()` sets.
## `numeric(0)` when the value is absent, not finite, not positive, or
## longer than the SLURM walltime (a task that finished on one daemon
## cannot take longer). There is no master-side fallback: the master's
## clock also counts the time a task waits in the dispatcher, which
## grows with the length of the sweep and reduces the soft walltime to
## its floor.
#' @noRd
.lb_task_wall_obs <- function(rd, sbatch_time_ms) {
  tw <- suppressWarnings(as.numeric(attr(rd, "worker_task_wall_sec")))
  if (length(tw) != 1L || !is.finite(tw) || tw <= 0 ||
        tw * 1000 > as.numeric(sbatch_time_ms))
    return(numeric(0))
  tw
}

## One line of text for a task result that is not done, for the requeue
## and FAILED log lines. A mirai error value is the error message (a
## `miraiError`) or an integer code (e.g. 19, connection reset, when the
## daemon stopped); anything else returned without its files.
##
## A `miraiError` is the string "Error in <call>: <message>", and the
## call is the deparsed `worker_fn(task_row = list(...), ...)` wrapper,
## longer than `n` on its own. The bare message is in the attribute
## `message`; the full string is the fallback.
#' @noRd
.lb_task_err_text <- function(rd, n = 200L) {
  msg <- if (mirai::is_mirai_error(rd)) attr(rd, "message", exact = TRUE)
  txt <- if (is.character(msg) && length(msg) && nzchar(msg[[1L]]))
    paste("Error:", paste(msg, collapse = " "))
  else if (mirai::is_mirai_error(rd))
    paste(as.character(rd), collapse = " ")
  else if (mirai::is_error_value(rd))
    sprintf("errorValue %s", paste(as.integer(rd), collapse = " "))
  else "returned without its output files"
  txt <- gsub("[[:space:]]+", " ", txt)
  substr(trimws(txt), 1L, n)
}

#' `walltime` and `maxtasks` for the next `launch_remote()`
#'
#' A daemon's `walltime` is soft: it stops accepting tasks then, and
#' finishes the task in hand. Setting it to
#' `SBATCH_TIME - MARGIN_FACTOR * q95(task wall)` stops a daemon from
#' taking a task it cannot finish before SLURM kills it. Until
#' `TASK_WALL_SAMPLE` tasks have finished there is no
#' estimate, and the floor is used.
#'
#' @return A list with `walltime`, `maxtasks` and a `explain` string.
#' @noRd
compute_launch_args <- function(st) {
  walls <- st$observed_task_walls_sec
  if (length(walls) >= st$TASK_WALL_SAMPLE) {
    q95 <- as.numeric(stats::quantile(walls, probs = 0.95))
    slack <- st$SBATCH_TIME_MS - as.integer(st$MARGIN_FACTOR * q95 * 1000)
    use <- max(slack, st$DAEMON_WALLTIME_MIN_MS)
    return(list(walltime = as.integer(use), maxtasks = .Machine$integer.max,
                explain = sprintf("walltime=%.1fmin (q95 task=%.1fmin)",
                                  use / 60000, q95 / 60)))
  }
  list(walltime = as.integer(st$DAEMON_WALLTIME_MIN_MS),
       maxtasks = .Machine$integer.max,
       explain = sprintf("walltime=%.0fmin (no measurement yet)",
                         st$DAEMON_WALLTIME_MIN_MS / 60000))
}

## ── Master state ──────────────────────────────────────────────────────

## Mutable set of settings plus the observations the respawn loop needs.
## An environment, because the controls file mutates it in place from the
## polling loop.
.lb_master_state <- function(n_workers, cluster_cfg, runtime, site,
                             job_name) {
  st <- new.env(parent = emptyenv())
  st$SITE <- site
  st$JOB_NAME <- job_name
  st$RUNTIME <- runtime
  ## `walltime` is accepted as an alias of `time`: the CLI plan calls it
  ## that, and a wrong SBATCH_TIME here would mis-size every adaptive
  ## daemon walltime without an error (compute_launch_args()).
  st$SBATCH_TIME <- runtime$time %||% runtime$walltime %||% "04:00:00"
  st$SBATCH_MEM  <- runtime$mem %||% "16G"
  st$SBATCH_CPUS <- as.integer(runtime$cpus %||% 4L)
  st$SBATCH_TIME_MS <- .lb_walltime_ms(st$SBATCH_TIME)
  st$N_WORKERS <- as.integer(n_workers)
  st$MARGIN_FACTOR <- as.numeric(runtime$margin_factor %||% 1.3)
  st$MAX_ATTEMPTS <- as.integer(runtime$max_attempts %||% 10L)
  st$RESPAWN_INTERVAL_SEC <- as.integer(runtime$respawn_interval_sec %||% 30L)
  ## One retry inside the attempt; the outer loop is the last retry.
  st$REQUEUE_MAX_TRIES <- as.integer(runtime$requeue_max_tries %||% 2L)
  ## A task that returned without an error, but whose files the master
  ## cannot see yet, is re-checked for this long before it counts as a
  ## failed try. On an NFS v3 home directory a directory listing on the
  ## login node can be up to 60 s old (acdirmax), so with a results tree
  ## there and no wait, every first try looks failed and runs twice. A
  ## coherent file system (for example Lustre) has no such delay.
  st$OUTPUT_GRACE_SEC <- as.numeric(runtime$output_grace_sec %||% 90)
  ## Limit the overshoot from the squeue delay: never submit a whole
  ## deficit at once. 25 per 30 s tick reaches 150 daemons in 3 min.
  st$LAUNCH_CHUNK <- as.integer(runtime$launch_chunk %||% 25L)
  st$CANCEL_BATCH <- as.integer(runtime$cancel_batch %||% 20L)
  st$CANCEL_INTERVAL_SEC <- as.numeric(runtime$cancel_interval_sec %||% 30)
  st$DAEMON_IDLETIME_MS <- as.integer(runtime$idletime_ms %||% 600000L)
  st$DAEMON_WALLTIME_MIN_MS <-
    as.integer(runtime$daemon_walltime_min_ms %||% 1800000L)
  st$TASK_WALL_SAMPLE <- as.integer(runtime$task_wall_sample %||% 3L)
  ## Orphaned-task detector (.lb_stall_update()): this many launch cycles
  ## that end with no SLURM job and nothing collected reset the pool.
  st$STALL_CYCLES <- as.integer(runtime$stall_cycles %||% 3L)
  st$stall_cycles <- 0L
  st$stall_last_done <- -1L
  st$n_pool_resets <- 0L
  ## Time of this master's last daemon submission; a zero squeue count
  ## inside DAEMON_IDLETIME_MS of it is treated as unknown.
  st$last_launch_time <- NA_real_
  st$POLL_INTERVAL_SEC <-
    as.numeric(runtime$poll_interval_sec %||% if (is.null(cluster_cfg)) 1 else 30)
  st$PROGRESS_INTERVAL_SEC <-
    as.numeric(runtime$progress_interval_sec %||% 60)
  st$SQUEUE_CMD <- runtime$squeue_cmd %||% "squeue"
  st$SCANCEL_CMD <- runtime$scancel_cmd %||% "scancel"
  st$PKG_DIR <- runtime$pkg_dir %||% .lb_pkg_dir()
  ## Progressive assembly. Both default to TRUE: a sweep
  ## that keeps every checkpoint is the configuration that exhausts the
  ## inode quota, so it has to be asked for. `exec/run_sweep.R` asks for
  ## it with `--keep-ckpts`.
  st$ASSEMBLE <- !identical(runtime$assemble, FALSE)
  st$REMOVE_CKPTS <- !identical(runtime$remove_ckpts, FALSE)
  ## `--keep-draws`: the assembly writes the draws sidecar (R/draws.R).
  st$KEEP_DRAWS <- isTRUE(runtime[["keep_draws"]])
  st$ASSEMBLE_MAX_TRIES <- as.integer(runtime$assemble_max_tries %||% 3L)
  st$assembled <- new.env(parent = emptyenv())
  st$assemble_fail <- new.env(parent = emptyenv())
  st$n_assembled <- 0L
  st$OUT_DIRS <- character(0)
  st$attempt <- 0L
  st$config <- cluster_cfg
  st$excess_ticks <- 0L
  st$last_scancel <- -Inf
  st$observed_task_walls_sec <- numeric(0)
  st$task_completion_times <- numeric(0)
  st$master_start_time <- NA_real_
  st$last_throughput_log <- NA_real_
  st
}

## ── The function that runs on the daemon ──────────────────────────────

#' Run one task on a daemon
#'
#' The default `worker_fn` of [dispatch_with_respawn()]. It receives the
#' task as data (cell id, rep id, fold ids, sweep directory path,
#' method ids), never as a closure over the master's objects (those
#' objects do not exist on the daemon), and calls `run_task()` from
#' `R/worker.R`.
#'
#' The package is already loaded when this runs: the task wrapper
#' evaluates [daemon_setup_expr()] first, on every task, because
#' `everywhere()` reaches only the daemons connected at the time of the
#' call, and a streaming pool gains daemons throughout the sweep.
#'
#' # Retiring the daemon after a walltime decline
#'
#' `run_task()` declines a fold it cannot finish before SLURM kills the
#' job, and signals `lb_walltime` (`R/worker.R`). The folds it did
#' compute are on disk and the master requeues the rest, so no work is
#' lost. But the daemon now holds an allocation in which it can only
#' decline again, and every task that `mirai` sends it fails at once
#' until `idletime` expires. Therefore, with `WALLGUARD_SELFCANCEL`, the
#' daemon cancels its own SLURM job.
#'
#' That is `.lb_retire_daemon()`, called here after the condition is
#' caught and before it is re-signaled, so the master still sees a
#' walltime decline and still treats the task as retryable
#' (`.lb_is_walltime()`, the requeue of `.lb_run_attempt()`). The cancel
#' is `scancel --full --signal=TERM <jobid>`: it signals this job only
#' (by id, never another job of the same name), and `--full` reaches the
#' batch shell and all its children. R ends on the SIGTERM, the shell's
#' TERM trap exits, and its EXIT trap removes the job's `TMPDIR`
#' (`.lb_cluster_preamble()`); `sacct` then shows exit code 143, as for
#' a normal mirai autoexit. Without `--signal`, `scancel --batch` sends
#' SIGKILL to the batch step: the EXIT trap does not run and the job's
#' `/tmp` directory stays on the node (exit code 0:9).
#'
#' @param task_row One task as a list: `task_id`, `cell`, `rep_id`,
#'   `fold_set`, `out_dir`, `n_folds`, `methods`.
#' @param pkg_dir Package directory on the daemon.
#' @param runtime Runtime options; `runtime$cells` (user
#'   [model_entry()] objects) and `runtime$methods` (user
#'   [method_entry()] objects) are registered first; `runtime$S` and
#'   `runtime$sampling` resolve the sampler settings.
#'   `runtime$wallguard_selfcancel`,
#'   `runtime$slurm_job_id` and `runtime$scancel_cmd` control the
#'   retirement above; each defaults to what the daemon's own
#'   environment says ([wallguard_selfcancel()], [slurm_job_id()]).
#' @return What `run_task()` returns, with the attribute
#'   `worker_task_wall_sec` (the elapsed time of `run_task()` on the
#'   daemon, in seconds).
#'   The master reads the checkpoints for the results and uses the
#'   attribute for the soft walltime of later daemons.
#' @export
run_task_on_daemon <- function(task_row, pkg_dir, runtime = list()) {
  ## Base constructs only, and no internal symbol by name: this function
  ## is shipped with its environment replaced by the daemon's
  ## `globalenv()` (`.lb_shippable()`), so `%||%` and every other
  ## package internal would be resolved on the search path, which holds
  ## them only under `devtools::load_all()`.
  if (is.null(runtime)) runtime <- list()
  ## User cells (model_entry() objects) are passed in the runtime;
  ## register them before the task's cell is resolved. A daemon serves
  ## one sweep, so the registration stays until the process stops.
  if (length(runtime$cells)) {
    push <- get0(".lb_push_cells", envir = asNamespace("loobench"), mode = "function")
    push(runtime$cells)
  }
  ## The user methods (method_entry() objects with their `estimate`
  ## function) come the same way; register them before the task resolves
  ## its method ids. The list can hold a derived audit row, which the
  ## daemon registers and never runs: the task names estimator ids only.
  if (length(runtime$methods)) {
    push_m <- get0(".lb_push_methods", envir = asNamespace("loobench"),
                   mode = "function")
    push_m(runtime$methods)
  }
  ## `[[` and not `$`: `$` matches a list name partially, and a runtime
  ## without `sampling` would return another element whose name starts
  ## with it.
  sampling <- runtime[["sampling"]]
  ## A sweep's sampler patch (chains, iter_warmup, adapt_delta, ...): the
  ## cell's own sampler with the patch on top, `iter_sampling = S /
  ## chains` (`.lb_sampling_with_patch()`, R/sweep_sampler.R).
  if (is.null(sampling) && length(runtime$sampler_patch)) {
    with_patch <- get0(".lb_sampling_with_patch", envir = asNamespace("loobench"),
                       mode = "function")
    sampling <- with_patch(task_row$cell, runtime$S, runtime$sampler_patch)
  }
  if (is.null(sampling)) sampling <- sampling_for(task_row$cell, runtime$S)
  ## The walltime guard needs the job end time, and only the daemon knows
  ## its own job id. Without this the guard has no effect on SLURM, and
  ## the decline that this function handles could never occur
  ## (`.lb_slurm_time_left()`).
  if (is.null(runtime$slurm_job_id)) runtime$slurm_job_id <- slurm_job_id()
  ## The deadline is resolved once per daemon process and passed as
  ## `slurm_end_time`, so the guard never calls `squeue` per fold
  ## (daemon_end_time(), R/cluster.R). If it cannot be
  ## resolved, the job id is withheld from the guard so that the
  ## per-fold fallback is not used either; the self-cancel below still
  ## finds the id through slurm_job_id().
  if (is.null(runtime$slurm_end_time)) {
    det <- get0("daemon_end_time", envir = asNamespace("loobench"),
                mode = "function")
    end <- if (is.function(det)) det(job_id = runtime$slurm_job_id) else NA_real_
    if (is.finite(end)) runtime$slurm_end_time <- end
    else runtime$slurm_job_id <- NULL
  }
  t0 <- proc.time()[["elapsed"]]
  res <- tryCatch(
    run_task(spec = task_row$cell, methods = task_row$methods,
             rep_id = task_row$rep_id, fold_set = task_row$fold_set,
             out_dir = task_row$out_dir, sampling = sampling,
             runtime = runtime),
    lb_walltime = function(cond) {
      retire <- get0(".lb_retire_daemon", mode = "function")
      if (is.null(retire))
        retire <- get0(".lb_retire_daemon", envir = asNamespace("loobench"),
                       mode = "function")
      if (is.function(retire)) retire(runtime)
      stop(cond)
    })
  ## The elapsed time of this task on the daemon. The master sizes the soft
  ## walltime of the next daemons from it (`compute_launch_args()`); a
  ## master-side clock would also count the time the task waited in the
  ## dispatcher.
  if (is.null(res)) res <- list()
  attr(res, "worker_task_wall_sec") <- proc.time()[["elapsed"]] - t0
  res
}

#' Cancel this daemon's own SLURM job after a walltime decline
#'
#' The `WALLGUARD_SELFCANCEL` function. It does nothing unless both
#' conditions hold, so it cannot cancel a job outside SLURM or inside
#' a master that hosts its own local daemons:
#'
#' 1. `runtime$wallguard_selfcancel`, defaulting to
#'    [wallguard_selfcancel()], that is `WALLGUARD_SELFCANCEL=1`, which only
#'    the sbatch preamble (`.lb_cluster_preamble()`) sets;
#' 2. a job id: `runtime$slurm_job_id`, defaulting to [slurm_job_id()].
#'
#' `runtime$scancel_cmd` is the injection point of the tests: they point
#' it at a stub and assert on the arguments, so no `scancel` runs.
#'
#' @param runtime The daemon's runtime list.
#' @return Invisibly, the job id passed to `scancel`, or `""` when
#'   nothing was cancelled.
#' @noRd
.lb_retire_daemon <- function(runtime = list()) {
  runtime <- runtime %||% list()
  armed <- runtime$wallguard_selfcancel
  if (is.null(armed)) armed <- wallguard_selfcancel()
  if (!isTRUE(armed)) return(invisible(""))
  jid <- as.character(runtime$slurm_job_id %||% slurm_job_id())[1L]
  if (!length(jid) || is.na(jid) || !nzchar(jid)) return(invisible(""))
  cmd <- as.character(runtime$scancel_cmd %||% "scancel")[1L]
  lb_log("[daemon] wallguard: retiring this daemon (%s --full --signal=TERM %s)",
         cmd, jid)
  tryCatch(
    suppressWarnings(system2(cmd, c("--full", "--signal=TERM", jid),
                             stdout = FALSE, stderr = FALSE)),
    error = function(e) lb_log("[daemon] wallguard: scancel failed: %s",
                               conditionMessage(e)))
  invisible(jid)
}

## The function that `mirai_map` calls. Its arguments are the columns
## of the task frame plus `.args`. It evaluates the per-task bootstrap
## ([daemon_setup_expr()]) and hands
## the task to `worker_fn` as one list.
##
## It must not close over anything: `.lb_shippable()` sets its
## environment to the daemon's global environment before dispatch, since
## serializing a closure of the package namespace would make the daemon
## try to `loadNamespace("loobench")` before the package is loaded there.
## `setup_expr`, `pkg_dir` and `runtime` carry defaults so that a `NULL`
## dropped on the way through `.args` cannot turn into a missing
## argument.
.lb_task_wrapper <- function(task_id, cell, rep_id, fold_set, out_dir,
                             n_folds, methods, worker_fn, setup_expr = NULL,
                             pkg_dir = ".", runtime = list()) {
  if (!is.null(setup_expr)) eval(setup_expr, envir = globalenv())
  worker_fn(task_row = list(task_id = task_id, cell = cell, rep_id = rep_id,
                            fold_set = fold_set, out_dir = out_dir,
                            n_folds = n_folds, methods = methods),
            pkg_dir = pkg_dir, runtime = runtime)
}

## Make a function safe to serialize to a daemon: its environment becomes
## the daemon's global environment, so nothing from the master's session
## is sent with it and nothing is looked up in a namespace that does not
## exist on the daemon yet. A `worker_fn` must therefore take every input
## through its arguments.
##
## The source references are removed too. Under `devtools::load_all()`
## each one holds its whole source file (about 1 MiB), and `mirai_map()`
## serializes the function once per task. The queued payloads stay in
## the master process until a daemon takes them: two such functions add
## about 2 MiB of master memory per task.
.lb_shippable <- function(f) {
  if (!is.function(f)) stop("worker_fn must be a function")
  f <- utils::removeSource(f)
  environment(f) <- globalenv()
  f
}

## The token that identifies a walltime decline in the text of an error.
## mirai delivers a failed task as a `miraiError`, a character string of
## the message: the condition class is lost at the daemon boundary.
## `R/worker.R` therefore puts the class name in the message itself
## ("lb_walltime: WALLGUARD <cell> rep <n>: ..."), and one token is
## matched here. One token, not a list: a second spelling is a second
## string to keep identical with `R/worker.R`, and two spellings can
## become different. `tests/testthat/test-worker.R` asserts that the
## message the worker signals carries the token.
.LB_WALLTIME_TOKEN <- "lb_walltime"

## A walltime decline carries no lost work: the folds it did compute are
## on disk, and the task is requeued rather than counted as a failure.
.lb_is_walltime <- function(rd) {
  if (inherits(rd, "lb_walltime")) return(TRUE)
  txt <- tryCatch(paste(as.character(rd), collapse = " "),
                  error = function(e) "")
  grepl(.LB_WALLTIME_TOKEN, txt, fixed = TRUE)
}

.lb_connections <- function() {
  n <- tryCatch(mirai::status()$connections, error = function(e) 0L)
  if (is.null(n) || !length(n) || is.na(n)) 0L else as.integer(n)
}

## ── Dispatch ──────────────────────────────────────────────────────────

#' Dispatch a task list, replacing daemons as they stop
#'
#' The outer-retry + inner-poll + auto-respawn loop. With it, one launch
#' continues without intervention after SLURM walltime kills, stopped
#' daemons and a wrong per-task walltime estimate:
#'
#' * **streaming dispatch.** Tasks start on the first daemon that
#'   connects; there is no wait-for-all barrier (it can deadlock under
#'   SLURM queueing). The task function, the task data and `pkg_dir` are
#'   passed through `.args`, so a daemon that connects late works the
#'   same as one that connected first.
#' * **auto-respawn.** Every `RESPAWN_INTERVAL_SEC` the master compares
#'   `count_slurm_jobs()` (PENDING + RUNNING) with
#'   `min(N_WORKERS, tasks still out)` and closes the gap with
#'   `launch_remote()`, at most `LAUNCH_CHUNK` per tick. It never calls
#'   `daemons(n)`, which resets the pool. The launch condition is
#'   `n_progress > 0 || n_slurm == 0`. While daemons exist, the pool
#'   grows only after progress; a pool with no daemon can start new
#'   daemons. `n_progress` counts finished tasks plus walltime declines
#'   that wrote at least one fold, so a sweep whose tasks run longer than
#'   one daemon still grows its pool.
#' * **shrinking.** An excess must stay for two ticks (`squeue` shows new
#'   submissions with a delay), and then at most `CANCEL_BATCH` PENDING
#'   jobs are cancelled per `CANCEL_INTERVAL_SEC`; RUNNING jobs are never
#'   cancelled.
#' * **in-attempt requeue.** A failed or walltime-declined task is
#'   re-dispatched immediately, with its remaining folds only, up to
#'   `REQUEUE_MAX_TRIES` tries. A task whose methods need
#'   `all_folds` is re-dispatched with its full fold set: `run_task()`
#'   refuses a partial rep, and the rep-level IJ total needs every
#'   fold. Its resume skips the folds already on disk and re-harvests
#'   their IJ terms, so the retry costs only the missing folds.
#' * **outer attempts.** Up to `MAX_ATTEMPTS` passes, each one re-reading
#'   completion from disk, so a task killed at 17 of 18 folds finishes
#'   the 18th on the next pass.
#' * **the persisted-result rule.** A task is done when its checkpoints
#'   exist, never because `mirai` returned a value.
#' * **progressive assembly.** Each poll, every rep whose folds are all
#'   on disk and whose tasks have all resolved is assembled into its
#'   per-rep file and its `_folds/` directory is deleted, so the peak
#'   file count of the sweep is "reps in progress", not "reps in the
#'   sweep" (the cluster file system has an inode quota). The prune
#'   occurs only after the per-rep file is read back with `n_folds`
#'   rows; an assembly error is logged and the checkpoints are kept.
#'   `runtime$remove_ckpts = FALSE` keeps them always,
#'   `runtime$assemble = FALSE` turns the pass off.
#' * **heartbeat.** `<out_dir>/_master_heartbeat` is rewritten every
#'   poll with the timestamp, the pid and the done / remaining counts,
#'   so an external watcher can tell a running master from a stopped one
#'   whose daemons are still queued.
#'
#' `cluster_cfg = NULL` selects local daemons: `--test` and short local
#' checks. Daemons that the caller started are left alone, and the
#' respawn code is inactive, because there is no SLURM queue to count.
#'
#' `worker_fn` must take every input through its arguments: its
#' environment is replaced with the daemon's global environment before it
#' is shipped.
#'
#' @param tasks Task frame from [build_tasks()].
#' @param worker_fn `function(task_row, pkg_dir, runtime)`; defaults to
#'   [run_task_on_daemon()].
#' @param n_workers Target pool size.
#' @param cluster_cfg [cluster_config_for()] result, or `NULL` for local
#'   daemons.
#' @param controls_file Path of the live controls file, or `NULL`.
#' @param runtime Runtime options. Recognized here: `time`, `mem`,
#'   `cpus`, `site`, `job_name`, `pkg_dir`, `setup_expr`,
#'   `margin_factor`, `max_attempts`, `respawn_interval_sec`,
#'   `requeue_max_tries`, `launch_chunk`, `cancel_batch`,
#'   `cancel_interval_sec`, `idletime_ms`, `daemon_walltime_min_ms`,
#'   `task_wall_sample`, `poll_interval_sec`, `progress_interval_sec`,
#'   `squeue_cmd`, `scancel_cmd`, `assemble`, `remove_ckpts`,
#'   `keep_draws` (the assembly writes the draws sidecar; the daemons
#'   store the draws on the checkpoints), `assemble_max_tries`.
#'   Everything in it also reaches the daemons, so
#'   keep it small and serializable.
#' @return Invisibly, a list with `n_tasks`, `n_done`, `n_failed`,
#'   `n_retired`, `n_requeued`, `n_attempts` and `n_assembled`.
#' @export
dispatch_with_respawn <- function(tasks, worker_fn = run_task_on_daemon,
                                  n_workers = 100L, cluster_cfg = NULL,
                                  controls_file = NULL, runtime = list()) {
  if (!requireNamespace("mirai", quietly = TRUE))
    stop("dispatch_with_respawn(): mirai is required")
  if (!is.data.frame(tasks))
    stop("dispatch_with_respawn(): `tasks` must be a build_tasks() frame")
  local_daemons <- is.null(cluster_cfg)
  site <- runtime$site %||% runtime$site_def$name %||%
    if (local_daemons) "local"
  ## The respawn loop counts its own SLURM jobs by the job name. If
  ## it does not match the `--job-name` of `cluster_config_for()`, every
  ## tick sees zero jobs, the deficit never closes, and the master
  ## submits a new pool every 30 s. A refusal of the launch costs less
  ## than a later detection.
  job_name <- runtime$job_name
  if (!local_daemons && (is.null(job_name) || !nzchar(job_name)))
    stop(paste0("dispatch_with_respawn(): runtime$job_name is required for a ",
                "SLURM site, and must be the --job-name that ",
                "cluster_config_for() put in the preamble"))
  ## A controls-file edit rebuilds the cluster configuration from the site.
  if (is.null(site))
    stop(paste0("dispatch_with_respawn(): runtime$site or runtime$site_def is ",
                "required for a SLURM dispatch"), call. = FALSE)
  job_name <- job_name %||% "loobench"
  st <- .lb_master_state(n_workers, cluster_cfg, runtime, site, job_name)
  out <- list(n_tasks = nrow(tasks), n_done = 0L, n_failed = 0L,
              n_retired = 0L, n_requeued = 0L, n_attempts = 0L,
              n_assembled = 0L)
  if (!nrow(tasks)) {
    lb_log("nothing to dispatch: the task list is empty")
    return(invisible(out))
  }
  st$OUT_DIRS <- unique(as.character(tasks$out_dir))
  st$master_start_time <- proc.time()[["elapsed"]]
  index_all <- .lb_assembly_index(tasks)

  done <- .lb_done_mask(tasks)
  if (all(done)) {
    lb_log("all %d tasks already complete on disk", nrow(tasks))
    ## Still assemble: a launch that finds everything done is the resume
    ## of a sweep whose last reps were never assembled, and their
    ## checkpoints still use inodes.
    out$n_assembled <- .lb_assemble_ready(st, index_all)
    out$n_done <- nrow(tasks)
    .lb_write_heartbeat(st, list(state = "finished", tasks = nrow(tasks),
                                 done = nrow(tasks), remaining = 0L,
                                 failed = 0L, assembled = st$n_assembled))
    return(invisible(out))
  }
  n_launch <- max(1L, min(st$N_WORKERS, sum(!done)))
  .lb_write_initial_controls(controls_file, st)

  st$last_throughput_log <- st$master_start_time

  ## Daemons. A local pool the caller already started is left alone (and
  ## left running): `daemons(n)` would reset it.
  started_here <- FALSE
  if (local_daemons) {
    if (.lb_connections() < 1L) {
      lb_log("launching %d local daemons", n_launch)
      .lb_start_local_pool(n_launch)
      started_here <- TRUE
      Sys.sleep(0.5)
    }
  } else {
    lb_log("launching %d SLURM daemons (job-name %s)", n_launch, job_name)
    .lb_start_slurm_pool(st, n_launch)
    st$last_launch_time <- proc.time()[["elapsed"]]
    started_here <- TRUE
    Sys.sleep(2)
    lb_log("daemons connected so far: %d", .lb_connections())
  }
  on.exit(if (started_here) try(mirai::daemons(0), silent = TRUE), add = TRUE)

  worker_fn <- .lb_shippable(worker_fn)
  wrapper <- .lb_shippable(.lb_task_wrapper)
  task_args <- list(worker_fn = worker_fn,
                    setup_expr = runtime$setup_expr,
                    pkg_dir = st$PKG_DIR, runtime = runtime)

  attempt <- 0L
  dispatched <- 0L
  while (attempt < st$MAX_ATTEMPTS) {
    attempt <- attempt + 1L
    st$attempt <- attempt
    done <- .lb_done_mask(tasks)
    remaining <- tasks[!done, , drop = FALSE]
    lb_log("attempt %d: %d done, %d remaining", attempt, sum(done),
           nrow(remaining))
    ## The pass that finds nothing left is the completion check, not an
    ## attempt: `n_attempts` counts the passes that dispatched work.
    if (!nrow(remaining)) break
    dispatched <- dispatched + 1L
    res <- .lb_run_attempt(remaining, wrapper, task_args, st, controls_file,
                           local_daemons)
    out$n_failed <- res$n_failed
    out$n_retired <- out$n_retired + res$n_retired
    out$n_requeued <- out$n_requeued + res$n_requeued
  }
  if (attempt >= st$MAX_ATTEMPTS && any(!.lb_done_mask(tasks)))
    lb_log("WARNING: hit MAX_ATTEMPTS=%d with %d tasks incomplete",
           st$MAX_ATTEMPTS, sum(!.lb_done_mask(tasks)))

  if (!local_daemons) {
    ## Remaining race: daemons submitted just before the last task
    ## finished would otherwise queue, start with no master to connect
    ## to, and stay idle for their allocation.
    scancel_excess_pending(job_name, st$CANCEL_BATCH, st$SQUEUE_CMD,
                           st$SCANCEL_CMD)
  }
  ## One last assembly pass over every rep of the sweep, not only over
  ## the reps of the last attempt: a rep finished by the last task of an
  ## earlier attempt is ready now, and this is the last chance to prune
  ## its checkpoints before the process exits.
  n_final <- .lb_assemble_ready(st, index_all)
  if (n_final > 0L)
    lb_log("assembly: %d rep(s) assembled after dispatch", n_final)
  out$n_assembled <- st$n_assembled
  out$n_attempts <- dispatched
  out$n_done <- sum(.lb_done_mask(tasks))
  lb_log("dispatch finished: %d/%d done, %d failed, %d walltime-declined, %d requeued, %d attempts, %d rep(s) assembled",
         out$n_done, out$n_tasks, out$n_failed, out$n_retired,
         out$n_requeued, out$n_attempts, out$n_assembled)
  ## The wall times that sized the daemons' soft walltime
  ## (compute_launch_args()).
  walls <- st$observed_task_walls_sec
  if (length(walls))
    lb_log("task walls (worker): n=%d, median %.1f min, q95 %.1f min, max %.1f min",
           length(walls), stats::median(walls) / 60,
           as.numeric(stats::quantile(walls, 0.95)) / 60, max(walls) / 60)
  else lb_log("task walls (worker): none reported")
  .lb_write_heartbeat(st, list(state = "finished", tasks = out$n_tasks,
                               done = out$n_done,
                               remaining = out$n_tasks - out$n_done,
                               failed = out$n_failed,
                               assembled = out$n_assembled))
  invisible(out)
}

## One outer attempt: dispatch `remaining`, poll until every task has
## resolved (or used all its requeue tries), respawn daemons during the
## poll. Returns the attempt's counters.
.lb_run_attempt <- function(remaining, wrapper, task_args, st, controls_file,
                            local_daemons) {
  n <- nrow(remaining)
  task_df <- remaining[c("task_id", "cell", "rep_id", "fold_set", "out_dir",
                         "n_folds", "methods")]
  rownames(task_df) <- NULL
  raw <- mirai::mirai_map(task_df, wrapper, .args = task_args)

  index <- .lb_assembly_index(remaining)
  collected <- logical(n)
  tries <- rep(1L, n)
  ## Folds still pending for each task at its last dispatch. A walltime
  ## decline that shrank this number made progress and is requeued
  ## without consuming a try (see the requeue branch below).
  pend_prev <- vapply(seq_len(n), function(i)
    length(.lb_pending_folds(.lb_task_at(remaining, i))), integer(1))
  slot <- vector("list", n)
  ## Time at which a task that returned normally was first seen without
  ## its files on disk (NA: not waiting). See OUTPUT_GRACE_SEC.
  wait_since <- rep(NA_real_, n)
  n_fail <- 0L
  n_retired <- 0L
  n_requeued <- 0L
  t_start <- proc.time()[["elapsed"]]
  last_respawn <- t_start
  last_progress <- t_start
  n_done <- 0L
  ## Walltime declines that wrote at least one fold: evidence for the
  ## respawn condition that daemons work, before any task has finished.
  n_progress_req <- 0L

  ## Re-dispatch one task alone, with its pending folds. mirai_map has
  ## already sent all its tasks, so a retry cannot go back into it.
  ##
  ## Exception: a task whose methods need every fold of the rep. Sending
  ## it the pending folds only would (a) make `run_task()` refuse it
  ## (it checks `fold_set` against the whole rep before the full fit)
  ## and (b) lose the rep-level IJ sidecar even if it did not, because
  ## that total is built from the terms of every fold. The worker's own
  ## resume makes the full set fast: a fold whose checkpoint is on disk
  ## is skipped and its `"ij_terms"` attribute is re-harvested from the
  ## stored frame, so the requeued task recomputes only what is missing
  ## and still writes the sidecar.
  requeue_one <- function(i) {
    task <- .lb_task_at(remaining, i)
    pending <- .lb_pending_folds(task)
    keep_all <- .lb_task_needs_all_folds(task, st$RUNTIME)
    if (keep_all && length(pending) && length(pending) < length(task$fold_set))
      lb_log(paste0("requeue: %s rep %d needs all_folds; re-sending all %d ",
                    "fold(s), not the %d still missing (the worker skips ",
                    "the %d already on disk)"),
             task$cell, task$rep_id, length(task$fold_set), length(pending),
             length(task$fold_set) - length(pending))
    row <- list(task_id = task$task_id, cell = task$cell,
                rep_id = task$rep_id,
                fold_set = if (keep_all) as.integer(task$fold_set)
                           else if (length(pending)) pending else task$fold_set,
                out_dir = task$out_dir, n_folds = task$n_folds,
                methods = task$methods)
    mirai::mirai(do.call(.WFN, .WARGS), .WFN = wrapper,
                 .WARGS = c(row, task_args))
  }

  repeat {
    for (i in which(!collected)) {
      m <- if (is.null(slot[[i]])) raw[[i]] else slot[[i]]
      if (mirai::unresolved(m)) next
      rd <- m$data
      task <- .lb_task_at(remaining, i)
      ok <- .lb_task_done(task)
      ## A task that returned (no error value, so also no walltime
      ## decline) has written its files. When the master cannot see them
      ## yet, it waits OUTPUT_GRACE_SEC before it counts the try as
      ## failed: a requeue would compute the task a second time.
      if (!ok && !mirai::is_error_value(rd)) {
        t_now <- proc.time()[["elapsed"]]
        if (is.na(wait_since[i])) {
          wait_since[i] <- t_now
          lb_log("task %d (%s rep %d) returned, its files are not visible yet; re-checking for %.0f s",
                 task$task_id, task$cell, task$rep_id, st$OUTPUT_GRACE_SEC)
          next
        }
        if (t_now - wait_since[i] < st$OUTPUT_GRACE_SEC) next
      }
      if (ok && !is.na(wait_since[i]))
        lb_log("task %d (%s rep %d): files visible after %.0f s",
               task$task_id, task$cell, task$rep_id,
               proc.time()[["elapsed"]] - wait_since[i])
      wait_since[i] <- NA_real_
      retire <- !ok && .lb_is_walltime(rd)
      if (retire) n_retired <- n_retired + 1L
      ## A walltime decline that made progress does not count as a try.
      ## An `all_folds` task (the IJ rows: one task per rep, ~3 daemon
      ## lifetimes) is declined about three times by design. A cap of
      ## REQUEUE_MAX_TRIES on those declines holds such reps back until
      ## the whole outer attempt ends, which can be many hours. A decline
      ## that did not shrink the pending set still counts, so a task that
      ## can never advance cannot repeat without end.
      if (retire) {
        pend_now <- length(.lb_pending_folds(task))
        if (pend_now < pend_prev[i]) {
          pend_prev[i] <- pend_now
          slot[[i]] <- requeue_one(i)
          n_requeued <- n_requeued + 1L
          n_progress_req <- n_progress_req + 1L
          lb_log("requeue: task %d (%s rep %d, walltime-declined after progress, %d fold(s) left; not counted)",
                 task$task_id, task$cell, task$rep_id, pend_now)
          next
        }
      }
      if (!ok && tries[i] < st$REQUEUE_MAX_TRIES) {
        tries[i] <- tries[i] + 1L
        slot[[i]] <- requeue_one(i)
        n_requeued <- n_requeued + 1L
        ## The error text of a first try: without it, an error that the
        ## retry does not repeat leaves no trace in the master log.
        lb_log("requeue: task %d (%s rep %d, %s, try %d/%d)%s", task$task_id,
               task$cell, task$rep_id,
               if (retire) "walltime-declined" else "failed", tries[i],
               st$REQUEUE_MAX_TRIES,
               if (retire) "" else paste0(": ", .lb_task_err_text(rd)))
        next
      }
      collected[i] <- TRUE
      if (ok) {
        now <- proc.time()[["elapsed"]]
        st$observed_task_walls_sec <- c(st$observed_task_walls_sec,
                                        .lb_task_wall_obs(rd, st$SBATCH_TIME_MS))
        st$task_completion_times <- c(st$task_completion_times, now)
      } else if (!retire) {
        n_fail <- n_fail + 1L
        lb_log("FAILED task %d (%s rep %d, folds %d-%d): %s", task$task_id,
               task$cell, task$rep_id, min(task$fold_set), max(task$fold_set),
               .lb_task_err_text(rd))
      }
    }

    now <- proc.time()[["elapsed"]]
    n_done <- sum(collected)

    ## Assemble and prune every rep that is ready, then tell the watcher
    ## that this master is running. Both cost little (one directory
    ## listing per unassembled rep, one rename per sweep directory). Both
    ## must occur while the sweep runs, not at the end of it: the inode
    ## budget and the detection of a stopped master are useful only
    ## before the damage occurs.
    .lb_assemble_ready(st, index, collected)
    .lb_write_heartbeat(st, list(
      state = "dispatching", attempt = st$attempt, tasks = n, done = n_done,
      remaining = n - n_done, failed = n_fail, retired = n_retired,
      requeued = n_requeued, assembled = st$n_assembled,
      daemons = if (local_daemons) NA_integer_ else .lb_connections()))

    if (!local_daemons && now - last_respawn > st$RESPAWN_INTERVAL_SEC) {
      .lb_apply_control_vals(st, .lb_read_controls(controls_file))
      .lb_respawn_tick(st, n_done, sum(!collected),
                       n_progress = n_done + n_progress_req)
      if (is.na(st$last_throughput_log) || now - st$last_throughput_log > 300) {
        lb_log("throughput: %s elapsed | %d tasks | %.1f/h cumulative",
               .lb_fmt_dur(now - st$master_start_time),
               length(st$task_completion_times),
               length(st$task_completion_times) /
                 max((now - st$master_start_time) / 3600, 1e-6))
        st$last_throughput_log <- now
      }
      last_respawn <- now
    }

    if (all(collected)) break
    if (now - last_progress > st$PROGRESS_INTERVAL_SEC) {
      rate <- if (n_done > 0) n_done / (now - t_start) else 0
      lb_log("%s | %d/%d done | %d failed | ETA %s",
             .lb_fmt_dur(now - t_start), n_done, n, n_fail,
             if (rate > 0) .lb_fmt_dur((n - n_done) / rate) else "--:--:--")
      last_progress <- now
    }
    Sys.sleep(st$POLL_INTERVAL_SEC)
  }
  lb_log("attempt done: %d/%d tasks, %d failed, %d walltime-declined, %d requeued",
         n_done, n, n_fail, n_retired, n_requeued)
  list(n_failed = n_fail, n_retired = n_retired, n_requeued = n_requeued)
}

## Orphaned-task detector. A daemon that stops without a TCP reset (an
## OOM kill on a node that then hangs, a network partition) leaves its
## tasks "executing" in the dispatcher with no end: no result, no
## errorValue. The master then launches `target = n_uncollected` new
## daemons per cycle. They get no task (the stuck tasks stay assigned to
## the stopped daemon), stay idle until DAEMON_IDLETIME_MS, and the
## cycle repeats. Without this detector a master can stay in that loop
## for days, with hundreds of cycles of idle jobs for 1 or 2 uncollected
## tasks.
##
## The signature that cannot be a healthy sweep: `squeue` shows no job
## of this master (a running task always has one) while tasks are uncollected,
## seen on STALL_CYCLES launch cycles in a row with the collected count
## unchanged between them. Each cycle is one idle daemon lifetime, so
## three cycles is ~30 min plus queue wait. Returns TRUE when the pool
## must be reset. Pure apart from `st`, so it is unit-tested without
## SLURM.
.lb_stall_update <- function(st, n_slurm, n_done, n_uncollected) {
  ## An NA count is a failed squeue, not an empty queue: no evidence
  ## either way, the counter is left as it is.
  if (is.na(n_slurm) || n_slurm > 0L || n_uncollected < 1L) {
    return(FALSE)
  }
  if (identical(as.integer(n_done), as.integer(st$stall_last_done))) {
    st$stall_cycles <- st$stall_cycles + 1L
  } else {
    st$stall_cycles <- 1L
    st$stall_last_done <- as.integer(n_done)
  }
  if (st$stall_cycles < st$STALL_CYCLES) return(FALSE)
  st$stall_cycles <- 0L
  st$stall_last_done <- -1L
  TRUE
}

## `daemons(0)` resolves every unresolved mirai with errorValue 19
## (mirai 2.x, "Connection reset"); the poll loop then treats each one
## like any other failed task: checks the disk, requeues it with its
## pending folds, or leaves it to the next outer attempt. The new
## pool is started the same way as the first one (dispatch_with_respawn()).
.lb_reset_pool <- function(st, launch_n) {
  st$n_pool_resets <- st$n_pool_resets + 1L
  lb_log("STALL: no SLURM job for %d launch cycles with tasks running and nothing collected; resetting the daemon pool (reset %d), relaunching %d",
         st$STALL_CYCLES, st$n_pool_resets, launch_n)
  try(mirai::daemons(0), silent = TRUE)
  tryCatch(
    .lb_start_slurm_pool(st, launch_n),
    error = function(e) lb_log("daemons() ERROR after reset: %s",
                               conditionMessage(e)))
  st$last_launch_time <- proc.time()[["elapsed"]]
  invisible(launch_n)
}

## Start a pool of `n` SLURM daemons: the first start in
## dispatch_with_respawn() and the restart in .lb_reset_pool(). Later
## daemons come from `launch_remote()` in .lb_respawn_tick(). All three
## pass `output = TRUE`: with mirai's default FALSE the daemon discards
## its stdout and stderr, and the SLURM `--output` file
## (`.lb_daemon_log_path()`) stays empty.
.lb_start_slurm_pool <- function(st, n) {
  mirai::daemons(n = n, url = mirai::host_url(), remote = st$config,
                 idletime = st$DAEMON_IDLETIME_MS,
                 walltime = st$DAEMON_WALLTIME_MIN_MS,
                 maxtasks = .Machine$integer.max, output = TRUE)
}

## Start `n` local daemons: a sweep with `--site local`, which is also
## the one-allocation mode (`sweep_job_script()`).
## `output = TRUE` sends the daemons' stdout and stderr to the master's
## stdout, so the master log (the sbatch log in that mode) also holds the
## worker lines and the cause of a task error, e.g. compiler output. The
## cost is about 2 lines (~140 bytes) per fold in the master log.
.lb_start_local_pool <- function(n) {
  mirai::daemons(n, output = TRUE)
}

## One respawn tick: size the pool from both sides. Growing is capped at
## LAUNCH_CHUNK per tick, shrinking needs two consecutive excess ticks
## and cancels at most CANCEL_BATCH PENDING jobs per CANCEL_INTERVAL_SEC.
##
## The launch condition needs evidence that daemons work:
## `n_progress > 0` (a task finished, or a task was declined at its
## walltime after it wrote at least one fold) or an empty queue.
## `n_progress` defaults to `n_done`. A sweep whose tasks run longer than
## one daemon finishes no task in the first daemon lifetime. A condition
## on `n_done` alone would keep the pool at the size of the first
## relaunch chunk until every daemon of that chunk retires. The stall
## detector still uses `n_done`.
.lb_respawn_tick <- function(st, n_done, n_uncollected, n_progress = n_done) {
  n_slurm <- count_slurm_jobs(st$JOB_NAME, st$SQUEUE_CMD)
  if (is.na(n_slurm)) {
    ## No launch, no cancel, no stall count on a failed squeue: the
    ## next tick is 30 s away and the pool is unchanged by waiting.
    st$squeue_failures <- (st$squeue_failures %||% 0L) + 1L
    if (st$squeue_failures == 1L || st$squeue_failures %% 20L == 0L)
      lb_log("respawn: squeue failed (%d so far); tick skipped",
             st$squeue_failures)
    return(invisible(n_slurm))
  }
  ## A count of zero inside one daemon lifetime of this master's last
  ## launch is not credible either: the submitted jobs must still exist
  ## (PENDING or RUNNING) until idletime can have released them. Under
  ## load `squeue` can return an empty listing with exit 0; one tick
  ## after a launch of 24, `n_slurm = 0` then doubles the pool to 48, and
  ## the exit-status guard above does not see it.
  now <- proc.time()[["elapsed"]]
  if (n_slurm == 0L && is.finite(st$last_launch_time) &&
        now - st$last_launch_time < st$DAEMON_IDLETIME_MS / 1000) {
    st$squeue_failures <- (st$squeue_failures %||% 0L) + 1L
    lb_log("respawn: squeue says 0 jobs %.0f s after a launch; not credible, tick skipped",
           now - st$last_launch_time)
    return(invisible(NA_integer_))
  }
  target <- min(st$N_WORKERS, n_uncollected)
  if (.lb_stall_update(st, n_slurm, n_done, n_uncollected)) {
    .lb_reset_pool(st, max(1L, min(st$LAUNCH_CHUNK, target)))
    return(invisible(n_slurm))
  }
  deficit <- target - n_slurm
  if (deficit > 0L && (n_progress > 0L || n_slurm == 0L)) {
    launch_n <- min(deficit, st$LAUNCH_CHUNK)
    args <- compute_launch_args(st)
    lb_log("respawn: n_slurm=%d target=%d deficit=+%d launching=%d %s",
           n_slurm, target, deficit, launch_n, args$explain)
    ## `output = TRUE`: the daemon's stdout and stderr go to the SLURM
    ## job's `--output` file (`.lb_daemon_log_path()`); with the default
    ## FALSE, mirai discards them, and with them the cause of a task
    ## error such as the compiler output of a failed Stan compile.
    tryCatch(
      mirai::launch_remote(n = launch_n, remote = st$config,
                           walltime = args$walltime, maxtasks = args$maxtasks,
                           idletime = st$DAEMON_IDLETIME_MS, output = TRUE),
      error = function(e) lb_log("launch_remote ERROR: %s",
                                 conditionMessage(e)))
    st$last_launch_time <- proc.time()[["elapsed"]]
  } else if (deficit < 0L) {
    st$excess_ticks <- st$excess_ticks + 1L
    now <- proc.time()[["elapsed"]]
    if (st$excess_ticks >= 2L &&
        now - st$last_scancel >= st$CANCEL_INTERVAL_SEC) {
      n_cancel <- min(-deficit, st$CANCEL_BATCH)
      n_cancelled <- scancel_excess_pending(st$JOB_NAME, n_cancel,
                                            st$SQUEUE_CMD, st$SCANCEL_CMD)
      st$last_scancel <- now
      if (n_cancelled > 0L)
        lb_log("respawn: n_slurm=%d > target=%d for %d ticks -> cancelled %d PENDING",
               n_slurm, target, st$excess_ticks, n_cancelled)
    } else {
      lb_log("respawn: n_slurm=%d > target=%d - waiting (squeue may not show the newest jobs yet)",
             n_slurm, target)
    }
  }
  if (deficit >= 0L) st$excess_ticks <- 0L
  invisible(n_slurm)
}
