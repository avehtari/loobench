#!/usr/bin/env Rscript
## run_queue.R --- the unattended sweep queue over `inst/manifest/sweeps.csv`.
##
## One R process on the login node of a SLURM cluster, inside one tmux
## session. It launches `exec/run_sweep.R` masters as child processes and
## keeps the pool inside the worker cap and the CPU-minute budget until
## every row of `inst/manifest/sweeps.csv` is done. It must run for two weeks
## without a human, so it holds no cluster state of its own. It derives
## all of its state again from `state.csv`, the tmux session list and the
## `EXIT=` line of the log of each master.
##
## Usage:
##   Rscript exec/run_queue.R [--queue inst/manifest/sweeps.csv]
##     [--rows 1:20,44] [--tags ref,slow] [--max-masters 3]
##     [--worker-cap 120] [--claim-cap-cpu-min 2400000] [--min-free-mem-gib 2]
##     [--stagger-sec 120] [--poll-sec 120] [--max-tries 3]
##     [--state refs_loobench/_queue/state.csv] [--root refs_loobench]
##     [--site <name> | --site-file F] [--cmdstan-isc PATH]
##     [--order cost-desc|manifest] [--include-nondefault] [--dry-run]
##
## The queue is no second scheduler. SLURM schedules the daemons;
## mirai inside each master schedules the tasks. This loop decides only
## when a master may start, with how many daemons (`--workers`), and how
## long a task of that master may be (`--batch-size`, `--time`). In a
## doubtful case it starts fewer masters.
##
## Per-task sizing: the queue cuts every row to about 4 h of work per
## task, from the cost model of `est_worker_h`, and sets the walltime to
## 1.5 times that (see LB_QUEUE_TASK_TARGET_H and `queue_plan_row()`).
## The rows that must run one task per rep (`fast` rows and `all_folds`
## (`ij`) rows) keep a walltime sized on the whole rep and get no `--batch-size`.
##
## IJ-MCSE rows: the manifest `ij_mcse` column (24 rows) is the only
## source. Such a row is launched with `run_sweep.R --ij-mcse`, runs one
## task per rep, and is sized from its per-rep wall time. The column must
## exist; `queue_row_ij_mcse()` stops when it does not, because a
## silent `FALSE` would launch 24 rows that `run_task()` then refuses.
##
## The six cluster rules it implements:
##
##   1.   masters started together over-submit, because `squeue` lags 5
##        to 30 s under load and each master's respawn loop then sees a
##        deficit. `--stagger-sec` is clamped to a minimum of 90 s.
##   2.   the per-user daemon ceiling. `--worker-cap` (default 120) is
##        the limit: the queue never claims more daemons
##        than that across its running masters.
##        The cap is a ceiling and not a target. A row also never gets
##        fewer than `min(n_tasks, 150)` daemons when the cap allows it
##        (with too few daemons a sweep runs for days).
##   3.   the per-user CPU-minute budget of the cluster account:
##        `workers x cpus x walltime_min <= --claim-cap-cpu-min`. Set
##        the cap below the limit of the account (for example 0.8 x
##        `GrpTRESRunMins`), so that a sweep that the user launches by
##        hand still fits next to the queue. Default: no cap.
##   4.   a bulk `scancel` causes task failures in the master. The queue
##        never cancels anything. `run_queue_launch.sh stop` kills the
##        queue only; the running masters continue until they finish.
##   5.   a master that stops orphans its daemons. The queue is
##        started by `exec/run_queue_launch.sh` inside tmux, never with
##        a bare `&`, and every master it starts goes through
##        `exec/run_sweep_launch.sh`, which does the same.
##   6.   the login node limits the memory of each user (cgroup
##        `memory.max`), and one master used about
##        0.5 GiB (measured for 1200-2400 tasks). Above the limit the kernel kills one process, often a
##        master. The queue starts a master only when `memory.max` minus
##        `memory.current` is at least `--min-free-mem-gib` (default 2;
##        0 turns the check off), and `--max-masters` defaults to 3.
##        Without a readable limit the check is skipped. For more
##        daemons, raise `--worker-cap`, not `--max-masters`.
##
## A restart is a normal event. The queue reads `--state` at start:
## `done` rows stay done, `running` rows are checked again against tmux
## (adopted if running, finished from their log if not), and `pending`
## rows queue again. A kill and a new start of the queue therefore lose
## no work and cost no compute.
##
## Exit status: 0 when every selected row is `done`, 1 otherwise.
##
## The pure functions above the main body are unit-tested by
## `tests/testthat/test-queue.R`, which sources this file with
## `LB_SOURCING_FOR_TEST <- TRUE` so the main body does not run.

## ── Constants ─────────────────────────────────────────────────────────

LB_QUEUE_VALUE_FLAGS <- c("--queue", "--rows", "--tags", "--max-masters",
                          "--worker-cap", "--claim-cap-cpu-min",
                          "--stagger-sec", "--poll-sec", "--max-tries",
                          "--state", "--root", "--site", "--site-file", "--cmdstan-isc",
                          "--order", "--min-free-mem-gib")
LB_QUEUE_SWITCHES    <- c("--dry-run", "--include-nondefault", "--help")
LB_QUEUE_ORDERS      <- c("cost-desc", "manifest")
LB_QUEUE_STATUSES    <- c("pending", "running", "done", "partial", "failed",
                          "skipped")

## Never more than this many daemons for one master, whatever the cap
## allows: the default daemon ceiling of one mirai master.
LB_QUEUE_MAX_WORKERS <- 150L
## Below this a master is not worth a queue slot; it waits for capacity
## instead. A row with fewer tasks than this uses its task count.
LB_QUEUE_MIN_WORKERS <- 4L
## Masters started closer together than this over-submit (rule 1).
LB_QUEUE_MIN_STAGGER <- 90L
## Free login-node memory (GiB) that a new master needs (rule 6): one
## master used about 0.5 GiB for 1200-2400 tasks; the rest is a margin
## for larger masters and other processes of the user.
LB_QUEUE_MIN_FREE_MEM_GIB <- 2
## The memory cgroup of the user on the login node (cgroup v2).
LB_QUEUE_CGROUP_DIR <- "/sys/fs/cgroup/user.slice/user-%s.slice"
## `exit 1` is a broken sweep. It gets one more launch, then it is
## `failed` and a human reads the log. `exit 2` is only unfinished, and
## its resume loses no work, so it uses `--max-tries`.
LB_QUEUE_FAIL_RETRIES <- 1L
## Session names go into tmux, into `--job-name` and into `squeue`.
LB_QUEUE_SESSION_MAX <- 30L
## Bytes of the log that `q_log_exit()` reads. The `EXIT=` line is the
## last line of the log, and a master log of many megabytes is read at
## every poll.
LB_QUEUE_LOG_TAIL_BYTES <- 65536L
## The ISC methods that get the walltime floor ([queue_row_isc_floor()]):
## `psis_int_la_isc` and `psis_mm_int_la_isc`, which needs the same
## full ISC pass. The other ISC methods ([queue_isc_ids()]) get the ISC
## CmdStan only.
LB_QUEUE_ISC_METHOD <- c("psis_int_la_isc", "psis_mm_int_la_isc")
## The walltime floor of `queue_plan_row()`. It applies to a reference
## row at S >= 16000 (the registry time is the S = 4000 figure) and to
## every row that carries a method of `LB_QUEUE_ISC_METHOD`: the ISC
## pass runs once per task and has no checkpoint, so a walltime kill
## during the pass loses all of it. Its per-rep wall time is measured
## on three cells only, so the per-task estimate of another cell can be
## too low.
LB_QUEUE_MIN_TIME <- "24:00:00"

## ── Per-task sizing (the 4 h target) ──────────────────────────────────
##
## The default batch of `R/master.R::.lb_batch_size` is
## `ceiling(n_folds / 8)`, i.e. 8 tasks per rep whatever the cell costs.
## On the heaviest cells that is a task of ~22 h (verbagg_group at the
## canonical S = 16000: 316 folds, ~1950 s per fold refit, 40 folds per
## task) on a 24 h daemon. Such a task completes only through its fold
## checkpoints. Every walltime kill loses the running fold and adds the
## queue wait of the next daemon.
##
## The queue therefore sizes the batch from the cost model instead of
## from the fold count: `floor(4 h / fold_wall)` folds per task. Four
## hours is short enough that a 24 h daemon runs 5 to 6 tasks, and long
## enough that the per-task fixed cost (one full fit per task) stays
## a small fraction of the task.
LB_QUEUE_TASK_TARGET_H <- 4
## A per-task wall time above this gets a full day of walltime rather than
## `1.5 x wall`: above 16 h the 1.5 margin would exceed the 24 h cap
## anyway, and the row is one where a kill is expensive.
LB_QUEUE_TASK_LONG_H <- 16
## Walltime = this many times the per-task wall time, rounded up to the
## hour. The margin covers the per-task full fit (which `est_worker_h`
## does not model), a slow node and the tail of the fold wall-time spread.
LB_QUEUE_TIME_MARGIN <- 1.5
## The maximum walltime of a task in hours, a common partition limit.
LB_QUEUE_MAX_TIME_H <- 24L

LB_QUEUE_STATE_COLS <- c("row_k", "cell", "S", "tag", "methods", "reps",
                         "status", "tries", "session", "jobname", "workers",
                         "cpus", "time", "claim_cpu_min", "n_tasks",
                         "est_worker_h", "started", "finished", "exit", "log")

LB_QUEUE_USAGE <- paste(
  "usage: Rscript exec/run_queue.R [--queue inst/manifest/sweeps.csv]",
  "         [--rows 1:20,44] [--tags ref,slow] [--max-masters 3]",
  "         [--worker-cap 120] [--claim-cap-cpu-min 2400000]",
  "         [--min-free-mem-gib 2]",
  "         [--stagger-sec 120] [--poll-sec 120] [--max-tries 3]",
  "         [--state refs_loobench/_queue/state.csv] [--root refs_loobench]",
  "         [--site <name> | --site-file F] [--cmdstan-isc PATH]",
  "         [--order cost-desc|manifest] [--include-nondefault] [--dry-run]",
  "exit status: 0 all rows done, 1 otherwise",
  sep = "\n")

## The package defines this operator in `R/utils.R` and does not export
## it, so a script environment cannot reach that definition.
`%||%` <- function(a, b) if (is.null(a) || length(a) == 0L) b else a

## ── Argument parsing (pure) ───────────────────────────────────────────
##
## The flag helpers below are the ones of the sweep CLI
## (`R/sweep_cli.R`), with the name of this script in their messages.
## The main body loads the package before it parses its arguments, so
## the queue calls those functions and keeps no copy of them: one
## accepted flag form for both command lines.

.q_normalise_argv <- function(argv) loobench:::.lb_normalise_argv(argv)

.q_value <- function(argv, flag)
  loobench:::.lb_flag_value(argv, flag, who = "run_queue.R")

.q_int <- function(x, flag, min = NA_integer_)
  loobench:::.lb_int(x, flag, who = "run_queue.R", min = min)

.q_num <- function(x, flag, min = NA_real_) {
  v <- suppressWarnings(as.numeric(x))
  if (length(v) != 1L || is.na(v))
    stop(sprintf("run_queue.R: %s must be a number, got '%s'", flag, x))
  if (!is.na(min) && v < min)
    stop(sprintf("run_queue.R: %s must be at least %s, got %s", flag,
                 format(min), format(v)))
  v
}

.q_split <- function(x) loobench:::.lb_split_ids(x)

#' The site of the masters
#'
#' `--site` or `--site-file` (not both); without them `LOOBENCH_SITE` or
#' `LOOBENCH_SITE_FILE` of [lb_config()] (not both). The site file
#' becomes an absolute path: the masters run in the package root.
#'
#' @param args [queue_parse_args()] result.
#' @param cfg [lb_config()] result.
#' @return `args` with `site` or `site_file` set.
queue_resolve_site <- function(args, cfg = lb_config()) {
  if (nzchar(args$site) && nzchar(args$site_file))
    stop("run_queue.R: give --site or --site-file, not both", call. = FALSE)
  if (!nzchar(args$site) && !nzchar(args$site_file)) {
    if (nzchar(cfg$site_env) && nzchar(cfg$site_file))
      stop(paste0("run_queue.R: LOOBENCH_SITE and LOOBENCH_SITE_FILE are both set; ",
                  "unset one, or give --site or --site-file"), call. = FALSE)
    args$site <- cfg$site_env
    args$site_file <- cfg$site_file
  }
  if (!nzchar(args$site) && !nzchar(args$site_file))
    stop(paste0("run_queue.R: give --site <name> or --site-file F, or set ",
                "LOOBENCH_SITE or LOOBENCH_SITE_FILE"), call. = FALSE)
  if (nzchar(args$site_file)) {
    if (!file.exists(args$site_file))
      stop(sprintf("run_queue.R: site file not found: %s", args$site_file),
           call. = FALSE)
    args$site_file <- normalizePath(args$site_file, mustWork = TRUE)
  }
  args
}

## The site flag of a master's command line.
queue_site_argv <- function(args) {
  if (nzchar(args$site_file %||% "")) c("--site-file", args$site_file)
  else if (nzchar(args$site %||% "")) c("--site", args$site)
  else stop("run_queue.R: no site; call queue_resolve_site() first", call. = FALSE)
}

#' Expand a `--rows` specification
#'
#' `"3"`, `"1:20"` and `"1:20,44,60:62"` all work. The result is sorted
#' and deduplicated, so a specification that overlaps itself cannot
#' queue a row twice.
#'
#' @param x the flag value, or `NULL` / `""` for "every row".
#' @return An integer vector, empty when `x` selects nothing.
queue_parse_rows <- function(x) {
  if (is.null(x) || !nzchar(x)) return(integer(0))
  parts <- .q_split(x)
  out <- unlist(lapply(parts, function(p) {
    if (grepl("^[0-9]+:[0-9]+$", p)) {
      ab <- as.integer(strsplit(p, ":", fixed = TRUE)[[1L]])
      seq.int(min(ab), max(ab))
    } else if (grepl("^[0-9]+$", p)) {
      as.integer(p)
    } else {
      stop(sprintf("run_queue.R: --rows cannot read '%s' (use a:b or k)", p))
    }
  }))
  sort(unique(as.integer(out)))
}

#' Parse the queue command line
#'
#' Pure: no file is read and no environment variable is consulted. The
#' defaults are the ones of the header, and the two that are not free
#' choices are enforced here: `--stagger-sec` is clamped up to 90 s
#' (masters started closer together over-submit), and `--order` must be
#' one of [LB_QUEUE_ORDERS].
#'
#' @param argv character vector, normally `commandArgs(trailingOnly = TRUE)`.
#' @return A named list of resolved settings, plus `$warnings` and
#'   `$argv`.
queue_parse_args <- function(argv) {
  argv <- .q_normalise_argv(argv)
  flags <- grep("^--", argv, value = TRUE)
  unknown <- setdiff(flags, c(LB_QUEUE_VALUE_FLAGS, LB_QUEUE_SWITCHES))
  if (length(unknown))
    stop(sprintf("run_queue.R: unknown flag(s): %s\nknown flags: %s\n%s",
                 paste(unknown, collapse = ", "),
                 paste(c(LB_QUEUE_VALUE_FLAGS, LB_QUEUE_SWITCHES),
                       collapse = " "), LB_QUEUE_USAGE))
  loobench:::.lb_check_repeated_flags(argv, "run_queue.R")
  given <- function(f) f %in% argv
  val   <- function(f) .q_value(argv, f)
  warn  <- character(0)

  order <- if (given("--order")) val("--order") else "cost-desc"
  if (!order %in% LB_QUEUE_ORDERS)
    stop(sprintf("run_queue.R: --order must be one of %s, got '%s'",
                 paste(LB_QUEUE_ORDERS, collapse = "|"), order))

  stagger <- if (given("--stagger-sec")) .q_int(val("--stagger-sec"),
                                                "--stagger-sec") else 120L
  if (stagger < LB_QUEUE_MIN_STAGGER) {
    warn <- c(warn, sprintf(paste0("--stagger-sec %d is below the %d s ",
                                   "minimum (masters started ",
                                   "together submit too many jobs, because squeue shows new jobs late); ",
                                   "using %d"), stagger, LB_QUEUE_MIN_STAGGER,
                            LB_QUEUE_MIN_STAGGER))
    stagger <- LB_QUEUE_MIN_STAGGER
  }

  state <- if (given("--state")) val("--state")
           else file.path("refs_loobench", "_queue", "state.csv")
  root  <- if (given("--root")) val("--root") else "refs_loobench"

  list(queue = if (given("--queue")) val("--queue")
               else file.path("inst", "manifest", "sweeps.csv"),
       rows = queue_parse_rows(if (given("--rows")) val("--rows") else NULL),
       tags = .q_split(if (given("--tags")) val("--tags") else NULL),
       ## The caps, the poll interval and the try count are counts of
       ## one or more; the claim cap is a budget and can be zero. A
       ## value below the floor reaches the loop, where it cannot be
       ## reported: `--max-masters 0` polls for two weeks and launches
       ## nothing, and `--poll-sec 0` polls without a pause.
       max_masters = if (given("--max-masters"))
         .q_int(val("--max-masters"), "--max-masters", min = 1L) else 3L,
       min_free_mem_gib = if (given("--min-free-mem-gib")) {
         v <- .q_num(val("--min-free-mem-gib"), "--min-free-mem-gib", min = 0)
         if (!is.finite(v)) stop("--min-free-mem-gib must be finite",
                                 call. = FALSE)
         v
       } else LB_QUEUE_MIN_FREE_MEM_GIB,
       worker_cap = if (given("--worker-cap"))
         .q_int(val("--worker-cap"), "--worker-cap", min = 1L) else 120L,
       ## No cap unless given: the per-user CPU-minute limit is a
       ## property of the cluster account.
       claim_cap_cpu_min = if (given("--claim-cap-cpu-min"))
         .q_num(val("--claim-cap-cpu-min"), "--claim-cap-cpu-min", min = 0)
         else Inf,
       stagger_sec = stagger,
       poll_sec = if (given("--poll-sec"))
         .q_int(val("--poll-sec"), "--poll-sec", min = 1L) else 120L,
       max_tries = if (given("--max-tries"))
         .q_int(val("--max-tries"), "--max-tries", min = 1L) else 3L,
       state = state, root = root,
       summary = file.path(dirname(state), "summary.md"),
       ## The site of the masters; `queue_resolve_site()` applies the
       ## environment and stops when no site is given.
       site = if (given("--site")) val("--site") else "",
       site_file = if (given("--site-file")) val("--site-file") else "",
       ## A CmdStan with `laplace_latent_solve_tol` (2.40.0 or later) for
       ## the rows of the ISC methods; "" passes no `--cmdstan` to those
       ## masters.
       cmdstan_isc = if (given("--cmdstan-isc")) val("--cmdstan-isc") else "",
       order = order,
       include_nondefault = given("--include-nondefault"),
       dry_run = given("--dry-run"), help = given("--help"),
       warnings = warn, argv = argv)
}

## ── Row selection (pure) ──────────────────────────────────────────────

#' Is this a method row of a cell that has no reference?
#'
#' The audit scores a method against the reference of its cell. A cell
#' without a registry reference (the three `verbagg_m*` cells) gives
#' method results that the audit cannot score. These rows are also the
#' most expensive rows in the manifest (~4000 worker-h), so the queue
#' skips them by default. `--include-nondefault` runs them.
#'
#' @param row one manifest row.
#' @param has_reference does the cell have a registry reference method?
#' @return `TRUE` when the queue should mark the row `skipped`.
queue_is_nondefault <- function(row, has_reference) {
  identical(as.character(row$role), "method") && !isTRUE(has_reference)
}

#' Select and order the manifest rows of one queue run
#'
#' @param man the manifest data frame, with a `row_k` column already
#'   attached (its 1-based position in the file, which is what
#'   `run_sweep.R --manifest-row` takes).
#' @param rows integer vector from [queue_parse_rows()]; empty = all.
#' @param tags character vector of tags; empty = all.
#' @param order `"cost-desc"` (the long rows first, so the critical path
#'   starts on day 1) or `"manifest"`. Ties break on `row_k`, so the
#'   order is total and a restart reproduces it.
#' @return The selected rows, in launch order.
queue_select_rows <- function(man, rows = integer(0), tags = character(0),
                              order = "cost-desc") {
  keep <- rep(TRUE, nrow(man))
  if (length(rows)) keep <- keep & man$row_k %in% rows
  if (length(tags)) keep <- keep & man$tag %in% tags
  out <- man[keep, , drop = FALSE]
  if (!nrow(out)) return(out)
  idx <- if (identical(order, "cost-desc"))
    order(-as.numeric(out$est_worker_h), out$row_k) else order(out$row_k)
  out[idx, , drop = FALSE]
}

## ── Session naming (pure) ─────────────────────────────────────────────

#' tmux session name of one queue row
#'
#' `q<row><cell><tag>`, e.g. `q007_sleep_slow`. Three consumers must
#' accept it, which is what the rules below come from:
#'
#' * tmux, which needs `[A-Za-z0-9_.-]` (the same check
#'   `run_sweep_launch.sh` makes);
#' * `--job-name`, which `squeue` truncates, so shorter is better;
#' * the log path `logs/sweep_<session>.log`, which the finish check
#'   reads.
#'
#' `row_k` makes it unique without any lookup: one row, one session, one
#' log, whatever the cell is called.
#'
#' @param row_k manifest row number.
#' @param cell cell id.
#' @param tag manifest tag.
#' @param max_chars total budget, default [LB_QUEUE_SESSION_MAX].
#' @return A single string of at most `max_chars` characters.
queue_session_name <- function(row_k, cell, tag, max_chars = LB_QUEUE_SESSION_MAX) {
  clean <- function(x) gsub("[^A-Za-z0-9]", "", as.character(x))
  k <- sprintf("q%03d", as.integer(row_k))
  tg <- substr(clean(tag), 1L, 6L)
  budget <- max_chars - nchar(k) - nchar(tg) - 2L
  cl <- substr(clean(cell), 1L, max(1L, budget))
  substr(sprintf("%s_%s_%s", k, cl, tg), 1L, max_chars)
}

## ── Resources of one row (needs the package + run_sweep.R) ────────────

## "HH:MM:SS" in minutes, the walltime helper of the sweep CLI.
.q_time_min <- function(x) loobench:::.lb_time_minutes(x)

.q_longer_time <- function(a, b) if (isTRUE(.q_time_min(a) >= .q_time_min(b))) a else b

#' Directory where `exec/run_sweep.R` puts this row's per-rep files
#'
#' One convention for the master and the queue: [resume_dir_for()] of
#' the package.
queue_resume_dir <- function(root, cell, S, tag)
  loobench::resume_dir_for(list(id = cell), S, tag, root)

#' Locate `exec/`, from the running script or from the working directory
lb_queue_exec_dir <- function() {
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", grep("^--file=", a, value = TRUE))
  cand <- c(if (length(f)) dirname(f[[1L]]), "exec",
            file.path("..", "..", "exec"), file.path("..", "exec"))
  for (d in cand)
    if (file.exists(file.path(d, "run_sweep.R")))
      return(normalizePath(d, mustWork = FALSE))
  stop("run_queue.R: cannot find exec/run_sweep.R from ", getwd())
}

## The queue sizes every row with the same `parse_sweep_args()` /
## `.lb_plan_sweep_args()` that the master runs (`R/sweep_cli.R`). A
## second, independent estimate here can make the queue and its masters
## disagree about the task count. Both are package functions, so
## the environment is the package namespace. The function keeps
## `exec_dir` for the callers and does not read it.
queue_sweep_env <- function(exec_dir = NULL) asNamespace("loobench")

## Fold counts are read from the cell data once per cell, not once per
## row: 129 rows cover 27 cells.
queue_fold_counter <- function(env) {
  cache <- new.env(parent = emptyenv())
  function(spec) {
    id <- if (is.list(spec)) spec$id else as.character(spec)
    if (is.null(cache[[id]])) cache[[id]] <- env$lb_fold_count(spec)
    cache[[id]]
  }
}

## ── Per-row wall-time estimates (pure) ────────────────────────────────

#' Rep count that `est_worker_h` was computed for
#'
#' `inst/manifest/README.md`: `est_worker_h` is the cost of `reps` reps
#' of the row (the `reps` column), not of the rep count of this launch.
#' A launch with `--reps 20` must not read the 100-rep figure as a
#' 20-rep one: the per-fold wall time would come out 5 times too large.
#'
#' @param row one manifest row.
#' @param reps rep count of this launch, as a fallback when the row has
#'   no `reps` column.
#' @return An integer >= 1, or `NA_integer_`.
queue_cost_reps <- function(row, reps = NA_integer_) {
  v <- suppressWarnings(as.integer(row$reps %||% NA_integer_))
  if (length(v) != 1L || is.na(v) || v < 1L)
    v <- suppressWarnings(as.integer(reps))
  if (length(v) != 1L || is.na(v) || v < 1L) NA_integer_ else v
}

#' Per-rep and per-fold wall time of one row, in seconds
#'
#' Both come from `est_worker_h`, which is a worker-hour total over
#' `cost_reps` reps. A row whose cost the manifest could not estimate,
#' or whose cell data is absent (`n_folds` is `NA`), gets `NA` and keeps
#' the registry sizing.
#'
#' @param est_worker_h the manifest figure.
#' @param cost_reps see [queue_cost_reps()].
#' @param n_folds fold count of the cell, from the plan.
#' @return `list(rep_s, fold_s)`.
#' Cost multiplier for the method mix of a row
#'
#' `est_worker_h` (inst/manifest) comes from `fit_loo`, the wall time of
#' one fold refit. A row that also bridges, refits for brute force and
#' moment-matches costs more per fold. Measurement
#' (`verbagg_group` slow, S = 400): 463 s per fold against a
#' refit-only model. The factors below are that measurement, rounded
#' down, so the wall time of a sized task is near the target.
#'
#' The string is read with [.q_split()], the splitter of the sweep CLI,
#' so the separators of `--methods` are the separators here. A repeated
#' id is one method. The value is the manifest string and not the
#' resolved method list, so a selection keyword counts no heavy method.
#'
#' @param methods the row's `methods` string.
#' @return A numeric multiplier (1 when the row runs no refit method).
#' @keywords internal
queue_row_mix_factor <- function(methods) {
  ids <- .q_split(as.character(methods %||% ""))
  heavy <- c("cvbridge", "cvbridge_mmall", "brute", "brute_mm")
  n <- sum(ids %in% heavy)
  if (n == 0L) return(1)
  if (n >= 3L) return(2.5)
  if (n == 2L) return(2)
  1.5
}

queue_row_walls <- function(est_worker_h, cost_reps, n_folds,
                            mix_factor = 1) {
  est <- suppressWarnings(as.numeric(est_worker_h))
  r   <- suppressWarnings(as.integer(cost_reps))
  nf  <- suppressWarnings(as.integer(n_folds))
  if (length(est) != 1L || !is.finite(est) || est <= 0 ||
      length(r) != 1L || is.na(r) || r < 1L)
    return(list(rep_s = NA_real_, fold_s = NA_real_))
  rep_s <- est * 3600 / r * suppressWarnings(as.numeric(mix_factor))
  list(rep_s = rep_s,
       fold_s = if (length(nf) != 1L || is.na(nf) || nf < 1L) NA_real_
                else rep_s / nf)
}

#' Folds per task for the per-task wall-time target
#'
#' `clamp(floor(target / fold_wall), 1, n_folds)`. One fold per task is
#' the floor: a cell whose single fold is longer than the target cannot
#' be cut further, and its walltime must cover it instead.
#'
#' @param fold_wall_s per-fold wall time, from [queue_row_walls()].
#' @param n_folds fold count of the cell.
#' @param target_h per-task wall time to aim at.
#' @return An integer, or `NA_integer_` when the row cannot be sized.
queue_batch_size <- function(fold_wall_s, n_folds,
                             target_h = LB_QUEUE_TASK_TARGET_H) {
  nf <- suppressWarnings(as.integer(n_folds))
  w  <- suppressWarnings(as.numeric(fold_wall_s))
  if (length(nf) != 1L || is.na(nf) || nf < 1L) return(NA_integer_)
  if (length(w) != 1L || !is.finite(w) || w <= 0) return(NA_integer_)
  as.integer(min(max(1, floor(target_h * 3600 / w)), nf))
}

#' Walltime of one row from its per-task wall time
#'
#' `max(registry time, ceil_to_hour(min(24 h, 1.5 x per-task wall)))`,
#' and a full day as soon as the per-task wall time passes
#' [LB_QUEUE_TASK_LONG_H]. The registry time is never lowered: it is the
#' memory- and node-driven figure of the cell, and this function only
#' knows about time.
#'
#' @param registry_time the `.lb_plan_sweep_args()` walltime, "HH:MM:SS".
#' @param task_wall_s per-task wall time in seconds, or `NA`.
#' @return A walltime string.
queue_row_time <- function(registry_time, task_wall_s,
                           margin = LB_QUEUE_TIME_MARGIN,
                           long_h = LB_QUEUE_TASK_LONG_H,
                           max_h = LB_QUEUE_MAX_TIME_H) {
  w <- suppressWarnings(as.numeric(task_wall_s))
  if (length(w) != 1L || !is.finite(w) || w <= 0) return(registry_time)
  h <- w / 3600
  want <- if (h > long_h) as.integer(max_h)
          else max(1L, as.integer(ceiling(min(as.numeric(max_h), margin * h))))
  .q_longer_time(registry_time, sprintf("%02d:00:00", want))
}

#' Is this row an IJ-MCSE row?
#'
#' The manifest `ij_mcse` column, and nothing else. It is `TRUE` on 24
#' rows of the shipped `inst/manifest/sweeps.csv`. A row that is
#' `TRUE` is launched with `exec/run_sweep.R --ij-mcse`, which sets
#' `runtime$config$cvbridge$ij_mcse = TRUE` and makes the method an
#' all-folds method for the master and the worker alike.
#'
#' The column is required. Without it, a queue that read `FALSE` for every
#' row would launch 24 rows without the flag and split each rep into
#' eight tasks. `run_task()` would then refuse every one of these tasks
#' after SLURM allocated the pool.
#'
#' @param row one manifest row.
#' @return `TRUE` or `FALSE`.
queue_row_ij_mcse <- function(row) {
  if (!"ij_mcse" %in% names(row))
    stop(paste0("run_queue.R: the manifest has no `ij_mcse` column. ",
                "Use the shipped inst/manifest/sweeps.csv ",
                "(inst/manifest/README.md). The notes text is NOT a ",
                "substitute: it is prose for the reader."))
  isTRUE(as.logical(row$ij_mcse[[1L]]))
}

#' Does this row need every fold of a rep in ONE task?
#'
#' Two sources, and they agree:
#'
#' * the registries: a method whose `needs` has `"all_folds"`, or
#'   whose registry `config$ij_mcse` is `TRUE`. This is the predicate of
#'   the worker (`R/worker.R::.lb_needs_all_folds()`), which
#'   `build_tasks()` dispatches on;
#' * the manifest `ij_mcse` column ([queue_row_ij_mcse()]), which the
#'   queue turns into `run_sweep.R --ij-mcse` and which the master then
#'   sees through `runtime$config`.
#'
#' The `notes` column is not a source; it is for the human reader. The
#' `pupil_sigma_group` reference row, for example, has `ij_mcse`
#' `FALSE` and is a normal batched reference row of 1216 folds.
#'
#' The lookup is `.lb_find_method()`, the method set of this process, so
#' a registered user method contributes its own entry. The queue
#' manifest has no column for a methods file, so a queue row names
#' built-in method ids only; a user method runs through
#' `exec/run_sweep.R --methods-file` or `run_sweep()`.
#'
#' @param row one manifest row.
#' @param ids the resolved method ids of the row.
#' @return `TRUE` or `FALSE`.
queue_row_all_folds <- function(row, ids = character(0)) {
  ## The lookup is not guarded. The queue plans with the package
  ## loaded, so an error here is a defect, and a `FALSE` from such an
  ## error splits the rep of an all-folds row into eight tasks. The
  ## worker refuses every one of them after SLURM allocated the pool,
  ## so the queue stops at planning instead.
  fn <- utils::getFromNamespace(".lb_needs_all_folds", "loobench")
  find <- utils::getFromNamespace(".lb_find_method", "loobench")
  ent <- Filter(Negate(is.null), lapply(as.character(ids), find))
  reg <- length(ent) > 0L && any(vapply(ent, fn, logical(1)))
  isTRUE(reg) || queue_row_ij_mcse(row)
}

#' The ids of the ISC methods
#'
#' The registry methods with `requires_program = "isc"`. Their Stan
#' programs call `laplace_latent_solve_tol`, which CmdStan 2.40.0 and
#' later have. The built-in registry is enough: a manifest row names
#' built-in methods only.
#'
#' @return Character vector of method ids.
queue_isc_ids <- function() {
  reg <- utils::getFromNamespace("METHOD_REGISTRY", "loobench")
  names(Filter(function(e) identical(e$requires_program, "isc"), reg))
}

## TRUE when one of `ids` is in the resolved ids or in the row's
## `methods` string. The string is read with [.q_split()], the splitter
## of the sweep CLI, so one separator set applies to `--methods`, to
## [queue_row_mix_factor()] and here.
.q_row_has <- function(row, ids, want) {
  any(as.character(ids) %in% want) ||
    any(.q_split(as.character(row$methods %||% "")) %in% want)
}

#' Does this row need the ISC CmdStan?
#'
#' A row needs it when it carries an ISC method ([queue_isc_ids()]).
#' The launch then passes `--cmdstan-isc`, when given, as `--cmdstan`.
#' Give it when the CmdStan of the site is older than 2.40.0.
#'
#' @param row one manifest row.
#' @param ids the resolved method ids of the row.
#' @return `TRUE` or `FALSE`.
queue_row_needs_isc <- function(row, ids = character(0))
  .q_row_has(row, ids, queue_isc_ids())

#' Does this row get the 24 h walltime floor of the ISC rows?
#'
#' Only a row with a method of [LB_QUEUE_ISC_METHOD]: the full ISC pass
#' of `psis_int_la_isc` (also needed by `psis_mm_int_la_isc`) runs once
#' per task and has no checkpoint, so a walltime kill during the pass
#' loses all of it. Its per-rep wall time is measured on three cells
#' only, so the per-task estimate of another cell can be too low. The
#' other ISC methods get their walltime from the per-task sizing.
#'
#' @inheritParams queue_row_needs_isc
#' @return `TRUE` or `FALSE`.
queue_row_isc_floor <- function(row, ids = character(0))
  .q_row_has(row, ids, LB_QUEUE_ISC_METHOD)

#' Plan one manifest row: tasks, batch size, pool size, walltime, claim
#'
#' Delegates to `.lb_plan_sweep_args()` and applies the three queue-side
#' overrides. The first is the per-task sizing:
#'
#' * **`--batch-size`**. A row whose methods are `slow` and which does
#'   not need every fold in one task is cut into
#'   `clamp(floor(4 h / fold_wall), 1, n_folds)` folds per task, and the
#'   batch is passed to `exec/run_sweep.R` explicitly. The default rule
#'   (`ceiling(n_folds / 8)`) is a fold-count rule and ignores the cost
#'   of a fold: on verbagg_group at S = 16000 it gives a 22 h task on a
#'   24 h daemon. A `fast` row and an `all_folds` row are already one
#'   task per rep and get no flag.
#' * **walltime**. `max(registry time, ceil_to_hour(min(24 h, 1.5 x
#'   per-task wall)))`, with a full day as soon as the per-task wall time
#'   passes 16 h ([queue_row_time()]). The per-task wall time is
#'   `batch x fold_wall` for a batched row and the per-rep wall time for a
#'   row that runs one task per rep.
#'
#' and two more:
#'
#' * a walltime floor of 24 h ([LB_QUEUE_MIN_TIME]) on two kinds of row.
#'   A reference row at S = 16000: the registry `resources$time` is for
#'   S = 4000 fold refits. At S = 16000 a single fold is 3 to 4 times
#'   longer (`fit_timings.csv`), and a walltime kill inside a task
#'   loses the running folds. A row that carries
#'   [LB_QUEUE_ISC_METHOD] ([queue_row_isc_floor()]): the ISC pass runs
#'   once per task and has no checkpoint, so a walltime kill during the
#'   pass loses all of it. Its per-rep wall time is measured on three
#'   cells only, so the per-task estimate of another cell can be too
#'   low. With a too short daemon the master only
#'   replaces daemons after walltime kills, and the row makes no
#'   progress.
#' * `--workers` is capped at [LB_QUEUE_MAX_WORKERS] here and cut again
#'   at launch time to the budget that remains ([queue_launch_workers()]).
#'
#' @param row one manifest row (with `row_k`).
#' @param args [queue_parse_args()] result.
#' @param env [queue_sweep_env()] result.
#' @param fold_count fold-count function, see [queue_fold_counter()].
#' @param log_fn reporter for the warnings of the plan.
#' @return A one-row data frame with the plan of that row.
queue_plan_row <- function(row, args, env = queue_sweep_env(),
                           fold_count = env$lb_fold_count, log_fn = q_log) {
  argv <- c("--manifest-row", as.character(row$row_k),
            "--tag", as.character(row$tag), queue_site_argv(args))
  a <- env$parse_sweep_args(argv, manifest_path = args$queue,
                            root_default = args$root, site_default = "local")
  p <- env$.lb_plan_sweep_args(a, fold_count = fold_count)
  cl <- p$cells[[1L]]
  nf <- as.integer(cl$n_folds)
  ids <- as.character(cl$methods)
  needs_isc <- queue_row_needs_isc(row, ids)
  big_ref <- identical(as.character(row$role), "reference") &&
    as.integer(row$S) >= 16000L

  ## ── per-task sizing ────────────────────────────────────────────────
  ## A row is batched only when its work is per fold. A `fast` row is
  ## one task per rep by `.lb_batch_size()` (a fast method has no
  ## expensive per-fold work, so one task runs the per-rep work once,
  ## also when that work is an ISC pass). An `all_folds` row must stay
  ## one task per rep for every wall time. The IJ cell total sums a length-S
  ## influence vector per fold before squaring, so a split rep gives a
  ## plausible number with no sign that it is wrong.
  ij_mcse <- queue_row_ij_mcse(row)
  all_folds <- queue_row_all_folds(row, ids)
  batched <- identical(as.character(cl$cost), "slow") && !all_folds
  ## Measured calibration (verbagg_group slow at
  ## S = 400: 463 s per fold): `est_worker_h` counts the fold refit
  ## only, while a bridge/brute-force row also runs two bridges, the
  ## brute-force refit and the IWMM correction on every fold. Scale
  ## those rows so that the wall time of a sized task is near the target
  ## and not 2-3x above it. A too-large batch loses no results (fold
  ## checkpoints + requeue); it wastes the last part of each daemon's walltime.
  walls <- queue_row_walls(row$est_worker_h %||% NA_real_,
                           queue_cost_reps(row, a$reps), nf,
                           mix_factor = queue_row_mix_factor(row$methods))
  batch_arg <- if (batched) queue_batch_size(walls$fold_s, nf) else NA_integer_

  ## Plan again with the batch that the launch of this row uses, so the
  ## task count of the queue is equal to that of the master. A second,
  ## independent estimate can make the queue and its masters disagree
  ## about the pool they need.
  if (!is.na(batch_arg) && !identical(batch_arg, as.integer(cl$batch_size))) {
    a <- env$parse_sweep_args(c(argv, "--batch-size", as.character(batch_arg)),
                              manifest_path = args$queue,
                              root_default = args$root,
                              site_default = "local")
    p <- env$.lb_plan_sweep_args(a, fold_count = fold_count)
    cl <- p$cells[[1L]]
  }
  ## What one task will hold, and how long it will run. For an
  ## `all_folds` row the manifest is the authority (see
  ## [queue_row_all_folds()]), so the accounting is one task per rep.
  batch <- if (all_folds) max(1L, nf) else as.integer(cl$batch_size)
  n_tasks <- if (all_folds) as.integer(a$reps) else as.integer(p$n_tasks)
  task_wall_s <- if (batched) {
    if (is.finite(walls$fold_s)) as.numeric(batch) * walls$fold_s else NA_real_
  } else walls$rep_s

  ## The warnings of the plan, once per row. One of them says that the
  ## cell data is absent, so the row is planned as one task per rep; the
  ## user must read that before a two-week launch.
  for (w in p$warnings %||% character(0))
    log_fn("row %d (%s): WARNING: %s", as.integer(row$row_k),
           as.character(row$cell), w)

  time <- queue_row_time(p$time, task_wall_s)
  if (big_ref || queue_row_isc_floor(row, ids))
    time <- .q_longer_time(time, LB_QUEUE_MIN_TIME)
  workers <- max(1L, min(n_tasks, LB_QUEUE_MAX_WORKERS))
  wt <- .q_time_min(time)
  data.frame(
    row_k = as.integer(row$row_k), cell = as.character(row$cell),
    S = as.integer(row$S), tag = as.character(row$tag),
    methods = as.character(row$methods), role = as.character(row$role),
    reps = as.integer(a$reps), n_folds = nf,
    n_tasks = n_tasks, workers = workers,
    cpus = as.integer(p$cpus), time = time, mem = p$mem,
    walltime_min = as.numeric(wt),
    claim_cpu_min = workers * as.integer(p$cpus) * as.numeric(wt),
    est_worker_h = as.numeric(row$est_worker_h %||% NA_real_),
    needs_isc = needs_isc, all_folds = all_folds, ij_mcse = ij_mcse,
    ## The manifest `sig_figs` column, through the parser; NA = absent.
    sig_figs = as.integer(a$sig_figs %||% NA_integer_),
    batch = as.integer(batch),
    ## `NA` means "pass no --batch-size and let the master's own rule
    ## decide", which is what an unsized or one-task-per-rep row gets.
    batch_arg = as.integer(batch_arg),
    fold_wall_s = as.numeric(walls$fold_s),
    task_wall_h = as.numeric(task_wall_s) / 3600,
    session = queue_session_name(row$row_k, row$cell, row$tag),
    stringsAsFactors = FALSE)
}

#' Plan every selected row
#'
#' @param man selected rows, from [queue_select_rows()].
#' @param args [queue_parse_args()] result.
#' @param env [queue_sweep_env()] result.
#' @param has_reference named logical, cell -> does it have a reference.
#' @return The schedule: one row per queue row, in launch order, with a
#'   `status` of `pending` or `skipped`.
queue_build_schedule <- function(man, args, env = queue_sweep_env(),
                                 has_reference = NULL) {
  fc <- queue_fold_counter(env)
  out <- lapply(seq_len(nrow(man)), function(i) {
    row <- man[i, , drop = FALSE]
    hr <- if (is.null(has_reference)) TRUE else isTRUE(has_reference[[row$cell]])
    pl <- queue_plan_row(row, args, env, fold_count = fc)
    pl$status <- if (!args$include_nondefault && queue_is_nondefault(row, hr))
      "skipped" else "pending"
    pl
  })
  do.call(rbind, out)
}

## ── State (pure) ──────────────────────────────────────────────────────

#' Empty state frame in the canonical column order
queue_state_new <- function(schedule) {
  data.frame(
    row_k = as.integer(schedule$row_k), cell = schedule$cell,
    S = as.integer(schedule$S), tag = schedule$tag,
    methods = schedule$methods, reps = as.integer(schedule$reps),
    status = schedule$status, tries = 0L, session = schedule$session,
    jobname = schedule$session, workers = as.integer(schedule$workers),
    cpus = as.integer(schedule$cpus), time = schedule$time,
    claim_cpu_min = as.numeric(schedule$claim_cpu_min),
    n_tasks = as.integer(schedule$n_tasks),
    est_worker_h = as.numeric(schedule$est_worker_h),
    started = "", finished = "", exit = NA_integer_,
    log = file.path("logs", sprintf("sweep_%s.log", schedule$session)),
    stringsAsFactors = FALSE)[, LB_QUEUE_STATE_COLS]
}

#' Write the state atomically
#'
#' Temp file in the same directory, then `file.rename()`. A queue killed
#' mid-write must never leave a truncated `state.csv`: a restart without
#' loss of work needs that file and nothing else.
queue_state_write <- function(state, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  tmp <- tempfile(pattern = paste0(basename(path), "."), tmpdir = dirname(path))
  utils::write.csv(state[, LB_QUEUE_STATE_COLS], tmp, row.names = FALSE)
  if (!file.rename(tmp, path)) {
    unlink(tmp)
    stop(sprintf("run_queue.R: could not rename %s -> %s", tmp, path))
  }
  invisible(path)
}

#' Read a state file, with the column types the loop assumes
queue_state_read <- function(path) {
  s <- utils::read.csv(path, stringsAsFactors = FALSE, colClasses = "character")
  for (k in c("row_k", "reps", "tries", "workers", "cpus", "n_tasks", "exit"))
    s[[k]] <- suppressWarnings(as.integer(s[[k]]))
  for (k in c("S", "claim_cpu_min", "est_worker_h"))
    s[[k]] <- suppressWarnings(as.numeric(s[[k]]))
  s$S <- as.integer(s$S)
  for (k in c("started", "finished")) s[[k]][is.na(s[[k]])] <- ""
  s[, LB_QUEUE_STATE_COLS]
}

#' Merge a saved state into a freshly built schedule
#'
#' The schedule sets which rows to run (a manifest change must reach a
#' restarted queue). The saved state sets the history of each row
#' (status, tries, session, timestamps). A row that
#' the saved state does not know is new and starts `pending`.
#'
#' @param state fresh state from [queue_state_new()].
#' @param saved previous state from [queue_state_read()].
#' @return The merged state.
queue_state_merge <- function(state, saved) {
  if (is.null(saved) || !nrow(saved)) return(state)
  fresh_skip <- state$status %in% "skipped"
  i <- match(state$row_k, saved$row_k)
  hit <- !is.na(i)
  for (k in c("status", "tries", "session", "jobname", "started", "finished",
              "exit", "log"))
    state[[k]][hit] <- saved[[k]][i[hit]]
  ## A launched row holds the resources of its launch. The schedule's
  ## `workers` is the plan (150 for a 400-task row); the launch gave it
  ## the share of `queue_can_launch()` (`worker_cap / max_masters`, 40
  ## with the defaults). A restart
  ## that used the plan would count 4 running masters as 550 daemons
  ## against a worker cap of 120, and would hold every pending row.
  launched <- hit & saved$status[i] %in% c("running", "done", "partial",
                                            "failed")
  for (k in c("workers", "cpus", "time", "claim_cpu_min"))
    state[[k]][launched] <- saved[[k]][i[launched]]
  ## A row that the manifest skips must not return as `running`. It
  ## keeps `done` (it finished before the skip rule applied to it) and
  ## becomes `skipped` in every other case.
  state$status[fresh_skip & state$status != "done"] <- "skipped"
  ## The other direction: a row that the selection of this run does not
  ## skip queues again. `skipped` records the selection of the run
  ## that wrote it, not the status of the row, so a restart with
  ## `--include-nondefault` must launch it.
  was <- rep(NA_character_, nrow(state))
  was[hit] <- saved$status[i[hit]]
  state$status[!fresh_skip & !is.na(was) & was == "skipped"] <- "pending"
  ## An unreadable status is a corrupt line, not a state: re-queue it.
  state$status[!state$status %in% LB_QUEUE_STATUSES] <- "pending"
  state$tries[is.na(state$tries)] <- 0L
  state
}

#' Status and try count after a master finished
#'
#' The exit codes are `run_sweep.R`'s contract (`sweep_exit_status()`):
#'
#' * `0` complete -> `done`;
#' * `2` PARTIAL, nothing failed, reps missing -> resume. A resume
#'   re-uses every fold checkpoint on disk, so it costs little and the
#'   row goes back to `pending` while `tries < --max-tries`;
#' * `1` broken, or no `EXIT=` line at all (the master was killed, the
#'   node failed, the log is truncated) -> one more launch, then `failed`.
#'   A second retry of a broken sweep uses allocation on the same defect
#'   again; a human reads the log instead.
#'
#' @param tries try count before this finish.
#' @param exit exit status, `NA` when the log has no `EXIT=` line.
#' @param max_tries `--max-tries`.
#' @param fail_retries extra launches allowed after an `exit 1`.
#' @return `list(status, tries)`, with `tries` already incremented.
queue_on_finish <- function(tries, exit, max_tries = 3L,
                            fail_retries = LB_QUEUE_FAIL_RETRIES) {
  tries <- as.integer(tries %||% 0L) + 1L
  ex <- suppressWarnings(as.integer(exit))
  status <- if (!is.na(ex) && ex == 0L) "done"
            else if (!is.na(ex) && ex == 2L)
              if (tries < max_tries) "pending" else "partial"
            else if (tries < 1L + fail_retries) "pending" else "failed"
  list(status = status, tries = tries)
}

#' Daemons for the next launch, given what the running masters hold
#'
#' `min(n_tasks, remaining worker cap, remaining CPU-min budget, 150)`.
#' The first term says never more daemons than tasks, the last is the
#' ceiling of one master, and the two middle terms are the per-user
#' daemon ceiling and the per-user CPU-minute budget.
#'
#' @param n_tasks task count of the row.
#' @param cpus,walltime_min SLURM resources of the row.
#' @param used_workers,used_claim totals over the running masters.
#' @param args [queue_parse_args()] result.
#' @param reserve daemons to leave for the other masters that may still
#'   start in this poll; see [queue_can_launch()].
#' @return An integer, 0 when the row cannot start now.
queue_launch_workers <- function(n_tasks, cpus, walltime_min, used_workers,
                                 used_claim, args, reserve = 0) {
  rem_w <- args$worker_cap - as.numeric(used_workers) - max(0, as.numeric(reserve))
  rem_c <- args$claim_cap_cpu_min - as.numeric(used_claim)
  per_worker <- as.numeric(cpus) * as.numeric(walltime_min)
  w_claim <- if (per_worker > 0) floor(rem_c / per_worker) else rem_w
  w <- min(as.numeric(n_tasks), rem_w, w_claim, LB_QUEUE_MAX_WORKERS)
  if (!is.finite(w) || w < 1) return(0L)
  as.integer(floor(w))
}

#' May this row start now, and with how many daemons?
#'
#' Five checks, in the order in which they can refuse: the master count,
#' the free login-node memory (rule 6), the worker cap, the CPU-min cap,
#' and "one master per cell" (two
#' masters on one cell race on the same checkpoint directory and
#' double-count each other's SLURM jobs; `run_sweep_launch.sh` guard 2
#' refuses it anyway, this avoids the wasted attempt).
#'
#' The worker cap is shared, not first-come-first-served: a launch
#' leaves `share = worker_cap / max_masters` daemons for each master
#' slot that other pending rows can still fill. Without the reserve the
#' first row of a cost-desc queue takes all 120 daemons, `--max-masters`
#' never limits anything, and the queue runs one master at a time. With
#' the reserve, three masters of ~40 daemons each fill the same cap. The
#' last tasks of one row run at the same time as the fits of the next,
#' and a row that is the only one left still gets the whole cap.
#'
#' @param state the state frame.
#' @param cand one planned row.
#' @param args [queue_parse_args()] result.
#' @param n_other_pending pending rows other than this one.
#' @param mem_free_gib free memory of the user cgroup in GiB, from
#'   [q_mem_free_gib()]; `NA` skips the check.
#' @return `list(ok, workers, reason)`.
queue_can_launch <- function(state, cand, args, n_other_pending = 0L,
                             mem_free_gib = NA_real_) {
  run <- state[state$status %in% "running", , drop = FALSE]
  no <- function(reason) list(ok = FALSE, workers = 0L, reason = reason)
  if (nrow(run) >= args$max_masters)
    return(no(sprintf("max-masters %d reached", args$max_masters)))
  min_mem <- args$min_free_mem_gib %||% 0
  if (min_mem > 0 && length(mem_free_gib) == 1L && !is.na(mem_free_gib) &&
      mem_free_gib < min_mem)
    return(no(sprintf("login-node memory: %.1f GiB free, a master needs %g",
                      mem_free_gib, min_mem)))
  if (as.character(cand$cell) %in% run$cell)
    return(no(sprintf("cell %s already running", cand$cell)))
  used_w <- sum(as.numeric(run$workers), na.rm = TRUE)
  used_c <- sum(as.numeric(run$claim_cpu_min), na.rm = TRUE)
  free_slots <- max(0L, as.integer(args$max_masters) - nrow(run) - 1L)
  share <- max(LB_QUEUE_MIN_WORKERS,
               floor(args$worker_cap / max(1L, as.integer(args$max_masters))))
  reserve <- min(free_slots, max(0L, as.integer(n_other_pending))) * share
  w <- queue_launch_workers(cand$n_tasks, cand$cpus, cand$walltime_min,
                            used_w, used_c, args, reserve)
  floor_w <- min(LB_QUEUE_MIN_WORKERS, as.integer(cand$n_tasks))
  if (w < floor_w)
    return(no(sprintf("budget allows %d worker(s), floor is %d (used %d/%d workers, %.0f/%.0f CPU-min)",
                      w, floor_w, as.integer(used_w), args$worker_cap,
                      used_c, args$claim_cap_cpu_min)))
  list(ok = TRUE, workers = w, reason = "")
}

## ── External calls (every one guarded) ────────────────────────────────

q_log <- function(fmt, ...) {
  cat(sprintf("[queue %s] %s\n", format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
              sprintf(fmt, ...)))
  utils::flush.console()
}

## Free memory of the user cgroup on this node, in GiB: `memory.max`
## minus the memory that the kernel cannot free. `memory.current` also
## counts the file page cache, which the kernel frees near the limit, so
## the `file` line of `memory.stat` (less `shmem`, which it cannot free
## without swap) is subtracted. `NA` when the files are missing or the
## limit is `max` (no limit), so the check of rule 6 is skipped.
q_mem_free_gib <- function(dir = NULL) {
  if (is.null(dir)) {
    uid <- tryCatch(suppressWarnings(system2("id", "-u", stdout = TRUE)),
                    error = function(e) character(0))
    if (length(uid) != 1L || !nzchar(uid)) return(NA_real_)
    dir <- sprintf(LB_QUEUE_CGROUP_DIR, uid)
  }
  rd <- function(f) tryCatch(
    suppressWarnings(readLines(file.path(dir, f), n = 1L, warn = FALSE)),
    error = function(e) NA_character_)
  mx <- suppressWarnings(as.numeric(rd("memory.max")))
  cur <- suppressWarnings(as.numeric(rd("memory.current")))
  if (length(mx) != 1L || length(cur) != 1L || is.na(mx) || is.na(cur))
    return(NA_real_)
  st <- tryCatch(suppressWarnings(readLines(file.path(dir, "memory.stat"),
                                            warn = FALSE)),
                 error = function(e) character(0))
  stat <- function(key) {
    v <- suppressWarnings(as.numeric(sub("^\\S+\\s+", "",
                                         grep(paste0("^", key, " "), st,
                                              value = TRUE)[1L])))
    if (length(v) == 1L && !is.na(v)) v else 0
  }
  used <- cur - max(0, stat("file") - stat("shmem"))
  (mx - used) / 1024^3
}

## `tmux has-session -t =name` is an exact match; the `=` prefix stops a
## prefix match from adopting another session (the same convention
## `run_sweep_launch.sh` uses).
q_tmux_alive <- function(session) {
  tryCatch(identical(0L, suppressWarnings(
    system2("tmux", c("has-session", "-t", shQuote(paste0("=", session))),
            stdout = FALSE, stderr = FALSE))), error = function(e) FALSE)
}

## The launcher appends `EXIT=<rc>` as the last line of the log. `tee`
## keeps the carriage returns of CmdStan's progress output, so both line
## endings are separators, and the last match is the one of the newest
## attempt: a resumed row appends to the same log.
##
## Only the last `tail_bytes` bytes are read. The log of a master grows
## with the CmdStan output, and the queue reads the log of every running
## row at each poll. The EXIT line is the last line of the log, so it is
## in that window. A log that is shorter gives the result of a full
## read. A resumed attempt that wrote more than `tail_bytes` and has no
## EXIT line gives NA: the EXIT line of an earlier attempt is outside
## the window, and it is not the result of the newest attempt.
q_log_exit <- function(path, tail_bytes = LB_QUEUE_LOG_TAIL_BYTES) {
  tryCatch({
    if (!file.exists(path)) return(NA_integer_)
    size <- suppressWarnings(as.numeric(file.info(path)$size))
    if (length(size) != 1L || !is.finite(size) || size <= 0)
      return(NA_integer_)
    n <- min(size, as.numeric(tail_bytes))
    from <- size - n
    con <- file(path, open = "rb")
    on.exit(close(con), add = TRUE)
    if (from > 0) seek(con, where = from, origin = "start")
    buf <- readBin(con, what = "raw", n = as.integer(n))
    ## The window can start inside a multibyte character, and a
    ## truncated write leaves NUL bytes. `rawToChar` stops at a NUL, so
    ## drop the NUL bytes, and compare bytes: the pattern is ASCII and
    ## the rest of the line can be any byte.
    buf <- buf[buf != as.raw(0L)]
    if (!length(buf)) return(NA_integer_)
    ln <- unlist(strsplit(rawToChar(buf), "[\r\n]", useBytes = TRUE))
    ## The first line of a window that starts inside the file is a part
    ## of a line.
    if (from > 0 && length(ln)) ln <- ln[-1L]
    m <- grep("^[[:blank:]]*EXIT=[0-9]+[[:blank:]]*$", ln, value = TRUE,
              useBytes = TRUE)
    if (!length(m)) return(NA_integer_)
    as.integer(gsub("[^0-9]", "", m[[length(m)]], useBytes = TRUE))
  }, error = function(e) NA_integer_)
}

## Per-rep files already on disk. This is the progress number in
## `summary.md`; these files are also why a resume costs little.
q_progress <- function(root, cell, S, tag) {
  tryCatch({
    d <- queue_resume_dir(root, cell, S, tag)
    ## Count assembled per-rep files only. `<cell>_rep*.rds` also matches the
    ## IJ sidecar `<cell>_rep<NNN>_ij.rds`, so the glob alone counts two
    ## files per rep on an `ij` row. The per-rep file ends with the rep
    ## number, which is three digits or more.
    f <- Sys.glob(file.path(d, sprintf("%s_rep*.rds", cell)))
    sum(grepl(sprintf("^%s_rep[0-9]{3,}\\.rds$", cell), basename(f)))
  }, error = function(e) NA_integer_)
}

#' The `run_sweep_launch.sh` command line of one row
#'
#' Kept pure and separate from the call, so a test can read the command
#' without a cluster and a `--dry-run` can print it.
#'
#' `--batch-size` is passed only when [queue_plan_row()] sized the row
#' (`batch_arg`); a row that runs one task per rep never carries the
#' flag, so nothing the queue sends can split an `all_folds` rep.
#'
#' `--ij-mcse` is passed on exactly the rows whose manifest `ij_mcse`
#' column is `TRUE`. `--manifest-row K` sets the same flag by itself, so
#' the flag is a repetition. The user reads the launch line in
#' `state.csv` and in the log, and must see the IJ rows there without
#' opening the manifest.
#'
#' `--sig-figs N` is passed on the rows whose manifest `sig_figs` column
#' has a value, for the same reason: `--manifest-row K` sets it too, and
#' the launch line shows it.
queue_launch_cmd <- function(cand, workers, args, exec_dir = "exec") {
  batch_arg <- suppressWarnings(as.integer(cand$batch_arg %||% NA_integer_))
  sig_figs <- suppressWarnings(as.integer(cand$sig_figs %||% NA_integer_))
  sweep_args <- c("--manifest-row", as.character(cand$row_k),
                  if (isTRUE(cand$ij_mcse)) "--ij-mcse",
                  if (length(sig_figs) == 1L && !is.na(sig_figs))
                    c("--sig-figs", as.character(sig_figs)),
                  "--tag", as.character(cand$tag),
                  "--job-name", as.character(cand$session),
                  "--workers", as.character(as.integer(workers)),
                  if (length(batch_arg) == 1L && !is.na(batch_arg))
                    c("--batch-size", as.character(batch_arg)),
                  "--time", as.character(cand$time),
                  queue_site_argv(args),
                  if (isTRUE(cand$needs_isc) && nzchar(args$cmdstan_isc))
                    c("--cmdstan", args$cmdstan_isc))
  list(cmd = file.path(exec_dir, "run_sweep_launch.sh"),
       args = c(as.character(cand$session), "--", sweep_args))
}

## Launcher exit codes: 0 launched, 3 the session exists, 4 another
## master holds an overlapping cell, 2 usage / not a login node. Only 0
## means "it is running now"; every other code leaves the row pending and
## the queue tries the next row. The queue never cancels a job (a bulk
## `scancel` causes task failures in the master).
q_launch <- function(cand, workers, args, exec_dir) {
  lc <- queue_launch_cmd(cand, workers, args, exec_dir)
  ## `system2()` quotes the command and not the arguments, as
  ## `q_tmux_alive()` shows. A CmdStan path or a results root with a
  ## space in it would become two arguments.
  out <- tryCatch(suppressWarnings(
    system2(lc$cmd, shQuote(lc$args), stdout = TRUE, stderr = TRUE)),
    error = function(e) structure(conditionMessage(e), status = 127L))
  st <- as.integer(attr(out, "status") %||% 0L)
  list(ok = identical(st, 0L), status = st, output = paste(out, collapse = "\n"))
}

## ── Reporting ─────────────────────────────────────────────────────────

.q_fmt_hours <- function(h) if (!is.finite(h)) "?" else
  if (h < 48) sprintf("%.1f h", h) else sprintf("%.1f d", h / 24)

## The `task_h` column of the schedule table. A fast row's task is
## minutes, so one decimal would print every one of them as "0.0" and
## hide the difference between a 3 min rep and a 50 min rep.
.q_fmt_task_h <- function(h) {
  if (!is.finite(h)) return("?")
  if (h >= 10) sprintf("%.0f", h) else if (h >= 1) sprintf("%.1f", h)
  else sprintf("%.2f", h)
}

#' The human summary written every poll
#'
#' The user reads `summary.md` (`exec/run_queue_launch.sh status`). It shows
#' only three things: the progress of the queue, the rows that are
#' running now, and the rows that need a human.
queue_summary_md <- function(state, args, progress = NULL, now = Sys.time()) {
  cnt <- vapply(LB_QUEUE_STATUSES, function(s) sum(state$status == s), integer(1))
  run <- state[state$status %in% "running", , drop = FALSE]
  todo <- state$status %in% c("pending", "running")
  out <- c(
    "# loobench sweep queue",
    "",
    sprintf("Updated: %s", format(now, "%Y-%m-%d %H:%M:%S")),
    sprintf("Queue: %s (%d rows selected)", args$queue, nrow(state)),
    sprintf("Caps: %d masters, %d workers, %.0f CPU-min, stagger %d s, free login-node memory %g GiB",
            args$max_masters, args$worker_cap, args$claim_cap_cpu_min,
            args$stagger_sec, args$min_free_mem_gib %||% 0),
    "",
    "## Counts",
    "",
    "| status | rows |",
    "|---|---:|",
    sprintf("| %s | %d |", names(cnt), cnt),
    "",
    sprintf("Workers in use: %d / %d.  CPU-min claimed: %.0f / %.0f.",
            sum(as.numeric(run$workers), na.rm = TRUE), args$worker_cap,
            sum(as.numeric(run$claim_cpu_min), na.rm = TRUE),
            args$claim_cap_cpu_min),
    sprintf("Remaining est_worker_h: %.0f of %.0f.",
            sum(as.numeric(state$est_worker_h[todo]), na.rm = TRUE),
            sum(as.numeric(state$est_worker_h), na.rm = TRUE)),
    "",
    "## Running",
    "")
  if (!nrow(run)) {
    out <- c(out, "(nothing running)", "")
  } else {
    out <- c(out,
             "| session | cell | tag | S | W | time | reps | eta |",
             "|---|---|---|---:|---:|---|---|---|")
    for (i in seq_len(nrow(run))) {
      done <- if (is.null(progress)) NA_integer_ else progress[[run$session[i]]]
      eta <- "?"
      t0 <- suppressWarnings(as.POSIXct(run$started[i]))
      if (!is.na(t0) && !is.na(done) && done > 0L) {
        el <- as.numeric(difftime(now, t0, units = "hours"))
        eta <- .q_fmt_hours(el * (run$reps[i] - done) / done)
      }
      out <- c(out, sprintf("| %s | %s | %s | %d | %d | %s | %s/%d | %s |",
                            run$session[i], run$cell[i], run$tag[i], run$S[i],
                            run$workers[i], run$time[i],
                            if (is.na(done)) "?" else as.character(done),
                            run$reps[i], eta))
    }
    out <- c(out, "")
  }
  bad <- state[state$status %in% c("failed", "partial"), , drop = FALSE]
  out <- c(out, "## Needs a human", "")
  if (!nrow(bad)) {
    out <- c(out, "(none)", "")
  } else {
    out <- c(out, "| row | cell | tag | status | tries | exit | log |",
             "|---:|---|---|---|---:|---:|---|",
             sprintf("| %d | %s | %s | %s | %d | %s | %s |", bad$row_k,
                     bad$cell, bad$tag, bad$status, bad$tries,
                     ifelse(is.na(bad$exit), "?", as.character(bad$exit)),
                     bad$log), "")
  }
  c(out, "Commands: `exec/run_queue_launch.sh status`,",
    "`exec/run_queue_launch.sh stop --confirm` (stops the queue, never the masters).")
}

## ── Loop steps (impure; each returns the new state) ───────────────────
##
## They are functions, not inline blocks, for two reasons: `return()` is
## legal inside one (a `return()` inside a top-level `tryCatch` body is
## an error that the handler then hides), and each can be called from a
## test with stub `alive` / `exit_of` / `launch` functions.

#' Re-check every running row and record the ones that finished
#'
#' @param state the state frame.
#' @param args [queue_parse_args()] result.
#' @param alive function `(session)` -> is the tmux session running?
#' @param exit_of function `(log path)` -> the `EXIT=` value or `NA`.
#' @param log_fn reporter.
#' @return The new state.
queue_step_finish <- function(state, args, alive = q_tmux_alive,
                              exit_of = q_log_exit, log_fn = q_log) {
  for (i in which(state$status == "running")) {
    state <- tryCatch({
      if (isTRUE(alive(state$session[i]))) {
        state
      } else {
        ex <- exit_of(state$log[i])
        fin <- queue_on_finish(state$tries[i], ex, args$max_tries)
        state$status[i] <- fin$status
        state$tries[i]  <- fin$tries
        state$exit[i]   <- ex
        state$finished[i] <- format(Sys.time(), "%Y-%m-%d %H:%M:%S")
        log_fn("finished row %d (%s): EXIT=%s -> %s (try %d/%d)",
               state$row_k[i], state$session[i],
               ifelse(is.na(ex), "?", as.character(ex)), fin$status,
               fin$tries, args$max_tries)
        state
      }
    }, error = function(e) {
      log_fn("WARNING: finish check of row %d failed: %s", state$row_k[i],
             conditionMessage(e))
      state
    })
  }
  state
}

#' Launch as many pending rows as the budget allows
#'
#' Walks the pending rows in launch order. A row that cannot start now
#' (its cell is busy, or its share of the budget is not available) is
#' skipped in this poll. The queue does not wait for it, so one 24 h
#' reference row cannot block the twenty short rows after it. After each launch the queue sleeps
#' `--stagger-sec` (masters started together over-submit).
#'
#' @param state,schedule,args the usual three.
#' @param exec_dir directory that holds `run_sweep_launch.sh`.
#' @param poll poll counter, used only to rate-limit the "waits" lines.
#' @param alive,launch,sleep_fn,log_fn,mem_free injectable externals;
#'   `mem_free()` gives the free login-node memory in GiB or `NA`.
#' @return The new state.
queue_step_launch <- function(state, schedule, args, exec_dir, poll = 1L,
                              alive = q_tmux_alive, launch = q_launch,
                              sleep_fn = Sys.sleep, log_fn = q_log,
                              mem_free = q_mem_free_gib) {
  mem_logged <- FALSE
  one <- function(state, k) {
    cand <- schedule[match(state$row_k[k], schedule$row_k), , drop = FALSE]
    n_other <- sum(state$status == "pending") - 1L
    ## The session and the memory are read only when a master slot is
    ## free. The memory is read at each candidate: a master that started
    ## in this poll has loaded its packages during the stagger sleep. A
    ## running session is adopted below; it already holds its memory.
    slot <- sum(state$status == "running") < args$max_masters
    is_alive <- slot && isTRUE(alive(cand$session))
    mem <- if (!slot || is_alive) NA_real_
           else tryCatch(mem_free(), error = function(e) NA_real_)
    dec <- queue_can_launch(state, cand, args, n_other, mem)
    if (!dec$ok) {
      ## The memory state is the same for every row: one line per poll.
      is_mem <- startsWith(dec$reason, "login-node memory")
      if (is_mem && !mem_logged) {
        log_fn("launches wait: %s", dec$reason)
        mem_logged <<- TRUE
      } else if (!is_mem && poll %% 10L == 1L) {
        log_fn("row %d (%s) waits: %s", cand$row_k, cand$session, dec$reason)
      }
      return(state)
    }
    ## A running session of this name is this row's own master from an
    ## earlier start of the queue. Adopt it; never start a second.
    if (is_alive) {
      state$status[k] <- "running"
      ## The row records the share of the budget that a launch would
      ## have given it, as the launch below does. The schedule's
      ## `workers` is the plan (150 for a 400-task row); counted against
      ## the caps it holds every pending row.
      state$workers[k] <- as.integer(dec$workers)
      state$claim_cpu_min[k] <- dec$workers * cand$cpus * cand$walltime_min
      log_fn("row %d: session %s is already running; adopted with %d worker(s)",
             cand$row_k, cand$session, as.integer(dec$workers))
      return(state)
    }
    res <- launch(cand, dec$workers, args, exec_dir)
    if (!isTRUE(res$ok)) {
      log_fn("row %d (%s): launcher exit %s, staying pending\n%s", cand$row_k,
             cand$session, as.character(res$status), res$output %||% "")
      return(state)
    }
    state$status[k] <- "running"
    state$workers[k] <- as.integer(dec$workers)
    state$claim_cpu_min[k] <- dec$workers * cand$cpus * cand$walltime_min
    state$started[k] <- format(Sys.time(), "%Y-%m-%d %H:%M:%S")
    state$finished[k] <- ""
    state$exit[k] <- NA_integer_
    log_fn("launched row %d: %s (%s, %s, %d workers, %s, %.0f CPU-min)",
           cand$row_k, cand$session, cand$cell, cand$tag, dec$workers,
           cand$time, state$claim_cpu_min[k])
    tryCatch(queue_state_write(state, args$state), error = function(e)
      log_fn("WARNING: state write after launch failed: %s", conditionMessage(e)))
    log_fn("stagger: sleeping %d s before the next launch",
           args$stagger_sec)
    sleep_fn(args$stagger_sec)
    state
  }
  for (k in which(state$status == "pending"))
    state <- tryCatch(one(state, k), error = function(e) {
      log_fn("WARNING: launch attempt on row %d failed: %s", state$row_k[k],
             conditionMessage(e))
      state
    })
  state
}

#' The final table printed when the loop ends
queue_final_table <- function(state) {
  c(sprintf("%-5s %-22s %-6s %6s %6s %8s %6s %5s  %s",
            "row", "cell", "tag", "S", "reps", "status", "tries", "exit",
            "session"),
    sprintf("%-5d %-22s %-6s %6d %6d %8s %6d %5s  %s", state$row_k,
            state$cell, state$tag, state$S, state$reps, state$status,
            state$tries, ifelse(is.na(state$exit), "-", as.character(state$exit)),
            state$session))
}

## ── Main ──────────────────────────────────────────────────────────────

if (!exists("LB_SOURCING_FOR_TEST")) {

  options(loobench.root = ".")
  suppressPackageStartupMessages(devtools::load_all(".", quiet = TRUE))

  argv <- commandArgs(trailingOnly = TRUE)
  if ("--help" %in% argv) {
    cat(LB_QUEUE_USAGE, "\n", sep = "")
    quit(status = 0L)
  }
  args <- queue_resolve_site(queue_parse_args(argv))
  exec_dir <- lb_queue_exec_dir()
  env <- queue_sweep_env(exec_dir)

  q_log("── run_queue.R ──")
  q_log("queue          = %s", args$queue)
  q_log("state          = %s", args$state)
  q_log("root           = %s", args$root)
  q_log("order          = %s   site = %s", args$order,
        if (nzchar(args$site_file)) args$site_file else args$site)
  q_log("caps           = %d masters, %d workers, %.0f CPU-min",
        args$max_masters, args$worker_cap, args$claim_cap_cpu_min)
  mem_now <- q_mem_free_gib()
  q_log("login memory   = need %g GiB free per new master; now %s GiB free",
        args$min_free_mem_gib, format(round(mem_now, 1), nsmall = 1))
  if (is.na(mem_now) && args$min_free_mem_gib > 0)
    q_log("WARNING: no readable cgroup memory limit; the memory check is off")
  q_log("stagger/poll   = %d s / %d s   max-tries = %d", args$stagger_sec,
        args$poll_sec, args$max_tries)
  q_log("cmdstan-isc    = %s", args$cmdstan_isc)
  for (w in args$warnings) q_log("WARNING: %s", w)

  if (!file.exists(args$queue)) stop(sprintf("run_queue.R: no queue file at %s",
                                             args$queue))
  man <- utils::read.csv(args$queue, stringsAsFactors = FALSE)
  man$row_k <- seq_len(nrow(man))
  if (!"tag" %in% names(man))
    stop("run_queue.R: the queue file has no `tag` column; use the shipped inst/manifest/sweeps.csv")
  sel <- queue_select_rows(man, args$rows, args$tags, args$order)
  if (!nrow(sel)) stop("run_queue.R: --rows / --tags selected no row")

  has_ref <- vapply(unique(sel$cell), function(id)
    !is.null(resolve_model(id)$reference), logical(1))
  q_log("planning %d row(s) ...", nrow(sel))
  schedule <- queue_build_schedule(sel, args, env, has_ref)
  q_log("planned: %d row(s), %d skipped, %.0f est_worker_h",
        nrow(schedule), sum(schedule$status == "skipped"),
        sum(schedule$est_worker_h, na.rm = TRUE))
  n_isc <- sum(schedule$needs_isc %in% TRUE & schedule$status != "skipped")
  if (n_isc > 0L && !nzchar(args$cmdstan_isc))
    q_log(paste0("WARNING: %d row(s) need a CmdStan with ",
                 "laplace_latent_solve_tol (2.40.0 or later), and no ",
                 "--cmdstan-isc is given; their masters use the CmdStan of ",
                 "the site"), n_isc)

  ## ── the schedule table (printed by every run, not only --dry-run) ──
  ## `batch` is folds per task and `task_h` the per-task wall-time estimate
  ## that sized it. A human must see these two numbers before a
  ## two-week launch, because they decide whether a task fits inside its
  ## daemon. A `*` on `batch` marks a row whose batch the
  ## queue passes to the master explicitly.
  ## `ij` marks the rows that get `--ij-mcse` and therefore run one task
  ## per rep. Only these rows produce an IJ cell total, so check this
  ## column.
  cat(sprintf("%-4s %-22s %-6s %2s %6s %5s %6s %6s %7s %5s %9s %9s %s\n",
              "row", "cell", "tag", "ij", "S", "reps", "tasks", "batch",
              "task_h", "W", "time", "worker_h", "session"))
  for (i in seq_len(nrow(schedule)))
    cat(sprintf("%-4d %-22s %-6s %2s %6d %5d %6d %5d%s %7s %5d %9s %9.1f %s%s\n",
                schedule$row_k[i], schedule$cell[i], schedule$tag[i],
                if (isTRUE(schedule$ij_mcse[i])) "ij" else "-",
                schedule$S[i], schedule$reps[i], schedule$n_tasks[i],
                schedule$batch[i],
                if (is.na(schedule$batch_arg[i])) " " else "*",
                .q_fmt_task_h(schedule$task_wall_h[i]),
                schedule$workers[i], schedule$time[i], schedule$est_worker_h[i],
                schedule$session[i],
                if (schedule$status[i] == "skipped") "  [SKIPPED]" else ""))
  todo <- schedule$status != "skipped"
  total_h <- sum(schedule$est_worker_h[todo], na.rm = TRUE)
  cat(sprintf("total est_worker_h = %.0f over %d row(s); ideal wall at %d workers = %.1f d\n",
              total_h, sum(todo), args$worker_cap,
              total_h / args$worker_cap / 24))

  if (args$dry_run) {
    ## The `W` column above is the per-master ceiling (min(n_tasks, 150)).
    ## The remaining budget and the share reserved for the other masters
    ## reduce what a row gets. Simulate the first wave on an empty
    ## cluster: it shows the launch that the user would see.
    sim_state <- queue_state_new(schedule)
    sim <- queue_step_launch(
      sim_state, schedule, args, exec_dir, poll = 1L,
      alive = function(...) FALSE,
      launch = function(...) list(ok = TRUE, status = 0L, output = ""),
      sleep_fn = function(...) invisible(NULL),
      log_fn = function(...) invisible(NULL),
      mem_free = function() NA_real_)
    first <- sim[sim$status == "running", , drop = FALSE]
    cat(sprintf("first wave on an empty cluster: %d master(s), %d worker(s), %.0f CPU-min\n",
                nrow(first), sum(first$workers), sum(first$claim_cpu_min)))
    for (i in seq_len(nrow(first)))
      cat(sprintf("  %-26s %-22s %-6s %3d workers  %s\n", first$session[i],
                  first$cell[i], first$tag[i], first$workers[i], first$time[i]))
    q_log("--dry-run: nothing was launched")
    quit(status = 0L)
  }

  ## ── state ─────────────────────────────────────────────────────────
  state <- queue_state_new(schedule)
  if (file.exists(args$state)) {
    saved <- tryCatch(queue_state_read(args$state), error = function(e) {
      q_log("WARNING: cannot read %s (%s); starting from a fresh state",
            args$state, conditionMessage(e))
      NULL
    })
    state <- queue_state_merge(state, saved)
    q_log("restart: %d done, %d running, %d pending in %s",
          sum(state$status == "done"), sum(state$status == "running"),
          sum(state$status == "pending"), args$state)
  }
  queue_state_write(state, args$state)

  ## A row recorded as `running` in a state file may still run (adopt it)
  ## or be finished for a long time (read its log). Both are normal after a restart.
  for (i in which(state$status == "running")) {
    if (q_tmux_alive(state$session[i])) {
      q_log("adopting running master %s (row %d)", state$session[i],
            state$row_k[i])
      next
    }
    ex <- q_log_exit(state$log[i])
    fin <- queue_on_finish(state$tries[i], ex, args$max_tries)
    state$status[i] <- fin$status
    state$tries[i]  <- fin$tries
    state$exit[i]   <- ex
    state$finished[i] <- format(Sys.time(), "%Y-%m-%d %H:%M:%S")
    q_log("row %d (%s): session gone, EXIT=%s -> %s (try %d)", state$row_k[i],
          state$session[i], ifelse(is.na(ex), "?", ex), fin$status, fin$tries)
  }
  queue_state_write(state, args$state)

  ## ── the loop ──────────────────────────────────────────────────────
  ## No step in this loop may stop the queue. Every external call is
  ## wrapped. The queue logs a row whose handling raises an error and skips
  ## it until the next poll: the queue must run two weeks unattended.
  poll <- 0L
  repeat {
    poll <- poll + 1L

    ## (a) finish check, (b) launch while the budget allows it
    state <- queue_step_finish(state, args)
    state <- queue_step_launch(state, schedule, args, exec_dir, poll)

    ## (c) state + human summary
    tryCatch({
      queue_state_write(state, args$state)
      prog <- stats::setNames(
        vapply(seq_len(nrow(state)), function(i)
          q_progress(args$root, state$cell[i], state$S[i], state$tag[i]),
          integer(1)), state$session)
      dir.create(dirname(args$summary), recursive = TRUE, showWarnings = FALSE)
      writeLines(queue_summary_md(state, args, prog), args$summary)
    }, error = function(e)
      q_log("WARNING: could not write state/summary: %s", conditionMessage(e)))

    left <- sum(state$status %in% c("pending", "running"))
    if (left == 0L) break
    if (poll %% 10L == 1L)
      q_log("poll %d: %d running, %d pending, %d done, %d partial, %d failed",
            poll, sum(state$status == "running"),
            sum(state$status == "pending"), sum(state$status == "done"),
            sum(state$status == "partial"), sum(state$status == "failed"))
    Sys.sleep(args$poll_sec)
  }

  ## ── final report ──────────────────────────────────────────────────
  q_log("── queue finished after %d poll(s) ──", poll)
  cat(paste(queue_final_table(state), collapse = "\n"), "\n", sep = "")
  n_bad <- sum(!state$status %in% c("done", "skipped"))
  q_log("%d done, %d skipped, %d partial, %d failed", sum(state$status == "done"),
        sum(state$status == "skipped"), sum(state$status == "partial"),
        sum(state$status == "failed"))
  quit(status = if (n_bad == 0L) 0L else 1L)
}
