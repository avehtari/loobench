## test-queue.R --- the pure half of exec/run_queue.R.
##
## The queue runs without supervision for two weeks. A test without a
## cluster must check each decision: what it launches, in which order,
## with how many daemons, and what it does with each exit status.
## The pure functions tested here make these decisions. The file is
## sourced with `LB_SOURCING_FOR_TEST <- TRUE`, which skips the main
## body. The parent of the sourcing environment is `globalenv()`, so the
## sourced code finds the package functions on the search path.

Q <- local({
  env <- new.env(parent = globalenv())
  assign("LB_SOURCING_FOR_TEST", TRUE, envir = env)
  sys.source(testthat::test_path("..", "..", "exec", "run_queue.R"),
             envir = env)
  env
})
## The launch step reads the login-node cgroup by default. The tests
## must not depend on the machine that runs them: no memory limit unless
## a test passes `mem_free`. The real reader is kept for its own tests.
real_mem_free_gib <- Q$q_mem_free_gib
assign("q_mem_free_gib", function(...) NA_real_, envir = Q)

EXEC     <- testthat::test_path("..", "..", "exec")
MANIFEST <- testthat::test_path("..", "..", "inst", "manifest", "sweeps.csv")

## The real schedule is built once: it plans 129 rows and reads the fold
## count of 27 cells from inst/extdata.
schedule_once <- local({
  cache <- NULL
  function() {
    if (!is.null(cache)) return(cache)
    args <- Q$queue_parse_args(c("--queue", MANIFEST, "--site", "local", "--dry-run"))
    man <- utils::read.csv(MANIFEST, stringsAsFactors = FALSE)
    man$row_k <- seq_len(nrow(man))
    sel <- Q$queue_select_rows(man, args$rows, args$tags, args$order)
    env <- Q$queue_sweep_env(EXEC)
    has_ref <- vapply(unique(sel$cell),
                      function(id) !is.null(resolve_model(id)$reference),
                      logical(1))
    cache <<- Q$queue_build_schedule(sel, args, env, has_ref)
    cache
  }
})

## A synthetic schedule: same columns, fast, no cell data.
fake_schedule <- function(n, n_tasks = 800L, cpus = 4L, walltime_min = 720,
                          cells = NULL) {
  cells <- cells %||% sprintf("cell%02d", seq_len(n))
  data.frame(
    row_k = seq_len(n), cell = cells, S = 4000L, tag = "slow",
    methods = "cvbridge;brute", role = "method", reps = 100L,
    n_folds = 100L, n_tasks = as.integer(n_tasks), workers = 150L,
    cpus = as.integer(cpus), time = "12:00:00", mem = "16G",
    walltime_min = as.numeric(walltime_min),
    claim_cpu_min = 150 * cpus * walltime_min,
    est_worker_h = seq(100, by = -1, length.out = n), needs_isc = FALSE,
    all_folds = FALSE, batch = 25L, batch_arg = NA_integer_,
    fold_wall_s = 576, task_wall_h = 4,
    session = sprintf("q%03d_cell_slow", seq_len(n)), status = "pending",
    stringsAsFactors = FALSE)
}

`%||%` <- function(a, b) if (is.null(a)) b else a
quiet <- function(...) invisible(NULL)
no_sleep <- function(...) invisible(NULL)
launch_ok <- function(...) list(ok = TRUE, status = 0L, output = "")

## ── 1. argument parsing ───────────────────────────────────────────────

test_that("queue_parse_args fills the documented defaults", {
  withr::local_envvar(LOOBENCH_SITE = NA)
  a <- Q$queue_parse_args(character(0))
  expect_equal(a$queue, file.path("inst", "manifest", "sweeps.csv"))
  expect_equal(a$max_masters, 3L)
  expect_equal(a$min_free_mem_gib, 2)
  expect_equal(a$worker_cap, 120L)
  expect_equal(a$claim_cap_cpu_min, Inf)
  expect_equal(a$stagger_sec, 120L)
  expect_equal(a$poll_sec, 120L)
  expect_equal(a$max_tries, 3L)
  expect_equal(a$order, "cost-desc")
  expect_equal(a$site, "")
  expect_equal(a$site_file, "")
  expect_equal(a$cmdstan_isc, "")
  expect_equal(a$state, file.path("refs_loobench", "_queue", "state.csv"))
  expect_equal(a$summary, file.path("refs_loobench", "_queue", "summary.md"))
  expect_false(a$dry_run)
  expect_false(a$include_nondefault)
  expect_length(a$warnings, 0L)
  ## `--flag=value` is the same as `--flag value`
  b <- Q$queue_parse_args(c("--worker-cap=60", "--order=manifest"))
  expect_equal(b$worker_cap, 60L)
  expect_equal(b$order, "manifest")
})

test_that("the stagger is clamped up to the 90 s minimum", {
  ## Masters started closer together over-submit: each one's respawn
  ## loop sees a stale `squeue` count and submits again. The warning
  ## text of `exec/run_queue.R` carries a cluster note id; the
  ## expectation below checks that string.
  a <- Q$queue_parse_args(c("--stagger-sec", "10"))
  expect_equal(a$stagger_sec, 90L)
  expect_length(a$warnings, 1L)
  expect_match(a$warnings, "below the 90 s minimum", fixed = TRUE)
  expect_equal(Q$queue_parse_args(c("--stagger-sec", "300"))$stagger_sec, 300L)
})

test_that("an unknown flag or order is refused", {
  expect_error(Q$queue_parse_args(c("--bogus", "1")), "unknown flag")
  expect_error(Q$queue_parse_args(c("--order", "random")), "--order must be one of")
  expect_error(Q$queue_parse_args("--worker-cap"), "needs a value")
})

test_that("--rows reads ranges, single rows and a mixture", {
  expect_equal(Q$queue_parse_rows("3"), 3L)
  expect_equal(Q$queue_parse_rows("1:5"), 1:5)
  expect_equal(Q$queue_parse_rows("1:3,9,7"), c(1L, 2L, 3L, 7L, 9L))
  expect_equal(Q$queue_parse_rows("5:5"), 5L)
  expect_length(Q$queue_parse_rows(NULL), 0L)
  expect_error(Q$queue_parse_rows("a:b"), "--rows cannot read")
})

test_that("a cap, an interval or a try count below its floor is refused", {
  ## These values go straight into the loop: `--poll-sec 0` polls
  ## without a pause, `--max-masters 0` launches nothing and keeps
  ## polling, and a negative claim cap refuses every row.
  for (f in c("--max-masters", "--worker-cap", "--poll-sec", "--max-tries"))
    expect_error(Q$queue_parse_args(c(f, "0")), "at least 1")
  expect_error(Q$queue_parse_args(c("--claim-cap-cpu-min", "-1")), "at least 0")
  a <- Q$queue_parse_args(c("--max-masters", "1", "--worker-cap", "1",
                            "--poll-sec", "1", "--max-tries", "1",
                            "--claim-cap-cpu-min", "0"))
  expect_equal(c(a$max_masters, a$worker_cap, a$poll_sec, a$max_tries),
               rep(1L, 4L))
  expect_equal(a$claim_cap_cpu_min, 0)
})

test_that("the queue refuses a repeated flag, a flag as a value and a decimal", {
  ## The first value won, so `--rows 1:3 --rows 7` ran rows 1 to 3.
  expect_error(Q$queue_parse_args(c("--rows", "1:3", "--rows", "7")),
               "more than once")
  ## `--state --dry-run` took the switch as the state path.
  expect_error(Q$queue_parse_args(c("--state", "--dry-run")), "needs a value")
  expect_error(Q$queue_parse_args(c("--max-masters", "2.5")),
               "must be an integer")
  expect_error(Q$queue_parse_args(c("--poll-sec", "-120")),
               "must be an integer")
  ## A row named twice is one row.
  expect_equal(Q$queue_parse_rows("3,3,1"), c(1L, 3L))
})

## ── 2. the schedule on the real manifest ──────────────────────────────

test_that("the dry-run schedule is the whole manifest, minus the skipped rows", {
  skip_if_not(file.exists(MANIFEST))
  s <- schedule_once()
  ## 129 base rows + 15 psis rows at S = 16000 + 5 integrated
  ## validation rows + 6 pupil re-run rows + 6 `pred` and 3 `pmm` rows
  ## + 15 `mm` rows + 7 `balp` rows + 1 `intmm` row + 1 `mlbn` row
  ## + 2 `mixp` rows.
  expect_equal(nrow(s), 190L)
  ## The three verbagg_m* cells have no reference, so the audit cannot
  ## score their method rows; the queue skips them by default.
  expect_equal(sum(s$status == "skipped"), 3L)
  expect_equal(sum(s$status == "pending"), 187L)
  expect_setequal(s$cell[s$status == "skipped"],
                  c("verbagg_m1_group", "verbagg_m2_group", "verbagg_m3_group"))
  ## The rule reads the role and the registry reference only.
  expect_true(Q$queue_is_nondefault(data.frame(role = "method"), FALSE))
  expect_false(Q$queue_is_nondefault(data.frame(role = "method"), TRUE))
  expect_false(Q$queue_is_nondefault(data.frame(role = "reference"), FALSE))
  ## --include-nondefault runs them.
  args <- Q$queue_parse_args(c("--queue", MANIFEST, "--site", "local",
                               "--include-nondefault", "--rows", "100"))
  man <- utils::read.csv(MANIFEST, stringsAsFactors = FALSE)
  man$row_k <- seq_len(nrow(man))
  sel <- Q$queue_select_rows(man, args$rows, args$tags, args$order)
  s2 <- Q$queue_build_schedule(sel, args, Q$queue_sweep_env(EXEC),
                               c(verbagg_m1_group = FALSE))
  expect_equal(s2$status, "pending")
})

test_that("cost-desc starts the long rows first", {
  skip_if_not(file.exists(MANIFEST))
  s <- schedule_once()
  expect_false(is.unsorted(rev(s$est_worker_h)))     # non-increasing
  head10 <- s[seq_len(10L), ]
  ## The critical path of the queue is the rows with the longest wall
  ## time: the verbagg and lsat references.
  expect_equal(head10$cell[1L], "verbagg_group")
  expect_equal(head10$tag[1L], "ref")
  expect_true("lsat_data-lsat_model" %in% head10$cell[head10$tag == "ref"])
  ## ... and `--order manifest` does not reorder anything.
  man <- utils::read.csv(MANIFEST, stringsAsFactors = FALSE)
  man$row_k <- seq_len(nrow(man))
  m <- Q$queue_select_rows(man, integer(0), character(0), "manifest")
  expect_equal(m$row_k, seq_len(nrow(man)))
})

test_that("--rows and --tags select a subset", {
  skip_if_not(file.exists(MANIFEST))
  man <- utils::read.csv(MANIFEST, stringsAsFactors = FALSE)
  man$row_k <- seq_len(nrow(man))
  r <- Q$queue_select_rows(man, 1:10, character(0), "manifest")
  expect_equal(r$row_k, 1:10)
  t <- Q$queue_select_rows(man, integer(0), "ref", "manifest")
  expect_true(all(t$role == "reference"))
  expect_equal(nrow(t), sum(man$tag == "ref"))
  rt <- Q$queue_select_rows(man, 1:10, "slow", "manifest")
  expect_true(all(rt$tag == "slow" & rt$row_k <= 10L))
})

## ── 2b. the walltime floor ────────────────────────────────────────────

test_that("the 24 h floor covers the big references AND the ISC rows", {
  skip_if_not(file.exists(MANIFEST))
  s <- schedule_once()
  mins <- vapply(s$time, Q$.q_time_min, numeric(1), USE.NAMES = FALSE)
  floor_min <- Q$.q_time_min(Q$LB_QUEUE_MIN_TIME)
  expect_equal(floor_min, 1440)

  ## A reference row at S = 16000: the registry `resources$time` is the
  ## S = 4000 figure and a fold refit is 3 to 4 times longer there.
  big_ref <- s$role == "reference" & s$S >= 16000L
  expect_gt(sum(big_ref), 0L)
  expect_true(all(mins[big_ref] >= floor_min))

  ## An ISC row: the ISC pass runs once per task and has no checkpoint.
  ## A walltime kill during the pass loses all of it, so the row gets
  ## the 24 h floor.
  isc <- vapply(s$methods, function(m)
    any(Q$.q_split(m) %in% Q$LB_QUEUE_ISC_METHOD), logical(1),
    USE.NAMES = FALSE)
  expect_gte(sum(isc), 6L)
  expect_true(all(mins[isc] >= floor_min))
  expect_true(all(s$needs_isc[isc]))
  ## The rule reads the method; it does not read the tag or the cost. An
  ## ISC row is a `method` row at S = 4000, so neither half of the
  ## reference rule applies to it.
  expect_true(all(s$role[isc] == "method"))
  expect_true(all(s$S[isc] == 4000L))

  ## The floor applies only to the rows above. A longer walltime lowers
  ## the SLURM queue priority and uses more of the CPU-minute budget.
  ## A short S = 4000 row therefore keeps the
  ## registry walltime.
  plain <- s[s$cell == "sleep" & s$tag == "fast" & s$S == 4000L, ]
  expect_identical(nrow(plain), 1L)
  expect_identical(plain$time, "12:00:00")
  expect_false(plain$needs_isc)

  ## The claim arithmetic follows the raised walltime, so the budget the
  ## queue reserves is the one SLURM will see.
  one <- s[isc, ][1L, ]
  expect_equal(one$walltime_min, floor_min)
  expect_equal(one$claim_cpu_min, one$workers * one$cpus * floor_min)
})

## ── 2c. per-task sizing: --batch-size and the walltime it implies ─────

test_that("the wall estimates divide est_worker_h by the row's `reps`", {
  ## `est_worker_h` is the cost of `reps` reps of the row
  ## (inst/manifest/README.md). Dividing by the rep count of a launch
  ## with `--reps 20` would read a 100-rep figure as a 20-rep one and
  ## make each task 5x too short in the estimate.
  row <- data.frame(reps = 100L, stringsAsFactors = FALSE)
  expect_equal(Q$queue_cost_reps(row, 20L), 100L)
  expect_equal(Q$queue_cost_reps(data.frame(x = 1), 100L), 100L)
  expect_true(is.na(Q$queue_cost_reps(data.frame(x = 1), NA_integer_)))

  ## verbagg_group ref: 17109.2 worker-h over 100 reps of 316 folds.
  w <- Q$queue_row_walls(17109.2, 100L, 316L)
  expect_equal(w$rep_s, 17109.2 * 3600 / 100)
  expect_equal(w$fold_s, 17109.2 * 3600 / 100 / 316)
  expect_equal(round(w$fold_s), 1949)          # ~= fit_loo 557 s x 3.5
  ## A row without a cost estimate in the manifest, or a cell whose data
  ## is absent.
  expect_true(is.na(Q$queue_row_walls(NA_real_, 100L, 316L)$fold_s))
  expect_true(is.na(Q$queue_row_walls(17109.2, 100L, NA_integer_)$fold_s))
  expect_equal(Q$queue_row_walls(17109.2, 100L, NA_integer_)$rep_s,
               17109.2 * 3600 / 100)
})

test_that("the batch aims at 4 h per task and is clamped to [1, n_folds]", {
  expect_equal(Q$queue_batch_size(1949.1, 316L), 7L)   # floor(14400 / 1949)
  expect_equal(Q$queue_batch_size(3600, 100L), 4L)
  ## A fold longer than the target cannot be cut further.
  expect_equal(Q$queue_batch_size(20 * 3600, 316L), 1L)
  ## A short fold never asks for more folds than the cell has.
  expect_equal(Q$queue_batch_size(1, 12L), 12L)
  ## Unsizable rows return NA, and the caller then passes no flag.
  expect_true(is.na(Q$queue_batch_size(NA_real_, 316L)))
  expect_true(is.na(Q$queue_batch_size(1949.1, NA_integer_)))
  expect_true(is.na(Q$queue_batch_size(0, 316L)))
})

test_that("the walltime is 1.5 x the per-task wall, capped at 24 h", {
  ## Never below the registry figure: that figure also reflects memory
  ## and node class.
  expect_equal(Q$queue_row_time("12:00:00", 2 * 3600), "12:00:00")
  expect_equal(Q$queue_row_time("04:00:00", 4 * 3600), "06:00:00")
  expect_equal(Q$queue_row_time("04:00:00", 3.8 * 3600), "06:00:00")
  expect_equal(Q$queue_row_time("04:00:00", 1 * 3600), "04:00:00")
  ## Above 16 h the row gets 24 h; the 1.5 x factor does not apply.
  expect_equal(Q$queue_row_time("12:00:00", 17 * 3600), "24:00:00")
  expect_equal(Q$queue_row_time("12:00:00", 49 * 3600), "24:00:00")
  expect_equal(Q$queue_row_time("12:00:00", 20 * 3600), "24:00:00")
  ## An unknown wall time keeps the registry walltime.
  expect_equal(Q$queue_row_time("12:00:00", NA_real_), "12:00:00")
})

test_that("a slow row is cut to ~4 h per task and says so in the plan", {
  skip_if_not(file.exists(MANIFEST))
  s <- schedule_once()
  ref <- s[s$cell == "verbagg_group" & s$tag == "ref", ]
  expect_identical(nrow(ref), 1L)
  ## 316 folds, ~1950 s per fold refit at S = 16000, times the measured
  ## method-mix factor 2.5 (queue_row_mix_factor()).
  ## The default rule (ceiling(316 / 8) = 40 folds) would be a ~22 h
  ## task on a 24 h daemon; 3 folds is ~3.2 h.
  expect_equal(ref$n_folds, 316L)
  expect_gte(ref$batch, 2L)
  expect_lte(ref$batch, 4L)
  expect_equal(ref$batch_arg, ref$batch)        # passed explicitly
  expect_lt(ref$task_wall_h, 4.5)
  expect_gt(ref$task_wall_h, 2.5)
  ## The task count follows the batch the master will be given.
  expect_equal(ref$n_tasks, ceiling(316 / ref$batch) * ref$reps)
  ## It is still a big reference row, so the 24 h floor applies.
  expect_equal(ref$time, "24:00:00")

  ## Every batched row fits its own walltime with a margin.
  ## A cell whose single fold is longer than the target is the one
  ## exception: it cannot be cut further, and its walltime must hold that
  ## fold.
  sized <- s[!is.na(s$batch_arg), ]
  expect_gt(nrow(sized), 10L)
  expect_true(all(sized$task_wall_h <= Q$LB_QUEUE_TASK_TARGET_H + 1e-9 |
                    sized$batch == 1L))
  expect_true(all(sized$batch >= 1L & sized$batch <= sized$n_folds))
})

test_that("an all_folds row stays one task per rep and gets a full day", {
  skip_if_not(file.exists(MANIFEST))
  s <- schedule_once()
  ij <- s[s$cell == "verbagg_group" & s$tag == "ij", ]
  expect_identical(nrow(ij), 1L)
  expect_true(ij$all_folds)
  ## One task per rep, every fold of the rep in it, and no --batch-size
  ## flag: the IJ cell total is built across the folds of one task.
  expect_equal(ij$batch, 316L)
  expect_equal(ij$batch, ij$n_folds)
  expect_true(is.na(ij$batch_arg))
  expect_equal(ij$n_tasks, ij$reps)
  ## ~49 worker-h per rep, so the per-task wall time is over the 16 h mark.
  expect_gt(ij$task_wall_h, 16)
  expect_equal(ij$time, "24:00:00")

  ## The rule is the same on every ij row of the manifest.
  all_ij <- s[s$tag == "ij", ]
  expect_gt(nrow(all_ij), 3L)
  expect_true(all(all_ij$all_folds))
  expect_true(all(is.na(all_ij$batch_arg)))
  expect_true(all(all_ij$batch == all_ij$n_folds))

  ## A fast row is one task per rep too, and is not "batched" either.
  fast <- s[s$cell == "sleep" & s$tag == "fast" & s$S == 4000L, ]
  expect_true(is.na(fast$batch_arg))
  expect_equal(fast$batch, fast$n_folds)
})

test_that("no row of the queue plans a task longer than its walltime", {
  skip_if_not(file.exists(MANIFEST))
  s <- schedule_once()
  ## The purpose of the sizing: a task that runs longer than the walltime
  ## of its daemon is SIGKILLed and only its fold checkpoints stay. The ij
  ## and isc rows exceed 24 h because their per-task wall time is a full
  ## rep. No other row may exceed its walltime.
  long <- s[is.finite(s$task_wall_h) & s$task_wall_h * 60 > s$walltime_min, ]
  expect_true(all(long$all_folds | long$needs_isc | long$tag == "intloo"))
  ## Every row that the queue sized fits.
  expect_equal(nrow(long[!is.na(long$batch_arg), ]), 0L)
})

## ── 2d. one splitter for the methods string ───────────────────────────

test_that("the mix factor reads every separator of the methods string", {
  ## The manifest writes `;`, a shell list arrives as `a,b` and an
  ## `sbatch --export` list as `a+b`. One splitter reads all of them, so
  ## the readers of the string agree with `--methods`.
  forms <- c("cvbridge;cvbridge_mmall;brute", "cvbridge,cvbridge_mmall,brute",
             "cvbridge+cvbridge_mmall+brute", "cvbridge cvbridge_mmall brute",
             "cvbridge, cvbridge_mmall brute")
  f <- vapply(forms, Q$queue_row_mix_factor, numeric(1), USE.NAMES = FALSE)
  expect_equal(f, rep(2.5, length(forms)))
  ## Two heavy methods, one heavy method, and a row that runs no refit
  ## method.
  expect_equal(Q$queue_row_mix_factor("cvbridge,brute"), 2)
  expect_equal(Q$queue_row_mix_factor("psis+psis_mm+brute"), 1.5)
  expect_equal(Q$queue_row_mix_factor("psis;psis_mm"), 1)
  expect_equal(Q$queue_row_mix_factor(""), 1)
  ## A repeated id is one method, as `--methods` reads it.
  expect_equal(Q$queue_row_mix_factor("brute;brute"), 1.5)
  expect_equal(Q$queue_row_mix_factor("brute,brute,cvbridge"), 2)
})

test_that("the ISC decision reads every separator of the methods string", {
  row <- function(m) data.frame(methods = m, stringsAsFactors = FALSE)
  for (sep in c(";", ",", "+", " ")) {
    m <- paste("psis", "psis_int_la", "psis_int_la_isc", sep = sep)
    expect_true(Q$queue_row_needs_isc(row(m)))
    expect_equal(Q$queue_row_mix_factor(m), 1)
  }
  ## The resolved method list of the row is the second source.
  expect_true(Q$queue_row_needs_isc(row("psis"), "psis_int_la_isc"))
  expect_false(Q$queue_row_needs_isc(row("psis;psis_int_la"), "psis"))
  expect_false(Q$queue_row_needs_isc(row("")))
})

test_that("every method with requires_program isc makes an ISC row", {
  row <- function(m) data.frame(methods = m, stringsAsFactors = FALSE)
  ids <- Q$queue_isc_ids()
  expect_true(all(c("psis_int_la_isc", "psis_mm_int_la_isc",
                    "brute_int_la_isc", "mixis_int_la_isc",
                    "mixis_bal_int_la_isc") %in% ids))
  expect_false("psis_int_la" %in% ids)
  for (id in ids) {
    expect_true(Q$queue_row_needs_isc(row(paste("psis", id, sep = ";"))),
                info = id)
    expect_true(Q$queue_row_needs_isc(row("psis"), id), info = id)
  }
  ## The 24 h floor stays on the rows of psis_int_la_isc, and covers
  ## psis_mm_int_la_isc, which needs the same full ISC pass.
  expect_true(Q$queue_row_isc_floor(row("psis;psis_int_la_isc")))
  expect_true(Q$queue_row_isc_floor(row("psis"), "psis_int_la_isc"))
  expect_true(Q$queue_row_isc_floor(row("psis;psis_mm_int_la_isc")))
  for (id in setdiff(ids, Q$LB_QUEUE_ISC_METHOD))
    expect_false(Q$queue_row_isc_floor(row(paste("psis", id, sep = ";"))),
                 info = id)
})

test_that("the ISC decision of every manifest row has one reading", {
  skip_if_not(file.exists(MANIFEST))
  man <- utils::read.csv(MANIFEST, stringsAsFactors = FALSE)
  ## The schedule plans each row from its manifest string, so the two
  ## readings of that string are the same reading.
  s <- schedule_once()
  str_isc <- vapply(seq_len(nrow(s)), function(i)
    Q$queue_row_needs_isc(s[i, , drop = FALSE]), logical(1))
  expect_identical(str_isc, s$needs_isc)
  ## Every manifest row names method ids. A selection keyword would get
  ## mix factor 1 and no ISC walltime floor, because the queue reads the
  ## string and not the resolved list.
  expect_false(any(man$methods %in% c("headline", "reference")))
})

## ── 3. session names ──────────────────────────────────────────────────

test_that("session names are unique, short and tmux-safe", {
  skip_if_not(file.exists(MANIFEST))
  s <- schedule_once()
  expect_equal(anyDuplicated(s$session), 0L)
  expect_true(all(nchar(s$session) <= 30L))
  expect_true(all(grepl("^[A-Za-z0-9_.-]+$", s$session)))
  ## The row number is in the name, so the log path of a row is
  ## predictable without a lookup.
  expect_true(all(grepl("^q[0-9]{3}_", s$session)))
  ## The longest cell id in the registry still fits.
  long <- Q$queue_session_name(129, "state_wide_presidential_votes-hierarchical_gp",
                               "intloo")
  expect_lte(nchar(long), 30L)
  expect_match(long, "^q129_")
  expect_match(long, "intloo$")
})

## ── 4. capacity: the caps are never exceeded ──────────────────────────

test_that("a launch never exceeds the worker cap, the claim cap or max-masters", {
  args <- Q$queue_parse_args(c("--worker-cap", "120", "--max-masters", "5",
                               "--claim-cap-cpu-min", "300000",
                               "--state", file.path(tempdir(), "qstate.csv")))
  sched <- fake_schedule(12)
  state <- Q$queue_state_new(sched)
  ## One full pass of the launch step with every external call stubbed.
  state <- Q$queue_step_launch(state, sched, args, "exec", poll = 1L,
                               alive = function(...) FALSE, launch = launch_ok,
                               sleep_fn = no_sleep, log_fn = quiet)
  run <- state[state$status == "running", ]
  expect_lte(nrow(run), args$max_masters)
  expect_lte(sum(run$workers), args$worker_cap)
  expect_lte(sum(run$claim_cpu_min), args$claim_cap_cpu_min)
  expect_true(all(run$workers >= 1L))
  ## The cap is also a target: with five masters allowed and a
  ## 120-worker cap, the queue must use several masters. It must not
  ## give the whole cap to the first row.
  expect_gt(nrow(run), 1L)

  ## A second pass adds nothing while the first five hold the budget.
  before <- sum(state$status == "running")
  state2 <- Q$queue_step_launch(state, sched, args, "exec", poll = 2L,
                                alive = function(...) FALSE, launch = launch_ok,
                                sleep_fn = no_sleep, log_fn = quiet)
  expect_equal(sum(state2$status == "running"), before)
})

test_that("the CPU-min cap alone can be the binding constraint", {
  ## 4 cpus x 1440 min = 5760 CPU-min per daemon: a 24 h row is 12
  ## daemons at a 70,000 CPU-min cap, independent of the worker cap.
  args <- Q$queue_parse_args(c("--worker-cap", "120", "--max-masters", "1",
                               "--claim-cap-cpu-min", "70000"))
  w <- Q$queue_launch_workers(n_tasks = 800L, cpus = 4L, walltime_min = 1440,
                              used_workers = 0, used_claim = 0, args = args)
  expect_equal(w, 12L)
  expect_lte(w * 4 * 1440, args$claim_cap_cpu_min)
  ## No budget left -> no launch.
  expect_equal(Q$queue_launch_workers(800L, 4L, 1440, 120, 0, args), 0L)
  expect_equal(Q$queue_launch_workers(800L, 4L, 1440, 0, 70000, args), 0L)
  ## Never more than 150 for one master, never more than the task count.
  big <- Q$queue_parse_args(c("--worker-cap", "1000", "--max-masters", "1",
                              "--claim-cap-cpu-min", "9999999"))
  expect_equal(Q$queue_launch_workers(800L, 4L, 240, 0, 0, big), 150L)
  expect_equal(Q$queue_launch_workers(7L, 4L, 240, 0, 0, big), 7L)
})

test_that("two masters never run on one cell", {
  args <- Q$queue_parse_args(c("--worker-cap", "120", "--max-masters", "5"))
  sched <- fake_schedule(4, cells = c("sleep", "sleep", "roaches", "voice"))
  state <- Q$queue_state_new(sched)
  state$status[1L] <- "running"
  state$workers[1L] <- 20L
  state$claim_cpu_min[1L] <- 20 * 4 * 720
  dec <- Q$queue_can_launch(state, sched[2L, ], args)   # the other sleep row
  expect_false(dec$ok)
  expect_match(dec$reason, "already running")
  expect_true(Q$queue_can_launch(state, sched[3L, ], args)$ok)
})

test_that("a launch needs free login-node memory", {
  args <- Q$queue_parse_args(c("--worker-cap", "120"))
  sched <- fake_schedule(2)
  state <- Q$queue_state_new(sched)
  low <- Q$queue_can_launch(state, sched[1L, ], args, mem_free_gib = 1.9)
  expect_false(low$ok)
  expect_match(low$reason, "login-node memory: 1.9 GiB free, a master needs 2")
  expect_true(Q$queue_can_launch(state, sched[1L, ], args, mem_free_gib = 2)$ok)
  ## No readable limit: no check.
  expect_true(Q$queue_can_launch(state, sched[1L, ], args)$ok)
  ## 0 turns the check off.
  off <- Q$queue_parse_args(c("--min-free-mem-gib", "0"))
  expect_true(Q$queue_can_launch(state, sched[1L, ], off, mem_free_gib = 0.1)$ok)
  expect_equal(Q$queue_parse_args(c("--min-free-mem-gib", "8.5"))$min_free_mem_gib, 8.5)
  expect_error(Q$queue_parse_args(c("--min-free-mem-gib", "-1")))
})

test_that("the launch step launches nothing while memory is low, but adopts", {
  args <- Q$queue_parse_args(c("--worker-cap", "120",
                               "--state", file.path(tempdir(), "qmem.csv")))
  sched <- fake_schedule(3)
  state <- Q$queue_state_new(sched)
  launched <- character(0)
  launch_rec <- function(cand, ...) {
    launched <<- c(launched, cand$session)
    list(ok = TRUE, status = 0L, output = "")
  }
  out <- Q$queue_step_launch(state, sched, args, "exec", poll = 1L,
                             alive = function(...) FALSE, launch = launch_rec,
                             sleep_fn = no_sleep, log_fn = quiet,
                             mem_free = function() 1)
  expect_equal(sum(out$status == "running"), 0L)
  expect_length(launched, 0L)
  ## A master that already runs (a restart of the queue) is adopted,
  ## although the memory is low: it already holds its memory.
  out2 <- Q$queue_step_launch(state, sched, args, "exec", poll = 1L,
                              alive = function(s) s == sched$session[1L],
                              launch = launch_rec, sleep_fn = no_sleep,
                              log_fn = quiet, mem_free = function() 1)
  expect_equal(out2$status[out2$row_k == sched$row_k[1L]], "running")
  expect_length(launched, 0L)
})

test_that("q_mem_free_gib reads the cgroup files and gives NA without a limit", {
  d <- withr::local_tempdir()
  writeLines("21474836480", file.path(d, "memory.max"))
  writeLines(as.character(14 * 1024^3), file.path(d, "memory.current"))
  expect_equal(real_mem_free_gib(d), 6)
  ## The file page cache can be freed: it does not count as used.
  writeLines(as.character(19.5 * 1024^3), file.path(d, "memory.current"))
  writeLines(c("anon 6442450944", sprintf("file %.0f", 14 * 1024^3),
               sprintf("shmem %.0f", 0.5 * 1024^3)),
             file.path(d, "memory.stat"))
  expect_equal(real_mem_free_gib(d), 20 - 19.5 + 13.5)
  ## Above the limit: negative, so a launch is refused.
  unlink(file.path(d, "memory.stat"))
  writeLines(as.character(21 * 1024^3), file.path(d, "memory.current"))
  expect_equal(real_mem_free_gib(d), -1)
  writeLines("garbage", file.path(d, "memory.current"))
  expect_true(is.na(real_mem_free_gib(d)))
  writeLines("max", file.path(d, "memory.max"))
  expect_true(is.na(real_mem_free_gib(d)))
  expect_true(is.na(real_mem_free_gib(file.path(d, "missing"))))
  expect_error(Q$queue_parse_args(c("--min-free-mem-gib", "Inf")), "finite")
})

test_that("with the default caps the first wave is 3 masters of 40 daemons", {
  args <- Q$queue_parse_args(c("--state", file.path(tempdir(), "qdef.csv"),
                               "--claim-cap-cpu-min", "9999999"))
  sched <- fake_schedule(6)
  sched$n_tasks <- 400L
  state <- Q$queue_state_new(sched)
  out <- Q$queue_step_launch(state, sched, args, "exec", poll = 1L,
                             alive = function(...) FALSE, launch = launch_ok,
                             sleep_fn = no_sleep, log_fn = quiet,
                             mem_free = function() 20)
  run <- out[out$status == "running", ]
  expect_equal(nrow(run), 3L)
  expect_equal(sum(run$workers), 120L)
})

## ── 5. the state file ─────────────────────────────────────────────────

test_that("the state round-trips through the csv", {
  path <- file.path(withr::local_tempdir(), "q", "state.csv")
  sched <- fake_schedule(6)
  sched$status[6L] <- "skipped"
  state <- Q$queue_state_new(sched)
  state$status[1:2] <- c("running", "done")
  state$tries[1:2] <- c(1L, 2L)
  state$exit[2L] <- 0L
  state$started[1L] <- "2026-09-20 10:00:00"
  Q$queue_state_write(state, path)
  expect_true(file.exists(path))
  back <- Q$queue_state_read(path)
  expect_equal(names(back), Q$LB_QUEUE_STATE_COLS)
  expect_equal(back$status, state$status)
  expect_equal(back$tries, state$tries)
  expect_equal(back$row_k, state$row_k)
  expect_equal(back$workers, state$workers)
  expect_equal(back$claim_cpu_min, state$claim_cpu_min)
  expect_equal(back$exit, state$exit)
  expect_equal(back$started, state$started)
  ## The write is atomic: no temp file is left behind next to it.
  expect_length(list.files(dirname(path)), 1L)
})

test_that("a saved state is merged into a freshly planned schedule", {
  sched <- fake_schedule(5)
  saved <- Q$queue_state_new(sched)
  saved$status <- c("done", "running", "pending", "failed", "partial")
  saved$tries  <- c(1L, 1L, 0L, 2L, 3L)
  fresh <- Q$queue_state_new(sched)
  m <- Q$queue_state_merge(fresh, saved)
  expect_equal(m$status, saved$status)
  expect_equal(m$tries, saved$tries)
  ## A row the manifest now skips does not come back as running ...
  sched2 <- sched
  sched2$status[2L] <- "skipped"
  m2 <- Q$queue_state_merge(Q$queue_state_new(sched2), saved)
  expect_equal(m2$status[2L], "skipped")
  ## ... but a skipped row that already finished keeps `done`.
  sched3 <- sched
  sched3$status[1L] <- "skipped"
  expect_equal(Q$queue_state_merge(Q$queue_state_new(sched3), saved)$status[1L],
               "done")
  ## A corrupt status is re-queued, not trusted.
  bad <- saved
  bad$status[3L] <- "weird"
  expect_equal(Q$queue_state_merge(Q$queue_state_new(sched), bad)$status[3L],
               "pending")
  ## A row the saved state never saw starts pending.
  m4 <- Q$queue_state_merge(Q$queue_state_new(fake_schedule(6)), saved)
  expect_equal(m4$status[6L], "pending")
})

test_that("a row that the selection does not skip queues again after a restart", {
  ## `--include-nondefault` makes a skipped row `pending` in the fresh
  ## schedule. The saved `skipped` records the earlier selection, not
  ## the history of the row, so the row must run.
  sched <- fake_schedule(3)
  saved <- Q$queue_state_new(sched)
  saved$status <- c("skipped", "done", "skipped")
  m <- Q$queue_state_merge(Q$queue_state_new(sched), saved)
  expect_equal(m$status, c("pending", "done", "pending"))
  expect_equal(m$tries, rep(0L, 3L))
  ## A row that the fresh schedule still skips stays skipped.
  sched2 <- sched
  sched2$status[3L] <- "skipped"
  expect_equal(Q$queue_state_merge(Q$queue_state_new(sched2), saved)$status[3L],
               "skipped")
})

test_that("q_progress counts assembled per-rep files, not IJ sidecars", {
  ## The glob `<cell>_rep*.rds` also matches `<cell>_rep001_ij.rds`; a
  ## count based on it reports more than 100/100 for an `ij` row.
  d <- new_tempdir()
  root <- file.path(d, "refs")
  cell <- "pupil_sigma_group"
  dir <- Q$queue_resume_dir(root, cell, 4000L, "ij")
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  for (r in 1:3) {
    saveRDS(1, file.path(dir, sprintf("%s_rep%03d.rds", cell, r)))
    saveRDS(1, file.path(dir, sprintf("%s_rep%03d_ij.rds", cell, r)))
  }
  ## a fold checkpoint directory must not count either
  dir.create(file.path(dir, sprintf("%s_rep004_folds", cell)))
  saveRDS(1, file.path(dir, sprintf("%s_rep004_folds", cell), "fold0001.rds"))
  expect_equal(Q$q_progress(root, cell, 4000L, "ij"), 3L)
})

test_that("q_progress counts a rep number of more than three digits", {
  ## `--reps-from 1000` writes `<cell>_rep1000.rds`. A count that reads
  ## three digits only reports such a sweep as 0 of 100 for ever.
  d <- new_tempdir()
  root <- file.path(d, "refs")
  dir <- Q$queue_resume_dir(root, "sleep", 4000L, "fast")
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  for (f in c("sleep_rep001.rds", "sleep_rep1000.rds", "sleep_rep001_ij.rds"))
    saveRDS(1, file.path(dir, f))
  expect_equal(Q$q_progress(root, "sleep", 4000L, "fast"), 2L)
})

test_that("a merge keeps the launched resources of a row that was launched", {
  ## Assume a restarted queue takes the planned 150 workers for each
  ## running master and not the 24 it launched with. It then counts 550
  ## of 120 workers in use and never launches again.
  sched <- fake_schedule(5)
  saved <- Q$queue_state_new(sched)
  saved$status <- c("done", "running", "pending", "failed", "partial")
  plan_w <- saved$workers
  saved$workers[c(1L, 2L, 4L, 5L)] <- 24L
  saved$claim_cpu_min[c(1L, 2L, 4L, 5L)] <- 24 * 4 * 1440
  saved$time[2L] <- "24:00:00"
  m <- Q$queue_state_merge(Q$queue_state_new(sched), saved)
  expect_equal(m$workers[c(1L, 2L, 4L, 5L)], rep(24L, 4L))
  expect_equal(m$claim_cpu_min[c(1L, 2L, 4L, 5L)], rep(24 * 4 * 1440, 4L))
  expect_equal(m$time[2L], "24:00:00")
  ## A pending row takes the plan: it has not been launched yet.
  expect_equal(m$workers[3L], plan_w[3L])
  ## The running row now counts as 24 workers for the next launch.
  run_w <- sum(m$workers[m$status %in% "running"])
  expect_equal(run_w, 24L)
})

## ── 6. exit codes drive the re-queue ──────────────────────────────────

test_that("exit 2 is re-queued with tries + 1 until --max-tries", {
  ## exit 2 = PARTIAL: nothing failed, reps are missing. A resume re-uses
  ## every fold checkpoint on disk, so it is fast.
  a <- Q$queue_on_finish(tries = 0L, exit = 2L, max_tries = 3L)
  expect_equal(a$status, "pending")
  expect_equal(a$tries, 1L)
  b <- Q$queue_on_finish(tries = 1L, exit = 2L, max_tries = 3L)
  expect_equal(b$status, "pending")
  expect_equal(b$tries, 2L)
  ## The third finish exhausts --max-tries and the row is terminal.
  d <- Q$queue_on_finish(tries = 2L, exit = 2L, max_tries = 3L)
  expect_equal(d$status, "partial")
  expect_equal(d$tries, 3L)
})

test_that("exit 1 is retried once and then failed; exit 0 is done", {
  ## exit 1 = BROKEN. Retrying more than once uses allocation on the
  ## same defect, so the second failure stops and the user reads the log.
  one <- Q$queue_on_finish(tries = 0L, exit = 1L, max_tries = 3L)
  expect_equal(one$status, "pending")
  expect_equal(one$tries, 1L)
  two <- Q$queue_on_finish(tries = one$tries, exit = 1L, max_tries = 3L)
  expect_equal(two$status, "failed")
  expect_equal(two$tries, 2L)
  ## A missing EXIT= line (killed master, truncated log) is treated the
  ## same way, not as success.
  expect_equal(Q$queue_on_finish(0L, NA_integer_, 3L)$status, "pending")
  expect_equal(Q$queue_on_finish(1L, NA_integer_, 3L)$status, "failed")
  expect_equal(Q$queue_on_finish(0L, 0L, 3L)$status, "done")
  expect_equal(Q$queue_on_finish(2L, 0L, 3L)$status, "done")
})

test_that("the finish step reads tmux and the EXIT line", {
  args <- Q$queue_parse_args(c("--max-tries", "3"))
  sched <- fake_schedule(3)
  state <- Q$queue_state_new(sched)
  state$status <- c("running", "running", "pending")
  logdir <- withr::local_tempdir()
  state$log <- file.path(logdir, sprintf("sweep_%s.log", state$session))
  writeLines(c("== run_sweep", "some output", "EXIT=0"), state$log[1L])
  writeLines(c("== run_sweep", "INCOMPLETE: 40 rep(s) missing", "EXIT=2"),
             state$log[2L])
  out <- Q$queue_step_finish(state, args, alive = function(...) FALSE,
                             exit_of = Q$q_log_exit, log_fn = quiet)
  expect_equal(out$status[1L], "done")
  expect_equal(out$exit[1L], 0L)
  expect_equal(out$status[2L], "pending")      # partial -> resume
  expect_equal(out$tries[2L], 1L)
  expect_true(all(nzchar(out$finished[1:2])))
  ## A log whose last EXIT line is the one of the newest attempt is used.
  cat("EXIT=1\n", file = state$log[1L], append = TRUE)
  expect_equal(Q$q_log_exit(state$log[1L]), 1L)
  expect_true(is.na(Q$q_log_exit(file.path(logdir, "absent.log"))))
})

## ── 6b. the EXIT line is read from the end of the log ─────────────────

test_that("q_log_exit reads the EXIT line from the end of a long log", {
  d <- withr::local_tempdir()
  ## A short log: the whole file is inside the tail window, so the
  ## result is the one of a full read.
  short <- file.path(d, "short.log")
  writeLines(c("== run_sweep", "some output", "EXIT=0"), short)
  expect_equal(Q$q_log_exit(short), 0L)
  ## The last EXIT line is the one of the newest attempt.
  cat("EXIT=2\n", file = short, append = TRUE)
  expect_equal(Q$q_log_exit(short), 2L)

  ## A log above the tail window. A master log grows with the CmdStan
  ## progress output and the queue reads it at every poll, so only the
  ## end is read. The launcher appends `EXIT=<rc>` as the last line, so
  ## the end holds it.
  long <- file.path(d, "long.log")
  filler <- strrep("Iteration: 1000 / 2000 [ 50%]  (Sampling)\r", 2000L)
  writeLines(c("== run_sweep", filler, "EXIT=1"), long)
  expect_gt(file.info(long)$size, Q$LB_QUEUE_LOG_TAIL_BYTES)
  expect_equal(Q$q_log_exit(long), 1L)

  ## An EXIT line further back than the tail window is not read. The
  ## launcher writes that line last, so such a log is truncated or
  ## edited by hand. `queue_on_finish()` reads the NA as a broken
  ## master and gives the row one more launch.
  early <- file.path(d, "early.log")
  writeLines(c("EXIT=0", filler), early)
  expect_true(is.na(Q$q_log_exit(early)))

  ## An absent file and an empty file are both "no EXIT line".
  expect_true(is.na(Q$q_log_exit(file.path(d, "absent.log"))))
  empty <- file.path(d, "empty.log")
  file.create(empty)
  expect_equal(file.info(empty)$size, 0)
  expect_true(is.na(Q$q_log_exit(empty)))
})

test_that("q_log_exit cuts the tail at a byte count and drops a partial line", {
  d <- withr::local_tempdir()
  p <- file.path(d, "sweep.log")
  writeLines(c(strrep("a", 30L), strrep("b", 30L), "EXIT=4"), p)
  ## The window holds the last line and a part of the line before it.
  expect_equal(Q$q_log_exit(p, tail_bytes = 20L), 4L)
  ## A window that starts inside the EXIT line reads no EXIT line: the
  ## first line of such a window is a part of a line and is dropped.
  expect_true(is.na(Q$q_log_exit(p, tail_bytes = 4L)))
  ## A window that does not reach the EXIT line reads nothing.
  writeLines(c("EXIT=4", strrep("c", 200L)), p)
  expect_true(is.na(Q$q_log_exit(p, tail_bytes = 20L)))
})

test_that("q_log_exit reads a log with carriage returns, NUL bytes and invalid UTF-8", {
  d <- withr::local_tempdir()
  ## `tee` keeps the carriage returns of the CmdStan progress output, so
  ## the EXIT line can follow a `\r`.
  cr <- file.path(d, "cr.log")
  writeBin(charToRaw("progress 50%\rprogress 100%\rEXIT=3\n"), cr)
  expect_equal(Q$q_log_exit(cr), 3L)
  ## A truncated write leaves NUL bytes, and the cut of the window can
  ## divide a multibyte character. Both are bytes that no EXIT line
  ## holds, and neither may stop the read.
  raw <- file.path(d, "raw.log")
  writeBin(c(charToRaw("output"), as.raw(c(0L, 0L, 255L, 254L)),
             charToRaw("\nEXIT=2\n")), raw)
  expect_equal(Q$q_log_exit(raw), 2L)
})

test_that("a restart adopts the masters that are still running", {
  args <- Q$queue_parse_args(c("--max-tries", "3"))
  sched <- fake_schedule(3)
  state <- Q$queue_state_new(sched)
  state$status <- c("running", "running", "done")
  state$tries <- c(1L, 1L, 1L)
  ## tmux still has row 1, not row 2; row 2's log says it finished.
  logdir <- withr::local_tempdir()
  state$log <- file.path(logdir, sprintf("sweep_%s.log", state$session))
  writeLines("EXIT=0", state$log[2L])
  alive <- function(session) identical(session, state$session[1L])
  out <- Q$queue_step_finish(state, args, alive = alive,
                             exit_of = Q$q_log_exit, log_fn = quiet)
  expect_equal(out$status, c("running", "done", "done"))
  expect_equal(out$tries[1L], 1L)              # adopted, not counted again
  expect_equal(out$tries[2L], 2L)
  ## And the launch step uses a running session instead of starting a
  ## second master for the same row.
  st <- Q$queue_state_new(sched)
  st2 <- Q$queue_step_launch(st, sched, args, "exec", poll = 1L,
                             alive = function(s) identical(s, sched$session[1L]),
                             launch = function(...)
                               stop("must not launch an adopted row"),
                             sleep_fn = no_sleep, log_fn = quiet)
  expect_equal(st2$status[1L], "running")
})

test_that("an adopted row holds the budget share, not the planned pool", {
  ## The schedule plans 150 workers for an 800-task row. A row whose
  ## master already runs must count as the share that a launch would
  ## have given it. With the plan value the queue counts 150 of 120
  ## workers in use and holds every pending row.
  args <- Q$queue_parse_args(c("--worker-cap", "120", "--max-masters", "5",
                               "--state", file.path(withr::local_tempdir(),
                                                    "state.csv")))
  sched <- fake_schedule(2)
  state <- Q$queue_state_new(sched)
  expect_equal(state$workers[1L], 150L)
  out <- Q$queue_step_launch(state, sched, args, "exec", poll = 1L,
                             alive = function(s) identical(s, sched$session[1L]),
                             launch = function(cand, ...)
                               if (identical(as.character(cand$session),
                                             sched$session[1L]))
                                 stop("must not launch an adopted row")
                               else launch_ok(),
                             sleep_fn = no_sleep, log_fn = quiet)
  expect_equal(out$status[1L], "running")
  expect_lte(out$workers[1L], args$worker_cap)
  expect_equal(out$claim_cpu_min[1L],
               out$workers[1L] * sched$cpus[1L] * sched$walltime_min[1L])
  ## The second row then starts inside the caps as well.
  run <- out[out$status %in% "running", , drop = FALSE]
  expect_equal(nrow(run), 2L)
  expect_lte(sum(run$workers), args$worker_cap)
  expect_lte(sum(run$claim_cpu_min), args$claim_cap_cpu_min)
})

test_that("queue_resolve_site takes the flags, else the environment, else stops", {
  cfg <- function(site = "", file = "") list(site_env = site, site_file = file)
  a <- Q$queue_parse_args(character(0))
  expect_error(Q$queue_resolve_site(a, cfg()), "give --site <name> or --site-file")
  expect_identical(Q$queue_resolve_site(a, cfg(site = "local"))$site, "local")
  expect_error(Q$queue_resolve_site(a, cfg("local", "/x/site.R")), "both set")
  f <- withr::local_tempfile(fileext = ".R")
  writeLines('site <- site_entry("mycluster")', f)
  r <- Q$queue_resolve_site(a, cfg(file = f))
  expect_identical(r$site_file, normalizePath(f))
  expect_identical(Q$queue_site_argv(r), c("--site-file", normalizePath(f)))
  ## A flag wins over the environment; both flags are an error.
  b <- Q$queue_parse_args(c("--site", "local"))
  expect_identical(Q$queue_resolve_site(b, cfg(file = f))$site_file, "")
  expect_identical(Q$queue_site_argv(Q$queue_resolve_site(b, cfg())), c("--site", "local"))
  expect_error(Q$queue_resolve_site(Q$queue_parse_args(c("--site", "x", "--site-file", f)),
                                    cfg()), "not both")
  expect_error(Q$queue_resolve_site(Q$queue_parse_args(c("--site-file", "/no/such.R")),
                                    cfg()), "not found")
  expect_error(Q$queue_site_argv(a), "no site")
})

test_that("a row passes the site file of the queue to its master", {
  f <- withr::local_tempfile(fileext = ".R")
  writeLines('site <- site_entry("mycluster")', f)
  args <- Q$queue_resolve_site(Q$queue_parse_args(c("--site-file", f)),
                               list(site_env = "", site_file = ""))
  lc <- Q$queue_launch_cmd(fake_schedule(1)[1L, ], 40L, args, EXEC)
  i <- match("--site-file", lc$args)
  expect_false(is.na(i))
  expect_identical(lc$args[[i + 1L]], normalizePath(f))
  expect_false("--site" %in% lc$args)
})

## ── 7. the launch command line ────────────────────────────────────────

test_that("the launcher command carries the manifest row and the tag", {
  args <- Q$queue_parse_args(c("--cmdstan-isc", "/opt/cmdstan-laisc",
                               "--site", "local"))
  sched <- fake_schedule(1)
  lc <- Q$queue_launch_cmd(sched[1L, ], 40L, args, EXEC)
  expect_match(lc$cmd, "run_sweep_launch\\.sh$")
  expect_equal(lc$args[1:2], c(sched$session[1L], "--"))
  a <- lc$args
  expect_true(all(c("--manifest-row", "1", "--tag", "slow",
                    "--job-name", sched$session[1L], "--workers", "40",
                    "--time", "12:00:00", "--site", "local") %in% a))
  ## The row runs its own `reps`: the queue passes no rep count.
  expect_false("--reps" %in% a)
  ## The ISC CmdStan goes only to the rows that need it.
  expect_false("--cmdstan" %in% a)
  isc <- sched
  isc$needs_isc <- TRUE
  expect_true("--cmdstan" %in% Q$queue_launch_cmd(isc[1L, ], 40L, args, EXEC)$args)
  ## Without --cmdstan-isc an ISC row gets no --cmdstan flag.
  none <- Q$queue_parse_args(c("--site", "local"))
  expect_false("--cmdstan" %in% Q$queue_launch_cmd(isc[1L, ], 40L, none, EXEC)$args)
})

test_that("--sig-figs is passed only on rows whose manifest sets it", {
  args <- Q$queue_parse_args(c("--site", "local"))
  sched <- fake_schedule(1)
  ## A schedule without the column passes nothing.
  expect_false("--sig-figs" %in% Q$queue_launch_cmd(sched[1L, ], 40L, args, EXEC)$args)
  sched$sig_figs <- NA_integer_
  expect_false("--sig-figs" %in% Q$queue_launch_cmd(sched[1L, ], 40L, args, EXEC)$args)
  sched$sig_figs <- 18L
  a <- Q$queue_launch_cmd(sched[1L, ], 40L, args, EXEC)$args
  expect_equal(a[match("--sig-figs", a) + 1L], "18")
})

test_that("the real schedule carries sig_figs 18 on the pupil_group intmm row only", {
  skip_if_not(file.exists(MANIFEST))
  s <- schedule_once()
  hit <- s[!is.na(s$sig_figs), , drop = FALSE]
  expect_equal(nrow(hit), 1L)
  expect_equal(hit$cell, "pupil_group")
  expect_equal(hit$tag, "intmm")
  expect_equal(hit$sig_figs, 18L)
})

test_that("--batch-size is passed only for a row the queue sized", {
  args <- Q$queue_parse_args(c("--site", "local"))
  sched <- fake_schedule(1)
  ## `batch_arg = NA` is "let the master's own rule decide". An
  ## all_folds row and a fast row are both that case, and neither may
  ## receive a flag that could split the rep.
  expect_false("--batch-size" %in%
                 Q$queue_launch_cmd(sched[1L, ], 40L, args, EXEC)$args)
  sized <- sched
  sized$batch_arg <- 7L
  a <- Q$queue_launch_cmd(sized[1L, ], 40L, args, EXEC)$args
  expect_true("--batch-size" %in% a)
  expect_equal(a[[match("--batch-size", a) + 1L]], "7")
  ## A schedule without the two batch columns passes no flag either.
  old <- sched[, setdiff(names(sched), c("batch", "batch_arg")), drop = FALSE]
  expect_false("--batch-size" %in%
                 Q$queue_launch_cmd(old[1L, ], 40L, args, EXEC)$args)
})

test_that("the call of the launcher quotes every argument", {
  ## `system2()` quotes the command and not the arguments, so a path
  ## with a space in it became two arguments and the launcher read the
  ## second half as a flag.
  skip_if(!nzchar(Sys.which("sh")), "sh not found")
  d <- withr::local_tempdir()
  exec_dir <- file.path(d, "my exec")
  dir.create(exec_dir)
  seen <- file.path(d, "args.txt")
  sh <- file.path(exec_dir, "run_sweep_launch.sh")
  writeLines(c("#!/bin/sh",
               sprintf("printf '%%s\\n' \"$@\" > %s", shQuote(seen))), sh)
  Sys.chmod(sh, "0755")
  args <- Q$queue_parse_args(c("--cmdstan-isc", file.path(d, "cmdstan la isc"),
                               "--site", "local"))
  sched <- fake_schedule(1)
  sched$needs_isc <- TRUE
  res <- Q$q_launch(sched[1L, ], 40L, args, exec_dir)
  expect_true(res$ok, info = res$output)
  expect_identical(readLines(seen),
                   Q$queue_launch_cmd(sched[1L, ], 40L, args, exec_dir)$args)
})

test_that("a launcher refusal leaves the row pending", {
  ## run_sweep_launch.sh exits 3 (session exists) or 4 (another master
  ## holds the cell). Neither is an error of the queue: the row waits.
  args <- Q$queue_parse_args(c("--state", file.path(withr::local_tempdir(),
                                                    "state.csv")))
  sched <- fake_schedule(2)
  state <- Q$queue_state_new(sched)
  out <- Q$queue_step_launch(state, sched, args, "exec", poll = 1L,
                             alive = function(...) FALSE,
                             launch = function(...)
                               list(ok = FALSE, status = 4L, output = "overlap"),
                             sleep_fn = no_sleep, log_fn = quiet)
  expect_true(all(out$status == "pending"))
  ## A launcher that throws does not stop the queue either.
  out2 <- Q$queue_step_launch(state, sched, args, "exec", poll = 1L,
                              alive = function(...) FALSE,
                              launch = function(...) stop("ssh died"),
                              sleep_fn = no_sleep, log_fn = quiet)
  expect_true(all(out2$status == "pending"))
})

## ── 8. the summary ────────────────────────────────────────────────────

test_that("summary.md reports the counts, the running rows and the failures", {
  args <- Q$queue_parse_args(c("--site", "local"))
  sched <- fake_schedule(4)
  state <- Q$queue_state_new(sched)
  state$status <- c("running", "done", "failed", "pending")
  state$started[1L] <- format(Sys.time() - 3600, "%Y-%m-%d %H:%M:%S")
  md <- Q$queue_summary_md(state, args,
                           progress = stats::setNames(c(25L, 100L, 0L, 0L),
                                                      state$session))
  expect_true(any(grepl("^# loobench sweep queue", md)))
  expect_true(any(grepl("\\| running \\| 1 \\|", md)))
  expect_true(any(grepl(state$session[1L], md, fixed = TRUE)))
  expect_true(any(grepl("25/100", md, fixed = TRUE)))   # progress
  expect_true(any(grepl("Needs a human", md)))
  expect_true(any(grepl(state$session[3L], md, fixed = TRUE)))
})

## ── 9. the manifest columns the queue depends on ──────────────────────

test_that("every manifest tag is unique within (cell, S)", {
  skip_if_not(file.exists(MANIFEST))
  man <- utils::read.csv(MANIFEST, stringsAsFactors = FALSE)
  ## The public column contract (inst/manifest/README.md).
  expect_identical(names(man), c("cell", "class", "fold_kind", "methods", "tag",
                                 "ij_mcse", "sig_figs", "S", "reps", "est_worker_h",
                                 "role", "notes"))
  expect_true(all(nzchar(man$tag)))
  ## This is the purpose of the column: resume_dir_for() is
  ## <root>/<cell>/S<S>[_<tag>] and the fold checkpoints inside are named
  ## per (cell, rep, fold), so two rows of one (cell, S) without
  ## distinct tags would overwrite each other's checkpoints.
  expect_equal(anyDuplicated(man[c("cell", "S", "tag")]), 0L)
  ## Tags are directory and session components.
  expect_true(all(grepl("^[a-z0-9]{2,6}$", man$tag)))
})

test_that("the manifest marks 24 IJ rows, and pupil_sigma_group ref is not one", {
  skip_if_not(file.exists(MANIFEST))
  man <- utils::read.csv(MANIFEST, stringsAsFactors = FALSE)
  expect_true("ij_mcse" %in% names(man))
  expect_type(man$ij_mcse, "logical")
  expect_false(anyNA(man$ij_mcse))
  expect_equal(sum(man$ij_mcse), 24L)
  ## The column and the tag are two forms of one value.
  expect_identical(man$ij_mcse, man$tag == "ij")
  ## Every IJ row is `cvbridge` alone at S = 4000, which is what the
  ## `--ij-mcse` config patch (`cvbridge$ij_mcse`) can act on.
  ij <- man[man$ij_mcse, , drop = FALSE]
  expect_true(all(ij$methods == "cvbridge"))
  expect_true(all(ij$S == 4000L))
  expect_true(all(ij$role == "method"))
  expect_equal(anyDuplicated(ij$cell), 0L)

  ## The pupil_sigma_group reference at S = 16000 is a normal batched
  ## reference row, not an IJ row: the column says so, and nothing else
  ## is read.
  ref <- man[man$cell == "pupil_sigma_group" & man$tag == "ref" &
               man$S == 16000, , drop = FALSE]
  expect_identical(nrow(ref), 1L)
  expect_false(ref$ij_mcse)
  expect_false(Q$queue_row_ij_mcse(ref))
  expect_false(Q$queue_row_all_folds(ref, "cvbridge_marg"))
  ## And an IJ row is read as one through the column alone.
  expect_true(Q$queue_row_ij_mcse(ij[1L, , drop = FALSE]))
  expect_true(Q$queue_row_all_folds(ij[1L, , drop = FALSE], "cvbridge"))
})

test_that("a manifest without the ij_mcse column is refused, not guessed", {
  skip_if_not(file.exists(MANIFEST))
  man <- utils::read.csv(MANIFEST, stringsAsFactors = FALSE)
  old <- man[man$tag == "ij", setdiff(names(man), "ij_mcse"), drop = FALSE]
  ## A FALSE without an error would launch 24 rows without `--ij-mcse`.
  ## Each rep would then split into eight tasks, and `run_task()` would
  ## refuse each one after the daemon pool started.
  expect_error(Q$queue_row_ij_mcse(old[1L, , drop = FALSE]), "ij_mcse")
  expect_error(Q$queue_row_ij_mcse(old[1L, , drop = FALSE]),
               "shipped inst/manifest/sweeps.csv", fixed = TRUE)
  expect_error(Q$queue_row_all_folds(old[1L, , drop = FALSE], "cvbridge"),
               "ij_mcse")
})

test_that("a broken all_folds lookup stops the planning", {
  skip_if_not(file.exists(MANIFEST))
  man <- utils::read.csv(MANIFEST, stringsAsFactors = FALSE)
  row <- man[!man$ij_mcse, , drop = FALSE][1L, , drop = FALSE]
  expect_false(Q$queue_row_all_folds(row, "cvbridge"))
  ## An error in the registry lookup is a defect, not "this row needs no
  ## all-folds task". Read as FALSE, it splits the rep of an all_folds
  ## row into eight tasks, and the worker refuses every one of them
  ## after SLURM allocated the pool.
  testthat::local_mocked_bindings(
    .lb_needs_all_folds = function(...) stop("the lookup is broken"),
    .package = "loobench")
  expect_error(Q$queue_row_all_folds(row, "cvbridge"), "the lookup is broken")
})

test_that("the planner reports the warnings of a row", {
  skip_if_not(file.exists(MANIFEST))
  args <- Q$queue_parse_args(c("--queue", MANIFEST, "--site", "local"))
  man <- utils::read.csv(MANIFEST, stringsAsFactors = FALSE)
  man$row_k <- seq_len(nrow(man))
  row <- man[man$cell == "sleep" & man$tag == "fast" & man$S == 4000L, ,
             drop = FALSE][1L, , drop = FALSE]
  seen <- character(0)
  rec <- function(fmt, ...) seen <<- c(seen, sprintf(fmt, ...))
  pl <- Q$queue_plan_row(row, args, Q$queue_sweep_env(EXEC),
                         fold_count = function(spec) NA_integer_, log_fn = rec)
  ## Without a fold count the plan is one task per rep. The user must
  ## read why, because the row then needs a walltime for a whole rep.
  expect_equal(pl$n_tasks, pl$reps)
  expect_true(any(grepl("fold count unknown", seen, fixed = TRUE)))
  expect_true(any(grepl(sprintf("row %d", row$row_k), seen, fixed = TRUE)))
  ## A row whose cell data is on this machine reports nothing.
  seen <- character(0)
  Q$queue_plan_row(row, args, Q$queue_sweep_env(EXEC), log_fn = rec)
  expect_length(seen, 0L)
})

test_that("an ISC row without psis_int_la_isc gets the ISC CmdStan, not the 24 h floor", {
  skip_if_not(file.exists(MANIFEST))
  args <- Q$queue_parse_args(c("--queue", MANIFEST, "--site", "local"))
  man <- utils::read.csv(MANIFEST, stringsAsFactors = FALSE)
  man$row_k <- seq_len(nrow(man))
  row <- man[man$cell == "sleep" & man$tag == "fast" & man$S == 4000L, ,
             drop = FALSE][1L, , drop = FALSE]
  env <- Q$queue_sweep_env(EXEC)
  pl0 <- Q$queue_plan_row(row, args, env, log_fn = function(...) NULL)
  expect_false(pl0$needs_isc)
  expect_false(identical(pl0$time, Q$LB_QUEUE_MIN_TIME))
  ## The methods string names an ISC method other than psis_int_la_isc.
  row$methods <- "psis;brute_int_la_isc"
  pl <- Q$queue_plan_row(row, args, env, log_fn = function(...) NULL)
  expect_true(pl$needs_isc)
  expect_identical(pl$time, pl0$time)
  ## psis_int_la_isc keeps the floor.
  row$methods <- "psis;psis_int_la_isc"
  pl2 <- Q$queue_plan_row(row, args, env, log_fn = function(...) NULL)
  expect_identical(pl2$time, Q$LB_QUEUE_MIN_TIME)
})

test_that("the schedule passes --ij-mcse on exactly the IJ rows", {
  skip_if_not(file.exists(MANIFEST))
  s <- schedule_once()
  man <- utils::read.csv(MANIFEST, stringsAsFactors = FALSE)
  man$row_k <- seq_len(nrow(man))
  expect_identical(s$ij_mcse, man$ij_mcse[match(s$row_k, man$row_k)])
  expect_equal(sum(s$ij_mcse), 24L)
  ## An IJ row is an all_folds row: one task per rep, no --batch-size.
  expect_true(all(s$all_folds[s$ij_mcse]))
  expect_true(all(is.na(s$batch_arg[s$ij_mcse])))
  expect_true(all(s$n_tasks[s$ij_mcse] == s$reps[s$ij_mcse]))

  args <- Q$queue_parse_args(c("--queue", MANIFEST, "--site", "local"))
  has_flag <- vapply(seq_len(nrow(s)), function(i)
    "--ij-mcse" %in% Q$queue_launch_cmd(s[i, , drop = FALSE], 40L, args,
                                        EXEC)$args, logical(1))
  expect_identical(has_flag, s$ij_mcse)

  ## The launch line of one IJ row, in full: the flag is there, the
  ## batch flag is not, and the row still carries its manifest row
  ## number and tag.
  i <- which(s$ij_mcse)[1L]
  a <- Q$queue_launch_cmd(s[i, , drop = FALSE], 40L, args, EXEC)$args
  expect_true(all(c("--manifest-row", as.character(s$row_k[i]),
                    "--ij-mcse", "--tag", "ij") %in% a))
  expect_false("--batch-size" %in% a)
})

test_that("pupil_sigma_group ref is planned as a batched reference row", {
  skip_if_not(file.exists(MANIFEST))
  s <- schedule_once()
  ref <- s[s$cell == "pupil_sigma_group" & s$tag == "ref" & s$S == 16000, ,
           drop = FALSE]
  expect_identical(nrow(ref), 1L)
  ## An all_folds plan would make one task of every fold of the rep
  ## (~9 h at S = 16000) instead of the sized batches below.
  expect_false(ref$ij_mcse)
  expect_false(ref$all_folds)
  expect_false(is.na(ref$batch_arg))
  expect_lt(ref$batch, ref$n_folds)
  expect_equal(ref$n_tasks, ceiling(ref$n_folds / ref$batch) * ref$reps)
  ## It is still a reference row at S = 16000, so the 24 h floor holds.
  expect_equal(ref$time, "24:00:00")
  ## Its IJ sibling is the row that runs one task per rep.
  ij <- s[s$cell == "pupil_sigma_group" & s$tag == "ij", , drop = FALSE]
  expect_true(ij$ij_mcse)
  expect_equal(ij$n_tasks, ij$reps)
})

test_that("est_worker_h is finite and positive on every row", {
  skip_if_not(file.exists(MANIFEST))
  man <- utils::read.csv(MANIFEST, stringsAsFactors = FALSE)
  expect_true("est_worker_h" %in% names(man))
  expect_true(all(is.finite(man$est_worker_h)))
  expect_true(all(man$est_worker_h > 0))
  ## The known shape of the cost: the verbagg reference dominates, and
  ## the whole queue is thousands of worker-hours.
  expect_gt(sum(man$est_worker_h), 5000)
  expect_equal(man$cell[which.max(man$est_worker_h)], "verbagg_group")
  ## The ISC rows use the measured per-rep cost of the Stan engine: less
  ## than 1 worker-h per rep, so 5 is a wide bound. A `verbagg_m*` row
  ## carries more methods than the `verbagg_group` ISC row, so it costs
  ## at least as much.
  isc <- man[man$tag == "isc", ]
  expect_gte(nrow(isc), 6L)
  expect_true(all(isc$est_worker_h / isc$reps < 5))
  vb <- isc$est_worker_h[isc$cell == "verbagg_group"]
  expect_length(vb, 1L)
  expect_true(all(isc$est_worker_h[grepl("^verbagg_m", isc$cell)] >= vb))
})
