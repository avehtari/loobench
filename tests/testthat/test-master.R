## test-master.R --- task construction, resume, and the dispatch loop.
##
## No cluster and no CmdStan. The dispatch tests use local mirai daemons
## and a stub `worker_fn` that writes fold checkpoints, so the loop is
## exercised end to end (dispatch, requeue, outer attempt, the
## persisted-result rule) without fitting anything.
##
## `sleep` is the cell throughout: 144 LOO folds, and its data is a
## 1.5 kB rds that `adapter_for("brms")$load_data()` reads directly.

## ── Helpers ───────────────────────────────────────────────────────────

## A stub worker must be shippable: no closure over the test's
## environment, base functions only. `dispatch_with_respawn()` resets
## the environment anyway; doing it here documents the contract.
shippable <- function(f) {
  environment(f) <- globalenv()
  f
}

## Writes one checkpoint per fold, at the path that `fold_ckpt_path()`
## returns.
stub_ok <- shippable(function(task_row, pkg_dir, runtime) {
  d <- file.path(task_row$out_dir,
                 sprintf("%s_rep%03d_folds", task_row$cell, task_row$rep_id))
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
  ## One `elpd_<id>` column per method of the task: the resume check reads
  ## the `elpd_*` columns of the first checkpoint.
  m <- unlist(task_row$methods)
  for (f in task_row$fold_set) {
    row <- data.frame(fold = f)
    for (id in m) row[[paste0("elpd_", id)]] <- 0
    saveRDS(row, file.path(d, sprintf("fold%04d.rds", f)))
  }
  length(task_row$fold_set)
})

## Writes checkpoints that satisfy the sweep schema, so the master's
## progressive assembly can assemble them. `stub_ok` above
## writes a one-column frame on purpose (the dispatch tests are about
## dispatch); this one is for the assembly tests.
##
## The column list comes in `runtime$schema_cols`, not from
## `schema_for()`: a local mirai daemon in these tests is a bare R
## process (no `setup_expr`, so no `devtools::load_all()`), and a
## package function referenced by name would not resolve there. The same
## rule applies on a cluster daemon: everything the worker needs comes
## in through its arguments.
##
## `runtime$fail_reps` makes the named reps fail for ever. The test
## "one task that never succeeds must not block the sweep" uses this.
stub_schema <- shippable(function(task_row, pkg_dir, runtime) {
  if (as.integer(task_row$rep_id) %in% as.integer(runtime$fail_reps))
    stop("this rep never succeeds")
  d <- file.path(task_row$out_dir,
                 sprintf("%s_rep%03d_folds", task_row$cell, task_row$rep_id))
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
  cols <- runtime$schema_cols
  for (f in task_row$fold_set) {
    row <- data.frame(cell = task_row$cell, rep_id = task_row$rep_id,
                      fold = as.integer(f), S = 400L,
                      fit_full_n_divergent = 0L,
                      fit_full_n_max_treedepth = 0L,
                      fit_full_min_ebfmi = 1.1,
                      fit_full_init_kind = "pathfinder",
                      fit_mix_init_kind = NA_character_,
                      stringsAsFactors = FALSE)
    for (cc in setdiff(cols, names(row))) row[[cc]] <- -1 - as.integer(f)
    saveRDS(row[, cols, drop = FALSE],
            file.path(d, sprintf("fold%04d.rds", f)))
  }
  length(task_row$fold_set)
})

## Writes its checkpoints, then copies whatever `_master_heartbeat` is
## in the sweep directory at that moment. A copy that exists proves the
## master wrote the heartbeat from inside its poll loop, while this task
## was running, and not only once at the end.
stub_heartbeat_probe <- shippable(function(task_row, pkg_dir, runtime) {
  Sys.sleep(0.6)
  hb <- file.path(task_row$out_dir, "_master_heartbeat")
  if (file.exists(hb))
    file.copy(hb, file.path(task_row$out_dir,
                            sprintf("hb_rep%03d.txt", task_row$rep_id)),
              overwrite = TRUE)
  d <- file.path(task_row$out_dir,
                 sprintf("%s_rep%03d_folds", task_row$cell, task_row$rep_id))
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
  for (f in task_row$fold_set)
    saveRDS(do.call(data.frame, c(list(fold = f), stats::setNames(as.list(rep(0, length(unlist(task_row$methods)))), paste0("elpd_", unlist(task_row$methods))))), file.path(d, sprintf("fold%04d.rds", f)))
  length(task_row$fold_set)
})

## Fails the first time it sees a task, succeeds afterwards. The counter
## is a file, because every try runs in a different process.
stub_flaky <- shippable(function(task_row, pkg_dir, runtime) {
  marker <- file.path(task_row$out_dir,
                      sprintf("tried_%03d_%03d.marker", task_row$rep_id,
                              task_row$task_id))
  dir.create(dirname(marker), recursive = TRUE, showWarnings = FALSE)
  if (!file.exists(marker)) {
    file.create(marker)
    stop("transient node failure")
  }
  d <- file.path(task_row$out_dir,
                 sprintf("%s_rep%03d_folds", task_row$cell, task_row$rep_id))
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
  for (f in task_row$fold_set)
    saveRDS(do.call(data.frame, c(list(fold = f), stats::setNames(as.list(rep(0, length(unlist(task_row$methods)))), paste0("elpd_", unlist(task_row$methods))))), file.path(d, sprintf("fold%04d.rds", f)))
  length(task_row$fold_set)
})

## Declines the first try with the worker's walltime condition, then
## computes. mirai erases the condition class, so the message carries the
## token the master matches on.
stub_walltime <- shippable(function(task_row, pkg_dir, runtime) {
  marker <- file.path(task_row$out_dir,
                      sprintf("declined_%03d_%03d.marker", task_row$rep_id,
                              task_row$task_id))
  dir.create(dirname(marker), recursive = TRUE, showWarnings = FALSE)
  if (!file.exists(marker)) {
    file.create(marker)
    stop(structure(class = c("lb_walltime", "error", "condition"),
                   list(message = "lb_walltime: 900 s left, task needs 1800 s",
                        call = NULL)))
  }
  d <- file.path(task_row$out_dir,
                 sprintf("%s_rep%03d_folds", task_row$cell, task_row$rep_id))
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
  for (f in task_row$fold_set)
    saveRDS(do.call(data.frame, c(list(fold = f), stats::setNames(as.list(rep(0, length(unlist(task_row$methods)))), paste0("elpd_", unlist(task_row$methods))))), file.path(d, sprintf("fold%04d.rds", f)))
  length(task_row$fold_set)
})

## Declines with the walltime condition after writing 2 of the folds it
## was given, then finishes on the requeue. Two properties make it a
## test of the requeue itself:
##
##   * it records the fold set of each try in `folds_try<n>_<rep>.rds`,
##     so a test can read what the master re-sent;
##   * it writes the rep-level IJ sidecar only when the try it ran held
##     every fold of the rep (a reduced copy of the `run_task()` rule).
##
## It also resumes the way `run_task()` does: a fold whose checkpoint is
## already on disk is skipped, not recomputed.
stub_decline_after2 <- shippable(function(task_row, pkg_dir, runtime) {
  d <- file.path(task_row$out_dir,
                 sprintf("%s_rep%03d_folds", task_row$cell, task_row$rep_id))
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
  marker <- file.path(task_row$out_dir,
                      sprintf("declined_%03d.marker", task_row$rep_id))
  try_n <- if (file.exists(marker)) 2L else 1L
  folds <- as.integer(task_row$fold_set)
  saveRDS(folds, file.path(task_row$out_dir,
                           sprintf("folds_try%d_%03d.rds", try_n,
                                   task_row$rep_id)))
  todo <- Filter(function(f)
    !file.exists(file.path(d, sprintf("fold%04d.rds", f))), folds)
  if (try_n == 1L) {
    for (f in todo[seq_len(min(2L, length(todo)))])
      saveRDS(do.call(data.frame, c(list(fold = f), stats::setNames(as.list(rep(0, length(unlist(task_row$methods)))), paste0("elpd_", unlist(task_row$methods))))), file.path(d, sprintf("fold%04d.rds", f)))
    file.create(marker)
    stop(structure(class = c("lb_walltime", "error", "condition"),
                   list(message = "lb_walltime: 900 s left, task needs 1800 s",
                        call = NULL)))
  }
  for (f in todo)
    saveRDS(do.call(data.frame, c(list(fold = f), stats::setNames(as.list(rep(0, length(unlist(task_row$methods)))), paste0("elpd_", unlist(task_row$methods))))), file.path(d, sprintf("fold%04d.rds", f)))
  if (identical(sort(folds), seq_len(as.integer(task_row$n_folds))))
    saveRDS(list(cell = task_row$cell, rep_id = as.integer(task_row$rep_id),
                 folds = sort(folds)),
            file.path(task_row$out_dir,
                      sprintf("%s_rep%03d_ij.rds", task_row$cell,
                              task_row$rep_id)))
  length(folds)
})

## Writes one missing fold per try and then declines with the walltime
## condition, until every fold is on disk. It is a reduced model of the
## IJ row:
## an `all_folds` task that needs several daemon
## lifetimes. The task declines several times by design, each time after
## real progress.
stub_one_fold_per_try <- shippable(function(task_row, pkg_dir, runtime) {
  d <- file.path(task_row$out_dir,
                 sprintf("%s_rep%03d_folds", task_row$cell, task_row$rep_id))
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
  folds <- as.integer(task_row$fold_set)
  todo <- Filter(function(f)
    !file.exists(file.path(d, sprintf("fold%04d.rds", f))), folds)
  if (length(todo))
    saveRDS(do.call(data.frame, c(list(fold = todo[[1L]]), stats::setNames(
              as.list(rep(0, length(unlist(task_row$methods)))),
              paste0("elpd_", unlist(task_row$methods))))),
            file.path(d, sprintf("fold%04d.rds", todo[[1L]])))
  if (length(todo) > 1L)
    stop(structure(class = c("lb_walltime", "error", "condition"),
                   list(message = "lb_walltime: 900 s left, task needs 1800 s",
                        call = NULL)))
  length(folds)
})

## A reduced copy of the `run_task()` contract for a failed fold: on its
## first try it writes every fold except fold 2 and then fails the task;
## on the next try it writes what it was given. It records the fold set
## of each try in `folds_try<n>_<rep>.rds`.
stub_fold2_fails_once <- shippable(function(task_row, pkg_dir, runtime) {
  d <- file.path(task_row$out_dir,
                 sprintf("%s_rep%03d_folds", task_row$cell, task_row$rep_id))
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
  marker <- file.path(task_row$out_dir,
                      sprintf("failed_%03d.marker", task_row$rep_id))
  try_n <- if (file.exists(marker)) 2L else 1L
  folds <- as.integer(task_row$fold_set)
  saveRDS(folds, file.path(task_row$out_dir,
                           sprintf("folds_try%d_%03d.rds", try_n,
                                   task_row$rep_id)))
  for (f in folds) {
    if (try_n == 1L && f == 2L) next
    saveRDS(do.call(data.frame, c(list(fold = f), stats::setNames(as.list(rep(0, length(unlist(task_row$methods)))), paste0("elpd_", unlist(task_row$methods))))), file.path(d, sprintf("fold%04d.rds", f)))
  }
  if (try_n == 1L) {
    file.create(marker)
    stop("run_task(sleep): rep 1: 1 of 4 fold(s) failed (2): fold 2 brute: stub")
  }
  length(folds)
})

## One task of `nf` folds on one rep, built by hand: the all_folds tests
## need a 4-fold rep, and every registry cell has more.
one_task_frame <- function(out_dir, methods, nf = 4L) {
  df <- data.frame(task_id = 1L, cell = "sleep", rep_id = 1L,
                   out_dir = out_dir, n_folds = as.integer(nf),
                   stringsAsFactors = FALSE)
  df$fold_set <- list(seq_len(as.integer(nf)))
  df$methods <- list(methods)
  df[c("task_id", "cell", "rep_id", "fold_set", "out_dir", "n_folds",
       "methods")]
}

## The two injection points of `run_task()` (`test-worker.R` documents
## them), reduced to what `run_task_on_daemon()` needs here: no CmdStan,
## no fit, three folds. Each test file has its own environment, so these
## are separate from `test-worker.R`'s.
stub_worker_adapter <- function(n_obs = 3L) {
  list(
    load_data = function(spec)
      list(data = data.frame(y = seq_len(n_obs), stringsAsFactors = FALSE)),
    fit_full = function(spec, rep_id, sampling, data = NULL)
      structure(list(fit = NULL, model = NULL, standata = list(N = n_obs),
                     draws = NULL, log_lik = NULL,
                     diag = list(init_kind = "pathfinder", n_divergent = 0L,
                                 n_max_treedepth = 0L, min_ebfmi = 1.1),
                     meta = list(cell = spec$id, rep_id = as.integer(rep_id),
                                 target = "full", S = 200L, seed = 1L)),
                class = "lb_bundle"),
    n_obs = function(spec, data) n_obs)
}

stub_worker_psis <- function() {
  function(ad, spec, full, fold, config, rep_id, sampling, memo)
    list(elpd_psis = -1 - as.integer(fold), mcse_psis = 0.1, k_psis = 0.3)
}

## Four tasks of 36 folds on one rep of `sleep`.
four_tasks <- function(d) {
  build_tasks("sleep", "brute", reps = 1, batch_size = 36, root = d,
              S = 400)
}

## Start a local daemon pool. The caller stops it with
## `on.exit(mirai::daemons(0))`, which keeps the teardown in the test
## that starts the pool and avoids a `withr` dependency.
local_pool <- function(n = 2L) {
  mirai::daemons(n)
  Sys.sleep(0.5)
}

## ── Task construction ─────────────────────────────────────────────────

test_that("a fast method gives one task per rep, with every fold", {
  d <- new_tempdir()
  tasks <- build_tasks("sleep", "psis", reps = 2, root = d, S = 400)
  expect_equal(nrow(tasks), 2L)
  expect_equal(names(tasks), c("task_id", "cell", "rep_id", "fold_set",
                               "out_dir", "n_folds", "methods"))
  expect_equal(tasks$n_folds, c(144L, 144L))
  expect_equal(tasks$fold_set[[1L]], 1:144)
  expect_equal(tasks$rep_id, 1:2)
  expect_equal(tasks$methods[[1L]], "psis")
  expect_equal(unique(tasks$out_dir), resume_dir_for(resolve_model("sleep"),
                                                     400, root = d))
})

test_that("a slow method is cut into ceiling(n_folds / 8) folds per task", {
  d <- new_tempdir()
  tasks <- build_tasks("sleep", "brute", reps = 2, root = d, S = 400)
  ## 144 folds / 18 per task = 8 tasks per rep.
  expect_equal(nrow(tasks), 16L)
  expect_equal(unique(lengths(tasks$fold_set)), 18L)
  expect_equal(sort(unlist(tasks$fold_set[tasks$rep_id == 1L])), 1:144)
  expect_equal(tasks$task_id, 1:16)
})

test_that("an explicit batch size and runtime$batch_size both win", {
  d <- new_tempdir()
  expect_equal(nrow(build_tasks("sleep", "brute", reps = 1,
                                batch_size = 36, root = d, S = 400)), 4L)
  expect_equal(nrow(build_tasks("sleep", "brute", reps = 1, root = d,
                                S = 400,
                                runtime = list(batch_size = 12))), 12L)
})

test_that("a method that needs all_folds forces one task per rep", {
  ## `cvbridge` with `config$ij_mcse = TRUE` is that method
  ## (`METHODS.md` §10.7). The switch is a runtime override, the
  ## same one the CLI uses, and the master reads it through the worker's
  ## own predicate: a split rep would make `run_task()` refuse the task.
  d <- new_tempdir()
  expect_equal(nrow(build_tasks("sleep", "cvbridge", reps = 1, root = d,
                                S = 400)), 8L)

  ij <- list(config = list(cvbridge = list(ij_mcse = TRUE)))
  tasks <- build_tasks("sleep", "cvbridge", reps = 3, root = d, S = 400,
                       runtime = ij)
  expect_equal(nrow(tasks), 3L)
  expect_equal(unique(lengths(tasks$fold_set)), 144L)
  ## Even an explicit batch size cannot split such a rep.
  expect_equal(nrow(build_tasks("sleep", "cvbridge", reps = 1, batch_size = 12,
                                root = d, S = 400, runtime = ij)), 1L)
  ## A method that declares `needs = "all_folds"` does the same.
  entry <- METHOD_REGISTRY[["cvbridge"]]
  entry$needs <- c(entry$needs, "all_folds")
  expect_true(.lb_needs_all_folds(entry))
})

test_that("an explicit batch size NEVER overrides all_folds", {
  ## The queue passes `--batch-size` on every slow row
  ## (`exec/run_queue.R::queue_plan_row()`), so the two rules meet on
  ## the same launch. all_folds has priority. A split rep would build the
  ## IJ cell total from a subset of the folds; the number looks plausible
  ## and shows no sign of the error. `run_task()` also refuses such a
  ## task.
  d <- new_tempdir()
  ij <- list(config = list(cvbridge = list(ij_mcse = TRUE)))
  tasks <- build_tasks("sleep", "cvbridge", reps = 2, batch_size = 5, root = d,
                       S = 400, runtime = ij)
  expect_equal(nrow(tasks), 2L)                    # one task per rep
  expect_equal(unique(lengths(tasks$fold_set)), 144L)
  expect_equal(tasks$fold_set[[1L]], 1:144)
  ## The same three inputs through the rule itself, and through the
  ## planning copy that `exec/run_sweep.R` uses for its banner.
  spec <- resolve_model("sleep")
  expect_equal(.lb_batch_size(spec, "cvbridge", 144L, 5L, ij), 144L)
  expect_equal(.lb_batch_size(spec, "cvbridge", 144L, 5L, list()), 5L)
  ## `runtime$batch_size` (the sweep-wide default) cannot split it either.
  expect_equal(nrow(build_tasks("sleep", "cvbridge", reps = 1, root = d,
                                S = 400,
                                runtime = utils::modifyList(
                                  ij, list(batch_size = 5L)))), 1L)
})

test_that("build_tasks resolves the method keywords per cell", {
  d <- new_tempdir()
  tasks <- build_tasks("sleep", "reference", reps = 1, root = d, S = 400)
  expect_true(all(tasks$methods[[1L]] %in% names(METHOD_REGISTRY)))
  ## "headline" is "every method this cell has", so the two cells differ.
  loo_ids <- build_tasks("sleep", "headline", reps = 1, root = d,
                         S = 400)$methods[[1L]]
  logo_ids <- build_tasks("sleep_group", "headline", reps = 1, root = d,
                          S = 400)$methods[[1L]]
  expect_true("psis" %in% loo_ids)
  expect_true("psis" %in% logo_ids)
  ## An explicitly named method the cell cannot run is an error, not a
  ## silent drop: resolve_methods() implements that asymmetry.
  expect_error(build_tasks("sleep_group", "psis_marg", reps = 1, root = d,
                           S = 400),
               "not valid on cell sleep_group")
  expect_error(build_tasks(character(0), "psis"), "`cells` is empty")
})

test_that("a cell whose method list resolves empty is skipped, not fatal", {
  d <- new_tempdir()
  local_mocked_bindings(resolve_methods = function(ids, spec = NULL)
    if (identical(spec$id, "sleep")) character(0) else "psis")
  expect_equal(nrow(build_tasks("sleep", "psis", reps = 1, root = d,
                                S = 400)), 0L)
})

test_that("reps is a count or an explicit vector of rep ids", {
  d <- new_tempdir()
  expect_equal(build_tasks("sleep", "psis", reps = 3, root = d, S = 400)$rep_id,
               1:3)
  expect_equal(build_tasks("sleep", "psis", reps = c(7L, 8L), root = d,
                           S = 400)$rep_id, 7:8)
  ## A single rep id goes through `rep_ids`; as `reps` it is a count.
  expect_equal(build_tasks("sleep", "psis", rep_ids = 63L, root = d,
                           S = 400)$rep_id, 63L)
  expect_equal(length(build_tasks("sleep", "psis", reps = 63L, root = d,
                                  S = 400)$rep_id), 63L)
})

test_that("a sweep of one rep with reps_from builds that rep only", {
  d <- new_tempdir()
  out <- capture.output(res <- run_sweep("sleep", "psis", reps = 1, reps_from = 63,
                                         allow_reduced_reps = TRUE, root = d,
                                         site = "local", dry_run = TRUE))
  expect_identical(res$status, "dry run")
  expect_identical(res$plan$rep_ids, 63L)
  ## The planned tasks and the built tasks agree (one rep, not 63).
  line <- grep("tasks to run:", out, value = TRUE)
  expect_length(line, 1L)
  n_built <- as.integer(sub(".*tasks to run: ([0-9]+) \\(planned ([0-9]+).*", "\\1", line))
  n_plan <- as.integer(sub(".*tasks to run: ([0-9]+) \\(planned ([0-9]+).*", "\\2", line))
  expect_identical(n_built, n_plan)
})

## ── Resume ────────────────────────────────────────────────────────────

test_that("the resume filter drops a task whose checkpoints exist", {
  d <- new_tempdir()
  spec <- resolve_model("sleep")
  out_dir <- resume_dir_for(spec, 400, root = d)
  for (f in 1:18) {
    p <- fold_ckpt_path(out_dir, spec, 1L, f)
    dir.create(dirname(p), recursive = TRUE, showWarnings = FALSE)
    saveRDS(data.frame(fold = f, elpd_brute = 0), p)
  }
  tasks <- build_tasks("sleep", "brute", reps = 2, root = d, S = 400)
  expect_equal(nrow(tasks), 15L)
  expect_false(1L %in% tasks$task_id)       # id is kept across a resume
  expect_equal(tasks$task_id[[1L]], 2L)
  ## One missing checkpoint is enough to keep the task.
  unlink(fold_ckpt_path(out_dir, spec, 1L, 9L))
  expect_equal(nrow(build_tasks("sleep", "brute", reps = 2, root = d,
                                S = 400)), 16L)
  ## resume = FALSE keeps everything.
  expect_equal(nrow(build_tasks("sleep", "brute", reps = 2, root = d,
                                S = 400, resume = FALSE)), 16L)
})

test_that("checkpoints of another method set do not count as done", {
  d <- new_tempdir()
  spec <- resolve_model("sleep")
  out_dir <- resume_dir_for(spec, 400, root = d)
  for (f in 1:18) {
    p <- fold_ckpt_path(out_dir, spec, 1L, f)
    dir.create(dirname(p), recursive = TRUE, showWarnings = FALSE)
    saveRDS(data.frame(fold = f, elpd_psis = 0), p)
  }
  ## The files exist, but they lack `elpd_brute`: the task stays.
  expect_equal(nrow(build_tasks("sleep", "brute", reps = 1, root = d, S = 400)), 8L)
  ## For the method set that wrote them, they count as done.
  task <- list(cell = "sleep", rep_id = 1L, fold_set = 1:18, out_dir = out_dir,
               n_folds = 144L, methods = "psis")
  expect_true(.lb_task_done(task))
  task$methods <- "brute"
  expect_false(.lb_task_done(task))
  ## The worker's whole-rep check applies the same rule.
  expect_false(task_done(out_dir, spec, 1L, 18L, columns = schema_for("brute")))
  expect_true(task_done(out_dir, spec, 1L, 18L, columns = schema_for("psis")))
})

test_that("an assembled per-rep file counts as done even without ckpts", {
  ## The master prunes the fold checkpoints after it assembles a rep, to
  ## keep the file count under the cluster file quota.
  ## A resume must then not recompute the rep.
  d <- new_tempdir()
  spec <- resolve_model("sleep")
  out_dir <- resume_dir_for(spec, 400, root = d)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  ## A finished per-rep file: the fold count and the sweep schema.
  cols <- schema_for("brute")
  pr <- as.data.frame(stats::setNames(rep(list(rep(0, 144L)), length(cols)), cols))
  pr$fold <- 1:144
  saveRDS(pr, per_rep_path(out_dir, spec, 1L))
  tasks <- build_tasks("sleep", "brute", reps = 2, root = d, S = 400)
  expect_equal(nrow(tasks), 8L)
  expect_equal(unique(tasks$rep_id), 2L)
})

test_that("a per-rep file with the wrong row count or schema is not a finished rep", {
  ## A short per-rep file, or one of another method set, is not this
  ## sweep's result: the master must requeue the rep, not report SWEEP OK.
  ## `.lb_per_rep_ok()` is the one test.
  d <- new_tempdir()
  spec <- resolve_model("sleep")
  out_dir <- resume_dir_for(spec, 400, root = d)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  cols <- schema_for("brute")
  mk <- function(n, cc) {
    x <- as.data.frame(stats::setNames(rep(list(rep(0, n)), length(cc)), cc))
    x$fold <- seq_len(n)
    x
  }
  task <- list(cell = "sleep", rep_id = 1L, fold_set = 1:144, out_dir = out_dir,
               n_folds = 144L, methods = "brute")
  p <- per_rep_path(out_dir, spec, 1L)
  saveRDS(mk(100L, cols), p)                       # short
  expect_false(.lb_task_done(task))
  expect_false(.lb_per_rep_ok(p, 144L, cols))
  saveRDS(mk(144L, setdiff(cols, "elpd_brute")), p)   # another method set
  expect_false(.lb_task_done(task))
  expect_false(.lb_per_rep_ok(p, 144L, cols))
  expect_false(.lb_per_rep_ok(p, NA, cols))        # unknown fold count
  expect_false(task_done(out_dir, spec, 1L, 144L, columns = cols))
  expect_true(task_done(out_dir, spec, 1L, 144L))  # without columns: row count only
  ## A truncGPD diagnostic column is not part of "done": a resume must
  ## not recompute a rep whose file lacks only such columns.
  diag <- grep("^(k|mcse|bias_jensen)_truncgpd_", cols, value = TRUE)
  expect_true(length(diag) > 0L)
  saveRDS(mk(144L, setdiff(cols, diag)), p)
  expect_true(.lb_per_rep_ok(p, 144L, cols))
  expect_true(.lb_task_done(task))
  saveRDS(mk(144L, cols), p)                       # finished
  expect_true(.lb_per_rep_ok(p, 144L, cols))
  expect_true(.lb_task_done(task))
  expect_false(.lb_per_rep_ok(file.path(out_dir, "absent.rds"), 144L, cols))
})

test_that("a requeue asks only for the folds that are still missing", {
  d <- new_tempdir()
  spec <- resolve_model("sleep")
  out_dir <- resume_dir_for(spec, 400, root = d)
  task <- list(cell = "sleep", rep_id = 1L, fold_set = 1:5, out_dir = out_dir,
               n_folds = 144L)
  expect_equal(.lb_pending_folds(task), 1:5)
  for (f in c(1L, 2L, 4L)) {
    p <- fold_ckpt_path(out_dir, spec, 1L, f)
    dir.create(dirname(p), recursive = TRUE, showWarnings = FALSE)
    saveRDS(data.frame(fold = f), p)
  }
  expect_equal(.lb_pending_folds(task), c(3L, 5L))
  expect_false(.lb_task_done(task))
})

test_that("a requeue re-sends every fold when the checkpoints are of another method set", {
  d <- new_tempdir()
  spec <- resolve_model("sleep")
  out_dir <- resume_dir_for(spec, 400, root = d)
  for (f in c(1L, 2L, 4L)) {
    p <- fold_ckpt_path(out_dir, spec, 1L, f)
    dir.create(dirname(p), recursive = TRUE, showWarnings = FALSE)
    saveRDS(data.frame(fold = f, elpd_psis = 0), p)
  }
  task <- list(cell = "sleep", rep_id = 1L, fold_set = 1:5, out_dir = out_dir,
               n_folds = 144L, methods = "psis")
  expect_equal(.lb_pending_folds(task), c(3L, 5L))
  ## The files lack `elpd_brute`: no fold counts as written.
  task$methods <- "brute"
  expect_equal(.lb_pending_folds(task), 1:5)
})

test_that(".lb_sw_task_columns reports an unknown method set once", {
  known <- .lb_sw_task_columns("psis")
  expect_true(known$ok)
  expect_identical(known$columns, schema_for("psis"))
  out1 <- capture.output(bad <- .lb_sw_task_columns("lb_once_method",
                                                    "sleep rep 1"))
  expect_false(bad$ok)
  expect_null(bad$columns)
  expect_true(any(grepl("lb_once_method", out1)))
  ## The same set again prints nothing: a sweep asks this per rep and
  ## per poll tick.
  out2 <- capture.output(bad2 <- .lb_sw_task_columns("lb_once_method"))
  expect_false(bad2$ok)
  expect_length(out2, 0L)
})

test_that("work of a method set that does not resolve is not done", {
  ## The schema of a task comes from the registry. When an id of the
  ## task is not registered in this process, the columns are unknown, so
  ## the row count alone must not make the work done: a per-rep file of
  ## another method set would count as this task's result.
  d <- new_tempdir()
  spec <- resolve_model("sleep")
  out_dir <- resume_dir_for(spec, 400, root = d)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  saveRDS(data.frame(fold = 1:3, elpd_psis = 0),
          per_rep_path(out_dir, spec, 1L))
  for (f in 1:3) {
    p <- fold_ckpt_path(out_dir, spec, 1L, f)
    dir.create(dirname(p), recursive = TRUE, showWarnings = FALSE)
    saveRDS(data.frame(fold = f, elpd_psis = 0), p)
  }
  task <- list(cell = "sleep", rep_id = 1L, fold_set = 1:3, out_dir = out_dir,
               n_folds = 3L, methods = "lb_absent_method")
  out <- capture.output(done <- .lb_task_done(task))
  expect_false(done)
  expect_true(any(grepl("lb_absent_method", out)),
              info = paste(out, collapse = "\n"))
  ## Every fold of the task is pending, so the worker recomputes them.
  expect_equal(.lb_pending_folds(task), 1:3)
  ## The same task with its real method set is done.
  task$methods <- "psis"
  expect_true(.lb_task_done(task))
})

## ── Controls file, manifest, SLURM helpers ────────────────────────────

test_that("master_controls_path is one file per launch", {
  expect_equal(master_controls_path("out", "sleep"),
               file.path("out", "master_controls_sleep.R"))
  expect_equal(master_controls_path("out"), file.path("out",
                                                      "master_controls.R"))
})

test_that("the controls file round-trips; each launch writes its own values", {
  d <- new_tempdir()
  st <- .lb_master_state(50L, NULL, list(time = "12:00:00", mem = "32G",
                                         cpus = 4L),
                         "testslurm", "lbtest")
  p <- master_controls_path(d, "lbtest")
  expect_true(.lb_write_initial_controls(p, st))
  ## A relaunch writes the launch values again: the command line has
  ## priority over a file kept from an earlier launch.
  expect_true(.lb_write_initial_controls(p, st))

  vals <- .lb_read_controls(p)
  expect_equal(vals$N_WORKERS, 50L)
  expect_equal(vals$SBATCH_TIME, "12:00:00")

  writeLines(sub("^N_WORKERS.*$", "N_WORKERS <- 7L", readLines(p)), p)
  rebuilt <- .lb_apply_control_vals(st, .lb_read_controls(p))
  expect_equal(st$N_WORKERS, 7L)
  expect_false(rebuilt)                              # no SBATCH_* change

  st$config <- cluster_config_for("testslurm", "lbtest", "12:00:00", "32G", 4L)
  writeLines(sub("^SBATCH_TIME.*$", "SBATCH_TIME <- \"02:00:00\"",
                 readLines(p)), p)
  expect_true(.lb_apply_control_vals(st, .lb_read_controls(p)))
  expect_equal(st$SBATCH_TIME, "02:00:00")
  expect_equal(st$SBATCH_TIME_MS, 7200000L)
  expect_true(grepl("--time=02:00:00", paste(unlist(st$config$args),
                                             collapse = " "), fixed = TRUE))
})

test_that("a relaunch with other values is not overridden by an old controls file", {
  ## A file kept from an earlier launch must not replace the command-line
  ## values on the first respawn check.
  d <- new_tempdir()
  p <- master_controls_path(d, "lbtest")
  old <- .lb_master_state(100L, NULL, list(time = "04:00:00", mem = "32G",
                                           cpus = 4L), "testslurm", "lbtest")
  invisible(capture.output(.lb_write_initial_controls(p, old)))
  new <- .lb_master_state(50L, NULL, list(time = "12:00:00", mem = "32G",
                                          cpus = 4L), "testslurm", "lbtest")
  out <- capture.output(.lb_write_initial_controls(p, new))
  expect_true(any(grepl("WARNING controls", out)))
  expect_true(any(grepl("N_WORKERS 100 -> 50", out)))
  vals <- .lb_read_controls(p)
  expect_equal(vals$N_WORKERS, 50L)
  expect_equal(vals$SBATCH_TIME, "12:00:00")
  ## The first respawn check then changes nothing.
  expect_false(.lb_apply_control_vals(new, vals))
  expect_equal(new$N_WORKERS, 50L)
  ## The same values again: no warning.
  out2 <- capture.output(.lb_write_initial_controls(p, new))
  expect_false(any(grepl("WARNING", out2)))
})

test_that("an unsupported or broken controls edit is ignored", {
  d <- new_tempdir()
  p <- file.path(d, "controls.R")
  writeLines(c("N_WORKERS <- 3L", "NOT_A_CONTROL <- 99L"), p)
  expect_equal(names(.lb_read_controls(p)), "N_WORKERS")
  writeLines("N_WORKERS <- ", p)
  expect_null(.lb_read_controls(p))
  expect_null(.lb_read_controls(file.path(d, "absent.R")))
})

test_that("a bad value in the controls file is rejected and the value in use kept", {
  ## The controls file is edited by hand while the sweep runs. A value
  ## that the master cannot use must not stop the master.
  st <- .lb_master_state(50L, NULL, list(time = "12:00:00", mem = "32G",
                                         cpus = 4L),
                         "testslurm", "lbtest")
  reject <- function(vals, key) {
    out <- capture.output(rebuilt <- .lb_apply_control_vals(st, vals))
    expect_false(rebuilt)
    expect_true(any(grepl(sprintf("CONTROL REJECTED: %s", key), out)),
                info = paste(out, collapse = "\n"))
  }
  reject(list(N_WORKERS = NA_integer_), "N_WORKERS")
  expect_equal(st$N_WORKERS, 50L)
  reject(list(N_WORKERS = 0L), "N_WORKERS")
  reject(list(N_WORKERS = -4L), "N_WORKERS")
  reject(list(N_WORKERS = c(2L, 3L)), "N_WORKERS")
  reject(list(N_WORKERS = 2.5), "N_WORKERS")
  reject(list(N_WORKERS = "many"), "N_WORKERS")
  expect_equal(st$N_WORKERS, 50L)
  ## A rejected value that stays in the file is logged one time. It is
  ## logged again after a usable value replaced it.
  out <- capture.output(.lb_apply_control_vals(st, list(N_WORKERS = "many")))
  expect_false(any(grepl("CONTROL REJECTED", out)))
  out <- capture.output(.lb_apply_control_vals(st, list(N_WORKERS = 50L)))
  reject(list(N_WORKERS = "many"), "N_WORKERS")
  ## A walltime that does not parse: the value in use and its
  ## milliseconds stay, and the cluster config is not rebuilt.
  reject(list(SBATCH_TIME = "abc"), "SBATCH_TIME")
  expect_equal(st$SBATCH_TIME, "12:00:00")
  expect_equal(st$SBATCH_TIME_MS, 43200000L)
  reject(list(SBATCH_TIME = NA_character_), "SBATCH_TIME")
  expect_equal(st$SBATCH_TIME, "12:00:00")
  reject(list(SBATCH_MEM = c("32G", "16G")), "SBATCH_MEM")
  expect_equal(st$SBATCH_MEM, "32G")
  reject(list(MARGIN_FACTOR = -1), "MARGIN_FACTOR")
  reject(list(MARGIN_FACTOR = NA_real_), "MARGIN_FACTOR")
  expect_equal(st$MARGIN_FACTOR, 1.3)
  ## A good value of the same edit still applies.
  out <- capture.output(.lb_apply_control_vals(
    st, list(N_WORKERS = NA_integer_, MAX_ATTEMPTS = 3L)))
  expect_equal(st$MAX_ATTEMPTS, 3L)
  expect_equal(st$N_WORKERS, 50L)
  ## REQUEUE_MAX_TRIES = 0 means no requeue inside the attempt, so zero
  ## is a value and not an error.
  out <- capture.output(.lb_apply_control_vals(st,
                                               list(REQUEUE_MAX_TRIES = 0L)))
  expect_equal(st$REQUEUE_MAX_TRIES, 0L)
  expect_false(any(grepl("CONTROL REJECTED", out)))
})

test_that("count_slurm_jobs is NA, not 0, when squeue is absent or fails", {
  ## A failed squeue read as 0 would launch a full deficit per tick and
  ## grow the pool far above its target.
  expect_true(is.na(count_slurm_jobs("lbtest", squeue_cmd = "lb-no-such-squeue")))
  d <- new_tempdir()
  bad <- file.path(d, "squeue_fail.sh")
  writeLines(c("#!/bin/sh", "exit 1"), bad); Sys.chmod(bad, "0755")
  expect_true(is.na(count_slurm_jobs("lbtest", squeue_cmd = bad)))
  empty <- file.path(d, "squeue_empty.sh")
  writeLines(c("#!/bin/sh", "exit 0"), empty); Sys.chmod(empty, "0755")
  expect_equal(count_slurm_jobs("lbtest", squeue_cmd = empty), 0L)
  three <- file.path(d, "squeue_three.sh")
  writeLines(c("#!/bin/sh", "printf '1\\n2\\n3\\n'"), three); Sys.chmod(three, "0755")
  expect_equal(count_slurm_jobs("lbtest", squeue_cmd = three), 3L)
  ## The stall counter ignores an NA tick and the respawn tick skips it.
  st <- .lb_master_state(10L, NULL, list(stall_cycles = 2L), "testslurm", "j")
  expect_false(.lb_stall_update(st, 0L, 5L, 2L))
  expect_false(.lb_stall_update(st, NA_integer_, 5L, 2L))
  expect_equal(st$stall_cycles, 1L)
  st$SQUEUE_CMD <- bad
  expect_true(is.na(.lb_respawn_tick(st, 5L, 2L)))
  expect_equal(st$squeue_failures, 1L)
  expect_equal(st$stall_cycles, 1L)
  ## An empty listing with exit 0 right after the master's own launch is not
  ## credible either: it can double the pool. Inside
  ## DAEMON_IDLETIME_MS of `last_launch_time` the tick is skipped; after
  ## it, the zero is real and the stall counter sees it.
  st$SQUEUE_CMD <- empty
  st$last_launch_time <- proc.time()[["elapsed"]]
  expect_true(is.na(.lb_respawn_tick(st, 5L, 2L)))
  expect_equal(st$squeue_failures, 2L)
  expect_equal(st$stall_cycles, 1L)
  st$last_launch_time <- proc.time()[["elapsed"]] - st$DAEMON_IDLETIME_MS / 1000 - 1
  st$STALL_CYCLES <- 99L
  expect_output(out <- .lb_respawn_tick(st, 5L, 2L), "launch_remote ERROR|respawn:")
  expect_equal(out, 0L)
  expect_equal(st$stall_cycles, 2L)
  expect_equal(scancel_excess_pending("lbtest", 5L,
                                      squeue_cmd = "lb-no-such-squeue",
                                      scancel_cmd = "lb-no-such-scancel"), 0L)
  expect_equal(scancel_excess_pending("lbtest", 0L), 0L)
})

test_that("scancel_excess_pending counts the ids that scancel accepted", {
  d <- new_tempdir()
  squeue <- file.path(d, "squeue_two.sh")
  writeLines(c("#!/bin/sh", "printf '11\\n12\\n'"), squeue)
  ok <- file.path(d, "scancel_ok.sh")
  writeLines(c("#!/bin/sh", "exit 0"), ok)
  bad <- file.path(d, "scancel_fail.sh")
  writeLines(c("#!/bin/sh", "exit 1"), bad)
  Sys.chmod(c(squeue, ok, bad), "0755")
  expect_equal(scancel_excess_pending("lbtest", 2L, squeue_cmd = squeue,
                                      scancel_cmd = ok), 2L)
  ## A scancel that fails cancelled nothing, so the count is 0 and the
  ## failure is logged.
  out <- capture.output(n <- scancel_excess_pending("lbtest", 2L,
                                                    squeue_cmd = squeue,
                                                    scancel_cmd = bad))
  expect_equal(n, 0L)
  expect_true(any(grepl("scancel", out)), info = paste(out, collapse = "\n"))
})

test_that("the launch gate opens on fold-level progress before any task finishes", {
  ## A task that runs longer than one daemon finishes no task in the first
  ## daemon lifetime. With jobs still queued, a check on finished tasks
  ## alone keeps the pool at its current size until every daemon
  ## retires. A walltime decline that wrote a fold is enough evidence
  ## that daemons work.
  d <- new_tempdir()
  three <- file.path(d, "squeue_three.sh")
  writeLines(c("#!/bin/sh", "printf '1\\n2\\n3\\n'"), three); Sys.chmod(three, "0755")
  st <- .lb_master_state(10L, NULL, list(), "testslurm", "j")
  st$SQUEUE_CMD <- three
  out <- utils::capture.output(n <- .lb_respawn_tick(st, 0L, 8L))
  expect_equal(n, 3L)
  expect_false(any(grepl("launching", out)))
  out <- utils::capture.output(n <- .lb_respawn_tick(st, 0L, 8L, n_progress = 1L))
  expect_equal(n, 3L)
  expect_true(any(grepl("deficit=+5", out, fixed = TRUE)))
})

test_that("compute_launch_args falls back to the walltime floor", {
  st <- .lb_master_state(10L, NULL, list(time = "04:00:00"), "testslurm", "j")
  expect_equal(compute_launch_args(st)$walltime, st$DAEMON_WALLTIME_MIN_MS)
  st$observed_task_walls_sec <- c(600, 660, 720, 900)
  a <- compute_launch_args(st)
  expect_lt(a$walltime, st$SBATCH_TIME_MS)
  expect_gte(a$walltime, st$DAEMON_WALLTIME_MIN_MS)
  expect_true(grepl("q95", a$explain, fixed = TRUE))
})

test_that("the stall detector fires after STALL_CYCLES empty launch cycles", {
  ## The stall signature: no SLURM job, tasks still dispatched, and the
  ## collected count frozen across daemon lifetimes.
  st <- .lb_master_state(10L, NULL, list(stall_cycles = 3L), "testslurm", "j")
  expect_equal(st$STALL_CYCLES, 3L)
  ## SLURM jobs running: never a stall, and the counter is not advanced.
  expect_false(.lb_stall_update(st, n_slurm = 5L, n_done = 0L, n_uncollected = 4L))
  expect_equal(st$stall_cycles, 0L)
  ## No task dispatched: not a stall either (the attempt is over).
  expect_false(.lb_stall_update(st, 0L, 400L, 0L))
  expect_equal(st$stall_cycles, 0L)
  ## Three empty cycles with n_done frozen at 398 -> reset.
  expect_false(.lb_stall_update(st, 0L, 398L, 2L))
  expect_false(.lb_stall_update(st, 0L, 398L, 2L))
  expect_equal(st$stall_cycles, 2L)
  expect_true(.lb_stall_update(st, 0L, 398L, 2L))
  ## The counter restarts after a reset.
  expect_equal(st$stall_cycles, 0L)
  expect_false(.lb_stall_update(st, 0L, 398L, 2L))
  expect_equal(st$stall_cycles, 1L)
  ## Progress between two empty cycles restarts the count. A working sweep
  ## whose daemons all reach the idle time between tasks is not a stall.
  expect_false(.lb_stall_update(st, 0L, 399L, 1L))
  expect_equal(st$stall_cycles, 1L)
  expect_false(.lb_stall_update(st, 0L, 399L, 1L))
  expect_false(.lb_stall_update(st, 0L, 400L, 0L))   # running = 0
  expect_equal(st$stall_cycles, 2L)                    # untouched
})

test_that("write_sweep_manifest records what the sweep resolved to", {
  d <- new_tempdir()
  p <- write_sweep_manifest(d, list(cells = c("sleep", "roaches"),
                                    methods = c("psis", "brute"),
                                    S = 4000L, reps = 100L, root = d,
                                    site = "testslurm", job_name = "sleep"),
                            git_sha = "deadbee")
  expect_true(file.exists(p))
  expect_equal(basename(p), "_sweep_manifest.json")
  m <- jsonlite::fromJSON(p)
  expect_equal(m$cells, c("sleep", "roaches"))
  expect_equal(m$methods, c("psis", "brute"))
  expect_equal(m$S, 4000L)
  expect_equal(m$reps, 100L)
  expect_equal(m$site, "testslurm")
  expect_equal(m$git_sha, "deadbee")
  expect_equal(m$posterior_version,
               as.character(utils::packageVersion("posterior")))
  ## without `dev_deps`, the manifest reads the checkouts of lb_config()
  expect_setequal(names(m$dev_deps), c("posterior", "iwmm"))
})

test_that("write_sweep_manifest records the dev-dependency commits", {
  d <- new_tempdir()
  p <- write_sweep_manifest(d, list(cells = "sleep", methods = "psis", S = 400L,
                                    reps = 1L, root = d, site = "local"),
                            git_sha = "deadbee",
                            dev_deps = c(posterior = "0123456789ab",
                                         bridgesampling = NA_character_,
                                         iwmm = "e53ea0f06081"))
  m <- jsonlite::fromJSON(p)
  expect_equal(m$dev_deps$iwmm, "e53ea0f06081")
  expect_equal(m$dev_deps$posterior, "0123456789ab")
  expect_true(is.null(m$dev_deps$bridgesampling) || is.na(m$dev_deps$bridgesampling))
})

## ── Dispatch ──────────────────────────────────────────────────────────

test_that("dispatch completes every task and counts what is on disk", {
  d <- new_tempdir()
  tasks <- four_tasks(d)
  expect_equal(nrow(tasks), 4L)
  local_pool(2L); on.exit(mirai::daemons(0), add = TRUE)
  res <- dispatch_with_respawn(tasks, worker_fn = stub_ok, n_workers = 2L,
                               cluster_cfg = NULL,
                               controls_file = master_controls_path(d, "t"),
                               runtime = list(poll_interval_sec = 0.2, assemble = FALSE))
  expect_equal(res$n_done, 4L)
  expect_equal(res$n_tasks, 4L)
  expect_equal(res$n_failed, 0L)
  expect_equal(res$n_attempts, 1L)
  ## The count is the checkpoints, not what mirai returned.
  spec <- resolve_model("sleep")
  expect_true(all(file.exists(
    vapply(1:144,
           function(f) fold_ckpt_path(tasks$out_dir[[1L]], spec, 1L, f),
           character(1)))))
  ## A second dispatch of the same list has nothing to do.
  res2 <- dispatch_with_respawn(tasks, worker_fn = stub_ok, n_workers = 2L,
                                runtime = list(poll_interval_sec = 0.2, assemble = FALSE))
  expect_equal(res2$n_done, 4L)
  expect_equal(res2$n_attempts, 0L)
})

test_that("a task that fails once is retried in the next outer attempt", {
  d <- new_tempdir()
  tasks <- four_tasks(d)
  local_pool(2L); on.exit(mirai::daemons(0), add = TRUE)
  res <- dispatch_with_respawn(
    tasks, worker_fn = stub_flaky, n_workers = 2L,
    runtime = list(poll_interval_sec = 0.2, assemble = FALSE, max_attempts = 2L,
                   requeue_max_tries = 1L))   # no in-attempt requeue
  expect_equal(res$n_attempts, 2L)
  expect_equal(res$n_done, 4L)
  expect_equal(res$n_requeued, 0L)
  expect_equal(res$n_failed, 0L)              # the last attempt's count
})

test_that("a task that fails once is requeued inside the attempt", {
  d <- new_tempdir()
  tasks <- four_tasks(d)
  local_pool(2L); on.exit(mirai::daemons(0), add = TRUE)
  res <- dispatch_with_respawn(tasks, worker_fn = stub_flaky, n_workers = 2L,
                               runtime = list(poll_interval_sec = 0.2, assemble = FALSE))
  expect_equal(res$n_attempts, 1L)
  expect_equal(res$n_requeued, 4L)
  expect_equal(res$n_done, 4L)
})

test_that("an lb_walltime decline is requeued, not counted as a failure", {
  d <- new_tempdir()
  tasks <- four_tasks(d)
  local_pool(2L); on.exit(mirai::daemons(0), add = TRUE)
  res <- dispatch_with_respawn(tasks, worker_fn = stub_walltime,
                               n_workers = 2L,
                               runtime = list(poll_interval_sec = 0.2, assemble = FALSE))
  expect_equal(res$n_retired, 4L)
  expect_equal(res$n_failed, 0L)
  expect_equal(res$n_requeued, 4L)
  expect_equal(res$n_done, 4L)
})

test_that("walltime declines with progress do not exhaust the requeue cap", {
  ## `verbagg_group ij` reps are declined several times by design (one
  ## task per rep, ~3 daemon lifetimes). If each decline counted, they
  ## would reach REQUEUE_MAX_TRIES = 2 and wait until the whole outer
  ## attempt ends. A decline that shrinks the pending set must not
  ## count. Here: 6 folds, one fold per try -> 5 declines, 1 success, all
  ## inside one attempt although the cap is 2.
  d <- new_tempdir()
  tasks <- one_task_frame(d, "psis", nf = 6L)
  local_pool(1L); on.exit(mirai::daemons(0), add = TRUE)
  res <- dispatch_with_respawn(tasks, worker_fn = stub_one_fold_per_try,
                               n_workers = 1L,
                               runtime = list(poll_interval_sec = 0.1,
                                              assemble = FALSE,
                                              requeue_max_tries = 2L))
  expect_equal(res$n_done, 1L)
  expect_equal(res$n_failed, 0L)
  expect_equal(res$n_attempts, 1L)
  expect_equal(res$n_retired, 5L)
  expect_equal(res$n_requeued, 5L)
})

test_that("a walltime decline WITHOUT progress still counts against the cap", {
  ## The guard against an endless loop: `stub_walltime` declines on its
  ## first try without writing a fold, so that decline is counted.
  d <- new_tempdir()
  tasks <- four_tasks(d)
  local_pool(2L); on.exit(mirai::daemons(0), add = TRUE)
  res <- dispatch_with_respawn(tasks, worker_fn = stub_walltime,
                               n_workers = 2L,
                               runtime = list(poll_interval_sec = 0.2,
                                              assemble = FALSE))
  expect_equal(res$n_retired, 4L)
  expect_equal(res$n_requeued, 4L)   # through the counted path, try 2/2
  expect_equal(res$n_done, 4L)
})

test_that("a requeued all_folds task keeps the FULL fold set", {
  ## A task that stops early leaves part of its folds on disk; here the
  ## all_folds rule also applies. The task declines after 2 of its 4 folds.
  ## Requeueing it with the 2 pending folds would make `run_task()`
  ## refuse it (it checks `fold_set` against the whole rep before the
  ## full fit), and the rep-level IJ sidecar would be built from a
  ## subset even if it did not. The worker's resume makes the full set
  ## fast: the 2 folds on disk are skipped and their IJ terms are read
  ## again from the checkpoints.
  d <- new_tempdir()
  spec <- resolve_model("sleep")
  out_dir <- resume_dir_for(spec, 400, root = d)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  tasks <- one_task_frame(out_dir, "cvbridge", nf = 4L)
  local_pool(1L); on.exit(mirai::daemons(0), add = TRUE)
  res <- dispatch_with_respawn(
    tasks, worker_fn = stub_decline_after2, n_workers = 1L,
    runtime = list(poll_interval_sec = 0.2, assemble = FALSE,
                   config = list(cvbridge = list(ij_mcse = TRUE))))
  expect_equal(res$n_retired, 1L)
  expect_equal(res$n_requeued, 1L)
  expect_equal(res$n_failed, 0L)
  expect_equal(res$n_done, 1L)
  ## What the master sent on each try. The second one must be the full set.
  expect_equal(readRDS(file.path(out_dir, "folds_try1_001.rds")), 1:4)
  expect_equal(readRDS(file.path(out_dir, "folds_try2_001.rds")), 1:4)
  ## The rep completed and the sidecar was written.
  expect_true(all(file.exists(vapply(1:4, function(f)
    fold_ckpt_path(out_dir, spec, 1L, f), character(1)))))
  ij <- file.path(out_dir, "sleep_rep001_ij.rds")
  expect_true(file.exists(ij))
  expect_equal(readRDS(ij)$folds, 1:4)
})

test_that("a requeued ordinary task still asks only for the missing folds", {
  ## The other half of the rule: without an all_folds method the requeue
  ## costs the folds that are missing, not the whole task. A task
  ## that stopped with 2 of 4 folds written re-runs 2.
  d <- new_tempdir()
  spec <- resolve_model("sleep")
  out_dir <- resume_dir_for(spec, 400, root = d)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  tasks <- one_task_frame(out_dir, "brute", nf = 4L)
  local_pool(1L); on.exit(mirai::daemons(0), add = TRUE)
  res <- dispatch_with_respawn(
    tasks, worker_fn = stub_decline_after2, n_workers = 1L,
    runtime = list(poll_interval_sec = 0.2, assemble = FALSE))
  expect_equal(res$n_requeued, 1L)
  expect_equal(res$n_done, 1L)
  expect_equal(readRDS(file.path(out_dir, "folds_try1_001.rds")), 1:4)
  expect_equal(readRDS(file.path(out_dir, "folds_try2_001.rds")), 3:4)
  ## No method of this task needs the rep-level total, so no sidecar.
  expect_false(file.exists(file.path(out_dir, "sleep_rep001_ij.rds")))
})

test_that("a task with one failed fold is requeued with that fold alone", {
  d <- new_tempdir()
  spec <- resolve_model("sleep")
  out_dir <- resume_dir_for(spec, 400, root = d)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  tasks <- one_task_frame(out_dir, "brute", nf = 4L)
  local_pool(1L); on.exit(mirai::daemons(0), add = TRUE)
  res <- dispatch_with_respawn(
    tasks, worker_fn = stub_fold2_fails_once, n_workers = 1L,
    runtime = list(poll_interval_sec = 0.2, assemble = FALSE))
  expect_equal(res$n_requeued, 1L)
  expect_equal(res$n_failed, 0L)
  expect_equal(res$n_done, 1L)
  expect_equal(readRDS(file.path(out_dir, "folds_try1_001.rds")), 1:4)
  expect_equal(readRDS(file.path(out_dir, "folds_try2_001.rds")), 2L)
})

test_that("a walltime decline is recognised through the erased class", {
  ## mirai delivers an error as a `miraiError` string; the class of the
  ## condition is lost, so the master matches one token in the message,
  ## and that token is the class name.
  expect_equal(.LB_WALLTIME_TOKEN, "lb_walltime")
  expect_true(.lb_is_walltime(structure("Error: lb_walltime: no time left",
                                        class = c("miraiError", "errorValue"))))
  ## The message that `R/worker.R` signals (test-worker.R asserts
  ## that this is its shape).
  expect_true(.lb_is_walltime(structure(paste(
    "Error: lb_walltime: WALLGUARD sleep rep 3: 900 s walltime left <",
    "1800 s needed (mean fold 1200 s x 1.25 + 300 s buffer; 2 fold(s)",
    "timed); 7 fold(s) left"),
    class = c("miraiError", "errorValue"))))
  expect_true(.lb_is_walltime(
    structure(class = c("lb_walltime", "error", "condition"),
              list(message = "no time left", call = NULL))))
  expect_false(.lb_is_walltime(structure("Error: boom",
                                         class = c("miraiError", "errorValue"))))
  ## "WALLGUARD" alone is not a token: it is text for a person who
  ## reads a daemon log, and a second spelling would be a second thing
  ## to keep consistent with R/worker.R.
  expect_false(.lb_is_walltime(structure("Error: WALLGUARD said no",
                                         class = c("miraiError", "errorValue"))))
})

test_that("dispatch leaves a pool it did not start, and handles no work", {
  d <- new_tempdir()
  tasks <- four_tasks(d)
  local_pool(2L); on.exit(mirai::daemons(0), add = TRUE)
  dispatch_with_respawn(tasks, worker_fn = stub_ok, n_workers = 2L,
                        runtime = list(poll_interval_sec = 0.2, assemble = FALSE))
  expect_gt(mirai::status()$connections, 0L)     # pool still running
  res <- dispatch_with_respawn(build_tasks("sleep", "psis", reps = 1,
                                           root = new_tempdir(), S = 400)[0, ],
                               worker_fn = stub_ok, n_workers = 2L)
  expect_equal(res$n_tasks, 0L)
  expect_equal(res$n_done, 0L)
})

test_that("a SLURM dispatch without a job name is refused", {
  ## A job name that does not match the preamble's makes every respawn
  ## tick see zero jobs and submit another pool. The duplicate pools
  ## then compete for the same tasks and the same queue slots.
  d <- new_tempdir()
  tasks <- four_tasks(d)
  expect_error(
    dispatch_with_respawn(tasks, worker_fn = stub_ok, n_workers = 2L,
                          cluster_cfg = list(command = "sbatch"),
                          runtime = list()),
    "runtime\\$job_name is required")
})

test_that("runtime$walltime is accepted as an alias of runtime$time", {
  st <- .lb_master_state(10L, NULL, list(walltime = "08:00:00"), "testslurm", "j")
  expect_equal(st$SBATCH_TIME, "08:00:00")
  expect_equal(st$SBATCH_TIME_MS, 28800000L)
  st2 <- .lb_master_state(10L, NULL, list(time = "01:00:00",
                                          walltime = "08:00:00"),
                          "testslurm", "j")
  expect_equal(st2$SBATCH_TIME, "01:00:00")
})

## ── Progressive assembly and pruning ──────────────────────────────────
##
## The dispatch tests above pass `assemble = FALSE` on purpose: their
## stubs write a one-column checkpoint, which no sweep schema accepts,
## and they assert on the checkpoints themselves. Everything below is
## about the assembly pass, so it uses `stub_schema`.

## The runtime the assembly stubs need: the column list (a daemon here
## has no package loaded) plus a fast poll.
assembly_runtime <- function(...) {
  c(list(poll_interval_sec = 0.2, schema_cols = schema_for("psis")), list(...))
}

## One schema-shaped fold checkpoint, written from the test process.
write_schema_ckpt <- function(out_dir, spec, rep_id, fold, cols = schema_for("psis")) {
  p <- fold_ckpt_path(out_dir, spec, rep_id, fold)
  dir.create(dirname(p), recursive = TRUE, showWarnings = FALSE)
  row <- data.frame(cell = spec$id, rep_id = as.integer(rep_id),
                    fold = as.integer(fold), S = 400L,
                    fit_full_n_divergent = 0L, fit_full_n_max_treedepth = 0L,
                    fit_full_min_ebfmi = 1.1,
                    fit_full_init_kind = "pathfinder",
                    fit_mix_init_kind = NA_character_,
                    stringsAsFactors = FALSE)
  for (cc in setdiff(cols, names(row))) row[[cc]] <- -1 - as.integer(fold)
  saveRDS(row[, cols, drop = FALSE], p)
  p
}

## A hand-built task frame: `build_tasks()` would give the cell's real
## 144 folds, and three of them is enough to test the assembly logic.
fake_task_frame <- function(out_dir, rep_ids = 1L, n_folds = 3L) {
  df <- data.frame(task_id = seq_along(rep_ids), cell = "sleep",
                   rep_id = as.integer(rep_ids), out_dir = out_dir,
                   n_folds = as.integer(n_folds), stringsAsFactors = FALSE)
  df$fold_set <- rep(list(seq_len(n_folds)), length(rep_ids))
  df$methods <- rep(list("psis"), length(rep_ids))
  df[c("task_id", "cell", "rep_id", "fold_set", "out_dir", "n_folds",
       "methods")]
}

test_that("the master assembles and prunes every rep it dispatched", {
  d <- new_tempdir()
  tasks <- build_tasks("sleep", "psis", reps = 3, root = d, S = 400)
  spec <- resolve_model("sleep")
  out_dir <- tasks$out_dir[[1L]]
  local_pool(2L); on.exit(mirai::daemons(0), add = TRUE)
  res <- dispatch_with_respawn(tasks, worker_fn = stub_schema, n_workers = 2L,
                               runtime = assembly_runtime())
  expect_equal(res$n_done, 3L)
  expect_equal(res$n_assembled, 3L)
  for (r in 1:3) {
    p <- per_rep_path(out_dir, spec, r)
    expect_true(file.exists(p))
    df <- readRDS(p)
    expect_equal(nrow(df), 144L)
    expect_equal(df$fold, 1:144)
    expect_identical(names(df), schema_for("psis"))
    ## 1 inode per rep instead of 144: the purpose of the assembly.
    expect_false(dir.exists(dirname(fold_ckpt_path(out_dir, spec, r, 1L))))
  }
  ## The per-rep file alone is "done", so a resumed launch neither
  ## recomputes the rep nor re-dispatches it.
  expect_true(task_done(out_dir, spec, 2L, 144L))
  expect_equal(nrow(build_tasks("sleep", "psis", reps = 3, root = d,
                                S = 400)), 0L)
})

test_that("a rep is assembled only when none of its tasks is still out", {
  ## The invariant that makes pruning from the poll loop safe: a task
  ## that is still running may be writing into the directory, and a
  ## requeued task whose checkpoints are gone would recompute the rep.
  d <- new_tempdir()
  spec <- resolve_model("sleep")
  tasks <- fake_task_frame(d, rep_ids = c(1L, 2L))
  for (r in 1:2) for (f in 1:3) write_schema_ckpt(d, spec, r, f)
  st <- .lb_master_state(2L, NULL, list(), "local", "lbasm")
  index <- .lb_assembly_index(tasks)
  expect_length(index, 2L)

  ## Rep 1 collected, rep 2 still running.
  expect_equal(.lb_assemble_ready(st, index, collected = c(TRUE, FALSE)), 1L)
  expect_true(file.exists(per_rep_path(d, spec, 1L)))
  expect_false(dir.exists(dirname(fold_ckpt_path(d, spec, 1L, 1L))))
  expect_false(file.exists(per_rep_path(d, spec, 2L)))
  expect_true(dir.exists(dirname(fold_ckpt_path(d, spec, 2L, 1L))))

  ## The next tick collects rep 2; rep 1 is not assembled twice.
  expect_equal(.lb_assemble_ready(st, index, collected = c(TRUE, TRUE)), 1L)
  expect_true(file.exists(per_rep_path(d, spec, 2L)))
  expect_equal(st$n_assembled, 2L)
  expect_equal(.lb_assemble_ready(st, index, collected = c(TRUE, TRUE)), 0L)
})

test_that("an incomplete rep is skipped and a failed assembly keeps the dir", {
  d <- new_tempdir()
  spec <- resolve_model("sleep")
  tasks <- fake_task_frame(d, rep_ids = 1L)
  index <- .lb_assembly_index(tasks)
  st <- .lb_master_state(2L, NULL, list(assemble_max_tries = 3L), "local", "j")

  ## Two of three folds: nothing to do yet, and nothing is removed.
  for (f in 1:2) write_schema_ckpt(d, spec, 1L, f)
  expect_equal(.lb_assemble_ready(st, index), 0L)
  expect_true(dir.exists(dirname(fold_ckpt_path(d, spec, 1L, 1L))))

  ## The third checkpoint is corrupt: the assembly raises, the per-rep
  ## file is not written, and the checkpoints stay. If they were removed
  ## here, the whole rep would be lost.
  saveRDS("not a data.frame", fold_ckpt_path(d, spec, 1L, 3L))
  expect_equal(.lb_assemble_ready(st, index), 0L)
  expect_false(file.exists(per_rep_path(d, spec, 1L)))
  expect_true(all(file.exists(vapply(1:3,
    function(f) fold_ckpt_path(d, spec, 1L, f), character(1)))))

  ## The assembly retries the rep and then skips it. A rep that fails
  ## on every tick must not print the same error on every tick for two weeks.
  expect_equal(.lb_assemble_ready(st, index), 0L)
  expect_equal(.lb_assemble_ready(st, index), 0L)
  expect_equal(get0(index[[1L]]$key, envir = st$assembled), "failed")

  ## Repair the checkpoint: a new state assembles it.
  write_schema_ckpt(d, spec, 1L, 3L)
  st2 <- .lb_master_state(2L, NULL, list(), "local", "j")
  expect_equal(.lb_assemble_ready(st2, index), 1L)
  expect_equal(nrow(readRDS(per_rep_path(d, spec, 1L))), 3L)
})

test_that("runtime$remove_ckpts = FALSE assembles without pruning", {
  d <- new_tempdir()
  spec <- resolve_model("sleep")
  tasks <- fake_task_frame(d, rep_ids = 1L)
  for (f in 1:3) write_schema_ckpt(d, spec, 1L, f)
  st <- .lb_master_state(2L, NULL, list(remove_ckpts = FALSE), "local", "j")
  expect_equal(.lb_assemble_ready(st, .lb_assembly_index(tasks)), 1L)
  expect_true(file.exists(per_rep_path(d, spec, 1L)))
  expect_true(dir.exists(dirname(fold_ckpt_path(d, spec, 1L, 1L))))

  ## `assemble = FALSE` does nothing.
  d2 <- new_tempdir()
  for (f in 1:3) write_schema_ckpt(d2, spec, 1L, f)
  st2 <- .lb_master_state(2L, NULL, list(assemble = FALSE), "local", "j")
  expect_equal(.lb_assemble_ready(st2, .lb_assembly_index(fake_task_frame(d2))),
               0L)
  expect_false(file.exists(per_rep_path(d2, spec, 1L)))
})

test_that("runtime$keep_draws makes the master assembly write the draws sidecar", {
  spec <- resolve_model("sleep")
  ## Checkpoints with the `"draws"` record of `.lb_fold_draws()`; fold
  ## `bare` has none.
  ckpts_with_draws <- function(d, bare = integer(0)) {
    for (f in 1:3) {
      write_schema_ckpt(d, spec, 1L, f)
      if (f %in% bare) next
      p <- fold_ckpt_path(d, spec, 1L, f)
      df <- readRDS(p)
      attr(df, "draws") <- list(fold = f, n_chains = 4L,
                                log_lik_full = rep(-f, 8L), brute = NULL)
      saveRDS(df, p)
    }
  }
  d <- new_tempdir()
  ckpts_with_draws(d)
  st <- .lb_master_state(2L, NULL, list(keep_draws = TRUE), "local", "j")
  quiet <- capture.output(
    expect_equal(.lb_assemble_ready(st, .lb_assembly_index(fake_task_frame(d, rep_ids = 1L))), 1L))
  side <- readRDS(draws_sidecar_path(d, spec, 1L))
  expect_equal(side$log_lik_full, matrix(rep(-(1:3), each = 8L), 8L, 3L))
  expect_false(dir.exists(dirname(fold_ckpt_path(d, spec, 1L, 1L))))

  ## A fold without draws: no sidecar, and the checkpoints stay.
  d2 <- new_tempdir()
  ckpts_with_draws(d2, bare = 2L)
  st2 <- .lb_master_state(2L, NULL, list(keep_draws = TRUE), "local", "j")
  quiet <- capture.output(
    .lb_assemble_ready(st2, .lb_assembly_index(fake_task_frame(d2, rep_ids = 1L))))
  expect_false(file.exists(draws_sidecar_path(d2, spec, 1L)))
  expect_true(dir.exists(dirname(fold_ckpt_path(d2, spec, 1L, 1L))))
})

test_that("a cell that the registry does not know is logged once", {
  d <- new_tempdir()
  spec <- resolve_model("sleep")
  tasks <- fake_task_frame(d, rep_ids = c(1L, 2L))
  tasks$cell <- "lb_absent_cell"
  for (r in 1:2) for (f in 1:3) write_schema_ckpt(d, spec, r, f)
  st <- .lb_master_state(2L, NULL, list(), "local", "j")
  index <- .lb_assembly_index(tasks)
  out <- capture.output(expect_equal(.lb_assemble_ready(st, index), 0L))
  ## One line for the cell, not one per rep.
  expect_length(grep("lb_absent_cell", out), 1L)
})

test_that("a launch with nothing left to dispatch still prunes", {
  ## The resume case: the previous master stopped after the last
  ## checkpoint was written and before the rep was assembled. Its
  ## checkpoints still use inodes.
  d <- new_tempdir()
  spec <- resolve_model("sleep")
  tasks <- fake_task_frame(d, rep_ids = 1L)
  for (f in 1:3) write_schema_ckpt(d, spec, 1L, f)
  res <- dispatch_with_respawn(tasks, worker_fn = stub_ok, n_workers = 1L,
                               runtime = assembly_runtime())
  expect_equal(res$n_done, 1L)
  expect_equal(res$n_assembled, 1L)
  expect_equal(res$n_attempts, 0L)
  expect_true(file.exists(per_rep_path(d, spec, 1L)))
  expect_false(dir.exists(dirname(fold_ckpt_path(d, spec, 1L, 1L))))
})

## ── One failing task must not block the sweep ─────────────────────────

test_that("a task that never succeeds does not block the other tasks", {
  ## A sweep runs two weeks without supervision. One cell that always
  ## raises (a corrupt data file, a Stan program that will not compile on
  ## this node) must lose its own reps and nothing else.
  d <- new_tempdir()
  tasks <- build_tasks("sleep", "psis", reps = 3, root = d, S = 400)
  spec <- resolve_model("sleep")
  out_dir <- tasks$out_dir[[1L]]
  local_pool(2L); on.exit(mirai::daemons(0), add = TRUE)
  res <- dispatch_with_respawn(
    tasks, worker_fn = stub_schema, n_workers = 2L,
    runtime = assembly_runtime(fail_reps = 1L, max_attempts = 2L,
                               requeue_max_tries = 1L))
  expect_equal(res$n_attempts, 2L)   # attempt 2 retried only rep 1
  expect_equal(res$n_failed, 1L)     # the last attempt's count
  expect_equal(res$n_done, 2L)
  expect_equal(res$n_assembled, 2L)
  expect_false(file.exists(per_rep_path(out_dir, spec, 1L)))
  for (r in 2:3) expect_true(file.exists(per_rep_path(out_dir, spec, r)))
})

## ── Heartbeat (`GLOSSARY.md` §2) ──────────────────────────────────────

test_that("the heartbeat names the master and carries the counts", {
  d <- new_tempdir()
  st <- .lb_master_state(4L, NULL, list(), "testslurm", "lbhb")
  st$OUT_DIRS <- d
  st$master_start_time <- proc.time()[["elapsed"]]
  expect_true(.lb_write_heartbeat(st, list(state = "dispatching", done = 7L,
                                           remaining = 3L)))
  kv <- readLines(file.path(d, "_master_heartbeat"))
  expect_true(any(grepl("^job_name=lbhb$", kv)))
  expect_true(any(grepl("^site=testslurm$", kv)))
  expect_true(any(grepl(sprintf("^pid=%d$", Sys.getpid()), kv)))
  expect_true(any(grepl("^epoch=[0-9]+$", kv)))
  expect_true(any(grepl("^time=[0-9]{4}-", kv)))
  expect_true(any(grepl("^state=dispatching$", kv)))
  expect_true(any(grepl("^done=7$", kv)))
  expect_true(any(grepl("^remaining=3$", kv)))
  ## The writer writes a temp file and renames it: a watcher never reads a
  ## half-written file, and nothing is left behind.
  expect_length(list.files(d, pattern = "^_master_heartbeat\\."), 0L)
  ## A directory that does not exist yet is skipped, not an error.
  st$OUT_DIRS <- c(d, file.path(d, "absent"))
  expect_true(.lb_write_heartbeat(st, list(state = "finished")))
  st$OUT_DIRS <- character(0)
  expect_false(.lb_write_heartbeat(st))
})

test_that("a heartbeat that cannot be written is logged once", {
  d <- new_tempdir()
  st <- .lb_master_state(4L, NULL, list(), "testslurm", "lbhb3")
  st$OUT_DIRS <- d
  st$master_start_time <- proc.time()[["elapsed"]]
  Sys.chmod(d, "0500")
  withr::defer(Sys.chmod(d, "0700"))
  skip_if(file.access(d, 2L) == 0L, "the directory stays writable")
  ## The write fails and the master continues; the directory keeps no
  ## temporary file.
  out1 <- capture.output(expect_true(.lb_write_heartbeat(st)))
  out2 <- capture.output(expect_true(.lb_write_heartbeat(st)))
  expect_true(any(grepl("heartbeat", out1)),
              info = paste(out1, collapse = "\n"))
  expect_length(grep("heartbeat", out2), 0L)
  expect_length(list.files(d, all.files = TRUE, no.. = TRUE), 0L)
})

test_that("the master writes the heartbeat from inside the poll loop", {
  d <- new_tempdir()
  tasks <- build_tasks("sleep", "psis", reps = 2, root = d, S = 400)
  out_dir <- tasks$out_dir[[1L]]
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  local_pool(1L); on.exit(mirai::daemons(0), add = TRUE)
  res <- dispatch_with_respawn(tasks, worker_fn = stub_heartbeat_probe,
                               n_workers = 1L,
                               runtime = list(poll_interval_sec = 0.2,
                                              assemble = FALSE))
  expect_equal(res$n_done, 2L)
  hb <- readLines(file.path(out_dir, "_master_heartbeat"))
  expect_true(any(grepl("^state=finished$", hb)))
  expect_true(any(grepl("^done=2$", hb)))
  expect_true(any(grepl("^remaining=0$", hb)))
  ## The copy that a task made: the file existed while that task ran, which
  ## only an in-loop write can produce.
  probe <- file.path(out_dir, "hb_rep002.txt")
  expect_true(file.exists(probe))
  expect_true(any(grepl("^state=dispatching$", readLines(probe))))
})

## ── Daemon self-retirement after a walltime decline ───────────────────

## A `scancel` stub: a script that appends its arguments to a file and
## exits 0. No test in this file may run the real `scancel`: the test
## machine can be a login node, and a real cancel would stop the user's
## own jobs.
stub_scancel <- function(dir) {
  path <- file.path(dir, "scancel_stub.sh")
  writeLines(c("#!/bin/sh", sprintf("echo \"$@\" >> %s",
                                    shQuote(file.path(dir, "scancel.log")))),
             path)
  Sys.chmod(path, "0755")
  path
}

test_that("the daemon cancels its own SLURM job after a walltime decline", {
  d <- new_tempdir()
  cmd <- stub_scancel(d)
  log <- file.path(d, "scancel.log")

  ## Enabled: the flag is set and a job id is present.
  jid <- .lb_retire_daemon(list(wallguard_selfcancel = TRUE,
                                slurm_job_id = "4242", scancel_cmd = cmd))
  expect_equal(jid, "4242")
  expect_true(file.exists(log))
  ## SIGTERM to the whole job, so the batch shell's EXIT trap runs
  ## (`--batch` alone sends SIGKILL to the batch step).
  expect_equal(trimws(readLines(log)), "--full --signal=TERM 4242")
})

test_that("self-cancel is inert without the flag or without a job id", {
  d <- new_tempdir()
  cmd <- stub_scancel(d)
  log <- file.path(d, "scancel.log")
  ## No flag: a machine outside SLURM or a master running its own local daemons.
  expect_equal(.lb_retire_daemon(list(wallguard_selfcancel = FALSE,
                                      slurm_job_id = "4242",
                                      scancel_cmd = cmd)), "")
  ## Flag but no job id: not a SLURM job.
  expect_equal(.lb_retire_daemon(list(wallguard_selfcancel = TRUE,
                                      slurm_job_id = "", scancel_cmd = cmd)),
               "")
  ## The default of the flag is the environment, and the preamble is the
  ## only thing that sets it, so a plain runtime is inert here.
  expect_equal(.lb_retire_daemon(list(slurm_job_id = "4242",
                                      scancel_cmd = cmd)), "")
  expect_false(file.exists(log))
  ## A scancel that does not exist is logged, not raised: the walltime
  ## condition must still reach the master.
  expect_equal(.lb_retire_daemon(list(wallguard_selfcancel = TRUE,
                                      slurm_job_id = "7",
                                      scancel_cmd = "lb-no-such-scancel")),
               "7")
})

test_that("run_task_on_daemon retires the daemon and re-signals lb_walltime", {
  ## The task must stay retryable: the master requeues a walltime
  ## decline (.lb_is_walltime) and counts it as retired, not failed.
  d <- new_tempdir()
  cmd <- stub_scancel(d)
  log <- file.path(d, "scancel.log")
  task <- list(task_id = 1L, cell = "sleep", rep_id = 1L, fold_set = 1:2,
               out_dir = d, n_folds = 144L, methods = "psis")
  runtime <- list(
    S = 200L, sampling = list(chains = 4L, iter_sampling = 50L),
    adapter = stub_worker_adapter(), estimators = list(psis = stub_worker_psis()),
    slurm_end_time = as.numeric(Sys.time()) - 10,   # no time left
    wallguard_selfcancel = TRUE, slurm_job_id = "99", scancel_cmd = cmd)

  cond <- tryCatch(utils::capture.output(
    run_task_on_daemon(task, pkg_dir = ".", runtime = runtime)),
    lb_walltime = function(e) e)
  expect_s3_class(cond, "lb_walltime")
  expect_true(.lb_is_walltime(cond))
  expect_match(conditionMessage(cond), "lb_walltime", fixed = TRUE)
  expect_equal(trimws(readLines(log)), "--full --signal=TERM 99")
  ## Nothing was persisted, so the master's done-mask is unchanged.
  expect_false(.lb_task_done(task))
})

test_that("the shipped function carries nothing from the master", {
  ## A closure over the master's session would either fail
  ## to serialize or make the daemon load a namespace it does not have.
  f <- .lb_shippable(.lb_task_wrapper)
  expect_identical(environment(f), globalenv())
  expect_identical(environment(.lb_shippable(run_task_on_daemon)), globalenv())
  expect_error(.lb_shippable("not a function"), "must be a function")
})

test_that("the shipped function carries no source references", {
  ## mirai_map() serializes the function once per task. A srcref holds
  ## its whole source file, so the master's memory would grow by about
  ## 1 MiB per task and function.
  src <- c("function(x, k = 1) {",
           "  g <- function(y) y + k",
           "  g(x)",
           "}",
           paste0("# ", strrep("x", 1e5)))
  f <- eval(parse(text = src, keep.source = TRUE))
  expect_false(is.null(attr(f, "srcref")))
  expect_gt(length(serialize(f, NULL)), 1e5)
  s <- .lb_shippable(f)
  expect_null(attr(s, "srcref"))
  expect_null(attr(body(s), "srcref"))
  expect_null(attr(body(s), "srcfile"))
  expect_null(attr(body(s), "wholeSrcref"))
  ## The inner `function` call: its 4th element is the srcref.
  expect_null(body(s)[[2]][[3]][[4]])
  expect_identical(formals(s), formals(f))
  expect_lt(length(serialize(s, NULL)), 1e4)
  expect_identical(s(1), 2)
  ## Under `load_all()` only: an installed package has no srcrefs.
  for (h in list(.lb_task_wrapper, run_task_on_daemon)) {
    sh <- .lb_shippable(h)
    expect_null(attr(sh, "srcref"))
    expect_lt(length(serialize(sh, NULL)), 5e4)
  }
})

# ── Task wall time of a finished task ──────────────────────────────────

test_that("run_task_on_daemon reports the task's wall on the worker", {
  testthat::local_mocked_bindings(run_task = function(...) {
    Sys.sleep(0.05)
    list(cell = "sleep")
  })
  task <- list(cell = "sleep", methods = "psis", rep_id = 1L, fold_set = 1L,
               out_dir = tempdir())
  res <- run_task_on_daemon(task, pkg_dir = ".",
                            runtime = list(S = 400L, slurm_job_id = ""))
  tw <- attr(res, "worker_task_wall_sec")
  expect_true(is.numeric(tw) && length(tw) == 1L && tw >= 0.04 && tw < 30)
  expect_identical(res$cell, "sleep")
})

test_that("the master keeps only usable worker task walls", {
  ms_12h <- 12 * 3600 * 1000
  with_wall <- function(v) structure(list(), worker_task_wall_sec = v)
  expect_identical(.lb_task_wall_obs(with_wall(125), ms_12h), 125)
  ## No attribute (a daemon that does not report it): no observation,
  ## no fallback.
  expect_identical(.lb_task_wall_obs(list(), ms_12h), numeric(0))
  expect_identical(.lb_task_wall_obs(with_wall(NA_real_), ms_12h), numeric(0))
  expect_identical(.lb_task_wall_obs(with_wall(0), ms_12h), numeric(0))
  ## Longer than the SLURM walltime: impossible for a finished task.
  expect_identical(.lb_task_wall_obs(with_wall(13 * 3600), ms_12h), numeric(0))
  ## The soft walltime then follows the observed wall times, not the sweep
  ## age.
  st <- new.env()
  st$SBATCH_TIME_MS <- ms_12h
  st$MARGIN_FACTOR <- 1.3
  st$DAEMON_WALLTIME_MIN_MS <- 30 * 60 * 1000
  st$TASK_WALL_SAMPLE <- 3L
  st$observed_task_walls_sec <- rep(3600, 5)
  la <- compute_launch_args(st)
  expect_equal(la$walltime, ms_12h - 1.3 * 3600 * 1000)
})

test_that("the requeue and FAILED lines carry one line of the task error", {
  ## A miraiError as mirai builds it: the string starts with the
  ## deparsed wrapper call; the bare message is an attribute.
  long_call <- paste0("worker_fn(task_row = list(", strrep("x = 1, ", 40), "))")
  err <- structure(paste0("Error in ", long_call, ": An error occured during compilation!"),
                   message = "An error occured during compilation!",
                   class = c("miraiError", "errorValue", "try-error"))
  expect_identical(.lb_task_err_text(err),
                   "Error: An error occured during compilation!")
  expect_identical(nchar(.lb_task_err_text(err, n = 10L)), 10L)
  ## Without the attribute: the whole string, on one line.
  err0 <- structure("Error in compile():\n  boom",
                    class = c("miraiError", "errorValue", "try-error"))
  expect_identical(.lb_task_err_text(err0), "Error in compile(): boom")
  ## An integer code: the daemon stopped (19 = connection reset).
  expect_identical(.lb_task_err_text(structure(19L, class = "errorValue")),
                   "errorValue 19")
  ## A normal return value whose files are missing.
  expect_identical(.lb_task_err_text(list(cell = "sleep")),
                   "returned without its output files")
})

test_that("the respawn tick launches daemons that keep their output", {
  ## mirai's default `output = FALSE` discards the daemon's stdout and
  ## stderr, and with them the cause of a task error.
  d <- new_tempdir()
  empty <- file.path(d, "squeue_empty.sh")
  writeLines(c("#!/bin/sh", "exit 0"), empty); Sys.chmod(empty, "0755")
  seen <- NULL
  testthat::local_mocked_bindings(
    launch_remote = function(...) { seen <<- list(...); invisible(NULL) },
    .package = "mirai")
  st <- .lb_master_state(10L, NULL, list(), "testslurm", "j")
  st$SQUEUE_CMD <- empty
  st$STALL_CYCLES <- 99L
  invisible(capture.output(.lb_respawn_tick(st, 0L, 5L)))
  expect_false(is.null(seen))
  expect_true(isTRUE(seen$output))
})

test_that("the first pool start and the stall reset keep the daemon output", {
  ## The first start and the reset use mirai::daemons(remote = ...), not
  ## launch_remote(); output = TRUE on launch_remote() alone leaves the
  ## logs of the first pool empty.
  calls <- list()
  testthat::local_mocked_bindings(
    daemons = function(...) {
      calls[[length(calls) + 1L]] <<- list(...)
      invisible(0L)
    },
    host_url = function(...) "tcp://10.0.0.1:5555",
    .package = "mirai")
  st <- .lb_master_state(4L, NULL, list(), "testslurm", "j")
  .lb_start_slurm_pool(st, 3L)
  expect_equal(calls[[1L]]$n, 3L)
  expect_true(isTRUE(calls[[1L]]$output))
  invisible(capture.output(.lb_reset_pool(st, 2L)))
  pool <- Filter(function(a) identical(a$n, 2L), calls)
  expect_length(pool, 1L)
  expect_true(isTRUE(pool[[1L]]$output))
  ## Local daemons (--site local, one SLURM allocation): their output
  ## goes to the master's stdout.
  calls <- list()
  .lb_start_local_pool(4L)
  expect_identical(calls[[1L]][[1L]], 4L)
  expect_true(isTRUE(calls[[1L]]$output))
  expect_null(calls[[1L]]$remote)
})

## Returns normally on its first try, but its files appear on disk only
## about 1 s later: the folds go to a temporary directory that a
## background shell renames. That is what the master sees on an NFS
## /home whose directory cache is stale.
stub_late_files <- shippable(function(task_row, pkg_dir, runtime) {
  d <- file.path(task_row$out_dir,
                 sprintf("%s_rep%03d_folds", task_row$cell, task_row$rep_id))
  marker <- file.path(task_row$out_dir,
                      sprintf("late_%03d.marker", task_row$rep_id))
  if (file.exists(marker)) stop("the master ran this task twice")
  dir.create(task_row$out_dir, recursive = TRUE, showWarnings = FALSE)
  file.create(marker)
  tmp <- paste0(d, ".tmp")
  dir.create(tmp, recursive = TRUE, showWarnings = FALSE)
  for (f in task_row$fold_set)
    saveRDS(do.call(data.frame, c(list(fold = f), stats::setNames(as.list(rep(0, length(unlist(task_row$methods)))), paste0("elpd_", unlist(task_row$methods))))), file.path(tmp, sprintf("fold%04d.rds", f)))
  system2("sh", c("-c", shQuote(sprintf("sleep 1; mv '%s' '%s'", tmp, d))),
          wait = FALSE)
  length(task_row$fold_set)
})

## Returns normally without writing on its first try, then computes.
stub_no_files_once <- shippable(function(task_row, pkg_dir, runtime) {
  marker <- file.path(task_row$out_dir,
                      sprintf("nofiles_%03d.marker", task_row$rep_id))
  dir.create(task_row$out_dir, recursive = TRUE, showWarnings = FALSE)
  if (!file.exists(marker)) {
    file.create(marker)
    return(0L)
  }
  d <- file.path(task_row$out_dir,
                 sprintf("%s_rep%03d_folds", task_row$cell, task_row$rep_id))
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
  for (f in task_row$fold_set)
    saveRDS(do.call(data.frame, c(list(fold = f), stats::setNames(as.list(rep(0, length(unlist(task_row$methods)))), paste0("elpd_", unlist(task_row$methods))))), file.path(d, sprintf("fold%04d.rds", f)))
  length(task_row$fold_set)
})

test_that("a task whose files appear late is collected, not run twice", {
  d <- new_tempdir()
  tasks <- one_task_frame(d, "psis", nf = 4L)
  local_pool(1L); on.exit(mirai::daemons(0), add = TRUE)
  out <- capture.output(res <- dispatch_with_respawn(
    tasks, worker_fn = stub_late_files, n_workers = 1L,
    runtime = list(poll_interval_sec = 0.2, assemble = FALSE,
                   output_grace_sec = 20)))
  expect_equal(res$n_done, 1L)
  expect_equal(res$n_requeued, 0L)
  expect_equal(res$n_failed, 0L)
  expect_true(any(grepl("its files are not visible yet", out, fixed = TRUE)))
  expect_true(any(grepl("files visible after", out, fixed = TRUE)))
})

test_that("a task without files after the grace period is requeued", {
  d <- new_tempdir()
  tasks <- one_task_frame(d, "psis", nf = 4L)
  local_pool(1L); on.exit(mirai::daemons(0), add = TRUE)
  out <- capture.output(res <- dispatch_with_respawn(
    tasks, worker_fn = stub_no_files_once, n_workers = 1L,
    runtime = list(poll_interval_sec = 0.2, assemble = FALSE,
                   output_grace_sec = 0.5)))
  expect_equal(res$n_done, 1L)
  expect_equal(res$n_requeued, 1L)
  expect_equal(res$n_failed, 0L)
  expect_true(any(grepl("returned without its output files", out, fixed = TRUE)))
})
