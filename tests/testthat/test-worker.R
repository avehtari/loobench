## test-worker.R --- `run_task()`, `assemble_per_rep()`, `task_done()`
## and the walltime guard.
##
## Everything here runs on a stub adapter and stub estimators: no
## CmdStan, no fit, no fixture. `runtime$adapter` and
## `runtime$estimators` are the two test-only injection points
## documented on `run_task()`; `runtime$config` is the production
## override the sweep uses to turn `cvbridge$ij_mcse` on.
##
## The cell is the real `sleep` entry (brms / loo), so the fold count,
## the paths and the schema come from the registry, not from the test.

# ── Helpers ────────────────────────────────────────────────────────────

SPEC <- resolve_model("sleep")
SAMP <- list(chains = 4L, iter_sampling = 50L)   # S = 200

## `run_task()` logs one line per fold and one schema line per fold.
## Suppress them; the tests assert on the value.
quiet_run <- function(expr) {
  out <- NULL
  utils::capture.output(out <- expr)
  out
}

new_state <- function() {
  st <- new.env(parent = emptyenv())
  st$fits <- 0L
  st$loads <- 0L
  st$calls <- integer(0)
  st
}

## The adapter members that `run_task()` calls: `load_data()` and
## `fit_full()`. `n_obs()` is there because `n_folds()` may reach it.
stub_adapter <- function(state = NULL, n_obs = 3L, init_kind = "pathfinder") {
  list(
    load_data = function(spec) {
      if (!is.null(state)) state$loads <- state$loads + 1L
      list(data = data.frame(y = seq_len(n_obs), stringsAsFactors = FALSE))
    },
    fit_full = function(spec, rep_id, sampling, data = NULL) {
      if (!is.null(state)) state$fits <- state$fits + 1L
      structure(list(fit = NULL, model = NULL, standata = list(N = n_obs),
                     draws = NULL, log_lik = NULL,
                     diag = list(init_kind = init_kind, n_divergent = 0L,
                                 n_max_treedepth = 2L, min_ebfmi = 1.1),
                     meta = list(cell = spec$id, rep_id = as.integer(rep_id),
                                 target = "full", S = 200L, seed = 1L)),
                class = "lb_bundle")
    },
    n_obs = function(spec, data) n_obs)
}

stub_psis <- function(state = NULL, fail_on = integer(0)) {
  function(ad, spec, full, fold, config, rep_id, sampling, memo) {
    fold <- as.integer(fold)
    if (!is.null(state)) state$calls <- c(state$calls, fold)
    if (fold %in% fail_on)
      stop(sprintf("stub failure on fold %d", fold))
    ## `mcse_psis_ij` is the per-rep cell-total IJ MCSE: the same number
    ## on every fold row of the rep (`METHODS.md` §10.7).
    list(elpd_psis = -1 - fold, mcse_psis = 0.1, mcse_psis_loopkg = 0.11,
         k_psis = 0.3, mcse_psis_ij = 0.45, bias_jensen_truncgpd_psis = 0.01)
  }
}

stub_psis_mm <- function() {
  function(ad, spec, full, fold, config, rep_id, sampling, memo)
    list(elpd_psis_mm = -1 - as.integer(fold), mcse_psis_mm = 0.1,
         mcse_psis_mm_loopkg = 0.11,
         k_psis_mm = 0.2, k_w_psis_mm = 0.1, k_F_psis_mm = 0.1,
         bias_jensen_truncgpd_psis_mm = NA_real_,
         bias_jensen_truncgpd_psis_mm_wlik = NA_real_,
         mm_psis_mm_applied = FALSE)
}

## The `.lb_ij_fold_terms()` shape (`R/est_bridge.R`): the shared-side
## influence vector kept whole, plus the refit-side sum of squares.
ij_terms_for <- function(tag) {
  set.seed(100L + as.integer(tag))
  list(L2 = stats::rnorm(200), l1ss = 0.5 * as.integer(tag))
}

## The composite takes one component per fold and records the choice in
## `rescued`, as `est_cvbridge()` does. Here the odd folds take the
## rescue.
stub_cvbridge <- function(state = NULL) {
  function(ad, spec, full, fold, config, rep_id, sampling, memo) {
    fold <- as.integer(fold)
    if (!is.null(state)) state$calls <- c(state$calls, fold)
    out <- list(elpd_cvbridge = -1 - fold, mcse_cvbridge = 0.2,
                mcse_cvbridge_lognormal = 0.19, gap_cvbridge = 3,
                dcheck_ratio_cvbridge = 1, mcse_cvbridge_ijfold = 0.2)
    if (isTRUE(config$ij_mcse)) {
      rescued <- fold %% 2L == 1L
      sel <- ij_terms_for(if (rescued) fold + 10L else fold)
      sel$rescued <- rescued
      attr(out, "ij_terms") <- list(cvbridge = ij_terms_for(fold),
                                    cvbridge_mmall = ij_terms_for(fold + 10L),
                                    cvbridge_mm = sel)
    }
    out
  }
}

psis_runtime <- function(state = NULL, fail_on = integer(0), ...) {
  c(list(adapter = stub_adapter(state),
         estimators = list(psis = stub_psis(state, fail_on))), list(...))
}

# ── 1. One checkpoint per fold, exact schema ───────────────────────────

test_that("run_task writes one checkpoint per fold with the exact schema", {
  d <- new_tempdir()
  st <- new_state()
  res <- quiet_run(run_task(SPEC, "psis", rep_id = 1L, fold_set = 1:2,
                            out_dir = d, sampling = SAMP,
                            runtime = psis_runtime(st)))

  expect_equal(res$cell, "sleep")
  expect_equal(res$folds_done, 1:2)
  expect_length(res$folds_skipped, 0L)
  expect_length(res$errors, 0L)
  expect_equal(st$fits, 1L)          # one full fit per task, not per fold
  expect_equal(st$calls, 1:2)

  p1 <- fold_ckpt_path(d, SPEC, 1L, 1L)
  p2 <- fold_ckpt_path(d, SPEC, 1L, 2L)
  expect_true(file.exists(p1))
  expect_true(file.exists(p2))

  df <- readRDS(p1)
  expect_s3_class(df, "data.frame")
  expect_equal(nrow(df), 1L)
  expect_identical(names(df), schema_for("psis"))
  expect_identical(df$cell, "sleep")
  expect_identical(df$rep_id, 1L)
  expect_identical(df$fold, 1L)
  expect_identical(df$S, 200L)
  expect_identical(df$fit_full_init_kind, "pathfinder")
  expect_identical(df$fit_full_n_divergent, 0L)
  expect_true(is.na(df$fit_mix_init_kind))
  expect_equal(df$elpd_psis, -2)
  expect_equal(readRDS(p2)$elpd_psis, -3)
})

test_that("run_task purges each fold's memo entries once the fold is on disk", {
  d <- new_tempdir()
  st <- new_state()
  ## The stub fills the memo the way the real estimators do: one
  ## cell-level entry and three fold-qualified ones per fold.
  est <- function(ad, spec, full, fold, config, rep_id, sampling, memo) {
    fold <- as.integer(fold)
    st$memo <- memo
    memo_get(memo, "log_lik", function() "cell")
    memo_get(memo, sprintf("fold_refit_%d", fold), function() fold)
    memo_get(memo, sprintf("bridge_fold%d_ij0", fold), function() fold)
    memo_get(memo, sprintf("psis_mm_fold%d_k0.700000_i30_s1_c1", fold),
             function() fold)
    list(elpd_psis = -1 - fold, mcse_psis = 0.1, k_psis = 0.3)
  }
  res <- quiet_run(run_task(SPEC, "psis", rep_id = 1L, fold_set = 1:3,
                            out_dir = d, sampling = SAMP,
                            runtime = list(adapter = stub_adapter(st),
                                           estimators = list(psis = est))))
  expect_equal(res$folds_done, 1:3)
  expect_setequal(ls(st$memo), c("data", "log_lik"))
})

test_that("run_task resolves keywords and composites defensively", {
  d <- new_tempdir()
  mmall <- function(ad, spec, full, fold, config, rep_id, sampling, memo)
    list(elpd_cvbridge_mmall = -1.5, mcse_cvbridge_mmall = 0.1,
         mcse_cvbridge_mmall_lognormal = 0.099,
         gap_cvbridge_mmall = 2, dcheck_ratio_cvbridge_mmall = 1,
         mcse_cvbridge_mmall_ijfold = 0.1,
         mm_cvbridge_mmall_applied = FALSE)
  res <- quiet_run(run_task(SPEC, "cvbridge_mm", rep_id = 2L, fold_set = 1L,
                            out_dir = d, sampling = SAMP,
                            runtime = list(
                              adapter = stub_adapter(),
                              estimators = list(cvbridge = stub_cvbridge(),
                                                cvbridge_mmall = mmall))))
  expect_equal(res$folds_done, 1L)
  df <- readRDS(fold_ckpt_path(d, SPEC, 2L, 1L))
  expect_identical(names(df), schema_for(c("cvbridge", "cvbridge_mmall")))
  expect_false("elpd_cvbridge_mm" %in% names(df))   # composed at assembly
})

# ── 2. Resume ──────────────────────────────────────────────────────────

test_that("run_task skips a fold whose checkpoint passes the schema", {
  d <- new_tempdir()
  quiet_run(run_task(SPEC, "psis", 1L, 1:2, d, SAMP,
                     runtime = psis_runtime(new_state())))

  st2 <- new_state()
  res <- quiet_run(run_task(SPEC, "psis", 1L, 1:2, d, SAMP,
                            runtime = psis_runtime(st2)))
  expect_length(st2$calls, 0L)               # no estimator ran again
  expect_equal(res$folds_skipped, 1:2)
  expect_length(res$folds_done, 0L)
})

test_that("run_task recomputes a checkpoint that fails the schema", {
  d <- new_tempdir()
  quiet_run(run_task(SPEC, "psis", 1L, 1:2, d, SAMP,
                     runtime = psis_runtime(new_state())))
  p2 <- fold_ckpt_path(d, SPEC, 1L, 2L)
  broken <- readRDS(p2)
  broken$k_psis <- NULL
  saveRDS(broken, p2)

  st <- new_state()
  res <- quiet_run(run_task(SPEC, "psis", 1L, 1:2, d, SAMP,
                            runtime = psis_runtime(st)))
  expect_equal(st$calls, 2L)
  expect_equal(res$folds_done, 2L)
  expect_equal(res$folds_skipped, 1L)
  expect_identical(names(readRDS(p2)), schema_for("psis"))
})

# ── 3. An estimator error persists nothing for that fold ───────────────

test_that("an estimator error leaves no checkpoint and fails the task", {
  d <- new_tempdir()
  st <- new_state()
  expect_error(
    quiet_run(run_task(SPEC, "psis", 1L, 1:2, d, SAMP,
                       runtime = psis_runtime(st, fail_on = 2L))),
    "stub failure on fold 2")
  expect_true(file.exists(fold_ckpt_path(d, SPEC, 1L, 1L)))
  expect_false(file.exists(fold_ckpt_path(d, SPEC, 1L, 2L)))
})

test_that("the task failure carries the per-method error records", {
  d <- new_tempdir()
  cond <- tryCatch(
    quiet_run(run_task(SPEC, "psis", 1L, 1L, d, SAMP,
                       runtime = psis_runtime(new_state(), fail_on = 1L))),
    lb_task_error = function(e) e)
  expect_s3_class(cond, "lb_task_error")
  expect_equal(cond$fold, 1L)
  expect_equal(cond$errors[[1L]]$method, "psis")
  expect_match(cond$errors[[1L]]$message, "stub failure")
})

## Four folds, so that a failed fold has folds after it.
psis4_runtime <- function(state, fail_on = integer(0)) {
  list(adapter = stub_adapter(state, n_obs = 4L),
       estimators = list(psis = stub_psis(state, fail_on)))
}

test_that("a failed fold does not stop the folds after it", {
  d <- new_tempdir()
  st <- new_state()
  cond <- tryCatch(
    quiet_run(run_task(SPEC, "psis", 1L, 1:4, d, SAMP,
                       runtime = psis4_runtime(st, fail_on = 2L))),
    lb_task_error = function(e) e)
  expect_s3_class(cond, "lb_task_error")
  expect_equal(st$calls, 1:4)            # folds 3 and 4 still ran
  expect_equal(st$fits, 1L)
  ckpt <- vapply(1:4, function(f) file.exists(fold_ckpt_path(d, SPEC, 1L, f)),
                 logical(1))
  expect_identical(ckpt, c(TRUE, FALSE, TRUE, TRUE))
  expect_equal(cond$fold, 2L)            # the first failed fold
  expect_equal(cond$folds_failed, 2L)
  expect_equal(cond$folds_done, c(1L, 3L, 4L))
  expect_length(cond$folds_skipped, 0L)
  expect_length(cond$errors, 1L)
  expect_match(conditionMessage(cond), "1 of 4 fold(s) failed (2)", fixed = TRUE)
  expect_match(conditionMessage(cond), "fold 2 psis: stub failure on fold 2",
               fixed = TRUE)
})

test_that("the resumed task computes only the failed fold", {
  d <- new_tempdir()
  try(quiet_run(run_task(SPEC, "psis", 1L, 1:4, d, SAMP,
                         runtime = psis4_runtime(new_state(), fail_on = 2L))),
      silent = TRUE)
  st <- new_state()
  res <- quiet_run(run_task(SPEC, "psis", 1L, 1:4, d, SAMP,
                            runtime = psis4_runtime(st)))
  expect_equal(st$calls, 2L)
  expect_equal(res$folds_done, 2L)
  expect_equal(res$folds_skipped, c(1L, 3L, 4L))
  expect_true(file.exists(fold_ckpt_path(d, SPEC, 1L, 2L)))
})

test_that("the task error lists every failed fold and shortens the messages", {
  d <- new_tempdir()
  cond <- tryCatch(
    quiet_run(run_task(SPEC, "psis", 1L, 1:4, d, SAMP,
                       runtime = psis4_runtime(new_state(), fail_on = c(1L, 3L)))),
    lb_task_error = function(e) e)
  expect_equal(cond$fold, 1L)
  expect_equal(cond$folds_failed, c(1L, 3L))
  expect_equal(cond$folds_done, c(2L, 4L))
  expect_match(conditionMessage(cond), "2 of 4 fold(s) failed (1, 3)", fixed = TRUE)
  errs <- list(list(fold = 1L, method = "psis", message = strrep("x", 500)))
  expect_equal(nchar(.lb_error_summary(errs)), nchar("fold 1 psis: ") + 200L)
  many <- rep(errs, 5L)
  expect_match(.lb_error_summary(many), "; 2 more$")
  expect_identical(.lb_fold_list(1:3), "1, 2, 3")
  expect_identical(.lb_fold_list(1:12), "1, 2, 3, 4, 5, 6, 7, 8, 9, 10, ... (2 more)")
})

# ── 4. Assembly ────────────────────────────────────────────────────────

test_that("assemble_per_rep rbinds the folds in order", {
  d <- new_tempdir()
  quiet_run(run_task(SPEC, "psis", 1L, 1:3, d, SAMP,
                     runtime = psis_runtime(new_state())))
  path <- quiet_run(assemble_per_rep(d, SPEC, 1L, 3L))
  expect_equal(path, per_rep_path(d, SPEC, 1L))

  df <- readRDS(path)
  expect_equal(nrow(df), 3L)
  expect_equal(df$fold, 1:3)
  expect_equal(df$elpd_psis, -1 - (1:3))
  expect_identical(names(df), schema_for("psis"))
  ## idempotent: a complete per-rep file is left alone
  expect_equal(quiet_run(assemble_per_rep(d, SPEC, 1L, 3L)), path)
})

test_that("assemble_per_rep names the missing folds", {
  d <- new_tempdir()
  quiet_run(run_task(SPEC, "psis", 1L, 1:2, d, SAMP,
                     runtime = psis_runtime(new_state())))
  expect_error(quiet_run(assemble_per_rep(d, SPEC, 1L, 3L)),
               "1 of 3 fold checkpoint\\(s\\) missing: 3")
  expect_false(file.exists(per_rep_path(d, SPEC, 1L)))
})

test_that("assemble_per_rep refuses a heterogeneous column set", {
  d <- new_tempdir()
  quiet_run(run_task(SPEC, "psis", 1L, 1:3, d, SAMP,
                     runtime = psis_runtime(new_state())))
  p3 <- fold_ckpt_path(d, SPEC, 1L, 3L)
  odd <- readRDS(p3)
  odd$elpd_extra <- 1
  saveRDS(odd, p3)
  expect_error(quiet_run(assemble_per_rep(d, SPEC, 1L, 3L)),
               "fold 3 has a different column set")
})

test_that("assemble_per_rep refuses duplicated fold ids", {
  d <- new_tempdir()
  quiet_run(run_task(SPEC, "psis", 1L, 1:3, d, SAMP,
                     runtime = psis_runtime(new_state())))
  p3 <- fold_ckpt_path(d, SPEC, 1L, 3L)
  saveRDS(readRDS(fold_ckpt_path(d, SPEC, 1L, 2L)), p3)
  expect_error(quiet_run(assemble_per_rep(d, SPEC, 1L, 3L)),
               "duplicate fold id")
})

# ── 5. task_done ───────────────────────────────────────────────────────

test_that("task_done sees fold checkpoints and the per-rep file", {
  d <- new_tempdir()
  expect_false(task_done(d, SPEC, 1L, 3L))

  quiet_run(run_task(SPEC, "psis", 1L, 1:2, d, SAMP,
                     runtime = psis_runtime(new_state())))
  expect_false(task_done(d, SPEC, 1L, 3L))    # fold 3 still missing

  quiet_run(run_task(SPEC, "psis", 1L, 3L, d, SAMP,
                     runtime = psis_runtime(new_state())))
  expect_true(task_done(d, SPEC, 1L, 3L))

  quiet_run(assemble_per_rep(d, SPEC, 1L, 3L, remove_ckpts = TRUE))
  expect_false(file.exists(fold_ckpt_path(d, SPEC, 1L, 1L)))
  expect_true(task_done(d, SPEC, 1L, 3L))     # now from the per-rep file
})

test_that("task_done is TRUE from the per-rep file with no checkpoints at all", {
  ## The contract progressive pruning depends on: the master deletes
  ## `<cell>_rep<NNN>_folds/` during the sweep, and a resume that
  ## required the checkpoints would recompute every pruned rep.
  d <- new_tempdir()
  saveRDS(data.frame(fold = 1:5), per_rep_path(d, SPEC, 4L))
  expect_false(dir.exists(dirname(fold_ckpt_path(d, SPEC, 4L, 1L))))
  expect_true(task_done(d, SPEC, 4L, 5L))
  ## The row count has to match: a per-rep file of another sweep's fold
  ## count is not this rep's work.
  expect_false(task_done(d, SPEC, 4L, 6L))
  ## An unreadable per-rep file falls back to the checkpoints, i.e. to
  ## "not done".
  writeLines("not an rds", per_rep_path(d, SPEC, 5L))
  expect_false(task_done(d, SPEC, 5L, 5L))
})

test_that("assemble_per_rep rebuilds a per-rep file of the right length but another schema", {
  d <- new_tempdir()
  quiet_run(run_task(SPEC, "psis", 1L, 1:3, d, SAMP,
                     runtime = psis_runtime(new_state())))
  cols <- schema_for("psis")
  saveRDS(data.frame(fold = 1:3), per_rep_path(d, SPEC, 1L))   # stale: no psis columns
  quiet_run(assemble_per_rep(d, SPEC, 1L, 3L, columns = cols))
  pr <- readRDS(per_rep_path(d, SPEC, 1L))
  expect_true(all(cols %in% names(pr)))
  expect_equal(nrow(pr), 3L)
})

test_that("assemble_per_rep keeps a per-rep file that lacks only diagnostic columns", {
  ## A file that lacks only a diagnostic column still has every `elpd_*`
  ## column. It is kept, also when its checkpoints are
  ## pruned: a rebuild would stop on the missing checkpoints.
  d <- new_tempdir()
  cols <- schema_for("psis")
  old <- setdiff(cols, grep("^bias_jensen_", cols, value = TRUE))
  expect_true(length(old) < length(cols))
  x <- as.data.frame(stats::setNames(rep(list(rep(0, 3L)), length(old)), old))
  x$fold <- 1:3
  saveRDS(x, per_rep_path(d, SPEC, 1L))
  expect_true(task_done(d, SPEC, 1L, 3L, columns = cols))
  quiet_run(assemble_per_rep(d, SPEC, 1L, 3L, columns = cols))
  expect_identical(names(readRDS(per_rep_path(d, SPEC, 1L))), names(x))
})

# ── 5b. Pruning is guarded by a read-back ──────────────────────────────

test_that("assemble_per_rep prunes only after reading the per-rep file back", {
  d <- new_tempdir()
  quiet_run(run_task(SPEC, "psis", 1L, 1:3, d, SAMP,
                     runtime = psis_runtime(new_state())))
  ckpt_dir <- dirname(fold_ckpt_path(d, SPEC, 1L, 1L))
  out <- per_rep_path(d, SPEC, 1L)

  ## A per-rep file that does not read back with `n_folds` rows keeps
  ## the checkpoints. They are the only copy of the work.
  expect_false(.lb_prune_ckpts(ckpt_dir, file.path(d, "absent.rds"), SPEC,
                               1L, 3L))
  expect_true(dir.exists(ckpt_dir))
  saveRDS(data.frame(fold = 1:2), out)
  expect_false(quiet_run(.lb_prune_ckpts(ckpt_dir, out, SPEC, 1L, 3L)))
  expect_true(dir.exists(ckpt_dir))

  ## With a good per-rep file the directory is deleted, and the IJ sidecar,
  ## which is in the same parent directory, stays.
  side <- file.path(d, "sleep_rep001_ij.rds")
  saveRDS(list(cell = "sleep"), side)
  unlink(out)
  quiet_run(assemble_per_rep(d, SPEC, 1L, 3L, remove_ckpts = TRUE))
  expect_false(dir.exists(ckpt_dir))
  expect_true(file.exists(side))
  expect_equal(nrow(readRDS(out)), 3L)
})

test_that("an already-assembled rep with leftover checkpoints is pruned", {
  ## The resume case: an earlier launch wrote the per-rep file and kept
  ## the checkpoints. They are redundant and they cost one inode each.
  d <- new_tempdir()
  quiet_run(run_task(SPEC, "psis", 2L, 1:3, d, SAMP,
                     runtime = psis_runtime(new_state())))
  quiet_run(assemble_per_rep(d, SPEC, 2L, 3L))          # keeps them
  ckpt_dir <- dirname(fold_ckpt_path(d, SPEC, 2L, 1L))
  expect_true(dir.exists(ckpt_dir))
  quiet_run(assemble_per_rep(d, SPEC, 2L, 3L, remove_ckpts = TRUE))
  expect_false(dir.exists(ckpt_dir))

  ## A partial directory beside an assembled per-rep file is left alone:
  ## a task may be writing into it.
  quiet_run(run_task(SPEC, "psis", 3L, 1:3, d, SAMP,
                     runtime = psis_runtime(new_state())))
  quiet_run(assemble_per_rep(d, SPEC, 3L, 3L))
  unlink(fold_ckpt_path(d, SPEC, 3L, 2L))
  quiet_run(assemble_per_rep(d, SPEC, 3L, 3L, remove_ckpts = TRUE))
  expect_true(dir.exists(dirname(fold_ckpt_path(d, SPEC, 3L, 1L))))
})

# ── 6/7. The all_folds requirement and the IJ sidecar ──────────────────

ij_runtime <- function(state = NULL) {
  list(adapter = stub_adapter(state),
       estimators = list(cvbridge = stub_cvbridge(state)),
       config = list(cvbridge = list(ij_mcse = TRUE)))
}

test_that("a method that needs all folds refuses a partial fold set", {
  d <- new_tempdir()
  st <- new_state()
  expect_error(quiet_run(run_task(SPEC, "cvbridge", 1L, 1:2, d, SAMP,
                                  runtime = ij_runtime(st))),
               "need every fold of the rep")
  expect_equal(st$fits, 0L)     # refused before the full fit
  expect_false(dir.exists(dirname(fold_ckpt_path(d, SPEC, 1L, 1L))))
})

test_that("the IJ sidecar holds the rep-level total of both bridge arms", {
  d <- new_tempdir()
  st <- new_state()
  res <- quiet_run(run_task(SPEC, "cvbridge", 1L, 1:3, d, SAMP,
                            runtime = ij_runtime(st)))
  expect_equal(res$folds_done, 1:3)

  ## The attribute stays on the fold checkpoint, keyed by method id.
  df1 <- readRDS(fold_ckpt_path(d, SPEC, 1L, 1L))
  expect_identical(names(attr(df1, "ij_terms")),
                   c("cvbridge", "cvbridge_mmall", "cvbridge_mm"))
  expect_identical(names(df1), schema_for("cvbridge"))

  side_path <- file.path(d, "sleep_rep001_ij.rds")
  expect_true(file.exists(side_path))
  ## One definition of the name: the writer, `exec/run_sweep.R`'s
  ## `ij_sidecars = n/reps` count and this test all use the helper.
  expect_identical(side_path, ij_sidecar_path(d, SPEC, 1L))
  side <- readRDS(side_path)
  expect_equal(side$cell, "sleep")
  expect_equal(side$rep_id, 1L)
  expect_equal(side$n_folds, 3L)
  expect_equal(side$n_chains_full, 4L)
  expect_identical(names(side$terms),
                   c("cvbridge", "cvbridge_mmall", "cvbridge_mm"))

  ## The composite record: a complete total plus the per-fold component
  ## choice, named by fold id. A reader compares the choice with its own
  ## before it uses the total.
  cm <- side$terms$cvbridge_mm
  expect_true(cm$complete)
  expect_length(cm$rescued, side$n_folds)
  expect_identical(cm$rescued,
                   stats::setNames(c(TRUE, FALSE, TRUE), c("1", "2", "3")))
  expect_true(is.finite(cm$ij_total_mcse))
  ## The two plain records carry no choice.
  expect_null(side$terms$cvbridge$rescued)

  expected_total <- function(tags) {
    terms <- lapply(tags, ij_terms_for)
    psi <- Reduce(`+`, lapply(terms, `[[`, "L2"))
    rp <- .lb_ij_reff(psi, 4L)
    shared <- if (is.finite(rp) && rp > 0) sum(psi^2) / rp else sum(psi^2)
    sqrt(shared + sum(vapply(terms, function(t) t$l1ss, numeric(1))))
  }
  ## The composite total mixes the selected components: the rescue on
  ## folds 1 and 3, the plain component on fold 2.
  expect_equal(side$terms$cvbridge_mm$ij_total_mcse,
               expected_total(c(11L, 2L, 13L)))
  rec <- side$terms$cvbridge
  expect_equal(rec$method, "cvbridge")
  expect_equal(rec$n_fold_ij, 3L)
  expect_equal(rec$n_draws, 200L)
  expect_true(rec$complete)
  expect_equal(rec$ij_total_mcse, expected_total(1:3))
  expect_equal(side$terms$cvbridge_mmall$ij_total_mcse,
               expected_total(11:13))
})

test_that("the IJ sidecar is completed from resumed folds", {
  d <- new_tempdir()
  quiet_run(run_task(SPEC, "cvbridge", 1L, 1:3, d, SAMP,
                     runtime = ij_runtime(new_state())))
  full_total <- readRDS(file.path(d, "sleep_rep001_ij.rds"))$terms$cvbridge$ij_total_mcse
  unlink(file.path(d, "sleep_rep001_ij.rds"))

  st <- new_state()
  quiet_run(run_task(SPEC, "cvbridge", 1L, 1:3, d, SAMP,
                     runtime = ij_runtime(st)))
  expect_length(st$calls, 0L)             # every fold resumed
  side <- readRDS(file.path(d, "sleep_rep001_ij.rds"))
  expect_true(side$terms$cvbridge$complete)
  expect_equal(side$terms$cvbridge$ij_total_mcse, full_total)
})

test_that("a failed fold leaves no IJ sidecar; the requeued task writes it", {
  d <- new_tempdir()
  st <- new_state()
  ok_cvbridge <- stub_cvbridge(st)
  fail2 <- function(ad, spec, full, fold, config, rep_id, sampling, memo) {
    if (as.integer(fold) == 2L) stop("stub failure on fold 2")
    ok_cvbridge(ad, spec, full, fold, config, rep_id, sampling, memo)
  }
  rt <- ij_runtime(st)
  rt$estimators$cvbridge <- fail2
  cond <- tryCatch(quiet_run(run_task(SPEC, "cvbridge", 1L, 1:3, d, SAMP,
                                      runtime = rt)),
                   lb_task_error = function(e) e)
  expect_s3_class(cond, "lb_task_error")
  expect_equal(cond$folds_done, c(1L, 3L))
  expect_true(file.exists(fold_ckpt_path(d, SPEC, 1L, 3L)))
  expect_false(file.exists(ij_sidecar_path(d, SPEC, 1L)))

  st2 <- new_state()
  quiet_run(run_task(SPEC, "cvbridge", 1L, 1:3, d, SAMP,
                     runtime = ij_runtime(st2)))
  expect_equal(st2$calls, 2L)
  side <- readRDS(ij_sidecar_path(d, SPEC, 1L))
  expect_true(side$terms$cvbridge$complete)
  expect_equal(side$terms$cvbridge$n_fold_ij, 3L)
})

## `stub_cvbridge()` plus the per-draw record of `config$ij_draws`, as
## `est_cvbridge()` attaches it: on the two components, not on the
## composite.
stub_cvbridge_draws <- function(state = NULL) {
  base <- stub_cvbridge(state)
  function(ad, spec, full, fold, config, rep_id, sampling, memo) {
    out <- base(ad, spec, full, fold, config, rep_id, sampling, memo)
    if (isTRUE(config$ij_mcse) && isTRUE(config$ij_draws)) {
      tm <- attr(out, "ij_terms")
      f <- as.integer(fold)
      for (id in c("cvbridge", "cvbridge_mmall"))
        tm[[id]]$draws <- list(l1 = rep(-f, 50), l2 = rep(-f, 200),
                               n_chains_loo = 4L,
                               delta = if (id == "cvbridge_mmall") c(f, 0))
      attr(out, "ij_terms") <- tm
    }
    out
  }
}

test_that("config$ij_draws writes the per-draw IJ sidecar, also on resume", {
  d <- new_tempdir()
  rt <- ij_runtime(new_state())
  rt$estimators$cvbridge <- stub_cvbridge_draws()
  ## Without the key: the IJ sidecar only.
  quiet_run(run_task(SPEC, "cvbridge", 1L, 1:3, d, SAMP, runtime = rt))
  expect_true(file.exists(ij_sidecar_path(d, SPEC, 1L)))
  expect_false(file.exists(ij_draws_sidecar_path(d, SPEC, 1L)))

  d2 <- new_tempdir()
  rt$config$cvbridge$ij_draws <- TRUE
  quiet_run(run_task(SPEC, "cvbridge", 1L, 1:3, d2, SAMP, runtime = rt))
  p <- ij_draws_sidecar_path(d2, SPEC, 1L)
  expect_identical(basename(p), "sleep_rep001_ijdraws.rds")
  sd <- readRDS(p)
  expect_equal(sd$cell, "sleep")
  expect_equal(sd$n_folds, 3L)
  expect_equal(sd$n_chains_full, 4L)
  ## The composite copy is left out.
  expect_identical(names(sd$methods), c("cvbridge", "cvbridge_mmall"))
  expect_identical(names(sd$methods$cvbridge), c("1", "2", "3"))
  r2 <- sd$methods$cvbridge_mmall[["2"]]
  expect_identical(names(r2), c("l1", "l2", "n_chains_loo", "delta"))
  expect_identical(r2$l2, rep(-2L, 200))
  expect_identical(r2$delta, c(2, 0))
  expect_length(sd$incomplete, 0L)
  expect_null(sd$methods$cvbridge[["2"]]$delta)
  ## The IJ totals do not change with the key.
  expect_equal(readRDS(ij_sidecar_path(d2, SPEC, 1L))$terms$cvbridge$ij_total_mcse,
               readRDS(ij_sidecar_path(d, SPEC, 1L))$terms$cvbridge$ij_total_mcse)

  ## A resumed task builds the same file from the checkpoints.
  unlink(p)
  st <- new_state()
  rt$estimators$cvbridge <- stub_cvbridge_draws(st)
  quiet_run(run_task(SPEC, "cvbridge", 1L, 1:3, d2, SAMP, runtime = rt))
  expect_length(st$calls, 0L)
  sd2 <- readRDS(p)
  expect_identical(sd2$methods, sd$methods)

  ## A rep that resumes from checkpoints without records (the first
  ## run, without the key) gets no file: a subset of folds is refused.
  unlink(fold_ckpt_path(d, SPEC, 1L, 2L))
  st3 <- new_state()
  rt$estimators$cvbridge <- stub_cvbridge_draws(st3)
  quiet_run(run_task(SPEC, "cvbridge", 1L, 1:3, d, SAMP, runtime = rt))
  expect_equal(st3$calls, 2L)
  expect_true(file.exists(ij_sidecar_path(d, SPEC, 1L)))
  expect_false(file.exists(ij_draws_sidecar_path(d, SPEC, 1L)))
  part <- .lb_ij_draws_sidecar(
    list(`1` = NULL, `2` = list(cvbridge = list(draws = list(l1 = 1)))),
    SPEC, 1L, 200L, 2L, 1:2, 4L)
  expect_length(part$methods, 0L)
  expect_identical(part$incomplete, "cvbridge 1/2 folds")
})

test_that("a partial set of IJ terms gives NA, not a plausible number", {
  rec <- .lb_ij_total_from_terms(list(ij_terms_for(1L), NULL, NULL), 3L, 4L)
  expect_false(rec$complete)
  expect_true(is.na(rec$ij_total_mcse))
  expect_equal(rec$n_fold_ij, 1L)
  expect_match(rec$note, "1 of 3 folds")
})

# ── 7b. The mixture fit-diagnostic sidecar ─────────────────────────────

## A mixture fit without CmdStan: the bundle holds the S x n_folds
## log-likelihood matrix that the MixIS closed form reads and the draws
## that the fit summary reads. `beta_const` is constant, so its rhat and
## its two ESS values are NA.
mix_bundle <- function(seed, n_obs, s_draws, alpha, draws = TRUE) {
  set.seed(seed)
  ll <- matrix(stats::rnorm(s_draws * n_obs, -1, 0.3), nrow = s_draws)
  dr <- if (draws)
          posterior::as_draws_matrix(
            cbind(lp__ = stats::rnorm(s_draws), beta = stats::rnorm(s_draws),
                  beta_const = rep(2, s_draws)))
        else NULL
  structure(list(fit = NULL, model = NULL, standata = list(N = n_obs),
                 draws = dr, log_lik = ll,
                 diag = list(init_kind = "random", n_divergent = 3L,
                             n_max_treedepth = 1L, min_ebfmi = 0.4),
                 meta = list(target = "mix", alpha = alpha, S = s_draws)),
            class = "lb_bundle")
}

## The stub adapter plus the two members the MixIS methods call: a full
## fit with a log-likelihood matrix (the balanced pilot reads it) and
## `fit_mixture()`.
mixis_adapter <- function(state = NULL, n_obs = 3L, s_draws = 200L,
                          draws = TRUE) {
  ad <- stub_adapter(state, n_obs = n_obs)
  full_fit <- ad$fit_full
  ad$fit_full <- function(spec, rep_id, sampling, data = NULL) {
    b <- full_fit(spec, rep_id, sampling, data)
    set.seed(5L)
    b$log_lik <- matrix(stats::rnorm(s_draws * n_obs, -1, 0.3), nrow = s_draws)
    b
  }
  ad$fit_mixture <- function(spec, rep_id, sampling, data = NULL,
                             alpha = NULL) {
    if (!is.null(state))
      state$calls <- c(state$calls, if (is.null(alpha)) 1L else 2L)
    mix_bundle(if (is.null(alpha)) 11L else 12L, n_obs, s_draws, alpha, draws)
  }
  ad
}

test_that("a task with mixture fits writes the fit-diagnostic sidecar", {
  clear_rep_fit_cache()
  on.exit(clear_rep_fit_cache(), add = TRUE)
  d <- new_tempdir()
  st <- new_state()
  res <- quiet_run(run_task(SPEC, c("mixis", "mixis_bal"), 1L, 1:3, d, SAMP,
                            runtime = list(adapter = mixis_adapter(st))))
  expect_equal(res$folds_done, 1:3)
  ## One mixture fit per kind and per rep, not per fold.
  expect_equal(st$calls, c(1L, 2L))

  path <- fitdiag_sidecar_path(d, SPEC, 1L)
  expect_identical(path, file.path(d, "sleep_rep001_fitdiag.rds"))
  expect_true(file.exists(path))
  fd <- readRDS(path)
  expect_identical(fd$cell, "sleep")
  expect_identical(fd$rep_id, 1L)
  expect_identical(fd$S, 200L)
  expect_s3_class(fd$created, "POSIXct")

  expect_identical(names(fd$fits), c("mix", "mix_bal"))
  for (kind in c("mix", "mix_bal")) {
    r <- fd$fits[[kind]]
    expect_identical(r$init_kind, "random", info = kind)
    expect_identical(r$n_divergent, 3L, info = kind)
    expect_identical(r$n_max_treedepth, 1L, info = kind)
    expect_equal(r$min_ebfmi, 0.4, info = kind)
    expect_identical(r$n_var, 3L, info = kind)
    ## The constant variable has no statistic and is counted, not mixed
    ## into the extrema.
    expect_identical(r$n_var_na, 1L, info = kind)
    expect_true(is.finite(r$rhat_max), info = kind)
    expect_true(is.finite(r$ess_bulk_min), info = kind)
    expect_true(is.finite(r$ess_tail_min), info = kind)
    expect_true(is.finite(r$lp_rhat), info = kind)
    expect_true(r$rhat_max >= r$lp_rhat, info = kind)
    expect_true(r$ess_bulk_min <= r$lp_ess_bulk, info = kind)
    expect_true(r$ess_tail_min <= r$lp_ess_tail, info = kind)
    ## The stub draws carry no chain information and the bundle has no
    ## fit object, so the statistics are single-chain and the note says
    ## so.
    expect_match(r$note, "single-chain", info = kind)
    expect_identical(r$n_gq_excluded, 0L, info = kind)
  }

  ## One row per MixIS method of the task, under the registry ids.
  expect_identical(names(fd$ess_u), c("method", "ess_u_mcmc", "ess_u_kish"))
  expect_identical(fd$ess_u$method, c("mixis", "mixis_bal"))
  expect_true(all(is.finite(fd$ess_u$ess_u_mcmc)))
  expect_true(all(fd$ess_u$ess_u_kish > 0))
  expect_true(all(fd$ess_u$ess_u_kish <= 200))
  ## The two fits are different, so the two ESS pairs differ.
  expect_false(isTRUE(all.equal(fd$ess_u$ess_u_kish[[1L]],
                               fd$ess_u$ess_u_kish[[2L]])))

  ## The per-fold frame keeps its schema: the sidecar adds no column.
  df <- readRDS(fold_ckpt_path(d, SPEC, 1L, 1L))
  expect_identical(names(df), schema_for(c("mixis", "mixis_bal")))
})

test_that("the fit summary keeps the chains of a draws_matrix", {
  ## `as_draws_matrix()` keeps the chain count, so a bundle of
  ## `fit_bundle()` needs no reshape and its rhat is the multi-chain
  ## one.
  dm <- posterior::as_draws_matrix(posterior::example_draws())
  expect_equal(posterior::nchains(dm), posterior::nchains(posterior::example_draws()))
  s <- .lb_fitdiag_summary(dm, 4L)
  ref <- posterior::summarise_draws(posterior::example_draws(), "rhat")
  expect_equal(s$rhat_max, max(ref$rhat))
  expect_true(is.na(s$note))
  expect_identical(s$n_gq_excluded, 0L)

  ## Draws without chain information: single-chain statistics and a
  ## note, unless the bundle holds a fit object to justify the reshape.
  flat <- posterior::as_draws_matrix(
    matrix(as.numeric(dm), nrow = posterior::ndraws(dm),
           dimnames = list(NULL, posterior::variables(dm))))
  expect_equal(posterior::nchains(flat), 1L)
  one <- .lb_fitdiag_summary(flat, 4L)
  expect_match(one$note, "single-chain")
  expect_false(isTRUE(all.equal(one$rhat_max, s$rhat_max)))
  back <- .lb_fitdiag_summary(flat, 4L, has_fit = TRUE)
  expect_equal(back$rhat_max, s$rhat_max)
  expect_true(is.na(back$note))
  ## A fit that ran one chain has one chain: no note.
  single <- .lb_fitdiag_summary(flat, 1L)
  expect_true(is.na(single$note))
  expect_equal(single$rhat_max, one$rhat_max)
})

test_that("the variable selection drops the generated quantities only", {
  vars <- c("lp__", "beta", "sigma_t", "log_lik[1]", "log_lik[2]", "yrep[1]")
  ## Without the declared names the rule is `log_lik`; a transformed
  ## parameter and any other variable stay.
  expect_identical(.lb_fitdiag_keep_vars(vars),
                   c("lp__", "beta", "sigma_t", "yrep[1]"))
  ## With the declared names, every generated quantity goes, by base
  ## name, and the transformed parameter stays.
  expect_identical(.lb_fitdiag_keep_vars(vars, c("log_lik", "yrep")),
                   c("lp__", "beta", "sigma_t"))
  expect_identical(.lb_fitdiag_keep_vars(c("a", "b"), character(0)),
                   c("a", "b"))
  ## A model that cannot be read gives NULL, so the fallback applies.
  expect_null(.lb_fitdiag_gq_names(NULL))
  expect_null(.lb_fitdiag_gq_names(list()))
})

test_that("the fit summary leaves the generated quantities out", {
  set.seed(3L)
  n <- 100L
  m <- cbind(lp__ = stats::rnorm(n), beta = stats::rnorm(n),
             `log_lik[1]` = stats::rnorm(n), `log_lik[2]` = stats::rnorm(n))
  dm <- posterior::as_draws_matrix(m)
  ## Without a compiled model the rule is the name `log_lik`.
  s <- .lb_fitdiag_summary(dm, 1L)
  expect_identical(s$n_var, 2L)
  expect_identical(s$n_gq_excluded, 2L)
  ## The dropped variables leave the draws before the summary, so they
  ## reach no statistic.
  expect_true(is.finite(s$rhat_max))
  expect_true(is.na(s$note))
  ## With a model, the declared generated quantities are the rule, and a
  ## transformed parameter stays.
  gq <- .lb_fitdiag_summary(dm, 1L, gq = "beta")
  expect_identical(gq$n_var, 3L)
  expect_identical(gq$n_gq_excluded, 1L)
  ## A fit of generated quantities alone has no parameter to summarize.
  only_gq <- .lb_fitdiag_summary(dm, 1L, gq = c("lp__", "beta", "log_lik"))
  expect_identical(only_gq$n_var, 0L)
  expect_identical(only_gq$n_gq_excluded, 4L)
  expect_true(is.na(only_gq$rhat_max))
  expect_match(only_gq$note, "generated quantity")
})

test_that("a task without a mixture fit writes no fit-diagnostic sidecar", {
  clear_rep_fit_cache()
  on.exit(clear_rep_fit_cache(), add = TRUE)
  d <- new_tempdir()
  quiet_run(run_task(SPEC, "psis", 1L, 1:3, d, SAMP,
                     runtime = psis_runtime(new_state())))
  expect_false(file.exists(fitdiag_sidecar_path(d, SPEC, 1L)))
  expect_length(grep("_fitdiag\\.rds$", list.files(d)), 0L)
})

test_that("a mixture bundle without draws gives NA fields, not a failed task", {
  clear_rep_fit_cache()
  on.exit(clear_rep_fit_cache(), add = TRUE)
  d <- new_tempdir()
  res <- quiet_run(run_task(SPEC, "mixis", 1L, 1:3, d, SAMP,
                            runtime = list(adapter = mixis_adapter(draws = FALSE))))
  expect_equal(res$folds_done, 1:3)
  r <- readRDS(fitdiag_sidecar_path(d, SPEC, 1L))$fits$mix
  expect_identical(r$note, "the bundle holds no draws")
  expect_true(is.na(r$rhat_max))
  expect_true(is.na(r$n_var))
  ## The sampler diagnostics of the fit are there all the same.
  expect_identical(r$n_divergent, 3L)
})

test_that("the readers of rep files ignore the fit-diagnostic sidecar", {
  clear_rep_fit_cache()
  on.exit(clear_rep_fit_cache(), add = TRUE)
  d <- new_tempdir()
  quiet_run(run_task(SPEC, "mixis", 1L, 1:3, d, SAMP,
                     runtime = list(adapter = mixis_adapter())))
  quiet_run(assemble_per_rep(d, SPEC, 1L, 3L, columns = schema_for("mixis")))
  expect_true(file.exists(fitdiag_sidecar_path(d, SPEC, 1L)))
  ## The resume checks of a launch and `task_done()` see the per-rep
  ## file and the checkpoint directory, not the sidecar.
  expect_setequal(list.files(d, pattern = LB_REP_OUTPUT_PATTERN),
                  c("sleep_rep001.rds", "sleep_rep001_folds"))
  expect_true(task_done(d, SPEC, 1L, 3L, schema_for("mixis")))
  ## `load_sweep()` reads the arm: the sidecar is neither a per-rep file
  ## nor an IJ sidecar.
  df <- quiet_run(load_sweep(d))
  expect_identical(nrow(df), 3L)
  expect_true("elpd_mixis" %in% names(df))
  ## No IJ sidecar was written, so the IJ attribute of the arm is empty.
  expect_length(attr(df, "ij"), 0L)
})

# ── 8. Walltime guard ──────────────────────────────────────────────────

test_that("the walltime guard stops the task before the first fold", {
  d <- new_tempdir()
  st <- new_state()
  expect_error(
    quiet_run(run_task(SPEC, "psis", 1L, 1:2, d, SAMP,
                       runtime = psis_runtime(
                         st, slurm_end_time = as.numeric(Sys.time()) - 10))),
    class = "lb_walltime")
  expect_length(st$calls, 0L)
  expect_false(file.exists(fold_ckpt_path(d, SPEC, 1L, 1L)))
  expect_false(dir.exists(dirname(fold_ckpt_path(d, SPEC, 1L, 1L))))
})

test_that("the walltime condition tells the master what is left", {
  d <- new_tempdir()
  cond <- tryCatch(
    quiet_run(run_task(SPEC, "psis", 1L, 2:3, d, SAMP,
                       runtime = psis_runtime(
                         new_state(),
                         slurm_end_time = as.numeric(Sys.time()) - 10))),
    lb_walltime = function(e) e)
  expect_s3_class(cond, "lb_walltime")
  expect_equal(cond$folds_remaining, 2:3)
  expect_length(cond$folds_done, 0L)
  expect_match(conditionMessage(cond), "WALLGUARD")

  ## The message carries the class name, because `mirai` delivers the
  ## failed task to the master as a `miraiError`, which holds the message
  ## text only. `R/master.R::.LB_WALLTIME_TOKEN` matches this contract.
  ## The tests assert it from both sides: here on the text the worker
  ## signals, and in `test-master.R` on the matcher.
  expect_match(conditionMessage(cond), .LB_WALLTIME_TOKEN, fixed = TRUE)
  expect_true(.lb_is_walltime(cond))
  expect_true(.lb_is_walltime(
    structure(paste("Error:", conditionMessage(cond)),
              class = c("miraiError", "errorValue"))))
})

test_that("a decline after a failed fold reports the failed fold", {
  ## Fold 1 fails at once, fold 2 takes 1.5 s, so the guard (margin 1,
  ## buffer 1 s, 3 s of walltime) declines fold 3. The failed fold is not
  ## timed: its wall time gives no information about a fold that
  ## completes.
  d <- new_tempdir()
  st <- new_state()
  slow <- function(ad, spec, full, fold, config, rep_id, sampling, memo) {
    fold <- as.integer(fold)
    st$calls <- c(st$calls, fold)
    if (fold == 1L) stop("stub failure on fold 1")
    Sys.sleep(1.5)
    list(elpd_psis = -1 - fold, mcse_psis = 0.1, k_psis = 0.3)
  }
  rt <- list(adapter = stub_adapter(st), estimators = list(psis = slow),
             wallguard = list(margin = 1, buffer_sec = 1),
             slurm_end_time = as.numeric(Sys.time()) + 3)
  cond <- tryCatch(quiet_run(run_task(SPEC, "psis", 1L, 1:3, d, SAMP,
                                      runtime = rt)),
                   lb_walltime = function(e) e)
  expect_s3_class(cond, "lb_walltime")
  expect_equal(st$calls, 1:2)
  expect_equal(cond$folds_failed, 1L)
  expect_equal(cond$folds_done, 2L)
  expect_equal(cond$folds_remaining, 3L)
  expect_match(conditionMessage(cond), "1 fold(s) left, 1 failed", fixed = TRUE)
})

test_that("the guard is inert when it is disabled or has no deadline", {
  d <- new_tempdir()
  res <- quiet_run(run_task(SPEC, "psis", 1L, 1L, d, SAMP,
                            runtime = psis_runtime(
                              new_state(),
                              slurm_end_time = as.numeric(Sys.time()) - 10,
                              wallguard = list(enabled = FALSE))))
  expect_equal(res$folds_done, 1L)
})

test_that("daemon_end_time resolves once: env, then one squeue, never per fold", {
  ## The daemon resolves its deadline once and caches it, so the guard
  ## does not run `squeue -j` before every fold of every task.
  clear_cache <- function()
    suppressWarnings(rm(list = ".lb_daemon_end_time", envir = globalenv()))
  clear_cache()
  withr::defer(clear_cache())
  withr::local_envvar(SLURM_JOB_END_TIME = "")
  expect_true(is.na(daemon_end_time(job_id = "", cache = FALSE)))
  ## the environment variable has priority, no squeue needed
  withr::local_envvar(SLURM_JOB_END_TIME = "1800000000")
  expect_equal(daemon_end_time(job_id = "", squeue_cmd = "lb-no-such-squeue",
                               cache = FALSE), 1800000000)
  ## one squeue call, parsed as ISO-8601 local time
  withr::local_envvar(SLURM_JOB_END_TIME = "")
  d <- new_tempdir()
  sq <- file.path(d, "squeue_stub.sh")
  cnt <- file.path(d, "calls")
  writeLines(c("#!/bin/sh", sprintf("echo x >> %s", cnt),
               "echo 2026-10-01T12:00:00"), sq)
  Sys.chmod(sq, "0755")
  e1 <- daemon_end_time(job_id = "123", squeue_cmd = sq, cache = TRUE)
  expect_equal(e1, .lb_epoch("2026-10-01T12:00:00"))
  e2 <- daemon_end_time(job_id = "123", squeue_cmd = "lb-no-such-squeue",
                        cache = TRUE)
  expect_equal(e2, e1)                               # cached, no call
  expect_equal(length(readLines(cnt)), 1L)
  clear_cache()
  ## a failed squeue gives NA and is not cached
  expect_true(is.na(daemon_end_time(job_id = "123",
                                    squeue_cmd = "lb-no-such-squeue")))
  expect_null(get0(".lb_daemon_end_time", envir = globalenv()))
})

test_that(".lb_slurm_time_left reads runtime and is NA outside SLURM", {
  now <- Sys.time()
  expect_true(is.na(.lb_slurm_time_left(list(), now)))
  expect_true(is.na(.lb_slurm_time_left(list(slurm_job_id = ""), now)))
  expect_equal(.lb_slurm_time_left(list(slurm_end_time = as.numeric(now) + 60),
                                   now), 60)
  expect_equal(.lb_slurm_time_left(list(slurm_end_time = now + 30), now), 30)
  iso <- format(now + 45, "%Y-%m-%dT%H:%M:%S")
  expect_equal(.lb_slurm_time_left(list(slurm_end_time = iso), now), 45,
               tolerance = 1)
})

test_that("the wallguard estimate is margin x mean fold wall plus buffer", {
  wg <- .lb_wallguard_opts(list(wallguard = list(margin = 2, buffer_sec = 10)))
  expect_equal(wg$margin, 2)
  expect_equal(wg$buffer_sec, 10)
  now <- Sys.time()
  rt <- list(slurm_end_time = as.numeric(now) + 100)
  ## 2 x 40 + 10 = 90 <= 100: accept. 2 x 50 + 10 = 110 > 100: decline.
  expect_null(.lb_wallguard_reason(wg, c(30, 50), rt, now))
  expect_match(.lb_wallguard_reason(wg, c(40, 60), rt, now),
               "walltime left")
})

# ── 8b. The first fold of a fresh daemon ───────────────────────────────

test_that("a fresh daemon with its whole allocation left never declines", {
  ## A task carries no fold history across the daemon boundary, so
  ## every task judges its first fold on the prior alone. If that prior
  ## could exceed the time of a new daemon, every daemon would
  ## decline every task and the sweep would use all MAX_ATTEMPTS
  ## without computing one fold. A 24 h daemon must accept a 2 h task.
  now <- Sys.time()
  day <- 24 * 3600
  fresh <- list(slurm_end_time = as.numeric(now) + day, time = "24:00:00")
  wg <- .lb_wallguard_opts(list(wallguard = list(prior_sec = 7200)))
  expect_equal(wg$prior_sec, 7200)
  expect_equal(wg$always_accept_frac, 0.8)
  ## 1.25 x 7200 + 300 = 9300 s, much less than 24 h: plain accept.
  expect_null(.lb_wallguard_reason(wg, numeric(0), fresh, now))

  ## The pathological configuration: a prior (or a buffer) larger than
  ## the whole allocation. Without the fresh-daemon rule this always
  ## declines. With it, the daemon that has the most time takes the
  ## task, and the walltime kill costs at most one fold.
  silly <- .lb_wallguard_opts(list(wallguard = list(prior_sec = 10 * day)))
  expect_null(.lb_wallguard_reason(silly, numeric(0), fresh, now))
  ## Disabling the rule brings the decline back, which shows that the
  ## rule causes the accept.
  off <- .lb_wallguard_opts(list(wallguard = list(prior_sec = 10 * day,
                                                  always_accept_frac = 0)))
  expect_match(.lb_wallguard_reason(off, numeric(0), fresh, now),
               "prior fold")
})

test_that("a used-up daemon still declines a task it cannot finish", {
  ## The other half of the rule: once most of the allocation is spent,
  ## the guard is active again and the master requeues the task onto a
  ## fresh daemon.
  now <- Sys.time()
  wg <- .lb_wallguard_opts(list(wallguard = list(prior_sec = 7200)))
  tired <- list(slurm_end_time = as.numeric(now) + 1000, time = "24:00:00")
  expect_match(.lb_wallguard_reason(wg, numeric(0), tired, now),
               "1000 s walltime left")
  ## With the default prior of 0 the first fold is guarded by the
  ## buffer alone. This is the intended default.
  plain <- .lb_wallguard_opts(list())
  expect_equal(plain$prior_sec, 0)
  expect_null(.lb_wallguard_reason(plain, numeric(0), tired, now))
  expect_match(.lb_wallguard_reason(plain, numeric(0),
                                    list(slurm_end_time = as.numeric(now) + 10,
                                         time = "24:00:00"), now),
               "prior fold")
  ## No `runtime$time` means no allocation to compare with: the rule is
  ## inert and the estimate decides alone.
  expect_true(is.na(.lb_runtime_walltime_sec(list())))
  expect_equal(.lb_runtime_walltime_sec(list(time = "02:30:00")), 9000)
  expect_true(is.na(.lb_runtime_walltime_sec(list(time = "nonsense"))))
})

# ── keep_draws: the draws sidecar ──────────────────────────────────────

## A full-fit log-likelihood matrix of S = 200 draws and 3 observations,
## and an adapter that reads fold columns from it.
DRAWS_LL <- local({
  set.seed(42L)
  matrix(stats::rnorm(600, -1), 200, 3)
})

draws_adapter <- function(state = NULL) {
  ad <- stub_adapter(state)
  ad$log_lik_fold <- function(bundle, obs)
    rowSums(as.matrix(bundle$log_lik)[, obs, drop = FALSE])
  ad$extract_log_lik <- function(bundle) DRAWS_LL
  ad
}

## The fold-refit vector of the stub `brute`: a known shift of the
## full-fit column.
brute_ll <- function(fold) DRAWS_LL[, fold] - 0.5

stub_brute <- function() {
  function(ad, spec, full, fold, config, rep_id, sampling, memo) {
    fold <- as.integer(fold)
    memo_get(memo, sprintf("brute_fold%s", format(fold)), function()
      list(log_lik = brute_ll(fold), n_chains = 4L, p_max = 1,
           p_max_full = 0.5 + fold))
    list(elpd_brute = -2, mcse_brute = 0.1, mcse_brute_lognormal = 0.099,
         k_brute = 0.2,
         bias_jensen_truncgpd_brute = -0.01,
         bias_jensen_truncgpd_brute_sdiv = -0.005,
         mcse_truncgpd_brute = 0.1, mcse_truncgpd_brute_sdiv = 0.07,
         bias_jensen_truncgpd_brute_hybrid = -0.01,
         bias_jensen_truncgpd_brute_hybrid_sdiv = -0.005,
         mcse_truncgpd_brute_hybrid = 0.1,
         mcse_truncgpd_brute_hybrid_sdiv = 0.07, k_truncgpd_brute = 0.2,
         rel_ess_truncgpd_brute = 0.49)
  }
}

draws_runtime <- function(keep = TRUE, brute = TRUE) {
  est <- list(psis = stub_psis())
  if (brute) est$brute <- stub_brute()
  list(adapter = draws_adapter(), estimators = est, keep_draws = keep)
}

## Run `fold_set` of rep 1 with the draws stubs.
draws_task <- function(d, m, fold_set = 1:3, keep = TRUE, brute = TRUE)
  quiet_run(run_task(SPEC, m, 1L, fold_set, d, SAMP,
                     runtime = draws_runtime(keep, brute)))

assemble3 <- function(d, m, keep_draws = TRUE, remove = TRUE, columns = schema_for(m))
  quiet_run(assemble_per_rep(d, SPEC, 1L, 3L, columns = columns,
                             remove_ckpts = remove, keep_draws = keep_draws))

ckpt_dir <- function(d) dirname(fold_ckpt_path(d, SPEC, 1L, 1L))

test_that("keep_draws writes a draws sidecar and keeps the per-rep file", {
  d1 <- new_tempdir()
  d2 <- new_tempdir()
  m <- c("psis", "brute")
  draws_task(d1, m, keep = TRUE)
  draws_task(d2, m, keep = FALSE)
  expect_false(is.null(attr(readRDS(fold_ckpt_path(d1, SPEC, 1L, 2L)), "draws")))
  expect_null(attr(readRDS(fold_ckpt_path(d2, SPEC, 1L, 2L)), "draws"))
  assemble3(d1, m, keep_draws = TRUE)
  assemble3(d2, m, keep_draws = FALSE)
  ## The per-rep file does not change with the flag.
  expect_identical(readRDS(per_rep_path(d1, SPEC, 1L)),
                   readRDS(per_rep_path(d2, SPEC, 1L)))
  expect_false(file.exists(draws_sidecar_path(d2, SPEC, 1L)))
  side <- readRDS(draws_sidecar_path(d1, SPEC, 1L))
  expect_identical(side$cell, "sleep")
  expect_identical(side$rep_id, 1L)
  expect_identical(side$S, 200L)
  expect_identical(side$folds, 1:3)
  expect_equal(side$log_lik_full, DRAWS_LL)
  expect_equal(side$brute$log_lik, DRAWS_LL - 0.5)
  expect_equal(side$brute$p_max, c(1, 1, 1))
  expect_equal(side$brute$p_max_full, c(1.5, 2.5, 3.5))
  ## The stub record has no `p_max_soft`: the flag is unknown.
  expect_identical(side$brute$p_max_soft, rep(NA, 3L))
  expect_identical(side$brute$n_chains, rep(4L, 3L))
  ## The checkpoints are pruned after the sidecar is on disk.
  expect_false(dir.exists(ckpt_dir(d1)))
})

test_that("the per-rep file has no draws attribute without a column set", {
  d1 <- new_tempdir()
  d2 <- new_tempdir()
  draws_task(d1, "psis", keep = TRUE, brute = FALSE)
  draws_task(d2, "psis", keep = FALSE, brute = FALSE)
  assemble3(d1, "psis", keep_draws = TRUE, columns = NULL)
  assemble3(d2, "psis", keep_draws = FALSE, columns = NULL)
  expect_null(attr(readRDS(per_rep_path(d1, SPEC, 1L)), "draws"))
  expect_identical(readRDS(per_rep_path(d1, SPEC, 1L)),
                   readRDS(per_rep_path(d2, SPEC, 1L)))
  expect_true(file.exists(draws_sidecar_path(d1, SPEC, 1L)))
})

test_that("a sweep without brute keeps the full-fit draws only", {
  d <- new_tempdir()
  draws_task(d, "psis", brute = FALSE)
  assemble3(d, "psis", remove = FALSE)
  side <- readRDS(draws_sidecar_path(d, SPEC, 1L))
  expect_null(side$brute)
  expect_equal(side$log_lik_full, DRAWS_LL)
})

test_that("a rep split over tasks gets one sidecar from all its folds", {
  d <- new_tempdir()
  draws_task(d, "psis", fold_set = 1:2, brute = FALSE)
  draws_task(d, "psis", fold_set = 3L, brute = FALSE)
  assemble3(d, "psis")
  expect_equal(readRDS(draws_sidecar_path(d, SPEC, 1L))$log_lik_full, DRAWS_LL)
})

test_that("a fold without draws keeps the checkpoints and writes no sidecar", {
  ## Fold 1 is the one without draws, so a test of the first checkpoint
  ## alone would miss it.
  for (gone in c(1L, 2L)) {
    d <- new_tempdir()
    draws_task(d, "psis", brute = FALSE)
    p <- fold_ckpt_path(d, SPEC, 1L, gone)
    df <- readRDS(p)
    attr(df, "draws") <- NULL
    saveRDS(df, p)
    assemble3(d, "psis")
    expect_true(file.exists(per_rep_path(d, SPEC, 1L)))
    expect_false(file.exists(draws_sidecar_path(d, SPEC, 1L)))
    expect_true(file.exists(p), info = sprintf("fold %d", gone))
  }
})

test_that("an assembly without keep_draws prunes checkpoints that carry draws", {
  d <- new_tempdir()
  draws_task(d, "psis", brute = FALSE)
  assemble3(d, "psis", keep_draws = FALSE)
  expect_false(file.exists(draws_sidecar_path(d, SPEC, 1L)))
  expect_false(dir.exists(ckpt_dir(d)))
})

test_that("a new assembly replaces an older draws sidecar", {
  d <- new_tempdir()
  draws_task(d, c("psis", "brute"))
  safe_saveRDS(list(old = TRUE), draws_sidecar_path(d, SPEC, 1L))
  assemble3(d, c("psis", "brute"))
  side <- readRDS(draws_sidecar_path(d, SPEC, 1L))
  expect_null(side$old)
  expect_equal(side$brute$log_lik, DRAWS_LL - 0.5)
})

test_that("a failed rewrite removes the older sidecar and the next assembly keeps the checkpoints", {
  d <- new_tempdir()
  draws_task(d, "psis", brute = FALSE)
  safe_saveRDS(list(old = TRUE), draws_sidecar_path(d, SPEC, 1L))
  p <- fold_ckpt_path(d, SPEC, 1L, 3L)
  df <- readRDS(p)
  attr(df, "draws") <- NULL
  saveRDS(df, p)
  assemble3(d, "psis")
  expect_false(file.exists(draws_sidecar_path(d, SPEC, 1L)))
  ## The second call takes the "already assembled" branch.
  assemble3(d, "psis")
  expect_false(file.exists(draws_sidecar_path(d, SPEC, 1L)))
  expect_true(file.exists(p))
})

test_that("an assembled rep gets its missing sidecar before the prune", {
  d <- new_tempdir()
  draws_task(d, "psis", brute = FALSE)
  assemble3(d, "psis", remove = FALSE)
  unlink(draws_sidecar_path(d, SPEC, 1L))
  ## The per-rep file exists, so this is the "already assembled" branch.
  assemble3(d, "psis")
  expect_equal(readRDS(draws_sidecar_path(d, SPEC, 1L))$log_lik_full, DRAWS_LL)
  expect_false(dir.exists(ckpt_dir(d)))
})

test_that("a 24 h daemon runs a task whose folds are slow", {
  ## End to end through `run_task()`: nothing declines, every fold is
  ## computed, and the per-fold wall times of this task control the guard
  ## from fold 2 onwards.
  d <- new_tempdir()
  st <- new_state()
  res <- quiet_run(run_task(
    SPEC, "psis", 1L, 1:3, d, SAMP,
    runtime = psis_runtime(st, slurm_end_time = as.numeric(Sys.time()) + 86400,
                           time = "24:00:00",
                           wallguard = list(prior_sec = 7200))))
  expect_equal(res$folds_done, 1:3)
  expect_equal(st$calls, 1:3)
})
