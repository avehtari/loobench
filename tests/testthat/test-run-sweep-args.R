## test-run-sweep-args.R --- the flag parser and the planner of the sweep
## (`R/sweep_cli.R`, used by `exec/run_sweep.R`).
##
## `parse_sweep_args()` and `.lb_plan_sweep_args()` decide what a sweep
## costs before anything is submitted. The unit tests here check them
## without a cluster.
##
## `lb_sweep_env` is the package namespace, so internal helpers are
## reachable with `$`.

lb_sweep_env <- asNamespace("loobench")

parse_args <- lb_sweep_env$parse_sweep_args
plan_of    <- lb_sweep_env$.lb_plan_sweep_args
MANIFEST   <- testthat::test_path("..", "..", "inst", "manifest", "sweeps.csv")

## Fold counts are a property of the cell data, not of the CLI; the plan
## tests inject them so they do not depend on inst/extdata.
const_folds <- function(n) function(spec) as.integer(n)

## ── 1. defaults ───────────────────────────────────────────────────────

test_that("parse_sweep_args fills the documented defaults", {
  withr::local_envvar(LOOBENCH_SITE = NA)
  a <- parse_args(c("--models", "sleep", "--methods", "psis"))
  expect_equal(a$models, "sleep")
  expect_equal(a$methods, "psis")
  expect_false(a$reference_mode)
  expect_equal(a$S, 4000L)
  expect_equal(a$reps, 100L)
  expect_equal(a$reps_from, 1L)
  expect_identical(a$tag, "")
  expect_equal(a$root, "refs_loobench")
  expect_equal(a$site, "local")
  expect_true(is.na(a$workers))
  expect_true(is.na(a$batch_size))
  expect_true(is.na(a$time))
  expect_false(a$test)
  expect_false(a$dry_run)
  expect_length(a$warnings, 0L)
  ## `--flag=value` is the same as `--flag value`
  b <- parse_args(c("--models=sleep", "--methods=psis", "--S=16000"))
  expect_equal(b$S, 16000L)
  expect_equal(b$models, "sleep")
})

## ── 2. --methods reference ────────────────────────────────────────────

test_that("--methods reference runs at S = 16000 and warns about another --S", {
  a <- parse_args(c("--models", "sleep", "--methods", "reference"))
  expect_true(a$reference_mode)
  expect_equal(a$S, 16000L)
  expect_length(a$warnings, 0L)

  b <- parse_args(c("--models", "sleep", "--methods", "reference", "--S", "4000"))
  expect_length(b$warnings, 1L)
  expect_match(b$warnings, "16000")

  ## The plan takes S from the cell's registry reference, so the warned
  ## `--S 4000` cannot produce a non-canonical reference.
  p <- plan_of(b, fold_count = const_folds(12))
  expect_equal(p$cells$sleep$S, 16000L)
  ## cvbridge_mm is a composite: it expands to its two components.
  expect_setequal(p$cells$sleep$methods, c("cvbridge", "cvbridge_mmall"))
})

## ── 3. --test ─────────────────────────────────────────────────────────

test_that("--test forces reps 1, S 400 and site local, and one fold batch", {
  a <- parse_args(c("--models", "sleep", "--methods", "headline", "--test"))
  expect_true(a$test)
  expect_equal(a$reps, 1L)
  expect_equal(a$S, 400L)
  expect_equal(a$site, "local")

  ## `--site` still has priority over the test default.
  b <- parse_args(c("--models", "sleep", "--methods", "headline", "--test",
                    "--site", "cluster"))
  expect_equal(b$site, "cluster")

  ## A slow method would be one task per fold; --test keeps one batch.
  p <- plan_of(parse_args(c("--models", "sleep", "--methods", "cvbridge",
                            "--test")),
               fold_count = const_folds(10))
  expect_equal(p$n_tasks, 1L)
})

test_that("the site comes from --site, else LOOBENCH_SITE, else local", {
  base <- c("--models", "sleep", "--methods", "psis")
  withr::local_envvar(LOOBENCH_SITE = NA)
  expect_equal(parse_args(base)$site, "local")
  withr::local_envvar(LOOBENCH_SITE = "cluster")
  expect_equal(parse_args(base)$site, "cluster")
  expect_equal(parse_args(c(base, "--site", "local"))$site, "local")
  ## --test keeps its own default whatever LOOBENCH_SITE says.
  expect_equal(parse_args(c(base, "--test"))$site, "local")
  ## An explicit site_default (the queue passes its own) has priority.
  expect_equal(parse_args(base, site_default = "local")$site, "local")
})

test_that("--site-file and LOOBENCH_SITE_FILE record the file, not the site", {
  base <- c("--models", "sleep", "--methods", "psis")
  withr::local_envvar(LOOBENCH_SITE = NA, LOOBENCH_SITE_FILE = NA)
  a <- parse_args(c(base, "--site-file", "/x/site.R"))
  expect_identical(a$site_file, "/x/site.R")
  expect_true(is.na(a$site))
  expect_identical(a$site_source, "flag")
  expect_true(is.na(parse_args(base)$site_file))
  expect_error(parse_args(c(base, "--site", "cluster", "--site-file", "/x/site.R")),
               "not both")
  ## The environment: a site file, or a site name, not both.
  b <- parse_args(base, site_file_default = "/y/site.R")
  expect_identical(b$site_file, "/y/site.R")
  expect_identical(b$site_source, "env")
  withr::local_envvar(LOOBENCH_SITE = "cluster")
  expect_error(parse_args(base, site_file_default = "/y/site.R"), "both set")
  ## A flag decides; --test ignores the environment, as for LOOBENCH_SITE.
  expect_equal(parse_args(c(base, "--site", "local"), site_file_default = "/y/site.R")$site,
               "local")
  expect_true(is.na(parse_args(c(base, "--test"), site_file_default = "/y/site.R")$site_file))
  ## An unknown --site names the site-file route.
  expect_error(parse_args(c(base, "--site", "othercluster")), "--site-file")
})

## ── 4. --manifest-row ─────────────────────────────────────────────────

test_that("--manifest-row fills models, methods, S and reps from sweeps.csv", {
  skip_if_not(file.exists(MANIFEST))
  csv <- utils::read.csv(MANIFEST, stringsAsFactors = FALSE)
  k <- which(csv$cell == "sleep" & csv$S == 16000L)[1L]

  a <- parse_args(c("--manifest-row", k), manifest_path = MANIFEST)
  expect_equal(a$models, csv$cell[k])
  expect_equal(a$methods, strsplit(csv$methods[k], ";")[[1L]])
  expect_equal(a$S, as.integer(csv$S[k]))
  expect_equal(a$reps, as.integer(csv$reps[k]))
  expect_equal(a$manifest_row, as.integer(k))

  ## An explicit flag always has priority over the row. An explicit
  ## `--reps 5` is a reduced-rep sweep independent of the row, so it
  ## needs the permission flag (§8).
  d <- parse_args(c("--manifest-row", k, "--reps", "5", "--tag", "ij",
                    "--allow-reduced-reps"),
                  manifest_path = MANIFEST)
  expect_equal(d$reps, 5L)
  expect_equal(d$tag, "ij")

  expect_error(parse_args(c("--manifest-row", nrow(csv) + 1L),
                          manifest_path = MANIFEST),
               "outside 1:")
})

test_that("--manifest-row takes the row's tag; an explicit --tag takes precedence", {
  skip_if_not(file.exists(MANIFEST))
  csv <- utils::read.csv(MANIFEST, stringsAsFactors = FALSE)
  ## Two rows of one (cell, S) with different tags: the tag keeps their
  ## sweep directories apart.
  k_slow <- which(csv$cell == "sleep" & csv$S == 4000L & csv$tag == "slow")[1L]
  k_ij <- which(csv$cell == "sleep" & csv$S == 4000L & csv$tag == "ij")[1L]
  expect_false(is.na(k_slow))
  expect_false(is.na(k_ij))

  expect_identical(parse_args(c("--manifest-row", k_slow),
                              manifest_path = MANIFEST)$tag, "slow")
  expect_identical(parse_args(c("--manifest-row", k_ij),
                              manifest_path = MANIFEST)$tag, "ij")
  ## Every row gives its own tag.
  for (k in seq_len(nrow(csv)))
    expect_identical(parse_args(c("--manifest-row", k),
                                manifest_path = MANIFEST)$tag, csv$tag[k])

  ## An explicit --tag has priority over the row, also in `--tag=value`
  ## form.
  expect_identical(parse_args(c("--manifest-row", k_slow, "--tag", "mine"),
                              manifest_path = MANIFEST)$tag, "mine")
  expect_identical(parse_args(c("--manifest-row", k_slow, "--tag=mine"),
                              manifest_path = MANIFEST)$tag, "mine")

  ## A hand-written sweeps.csv without a tag column gives no tag.
  old <- withr::local_tempfile(fileext = ".csv")
  utils::write.csv(csv[, setdiff(names(csv), "tag")], old, row.names = FALSE)
  expect_identical(parse_args(c("--manifest-row", k_slow),
                              manifest_path = old)$tag, "")
})

## ── 5. rejected input ─────────────────────────────────────────────────

test_that("an unknown flag, cell or missing selection is an error", {
  expect_error(parse_args(c("--models", "sleep", "--methods", "psis",
                            "--bogus", "1")),
               "unknown flag")
  expect_error(parse_args(c("--models", "no_such_cell", "--methods", "psis")),
               "Unknown model id")
  expect_error(parse_args(c("--models", "sleep")), "--methods is required")
  expect_error(parse_args(c("--methods", "psis")), "--models is required")
  expect_error(parse_args(c("--models", "sleep", "--methods", "psis",
                            "--site", "othercluster")),
               "--site must be one of")
  expect_error(parse_args(c("--models", "sleep", "--methods", "psis", "--S")),
               "needs a value")
})

test_that("a stray word is an error, not a silently dropped list item", {
  ## Without this error, `--methods psis_mm cvbridge` runs psis_mm only.
  expect_error(parse_args(c("--models", "sleep", "--methods", "psis", "cvbridge")),
               "unexpected word\\(s\\): cvbridge")
  expect_error(parse_args(c("stray", "--models", "sleep", "--methods", "psis")),
               "unexpected word\\(s\\): stray")
  expect_equal(parse_args(c("--models", "sleep", "--methods", "psis+cvbridge"))$methods,
               c("psis", "cvbridge"))
  expect_equal(parse_args(c("--models", "sleep", "--methods", "psis,cvbridge",
                            "--test"))$methods,
               c("psis", "cvbridge"))
})

## ── 6. --models all ───────────────────────────────────────────────────

test_that("--models all expands to the 27 registry cells", {
  a <- parse_args(c("--models", "all", "--methods", "headline"))
  expect_length(a$models, 27L)
  expect_setequal(a$models, registry_ids())
  ## `+` is the sbatch --export separator and is accepted everywhere `,` is.
  b <- parse_args(c("--models", "sleep+roaches", "--methods", "psis+mixis"))
  expect_equal(b$models, c("sleep", "roaches"))
  expect_equal(b$methods, c("psis", "mixis"))
})

## ── 7. plan_sweep: tasks, pool size, CPU-min claim ────────────────────

## The plan tests below ask for 1 or 2 reps, which the CLI refuses
## without the permission flag (§8). The plan arithmetic is linear in
## the rep count and does not depend on the flag, so they pass it.
plan_args <- function(argv, ...) parse_args(c(argv, "--allow-reduced-reps"),
                                            ...)

test_that("a fast method is one task per rep", {
  a <- plan_args(c("--models", "sleep", "--methods", "psis", "--reps", "2"))
  p <- plan_of(a, fold_count = const_folds(180))
  expect_equal(p$n_tasks, 2L)
  expect_equal(p$cells$sleep$batch_size, 180L)   # one batch = all folds
  expect_equal(p$cells$sleep$n_batches, 1L)
  expect_equal(p$cells$sleep$cost, "fast")
  expect_equal(p$rep_ids, 1:2)
  expect_equal(p$job_name, "lb_sleep")
})

test_that("a slow method is split into fold batches", {
  ## The rule is R/master.R::.lb_batch_size, which build_tasks() applies:
  ## a slow method gives ceiling(n_folds / 8) folds per task, so the plan
  ## and the dispatched task list agree.
  a <- plan_args(c("--models", "sleep", "--methods", "cvbridge", "--reps", "2"))
  p <- plan_of(a, fold_count = const_folds(10))
  expect_equal(p$cells$sleep$cost, "slow")
  expect_equal(p$cells$sleep$batch_size, 2L)     # ceiling(10 / 8)
  expect_equal(p$cells$sleep$n_batches, 5L)
  expect_equal(p$n_tasks, 10L)
  ## an explicit --batch-size has priority
  b <- plan_args(c("--models", "sleep", "--methods", "cvbridge", "--reps", "2",
                   "--batch-size", "5"))
  expect_equal(plan_of(b, fold_count = const_folds(10))$n_tasks, 4L)
})

test_that("an explicit --batch-size never overrides all_folds", {
  ## `exec/run_queue.R` passes `--batch-size` on every slow row, so
  ## the flag meets the all_folds rule on real launches. all_folds has
  ## priority in the plan exactly as in `build_tasks()`: the IJ cell
  ## total sums a length-S influence vector per fold before squaring,
  ## and `run_task()` refuses a partial rep.
  bs <- lb_sweep_env$.lb_plan_batch_size
  spec <- resolve_model("sleep")
  ij <- list(config = list(cvbridge = list(ij_mcse = TRUE)))
  expect_equal(bs(spec, "cvbridge", 144L, 5L, ij), 144L)     # one task per rep
  expect_equal(bs(spec, "cvbridge", 144L, 5L, list()), 5L)   # no override
  ## `runtime$batch_size`, the sweep-wide default, cannot split it either.
  expect_equal(bs(spec, "cvbridge", 144L, NULL,
                  utils::modifyList(ij, list(batch_size = 5L))), 144L)
  ## An unknown fold count still plans one task per rep.
  expect_equal(bs(spec, "cvbridge", NA_integer_, 5L, ij), 1L)
  ## And the number the plan prints is the number the master dispatches.
  expect_equal(bs(spec, "cvbridge", 144L, 5L, ij),
               .lb_batch_size(spec, "cvbridge", 144L, 5L, ij))
})

test_that("the CPU-min claim is workers x cpus x walltime minutes", {
  a <- plan_args(c("--models", "sleep", "--methods", "psis", "--reps", "2"))
  p <- plan_of(a, fold_count = const_folds(180))
  ## sleep's registry resources: 16G / 12:00:00 / 4 cpus (RESOURCES_DEFAULT)
  expect_equal(p$time, "12:00:00")
  expect_equal(p$mem, "16G")
  expect_equal(p$cpus, 4L)
  expect_equal(p$walltime_min, 720)
  expect_equal(p$workers, 2L)                    # min(n_tasks, 150)
  expect_equal(p$claim_cpu_min, 2 * 4 * 720)
  expect_equal(p$claim_cpu_min, p$workers * p$cpus * p$walltime_min)

  b <- parse_args(c("--models", "sleep", "--methods", "psis", "--reps", "1000",
                    "--time", "04:00:00", "--cpus", "4"))
  q <- plan_of(b, fold_count = const_folds(180))
  expect_equal(q$workers, 150L)                  # the maximum worker count
  expect_equal(q$claim_cpu_min, 150 * 4 * 240)

  cc <- parse_args(c("--models", "sleep", "--methods", "psis", "--reps", "100",
                     "--workers", "50", "--time", "04:00:00"))
  expect_equal(plan_of(cc, fold_count = const_folds(180))$claim_cpu_min,
               50 * 4 * 240)
})

test_that("resources are the maximum over the selected cells", {
  a <- plan_args(c("--models", "sleep,voice", "--methods", "psis",
                   "--reps", "1"))
  p <- plan_of(a, fold_count = const_folds(10))
  ## voice: 32G / 24:00:00 / 4; sleep: 16G / 12:00:00 / 4
  expect_equal(p$time, "24:00:00")
  expect_equal(p$mem, "32G")
  expect_equal(p$job_name, "lb_sleepx2")
})

## ── 8. the reduced-rep rule ───────────────────────────────────────────

test_that("--reps below 100 is refused without --allow-reduced-reps", {
  ## A sweep with fewer than 100 reps needs the user's explicit
  ## permission. The CLI cannot ask, so it refuses. A banner warning is
  ## not enough: the user reads it after the allocation is spent.
  expect_error(parse_args(c("--models", "sleep", "--methods", "psis",
                            "--reps", "20")),
               "below the standard 100")
  expect_error(parse_args(c("--models", "sleep", "--methods", "psis",
                            "--reps", "99")),
               "--allow-reduced-reps")
  ## The refusal depends on the count only, and not on the site or the
  ## dry run. A dry run of a reduced-rep sweep is the command the user
  ## then launches, so it must fail the same way.
  expect_error(parse_args(c("--models", "sleep", "--methods", "psis",
                            "--reps", "20", "--dry-run", "--site", "local")),
               "below the standard 100")

  ## 100 is the standard and needs nothing.
  a <- parse_args(c("--models", "sleep", "--methods", "psis", "--reps", "100"))
  expect_equal(a$reps, 100L)
  expect_equal(a$reps_source, "flag")
  expect_false(a$allow_reduced_reps)
  expect_length(a$warnings, 0L)
  ## More than 100 is not a deviation either.
  expect_equal(parse_args(c("--models", "sleep", "--methods", "psis",
                            "--reps", "300"))$reps, 300L)
})

test_that("--allow-reduced-reps permits it and says so in the banner", {
  a <- parse_args(c("--models", "sleep", "--methods", "psis", "--reps", "20",
                    "--allow-reduced-reps"))
  expect_equal(a$reps, 20L)
  expect_true(a$allow_reduced_reps)
  expect_equal(a$reps_source, "flag")
  expect_length(a$warnings, 1L)
  expect_match(a$warnings, "below the standard 100")
})

test_that("--test carries its own rep count; a manifest row takes `reps`", {
  ## `--test` is one rep by definition, and needs no permission.
  a <- parse_args(c("--models", "sleep", "--methods", "psis", "--test"))
  expect_equal(a$reps, 1L)
  expect_equal(a$reps_source, "test")
  expect_length(a$warnings, 0L)

  skip_if_not(file.exists(MANIFEST))
  csv <- utils::read.csv(MANIFEST, stringsAsFactors = FALSE)
  ## A manifest row takes its `reps` column, which is the full count.
  d <- parse_args(c("--manifest-row", 1L), manifest_path = MANIFEST)
  expect_equal(d$reps_source, "row")
  expect_equal(d$reps, as.integer(csv$reps[1L]))
  expect_gte(d$reps, 100L)
  ## A smaller count for one row needs the explicit flags.
  expect_error(parse_args(c("--manifest-row", 1L, "--reps", "20"),
                          manifest_path = MANIFEST),
               "below the standard 100")
  e <- parse_args(c("--manifest-row", 1L, "--reps", "20",
                    "--allow-reduced-reps"), manifest_path = MANIFEST)
  expect_equal(e$reps, 20L)
  expect_equal(e$reps_source, "flag")
})

## ── 9. the exit status ────────────────────────────────────────────────

test_that("a partial sweep exits 2, a broken one exits 1", {
  ## The caller of a sweep is a shell script, and the status is all it
  ## can act on: 1 needs a diagnosis, 2 needs the same command again.
  ## `tools/cluster_runs_summary.sh` renders a 2 as FAIL(2).
  status <- lb_sweep_env$sweep_exit_status

  ## Complete.
  expect_equal(status(n_fail = 0L, n_done_total = 100L, n_missing = 0L), 0L)
  ## Partial: no failure, reps still missing.
  expect_equal(status(n_fail = 0L, n_done_total = 60L, n_missing = 40L), 2L)
  expect_equal(status(n_fail = 0L, n_done_total = 99L, n_missing = 1L), 2L)
  ## Broken has priority over partial: a failed task needs a diagnosis,
  ## not a resume.
  expect_equal(status(n_fail = 3L, n_done_total = 60L, n_missing = 40L), 1L)
  ## Nothing completed at all is broken, not partial.
  expect_equal(status(n_fail = 0L, n_done_total = 0L, n_missing = 100L), 1L)

  ## `--test` runs the first fold batch only, so its reps are missing by
  ## construction; there the schema report is the verdict.
  expect_equal(status(n_fail = 0L, n_done_total = 0L, n_missing = 1L,
                      test = TRUE, schema_ok = TRUE), 0L)
  expect_equal(status(n_fail = 0L, n_done_total = 0L, n_missing = 1L,
                      test = TRUE, schema_ok = FALSE), 1L)
  expect_equal(status(n_fail = 1L, n_done_total = 1L, n_missing = 0L,
                      test = TRUE, schema_ok = TRUE), 1L)
})

## ── 10. the reference walltime floor ──────────────────────────────────

test_that("a reference row at S = 16000 gets at least 24:00:00", {
  ## `sleep`'s registry `resources` time is 12:00:00, the 4000-draw
  ## figure. A reference row runs at the canonical S = 16000, and its
  ## per-task wall time scales with the draw count. The registry figure
  ## is then ~4x too small. A task that runs longer than the walltime of
  ## its daemon loses everything after its last fold checkpoint.
  a <- parse_args(c("--models", "sleep", "--methods", "reference"))
  expect_equal(a$S, 16000L)
  p <- plan_of(a, fold_count = const_folds(12))
  expect_equal(p$cells$sleep$S, 16000L)
  expect_equal(p$time, "24:00:00")
  expect_equal(p$walltime_min, 1440)
  expect_length(p$notes, 1L)
  expect_match(p$notes, "walltime raised 12:00:00 -> 24:00:00")
  ## The claim arithmetic follows the raised walltime, so the budget
  ## line in the banner is the one the cluster sees.
  expect_equal(p$claim_cpu_min, p$workers * p$cpus * 1440)

  ## A cell whose registry time is already 24:00:00 is not touched.
  b <- parse_args(c("--models", "voice", "--methods", "reference"))
  q <- plan_of(b, fold_count = const_folds(12))
  expect_equal(q$time, "24:00:00")
  expect_length(q$notes, 0L)

  ## An explicit --time is the user's decision and has priority, but a --time
  ## below the floor is called out in the banner.
  cc <- parse_args(c("--models", "sleep", "--methods", "reference",
                     "--time", "06:00:00"))
  r <- plan_of(cc, fold_count = const_folds(12))
  expect_equal(r$time, "06:00:00")
  expect_true(any(grepl("below the 24:00:00 floor", r$warnings)))
  expect_length(r$notes, 0L)

  ## Not a reference sweep, and a --test reference smoke test (S = 400):
  ## neither gets the floor.
  d <- plan_of(plan_args(c("--models", "sleep", "--methods", "psis",
                           "--reps", "2")),
               fold_count = const_folds(12))
  expect_equal(d$time, "12:00:00")
  e <- plan_of(parse_args(c("--models", "sleep", "--methods", "reference",
                            "--test")),
               fold_count = const_folds(12))
  expect_equal(e$time, "12:00:00")
})

## ── 11. --keep-ckpts and the inode budget ─────────────────────────────

test_that("--keep-ckpts is off by default", {
  ## Pruning during the sweep is the default. Without pruning, a sweep
  ## exhausts the scratch inode quota.
  a <- parse_args(c("--models", "sleep", "--methods", "psis"))
  expect_false(a$keep_ckpts)
  b <- parse_args(c("--models", "sleep", "--methods", "psis", "--keep-ckpts"))
  expect_true(b$keep_ckpts)
})

test_that("--keep-draws is off by default", {
  a <- parse_args(c("--models", "sleep", "--methods", "psis"))
  expect_false(a$keep_draws)
  b <- parse_args(c("--models", "sleep", "--methods", "psis", "--keep-draws"))
  expect_true(b$keep_draws)
})

test_that("lb_ckpt_inodes counts fold checkpoints and warns above the threshold", {
  count <- lb_sweep_env$lb_ckpt_inodes
  d <- withr::local_tempdir()
  expect_equal(count(d)$n, 0L)
  expect_equal(count(file.path(d, "absent"))$n, 0L)

  ## The layout `R/io.R::fold_ckpt_path()` writes.
  ck <- file.path(d, "sleep", "S4000", "sleep_rep001_folds")
  dir.create(ck, recursive = TRUE)
  for (f in 1:5) saveRDS(1, file.path(ck, sprintf("fold%04d.rds", f)))
  ## An assembled per-rep file and an IJ sidecar are not checkpoints.
  saveRDS(1, file.path(d, "sleep", "S4000", "sleep_rep001.rds"))
  saveRDS(1, file.path(d, "sleep", "S4000", "sleep_rep001_ij.rds"))
  expect_equal(count(d)$n, 5L)

  expect_false(count(d)$warn)
  expect_true(count(d, warn_at = 4L)$warn)
  expect_equal(count(d, warn_at = 4L)$warn_at, 4L)
})

## ── 12. the Makefile storage target ───────────────────────────────────

test_that("make -n setup-remote prints the intended remote commands", {
  ## `setup-remote` moves the sweep storage from /home to /scratch,
  ## because /home has a small byte and inode quota. The test suite never
  ## runs it. The tests check
  ## that the recipe exists, that it is one readable ssh script, and
  ## that it refuses to move data that it does not recognize.
  skip_if_not(nzchar(Sys.which("make")), "make not available")
  root <- testthat::test_path("..", "..")
  skip_if_not(file.exists(file.path(root, "Makefile")))
  out <- suppressWarnings(system2("make", c("-C", root, "-n", "setup-remote"),
                                  stdout = TRUE, stderr = TRUE))
  txt <- paste(out, collapse = "\n")
  expect_true(grepl("mkdir -p /scratch/$USER/loobench/refs_loobench", txt,
                    fixed = TRUE))
  expect_true(grepl("ln -s \"$DST\" \"$SRC\"", txt, fixed = TRUE))
  expect_true(grepl("REFUSED", txt, fixed = TRUE))
  ## It never deletes: the refusal path prints an rsync/verify sequence
  ## for the user, and the success path moves and then rmdir's.
  expect_false(grepl("rm -rf \"$SRC\"", txt, fixed = TRUE))
  expect_true(grepl("rmdir \"$SRC\"", txt, fixed = TRUE))
})

test_that("make deploy cannot delete the refs symlink", {
  ## An rsync --exclude is also a receiver-side protect rule, so
  ## --delete skips excluded paths. Only --delete-excluded would remove
  ## them, and it is not used.
  skip_if_not(nzchar(Sys.which("make")), "make not available")
  root <- testthat::test_path("..", "..")
  skip_if_not(file.exists(file.path(root, "Makefile")))
  out <- suppressWarnings(system2("make", c("-C", root, "-n", "deploy"),
                                  stdout = TRUE, stderr = TRUE))
  rsync <- grep("^rsync ", out, value = TRUE)
  expect_length(rsync, 1L)
  expect_true(grepl("--delete", rsync, fixed = TRUE))
  expect_true(grepl("--exclude refs_loobench", rsync, fixed = TRUE))
  expect_false(grepl("--delete-excluded", rsync, fixed = TRUE))
})

## ── 13. --ij-mcse ─────────────────────────────────────────────────────
##
## The switch is the whole IJ-MCSE mechanism on the CLI side: it turns
## into `runtime$config$cvbridge$ij_mcse = TRUE`, which the master reads
## in `.lb_batch_size()` and the daemon reads in `.lb_task_entries()`.
## The tests below check the three steps separately (flag -> args,
## args -> config patch, config patch -> one task per rep) and then the
## chain end to end. A break in any one step gives a sweep that
## dispatches eight tasks per rep, and `run_task()` refuses each of
## these tasks.

test_that("--config parses method settings and rejects unknown ids and keys", {
  pc <- lb_sweep_env$lb_parse_config
  expect_null(pc(NULL))
  expect_null(pc(NA_character_))
  cfg <- pc("brute_mm.bias_gate=-Inf,brute_mm.k_gate=-Inf")
  expect_identical(cfg, list(brute_mm = list(bias_gate = -Inf, k_gate = -Inf)))
  expect_identical(pc("cvbridge.ij_mcse=TRUE")$cvbridge$ij_mcse, TRUE)
  expect_error(pc("no_such_method.k_gate=1"), "unknown method id")
  expect_error(pc("brute_mm.k_gat=1"), "has no config key")
  expect_error(pc("brute_mm=1"), "is not <method>.<key>=<value>")
  expect_identical(lb_sweep_env$lb_config_label(cfg),
                   "brute_mm.bias_gate=-Inf,brute_mm.k_gate=-Inf")
  expect_identical(lb_sweep_env$lb_config_label(NULL), "-")

  a <- parse_args(c("--models", "sleep_group", "--methods", "brute_mm",
                    "--config", "brute_mm.bias_gate=-Inf,brute_mm.k_gate=-Inf",
                    "--ij-mcse"))
  expect_identical(a$config$brute_mm$k_gate, -Inf)
  ## `--ij-mcse` is added to the same list without dropping the override.
  merged <- lb_sweep_env$lb_ij_config(a$config, a$ij_mcse)
  expect_identical(merged$brute_mm$bias_gate, -Inf)
  expect_true(merged$cvbridge$ij_mcse)
  ## The worker merges the patch into the registry config.
  ent <- .lb_task_entries("brute_mm", list(config = a$config))
  expect_identical(ent$brute_mm$config$k_gate, -Inf)
  expect_identical(ent$brute_mm$config$loo_kf,
                   METHOD_REGISTRY$brute_mm$config$loo_kf)
})

test_that("--ij-mcse sets the flag and the cvbridge config patch", {
  a <- plan_args(c("--models", "sleep", "--methods", "cvbridge", "--reps", "2",
                   "--ij-mcse"))
  expect_true(a$ij_mcse)
  expect_true("--ij-mcse" %in% a$argv)
  ## Off by default: the registry value of cvbridge$ij_mcse is FALSE.
  b <- plan_args(c("--models", "sleep", "--methods", "cvbridge", "--reps", "2"))
  expect_false(b$ij_mcse)

  cfg <- lb_sweep_env$lb_ij_config(NULL, a$ij_mcse)
  expect_true(isTRUE(cfg$cvbridge$ij_mcse))
  ## It merges: an existing patch of the same method keeps its keys.
  merged <- lb_sweep_env$lb_ij_config(list(cvbridge = list(mcse_gate = 0.5),
                                           psis = list(k_hat = 0.7)), TRUE)
  expect_true(isTRUE(merged$cvbridge$ij_mcse))
  expect_equal(merged$cvbridge$mcse_gate, 0.5)
  expect_equal(merged$psis$k_hat, 0.7)
  ## With the switch off the config is returned untouched, so a sweep
  ## without the flag carries no method parameter.
  expect_null(lb_sweep_env$lb_ij_config(NULL, FALSE))
})

test_that("--ij-mcse plans one task per rep and ignores --batch-size", {
  a <- plan_args(c("--models", "sleep", "--methods", "cvbridge", "--reps", "2",
                   "--ij-mcse"))
  p <- plan_of(a, fold_count = const_folds(144))
  expect_equal(p$cells$sleep$batch_size, 144L)
  expect_equal(p$cells$sleep$n_batches, 1L)
  expect_equal(p$n_tasks, 2L)
  ## An explicit --batch-size has lower priority, in the plan as in the
  ## master: a split rep sums the IJ influence vector over part of the
  ## folds and gives a plausible but wrong number without an error.
  b <- plan_args(c("--models", "sleep", "--methods", "cvbridge", "--reps", "2",
                   "--ij-mcse", "--batch-size", "5"))
  pb <- plan_of(b, fold_count = const_folds(144))
  expect_equal(pb$cells$sleep$batch_size, 144L)
  expect_equal(pb$n_tasks, 2L)
  ## Without the switch the same command is eight tasks per rep
  ## (ceiling(144 / 8) = 18 folds each), so 16 tasks for two reps.
  c0 <- plan_args(c("--models", "sleep", "--methods", "cvbridge", "--reps", "2"))
  p0 <- plan_of(c0, fold_count = const_folds(144))
  expect_equal(p0$cells$sleep$batch_size, 18L)
  expect_equal(p0$n_tasks, 16L)
})

test_that("the CLI config patch gives build_tasks one task per rep", {
  ## End to end: flag -> parse_sweep_args -> lb_ij_config ->
  ## runtime$config -> build_tasks. This is the chain `exec/run_sweep.R`
  ## builds in `runtime_common`. The master must see the same tasks as
  ## the plan printed.
  d <- withr::local_tempdir()
  a <- plan_args(c("--models", "sleep", "--methods", "cvbridge", "--reps", "2",
                   "--ij-mcse", "--batch-size", "5"))
  runtime <- list(batch_size = a$batch_size,
                  config = lb_sweep_env$lb_ij_config(NULL, a$ij_mcse))
  tasks <- build_tasks("sleep", "cvbridge", reps = 2,
                       batch_size = a$batch_size, root = d, S = 400,
                       runtime = runtime)
  expect_equal(nrow(tasks), 2L)                       # one task per rep
  expect_equal(unique(lengths(tasks$fold_set)), 144L) # every fold in it
  expect_equal(tasks$rep_id, 1:2)
})

test_that("--manifest-row K turns --ij-mcse on for the IJ rows only", {
  skip_if_not(file.exists(MANIFEST))
  csv <- utils::read.csv(MANIFEST, stringsAsFactors = FALSE)
  expect_true("ij_mcse" %in% names(csv))
  expect_type(csv$ij_mcse, "logical")

  k_ij <- which(csv$ij_mcse)[1L]
  a <- parse_args(c("--manifest-row", k_ij), manifest_path = MANIFEST)
  expect_true(a$ij_mcse)
  expect_equal(a$methods, "cvbridge")
  expect_length(a$warnings, 0L)

  ## Every IJ row of the manifest, and no other row.
  ij_rows <- which(csv$ij_mcse)
  expect_length(ij_rows, 24L)
  on <- vapply(ij_rows, function(k)
    parse_args(c("--manifest-row", k), manifest_path = MANIFEST)$ij_mcse,
    logical(1))
  expect_true(all(on))
  ## The pupil_sigma_group reference row runs `cvbridge_marg`, not
  ## `cvbridge`, and is not an IJ row.
  k_ref <- which(csv$cell == "pupil_sigma_group" & csv$tag == "ref" &
                   csv$S == 16000)
  expect_length(k_ref, 1L)
  expect_false(csv$ij_mcse[k_ref])
  expect_false(parse_args(c("--manifest-row", k_ref),
                          manifest_path = MANIFEST)$ij_mcse)

  ## The switch still works on a row that does not ask for it.
  b <- parse_args(c("--manifest-row", k_ref, "--ij-mcse"),
                  manifest_path = MANIFEST)
  expect_true(b$ij_mcse)
})

test_that("a manifest without the ij_mcse column warns, and does not lie", {
  ## A queue refuses such a manifest; the sweep CLI cannot, because
  ## `--manifest-row` may point at a hand-written file. It says so
  ## instead of reporting `ij_mcse = FALSE` as a fact.
  skip_if_not(file.exists(MANIFEST))
  csv <- utils::read.csv(MANIFEST, stringsAsFactors = FALSE)
  k_ij <- which(csv$ij_mcse)[1L]
  old <- file.path(withr::local_tempdir(), "sweeps_old.csv")
  utils::write.csv(csv[, setdiff(names(csv), "ij_mcse")], old,
                   row.names = FALSE)
  a <- parse_args(c("--manifest-row", k_ij), manifest_path = old)
  expect_false(a$ij_mcse)
  expect_length(a$warnings, 1L)
  expect_match(a$warnings, "ij_mcse column")
  expect_match(a$warnings, "--ij-mcse explicitly", fixed = TRUE)
})

test_that("--manifest-row takes sig_figs from the row; the flag takes precedence", {
  skip_if_not(file.exists(MANIFEST))
  csv <- utils::read.csv(MANIFEST, stringsAsFactors = FALSE)
  k <- which(csv$cell == "pupil_group" & csv$tag == "intmm")
  expect_length(k, 1L)
  expect_equal(parse_args(c("--manifest-row", k), manifest_path = MANIFEST)$sig_figs, 18L)
  expect_equal(parse_args(c("--manifest-row", k, "--sig-figs", "12"),
                          manifest_path = MANIFEST)$sig_figs, 12L)
  ## A row without a value leaves the precision absent.
  k0 <- which(csv$cell == "sleep" & csv$S == 16000L)[1L]
  expect_true(is.na(parse_args(c("--manifest-row", k0), manifest_path = MANIFEST)$sig_figs))
  ## A manifest without the column gives absent, with no warning.
  old <- file.path(withr::local_tempdir(), "sweeps_old.csv")
  utils::write.csv(csv[, setdiff(names(csv), "sig_figs")], old, row.names = FALSE)
  a <- parse_args(c("--manifest-row", k), manifest_path = old)
  expect_true(is.na(a$sig_figs))
  expect_length(a$warnings, 0L)
})

## ── 14. --sig-figs ────────────────────────────────────────────────────
##
## The CSV precision of a fit changes the draws that every estimator
## reads. At the CmdStan default of 8, a draw round-trips through
## `unconstrain_draws()` with ~1e-8 error. Every fold of a rep bridges
## against the same full-data draws, so the folds share that error and
## it adds linearly to the per-rep cell total. The flag is
## absent by default: without it, the sampler settings do not change.
##
## The path from the flag to `model$sample()` has no `R/` edit in it:
##
##   parse_sweep_args()        -> args$sig_figs
##   lb_sampling_override()    -> runtime$sampling
##   R/master.R:845            run_task_on_daemon() prefers runtime$sampling
##   R/worker.R:536            run_task() -> ad$fit_full(sampling = )
##   R/fit.R:219               fit_one_target() -> args$sig_figs
##   R/fit.R:223               do.call(model$sample, args)

test_that("--sig-figs is absent by default and parsed when given", {
  a <- parse_args(c("--models", "sleep", "--methods", "psis"))
  expect_true(is.na(a$sig_figs))
  expect_type(a$sig_figs, "integer")

  b <- parse_args(c("--models", "sleep", "--methods", "psis", "--sig-figs", "10"))
  expect_equal(b$sig_figs, 10L)
  expect_length(b$warnings, 0L)
  ## `--flag=value` is the same thing here as everywhere else.
  expect_equal(parse_args(c("--models", "sleep", "--methods", "psis",
                            "--sig-figs=18"))$sig_figs, 18L)

  ## Outside the CmdStan range, and a non-integer: refused on the master,
  ## not by `$sample()` on a daemon three hours later.
  expect_error(parse_args(c("--models", "sleep", "--methods", "psis",
                            "--sig-figs", "19")),
               "outside the CmdStan range")
  expect_error(parse_args(c("--models", "sleep", "--methods", "psis",
                            "--sig-figs", "0")),
               "outside the CmdStan range")
  expect_error(parse_args(c("--models", "sleep", "--methods", "psis",
                            "--sig-figs", "six")),
               "must be an integer")
  expect_error(parse_args(c("--models", "sleep", "--methods", "psis",
                            "--sig-figs")),
               "needs a value")
})

test_that("--sig-figs overrides the sampler list, and its absence does not", {
  override <- lb_sweep_env$lb_sampling_override

  ## Absent: NULL, which is what makes `run_task_on_daemon()` keep
  ## resolving `sampling_for(cell, runtime$S)` per cell.
  expect_null(override("sleep", 4000L, NA_integer_))

  ## Given: the cell's own resolved list, with sig_figs added and
  ## nothing else touched.
  base <- sampling_for("sleep", S = 4000L)
  s <- override("sleep", 4000L, 10L)
  expect_equal(s$sig_figs, 10L)
  expect_equal(s$chains, base$chains)
  expect_equal(s$iter_sampling, base$iter_sampling)
  expect_equal(s$adapt_delta, base$adapt_delta)
  expect_equal(s[setdiff(names(base), "sig_figs")],
               base[setdiff(names(base), "sig_figs")])

  ## A cell whose registry declares its own sig_figs is overridden, not
  ## merged: the flag is the sweep-wide decision.
  r2d2 <- sampling_for("student_r2d2", S = 4000L)
  expect_equal(r2d2$sig_figs, 18L)
  expect_equal(override("student_r2d2", 4000L, 6L)$sig_figs, 6L)

  ## One cell per group is required: a sampler list is a per-cell object.
  expect_error(override(NA_character_, 4000L, 10L), "one cell per dispatch")
})

test_that("--sig-figs makes the dispatch groups per cell", {
  keys <- lb_sweep_env$lb_dispatch_keys
  parts <- lb_sweep_env$lb_dispatch_key_parts
  S_of <- c(sleep = 16000L, voice = 16000L)
  cells <- c("sleep", "voice", "sleep")

  ## Without the flag: one group per S.
  expect_equal(keys(cells, S_of, NA_integer_), c("16000", "16000", "16000"))
  expect_length(unique(keys(cells, S_of, NA_integer_)), 1L)
  expect_equal(parts("16000")$S, 16000L)
  expect_true(is.na(parts("16000")$cell))

  ## With it: one group per (S, cell), because the master then sends a
  ## ready per-cell sampler list.
  k <- keys(cells, S_of, 10L)
  expect_equal(k, c("16000|sleep", "16000|voice", "16000|sleep"))
  expect_length(unique(k), 2L)
  expect_equal(parts(k[[2L]])$S, 16000L)
  expect_equal(parts(k[[2L]])$cell, "voice")
})

test_that("the banner S of a reference plan is the reference S of the cells", {
  banner <- lb_sweep_env$lb_sweep_banner_lines
  a <- plan_args(c("--models", "sleep", "--methods", "reference", "--reps", "2"))
  p <- plan_of(a, fold_count = const_folds(180))
  expect_equal(p$cells$sleep$S, 16000L)
  expect_true(any(grepl("^  S = 16000$", banner(a, p))))
  b <- plan_args(c("--models", "sleep", "--methods", "psis", "--reps", "2"))
  expect_true(any(grepl("^  S = 4000$", banner(b, plan_of(b, fold_count = const_folds(180))))))
})

test_that("the banner and the sweep manifest carry sig_figs", {
  label <- lb_sweep_env$lb_sig_figs_label
  banner <- lb_sweep_env$lb_sweep_banner_lines
  entry <- lb_sweep_env$lb_sweep_manifest_entry
  expect_equal(label(NA_integer_), "-")
  expect_equal(label(10L), "10")

  ## Absent: the banner says "-" and the manifest records NULL (written
  ## as `null`), so neither claims a precision the sweep did not set.
  a <- parse_args(c("--models", "sleep", "--methods", "psis"))
  pa <- plan_of(a, fold_count = const_folds(180))
  la <- banner(a, pa)
  expect_true(any(grepl("^  sig_figs = -$", la)))
  ea <- entry(a, pa, pa$cells$sleep, pa$rep_ids)
  expect_true("sig_figs" %in% names(ea))
  expect_null(ea$sig_figs)

  ## Given: both carry the number.
  b <- parse_args(c("--models", "sleep", "--methods", "psis",
                    "--sig-figs", "10"))
  pb <- plan_of(b, fold_count = const_folds(180))
  lb <- banner(b, pb)
  expect_true(any(grepl("^  sig_figs = 10$", lb)))
  eb <- entry(b, pb, pb$cells$sleep, pb$rep_ids)
  expect_equal(eb$sig_figs, 10L)
  expect_true("--sig-figs" %in% b$argv)

  ## The banner is the interface `tools/cluster_runs_summary.sh::cfg_of()`
  ## parses, so the other keys must not change.
  for (key in c("models", "methods", "S", "reps", "root", "site", "workers",
                "job_name", "tasks", "ij_mcse"))
    expect_true(any(grepl(sprintf("^  %s = ", key), lb)),
                info = sprintf("banner key %s", key))
  ## `cfg_of()` greps `key = value`; `sig_figs` must not be mistaken for
  ## the `S` line, and `S` must still resolve to the draw count.
  s_line <- grep("^  S = ", lb, value = TRUE)
  expect_length(s_line, 1L)
  expect_equal(sub("^  S = ", "", s_line), "4000")

  ## The manifest carries every other field too.
  for (key in c("cells", "methods", "S", "reps", "root", "site", "tag",
                "workers", "batch_size", "n_folds", "tasks", "time", "mem",
                "cpus", "job_name", "claim_cpu_min", "test", "dry_run",
                "cmdstan", "argv"))
    expect_true(key %in% names(eb), info = sprintf("manifest key %s", key))
  expect_equal(eb$cells, "sleep")
  expect_equal(eb$S, 4000L)
})

## ── 15. plan_sweep against the real cell data ─────────────────────────

test_that("the default fold count comes from the cell data", {
  data_file <- testthat::test_path("..", "..", "inst", "extdata",
                                   "sleep_brms.rds")
  skip_if_not(file.exists(data_file))
  ## sleep is a LOO cell, so one fold per row of the shipped data frame.
  expected <- nrow(readRDS(data_file)$data)
  withr::with_options(list(loobench.root = testthat::test_path("..", "..")), {
    a <- plan_args(c("--models", "sleep", "--methods", "psis", "--reps", "2"))
    p <- plan_of(a)
    expect_equal(p$cells$sleep$n_folds, as.integer(expected))
    expect_equal(p$cells$sleep$batch_size, as.integer(expected))
    expect_equal(p$n_tasks, 2L)
  })
})

## ── 15b. the sweep body returns a result ──────────────────────────────

test_that("a dry run of the sweep body returns a result and writes only the manifest", {
  a <- parse_args(c("--models", "sleep", "--methods", "psis", "--reps", "2",
                    "--allow-reduced-reps", "--site", "local", "--dry-run"))
  out <- capture.output(res <- lb_sweep_env$.lb_run_sweep_args(a, pkg_dir = "."))
  expect_s3_class(res, "lb_sweep_result")
  expect_identical(res$status, "dry run")
  expect_identical(res$exit_status, 0L)
  expect_identical(res$cells$cell, "sleep")
  expect_true(startsWith(res$cells$dir, file.path(tempdir(), "lb_dry_run")))
  expect_true(file.exists(file.path(res$cells$dir, "_sweep_manifest.json")))
  expect_true(any(grepl("nothing was dispatched", out, fixed = TRUE)))
})

test_that("a dry run counts the reps on disk and writes nothing in the real root", {
  root <- withr::local_tempdir()
  a <- parse_args(c("--models", "sleep", "--methods", "psis", "--S", "400",
                    "--reps", "2", "--allow-reduced-reps", "--site", "local",
                    "--root", root, "--dry-run"))
  p <- plan_of(a)
  cl <- p$cells$sleep
  d <- resume_dir_for(cl$spec, cl$S, a$tag, root = root)
  dir.create(d, recursive = TRUE)
  write_sweep_manifest(d, lb_sweep_manifest_entry(a, p, cl, 1:2))
  ## One finished rep with the full schema of the methods.
  cols <- schema_for("psis")
  nf <- as.integer(cl$n_folds)
  done <- as.data.frame(stats::setNames(rep(list(rep(0, nf)), length(cols)),
                                        cols))
  done$fold <- seq_len(nf)
  saveRDS(done, per_rep_path(d, cl$spec, 1L))
  before <- sort(list.files(d))

  out <- capture.output(res <- lb_sweep_env$.lb_run_sweep_args(a, pkg_dir = "."))
  expect_identical(res$status, "dry run")
  ## The dry run plans against the real root: rep 1 is done, so one task
  ## of the two planned is left.
  expect_true(any(grepl("tasks to run: 1 (planned 2", out, fixed = TRUE)),
              info = paste(out, collapse = "\n"))
  ## It writes only into its temporary root.
  expect_identical(sort(list.files(d)), before)
  expect_true(startsWith(res$cells$dir, file.path(tempdir(), "lb_dry_run")))
})

## ── 16. a launch that would mix two column sets ───────────────────────

test_that("a launch that adds reps next to done files of another column set stops", {
  mixed_msg <- lb_sweep_env$lb_mixed_schema_msg
  d <- withr::local_tempdir()
  spec <- resolve_model("sleep")
  cols <- schema_for("psis")
  mk <- function(cc, n = 3L) {
    x <- as.data.frame(stats::setNames(rep(list(rep(0, n)), length(cc)), cc))
    x$fold <- seq_len(n)
    x
  }
  ## Two done reps without a diagnostic column that `psis` declares.
  diag <- grep("^bias_jensen_", cols, value = TRUE)
  expect_true(length(diag) > 0L)
  for (r in 1:2) saveRDS(mk(setdiff(cols, diag)), per_rep_path(d, spec, r))

  m <- mixed_msg("sleep", d, cols, 3L, n_todo = 98L)
  expect_type(m, "character")
  expect_match(m, "2 per-rep file(s)", fixed = TRUE)
  expect_match(m, diag[[1L]], fixed = TRUE)
  expect_match(m, "computes 98 more rep(s)", fixed = TRUE)
  expect_match(m, "--tag", fixed = TRUE)

  ## A complete arm: the launch computes nothing, so it does not stop.
  expect_null(mixed_msg("sleep", d, cols, 3L, n_todo = 0L))

  ## One column set: no stop.
  d2 <- withr::local_tempdir()
  for (r in 1:2) saveRDS(mk(cols), per_rep_path(d2, spec, r))
  expect_null(mixed_msg("sleep", d2, cols, 3L, n_todo = 98L))

  ## A file that is not done (too short) is recomputed, not mixed in.
  saveRDS(mk(setdiff(cols, diag), n = 2L), per_rep_path(d2, spec, 3L))
  expect_null(mixed_msg("sleep", d2, cols, 3L, n_todo = 98L))

  ## The IJ sidecar is not a per-rep file.
  saveRDS(list(x = 1), file.path(d2, "sleep_rep001_ij.rds"))
  expect_null(mixed_msg("sleep", d2, cols, 3L, n_todo = 98L))
})

## ── 17. --methods-file ────────────────────────────────────────────────
##
## The flag reads a methods file (`read_methods()`) and registers its
## methods before the parser runs, because the parser resolves the ids of
## `--methods` and parses `--config <id>.<key>=<value>` against the
## method set of this process. The flag registers; `--methods` selects.
## `lb_methods_file_arg()` then sets the two fields that `run_sweep()`
## sets, so the script and the R call write the same sweep manifest,
## send the same task runtime to the daemons and run the same resume
## check.
## (`IS_RAW` and `local_methods_file()` are in `helper-user-methods.R`.)

## The example method with one config key, so `--config` has a key to
## patch.
IS_RAW_CONFIG <- sub(
  'needs = "log_lik", flag = "k_is_raw",',
  'needs = "log_lik", flag = "k_is_raw", config = list(scale = 1),',
  IS_RAW, fixed = TRUE)

test_that("--methods-file registers the methods before --methods and --config", {
  f <- local_methods_file(IS_RAW_CONFIG)
  old <- .lb_user_methods()
  withr::defer(.lb_pop_methods(old))
  reg <- lb_sweep_env$lb_register_methods_arg

  ## No flag: no file is read and nothing is registered.
  expect_identical(reg(c("--models", "sleep", "--methods", "psis")), list())
  expect_identical(.lb_user_methods(), list())
  ## Without the registration the parser does not know the id, so the
  ## config patch works only in this order.
  expect_error(parse_args(c("--models", "sleep", "--methods", "psis,is_raw",
                            "--config", "is_raw.scale=2")),
               "unknown method id")

  argv <- c("--methods-file", f, "--models", "sleep", "--methods", "psis,is_raw",
            "--config", "is_raw.scale=2", "--reps", "2", "--allow-reduced-reps")
  invisible(capture.output(um <- reg(argv)))
  expect_identical(names(um), "is_raw")
  expect_identical(attr(um, "file"), normalizePath(f))
  expect_identical(.lb_find_method("is_raw"), um$is_raw)

  a <- parse_args(argv)
  expect_identical(a$methods, c("psis", "is_raw"))
  expect_identical(a$config, list(is_raw = list(scale = 2)))
  ## The parser records the path and leaves the entries to the caller.
  expect_identical(a$methods_file, f)
  expect_identical(a$user_methods, list())

  ## The caller's step: the entries and the absolute path of the file.
  b <- lb_sweep_env$lb_methods_file_arg(a, um)
  expect_identical(b$methods_file, normalizePath(f))
  expect_identical(names(b$user_methods), "is_raw")
  ## An argument list without a methods file is unchanged.
  c0 <- parse_args(c("--models", "sleep", "--methods", "psis"))
  expect_identical(lb_sweep_env$lb_methods_file_arg(c0), c0)

  ## So the manifest record of the script is the record of the R call.
  rec <- lb_sweep_env$lb_sweep_user_methods(b$user_methods, c("psis", "is_raw"))
  expect_identical(names(rec), "is_raw")
  expect_identical(rec$is_raw$file, normalizePath(f))
  expect_identical(rec$is_raw$estimate_md5, .lb_method_md5(um$is_raw))

  ## The plan runs the user method next to psis on the cell.
  p <- plan_of(b, fold_count = const_folds(4))
  expect_identical(p$cells$sleep$methods, c("psis", "is_raw"))
  expect_true(any(grepl("psis,is_raw", lb_sweep_banner_lines(b, p), fixed = TRUE)))
})

test_that("--methods-file names the file in an error, and registers nothing", {
  reg <- lb_sweep_env$lb_register_methods_arg
  old <- .lb_user_methods()
  withr::defer(.lb_pop_methods(old))
  expect_error(reg(c("--models", "sleep", "--methods-file", "/no/such/file.R")),
               "methods file not found: /no/such/file.R", fixed = TRUE)
  expect_error(reg(c("--models", "sleep", "--methods-file")), "needs a value")
  bad <- local_methods_file("x <- 1")
  expect_error(reg(c("--methods-file", bad)), "must assign a list", fixed = TRUE)
  expect_identical(.lb_user_methods(), list())
})

## ── 18. flag forms that do not state one request ──────────────────────
##
## Each case below stops with a message or gives one request: a decimal
## rep count, a flag given twice, a switch in the place of a value, a
## repeated cell id, and `--workers 0`.

test_that("an integer flag takes digits only", {
  expect_error(parse_args(c("--models", "sleep", "--methods", "psis",
                            "--reps", "1.5")),
               "must be an integer")
  expect_error(parse_args(c("--models", "sleep", "--methods", "psis",
                            "--reps", "-5")),
               "must be an integer")
  expect_error(parse_args(c("--models", "sleep", "--methods", "psis",
                            "--S", "4e3")),
               "must be an integer")
  ## Surrounding space is still accepted.
  expect_equal(parse_args(c("--models", "sleep", "--methods", "psis",
                            "--reps", " 100 "))$reps, 100L)
})

test_that("a flag given twice is an error", {
  ## `--methods psis --methods mixis` ran psis alone.
  expect_error(parse_args(c("--models", "sleep", "--methods", "psis",
                            "--methods", "mixis")),
               "more than once")
  expect_error(parse_args(c("--models", "sleep", "--methods", "psis",
                            "--test", "--test")),
               "more than once")
  ## A repeated --config names the one-list form in the message.
  expect_error(parse_args(c("--models", "sleep", "--methods", "psis_mm",
                            "--config", "psis_mm.tail_reff=ess",
                            "--config", "psis_mm.k_threshold=0.5")),
               "one comma list")
})

test_that("a value that is a flag is an error", {
  ## `--time --test` took "--test" as the walltime and still turned the
  ## switch on.
  expect_error(parse_args(c("--models", "sleep", "--methods", "psis",
                            "--time", "--test")),
               "needs a value")
  expect_error(parse_args(c("--models", "sleep", "--methods", "psis",
                            "--tag", "--dry-run")),
               "needs a value")
  ## A value that holds a `-` is not a flag.
  expect_equal(parse_args(c("--models", "sleep", "--methods", "psis",
                            "--tag", "a-b"))$tag, "a-b")
})

test_that("a repeated cell or method id gives one cell", {
  a <- parse_args(c("--models", "sleep,sleep", "--methods", "psis,psis,mixis"))
  expect_equal(a$models, "sleep")
  expect_equal(a$methods, c("psis", "mixis"))
})

test_that("--workers, --batch-size and --cpus must be one or more", {
  for (f in c("--workers", "--batch-size", "--cpus"))
    expect_error(parse_args(c("--models", "sleep", "--methods", "psis", f, "0")),
                 "at least 1")
  a <- parse_args(c("--models", "sleep", "--methods", "psis", "--workers", "1",
                    "--batch-size", "2", "--cpus", "4"))
  expect_equal(c(a$workers, a$batch_size, a$cpus), c(1L, 2L, 4L))
})

test_that("a proposal retry count outside the seed layout stops the launch", {
  ## `mlbridge_marg` takes one proposal seed per try
  ## (`.lb_es_proposal_seed()`), and the layout holds
  ## LB_PROPOSAL_MAX_TRY slots per stream. A larger count stopped inside
  ## the task, after every fit of that fold.
  chk <- lb_sweep_env$lb_check_config
  expect_error(chk(list(mlbridge_marg = list(n_try_full = 5L))), "1:4")
  expect_error(chk(list(mlbridge_marg = list(n_try_fold = 0L))), "1:4")
  expect_error(chk(list(mlbridge_marg = list(n_try_full = 2.5))), "1:4")
  ok <- list(mlbridge_marg = list(n_try_full = 4L, n_try_fold = 1L))
  expect_identical(chk(ok), ok)
  ## The retry count of a method that refits instead of bridging is a
  ## fit retry and keeps its own range.
  other <- list(cvbridge_marg = list(n_try_fold = 6L))
  expect_identical(chk(other), other)
})

test_that("a plan of a cell without data warns once per cell", {
  a <- plan_args(c("--models", "sleep,roaches", "--methods", "psis",
                   "--reps", "2"))
  p <- plan_of(a, fold_count = function(spec) NA_integer_)
  expect_length(p$warnings, 2L)
  expect_match(p$warnings[[1L]], "fold count unknown", fixed = TRUE)
  expect_match(p$warnings[[2L]], "roaches", fixed = TRUE)
  expect_equal(unname(vapply(p$cells, function(cl) cl$tasks, integer(1))),
               c(2L, 2L))
})

test_that("run_sweep.R --dry-run plans a user method of a methods file", {
  skip_if_not(nzchar(Sys.which("Rscript")), "Rscript not available")
  root <- testthat::test_path("..", "..")
  skip_if_not(file.exists(file.path(root, "exec", "run_sweep.R")))
  f <- local_methods_file(IS_RAW)
  ## An empty results root: the dry run reads the root for the resume
  ## checks, and writes its manifest into a temporary tree.
  refs <- withr::local_tempdir()
  withr::local_dir(root)
  out <- suppressWarnings(system2(
    "Rscript", c("exec/run_sweep.R", "--models", "sleep",
                 "--methods", "psis,is_raw", "--methods-file", f,
                 "--S", "400", "--reps", "2", "--allow-reduced-reps",
                 "--dry-run", "--site", "local", "--root", refs),
    stdout = TRUE, stderr = TRUE))
  txt <- paste(out, collapse = "\n")
  expect_identical(attr(out, "status") %||% 0L, 0L, info = txt)
  expect_true(grepl(sprintf("methods file %s: 1 method(s): is_raw", normalizePath(f)),
                    txt, fixed = TRUE))
  expect_true(grepl("methods = psis,is_raw", txt, fixed = TRUE))
  expect_true(grepl("nothing was dispatched", txt, fixed = TRUE))
})
