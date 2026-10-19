#!/usr/bin/env Rscript
## probe_harness.R --- find why `run_sweep.R --test --site local` is ~12x
## slower per fold than a direct run_task().
##
## The ij smoke test of `sleep` (S = 400, `cvbridge` + IJ) takes ~2 min per
## fold inside `exec/sweep_test.sbatch` (master + mirai local daemon +
## 4 chains in one 4-cpu job) and ~10 s per fold when Rscript calls
## `run_task()` directly in the same kind of compute-node sbatch job.
## Four variants on one node:
##
##   A  direct run_task(), folds 1:3                       (baseline)
##   B  the same run_task() inside one mirai local daemon; the daemon
##      reports its thread env, detectCores(), and mc.cores
##   C  as B, with the thread env vars re-exported inside the daemon
##   D  the sweep harness: `run_sweep.R --models sleep --methods cvbridge
##      --test --site local --batch-size 3`, folds timed from the
##      checkpoint mtimes
##
## Each variant uses its own out_dir so nothing resumes. The per-fold wall
## time is read from `run_task()`'s "[task] ... N s" lines (A, B, C) and
## from the fold checkpoint mtimes (all variants). Output: one markdown
## table on stdout. Runs on Cluster through `exec/probe_harness.sbatch`.

options(loobench.root = ".")
suppressPackageStartupMessages(devtools::load_all(".", quiet = TRUE))
lb_load_dev_deps()

CELL  <- "sleep"
S     <- 400L
FOLDS <- 1:3
ROOT  <- file.path("refs_loobench", "_probe", "harness")
unlink(ROOT, recursive = TRUE)
dir.create(ROOT, recursive = TRUE, showWarnings = FALSE)
spec <- resolve_model(CELL)
samp <- sampling_for(spec, S = S)

env_report <- function(tag) {
  bl <- tryCatch(RhpcBLASctl::blas_get_num_procs(), error = function(e) NA)
  sprintf(paste0("%s: pid=%d OMP=%s OPENBLAS=%s MKL=%s detectCores=%d ",
                 "mc.cores=%s blas_procs=%s SLURM_CPUS=%s"),
          tag, Sys.getpid(), Sys.getenv("OMP_NUM_THREADS", "unset"),
          Sys.getenv("OPENBLAS_NUM_THREADS", "unset"),
          Sys.getenv("MKL_NUM_THREADS", "unset"), parallel::detectCores(),
          format(getOption("mc.cores", "unset")), format(bl),
          Sys.getenv("SLURM_CPUS_PER_TASK", "unset"))
}

fold_walls <- function(out_dir) {
  d <- file.path(out_dir, sprintf("%s_rep001_folds", CELL))
  f <- sort(list.files(d, pattern = "^fold[0-9]+\\.rds$", full.names = TRUE))
  if (!length(f)) return(numeric(0))
  m <- file.info(f)$mtime
  as.numeric(diff(m), units = "secs")
}

run_arm <- function(tag, out_dir) {
  t0 <- Sys.time()
  res <- run_task(spec, "cvbridge", rep_id = 1L, fold_set = FOLDS,
                  out_dir = out_dir, sampling = samp,
                  runtime = list(site = "cluster"))
  list(tag = tag, wall = as.numeric(difftime(Sys.time(), t0, units = "secs")),
       done = length(res$folds_done), errors = length(res$errors),
       env = env_report(tag))
}

cat("== A: direct\n")
cat(env_report("A-host"), "\n")
A <- run_arm("A", file.path(ROOT, "A"))
cat(sprintf("A: %d folds, %d errors, %.0f s total, fold gaps %s\n", A$done,
            A$errors, A$wall, paste(round(fold_walls(file.path(ROOT, "A"))),
                                    collapse = "/")))

## The daemon runs the same function; `run_arm` and its globals go to
## the daemon through .args. `output = TRUE` echoes the daemon's stdout here.
daemon_arm <- function(tag, out_dir, fix_env) {
  mirai::daemons(1L, output = TRUE)
  on.exit(try(mirai::daemons(0L), silent = TRUE), add = TRUE)
  m <- mirai::mirai({
    if (fix_env) {
      Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1",
                 MKL_NUM_THREADS = "1")
    }
    options(loobench.root = pkg_dir)
    suppressPackageStartupMessages(devtools::load_all(pkg_dir, quiet = TRUE))
    lb_load_dev_deps()
    cat(env_report(paste0(tag, "-daemon")), "\n")
    spec <- resolve_model(CELL)
    t0 <- Sys.time()
    res <- run_task(spec, "cvbridge", rep_id = 1L, fold_set = FOLDS,
                    out_dir = out_dir, sampling = samp,
                    runtime = list(site = "cluster"))
    list(wall = as.numeric(difftime(Sys.time(), t0, units = "secs")),
         done = length(res$folds_done), errors = length(res$errors))
  }, .args = list(tag = tag, out_dir = out_dir, fix_env = fix_env,
                  pkg_dir = normalizePath("."), CELL = CELL, FOLDS = FOLDS,
                  samp = samp, env_report = env_report))
  r <- m[]
  if (inherits(r, "miraiError") || inherits(r, "errorValue"))
    stop(sprintf("%s: daemon failed: %s", tag, paste(as.character(r), collapse = " ")))
  r
}

cat("== B: mirai local daemon, env as inherited\n")
B <- daemon_arm("B", file.path(ROOT, "B"), fix_env = FALSE)
cat(sprintf("B: %d folds, %d errors, %.0f s total, fold gaps %s\n", B$done,
            B$errors, B$wall, paste(round(fold_walls(file.path(ROOT, "B"))),
                                    collapse = "/")))

cat("== C: mirai local daemon, thread env re-exported\n")
C <- daemon_arm("C", file.path(ROOT, "C"), fix_env = TRUE)
cat(sprintf("C: %d folds, %d errors, %.0f s total, fold gaps %s\n", C$done,
            C$errors, C$wall, paste(round(fold_walls(file.path(ROOT, "C"))),
                                    collapse = "/")))

cat("== D: run_sweep.R --test --site local --batch-size 3\n")
d_root <- file.path(ROOT, "D")
t0 <- Sys.time()
rc <- system2("Rscript", c("exec/run_sweep.R", "--models", CELL, "--methods",
                           "cvbridge", "--test", "--site", "local",
                           "--batch-size", "3", "--root", d_root,
                           "--job-name", "lbharness"),
              stdout = file.path(ROOT, "D_run_sweep.log"), stderr = file.path(ROOT, "D_run_sweep.log"))
d_wall <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
d_dirs <- list.dirs(d_root, recursive = TRUE)
d_ckpt_dir <- d_dirs[grepl(sprintf("%s_rep001_folds$", CELL), d_dirs)]
d_gaps <- if (length(d_ckpt_dir)) {
  f <- sort(list.files(d_ckpt_dir[1L], pattern = "^fold[0-9]+\\.rds$", full.names = TRUE))
  paste(round(as.numeric(diff(file.info(f)$mtime), units = "secs")), collapse = "/")
} else "no fold dir"
cat(sprintf("D: rc=%d, %.0f s total (incl. master start-up and compile), fold gaps %s\n",
            rc, d_wall, d_gaps))
cat("D log tail:\n")
cat(tail(readLines(file.path(ROOT, "D_run_sweep.log"), warn = FALSE), 12), sep = "\n")

cat("\n| arm | folds | total s | fold gaps s |\n|---|---:|---:|---|\n")
cat(sprintf("| A direct | %d | %.0f | %s |\n", A$done, A$wall,
            paste(round(fold_walls(file.path(ROOT, "A"))), collapse = "/")))
cat(sprintf("| B daemon | %d | %.0f | %s |\n", B$done, B$wall,
            paste(round(fold_walls(file.path(ROOT, "B"))), collapse = "/")))
cat(sprintf("| C daemon+env | %d | %.0f | %s |\n", C$done, C$wall,
            paste(round(fold_walls(file.path(ROOT, "C"))), collapse = "/")))
cat(sprintf("| D harness | ? | %.0f | %s |\n", d_wall, d_gaps))
cat("PROBE-HARNESS OK\n")
