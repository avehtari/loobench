#!/usr/bin/env Rscript
## probe_memory.R --- check whether one run_task() holds its memory across folds.
##
## A task that keeps every fold's refit and bridge intermediates in its
## one memo grows by a constant per fold and can run out of memory after
## a few folds at 16G; `memo_purge_fold()` frees them after each fold.
## This probe runs the production worker
## entry point on one cell at the reference S for a few folds
## and prints, per fold, the R heap after `gc()` and the process RSS
## (`VmHWM`, the high-water mark, from /proc). A flat heap and a HWM
## well under the sbatch `--mem` are the pass criteria; a heap that
## grows by a constant per fold is the leak.
##
##   Rscript exec/probe_memory.R --cell Mth_data-Mth_model --S 16000 \
##     --methods cvbridge --folds 12 [--out DIR] [--rep 1]
##
## Runs on Cluster through `exec/probe_memory.sbatch` (never on the
## local machine: a fold refit at S = 16000 takes minutes; long jobs run on
## the cluster).

## ── Arguments ──────────────────────────────────────────────────────────

args <- commandArgs(trailingOnly = TRUE)
arg <- function(flag, default) {
  i <- match(flag, args)
  if (is.na(i) || i == length(args)) default else args[[i + 1L]]
}
CELL    <- arg("--cell", NA_character_)
METHODS <- arg("--methods", "cvbridge")
S       <- as.integer(arg("--S", "16000"))
NFOLDS  <- as.integer(arg("--folds", "12"))
REP_ID  <- as.integer(arg("--rep", "1"))
OUT     <- arg("--out", file.path("refs_loobench", "_probe", "memory"))
if (is.na(CELL))
  stop(paste0("usage: probe_memory.R --cell <id> [--methods a,b] [--S N] ",
              "[--folds k] [--rep r] [--out DIR]"))

## ── Package + dev deps ─────────────────────────────────────────────────

options(loobench.root = ".")
suppressPackageStartupMessages(devtools::load_all(".", quiet = TRUE))
dev <- lb_load_dev_deps()
lb_log("dev deps from source: %s",
       paste(sprintf("%s=%s", names(dev), dev), collapse = " "))

## ── Memory readers ─────────────────────────────────────────────────────

## `VmHWM` is the peak resident set of this process; the sbatch limit
## applies to the whole job (CmdStan children included), which `sacct
## MaxRSS` reports afterwards. Both are printed so a reader can see
## which side grows.
proc_kb <- function(field) {
  ln <- tryCatch(readLines("/proc/self/status", warn = FALSE),
                 error = function(e) character(0))
  hit <- grep(sprintf("^%s:", field), ln, value = TRUE)
  if (!length(hit)) return(NA_real_)
  as.numeric(gsub("[^0-9]", "", hit[[1L]]))
}
mem_line <- function(tag) {
  h <- sum(gc(full = TRUE)[, 2L])
  lb_log("[mem] %-22s heap %6.0f MB | VmRSS %6.0f MB | VmHWM %6.0f MB",
         tag, h, proc_kb("VmRSS") / 1024, proc_kb("VmHWM") / 1024)
  invisible(h)
}

## ── The task ───────────────────────────────────────────────────────────

spec <- resolve_model(CELL)
samp <- sampling_for(spec, S = S)
ids  <- strsplit(METHODS, "[,+[:space:]]+")[[1L]]
ids  <- ids[nzchar(ids)]
methods <- resolve_methods(ids, spec)
out_dir <- file.path(OUT, sprintf("%s_S%d", CELL, S))
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
## run_task() skips a fold that has a stale checkpoint, and a skipped
## fold measures nothing. Only the probe writes to this directory.
unlink(list.files(out_dir, full.names = TRUE, recursive = TRUE, all.files = TRUE))
folds <- seq_len(NFOLDS)
lb_log("%s: S=%d rep=%d folds=%s methods=%s out=%s", CELL, S, REP_ID,
       paste(range(folds), collapse = "-"), paste(methods, collapse = ","),
       out_dir)
mem_line("start")

t0 <- Sys.time()
res <- run_task(spec, methods, rep_id = REP_ID, fold_set = folds,
                out_dir = out_dir, sampling = samp,
                runtime = list(site = "cluster"))
wall <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
mem_line("after run_task")

## ── Summary ────────────────────────────────────────────────────────────

lb_log("run_task: %d fold(s) done, %d skipped, %d error(s), %.0f s",
       length(res$folds_done), length(res$folds_skipped), length(res$errors),
       wall)
ck <- list.files(out_dir, pattern = "fold[0-9]+\\.rds$", recursive = TRUE)
lb_log("checkpoints on disk: %d", length(ck))
hwm <- proc_kb("VmHWM") / 1024
lb_log("VERDICT: master-process VmHWM %.0f MB over %d folds; the job-level peak is `sacct -j $SLURM_JOB_ID --format=MaxRSS`",
       hwm, length(res$folds_done))
cat(sprintf("EXIT=%d\n", if (length(res$errors)) 1L else 0L))
quit(status = if (length(res$errors)) 1L else 0L)
