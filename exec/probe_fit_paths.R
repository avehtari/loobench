#!/usr/bin/env Rscript
## probe_fit_paths.R --- check that a fold refit is a pure function of its seed.
## Computes the plain brute-force value of one fold two ways in one
## process: (a) the sweep path, `run_task()` on a fold batch, written to
## a temporary directory; (b) the direct path, `.lb_bf_fold()`. Prints
## the host and CPU model, so that runs on two node types can be
## compared. Writes nothing outside tempdir().
##
##   Rscript exec/probe_fit_paths.R --cell sleep_group --S 400 --rep 1 --folds 1,2,3

args <- commandArgs(trailingOnly = TRUE)
arg <- function(flag, default) {
  i <- match(flag, args)
  if (is.na(i) || i == length(args)) default else args[[i + 1L]]
}
CELL  <- arg("--cell", "sleep_group")
S     <- as.integer(arg("--S", "400"))
REP   <- as.integer(arg("--rep", "1"))
FOLDS <- as.integer(strsplit(arg("--folds", "1,2,3"), ",")[[1]])
## `--rngkind lecuyer` sets the RNG kind that a mirai daemon uses, to
## test whether the process RNG kind changes a seeded fit.
if (identical(arg("--rngkind", ""), "lecuyer")) RNGkind("L'Ecuyer-CMRG")
cat(sprintf("RNGkind: %s\n", paste(RNGkind(), collapse = " / ")))

options(loobench.root = ".")
suppressPackageStartupMessages(devtools::load_all(".", quiet = TRUE))
invisible(lb_load_dev_deps())
cpu <- grep("^model name", readLines("/proc/cpuinfo"), value = TRUE)[1]
cat(sprintf("host %s | %s\n", Sys.info()[["nodename"]], sub("^model name\\s*:\\s*", "", cpu)))

spec <- resolve_model(CELL)
samp <- sampling_for(spec, S = S)

## (a) the sweep path
out <- file.path(tempdir(), "probe_paths")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
invisible(run_task(spec, c("brute"), REP, FOLDS, out, samp,
                   runtime = list(wallguard = list(enabled = FALSE))))
ck <- list.files(out, pattern = "^fold[0-9]+\\.rds$", recursive = TRUE, full.names = TRUE)
a <- do.call(rbind, lapply(ck, readRDS))
a <- a[order(a$fold), c("fold", "elpd_brute", "k_brute")]

## (b) the direct path, fresh memo per fold
ad <- adapter_for(spec$class)
b <- do.call(rbind, lapply(FOLDS, function(f) {
  r <- .lb_bf_fold(ad, spec, f, REP, samp, memo_new(), "probe")
  data.frame(fold = f, elpd_direct = r$elpd, k_direct = r$k)
}))
m <- merge(a, b, by = "fold")
for (i in seq_len(nrow(m)))
  cat(sprintf("fold %d: sweep %.6f (k %.4f) | direct %.6f (k %.4f) | diff %.3g\n",
              m$fold[i], m$elpd_brute[i], m$k_brute[i],
              m$elpd_direct[i], m$k_direct[i], m$elpd_brute[i] - m$elpd_direct[i]))
