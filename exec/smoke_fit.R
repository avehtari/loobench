#!/usr/bin/env Rscript
## smoke_fit.R --- fit smoke test: fit the full model and one fold for a cell.
##
## Exercises the whole adapter/fit path (registry -> data -> standata ->
## compile -> Pathfinder init -> sample -> log_lik -> fold refit -> the
## bridge-sampling interface) without any estimator. Prints the fit
## diagnostics and a summary of the held-out log-likelihood, and writes
## one RDS with both bundles' diag + meta.
##
## Usage:
##   Rscript exec/smoke_fit.R --cell sleep [--S 400] [--fold 1] [--out DIR]
##
## Run on Cluster via `make smoke CELL=<cell>` (never on the local machine:
## compiles take minutes; long jobs run on the cluster).

## ── Arguments ──────────────────────────────────────────────────────────

args <- commandArgs(trailingOnly = TRUE)
arg <- function(flag, default) {
  i <- match(flag, args)
  if (is.na(i) || i == length(args)) default else args[[i + 1L]]
}
CELL <- arg("--cell", NA_character_)
S    <- as.integer(arg("--S", "400"))
FOLD <- as.integer(arg("--fold", "1"))
OUT  <- arg("--out", file.path("refs_loobench", "_smoke"))
if (is.na(CELL)) stop("usage: smoke_fit.R --cell <id> [--S N] [--fold k] [--out DIR]")

## ── Package + dev deps ─────────────────────────────────────────────────

options(loobench.root = ".")
suppressPackageStartupMessages(devtools::load_all(".", quiet = TRUE))
dev <- lb_load_dev_deps()
lb_log("dev deps from source: %s",
       paste(sprintf("%s=%s", names(dev), dev), collapse = " "))
lb_log("cmdstan %s at %s", cmdstanr::cmdstan_version(), cmdstanr::cmdstan_path())

## ── Fit ────────────────────────────────────────────────────────────────

t0   <- Sys.time()
spec <- resolve_model(CELL)
ad   <- adapter_for(spec$class)
data <- ad$load_data(spec)
nf   <- n_folds(spec, data)
if (FOLD > nf) stop(sprintf("fold %d > n_folds %d for %s", FOLD, nf, CELL))
samp <- sampling_for(spec, S = S)
lb_log("%s: class=%s fold_kind=%s n_obs=%d n_folds=%d S=%d chains=%d",
       CELL, spec$class, spec$fold_kind, ad$n_obs(spec, data), nf, S, samp$chains)

full <- ad$fit_full(spec, rep_id = 1L, sampling = samp, data = data)
lb_log("full fit: init=%s divergent=%d max_treedepth=%d min_ebfmi=%.3f  draws=%s",
       full$diag$init_kind, full$diag$n_divergent, full$diag$n_max_treedepth,
       full$diag$min_ebfmi, paste(dim(full$draws), collapse = "x"))
lb_log("log_lik: %s", if (is.null(full$log_lik)) "NULL"
                      else paste(dim(full$log_lik), collapse = "x"))

obs <- fold_obs(spec, data, FOLD)
llf <- ad$log_lik_fold(full, obs)
lb_log("fold %d: %d obs; full-fit log_lik_fold mean=%.4f sd=%.4f",
       FOLD, length(obs), mean(llf), stats::sd(llf))

fold <- ad$fit_fold(spec, rep_id = 1L, fold = FOLD, sampling = samp, data = data)
lb_log("fold fit: init=%s divergent=%d max_treedepth=%d min_ebfmi=%.3f",
       fold$diag$init_kind, fold$diag$n_divergent, fold$diag$n_max_treedepth,
       fold$diag$min_ebfmi)
llh <- ad$log_lik_fold(fold, obs)
elpd_refit <- matrixStats::logSumExp(llh) - log(length(llh))
lb_log("fold %d: held-out log_lik from the fold fit: mean=%.4f elpd=%.4f",
       FOLD, mean(llh), elpd_refit)

## log-density path (bridge-sampling interface) on a few draws
up <- ad$unconstrain(full, full$draws[1:3, , drop = FALSE])
ld <- ad$log_density(full, up)
lb_log("log_density on 3 draws: %s (D=%d)", paste(round(ld, 2), collapse = " "), ncol(up))

## ── Record ─────────────────────────────────────────────────────────────

out <- list(cell = CELL, S = S, fold = FOLD, full_diag = full$diag,
            fold_diag = fold$diag, meta = full$meta,
            elpd_fold_full  = matrixStats::logSumExp(llf) - log(length(llf)),
            elpd_fold_refit = elpd_refit,
            wall_sec = as.numeric(difftime(Sys.time(), t0, units = "secs")))
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
safe_saveRDS(out, file.path(OUT, sprintf("smoke_%s_S%d.rds", CELL, S)))
lb_log("SMOKE OK %s in %.0f s", CELL, out$wall_sec)
