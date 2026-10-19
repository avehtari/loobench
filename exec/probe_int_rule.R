#!/usr/bin/env Rscript
## probe_int_rule.R --- compare two integrated programs of one cell on
## the same full fit: the program that the registry selects, and another
## program given by file name (for example the `integrate_1d` version).
## Prints the largest per-draw log-likelihood difference and the per-fold PSIS
## elpd differences. Read-only: writes nothing.
##
##   Rscript exec/probe_int_rule.R --cell nabiximols_group --S 4000 --rep 1 \
##     --other nabiximols_brms_integrate_loo.stan [--mode qu]

args <- commandArgs(trailingOnly = TRUE)
arg <- function(flag, default) {
  i <- match(flag, args)
  if (is.na(i) || i == length(args)) default else args[[i + 1L]]
}
CELL  <- arg("--cell", NA_character_)
S     <- as.integer(arg("--S", "4000"))
REP   <- as.integer(arg("--rep", "1"))
OTHER <- arg("--other", NA_character_)
MODE  <- arg("--mode", NA_character_)
if (is.na(CELL) || is.na(OTHER))
  stop("usage: probe_int_rule.R --cell <id> --other <stan file> [--S] [--rep] [--mode]")

options(loobench.root = ".")
suppressPackageStartupMessages(devtools::load_all(".", quiet = TRUE))
invisible(lb_load_dev_deps())

spec <- resolve_model(CELL)
ad <- adapter_for(spec$class)
samp <- sampling_for(spec, S = S)
data <- ad$load_data(spec)
mode <- if (is.na(MODE)) NULL else MODE

## Optional overrides, to test a program that the registry does not
## select: `--new <file>` replaces the registry's program, `--ngh N`
## rebuilds its Gauss-Hermite nodes, `--other-reltol x` tightens the
## other program's `integrate_1d` tolerance (a converged high-accuracy value).
NEW <- arg("--new", NA_character_)
NGH <- as.integer(arg("--ngh", NA_character_))
OTHER_RELTOL <- as.numeric(arg("--other-reltol", NA_character_))

res_new <- integration_resolve(spec, mode)
if (!is.na(NEW)) {
  res_new$stan <- lb_path("stan", NEW)
  res_new$controls <- integration_controls(spec, res_new$stan)
}
if (!is.na(NGH) && !is.null(res_new$controls$gh_x)) {
  gh <- gauss_hermite_cached(NGH, probabilists = FALSE)
  res_new$controls$n_gh <- NGH
  res_new$controls$gh_x <- as.numeric(gh$nodes)
  res_new$controls$gh_w <- as.numeric(gh$weights)
}
res_old <- res_new
res_old$stan <- lb_path("stan", OTHER)
res_old$controls <- integration_controls(spec, res_old$stan)
if (!is.na(OTHER_RELTOL) && !is.null(res_old$controls$integrate_1d_reltol))
  res_old$controls$integrate_1d_reltol <- OTHER_RELTOL
cat(sprintf("new n_gh %s; other integrate_1d_reltol %s\n",
            format(res_new$controls$n_gh %||% NA),
            format(res_old$controls$integrate_1d_reltol %||% NA)))
cat(sprintf("cell %s, S %d, rep %d, variable %s\n", spec$id, S, REP, res_new$variable))
cat(sprintf("new: %s, controls %s\n", basename(res_new$stan),
            paste(names(res_new$controls), collapse = ",")))
cat(sprintf("old: %s, controls %s\n", basename(res_old$stan),
            paste(names(res_old$controls), collapse = ",")))

full <- ad$fit_full(spec, rep_id = REP, sampling = samp, data = data)
t0 <- Sys.time(); m_new <- .lb_integrated_gq(ad, spec, full, res_new)
t1 <- Sys.time(); m_old <- .lb_integrated_gq(ad, spec, full, res_old)
t2 <- Sys.time()
cat(sprintf("GQ wall: new %.1f s, old %.1f s\n", as.numeric(t1 - t0, units = "secs"),
            as.numeric(t2 - t1, units = "secs")))

d <- abs(m_new - m_old)
cat(sprintf("per-draw |Δ log_lik|: max %.3g, 99.9%% %.3g, median %.3g (%d x %d)\n",
            max(d), stats::quantile(d, 0.999), stats::median(d), nrow(d), ncol(d)))
elpd <- function(m) loo::loo(m, r_eff = rep(1, ncol(m)))$pointwise[, "elpd_loo"]
de <- elpd(m_new) - elpd(m_old)
cat(sprintf("per-fold |Δ elpd|: max %.3g at fold %d; cell total Δ %.3g\n",
            max(abs(de)), which.max(abs(de)), sum(de)))
