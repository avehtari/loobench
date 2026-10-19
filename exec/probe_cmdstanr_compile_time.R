#!/usr/bin/env Rscript
## probe_cmdstanr_compile_time.R --- compile and model-method times of
## the installed cmdstanr, for a v0.9 vs v1.0 comparison on one node.
##
## One process = one cold start (the Rcpp cache is in tempdir()). The
## sbatch wrapper runs this script several times, alternating the R
## library, so both versions see the same node and the same CmdStan.
##
##   Rscript exec/probe_cmdstanr_compile_time.R --label v09 [--cell sleep_group] [--S 400]
##
## Steps, each printed as `TIME <label> <step> <seconds>`:
##   compile        compile_model(): v0.9 builds exe + model methods
##                  (`compile_model_methods = TRUE`); v1.0 builds the exe only
##   sample_full    Pathfinder + MCMC on the full data
##   methods_full   fit$init_model_methods() on the full fit; v1.0 compiles
##                  the methods here
##   sample_fold    Pathfinder + MCMC on the fold-1 training data
##   methods_fold   fit$init_model_methods() on the fold refit
##   log_prob_400   400 log_prob() calls on the full fit
##   recreate       cmdstan_model() again on the same file with loobench's
##                  arguments: v0.9 rebuilds (force_recompile), v1.0 reuses.
##                  loobench does not do this inside one process.

args <- commandArgs(trailingOnly = TRUE)
arg <- function(flag, default) {
  i <- match(flag, args)
  if (is.na(i) || i == length(args)) default else args[[i + 1L]]
}
LABEL <- arg("--label", "run")
CELL  <- arg("--cell", "sleep_group")
S     <- as.integer(arg("--S", "400"))

options(loobench.root = ".")
suppressPackageStartupMessages(devtools::load_all(".", quiet = TRUE))
invisible(lb_load_dev_deps())
cat(sprintf("INFO %s cmdstanr %s from %s\n", LABEL, packageVersion("cmdstanr"),
            find.package("cmdstanr")))
cat(sprintf("INFO %s cmdstan %s; tempdir %s\n", LABEL, cmdstanr::cmdstan_version(),
            tempdir()))

tm <- function(step, expr) {
  t <- system.time(v <- force(expr))[["elapsed"]]
  cat(sprintf("TIME %s %s %.2f\n", LABEL, step, t))
  invisible(v)
}

# ── Inputs ──
spec <- resolve_model(CELL)
ad   <- adapter_for(spec$class)
data <- ad$load_data(spec)
samp <- sampling_for(spec, S = S)
stan <- ad$stan_source(spec, "base")
sd_full <- ad$standata(spec, data, train_idx = NULL)
train <- setdiff(seq_len(ad$n_obs(spec, data)), fold_obs(spec, data, 1L))
sd_fold <- ad$standata(spec, data, train_idx = train)

# ── Timed steps ──
mod  <- tm("compile", compile_model(stan, cache = FALSE))
full <- tm("sample_full", fit_one_target(mod, sd_full, samp, seed_for(spec, 1L, "full"),
                                         label = "full"))
tm("methods_full", full$fit$init_model_methods())
fold <- tm("sample_fold", fit_one_target(mod, sd_fold, samp, seed_for(spec, 1L, 1L),
                                         label = "fold1"))
tm("methods_fold", fold$fit$init_model_methods())
u <- unclass(full$fit$unconstrain_draws(format = "draws_matrix"))
u <- u[, !colnames(u) %in% c(".chain", ".iteration", ".draw"), drop = FALSE]
lp <- tm("log_prob_400", vapply(seq_len(min(400L, nrow(u))), function(i)
  full$fit$log_prob(unconstrained_variables = as.numeric(u[i, ]), jacobian = TRUE),
  numeric(1)))
cat(sprintf("INFO %s log_prob mean %.4f over %d draws\n", LABEL, mean(lp), length(lp)))
tm("recreate", do.call(cmdstanr::cmdstan_model, .lb_compile_args(mod$stan_file())))
cat(sprintf("DONE %s\n", LABEL))
