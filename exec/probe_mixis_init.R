#!/usr/bin/env Rscript
## probe_mixis_init.R --- check whether the init of the balanced mixture
## fit changes `mixis_bal`. For one rep, on the same full fit and the same
## balanced alpha: (a) the standard mixture, (b) the balanced mixture
## with Pathfinder inits (the package default), (c) the balanced mixture
## initialized from the standard mixture's draws (`init_draws` set to
## the standard mixture fit).
## Prints the cell totals and convergence diagnostics. Read-only.
##
##   Rscript exec/probe_mixis_init.R --cell pupil_sigma_group --S 4000 --rep 1

args <- commandArgs(trailingOnly = TRUE)
arg <- function(flag, default) {
  i <- match(flag, args)
  if (is.na(i) || i == length(args)) default else args[[i + 1L]]
}
CELL <- arg("--cell", "pupil_sigma_group")
S    <- as.integer(arg("--S", "4000"))
REP  <- as.integer(arg("--rep", "1"))

options(loobench.root = ".")
suppressPackageStartupMessages(devtools::load_all(".", quiet = TRUE))
invisible(lb_load_dev_deps())

spec <- resolve_model(CELL)
ad <- adapter_for(spec$class)
samp <- sampling_for(spec, S = S)
data <- ad$load_data(spec)

full <- ad$fit_full(spec, rep_id = REP, sampling = samp, data = data)
ll_full <- .lb_mixis_fold_matrix(ad, spec, full, data, "probe", "full-fit")
alpha <- .lb_mixis_balanced_alpha(psis_elpd_fold(ll_full, n_chains = 1L)$elpd)
la <- log(alpha)

total <- function(b, log_alpha) {
  ll <- .lb_mixis_fold_matrix(ad, spec, b, data, "probe", "mixture")
  sum(.lb_mixis_terms(ll, log_alpha)$elpd)
}
diag_line <- function(fit) {
  s <- fit$summary("lp__")
  ds <- tryCatch(fit$diagnostic_summary(quiet = TRUE), error = function(e) list())
  sprintf("lp__ rhat %.3f ess_bulk %.0f, divergent %d", s$rhat, s$ess_bulk,
          sum(ds$num_divergent %||% NA_integer_))
}

std <- ad$fit_mixture(spec, REP, samp, data, alpha = NULL)
bal_pf <- ad$fit_mixture(spec, REP, samp, data, alpha = alpha)

## (c): the same model, data and seed as (b), inits from the standard
## mixture's fit (cmdstanr draws one init per chain from a fit object).
tgt <- mixture_target(spec, alpha)
sd <- utils::modifyList(ad$standata(spec, data, train_idx = NULL), tgt$standata_patch)
model <- compile_model(.lb_alpha_stan_file(tgt$stan_file),
                       include_dir = dirname(tgt$stan_file))
seed <- seed_for(spec, REP, "mix") + 1000000L
sp <- utils::modifyList(SAMPLING_DEFAULTS, samp)
fit_c <- .lb_with_seed(seed, model$sample(
  data = sd, seed = seed, chains = sp$chains, parallel_chains = sp$chains,
  iter_warmup = sp$iter_warmup, iter_sampling = sp$iter_sampling,
  adapt_delta = sp$adapt_delta, max_treedepth = sp$max_treedepth,
  ## The CSV precision of the cell, as `fit_one_target()` passes it.
  sig_figs = sp$sig_figs,
  init = std$fit, refresh = 0, show_messages = FALSE))
bal_in <- list(fit = fit_c, draws = fit_c$draws(),
               meta = list(cell = spec$id, rep_id = REP, target = "mix",
                           S = posterior::ndraws(fit_c$draws())))
bal_in$log_lik <- ad$extract_log_lik(bal_in)

cat(sprintf("RESULT cell %s rep %d: standard %.2f | balanced pathfinder %.2f | balanced std-init %.2f\n",
            spec$id, REP, total(std, NULL), total(bal_pf, la), total(bal_in, la)))
cat(sprintf("  standard: %s\n", diag_line(std$fit)))
cat(sprintf("  bal pf  : %s\n", diag_line(bal_pf$fit)))
cat(sprintf("  bal init: %s\n", diag_line(fit_c)))
