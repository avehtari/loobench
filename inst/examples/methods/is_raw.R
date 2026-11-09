## is_raw.R --- an example methods file: raw importance sampling.
##
## Read it with `read_methods()`, or give it to the scripts with
## `--methods-file`. The method `is_raw` estimates the fold elpd with
## the importance ratios r_s = 1 / p(y_fold | theta_s) of the full-fit
## draws, without Pareto smoothing:
##
##   elpd = -log(mean(r_s))
##
## The MCSE is the delta-method SE of log(mean(r_s)), with the effective
## sample size of the ratios. The diagnostic `k_is_raw` is the Pareto-k
## of the right tail of the ratios. The entry sets no `flag`, so the
## audit uses the rule `k_is_raw > 0.7`.
##
## The file sees base R, `method_entry()` and the fold helpers
## (`fold_log_lik()`, `fold_n_chains()`, `psis_elpd_fold()`,
## `memo_get()`, `fold_obs()`, `ij_total_mcse()`, `truncgpd_mcse()`).
## It calls other packages with `pkg::fun`.

est_is_raw <- function(ad, spec, full, fold, config, rep_id, sampling, memo) {
  ## Per-draw log-likelihood of the held-out part of the fold.
  ll <- fold_log_lik(ad, spec, full, fold, memo)
  n_chains <- fold_n_chains(sampling, full)
  S <- length(ll)
  ## Divide the ratios by their largest value, so that exp() cannot
  ## overflow. The scale cancels in the ratio sd(r) / mean(r).
  lr <- -ll
  m <- max(lr)
  r <- exp(lr - m)
  mean_r <- mean(r)
  elpd <- -(m + log(mean_r))
  ## The draws are in chain order: S / n_chains draws of each chain.
  ess <- posterior::ess_mean(matrix(r, ncol = n_chains))
  ess <- if (is.finite(ess)) min(ess, S) else S
  mcse <- stats::sd(r) / (mean_r * sqrt(ess))
  k <- posterior::pareto_khat(r, tail = "right", r_eff = ess / S)
  list(elpd_is_raw = elpd,
       mcse_is_raw = mcse,
       k_is_raw = as.numeric(k))
}

methods <- list(
  method_entry(
    id = "is_raw",
    estimate = est_is_raw,
    columns = c("elpd_is_raw", "mcse_is_raw", "k_is_raw"),
    needs = "log_lik",
    cost = "fast",
    description = "Raw importance sampling of the fold, no Pareto smoothing")
)
