## helper-user-methods.R --- fixtures for the tests of a user method
## (`R/registry_user_methods.R`, `test-read-methods.R`, and the sweep
## side in `test-sweep-user-methods.R`).
##
## No CmdStan here: the bundle is synthetic (`fit = NULL`), with an
## analytic log-likelihood matrix, as in `test-est-psis.R`.

## A methods file in a temporary directory, removed when the test ends.
local_methods_file <- function(lines, env = parent.frame()) {
  f <- withr::local_tempfile(fileext = ".R", .local_envir = env)
  writeLines(lines, f)
  f
}

## The example method of the documentation: raw importance sampling
## without Pareto smoothing. Its diagnostics are the PSIS MCSE and
## Pareto-k of the same fold vector.
IS_RAW <- c(
  'est_is_raw <- function(ad, spec, full, fold, config, rep_id, sampling,',
  '                       memo) {',
  '  ll <- fold_log_lik(ad, spec, full, fold, memo)',
  '  d <- psis_elpd_fold(ll, n_chains = fold_n_chains(sampling, full))',
  '  m <- max(-ll)',
  '  list(elpd_is_raw = -m - log(mean(exp(-ll - m))),',
  '       mcse_is_raw = as.numeric(d$mcse), k_is_raw = as.numeric(d$k))',
  '}',
  'methods <- list(method_entry("is_raw", estimate = est_is_raw,',
  '  columns = c("elpd_is_raw", "mcse_is_raw", "k_is_raw"),',
  '  needs = "log_lik", flag = "k_is_raw",',
  '  description = "Raw importance sampling, no Pareto smoothing"))')

## The same example with a second estimate of every fold: `is_raw` also
## writes the PSIS-smoothed columns, and the derived audit row
## `is_raw_psis` makes them a row of their own.
IS_RAW_PSIS <- c(
  'est_is_raw <- function(ad, spec, full, fold, config, rep_id, sampling,',
  '                       memo) {',
  '  ll <- fold_log_lik(ad, spec, full, fold, memo)',
  '  d <- psis_elpd_fold(ll, n_chains = fold_n_chains(sampling, full))',
  '  m <- max(-ll)',
  '  list(elpd_is_raw = -m - log(mean(exp(-ll - m))),',
  '       mcse_is_raw = as.numeric(d$mcse), k_is_raw = as.numeric(d$k),',
  '       elpd_is_raw_psis = as.numeric(d$elpd),',
  '       mcse_is_raw_psis = as.numeric(d$mcse))',
  '}',
  'methods <- list(',
  '  method_entry("is_raw", estimate = est_is_raw,',
  '    columns = c("elpd_is_raw", "mcse_is_raw", "k_is_raw",',
  '                "elpd_is_raw_psis", "mcse_is_raw_psis"),',
  '    needs = "log_lik", flag = "k_is_raw",',
  '    description = "Raw importance sampling, no Pareto smoothing"),',
  '  method_entry("is_raw_psis", kind = "derived", components = "is_raw",',
  '    columns = c("elpd_is_raw_psis", "mcse_is_raw_psis"),',
  '    description = "Smoothed estimate of the is_raw folds (audit row)"))')

## S draws of mu and the S x N log-likelihood of N independent normal
## observations, plus an adapter that returns the cell data.
user_fixture <- function(S = 400L, N = 5L, seed = 20261108L) {
  set.seed(seed)
  y <- stats::rnorm(N, 0, 1)
  mu <- stats::rnorm(S, mean(y), 1 / sqrt(N))
  ll <- vapply(seq_len(N),
               function(i) stats::dnorm(y[i], mu, 1, log = TRUE), numeric(S))
  draws <- posterior::as_draws_matrix(cbind(mu = mu))
  bundle <- fit_bundle(
    fit = NULL, model = NULL, standata = list(N = N), draws = draws,
    log_lik = ll,
    diag = list(init_kind = "random", n_divergent = 0,
                n_max_treedepth = 0, min_ebfmi = 1.2),
    meta = list(cell = "sleep", rep_id = 1L, target = "full", S = S,
                seed = 1L))
  list(ll = ll, bundle = bundle,
       ad = adapter_base(list(load_data = function(spec)
         list(data = data.frame(y = y)))))
}
