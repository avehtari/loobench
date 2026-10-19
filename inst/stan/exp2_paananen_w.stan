// Paananen et al. (2021) Section 3.2 simple Poisson regression,
// weights version.
//
// This file is `exp2_paananen.stan` with per-observation weights. The
// `_w` suffix is the convention of the brms cells (`sleep_brms_w.stan`).
//
// The weights, and the reason for them:
//   - `vector<lower=0>[N] weights` in the data block, and
//     `target += dot_product(weights, log_lik_model)` as the
//     likelihood. A fold refit sets the weight of a held-out
//     observation to 0 instead of deleting its row, as the five
//     posteriordb cells do. `N` is then the same in every fit,
//     `log_lik` keeps all `N` columns, and column `i` is observation
//     `i` in the fold refit as well as in the full fit. The `brute`
//     method needs this: it reads the held-out elpd from the fold
//     refit.
//   - `weights = rep(1, N)` gives the unweighted target exactly, so
//     the full-data posterior is that of `exp2_paananen.stan`.
//
// Everything else is as in `exp2_paananen.stan`:
//   - normalized log-density via `target += poisson_log_lpmf` (not the
//     `~` form) so bridge_sampler sees the full marginal likelihood.
//   - normalized priors via `target += normal_lpdf` for the same reason.
//   - MixIS flag (Silva-Zanella 2022), tilting with the per-observation
//     densities of every observation.
//
// Setup (matches paper):
//   - 4 parameters total (1 intercept + 3 betas), no random intercepts
//   - Predictors: roach1 (x 0.01 rescaled), treatment, senior
//   - Priors: beta ~ N(0, 2.5), intercept ~ N(0, 5)
//   - Likelihood: Poisson with mean = exp(x*beta + intercept + log_offset)
data {
  int<lower=1> N;
  int<lower=1> K;
  matrix[N, K] x;
  array[N] int<lower=0> y;
  vector[N] log_offset;
  real<lower=0> beta_prior_scale;   // 2.5
  real<lower=0> alpha_prior_scale;  // 5.0
  int<lower=0,upper=1> mixis;
  vector<lower=0>[N] weights;
}
parameters {
  vector[K] beta;
  real intercept;
}
model {
  vector[N] eta = x * beta + intercept + log_offset;
  vector[N] log_lik_model;
  for (n in 1:N)
    log_lik_model[n] = poisson_log_lpmf(y[n] | eta[n]);
  target += normal_lpdf(beta | 0, beta_prior_scale);
  target += normal_lpdf(intercept | 0, alpha_prior_scale);
  // Likelihood, weighted: a weight of 0 holds the observation out.
  target += dot_product(weights, log_lik_model);
  // MixIS log-tilt, over every observation, as in the other cells.
  if (mixis) {
    target += log_sum_exp(-log_lik_model);
  }
}
generated quantities {
  vector[N] log_lik;
  {
    vector[N] eta = x * beta + intercept + log_offset;
    for (n in 1:N)
      log_lik[n] = poisson_log_lpmf(y[n] | eta[n]);
  }
}
