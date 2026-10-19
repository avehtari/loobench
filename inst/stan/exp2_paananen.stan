// Paananen et al. (2021) Section 3.2 simple Poisson regression.
//
// Copy of `iter-mm-paper/stanmodels/poisson_reg.stan` with
// these changes:
//   - normalized log-density via `target += poisson_log_lpmf` (not the
//     `~` form) so bridge_sampler sees the full marginal likelihood.
//   - normalized priors via `target += normal_lpdf` for the same reason.
//   - MixIS flag (Silva-Zanella 2022).
//
// Setup (matches paper):
//   - 4 parameters total (1 intercept + 3 betas), no random intercepts
//   - Predictors: roach1 (× 0.01 rescaled), treatment, senior
//   - Priors: beta ~ N(0, 2.5), intercept ~ N(0, 5)
//   - Likelihood: Poisson with mean = exp(x*beta + intercept + log_offset)
//
// Reference: bridge sampling (total elpd ~= -6303.4).
//
// This is not the hierarchical roaches model (Poisson with an
// observation-level random intercept z[i]).
data {
  int<lower=1> N;
  int<lower=1> K;
  matrix[N, K] x;
  array[N] int<lower=0> y;
  vector[N] log_offset;
  real<lower=0> beta_prior_scale;   // 2.5
  real<lower=0> alpha_prior_scale;  // 5.0
  int<lower=0,upper=1> mixis;
}
parameters {
  vector[K] beta;
  real intercept;
}
model {
  vector[N] eta = x * beta + intercept + log_offset;
  target += normal_lpdf(beta | 0, beta_prior_scale);
  target += normal_lpdf(intercept | 0, alpha_prior_scale);
  target += poisson_log_lpmf(y | eta);
  if (mixis) {
    vector[N] log_lik_model;
    for (n in 1:N)
      log_lik_model[n] = poisson_log_lpmf(y[n] | eta[n]);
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
