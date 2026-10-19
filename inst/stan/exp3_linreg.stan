// Paananen et al. (2021) Experiment 3: Linear regression with
// correlated predictors. Adapted from
// `iter-mm-paper/stanmodels/linear_reg.stan`.
//
// Differences from the program of the paper:
//   - normalized log densities (`target += normal_lpdf(...)` and
//     `target += exponential_lpdf(...)`), so that bridge_sampler sees
//     the full marginal likelihood.
//   - MixIS flag (Silva-Zanella 2022).
//
// Priors (unchanged from paper):
//   alpha ~ Normal(0, alpha_prior_scale = 5.0)
//   beta  ~ Normal(0, beta_prior_scale  = 2.5) iid
//   sigma ~ Exponential(1)
data {
  int<lower=1> N;
  int<lower=1> K;
  matrix[N, K] x;
  vector[N]    y;
  real<lower=0> beta_prior_scale;
  real<lower=0> alpha_prior_scale;
  int<lower=0,upper=1> mixis;
}
parameters {
  real alpha;
  vector[K] beta;
  real<lower=0> sigma;
}
model {
  vector[N] mu = x * beta + alpha;
  // Priors (normalized).
  target += normal_lpdf(alpha | 0, alpha_prior_scale);
  target += normal_lpdf(beta  | 0, beta_prior_scale);
  target += exponential_lpdf(sigma | 1);
  // Likelihood (normalized).
  target += normal_lpdf(y | mu, sigma);
  // MixIS log-tilt.
  if (mixis) {
    vector[N] log_lik_model;
    for (n in 1:N)
      log_lik_model[n] = normal_lpdf(y[n] | mu[n], sigma);
    target += log_sum_exp(-log_lik_model);
  }
}
generated quantities {
  vector[N] log_lik;
  {
    vector[N] mu = x * beta + alpha;
    for (n in 1:N)
      log_lik[n] = normal_lpdf(y[n] | mu[n], sigma);
  }
}
