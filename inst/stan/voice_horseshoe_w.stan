// Voice horseshoe logistic regression with observation weights.
// Weights[i] = 0 drops obs i from the likelihood and keeps all
// parameters (including their priors). For `cvbridge` LOO fold refits,
// which need the same parameter space in the full fit and the fold refit.
data {
  int<lower=0> N;
  int<lower=0> P;
  array[N] int<lower=0, upper=1> y;
  matrix[N, P] X;
  vector<lower=0>[N] w;            // observation weights, 1 = include, 0 = drop
  real<lower=0> scale_global;
  int<lower=0, upper=1> mixis;
}
transformed data {
  real<lower=1> nu_global = 1;
  real<lower=1> nu_local = 1;
  real<lower=0> slab_scale = 2;
  real<lower=0> slab_df = 100;
}
parameters {
  vector[P] z;
  real<lower=0> tau;
  vector<lower=0>[P] lambda;
  real<lower=0> caux;
}
transformed parameters {
  vector[P] beta;
  {
    vector[P] lambda_tilde;
    real c = slab_scale * sqrt(caux);
    lambda_tilde = sqrt(c^2 * square(lambda) ./ (c^2 + tau^2 * square(lambda)));
    beta = z .* lambda_tilde * tau;
  }
}
model {
  vector[N] means = X * beta;
  vector[N] log_lik;
  target += std_normal_lpdf(z);
  target += student_t_lpdf(lambda | nu_local, 0, 1);
  target += student_t_lpdf(tau | nu_global, 0, scale_global);
  target += inv_gamma_lpdf(caux | 0.5 * slab_df, 0.5 * slab_df);
  for (n in 1:N) {
    log_lik[n] = bernoulli_logit_lpmf(y[n] | means[n]);
  }
  target += dot_product(w, log_lik);                    // weighted likelihood
  if (mixis) {
    target += log_sum_exp(-log_lik);
  }
}
generated quantities {
  vector[N] log_lik;
  {
    vector[N] means = X * beta;
    for (n in 1:N) {
      log_lik[n] = bernoulli_logit_lpmf(y[n] | means[n]);
    }
  }
}
