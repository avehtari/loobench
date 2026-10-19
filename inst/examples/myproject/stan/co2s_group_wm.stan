// Mixture program of the LOGO cell `co2_stan_group`, for the methods
// `mixis` and `mixis_bal`. It is stan/co2s_w.stan with three edits:
//
//   1. data: the flag `mixis`. loobench sets it to 0 or 1.
//   2. model: the log-likelihood of each observation goes into the
//      vector `log_lik`, and `target += sum(weights .* log_lik)`
//      replaces the weighted loop.
//   3. model: with `mixis = 1`, the term `log_sum_exp(-log_lik_g_cond)`,
//      where `log_lik_g_cond[g]` is the sum of `log_lik` over the
//      observations with plant[n] = g (one LOGO fold).
//
// The groups come from the same data vector as the folds (`plant`, the
// cell field `group_col`). The size of `log_lik_g_cond` must be a data
// variable (here `G`): for `mixis_bal`, loobench copies the program,
// declares `vector<lower=0>[G] mixis_alpha` and changes the term to
// `log_sum_exp(log(mixis_alpha) - log_lik_g_cond)`.
//
// A mixture program of class "stan" must also emit `log_lik` in
// generated quantities.
data {
  int<lower=1> N;
  int<lower=1> K;
  matrix[N, K] X;
  vector[N] y;
  int<lower=1> G;
  array[N] int<lower=1, upper=G> plant;
  vector<lower=0>[N] weights;
  int<lower=0, upper=1> mixis;            // edit 1: 1 = mixture target
}
parameters {
  real alpha;
  vector[K] beta;
  real<lower=0> sigma;
  real<lower=0> tau;
  vector[G] z;
}
model {
  vector[N] mu = alpha + X * beta + tau * z[plant];
  vector[N] log_lik;
  target += normal_lpdf(alpha | 28, 15);
  target += normal_lpdf(beta | 0, 15);
  target += student_t_lpdf(sigma | 3, 0, 15) - student_t_lccdf(0 | 3, 0, 15);
  target += student_t_lpdf(tau | 3, 0, 15) - student_t_lccdf(0 | 3, 0, 15);
  target += std_normal_lpdf(z);
  // edit 2: one log-likelihood term per observation
  for (n in 1:N) {
    log_lik[n] = normal_lpdf(y[n] | mu[n], sigma);
  }
  target += sum(weights .* log_lik);
  // edit 3: the mixture term over the LOGO folds
  if (mixis) {
    vector[G] log_lik_g_cond = rep_vector(0.0, G);
    for (n in 1:N) {
      log_lik_g_cond[plant[n]] += log_lik[n];
    }
    target += log_sum_exp(-log_lik_g_cond);
  }
}
generated quantities {
  vector[N] log_lik;
  {
    vector[N] mu = alpha + X * beta + tau * z[plant];
    for (n in 1:N) {
      log_lik[n] = normal_lpdf(y[n] | mu[n], sigma);
    }
  }
}
