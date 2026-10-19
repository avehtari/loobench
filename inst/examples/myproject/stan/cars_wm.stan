// Mixture program of the LOO cell `cars_lm`, for the methods `mixis` and
// `mixis_bal`. It is stan/cars_w.stan with three edits:
//
//   1. data: the flag `mixis`. loobench sets it to 0 or 1.
//   2. model: the log-likelihood of each observation goes into the
//      vector `log_lik`, and `target += sum(weights .* log_lik)`
//      replaces the weighted loop.
//   3. model: with `mixis = 1`, the term `log_sum_exp(-log_lik)` (one
//      component per LOO fold).
//
// Write the term exactly as `log_sum_exp(-log_lik)`: for `mixis_bal`,
// loobench copies the program and changes this term to
// `log_sum_exp(log(mixis_alpha) - log_lik)`.
//
// A mixture program of class "stan" must also emit `log_lik` in
// generated quantities.
data {
  int<lower=1> N;
  vector[N] x;                  // speed (mph)
  vector[N] y;                  // stopping distance (ft)
  vector<lower=0>[N] weights;   // fold weights
  int<lower=0,upper=1> mixis;   // edit 1: 1 = mixture target
}
parameters {
  real alpha;
  real beta;
  real<lower=0> sigma;
}
model {
  target += normal_lpdf(alpha | 0, 50);
  target += normal_lpdf(beta | 0, 10);
  target += student_t_lpdf(sigma | 3, 0, 20) - student_t_lccdf(0 | 3, 0, 20);
  {
    // edit 2: one log-likelihood term per observation
    vector[N] log_lik;
    for (n in 1:N) {
      log_lik[n] = normal_lpdf(y[n] | alpha + beta * x[n], sigma);
    }
    target += sum(weights .* log_lik);
    // edit 3: the mixture term over the LOO folds
    if (mixis) {
      target += log_sum_exp(-log_lik);
    }
  }
}
generated quantities {
  vector[N] log_lik;
  for (n in 1:N) {
    log_lik[n] = normal_lpdf(y[n] | alpha + beta * x[n], sigma);
  }
}
