// Base program of the LOO cell `cars_lm` (class "stan"): linear
// regression of stopping distance on speed, datasets::cars (N = 50).
//
// What loobench needs from a base program of class "stan":
//   - data: a vector `weights` of length N. A fold refit sets the weight
//     of the held-out observation to 0.
//   - model: each observation enters the target as
//     weights[n] * <its log-likelihood>, with the full _lpdf (constants
//     included).
//   - generated quantities: `log_lik`, one value per observation, the
//     same log-likelihood terms without the weights.
data {
  int<lower=1> N;
  vector[N] x;                  // speed (mph)
  vector[N] y;                  // stopping distance (ft)
  vector<lower=0>[N] weights;   // fold weights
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
  for (n in 1:N) {
    target += weights[n] * normal_lpdf(y[n] | alpha + beta * x[n], sigma);
  }
}
generated quantities {
  vector[N] log_lik;
  for (n in 1:N) {
    log_lik[n] = normal_lpdf(y[n] | alpha + beta * x[n], sigma);
  }
}
