// Base program of the LOGO cell `co2_stan_group` (class "stan"): CO2
// uptake of 12 plants (datasets::CO2, N = 84), with a random intercept
// per plant. The same model as the brms cell `co2_group`, written by
// hand.
//
// What loobench needs from a base program of class "stan":
//   - data: a vector `weights` of length N. A fold refit sets the
//     weights of the held-out observations to 0.
//   - data, for LOGO: the group vector named by the cell field
//     `group_col` (here `plant`), with the values 1 to G. Fold g holds
//     the observations with value g.
//   - model: each observation enters the target as
//     weights[n] * <its log-likelihood>, with the full _lpdf (constants
//     included).
//   - generated quantities: `log_lik`, one value per observation, the
//     same log-likelihood terms without the weights. loobench sums them
//     per group.
data {
  int<lower=1> N;
  int<lower=1> K;
  matrix[N, K] X;                         // log(conc) centred, Type, Treatment
  vector[N] y;                            // uptake
  int<lower=1> G;                         // number of plants
  array[N] int<lower=1, upper=G> plant;   // group of each observation
  vector<lower=0>[N] weights;             // fold weights
}
parameters {
  real alpha;
  vector[K] beta;
  real<lower=0> sigma;
  real<lower=0> tau;                      // sd of the plant intercepts
  vector[G] z;                            // standardized plant intercepts
}
model {
  vector[N] mu = alpha + X * beta + tau * z[plant];
  target += normal_lpdf(alpha | 28, 15);
  target += normal_lpdf(beta | 0, 15);
  target += student_t_lpdf(sigma | 3, 0, 15) - student_t_lccdf(0 | 3, 0, 15);
  target += student_t_lpdf(tau | 3, 0, 15) - student_t_lccdf(0 | 3, 0, 15);
  target += std_normal_lpdf(z);
  for (n in 1:N) {
    target += weights[n] * normal_lpdf(y[n] | mu[n], sigma);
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
