// Integrate-loo program of the LOGO cell `co2_stan_group`, for the
// integrated methods of mode "an" (analytic): psis_int_an,
// psis_mm_int_an, brute_int_an, mixis_int_an, mixis_bal_int_an.
//
// loobench runs only its generated quantities, at the draws of the fits
// of stan/co2s_w.stan and of the mixture program. So the data and
// parameters blocks are those of the base program, and the model block
// is not used. The groups come from the group vector `plant` (the cell
// field `group_col`).
//
// Output: log_lik_g[g] = log p(y_g | theta), the joint log-likelihood of
// group g with its intercept tau * z[g] ~ normal(0, tau) integrated out.
// In closed form, y_g is multivariate normal with mean mu_g (the
// population-level part) and covariance V_g = sigma^2 I + tau^2 1 1'.
// With n_g observations, B = 1 + n_g tau^2 / sigma^2, u = tau sum(r),
// rr = sum(r^2) and r = y_g - mu_g:
//
//   log det V_g = n_g log sigma^2 + log B
//   r' V_g^-1 r = (rr - u^2 / (sigma^2 B)) / sigma^2
data {
  int<lower=1> N;
  int<lower=1> K;
  matrix[N, K] X;
  vector[N] y;
  int<lower=1> G;
  array[N] int<lower=1, upper=G> plant;
  vector<lower=0>[N] weights;
}
parameters {
  real alpha;
  vector[K] beta;
  real<lower=0> sigma;
  real<lower=0> tau;
  vector[G] z;
}
model {
}
generated quantities {
  vector[G] log_lik_g;
  {
    vector[N] mu_fixed = alpha + X * beta;
    real s2 = square(sigma);
    vector[G] n_g = rep_vector(0.0, G);
    vector[G] u = rep_vector(0.0, G);    // tau * sum(r) per group
    vector[G] rr = rep_vector(0.0, G);   // sum(r^2) per group
    for (n in 1:N) {
      int g = plant[n];
      real r = y[n] - mu_fixed[n];
      n_g[g] += 1;
      u[g] += tau * r;
      rr[g] += square(r);
    }
    for (g in 1:G) {
      real B = 1 + n_g[g] * square(tau) / s2;
      real quad = (rr[g] - square(u[g]) / (s2 * B)) / s2;
      real logdet = n_g[g] * log(s2) + log(B);
      log_lik_g[g] = -0.5 * (n_g[g] * log(2 * pi()) + logdet + quad);
    }
  }
}
