// Poisson regression with hierarchical intercept (varying effect)
functions {
  real integrand(real z, real notused, array[] real theta,
               array[] real X_i, array[] int y_i) {
    real sigmaz = theta[1];
    real mu_i = theta[2];
    real p = exp(normal_lpdf(z | 0, sigmaz) + poisson_log_lpmf(y_i | z + mu_i));
    return (is_inf(p) || is_nan(p)) ? 0 : p;
  }
}
data {
  int<lower=0> N;           // number of data points
  int<lower=0> P;           // number of covariates
  matrix[N,P] X;            // covariates
  array[N] int<lower=0> y;  // target
  vector[N] offsett;        // offset (offset variable name is reserved)
  real integrate_1d_reltol;
}
parameters {
  real alpha;               // intercept
  vector[P] beta;           // slope
  vector[N] z;              // individual intercept (varying effect)
  real<lower=0> sigmaz;     // prior scale for z
}
model {
  // Normalized priors with target += _lpdf. See poisson_vi.stan.
  target += normal_lpdf(alpha  | 0, 1);
  target += normal_lpdf(beta   | 0, 1);
  target += normal_lpdf(z      | 0, sigmaz);
  target += normal_lpdf(sigmaz | 0, 1);
  // observation model (poisson_log_glm is already normalized)
  target += poisson_log_glm_lpmf(y | X, z + offsett + alpha, beta);
}
generated quantities {
  // log_lik for PSIS-LOO
  vector[N] log_lik;
  vector[N] y_rep;
  vector[N] y_loorep;
  vector[N] y_d_0;
  for (i in 1:N) {
    // With z as posterior draws, this log_lik is difficult for PSIS-LOO (and WAIC):
    // log_lik[i] = poisson_log_glm_lpmf({y[i]} | X[i,], z[i]+offsett[i]+alpha, beta);
    // Posterior predictive replicates conditional on p(z[i] | y[i]).
    // With the non-integrated log_lik above and PSIS-LOO they give draws from the
    // LOO predictive distribution in theory, but the distribution of the
    // ratios from that log_lik is bad.
    real mu_i = offsett[i] + alpha + X[i,]*beta;
    y_rep[i] = poisson_log_rng(z[i] + mu_i);
    // 1D adaptive quadrature integrates each z[i] out. This gives a more
    // stable log_lik and more stable importance ratios.
    log_lik[i] = log(integrate_1d(integrand,
                              negative_infinity(),
                              positive_infinity(),
                              append_array({sigmaz}, {mu_i}),
			      {0}, // not used, but an empty array not allowed
			      {y[i]},
			      integrate_1d_reltol));
    // LOO predictive replicates conditional on p(z[i] | sigmaz, mu_i).
    // With the integrated log_lik and PSIS-LOO they give
    // more stable LOO predictive distributions.
    y_loorep[i] = poisson_log_rng(normal_rng(0, sigmaz) + mu_i);
    // probability of zero, for calibration checks
    y_d_0[i] = integrate_1d(integrand,
                            negative_infinity(),
                            positive_infinity(),
                            append_array({sigmaz}, {mu_i}),
			                      {0}, // not used, but an empty array not allowed
			                      {0},
			                      integrate_1d_reltol);
  }
}
