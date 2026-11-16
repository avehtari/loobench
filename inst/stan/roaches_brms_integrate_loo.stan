// roaches_brms_integrate_loo.stan --- integrated per-observation LOO
// log_lik for the `roaches` cell: Poisson regression with a
// per-observation varying intercept (brms formula `y ~ sqrt_roach1 +
// treatment + senior + offset(log(exposure2)) + (1 | obs_id)`; 262
// observations, 262 levels).
//
// The program supplies `vector[N] log_lik`, the observation's own
// varying intercept integrated out, as standalone generated quantities on
// the draws of a roaches_brms_w.stan fit (psis_int_qu on the full fit,
// brute_int_qu on a fold refit).
//
// In sleep and nabiximols a level holds many observations, and the
// integrated quantity conditions on the rest of the group:
//     log_lik[n] = log p(y_n | y_{g\n}, θ) = log L_full_g − log L_loo_{g,n}.
// Here each level holds one observation, so the marginal is
//     log_lik[n] = log ∫ Poisson(y_n | exp(mu_n + r)) N(r | 0, sd_1[1]) dr.
// The `reject()` in transformed data enforces that structure.
//
// The integrand is that of poisson_vi_integrate.stan (the roaches
// `psis_marg` program), the same data model in another
// parameterisation:
//     poisson_vi_integrate : alpha, beta,      vector[N] z, sigmaz
//     roaches_brms_w       : Intercept, b, sd_1, z_1  (r_1_1 = sd_1[1]*z_1[1])
// generate_quantities() pairs the fitted-params columns with the
// constrained parameter names, so the `parameters` block is identical to
// that of roaches_brms_w.stan.
functions {
  // exp(log N(z | 0, sigma) + log Poisson(y | exp(mu + z))), guarded.
  // Transcribed from poisson_vi_integrate.stan::integrand, including its
  // is_inf/is_nan -> 0 guard: for large counts the product underflows and
  // Boost's quadrature must see a finite 0 rather than NaN.
  real roach_integrand(real z, real notused, array[] real theta,
                       array[] real x_r, array[] int y_i) {
    real sigma = theta[1];
    real mu    = theta[2];
    real p = exp(normal_lpdf(z | 0, sigma) + poisson_log_lpmf(y_i | z + mu));
    return (is_inf(p) || is_nan(p)) ? 0 : p;
  }
}
data {
  int<lower=1> N;                      // total number of observations
  array[N] int Y;                      // response variable
  vector<lower=0>[N] weights;          // model weights (unused here)
  int<lower=1> K;                      // number of population-level effects
  matrix[N, K] X;                      // population-level design matrix
  int<lower=1> Kc;                     // ... after centering
  vector[N] offsets;
  // data for group-level effects of ID 1
  int<lower=1> N_1;                    // number of grouping levels
  int<lower=1> M_1;                    // number of coefficients per level
  array[N] int<lower=1> J_1;           // grouping indicator per observation
  vector[N] Z_1_1;                     // group-level predictor values
  int prior_only;
  // quadrature control (LB_INTEGRATE_CONTROLS, R/adapter_integrated.R)
  real<lower=0> integrate_1d_reltol;
}
transformed data {
  matrix[N, Kc] Xc;                    // centered X without an intercept
  vector[Kc] means_X;                  // column means of X before centering
  for (i in 2:K) {
    means_X[i - 1] = mean(X[, i]);
    Xc[, i - 1] = X[, i] - means_X[i - 1];
  }
  // The program assumes one observation per level and a plain varying
  // intercept. The reject stops a pass on data with another structure;
  // grouped data needs the L_full_g / L_loo_{g,n} ratio form of sleep.
  {
    array[N_1] int cnt = rep_array(0, N_1);
    for (n in 1:N) cnt[J_1[n]] += 1;
    for (g in 1:N_1)
      if (cnt[g] != 1)
        reject("roaches_brms_integrate_loo: level ", g, " has ", cnt[g],
               " observations; this file assumes exactly 1 ",
               "(per-observation varying intercept)");
    for (n in 1:N)
      if (Z_1_1[n] != 1.0)
        reject("roaches_brms_integrate_loo: Z_1_1[", n, "] = ", Z_1_1[n],
               "; this file assumes a plain varying INTERCEPT (Z == 1)");
  }
}
parameters {
  // MUST match roaches_brms_w.stan exactly — generate_quantities() pairs
  // fitted-params columns to these constrained names.
  vector[Kc] b;                        // regression coefficients
  real Intercept;                      // temporary intercept for centered predictors
  vector<lower=0>[M_1] sd_1;           // group-level standard deviations
  array[M_1] vector[N_1] z_1;          // standardized group-level effects
}
transformed parameters {
  vector[N_1] r_1_1;                   // actual group-level effects
  real lprior = 0;
  r_1_1 = (sd_1[1] * (z_1[1]));
  lprior += normal_lpdf(b | 0, 1);
  lprior += normal_lpdf(Intercept | 0, 1);
  lprior += normal_lpdf(sd_1 | 0, 1)
    - 1 * normal_lccdf(0 | 0, 1);
}
model {
  // Kept identical to roaches_brms_w.stan so this file is also a valid
  // standalone model (useful for validating the marginal directly).
  // NOT executed under generate_quantities().
  if (!prior_only) {
    vector[N] mu = rep_vector(0.0, N);
    mu += Intercept + Xc * b + offsets;
    for (n in 1:N) {
      mu[n] += r_1_1[J_1[n]] * Z_1_1[n];
    }
    for (n in 1:N) {
      target += weights[n] * (poisson_log_lpmf(Y[n] | mu[n]));
    }
  }
  target += lprior;
  target += std_normal_lpdf(z_1[1]);
}
generated quantities {
  real b_Intercept = Intercept - dot_product(means_X, b);
  // Integrated per-observation LOO log_lik. No `log_lik_g`: with one
  // observation per level it would equal this vector.
  vector[N] log_lik;
  {
    vector[N] mu_fixed = Intercept + Xc * b + offsets;
    for (n in 1:N) {
      log_lik[n] = log(integrate_1d(roach_integrand,
                                    negative_infinity(),
                                    positive_infinity(),
                                    append_array({sd_1[1]}, {mu_fixed[n]}),
                                    {0.0},        // x_r unused; empty not allowed
                                    {Y[n]},
                                    integrate_1d_reltol));
    }
  }
}
