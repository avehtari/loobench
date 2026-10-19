// Mixture program of the LOGO cell `co2_group`, for the methods `mixis`
// and `mixis_bal`. It is stan/co2_w.stan with three edits:
//
//   1. data: the flag `mixis`. loobench sets it to 0 or 1.
//   2. model: the log-likelihood of each observation goes into the
//      vector `log_lik`, and `target += sum(weights .* log_lik)`
//      replaces the weighted loop.
//   3. model: with `mixis = 1`, the term `log_sum_exp(-log_lik_g_cond)`,
//      where `log_lik_g_cond[g]` is the sum of `log_lik` over the
//      observations of group g (one LOGO fold).
//
// Write the term exactly as `log_sum_exp(-log_lik_g_cond)`: for
// `mixis_bal`, loobench copies the program and changes this term to
// `log_sum_exp(log(mixis_alpha) - log_lik_g_cond)`.
//
// Generated quantities also emit `log_lik` (per observation) and
// `log_lik_g_cond` (per group).
functions {
}
data {
  int<lower=1> N;  // total number of observations
  vector[N] Y;  // response variable
  vector<lower=0>[N] weights;  // model weights
  int<lower=1> K;  // number of population-level effects
  matrix[N, K] X;  // population-level design matrix
  int<lower=1> Kc;  // number of population-level effects after centering
  // data for group-level effects of ID 1
  int<lower=1> N_1;  // number of grouping levels
  int<lower=1> M_1;  // number of coefficients per level
  array[N] int<lower=1> J_1;  // grouping indicator per observation
  // group-level predictor values
  vector[N] Z_1_1;
  int prior_only;  // should the likelihood be ignored?
  int<lower=0,upper=1> mixis;  // edit 1: 1 = mixture target
}
transformed data {
  matrix[N, Kc] Xc;  // centered version of X without an intercept
  vector[Kc] means_X;  // column means of X before centering
  for (i in 2:K) {
    means_X[i - 1] = mean(X[, i]);
    Xc[, i - 1] = X[, i] - means_X[i - 1];
  }
}
parameters {
  vector[Kc] b;  // regression coefficients
  real Intercept;  // temporary intercept for centered predictors
  real<lower=0> sigma;  // dispersion parameter
  vector<lower=0>[M_1] sd_1;  // group-level standard deviations
  array[M_1] vector[N_1] z_1;  // standardized group-level effects
}
transformed parameters {
  vector[N_1] r_1_1;  // actual group-level effects
  // prior contributions to the log posterior
  real lprior = 0;
  r_1_1 = (sd_1[1] * (z_1[1]));
  lprior += student_t_lpdf(Intercept | 3, 28.3, 14.8);
  lprior += student_t_lpdf(sigma | 3, 0, 14.8)
    - 1 * student_t_lccdf(0 | 3, 0, 14.8);
  lprior += student_t_lpdf(sd_1 | 3, 0, 14.8)
    - 1 * student_t_lccdf(0 | 3, 0, 14.8);
}
model {
  // likelihood including constants
  if (!prior_only) {
    // initialize linear predictor term
    vector[N] mu = rep_vector(0.0, N);
    vector[N] log_lik;
    mu += Intercept + Xc * b;
    for (n in 1:N) {
      // add more terms to the linear predictor
      mu[n] += r_1_1[J_1[n]] * Z_1_1[n];
    }
    // edit 2: one log-likelihood term per observation
    for (n in 1:N) {
      log_lik[n] = normal_lpdf(Y[n] | mu[n], sigma);
    }
    target += sum(weights .* log_lik);
    // edit 3: the mixture term over the LOGO folds
    if (mixis) {
      vector[N_1] log_lik_g_cond = rep_vector(0.0, N_1);
      for (n in 1:N) {
        log_lik_g_cond[J_1[n]] += log_lik[n];
      }
      target += log_sum_exp(-log_lik_g_cond);
    }
  }
  // priors including constants
  target += lprior;
  target += std_normal_lpdf(z_1[1]);
}
generated quantities {
  // actual population-level intercept
  real b_Intercept = Intercept - dot_product(means_X, b);
  vector[N] log_lik;
  vector[N_1] log_lik_g_cond = rep_vector(0.0, N_1);
  {
    vector[N] mu = rep_vector(0.0, N);
    mu += Intercept + Xc * b;
    for (n in 1:N) {
      mu[n] += r_1_1[J_1[n]] * Z_1_1[n];
    }
    for (n in 1:N) {
      log_lik[n] = normal_lpdf(Y[n] | mu[n], sigma);
      log_lik_g_cond[J_1[n]] += log_lik[n];
    }
  }
}
