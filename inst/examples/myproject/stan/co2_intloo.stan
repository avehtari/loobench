// Integrate-loo program of the LOGO cell `co2_group`, for the integrated
// methods of mode "an" (analytic): psis_int_an, psis_mm_int_an,
// brute_int_an, mixis_int_an, mixis_bal_int_an.
//
// loobench runs only its generated quantities, at the draws of the fit
// of stan/co2_w.stan. So the data and parameters blocks are those of the
// base program, and the model block is not used.
//
// Output: log_lik_g[g] = log p(y_g | theta), the joint log-likelihood of
// group g with its random intercept r_g ~ normal(0, tau) integrated out
// (tau = sd_1[1]). In closed form, y_g is multivariate normal with mean
// mu_g (the population-level part) and covariance
//
//   V_g = sigma^2 I + w w',   w = tau * Z_1_1[obs of g].
//
// With rank one, B = 1 + w'w / sigma^2, u = w'(y_g - mu_g) and
// rr = |y_g - mu_g|^2:
//
//   log det V_g = n_g log sigma^2 + log B
//   (y_g - mu_g)' V_g^-1 (y_g - mu_g) = (rr - u^2 / (sigma^2 B)) / sigma^2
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
    mu += Intercept + Xc * b;
    for (n in 1:N) {
      // add more terms to the linear predictor
      mu[n] += r_1_1[J_1[n]] * Z_1_1[n];
    }
    for (n in 1:N) {
      target += weights[n] * (normal_lpdf(Y[n] | mu[n], sigma));
    }
  }
  // priors including constants
  target += lprior;
  target += std_normal_lpdf(z_1[1]);
}
generated quantities {
  vector[N_1] log_lik_g;
  {
    vector[N] mu_fixed = Intercept + Xc * b;
    real s2 = square(sigma);
    vector[N_1] n_g = rep_vector(0.0, N_1);
    vector[N_1] ww = rep_vector(0.0, N_1);  // w'w per group
    vector[N_1] u = rep_vector(0.0, N_1);   // w'(y_g - mu_g) per group
    vector[N_1] rr = rep_vector(0.0, N_1);  // |y_g - mu_g|^2 per group
    for (n in 1:N) {
      int g = J_1[n];
      real r = Y[n] - mu_fixed[n];
      real w = sd_1[1] * Z_1_1[n];
      n_g[g] += 1;
      ww[g] += square(w);
      u[g] += w * r;
      rr[g] += square(r);
    }
    for (g in 1:N_1) {
      real B = 1 + ww[g] / s2;
      real quad = (rr[g] - square(u[g]) / (s2 * B)) / s2;
      real logdet = n_g[g] * log(s2) + log(B);
      log_lik_g[g] = -0.5 * (n_g[g] * log(2 * pi()) + logdet + quad);
    }
  }
}
