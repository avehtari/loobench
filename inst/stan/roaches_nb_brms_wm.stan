// generated with brms 2.23.1
functions {
}
data {
  int<lower=1> N;  // total number of observations
  array[N] int Y;  // response variable
  vector<lower=0>[N] weights;  // model weights
  int<lower=1> K;  // number of population-level effects
  matrix[N, K] X;  // population-level design matrix
  int<lower=1> Kc;  // number of population-level effects after centering
  vector[N] offsets;
  int prior_only;  // should the likelihood be ignored?
  int<lower=0,upper=1> mixis;  // 1 = MixIS LOO-mixture target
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
  real<lower=0> shape;  // shape parameter
}
transformed parameters {
  // prior contributions to the log posterior
  real lprior = 0;
  lprior += normal_lpdf(b | 0, 1);
  lprior += student_t_lpdf(Intercept | 3, 1.11253848764703, 4.4);
  lprior += inv_gamma_lpdf(shape | 0.4, 0.3);
}
model {
  // likelihood including constants
  if (!prior_only) {
    // initialize linear predictor term
    vector[N] mu = rep_vector(0.0, N);
    mu += Intercept + Xc * b + offsets;
    vector[N] log_lik;
    for (n in 1:N) {
      log_lik[n] = neg_binomial_2_log_lpmf(Y[n] | mu[n], shape);
    }
    target += sum(weights .* log_lik);
    if (mixis) {
      target += log_sum_exp(-log_lik);
    }
  }
  // priors including constants
  target += lprior;
}
generated quantities {
  // actual population-level intercept
  real b_Intercept = Intercept - dot_product(means_X, b);
  vector[N] log_lik;
  {
    // initialize linear predictor term
    vector[N] mu = rep_vector(0.0, N);
    mu += Intercept + Xc * b + offsets;
    for (n in 1:N) {
      log_lik[n] = neg_binomial_2_log_lpmf(Y[n] | mu[n], shape);
    }
  }
}

