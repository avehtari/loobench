// generated with brms 2.23.1
functions {
  // sum(ll) + log_sum_exp(log_alpha - ll), the likelihood plus the
  // MixIS mixture term, without cancellation. In the written form
  // `sum(ll) + log_sum_exp(-ll)`, one ll[j] near -1e19 rounds away the
  // other terms (one unit in the last place is about 2e3 there); the
  // target then has a false mode. Here the term of the largest fold j
  // cancels exactly: ll[j] + (log_alpha[j] - ll[j]) = log_alpha[j].
  real mixis_term(vector ll, vector log_alpha) {
    int n = rows(ll);
    vector[n] t = log_alpha - ll;
    int j = 1;
    for (i in 2:n) {
      if (t[i] > t[j]) j = i;
    }
    real s = log_alpha[j] + log_sum_exp(t - t[j]);
    for (i in 1:n) {
      if (i != j) s += ll[i];
    }
    return s;
  }
}
data {
  int<lower=1> N;  // total number of observations
  array[N] int Y;  // response variable
  vector<lower=0>[N] weights;  // model weights
  int<lower=1> K;  // number of population-level effects
  matrix[N, K] X;  // population-level design matrix
  int<lower=1> Kc;  // number of population-level effects after centering
  vector[N] offsets;
  // data for group-level effects of ID 1
  int<lower=1> N_1;  // number of grouping levels
  int<lower=1> M_1;  // number of coefficients per level
  array[N] int<lower=1> J_1;  // grouping indicator per observation
  // group-level predictor values
  vector[N] Z_1_1;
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
  vector<lower=0>[M_1] sd_1;  // group-level standard deviations
  array[M_1] vector[N_1] z_1;  // standardized group-level effects
}
transformed parameters {
  vector[N_1] r_1_1;  // actual group-level effects
  // prior contributions to the log posterior
  real lprior = 0;
  r_1_1 = (sd_1[1] * (z_1[1]));
  lprior += normal_lpdf(b | 0, 1);
  lprior += normal_lpdf(Intercept | 0, 1);
  lprior += normal_lpdf(sd_1 | 0, 1)
    - 1 * normal_lccdf(0 | 0, 1);
}
model {
  // likelihood including constants
  if (!prior_only) {
    // initialize linear predictor term
    vector[N] mu = rep_vector(0.0, N);
    mu += Intercept + Xc * b + offsets;
    for (n in 1:N) {
      // add more terms to the linear predictor
      mu[n] += r_1_1[J_1[n]] * Z_1_1[n];
    }
    vector[N] log_lik;
    for (n in 1:N) {
      log_lik[n] = poisson_log_lpmf(Y[n] | mu[n]);
    }
    if (mixis) {
      // the likelihood and the mixture term in one expression
      target += sum((weights - 1) .* log_lik)
                + mixis_term(log_lik, rep_vector(0.0, N));
    } else {
      target += sum(weights .* log_lik);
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
  {
    // initialize linear predictor term
    vector[N] mu = rep_vector(0.0, N);
    mu += Intercept + Xc * b + offsets;
    for (n in 1:N) {
      // add more terms to the linear predictor
      mu[n] += r_1_1[J_1[n]] * Z_1_1[n];
    }
    for (n in 1:N) {
      log_lik[n] = poisson_log_lpmf(Y[n] | mu[n]);
    }
  }
}

