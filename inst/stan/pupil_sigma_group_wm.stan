// Distributional gaussian LMM (pupil_sigma: p_size ~ load + (load|subj),
// sigma ~ (1|subj)), weighted + MixIS LOGO toggle.
// log_lik_g_cond[N_1] = per-subject joint conditional het-gaussian log_lik.

functions {
  matrix scale_r_cor(matrix z, vector SD, matrix L) {
    return transpose(diag_pre_multiply(SD, L) * z);
  }
}
data {
  int<lower=1> N;
  vector[N] Y;
  vector<lower=0>[N] weights;
  int<lower=1> K;
  matrix[N, K] X;
  int<lower=1> Kc;
  int<lower=1> N_1;
  int<lower=1> M_1;
  array[N] int<lower=1> J_1;
  vector[N] Z_1_1;
  vector[N] Z_1_2;
  int<lower=1> NC_1;
  int<lower=1> N_2;
  int<lower=1> M_2;
  array[N] int<lower=1> J_2;
  vector[N] Z_2_sigma_1;
  int prior_only;
  int<lower=0,upper=1> mixis;
}
transformed data {
  matrix[N, Kc] Xc;
  vector[Kc] means_X;
  for (i in 2:K) {
    means_X[i - 1] = mean(X[, i]);
    Xc[, i - 1] = X[, i] - means_X[i - 1];
  }
}
parameters {
  vector[Kc] b;
  real Intercept;
  real Intercept_sigma;
  vector<lower=0>[M_1] sd_1;
  matrix[M_1, N_1] z_1;
  cholesky_factor_corr[M_1] L_1;
  vector<lower=0>[M_2] sd_2;
  array[M_2] vector[N_2] z_2;
}
transformed parameters {
  matrix[N_1, M_1] r_1 = scale_r_cor(z_1, sd_1, L_1);
  vector[N_1] r_1_1 = r_1[, 1];
  vector[N_1] r_1_2 = r_1[, 2];
  vector[N_2] r_2_sigma_1 = (sd_2[1] * (z_2[1]));
  real lprior = 0;
  lprior += student_t_lpdf(Intercept | 3, -0.1, 2.5);
  lprior += student_t_lpdf(Intercept_sigma | 3, 0, 2.5);
  lprior += student_t_lpdf(sd_1 | 3, 0, 2.5)
    - 2 * student_t_lccdf(0 | 3, 0, 2.5);
  lprior += lkj_corr_cholesky_lpdf(L_1 | 1);
  lprior += student_t_lpdf(sd_2 | 3, 0, 2.5)
    - 1 * student_t_lccdf(0 | 3, 0, 2.5);
}
model {
  if (!prior_only) {
    vector[N] mu = rep_vector(0.0, N);
    vector[N] lsig = rep_vector(0.0, N);
    mu += Intercept + Xc * b;
    lsig += Intercept_sigma;
    for (n in 1:N) {
      mu[n]   += r_1_1[J_1[n]] * Z_1_1[n] + r_1_2[J_1[n]] * Z_1_2[n];
      lsig[n] += r_2_sigma_1[J_2[n]] * Z_2_sigma_1[n];
    }
    vector[N] log_lik;
    for (n in 1:N) {
      log_lik[n] = normal_lpdf(Y[n] | mu[n], exp(lsig[n]));
    }
    target += sum(weights .* log_lik);
    if (mixis) {
      vector[N_1] log_lik_g_cond = rep_vector(0.0, N_1);
      for (n in 1:N) log_lik_g_cond[J_1[n]] += log_lik[n];
      target += log_sum_exp(-log_lik_g_cond);
    }
  }
  target += lprior;
  target += std_normal_lpdf(to_vector(z_1));
  target += std_normal_lpdf(z_2[1]);
}
generated quantities {
  real b_Intercept = Intercept - dot_product(means_X, b);
  vector[N] log_lik;
  vector[N_1] log_lik_g_cond = rep_vector(0.0, N_1);
  {
    vector[N] mu = rep_vector(0.0, N);
    vector[N] lsig = rep_vector(0.0, N);
    mu += Intercept + Xc * b;
    lsig += Intercept_sigma;
    for (n in 1:N) {
      mu[n]   += r_1_1[J_1[n]] * Z_1_1[n] + r_1_2[J_1[n]] * Z_1_2[n];
      lsig[n] += r_2_sigma_1[J_2[n]] * Z_2_sigma_1[n];
    }
    for (n in 1:N) {
      log_lik[n] = normal_lpdf(Y[n] | mu[n], exp(lsig[n]));
      log_lik_g_cond[J_1[n]] += log_lik[n];
    }
  }
}
