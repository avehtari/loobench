// Student-t linear mixed model (sleepstudy with Student-t errors:
// Reaction ~ Days + (Days|Subject), family = student) with weights and
// a mixture-IS switch at the subject level for LOGO-CV.
//
// Mixture program of the `sleep_t_group` cell, the heavy-tailed version
// of `sleep_group_wm.stan`.  It is that file with a student_t
// observation density and the `nu` parameter + prior of
// `sleep_t_brms_w.stan`.  Mean
// structure, weights, the MixIS aggregation and the outputs are
// identical, so that the two programs differ only in the tails.
//
//   - model block: aggregates per-obs log_lik into log_lik_g_cond[N_1]
//     by summing over each subject's observations, then uses
//     `target += log_sum_exp(-log_lik_g_cond)` for the MixIS target
//     when `mixis = 1`.
//   - generated quantities: emits log_lik_g_cond[N_1] as the primary
//     LOGO log_lik, plus per-obs log_lik.
//
// Output:
//   log_lik[N]          - per-obs conditional log_lik
//   log_lik_g_cond[N_1] - per-subject joint conditional log_lik
//
// Notes:
//   - Does not compute the integrated log_lik_g; the integrated variant
//     is `sleep_t_brms_integrate_loo_gh.stan`.
//   - The `subj_in_mixis` caveat of sleep_group_wm.stan
//     applies here too: the mixis term uses log_lik_g_cond over all
//     obs irrespective of `weights`.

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
  int prior_only;
  int<lower=0,upper=1> mixis;  // 1 = MixIS LOGO-mixture target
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
  real<lower=0> sigma;
  real<lower=1> nu;
  vector<lower=0>[M_1] sd_1;
  matrix[M_1, N_1] z_1;
  cholesky_factor_corr[M_1] L_1;
}
transformed parameters {
  matrix[N_1, M_1] r_1;
  vector[N_1] r_1_1;
  vector[N_1] r_1_2;
  real lprior = 0;
  r_1 = scale_r_cor(z_1, sd_1, L_1);
  r_1_1 = r_1[, 1];
  r_1_2 = r_1[, 2];
  lprior += student_t_lpdf(Intercept | 3, 303.2, 65.5);
  lprior += student_t_lpdf(sigma | 3, 0, 65.5)
    - 1 * student_t_lccdf(0 | 3, 0, 65.5);
  lprior += gamma_lpdf(nu | 2, 0.1)
    - 1 * gamma_lccdf(1 | 2, 0.1);
  lprior += student_t_lpdf(sd_1 | 3, 0, 65.5)
    - 2 * student_t_lccdf(0 | 3, 0, 65.5);
  lprior += lkj_corr_cholesky_lpdf(L_1 | 1);
}
model {
  if (!prior_only) {
    vector[N] mu = rep_vector(0.0, N);
    mu += Intercept + Xc * b;
    for (n in 1:N) {
      mu[n] += r_1_1[J_1[n]] * Z_1_1[n] + r_1_2[J_1[n]] * Z_1_2[n];
    }
    vector[N] log_lik;
    for (n in 1:N) {
      log_lik[n] = student_t_lpdf(Y[n] | nu, mu[n], sigma);
    }
    target += sum(weights .* log_lik);

    if (mixis) {
      // Subject-level joint conditional log_lik for the MixIS target.
      vector[N_1] log_lik_g_cond = rep_vector(0.0, N_1);
      for (n in 1:N) {
        log_lik_g_cond[J_1[n]] += log_lik[n];
      }
      target += log_sum_exp(-log_lik_g_cond);
    }
  }
  target += lprior;
  target += std_normal_lpdf(to_vector(z_1));
}
generated quantities {
  real b_Intercept = Intercept - dot_product(means_X, b);
  corr_matrix[M_1] Cor_1 = multiply_lower_tri_self_transpose(L_1);
  vector<lower=-1,upper=1>[NC_1] cor_1;
  for (k in 1:M_1) {
    for (j in 1:(k - 1)) {
      cor_1[choose(k - 1, 2) + j] = Cor_1[j, k];
    }
  }
  vector[N] log_lik;
  vector[N_1] log_lik_g_cond = rep_vector(0.0, N_1);
  {
    vector[N] mu = rep_vector(0.0, N);
    mu += Intercept + Xc * b;
    for (n in 1:N) {
      mu[n] += r_1_1[J_1[n]] * Z_1_1[n] + r_1_2[J_1[n]] * Z_1_2[n];
    }
    for (n in 1:N) {
      log_lik[n] = student_t_lpdf(Y[n] | nu, mu[n], sigma);
      log_lik_g_cond[J_1[n]] += log_lik[n];
    }
  }
}
