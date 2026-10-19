// Gaussian linear mixed model (sleepstudy: Reaction ~ Days + (Days|Subject))
// with weights and a mixture-IS switch at the subject level for LOGO-CV.
//
// Base: sleep_brms_wm.stan (per-obs MixIS for LOO-CV). The group
// variant differs only in:
//   - model block: aggregates per-obs log_lik into log_lik_g_cond[N_1]
//     by summing over each subject's observations, then uses
//     `target += log_sum_exp(-log_lik_g_cond)` for the MixIS target
//     when `mixis = 1` (instead of log_sum_exp over per-obs log_lik).
//   - generated_quantities: emits log_lik_g_cond[N_1] as the primary
//     LOGO log_lik (conditional on r_g posterior draws). It also emits
//     per-obs log_lik for callers that use it (same output as the
//     brms _wm programs).
//
// Output:
//   log_lik[N]          : per-obs conditional log_lik
//   log_lik_g_cond[N_1] : per-subject joint conditional log_lik
//                         (the LOGO log_lik for use with PSIS-LOGO,
//                         MixIS-LOGO and other LOGO methods)
//
// Notes:
//   - This file does not compute the integrated log_lik_g; the integrated
//     variant is in sleep_brms_integrate_loo.stan as `log_lik_g`.
//   - For `cvbridge` LOGO fold refits: the mixis term uses
//     log_lik_g_cond computed over all obs, irrespective of
//     `weights`. When a fold refit sets weights=0 for a held-out subject,
//     the mixis mixture must also exclude that subject. If not, the
//     proposal targets a different mixture than the LOGO
//     posterior. This program has no subj_in_mixis[N_1] mask for
//     that case.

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
      log_lik[n] = normal_lpdf(Y[n] | mu[n], sigma);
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
      log_lik[n] = normal_lpdf(Y[n] | mu[n], sigma);
      log_lik_g_cond[J_1[n]] += log_lik[n];
    }
  }
}
