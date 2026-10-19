// Gaussian LMM (pupil), weighted, with a MixIS LOGO toggle:
// weights and a subject-level mixture-IS toggle for LOGO-CV.
//
// Base: pupil_brms_w.stan, with the per-obs MixIS term of the LOO
// mixture programs (`*_brms_wm.stan`). The group variant has two
// differences:
//   - model block: sums the per-obs log_lik over the observations of
//     each subject into log_lik_g_cond[N_1]. When `mixis = 1`, it uses
//     `target += log_sum_exp(-log_lik_g_cond)` for the MixIS target
//     (in place of log_sum_exp over the per-obs log_lik).
//   - generated_quantities: emits log_lik_g_cond[N_1] as the primary
//     LOGO log_lik (conditional on r_g posterior draws). It also emits
//     the per-obs log_lik for downstream consumers that use it
//     (same as the brms _wm output schema).
//
// Output:
//   log_lik[N]          : per-obs conditional log_lik
//   log_lik_g_cond[N_1] : per-subject joint conditional log_lik
//                         (the LOGO log_lik for PSIS-LOGO,
//                         MixIS-LOGO and other methods)
//
// Notes:
//   - This file does not compute an integrated log_lik_g. The integrated
//     variant is in pupil_brms_integrate_loo.stan as `log_lik_g`.
//   - For cvbridge LOGO fold refits: the mixis term uses
//     log_lik_g_cond over all obs and ignores `weights`. When a fold
//     refit sets weights=0 for a held-out subject, the mixis mixture
//     should also exclude that subject. Otherwise the proposal targets a
//     mixture that differs from the LOGO posterior. This program has
//     no subj_in_mixis[N_1] mask for that case.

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
  lprior += student_t_lpdf(Intercept | 3, -0.1, 2.5);
  lprior += student_t_lpdf(sigma | 3, 0, 2.5)
    - 1 * student_t_lccdf(0 | 3, 0, 2.5);
  lprior += student_t_lpdf(sd_1 | 3, 0, 2.5)
    - 2 * student_t_lccdf(0 | 3, 0, 2.5);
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
