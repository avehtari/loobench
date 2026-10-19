// verbagg_group_wm.stan
//
// Same as verbagg_brms_wm.stan but the MixIS target operates at the
// subject level (LOGO) instead of per-obs (LOO):
//   target += log_sum_exp(-log_lik_g_cond)
// where log_lik_g_cond[g] = sum over obs in subject g of log_lik[n].
//
// Output:
//   log_lik[N]          : per-obs conditional log_lik (for callers)
//   log_lik_g_cond[N_1] : per-subject joint conditional log_lik
//                         (the LOGO log_lik for PSIS-LOGO, MixIS-LOGO, others)

functions {
  matrix scale_r_cor(matrix z, vector SD, matrix L) {
    return transpose(diag_pre_multiply(SD, L) * z);
  }
}
data {
  int<lower=1> N;
  array[N] int Y;
  vector<lower=0>[N] weights;
  int<lower=2> nthres;
  int<lower=1> K;
  matrix[N, K] X;
  int<lower=1> Kc;
  int<lower=1> N_1;
  int<lower=1> M_1;
  array[N] int<lower=1> J_1;
  vector[N] Z_1_1; vector[N] Z_1_2; vector[N] Z_1_3;
  vector[N] Z_1_4; vector[N] Z_1_5;
  int<lower=1> NC_1;
  int prior_only;
  int<lower=0,upper=1> mixis;  // 1 = per-subject LOGO MixIS target
}
transformed data {
  matrix[N, Kc] Xc;
  vector[Kc] means_X;
  for (i in 1:K) {
    means_X[i] = mean(X[, i]);
    Xc[, i] = X[, i] - means_X[i];
  }
}
parameters {
  vector[Kc] b;
  ordered[nthres] Intercept;
  vector<lower=0>[M_1] sd_1;
  matrix[M_1, N_1] z_1;
  cholesky_factor_corr[M_1] L_1;
}
transformed parameters {
  real disc = 1;
  matrix[N_1, M_1] r_1 = scale_r_cor(z_1, sd_1, L_1);
  vector[N_1] r_1_1 = r_1[, 1];
  vector[N_1] r_1_2 = r_1[, 2];
  vector[N_1] r_1_3 = r_1[, 3];
  vector[N_1] r_1_4 = r_1[, 4];
  vector[N_1] r_1_5 = r_1[, 5];
  real lprior = 0;
  lprior += student_t_lpdf(Intercept | 3, 0, 2.5);
  lprior += student_t_lpdf(sd_1 | 3, 0, 2.5)
    - 5 * student_t_lccdf(0 | 3, 0, 2.5);
  lprior += lkj_corr_cholesky_lpdf(L_1 | 1);
}
model {
  if (!prior_only) {
    vector[N] mu = rep_vector(0.0, N);
    mu += Xc * b;
    for (n in 1:N) {
      mu[n] += r_1_1[J_1[n]] * Z_1_1[n] + r_1_2[J_1[n]] * Z_1_2[n]
             + r_1_3[J_1[n]] * Z_1_3[n] + r_1_4[J_1[n]] * Z_1_4[n]
             + r_1_5[J_1[n]] * Z_1_5[n];
    }
    vector[N] log_lik;
    for (n in 1:N) {
      log_lik[n] = ordered_logistic_lpmf(Y[n] | mu[n], Intercept);
    }
    target += sum(weights .* log_lik);
    if (mixis) {
      // Aggregate per-obs log_lik into per-subject log_lik_g_cond.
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
  vector[nthres] b_Intercept = Intercept + dot_product(means_X, b);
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
    mu += Xc * b;
    for (n in 1:N) {
      mu[n] += r_1_1[J_1[n]] * Z_1_1[n] + r_1_2[J_1[n]] * Z_1_2[n]
             + r_1_3[J_1[n]] * Z_1_3[n] + r_1_4[J_1[n]] * Z_1_4[n]
             + r_1_5[J_1[n]] * Z_1_5[n];
    }
    for (n in 1:N) {
      log_lik[n] = ordered_logistic_lpmf(Y[n] | mu[n], Intercept);
      log_lik_g_cond[J_1[n]] += log_lik[n];
    }
  }
}
