// Beta-binomial varying-intercept model (nabiximols) with weights and a
// subject-level mixture-IS toggle for LOGO-CV.
//
// Base: nabiximols_brms_wm.stan (per-obs MixIS for LOO-CV). The group
// variant has two differences:
//   - model block: sums the per-obs log_lik within each subject into
//     log_lik_g_cond[N_1]. When `mixis = 1`, it uses
//     `target += log_sum_exp(-log_lik_g_cond)` for the MixIS target.
//   - generated_quantities: emits log_lik_g_cond[N_1] as the primary
//     LOGO log_lik (conditional on r_1_1 posterior draws).
//
// Output:
//   log_lik[N]          : per-obs conditional log_lik
//   log_lik_g_cond[N_1] : per-subject joint conditional log_lik
//
// The sleep_group_wm.stan header describes how weights and mixis
// interact in bridge-LOGO fold refits.

functions {
}
data {
  int<lower=1> N;
  array[N] int Y;
  array[N] int trials;
  vector<lower=0>[N] weights;
  int<lower=1> K;
  matrix[N, K] X;
  int<lower=1> Kc;
  int<lower=1> N_1;
  int<lower=1> M_1;
  array[N] int<lower=1> J_1;
  vector[N] Z_1_1;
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
  real<lower=0> phi;
  vector<lower=0>[M_1] sd_1;
  array[M_1] vector[N_1] z_1;
}
transformed parameters {
  vector[N_1] r_1_1;
  real lprior = 0;
  r_1_1 = (sd_1[1] * (z_1[1]));
  lprior += normal_lpdf(b | 0, 3);
  lprior += normal_lpdf(Intercept | 0, 3);
  lprior += gamma_lpdf(phi | 0.01, 0.01);
  lprior += student_t_lpdf(sd_1 | 3, 0, 2.5)
    - 1 * student_t_lccdf(0 | 3, 0, 2.5);
}
model {
  if (!prior_only) {
    vector[N] mu = rep_vector(0.0, N);
    mu += Intercept + Xc * b;
    for (n in 1:N) {
      mu[n] += r_1_1[J_1[n]] * Z_1_1[n];
    }
    mu = inv_logit(mu);
    vector[N] log_lik;
    for (n in 1:N) {
      log_lik[n] = beta_binomial_lpmf(Y[n] | trials[n], mu[n] .* phi, (1 - mu[n]) .* phi);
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
  target += std_normal_lpdf(z_1[1]);
}
generated quantities {
  real b_Intercept = Intercept - dot_product(means_X, b);
  vector[N] log_lik;
  vector[N_1] log_lik_g_cond = rep_vector(0.0, N_1);
  {
    vector[N] mu = rep_vector(0.0, N);
    mu += Intercept + Xc * b;
    for (n in 1:N) {
      mu[n] += r_1_1[J_1[n]] * Z_1_1[n];
    }
    mu = inv_logit(mu);
    for (n in 1:N) {
      log_lik[n] = beta_binomial_lpmf(Y[n] | trials[n], mu[n] .* phi, (1 - mu[n]) .* phi);
      log_lik_g_cond[J_1[n]] += log_lik[n];
    }
  }
}
