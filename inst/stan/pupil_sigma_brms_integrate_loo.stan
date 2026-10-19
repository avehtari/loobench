// Distributional gaussian LMM (pupil_sigma:
//   p_size ~ load + (load | subj),  sigma ~ (1 | subj)),
// integrated-LOGO log_lik by a conditional analytic integral and 1-D
// Gauss-Hermite quadrature.
//
// The per-subject LOGO marginal integrates out the 3 per-subject latents
// (r_int, r_load, r_logsigma).  The joint is not log-concave in
// (mu-block, log-sigma), so the 3-D embedded Laplace diverges.  The
// model is conditionally linear-gaussian.  Fix the per-subject
// log-sigma s = r_logsigma_g; then sigma_g = exp(gamma + s) is constant
// within the subject, because sigma ~ (1|subj) has an intercept-only design
// Z_2_sigma_1 == 1.  Given s, the 2-D mu-block (r_int, r_load) ~
// N(0, Sigma_mu) has an analytic integral:
//
//   Y_g | s  ~  N( mu_fixed_g ,  sigma_g(s)^2 I_{n_g} + Z_g Sigma_mu Z_g' )
//
// a multivariate-normal marginal, heteroscedastic across subjects.
// Gauss-Hermite quadrature computes the remaining 1-D integral over
// s ~ N(0, tau^2) (tau = sd_2[1]).  The integrating measure is exactly
// gaussian, so GH is the applicable rule, with spectral accuracy:
//
//   log_lik_g[g] = log INT N(Y_g | mu_fixed_g, V_g(s)) N(s|0,tau^2) ds
//                = -0.5 log(pi)
//                  + log_sum_exp_k[ log w_k
//                       + MVN_lpdf(Y_g | mu_fixed_g, V_g(sigma_k)) ]
//   sigma_k = exp(gamma + sqrt(2) tau x_k),  (x_k, w_k) GH nodes/weights.
//
// The MVN density uses the matrix-determinant lemma and the Woodbury
// identity on the rank-2 update.  Each (subject, node) then needs a 2x2
// solve in place of an n_g x n_g cholesky:
//
//   M     = Sigma_mu^{-1} + Z_g'Z_g / sigma_k^2          (2x2)
//   r'V^{-1}r = r'r/sigma_k^2 - (Z_g'r)' M^{-1} (Z_g'r)/sigma_k^4
//   log|V|    = 2 n_g log(sigma_k) + log|Sigma_mu| + log|M|
//
// This is an exact LOGO marginal (analytic mu-block).  n_gh controls the
// GH error of the 1-D sigma integral, and for this smooth integrand that
// error is negligible.  It is the per-cell reference for pupil_sigma;
// the embedded Laplace does not apply here (see above).  Registry
// integration = "an".
//
// The worker supplies gh_x / gh_w / n_gh in the standata (gauss_hermite
// nodes, physicists' convention: raw abscissae, weights summing to
// sqrt(pi)).  A probabilists' helper gives a wrong integral with no error.
//
// Node count: do not mix node counts within one set of results.
// A top-up, resume or gap-fill must use the node count of the results
// it extends; a full sweep of the cell uses the registry value (15) for
// every arm.  The header of `pupil_sigma_group_marginal_w.stan` has the
// full explanation and the measured error-vs-nodes table; do not copy
// it here.
//
// This file's integral is in `generated quantities`, so the node
// count affects `log_lik_g` (the psis_int_an estimate) but not
// sampling.  The reference-side file's integral is in the model block,
// where it affects sampling.  Base Gaussian analytic marginal:
// pupil_brms_integrate_loo.stan; sigma-block structure:
// pupil_sigma_brms_w.stan.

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
  // Gauss-Hermite quadrature nodes (physicists': weight exp(-x^2)) for
  // the 1-D integral over the per-subject log-sigma latent.
  int<lower=1> n_gh;
  vector[n_gh] gh_x;
  vector<lower=0>[n_gh] gh_w;
}
transformed data {
  matrix[N, Kc] Xc;
  vector[Kc] means_X;
  for (i in 2:K) {
    means_X[i - 1] = mean(X[, i]);
    Xc[, i - 1] = X[, i] - means_X[i - 1];
  }
  array[N_1] int subj_size = rep_array(0, N_1);
  for (n in 1:N) subj_size[J_1[n]] += 1;
  int max_ng = max(subj_size);
  array[N_1, max_ng] int subj_obs = rep_array(0, N_1, max_ng);
  {
    array[N_1] int subj_ptr = rep_array(0, N_1);
    for (n in 1:N) {
      int g = J_1[n];
      subj_ptr[g] += 1;
      subj_obs[g, subj_ptr[g]] = n;
    }
  }
  // ZtZ and (ZtZ)^-1 per subject: data only, so they are computed here
  // and not in the per-evaluation path.
  vector[N_1] ZtZ_a = rep_vector(0, N_1);
  vector[N_1] ZtZ_b = rep_vector(0, N_1);
  vector[N_1] ZtZ_d = rep_vector(0, N_1);
  for (n in 1:N) {
    int g = J_1[n];
    ZtZ_a[g] += square(Z_1_1[n]);
    ZtZ_b[g] += Z_1_1[n] * Z_1_2[n];
    ZtZ_d[g] += square(Z_1_2[n]);
  }
  vector[N_1] ZtZi_a; vector[N_1] ZtZi_b; vector[N_1] ZtZi_d;
  for (g in 1:N_1) {
    real dz = ZtZ_a[g] * ZtZ_d[g] - square(ZtZ_b[g]);
    ZtZi_a[g] =  ZtZ_d[g] / dz;
    ZtZi_b[g] = -ZtZ_b[g] / dz;
    ZtZi_d[g] =  ZtZ_a[g] / dz;
  }
  vector[n_gh] gh_logw = log(gh_w);
  real half_log_pi = 0.5 * log(pi());
  real log_2pi = log(2 * pi());
  real sqrt2 = sqrt(2.0);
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
    vector[N] sigma = rep_vector(0.0, N);
    mu += Intercept + Xc * b;
    sigma += Intercept_sigma;
    for (n in 1:N) {
      mu[n] += r_1_1[J_1[n]] * Z_1_1[n] + r_1_2[J_1[n]] * Z_1_2[n];
      sigma[n] += r_2_sigma_1[J_2[n]] * Z_2_sigma_1[n];
    }
    sigma = exp(sigma);
    for (n in 1:N) {
      target += weights[n] * normal_lpdf(Y[n] | mu[n], sigma[n]);
    }
  }
  target += lprior;
  target += std_normal_lpdf(to_vector(z_1));
  target += std_normal_lpdf(z_2[1]);
}
generated quantities {
  real b_Intercept = Intercept - dot_product(means_X, b);
  // ── Conditional-analytic + Gauss-Hermite integrated LOGO log_lik ──
  vector[N_1] log_lik_g;
  {
    // Capacitance form.  Do not form Sigma_mu and take
    // inverse_spd() + log_determinant() of it: that squares its condition
    // number, and on the `cholesky_factor_corr` boundary it returns wrong
    // finite values and then +Inf.  This block uses
    // Lm in all places: B = I + W'W/sigma^2 with W = Z_g Lm is >= I, so the
    // 2x2 determinant has a lower bound of 1 and does not degenerate.
    // Wa/Wb/Wd/u1/u2 do not depend on the node, so they are outside the k-loop.
    matrix[M_1, M_1] Lm = diag_pre_multiply(sd_1, L_1);
    real l11 = Lm[1, 1];  real l21 = Lm[2, 1];  real l22 = Lm[2, 2];
    vector[N] mu_fixed = Intercept + Xc * b;
    real tau   = sd_2[1];
    real gamma = Intercept_sigma;

    for (g in 1:N_1) {
      int ng = subj_size[g];
      // ── mode-centered adaptive GH ────────────────────
      // Same integral, with the nodes at the mass of the integrand and
      // not at the mass of the prior.  The prior-scaled rule does not
      // converge at n_gh = 64 (0.33 nat/subject vs an n_gh = 2048 high-accuracy
      // value), because with ~111 obs/subject the integrand is much sharper
      // in log-sigma than the prior.  The reference-side counterpart and the
      // full account are in pupil_sigma_group_marginal_w.stan.
      // This block is `generated quantities`, so here the prior-scaled rule
      // does not change sampling (it does on the reference model, where the
      // integral is in the model block).  It changes only log_lik_g, which
      // is the psis_int_an estimate.
      real t1 = 0; real t2 = 0; real rtr = 0;
      for (i in 1:ng) {
        int n = subj_obs[g, i];
        real r = Y[n] - mu_fixed[n];
        t1 += Z_1_1[n] * r; t2 += Z_1_2[n] * r; rtr += square(r);
      }
      real Za = ZtZ_a[g]; real Zb = ZtZ_b[g]; real Zd = ZtZ_d[g];
      // W'W = Lm' ZtZ Lm and uu = Lm' Ztr, both node-independent
      real Wa = square(l11) * Za + 2 * l11 * l21 * Zb + square(l21) * Zd;
      real Wb = l22 * (l11 * Zb + l21 * Zd);
      real Wd = square(l22) * Zd;
      real u1 = l11 * t1 + l21 * t2;
      real u2 = l22 * t2;
      // mode from the OLS-profiled residual: the varying parameters
      // explain most of rtr here (measured rtr/rtr_eff up to 1639x), and
      // the raw form puts the mode 0.5-31 proposal-sd off (~300 nat).
      real qz    = ZtZi_a[g] * square(t1) + 2 * ZtZi_b[g] * t1 * t2
                 + ZtZi_d[g] * square(t2);
      real rtr_e = fmax(rtr - qz, 1e-12);
      real s_hat = 0.5 * log(rtr_e / (ng - M_1)) - gamma;
      real sg    = inv_sqrt(2.0 * ng + inv_square(tau));

      vector[n_gh] lp;
      for (k in 1:n_gh) {
        real s   = s_hat + sqrt2 * sg * gh_x[k];
        real ls  = gamma + s;
        real u   = exp(-2 * ls);
        real Ba  = 1 + u * Wa;
        real Bb  = u * Wb;
        real Bd  = 1 + u * Wd;
        real det = Ba * Bd - Bb * Bb;          // >= 1 by construction
        real qf  = (Bd * square(u1) - 2 * Bb * u1 * u2 + Ba * square(u2)) / det;
        real mvn = -0.5 * (ng * log_2pi + 2 * ng * ls
                           + log(det) + u * rtr - square(u) * qf);
        lp[k] = gh_logw[k] + square(gh_x[k]) + mvn
              - 0.5 * (log_2pi + 2 * log(tau) + square(s) * inv_square(tau));
      }
      log_lik_g[g] = log(sqrt2 * sg) + log_sum_exp(lp);
    }
  }
}
