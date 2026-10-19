// verbagg_m3_brms_integrate_loo.stan
// Generated program: change it only together with the model of the cell.
//
// Integrated PSIS-LOGO target for cell `verbagg_m3`
//
// Model: r3 ~ Gender + Anger + btype * mode * situ + (<re> || id)
//   - 316 subjects (N_1), 24 obs each (= 7584 total)
//   - M_1 = 12 uncorrelated group-level parameters per subject
//   - Kc = 13 population-level coefficients, 2 cut points
//
// Approach: `laplace_marginal_tol` per subject in generated quantities,
// warm-started from the MCMC-sampled r_1_*[g], so Newton converges in a
// few steps.  Emits log_lik_g[N_1] = per-subject integrated-LOGO
// log-likelihood; does not emit per-obs integrated LOO.
//
// hessian_block_size is `M_1` (data), never a literal: theta is M_1-D and
// the per-group Hessian is dense because the linear predictor mixes every
// component into every observation's eta.

functions {
  // Manual cumulative-logit log-PMF using only log_inv_logit (and
  // log_inv_logit_diff for the middle categories).  Copied unchanged from
  // verbagg_brms_integrate_loo.stan: the standard `ordered_logistic_lpmf`
  // uses `log1m_inv_logit` for the top category, which breaks
  // higher-order autodiff inside the embedded Laplace (NaN log_lik_g for
  // every subject with a top-category response).
  real cumlog_lpmf_one(int y, real mu, vector cutpoints) {
    int nthres = num_elements(cutpoints);
    if (y == 1) {
      return log_inv_logit(cutpoints[1] - mu);
    } else if (y == nthres + 1) {
      return log_inv_logit(mu - cutpoints[nthres]);
    } else {
      return log_inv_logit_diff(cutpoints[y]     - mu,
                                cutpoints[y - 1] - mu);
    }
  }

  // Per-group log-likelihood, generic in M_1.  theta is the group's
  // random-effect vector; Z_g is its (n_g x M_1) predictor block, so no
  // per-dimension fanout appears anywhere below this line.
  real cumulative_group_ll(vector theta,
                           int n_g, array[] int Y_g,
                           matrix Z_g, vector mu_fixed_g,
                           vector cutpoints) {
    vector[n_g] eta = mu_fixed_g + Z_g * theta;
    real lp = 0;
    for (i in 1:n_g) {
      lp += cumlog_lpmf_one(Y_g[i], eta[i], cutpoints);
    }
    return lp;
  }

  // Prior covariance of theta_g for uncorrelated (`||`) REs: diagonal.
  // Called with the one-element tuple `(sd_1, )`.
  matrix cov_group_diag(vector sd_1) {
    return diag_matrix(square(sd_1));
  }
}
data {
  // brms cumulative standata (subset; cmdstanr ignores undeclared fields)
  int<lower=1> N;
  array[N] int Y;
  int<lower=2> nthres;
  int<lower=1> K;
  matrix[N, K] X;
  int<lower=1> Kc;
  // grouping factor 1 (subjects)
  int<lower=1> N_1;
  int<lower=1> M_1;
  array[N] int<lower=1> J_1;
  vector[N] Z_1_1;
  vector[N] Z_1_2;
  vector[N] Z_1_3;
  vector[N] Z_1_4;
  vector[N] Z_1_5;
  vector[N] Z_1_6;
  vector[N] Z_1_7;
  vector[N] Z_1_8;
  vector[N] Z_1_9;
  vector[N] Z_1_10;
  vector[N] Z_1_11;
  vector[N] Z_1_12;
  int prior_only;
  // Laplace control (data, so that a standalone GQ run can change
  //   them without a new fit)
  real<lower=0> tolerance;            // 1e-6; 1e-2 moves the cell total
  // Linear-algebra strategy inside the Laplace solve, not the optimizer:
  //   1 = Cholesky of W (Hessian of the negative log likelihood)
  //   2 = Cholesky of the prior covariance K
  //   3 = LU of I + KW (last resort)
  // Use 1: 2 returns NaN silently and 3 crashes the chain on these models.
  int<lower=1,upper=3> solver;
}
transformed data {
  // cumulative(): brms centers all K columns (no scalar Intercept; the
  // cut points absorb it), so Kc == K.
  matrix[N, Kc] Xc;
  vector[Kc] means_X;
  for (i in 1:K) {
    means_X[i] = mean(X[, i]);
    Xc[, i] = X[, i] - means_X[i];
  }

  // Pack the brms group-level columns once; everything downstream is
  // M_1-generic.
  matrix[N, M_1] Zall;
  Zall[, 1] = Z_1_1;
  Zall[, 2] = Z_1_2;
  Zall[, 3] = Z_1_3;
  Zall[, 4] = Z_1_4;
  Zall[, 5] = Z_1_5;
  Zall[, 6] = Z_1_6;
  Zall[, 7] = Z_1_7;
  Zall[, 8] = Z_1_8;
  Zall[, 9] = Z_1_9;
  Zall[, 10] = Z_1_10;
  Zall[, 11] = Z_1_11;
  Zall[, 12] = Z_1_12;

  // Per-subject observation index, sized by the largest group (24 here)
  // rather than N; padding to array[N_1, N] would cost
  // ~19 MB per Z column at N = 7584.
  array[N_1] int n_g = rep_array(0, N_1);
  for (n in 1:N) {
    n_g[J_1[n]] += 1;
  }
  int max_ng = max(n_g);
  array[N_1, max_ng] int obs_idx_g = rep_array(0, N_1, max_ng);
  {
    array[N_1] int ptr = rep_array(0, N_1);
    for (n in 1:N) {
      int g = J_1[n];
      ptr[g] += 1;
      obs_idx_g[g, ptr[g]] = n;
    }
  }

  // Fixed Laplace controls (not data so they cannot change between runs).
  int max_num_steps = 100;
  int max_steps_line_search = 100;
  int hessian_block_size = M_1;   // = theta dim, dense M_1 x M_1
}
parameters {
  vector[Kc] b;
  ordered[nthres] Intercept;
  vector<lower=0>[M_1] sd_1;
  array[M_1] vector[N_1] z_1;     // brms `||` form (uncorrelated)
}
transformed parameters {
  vector[N_1] r_1_1;
  vector[N_1] r_1_2;
  vector[N_1] r_1_3;
  vector[N_1] r_1_4;
  vector[N_1] r_1_5;
  vector[N_1] r_1_6;
  vector[N_1] r_1_7;
  vector[N_1] r_1_8;
  vector[N_1] r_1_9;
  vector[N_1] r_1_10;
  vector[N_1] r_1_11;
  vector[N_1] r_1_12;
  real lprior = 0;
  r_1_1 = sd_1[1] * z_1[1];
  r_1_2 = sd_1[2] * z_1[2];
  r_1_3 = sd_1[3] * z_1[3];
  r_1_4 = sd_1[4] * z_1[4];
  r_1_5 = sd_1[5] * z_1[5];
  r_1_6 = sd_1[6] * z_1[6];
  r_1_7 = sd_1[7] * z_1[7];
  r_1_8 = sd_1[8] * z_1[8];
  r_1_9 = sd_1[9] * z_1[9];
  r_1_10 = sd_1[10] * z_1[10];
  r_1_11 = sd_1[11] * z_1[11];
  r_1_12 = sd_1[12] * z_1[12];
  lprior += student_t_lpdf(Intercept | 3, 0, 2.5);
  lprior += student_t_lpdf(sd_1 | 3, 0, 2.5)
    - M_1 * student_t_lccdf(0 | 3, 0, 2.5);
}
model {
  if (!prior_only) {
    vector[N] mu = Xc * b;
    for (n in 1:N) {
      mu[n] +=
               r_1_1[J_1[n]] * Z_1_1[n]
             + r_1_2[J_1[n]] * Z_1_2[n]
             + r_1_3[J_1[n]] * Z_1_3[n]
             + r_1_4[J_1[n]] * Z_1_4[n]
             + r_1_5[J_1[n]] * Z_1_5[n]
             + r_1_6[J_1[n]] * Z_1_6[n]
             + r_1_7[J_1[n]] * Z_1_7[n]
             + r_1_8[J_1[n]] * Z_1_8[n]
             + r_1_9[J_1[n]] * Z_1_9[n]
             + r_1_10[J_1[n]] * Z_1_10[n]
             + r_1_11[J_1[n]] * Z_1_11[n]
             + r_1_12[J_1[n]] * Z_1_12[n];
    }
    for (n in 1:N) {
      target += ordered_logistic_lpmf(Y[n] | mu[n], Intercept);
    }
  }
  target += lprior;
  for (j in 1:M_1) {
    target += std_normal_lpdf(z_1[j]);
  }
}
generated quantities {
  vector[nthres] b_Intercept = Intercept + dot_product(means_X, b);

  // Per-subject integrated LOGO via the embedded Laplace.
  vector[N_1] log_lik_g;
  {
    vector[N] mu_fixed = Xc * b;   // cut points absorb the intercept
    for (g in 1:N_1) {
      int ng = n_g[g];
      array[ng] int Yg;
      matrix[ng, M_1] Zg;
      vector[ng] mfg;
      for (i in 1:ng) {
        int n = obs_idx_g[g, i];
        Yg[i]  = Y[n];
        Zg[i]  = Zall[n];
        mfg[i] = mu_fixed[n];
      }

      // Warm start: the sampled r_g is already near the conditional MAP
      // at every MCMC iteration.
      vector[M_1] theta_init;
      theta_init[1] = r_1_1[g];
      theta_init[2] = r_1_2[g];
      theta_init[3] = r_1_3[g];
      theta_init[4] = r_1_4[g];
      theta_init[5] = r_1_5[g];
      theta_init[6] = r_1_6[g];
      theta_init[7] = r_1_7[g];
      theta_init[8] = r_1_8[g];
      theta_init[9] = r_1_9[g];
      theta_init[10] = r_1_10[g];
      theta_init[11] = r_1_11[g];
      theta_init[12] = r_1_12[g];

      log_lik_g[g] = laplace_marginal_tol(
        cumulative_group_ll,
        (ng, Yg, Zg, mfg, Intercept),
        hessian_block_size,
        cov_group_diag, (sd_1, ),
        (theta_init, tolerance, max_num_steps,
         solver, max_steps_line_search, 1));
    }
  }
}

