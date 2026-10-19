// verbagg_brms_integrate_loo.stan
//
// Integrated PSIS-LOGO reference for the verbagg ordinal-cumulative
// model (lme4::VerbAgg with brms `cumulative()` family).
//
// Model: r3 ~ btype + mode + situ + (btype + mode + situ | id)
//   - 316 subjects (N_1), 24 obs each (= 7584 total)
//   - 5 correlated group-level parameters per subject (1 intercept + 4 slopes)
//   - 2 cut points (population-level; shared across subjects)
//
// Reasons against an analytic form or Gauss-Hermite:
//   - Likelihood is ordered_logistic_lpmf (non-Gaussian): no analytic
//     marginal of r_g.
//   - Random-effects dim is 5: K^5 grid quadrature is impractical (e.g.
//     20 grid points/dim gives 3.2M function evals per integral, for 316
//     subjects x 4000 draws).
//
// Approach: `laplace_marginal_tol` per subject in generated quantities.
//   Same pattern as gcse_bb3_la.stan in the public_html GCSE case study.
//   The solve starts from the MCMC-sampled r_1_*[g] values per draw, so
//   Newton usually converges in a few iterations.
//
// Output: log_lik_g[N_1], the per-subject integrated-LOGO log-likelihood.
//   The program does not emit per-obs integrated LOO (log_lik[N]).  It
//   needs two Laplace calls per obs (full marginal and leave-one-obs-out
//   marginal), a 25-50x cost increase, and LOGO methods do not use it.
//
// References:
//   gcse_bb_brms_integrate_loo.stan (the gcse_bb Laplace program)
//   sleep_brms_integrate_loo.stan, nabiximols_brms_integrate_loo.stan

functions {
  /* compute correlated group-level effects (verbatim from brms) */
  matrix scale_r_cor(matrix z, vector SD, matrix L) {
    return transpose(diag_pre_multiply(SD, L) * z);
  }

  // Manual cumulative-logit log-PMF using only log_inv_logit (and
  // log_inv_logit_diff for the middle categories). The standard
  // `ordered_logistic_lpmf` uses `log1m_inv_logit` for the top
  // category (y == nthres+1), which breaks higher-order autodiff
  // inside laplace_marginal_tol: the result is NaN log_lik_g for all
  // subjects with any Y at the top category.
  // Rewrite via the identity log1m_inv_logit(x) = log_inv_logit(-x).
  real cumlog_lpmf_one(int y, real mu, vector cutpoints) {
    int nthres = num_elements(cutpoints);
    if (y == 1) {
      // log P(Y=1)             = log invlogit(c[1] - mu)
      return log_inv_logit(cutpoints[1] - mu);
    } else if (y == nthres + 1) {
      // log P(Y=nthres+1)      = log(1 - invlogit(c[nthres] - mu))
      //                        = log invlogit(mu - c[nthres])
      return log_inv_logit(mu - cutpoints[nthres]);
    } else {
      // log P(Y=y), y in (1, nthres+1)
      return log_inv_logit_diff(cutpoints[y]     - mu,
                                cutpoints[y - 1] - mu);
    }
  }

  // Per-group log-likelihood for the Laplace integration.
  // theta_g = [r_int, r_btype2, r_btype3, r_mode, r_situ] (5-D).
  real cumulative_group_ll(vector theta,
                            int n_g, array[] int Y_g,
                            vector Z_1_1_g, vector Z_1_2_g, vector Z_1_3_g,
                            vector Z_1_4_g, vector Z_1_5_g,
                            vector mu_fixed_g, vector cutpoints) {
    vector[n_g] eta = mu_fixed_g[1:n_g]
                    + theta[1] * Z_1_1_g[1:n_g]
                    + theta[2] * Z_1_2_g[1:n_g]
                    + theta[3] * Z_1_3_g[1:n_g]
                    + theta[4] * Z_1_4_g[1:n_g]
                    + theta[5] * Z_1_5_g[1:n_g];
    real lp = 0;
    for (i in 1:n_g) {
      lp += cumlog_lpmf_one(Y_g[i], eta[i], cutpoints);
    }
    return lp;
  }

  // Covariance of the 5-D theta_g: single grouping factor with
  // correlated effects. Σ = (sd ⊗ L) (sd ⊗ L)^T.
  matrix cov_group(vector sd_1, matrix L_1) {
    return multiply_lower_tri_self_transpose(diag_pre_multiply(sd_1, L_1));
  }
}
data {
  // Standard brms cumulative data (same fields as make_standata output)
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
  int<lower=1> NC_1;
  int prior_only;
  // Laplace control (data fields, so that a standalone generated
  //   quantities run can change them without a new fit)
  real<lower=0> tolerance;            // typical 1e-6 starting point
  // Linear-algebra strategy inside the Laplace solve, not the optimizer
  // (reference manual, "Solver Strategies"):
  //   1 = Cholesky of W, the Hessian of the negative log likelihood
  //   2 = Cholesky of the prior covariance K
  //   3 = LU of I + KW (last resort)
  // Use 1: W is positive definite here, and on these models
  // 2 returns NaN silently and 3 crashes the chain.
  int<lower=1,upper=3> solver;
}
transformed data {
  matrix[N, Kc] Xc;
  vector[Kc] means_X;
  for (i in 1:K) {
    means_X[i] = mean(X[, i]);
    Xc[, i] = X[, i] - means_X[i];
  }

  // Pre-build padded per-group arrays for the GQ block (compute once).
  array[N_1] int n_g;
  array[N_1, N] int Y_g;
  array[N_1, N] real Z_1_1_g_arr;
  array[N_1, N] real Z_1_2_g_arr;
  array[N_1, N] real Z_1_3_g_arr;
  array[N_1, N] real Z_1_4_g_arr;
  array[N_1, N] real Z_1_5_g_arr;
  array[N_1, N] int obs_idx_g;
  for (g in 1:N_1) n_g[g] = 0;
  for (n in 1:N) {
    int g = J_1[n];
    n_g[g] += 1;
    Y_g[g, n_g[g]] = Y[n];
    Z_1_1_g_arr[g, n_g[g]] = Z_1_1[n];
    Z_1_2_g_arr[g, n_g[g]] = Z_1_2[n];
    Z_1_3_g_arr[g, n_g[g]] = Z_1_3[n];
    Z_1_4_g_arr[g, n_g[g]] = Z_1_4[n];
    Z_1_5_g_arr[g, n_g[g]] = Z_1_5[n];
    obs_idx_g[g, n_g[g]] = n;
  }
  // Fixed Laplace controls (not data so they cannot change between runs).
  int max_num_steps = 100;
  int max_steps_line_search = 100;
  int hessian_block_size = 5;   // = theta dim; not block-diagonal here.
}
parameters {
  vector[Kc] b;
  ordered[nthres] Intercept;
  vector<lower=0>[M_1] sd_1;
  matrix[M_1, N_1] z_1;
  cholesky_factor_corr[M_1] L_1;
}
transformed parameters {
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
    for (n in 1:N) {
      target += ordered_logistic_lpmf(Y[n] | mu[n], Intercept);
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

  // Per-subject integrated LOGO via Laplace.
  vector[N_1] log_lik_g;
  {
    vector[N] mu_fixed = Xc * b;   // no Intercept in mu (absorbed in cutpoints)
    for (g in 1:N_1) {
      vector[N] Z1g = to_vector(Z_1_1_g_arr[g]);
      vector[N] Z2g = to_vector(Z_1_2_g_arr[g]);
      vector[N] Z3g = to_vector(Z_1_3_g_arr[g]);
      vector[N] Z4g = to_vector(Z_1_4_g_arr[g]);
      vector[N] Z5g = to_vector(Z_1_5_g_arr[g]);
      vector[N] mu_fixed_g;
      for (i in 1:n_g[g]) mu_fixed_g[i] = mu_fixed[obs_idx_g[g, i]];

      // Warm start: use the MCMC-sampled r_1_*[g] as theta_init.
      // The posterior draw of r_g is close to the conditional MAP at
      // each MCMC iteration, so Newton usually converges in ~3-5
      // steps from this start.
      vector[5] theta_init = [r_1_1[g], r_1_2[g], r_1_3[g],
                              r_1_4[g], r_1_5[g]]';

      // Signature (Stan 2.40 functions reference):
      //   laplace_marginal_tol(
      //     ll_fn, ll_args,
      //     int hessian_block_size,                      // <- 3rd positional arg
      //     cov_fn, cov_args,
      //     tuple(vector theta_init, real tol, int max_steps,
      //           int solver, int max_steps_linesearch,
      //           int allow_fallback))                   // <- 6-element control tuple
      //
      // hessian_block_size = 5 here: theta is 5-D and the Hessian
      // (per-group log-likelihood w.r.t. theta) is dense 5x5, because the
      // linear predictor mixes all 5 components into the eta of each obs.
      // Transformed data sets `hessian_block_size = 5`; a literal `5`
      // here gives the same result.
      log_lik_g[g] = laplace_marginal_tol(
        cumulative_group_ll,
        (n_g[g], Y_g[g],
         Z1g, Z2g, Z3g, Z4g, Z5g,
         mu_fixed_g, Intercept),
        hessian_block_size,
        cov_group, (sd_1, L_1),
        (theta_init, tolerance, max_num_steps,
         solver, max_steps_line_search, 1));
    }
  }
}
