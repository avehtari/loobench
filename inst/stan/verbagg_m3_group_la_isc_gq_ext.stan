// verbagg_m3_group_la_isc_gq_ext.stan
// Generated program: change it only together with the model of the cell.
//
// Split-RQMC per-draw IS correction (`psis_int_la_isc`) for the
// cell `verbagg_m3` (cumulative, uncorrelated REs, M_1 = 12).
//
// Derived from bangladesh_group_la_isc_gq_ext.stan, which has the
// split-normal proposal block and the ccd_quadrature.stanfunctions
// include that defines two_piece_normal_qf / two_piece_log_norm.
//
// Cell-specific pieces (all shared with verbagg_m3_brms_integrate_loo.stan):
//   - cumlog_lpmf_one / cumulative_group_ll (M_1-generic via matrix Z_g)
//   - cov_group_diag: diagonal prior covariance for `||` REs
//   - centering: cumulative() centers columns 1:K (no scalar Intercept)
//   - mu_fix = Xc * b, without an added Intercept (cut points absorb it)
//
// Lattice dimension d = M_1 + 1 = 13 (M_1 normal coordinates + one for the
// chi-square of the t proposal).  The CBC generating vector is computed
// in-model (cbc_lattice_gen), so no per-(cell, M_IS) table is needed.
//
// The other parts are the same as in the bangladesh / gcse_bb _ext
// models: replicates (isc_rep[N_1, R_med], combined in R), qmc_mode
// 0/1/2/4, split proposal at split_probe_r, global-nu tuning, Pareto-k
// convention (right tail, r_eff = 1).  Thus variants stay comparable across cells.

functions {
#include pareto_khat.stanfunctions
#include qmc_lattice.stanfunctions
#include t_proposal.stanfunctions
#include nu_tuning.stanfunctions
#include ccd_quadrature.stanfunctions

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
  int<lower=1> N;
  array[N] int Y;
  int<lower=2> nthres;
  int<lower=1> K;
  matrix[N, K] X;
  int<lower=1> Kc;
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
  real<lower=0> tolerance;
  int<lower=1,upper=3> solver;
  // IS correction control (same meaning as in the other _ext models)
  int<lower=1> M_IS;
  int<lower=0, upper=4> qmc_mode;        // 3 rejected below
  int<lower=1> R_med;
  real nu_prop;
  int<lower=0, upper=1> psis_smooth;
  // Global nu tuning
  int<lower=0, upper=1> nu_mode;
  real<lower=0> nu_probe_r;
  int<lower=2> nu_grid;
  real<lower=0> nu_lam_max;
  real<lower=0> nu_lam_normal;
  // Split proposal
  int<lower=0, upper=1> split_mode;
  int<lower=1, upper=2> split_variant;   // 1 half-mass, 2 two-piece
  real<lower=0> split_probe_r;
}
transformed data {
  // CBC rank-1 generating vector, computed in-model (gamma = 1).
  // Modes 0/4 do not use it.
  array[M_1 + 1] int lattice_gen =
      (qmc_mode == 1 || qmc_mode == 2)
      ? cbc_lattice_gen(M_IS, M_1 + 1, 1.0)
      : rep_array(1, M_1 + 1);

  // cumulative(): center all K columns (Kc == K).
  matrix[N, Kc] Xc;
  vector[Kc] means_X;
  for (i in 1:K) {
    means_X[i] = mean(X[, i]);
    Xc[, i] = X[, i] - means_X[i];
  }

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

  array[N_1] int subj_size = rep_array(0, N_1);
  for (n in 1:N) {
    subj_size[J_1[n]] += 1;
  }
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

  int max_num_steps = 100;
  int max_steps_line_search = 100;
  int hessian_block_size = M_1;          // = theta dim, dense M_1 x M_1
  real half_d_log2pi = 0.5 * M_1 * log(2 * pi());
  vector[M_1] zero_M1 = rep_vector(0.0, M_1);
  real log_M_IS = log(M_IS);
  int n_nu_probe = nu_mode > 0 ? 2 * M_1 : 0;
  matrix[n_nu_probe > 0 ? n_nu_probe : 1, M_1] nu_probe_z =
      nu_mode > 0 ? nu_probe_axes(M_1, nu_probe_r)
                  : rep_matrix(0.0, 1, M_1);
  int n_sp_probe = split_mode > 0 ? 2 * M_1 : 0;
  matrix[n_sp_probe > 0 ? n_sp_probe : 1, M_1] sp_probe_z =
      split_mode > 0 ? nu_probe_axes(M_1, split_probe_r)
                     : rep_matrix(0.0, 1, M_1);

  if (qmc_mode == 3) {
    reject("qmc_mode = 3 (Sobol') is not implemented in this file.");
  }
}
parameters {
  vector[Kc] b;
  ordered[nthres] Intercept;
  vector<lower=0>[M_1] sd_1;
  // Warm starts for the Laplace solve.  No L_1: the REs are uncorrelated.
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
}
model {
}
generated quantities {
  // provenance: the generating vector actually used
  array[M_1 + 1] int lattice_gen_used = lattice_gen;
  vector[N_1] log_lik_g_la;
  matrix[N_1, R_med] isc_rep;
  matrix[N_1, R_med] ess_rep;
  matrix[N_1, R_med] k_rep;
  // Pooled inner Pareto-k: fit on the raw log-weights of all R_med
  // replicates jointly (M_IS * R_med points -> tail 25 at 2 x 64, vs 12
  // per replicate).  The pooling is valid: CP shifts are independent and
  // the marginal weight law is identical across replicates.  It roughly
  // halves the Pareto-k noise with no extra evaluations.  k_rep stays
  // per-replicate.
  vector[N_1] k_isc_pooled;
  vector[N_1] log_lik_g_isc;
  vector[N_1] ess_isc;
  vector[N_1] k_isc;
  vector[N_1] nu_hat;
  vector[N_1] d_far_mean;
  vector[N_1] t_far_logsum;
  vector[N_1] t_far_jump;
  {
    vector[N] mu_fix = Xc * b;             // cut points absorb the intercept
    matrix[M_1, M_1] L_prior = diag_matrix(sd_1);   // Cholesky of diag(sd^2)
    for (g in 1:N_1) {
      int ng = subj_size[g];
      array[ng] int Yg;
      matrix[ng, M_1] Zg;
      vector[ng] mfg;
      for (i in 1:ng) {
        int n = subj_obs[g, i];
        Yg[i]  = Y[n];
        Zg[i]  = Zall[n];
        mfg[i] = mu_fix[n];
      }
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

      tuple(vector[M_1], matrix[M_1, M_1]) lap = laplace_latent_solve_tol(
        cumulative_group_ll, (ng, Yg, Zg, mfg, Intercept),
        hessian_block_size,
        cov_group_diag, (sd_1, ),
        (theta_init, tolerance, max_num_steps,
         solver, max_steps_line_search, 1));
      vector[M_1] mu_g = lap.1;
      matrix[M_1, M_1] L_g = lap.2;

      real base = sum(log(diagonal(L_g))) + half_d_log2pi;

      log_lik_g_la[g] =
          cumulative_group_ll(mu_g, ng, Yg, Zg, mfg, Intercept)
        + multi_normal_cholesky_lpdf(mu_g | zero_M1, L_prior)
        + base;

      // ── Split stretch from probes at split_probe_r, once per cell ─────
      vector[n_sp_probe > 0 ? n_sp_probe : 1] t_scale =
          rep_vector(1.0, n_sp_probe > 0 ? n_sp_probe : 1);
      if (split_mode > 0) {
        real l0s = log_lik_g_la[g] - base;
        vector[n_sp_probe] lp_sp;
        for (k in 1 : n_sp_probe) {
          vector[M_1] th = mu_g + L_g * sp_probe_z[k]';
          lp_sp[k] = cumulative_group_ll(th, ng, Yg, Zg, mfg, Intercept)
                     + multi_normal_cholesky_lpdf(th | zero_M1, L_prior);
        }
        t_scale = stretch_factors_r(lp_sp, l0s, split_probe_r);
      }

      // ── Global nu from far-radius probes, once per cell ───────────────
      real nu_eff = nu_prop;
      real d_far_obs = 0;
      vector[n_nu_probe > 0 ? n_nu_probe : 1] d_far_store =
          rep_vector(1.0, n_nu_probe > 0 ? n_nu_probe : 1);
      if (nu_mode > 0) {
        real l0 = log_lik_g_la[g] - base;
        vector[n_nu_probe] d_far;
        vector[n_nu_probe] x_far;
        for (k in 1 : n_nu_probe) {
          vector[M_1] th = mu_g + L_g * nu_probe_z[k]';
          d_far[k] = l0
            - (cumulative_group_ll(th, ng, Yg, Zg, mfg, Intercept)
               + multi_normal_cholesky_lpdf(th | zero_M1, L_prior));
          x_far[k] = nu_probe_r;
        }
        nu_eff = nu_from_lambda(
            fit_nu_lambda(d_far, x_far, nu_lam_max, nu_grid), nu_lam_normal);
        d_far_obs = mean(d_far);
        d_far_store = d_far;
      }
      nu_hat[g] = nu_eff;
      d_far_mean[g] = d_far_obs;
      t_far_logsum[g] = 0;
      t_far_jump[g] = 0;
      if (nu_mode > 0) {
        real gauss_drop = 0.5 * square(nu_probe_r);
        real ls = 0;
        real jp = 0;
        for (j in 1 : M_1) {
          real tp = sqrt(gauss_drop / fmax(d_far_store[2 * j - 1], 1e-12));
          real tm = sqrt(gauss_drop / fmax(d_far_store[2 * j], 1e-12));
          ls += log(tp) + log(tm);
          jp += abs(log(tp / tm));
        }
        t_far_logsum[g] = ls;
        t_far_jump[g] = jp;
      }

      vector[M_IS * R_med] logw_pool;
      for (r in 1:R_med) {
        matrix[M_IS, M_1] Zmat;
        vector[M_IS] Wchi = rep_vector(1.0, M_IS);
        if (qmc_mode == 0) {
          for (s in 1 : M_IS) {
            Zmat[s] = to_row_vector(normal_rng(zero_M1, 1.0));
          }
          if (nu_eff > 0) {
            for (s in 1 : M_IS) {
              Wchi[s] = chi_square_rng(nu_eff);
            }
          }
        } else {
          vector[M_1 + 1] shift;
          for (j in 1 : M_1 + 1) {
            shift[j] = uniform_rng(0, 1);
          }
          matrix[M_IS, M_1 + 1] U;
          if (qmc_mode == 4) {
            U = rqmc_uniform_rg(M_IS,
                                random_lattice_gen_rng(M_IS, M_1 + 1),
                                shift, 1);
          } else {
            U = rqmc_uniform(M_IS, lattice_gen, shift, qmc_mode == 2);
          }
          Zmat = inv_Phi(U[ : , 1 : M_1]);
          if (nu_eff > 0) {
            for (s in 1 : M_IS) {
              Wchi[s] = chi_square_qf(U[s, M_1 + 1], nu_eff);
            }
          }
        }

        vector[M_IS] logw;
        for (s in 1 : M_IS) {
          vector[M_1] z = Zmat[s]';
          vector[M_1] theta;
          real log_q;
          vector[M_1] zs = z;
          vector[M_1] z_std = z;
          real log_jac = 0;
          if (split_mode > 0) {
            if (split_variant == 2) {
              for (j in 1 : M_1) {
                real xj = two_piece_normal_qf(Phi(z[j]), t_scale[2 * j],
                                              t_scale[2 * j - 1]);
                zs[j] = xj;
                z_std[j] = xj / (xj < 0 ? t_scale[2 * j]
                                        : t_scale[2 * j - 1]);
              }
              log_jac = -two_piece_log_norm(t_scale);
            } else {
              for (j in 1 : M_1) {
                real tj = z[j] > 0 ? t_scale[2 * j - 1] : t_scale[2 * j];
                zs[j] = z[j] * tj;
                log_jac += log(tj);
              }
            }
          }
          if (nu_eff > 0) {
            theta = mu_g + L_g * (zs * sqrt(nu_eff / Wchi[s]));
            log_q = mvt_proposal_lpdf(z_std | Wchi[s], nu_eff,
                                      base - half_d_log2pi) - log_jac;
          } else {
            theta = mu_g + L_g * zs;
            log_q = -0.5 * dot_self(z_std) - base - log_jac;
          }
          logw[s] =
              cumulative_group_ll(theta, ng, Yg, Zg, mfg, Intercept)
            + multi_normal_cholesky_lpdf(theta | zero_M1, L_prior)
            - log_q;
        }

        logw_pool[(r - 1) * M_IS + 1 : r * M_IS] = logw;

        vector[M_IS] logw_use;
        if (psis_smooth) {
          vector[M_IS + 1] sm = pareto_smooth_log_weights(logw, 1.0, 30);
          logw_use = sm[1 : M_IS];
          k_rep[g, r] = sm[M_IS + 1];
        } else {
          logw_use = logw;
          k_rep[g, r] = pareto_khat_log_weights(logw, 1.0, 30);
        }
        isc_rep[g, r] = log_sum_exp(logw_use) - log_M_IS;
        ess_rep[g, r] = exp(2 * log_sum_exp(logw_use)
                            - log_sum_exp(2 * logw_use));
      }

      k_isc_pooled[g] = pareto_khat_log_weights(logw_pool, 1.0, 30);

      log_lik_g_isc[g] = isc_rep[g, 1];
      ess_isc[g] = ess_rep[g, 1];
      k_isc[g] = k_rep[g, 1];
    }
  }
}

