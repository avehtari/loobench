// bangladesh_group_la_isc_gq_ext.stan
//
// bangladesh (bernoulli-logit varying-slope, M_1 = 2) version of the
// evaluation-point-budget GQ ISC model (verbagg_group_la_isc_gq_ext.stan).
// It runs the `psis_int_la_isc` configuration of METHODS.md §8.6
// (2 replicates x 64 points per draw) on a second model family.
//
// CELL-SPECIFIC pieces, all verbatim from bangladesh_brms_integrate_loo.stan:
//   - bern_group_ll (theta = (r_int, r_urban); Z_1_1 = 1 so theta[1] enters
//     every eta directly, Z_1_2 = urban)
//   - cov_group = full 2x2 (diag(sd_1) L_1)(diag(sd_1) L_1)'
//   - centering: brms centers columns 2:K for this family (scalar Intercept)
//
// No quadrature control in the model.  The integrate-loo file emits Laplace
// only: the 2-D nested Gauss-Kronrod is too fragile there (the K21
// relative-error test throws on deep-tail draws and stops the fit).
// The high-accuracy value for ISC on this cell is therefore a
// paired ISC run (2 x 4096 lattice+tent, as verbagg), checked against an
// R-side 2-D quadrature on a subsample of (draw, group) cells.
//
// Lattice dimension d = M_1 + 1 = 3 (two normal coordinates + one for the
// chi-square of the t proposal).  CBC vectors: cbc_lattice_gen(n, 3, 1).
//
// The other parts match the verbagg/gcse _ext models, so variants stay
// comparable across cells: replicates (isc_rep[N_1, R_med], combination
// in R), qmc_mode 0/1/2/4, split proposal (probe radius split_probe_r),
// global-nu tuning, Pareto-k convention (right tail, r_eff = 1).

functions {
#include pareto_khat.stanfunctions
#include qmc_lattice.stanfunctions
#include t_proposal.stanfunctions
#include nu_tuning.stanfunctions
#include ccd_quadrature.stanfunctions

  // ── CELL-SPECIFIC: bernoulli per-group log-likelihood ─────────────────
  real bern_group_ll(vector theta, int n_g, array[] int Y_g,
                     vector Z2_g, vector mu_fix_g) {
    real lp = 0;
    for (i in 1:n_g) {
      real eta = mu_fix_g[i] + theta[1] + theta[2] * Z2_g[i];
      lp += bernoulli_logit_lpmf(Y_g[i] | eta);
    }
    return lp;
  }
  matrix cov_group(vector sd_1, matrix L_1) {
    return multiply_lower_tri_self_transpose(diag_pre_multiply(sd_1, L_1));
  }
}
data {
  int<lower=1> N;
  array[N] int Y;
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
  real<lower=0> tolerance;
  int<lower=1,upper=3> solver;
  // ── IS correction control (same semantics as the other _ext models) ──
  int<lower=1> M_IS;
  int<lower=0, upper=4> qmc_mode;        // 3 rejected below
  // `lattice_gen` is not data: it is computed in transformed
  // data via cbc_lattice_gen; callers may still pass it (ignored).
  int<lower=1> R_med;
  real nu_prop;
  int<lower=0, upper=1> psis_smooth;
  // ── Global nu tuning ──
  int<lower=0, upper=1> nu_mode;
  real<lower=0> nu_probe_r;
  int<lower=2> nu_grid;
  real<lower=0> nu_lam_max;
  real<lower=0> nu_lam_normal;
  // ── Split proposal ──
  int<lower=0, upper=1> split_mode;
  int<lower=1, upper=2> split_variant;   // 1 half-mass, 2 two-piece
  real<lower=0> split_probe_r;
  // ── Group selector ──
  // 0: every group.  g > 0: only group g; the other entries of every
  // per-group output stay NaN.  A fold refit needs one group only.
  int<lower=0, upper=N_1> isc_group;
}
transformed data {
  // CBC rank-1 generating vector, computed in-model (gamma = 1).
  // Modes 0/4 do not use it.
  array[M_1 + 1] int lattice_gen =
      (qmc_mode == 1 || qmc_mode == 2)
      ? cbc_lattice_gen(M_IS, M_1 + 1, 1.0)
      : rep_array(1, M_1 + 1);
  // brms centers columns 2:K for this family (scalar Intercept estimated
  // separately), verbatim from bangladesh_brms_integrate_loo.stan.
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
  int max_num_steps = 100;
  int max_steps_line_search = 100;
  int hessian_block_size = 2;            // = theta dim, dense 2x2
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
  real Intercept;
  vector<lower=0>[M_1] sd_1;
  cholesky_factor_corr[M_1] L_1;
  vector[N_1] r_1_1;                     // warm starts for the Laplace solve
  vector[N_1] r_1_2;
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
  // Pooled inner Pareto-k: fit on the RAW log-weights of
  // ALL R_med replicates jointly (M_IS * R_med points -> tail 25 at
  // 2 x 64 under posterior's rule, vs 12 per replicate).  Pooling is
  // valid: CP shifts are independent, the marginal weight law is
  // identical across replicates.  Pooling about halves the Pareto-k noise
  // and reduces the small-sample over-estimate with no extra evaluations.
  // k_rep stays per-replicate.
  vector[N_1] k_isc_pooled;
  vector[N_1] log_lik_g_isc;
  vector[N_1] ess_isc;
  vector[N_1] k_isc;
  vector[N_1] nu_hat;
  vector[N_1] d_far_mean;
  vector[N_1] t_far_logsum;
  vector[N_1] t_far_jump;
  {
    vector[N] mu_fix = Intercept + Xc * b;
    matrix[M_1, M_1] L_prior = diag_pre_multiply(sd_1, L_1);
    // isc_group = 0 gives the full range 1:N_1, so a full pass keeps the
    // RNG call order of a run without the selector.
    int g_lo = isc_group > 0 ? isc_group : 1;
    int g_hi = isc_group > 0 ? isc_group : N_1;
    for (g in g_lo:g_hi) {
      int ng = subj_size[g];
      array[ng] int Yg;
      vector[ng] Z2g;
      vector[ng] mfg;
      for (i in 1:ng) {
        int n = subj_obs[g, i];
        Yg[i]  = Y[n];
        Z2g[i] = Z_1_2[n];
        mfg[i] = mu_fix[n];
      }
      vector[M_1] theta_init = [r_1_1[g], r_1_2[g]]';

      tuple(vector[M_1], matrix[M_1, M_1]) lap = laplace_latent_solve_tol(
        bern_group_ll, (ng, Yg, Z2g, mfg),
        hessian_block_size,
        cov_group, (sd_1, L_1),
        (theta_init, tolerance, max_num_steps,
         solver, max_steps_line_search, 1));
      vector[M_1] mu_g = lap.1;
      matrix[M_1, M_1] L_g = lap.2;

      real base = sum(log(diagonal(L_g))) + half_d_log2pi;

      log_lik_g_la[g] =
          bern_group_ll(mu_g, ng, Yg, Z2g, mfg)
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
          lp_sp[k] = bern_group_ll(th, ng, Yg, Z2g, mfg)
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
            - (bern_group_ll(th, ng, Yg, Z2g, mfg)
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
          // SPLIT: same semantics as verbagg_group_la_isc_gq_ext.stan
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
              bern_group_ll(theta, ng, Yg, Z2g, mfg)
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

      // pooled inner Pareto-k: RAW log-weights of all R_med replicates
      // jointly (see the k_isc_pooled declaration for why this is sound)
      k_isc_pooled[g] = pareto_khat_log_weights(logw_pool, 1.0, 30);

      log_lik_g_isc[g] = isc_rep[g, 1];
      ess_isc[g] = ess_rep[g, 1];
      k_isc[g] = k_rep[g, 1];
    }
  }
}
