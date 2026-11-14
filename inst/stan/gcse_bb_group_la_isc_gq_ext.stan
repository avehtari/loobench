// gcse_bb_group_la_isc_gq_ext.stan
//
// gcse_bb (beta-binomial, M_1 = 1) version of verbagg_group_la_isc_gq_ext.stan,
// to test the ISC configuration on a second model family.
//
// Reason for this cell: it has a near-exact 1-D quadrature marginal
// (`log_lik_g_qu` in gcse_bb_brms_integrate_loo.stan).  The inner-IS bias
// is then measured against an exact value, not against a
// high-accuracy value that has its own error. On verbagg the comparison
// value is a 2 x 4096 RQMC run whose own bias is -0.0002 +- 0.0008; here
// the comparison value is exact to the quadrature tolerance.
//
// This model does not recompute the quadrature: `log_lik_g_qu` and `log_lik_g_la`
// come from the integrate-loo program at the same draws, so this model only
// has to produce the Laplace solve and the IS replicates. This model does
// recompute `log_lik_g_la`, and the value must match the integrate-loo
// column to solver tolerance.  This match is the correctness check for this model.
//
// CELL-SPECIFIC differences from the verbagg template:
//   - beta_binomial likelihood with a `trials` array and a `phi` parameter
//   - M_1 = 1, so the lattice dimension is d = M_1 + 1 = 2 (one normal
//     coordinate + one for the chi-square of the t proposal)
//   - a scalar `Intercept` that is not absorbed into cutpoints, and brms
//     centers columns 2:K (not 1:K) for this family.  This part is copied
//     verbatim from gcse_bb_brms_integrate_loo.stan, because an off-by-one
//     error there shifts every mu_fix
//   - `cov_group_1d` returns a 1x1 matrix
//
// Pre-integration (preint_G) is not implemented: with M_1 = 1 there is only one
// Gaussian direction, so integrating it out analytically leaves nothing to
// sample. It has no meaning here, and it is not
// viable on verbagg either.

functions {
#include pareto_khat.stanfunctions
#include qmc_lattice.stanfunctions
#include t_proposal.stanfunctions
#include nu_tuning.stanfunctions
#include ccd_quadrature.stanfunctions

  // ── CELL-SPECIFIC: beta-binomial per-group log-likelihood ─────────────
  // theta = [r], the 1-D school intercept. Verbatim from
  // gcse_bb_brms_integrate_loo.stan::bb_group_ll.
  real bb_group_ll(vector theta, int n_g, array[] int Y_g,
                   array[] int T_g, vector Z_g, vector mu_fix_g, real phi) {
    real r = theta[1];
    real lp = 0;
    for (i in 1:n_g) {
      real mu_raw = inv_logit(mu_fix_g[i] + Z_g[i] * r);
      real mu     = fmax(fmin(mu_raw, 1 - 1e-12), 1e-12);
      lp += beta_binomial_lpmf(Y_g[i] | T_g[i], mu * phi, (1 - mu) * phi);
    }
    return lp;
  }

  matrix cov_group_1d(vector sd_1) {
    matrix[1, 1] S;
    S[1, 1] = square(sd_1[1]);
    return S;
  }
}
data {
  int<lower=1> N;
  array[N] int Y;
  array[N] int trials;
  int<lower=1> K;
  matrix[N, K] X;
  int<lower=1> Kc;
  int<lower=1> N_1;
  int<lower=1> M_1;
  array[N] int<lower=1> J_1;
  vector[N] Z_1_1;
  int prior_only;
  real<lower=0> tolerance;
  int<lower=1,upper=3> solver;
  // ── IS correction control (same semantics as the verbagg model) ──
  int<lower=1> M_IS;
  // 0 = pseudo-random, 1 = shifted lattice, 2 = lattice + tent,
  // 4 = random generating vector per replicate + tent.
  int<lower=0, upper=4> qmc_mode;
  // `lattice_gen` is not data: the CBC generating vector is computed
  // in transformed data (cbc_lattice_gen).  Callers may still pass it;
  // cmdstanr ignores data the model does not declare.
  int<lower=1> R_med;
  real nu_prop;
  int<lower=0, upper=1> psis_smooth;
  // ── Global t degrees of freedom, tuned per (draw, group) ──
  // See nu_tuning.stanfunctions.  On this cell a fixed nu = 7 is 4x less
  // efficient than a normal proposal (inner k down to -1.37: too heavy-tailed
  // for an almost-Gaussian 1-D target).  For this reason nu is tuned.
  int<lower=0, upper=1> nu_mode;
  real<lower=0> nu_probe_r;
  int<lower=2> nu_grid;
  real<lower=0> nu_lam_max;
  real<lower=0> nu_lam_normal;
  // ── Split-normal / split-t proposal (same semantics as the SPLIT block
  //   of verbagg_group_la_isc_gq_ext.stan) ──
  int<lower=0, upper=1> split_mode;
  int<lower=1, upper=2> split_variant;   // 1 half-mass, 2 two-piece
  // Radius of the stretch fit: sqrt(2) = bulk, 3 = tail (the
  // METHODS.md §8.6 configuration).  t = sqrt((r^2/2)/drop) is 1 for a Gaussian at any r.
  real<lower=0> split_probe_r;
  // ── Group selector ──
  // 0: every group.  g > 0: only group g; the other entries of every
  // per-group output stay NaN.  A fold refit needs one group only.
  int<lower=0, upper=N_1> isc_group;
}
transformed data {
  // CBC rank-1 generating vector, computed in-model (gamma = 1, the
  // production setting).  Modes 0/4 do not use it.
  array[M_1 + 1] int lattice_gen =
      (qmc_mode == 1 || qmc_mode == 2)
      ? cbc_lattice_gen(M_IS, M_1 + 1, 1.0)
      : rep_array(1, M_1 + 1);
  // CELL-SPECIFIC: brms centers columns 2:K for this family (a scalar
  // Intercept is estimated separately), unlike the cumulative family which
  // centers 1:K and absorbs the intercept into the cutpoints.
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
  int hessian_block_size = 1;            // = theta dim
  real half_d_log2pi = 0.5 * M_1 * log(2 * pi());
  vector[M_1] zero_M1 = rep_vector(0.0, M_1);
  real log_M_IS = log(M_IS);
  int n_nu_probe = nu_mode > 0 ? 2 * M_1 : 0;
  int n_sp_probe = split_mode > 0 ? 2 * M_1 : 0;
  matrix[n_sp_probe > 0 ? n_sp_probe : 1, M_1] sp_probe_z =
      split_mode > 0 ? nu_probe_axes(M_1, split_probe_r)
                     : rep_matrix(0.0, 1, M_1);
  matrix[n_nu_probe > 0 ? n_nu_probe : 1, M_1] nu_probe_z =
      nu_mode > 0 ? nu_probe_axes(M_1, nu_probe_r)
                  : rep_matrix(0.0, 1, M_1);

  if (qmc_mode == 3) {
    reject("qmc_mode = 3 (Sobol') is not implemented in this file.");
  }
}
parameters {
  vector[Kc] b;
  real Intercept;
  real<lower=0> phi;
  vector<lower=0>[M_1] sd_1;
  vector[N_1] r_1_1;                     // warm start for the Laplace solve
}
model {
}
generated quantities {
  // provenance: the generating vector actually used (a check against a
  // precomputed CBC table reads this output, not a log line)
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
  // Mean observed log-density drop at the nu probe radius.  A Gaussian
  // target gives exactly r^2/2 (= 4.5 at r = 3); larger means lighter tails
  // than Gaussian, smaller means heavier.  Without this output, "the tuning
  // chose normal" and "the tuning is stuck at the lambda = 0 boundary"
  // look the same.
  vector[N_1] d_far_mean;
  // FAR-RADIUS STRETCH DIAGNOSTICS.  The split fits its scale at
  // `split_probe_r` (data; production is r = 3, the tail fit).  These two
  // compute the same quantities from the `nu_probe_r` probes instead, so
  // the two radii can be compared on one run:
  //   t_far = sqrt((r^2/2) / d_far)   (exactly 1 for a Gaussian)
  // r = 3 gives a lower RMSE than sqrt(2) (0.0124 vs 0.0224); sqrt(2),
  // the bulk fit, is available as a setting.
  vector[N_1] t_far_logsum;   // sum_j log t_far_j : size of the scale fix
  vector[N_1] t_far_jump;     // sum_j |log t+/t-| : asymmetry far out
  {
    vector[N] mu_fix = Intercept + Xc * b;
    matrix[M_1, M_1] L_prior = cholesky_decompose(cov_group_1d(sd_1));
    // isc_group = 0 gives the full range 1:N_1, so a full pass keeps the
    // RNG call order of a run without the selector.
    int g_lo = isc_group > 0 ? isc_group : 1;
    int g_hi = isc_group > 0 ? isc_group : N_1;
    for (g in g_lo:g_hi) {
      int ng = subj_size[g];
      array[ng] int Yg;
      array[ng] int Tg;
      vector[ng] Zg;
      vector[ng] mfg;
      for (i in 1:ng) {
        int n = subj_obs[g, i];
        Yg[i]  = Y[n];
        Tg[i]  = trials[n];
        Zg[i]  = Z_1_1[n];
        mfg[i] = mu_fix[n];
      }
      // Solver init at the prior mean, not the posterior r_1_1[g] draw.
      // A warm start at the draw makes the solve
      // throw "cholesky_decompose: Matrix m is not positive definite"
      // whenever a tail r_1_1 draw starts the Newton iteration in the
      // saturated-mu region (mu -> 1: likelihood curvature degenerates
      // under the 1e-12 clamp; beta_binomial is not log-concave there).
      // One throw makes the whole GQ iteration NaN (all 73 groups)
      // and sends the rep to the R-engine fallback ("NAs not allowed in
      // input").  On a synthetic parameter grid, init at the draw fails
      // inside the posterior support (e.g. sd_1=0.8, phi=9, r=-2sd);
      // init at 0 has no failures inside support and fails only at
      // sd_1 >= 1.2 and phi = 20, far outside it.  The converged mode is
      // init-independent (unimodal 1-D objective), so the init changes
      // only the iteration path, not the estimator.
      vector[M_1] theta_init = zero_M1;

      tuple(vector[M_1], matrix[M_1, M_1]) lap = laplace_latent_solve_tol(
        bb_group_ll, (ng, Yg, Tg, Zg, mfg, phi),
        hessian_block_size,
        cov_group_1d, (sd_1, ),
        (theta_init, tolerance, max_num_steps,
         solver, max_steps_line_search, 1));
      vector[M_1] mu_g = lap.1;
      matrix[M_1, M_1] L_g = lap.2;

      real base = sum(log(diagonal(L_g))) + half_d_log2pi;

      log_lik_g_la[g] =
          bb_group_ll(mu_g, ng, Yg, Tg, Zg, mfg, phi)
        + multi_normal_cholesky_lpdf(mu_g | zero_M1, L_prior)
        + base;

      // ── Split stretch from probes at split_probe_r, once per cell ─────
      // Deterministic in (draw, group): computed outside the replicate
      // loop, so paired replicates share one proposal (the (a-b)^2/8
      // debias requires two randomizations of the same estimator).
      vector[n_sp_probe > 0 ? n_sp_probe : 1] t_scale =
          rep_vector(1.0, n_sp_probe > 0 ? n_sp_probe : 1);
      if (split_mode > 0) {
        real l0s = log_lik_g_la[g] - base;
        vector[n_sp_probe] lp_sp;
        for (k in 1 : n_sp_probe) {
          vector[M_1] th = mu_g + L_g * sp_probe_z[k]';
          lp_sp[k] = bb_group_ll(th, ng, Yg, Tg, Zg, mfg, phi)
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
            - (bb_group_ll(th, ng, Yg, Tg, Zg, mfg, phi)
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
        real lsum = 0;
        real jsum = 0;
        for (j in 1 : M_1) {
          real tp = sqrt(gauss_drop / fmax(d_far_store[2 * j - 1], 1e-12));
          real tm = sqrt(gauss_drop / fmax(d_far_store[2 * j], 1e-12));
          lsum += log(tp) + log(tm);
          jsum += abs(log(tp / tm));
        }
        t_far_logsum[g] = lsum;
        t_far_jump[g] = jsum;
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
          // SPLIT: stretch each coordinate by the t of the half-axis it
          // fell on; `zs` multiplies L_g, `z_std` enters the density.
          // Same semantics as verbagg_group_la_isc_gq_ext.stan:
          //   half-mass  log q += -sum_j log(s_j)
          //   two-piece  log q += sum_j log(2 / (s_neg_j + s_pos_j))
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
              bb_group_ll(theta, ng, Yg, Tg, Zg, mfg, phi)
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
