// verbagg_group_la_isc_gq_ext.stan
//
// Evaluation-point-budget ISC model for verbagg, for a
// study of the cost of the inner IS.  The study measures how few
// integrand evaluations per cell reach a fixed accuracy; the accuracy
// of the inner IS alone is not its subject.  Each addition here lowers
// the evaluation count or makes the combination rule measurable.
//
// Features:
//
//   1. Replicates.  Emits `isc_rep[N_1, R_med]`, one log estimate per
//      independent randomization, instead of a single vector.  Stan does no
//      combining: R forms the paired natural-scale average, the median and
//      the replicate-based error estimate from the same emitted array.
//      Thus one Stan file serves every variant, and the combination rule
//      is auditable because it is in R, not in the model.
//
//   2. qmc_mode = 4, construction-free median lattices (Goda and L'Ecuyer
//      2022): a new random generating vector per replicate, not a
//      fixed CBC vector with a new shift.  This removes the need for one
//      vector per (n, d), which is the obstacle to QMC on gcse_bb and
//      bangladesh.
//
//   3. Pre-integration (`preint_G > 0`): integrate the widest
//      Laplace direction with a G-point Gauss-Hermite rule and sample the
//      rest, costing M_IS * G evaluations.  Normal proposal only: the t is
//      a scale mixture, so pre-integrating one coordinate under it couples
//      the chi-square draw into the inner integral.
//
//   4. No qmc_mode = 3 (Owen-scrambled Sobol').  It is unusable here.
//      Stan has no bitwise operators, so a finite pool of pre-scrambled sets
//      is shared across cells and their errors add coherently (total MCSE
//      0.27 instead of 0.016).  The program thus has no `sobol_pts` data
//      field, which would dominate the standata.
//
// The likelihood, the Laplace solve, the weight construction and the
// Pareto-k convention (right tail, r_eff = 1) are the same in all
// variants, so the variants stay comparable.

functions {
#include pareto_khat.stanfunctions
#include qmc_lattice.stanfunctions
#include t_proposal.stanfunctions
#include nu_tuning.stanfunctions
// For two_piece_normal_qf / two_piece_log_norm only. Generic two-piece-
// normal utilities that are in the CCD file; nothing else of the CCD
// code is used here (the ISC points are RQMC, not CCD).
#include ccd_quadrature.stanfunctions

  // ── CELL-SPECIFIC: cumulative (ordered-logit) likelihood ──────────────
  // Manual cumulative-logit log-PMF using only log_inv_logit (and
  // log_inv_logit_diff for the middle categories); `ordered_logistic_lpmf`
  // breaks higher-order autodiff inside the embedded Laplace.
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

  // ── CELL-SPECIFIC: per-group log-likelihood passed to the Laplace solve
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

  matrix cov_group(vector sd_1, matrix L_1) {
    return multiply_lower_tri_self_transpose(diag_pre_multiply(sd_1, L_1));
  }
}
data {
  // brms cumulative standata (identical to verbagg_brms_integrate_loo)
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
  int<lower=1> NC_1;
  int prior_only;                        // unused; kept for standata parity
  // Laplace solver control.
  // 1e-6 and solver 1 are the only safe values: 1e-2 gives a cell total of
  // 66 instead of 22, solver 2 returns NaN silently, solver 3 crashes.
  real<lower=0> tolerance;
  int<lower=1,upper=3> solver;
  // IS correction control.
  int<lower=1> M_IS;                     // proposal points per (draw, group)
  // 0 = pseudo-random
  // 1 = randomly shifted rank-1 lattice, fixed CBC generating vector
  // 2 = 1 + tent (baker) transform
  // 4 = random generating vector per replicate + tent (median lattices)
  // (3 = Owen-scrambled Sobol' is not available; see the header.)
  int<lower=0, upper=4> qmc_mode;
  // `lattice_gen` is not data: it is computed in transformed
  // data via cbc_lattice_gen (M_1 lattice dimensions for the normal part
  // + 1 for the chi-square of the t proposal).  Callers may still pass
  // it; cmdstanr ignores data the model does not declare.
  // Independent randomizations per (draw, group).  R combines them:
  // R_med = 1 single-shot, 2 paired (natural-scale average + (a-b)^2/8),
  // 7..9 median.  Owen (2026): at fixed n*R, a large n and a small R give
  // a smaller error.  R_med > 2 thus adds cost, and mode 4 must
  // compensate for that cost.
  int<lower=1> R_med;
  // <= 0 : normal proposal.  > 0 : Student-t with this many df, same mode
  // and scale matrix (Geyer 1992).
  real nu_prop;
  int<lower=0, upper=1> psis_smooth;
  // Global t degrees of freedom, tuned per (draw, group).
  // 0 = use nu_prop as given.  1 = estimate nu from 2*M_1 far probes.
  // Costs 2*M_1 target evaluations per cell (not per replicate), so a
  // paired variant amortizes them over R in the same way as the stretch.
  int<lower=0, upper=1> nu_mode;
  real<lower=0> nu_probe_r;              // 3.0; see nu_tuning.stanfunctions
  int<lower=2> nu_grid;                  // grid points in lambda = 1/nu
  real<lower=0> nu_lam_max;              // 0.4 => nu >= 2.5
  real<lower=0> nu_lam_normal;           // 0.01 => nu > 100 becomes normal
  // Pre-integration.
  // 0 = off.  > 0 = integrate the widest Laplace direction with this many
  // Gauss-Hermite nodes, costing M_IS * preint_G evaluations per cell.
  int<lower=0> preint_G;
  vector[preint_G] gh_x;                 // standard-normal nodes
  vector[preint_G] gh_w;                 // weights, must sum to 1
  // Split proposal.
  // cmdstanr drops a data field that the program does not declare, with
  // no error, so a missing declaration turns the split off without notice.
  // `isc_standata()` (R/est_isc.R) therefore refuses an active split
  // request for a program that does not declare `split_mode`.
  int<lower=0, upper=1> split_mode;
  int<lower=1, upper=2> split_variant;   // 1 half-mass, 2 two-piece
  real<lower=0> split_probe_r;           // 3 = tail fit (METHODS.md §8.6); sqrt(2) = bulk fit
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
  matrix[N, Kc] Xc;
  vector[Kc] means_X;
  for (i in 1:K) {
    means_X[i] = mean(X[, i]);
    Xc[, i] = X[, i] - means_X[i];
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
  int hessian_block_size = 5;
  real half_d_log2pi = 0.5 * M_1 * log(2 * pi());
  vector[M_1] zero_M1 = rep_vector(0.0, M_1);
  real log_M_IS = log(M_IS);
  vector[preint_G] log_gh_w = log(gh_w);
  int n_nu_probe = nu_mode > 0 ? 2 * M_1 : 0;
  matrix[n_nu_probe > 0 ? n_nu_probe : 1, M_1] nu_probe_z =
      nu_mode > 0 ? nu_probe_axes(M_1, nu_probe_r)
                  : rep_matrix(0.0, 1, M_1);
  // Split probes are a separate set at split_probe_r, not shared with the
  // nu probes.  With shared probes the split does nothing, without notice,
  // when nu_mode = 0, and production uses nu_mode = 0 (harness setting).
  // Same form as the other `_ext` models (gcse_bb, bangladesh, verbagg_m2).
  int n_sp_probe = split_mode > 0 ? 2 * M_1 : 0;
  matrix[n_sp_probe > 0 ? n_sp_probe : 1, M_1] sp_probe_z =
      split_mode > 0 ? nu_probe_axes(M_1, split_probe_r)
                     : rep_matrix(0.0, 1, M_1);

  // Stop with an error rather than silently compute the wrong estimand.
  if (preint_G > 0 && nu_prop > 0) {
    reject("pre-integration requires a normal proposal (nu_prop <= 0): ",
           "the t is a scale mixture, so pre-integrating one coordinate ",
           "couples the chi-square draw into the inner integral.");
  }
  if (preint_G > 0 && nu_mode > 0) {
    reject("pre-integration with a tuned nu is not implemented: the tuning ",
           "may return nu > 0, which pre-integration cannot use.");
  }
  if (preint_G > 0 && abs(sum(gh_w) - 1) > 1e-8) {
    reject("gh_w must sum to 1 (probabilists' scaling); got ", sum(gh_w));
  }
  if (split_mode > 0 && preint_G > 0) {
    reject("split_mode with pre-integration is not implemented: the stretch ",
           "would have to be applied to the Gauss-Hermite coordinate too.");
  }
  if (qmc_mode == 3) {
    reject("qmc_mode = 3 (Sobol') is removed from this file; see header.");
  }
}
parameters {
  vector[Kc] b;
  ordered[nthres] Intercept;
  vector<lower=0>[M_1] sd_1;
  cholesky_factor_corr[M_1] L_1;
  vector[N_1] r_1_1;
  vector[N_1] r_1_2;
  vector[N_1] r_1_3;
  vector[N_1] r_1_4;
  vector[N_1] r_1_5;
}
model {
}
generated quantities {
  // provenance: the generating vector actually used
  array[M_1 + 1] int lattice_gen_used = lattice_gen;
  vector[N_1] log_lik_g_la;             // Laplace marginal, from the solve
  matrix[N_1, R_med] isc_rep;           // log estimate per randomization
  matrix[N_1, R_med] ess_rep;
  matrix[N_1, R_med] k_rep;
  // Pooled inner Pareto-k: fit on the raw log-weights of
  // all R_med replicates jointly (M_IS * R_med points -> tail 25 at
  // 2 x 64 under posterior's rule, vs 12 per replicate).  The pooling is
  // valid: CP shifts are independent, and the marginal weight law is
  // identical across replicates.  It roughly halves the Pareto-k noise and
  // reduces the small-sample over-estimate with no extra evaluations.
  // k_rep stays per-replicate.
  vector[N_1] k_isc_pooled;
  // Replicate 1, for parity with the parent file's column names.
  vector[N_1] log_lik_g_isc;
  vector[N_1] ess_isc;
  vector[N_1] k_isc;
  // Which coordinate pre-integration chose, per group (0 when off).  If it
  // is not stable across draws, the "widest direction" heuristic follows
  // noise; that would explain a null result.
  vector[N_1] preint_dim;
  // Tuned degrees of freedom per group (0 = normal proposal chosen).
  // This is the purpose of nu_mode: if this is ~0 on one cell and ~7 on
  // another, no fixed nu is correct for both cells.
  vector[N_1] nu_hat;
  // Mean observed log-density drop at the nu probe radius.  A Gaussian
  // target gives r^2/2 (= 4.5 at r = 3); larger means lighter tails
  // than Gaussian, smaller means heavier.  Without it, "the tuning
  // chose normal" and "the tuning stays at the lambda = 0 boundary"
  // look the same.
  vector[N_1] d_far_mean;
  // Far-radius stretch diagnostics.  The split fits its scale at
  // `split_probe_r` (data; production is r = 3, the tail fit).  These two
  // compute the same quantities from the `nu_probe_r` probes instead, so
  // that one run can compare the two radii:
  //   t_far = sqrt((r^2/2) / d_far)   (1 for a Gaussian)
  // r = 3 gives a lower RMSE than sqrt(2) (0.0124 vs 0.0224); sqrt(2),
  // the bulk fit, is available as a setting.
  vector[N_1] t_far_logsum;   // sum_j log t_far_j : size of the scale fix
  vector[N_1] t_far_jump;     // sum_j |log t+/t-| : asymmetry far out
  {
    vector[N] mu_fixed = Xc * b;
    matrix[M_1, M_1] L_prior = diag_pre_multiply(sd_1, L_1);
    // isc_group = 0 gives the full range 1:N_1, so a full pass keeps the
    // RNG call order of a run without the selector.
    int g_lo = isc_group > 0 ? isc_group : 1;
    int g_hi = isc_group > 0 ? isc_group : N_1;
    for (g in g_lo:g_hi) {
      int ng = subj_size[g];
      array[ng] int Yg;
      vector[ng] Z1g;
      vector[ng] Z2g;
      vector[ng] Z3g;
      vector[ng] Z4g;
      vector[ng] Z5g;
      vector[ng] mfg;
      for (i in 1:ng) {
        int n = subj_obs[g, i];
        Yg[i]  = Y[n];
        Z1g[i] = Z_1_1[n];
        Z2g[i] = Z_1_2[n];
        Z3g[i] = Z_1_3[n];
        Z4g[i] = Z_1_4[n];
        Z5g[i] = Z_1_5[n];
        mfg[i] = mu_fixed[n];
      }
      vector[M_1] theta_init =
        [r_1_1[g], r_1_2[g], r_1_3[g], r_1_4[g], r_1_5[g]]';

      tuple(vector[M_1], matrix[M_1, M_1]) lap = laplace_latent_solve_tol(
        cumulative_group_ll,
        (ng, Yg, Z1g, Z2g, Z3g, Z4g, Z5g, mfg, Intercept),
        hessian_block_size,
        cov_group, (sd_1, L_1),
        (theta_init, tolerance, max_num_steps,
         solver, max_steps_line_search, 1));
      vector[M_1] mu_g = lap.1;
      matrix[M_1, M_1] L_g = lap.2;

      real base = sum(log(diagonal(L_g))) + half_d_log2pi;

      log_lik_g_la[g] =
          cumulative_group_ll(mu_g, ng, Yg, Z1g, Z2g, Z3g, Z4g, Z5g,
                              mfg, Intercept)
        + multi_normal_cholesky_lpdf(mu_g | zero_M1, L_prior)
        + base;

      // Widest Laplace direction, for pre-integration.  diagonal(L_g) is
      // the conditional sd of each coordinate given the earlier ones, so
      // the largest entry is the direction the Laplace posterior is widest
      // in.  This is a heuristic.  Liu and Owen's optimal linear
      // combination is a refinement and is not implemented.
      int jstar = 1;
      if (preint_G > 0) {
        vector[M_1] dg = diagonal(L_g);
        real best = dg[1];
        for (j in 2:M_1) {
          if (dg[j] > best) {
            best = dg[j];
            jstar = j;
          }
        }
      }
      preint_dim[g] = preint_G > 0 ? jstar : 0;

      // ── Split stretch from probes at split_probe_r, once per cell ─────
      // Outside the replicate loop: a per-replicate t_scale would make the
      // paired estimates two different estimators and break the (a-b)^2/8
      // debias.  t_scale interleaving: [2j-1] = +axis j, [2j] = -axis j
      // (nu_probe_axes order).  Same block as in verbagg_m2's model, with
      // this cell's likelihood signature.
      vector[n_sp_probe > 0 ? n_sp_probe : 1] t_scale =
          rep_vector(1.0, n_sp_probe > 0 ? n_sp_probe : 1);
      if (split_mode > 0) {
        real l0s = log_lik_g_la[g] - base;
        vector[n_sp_probe] lp_sp;
        for (k in 1 : n_sp_probe) {
          vector[M_1] th = mu_g + L_g * sp_probe_z[k]';
          lp_sp[k] = cumulative_group_ll(th, ng, Yg, Z1g, Z2g, Z3g, Z4g,
                                         Z5g, mfg, Intercept)
                     + multi_normal_cholesky_lpdf(th | zero_M1, L_prior);
        }
        t_scale = stretch_factors_r(lp_sp, l0s, split_probe_r);
      }

      // ── Global nu from far-radius probes, once per cell ───────────────
      // Deterministic in (draw, group), so it is outside the replicate
      // loop: a per-replicate proposal would make the paired estimates two
      // different estimators and break the (a-b)^2/8 debias.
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
            - (cumulative_group_ll(th, ng, Yg, Z1g, Z2g, Z3g, Z4g, Z5g,
                                   mfg, Intercept)
               + multi_normal_cholesky_lpdf(th | zero_M1, L_prior));
          // Probe radius in proposal-scale units, set to the raw radius as
          // in gcse_bb's model.  When split_mode > 0 and nu_mode > 0, the
          // split's per-axis scale must divide it (nu_probe_r / t_j).
          // Production fixes nu_mode = 0, so that case does not occur.
          // The code stays for parity with gcse_bb; it is not correct then.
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
        // ── inner point set, one independent randomization ──────────────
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
            // construction-free: new random generating vector per
            // replicate, so the median is over lattices, not over shifts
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

        // ── weights ─────────────────────────────────────────────────────
        vector[M_IS] logw;
        if (preint_G > 0) {
          // Pre-integration: coordinate jstar is replaced by the G-point
          // Gauss-Hermite rule, so each of the M_IS terms is already a
          // G-point average and `logw` is a log of an inner sum.  The
          // sampled value in column jstar is discarded.  This wastes one
          // lattice dimension, so that the generating vector stays the
          // d = M_1 + 1 one of transformed data.
          for (s in 1 : M_IS) {
            vector[M_1] z = Zmat[s]';
            vector[preint_G] lq;
            for (q in 1 : preint_G) {
              vector[M_1] zq = z;
              zq[jstar] = gh_x[q];
              vector[M_1] theta = mu_g + L_g * zq;
              lq[q] = log_gh_w[q]
                + cumulative_group_ll(theta, ng, Yg, Z1g, Z2g, Z3g, Z4g,
                                      Z5g, mfg, Intercept)
                + multi_normal_cholesky_lpdf(theta | zero_M1, L_prior)
                - (-0.5 * dot_self(zq) - base);
            }
            logw[s] = log_sum_exp(lq);
          }
        } else {
          for (s in 1 : M_IS) {
            vector[M_1] z = Zmat[s]';
            vector[M_1] theta;
            real log_q;
            // Split application (same semantics as the split block of
            // verbagg_m2_group_la_isc_gq_ext.stan).  `zs` is the drawn coordinate
            // (enters theta); `z_std` is the standardized coordinate
            // (enters the proposal density); log_jac holds the change
            // of variables.  Swapping zs/z_std, inverting the
            // [2j-1]=+/[2j]=- interleaving inconsistently, or dropping
            // log_jac all give finite weights and plausible ELPD.  The
            // correctness tests check these failures, which give no error.
            // two_piece_normal_qf takes (s_neg, s_pos), i.e. the reversed
            // textual order.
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
                cumulative_group_ll(theta, ng, Yg, Z1g, Z2g, Z3g, Z4g, Z5g,
                                    mfg, Intercept)
              + multi_normal_cholesky_lpdf(theta | zero_M1, L_prior)
              - log_q;
          }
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

      // No combining here: R applies the combination rule, because the
      // rule differs per variant and each rule has its own debias.
      // pooled inner Pareto-k: raw log-weights of all R_med replicates
      // jointly (see the k_isc_pooled declaration for why this is sound)
      k_isc_pooled[g] = pareto_khat_log_weights(logw_pool, 1.0, 30);

      log_lik_g_isc[g] = isc_rep[g, 1];
      ess_isc[g] = ess_rep[g, 1];
      k_isc[g] = k_rep[g, 1];
    }
  }
}
