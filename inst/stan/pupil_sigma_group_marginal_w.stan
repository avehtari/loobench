// pupil_sigma_group_marginal_w.stan
//
// Quadrature: mode-centered adaptive Gauss-Hermite, not the
// prior-scaled Gauss-Hermite rule.
//
// ── Node count ───────────────────────────────────────────────────────
//
//   The rule is consistency; no node count is "best".
//   Do not mix node counts within one set of results.
//
//   * The registry sets n_gh = 15 for every arm of this cell
//     (`adapter_opts$marg_gh_nodes` in R/registry_models.R).  Sampling at 15
//     nodes is ~2x faster than at 64 (6.1 s vs ~12 s).
//   * Top-ups, resumes, gap-fills and new runs of a failed rep must use
//     the node count of the results they extend.
//   * A new cell or sweep starts at 15.
//
// Both counts are correct; under the mode-centered rule 64 has more nodes
// than necessary.  A change of count in a set of results changes the
// numerical output.  It then needs a new sweep of both sides (the method
// arms and the reference must use the same rule).  The change only moves
// the quadrature error between two values that are both 5-8 orders below
// the noise floor.  Thus it does not justify a new sweep by itself, but it
// adds no cost when a new sweep runs for another reason.
//
// Measured over 100 reference draws against an n_gh = 2048
// high-accuracy value.  The cell's reference cross-rep sd is
// 0.0201 nat; each quadrature error must stay below this limit:
//
//   nodes | max cell err | margin vs floor | rel. speed
//     10  |   1.4e-04    |     ~140x       |   17.4x
//     15  |   3.8e-06    |    ~5000x       |   14.7x     <- registry value
//     20  |   4.9e-08    |     ~4e5        |   12.7x
//     64  |   2.4e-10    |     ~1e8        |    ~6x
//
// Do not go below 15.  The closed-form mode is exact only in the
// no-shrinkage limit (measured within +-0.6 proposal-sd of the true
// mode).  With that mode error, 10 nodes leave only ~140x margin.
// 15 nodes give two more orders of accuracy for ~15 % of the
// integration cost.  Do not enable a Newton step at n >= 15: it
// gives two orders of accuracy that are not needed, and costs ~15 %
// speed.
//
// These figures apply to this data (~111 observations per subject).
// If the observation count per group changes by a large amount,
// measure the error table again; do not assume that the node count
// transfers.
//
// Reason: the prior-scaled rule does not converge at n_gh = 64.
// With ~111 obs/subject the integrand is much sharper in log-sigma than
// the prior.  The peak falls between nodes, and the sum oscillates with
// the node spacing.  Measured:
//   * log-density error 0.33 nat/subject, 1.5 nat/cell vs an n_gh=2048
//     high-accuracy value;
//   * NUTS on the oscillating surface fails: min ESS 9, max rhat 1.36, and
//     Intercept_sigma moves by a full posterior sd;
//   * mode-centered n=15: 0.045 sd shift, ESS 1890, rhat 1.003, 31x faster.
// The oscillation also causes a "minor mode" under the prior-scaled rule:
// with Pathfinder init, chains show good diagnostics inside the wrong peak.
//
// The checks cover the full data (100 draws), all 20 leave-out sets,
// and NUTS equivalence + speed.
//
// Distributional Gaussian LMM (pupil_sigma): marginal-only model with
// per-subject weights.  The likelihood is the integrated per-subject marginal
// log_lik_g (2-D mu RE analytic + 1-D log-sigma RE by Gauss-Hermite);
// subj_w[g] = 0 leaves out subject g.  For the integrated `brute_marg`
// (fold refit + MC) and the integrated `cvbridge_marg` (bridge_sampler full
// vs leave-g-out marginal posteriors).  The target is normalized, so bridge
// sampling is valid.  Compile with compile_model_methods = TRUE.

functions {
  // ── Mode-centered adaptive Gauss-Hermite ────────────────
  // The per-subject marginal, evaluated on nodes at the mass of the
  // integrand and not at the mass of the prior.  Reason: the prior-scaled
  // Gauss-Hermite rule does not converge at n_gh = 64.  The measured
  // error is -2.0 to -3.1 nat at a fixed parameter point; it depends on
  // the fold, so it does not cancel in elpd.
  //
  // Three properties keep the cost low:
  //   1. nodes centered at a closed-form mode/scale (no extra density
  //      evaluations, see below), so ~15 nodes are sufficient;
  //   2. all 2x2 algebra inlined: no inverse_spd / log_determinant /
  //      quad_form per node, so no matrix temporaries in the autodiff
  //      graph (these temporaries, not the node count, set the cost);
  //   3. ZtZ comes precomputed from transformed data (it is data,
  //      so it is not rebuilt on every evaluation).
  //
  // Measured in R on the real integrand (20 subjects, representative
  // draw), max per-subject error vs an adaptive-GK high-accuracy value:
  //   prior-scaled n=64  : 1.2e-01   (64 evals)
  //   prior-scaled n=256 : 2.9e-05  (256 evals)
  //   mode-centered n=10  : 4.4e-08   (10 evals)
  //   mode-centered n=15  : 6.5e-10   (15 evals)   <- this default
  //
  // Closed-form mode.  Without the mu-block shrinkage the kernel is
  // -ng*(gamma+s) - rtr*exp(-2(gamma+s))/2, maximized at
  // gamma+s = log(rtr/ng)/2 with curvature -2*ng; the prior precision
  // added to the curvature gives the scale.  Both are exact in the
  // no-shrinkage limit and only set the node positions.  The estimand
  // does not change, so a poor location reduces accuracy but does not
  // make the result wrong.  The program has no Newton refinement of the
  // node location.
  real kern_logdens(real s, real gamma, real rtr, real t1, real t2,
               real Sa, real Sb, real Sd,
               real Za, real Zb, real Zd,
               int ng, real logdetSig, real log_2pi) {
    real ls  = gamma + s;
    real u   = exp(-2 * ls);
    real Ma  = Sa + u * Za;
    real Mb  = Sb + u * Zb;
    real Md  = Sd + u * Zd;
    real det = Ma * Md - Mb * Mb;
    real qf  = (Md * square(t1) - 2 * Mb * t1 * t2 + Ma * square(t2)) / det;
    return -0.5 * (ng * log_2pi + 2 * ng * ls + logdetSig + log(det)
                   + u * rtr - square(u) * qf);
  }

  vector integrated_loglik_g_sigma_agh(
      vector Y, vector mu_fixed,
      matrix Lm,                       // diag_pre_multiply(sd_1, L_1)
      real tau, real gamma,
      vector Z_1_1, vector Z_1_2,
      array[] int subj_size, array[,] int subj_obs,
      vector ZtZ_a, vector ZtZ_b, vector ZtZ_d,
      vector ZtZi_a, vector ZtZi_b, vector ZtZi_d,
      int N_1, int M_1,
      int n_gh, vector gh_x, vector gh_logw,
      real log_2pi, real sqrt2) {
    vector[N_1] llg;
    // Capacitance form.  Do not take
    // Sigma_mu_inv = inverse_spd(Sigma_mu) and
    // log_det_Sigma_mu = log_determinant(Sigma_mu): that squares the
    // condition number of Sigma_mu.  On the `cholesky_factor_corr`
    // boundary it returns wrong finite values and then +Inf, an absorbing
    // state for NUTS.
    //
    // The inlined 2x2 algebra of the header covers the inner GH loop; an
    // outer Sigma_mu inverse causes the boundary failure again.
    //
    // This function uses Lm = diag_pre_multiply(sd_1, L_1) in all places.
    // With
    //   W = Z_g Lm,  B = I + W'W / sigma^2,  uu = Lm' Z_g' r
    // the identity  V = sigma^2 I + Z_g Lm Lm' Z_g'  gives
    //   log|V| = 2 ng log sigma + log|B|,  r'V^-1 r = (r'r - uu'B^-1 uu/s2)/s2
    // which is exactly `kern_logdens` evaluated with
    //   (Sa,Sb,Sd) -> (1,0,1),  (Za,Zb,Zd) -> (Wa,Wb,Wd),
    //   (t1,t2) -> (u1,u2),     logdetSig -> 0
    // so that function serves both forms.  Checked in R against the
    // inverse_spd form: <= 4.5e-13 for |atanh(rho)| <= 3.8, 3.4e-08 at
    // 11.9 (where the inverse_spd form already loses accuracy), and finite
    // at the boundary where the inverse_spd form returns NaN.
    //
    // Wa/Wb/Wd/u1/u2 do not depend on the node, so they are outside the
    // k-loop.  This is also faster than an inverse per subject.
    real l11 = Lm[1, 1];
    real l21 = Lm[2, 1];
    real l22 = Lm[2, 2];
    real inv_tau2 = inv_square(tau);
    real log_tau  = log(tau);
    for (g in 1:N_1) {
      int ng = subj_size[g];
      real t1 = 0;  real t2 = 0;  real rtr = 0;
      for (i in 1:ng) {
        int n = subj_obs[g, i];
        real r = Y[n] - mu_fixed[n];
        t1  += Z_1_1[n] * r;
        t2  += Z_1_2[n] * r;
        rtr += square(r);
      }
      real Za = ZtZ_a[g];  real Zb = ZtZ_b[g];  real Zd = ZtZ_d[g];
      // W'W = Lm' ZtZ Lm and uu = Lm' Ztr, both node-independent
      real Wa = square(l11) * Za + 2 * l11 * l21 * Zb + square(l21) * Zd;
      real Wb = l22 * (l11 * Zb + l21 * Zd);
      real Wd = square(l22) * Zd;
      real u1 = l11 * t1 + l21 * t2;
      real u2 = l22 * t2;
      // closed-form mode + scale (no density evaluations)
      // Mode from the OLS-profiled residual, not the raw one.  The
      // varying parameters explain most of rtr here (sd_1 ~ 1.1 vs
      // sigma ~ 0.15): measured rtr/rtr_eff up to 1639x.  This puts the
      // raw-residual mode 0.5-31 proposal-sd off and costs ~300 nat.  The
      // OLS profile of b_g costs one 2x2 solve whose matrix is data
      // (ZtZ_inv_* precomputed in transformed data).  Residual accuracy
      // of the profiled mode: within +-0.6 sg on every subject.
      real qz    = ZtZi_a[g] * square(t1) + 2 * ZtZi_b[g] * t1 * t2
                 + ZtZi_d[g] * square(t2);
      real rtr_e = fmax(rtr - qz, 1e-12);
      real s_hat = 0.5 * log(rtr_e / (ng - M_1)) - gamma;
      real sg    = inv_sqrt(2.0 * ng + inv_tau2);
      vector[n_gh] lp;
      for (k in 1:n_gh) {
        real s = s_hat + sqrt2 * sg * gh_x[k];
        lp[k] = gh_logw[k] + square(gh_x[k])
              + kern_logdens(s, gamma, rtr, u1, u2, 1.0, 0.0, 1.0, Wa, Wb, Wd,
                        ng, 0.0, log_2pi)
              - 0.5 * (log_2pi + 2 * log_tau + square(s) * inv_tau2);
      }
      llg[g] = log(sqrt2 * sg) + log_sum_exp(lp);
    }
    return llg;
  }
}

data {
  int<lower=1> N;
  vector[N] Y;
  vector<lower=0>[N] weights;            // standata parity; unused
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
  int n_gh;
  vector[n_gh] gh_x;
  vector<lower=0>[n_gh] gh_w;
  vector<lower=0>[N_1] subj_w;           // per-subject weight (0 = leave out)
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
  // ZtZ per subject: data only, so it is computed here and not in the
  // per-evaluation path (no crossprod(Zg) per call).
  vector[N_1] ZtZ_a = rep_vector(0, N_1);
  vector[N_1] ZtZ_b = rep_vector(0, N_1);
  vector[N_1] ZtZ_d = rep_vector(0, N_1);
  for (n in 1:N) {
    int g = J_1[n];
    ZtZ_a[g] += square(Z_1_1[n]);
    ZtZ_b[g] += Z_1_1[n] * Z_1_2[n];
    ZtZ_d[g] += square(Z_1_2[n]);
  }
  // (ZtZ)^-1 entries, for the OLS-profiled mode init.  Also data only.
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
  cholesky_factor_corr[M_1] L_1;
  vector<lower=0>[M_2] sd_2;
}
transformed parameters {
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
  matrix[M_1, M_1] Lm = diag_pre_multiply(sd_1, L_1);
  vector[N] mu_fixed = Intercept + Xc * b;
  vector[N_1] log_lik_g = integrated_loglik_g_sigma_agh(
    Y, mu_fixed, Lm,
    sd_2[1], Intercept_sigma, Z_1_1, Z_1_2,
    subj_size, subj_obs, ZtZ_a, ZtZ_b, ZtZ_d,
    ZtZi_a, ZtZi_b, ZtZi_d, N_1, M_1,
    n_gh, gh_x, gh_logw, log_2pi, sqrt2);
  if (!prior_only) target += dot_product(subj_w, log_lik_g);
  target += lprior;
}
generated quantities {
  vector[N_1] log_lik_g;
  {
    matrix[M_1, M_1] Lm = diag_pre_multiply(sd_1, L_1);
    vector[N] mu_fixed = Intercept + Xc * b;
    log_lik_g = integrated_loglik_g_sigma_agh(
      Y, mu_fixed, Lm,
      sd_2[1], Intercept_sigma, Z_1_1, Z_1_2,
      subj_size, subj_obs, ZtZ_a, ZtZ_b, ZtZ_d,
    ZtZi_a, ZtZi_b, ZtZi_d, N_1, M_1,
      n_gh, gh_x, gh_logw, log_2pi, sqrt2);
  }
}
