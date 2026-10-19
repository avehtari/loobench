// Gaussian LMM (pupil: p_size standardized ~ load + (load|subj)), analytic integrated LOO/LOGO,
// with analytically integrated per-observation LOO log_lik in
// generated quantities.
//
// For each obs n in subject g of size n_g, the program reports
//
//   log_lik[n] = log p(y_n | y_{g\n}, θ)
//              = multi_normal_lpdf(Y_g     | μ_g,     V_g)
//              − multi_normal_lpdf(Y_{g\n} | μ_{g\n}, V_{g\n,g\n})
//
// where V_g = σ²·I_{n_g} + Z_g · Σ · Z_g' is the marginal covariance
// after the integral over the (2-D) subject group-level parameters
// θ_g = (r_1_1[g], r_1_2[g])' ∼ N(0, Σ),
// Σ = diag(sd_1) · L_1 L_1' · diag(sd_1) (LKJ correlated SDs).
//
// The LOO target is the same as in nabiximols_brms_integrate_loo.stan
// (ratio-of-marginals form). Here the integral over θ_g has a closed
// form, because the model is Gaussian with a Gaussian group-level
// prior, so no integrate_1d quadrature is necessary. For sleep_t
// (Student-t observations) the analytic form does not exist;
// sleep_t_brms_integrate_loo_gh.stan uses quadrature instead.
//
// Auxiliary output: log_lik_g[N_1] = log L_full_g(θ), the LOGO
// contribution per subject (the analytic marginal). It costs no extra
// computation: log_lik evaluates L_full_g per group as the LOO
// numerator. Each downstream consumer uses the vector it needs:
//   - loo::loo(log_lik)   -> per-obs PSIS-LOO
//   - loo::loo(log_lik_g) -> per-subject PSIS-LOGO (joint log score)
//
// Base: pupil_brms_w.stan (brms 2.23.1 output). Parameters,
// transformed parameters, model block and priors are identical
// (normalized target += _lpdf, for bridge sampling). The additions:
//   - transformed data{}: subj_size, subj_obs ragged map (padded).
//   - generated quantities{}: log_lik[N] + log_lik_g[N_1].
//
// Theoretical guarantee (as in nabiximols_brms_integrate_loo): the integral
// removes θ_g, so LOO does not destabilize any random parameter. Then
// the IS proposal q_full ≈ q_loo on (β, Intercept, σ, sd_1, L_1) is
// good, and PSIS Pareto-k is low in all folds.

functions {
  matrix scale_r_cor(matrix z, vector SD, matrix L) {
    // r is stored in another dimension order than z
    return transpose(diag_pre_multiply(SD, L) * z);
  }
  // log N(y | mu, V) for V = sigma^2 I_n + W W' in the capacitance form
  // (Woodbury + matrix-determinant lemma), given the M x M
  // B = I + W'W / sigma^2, u = W'(y - mu) and rr = |y - mu|^2:
  //   (y-mu)' V^-1 (y-mu) = (rr - u' B^-1 u / sigma^2) / sigma^2
  //   log det V           = 2 n log sigma + log det B
  // O(n M^2) instead of the O(n^3) Cholesky of `multi_normal_lpdf`.
  // The algebra is the same as in `pupil_group_marginal_w.stan` (the marginal
  // model), so the two placements of the marginal run the same algorithm.
  // B >= I, so its Cholesky is always well-conditioned.  A form that
  // takes inverse_spd()/log_determinant() of Sigma returns wrong finite values
  // and then +Inf on the `cholesky_factor_corr` boundary.  This form does not
  // use Sigma.
  real mvn_capacitance_logdens(int n, matrix B, vector u, real rr,
                               real inv_s2, real sigma, real log_2pi) {
    matrix[rows(B), rows(B)] LB = cholesky_decompose(B);
    real qb = dot_self(mdivide_left_tri_low(LB, u));
    real quad = inv_s2 * (rr - inv_s2 * qb);
    real logdetV = 2 * n * log(sigma) + 2 * sum(log(diagonal(LB)));
    return -0.5 * (n * log_2pi + logdetV + quad);
  }
}
data {
  int<lower=1> N;  // total number of observations
  vector[N] Y;  // response variable
  vector<lower=0>[N] weights;  // model weights
  int<lower=1> K;  // number of population-level effects
  matrix[N, K] X;  // population-level design matrix
  int<lower=1> Kc;  // number of population-level effects after centering
  // data for group-level effects of ID 1
  int<lower=1> N_1;  // number of grouping levels
  int<lower=1> M_1;  // number of coefficients per level
  array[N] int<lower=1> J_1;  // grouping indicator per observation
  // group-level predictor values
  vector[N] Z_1_1;
  vector[N] Z_1_2;
  int<lower=1> NC_1;  // number of group-level correlations
  int prior_only;  // should the likelihood be ignored?
}
transformed data {
  matrix[N, Kc] Xc;  // centered version of X without an intercept
  vector[Kc] means_X;  // column means of X before centering
  for (i in 2:K) {
    means_X[i - 1] = mean(X[, i]);
    Xc[, i - 1] = X[, i] - means_X[i - 1];
  }

  // Subject -> obs map. Padded to max_ng for fixed declaration; the
  // generated quantities block reads only the first subj_size[g]
  // entries.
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
}
parameters {
  vector[Kc] b;  // regression coefficients
  real Intercept;  // temporary intercept for centered predictors
  real<lower=0> sigma;  // dispersion parameter
  vector<lower=0>[M_1] sd_1;  // group-level standard deviations
  matrix[M_1, N_1] z_1;  // standardized group-level effects
  cholesky_factor_corr[M_1] L_1;  // cholesky factor of correlation matrix
}
transformed parameters {
  matrix[N_1, M_1] r_1;  // actual group-level effects
  // using vectors speeds up indexing in loops
  vector[N_1] r_1_1;
  vector[N_1] r_1_2;
  // prior contributions to the log posterior
  real lprior = 0;
  // compute actual group-level effects
  r_1 = scale_r_cor(z_1, sd_1, L_1);
  r_1_1 = r_1[, 1];
  r_1_2 = r_1[, 2];
  lprior += student_t_lpdf(Intercept | 3, -0.1, 2.5);
  lprior += student_t_lpdf(sigma | 3, 0, 2.5)
    - 1 * student_t_lccdf(0 | 3, 0, 2.5);
  lprior += student_t_lpdf(sd_1 | 3, 0, 2.5)
    - 2 * student_t_lccdf(0 | 3, 0, 2.5);
  lprior += lkj_corr_cholesky_lpdf(L_1 | 1);
}
model {
  // likelihood including constants
  if (!prior_only) {
    // initialize linear predictor term
    vector[N] mu = rep_vector(0.0, N);
    mu += Intercept + Xc * b;
    for (n in 1:N) {
      // add more terms to the linear predictor
      mu[n] += r_1_1[J_1[n]] * Z_1_1[n] + r_1_2[J_1[n]] * Z_1_2[n];
    }
    for (n in 1:N) {
      target += weights[n] * (normal_lpdf(Y[n] | mu[n], sigma));
    }
  }
  // priors including constants
  target += lprior;
  target += std_normal_lpdf(to_vector(z_1));
}
generated quantities {
  // actual population-level intercept
  real b_Intercept = Intercept - dot_product(means_X, b);
  // compute group-level correlations
  corr_matrix[M_1] Cor_1 = multiply_lower_tri_self_transpose(L_1);
  vector<lower=-1,upper=1>[NC_1] cor_1;
  for (k in 1:M_1) {
    for (j in 1:(k - 1)) {
      cor_1[choose(k - 1, 2) + j] = Cor_1[j, k];
    }
  }

  // ── Analytically integrated LOO log_lik (primary) + LOGO aux ──
  vector[N]   log_lik;    // per-obs integrated LOO log_lik
  vector[N_1] log_lik_g;  // per-subject LOGO log_lik (no extra computation)
  {
    // Capacitance form in all places (see `mvn_capacitance_logdens`).
    // The dense alternative builds the n_g x n_g V_g and
    // calls multi_normal_lpdf on it, once per group and once per
    // observation for the LOO term.  That is O(n_g^3) per (draw, obs).
    // On groups of 94 (gcse_n) and 120 (pupil) observations it is most of
    // the after-MCMC wall time, and a within-vs-after contrast then
    // compares two algorithms.  The capacitance form gives the same values
    // as the dense form.
    matrix[M_1, M_1] Lm = diag_pre_multiply(sd_1, L_1);
    vector[N] mu_fixed = Intercept + Xc * b;
    real inv_s2 = 1.0 / square(sigma);
    real log_2pi = log(2 * pi());

    for (g in 1:N_1) {
      int ng = subj_size[g];
      matrix[ng, M_1] Z_g;
      vector[ng] rg;                       // residual Y - mu_fixed
      for (i in 1:ng) {
        int n = subj_obs[g, i];
        Z_g[i, 1] = Z_1_1[n];
        Z_g[i, 2] = Z_1_2[n];
        rg[i]     = Y[n] - mu_fixed[n];
      }
      matrix[ng, M_1] W = Z_g * Lm;
      matrix[M_1, M_1] B = add_diag(inv_s2 * crossprod(W), 1.0);
      vector[M_1] u = W' * rg;
      real rr = dot_self(rg);

      // Numerator: full-subject marginal (also = LOGO contribution).
      real lL_full = mvn_capacitance_logdens(ng, B, u, rr, inv_s2, sigma, log_2pi);
      log_lik_g[g] = lL_full;

      if (ng == 1) {
        // Defensive: if a subject has only one obs the denominator
        // integral is ∫ N(θ | 0, Σ) dθ = 1, so log_lik = lL_full.
        log_lik[subj_obs[g, 1]] = lL_full;
      } else {
        // Denominator: leave obs i_n out = rank-1 downdate of the M x M
        // statistics (B, u, rr); no second n_g-dimensional factorization.
        for (i_n in 1:ng) {
          row_vector[M_1] w = W[i_n];
          matrix[M_1, M_1] B_loo = B - inv_s2 * (w' * w);
          vector[M_1] u_loo = u - w' * rg[i_n];
          real rr_loo = rr - square(rg[i_n]);
          real lL_loo = mvn_capacitance_logdens(ng - 1, B_loo, u_loo, rr_loo,
                                                inv_s2, sigma, log_2pi);
          log_lik[subj_obs[g, i_n]] = lL_full - lL_loo;
        }
      }
    }
  }
}
